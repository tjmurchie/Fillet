"""RELIC C/A two-score redesign (v4, 2026-11-25): C, A, evidence-weighted blank component, A damage
states, library reference, eco badge, display order, PDF==GUI parity, gate invariance, offscreen Qt
smoke, exports and the PDF text-fit (overlap/bounds) test. DISPLAY ONLY."""
from __future__ import annotations

import dataclasses
import math
import os
import sqlite3

import pytest

from fillet.authenticity_spokes import (
    SPOKE_DISPLAY_ORDER, SPOKE_DOCS, SPOKE_GROUP, SPOKE_NAMES, SpokeContext, a_damage_component, a_sector_deg,
    a_score, annotate_display_scores, c_score, ca_scores, contexts_for_summaries, context_from_fillet_connection,
    eco_context, library_reference, make_context, spoke_angle_deg, spoke_panel, zone_for, _all, _blank_terms,
)

NAN = float("nan")
DMG, COV, POST, RDS, BLK, ROB, IDN = range(7)


def isn(x):
    return isinstance(x, float) and math.isnan(x)


def _m(**kw):
    base = dict(taxid="12", name="Sp", rank="species", sample_id="S1", cumulative_hard_reads=6000,
                direct_hard_reads=6000, cumulative_weighted_reads=6000, direct_weighted_reads=6000,
                mean_posterior=0.97, evidence_reads=6000, best_reference_breadth=0.07, mean_windows_per_ref=5000,
                coverage_gini=0.95, stack_concentration=0.001, coverage_terms_available=True, windows_ratio=0.98,
                coarse_terms_available=True, coarse_breadth_200=1.0, coarse_expected_200=1.0,
                coarse_max_gap_200=0.005, coarse_n_reads=6000, terminus_ct_5p=0.19, terminus_ga_3p=0.19,
                terminus_ct_n=7500, terminus_ga_n=7500, interior_ct_rate=0.01, interior_ga_rate=0.01,
                mean_aligned_len=47, mean_pident=98.1, mean_qcov=1.0, mean_entropy=1.1, mean_hit_uniqueness=0.8)
    base.update(kw)
    return base


def _ctx(**kw):
    c = make_context(alignment_mode=True)
    for k, v in kw.items():
        setattr(c, k, v)
    return c


DAMAGED_LIB = dict(library_reference_excess=0.15, library_damaged=True, library_excess=0.15)
UNDAMAGED = dict(terminus_ct_5p=0.01, terminus_ga_3p=0.01, terminus_ct_n=1000, terminus_ga_n=1000)


# ── C ────────────────────────────────────────────────────────────────────────
class TestC:
    def test_all_base_spokes_one(self):
        v = [0.2, 1, 1, 1, 0.3, 1, 0.2]
        assert c_score(v, None) == pytest.approx(1.0)

    def test_coverage_and_reads_nan(self):
        assert isn(c_score([1, NAN, 1, NAN, 1, 1, 1], None))

    def test_identity_species_only_penalty(self):
        v = [1, 1, 1, 1, NAN, 1, 0.3]
        assert c_score(v, {"rank": "species"}) == pytest.approx(0.5 ** (1 / 7))
        v1 = list(v); v1[IDN] = 1.0
        assert c_score(v1, {"rank": "species"}) == pytest.approx(1.0)       # never lifts
        v0 = list(v); v0[IDN] = 0.0
        assert c_score(v0, {"rank": "genus"}) == pytest.approx(1.0)         # genus: unchanged
        assert c_score(v0, {"rank": "species"}) == pytest.approx(0.05 ** (1 / 7))
        assert c_score(v, {"rank": "no rank", "unranked_effective_rank": "species"}) == pytest.approx(0.5 ** (1 / 7))

    def test_damage_and_blank_never_change_c(self):
        a = [1, .8, .9, .7, NAN, .8, 1]
        b = [0.0, .8, .9, .7, 0.0, .8, 1]
        assert c_score(a, None) == pytest.approx(c_score(b, None))


# ── A ────────────────────────────────────────────────────────────────────────
class TestA:
    def test_nothing_assessable_is_dash_not_one(self):
        m = _m(**UNDAMAGED)
        res = ca_scores(_all(m, _ctx())[0], m, _ctx())          # no blank, undamaged/unknown library
        assert isn(res.A) and res.basis == "none"
        assert spoke_panel(m, _ctx()).a_text == "A —"

    def test_damage_only_basis(self):
        m = _m()
        res = ca_scores(_all(m, _ctx())[0], m, _ctx())
        assert res.basis == "damage only" and res.A > 0.95

    def test_udg_full_and_half_are_na(self):
        for udg in ("full", "half"):
            c = _ctx(udg_treatment=udg, **DAMAGED_LIB)
            v, state, _ = a_damage_component(_m(), c)
            assert isn(v) and state == "na"
        assert spoke_panel(_m(), _ctx(udg_treatment="half", **DAMAGED_LIB)).a_text == "A —"

    def test_legacy_blank_without_count_keeps_full_veto(self):
        c = _ctx(has_negative_control=True, **DAMAGED_LIB)
        m = _m(blank_rate_ratio=3.0)
        res = ca_scores(_all(m, c)[0], m, c)
        assert res.A <= 0.19 and res.capped

    def test_zero_blank_count_with_positive_ratio_is_not_legacy(self):
        # the blank-count FIELD is present (0.0) -> evidence-weighted path, no legacy full veto
        c = _ctx(has_negative_control=True, **DAMAGED_LIB)
        m = _m(blank_rate_ratio=3.0, negative_weighted_reads=0.0)
        v, info = _blank_terms(m, c)
        res = ca_scores(_all(m, c)[0], m, c)
        assert info["b"] == 0.0 and not res.capped and res.A > 0.6 and v == pytest.approx(0.5)
        # count only in by_sample still counts as present
        m2 = _m(blank_rate_ratio=3.0, by_sample={"S1": {"negative_weighted_reads": 0.0}})
        assert _blank_terms(m2, c)[1]["b"] == 0.0

    def test_clean_blank_ratio_gives_one(self):
        c = _ctx(has_negative_control=True, **DAMAGED_LIB)
        m = _m(blank_rate_ratio=0.0, negative_weighted_reads=0.0)
        assert ca_scores(_all(m, c)[0], m, c).A == pytest.approx(1.0)


class TestEvidenceWeightedBlank:
    """Owner amendment 4: few blank reads -> mild penalty; many -> the old veto."""

    def _res(self, b, r, s=6000, dmg_kw=None):
        c = _ctx(has_negative_control=True, **DAMAGED_LIB)
        m = _m(blank_rate_ratio=r, negative_weighted_reads=float(b), cumulative_hard_reads=s, **(dmg_kw or {}))
        v = _all(m, c)[0]
        return ca_scores(v, m, c), v

    def test_three_blank_reads_ratio_three_is_yellow(self):
        res, v = self._res(3, 3.0)
        assert 0.5 <= res.A <= 0.7 and zone_for(res.A) == "yellow" and not res.capped
        assert v[BLK] > 0.2                           # the spoke is not a catastrophic red 0.00

    def test_many_blank_reads_high_ratio_is_red(self):
        res, v = self._res(200, 30.0)
        assert res.A <= 0.2 and zone_for(res.A) == "red" and res.capped
        assert v[BLK] == pytest.approx(0.0, abs=1e-6)

    def test_veto_ramps_with_blank_count(self):
        a = [self._res(b, 3.0)[0].A for b in (3, 5, 10, 15, 20, 50)]
        assert all(x >= y - 1e-9 for x, y in zip(a, a[1:]))
        assert a[-2] <= 0.19 + 1e-9 and a[-1] <= 0.19 + 1e-9 and a[0] > 0.5

    def test_low_ratio_is_not_penalised_hard(self):
        res, v = self._res(200, 0.02)
        assert res.A > 0.8 and v[BLK] > 0.8

    def test_spoke_and_A_tell_the_same_story(self):
        # monotone: higher ratio never raises the Blank value or A
        vals = [self._res(10, r) for r in (0.1, 0.3, 1, 3, 10)]
        bl = [v[BLK] for _r, v in vals]
        aa = [r.A for r, _v in vals]
        assert all(x >= y - 1e-9 for x, y in zip(bl, bl[1:])) and all(x >= y - 1e-9 for x, y in zip(aa, aa[1:]))

    def test_no_blank_in_run_blank_na_and_a_from_damage(self):
        c = _ctx(has_negative_control=False, **DAMAGED_LIB)
        m = _m(blank_rate_ratio=30.0, negative_weighted_reads=200.0)
        v = _all(m, c)[0]
        res = ca_scores(v, m, c)
        assert isn(v[BLK]) and res.basis == "damage only" and res.A > 0.95

    def test_damage_na_blank_only(self):
        c = _ctx(has_negative_control=True, udg_treatment="full", **DAMAGED_LIB)
        m = _m(blank_rate_ratio=0.5, negative_weighted_reads=30.0)
        res = ca_scores(_all(m, c)[0], m, c)
        assert res.basis == "blank only"

    def test_no_cliff_fine_steps_and_monotone(self):
        """A never rises with more blank evidence and has no jump > 0.05 over fine steps of the
        ratio (1.2%) and of the blank count (0.25 reads), incl. across the r_lo = 1 boundary."""
        c = _ctx(has_negative_control=True, **DAMAGED_LIB)

        def A(b, r, s=5000):
            m = _m(blank_rate_ratio=r, negative_weighted_reads=float(b), cumulative_hard_reads=s)
            return ca_scores(_all(m, c)[0], m, c).A

        worst = 0.0
        for b in (3, 5, 10, 15, 20, 30, 50, 200):
            prev = None
            for k in range(-60, 330):
                a = A(b, 10 ** (k / 200.0))
                if prev is not None:
                    assert a <= prev + 1e-9, ("ratio", b, k)
                    worst = max(worst, abs(a - prev))
                prev = a
        for r in (1.0, 1.26, 3.0, 10.0):
            prev = None
            for k in range(4, 1200):
                a = A(k * 0.25, r)
                if prev is not None:
                    if r >= 1:
                        assert a <= prev + 1e-9, ("b", r, k)
                    worst = max(worst, abs(a - prev))
                prev = a
        assert worst < 0.05, worst
        # the two review cliffs: 1.2% ratio step at b=20 and 0.25-read step at ratio 1.26
        assert abs(A(20, 1.32) - A(20, 1.33)) < 0.05
        assert abs(A(30.5, 1.26) - A(30.75, 1.26)) < 0.05

    def test_owner_examples_hold(self):
        res, v = self._res(3, 3.0, s=5000)
        assert zone_for(res.A) == "yellow" and 0.55 <= res.A <= 0.6 and not res.capped
        for b, r in ((20, 3.0), (50, 3.0), (200, 30.0)):
            assert self._res(b, r, s=5000)[0].A <= 0.2

    def test_grid_table_is_monotone_in_ratio_and_count(self):
        c = _ctx(has_negative_control=True, **DAMAGED_LIB)
        for b in (1, 2, 3, 5, 10, 20, 50, 200):
            prev = 2.0
            for r in (0.2, 1, 3, 10, 30):
                m = _m(blank_rate_ratio=float(r), negative_weighted_reads=float(b))
                v, info = _blank_terms(m, c)
                assert v <= prev + 1e-9
                prev = v


# ── damage states / library reference ────────────────────────────────────────
class TestDamageStates:
    def test_a_damaged(self):
        v, st, _ = a_damage_component(_m(), _ctx(**DAMAGED_LIB))
        assert st == "damaged" and v > 0.9

    def test_b_below_library(self):
        v, st, _ = a_damage_component(_m(**{**UNDAMAGED, "terminus_ct_n": 1000, "terminus_ga_n": 1000}),
                                      _ctx(**DAMAGED_LIB))
        assert st == "below_library" and v < 0.4

    def test_c_few_obs_inconclusive(self):
        v, st, _ = a_damage_component(_m(**{**UNDAMAGED, "terminus_ct_n": 15, "terminus_ga_n": 15}), _ctx(**DAMAGED_LIB))
        assert st == "inconclusive" and isn(v)

    def test_d_undamaged_library_no_reference(self):
        c = _ctx(library_reference_excess=0.0, library_damaged=False, library_excess=0.0)
        v, st, _ = a_damage_component(_m(**UNDAMAGED), c)
        assert st == "no_reference" and isn(v)

    def test_e_damaged_minority_taxon_in_undamaged_library(self):
        c = _ctx(library_reference_excess=0.0, library_damaged=False, library_excess=0.0)
        assert a_damage_component(_m(), c)[1] == "damaged"

    def test_f_merged_node_disagreeing_samples(self):
        c = _ctx(library_reference_by_sample={"S1": (0.15, True), "S2": (0.0, False)}, **DAMAGED_LIB)
        m = _m(**UNDAMAGED, by_sample={"S1": _m(**UNDAMAGED), "S2": _m(**UNDAMAGED)})
        v, st, _ = a_damage_component(m, c)
        assert st == "mixed" and isn(v)
        # step 2 still applies
        m2 = _m(by_sample={"S1": _m(), "S2": _m()})
        assert a_damage_component(m2, c)[1] == "damaged"

    def test_f2_merged_node_agreeing_samples_judged(self):
        c = _ctx(library_reference_by_sample={"S1": (0.15, True), "S2": (0.10, True)}, **DAMAGED_LIB)
        m = _m(**UNDAMAGED, by_sample={"S1": _m(**UNDAMAGED), "S2": _m(**UNDAMAGED)})
        assert a_damage_component(m, c)[1] == "below_library"

    def test_muted_flag_follows_state(self):
        c = _ctx(library_reference_excess=0.0, library_damaged=False, library_excess=0.0)
        p = spoke_panel(_m(**UNDAMAGED), c)
        assert p.damage_muted and "not judged" in p.labels[DMG]


class TestLibraryReference:
    def _rows(self, n_damaged, **extra):
        rows = [dict(_m(taxid=str(100 + i), rank="species", terminus_ct_n=1000, terminus_ga_n=1000), **extra)
                for i in range(n_damaged)]
        rows += [dict(_m(taxid=str(200 + i), rank="species", **UNDAMAGED)) for i in range(3)]
        return rows

    def test_one_damaged_species_does_not_make_library_damaged(self):
        e, _r, _s = library_reference(self._rows(1), _ctx())
        assert e < 0.02

    def test_two_damaged_species_do(self):
        e, _r, sp = library_reference(self._rows(2), _ctx())
        assert e >= 0.02 and sp == pytest.approx(e)

    def test_genus_rows_ignored(self):
        rows = [dict(_m(taxid=str(50 + i), rank="genus", terminus_ct_n=1000, terminus_ga_n=1000)) for i in range(3)]
        assert library_reference(rows, _ctx())[0] < 0.02

    def test_low_obs_rows_ignored(self):
        rows = [dict(_m(taxid=str(50 + i), rank="species", terminus_ct_n=100, terminus_ga_n=100)) for i in range(3)]
        assert library_reference(rows, _ctx())[0] < 0.02

    def test_negative_control_rows_ignored(self):
        rows = self._rows(2, is_negative_control=True)
        assert library_reference(rows, _ctx())[0] < 0.02

    def test_root_row_counts(self):
        rows = self._rows(0) + [dict(_m(taxid="1", rank="no rank", terminus_ct_n=80000, terminus_ga_n=80000))]
        assert library_reference(rows, _ctx())[0] >= 0.02


# ── eco badge ────────────────────────────────────────────────────────────────
class TestEco:
    def test_states(self):
        c = _ctx(regional_provided=True)
        assert eco_context({"plausibility_category": "fossil_native"}, c)[:2] == ("supported", "eco: fossil, native")
        assert eco_context({"plausibility_category": "extant_nearby_region"}, c)[1] == "eco: GBIF, nearby"
        assert eco_context({"plausibility_category": "fossil_native", "fos_support": True}, c)[1].endswith("+ fossil table")
        assert eco_context({"plausibility_category": "genus_only_neutral"}, c)[0] == "neutral"
        assert eco_context({"plausibility_category": "implausible_fossil_range"}, c)[0] == "implausible"
        # eco_checked True: plausibility ran and found nothing -> "no record"
        assert eco_context({"eco_checked": True}, c)[:2] == ("no_record", "eco: no record")
        # eco_checked False (new file, taxon outside the plausibility step) and absent (legacy)
        # both read "not checked", never "no record"; the tooltips tell them apart
        st_f = eco_context({"eco_checked": False}, c)
        st_a = eco_context({}, c)
        assert st_f[:2] == ("not_checked", "eco: not checked") and st_a[:2] == ("not_checked", "eco: not checked")
        assert st_f[2] != st_a[2] and "before the 'checked' flag" in st_a[2]
        assert "no record" not in st_f[1] + st_a[1]
        assert eco_context({}, _ctx(regional_provided=False))[:2] == ("not_provided", "eco: not provided")
        assert eco_context({}, _ctx())[:2] == ("not_provided", "eco: not provided")

    def test_gate_line_not_on_face_and_no_zone_in_badge(self):
        p = spoke_panel(_m(composite_authenticity=0.33), _ctx(**DAMAGED_LIB))
        assert p.gate_text.startswith("gate:") and "gate" not in p.eco_text and "gate" not in p.c_text + p.a_text


class TestV5Display:
    def test_c_partial_when_coverage_na(self):
        m = _m(evidence_reads=0)             # no coordinate evidence -> Coverage N/A
        c = _ctx(**DAMAGED_LIB)
        v = _all(m, c)[0]
        assert isn(v[COV])
        res = ca_scores(v, m, c)
        assert not isn(res.C) and spoke_panel(m, c).ca.c_partial
        assert res.c_partial and any("without Coverage" in n for n in res.notes)
        ok = ca_scores(_all(_m(), c)[0], _m(), c)
        assert not ok.c_partial

    def test_c_partial_forced(self):
        v = [1.0, NAN, 0.9, 0.9, NAN, 0.9, 0.9]
        res = ca_scores(v, {}, _ctx())
        assert res.c_partial and not isn(res.C)

    def test_half_udg_damage_wedge_is_muted_not_zone_coloured(self):
        p = spoke_panel(_m(), _ctx(udg_treatment="half", **DAMAGED_LIB))
        assert p.damage_muted and p.ca.damage_state == "na" and p.labels[DMG].endswith("(not judged)")
        assert any("half UDG" in n for n in p.notes)
        # and a fully measurable damaged library is NOT muted
        assert not spoke_panel(_m(), _ctx(**DAMAGED_LIB)).damage_muted

    def test_blank_only_low_a_gets_note(self):
        c = _ctx(has_negative_control=True, udg_treatment="full", **DAMAGED_LIB)
        m = _m(blank_rate_ratio=200.0, negative_weighted_reads=3.0)
        res = ca_scores(_all(m, c)[0], m, c)
        assert res.basis == "blank only" and (res.capped or "blank-enriched" in " ".join(res.notes) or res.A >= 0.2)

    def test_stale_wording_gone(self):
        import pathlib
        import re
        root = pathlib.Path(__file__).resolve().parents[1]
        for rel in ("docs/PAPER_SUPPLEMENT.md", "docs/PAPER_DRAFT.md"):
            if not (root / rel).exists():  # docs/PAPER_*.md are gitignored (internal): absent in a fresh clone
                continue
            txt = (root / rel).read_text(encoding="utf-8")
            assert not re.search(r"RELIC score|gate line|capped at orange", txt, re.I), rel


# ── display order ────────────────────────────────────────────────────────────
class TestOrder:
    def test_data_order_unchanged_and_display_order(self):
        assert SPOKE_NAMES[0] == "Damage" and SPOKE_NAMES[4] == "Blank ctrl"
        assert SPOKE_DISPLAY_ORDER[:2] == ["Damage", "Blank ctrl"] and set(SPOKE_DISPLAY_ORDER) == set(SPOKE_NAMES)

    def test_angles(self):
        step = 360 / 7
        assert spoke_angle_deg("Damage") == pytest.approx(-step / 2)
        assert spoke_angle_deg("Blank ctrl") == pytest.approx(step / 2)
        assert spoke_angle_deg("Posterior") == pytest.approx(180.0)
        assert spoke_angle_deg("Identity") == pytest.approx(282.857, abs=1e-2)
        assert a_sector_deg() == pytest.approx((-step, step))
        assert {n for n in SPOKE_NAMES if SPOKE_GROUP[n] == "A"} == {"Damage", "Blank ctrl"}
        # A sector contains exactly the two A spokes
        lo, hi = a_sector_deg()
        inside = {n for n in SPOKE_NAMES if lo < (spoke_angle_deg(n) + 180) % 360 - 180 < hi}
        assert inside == {"Damage", "Blank ctrl"}


# ── parity / gate invariance / exports ───────────────────────────────────────
def _taxonomy(tmp_path):
    from fillet.taxonomy import Taxonomy
    (tmp_path / "nodes.dmp").write_text(
        "1\t|\t1\t|\tno rank\t|\n10\t|\t1\t|\tfamily\t|\n11\t|\t10\t|\tgenus\t|\n12\t|\t11\t|\tspecies\t|\n")
    (tmp_path / "names.dmp").write_text(
        "1\t|\tall\t|\t\t|\tscientific name\t|\n10\t|\tFamF\t|\t\t|\tscientific name\t|\n"
        "11\t|\tGenG\t|\t\t|\tscientific name\t|\n12\t|\tSpS\t|\t\t|\tscientific name\t|\n")
    return Taxonomy.from_paths(nodes=str(tmp_path / "nodes.dmp"), names=str(tmp_path / "names.dmp"))


def _summary(**kw):
    from fillet.relic_lca import TaxonSummary
    base = _m(**kw)
    base.setdefault("composite_authenticity", 0.3)
    return TaxonSummary(**{k: v for k, v in base.items()})


def _find(node, taxid):
    if str(node.get("taxid")) == taxid:
        return node
    for ch in node.get("children", []):
        r = _find(ch, taxid)
        if r:
            return r
    return None


class TestParityAndExports:
    def test_pdf_equals_gui_equals_stored(self, tmp_path):
        from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite
        tax = _taxonomy(tmp_path)
        s = _summary(blank_rate_ratio=0.0, negative_weighted_reads=0.0)
        ctxs = contexts_for_summaries([s])
        annotate_display_scores([s], ctxs)
        db = tmp_path / "v.sqlite"
        write_viewer_sqlite(db, tax, [], [s])
        node = _find(ViewerDB(db).payload()["tree"], "12")["metrics"]
        gui_ctx = context_from_fillet_connection(sqlite3.connect(str(db)))
        pdf = spoke_panel(dataclasses.asdict(s), ctxs["S1"])
        gui = spoke_panel(node, gui_ctx)
        assert pdf.c_text == gui.c_text and pdf.a_text == gui.a_text
        assert pdf.ca.basis == gui.ca.basis and pdf.ca.damage_state == gui.ca.damage_state
        assert pdf.eco_text == gui.eco_text
        assert s.display_relic_C == pytest.approx(pdf.ca.C) and s.display_relic_A == pytest.approx(pdf.ca.A)
        assert s.display_relic_A_basis == pdf.ca.basis and s.display_relic_A_damage_state == pdf.ca.damage_state
        assert s.display_eco_context == pdf.eco_text and s.display_relic_CA == pytest.approx(pdf.ca.ca)
        # the viewer sqlite carries the stored display_* keys (and payload() does not recompute/pool them)
        con = sqlite3.connect(str(db))
        import json
        mj = json.loads(con.execute("select metrics_json from summary where taxid='12'").fetchone()[0])
        assert mj["display_relic_C"] == pytest.approx(s.display_relic_C) and "display_eco_context" in mj

    @staticmethod
    def _blank_run(tmp_path, samples, b=3.0, ratio=3.0, **sp_kw):
        """write -> ViewerDB.payload() for a run WITH a blank sample (relic_lca stores the same
        pooled blank count on every row, incl. the blank sample's own)."""
        from fillet.taxonomy import Taxonomy
        from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite
        (tmp_path / "nodes.dmp").write_text(
            "1\t|\t1\t|\tno rank\t|\n10\t|\t1\t|\tfamily\t|\n11\t|\t10\t|\tgenus\t|\n"
            "12\t|\t11\t|\tspecies\t|\n13\t|\t11\t|\tspecies\t|\n14\t|\t11\t|\tspecies\t|\n")
        (tmp_path / "names.dmp").write_text("".join(
            f"{t}\t|\tN{t}\t|\t\t|\tscientific name\t|\n" for t in (1, 10, 11, 12, 13, 14)))
        tax = Taxonomy.from_paths(nodes=str(tmp_path / "nodes.dmp"), names=str(tmp_path / "names.dmp"))

        def S(sid, taxid, rank, **kw):
            return _summary(taxid=str(taxid), rank=rank, sample_id=sid, name=f"N{taxid}", **kw)

        summ = []
        for sid in samples:
            summ.append(S(sid, 1, "no rank", cumulative_hard_reads=60000, direct_hard_reads=0,
                          terminus_ct_n=80000, terminus_ga_n=80000, negative_weighted_reads=0.0))
            for t in (13, 14):
                summ.append(S(sid, t, "species", negative_weighted_reads=0.0))
            summ.append(S(sid, 12, "species", cumulative_hard_reads=1000, direct_hard_reads=1000,
                          cumulative_weighted_reads=1000, direct_weighted_reads=1000,
                          negative_weighted_reads=b, blank_rate_ratio=ratio, **sp_kw))
        summ.append(S("BLK", 12, "species", cumulative_hard_reads=int(b), direct_hard_reads=int(b),
                      cumulative_weighted_reads=b, direct_weighted_reads=b, negative_weighted_reads=b,
                      blank_rate_ratio=0.0, is_negative_control=True, terminus_ct_n=10, terminus_ga_n=10))
        # W23: the synthetic viewer file records no last_whole_read, which the GUI context now
        # reads as local (-T 0, a pre -T 1 file), so the run context uses the same mode.
        ctxs = contexts_for_summaries(summ, alignment_mode=False, negative_samples=["BLK"])
        annotate_display_scores(summ, ctxs)
        db = tmp_path / f"v_{len(samples)}.sqlite"
        write_viewer_sqlite(db, tax, [], summ)
        node = _find(ViewerDB(db).payload()["tree"], "12")["metrics"]
        gctx = context_from_fillet_connection(sqlite3.connect(str(db)))
        s1 = [s for s in summ if s.sample_id == samples[0] and s.taxid == "12"][0]
        return summ, ctxs, s1, node, gctx

    def test_blank_run_sample_plus_blank_pdf_equals_gui_equals_stored(self, tmp_path):
        """H1 regression: the GUI used to sum the pooled blank count over samples incl. the blank
        (b=3 -> 6, s=1000 -> 1003): GUI A 0.48 vs PDF 0.58."""
        summ, ctxs, s1, node, gctx = self._blank_run(tmp_path, ["S1"])
        pdf = spoke_panel(dataclasses.asdict(s1), ctxs["S1"])
        gui = spoke_panel(node, gctx)
        assert pdf.details["Blank ctrl"]["b"] == 3.0 and gui.details["Blank ctrl"]["b"] == 3.0
        assert gui.details["Blank ctrl"]["s"] == pdf.details["Blank ctrl"]["s"] == 1000.0
        assert gui.values == pytest.approx(pdf.values, nan_ok=True)
        assert gui.ca.A == pytest.approx(pdf.ca.A) and gui.ca.C == pytest.approx(pdf.ca.C)
        assert s1.display_relic_A == pytest.approx(pdf.ca.A) == pytest.approx(gui.ca.A)
        assert gui.a_text == pdf.a_text and gui.c_text == pdf.c_text and gui.eco_text == pdf.eco_text

    def test_blank_run_merged_two_samples_plus_blank(self, tmp_path):
        """Merged 2-sample + blank node: the blank count is the pooled count (max, not 3 x b) and the
        blank sample's own reads do not enter the sample-read term; A equals the stored value."""
        summ, ctxs, s1, node, gctx = self._blank_run(tmp_path, ["S1", "S2"])
        pdf = spoke_panel(dataclasses.asdict(s1), ctxs["S1"])
        gui = spoke_panel(node, gctx)
        assert gui.details["Blank ctrl"]["b"] == 3.0            # not 9
        assert gui.details["Blank ctrl"]["s"] == 2000.0         # two samples, blank sample excluded (not 2003)
        assert gui.values[BLK] == pytest.approx(pdf.values[BLK], abs=0.01)
        assert gui.ca.A == pytest.approx(pdf.ca.A, abs=0.01) and gui.ca.A == pytest.approx(s1.display_relic_A, abs=0.01)
        assert not gui.ca.capped

    def test_blank_only_sample_pool_keeps_blank_count(self):
        from fillet.authenticity_spokes import pool_sample_metrics
        out = pool_sample_metrics({"B": {"is_negative_control": True, "hard_reads": 4, "negative_weighted_reads": 4.0,
                                          "weighted_reads": 4.0}})
        assert out["negative_weighted_reads"] == 4.0 and "display_hard_reads" not in out

    def test_payload_eco_checked_tristate(self, tmp_path):
        """eco_checked reaches payload(): True when any sample checked, False when the key exists
        but is False (not checked), ABSENT on legacy files (distinguishable)."""
        for flag, expect in ((True, "eco: no record"), (False, "eco: not checked")):
            sub = tmp_path / str(flag)
            sub.mkdir()
            _s, _c, _s1, node, gctx = self._blank_run(sub, ["S1"], eco_checked=flag)
            assert node.get("eco_checked") is flag
            assert spoke_panel(node, _ctx(regional_provided=True)).eco_text == expect
        legacy = dict(node)
        legacy.pop("eco_checked", None)
        legacy["by_sample"] = {k: {kk: vv for kk, vv in (v or {}).items() if kk != "eco_checked"}
                               for k, v in (node.get("by_sample") or {}).items()}
        assert "eco_checked" not in legacy
        pl = spoke_panel(legacy, _ctx(regional_provided=True))
        assert pl.eco_text == "eco: not checked" and "before the 'checked' flag" in pl.eco_tooltip

    def test_taxon_summary_field_order_and_names(self):
        from fillet.relic_lca import TaxonSummary
        names = [f.name for f in dataclasses.fields(TaxonSummary)]
        # W11 + W210 (tier_guard_reason): 9 additive evidence-tier / assembly-coverage fields follow the display_* block
        assert names[-9:] == ["tier_scheme", "tier_lines_met", "tier_lines_assessable", "tier_lines_detail",
                              "authenticity_tier_legacy", "coarse_cov_ge1", "coarse_cov_ge3", "coarse_ref_len", "tier_guard_reason"]
        names = names[:-9]
        assert names[-7:] == ["eco_checked", "display_relic_C", "display_relic_A", "display_relic_A_basis",
                              "display_relic_A_damage_state", "display_relic_CA", "display_eco_context"]
        comp = [n for n in names if n.startswith("composite_")]
        assert not (set(comp) & {n for n in names if n.startswith("display_")})

    def test_rows_export_ends_with_display_columns(self):
        from fillet.relic_lca import summaries_to_rows
        keys = list(summaries_to_rows([_summary()])[0].keys())
        # W11 + W210 (tier_guard_reason): the 9 additive evidence-tier / assembly-coverage columns come after the display_* block
        assert keys[-9:] == ["tier_scheme", "tier_lines_met", "tier_lines_assessable", "tier_lines_detail",
                             "authenticity_tier_legacy", "coarse_cov_ge1", "coarse_cov_ge3", "coarse_ref_len", "tier_guard_reason"]
        keys = keys[:-9]
        assert keys[-6:] == ["display_relic_C", "display_relic_A", "display_relic_A_basis",
                             "display_relic_A_damage_state", "display_relic_CA", "display_eco_context"]

    def test_docs_wording(self):
        assert "one line of evidence, not the whole story" in SPOKE_DOCS["C"]
        for k, v in SPOKE_DOCS.items():
            assert "RELIC Score" not in v, k


# ── Qt smoke ─────────────────────────────────────────────────────────────────
class TestQtSmoke:
    @pytest.fixture(scope="class")
    def app(self):
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from qtpy.QtWidgets import QApplication
        return QApplication.instance() or QApplication([])

    def test_header_tokens_and_na(self, app):
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        w.resize(340, 240)
        w.set_node(_m(), "x", _ctx(**DAMAGED_LIB))
        assert w._c_text.startswith("C ") and w._a_text.startswith("A ")
        w.grab()
        w.set_node(_m(**UNDAMAGED), "x", _ctx())
        assert w._a_text == "A —" and "RELIC Score" not in " ".join([w._c_text, w._a_text, w._basis_text, w._eco_text])
        pm = w.grab()
        assert not pm.isNull()
        w.set_nodes([_m(), _m(**UNDAMAGED)], _ctx(**DAMAGED_LIB))
        assert w._basis_text == "(average of selection)"
        w.grab()

    @pytest.mark.parametrize("r", [5, 8, 18])
    def test_mini_glyph_paints(self, app, r):
        from qtpy.QtGui import QColor, QPainter, QPixmap
        import fillet.gui.tree_graphics as tg
        m, c = _m(), _ctx(**DAMAGED_LIB)
        node = tg._NodeItem.__new__(tg._NodeItem)
        node._spider_vals = tg._spider_metrics_to_values(m, c)
        node._spider_ca = tg._ca_scores(node._spider_vals, m, c)
        node._spider_dmg_muted = False
        node._auth_tier = 2
        node._color = QColor("#50b840")
        pm = QPixmap(60, 60)
        pm.fill(QColor("#000000"))
        p = QPainter(pm)
        p.translate(30, 30)
        tg._NodeItem._draw_spider_node(node, p, r)
        p.end()


# ── PDF text fit ─────────────────────────────────────────────────────────────
def _page(names, ctxs=None, slen=16569, acc="NC_012920.1|taxid:9606-mitochondrion-very-long-accession-name"):
    import matplotlib
    matplotlib.use("Agg")
    from fillet.damage_plots import render_damage_fld_page
    rows = []
    for i, nm in enumerate(names):
        s = _summary(name=nm, cumulative_hard_reads=480600, plausibility_category="fossil_native", fos_support=True)
        cov = {"depth": [3, 5, 0, 7] * 50, "slen": slen, "accession": acc, "bin_breadth_pct": 98.0,
               "base_breadth_pct": 25.0, "mean_base_depth": 0.3, "max_gap_pct": 17.0}
        data = {"ct_5p": [0.1] * 25, "ga_3p": [0.1] * 25, "lengths": [40, 50, 60], "coverage": cov,
                "ctx": (ctxs[i] if ctxs else _ctx(has_negative_control=True, regional_provided=True, **DAMAGED_LIB)),
                "assembly_note": "Coverage class A assembly candidate — recommended reference: " + acc}
        rows.append((s, data))
    return render_damage_fld_page(rows, "t")


def _boxes(fig):
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    out = []
    for ax in fig.axes:
        arts = getattr(ax, "_relic_text_artists", None)
        if arts:
            out.append((ax, [(t, t.get_window_extent(rend)) for t in arts if t.get_visible() and t.get_text().strip()]))
    return out, rend


@pytest.mark.parametrize("names", [
    ["Candidatus Pseudothioglobus singularis", "Cylindrospermopsis raciborskii", "Xanthomonas albilineans",
     "Candidatus Pseudothioglobus singularis subsp. extraordinarily longus"],
    ["A", "B", "C"],
])
def test_pdf_spoke_panel_text_fits_without_overlap(names):
    import matplotlib.pyplot as plt
    ctxs = [_ctx(has_negative_control=True, regional_provided=bool(i % 2), **DAMAGED_LIB) for i in range(len(names))]
    # row 1: blank-capped, row 2: all N/A-ish (full UDG)
    ctxs[0] = dataclasses.replace(ctxs[0], udg_treatment="full")
    fig = _page(names, ctxs)
    boxes, rend = _boxes(fig)
    W, H = fig.bbox.width, fig.bbox.height
    assert len(boxes) == len(names)
    for ax, bl in boxes:
        for t, b in bl:
            assert b.x0 >= -0.5 and b.y0 >= -0.5 and b.x1 <= W + 0.5 and b.y1 <= H + 0.5, t.get_text()
        for i in range(len(bl)):
            for j in range(i + 1, len(bl)):
                a, b = bl[i][1], bl[j][1]
                assert not (a.x0 < b.x1 - 0.5 and b.x0 < a.x1 - 0.5 and a.y0 < b.y1 - 0.5 and b.y0 < a.y1 - 0.5), \
                    (bl[i][0].get_text(), bl[j][0].get_text())
        # no spoke-panel text over a neighbouring plot's title/text
        for other in fig.axes:
            if other is ax or getattr(other, "_relic_text_artists", None):
                continue
            for o in [other._left_title, other.title] + list(other.texts):
                if not o.get_text().strip():
                    continue
                ob = o.get_window_extent(rend)
                for t, b in bl:
                    assert not (b.x0 < ob.x1 - 0.5 and ob.x0 < b.x1 - 0.5 and b.y0 < ob.y1 - 0.5 and ob.y0 < b.y1 - 0.5), \
                        (t.get_text(), o.get_text()[:30])
    # coverage titles are never wider than their plot, tick labels never collide
    for ax in fig.axes:
        if ax.get_xlabel().startswith("Position along reference"):
            assert ax._left_title.get_window_extent(rend).x1 <= ax.get_window_extent(rend).x1 + 1.0
            labs = [t.get_window_extent(rend) for t in ax.get_xticklabels() if t.get_text()]
            assert all(a.x1 <= b.x0 - 1.0 for a, b in zip(labs, labs[1:]))
    plt.close(fig)


@pytest.mark.parametrize("slen", [16569, 62000, 5_000_000, 12_400_000])
def test_pdf_coverage_axis_is_human_readable(slen):
    import matplotlib.pyplot as plt
    fig = _page(["Taxon"], slen=slen, acc="NZ_CP012345.1|taxid:562")
    fig.canvas.draw()
    for ax in fig.axes:
        if ax.get_xlabel().startswith("Position along reference"):
            labs = [t.get_text() for t in ax.get_xticklabels() if t.get_text()]
            assert labs and not any("E" in x for x in labs) and labs[0] == "0"
    plt.close(fig)
