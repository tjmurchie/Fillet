"""Tests for blank fraction computation, sample roles, and TSV round-trip coercion."""

from pathlib import Path

import pytest

from fillet.config import load_config
from fillet.relic_lca import ReadAssignment, TaxonSummary, summarize_assignments
from fillet.taxonomy import Taxon, Taxonomy

BASE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"


def _make_assignment(read_id, sample_id, taxid, posterior=0.9, damage=0.0):
    return ReadAssignment(
        read_id=read_id,
        sample_id=sample_id,
        assigned_taxid=taxid,
        assigned_name="test",
        assigned_rank="species",
        posterior=posterior,
        entropy=0.1,
        status="assigned",
        reason="test",
        n_hits_raw=2,
        n_hits_used=2,
        best_hit_taxid=taxid,
        best_hit_name="test",
        best_bitscore=150.0,
        best_pident=99.0,
        best_qcov=1.0,
        damage_ct_5p=damage,
        damage_ga_3p=damage * 0.5,
        damage_score=damage * 0.75,
    )


# ---------------------------------------------------------------------------
# Blank fraction / negative control detection
# ---------------------------------------------------------------------------

class TestBlankFraction:
    def setup_method(self):
        self.tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        self.cfg = load_config(None)
        self.cfg["summary"]["min_direct_reads_for_output"] = 1

    def test_blank_fraction_zero_without_blanks(self):
        """Without blank samples, blank_fraction should be 0 for all taxa."""
        assignments = [
            _make_assignment("r1", "sample1", "9"),
            _make_assignment("r2", "sample1", "9"),
        ]
        summaries = summarize_assignments(self.tax, assignments, config=self.cfg)
        for s in summaries:
            assert s.blank_fraction == pytest.approx(0.0)

    def test_blank_fraction_with_blank_sample(self):
        """Taxon present in blank should have non-zero blank_fraction in real sample."""
        taxid = "9"
        assignments = [
            _make_assignment("r1", "sample1", taxid, posterior=0.9),
            _make_assignment("r2", "sample1", taxid, posterior=0.9),
            _make_assignment("b1", "blank1", taxid, posterior=0.8),
        ]
        sample_roles = {"blank1": "blank"}
        summaries = summarize_assignments(
            self.tax, assignments, sample_roles=sample_roles, config=self.cfg
        )
        sample1_bison = [s for s in summaries if s.sample_id == "sample1" and s.taxid == taxid]
        assert sample1_bison, "Expected a summary row for sample1/Bison"
        bf = sample1_bison[0].blank_fraction
        assert bf > 0.0, "blank_fraction should be positive when blank reads exist"
        assert bf < 1.0, "blank_fraction should not be 1 (sample has more reads than blank)"

    def test_blank_fraction_flagged_in_summaries(self):
        """Taxa overlapping with blank should have negative_control_overlap flag."""
        taxid = "9"
        assignments = [
            _make_assignment("r1", "sample1", taxid),
            _make_assignment("b1", "blank1", taxid),
        ]
        sample_roles = {"blank1": "blank"}
        summaries = summarize_assignments(
            self.tax, assignments, sample_roles=sample_roles, config=self.cfg
        )
        sample_rows = [s for s in summaries if s.sample_id == "sample1" and s.taxid == taxid]
        assert sample_rows, "Expected summary row for sample1"
        assert "negative_control_overlap" in sample_rows[0].flags

    def test_blank_sample_not_flagged_for_its_own_reads(self):
        """The blank sample itself should not get negative_control_overlap for its own reads."""
        taxid = "9"
        assignments = [
            _make_assignment("r1", "sample1", taxid),
            _make_assignment("b1", "blank1", taxid),
        ]
        sample_roles = {"blank1": "blank"}
        summaries = summarize_assignments(
            self.tax, assignments, sample_roles=sample_roles, config=self.cfg
        )
        blank_rows = [s for s in summaries if s.sample_id == "blank1" and s.taxid == taxid]
        for row in blank_rows:
            assert "negative_control_overlap" not in row.flags

    def test_blank_fraction_is_blank_weighted_over_total(self):
        """blank_fraction = blank_weighted / (sample_weighted + blank_weighted)."""
        taxid = "9"
        # 3 reads in sample at 0.9 posterior (weighted = 2.7)
        # 1 read in blank at 0.6 posterior (weighted = 0.6)
        # expected blank_fraction ≈ 0.6 / 3.3 ≈ 0.182
        assignments = [
            _make_assignment("r1", "sample1", taxid, posterior=0.9),
            _make_assignment("r2", "sample1", taxid, posterior=0.9),
            _make_assignment("r3", "sample1", taxid, posterior=0.9),
            _make_assignment("b1", "blank1", taxid, posterior=0.6),
        ]
        sample_roles = {"blank1": "blank"}
        summaries = summarize_assignments(
            self.tax, assignments, sample_roles=sample_roles, config=self.cfg
        )
        rows = [s for s in summaries if s.sample_id == "sample1" and s.taxid == taxid]
        assert rows, "Expected summary row"
        row = rows[0]
        assert row.negative_weighted_reads == pytest.approx(0.6, abs=0.05)
        assert row.blank_fraction == pytest.approx(0.6 / 3.3, abs=0.01)
        # per-read rates differ (blank 0.6/1 read vs sample 2.7/3 reads)
        assert row.blank_rate_ratio == pytest.approx(0.6 / (row.cumulative_weighted_reads / 3), abs=0.01)


# ---------------------------------------------------------------------------
# TSV round-trip: _coerce_assignment_row handles new damage/em_refined fields
# ---------------------------------------------------------------------------

class TestTSVRoundtrip:
    def test_damage_fields_survive_tsv_roundtrip(self):
        """damage_ct_5p, damage_ga_3p, damage_score survive write/read cycle."""
        from fillet.relic_lca import assignments_to_rows
        from fillet.cli import _coerce_assignment_row

        a = _make_assignment("r1", "s1", "9", damage=0.75)
        a.damage_ct_5p = 0.8
        a.damage_ga_3p = 0.4
        a.damage_score = 0.6

        row_dict = assignments_to_rows([a])[0]
        # Convert all values to strings as TSV would produce
        str_row = {k: str(v) for k, v in row_dict.items()}
        reloaded = _coerce_assignment_row(str_row)

        assert reloaded.damage_ct_5p == pytest.approx(0.8)
        assert reloaded.damage_ga_3p == pytest.approx(0.4)
        assert reloaded.damage_score == pytest.approx(0.6)

    def test_em_refined_field_survives_tsv_roundtrip(self):
        """em_refined int field survives TSV write/read cycle."""
        from fillet.relic_lca import assignments_to_rows
        from fillet.cli import _coerce_assignment_row

        a = _make_assignment("r1", "s1", "9")
        a.em_refined = 1

        row_dict = assignments_to_rows([a])[0]
        str_row = {k: str(v) for k, v in row_dict.items()}
        reloaded = _coerce_assignment_row(str_row)

        assert reloaded.em_refined == 1

    def test_none_optional_fields_survive_tsv_roundtrip(self):
        """Optional fields like best_slen=None survive as None after TSV round-trip."""
        from fillet.relic_lca import assignments_to_rows
        from fillet.cli import _coerce_assignment_row

        a = _make_assignment("r1", "s1", "9")
        assert a.best_slen is None

        row_dict = assignments_to_rows([a])[0]
        str_row = {k: str(v) for k, v in row_dict.items()}
        reloaded = _coerce_assignment_row(str_row)

        assert reloaded.best_slen is None


# ---------------------------------------------------------------------------
# EM streaming (em_iterations=0 should stream, not buffer)
# ---------------------------------------------------------------------------

class TestQualityFlags:
    """Tests for quality flags set in summarize_assignments."""

    def setup_method(self):
        taxa = {
            "1": Taxon("1", "1", "no rank", "root"),
            "2": Taxon("2", "1", "superkingdom", "Bacteria"),
            "9": Taxon("9", "2", "species", "Test species"),
        }
        self.tax = Taxonomy(taxa)
        self.cfg = load_config(None)
        self.cfg["summary"]["min_direct_reads_for_output"] = 1

    def test_conflicted_reads_present_flag(self):
        """When any assignment has 'conflicted' in status, flag should be set."""
        assignments = [
            _make_assignment("r1", "s1", "9"),
            _make_assignment("r2", "s1", "9"),
        ]
        assignments[0].status = "conflicted_cross_clade"
        rows = summarize_assignments(self.tax, assignments, config=self.cfg)
        row = next(r for r in rows if r.taxid == "9" and r.sample_id == "s1")
        assert "conflicted_reads_present" in row.flags

    def test_no_conflicted_flag_when_all_assigned(self):
        """When no reads are conflicted, flag should not be set."""
        assignments = [
            _make_assignment("r1", "s1", "9"),
            _make_assignment("r2", "s1", "9"),
        ]
        rows = summarize_assignments(self.tax, assignments, config=self.cfg)
        row = next(r for r in rows if r.taxid == "9" and r.sample_id == "s1")
        assert "conflicted_reads_present" not in row.flags


class TestNegativeRoleAliases:
    """'negative' role alias must behave identically to 'blank' role."""

    def setup_method(self):
        self.tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        self.cfg = load_config(None)
        self.cfg["summary"]["min_direct_reads_for_output"] = 1

    def test_negative_role_marks_sample_as_control(self):
        taxid = "9"
        assignments = [
            _make_assignment("r1", "sample1", taxid, posterior=0.9),
            _make_assignment("b1", "neg1", taxid, posterior=0.8),
        ]
        # Use "negative" role (not "blank")
        summaries = summarize_assignments(
            self.tax, assignments, sample_roles={"neg1": "negative"}, config=self.cfg
        )
        sample_rows = [s for s in summaries if s.sample_id == "sample1" and s.taxid == taxid]
        assert sample_rows, "Expected row for sample1"
        assert "negative_control_overlap" in sample_rows[0].flags

    def test_blank_role_and_negative_role_both_contribute(self):
        """Multiple negative controls from both 'blank' and 'negative' roles."""
        taxid = "9"
        assignments = [
            _make_assignment("r1", "sample1", taxid, posterior=0.9),
            _make_assignment("b1", "blank1", taxid, posterior=0.5),
            _make_assignment("n1", "neg1", taxid, posterior=0.4),
        ]
        summaries = summarize_assignments(
            self.tax, assignments,
            sample_roles={"blank1": "blank", "neg1": "negative"},
            config=self.cfg,
        )
        rows = [s for s in summaries if s.sample_id == "sample1" and s.taxid == taxid]
        assert rows
        # Both blank and negative contribute to neg_weighted_reads
        assert rows[0].negative_weighted_reads == pytest.approx(0.9, abs=0.05)


# ---------------------------------------------------------------------------
# _coerce_summary_row TSV round-trip
# ---------------------------------------------------------------------------

class TestCoerceSummaryRow:
    def test_basic_fields_survive_roundtrip(self):
        from fillet.relic_lca import summaries_to_rows, TaxonSummary
        from fillet.cli import _coerce_summary_row

        s = TaxonSummary(
            taxid="9", name="Bison bison", rank="species", sample_id="s1",
            cumulative_hard_reads=10, cumulative_weighted_reads=9.5,
            mean_posterior=0.95, blank_fraction=0.1, flags="test_flag",
        )
        row_dict = summaries_to_rows([s])[0]
        str_row = {k: str(v) for k, v in row_dict.items()}
        reloaded = _coerce_summary_row(str_row)

        assert reloaded.taxid == "9"
        assert reloaded.name == "Bison bison"
        assert reloaded.cumulative_hard_reads == 10
        assert reloaded.cumulative_weighted_reads == pytest.approx(9.5)
        assert reloaded.mean_posterior == pytest.approx(0.95)
        assert reloaded.blank_fraction == pytest.approx(0.1)
        assert reloaded.flags == "test_flag"

    def test_missing_fields_default_to_zero(self):
        from fillet.cli import _coerce_summary_row
        # Only required string fields provided
        reloaded = _coerce_summary_row({
            "taxid": "9", "name": "Bison bison", "rank": "species", "sample_id": "s1",
        })
        assert reloaded.cumulative_hard_reads == 0
        assert reloaded.cumulative_weighted_reads == pytest.approx(0.0)

    def test_absent_column_keeps_the_dataclass_default_not_zero(self):
        """An older TSV that predates a column must load that field at its
        dataclass default; a 1.0-default weight loaded as 0.0 would silently
        change downstream scoring."""
        from fillet.cli import _coerce_assignment_row, _coerce_summary_row
        from fillet.relic_lca import TaxonSummary

        reloaded = _coerce_summary_row({
            "taxid": "9", "name": "Bison bison", "rank": "species", "sample_id": "s1",
        })
        defaults = TaxonSummary(taxid="9", name="Bison bison", rank="species", sample_id="s1")
        assert reloaded.mean_hit_uniqueness == 1.0
        assert reloaded.eco_implausibility_weight == 1.0
        assert reloaded.locus_breakdown_json == defaults.locus_breakdown_json

        a = _make_assignment("r1", "s1", "9")
        from fillet.relic_lca import assignments_to_rows
        row = {k: str(v) for k, v in assignments_to_rows([a])[0].items()}
        row.pop("best_barcode_weight", None)
        row.pop("mean_hit_uniqueness", None)
        got = _coerce_assignment_row(row)
        assert got.best_barcode_weight == 1.0
        assert got.mean_hit_uniqueness == 1.0

    def test_present_but_empty_column_still_coerces(self):
        from fillet.cli import _coerce_summary_row

        reloaded = _coerce_summary_row({
            "taxid": "9", "name": "Bison bison", "rank": "species", "sample_id": "s1",
            "cumulative_hard_reads": "", "mean_hit_uniqueness": "0.25",
        })
        assert reloaded.cumulative_hard_reads == 0
        assert reloaded.mean_hit_uniqueness == pytest.approx(0.25)


class TestCoerceRowPerformance:
    """`fillet view`/`fillet deconvolve` coerce every TSV row; resolving the
    dataclass type hints per row made million-row files take minutes."""

    def test_twenty_thousand_rows_coerce_quickly(self):
        import time
        from fillet.relic_lca import summaries_to_rows, TaxonSummary
        from fillet.cli import _coerce_summary_row

        s = TaxonSummary(taxid="9", name="Bison bison", rank="species", sample_id="s1",
                         cumulative_hard_reads=10, composite_authenticity=0.8)
        row = {k: str(v) for k, v in summaries_to_rows([s])[0].items()}
        _coerce_summary_row(row)  # warm-up
        start = time.perf_counter()
        for _ in range(20_000):
            _coerce_summary_row(row)
        elapsed = time.perf_counter() - start
        # Uncached this took ~12 s on the dev host; cached, under 1 s. The
        # bound is generous so a loaded machine does not make it flaky.
        assert elapsed < 5.0, f"20k rows took {elapsed:.2f}s"


class TestCoerceRowBoolAndFullFieldCoverage:
    """2026-10 audit finding: the previous coercion functions only explicitly
    handled a hand-picked allowlist of fields -- every other field, including
    every bool (TaxonSummary: 9, ReadAssignment: 2), round-tripped as a raw
    TSV string. Python's bool("False") == True, so every implausibility/
    suspicion flag `fillet view`/`fillet deconvolve` displayed would read as
    True regardless of its real value, and arithmetic/comparisons on the 35+
    un-coerced float fields (e.g. composite_authenticity) crashed with
    TypeError or silently compared lexicographically. These tests cover
    EVERY field via dataclasses.fields(), not just a hand-picked few, so a
    future regression to an incomplete allowlist would be caught."""

    def test_false_bool_summary_field_does_not_invert_to_true(self):
        from fillet.relic_lca import summaries_to_rows, TaxonSummary
        from fillet.cli import _coerce_summary_row

        s = TaxonSummary(
            taxid="9", name="Bison bison", rank="species", sample_id="s1",
            eco_support=False, eco_implausibility_flag=True,
        )
        row_dict = summaries_to_rows([s])[0]
        str_row = {k: str(v) for k, v in row_dict.items()}
        reloaded = _coerce_summary_row(str_row)

        assert reloaded.eco_support is False
        assert reloaded.eco_implausibility_flag is True

    def test_false_bool_assignment_field_does_not_invert_to_true(self):
        from fillet.relic_lca import assignments_to_rows
        from fillet.cli import _coerce_assignment_row

        a = _make_assignment("r1", "s1", "9")
        a.damage_computable = False
        a.is_barcode_dominant = True

        row_dict = assignments_to_rows([a])[0]
        str_row = {k: str(v) for k, v in row_dict.items()}
        reloaded = _coerce_assignment_row(str_row)

        assert reloaded.damage_computable is False
        assert reloaded.is_barcode_dominant is True

    def test_every_taxon_summary_field_round_trips_to_its_real_type(self):
        import dataclasses
        from fillet.relic_lca import summaries_to_rows, TaxonSummary
        from fillet.cli import _coerce_summary_row

        s = TaxonSummary(
            taxid="9", name="Bison bison", rank="species", sample_id="s1",
            cumulative_hard_reads=10, cumulative_weighted_reads=9.5,
            composite_authenticity=0.847293, mean_posterior=0.95,
            eco_support=True, coverage_terms_available=False,
            blank_rate_ratio=2.5,
        )
        row_dict = summaries_to_rows([s])[0]
        str_row = {k: str(v) for k, v in row_dict.items()}
        reloaded = _coerce_summary_row(str_row)

        for f in dataclasses.fields(TaxonSummary):
            original = getattr(s, f.name)
            got = getattr(reloaded, f.name)
            assert type(got) is type(original), (
                f"{f.name}: expected a {type(original).__name__}, got a {type(got).__name__} ({got!r})"
            )
        # Specifically confirm a previously-uncoerced float field is real, not
        # a string -- the actual crash symptom (comparing a string to a
        # float raises TypeError; sorting compares lexicographically).
        assert reloaded.composite_authenticity == pytest.approx(0.847293)
        assert reloaded.composite_authenticity > 0.5  # would raise TypeError if still a str
        assert reloaded.blank_rate_ratio == pytest.approx(2.5)

    def test_every_read_assignment_field_round_trips_to_its_real_type(self):
        import dataclasses
        from fillet.relic_lca import assignments_to_rows
        from fillet.cli import _coerce_assignment_row

        a = _make_assignment("r1", "s1", "9", damage=0.6)
        a.damage_computable = True
        a.mean_hit_uniqueness = 0.42
        row_dict = assignments_to_rows([a])[0]
        str_row = {k: str(v) for k, v in row_dict.items()}
        reloaded = _coerce_assignment_row(str_row)

        for f in dataclasses.fields(a):
            original = getattr(a, f.name)
            if original is None:
                continue  # Optional fields -- covered by the dedicated None test above
            got = getattr(reloaded, f.name)
            assert type(got) is type(original), (
                f"{f.name}: expected a {type(original).__name__}, got a {type(got).__name__} ({got!r})"
            )
        assert reloaded.mean_hit_uniqueness == pytest.approx(0.42)
        assert reloaded.mean_hit_uniqueness > 0.1  # would raise TypeError if still a str


def test_em_zero_streams_without_materializing():
    """With em_iterations=0, classify_groups_with_em should accept a plain generator."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    from fillet.io import iter_blast_hits, group_hits_by_read, read_fasta_lengths
    from fillet.relic_lca import RelicLCAClassifier

    qlens = read_fasta_lengths(BASE / "reads.fasta")
    clf = RelicLCAClassifier(tax, cfg)

    # Pass a one-time generator (not a list) — streaming mode should handle this
    def once_generator():
        hits = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="s"))
        yield from group_hits_by_read(hits)

    result = clf.classify_groups_with_em(once_generator(), sample_id="s", em_iterations=0)
    assert len(result) > 0
    assert all(a.assigned_taxid != "" for a in result)
