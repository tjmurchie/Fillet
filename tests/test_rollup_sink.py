"""Roll-up sink knobs (2026-11, Yukon garg_up discordance): both OFF by default and byte-identical when off.
  V1 evidence_filters_min_direct_reads: the stack/SES/coverage evidence filters judge a row only if it had at least N
     direct reads (before windows_rank_promote zeroes them); N=0 is the old behaviour.
  V2 rollup_to_direct_evidence_only: a removed taxon's reads roll to the nearest surviving ancestor THAT HAS DIRECT
     READS; the passthrough rows skipped on the way are removed ('rollup_no_direct_evidence'); with no
     direct-bearing ancestor the nearest survivor stays the target.
"""
import pytest

from fillet.config import load_config
from fillet.read_fate import resolve_final_taxid
from fillet.relic_lca import ReadAssignment, summarize_assignments
from fillet.taxonomy import Taxon, Taxonomy

EUK, MET = "2759", "33208"


def _tax():
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        EUK: Taxon(EUK, "1", "superkingdom", "Eukaryota"),
        MET: Taxon(MET, EUK, "kingdom", "Metazoa"),
        "100": Taxon("100", MET, "order", "OrdA"),
        "101": Taxon("101", "100", "family", "FamA"),
        "102": Taxon("102", "101", "genus", "GenA"),
        "103": Taxon("103", "102", "species", "GenA alpha"),
        "110": Taxon("110", "101", "genus", "GenB"),
        "111": Taxon("111", "110", "species", "GenB beta"),
        "120": Taxon("120", "101", "genus", "GenC"),
        "121": Taxon("121", "120", "species", "GenC gamma"),
    }
    t = Taxonomy(taxa)
    t._rebuild_children()
    return t


def _reads(taxid, n, tag="r", coords=False):
    out = []
    for i in range(n):
        kw = {}
        if coords:
            kw = dict(best_subject_id="ACC1", best_sstart=1000, best_send=1049, best_slen=100000)
        out.append(ReadAssignment(f"{tag}{taxid}_{i}", "s1", taxid, f"t{taxid}", "x", 1.0, 0.0, "assigned", "",
                                  1, 1, taxid, f"t{taxid}", 100.0, 99.0, 1.0, lca_taxid=taxid, **kw))
    return out


BASE = {"min_composite_authenticity": 0.0, "min_composite_authenticity_v2": 0.0, "windows_rank_promote_threshold": 0.0,
        "min_direct_reads_for_output": 5}


def _run(reads, **extra):
    log = {}
    rows = {r.taxid: r for r in summarize_assignments(_tax(), reads, config={"summary": dict(BASE, **extra)},
                                                     filter_removal_log=log)}
    return rows, {k[1]: v for k, v in log.items()}


def test_defaults_are_off():
    s = load_config(None)["summary"]
    assert s["evidence_filters_min_direct_reads"] == 0
    assert s["rollup_to_direct_evidence_only"] is False


# ---------------- V2 ----------------
def _v2_reads(anchor=True):
    r = _reads("103", 30) + _reads("111", 3)       # 111: 3 direct reads -> removed (min_direct_reads_for_output=5)
    if anchor:
        r += _reads(MET, 10)                       # direct-bearing ancestor
    return r


def test_v2_off_rolls_to_passthrough_family():
    rows, log = _run(_v2_reads())
    assert log["111"] == "min_direct_reads_for_output"
    assert "101" in rows and rows["101"].direct_hard_reads == 0
    assert resolve_final_taxid("111", "s1", {("s1", k) for k in log}, _tax())[0] == "101"


def test_v2_on_rolls_to_nearest_direct_bearing_ancestor():
    rows, log = _run(_v2_reads(), rollup_to_direct_evidence_only=True)
    assert log["101"] == "rollup_no_direct_evidence" and log["100"] == "rollup_no_direct_evidence"
    assert "101" not in rows and "100" not in rows and MET in rows and "103" in rows
    assert resolve_final_taxid("111", "s1", {("s1", k) for k in log}, _tax())[0] == MET
    # cumulative counts of the surviving ancestor are unchanged by the knob
    off, _ = _run(_v2_reads())
    assert rows[MET].cumulative_hard_reads == off[MET].cumulative_hard_reads == 43


def test_v2_no_direct_ancestor_keeps_nearest_survivor():
    rows, log = _run(_v2_reads(anchor=False), rollup_to_direct_evidence_only=True)
    assert "101" in rows and "rollup_no_direct_evidence" not in log.values()
    assert resolve_final_taxid("111", "s1", {("s1", k) for k in log}, _tax())[0] == "101"


def test_v2_leaves_unrelated_passthrough_rows_alone():
    # 103 (30 reads) keeps its passthrough ancestors when nothing rolls through them
    rows, log = _run(_reads("103", 30) + _reads(MET, 10), rollup_to_direct_evidence_only=True)
    assert {"100", "101", "102"} <= set(rows)
    assert "rollup_no_direct_evidence" not in log.values()


def test_v2_noop_without_removals_is_identical():
    reads = _reads("103", 30) + _reads(MET, 10)
    a, _ = _run(reads)
    b, _ = _run(reads, rollup_to_direct_evidence_only=True)
    assert {k: v.cumulative_hard_reads for k, v in a.items()} == {k: v.cumulative_hard_reads for k, v in b.items()}


# ---------------- V1 ----------------
def _v1_reads():
    # genus 120: 2 direct reads stacked on one window (stk 1.0, 1 window/ref) + species 121 with 20 reads
    return _reads("120", 2, coords=True) + _reads("121", 20) + _reads("103", 30) + _reads(MET, 10)


def test_v1_off_stack_filter_removes_thin_direct_row():
    rows, log = _run(_v1_reads(), min_direct_reads_for_output=1)
    assert log.get("120") == "max_stack_concentration_filter_eukaryotes"


def test_v1_threshold_one_still_judges_row_with_direct_reads():
    rows, log = _run(_v1_reads(), min_direct_reads_for_output=1, evidence_filters_min_direct_reads=1)
    assert log.get("120") == "max_stack_concentration_filter_eukaryotes"


def test_v1_threshold_three_exempts_thin_direct_row():
    rows, log = _run(_v1_reads(), min_direct_reads_for_output=1, evidence_filters_min_direct_reads=3)
    assert "120" in rows and "120" not in log


def test_v1_does_not_exempt_rows_with_enough_direct_reads():
    reads = _reads("120", 4, coords=True) + _reads("121", 20) + _reads("103", 30) + _reads(MET, 10)
    rows, log = _run(reads, min_direct_reads_for_output=1, evidence_filters_min_direct_reads=3)
    assert log.get("120") == "max_stack_concentration_filter_eukaryotes"


def test_v1_skip_zero_direct_rows_exempts_windows_capped_row():
    reads = _reads("120", 5, coords=True) + _reads("121", 20) + _reads("103", 30) + _reads(MET, 10)
    base = dict(min_direct_reads_for_output=1, windows_rank_promote_threshold=1.2)
    rows, log = _run(reads, **base)
    assert log.get("120") == "max_stack_concentration_filter_eukaryotes"   # off: capped row is judged by the euk stack filter
    rows, log = _run(reads, evidence_filters_skip_zero_direct_rows=True, **base)
    assert "120" in rows and "120" not in log and rows["120"].direct_hard_reads == 0 and rows["120"].windows_capped


def test_v1_skip_zero_direct_rows_still_judges_rows_with_direct_reads():
    reads = _reads("120", 2, coords=True) + _reads("121", 20) + _reads("103", 30) + _reads(MET, 10)
    rows, log = _run(reads, min_direct_reads_for_output=1, evidence_filters_skip_zero_direct_rows=True)
    assert log.get("120") == "max_stack_concentration_filter_eukaryotes"


def test_v1_exemption_uses_pre_promotion_direct_reads():
    # windows_rank_promote zeroes direct reads of a row with <1.2 windows/ref and >=3 direct reads; the row has
    # real direct reads (5 here) so V1 must still judge it (it is not a pure aggregate).
    reads = _reads("120", 5, coords=True) + _reads("121", 20) + _reads("103", 30) + _reads(MET, 10)
    rows, log = _run(reads, min_direct_reads_for_output=1, evidence_filters_min_direct_reads=3,
                     windows_rank_promote_threshold=1.2)
    assert log.get("120") == "max_stack_concentration_filter_eukaryotes"
