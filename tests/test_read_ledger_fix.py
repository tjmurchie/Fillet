"""Regression tests for the read-fate ledger fixes:

 (1) sequence-based adapter-vs-dedup split on retroactive rebuild (stale
     adapter-checked.fasta / .done never trusted);
 (2) duplicate-read-ID records each appear exactly once (population 5 matches
     by read_id + sequence, multiset);
 (3) RAW vs FINAL taxon: filtered taxa roll up to the nearest surviving
     ancestor (assigned_rolled_up), read_fate totals/labels truthful;
 (4) percentages / box width / pipeline_summary input fallback;
 (5) --read-ledger defaults to compact, 'off' is an explicit opt-out.
"""
from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

import pytest

from fillet.read_ledger import (
    build_ledger, rebuild_ledger, reconstruct_preprocess_drops, write_ledger,
    LEDGER_COMPACT_FIELDS,
)
from fillet.read_fate import (
    _build_report, format_fate_table, build_pipeline_summary,
    fate_counts_from_assignments, FATE_LABELS,
)
from fillet.taxonomy import Taxonomy, Taxon

ADAPTER_SEQ = "ACGTAGATCGGAATTGCA"  # contains AGATCGGAA


def _fa(path: Path, records):
    path.write_text("".join(f">{n}\n{s}\n" for n, s in records), encoding="utf-8")


COLS = ["read_id", "sample_id", "assigned_taxid", "assigned_name", "assigned_rank",
        "status", "read_sequence", "n_hits_raw"]


def _asg(path: Path, rows):
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLS})


def _row(rid, seq, taxid="9606", name="Homo sapiens", rank="species", status="assigned"):
    return {"read_id": rid, "sample_id": "s1", "assigned_taxid": taxid,
            "assigned_name": name, "assigned_rank": rank, "status": status,
            "read_sequence": seq, "n_hits_raw": "3"}


# ── (1) sequence-based split ────────────────────────────────────────────────

class TestSequenceBasedSplit:
    def _stale_run(self, tmp_path):
        # trimmed: 1 kept, 2 dedup drops (one with a duplicate read ID but a
        # different sequence), 1 adapter drop.
        _fa(tmp_path / "s1.trimmed.fasta", [
            ("r1", "AAAACCCCGGGGTTTT"),
            ("r2", "AAAACCCCGGGGTTTT"),          # dedup (dup of r1)
            ("r3", ADAPTER_SEQ),                  # adapter
            ("r1", "TTTTGGGGCCCCAAAA"),          # same id as kept r1, different seq: kept
            ("r4", "TTTTGGGGCCCCAAAA"),          # dedup (dup of second r1)
        ])
        _fa(tmp_path / "s1.dedup.fasta", [("r1", "AAAACCCCGGGGTTTT"), ("r1", "TTTTGGGGCCCCAAAA")])
        # STALE: regenerated AFTER dedup -> identical to dedup.fasta, n_removed=0
        _fa(tmp_path / "s1.adapter-checked.fasta", [("r1", "AAAACCCCGGGGTTTT"), ("r1", "TTTTGGGGCCCCAAAA")])
        (tmp_path / "s1.adapter-checked.done").write_text("n_in=2 n_removed=0\n", encoding="utf-8")

    def test_stale_adapter_checked_does_not_mislabel_dedup_as_adapter(self, tmp_path):
        self._stale_run(tmp_path)
        rep = {}
        rows = list(reconstruct_preprocess_drops(tmp_path, "s1", report=rep))
        by = {(r["read_id"], r["dropped_at"]) for r in rows}
        assert by == {("r2", "dedup"), ("r3", "adapter_remnant"), ("r4", "dedup")}
        assert rep["n_adapter"] == 1 and rep["n_dedup"] == 2
        assert rep["n_adapter_pattern_confirmed"] == 1
        adapter = next(r for r in rows if r["dropped_at"] == "adapter_remnant")
        assert adapter["pattern"] == "AGATCGGAA" and adapter["offset"] == "4"

    def test_dedup_dropped_txt_mismatch_warns(self, tmp_path):
        self._stale_run(tmp_path)
        (tmp_path / "s1.dedup_dropped.txt").write_text("r2\n", encoding="utf-8")  # should be 2 lines
        rep = {}
        list(reconstruct_preprocess_drops(tmp_path, "s1", report=rep))
        assert any("dedup_dropped.txt" in w for w in rep["warnings"])

    def test_unexplained_drop_warns(self, tmp_path):
        _fa(tmp_path / "s1.trimmed.fasta", [("r1", "AAAA"), ("r2", "CCCC")])
        _fa(tmp_path / "s1.dedup.fasta", [("r1", "AAAA")])
        rep = {}
        list(reconstruct_preprocess_drops(tmp_path, "s1", report=rep))
        assert rep["n_no_twin_no_pattern"] == 1
        assert any("uncertain" in w for w in rep["warnings"])

    def test_rebuild_ledger_end_to_end_labels_and_row_count(self, tmp_path):
        prep = tmp_path / "RunData" / "s1" / "preprocessing"
        ana = tmp_path / "Analyses" / "s1"
        prep.mkdir(parents=True)
        ana.mkdir(parents=True)
        self._stale_run(prep)
        _asg(ana / "s1.read_assignments.tsv", [_row("r1", "AAAACCCCGGGGTTTT")])
        m = rebuild_ledger(tmp_path, "s1")
        with gzip.open(m["ledger_path"], "rt", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        # 5 trimmed records -> exactly 5 ledger rows, no patch script needed
        assert len(rows) == 5
        fates = sorted(r["final_fate"] for r in rows)
        assert fates == ["assigned", "dropped_adapter", "dropped_dedup", "dropped_dedup", "no_alignments"]
        assert m["fate_counts"]["dropped_dedup"] == 2
        assert m["preprocess_split"]["n_adapter"] == 1
        # second kept r1 (other sequence) is the unaligned one, not swallowed
        na = next(r for r in rows if r["final_fate"] == "no_alignments")
        assert na["read_id"] == "r1" and na["sequence"] == "TTTTGGGGCCCCAAAA"
        assert any("screening" in w for w in m["warnings"])


# ── (2) duplicate-ID no-alignment reads ─────────────────────────────────────

class TestDuplicateIdRecords:
    def test_no_alignment_read_not_lost_when_same_id_has_assignment_row(self, tmp_path):
        a = tmp_path / "a.tsv"
        d = tmp_path / "d.fasta"
        _asg(a, [_row("x", "AAAA")])
        _fa(d, [("x", "AAAA"), ("x", "CCCC")])
        rows = list(build_ledger("s1", assignments_tsv_path=a, dedup_fasta_path=d))
        assert len(rows) == 2
        assert sorted(r.final_fate for r in rows) == ["assigned", "no_alignments"]
        assert len({r.ledger_key for r in rows}) == 2
        na = next(r for r in rows if r.final_fate == "no_alignments")
        assert na.sequence == "CCCC"

    def test_many_duplicate_ids_every_record_exactly_once(self, tmp_path):
        a = tmp_path / "a.tsv"
        d = tmp_path / "d.fasta"
        recs = [("same", f"{'ACGT'[i % 4]}{'ACGT'[(i // 4) % 4]}{'ACGT'[(i // 16) % 4]}TT") for i in range(40)]
        recs = list(dict.fromkeys(recs))  # unique (id, seq)
        _fa(d, recs)
        _asg(a, [_row(i, s) for i, s in recs[::2]])
        a_rows = [_row(i, s) for i, s in recs[::2]]
        _asg(a, a_rows)
        st = {}
        rows = list(build_ledger("s1", assignments_tsv_path=a, dedup_fasta_path=d, stats=st))
        assert len(rows) == len(recs)
        assert st["n_unaligned_closed"] == len(recs) - len(a_rows)
        assert st["n_orphan_assignment_rows"] == 0

    def test_rows_without_sequence_fall_back_to_id_matching(self, tmp_path):
        a = tmp_path / "a.tsv"
        d = tmp_path / "d.fasta"
        _asg(a, [_row("r1", "")])
        _fa(d, [("r1", "AAAA"), ("r2", "CCCC")])
        rows = list(build_ledger("s1", assignments_tsv_path=a, dedup_fasta_path=d))
        assert sorted(r.final_fate for r in rows) == ["assigned", "no_alignments"]

    def test_orphan_assignment_rows_warn(self, tmp_path):
        a = tmp_path / "a.tsv"
        d = tmp_path / "d.fasta"
        _asg(a, [_row("r1", "AAAA"), _row("ghost", "GGGG")])
        _fa(d, [("r1", "AAAA")])
        st = {}
        list(build_ledger("s1", assignments_tsv_path=a, dedup_fasta_path=d, stats=st))
        assert st["n_orphan_assignment_rows"] == 1 and st["warnings"]


# ── (3) raw vs final taxon ──────────────────────────────────────────────────

def _tax():
    return Taxonomy({
        "1": Taxon("1", "1", "root", "Life"),
        "10": Taxon("10", "1", "family", "Fam"),
        "11": Taxon("11", "10", "genus", "Gen"),
        "12": Taxon("12", "11", "species", "Gen sp"),
    }, root_taxid="1")


def _removals(path, *taxids, name="min_composite_authenticity"):
    path.write_text("sample_id\ttaxid\tfilter_name\n" + "".join(f"s1\t{t}\t{name}\n" for t in taxids),
                    encoding="utf-8")


class TestFinalTaxon:
    def test_unfiltered_read_final_equals_raw(self, tmp_path):
        a = tmp_path / "a.tsv"
        _asg(a, [_row("r1", "AAAA", taxid="12", name="Gen sp")])
        r = list(build_ledger("s1", assignments_tsv_path=a))[0]
        assert (r.final_fate, r.final_taxid, r.final_name, r.was_filtered) == ("assigned", "12", "Gen sp", "0")

    def test_filtered_taxon_rolls_up_via_taxonomy(self, tmp_path):
        a = tmp_path / "a.tsv"
        f = tmp_path / "f.tsv"
        _asg(a, [_row("r1", "AAAA", taxid="12", name="Gen sp")])
        _removals(f, "12")
        st = {}
        r = list(build_ledger("s1", assignments_tsv_path=a, filter_removals_path=f,
                              taxonomy=_tax(), stats=st))[0]
        assert r.final_fate == "assigned_rolled_up"
        assert (r.final_taxid, r.final_name, r.final_rank) == ("11", "Gen", "genus")
        assert r.was_filtered == "1" and r.filter_reason == "min_composite_authenticity"
        assert r.assigned_taxid == "12"            # RAW stays raw
        assert r.excluded_by_filter == "min_composite_authenticity"
        assert r.fate_stage == "post_filter" and st["n_rolled_up"] == 1

    def test_roll_up_skips_filtered_ancestors(self, tmp_path):
        a = tmp_path / "a.tsv"
        f = tmp_path / "f.tsv"
        _asg(a, [_row("r1", "AAAA", taxid="12", name="Gen sp")])
        _removals(f, "12", "11")
        r = list(build_ledger("s1", assignments_tsv_path=a, filter_removals_path=f, taxonomy=_tax()))[0]
        assert r.final_taxid == "10"

    def test_no_surviving_ancestor_is_the_only_true_loss(self, tmp_path):
        a = tmp_path / "a.tsv"
        f = tmp_path / "f.tsv"
        _asg(a, [_row("r1", "AAAA", taxid="12", name="Gen sp")])
        _removals(f, "12", "11", "10", "1")
        r = list(build_ledger("s1", assignments_tsv_path=a, filter_removals_path=f, taxonomy=_tax()))[0]
        assert r.final_fate == "excluded_by_filter" and r.final_taxid == ""

    def test_final_classifications_file_used_in_lockstep(self, tmp_path):
        a = tmp_path / "a.tsv"
        f = tmp_path / "f.tsv"
        fc = tmp_path / "fc.tsv"
        _asg(a, [_row("r1", "AAAA", taxid="12", name="Gen sp"),
                 _row("r2", "CCCC", taxid="9606")])
        _removals(f, "12")
        fc.write_text(
            "read_id\tsample_id\traw_assigned_taxid\traw_assigned_name\traw_assigned_rank\t"
            "final_taxid\tfinal_name\tfinal_rank\twas_filtered\tfilter_reason\n"
            "r1\ts1\t12\tGen sp\tspecies\t11\tGen\tgenus\tTrue\tmin_composite_authenticity_hybrid\n"
            "r2\ts1\t9606\tHomo\tspecies\t9606\tHomo\tspecies\tFalse\t\n", encoding="utf-8")
        rows = list(build_ledger("s1", assignments_tsv_path=a, filter_removals_path=f,
                                 final_classifications_path=fc))
        assert rows[0].final_fate == "assigned_rolled_up" and rows[0].final_taxid == "11"
        assert rows[0].filter_reason == "min_composite_authenticity_hybrid"
        assert rows[1].final_fate == "assigned"

    def test_misaligned_final_classifications_is_ignored_with_warning(self, tmp_path):
        a = tmp_path / "a.tsv"
        f = tmp_path / "f.tsv"
        fc = tmp_path / "fc.tsv"
        _asg(a, [_row("r1", "AAAA", taxid="12", name="Gen sp")])
        _removals(f, "12")
        fc.write_text("read_id\traw_assigned_taxid\tfinal_taxid\nWRONG\t12\t11\n", encoding="utf-8")
        st = {}
        r = list(build_ledger("s1", assignments_tsv_path=a, filter_removals_path=f,
                              final_classifications_path=fc, stats=st))[0]
        assert r.final_fate == "assigned_filtered_unresolved"
        assert any("not row-aligned" in w for w in st["warnings"])

    def test_compact_schema_has_final_columns(self):
        for c in ("final_taxid", "final_name", "final_rank", "was_filtered", "filter_reason"):
            assert c in LEDGER_COMPACT_FIELDS


class TestReadFateTruthfulTotals:
    def test_rolled_up_counts_as_assigned_not_novel(self):
        counts = {"input": 1000, "assigned": 500, "excluded_by_filter": 100,
                  "unclassified_lca_broad": 50, "unclassified_no_hits": 150, "no_alignments": 200}
        rep = _build_report("S1", counts, "full")
        t = rep.totals
        assert t["assigned"] == 600 and t["rolled_up"] == 100 and t["assigned_raw"] == 500
        assert t["novel"] == 50                       # aligned but unclassified ONLY
        assert t["unclassified_total"] == 400         # no-hits + no-alignment + novel
        assert rep.count("no_alignments") == 200      # no longer silently dropped from the report
        out = format_fate_table(rep)
        assert "incl. 100 rolled up" in out
        assert "Classified at higher rank" in FATE_LABELS["excluded_by_filter"]

    def test_contaminant_flagged_is_not_novel(self):
        rep = _build_report("S1", {"input": 10, "assigned": 5, "contamination_flagged": 3}, "full")
        assert rep.totals["novel"] == 0 and rep.totals["contaminant_flagged"] == 3


# ── (4) percentages and layout ──────────────────────────────────────────────

class TestReportPercentagesAndLayout:
    def test_no_box_line_is_clipped(self):
        counts = {"input": 1000, "dropped_dedup": 100, "passed_preprocessing": 900,
                  "assigned": 600, "excluded_by_filter": 100, "unclassified_no_hits": 50,
                  "unclassified_em_demoted": 50, "screen_taxa_found": 4, "screen_no_hit_pct": 3}
        out = format_fate_table(_build_report("S1", counts, "full"))
        body = [ln for ln in out.splitlines() if ln.startswith("║") and "of input" in ln]
        assert body
        for ln in body:
            assert "(" in ln and ln.count("(") <= ln.count(")") + 1
            assert "% of i║" not in ln and "% of i " not in ln.replace("% of input", "")
        widths = {len(ln) for ln in out.splitlines()}
        assert len(widths) == 1                       # rectangular box

    def test_long_warning_wrapped_not_truncated(self):
        rep = _build_report("S1", {"input": 10, "assigned": 5}, "full")
        rep.warnings.append("word " * 60)
        out = format_fate_table(rep)
        assert out.count("word") == 60

    def test_pipeline_summary_input_falls_back_to_after_trim(self):
        ps = build_pipeline_summary("S1", {"after_trim": 900, "after_dedup": 800}, {}, {"assigned": 5})
        assert ps["totals"]["input_reads"] == 900
        assert ps["stages"]["preprocessing"]["input_reads_basis"].startswith("after_trim")
        ps2 = build_pipeline_summary("S1", {"raw_reads": 1000, "after_trim": 900}, {}, {})
        assert ps2["totals"]["input_reads"] == 1000

    def test_fate_counts_input_fallback(self):
        class A:
            sample_id = "S1"
            status = "assigned"
        c = fate_counts_from_assignments([A()], preprocess_stats={"after_trim": 900, "after_dedup": 800})
        assert c["S1"]["input"] == 900 and c["S1"]["passed_preprocessing"] == 800


# ── (5) defaults ────────────────────────────────────────────────────────────

class TestReadLedgerDefaults:
    def _ns(self, argv):
        from fillet.cli import build_parser
        return build_parser().parse_args(argv)

    def test_default_is_compact_for_metagenome_and_batch_commands(self):
        import argparse
        from fillet.cli import add_read_ledger_args
        p = argparse.ArgumentParser()
        add_read_ledger_args(p)
        assert p.parse_args([]).read_ledger == "compact"
        assert p.parse_args(["--read-ledger", "off"]).read_ledger == "off"
        assert p.parse_args(["--read-ledger", "full"]).read_ledger == "full"
        assert p.parse_args([]).read_ledger_format == "csv.gz"

    def test_off_still_means_no_tracking_implied(self):
        # library-level: explicit off keeps preprocessing untracked
        import inspect
        from fillet import metagenome
        src = inspect.getsource(metagenome.run_metagenome_pipeline)
        assert 'if read_ledger != "off":' in src


# ── preprocess_trim population + stale-stats reconstruction ────────────────

class TestPreprocessTrimAndStats:
    def test_fastp_failed_and_ar2_discarded_become_preprocess_trim_rows(self, tmp_path):
        fq = tmp_path / "failed.fastq.gz"
        with gzip.open(fq, "wt") as fh:
            fh.write("@f1 reason:too short\nACGTACGT\n+\nIIIIIIII\n")
            fh.write("@f2 reason:low quality\nTTTTGGGG\n+\nIIIIIIII\n")
        ar = tmp_path / "s.discarded.gz"
        with gzip.open(ar, "wt") as fh:
            fh.write("@a1\nCCCCAAAA\n+\nIIIIIIII\n")
        rows = list(build_ledger("s1", fastp_failed_path=fq, ar2_discarded_path=ar))
        assert [r.fate_stage for r in rows] == ["preprocess_trim"] * 3
        assert [r.final_fate for r in rows] == ["dropped_short", "dropped_quality", "dropped_quality"]
        assert rows[0].decision_maker == "fastp:length_filter"
        assert rows[2].decision_maker == "AdapterRemoval:discarded"
        assert rows[0].sequence == "ACGTACGT" and rows[0].raw_len == "8"

    def test_stats_from_disk_not_fooled_by_stale_adapter_checked(self, tmp_path):
        from fillet.metagenome import reconstruct_preprocess_stats_from_disk
        _fa(tmp_path / "s1.trimmed.fasta", [
            ("r1", "AAAACCCCGGGGTTTT"), ("r2", "AAAACCCCGGGGTTTT"), ("r3", ADAPTER_SEQ)])
        _fa(tmp_path / "s1.dedup.fasta", [("r1", "AAAACCCCGGGGTTTT")])
        _fa(tmp_path / "s1.adapter-checked.fasta", [("r1", "AAAACCCCGGGGTTTT")])  # stale
        st = reconstruct_preprocess_stats_from_disk(tmp_path, "s1")
        assert st["after_trim"] == 3 and st["after_dedup"] == 1
        assert st["after_adapter_check"] == 2 and st["dedup_dropped"] == 1
