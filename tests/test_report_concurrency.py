"""Concurrency, atomicity and re-run semantics of the shared export files
(fillet_read2tax.tsv, fillet_megan_counts.tsv, fillet_metamerge_input.tsv,
fillet_damage.csv, fillet_lineage_counts.tsv).

batch-metagenome classifies samples in a thread pool and several runs can
write into one folder at once, so every update of a shared file must be
serialised across threads and processes and must never lose or tear rows.
"""
from __future__ import annotations

import csv
import subprocess
import sys
import textwrap
import threading
from pathlib import Path

import pytest

from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxon, Taxonomy

N_ROWS = 20_000
N_TAXA = 50


def _asg(sid: str, i: int) -> ReadAssignment:
    return ReadAssignment(
        read_id=f"r{i}", sample_id=sid, assigned_taxid="9606", assigned_name="Homo sapiens",
        assigned_rank="species", posterior=0.9, entropy=0.1, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1, best_hit_taxid="9606", best_hit_name="Homo sapiens",
        best_bitscore=80.0, best_pident=98.0, best_qcov=1.0,
    )


def _sum(sid: str, taxid: str) -> TaxonSummary:
    return TaxonSummary(taxid=taxid, name=f"T{taxid}", rank="species", sample_id=sid, cumulative_hard_reads=10)


def _tax() -> Taxonomy:
    taxa = {"1": Taxon(taxid="1", parent="1", rank="root", name="root"),
            "9606": Taxon(taxid="9606", parent="1", rank="species", name="Homo sapiens")}
    for k in range(N_TAXA):
        tid = str(1000 + k)
        taxa[tid] = Taxon(taxid=tid, parent="1", rank="species", name=f"T{tid}")
    return Taxonomy(taxa, root_taxid="1")


def _check_outputs(outdir: Path, sids, n_rows=N_ROWS, n_taxa=N_TAXA) -> None:
    with (outdir / "fillet_read2tax.tsv").open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    per = {s: 0 for s in sids}
    malformed = 0
    for r in rows[1:]:
        if len(r) != 7 or r[1] not in per:
            malformed += 1
        else:
            per[r[1]] += 1
    assert malformed == 0
    assert per == {s: n_rows for s in sids}

    megan_header = (outdir / "fillet_megan_counts.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert sorted(megan_header[3:]) == sorted(sids)

    for name, col, delim in (("fillet_metamerge_input.tsv", 0, "\t"), ("fillet_damage.csv", 0, ",")):
        with (outdir / name).open(newline="", encoding="utf-8") as fh:
            data = list(csv.reader(fh, delimiter=delim))
        width = len(data[0])
        assert all(len(r) == width for r in data[1:]), name
        counts = {s: 0 for s in sids}
        for r in data[1:]:
            counts[r[col]] += 1
        assert counts == {s: n_taxa for s in sids}, name

    with (outdir / "fillet_lineage_counts.tsv").open(newline="", encoding="utf-8") as fh:
        lin = list(csv.reader(fh, delimiter="\t"))
    assert sorted(r[0] for r in lin[1:]) == sorted(sids)

    leftovers = [p.name for p in outdir.iterdir() if p.name.endswith(".tmp")]
    assert leftovers == []


def _write_merge_style(outdir: Path, sid: str, tax: Taxonomy) -> None:
    from fillet.report import (
        write_holi_compat, write_krona_like, write_megan_wide, write_metamerge_tables, write_read2tax,
    )
    summaries = [_sum(sid, str(1000 + k)) for k in range(N_TAXA)]
    assignments = [_asg(sid, i) for i in range(N_ROWS)]
    write_read2tax(outdir, assignments)
    write_megan_wide(outdir, summaries)
    write_metamerge_tables(outdir, summaries)
    write_holi_compat(outdir, summaries, taxonomy=tax)
    write_krona_like(outdir, assignments, tax)


def _write_pipeline_style(outdir: Path, sid: str, tax: Taxonomy) -> None:
    from fillet.report import rebuild_combined_exports, write_sample_exports
    summaries = [_sum(sid, str(1000 + k)) for k in range(N_TAXA)]
    assignments = [_asg(sid, i) for i in range(N_ROWS)]
    write_sample_exports(outdir / "Analyses" / sid, [sid], summaries, assignments, tax, lock_dir=outdir)
    rebuild_combined_exports(outdir)


def _run_threads(target, outdir: Path, sids) -> None:
    tax = _tax()
    errors = []

    def _one(s):
        try:
            target(outdir, s, tax)
        except BaseException as exc:  # noqa: BLE001
            errors.append(exc)

    threads = [threading.Thread(target=_one, args=(s,)) for s in sids]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert errors == []


@pytest.mark.parametrize("trial", range(3))
def test_threads_merging_into_one_folder_lose_no_rows(tmp_path, trial):
    sids = [f"LIB{i}" for i in range(4)]
    _run_threads(_write_merge_style, tmp_path, sids)
    _check_outputs(tmp_path, sids)


@pytest.mark.parametrize("trial", range(3))
def test_threads_with_per_sample_exports_and_rebuild_lose_no_rows(tmp_path, trial):
    sids = [f"LIB{i}" for i in range(4)]
    _run_threads(_write_pipeline_style, tmp_path, sids)
    _check_outputs(tmp_path, sids)
    for s in sids:
        # w16: per-sample FINAL read2tax is sample-prefixed
        assert (tmp_path / "Analyses" / s / f"{s}.read2tax.tsv").exists()
        assert (tmp_path / "Analyses" / s / f"{s}.lineage_counts.tsv").exists()


_PROC_SCRIPT = textwrap.dedent("""
    import sys, threading
    from pathlib import Path
    sys.path.insert(0, sys.argv[1])
    import test_report_concurrency as t
    outdir = Path(sys.argv[2]); style = sys.argv[3]; sids = sys.argv[4:]
    target = t._write_merge_style if style == "merge" else t._write_pipeline_style
    tax = t._tax()
    threads = [threading.Thread(target=target, args=(outdir, s, tax)) for s in sids]
    for th in threads: th.start()
    for th in threads: th.join()
""")


@pytest.mark.parametrize("style", ["merge", "pipeline"])
@pytest.mark.parametrize("trial", range(2))
def test_two_processes_writing_one_folder_lose_no_rows(tmp_path, style, trial):
    tests_dir = str(Path(__file__).parent)
    groups = [["P1A", "P1B"], ["P2A", "P2B"]]
    procs = [
        subprocess.Popen(
            [sys.executable, "-c", _PROC_SCRIPT, tests_dir, str(tmp_path), style, *g],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        for g in groups
    ]
    for p in procs:
        out, err = p.communicate(timeout=300)
        assert p.returncode == 0, err
    _check_outputs(tmp_path, [s for g in groups for s in g])


def test_merge_writer_rerun_with_zero_rows_removes_that_samples_old_rows(tmp_path):
    from fillet.report import (
        write_holi_compat, write_krona_like, write_megan_wide, write_metamerge_tables, write_read2tax,
    )
    tax = _tax()
    for sid in ("S1", "S2"):
        _write_merge_style(tmp_path, sid, tax)
    for writer, args in (
        (write_read2tax, ([],)), (write_megan_wide, ([],)), (write_metamerge_tables, ([],)),
        (write_holi_compat, ([], tax)), (write_krona_like, ([], tax)),
    ):
        writer(tmp_path, *args, sample_ids=["S1"])
    text = {p.name: p.read_text(encoding="utf-8") for p in tmp_path.iterdir() if p.suffix in (".tsv", ".csv")}
    for name, body in text.items():
        rows = body.splitlines()
        if name == "fillet_megan_counts.tsv":
            assert rows[0].split("\t")[3:] == ["S2"], name
        else:
            assert not any("S1" in r for r in rows[1:]), name
            assert any("S2" in r for r in rows[1:]), name


def test_rebuild_drops_a_rerun_samples_rows_when_it_now_has_none(tmp_path):
    from fillet.report import rebuild_combined_exports, write_sample_exports
    tax = _tax()
    for sid in ("S1", "S2"):
        _write_pipeline_style(tmp_path, sid, tax)
    write_sample_exports(tmp_path / "Analyses" / "S1", ["S1"], [], [], tax, lock_dir=tmp_path)
    rebuild_combined_exports(tmp_path)
    r2t = (tmp_path / "fillet_read2tax.tsv").read_text(encoding="utf-8").splitlines()
    assert not any("\tS1\t" in r for r in r2t[1:])
    assert sum("\tS2\t" in r for r in r2t[1:]) == N_ROWS
    megan_header = (tmp_path / "fillet_megan_counts.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert "S2" in megan_header and set(megan_header[3:]) <= {"S1", "S2"}
    megan_rows = (tmp_path / "fillet_megan_counts.tsv").read_text(encoding="utf-8").splitlines()[1:]
    s1_idx = megan_header.index("S1") if "S1" in megan_header else None
    if s1_idx is not None:
        assert all(r.split("\t")[s1_idx] == "0" for r in megan_rows)


def test_rebuild_keeps_rows_of_samples_written_before_per_sample_folders(tmp_path):
    from fillet.report import rebuild_combined_exports
    tax = _tax()
    _write_merge_style(tmp_path, "OLD", tax)  # legacy: top-level files only
    _write_pipeline_style(tmp_path, "NEW", tax)
    rebuild_combined_exports(tmp_path)
    _check_outputs(tmp_path, ["OLD", "NEW"])


def test_a_failed_write_leaves_the_previous_file_intact(tmp_path, monkeypatch):
    import fillet.report as report
    tax = _tax()
    _write_merge_style(tmp_path, "S1", tax)
    before = (tmp_path / "fillet_read2tax.tsv").read_bytes()
    real_rows = report._read2tax_rows

    class _ExplodingRows(list):
        """Yields a few rows, then fails -- a crash part-way through writing."""
        def __iter__(self):
            for i, row in enumerate(list.__iter__(self)):
                if i == 5:
                    raise RuntimeError("simulated crash mid-write")
                yield row

    monkeypatch.setattr(report, "_read2tax_rows", lambda a, *r, **k: _ExplodingRows(real_rows(a, *r, **k)))
    with pytest.raises(RuntimeError, match="mid-write"):
        report.write_read2tax(tmp_path, [_asg("S2", i) for i in range(100)])
    assert (tmp_path / "fillet_read2tax.tsv").read_bytes() == before
    assert [p.name for p in tmp_path.iterdir() if p.name.endswith(".tmp")] == []


def test_debris_from_a_killed_writer_is_cleaned_but_nothing_else(tmp_path):
    import os
    import time
    from fillet.report import write_read2tax

    stale = tmp_path / ".fillet_read2tax.tsv.ab12cd.tmp"
    fresh = tmp_path / ".fillet_read2tax.tsv.ef34gh.tmp"
    other_tmp = tmp_path / ".fillet_damage.csv.ij56kl.tmp"
    unrelated = tmp_path / "notes.tmp"
    for p in (stale, fresh, other_tmp, unrelated):
        p.write_text("x", encoding="utf-8")
    old = time.time() - 600
    for p in (stale, other_tmp, unrelated):
        os.utime(p, (old, old))

    write_read2tax(tmp_path, [_asg("S1", i) for i in range(3)])

    assert not stale.exists()
    assert fresh.exists()        # may belong to a live writer
    assert other_tmp.exists()    # another file's debris, cleaned when that file is written
    assert unrelated.exists()
