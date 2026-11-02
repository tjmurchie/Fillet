"""Un-mocked end-to-end tests for the alignment-stage merge.

The unit tests for merge_samples_at_alignment_stage() mock the pipeline, so
they cannot see where the real pipeline puts the merged .fillet or what it
writes next to it. These run the real classify stage on tiny synthetic
sources and check the user-visible contract: the merged database lands at
the requested path, and no source run is modified.
"""
from __future__ import annotations

import contextlib
import hashlib
import io
import json
import sqlite3
from pathlib import Path

import pytest

SEQ = "ACGTTGCAAGGCTTACGATCCGATAGCTTAGCCATGACGTTAGCATCGGA"  # 50 bp


def _write_taxdump(root: Path) -> str:
    tax = root / "taxdump"
    tax.mkdir()
    (tax / "nodes.dmp").write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "2759\t|\t1\t|\tsuperkingdom\t|\n"
        "33208\t|\t2759\t|\tkingdom\t|\n"
        "9606\t|\t33208\t|\tspecies\t|\n",
        encoding="utf-8",
    )
    (tax / "names.dmp").write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "2759\t|\tEukaryota\t|\t\t|\tscientific name\t|\n"
        "33208\t|\tMetazoa\t|\t\t|\tscientific name\t|\n"
        "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n",
        encoding="utf-8",
    )
    return str(tax / "nodes.dmp")


def _make_source_run(run: Path, sid: str, reads: list[str], nodes: str) -> dict:
    """A finished single-sample run laid out the way `fillet metagenome`
    leaves it: Libraries/<sid>.fillet, RunData/<sid>/..., pipeline_runtime.json."""
    from fillet.metagenome import _SampleDirs
    from fillet.relic_lca import ReadAssignment
    from fillet.taxonomy import Taxon, Taxonomy
    from fillet.viewer_sqlite import write_pipeline_params, write_viewer_sqlite

    d = _SampleDirs(run, sid)
    d.makedirs()
    maf, fasta = [], []
    for i, r in enumerate(reads):
        maf.append(
            f"a score=120 EG2=1e-30 E=1e-25\n"
            f"s NC_0001.1|taxid:9606 {i * 10} 50 + 100000 {SEQ}\n"
            f"s {r} 0 50 + 50 {SEQ}\n\n"
        )
        fasta.append(f">{r}\n{SEQ}\n")
    d.maf_path.write_text("".join(maf), encoding="utf-8")
    query = d.prep_dir / f"{sid}.dedup.fasta"
    query.write_text("".join(fasta), encoding="utf-8")

    taxo = Taxonomy({"1": Taxon(taxid="1", parent="1", rank="root", name="root")}, root_taxid="1")
    a = ReadAssignment(
        read_id=reads[0], sample_id=sid, assigned_taxid="1", assigned_name="root",
        assigned_rank="root", posterior=0.5, entropy=0.0, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1, best_hit_taxid="1", best_hit_name="root",
        best_bitscore=10.0, best_pident=90.0, best_qcov=0.5,
    )
    write_viewer_sqlite(d.fillet_path, taxo, [a], [])
    write_pipeline_params(d.fillet_path, "classify", {"nodes_path": nodes})
    cfg = {
        "sample_id": sid, "outdir": str(run), "blast_db_dir": None,
        "last_db_prefix": "/db/shared_nt", "fastq_r1": None, "fastq_r2": None, "bam": None,
        "query": str(query), "kraken_db": "/db/kraken",
        "maf_path": str(d.maf_path), "fillet_path": str(d.fillet_path),
    }
    (run / "pipeline_runtime.json").write_text(
        json.dumps({"config": cfg, "stages": {}}, indent=2), encoding="utf-8",
    )
    return {"fillet": d.fillet_path, "run": run}


def _tree_digest(root: Path) -> dict:
    return {
        str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(root.rglob("*")) if p.is_file()
    }


def _read_ids(fillet: Path) -> list:
    con = sqlite3.connect(str(fillet))
    try:
        return sorted(r[0] for r in con.execute("SELECT read_id FROM read_assignment"))
    finally:
        con.close()


@pytest.fixture
def two_runs(tmp_path):
    nodes = _write_taxdump(tmp_path)
    s1 = _make_source_run(tmp_path / "run1", "S1", ["r1", "r2"], nodes)
    s2 = _make_source_run(tmp_path / "run2", "S2", ["r1", "r3"], nodes)
    return nodes, s1, s2


def _cli(argv):
    from fillet.cli import main

    log = io.StringIO()
    with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
        rc = main(argv)
    return rc, log.getvalue()


def test_cli_alignment_merge_writes_the_requested_output(tmp_path, two_runs):
    nodes, s1, s2 = two_runs
    out = tmp_path / "merged_out" / "pooled.fillet"
    rc, log = _cli([
        "merge", "--stage", "alignment", "-i", str(s1["fillet"]), str(s2["fillet"]),
        "-o", str(out), "--nodes", nodes, "--threads", "1",
    ])
    assert rc == 0, log
    assert out.exists(), log
    ids = _read_ids(out)
    assert {"S1:r1", "S1:r2", "S2:r1", "S2:r3"} <= set(ids)
    assert str(out) in log


def test_cli_alignment_merge_into_a_source_run_dir_leaves_that_run_untouched(tmp_path, two_runs):
    nodes, s1, s2 = two_runs
    before_run1 = _tree_digest(s1["run"])
    before_run2 = _tree_digest(s2["run"])
    out = s1["run"] / "pooled.fillet"
    rc, log = _cli([
        "merge", "--stage", "alignment", "-i", str(s1["fillet"]), str(s2["fillet"]),
        "-o", str(out), "--nodes", nodes, "--threads", "1",
    ])
    assert rc == 0, log
    assert out.exists()
    after_run1 = {k: v for k, v in _tree_digest(s1["run"]).items() if k in before_run1}
    assert after_run1 == before_run1
    assert _tree_digest(s2["run"]) == before_run2


def test_cli_alignment_merge_refuses_a_name_that_is_a_source_sample(tmp_path, two_runs):
    nodes, s1, s2 = two_runs
    before = _tree_digest(s1["run"])
    out = tmp_path / "elsewhere" / "S1.fillet"
    rc, log = _cli([
        "merge", "--stage", "alignment", "-i", str(s1["fillet"]), str(s2["fillet"]),
        "-o", str(out), "--nodes", nodes, "--threads", "1",
    ])
    assert rc != 0
    assert "S1" in log
    assert not out.exists()
    assert _tree_digest(s1["run"]) == before


def test_cli_alignment_merge_refuses_an_output_that_is_a_directory(tmp_path, two_runs):
    nodes, s1, s2 = two_runs
    out = tmp_path / "existing_dir"
    out.mkdir()
    rc, log = _cli([
        "merge", "--stage", "alignment", "-i", str(s1["fillet"]), str(s2["fillet"]),
        "-o", str(out), "--nodes", nodes, "--threads", "1", "--overwrite",
    ])
    assert rc == 1
    assert "is a directory" in log
    assert "Traceback" not in log
    assert list(out.iterdir()) == []


def test_gui_align_worker_reports_a_directory_output_as_an_error(tmp_path, two_runs):
    pytest.importorskip("qtpy")
    from qtpy.QtWidgets import QApplication

    from fillet.gui.merge_dialog import _AlignMergeWorker
    from fillet.metagenome import _detect_sample_info

    QApplication.instance() or QApplication([])
    nodes, s1, s2 = two_runs
    out = tmp_path / "existing_dir"
    out.mkdir()
    infos = [_detect_sample_info(str(s1["fillet"]), "S1"), _detect_sample_info(str(s2["fillet"]), "S2")]
    worker = _AlignMergeWorker(
        sample_infos=infos, merged_name="pooled", out_path=str(out), nodes_path=nodes, threads=1,
    )
    done, errors = [], []
    worker.done.connect(done.append)
    worker.error.connect(errors.append)
    worker._run()
    assert not done
    assert errors and "is a directory" in errors[0]


def test_gui_align_worker_reports_a_path_that_exists(tmp_path, two_runs):
    pytest.importorskip("qtpy")
    from qtpy.QtWidgets import QApplication

    from fillet.gui.merge_dialog import _AlignMergeWorker
    from fillet.metagenome import _detect_sample_info

    QApplication.instance() or QApplication([])
    nodes, s1, s2 = two_runs
    out = tmp_path / "gui_out" / "pooled.fillet"
    infos = [_detect_sample_info(str(s1["fillet"]), "S1"), _detect_sample_info(str(s2["fillet"]), "S2")]
    worker = _AlignMergeWorker(
        sample_infos=infos, merged_name="pooled", out_path=str(out), nodes_path=nodes, threads=1,
    )
    done, errors = [], []
    worker.done.connect(done.append)
    worker.error.connect(errors.append)
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        worker._run()
    assert errors == []
    assert done == [str(out)]
    assert out.exists()
