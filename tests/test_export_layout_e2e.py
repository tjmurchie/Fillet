"""Un-mocked layout check for the five run-wide export files: a pipeline run
puts each sample's copy in Analyses/<sample>/ and rebuilds the top-level
files from them; a plain `fillet classify -o DIR` keeps its flat layout."""
from __future__ import annotations

import contextlib
import csv
import io
from pathlib import Path

from test_merge_stage_e2e import SEQ, _write_taxdump

EXPORTS = (
    "fillet_metamerge_input.tsv", "fillet_megan_counts.tsv", "fillet_damage.csv",
    "fillet_read2tax.tsv", "fillet_lineage_counts.tsv",
)


def _inputs(root: Path, sid: str, reads):
    root.mkdir(parents=True, exist_ok=True)
    maf = root / f"{sid}.last.maf"
    fasta = root / f"{sid}.dedup.fasta"
    maf.write_text("".join(
        f"a score=120 EG2=1e-30 E=1e-25\ns NC_0001.1|taxid:9606 {i * 10} 50 + 100000 {SEQ}\n"
        f"s {r} 0 50 + 50 {SEQ}\n\n" for i, r in enumerate(reads)
    ), encoding="utf-8")
    fasta.write_text("".join(f">{r}\n{SEQ}\n" for r in reads), encoding="utf-8")
    return maf, fasta


def _run_sample(outdir: Path, nodes: str, sid: str, reads, defer=False):
    from fillet.metagenome import run_metagenome_pipeline

    maf, fasta = _inputs(outdir.parent / "inputs", sid, reads)
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        run_metagenome_pipeline(
            query=str(fasta), sample_id=sid, outdir=outdir, nodes_path=nodes,
            names_path=str(Path(nodes).parent / "names.dmp"), last_db_prefix="/db/nt",
            from_stage="classify", maf_path=str(maf), threads=1, verbose=False,
            defer_combined_exports=defer,
        )


def _read2tax_samples(path: Path) -> dict:
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))[1:]
    counts: dict = {}
    for r in rows:
        counts[r[1]] = counts.get(r[1], 0) + 1
    return counts


def test_pipeline_runs_sharing_a_folder_keep_per_sample_exports_and_combine_them(tmp_path):
    nodes = _write_taxdump(tmp_path)
    run = tmp_path / "batch"
    _run_sample(run, nodes, "S1", ["a1", "a2", "a3"])
    _run_sample(run, nodes, "S2", ["b1", "b2"])
    for sid in ("S1", "S2"):
        for name in EXPORTS:
            assert (run / "Analyses" / sid / name).exists(), (sid, name)
    for name in EXPORTS:
        assert (run / name).exists(), name
    assert _read2tax_samples(run / "fillet_read2tax.tsv") == {"S1": 3, "S2": 2}
    assert _read2tax_samples(run / "Analyses" / "S1" / "fillet_read2tax.tsv") == {"S1": 3}
    megan = (run / "fillet_megan_counts.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert megan[3:] == ["S1", "S2"]


def test_deferred_runs_write_only_per_sample_files_until_the_rebuild(tmp_path):
    from fillet.report import rebuild_combined_exports

    nodes = _write_taxdump(tmp_path)
    run = tmp_path / "batch"
    _run_sample(run, nodes, "S1", ["a1"], defer=True)
    _run_sample(run, nodes, "S2", ["b1"], defer=True)
    assert not (run / "fillet_read2tax.tsv").exists()
    rebuild_combined_exports(run)
    assert _read2tax_samples(run / "fillet_read2tax.tsv") == {"S1": 1, "S2": 1}


def test_plain_classify_keeps_its_flat_layout(tmp_path):
    from fillet.cli import main

    nodes = _write_taxdump(tmp_path)
    maf, fasta = _inputs(tmp_path / "inputs", "S1", ["a1", "a2"])
    out = tmp_path / "flat"
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        rc = main([
            "classify", "--input", str(maf), "--sample-id", "S1", "--nodes", nodes,
            "--names", str(Path(nodes).parent / "names.dmp"), "--outdir", str(out),
            "--prefix", "S1", "--no-viewer",
        ])
    assert rc == 0
    # The MEGAN matrix is only written once some taxon survives filtering.
    for name in EXPORTS:
        if name != "fillet_megan_counts.tsv":
            assert (out / name).exists(), name
    assert not (out / "Analyses").exists()
    assert _read2tax_samples(out / "fillet_read2tax.tsv") == {"S1": 2}
