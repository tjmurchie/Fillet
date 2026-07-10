"""Tests for fillet.gui.merge_dialog -- confirms the Alignment-merge worker
actually runs, rather than crashing on import-time typos.

2026-07 audit finding: _AlignMergeWorker._run() imported `load_taxonomy` from
fillet.taxonomy and `iter_maf_hits` from fillet.io -- NEITHER function exists
(taxonomy.py only has Taxonomy.from_ncbi()/.from_tsv()/.from_paths(); io.py's
real MAF parser is iter_last_maf_hits()). Since these are runtime imports
inside _run() (called from the QThread's run(), itself wrapped in a
try/except that routes to self.error.emit()), the Alignment-merge stage
never crashed the GUI -- it just always failed immediately with an
ImportError the moment a user selected it and clicked "Merge && Reclassify",
silently reported only in the merge dialog's own error box/log. Confirmed
via a direct `from fillet.taxonomy import load_taxonomy` / `from fillet.io
import iter_maf_hits` repro (both ImportError) before fixing.
"""
from __future__ import annotations

import json

import pytest

qtpy = pytest.importorskip("qtpy")

from fillet.gui.merge_dialog import _AlignMergeWorker, _SampleInfo  # noqa: E402
from fillet.io import Hit  # noqa: E402


_NODES_DMP = "\n".join([
    "1\t|\t1\t|\tno rank\t|",
    "2\t|\t1\t|\tsuperkingdom\t|",
    "9606\t|\t2\t|\tspecies\t|",
]) + "\n"

_NAMES_DMP = "\n".join([
    "1\t|\troot\t|\t\t|\tscientific name\t|",
    "2\t|\tBacteria\t|\t\t|\tscientific name\t|",
    "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|",
]) + "\n"


def _write_taxdump(tmp_path):
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text(_NODES_DMP, encoding="utf-8")
    names.write_text(_NAMES_DMP, encoding="utf-8")
    return nodes, names


class TestAlignMergeWorkerUsesRealFunctions:
    def test_run_does_not_raise_import_error(self, tmp_path, monkeypatch):
        nodes, _names = _write_taxdump(tmp_path)

        maf1 = tmp_path / "s1.last.maf"
        maf1.write_text("# fake maf, content irrelevant -- parsing is monkeypatched\n", encoding="utf-8")

        info = _SampleInfo(db_path="unused", sample_id="s1", maf_path=str(maf1))
        out_path = tmp_path / "merged.fillet"

        fake_hits = [
            Hit(read_id="r1", subject_id="acc1", taxid="9606", bitscore=80.0,
                evalue=1e-20, pident=98.0, aln_len=60, qlen=60, qcov=1.0),
        ]

        import fillet.io as fillet_io
        monkeypatch.setattr(fillet_io, "iter_last_maf_hits", lambda path, **kw: iter(fake_hits))

        worker = _AlignMergeWorker(
            sample_infos=[info], merged_name="merged", out_path=str(out_path),
            classifier_kwargs={}, nodes_path=str(nodes), blast_db_dir="",
        )

        errors = []
        done = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker.done.connect(lambda path: done.append(path))

        worker._run()

        assert not errors, f"worker reported an error: {errors}"
        assert "ImportError" not in "".join(errors)
        assert done == [str(out_path)]
        assert out_path.exists()

    def test_missing_names_dmp_gives_clear_error_not_a_crash(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(_NODES_DMP, encoding="utf-8")
        # deliberately no names.dmp written alongside it

        maf1 = tmp_path / "s1.last.maf"
        maf1.write_text("# fake maf\n", encoding="utf-8")

        info = _SampleInfo(db_path="unused", sample_id="s1", maf_path=str(maf1))
        worker = _AlignMergeWorker(
            sample_infos=[info], merged_name="merged", out_path=str(tmp_path / "out.fillet"),
            classifier_kwargs={}, nodes_path=str(nodes), blast_db_dir="",
        )
        errors = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker._run()
        assert errors and "names.dmp" in errors[0]
        assert "ImportError" not in errors[0]
