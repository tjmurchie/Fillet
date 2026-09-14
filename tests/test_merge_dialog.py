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
import sqlite3

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.merge_dialog import (  # noqa: E402
    MergeWizardDialog,
    _AlignMergeWorker,
    _ClassifyMergeWorker,
    _SampleInfo,
    _cli_default_classifier_config,
    _discover_nodes_path,
)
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


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


class TestCliDefaultClassifierConfig:
    """M22: merge/reclassify workers used to build their RelicLCAClassifier
    from classifier_kwargs={} -- an empty dict -- never calling
    apply_config_overrides()/apply_mode_profile() the way every real CLI
    invocation does. That silently dropped the CLI's default
    min_composite_authenticity=0.20 floor (relic_lca.py's own library default
    is 0.0/no-filtering), so merged output used unfiltered output instead of
    matching what both source runs actually applied.
    """

    def test_matches_cli_min_composite_authenticity_default(self):
        from fillet.cli import _QUICK_LCA_CLI_DEFAULTS

        cfg = _cli_default_classifier_config()
        assert cfg["summary"]["min_composite_authenticity"] == pytest.approx(
            _QUICK_LCA_CLI_DEFAULTS["min_composite_authenticity"]
        )
        # The CLI-visible default (0.20) must differ from the raw library
        # default (0.0) -- otherwise this test wouldn't actually catch a
        # regression back to an empty/no-op config.
        assert cfg["summary"]["min_composite_authenticity"] != 0.0

    def test_matches_default_config_toml_hit_filters(self):
        """The classify/align workers re-parse raw alignment evidence (MAF
        hits, or stored per-hit payload_json) that a real CLI run would have
        passed through hit_filters (min_bitscore/max_evalue/min_pident/etc.)
        from default_config.toml -- an empty {} config falls back to
        RelicLCAClassifier's own much more permissive internal defaults
        (min_bitscore=0, max_evalue=1e99, min_pident=0), letting low-quality
        hits reach RELIC-LCA scoring that a real per-sample run would have
        already discarded.
        """
        cfg = _cli_default_classifier_config()
        assert cfg["hit_filters"]["min_bitscore"] == 40.0
        assert cfg["hit_filters"]["min_pident"] == 80.0

    def test_used_by_relic_lca_classifier_not_just_a_dead_helper(self):
        """Confirms the config this helper builds actually changes
        RelicLCAClassifier's cached filter thresholds relative to {} -- i.e.
        this isn't just a helper function that computes the right values but
        is never actually wired into the classifier.
        """
        from fillet.relic_lca import RelicLCAClassifier
        from fillet.taxonomy import Taxon, Taxonomy

        taxonomy = Taxonomy(taxa={"1": Taxon(taxid="1", parent="1", rank="no rank", name="root")}, root_taxid="1")

        clf_empty = RelicLCAClassifier(taxonomy=taxonomy, config={})
        assert clf_empty._min_bitscore == 0.0

        clf_cli = RelicLCAClassifier(taxonomy=taxonomy, config=_cli_default_classifier_config())
        assert clf_cli._min_bitscore == 40.0


class TestDiscoverNodesPath:
    """L8: the nodes_path auto-discovery loop in _run_align
    (`for info in infos: if info.config_found: break`) never assigned
    anything to nodes_path -- it always stayed "" and silently fell through
    to the manual file-picker fallback every time, giving a false impression
    of working auto-discovery.
    """

    def _make_db_with_nodes_path(self, tmp_path, sample_id, nodes_path, stage="classify"):
        db_path = tmp_path / f"{sample_id}.fillet"
        con = sqlite3.connect(str(db_path))
        con.execute(
            "CREATE TABLE pipeline_params(stage TEXT NOT NULL, param_key TEXT NOT NULL, "
            "param_value TEXT, PRIMARY KEY(stage, param_key))"
        )
        con.execute(
            "INSERT INTO pipeline_params(stage, param_key, param_value) VALUES (?, ?, ?)",
            (stage, "nodes_path", str(nodes_path)),
        )
        con.commit()
        con.close()
        return db_path

    def test_discovers_nodes_path_from_pipeline_params(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(_NODES_DMP, encoding="utf-8")
        db_path = self._make_db_with_nodes_path(tmp_path, "s1", nodes)

        info = _SampleInfo(db_path=str(db_path), sample_id="s1")
        assert _discover_nodes_path([info]) == str(nodes)

    def test_skips_recorded_path_that_no_longer_exists_on_disk(self, tmp_path):
        missing_nodes = tmp_path / "gone" / "nodes.dmp"  # never created
        db_path = self._make_db_with_nodes_path(tmp_path, "s1", missing_nodes)

        info = _SampleInfo(db_path=str(db_path), sample_id="s1")
        assert _discover_nodes_path([info]) == ""

    def test_no_pipeline_params_table_returns_empty_not_a_crash(self, tmp_path):
        db_path = tmp_path / "s1.fillet"
        con = sqlite3.connect(str(db_path))
        con.execute("CREATE TABLE meta(key TEXT, value TEXT)")
        con.commit()
        con.close()

        info = _SampleInfo(db_path=str(db_path), sample_id="s1")
        assert _discover_nodes_path([info]) == ""

    def test_falls_through_to_second_sample_when_first_has_none(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(_NODES_DMP, encoding="utf-8")

        db1 = tmp_path / "s1.fillet"
        con = sqlite3.connect(str(db1))
        con.execute("CREATE TABLE meta(key TEXT, value TEXT)")
        con.commit()
        con.close()
        db2 = self._make_db_with_nodes_path(tmp_path, "s2", nodes)

        info1 = _SampleInfo(db_path=str(db1), sample_id="s1")
        info2 = _SampleInfo(db_path=str(db2), sample_id="s2")
        assert _discover_nodes_path([info1, info2]) == str(nodes)


class TestMergeDialogWiresRealConfigAndAutoDiscovery:
    """Integration-level checks that MergeWizardDialog._run_classify/_run_align
    actually pass the fixed values through to the worker constructors (not
    just that the standalone helper functions compute the right values in
    isolation)."""

    class _FakeSignal:
        def connect(self, *_a, **_kw):
            pass

        def emit(self, *_a, **_kw):
            pass

    def _make_fake_worker_class(self, captured: dict):
        outer = self

        class _FakeWorker:
            def __init__(self, **kwargs):
                captured.update(kwargs)
                self.progress = outer._FakeSignal()
                self.done = outer._FakeSignal()
                self.error = outer._FakeSignal()

            def start(self):
                pass

        return _FakeWorker

    def test_run_classify_passes_cli_default_config_not_empty_dict(self, monkeypatch, tmp_path):
        dlg = MergeWizardDialog(db=None)
        captured: dict = {}
        monkeypatch.setattr(
            "fillet.gui.merge_dialog._ClassifyMergeWorker",
            self._make_fake_worker_class(captured),
        )

        info = _SampleInfo(db_path=str(tmp_path / "s1.fillet"), sample_id="s1")
        dlg._run_classify([info], "merged", str(tmp_path / "out.fillet"))

        assert captured["classifier_kwargs"] != {}
        assert captured["classifier_kwargs"]["summary"]["min_composite_authenticity"] == pytest.approx(0.20)

    def test_run_align_passes_cli_default_config_and_auto_discovers_nodes_path(self, monkeypatch, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(_NODES_DMP, encoding="utf-8")

        db_path = tmp_path / "s1.fillet"
        con = sqlite3.connect(str(db_path))
        con.execute(
            "CREATE TABLE pipeline_params(stage TEXT NOT NULL, param_key TEXT NOT NULL, "
            "param_value TEXT, PRIMARY KEY(stage, param_key))"
        )
        con.execute(
            "INSERT INTO pipeline_params(stage, param_key, param_value) VALUES ('classify', 'nodes_path', ?)",
            (str(nodes),),
        )
        con.commit()
        con.close()

        dlg = MergeWizardDialog(db=None)
        captured: dict = {}
        monkeypatch.setattr(
            "fillet.gui.merge_dialog._AlignMergeWorker",
            self._make_fake_worker_class(captured),
        )
        # If auto-discovery didn't work, _run_align would fall back to a real
        # (modal) QFileDialog -- fail the test instead of hanging if that happens.
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QFileDialog.getOpenFileName",
            lambda *a, **kw: (_ for _ in ()).throw(AssertionError("should not need the file picker")),
        )

        info = _SampleInfo(db_path=str(db_path), sample_id="s1", maf_path=str(tmp_path / "s1.last.maf"))
        dlg._run_align([info], "merged", str(tmp_path / "out.fillet"))

        assert captured["nodes_path"] == str(nodes)
        assert captured["classifier_kwargs"] != {}
        assert captured["classifier_kwargs"]["summary"]["min_composite_authenticity"] == pytest.approx(0.20)


class TestWorkersForwardConfigToSummarizeAssignments:
    """M22 (part 2): min_composite_authenticity -- and every other
    summary-level filter -- is applied inside summarize_assignments()'s own
    `config` kwarg, not by RelicLCAClassifier. Building a correctly-populated
    classifier config is not sufficient on its own if the workers don't also
    forward it to summarize_assignments(); omitting it there silently
    disables every summary-level filter regardless of what RelicLCAClassifier
    used for scoring.
    """

    def _make_classify_sqlite(self, tmp_path) -> str:
        db_path = tmp_path / "s1.fillet"
        con = sqlite3.connect(str(db_path))
        con.execute("CREATE TABLE taxon(taxid TEXT, parent_taxid TEXT, rank TEXT, name TEXT)")
        con.execute("INSERT INTO taxon VALUES ('1', '1', 'no rank', 'root')")
        con.execute("INSERT INTO taxon VALUES ('9606', '1', 'species', 'Homo sapiens')")
        con.execute(
            "CREATE TABLE read_assignment(sample_id TEXT, read_id TEXT, read_sequence TEXT, payload_json TEXT)"
        )
        payload = json.dumps({"hits": [{
            "subject_id": "acc1", "taxid": "9606", "bitscore": 80.0, "evalue": 1e-20,
            "pident": 98.0, "aln_len": 60, "qlen": 60, "qcov": 1.0,
        }]})
        con.execute("INSERT INTO read_assignment VALUES ('s1', 'r1', 'ACGT', ?)", (payload,))
        con.commit()
        con.close()
        return str(db_path)

    def test_classify_worker_forwards_ckwargs_to_summarize_assignments(self, tmp_path, monkeypatch):
        import fillet.relic_lca as relic_lca_mod

        real_summarize = relic_lca_mod.summarize_assignments
        captured: dict = {}

        def _spy(*args, **kwargs):
            captured["config"] = kwargs.get("config")
            return real_summarize(*args, **kwargs)

        monkeypatch.setattr(relic_lca_mod, "summarize_assignments", _spy)

        db_path = self._make_classify_sqlite(tmp_path)
        info = _SampleInfo(db_path=db_path, sample_id="s1")
        sentinel_cfg = {"summary": {"min_composite_authenticity": 0.987654}}
        worker = _ClassifyMergeWorker(
            sample_infos=[info], merged_name="merged", out_path=str(tmp_path / "out.fillet"),
            classifier_kwargs=sentinel_cfg,
        )
        errors = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker._run()

        assert not errors, f"worker reported an error: {errors}"
        assert captured["config"] == sentinel_cfg

    def test_align_worker_forwards_ckwargs_to_summarize_assignments(self, tmp_path, monkeypatch):
        import fillet.relic_lca as relic_lca_mod

        real_summarize = relic_lca_mod.summarize_assignments
        captured: dict = {}

        def _spy(*args, **kwargs):
            captured["config"] = kwargs.get("config")
            return real_summarize(*args, **kwargs)

        monkeypatch.setattr(relic_lca_mod, "summarize_assignments", _spy)

        nodes, _names = _write_taxdump(tmp_path)
        maf1 = tmp_path / "s1.last.maf"
        maf1.write_text("# fake maf, content irrelevant -- parsing is monkeypatched\n", encoding="utf-8")
        info = _SampleInfo(db_path="unused", sample_id="s1", maf_path=str(maf1))

        fake_hits = [
            Hit(read_id="r1", subject_id="acc1", taxid="9606", bitscore=80.0,
                evalue=1e-20, pident=98.0, aln_len=60, qlen=60, qcov=1.0),
        ]
        import fillet.io as fillet_io
        monkeypatch.setattr(fillet_io, "iter_last_maf_hits", lambda path, **kw: iter(fake_hits))

        sentinel_cfg = {"summary": {"min_composite_authenticity": 0.987654}}
        worker = _AlignMergeWorker(
            sample_infos=[info], merged_name="merged", out_path=str(tmp_path / "out.fillet"),
            classifier_kwargs=sentinel_cfg, nodes_path=str(nodes), blast_db_dir="",
        )
        errors = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker._run()

        assert not errors, f"worker reported an error: {errors}"
        assert captured["config"] == sentinel_cfg
