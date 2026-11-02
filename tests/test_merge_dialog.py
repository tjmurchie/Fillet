"""Tests for fillet.gui.merge_dialog -- the merge wizard's sample-selection,
compatibility-check, and worker-dispatch logic for all four merge stages
(FASTQ command generation, screening-stage reclassify, alignment-stage
reclassify, records-stage reclassify)."""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.merge_dialog import (  # noqa: E402
    MergeWizardDialog,
    _AlignMergeWorker,
    _ClassifyMergeWorker,
    _ScreeningMergeWorker,
    _SampleInfo,
    _cli_default_classifier_config,
    _discover_nodes_path,
)


_NODES_DMP = "\n".join([
    "1\t|\t1\t|\tno rank\t|",
    "2\t|\t1\t|\tsuperkingdom\t|",
    "9606\t|\t2\t|\tspecies\t|",
]) + "\n"


class TestAlignMergeWorkerDelegatesToSharedFunction:
    """_AlignMergeWorker used to hand-roll MAF concatenation, taxonomy
    loading, RelicLCAClassifier construction, and summarize_assignments()
    directly inside _run() -- a parallel, independently-maintained
    reimplementation of metagenome.merge_samples_at_alignment_stage() (no
    read-ID namespacing, a hardcoded em_iterations=3 that never matched the
    CLI's own default of 1, and no UniWeight/barcode/blank-control wiring).
    _AlignMergeWorker is now a thin wrapper around that shared function --
    these tests cover the wrapper's own plumbing (converting _SampleInfo ->
    MergeSampleSource, forwarding args, the output-rename step, routing
    exceptions through the error signal), not the merge logic itself (already
    covered directly in test_metagenome.py's TestMergeSamplesAtAlignmentStage
    and test_align.py's TestMergeMafsReadIdPrefixing/TestMergeQueryFastas)."""

    def test_converts_sample_infos_and_calls_shared_function(self, tmp_path, monkeypatch):
        import fillet.metagenome as metagenome_mod

        maf1 = tmp_path / "s1.last.maf"
        maf1.write_text("maf1", encoding="utf-8")
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1\nACGT\n", encoding="utf-8")
        info1 = _SampleInfo(db_path="unused1", sample_id="s1", maf_path=str(maf1), query=str(fasta1))

        maf2 = tmp_path / "s2.last.maf"
        maf2.write_text("maf2", encoding="utf-8")
        fasta2 = tmp_path / "s2.dedup.fasta"
        fasta2.write_text(">r1\nTTTT\n", encoding="utf-8")
        info2 = _SampleInfo(db_path="unused2", sample_id="s2", maf_path=str(maf2), query=str(fasta2))

        out_path = tmp_path / "out" / "merged.fillet"
        captured: dict = {}

        def _fake_merge(sources, merged_name, outdir, **kwargs):
            captured["sources"] = sources
            captured["merged_name"] = merged_name
            captured["outdir"] = Path(outdir)
            captured["kwargs"] = kwargs
            # simulate the real function: the .fillet lands at output_path
            # and the returned dict says so
            target = Path(kwargs["output_path"])
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text("fake", encoding="utf-8")
            return {"fillet_path": str(target)}

        monkeypatch.setattr(metagenome_mod, "merge_samples_at_alignment_stage", _fake_merge)

        worker = _AlignMergeWorker(
            sample_infos=[info1, info2], merged_name="merged", out_path=str(out_path),
            nodes_path="/fake/nodes.dmp",
        )
        errors = []
        done = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker.done.connect(lambda path: done.append(path))
        worker._run()

        assert not errors, f"worker reported an error: {errors}"
        assert done == [str(out_path)]
        assert out_path.exists()
        assert [s.sample_id for s in captured["sources"]] == ["s1", "s2"]
        assert captured["merged_name"] == "merged"
        assert captured["kwargs"]["nodes_path"] == "/fake/nodes.dmp"
        assert Path(captured["kwargs"]["output_path"]) == out_path
        assert captured["kwargs"]["overwrite"] is True

    def test_missing_result_file_is_an_error_not_done(self, tmp_path, monkeypatch):
        import fillet.metagenome as metagenome_mod

        maf1 = tmp_path / "s1.last.maf"
        maf1.write_text("maf1", encoding="utf-8")
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1\nACGT\n", encoding="utf-8")
        info = _SampleInfo(db_path="unused", sample_id="s1", maf_path=str(maf1), query=str(fasta1))
        monkeypatch.setattr(
            metagenome_mod, "merge_samples_at_alignment_stage",
            lambda *a, **kw: {"fillet_path": str(tmp_path / "never_written.fillet")},
        )
        worker = _AlignMergeWorker(
            sample_infos=[info], merged_name="merged", out_path=str(tmp_path / "out.fillet"),
            nodes_path="/fake/nodes.dmp",
        )
        errors, done = [], []
        worker.error.connect(errors.append)
        worker.done.connect(done.append)
        worker._run()
        assert errors and not done

    def test_to_merge_source_value_error_routes_to_error_signal_not_a_crash(self, tmp_path):
        # No maf_path/query discovered -> _SampleInfo.to_merge_source() raises.
        info = _SampleInfo(db_path="unused", sample_id="s1")
        worker = _AlignMergeWorker(
            sample_infos=[info], merged_name="merged", out_path=str(tmp_path / "out.fillet"),
            nodes_path="/fake/nodes.dmp",
        )
        errors = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker._run()
        assert errors
        assert "ImportError" not in errors[0]

    def test_shared_function_value_error_routes_to_error_signal_not_a_crash(self, tmp_path, monkeypatch):
        import fillet.metagenome as metagenome_mod

        maf1 = tmp_path / "s1.last.maf"
        maf1.write_text("maf1", encoding="utf-8")
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1\nACGT\n", encoding="utf-8")
        info = _SampleInfo(db_path="unused", sample_id="s1", maf_path=str(maf1), query=str(fasta1))

        def _raise(*a, **kw):
            raise ValueError("names.dmp not found at /fake/names.dmp")

        monkeypatch.setattr(metagenome_mod, "merge_samples_at_alignment_stage", _raise)

        worker = _AlignMergeWorker(
            sample_infos=[info], merged_name="merged", out_path=str(tmp_path / "out.fillet"),
            nodes_path="/fake/nodes.dmp",
        )
        errors = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker._run()
        assert errors and "names.dmp" in errors[0]


class TestScreeningMergeWorkerDelegatesToSharedFunction:
    """_ScreeningMergeWorker is a thin wrapper around metagenome.
    merge_samples_at_screening_stage() -- same shape as
    TestAlignMergeWorkerDelegatesToSharedFunction above, but for the
    screening-stage variant (pools preprocessed-but-not-screened query
    FASTAs, no MAF/reference-DB-match requirement)."""

    def test_converts_sample_infos_and_calls_shared_function(self, tmp_path, monkeypatch):
        import fillet.metagenome as metagenome_mod

        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1\nACGT\n", encoding="utf-8")
        info1 = _SampleInfo(db_path="unused1", sample_id="s1", query=str(fasta1))

        fasta2 = tmp_path / "s2.dedup.fasta"
        fasta2.write_text(">r1\nTTTT\n", encoding="utf-8")
        info2 = _SampleInfo(db_path="unused2", sample_id="s2", query=str(fasta2))

        out_path = tmp_path / "out" / "merged.fillet"
        captured: dict = {}

        def _fake_merge(sources, merged_name, outdir, **kwargs):
            captured["sources"] = sources
            captured["merged_name"] = merged_name
            captured["outdir"] = Path(outdir)
            captured["kwargs"] = kwargs
            target = Path(kwargs["output_path"])
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text("fake", encoding="utf-8")
            return {"fillet_path": str(target)}

        monkeypatch.setattr(metagenome_mod, "merge_samples_at_screening_stage", _fake_merge)

        worker = _ScreeningMergeWorker(
            sample_infos=[info1, info2], merged_name="merged", out_path=str(out_path),
            nodes_path="/fake/nodes.dmp", kraken_db="/fake/kraken", blast_db_dir="/fake/nt",
        )
        errors = []
        done = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker.done.connect(lambda path: done.append(path))
        worker._run()

        assert not errors, f"worker reported an error: {errors}"
        assert done == [str(out_path)]
        assert out_path.exists()
        assert [s.sample_id for s in captured["sources"]] == ["s1", "s2"]
        assert captured["merged_name"] == "merged"
        assert captured["kwargs"]["nodes_path"] == "/fake/nodes.dmp"
        assert captured["kwargs"]["kraken_db"] == "/fake/kraken"
        assert captured["kwargs"]["blast_db_dir"] == "/fake/nt"
        assert Path(captured["kwargs"]["output_path"]) == out_path

    def test_to_screening_merge_source_value_error_routes_to_error_signal_not_a_crash(self, tmp_path):
        # No query discovered -> _SampleInfo.to_screening_merge_source() raises.
        info = _SampleInfo(db_path="unused", sample_id="s1")
        worker = _ScreeningMergeWorker(
            sample_infos=[info], merged_name="merged", out_path=str(tmp_path / "out.fillet"),
            nodes_path="/fake/nodes.dmp", kraken_db="/fake/kraken", blast_db_dir="/fake/nt",
        )
        errors = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker._run()
        assert errors
        assert "ImportError" not in errors[0]

    def test_shared_function_value_error_routes_to_error_signal_not_a_crash(self, tmp_path, monkeypatch):
        import fillet.metagenome as metagenome_mod

        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1\nACGT\n", encoding="utf-8")
        info = _SampleInfo(db_path="unused", sample_id="s1", query=str(fasta1))

        def _raise(*a, **kw):
            raise ValueError("names.dmp not found at /fake/names.dmp")

        monkeypatch.setattr(metagenome_mod, "merge_samples_at_screening_stage", _raise)

        worker = _ScreeningMergeWorker(
            sample_infos=[info], merged_name="merged", out_path=str(tmp_path / "out.fillet"),
            nodes_path="/fake/nodes.dmp", kraken_db="/fake/kraken", blast_db_dir="/fake/nt",
        )
        errors = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker._run()
        assert errors and "names.dmp" in errors[0]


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

    def test_run_align_auto_discovers_nodes_path(self, monkeypatch, tmp_path):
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
        # CLI-default LCA filtering now applies inside
        # merge_samples_at_alignment_stage() itself (see test_metagenome.py's
        # TestMergeSamplesAtAlignmentStage) -- the dialog no longer builds or
        # passes a classifier config at all.
        assert "classifier_kwargs" not in captured

    def test_run_screening_auto_discovers_nodes_kraken_and_blast_db(self, monkeypatch, tmp_path):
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
            "fillet.gui.merge_dialog._ScreeningMergeWorker",
            self._make_fake_worker_class(captured),
        )
        # If auto-discovery didn't work for any of nodes/kraken_db/blast_db_dir,
        # _run_screening would fall back to a real (modal) file picker -- fail
        # the test instead of hanging if that happens.
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QFileDialog.getOpenFileName",
            lambda *a, **kw: (_ for _ in ()).throw(AssertionError("should not need the nodes.dmp file picker")),
        )
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QFileDialog.getExistingDirectory",
            lambda *a, **kw: (_ for _ in ()).throw(AssertionError("should not need the DB directory picker")),
        )

        info = _SampleInfo(
            db_path=str(db_path), sample_id="s1", query=str(tmp_path / "s1.dedup.fasta"),
            kraken_db="/db/kraken", blast_db_dir="/db/nt",
        )
        dlg._run_screening([info], "merged", str(tmp_path / "out.fillet"))

        assert captured["nodes_path"] == str(nodes)
        assert captured["kraken_db"] == "/db/kraken"
        assert captured["blast_db_dir"] == "/db/nt"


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

    def test_classify_worker_namespaces_read_id_by_sample_to_prevent_collision(self, tmp_path, monkeypatch):
        """2026-10 audit finding: the worker pooled hits by the DB's bare
        stored read_id, which is only unique WITHIN a sample (the schema's
        real key is sample_id::read_id::i). Two different samples sharing an
        auto-generated/simulator-derived read_id (routine for this project's
        own gargammel/ART validation data) silently fused into ONE record,
        unioning their unrelated hit lists and losing one sample's read
        entirely. The fix namespaces the pooling key by sample_id, matching
        align.merge_mafs()'s own already-established "<sample_id>:<id>"
        convention."""
        import fillet.relic_lca as relic_lca_mod

        captured: dict = {}
        real_classify = relic_lca_mod.RelicLCAClassifier.classify_groups_with_em

        def _spy(self, groups_iter, **kwargs):
            groups = dict(groups_iter)
            captured["groups"] = groups
            return real_classify(self, iter(groups.items()), **kwargs)

        monkeypatch.setattr(
            relic_lca_mod.RelicLCAClassifier, "classify_groups_with_em", _spy,
        )

        # Two DIFFERENT samples, same read_id "r1", each with ITS OWN distinct hit.
        db1 = tmp_path / "s1.fillet"
        con1 = sqlite3.connect(str(db1))
        con1.execute("CREATE TABLE taxon(taxid TEXT, parent_taxid TEXT, rank TEXT, name TEXT)")
        con1.execute("INSERT INTO taxon VALUES ('1', '1', 'no rank', 'root')")
        con1.execute("INSERT INTO taxon VALUES ('9606', '1', 'species', 'Homo sapiens')")
        con1.execute(
            "CREATE TABLE read_assignment(sample_id TEXT, read_id TEXT, read_sequence TEXT, payload_json TEXT)"
        )
        payload1 = json.dumps({"hits": [{
            "subject_id": "acc_human", "taxid": "9606", "bitscore": 80.0, "evalue": 1e-20,
            "pident": 98.0, "aln_len": 60, "qlen": 60, "qcov": 1.0,
        }]})
        con1.execute("INSERT INTO read_assignment VALUES ('s1', 'r1', 'ACGTACGT', ?)", (payload1,))
        con1.commit()
        con1.close()

        db2 = tmp_path / "s2.fillet"
        con2 = sqlite3.connect(str(db2))
        con2.execute("CREATE TABLE taxon(taxid TEXT, parent_taxid TEXT, rank TEXT, name TEXT)")
        con2.execute("INSERT INTO taxon VALUES ('1', '1', 'no rank', 'root')")
        con2.execute("INSERT INTO taxon VALUES ('2', '1', 'superkingdom', 'Bacteria')")
        con2.execute(
            "CREATE TABLE read_assignment(sample_id TEXT, read_id TEXT, read_sequence TEXT, payload_json TEXT)"
        )
        payload2 = json.dumps({"hits": [{
            "subject_id": "acc_bacteria", "taxid": "2", "bitscore": 70.0, "evalue": 1e-15,
            "pident": 95.0, "aln_len": 55, "qlen": 55, "qcov": 1.0,
        }]})
        con2.execute("INSERT INTO read_assignment VALUES ('s2', 'r1', 'TTTTTTTT', ?)", (payload2,))
        con2.commit()
        con2.close()

        info1 = _SampleInfo(db_path=str(db1), sample_id="s1")
        info2 = _SampleInfo(db_path=str(db2), sample_id="s2")
        worker = _ClassifyMergeWorker(
            sample_infos=[info1, info2], merged_name="merged",
            out_path=str(tmp_path / "out.fillet"), classifier_kwargs={},
        )
        errors = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker._run()

        assert not errors, f"worker reported an error: {errors}"
        groups = captured["groups"]
        assert len(groups) == 2, (
            f"expected 2 distinct pooled reads (one per sample), got "
            f"{len(groups)}: {sorted(groups.keys())} -- a collision fused them"
        )
        assert "s1:r1" in groups and "s2:r1" in groups
        # Each pooled read must carry ONLY its own sample's hit, not the union
        # of both -- this is the actual chimeric-record symptom the bug caused.
        assert len(groups["s1:r1"]) == 1
        assert groups["s1:r1"][0].taxid == "9606"
        assert len(groups["s2:r1"]) == 1
        assert groups["s2:r1"][0].taxid == "2"

    def test_classify_worker_preserves_a_genuine_zero_evalue(self, tmp_path, monkeypatch):
        """2026-10 audit finding: `float(h.get("evalue") or 1)` treats a
        genuinely strong hit's real evalue of 0.0 (the strongest possible
        value) as the weakest placeholder 1.0, since 0.0 is falsy in Python --
        demoting exactly the merge's STRONGEST hits to fail the real
        max_evalue=1e-5 filter and be reported as unclassified."""
        import fillet.relic_lca as relic_lca_mod

        captured: dict = {}
        real_classify = relic_lca_mod.RelicLCAClassifier.classify_groups_with_em

        def _spy(self, groups_iter, **kwargs):
            groups = dict(groups_iter)
            captured["groups"] = groups
            return real_classify(self, iter(groups.items()), **kwargs)

        monkeypatch.setattr(
            relic_lca_mod.RelicLCAClassifier, "classify_groups_with_em", _spy,
        )

        db_path = self._make_classify_sqlite(tmp_path)
        con = sqlite3.connect(db_path)
        payload = json.dumps({"hits": [{
            "subject_id": "acc1", "taxid": "9606", "bitscore": 200.0, "evalue": 0.0,
            "pident": 100.0, "aln_len": 60, "qlen": 60, "qcov": 1.0,
        }]})
        con.execute("UPDATE read_assignment SET payload_json = ? WHERE read_id = 'r1'", (payload,))
        con.commit()
        con.close()

        info = _SampleInfo(db_path=db_path, sample_id="s1")
        worker = _ClassifyMergeWorker(
            sample_infos=[info], merged_name="merged",
            out_path=str(tmp_path / "out.fillet"), classifier_kwargs={},
        )
        errors = []
        worker.error.connect(lambda msg: errors.append(msg))
        worker._run()

        assert not errors, f"worker reported an error: {errors}"
        hit = captured["groups"]["s1:r1"][0]
        assert hit.evalue == 0.0, f"expected the real evalue 0.0 to survive, got {hit.evalue}"

    # _AlignMergeWorker no longer builds/forwards a classifier config itself --
    # it delegates entirely to metagenome.merge_samples_at_alignment_stage(),
    # which gets CLI-default LCA filtering for free via run_sample_align_classify().
    # See TestAlignMergeWorkerDelegatesToSharedFunction above and
    # test_metagenome.py's TestMergeSamplesAtAlignmentStage.


class TestRunOutputPathGuard:
    """2026-10 audit finding: write_viewer_sqlite() unconditionally unlinks
    whatever already exists at out_path before writing, and _path_edit is a
    plain QLineEdit (not QFileDialog.getSaveFileName()), so the dialog bypassed
    Qt's normal save-overwrite confirmation entirely. Pointing the output path
    at one of the selected source .fillet files destroyed that source with no
    warning, reported back as a plain success. _run() must refuse that case
    outright and require confirmation for any other pre-existing output path,
    before ever constructing a worker."""

    class _FakeSignal:
        def connect(self, *_a, **_kw):
            pass

        def emit(self, *_a, **_kw):
            pass

    def _make_fake_worker_class(self, captured: dict):
        outer = self

        class _FakeWorker:
            def __init__(self, **kwargs):
                captured["started"] = True
                captured.update(kwargs)
                self.progress = outer._FakeSignal()
                self.done = outer._FakeSignal()
                self.error = outer._FakeSignal()

            def start(self):
                pass

        return _FakeWorker

    def _make_dialog_with_one_sample(self, tmp_path, monkeypatch, out_path):
        captured: dict = {}
        dlg = MergeWizardDialog(db=None)
        monkeypatch.setattr(
            "fillet.gui.merge_dialog._ClassifyMergeWorker",
            self._make_fake_worker_class(captured),
        )
        src = tmp_path / "source.fillet"
        src.write_bytes(b"source db content")
        dlg._add_sample_checkbox(str(src), "S1", check=True)
        dlg._name_edit.setText("merged")
        dlg._path_edit.setText(out_path)
        return dlg, src, captured

    def test_refuses_when_output_equals_a_source(self, tmp_path, monkeypatch):
        src_path = str(tmp_path / "source.fillet")
        dlg, src, captured = self._make_dialog_with_one_sample(tmp_path, monkeypatch, src_path)
        # Not actually a real sample path until _add_sample_checkbox ran above --
        # out_path must match it exactly for the guard to trigger.
        dlg._path_edit.setText(str(src))

        critical_calls = []
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QMessageBox.critical",
            lambda *a, **kw: critical_calls.append(a),
        )
        question_calls = []
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QMessageBox.question",
            lambda *a, **kw: question_calls.append(a),
        )

        dlg._run()

        assert critical_calls, "expected a refusal dialog when output == source"
        assert not question_calls, "must refuse outright, never ask to confirm this case"
        assert "started" not in captured, "worker must not run when output == source"
        assert src.read_bytes() == b"source db content"  # untouched

    def test_requires_confirmation_when_output_exists(self, tmp_path, monkeypatch):
        out = tmp_path / "existing_output.fillet"
        out.write_bytes(b"stale existing output")
        dlg, src, captured = self._make_dialog_with_one_sample(tmp_path, monkeypatch, str(out))

        from qtpy.QtWidgets import QMessageBox
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QMessageBox.question",
            lambda *a, **kw: QMessageBox.No,
        )

        dlg._run()

        assert "started" not in captured, "worker must not run when the user declines to overwrite"
        assert out.read_bytes() == b"stale existing output"  # untouched

    def test_proceeds_when_user_confirms_overwrite(self, tmp_path, monkeypatch):
        out = tmp_path / "existing_output.fillet"
        out.write_bytes(b"stale existing output")
        dlg, src, captured = self._make_dialog_with_one_sample(tmp_path, monkeypatch, str(out))

        from qtpy.QtWidgets import QMessageBox
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QMessageBox.question",
            lambda *a, **kw: QMessageBox.Yes,
        )

        dlg._run()

        assert captured.get("started"), "worker should run once the user confirms overwrite"

    def test_proceeds_with_no_prompt_when_output_is_new(self, tmp_path, monkeypatch):
        out_path = str(tmp_path / "brand_new_output.fillet")
        dlg, src, captured = self._make_dialog_with_one_sample(tmp_path, monkeypatch, out_path)

        from qtpy.QtWidgets import QMessageBox as _QMB
        for _name in ("critical", "question"):
            monkeypatch.setattr(
                f"fillet.gui.merge_dialog.QMessageBox.{_name}",
                lambda *a, **kw: (_ for _ in ()).throw(
                    AssertionError(f"QMessageBox.{_name} should not fire for a new output path")
                ),
            )

        dlg._run()

        assert captured.get("started"), "worker should run normally for a brand-new output path"


class TestOnDoneMergeSignalOrdering:
    """2026-10 audit finding: merge_done was emit()ed BEFORE the "Open in
    viewer?" Yes/No question was even shown. main_window._on_merge_done()
    opens the merged database the instant it receives that signal, so by the
    time the user saw the prompt the database had already been opened --
    answering "No" was a no-op for its own stated purpose. merge_done must
    only fire on an actual Yes answer."""

    def test_no_answer_does_not_emit_merge_done(self, tmp_path, monkeypatch):
        from qtpy.QtWidgets import QMessageBox
        dlg = MergeWizardDialog(db=None)
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QMessageBox.question",
            lambda *a, **kw: QMessageBox.No,
        )
        emitted = []
        dlg.merge_done.connect(lambda path: emitted.append(path))

        dlg._on_done(str(tmp_path / "merged.fillet"))

        assert not emitted, "merge_done must not fire when the user answers No"

    def test_yes_answer_emits_merge_done(self, tmp_path, monkeypatch):
        from qtpy.QtWidgets import QMessageBox
        dlg = MergeWizardDialog(db=None)
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QMessageBox.question",
            lambda *a, **kw: QMessageBox.Yes,
        )
        emitted = []
        dlg.merge_done.connect(lambda path: emitted.append(path))

        out_path = str(tmp_path / "merged.fillet")
        dlg._on_done(out_path)

        assert emitted == [out_path]


class TestAddExtraDbDedup:
    """2026-10 audit finding: the `if path not in self._extra_dbs` dedup check
    only guarded the _extra_dbs list from growing, not checkbox creation
    itself -- the checkbox-creation loop ran unconditionally every time, so
    adding the identical file via "+ Add samples" a second time created
    duplicate checkboxes for the same samples, silently double-counting that
    file's evidence in the eventual merge."""

    def _make_viewer_db(self, path: Path, samples) -> None:
        con = sqlite3.connect(str(path))
        con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
        con.execute("INSERT INTO meta VALUES ('samples', ?)", (json.dumps(samples),))
        con.commit()
        con.close()

    def test_adding_the_same_file_twice_does_not_duplicate_checkboxes(self, tmp_path, monkeypatch):
        db_path = tmp_path / "extra.fillet"
        self._make_viewer_db(db_path, ["S1", "S2"])

        dlg = MergeWizardDialog(db=None)
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QFileDialog.getOpenFileName",
            lambda *a, **kw: (str(db_path), ""),
        )
        info_messages = []
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QMessageBox.information",
            lambda *a, **kw: info_messages.append(a),
        )

        dlg._add_extra_db()
        assert len(dlg._sample_checks) == 2
        assert dlg._extra_dbs.count(str(db_path)) == 1

        dlg._add_extra_db()  # same file again
        assert len(dlg._sample_checks) == 2, "must not create duplicate checkboxes"
        assert dlg._extra_dbs.count(str(db_path)) == 1, "must not double-add to _extra_dbs"
        assert info_messages, "expected an 'already added' notice on the second attempt"

    def test_same_file_via_a_different_path_spelling_is_not_added_twice(self, tmp_path, monkeypatch):
        (tmp_path / "d").mkdir()
        db_path = tmp_path / "d" / "extra.fillet"
        self._make_viewer_db(db_path, ["S1", "S2"])
        # Built as a string: pathlib would normalise the "." away.
        picks = iter([str(db_path), f"{tmp_path}/d/./extra.fillet"])

        dlg = MergeWizardDialog(db=None)
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QFileDialog.getOpenFileName",
            lambda *a, **kw: (next(picks), ""),
        )
        monkeypatch.setattr("fillet.gui.merge_dialog.QMessageBox.information", lambda *a, **kw: None)

        dlg._add_extra_db()
        dlg._add_extra_db()
        assert [sid for _, _, sid in dlg._sample_checks] == ["S1", "S2"]

    def test_the_already_open_database_cannot_be_added_again(self, tmp_path, monkeypatch):
        from fillet.viewer_sqlite import ViewerDB

        db_path = tmp_path / "primary.fillet"
        self._make_viewer_db(db_path, ["S1", "S2"])
        db = ViewerDB(str(db_path))
        try:
            dlg = MergeWizardDialog(db=db)
            assert [sid for _, _, sid in dlg._sample_checks] == ["S1", "S2"]
            monkeypatch.setattr(
                "fillet.gui.merge_dialog.QFileDialog.getOpenFileName",
                lambda *a, **kw: (str(db_path), ""),
            )
            info_messages = []
            monkeypatch.setattr(
                "fillet.gui.merge_dialog.QMessageBox.information",
                lambda *a, **kw: info_messages.append(a),
            )
            dlg._add_extra_db()
            assert [sid for _, _, sid in dlg._sample_checks] == ["S1", "S2"]
            assert info_messages
        finally:
            db.close()


class TestDuplicateSampleIdsAreRefused:
    """Merged read IDs are namespaced by sample ID, so two inputs with the
    same sample ID (e.g. the same library in two files) would be fused or
    counted twice."""

    def test_run_refuses_duplicate_sample_ids_before_starting_a_worker(self, tmp_path, monkeypatch):
        dlg = MergeWizardDialog(db=None)
        started = []
        monkeypatch.setattr(
            "fillet.gui.merge_dialog._ClassifyMergeWorker",
            lambda **kw: started.append(kw),
        )
        warnings = []
        monkeypatch.setattr(
            "fillet.gui.merge_dialog.QMessageBox.warning",
            lambda *a, **kw: warnings.append(a),
        )
        dlg._add_sample_checkbox(str(tmp_path / "a.fillet"), "S1", check=True)
        dlg._add_sample_checkbox(str(tmp_path / "b.fillet"), "S1", check=True)
        dlg._path_edit.setText(str(tmp_path / "out.fillet"))

        dlg._run()

        assert not started
        assert warnings and "S1" in warnings[0][2]

    def test_classify_worker_refuses_duplicate_sample_ids(self, tmp_path):
        infos = [
            _SampleInfo(db_path=str(tmp_path / "a.fillet"), sample_id="S1"),
            _SampleInfo(db_path=str(tmp_path / "b.fillet"), sample_id="S1"),
        ]
        worker = _ClassifyMergeWorker(
            sample_infos=infos, merged_name="merged", out_path=str(tmp_path / "o.fillet"),
            classifier_kwargs={},
        )
        errors = []
        worker.error.connect(errors.append)
        worker._run()
        assert errors and "S1" in errors[0]


class TestCompatibilityPanelChecksLastDbPrefix:
    """merge_samples_at_alignment_stage() refuses samples whose LAST DB
    prefixes differ, so the panel must not offer the Alignment stage for them
    just because their BLAST DB dir matches."""

    def _infos(self, tmp_path, prefix1, prefix2):
        return [
            _SampleInfo(db_path=str(tmp_path / f"{sid}.fillet"), sample_id=sid,
                        blast_db_dir="/db/nt", last_db_prefix=prefix,
                        maf_path=str(tmp_path / f"{sid}.maf"), query=str(tmp_path / f"{sid}.fa"),
                        config_found=True, maf_exists=True)
            for sid, prefix in (("s1", prefix1), ("s2", prefix2))
        ]

    def test_different_prefixes_are_not_ok(self, tmp_path):
        from fillet.gui.merge_dialog import _analyse_compatibility
        status, _colour, msg = _analyse_compatibility(
            self._infos(tmp_path, "/r/RunData/s1/alignment/subset_last_db/s1",
                        "/r/RunData/s2/alignment/subset_last_db/s2"))
        assert status == "warn"
        assert "LAST" in msg

    def test_same_prefix_is_ok(self, tmp_path):
        from fillet.gui.merge_dialog import _analyse_compatibility
        status, _colour, _msg = _analyse_compatibility(
            self._infos(tmp_path, "/r/shared_db", "/r/shared_db"))
        assert status == "ok"

    def test_dialog_disables_alignment_radio_for_different_prefixes(self, tmp_path, monkeypatch):
        from fillet.gui import merge_dialog as md
        infos = {i.sample_id: i for i in self._infos(tmp_path, "/r/a/s1", "/r/b/s2")}
        monkeypatch.setattr(md, "_detect_sample_info", lambda path, sid: infos[sid])
        dlg = MergeWizardDialog(db=None)
        dlg._add_sample_checkbox(infos["s1"].db_path, "s1", check=True)
        dlg._add_sample_checkbox(infos["s2"].db_path, "s2", check=True)
        dlg._refresh_compatibility()
        assert not dlg._stage_radios[md._STAGE_ALIGN].isEnabled()
        assert not dlg._stage_radios[md._STAGE_ALIGN].isChecked()
