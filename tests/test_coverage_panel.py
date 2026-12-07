"""Tests for fillet.gui.coverage_panel -- specifically the "select zero
samples must not be treated as select all" bug (2026-07 audit finding, same
class already fixed in damage_panel.py's _DmgWorker): _CovWorker.run()'s
sample-filter branch used a truthy check on `self._selected`, so None (no
filter active) and [] (user explicitly unchecked every sample) were treated
identically -- an explicit empty selection silently showed the full
unfiltered aggregate instead of "no data."
"""
from __future__ import annotations

from unittest.mock import MagicMock, patch

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.coverage_panel import _CovWorker  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


class _FakeDB:
    """Stands in for ViewerDB -- 2 samples' worth of reads for the filtered
    path, plus a distinct db.coverage() result for the unfiltered path, so
    tests can tell which code path actually ran."""

    def __init__(self, path):
        self.path = path
        self.con = MagicMock()

    def reads(self, taxids, sample="__ALL__", limit=None, descendants=True, ordered=False):
        all_reads = [
            {"sample_id": "S1", "best_subject_id": "acc1", "best_hit_name": "n1",
             "best_slen": 100, "best_sstart": 1, "best_send": 50, "posterior": 0.9,
             "read_id": "r1"},
            {"sample_id": "S2", "best_subject_id": "acc2", "best_hit_name": "n2",
             "best_slen": 100, "best_sstart": 1, "best_send": 50, "posterior": 0.9,
             "read_id": "r2"},
        ]
        # Mirror ViewerDB.reads()'s real contract: "__ALL__" (or a falsy
        # value) means no filter; a single sample_id string or a list of
        # sample_ids scopes the result server-side -- the worker under test
        # no longer does its own redundant Python-side membership filtering,
        # so this fake must actually filter (a fake that always returns
        # everything would silently hide a regression where the worker
        # forgot to pass `sample` through to the real DB at all).
        if not sample or sample == "__ALL__":
            return all_reads
        wanted = {sample} if isinstance(sample, str) else set(sample)
        return [r for r in all_reads if r["sample_id"] in wanted]

    def coverage(self, taxids, sample="__ALL__", limit=10000):
        return {"subjects": [{"subject_id": "acc-unfiltered", "name": "unfiltered",
                               "slen": 100, "intervals": []}], "total_reads": 2}


def _run_worker(selected, fake_db=_FakeDB):
    worker = _CovWorker("fake.fillet", ["9606"], selected)
    captured = {}
    worker.finished.connect(lambda cov: captured.update(cov=cov))
    worker.error.connect(lambda msg: captured.update(error=msg))
    with patch("fillet.viewer_sqlite.ViewerDB", fake_db):
        worker.run()
    return captured


class TestCovWorkerSelectedSamplesNoneVsEmpty:
    def test_none_uses_the_unfiltered_db_coverage_path(self):
        captured = _run_worker(None)
        assert "error" not in captured
        cov = captured["cov"]
        assert cov["total_reads"] == 2
        assert cov["subjects"][0]["subject_id"] == "acc-unfiltered"

    def test_empty_list_shows_nothing_not_everything(self):
        # This is the bug: an explicit "select zero samples" must produce an
        # empty coverage result, not silently fall back to the unfiltered
        # db.coverage() aggregate.
        captured = _run_worker([])
        assert "error" not in captured
        assert captured["cov"] == {"subjects": [], "total_reads": 0}

    def test_specific_selection_filters_to_that_sample_only(self):
        captured = _run_worker(["S1"])
        assert "error" not in captured
        cov = captured["cov"]
        assert cov["total_reads"] == 1
        assert cov["subjects"][0]["subject_id"] == "acc1"


class TestCovWorkerScopesTheQueryToSelectedSamples:
    """2026-07 audit finding, HIGH severity: _CovWorker previously fetched
    sample="__ALL__" under a single global limit, then filtered down to
    selected samples in Python -- a real, populated selected sample could be
    starved out if the global cap was consumed by OTHER (deselected)
    samples' rows first. The fix pushes the sample filter into the query
    itself (ViewerDB.reads()'s new list-of-sample_ids support)."""

    def test_selected_samples_passed_as_a_list_not_all(self):
        calls = []
        real_reads = _FakeDB.reads

        def _spy_reads(self, taxids, sample="__ALL__", **kwargs):
            calls.append(sample)
            return real_reads(self, taxids, sample=sample, **kwargs)

        with patch("fillet.viewer_sqlite.ViewerDB", _FakeDB):
            with patch.object(_FakeDB, "reads", _spy_reads):
                _run_worker(["S1"])
        assert calls == [["S1"]], (
            "must query with sample=['S1'] (scoping the limit to just the "
            "selected sample), not sample='__ALL__' followed by a Python filter"
        )


def _make_subject(sid, n_reads, breadth_frac):
    """Synthetic coverage subject: n_reads intervals all covering the first
    breadth_frac fraction of a 100bp reference (fully overlapping, so evenness
    stays high and only breadth varies)."""
    slen = 100
    covered = max(1, int(slen * breadth_frac))
    intervals = [{"a": 0, "b": covered, "posterior": 0.9, "read_id": f"{sid}_{i}"}
                 for i in range(n_reads)]
    return {"subject_id": sid, "name": sid, "slen": slen, "intervals": intervals}


class _ManySubjectsFakeDB:
    """15 distinct subjects: 10 well-covered 'good' ones with 5 reads each
    (sorted first, so they land in the top-10 'subjects' display cap) and 5
    poorly-covered 'bad' ones with 1 read each (sorted after, so they only
    show up in the untruncated 'all_subjects' set)."""

    def __init__(self, path):
        self.path = path
        self.con = MagicMock()

    def reads(self, taxids, sample="__ALL__", limit=None, descendants=True, ordered=False):
        reads = []
        for i in range(10):
            for j in range(5):
                reads.append({"sample_id": "S1", "best_subject_id": f"good{i}",
                              "best_hit_name": f"good{i}", "best_slen": 100,
                              "best_sstart": 1, "best_send": 100, "posterior": 0.9,
                              "read_id": f"good{i}_{j}"})
        for i in range(5):
            reads.append({"sample_id": "S1", "best_subject_id": f"bad{i}",
                          "best_hit_name": f"bad{i}", "best_slen": 100,
                          "best_sstart": 1, "best_send": 2, "posterior": 0.9,
                          "read_id": f"bad{i}"})
        return reads


class TestCovWorkerCoverageIncludesAllSubjects:
    """2026-07-14 audit finding, MEDIUM severity: the coverage Score badge
    was computed from only the top-10-by-read-count subjects, silently
    inconsistent with the untruncated reads-count text shown next to it.
    _CovWorker's manual per-selected-samples branch must return the full,
    untruncated subject set (as 'all_subjects') alongside the display-capped
    'subjects' list, so the caller can score the true full set."""

    def test_all_subjects_present_and_untruncated(self):
        captured = _run_worker(["S1"], fake_db=_ManySubjectsFakeDB)
        assert "error" not in captured
        cov = captured["cov"]
        assert len(cov["subjects"]) == 10
        assert len(cov["all_subjects"]) == 15
        got_ids = {s["subject_id"] for s in cov["all_subjects"]}
        assert got_ids == {f"good{i}" for i in range(10)} | {f"bad{i}" for i in range(5)}


class TestScoreBadgeUsesFullSubjectSetNotJustTop10:
    """Same finding as above, but at the render layer: CoveragePanel._on_loaded
    must compute the Score badge from cov['all_subjects'] (the full set), not
    cov['subjects'] (the top-10-by-read-count display cap) -- otherwise a
    taxon with >10 covered references gets a score reflecting only its
    busiest 10 loci while the title text beside it reports the true total."""

    def _build_cov(self):
        good = [_make_subject(f"good{i}", n_reads=5, breadth_frac=1.0) for i in range(10)]
        # (2026-12-04: references are weighted by their reads, so the poorly covered ones carry 4 reads each here --
        # still fewer than the good ones' 5, so they only appear in the untruncated all_subjects set)
        bad = [_make_subject(f"bad{i}", n_reads=4, breadth_frac=0.01) for i in range(5)]
        all_subs = sorted(good + bad, key=lambda x: len(x["intervals"]), reverse=True)
        return {"subjects": all_subs[:10], "all_subjects": all_subs, "total_reads": 70}

    def test_score_reflects_all_subjects_not_just_top_10(self):
        from fillet.gui.coverage_panel import CoveragePanel
        panel = CoveragePanel()
        panel._taxon_name = "TestTaxon"
        panel._on_loaded(self._build_cov())
        badge_text = panel._score_badge.text()
        assert badge_text.startswith("Cov. score ")      # W69 relabel
        assert "(loaded reads)" in badge_text
        score = float(badge_text.split(" ")[2])
        # A top-10-only score would be ~1.0 (all 10 displayed subjects are
        # the fully-covered "good" ones) -- the true score across all 15
        # subjects (10 good + 5 nearly-uncovered "bad") must be measurably
        # lower, proving the badge used the full set, not the display cap.
        assert score < 0.9, (
            f"score badge = {score} looks like it was computed from only the "
            f"top-10 'good' subjects, ignoring the 5 poorly-covered ones"
        )

    def test_title_reports_the_true_total_not_the_display_cap(self):
        from fillet.gui.coverage_panel import CoveragePanel
        panel = CoveragePanel()
        panel._taxon_name = "TestTaxon"
        panel._on_loaded(self._build_cov())
        title = panel._title_label.text()
        assert "15 reference sequences" in title
        assert "top 10 of 15 shown" in title


class TestCanonicalStackingMetricsSurfaced:
    """2026-07-14 audit finding, MEDIUM severity: coverage_panel.py never
    surfaced the project's own authoritative pre-computed coverage/stacking
    metrics (stack_concentration, coverage_gini, stacking_status,
    max_stack_depth, top_locus_fraction, best_reference_breadth) -- it only
    ever showed its own recomputed _coverage_score proxy, so a taxon could
    have a high Score badge here while relic_lca.py's own stacking filters
    had already flagged it as a likely conserved-locus false positive, with
    no indication to the user that the two disagree."""

    def _cov(self):
        return {"subjects": [], "total_reads": 0}

    def test_hidden_when_no_node_metrics_provided(self):
        from fillet.gui.coverage_panel import CoveragePanel
        panel = CoveragePanel()
        panel._taxon_name = "TestTaxon"
        panel._node_metrics = {}
        panel._on_loaded(self._cov())
        assert panel._canon_metrics_label.isHidden()

    def test_shown_with_node_metrics_values(self):
        from fillet.gui.coverage_panel import CoveragePanel
        panel = CoveragePanel()
        panel._taxon_name = "TestTaxon"
        panel._node_metrics = {
            "stack_concentration": 0.42, "coverage_gini": 0.31, "max_stack_depth": 12,
            "top_locus_fraction": 0.58, "best_reference_breadth": 0.64,
            "stacking_status": "", "flags": [],
        }
        panel._on_loaded(self._cov())
        assert not panel._canon_metrics_label.isHidden()
        text = panel._canon_metrics_label.text()
        assert "0.42" in text
        assert "0.31" in text
        assert "12" in text
        assert "0.58" in text
        assert "64%" in text

    def test_stacking_present_but_supported_flagged_as_concerning(self):
        from fillet.gui.coverage_panel import CoveragePanel
        panel = CoveragePanel()
        panel._taxon_name = "TestTaxon"
        panel._node_metrics = {
            "stack_concentration": 0.75, "coverage_gini": 0.6, "max_stack_depth": 40,
            "top_locus_fraction": 0.9, "best_reference_breadth": 0.05,
            "stacking_status": "stacking_present_but_supported", "flags": [],
        }
        panel._on_loaded(self._cov())
        text = panel._canon_metrics_label.text()
        assert "stacking present" in text.lower()
        assert "⚠" in text
        style = panel._canon_metrics_label.styleSheet()
        assert "#c8a010" in style  # amber, not the plain dim colour

    def test_load_overlay_clears_node_metrics_since_no_single_taxon_applies(self):
        from unittest.mock import MagicMock, patch
        from fillet.gui.coverage_panel import CoveragePanel
        panel = CoveragePanel()
        panel._taxon_name = "TestTaxon"
        panel._node_metrics = {
            "stack_concentration": 0.9, "stacking_status": "stacking_present_but_supported", "flags": [],
        }
        panel._on_loaded(self._cov())
        assert not panel._canon_metrics_label.isHidden()
        fake_db = MagicMock()
        fake_db.path = "x"
        # Stub out the real overlay loader -- this test only cares that
        # load_overlay() clears the single-taxon metrics strip before it
        # gets anywhere near spinning up real background threads/DB access.
        with patch("fillet.gui.coverage_panel._CovOverlayLoader") as MockLoader:
            MockLoader.return_value = MagicMock()
            panel.load_overlay([("GroupA", "#ff0000", ["9606"])], fake_db)
        assert panel._canon_metrics_label.isHidden()
        assert panel._node_metrics == {}


class TestExportPngReportsFailure:
    """QPixmap.save() returns False instead of raising, so an ignored result
    meant a failed export looked like a success."""

    def _panel(self):
        from fillet.gui.coverage_panel import CoveragePanel
        panel = CoveragePanel()
        panel._view._scene.addRect(0, 0, 100, 50)
        return panel

    def test_export_png_raises_on_an_unwritable_path(self, tmp_path):
        panel = self._panel()
        try:
            with pytest.raises(OSError):
                panel.export_png(str(tmp_path / "does_not_exist_dir" / "out.png"))
        finally:
            panel.deleteLater()

    def test_export_png_writes_a_real_path(self, tmp_path):
        panel = self._panel()
        try:
            out = tmp_path / "out.png"
            panel.export_png(str(out))
            assert out.exists()
        finally:
            panel.deleteLater()

    def test_ui_export_warns_when_the_png_cannot_be_written(self, tmp_path, monkeypatch):
        panel = self._panel()
        bad_path = str(tmp_path / "does_not_exist_dir" / "out.png")
        monkeypatch.setattr(
            "qtpy.QtWidgets.QFileDialog.getSaveFileName", lambda *a, **kw: (bad_path, ""),
        )
        warnings = []
        monkeypatch.setattr(
            "qtpy.QtWidgets.QMessageBox.warning", lambda *a, **kw: warnings.append(a),
        )
        try:
            panel._export_png()
            assert warnings, "expected a warning dialog when the PNG export fails"
        finally:
            panel.deleteLater()


class TestCoverageTabUsesTheFilesRecordedSettings:
    """The Coverage tab's spoke value follows the opened file's SpokeContext (as the spider chart does)."""

    def test_old_file_shows_the_raw_value_new_file_the_adjusted_one(self):
        from fillet import authenticity_spokes as S
        from fillet import evidence_tier as E
        from fillet.gui.coverage_panel import CoveragePanel, _spoke_coverage_value
        m = {"rank": "species", "flags": "", "stack_excess_score": 44.19, "mean_windows_per_ref": 17.39,
             "coverage_terms_available": True, "coarse_terms_available": True, "windows_ratio": 0.4144,
             "coarse_breadth_200": 0.89, "coarse_expected_200": 1.0, "coarse_max_gap_200": 0.015,
             "coarse_n_reads": 27016, "best_reference_breadth": 0.6793, "stack_concentration": 0.0249,
             "evidence_reads": 27016, "coverage_gini": 0.9452, "gini_occupied": 0.6711}
        old_ctx = S.make_context(gate_params={"authenticity_tier_scheme": "c6", "authenticity_c6_min_identity": "0.7"})
        new_ctx = S.make_context(gate_params=E.tier_params_for_record({}))
        raw = S._coverage_value(m)
        assert _spoke_coverage_value(m, old_ctx) == pytest.approx(raw)
        assert _spoke_coverage_value(m, new_ctx) == pytest.approx(S.coverage_display_value(m, new_ctx))
        assert _spoke_coverage_value(m, new_ctx) < raw
        panel = CoveragePanel()
        try:
            assert panel._spoke_ctx is None
            panel.set_spoke_context(old_ctx)
            assert panel._spoke_ctx is old_ctx
        finally:
            panel.deleteLater()
