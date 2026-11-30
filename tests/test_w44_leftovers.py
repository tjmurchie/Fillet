"""W44 leftovers: export_all_charts failure reporting + hard-read-weighted non-blank damage/breadth fallbacks."""
import logging
from types import SimpleNamespace

import pytest

ap = pytest.importorskip("fillet.gui.analysis_panel")


def _fake(fail_names):
    calls = []

    def _save_export(path, theme, dpi=150):
        calls.append(path)
        cur = fake._current_chart
        if cur in fail_names:
            raise RuntimeError("boom " + cur)

    fake = SimpleNamespace(_current_chart="keep", _save_export=_save_export)
    return fake, calls


def test_export_all_charts_collects_and_logs_failures(tmp_path, caplog):
    first, second = ap._CHART_NAMES[0], ap._CHART_NAMES[1]
    fake, calls = _fake({first, second})
    with caplog.at_level(logging.WARNING, logger="fillet.gui.actions"):
        failures = ap.AnalysisPanel.export_all_charts(fake, str(tmp_path))
    assert [n for n, _ in failures] == [first, second]
    assert all("RuntimeError" in e for _, e in failures)
    assert len(calls) == len(ap._CHART_NAMES)  # keeps going after a failure
    assert fake._current_chart == "keep"  # restored
    assert sum("export_all_charts" in r.getMessage() for r in caplog.records) == 2


def test_export_all_charts_no_failures_returns_empty(tmp_path):
    fake, _ = _fake(set())
    assert ap.AnalysisPanel.export_all_charts(fake, str(tmp_path)) == []


def test_node_damage_prefers_own_value():
    assert ap._node_damage({"metrics": {"mean_damage_score": 0.4, "by_sample": {"a": {"mean_damage_score": 0.9}}}}) == 0.4


def test_node_damage_fallback_weighted_and_excludes_blank():
    by_s = {
        "a": {"mean_damage_score": 0.8, "hard_reads": 90},
        "b": {"mean_damage_score": 0.0, "hard_reads": 10},
        "blank": {"mean_damage_score": 0.5, "hard_reads": 1000, "is_negative_control": True},
    }
    d = ap._node_damage({"metrics": {"by_sample": by_s}})
    assert d == pytest.approx(0.72, abs=0.02)  # NOT the unweighted mean (0.433) nor blank-influenced


def test_node_breadth_fallback_weighted_and_excludes_blank():
    by_s = {
        "a": {"best_reference_breadth": 0.5, "hard_reads": 75},
        "b": {"best_reference_breadth": 0.1, "hard_reads": 25},
        "blank": {"best_reference_breadth": 1.0, "hard_reads": 500, "is_negative_control": True},
    }
    assert ap._node_breadth({"metrics": {"by_sample": by_s}}) == pytest.approx(0.4)


def test_node_breadth_all_blank_uses_all_and_zero_reads_plain_mean():
    by_s = {"x": {"best_reference_breadth": 0.2}, "y": {"best_reference_breadth": 0.4}}
    assert ap._node_breadth({"metrics": {"by_sample": by_s}}) == pytest.approx(0.3)
    assert ap._node_breadth({"metrics": {}}) == 0.0
