"""Community Analysis tab is DETACHED for v1 (code retained, flag-gated)."""
import importlib

import pytest

pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def _tab_titles(panel):
    t = panel._main_tabs
    return [t.tabText(i) for i in range(t.count())]


class TestCommunityDetached:
    def test_default_flag_off(self, monkeypatch):
        monkeypatch.delenv("FILLET_ENABLE_COMMUNITY", raising=False)
        from fillet.gui import analysis_panel as ap
        assert ap.COMMUNITY_ANALYSIS_ENABLED is False
        assert ap.community_analysis_enabled() is False

    def test_flag_off_hides_tab(self, qapp, monkeypatch):
        monkeypatch.delenv("FILLET_ENABLE_COMMUNITY", raising=False)
        from fillet.gui.analysis_panel import AnalysisPanel
        p = AnalysisPanel()
        assert "Community Analysis" not in _tab_titles(p)
        assert p._community_panel is None
        assert "Exploratory" in _tab_titles(p)

    def test_env_enables_tab(self, qapp, monkeypatch):
        monkeypatch.setenv("FILLET_ENABLE_COMMUNITY", "1")
        from fillet.gui.analysis_panel import AnalysisPanel
        p = AnalysisPanel()
        assert "Community Analysis" in _tab_titles(p)
        assert p._community_panel is not None

    def test_module_flag_enables_tab(self, qapp, monkeypatch):
        monkeypatch.delenv("FILLET_ENABLE_COMMUNITY", raising=False)
        from fillet.gui import analysis_panel as ap
        monkeypatch.setattr(ap, "COMMUNITY_ANALYSIS_ENABLED", True)
        p = ap.AnalysisPanel()
        assert "Community Analysis" in _tab_titles(p)

    def test_data_forwarding_without_panel_does_not_crash(self, qapp, monkeypatch):
        monkeypatch.delenv("FILLET_ENABLE_COMMUNITY", raising=False)
        from fillet.gui.analysis_panel import AnalysisPanel
        p = AnalysisPanel()
        from qtpy.QtGui import QColor
        p.set_data([], ["S1"], {"S1": QColor("#ffffff")}, ["S1"])
        p.set_db_path("/nonexistent.db")

    def test_saved_state_fallback(self, qapp, monkeypatch):
        """A tab index saved while Community was enabled must not crash."""
        monkeypatch.delenv("FILLET_ENABLE_COMMUNITY", raising=False)
        from fillet.gui.analysis_panel import AnalysisPanel
        p = AnalysisPanel()
        n = p._main_tabs.count()
        p._main_tabs.setCurrentIndex(n + 5)   # out of range: Qt ignores it
        assert 0 <= p._main_tabs.currentIndex() < n

    def test_no_community_cli_subcommand(self):
        from fillet import cli
        src = importlib.import_module("fillet.cli")
        assert not any("community" in n.lower() for n in dir(src) if n.startswith("cmd_"))

    def test_modules_still_import(self):
        from fillet.gui import community_engine, community_panel  # noqa: F401
        assert hasattr(community_panel, "CommunityAnalysisPanel")
