"""W34: reproducible-code export -- never raises on rebuilt/deleted option widgets; every chart's R script runs and
reproduces the on-screen style (colours, ordering, options, white default page + dark option)."""
from __future__ import annotations

import csv
import io
import os
import shutil
import subprocess
import sys

import pytest

sys.path.insert(0, os.path.dirname(__file__))
import heatmap_layout_helpers as H  # noqa: E402
from fillet.gui.analysis_panel import (  # noqa: E402
    _CHART_NAMES, _TIER_COLORS, _build_export_rows, _build_r_script,
)

HAS_R = shutil.which("Rscript") is not None
SAMPLES = ["S1", "S2", "S3"]
SCOL = {"S1": "#3498e0", "S2": "#e08028", "S3": "#50b840"}


@pytest.fixture(scope="module")
def qapp():
    qtwidgets = pytest.importorskip("qtpy.QtWidgets")
    app = qtwidgets.QApplication.instance() or qtwidgets.QApplication([])
    yield app


def _panel(chart="Heatmap"):
    p = H.analysis_panel(chart)
    return p


def _flush_deletes():
    from qtpy.QtCore import QCoreApplication, QEvent
    QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
    QCoreApplication.processEvents()


def _is_deleted(w):
    try:
        w.objectName()
        return False
    except RuntimeError:
        return True


# ── the Tyler traceback: stale QComboBox after the controls were rebuilt ─────────────────────────────

class TestGatherNeverRaises:
    def test_after_switching_charts_options_are_readable(self, qapp):
        p = _panel()
        p._current_chart = "PCoA"
        p._opts_builders["PCoA"](p)           # creates self._pcoa_dist
        stale = p._pcoa_dist
        p._opts_builders["Heatmap"](p)         # rebuilds the controls; old widgets are deleteLater'd
        _flush_deletes()
        assert _is_deleted(stale), "precondition: the old combo really is a deleted C++ object"
        opts = p._gather_chart_options()       # used to raise RuntimeError (wrapped C/C++ object ... deleted)
        assert opts["dist_method"] == "bray" and opts["tier_strip"] is True

    def test_stale_python_reference_survives_guard(self, qapp):
        """Even when an attribute still points at a deleted widget (no _clear_opts nulling), nothing raises."""
        p = _panel()
        p._opts_builders["PCoA"](p)
        stale = p._pcoa_dist
        p._opts_builders["Heatmap"](p)
        _flush_deletes()
        p._pcoa_dist = stale                   # simulate the old stale attribute
        assert _is_deleted(p._pcoa_dist)
        opts = p._gather_chart_options()
        assert opts["dist_method"] == "bray"

    def test_clear_opts_drops_attributes(self, qapp):
        p = _panel()
        p._opts_builders["PCoA"](p)
        assert p._pcoa_dist is not None
        p._opts_builders["Heatmap"](p)
        assert p._pcoa_dist is None

    @pytest.mark.parametrize("chart", _CHART_NAMES)
    def test_every_chart_roundtrip_through_all_builders(self, qapp, chart):
        p = _panel(chart)
        for other in _CHART_NAMES:             # rebuild every chart's controls, then export
            b = p._opts_builders.get(other)
            if b:
                b(p)
        p._current_chart = chart
        b = p._opts_builders.get(chart)
        if b:
            b(p)
        _flush_deletes()
        nodes, samples, colors = p._get_active()
        files = p._build_reproducible_bundle(chart, nodes, samples, colors)
        assert set(files) == {"data.csv", "plot.R", "README.txt"}

    def test_export_reproducible_end_to_end(self, qapp, tmp_path, monkeypatch):
        import zipfile
        from fillet.gui import analysis_panel as ap
        p = _panel("PCoA")
        p._opts_builders["PCoA"](p)
        p._opts_builders["Heatmap"](p)
        p._current_chart = "Heatmap"
        _flush_deletes()
        out = tmp_path / "c.zip"
        monkeypatch.setattr(ap.QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (str(out), "")))
        monkeypatch.setattr("qtpy.QtWidgets.QMessageBox.information", staticmethod(lambda *a, **k: None))
        p._export_reproducible()
        with zipfile.ZipFile(out) as zf:
            assert set(zf.namelist()) == {"data.csv", "plot.R", "README.txt"}
            readme = zf.read("README.txt").decode()
        assert "FINAL gated" in readme and "Source file" in readme


# ── content parity ────────────────────────────────────────────────────────────────────────────────

class TestBundleContent:
    def test_csv_matches_viewer_matrix_and_has_taxon_color(self, qapp):
        p = _panel()
        nodes, samples, colors = p._get_active()
        files = p._build_reproducible_bundle("Heatmap", nodes, samples, colors)
        rows = list(csv.DictReader(io.StringIO(files["data.csv"].decode())))
        from fillet.gui.analysis_panel import _build_matrix, _drop_virtual_nodes
        names, mat = _build_matrix(_drop_virtual_nodes(nodes), samples)
        assert [r["taxon"] for r in rows] == list(names)           # same order as on screen
        for r, m in zip(rows, mat):
            assert [float(r[f"reads_{s}"]) for s in samples] == [float(x) for x in m]
        assert all(r["taxon_color"].startswith("#") for r in rows)

    def test_script_is_white_by_default_and_dark_on_request(self, qapp):
        p = _panel()
        nodes, samples, colors = p._get_active()
        light = p._build_reproducible_bundle("Bar Chart", nodes, samples, colors, dark=False)["plot.R"].decode()
        dark = p._build_reproducible_bundle("Bar Chart", nodes, samples, colors, dark=True)["plot.R"].decode()
        assert "dark <- FALSE" in light and "dark <- TRUE" in dark
        assert 'bg = page' in light and 'page <- "#ffffff"' in light

    def test_onscreen_options_are_carried(self, qapp):
        p = _panel("Heatmap")
        p._opts_builders["Heatmap"](p)
        p._hm_scale.setCurrentText("Log")
        p._hm_norm.setChecked(True)
        p._hm_tier.setChecked(False)
        nodes, samples, colors = p._get_active()
        s = p._build_reproducible_bundle("Heatmap", nodes, samples, colors)["plot.R"].decode()
        assert "use_log <- TRUE" in s and "normalize <- TRUE" in s and "tier_strip <- FALSE" in s

    def test_stacked_bar_cap_and_proportional(self, qapp):
        p = _panel("Stacked Bar")
        p._opts_builders["Stacked Bar"](p)
        p._sb_max.setValue(4)
        p._sb_norm.setChecked(True)
        nodes, samples, colors = p._get_active()
        s = p._build_reproducible_bundle("Stacked Bar", nodes, samples, colors)["plot.R"].decode()
        assert "max_taxa <- 4" in s and "proportional <- TRUE" in s

    def test_tier_colours_and_labels_match_the_viewer(self):
        s = _build_r_script("Tier Summary", {}, SAMPLES, dict(_TIER_COLORS))
        for k, v in _TIER_COLORS.items():
            assert f"`{k}`=\"{v}\"" in s
        assert "T6 flagged" in s


# ── every chart actually runs in R (white + dark) ─────────────────────────────────────────────────

@pytest.mark.skipif(not HAS_R, reason="Rscript not available")
@pytest.mark.parametrize("dark", [False, True])
@pytest.mark.parametrize("chart", _CHART_NAMES)
def test_script_runs_and_writes_png(qapp, tmp_path, chart, dark):
    p = _panel(chart)
    b = p._opts_builders.get(chart)
    if b:
        b(p)
    nodes, samples, colors = p._get_active()
    files = p._build_reproducible_bundle(chart, nodes, samples, colors, dark=dark)
    for name, blob in files.items():
        (tmp_path / name).write_bytes(blob)
    r = subprocess.run(["Rscript", "plot.R"], cwd=str(tmp_path), capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, f"{chart} dark={dark}:\nSTDOUT {r.stdout}\nSTDERR {r.stderr}"
    assert "Error" not in r.stderr, r.stderr
    assert (tmp_path / "plot.png").exists()
