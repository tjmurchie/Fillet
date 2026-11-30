"""W28: every exportable figure defaults to a WHITE page with legible dark ink; dark stays an explicit option;
the GUI chart canvas no longer leaks its dark style into the global matplotlib rcParams."""
from __future__ import annotations

import os
import re

import pytest

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mc  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

from fillet import export_theme as et  # noqa: E402


def _png_corner_rgb(path):
    from PIL import Image
    im = Image.open(path).convert("RGB")
    return im.getpixel((2, 2))


def _tier_fig(dark_source=True):
    """A figure drawn the way the GUI renders on screen: navy page, light text, tier-coloured labels."""
    fig = Figure(figsize=(4, 3), facecolor="#0d1220")
    ax = fig.add_subplot(111, facecolor="#131a28")
    ax.bar([0, 1, 2], [3, 2, 1], color=["#50b840", "#c8a010", "#e0e040"], edgecolor="#0d1220")
    ax.set_title("Title", color="#e6edf3")
    ax.set_xlabel("x", color="#e6edf3")
    ax.tick_params(colors="#e6edf3")
    ax.text(0, 3.2, "tier label", color="#ffd54f")
    ax.text(1, 3.2, "green", color="#50b840")
    ax.plot([0, 2], [1, 1], color="#ffffff")
    ax.legend(["a"], facecolor="#1c2536", edgecolor="#2c3a4a", labelcolor="#e6edf3")
    return fig


class TestHelpers:
    def test_default_is_light(self):
        assert et.DEFAULT_EXPORT_THEME == "light"
        assert et.normalise_theme(None) == "light"
        assert et.normalise_theme("Dark") == "dark"
        assert et.normalise_theme("White (journal)") == "light"

    def test_rc_for(self):
        assert mc.to_hex(et.rc_for("light")["figure.facecolor"]) == "#ffffff"
        assert et.rc_for("dark")["figure.facecolor"] == "#0d1220"

    def test_setting_roundtrip_and_env(self, monkeypatch):
        class S(dict):
            def value(self, k, d=None):
                return self.get(k, d)

            def setValue(self, k, v):
                self[k] = v
        s = S()
        monkeypatch.delenv(et.ENV_VAR, raising=False)
        assert et.get_export_theme(s) == "light"
        et.set_export_theme("dark", s)
        assert et.get_export_theme(s) == "dark"
        monkeypatch.setenv(et.ENV_VAR, "light")
        assert et.get_export_theme(s) == "light"

    def test_cli_flag(self):
        import argparse
        p = argparse.ArgumentParser()
        et.add_cli_flag(p)
        assert p.parse_args([]).export_theme == "light"
        assert p.parse_args(["--export-theme", "dark"]).export_theme == "dark"

    def test_cli_plot_has_flag(self):
        from fillet.cli import build_parser
        p = build_parser()
        ns = p.parse_args(["plot", "-i", "x.tsv", "-o", "o.png", "--export-theme", "dark"])
        assert ns.export_theme == "dark"
        assert p.parse_args(["plot", "-i", "x.tsv", "-o", "o.png"]).export_theme == "light"


class TestRecolour:
    def test_light_makes_white_page_and_dark_ink(self):
        fig = _tier_fig()
        et.apply_export_theme(fig, "light")
        assert mc.to_hex(fig.get_facecolor()) == "#ffffff"
        ax = fig.axes[0]
        assert mc.to_hex(ax.get_facecolor()) == "#ffffff"
        assert mc.to_hex(ax.title.get_color()) == "#111111"
        lg = ax.get_legend()
        assert mc.to_hex(lg.get_frame().get_facecolor()[:3]) == "#ffffff"

    def test_tier_label_contrast_at_least_4_5(self):
        fig = _tier_fig()
        et.apply_export_theme(fig, "light")
        white = (1.0, 1.0, 1.0)
        ax = fig.axes[0]
        for t in ax.texts:
            assert et.contrast(mc.to_rgb(t.get_color()), white) >= 4.5, t.get_text()

    def test_hue_is_preserved(self):
        import colorsys
        fig = _tier_fig()
        et.apply_export_theme(fig, "light")
        green = [t for t in fig.axes[0].texts if t.get_text() == "green"][0]
        h0 = colorsys.rgb_to_hls(*mc.to_rgb("#50b840"))[0]
        h1 = colorsys.rgb_to_hls(*mc.to_rgb(green.get_color()))[0]
        assert abs(h0 - h1) < 0.03

    def test_near_white_line_darkened(self):
        fig = _tier_fig()
        et.apply_export_theme(fig, "light")
        ln = fig.axes[0].lines[0]
        assert et.contrast(mc.to_rgb(ln.get_color()), (1, 1, 1)) >= 3.0

    def test_on_cell_opt_out(self):
        fig = Figure()
        ax = fig.add_subplot(111)
        t = ax.text(0.5, 0.5, "7", color="white", gid="on_cell")
        et.apply_export_theme(fig, "light")
        assert mc.to_hex(t.get_color()) == "#ffffff"

    def test_halo_follows_page(self):
        import matplotlib.patheffects as pe
        fig = Figure(facecolor="#0d1220")
        ax = fig.add_subplot(111)
        t = ax.text(0.5, 0.5, "x", color="#e6edf3",
                    path_effects=[pe.withStroke(linewidth=3, foreground="#0d1220")])
        et.apply_export_theme(fig, "light")
        eff = t.get_path_effects()[0]
        assert mc.to_hex(eff._gc["foreground"]) == "#ffffff"

    def test_dark_option_makes_navy_page_light_ink(self):
        fig = Figure(facecolor="white")
        ax = fig.add_subplot(111)
        ax.set_title("T", color="#111111")
        ax.plot([0, 1], [0, 1])
        et.apply_export_theme(fig, "dark")
        assert mc.to_hex(fig.get_facecolor()) == "#0d1220"
        assert mc.to_hex(ax.title.get_color()) == "#e6edf3"

    def test_save_figure_png_white_and_dark(self, tmp_path):
        p = tmp_path / "a.png"
        et.save_figure(_tier_fig(), p, "light", dpi=50)
        assert _png_corner_rgb(p) == (255, 255, 255)
        q = tmp_path / "b.png"
        et.save_figure(_tier_fig(), q, "dark", dpi=50)
        assert _png_corner_rgb(q) == (13, 18, 32)

    def test_svg_keeps_text_and_white_background(self, tmp_path):
        from fillet.figure_export import apply_vector_defaults
        apply_vector_defaults()
        p = tmp_path / "a.svg"
        et.save_figure(_tier_fig(), p, "light")
        s = p.read_text()
        assert "<text" in s
        assert re.search(r'fill:\s*#ffffff', s)


class TestCellTextColour:
    def test_luminance_rule(self):
        import matplotlib.pyplot as plt
        cm = plt.get_cmap("YlGnBu")
        assert et.text_color_on_cell(cm(0.0)) == "black"    # pale cell -> black text
        assert et.text_color_on_cell(cm(1.0)) == "white"    # navy cell -> white text

    def test_heatmap_cell_text_helper(self):
        from fillet.gui.analysis_panel import _cell_text_color

        class M:
            def __init__(self):
                import matplotlib.pyplot as plt
                self.cmap = plt.get_cmap("YlGnBu")
                self.norm = mc.Normalize(0, 10)
        m = M()
        assert _cell_text_color(m, 0) == "black"
        assert _cell_text_color(m, 10) == "white"


qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def _nodes():
    out = []
    for i, (nm, tier) in enumerate([("Alpha", 1), ("Beta", 2), ("Gamma", 4)]):
        out.append({"taxid": str(10 + i), "name": nm, "rank": "species",
                    "metrics": {"authenticity_tier": tier, "hard_reads": 10 * (i + 1),
                                "by_sample": {"S1": {"hard_reads": 10 * (i + 1), "mean_damage_score": 0.1 * i},
                                              "S2": {"hard_reads": 5 + i, "mean_damage_score": 0.05}}}})
    return out


class TestAnalysisPanelExport:
    def _panel(self, chart):
        from fillet.gui.analysis_panel import AnalysisPanel
        p = AnalysisPanel()
        p._get_active = lambda: (_nodes(), ["S1", "S2"], {"S1": "#3498e0", "S2": "#e08028"})
        p._current_chart = chart
        return p

    def test_no_rcparams_leak_after_panel_init(self, qapp):
        before = matplotlib.rcParams["figure.facecolor"], matplotlib.rcParams["text.color"]
        p = self._panel("Heatmap")
        p._init_canvas()
        p.show()
        p._refresh_chart()
        assert (matplotlib.rcParams["figure.facecolor"], matplotlib.rcParams["text.color"]) == before
        p.update_chart_colours()
        assert (matplotlib.rcParams["figure.facecolor"], matplotlib.rcParams["text.color"]) == before
        p.close()

    @pytest.mark.parametrize("chart", ["Heatmap", "Bar Chart", "Tier Summary", "Sample Correlation"])
    def test_png_export_is_white_by_default(self, qapp, tmp_path, chart, monkeypatch):
        monkeypatch.delenv(et.ENV_VAR, raising=False)
        monkeypatch.setattr(et, "get_export_theme", lambda settings=None: "light")
        p = self._panel(chart)
        out = tmp_path / "c.png"
        p._save_export(str(out))
        assert _png_corner_rgb(out) == (255, 255, 255)

    def test_dark_option(self, qapp, tmp_path):
        p = self._panel("Bar Chart")
        out = tmp_path / "d.png"
        p._save_export(str(out), "dark")
        assert _png_corner_rgb(out) == (13, 18, 32)

    def test_export_figure_text_legible_on_white(self, qapp):
        p = self._panel("Heatmap")
        fig = p._render_export_figure("light")
        from matplotlib.text import Text
        for t in fig.findobj(Text):
            if not t.get_text().strip() or t.get_gid() == "on_cell":
                continue
            assert et.contrast(mc.to_rgb(t.get_color()), (1, 1, 1)) >= 3.0, (t.get_text(), t.get_color())

    def test_export_does_not_touch_screen_figure(self, qapp):
        p = self._panel("Bar Chart")
        p._init_canvas()
        screen_fig = p._fig
        face = screen_fig.get_facecolor()
        p._render_export_figure("light")
        assert p._fig is screen_fig and screen_fig.get_facecolor() == face
        assert p._pub_mode is False

    def test_svg_export_keeps_text(self, qapp, tmp_path):
        p = self._panel("Bar Chart")
        out = tmp_path / "c.svg"
        p._save_export(str(out), "light")
        s = out.read_text()
        assert "<text" in s

    def test_heatmap_tier_strip_row0_on_top_like_the_heatmap(self, qapp):
        p = self._panel("Heatmap")
        fig = p._render_export_figure("light")
        # W34: the tier strip is an inset (child) axes of the heatmap
        strip = [a for a in list(fig.axes) + [c for x in fig.axes for c in x.child_axes]
                 if a.get_xlim() == (0.0, 1.0) and a.patches][0]
        lo, hi = strip.get_ylim()
        assert lo > hi, "tier strip y axis must be inverted (row 0 on top) to align with the heatmap rows"

    def test_heatmap_in_cell_values_tagged_on_cell(self, qapp):
        p = self._panel("Heatmap")

        class _Chk:
            def isChecked(self):
                return True
        p._hm_annot = _Chk()
        fig = p._render_export_figure("light")
        from matplotlib.text import Text
        cells = [t for t in fig.findobj(Text) if t.get_gid() == "on_cell"]
        assert cells, "annotate checked should draw in-cell values"
        for t in cells:
            assert t.get_color() in ("black", "white")


class TestQtSceneExport:
    def _scene(self):
        from qtpy.QtGui import QColor, QBrush
        from qtpy.QtWidgets import QGraphicsScene
        sc = QGraphicsScene()
        sc.addRect(10, 10, 80, 40, brush=QBrush(QColor("#50b840")))
        t = sc.addText("hello")
        t.setDefaultTextColor(QColor("#e6edf3"))   # light-on-dark label as drawn on screen
        t.setPos(20, 15)
        sc.setSceneRect(0, 0, 100, 60)
        return sc, t

    def test_png_white_and_colours_restored(self, qapp, tmp_path):
        from fillet.gui import main_window as mw
        sc, t = self._scene()
        before = mw.C_BG.name()
        out = tmp_path / "s.png"
        et.export_scene_themed(lambda: sc, str(out), "light")
        assert _png_corner_rgb(out) == (255, 255, 255)
        assert mw.C_BG.name() == before            # palette restored
        assert t.defaultTextColor().name() == "#e6edf3"   # item colour restored

    def test_dark_option(self, qapp, tmp_path):
        sc, _ = self._scene()
        out = tmp_path / "s.png"
        et.export_scene_themed(lambda: sc, str(out), "dark")
        assert _png_corner_rgb(out) == (13, 18, 32)

    def test_svg_has_background_rect(self, qapp, tmp_path):
        sc, _ = self._scene()
        out = tmp_path / "s.svg"
        et.export_scene_themed(lambda: sc, str(out), "light")
        s = out.read_text()
        assert 'fill="#ffffff"' in s
        assert "<text" in s

    def test_scene_text_contrast(self, qapp):
        from qtpy.QtGui import QColor
        sc, t = self._scene()
        with et.scene_text_legible(sc, QColor("#ffffff")) as n:
            assert n == 1
            c = t.defaultTextColor()
            assert et.contrast((c.redF(), c.greenF(), c.blueF()), (1, 1, 1)) >= 4.5


class TestDamagePanelExport:
    def test_png_white_default(self, qapp, tmp_path, monkeypatch):
        monkeypatch.setattr(et, "get_export_theme", lambda settings=None: "light")
        from fillet.gui.damage_panel import DamagePanel
        p = DamagePanel()
        p.resize(500, 300)
        pm = p._plot.render_to_pixmap()
        img = pm.toImage()
        c = img.pixelColor(1, 1)
        assert (c.red(), c.green(), c.blue()) == (255, 255, 255)
        assert p._plot._light_mode is False   # on-screen mode restored

    def test_svg_has_white_bg_and_dark_option(self, qapp, tmp_path):
        from fillet.gui.damage_panel import DamagePanel
        p = DamagePanel()
        p.resize(400, 300)
        out = tmp_path / "d.svg"
        p._plot.render_to_svg(str(out), theme="light")
        assert "#ffffff" in out.read_text().lower()
        pm = p._plot.render_to_pixmap(theme="dark")
        c = pm.toImage().pixelColor(1, 1)
        from fillet.gui.main_window import C_BG   # W33: the dark option is the live page colour (Solarized Dark is the default theme)
        assert (c.red(), c.green(), c.blue()) == (C_BG.red(), C_BG.green(), C_BG.blue())


class TestCommunityExport:
    def test_slot_export_white_and_dark(self, qapp, tmp_path):
        from fillet.gui import community_panel as cp
        if not cp._MPL_OK:
            pytest.skip("matplotlib unavailable")
        panel = cp.CommunityAnalysisPanel()
        slot = panel._slots[0]
        out = tmp_path / "c.png"
        slot.save_themed(str(out), dpi=50, theme="light")
        assert _png_corner_rgb(out) == (255, 255, 255)
        out2 = tmp_path / "c2.png"
        slot.save_themed(str(out2), dpi=50, theme="dark")
        assert _png_corner_rgb(out2) == (13, 18, 32)
        assert slot._pub_mode is False


class TestBenchmarkAndDamagePlotsDefaults:
    def _tracker(self):
        import time
        from fillet.benchmarking import ResourceTracker
        t = ResourceTracker("plot-test", interval_s=0.05)
        t.start()
        t.start_step("Yukon: preprocessing (fastp)", phase_tag="Preprocess + Screen")
        time.sleep(0.06)
        t.stop()
        return t

    def test_benchmark_dashboard_white_default_and_dark_option(self, tmp_path):
        from fillet.benchmark_plots import generate_benchmark_plots
        t = self._tracker()
        r = generate_benchmark_plots(t, tmp_path / "l", prefix="x")
        assert _png_corner_rgb(r["png"]) == (255, 255, 255)
        r = generate_benchmark_plots(t, tmp_path / "d", prefix="x", export_theme="dark")
        assert _png_corner_rgb(r["png"]) == (13, 18, 32) or _png_corner_rgb(r["png"]) == (19, 26, 40)

    def test_benchmark_does_not_leak_rcparams(self, tmp_path):
        from fillet.benchmark_plots import generate_benchmark_plots
        before = matplotlib.rcParams["figure.facecolor"]
        generate_benchmark_plots(self._tracker(), tmp_path, prefix="x")
        assert matplotlib.rcParams["figure.facecolor"] == before

    def test_plot_save_figure_theme(self, tmp_path):
        from fillet.plot import save_figure
        fig = _tier_fig()
        save_figure(fig, tmp_path / "p.png", dpi=50)           # default light
        assert _png_corner_rgb(tmp_path / "p.png") == (255, 255, 255)
        save_figure(_tier_fig(), tmp_path / "q.png", dpi=50, export_theme="dark")
        assert _png_corner_rgb(tmp_path / "q.png") == (13, 18, 32)


class TestSpiderPalette:
    def test_light_palette_contrast_and_dark_default_unchanged(self, qapp):
        from fillet.gui import spider_widget as sw
        # the original dark-navy constants (W33: not read from the module, which any earlier window may have re-themed)
        orig = ["#131a28", "#e6edf3", "#7890a0", "#3d5570", "#f4f6f8"]
        try:
            sw.apply_spider_palette("#f5f7fa", "#d0d7de", "#24292f", "#6e7781")
            bg = mc.to_rgb(sw._C_BG.name())
            for c in (sw._C_TEXT, sw._C_DIM, sw._C_TITLE, sw._C_GATE):
                assert et.contrast(mc.to_rgb(c.name()), bg) >= 4.5
            sw.apply_spider_palette("#131a28", "#2c3a4a", "#e6edf3", "#7890a0")
            assert [sw._C_BG.name(), sw._C_TEXT.name(), sw._C_DIM.name(), sw._C_SPOKE.name(),
                    sw._C_LIBTICK.name()] == orig
        finally:
            sw.apply_spider_palette("#131a28", "#2c3a4a", "#e6edf3", "#7890a0")


class TestHtmlCss:
    def test_light_css_is_white(self):
        assert et.html_css("light")["bg"] == "#ffffff"
        assert et.html_css("dark")["bg"] == "#0d1220"
