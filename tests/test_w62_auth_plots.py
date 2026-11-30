"""W62: Authentication tab touch-ups, multi-taxon view, profile plot cards and the authenticity overview PDF."""
from __future__ import annotations

import hashlib
import os
import random
import tempfile
from pathlib import Path

import pytest

os.environ.setdefault("MPLBACKEND", "Agg")
pytest.importorskip("qtpy")
np = pytest.importorskip("numpy")

from fillet import auth_plots as ap  # noqa: E402

_APP = None


def _app():
    global _APP
    from qtpy.QtWidgets import QApplication
    if _APP is None:
        _APP = QApplication.instance() or QApplication([])
    return _APP


# ── fixtures ─────────────────────────────────────────────────────────────────

def synth_points(n=120, seed=7):
    rng = random.Random(seed)
    kings = list(ap.KINGDOM_NAMES)
    weights = [3, 2, 1, 8, 1, 1, 2, 1]
    out = []
    for i in range(n):
        k = rng.choices(kings, weights)[0]
        reads = int(10 ** rng.uniform(0.5, 4.5))
        nan = float("nan")
        sp = tuple(rng.random() if rng.random() > 0.1 else nan for _ in range(7))
        out.append(ap.AuthPoint(
            taxid=str(1000 + i), name=f"{k[:3]}ella specimenus_{i}", rank=rng.choice(["species", "species", "genus"]),
            kingdom=k, reads=reads, direct_reads=reads, breadth=rng.random() * 0.9, damage=abs(rng.gauss(0.05, 0.05)),
            posterior=rng.random() * 0.5 + 0.5, c=rng.random(), a=rng.random(), tier=rng.choice([1, 2, 3, 4, 5, 6]),
            spokes=sp))
    return out


def _node(taxid="1000", name="Urocitellus parryii"):
    sm = {"hard_reads": 28944, "mean_posterior": 0.875, "best_reference_breadth": 0.75, "terminus_ct_5p": 0.171,
          "mean_damage_score": 0.109, "authenticity_tier": 1}
    return {"taxid": taxid, "name": name, "rank": "species", "metrics": dict(sm, by_sample={"S1": sm})}


@pytest.fixture
def gui_theme():
    pytest.importorskip("matplotlib")
    _app()
    from fillet.gui import main_window as mw
    yield mw.apply_theme
    mw.apply_theme("Dark Navy")


def _style_for(theme):
    from fillet.gui import main_window as mw
    mw.apply_theme(theme)
    return ap.gui_style()


THEMES = ("Solarized Dark", "Light Classic")


# ── selection modes ──────────────────────────────────────────────────────────

def test_kingdom_of_uses_nearest_ancestor():
    assert ap.kingdom_of(["1", "131567", "2759", "33154", "33208"], "9999") == "Animals"
    assert ap.kingdom_of(["1", "131567", "2"], "562") == "Bacteria"
    assert ap.kingdom_of(["1", "131567", "2759"], "5878") == "Protists"
    assert ap.kingdom_of(["1", "131567"], "2759") == "Other"          # the Eukaryota node itself
    assert ap.kingdom_of([], "") == "Other"


def test_selection_modes():
    pts = synth_points(200)
    sp = [p for p in pts if p.rank == "species"]
    cfg = ap.ViewConfig(mode="top_reads", n=10, rank="species")
    sel = ap.select_points(pts, cfg)
    assert len(sel) == 10 and all(p.rank == "species" for p in sel)
    assert [p.reads for p in sel] == sorted((p.reads for p in sel), reverse=True)
    assert sel[0].reads == max(p.reads for p in sp)
    cfg = ap.ViewConfig(mode="top_clade", n=5, clade="Bacteria", rank="all")
    sel = ap.select_points(pts, cfg)
    assert len(sel) == 5 and {p.kingdom for p in sel} == {"Bacteria"}
    cfg = ap.ViewConfig(mode="kingdom", clade="Plants", rank="all")
    sel = ap.select_points(pts, cfg)
    assert len(sel) == sum(1 for p in pts if p.kingdom == "Plants")
    cfg = ap.ViewConfig(mode="kingdom", clade="Plants", rank="all", min_reads=1000)
    assert all(p.reads >= 1000 for p in ap.select_points(pts, cfg))
    cfg = ap.ViewConfig(mode="top_reads", n=10_000, rank="genus")
    assert all(p.rank == "genus" for p in ap.select_points(pts, cfg))
    ids = [pts[3].taxid, pts[9].taxid]
    assert [p.taxid for p in ap.select_points(pts, ap.ViewConfig(mode="nodes"), ids)] == ids
    assert [p.taxid for p in ap.select_points(pts, ap.ViewConfig(mode="selected"), [pts[1].taxid])] == [pts[1].taxid]


def test_view_config_roundtrip():
    c = ap.ViewConfig(mode="kingdom", n=50, clade="Fungi", color_by="tier", density="hexbin")
    assert ap.ViewConfig.from_dict(c.to_dict()) == c
    assert ap.ViewConfig.from_dict({"n": "abc", "bogus": 1}).n == ap.ViewConfig().n


# ── no overlapping / clipped text ────────────────────────────────────────────

@pytest.mark.parametrize("theme", THEMES)
@pytest.mark.parametrize("size", [(7.0, 3.0), (5.0, 2.4), (10.0, 4.0), (3.6, 2.6)])
def test_main_pair_has_no_text_overlap_or_clipping(gui_theme, theme, size):
    style = _style_for(theme)
    pts = synth_points(60)
    one = pts[:1]
    for sel, label_k in ((pts, 8), (one, 0)):
        fig = ap.new_figure(size[0], size[1], style)
        ap.render_pair(fig, sel, sel, "damage_breadth", ap.ViewConfig(color_by="zone"), style, label_k=label_k)
        assert ap.find_overlaps(fig) == [], (theme, size, len(sel))


@pytest.mark.parametrize("theme", THEMES)
def test_every_card_has_no_text_overlap(gui_theme, theme):
    style = _style_for(theme)
    pts = synth_points(150)
    for card in ap.CARDS:
        for size in ((6.0, 4.0), (4.4, 3.0)):
            cfg = ap.ViewConfig(mode="kingdom", rank="all", color_by="tier", label_k=8, n=15)
            fig = ap.new_figure(size[0], size[1], style)
            card.render(fig, ap.filter_for_cards(pts, cfg), cfg, style)
            assert ap.find_overlaps(fig) == [], (card.key, theme, size)


def test_overlap_detector_actually_detects():
    style = ap.export_style("light")
    fig = ap.new_figure(4, 3, style)
    ax = fig.add_subplot(111)
    ax.text(0.5, 0.5, "hello world", transform=ax.transAxes)
    ax.text(0.52, 0.5, "hello world", transform=ax.transAxes)
    assert any(k == "text-text" for k, _d in ap.find_overlaps(fig))
    fig2 = ap.new_figure(4, 3, style)
    fig2.add_subplot(111).text(1.4, 0.5, "off the right edge of the figure", transform=fig2.axes[0].transAxes)
    assert any(k == "off-figure" for k, _d in ap.find_overlaps(fig2))


def test_legend_sits_outside_axes():
    style = ap.export_style("light")
    fig = ap.new_figure(6, 3.4, style)
    ap.render_pair(fig, synth_points(40), synth_points(40), "damage_breadth", ap.ViewConfig(), style)
    from matplotlib.legend import Legend
    lg = fig.findobj(Legend)[0].get_window_extent(ap.layout_renderer(fig))
    for ax in fig.axes:
        assert lg.y1 <= ax.get_window_extent().y0 + 1, "legend overlaps an axes"


def test_labels_are_limited_and_the_rest_stay_hoverable():
    style = ap.export_style("light")
    pts = synth_points(300)
    fig = ap.new_figure(6, 4, style)
    info = ap.render_scatter(fig, pts, "posterior_reads", ap.ViewConfig(label_k=6), style)
    from matplotlib.text import Annotation
    assert 0 < len([a for a in fig.findobj(Annotation) if a.get_text()]) <= 6
    assert len(info.hover[0].taxids) == info.n_plotted == len(info.hover[0].tips) > 100
    assert "C " in info.hover[0].tips[0] and "tier" in info.hover[0].tips[0]


def test_colour_modes_and_density_layers():
    style = ap.export_style("light")
    pts = synth_points(300)
    for color_by in ("zone", "tier", "kingdom"):
        for density in ("none", "hexbin", "kde"):
            fig = ap.new_figure(5, 3.6, style)
            info = ap.render_scatter(fig, pts, "damage_breadth", ap.ViewConfig(color_by=color_by, density=density,
                                                                               label_k=4, x_metric="breadth"), style)
            assert info.n_plotted == len(pts)


# ── computation parity with the spokes ───────────────────────────────────────

def test_points_use_the_shared_spoke_and_ca_helpers():
    from fillet.authenticity_spokes import ca_scores, metrics_to_values
    m = {"hard_reads": 5000, "mean_posterior": 0.93, "best_reference_breadth": 0.4, "terminus_ct_5p": 0.12,
         "authenticity_tier": 2, "rank": "species", "evidence_reads": 5000, "unique_references": 3}
    p = ap.point_from_metrics("5", "X", "species", "Animals", m, None)
    vals = metrics_to_values(dict(m), None)
    res = ca_scores(vals, dict(m), None)
    assert p.spokes == tuple(vals)
    assert (p.c == res.C) or (p.c != p.c and res.C != res.C)
    assert (p.a == res.A) or (p.a != p.a and res.A != res.A)
    assert p.tier == 2 and p.damage == 0.12 and p.reads == 5000


def test_tier_zero_is_folded_into_flagged():
    assert ap._tier_key(0) == 6 and ap._tier_key(6) == 6 and ap._tier_key(None) is None and ap._tier_key(3) == 3


# ── Qt: resizable plots, modes, signals ──────────────────────────────────────

def _panel(tmp_path, monkeypatch, strip=False):
    _app()
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    from fillet.gui.auth_panel import AuthenticationPanel
    p = AuthenticationPanel()
    # the gallery ('More plots...') renders ~12 cards: only the tests that need it open it
    p.resize(1500, 800)
    p.set_profile_points(synth_points(150))
    p.show()
    p.load_node(_node())
    if strip:
        p._open_gallery()
    _app().processEvents()
    return p


def test_resize_buttons_change_remember_and_fit(tmp_path, monkeypatch, gui_theme):
    p = _panel(tmp_path, monkeypatch)
    try:
        assert p.plot_size() == (0, 0) or p.plot_size()[0] >= 0
        p._plot_fit()
        _app().processEvents()
        h0 = p._canvas.height()
        p._plot_taller()
        _app().processEvents()
        w, h = p.plot_size()
        assert h > h0 and w == 0
        h_big = h
        p._plot_shorter()
        assert p.plot_size()[1] < h_big
        p._plot_wider()
        p._plot_narrower()
        assert p.plot_size()[0] > 0
        p._plot_taller()
        saved = p._int_setting("auth/plot_h", -1)
        assert saved == p.plot_size()[1] > 0
        for _ in range(40):
            p._plot_taller()
            p._plot_wider()
        assert p.plot_size()[1] <= 2400 and p.plot_size()[0] <= 2400       # bounded
        for _ in range(60):
            p._plot_shorter()
            p._plot_narrower()
        assert p.plot_size()[1] >= 190 and p.plot_size()[0] >= 190
        # a new panel remembers the size
        p._plot_h, p._plot_w = 333, 777
        p._qs.setValue("auth/plot_h", 333)
        p._qs.setValue("auth/plot_w", 777)
        from fillet.gui.auth_panel import AuthenticationPanel
        q = AuthenticationPanel()
        assert q.plot_size() == (777, 333)
        q.deleteLater()
        p._plot_fit()
        assert p.plot_size() == (0, 0)
    finally:
        p.close()


def test_panel_figure_never_overlaps_at_several_canvas_sizes(tmp_path, monkeypatch, gui_theme):
    p = _panel(tmp_path, monkeypatch)
    try:
        for theme in THEMES:
            gui_theme(theme)
            p.refresh_theme()
            for (w, h) in ((900, 230), (1400, 330), (700, 420), (1900, 600)):
                p._plot_w, p._plot_h = w, h
                p._apply_plot_size()
                _app().processEvents()
                p._redraw_scatter()
                assert all(ap.find_overlaps(c.figure) == [] for c in p.slots), (theme, w, h)
            for mode in ("top_reads", "kingdom"):
                p.set_view_mode(mode)
                p._plot_w, p._plot_h = 1100, 360
                p._apply_plot_size()
                _app().processEvents()
                p._redraw_scatter()
                assert all(ap.find_overlaps(c.figure) == [] for c in p.slots), (theme, mode)
            p.set_view_mode("selected")
    finally:
        p.close()


def test_single_sample_drops_the_sample_name_label(tmp_path, monkeypatch, gui_theme):
    p = _panel(tmp_path, monkeypatch)
    try:
        from matplotlib.text import Annotation
        assert not [a for a in p._fig.findobj(Annotation) if a.get_text()]
        nd = _node()
        nd["metrics"]["by_sample"]["S2"] = dict(nd["metrics"]["by_sample"]["S1"], hard_reads=12000)
        p.load_node(nd)
        names = {a.get_text() for a in p._fig.findobj(Annotation) if a.get_text()}
        assert {"S1", "S2"} <= names
    finally:
        p.close()


@pytest.mark.parametrize("mode,expect", [("top_reads", 25), ("top_clade", 10), ("kingdom", None)])
def test_multi_taxon_modes_draw_many_points(tmp_path, monkeypatch, gui_theme, mode, expect):
    p = _panel(tmp_path, monkeypatch)
    try:
        p._n_combo.setCurrentText("25" if mode == "top_reads" else "10")
        p._clade_combo.setCurrentText("Bacteria")
        p._rank_combo.setCurrentIndex(2)          # all ranks
        p.set_view_mode(mode)
        n = len(p._infos[0].hover[0].taxids)
        if expect is not None:
            assert n == expect
        else:
            assert n == sum(1 for q in p.profile_points() if q.kingdom == "Bacteria")
        assert "taxa" in p._title_lbl.text()
        # colour / density / labels apply
        p._color_combo.setCurrentIndex(1)
        p._density_combo.setCurrentIndex(1)
        p._labels.setValue(3)
        assert p.view_config().color_by == "tier" and p.view_config().density == "hexbin"
    finally:
        p.close()


def test_selected_nodes_mode_uses_the_given_nodes(tmp_path, monkeypatch, gui_theme):
    p = _panel(tmp_path, monkeypatch)
    try:
        pts = p.profile_points()
        p.set_view_mode("nodes")
        p._selected_nodes = [pts[2].taxid, pts[5].taxid, pts[8].taxid]
        p._redraw_scatter()
        assert len(p._infos[0].hover[0].taxids) == 3
    finally:
        p.close()


class _Ev:
    def __init__(self, ax, x, y, button=1):
        self.inaxes, self.x, self.y, self.button = ax, x, y, button


def test_click_on_a_point_emits_taxon_selected(tmp_path, monkeypatch, gui_theme):
    p = _panel(tmp_path, monkeypatch)
    try:
        p.set_view_mode("top_reads")
        _app().processEvents()
        got = []
        p.taxonSelected.connect(got.append)
        layer = p._infos[0].hover[0]
        px, py = layer.ax.transData.transform(layer.xy[3])
        p.slots[0]._on_press(_Ev(layer.ax, px, py))
        assert got == [layer.taxids[3]]
        p.slots[0]._on_press(_Ev(layer.ax, px + 200, py + 200))       # empty space: nothing
        p.slots[0]._on_press(_Ev(layer.ax, px, py, button=3))          # right click: nothing
        assert got == [layer.taxids[3]]
        p.set_view_mode("selected")                                # single-node view never navigates
        p.slots[0]._on_press(_Ev(layer.ax, px, py))
        assert got == [layer.taxids[3]]
    finally:
        p.close()


def test_strip_cards_render_hover_highlight_and_signal(tmp_path, monkeypatch, gui_theme):
    p = _panel(tmp_path, monkeypatch, strip=True)
    try:
        strip = p._strip
        assert len(strip.cards) == len(ap.CARDS) >= 8
        assert strip.isVisible()
        card = next(c for c in strip.cards if c.spec.key == "c_vs_a")
        card.render()
        got = []
        strip.taxonSelected.connect(got.append)
        layer = card._info.hover[0]
        px, py = layer.ax.transData.transform(layer.xy[0])
        card._on_press(_Ev(layer.ax, px, py))
        assert got == [layer.taxids[0]]
        tip = card._hit(_Ev(layer.ax, px, py))
        assert tip is not None and "tier" in tip[1]
        card.set_highlight([layer.taxids[0]])
        assert card._rings
        # per-card settings
        card._set("color_by", "kingdom")
        assert card.cfg.color_by == "kingdom"
    finally:
        p.close()


def test_card_export_is_white_and_editable(tmp_path, monkeypatch, gui_theme):
    fitz = pytest.importorskip("fitz")
    p = _panel(tmp_path, monkeypatch, strip=True)
    try:
        strip = p._strip
        card = strip.cards[0]
        out = tmp_path / "card.pdf"
        card.export_to(str(out))
        _assert_editable_pdf(out)
        svg = tmp_path / "card.svg"
        card.export_to(str(svg))
        txt = svg.read_text()
        assert "<text" in txt and "<image" not in txt
        png = tmp_path / "card.png"
        card.export_to(str(png), theme="light")
        pm = fitz.Pixmap(str(png))
        assert pm.pixel(2, 2)[:3] == (255, 255, 255)
    finally:
        p.close()


def test_theme_change_restyles_canvases(tmp_path, monkeypatch, gui_theme):
    p = _panel(tmp_path, monkeypatch)
    try:
        gui_theme("Light Classic")
        p.refresh_theme()
        light = ap.gui_style()
        assert not light.dark and p._fig.get_facecolor()[:3] != (0.0, 0.0, 0.0)
        gui_theme("Solarized Dark")
        p.refresh_theme()
        assert ap.gui_style().dark
    finally:
        p.close()


# ── PDF ──────────────────────────────────────────────────────────────────────

def _assert_editable_pdf(path):
    fitz = pytest.importorskip("fitz")
    doc = fitz.open(str(path))
    fonts, imgs, nchars = set(), set(), 0
    for pg in doc:
        for f in pg.get_fonts(full=True):
            fonts.add((str(f[3]), str(f[2]), f[2] == "Type3" or f[1] != "n/a"))
        for im in pg.get_images(full=True):
            imgs.add(im[0])
        nchars += len((pg.get_text() or "").strip())
    doc.close()
    assert not [f for f in fonts if f[1] == "Type3"], f"Type 3 fonts: {fonts}"
    assert fonts and all(f[2] for f in fonts), f"unembedded fonts: {fonts}"
    assert not imgs, f"{len(imgs)} raster image(s) in {path}"
    assert nchars > 0


def test_overview_pdf_is_editable_vector_with_real_text(tmp_path):
    fitz = pytest.importorskip("fitz")
    pts = synth_points(400)
    out = tmp_path / "x_auth_overview.pdf"
    ap.write_auth_overview_pdf(pts, str(out), title="demo", source="unit test")
    _assert_editable_pdf(out)
    doc = fitz.open(str(out))
    assert len(doc) == 5                                   # combined + 3 small-multiple pages + legend
    text = "\n".join(pg.get_text() for pg in doc)
    for needle in ("Posterior vs reads", "Damage vs coverage", "C score vs A score", "Coverage spoke", "Animals", "Bacteria",
                   "How to read the authenticity overview", "strongly supported", "flagged"):
        assert needle in text, needle
    # white page, no dark background
    pm = doc[0].get_pixmap(dpi=40)
    assert pm.pixel(1, 1)[:3] == (255, 255, 255)
    # only a subset is labelled: far fewer labels than the 400 taxa
    labelled = sum(1 for p in pts if p.name in doc[0].get_text())
    assert 0 < labelled < 60
    doc.close()


def test_overview_pdf_dark_option_still_vector(tmp_path):
    pytest.importorskip("fitz")
    out = tmp_path / "dark.pdf"
    ap.write_auth_overview_pdf(synth_points(80), str(out), theme="dark")
    _assert_editable_pdf(out)


def _make_fillet(path):
    from fillet.relic_lca import ReadAssignment, TaxonSummary
    from fillet.taxonomy import Taxonomy
    from fillet.viewer_sqlite import write_viewer_sqlite
    nodes = ("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tsuperkingdom\t|\n33208\t|\t1\t|\tkingdom\t|\n"
             "33090\t|\t1\t|\tkingdom\t|\n100\t|\t2\t|\tspecies\t|\n101\t|\t2\t|\tspecies\t|\n"
             "200\t|\t33208\t|\tspecies\t|\n300\t|\t33090\t|\tspecies\t|\n")
    names = "".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in (
        (1, "root"), (2, "Bacteria"), (33208, "Metazoa"), (33090, "Viridiplantae"), (100, "Bacillus x"),
        (101, "Proteus y"), (200, "Mus z"), (300, "Quercus w")))
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text(nodes)
        (Path(d) / "names.dmp").write_text(names)
        tax = Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))
    asg, summ = [], []
    for tid, nm, rk, reads, tier in (("100", "Bacillus x", "species", 800, 2), ("101", "Proteus y", "species", 300, 4),
                                     ("200", "Mus z", "species", 5000, 1), ("300", "Quercus w", "species", 120, 3)):
        for i in range(3):
            a = ReadAssignment(read_id=f"{tid}_{i}", sample_id="S1", assigned_taxid=tid, assigned_name=nm,
                               assigned_rank=rk, posterior=0.9, entropy=0.1, status="assigned", reason="",
                               n_hits_raw=1, n_hits_used=1, best_hit_taxid=tid, best_hit_name=nm, best_bitscore=300.0,
                               best_pident=97.0, best_qcov=0.9, best_evalue=0.0, best_subject_id="a1",
                               lca_taxid=tid, lca_name=nm)
            asg.append(a)
        summ.append(TaxonSummary(taxid=tid, name=nm, rank=rk, sample_id="S1", direct_hard_reads=reads,
                                 cumulative_hard_reads=reads, mean_posterior=0.92, best_reference_breadth=0.3,
                                 authenticity_tier=tier, evidence_reads=reads, unique_references=2))
    write_viewer_sqlite(path, tax, asg, summ)


def test_post_hoc_command_is_read_only_and_writes_editable_pdf(tmp_path):
    pytest.importorskip("fitz")
    fp = tmp_path / "lib.fillet"
    _make_fillet(fp)
    before = hashlib.sha256(fp.read_bytes()).hexdigest()
    out = ap.auth_overview_from_fillet(str(fp))
    assert out == str(tmp_path / "lib_auth_overview.pdf") and Path(out).exists()
    assert hashlib.sha256(fp.read_bytes()).hexdigest() == before, ".fillet file was modified"
    _assert_editable_pdf(out)
    pts, _ctx, _m = ap.load_fillet_points(str(fp))
    assert {p.kingdom for p in pts} == {"Animals", "Plants", "Bacteria"}
    assert len(pts) == 4


def test_cli_registers_auth_overview_and_writes_pdf(tmp_path, capsys):
    pytest.importorskip("fitz")
    from fillet import cli
    fp = tmp_path / "lib.fillet"
    _make_fillet(fp)
    out = tmp_path / "o.pdf"
    rc = cli.main(["auth-overview", str(fp), "--out", str(out)])
    assert rc in (0, None) and out.exists()
    _assert_editable_pdf(out)


def test_config_key_and_hook_are_output_only():
    import re
    from fillet import cli
    cfg_text = (Path(ap.__file__).parent / "data" / "default_config.toml").read_text()
    assert re.search(r"^auth_overview_pdf\s*=\s*true", cfg_text, re.M)
    src = Path(cli.__file__).read_text()
    i = src.index("W62: authenticity overview PDF")
    block = src[i:i + 1400]
    assert "auth_overview_pdf" in block and "except Exception" in block      # config-gated and failure-proof
    # the hook runs after the .fillet has been written (read-only consumer), never before
    assert src.index("write_viewer_sqlite(sqlite_path") < i
