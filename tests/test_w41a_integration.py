"""W41a: explainer buttons wired into the GUI, the large alignment window opened from the main window, the Min. support
filter in the list view, the index-ask path and a theme-switch smoke test. Run this file in its own process (Qt)."""
from __future__ import annotations

import os
import re
import sys
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qtpy.QtCore import Qt  # noqa: E402
from qtpy.QtWidgets import QApplication, QListWidget  # noqa: E402

GUI_DIR = Path(__file__).resolve().parents[1] / "src" / "fillet" / "gui"


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    return QApplication.instance() or QApplication([])


def _pump(secs: float = 0.2) -> None:
    t = time.time()
    while time.time() - t < secs:
        QApplication.processEvents()
        time.sleep(0.01)


def _wait(cond, timeout: float = 30.0) -> bool:
    t = time.time()
    while time.time() - t < timeout:
        QApplication.processEvents()
        if cond():
            return True
        time.sleep(0.02)
    return False


@pytest.fixture(scope="module")
def fixture_file(tmp_path_factory):
    from w41a_fixture import build_fixture
    return build_fixture(tmp_path_factory.mktemp("w41a") / "w41a.fillet", 200)


@pytest.fixture(scope="module")
def win(fixture_file):
    from fillet.gui.explainer_widgets import ExplainerHub
    from fillet.gui.main_window import FilletMainWindow
    ExplainerHub.reset_instance()
    w = FilletMainWindow()
    w.resize(1500, 950)
    w.show()
    _pump(0.3)
    w.open_db(str(fixture_file))
    assert _wait(lambda: getattr(w, "_db", None) is not None)
    _pump(0.8)
    w._set_evidence_filter(max_tier=6, min_reads=0, persist=False)
    w._on_node_selected({"taxid": "12", "name": "Ursus arctos", "rank": "species", "metrics": {"hard_reads": 9000}})
    _pump(0.5)
    yield w
    for aw in list(w.__dict__.get("_alignment_windows", [])):
        aw.close()
    ExplainerHub.reset_instance()
    w.hide()
    w.deleteLater()
    _pump(0.3)


# ── every explainer id referenced in the code exists ───────────────────────────

_ID = re.compile(r"""["']((?:details|tier|tree|toolbar|display|selection|samples|toptaxa|damage|coverage|alignment|"""
                 r"""assembly|readfate|plausibility|export|run|review)\.[a-z_]+)["']""")


def _gui_sources():
    for p in sorted(GUI_DIR.glob("*.py")):
        if "_before_" in p.name:
            continue
        yield p


def test_every_explainer_id_used_in_gui_code_is_registered():
    from fillet import explainers as ex
    used = {}
    for p in _gui_sources():
        for m in _ID.finditer(p.read_text(encoding="utf-8")):
            if m.group(1).rsplit(".", 1)[1] in {"tsv", "csv", "json", "png", "svg", "txt", "py", "md", "pdf", "html"}:
                continue                      # a file name such as "selection.tsv", not an explainer id
            used.setdefault(m.group(1), p.name)
    assert used, "no explainer ids found in gui code (regex broken?)"
    missing = {k: v for k, v in used.items() if not ex.has(k)}
    assert not missing, f"explainer ids referenced in code but not in the registry: {missing}"


def test_all_w37_integration_points_present():
    """Every id W37 asked to be wired is referenced from the GUI code at least once."""
    wanted = {"toolbar.evidence_filter", "toolbar.rank_clade", "details.table", "details.reads", "details.coverage",
              "details.damage", "details.support", "tier.evidence", "tree.color_by", "tree.badges", "tier.legend",
              "display.count_norm", "display.labels", "display.layout_shape", "selection.presets", "export.theme",
              "samples.types", "review.marks", "run.relic_lca", "run.min_bitscore", "run.top_bitscore_fraction",
              "run.min_aln_len", "run.min_pident", "run.em_iterations", "run.damage_mode", "run.min_node_posterior",
              "run.aligner_screening", "toptaxa.table", "assembly.readiness", "readfate.funnel", "readfate.fates",
              "plausibility.audit", "damage.plot", "coverage.plot", "alignment.window", "damage.fragment_length"}
    text = "\n".join(p.read_text(encoding="utf-8") for p in _gui_sources())
    absent = sorted(w for w in wanted if f'"{w}"' not in text)
    assert not absent, f"not wired anywhere: {absent}"


# ── buttons exist and open the popup ───────────────────────────────────────────

def test_main_window_has_explainer_buttons_that_open_popups(win):
    from fillet.gui.explainer_widgets import ExplainerButton, ExplainerHub
    btns = win.findChildren(ExplainerButton)
    ids = {b.explainer_id() for b in btns}
    assert {"toolbar.evidence_filter", "details.table", "details.reads", "details.coverage", "samples.types", "tree.color_by",
            "tree.badges", "tier.legend", "alignment.window", "damage.plot", "coverage.plot", "toptaxa.table",
            "assembly.readiness"} <= ids
    b = win._support_explainer_btn
    b.click()
    _pump(0.2)
    pop = ExplainerHub.instance().manual()          # W191: ? buttons open the Fillet Manual at that page
    assert pop is not None and pop.isVisible() and pop.current_id() == "toolbar.evidence_filter"
    win._detail_panel._details_explainer_btn.click()
    _pump(0.2)
    assert ExplainerHub.instance().manual().current_id() == "details.table"
    ExplainerHub.instance().manual().close()


def test_every_panel_and_dialog_has_its_explainer_button():
    """Each panel/dialog that W37 listed builds offscreen and carries its button(s); the buttons open real pages."""
    from fillet import explainers as ex
    from fillet.gui.explainer_widgets import ExplainerButton
    from fillet.gui.plausibility_audit_panel import PlausibilityAuditPanel
    from fillet.gui.read_fate_panel import ReadFatePanel
    from fillet.gui.assembly_panel import AssemblyPanel
    from fillet.gui.top_taxa_panel import TopTaxaPanel
    from fillet.gui.alignment_panel import AlignmentViewerPanel
    from fillet.gui.damage_panel import DamagePanel
    from fillet.gui.coverage_panel import CoveragePanel
    from fillet.gui.run_dialog import RunAnalysisDialog
    expect = [(PlausibilityAuditPanel, {"plausibility.audit"}), (ReadFatePanel, {"readfate.funnel"}),
              (AssemblyPanel, {"assembly.readiness"}), (TopTaxaPanel, {"toptaxa.table"}),
              (AlignmentViewerPanel, {"alignment.window"}),      # W56: fragment-length block removed from this tab
              (DamagePanel, {"damage.plot", "damage.fragment_length"}),
              (CoveragePanel, {"coverage.plot"}),
              (RunAnalysisDialog, {"run.relic_lca", "run.aligner_screening"})]
    for cls, want in expect:
        w = cls()
        try:
            ids = {b.explainer_id() for b in w.findChildren(ExplainerButton)}
            assert want <= ids, (cls.__name__, ids)
            assert all(ex.has(i) for i in ids)
            if cls is RunAnalysisDialog:        # the seven per-setting labels link to their pages
                from qtpy.QtWidgets import QLabel
                linked = {getattr(lab, "_explainer_id", None) for lab in w.findChildren(QLabel)}
                assert {"run.min_bitscore", "run.top_bitscore_fraction", "run.min_aln_len", "run.min_pident",
                        "run.em_iterations", "run.damage_mode", "run.min_node_posterior"} <= linked
        finally:
            w.deleteLater()
    _pump(0.1)


def test_f1_attached_to_toolbar_combos(win):
    assert win._support_explainer_btn.explainer_id() == "toolbar.evidence_filter"
    assert win._rank_combo.property("explainer_id") == "toolbar.rank_clade"
    assert win._clade_combo.property("explainer_id") == "toolbar.rank_clade"
    assert not hasattr(win, "_support_combo")                      # the old Min. support combo is gone


def test_help_menu_explainer_index_lists_every_page(win):
    from fillet import explainers as ex
    from fillet.gui.explainer_widgets import ExplainerHub
    assert win._act_explainer_index.text().replace("&", "") == "Explainer index…"
    win._act_explainer_index.trigger()
    _pump(0.2)
    dlg = win._explainer_index_dialog
    lst = dlg.findChild(QListWidget, "explainer_index_list")
    assert lst.count() == len(ex.all_ids())
    lst.setCurrentRow(0)
    first = lst.item(0).data(Qt.UserRole)
    lst.itemActivated.emit(lst.item(0))
    _pump(0.2)
    assert ExplainerHub.instance().manual().current_id() == first
    ExplainerHub.instance().manual().close()
    dlg.close()


def test_spoke_link_in_a_popup_opens_the_spider_popup(win):
    from fillet.gui.explainer_widgets import ExplainerHub
    ExplainerHub.instance().spokeRequested.emit("Damage")
    _pump(0.3)
    sp = win._detail_panel._spider
    assert sp._popup is not None


def test_glossary_includes_the_explainer_terms():
    from fillet import glossary
    from fillet.explainers import GLOSSARY_ADDITIONS
    for k in GLOSSARY_ADDITIONS:
        assert k in glossary.GLOSSARY
    assert glossary.find_term("reads per million") == "rpm"


# ── large alignment window from the main window ────────────────────────────────

def test_alignment_window_opens_from_main_window_and_allows_several(win):
    assert win._bottom_bar._large_aln_btn.isEnabled()
    w1 = win.open_large_alignment_window("12", "Ursus arctos")
    assert w1 is not None
    assert _wait(lambda: bool(w1.canvas.ref_len))
    assert w1.canvas.accession == "REF1.1" and w1.canvas.ref_len == 20000
    w2 = win.open_large_alignment_window()            # default: the selected taxon, a second window
    assert w2 is not None and w2 is not w1
    assert len(win._alignment_windows) == 2
    # signals reach the main window: view changes outline the stretch on the coverage panel
    win._cov_panel._view.load_coverage([{"subject_id": "REF1.1", "name": "REF1.1", "slen": 20000, "intervals": [(10, 90)]}], "t")
    w1.coverageViewChanged.emit("REF1.1", 100, 400)
    _pump(0.1)
    assert win._cov_panel._view._hl_item is not None
    w1.close()
    w2.close()
    _wait(lambda: len(win._alignment_windows) == 0, 5)


def test_context_signals_and_button_wired(win):
    from fillet.gui.alignment_window import AlignmentWindow
    assert hasattr(win._tree_widget, "open_alignment_requested")
    assert hasattr(win._top_table, "open_alignment_requested")
    assert AlignmentWindow.openInCoveragePlot is not None


def test_coverage_highlight_window_geometry_and_pending(win):
    from fillet.gui.coverage_panel import CoverageGraphicsView
    v = CoverageGraphicsView()
    subj = [{"subject_id": "ABC123.1", "name": "ABC123.1", "slen": 1000, "intervals": [(1, 50), (400, 450)]}]
    assert v.highlight_window("ABC123.1", 100, 200) is False          # nothing loaded yet: remembered, not drawn
    v.load_coverage(subj, "taxon")                                    # ... and applied by the next draw
    assert v._hl_item is not None
    r = v._hl_item.rect()
    full = v._row_geom["ABC123.1"][1]
    assert abs(r.width() - 0.101 * full) < 1.5                         # bases 100..200 inclusive = 101 of 1000
    assert v.highlight_window("ABC123", 1, 10) is True                # version suffix tolerated
    assert v.highlight_window("NOPE", 1, 10) is False
    v.clear_highlight()
    assert v._hl_item is None


# ── index-ask path ─────────────────────────────────────────────────────────────

def _fresh_copy(src: Path, tmp_path: Path) -> Path:
    import shutil
    dst = tmp_path / "copy.fillet"
    shutil.copy(src, dst)
    return dst


def test_small_file_builds_index_without_asking(fixture_file, tmp_path, monkeypatch):
    from fillet.alnview.provider import AlignmentProvider
    from fillet.gui import alignment_window as aw
    f = _fresh_copy(fixture_file, tmp_path)
    asked = []
    monkeypatch.setattr(aw.AlignmentWindow, "_ask_build_index", lambda self, n: asked.append(n) or True)
    prov = AlignmentProvider(f)
    w = aw.AlignmentWindow(prov, "12", None, taxon_name="x", own_provider=True, autostart=False)
    w.show()
    w.start()
    assert _wait(prov.index_complete, 30)
    assert asked == []
    assert w.estimate_payload_bytes() < aw.INDEX_AUTOSTART_MAX_BYTES
    w.close()


def test_large_file_uses_lazy_path_without_the_blocking_prompt(fixture_file, tmp_path, monkeypatch):
    """W56: a 'large' file no longer asks to index the whole file on open; it indexes only the selected taxon."""
    from fillet.alnview.provider import AlignmentProvider
    from fillet.gui import alignment_window as aw
    f = _fresh_copy(fixture_file, tmp_path)
    monkeypatch.setattr(aw, "INDEX_AUTOSTART_MAX_BYTES", 1)            # pretend the file is "large"
    asked = []
    monkeypatch.setattr(aw.AlignmentWindow, "_ask_build_index", lambda self, n: asked.append(n) or False)
    prov = AlignmentProvider(f)
    w = aw.AlignmentWindow(prov, "12", None, taxon_name="x", own_provider=True, autostart=False)
    w.show()
    w.start()
    assert _wait(lambda: bool(w.refs), 30)
    assert asked == []
    assert not prov.index_complete() and prov.taxon_ready("12")
    assert w._index_worker is None
    w.close()


def test_whole_file_index_button_asks_and_cancel_does_not_build(fixture_file, tmp_path, monkeypatch):
    from fillet.alnview.provider import AlignmentProvider
    from fillet.gui import alignment_window as aw
    f = _fresh_copy(fixture_file, tmp_path)
    monkeypatch.setattr(aw, "INDEX_AUTOSTART_MAX_BYTES", 1)
    asked = []
    monkeypatch.setattr(aw.AlignmentWindow, "_ask_build_index", lambda self, n: asked.append(n) or False)
    prov = AlignmentProvider(f)
    w = aw.AlignmentWindow(prov, "12", None, taxon_name="x", own_provider=True, autostart=False)
    w.show()
    w.start()
    assert _wait(lambda: bool(w.refs), 30)
    w.start_full_index()                                                # the 'Index whole file...' button
    _pump(0.5)
    assert len(asked) == 1 and asked[0] > 1
    assert not prov.index_complete()
    assert w._index_worker is None
    w.close()


def test_whole_file_index_button_builds_the_index_in_background(fixture_file, tmp_path, monkeypatch):
    from fillet.alnview.provider import AlignmentProvider
    from fillet.gui import alignment_window as aw
    f = _fresh_copy(fixture_file, tmp_path)
    monkeypatch.setattr(aw, "INDEX_AUTOSTART_MAX_BYTES", 1)
    monkeypatch.setattr(aw.AlignmentWindow, "_ask_build_index", lambda self, n: True)
    prov = AlignmentProvider(f)
    w = aw.AlignmentWindow(prov, "12", None, taxon_name="x", own_provider=True, autostart=False)
    w.show()
    w.start()
    assert _wait(lambda: bool(w.refs), 30)
    w.start_full_index()
    assert _wait(prov.index_complete, 30)
    w.close()


def test_ask_dialog_has_build_and_cancel_buttons(fixture_file, tmp_path, monkeypatch):
    """The real dialog (not monkeypatched): exec is replaced so nothing blocks; check text and the two buttons."""
    from qtpy.QtWidgets import QMessageBox
    from fillet.alnview.provider import AlignmentProvider
    from fillet.gui import alignment_window as aw
    f = _fresh_copy(fixture_file, tmp_path)
    seen = {}

    def fake_exec(self):
        seen["text"] = self.text()
        seen["buttons"] = [b.text() for b in self.buttons()]
        seen["clicked"] = [b for b in self.buttons() if b.text() == "Build index"][0]
        self.setProperty("_clicked", True)
        return 0

    monkeypatch.setattr(QMessageBox, "exec", fake_exec)
    monkeypatch.setattr(QMessageBox, "clickedButton", lambda self: seen["clicked"])
    prov = AlignmentProvider(f)
    w = aw.AlignmentWindow(prov, "12", None, taxon_name="x", own_provider=True, autostart=False)
    assert w._ask_build_index(3_500_000_000) is True
    assert "3.5 GB" in seen["text"] and seen["buttons"] == ["Build index", "Cancel"]
    w.close()


# ── Min. support: the list view uses the tree's levels ─────────────────────────

def _node(taxid, reads, dmg, post, tier=None, flags=None):
    m = {"hard_reads": reads, "mean_damage_score": dmg, "mean_posterior": post}
    if tier is not None:
        m["authenticity_tier"] = tier
    return {"taxid": str(taxid), "name": f"T{taxid}", "rank": "species", "metrics": m, "flags": flags or [], "children": []}


def test_top_taxa_table_applies_every_support_level_like_the_tree(win):
    from fillet.gui.main_window import TopTaxaTable
    from fillet.gui.tree_graphics import _LayoutNode, _node_passes_support, _SUPPORT_LEVELS
    nodes = [_node(1, 2, 0.0, 0.0), _node(2, 5, 0.0, 0.0), _node(3, 15, 0.0, 0.0),
             _node(4, 15, 0.03, 0.75, tier=4), _node(5, 25, 0.08, 0.9, tier=2), _node(6, 80, 0.2, 0.95, tier=1),
             _node(7, 30, 0.2, 0.95, tier=1, flags=["low_read_support"])]
    tree = {"taxid": "0", "name": "root", "rank": "no rank", "metrics": {"hard_reads": 1}, "children": nodes}
    t = TopTaxaTable()
    seen = {}
    for lvl in _SUPPORT_LEVELS:
        t.load(tree, ["S1"], rank_filter="all", support_filter=lvl)
        got = {t.item(r, 0).data(Qt.UserRole)["taxid"] for r in range(t.rowCount())} - {"0"}     # "0" = the root wrapper
        want = {n["taxid"] for n in nodes if _node_passes_support(_LayoutNode(n, 1), lvl)}
        assert got == want, (lvl, got, want)
        seen[lvl] = got
    assert seen["all"] > seen["minimal"] > seen["low"]                    # 3 reads and 10 reads now really filter
    assert seen["moderate"] < seen["low"]
    assert seen["confident"] <= seen["moderate"] and seen["high"] <= seen["confident"]
    assert seen["flagged"] == {"7"}


def test_evidence_filter_tooltip_says_what_is_shown(win):
    win._set_evidence_filter(max_tier=3, min_reads=7, persist=False)
    tip = win._btn_evidence.toolTip()
    assert "T1 to T3" in tip and "7 direct reads" in tip
    win._set_evidence_filter(max_tier=6, min_reads=0, persist=False)


# ── theme smoke ────────────────────────────────────────────────────────────────

def test_theme_switch_smoke_popup_labels_and_windows_follow(win, fixture_file):
    from fillet.gui import main_window as mw
    from fillet.gui.explainer_widgets import ExplainerHub, explainer_label, LearnMoreLink
    lab = explainer_label("Layout:", "display.layout_shape", win)
    link = LearnMoreLink("details.table", parent=win)
    pop = ExplainerHub.instance().show("tier.evidence", near=win._btn_evidence)
    aw = win.open_large_alignment_window("12", "Ursus arctos")
    assert _wait(lambda: bool(aw.canvas.ref_len))
    seen_html = {}
    try:
        for theme in ("Solarized Dark", "Light Classic", "Dracula", "Dark Navy"):
            win._on_theme_tb_changed(theme)
            _pump(0.3)
            seen_html[theme] = (lab.text(), link.text())
            assert pop.isVisible()
            img = aw.grab().toImage()
            assert not img.isNull()
            # the alignment window's own style sheet carries the active page colour
            assert mw.C_PANEL.name() in aw.styleSheet()
        # the "?" link colour differs between a dark and a light page (it is re-rendered on a theme switch)
        assert seen_html["Solarized Dark"] != seen_html["Light Classic"]
    finally:
        win._on_theme_tb_changed("Solarized Dark")
        aw.close()
        pop.close()
        lab.deleteLater()
        link.deleteLater()


def test_light_theme_legibility_helpers():
    from fillet.gui import main_window as mw
    from fillet.gui import theme_sync
    mw.apply_theme("Light Classic")
    try:
        # section labels written in a rule colour (#3d5570) are lifted to readable ink on a light page
        ink = theme_sync.map_colour("#3d5570", text=True)
        assert _ratio(ink, mw.C_PANEL.name()) >= 3.9
        # per-item table colours: bright green/blue on white reach >= 4.5:1
        from fillet.gui.alignment_panel import _legible_ink
        for col in (mw.C_GREEN, mw.C_BLUE, mw.C_YELLOW):
            out = _legible_ink(col)
            assert _ratio(out.name(), QApplication.palette().base().color().name()) >= 4.4
        # the tree's floating toolbar is no longer fixed dark navy
        from fillet.gui.tree_graphics import TaxonGraphicsTree
        assert "rgba(10,15,28" not in TaxonGraphicsTree._overlay_stylesheet()
    finally:
        mw.apply_theme("Dark Navy")
    from fillet.gui.tree_graphics import TaxonGraphicsTree
    assert "rgba(10,15,28" in TaxonGraphicsTree._overlay_stylesheet()      # dark themes keep the original chips


def _ratio(a: str, b: str) -> float:
    from qtpy.QtGui import QColor

    def lum(h):
        c = QColor(h)
        v = []
        for x in (c.redF(), c.greenF(), c.blueF()):
            v.append(x / 12.92 if x <= 0.03928 else ((x + 0.055) / 1.055) ** 2.4)
        return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2]
    la, lb = lum(a), lum(b)
    hi, lo = max(la, lb), min(la, lb)
    return (hi + 0.05) / (lo + 0.05)
