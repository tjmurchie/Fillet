"""1.1.1: node tooltips wrap to a bounded width (no 200+ character Evidence-tier line that spills across monitors,
routed through the monitor-aware tooltip manager), and the posterior-vs-reads plot uses an adaptive zoomed y axis."""
from __future__ import annotations

import os
import sqlite3

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtCore import QPoint, QRect, QSize  # noqa: E402
from qtpy.QtGui import QTextDocument  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui import tooltip_manager as tm  # noqa: E402
from fillet.gui.tree_graphics import TOOLTIP_WRAP_CHARS, TaxonGraphicsTree  # noqa: E402

REAL = ("/path/to/data/Intermediary/username.demo/FinalV1_FINAL_Rebuild_2026-11/retier_W98_run2/Australia/"
        "Australia.W91.fillet")
LINE_CAP = TOOLTIP_WRAP_CHARS + 6        # the cap, plus slack for a glyph / the label column rounding


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def _mk(taxid, name, rank, tier, reads, children=None, **extra):
    m = {"hard_reads": reads, "direct_hard_reads": reads, "weighted_reads": reads, "authenticity_tier": tier,
         "authenticity_badge": "x", "by_sample": {}, "mean_posterior": 0.9}
    m.update(extra.pop("metrics", {}))
    d = {"taxid": taxid, "name": name, "rank": rank, "flags": [], "metrics": m, "children": children or []}
    d.update(extra)
    return d


# the longest realistic evidence-tier text: a c6 node capped by the T1 guard with a long recorded reason, with flags
_LONG_REASON = ("single reference accession backs the species call and the reads pile on one locus of a short "
                "organelle reference with no corroborating windows")
_LONG_FLAGS = ["high_ses_warning", "single_reference_species", "stacked_locus_warning", "incongruent_with_dominant"]


def _long_tree():
    kid = _mk("10", "Long evidence taxon", "species", 2, 120, flags=list(_LONG_FLAGS),
              metrics={"tier_scheme": "c6", "tier_guard_reason": _LONG_REASON, "mean_posterior": 0.93})
    return _mk("1", "root", "no rank", 1, 200, [kid])


def _view(tree):
    v = TaxonGraphicsTree()
    v.resize(900, 600)
    v.load_tree(tree, ["S1"])
    v.show()
    QApplication.processEvents()
    return v


def _plain_lines(html: str):
    doc = QTextDocument()
    doc.setHtml(html)
    return [ln.replace("\t", " ") for ln in doc.toPlainText().replace("\u2028", "\n").replace("\u2029", "\n").split("\n")]


def _ideal_width(html: str) -> float:
    doc = QTextDocument()
    doc.setHtml(html)
    doc.setTextWidth(10000)
    return doc.idealWidth()


def _check_tip(tip: str):
    assert "white-space:nowrap" not in tip.split("</td></tr>", 1)[0] and "nowrap" not in tip[:200]
    lines = _plain_lines(tip)
    longest = max(len(x) for x in lines)
    assert longest <= LINE_CAP, (longest, [x for x in lines if len(x) > LINE_CAP][:2])
    return lines


def test_long_evidence_tier_line_is_wrapped_and_nothing_is_dropped():
    v = _view(_long_tree())
    tip = v._build_tooltip(v._node_items["10"].layout_node)
    lines = _check_tip(tip)
    flat = " ".join(" ".join(lines).split())
    # every word of the reason survives the wrapping
    for w in ("capped", "T2:", "single", "reference", "accession", "organelle", "corroborating", "windows"):
        assert w in flat, w
    assert "Evidence tier" in flat and "lines met" in flat
    assert "⚑" in flat
    # the Evidence-tier header is short: its own line holds no reason text
    head = next(x for x in lines if "Evidence tier" in x)
    assert len(head) < 60 and "capped" not in head
    # popup measure: bounded by the manager's maximum
    from fillet.gui.tooltip_manager import TipPopup
    size = TipPopup().measure(tip, tm.MAX_WIDTH, 2000)
    assert size.width() <= tm.MAX_WIDTH


def test_unwrapped_old_layout_would_have_exceeded_the_cap():
    # the pre-fix tooltip put header, reason and '(n lines met ...)' on ONE nowrap line
    old_line = f"Evidence tier 2 — capped [capped at T2: {_LONG_REASON}] (3/5 lines met, provisional scheme)"
    assert len(old_line) > LINE_CAP * 1.5


def test_hover_goes_through_the_bounded_tooltip_manager():
    import inspect
    from fillet.gui import tree_graphics
    src = inspect.getsource(tree_graphics._NodeItem.hoverEnterEvent)
    assert "show_text" in src and "QToolTip.showText" not in src


def test_show_text_helper_uses_bounded_popup_on_fake_monitors(monkeypatch):
    m = tm.install_tooltip_manager()
    mons = [QRect(0, 0, 1920, 1080), QRect(1920, 0, 1920, 1080), QRect(3840, 0, 1920, 1080)]
    monkeypatch.setattr(tm, "_monitor_rects", lambda: mons)
    v = _view(_long_tree())
    tip = v._build_tooltip(v._node_items["10"].layout_node)
    for cursor in (QPoint(1900, 500), QPoint(3830, 1070), QPoint(5750, 20), QPoint(10, 10)):
        tm.show_text(cursor, tip, v.viewport())
        r = m.last_rect
        assert r.width() <= tm.MAX_WIDTH + 2
        mon = tm.monitor_rect_for_point(cursor, mons)
        assert mon.contains(r), (cursor, r, mon)
    m.hide()


def test_placement_helper_keeps_wide_popup_inside_one_monitor():
    mons = [QRect(0, 0, 1920, 1080), QRect(1920, 0, 1920, 1080)]
    for cursor in (QPoint(1910, 1075), QPoint(1925, 3), QPoint(3830, 540)):
        r = tm.place_tooltip_on_monitors(QSize(520, 400), cursor, mons)
        assert tm.monitor_rect_for_point(cursor, mons).contains(r)


@pytest.mark.skipif(not os.path.exists(REAL), reason="real .fillet not available")
def test_real_australia_file_every_node_tooltip_is_bounded():
    con = sqlite3.connect(f"file:{REAL}?mode=ro", uri=True)
    import json
    rows = con.execute("SELECT taxid, metrics_json, flags FROM summary LIMIT 4000").fetchall()
    con.close()
    kids = []
    for tid, mj, fl in rows[:600]:
        m = json.loads(mj)
        m.setdefault("authenticity_tier", 3)
        flags = [f for f in (fl or "").split(";") if f] if isinstance(fl, str) else []
        kids.append(_mk(str(tid), f"Taxon {tid}", "species", m["authenticity_tier"], int(m.get("hard_reads") or 1),
                        flags=flags, metrics=m))
    v = _view(_mk("0", "root", "no rank", 1, 10, kids))
    worst = 0
    for it in list(v._node_items.values()):
        ln = it.layout_node
        if getattr(ln, "is_virtual_node", False):
            continue
        lines = _plain_lines(v._build_tooltip(ln))
        worst = max(worst, max(len(x) for x in lines))
    assert worst <= LINE_CAP, worst


# ---------------------------------------------------------------------------------------- posterior axis
def _pt(i, post, reads=100):
    from fillet import auth_plots as AP
    return AP.AuthPoint(taxid=str(i), name=f"T{i}", rank="species", kingdom="Metazoa", reads=reads, direct_reads=reads,
                        breadth=0.3, damage=0.1, posterior=post, c=0.7, a=0.6, tier=2,
                        spokes=tuple([float("nan")] * len(AP.SPOKE_NAMES)))


def _render(points):
    from fillet import auth_plots as AP
    fig = AP.new_figure(5.0, 3.6, AP.gui_style())
    AP.render_scatter(fig, points, "posterior_reads", AP.ViewConfig(), AP.gui_style(), show_legend=True)
    return fig, fig.axes[0]


def test_posterior_ylim_pure_function():
    from fillet import auth_plots as AP
    assert AP.posterior_ylim([0.85, 0.9, 1.0]) == (0.78, 1.03)
    assert AP.posterior_ylim([0.55, 0.95]) == (0.53, 1.03)
    assert AP.posterior_ylim([]) == (0.78, 1.03)
    assert AP.posterior_ylim([float("nan"), None]) == (0.78, 1.03)
    assert AP.posterior_ylim([0.0, 0.9])[0] == 0.0
    assert AP.posterior_ylim([0.795])[0] <= 0.795 - 0.01


def test_posterior_plot_zoomed_axis_and_note_when_all_high():
    fig, ax = _render([_pt(i, 0.85 + 0.01 * i) for i in range(15)])
    lo, hi = ax.get_ylim()
    assert abs(lo - 0.78) < 1e-9 and 1.0 < hi <= 1.05
    assert lo < 0.84 and hi > 0.96 and lo < 0.90 < hi              # zone edges and the 0.90 pass mark stay in view
    assert "y axis starts at 0.78" in ax.get_ylabel()


def test_posterior_plot_extends_floor_for_a_low_taxon():
    pts = [_pt(i, 0.9 + 0.005 * i) for i in range(10)] + [_pt(99, 0.55)]
    fig, ax = _render(pts)
    lo, hi = ax.get_ylim()
    assert 0.0 <= lo <= 0.53 + 1e-9                                 # 0.55 is inside the view, not clipped
    assert "y axis starts at 0.53" in ax.get_ylabel()


def test_posterior_plot_empty_data():
    fig, ax = _render([])
    assert ax.get_ylim() == (0.78, 1.03)


def test_other_plots_keep_their_axes():
    from fillet import auth_plots as AP
    fig = AP.new_figure(5.0, 3.6, AP.gui_style())
    AP.render_scatter(fig, [_pt(1, 0.9)], "damage_breadth", AP.ViewConfig(), AP.gui_style())
    assert fig.axes[0].get_ylim()[0] < 0.0 and "starts at" not in fig.axes[0].get_ylabel()
