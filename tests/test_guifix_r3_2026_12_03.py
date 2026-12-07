"""2026-12-03 round-3 audit fixes (offscreen): coverage export vs a queued redraw (M1), clear() during a draw (L1), merged
conflicted fraction ignoring samples with no direct reads (M2), the Eco support tooltip (L3), the log-error floor count (L5)."""
from __future__ import annotations

import os
import random
import sqlite3
import sys
from pathlib import Path

import pytest

pytest.importorskip("qtpy")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qtpy.QtCore import QTimer  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

_app = QApplication.instance() or QApplication([])


def _subjects(n_refs, n_reads, seed=1, prefix="Ref"):
    rnd = random.Random(seed)
    out = []
    for r in range(n_refs):
        slen = 16500
        ivs = []
        for i in range(n_reads // n_refs):
            a = rnd.randint(0, slen - 60)
            ivs.append({"a": a, "b": a + 45, "posterior": rnd.random(), "read_id": f"r{i}"})
        out.append({"subject_id": f"NC_{r:06d}.1", "name": f"{prefix} {r}", "slen": slen, "intervals": ivs})
    return out


def _ref_name_items(scene, prefix):
    return [it for it in scene.items() if hasattr(it, "toPlainText") and it.toPlainText().startswith(prefix)]


# ── M1 ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_export_while_a_load_arrives_keeps_all_rows_and_the_live_view():
    from fillet.gui.coverage_panel import CoveragePanel
    p = CoveragePanel()
    p.resize(1500, 900)
    p.show()
    _app.processEvents()
    v = p._view
    v.load_coverage(_subjects(30, 3000, seed=2, prefix="Alpha"), "A")
    _app.processEvents()
    subs_b = _subjects(5, 100, seed=3, prefix="Beta")
    QTimer.singleShot(0, lambda: v.load_coverage(subs_b, "B"))      # arrives while the export pumps the event loop
    sc = v.build_export_scene()
    # the exported figure holds ALL 30 rows of the data it was asked to draw
    assert len(_ref_name_items(sc, "Alpha")) == 30
    # the queued load was only remembered; after it is replayed the live view shows exactly the 5 new rows
    for _ in range(20):
        _app.processEvents()
    assert v._last_subjects is subs_b
    assert len(v._row_ys) == 5
    # and nothing of the export leaked into the on-screen scenes (export offsets put items past the scene width)
    mid_w = v._scene.sceneRect().width()
    assert max(it.sceneBoundingRect().x() for it in v._scene.items()) <= mid_w
    assert not _ref_name_items(v._left_scene, "Alpha")
    assert _ref_name_items(v._left_scene, "Beta")
    p.close()


def test_export_without_interference_restores_live_geometry():
    from fillet.gui.coverage_panel import CoveragePanel
    p = CoveragePanel()
    p.resize(1400, 800)
    p.show()
    _app.processEvents()
    v = p._view
    v.load_coverage(_subjects(8, 800), "A")
    _app.processEvents()
    ys = list(v._row_ys)
    sc = v.build_export_scene()
    assert len(_ref_name_items(sc, "Ref ")) == 8
    assert v._row_ys == ys and v._rendering is False
    p.close()


# ── L1 ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_clear_during_a_draw_leaves_no_old_tracks():
    from fillet.gui.coverage_panel import CoveragePanel
    p = CoveragePanel()
    p.resize(1400, 900)
    p.show()
    _app.processEvents()
    QTimer.singleShot(0, p.clear)                                   # delivered inside the row loop's processEvents
    p._view.load_coverage(_subjects(30, 3000), "A")
    for _ in range(10):
        _app.processEvents()
    v = p._view
    assert sum(len(s.items()) for s in (v._left_scene, v._scene, v._right_scene)) == 0
    assert v._last_subjects is None and v._row_ys == []
    # the panel still works afterwards
    v.load_coverage(_subjects(3, 300), "B")
    assert len(v._row_ys) == 3
    p.close()


# ── M2 ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def _merged_payload_node(tmp_path, s1, s2):
    """Taxon 12 of the two-sample fixture with per-sample direct reads / conflicted fraction overwritten."""
    from w41a_fixture import build_fixture
    from fillet.viewer_sqlite import ViewerDB
    import json
    path = build_fixture(tmp_path / "m.fillet", 5)
    con = sqlite3.connect(str(path))
    for sid, (direct, dcf) in (("S1", s1), ("S2", s2)):
        row = con.execute("SELECT metrics_json FROM summary WHERE taxid='12' AND sample_id=?", (sid,)).fetchone()
        m = json.loads(row[0])
        m["direct_hard_reads"], m["direct_conflicted_fraction"] = direct, dcf
        con.execute("UPDATE summary SET metrics_json=? WHERE taxid='12' AND sample_id=?", (json.dumps(m), sid))
    con.commit()
    con.close()
    db = ViewerDB(path)
    try:
        payload = db.payload()
    finally:
        db.close()
    stack = [payload["tree"]] if "tree" in payload else [payload]
    while stack:
        n = stack.pop()
        if str(n.get("taxid")) == "12":
            return n
        stack.extend(n.get("children") or [])
    raise AssertionError("taxon 12 not in payload")


def test_merged_conflicted_fraction_ignores_a_sample_without_direct_reads(tmp_path):
    from fillet.gui.taxon_detail_rows import conflicted_fraction_text
    from fillet.gui.tree_graphics import _LayoutNode
    node = _merged_payload_node(tmp_path, s1=(0, 1.0), s2=(50, 0.1))        # S1: stale 1.0 with 0 direct reads
    m = node["metrics"]
    assert m["direct_conflicted_fraction"] == pytest.approx(0.1)
    assert conflicted_fraction_text(m, 50) == "10.0%"                      # the real fraction, no [~] amber marker
    assert _LayoutNode(node, 0).direct_conflicted_fraction == pytest.approx(0.1)   # tree / amber badge input


def test_merged_conflicted_fraction_still_takes_the_max_over_samples_with_direct_reads(tmp_path):
    from fillet.gui.taxon_detail_rows import conflicted_fraction_text
    node = _merged_payload_node(tmp_path, s1=(30, 0.7), s2=(50, 0.1))
    assert node["metrics"]["direct_conflicted_fraction"] == pytest.approx(0.7)
    assert conflicted_fraction_text(node["metrics"], 80).endswith("[~]")


def test_merged_conflicted_fraction_all_samples_without_direct_reads(tmp_path):
    from fillet.gui.taxon_detail_rows import conflicted_fraction_text
    node = _merged_payload_node(tmp_path, s1=(0, 1.0), s2=(0, 1.0))
    assert node["metrics"]["direct_conflicted_fraction"] == 0.0
    assert conflicted_fraction_text(node["metrics"], 0) == ""


# ── L3 ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_eco_support_tooltip_explains_checked_no_versus_not_checked():
    from fillet.gui.main_window import TaxonDetailPanel
    p = TaxonDetailPanel()
    p._settings.remove(TaxonDetailPanel.COLLAPSE_KEY)
    p.show_node({"taxid": "9", "name": "T", "rank": "species", "children": [],
                 "metrics": dict(hard_reads=10, weighted_reads=10.0, direct_hard_reads=10, eco_checked=True, eco_support=False,
                                 plausibility_category="extant_in_region")})
    tip = p._field_values["Eco support"].toolTip()
    assert "checked: no" in tip and "not checked" in tip


# ── L5 ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_floor_count_includes_exactly_0_9999():
    from fillet import auth_plots as ap

    def pt(i, post):
        return ap.AuthPoint(taxid=str(i), name=f"T{i}", rank="species", kingdom="Metazoa", reads=100, direct_reads=100,
                            breadth=0.3, damage=0.1, posterior=post, c=0.7, a=0.6, tier=2,
                            spokes=tuple([float("nan")] * len(ap.SPOKE_NAMES)))
    import math
    edge = math.nextafter(0.9999, 0.0)                                      # 0.9999 as a float computation can land here
    assert 1.0 - edge > ap.POSTERIOR_ERR_FLOOR                              # the case a strict "<" dropped
    fig = ap.new_figure(5.0, 3.6, ap.gui_style())
    ap.render_scatter(fig, [pt(1, 1.0), pt(2, edge), pt(3, 0.99)], "posterior_reads",
                      ap.ViewConfig(posterior_scale="log_error"), ap.gui_style(), show_legend=True)
    texts = " ".join(t.get_text() for t in fig.axes[0].texts)
    assert "2 taxa at posterior" in texts
