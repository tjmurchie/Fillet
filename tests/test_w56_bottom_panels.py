"""W56: bottom-panel read caps ('Load entire node'), stale-load guards and the removed Fragment-length block."""
from __future__ import annotations

import time

import pytest

pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication, QSlider  # noqa: E402

from alnview_helpers import make_hit, payload_for, random_genome, write_fillet  # noqa: E402
from fillet.gui import load_limit_bar as llb  # noqa: E402
from fillet.gui.alignment_panel import AlignmentViewerPanel, _READ_CAP  # noqa: E402

G = random_genome(4000, 5)


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def _pump(cond, timeout=8.0):
    end = time.time() + timeout
    while time.time() < end:
        QApplication.processEvents()
        if cond():
            return True
        time.sleep(0.01)
    return False


@pytest.fixture()
def db(tmp_path):
    from fillet.viewer_sqlite import ViewerDB
    pl = []
    for i in range(30):
        h = make_hit(G, 1 + i * 20, 60, 1, taxid="100")
        p = payload_for(f"r{i}", [h], taxid="100", posterior=0.5 + i / 100)
        pl.append(p)
    f = write_fillet(tmp_path / "t.fillet", pl)
    d = ViewerDB(f)
    yield d
    d.close()


def test_fragment_length_block_is_gone_from_the_alignment_tab():
    p = AlignmentViewerPanel()
    for attr in ("_len_slider", "_len_title", "_short_frag_lbl", "_len_stats_lbl", "_len_hist_lbl", "_len_survival_lbl",
                 "_min_len_cutoff", "_update_length_preview", "_on_length_slider_changed"):
        assert not hasattr(p, attr), attr
    assert not p.findChildren(QSlider)
    texts = [w.text() for w in p.findChildren(type(p._count_label))]
    assert not any("Min length cutoff" in t or "Reads surviving" in t for t in texts)
    # main_window still calls this; it must remain a harmless setter
    p.set_taxon_metrics({"median_frag_len": 40, "length_cutoff_survival": "{}"})
    assert p._taxon_metrics["median_frag_len"] == 40


def test_damage_tab_keeps_its_fragment_length_plot_and_gets_load_entire_node():
    from fillet.gui.damage_panel import DamagePanel
    d = DamagePanel()
    assert d._btn_load_all.text() == "Load entire node"
    from fillet.gui.explainer_widgets import ExplainerButton
    ids = {b.explainer_id() for b in d.findChildren(ExplainerButton)}
    assert {"damage.plot", "damage.fragment_length"} <= ids


def test_limit_bar_confirms_large_nodes_and_emits(monkeypatch):
    bar = llb.LoadLimitBar((500, 5000, 50000), default=500)
    got = []
    bar.limitRequested.connect(got.append)
    bar.confirm = lambda *a: False
    bar.set_node_reads(llb.LARGE_NODE_READS + 1)
    assert bar.request(None) is False and got == [] and bar.limit() == 500
    bar.confirm = lambda *a: True
    assert bar.request(None) is True and got == [None] and bar.limit() is None
    bar.request(5000)
    assert got[-1] == 5000 and bar.limit() == 5000
    assert llb.effective_limit(None) == llb.ALL_HARD_CEILING and llb.effective_limit(500) == 500
    bar.set_busy(True)
    # W60: no inline busy animation / Cancel any more (the status-bar progress bar shows the load)
    assert bar.cancel_btn.isHidden() and bar.busy.isHidden() and not bar.all_btn.isEnabled()
    bar.set_busy(False)
    assert bar.cancel_btn.isHidden() and bar.all_btn.isEnabled()


def test_alignment_panel_default_cap_then_load_entire_node(db):
    p = AlignmentViewerPanel()
    assert p._limit_bar.limit() == _READ_CAP
    p.load_reads(["100"], "Taxon100", db, None)
    assert _pump(lambda: len(p._reads) == 30)            # fewer than the cap: all 30
    # a smaller cap loads fewer
    p._limit_bar.request(5)
    assert _pump(lambda: len(p._reads) == 5)
    assert "cap 5" in p._count_label.text()
    # entire node -> all reads again
    p._limit_bar.request(None)
    assert _pump(lambda: len(p._reads) == 30)
    assert "cap" not in p._count_label.text() or "all 30" in p._count_label.text()
    assert not p._limit_bar.busy.isVisible()


def test_alignment_panel_large_node_warning_blocks_reload(db):
    p = AlignmentViewerPanel()
    p.load_reads(["100"], "Taxon100", db, None)
    assert _pump(lambda: len(p._reads) == 30)
    asked = []
    p._limit_bar.confirm = lambda parent, n, what: asked.append(n) or False
    p._limit_bar.set_node_reads(999_999)
    assert p._limit_bar.request(None) is False
    assert asked == [999_999]
    assert len(p._reads) == 30                              # nothing reloaded, still usable


def test_alignment_panel_new_selection_resets_the_cap(db):
    p = AlignmentViewerPanel()
    p.load_reads(["100"], "T", db, None)
    assert _pump(lambda: len(p._reads) == 30)
    p._limit_bar.request(5)
    assert _pump(lambda: len(p._reads) == 5)
    p.load_reads(["100"], "T", db, None)                    # main window re-selects a taxon: default cap again
    assert p._limit_bar.limit() == _READ_CAP
    assert _pump(lambda: len(p._reads) == 30)


def test_superseded_alignment_load_cannot_overwrite_the_latest(db):
    p = AlignmentViewerPanel()
    p.load_reads(["100"], "A", db, None)
    p.load_reads(["100"], "B", db, None, limit=7)
    p.load_reads(["100"], "C", db, None, limit=11)
    assert _pump(lambda: len(p._reads) == 11)
    for _ in range(30):
        QApplication.processEvents()
        time.sleep(0.01)
    assert len(p._reads) == 11 and p._taxon_name == "C"


def test_cancel_load_leaves_panel_usable(db):
    p = AlignmentViewerPanel()
    done = []
    p.load_finished.connect(lambda: done.append(1))
    p.load_reads(["100"], "A", db, None)
    p.cancel_load()
    assert "cancelled" in p._count_label.text().lower()
    for _ in range(30):
        QApplication.processEvents()
        time.sleep(0.01)
    assert p._reads == []                                   # the cancelled load never paints
    p._limit_bar.request(500)
    assert _pump(lambda: len(p._reads) == 30)


def test_table_renders_at_most_10000_rows_in_slices():
    p = AlignmentViewerPanel()
    reads = [{"read_id": f"r{i}", "sample_id": "S", "read_len": 50, "posterior": 0.9, "damage_score": 0.0,
              "assigned_taxid": "1", "assigned_name": "x", "status": "classified", "hits": []} for i in range(12000)]
    p._read_cap = None
    p._reads = reads
    p._total_fetched = len(reads)
    p._apply_filter("")
    assert _pump(lambda: p._fill_timer is None and p._table.rowCount() == llb.TABLE_RENDER_MAX, timeout=30)
    assert p._table.item(llb.TABLE_RENDER_MAX - 1, 1) is not None
    assert "first 10,000" in p._count_label.text()
    assert p._table.isSortingEnabled()


def test_clear_cancels_and_resets(db):
    p = AlignmentViewerPanel()
    p.load_reads(["100"], "A", db, None)
    p.clear()
    for _ in range(20):
        QApplication.processEvents()
        time.sleep(0.01)
    assert p._reads == [] and p._limit_bar.limit() == _READ_CAP


def test_viewerdb_count_reads_is_descendant_aware(db):
    assert db.count_reads(["100"]) == 30
    assert db.count_reads(["999"]) == 0
