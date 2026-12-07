"""W57: Coverage tab 'Load entire node' control, stale-load guards, small W55 leftovers (legibility, posterior zones)."""
from __future__ import annotations

import time
from pathlib import Path

import pytest

pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication, QHeaderView  # noqa: E402

from alnview_helpers import make_hit, payload_for, random_genome, write_fillet  # noqa: E402
from fillet.gui import load_limit_bar as llb  # noqa: E402
from fillet.gui import coverage_panel as cp  # noqa: E402

G = random_genome(4000, 5)
SRC = Path(__file__).resolve().parent.parent / "src" / "fillet"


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
        # coverage reads the read's best-subject columns from the payload
        p.update(best_subject_id="REF1.1", best_sstart=h["sstart"], best_send=h["send"], best_slen=h["slen"],
                 best_hit_name="Taxon100")
        pl.append(p)
    f = write_fillet(tmp_path / "t.fillet", pl)
    d = ViewerDB(f)
    yield d
    d.close()


def _n_reads(p) -> int:
    """reads used by the last render, from the title ('<name> · N reads · ...')."""
    t = p._title_label.text()
    if "·" not in t or "reads" not in t:
        return -1
    for part in t.split("·"):
        part = part.strip()
        if part.endswith(" reads") and part.split()[0].replace(",", "").isdigit():
            return int(part.split()[0].replace(",", ""))
    return -1


def _loaded(p, n) -> bool:
    return _n_reads(p) == n and not p._limit_bar.busy.isVisible()


# -- control ----------------------------------------------------------------------------------------------------
def test_header_has_cap_bar_with_2000_default_and_entire_node():
    p = cp.CoveragePanel()
    bar = p._limit_bar
    assert isinstance(bar, llb.LoadLimitBar)
    assert bar.caps == (2000, 20000, 50000) and bar.limit() == 2000 == cp._COV_READ_LIMIT
    assert bar.all_btn.text().startswith("Load entire node")
    assert [bar.combo.itemData(i) for i in range(bar.combo.count())] == [2000, 20000, 50000, None]
    assert bar.count_provider is not None


def test_worker_uses_its_limit_not_a_module_constant():
    src = (SRC / "gui" / "coverage_panel.py").read_text(encoding="utf-8")
    run = src[src.index("class _CovWorker"):src.index("class _CovRun")]
    assert "limit=_COV_READ_LIMIT" not in run and run.count("limit=self._limit") == 2
    w = cp._CovWorker("x", ["1"], None, 123)
    assert w._limit == 123
    assert cp._CovWorker("x", ["1"], None)._limit == cp._COV_READ_LIMIT


def test_cap_then_entire_node_then_reselect_resets(db):
    p = cp.CoveragePanel()
    p.load_coverage(["100"], "Taxon100", db, None)
    assert _pump(lambda: _loaded(p, 30))                    # fewer reads than the default cap: all 30
    assert "first" not in p._title_label.text()
    p._limit_bar.request(5)
    assert _pump(lambda: _loaded(p, 5))
    assert "first 5 reads" in p._title_label.text()         # capped: the title says so
    assert p._view.read_cap_text == "5"
    p._limit_bar.request(None)
    assert _pump(lambda: _loaded(p, 30))
    assert p._view.read_cap_text.startswith("all")
    p._limit_bar.request(5)
    assert _pump(lambda: _loaded(p, 5))
    p.load_coverage(["100"], "Taxon100", db, None)          # main window re-selects a taxon: default cap again
    assert p._limit_bar.limit() == 2000 and p._read_cap == 2000
    assert _pump(lambda: _loaded(p, 30))
    assert p._last_load is not None and p._last_load[1] == "Taxon100"


def test_large_node_warning_blocks_reload(db):
    p = cp.CoveragePanel()
    p.load_coverage(["100"], "T", db, None)
    assert _pump(lambda: _loaded(p, 30))
    asked = []
    p._limit_bar.confirm = lambda parent, n, what: asked.append(n) or False
    p._limit_bar.set_node_reads(999_999)
    assert p._limit_bar.request(None) is False
    assert asked == [999_999] and _n_reads(p) == 30


def test_entire_node_is_bounded_by_the_memory_ceiling():
    assert llb.effective_limit(None) == llb.ALL_HARD_CEILING == 200_000


# -- generation guards ------------------------------------------------------------------------------------------
def test_superseded_load_cannot_overwrite_the_latest(db):
    p = cp.CoveragePanel()
    p.load_coverage(["100"], "A", db, None)
    p.load_coverage(["100"], "B", db, None, limit=7)
    p.load_coverage(["100"], "C", db, None, limit=11)
    assert _pump(lambda: _loaded(p, 11))
    for _ in range(30):
        QApplication.processEvents()
        time.sleep(0.01)
    assert _n_reads(p) == 11 and p._taxon_name == "C" and p._title_label.text().startswith("C")


def test_late_callbacks_of_a_stale_generation_are_ignored(db):
    p = cp.CoveragePanel()
    p.load_coverage(["100"], "A", db, None)
    assert _pump(lambda: _loaded(p, 30))
    before = p._title_label.text()
    token = p._slot.token
    p._slot.cancel_all()                                    # everything in flight is now stale
    assert not p._slot.is_current(token)
    # a late finished/error/reads_ready from the old generation must do nothing; the guard lambdas compare tokens
    src = (SRC / "gui" / "coverage_panel.py").read_text(encoding="utf-8")
    for sig in ("worker.finished.connect(lambda cov", "worker.error.connect(lambda msg", "worker.reads_ready.connect(lambda n",
                "worker.progress.connect(lambda a, b"):
        assert sig in src, sig
    assert src.count("self._slot.is_current(_g)") >= 4
    assert p._title_label.text() == before


def test_clear_thread_ignores_a_superseded_thread(db):
    p = cp.CoveragePanel()
    p.load_coverage(["100"], "A", db, None)
    cur_thread, cur_worker = p._thread, p._worker
    p._clear_thread(object())                               # an OLD thread's late `finished`
    assert p._thread is cur_thread and p._worker is cur_worker
    assert _pump(lambda: _loaded(p, 30))


def test_cancel_load_leaves_panel_usable(db):
    p = cp.CoveragePanel()
    done = []
    p.load_finished.connect(lambda: done.append(1))
    p.load_coverage(["100"], "A", db, None, limit=20)
    p.cancel_load()
    assert "cancelled" in p._title_label.text().lower()
    assert not p._limit_bar.busy.isVisible() and not p._limit_bar.cancel_btn.isVisible()
    for _ in range(30):
        QApplication.processEvents()
        time.sleep(0.01)
    assert "cancelled" in p._title_label.text().lower()     # the cancelled load never repaints
    p._limit_bar.request(None)                              # picking a cap loads again
    assert _pump(lambda: _loaded(p, 30))


def test_clear_resets_state(db):
    p = cp.CoveragePanel()
    p.load_coverage(["100"], "A", db, None)
    p._limit_bar.request(5)
    p.clear()
    assert p._last_load is None and p._limit_bar.limit() == 2000 and p._read_cap == 2000
    for _ in range(30):
        QApplication.processEvents()
        time.sleep(0.01)
    assert p._title_label.text() == "Coverage tracks"


def test_w55_gutter_layout_is_untouched():
    src = (SRC / "gui" / "coverage_panel.py").read_text(encoding="utf-8")
    assert "_LABEL_W" in src and "_TEXT_W" in src
    p = cp.CoveragePanel()
    p.resize(1200, 400)
    p.show()
    sub = [{"subject_id": "R1", "name": "R1", "slen": 4000, "intervals": [{"a": 10, "b": 90, "posterior": 0.9, "read_id": "x"}]}]
    p._view.load_coverage(sub, "T")
    QApplication.processEvents()
    assert p._view._scene.items()


# -- explainer --------------------------------------------------------------------------------------------------
def test_coverage_explainer_mentions_default_and_entire_node():
    from fillet.explainers import get
    t = get("coverage.plot").all_text()
    assert "2,000" in t and "Load entire node" in t and "200,000" in t
    assert "at most 2000" not in t


# -- small W55 leftovers ----------------------------------------------------------------------------------------
def test_alignment_read_colouring_uses_the_posterior_zones():
    from fillet import posterior_zones as pz
    from fillet.gui import alignment_panel as ap
    src = (SRC / "gui" / "alignment_panel.py").read_text(encoding="utf-8")
    body = src[src.index("def _read_color"):]
    assert "HIGH_MIN" in body and "LOW_MIN" in body and "posterior >= 0.9" not in body and "posterior >= 0.5" not in body
    assert ap._read_color(pz.READ_HIGH_MIN, 0.5, "assigned") == ap.C_GREEN
    assert ap._read_color(pz.READ_HIGH_MIN, 0.0, "assigned") == ap.C_BLUE
    assert ap._read_color(pz.READ_LOW_MIN, 0.0, "assigned") == ap.C_YELLOW
    assert ap._read_color(pz.READ_LOW_MIN - 0.01, 0.0, "assigned") == ap.C_DIM


def test_alignment_tab_length_labels_gone():
    from fillet.gui.alignment_panel import AlignmentViewerPanel
    from qtpy.QtWidgets import QLabel
    p = AlignmentViewerPanel()
    assert not any("Lengths (n=" in w.text() or "Reads surviving" in w.text() for w in p.findChildren(QLabel))


def test_parameters_table_columns_are_resizable_with_sane_defaults():
    from fillet.gui.main_window import PipelineParamsPanel as P
    p = P()
    hh = p._table.horizontalHeader()
    assert hh.sectionResizeMode(0) == QHeaderView.Interactive and hh.sectionResizeMode(1) == QHeaderView.Interactive
    assert p._table.columnWidth(0) < 230


def test_samples_and_metadata_headers_fit_their_text():
    from fillet.gui import main_window as mw
    t = mw._SampleTreeWidget()
    fm = t.header().fontMetrics()
    for col, text in ((mw._COL_TYPE, "Type"), (mw._COL_STRAT, "Stratum/Unit"), (mw._COL_AGE, "Age (cal BP)")):
        assert t.columnWidth(col) >= fm.horizontalAdvance(text), text
        assert t.headerItem().toolTip(col)
    m = mw.MetadataPanel()
    mh = m._table.horizontalHeader()
    assert mh.sectionResizeMode(1) == QHeaderView.Interactive
    for i, (_k, label, _tip) in enumerate(mw._META_FIELDS, start=1):
        assert m._table.columnWidth(i) >= mh.fontMetrics().horizontalAdvance(label)
    # the Save button is not narrower than its text
    from qtpy.QtWidgets import QPushButton
    b = [x for x in m.findChildren(QPushButton) if x.text() == "Save all"][0]
    assert b.minimumWidth() >= b.fontMetrics().horizontalAdvance("Save all")


def test_inspector_size_arrows_are_big_enough_to_hit():
    from fillet.gui.main_window import _BottomInspectorBar
    bar = _BottomInspectorBar()
    from qtpy.QtWidgets import QPushButton
    arrows = [b for b in bar.findChildren(QPushButton) if b.text() in ("▲", "▼")]
    # W60: ONE unified collapse/expand arrow
    assert len(arrows) == 1 and all(b.width() >= 26 or b.minimumWidth() >= 26 for b in arrows)
