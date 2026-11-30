"""Offscreen tests for the large alignment window (W36).  Run one file per process (Qt)."""
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).parent))

import pytest

pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication

from alnview_helpers import write_fillet
from alnview_window_helpers import window_payloads, write_genbank
from fillet.alnview.alignment import MM_CT, MM_GA
from fillet.alnview.annot import GenBankCacheProvider
from fillet.alnview.provider import AlignmentProvider
from fillet.gui.alignment_canvas import (MAX_LANES, AlignmentCanvas, build_loaded, nice_step)
from fillet.gui.alignment_window import (AlignmentWindow, ReadPopup, format_read_info, parse_goto)
from fillet.gui.alignment_workers import IndexWorker

REAL = Path(__file__).parent / "data" / "alnview_real_extract.fillet"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def pump(app, secs=0.3):
    t = time.time()
    while time.time() - t < secs:
        app.processEvents()


@pytest.fixture()
def win(app, tmp_path):
    g, pls = window_payloads(1500)
    f = write_fillet(tmp_path / "w.fillet", pls)
    write_genbank(tmp_path / "REF1.1.gb", "REF1.1", 20000)
    prov = AlignmentProvider(f, annotations=GenBankCacheProvider(tmp_path))
    prov.ensure_index()
    w = AlignmentWindow(prov, "100", None, taxon_name="T", autostart=False)
    w.resize(1200, 800)
    w.show()
    w.start()
    pump(app)
    yield w
    w.close()
    prov.close()


def test_constructs_and_loads_reference(win):
    assert win.canvas.accession == "REF1.1"
    assert win.ref_combo.count() == 1 and "REF1.1" in win.ref_combo.itemText(0)
    assert win.canvas.ref_len == 20000


def test_lod_switches(win, app):
    c = win.canvas
    c.set_view(0, 20000)
    assert c.mode() == "depth" and c.loaded is None
    c.set_view(5000, 5800)
    assert c.mode() == "reads" and c.loaded is not None and c.loaded.rows
    c.set_view(5000, 5100)
    assert c.mode() == "letters"
    c.render_png("/tmp/_w36_test_letters.png")
    assert Path("/tmp/_w36_test_letters.png").stat().st_size > 1000


def test_zoom_pan_and_limits(win):
    c = win.canvas
    c.set_view(1000, 3000)
    span = c.span
    c.zoom(2.0, 2000)
    assert abs(c.span - span / 2) < 1e-6 and c.lo < 2000 < c.hi
    lo = c.lo
    c.pan_bp(100)
    assert abs(c.lo - lo - 100) < 1e-6
    c.pan_bp(-1e9)
    assert c.lo == 0
    c.zoom(1e9)
    assert c.span >= 20
    c.fit()
    assert c.lo == 0 and c.hi == 20000
    c.pan_bp(1e9)
    assert c.hi <= 20000


def test_packing_matches_rows(win):
    c = win.canvas
    c.set_view(5000, 5800)
    ld = c.loaded
    for lane in range(ld.n_lanes):
        ends = ld.lane_ends[lane]
        starts = ld.lane_starts[lane]
        for k in range(1, len(starts)):
            assert starts[k] >= ends[k - 1]          # no overlap inside a lane
    n_placed = sum(len(x) for x in ld.lane_idx)
    assert n_placed + ld.hidden == len(ld.rows)
    assert ld.n_lanes <= MAX_LANES


def test_hit_test_and_popup(win, app):
    c = win.canvas
    c.set_view(5000, 5800)
    ld = c.loaded
    r = next(ld.rows[i] for i in ld.lane_idx[0] if c.lo + 5 < ld.rows[i].sstart and ld.rows[i].send < c.hi - 5)
    ry = c._layout(c.width(), c.height())["reads"][1]
    x = c.xof((r.sstart + r.send) / 2 - 1)
    got = c.read_at(x, ry + 3)
    assert got is not None and got.aln_id == r.aln_id
    dlg = win.show_read(got)
    assert isinstance(dlg, ReadPopup)
    txt = dlg.text
    for key in ("Read:", "Strand:", "Identity:", "Final taxon", "Damage:", "Reference: REF1.1"):
        assert key in txt
    assert dlg.fasta().startswith(">read")
    dlg.copy_details()
    from qtpy.QtGui import QGuiApplication
    assert "Read:" in QGuiApplication.clipboard().text()
    dlg.close()


def test_damage_events_classified(win):
    c = win.canvas
    c.set_view(0, 20000)
    rows = win.provider.reads_in_window("100", "REF1.1", 0, 20000)
    codes = {code for r in rows for _p, code in r.events}
    assert MM_CT in codes and MM_GA in codes
    ct = [r for r in rows if any(code == MM_CT for _p, code in r.events)][0]
    info = win.provider.read_detail(ct)
    assert info["damage_ct_5p_positions"]


def test_goto_and_find(win):
    assert parse_goto("15,000-15,700") == (None, 15000, 15700)
    assert parse_goto("REF1.1:100") == ("REF1.1", 100, None)
    assert parse_goto("read5") is None
    win.goto(None, 3000, 3500)
    assert int(win.canvas.lo) == 2999
    hit = win.find_read("read7")
    assert hit and hit[0] == "REF1.1"
    win.goto_edit.setText("read7")
    win._goto_clicked()
    assert win.canvas.lo <= hit[1] <= win.canvas.hi


def test_link_signal(win, app):
    got = []
    win.coverageViewChanged.connect(lambda a, s, e: got.append((a, s, e)))
    win.canvas.set_view(100, 900)
    pump(app, 0.4)
    assert got and got[-1] == ("REF1.1", 101, 900)
    opened = []
    win.openInCoveragePlot.connect(lambda a, s, e: opened.append((a, s, e)))
    win.link_btn.click()
    assert opened == [("REF1.1", 101, 900)]


def test_export_svg_png_have_text(win, tmp_path):
    win.canvas.set_view(2400, 2500)
    svg = tmp_path / "v.svg"
    png = tmp_path / "v.png"
    win.export_view(str(svg))
    win.export_view(str(png), theme="dark")
    s = svg.read_text()
    assert "<svg" in s and s.count("<text") > 20
    assert "#ffffff" in s.lower() or "rgb(255,255,255)" in s.lower() or "255,255,255" in s
    assert png.stat().st_size > 5000


def test_gene_track_and_missing_annotation(win, tmp_path, app):
    win.canvas.set_view(900, 3200)
    assert win.provider.features("REF1.1", 900, 3200)
    win.canvas.render_png(str(tmp_path / "g.png"))
    win.provider.annotations = GenBankCacheProvider(tmp_path / "nowhere")
    win.canvas.render_png(str(tmp_path / "g2.png"))      # graceful: draws the 'no annotation' note


def test_strand_unresolved_is_flagged(app, tmp_path):
    g, pls = window_payloads(300, with_strand=False)
    f = write_fillet(tmp_path / "u.fillet", pls)
    prov = AlignmentProvider(f)
    prov.ensure_index()
    c = AlignmentCanvas()
    c.resize(1000, 600)
    msgs = []
    c.statusText.connect(msgs.append)
    c.set_context(prov, "100", None, "REF1.1")
    c.set_view(5000, 5800)
    assert c.loaded.n_unresolved > 0
    assert any("No reference DB configured" in m for m in msgs)     # W61: the status says what to do, not a bare flag
    c.set_view(5000, 5100)
    c.render_png(str(tmp_path / "u.png"))
    prov.close()


def test_index_worker_cancel(app, tmp_path):
    g, pls = window_payloads(3000)
    f = write_fillet(tmp_path / "c.fillet", pls)
    prov = AlignmentProvider(f)
    w = IndexWorker(prov, chunk=100)
    res = []
    w.finishedIndex.connect(res.append)
    w.cancel()
    w.start()
    w.wait(10000)
    app.processEvents()
    assert res == [False] and not prov.index_complete()
    # resumable
    w2 = IndexWorker(prov, chunk=500)
    res2 = []
    w2.finishedIndex.connect(res2.append)
    w2.start()
    w2.wait(20000)
    app.processEvents()
    assert res2 == [True] and prov.index_complete()
    prov.close()


def test_index_progress_ui(app, tmp_path):
    g, pls = window_payloads(800)
    f = write_fillet(tmp_path / "p.fillet", pls)
    prov = AlignmentProvider(f)
    w = AlignmentWindow(prov, "100", None, taxon_name="T", autostart=False)
    w.show()
    w.start()
    pump(app, 1.5)
    assert prov.index_complete() and w.canvas.accession == "REF1.1" and not w.progress.isVisible()
    w.close()
    prov.close()


def test_real_extract(app, tmp_path):
    import shutil
    dst = tmp_path / "real.fillet"
    shutil.copy(REAL, dst)
    prov = AlignmentProvider(dst)
    prov.ensure_index()
    w = AlignmentWindow(prov, "9999", None, autostart=False)
    w.resize(1200, 800)
    w.show()
    w.start()
    pump(app)
    assert w.canvas.accession == "NC_059785.1"
    w.canvas.set_view(15000, 15800)
    assert w.canvas.loaded.rows
    w.canvas.render_png(str(tmp_path / "r.png"))
    w.close()
    prov.close()


def test_bounded_memory_cache_and_theme(win):
    c = win.canvas
    for i in range(0, 15000, 500):
        c.set_view(i, i + 100)
        c.render_png("/tmp/_w36_mem.png")
    assert len(c._aln_cache) <= 1500
    from fillet.gui.alignment_palette import current_palette
    assert current_palette("light").light and not current_palette("dark").light


def test_nice_step():
    assert nice_step(1000, 1000, 80) == 100
    assert nice_step(100, 1000, 80) == 10
    assert nice_step(1e6, 1000, 80) == 100000


def test_format_read_info_handles_sparse():
    assert "Read:" in format_read_info({"read_id": "x"})
