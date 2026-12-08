"""W68: the large alignment window stays responsive on a big reference (3.4 Mb, 50,000 reads of 51 bp).

Run as its own process (Qt).  These tests use the asynchronous canvas (the older tests run the same jobs inline via
FILLET_ALN_SYNC_LOAD=1 from conftest; here it is switched off)."""
import math
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).parent))

import pytest

pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication

from w68_fixture import big_genome, write_large_fillet
from fillet.alnview.provider import AlignmentProvider
from fillet.alnview.refseq import RefSeqProvider
from fillet.gui import alignment_canvas as ac
from fillet.gui.alignment_canvas import AlignmentCanvas, LOAD_CAP, MAX_BOXES, sampled_message
from fillet.gui.alignment_window import AlignmentWindow

GENOME_LEN = 3_420_275
HOT = 1_200_000 + 1500                                   # centre of the pile-up locus of the fixture
OPEN_BUDGET_S = 20.0                                     # generous: the host that runs these is often loaded
HANDLER_BUDGET_S = 0.100                                 # a zoom/pan/set_view call must return in under 100 ms
PAINT_BUDGET_S = 1.5


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture(scope="module")
def big(tmp_path_factory):
    d = tmp_path_factory.mktemp("w68")
    f, genome = write_large_fillet(d / "big.fillet", 50_000, GENOME_LEN)
    prov = AlignmentProvider(f, auto_db=False)
    prov.ensure_index()
    prov.close()
    return f, genome


@pytest.fixture(autouse=True)
def _async(monkeypatch):
    monkeypatch.setenv("FILLET_ALN_SYNC_LOAD", "0")


def pump(app, until=None, timeout=20.0, min_secs=0.0):
    t0 = time.perf_counter()
    while True:
        app.processEvents()
        el = time.perf_counter() - t0
        if el >= min_secs and (until is None or until()):
            return True
        if el > timeout:
            return False
        time.sleep(0.002)


def settled(c):
    return not c.is_busy and (c.mode() == "depth" or c._covers(c.loaded)) and c._cov is not None


@pytest.fixture()
def win(app, big):
    f, _g = big
    prov = AlignmentProvider(f, auto_db=False)
    w = AlignmentWindow(prov, "100", None, taxon_name="Big", autostart=False)
    w.resize(1300, 860)
    w.show()
    yield w, prov
    w.close()
    prov.close()


def open_window(app, w) -> float:
    t0 = time.perf_counter()
    w.start()
    assert time.perf_counter() - t0 < HANDLER_BUDGET_S * 3, "start() must not block (the probe runs in a worker)"
    assert pump(app, lambda: w.canvas.accession is not None and settled(w.canvas), OPEN_BUDGET_S)
    return time.perf_counter() - t0


def test_open_to_first_paint_within_budget(app, win):
    w, _prov = win
    el = open_window(app, w)
    assert el < OPEN_BUDGET_S
    c = w.canvas
    assert c.accession == "BIG1.1" and c.ref_len == GENOME_LEN
    t = time.perf_counter()
    c.render_png("/tmp/_w68_first.png")
    assert time.perf_counter() - t < PAINT_BUDGET_S


def test_each_zoom_step_returns_fast_and_settles(app, win):
    w, _prov = win
    open_window(app, w)
    c = w.canvas
    for span in (3_420_275, 1_000_000, 300_000, 100_000, 30_000, 10_000, 5_000, 2_000, 1_000, 500, 250, 120, 100):
        t = time.perf_counter()
        c.set_view(HOT - span / 2, HOT + span / 2)
        assert time.perf_counter() - t < HANDLER_BUDGET_S, f"set_view({span}) blocked the GUI thread"
        t = time.perf_counter()
        c.render_png("/tmp/_w68_z.png")                  # a paint with the previous frame's data must be cheap too
        assert time.perf_counter() - t < PAINT_BUDGET_S, f"paint at span {span}"
        assert pump(app, lambda: settled(c), 30.0, min_secs=0.1), f"did not settle at span {span}"
    assert c.mode() == "letters" and c.loaded is not None and c._covers(c.loaded)
    # keyboard / wheel-equivalent helpers are cheap as well
    for fn in (lambda: c.zoom(1.5), lambda: c.zoom(1 / 1.5), lambda: c.pan_bp(40), lambda: c.fit()):
        t = time.perf_counter()
        fn()
        assert time.perf_counter() - t < HANDLER_BUDGET_S


def test_per_paint_box_cap_and_sampled_message(app, win, monkeypatch):
    w, _prov = win
    open_window(app, w)
    c = w.canvas
    monkeypatch.setattr(ac, "BLOCKS_BELOW_PX_PER_BP", 0.0)       # this test is about the per-read box cap, not block mode
    c.set_view(HOT - 2500, HOT + 2500)
    assert pump(app, lambda: settled(c), 30.0)
    c.render_png("/tmp/_w68_dense.png", size=(1200, 1400))      # taller default rows show fewer lanes per screen
    st = c.draw_stats
    assert st["visible"] > MAX_BOXES, "the fixture's pile-up must put more than the cap in view"
    assert st["drawn"] <= MAX_BOXES and st["sampled"] and st["drawn"] < st["estimated"]
    assert sampled_message(st["drawn"], st["estimated"]).startswith(f"showing {st['drawn']:,} of ")
    assert sampled_message(3000, 17623) == "showing 3,000 of 17,623 reads at this zoom; zoom in"
    # a sparse view draws everything and shows no note
    c.set_view(2_000_000, 2_005_000)
    assert pump(app, lambda: settled(c), 30.0)
    c.render_png("/tmp/_w68_sparse.png")
    assert not c.draw_stats["sampled"] and c.draw_stats["drawn"] == c.draw_stats["visible"]


def test_big_window_is_sampled_not_truncated(app, win):
    w, _prov = win
    open_window(app, w)
    c = w.canvas
    c.set_view(HOT - 2500, HOT + 2500)
    assert pump(app, lambda: settled(c), 30.0)
    ld = c.loaded
    assert ld.total > LOAD_CAP and ld.stride > 1 and len(ld.rows) <= LOAD_CAP + 1
    assert "reads loaded (1 in" in c._last_status
    # zooming right in replaces the sampled window by a finer one with every read
    c.set_view(HOT - 60, HOT + 60)
    assert pump(app, lambda: settled(c), 30.0)
    assert c.loaded.stride == 1 and c.loaded.total == len(c.loaded.rows)


def test_zoom_is_debounced_and_stale_loads_dropped(app, win):
    w, _prov = win
    open_window(app, w)
    c = w.canvas
    base = c.n_loads_started
    for i in range(40):                                   # a burst of zooms with no event processing in between
        c.set_view(HOT - 2500 + i * 40, HOT + 2500 + i * 40)
    assert c.n_loads_started == base, "no window load may start before the zoom has been quiet for the debounce time"
    assert pump(app, lambda: settled(c), 30.0, min_secs=0.2)
    assert c.n_loads_started - base <= 2
    assert c._covers(c.loaded) and c.loaded.lo <= c.lo and c.loaded.hi >= c.hi


def test_superseded_job_is_cancelled_and_its_result_dropped(app, win):
    w, _prov = win
    open_window(app, w)
    c = w.canvas
    seen = {"cancelled": False, "applied": False}
    release = threading.Event()

    def slow(cancelled):
        t0 = time.time()
        while time.time() - t0 < 10 and not cancelled():
            time.sleep(0.01)
        seen["cancelled"] = cancelled()
        release.set()
        return "late"

    def done(res, err):
        seen["applied"] = True
    assert c._run_job("probe-test", slow, done, busy_text="Testing ...")
    assert c.is_busy
    dropped = c.n_stale_dropped
    c.set_context(c.provider, c.taxid, c.sample, c.accession, c.scope)      # a new context supersedes the job
    assert release.wait(5.0) and seen["cancelled"], "the job must see cancelled() once superseded"
    assert pump(app, lambda: c.n_stale_dropped > dropped, 5.0)
    assert not seen["applied"]


def test_paint_and_hover_never_decode_on_the_gui_thread(app, win, monkeypatch):
    w, prov = win
    open_window(app, w)
    c = w.canvas
    main = threading.current_thread()
    calls = []
    orig_decode = AlignmentCanvas._decode_row
    orig_rp = prov.read_payload

    def spy_decode(self, r):
        calls.append(("decode", threading.current_thread()))
        return orig_decode(self, r)

    def spy_rp(rid):
        calls.append(("payload", threading.current_thread()))
        return orig_rp(rid)
    monkeypatch.setattr(AlignmentCanvas, "_decode_row", spy_decode)
    monkeypatch.setattr(prov, "read_payload", spy_rp)
    c.set_view(HOT - 60, HOT + 60)                        # letter view
    for _ in range(5):
        c.render_png("/tmp/_w68_l.png")                   # paints before any decode has finished
    lay = c._layout(c.width(), c.height())["reads"]
    for k in range(60):                                   # hover / crosshair over the reads
        c.update_hover(c.xof(HOT + (k - 30)), lay[1] + 4 + (k % 10) * c._rowh())
    assert not [x for x in calls if x[1] is main], "a paint or a hover decoded a payload on the GUI thread"
    assert pump(app, lambda: settled(c) and c.n_decode_pending == 0, 30.0, min_secs=0.2)
    assert any(k == "decode" for k, _t in calls) and all(t is not main for _k, t in calls), \
        "decoding happens in worker threads"
    n = len(c._aln_cache)
    assert n > 20
    c.render_png("/tmp/_w68_l2.png")                      # painted from the cache now
    assert len(c._aln_cache) == n
    # the tooltip text never blocks: unknown read id -> placeholder, filled in by a worker
    rd = c.loaded.rows[0]
    c._readid_cache.clear()
    tip = c.hover_tooltip(rd)
    assert "read" in tip and "identity" in tip
    assert pump(app, lambda: c._readid_cache.get(rd.rid) is not None, 10.0)
    assert c._readid_cache.get(rd.rid).startswith("read")


class SlowBlast:
    """Fake blastdbcmd: sleeps, records the calling thread, optionally fails."""

    def __init__(self, genome, delay=0.3, fail=False):
        self.genome, self.delay, self.fail = genome, delay, fail
        self.calls = []

    def __call__(self, cmd, **kw):
        time.sleep(self.delay)
        rng = cmd[cmd.index("-range") + 1]
        a, b = (int(x) for x in rng.split("-"))
        self.calls.append((a, b, threading.current_thread()))
        if self.fail:
            return subprocess.CompletedProcess(cmd, 2, stdout="", stderr="Error: slow storage")
        return subprocess.CompletedProcess(cmd, 0, stdout=self.genome[a - 1:b] + "\n", stderr="")


def test_reference_letters_are_fetched_off_thread_and_failures_are_not_retried_per_paint(app, win, big):
    w, prov = win
    _f, genome = big
    open_window(app, w)
    c = w.canvas
    slow = SlowBlast(genome, delay=0.4)
    prov.refseq = RefSeqProvider("fakedb", runner=slow)
    c.set_view(HOT - 60, HOT + 60)
    t = time.perf_counter()
    for _ in range(10):
        c.render_png("/tmp/_w68_ref.png")                 # must not wait for the 0.4 s fetches
    assert time.perf_counter() - t < 2.0
    assert pump(app, lambda: settled(c) and not c._ref_pending, 30.0, min_secs=0.2)
    assert slow.calls and all(th is not threading.current_thread() for _a, _b, th in slow.calls)
    a, b = c._ref_block(int(c.lo), int(math.ceil(c.hi)))
    assert (c.accession, a, b) in c._ref_cache and c._ref_letters(int(c.lo), int(c.hi))[:10] == \
        genome[int(c.lo): int(c.lo) + 10]
    # failure: remembered, not retried on every paint
    prov2 = AlignmentProvider(big[0], auto_db=False)
    w2 = AlignmentWindow(prov2, "100", None, taxon_name="Big", autostart=False)
    w2.resize(1300, 860)
    w2.show()
    open_window(app, w2)
    bad = SlowBlast(genome, delay=0.05, fail=True)
    prov2.refseq = RefSeqProvider("fakedb", runner=bad)
    c2 = w2.canvas
    c2.set_view(HOT + 5000 - 60, HOT + 5000 + 60)
    assert pump(app, lambda: settled(c2) and not c2._ref_pending, 30.0, min_secs=0.3)
    n_calls = len(bad.calls)
    assert 1 <= n_calls <= 3
    for _ in range(25):
        c2.render_png("/tmp/_w68_refbad.png")
        app.processEvents()
    pump(app, None, 1.0, min_secs=0.5)
    assert len(bad.calls) == n_calls, "a failed reference fetch must not be retried on every paint"
    assert c2._ref_state() == "failed"
    w2.close()
    prov2.close()


def test_window_cache_makes_panning_back_instant(app, win):
    w, _prov = win
    open_window(app, w)
    c = w.canvas
    c.set_view(2_000_000, 2_005_000)
    assert pump(app, lambda: settled(c), 30.0)
    first = c.loaded
    c.set_view(3_000_000, 3_005_000)
    assert pump(app, lambda: settled(c) and c.loaded is not first, 30.0)
    started = c.n_loads_started
    t = time.perf_counter()
    c.set_view(2_000_000, 2_005_000)                      # back to a window that is cached (already packed)
    assert time.perf_counter() - t < HANDLER_BUDGET_S
    assert c.loaded is first and c.n_loads_started == started


def test_busy_steps_are_reported_in_the_bottom_bar(app, big):
    f, genome = big
    prov = AlignmentProvider(f, auto_db=False)
    w = AlignmentWindow(prov, "100", None, taxon_name="Big", autostart=False)
    w.resize(1300, 860)
    w.show()
    seen = []
    w.canvas.busyChanged.connect(seen.append)
    steps = []
    t0 = time.perf_counter()
    w.start()
    while time.perf_counter() - t0 < 20 and not (w.canvas.accession and settled(w.canvas)):
        if w.step_label_text and (not steps or steps[-1] != w.step_label_text):
            steps.append(w.step_label_text)
        app.processEvents()
        time.sleep(0.002)
    assert any("Opening" in s for s in steps) or any("Loading references" in s for s in steps), steps
    assert not w.busy_label.isVisible() or w.step_label_text == ""
    w.canvas.set_view(HOT - 2500, HOT + 2500)
    assert pump(app, lambda: settled(w.canvas), 30.0)
    assert any("Loading reads" in s for s in seen)
    w.close()
    prov.close()


def test_strand_resolution_reports_a_step_and_stops_when_view_leaves(app, tmp_path):
    from alnview_window_helpers import window_payloads
    from alnview_helpers import write_fillet
    genome, pls = window_payloads(1200, genome_len=20000, with_strand=False)
    f = write_fillet(tmp_path / "ns.fillet", pls)
    prov = AlignmentProvider(f, auto_db=False)
    prov.ensure_index()
    slow = SlowBlast(genome, delay=0.2)
    prov.refseq = RefSeqProvider("fakedb", runner=slow)
    w = AlignmentWindow(prov, "100", None, taxon_name="T", autostart=False)
    w.resize(1200, 800)
    w.show()
    busy = []
    w.canvas.busyChanged.connect(busy.append)
    w.start()
    assert pump(app, lambda: w.canvas.accession is not None, 10.0)
    c = w.canvas
    c.set_view(5000, 5800)
    assert pump(app, lambda: c.strand_state == "ok" and not c.visible_unresolved() and settled(c), 30.0, min_secs=0.3)
    assert any("Resolving strands" in b for b in busy)
    assert slow.calls and all(th is not threading.current_thread() for _a, _b, th in slow.calls)
    w.close()
    prov.close()


def test_preview_from_gui_cache_while_the_taxon_index_builds(app, tmp_path, monkeypatch):
    """The cached reference list / depth (gui_cov_ref) is shown while the per-taxon index is still being built."""
    from test_w63_gui_cache_p1 import _dataset, _write
    reads, summaries = _dataset()
    f = _write(tmp_path / "pv.fillet", reads, summaries)
    prov = AlignmentProvider(f, auto_db=False)
    refs = prov.cached_reference_preview("1001")
    assert refs and refs[0]["accession"] == "AC1" and refs[0]["length"] == 1000 and refs[0]["n_reads"] > 0
    assert refs[0]["depth"] and refs[0]["bin_bp"] > 0
    assert prov.cached_reference_preview("999999") == []
    # window: force the lazy path and hold the index build so the preview state can be observed
    import fillet.gui.alignment_window as aw
    monkeypatch.setattr(aw, "INDEX_AUTOSTART_MAX_BYTES", 1)
    gate = threading.Event()
    orig = prov.ensure_taxon

    def slow_ensure(*a, **k):
        gate.wait(10)
        return orig(*a, **k)
    monkeypatch.setattr(prov, "ensure_taxon", slow_ensure)
    w = AlignmentWindow(prov, "1001", None, taxon_name="Canis aaa", autostart=False)
    w.resize(1200, 800)
    w.show()
    w.start()
    assert pump(app, lambda: w.preview is not None, 15.0)
    assert w.want_accession == "AC1" and w.canvas._preview is not None
    assert "Indexing" in (w.canvas.message or "") and "AC1" in (w.canvas.message or "")
    assert "Indexing taxon" in w.step_label_text
    w.canvas.render_png("/tmp/_w68_preview.png")
    gate.set()
    w.close()
    prov.close()


def test_provider_is_built_off_the_gui_thread(app, big):
    from fillet.gui.alignment_window import open_alignment_window
    f, _g = big
    built_in = []
    real = AlignmentProvider

    def factory():
        built_in.append(threading.current_thread())
        time.sleep(0.3)                                   # stands for a slow network open
        return real(f, auto_db=False)
    w = AlignmentWindow(None, "100", None, taxon_name="Big", autostart=False, own_provider=True,
                        provider_factory=factory)
    w.resize(1300, 860)
    w.show()
    t = time.perf_counter()
    w.start()
    assert time.perf_counter() - t < HANDLER_BUDGET_S * 3 and w.provider is None
    assert pump(app, lambda: w.canvas.accession is not None and settled(w.canvas), OPEN_BUDGET_S)
    assert built_in and built_in[0] is not threading.current_thread() and w.provider is not None
    w.close()
    # the public entry point with a path: the window exists before the provider does
    w2 = open_alignment_window(None, str(f), "100", taxon_name="Big", show=False)
    assert w2.provider is None
    w2.show()
    assert pump(app, lambda: w2.canvas.accession is not None and settled(w2.canvas), OPEN_BUDGET_S)
    assert w2.provider is not None
    w2.close()


def test_cancel_supersedes_the_opening_jobs(app, big):
    f, _g = big
    prov = AlignmentProvider(f, auto_db=False)
    w = AlignmentWindow(prov, "100", None, taxon_name="Big", autostart=False)
    w.show()
    w.start()
    w.cancel_index()
    pump(app, None, 1.0, min_secs=0.6)
    assert w.canvas.accession is None and w.step_label_text == ""
    w.close()
    prov.close()


def test_provider_stride_count_and_cancel(big):
    f, _g = big
    prov = AlignmentProvider(f, auto_db=False)
    prov.ensure_index()
    n = prov.count_in_window("100", "BIG1.1", HOT - 2500, HOT + 2500)
    full = prov.reads_in_window("100", "BIG1.1", HOT - 2500, HOT + 2500, resolve_strands=False)
    assert n == len(full) > LOAD_CAP
    part = prov.reads_in_window("100", "BIG1.1", HOT - 2500, HOT + 2500, resolve_strands=False, stride=4)
    assert 0.2 * n < len(part) < 0.3 * n and all(r.aln_id % 4 == 0 for r in part)
    prov.close()
