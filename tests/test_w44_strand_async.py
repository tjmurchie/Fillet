"""W44: strand resolution (blastdbcmd) runs off the GUI thread.  Qt: run this file in its own process."""
import os
import sys
import threading
import time
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).parent))

import pytest

pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication

from alnview_helpers import write_fillet
from alnview_window_helpers import window_payloads
from fillet.alnview.provider import AlignmentProvider
from fillet.alnview.refseq import RefSeqProvider
from fillet.gui.alignment_canvas import AlignmentCanvas


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def _pump_until(app, cond, secs=10.0):
    t = time.time()
    while time.time() - t < secs and not cond():
        app.processEvents()
        time.sleep(0.01)
    return cond()


def test_strand_resolution_does_not_block_and_swaps_in(app, tmp_path):
    g, pls = window_payloads(300, with_strand=False)
    f = write_fillet(tmp_path / "u.fillet", pls)
    prov = AlignmentProvider(f)
    prov.ensure_index()
    gate = threading.Event()
    main_thread = threading.current_thread()
    seen = {}

    def runner(cmd, **kw):
        seen["thread"] = threading.current_thread()
        gate.wait(10)
        a, b = cmd[cmd.index("-range") + 1].split("-")

        class R:
            returncode = 0
            stdout = g[int(a) - 1:int(b)] + "\n"
        return R()

    prov.refseq = RefSeqProvider("/fake/db", runner=runner)
    c = AlignmentCanvas()
    c.resize(1000, 600)
    msgs = []
    c.statusText.connect(msgs.append)
    c.set_context(prov, "100", None, "REF1.1")
    t0 = time.time()
    c.set_view(5000, 5800)                       # must return while blastdbcmd is still 'running'
    assert time.time() - t0 < 5.0
    assert c.resolving is True
    assert c.loaded is not None and c.loaded.n_unresolved > 0
    n0 = c.loaded.n_unresolved
    # W66: W61 reworded the status ("Resolving strands via <db> ..."); the intent is only that a 'resolving' status is shown
    assert any("resolving" in m.lower() and "strands" in m.lower() for m in msgs), msgs
    assert c.strand_state == "resolving"
    c.render_png(str(tmp_path / "resolving.png"))   # paints in the 'resolving' state
    gate.set()
    assert _pump_until(app, lambda: not c.resolving)
    assert seen["thread"] is not main_thread
    # W66: since W61 only the reads overlapping the VISIBLE range are looked up (the loaded window is wider), so the
    # check is "nothing visible is left unresolved", not "nothing in the whole loaded window".
    assert c.visible_unresolved() == []
    assert c.loaded.n_unresolved < n0
    c.wait_for_workers()
    prov.close()


def test_stale_result_is_dropped(app, tmp_path):
    g, pls = window_payloads(300, with_strand=False)
    f = write_fillet(tmp_path / "s.fillet", pls)
    prov = AlignmentProvider(f)
    prov.ensure_index()
    gate = threading.Event()

    def runner(cmd, **kw):
        gate.wait(10)

        class R:
            returncode = 0
            stdout = ""
        return R()

    prov.refseq = RefSeqProvider("/fake/db", runner=runner)
    c = AlignmentCanvas()
    c.resize(1000, 600)
    c.set_context(prov, "100", None, "REF1.1")
    c.set_view(5000, 5800)
    assert c.resolving
    c.set_context(prov, "100", None, None)       # reference changed away: token bumped
    assert not c.resolving
    gate.set()
    c.wait_for_workers()
    app.processEvents()
    assert c.loaded is None                      # the stale worker result was not applied
    prov.close()


def test_no_worker_without_blast_db(app, tmp_path):
    g, pls = window_payloads(300, with_strand=False)
    f = write_fillet(tmp_path / "n.fillet", pls)
    prov = AlignmentProvider(f)
    prov.ensure_index()
    c = AlignmentCanvas()
    c.resize(1000, 600)
    c.set_context(prov, "100", None, "REF1.1")
    c.set_view(5000, 5800)
    assert not c.resolving and not c._strand_workers
    prov.close()
