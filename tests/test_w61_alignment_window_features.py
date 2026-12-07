"""W61: large alignment window features: reference-DB detection, lazy strand worker, annotation fetch, Geneious-style
view options, scroll bars, hover, read popup, settings.  Offscreen; run this file in its own process (Qt)."""
import os
import sqlite3
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).parent))

import pytest

pytest.importorskip("qtpy")
from qtpy.QtCore import QSettings
from qtpy.QtGui import QImage
from qtpy.QtWidgets import QApplication

from alnview_helpers import write_fillet
from alnview_window_helpers import window_payloads, write_genbank
from fillet.alnview import annot as annot_mod
from fillet.alnview.annot import GenBankCacheProvider, efetch_url, fetch_genbank
from fillet.alnview.provider import AlignmentProvider
from fillet.alnview.refdb import db_from_fillet_file, detect_blast_db, normalise_db_path
from fillet.alnview.refseq import RefSeqProvider
from fillet.gui import alignment_window as aw
from fillet.gui.alignment_canvas import AlignmentCanvas, build_loaded, ruler_label
from fillet.gui.alignment_options import ViewOptions
from fillet.gui.alignment_palette import BASE_SCHEME_NAMES, base_colours, current_palette
from fillet.gui.alignment_window import LARGE_VIEW_LABEL, AlignmentWindow, ReadPopup, format_read_info

ACC = "REF1.1"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def pump(app, secs=0.3, until=None, timeout=15.0):
    t = time.time()
    while time.time() - t < (timeout if until else secs):
        app.processEvents()
        if until is not None and until():
            return True
        time.sleep(0.005)
    return until is None


def make_db_dir(tmp_path, name="blast"):
    d = tmp_path / name
    d.mkdir()
    (d / "nt.000.nin").write_text("x")
    return d


class FakeBlast:
    """Stands in for blastdbcmd: returns the forward reference slice for -range a-b (and counts / records calls)."""

    def __init__(self, genome, fail=False):
        self.genome, self.fail, self.calls = genome, fail, []

    def __call__(self, cmd, **kw):
        i = cmd.index("-range")
        a, b = (int(x) for x in cmd[i + 1].split("-"))
        self.calls.append((cmd[cmd.index("-entry") + 1], a, b))
        if self.fail:
            return subprocess.CompletedProcess(cmd, 2, "", "BLAST Database error: no such entry")
        return subprocess.CompletedProcess(cmd, 0, self.genome[a - 1:b] + "\n", "")


def open_provider(tmp_path, *, with_strand, n=800, fake=None, annotations=True):
    genome, pls = window_payloads(n, with_strand=with_strand)
    f = write_fillet(tmp_path / "w.fillet", pls)
    write_genbank(tmp_path / "REF1.1.gb", ACC, 20000)
    prov = AlignmentProvider(f, annotations=GenBankCacheProvider(tmp_path) if annotations else None)
    prov.ensure_index()
    if fake is not None:
        prov.refseq = RefSeqProvider("fakedb", runner=fake)
        prov.refseq.db_source = "settings"
    return genome, pls, prov


def make_window(app, prov, tmp_path, settings=None):
    s = settings or QSettings(str(tmp_path / "s.ini"), QSettings.IniFormat)
    w = AlignmentWindow(prov, "100", None, taxon_name="T", autostart=False, settings=s)
    w.resize(1250, 820)
    w.show()
    w.start()
    pump(app, 0.4)
    return w


# --------------------------------------------------------------------------------------------- reference DB
def test_detect_order_and_normalise(tmp_path, monkeypatch):
    d1, d2 = make_db_dir(tmp_path, "d1"), make_db_dir(tmp_path, "d2")
    monkeypatch.delenv("FILLET_NT_BLASTDB", raising=False)
    # a directory maps to <dir>/nt; a missing path is rejected
    assert normalise_db_path(str(d1)) == str(d1 / "nt")
    assert normalise_db_path(str(tmp_path / "nope")) is None
    # settings > env
    monkeypatch.setenv("FILLET_NT_BLASTDB", str(d2))
    c = detect_blast_db(None, explicit=str(d1))
    assert (c.path, c.source) == (str(d1 / "nt"), "settings")
    c = detect_blast_db(None)
    assert (c.path, c.source) == (str(d2 / "nt"), "env")
    # a bogus explicit value falls through to env
    assert detect_blast_db(None, explicit=str(tmp_path / "gone")).source == "env"


def test_detect_none_when_unconfigured(tmp_path, monkeypatch):
    from fillet.alnview.refdb import NO_DB_MESSAGE
    monkeypatch.delenv("FILLET_NT_BLASTDB", raising=False)
    monkeypatch.delenv("FILLET_ALN_NO_AUTODB", raising=False)
    c = detect_blast_db(None)
    assert (c.path, c.source) == (None, "none")
    assert "FILLET_NT_BLASTDB" in NO_DB_MESSAGE
    rs = RefSeqProvider()
    assert rs.blast_db is None and rs.fetch("X.1", 0, 10) is None   # no crash, no subprocess
    genome, pls = window_payloads(50)
    prov = AlignmentProvider(write_fillet(tmp_path / "a.fillet", pls))
    assert prov.blast_db_status()["db"] is None and prov.blast_db_status()["source"] == "none"
    prov.close()


def test_detect_from_file_pipeline_params(tmp_path, monkeypatch):
    monkeypatch.delenv("FILLET_NT_BLASTDB", raising=False)
    d = make_db_dir(tmp_path, "recorded")
    f = tmp_path / "x.fillet"
    con = sqlite3.connect(f)
    con.execute("CREATE TABLE pipeline_params (stage TEXT, param_key TEXT, param_value TEXT)")
    con.executemany("INSERT INTO pipeline_params VALUES (?,?,?)",
                    [("classify", "nodes_path", "/x/nodes.dmp"), ("classify", "blast_db_dir", str(d)),
                     ("classify", "kraken_db", "")])
    con.commit()
    con.close()
    assert db_from_fillet_file(f) == str(d / "nt")
    c = detect_blast_db(f)
    assert (c.path, c.source) == (str(d / "nt"), "file")
    # env outranks the file's recorded DB
    d2 = make_db_dir(tmp_path, "envdb")
    monkeypatch.setenv("FILLET_NT_BLASTDB", str(d2))
    assert detect_blast_db(f).source == "env"


def test_provider_autodetects_when_enabled(tmp_path, monkeypatch):
    monkeypatch.delenv("FILLET_ALN_NO_AUTODB", raising=False)
    d = make_db_dir(tmp_path, "envdb")
    monkeypatch.setenv("FILLET_NT_BLASTDB", str(d))
    genome, pls = window_payloads(50)
    prov = AlignmentProvider(write_fillet(tmp_path / "a.fillet", pls))
    assert prov.refseq.blast_db == str(d / "nt")
    assert prov.blast_db_status()["source"] == "env"
    prov.close()


def test_window_settings_db_outranks_env_and_persists(app, tmp_path, monkeypatch):
    d_env, d_set = make_db_dir(tmp_path, "envdb"), make_db_dir(tmp_path, "setdb")
    genome, pls, prov = open_provider(tmp_path, with_strand=True, fake=FakeBlast("A" * 20000))
    st = QSettings(str(tmp_path / "s.ini"), QSettings.IniFormat)
    w = make_window(app, prov, tmp_path, st)
    assert w.set_reference_db(str(d_set))
    assert prov.refseq.blast_db == str(d_set / "nt") and prov.blast_db_status()["source"] == "settings"
    assert not w.set_reference_db(str(tmp_path / "not_a_db"))
    w.close()
    # a second window on a fresh provider picks the remembered choice up
    prov2 = AlignmentProvider(tmp_path / "w.fillet", annotations=GenBankCacheProvider(tmp_path))
    st2 = QSettings(str(tmp_path / "s.ini"), QSettings.IniFormat)
    w2 = AlignmentWindow(prov2, "100", None, autostart=False, settings=st2)
    assert prov2.refseq.blast_db == str(d_set / "nt")
    w2.close()


# ------------------------------------------------------------------------------------------- strand worker
def test_lazy_visible_strand_resolution_with_fake_blastdbcmd(app, tmp_path):
    g2, truth_pl = window_payloads(800, with_strand=True)
    genome, pls = window_payloads(800, with_strand=False)
    assert g2 == genome
    truth = {p["read_id"]: p["hits"][0]["query_strand"] for p in truth_pl}
    fake = FakeBlast(genome)
    f = write_fillet(tmp_path / "w.fillet", pls)
    prov = AlignmentProvider(f, annotations=GenBankCacheProvider(tmp_path))
    prov.ensure_index()
    prov.refseq = RefSeqProvider("fakedb", runner=fake)
    prov.refseq.db_source = "settings"
    c = AlignmentCanvas()
    c.resize(1100, 700)
    states = []
    c.strandStateChanged.connect(lambda s, t: states.append((s, t)))
    c.set_context(prov, "100", None, ACC)
    c.set_view(5000, 5600)
    assert pump(app, until=lambda: c.strand_state == "ok" and not c.visible_unresolved() and not c._strand_workers)
    assert any(s == "resolving" and "Resolving strands via fakedb" in t for s, t in states)
    vis = [r for r in c.loaded.rows if r.send > 5000 and r.sstart - 1 < 5600]
    assert vis and all(r.strand != 0 for r in vis)
    # correctness incl. minus-strand reads, against the ground truth strand
    rid_to_read = {}
    for r in vis:
        rid = prov.read_payload(r.rid)["read_id"]
        rid_to_read[rid] = r
        assert r.strand == (1 if truth[rid] == "+" else -1)
    assert {r.strand for r in vis} == {1, -1}
    # lazy: reads far outside the view were NOT looked up, and the calls were batched (few, bounded ranges)
    far = [r for r in c.loaded.rows if r.send < 4000 or r.sstart > 7000]
    assert all(r.strand == 0 for r in far)
    assert 1 <= len(fake.calls) <= 3 and all(b - a < 30_000 for _acc, a, b in fake.calls)
    n_calls = len(fake.calls)
    # panning onto new reads resolves them too; already-resolved reads are not fetched again (sidecar/provider cache)
    c.set_view(5000, 5600)
    pump(app, 0.3)
    assert len(fake.calls) == n_calls
    c.set_view(9000, 9600)
    assert pump(app, until=lambda: not c.visible_unresolved() and not c._strand_workers)
    assert len(fake.calls) > n_calls
    prov.close()


def test_strand_state_no_db_failed_and_no_retry_storm(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=False)           # no DB at all
    c = AlignmentCanvas()
    c.resize(1000, 600)
    msgs = []
    c.statusText.connect(msgs.append)
    c.set_context(prov, "100", None, ACC)
    c.set_view(5000, 5600)
    assert c.strand_state == "no_db"
    assert any("No reference DB configured: click to set" in m for m in msgs)
    # a failing blastdbcmd: clear message, then NO retry loop
    fake = FakeBlast(genome, fail=True)
    prov.set_blast_db("fakedb")
    prov.refseq._runner = fake
    c.retry_strands()
    assert pump(app, until=lambda: c.strand_state == "failed")
    assert "Strand lookup failed" in c.strand_text and "no such entry" in c.strand_text
    n = len(fake.calls)
    c.set_view(5010, 5610)
    pump(app, 0.4)
    assert len(fake.calls) == n                    # throttled after a failure (no hammering of the NAS DB)
    c.render_png(str(tmp_path / "failed.png"))
    prov.close()


def test_banner_click_requests_db_chooser(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=False)
    c = AlignmentCanvas()
    c.resize(1100, 600)
    c.set_context(prov, "100", None, ACC)
    c.set_view(8000, 8110)
    c.render_png(str(tmp_path / "b.png"), (1100, 600))            # paints the banner (records its rectangle)
    assert c._banner_rect is not None
    got = []
    c.dbRequested.connect(lambda: got.append(1))
    from qtpy.QtCore import QEvent, QPointF, Qt
    from qtpy.QtGui import QMouseEvent
    pt = c._banner_rect.center()
    for typ in (QEvent.MouseButtonPress, QEvent.MouseButtonRelease):
        ev = QMouseEvent(typ, QPointF(pt), Qt.LeftButton, Qt.LeftButton, Qt.NoModifier)
        c.event(ev)
    assert got == [1]
    prov.close()


def test_new_files_with_stored_strand_need_no_lookup(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=True, fake=None)
    fake = FakeBlast(genome)
    prov.refseq = RefSeqProvider("fakedb", runner=fake)
    c = AlignmentCanvas()
    c.resize(1100, 700)
    c.set_context(prov, "100", None, ACC)
    c.set_view(5000, 5120)
    pump(app, 0.4)
    assert c.strand_state == "ok" and not fake.calls
    assert all(r.strand != 0 for r in c.loaded.rows)
    c.render_png(str(tmp_path / "stored.png"))
    prov.close()


def test_refseq_fetch_error_messages(tmp_path):
    def boom(cmd, **kw):
        raise subprocess.TimeoutExpired(cmd, 5)
    rs = RefSeqProvider("db", runner=boom, timeout=5)
    assert rs.fetch("X.1", 0, 10) is None and "timed out" in rs.last_error
    rs2 = RefSeqProvider("db", runner=lambda cmd, **kw: subprocess.CompletedProcess(cmd, 0, "AC\n", ""))
    assert rs2.fetch("X.1", 0, 10) is None and "unexpected sequence" in rs2.last_error


@pytest.mark.skipif(os.environ.get("FILLET_W61_REAL_DB") != "1" or not os.environ.get("FILLET_NT_BLASTDB"),
                    reason="opt-in: needs FILLET_W61_REAL_DB=1 and FILLET_NT_BLASTDB pointing at the NT snapshot")
def test_real_blastdbcmd_minus_and_plus(tmp_path):
    """Opt-in: tiny real lookups (<= 50 kb total) against the NT snapshot for the real file's top accession."""
    from fillet.alnview.alignment import resolve_strand
    rs = RefSeqProvider(os.environ["FILLET_NT_BLASTDB"], timeout=60)
    seq = rs.fetch("NC_059785.1", 13047, 13098)
    assert seq == "CGCCCTTATAGGACGACCTCGATTCTCTTCACTAACCTCAATCAACGAAAA"
    hit = {"sseq": "TTTTCGTTGATTGAGGTTAGTGAAGAGAATCGAGGTCGTCCTATAAGGGCG"}
    assert resolve_strand(hit, seq) == -1


# ------------------------------------------------------------------------------------------------ options
def test_colour_schemes_and_monochrome():
    pal = current_palette("light")
    assert len(BASE_SCHEME_NAMES) >= 4
    std = base_colours(BASE_SCHEME_NAMES[0], True, pal.text, pal.dim)
    assert std["A"].green() > std["A"].red() and std["T"].red() > std["T"].green()        # A green, T red
    assert std["C"].blue() > std["C"].red()                                                # C blue
    assert std["G"].red() > 150 and std["G"].green() > 100 and std["G"].blue() < 80       # G yellow/orange
    cb = base_colours([n for n in BASE_SCHEME_NAMES if "Okabe" in n][0], True, pal.text, pal.dim)
    assert len({c.name() for c in cb.values()}) == 5
    mono = base_colours("Monochrome", True, pal.text, pal.dim)
    assert {mono[b].name() for b in "ACGT"} == {pal.text.name()}
    assert base_colours("nonsense", False, pal.text, pal.dim)["A"].isValid()


def _render(c, tmp_path, name, size=(1200, 620)):
    p = tmp_path / name
    c.render_png(str(p), size)
    return QImage(str(p))


def test_display_modes_render_differently(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=True)
    c = AlignmentCanvas()
    c.resize(1200, 620)
    c.set_context(prov, "100", None, ACC)
    c.set_view(8000, 8110)
    pump(app, 0.5)
    imgs = {}
    for mode in ("Dots for matches", "Letters", "Differences only"):
        c.set_option("display_mode", mode)
        pump(app, 0.6)
        imgs[mode] = _render(c, tmp_path, f"m_{mode[:3]}.png")
    assert imgs["Dots for matches"] != imgs["Letters"] != imgs["Differences only"]
    assert imgs["Dots for matches"] != imgs["Differences only"]

    def ndiff(a, b):                    # pixels that differ in the reads area
        return sum(1 for x in range(100, a.width()) for y in range(240, a.height()) if a.pixel(x, y) != b.pixel(x, y))
    d_letters = ndiff(imgs["Letters"], imgs["Differences only"])      # a glyph at every matching base
    d_dots = ndiff(imgs["Dots for matches"], imgs["Differences only"])  # only a small dot at every matching base
    assert d_letters > d_dots > 0
    prov.close()


def test_every_option_value_paints(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=True, n=500)
    c = AlignmentCanvas()
    c.resize(1100, 600)
    c.set_context(prov, "100", None, ACC)
    c.set_view(8000, 8120)
    pump(app, 0.3)
    from fillet.gui import alignment_options as ao
    for key, values in (("display_mode", ao.DISPLAY_MODES), ("base_scheme", ao.BASE_SCHEME_NAMES),
                        ("mismatch_style", ao.MISMATCH_STYLES), ("color_mode", ao.COLOR_MODES),
                        ("read_order", ao.READ_ORDERS), ("row_height", ao.ROW_HEIGHTS), ("font_size", ao.FONT_SIZES),
                        ("ruler_units", ao.RULER_UNITS), ("consensus_style", ao.CONSENSUS_STYLES)):
        for v in values:
            c.set_option(key, v)
            c.render_png(str(tmp_path / "o.png"), (1100, 600))
    for key in ("identity_shade", "damage_colour", "show_overview", "show_coverage", "show_reference",
                "show_consensus", "show_genes", "hover_highlight", "crosshair"):
        for v in (True, False):
            c.set_option(key, v)
            c.render_png(str(tmp_path / "o.png"), (1100, 600))
    with pytest.raises(AttributeError):
        c.set_option("no_such_option", 1)
    prov.close()


def test_read_order_groups_and_row_height(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=True, n=600)
    c = AlignmentCanvas()
    c.resize(1100, 600)
    c.set_context(prov, "100", None, ACC)
    c.set_view(5000, 5800)
    rows = c.loaded.rows
    base = build_loaded(ACC, 0, 20000, rows, order="Start")
    by_strand = build_loaded(ACC, 0, 20000, rows, order="Strand")
    assert not base.group_breaks and by_strand.group_breaks
    first_break = by_strand.group_breaks[0]
    for i, r in enumerate(rows):                 # all + reads sit above the first break, all - reads below
        ln = by_strand.lanes[i]
        if ln < 0:
            continue
        assert (r.strand > 0) == (ln < first_break)
    by_id = build_loaded(ACC, 0, 20000, rows, order="Identity")
    assert len(by_id.group_breaks) >= 1
    top = [rows[i].pident for i in range(len(rows)) if 0 <= by_id.lanes[i] < by_id.group_breaks[0]]
    bot = [rows[i].pident for i in range(len(rows)) if by_id.lanes[i] >= by_id.group_breaks[-1]]
    assert min(top) >= max(bot) - 1e-9 or sum(top) / len(top) >= sum(bot) / len(bot)
    n0 = c._rowh()
    c.set_option("row_height", "Expanded")
    assert c._rowh() > n0
    c.set_option("row_height", "Compact")
    assert c._rowh() < n0
    c.set_option("read_order", "Posterior")
    assert c.loaded.order == "Posterior"
    prov.close()


def test_consensus_counts_match_reads(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=True, n=900)
    c = AlignmentCanvas()
    c.resize(1200, 600)
    c.set_context(prov, "100", None, ACC)
    c.set_option("show_consensus", True)
    c.set_view(8000, 8100)
    pump(app, 1.0)
    counts, used, pending = c.consensus_counts(8000, 8100)
    assert used > 5
    agree = tot = 0
    for pos0, cell in counts.items():
        n = sum(cell[:4])
        if n >= 5:
            tot += 1
            top = "ACGT"[max(range(4), key=lambda i: cell[i])]
            agree += top == genome[pos0]
    assert tot > 10 and agree / tot > 0.95        # the consensus recovers the genome
    c.set_option("consensus_style", "Sequence logo")
    c.render_png(str(tmp_path / "logo.png"), (1200, 600))
    prov.close()


def test_ruler_labels():
    assert ruler_label(12345, 1000, "bp") == "12,345"
    assert ruler_label(12345, 1000, "kb") == "12 kb"
    assert ruler_label(12345, 50, "kb") == "12.35 kb"


def test_options_persist_in_qsettings(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=True, n=200)
    w = make_window(app, prov, tmp_path)
    w.canvas.set_option("display_mode", "Differences only")
    w.canvas.set_option("base_scheme", BASE_SCHEME_NAMES[2])
    w.canvas.set_option("read_order", "Identity")
    w.canvas.set_option("show_consensus", True)
    w.canvas.set_option("crosshair", True)
    w.canvas.set_option("font_size", 12)
    w.canvas.set_option("ruler_units", "kb")
    # controls follow the options
    assert w.display_combo.currentText() == "Differences only" and w.order_combo.currentText() == "Identity"
    assert w._opt_actions[("show_consensus", None)].isChecked()
    w.close()
    st = QSettings(str(tmp_path / "s.ini"), QSettings.IniFormat)
    o = ViewOptions.load(st)
    assert (o.display_mode, o.base_scheme, o.read_order, o.show_consensus, o.crosshair, o.font_size, o.ruler_units) == \
        ("Differences only", BASE_SCHEME_NAMES[2], "Identity", True, True, 12, "kb")
    prov2 = AlignmentProvider(tmp_path / "w.fillet", annotations=GenBankCacheProvider(tmp_path))
    prov2.ensure_index()
    w2 = AlignmentWindow(prov2, "100", None, autostart=False, settings=QSettings(str(tmp_path / "s.ini"),
                                                                              QSettings.IniFormat))
    assert w2.canvas.opts.display_mode == "Differences only" and w2.display_combo.currentText() == "Differences only"
    assert w2.canvas.opts.show_consensus is True
    w2.close()
    # corrupt stored values fall back to defaults
    st.setValue("alignment/display_mode", "bogus")
    st.setValue("alignment/font_size", "abc")
    o2 = ViewOptions.load(st)
    assert o2.display_mode == ViewOptions().display_mode and o2.font_size == 0


def test_export_png_svg_uses_chosen_style(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=True, n=500)
    w = make_window(app, prov, tmp_path)
    w.canvas.set_view(8000, 8100)
    pump(app, 0.6)
    w.canvas.set_option("display_mode", "Letters")
    w.canvas.set_option("base_scheme", BASE_SCHEME_NAMES[1])
    pump(app, 0.6)
    w.export_view(str(tmp_path / "e1.png"))
    w.export_view(str(tmp_path / "e1.svg"))
    w.canvas.set_option("display_mode", "Differences only")
    w.canvas.set_option("base_scheme", "Monochrome")
    pump(app, 0.4)
    w.export_view(str(tmp_path / "e2.png"))
    w.export_view(str(tmp_path / "e2.svg"))
    assert QImage(str(tmp_path / "e1.png")) != QImage(str(tmp_path / "e2.png"))
    s1, s2 = (tmp_path / "e1.svg").read_text(), (tmp_path / "e2.svg").read_text()
    assert "<text" in s1 and s1 != s2
    w.close()


# -------------------------------------------------------------------------------------------- navigation
def test_horizontal_scrollbar_is_bound_to_view_range(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=True, n=300)
    w = make_window(app, prov, tmp_path)
    c = w.canvas
    c.set_view(5000, 6000)
    pump(app, 0.2)
    assert w.hbar.maximum() == 20000 - 1000 and w.hbar.pageStep() == 1000 and w.hbar.value() == 5000
    w.hbar.setValue(12000)                           # bar -> view
    assert c.lo == 12000 and c.span == 1000
    c.pan_bp(500)                                    # view -> bar
    assert w.hbar.value() == 12500
    c.zoom(2.0)
    assert w.hbar.pageStep() == int(c.span) and w.hbar.maximum() == 20000 - int(c.span)
    c.fit()
    assert w.hbar.maximum() == 0 and w.hbar.value() == 0
    assert w.vbar is not None
    w.close()


def test_hover_highlights_read_and_persists_until_leave(app, tmp_path):
    genome, pls, prov = open_provider(tmp_path, with_strand=True, n=600)
    c = AlignmentCanvas()
    c.resize(1200, 700)
    c.set_context(prov, "100", None, ACC)
    c.set_view(5000, 5400)
    pump(app, 0.3)
    lay = c._layout(c.width(), c.height())["reads"]
    rd = next(c.loaded.rows[i] for i in c.loaded.lane_idx[0] if c.loaded.rows[i].sstart - 1 >= 5050
              and c.loaded.rows[i].send <= 5350)
    x = c.xof((rd.sstart + rd.send) / 2.0)
    y = lay[1] + c._rowh() / 2
    hovered = []
    c.hoverReadChanged.connect(hovered.append)
    c.update_hover(x, y)
    assert c.hover_aln_id == rd.aln_id and hovered and hovered[-1].aln_id == rd.aln_id
    tip = c.hover_tooltip(rd)
    assert "read" in tip and "identity" in tip and "strand" in tip
    # persists across repaints / small moves inside the same read
    c.render_png(str(tmp_path / "h1.png"), (1200, 700))
    c.update_hover(x + 1, y)
    assert c.hover_aln_id == rd.aln_id
    on = _render(c, tmp_path, "h_on.png", (1200, 700))
    c.opts.hover_highlight = False
    c.update_hover(x, y)
    assert c.hover_aln_id is None
    c.opts.hover_highlight = True
    c.update_hover(x, y)
    # the highlighted render differs from one with the pointer elsewhere
    c.update_hover(2.0, 2.0)
    assert c.hover_aln_id is None
    off = _render(c, tmp_path, "h_off.png", (1200, 700))
    assert on != off
    c.update_hover(x, y)
    c.leaveEvent(None) if False else None
    from qtpy.QtCore import QEvent
    c.event(QEvent(QEvent.Leave))
    assert c.hover_aln_id is None and c.hover_row is None
    # crosshair column + position state
    c.set_option("crosshair", True)
    c.update_hover(x, y)
    assert c.hover_pos is not None
    prov.close()


# ------------------------------------------------------------------------------------------------ popup
def test_read_popup_wraps_long_lines_and_copies(app, tmp_path):
    from qtpy.QtGui import QGuiApplication
    from qtpy.QtWidgets import QPlainTextEdit
    long_reason = "descended to Chordata (1.000; margin 1.000); " * 60
    info = {"read_id": "r1", "read_len": 51, "strand": "+", "strand_resolved": True, "accession": ACC,
            "ref_start": 10, "ref_end": 60, "reason": long_reason,
            "alignment": {"ref": "ACGT" * 20, "read": "ACGT" * 20, "start": 10}}
    d = ReadPopup(info)
    d.show()
    pump(app, 0.2)
    assert d.view.lineWrapMode() == QPlainTextEdit.WidgetWidth
    assert d.maximumWidth() == aw.POPUP_MAX_WIDTH
    assert d.view.horizontalScrollBar().maximum() == 0            # nothing to scroll sideways
    assert d.aln_view is not None and d.aln_view.lineWrapMode() == QPlainTextEdit.NoWrap
    assert "Alignment" not in d.view.toPlainText() or "|||" not in d.view.toPlainText()
    assert d.view.textInteractionFlags() & aw.Qt.TextSelectableByMouse
    d.copy_reason()
    assert QGuiApplication.clipboard().text() == long_reason
    d.copy_alignment()
    assert "||||" in QGuiApplication.clipboard().text()
    d.copy_details()
    assert "||||" in QGuiApplication.clipboard().text() and "Reason:" in QGuiApplication.clipboard().text()
    d.close()
    assert "Reason:" in format_read_info(info, include_alignment=False)
    assert "||||" not in format_read_info(info, include_alignment=False)


# ------------------------------------------------------------------------------------------- annotations
def _gb_text(acc="NC_TEST.1"):
    return (f"LOCUS       {acc}     1000 bp    DNA     circular\nVERSION     {acc}\n  ORGANISM  X y\n"
            "FEATURES             Location/Qualifiers\n     gene            10..200\n"
            '                     /gene="g1"\n     CDS             10..200\n                     /gene="g1"\nORIGIN\n//\n')


def test_efetch_url_and_cache_write_no_network(tmp_path):
    assert "efetch.fcgi" in efetch_url("NC_TEST.1") and "id=NC_TEST.1" in efetch_url("NC_TEST.1|x")
    urls = []

    def opener(url, timeout):
        urls.append(url)
        return _gb_text().encode()
    p = fetch_genbank("NC_TEST.1", tmp_path / "cache", opener=opener)
    assert p == tmp_path / "cache" / "NC_TEST.1.gb" and p.is_file() and urls == [efetch_url("NC_TEST.1")]
    assert GenBankCacheProvider(tmp_path / "cache").is_cached("NC_TEST.1")
    with pytest.raises(RuntimeError, match="could not download"):
        fetch_genbank("NC_X.1", tmp_path / "c2", opener=lambda u, t: (_ for _ in ()).throw(OSError("no route")))
    with pytest.raises(RuntimeError, match="did not return a GenBank"):
        fetch_genbank("NC_X.1", tmp_path / "c2", opener=lambda u, t: b"<html>error</html>")
    with pytest.raises(RuntimeError, match="larger than"):
        fetch_genbank("NC_X.1", tmp_path / "c2", opener=lambda u, t: b"x" * 50, max_bytes=10)
    assert not list((tmp_path / "c2").glob("*.gb")) if (tmp_path / "c2").exists() else True


def test_window_never_fetches_automatically_and_fetch_updates_track(app, tmp_path, monkeypatch):
    import urllib.request
    calls = []
    monkeypatch.setattr(urllib.request, "urlopen", lambda *a, **k: calls.append(a) or (_ for _ in ()).throw(OSError("x")))
    genome, pls, prov = open_provider(tmp_path, with_strand=True, n=200, annotations=False)
    cache = tmp_path / "annot_cache"
    prov.annotations = GenBankCacheProvider(cache)
    w = make_window(app, prov, tmp_path)
    w.canvas.set_view(0, 20000)
    w.canvas.render_png(str(tmp_path / "noann.png"))
    pump(app, 0.3)
    assert not calls                                            # opening / painting never touches the network
    info = w.annotation_fetch_info("efetch")
    assert info["accession"] == ACC and info["url"].startswith("https://eutils.ncbi.nlm.nih.gov") and info["estimated_bytes"]
    assert not prov.annotations.is_cached(ACC)
    # explicit click path (worker; injected opener): download, cache and re-read
    wk = w.start_annotation_fetch(ACC, "efetch", opener=lambda u, t: _gb_text(ACC).encode())
    assert pump(app, until=lambda: prov.annotations.is_cached(ACC) and not wk.isRunning())
    pump(app, 0.2)
    assert w.last_fetch_error is None
    feats = prov.features(ACC, 0, 1000)
    assert any(f.feature_type == "CDS" and f.gene_name == "g1" for f in feats)
    # failure is reported, not raised
    wk2 = w.start_annotation_fetch("OTHER.1", "efetch", opener=lambda u, t: (_ for _ in ()).throw(OSError("offline")))
    assert pump(app, until=lambda: w.last_fetch_error is not None)
    assert "offline" in w.last_fetch_error
    wk2.wait(2000)
    w.close()


def test_flyguide_command_and_availability():
    cmd = annot_mod.flyguide_fetch_command(["NC_1.1"], "/c", "/o", annot_mod.FLYGUIDE_SCRIPT.parent)
    assert cmd[1].endswith("extract_barcode_loci.py") and "--accessions" in cmd and "--cache-dir" in cmd
    assert isinstance(annot_mod.flyguide_available(), bool)


# -------------------------------------------------------------------------------------------------- misc
def test_large_view_label_constant():
    assert LARGE_VIEW_LABEL == "Large view alignment"
