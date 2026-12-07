"""1.1.1: the GUI cache is built by default, has a master opt-out ([export] gui_cache), a failure to build it never
fails anything, and the viewer shows a dismissible hint when a file has no cache (offscreen)."""
from __future__ import annotations

import os
import sqlite3
import tomllib
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from fillet import gui_cache as gc
from fillet.viewer_sqlite import write_viewer_sqlite

from test_w59_gui_cache_assembly import _dataset, _tax


def _write(path, **kw):
    reads, summaries = _dataset()
    write_viewer_sqlite(path, _tax(), reads, summaries, **kw)
    return str(path)


def _bare(path):
    return _write(path, gui_cache_assembly=False, gui_cache_topn=False, gui_cache_damage=False,
                  gui_cache_coverage=False)


def _tables(p):
    con = sqlite3.connect(str(p))
    try:
        return {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    finally:
        con.close()


def _data_rows(p):
    con = sqlite3.connect(str(p))
    try:
        return (con.execute("SELECT * FROM taxon ORDER BY 1,2").fetchall(),
                con.execute("SELECT COUNT(*) FROM read_assignment").fetchone())
    finally:
        con.close()


# -- config / defaults ----------------------------------------------------------------

def test_default_config_master_switch_is_on():
    import fillet
    cfg = tomllib.loads((Path(fillet.__file__).parent / "data" / "default_config.toml").read_text(encoding="utf-8"))
    assert cfg["export"]["gui_cache"] is True
    assert gc.export_cache_names(cfg["export"]) == ["assembly", "topn", "damage", "coverage"]


def test_export_cache_names_opt_out():
    assert gc.export_cache_names({}) == list(gc.DEFAULT_EXPORT_CACHES)
    assert gc.export_cache_names(None) == list(gc.DEFAULT_EXPORT_CACHES)
    assert gc.export_cache_names({"gui_cache": False}) == []
    assert gc.export_cache_names({"gui_cache": False, "gui_cache_topn": True}) == []
    assert gc.export_cache_names({"gui_cache_damage": False}) == ["assembly", "topn", "coverage"]


# -- default-on at write time ----------------------------------------------------------

def test_default_write_has_the_cache(tmp_path):
    p = _write(tmp_path / "d.fillet")
    assert gc.missing_caches(p) == []
    assert gc.has_gui_cache(p)


def test_bare_write_has_no_cache_and_ensure_builds_it(tmp_path):
    p = _bare(tmp_path / "b.fillet")
    assert not gc.has_gui_cache(p)
    assert set(gc.missing_caches(p)) == set(gc.DEFAULT_EXPORT_CACHES)
    before = _data_rows(p)
    gc.ensure_gui_cache(p, warn=lambda m: pytest.fail(m))
    assert gc.missing_caches(p) == []
    assert Path(str(p) + gc.SIDECAR_SUFFIX).exists()
    assert _data_rows(p) == before            # additive: classification output untouched


def test_cache_is_additive_to_classification_output(tmp_path):
    a = _write(tmp_path / "on.fillet")
    b = _bare(tmp_path / "off.fillet")
    assert _data_rows(a) == _data_rows(b)


def test_ensure_is_noop_when_present(tmp_path):
    p = _write(tmp_path / "n.fillet")
    assert gc.ensure_gui_cache(p) == []


# -- failure tolerance --------------------------------------------------------------------

def test_ensure_never_raises_on_missing_or_garbage_file(tmp_path):
    msgs = []
    assert gc.ensure_gui_cache(tmp_path / "nope.fillet", warn=msgs.append) is not None
    g = tmp_path / "garbage.fillet"
    g.write_bytes(b"not a database" * 100)
    gc.ensure_gui_cache(g, warn=msgs.append)
    assert msgs                                  # warned, did not raise


def test_ensure_warns_when_builder_raises(tmp_path, monkeypatch):
    p = _bare(tmp_path / "f.fillet")

    def boom(*a, **k):
        raise RuntimeError("disk on fire")

    monkeypatch.setattr(gc, "build_caches", boom)
    msgs = []
    assert gc.ensure_gui_cache(p, warn=msgs.append) == []
    assert msgs and "disk on fire" in msgs[0] and "add-gui-cache" in msgs[0]


def test_writer_failure_is_tolerated(tmp_path, monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("cache exploded")

    monkeypatch.setattr(gc, "build_gui_caches_from_assignments", boom)
    p = _write(tmp_path / "w.fillet")            # must not raise
    assert "taxon" in _tables(p)


# -- the hint (offscreen) -----------------------------------------------------------------

@pytest.fixture(scope="module")
def qapp():
    from qtpy.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _wait(qapp, cond, ms=15000):
    import time
    t0 = time.time()
    while not cond() and time.time() - t0 < ms / 1000:
        qapp.processEvents()
        time.sleep(0.01)
    return cond()


def test_hint_shown_for_file_without_cache_and_dismissible(qapp, tmp_path):
    from fillet.gui.gui_cache_hint import GuiCacheHint
    p = _bare(tmp_path / "h.fillet")
    h = GuiCacheHint()
    h.set_file(p)
    assert _wait(qapp, lambda: not h.isHidden())
    assert "add-gui-cache" in h._label.toolTip()
    assert not h._build_btn.isHidden()           # directory is writable
    h._dismiss_btn.click()
    assert h.isHidden()
    h.set_file(p)                                # dismissed for this file in this session
    qapp.processEvents()
    assert h.isHidden()


def test_hint_not_shown_when_cache_present(qapp, tmp_path):
    from fillet.gui.gui_cache_hint import GuiCacheHint
    p = _write(tmp_path / "ok.fillet")
    h = GuiCacheHint()
    h.set_file(p)
    import time
    t0 = time.time()
    while h._probe is not None and time.time() - t0 < 10:
        qapp.processEvents()
        time.sleep(0.01)
    qapp.processEvents()
    assert h.isHidden()


def test_hint_read_only_dir_shows_command_only(qapp, tmp_path, monkeypatch):
    from fillet.gui import gui_cache_hint as gh
    p = _bare(tmp_path / "ro.fillet")
    monkeypatch.setattr(gh, "can_build_sidecar", lambda path: False)
    h = gh.GuiCacheHint()
    h.show_missing(p)
    assert not h.isHidden()
    assert h._build_btn.isHidden()
    assert "fillet add-gui-cache" in h._label.text()


def test_hint_build_button_builds_in_background(qapp, tmp_path):
    from fillet.gui.gui_cache_hint import GuiCacheHint
    p = _bare(tmp_path / "bb.fillet")
    h = GuiCacheHint()
    h.set_file(p)
    assert _wait(qapp, lambda: not h.isHidden())
    built = []
    h.cache_built.connect(built.append)
    h._build_btn.click()
    assert _wait(qapp, lambda: bool(built))
    assert gc.has_gui_cache(p)
    assert h._build_btn.isHidden()


def test_hint_ignores_non_sqlite_files(qapp, tmp_path):
    from fillet.gui.gui_cache_hint import GuiCacheHint
    z = tmp_path / "z.fillet"
    z.write_bytes(b"PK\x03\x04" + b"0" * 100)
    h = GuiCacheHint()
    h.set_file(str(z))
    import time
    t0 = time.time()
    while h._probe is not None and time.time() - t0 < 10:
        qapp.processEvents()
        time.sleep(0.01)
    qapp.processEvents()
    assert h.isHidden()
