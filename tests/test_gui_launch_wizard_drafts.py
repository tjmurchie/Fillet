"""Draft autosave and recovery in the real wizard window (offscreen)."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard import draft_dialogs  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.wizard import drafts  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

ID = KEY_TO_ID


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


@pytest.fixture
def make_window():
    made = []

    def build(state=None, **kw):
        win = FilletLaunchWizard(state or WizardState(workflow="batch", name="demo"), validate_fn=_no_validation, **kw)
        win.resize(1280, 800)
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def _edit(win, name="edited"):
    win.state.name = name
    win._on_state_changed("x")


def _stale_draft(name="old run", sheet=True, fossil=False, page="samples"):
    """A draft left by a window that went away: written, then marked closed with unsaved changes."""
    s = drafts.DraftSession()
    st = WizardState(workflow="batch", name=name)
    sh = Sheet(columns=["sample_id", "site_name"], rows=[["S1", "Cave"], ["S2", "Cave"]], edited=True) if sheet else None
    fo = Sheet(columns=["taxon", "site_name"], rows=[["Bison", "*"]], edited=True) if fossil else None
    drafts.write_state(s, st, sheet=sh, fossil=fo, page_key=page)
    s.close(clean=False)
    return s


def test_no_dialog_without_drafts(make_window):
    win = make_window()
    assert win.offer_recovery() is None


def test_dialog_appears_only_for_stale_drafts(make_window, monkeypatch):
    shown = []
    monkeypatch.setattr(draft_dialogs.RecoverDialog, "exec", lambda self: shown.append([i.name for i in self.infos]) or 0)
    live = drafts.DraftSession()
    drafts.write_state(live, WizardState(workflow="batch", name="live one"), page_key="mode")     # lease of this process: live
    win = make_window()
    assert win.offer_recovery() is None and shown == []
    _stale_draft("crashed one")
    win.offer_recovery()
    assert shown == [["crashed one"]]


def test_recover_restores_state_sheet_fossil_and_page(make_window):
    _stale_draft("old run", fossil=True, page="samples")
    win = make_window()
    info = drafts.recoverable()[0]
    assert win.recover_draft(info) is True
    assert win.state.name == "old run"
    assert win.sheet is not None and win.sheet.rows == [["S1", "Cave"], ["S2", "Cave"]]
    assert win.currentId() == ID["samples"]
    fossil = win.pages[ID["fossil"]].unsaved_sheet()
    assert fossil is not None and fossil.rows == [["Bison", "*"]]
    assert win.is_dirty()
    win.flush_drafts()
    assert drafts.recoverable() == []                 # the draft belongs to this live window now


def test_recovery_dialog_buttons(make_window, monkeypatch):
    _stale_draft("one")
    _stale_draft("two")
    win = make_window()
    monkeypatch.setattr(draft_dialogs.RecoverDialog, "exec", lambda self: self.recover() or 0)
    assert win.offer_recovery() == "recover"
    assert win.state.name in ("one", "two")


def test_discard_deletes_and_keep_defers(make_window, monkeypatch):
    _stale_draft("gone")
    _stale_draft("later")
    infos = {i.name: i for i in drafts.recoverable()}
    dlg = draft_dialogs.RecoverDialog(list(infos.values()), lambda k: k)
    dlg.table.selectRow([i.name for i in dlg.infos].index("gone"))
    asked = []
    B = draft_dialogs.QMessageBox.StandardButton
    monkeypatch.setattr(draft_dialogs.QMessageBox, "question", lambda *a, **k: asked.append(a[2]) or B.No)
    dlg.discard()                                                    # refused: nothing is deleted
    assert asked and "cannot be recovered" in asked[0] and infos["gone"].path.exists() and dlg.discarded == []
    monkeypatch.setattr(draft_dialogs.QMessageBox, "question", lambda *a, **k: B.Yes)
    dlg.discard()
    root = drafts.drafts_root()
    assert not (root / infos["gone"].session_id).exists()            # really deleted ...
    assert not (root / "_discarded").exists()                        # ... not moved anywhere
    assert [p.name for p in root.rglob(drafts.PROFILE) if p.parent.name == infos["gone"].session_id] == []
    dlg2 = draft_dialogs.RecoverDialog(drafts.recoverable(), lambda k: k)
    dlg2.keep()
    assert drafts.recoverable() == []
    assert [i.name for i in drafts.list_sessions()] == ["later"]


def test_delete_failure_keeps_the_row_and_warns(monkeypatch):
    _stale_draft("stuck")
    info = drafts.recoverable()[0]
    dlg = draft_dialogs.RecoverDialog([info], lambda k: k)
    dlg.table.selectRow(0)
    B = draft_dialogs.QMessageBox.StandardButton
    monkeypatch.setattr(draft_dialogs.QMessageBox, "question", lambda *a, **k: B.Yes)

    def refuse(i, *a, **k):
        raise ValueError("in use")

    monkeypatch.setattr(drafts, "discard", refuse)
    warned = []
    monkeypatch.setattr(dlg, "warn", lambda text: warned.append(text))
    dlg.discard()
    assert warned and "in use" in warned[0]
    assert dlg.infos == [info] and dlg.discarded == [] and info.path.exists()


def test_gui_delete_passes_drafts_root_and_own_ids(monkeypatch):
    _stale_draft("guarded")
    info = drafts.recoverable()[0]
    dlg = draft_dialogs.RecoverDialog([info], lambda k: k, protect_ids=("mine",))
    dlg.table.selectRow(0)
    B = draft_dialogs.QMessageBox.StandardButton
    monkeypatch.setattr(draft_dialogs.QMessageBox, "question", lambda *a, **k: B.Yes)
    seen = {}

    def spy(i, root=None, protect=()):
        seen.update(root=root, protect=tuple(protect))

    monkeypatch.setattr(drafts, "discard", spy)
    dlg.discard()
    assert seen == {"root": drafts.drafts_root(), "protect": ("mine",)}


def test_gui_delete_refuses_a_folder_outside_the_drafts_root(tmp_path, monkeypatch):
    _stale_draft("inside")
    info = drafts.recoverable()[0]
    outside = tmp_path / "elsewhere"
    outside.mkdir()
    (outside / drafts.MANIFEST).write_text("{}")
    bad = drafts.DraftInfo(**{**info.__dict__, "path": outside, "session_id": "outside"})
    dlg = draft_dialogs.RecoverDialog([bad], lambda k: k)
    dlg.table.selectRow(0)
    B = draft_dialogs.QMessageBox.StandardButton
    monkeypatch.setattr(draft_dialogs.QMessageBox, "question", lambda *a, **k: B.Yes)
    warned = []
    monkeypatch.setattr(dlg, "warn", lambda text: warned.append(text))
    dlg.discard()
    assert warned and "outside the drafts folder" in warned[0]
    assert outside.exists() and (outside / drafts.MANIFEST).exists() and dlg.discarded == []


def test_gui_delete_refuses_the_open_windows_own_draft(make_window, monkeypatch):
    win = make_window()
    session = win._ensure_draft_session()
    drafts.write_state(session, win.state, page_key="mode")
    own = win._own_draft_ids()
    assert own == (session.session_id,)
    infos = [drafts.info_for(session.dir)]
    assert infos[0] is not None
    dialogs = []
    monkeypatch.setattr(win, "_exec_dialog", lambda d: dialogs.append(d) or 0)
    win._run_recover_dialog(infos)
    dlg = dialogs[0]
    assert dlg.protect_ids == own                                    # the window hands its own ids to the dialog
    dlg.table.selectRow(0)
    B = draft_dialogs.QMessageBox.StandardButton
    monkeypatch.setattr(draft_dialogs.QMessageBox, "question", lambda *a, **k: B.Yes)
    monkeypatch.setattr(dlg, "warn", lambda text: None)
    dlg.discard()
    assert infos[0].path.exists() and dlg.discarded == []


def test_open_preview_shows_path_and_text():
    _stale_draft("peek")
    dlg = draft_dialogs.RecoverDialog(drafts.recoverable(), lambda k: k)
    pv = dlg.open_preview()
    assert pv is not None and "peek" in pv.text.toPlainText() and str(drafts.recoverable()[0].path) in pv.path_label.text()
    assert pv.text.isReadOnly()


def test_autosave_on_page_change(make_window):
    win = make_window()
    _edit(win)
    win.restart()
    win.jump_to(ID["samples"])
    win.flush_drafts()
    session = win.draft_session()
    assert session is not None
    m = session.manifest()
    assert m["run_name"] == "edited" and m["state"] == drafts.OPEN
    assert win.draft_saved_at and "Draft saved" in win.stepper.draft_label.text()
    assert (session.dir / drafts.PROFILE).is_file()


def test_no_draft_for_an_untouched_window(make_window):
    win = make_window()
    win.restart()
    win.jump_to(ID["samples"])
    win.flush_drafts()
    assert win.draft_session() is None
    assert drafts.list_sessions(include_clean=True, include_live=True) == []


def test_timer_autosave_after_edit(make_window):
    win = make_window()
    _edit(win)
    assert win._draft_timer.isActive()
    win.autosave_draft("auto", wait=True)
    assert win.draft_session().manifest()["run_name"] == "edited"


def test_close_with_unsaved_changes_keeps_the_draft(make_window):
    win = make_window()
    _edit(win, "unsaved one")
    win.close_forced()
    infos = drafts.recoverable()
    assert [i.name for i in infos] == ["unsaved one"] and infos[0].status_text == "closed with unsaved changes"


def test_clean_close_after_save_is_not_offered(make_window, tmp_path):
    win = make_window()
    _edit(win, "saved one")
    assert win.save_to(str(tmp_path)) is not None
    win.close_forced()
    assert drafts.recoverable() == []
    assert [i.name for i in drafts.list_sessions(include_clean=True)] == ["saved one"]


def test_history_restores_an_earlier_version(make_window):
    win = make_window()
    _edit(win, "first")
    win.autosave_draft("auto", wait=True)
    _edit(win, "second")
    win.autosave_draft("auto", wait=True)
    snaps = win.draft_session().snapshots()
    assert len(snaps) == 2
    assert win.restore_snapshot(snaps[0].name) is True
    assert win.state.name == "first"
    kinds = [s.kind for s in win.draft_session().snapshots()]
    assert "restore" in kinds                          # the state before the restore was kept


def test_menu_has_draft_entries(make_window):
    win = make_window()
    win._fill_recent_menu()
    texts = [a.text() for a in win._recent_menu.actions()]
    assert "Recover a draft..." in texts and "Draft history..." in texts


def test_tests_never_use_a_real_drafts_dir():
    assert "wizard_drafts" in str(drafts.drafts_root()) and os.environ["FILLET_DRAFTS_DIR"] == str(drafts.drafts_root())
    assert not str(drafts.drafts_root()).startswith(os.path.expanduser("~/.config"))


def test_autosave_is_cheap(make_window):
    import time
    win = make_window()
    _edit(win)
    t = time.perf_counter()
    payload = drafts.prepare_state(win.state, sheet=win.sheet, fossil=None, page_key="mode")
    assert payload is not None
    assert time.perf_counter() - t < 0.25
