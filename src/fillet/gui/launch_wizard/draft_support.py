"""Draft autosave and recovery for the wizard window (the window class mixes this in).

The window decides *when* (every step change, a few seconds after an edit, on Save, on close); this module decides
*what is written and how*, using :mod:`fillet.wizard.drafts` (Qt-free). Files are written on one worker thread, in order;
the GUI thread only builds the text (a copy of the state), so an autosave never makes the window wait on the disk.

The window must define ``draftWritten = Signal(str, bool)`` and call :meth:`_init_drafts` once from ``__init__``.
"""
from __future__ import annotations

import logging
from concurrent.futures import Future, ThreadPoolExecutor
from typing import Any, Callable, List, Optional

from qtpy.QtCore import QTimer
from qtpy.QtWidgets import QApplication, QMessageBox

from fillet.wizard import drafts

log = logging.getLogger("fillet.gui.launch_wizard")

DRAFT_DELAY_MS = 5000               # quiet time after an edit before it is saved
HEARTBEAT_MS = 20000                # how often a window with a draft tells others it is still open


class DraftMixin:
    """Methods of the window that deal with drafts."""

    # ------------------------------------------------------------------ set-up

    def _init_drafts(self) -> None:
        self._draft_session: Optional[drafts.DraftSession] = None
        self._draft_executor: Optional[ThreadPoolExecutor] = None
        self._draft_futures: List[Future] = []
        self._draft_finished = False
        self._draft_hold = 0                            # > 0 while the state is being replaced: nothing is drafted
        self._draft_keep = False                        # True: replacing the state continues the same draft session
        self.draft_saved_at = ""                        # 'HH:MM' of the last draft written, '' before the first
        self._draft_timer = QTimer(self)
        self._draft_timer.setSingleShot(True)
        self._draft_timer.setInterval(DRAFT_DELAY_MS)
        self._draft_timer.timeout.connect(lambda: self.autosave_draft("auto"))
        self._draft_beat = QTimer(self)
        self._draft_beat.setInterval(HEARTBEAT_MS)
        self._draft_beat.timeout.connect(self._draft_heartbeat)
        self.draftWritten.connect(self._on_draft_written)

    def draft_session(self) -> Optional["drafts.DraftSession"]:
        """This window's draft session, or None until something was drafted."""
        return self._draft_session

    def _ensure_draft_session(self) -> "drafts.DraftSession":
        if self._draft_session is None:
            self._draft_session = drafts.DraftSession()
        if not self._draft_beat.isActive():
            self._draft_beat.start()
        return self._draft_session

    def _submit_draft(self, job: Callable[[], Any]) -> Future:
        if self._draft_executor is None:
            self._draft_executor = ThreadPoolExecutor(max_workers=1, thread_name_prefix="fillet-drafts")
        self._draft_futures = [f for f in self._draft_futures if not f.done()]
        future = self._draft_executor.submit(job)
        self._draft_futures.append(future)
        return future

    def flush_drafts(self, timeout: float = 30.0) -> None:
        """Wait until every queued draft write has finished (close, restore and tests)."""
        for future in list(self._draft_futures):
            try:
                future.result(timeout=timeout)
            except Exception:       # noqa: BLE001 - reported through draftWritten
                pass
        self._draft_futures = []
        app = QApplication.instance()
        if app is not None:
            app.processEvents()

    # ------------------------------------------------------------------ what there is to save

    def _fossil_sheet(self) -> Any:
        pid = self.page_id_for("fossil")
        page = self.pages.get(pid) if pid is not None else None
        getter = getattr(page, "unsaved_sheet", None)
        return getter() if callable(getter) else None

    def draft_unsaved(self) -> bool:
        """True when closing now would lose work: unsaved settings or an unsaved fossil table."""
        return bool(self._dirty or self._fossil_sheet() is not None)

    def _current_page_key(self) -> str:
        page = self.current_page() if self.currentId() in self.pages else None
        return page.PAGE_KEY if page is not None else ""

    # ------------------------------------------------------------------ writing

    def schedule_draft(self) -> None:
        """Save a draft once the state has been quiet for ``DRAFT_DELAY_MS`` (each new change restarts the wait)."""
        if not self._draft_finished and self.draft_unsaved():
            self._draft_timer.start()

    def autosave_draft(self, kind: str = "auto", *, wait: bool = False) -> bool:
        """Write a draft of the run as it stands. Nothing is written while the run has no changes (kinds ``save`` and
        ``restore`` always write), while a set-up flow is showing, or after the window finished. Returns True when queued."""
        self._draft_timer.stop()
        if self._draft_finished or self._subflow is not None or self._draft_hold:
            return False
        if kind not in ("save", "restore") and not self.draft_unsaved():
            return False
        payload = drafts.prepare_state(self.state, sheet=self.sheet, fossil=self._fossil_sheet(),
                                       page_key=self._current_page_key(), kind=kind)
        if payload is None:
            return False
        session = self._ensure_draft_session()
        from .workers import gui_emitter
        written = gui_emitter(self, "draftWritten")      # the worker never touches the window itself

        def job() -> None:
            try:
                session.write(payload.pop("profile_text"), **payload)
                written(session.last_saved or "", True)
            except Exception:       # noqa: BLE001 - a draft problem must never stop the wizard
                log.exception("could not write the draft")
                written("", False)

        future = self._submit_draft(job)
        if wait:
            self.flush_drafts()
        return future is not None

    def _draft_page_changed(self) -> None:
        if self.draft_unsaved():
            self.autosave_draft("page")

    def _draft_heartbeat(self) -> None:
        session = self._draft_session
        if session is not None and session.last_saved and not self._draft_finished:
            self._submit_draft(lambda: _quiet(session.heartbeat))

    def _on_draft_written(self, stamp: str, ok: bool) -> None:
        if not ok:
            self.stepper.set_draft_text("Draft could not be saved")
            return
        self.draft_saved_at = stamp[11:16] if len(stamp) >= 16 else ""
        self.stepper.set_draft_text("Draft saved %s" % self.draft_saved_at if self.draft_saved_at else "")

    def finish_drafts(self) -> None:
        """The window is closing: write the last draft, then mark the draft closed cleanly (nothing unsaved) or closed with
        unsaved changes (it stays recoverable). A window that never drafted anything leaves nothing behind."""
        if self._draft_finished:
            return
        unsaved = self.draft_unsaved()
        if unsaved and self._subflow is None:
            self.autosave_draft("auto", wait=True)
        self._draft_finished = True
        self._draft_timer.stop()
        self._draft_beat.stop()
        self.flush_drafts()
        session = self._draft_session
        if session is not None:
            _quiet(lambda: session.close(clean=not unsaved))
        if self._draft_executor is not None:
            self._draft_executor.shutdown(wait=True)
            self._draft_executor = None

    def _end_draft_session(self) -> None:
        """Close this window's own session (before another one is adopted) without ending the window."""
        self._draft_timer.stop()
        if self._draft_keep:
            return
        self.flush_drafts()
        session, self._draft_session = self._draft_session, None
        if session is not None:
            _quiet(lambda: session.close(clean=not self.draft_unsaved()))

    # ------------------------------------------------------------------ recovery

    def _own_draft_ids(self) -> tuple:
        return (self._draft_session.session_id,) if self._draft_session is not None else ()

    def _exec_dialog(self, dialog: Any) -> Any:
        return dialog.exec()

    def offer_recovery(self) -> Optional[str]:
        """Start-up question: list drafts of windows that were closed unexpectedly or with unsaved changes. Drafts of
        windows that are still open are not listed. Returns the chosen action (``recover``, ``keep``, ``discard``) or None
        when nothing was offered or the list was closed without a choice."""
        infos = drafts.recoverable(exclude=self._own_draft_ids())
        if not infos:
            return None
        return self._run_recover_dialog(infos)

    def recover_a_draft(self) -> Optional[str]:
        """Menu entry: every draft that is not open in another window, including ones set aside and saved ones."""
        infos = drafts.list_sessions(include_clean=True, exclude=self._own_draft_ids())
        if not infos:
            QMessageBox.information(self, "Recover a draft", "There are no drafts to recover.")
            return None
        return self._run_recover_dialog(infos)

    def _run_recover_dialog(self, infos: List[Any]) -> Optional[str]:
        from .draft_dialogs import RecoverDialog
        dialog = RecoverDialog(infos, self._title_of_key, self, protect_ids=self._own_draft_ids())
        self._recover_dialog = dialog
        self._exec_dialog(dialog)
        if dialog.action == "recover" and dialog.chosen is not None:
            self.recover_draft(dialog.chosen)
        return dialog.action

    def recover_draft(self, info: Any) -> bool:
        """Load a draft session into this window: settings, edited sample sheet and fossil table, and the step it was on."""
        data = drafts.read_session(info.path)
        if data is None:
            QMessageBox.warning(self, "Cannot recover", "The draft files in %s cannot be read." % info.path)
            return False
        if not self.ask_stop_run_for_new_state() or not self.confirm_discard():
            return False
        if not self._apply_draft(data, adopt=info):
            return False
        return True

    def _apply_draft(self, data: Any, *, adopt: Any = None) -> bool:
        from fillet.wizard.profile import ProfileError
        try:
            state, sheet, fossil = drafts.restore_state(data)
        except ProfileError as exc:
            QMessageBox.warning(self, "Cannot recover", str(exc))
            return False
        page_key = str(data.meta.get("page_key") or "")
        if adopt is not None:
            self._end_draft_session()
        self._draft_hold += 1
        self._draft_keep = adopt is None                # a restored version stays in the same session
        try:
            self.set_wizard_state(state, sheet)
            if adopt is not None:
                self._draft_session = drafts.adopt(adopt)
                self._draft_beat.start()
            target = self.page_id_for(page_key)
            if target is not None and target != self.currentId():
                self.jump_to(target)                    # stops early at a step that needs attention first
            pid = self.page_id_for("fossil")
            page = self.pages.get(pid) if pid is not None else None
            if fossil is not None and page is not None and hasattr(page, "restore_sheet"):
                page.restore_sheet(fossil)
            self._dirty = True                          # recovered work is not in any saved file
            self._update_title()
            self.invalidate_page_cache()
        finally:
            self._draft_keep = False
            self._draft_hold -= 1
        self.autosave_draft("recover" if adopt is not None else "restore")
        return True

    def show_draft_history(self) -> Optional[str]:
        """Menu entry: earlier versions of this window's draft; choosing one restores it as unsaved changes."""
        session = self._draft_session
        snaps = session.snapshots() if session is not None else []
        if not snaps:
            QMessageBox.information(self, "Draft history", "No draft has been saved in this window yet.")
            return None
        from .draft_dialogs import HistoryDialog
        dialog = HistoryDialog(snaps, self._title_of_key, self)
        self._history_dialog = dialog
        self._exec_dialog(dialog)
        if dialog.chosen is not None:
            self.restore_snapshot(dialog.chosen.name)
            return dialog.chosen.name
        return None

    def restore_snapshot(self, name: str) -> bool:
        """Replace the current settings with the draft version *name*; the current state is kept as a snapshot first."""
        session = self._draft_session
        data = session.read_snapshot(name) if session is not None else None
        if data is None:
            QMessageBox.warning(self, "Cannot restore", "That version of the draft cannot be read.")
            return False
        if not self.ask_stop_run_for_new_state():
            return False
        self.autosave_draft("restore", wait=True)
        return self._apply_draft(data)

    def _add_draft_actions(self, menu: Any) -> None:
        menu.addSeparator()
        menu.addAction("Recover a draft...", self.recover_a_draft).setToolTip(
            "Open a draft saved automatically by an earlier window.")
        menu.addAction("Draft history...", self.show_draft_history).setToolTip(
            "Go back to an earlier saved version of the run you are working on.")


def _quiet(fn: Callable[[], Any]) -> None:
    try:
        fn()
    except Exception:       # noqa: BLE001
        log.exception("draft housekeeping failed")
