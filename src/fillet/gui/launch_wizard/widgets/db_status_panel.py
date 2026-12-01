"""The "Databases set up on this machine" panel: one row for each of NCBI nt, NCBI taxonomy and the KrakenUniq screening
database, with its state, folder, dates and build facts.

The checks (:mod:`fillet.wizard.dbstatus`) only stat files and read small manifests; they run on a
:class:`~..workers.TaskRunner` so the page never waits for a slow drive. A row that is missing or invalid has a
"Set up..." button that opens the set-up-databases flow of the window. When all three are valid the panel says so in a
prominent line and offers "Create a new or updated database..." as a secondary action.
"""
from __future__ import annotations

import time
from typing import Any, Callable, Dict, List, Optional

from qtpy.QtCore import QSize, Qt, QTimer, Signal
from qtpy.QtGui import QPainter
from qtpy.QtWidgets import QFrame, QGroupBox, QHBoxLayout, QLabel, QPushButton, QSizePolicy, QVBoxLayout, QWidget

from fillet.wizard import dbstatus

from ..style import GLYPH_ERROR, GLYPH_OK, GLYPH_WARNING, SPACE_M, SPACE_S, repolish
from ..workers import TaskRunner

STALE_S = 60.0
READY_TEXT = "Your databases are already set up"
CHECKING_TEXT = "Checking databases..."
_GLYPH = {dbstatus.VALID: (GLYPH_OK, "ok"), dbstatus.UNREADABLE: (GLYPH_WARNING, "warn"),
          dbstatus.MISSING: (GLYPH_ERROR, "error"), dbstatus.INVALID: (GLYPH_ERROR, "error")}
_STATE_WORD = {dbstatus.VALID: "ready", dbstatus.UNREADABLE: "could not be read", dbstatus.MISSING: "not set up",
               dbstatus.INVALID: "not a valid database"}

ROW_TIPS = {
    "nt": ("The NCBI nt BLAST database Fillet aligns against. The snapshot date is the date of the NCBI data in the "
           "folder. The size counts the top-level files only."),
    "taxonomy": dbstatus.TAXONOMY_TIP,
    "kraken": ("The KrakenUniq screening database the first screening step reads. The facts shown come from its build "
               "manifest; the database files themselves are not read."),
}
SETUP_TIP = "Open the set-up flow to download or build this database. Nothing starts until you confirm there."
REFRESH_TIP = "Check the three databases again. This only looks at file dates and small manifest files."
NEW_TIP = "Open the set-up flow to build a new or updated set of databases. Your current databases stay where they are."


def _label(text: str = "", role: str = "") -> QLabel:
    lab = QLabel(text)
    lab.setWordWrap(True)
    lab.setTextFormat(Qt.TextFormat.PlainText)
    if role:
        lab.setProperty("role", role)
    return lab


class _ElidedLabel(QLabel):
    """A one-line label that shortens a long text in the middle ("/mnt/.../2026-06-11") instead of widening the page.

    A long folder path has no spaces, so word wrap cannot break it and the label's minimum width grew with the path: with
    the help panel open the page then scrolled sideways. ``text()`` still returns the full text and the tooltip adds it.
    """

    def __init__(self, text: str = "") -> None:
        super().__init__(text)
        self.setWordWrap(False)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.setMinimumWidth(0)

    def minimumSizeHint(self) -> "QSize":
        return QSize(0, super().minimumSizeHint().height())

    def paintEvent(self, event: Any) -> None:  # noqa: N802 (Qt naming)
        painter = QPainter(self)
        shown = self.fontMetrics().elidedText(self.text(), Qt.TextElideMode.ElideMiddle, max(0, self.width()))
        painter.setPen(self.palette().color(self.foregroundRole()))
        painter.drawText(self.rect(), int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter), shown)
        painter.end()


class _Row(QFrame):
    def __init__(self, part: str, owner: "DbStatusPanel") -> None:
        super().__init__()
        self.part = part
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(SPACE_M)
        self.glyph = _label("", "dim")
        self.glyph.setFixedWidth(22)
        self.glyph.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignHCenter)
        lay.addWidget(self.glyph, 0, Qt.AlignmentFlag.AlignTop)
        col = QVBoxLayout()
        col.setSpacing(2)
        self.title = _label("<b>%s</b>" % dbstatus.PART_TITLES[part])
        self.title.setTextFormat(Qt.TextFormat.RichText)
        self.path = _ElidedLabel("")
        self.path.setTextFormat(Qt.TextFormat.PlainText)
        self.path.setProperty("role", "dim")
        self.path.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.details = _label("")
        self.details.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        for w in (self.title, self.path, self.details):
            col.addWidget(w)
            w.setToolTip(ROW_TIPS[part])
        lay.addLayout(col, 1)
        self.setup_button = QPushButton("Set up...")
        self.setup_button.setAutoDefault(False)
        self.setup_button.setToolTip(SETUP_TIP)
        self.setup_button.setAccessibleName("Set up %s" % dbstatus.PART_TITLES[part])
        self.setup_button.clicked.connect(lambda _checked=False: owner.request_setup())
        lay.addWidget(self.setup_button, 0, Qt.AlignmentFlag.AlignTop)
        self.setToolTip(ROW_TIPS[part])
        self.setObjectName("dbStatusRow_" + part)
        self.show_checking()

    def show_checking(self) -> None:
        self.glyph.setText("")
        self.path.setText("")
        self.details.setText(CHECKING_TEXT)
        self.setup_button.setVisible(False)

    def show_status(self, st: "dbstatus.PartStatus") -> None:
        glyph, role = _GLYPH.get(st.state, (GLYPH_WARNING, "warn"))
        self.glyph.setText(glyph)
        self.glyph.setProperty("role", role)
        repolish(self.glyph)
        head = dbstatus.headline(st)
        self.title.setText("<b>%s</b>  %s" % (dbstatus.PART_TITLES[st.part], ("- " + head) if head else "- " + _STATE_WORD.get(st.state, "")))
        self.path.setText(st.path or "no folder set")
        self.path.setToolTip("%s\n\n%s" % (st.path, ROW_TIPS[st.part]) if st.path else ROW_TIPS[st.part])
        self.details.setText("\n".join(dbstatus.detail_lines(st)))
        self.details.setProperty("role", "warn" if st.state == dbstatus.UNREADABLE else "")
        repolish(self.details)
        self.setup_button.setVisible(st.state in (dbstatus.MISSING, dbstatus.INVALID))


RUN_MODE, SAVED_MODE = "run", "saved"
RUN_TITLE = "Databases this run uses"
SAVED_TITLE = "Databases saved on this machine"
MACHINE_TITLE = "Databases set up on this machine"
RUN_NOTE = "These are the folders chosen on this page for this run."
SAVED_NOTE = ("These are the folders saved on this machine (the per-user paths file, else the newest registered "
              "databases). A new run starts from them.")
POLL_MS = 20000
MODE_TIPS = {
    RUN_MODE: "Show the status of the folders chosen on this page for this run.",
    SAVED_MODE: "Show the status of the folders saved on this machine, which a new run starts from.",
}
COPY_TIP = "Put the saved folders into this run's fields. Fields for which nothing is saved are left alone."
USE_TIP = "Save this newer database as the one a new run starts from. Nothing else changes."
KEEP_TIP = "Keep the saved folder. This question is not asked again for this database."
DISMISS_TIP = "Hide this message. The build stays recorded in its state folder."


class DbStatusPanel(QGroupBox):
    """See the module docstring. ``status_fn`` (default :func:`dbstatus.check_all`) can be replaced in tests.

    ``run_paths_fn`` (a function returning ``{part: folder}`` for the run being edited) adds the choice between the
    databases of this run and the ones saved on this machine, and a button that copies the saved folders into the run.
    ``with_notices`` adds the messages about builds that finished and about registered databases that are newer than
    the saved folders; nothing is ever switched without the user choosing it."""

    setup_requested = Signal()           # the user asked to open the set-up-databases flow
    status_changed = Signal()            # a new status has been shown
    copy_saved_requested = Signal(object)    # {part: folder} saved on this machine
    notice_accepted = Signal(object)     # a dbstatus.Notice the user chose to use
    notices_changed = Signal()           # the notice list was rebuilt

    def __init__(self, parent: Optional[QWidget] = None, status_fn: Optional[Callable[[], Any]] = None,
                 run_paths_fn: Optional[Callable[[], Dict[str, str]]] = None, with_notices: bool = False,
                 notice_fn: Optional[Callable[[Dict[str, str]], Dict[str, Any]]] = None) -> None:
        super().__init__(MACHINE_TITLE if run_paths_fn is None else RUN_TITLE, parent)
        self.setObjectName("dbStatusPanel")
        self._status_fn = status_fn
        self._run_paths_fn = run_paths_fn
        self._with_notices = bool(with_notices)
        self._notice_fn = notice_fn or self._default_notices
        self._tasks = TaskRunner(self)
        self.mode = RUN_MODE if run_paths_fn is not None else SAVED_MODE
        self.status: Any = None
        self.checking = False
        self.setup_opened = 0
        self.notices: List[Any] = []
        self.markers: List[Dict[str, Any]] = []
        self.saved_paths: Dict[str, str] = {}
        self.differences: List[str] = []
        self._checked_at: Optional[float] = None
        self._running = False
        self._poll = QTimer(self)
        self._poll.setInterval(POLL_MS)
        self._poll.timeout.connect(self.refresh_notices)
        lay = QVBoxLayout(self)
        lay.setSpacing(SPACE_S)
        self.mode_row = QWidget()
        mrow = QHBoxLayout(self.mode_row)
        mrow.setContentsMargins(0, 0, 0, 0)
        mrow.setSpacing(SPACE_S)
        self.mode_buttons: Dict[str, QPushButton] = {}
        for key, text in ((RUN_MODE, "This run uses"), (SAVED_MODE, "Saved on this machine")):
            b = QPushButton(text)
            b.setCheckable(True)
            b.setAutoDefault(False)
            b.setToolTip(MODE_TIPS[key])
            b.setAccessibleName("Show databases: " + text)
            b.clicked.connect(lambda _checked=False, k=key: self.set_mode(k))
            self.mode_buttons[key] = b
            mrow.addWidget(b)
        mrow.addStretch(1)
        lay.addWidget(self.mode_row)
        self.mode_row.setVisible(run_paths_fn is not None)
        self.source_note = _label("", "dim")
        self.source_note.setAccessibleName("Which databases are shown")
        lay.addWidget(self.source_note)
        self.diff_label = _label("", "warn")
        self.diff_label.setAccessibleName("Saved and run databases differ")
        lay.addWidget(self.diff_label)
        self.copy_button = QPushButton("Copy saved to this run")
        self.copy_button.setAutoDefault(False)
        self.copy_button.setToolTip(COPY_TIP)
        self.copy_button.clicked.connect(lambda _checked=False: self.copy_saved_requested.emit(dict(self.saved_paths)))
        lay.addWidget(self.copy_button, 0, Qt.AlignmentFlag.AlignLeft)
        self.notice_box = QFrame()
        self.notice_box.setObjectName("dbNoticeBox")
        self.notice_lay = QVBoxLayout(self.notice_box)
        self.notice_lay.setContentsMargins(0, 0, 0, 0)
        self.notice_lay.setSpacing(SPACE_S)
        lay.addWidget(self.notice_box)
        self.notice_box.setVisible(False)
        self.summary = _label("", "dim")
        self.summary.setAccessibleName("Database status summary")
        lay.addWidget(self.summary)
        self.rows: Dict[str, _Row] = {}
        for part in dbstatus.PARTS:
            row = _Row(part, self)
            self.rows[part] = row
            lay.addWidget(row)
        self.pairing_label = _label("", "dim")
        self.pairing_label.setAccessibleName("Database pairing")
        self.pairing_label.setToolTip("Whether the NT folder and the taxonomy are the ones the screening database was built "
                                      "from, as recorded in its build manifest.")
        lay.addWidget(self.pairing_label)
        buttons = QHBoxLayout()
        buttons.setSpacing(SPACE_S)
        self.new_button = QPushButton("Create a new or updated database...")
        self.new_button.setAutoDefault(False)
        self.new_button.setFlat(True)
        self.new_button.setToolTip(NEW_TIP)
        self.new_button.clicked.connect(lambda _checked=False: self.request_setup())
        self.refresh_button = QPushButton("Refresh")
        self.refresh_button.setAutoDefault(False)
        self.refresh_button.setToolTip(REFRESH_TIP)
        self.refresh_button.clicked.connect(lambda _checked=False: self.refresh())
        buttons.addWidget(self.refresh_button)
        buttons.addWidget(self.new_button)
        buttons.addStretch(1)
        lay.addLayout(buttons)
        self.new_button.setVisible(False)
        self._sync_mode()
        self.diff_label.setVisible(False)
        self._show_checking()

    # ------------------------------------------------------------------ loading

    def _show_checking(self) -> None:
        self.checking = True
        self.summary.setText(CHECKING_TEXT)
        self.summary.setProperty("role", "dim")
        repolish(self.summary)
        for row in self.rows.values():
            row.show_checking()
        self.refresh_button.setEnabled(False)
        self.new_button.setVisible(False)

    def _run_paths(self) -> Optional[Dict[str, str]]:
        if self._run_paths_fn is None:
            return None
        try:
            return {p: str(v or "") for p, v in dict(self._run_paths_fn()).items()}
        except Exception:                       # noqa: BLE001 - a page problem must not break the panel
            return {}

    def _current_fn(self) -> Callable[[], Any]:
        if self._status_fn is not None:
            return self._status_fn
        paths = self._run_paths() if self.mode == RUN_MODE else None
        return lambda: dbstatus.check_all(paths)            # None means the folders saved on this machine

    def invalidate(self) -> None:
        """Make the next show check again (the run's folders changed while the panel was hidden)."""
        self._checked_at = None

    def set_mode(self, mode: str) -> None:
        """Show the databases of this run (``run``) or the ones saved on this machine (``saved``)."""
        if mode not in (RUN_MODE, SAVED_MODE) or (mode == RUN_MODE and self._run_paths_fn is None):
            return
        self.mode = mode
        self._sync_mode()
        self.refresh()

    def _sync_mode(self) -> None:
        run = self.mode == RUN_MODE and self._run_paths_fn is not None
        for key, b in self.mode_buttons.items():
            b.setChecked(key == self.mode)
        if self._run_paths_fn is not None:
            self.setTitle(RUN_TITLE if run else SAVED_TITLE)
            self.source_note.setText(RUN_NOTE if run else SAVED_NOTE)
        else:
            self.setTitle(MACHINE_TITLE)
            self.source_note.setText("")
        self.source_note.setVisible(self._run_paths_fn is not None)
        self.copy_button.setVisible(self._run_paths_fn is not None and not run and any(self.saved_paths.values()))

    def refresh(self) -> None:
        """Check the three databases on the worker and show the result."""
        self._sync_mode()
        self._show_checking()
        self._running = True
        self._tasks.submit("status", self._current_fn(), self._on_result)
        self.refresh_notices()

    # ------------------------------------------------------------------ notices (saved paths, registry, finished builds)

    @staticmethod
    def _default_notices(run_paths: Dict[str, str]) -> Dict[str, Any]:
        """Runs on the worker: read the paths file, the registry and the completion markers again, every time."""
        from fillet.wizard import completion
        saved = dbstatus.configured_paths()
        markers = completion.scan_markers()
        out: Dict[str, Any] = {"saved": saved, "markers": markers,
                               "notices": dbstatus.newer_than_saved(markers=markers),
                               "registry_diffs": dbstatus.saved_vs_registry_differences(), "run_diffs": []}
        for part in dbstatus.PARTS:
            mine, theirs = str(run_paths.get(part) or ""), str(saved.get(part) or "")
            if mine and theirs and dbstatus._norm(mine) != dbstatus._norm(theirs):
                out["run_diffs"].append("%s: this run uses %s; saved on this machine: %s" % (dbstatus.PART_TITLES[part], mine, theirs))
        return out

    def refresh_notices(self) -> None:
        if not self._with_notices:
            return
        run_paths = self._run_paths() or {}
        self._tasks.submit("notices", lambda: self._notice_fn(run_paths), self._on_notices)

    def _on_notices(self, result: Any, error: Optional[str]) -> None:
        if error is not None or not isinstance(result, dict):
            return
        self.notices = list(result.get("notices") or [])
        self.markers = list(result.get("markers") or [])
        self.saved_paths = dict(result.get("saved") or {})
        lines = list(result.get("run_diffs") or []) if self._run_paths_fn is not None else []
        lines += [t for t in result.get("registry_diffs") or [] if t not in lines]
        self.differences = lines
        self.diff_label.setText("\n".join(lines))
        self.diff_label.setVisible(bool(lines))
        self._sync_mode()
        self._rebuild_notices()
        self.notices_changed.emit()

    def _rebuild_notices(self) -> None:
        while self.notice_lay.count():
            item = self.notice_lay.takeAt(0)
            w = item.widget()
            if w is not None:
                w.setParent(None)
                w.deleteLater()
        for marker in self.markers:
            self.notice_lay.addWidget(self._marker_row(marker))
        for notice in self.notices:
            self.notice_lay.addWidget(self._notice_row(notice))
        self.notice_box.setVisible(bool(self.markers or self.notices))

    def _marker_row(self, marker: Dict[str, Any]) -> QFrame:
        from fillet.wizard import completion
        row = QFrame()
        row.setObjectName("dbMarkerRow")
        h = QHBoxLayout(row)
        h.setContentsMargins(0, 0, 0, 0)
        text = completion.marker_text(marker)
        if marker.get("paths_file"):
            text += ". Saved paths: %s" % marker["paths_file"]
        lab = _label(text, "ok" if marker.get("status") == "ok" else "warn")
        h.addWidget(lab, 1)
        b = QPushButton("Dismiss")
        b.setAutoDefault(False)
        b.setToolTip(DISMISS_TIP)
        b.setAccessibleName("Dismiss build message")
        b.clicked.connect(lambda _checked=False, m=marker: self._dismiss_marker(m))
        h.addWidget(b, 0, Qt.AlignmentFlag.AlignTop)
        return row

    def _notice_row(self, notice: Any) -> QFrame:
        row = QFrame()
        row.setObjectName("dbNoticeRow_" + notice.part)
        v = QVBoxLayout(row)
        v.setContentsMargins(0, 0, 0, 0)
        v.setSpacing(2)
        v.addWidget(_label(notice.text, "warn"))
        v.addWidget(_label(notice.detail, "dim"))
        h = QHBoxLayout()
        use = QPushButton("Use it")
        use.setAutoDefault(False)
        use.setToolTip(USE_TIP)
        use.setAccessibleName("Use the newer %s" % dbstatus.NOTICE_LABEL.get(notice.part, notice.part))
        use.clicked.connect(lambda _checked=False, n=notice: self._accept(n))
        keep = QPushButton("Keep my saved paths")
        keep.setAutoDefault(False)
        keep.setToolTip(KEEP_TIP)
        keep.setAccessibleName("Keep the saved %s path" % dbstatus.NOTICE_LABEL.get(notice.part, notice.part))
        keep.clicked.connect(lambda _checked=False, n=notice: self._decline(n))
        h.addWidget(use)
        h.addWidget(keep)
        h.addStretch(1)
        v.addLayout(h)
        return row

    def _accept(self, notice: Any) -> None:
        ok, _msg = dbstatus.accept_notice(notice)
        if ok:
            self.notice_accepted.emit(notice)
        self.refresh()

    def _decline(self, notice: Any) -> None:
        dbstatus.decline_notice(notice)
        self.refresh_notices()

    def _dismiss_marker(self, marker: Dict[str, Any]) -> None:
        from fillet.wizard import completion
        completion.mark_seen(marker)
        self.refresh_notices()

    def _on_result(self, result: Any, error: Optional[str]) -> None:
        if error is not None or result is None:
            result = dbstatus.DbStatus({p: dbstatus._unreadable(p, "", "could not be read (%s)" % (error or "no result"))
                                        for p in dbstatus.PARTS})
        self.set_status(result)

    # ------------------------------------------------------------------ display

    def set_status(self, status: Any) -> None:
        """Show *status* (a :class:`dbstatus.DbStatus`)."""
        self.status = status
        self.checking = False
        self._running = False
        self._checked_at = time.monotonic()
        self.refresh_button.setEnabled(True)
        for part, row in self.rows.items():
            if part in status.parts:
                row.show_status(status.parts[part])
        pairing = getattr(status, "pairing", None)
        lines = []
        if pairing is not None and pairing.nt != "no_kraken":        # without a screening database its own row says so
            lines = list(pairing.lines)
        self.pairing_label.setText("\n".join(lines))
        self.pairing_label.setProperty("role", "warn" if pairing is not None and pairing.any_not_paired else "dim")
        repolish(self.pairing_label)
        self.pairing_label.setVisible(bool(lines))
        if status.all_valid and pairing is not None and pairing.any_not_paired:
            self.summary.setText("The three databases are present, but they are not all from the same snapshot")
            self.summary.setProperty("role", "warn")
            font = self.summary.font()
            font.setBold(True)
            self.summary.setFont(font)
        elif status.all_valid:
            self.summary.setText(READY_TEXT)
            self.summary.setProperty("role", "ok")
            font = self.summary.font()
            font.setBold(True)
            font.setPointSizeF(font.pointSizeF() * 1.15 if font.pointSizeF() > 0 else font.pointSizeF())
            self.summary.setFont(font)
        else:
            need = status.needing_setup()
            unread = [p for p in dbstatus.PARTS if p in status.parts and status.parts[p].state == dbstatus.UNREADABLE]
            bits: List[str] = []
            if need:
                bits.append("%d of 3 databases still need to be set up" % len(need))
            if unread:
                bits.append("%d could not be read" % len(unread))
            self.summary.setText("; ".join(bits).capitalize() + "." if bits else "")
            self.summary.setProperty("role", "warn" if unread and not need else "dim")
            font = self.summary.font()
            font.setBold(False)
            self.summary.setFont(font)
        repolish(self.summary)
        self.new_button.setVisible(bool(status.all_valid))
        self.status_changed.emit()

    def showEvent(self, event: Any) -> None:
        """Check when first shown, and again when shown after a minute or more."""
        super().showEvent(event)
        from .scroll_page import widget_in_transit
        if widget_in_transit(self):
            return                                  # a step-list jump only passes this page: check when it is really shown
        if not self._running and (self._checked_at is None or time.monotonic() - self._checked_at > STALE_S):
            self.refresh()
        else:
            self.refresh_notices()                  # the paths file, the registry and the markers are read again on every show
        if self._with_notices:
            self._poll.start()                      # a build that finishes while this page is open is noticed

    def hideEvent(self, event: Any) -> None:
        self._poll.stop()
        super().hideEvent(event)

    # ------------------------------------------------------------------ actions

    def request_setup(self) -> bool:
        """Open the set-up-databases flow of the window this panel is in. Returns False when there is none."""
        self.setup_requested.emit()
        w: Optional[QWidget] = self
        while w is not None:
            fn = getattr(w, "start_setup", None)
            if callable(fn) and w is not self:
                self.setup_opened += 1
                return bool(fn("prepare-databases"))
            wizard = getattr(w, "wizard", None)
            if callable(wizard) and w is not self:
                target = wizard()
                if target is not None and hasattr(target, "start_setup"):
                    self.setup_opened += 1
                    return bool(target.start_setup("prepare-databases"))
            w = w.parentWidget()
        return False
