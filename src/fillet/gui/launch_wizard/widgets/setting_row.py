"""``SettingRow``: one catalogue option as an editable row.

One line per setting, laid out on fixed columns so rows line up (see :mod:`.setting_grid`)::

    ● | Label  (?)                 | [ control ] unit             | default 50  Reset
      | ! one-line message (only when there is one)

The label cell holds the label with its ``?`` help button directly after the text, the control cell holds the editor
(chosen by the option's type) and its unit, and the hint cell holds the short "default" hint and the Reset link. Only
three states are marked: unchanged (nothing), changed (dot, bold label, Reset, the default value in the hint) and needs
attention (``!`` / ``✕`` in the dot column and a one-line message). A status that is not a validated default adds a muted
word after the label (``opt-in``, ``provisional``, ...). The source of the default and the long explanation are in the
tooltips and in the ``?`` card.

It writes through :func:`fillet.wizard.optionrows.set_value`, so a value equal to the default removes the override, and a
configuration-file-only key goes to the state's config overrides. All decisions (editor kind, blocking, hint text,
coercion) come from the Qt-free model in :mod:`fillet.wizard.optionrows`.

Signals: ``state_changed(option_id)`` after the state was written; ``help_requested(record)`` when ``?`` is pressed.
"""
from __future__ import annotations

from typing import Any, Callable, List, Mapping, Optional, Sequence

from qtpy.QtCore import Qt, QTimer, Signal
from qtpy.QtWidgets import (QCheckBox, QComboBox, QFrame, QGridLayout, QHBoxLayout, QLabel, QLineEdit, QPushButton,
                            QSizePolicy, QToolButton, QWidget)

from fillet.wizard import optionrows as rows
from fillet.wizard.tooltips import with_note

from ..style import GLYPH_ERROR, GLYPH_WARNING, SPACE_XS, set_property
from .path_field import PathField, PathListField
from .setting_grid import COLUMN_SPACING, DOT_WIDTH, HINT_WIDTH, LABEL_WIDTH
from .threads_editor import ThreadsEditor

COMMIT_DELAY_MS = 400
NUMBER_WIDTH = 110
COMBO_MIN_WIDTH = 140
HELP_SIZE = 18
DOT = "●"
ROW_PAD = 5                   # vertical padding of a row (row height about 34 px with one-line editors)

COL_DOT, COL_LABEL, COL_EDITOR, COL_HINT = 0, 1, 2, 3
PATH_KINDS = ("path_file", "path_dir", "path_prefix")
WIDE_KINDS = ("threads", "path_list")       # editors too wide for the control column: they get their own line


class _Combo(QComboBox):
    """A combo box that ignores the mouse wheel unless it has the focus (the page scrolls with the wheel)."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    def wheelEvent(self, event: Any) -> None:  # noqa: N802
        if self.hasFocus():
            super().wheelEvent(event)
        else:
            event.ignore()

    def minimumSizeHint(self) -> Any:  # noqa: N802
        """Shrinkable: a long choice never forces the page wider than its viewport (the full text is the preferred size)."""
        hint = super().minimumSizeHint()
        hint.setWidth(min(hint.width(), 150))
        return hint


class _RowLabel(QLabel):
    """The label of a row: a click on it moves the focus to the row's editor (the label is its buddy)."""

    def mousePressEvent(self, event: Any) -> None:  # noqa: N802
        buddy = self.buddy()
        if buddy is not None and buddy.isEnabled() and event.button() == Qt.MouseButton.LeftButton:
            buddy.setFocus(Qt.FocusReason.MouseFocusReason)
            event.accept()
            return
        super().mousePressEvent(event)


class SettingRow(QFrame):
    """See the module docstring."""

    state_changed = Signal(str)
    help_requested = Signal(object)

    def __init__(self, record: Any, state: Any, *, show_why: bool = False, defaults: Optional[Mapping[str, Any]] = None,
                 host_fn: Optional[Callable[[], Any]] = None, show_status: bool = True,
                 parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.record = record
        self.option_id: str = record.id
        self._state = state
        self._show_why = show_why
        self._host_fn = host_fn
        self._loading = False
        self._info: Any = None
        self._issues: List[Any] = []
        self._kind = rows.editor_kind(record)
        if self._kind.startswith("path_") and not hasattr(self, "placeholder_auto"):
            from fillet.wizard import userconfig
            builtin = userconfig.builtin_label(record.id)       # an empty field means the file Fillet supplies
            if builtin:
                self.placeholder_auto = builtin
        self._editor: QWidget
        self._message_label: Optional[QLabel] = None
        self._why_label: Optional[QLabel] = None
        self._commit_timer: Optional[QTimer] = None             # only the text editors need one (built lazily)
        self.setObjectName("settingRow_%s" % record.id)
        self.setProperty("settingRow", True)
        self.setProperty("option_id", record.id)
        name = record.label or record.id

        grid = QGridLayout(self)
        grid.setContentsMargins(0, ROW_PAD, 0, ROW_PAD)
        grid.setHorizontalSpacing(COLUMN_SPACING)
        grid.setVerticalSpacing(SPACE_XS)
        grid.setColumnMinimumWidth(COL_DOT, DOT_WIDTH)
        grid.setColumnMinimumWidth(COL_LABEL, LABEL_WIDTH)
        grid.setColumnMinimumWidth(COL_HINT, HINT_WIDTH)
        grid.setColumnStretch(COL_EDITOR, 1)
        self._grid = grid
        centre = Qt.AlignmentFlag.AlignVCenter

        # column 0: the marker (changed dot, or the attention / error glyph)
        self.dot = QLabel("")
        self.dot.setFixedWidth(DOT_WIDTH)
        self.dot.setProperty("role", "changed")
        self.dot.setAccessibleName("Changed marker")
        grid.addWidget(self.dot, 0, COL_DOT, centre)

        # column 1: label, status word, then (created last, so the tab order is editor, Reset, ?) the help button
        self._label_cell = QWidget()
        self._label_cell.setFixedWidth(LABEL_WIDTH)
        cell = QGridLayout(self._label_cell)
        cell.setContentsMargins(0, 0, 0, 0)
        cell.setHorizontalSpacing(SPACE_XS)
        cell.setVerticalSpacing(0)
        self._label_layout = cell
        self.label = _RowLabel(name)
        self.label.setTextFormat(Qt.TextFormat.PlainText)
        self.label.setWordWrap(True)                # a long name wraps instead of widening the page
        self.label.setProperty("role", "rowLabelKey" if record.level == "key" else "rowLabel")
        self.label.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        # A word-wrapped QLabel reports a narrow size hint and would wrap early: ask for the width of the text (at most the
        # room left of the "?" and the status word), so a short label stays on one line and a long one wraps at the cell edge.
        suffix = rows.status_suffix(record) if show_status else ""
        status_width = self.label.fontMetrics().horizontalAdvance("·  %s" % suffix) + SPACE_XS + 6 if suffix else 0
        bold = 1.18 if record.level == "key" else 1.0
        text_width = int(self.label.fontMetrics().horizontalAdvance(name) * bold) + 6
        inline = bool(suffix) and text_width + status_width + HELP_SIZE + 2 * SPACE_XS <= LABEL_WIDTH
        room = LABEL_WIDTH - HELP_SIZE - 2 * SPACE_XS - (status_width if inline else 0)
        self.label.setMinimumWidth(min(text_width, room))
        summary = rows.first_sentence((record.summary or record.help or "").strip())
        self.label.setToolTip(summary or rows.rich_tooltip(record))
        cell.addWidget(self.label, 0, 0, Qt.AlignmentFlag.AlignVCenter)
        self.status_label: Optional[QLabel] = None
        self._help_col = 1
        if suffix:
            # "Label  ·  opt-in" on one line when it fits, else the muted word goes on a second line under the label
            self.status_label = QLabel("·  %s" % suffix)
            self.status_label.setProperty("role", "dim")
            self.status_label.setProperty("status", True)
            self.status_label.setAccessibleName("Status")
            self.status_label.setToolTip("Status: %s" % suffix)
            if inline:
                self.status_label.setMinimumWidth(status_width - SPACE_XS)
                cell.addWidget(self.status_label, 0, 1, Qt.AlignmentFlag.AlignVCenter)
                self._help_col = 2
            else:
                cell.addWidget(self.status_label, 1, 0, 1, 2)
        grid.addWidget(self._label_cell, 0, COL_LABEL, centre)

        # column 2: editor and unit
        self._editor_holder = QWidget()
        holder = QHBoxLayout(self._editor_holder)
        holder.setContentsMargins(0, 0, 0, 0)
        holder.setSpacing(COLUMN_SPACING)
        self._editor = self._build_editor()
        tip = rows.rich_tooltip(record)
        if rows.guarded_choices(record):
            tip = with_note(tip, "Advanced choice", "%s is not listed here. It can be switched on, with a warning, "
                            "under Advanced on the Databases page." % ", ".join(sorted(rows.guarded_choices(record))))
        if rows.inert_choices(record):
            tip = with_note(tip, "Hidden choices", rows.INERT_CHOICE_NOTE)
        self.setToolTip(tip)                         # every part of the row (and its child controls) shows the explanation
        hint = rows.range_hint(record) if self._kind in ("int", "float") else ""
        self._editor.setToolTip(with_note(tip, "Allowed values", hint) if hint else tip)
        stretch = 1 if self._kind not in ("int", "float", "bool", "choice") else 0
        holder.addWidget(self._editor, stretch)
        self.unit_label = QLabel(rows.unit_of(record))
        self.unit_label.setProperty("role", "dim")
        self.unit_label.setVisible(bool(self.unit_label.text()))
        holder.addWidget(self.unit_label)
        if not stretch:
            holder.addStretch(1)
        if self._kind in WIDE_KINDS:
            # a big editor (the threads chooser, a file list) takes its own line under the label, across the control and
            # hint columns, instead of widening every row of the page
            grid.addWidget(self._editor_holder, 1, COL_LABEL, 1, COL_HINT - COL_LABEL + 1)
        elif self._kind in PATH_KINDS:
            # a path needs the room of the control and the hint columns; its hint moves to the line below it
            grid.addWidget(self._editor_holder, 0, COL_EDITOR, 1, COL_HINT - COL_EDITOR + 1, centre)
        else:
            grid.addWidget(self._editor_holder, 0, COL_EDITOR, centre)
        if isinstance(self._editor, QLabel) or self._editor.focusPolicy() != Qt.FocusPolicy.NoFocus:
            self.label.setBuddy(self._editor)

        # column 3: hint and Reset link
        self._hint_cell = QWidget()
        self._hint_cell.setFixedWidth(HINT_WIDTH)
        hint_lay = QHBoxLayout(self._hint_cell)
        hint_lay.setContentsMargins(0, 0, 0, 0)
        hint_lay.setSpacing(COLUMN_SPACING)
        self.default_label = QLabel("")
        self.default_label.setProperty("role", "dim")
        self.default_label.setTextFormat(Qt.TextFormat.PlainText)
        self.default_label.setWordWrap(True)        # a long default must wrap, not widen the whole page
        self.default_label.setAccessibleName("Default value")
        hint_lay.addWidget(self.default_label, 1)
        self.reset_button = QPushButton("Reset")
        self.reset_button.setFlat(True)
        self.reset_button.setProperty("linkButton", True)
        self.reset_button.setAutoDefault(False)
        self.reset_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.reset_button.setToolTip("Put the default value back")
        self.reset_button.setAccessibleName("Reset %s" % name)
        self.reset_button.clicked.connect(lambda _checked=False: self.reset())
        hint_lay.addWidget(self.reset_button, 0)
        if self._kind in PATH_KINDS:
            self._hint_cell.setMinimumWidth(0)
            self._hint_cell.setMaximumWidth(16777215)                   # on its own line it needs no fixed column width
            self.default_label.setWordWrap(False)
            grid.addWidget(self._hint_cell, 1, COL_EDITOR, 1, 2, Qt.AlignmentFlag.AlignLeft)
        else:
            grid.addWidget(self._hint_cell, 0, COL_HINT, centre)

        # the help button comes last in creation order (tab order: editor, Reset, ?) but sits right after the label text
        self.help_button = QToolButton()
        self.help_button.setObjectName("rowHelp")
        self.help_button.setText("?")
        self.help_button.setToolTip("What this setting does")
        self.help_button.setAccessibleName("Help for %s" % name)
        self.help_button.setFixedSize(HELP_SIZE, HELP_SIZE)
        self.help_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.help_button.clicked.connect(lambda _checked=False: self.help_requested.emit(self.record))
        cell.addWidget(self.help_button, 0, self._help_col, Qt.AlignmentFlag.AlignVCenter)
        cell.setColumnStretch(self._help_col + 1, 1)
        self.refresh()

    # ================================================================== lazy parts

    @property
    def message_label(self) -> QLabel:
        """The one-line message under the row (created the first time it is needed or asked for)."""
        if self._message_label is None:
            label = QLabel("")
            label.setWordWrap(True)
            label.setTextFormat(Qt.TextFormat.PlainText)
            label.setVisible(False)
            label.setAccessibleName("Setting message")
            self._grid.addWidget(label, 3, COL_LABEL, 1, COL_HINT - COL_LABEL + 1)
            self._message_label = label
        return self._message_label

    @property
    def why_label(self) -> QLabel:
        """The "Why it matters" line (created the first time it is needed or asked for)."""
        if self._why_label is None:
            label = QLabel("")
            label.setWordWrap(True)
            label.setTextFormat(Qt.TextFormat.PlainText)
            label.setProperty("role", "why")
            label.setVisible(False)
            self._grid.addWidget(label, 2, COL_LABEL, 1, COL_HINT - COL_LABEL + 1)
            self._why_label = label
        return self._why_label

    def _timer(self) -> QTimer:
        if self._commit_timer is None:
            self._commit_timer = QTimer(self)
            self._commit_timer.setSingleShot(True)
            self._commit_timer.setInterval(COMMIT_DELAY_MS)
            self._commit_timer.timeout.connect(self._commit_text)
        return self._commit_timer

    # ================================================================== editors

    def _tag(self, widget: QWidget) -> QWidget:
        widget.setProperty("option_id", self.record.id)
        widget.setAccessibleName(self.record.label or self.record.id)
        return widget

    def _build_editor(self) -> QWidget:
        kind, rec = self._kind, self.record
        if kind == "bool":
            box = QCheckBox("On")
            box.toggled.connect(lambda checked: self._on_bool(checked))
            return self._tag(box)
        if kind == "choice":
            combo = _Combo()
            combo.setMinimumWidth(COMBO_MIN_WIDTH)
            notes = {str(k): str(v) for k, v in (rec.choice_notes or {}).items()}
            for i, choice in enumerate(rows.selectable_choices(rec)):
                combo.addItem(choice, choice)
                if choice in notes:
                    combo.setItemData(i, notes[choice], Qt.ItemDataRole.ToolTipRole)
            combo.currentIndexChanged.connect(lambda _index: self._on_choice())
            return self._tag(combo)
        if kind in ("int", "float", "text", "str_list"):
            edit = QLineEdit()
            if kind in ("int", "float"):
                edit.setMaximumWidth(NUMBER_WIDTH)
                edit.setAlignment(Qt.AlignmentFlag.AlignRight)
                hint = rows.range_hint(rec)
                if hint:
                    edit.setToolTip("Allowed: %s" % hint)
            if kind == "str_list":
                edit.setPlaceholderText("separate items with commas")
            edit.textEdited.connect(lambda _text: self._timer().start())
            edit.editingFinished.connect(self._on_editing_finished)
            return self._tag(edit)
        if kind in ("path_file", "path_dir", "path_prefix"):
            mode = {"path_file": "file", "path_dir": "dir", "path_prefix": "prefix"}[kind]
            field = PathField(mode, "All files (*)", must_exist=rows.path_must_exist(rec),
                              save=rec.id in ("log-file", "benchmark-output"))
            field.set_option_id(rec.id)
            field.changed.connect(lambda text: self._on_path(text))
            return self._tag(field)
        if kind == "path_list":
            lst = PathListField("All files (*)", caption="Add files")
            lst.set_option_id(rec.id)
            lst.changed.connect(lambda paths: self._on_list(paths))
            return self._tag(lst)
        if kind == "threads":
            editor = ThreadsEditor(self._host_fn)
            editor.intent_changed.connect(lambda intent: self._on_threads(intent))
            return self._tag(editor)
        raise ValueError("no editor for kind %r" % kind)

    # ================================================================== loading

    def set_state(self, state: Any, defaults: Optional[Mapping[str, Any]] = None) -> None:
        """Bind the row to *state* (a new or replaced state object) and redraw."""
        self._state = state
        self.refresh(defaults)

    def refresh(self, defaults: Optional[Mapping[str, Any]] = None, *, keep_editor: bool = False) -> None:
        """Redraw the row from the state: editor value, changed marker, hint, enabled state, messages.

        ``keep_editor`` leaves the editor text alone (the row's own edit just wrote the state).
        """
        self._info = rows.row_info(self._state, self.record, defaults)
        if not keep_editor:
            self._load_editor(self._info)
        self._update_meta(defaults)

    def _load_editor(self, info: Any) -> None:
        kind = self._kind
        ed = self._editor
        if isinstance(ed, QLineEdit) and ed.hasFocus():
            return                                   # never overwrite text the user is typing
        self._loading = True
        try:
            value = info.display_value
            if kind == "bool":
                ed.setChecked(bool(value))
            elif kind == "choice":
                text = "" if value is None else str(value)
                for guarded in rows.guarded_choices(self.record):       # offered only while it is the loaded value
                    gi = ed.findData(guarded)
                    if gi >= 0 and guarded != text:
                        ed.removeItem(gi)
                idx = ed.findData(text)
                if idx < 0 and text:
                    ed.addItem(text, text)
                    idx = ed.findData(text)
                ed.setCurrentIndex(max(0, idx))
            elif kind in ("int", "float", "text"):
                ed.setText("" if value is None else rows.format_value(self.record, value) if kind != "text" else str(value))
                ed.setPlaceholderText(getattr(self, "placeholder_auto", "automatic") if info.default.automatic else "")
            elif kind == "str_list":
                ed.setText(", ".join(str(v) for v in (value or [])))
            elif kind in ("path_file", "path_dir", "path_prefix"):
                ed.set_path("" if value is None else str(value))
                if info.default.automatic:
                    ed.set_placeholder(getattr(self, "placeholder_auto", "automatic"))
            elif kind == "path_list":
                ed.set_paths([str(v) for v in (value or [])])
            elif kind == "threads":
                ed.set_intent(value if value is not None else "auto")
        finally:
            self._loading = False

    def _update_meta(self, defaults: Optional[Mapping[str, Any]] = None) -> None:
        info = self._info
        changed = info.changed
        self.reset_button.setVisible(changed)
        default = rows.default_of(self._state, self.record, defaults)
        self.default_label.setText(rows.hint_text(self.record, default, changed,
                                                  automatic_text=getattr(self, "placeholder_auto", "automatic")))
        # the full "default: X (source)" sentence and its note stay one hover away
        self.default_label.setToolTip("%s\n%s" % (info.default.text, info.default.tooltip) if info.default.tooltip
                                      else info.default.text)
        set_property(self.label, "changed", bool(changed))
        self._editor_holder.setEnabled(info.enabled)
        self._editor_holder.setToolTip(info.disabled_reason)
        self.reset_button.setEnabled(True)
        if self._show_why and info.why:
            self.why_label.setText("Why it matters: %s" % info.why)
            self.why_label.setVisible(True)
        elif self._why_label is not None:
            self._why_label.setVisible(False)
        self._show_message()

    # ================================================================== messages

    def set_issues(self, issues: Sequence[Any]) -> None:
        """Show the validation issues that belong to this option (latest report, filtered by field id)."""
        self._issues = list(issues or [])
        self._show_message()

    def issues(self) -> List[Any]:
        return list(self._issues)

    def _show_message(self) -> None:
        lines: List[str] = []
        role = "dim"
        errors = [i for i in self._issues if getattr(i, "severity", "") == "error"]
        warns = [i for i in self._issues if getattr(i, "severity", "") == "warning"]
        if errors:
            role = "error"
            lines.extend("%s %s" % (GLYPH_ERROR, i.message) for i in errors)
        if warns:
            role = role if errors else "warn"
            lines.extend("%s %s" % (GLYPH_WARNING, i.message) for i in warns)
        if self._local_error:
            role = "error"
            lines.insert(0, "%s %s" % (GLYPH_ERROR, self._local_error))
        if self._info is not None and not self._info.enabled:
            lines.append("Not available: %s" % self._info.disabled_reason)
        elif self._info is not None and self._info.changed and self._kind == "choice":
            note = self._info.choice_notes.get(str(self._info.value), "")
            if note:
                lines.append(note)
            warning = rows.guarded_choices(self.record).get(str(self._info.value), "")
            if warning:
                role = role if errors else "warn"
                lines.append("%s %s" % (GLYPH_WARNING, warning))
        text = "\n".join(lines)
        if text or self._message_label is not None:        # a row that never had a message never builds the label
            label = self.message_label
            label.setText(text)
            label.setVisible(bool(text))
            set_property(label, "role", role)
        self._update_dot(role if text else "")

    def _update_dot(self, role: str) -> None:
        """The marker column: ``✕`` / ``!`` for an error / warning, else the changed dot, else nothing."""
        info = self._info
        changed = bool(info is not None and info.changed)
        if role == "error":
            text, dot_role, tip = GLYPH_ERROR, "error", "Needs attention"
        elif role == "warn":
            text, dot_role, tip = GLYPH_WARNING, "warn", "Needs attention"
        elif changed:
            text, dot_role, tip = DOT, "changed", "Changed from the default"
        else:
            text, dot_role, tip = "", "changed", ""
        self.dot.setText(text)
        set_property(self.dot, "role", dot_role)
        self.dot.setToolTip(tip)
        self.dot.setAccessibleDescription("changed" if changed else "")

    _local_error: str = ""

    def _set_local_error(self, text: str) -> None:
        self._local_error = text
        self._show_message()

    def local_error(self) -> str:
        return self._local_error

    # ================================================================== writing

    def _write(self, value: Any) -> bool:
        """Write *value* to the state. Returns False (and shows the reason) when the state refuses it."""
        try:
            rows.set_value(self._state, self.record, value)
        except (KeyError, ValueError) as exc:
            self._set_local_error(str(exc))
            return False
        self._set_local_error("")
        self.refresh(keep_editor=True)
        self.state_changed.emit(self.record.id)
        return True

    def _on_bool(self, checked: bool) -> None:
        if self._loading:
            return
        self._write(rows.from_display(self.record, bool(checked)))

    def _on_choice(self) -> None:
        if self._loading:
            return
        data = self._editor.currentData()
        self._write(None if data in (None, "") else str(data))

    def _on_path(self, text: str) -> None:
        if self._loading:
            return
        self._write(text.strip() or None)

    def _on_list(self, paths: Sequence[str]) -> None:
        if self._loading:
            return
        self._write(list(paths) or None)

    def _on_threads(self, intent: Any) -> None:
        if self._loading:
            return
        self._write(intent)

    def _on_editing_finished(self) -> None:
        if self._commit_timer is not None:
            self._commit_timer.stop()
        self._commit_text()

    def _commit_text(self) -> None:
        if self._loading:
            return
        value, error = rows.coerce_text(self.record, self._editor.text())
        if error:
            self._set_local_error(error)
            return
        self._write(value)
        # Show the stored value (an emptied box falls back to the default) once the user has left the box.
        if not self._editor.hasFocus():
            self._load_editor(self._info)

    def reset(self) -> None:
        """Put the default value back (Reset link)."""
        rows.reset_value(self._state, self.record)
        self._set_local_error("")
        self.refresh()
        self.state_changed.emit(self.record.id)

    # ================================================================== access

    def editor(self) -> QWidget:
        return self._editor

    def info(self) -> Any:
        return self._info

    def is_editable(self) -> bool:
        return bool(self._info and self._info.enabled)

    def focus_editor(self) -> None:
        self._editor.setFocus(Qt.FocusReason.OtherFocusReason)
