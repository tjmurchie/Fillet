"""``SettingRow``: one catalogue option as an editable row.

The row shows the label (bold for a key option), the level, the status pill, an editor chosen by the option's type, the
effective default and its source, an orange dot and a Reset link when the value was changed, and a ``?`` button that asks
the page to show the option card. It writes through :func:`fillet.wizard.optionrows.set_value`, so a value equal to the
default removes the override, and a configuration-file-only key goes to the state's config overrides. All decisions
(editor kind, blocking, defaults text, coercion) come from the Qt-free model in :mod:`fillet.wizard.optionrows`.

Signals: ``state_changed(option_id)`` after the state was written; ``help_requested(record)`` when ``?`` is pressed.
"""
from __future__ import annotations

from typing import Any, Callable, List, Mapping, Optional, Sequence

from qtpy.QtCore import Qt, QTimer, Signal
from qtpy.QtWidgets import (QCheckBox, QComboBox, QFrame, QHBoxLayout, QLabel, QLineEdit, QPushButton, QToolButton,
                            QVBoxLayout, QWidget)

from fillet.wizard import optionrows as rows
from fillet.wizard.tooltips import with_note

from ..style import GLYPH_ERROR, GLYPH_WARNING, SPACE_M, SPACE_S, SPACE_XS, make_pill, set_property
from .path_field import PathField, PathListField
from .threads_editor import ThreadsEditor

COMMIT_DELAY_MS = 400
NUMBER_WIDTH = 120
DOT = "●"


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


class SettingRow(QFrame):
    """See the module docstring."""

    state_changed = Signal(str)
    help_requested = Signal(object)

    def __init__(self, record: Any, state: Any, *, show_why: bool = False, defaults: Optional[Mapping[str, Any]] = None,
                 host_fn: Optional[Callable[[], Any]] = None, parent: Optional[QWidget] = None) -> None:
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
        self.setObjectName("settingRow_%s" % record.id)
        self.setProperty("settingRow", True)
        self.setProperty("option_id", record.id)

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, SPACE_XS, 0, SPACE_XS)
        outer.setSpacing(SPACE_XS)

        # first line: dot, label, level, status pill, (stretch), help button (the button is created last so the tab
        # order is editor, Reset, ?)
        self._top = QHBoxLayout()
        self._top.setContentsMargins(0, 0, 0, 0)
        self._top.setSpacing(SPACE_S)
        self.dot = QLabel("")
        self.dot.setFixedWidth(14)
        self.dot.setProperty("role", "changed")
        self.dot.setAccessibleName("Changed marker")
        self.label = QLabel(record.label or record.id)
        self.label.setTextFormat(Qt.TextFormat.PlainText)
        self.label.setWordWrap(True)                # a long name wraps instead of widening the page
        self.label.setProperty("role", "rowLabelKey" if record.level == "key" else "rowLabel")
        self.label.setToolTip(rows.rich_tooltip(record))
        self.level_tag = QLabel(rows.LEVEL_TAGS.get(record.level, record.level))
        self.level_tag.setProperty("role", "dim")
        self.level_tag.setAccessibleName("Level")
        self.pill = make_pill(record.status)
        self._top.addWidget(self.dot)
        self._top.addWidget(self.label)
        self._top.addWidget(self.level_tag)
        self._top.addWidget(self.pill)
        self._top.addStretch(1)
        outer.addLayout(self._top)

        # second line: editor, unit, default text, Reset
        line = QHBoxLayout()
        line.setContentsMargins(14 + SPACE_S, 0, 0, 0)
        line.setSpacing(SPACE_M)
        self._editor_holder = QWidget()
        holder = QHBoxLayout(self._editor_holder)
        holder.setContentsMargins(0, 0, 0, 0)
        holder.setSpacing(SPACE_S)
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
        line.addWidget(self._editor_holder, 1 if stretch else 0)
        self.default_label = QLabel("")
        self.default_label.setProperty("role", "dim")
        self.default_label.setTextFormat(Qt.TextFormat.PlainText)
        self.default_label.setWordWrap(True)        # a long default must wrap, not widen the whole page
        self.default_label.setMinimumWidth(120)
        self.default_label.setAccessibleName("Default value")
        line.addWidget(self.default_label)
        self.reset_button = QPushButton("Reset")
        self.reset_button.setFlat(True)
        self.reset_button.setAutoDefault(False)
        self.reset_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.reset_button.setToolTip("Put the default value back")
        self.reset_button.setAccessibleName("Reset %s" % (record.label or record.id))
        self.reset_button.clicked.connect(lambda _checked=False: self.reset())
        line.addWidget(self.reset_button)
        if not stretch:
            line.addStretch(1)
        self.help_button = QToolButton()
        self.help_button.setText("?")
        self.help_button.setToolTip("What this setting does")
        self.help_button.setAccessibleName("Help for %s" % (record.label or record.id))
        self.help_button.setAutoRaise(True)
        self.help_button.clicked.connect(lambda _checked=False: self.help_requested.emit(self.record))
        self._top.addWidget(self.help_button)
        outer.addLayout(line)

        # third line: why it matters (key rows), then messages
        self.why_label = QLabel("")
        self.why_label.setWordWrap(True)
        self.why_label.setTextFormat(Qt.TextFormat.PlainText)
        self.why_label.setProperty("role", "why")
        self.why_label.setContentsMargins(14 + SPACE_S, 0, 0, 0)
        self.why_label.setVisible(False)
        outer.addWidget(self.why_label)
        self.message_label = QLabel("")
        self.message_label.setWordWrap(True)
        self.message_label.setTextFormat(Qt.TextFormat.PlainText)
        self.message_label.setContentsMargins(14 + SPACE_S, 0, 0, 0)
        self.message_label.setVisible(False)
        self.message_label.setAccessibleName("Setting message")
        outer.addWidget(self.message_label)

        self._commit_timer = QTimer(self)
        self._commit_timer.setSingleShot(True)
        self._commit_timer.setInterval(COMMIT_DELAY_MS)
        self._commit_timer.timeout.connect(self._commit_text)
        self.refresh()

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
                hint = rows.range_hint(rec)
                if hint:
                    edit.setToolTip("Allowed: %s" % hint)
            if kind == "str_list":
                edit.setPlaceholderText("separate items with commas")
            edit.textEdited.connect(lambda _text: self._commit_timer.start())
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
        """Redraw the row from the state: editor value, changed marker, default text, enabled state, messages.

        ``keep_editor`` leaves the editor text alone (the row's own edit just wrote the state).
        """
        self._info = rows.row_info(self._state, self.record, defaults)
        if not keep_editor:
            self._load_editor(self._info)
        self._update_meta()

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

    def _update_meta(self) -> None:
        info = self._info
        changed = info.changed
        self.dot.setText(DOT if changed else "")
        self.dot.setToolTip("Changed from the default" if changed else "")
        self.dot.setAccessibleDescription("changed" if changed else "")
        self.reset_button.setVisible(changed)
        self.default_label.setText(
            "default: %s" % self.placeholder_auto if info.default.automatic and hasattr(self, "placeholder_auto")
            else info.default.text)
        self.default_label.setToolTip(info.default.tooltip)
        self._editor_holder.setEnabled(info.enabled)
        self._editor_holder.setToolTip(info.disabled_reason)
        self.reset_button.setEnabled(True)
        if self._show_why and info.why:
            self.why_label.setText("Why it matters: %s" % info.why)
            self.why_label.setVisible(True)
        else:
            self.why_label.setVisible(False)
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
        self.message_label.setText(text)
        self.message_label.setVisible(bool(text))
        set_property(self.message_label, "role", role)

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
