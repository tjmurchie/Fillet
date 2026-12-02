"""Path-field guard: a path line edit must never select-all or copy on focus / click / right-click.

Why: over a remote desktop (xcb) the X PRIMARY selection is often mirrored into the CLIPBOARD by the client. A
path field that selects its text on focus (Qt does this for Tab / shortcut focus) or whose selection is read by
the mirror makes the OLD path replace whatever the user just copied from a terminal, so Ctrl+V pastes the old text.

What the guard guarantees for a guarded ``QLineEdit``:

* gaining focus by keyboard (Tab, Backtab, shortcut, window activation, popup) does NOT leave the text selected;
  clicking just places the cursor (Qt's own mouse handling, untouched);
* a right-click never changes the selection and nothing here writes to the clipboard (the stock context menu,
  with its explicit Copy / Paste, stays);
* Ctrl+V / Shift+Insert paste the CLIPBOARD (never the X PRIMARY selection) at the cursor, replacing only a
  selection the user made themselves; Ctrl+A (select all) is a deliberate user action and is left alone.

Nothing in this module calls ``selectAll()`` or ``QClipboard.setText()``.

Implementation note: ONE process-wide filter object is installed on every guarded widget (Qt drops the filter when
the widget is destroyed). There is deliberately no per-widget Python object and no Python back-reference, so a guarded
widget can be destroyed at any moment (a window closing, the garbage collector) without a dangling Python callback.
"""
from __future__ import annotations

import weakref
from typing import Optional

from qtpy.QtCore import QEvent, QObject, Qt, QTimer
from qtpy.QtGui import QGuiApplication, QKeySequence
from qtpy.QtWidgets import QComboBox, QLineEdit

GUARD_PROPERTY = "fillet_path_guard"

_KEYBOARD_FOCUS_REASONS = tuple(
    getattr(Qt, n) for n in ("TabFocusReason", "BacktabFocusReason", "ShortcutFocusReason",
                              "ActiveWindowFocusReason", "PopupFocusReason", "OtherFocusReason")
    if hasattr(Qt, n))


def _drop_programmatic_selection(ref) -> None:
    e = ref()
    if e is None:
        return
    try:
        if e.hasSelectedText() and e.selectedText() == e.text():
            e.deselect()
            e.setCursorPosition(len(e.text()))
    except RuntimeError:           # the C++ widget is already gone
        pass


class _PathGuardFilter(QObject):
    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        try:
            t = event.type()
            edit = obj if isinstance(obj, QLineEdit) else (obj.lineEdit() if isinstance(obj, QComboBox) else None)
            if edit is None:
                return False
            if t == QEvent.FocusIn and event.reason() in _KEYBOARD_FOCUS_REASONS:
                # Qt selects everything on keyboard focus; undo that once Qt has finished its own focus handling.
                QTimer.singleShot(0, lambda r=weakref.ref(edit): _drop_programmatic_selection(r))
            elif (obj is edit and t == QEvent.KeyPress and not edit.isReadOnly()
                  and event.matches(QKeySequence.Paste)):
                text = QGuiApplication.clipboard().text()       # CLIPBOARD mode, never PRIMARY
                if text:
                    edit.insert(text)
                return True
        except RuntimeError:
            pass
        return False


_FILTER: Optional[_PathGuardFilter] = None


def _filter() -> _PathGuardFilter:
    global _FILTER
    if _FILTER is not None:
        try:
            _FILTER.objectName()
        except RuntimeError:       # its C++ side went away (e.g. a test tore the QApplication down): make a new one
            _FILTER = None
    if _FILTER is None:
        _FILTER = _PathGuardFilter()      # Python-owned, no parent: lives for the process
    return _FILTER


def guard_path_edit(edit: Optional[QLineEdit]) -> bool:
    """Guard ``edit`` (idempotent). Returns True when the guard is (now) installed."""
    if edit is None:
        return False
    if edit.property(GUARD_PROPERTY):
        return True
    f = _filter()
    edit.installEventFilter(f)
    parent = edit.parent()
    if isinstance(parent, QComboBox):
        # an editable combo takes the focus itself and forwards FocusIn straight to its line edit (no filters)
        parent.installEventFilter(f)
    edit.setProperty(GUARD_PROPERTY, True)
    return True
