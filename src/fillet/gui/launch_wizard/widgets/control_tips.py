"""Gives every user control of a wizard page a tooltip.

Option rows (``SettingRow``) and controls that already carry a tooltip are left alone. A control that shows a
catalogue option (it has an ``option_id`` property) gets that option's tooltip; any other control is looked up by
its caption in :mod:`fillet.wizard.controltips`. :func:`uncovered` lists the controls that still have none (used by the
lint test and by the maintainers to find a control that needs text).
"""
from __future__ import annotations

from typing import Any, Iterator, List, Optional

from qtpy.QtWidgets import (QAbstractButton, QAbstractItemView, QAbstractSpinBox, QComboBox, QLineEdit, QPlainTextEdit, QSlider, QTextEdit,
                            QWidget)

from fillet.wizard import controltips, tooltips
from fillet.wizard import optionrows as rows
from fillet.wizard.catalogue import load_catalogue

from .path_field import PathField, PathListField

CONTROL_TYPES = (QAbstractButton, QAbstractSpinBox, QComboBox, QLineEdit, QPlainTextEdit, QTextEdit, QSlider)
COMPOSITES = (PathField, PathListField)


def effective_tip(widget: QWidget) -> str:
    """The tooltip Qt would show for *widget*: its own, else the nearest ancestor's."""
    node: Optional[QWidget] = widget
    while node is not None:
        tip = node.toolTip()
        if tip and tip.strip():
            return tip
        node = node.parentWidget()
    return ""


def is_internal(widget: QWidget) -> bool:
    """A part of a bigger Qt control (the edit of a spin box or combo box, a scroll bar button)."""
    if (widget.objectName() or "").startswith("qt_"):
        return True
    parent = widget.parentWidget()
    if isinstance(parent, QAbstractItemView):               # the corner button of a table
        return True
    return isinstance(widget, QLineEdit) and isinstance(parent, (QAbstractSpinBox, QComboBox))


def caption_of(widget: QWidget) -> str:
    """The caption used to find a control's text: its label text, else its accessible name, else its object name."""
    if isinstance(widget, (QLineEdit, QComboBox, QAbstractSpinBox, QTextEdit, QPlainTextEdit)):
        return widget.accessibleName() or widget.objectName() or ""     # their text() is the value, not a caption
    text = widget.text() if hasattr(widget, "text") and callable(widget.text) else ""
    if not isinstance(text, str):
        text = ""
    text = text.replace("&", "").strip()
    return text or widget.accessibleName() or widget.objectName() or ""


def controls(page: QWidget) -> Iterator[QWidget]:
    """Every user control below *page* (without the internal parts of compound Qt controls)."""
    for widget in page.findChildren(QWidget):                # one tree walk instead of one per control type
        if isinstance(widget, CONTROL_TYPES) and not is_internal(widget):
            yield widget


def _option_tip(widget: QWidget) -> str:
    node: Optional[QWidget] = widget
    while node is not None:
        option_id = node.property("option_id")
        if option_id:
            rec = load_catalogue().find(str(option_id))
            if rec is not None:
                return rows.rich_tooltip(rec)
        node = node.parentWidget()
    return ""


def apply_control_tips(page: Any) -> int:
    """Set a tooltip on every control of *page* that has none. Returns the number of tooltips set."""
    key = getattr(page, "PAGE_KEY", "") or ""
    done = 0
    everything = page.findChildren(QWidget)
    for field in everything:                                 # path fields: the explanation also goes on the edit box
        if not isinstance(field, COMPOSITES):
            continue
        if getattr(field, "_explanation", None) or (isinstance(field, PathListField) and field.toolTip()):
            continue
        tip = _option_tip(field)
        if tip:
            field.set_explanation(tip)
            done += 1
    for widget in everything:
        if not isinstance(widget, CONTROL_TYPES) or is_internal(widget):
            continue
        own = widget.toolTip() or ""
        if widget.property("option_id") and not tooltips.has_what(own):
            tip = _option_tip(widget)                         # a catalogue option: the full four-part text, keeping a short note
            if tip:
                note = tooltips.plain_text(own) if own.strip() else ""
                widget.setToolTip(tooltips.with_note(tip, "Note", note) if note else tip)
                done += 1
            continue
        if effective_tip(widget):
            continue
        caption = "section header" if widget.objectName() == "sectionHeader" else caption_of(widget)
        tip = _option_tip(widget) or controltips.tooltip_for(key, caption)
        if tip:
            widget.setToolTip(tip)
            done += 1
    return done


def uncovered(page: QWidget, navigation: frozenset = frozenset()) -> List[str]:
    """Descriptions of the controls of *page* that show no tooltip (navigation captions excepted)."""
    out: List[str] = []
    for widget in controls(page):
        if isinstance(widget, (QTextEdit, QPlainTextEdit)) and widget.isReadOnly():
            continue                                         # a read-only display, not a control
        if isinstance(widget, QAbstractButton) and caption_of(widget) in navigation:
            continue
        if not effective_tip(widget):
            out.append("%s: %s (%s)" % (getattr(page, "PAGE_KEY", ""), caption_of(widget), type(widget).__name__))
    return out
