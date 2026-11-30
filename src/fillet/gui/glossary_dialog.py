"""GlossaryDialog -- searchable plain-language glossary window (W13). Data: fillet.glossary.GLOSSARY."""
from __future__ import annotations

import html
from typing import Optional

from qtpy.QtCore import Qt
from qtpy.QtWidgets import QDialog, QHBoxLayout, QLineEdit, QListWidget, QListWidgetItem, QTextBrowser, QVBoxLayout

from ..glossary import GLOSSARY, all_ids, definition, display_term

_BG = "#131a28"
_FG = "#e6edf3"


def definition_html(term_id: str) -> str:
    """Rich text for one entry (term heading + definition)."""
    from .theme_sync import remap_stylesheet as _rm   # W33: follows the active theme (identity under Dark Navy)
    return _rm(f'<div style="font-size:12pt; font-weight:bold; color:#8cc4f0;">{html.escape(display_term(term_id))}</div>'
               f'<div style="font-size:10pt; margin-top:6px; color:{_FG};">{html.escape(definition(term_id))}</div>')


class GlossaryDialog(QDialog):
    """Non-modal window: filter box, term list, definition pane."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Glossary: plain-language definitions")
        self.setWindowFlags(Qt.Tool | Qt.WindowCloseButtonHint)
        self.setModal(False)
        self.setObjectName("GlossaryDialog")
        self.setStyleSheet(f"QDialog#GlossaryDialog {{ background:{_BG}; }} QListWidget, QTextBrowser, QLineEdit "
                           f"{{ background:#0f1522; color:{_FG}; border:1px solid #2c3a4a; font-size:10pt; }}"
                           "QListWidget::item:selected { background:#1d3550; }")
        self.resize(640, 420)
        self._filter = QLineEdit()
        self._filter.setPlaceholderText("Filter terms (for example: posterior, UDG, gini) ...")
        self._filter.textChanged.connect(self._refill)
        self._list = QListWidget()
        self._list.setMaximumWidth(230)
        self._list.currentItemChanged.connect(self._on_current)
        self._view = QTextBrowser()
        self._view.setOpenLinks(False)
        row = QHBoxLayout()
        row.addWidget(self._list)
        row.addWidget(self._view, 1)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(8, 8, 8, 8)
        lay.addWidget(self._filter)
        lay.addLayout(row, 1)
        self._refill("")

    def _refill(self, text: str) -> None:
        t = (text or "").strip().lower()
        cur = self.current_term()
        self._list.blockSignals(True)
        self._list.clear()
        for tid in all_ids():
            term, aliases, d = GLOSSARY[tid]
            if t and t not in term.lower() and not any(t in a for a in aliases) and t not in d.lower():
                continue
            it = QListWidgetItem(term)
            it.setData(Qt.UserRole, tid)
            self._list.addItem(it)
        self._list.blockSignals(False)
        if self._list.count():
            self.select(cur if cur and self._find_row(cur) >= 0 else self._list.item(0).data(Qt.UserRole))
        else:
            from .theme_sync import remap_stylesheet as _rm
            self._view.setHtml(_rm('<div style="color:#7890a0;">No matching term.</div>'))

    def _find_row(self, term_id: str) -> int:
        for r in range(self._list.count()):
            if self._list.item(r).data(Qt.UserRole) == term_id:
                return r
        return -1

    def _on_current(self, item, _prev=None) -> None:
        if item is not None:
            self._view.setHtml(definition_html(item.data(Qt.UserRole)))

    def current_term(self) -> Optional[str]:
        it = self._list.currentItem()
        return it.data(Qt.UserRole) if it is not None else None

    def select(self, term_id: str) -> bool:
        """Select (and show) a term; clears the filter when the term is hidden by it. False if unknown."""
        if term_id not in GLOSSARY:
            return False
        r = self._find_row(term_id)
        if r < 0:
            self._filter.setText("")
            r = self._find_row(term_id)
        self._list.setCurrentRow(r)
        self._view.setHtml(definition_html(term_id))
        return True

    def term_count(self) -> int:
        return self._list.count()
