"""Base class for pages made of setting rows (Plausibility, Key decisions, Advanced, Compute).

It owns the shared plumbing: building a row for a record (wired to the help panel and to the page), keeping a map of
the rows, redrawing them from the state, handing each row the validation issues of its field, and the confirmation
dialog used by the bulk actions (a method, so tests can replace it).
"""
from __future__ import annotations

from typing import Any, Dict, Iterable, List, Mapping, Optional

from qtpy.QtWidgets import QMessageBox, QWidget

from fillet.wizard import optionrows as rows

from .scroll_page import WizardPageBase
from .setting_row import SettingRow


class RowPageBase(WizardPageBase):
    """A wizard page whose editors are :class:`SettingRow` widgets bound to the shared state."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._report: Any = None
        self._row_map: Dict[str, SettingRow] = {}
        self._defaults: Optional[Mapping[str, Any]] = None

    # ------------------------------------------------------------------ rows

    def make_row(self, record: Any, *, show_why: bool = False) -> SettingRow:
        """Create the row of *record*, wire it and register its editor for click-to-jump from the validation list."""
        row = SettingRow(record, self._state, show_why=show_why, defaults=self._defaults)
        row.state_changed.connect(self._on_row_changed)
        row.help_requested.connect(self.show_option_help)
        if self._report is not None:
            row.set_issues(self._report.for_field(record.id))
        self._row_map[record.id] = row
        self.register_field(record.id, row.editor())
        self.mark_polish_dirty()
        return row

    def row(self, option_id: str) -> Optional[SettingRow]:
        return self._row_map.get(option_id)

    def row_ids(self) -> List[str]:
        return list(self._row_map)

    def refresh_rows(self, ids: Optional[Iterable[str]] = None) -> None:
        """Redraw the rows named in *ids* (all built rows by default) from the state."""
        if self._state is None:
            return
        self._defaults = self._state.defaults()
        wanted = self._row_map.keys() if ids is None else ids
        for rid in list(wanted):
            row = self._row_map.get(rid)
            if row is not None:
                row.set_state(self._state, self._defaults)

    def _on_row_changed(self, option_id: str) -> None:
        """A row wrote the state: refresh the rows that depend on it, then tell the page and the window."""
        dependents = [rid for rid in rows.dependents_of(option_id) if rid in self._row_map]
        if dependents:
            self.refresh_rows(dependents)
        self.row_changed(option_id)
        self.emit_changed()

    def row_changed(self, option_id: str) -> None:
        """Hook for subclasses: *option_id* was just written (the window is told afterwards)."""

    # ------------------------------------------------------------------ validation

    def on_report(self, report: Any) -> None:
        self._report = report
        for rid, row in self._row_map.items():
            row.set_issues(report.for_field(rid) if report is not None else [])
        self.report_received(report)

    def report_received(self, report: Any) -> None:
        """Hook for subclasses: the window delivered a new validation report (None when validation failed)."""

    # ------------------------------------------------------------------ dialogs

    def confirm(self, title: str, text: str) -> bool:
        """Ask a yes/no question. Replaced in tests."""
        answer = QMessageBox.question(self, title, text, QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                                      QMessageBox.StandardButton.No)
        return answer == QMessageBox.StandardButton.Yes

    def inform(self, title: str, text: str) -> None:
        """Show a message. Replaced in tests."""
        QMessageBox.information(self, title, text)
