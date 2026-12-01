"""Review page (design 6.10): everything the run will do, checked, before anything is saved.

Cards: Summary (workflow, libraries, databases with their registry ids and snapshot dates, threads, output), Validation
(the cheap and medium results the window already has, a "Run full check" button for the slow tier, each finding with a
Go to button), Changed from default (with the catalogue's reason for each), and collapsible previews rendered by the
same functions that write the files (command, run profile, config TOML, launch script). A facts line gives input size and
free disk space. Nothing is written here.
"""
from __future__ import annotations

from typing import Any, List, Optional

from qtpy.QtCore import Qt
from qtpy.QtWidgets import QGroupBox, QHBoxLayout, QLabel, QPushButton, QVBoxLayout, QWidget

from fillet.wizard import emit, reviewmodel as rm
from fillet.wizard.issues import ALL_TIERS

from .style import SPACE_M, SPACE_S, set_property
from .widgets.issue_list import IssueList, scrolled
from .widgets.preview_box import PreviewBox
from .widgets.scroll_page import WizardPageBase
from .workers import LoadingOverlay, TaskRunner


CHANGED_COLLAPSE_AT = 8


def _label(text: str = "", *, role: str = "", wrap: bool = True) -> QLabel:
    label = QLabel(text)
    label.setTextFormat(Qt.TextFormat.PlainText)
    label.setWordWrap(wrap)
    label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    if role:
        label.setProperty("role", role)
    return label


class ReviewPage(WizardPageBase):
    PAGE_KEY = "review"
    TITLE = "Review"
    SUBTITLE = "Check everything before you save."
    STAGE = None
    WORKFLOWS = None

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._report: Any = None
        self._full = False
        self._full_fp = ""
        self._tasks = TaskRunner(self)
        self._overlay: Optional[LoadingOverlay] = None
        self.facts_text = ""
        lay = self.content_layout()

        self.summary_box = QGroupBox("Summary")
        self.summary_layout = QVBoxLayout(self.summary_box)
        self.summary_labels: List[QLabel] = []
        lay.addWidget(self.summary_box)

        self.validation_box = QGroupBox("Validation")
        vlay = QVBoxLayout(self.validation_box)
        head = QHBoxLayout()
        self.counts_label = _label("Checking ...", wrap=False)
        self.counts_label.setAccessibleName("Validation counts")
        self.full_button = QPushButton("Run full check (slow)")
        self.full_button.setAutoDefault(False)
        self.full_button.setToolTip("Also read the NT snapshot date from the BLAST database and collect tool versions")
        self.full_button.clicked.connect(lambda _checked=False: self.run_full_check())
        head.addWidget(self.counts_label, 1)
        head.addWidget(self.full_button)
        vlay.addLayout(head)
        self.scope_label = _label("", role="dim")
        vlay.addWidget(self.scope_label)
        self.issues = IssueList()
        self.issues.set_empty_text("Nothing to report.")
        self.issues.go_to.connect(self._on_go_to)
        vlay.addWidget(scrolled(self.issues, 320))
        lay.addWidget(self.validation_box)

        self.readiness_box = QGroupBox("Launch readiness")
        rlay = QVBoxLayout(self.readiness_box)
        self.readiness_summary = _label("Checking this computer ...")
        self.readiness_summary.setAccessibleName("Launch readiness summary")
        rlay.addWidget(self.readiness_summary)
        self.readiness_network_note = _label(
            "When plausibility is per-sample, these checks send one short request to GBIF (api.gbif.org, 4 second limit) "
            "to see whether it answers. To switch that off, set FILLET_WIZARD_NO_NETWORK_PROBE=1 before starting Fillet.",
            role="dim")
        self.readiness_network_note.setAccessibleName("Launch readiness network note")
        rlay.addWidget(self.readiness_network_note)
        self.readiness_body = QWidget()
        self.readiness_layout = QVBoxLayout(self.readiness_body)
        self.readiness_layout.setContentsMargins(0, 0, 0, 0)
        rlay.addWidget(self.readiness_body)
        self.readiness_labels: List[QLabel] = []
        self.readiness_checks: List[Any] = []
        lay.addWidget(self.readiness_box)

        self.changed_box = QGroupBox("Changed from default")
        cbox = QVBoxLayout(self.changed_box)
        self._changed_open = False
        self.changed_toggle = QPushButton("")
        self.changed_toggle.setAutoDefault(False)
        self.changed_toggle.setToolTip("Shows or hides the list of settings that differ from the default.")
        set_property(self.changed_toggle, "linkButton", True)
        self.changed_toggle.setCursor(Qt.CursorShape.PointingHandCursor)
        self.changed_toggle.clicked.connect(lambda _checked=False: self.set_changed_open(not self._changed_open))
        cbox.addWidget(self.changed_toggle, 0, Qt.AlignmentFlag.AlignLeft)
        self.changed_body = QWidget()
        self.changed_layout = QVBoxLayout(self.changed_body)
        self.changed_layout.setContentsMargins(0, 0, 0, 0)
        cbox.addWidget(self.changed_body)
        self.changed_labels: List[QLabel] = []
        self.changed_rows: List[Any] = []
        lay.addWidget(self.changed_box)

        self.previews = {
            "command": PreviewBox("Command (exact)"),
            "profile": PreviewBox("Run profile preview"),
            "config": PreviewBox("Config TOML preview"),
            "script": PreviewBox("Launch script preview"),
        }
        self.previews["profile"].header.setToolTip("Rendered by the same writer that saves the file")
        self.previews["config"].header.setToolTip("Only written when scoring settings were changed")
        for box in self.previews.values():
            lay.addWidget(box)

        self.facts_box = QGroupBox("Disk and input size")
        flay = QVBoxLayout(self.facts_box)
        self.facts_label = _label("")
        flay.addWidget(self.facts_label)
        lay.addWidget(self.facts_box)
        self.add_stretch()

    # ------------------------------------------------------------------ page contract

    def set_state(self, state: Any) -> None:
        self._state = state
        self.refresh()

    def get_state(self, state: Any) -> None:
        self._state = state

    def _fingerprint(self) -> str:
        wizard = self.wizard()
        return wizard.fingerprint() if wizard is not None and hasattr(wizard, "fingerprint") else ""

    def on_report(self, report: Any) -> None:
        # A quick report for the very state the full check ran on must not replace the fuller result.
        if self._full and self._full_fp == self._fingerprint():
            return
        self._full = False
        self._show_report(report)

    def refresh(self) -> None:
        """Rebuild the summary, the changed list, the previews and the facts from the current state."""
        state = self._state
        if state is None:
            return
        wizard = self.wizard()
        sheet = getattr(wizard, "sheet", None)
        self._fill_summary(state, sheet)
        self._fill_changed(state)
        self._fill_previews(state, sheet)
        self._start_facts(state, sheet)
        self._start_readiness(state)
        if wizard is not None and getattr(wizard, "report", None) is not None and self._report is None:
            self._show_report(wizard.report)

    # ------------------------------------------------------------------ cards

    def _fill_summary(self, state: Any, sheet: Any) -> None:
        for label in self.summary_labels:
            label.setParent(None)
            label.deleteLater()
        self.summary_labels = []
        for line in rm.summary_lines(state, sheet):
            label = _label(line)
            self.summary_layout.addWidget(label)
            self.summary_labels.append(label)
        self.summary_text = "\n".join(l.text() for l in self.summary_labels)

    def _fill_changed(self, state: Any) -> None:
        for label in self.changed_labels:
            label.setParent(None)
            label.deleteLater()
        self.changed_labels = []
        rows = rm.changed_rows(state)
        self.changed_box.setTitle("Changed from default (%d)" % len(rows))
        if not rows:
            rows_text = ["None. This run uses Fillet's validated default settings."]
        else:
            rows_text = [rm.changed_text(r) for r in rows]
        for text in rows_text:
            label = _label(text)
            self.changed_layout.addWidget(label)
            self.changed_labels.append(label)
        self.changed_rows = rows
        self._sync_changed_visibility()

    def changed_collapsible(self) -> bool:
        return len(self.changed_rows) > CHANGED_COLLAPSE_AT

    def set_changed_open(self, opened: bool) -> None:
        self._changed_open = bool(opened)
        self._sync_changed_visibility()

    def _sync_changed_visibility(self) -> None:
        """A long list of changes starts closed (the box title already counts them); a short one is always shown."""
        collapsible = self.changed_collapsible()
        self.changed_toggle.setVisible(collapsible)
        self.changed_body.setVisible(not collapsible or self._changed_open)
        if collapsible:
            n = len(self.changed_rows)
            self.changed_toggle.setText("Hide the list" if self._changed_open else "Show all %d changes" % n)

    def preview_folder(self) -> str:
        wizard = self.wizard()
        if wizard is not None and hasattr(wizard, "current_save_folder"):
            return wizard.current_save_folder()
        return emit.artifact_folder(self._state)

    def _fill_previews(self, state: Any, sheet: Any) -> None:
        from fillet.wizard import launch
        folder = self.preview_folder()
        try:
            texts = launch.render_artifacts(state, folder, sheet=sheet)
            inv = emit.build_invocation(state, folder=folder, sheet=sheet)
            command = emit.shell_command_text(inv)
        except Exception as exc:        # noqa: BLE001 - shown in place of the preview
            for box in self.previews.values():
                box.set_text("Cannot be built yet: %s" % exc)
            self.artifact_texts = {}
            return
        self.artifact_texts = texts
        self.previews["command"].set_text(command)
        profile = next((t for n, t in texts.items() if n.endswith(".fillet_run.toml")), "")
        config = next((t for n, t in texts.items() if n.endswith(".config.toml")), "")
        script = next((t for n, t in texts.items() if n.endswith(".sh")), "")
        self.previews["profile"].set_text(profile)
        self.previews["config"].set_text(config or "No scoring settings were changed, so no config file is written.")
        self.previews["script"].set_text(script)

    def _start_facts(self, state: Any, sheet: Any) -> None:
        folder = self.preview_folder()
        self._tasks.submit("facts", lambda: rm.disk_and_input_facts(state, folder, sheet), self._on_facts)

    def _on_facts(self, facts: Any, error: Optional[str]) -> None:
        self.facts_text = (facts or {}).get("text", "") if error is None else "%s Runtime estimate: not available yet." % error
        self.facts_label.setText(self.facts_text)

    # ------------------------------------------------------------------ launch readiness

    READINESS_MARK = {"blocker": "BLOCKER", "warn": "Warning", "note": "Note", "ok": "OK"}

    def _start_readiness(self, state: Any) -> None:
        import copy
        from fillet.wizard import plauscheck, readiness
        snapshot, folder = copy.deepcopy(state), self.preview_folder()
        # W96: the GBIF reachability probe is bounded by its own timeout, so the worker never hangs.
        self._tasks.submit("readiness", lambda: readiness.run_checks(snapshot, folder=folder,
                                                                     network_probe=plauscheck.default_network_probe),
                           self._on_readiness)

    def _on_readiness(self, checks: Any, error: Optional[str]) -> None:
        from fillet.wizard import readiness
        for label in self.readiness_labels:
            label.setParent(None)
            label.deleteLater()
        self.readiness_labels = []
        if error is not None:
            self.readiness_checks = []
            self.readiness_summary.setText("The launch checks could not run: %s" % error)
            return
        self.readiness_checks = list(checks or [])
        self.readiness_summary.setText(readiness.summary_line(self.readiness_checks))
        set_property(self.readiness_summary, "role", "error" if readiness.blockers(self.readiness_checks) else (
            "warn" if readiness.warnings(self.readiness_checks) else ""))
        for check in self.readiness_checks:
            label = _label("%s  %s" % (self.READINESS_MARK.get(check.status, check.status), check.text),
                           role={"blocker": "error", "warn": "warn"}.get(check.status, "dim" if check.status == "ok" else ""))
            self.readiness_layout.addWidget(label)
            self.readiness_labels.append(label)

    # ------------------------------------------------------------------ validation card

    def _show_report(self, report: Any) -> None:
        self._report = report
        if report is None:
            self.counts_label.setText("Validation is not available.")
            self.issues.set_issues([])
            return
        e, w, i = rm.severity_counts(report)
        self.counts_label.setText("%d error%s   %d warning%s   %d note%s" % (
            e, "" if e == 1 else "s", w, "" if w == 1 else "s", i, "" if i == 1 else "s"))
        set_property(self.counts_label, "role", "error" if e else ("warn" if w else ""))
        self.scope_label.setText("Full check (all tiers)." if self._full else
                                 "Quick checks (files, databases, settings). The full check also reads the NT snapshot date and tool versions.")
        self.issues.set_issues(list(report.issues))

    def report(self) -> Any:
        return self._report

    def run_full_check(self) -> None:
        wizard = self.wizard()
        if wizard is None or not hasattr(wizard, "validate_async"):
            return
        self.full_button.setEnabled(False)
        if self._overlay is None:
            self._overlay = LoadingOverlay(self)
        self._overlay.show_text("Running the full check ...")
        wizard.validate_async("review_full", ALL_TIERS, self._on_full, folder=self.preview_folder())

    def _on_full(self, report: Any, error: Optional[str]) -> None:
        if self._overlay is not None:
            self._overlay.hide()
        self.full_button.setEnabled(True)
        if error is not None or report is None:
            self.scope_label.setText("The full check failed: %s" % (error or "no result"))
            return
        self._full = True
        self._full_fp = self._fingerprint()
        self._show_report(report)

    def _on_go_to(self, page: str, field: str, row: int) -> None:
        wizard = self.wizard()
        if wizard is not None and hasattr(wizard, "go_to_issue"):
            wizard.go_to_issue(page, field, row)
