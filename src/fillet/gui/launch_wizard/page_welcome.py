"""Welcome page (design 6.1): what Fillet does, the pipeline diagram, what you need, the tools found on this computer, and
ways to open an earlier profile.

Tool detection is ``shutil.which`` (instant, done when the page is first shown and again on "Check tools again"). Versions need
a process per tool, so "Show versions" runs them in a worker. Nothing on this page changes the run; ticking the checklist is a
reminder only.
"""
from __future__ import annotations

import os
from typing import Any, Dict, List, Optional

from qtpy.QtCore import Qt
from qtpy.QtWidgets import (QCheckBox, QFileDialog, QFrame, QGridLayout, QHBoxLayout, QLabel, QMessageBox, QPushButton,
                            QVBoxLayout, QWidget)

from fillet.wizard import helpcore

from . import assets
from .style import GLYPH_ERROR, GLYPH_OK, SPACE_L, SPACE_M, SPACE_S, SPACE_XS, set_property
from .widgets.pipeline_diagram import PipelineDiagram
from .widgets.scroll_page import WizardPageBase
from .workers import TaskRunner

RECENT_SHOWN = 5
LOGO_HEIGHT = 64

CHECKLIST = (
    ("Sequencing reads (FASTQ, BAM or FASTA)", "One or more files per library. Single-end and paired-end reads both work."),
    ("NCBI nt BLAST database (reference sequences)", "RefKing takes the reference sequences from it. It is very large; Set up databases can download it."),
    ("NCBI taxonomy (nodes.dmp and names.dmp)", "Gives taxon names and the tree. Set up databases can download it."),
    ("KrakenUniq screening database", "Used for the fast first pass. Set up databases can build it."),
    ("Optional: a regional plausibility table for your site",
     "Per-sample tables are built automatically when the run starts; a regional table is for offline or repeatable runs."),
)
FLYGUIDE_TIP = ("FlyGuide fetches modern GBIF records for the per-sample plausibility table (it also needs network access "
                "when the run starts). Optional: without it the tables use fossil and pollen records only. Set the "
                "FLYGUIDE_DIR environment variable to its folder (the one holding gbif_query.py) if it is not found.")
NO_DATABASES_NOTE = "No databases yet? Choose Set up databases on the Pre-setup page or the next page."


def _intro_markdown() -> str:
    """The second and third paragraphs of the welcome help page; the first is the page subtitle."""
    text = helpcore.page_markdown("welcome") or ""
    paragraphs = [p.strip() for p in text.split("\n\n") if p.strip()]
    return "\n\n".join(paragraphs[1:3])


class WelcomePage(WizardPageBase):
    PAGE_KEY = "welcome"
    TITLE = "Welcome"
    SUBTITLE = ("Fillet identifies the organisms in ancient DNA reads and checks whether each identification looks "
                "authentic.")
    STAGE = None
    WORKFLOWS = None

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._tasks = TaskRunner(self)
        self.statuses: List[helpcore.ToolStatus] = []
        self._flyguide_found: Any = None
        self.versions: Dict[str, str] = {}
        self._tool_rows: Dict[str, Dict[str, QLabel]] = {}
        lay = self.content_layout()

        # ---- logo and introduction
        top = QHBoxLayout()
        top.setSpacing(SPACE_L)
        self.logo_label = QLabel()
        self.logo_label.setAccessibleName("Fillet logo")
        pm = assets.logo_pixmap(LOGO_HEIGHT)
        if pm is not None:
            self.logo_label.setPixmap(pm)
        else:
            self.logo_label.setVisible(False)
        top.addWidget(self.logo_label, 0, Qt.AlignmentFlag.AlignTop)
        self.intro = QLabel()
        self.intro.setTextFormat(Qt.TextFormat.MarkdownText)
        self.intro.setText(_intro_markdown())
        self.intro.setWordWrap(True)
        self.intro.setAccessibleName("Introduction")
        top.addWidget(self.intro, 1)
        lay.addLayout(top)

        # ---- diagram
        self.diagram = PipelineDiagram()
        self.diagram.stage_activated.connect(self.show_stage_topic)
        lay.addWidget(self.diagram)
        hint = QLabel("Click a stage to read what it does. Stages that your choice of workflow skips are dimmed.")
        hint.setProperty("role", "dim")
        hint.setWordWrap(True)
        lay.addWidget(hint)

        # ---- what you need, and what was found
        lay.addWidget(self._build_checklist())
        lay.addWidget(self._build_tools())

        # ---- profiles
        lay.addWidget(self._build_profiles())
        self.add_stretch()

    # ------------------------------------------------------------------ building

    def _card(self, title: str) -> QFrame:
        frame = QFrame()
        frame.setFrameShape(QFrame.Shape.StyledPanel)
        box = QVBoxLayout(frame)
        box.setContentsMargins(SPACE_M, SPACE_S, SPACE_M, SPACE_S)
        box.setSpacing(SPACE_XS)
        head = QLabel(title)
        head.setProperty("role", "cardTitle")
        head.setTextFormat(Qt.TextFormat.PlainText)
        box.addWidget(head)
        frame.body = box                                   # type: ignore[attr-defined]
        return frame

    def _build_checklist(self) -> QFrame:
        card = self._card("Before you start you need")
        self.checklist: List[QCheckBox] = []
        for text, tip in CHECKLIST:
            box = QCheckBox(text)
            box.setToolTip(tip + " Ticking is only a reminder; nothing is stored.")
            box.setAccessibleName(text)
            self.checklist.append(box)
            card.body.addWidget(box)                       # type: ignore[attr-defined]
        note = QLabel(NO_DATABASES_NOTE)
        note.setProperty("role", "dim")
        note.setWordWrap(True)
        card.body.addWidget(note)                          # type: ignore[attr-defined]
        return card

    def _build_tools(self) -> QFrame:
        card = self._card("Detected on this computer")
        grid = QGridLayout()
        grid.setHorizontalSpacing(SPACE_S)
        grid.setVerticalSpacing(SPACE_XS)
        for row, spec in enumerate(helpcore.TOOLS):
            glyph = QLabel("")
            glyph.setFixedWidth(16)
            glyph.setAccessibleName("%s found" % spec.name)
            name = QLabel(spec.name)
            name.setTextFormat(Qt.TextFormat.PlainText)
            detail = QLabel("")
            detail.setTextFormat(Qt.TextFormat.PlainText)
            detail.setWordWrap(True)
            detail.setProperty("role", "dim")
            detail.setToolTip(spec.purpose[:1].upper() + spec.purpose[1:] + ".")
            name.setToolTip(detail.toolTip())
            grid.addWidget(glyph, row, 0)
            grid.addWidget(name, row, 1)
            grid.addWidget(detail, row, 2)
            self._tool_rows[spec.name] = {"glyph": glyph, "name": name, "detail": detail}
        # FlyGuide is a folder (it holds gbif_query.py), not a program on PATH, so it is not one of helpcore.TOOLS; it
        # is shown as an extra row below the tools and never counts as "needed to run".
        fg_row = len(helpcore.TOOLS)
        fg_glyph = QLabel("")
        fg_glyph.setFixedWidth(16)
        fg_name = QLabel("FlyGuide")
        fg_detail = QLabel("")
        fg_detail.setTextFormat(Qt.TextFormat.PlainText)
        fg_detail.setWordWrap(True)
        fg_detail.setProperty("role", "dim")
        from ..explainer_widgets import set_short_tip
        set_short_tip(fg_detail, "flyguide")
        set_short_tip(fg_name, "flyguide")
        grid.addWidget(fg_glyph, fg_row, 0)
        grid.addWidget(fg_name, fg_row, 1)
        grid.addWidget(fg_detail, fg_row, 2)
        self._flyguide_row = {"glyph": fg_glyph, "name": fg_name, "detail": fg_detail}
        grid.setColumnStretch(2, 1)
        card.body.addLayout(grid)                          # type: ignore[attr-defined]
        self.tools_summary = QLabel("")
        self.tools_summary.setWordWrap(True)
        self.tools_summary.setAccessibleName("Tool summary")
        card.body.addWidget(self.tools_summary)            # type: ignore[attr-defined]
        buttons = QHBoxLayout()
        self.check_button = QPushButton("Check tools again")
        self.check_button.setToolTip("Look for the tools on this computer again")
        self.check_button.setAutoDefault(False)
        self.check_button.clicked.connect(lambda _checked=False: self.refresh_tools_async())
        self.versions_button = QPushButton("Show versions")
        self.versions_button.setToolTip("Ask each tool for its version (runs the tools briefly)")
        self.versions_button.setAutoDefault(False)
        self.versions_button.clicked.connect(self.show_versions)
        buttons.addWidget(self.check_button)
        buttons.addWidget(self.versions_button)
        buttons.addStretch(1)
        card.body.addLayout(buttons)                       # type: ignore[attr-defined]
        return card

    def _build_profiles(self) -> QWidget:
        holder = QWidget()
        box = QVBoxLayout(holder)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(SPACE_XS)
        row = QHBoxLayout()
        self.open_button = QPushButton("Open an existing profile...")
        self.open_button.setToolTip("Open a saved run profile (.fillet_run.toml)")
        self.open_button.setAutoDefault(False)
        self.open_button.clicked.connect(self.open_profile)
        self.import_button = QPushButton("Import a config TOML...")
        self.import_button.setToolTip("Bring the settings of an existing Fillet configuration file into this run")
        self.import_button.setAutoDefault(False)
        self.import_button.clicked.connect(self.prompt_import_config)
        self.tutorial_button = QPushButton("Read the Pre-setup page")
        self.tutorial_button.setToolTip("The three databases and the plausibility table Fillet needs, and how long each takes")
        self.tutorial_button.setAutoDefault(False)
        self.tutorial_button.clicked.connect(lambda _checked=False: self.jump_to_page("tutorial"))
        row.addWidget(self.open_button)
        row.addWidget(self.import_button)
        self.setup_databases_button = QPushButton("Set up databases...")
        self.setup_databases_button.setToolTip("Download and build the databases a run needs, in order")
        self.setup_databases_button.setAutoDefault(False)
        self.setup_databases_button.clicked.connect(lambda _checked=False: self.start_setup("prepare-databases"))
        row.addStretch(1)
        box.addLayout(row)
        row2 = QHBoxLayout()                               # two short rows, so the page fits beside the help panel
        row2.addWidget(self.tutorial_button)
        row2.addWidget(self.setup_databases_button)
        row2.addStretch(1)
        box.addLayout(row2)
        self.recent_row = QHBoxLayout()
        self.recent_label = QLabel("Recent:")
        self.recent_label.setProperty("role", "dim")
        self.recent_row.addWidget(self.recent_label)
        self.recent_row.addStretch(1)
        self.recent_buttons: List[QPushButton] = []
        box.addLayout(self.recent_row)
        return holder

    def start_setup(self, kind: str) -> bool:
        """Open a set-up flow (``prepare-databases``) in the window this page belongs to."""
        wizard = self.wizard()
        return bool(wizard is not None and hasattr(wizard, "start_setup") and wizard.start_setup(kind))

    # ------------------------------------------------------------------ help

    def show_stage_topic(self, topic: str) -> None:
        """A click on a diagram box: show that stage's manual excerpt in the help panel (opening it when collapsed)."""
        if self.help_collapsed():
            self.set_help_collapsed(False)
        self.help_panel.show_topic(topic)

    # ------------------------------------------------------------------ tools

    def refresh_tools(self) -> List[helpcore.ToolStatus]:
        """Look the tools up and redraw the list (synchronous: for callers that need the result at once).
        The page itself uses :meth:`refresh_tools_async`, which keeps the GUI thread free."""
        self._apply_statuses(helpcore.detect_tools(), self._lookup_flyguide())
        return self.statuses

    def refresh_tools_async(self) -> None:
        """Look the tools (and the FlyGuide folder) up in a worker thread, then redraw the list."""
        self.check_button.setEnabled(False)
        self._tasks.submit("tools", lambda: (helpcore.detect_tools(), self._lookup_flyguide()), self._on_tools_detected)

    def _on_tools_detected(self, result: Any, error: Optional[str]) -> None:
        self.check_button.setEnabled(True)
        if error or not isinstance(result, tuple):
            self.tools_summary.setText("%s Tools could not be looked up%s" % (GLYPH_ERROR, (": " + error) if error else "."))
            return
        self._apply_statuses(result[0], result[1])

    @staticmethod
    def _lookup_flyguide() -> Any:
        try:
            from fillet.wizard import sitegeo
            return sitegeo.flyguide_dir()
        except Exception:                                  # a broken lookup must not break the Welcome page
            return None

    def _needed_missing(self) -> List[str]:
        """Tools this run needs that were not found. With a run state this uses the same rule as the readiness
        checks (``helpcore.tool_needed``); fastp is only missing for good when AdapterRemoval is absent too."""
        state = self._state
        if state is None:
            return helpcore.missing_required(self.statuses)
        workflow = getattr(state, "workflow", "batch")

        def option(key: str) -> Any:
            try:
                return state.get_option(key)
            except Exception:                              # noqa: BLE001 - an unknown id is simply "not set"
                return (getattr(state, "options", None) or {}).get(key)

        found = {s.name for s in self.statuses if s.found}
        out = []
        for st in self.statuses:
            if st.found or not helpcore.tool_needed(st.name, workflow, option):
                continue
            if st.name == "fastp" and "AdapterRemoval" in found:
                continue
            out.append(st.name)
        return out

    def _apply_statuses(self, statuses: List[helpcore.ToolStatus], flyguide: Any) -> None:
        self.statuses = list(statuses)
        self._flyguide_found = flyguide
        for st in self.statuses:
            if not st.found:
                self.versions.pop(st.name, None)
            row = self._tool_rows.get(st.name)
            if row is None:
                continue
            if st.found:
                row["glyph"].setText(GLYPH_OK)
                detail = self.versions.get(st.name) or (st.purpose[:1].upper() + st.purpose[1:])
                row["detail"].setText(detail)
                row["detail"].setToolTip("%s\n%s" % (st.path, st.purpose))
                set_property(row["glyph"], "role", "")
            else:
                text = helpcore.fallback_text(st.name, self.statuses)
                row["glyph"].setText(GLYPH_ERROR)
                row["detail"].setText("not found: %s" % text)
                row["detail"].setToolTip(st.purpose[:1].upper() + st.purpose[1:] + ".")
                set_property(row["glyph"], "role", "error" if st.name in self._needed_missing() else "dim")
            row["glyph"].setAccessibleName("%s %s" % (st.name, "found" if st.found else "not found"))
        self._refresh_flyguide(flyguide)
        missing = self._needed_missing()
        if missing:
            self.tools_summary.setText("%s Not found, but needed to run: %s. You can still prepare a run here; "
                                       "install them on the computer that will run it." % (GLYPH_ERROR, ", ".join(missing)))
            set_property(self.tools_summary, "role", "warn")
        else:
            self.tools_summary.setText("%s Every tool needed for this run was found." % GLYPH_OK)
            set_property(self.tools_summary, "role", "dim")

    def _refresh_flyguide(self, found: Any = None) -> None:
        """The FlyGuide row: found (with its folder) or what happens without it. Never raises."""
        row = getattr(self, "_flyguide_row", None)
        if row is None:
            return
        if found:
            row["glyph"].setText(GLYPH_OK)
            row["detail"].setText(str(found))
            set_property(row["glyph"], "role", "")
        else:
            row["glyph"].setText(GLYPH_ERROR)
            row["detail"].setText("not found: %s" % helpcore.fallback_text("FlyGuide", self.statuses))
            set_property(row["glyph"], "role", "dim")
        row["glyph"].setAccessibleName("FlyGuide %s" % ("found" if found else "not found"))

    def tool_row(self, name: str) -> Dict[str, QLabel]:
        return self._tool_rows[name]

    def show_versions(self) -> None:
        """Ask each found tool for its version in a worker thread (the GUI stays responsive)."""
        if not self.statuses:
            self.refresh_tools()
        statuses = list(self.statuses)
        self.versions_button.setEnabled(False)
        self.versions_button.setText("Looking up versions...")
        self._tasks.submit("tool_versions", lambda: helpcore.tool_versions(statuses), self._on_versions)

    def _on_versions(self, result: Any, error: Optional[str]) -> None:
        self.versions_button.setEnabled(True)
        self.versions_button.setText("Show versions")
        if error or not isinstance(result, dict):
            self.tools_summary.setText("Versions could not be read%s" % ((": " + error) if error else "."))
            return
        self.versions = dict(result)
        self._apply_statuses(self.statuses, self._flyguide_found)

    # ------------------------------------------------------------------ profiles

    def open_profile(self) -> None:
        wizard = self.wizard()
        if wizard is not None and hasattr(wizard, "prompt_open_profile"):
            wizard.prompt_open_profile()

    def choose_config_file(self) -> str:
        """Ask for a configuration file (replaced in tests)."""
        start = os.getcwd()
        path, _ = QFileDialog.getOpenFileName(self, "Import a Fillet configuration file", start,
                                              "TOML files (*.toml);;All files (*)")
        return path

    def inform(self, title: str, text: str) -> None:
        """Show a message (replaced in tests)."""
        QMessageBox.information(self, title, text)

    def prompt_import_config(self) -> None:
        path = self.choose_config_file()
        if path:
            self.import_config(path)

    def import_config(self, path: str) -> Optional[List[Any]]:
        """Merge a Fillet ``--config`` file into the run. Returns the import messages, or None when the file cannot be read."""
        from fillet.wizard.profile import ProfileError, import_config_toml
        if self._state is None:
            return None
        try:
            messages = import_config_toml(self._state, path)
        except ProfileError as exc:
            self.inform("Cannot import", str(exc))
            return None
        wizard = self.wizard()
        if wizard is not None and hasattr(wizard, "invalidate_page_cache"):
            wizard.invalidate_page_cache()
        self.emit_changed("config")
        lines = ["%s: %s" % (getattr(m, "severity", ""), getattr(m, "text", m)) for m in messages[:8]]
        more = len(messages) - len(lines)
        body = "\n".join(lines) if lines else "The file was read; nothing needed to change."
        if more > 0:
            body += "\n(and %d more)" % more
        self.inform("Configuration imported", body)
        return list(messages)

    def refresh_recent(self) -> List[str]:
        """Rebuild the row of recently opened profiles (newest first)."""
        from .window import recent_profiles
        for button in self.recent_buttons:
            self.recent_row.removeWidget(button)
            button.deleteLater()
        self.recent_buttons = []
        paths = [p for p in recent_profiles() if p][:RECENT_SHOWN]
        self.recent_label.setVisible(bool(paths))
        for path in paths:
            name = os.path.basename(path)
            for suffix in (".fillet_run.toml", ".toml"):
                if name.endswith(suffix):
                    name = name[:-len(suffix)]
                    break
            button = QPushButton(name or path)
            button.setProperty("linkButton", True)
            button.setCursor(Qt.CursorShape.PointingHandCursor)
            button.setToolTip(path)
            button.setAccessibleName("Open recent profile %s" % name)
            button.setAutoDefault(False)
            button.clicked.connect(lambda _checked=False, p=path: self._open_recent(p))
            self.recent_row.insertWidget(self.recent_row.count() - 1, button)      # before the closing stretch
            self.recent_buttons.append(button)
        return paths

    def _open_recent(self, path: str) -> None:
        wizard = self.wizard()
        if wizard is not None and hasattr(wizard, "open_profile"):
            wizard.open_profile(path)

    # ------------------------------------------------------------------ the page contract

    def set_state(self, state: Any) -> None:
        self._state = state
        self.diagram.set_workflow(getattr(state, "workflow", "batch"), getattr(state, "options", None))
        self.refresh_recent()
        if not self.statuses:
            self.refresh_tools_async()
        else:
            self._apply_statuses(self.statuses, self._flyguide_found)       # the run may now need other tools

    def get_state(self, state: Any) -> None:
        self._state = state

    def showEvent(self, event: Any) -> None:  # noqa: N802
        super().showEvent(event)
        if self.in_transit():
            return
        if self._state is not None:
            self.diagram.set_workflow(getattr(self._state, "workflow", "batch"), getattr(self._state, "options", None))
        if not self.statuses:
            self.refresh_tools_async()
