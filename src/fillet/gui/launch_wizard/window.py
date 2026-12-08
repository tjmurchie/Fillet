"""``FilletLaunchWizard``: the real ``QWizard`` that hosts the launch-wizard pages.

Everything that decides what is valid, what is written and what it means lives in :mod:`fillet.wizard`
(Qt-free); this class only wires pages to the shared ``WizardState`` and presents the results.

Hooks (state flows through one shared ``WizardState`` object, never a copy):

* ``initializePage(id)``     -> ``page.set_state(state)``, skipped when the state fingerprint is unchanged since
                                that page last synced (page cache, counted in ``cache_hits``).
* ``validateCurrentPage()``  -> ``page.get_state(state)`` then the page's own ``validatePage()``.
* ``cleanupPage(id)``        -> ``page.get_state(state)`` (Back keeps edits).

QWizard quirks handled here: no ``setCurrentId`` (``jump_to`` loops ``next``/``back``), the default button makes
Enter advance the wizard from any line edit (``_disable_default_buttons`` is re-applied on every page change and
in ``showEvent``), ``&`` in user text would become a keyboard mnemonic (``escape_amp``), and Finish is not Save
(a separate Save button writes the files).
"""
from __future__ import annotations

import logging
import os
import platform
import sys
from functools import partial
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

from qtpy.QtCore import QSettings, Qt, QTimer, QUrl, Signal
from qtpy.QtGui import QDesktopServices, QKeySequence
from qtpy.QtWidgets import QApplication, QFileDialog, QMenu, QMessageBox, QWizard

try:
    from qtpy.QtGui import QShortcut
except ImportError:     # pragma: no cover - older qtpy layouts
    from qtpy.QtWidgets import QShortcut

from . import assets, style
from .draft_support import DraftMixin
from .widgets import saved_notice
from .widgets.scroll_page import PlaceholderPage, WizardPageBase
from .widgets.stepper import Stepper
from .workers import TaskRunner, ValidationRunner, busy, lower_switch_interval, state_fingerprint

log = logging.getLogger("fillet.gui.launch_wizard")

SETTINGS_GROUP = "launchWizard"
PROFILE_SUFFIX = ".fillet_run.toml"
PROFILE_FILTER = "Run profiles (*.fillet_run.toml *.toml);;All files (*)"
#: the Save as dialog; replaced by tests (a real file dialog cannot be driven offscreen)
save_dialog: Callable[..., Any] = QFileDialog.getSaveFileName
RECENT_KEY = SETTINGS_GROUP + "/recentProfiles"
RECENT_MAX = 10
SKIP_TUTORIAL_KEY = SETTINGS_GROUP + "/skipTutorial"
MIN_SIZE = (960, 640)            # fits a 1366x768 laptop; the first-run size below is clamped to the screen
DEFAULT_SIZE = (1280, 800)

RUN_WORKFLOWS = ("batch", "metagenome", "classify")
PREPARE = "prepare-databases"
SITE = "prepare-site"
ALL_WORKFLOWS = RUN_WORKFLOWS + (PREPARE, SITE)

# (page id, page key, title, one-line subtitle, pipeline stage to highlight, workflows that show the page)
PAGE_SPECS = (
    (0, "tutorial", "Pre-setup", "The three databases and the plausibility table Fillet needs, and how long each takes.", None, None),
    (1, "welcome", "Welcome", "Fillet identifies the organisms in ancient DNA reads and checks whether each identification looks authentic.",
     None, None),
    (2, "mode", "Mode", "Choose what you want to do and give this run a name.", None, None),
    (5, "prepare_dbs", "Set up databases", "Choose which databases to download or build.", None, (PREPARE,)),
    (6, "site", "Site", "Describe the site and its age; build the plausibility table.", None, (SITE,)),
    (4, "databases", "Databases", "Choose the three databases Fillet uses: NCBI nt, NCBI taxonomy and the KrakenUniq screening database.",
     1, RUN_WORKFLOWS),
    (3, "samples", "Samples", "Tell Fillet which libraries to analyse and load their sample metadata.", 0, RUN_WORKFLOWS),
    (15, "simulation", "Simulation", "Record what was simulated, so Fillet can grade its calls against the truth. Shown only when the "
     "samples are marked as a simulated dataset.", 0, RUN_WORKFLOWS),
    (14, "map", "Map", "Place the samples on a map and set the area the plausibility check covers.", 5, ("batch",)),
    (13, "fossil", "Fossil", "Optional: list the organisms you already know were at the site from the excavation.", 5, RUN_WORKFLOWS),
    (7, "plausibility", "Plausibility", "Weights taxa by how plausible they are for each site and age. On by default; nothing to build unless you "
     "want an offline regional table.", 5, RUN_WORKFLOWS),
    (8, "key-decisions", "Key decisions", "The few choices that change results the most.", 4, RUN_WORKFLOWS),
    (9, "advanced", "Advanced", "Every other setting, with its default and what it does.", None, RUN_WORKFLOWS),
    (10, "compute", "Compute", "How many threads to use and where the results go.", None, RUN_WORKFLOWS),
    (11, "review", "Review", "Check everything before you save.", None, None),
    (12, "launch", "Save and launch", "Write the run profile and launch script.", None, None),
)
PAGE_ORDER = tuple(spec[0] for spec in PAGE_SPECS)
KEY_TO_ID = {spec[1]: spec[0] for spec in PAGE_SPECS}

# Steps 10 to 12 (Compute, Review, Save and launch) have no single Alt+digit left.
EXTRA_STEP_KEYS = ((10, "Alt+0"), (11, "Ctrl+Alt+1"), (12, "Ctrl+Alt+2"))

SHORTCUTS_MARKDOWN = """## Keyboard shortcuts

| Keys | Action |
|---|---|
| Ctrl+PgDown / Ctrl+PgUp | Next / previous step |
| Alt+1 ... Alt+9 | Jump to step 1 ... 9 |
| Alt+0 / Ctrl+Alt+1 / Ctrl+Alt+2 | Jump to step 10 / 11 / 12 |
| Ctrl+S | Save the run files |
| Ctrl+K | Search every setting by name, flag or description |
| Ctrl+F | Filter the settings on the Advanced page |
| F1 | Help for the focused setting |
| F11 | Fill the monitor the wizard is on / back (the window comes back as it was) |
| Esc | Close a pop-up |

Enter inside a text box never moves to the next step.
"""


def _default_page(key: str, title: str, subtitle: str, stage: Any, workflows: Any) -> WizardPageBase:
    """The real page class for *key* when it exists, else a placeholder that names the step."""
    from importlib import import_module
    classes = {
        "tutorial": (".page_tutorial", "TutorialPage"),
        "welcome": (".page_welcome", "WelcomePage"),
        "mode": (".page_mode", "ModePage"),
        "samples": (".page_samples", "SamplesPage"),
        "simulation": (".page_simulation", "SimulationPage"),
        "map": (".page_map", "MapPage"),
        "fossil": (".page_fossil", "FossilPage"),
        "databases": (".page_databases", "DatabasesPage"),
        "prepare_dbs": (".page_prepare_dbs", "PrepareDbsPage"),
        "site": (".page_site", "SitePage"),
        "plausibility": (".page_plausibility", "PlausibilityPage"),
        "key-decisions": (".page_key_decisions", "KeyDecisionsPage"),
        "advanced": (".page_advanced", "AdvancedPage"),
        "compute": (".page_compute", "ComputePage"),
        "review": (".page_review", "ReviewPage"),
        "launch": (".page_launch", "LaunchPage"),
    }
    if key in classes:
        module, name = classes[key]
        return getattr(import_module(module, package=__package__), name)()
    return PlaceholderPage(key, title, subtitle, stage, workflows)


# ---------------------------------------------------------------------------------------- recent profiles

def _as_list(value: Any) -> List[str]:
    if value is None or value == "":
        return []
    if isinstance(value, str):
        return [value]
    return [str(v) for v in value]


def recent_profiles(settings: Optional[QSettings] = None) -> List[str]:
    """Recently saved or opened profile paths, newest first (at most ten)."""
    s = settings or QSettings("TackleBox", "Fillet")
    return _as_list(s.value(RECENT_KEY, []))[:RECENT_MAX]


def add_recent(path: str, settings: Optional[QSettings] = None) -> List[str]:
    """Put *path* first in the recent list (de-duplicated, capped). Returns the new list."""
    s = settings or QSettings("TackleBox", "Fillet")
    path = os.path.abspath(path)
    items = [path] + [p for p in recent_profiles(s) if p != path]
    items = items[:RECENT_MAX]
    s.setValue(RECENT_KEY, items)
    s.sync()
    return items


def skip_tutorial(settings: Optional[QSettings] = None) -> bool:
    """True when the user asked not to see the Pre-setup page first."""
    s = settings or QSettings("TackleBox", "Fillet")
    return str(s.value(SKIP_TUTORIAL_KEY, False)).lower() in ("true", "1")


def set_skip_tutorial(value: bool, settings: Optional[QSettings] = None) -> None:
    s = settings or QSettings("TackleBox", "Fillet")
    s.setValue(SKIP_TUTORIAL_KEY, bool(value))
    s.sync()


# ---------------------------------------------------------------------------------------- the window

class FilletLaunchWizard(DraftMixin, QWizard):
    """The launch wizard window. See the module docstring."""

    draftWritten = Signal(str, bool)        # (time of the draft just written, success); see draft_support
    fullScreenChanged = Signal(bool)        # the real window state changed (keeps the Fill this monitor buttons in step)
    fullScreenNote = Signal(str)            # feedback when the window manager did not do what was asked

    def __init__(self, state: Any = None, profile_path: Optional[str] = None, *, parent: Any = None,
                 pages: Optional[Dict[str, WizardPageBase]] = None,
                 validate_fn: Optional[Callable[..., Any]] = None,
                 theme: Optional[str] = None, log_path: Optional[str] = None) -> None:
        # A plain top-level window (not a Dialog-type one): some window managers refuse to full-screen or maximise a
        # window that announces itself as a dialog, which is what a bare QWizard/QDialog does.
        W = Qt.WindowType
        super().__init__(parent, W.Window | W.WindowTitleHint | W.WindowSystemMenuHint | W.WindowMinMaxButtonsHint
                         | W.WindowCloseButtonHint)
        lower_switch_interval()
        from fillet.wizard.state import WizardState
        self.state: Any = state if state is not None else WizardState()
        self.sheet: Any = None                        # an edited metadata Sheet (None: the file on disk is used)
        self.report: Any = None
        self._dirty = False
        self._force_close = False
        self._visited: set = set()
        self._initialized_id: Optional[int] = None
        self._page_fp: Dict[int, str] = {}
        self.help_settings_cache: Dict[str, Any] = {}   # help panel open state and width, read from QSettings once per window
        self._jump_target: Optional[int] = None   # set while jump_to walks: pages passed on the way do no work
        self._stale_pages: set = set()             # pages passed during a jump that were not filled from the state yet
        self.cache_hits = 0
        self.cache_misses = 0
        self.saved_paths: List[str] = []
        self.last_save_message = ""
        self.save_folder: Optional[str] = None        # where the Save-and-launch page writes (None: the default folder)
        self.open_results_handler: Optional[Callable[[str], None]] = None   # set by a host window that can open a result file
        self._tasks = TaskRunner(self)
        from fillet.wizard import manifest_run
        self._tasks.submit("tool-versions", manifest_run.prefetch_tool_versions, lambda _result, _error: None)  # warms the cache the save reads
        self._init_drafts()
        self.set_state_calls: Dict[int, int] = {}
        self._step_signature: tuple = ()
        self._subflow: Optional[Dict[str, Any]] = None   # the run set aside while a set-up flow opened from it is showing
        self._pending_next: Optional[int] = None
        self._entering_setup = False
        self.pages: Dict[int, WizardPageBase] = {}
        self.theme = style.apply_to(self, theme)

        assets.apply_window_icon(self)
        self.setWizardStyle(QWizard.WizardStyle.ModernStyle)
        self.setOption(QWizard.WizardOption.NoBackButtonOnStartPage, True)
        self.setOption(QWizard.WizardOption.NoDefaultButton, True)
        self.setMinimumSize(*MIN_SIZE)
        self._restore_geometry()

        overrides = pages or {}
        for pid, key, title, subtitle, stage, workflows in PAGE_SPECS:
            page = overrides.get(key) or _default_page(key, title, subtitle, stage, workflows)
            self.pages[pid] = page
            self.setPage(pid, page)
            page.state_changed.connect(self._on_state_changed)
            if hasattr(page, "sync_full_screen"):
                self.fullScreenChanged.connect(page.sync_full_screen)
            if hasattr(page, "show_full_screen_note"):
                self.fullScreenNote.connect(page.show_full_screen_note)

        self.stepper = Stepper(self._title_of_key)
        self.stepper.jump_requested.connect(self.jump_to)
        self.stepper.return_requested.connect(self.return_from_setup)
        self.stepper.validation.issue_activated.connect(self._on_issue_activated)
        self.stepper.search_changed.connect(self._on_search_changed)
        self.stepper.search_activated.connect(self.go_to_setting)
        self.stepper.set_log_path(log_path)
        self.setSideWidget(self.stepper)

        self.runner = ValidationRunner(self, self._snapshot, validate_fn)
        self.runner.started.connect(self.stepper.validation.set_pending)
        self.runner.finished.connect(self._on_report)
        self.runner.failed.connect(self._on_validation_failed)

        self._build_buttons()
        self._build_shortcuts()
        self.currentIdChanged.connect(self._on_current_id_changed)
        self._refresh_steps()
        self._update_title()

        self._wire_setup_flows()
        self._start_page()
        if profile_path:
            self.open_profile(profile_path)

    # ------------------------------------------------------------------ set-up flows

    # flow -> (Mode-page mode, state name, page key it opens on)
    SETUP_FLOWS = {"prepare-databases": ("prepare", "databases", "prepare_dbs"), "prepare-site": ("site", "site", "site")}

    def _wire_setup_flows(self) -> None:
        """Connect the Pre-setup page's two set-up buttons to the flows this window offers."""
        page = self.pages.get(KEY_TO_ID["tutorial"])
        if page is None or not hasattr(page, "set_setup_flows_available"):
            return
        page.setupDatabasesRequested.connect(lambda: self.start_setup("prepare-databases"))
        page.setupSiteRequested.connect(lambda: self.start_setup("prepare-site"))
        page.set_setup_flows_available("prepare-databases" in self.SETUP_FLOWS, "prepare-site" in self.SETUP_FLOWS)

    SETUP_TITLES = {"prepare-databases": "SET UP DATABASES", "prepare-site": "SET UP A SITE"}
    SUBFLOW_HIDDEN = (0, 1, 2)          # Pre-setup, Welcome, Mode are not steps of a set-up opened from inside a run

    def in_setup_subflow(self) -> bool:
        """True while a set-up flow opened from a run is showing; the run being set up is kept aside, untouched."""
        return self._subflow is not None

    def setup_origin_id(self) -> Optional[int]:
        return self._subflow["origin"] if self._subflow is not None else None

    def origin_run(self) -> Optional[Dict[str, Any]]:
        """The run kept aside while a set-up flow is showing: ``{"state": ..., "sheet": ...}``, or None outside a flow."""
        if self._subflow is None:
            return None
        return {"state": self._subflow["state"], "sheet": self._subflow["sheet"]}

    def start_setup(self, kind: str, site: Optional[Dict[str, Any]] = None) -> bool:
        """Open a set-up flow as a side task of the current page: the run being set up is kept, not replaced.

        The step list becomes the flow's own (labelled, with a Back-to-<page> button); Back and that button return to the page
        the flow was opened from with every value exactly as it was. Returns False when the flow is unknown, a run started in
        this window is still going, or the flow cannot start.
        """
        flow = self.SETUP_FLOWS.get(kind)
        if flow is None or not self.ask_stop_run_for_new_state():
            return False
        if self._subflow is not None:
            self.return_from_setup()
        mode, name, key = flow
        if self.currentId() < 0:                    # the wizard has not been started yet: begin on its first page
            self.restart()
        origin = self.currentId()
        if origin not in self.pages:
            return False
        self._collect(origin)
        from fillet.wizard import pagecore
        from fillet.wizard.state import WizardState
        state = WizardState()
        pagecore.apply_mode(state, mode, "")
        state.name = name
        if site:                                    # a [site] table to start from (for example the sites of the sample sheet)
            state.site.update(site)
            state.name = str(site.get("name") or name)
        stash = {"state": self.state, "sheet": self.sheet, "report": self.report, "dirty": self._dirty,
                 "visited": set(self._visited), "origin": origin, "kind": kind}
        self._entering_setup = True
        self.state, self.sheet, self.report = state, None, None
        self._visited = set()
        self._dirty = False
        self._subflow = stash
        self._pending_next = KEY_TO_ID[key]
        self.invalidate_page_cache()
        try:
            self.next()
        finally:
            self._pending_next = None
            self._entering_setup = False
        if self.currentId() != KEY_TO_ID[key]:          # the origin page refused to leave: put everything back
            self._restore_origin()
            return False
        self._update_title()
        return True

    def return_from_setup(self) -> bool:
        """Leave the set-up flow and go back to the page it was opened from (Back does the same one step at a time)."""
        if self._subflow is None:
            return False
        origin = self._subflow["origin"]
        for _ in range(len(PAGE_ORDER) + 2):
            if self.currentId() == origin or self._subflow is None:
                break
            before = self.currentId()
            self.back()
            if self.currentId() == before:
                break
        return self._subflow is None and self.currentId() == origin

    def _restore_origin(self) -> None:
        """Put the stashed run state back (called when the page the set-up was opened from is current again)."""
        stash, self._subflow = self._subflow, None
        if stash is None:
            return
        self.state, self.sheet, self.report = stash["state"], stash["sheet"], stash["report"]
        self._visited = set(stash["visited"])
        self._dirty = bool(stash["dirty"])
        self.invalidate_page_cache()
        self.stepper.validation.set_pending()
        self._update_title()

    def ask_stop_run_for_new_state(self) -> bool:
        """A new state replaces the pages the running script is shown on; refuse while a run started here is going."""
        if not self.run_in_progress():
            return True
        QMessageBox.information(self, "A run is going", "A run started inside this window is still going. Wait for it to "
                                "finish, or stop it from the Save and launch page, before setting up something else.")
        return False

    def start_run_with_databases(self, selection: Any) -> bool:
        """Open a new batch run whose Databases come from a registry *selection* (``fillet.wizard.dbchoice.Selection``)."""
        from fillet.wizard import dbchoice, pagecore
        from fillet.wizard.state import WizardState
        if self._subflow is not None:       # the run the set-up was opened from gets the databases: nothing is replaced
            if not self.ask_stop_run_for_new_state() or not self.return_from_setup() or self.state.workflow not in RUN_WORKFLOWS:
                return False
            dbchoice.apply_selection(self.state, selection)
            self.invalidate_page_cache()
            self._mark_dirty()
            return self.jump_to(KEY_TO_ID["databases"])
        if not self.ask_stop_run_for_new_state() or not self.confirm_discard():
            return False
        state = WizardState()
        pagecore.apply_mode(state, "batch", "")
        dbchoice.apply_selection(state, selection)
        self.set_wizard_state(state)
        return self.jump_to(KEY_TO_ID["mode"])

    def start_run_with_table(self, path: str) -> bool:
        """Open a new batch run that uses the site table at *path* as its one regional table."""
        if not path:
            return False
        from fillet.wizard import pagecore, plausmodel
        from fillet.wizard.state import WizardState
        if self._subflow is not None:       # the run the set-up was opened from gets the table: nothing is replaced
            if not self.ask_stop_run_for_new_state() or not self.return_from_setup() or self.state.workflow not in RUN_WORKFLOWS:
                return False
            plausmodel.use_site_table(self.state, path)
            self.invalidate_page_cache()
            self._mark_dirty()
            return self.jump_to(KEY_TO_ID["plausibility"])
        if not self.ask_stop_run_for_new_state() or not self.confirm_discard():
            return False
        state = WizardState()
        pagecore.apply_mode(state, "batch", "")
        plausmodel.use_site_table(state, path)
        self.set_wizard_state(state)
        return self.jump_to(KEY_TO_ID["mode"])

    def _start_page(self) -> None:
        """Start on the Pre-setup page, or on Welcome (with Pre-setup one step back) when the user chose to skip it."""
        if not skip_tutorial():
            return
        self.restart()
        if self.currentId() == KEY_TO_ID["tutorial"]:
            self.next()

    # ------------------------------------------------------------------ page order

    def page_id_for(self, key: str) -> Optional[int]:
        return KEY_TO_ID.get(key)

    def _title_of_key(self, key: str) -> str:
        pid = KEY_TO_ID.get(key)
        page = self.pages.get(pid) if pid is not None else None
        return page.title_text() if page is not None else key

    def _applicable(self, pid: int) -> bool:
        page = self.pages.get(pid)
        return page is not None and bool(page.is_applicable(self.state))

    def page_order(self) -> List[int]:
        """Ids of the pages the current workflow visits, in order."""
        hidden = self.SUBFLOW_HIDDEN if self._subflow is not None else ()
        return [pid for pid in PAGE_ORDER if pid not in hidden and self._applicable(pid)]

    def next_id_after(self, current: int) -> int:
        order = self.page_order()
        if current not in PAGE_ORDER:
            return -1
        for pid in PAGE_ORDER[PAGE_ORDER.index(current) + 1:]:
            if pid in order:
                return pid
        return -1

    def nextId(self) -> int:  # noqa: N802
        if not hasattr(self, "pages") or not self.pages:
            return -1
        if self._pending_next is not None:          # opening a set-up flow from the current page
            return self._pending_next
        return self.next_id_after(self.currentId())

    # ------------------------------------------------------------------ state sync hooks

    def fingerprint(self) -> str:
        return state_fingerprint(self.state, self.sheet)

    def initializePage(self, page_id: int) -> None:  # noqa: N802
        super().initializePage(page_id)
        self._initialized_id = page_id
        self._sync_page(page_id)

    def _sync_page(self, page_id: int) -> None:
        """Fill the page from the state unless the state is unchanged since the page last synced."""
        page = self.pages.get(page_id)
        if page is None:
            return
        fp = self.fingerprint()
        if self._page_fp.get(page_id) == fp:
            self._stale_pages.discard(page_id)
            self.cache_hits += 1
            return
        if self._jump_target is not None and page_id != self._jump_target:
            self._stale_pages.add(page_id)         # a page only passed on the way: it is filled when it becomes current
            return
        self._stale_pages.discard(page_id)
        self.cache_misses += 1
        with busy("%s page" % page.title_text(), self, key="page:%s" % page.PAGE_KEY):
            page.set_state(self.state)
        getattr(page, "mark_polish_dirty", lambda: None)()   # filling a page can add widgets (rows, table cells, cards)
        self.set_state_calls[page_id] = self.set_state_calls.get(page_id, 0) + 1
        self._page_fp[page_id] = self.fingerprint()

    def _collect(self, page_id: int) -> None:
        page = self.pages.get(page_id)
        if page is None or self._entering_setup:        # the page being left already stored its values in the stashed run
            return
        if page_id in self._stale_pages:                # never filled from the state: its widgets hold nothing to store
            return
        before = self.fingerprint()
        page.get_state(self.state)
        after = self.fingerprint()
        if after != before:
            self._mark_dirty()
        self._page_fp[page_id] = after

    def validateCurrentPage(self) -> bool:  # noqa: N802
        self._collect(self.currentId())
        return super().validateCurrentPage()

    def cleanupPage(self, page_id: int) -> None:  # noqa: N802
        self._collect(page_id)

    def invalidate_page_cache(self) -> None:
        self._page_fp.clear()

    # ------------------------------------------------------------------ navigation

    def jump_to(self, page_id: int) -> bool:
        """Go to *page_id* with a bounded ``next()``/``back()`` loop (QWizard has no ``setCurrentId``)."""
        if page_id not in PAGE_ORDER or not self._applicable(page_id):
            return False
        if self.currentId() == page_id:
            return True
        outer_target, outer_updates = self._jump_target, self.updatesEnabled()
        self._jump_target = page_id             # the pages passed on the way skip their fill and show work
        self.setUpdatesEnabled(False)
        try:
            return self._walk_to(page_id)
        finally:
            self._jump_target = outer_target
            self.setUpdatesEnabled(outer_updates)

    def _walk_to(self, page_id: int) -> bool:
        for _ in range(2 * len(PAGE_ORDER) + 2):
            current = self.currentId()
            if current == page_id:
                return True
            if current not in PAGE_ORDER:
                return False
            # Back walks the visited history, which can contain pages the workflow no longer shows
            # (the workflow was changed after visiting them); keep stepping until the target is reached.
            forward = PAGE_ORDER.index(current) < PAGE_ORDER.index(page_id)
            before = current
            if forward:
                self.next()
            else:
                self.back()
            if self.currentId() == before:
                return False
        return self.currentId() == page_id

    def is_transit_page(self, page: Any) -> bool:
        """True while a jump walks past *page* (it is not the page the jump ends on)."""
        return self._jump_target is not None and page is not self.pages.get(self._jump_target)

    def jump_to_step_number(self, number: int) -> bool:
        order = self.page_order()
        if 1 <= number <= len(order):
            return self.jump_to(order[number - 1])
        return False

    def go_next_step(self) -> None:
        if self.nextId() != -1:
            self.next()

    def go_previous_step(self) -> None:
        self.back()

    def _on_current_id_changed(self, page_id: int) -> None:
        # QWizard calls initializePage only when moving forward; going Back must also refresh a page whose
        # data was changed by a later page (the fingerprint cache keeps this free when nothing changed).
        if self._subflow is not None and page_id == self._subflow["origin"] and not self._entering_setup:
            self._restore_origin()              # Back reached the page the set-up was opened from
            self._initialized_id = None
        if self._initialized_id == page_id:
            self._initialized_id = None
        else:
            self._sync_page(page_id)
        self._visited.add(page_id)
        self.stepper.set_current(page_id)
        self._refresh_steps()
        self._disable_default_buttons()
        QTimer.singleShot(0, self._disable_default_buttons)
        self._refresh_step_states()
        self.runner.request()
        self._draft_page_changed()

    def _refresh_steps(self) -> None:
        steps = tuple((pid, self.pages[pid].title_text()) for pid in self.page_order())
        heading, back_text = self._stepper_labels()
        signature = (steps, heading, back_text)
        if signature != self._step_signature:
            self._step_signature = signature
            self.stepper.set_heading(heading)
            self.stepper.set_return(back_text)
            self.stepper.set_steps(list(steps))
            self.stepper.set_current(self.currentId() if self.currentId() in self.pages else None)
            self._refresh_step_states()

    def _stepper_labels(self) -> tuple:
        """(caption above the step list, text of the return button or None)."""
        if self._subflow is not None:
            origin = self.pages[self._subflow["origin"]].title_text()
            return self.SETUP_TITLES.get(self._subflow["kind"], "SET-UP"), "< Back to %s" % origin
        workflow = getattr(self.state, "workflow", "")
        if workflow in self.SETUP_TITLES:
            return "STEPS - %s" % self.SETUP_TITLES[workflow], None
        return "STEPS", None

    def _refresh_step_states(self) -> None:
        for pid in self.page_order():
            if pid not in self._visited:
                self.stepper.set_state(pid, "unvisited")
                continue
            issues = self.pages[pid].page_issues(self.report) if self.report is not None else []
            if any(i.severity == "error" for i in issues):
                self.stepper.set_state(pid, "error")
            elif any(i.severity == "warning" for i in issues):
                self.stepper.set_state(pid, "warning")
            else:
                self.stepper.set_state(pid, "ok")

    # ------------------------------------------------------------------ validation

    def _snapshot(self) -> Any:
        kwargs: Dict[str, Any] = {}
        if self.sheet is not None:
            kwargs["sheet"] = self.sheet
        return self.state, kwargs

    def _on_state_changed(self, _slice: str) -> None:
        self._mark_dirty()
        self.schedule_draft()
        self._refresh_steps()
        self.runner.request()

    def _notify_pages(self, report: Any) -> None:
        for page in self.pages.values():
            try:
                page.on_report(report)
            except Exception:       # noqa: BLE001 - a page must never break the window
                log.exception("page %s failed to take the validation report", page.PAGE_KEY)

    def _on_report(self, report: Any) -> None:
        self.report = report
        self.stepper.validation.set_report(report)
        self._refresh_step_states()
        self._notify_pages(report)

    def _on_validation_failed(self, message: str) -> None:
        self.report = None
        self.stepper.validation.set_unavailable(message)
        self._refresh_step_states()
        self._notify_pages(None)

    def _on_issue_activated(self, page_key: str, field: str, row: int) -> None:
        pid = KEY_TO_ID.get(page_key)
        if pid is None or not self._applicable(pid):
            return
        if self.jump_to(pid) and (field or row is not None):
            self.pages[pid].focus_issue(field, row if isinstance(row, int) and row >= 0 else None)

    # ------------------------------------------------------------------ dirty flag and title

    def is_dirty(self) -> bool:
        return self._dirty

    def _mark_dirty(self) -> None:
        if not self._dirty:
            self._dirty = True
            self._update_title()

    def _clear_dirty(self) -> None:
        self._dirty = False
        self._update_title()

    def window_title_text(self) -> str:
        name = (getattr(self.state, "name", "") or "").strip() or "untitled"
        unsaved = self._dirty or not getattr(self.state, "profile_path", None)
        kind = "Run" if getattr(self.state, "profile_path", None) else "New analysis"      # a saved or opened profile is not new
        return "Fillet - %s: %s%s" % (kind, name, " (unsaved)" if unsaved else "")

    def _update_title(self) -> None:
        self.setWindowTitle(self.window_title_text())

    # ------------------------------------------------------------------ buttons

    def _build_buttons(self) -> None:
        W = QWizard.WizardButton
        self.setOption(QWizard.WizardOption.HaveCustomButton1, True)
        self.setOption(QWizard.WizardOption.HaveCustomButton2, True)
        self.setOption(QWizard.WizardOption.HaveCustomButton3, True)
        self.setOption(QWizard.WizardOption.HaveHelpButton, True)
        self.setButtonText(W.CustomButton1, "Open profile...")
        self.setButtonText(W.CustomButton2, "Recent")
        self.setButtonText(W.CustomButton3, "Save")
        self.setButtonText(W.HelpButton, "Help")
        self.setButtonText(W.FinishButton, "Done")
        self.setButtonText(W.CancelButton, "Close")
        self.button(W.CustomButton1).setToolTip("Open an existing run profile (.fillet_run.toml)")
        self.button(W.CustomButton2).setToolTip("Open a recently saved or opened profile")
        self.button(W.CustomButton3).setToolTip("Write the run profile, launch script and README (Ctrl+S)")
        self.button(W.HelpButton).setToolTip("Manual, glossary, keyboard shortcuts and diagnostics")
        self.button(W.CancelButton).setToolTip("Close the wizard. It asks first when there are unsaved changes; saved files and "
                                               "runs that were started stay as they are.")
        self.button(W.FinishButton).setToolTip("Finish on the last step: closes the wizard like Close does, after the same "
                                               "question about unsaved changes. It does not save or start anything.")
        self.setButtonLayout([
            W.CustomButton1, W.CustomButton2, W.HelpButton, W.Stretch,
            W.BackButton, W.NextButton, W.CustomButton3, W.FinishButton, W.CancelButton,
        ])
        self.customButtonClicked.connect(self._on_custom_button)
        self._recent_menu = QMenu(self)
        self._recent_menu.aboutToShow.connect(self._fill_recent_menu)
        self.button(W.CustomButton2).setMenu(self._recent_menu)
        self._help_menu = self._build_help_menu()
        self.button(W.HelpButton).setMenu(self._help_menu)
        self._disable_default_buttons()

    def _on_custom_button(self, which: int) -> None:
        W = QWizard.WizardButton
        # PyQt6 passes a plain int and its enums are not ints: compare by value.
        which = int(getattr(which, "value", which))
        if which == int(getattr(W.CustomButton1, "value", W.CustomButton1)):
            self.prompt_open_profile()
        elif which == int(getattr(W.CustomButton3, "value", W.CustomButton3)):
            self.save()

    def _sync_footer_save(self) -> None:
        """The footer Save is hidden on the Save and launch page, which has its own Save buttons."""
        W = QWizard.WizardButton
        button = self.button(W.CustomButton3)
        page = self.pages.get(self.currentId()) if hasattr(self, "pages") else None
        if button is not None:
            button.setVisible(not (page is not None and page.PAGE_KEY == "launch"))

    def _disable_default_buttons(self) -> None:
        """Stop Enter in a line edit from clicking Next/Finish (QWizard re-asserts its default on page changes)."""
        self._sync_footer_save()
        W = QWizard.WizardButton
        for role in (W.BackButton, W.NextButton, W.FinishButton, W.CancelButton, W.HelpButton,
                     W.CustomButton1, W.CustomButton2, W.CustomButton3):
            button = self.button(role)
            if button is not None:
                button.setAutoDefault(False)
                button.setDefault(False)

    def showEvent(self, event: Any) -> None:  # noqa: N802
        super().showEvent(event)
        self._disable_default_buttons()

    def _build_help_menu(self) -> QMenu:
        menu = QMenu(self)
        menu.addAction(style.escape_amp("Manual overview"), lambda: self.show_help_topic("overview"))
        menu.addAction(style.escape_amp("Glossary"), lambda: self.show_help_topic("glossary"))
        menu.addAction(style.escape_amp("Keyboard shortcuts"), self.show_shortcuts)
        menu.addAction(style.escape_amp("Fill this monitor (F11)"), self.toggle_full_screen)
        menu.addSeparator()
        menu.addAction(style.escape_amp("Copy diagnostics"), self.copy_diagnostics)
        menu.addAction(style.escape_amp("Open log folder"), self.open_log_folder)
        return menu

    def _fill_recent_menu(self) -> None:
        menu = self._recent_menu
        menu.clear()
        paths = recent_profiles()
        if not paths:
            menu.addAction("No recent profiles").setEnabled(False)
            self._add_draft_actions(menu)
            return
        for path in paths:
            menu.addAction(style.escape_amp(path), lambda _checked=False, p=path: self.open_profile(p))
        self._add_draft_actions(menu)

    # ------------------------------------------------------------------ shortcuts and help

    def _build_shortcuts(self) -> None:
        self._shortcuts: List[Any] = []

        def add(keys: str, slot: Callable[[], Any]) -> None:
            sc = QShortcut(QKeySequence(keys), self)
            sc.setContext(Qt.ShortcutContext.WindowShortcut)
            sc.activated.connect(slot)
            self._shortcuts.append(sc)

        add("Ctrl+PgDown", self.go_next_step)
        add("Ctrl+PgUp", self.go_previous_step)
        for number in range(1, 10):
            add("Alt+%d" % number, partial(self.jump_to_step_number, number))
        for number, keys in EXTRA_STEP_KEYS:
            add(keys, partial(self.jump_to_step_number, number))
        add("Ctrl+S", self.save)
        add("F1", self.show_help_for_focus)
        add("Ctrl+F", self.focus_page_filter)
        add("Ctrl+K", self.focus_search)
        add("F11", self.toggle_full_screen)

    # ------------------------------------------------------------------ fill this monitor

    # No real full screen (Qt's WindowFullScreen spans EVERY monitor when a remote X display shows two monitors as one wide
    # screen). The wizard instead fills the ONE real monitor it is on (``fillet.gui.monitors`` asks the X server), keeping
    # its title bar so the window manager keeps working. Names such as ``toggle_full_screen`` / ``fullScreenChanged`` are
    # kept so the buttons, F11 and the menu stay wired as before.

    _normal_geometry: Any = None          # QRect (client area) of the window before it filled the monitor
    _was_maximized = False                # the window was maximised before (come back to that)
    _filled = False                       # the wizard is currently filling one monitor
    _fill_target: Any = None              # QRect (outer frame) the fill asked for
    FULL_SCREEN_CHECK_MS = 800            # how long the window manager gets before the request is judged ignored

    def toggle_full_screen(self) -> bool:
        """F11 / the Fill this monitor buttons: switch the wizard between filling its monitor and its normal window,
        restoring the geometry and state (maximised or normal) it had. Returns True when the window fills a monitor
        afterwards (the window manager may still answer later, see ``_verify_full_screen``)."""
        if self._is_full():
            self._leave_full_screen()
        else:
            self._enter_full_screen()
        self.fullScreenChanged.emit(self._is_full())
        QTimer.singleShot(self.FULL_SCREEN_CHECK_MS, partial(self._verify_full_screen, self._is_full()))
        return self._is_full()

    def _is_full(self) -> bool:
        """True while the wizard fills a monitor (our own flag) or is in true full screen (set by a window-manager shortcut)."""
        return bool(self._filled or self.isFullScreen())

    def _current_monitor_rects(self) -> Tuple[Any, Any]:
        """(outer rect, usable rect) of the ONE real monitor under the window's centre; the nearest monitor when the
        centre lies in the gap between monitors; Qt's own screen as the last fallback. (None, None) without any display."""
        from qtpy.QtCore import QPoint, QRect
        frame = self.frameGeometry()
        centre = frame.center() if frame.isValid() else self.geometry().center()
        try:
            from fillet.gui import monitors
            mon = monitors.monitor_at(QPoint(centre.x(), centre.y())) or monitors.monitor_for_rect(QRect(frame))
            if mon is not None:
                return mon.geometry(), mon.availableGeometry()
        except Exception:                                                # noqa: BLE001 - fall back to Qt
            log.debug("real monitor lookup failed", exc_info=True)
        screen = None
        try:
            screen = QApplication.screenAt(centre)
        except Exception:                                                # noqa: BLE001
            screen = None
        if screen is None:
            handle = self.windowHandle()
            screen = handle.screen() if handle is not None else QApplication.primaryScreen()
        if screen is None:
            return None, None
        return screen.geometry(), screen.availableGeometry()

    def _enter_full_screen(self) -> None:
        was_full = bool(self.isFullScreen())
        was_max = bool(self.windowState() & Qt.WindowState.WindowMaximized)
        outer, avail = self._current_monitor_rects()        # looked up BEFORE the state changes, from where the window is now
        if not self._filled:
            self._was_maximized = was_max
            self._normal_geometry = self.normalGeometry() if (was_max or was_full) else self.geometry()
        if was_full or was_max:
            self.showNormal()
            QApplication.processEvents()
        self._filled = True
        target = avail if (avail is not None and not avail.isEmpty()) else outer
        self._fill_target = target
        if target is not None:
            from fillet.gui.placement import _apply
            _apply(self, target)
        if not self.isVisible():
            self.show()
        self.raise_()
        self.activateWindow()
        QApplication.processEvents()

    def _leave_full_screen(self) -> None:
        was_full = bool(self.isFullScreen())
        self._filled = False
        self._fill_target = None
        if was_full or self.windowState() & Qt.WindowState.WindowMaximized:
            self.showNormal()
        if self._normal_geometry is not None:
            self.setGeometry(self._normal_geometry)
        if self._was_maximized:
            self.showMaximized()
        if not self.isVisible():
            self.showNormal()
        self.raise_()
        self.activateWindow()
        QApplication.processEvents()

    def _full_screen_note(self, text: str) -> None:
        """Tell the user: the status line of the pages that have one, and a tooltip that shows on every page."""
        self.fullScreenNote.emit(text)
        try:
            from qtpy.QtWidgets import QToolTip
            QToolTip.showText(self.mapToGlobal(self.rect().center()), text, self)
        except Exception:                                                # noqa: BLE001
            log.debug("fill-monitor note tooltip failed", exc_info=True)

    def _covers_screen(self) -> bool:
        """The window's outer frame covers the monitor area the fill asked for (2 px tolerance)."""
        t = self._fill_target
        if t is None:
            return True
        g = self.frameGeometry()
        return g.width() >= t.width() - 2 and g.height() >= t.height() - 2

    def _verify_full_screen(self, wanted: bool) -> None:
        """Feedback, never silence: when the window did not end up where it was asked to be (a window manager that
        resized it, or none at all), say so."""
        try:
            now = self._is_full()
            if wanted and now and not self._covers_screen():
                self._full_screen_note("The window manager did not let the wizard fill the whole monitor; it is as large as it allowed. "
                                         "F11 or the Fill this monitor button still brings the old size back.")
            elif now != wanted:
                self._full_screen_note("The window did not %s fill the monitor (something changed it meanwhile). Try F11 again." %
                                         ("start to" if wanted else "stop to"))
        except RuntimeError:               # the window was closed before the check ran
            return

    def changeEvent(self, event: Any) -> None:  # noqa: N802
        super().changeEvent(event)
        try:
            if event.type() == event.Type.WindowStateChange:
                if self._filled and (self.isMaximized() or self.isFullScreen()):
                    self._filled = False         # the user maximised / full-screened it themselves: that overrides the fill
                    self._fill_target = None
                self.fullScreenChanged.emit(self._is_full())
        except Exception:                                                # never let a state notification break the window
            log.exception("fill-monitor state sync failed")

    # ------------------------------------------------------------------ settings search

    def focus_search(self) -> None:
        """Ctrl+K: put the focus in the settings search box."""
        self.stepper.focus_search()

    def _searchable_pages(self) -> Dict[str, int]:
        """Catalogue page name -> page id of the pages the current workflow shows."""
        return {key.replace("_", "-"): pid for key, pid in KEY_TO_ID.items() if self._applicable(pid)}

    def search_settings(self, text: str) -> List[Any]:
        from fillet.wizard import settingsearch
        return settingsearch.search(text, self.state.workflow, pages=list(self._searchable_pages()))

    def _on_search_changed(self, text: str) -> None:
        hits = self.search_settings(text)

        def title(page: str) -> str:
            pid = self._searchable_pages().get(page)
            page_obj = self.pages.get(pid) if pid is not None else None
            return page_obj.title_text() if page_obj is not None else page

        self.stepper.set_search_hits(hits, title)

    def go_to_setting(self, page: str, option_id: str) -> bool:
        """Open the page of a setting found by the search and focus (and, on Advanced, reveal) its row."""
        pid = self._searchable_pages().get(page)
        if pid is None or not self.jump_to(pid):
            return False
        target = self.pages[pid]
        reveal = getattr(target, "reveal", None)
        if callable(reveal):
            return bool(reveal(option_id))
        return bool(target.focus_issue(option_id))

    def focus_page_filter(self) -> None:
        """Ctrl+F: put the focus in the current page's filter box (only the Advanced page has one)."""
        page = self.current_page()
        focus = getattr(page, "focus_filter", None)
        if callable(focus):
            focus()

    def shortcut_keys(self) -> List[str]:
        return [sc.key().toString() for sc in self._shortcuts]

    def current_page(self) -> Optional[WizardPageBase]:
        return self.pages.get(self.currentId())

    def show_help_topic(self, topic: str) -> None:
        page = self.current_page()
        if page is not None:
            if page.help_collapsed():
                page.set_help_collapsed(False)
            page.help_panel.show_topic(topic)

    def show_shortcuts(self) -> None:
        page = self.current_page()
        if page is not None:
            if page.help_collapsed():
                page.set_help_collapsed(False)
            page.help_panel._show("topic:shortcuts", SHORTCUTS_MARKDOWN, "Keyboard shortcuts")

    def show_help_for_focus(self) -> None:
        """F1: card of the focused setting (a widget with an ``option_id`` property), else the page intro."""
        page = self.current_page()
        if page is None:
            return
        widget = QApplication.focusWidget()
        record = None
        while widget is not None and record is None:
            option_id = widget.property("option_id")
            if option_id:
                try:
                    record = self.state.catalogue.find(str(option_id))
                except Exception:
                    record = None
            widget = widget.parentWidget()
        if page.help_collapsed():
            page.set_help_collapsed(False)
        if record is not None:
            page.help_panel.show_option(record)
        else:
            page.help_panel.show_topic(page.help_topic())

    def diagnostics_text(self) -> str:
        home = os.path.expanduser("~")
        try:
            import qtpy
            qt = "%s %s" % (qtpy.API_NAME, qtpy.QT_VERSION)
        except Exception:
            qt = "unknown"
        try:
            import fillet
            version = getattr(fillet, "__version__", "unknown")
        except Exception:
            version = "unknown"
        path = (self.state.profile_path or "(unsaved)").replace(home, "~")
        return "Fillet %s\nPython %s\nQt %s\nworkflow: %s\nprofile: %s\n" % (
            version, platform.python_version(), qt, self.state.workflow, path)

    def copy_diagnostics(self) -> None:
        QApplication.clipboard().setText(self.diagnostics_text())

    def open_log_folder(self) -> None:
        from fillet.gui.session import log_folders
        folder = str(log_folders()[0])
        if os.path.isdir(folder):
            QDesktopServices.openUrl(QUrl.fromLocalFile(folder))

    # ------------------------------------------------------------------ profiles

    def prompt_open_profile(self) -> None:
        start = os.path.dirname(self.state.profile_path) if self.state.profile_path else os.getcwd()
        path, _ = QFileDialog.getOpenFileName(self, "Open run profile", start, "Run profiles (*.toml);;All files (*)")
        if path:
            self.open_profile(path)

    def open_profile(self, path: str) -> bool:
        """Load a profile into the window. Returns False (after telling the user) when it cannot be read."""
        from fillet.wizard.profile import ProfileError, load_profile
        try:
            with busy("profile", self, key="open_profile", heavy=True):
                state = load_profile(path)
        except ProfileError as exc:
            QMessageBox.critical(self, "Cannot open profile", str(exc))
            return False
        self.set_wizard_state(state)
        add_recent(path)
        return True

    def resume_from(self, target: Any) -> bool:
        """``fillet wizard --resume``: restore the saved draft or profile a finished build names, open the page it names and
        show the table that was built (selected as this run's regional table when the run uses regional tables). Never
        starts a run. Returns False (after telling the user) when nothing could be restored."""
        from fillet.wizard import drafts, plausmodel
        from fillet.wizard.profile import ProfileError
        banner = target.banner()
        restored = False
        if target.draft:
            data = drafts.read_session(target.draft)
            if data is not None:
                restored = self._apply_draft(data)
        if not restored and target.profile and os.path.isfile(target.profile):
            restored = self.open_profile(target.profile)
        if not restored:
            QMessageBox.information(
                self, "Nothing to restore", "%s\n\nThe saved settings that were open when the build started could not be "
                "found, so the wizard opened as usual." % (banner or "The build has finished."))
            return False
        pid = KEY_TO_ID.get(target.page or "plausibility", KEY_TO_ID["plausibility"])
        page = self.pages.get(pid)
        usable = False
        if target.table and target.built_ok and self.state.workflow in RUN_WORKFLOWS:
            from fillet.wizard import pagecore as _pc
            if not os.path.isfile(target.table):
                banner = "The plausibility table %s is missing, so it was not selected. This run keeps per-sample tables." % target.table
            elif _pc.count_table_rows(target.table) <= 0:
                banner = "The plausibility table %s is empty (it has no taxa), so it was not selected. This run keeps per-sample tables." % target.table
            else:
                usable = True
        if usable:
            try:
                if not target.registered_id:
                    from fillet.wizard import pagecore
                    from fillet.wizard.sitegeo import registry_id as _rid
                    pagecore.register_site_table(target.table, _rid(target.name or "site"), target.registry_note)
            except Exception:                           # noqa: BLE001 - registering is a convenience only
                pass
            try:
                plausmodel.use_site_table(self.state, target.table)
            except (KeyError, ValueError):
                pass
            self._mark_dirty()
        if page is not None and hasattr(page, "show_banner"):
            page.show_banner(banner)
        self.invalidate_page_cache()
        if page is not None and self._applicable(pid):
            self.jump_to(pid)
        return True

    def set_wizard_state(self, state: Any, sheet: Any = None) -> None:
        """Replace the shared state (opening a profile) and start again from the first page."""
        self._end_draft_session()       # the run being replaced keeps its draft (closed with unsaved changes when it had any)
        self._draft_hold += 1
        try:
            self._set_wizard_state(state, sheet)
        finally:
            self._draft_hold -= 1

    def _set_wizard_state(self, state: Any, sheet: Any = None) -> None:
        self.restart()                # restarting makes the pages collect their values: into the state being left, not the new one
        self._subflow = None            # opening something else drops a set-up side task (and the run kept aside for it)
        self.state = state
        self.sheet = sheet
        self.report = None
        self._visited.clear()
        self.invalidate_page_cache()
        self.stepper.reset_states()
        self.stepper.validation.set_pending()
        self._dirty = False
        self._refresh_steps()
        if self.currentId() >= 0:
            self._sync_page(self.currentId())
        if self.currentId() == KEY_TO_ID["tutorial"]:      # someone opening a profile has seen Pre-setup
            self.next()
        if self.currentId() >= 0:
            self._visited.add(self.currentId())
            self._refresh_step_states()
        self._update_title()
        self.runner.request()

    def recent(self) -> List[str]:
        return recent_profiles()

    # ------------------------------------------------------------------ checks on demand

    def validate_async(self, key: str, tiers: Sequence[str], callback: Callable[[Any, Optional[str]], None],
                       folder: Optional[str] = None) -> None:
        """Run the validator with *tiers* on a worker against a copy of the state; callback(report, error) runs on the
        GUI thread. A newer request with the same *key* replaces an older one."""
        import copy
        state, kwargs = self._snapshot()
        state, kwargs = copy.deepcopy(state), copy.deepcopy(kwargs)
        if folder:
            kwargs["folder"] = folder
        fn = self.runner._fn
        tiers = tuple(tiers)
        self._tasks.submit(key, lambda: fn(state, tiers=tiers, **kwargs), callback)

    def go_to_issue(self, page_key: str, field: str = "", row: Optional[int] = None) -> bool:
        """Jump to the page of an issue and focus its field (what every Go to button calls)."""
        pid = KEY_TO_ID.get(page_key)
        if pid is None or not self._applicable(pid):
            return False
        if not self.jump_to(pid):
            return False
        if field or (row is not None and row >= 0):
            self.pages[pid].focus_issue(field, row if isinstance(row, int) and row >= 0 else None)
        return True

    def run_in_progress(self) -> bool:
        """True while a run started inside this window is going."""
        page = self.pages.get(KEY_TO_ID["launch"])
        console = getattr(page, "console", None)
        return bool(console is not None and console.mode() == "inwindow" and console.is_running())

    # ------------------------------------------------------------------ saving

    def current_save_folder(self) -> str:
        return self.save_folder or self.default_save_folder()

    def default_save_folder(self) -> str:
        if self.state.profile_path:
            return os.path.dirname(self.state.profile_path)
        outdir = self.state.options.get("outdir")
        if outdir:
            return os.path.dirname(os.path.abspath(os.path.expanduser(str(outdir)))) or os.getcwd()
        return os.getcwd()

    def default_profile_path(self) -> str:
        """The file name the Save as dialog starts with: <save folder>/<run name>.fillet_run.toml."""
        from fillet.wizard import emit
        return os.path.join(self.current_save_folder(), "%s%s" % (emit.safe_name(self.state.name), PROFILE_SUFFIX))

    def ask_profile_path(self, default: str) -> str:
        """The Save as dialog for the run profile ('' when cancelled). A seam: tests replace ``save_dialog``."""
        path, _filter = save_dialog(self, "Save the run profile as", default, PROFILE_FILTER,
                                    options=QFileDialog.Option.DontConfirmOverwrite)
        return str(path or "")

    def save(self, confirm: bool = True) -> Optional[List[str]]:
        """Ask for the run profile's file name (and so the folder) and write the run files there. Returns the written paths,
        or None when cancelled/failed. Every file written is listed afterwards (*confirm*)."""
        if self.currentId() in self.pages:
            self._collect(self.currentId())
            page = self.pages[self.currentId()]
            if page.PAGE_KEY == "launch" and hasattr(page, "folder_path") and page.folder_path():
                return page.save()          # the Save and launch page already has its folder (Ctrl+S)
        chosen = self.ask_profile_path(self.default_profile_path())
        if not chosen:
            return None
        return self.save_profile_as(chosen, confirm=confirm)

    def save_profile_as(self, path: str, confirm: bool = True) -> Optional[List[str]]:
        """Write the run files next to *path*; the file name (without ``.fillet_run.toml``) becomes the run name and so
        names every file."""
        path = os.path.abspath(os.path.expanduser(path))
        stem = os.path.basename(path)
        for suffix in (PROFILE_SUFFIX, ".toml"):
            if stem.lower().endswith(suffix):
                stem = stem[:-len(suffix)]
                break
        stem = stem.strip()
        old_name = self.state.name
        if stem and stem != old_name:
            self._set_run_name(stem)
        paths = self.save_to(os.path.dirname(path))
        if paths is None:
            if self.state.name != old_name:
                self._set_run_name(old_name)
            return None
        self._announce_saved(paths, confirm)
        return paths

    def _set_run_name(self, name: str) -> None:
        """Change the run name everywhere it is typed (the pages that show it are refilled)."""
        self.state.name = name
        for pid, page in self.pages.items():
            if getattr(page, "name_edit", None) is not None and pid not in self._stale_pages:
                try:
                    page.set_state(self.state)
                    self._page_fp[pid] = self.fingerprint()
                except Exception:       # noqa: BLE001 - a page must never break saving
                    log.exception("the %s page could not show the new run name", pid)
        self._update_title()

    def _announce_saved(self, paths: List[str], confirm: bool = True) -> None:
        """Say plainly what was written: the Launch page's status line, then (when *confirm*) the list of files."""
        text = "Saved %d file%s. The run profile is %s" % (len(paths), "" if len(paths) == 1 else "s", paths[0])
        self.last_save_message = text
        launch_page = self.pages.get(KEY_TO_ID["launch"])
        label = getattr(launch_page, "status_label", None)
        if label is not None:
            saved_notice.mark_saved(label, text, paths[0])
        if confirm:
            saved_notice.show_saved(self, paths, "Run saved")

    def confirm_overwrite(self, exc: Exception) -> bool:
        """Ask whether files of another run with the same name may be replaced (default: No)."""
        B = QMessageBox.StandardButton
        shown = "\n".join("  " + os.path.basename(x) for x in getattr(exc, "existing", []))
        answer = QMessageBox.question(
            self, "Replace existing files?",
            "A run with this name was already saved in this folder (it may be a different run):\n\n%s\n\n"
            "Replace these files? Choose No to go back and use another run name (for example %s) or another folder." % (
                shown, getattr(exc, "suggested_name", "")),
            B.Yes | B.No, B.No)
        return answer == B.Yes

    def save_to(self, folder: str) -> Optional[List[str]]:
        from fillet.wizard.emit import EmitError
        from fillet.wizard.launch import ArtifactExistsError, write_artifacts
        launch_page = self.pages.get(KEY_TO_ID["launch"])
        blocked = launch_page.save_block_reason(folder) if hasattr(launch_page, "save_block_reason") else ""
        if blocked:
            QMessageBox.warning(self, "Cannot save now", blocked)
            return None
        sim_page = self.pages.get(KEY_TO_ID["simulation"])
        if sim_page is not None and hasattr(sim_page, "flush_for_save"):
            try:
                sim_page.flush_for_save()           # the truth manifest and design table are written first, silently
            except Exception:       # noqa: BLE001 - a page must never break saving
                log.exception("the simulation page could not write its files before saving")
        try:
            with busy("run files", self, key="save"):
                written = write_artifacts(self.state, folder, sheet=self.sheet, write_manifest=True)
        except ArtifactExistsError as exc:
            if not self.confirm_overwrite(exc):
                return None
            try:
                with busy("run files", self, key="save"):
                    written = write_artifacts(self.state, folder, sheet=self.sheet, write_manifest=True, on_collision="overwrite")
            except (EmitError, OSError, ValueError) as exc2:
                QMessageBox.critical(self, "Cannot save", str(exc2))
                return None
        except (EmitError, OSError, ValueError) as exc:
            QMessageBox.critical(self, "Cannot save", str(exc))
            return None
        paths = [str(p) for p in written]
        self.save_folder = os.path.abspath(folder)
        self.state.profile_path = paths[0]
        add_recent(paths[0])
        self._clear_dirty()
        self.saved_paths = paths
        self.autosave_draft("save")
        return paths

    # ------------------------------------------------------------------ closing and geometry

    def _restore_geometry(self) -> None:
        data = QSettings("TackleBox", "Fillet").value(SETTINGS_GROUP + "/geometry")
        if data is not None:
            try:
                self.restoreGeometry(data)
            except Exception:
                pass
        if data is None:
            self.resize(*DEFAULT_SIZE)
        avail = self._available_size()
        w, h = max(self.width(), MIN_SIZE[0]), max(self.height(), MIN_SIZE[1])
        if avail is not None:                       # never taller or wider than the screen (a 1366x768 laptop)
            w, h = min(w, max(avail[0], MIN_SIZE[0])), min(h, max(avail[1], MIN_SIZE[1]))
        if (w, h) != (self.width(), self.height()):
            self.resize(w, h)
        try:        # centre on the screen being loaded onto; a restored window moves only when entirely off every screen
            from fillet.gui.placement import place_on_first_show
            place_on_first_show(self, data is not None)
        except Exception:       # noqa: BLE001 - placement never stops the wizard
            pass

    def _available_size(self) -> Optional[Tuple[int, int]]:
        try:
            from fillet.gui.placement import target_screen
            screen = target_screen()
            if screen is None:
                from qtpy.QtWidgets import QApplication
                screen = QApplication.primaryScreen()
            geo = screen.availableGeometry()
            return geo.width(), geo.height()
        except Exception:       # noqa: BLE001
            return None

    def _save_geometry(self) -> None:
        if self._is_full():          # a closing full-screen window must not become the remembered size
            return
        s =QSettings("TackleBox", "Fillet")
        s.setValue(SETTINGS_GROUP + "/geometry", self.saveGeometry())
        s.sync()

    def confirm_discard(self) -> bool:
        """True when it is fine to close: nothing unsaved, or the user chose Save or Discard."""
        if self._force_close or not self._dirty:
            return True
        B = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self, "Save changes?", "This run has unsaved changes. Save the run files before closing?",
            B.Save | B.Discard | B.Cancel, B.Save)
        if answer == B.Save:
            return self.save() is not None
        return answer == B.Discard

    def close_forced(self) -> None:
        """Close without asking (smoke runs and tests)."""
        self._force_close = True
        self.reject()

    def close_after_launch(self) -> None:
        """Close the window once a run has been started detached: the run was saved just before it started, belongs to
        its own session and is never signalled by closing (only a run inside this window is)."""
        self.close_forced()

    def ask_stop_run(self) -> bool:
        """The question only: True when no run is going inside this window, or the user agreed to stop it."""
        if not self.run_in_progress() or self._force_close:
            return True
        B = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self, "A run is going", "A run started inside this window is still going. Closing the window stops it "
            "(finished stages are kept; starting the same run again resumes it when resume is on). Stop it and close?",
            B.Yes | B.No, B.No)
        return answer == B.Yes

    def stop_inwindow_run(self) -> None:
        """Ask the run started inside this window to stop (nothing happens when none is going)."""
        console = getattr(self.pages.get(KEY_TO_ID["launch"]), "console", None)
        if console is not None:
            console.shutdown(stop_inwindow=True)

    def confirm_stop_run(self) -> bool:
        """True when it is fine to close: no run inside this window, or the user agreed to stop it (and it is stopped)."""
        if not self.ask_stop_run():
            return False
        self.stop_inwindow_run()
        return True

    def _confirm_close(self) -> bool:
        """Ask every question first (stop the run? save changes?) and signal the run only when both answers allow closing."""
        if not self.ask_stop_run() or not self.confirm_discard() or not self.ask_builds_going():
            return False
        self.stop_inwindow_run()
        return True

    def running_builds(self) -> List[Any]:
        """The plausibility-table builds started from this window that are still going."""
        found: List[Any] = []
        for page in list(self.pages.values()):
            ctrl = getattr(page, "build_controller", None)
            if ctrl is not None and getattr(ctrl, "running", False):
                found.append(ctrl)
        return found

    def ask_builds_going(self) -> bool:
        """True when no table build is going, or the user agreed to leave it running (it is then kept for the monitor)."""
        builds = self.running_builds()
        if not builds or self._force_close:
            return True
        B = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self, "A table build is going", "A plausibility table is still being built. It keeps running after the window "
            "closes, but its table is not registered automatically: follow it with 'fillet wizard --monitor' and add "
            "the finished table to your databases yourself. Close the window and let it run?", B.Yes | B.No, B.No)
        if answer != B.Yes:
            return False
        for ctrl in builds:
            ctrl.hand_over()
        return True

    def reject(self) -> None:
        if self._confirm_close():
            super().reject()

    def accept(self) -> None:
        if self._confirm_close():
            super().accept()

    def done(self, result: int) -> None:
        self.finish_drafts()
        self.runner.shutdown()
        self._save_geometry()
        super().done(result)
