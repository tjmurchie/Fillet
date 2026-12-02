"""Plausibility page (design 6.6): how ecological plausibility is checked.

Three modes (per-sample from the sheet, one regional table for the batch, or none), with a coverage line taken from the
sheet, then the optional researcher inputs (fossil table, plausible taxa, never-implausible and captive/cultivated lists)
and a collapsed fine-tuning section. The mode logic, coverage counts and input checks are in
:mod:`fillet.wizard.plausmodel`; the file checks run on a worker. The mode is not a stored value: it is derived from the
options, and a regional choice that has no table yet is remembered in the wizard's own memory table.
"""
from __future__ import annotations

import os
from typing import Any, Dict, List, Optional

from qtpy.QtCore import Qt, QTimer, Signal
from qtpy.QtWidgets import (QButtonGroup, QCheckBox, QComboBox, QDoubleSpinBox, QGridLayout, QGroupBox, QHBoxLayout, QLabel,
                            QLineEdit, QPushButton, QRadioButton, QVBoxLayout, QWidget)

from fillet.wizard import emit
from fillet.wizard import metasites
from fillet.wizard import plauscheck
from fillet.wizard import plausmodel as pm
from fillet.wizard import regionmodel as rm
from fillet.wizard import sheetfacts
from fillet.wizard import templates as tpl
from fillet.wizard.issues import Issue

from .style import GLYPH_ERROR, GLYPH_WARNING, SPACE_L, SPACE_S, SPACE_XS, set_property, warning_box
from .widgets.age_picker import AgePicker
from .widgets.row_page import RowPageBase
from .widgets.section import CollapsibleSection
from .widgets.site_map import SiteMap
from .widgets.template_bar import TemplateBar
from .workers import TaskRunner

CHECK_DELAY_MS = 500
SITES_POLL_MS = 1500
INTRO = ("Fillet can down-weight organisms that are ecologically unexpected for the place and age of a sample, so classification is not blind to geography. "
         "This is on by default and nothing needs building: each sample gets its own table when the run starts (it needs FlyGuide and a network connection then). "
         "For offline or repeatable runs, build a curated regional table (the validated route).")
PER_SAMPLE_NOTE = ("In per-sample mode the box, margin and age window below do nothing for the run: each sample uses its own "
                   "coordinates and age. They only drive the button Build one regional table for these sites.")
MARGIN_SINGLE_SITE_TIP = ("The margin is ignored for a single site: it always uses a small box of about 100 km around the "
                          "point. Add a second site, or type the four edges, to use a different area.")
PALAEO_INTRO = ("Fillet uses palaeo databases for samples older than 500 years: the online Neotoma and PBDB fossil databases "
                "(needs internet) and the offline palaeo database that comes with Fillet. Younger samples use modern "
                "records only. The age window below decides which of these applies.")
NO_SITES_TEXT = ("No site locations were found in your sample metadata. Add latitude and longitude columns (and age_BP, the "
                 "age in years before present) in the spreadsheet on the Samples page. The sites then appear here on a map, "
                 "with a bounding box and an age window filled in for you. You can still choose a plausibility mode below.")
BOX_TIP = ("The area around all your sites. A regional site table searches inside this box, so make it as large as the "
           "region the organisms could come from. Default: your sites plus the margin. Change it when your samples "
           "represent a larger or smaller area.")
RADIO_TITLES = {
    pm.MODE_PER_SAMPLE: "Per-sample (needs FlyGuide + network)",
    pm.MODE_REGIONAL: "Curated regional table",
    pm.MODE_NONE: "None",
}
RECOMMENDED_BADGE = "Recommended"
RECOMMENDED_BADGE_TIP = ("What: marks the validated plausibility route. Why: the curated regional table is reproducible and "
                         "works offline once it is built. Impact: none; it is a label. Change nothing here unless you "
                         "prefer another mode.")
PER_SAMPLE_BANNER = ("The curated regional table is the validated route; per-sample needs FlyGuide and a network "
                     "connection.")
PER_SAMPLE_BANNER_NO_TABLE = ("The curated regional table is the validated route when you have a curated regional table "
                              "(build one with Set up a site); per-sample needs FlyGuide and a network connection.")
REGIONAL_NO_TABLE_WARNING = ("No regional table is chosen yet. Until you choose or build one below, this run has no plausibility "
                             "check at all: the per-sample check is off and there is no table to use instead.")
USE_REGIONAL_TEXT = "Use regional table"
USE_REGIONAL_TIP = ("What: switches the plausibility mode to the curated regional table. Why: it is the validated route "
                    "and works offline once built. Impact: the per-sample check is switched off; choose the table below "
                    "(until you do, the run has no plausibility check). Change it back with the radio buttons.")
MODE_TEXT = {
    pm.MODE_PER_SAMPLE: ("Uses the coordinates and ages in the sample sheet. "
                         "Needs FlyGuide and network access to GBIF when the job runs."),
    pm.MODE_REGIONAL: ("Every library uses the same curated regional taxa table, read through the regional-taxa option. "
                       "The validated route; works offline once the table is built. The per-sample check is switched off."),
    pm.MODE_NONE: "Classification does not use where or when the samples were taken.",
}
RADIO_TIPS = {
    pm.MODE_PER_SAMPLE: ("What: each library is checked against the organisms that live, or lived, near its own coordinates "
                         "and age. Why it is the program default: it follows every site without a table of your own. "
                         "Impact: needs FlyGuide and network access to GBIF while the run starts. Change it to the "
                         "curated regional table, the recommended route, when you have one for your region."),
    pm.MODE_REGIONAL: ("What: one curated table of regional taxa is used for every library. Why recommended: it is the "
                       "validated route, reproducible, and works offline once the table is built. Impact: switches the "
                       "per-sample check off. Build one with the button on this page or in Set up a site."),
    pm.MODE_NONE: ("What: no plausibility check. Impact: taxa that could not have lived at the site are not down-weighted. "
                   "Change it only when there are no coordinates and no regional table."),
}
SITE_HINT = ("A table you built for a place and age can be used here. Build one with Set up a site; it is registered when it "
             "finishes and then appears in this list.")
NONE_WARNING = ("Without a plausibility check, taxa that could not have lived at the site at that time are not "
                "down-weighted, so more of them can remain in the results.")
INPUT_ROWS = ("fossil-table", "plausible-taxa", "never-implausible", "captive-prone", "no-never-implausible", "no-captive-prone")
VIEW_TABLE_TEXT = "View / edit table..."
VIEWABLE_ROWS = ("fossil-table", "plausible-taxa", "never-implausible", "captive-prone")
VIEW_NEEDS_FILE = ("Choose an existing table file first, then open it here. The file is only read; edits are saved to a new file "
                   "unless you choose to replace the original.")
FINE_TUNING_ROWS = ("gbif-palaeo-conflict", "pollen-max-tier", "regional-prior-weight")


class PlausibilityPage(RowPageBase):
    PAGE_KEY = "plausibility"
    TITLE = "Plausibility"
    SUBTITLE = ("Weights taxa by how plausible they are for each site and age. On by default; nothing to build unless you "
                "want an offline regional table.")
    STAGE = 5
    WORKFLOWS = ("batch", "metagenome", "classify")

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._loading = False
        self._built_for: Optional[str] = None
        self._coverage: Optional[pm.Coverage] = None
        self._local: Dict[str, List[Issue]] = {}
        self._tasks = TaskRunner(self)
        self._prefetch_running = False
        self.prefetch_progress.connect(self._on_prefetch_progress)
        self._check_timer = QTimer(self)
        self._check_timer.setSingleShot(True)
        self._check_timer.setInterval(CHECK_DELAY_MS)
        self._check_timer.timeout.connect(self.run_checks)
        self.fine_section: Optional[CollapsibleSection] = None

        lay = self.content_layout()
        self.banner = QLabel("")                      # set by show_banner (a build that finished while the wizard was closed)
        self.banner.setWordWrap(True)
        self.banner.setTextFormat(Qt.TextFormat.PlainText)
        self.banner.setProperty("role", "accent")
        self.banner.setAccessibleName("Build result")
        self.banner.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.banner.setVisible(False)
        lay.addWidget(self.banner)
        self.intro = QLabel(INTRO)
        self.intro.setWordWrap(True)
        self.intro.setTextFormat(Qt.TextFormat.PlainText)
        lay.addWidget(self.intro)
        self.palaeo_intro = QLabel(PALAEO_INTRO)
        self.palaeo_intro.setWordWrap(True)
        self.palaeo_intro.setTextFormat(Qt.TextFormat.PlainText)
        self.palaeo_intro.setProperty("role", "dim")
        lay.addWidget(self.palaeo_intro)

        # ---- W96: status, setup check and the one-click safe alternatives
        lay.addWidget(self._build_setup_block())

        # ---- sites taken from the sample metadata
        lay.addWidget(self._build_sites_block())

        # ---- mode block (a key decision)
        self.mode_block = QGroupBox("Plausibility mode")
        self.mode_block.setObjectName("keyBlock")
        block = QVBoxLayout(self.mode_block)
        block.setSpacing(SPACE_S)
        self.mode_group = QButtonGroup(self)
        self.radio_per = QRadioButton(RADIO_TITLES[pm.MODE_PER_SAMPLE])
        self.radio_regional = QRadioButton(RADIO_TITLES[pm.MODE_REGIONAL])
        self.radio_none = QRadioButton(RADIO_TITLES[pm.MODE_NONE])
        # The recommended mode is listed first; the program default (per-sample) is still the one selected for a new run.
        self._radios = {pm.MODE_REGIONAL: self.radio_regional, pm.MODE_PER_SAMPLE: self.radio_per, pm.MODE_NONE: self.radio_none}
        self.radio_regional.setProperty("recommended", True)
        self.per_sample_banner = self._build_per_sample_banner()
        block.addWidget(self.per_sample_banner)
        for mode, radio in self._radios.items():
            self.mode_group.addButton(radio)
            radio.setProperty("option_id", pm.PER_SAMPLE_ID)
            radio.setAccessibleName(pm.MODE_TITLES[mode])
            radio.toggled.connect(lambda checked, m=mode: self._on_mode(m, checked))
            radio.setToolTip(RADIO_TIPS[mode])
            if mode == pm.MODE_REGIONAL:
                self.recommended_badge = QLabel(RECOMMENDED_BADGE)
                self.recommended_badge.setProperty("badge", "recommended")
                self.recommended_badge.setAccessibleName("Recommended mode")
                self.recommended_badge.setToolTip(RECOMMENDED_BADGE_TIP)
                head = QHBoxLayout()
                head.setSpacing(SPACE_S)
                head.addWidget(radio)
                head.addWidget(self.recommended_badge)
                head.addStretch(1)
                block.addLayout(head)
            else:
                block.addWidget(radio)
            describe = QLabel(MODE_TEXT[mode])
            describe.setWordWrap(True)
            describe.setTextFormat(Qt.TextFormat.PlainText)
            describe.setProperty("role", "dim")
            describe.setContentsMargins(SPACE_L, 0, 0, 0)
            block.addWidget(describe)
            if mode == pm.MODE_PER_SAMPLE:
                self.coverage_label = QLabel("")
                self.coverage_label.setWordWrap(True)
                self.coverage_label.setTextFormat(Qt.TextFormat.PlainText)
                self.coverage_label.setContentsMargins(SPACE_L, 0, 0, 0)
                self.coverage_label.setAccessibleName("Sheet coverage")
                self.advice_label = QLabel("")
                self.advice_label.setWordWrap(True)
                self.advice_label.setTextFormat(Qt.TextFormat.PlainText)
                self.advice_label.setProperty("role", "warn")
                self.advice_label.setContentsMargins(SPACE_L, 0, 0, 0)
                block.addWidget(self.coverage_label)
                block.addWidget(self.advice_label)
                block.addWidget(self._build_prefetch_box())
            elif mode == pm.MODE_REGIONAL:
                self.regional_box = QWidget()
                self.regional_layout = QVBoxLayout(self.regional_box)
                self.regional_layout.setContentsMargins(SPACE_L, 0, 0, 0)
                self.regional_warning = warning_box(REGIONAL_NO_TABLE_WARNING)
                self.regional_warning.setVisible(False)
                block.addWidget(self.regional_warning)
                block.addWidget(self.regional_box)
                block.addWidget(self._build_site_box())
            else:
                self.none_warning = warning_box(NONE_WARNING)
                block.addWidget(self.none_warning)
        self.register_field(pm.PER_SAMPLE_ID, self.radio_per)
        lay.addWidget(self.mode_block)

        # ---- GBIF record types (--gbif-basis)
        from .widgets.gbif_basis import GbifBasisBox
        self.basis_box = GbifBasisBox()
        self.basis_box.changed.connect(self._on_basis)
        lay.addWidget(self.basis_box)
        self.register_field("gbif-basis", self.basis_box)

        # ---- inputs block
        self.inputs_block = QGroupBox("Your own lists and tables (optional)")
        self.inputs_layout = QVBoxLayout(self.inputs_block)
        self.inputs_layout.setSpacing(0)
        lay.addWidget(self.inputs_block)

        # ---- fine tuning
        self.fine_holder = QVBoxLayout()
        lay.addLayout(self.fine_holder)

        self.notes_label = QLabel("")
        self.notes_label.setWordWrap(True)
        self.notes_label.setTextFormat(Qt.TextFormat.PlainText)
        self.notes_label.setAccessibleName("Plausibility messages")
        self.notes_label.setVisible(False)
        lay.addWidget(self.notes_label)
        self.add_stretch()

    # ================================================================== W96: setup check and trouble helpers

    def _build_setup_block(self) -> QWidget:
        """Status line (on or off), the 'Check plausibility setup' button and, after a failed check, the safe alternatives."""
        self.setup_block = QGroupBox("Plausibility setup")
        outer = QVBoxLayout(self.setup_block)
        outer.setSpacing(SPACE_S)
        self.status_label = QLabel("")
        self.status_label.setWordWrap(True)
        self.status_label.setTextFormat(Qt.TextFormat.PlainText)
        self.status_label.setAccessibleName("Plausibility status")
        outer.addWidget(self.status_label)
        self.modes_label = QLabel(plauscheck.TWO_MODES_TEXT)
        self.modes_label.setWordWrap(True)
        self.modes_label.setTextFormat(Qt.TextFormat.PlainText)
        self.modes_label.setProperty("role", "dim")
        outer.addWidget(self.modes_label)
        row = QHBoxLayout()
        self.check_setup_button = QPushButton("Check plausibility setup")
        self.check_setup_button.setAutoDefault(False)
        self.check_setup_button.clicked.connect(lambda _c=False: self.check_setup())
        row.addWidget(self.check_setup_button)
        row.addStretch(1)
        outer.addLayout(row)
        self.setup_result = QLabel("")
        self.setup_result.setWordWrap(True)
        self.setup_result.setTextFormat(Qt.TextFormat.PlainText)
        self.setup_result.setAccessibleName("Plausibility setup result")
        self.setup_result.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.setup_result.setVisible(False)
        outer.addWidget(self.setup_result)
        self.helpers_box = QWidget()
        hl = QVBoxLayout(self.helpers_box)
        hl.setContentsMargins(0, 0, 0, 0)
        hl.setSpacing(SPACE_S)
        head = QLabel("Safe alternatives (each is recorded in the profile and in the run manifest):")
        head.setWordWrap(True)
        hl.addWidget(head)
        self.fallback_buttons: Dict[str, QPushButton] = {}
        for kind in plauscheck.FALLBACKS:
            button = QPushButton(plauscheck.FALLBACK_TITLES[kind])
            button.setAutoDefault(False)
            button.clicked.connect(lambda _c=False, k=kind: self.take_fallback(k))
            self.fallback_buttons[kind] = button
            note = QLabel(plauscheck.FALLBACK_CONSEQUENCES[kind])
            note.setWordWrap(True)
            note.setTextFormat(Qt.TextFormat.PlainText)
            note.setProperty("role", "warn" if kind == plauscheck.FB_SKIP else "dim")
            note.setContentsMargins(SPACE_L, 0, 0, 0)
            hl.addWidget(button, 0, Qt.AlignmentFlag.AlignLeft)
            hl.addWidget(note)
        self.helpers_box.setVisible(False)
        outer.addWidget(self.helpers_box)
        self.fallback_label = QLabel("")
        self.fallback_label.setWordWrap(True)
        self.fallback_label.setTextFormat(Qt.TextFormat.PlainText)
        self.fallback_label.setProperty("role", "warn")
        self.fallback_label.setVisible(False)
        outer.addWidget(self.fallback_label)
        return self.setup_block

    def update_status(self) -> None:
        """Refresh the offline status line and the recorded-fallback line."""
        state = self._state
        if state is None:
            return
        self.status_label.setText(plauscheck.status_text(state))
        fb = plauscheck.fallback_of(state)
        self.fallback_label.setText("" if fb is None else "Fallback in use: %s. %s Reason: %s" % (
            plauscheck.FALLBACK_TITLES[fb["kind"]], plauscheck.FALLBACK_CONSEQUENCES[fb["kind"]], fb.get("reason") or "not stated"))
        self.fallback_label.setVisible(fb is not None)

    def check_setup(self) -> bool:
        """Run the setup checks on a worker (FlyGuide, GBIF with a time limit, palaeo database, disk, time). Starts nothing."""
        state = self._state
        if state is None:
            return False
        import copy
        snapshot = copy.deepcopy(state)
        n_sites = self._derived.n_sites if self._derived.has_sites else None
        self.check_setup_button.setEnabled(False)
        self.setup_result.setText("Checking ...")
        self.setup_result.setVisible(True)
        self._tasks.submit("setup-check", lambda: plauscheck.checks_for(snapshot, probe=plauscheck.default_network_probe,
                                                                        n_sites=n_sites), self._on_setup_checked)
        return True

    def _on_setup_checked(self, checks: Any, error: Optional[str]) -> None:
        self.check_setup_button.setEnabled(True)
        if error is not None:
            self.setup_result.setText("The check could not finish: %s\nWhat to do: %s" % (error, plauscheck.what_to_do("other")))
            self.helpers_box.setVisible(True)
            return
        checks = list(checks or [])
        self.setup_checks = checks
        self.setup_result.setText(plauscheck.report_text(checks).replace("Plausibility setup:\n", "", 1)
                                  .split("\n  Safe alternatives")[0])
        self.setup_result.setVisible(True)
        self.helpers_box.setVisible(plauscheck.trouble(checks))

    setup_checks: List[Any] = []

    def take_fallback(self, kind: str) -> bool:
        """One of the three safe alternatives: set the mode, record it in the profile, and say what was lost."""
        state = self._state
        if state is None or kind not in plauscheck.FALLBACKS:
            return False
        reason = "chosen on the Plausibility page after a failed setup check"
        if kind == plauscheck.FB_SKIP:
            if not self.confirm("Skip plausibility", plauscheck.FALLBACK_CONSEQUENCES[kind] + "\n\nSkip it for this run?"):
                return False
        if kind == plauscheck.FB_PALAEO:
            problem = plauscheck.palaeo_db_problem()
            if problem is not None:
                self.setup_result.setText(plauscheck.PALAEO_MISSING_MESSAGE % (plauscheck.palaeo_db_path(), plauscheck.PALAEO_MIN_AGE_YEARS))
                self.setup_result.setVisible(True)
                return False
            window = self.effective_window() if self._derived.has_sites else None
            if window is not None and window[1] <= plauscheck.PALAEO_MIN_AGE_YEARS:
                if not self.confirm("Palaeo database only", "All samples are younger than %d years, so the palaeo database "
                                    "has nothing for them. Continue anyway?" % plauscheck.PALAEO_MIN_AGE_YEARS):
                    return False
        plauscheck.apply_fallback(state, kind, reason=reason)
        self.refresh_rows()
        self._load_mode()
        self.emit_changed()
        if kind == plauscheck.FB_PALAEO:
            self.build_now(use_gbif=False)
        return True

    def _build_per_sample_banner(self) -> QWidget:
        """One line shown while a new run uses the per-sample mode, with a button that switches to the regional table."""
        box = warning_box(PER_SAMPLE_BANNER)
        self.use_regional_button = QPushButton(USE_REGIONAL_TEXT)
        self.use_regional_button.setAutoDefault(False)
        from ..explainer_widgets import set_short_tip
        set_short_tip(self.use_regional_button, "plaus_table_mode")
        self.use_regional_button.clicked.connect(lambda _checked=False: self.use_regional_mode())
        box.layout().addWidget(self.use_regional_button, 0, Qt.AlignmentFlag.AlignLeft)
        box.setVisible(False)
        return box

    def use_regional_mode(self) -> None:
        """The banner button: choose the curated regional table mode."""
        self.radio_regional.setChecked(True)

    def banner_wanted(self) -> bool:
        """True for a new run (not yet saved or opened from a file) that is set to the per-sample mode."""
        state = self._state
        return bool(state is not None and not getattr(state, "profile_path", None) and self.mode() == pm.MODE_PER_SAMPLE)

    _site_entry_count = 0

    def regional_table_available(self) -> bool:
        """True when a regional table is set for the run or at least one built table is registered."""
        state = self._state
        return bool((state is not None and state.options.get(pm.REGIONAL_ID)) or self._site_entry_count > 0)

    def _update_banner(self) -> None:
        """Show the per-sample banner; its button is offered only when there is a regional table to switch to."""
        available = self.regional_table_available()
        self.per_sample_banner.label.setText(PER_SAMPLE_BANNER if available else PER_SAMPLE_BANNER_NO_TABLE)
        self.use_regional_button.setVisible(available)
        self.per_sample_banner.setVisible(self.banner_wanted())

    # ================================================================== sites from the sample metadata

    def _build_sites_block(self) -> QWidget:
        """Map of the sheet's sites, the box around them, the age window and what they mean for the palaeo layer."""
        self._points: List[Any] = []
        self._derived = metasites.derive([])
        self._manual_bbox: Optional[metasites.BBox] = None
        self._manual_window: Optional[List[int]] = None
        self._sites_loading = False
        self._sheet_signature: Any = None
        self._poll = QTimer(self)
        self._poll.setInterval(SITES_POLL_MS)
        self._poll.timeout.connect(self._poll_sheet)

        self.sites_block = QGroupBox("Sites from your sample metadata")
        outer = QVBoxLayout(self.sites_block)
        outer.setSpacing(SPACE_S)
        self.no_sites_label = QLabel(NO_SITES_TEXT)
        self.no_sites_label.setWordWrap(True)
        self.no_sites_label.setTextFormat(Qt.TextFormat.PlainText)
        self.no_sites_label.setAccessibleName("No sites found")
        outer.addWidget(self.no_sites_label)

        self.sites_body = QWidget()
        body = QVBoxLayout(self.sites_body)
        body.setContentsMargins(0, 0, 0, 0)
        body.setSpacing(SPACE_S)
        self.sites_summary = QLabel("")
        self.sites_summary.setWordWrap(True)
        self.sites_summary.setTextFormat(Qt.TextFormat.PlainText)
        self.sites_summary.setAccessibleName("Site summary")
        self.sites_summary.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        body.addWidget(self.sites_summary)
        self.sites_problems = QLabel("")
        self.sites_problems.setWordWrap(True)
        self.sites_problems.setTextFormat(Qt.TextFormat.PlainText)
        self.sites_problems.setProperty("role", "warn")
        self.sites_problems.setAccessibleName("Rows left out of the map")
        body.addWidget(self.sites_problems)
        self.per_sample_note = QLabel(PER_SAMPLE_NOTE)
        self.per_sample_note.setWordWrap(True)
        self.per_sample_note.setTextFormat(Qt.TextFormat.PlainText)
        self.per_sample_note.setProperty("role", "warn")
        self.per_sample_note.setAccessibleName("Per-sample mode note")
        body.addWidget(self.per_sample_note)

        self.site_map = SiteMap()
        self.site_map.setMinimumSize(360, 300)
        self.site_map.setToolTip("Your sites. Hover a marker for its sample name. Wheel zooms, drag pans. Use Draw a new box "
                                 "to replace the box by dragging on the map.")
        self.site_map.bboxChanged.connect(self._on_map_bbox)
        body.addWidget(self.site_map)

        # box: edges, margin, draw, reset
        box_row = QGridLayout()
        box_row.setHorizontalSpacing(SPACE_S)
        self.edge_edits: Dict[str, QLineEdit] = {}
        for col, (key, label) in enumerate((("west", "West"), ("south", "South"), ("east", "East"), ("north", "North"))):
            edit = QLineEdit()
            edit.setAccessibleName(label + " edge of the box")
            edit.setPlaceholderText(label.lower())
            edit.setToolTip("%s edge of the bounding box in degrees. A western edge east of the eastern edge means the box "
                            "crosses the 180 degree line. Default: from your sites plus the margin." % label)
            edit.textEdited.connect(self._on_edge_edited)
            self.edge_edits[key] = edit
            box_row.addWidget(QLabel(label), 0, col)
            box_row.addWidget(edit, 1, col)
        self.west_edit, self.south_edit = self.edge_edits["west"], self.edge_edits["south"]
        self.east_edit, self.north_edit = self.edge_edits["east"], self.edge_edits["north"]
        self.margin_spin = QDoubleSpinBox()
        self.margin_spin.setRange(0.0, 90.0)
        self.margin_spin.setDecimals(1)
        self.margin_spin.setSingleStep(1.0)
        self.margin_spin.setSuffix(" deg")
        self.margin_spin.setValue(metasites.DEFAULT_MARGIN_DEG)
        self.margin_spin.setAccessibleName("Margin around the sites")
        self._margin_tip = ("Extra space added around your outermost sites, in degrees (1 degree is about 111 km). "
                            "Default 5: organisms often come from beyond the exact sampling spot. Raise it for "
                            "mobile or wide-ranging organisms; lower it for a narrow study area. A single site "
                            "uses a small box of about 100 km instead.")
        self.margin_spin.setToolTip(self._margin_tip)
        self.margin_spin.valueChanged.connect(self._on_margin)
        box_row.addWidget(QLabel("Margin"), 0, 4)
        box_row.addWidget(self.margin_spin, 1, 4)
        body.addLayout(box_row)

        buttons = QHBoxLayout()
        self.draw_button = QPushButton("Draw a new box")
        self.draw_button.setCheckable(True)
        self.draw_button.setAutoDefault(False)
        self.draw_button.setToolTip("Turn on box drawing: drag on the map to replace the box, then the map returns to "
                                    "panning. You can also type the four edges above.")
        self.draw_button.toggled.connect(self._on_draw_toggled)
        self.reset_box_button = QPushButton("Reset box to automatic")
        self.reset_box_button.setAutoDefault(False)
        self.reset_box_button.setToolTip("Go back to the box computed from your sites and the margin, dropping any edit "
                                         "you made by hand.")
        self.reset_box_button.clicked.connect(lambda _c=False: self.reset_box())
        self.fit_button = QPushButton("Show all sites")
        self.fit_button.setAutoDefault(False)
        self.fit_button.setToolTip("Zoom the map so every site and the box are visible.")
        self.fit_button.clicked.connect(lambda _c=False: self.site_map.fit_to_markers())
        for b in (self.draw_button, self.reset_box_button, self.fit_button):
            buttons.addWidget(b)
        buttons.addStretch(1)
        body.addLayout(buttons)

        # age window
        age_box = QGroupBox("Age window")
        age_lay = QVBoxLayout(age_box)
        self.use_ages = QCheckBox("Use ages from metadata")
        self.use_ages.setChecked(True)
        self.use_ages.setToolTip("Fill the age window from the age_BP column of the sample sheet (youngest and oldest sample, "
                                 "plus about 10 percent). Untick it to choose the window yourself. The oldest age decides "
                                 "whether the palaeo databases are used: they apply to samples older than %d years."
                                 % metasites.PALAEO_MIN_AGE_YEARS)
        self.use_ages.toggled.connect(self._on_use_ages)
        age_lay.addWidget(self.use_ages)
        row = QVBoxLayout()
        self.age_young = AgePicker(show_strip=False)
        self.age_old = AgePicker(show_strip=False)
        self.age_young.setToolTip("Youngest age of the window, in years before present (switch the unit to ka or Ma). "
                                  "Default: the youngest sample in the sheet minus the margin.")
        self.age_old.setToolTip("Oldest age of the window, in years before present. Default: the oldest sample plus the "
                                "margin. Above %d years the palaeo databases are used." % metasites.PALAEO_MIN_AGE_YEARS)
        self.age_young.age_changed.connect(self._on_age_young)
        self.age_old.age_changed.connect(self._on_age_old)
        for caption, picker in (("From (youngest)", self.age_young), ("To (oldest)", self.age_old)):
            col = QVBoxLayout()
            col.addWidget(QLabel(caption))
            col.addWidget(picker)
            row.addLayout(col)
        age_lay.addLayout(row)
        body.addWidget(age_box)

        action = QHBoxLayout()
        self.build_sites_button = QPushButton("Build one regional table for these sites...")
        self.build_sites_button.setAutoDefault(False)
        self.build_sites_button.setToolTip("Open Set up a site with this box and age already filled in, to build one regional "
                                           "table (a point for a single site, the box for several). Your run is kept and you "
                                           "return here afterwards. Not needed for the per-sample mode.")
        self.build_sites_button.clicked.connect(lambda _c=False: self.build_from_sites())
        action.addWidget(self.build_sites_button)
        self.build_now_button = QPushButton("Build the table now")
        self.build_now_button.setAutoDefault(False)
        self.build_now_button.clicked.connect(lambda _c=False: self.build_now())
        action.addWidget(self.build_now_button)
        action.addStretch(1)
        body.addLayout(action)
        self.build_now_status = QLabel("")
        self.build_now_status.setWordWrap(True)
        self.build_now_status.setTextFormat(Qt.TextFormat.PlainText)
        self.build_now_status.setProperty("role", "dim")
        self.build_now_status.setAccessibleName("Build status")
        body.addWidget(self.build_now_status)
        self.build_controller: Any = None
        self.build_dialog: Any = None
        outer.addWidget(self.sites_body)
        self.sites_body.setVisible(False)
        return self.sites_block

    # ---- reading the sheet

    def _sheet_table(self) -> Optional[Any]:
        """The in-memory sheet as a table, else None (a sheet that is only a file on disk is read on a worker)."""
        wizard = self.wizard()
        return sheetfacts.snapshot(getattr(wizard, "sheet", None)) if wizard is not None else None

    def _signature(self) -> Any:
        table = self._sheet_table()
        if table is None:
            path = self._state.options.get("metadata") if self._state is not None else None
            return ("file", path)
        return ("sheet", tuple(table[0]), tuple(tuple(r) for r in table[1]))

    def refresh_sites(self) -> None:
        """Re-read the sites from the sheet (called when the page opens, on a timer while it is showing, and by tests)."""
        self._sheet_signature = self._signature()
        table = self._sheet_table()
        if table is not None:
            self._on_sites_table(table, None)
            return
        path = self._state.options.get("metadata") if (self._state is not None and self._state.workflow == "batch") else None
        if not path:
            self._on_sites_table(None, None)
            return
        self._tasks.submit("sites", lambda: sheetfacts.table_for(path, None), self._on_sites_table)

    def _on_sites_table(self, table: Any, error: Optional[str]) -> None:
        if error is not None or not table:
            self._points = []
        else:
            from fillet.wizard import sheetedit
            self._points = list(sheetedit.site_points(metasites.sheet_from_table(*table)))
        self._rederive()

    def _poll_sheet(self) -> None:
        if self._state is not None and self._signature() != self._sheet_signature:
            self.refresh_sites()

    def showEvent(self, event: Any) -> None:  # noqa: N802
        super().showEvent(event)
        if self.in_transit():
            return
        self._poll.start()
        if self._state is not None and self._signature() != self._sheet_signature:
            self.refresh_sites()

    def hideEvent(self, event: Any) -> None:  # noqa: N802
        self._poll.stop()
        super().hideEvent(event)

    # ---- derived values

    def derived(self) -> "metasites.Derived":
        return self._derived

    def _rederive(self) -> None:
        self._derived = metasites.derive(self._points, margin_deg=self.margin_spin.value())
        self._render_sites()

    def effective_bbox(self) -> Optional[metasites.BBox]:
        return self._manual_bbox if self._manual_bbox is not None else self._derived.bbox

    def effective_window(self) -> Optional[tuple]:
        """(youngest, oldest) in years: from the metadata while the toggle is on, else what the user chose."""
        if self.use_ages.isChecked():
            d = self._derived
            return None if d.window_min is None else (d.window_min, d.window_max)
        if self._manual_window is not None:
            return tuple(self._manual_window)
        return (self.age_young.age_years(), self.age_old.age_years())

    def box_is_manual(self) -> bool:
        return self._manual_bbox is not None

    def sites_text(self) -> str:
        """The summary sentence as shown."""
        return self.sites_summary.text()

    def _render_sites(self) -> None:
        d = self._derived
        has = d.has_sites
        self.no_sites_label.setVisible(not has)
        self.sites_body.setVisible(has)
        self.site_map.set_markers([(m.name, m.lat, m.lon) for m in d.markers])
        problems = d.problems
        self.sites_problems.setVisible(bool(problems))
        shown = problems[:5] + (["and %d more" % (len(problems) - 5)] if len(problems) > 5 else [])
        self.sites_problems.setText(("%s Left out of the map: " % GLYPH_WARNING) + "; ".join(shown) if problems else "")
        if not has:
            self.site_map.set_bbox(None)
            self.sites_summary.setText("")
            return
        box = self.effective_bbox()
        self.site_map.set_bbox(box)
        self._set_edges(box)
        if self.use_ages.isChecked():
            self._set_pickers(d.window_min, d.window_max)
        window = self.effective_window()
        self.age_young.setEnabled(not self.use_ages.isChecked())
        self.age_old.setEnabled(not self.use_ages.isChecked())
        self.sites_summary.setText(metasites.summary(d, window=None if self.use_ages.isChecked() else window, bbox=box))
        self.reset_box_button.setEnabled(self.box_is_manual())
        self._update_site_notes()
        if self._first_fit:
            self._first_fit = False
            self.site_map.fit_to_markers()

    _first_fit = True

    def _update_site_notes(self) -> None:
        """Per-sample note (the box and window do not drive the run) and the margin box of a single site (ignored)."""
        self.per_sample_note.setVisible(self.mode() == pm.MODE_PER_SAMPLE)
        single = self._derived.has_sites and self._derived.n_sites == 1
        self.margin_spin.setEnabled(not single)
        self.margin_spin.setToolTip(MARGIN_SINGLE_SITE_TIP if single else self._margin_tip)

    # ---- what the page remembers in the profile and in drafts

    def _remember(self) -> None:
        """Write the box (when drawn or typed), margin and age window into the state, and tell the window when it changed."""
        state = self._state
        if state is None or self._loading_site or self._restored_for is not state:
            return
        before = dict(state.wizard_ui.get(pm.SITE_UI_KEY) or {})
        use_ages = self.use_ages.isChecked()
        window = None if use_ages else list(self._manual_window or [self.age_young.age_years(), self.age_old.age_years()])
        pm.set_site_settings(state, box=self._manual_bbox, margin_deg=self.margin_spin.value(), use_ages=use_ages, window=window)
        if dict(state.wizard_ui.get(pm.SITE_UI_KEY) or {}) != before:
            self.emit_changed()

    _loading_site = False
    _restored_for: Any = None

    def _restore_site_settings(self) -> None:
        """Put the remembered box, margin and age window back on the page (defaults when nothing was saved)."""
        saved = pm.site_settings_of(self._state) if self._state is not None else {}
        self._restored_for = self._state
        self._loading_site = True
        try:
            self.margin_spin.blockSignals(True)
            self.margin_spin.setValue(saved.get("margin_deg", pm.DEFAULT_MARGIN_DEG))
            self.margin_spin.blockSignals(False)
            self._manual_bbox = tuple(saved["box"]) if "box" in saved else None
            use_ages = saved.get("use_ages", True)
            self._manual_window = list(saved["window"]) if "window" in saved else None
            self.use_ages.blockSignals(True)
            self.use_ages.setChecked(use_ages)
            self.use_ages.blockSignals(False)
            if not use_ages and self._manual_window is not None:
                self._set_pickers(*self._manual_window)
        finally:
            self._loading_site = False

    def _set_edges(self, box: Optional[metasites.BBox]) -> None:
        self._sites_loading = True
        try:
            for key, value in zip(("west", "south", "east", "north"), box if box is not None else (None,) * 4):
                text = "" if value is None else metasites._fmt(float(value))
                if self.edge_edits[key].text() != text and not self.edge_edits[key].hasFocus():
                    self.edge_edits[key].setText(text)
        finally:
            self._sites_loading = False

    def _set_pickers(self, lo: Optional[int], hi: Optional[int]) -> None:
        if lo is None or hi is None:
            return
        self._sites_loading = True
        try:
            self.age_young.set_age_years(lo)
            self.age_old.set_age_years(hi)
        finally:
            self._sites_loading = False

    # ---- edits

    def _on_margin(self, _value: float) -> None:
        if not self._sites_loading:
            self._rederive()
            self._remember()

    def _on_map_bbox(self, west: float, south: float, east: float, north: float) -> None:
        self._manual_bbox = (west, south, east, north)
        self.draw_button.setChecked(False)
        self._render_sites()
        self._remember()

    def _on_edge_edited(self, _text: str) -> None:
        if self._sites_loading:
            return
        values = []
        for key in ("west", "south", "east", "north"):
            try:
                values.append(float(self.edge_edits[key].text().strip()))
            except ValueError:
                return
        west, south, east, north = values
        if not (-180 <= west <= 180 and -180 <= east <= 180 and -90 <= south < north <= 90) or west == east:
            return
        self._manual_bbox = (west, south, east, north)
        self.site_map.set_bbox(self._manual_bbox)
        self.sites_summary.setText(metasites.summary(self._derived, window=None if self.use_ages.isChecked()
                                                     else self.effective_window(), bbox=self._manual_bbox))
        self.reset_box_button.setEnabled(True)
        self._remember()

    def reset_box(self) -> None:
        """Drop a hand-made box and go back to the automatic one."""
        self._manual_bbox = None
        self._render_sites()
        self.site_map.fit_to_markers()
        self._remember()

    def _on_draw_toggled(self, on: bool) -> None:
        self.site_map.set_mode("bbox" if on else "pan")

    def _on_use_ages(self, on: bool) -> None:
        if not on:
            self._manual_window = [self.age_young.age_years(), self.age_old.age_years()]
        self._render_sites()
        self._remember()

    def _on_age_young(self, years: int) -> None:
        if self._sites_loading:
            return
        old = self.age_old.age_years()
        if years > old:
            self._set_pickers(years, years)
        self._manual_window = [self.age_young.age_years(), self.age_old.age_years()]
        self._render_sites()
        self._remember()

    def _on_age_old(self, years: int) -> None:
        if self._sites_loading:
            return
        young = self.age_young.age_years()
        if years < young:
            self._set_pickers(years, years)
        self._manual_window = [self.age_young.age_years(), self.age_old.age_years()]
        self._render_sites()
        self._remember()

    # ---- hand the values to the Set up a site flow

    def site_prefill(self) -> Dict[str, Any]:
        """The ``[site]`` table for one regional table made from these sites (empty without sites)."""
        d = self._derived
        if not d.has_sites:
            return {}
        age = d.representative_age if self.use_ages.isChecked() else self.age_old.age_years()
        return metasites.site_table(d, bbox=self._manual_bbox, age_years=age)

    def build_from_sites(self) -> bool:
        """Open Set up a site with the box and age of these sites filled in (the run is kept aside)."""
        wizard = self.wizard()
        prefill = self.site_prefill()
        if wizard is None or not prefill or not hasattr(wizard, "start_setup"):
            return False
        return bool(wizard.start_setup("prepare-site", site=prefill))

    # ================================================================== site tables and per-sample pre-build

    def _build_site_box(self) -> QWidget:
        """Regional mode: use a table built for a site, or go and build one."""
        self.site_box = QWidget()
        lay = QVBoxLayout(self.site_box)
        lay.setContentsMargins(SPACE_L, 0, 0, 0)
        lay.setSpacing(SPACE_S)
        self.site_hint = QLabel(SITE_HINT)
        self.site_hint.setWordWrap(True)
        self.site_hint.setTextFormat(Qt.TextFormat.PlainText)
        self.site_hint.setProperty("role", "dim")
        lay.addWidget(self.site_hint)
        row = QHBoxLayout()
        self.site_combo = QComboBox()
        self.site_combo.setAccessibleName("Site tables you built")
        self.site_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.site_combo.setMinimumContentsLength(18)
        self.use_site_button = QPushButton("Use this site table")
        self.use_site_button.setToolTip("Use the chosen table as the one regional table of this run")
        self.use_site_button.clicked.connect(lambda _c=False: self.use_selected_site_table())
        self.setup_site_button = QPushButton("Set up a site...")
        self.setup_site_button.setToolTip("Open the Site step to build a table for a place and age (this starts a new set-up)")
        self.setup_site_button.clicked.connect(lambda _c=False: self.open_site_setup())
        self.view_site_button = QPushButton(VIEW_TABLE_TEXT)
        self.view_site_button.setToolTip("Open the chosen site table in a table window to look through it or edit it.")
        self.view_site_button.clicked.connect(lambda _c=False: self.view_site_table())
        self.view_site_button.setAutoDefault(False)
        row.addWidget(self.site_combo, 1)
        lay.addLayout(row)
        buttons = QHBoxLayout()                 # a second row: all four controls side by side are wider than a narrow page
        buttons.addWidget(self.view_site_button)
        buttons.addWidget(self.use_site_button)
        buttons.addWidget(self.setup_site_button)
        buttons.addStretch(1)
        lay.addLayout(buttons)
        for b in (self.use_site_button, self.setup_site_button):
            b.setAutoDefault(False)
        self._set_site_entries([])
        return self.site_box

    def _build_prefetch_box(self) -> QWidget:
        """Per-sample mode: build the sheet's tables now, so the run finds them in the cache."""
        self.prefetch_box = QWidget()
        lay = QVBoxLayout(self.prefetch_box)
        lay.setContentsMargins(SPACE_L, 0, 0, 0)
        lay.setSpacing(SPACE_S)
        row = QHBoxLayout()
        self.prefetch_button = QPushButton("Pre-build per-sample tables now")
        self.prefetch_button.setAutoDefault(False)
        self.prefetch_button.clicked.connect(lambda _c=False: self.start_prebuild_screen())
        row.addWidget(self.prefetch_button)
        self.view_sample_button = QPushButton(VIEW_TABLE_TEXT)
        self.view_sample_button.setAutoDefault(False)
        self.view_sample_button.setToolTip("Choose one of the per-sample tables in the cache folder and open it in a table window.")
        self.view_sample_button.clicked.connect(lambda _c=False: self.view_sample_table())
        row.addWidget(self.view_sample_button)
        row.addStretch(1)
        lay.addLayout(row)
        self.prefetch_status = QLabel("")
        self.prefetch_status.setWordWrap(True)
        self.prefetch_status.setTextFormat(Qt.TextFormat.PlainText)
        self.prefetch_status.setAccessibleName("Pre-build progress")
        lay.addWidget(self.prefetch_status)
        self.prefetch_cache = QLabel("")
        self.prefetch_cache.setWordWrap(True)
        self.prefetch_cache.setTextFormat(Qt.TextFormat.PlainText)
        self.prefetch_cache.setProperty("role", "dim")
        self.prefetch_cache.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.prefetch_cache)
        self._prefetch_running = False
        return self.prefetch_box

    def _set_site_entries(self, entries: List[Any]) -> None:
        self.site_combo.clear()
        for entry in entries:
            text = entry.id + ("   (%s)" % entry.notes if entry.notes else "")
            self.site_combo.addItem(text, entry.path)
        has = bool(entries)
        self._site_entry_count = len(entries)
        if getattr(self, "per_sample_banner", None) is not None and getattr(self, "use_regional_button", None) is not None:
            self._update_banner()
        if not has:
            self.site_combo.addItem("No site table has been built yet", None)
        self.site_combo.setEnabled(has)
        self.use_site_button.setEnabled(has)

    def _request_site_tables(self) -> None:
        self._tasks.submit("site-tables", pm.registered_site_tables, self._on_site_tables)

    def _on_site_tables(self, entries: Any, error: Optional[str]) -> None:
        self._set_site_entries(list(entries or []) if error is None else [])

    def use_selected_site_table(self) -> bool:
        """Make the chosen site table this run's one regional table."""
        path = self.site_combo.currentData()
        if not path or self._state is None:
            return False
        pm.use_site_table(self._state, str(path))
        self.refresh_rows()
        self._load_mode()
        self.run_checks()
        self.emit_changed()
        return True

    def open_site_setup(self) -> bool:
        """Jump to the Site step (a new set-up; the window asks before it replaces unsaved changes)."""
        wizard = self.wizard()
        if wizard is None or not hasattr(wizard, "start_setup"):
            return False
        return bool(wizard.start_setup("prepare-site"))

    # ---- pre-build

    prefetch_progress = Signal(int, int, str)

    def prefetch_cache_text(self) -> str:
        state = self._state
        folder = state.options.get("eco-cache-dir") if state is not None else None
        if not folder:
            try:
                from fillet import plausibility
                folder = str(plausibility._per_sample_cache_root(None))
            except Exception:                                  # noqa: BLE001 - only a display line
                folder = "the default cache folder"
        text = ("Tables are stored in %s. The run must use the same folder on the computer that runs it; set it under "
                "Advanced if the run happens elsewhere." % folder)
        if state is not None and emit.launch_method(state) == "none":
            text += " You chose not to start the run from here, so check that the computer that runs the script can read this folder."
        return text

    def start_prefetch(self) -> bool:
        """Build every distinct site of the sheet on a worker; failures are listed, never fatal."""
        if self._state is None or self._prefetch_running:
            return False
        import copy
        state = copy.deepcopy(self._state)
        wizard = self.wizard()
        edited = sheetfacts.snapshot(getattr(wizard, "sheet", None)) if wizard is not None else None
        path = state.options.get("metadata") if state.workflow == "batch" else None
        if edited is None and not path:
            self.prefetch_status.setText("There is no sheet yet. Fill in the Samples page first.")
            return False
        self._prefetch_running = True
        self.prefetch_button.setEnabled(False)
        self.prefetch_status.setText("Looking at the sheet ...")
        self.prefetch_cache.setText(self.prefetch_cache_text())
        from .workers import gui_emitter
        progress_emit = gui_emitter(self, "prefetch_progress")

        def work() -> Any:
            from fillet import plausibility
            table = sheetfacts.table_for(path, edited)
            if table is None:
                return [], [], 0
            jobs = pm.prefetch_jobs(table[0], table[1], state)
            built, failed = pm.run_prefetch(jobs, plausibility.build_sample_plausibility,
                                            lambda i, n, label: progress_emit(i, n, label))
            return built, failed, len(jobs)

        self._tasks.submit("prefetch", work, self._on_prefetched)
        return True

    # ---- progress-screen builds

    def open_build_screen(self, build: Any) -> bool:
        """Show the progress screen for *build* (a method so tests can look at it)."""
        from .widgets.build_progress import BuildController, BuildProgressDialog
        if self.build_controller is not None and self.build_controller.running:
            if self.build_dialog is not None:
                self.build_dialog.show()
                self.build_dialog.raise_()
            return True
        self.build_controller = BuildController(build, self)
        self.build_dialog = BuildProgressDialog(self.build_controller, self)
        self.build_dialog.viewRequested.connect(lambda path: self.open_viewer(path, lambda *_a: None))
        self.build_controller.finished.connect(lambda _c: self._after_build())
        self.build_dialog.show()
        return True

    def _after_build(self) -> None:
        ctl = self.build_controller
        if ctl is None:
            return
        if ctl.spec.kind == "regional":
            reg = ctl.registration
            if reg and reg[1]:
                self._request_site_tables()
            self.build_now_status.setText(
                "Built: %s" % ctl.result_table() if ctl.model.succeeded else "The build did not finish; open it again to retry.")
        else:
            self.prefetch_status.setText("\n".join(ctl.model.summary_lines()) if ctl.model.finished else "")

    def use_built_table(self, path: str) -> None:
        """Make a table the screen just built the regional table of this run."""
        if self._state is None:
            return
        pm.use_site_table(self._state, path)
        self.refresh_rows()
        self._load_mode()
        self.run_checks()
        self.emit_changed()

    def build_now(self, use_gbif: bool = True) -> bool:
        """Open the progress screen for one regional table made from the sites' box and age.

        With *use_gbif* False the table comes from the bundled palaeo database only (the palaeo-only fallback)."""
        from fillet.wizard import buildspecs, sitegeo
        prefill = dict(self.site_prefill())
        if prefill and not use_gbif:
            prefill["use_gbif"] = False
        state = self._state
        if state is None or not prefill:
            self.build_now_status.setText("There are no sites with coordinates in the sample sheet yet.")
            return False
        wizard = self.wizard()
        folder = pm.suggest_site_folder()
        nodes, names = state.options.get("nodes"), state.options.get("names")
        site = sitegeo.spec_from_table(prefill, nodes=nodes or None, names=names or None)
        try:
            found = sitegeo.flyguide_dir() is not None
        except Exception:                                      # noqa: BLE001 - only a status hint
            found = False
        build = buildspecs.regional_spec(site, folder, flyguide_found=found, use_table=self.use_built_table)
        from .build_launch import start_build
        return start_build(self, build, what=str(getattr(site, "name", "") or ""), status=self.build_now_status.setText)

    def start_prebuild_screen(self) -> bool:
        """Read the sheet on a worker, then open one combined progress screen for every distinct site."""
        if self._state is None or self._prefetch_running:
            return False
        import copy
        state = copy.deepcopy(self._state)
        wizard = self.wizard()
        edited = sheetfacts.snapshot(getattr(wizard, "sheet", None)) if wizard is not None else None
        path = state.options.get("metadata") if state.workflow == "batch" else None
        if edited is None and not path:
            self.prefetch_status.setText("There is no sheet yet. Fill in the Samples page first.")
            return False
        self.prefetch_status.setText("Looking at the sheet ...")
        self.prefetch_cache.setText(self.prefetch_cache_text())

        def work() -> Any:
            table = sheetfacts.table_for(path, edited)
            return pm.prefetch_jobs(table[0], table[1], state) if table is not None else []

        self._tasks.submit("prebuild-jobs", work, lambda jobs, error: self._on_prebuild_jobs(state, jobs, error))
        return True

    def _on_prebuild_jobs(self, state: Any, jobs: Any, error: Optional[str]) -> None:
        if error is not None:
            self.prefetch_status.setText("Pre-building failed: %s" % error)
            return
        if not jobs:
            self.prefetch_status.setText("No library in the sheet has coordinates, so there is nothing to build.")
            return
        from fillet.wizard import buildspecs
        folder = os.path.join(os.path.expanduser("~"), ".cache", "fillet", "plausibility", "prebuild")
        groups = sorted({g for j in jobs for g in (j.kwargs.get("taxa_groups") or ["animals", "plants"])})
        build = buildspecs.samples_spec(jobs, folder, cache_text=self.prefetch_cache_text(), groups=groups)
        self.prefetch_status.setText("%d site%s ready to build." % (len(jobs), "" if len(jobs) == 1 else "s"))
        from .build_launch import start_build
        start_build(self, build, what="%d site%s" % (len(jobs), "" if len(jobs) == 1 else "s"), status=self.prefetch_status.setText)

    def _on_prefetch_progress(self, index: int, total: int, label: str) -> None:
        self.prefetch_status.setText("site %d of %d: %s" % (index, total, label))

    def _on_prefetched(self, result: Any, error: Optional[str]) -> None:
        self._prefetch_running = False
        self.prefetch_button.setEnabled(True)
        if error is not None or result is None:
            self.prefetch_status.setText("Pre-building failed: %s" % error)
            return
        built, failed, total = result
        if total == 0:
            self.prefetch_status.setText("No library in the sheet has coordinates, so there is nothing to build.")
            return
        lines = ["Built %d of %d site%s." % (len(built), total, "" if total == 1 else "s")]
        lines += ["%s %s: %s\n    %s" % (GLYPH_WARNING, label, why, plauscheck.explain_error(why).replace("\n", "\n    ")) for label, why in failed]
        if failed:
            self.helpers_box.setVisible(True)             # W96: a failed build offers the safe alternatives too
        self.prefetch_status.setText("\n".join(lines))
        set_property(self.prefetch_status, "role", "warn" if failed else "")

    # ================================================================== build

    def _record(self, rid: str) -> Optional[Any]:
        rec = self._state.catalogue.find(rid)
        return rec

    # ---- table viewer

    def _row_with_view_button(self, record: Any) -> QWidget:
        """The option row of a table file with a 'View / edit table...' button beside it."""
        holder = QWidget()
        lay = QVBoxLayout(holder)               # the button sits under the row: beside it the pair is wider than a narrow page
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(SPACE_XS)
        lay.addWidget(self.make_row(record), 1)
        button = QPushButton(VIEW_TABLE_TEXT)
        button.setAutoDefault(False)
        button.setProperty("table_option", record.id)
        button.setToolTip("Open this table in a window to scroll through it and edit cells. Edits are saved to a new file "
                          "unless you choose to replace the original.")
        button.clicked.connect(lambda _c=False, rid=record.id: self.view_table(rid))
        lay.addWidget(button, 0, Qt.AlignmentFlag.AlignLeft)
        template = tpl.template_for_option(record.id)
        if template is None or template.id not in tpl.OVERRIDE_IDS:     # the fossil table has its own page
            return holder
        outer = QWidget()                                       # the row with a template bar below it
        box = QVBoxLayout(outer)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(SPACE_S)
        box.addWidget(holder)
        bar = TemplateBar(template.id, profile_provider=lambda: getattr(self._state, "profile_path", "") or "",
                          load_handler=lambda path, rid=record.id: self._use_filled_template(rid, path))
        bar.setProperty("table_option", record.id)
        box.addWidget(bar)
        return outer

    def template_bar_for(self, option_id: str) -> Optional[TemplateBar]:
        """The template bar under the row of *option_id* (None for a row that has none)."""
        for bar in self.findChildren(TemplateBar):
            if bar.property("table_option") == option_id:
                return bar
        return None

    def _use_filled_template(self, option_id: str, path: str) -> None:
        """A filled template that passed the check becomes the file of the option."""
        if self._state is None:
            return
        self._state.set_option(option_id, path)
        self.refresh_rows()
        self._load_mode()
        self.run_checks()
        self.emit_changed()

    def option_path(self, option_id: str) -> str:
        import os
        value = self._state.options.get(option_id) if self._state is not None else None
        return os.path.expanduser(str(value)) if isinstance(value, str) and value else ""

    def open_viewer(self, path: str, on_saved: Any) -> Any:
        """Open *path* in a table window (a method so tests can replace it)."""
        from .widgets.table_viewer import open_table_viewer
        return open_table_viewer(self, path, on_saved=on_saved)

    def view_table(self, option_id: str) -> bool:
        """Open the table named by *option_id* in the table viewer."""
        import os
        path = self.option_path(option_id)
        if not path or not os.path.isfile(path):
            self.inform("View / edit table", VIEW_NEEDS_FILE)
            return False
        return self.open_viewer(path, lambda opened, written, rid=option_id: self._on_table_saved(rid, opened, written)) is not None

    def _on_table_saved(self, option_id: str, opened: str, written: str) -> None:
        """After a save to another file, offer to point the option at the edited file."""
        import os
        if self._state is None:
            return
        current = self.option_path(option_id)
        if current and os.path.abspath(written) == os.path.abspath(current):
            return                                              # the file the setting already points at was replaced
        if not self.confirm("Use the edited table?", "The edited table was saved as\n\n%s\n\nUse it for this setting instead of the "
                            "current file? The original file is not changed." % written):
            return
        self._state.set_option(option_id, written)
        self.refresh_rows()
        self._load_mode()
        self.run_checks()
        self.emit_changed()

    def view_site_table(self) -> bool:
        """Open the site table chosen in the list."""
        import os
        path = self.site_combo.currentData()
        if not path or not os.path.isfile(str(path)):
            self.inform("View / edit table", "Choose a site table from the list first.")
            return False

        def saved(opened: str, written: str) -> None:
            if os.path.abspath(written) == os.path.abspath(str(path)) or self._state is None:
                return
            if self.confirm("Use the edited table?", "The edited table was saved as\n\n%s\n\nUse it as the one regional table of "
                            "this run? The site table you opened is not changed." % written):
                pm.use_site_table(self._state, written)
                self.refresh_rows()
                self._load_mode()
                self.run_checks()
                self.emit_changed()
        return self.open_viewer(str(path), saved) is not None

    def choose_table_file(self, folder: str) -> str:
        """Ask for a table file to look at (a method so tests can replace it)."""
        from qtpy.QtWidgets import QFileDialog
        path, _f = QFileDialog.getOpenFileName(self, "Choose a per-sample table", folder, "Tables (*.tsv *.csv *.txt *.gz);;All files (*)")
        return path or ""

    def view_sample_table(self) -> bool:
        """Pick one of the per-sample tables from the cache folder and open it."""
        import os
        state = self._state
        folder = state.options.get("eco-cache-dir") if state is not None else None
        if not folder:
            try:
                from fillet import plausibility
                folder = str(plausibility._per_sample_cache_root(None))
            except Exception:                                  # noqa: BLE001 - the chooser starts in the home folder instead
                folder = os.path.expanduser("~")
        path = self.choose_table_file(os.path.expanduser(str(folder)))
        if not path:
            return False
        return self.open_viewer(path, lambda _o, _w: None) is not None

    def _build_rows(self, state: Any) -> None:
        """Create the option rows once per workflow (they need the state)."""
        for container in (self.regional_layout, self.inputs_layout):
            while container.count():
                item = container.takeAt(0)
                widget = item.widget()
                if widget is not None:
                    widget.setParent(None)
                    widget.deleteLater()
        if self.fine_section is not None:
            self.fine_holder.removeWidget(self.fine_section)
            self.fine_section.setParent(None)
            self.fine_section.deleteLater()
            self.fine_section = None
        self._row_map.clear()
        self._fields = {pm.PER_SAMPLE_ID: self.radio_per}
        self._built_for = state.workflow
        self._defaults = state.defaults()
        regional = self._record(pm.REGIONAL_ID)
        if regional is not None:
            self.regional_layout.addWidget(self._row_with_view_button(regional))
        for rid in INPUT_ROWS:
            rec = self._record(rid)
            if rec is not None:
                self.inputs_layout.addWidget(self._row_with_view_button(rec) if rid in VIEWABLE_ROWS else self.make_row(rec))
        fine = [self._record(r) for r in FINE_TUNING_ROWS]
        fine = [r for r in fine if r is not None]
        self.fine_section = CollapsibleSection("plausibility-fine", "Fine-tuning (modern records, pollen, regional weight)", fine,
                                               self.make_row)
        self.fine_holder.addWidget(self.fine_section)

    # ================================================================== page contract

    def show_banner(self, text: str) -> None:
        """Show (or, with empty text, hide) the line above the page that says what a finished build produced."""
        self.banner.setText(text or "")
        self.banner.setVisible(bool(text))

    def _on_basis(self, value: str) -> None:
        """The GBIF record-type boxes changed: store ``--gbif-basis`` (nothing ticked goes back to the default)."""
        if self._state is None or self._loading:
            return
        if not value:
            self.basis_box.set_value(",".join(rm.GBIF_DEFAULT_BASIS))
            return
        try:
            self._state.set_option("gbif-basis", value)
        except KeyError:
            return
        self.emit_changed("plausibility")

    def _load_basis(self, state: Any) -> None:
        try:
            value = state.get_option("gbif-basis")
        except KeyError:
            value = None
        self.basis_box.set_value(str(value or ",".join(rm.GBIF_DEFAULT_BASIS)))
        self.basis_box.setVisible(state.workflow == "batch")

    def set_state(self, state: Any) -> None:
        self._state = state
        if self._built_for != state.workflow:
            self._build_rows(state)
        else:
            self.refresh_rows()
        self._load_basis(state)
        self._restore_site_settings()
        pm.apply_new_run_default(state)                    # no-op unless plausmodel.NEW_RUN_DEFAULT_MODE is changed
        self._load_mode()
        self._request_facts()
        self.refresh_sites()
        self._request_site_tables()
        self.run_checks()

    def get_state(self, state: Any) -> None:
        self._state = state
        self._remember()

    def mode(self) -> str:
        return pm.mode_of(self._state) if self._state is not None else pm.MODE_PER_SAMPLE

    def _load_mode(self) -> None:
        self._loading = True
        try:
            self._radios[self.mode()].setChecked(True)
        finally:
            self._loading = False
        self._sync_mode_widgets()

    def _sync_mode_widgets(self) -> None:
        mode = self.mode()
        self.regional_box.setVisible(mode == pm.MODE_REGIONAL)
        self.site_box.setVisible(mode == pm.MODE_REGIONAL)
        self.prefetch_box.setVisible(mode == pm.MODE_PER_SAMPLE)
        self.prefetch_cache.setText(self.prefetch_cache_text() if self._state is not None else "")
        self.none_warning.setVisible(mode == pm.MODE_NONE)
        self.regional_warning.setVisible(self._state is not None and pm.regional_table_missing(self._state))
        self._update_banner()
        self.update_status()
        self.coverage_label.setVisible(mode == pm.MODE_PER_SAMPLE)
        self._update_site_notes()
        self._update_coverage()

    # ================================================================== mode

    def _on_mode(self, mode: str, checked: bool) -> None:
        if not checked or self._loading or self._state is None:
            return
        state = self._state
        if mode == pm.MODE_NONE and state.options.get(pm.REGIONAL_ID):
            if not self.confirm("Plausibility", "Choosing none clears the regional table you set. Continue?"):
                self._load_mode()
                return
        pm.apply_mode(state, mode)
        self.refresh_rows()
        self._sync_mode_widgets()
        self.emit_changed()

    def _update_coverage(self) -> None:
        if self._state is None:
            return
        self.coverage_label.setText(pm.coverage_line(self._coverage))
        self.advice_label.setText(pm.coverage_advice(self._coverage, self.mode()))
        self.advice_label.setVisible(bool(self.advice_label.text()) and self.mode() == pm.MODE_PER_SAMPLE)

    # ================================================================== worker: sheet coverage and input checks

    def _request_facts(self) -> None:
        state = self._state
        wizard = self.wizard()
        edited = sheetfacts.snapshot(getattr(wizard, "sheet", None)) if wizard is not None else None
        path = state.options.get("metadata") if state.workflow == "batch" else None
        if edited is None and not path:
            self._on_facts(None, None)
            return
        self._tasks.submit("facts", lambda: sheetfacts.facts_for(sheetfacts.table_for(path, edited)), self._on_facts)

    def _on_facts(self, facts: Any, error: Optional[str]) -> None:
        if error is None and facts:
            self._coverage = pm.Coverage(facts["libraries"], facts["with_coordinates"], facts["with_age"])
        else:
            self._coverage = None
        self._update_coverage()

    def row_changed(self, option_id: str) -> None:
        if option_id == pm.REGIONAL_ID and self._state is not None:
            self._sync_mode_widgets()
        if option_id in pm.INPUT_FILE_IDS or option_id == "plausible-taxon":
            self._check_timer.start()

    def run_checks(self) -> None:
        """Check the plausibility inputs that are set (existence, readability, parse) on the worker."""
        if self._state is None:
            return
        values = pm.input_values(self._state)
        if not values:
            self._on_checked([], None)
            return
        self._tasks.submit("inputs", lambda: pm.check_inputs(values), self._on_checked)

    def _on_checked(self, problems: Any, error: Optional[str]) -> None:
        self._local = {}
        if error is not None:
            problems = [pm.InputProblem("", "the inputs could not be checked: %s" % error)]
        for problem in problems or []:
            rid = problem.option_id
            self._local.setdefault(rid, []).append(
                Issue("error", "PLAUSIBILITY_INPUT_INVALID", problem.message, page=self.PAGE_KEY, field=rid or None,
                      source="plausibility"))
        self._apply_issues()

    # ================================================================== issues

    def report_received(self, report: Any) -> None:
        self._apply_issues()

    def _apply_issues(self) -> None:
        report = self._report
        for rid, row in self._row_map.items():
            issues = list(self._local.get(rid, []))
            if report is not None:
                known = {i.message for i in issues}
                issues.extend(i for i in report.for_field(rid) if i.message not in known)
            row.set_issues(issues)
        lines: List[str] = []
        general = list(self._local.get("", []))
        if report is not None:
            general.extend(i for i in report.by_page().get(self.PAGE_KEY, []) if i.field not in self._row_map)
        for issue in general:
            lines.append("%s %s" % (GLYPH_ERROR if issue.severity == "error" else GLYPH_WARNING, issue.message))
        self.notes_label.setText("\n".join(lines))
        self.notes_label.setVisible(bool(lines))

    # ================================================================== misc

    def focus_field(self, field_id: str) -> bool:
        if field_id in ("gbif-palaeo-conflict", "pollen-max-tier", "regional-prior-weight") and self.fine_section is not None:
            self.fine_section.set_expanded(True)
        return super().focus_field(field_id)
