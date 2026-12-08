"""Map page: place the samples on an offline map and set the plausibility region.

* The map shows one dot per library of the sample sheet that has coordinates. A dot and a row of the table beside the map
  are linked in both directions (by sheet row; the label is the sample id). Drag a dot to move it, select a row and click the
  map to place a sample that has no coordinates yet, or set one site-wide point and apply it to every sample. Every change
  writes latitude and longitude into the sample table (one undoable edit; the Samples page sees it at once).
* The plausibility region is the box (or polygon) GBIF is queried over. It starts as a generous automatic estimate around
  the samples; drag its handles, draw a polygon or type the four edges to take it over. A region you set replaces the
  per-sample "point plus radius" box, is kept in the run profile and is written next to the launch script as
  ``<name>.plausibility_region.json`` (``fillet batch --plausibility-region``). The realm (terrestrial including fresh water,
  marine, or both) is previewed on the map with the bundled Natural Earth land mask.
* The plausibility tables can be built now with a button, and optionally before the run starts (a pre-step in the launch
  script; untick it to leave it out).

The model and file logic is in :mod:`fillet.wizard.mapmodel` and :mod:`fillet.wizard.regionmodel` (no Qt).
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple

from qtpy.QtCore import Qt, QTimer
from qtpy.QtWidgets import (QAbstractItemView, QButtonGroup, QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QGridLayout,
                            QGroupBox, QHBoxLayout, QLabel, QLineEdit, QPushButton, QSizePolicy, QSplitter, QTableWidget,
                            QTableWidgetItem, QTabWidget, QToolButton, QVBoxLayout, QWidget)

from fillet.wizard import mapmodel as mm
from fillet.wizard import maptiles
from fillet.wizard import regionmodel as rm
from fillet.wizard import regionshapes as rs
from fillet.wizard import sheetedit

from .style import SPACE_S, set_property
from .widgets.help_header import HelpPopup
from .widgets import saved_notice
from .widgets.regionmask import mask_rings, mask_summary
from .widgets.scroll_page import WizardPageBase
from .widgets.site_map import MODE_PAN, MODE_POINT, SiteMap

NO_SHEET_TEXT = ("No sample sheet is loaded yet. Load or build it on the Samples page; its libraries then appear here as "
                 "dots. You can still set the plausibility region below.")
INTRO = ("Drag a dot to move it, or select a row and click the map to place a sample. The dashed box is Fillet's estimate of the "
         "plausibility area; edit it on the Region tab or on the map.")
MODES = (("pan", "Pan", MODE_PAN, "Drag to pan the map, wheel to zoom."),
         ("samples", "Place samples", "samples", "Drag a dot to move it. Select a table row, then click the map to place that "
                                                 "sample there."),
         ("region", "Edit region", "region", "Drag the square handles to resize the region, or drag inside it to move it."),
         ("polygon", "Polygon", "polygon", "Click corners; double-click or Enter closes the polygon. Esc cancels."),
         ("point", "Site point", MODE_POINT, "Click the map to set one point for the whole site, then apply it."))
REALM_TIP = ("Terrestrial keeps the land part of the region plus a coastal buffer; Marine keeps the sea part plus the buffer; "
             "Both uses the whole region. The cut is applied to the nearby-GBIF query. See the manual for details.")
HEADERS = ("Sample", "Latitude", "Longitude")
REGION_BOX_TITLE = rs.REGION_LABEL
SHAPE_TIP = "Pick a start shape for the search area, then press Make shape. Rectangle is the default; Free polygon lets you click the corners."
def _fetch_default() -> bool:
    return maptiles.FETCH_DETAIL_DEFAULT


MAP_HELP_MD = (
    "**Offline or online map detail**\n\n"
    "The map always works offline from the data that ship with Fillet (coarse relief, 1:110m and 1:50m outlines, about 150 "
    "cities). Finer detail is **opt-in** (default %s; Layers panel or the box above the map: *Enable finer map detail*, "
    "nothing is sent until you tick it). Once ticked, the map also downloads finer "
    "elevation and bathymetry tiles, borders, states and provinces, major roads and more cities for the part of the world "
    "you are looking at, and keeps them in a cache folder, so they work offline afterwards.\n\n"
    "Compute nodes (the cluster) usually have no internet; this map runs on the machine where you use the wizard. "
    "Nothing here changes the analysis: finer map detail is for orientation only.\n\n"
    "The line *Detail: bundled / online tiles cached / offline* in the corner of the map says what is on screen now.\n\n"
    "**What is sent when it is on:** for each elevation tile, only its zoom level and tile numbers (z/x/y) go to Amazon S3, "
    "at the granularity set by **Finest online detail (tile size on the ground)** in the Layers panel (10, 20 or 50 km; "
    "default 20 km), plus your computer's IP address, as for any web request; the client name is the generic "
    "*Fillet-map/1.1*. Nothing else is sent. The map keeps zooming past that limit, but then draws the finest cached or "
    "bundled data, enlarged, and makes no new request, so the site location stays vague. The whole-world Natural Earth "
    "outline files are fetched from GitHub (the same files for everyone; which one depends on the zoom, not on where you "
    "look). Untick the box to keep the map fully offline.\n\n"
    "**Site marker size** (Layers panel: Exact point, 5, 10, 20 or 50 km; default 20 km) draws each sample as a translucent "
    "disc of that true ground radius instead of an exact point, so screenshots and presentations of the map do not show "
    "exact locations. It changes the map display only, not the coordinates in the sample table or the GBIF region.") % (
    "on" if _fetch_default() else "off")


def _num(text: str) -> Optional[float]:
    try:
        v = float(str(text).strip())
    except (TypeError, ValueError):
        return None
    return v if v == v and abs(v) != float("inf") else None


class MapPage(WizardPageBase):
    PAGE_KEY = "map"
    TITLE = "Map"
    SUBTITLE = "Place the samples and set the area the plausibility check covers."
    STAGE = 5
    WORKFLOWS = ("batch",)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._model: Any = None
        self._loading = False
        self._fitted = False
        self._linked: Any = None                            # the Samples page table whose selection is mirrored
        self._samples: List[mm.MapSample] = []
        self._region: Optional[rm.Region] = None            # the manual region (None: the automatic estimate)
        self._auto: Optional[rm.Region] = None
        self._mask_timer = QTimer(self)
        self._mask_timer.setSingleShot(True)
        self._mask_timer.setInterval(120)
        self._mask_timer.timeout.connect(self._update_mask)
        self._build()

    # ================================================================== layout

    def _build(self) -> None:
        lay = self.content_layout()
        intro = QLabel(INTRO)
        intro.setWordWrap(True)
        intro.setProperty("role", "dim")
        lay.addWidget(intro)
        self.empty_label = QLabel(NO_SHEET_TEXT)
        self.empty_label.setWordWrap(True)
        self.empty_label.setProperty("role", "warn")
        lay.addWidget(self.empty_label)

        tools = QHBoxLayout()
        self.mode_group = QButtonGroup(self)
        self.mode_group.setExclusive(True)
        self.mode_buttons: Dict[str, QPushButton] = {}
        for key, text, _mode, tip in MODES:
            b = QPushButton(text)
            b.setCheckable(True)
            b.setAutoDefault(False)
            b.setToolTip(tip)
            b.setAccessibleName(text)
            b.setChecked(key == "pan")
            self.mode_group.addButton(b)
            self.mode_buttons[key] = b
            tools.addWidget(b)
            b.clicked.connect(lambda _c=False, k=key: self.set_mode(k))
        self.fit_button = QPushButton("Fit")
        self.fit_button.setAutoDefault(False)
        self.fit_button.setToolTip("Zoom the map to the samples and the region.")
        self.fit_button.clicked.connect(self.fit_view)
        tools.addWidget(self.fit_button)
        self.fullscreen_button = QPushButton("Fill this monitor (F11)")
        self.fullscreen_button.setCheckable(True)
        self.fullscreen_button.setAutoDefault(False)
        self.fullscreen_button.setToolTip("Make the wizard fill the monitor it is on. F11 or this button switches back.")
        self.fullscreen_button.clicked.connect(self.toggle_full_screen)
        tools.addWidget(self.fullscreen_button)
        tools.addStretch(1)
        self.fetch_box = QCheckBox("Finer detail (sends tile locations)")
        self.fetch_box.setChecked(_fetch_default())
        self.fetch_box.setToolTip(maptiles.FETCH_TOOLTIP)
        tools.addWidget(self.fetch_box)
        lay.addLayout(tools)
        note_row = QHBoxLayout()
        self.map_mode_note = QLabel("")
        self.map_mode_note.setObjectName("mapModeNote")
        self.map_mode_note.setProperty("role", "dim")
        self.map_mode_note.setWordWrap(True)
        self.map_mode_note.setAccessibleName("Map detail mode")
        note_row.addWidget(self.map_mode_note, 1)
        self.map_help_button = QToolButton()
        self.map_help_button.setText("?")
        self.map_help_button.setObjectName("mapModeHelp")
        self.map_help_button.setToolTip("What offline and online map detail mean, and why compute nodes do not need the internet.")
        self.map_help_button.setAccessibleName("Help: offline and online map detail")
        self.map_help_button.setAutoRaise(False)
        self.map_help_button.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.map_help_button.clicked.connect(self.show_map_help)
        note_row.addWidget(self.map_help_button)
        lay.addLayout(note_row)

        split = QSplitter(Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)
        self.map = SiteMap()
        self.map.setMinimumSize(440, 460)
        self.map.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.map.set_persistence(True)
        self.map.dotSelected.connect(self._on_dot_selected)
        self.map.dotMoved.connect(self._on_dot_placed)
        self.map.dotPlaced.connect(self._on_dot_placed)
        self.map.regionChanged.connect(self._on_map_region)
        self.map.pointChanged.connect(self._on_map_point)
        self.map.detailStatusChanged.connect(self._on_detail_status)
        self.map.fetchDetailChanged.connect(self._on_fetch_changed)
        self.fetch_box.toggled.connect(self.map.set_fetch_detail)
        self.fetch_box.setChecked(self.map.fetch_detail())
        split.addWidget(self.map)
        self.side_tabs = QTabWidget()
        self.side_tabs.setMinimumWidth(330)
        self.side_tabs.setDocumentMode(True)
        self.side_tabs.tabBar().setUsesScrollButtons(False)
        for b in self.side_tabs.tabBar().findChildren(QToolButton):          # Qt's own (hidden) scroll buttons
            b.setToolTip("Scroll the tabs")
        samples_tab = QWidget()
        samples_lay = QVBoxLayout(samples_tab)
        samples_lay.setContentsMargins(0, SPACE_S, 0, 0)
        samples_lay.addWidget(self._build_table_box(), 1)
        samples_lay.addWidget(self._build_site_box())
        self.side_tabs.addTab(samples_tab, "Samples")
        region_tab = QWidget()
        region_lay = QVBoxLayout(region_tab)
        region_lay.setContentsMargins(0, SPACE_S, 0, 0)
        region_lay.addWidget(self._build_region_box())
        region_lay.addStretch(1)
        self.side_tabs.addTab(region_tab, "Region")
        split.addWidget(self.side_tabs)
        split.setStretchFactor(0, 4)
        split.setStretchFactor(1, 2)
        split.setSizes([640, 360])
        lay.addWidget(split, 1)
        lay.addWidget(self._build_run_box())
        self.status = QLabel("")
        self.status.setWordWrap(True)
        self.status.setProperty("role", "dim")
        lay.addWidget(self.status)
        self._on_detail_status(*self.map.detail_loader().status_texts(self.map.view_scale(), self.map.layers()))

    def _build_table_box(self) -> QWidget:
        box = QGroupBox("Samples")
        v = QVBoxLayout(box)
        self.table = QTableWidget(0, len(HEADERS))
        self.table.setHorizontalHeaderLabels(list(HEADERS))
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setMinimumHeight(150)
        self.table.setAccessibleName("Samples and their coordinates")
        self.table.setToolTip("Select a row to highlight its dot. Edit a latitude or longitude (decimal degrees) to move the dot. "
                              "A row without coordinates has no dot: select it, then click the map in Place samples mode.")
        self.table.itemSelectionChanged.connect(self._on_row_selected)
        self.table.itemChanged.connect(self._on_item_changed)
        v.addWidget(self.table)
        self.table_note = QLabel("")
        self.table_note.setWordWrap(True)
        self.table_note.setProperty("role", "dim")
        v.addWidget(self.table_note)
        return box

    def _build_site_box(self) -> QWidget:
        box = QGroupBox("Site-wide point")
        g = QGridLayout(box)
        self.site_lat = QLineEdit()
        self.site_lat.setPlaceholderText("latitude")
        self.site_lon = QLineEdit()
        self.site_lon.setPlaceholderText("longitude")
        for e, name in ((self.site_lat, "Site-wide latitude"), (self.site_lon, "Site-wide longitude")):
            e.setAccessibleName(name)
            e.setToolTip("One point for the whole site, decimal degrees. Click the map in Site-wide point mode, or type it.")
        g.addWidget(QLabel("Latitude"), 0, 0)
        g.addWidget(QLabel("Longitude"), 0, 1)
        g.addWidget(self.site_lat, 1, 0)
        g.addWidget(self.site_lon, 1, 1)
        self.apply_all_button = QPushButton("Apply to all")
        self.apply_all_button.setAutoDefault(False)
        self.apply_all_button.setToolTip("Write this point into the latitude and longitude of every sample (undo on the Samples page).")
        self.apply_all_button.clicked.connect(lambda _c=False: self.apply_site_point(False))
        self.apply_missing_button = QPushButton("Only unplaced")
        self.apply_missing_button.setAutoDefault(False)
        self.apply_missing_button.setToolTip("Write this point only where a sample has no coordinates yet.")
        self.apply_missing_button.clicked.connect(lambda _c=False: self.apply_site_point(True))
        g.addWidget(self.apply_all_button, 2, 0)
        g.addWidget(self.apply_missing_button, 2, 1)
        return box

    def _build_region_box(self) -> QWidget:
        box = QGroupBox("Plausibility search area")
        g = QGridLayout(box)
        self.region_status = QLabel("")
        self.region_status.setWordWrap(True)
        self.region_title = QLabel(REGION_BOX_TITLE)
        self.region_title.setObjectName("regionTitle")
        self.region_title.setWordWrap(True)
        self.region_title.setStyleSheet("font-weight: bold;")
        self.region_title.setToolTip("The area GBIF is queried over for the ecological plausibility check. Make it generous: a taxon "
                                     "just outside a tight box looks out of range.")
        g.addWidget(self.region_title, 0, 0, 1, 4)
        g.addWidget(self.region_status, 1, 0, 1, 4)
        self.edges: Dict[str, QLineEdit] = {}
        for col, (key, label) in enumerate((("west", "West"), ("south", "South"), ("east", "East"), ("north", "North"))):
            e = QLineEdit()
            e.setAccessibleName(label + " edge of the region")
            e.setToolTip("%s edge in degrees. A western edge east of the eastern one means the box crosses the 180 degree line." % label)
            e.editingFinished.connect(self._on_edges_edited)
            self.edges[key] = e
            g.addWidget(QLabel(label), 2, col)
            g.addWidget(e, 3, col)
        g.addWidget(QLabel("Start shape"), 4, 0, 1, 4)
        self.shape_combo = QComboBox()
        for kind in rs.SHAPES:
            self.shape_combo.addItem(rs.SHAPE_LABELS[kind], kind)
        self.shape_combo.setToolTip(SHAPE_TIP)
        self.shape_combo.setAccessibleName("Start shape of the search area")
        g.addWidget(self.shape_combo, 5, 0, 1, 3)
        self.shape_button = QPushButton("Make shape")
        self.shape_button.setAutoDefault(False)
        self.shape_button.setToolTip("Replace the search area with the chosen shape around your samples (Free polygon: start drawing).")
        self.shape_button.clicked.connect(lambda _c=False: self.apply_shape())
        g.addWidget(self.shape_button, 5, 3)
        g.addWidget(QLabel("Realm"), 6, 0)
        self.realm = QComboBox()
        for realm in rm.REALMS:
            self.realm.addItem(rm.REALM_LABELS[realm], realm)
        self.realm.setCurrentIndex(rm.REALMS.index("both"))
        self.realm.setToolTip(REALM_TIP)
        self.realm.setAccessibleName("Realm")
        self.realm.currentIndexChanged.connect(self._on_realm)
        g.addWidget(self.realm, 6, 1, 1, 3)
        g.addWidget(QLabel("Coastal buffer (km)"), 7, 0, 1, 2)
        self.buffer = QDoubleSpinBox()
        self.buffer.setRange(0.0, 500.0)
        self.buffer.setDecimals(1)
        self.buffer.setValue(rm.DEFAULT_COASTAL_BUFFER_KM)
        self.buffer.setToolTip("How far past the shoreline a terrestrial or marine region still reaches, so shore and estuary "
                               "sites keep their coast.")
        self.buffer.valueChanged.connect(self._on_realm)
        g.addWidget(self.buffer, 7, 2, 1, 2)
        self.use_region = QCheckBox("Use this region for the plausibility check")
        self.use_region.setChecked(True)
        self.use_region.setToolTip("On: the region replaces each sample's point plus radius as the GBIF search area. Off: the "
                                   "region is kept in the profile but each sample keeps its own point and radius.")
        self.use_region.toggled.connect(self._on_use_region)
        g.addWidget(self.use_region, 8, 0, 1, 4)
        self.mask_label = QLabel("")
        self.mask_label.setWordWrap(True)
        self.mask_label.setProperty("role", "dim")
        g.addWidget(self.mask_label, 9, 0, 1, 4)
        self.problem_label = QLabel("")
        self.problem_label.setWordWrap(True)
        self.problem_label.setProperty("role", "warn")
        g.addWidget(self.problem_label, 10, 0, 1, 4)
        row = QHBoxLayout()
        self.reset_button = QPushButton("Reset to estimate")
        self.reset_button.setAutoDefault(False)
        self.reset_button.setToolTip("Forget the region you set and go back to the automatic estimate.")
        self.reset_button.clicked.connect(self.reset_region)
        self.save_button = QPushButton("Save region...")
        self.save_button.setAutoDefault(False)
        self.save_button.setToolTip("Save the region to a regions.json file you can reuse in another run or pass to "
                                    "fillet batch --plausibility-region.")
        self.save_button.clicked.connect(self.save_region_dialog)
        self.load_button = QPushButton("Load region...")
        self.load_button.setToolTip("Load a region from a regions.json file saved earlier.")
        self.load_button.setAutoDefault(False)
        self.load_button.clicked.connect(self.load_region_dialog)
        for b in (self.reset_button, self.save_button, self.load_button):
            row.addWidget(b)
        g.addLayout(row, 11, 0, 1, 4)
        return box

    def _build_run_box(self) -> QWidget:
        box = QGroupBox("Plausibility tables")
        v = QVBoxLayout(box)
        self.basis_label = QLabel("")
        self.basis_label.setWordWrap(True)
        v.addWidget(self.basis_label)
        row = QHBoxLayout()
        self.run_button = QPushButton("Run plausibility now")
        self.run_button.setAutoDefault(False)
        self.run_button.setToolTip("Build the plausibility table(s) for the region now (needs FlyGuide and a network connection). "
                                   "They are cached, so the run reuses them.")
        self.run_button.clicked.connect(self.run_plausibility)
        self.basis_button = QPushButton("GBIF record types...")
        self.basis_button.setAutoDefault(False)
        self.basis_button.setToolTip("Choose which GBIF record types count (on the Plausibility page).")
        self.basis_button.clicked.connect(lambda _c=False: self.jump_to_page("plausibility"))
        row.addWidget(self.run_button)
        row.addWidget(self.basis_button)
        row.addStretch(1)
        v.addLayout(row)
        self.prestep = QCheckBox("Build the plausibility table(s) automatically before the run starts")
        self.prestep.setChecked(True)
        self.prestep.setToolTip("Adds a first step to the launch script that builds the region's tables, so a GBIF problem shows "
                                "up before the long run. It never stops the run. Only when a region is set and in use.")
        self.prestep.toggled.connect(self._on_prestep)
        v.addWidget(self.prestep)
        return box

    # ================================================================== state

    def set_state(self, state: Any) -> None:
        self._state = state
        self._loading = True
        try:
            self._region = mm.saved_region(state)
            self.use_region.setChecked(bool(state.wizard_ui.get(mm.UI_USE_REGION, True)))
            self.prestep.setChecked(bool(state.wizard_ui.get(mm.UI_PRESTEP, True)))
        finally:
            self._loading = False
        self.refresh()
        self.link_samples_page()
        self._fitted = False

    # ---- two-way link with the Samples page table

    def _samples_page(self) -> Any:
        pages = getattr(self.wizard(), "pages", None)
        if isinstance(pages, dict):
            from .window import KEY_TO_ID
            return pages.get(KEY_TO_ID["samples"])
        return None

    def link_samples_page(self, page: Any = None) -> bool:
        """Highlight the dot of the row selected on the Samples page, and select that row when a dot is clicked here."""
        page = page or self._samples_page()
        table = getattr(page, "table", None)
        if table is None or table.selectionModel() is None or self._linked is table:
            return table is not None
        self._linked = table
        table.selectionModel().selectionChanged.connect(self._on_samples_selection)
        return True

    def _on_samples_selection(self, *_args: Any) -> None:
        table = self._linked
        rows = table.selectionModel().selectedRows() if table is not None and table.selectionModel() is not None else []
        if not rows:
            return
        if self._model is not None and table.model() is not self._model:
            return
        key = str(rows[0].row())
        self.select_key(key, emit=False)

    def _select_in_samples_table(self, key: str) -> None:
        table = self._linked
        if table is None or table.model() is None or not key.isdigit() or int(key) >= table.model().rowCount():
            return
        sel = table.selectionModel()
        sel.blockSignals(True)
        try:
            table.selectRow(int(key))
        finally:
            sel.blockSignals(False)

    def get_state(self, state: Any) -> None:
        self._state = state
        self._mask_timer.stop()
        self._ensure_mask()
        self._write_ui()

    def _write_ui(self) -> None:
        if self._state is None:
            return
        mm.save_region(self._state, self._region)
        for key, widget in ((mm.UI_USE_REGION, self.use_region), (mm.UI_PRESTEP, self.prestep)):
            if widget.isChecked():
                self._state.wizard_ui.pop(key, None)            # the default (on) is not stored
            else:
                self._state.wizard_ui[key] = False

    def _changed(self) -> None:
        if self._loading:
            return
        self._write_ui()
        self.emit_changed("map")

    def showEvent(self, event: Any) -> None:  # noqa: N802
        super().showEvent(event)
        if self._state is not None and not self.in_transit():
            self.refresh()
            if not self._fitted:                                 # the first time the page is seen, once its size is known
                self._fitted = True
                QTimer.singleShot(0, self.fit_view)

    # ================================================================== the sheet

    def set_model(self, model: Any) -> None:
        """Use *model* (a ``SheetModel``) instead of the Samples page's (tests, stand-alone use)."""
        self._model = model
        self.refresh()

    def sheet_model(self) -> Any:
        if self._model is not None:
            return self._model
        wiz = self.wizard()
        pages = getattr(wiz, "pages", None)
        if isinstance(pages, dict):
            from .window import KEY_TO_ID
            page = pages.get(KEY_TO_ID["samples"])
            if page is not None and hasattr(page, "model"):
                return page.model()
        return None

    def toggle_full_screen(self, _checked: bool = False) -> None:
        wiz = self.wizard()
        if wiz is not None and hasattr(wiz, "toggle_full_screen"):
            self.sync_full_screen(bool(wiz.toggle_full_screen()))
        else:
            self.sync_full_screen(False)
            self.status.setText("Fill this monitor needs the wizard window; this page is not inside one.")

    def sync_full_screen(self, on: bool) -> None:
        """Keep the Fill this monitor button in step with the real window state (called by the window on every state change)."""
        b = self.fullscreen_button
        if b.isChecked() != bool(on):
            b.blockSignals(True)
            b.setChecked(bool(on))
            b.blockSignals(False)

    def show_full_screen_note(self, text: str) -> None:
        self.status.setText(text)

    def refresh(self) -> None:
        """Re-read the sheet and redraw dots, table, the estimated region and the buttons."""
        model = self.sheet_model()
        sheet = model.sheet() if model is not None else None
        self._samples = mm.samples(sheet)
        self.empty_label.setVisible(not self._samples)
        self._fill_table()
        self._update_dots()
        self._update_region_widgets()
        self._update_buttons()

    def _fill_table(self) -> None:
        selected = self.selected_key()
        self.table.blockSignals(True)
        try:
            self.table.setRowCount(len(self._samples))
            for i, s in enumerate(self._samples):
                for col, text in enumerate((s.label, "" if s.lat is None else mm.coord_text(s.lat),
                                            "" if s.lon is None else mm.coord_text(s.lon))):
                    item = QTableWidgetItem(text)
                    item.setData(Qt.ItemDataRole.UserRole, s.key)
                    if col == 0:
                        item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                    self.table.setItem(i, col, item)
            self.table.resizeColumnToContents(0)
        finally:
            self.table.blockSignals(False)
        if selected is not None:
            self.select_key(selected, emit=False)
        placed = sum(1 for s in self._samples if s.located)
        self.table_note.setText("%d of %d samples have coordinates." % (placed, len(self._samples)) if self._samples else "")

    def _update_dots(self) -> None:
        self.map.set_dots([(s.key, s.label, s.lat, s.lon) for s in self._samples if s.located])

    def _points(self) -> List[Any]:
        return [sheetedit.SitePoint(s.label, s.lat, s.lon, s.age_years, ()) for s in self._samples if s.located]

    # ================================================================== selection (both ways)

    def selected_key(self) -> Optional[str]:
        rows = self.table.selectionModel().selectedRows() if self.table.selectionModel() is not None else []
        if not rows:
            return None
        item = self.table.item(rows[0].row(), 0)
        return None if item is None else str(item.data(Qt.ItemDataRole.UserRole))

    def select_key(self, key: Optional[str], emit: bool = True) -> None:
        """Select the table row of *key* and its dot."""
        self.table.blockSignals(True)
        try:
            self.table.clearSelection()
            if key is not None:
                for r in range(self.table.rowCount()):
                    item = self.table.item(r, 0)
                    if item is not None and str(item.data(Qt.ItemDataRole.UserRole)) == key:
                        self.table.selectRow(r)
                        self.table.scrollToItem(item)
                        break
        finally:
            self.table.blockSignals(False)
        self.map.set_selected_dot(key)

    def _on_row_selected(self) -> None:
        key = self.selected_key()
        self.map.set_selected_dot(key)
        if key is not None:
            self._select_in_samples_table(key)

    def _on_dot_selected(self, key: str) -> None:
        self.select_key(key)
        self._select_in_samples_table(key)

    # ================================================================== editing the coordinates

    def _write_coordinates(self, assignments: Dict[int, Optional[Tuple[float, float]]]) -> int:
        model = self.sheet_model()
        if model is None or not assignments:
            return 0
        try:
            changed = model.set_coordinates(assignments)
        except ValueError as exc:
            self.status.setText(str(exc))
            self.refresh()
            return 0
        self.refresh()
        if changed:
            self.emit_changed("map")
        return changed

    def _on_dot_placed(self, key: str, lat: float, lon: float) -> None:
        self._write_coordinates({int(key): (lat, lon)})
        self.select_key(key, emit=False)

    def _on_item_changed(self, item: QTableWidgetItem) -> None:
        if item.column() == 0:
            return
        row = int(str(item.data(Qt.ItemDataRole.UserRole)))
        lat_item, lon_item = self.table.item(item.row(), 1), self.table.item(item.row(), 2)
        lat_text, lon_text = (lat_item.text() if lat_item else ""), (lon_item.text() if lon_item else "")
        if not lat_text.strip() and not lon_text.strip():
            self._write_coordinates({row: None})
            return
        lat, lon = _num(lat_text), _num(lon_text)
        if lat is None or lon is None:
            self.status.setText("Enter both latitude and longitude as numbers (decimal degrees), or empty both to clear.")
            return
        self.status.setText("")
        self._write_coordinates({row: (lat, lon)})

    def set_site_point(self, lat: float, lon: float) -> None:
        self.site_lat.setText(mm.coord_text(lat))
        self.site_lon.setText(mm.coord_text(lon))
        self.map.set_point(lat, lon)

    def _on_map_point(self, lat: float, lon: float) -> None:
        self.set_site_point(lat, lon)

    def apply_site_point(self, only_missing: bool = False) -> int:
        """Write the site-wide point into every sample (or only those without coordinates). Returns the cells changed."""
        lat, lon = _num(self.site_lat.text()), _num(self.site_lon.text())
        if lat is None or lon is None:
            self.status.setText("Set the site-wide point first: click the map in Site-wide point mode, or type latitude and longitude.")
            return 0
        rows = {s.row: (lat, lon) for s in self._samples if not (only_missing and s.located)}
        if not rows:
            self.status.setText("Every sample already has coordinates.")
            return 0
        changed = self._write_coordinates(rows)
        if changed:
            self.status.setText("Wrote %s, %s to %d sample(s)." % (mm.coord_text(lat), mm.coord_text(lon), len(rows)))
        return changed

    # ================================================================== the region

    def auto_region(self) -> Optional[rm.Region]:
        return rm.auto_region(self._points())

    def current_region(self) -> Optional[rm.Region]:
        """The region shown: the one you set, else the automatic estimate (None without samples)."""
        return self._region if self._region is not None else self._auto

    def region_is_manual(self) -> bool:
        return self._region is not None

    def _update_region_widgets(self) -> None:
        self._auto = self.auto_region()
        manual = self._region
        self.map.set_auto_region(self._auto.bbox if self._auto is not None else None)
        shown = manual if manual is not None else self._auto
        if manual is not None:
            self.map.set_region(manual)
        else:
            self.map.set_region(self._auto)
        self._loading = True
        try:
            if shown is not None:
                box = shown.geometry_bbox()
                for key, v in zip(("west", "south", "east", "north"), box or (None,) * 4):
                    self.edges[key].setText("" if v is None else ("%.4f" % v).rstrip("0").rstrip("."))
                self.realm.setCurrentIndex(rm.REALMS.index(shown.realm))
                self.buffer.setValue(shown.coastal_buffer_km)
            else:
                for e in self.edges.values():
                    e.clear()
        finally:
            self._loading = False
        self._mask_timer.start()
        problems = shown.problems_blocking() if shown is not None else []
        if shown is None:
            text = "No region yet: place at least one sample, or draw a polygon or type the four edges."
        elif manual is None:
            text = "Estimated default: a generous box around your samples (dashed). Edit it to take it over."
        else:
            text = "Your region (%s). It replaces each sample's point plus radius." % ("polygon" if manual.kind == rm.KIND_POLYGON else "box")
        self.region_status.setText(text)
        self.problem_label.setText(" ".join(problems))
        self.problem_label.setVisible(bool(problems))
        for e in self.edges.values():
            e.setEnabled(shown is None or shown.kind == rm.KIND_BBOX)
        self.use_region.setEnabled(manual is not None)
        self.reset_button.setEnabled(manual is not None)
        self.save_button.setEnabled(shown is not None)

    def _update_mask(self) -> None:
        region = self.current_region()
        if region is None:
            self.map.set_mask_preview(None)
            self.mask_label.setText("")
            return
        if region.realm == "both":
            self.map.set_mask_preview(None)
        else:
            if region is self._region:
                self._ensure_mask()
                self.map.set_mask_preview(region.mask)
            else:
                try:
                    self.map.set_mask_preview(mask_rings(region))
                except Exception:                              # noqa: BLE001 - a failed preview must not break the page
                    self.map.set_mask_preview(None)
        self.mask_label.setText(mask_summary(region))
        if region is self._region:
            problems = region.problems_blocking()
            self.problem_label.setText(" ".join(problems))
            self.problem_label.setVisible(bool(problems))

    def _ensure_mask(self) -> None:
        """Compute the realm-masked geometry of the region you set (what GBIF is queried over) and save it with the region."""
        region = self._region
        if region is None:
            return
        if region.realm == "both":
            region.mask = None
            return
        if region.mask is not None:
            return
        try:
            region.mask = [list(r) for r in mask_rings(region)]
        except Exception:                                      # noqa: BLE001 - without a mask the bounding box is used
            region.mask = None
            return
        self._write_ui()
        self.emit_changed("map")

    def _adopt(self, region: rm.Region) -> None:
        """Make *region* the manual region, keeping the realm settings."""
        region.source = rm.SOURCE_MANUAL
        region.mask = None                                     # recomputed for the new shape / realm
        self._region = region
        self._changed()
        self._update_region_widgets()
        self._update_buttons()

    def _on_map_region(self, region: Any) -> None:
        if self._loading or not isinstance(region, rm.Region):
            return
        region.mask = None                                     # recomputed once the drag is over
        self._region = region
        if self.map.mode() == "polygon":
            self.set_mode("region")                            # a finished polygon is edited with its corner handles
        self._write_ui()
        self._loading = True
        try:
            box = region.geometry_bbox()
            if box is not None:
                for key, v in zip(("west", "south", "east", "north"), box):
                    self.edges[key].setText(("%.4f" % v).rstrip("0").rstrip("."))
        finally:
            self._loading = False
        self.region_status.setText("Your region (%s). It replaces each sample's point plus radius." % (
            "polygon" if region.kind == rm.KIND_POLYGON else "box"))
        problems = region.problems_blocking()
        self.problem_label.setText(" ".join(problems))
        self.problem_label.setVisible(bool(problems))
        for e in self.edges.values():
            e.setEnabled(region.kind == rm.KIND_BBOX)
        self.use_region.setEnabled(True)
        self.reset_button.setEnabled(True)
        self.save_button.setEnabled(True)
        self._mask_timer.start()
        self.emit_changed("map")
        self._update_buttons()

    def _on_edges_edited(self) -> None:
        if self._loading:
            return
        vals = [_num(self.edges[k].text()) for k in ("west", "south", "east", "north")]
        base = self.current_region()
        if any(v is None for v in vals):
            self.problem_label.setText("Type all four edges as numbers (decimal degrees).")
            self.problem_label.setVisible(True)
            return
        region = rm.Region(kind=rm.KIND_BBOX, bbox=tuple(vals),                      # type: ignore[arg-type]
                           realm=self.realm.currentData(), coastal_buffer_km=self.buffer.value(),
                           name=base.name if base else "Plausibility region")
        if self._region is not None and self._region.kind == rm.KIND_BBOX and self._region.geometry_bbox() == region.bbox:
            return
        self._adopt(region)

    def _on_realm(self, *_args: Any) -> None:
        if self._loading:
            return
        base = self.current_region()
        if base is None:
            return
        region = rm.Region.from_dict(base.to_dict())
        region.realm = self.realm.currentData()
        region.coastal_buffer_km = self.buffer.value()
        self._adopt(region)

    def _on_use_region(self, _on: bool) -> None:
        self._changed()
        self._update_buttons()

    def _on_prestep(self, _on: bool) -> None:
        self._changed()

    def reset_region(self) -> None:
        self._region = None
        self._changed()
        self._update_region_widgets()
        self._update_buttons()

    def save_region_dialog(self) -> bool:
        region = self.current_region()
        if region is None:
            return False
        path, _ = QFileDialog.getSaveFileName(self, "Save the plausibility region", "regions.json", "Regions (*.json)")
        return bool(path) and self.save_region_to(path)

    def save_region_to(self, path: str) -> bool:
        region = self.current_region()
        if region is None:
            return False
        try:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(mm.region_file_text(region))
        except OSError as exc:
            self.status.setText("Could not save the region: %s" % exc)
            return False
        saved_notice.mark_saved(self.status, "Saved the region to %s" % path, path)
        return True

    def load_region_dialog(self) -> bool:
        path, _ = QFileDialog.getOpenFileName(self, "Load a plausibility region", "", "Regions (*.json)")
        return bool(path) and self.load_region_from(path)

    def load_region_from(self, path: str) -> bool:
        try:
            region = rm.region_from_file(path)
        except (OSError, ValueError) as exc:
            self.status.setText("Could not load the region: %s" % exc)
            return False
        self._adopt(region)
        self.fit_view()
        self.status.setText("Loaded the region from %s" % path)
        return True

    # ================================================================== shapes and the detail note

    def apply_shape(self, kind: Optional[str] = None) -> Optional[rm.Region]:
        """Make the search area the chosen start shape around the samples (see :mod:`fillet.wizard.regionshapes`).
        ``free`` switches to the polygon tool instead and returns None."""
        kind = kind or self.shape_combo.currentData()
        if kind not in rs.SHAPES:
            return None
        idx = self.shape_combo.findData(kind)
        if idx >= 0 and self.shape_combo.currentIndex() != idx:
            self.shape_combo.setCurrentIndex(idx)
        if kind == rs.SHAPE_FREE:
            self.set_mode("polygon")
            self.status.setText(rs.FREE_HINT + ". Enter also finishes, Backspace removes the last point, Esc cancels.")
            return None
        base = self.current_region()
        extent = base.geometry_bbox() if base is not None else None
        if extent is None:
            self.status.setText("Place at least one sample first (or type the four edges): the shape is made around them.")
            return None
        pts = [(s.lon, s.lat) for s in self._samples if s.located]
        region = rs.make_region(kind, extent, pts, realm=self.realm.currentData(), coastal_buffer_km=self.buffer.value(),
                                name=base.name if base else "Plausibility region")
        self._adopt(region)
        self.fit_view()
        self.set_mode("region")
        self.status.setText("Made a %s search area. Drag its corners to edit; double-click an edge to add a corner." % rs.SHAPE_LABELS[kind].split(" (")[0].lower())
        return region

    def _on_detail_status(self, line: str, note: str) -> None:
        self._last_note = note
        self.map_mode_note.setText(self._compose_note(note))
        self.map_mode_note.setToolTip(line + ". Finer detail is for orientation only; it never changes the analysis.")

    def _compose_note(self, note: str) -> str:
        """The mode note, plus the first-use privacy explanation until the user has made an explicit choice."""
        if not self.map.fetch_choice_made():
            return note + ". " + maptiles.NOTE_FIRST_USE
        return note

    def _on_fetch_changed(self, on: bool) -> None:
        self.map_mode_note.setText(self._compose_note(getattr(self, "_last_note", "") or maptiles.NOTE_OFF))
        if self.fetch_box.isChecked() != on:
            self.fetch_box.blockSignals(True)
            self.fetch_box.setChecked(on)
            self.fetch_box.blockSignals(False)

    def map_mode_text(self) -> str:
        return self.map_mode_note.text()

    def show_map_help(self) -> HelpPopup:
        popup = getattr(self, "_map_popup", None)
        if popup is None:
            popup = self._map_popup = HelpPopup(self)
        popup.show_markdown(MAP_HELP_MD, self.map_help_button.mapToGlobal(self.map_help_button.rect().bottomLeft()))
        return popup

    # ================================================================== buttons, mode, view

    def set_mode(self, key: str) -> None:
        for k, text, mode, _tip in MODES:
            if k == key:
                self.map.set_mode(mode)
                self.mode_buttons[k].setChecked(True)
                return

    def fit_view(self) -> None:
        """Zoom the map to the samples and the region together (the world when there is neither)."""
        pts = self._points()
        lons = [m.lon for m in pts]
        lats = [m.lat for m in pts]
        region = self.current_region()
        box = region.geometry_bbox() if region is not None else None
        if box is not None and box[0] <= box[2]:
            lons += [box[0], box[2]]
            lats += [box[1], box[3]]
        if not lons:
            self.map.show_world()
            return
        w, e, s, n = min(lons), max(lons), min(lats), max(lats)
        pad_x, pad_y = max(0.05, (e - w) * 0.1), max(0.05, (n - s) * 0.1)
        self.map.fit_extent((w - pad_x, max(-90.0, s - pad_y), e + pad_x, min(90.0, n + pad_y)))

    def _wizard_state_options(self) -> Dict[str, Any]:
        return getattr(self._state, "options", {}) or {}

    def _update_buttons(self) -> None:
        in_use = mm.region_in_use(self._state) is not None if self._state is not None else False
        self.prestep.setEnabled(in_use)
        self.run_button.setEnabled(bool(self._points()) or in_use)
        basis = "HUMAN_OBSERVATION,MACHINE_OBSERVATION"
        if self._state is not None:
            try:
                basis = str(self._state.get_option("gbif-basis") or basis)
            except KeyError:
                pass
        text = "GBIF record types: %s." % basis.replace(",", ", ")
        warning = rm.basis_warning([b for b in basis.split(",") if b])
        self.basis_label.setText(text + (" Warning: specimen records are included." if warning else ""))
        set_property(self.basis_label, "role", "warn" if warning else "dim")
        self.basis_label.setToolTip(warning)

    def run_plausibility(self) -> bool:
        """Build the plausibility tables now: hands over to the Plausibility page's pre-build."""
        wiz = self.wizard()
        pages = getattr(wiz, "pages", None)
        if not isinstance(pages, dict):
            return False
        from .window import KEY_TO_ID
        page = pages.get(KEY_TO_ID["plausibility"])
        if page is None or not hasattr(page, "start_prefetch"):
            return False
        if self._state is not None:
            self.get_state(self._state)
            samples = pages.get(KEY_TO_ID["samples"])
            if samples is not None:
                samples.get_state(self._state)              # hands the edited sheet (with the new coordinates) to the window
            page.set_state(self._state)
        return bool(page.start_prefetch())
