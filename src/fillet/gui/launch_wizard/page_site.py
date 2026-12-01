"""Site page: describe where and how old a sample is and build the plausibility table for that site.

The left side is a world map (click a point or draw a box); the fields beside it show the same numbers and every edit goes
both ways. Below are the age (with the era it falls in), the organism groups, the two evidence sources, the taxonomy files,
a collapsed fine-tuning section made of the usual setting rows, the output folder and the exact command. Building the
table is the only step that uses the network; it happens when the user presses *Build site table*, which saves the files
and starts the script on the Save and launch page (console and Stop live there).

All values are written to the shared ``WizardState`` as they are edited: the description in ``state.site`` (the profile's
``[site]`` table), the fine-tuning values as ``site.*`` options. Model, validation and command text come from
:mod:`fillet.wizard.sitegeo`.
"""
from __future__ import annotations

import os
import shlex
from typing import Any, Dict, List, Optional

from qtpy.QtCore import Qt
from qtpy.QtWidgets import (QBoxLayout, QButtonGroup, QCheckBox, QComboBox, QGridLayout, QGroupBox, QHBoxLayout, QLabel,
                            QLineEdit, QPlainTextEdit, QPushButton, QRadioButton, QVBoxLayout, QWidget)

from fillet.wizard import emit, metasites, pagecore, plausmodel, sheetfacts, sitegeo

from .style import GLYPH_ERROR, GLYPH_NONE, GLYPH_WARNING, SPACE_L, SPACE_M, SPACE_S, SPACE_XS, set_property, warning_box
from .widgets.age_picker import AgePicker
from .widgets.path_field import PathField
from .widgets.row_page import RowPageBase
from .widgets.section import CollapsibleSection
from .widgets.site_map import SiteMap
from .workers import TaskRunner

INTRO = ("Mark the place on the map, give the age of the samples and Fillet builds a table of the organisms that could "
         "plausibly have lived there. Nothing is downloaded until you press Build site table.")
PRECISION_TEXT = (
    ("precise", "precise (a few kilometres)"),
    ("site", "site (about a day's walk)"),
    ("local", "local (a district)"),
    ("region", "region (a wide area)"),
)
GBIF_TEXT = "Recent observations of species near the site. Needs a network connection and the FlyGuide tool."
PALAEO_TEXT = "Fossil and pollen records from the database that comes with Fillet. Used for samples older than %d years."
FLYGUIDE_FOUND = "FlyGuide found: %s"
FLYGUIDE_MISSING = "FlyGuide not found: modern records are skipped, so the table uses fossil and pollen records only."
DATELINE_TEXT = ("This box crosses the 180 degree line: the western edge is east of the eastern edge, and the search covers "
                 "the box on both sides of the line.")
TAXONOMY_NOTE = ("The taxonomy files let the table say which organisms are out of range. Without them it can only add support.")
FINE_ROWS = ("site.gbif-palaeo-conflict", "site.pollen-max-tier", "site.pollen-distance-factor", "site.plausible-weight",
             "site.tier2-weight", "site.tier3-weight", "site.implausible-weight")
TAXONOMY_ROWS = ("site.nodes", "site.names")
GROUP_COLUMNS = 4
SEVERITY_GLYPH = {"error": GLYPH_ERROR, "warning": GLYPH_WARNING}


def _fmt(value: Optional[float]) -> str:
    """Coordinate text: at most five decimals, no trailing zeros."""
    if value is None:
        return ""
    return ("%.5f" % float(value)).rstrip("0").rstrip(".") or "0"


def _number(text: str) -> Optional[float]:
    try:
        value = float(text.strip())
    except ValueError:
        return None
    return value if value == value and abs(value) != float("inf") else None


def _line(placeholder: str, name: str) -> QLineEdit:
    edit = QLineEdit()
    edit.setPlaceholderText(placeholder)
    edit.setAccessibleName(name)
    edit.setClearButtonEnabled(False)
    return edit


class SitePage(RowPageBase):
    PAGE_KEY = "site"
    TITLE = "Site"
    SUBTITLE = "Describe the site and its age; build the plausibility table."
    STAGE = None
    WORKFLOWS = ("prepare-site",)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._loading = False
        self._built_for: Optional[str] = None
        self._tasks = TaskRunner(self)
        self._standalone_folder = ""
        self._prefilled_for: Any = None
        self.issues: List[Any] = []
        self.flyguide_path: Optional[str] = None
        self._flyguide_checked = False
        self.fine_section: Optional[CollapsibleSection] = None
        self.last_message = ""

        lay = self.content_layout()
        self.intro = QLabel(INTRO)
        self.intro.setWordWrap(True)
        self.intro.setTextFormat(Qt.TextFormat.PlainText)
        lay.addWidget(self.intro)

        # ---- offered only when this flow was opened from a run whose sample sheet has site locations
        self._meta_derived: Optional[metasites.Derived] = None
        self.meta_box = QWidget()
        meta_lay = QHBoxLayout(self.meta_box)
        meta_lay.setContentsMargins(0, 0, 0, 0)
        self.meta_button = QPushButton("Use sites from my sample metadata")
        self.meta_button.setAutoDefault(False)
        self.meta_button.setToolTip("Fill the place and the age from the latitude, longitude and age_BP columns of your "
                                    "sample sheet: a point for a single location, a box around all of them for several, "
                                    "and the oldest sample age. You can edit everything afterwards.")
        self.meta_button.clicked.connect(lambda _c=False: self.use_metadata_sites())
        self.meta_label = self._dim("")
        self.meta_label.setAccessibleName("Sites found in the sample metadata")
        meta_lay.addWidget(self.meta_button)
        meta_lay.addWidget(self.meta_label, 1)
        self.meta_box.setVisible(False)
        lay.addWidget(self.meta_box)

        # ---- place: map on the left, fields on the right
        place = QBoxLayout(QBoxLayout.Direction.TopToBottom)
        self._place = place
        place.setSpacing(SPACE_M)
        self.map = SiteMap()
        self.map.setMinimumSize(320, 300)
        self.map.bboxChanged.connect(self._on_map_bbox)
        self.map.pointChanged.connect(self._on_map_point)
        place.addWidget(self.map)
        side = QVBoxLayout()
        side.setSpacing(SPACE_S)

        side.addWidget(self._bold("Site name"))
        self.name_edit = _line("for example lake_core_site", "Site name")
        self.name_edit.textEdited.connect(self._on_name)
        self.name_error = QLabel("")
        self.name_error.setProperty("role", "error")
        self.name_error.setWordWrap(True)
        self.name_error.setVisible(False)
        side.addWidget(self.name_edit)
        side.addWidget(self.name_error)

        self.mode_group = QButtonGroup(self)
        self.radio_point = QRadioButton("A point")
        self.radio_bbox = QRadioButton("A bounding box")
        for radio in (self.radio_point, self.radio_bbox):
            self.mode_group.addButton(radio)
            radio.toggled.connect(self._on_mode)
            side.addWidget(radio)

        self.point_box = QWidget()
        pgrid = QGridLayout(self.point_box)
        pgrid.setContentsMargins(SPACE_L, 0, 0, 0)
        pgrid.setHorizontalSpacing(SPACE_S)
        pgrid.setVerticalSpacing(SPACE_XS)
        self.lat_edit = _line("-90 to 90", "Latitude")
        self.lon_edit = _line("-180 to 180", "Longitude")
        self.precision = QComboBox()
        self.precision.setAccessibleName("Precision")
        for key, text in PRECISION_TEXT:
            self.precision.addItem(text, key)
        self.radius_edit = _line("from the precision", "Radius in kilometres")
        for row, (label, widget) in enumerate((("Latitude", self.lat_edit), ("Longitude", self.lon_edit),
                                               ("Precision", self.precision), ("Radius (km)", self.radius_edit))):
            pgrid.addWidget(QLabel(label), row, 0)
            pgrid.addWidget(widget, row, 1)
        pgrid.setColumnStretch(1, 1)
        side.addWidget(self.point_box)

        self.bbox_box = QWidget()
        bgrid = QGridLayout(self.bbox_box)
        bgrid.setContentsMargins(SPACE_L, 0, 0, 0)
        bgrid.setHorizontalSpacing(SPACE_S)
        bgrid.setVerticalSpacing(SPACE_XS)
        self.west_edit = _line("west", "West edge")
        self.south_edit = _line("south", "South edge")
        self.east_edit = _line("east", "East edge")
        self.north_edit = _line("north", "North edge")
        for row, (label, widget) in enumerate((("West", self.west_edit), ("South", self.south_edit),
                                               ("East", self.east_edit), ("North", self.north_edit))):
            bgrid.addWidget(QLabel(label), row, 0)
            bgrid.addWidget(widget, row, 1)
        bgrid.setColumnStretch(1, 1)
        side.addWidget(self.bbox_box)
        side.addStretch(1)
        place.addLayout(side)
        lay.addLayout(place)

        self.dateline_box = warning_box(DATELINE_TEXT)
        self.dateline_box.setVisible(False)
        lay.addWidget(self.dateline_box)

        for edit in (self.lat_edit, self.lon_edit, self.radius_edit, self.west_edit, self.south_edit, self.east_edit,
                     self.north_edit):
            edit.textEdited.connect(self._on_field_edited)
            edit.editingFinished.connect(self._on_field_finished)
        self.precision.currentIndexChanged.connect(self._on_field_edited)

        # ---- age
        age_box = QGroupBox("Age of the samples")
        age_lay = QVBoxLayout(age_box)
        self.age = AgePicker()
        self.age.age_changed.connect(self._on_age)
        age_lay.addWidget(self.age)
        lay.addWidget(age_box)

        # ---- organism groups
        groups_box = QGroupBox("Organism groups")
        glay = QGridLayout(groups_box)
        self.group_boxes: Dict[str, QCheckBox] = {}
        try:
            names = sitegeo.group_names()
        except Exception:                                   # noqa: BLE001 - the list is a convenience
            names = list(sitegeo.DEFAULT_TAXA)
        for index, name in enumerate(names):
            box = QCheckBox(name)
            box.setChecked(name in sitegeo.DEFAULT_TAXA)
            box.toggled.connect(self._on_field_edited)
            self.group_boxes[name] = box
            glay.addWidget(box, index // GROUP_COLUMNS, index % GROUP_COLUMNS)
        lay.addWidget(groups_box)

        # ---- evidence sources
        src_box = QGroupBox("Where the table gets its evidence")
        slay = QVBoxLayout(src_box)
        slay.setSpacing(SPACE_XS)
        self.chk_gbif = QCheckBox("Use modern records (GBIF)")
        self.chk_gbif.setChecked(True)
        self.chk_gbif.toggled.connect(self._on_field_edited)
        slay.addWidget(self.chk_gbif)
        slay.addWidget(self._dim(GBIF_TEXT))
        self.gbif_status = self._dim("")
        self.gbif_status.setAccessibleName("FlyGuide status")
        slay.addWidget(self.gbif_status)
        self.chk_palaeo = QCheckBox("Use fossil and pollen records")
        self.chk_palaeo.setChecked(True)
        self.chk_palaeo.toggled.connect(self._on_field_edited)
        slay.addWidget(self.chk_palaeo)
        slay.addWidget(self._dim(PALAEO_TEXT % sitegeo.PALAEO_MIN_AGE_YEARS))
        self.palaeo_status = self._dim("")
        slay.addWidget(self.palaeo_status)
        lay.addWidget(src_box)

        # ---- taxonomy
        self.taxonomy_box = QGroupBox("Taxonomy")
        self.taxonomy_layout = QVBoxLayout(self.taxonomy_box)
        self.taxonomy_layout.setSpacing(0)
        self.taxonomy_note = self._dim(TAXONOMY_NOTE)
        self.taxonomy_layout.addWidget(self.taxonomy_note)
        lay.addWidget(self.taxonomy_box)

        # ---- fine tuning
        self.fine_holder = QVBoxLayout()
        lay.addLayout(self.fine_holder)

        # ---- output
        out_box = QGroupBox("Output")
        olay = QVBoxLayout(out_box)
        olay.setSpacing(SPACE_XS)
        olay.addWidget(QLabel("Folder for the table and the run files"))
        self.folder = PathField("dir", placeholder="folder for the table", must_exist=False, caption="Choose a folder")
        self.folder.changed.connect(self._on_folder)
        self.register_field("site.out", self.folder)
        olay.addWidget(self.folder)
        self.table_label = self._dim("")
        self.table_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        table_row = QHBoxLayout()
        table_row.addWidget(self.table_label, 1)
        self.view_table_button = QPushButton("View / edit table...")
        self.view_table_button.setAutoDefault(False)
        self.view_table_button.setToolTip("Open the built table in a window to scroll through it and edit cells. Edits are saved to "
                                          "a new file unless you choose to replace the original.")
        self.view_table_button.clicked.connect(lambda _c=False: self.view_table())
        table_row.addWidget(self.view_table_button)
        olay.addLayout(table_row)
        olay.addWidget(QLabel("Command that builds the table"))
        self.command_view = QPlainTextEdit()
        self.command_view.setReadOnly(True)
        self.command_view.setFixedHeight(104)
        self.command_view.setAccessibleName("Command")
        olay.addWidget(self.command_view)
        lay.addWidget(out_box)

        self.messages = QLabel("")
        self.messages.setWordWrap(True)
        self.messages.setTextFormat(Qt.TextFormat.PlainText)
        self.messages.setAccessibleName("Site messages")
        self.messages.setVisible(False)
        lay.addWidget(self.messages)
        self.add_stretch()

        # ---- buttons (a fixed strip under the scrolling content)
        foot = self.footer_layout()
        bar = QHBoxLayout()
        self.build_button = QPushButton("Build site table")
        self.save_button = QPushButton("Save profile")
        for button in (self.build_button, self.save_button):
            button.setAutoDefault(False)
            bar.addWidget(button)
        bar.addStretch(1)
        set_property(self.build_button, "primary", True)
        self.build_button.setToolTip("Save the files and build the table now; the modern records are fetched over the network")
        self.save_button.setToolTip("Write the profile and script without building the table")
        self.build_button.clicked.connect(lambda _c=False: self.build_table())
        self.save_button.clicked.connect(lambda _c=False: self.save_profile())
        self.build_here_button = QPushButton("Build here with progress")
        self.build_here_button.setAutoDefault(False)
        self.build_here_button.clicked.connect(lambda _c=False: self.build_in_window())
        bar.insertWidget(1, self.build_here_button)
        self.build_controller: Any = None
        self.build_dialog: Any = None
        foot.addLayout(bar)
        self.reason_label = self._dim("")
        self.reason_label.setAccessibleName("Why Build site table is not available")
        foot.addWidget(self.reason_label)
        self.status_label = self._dim("")
        self.status_label.setAccessibleName("Status")
        foot.addWidget(self.status_label)

        for fid, widget in (("site.name", self.name_edit), ("site.mode", self.radio_point), ("site.lat", self.lat_edit),
                            ("site.lon", self.lon_edit), ("site.precision", self.precision), ("site.radius_km", self.radius_edit),
                            ("site.bbox", self.west_edit), ("site.age_years", self.age.spin),
                            ("site.taxa", next(iter(self.group_boxes.values()), self.chk_gbif)),
                            ("site.use_gbif", self.chk_gbif), ("site.use_palaeo", self.chk_palaeo)):
            self.register_field(fid, widget)
        self.radio_point.setChecked(True)
        self._sync_mode_widgets()

    # ================================================================== layout

    WIDE_LAYOUT_PX = 860

    def _arrange(self) -> None:
        """Map beside the fields when the content area is wide, above them when it is narrow."""
        wide = self._scroll.viewport().width() >= self.WIDE_LAYOUT_PX
        direction = QBoxLayout.Direction.LeftToRight if wide else QBoxLayout.Direction.TopToBottom
        if self._place.direction() != direction:
            self._place.setDirection(direction)
            self._place.setStretch(0, 3 if wide else 0)
            self._place.setStretch(1, 2 if wide else 0)

    def wide_layout(self) -> bool:
        return self._place.direction() == QBoxLayout.Direction.LeftToRight

    def resizeEvent(self, event: Any) -> None:  # noqa: N802
        super().resizeEvent(event)
        self._arrange()

    def showEvent(self, event: Any) -> None:  # noqa: N802
        super().showEvent(event)
        if self.in_transit():
            return
        self._arrange()

    # ================================================================== small builders

    @staticmethod
    def _bold(text: str) -> QLabel:
        label = QLabel("<b>%s</b>" % text)
        label.setTextFormat(Qt.TextFormat.RichText)
        return label

    @staticmethod
    def _dim(text: str) -> QLabel:
        label = QLabel(text)
        label.setProperty("role", "dim")
        label.setWordWrap(True)
        label.setTextFormat(Qt.TextFormat.PlainText)
        return label

    def _build_rows(self, state: Any) -> None:
        """Create the option rows once per workflow (they need the state)."""
        for rid in TAXONOMY_ROWS:
            row = self._row_map.pop(rid, None)
            if row is not None:
                self.taxonomy_layout.removeWidget(row)
                row.setParent(None)
                row.deleteLater()
        if self.fine_section is not None:
            self.fine_holder.removeWidget(self.fine_section)
            self.fine_section.setParent(None)
            self.fine_section.deleteLater()
            self.fine_section = None
        self._row_map.clear()
        self._built_for = state.workflow
        self._defaults = state.defaults()
        for rid in TAXONOMY_ROWS:
            rec = state.catalogue.find(rid)
            if rec is not None:
                taxonomy_row = self.make_row(rec)
                # Without taxonomy files nothing is searched for automatically; the table only adds support.
                taxonomy_row.placeholder_auto = "none (support only)"
                taxonomy_row.refresh(state.defaults())
                self.taxonomy_layout.addWidget(taxonomy_row)
        fine = [r for r in (state.catalogue.find(rid) for rid in FINE_ROWS) if r is not None]
        self.fine_section = CollapsibleSection("site-fine", "Fine tuning (conflicts, pollen, weights)", fine, self.make_row)
        self.fine_holder.addWidget(self.fine_section)

    # ================================================================== the page contract

    def set_state(self, state: Any) -> None:
        self._state = state
        if self._built_for != state.workflow or not self._row_map:
            self._build_rows(state)
        else:
            self.refresh_rows()
        self._loading = True
        try:
            table = dict(state.site)
            spec = sitegeo.spec_from_table({**table, "name": table.get("name") or state.name})
            if self.name_edit.text() != (state.name or ""):
                self.name_edit.setText(state.name or "")
            (self.radio_bbox if spec.mode == "bbox" else self.radio_point).setChecked(True)
            self._set_text(self.lat_edit, _fmt(spec.lat))
            self._set_text(self.lon_edit, _fmt(spec.lon))
            self.precision.setCurrentIndex(max(0, self.precision.findData(spec.precision)))
            self._set_text(self.radius_edit, _fmt(spec.radius_km))
            box = spec.bbox or ()
            for edit, value in zip((self.west_edit, self.south_edit, self.east_edit, self.north_edit), tuple(box) + (None,) * 4):
                self._set_text(edit, _fmt(value))
            self.age.set_age_years(spec.age_years)
            for name, check in self.group_boxes.items():
                check.setChecked(name in spec.taxa_groups)
            self.chk_gbif.setChecked(spec.use_gbif)
            self.chk_palaeo.setChecked(spec.use_palaeo)
            self._sync_folder_from_host()
        finally:
            self._loading = False
        self._sync_mode_widgets()
        self._refresh_view()
        self._request_flyguide()
        self._request_taxonomy()
        self._request_meta_sites()
        self.map.fit_to_site()

    # ================================================================== sites from the run's sample metadata

    def _request_meta_sites(self) -> None:
        """When this flow was opened from a run, look for site locations in that run's sample sheet."""
        host = self.wizard_host()
        origin = host.origin_run() if host is not None and hasattr(host, "origin_run") else None
        self._meta_derived = None
        self.meta_box.setVisible(False)
        if not origin:
            return
        edited = sheetfacts.snapshot(origin.get("sheet"))
        state = origin.get("state")
        path = state.options.get("metadata") if (state is not None and state.workflow == "batch") else None
        if edited is None and not path:
            return
        self._tasks.submit("meta-sites", lambda: sheetfacts.table_for(path, edited), self._on_meta_table)

    def _on_meta_table(self, table: Any, error: Optional[str]) -> None:
        if error is not None or not table:
            return
        from fillet.wizard import sheetedit
        d = metasites.derive(sheetedit.site_points(metasites.sheet_from_table(*table)))
        self._meta_derived = d
        if not d.has_sites:
            self.meta_box.setVisible(False)
            return
        self.meta_label.setText("%d site%s found in the sample sheet; ages: %s." % (
            d.n_sites, "" if d.n_sites == 1 else "s", metasites.age_window_text(d.age_min, d.age_max)))
        self.meta_box.setVisible(True)

    def use_metadata_sites(self) -> bool:
        """Fill the place and the age from the run's sample sheet (a point for one site, a box for several)."""
        d = self._meta_derived
        if d is None or not d.has_sites or self._state is None:
            return False
        table = metasites.site_table(d, name=self.name_edit.text().strip() or metasites.DEFAULT_SITE_NAME)
        self._loading = True
        try:
            if not self.name_edit.text().strip():
                self.name_edit.setText(table["name"])
            if table["mode"] == "bbox":
                self.radio_bbox.setChecked(True)
                for edit, value in zip((self.west_edit, self.south_edit, self.east_edit, self.north_edit), table["bbox"]):
                    self._set_text(edit, _fmt(value))
            else:
                self.radio_point.setChecked(True)
                self._set_text(self.lat_edit, _fmt(table["lat"]))
                self._set_text(self.lon_edit, _fmt(table["lon"]))
            if "age_years" in table:            # the sheet has no ages: leave the age as it is
                self.age.set_age_years(table["age_years"])
        finally:
            self._loading = False
        self._sync_mode_widgets()
        self._write()
        self.map.fit_to_site()
        return True

    def get_state(self, state: Any) -> None:
        """Values are written as they are edited; nothing is left to collect."""
        self._state = state

    # ================================================================== host helpers

    def wizard_host(self) -> Any:
        wizard = self.wizard()
        return wizard if wizard is not None and hasattr(wizard, "save_to") else None

    def _sync_folder_from_host(self) -> None:
        host = self.wizard_host()
        if host is not None:
            if host.save_folder is None and not getattr(self._state, "profile_path", None):
                host.save_folder = plausmodel.suggest_site_folder()
            self.folder.set_path(host.current_save_folder())
        elif not self.folder.text():
            self.folder.set_path(self._standalone_folder or plausmodel.suggest_site_folder())

    def folder_path(self) -> str:
        return os.path.abspath(os.path.expanduser(self.folder.text())) if self.folder.text().strip() else ""

    def inform(self, title: str, text: str) -> None:
        """Show a message (replaced in tests)."""
        self.last_message = text
        self.status_label.setText(text)
        super().inform(title, text)

    # ================================================================== widgets -> state

    @staticmethod
    def _set_text(edit: QLineEdit, text: str) -> None:
        if edit.text() != text:
            edit.setText(text)

    def mode(self) -> str:
        return "bbox" if self.radio_bbox.isChecked() else "point"

    def selected_groups(self) -> List[str]:
        return [name for name, box in self.group_boxes.items() if box.isChecked()]

    def widget_spec(self) -> "sitegeo.SiteSpec":
        """The site as the widgets show it (unreadable numbers are left out, so validation names them)."""
        edges = [_number(e.text()) for e in (self.west_edit, self.south_edit, self.east_edit, self.north_edit)]
        radius = _number(self.radius_edit.text())
        return sitegeo.SiteSpec(
            name=self.name_edit.text().strip(), mode=self.mode(),
            lat=_number(self.lat_edit.text()), lon=_number(self.lon_edit.text()),
            precision=str(self.precision.currentData() or "site"),
            radius_km=radius if radius is not None else None,
            bbox=tuple(edges) if all(v is not None for v in edges) else None,       # type: ignore[arg-type]
            age_years=float(self.age.age_years()), taxa_groups=tuple(self.selected_groups()),
            use_gbif=self.chk_gbif.isChecked(), use_palaeo=self.chk_palaeo.isChecked())

    def _write(self) -> None:
        """Copy the widgets into the shared state and refresh everything that is derived from them."""
        if self._loading or self._state is None:
            return
        state = self._state
        spec = self.widget_spec()
        table = sitegeo.table_from_spec(spec)
        state.site.clear()
        state.site.update(table)
        state.name = spec.name
        self._refresh_view()
        self.emit_changed("site")

    # ================================================================== edits

    def _on_name(self, _text: str) -> None:
        problem = pagecore.slug_problem(self.name_edit.text()) if self.name_edit.text().strip() else None
        self.name_error.setText(problem or "")
        self.name_error.setVisible(bool(problem))
        self._write()

    def _on_mode(self, checked: bool) -> None:
        if not checked:
            return
        self._sync_mode_widgets()
        self._write()

    def _sync_mode_widgets(self) -> None:
        bbox = self.mode() == "bbox"
        self.point_box.setVisible(not bbox)
        self.bbox_box.setVisible(bbox)
        self.map.set_mode("bbox" if bbox else "point")

    def _on_field_edited(self, *_args: Any) -> None:
        self._write()

    def _on_field_finished(self) -> None:
        if not self._loading:
            self.map.fit_to_site()

    def _on_age(self, _years: int) -> None:
        self._write()

    def _on_map_point(self, lat: float, lon: float) -> None:
        self._set_text(self.lat_edit, _fmt(lat))
        self._set_text(self.lon_edit, _fmt(lon))
        self._write()

    def _on_map_bbox(self, west: float, south: float, east: float, north: float) -> None:
        for edit, value in zip((self.west_edit, self.south_edit, self.east_edit, self.north_edit), (west, south, east, north)):
            self._set_text(edit, _fmt(value))
        self._write()

    def _on_folder(self, text: str) -> None:
        if self._loading:
            return
        host = self.wizard_host()
        if host is not None:
            host.save_folder = os.path.abspath(os.path.expanduser(text)) if text.strip() else None
        else:
            self._standalone_folder = text
        self._refresh_view()

    def row_changed(self, option_id: str) -> None:
        self._refresh_view()
        if option_id == "site.flyguide-dir":
            self._request_flyguide()

    # ================================================================== derived display

    def current_spec(self) -> Optional["sitegeo.SiteSpec"]:
        """The site the state describes (with the taxonomy files and fine-tuning values), or None when it cannot be read."""
        if self._state is None:
            return None
        try:
            return emit.site_spec(self._state, self.folder_path() or os.getcwd())
        except (TypeError, ValueError):
            return None

    def _refresh_view(self) -> None:
        if self._state is None:
            return
        spec = self.current_spec()
        issues = list(sitegeo.validate(spec)) if spec is not None else []
        self.issues = issues
        bbox = self._bbox_of_widgets()
        crossing = self.mode() == "bbox" and bbox is not None and sitegeo.crosses_antimeridian(bbox)
        self.dateline_box.setVisible(crossing)
        self._update_map(spec, issues, bbox, crossing)
        self._update_source_notes(spec)
        self._update_messages()
        self._update_output(spec)
        self._update_buttons()

    def _bbox_of_widgets(self) -> Optional[tuple]:
        edges = [_number(e.text()) for e in (self.west_edit, self.south_edit, self.east_edit, self.north_edit)]
        return tuple(edges) if all(v is not None for v in edges) else None

    def _update_map(self, spec: Any, issues: List[Any], bbox: Optional[tuple], crossing: bool) -> None:
        fields = {"site.lat", "site.lon", "site.bbox", "site.radius_km", "site.precision", "site.mode"}
        geometry_ok = not any(i.severity == "error" and i.field in fields for i in issues if i.code != "SITE_BBOX_ANTIMERIDIAN")
        if self.mode() == "bbox":
            self.map.set_point(None)
            self.map.set_radius_km(None)
            if bbox is None:
                self.map.set_bbox(None)
                self.map.set_tier_boxes([])
            elif spec is None or not geometry_ok:
                self.map.set_bbox(bbox)
                self.map.set_tier_boxes([])
            else:
                self._show_site(spec)
        else:
            self.map.set_bbox(None)
            if spec is None or not geometry_ok:
                self.map.set_point(None)
                self.map.set_tier_boxes([])
            else:
                self._show_site(spec)

    def _show_site(self, spec: Any) -> None:
        try:
            self.map.set_site(spec)
        except Exception:                                    # noqa: BLE001 - the preview must never break the page
            self.map.set_tier_boxes([])

    def _update_source_notes(self, spec: Any) -> None:
        young = (self.chk_palaeo.isChecked() and self.age.age_years() <= sitegeo.PALAEO_MIN_AGE_YEARS)
        self.palaeo_status.setText(
            "The age is %d years or less, so fossil and pollen records are not used." % sitegeo.PALAEO_MIN_AGE_YEARS if young else "")
        self.palaeo_status.setVisible(young)
        missing = self.chk_gbif.isChecked() and self.flyguide_path is None and self._flyguide_checked
        if self.flyguide_path:
            self.gbif_status.setText(FLYGUIDE_FOUND % self.flyguide_path)
        elif self._flyguide_checked:
            self.gbif_status.setText(FLYGUIDE_MISSING)
        else:
            self.gbif_status.setText("Looking for FlyGuide ...")
        set_property(self.gbif_status, "role", "warn" if missing else "dim")
        has_taxonomy = bool(spec is not None and spec.nodes and spec.names)
        self.taxonomy_note.setVisible(not has_taxonomy)

    def _update_messages(self) -> None:
        issues = list(self.issues)
        report = self._report
        if report is not None:
            known = {i.message for i in issues}
            issues.extend(i for i in report.by_page().get(self.PAGE_KEY, []) if i.message not in known
                          and i.field not in self._row_map)
        lines = ["%s %s" % (SEVERITY_GLYPH.get(i.severity, GLYPH_NONE), i.message) for i in issues
                 if i.code != "SITE_NO_TAXONOMY"]
        self.messages.setText("\n".join(lines))
        self.messages.setVisible(bool(lines))
        set_property(self.messages, "role", "error" if any(i.severity == "error" for i in issues) else "warn")

    def _update_output(self, spec: Any) -> None:
        folder = self.folder_path()
        name = (spec.name if spec is not None else "") or self.name_edit.text().strip()
        if folder and name:
            self.table_label.setText("Table: %s" % sitegeo.output_paths(folder, name)["table"])
        else:
            self.table_label.setText("")
        self.command_view.setPlainText(self.command_text())

    def site_table_path(self) -> str:
        """Where the table of this site is (or will be) written, or an empty text without a folder and a name."""
        folder = self.folder_path()
        name = self.name_edit.text().strip()
        return sitegeo.output_paths(folder, name)["table"] if folder and name else ""

    def open_viewer(self, path: str) -> Any:
        """Open *path* in a table window (a method so tests can replace it)."""
        from .widgets.table_viewer import open_table_viewer
        return open_table_viewer(self, path)

    def view_table(self) -> bool:
        """Open the built table of this site in the table viewer."""
        path = self.site_table_path()
        if not path or not os.path.isfile(path):
            self.inform("View / edit table", "The table does not exist yet. Build the site table first, then open it here.")
            return False
        return self.open_viewer(path) is not None

    def command_text(self) -> str:
        """The command that builds the table (``fillet plausibility ...``), or a short reason when it cannot be built yet."""
        if self._state is None:
            return ""
        try:
            inv = emit.build_invocation(self._state, folder=self.folder_path() or os.getcwd())
        except (emit.EmitError, ValueError, TypeError) as exc:
            return "(not ready: %s)" % exc
        step = inv.steps[0] if inv.steps else None
        if step is None:
            return ""
        return "fillet plausibility " + " ".join(shlex.quote(tok) for group in step.groups for tok in group)

    def error_issues(self) -> List[Any]:
        return [i for i in self.issues if i.severity == "error"]

    def build_block_reason(self) -> str:
        errors = self.error_issues()
        if errors:
            return errors[0].message
        if not self.folder_path():
            return "choose a folder for the table"
        return ""

    def _update_buttons(self) -> None:
        reason = self.build_block_reason()
        self.build_button.setEnabled(not reason)
        self.build_here_button.setEnabled(not reason)
        self.reason_label.setText(("Build site table is not available yet: %s" % reason) if reason else "")
        self.reason_label.setVisible(bool(reason))
        self.save_button.setEnabled(bool(self.folder_path()) and bool((self.name_edit.text() or "").strip()))

    # ================================================================== workers

    def _request_flyguide(self) -> None:
        self._flyguide_checked = False
        self._tasks.submit("flyguide", lambda: sitegeo.flyguide_dir(), self._on_flyguide)

    def _on_flyguide(self, result: Any, error: Optional[str]) -> None:
        self._flyguide_checked = True
        self.flyguide_path = str(result) if (error is None and result) else None
        self._refresh_view()

    def _request_taxonomy(self) -> None:
        """Offer the registered taxonomy once per state, when the site has no taxonomy files yet."""
        state = self._state
        if state is None or self._prefilled_for is state:
            return
        self._prefilled_for = state
        if any(state.options.get(i) for i in ("site.nodes", "site.names", "nodes", "names")):
            return
        self._tasks.submit("taxonomy", plausmodel.registered_taxonomy, lambda r, e: self._on_taxonomy(state, r, e))

    def _on_taxonomy(self, state: Any, result: Any, error: Optional[str]) -> None:
        if error is not None or not result or state is not self._state:
            return
        if any(state.options.get(i) for i in ("site.nodes", "site.names")):
            return
        nodes, names, entry_id = result
        try:
            state.set_option("site.nodes", nodes)
            state.set_option("site.names", names)
        except (KeyError, ValueError):
            return
        self.refresh_rows(TAXONOMY_ROWS)
        self.taxonomy_note.setText("Taken from the registered taxonomy %s." % entry_id)
        self._refresh_view()
        self.emit_changed("site")

    # ================================================================== actions

    def build_table(self) -> bool:
        """Save the files and start the table build on the Save and launch page (the only step that uses the network)."""
        reason = self.build_block_reason()
        if reason:
            self.inform("Cannot build yet", reason)
            return False
        host = self.wizard_host()
        if host is None:
            self.inform("Cannot build here", "The table is built from the wizard window.")
            return False
        if self._state is not None and emit.launch_method(self._state) == "foreground":
            return self.build_in_window()               # the in-window method follows the build on its own screen
        from .window import KEY_TO_ID
        host.save_folder = self.folder_path()
        if not host.jump_to(KEY_TO_ID["launch"]):
            return False
        page = host.pages[KEY_TO_ID["launch"]]
        return bool(page.save_and_run())

    def build_in_window(self) -> bool:
        """Open the progress screen for this site's table (nothing is fetched until the user presses Start building there)."""
        reason = self.build_block_reason()
        if reason:
            self.inform("Cannot build yet", reason)
            return False
        spec = self.current_spec()
        folder = self.folder_path()
        if spec is None or self._state is None or not folder:
            return False
        import sys
        from fillet.wizard import buildspecs
        try:
            inv = emit.build_invocation(self._state, folder=folder)
        except (emit.EmitError, ValueError, TypeError) as exc:
            self.inform("Cannot build yet", str(exc))
            return False
        step = inv.steps[0] if inv.steps else None
        if step is None:
            return False
        host = self.wizard_host()
        use = (lambda table: host.start_run_with_table(table)) if host is not None and hasattr(host, "start_run_with_table") else None
        build = buildspecs.regional_spec(spec, folder, groups=step.groups, python=sys.executable, env=inv.env,
                                         flyguide_found=self.flyguide_path is not None, use_table=use)
        from .build_launch import start_build
        return start_build(self, build, what=str(getattr(spec, "name", "") or ""), status=self.status_label.setText)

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
        self.build_dialog.viewRequested.connect(self.open_viewer)
        self.build_controller.finished.connect(lambda _c: self._after_build())
        self.build_dialog.show()
        return True

    def _after_build(self) -> None:
        host = self.wizard_host()
        reg = self.build_controller.registration if self.build_controller is not None else None
        if reg and reg[1] and host is not None and hasattr(host, "invalidate_page_cache"):
            host.invalidate_page_cache()                # the Plausibility page offers registered tables when next shown
        self._refresh_view()

    def save_profile(self) -> Optional[List[str]]:
        """Write the profile, script and README into the output folder without building the table."""
        host = self.wizard_host()
        folder = self.folder_path()
        if host is None or not folder:
            self.inform("Cannot save", "Choose a folder to save into.")
            return None
        paths = host.save_to(folder)
        if paths:
            self.status_label.setText("Saved %d files into %s" % (len(paths), folder))
        return paths

    # ================================================================== validation reports

    def report_received(self, report: Any) -> None:
        self._update_messages()

    def focus_field(self, field_id: str) -> bool:
        if field_id in FINE_ROWS and self.fine_section is not None:
            self.fine_section.set_expanded(True)
        return super().focus_field(field_id)
