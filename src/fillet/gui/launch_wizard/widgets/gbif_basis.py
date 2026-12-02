"""Chooser for the GBIF record types (``--gbif-basis``): tick boxes, the default is human + machine observations, and a
warning appears as soon as a specimen-type record is allowed."""
from __future__ import annotations

from typing import Dict, List, Optional

from qtpy.QtCore import Signal
from qtpy.QtWidgets import QCheckBox, QGroupBox, QLabel, QVBoxLayout, QWidget

from fillet.wizard import regionmodel as rm

from ..style import warning_box

LABELS = {
    "HUMAN_OBSERVATION": ("Human observations", "Field sightings by people (iNaturalist, eBird and similar). Recommended."),
    "MACHINE_OBSERVATION": ("Machine observations", "Camera traps, acoustic and other automatic recorders. Recommended."),
    "OBSERVATION": ("Observations (unspecified)", "Observation records that do not say whether a person or a machine made them."),
    "OCCURRENCE": ("Occurrence (unspecified)", "Records of unknown type. Can include specimens."),
    "LIVING_SPECIMEN": ("Living specimens", "Zoo, botanical garden and captive animals or plants: often far from where they live wild."),
    "PRESERVED_SPECIMEN": ("Preserved specimens", "Museum and herbarium specimens: imprecise places and old dates are common."),
    "FOSSIL_SPECIMEN": ("Fossil specimens", "Fossils recorded in GBIF. Palaeo records are also used from other databases."),
    "MATERIAL_SAMPLE": ("Material samples", "Environmental and DNA samples."),
    "MATERIAL_CITATION": ("Material citations", "Records extracted from publications."),
    "LITERATURE": ("Literature", "Records taken from the literature."),
}


class GbifBasisBox(QGroupBox):
    """Tick boxes for ``rm.GBIF_BASES``; ``changed(text)`` carries the comma-separated value for ``--gbif-basis``."""

    changed = Signal(str)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__("GBIF record types", parent)
        self.setObjectName("gbifBasisBox")
        lay = QVBoxLayout(self)
        intro = QLabel("Which kinds of GBIF record count as evidence that a taxon lives near the site. The default, human and "
                       "machine observations, has the most reliable places and dates.")
        intro.setWordWrap(True)
        intro.setProperty("role", "dim")
        lay.addWidget(intro)
        self.checks: Dict[str, QCheckBox] = {}
        self._loading = False
        for name in rm.GBIF_BASES:
            label, tip = LABELS.get(name, (name, ""))
            box = QCheckBox(label)
            box.setToolTip(tip + ("" if name in rm.GBIF_DEFAULT_BASIS else " Allowing it triggers a warning."))
            box.setAccessibleName(label)
            box.toggled.connect(self._on_toggled)
            self.checks[name] = box
            lay.addWidget(box)
        self.warning = warning_box("")
        self.warning.setVisible(False)
        lay.addWidget(self.warning)
        self.set_value(",".join(rm.GBIF_DEFAULT_BASIS))

    def value(self) -> str:
        chosen = [n for n in rm.GBIF_BASES if self.checks[n].isChecked()]
        return ",".join(chosen)

    def values(self) -> List[str]:
        return [n for n in rm.GBIF_BASES if self.checks[n].isChecked()]

    def set_value(self, text: str) -> None:
        wanted = {t.strip().upper() for t in str(text or "").replace("+", ",").split(",") if t.strip()}
        self._loading = True
        try:
            for name, box in self.checks.items():
                box.setChecked(name in wanted)
        finally:
            self._loading = False
        self._sync_warning()

    def _sync_warning(self) -> None:
        text = rm.basis_warning(self.values())
        self.warning.setVisible(bool(text))
        self.warning.label.setText(text)
        self.warning.setToolTip(text)

    def _on_toggled(self, _on: bool) -> None:
        self._sync_warning()
        if not self._loading:
            self.changed.emit(self.value())
