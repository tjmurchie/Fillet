"""Prepare-databases page (design 6.5): which of the five database steps to run and where they put their results.

The page only edits ``prepare.*`` values of the shared state; the launch builders (``fillet.wizard.launch``) turn them
into ``prepare_databases_<name>.sh``. Steps that already have their product are reported (the generated chain skips them
itself), and the disk each step needs is compared with the free space on the worker. Downloading needs a network
connection and takes a long time; the page says so plainly.
"""
from __future__ import annotations

from typing import Any, Dict, Optional

from qtpy.QtCore import Qt, QTimer
from qtpy.QtWidgets import (QCheckBox, QComboBox, QFrame, QGridLayout, QHBoxLayout, QLabel, QLineEdit, QVBoxLayout, QWidget)

from fillet.wizard import pagecore
from fillet.wizard.emit import KRAKEN_DISK_GB, PREPARE_DISK_GB
from fillet.wizard.state import parse_threads

from .style import GLYPH_OK, SPACE_L, SPACE_M, SPACE_S, SPACE_XS, warning_box
from .widgets.path_field import PathField
from .widgets.scroll_page import WizardPageBase
from .workers import TaskRunner

INSPECT_DELAY_MS = 300
TIERS = (
    ("workstation", "workstation (about %d GB disk, a few hundred GB memory)" % KRAKEN_DISK_GB["workstation"]),
    ("server", "server (about %d GB disk, about 1 TB memory)" % KRAKEN_DISK_GB["server"]),
    ("hpc", "hpc (about %d GB disk, at least 1 TB memory)" % KRAKEN_DISK_GB["hpc"]),
)
INTRO_NOTE = ("This step writes one script that downloads and builds the databases in order and starts it the way you choose "
              "on the Save and launch page. Steps whose results already exist are skipped; if the chain stops, start it again "
              "and it resumes.")
NETWORK_NOTE = ("Steps 1 and 2 download from NCBI, so this computer needs a network connection. All figures on this page are "
                "estimates (measured on our host: 128 cores, 2 TB RAM): a full set needs about 2.5 TB of free disk and can "
                "take a day or more. Later, each batch also builds an alignment database (40 to 48 hours, 450 to 560 GB per "
                "regional batch on our host).")
STEP_TIMES = {
    "taxonomy": "Usually a few minutes (about 4.5 GB on disk).",
    "nt": "About 1.0 TB; about 13 hours on our connection, often a day or more elsewhere; it can be stopped and resumed.",
    "index": "Several hours.",
    "check": "Optional and slow.",
    "kraken": "About 20 hours and about 740 GB for the full-size build on our host (102 threads); smaller builds are faster.",
}


def _opt(state: Any, option_id: str) -> str:
    value = state.options.get(option_id)
    return "" if value in (None, False) else str(value)


class PrepareDbsPage(WizardPageBase):
    PAGE_KEY = "prepare_dbs"
    TITLE = "Set up databases"
    SUBTITLE = "Choose which databases to download or build."
    STAGE = None
    WORKFLOWS = ("prepare-databases",)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._loading = False
        self._tasks = TaskRunner(self)
        self.presence: Dict[str, str] = {}
        self.disk: Dict[str, str] = {}
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(INSPECT_DELAY_MS)
        self._timer.timeout.connect(self.inspect_now)
        lay = self.content_layout()
        self.intro = QLabel(INTRO_NOTE)
        self.intro.setWordWrap(True)
        self.intro.setTextFormat(Qt.TextFormat.PlainText)
        lay.addWidget(self.intro)
        lay.addWidget(warning_box(NETWORK_NOTE))
        self._steps: Dict[str, Dict[str, QWidget]] = {}

        self.chk_tax = QCheckBox("Step 1: download the NCBI taxonomy")
        self.tax = self._folder("prepare.taxonomy-outdir", "folder for nodes.dmp and names.dmp")
        self._add_step(lay, "taxonomy", self.chk_tax, "Taxonomy folder", self.tax,
                       "Needs about %d GB. A dated sub-folder is made inside it." % PREPARE_DISK_GB["taxonomy"])

        self.lbl_nt = QLabel("<b>Step 2: download the NT BLAST database</b>")
        self.lbl_nt.setTextFormat(Qt.TextFormat.RichText)
        self.nt = self._folder("prepare.outdir", "folder for the nt BLAST database (a dated sub-folder is a good idea)")
        self._add_step(lay, "nt", self.lbl_nt, "NT folder", self.nt,
                       "Several hundred GB; plan about %d GB free. Steps 3 and 4 use this same folder." % PREPARE_DISK_GB["nt"])

        self.chk_index = QCheckBox("Step 3: build the NT accession index")
        self._add_step(lay, "index", self.chk_index, None, None, "Needed by the Kraken build and by simulation grading.")
        self.chk_check = QCheckBox("Step 4: check the NT database for damage")
        self._add_step(lay, "check", self.chk_check, None, None,
                       "Optional and slow. Reads a sample of every volume; skipped by default in quick setups.")

        self.chk_kraken = QCheckBox("Step 5: build the screening database")
        self.kraken = self._folder("prepare.db-dir", "folder for the screening database")
        self._add_step(lay, "kraken", self.chk_kraken, "Screening DB folder", self.kraken,
                       "Needs the taxonomy and the NT index from the steps above (or existing ones).")

        opts = QFrame()
        opts.setFrameShape(QFrame.Shape.StyledPanel)
        grid = QGridLayout(opts)
        grid.setContentsMargins(SPACE_M, SPACE_S, SPACE_M, SPACE_S)
        grid.setHorizontalSpacing(SPACE_M)
        grid.setVerticalSpacing(SPACE_S)
        grid.addWidget(QLabel("<b>Kraken build size</b>"), 0, 0)
        self.tier = QComboBox()
        for key, text in TIERS:
            self.tier.addItem(text, key)
        # The long item texts must not set the width of the whole page.
        self.tier.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.tier.setMinimumContentsLength(12)
        self.tier.setProperty("option_id", "prepare.build-tier")
        self.tier.setAccessibleName("Build tier")
        self.tier.setToolTip("workstation shrinks the k-mer set to fit a smaller machine")
        self.tier.currentIndexChanged.connect(self._on_tier)
        grid.addWidget(self.tier, 0, 1)
        grid.addWidget(QLabel("<b>Threads</b>"), 1, 0)
        self.threads = QLineEdit()
        self.threads.setPlaceholderText("auto, a percentage such as 60%, or a number")
        self.threads.setProperty("option_id", "prepare.threads")
        self.threads.setAccessibleName("Threads")
        self.threads.textEdited.connect(self._on_threads)
        grid.addWidget(self.threads, 1, 1)
        self.threads_error = QLabel("")
        self.threads_error.setProperty("role", "error")
        self.threads_error.setVisible(False)
        grid.addWidget(self.threads_error, 2, 1)
        self.autoname = QCheckBox("Name the folder after the NT and taxonomy dates")
        self.autoname.setProperty("option_id", "prepare.auto-name-db-dir")
        self.autoname.toggled.connect(self._on_autoname)
        grid.addWidget(self.autoname, 3, 0, 1, 2)
        grid.setColumnStretch(1, 1)
        lay.addWidget(opts)
        for fid, w in (("prepare.build-tier", self.tier), ("prepare.threads", self.threads), ("prepare.auto-name-db-dir", self.autoname),
                       ("prepare.skip-taxonomy", self.chk_tax), ("prepare.skip-index", self.chk_index),
                       ("prepare.skip-healthcheck", self.chk_check)):
            self.register_field(fid, w)
        self.add_stretch()

        for chk in (self.chk_tax, self.chk_index, self.chk_check):
            chk.setChecked(True)                      # the defaults: every optional step is on
        self.chk_tax.toggled.connect(lambda on: self._on_skip("prepare.skip-taxonomy", on))
        self.chk_index.toggled.connect(lambda on: self._on_skip("prepare.skip-index", on))
        self.chk_check.toggled.connect(lambda on: self._on_skip("prepare.skip-healthcheck", on))
        self.chk_kraken.toggled.connect(self._on_kraken_toggled)
        for chk, oid in ((self.chk_tax, "prepare.skip-taxonomy"), (self.chk_index, "prepare.skip-index"), (self.chk_check, "prepare.skip-healthcheck")):
            chk.setProperty("option_id", oid)

    # ================================================================== construction helpers

    def _folder(self, option_id: str, placeholder: str) -> PathField:
        fld = PathField("dir", placeholder=placeholder, must_exist=False, caption="Choose a folder")
        fld.set_option_id(option_id)
        fld.changed.connect(lambda text, o=option_id: self._on_folder(o, text))
        self.register_field(option_id, fld)
        return fld

    def _add_step(self, lay: QVBoxLayout, key: str, head: QWidget, folder_label: Optional[str], folder: Optional[PathField], hint: str) -> None:
        frame = QFrame()
        frame.setFrameShape(QFrame.Shape.StyledPanel)
        box = QVBoxLayout(frame)
        box.setContentsMargins(SPACE_M, SPACE_S, SPACE_M, SPACE_S)
        box.setSpacing(SPACE_XS)
        box.addWidget(head)
        if folder is not None:
            row = QHBoxLayout()
            row.setContentsMargins(SPACE_L, 0, 0, 0)
            row.setSpacing(SPACE_S)
            row.addWidget(QLabel(folder_label or ""))
            row.addWidget(folder, 1)
            box.addLayout(row)
        note = QLabel(hint)
        note.setProperty("role", "dim")
        note.setWordWrap(True)
        note.setContentsMargins(SPACE_L, 0, 0, 0)
        box.addWidget(note)
        time_note = QLabel("Time (estimate): %s" % STEP_TIMES.get(key, ""))
        time_note.setProperty("role", "dim")
        time_note.setWordWrap(True)
        time_note.setContentsMargins(SPACE_L, 0, 0, 0)
        time_note.setVisible(key in STEP_TIMES)
        box.addWidget(time_note)
        status = QLabel("")
        status.setProperty("role", "dim")
        status.setWordWrap(True)
        status.setTextFormat(Qt.TextFormat.PlainText)
        status.setContentsMargins(SPACE_L, 0, 0, 0)
        box.addWidget(status)
        lay.addWidget(frame)
        self._steps[key] = {"frame": frame, "status": status, "note": note, "time": time_note}

    # ================================================================== edits

    def _write(self, option_id: str, value: Any) -> None:
        if self._loading or self._state is None:
            return
        try:
            self._state.set_option(option_id, value if value not in ("", []) else None)
        except (KeyError, ValueError):
            return

    def _on_folder(self, option_id: str, text: str) -> None:
        if self._loading:
            return
        if option_id == "prepare.db-dir":
            if text and not self.chk_kraken.isChecked():
                self.chk_kraken.setChecked(True)          # typing a folder switches the step on
                return                                    # (the toggle handler wrote the value)
            self._write(option_id, text if self.chk_kraken.isChecked() else None)
        else:
            self._write(option_id, text)
        self._timer.start()
        self.emit_changed("prepare")

    def _on_skip(self, option_id: str, step_on: bool) -> None:
        if self._loading:
            return
        self._write(option_id, not step_on)
        self.emit_changed("prepare")

    def _on_kraken_toggled(self, on: bool) -> None:
        if self._loading:
            return
        self._write("prepare.db-dir", self.kraken.text() if on else None)
        self._timer.start()
        self.emit_changed("prepare")

    def _on_tier(self, _index: int) -> None:
        if self._loading:
            return
        self._write("prepare.build-tier", self.tier.currentData())
        self._timer.start()
        self.emit_changed("prepare")

    def _on_threads(self, text: str) -> None:
        if self._loading or self._state is None:
            return
        try:
            self._state.set_option("prepare.threads", parse_threads(text.strip() or "auto"))
            self.threads_error.setVisible(False)
        except ValueError as exc:
            self.threads_error.setText(str(exc))
            self.threads_error.setVisible(True)
            return
        self.emit_changed("prepare")

    def _on_autoname(self, on: bool) -> None:
        self._write("prepare.auto-name-db-dir", bool(on))
        if not self._loading:
            self.emit_changed("prepare")

    # ================================================================== the page contract

    def prefill_folders(self, state: Any) -> bool:
        """Offer folders when none is chosen yet: beside the registered databases, else under ``~/fillet_databases``.

        Done once per state, and only while the three folders and the dated-folder box are all unset."""
        if getattr(self, "_prefilled_for", None) is state or getattr(state, "workflow", "") != "prepare-databases":
            return False
        self._prefilled_for = state
        ids = ("prepare.outdir", "prepare.taxonomy-outdir", "prepare.db-dir")
        if any(state.options.get(i) not in (None, "") for i in ids):
            return False
        try:
            for option_id, folder in pagecore.suggest_prepare_folders().items():
                state.set_option(option_id, folder)
            if "prepare.auto-name-db-dir" not in state.options:
                state.set_option("prepare.auto-name-db-dir", True)
        except (KeyError, ValueError):
            return False
        return True

    def set_state(self, state: Any) -> None:
        self.prefill_folders(state)
        self._state = state
        self._loading = True
        try:
            self.tax.set_path(_opt(state, "prepare.taxonomy-outdir"))
            self.nt.set_path(_opt(state, "prepare.outdir"))
            kraken_dir = _opt(state, "prepare.db-dir")
            if kraken_dir or not self.kraken.text():
                self.kraken.set_path(kraken_dir)
            self.chk_kraken.setChecked(bool(kraken_dir))
            self.chk_tax.setChecked(not bool(state.get_option("prepare.skip-taxonomy")))
            self.chk_index.setChecked(not bool(state.get_option("prepare.skip-index")))
            self.chk_check.setChecked(not bool(state.get_option("prepare.skip-healthcheck")))
            tier = str(state.get_option("prepare.build-tier") or "server")
            self.tier.setCurrentIndex(max(0, self.tier.findData(tier)))
            threads = state.options.get("prepare.threads", "auto")
            if self.threads.text() != str(threads):
                self.threads.setText(str(threads) if threads != "auto" else "")
            self.autoname.setChecked(bool(state.get_option("prepare.auto-name-db-dir")))
        finally:
            self._loading = False
        self._timer.start()

    def get_state(self, state: Any) -> None:
        """Values are written as they are edited; nothing is left to collect."""
        self._state = state

    # ================================================================== inspection (worker)

    def inspect_now(self) -> None:
        tax, nt, kraken = self.tax.text(), self.nt.text(), (self.kraken.text() if self.chk_kraken.isChecked() else "")
        tier = str(self.tier.currentData() or "server")
        state = getattr(self, "_state", None)
        opts = dict(state.options) if state is not None else {}
        auto = bool(opts.get("prepare.auto-name-db-dir", self.autoname.isChecked()))
        prefix, suffix = str(opts.get("prepare.db-name-prefix") or ""), str(opts.get("prepare.db-name-suffix") or "")
        blast = str(opts.get("prepare.blast-db-dir") or "") or None

        def work() -> Dict[str, Any]:
            presence = pagecore.prepare_presence(tax or None, nt or None, kraken or None, auto_name=auto, prefix=prefix,
                                                 suffix=suffix, blast_dir=blast)
            disk = {
                "taxonomy": pagecore.disk_line(tax, PREPARE_DISK_GB["taxonomy"]),
                "nt": pagecore.disk_line(nt, PREPARE_DISK_GB["nt"]),
                "index": pagecore.disk_line(nt, PREPARE_DISK_GB["index"]),
                "kraken": pagecore.disk_line(kraken, KRAKEN_DISK_GB.get(tier, 400)),
            }
            return {"presence": presence, "disk": disk}

        self._tasks.submit("inspect", work, self._on_inspected)

    def _on_inspected(self, result: Any, error: Optional[str]) -> None:
        if error is not None or result is None:
            for step in self._steps.values():
                step["status"].setText("could not inspect the folders: %s" % error)
            return
        self.presence, self.disk = result["presence"], result["disk"]
        for key, step in self._steps.items():
            parts = []
            if key in self.presence:
                note = self.presence[key]
                if pagecore.step_will_skip(note):
                    parts.append("%s %s: the generated script skips this step" % (GLYPH_OK, note))
                else:
                    parts.append(note[:1].upper() + note[1:])
            if self.disk.get(key):
                parts.append(self.disk[key])
            step["status"].setText("; ".join(parts))
