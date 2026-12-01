"""Pre-setup page (internal key ``tutorial``): the three databases and the plausibility table to prepare, and how long each takes.

The text is the page intro ``data/help/pages/tutorial.md`` shown in full on the page. The page changes nothing in the run.
Two buttons start the set-up flows (databases, site); they stay disabled until a flow is attached with
:meth:`TutorialPage.set_setup_flows_available`. The "do not show this first next time" box is stored in the Fillet settings
(``launchWizard/skipTutorial``) as soon as it is ticked.
"""
from __future__ import annotations

from typing import Any, Optional

from qtpy.QtCore import Qt, Signal
from qtpy.QtWidgets import QCheckBox, QHBoxLayout, QLabel, QPushButton, QWidget

from fillet.wizard import helpcore

from .style import SPACE_M
from .widgets.db_status_panel import DbStatusPanel
from .widgets.existing_db_card import ExistingDbCard
from .widgets.scroll_page import WizardPageBase

SETUP_UNAVAILABLE_TIP = "Available once the set-up flows are added"
SETUP_DATABASES_TIP = "Download and build the databases a run needs, in order"
SETUP_SITE_TIP = "Describe a site and build its plausibility table before the run"


class TutorialPage(WizardPageBase):
    PAGE_KEY = "tutorial"
    TITLE = "Pre-setup"
    SUBTITLE = "The three databases and the plausibility table Fillet needs, and how long each takes."
    STAGE = None
    WORKFLOWS = None

    setupDatabasesRequested = Signal()
    setupSiteRequested = Signal()

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        lay = self.content_layout()
        # "Already have the databases?": enter the folders, register them and keep them as the default of every new run.
        self.existing = ExistingDbCard()
        lay.addWidget(self.existing)
        self.db_status = DbStatusPanel(with_notices=True)       # the folders saved on this machine, plus build messages
        lay.addWidget(self.db_status)
        self.db_status.status_changed.connect(lambda: self.existing.on_status(self.db_status.status))
        self.existing.saved.connect(self._on_existing_saved)
        self.text = QLabel()
        self.text.setTextFormat(Qt.TextFormat.MarkdownText)
        self.text.setText(helpcore.page_markdown("tutorial") or "")
        self.text.setWordWrap(True)
        self.text.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
        self.text.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.text.setAccessibleName("Pre-setup text")
        lay.addWidget(self.text)
        self.add_stretch()

        foot = self.footer_layout()
        row = QHBoxLayout()
        row.setSpacing(SPACE_M)
        self.setup_databases_button = QPushButton("Set up databases...")
        self.setup_site_button = QPushButton("Set up a site...")
        for button, signal in ((self.setup_databases_button, self.setupDatabasesRequested),
                               (self.setup_site_button, self.setupSiteRequested)):
            button.setAutoDefault(False)
            button.clicked.connect(signal)
            row.addWidget(button)
        row.addStretch(1)
        foot.addLayout(row)
        self.skip_box = QCheckBox("Do not show this first next time")
        self.skip_box.setToolTip("Start on the Welcome page next time. This page stays available from the step list "
                                 "and from the Welcome page.")
        self.skip_box.setAccessibleName("Do not show Pre-setup first next time")
        from .window import skip_tutorial
        self.skip_box.setChecked(skip_tutorial())
        self.skip_box.toggled.connect(self._on_skip_toggled)
        foot.addWidget(self.skip_box)
        self.set_setup_flows_available(False, False)

    def set_setup_flows_available(self, databases: bool = False, site: bool = False) -> None:
        """Enable or disable the two set-up buttons. This is the single place that decides whether they work."""
        for button, enabled, tip in ((self.setup_databases_button, databases, SETUP_DATABASES_TIP),
                                     (self.setup_site_button, site, SETUP_SITE_TIP)):
            button.setEnabled(bool(enabled))
            button.setToolTip(tip if enabled else SETUP_UNAVAILABLE_TIP)

    def _on_existing_saved(self, result: Any) -> None:
        """Folders were registered and saved: show the new state of the three databases straight away."""
        self.db_status.invalidate()
        self.db_status.refresh()

    def showEvent(self, event: Any) -> None:  # noqa: N802
        super().showEvent(event)
        self.existing.prefill()

    def _on_skip_toggled(self, checked: bool) -> None:
        from .window import set_skip_tutorial
        set_skip_tutorial(bool(checked))

    def set_state(self, state: Any) -> None:
        """Nothing to fill: the tutorial does not edit the run."""

    def get_state(self, state: Any) -> None:
        """Nothing to write."""

    def help_topic(self) -> str:
        return "presetup"
