"""Standalone entry point of the launch wizard (``fillet wizard``).

``launch(profile_path)`` creates a ``QApplication`` when none exists, applies the theme chosen in Fillet,
opens the wizard window and runs the event loop. The environment variable ``FILLET_WIZARD_AUTOCLOSE_MS`` closes
the window after that many milliseconds (smoke checks). A short start-up picture is shown first unless that variable
is set or ``FILLET_WIZARD_NO_SPLASH=1``.
"""
from __future__ import annotations

import os
import sys
import time
from typing import Any, Optional

from qtpy.QtCore import Qt, QTimer
from qtpy.QtWidgets import QApplication, QSplashScreen

from . import assets, style
from .window import FilletLaunchWizard


def _autoclose_ms() -> Optional[int]:
    raw = os.environ.get("FILLET_WIZARD_AUTOCLOSE_MS", "").strip()
    if not raw:
        return None
    try:
        value = int(raw)
    except ValueError:
        return None
    return value if value > 0 else None


class WizardSplash(QSplashScreen):
    """The start-up picture: a click or any key dismisses it."""

    def __init__(self, pixmap: Any) -> None:
        super().__init__(pixmap, Qt.WindowType.WindowStaysOnTopHint)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    def mousePressEvent(self, event: Any) -> None:  # noqa: N802
        self.close()

    def keyPressEvent(self, event: Any) -> None:  # noqa: N802
        self.close()


def make_splash(app: Any = None, environ: Any = None) -> Optional[WizardSplash]:
    """Build the splash (not shown yet), or ``None`` when it is disabled or no picture can be loaded."""
    if not assets.splash_enabled(environ):
        return None
    try:
        app = app or QApplication.instance()
        from fillet.gui import placement
        box = placement.splash_box()        # 38% of the PRIMARY MONITOR rectangle (not the wide virtual screen)
        pixmap = assets.scaled_box(assets.splash_path(), box.width(), box.height())
        if pixmap is None:
            return None
        splash = WizardSplash(pixmap)
        placement.place_splash(splash)      # dead-centre on the primary monitor; size is never changed afterwards
        from qtpy.QtGui import QColor, QFont
        from .widgets.stepper import version_text
        font = QFont(splash.font())
        font.setPointSize(max(font.pointSize(), 11))
        font.setBold(True)
        splash.setFont(font)
        splash.showMessage(version_text(), int(Qt.AlignmentFlag.AlignBottom | Qt.AlignmentFlag.AlignHCenter), QColor("#ffffff"))
        return splash
    except Exception:       # noqa: BLE001 - a splash problem must never stop the wizard
        return None


def launch(profile_path: Optional[str] = None, resume: Any = None) -> int:
    """Open the wizard (``resume``: a :class:`fillet.wizard.resume.ResumeTarget` to restore). Returns 0 on a normal close."""
    owns_app = QApplication.instance() is None
    app = QApplication.instance() or QApplication(sys.argv[:1])
    started = time.monotonic()
    if owns_app:
        try:
            from fillet.gui.session import install_session_logging
            install_session_logging("fillet-wizard")
        except Exception:       # noqa: BLE001 - logging problems never stop the wizard
            pass
        icon = assets.window_icon()
        if icon is not None:
            app.setWindowIcon(icon)
    try:        # W191: app-wide tooltip popup (wrapped, kept on screen) + on-screen guard for the wizard's dialogs
        from fillet.gui.placement import install_window_guard
        from fillet.gui.tooltip_manager import install_tooltip_manager
        install_tooltip_manager(app)
        install_window_guard(app)
        from fillet.gui.combo_popup import install_combo_popup_fit
        install_combo_popup_fit(app)
    except Exception:       # noqa: BLE001 - never stop the wizard for a tooltip problem
        pass
    splash = make_splash(app)
    if splash is not None:
        splash.show()
        try:
            from fillet.gui import placement as _pl
            _pl.keep_splash_centred(splash)       # final size known now: re-centre, then again after the first event-loop pass
        except Exception:       # noqa: BLE001
            pass
        app.processEvents()
    theme = style.current_theme_name()
    try:
        from fillet.gui.main_window import apply_theme
        apply_theme(theme)
    except Exception:
        pass
    window = FilletLaunchWizard(profile_path=profile_path, theme=theme)
    window.show()
    remaining = 0
    if splash is not None:
        remaining = max(300, int(assets.SPLASH_MS - (time.monotonic() - started) * 1000))
        QTimer.singleShot(remaining, splash.close)
        splash.raise_()
    delay = _autoclose_ms()
    if resume is not None:
        QTimer.singleShot(0, lambda: window.resume_from(resume))
    if not profile_path and resume is None and delay is None:
        # Drafts of windows that closed unexpectedly or with unsaved changes: ask once the start-up picture is gone.
        def _offer() -> None:
            try:
                window.offer_recovery()
            except Exception:       # noqa: BLE001 - a draft problem must never stop the wizard
                pass
        QTimer.singleShot(remaining + 100, _offer)
    if delay is not None:
        QTimer.singleShot(delay, window.close_forced)
    if owns_app:
        app.exec()
        from fillet.gui import teardown as _teardown       # same deterministic order as the main GUI (see teardown.py)
        _teardown.finish(app, [window, splash], 0)
        del window, splash
        app.processEvents()
    else:
        window.exec()
    return 0
