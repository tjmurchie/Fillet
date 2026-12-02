"""Fillet GUI application entry point."""
from __future__ import annotations

import os
import signal
import sys
from pathlib import Path

# Suppress noisy Qt platform/GLX warnings (harmless when running over SSH/X11).
# Use glob syntax without leading dot so "qt.glx" itself is matched, not just subcategories.
os.environ.setdefault(
    "QT_LOGGING_RULES",
    "qt.glx*=false;qt.qpa*=false;qt.xcb*=false",
)


def make_app_style(base):
    """Application style proxy: fast tooltips, and drop-down lists that look like lists.

    Fusion's default combo popup is the menu-like one (no scroll bar, only hover arrows), which hid every option
    past the visible ones. Reporting ``SH_ComboBox_Popup`` as False gives a normal list popup that honours
    ``maxVisibleItems`` and shows a vertical scroll bar when there are more items than fit."""
    from qtpy.QtWidgets import QProxyStyle, QStyle

    class _FastTooltipStyle(QProxyStyle):
        def styleHint(self, hint, option=None, widget=None, returnData=None):
            if hint == QStyle.SH_ToolTip_WakeUpDelay:
                return 150
            if hint == QStyle.SH_ToolTip_FallAsleepDelay:
                return 0
            if hint == QStyle.SH_ComboBox_Popup:
                return 0
            return super().styleHint(hint, option, widget, returnData)

    return _FastTooltipStyle(base)


def main(db_path: str | None = None) -> int:
    try:
        from qtpy.QtWidgets import QApplication
        from qtpy.QtGui import QPixmap, QPainter, QColor, QFont, QPen, QLinearGradient, QBrush, QIcon
        from qtpy.QtCore import Qt, QTimer, QRect, QSettings  # noqa: F401 (QSettings used below)
    except ImportError:
        print(
            "Fillet GUI requires PyQt5 or PyQt6 + qtpy.\n"
            "Install with:  pip install qtpy PyQt5\n"
            "Or:            pip install qtpy PyQt6\n"
            "Or:            pip install tacklebox-fillet[gui]",
            file=sys.stderr,
        )
        return 1

    from .main_window import FilletMainWindow, apply_theme, apply_tree_style
    from qtpy.QtWidgets import QProxyStyle, QStyle

    app = QApplication(sys.argv)

    # ── Session log, Qt message forwarding, uncaught-exception hook ─────────────
    from .session import install_session_logging
    session_log_path = install_session_logging("fillet")

    # install_session_logging() (above) already installed the logging + crash-file + dialog excepthook.
    _hook_from_session = sys.excepthook
    # W60: the rate-limited, non-modal handler (also threading.excepthook + faulthandler) supersedes the modal one
    # above (it also logs to the session log).
    try:
        from . import crash_safety as _cs
        _cs.install()
    except Exception:
        sys.excepthook = _hook_from_session
    # Belt-and-suspenders: also apply filter rules after app creation
    try:
        from qtpy.QtCore import QLoggingCategory
        QLoggingCategory.setFilterRules("qt.glx*=false\nqt.qpa*=false\nqt.xcb*=false")
    except Exception:
        pass
    # Allow Ctrl+C in the terminal to exit gracefully
    signal.signal(signal.SIGINT, lambda *_: app.quit())
    # Python only checks signals between bytecodes; a periodic timer lets it fire
    _sigint_timer = QTimer()
    _sigint_timer.start(200)
    _sigint_timer.timeout.connect(lambda: None)

    from fillet import __version__
    app.setApplicationName("Fillet")
    app.setApplicationVersion(__version__)
    app.setOrganizationName("TackleBox")
    app.setStyle("Fusion")

    # Shorten tooltip wake-up delay: Fusion's default is ~700 ms; wrap with a
    # proxy that returns 150 ms.  Must be set AFTER setStyle("Fusion") so the
    # proxy's base is the Fusion style, not the platform default.
    app.setStyle(make_app_style(app.style()))

    # Apply saved theme + tree style before creating the window
    settings = QSettings("TackleBox", "Fillet")
    from .main_window import DEFAULT_THEME
    saved_theme = settings.value("display/theme", DEFAULT_THEME)
    apply_theme(saved_theme)
    saved_tree_style = settings.value("display/treeStyle", "Auto (match theme)")
    apply_tree_style(saved_tree_style, saved_theme)

    # Apply any saved custom colour overrides on top of the theme
    try:
        from .colours_dialog import load_and_apply_saved_colours
        load_and_apply_saved_colours()
    except Exception:
        pass

    logo_path = Path(__file__).parent / "resources" / "bear_skull.png"
    if not logo_path.exists():
        logo_path = Path(__file__).parent / "resources" / "logo.png"
    if logo_path.exists():
        from .app_icon import skull_icon as _skull_icon  # W42 multi-size icon
        app.setWindowIcon(_skull_icon())

    # ── Splash screen ────────────────────────────────────────────────────────
    # We use a plain QLabel frameless window rather than QSplashScreen.
    # Qt.X11BypassWindowManagerHint places the window exactly where we ask
    # before the WM sees it — no flash/jump.  Position is set BEFORE show().
    from qtpy.QtWidgets import QLabel as _QLabel

    # ── Screen selection ─────────────────────────────────────────────────────
    # Placement lives in placement.py on top of fillet.gui.monitors (the real monitors, read from the X server): the
    # splash goes dead-centre on the PRIMARY monitor (FILLET_SPLASH_SCREEN=primary|cursor|largest), also for remote/VNC/
    # X-forwarded displays and mixed-resolution multi-monitor set-ups.
    from . import placement as _placement
    # The REAL monitors come from fillet.gui.monitors (the X server's layout), not Qt's screen list: on a remote or
    # Xinerama display Qt shows ONE wide screen (e.g. 5760x1080) whose centre lies in the unused gap between the panels.
    # The box is 38% of the primary MONITOR rectangle, computed here once, before the splash is created, and never
    # changed afterwards.
    _box = _placement.splash_box()
    _max_h = _box.height()
    _max_w = _box.width()

    # ── Load / generate splash pixmap ────────────────────────────────────────
    splash_path = Path(__file__).parent / "resources" / "fillet_app_splash-vertical_simple-web.png.png"
    if not splash_path.exists():
        splash_path = Path(__file__).parent / "resources" / "splash.png"
    if splash_path.exists():
        raw_pm = QPixmap(str(splash_path))
        if not raw_pm.isNull():
            splash_pm = raw_pm.scaled(_max_w, _max_h, Qt.KeepAspectRatio, Qt.SmoothTransformation)
        else:
            splash_pm = _make_splash(logo_path if logo_path.exists() else None, _max_w, _max_h)
    else:
        splash_pm = _make_splash(logo_path if logo_path.exists() else None, _max_w, _max_h)

    # ── Version overlay ──────────────────────────────────────────────────────
    _ver = app.applicationVersion()
    if _ver:
        _vp = QPainter(splash_pm)
        _vp.setRenderHint(QPainter.TextAntialiasing)
        _vfont_sz = max(9, splash_pm.height() // 28)
        _vp.setFont(QFont("Consolas", _vfont_sz))
        _bar_h = max(22, int(_vfont_sz * 2.2))
        _vp.fillRect(
            0, splash_pm.height() - _bar_h, splash_pm.width(), _bar_h,
            QColor(0, 0, 0, 150),
        )
        _vp.setPen(QPen(QColor("#4fc3f7")))
        _vp.drawText(
            QRect(0, splash_pm.height() - _bar_h, splash_pm.width(), _bar_h),
            Qt.AlignHCenter | Qt.AlignVCenter,
            f"v{_ver}",
        )
        _vp.end()

    # ── Position and show ────────────────────────────────────────────────────
    splash = _QLabel(
        None,
        Qt.FramelessWindowHint
        | Qt.WindowStaysOnTopHint
        | Qt.Tool
        | Qt.X11BypassWindowManagerHint,
    )
    splash.setPixmap(splash_pm)
    splash.setFixedSize(splash_pm.size())

    # Set position BEFORE show() so the WM never sees a default coordinate.
    _placement.place_splash(splash)

    splash.show()
    _placement.keep_splash_centred(splash)      # final size known now: re-centre, then again after the first event-loop pass
    app.processEvents()

    window = FilletMainWindow()

    def _finish_splash():
        splash.close()
        splash.deleteLater()

    def _open_requested_db():
        if db_path and Path(db_path).exists():
            window.open_db(db_path)
        # Do NOT auto-reopen the last DB — let the user choose via File → Open

    QTimer.singleShot(min(2800, _placement.SPLASH_DISPLAY_MS), _open_requested_db)   # DB load timing unchanged
    QTimer.singleShot(_placement.SPLASH_DISPLAY_MS, _finish_splash)
    window.show()
    # Open terminal log window alongside main GUI (MEGAN-style dual-window), placed deliberately: lower-left corner of
    # the primary monitor, away from the splash centre (placed in its showEvent via placement.place_log_window)
    window.log_window.show()
    # Emit startup banner now that both windows are visible
    window._post_init_log(str(session_log_path))
    rc = app.exec()
    # Deterministic teardown (see teardown.py): stop timers/threads/pools, close DBs, delete the windows and the splash
    # while the QApplication still exists, so nothing is destroyed in arbitrary order at interpreter exit.
    from . import teardown as _teardown
    rc = _teardown.finish(app, [window, splash], rc, [_sigint_timer], settings)
    del window, splash, _sigint_timer
    app.processEvents()
    return rc


def _make_splash(logo_path=None, max_w: int = 720, max_h: int = 400) -> "QPixmap":
    from qtpy.QtGui import QPixmap, QPainter, QColor, QFont, QPen, QLinearGradient, QBrush
    from qtpy.QtCore import Qt, QRect

    # Respect caller's size constraints while keeping a sensible minimum.
    W = min(max_w, 720)
    H = min(max_h, 400)
    pm = QPixmap(W, H)

    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing)
    p.setRenderHint(QPainter.TextAntialiasing)

    grad = QLinearGradient(0, 0, W, H)
    grad.setColorAt(0.0, QColor("#0d1117"))
    grad.setColorAt(1.0, QColor("#161b22"))
    p.fillRect(0, 0, W, H, QBrush(grad))

    p.setPen(QPen(QColor(40, 50, 70, 80), 1))
    for x in range(0, W, 40):
        p.drawLine(x, 0, x, H)
    for y in range(0, H, 40):
        p.drawLine(0, y, W, y)

    # Logo image above title if available
    logo_y = 50
    if logo_path is not None:
        logo_pm = QPixmap(str(logo_path))
        if not logo_pm.isNull():
            logo_pm = logo_pm.scaledToHeight(100, Qt.SmoothTransformation)
            lx = W // 2 - logo_pm.width() // 2
            p.drawPixmap(lx, logo_y, logo_pm)
            logo_y += logo_pm.height() + 10

    font_title = QFont("Segoe UI", 48, QFont.Bold)
    p.setFont(font_title)
    p.setPen(QPen(QColor("#4fc3f7")))
    p.drawText(QRect(0, logo_y, W, 70), Qt.AlignHCenter | Qt.AlignVCenter, "FILLET")

    font_sub = QFont("Segoe UI", 14)
    p.setFont(font_sub)
    p.setPen(QPen(QColor("#90caf9")))
    p.drawText(QRect(0, logo_y + 75, W, 36), Qt.AlignHCenter | Qt.AlignVCenter,
               "aDNA Metagenomic Classifier & Browser")

    font_sm = QFont("Consolas", 9)
    p.setFont(font_sm)
    p.setPen(QPen(QColor("#3d5a80")))
    p.drawText(QRect(0, H - 40, W, 24), Qt.AlignHCenter | Qt.AlignVCenter,
               "Part of the TackleBox Suite  ·  Free & Open Source")

    bar_grad = QLinearGradient(0, H - 5, W, H - 5)
    bar_grad.setColorAt(0.0, QColor("#0d47a1"))
    bar_grad.setColorAt(0.5, QColor("#4fc3f7"))
    bar_grad.setColorAt(1.0, QColor("#0d47a1"))
    p.fillRect(0, H - 5, W, 5, QBrush(bar_grad))

    p.end()
    return pm
