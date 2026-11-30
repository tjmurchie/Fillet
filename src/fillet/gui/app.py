"""Fillet GUI application entry point."""
from __future__ import annotations

import atexit
import datetime
import logging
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

    # ── Session log ───────────────────────────────────────────────────────────
    log_dir = Path.home() / ".fillet" / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    # Keep only the 5 most recent session logs
    old_logs = sorted(log_dir.glob("fillet_*.log"), key=lambda p: p.stat().st_mtime)
    for stale in old_logs[:-4]:
        try:
            stale.unlink()
        except OSError:
            pass

    session_ts = datetime.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    session_log_path = log_dir / f"fillet_{session_ts}.log"

    _file_handler = logging.FileHandler(session_log_path, encoding="utf-8")
    _file_handler.setLevel(logging.DEBUG)
    _file_handler.setFormatter(
        logging.Formatter(
            "%(asctime)s %(levelname)-8s %(name)s: %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        )
    )
    logging.getLogger().setLevel(logging.DEBUG)
    logging.getLogger().addHandler(_file_handler)
    # Silence noisy third-party DEBUG output — these produce hundreds of lines per render
    logging.getLogger("matplotlib").setLevel(logging.WARNING)
    logging.getLogger("PIL").setLevel(logging.WARNING)

    _session_log = logging.getLogger("fillet.gui")
    _session_log.info("=== Fillet GUI session started (log: %s) ===", session_log_path)
    atexit.register(
        lambda: _session_log.info("=== Fillet GUI session ended cleanly ===")
    )

    # Redirect Qt internal messages to Python logging
    try:
        from qtpy.QtCore import (
            qInstallMessageHandler,
            QtCriticalMsg, QtWarningMsg, QtFatalMsg, QtInfoMsg,
        )
        _qt_log = logging.getLogger("fillet.qt")
        def _qt_msg_handler(msg_type, _ctx, message):
            if msg_type == QtFatalMsg:
                _qt_log.critical("Qt: %s", message)
            elif msg_type == QtCriticalMsg:
                _qt_log.error("Qt: %s", message)
            elif msg_type == QtWarningMsg:
                _qt_log.warning("Qt: %s", message)
            elif msg_type == QtInfoMsg:
                _qt_log.info("Qt: %s", message)
            else:
                _qt_log.debug("Qt: %s", message)
        qInstallMessageHandler(_qt_msg_handler)
    except Exception:
        pass

    # Global uncaught-exception handler — log + crash file + dialog
    def _excepthook(exc_type, exc_value, exc_tb):
        import traceback
        import platform
        from fillet import __version__ as _fv
        from qtpy.QtWidgets import QMessageBox
        msg = "".join(traceback.format_exception(exc_type, exc_value, exc_tb))
        _session_log.critical("UNCAUGHT EXCEPTION:\n%s", msg)

        # Write structured crash file for bug reporting
        try:
            crash_dir = Path.home() / ".fillet" / "crashes"
            crash_dir.mkdir(parents=True, exist_ok=True)
            crash_ts = datetime.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
            crash_path = crash_dir / f"crash_{crash_ts}.txt"
            sysinfo = (
                f"Fillet: {_fv}\n"
                f"Python: {sys.version}\n"
                f"Platform: {platform.platform()}\n"
                f"Session log: {session_log_path}\n"
            )
            crash_path.write_text(
                f"=== Fillet Crash Report {crash_ts} ===\n\n"
                + sysinfo + "\n"
                + msg,
                encoding="utf-8",
            )
            # Keep only the 10 most recent crash files
            old_crashes = sorted(crash_dir.glob("crash_*.txt"), key=lambda p: p.stat().st_mtime)
            for stale in old_crashes[:-9]:
                try:
                    stale.unlink()
                except OSError:
                    pass
        except Exception:
            crash_path = None

        try:
            dlg = QMessageBox()
            dlg.setWindowTitle("Unexpected Error")
            dlg.setIcon(QMessageBox.Critical)
            crash_note = f"\nCrash report saved to:\n{crash_path}" if crash_path else ""
            dlg.setText(
                "An unexpected error occurred. The GUI will try to continue.\n\n"
                "Please save your work. Full details are in the Error Log below\n"
                f"and in the session log:\n{session_log_path}{crash_note}"
            )
            dlg.setDetailedText(msg)
            dlg.exec()
        except Exception:
            pass
        sys.__excepthook__(exc_type, exc_value, exc_tb)

    sys.excepthook = _excepthook
    # W60: the rate-limited, non-modal handler (also threading.excepthook + faulthandler) supersedes the modal one
    # above (it also logs to the session log).
    try:
        from . import crash_safety as _cs
        _cs.install()
    except Exception:
        sys.excepthook = _excepthook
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
    class _FastTooltipStyle(QProxyStyle):
        def styleHint(self, hint, option=None, widget=None, returnData=None):
            if hint == QStyle.SH_ToolTip_WakeUpDelay:
                return 150
            if hint == QStyle.SH_ToolTip_FallAsleepDelay:
                return 0
            return super().styleHint(hint, option, widget, returnData)

    app.setStyle(_FastTooltipStyle(app.style()))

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
    # True multi-monitor (XRandR): app.screens() has one entry per physical
    # monitor and app.primaryScreen() is authoritative.
    # Xinerama / TwinView: Qt sees one giant virtual screen spanning all panels
    # (e.g. 5760×1080 for 3×1920).  We detect this by aspect ratio (width >
    # height × 2.5) and fall back to cursor-based centering so the splash lands
    # on whichever panel the user is actually looking at.
    _screens = app.screens()
    _use_cursor_center = False
    if len(_screens) > 1:
        # XRandR: separate screen objects → trust primaryScreen()
        _target_screen = app.primaryScreen() or _screens[0]
    else:
        _target_screen = _screens[0] if _screens else app.primaryScreen()
        _scg = _target_screen.geometry() if _target_screen else None
        if _scg and _scg.width() > _scg.height() * 2.5:
            _use_cursor_center = True  # Xinerama virtual screen → cursor fallback

    _sg = _target_screen.geometry() if _target_screen else None
    _screen_h = _sg.height() if _sg else 900
    _screen_w = _sg.width() if _sg else 1600
    # 38% of the primary screen in logical pixels (geometry is already logical)
    _max_h = max(200, int(_screen_h * 0.38))
    _max_w = max(320, int(_screen_w * 0.38))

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
    if _sg is not None:
        if _use_cursor_center:
            try:
                from qtpy.QtGui import QCursor as _QCur
                _cx = _QCur.pos().x()
                _cy = _QCur.pos().y()
            except Exception:
                _cx = _sg.x() + _sg.width()  // 2
                _cy = _sg.y() + _sg.height() // 2
        else:
            # Geometric center of primary screen
            _cx = _sg.x() + _sg.width()  // 2
            _cy = _sg.y() + _sg.height() // 2
        _sx = _cx - splash_pm.width()  // 2
        _sy = _cy - splash_pm.height() // 2
        # clamp so splash doesn't straddle screen edges
        _sx = max(_sg.x(), min(_sx, _sg.x() + _sg.width()  - splash_pm.width()))
        _sy = max(_sg.y(), min(_sy, _sg.y() + _sg.height() - splash_pm.height()))
        splash.move(_sx, _sy)

    splash.show()
    app.processEvents()

    window = FilletMainWindow()

    def _finish_splash():
        splash.close()
        splash.deleteLater()
        if db_path and Path(db_path).exists():
            window.open_db(db_path)
        # Do NOT auto-reopen the last DB — let the user choose via File → Open

    QTimer.singleShot(2800, _finish_splash)
    window.show()
    # Open terminal log window alongside main GUI (MEGAN-style dual-window)
    window.log_window.show()
    # Emit startup banner now that both windows are visible
    window._post_init_log(str(session_log_path))
    return app.exec()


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
