"""Fillet GUI — PyQt6-based MEGAN7-style aDNA metagenomics browser."""
import os as _os


def _isolate_offscreen_settings() -> None:
    """W55: an OFFSCREEN Qt run (test, render script, probe, CI) must never read or write the user's real
    ``~/.config/TackleBox/Fillet.conf``.  Render scripts used to call ``QSettings(...).setValue("display/theme",
    ...)`` against the real file, which left a Light theme as the saved choice for the next real launch.
    Redirect QSettings' user scope to a private temp dir (once per process, at first ``fillet.gui`` import)
    unless the caller opts out with FILLET_ALLOW_REAL_SETTINGS=1."""
    if _os.environ.get("QT_QPA_PLATFORM", "").lower() != "offscreen":
        return
    if _os.environ.get("FILLET_ALLOW_REAL_SETTINGS") == "1":
        return
    try:
        import tempfile
        from qtpy.QtCore import QSettings
        d = tempfile.mkdtemp(prefix="fillet_offscreen_qt_config_")
        for fmt in (QSettings.NativeFormat, QSettings.IniFormat):
            QSettings.setPath(fmt, QSettings.UserScope, d)
    except Exception:
        pass


_isolate_offscreen_settings()
