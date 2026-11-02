"""Guards for the suite-wide isolation fixtures in conftest.py."""
from __future__ import annotations

import os
from pathlib import Path

import pytest


def _real_user_config_dir() -> Path:
    return (Path(os.path.expanduser("~")) / ".config").resolve()


def _isolated_dir() -> Path:
    return Path(os.environ["XDG_CONFIG_HOME"]).resolve()


def test_xdg_config_home_is_a_pytest_temp_dir_not_the_real_one(tmp_path_factory):
    assert _isolated_dir().is_relative_to(tmp_path_factory.getbasetemp().resolve())
    assert not _isolated_dir().is_relative_to(_real_user_config_dir())


def test_qsettings_used_by_the_gui_never_resolve_to_the_real_user_config():
    pytest.importorskip("qtpy")
    from qtpy.QtCore import QSettings

    settings_file = Path(QSettings("TackleBox", "Fillet").fileName()).resolve()
    assert settings_file.is_relative_to(_isolated_dir())
    assert not settings_file.is_relative_to(_real_user_config_dir())


def test_qsettings_writes_land_in_the_isolated_store():
    pytest.importorskip("qtpy")
    from qtpy.QtCore import QSettings

    settings = QSettings("TackleBox", "Fillet")
    settings.setValue("toolbar/supportFilter", 6)
    settings.sync()
    written = Path(settings.fileName())
    assert written.exists()
    assert written.resolve().is_relative_to(_isolated_dir())


def test_qsettings_values_do_not_leak_between_tests():
    """Runs after the write above (file order): a fresh per-test store must
    not see the value that test persisted."""
    pytest.importorskip("qtpy")
    from qtpy.QtCore import QSettings

    assert QSettings("TackleBox", "Fillet").value("toolbar/supportFilter") is None
