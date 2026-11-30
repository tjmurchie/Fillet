"""Packaging checks (no wheel is built): the package-data globs in ``pyproject.toml`` cover every file the wizard reads at
run time, and the Python 3.10 TOML fallback keeps core configuration loading."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path, PurePath

import pytest

from fillet.wizard import _toml

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "src" / "fillet"


def _globs():
    tree = _toml.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    return tree["tool"]["setuptools"]["package-data"]["fillet"]


def _covered(path: Path, globs) -> bool:
    rel = PurePath(path.relative_to(PACKAGE).as_posix())
    return any(len(PurePath(g).parts) == len(rel.parts) and rel.match(g) for g in globs)


def _files(folder: Path):
    return sorted(p for p in folder.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc")


@pytest.mark.parametrize("folder", ["data/wizard", "data/help"])
def test_every_data_file_is_matched_by_a_package_data_glob(folder):
    files = _files(PACKAGE / folder)
    assert files
    assert [str(p.relative_to(PACKAGE)) for p in files if not _covered(p, _globs())] == []


def test_every_asset_the_wizard_uses_exists_and_is_matched_by_a_glob():
    pytest.importorskip("qtpy")
    from fillet.gui.launch_wizard import assets
    named = set(assets.ICON_FILES) | set(assets.LOGO_FILES) | set(assets.SPLASH_FILES) | set(assets.BANNER_FILES)
    folder = PACKAGE / "gui" / assets.RESOURCES_FOLDER
    present = {n for n in named if (folder / n).is_file()}
    # the first choice of each list must ship; later names are fallbacks
    for names in (assets.ICON_FILES, assets.LOGO_FILES, assets.SPLASH_FILES, assets.BANNER_FILES):
        assert any(n in present for n in names), names
    assert [n for n in sorted(present) if not _covered(folder / n, _globs())] == []
    assert _covered(folder / "logo.png", _globs())


def test_resources_folder_is_a_single_glob_level():
    # a nested folder under gui/resources would not be matched by "gui/resources/*"
    # (skull_icons/ has its own explicit "gui/resources/skull_icons/*.png" glob in pyproject.toml)
    nested = [p for p in (PACKAGE / "gui" / "resources").rglob("*")
              if p.is_dir() and p.name not in ("__pycache__", "skull_icons")]
    assert nested == []


def test_tomli_is_declared_for_python_310_only():
    tree = _toml.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    deps = tree["project"]["dependencies"]
    assert "tomli>=2; python_version<'3.11'" in deps
    assert tree["project"]["requires-python"] == ">=3.10"


def test_default_config_loads_with_the_compat_import():
    from fillet import config
    cfg = config.default_config()
    assert isinstance(cfg, dict) and cfg
    assert config.tomllib is not None


def test_config_falls_back_to_tomli_when_tomllib_is_missing():
    """Simulate Python 3.10: tomllib cannot be imported, tomli (the same parser) can."""
    script = (
        "import sys\n"
        "import tomllib as real\n"
        "sys.modules['tomli'] = real\n"
        "sys.modules['tomllib'] = None\n"
        "from fillet import config\n"
        "assert config.tomllib is real\n"
        "cfg = config.default_config()\n"
        "assert isinstance(cfg, dict) and cfg\n"
        "print('ok')\n"
    )
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    env["PYTHONPATH"] = str(ROOT / "src") + os.pathsep + env.get("PYTHONPATH", "")
    done = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, env=env, timeout=120)
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == "ok"


def test_core_config_does_not_import_the_wizard_package():
    text = (PACKAGE / "config.py").read_text(encoding="utf-8")
    assert "wizard" not in text
