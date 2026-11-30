"""Qt-free checks of the wizard's branding assets: every file name the wizard uses exists, is shipped as package data,
and the lookup helpers degrade to ``None`` instead of raising. The module is loaded by file path so no Qt binding
is imported."""
from __future__ import annotations

import ast
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
ASSETS_FILE = ROOT / "src" / "fillet" / "gui" / "launch_wizard" / "assets.py"
RESOURCES = ROOT / "src" / "fillet" / "gui" / "resources"


@pytest.fixture
def assets():
    spec = importlib.util.spec_from_file_location("wizard_assets_under_test", ASSETS_FILE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_every_asset_file_name_used_by_the_wizard_exists(assets):
    missing = [n for n in assets.ALL_ASSET_NAMES if not (RESOURCES / n).is_file()]
    assert missing == []
    assert "fillet_app_splash-vertical_simple-web.png.png" in assets.ALL_ASSET_NAMES      # the double extension is the real file name


def test_each_role_resolves_to_an_existing_file(assets):
    for fn in (assets.icon_path, assets.logo_path, assets.splash_path, assets.banner_path):
        p = fn()
        assert p is not None and p.is_file() and p.parent.resolve() == RESOURCES.resolve()


def test_the_preferred_file_of_each_role_is_the_documented_one(assets):
    assert assets.icon_path().name == "fillet_wizard_icon_full.png"
    assert assets.logo_path().name == "fillet_wizard_icon_full.png"
    assert assets.splash_path().name == "fillet_full_logo_splash_no-underwriting.png"
    assert assets.SPLASH_FILES[0] == assets.splash_path().name
    assert assets.banner_path().name == "banner.png"


def test_assets_are_shipped_as_package_data():
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert '"gui/resources/*"' in text


def test_missing_assets_give_none_and_never_raise(assets, tmp_path, monkeypatch):
    monkeypatch.setattr(assets, "resources_dir", lambda: tmp_path / "nowhere")
    assert assets.asset_path(assets.ICON_FILES) is None
    assert assets.icon_path() is None and assets.logo_path() is None and assets.splash_path() is None
    assert assets.load_pixmap(None) is None and assets.window_icon() is None and assets.logo_pixmap(40) is None


def test_fallback_order_uses_the_next_file_when_the_first_is_absent(assets, tmp_path, monkeypatch):
    (tmp_path / "splash.png").write_bytes(b"x")
    monkeypatch.setattr(assets, "resources_dir", lambda: tmp_path)
    assert assets.splash_path() == tmp_path / "splash.png"
    assert assets.icon_path() is None


def test_splash_is_off_for_smoke_runs_and_when_asked(assets):
    assert assets.splash_enabled({}) is True
    assert assets.splash_enabled({"FILLET_WIZARD_AUTOCLOSE_MS": "1500"}) is False
    assert assets.splash_enabled({"FILLET_WIZARD_AUTOCLOSE_MS": "  "}) is True
    for value in ("1", "true", "YES", "on"):
        assert assets.splash_enabled({"FILLET_WIZARD_NO_SPLASH": value}) is False
    assert assets.splash_enabled({"FILLET_WIZARD_NO_SPLASH": "0"}) is True
    assert assets.splash_enabled({"FILLET_WIZARD_NO_SPLASH": ""}) is True


def test_splash_enabled_reads_the_process_environment_by_default(assets, monkeypatch):
    monkeypatch.delenv("FILLET_WIZARD_AUTOCLOSE_MS", raising=False)
    monkeypatch.delenv("FILLET_WIZARD_NO_SPLASH", raising=False)
    assert assets.splash_enabled() is True
    monkeypatch.setenv("FILLET_WIZARD_NO_SPLASH", "1")
    assert assets.splash_enabled() is False


def test_module_has_no_top_level_qt_import():
    tree = ast.parse(ASSETS_FILE.read_text(encoding="utf-8"))
    top = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom))]
    names = []
    for n in top:
        names.extend([a.name for a in n.names] if isinstance(n, ast.Import) else [n.module or ""])
        assert not (isinstance(n, ast.ImportFrom) and n.level), "no relative imports: the module must load on its own"
    assert not [x for x in names if x.split(".")[0] in ("qtpy", "PyQt5", "PyQt6", "PySide2", "PySide6")]


def test_every_resource_name_in_the_gui_code_exists():
    """Any ``resources/<file>.png`` literal in the wizard code or the main window points at a real file."""
    import re
    pattern = re.compile(r"[\"']([\w.\-]+\.png)[\"']")
    seen = set()
    for path in (ROOT / "src" / "fillet" / "gui" / "launch_wizard").rglob("*.py"):
        seen.update(pattern.findall(path.read_text(encoding="utf-8")))
    assert seen, "expected the wizard code to name at least one asset"
    assert [n for n in sorted(seen) if not (RESOURCES / n).is_file()] == []
