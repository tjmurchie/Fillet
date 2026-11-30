"""The wizard core must import and run with every Qt binding blocked."""
from __future__ import annotations

import subprocess
import sys

SCRIPT = r"""
import importlib, pkgutil, sys

for name in ("PyQt5", "PyQt6", "PySide2", "PySide6", "qtpy"):
    sys.modules[name] = None          # any `import PyQt5...` now raises ImportError

import fillet.wizard as wizard

names = sorted(m.name for m in pkgutil.iter_modules(wizard.__path__))
for name in names:
    importlib.import_module("fillet.wizard." + name)

from fillet.wizard import defaults, profile
from fillet.wizard.state import WizardState

state = WizardState(workflow="batch")
state.set_option("min-bitscore", 50.0)
assert defaults.effective_config(state)["hit_filters"]["min_bitscore"] == 50.0
assert profile.to_profile_dict(state)["options"] == {"min-bitscore": 50.0}

loaded = [n for n in sys.modules if sys.modules[n] is not None and n.split(".")[0] in ("PyQt5", "PyQt6", "PySide2", "PySide6", "qtpy")]
assert not loaded, loaded
print("OK " + ",".join(names))
"""


def test_wizard_core_imports_without_qt():
    proc = subprocess.run(
        [sys.executable, "-c", SCRIPT], capture_output=True, text=True, timeout=120,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]
    out = proc.stdout.strip().splitlines()[-1]
    assert out.startswith("OK ")
    for module in ("catalogue", "defaults", "profile", "state", "tomlw", "validate", "preflight", "runner", "text_wizard",
                   "issues", "cli_args"):
        assert module in out.split()[1].split(",")
