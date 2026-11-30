"""Site-table script, registry follow-up and console done-line (Qt-free, offline; a stand-in replaces the real tool).

The generated ``prepare_site_<name>.sh`` is run for real with a stand-in Python that writes a small table instead of
querying anything, and with the registry file redirected into the test folder.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from fillet import dbregistry
from fillet.wizard import launch, runctl
from fillet.wizard.runctl import RunProgress, parse_line
from fillet.wizard.state import WizardState

import wizard_golden_support as gold

BASH = shutil.which("bash") or "/bin/bash"
SRC = str(Path(__file__).resolve().parents[1] / "src")

_STAND_IN = """#!/bin/sh
# stand-in for python: `-m fillet.cli plausibility ... --out FILE` writes a small table, everything else is real
case "$*" in
  *"-m fillet.cli plausibility"*)
    out=""
    while [ "$#" -gt 0 ]; do
      if [ "$1" = "--out" ]; then out="$2"; fi
      shift
    done
    echo "called plausibility" >> "%(log)s"
    printf 'taxon\\tweight\\n' > "$out"
    %(rows)s
    echo "[fillet plausibility] %(n)d taxa written → $out"
    exit 0
    ;;
  *)
    exec "%(real)s" "$@"
    ;;
esac
"""


def _stand_in(tmp_path: Path, rows: int = 3) -> str:
    body = "\n    ".join("printf 'Taxon %d\\t1.25\\n' >> \"$out\"" % i for i in range(rows))
    path = tmp_path / "py"
    path.write_text(_STAND_IN % {"log": tmp_path / "called", "rows": body or ":", "n": rows, "real": sys.executable},
                    encoding="utf-8")
    path.chmod(0o755)
    return str(path)


def _site_state(python: str, name: str = "yukon") -> WizardState:
    state = gold._state("prepare-site", name, {}, {"python": python, "method": "foreground"})
    state.site.update({"name": name, "mode": "point", "lat": 64.06, "lon": -139.43, "age_years": 14000.0})
    return state


def _run_script(script: Path, tmp_path: Path, registry: Path):
    env = {"PATH": os.environ["PATH"], "HOME": str(tmp_path), "LC_ALL": "C", "FILLET_DB_REGISTRY": str(registry),
           "PYTHONPATH": SRC}
    return subprocess.run([BASH, str(script), "--foreground"], capture_output=True, text=True, env=env,
                          cwd=str(tmp_path), timeout=60)


def test_script_name_console_name_and_paths():
    assert launch.prepare_script_name("prepare-site", "x") == "prepare_site_x.sh"
    assert launch.prepare_script_name("prepare-databases", "x") == "prepare_databases_x.sh"
    assert launch.prepare_console_name("prepare-site", "x") == "prepare_site_x.console.log"
    assert runctl.script_path_for("/f", "x", "prepare-site") == "/f/prepare_site_x.sh"
    assert runctl.script_path_for("/f", "x", "prepare-databases") == "/f/prepare_databases_x.sh"
    assert runctl.script_path_for("/f", "x", "batch") == "/f/launch_x.sh"
    assert runctl.console_log_path("/o", "/f", "x", "prepare-site") == "/f/prepare_site_x.console.log"
    assert runctl.console_log_path("/o", "/f", "x", "batch") == "/o/fillet_launch_console.log"


def test_script_carries_the_present_test_and_the_register_line(tmp_path):
    text = launch.build_launch_script(_site_state("/usr/bin/python3"), launch.emit.build_invocation(
        _site_state("/usr/bin/python3"), folder=str(tmp_path)))
    assert 'present_site() {\n  [ -s "${SITE_TABLE}" ] && [ "$(cat "${SITE_SPEC_FILE}" 2>/dev/null)" = "${SITE_FINGERPRINT}" ]\n}' in text
    assert "SITE_FINGERPRINT=" in text and ".spec_sha" in text and "${SITE_TABLE}.previous" in text
    assert "db register" in text and "--kind regional_table" in text and "--id site_yukon" in text
    assert "r=60km age=14000" in text and "database registry was not updated" in text
    assert 'CONSOLE_LOG="${FOLDER}/prepare_site_${NAME}.console.log"' in text
    assert "db scan" not in text
    subprocess.run([BASH, "-n", "/dev/stdin"], input=text, text=True, check=True)


def test_chain_builds_the_table_and_registers_it(tmp_path):
    state = _site_state(_stand_in(tmp_path))
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    registry = tmp_path / "databases.json"
    script = tmp_path / "files" / "prepare_site_yukon.sh"
    result = _run_script(script, tmp_path, registry)
    assert result.returncode == 0, result.stderr
    table = tmp_path / "files" / "yukon.regional_taxa.tsv"
    assert table.read_text(encoding="utf-8").count("\n") == 4
    assert "[run ] Build the site plausibility table" in result.stdout and "3 taxa written" in result.stdout
    assert (tmp_path / "called").read_text().count("called plausibility") == 1
    entries = dbregistry.load(str(registry)).list_entries("regional_table")
    assert [e.id for e in entries] == ["site_yukon"] and entries[0].path == str(table)
    assert entries[0].notes == "64.06,-139.43 r=60km age=14000"
    assert (tmp_path / "files" / "prepare_site_yukon.console.log").read_text(encoding="utf-8").count("taxa written") == 1
    assert (tmp_path / "files" / "yukon.launch_state" / "exit_code").read_text().strip() == "0"
    # the same script again finds the table and skips the build
    again = _run_script(script, tmp_path, registry)
    assert again.returncode == 0 and "[skip]" in again.stdout and "already present" in again.stdout
    assert (tmp_path / "called").read_text().count("called plausibility") == 1
    assert len(dbregistry.load(str(registry)).list_entries("regional_table")) == 1


def test_an_edited_site_with_the_same_name_is_built_again_and_the_old_table_is_kept(tmp_path):
    registry = tmp_path / "databases.json"
    files = tmp_path / "files"
    state = _site_state(_stand_in(tmp_path))
    launch.write_artifacts(state, str(files), now=gold.FIXED_NOW)
    script = files / "prepare_site_yukon.sh"
    assert _run_script(script, tmp_path, registry).returncode == 0
    assert (tmp_path / "called").read_text().count("called plausibility") == 1
    # same name, different place: the table is built again, the first one is set aside, the registry note is the new one
    state.site.update({"lat": -33.5, "lon": 151.2})
    launch.write_artifacts(state, str(files), now=gold.FIXED_NOW)
    again = _run_script(script, tmp_path, registry)
    assert again.returncode == 0, again.stderr
    assert "[run ] Build the site plausibility table" in again.stdout and "[skip]" not in again.stdout
    assert (tmp_path / "called").read_text().count("called plausibility") == 2
    assert (files / "yukon.regional_taxa.tsv.previous").exists()
    (entry,) = dbregistry.load(str(registry)).list_entries("regional_table")
    assert entry.notes.startswith("-33.5,151.2 ")
    # the unchanged description is then skipped
    third = _run_script(script, tmp_path, registry)
    assert "[skip]" in third.stdout and (tmp_path / "called").read_text().count("called plausibility") == 2


def test_a_table_without_a_recorded_description_is_not_trusted(tmp_path):
    registry = tmp_path / "databases.json"
    files = tmp_path / "files"
    state = _site_state(_stand_in(tmp_path))
    launch.write_artifacts(state, str(files), now=gold.FIXED_NOW)
    (files / "yukon.regional_taxa.tsv").write_text("taxon\tweight\nOld\t1.0\n", encoding="utf-8")
    assert _run_script(files / "prepare_site_yukon.sh", tmp_path, registry).returncode == 0
    assert (tmp_path / "called").read_text().count("called plausibility") == 1
    assert (files / "yukon.regional_taxa.tsv.previous").read_text().count("Old") == 1


def test_the_fingerprint_follows_the_flags():
    a = launch.emit.build_invocation(_site_state("/py"), folder="/f").steps[0]
    state_b = _site_state("/py")
    state_b.site["age_years"] = 9000.0
    b = launch.emit.build_invocation(state_b, folder="/f").steps[0]
    assert launch.site_fingerprint(a) == launch.site_fingerprint(a) != launch.site_fingerprint(b)


def test_an_empty_table_is_not_registered(tmp_path):
    state = _site_state(_stand_in(tmp_path, rows=0))
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    registry = tmp_path / "databases.json"
    result = _run_script(tmp_path / "files" / "prepare_site_yukon.sh", tmp_path, registry)
    assert result.returncode == 0, result.stderr
    assert "holds no taxa" in result.stdout + result.stderr
    assert not registry.exists() or dbregistry.load(str(registry)).list_entries("regional_table") == []


def test_a_failed_build_stops_and_registers_nothing(tmp_path):
    python = tmp_path / "py"
    python.write_text("#!/bin/sh\necho boom >&2\nexit 3\n", encoding="utf-8")
    python.chmod(0o755)
    state = _site_state(str(python))
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    registry = tmp_path / "databases.json"
    result = _run_script(tmp_path / "files" / "prepare_site_yukon.sh", tmp_path, registry)
    assert result.returncode != 0 and "[FAIL] Build the site plausibility table" in result.stdout + result.stderr
    assert not registry.exists()


def test_a_registry_failure_does_not_fail_the_build(tmp_path):
    state = _site_state(_stand_in(tmp_path))
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    blocked = tmp_path / "blocked"
    blocked.write_text("not a folder")
    result = _run_script(tmp_path / "files" / "prepare_site_yukon.sh", tmp_path, blocked / "databases.json")
    assert result.returncode == 0
    assert "registry was not updated" in result.stdout + result.stderr


def test_registering_a_regional_table_in_process(tmp_path):
    table = tmp_path / "s.regional_taxa.tsv"
    table.write_text("taxon\tweight\nX\t1.0\n", encoding="utf-8")
    registry = tmp_path / "databases.json"
    entry = dbregistry.register(str(table), "regional_table", entry_id="site_s", notes="1,2 r=60km age=0",
                                registry_file=str(registry))
    assert entry.kind == "regional_table" and entry.id == "site_s"
    again = dbregistry.load(str(registry)).list_entries("regional_table")
    assert [e.id for e in again] == ["site_s"]


# ----------------------------------------------------------------------------------- console line

@pytest.mark.parametrize("line,count", [("[fillet plausibility] 12 taxa written → /o/t.tsv", 12),
                                        ("[fillet plausibility] 0 taxa written → /o/t.tsv", 0)])
def test_done_line_is_recognised(line, count):
    event = parse_line(line)
    assert event is not None and event.kind == "prepare_done" and event.total == count


def test_other_plausibility_lines_are_not_events():
    assert parse_line("[fillet plausibility] Pass to classify with:") is None
    assert parse_line("  fillet classify --regional-taxa /o/t.tsv --regional-prior-weight 1.0 ...") is None


def test_progress_finishes_on_the_done_line():
    progress = RunProgress()
    progress.feed("[run ] Build the site plausibility table")
    assert progress.fraction != 1.0
    event = progress.feed("[fillet plausibility] 7 taxa written → /o/t.tsv")
    assert event.kind == "prepare_done" and progress.fraction == 1.0 and "7 taxa" in progress.label
