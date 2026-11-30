"""Qt-free logic of the Databases page's registry list: rows, proposals, skew, selection, provenance round trip."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from fillet import dbregistry as R
from fillet.wizard import dbchoice, launch, profile, provenance
from fillet.wizard.state import WizardState

import wizard_golden_support as gold
from dbregistry_support import make_kraken, make_last, make_nt, make_taxonomy


@pytest.fixture
def registry(tmp_path, monkeypatch):
    """A registry with the Final v1 layout (taxonomy 2026-06-11, NT 2026-06-11 and 2026-07-20, Kraken built from NT 07-20)."""
    monkeypatch.setenv(R.ENV_VAR, str(tmp_path / "cfg" / "databases.json"))
    root = tmp_path / "dbs"
    tax = make_taxonomy(root, "2026-06-11", dump_date="2026-06-12")
    make_nt(root, "2026-06-11")
    make_nt(root, "2026-07-20", manifest_date="2026-07-20")
    make_kraken(root, "KrakenUniq-RefKingKeep_NT2026-07-20", "2026-07-20", tax)
    make_last(root)
    R.register_scan(R.scan([str(root)]))
    return R.load()


def test_registry_view_rows_have_badges(registry):
    rows = {r.id: r for r in dbchoice.registry_view(registry)}
    assert rows["nt-2026-07-20"].badge == "snapshot 2026-07-20 (manifest)"
    assert rows["nt-2026-06-11"].badge == "snapshot 2026-06-11 (from folder name)"
    assert rows["tax-2026-06-11"].badge == "file date 2026-06-12 (folder 2026-06-11)"
    assert rows["kraken-NT2026-07-20"].badge == "built from NT 2026-07-20, taxonomy 2026-06-12 (manifest); built 2026-09-09"
    assert all(r.exists for r in rows.values())
    assert rows["kraken-NT2026-07-20"].skew_note.startswith("date skew recorded")
    assert [r.kind for r in dbchoice.registry_view(registry)][:2] == ["nt_blast", "nt_blast"]
    assert [r.id for r in dbchoice.registry_view(registry, kind="kraken")] == ["kraken-NT2026-07-20"]


def test_registry_view_flags_a_vanished_path(registry):
    entry = registry.find("tax-2026-06-11")
    entry.path = entry.path + "_gone"
    assert not {r.id: r for r in dbchoice.registry_view(registry)}["tax-2026-06-11"].exists


def test_propose_puts_the_recorded_v1_set_first_as_info(registry):
    combos = dbchoice.propose(registry)
    first = combos[0]
    assert first.skew.level in ("none", "info")
    v1 = next(c for c in combos if c.kraken)
    assert (v1.nt.id, v1.taxonomy.id, v1.kraken.id) == ("nt-2026-07-20", "tax-2026-06-11", "kraken-NT2026-07-20")
    assert v1.skew.level == "info"
    assert [c.to_dict()["label"] for c in combos if c.kraken] == ["NT 2026-07-20, taxonomy 2026-06-12, Kraken kraken-NT2026-07-20"]


def test_skew_assessment_by_ids(registry):
    assert dbchoice.skew_assessment(registry, "nt-2026-06-11", "tax-2026-06-11").level == "none"
    assert dbchoice.skew_assessment(registry, "nt-2026-07-20", "tax-2026-06-11").level == "warning"
    assert dbchoice.skew_assessment(registry, "nt-2026-07-20", "tax-2026-06-11", "kraken-NT2026-07-20").level == "info"
    assert dbchoice.skew_assessment(registry, None, None, None).level == "none"


def test_select_sets_fields_and_provenance(registry):
    sel = dbchoice.select(registry, nt="nt-2026-07-20", taxonomy="tax-2026-06-11", kraken="kraken-NT2026-07-20",
                          last="last-mydb")
    paths = {e.id: e.path for e in registry.entries}
    assert sel.fields == {"blast-db-dir": paths["nt-2026-07-20"], "nodes": paths["tax-2026-06-11"] + "/nodes.dmp",
                          "names": paths["tax-2026-06-11"] + "/names.dmp", "kraken-db": paths["kraken-NT2026-07-20"],
                          "last-db-prefix": paths["last-mydb"]}
    assert sel.problems == []
    prov = sel.provenance
    assert prov["nt_id"] == "nt-2026-07-20" and prov["nt_snapshot_date"] == "2026-07-20"
    assert prov["taxonomy_id"] == "tax-2026-06-11" and prov["taxonomy_date"] == "2026-06-12"
    assert prov["kraken_id"] == "kraken-NT2026-07-20" and prov["kraken_nt_snapshot_date"] == "2026-07-20"
    assert prov["kraken_taxonomy_date"] == "2026-06-12" and prov["kraken_build_id"].startswith("FILLET-KRAKEN-")
    assert prov["skew_level"] == "info" and "recorded in the Kraken build manifest" in prov["skew"]


def test_select_reports_problems_without_failing(registry):
    sel = dbchoice.select(registry, nt="nope", taxonomy="nt-2026-07-20")
    assert len(sel.problems) == 2 and sel.fields == {} and sel.provenance == {}
    gone = registry.find("nt-2026-07-20")
    gone.path += "_gone"
    sel = dbchoice.select(registry, nt="nt-2026-07-20")
    assert sel.fields["blast-db-dir"] == gone.path and "no longer exists" in sel.problems[0]


def test_unrecorded_skew_selection_is_a_warning_in_the_block(registry):
    sel = dbchoice.select(registry, nt="nt-2026-07-20", taxonomy="tax-2026-06-11")
    assert sel.skew.level == "warning" and sel.provenance["skew_level"] == "warning"


def _chosen_state(registry, name="chosen") -> WizardState:
    state = gold.batch_minimal()
    state.name = name
    state.options.clear()
    skipped = dbchoice.apply_selection(state, dbchoice.select(
        registry, nt="nt-2026-07-20", taxonomy="tax-2026-06-11", kraken="kraken-NT2026-07-20", last="last-mydb"))
    assert skipped == ["last-db-prefix"]                      # does not apply to a batch run
    return state


def test_apply_selection_fills_the_state(registry):
    state = _chosen_state(registry)
    assert state.options["blast-db-dir"].endswith("blastdb/2026-07-20") and state.options["nodes"].endswith("/nodes.dmp")
    assert state.provenance["db_choice"]["kraken_id"] == "kraken-NT2026-07-20"
    dbchoice.clear_choice(state)
    assert "db_choice" not in state.provenance


def test_profile_round_trip_keeps_ids_and_dates(registry, tmp_path):
    state = _chosen_state(registry)
    path = tmp_path / "p.fillet_run.toml"
    text = profile.save_profile(state, str(path), now=gold.FIXED_NOW)
    assert "[provenance]" in text and "db_choice = {" in text and 'nt_id = "nt-2026-07-20"' in text
    loaded = profile.load_profile(str(path))
    assert loaded.provenance["db_choice"] == state.provenance["db_choice"]
    again = tmp_path / "again.fillet_run.toml"
    assert profile.save_profile(loaded, str(again), now=gold.FIXED_NOW) == text


def test_artifacts_record_the_choice_in_header_and_readme(registry, tmp_path):
    state = _chosen_state(registry)
    folder = tmp_path / "files"
    launch.write_artifacts(state, str(folder), now=gold.FIXED_NOW)
    script = (folder / "launch_chosen.sh").read_text()
    readme = (folder / "chosen.README.md").read_text()
    assert "# Database choice: NT database nt-2026-07-20 (snapshot 2026-07-20)" in script
    assert "# Database choice: Taxonomy tax-2026-06-11 (dump 2026-06-12, folder 2026-06-11)" in script
    assert "# Database choice: Kraken database kraken-NT2026-07-20 (built from NT 2026-07-20, taxonomy 2026-06-12)" in script
    assert "recorded in the Kraken build manifest" in script
    assert "Chosen from the database registry: NT database nt-2026-07-20 (snapshot 2026-07-20)" in readme
    assert "Chosen from the database registry: Kraken database kraken-NT2026-07-20" in readme
    toml_text = (folder / "chosen.fillet_run.toml").read_text()
    assert "nt_snapshot_date" in toml_text and "2026-07-20" in toml_text


def test_state_without_a_choice_gets_no_extra_lines(tmp_path):
    state = gold.batch_minimal()
    folder = tmp_path / "files"
    launch.write_artifacts(state, str(folder), now=gold.FIXED_NOW)
    assert "Database choice" not in (folder / "launch_minimal.sh").read_text()
    assert provenance.db_choice_lines(None) == [] and provenance.db_choice_lines({}) == []


def test_prepare_script_refreshes_the_registry_failure_tolerantly(tmp_path):
    state = gold.prepare_databases()
    text = launch.build_prepare_script(state)
    assert '"${PYTHON}" -m fillet.cli db scan "${TAX_DIR}" "${NT_DIR}" "${KRAKEN_DIR}" --register' in text
    assert "|| echo \"Note: the database registry was not updated" in text
    # the line sits inside the success-only follow-up block
    assert text.index('if [ "${rc}" -eq 0 ]; then\n      echo "Databases are ready') < text.index("db scan")
    check = subprocess.run(["bash", "-n", "/dev/stdin"], input=text, capture_output=True, text=True)
    assert check.returncode == 0, check.stderr


def test_wizard_dbchoice_imports_no_qt():
    code = "import sys; import fillet.wizard.dbchoice; sys.exit(1 if any(m.startswith(('PyQt', 'PySide')) for m in sys.modules) else 0)"
    env = dict(os.environ)
    assert subprocess.run([sys.executable, "-c", code], env=env).returncode == 0
