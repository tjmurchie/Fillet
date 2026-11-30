"""Qt-free: the database lines of the Review and Save-and-launch pages do not repeat a date twice."""
from __future__ import annotations

import wizard_golden_support as gold
from fillet.wizard import reviewmodel as rm


def _state(tmp_path):
    nt = tmp_path / "blastdb" / "2026-07-20"
    nt.mkdir(parents=True)
    state = gold.batch_minimal()
    state.set_option("blast-db-dir", str(nt))
    return state


def test_dates_read_from_folders_are_listed_when_no_registry_choice_is_recorded(tmp_path):
    lines = rm.database_lines(_state(tmp_path))
    assert any(l == "NT snapshot date: 2026-07-20" for l in lines)


def test_a_date_the_registry_lines_already_show_is_not_repeated(tmp_path):
    state = _state(tmp_path)
    state.provenance["db_choice"] = {"nt_id": "nt-2026-07-20", "nt_snapshot_date": "2026-07-20"}
    lines = rm.database_lines(state)
    assert any("nt-2026-07-20" in l and "2026-07-20" in l for l in lines)
    assert not any(l.startswith("NT snapshot date:") for l in lines)


def test_a_different_folder_date_is_still_listed(tmp_path):
    state = _state(tmp_path)
    state.provenance["db_choice"] = {"nt_id": "nt-2026-05-01", "nt_snapshot_date": "2026-05-01"}
    assert any(l == "NT snapshot date: 2026-07-20" for l in rm.database_lines(state))
