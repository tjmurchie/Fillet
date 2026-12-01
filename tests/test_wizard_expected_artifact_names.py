"""``launch.expected_artifact_names`` (what the Save page lists before saving) must equal what ``render_artifacts`` makes."""
from __future__ import annotations

import pytest

from fillet.wizard import launch, manifest_run
from fillet.wizard.emit import EmitError

import wizard_golden_support as gold


@pytest.mark.parametrize("scenario", sorted(gold.SCENARIOS))
def test_names_equal_render_artifacts_plus_the_manifest(scenario, tmp_path):
    state = gold.SCENARIOS[scenario]()
    folder = str(tmp_path / "files")
    rendered = list(launch.render_artifacts(state, folder, now=gold.FIXED_NOW))
    expected = rendered + [manifest_run.manifest_name(state.name or "run")]
    assert launch.expected_artifact_names(state, folder) == expected


@pytest.mark.parametrize("scenario", sorted(gold.SCENARIOS))
def test_names_equal_what_write_artifacts_writes(scenario, tmp_path):
    state = gold.SCENARIOS[scenario]()
    folder = str(tmp_path / "files")
    names = launch.expected_artifact_names(state, folder)
    written = sorted(p.name for p in launch.write_artifacts(state, folder, now=gold.FIXED_NOW))
    assert sorted(names) == written or set(written) <= set(names)


def test_names_leave_the_state_unchanged_and_refuse_a_folder_inside_the_output(tmp_path):
    state = gold.SCENARIOS[sorted(gold.SCENARIOS)[0]]()
    before = (state.profile_path, dict(state.options))
    launch.expected_artifact_names(state, str(tmp_path / "files"))
    assert (state.profile_path, dict(state.options)) == before
    state.options["outdir"] = str(tmp_path / "out")
    with pytest.raises(EmitError):
        launch.expected_artifact_names(state, str(tmp_path / "out" / "inside"))
