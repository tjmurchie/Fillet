"""Qt-free tests of the Plausibility page logic: modes and the flags they emit, sheet coverage, input checks."""
from __future__ import annotations

import pytest

from fillet.wizard import plausmodel as pm
from fillet.wizard.emit import build_invocation
from fillet.wizard.state import WizardState


@pytest.fixture()
def state():
    return WizardState(workflow="batch", name="t")


def argv_of(state):
    inv = build_invocation(state, folder="/tmp/p7_out")
    return [tok for group in inv.groups for tok in group]


def test_default_is_per_sample_with_no_flags(state):
    assert pm.mode_of(state) == pm.MODE_PER_SAMPLE
    assert pm.mode_flags(state) == []


def test_regional_mode_emits_both_flags(state):
    pm.apply_mode(state, pm.MODE_REGIONAL)
    state.set_option("regional-taxa", "/data/regional.tsv")
    assert pm.mode_of(state) == pm.MODE_REGIONAL
    assert pm.mode_flags(state) == ["--no-per-sample-plausibility", "--regional-taxa"]
    argv = argv_of(state)
    assert argv[argv.index("--regional-taxa") + 1] == "/data/regional.tsv"


def test_regional_mode_before_a_table_is_chosen_is_remembered(state):
    pm.apply_mode(state, pm.MODE_REGIONAL)
    assert pm.mode_of(state) == pm.MODE_REGIONAL
    assert state.wizard_ui[pm.UI_KEY] == pm.MODE_REGIONAL
    assert pm.mode_flags(state) == ["--no-per-sample-plausibility"]
    pm.apply_mode(state, pm.MODE_PER_SAMPLE)
    assert pm.UI_KEY not in state.wizard_ui and pm.mode_of(state) == pm.MODE_PER_SAMPLE


def test_none_mode_drops_the_regional_table(state):
    pm.apply_mode(state, pm.MODE_REGIONAL)
    state.set_option("regional-taxa", "/data/regional.tsv")
    removed = pm.apply_mode(state, pm.MODE_NONE)
    assert removed == ["regional-taxa"]
    assert pm.mode_of(state) == pm.MODE_NONE
    assert pm.mode_flags(state) == ["--no-per-sample-plausibility"]
    assert "regional-taxa" not in state.options
    assert pm.apply_mode(state, pm.MODE_NONE) == []


def test_per_sample_keeps_a_regional_table_as_a_fallback(state):
    state.set_option("regional-taxa", "/data/regional.tsv")
    assert pm.mode_of(state) == pm.MODE_PER_SAMPLE
    pm.apply_mode(state, pm.MODE_PER_SAMPLE)
    assert state.options["regional-taxa"] == "/data/regional.tsv"


def test_unknown_mode_is_rejected(state):
    with pytest.raises(ValueError):
        pm.apply_mode(state, "everywhere")


def test_coverage_counts_and_sentence():
    cols = ["library_id", "latitude", "longitude", "AGE_YEARS_BP", "include"]
    data = [
        ["a", "50.1", "-120.2", "13000", "TRUE"],
        ["b", "50.1", "", "500", ""],
        ["c", "x", "y", "", "TRUE"],
        ["d", "10", "20", "1", "FALSE"],              # not loaded
        ["e", "-33.4", "151.2", "", ""],
    ]
    cov = pm.coverage(cols, data)
    assert cov == pm.Coverage(libraries=4, with_coordinates=2, with_age=2)
    assert pm.coverage_line(cov) == "2 of 4 libraries have coordinates; 2 have ages."
    assert pm.coverage_line(pm.Coverage(1, 1, 1)) == "1 of 1 library has coordinates; 1 has an age."
    assert "No sheet" in pm.coverage_line(None)
    assert "No sheet" in pm.coverage_line(pm.Coverage(0, 0, 0))


def test_coverage_advice():
    assert pm.coverage_advice(None, pm.MODE_PER_SAMPLE) == ""
    assert "nothing to do" in pm.coverage_advice(pm.Coverage(3, 0, 0), pm.MODE_PER_SAMPLE)
    assert "without coordinates" in pm.coverage_advice(pm.Coverage(3, 2, 2), pm.MODE_PER_SAMPLE)
    assert "without an age" in pm.coverage_advice(pm.Coverage(3, 3, 1), pm.MODE_PER_SAMPLE)
    assert pm.coverage_advice(pm.Coverage(3, 3, 3), pm.MODE_PER_SAMPLE) == ""
    assert pm.coverage_advice(pm.Coverage(3, 0, 0), pm.MODE_REGIONAL) == ""


# ----------------------------------------------------------------------------------------- inputs

def write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return str(path)


def test_good_inputs_have_no_problems(tmp_path):
    values = {
        "plausible-taxa": write(tmp_path, "p.tsv", "name\tplausible_from_ka_BP\nZea mays\t1.5\n"),
        "captive-prone": write(tmp_path, "c.tsv", "taxon\treason\nCanis lupus familiaris\tdomesticate\n"),
        "never-implausible": write(tmp_path, "n.tsv", "name\treason\nHomo sapiens\thuman\n"),
        "plausible-taxon": ["Zea mays:1.5", "Bos taurus"],
    }
    assert pm.check_inputs(values) == []
    assert pm.check_inputs({}) == []


def test_missing_empty_and_folder_inputs(tmp_path):
    empty = write(tmp_path, "empty.tsv", "")
    values = {"regional-taxa": str(tmp_path / "nope.tsv"), "fossil-table": empty, "plausible-taxa": str(tmp_path)}
    problems = {p.option_id: p.message for p in pm.check_inputs(values)}
    assert problems["regional-taxa"] == "the file does not exist"
    assert problems["fossil-table"] == "the file is empty"
    assert problems["plausible-taxa"] == "this is a folder, not a file"


def test_parse_errors_are_tied_to_their_row(tmp_path):
    values = {
        "plausible-taxa": write(tmp_path, "p.csv", "name,age\nZea mays,1\n"),
        "captive-prone": write(tmp_path, "c.tsv", "taxon\treason\nCanis lupus familiaris\t\n"),
        "plausible-taxon": ["Zea mays:-3"],
    }
    problems = {p.option_id: p.message for p in pm.check_inputs(values)}
    assert set(problems) == {"plausible-taxa", "captive-prone", "plausible-taxon"}
    assert "tab" in problems["plausible-taxa"]
    assert "no reason" in problems["captive-prone"]


def test_input_values_reads_the_state(state, tmp_path):
    assert pm.input_values(state) == {}
    state.set_option("regional-taxa", "/x/r.tsv")
    state.set_option("plausible-taxon", ["a"])
    assert pm.input_values(state) == {"regional-taxa": "/x/r.tsv", "plausible-taxon": ["a"]}
