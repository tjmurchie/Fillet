"""Stage 1c, Qt-free: the simulation metadata form (fields, file format read back by the engine's own loader, the companion record, the
checks) and the gargammel / ART command parser, plus the blind grade-later command carrying --simulation-metadata."""
from __future__ import annotations

import json
import os

import pytest

from fillet import simulation as sim
from fillet.wizard import simgrade as sg
from fillet.wizard import simmeta as sm
from fillet.wizard.state import WizardState

GARGAMMEL = ("gargammel -c 3 -n 1000000 --comp 0.2,0,0.8 --loc 4.1 --scale 0.35 --minsize 30 --maxsize 150 -rl 75 -ss HS25 "
             "-damage 0.03,0.4,0.01,0.3 -o sim/nz_lib1 data/")
GARGAMMEL_MULTILINE = "gargammel \\\n  -n 5000 -l 55 \\\n  -rl 60 -damage 0.03,0.4,0.01,0.3 \\\n  -o out data\n"
ART = "art_illumina -ss HS25 -i genomes.fa -p -l 100 -f 20 -m 80 -s 20 -rs 42 -o reads_ -na"
UNKNOWN_FLAGS = "gargammel -n 100 -l 50 --frobnicate yes -x -rl abc -damage 0.1,0.2 --misince model.txt -o out"


# ------------------------------------------------------------------------------------------------ the form and the file

def test_fields_cover_the_thirteen_engine_keys_and_nothing_is_duplicated():
    assert set(sim.SIMULATION_METADATA_FIELDS) <= set(sm.FIELD_KEYS)
    assert len(sm.FIELD_KEYS) == len(set(sm.FIELD_KEYS))
    assert set(sm.engine_keys()) == set(sim.SIMULATION_METADATA_FIELDS)
    assert {f.group for f in sm.FIELDS} <= {g for g, _t in sm.GROUPS}


def test_metadata_text_is_read_back_by_the_engine_loader(tmp_path):
    form = {"sim_tool": "gargammel", "read_length": "75", "damage_nick": "0.03", "frag_length_dist": "lognormal",
            "notes": "tab\there\nand a break", "coverage": "  3  ", "unknown_key": "dropped"}
    path = tmp_path / "meta.tsv"
    path.write_text(sm.metadata_text(form))
    back = sim.parse_simulation_metadata_file(str(path))
    assert back == {"sim_tool": "gargammel", "read_length": "75", "damage_nick": "0.03", "frag_length_dist": "lognormal",
                    "coverage": "3", "notes": "tab here and a break"}
    assert "unknown_key" not in back


def test_metadata_rows_follow_the_field_order_and_skip_empties():
    rows = sm.metadata_rows({"notes": "x", "sim_tool": "ART", "read_length": ""})
    assert rows == [("sim_tool", "ART"), ("notes", "x")]
    assert sm.is_empty({"sim_tool": "  "}) and not sm.is_empty({"sim_tool": "ART"})


def test_write_files_writes_metadata_and_json_record(tmp_path):
    form = {"sim_tool": "gargammel", "read_length": "75"}
    res = sm.parse_command(GARGAMMEL)
    out = sm.write_files(form, str(tmp_path), "NZ run", command=GARGAMMEL, report=res)
    assert os.path.basename(out["metadata"]) == "NZ_run_simulation_metadata.tsv"
    assert sim.parse_simulation_metadata_file(out["metadata"])["read_length"] == "75"
    rec = json.loads(open(out["record"], encoding="utf-8").read())
    assert rec["form"] == form and rec["pasted_command"] == GARGAMMEL and rec["parser"]["tool"] == "gargammel"
    assert rec["parser"]["filled"]["read_length"] == "75"
    assert sm.write_files({}, str(tmp_path), "x") == {"metadata": "", "record": ""}


def test_write_into_a_missing_folder_raises_the_table_error(tmp_path):
    from fillet.wizard.simtable import SimTableError
    with pytest.raises(SimTableError):
        sm.write_files({"sim_tool": "ART"}, str(tmp_path / "nope"), "x")


def test_state_round_trip_helpers():
    table = {"folder": "/f", "taxa": {"001": {"scientific_name": "x"}}}
    sm.add_to_state(table, {"sim_tool": "ART", "bogus": "z"}, command=" art_illumina -p ", metadata_file="/f/m.tsv", record_file="/f/r.json")
    assert table["design"] == {"sim_tool": "ART"} and table["command"] == "art_illumina -p"
    assert sm.form_from_state(table) == {"sim_tool": "ART"} and sm.command_from_state(table) == "art_illumina -p"
    assert table["metadata_file"] == "/f/m.tsv"
    sm.add_to_state(table, {})
    assert "design" not in table and "metadata_file" not in table and "taxa" in table


def test_problems_are_soft_warnings():
    probs = {p.key: p.text for p in sm.problems({"read_length": "abc", "damage_nick": "1.5", "frag_length_min": "200", "frag_length_max": "100",
                                                   "damage_model": "none", "damage_ssdeam": "0.3", "sim_age_bp": "12000"})}
    assert "read_length" in probs and "damage_nick" in probs and "frag_length_max" in probs and "damage_model" in probs
    assert "sim_age_bp" not in probs
    assert all(p.severity == "warning" for p in sm.problems({"read_length": "abc"}))
    assert sm.problems({"read_length": "75", "damage_nick": "0.03"}) == []


# ------------------------------------------------------------------------------------------------ the parser

def test_gargammel_with_deamsim_options():
    res = sm.parse_command(GARGAMMEL)
    assert res.tool == "gargammel"
    f = res.filled
    assert f["sim_tool"] == "gargammel" and f["coverage"] == "3" and f["total_reads"] == "1000000 fragments (-n)"
    assert f["composition"] == "--comp 0.2,0,0.8"          # kept as given, never interpreted
    assert (f["frag_length_loc"], f["frag_length_scale"], f["frag_length_min"], f["frag_length_max"]) == ("4.1", "0.35", "30", "150")
    assert f["frag_length_dist"] == "lognormal" and "frag_length_fixed" not in f
    assert f["read_length"] == "75" and f["error_profile"] == "HS25"
    assert (f["damage_nick"], f["damage_lambda"], f["damage_dsdeam"], f["damage_ssdeam"]) == ("0.03", "0.4", "0.01", "0.3")
    assert f["damage_model"] == "Briggs-Johnson"
    assert [t for t, _r in res.ignored] == ["-o sim/nz_lib1"]       # an output name is not a design value; the positional folder is silent
    assert res.sources["read_length"] == "-rl 75"


def test_gargammel_fixed_length_multiline_with_continuations():
    res = sm.parse_command(GARGAMMEL_MULTILINE)
    assert res.tool == "gargammel"
    assert res.filled["frag_length_fixed"] == "55" and res.filled["frag_length_dist"] == "fixed"
    assert res.filled["total_reads"].startswith("5000") and res.filled["read_length"] == "60"
    assert res.filled["damage_model"] == "Briggs-Johnson"


def test_art_illumina_paired():
    res = sm.parse_command(ART)
    assert res.tool == "ART"
    f = res.filled
    assert f["sim_tool"] == "ART" and f["read_layout"] == "paired" and f["read_length"] == "100" and f["coverage"] == "20"
    assert f["frag_length_mean"] == "80" and f["frag_length_sd"] == "20" and f["frag_length_dist"] == "normal"
    assert f["error_profile"] == "HS25" and f["random_seed"] == "42"
    ignored = dict(res.ignored)
    assert "-i genomes.fa" in ignored and "-o reads_" in ignored and "-na" in ignored


def test_art_without_p_is_single_end_and_l_is_the_read_length_not_a_fragment_length():
    res = sm.parse_command("art_illumina -ss MSv3 -i g.fa -l 150 -c 1000 -o r")
    assert res.filled["read_layout"] == "single" and res.filled["read_length"] == "150"
    assert "frag_length_fixed" not in res.filled and res.filled["total_reads"].startswith("1000")
    assert "per reference sequence" in res.filled["total_reads"]                       # F4: -c is per sequence, not a total
    assert "frag_length_dist" not in res.filled


def test_unknown_flags_and_bad_values_are_reported_never_guessed():
    res = sm.parse_command(UNKNOWN_FLAGS)
    assert res.tool == "gargammel"
    assert res.filled["frag_length_fixed"] == "50" and res.filled["total_reads"].startswith("100")
    assert "read_length" not in res.filled                        # -rl abc is not a number
    assert "damage_nick" not in res.filled and "damage_model" not in res.filled        # two numbers, not four
    ignored = dict(res.ignored)
    assert ignored["--frobnicate yes"] == "not a flag this form reads"
    assert ignored["-x"] == "not a flag this form reads"
    assert "number" in ignored["-rl abc"] and "four numbers" in ignored["-damage 0.1,0.2"]
    assert ignored["--misince model.txt"] == "not a flag this form reads"
    lines = "\n".join(res.report_lines())
    assert "Filled:" in lines and "Not used:" in lines and "--frobnicate yes" in lines


def test_other_program_fills_nothing():
    res = sm.parse_command("wgsim -N 1000 -1 100 -2 100 ref.fa r1.fq r2.fq")
    assert res.tool == "" and res.filled == {} and "nothing was filled" in res.messages[0]
    assert sm.parse_command("").filled == {} and sm.parse_command("   ").tool == ""


def test_pipes_wrappers_and_bad_quotes():
    res = sm.parse_command("nice -n 10 perl gargammel.pl -rl 80 -o 'a b' data > log.txt 2>&1 ; echo done")
    assert res.tool == "gargammel" and res.filled["read_length"] == "80"
    assert "-o a b" in dict(res.ignored)
    bad = sm.parse_command("gargammel -o 'unclosed")
    assert bad.filled == {} and "quotes" in bad.messages[0]
    two = sm.parse_command("gargammel -rl 50 d1 ; art_illumina -l 99 -i g.fa -o r")
    assert two.tool == "gargammel" and two.filled["read_length"] == "50" and any("only the first" in m for m in two.messages)


def test_report_says_what_was_replaced_and_apply_keeps_the_rest():
    res = sm.parse_command("gargammel -rl 60 -o x d")
    form = {"read_length": "75", "notes": "keep me"}
    lines = "\n".join(res.report_lines(form))
    assert "(was '75')" in lines
    merged = sm.apply_to_form(form, res)
    assert merged["read_length"] == "60" and merged["notes"] == "keep me" and merged["sim_tool"] == "gargammel"
    assert list(merged) == [k for k in sm.FIELD_KEYS if k in merged]


# ------------------------------------------------------------------------------------------------ the blind command

def _state(**options):
    state = WizardState(workflow="batch", name="blindrun")
    state.options["simulation"] = True
    state.options["nodes"], state.options["names"] = "/db/nodes.dmp", "/db/names.dmp"
    state.options["simulation-ground-truth-manifest"] = "/sim/m.csv"
    for k, v in options.items():
        state.options[k.replace("_", "-")] = v
    return state


def test_blind_grade_later_command_includes_the_metadata_file_when_there_is_one():
    assert "--simulation-metadata" not in sg.score_command(_state())
    text = sg.score_command(_state(simulation_metadata="/sim/my meta.tsv"))
    assert "--simulation-metadata '/sim/my meta.tsv'" in text
    assert text.index("--manifest") < text.index("--simulation-metadata")


def test_blind_run_command_drops_the_metadata_option_but_the_later_command_keeps_it():
    state = _state(simulation_metadata="/sim/m.tsv")
    state.simulation = {"grading": "blind"}
    values = {"simulation": True, "simulation-metadata": "/sim/m.tsv", "simulation-ground-truth-manifest": "/sim/m.csv", "outdir": "/o"}
    gone = sg.strip_for_blind_run(values, state)
    assert "simulation-metadata" in gone and values == {"outdir": "/o"}
    assert "--simulation-metadata /sim/m.tsv" in sg.command_file_text(state)


def test_score_simulation_really_has_the_option_the_command_uses():
    from fillet import cli
    parser = cli.build_parser() if hasattr(cli, "build_parser") else None
    if parser is None:
        pytest.skip("no build_parser")
    text = parser.format_help()
    import argparse
    sub = [a for a in parser._actions if isinstance(a, argparse._SubParsersAction)][0].choices["score-simulation"]
    assert "--simulation-metadata" in sub.format_help()
