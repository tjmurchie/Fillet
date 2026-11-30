"""`fillet wizard --text`: scripted sessions produce the same profiles and files as the window would."""
from __future__ import annotations

import io
import os
from pathlib import Path
from typing import List, Sequence

import pytest

import wizard_golden_support as gold
import wizard_validate_support as S
from fillet.wizard import preflight, text_wizard
from fillet.wizard.emit import build_invocation, shell_command_text
from fillet.wizard.profile import load_profile
from fillet.wizard.text_wizard import describe, parse_answer, run_text_wizard

ROOT = gold.ROOT
ENTER = ""


@pytest.fixture(autouse=True)
def stand_ins(monkeypatch):
    monkeypatch.setattr(preflight, "which", S.fake_which)
    monkeypatch.setattr(preflight, "free_gb", lambda path: 5000.0)
    monkeypatch.setattr(preflight, "host_facts", lambda: S.quiet_host())
    preflight.clear_cache()
    yield
    preflight.clear_cache()


def session(answers: Sequence[str], folder: Path, profile: str = None, **kw):
    """Run the text wizard with *answers* on stdin; returns (exit code, transcript)."""
    out = io.StringIO()
    stdin = io.StringIO("".join(a + "\n" for a in answers))
    code = run_text_wizard(profile, stdin=stdin, out=out, folder=str(folder), now=gold.FIXED_NOW, **kw)
    return code, out.getvalue()


def batch_answers(*, name="minimal", sim="no", plaus="1", keys=None, outdir=ROOT + "/minimal/out", threads=ENTER,
                  method="foreground") -> List[str]:
    """Every answer of a batch session, in the order the questions are asked (Enter = recommended)."""
    keys = keys or {}
    return [
        "1", name, ENTER,
        ROOT + "/minimal/batch_metadata.tsv", sim,
        ROOT + "/tax/nodes.dmp", ROOT + "/tax/names.dmp", ROOT + "/nt", ROOT + "/kraken",
        plaus, ENTER,
        keys.get("ref-mode", ENTER),
        keys.get("min-kraken-unique-kmers", ENTER), keys.get("min-kraken-reads", ENTER),
        keys.get("damage-mode", ENTER),
        keys.get("min-composite-authenticity", ENTER), keys.get("composite-version", ENTER), keys.get("min-direct-reads", ENTER),
        keys.get("shared-db", ENTER), keys.get("mode", ENTER),
        outdir, threads, method,
    ]


def loaded(folder: Path, name="minimal"):
    return load_profile(str(folder / ("%s.fillet_run.toml" % name)))


# ------------------------------------------------------------------------------ the batch flow

def test_recommended_answers_reproduce_the_minimal_batch_profile(tmp_path):
    folder = tmp_path / "out"
    code, transcript = session(batch_answers() + [str(folder)], folder)
    assert code == 1            # the made-up paths do not exist, so the checks report errors, but the files are written
    state = loaded(folder)
    expected = gold.batch_minimal()
    assert state.workflow == "batch" and state.name == "minimal"
    assert state.options == expected.options
    assert state.launch["method"] == "foreground"
    assert "Saved, but" in transcript and "fillet run --profile" not in transcript.split("Saved, but")[0]


def test_golden_profile_and_command(tmp_path):
    folder = tmp_path / "out"
    session(batch_answers() + [str(folder)], folder)
    profile = (folder / "minimal.fillet_run.toml").read_text(encoding="utf-8")
    gold.check_golden("text_batch", "profile.toml", gold.normalise(profile, str(folder)))
    state = loaded(folder)
    command = shell_command_text(build_invocation(state, folder=str(folder)), python="python")
    gold.check_golden("text_batch", "command.txt", gold.normalise(command, str(folder)) + "\n")


def test_files_written_are_the_same_set_the_window_writes(tmp_path):
    folder = tmp_path / "out"
    session(batch_answers() + [str(folder)], folder)
    assert sorted(p.name for p in folder.iterdir()) == ["launch_minimal.sh", "minimal.README.md", "minimal.fillet_run.manifest.json", "minimal.fillet_run.toml"]
    script = folder / "launch_minimal.sh"
    assert os.access(script, os.X_OK)


def test_transcript_shows_the_checks_the_written_files_and_the_command(tmp_path):
    folder = tmp_path / "out"
    _code, text = session(batch_answers() + [str(folder)], folder)
    for marker in ("== Checks ==", "== Written ==", "The command:", "-m fillet.cli batch", "DB_NODES_MISSING"):
        assert marker in text, marker
    assert "[1 of 10]" in text and "[10 of 10]" in text


def test_a_valid_session_ends_with_the_check_command_and_exit_zero(tmp_path):
    world = S.build_world(tmp_path / "w")
    folder = tmp_path / "profiles"
    answers = ["1", "good", ENTER, str(world.sheet), "no", str(world.nodes), str(world.nt), str(world.kraken), "1"] \
        + [ENTER] * 10 + [str(world.outdir), ENTER, "foreground", str(folder)]
    code, text = session(answers, folder)
    assert code == 0, text
    assert "names.dmp found next to nodes.dmp" in text
    assert "Check again at any time with: fillet run --profile" in text
    assert "0 error(s)" in text


# ------------------------------------------------------------------------------ answers matter

def test_changed_key_decisions_land_in_the_profile_and_the_command(tmp_path):
    folder = tmp_path / "out"
    keys = {"min-kraken-unique-kmers": "75", "min-composite-authenticity": "0.3", "damage-mode": "ancient", "mode": "animal-mito",
            "shared-db": "no", "ref-mode": "organelles-only"}
    session(batch_answers(keys=keys) + [str(folder)], folder)
    state = loaded(folder)
    assert state.options["min-kraken-unique-kmers"] == 75
    assert state.options["min-composite-authenticity"] == 0.3
    assert state.options["damage-mode"] == "ancient" and state.options["mode"] == "animal-mito"
    assert state.options["shared-db"] is False and state.options["ref-mode"] == "organelles-only"
    command = shell_command_text(build_invocation(state, folder=str(folder)))
    for flag in ("--min-kraken-unique-kmers 75", "--no-shared-db", "--ref-mode organelles-only", "--mode animal-mito"):
        assert flag in command


def test_choice_by_number_and_the_warning_it_raises(tmp_path):
    folder = tmp_path / "out"
    _code, text = session(batch_answers(keys={"ref-mode": "5"}) + [str(folder)], folder)
    assert loaded(folder).options["ref-mode"] == "organelles-prokaryotes-no-plant-mito"
    assert "OPTION_RISKY_VALUE" in text and "22.6 percent" in text


def test_an_invalid_answer_is_explained_and_asked_again(tmp_path):
    folder = tmp_path / "out"
    answers = batch_answers(keys={"min-kraken-unique-kmers": "many"})
    answers.insert(answers.index("many") + 1, "75")           # the retry
    _code, text = session(answers + [str(folder)], folder)
    assert "enter a whole number" in text
    assert loaded(folder).options["min-kraken-unique-kmers"] == 75


def test_bad_run_name_is_asked_again(tmp_path):
    folder = tmp_path / "out"
    answers = batch_answers()
    answers.insert(1, "bad name!")
    _code, text = session(answers + [str(folder)], folder)
    assert "use letters, digits" in text
    assert (folder / "minimal.fillet_run.toml").exists()


def test_plausibility_choices(tmp_path):
    folder = tmp_path / "a"
    answers = batch_answers(plaus="2")
    answers.insert(10, ROOT + "/regional.tsv")
    session(answers + [str(folder)], folder)
    state = loaded(folder)
    assert state.options["per-sample-plausibility"] is False and state.options["regional-taxa"] == ROOT + "/regional.tsv"
    folder = tmp_path / "b"
    session(batch_answers(plaus="3") + [str(folder)], folder)
    state = loaded(folder)
    assert state.options["per-sample-plausibility"] is False and "regional-taxa" not in state.options
    folder = tmp_path / "c"
    session(batch_answers(plaus="1") + [str(folder)], folder)
    assert "per-sample-plausibility" not in loaded(folder).options


def test_simulation_questions(tmp_path):
    folder = tmp_path / "out"
    answers = batch_answers(sim="yes")
    answers[5:5] = [ROOT + "/nt/nt_accession_index.tsv.gz", ROOT + "/truth.csv"]
    session(answers + [str(folder)], folder)
    state = loaded(folder)
    assert state.options["simulation"] is True
    assert state.options["simulation-nt-index"].endswith("nt_accession_index.tsv.gz")
    assert state.options["simulation-ground-truth-manifest"] == ROOT + "/truth.csv"


def test_threads_and_launch_method(tmp_path):
    folder = tmp_path / "out"
    answers = batch_answers(threads="lots", method="screen")
    answers.insert(answers.index("lots") + 1, "60%")
    _code, text = session(answers + [str(folder)], folder)
    assert "percentage" in text
    state = loaded(folder)
    assert state.options["threads"] == "60%" and state.launch["method"] == "screen"
    script = (folder / "launch_minimal.sh").read_text(encoding="utf-8")
    assert "THREAD_PERCENT=60" in script


def test_menu_accepts_a_name_and_falls_back_to_the_default(tmp_path):
    folder = tmp_path / "out"
    answers = batch_answers(method="nohup")
    session(answers + [str(folder)], folder)
    assert loaded(folder).launch["method"] == "nohup"
    folder = tmp_path / "out2"
    answers = batch_answers(method="banana")
    answers[-1:] = ["banana", "banana", "banana", "banana", "banana"]          # five bad tries, then the default
    code, text = session(answers + [str(folder)], folder)
    assert loaded(folder).launch["method"] in ("screen", "nohup")


# --------------------------------------------------------------------------- other workflows

def test_metagenome_flow(tmp_path):
    folder = tmp_path / "out"
    answers = ["2", "single", ENTER, "sampleA", "1", ROOT + "/r/A_R1.fastq.gz", ROOT + "/r/A_R2.fastq.gz", "NovaSeq6000",
               ROOT + "/tax/nodes.dmp", ROOT + "/tax/names.dmp", ROOT + "/nt", ENTER, "2"] + [ENTER] * 9 \
        + [ROOT + "/sampleA", "50%", "foreground", str(folder)]
    _code, text = session(answers, folder)
    state = loaded(folder, "single")
    assert state.workflow == "metagenome"
    assert state.options["sample-id"] == "sampleA" and state.options["fastq-r2"].endswith("A_R2.fastq.gz")
    assert state.options["platform"] == "NovaSeq6000" and state.options["threads"] == "50%"
    assert "shared-db" not in state.options        # not asked for a single sample
    assert "[8 of 10]" in text


def test_classify_flow(tmp_path):
    folder = tmp_path / "out"
    answers = ["3", "recls", ENTER, ROOT + "/a/s1.tsv " + ROOT + "/a/s2.tsv", "s1", ROOT + "/tax/nodes.dmp", ROOT + "/tax/names.dmp",
               "2"] + [ENTER] * 6 + [ROOT + "/recls", "foreground", str(folder)]
    session(answers, folder)
    state = loaded(folder, "recls")
    assert state.workflow == "classify"
    assert state.options["input"] == [ROOT + "/a/s1.tsv", ROOT + "/a/s2.tsv"]
    assert "threads" not in state.options


def test_prepare_databases_flow(tmp_path):
    folder = tmp_path / "out"
    answers = ["4", "dbs", ENTER, str(tmp_path / "db" / "tax"), str(tmp_path / "db" / "nt"), str(tmp_path / "db" / "kraken"),
               "workstation", "50%", "none", str(folder)]
    code, text = session(answers, folder)
    state = loaded(folder, "dbs")
    assert state.workflow == "prepare-databases"
    assert state.options["prepare.build-tier"] == "workstation" and state.options["prepare.threads"] == "50%"
    assert (folder / "prepare_databases_dbs.sh").exists()
    assert "update-taxonomy" in text and "build-kraken-db" in text


# -------------------------------------------------------------------- input handling and reuse

def test_end_of_input_aborts_without_writing_files(tmp_path):
    folder = tmp_path / "out"
    code, text = session(["1", "early"], folder)
    assert code == 1 and "Nothing was written" in text
    assert not folder.exists() or list(folder.iterdir()) == []


def test_end_of_input_through_the_input_builtin_writes_nothing(tmp_path, monkeypatch):
    folder = tmp_path / "out"
    answers = iter(["1", "early"])

    def fake_input(prompt=""):
        try:
            return next(answers)
        except StopIteration:
            raise EOFError

    monkeypatch.setattr("builtins.input", fake_input)
    out = io.StringIO()
    code = run_text_wizard(None, stdin=None, out=out, folder=str(folder), now=gold.FIXED_NOW)
    assert code == 1 and "Nothing was written" in out.getvalue()
    assert not folder.exists() or list(folder.iterdir()) == []


def test_the_same_session_through_the_input_builtin(tmp_path, monkeypatch):
    folder = tmp_path / "out"
    answers = iter(batch_answers() + [str(folder)])
    monkeypatch.setattr("builtins.input", lambda prompt="": next(answers))
    out = io.StringIO()
    run_text_wizard(None, stdin=None, out=out, folder=str(folder), now=gold.FIXED_NOW)
    assert loaded(folder).options == gold.batch_minimal().options


def test_opening_a_profile_keeps_its_values(tmp_path):
    folder = tmp_path / "out"
    session(batch_answers(keys={"min-kraken-unique-kmers": "75"}) + [str(folder)], folder)
    path = str(folder / "minimal.fillet_run.toml")
    folder2 = tmp_path / "again"
    answers = [ENTER] * 7 + ["1"] + [ENTER] * 10 + [ENTER, ENTER, ENTER, str(folder2)]
    code, text = session(answers, folder2, profile=path)
    assert "Opened %s" % path in text
    state = loaded(folder2)
    assert state.options["min-kraken-unique-kmers"] == 75
    assert state.options["metadata"] == ROOT + "/minimal/batch_metadata.tsv"


def test_opening_a_missing_profile_fails_cleanly(tmp_path):
    code, text = session([], tmp_path, profile=str(tmp_path / "none.fillet_run.toml"))
    assert code == 1 and "Error:" in text


def test_default_folder_is_the_output_folders_parent(tmp_path):
    outdir = tmp_path / "runs" / "out"
    out = io.StringIO()
    stdin = io.StringIO("".join(a + "\n" for a in batch_answers(outdir=str(outdir)) + [ENTER]))
    run_text_wizard(None, stdin=stdin, out=out, now=gold.FIXED_NOW)
    assert (tmp_path / "runs" / "minimal.fillet_run.toml").exists()


def test_files_are_never_written_inside_the_output_folder(tmp_path):
    outdir = tmp_path / "out"
    code, text = session(batch_answers(outdir=str(outdir)) + [str(outdir / "profiles")], outdir / "profiles")
    assert code == 1 and "Could not write the files" in text
    assert not (outdir / "profiles").exists()


# --------------------------------------------------------------------------------- text helpers

def test_describe_prefers_catalogue_text_then_argparse_help(monkeypatch):
    from fillet.wizard.catalogue import load_catalogue
    cat = load_catalogue()
    rec = cat.find("min-kraken-reads")
    assert describe(rec) == rec.summary
    monkeypatch.setattr(rec, "summary", None)
    assert describe(rec).startswith("Min reads for a taxon")
    monkeypatch.setattr(rec, "summary", "How many reads a taxon needs.")
    assert describe(rec) == "How many reads a taxon needs."
    shared = cat.find("shared-db")
    monkeypatch.setattr(shared, "summary", None)
    assert describe(shared) == text_wizard.POSITIVE_WORDING["shared-db"][1]


@pytest.mark.parametrize("option,text,ok,value", [
    ("em-iterations", "3", True, 3), ("em-iterations", "x", False, None),
    ("min-composite-authenticity", "0.25", True, 0.25), ("min-composite-authenticity", "high", False, None),
    ("shared-db", "yes", True, True), ("shared-db", "No", True, False), ("shared-db", "maybe", False, None),
    ("ref-mode", "full", True, "full"), ("ref-mode", "1", True, "full"), ("ref-mode", "9", False, None),
    ("threads", "auto", True, "auto"), ("threads", "50%", True, "50%"), ("threads", "0", False, None),
    ("input", "a.tsv, b.tsv c.tsv", True, ["a.tsv", "b.tsv", "c.tsv"]), ("input", "", False, None),
    ("sample-id", "x1", True, "x1"),
])
def test_parse_answer(option, text, ok, value):
    from fillet.wizard.catalogue import load_catalogue
    good, got = parse_answer(load_catalogue().find(option), text)
    assert good is ok
    if ok:
        assert got == value


def test_key_decision_table_names_real_options_and_ten_questions():
    from fillet.wizard.catalogue import load_catalogue
    cat = load_catalogue()
    assert [k for k, _q, _ids in text_wizard.KEY_DECISIONS] == ["K%d" % i for i in range(1, 11)]
    for _k, _q, ids in text_wizard.KEY_DECISIONS:
        for rid in ids:
            assert cat.find(rid) is not None, rid


# ------------------------------------------------------------------------------ the tutorial

def test_the_tutorial_is_printed_first_unless_skipped(tmp_path):
    first = text_wizard.tutorial_text().splitlines()[0]
    assert first.startswith("Fillet needs three databases")
    _code, shown = session([], tmp_path / "a")
    assert "== Pre-setup" in shown and first in shown and "## 1. The three databases" in shown
    assert "Tutorial" not in shown
    assert shown.index("== Pre-setup") < shown.index("What do you want to do?")
    _code, hidden = session([], tmp_path / "b", skip_tutorial=True)
    assert "== Pre-setup" not in hidden and first not in hidden


def test_the_presetup_text_names_the_three_databases_and_the_plausibility_table():
    text = text_wizard.tutorial_text()
    assert "Fillet needs three databases" in text and "ideally" not in text.split("## 1.")[0]
    head = text.split("## What you need to do")[0]
    for name in ("NCBI nt", "NCBI taxonomy", "KrakenUniq screening database", "ecological plausibility table"):
        assert name in head


def test_the_tutorial_text_has_no_markdown_bold_markers():
    text = text_wizard.tutorial_text()
    assert "**" not in text and "NCBI taxonomy." in text


def test_wizard_command_accepts_skip_tutorial():
    from fillet import cli
    parser = cli.build_parser()
    assert parser.parse_args(["wizard", "--text", "--skip-presetup"]).skip_tutorial is True
    assert parser.parse_args(["wizard", "--text", "--skip-tutorial"]).skip_tutorial is True
    assert parser.parse_args(["wizard", "--text"]).skip_tutorial is False
