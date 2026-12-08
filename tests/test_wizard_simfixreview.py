"""Fix-review (2026-12-02) tests for the wizard simulation feature, Qt-free: F3 (blind grading options kept out of the option
tables), F1/F2 wording and recorded command, F6 checker speed, F8 (strict failure sticks on resume)."""
from __future__ import annotations

import time

import pytest

from fillet.wizard import emit
from fillet.wizard import simgrade as sg
from fillet.wizard import simtable as st
from fillet.wizard.profile import load_profile, render_profile, save_profile
from fillet.wizard.state import WizardState

ROWS = [
    ["", "Bison bison", "5", "tissue", "NC_012346.1; NC_012347.1", "600000", "60", "on", ""],
    ["", "Bison priscus", "6", "tissue", "NC_012348.1", "400000", "40", "on", ""],
]


def sheet_of(rows=ROWS):
    sheet = st.new_table()
    for r in rows:
        sheet.rows.append(list(r))
    return sheet


def blind_state(tmp_path):
    state = WizardState(workflow="batch", name="simrun")
    state.options["simulation"] = True
    state.options["simulation-ground-truth-manifest"] = str(tmp_path / "m.csv")
    state.options["simulation-nt-index"] = str(tmp_path / "i.tsv.gz")
    state.options["simulation-min-resolution-fraction"] = 0.8
    state.options["simulation-strict"] = True
    state.options["simulation-metadata"] = str(tmp_path / "meta.tsv")
    state.simulation = sg.with_grading(st.table_to_state(sheet_of(), folder=str(tmp_path)), sg.GRADING_BLIND)
    return state


# ------------------------------------------------------------------------------------------------ F3

def test_f3_blind_profile_has_no_simulation_option_in_the_normal_tables(tmp_path):
    import tomllib
    state = blind_state(tmp_path)
    text = render_profile(state)
    raw = tomllib.loads(text)
    for table in ("inputs", "options", "outputs", "databases", "compute", "launch"):
        for key in raw.get(table, {}):
            assert not key.startswith("simulation"), (table, key)
    held = raw["simulation"]["blind_options"]
    assert held["simulation"] is True and held["simulation-strict"] is True and held["simulation-min-resolution-fraction"] == 0.8
    assert raw["simulation"]["grading"] == "blind"


def test_f3_round_trip_restores_options_and_the_run_command_is_unchanged(tmp_path):
    state = blind_state(tmp_path)
    path = str(tmp_path / "p.fillet_run.toml")
    save_profile(state, path)
    loaded = load_profile(path)
    assert sg.is_blind(loaded)
    for key in sg.GRADING_OPTIONS:
        assert loaded.options.get(key) == state.options.get(key), key
    assert "blind_options" not in loaded.simulation
    assert emit.build_invocation(loaded, folder=str(tmp_path)).argv == emit.build_invocation(state, folder=str(tmp_path)).argv
    assert not [t for t in emit.build_invocation(loaded, folder=str(tmp_path)).argv if t.startswith("--simulation")]
    assert sg.score_command(loaded) == sg.score_command(state)
    assert "blind_options" in render_profile(loaded)               # saving again keeps them where they belong


def test_f3_switching_back_to_grade_at_the_end_returns_the_options_to_the_option_tables(tmp_path):
    import tomllib
    state = blind_state(tmp_path)
    path = str(tmp_path / "p.fillet_run.toml")
    save_profile(state, path)
    loaded = load_profile(path)
    loaded.simulation = sg.with_grading(loaded.simulation, sg.GRADING_NOW)
    raw = tomllib.loads(save_profile(loaded, path))
    assert "blind_options" not in raw["simulation"] and "grading" not in raw["simulation"]
    assert raw["inputs"]["simulation"] is True and raw["inputs"]["simulation-strict"] is True


def test_f3_a_profile_saved_before_the_rule_is_cleaned_on_the_next_save(tmp_path):
    import tomllib
    state = blind_state(tmp_path)
    state.simulation = {"folder": str(tmp_path)}                  # write the OLD shape: plain options and grading = blind
    path = str(tmp_path / "old.fillet_run.toml")
    text = render_profile(state)
    old = tomllib.loads(text)
    assert old["inputs"]["simulation"] is True
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text.replace("[simulation]", '[simulation]\ngrading = "blind"'))
    loaded = load_profile(path)
    assert sg.is_blind(loaded)
    raw = tomllib.loads(save_profile(loaded, path))
    assert not [k for t in ("inputs", "options") for k in raw.get(t, {}) if k.startswith("simulation")]
    assert raw["simulation"]["blind_options"]["simulation"] is True


def test_f3_a_misspelt_grading_value_is_reported(tmp_path):
    state = blind_state(tmp_path)
    state.simulation["grading"] = "blnd"
    path = str(tmp_path / "t.fillet_run.toml")
    save_profile(state, path)
    loaded = load_profile(path)
    assert not sg.is_blind(loaded)
    assert any("blnd" in m.message for m in loaded.messages)


# ------------------------------------------------------------------------------------------------ F4 (art_illumina)

def test_f4_art_long_paired_form_is_paired_not_single():
    from fillet.wizard import simmeta as sm
    res = sm.parse_command("art_illumina -ss HS25 -i ref.fa --paired -l 150 -f 20 -m 200 -s 10")
    assert res.filled["read_layout"] == "paired" and res.filled["coverage"] == "20" and res.filled["frag_length_dist"] == "normal"
    res = sm.parse_command("art_illumina --seqSys HS25 --in ref.fa --paired --len 150 --fcov 20 --mflen 200 --sdev 10 --rndSeed 7")
    f = res.filled
    assert (f["read_layout"], f["read_length"], f["coverage"], f["frag_length_mean"], f["frag_length_sd"], f["random_seed"],
            f["error_profile"]) == ("paired", "150", "20", "200", "10", "7", "HS25")


def test_f4_art_matepair_long_form_is_not_called_single():
    from fillet.wizard import simmeta as sm
    res = sm.parse_command("art_illumina -ss HS25 -i ref.fa --matepair -l 100 -f 5 -m 2500 -s 100")
    assert "read_layout" not in res.filled and any("mate-pair" in why for _t, why in res.ignored)


def test_f4_art_layout_is_not_guessed_when_a_fragment_size_is_given_without_p():
    from fillet.wizard import simmeta as sm
    res = sm.parse_command("art_illumina -ss HS25 -i ref.fa -l 100 -f 5 -m 200 -s 10")
    assert "read_layout" not in res.filled and any("layout was left" in m for m in res.messages)
    assert sm.parse_command("art_illumina -ss HS25 -i ref.fa -l 100 -f 5").filled["read_layout"] == "single"


def test_f4_art_c_is_reads_per_reference_sequence_and_amplicon_f_is_not_coverage():
    from fillet.wizard import simmeta as sm
    res = sm.parse_command("art_illumina -ss HS25 -i ref.fa -l 100 -c 500")
    assert "per reference sequence" in res.filled["total_reads"] and "coverage" not in res.filled
    amp = sm.parse_command("art_illumina -ss HS25 -i ref.fa -amp -l 100 -f 50")
    assert "coverage" not in amp.filled and "per amplicon" in amp.filled["total_reads"]
    assert any("amplicon" in why for _t, why in amp.ignored)
    amp_c = sm.parse_command("art_illumina -ss HS25 -i ref.fa --amplicon -l 100 -c 50")
    assert "total_reads" not in amp_c.filled and any(t.startswith("-c") for t, _w in amp_c.ignored)


# ------------------------------------------------------------------------------------------------ F5 (gargammel)

def test_f5_gargammel_minsize_maxsize_and_both_dash_forms_and_seed_and_se():
    from fillet.wizard import simmeta as sm
    res = sm.parse_command("gargammel -n 1000 --minsize 30 --maxsize 150 -comp 0.2,0,0.8 --damage 0.03,0.4,0.01,0.3 --rl 75 --ss HS25 "
                           "--seed 11 -se -o out data/")
    f = res.filled
    assert (f["frag_length_min"], f["frag_length_max"], f["composition"], f["read_length"], f["error_profile"], f["random_seed"],
            f["read_layout"]) == ("30", "150", "--comp 0.2,0,0.8", "75", "HS25", "11", "single")
    assert f["damage_nick"] == "0.03" and f["damage_model"] == "Briggs-Johnson"
    assert not any(t.startswith("-se") for t, _w in res.ignored)
    again = sm.parse_command("gargammel -n 1000 -minsize 30 -maxsize 150 --comp 0.2,0,0.8 -seed 11")
    assert again.filled["frag_length_min"] == "30" and again.filled["random_seed"] == "11"


def test_f5_gargammel_m_and_capital_m_are_not_gargammel_pl_options_and_nothing_is_guessed():
    from fillet.wizard import simmeta as sm
    res = sm.parse_command("gargammel -n 1000 -m 30 -M 150 --compp 0.1 -o out data/")
    assert "frag_length_min" not in res.filled and "frag_length_max" not in res.filled
    ignored = dict(res.ignored)
    assert ignored["-m 30"] == "not a flag this form reads" and ignored["-M 150"] == "not a flag this form reads"
    assert ignored["--compp 0.1"] == "not a flag this form reads"                     # no abbreviations, no near matches


# ------------------------------------------------------------------------------------------------ F1 / F2 wording and command

def test_f1_f2_grade_later_file_says_what_blind_protects_and_what_it_does_not(tmp_path):
    state = blind_state(tmp_path)
    text = sg.command_file_text(state)
    assert "does not read or apply the truth" in text and "not an input of the run" in text
    assert "read names carry the accession" in text and "stored in the run's tables and .fillet files" in text
    assert "INTO the library's .fillet file" in text
    assert "approximate" in text.splitlines()[0] and "not comparable with grading at the end of the run" in text
    assert "nothing in its output says" not in text and "does not change the run's own files" not in text


def test_f1_query_fasta_is_a_placeholder_only_when_reads_files_were_named(tmp_path):
    from fillet.cli import build_parser
    state = blind_state(tmp_path)
    assert "--query-fasta" not in sg.score_argv(state)
    state.simulation = sg.with_reads(state.simulation, {"libA": "/data/raw_A.fastq.gz", "libB": "/data/raw_B.fastq.gz"})
    argv = sg.score_argv(state)
    assert argv[argv.index("--query-fasta") + 1] == sg.QUERY_PLACEHOLDER                # never the raw simulator file
    assert "/data/raw_A.fastq.gz" not in argv
    ns = build_parser().parse_args(argv[1:])
    assert ns.input == sg.INPUT_PLACEHOLDER and sg.QUERY_PLACEHOLDER in sg.score_command(state)
    text = sg.command_file_text(state)
    assert "POST-dedup" in text and "libA: /data/raw_A.fastq.gz" in text
    # the reads files survive a profile round trip
    path = str(tmp_path / "r.fillet_run.toml")
    save_profile(state, path)
    assert sg.reads_of(load_profile(path).simulation) == [("libA", "/data/raw_A.fastq.gz"), ("libB", "/data/raw_B.fastq.gz")]


# ------------------------------------------------------------------------------------------------ F6 (checker speed)

def test_f6_checker_is_linear_in_the_table_size():
    n = 50000
    rows = [["", "Taxon %d" % i, str(1000 + i), "", "NC_%06d.1" % i, "", "", "", ""] for i in range(n)]
    sheet = sheet_of(rows)
    t0 = time.perf_counter()
    by_lib = sg._rows_by_library(sheet)
    keys = sg.listed_accession_keys(sheet)
    elapsed = time.perf_counter() - t0
    assert len(by_lib[""]) == n and len(keys) == n
    assert elapsed < 5.0, "50k rows took %.1f s (it was 30 s when quadratic)" % elapsed


def test_f6_one_listing_serves_every_reads_file_preview(tmp_path):
    import gzip
    sheet = sheet_of(ROWS)
    listed = sg.listed_accession_keys(sheet)
    path = tmp_path / "r.fq.gz"
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        for i in range(10):
            fh.write("@NC_012346.1:+:%d:%d:f%d/1\nACGT\n+\nIIII\n" % (i, i + 4, i))
    a = sg.preview_read_names(str(path), sheet, listed=listed)
    b = sg.preview_read_names(str(path), sheet)
    assert (a.n_reads, a.n_in_table) == (b.n_reads, b.n_in_table) == (10, 10)


# ------------------------------------------------------------------------------------------------ F7 (pasted tables)

def test_f7_a_quoted_cell_with_a_line_break_stays_one_cell():
    text = 'scientific_name,taxid,accessions,notes\n"Bison bison",5,NC_012346.1,"line one\nline two"\n"Bison priscus",6,NC_012348.1,plain\n'
    sheet, _notes = st.parse_text(text)
    rows = st.content_rows(sheet)
    assert len(rows) == 2
    notes_col = st.column_of(sheet.columns, "notes")
    assert sheet.rows[rows[0]][notes_col] == "line one\nline two"
    assert sheet.rows[rows[1]][notes_col] == "plain"


def test_f7_semicolon_separated_csv_is_detected_and_accession_lists_survive():
    text = "scientific_name;taxid;accessions;read_pairs\nBison bison;5;NC_012346.1, NC_012347.1;1000\nBison priscus;6;NC_012348.1;500\n"
    sheet, _ = st.parse_text(text)
    c = {n: st.column_of(sheet.columns, n) for n in ("scientific_name", "taxid", "accessions", "read_pairs")}
    row = sheet.rows[st.content_rows(sheet)[0]]
    assert (row[c["scientific_name"]], row[c["taxid"]], row[c["read_pairs"]]) == ("Bison bison", "5", "1000")
    assert "NC_012346.1" in row[c["accessions"]] and "NC_012347.1" in row[c["accessions"]]


def test_f7_a_comma_file_with_semicolon_accession_lists_is_still_comma_separated():
    text = "scientific_name,taxid,accessions\nBison bison,5,NC_012346.1; NC_012347.1\nBison priscus,6,NC_012348.1\n"
    sheet, _ = st.parse_text(text)
    row = sheet.rows[st.content_rows(sheet)[0]]
    assert row[st.column_of(sheet.columns, "scientific_name")] == "Bison bison"
    assert row[st.column_of(sheet.columns, "accessions")] == "NC_012346.1; NC_012347.1"
    tabs, _ = st.parse_text("scientific_name\ttaxid\taccessions\nBison bison\t5\tNC_012346.1; NC_012347.1\n")
    assert tabs.rows[st.content_rows(tabs)[0]][st.column_of(tabs.columns, "taxid")] == "5"


# ------------------------------------------------------------------------------------------------ F10 / F11

def test_f10_check_names_the_index_it_used_and_warns_when_the_run_uses_another(tmp_path):
    import gzip
    index = tmp_path / "nt_accession_index.tsv.gz"
    with gzip.open(index, "wt", encoding="utf-8") as fh:
        fh.write("NC_012346.1\t5\t1000\ttitle\n")
    sheet = sheet_of(ROWS[:1])
    result = sg.check_truth(sheet, str(index), None, run_index=str(index))
    text = "\n".join(result.summary_lines())
    assert "NT accession index used: %s" % index in text and "different NT index" not in text
    other = sg.check_truth(sheet, str(index), None, run_index=str(tmp_path / "other.tsv.gz"))
    assert any(role == sg.ROLE_WARN and "different NT index" in t for role, t in other.summary_items())
    unused = sg.check_truth(sheet, None, None, run_index="", unused_index=str(index))
    assert any("not set for grading" in t and role == sg.ROLE_WARN for role, t in unused.summary_items())
    assert not unused.used_index


def test_f11_warning_and_error_lines_have_their_own_prefix_besides_colour():
    assert sg.mark(sg.ROLE_WARN, "Unresolved: X") == "! Unresolved: X"
    assert sg.mark(sg.ROLE_ERROR, "! Unresolved: X") == "x Unresolved: X"
    assert sg.mark(sg.ROLE_ERROR, "x Unresolved: X") == "x Unresolved: X"
    assert sg.mark(sg.ROLE_OK, "OK lib: fine") == "OK lib: fine" and sg.mark(sg.ROLE_DIM, "a note") == "a note"
    result = sg.TruthCheck(libraries=[sg.LibraryResolution("", 2, 1, {"NC_9.1": "not found"})], used_index=False)
    warn = result.summary_items(strict=False)
    strict = result.summary_items(strict=True)
    assert warn[0][1].startswith("! ") and strict[0][1].startswith("x ")           # strict turns the warning into an error: the sign changes too
    assert sg.TruthCheck(error="boom").summary_items()[0][1].startswith("x Could not check")


# ------------------------------------------------------------------------------------------------ F8 (strict failure on resume)

def _resume_run(tmp_path, progress, use_shared_db):
    import json
    from fillet import batch
    outdir = tmp_path / "out"
    outdir.mkdir(exist_ok=True)
    (outdir / "batch_progress.json").write_text(json.dumps(progress), encoding="utf-8")
    samples = [{"library_id": lib} for lib in progress]
    return batch.run_pipeline(samples, outdir=str(outdir), nodes_path=str(tmp_path / "nodes.dmp"), kraken_db=str(tmp_path),
                              blast_db_dir=str(tmp_path), resume=True, use_shared_db=use_shared_db, verbose=False)


def test_f8_a_library_that_failed_strict_scoring_is_still_reported_when_the_run_is_resumed(tmp_path):
    # per-library mode (--no-shared-db); the shared-DB mode stops with "No taxids found" when every library is already complete
    # (pre-existing), so its resume branch is only covered by the shared helper
    progress = {"libA": {"status": "complete", "simulation_strict_failure": "2 accession(s) unresolved"},
                "libB": {"status": "complete"}}
    out = _resume_run(tmp_path, progress, False)
    assert out["simulation_strict_failures"] == {"libA": "2 accession(s) unresolved"}


def test_f8_without_a_recorded_failure_a_resumed_run_has_none(tmp_path):
    out = _resume_run(tmp_path, {"libA": {"status": "complete"}, "libB": {"status": "complete"}}, False)
    assert out["simulation_strict_failures"] == {}


def test_f8_the_failure_is_written_to_the_run_state_when_a_library_completes(tmp_path):
    from fillet import batch
    progress = batch.BatchProgress(tmp_path / "p.json")
    progress.set_status("libA", "complete", simulation_strict_failure="boom" or None)
    again = batch.BatchProgress(tmp_path / "p.json")
    into = {}
    batch._remember_resumed_strict_failure(again, "libA", into)
    batch._remember_resumed_strict_failure(again, "libB", into)
    assert into == {"libA": "boom"}
    again.set_status("libA", "complete", simulation_strict_failure=None)              # re-scored cleanly: the failure is cleared
    into = {}
    batch._remember_resumed_strict_failure(batch.BatchProgress(tmp_path / "p.json"), "libA", into)
    assert into == {}


def test_f8_cmd_batch_exits_non_zero_when_the_pipeline_reports_a_resumed_strict_failure(tmp_path):
    import fillet.cli as cli
    from unittest.mock import patch
    from fillet.cli import build_parser
    meta = tmp_path / "m.tsv"
    meta.write_text("library_id\n")
    args = build_parser().parse_args([
        "batch", "--metadata", str(meta), "--outdir", str(tmp_path / "o"), "--nodes", str(tmp_path / "n"),
        "--yes", "--blast-db-dir", str(tmp_path), "--kraken-db", str(tmp_path), "--resume"])
    with patch("fillet.batch.run_batch_pipeline", lambda **kw: {"simulation_strict_failures": {"libA": "recorded earlier"},
                                                              "merged_group_errors": {}}):
        assert cli.cmd_batch(args) == 1

