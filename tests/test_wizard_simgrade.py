"""Stage 1b, Qt-free: the grading mode and the blind run's command, the grade-later command (parsed by the real parser), the NT index
status, the checker (engine preflight and index lookup with a fake taxonomy and a small gzipped index), the read-name preview and the
validation issues of the Simulation table."""
from __future__ import annotations

import gzip
import os

import pytest

from fillet import simulation as sim
from fillet.taxonomy import Taxonomy
from fillet.wizard import emit, prelaunch, reviewmodel
from fillet.wizard import simgrade as sg
from fillet.wizard import simtable as st
from fillet.wizard.profile import load_profile, render_profile, save_profile
from fillet.wizard.state import WizardState
from fillet.wizard.validate import validate

ROWS = [
    ["", "Bison bison", "5", "tissue", "NC_012346.1; NC_012347.1", "600000", "60", "on", ""],
    ["", "Bison priscus", "6", "tissue", "NC_012348.1", "400000", "40", "on", ""],
]


def table(rows=ROWS, columns=None):
    sheet = st.new_table()
    for r in rows:
        sheet.rows.append(list(r))
    return sheet


def taxonomy(tmp_path):
    path = tmp_path / "tax.tsv"
    path.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n4\t1\tgenus\tBison\n5\t4\tspecies\tBison bison\n"
                    "6\t4\tspecies\tBison priscus\n", encoding="utf-8")
    return Taxonomy.from_tsv(str(path))


def nt_index(tmp_path, mapping):
    path = tmp_path / "nt_accession_index.tsv.gz"
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        for acc, taxid in mapping.items():
            fh.write("%s\t%s\t1000\ttitle of %s\n" % (acc, taxid, acc))
    return str(path)


def sim_state(**options):
    state = WizardState(workflow="batch", name="simrun")
    state.options["simulation"] = True
    state.sim_taxa_checked = True               # the Simulation step has checked the names (the Stage 1c note is tested on its own)
    for k, v in options.items():
        state.options[k.replace("_", "-")] = v
    return state


# ------------------------------------------------------------------------------------------ grading mode

def test_grading_defaults_to_now_and_blind_round_trips_through_the_table_dict():
    assert sg.grading_of(None) == sg.GRADING_NOW and sg.grading_of({}) == sg.GRADING_NOW
    assert sg.grading_of({"grading": "blind"}) == sg.GRADING_BLIND and sg.grading_of({"grading": "BLIND "}) == sg.GRADING_BLIND
    assert sg.grading_of({"grading": "nonsense"}) == sg.GRADING_NOW
    t = sg.with_grading({"folder": "/x"}, sg.GRADING_BLIND)
    assert t == {"folder": "/x", "grading": "blind"}
    assert sg.with_grading(t, sg.GRADING_NOW) == {"folder": "/x"}                 # the default is not written


def test_blind_grading_survives_a_profile_round_trip(tmp_path):
    state = sim_state()
    state.simulation = sg.with_grading(st.table_to_state(table(), folder=str(tmp_path)), sg.GRADING_BLIND)
    path = str(tmp_path / "p.fillet_run.toml")
    text = save_profile(state, path)
    assert 'grading = "blind"' in text
    loaded = load_profile(path)
    assert sg.grading_of(loaded.simulation) == sg.GRADING_BLIND and sg.is_blind(loaded)
    assert "[simulation.taxa.001]" in render_profile(loaded)


def test_a_blind_run_is_made_without_any_grading_option_and_the_state_keeps_them(tmp_path):
    state = sim_state(simulation_ground_truth_manifest=str(tmp_path / "m.csv"), simulation_nt_index=str(tmp_path / "i.tsv.gz"),
                      simulation_min_resolution_fraction=0.8, simulation_strict=True)
    normal = emit.build_invocation(state, folder=str(tmp_path)).argv
    for flag in ("--simulation", "--simulation-ground-truth-manifest", "--simulation-nt-index", "--simulation-min-resolution-fraction",
                 "--simulation-strict"):
        assert flag in normal
    state.simulation = {"grading": "blind"}
    blind = emit.build_invocation(state, folder=str(tmp_path)).argv
    assert not [t for t in blind if t.startswith("--simulation")]
    assert state.options["simulation"] is True and state.options["simulation-strict"] is True      # kept for the later command
    assert [t for t in normal if not t.startswith("--simulation") and t not in (str(tmp_path / "m.csv"), str(tmp_path / "i.tsv.gz"), "0.8")] \
        == blind                                                                    # nothing else changes


def test_the_normal_command_is_unchanged_when_grading_is_now(tmp_path):
    a = sim_state(simulation_ground_truth_manifest="/m.csv")
    b = sim_state(simulation_ground_truth_manifest="/m.csv")
    b.simulation = {"folder": "/x", "grading": "now"}
    assert emit.build_invocation(a, folder=str(tmp_path)).argv == emit.build_invocation(b, folder=str(tmp_path)).argv


# ------------------------------------------------------------------------------------------ the grade-later command

def test_score_command_is_accepted_by_the_real_score_simulation_parser(tmp_path):
    from fillet.cli import build_parser
    state = sim_state(simulation_ground_truth_manifest="/data/m.csv", simulation_nt_index="/db/nt_accession_index.tsv.gz",
                      simulation_min_resolution_fraction=0.8, simulation_strict=True, nodes="/tax/nodes.dmp", names="/tax/names.dmp",
                      simulation_metadata="/data/meta.tsv")
    argv = sg.score_argv(state)
    assert argv[:5] == ["fillet", "score-simulation", sg.INPUT_PLACEHOLDER, "--sample", sg.SAMPLE_PLACEHOLDER]
    ns = build_parser().parse_args(argv[1:])
    assert ns.sim_manifest == "/data/m.csv" and ns.sim_nt_index == "/db/nt_accession_index.tsv.gz"
    assert ns.sim_min_resolution_fraction == 0.8 and ns.sim_strict is True and ns.nodes == "/tax/nodes.dmp" and ns.names == "/tax/names.dmp"
    assert ns.sim_metadata_file == "/data/meta.tsv" and ns.input == sg.INPUT_PLACEHOLDER


def test_score_command_with_a_taxonomy_tsv_and_no_manifest_still_parses():
    from fillet.cli import build_parser
    state = sim_state(simulation_nt_index="/i.tsv.gz")
    state.options["taxonomy-tsv"] = "/t.tsv"
    ns = build_parser().parse_args(sg.score_argv(state)[1:])
    assert ns.taxonomy_tsv == "/t.tsv" and ns.sim_manifest is None and ns.sim_nt_index == "/i.tsv.gz"


def test_score_command_quotes_paths_with_spaces():
    state = sim_state(simulation_ground_truth_manifest="/my data/m.csv")
    assert "'/my data/m.csv'" in sg.score_command(state) and sg.score_command(state).startswith("fillet score-simulation LIBRARY.fillet")


def test_blind_command_is_listed_for_the_launch_page_and_the_review_summary_only_when_blind(tmp_path):
    state = sim_state(simulation_ground_truth_manifest="/m.csv", outdir=str(tmp_path / "out"))
    labels = [l for l, _c in prelaunch.command_list(state, str(tmp_path))]
    assert not any("blind" in l.lower() for l in labels)
    assert reviewmodel.simulation_lines(state) == ["Simulation: no simulated taxa recorded; graded at the end of the run."]
    state.simulation = {"grading": "blind"}
    pairs = prelaunch.command_list(state, str(tmp_path))
    assert pairs[-1][0].startswith("Grade the blind simulation later") and pairs[-1][1] == sg.score_command(state)
    lines = reviewmodel.simulation_lines(state)
    assert "BLIND" in lines[0] and sg.score_command(state) in lines[1] and "Simulation Explorer" in lines[2]
    assert any("BLIND" in l for l in reviewmodel.summary_lines(state))


def test_command_file_is_written_next_to_the_manifest_and_says_how_to_open_the_explorer(tmp_path):
    state = sim_state(simulation_ground_truth_manifest=str(tmp_path / "m.csv"), outdir="/runs/out")
    path = sg.write_command_file(state, str(tmp_path), "My run")
    assert path == str(tmp_path / ("My_run" + sg.COMMAND_FILE_SUFFIX))
    text = open(path, encoding="utf-8").read()
    assert sg.score_command(state) in text and "/runs/out/Libraries/" in text and "Explorer" in text and "BLIND" in text


# ------------------------------------------------------------------------------------------ NT index status

def test_nt_index_status_variants(tmp_path):
    none = sg.nt_index_status({})
    assert none.kind == "none" and not none.found and "Not set" in none.text
    nt = tmp_path / "nt"
    nt.mkdir()
    built = sg.nt_index_status({"blast-db-dir": str(nt)})
    assert built.kind == "not-built" and built.path == str(nt / sg.NT_INDEX_NAME) and "Not built" in built.text
    (nt / sg.NT_INDEX_NAME).write_bytes(b"x" * 2048)
    found = sg.nt_index_status({"blast-db-dir": str(nt)})
    assert found.kind == "found-unset" and found.found and found.size == 2048 and "2.0 KB" in found.text
    named = sg.nt_index_status({"simulation-nt-index": str(nt / sg.NT_INDEX_NAME), "blast-db-dir": str(nt)})
    assert named.kind == "set-found" and named.found and named.text.startswith("Found: ")
    missing = sg.nt_index_status({"simulation-nt-index": str(tmp_path / "gone.tsv.gz")})
    assert missing.kind == "set-missing" and not missing.found and "Not found" in missing.text


# ------------------------------------------------------------------------------------------ checker

def test_check_resolves_from_the_table_and_reports_the_fraction_per_library(tmp_path):
    tax = taxonomy(tmp_path)
    sheet = table([["libA", "Bison bison", "5", "", "NC_1.1", "", "", "", ""], ["libB", "Bison priscus", "6", "", "NC_2.1; NC_3.1", "", "", "", ""],
                   ["libB", "Ghost taxon", "999", "", "NC_4.1", "", "", "", ""]])
    result = sg.check_truth(sheet, None, tax)
    by = {l.library: l for l in result.libraries}
    assert by["libA"].resolved == 1 and by["libA"].accessions == 1 and by["libA"].fraction == 1.0
    assert by["libB"].accessions == 3 and by["libB"].resolved == 2 and set(by["libB"].unresolved) == {"NC_4.1"}
    assert result.total == 4 and result.resolved == 3 and not result.used_index and not result.ok
    text = "\n".join(result.summary_lines())
    assert "libB: 2 of 3 accessions resolve (67%)" in text and "Unresolved: NC_4.1" in text and "No NT accession index was used" in text


def test_check_uses_the_nt_index_and_flags_a_taxid_that_disagrees(tmp_path):
    tax = taxonomy(tmp_path)
    index = nt_index(tmp_path, {"NC_012346.1": "5", "NC_012347.1": "6", "NC_012348.1": "6", "OTHER.1": "4"})
    result = sg.check_truth(table(), index, tax)
    assert result.used_index and result.index_known == 3 and result.total == 3 and result.resolved == 3
    assert [(d.accession, d.table_taxid, d.index_taxid) for d in result.index_disagrees] == [("NC_012347.1", "5", "6")]
    assert not result.ok and "NC_012347.1 is taxid 6 in the NT index but 5 in the table" in "\n".join(result.summary_lines())


def test_check_resolves_a_species_only_row_through_the_taxonomy_and_an_accession_only_through_the_index(tmp_path):
    tax = taxonomy(tmp_path)
    sheet = table([["", "Bison bison", "", "", "NC_1.1", "", "", "", ""]])
    result = sg.check_truth(sheet, None, tax)
    assert result.resolved == 1                                                    # the name is resolved by the engine's taxonomy
    assert sg.check_truth(sheet, None, None).unresolved                             # no taxonomy and no taxid: not resolvable


def test_check_below_the_minimum_fraction_says_the_run_would_refuse(tmp_path):
    tax = taxonomy(tmp_path)
    sheet = table([["", "Bison bison", "5", "", "A.1", "", "", "", ""], ["", "Ghost", "999", "", "B.1", "", "", "", ""]])
    result = sg.check_truth(sheet, None, tax, min_fraction=0.8)
    assert any("below the minimum resolution fraction 0.80" in l for l in result.summary_lines())


def test_check_reports_progress_and_never_raises(tmp_path):
    seen = []
    sg.check_truth(table(), None, taxonomy(tmp_path), progress=lambda m, d, t: seen.append((m, d, t)))
    assert seen[0][1] == 0 and seen[-1][0] == "Done" and seen[-1][1] == seen[-1][2]
    bad = sg.check_truth(table(), str(tmp_path / "nope.gz"), taxonomy(tmp_path))
    assert bad.error == "" and not bad.used_index                                      # a missing index is simply not consulted
    broken = tmp_path / "broken.gz"
    broken.write_bytes(b"not gzip")
    result = sg.check_truth(table([["", "Ghost", "999", "", "A.1", "", "", "", ""]]), str(broken), taxonomy(tmp_path))
    assert result.error and "Could not check" in result.summary_lines()[0]


def test_check_with_no_accessions_says_so(tmp_path):
    result = sg.check_truth(table([["", "Bison bison", "5", "", "", "", "", "", ""]]), None, None)
    assert result.total == 0 and result.summary_lines() == ["! Nothing to check: no row has a reference accession."]


# ------------------------------------------------------------------------------------------ read-name preview

def fastq(path, names, *, gz=True):
    text = "".join("@%s\nACGT\n+\nIIII\n" % n for n in names)
    if gz:
        with gzip.open(path, "wt", encoding="utf-8") as fh:
            fh.write(text)
    else:
        path.write_text(text, encoding="utf-8")
    return str(path)


def test_preview_counts_the_reads_whose_accession_is_in_the_table(tmp_path):
    names = ["NC_012346.1:-:10:60:51e-2/1"] * 6 + ["NC_012348.1:+:5:50:7e-1/2"] * 2 + ["NC_999999.1:+:1:2:3/1", "plain_read_name"]
    path = fastq(tmp_path / "reads.fq.gz", names)
    p = sg.preview_read_names(path, table(), library="libA")
    assert (p.n_reads, p.n_with_accession, p.n_in_table) == (10, 9, 8)
    assert p.fraction_in_table == 0.8 and p.examples_missing == ["NC_999999.1"]
    assert "libA" in p.line() and "80%" in p.line() and "NC_999999.1" in p.line() and p.line().startswith("!")


def test_preview_matches_without_the_version_suffix_and_with_the_nz_prefix(tmp_path):
    sheet = table([["", "Bison bison", "5", "", "NZ_CP060822.1", "", "", "", ""]])
    path = fastq(tmp_path / "r.fq", ["CP060822:-:1:2:3/1", "NZ_CP060822.1:-:1:2:3/1"], gz=False)
    p = sg.preview_read_names(path, sheet)
    assert p.n_reads == 2 and p.n_in_table == 2 and p.line().startswith("OK")


def test_preview_reads_only_the_first_2000_names(tmp_path):
    path = fastq(tmp_path / "big.fq.gz", ["NC_012346.1:-:1:2:%d/1" % i for i in range(2500)])
    assert sg.preview_read_names(path, table()).n_reads == sg.PREVIEW_READS == 2000


def test_preview_says_when_the_names_carry_no_accession_or_the_file_is_unreadable(tmp_path):
    path = fastq(tmp_path / "real.fq.gz", ["A00123:45:HXXXX:1:1101:1000:2000", "A00123:45:HXXXX:1:1101:1000:2001"])
    p = sg.preview_read_names(path, table())
    assert p.n_with_accession == 2 and p.n_in_table == 0                              # an Illumina name still has a colon
    fasta = tmp_path / "r.fa"
    fasta.write_text(">no_accession_here\nACGT\n", encoding="utf-8")
    p2 = sg.preview_read_names(str(fasta), table())
    assert p2.n_reads == 1 and p2.n_with_accession == 0 and "none of the first 1 read names carries an accession" in p2.line()
    missing = sg.preview_read_names(str(tmp_path / "nope.fq"), table())
    assert missing.error and missing.line().startswith("x ")                    # an error is marked "x", a warning "!" (not colour alone)
    junk = tmp_path / "junk.fq"
    junk.write_text("hello\n", encoding="utf-8")
    assert sg.preview_read_names(str(junk), table()).error


# ------------------------------------------------------------------------------------------ validation issues

def issues_of(state, tiers=("cheap", "medium")):
    return [i for i in validate(state, tiers).issues if i.page == "simulation"]


def test_validate_has_no_simulation_issues_for_a_run_that_is_not_simulated():
    state = WizardState(workflow="batch", name="x")
    state.simulation = st.table_to_state(table([["", "Not a taxon", "abc", "", "NC_1.1", "", "", "", ""]]))
    assert issues_of(state) == []


def test_validate_reports_table_errors_and_warnings_with_the_row(tmp_path):
    state = sim_state()
    rows = [["", "Bison bison", "abc", "", "NC_1.1", "", "", "", ""], ["", "Bison priscus", "6", "", "", "", "", "", ""]]
    state.simulation = st.table_to_state(table(rows), folder=str(tmp_path))
    found = issues_of(state)
    errors = [i for i in found if i.severity == "error"]
    assert [i.code for i in errors] == ["SIM_TABLE_ERROR"] and errors[0].row == 0 and errors[0].field == "sheet"
    assert "row 1" in errors[0].message and "'abc' is not an NCBI taxid" in errors[0].message
    assert any(i.severity == "warning" and i.code == "SIM_TABLE_WARNING" and i.row == 1 for i in found)
    assert not any("not checked against the NCBI taxonomy" in i.message for i in found)       # only the page loads the taxonomy


def test_validate_flags_an_empty_table_unless_a_manifest_is_named():
    state = sim_state()
    assert [i.code for i in issues_of(state)] == ["SIM_TABLE_EMPTY"]
    state.options["simulation-ground-truth-manifest"] = "/m.csv"
    assert issues_of(state) == []


def test_validate_warns_until_the_files_are_written(tmp_path):
    state = sim_state()
    state.simulation = st.table_to_state(table(), folder=str(tmp_path))
    assert [i.code for i in issues_of(state)] == ["SIM_NOT_WRITTEN"]
    mpath, dpath = st.write_files(table(), str(tmp_path), "simrun")["manifest"], st.default_paths(str(tmp_path), "simrun")[1]
    state.simulation = st.table_to_state(table(), folder=str(tmp_path), manifest=mpath, design=dpath)
    assert issues_of(state) == []
    assert issues_of(state, ("cheap",)) == []                                                    # file stats are the medium tier


def test_a_table_error_makes_the_whole_report_not_ok(tmp_path):
    state = sim_state()
    state.simulation = st.table_to_state(table([["", "Bison", "abc", "", "NC_1.1", "", "", "", ""]]))
    report = validate(state, ("cheap", "medium"))
    assert not report.ok and "SIM_TABLE_ERROR" in report.codes()


def test_a_blind_run_does_not_trip_the_simulation_requires_rule():
    state = sim_state(simulation_nt_index="/tmp/i.tsv.gz")
    state.simulation = {"grading": "blind"}
    assert not [i for i in validate(state, ("cheap",)).issues if i.code == "OPTION_REQUIRES"]
