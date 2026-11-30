"""Validation layer: issue model, preflight checks, catalogue rules, sheet checks, tiers.

Every scenario runs on a tiny on-disk world (see wizard_validate_support). Tool lookup, free disk space
and host load are replaced with stand-ins so results do not depend on the machine running the tests.
"""
from __future__ import annotations

import builtins
import gzip
import json
import os
import re
import time
from pathlib import Path

import pytest

import wizard_validate_support as S
from fillet.wizard import issues as issues_mod
from fillet.wizard import preflight, validate as V
from fillet.wizard.emit import Sheet
from fillet.wizard.issues import ALL_TIERS, CODES, Issue, Report, issue
from fillet.wizard.state import WizardState

CHEAP = ("cheap",)
MEDIUM = ("cheap", "medium")
FIXTURES = Path(__file__).parent / "fixtures" / "wizard"


@pytest.fixture(autouse=True)
def stand_ins(monkeypatch):
    monkeypatch.setattr(preflight, "which", S.fake_which)
    monkeypatch.setattr(preflight, "free_gb", lambda path: 5000.0)
    preflight.clear_cache()
    yield
    preflight.clear_cache()


@pytest.fixture()
def world(tmp_path):
    return S.build_world(tmp_path)


def run(state, tiers=MEDIUM, **kw):
    kw.setdefault("host", S.quiet_host())
    kw.setdefault("cpu_count", 64)
    return V.validate(state, tiers, **kw)


def codes(report):
    return [i.code for i in report.issues]


def one(report, code):
    found = [i for i in report.issues if i.code == code]
    assert found, "%s not in %s" % (code, report.lines())
    return found[0]


# ----------------------------------------------------------------------------- issue model

def test_issue_factory_rejects_unknown_codes():
    with pytest.raises(KeyError):
        issue("NOT_A_REAL_CODE", "x")


def test_codes_are_well_formed_and_documented():
    for code, (severity, meaning) in CODES.items():
        assert re.fullmatch(r"[A-Z0-9_]+", code)
        assert severity in ("error", "warning", "info")
        assert meaning and not meaning.endswith(".")


def test_every_code_is_raised_somewhere_and_every_raised_code_is_listed():
    root = Path(V.__file__).parent
    text = "".join((root / name).read_text(encoding="utf-8") for name in ("validate.py", "preflight.py", "sitegeo.py"))
    raised = set(re.findall(r'issue\(\s*"([A-Z0-9_]+)"', text))
    assert raised and sorted(c for c in raised if c not in CODES) == []
    unused = sorted(c for c in CODES if '"%s"' % c not in text)
    assert unused == [], "listed but never raised: %s" % unused


def test_report_sorting_counts_and_format():
    items = [issue("DISK_UNKNOWN", "c", page="compute"), issue("INPUT_REQUIRED", "a", page="samples"),
             issue("SHEET_NO_CONTROLS", "b", page="samples")]
    report = issues_mod.make_report(items, ("cheap",), ["x"])
    assert [i.severity for i in report.issues] == ["error", "warning", "info"]
    assert report.counts() == {"error": 1, "warning": 1, "info": 1}
    assert not report.ok
    text = report.format()
    assert text.index("Errors (1)") < text.index("Warnings (1)") < text.index("Notes (1)")
    assert text.endswith("1 error(s), 1 warning(s), 1 note(s)")
    assert set(report.by_page()) == {"samples", "compute"}
    assert report.for_field("nothing") == []


def test_report_removes_duplicates_and_line_form():
    a = issue("DISK_LOW", "same", page="compute", field="outdir")
    report = issues_mod.make_report([a, a], ("cheap",), [])
    assert len(report.issues) == 1
    assert report.issues[0].line() == "warning DISK_LOW [compute, outdir]: same"
    row = issue("SHEET_ERROR", "m", page="samples", field="sheet.platform", row=2, fix="do x")
    assert row.line() == "error SHEET_ERROR [samples, sheet.platform, row 2]: m (do x)"
    assert row.to_dict()["row"] == 2


# ------------------------------------------------------------------------------ happy path

def test_valid_batch_has_no_errors_or_warnings(world):
    report = run(S.batch_state(world))
    assert report.ok and report.warnings == [], report.lines()
    assert report.tiers_run == MEDIUM
    assert report.argv[:3] == ["-m", "fillet.cli", "batch"]
    assert {"argv", "parse", "sheet", "databases", "environment"} <= set(report.timings)


def test_valid_metagenome_and_classify(world):
    assert run(S.metagenome_state(world)).errors == []
    state = WizardState(workflow="classify", name="c")
    tsv = world.root / "aln.tsv"
    tsv.write_text("x\n", encoding="utf-8")
    for key, value in (("input", [str(tsv)]), ("outdir", str(world.outdir)), ("nodes", str(world.nodes))):
        state.set_option(key, value)
    assert run(state).errors == [], run(state).lines()


def test_fingerprint_changes_with_the_state(world):
    a = run(S.batch_state(world))
    b = run(S.batch_state(world))
    c = run(S.batch_state(world, threads=8))
    assert a.fingerprint == b.fingerprint != c.fingerprint


def test_cheap_tier_does_not_read_files(world):
    state = S.batch_state(world, metadata=str(world.root / "missing.tsv"))
    cheap = run(state, CHEAP)
    assert not any(c.startswith("SHEET_") for c in codes(cheap))
    medium = run(state, MEDIUM)
    assert "SHEET_MISSING" in codes(medium)


def test_unknown_tier_is_refused(world):
    with pytest.raises(ValueError):
        V.validate(S.batch_state(world), ("cheap", "slow"))


def test_validation_is_fast_on_fixtures(world):
    start = time.perf_counter()
    run(S.batch_state(world))
    assert time.perf_counter() - start < 3.0


# -------------------------------------------------------------------------- command + guards

def test_missing_required_options_come_from_the_shared_guards():
    state = WizardState(workflow="batch", name="empty")
    report = run(state, CHEAP)
    required = [i for i in report.issues if i.code == "INPUT_REQUIRED"]
    assert {i.field for i in required} == {"metadata", "outdir", "nodes"}
    assert {i.page for i in required} == {"samples", "compute", "databases"}
    assert "--metadata is required" in [i.message for i in required]


def test_argparse_rejection_is_an_issue_and_prints_nothing(world, capsys):
    state = S.batch_state(world)
    state.options["em-iterations"] = "many"
    report = run(state, CHEAP)
    parse = one(report, "ARGV_PARSE_ERROR")
    assert "em-iterations" in parse.message or "invalid int" in parse.message
    assert "OPTION_TYPE" in codes(report)
    captured = capsys.readouterr()
    assert captured.out == "" and captured.err == ""


def test_shared_db_flags_under_no_shared_db(world):
    report = run(S.batch_state(world, **{"shared-db": False, "anchor-pull": True}), CHEAP)
    item = one(report, "CONFLICT_SHARED_DB_ONLY")
    assert item.message.startswith("--anchor-pull only works when")


def test_metagenome_input_rules(world):
    state = S.metagenome_state(world, query=str(world.root / "q.fa"))
    report = run(state, CHEAP)
    assert "INPUT_COUNT" in codes(report)
    bad = S.metagenome_state(world, **{"sample-id": "a/b"})
    assert "SAMPLE_ID_INVALID" in codes(run(bad, CHEAP))


def test_threads_per_sample_is_a_single_warning(world):
    state = S.batch_state(world, threads=32, **{"threads-per-sample": 8})
    report = run(state, CHEAP)
    assert codes(report).count("THREADS_PER_SAMPLE_UNWIRED") == 1
    assert "OPTION_UNWIRED" not in codes(report)


@pytest.mark.parametrize("threads", [32, "50%", "auto"])
def test_threads_per_sample_warning_survives_percent_and_auto_threads(world, threads):
    state = S.batch_state(world, threads=threads, **{"threads-per-sample": 4})
    report = run(state, CHEAP, cpu_count=128)
    assert codes(report).count("THREADS_PER_SAMPLE_UNWIRED") == 1


def test_leaf_threshold_rule_is_a_warning_in_both_directions(world):
    above = S.batch_state(world, **{"min-composite-authenticity-v2": 0.30, "min-composite-authenticity-v2-leaf": 0.40})
    item = one(run(above, CHEAP), "OPTION_LIMIT")
    assert item.severity == "warning" and item.field == "min-composite-authenticity-v2-leaf"
    assert codes(run(above, CHEAP)).count("OPTION_LIMIT") == 1
    below = S.batch_state(world, **{"min-composite-authenticity-v2": 0.10})
    item = one(run(below, CHEAP), "OPTION_LIMIT")
    assert item.severity == "warning" and item.field == "min-composite-authenticity-v2" and "at least" in item.message


def test_unfinished_status_notes_never_reach_users(world):
    from fillet.wizard.validate import _status_issues
    import dataclasses
    cat = S.batch_state(world).catalogue
    # No shipped record carries an unfinished note any more; a record that did would still be masked.
    assert not [r.id for r in cat.records if (r.status_note or "").upper().startswith("TODO")]
    unfinished = dataclasses.replace(cat.get("anchor-pull"), status_note="TODO: write this")
    items = _status_issues(unfinished, True, "advanced")
    assert items
    for item in items:
        assert "TODO" not in item.message


def test_plant_mito_risk_text_names_plant_taxa(world):
    rec = S.batch_state(world).catalogue.find("ref-mode")
    assert "in plant taxa" in rec.risk and "22.6" in rec.risk


def test_plausibility_input_error_needs_the_medium_tier(world):
    state = S.batch_state(world, **{"plausible-taxa": str(world.root / "none.tsv")})
    assert "PLAUSIBILITY_INPUT_INVALID" not in codes(run(state, CHEAP))
    item = one(run(state, MEDIUM), "PLAUSIBILITY_INPUT_INVALID")
    assert item.page == "plausibility" and "not found" in item.message


def test_bad_plausible_file_text_comes_from_the_real_loader(world):
    bad = Path(__file__).parent / "fixtures" / "wizard" / "guard" / "bad_plausible.csv"
    item = one(run(S.batch_state(world, **{"plausible-taxa": str(bad)})), "PLAUSIBILITY_INPUT_INVALID")
    assert "no tab" in item.message


# ------------------------------------------------------------------------------------ threads

def test_threads_above_80_percent_warns_but_percent_and_auto_do_not(world):
    warn = run(S.batch_state(world, threads=60), CHEAP, cpu_count=64)
    assert "THREADS_ABOVE_80PCT" in codes(warn)
    assert "THREADS_ABOVE_80PCT" not in codes(run(S.batch_state(world, threads=40), CHEAP, cpu_count=64))
    assert "THREADS_ABOVE_80PCT" not in codes(run(S.batch_state(world, threads="60%"), CHEAP, cpu_count=64))
    assert "THREADS_ABOVE_80PCT" not in codes(run(S.batch_state(world), CHEAP, cpu_count=64))


def test_invalid_thread_value_in_the_state(world):
    state = S.batch_state(world)
    state.options["threads"] = "lots"
    assert "THREADS_INVALID" in codes(run(state, CHEAP))


# ----------------------------------------------------------------------- catalogue rules

def test_value_rules_range_choice_type(world):
    assert "OPTION_RANGE" in codes(run(S.batch_state(world, **{"min-composite-authenticity": 1.5}), CHEAP))
    bad = S.batch_state(world)
    bad.options["ref-mode"] = "everything"
    assert "OPTION_CHOICE" in codes(run(bad, CHEAP))
    typed = S.batch_state(world)
    typed.options["min-kraken-reads"] = "five"
    assert "OPTION_TYPE" in codes(run(typed, CHEAP))
    neg = S.batch_state(world, **{"min-kraken-unique-kmers": -1})
    assert one(run(neg, CHEAP), "OPTION_RANGE").field == "min-kraken-unique-kmers"


def test_le_rule_leaf_threshold_may_not_exceed_internal(world):
    state = S.batch_state(world, **{"min-composite-authenticity-v2": 0.30, "min-composite-authenticity-v2-leaf": 0.40})
    item = one(run(state, CHEAP), "OPTION_LIMIT")
    assert item.field == "min-composite-authenticity-v2-leaf" and "at most" in item.message
    fine = S.batch_state(world, **{"min-composite-authenticity-v2": 0.50, "min-composite-authenticity-v2-leaf": 0.35})
    assert "OPTION_LIMIT" not in codes(run(fine, CHEAP))


def test_requires_rule_simulation_needs_a_truth_source(world):
    report = run(S.batch_state(world, simulation=True), CHEAP)
    assert "OPTION_REQUIRES" in codes(report)
    ok = S.batch_state(world, simulation=True, **{"simulation-nt-index": str(world.nt / "nt_accession_index.tsv.gz")})
    assert "OPTION_REQUIRES" not in codes(run(ok, CHEAP))


def test_warn_if_rules(world):
    assert "OPTION_RISKY_VALUE" in codes(run(S.batch_state(world, **{"ref-mode": "organelles-prokaryotes-no-plant-mito"}), CHEAP))
    assert "OPTION_RISKY_VALUE" in codes(run(S.batch_state(world, **{"em-iterations": 0}), CHEAP))
    assert "OPTION_RISKY_VALUE" in codes(run(S.batch_state(world, uniqweight=False), CHEAP))
    assert "OPTION_RISKY_VALUE" not in codes(run(S.batch_state(world, **{"em-iterations": 3}), CHEAP))


def test_depends_on_rule(world):
    state = S.batch_state(world, **{"custom-ref-taxid-map": str(world.root / "map.tsv")})
    assert "OPTION_DEPENDS" in codes(run(state, CHEAP))
    (world.root / "fa.fasta").write_text(">a\nACGT\n", encoding="utf-8")
    both = S.batch_state(world, **{"custom-ref-taxid-map": str(world.root / "map.tsv"), "custom-ref-fasta": [str(world.root / "fa.fasta")]})
    assert "OPTION_DEPENDS" not in codes(run(both, CHEAP))


def test_conflicts_rule_engine(world, monkeypatch):
    state = S.batch_state(world, **{"em-iterations": 3, "uniqweight": False})
    rec = state.catalogue.find("em-iterations")
    monkeypatch.setattr(rec, "conflicts", [{"id": "uniqweight", "when": "false", "message": "demo conflict"}])
    item = one(run(state, CHEAP), "OPTION_CONFLICT")
    assert item.message == "demo conflict" and item.field == "em-iterations"


@pytest.mark.parametrize("value,when,expected", [
    (True, "true", True), (False, "true", False), (False, "false", True), (None, "unset", True), ("", "unset", True),
    ("x", "set", True), ("x", "==x", True), ("x", "!=x", False), (3, "==3", True), (3.0, "==3", True),
    (True, "==1", False), ("a", "!=b", True), ([], "set", False),
])
def test_matches_conditions(value, when, expected):
    assert V.matches(value, when) is expected


def test_matches_rejects_unknown_conditions():
    with pytest.raises(ValueError):
        V.matches(1, "bigger")


def test_unknown_rule_in_catalogue_is_reported_not_raised(world, monkeypatch):
    state = S.batch_state(world, **{"em-iterations": 3})
    monkeypatch.setattr(state.catalogue.find("em-iterations"), "rules", ["frobnicate"])
    assert "CHECK_INTERNAL_ERROR" in codes(run(state, CHEAP))


def test_status_based_issues(world):
    assert one(run(S.batch_state(world, evalue="0.01"), CHEAP), "OPTION_UNWIRED").field == "evalue"
    exp = run(S.metagenome_state(world, **{"dirichlet-alpha": 0.5}), CHEAP)
    assert "OPTION_EXPERIMENTAL" in codes(exp)
    assert "OPTION_OPT_IN" in codes(run(S.batch_state(world, **{"anchor-pull": True}), CHEAP))


def test_option_for_the_wrong_workflow_is_flagged(world):
    state = S.metagenome_state(world)
    state.options["metadata"] = str(world.sheet)
    assert one(run(state, CHEAP), "OPTION_NOT_FOR_WORKFLOW").field == "metadata"


def test_unknown_option_id_in_the_state(world):
    state = S.batch_state(world)
    state.options["no-such-option"] = 1
    assert one(run(state, CHEAP), "OPTION_UNKNOWN").field == "no-such-option"


def test_input_files_named_by_options_must_exist(world):
    state = S.batch_state(world, **{"fossil-table": str(world.root / "fossils.tsv")})
    item = one(run(state, CHEAP), "OPTION_PATH_MISSING")
    assert item.field == "fossil-table"


def test_uniqueness_index_must_not_be_the_nt_accession_index(world):
    state = S.batch_state(world, **{"uniqueness-index": str(world.nt / "nt_accession_index.tsv.gz")})
    item = one(run(state, CHEAP), "UNIQUENESS_INDEX_IS_NT_INDEX")
    assert item.severity == "error" and item.field == "uniqueness-index"
    other = S.batch_state(world, **{"uniqueness-index": str(world.root / "uniq.sqlite")})
    assert "UNIQUENESS_INDEX_IS_NT_INDEX" not in codes(run(other, CHEAP))


# -------------------------------------------------------------------------------------- sheet

def _sheet_state(world, rows, columns=None):
    S.write_sheet(world.sheet, rows, columns)
    return S.batch_state(world)


def test_duplicate_library_ids(world):
    rows = S.sheet_rows(world.reads)
    rows.append(dict(rows[0]))
    item = one(run(_sheet_state(world, rows)), "SHEET_DUPLICATE_ID")
    assert item.row == 3 and item.field == "sheet.library_id" and item.page == "samples"


def test_unknown_platform_is_a_warning_and_missing_platform_an_error(world):
    rows = S.sheet_rows(world.reads)
    rows[0]["platform"] = "SuperSeq9000"
    rows[1]["platform"] = ""
    report = run(_sheet_state(world, rows))
    plat = one(report, "SHEET_PLATFORM_UNKNOWN")
    assert plat.severity == "warning" and plat.row == 0
    miss = one(report, "SHEET_NO_PLATFORM")
    assert miss.severity == "error" and miss.row == 1


def test_missing_mate_file_points_at_the_row_and_column(world):
    rows = S.sheet_rows(world.reads)
    rows[1]["r2_path"] = str(world.reads / "libB_R2_gone.fastq.gz")
    item = one(run(_sheet_state(world, rows)), "SHEET_FILE_MISSING")
    assert item.row == 1 and item.field == "sheet.r2_path"


def test_control_rows(world):
    rows = S.sheet_rows(world.reads)
    rows[2]["control_type"] = ""
    item = one(run(_sheet_state(world, rows)), "SHEET_CONTROL_TYPE")
    assert item.row == 2
    no_controls = S.sheet_rows(world.reads)[:2]
    assert "SHEET_NO_CONTROLS" in codes(run(_sheet_state(world, no_controls)))
    assert "SHEET_NO_CONTROLS" not in codes(run(_sheet_state(world, S.sheet_rows(world.reads))))


def test_bad_values_in_columns(world):
    rows = S.sheet_rows(world.reads)
    rows[0]["udg_treatment"] = "halfway"
    rows[1]["material_type"] = "sediment"
    columns = S.SHEET_COLUMNS + ["sample_type"]
    rows[1]["sample_type"] = "moon_rock"
    report = run(_sheet_state(world, rows, columns))
    assert one(report, "SHEET_UDG").row == 0
    assert one(report, "SHEET_SAMPLE_TYPE").row == 1


def test_geography_ranges(world):
    rows = S.sheet_rows(world.reads)
    rows[0].update(latitude="95", longitude="10", age_BP="-5")
    rows[1].update(latitude="10", longitude="", age_BP="soon")
    rows[2].update(latitude="x", longitude="200", age_BP="3000000")
    report = run(_sheet_state(world, rows))
    assert one(report, "SHEET_LAT_RANGE").row == 0
    assert one(report, "SHEET_AGE_RANGE").row == 0
    assert one(report, "SHEET_COORD_PARTIAL").row == 1
    bad_age = one(report, "SHEET_AGE_NOT_NUMERIC")
    assert bad_age.row == 1 and bad_age.severity == "error" and "plain years" in bad_age.message
    assert "SHEET_AGE_NOT_NUMBER" not in codes(report)
    assert one(report, "SHEET_COORD_NOT_NUMBER").row == 2
    assert one(report, "SHEET_LON_RANGE").row == 2
    assert one(report, "SHEET_AGE_LARGE").row == 2


def test_an_age_with_a_unit_is_an_error(world):
    rows = S.sheet_rows(world.reads)
    rows[0].update(latitude="10", longitude="10", age_BP="15 ka")
    item = one(run(_sheet_state(world, rows)), "SHEET_AGE_NOT_NUMERIC")
    assert item.severity == "error" and item.row == 0 and "plain years" in item.message


def test_per_sample_plausibility_with_no_coordinates_is_noted(world):
    rows = [dict(r, latitude="", longitude="", age_BP="") for r in S.sheet_rows(world.reads)]
    assert "SHEET_PER_SAMPLE_PLAUSIBILITY_IDLE" in codes(run(_sheet_state(world, rows)))
    off = S.batch_state(world, **{"per-sample-plausibility": False})
    assert "SHEET_PER_SAMPLE_PLAUSIBILITY_IDLE" not in codes(run(off))


def test_udg_blank_count_and_duplicate_reads(world):
    rows = S.sheet_rows(world.reads)
    rows[0]["udg_treatment"] = ""
    rows[1]["r1_path"] = rows[0]["r1_path"]
    report = run(_sheet_state(world, rows))
    assert "SHEET_UDG_MISSING" in codes(report)
    assert one(report, "SHEET_DUPLICATE_READS").row == 1


def test_damage_mode_ancient_with_udg_full(world):
    rows = S.sheet_rows(world.reads)
    rows[0]["udg_treatment"] = "full"
    state = _sheet_state(world, rows)
    state.set_option("damage-mode", "ancient")
    assert "SHEET_ANCIENT_UDG_FULL" in codes(run(state))


def test_stage_override_columns_are_checked(world):
    rows = S.sheet_rows(world.reads)
    rows[0]["from_stage"] = "teleport"
    report = run(_sheet_state(world, rows, S.SHEET_COLUMNS + ["from_stage"]))
    assert "SHEET_STAGE_OVERRIDE" in codes(report)


def test_bam_guardrail_warning_is_captured(world):
    rows = S.sheet_rows(world.reads)
    bam = world.root / "x.bam"
    bam.write_bytes(b"BAM")
    rows[0].update(r1_path="", r2_path="", bam_path=str(bam), skip_merge="FALSE")
    report = run(_sheet_state(world, rows, S.SHEET_COLUMNS + ["bam_path", "skip_merge"]))
    assert any(i.code == "SHEET_WARNING" and "bam_path" in i.message for i in report.issues)


def test_sheet_missing_empty_and_unreadable(world):
    assert "SHEET_MISSING" in codes(run(S.batch_state(world, metadata=str(world.root / "nope.tsv"))))
    empty = world.root / "empty.tsv"
    empty.write_text("library_id\tplatform\tr1_path\n", encoding="utf-8")
    assert "SHEET_EMPTY" in codes(run(S.batch_state(world, metadata=str(empty))))
    broken = world.root / "broken.tsv"
    broken.write_bytes(b"library_id\tplatform\xff\xfe\n\xff\xfe\x00bad\n")
    item = one(run(S.batch_state(world, metadata=str(broken))), "SHEET_UNREADABLE")
    assert item.severity == "error" and str(broken) in item.message


def test_short_row_that_makes_the_loader_raise_becomes_an_issue(world):
    short = world.root / "short.tsv"
    short.write_text("library_id\tplatform\tr1_path\nlibA\n", encoding="utf-8")
    item = one(run(S.batch_state(world, metadata=str(short))), "SHEET_UNREADABLE")
    assert "AttributeError" in item.message or "cannot be read" in item.message


def test_edited_sheet_in_memory_is_what_gets_checked(world):
    sheet = Sheet(list(S.SHEET_COLUMNS), [], edited=True)
    for r in S.sheet_rows(world.reads):
        sheet.rows.append([str(r.get(c, "")) for c in S.SHEET_COLUMNS])
    sheet.rows.append(list(sheet.rows[0]))
    before = sorted(p.name for p in world.root.rglob("*"))
    report = V.validate(S.batch_state(world), MEDIUM, sheet=sheet, host=S.quiet_host(), cpu_count=64)
    assert "SHEET_DUPLICATE_ID" in codes(report)
    assert sorted(p.name for p in world.root.rglob("*")) == before


def test_reads_named_in_the_sheet_are_sniffed(world):
    gz = world.reads / "libA_R1.fastq.gz"
    gz.write_bytes(b"this is not gzip")
    report = run(S.batch_state(world))
    item = one(report, "FASTQ_BAD_GZIP")
    assert item.row == 0 and item.field == "sheet.r1_path" and "libA" in item.message


# ------------------------------------------------------------------------------------ reads

def test_fastq_sniff_variants(tmp_path):
    good = tmp_path / "good.fastq"
    good.write_text(S.FASTQ, encoding="utf-8")
    assert preflight.check_fastq(str(good)) == []
    gz = tmp_path / "g.fastq.gz"
    S.write_gz(gz, S.FASTQ)
    assert preflight.check_fastq(str(gz)) == []
    assert [i.code for i in preflight.check_fastq(str(tmp_path / "none.fq"))] == ["FASTQ_MISSING"]
    assert [i.code for i in preflight.check_fastq(str(tmp_path))] == ["FASTQ_NOT_A_FILE"]
    empty = tmp_path / "empty.fq"
    empty.write_text("", encoding="utf-8")
    assert [i.code for i in preflight.check_fastq(str(empty))] == ["FASTQ_EMPTY"]
    named = tmp_path / "plain.fq.gz"
    named.write_text(S.FASTQ, encoding="utf-8")
    assert [i.code for i in preflight.check_fastq(str(named))] == ["FASTQ_BAD_GZIP"]
    disguised = tmp_path / "disguised.fq"
    S.write_gz(disguised, S.FASTQ)
    assert [i.code for i in preflight.check_fastq(str(disguised))] == ["FASTQ_GZIP_NAME"]
    trunc = tmp_path / "trunc.fq.gz"
    trunc.write_bytes(gz.read_bytes()[:12])
    assert [i.code for i in preflight.check_fastq(str(trunc))] == ["FASTQ_BAD_GZIP"]
    for name, text, snippet in (
        ("nohdr.fq", "ACGT\nACGT\n+\nIIII\n", "'@'"),
        ("noplus.fq", "@r\nACGT\nACGT\nIIII\n", "'+'"),
        ("len.fq", "@r\nACGT\n+\nIII\n", "quality characters"),
        ("short.fq", "@r\nACGT\n", "line(s)"),
        ("junk.fq", "@r\nAC#T\n+\nIIII\n", "not bases"),
    ):
        path = tmp_path / name
        path.write_text(text, encoding="utf-8")
        found = preflight.check_fastq(str(path))
        assert [i.code for i in found] == ["FASTQ_BAD_RECORD"] and snippet in found[0].message, name


def test_fastq_pair_checks(tmp_path):
    r1, r2, other = tmp_path / "s_R1.fastq.gz", tmp_path / "s_R2.fastq.gz", tmp_path / "t_R2.fastq.gz"
    S.write_gz(r1, S.FASTQ)
    S.write_gz(r2, S.FASTQ_R2)
    S.write_gz(other, S.FASTQ_R2.replace("read1", "other1"))
    assert preflight.check_fastq_pair(str(r1), str(r2)) == []
    assert [i.code for i in preflight.check_fastq_pair(str(r1), str(r1))] == ["FASTQ_SAME_FILE"]
    assert [i.code for i in preflight.check_fastq_pair(str(r1), str(other))] == ["FASTQ_PAIR_NAMES", "FASTQ_PAIR_READ_IDS"]
    assert preflight.check_fastq_pair("", str(r2)) == []


def test_fastq_cache_follows_file_changes(tmp_path):
    path = tmp_path / "x.fq"
    path.write_text(S.FASTQ, encoding="utf-8")
    assert preflight.check_fastq(str(path)) == []
    time.sleep(0.01)
    path.write_text("junk", encoding="utf-8")
    os.utime(path, (time.time() + 5, time.time() + 5))
    assert [i.code for i in preflight.check_fastq(str(path))] == ["FASTQ_BAD_RECORD"]


def test_metagenome_reads_are_sniffed_and_paired(world):
    (world.reads / "libA_R2.fastq.gz").write_bytes(b"nope")
    report = run(S.metagenome_state(world))
    assert one(report, "FASTQ_BAD_GZIP").field == "fastq-r2"
    swapped = S.metagenome_state(world, **{"fastq-r2": world.read("libB_R1.fastq.gz")})
    assert "FASTQ_PAIR_NAMES" in codes(run(swapped))


# --------------------------------------------------------------------------------- databases

def test_kraken_layout_variants(tmp_path):
    uniq = tmp_path / "uniq"
    uniq.mkdir()
    for name in ("database.kdb", "database.idx"):
        (uniq / name).write_text("", encoding="utf-8")
    two = tmp_path / "two"
    two.mkdir()
    for name in ("hash.k2d", "taxo.k2d"):
        (two / name).write_text("", encoding="utf-8")
    nested = tmp_path / "nested"
    (nested / "sub").mkdir(parents=True)
    (nested / "sub" / "database.kdb").write_text("", encoding="utf-8")
    (nested / "sub" / "database.idx").write_text("", encoding="utf-8")
    assert preflight.check_kraken_db(str(uniq), "auto") == []
    assert preflight.check_kraken_db(str(uniq), "krakenuniq") == []
    assert preflight.check_kraken_db(str(two), "kraken2") == []
    assert [i.code for i in preflight.check_kraken_db(str(uniq), "kraken2")] == ["DB_KRAKEN_SCREENER_MISMATCH"]
    assert [i.code for i in preflight.check_kraken_db(str(two), "krakenuniq")] == ["DB_KRAKEN_SCREENER_MISMATCH"]
    lay = preflight.check_kraken_db(str(nested), "auto")
    assert [i.code for i in lay] == ["DB_KRAKEN_LAYOUT"] and "sub" in lay[0].message
    assert [i.code for i in preflight.check_kraken_db(str(tmp_path / "gone"), "auto")] == ["DB_KRAKEN_MISSING"]
    empty = tmp_path / "empty"
    empty.mkdir()
    assert [i.code for i in preflight.check_kraken_db(str(empty), "krakenuniq")] == ["DB_KRAKEN_LAYOUT"]


def test_kraken_layout_through_validate(world):
    (world.kraken / "database.idx").unlink()
    assert "DB_KRAKEN_LAYOUT" in codes(run(S.batch_state(world)))


def test_last_db_prefix_layouts(tmp_path):
    folder = tmp_path / "lastdb"
    prefix = S.make_last_db(folder)
    assert preflight.check_last_db_prefix(prefix) == []
    partial = S.make_last_db(tmp_path / "p", drop=(".bck", ".tis"))
    found = preflight.check_last_db_prefix(partial)
    assert [i.code for i in found] == ["DB_LAST_PREFIX_INCOMPLETE"] and ".bck" in found[0].message and ".tis" in found[0].message
    assert [i.code for i in preflight.check_last_db_prefix(str(tmp_path / "none" / "db"))] == ["DB_LAST_PREFIX_MISSING"]
    (tmp_path / "empty").mkdir()
    assert [i.code for i in preflight.check_last_db_prefix(str(tmp_path / "empty" / "db"))] == ["DB_LAST_PREFIX_MISSING"]
    assert preflight.check_last_db_prefix(str(tmp_path / "empty" / "db"), must_exist=False) == []
    chunked = tmp_path / "chunked"
    chunked.mkdir()
    (chunked / "chunk_plan.json").write_text("{}", encoding="utf-8")
    (chunked / "db_chunk0.suf").write_text("", encoding="utf-8")
    assert preflight.check_last_db_prefix(str(chunked / "db")) == []
    (chunked / "db_chunk0.suf").unlink()
    assert [i.code for i in preflight.check_last_db_prefix(str(chunked / "db"))] == ["DB_LAST_PREFIX_INCOMPLETE"]


def test_last_db_prefix_checked_for_metagenome_and_skip_build_db(world):
    prefix = S.make_last_db(world.root / "ldb")
    ok = S.metagenome_state(world, **{"last-db-prefix": prefix, "skip-build-db": True})
    assert not [c for c in codes(run(ok)) if c.startswith("DB_LAST")]
    gone = S.metagenome_state(world, **{"last-db-prefix": str(world.root / "no" / "db")})
    assert "DB_LAST_PREFIX_MISSING" in codes(run(gone))
    nothing = S.batch_state(world, **{"skip-build-db": True})
    assert "DB_LAST_PREFIX_MISSING" in codes(run(nothing))


def test_last_db_prefix_base_is_a_folder_with_batch_shared_files(world):
    """W104 regression: `fillet batch --last-db-prefix-base DIR` reads DIR/batch_shared.* (shared database); the
    validator used to treat DIR itself as a file prefix and reported DB_LAST_PREFIX_MISSING for a correct folder."""
    base = world.root / "shared_last_db"
    S.make_last_db(base, "batch_shared")
    ok = S.batch_state(world, **{"last-db-prefix-base": str(base), "skip-build-db": True})
    assert not [c for c in codes(run(ok)) if c.startswith("DB_LAST")]
    empty = world.root / "empty_base"
    empty.mkdir()
    bad = S.batch_state(world, **{"last-db-prefix-base": str(empty), "skip-build-db": True})
    assert "DB_LAST_PREFIX_MISSING" in codes(run(bad))
    # per-library layout (--no-shared-db): only the folder has to exist
    per_lib = S.batch_state(world, **{"last-db-prefix-base": str(empty), "skip-build-db": True, "shared-db": False})
    assert not [c for c in codes(run(per_lib)) if c.startswith("DB_LAST")]
    gone = S.batch_state(world, **{"last-db-prefix-base": str(world.root / "nope"), "skip-build-db": True, "shared-db": False})
    assert "DB_LAST_PREFIX_MISSING" in codes(run(gone))


def test_taxonomy_checks(world, tmp_path):
    other = tmp_path / "othertax"
    other.mkdir()
    (other / "names.dmp").write_text("x", encoding="utf-8")
    report = run(S.batch_state(world, names=str(other / "names.dmp")))
    assert "DB_NAMES_NODES_FOLDER_DIFFER" in codes(report)
    gone = run(S.batch_state(world, nodes=str(world.root / "nodes_gone.dmp")))
    assert one(gone, "DB_NODES_MISSING").field == "nodes"
    world.nodes.write_text("not a dump file\n", encoding="utf-8")
    assert "DB_NODES_FORMAT" in codes(run(S.batch_state(world)))


def test_nt_folder_checks(world):
    for p in list(world.nt.glob("nt.*")):
        p.unlink()
    assert "DB_BLAST_NO_VOLUMES" in codes(run(S.batch_state(world)))
    assert "DB_BLAST_DIR_MISSING" in codes(run(S.batch_state(world, **{"blast-db-dir": str(world.root / "nt_gone")})))
    (world.nt / "nt_accession_index.tsv.gz").unlink()
    assert "DB_NT_INDEX_MISSING" in codes(run(S.batch_state(world)))
    sim = run(S.batch_state(world, simulation=True, **{"simulation-ground-truth-manifest": str(world.sheet)}))
    assert one(sim, "DB_NT_INDEX_MISSING").severity == "warning"


# ------------------------------------------------------------------------------------- dates

def test_dates_agree_when_names_carry_the_same_dates(world):
    assert not [c for c in codes(run(S.batch_state(world))) if c.startswith("DB_DATE")]


def test_nt_vs_kraken_date_mismatch_from_folder_names(tmp_path):
    world = S.build_world(tmp_path, nt_date="2026-07-20")
    kraken = world.kraken.parent / "KrakenUniq-RefKingKeep_NT2026-05-01"
    world.kraken.rename(kraken)
    report = run(S.batch_state(world, **{"kraken-db": str(kraken)}))
    item = one(report, "DB_DATE_MISMATCH")
    assert "2026-07-20" in item.message and "2026-05-01" in item.message and item.field == "kraken-db"


def test_manifest_dates_win_over_folder_names(world):
    S.write_nt_manifest(world.nt, "2026-07-27")
    S.write_kraken_manifest(world.kraken, "2026-07-27", str(world.nodes.parent))
    report = run(S.batch_state(world))
    assert "DB_DATE_MISMATCH" not in codes(report)
    folder = one(report, "DB_DATE_FOLDER_DISAGREES")
    assert "2026-07-20" in folder.message and "2026-07-27" in folder.message


def test_taxonomy_date_mismatch_with_kraken_manifest(world):
    S.write_nt_manifest(world.nt, "2026-07-20")
    S.write_kraken_manifest(world.kraken, "2026-07-20", "/somewhere/taxdb/2026-01-02")
    item = one(run(S.batch_state(world)), "DB_DATE_MISMATCH")
    assert "2026-01-02" in item.message and item.field == "nodes"


def test_unknown_dates_are_a_note(tmp_path):
    root = tmp_path
    world = S.build_world(root)
    plain_nt = root / "blastdb_plain"
    world.nt.rename(plain_nt)
    report = run(S.batch_state(world, **{"blast-db-dir": str(plain_nt)}))
    assert one(report, "DB_DATE_UNKNOWN").severity == "info"


def test_database_dates_helper_reads_manifests(world):
    S.write_nt_manifest(world.nt, "2026-07-27")
    dates = preflight.database_dates(str(world.nodes), str(world.nt), str(world.kraken))
    assert dates["nt"] == {"folder": "2026-07-20", "manifest": "2026-07-27"}
    assert dates["taxonomy"]["folder"] == "2026-06-11"
    assert dates["kraken"]["folder"] == "2026-07-20"


# ------------------------------------------------------------------------ output and host

def test_outdir_states(world):
    state = S.batch_state(world)
    assert not [c for c in codes(run(state)) if c.startswith("OUTDIR")]
    world.outdir.mkdir(parents=True)
    (world.outdir / "Libraries").mkdir()
    (world.outdir / "Libraries" / "libA.fillet").write_text("", encoding="utf-8")
    assert "finished library database" in one(run(state), "RESUME_STATE").message
    off = S.batch_state(world, resume=False)
    assert "OUTDIR_NONEMPTY_NO_RESUME" in codes(run(off))
    filepath = world.root / "afile"
    filepath.write_text("x", encoding="utf-8")
    assert "OUTDIR_IS_FILE" in codes(run(S.batch_state(world, outdir=str(filepath))))


@pytest.mark.skipif(os.geteuid() == 0, reason="root can write anywhere")
def test_outdir_parent_not_writable(world):
    locked = world.root / "locked"
    locked.mkdir()
    locked.chmod(0o500)
    try:
        item = one(run(S.batch_state(world, outdir=str(locked / "sub" / "out"))), "OUTDIR_PARENT_NOT_WRITABLE")
        assert str(locked) in item.message
        assert not (locked / "sub").exists()
    finally:
        locked.chmod(0o700)


def test_outdir_inside_launch_state_folder(world):
    folder = world.root / "profiles"
    inside = folder / "fixture.launch_state" / "out"
    report = V.validate(S.batch_state(world, outdir=str(inside)), MEDIUM, folder=str(folder), host=S.quiet_host(), cpu_count=64)
    assert "OUTDIR_IN_LAUNCH_STATE" in codes(report)


def test_disk_and_host_warnings(world, monkeypatch):
    monkeypatch.setattr(preflight, "free_gb", lambda path: 3.0)
    assert one(run(S.batch_state(world)), "DISK_LOW").field == "outdir"
    monkeypatch.setattr(preflight, "free_gb", lambda path: None)
    assert "DISK_UNKNOWN" in codes(run(S.batch_state(world)))
    busy = {"cpus": 10, "load1": 9.5, "ram_available_gb": 2.0}
    got = codes(run(S.batch_state(world), host=busy))
    assert "HOST_LOAD_HIGH" in got and "HOST_RAM_LOW" in got
    assert preflight.check_host({"cpus": 10, "load1": 1.0, "ram_available_gb": None}) == []


def test_disk_helper_never_creates_the_folder(tmp_path):
    target = tmp_path / "a" / "b" / "c"
    assert preflight.nearest_existing_parent(str(target)) == str(tmp_path)
    assert not (tmp_path / "a").exists()


def test_real_free_gb_does_not_create_folders(tmp_path, monkeypatch):
    monkeypatch.undo()
    got = preflight.free_gb(str(tmp_path / "deep" / "er"))
    assert got is None or got > 0
    assert not (tmp_path / "deep").exists()


def test_host_facts_shape():
    facts = preflight.host_facts()
    assert facts["cpus"] >= 1 and set(facts) == {"cpus", "load1", "ram_available_gb"}


# -------------------------------------------------------------------------------------- tools

def test_missing_tools_are_errors(world, monkeypatch):
    monkeypatch.setattr(preflight, "which", lambda tool, extra=(): None if tool in ("lastal", "krakenuniq", "kraken2") else "/bin/" + tool)
    report = run(S.batch_state(world))
    tools = [i for i in report.issues if i.code == "TOOL_MISSING"]
    assert any("lastal" in i.message for i in tools) and any("krakenuniq or kraken2" in i.message for i in tools)
    assert all(i.severity == "error" for i in tools)


def test_tools_are_found_next_to_the_launch_interpreter(world, tmp_path, monkeypatch):
    bindir = tmp_path / "pybin"
    bindir.mkdir()
    for tool in ("lastal", "lastdb", "fastp", "krakenuniq", "blastdbcmd"):
        path = bindir / tool
        path.write_text("#!/bin/sh\n", encoding="utf-8")
        path.chmod(0o755)
    monkeypatch.undo()
    monkeypatch.setattr(preflight, "free_gb", lambda path: 5000.0)
    monkeypatch.setattr(preflight.shutil, "which", lambda tool: None)
    state = S.batch_state(world)
    state.launch["python"] = str(bindir / "python")
    assert "TOOL_MISSING" not in codes(run(state))


def test_tools_not_needed_when_reclassifying_or_classifying(world, monkeypatch):
    monkeypatch.setattr(preflight, "which", lambda tool, extra=(): None)
    state = S.metagenome_state(world, **{"from-stage": "classify"})
    state.options.pop("fastq-r1")
    state.options.pop("fastq-r2")
    state.options["blast-db-dir"] = str(world.nt)
    messages = [i.message for i in run(state).issues if i.code == "TOOL_MISSING"]
    assert not any("lastal" in m or "fastp" in m for m in messages)


# -------------------------------------------------------------------------------- config files

def _leafguard_text():
    return (FIXTURES / "leafguard.toml").read_text(encoding="utf-8")


def test_leafguard_config_imports_without_config_errors(world, tmp_path):
    cfg = tmp_path / "leafguard.toml"
    cfg.write_text(_leafguard_text(), encoding="utf-8")
    report = run(S.batch_state(world, config=str(cfg)))
    assert not [c for c in codes(report) if c.startswith("CONFIG_")], report.lines()


def test_leafguard_typo_variant_names_the_key_and_suggests_the_fix(world, tmp_path):
    cfg = tmp_path / "typo.toml"
    cfg.write_text(_leafguard_text().replace("windows_rank_promote_threshold", "windows_rank_promot_threshold"), encoding="utf-8")
    item = one(run(S.batch_state(world, config=str(cfg))), "CONFIG_UNKNOWN_KEY")
    assert "windows_rank_promot_threshold" in item.message
    assert "windows_rank_promote_threshold" in (item.fix or item.message)


def test_leafguard_quick_key_trap_variant(world, tmp_path):
    cfg = tmp_path / "trap.toml"
    cfg.write_text(_leafguard_text().replace("min_composite_authenticity = 0.20", "min_composite_authenticity = 0.30"), encoding="utf-8")
    item = one(run(S.batch_state(world, config=str(cfg))), "CONFIG_QUICK_KEY_TRAP")
    assert item.severity == "warning" and "has no effect" in item.message


def test_config_value_of_the_wrong_kind_and_unreadable_file(world, tmp_path):
    cfg = tmp_path / "bad.toml"
    cfg.write_text('[summary]\ncomposite_version = 5\nmin_composite_authenticity_v2 = "high"\n', encoding="utf-8")
    assert "CONFIG_BAD_VALUE" in codes(run(S.batch_state(world, config=str(cfg))))
    broken = tmp_path / "broken.toml"
    broken.write_text("[summary\nx =", encoding="utf-8")
    assert "CONFIG_FILE_UNREADABLE" in codes(run(S.batch_state(world, config=str(broken))))


# ---------------------------------------------------------------------------------- profile

def test_profile_messages_become_issues(world):
    from fillet.wizard.state import ImportMessage
    state = S.batch_state(world)
    state.messages = [
        ImportMessage("warning", "unknown_key", "unknown key `em_iterations` in [options]; it is kept as written (did you mean `em-iterations`?)",
                      "em_iterations", "em-iterations"),
        ImportMessage("warning", "unknown_key", "`windows_rank_promot_threshold` is not a Fillet setting (kept as written)", "windows_rank_promot_threshold"),
        ImportMessage("error", "bad_value", "`threads`: nope", "threads"),
        ImportMessage("info", "dropped_defaults", "2 value(s) equal to the default were dropped"),
    ]
    report = run(state, CHEAP)
    assert "PROFILE_UNKNOWN_KEY" in codes(report) and "CONFIG_UNKNOWN_KEY" in codes(report)
    assert one(report, "PROFILE_ERROR").severity == "error"
    assert one(report, "PROFILE_NOTE").severity == "info"
    assert one(report, "PROFILE_UNKNOWN_KEY").fix == "did you mean `em-iterations`?"


def test_read_only_profile_and_defaults_drift(world):
    state = S.batch_state(world)
    state.read_only = True
    state.provenance = {"defaults_sha256": "0" * 64}
    report = run(state, CHEAP)
    assert "PROFILE_READ_ONLY" in codes(report) and "DEFAULTS_CHANGED" in codes(report)
    state.provenance = {"defaults_sha256": "unknown"}
    assert "DEFAULTS_CHANGED" not in codes(run(state, CHEAP))


def test_command_that_cannot_be_built(world):
    state = WizardState(workflow="prepare-databases", name="empty")
    report = run(state)
    assert one(report, "ARGV_BUILD_ERROR").severity == "error"


# ------------------------------------------------------------------------------------ prepare

def _prepare_state(world, **extra):
    state = WizardState(workflow="prepare-databases", name="dbs")
    state.launch = {"python": "/opt/fillet/bin/python"}
    values = {"prepare.taxonomy-outdir": str(world.root / "db" / "tax"), "prepare.outdir": str(world.root / "db" / "nt"),
              "prepare.db-dir": str(world.root / "db" / "kraken"), "prepare.build-tier": "workstation"}
    values.update(extra)
    for key, value in values.items():
        state.set_option(key, value)
    return state


def test_prepare_profile_validates_and_checks_disk(world, monkeypatch):
    report = run(_prepare_state(world))
    assert report.errors == [], report.lines()
    monkeypatch.setattr(preflight, "free_gb", lambda path: 10.0)
    low = [i for i in run(_prepare_state(world)).issues if i.code == "DISK_LOW"]
    assert len(low) == 3 and all(i.page == "prepare_dbs" for i in low)


def test_prepare_tool_and_parse_checks(world, monkeypatch):
    monkeypatch.setattr(preflight, "which", lambda tool, extra=(): None)
    report = run(_prepare_state(world))
    text = " ".join(i.message for i in report.issues if i.code == "TOOL_MISSING")
    assert "update_blastdb.pl" in text and "krakenuniq-build" in text and "blastdbcmd" in text


# ------------------------------------------------------------------------------------- heavy

def test_heavy_tier_reports_snapshot_date_and_versions(world, monkeypatch):
    from fillet import manifest, versions
    monkeypatch.setattr(manifest, "get_nt_snapshot_date", lambda d, db_name="nt": "2026-07-20")
    monkeypatch.setattr(versions, "collect_versions", lambda **kw: {"fillet": {"version": "1.0.0"}, "lastal": {"version": "1609"}})
    report = run(S.batch_state(world), ALL_TIERS)
    assert one(report, "NT_SNAPSHOT_DATE").message.endswith("2026-07-20")
    assert "lastal 1609" in one(report, "VERSIONS_COLLECTED").message
    assert "heavy" in report.timings and report.tiers_run == ALL_TIERS


def test_heavy_tier_disagreement_and_failures(world, monkeypatch):
    from fillet import manifest, versions
    S.write_nt_manifest(world.nt, "2026-07-27")
    monkeypatch.setattr(manifest, "get_nt_snapshot_date", lambda d, db_name="nt": "2026-07-20")
    monkeypatch.setattr(versions, "collect_versions", lambda **kw: (_ for _ in ()).throw(RuntimeError("probe failed")))
    report = run(S.batch_state(world), ALL_TIERS)
    assert "NT_SNAPSHOT_DISAGREES" in codes(report) and "VERSIONS_FAILED" in codes(report)

    def boom(d, db_name="nt"):
        raise RuntimeError("no blastdbcmd")
    monkeypatch.setattr(manifest, "get_nt_snapshot_date", boom)
    assert "NT_SNAPSHOT_UNRESOLVED" in codes(run(S.batch_state(world), ALL_TIERS))


def test_heavy_tier_times_out_instead_of_hanging(world, monkeypatch):
    from fillet import manifest, versions
    monkeypatch.setattr(manifest, "get_nt_snapshot_date", lambda d, db_name="nt": "2026-07-20")
    monkeypatch.setattr(versions, "collect_versions", lambda **kw: time.sleep(1.0))
    started = time.perf_counter()
    report = run(S.batch_state(world), ALL_TIERS, heavy_timeout=0.05)
    assert time.perf_counter() - started < 0.9
    assert "timed out" in one(report, "VERSIONS_FAILED").message


def test_heavy_tier_is_never_part_of_the_default(world, monkeypatch):
    from fillet import manifest
    monkeypatch.setattr(manifest, "get_nt_snapshot_date", lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not run")))
    run(S.batch_state(world))


# ------------------------------------------------------------------------------ properties

def test_validation_never_writes_and_never_prompts(world, monkeypatch):
    def no_input(*a, **k):
        raise AssertionError("validation must not prompt")
    monkeypatch.setattr(builtins, "input", no_input)
    before = sorted(str(p.relative_to(world.root)) for p in world.root.rglob("*"))
    run(S.batch_state(world))
    run(S.batch_state(world, simulation=True))
    after = sorted(str(p.relative_to(world.root)) for p in world.root.rglob("*"))
    assert before == after
    assert not world.outdir.exists()


def test_internal_failure_is_reported_not_raised(world, monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("kaboom")
    monkeypatch.setattr(V, "_database_issues", boom)
    report = run(S.batch_state(world))
    item = one(report, "CHECK_INTERNAL_ERROR")
    assert "kaboom" in item.message and item.severity == "error"


def test_all_issues_have_known_codes_pages_and_severity(world):
    rows = S.sheet_rows(world.reads)
    rows[0].update(latitude="95", platform="X")
    state = _sheet_state(world, rows)
    state.options["em-iterations"] = "x"
    report = run(state)
    assert report.issues
    for item in report.issues:
        assert isinstance(item, Issue) and item.code in CODES and item.severity in ("error", "warning", "info")
        assert item.page in issues_mod.PAGES, item.line()


def test_bad_library_id_issue_carries_its_sheet_row():
    text = "library_id '../bad' cannot be used as a folder name: it contains a path separator ('/' or '\\\\')"
    item = V._sheet_error_issue(text, {"good": 0, "../bad": 1})
    assert item.code == "SHEET_BAD_ID" and item.row == 1 and item.field == "sheet.library_id"
