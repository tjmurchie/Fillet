"""Qt-free logic behind the Samples, Mode, Databases and Prepare pages: sheet operations, FASTQ pairing, row mapping,
round-trip export, run-name check, workflow choice and database provenance facts."""
from __future__ import annotations

import json
import os
import re

import pytest

import wizard_golden_support as gold
from fillet import batchmeta
from fillet.wizard import pagecore, sheetops
from fillet.wizard.emit import Sheet, SheetError, read_sheet, sheet_to_tsv
from fillet.wizard.state import WizardState

FIXTURE = (
    "Library ID\tsample_id\tplatform\tr1_path\tr2_path\tAGE_YEARS_BP\tsite_country\tlab_comment\tinclude\tis_control\tudg_treatment\n"
    "libA\tsA\tMiSeq\t/reads/a_R1.fastq.gz\t/reads/a_R2.fastq.gz\t13000\tChile\tkept: odd, \"quoted\"\tTRUE\tFALSE\tnone\n"
    "libB\t\tNextSeq1000\t/reads/b_R1.fastq.gz\t\t0013000\tPeru\t\tFALSE\tFALSE\t\n"
    "ctl1\tctl1\tMiSeq\t/reads/c_R1.fastq.gz\t\t\t\t\t\tTRUE\tunknown\n"
    "\t\t\t\t\t\t\t\t\t\t\n"
    "\t\tMiSeq\t/reads/d_R1.fastq.gz\t\t\t\t\t\t\t\n"
)


def _write(tmp_path, text=FIXTURE, name="sheet.tsv"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8", newline="")
    return str(path)


def test_canonical_names_and_aliases():
    assert sheetops.canonical("age_years_bp") == "age_BP"
    assert sheetops.canonical("Site Country") == "country"
    assert sheetops.canonical("lab_comment") == ""
    assert sheetops.column_kind("platform") == "choice"
    assert sheetops.column_kind("is_control") == "bool"
    assert sheetops.column_kind("R1_path") == "path"
    assert sheetops.column_kind("notes") == "text"
    assert "MiSeq" in sheetops.column_choices("platform")
    assert sheetops.column_choices("udg_treatment") == ("none", "full", "partial", "unknown")


def test_column_sets_keep_sheet_order_and_unknown_columns_only_in_all(tmp_path):
    sheet = read_sheet(_write(tmp_path))
    names = lambda idx: [sheet.columns[i] for i in idx]
    essential = names(sheetops.visible_columns(sheet, "Essential"))
    assert essential[0] == "Library ID" and "lab_comment" not in essential and "platform" in essential
    ecology = names(sheetops.visible_columns(sheet, "Ecology"))
    assert "AGE_YEARS_BP" in ecology and "site_country" in ecology and "platform" not in ecology
    assert names(sheetops.visible_columns(sheet, "All")) == sheet.columns
    assert "lab_comment" in names(sheetops.visible_columns(sheet, "All"))


def test_loaded_row_map_matches_the_real_loader(tmp_path):
    path = _write(tmp_path)
    sheet = read_sheet(path)
    rows = sheetops.loaded_row_map(sheet)
    samples = batchmeta.load_batch_metadata(path)
    assert [s["library_id"] for s in samples] == [sheet.rows[r][0] for r in rows] == ["libA", "ctl1"]
    assert sheetops.sheet_row_for_validator_row(sheet, 1) == rows[1]
    assert sheetops.sheet_row_for_validator_row(sheet, 9) is None


def test_summary_line_counts_libraries_controls_platforms_and_groups(tmp_path):
    sheet = read_sheet(_write(tmp_path))
    assert sheetops.summarise(sheet) == "2 libraries, 1 control, platform MiSeq, 2 merged groups"
    single = Sheet(columns=["library_id", "platform", "r1_path"], rows=[["x", "MiSeq", "/a"]])
    assert sheetops.summarise(single) == "1 library, 0 controls, platform MiSeq, 1 merged group"


@pytest.mark.parametrize("names,expected", [
    (["s1_R1_001.fastq.gz", "s1_R2_001.fastq.gz"], [("s1", "s1_R1_001.fastq.gz", "s1_R2_001.fastq.gz")]),
    (["/d/s2_1.fq.gz", "/d/s2_2.fq.gz"], [("s2", "/d/s2_1.fq.gz", "/d/s2_2.fq.gz")]),
    (["s3.R1.fastq", "s3.R2.fastq"], [("s3", "s3.R1.fastq", "s3.R2.fastq")]),
    (["s4-R1.fq", "s4-R2.fq"], [("s4", "s4-R1.fq", "s4-R2.fq")]),
    (["s5_R2.fastq.gz", "s5_R1.fastq.gz"], [("s5", "s5_R1.fastq.gz", "s5_R2.fastq.gz")]),
    (["Sample_S12_L001_R1_001.fastq.gz", "Sample_S12_L001_R2_001.fastq.gz"],
     [("Sample", "Sample_S12_L001_R1_001.fastq.gz", "Sample_S12_L001_R2_001.fastq.gz")]),
    (["lonely.fastq.gz"], [("lonely", "lonely.fastq.gz", None)]),
    (["only_R1.fastq.gz"], [("only", "only_R1.fastq.gz", None)]),
])
def test_fastq_pairing_patterns(names, expected):
    got = [(p.library_id, p.r1, p.r2) for p in sheetops.pair_fastqs(names)]
    assert got == expected


def test_pairing_mixes_pairs_singles_and_keeps_ids_unique():
    pairs = sheetops.pair_fastqs(["/a/x_R1.fq.gz", "/b/x_R1.fq.gz", "/a/x_R2.fq.gz", "/c/y.fq.gz"])
    assert [(p.library_id, bool(p.r2)) for p in pairs] == [("x", True), ("x_2", False), ("y", False)]
    assert pairs[0].r2 == "/a/x_R2.fq.gz"                     # mates are only joined inside one folder


def test_infer_library_id_strips_known_extensions():
    assert sheetops.infer_library_id("/z/reads_ab.fasta.gz") == "reads_ab"
    assert sheetops.infer_library_id("/z/lib1.bam") == "lib1"
    assert sheetops.infer_library_id("/z/odd.name.txt") == "odd.name"


def test_add_fastq_rows_creates_missing_columns_and_unique_ids():
    sheet = sheetops.new_sheet(["platform"])
    added = sheetops.add_fastq_rows(sheet, sheetops.pair_fastqs(["a_R1.fq", "a_R2.fq", "b.fq"]))
    assert added == [0, 1] and sheet.edited
    assert sheet.columns[:1] == ["platform"] and {"library_id", "r1_path", "r2_path"} <= set(sheet.columns)
    again = sheetops.add_fastq_rows(sheet, sheetops.pair_fastqs(["a_R1.fq", "a_R2.fq"]))
    lib = sheetops.column_index(sheet, "library_id")
    assert [sheet.rows[r][lib] for r in again] == ["a_2"]


def test_export_tsv_round_trip_is_byte_identical_and_keeps_every_column(tmp_path):
    path = _write(tmp_path)
    sheet = read_sheet(path)
    out = sheetops.export_sheet(sheet, str(tmp_path / "out.tsv"))
    assert open(out, encoding="utf-8", newline="").read() == sheet_to_tsv(sheet)
    again = read_sheet(out)
    assert sheetops.sheets_equal(sheet, again)
    assert again.columns == ["Library ID", "sample_id", "platform", "r1_path", "r2_path", "AGE_YEARS_BP", "site_country", "lab_comment",
                             "include", "is_control", "udg_treatment"]
    assert again.rows[1][5] == "0013000"                      # text that looks like a number is not reformatted
    assert 'kept: odd, "quoted"' in again.rows[0]


def test_export_csv_and_xlsx_round_trip(tmp_path):
    sheet = read_sheet(_write(tmp_path))
    csv_out = sheetops.export_sheet(sheet, str(tmp_path / "out.csv"))
    assert sheetops.sheets_equal(sheet, read_sheet(csv_out))
    xlsx_out = sheetops.export_sheet(sheet, str(tmp_path / "out.xlsx"))
    back = read_sheet(xlsx_out)
    assert back.columns == sheet.columns
    assert [r[:5] for r in back.rows] == [r[:5] for r in sheet.rows]
    assert [r[5] for r in back.rows][1] == "0013000"          # written as text, so the zeros survive
    import openpyxl
    book = openpyxl.load_workbook(xlsx_out)
    head = book.active.cell(row=1, column=sheet.columns.index("r1_path") + 1)
    assert head.fill.fgColor.rgb.endswith("1F3864")           # mandatory columns use the template's navy header


def test_export_never_overwrites_the_original(tmp_path):
    path = _write(tmp_path)
    sheet = read_sheet(path)
    before = open(path, "rb").read()
    with pytest.raises(SheetError):
        sheetops.export_sheet(sheet, path)
    with pytest.raises(SheetError):
        sheetops.export_sheet(Sheet(columns=["a"], rows=[]), path, protect=[path])
    assert open(path, "rb").read() == before


def test_fill_remove_and_cell_edits_mark_the_sheet_edited(tmp_path):
    sheet = read_sheet(_write(tmp_path))
    assert not sheet.edited
    col = sheetops.column_index(sheet, "platform")
    assert sheetops.fill_column(sheet, col, "NovaSeqX", rows=[0, 2]) == 2 and sheet.edited
    assert [sheet.rows[r][col] for r in range(3)] == ["NovaSeqX", "NextSeq1000", "NovaSeqX"]
    assert sheetops.fill_column(sheet, col, "NovaSeqX", rows=[0]) == 0
    assert sheetops.remove_rows(sheet, [0, 99]) == 1 and len(sheet.rows) == 3
    assert sheetops.set_cell(sheet, 0, 2, "MiSeq") and not sheetops.set_cell(sheet, 0, 2, "MiSeq")


def test_append_sheet_matches_columns_by_name_and_alias():
    base = Sheet(columns=["library_id", "age_BP"], rows=[["a", "1"]])
    other = Sheet(columns=["extra", "age_years_bp", "library_id"], rows=[["x", "2", "b"]])
    assert sheetops.append_sheet(base, other) == 1
    assert base.columns == ["library_id", "age_BP", "extra"]
    assert base.rows == [["a", "1", ""], ["b", "2", "x"]] and base.edited


def test_new_from_template_drops_the_description_row(tmp_path):
    path = str(tmp_path / "t.tsv")
    sheet = sheetops.new_from_template(path)
    assert sheet.edited and os.path.exists(path)
    assert len(sheet.rows) == 1 and sheet.rows[0][0] == "NHB-7-Lib1"
    assert sheetops.loaded_row_map(sheet) == [0]


def test_ensure_column_adds_once(tmp_path):
    sheet = read_sheet(_write(tmp_path))
    n = len(sheet.columns)
    idx = sheetops.ensure_column(sheet, "latitude")
    assert idx == n and sheet.edited and sheetops.ensure_column(sheet, "latitude") == idx
    assert sheetops.ensure_column(sheet, "age_BP") == sheetops.column_index(sheet, "age_years_bp")
    assert "latitude" not in sheetops.missing_template_columns(sheet)


# ------------------------------------------------------------------------------------------ run name, workflow

@pytest.mark.parametrize("name,ok", [("Patagonia_2026", True), ("a.b-c_d", True), ("", False), ("has space", False),
                                     ("-leading", False), ("semi;colon", False), (" pad", False), ("x" * 80, False)])
def test_slug_check(name, ok):
    assert (pagecore.slug_problem(name) is None) is ok


def test_mode_choices_map_to_workflows_and_back():
    state = WizardState(workflow="batch", name="x")
    for mode, kind, workflow, from_stage in (("single", "", "metagenome", None), ("reclassify", "tabular", "classify", None),
                                             ("reclassify", "metagenome", "metagenome", "classify"),
                                             ("prepare", "", "prepare-databases", "classify"),      # kept, not used
                                             ("batch", "", "batch", None)):
        pagecore.apply_mode(state, mode, kind or "tabular")
        assert state.workflow == workflow and state.options.get("from-stage") == from_stage
        assert pagecore.mode_of(state) == (mode, kind)


def test_values_that_stop_applying_are_listed_but_kept():
    state = WizardState(workflow="batch", name="x")
    state.set_option("metadata", "/m.tsv")
    state.set_option("shared-db", False)
    ids = pagecore.apply_mode(state, "single")
    assert set(ids) == {"metadata", "shared-db"} and state.options["metadata"] == "/m.tsv"
    assert "2 settings do not apply" in pagecore.irrelevant_summary(state)
    assert pagecore.irrelevant_options(state, "batch") == []


# ------------------------------------------------------------------------------------------ databases

def _mk(tmp_path, nt_folder="2026-07-20", nt_manifest="2026-07-20", tax="2026-06-11", kraken_nt="2026-07-20", kraken_tax="2026-06-11"):
    nt = tmp_path / "blastdb" / nt_folder
    nt.mkdir(parents=True)
    if nt_manifest:
        (nt / "fillet_manifest.json").write_text(json.dumps({"source": {"nt_snapshot_date": nt_manifest}}))
    (nt / "nt.00.nin").write_text("x")
    taxd = tmp_path / "taxdb" / tax
    taxd.mkdir(parents=True)
    (taxd / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    (taxd / "names.dmp").write_text("1\t|\troot\t|\n")
    k = tmp_path / "kraken"
    k.mkdir()
    (k / "database.kdb").write_text("x")
    (k / "database.idx").write_text("x")
    (k / "fillet_manifest.json").write_text(json.dumps({"source": {"nt_snapshot_date": kraken_nt,
                                                                   "ncbi_taxonomy": {"path": str(tmp_path / "taxdb" / kraken_tax)}}}))
    return str(taxd / "nodes.dmp"), str(taxd / "names.dmp"), str(nt), str(k)


def test_database_facts_badges_and_agreement(tmp_path):
    nodes, names, nt, kraken = _mk(tmp_path)
    facts = pagecore.database_facts(nodes, names, nt, kraken)
    assert re.fullmatch(r"taxonomy file date \d{4}-\d\d-\d\d \(folder 2026-06-11\)", facts.taxonomy)
    assert facts.nt == "snapshot 2026-07-20 (manifest)"
    assert facts.kraken == "built from NT 2026-07-20, taxonomy folder 2026-06-11 (manifest; taxonomy date from the recorded folder name)" and facts.kraken_layout == "KrakenUniq database"
    assert facts.nt_index_found is False
    oks = [t for level, t in facts.consistency if level == "ok"]
    assert any(t.startswith("NT snapshot: paired (NT 2026-07-20") for t in oks)
    assert any(t.startswith("Taxonomy: paired") for t in oks)


def test_database_facts_folder_date_label_when_there_is_no_manifest(tmp_path):
    nodes, names, nt, kraken = _mk(tmp_path, nt_manifest="")
    facts = pagecore.database_facts(nodes, names, nt, None)
    assert facts.nt == "snapshot 2026-07-20 (from folder name)"


def test_database_facts_flags_mismatching_dates(tmp_path):
    nodes, names, nt, kraken = _mk(tmp_path, kraken_nt="2026-03-01", kraken_tax="2026-01-01")
    facts = pagecore.database_facts(nodes, names, nt, kraken)
    texts = " | ".join(t for _l, t in facts.consistency)
    assert all(level != "ok" for level, _ in facts.consistency)
    assert "2026-07-20" in texts and "2026-03-01" in texts and "taxonomy" in texts


def test_database_facts_screener_mismatch_and_uniqueness_index(tmp_path):
    nodes, names, nt, kraken = _mk(tmp_path)
    facts = pagecore.database_facts(nodes, names, nt, kraken, screener="kraken2", uniqueness_index="/x/nt_accession_index.tsv.gz")
    texts = " | ".join(t for _l, t in facts.consistency)
    assert "holds a KrakenUniq database" in texts and "NT accession index" in texts


def test_nt_index_detection(tmp_path):
    nodes, names, nt, kraken = _mk(tmp_path)
    open(os.path.join(nt, "nt_accession_index.tsv.gz"), "w").write("x")
    assert pagecore.database_facts(nodes, names, nt, None).nt_index_found is True


def test_names_guess_and_settings_defaults():
    assert pagecore.guess_names_path("/t/2026/nodes.dmp") == "/t/2026/names.dmp"
    assert pagecore.guess_names_path("/t/other.txt") == ""
    assert pagecore.settings_path_defaults("/tax", "/nt") == {"nodes": "/tax/nodes.dmp", "names": "/tax/names.dmp", "blast-db-dir": "/nt"}
    assert pagecore.settings_path_defaults("/tax/nodes.dmp", "") == {"nodes": "/tax/nodes.dmp", "names": "/tax/names.dmp"}
    assert pagecore.settings_path_defaults("", "") == {}


def test_prepare_presence_detects_existing_products(tmp_path):
    nodes, names, nt, kraken = _mk(tmp_path)
    got = pagecore.prepare_presence(str(tmp_path / "taxdb"), nt, kraken)
    assert set(got) == {"taxonomy", "nt", "kraken"}
    assert pagecore.prepare_presence(str(tmp_path / "nothing"), str(tmp_path / "nope"), None) == {}


def test_path_status_kinds(tmp_path):
    f = tmp_path / "f.txt"
    f.write_text("x")
    assert pagecore.path_status("", "file") == "empty"
    assert pagecore.path_status(str(f), "file") == "ok"
    assert pagecore.path_status(str(f), "dir") == "wrong_type"
    assert pagecore.path_status(str(tmp_path), "file") == "wrong_type"
    assert pagecore.path_status(str(tmp_path / "gone"), "file") == "missing"
    assert pagecore.path_status(str(tmp_path / "gone"), "dir", must_exist=False) == "new"
    assert pagecore.path_status(str(tmp_path / "prefix_x"), "prefix") == "ok"
    assert pagecore.path_status(str(tmp_path / "no" / "prefix_x"), "prefix") == "missing"


def test_gold_prepare_state_is_usable_by_the_page_logic():
    assert pagecore.mode_of(gold.prepare_databases()) == ("prepare", "")
