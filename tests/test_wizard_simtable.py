"""Simulation truth table (no Qt): reading and pasting, checks, the manifest and design files, and the profile table.

The manifest is checked against the engine's own reader (``fillet.simulation.load_ground_truth_manifest``)."""
from __future__ import annotations

import os

import pytest

from fillet import simulation
from fillet.wizard import fossiltable as ft
from fillet.wizard import simtable as st
from fillet.wizard.emit import Sheet, SheetError
from fillet.wizard.profile import load_profile, render_profile, save_profile
from fillet.wizard.state import WizardState

FINALV1_STYLE = ("accession,spp,sim_tax_path,taxid\n"
                 "NC_019738.1,Allocoleopsis franciscana,NCBI;cellular organisms;Bacteria;Allocoleopsis franciscana;,2886352\n"
                 "NC_019739.1,Allocoleopsis franciscana,NCBI;cellular organisms;Bacteria;Allocoleopsis franciscana;,2886352\n"
                 "NC_000001.1,Bison bison,NCBI;x;,9901\n")


def fake_index(tmp_path):
    nodes = ("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\torder\t|\n3\t|\t2\t|\tfamily\t|\n4\t|\t3\t|\tgenus\t|\n5\t|\t4\t|\tspecies\t|\n"
             "6\t|\t4\t|\tspecies\t|\n7\t|\t3\t|\tgenus\t|\n8\t|\t1\t|\tclass\t|\n")
    names = ("1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tArtiodactyla\t|\t\t|\tscientific name\t|\n"
             "3\t|\tBovidae\t|\t\t|\tscientific name\t|\n4\t|\tBison\t|\tBison <Bison>\t|\tscientific name\t|\n"
             "5\t|\tBison bison\t|\t\t|\tscientific name\t|\n5\t|\tAmerican bison\t|\t\t|\tcommon name\t|\n"
             "6\t|\tBison priscus\t|\t\t|\tscientific name\t|\n7\t|\tBos\t|\t\t|\tscientific name\t|\n"
             "8\t|\tMammalia\t|\t\t|\tscientific name\t|\n")
    (tmp_path / "nodes.dmp").write_text(nodes)
    (tmp_path / "names.dmp").write_text(names)
    return ft.TaxonIndex(ft.TaxonomyFiles(str(tmp_path / "nodes.dmp"), str(tmp_path / "names.dmp"))).load()


def table(*rows):
    return Sheet(columns=list(st.COLUMNS), rows=[list(r) for r in rows], edited=True, source=None)


def row(name="", taxid="", acc="", group="", lib="", rp="", pct="", damage="", notes=""):
    return [lib, name, taxid, group, acc, rp, pct, damage, notes]


# ------------------------------------------------------------------------------------------ reading and pasting

def test_paste_with_header_matches_columns_by_name_and_ignores_unknown_ones():
    sheet, notes = st.parse_text("species\tncbi_taxid\tweird\taccession\tdamage\nBison bison\t5\tx\tNC_1.1\tyes\n")
    assert sheet.columns == list(st.COLUMNS)
    assert sheet.rows == [row("Bison bison", "5", "NC_1.1", damage="on")]
    assert any("weird" in n for n in notes)


def test_paste_without_header_takes_cells_in_table_order():
    sheet, _ = st.parse_text("Bison bison\t5\ttissue\tNC_1.1; NC_2.1\t1000\t50\toff\tnote")
    assert sheet.rows == [row("Bison bison", "5", "NC_1.1; NC_2.1", "tissue", "", "1000", "50", "off", "note")]


def test_paste_csv_and_digits_only_name_becomes_a_taxid():
    sheet, _ = st.parse_text("9901\n9913\n")
    assert [r[2] for r in sheet.rows] == ["9901", "9913"] and all(r[1] == "" for r in sheet.rows)
    sheet, _ = st.parse_text("name,accessions\n\"Bison bison\",\"NC_1.1,NC_2.1\"\n")
    assert sheet.rows[0][1] == "Bison bison" and sheet.rows[0][4] == "NC_1.1; NC_2.1"


def test_a_proportion_column_is_a_fraction_converted_to_percent():
    sheet, notes = st.parse_text("name\taccession\tproportion\nA a\tX1\t0.25\nB b\tX2\t0.75\n")
    assert [r[6] for r in sheet.rows] == ["25", "75"]
    assert any("percent" in n for n in notes)


def test_empty_text_is_an_error():
    with pytest.raises(SheetError):
        st.parse_text("   \n")


def test_a_manifest_in_the_final_v1_layout_loads_with_one_row_per_taxon(tmp_path):
    path = tmp_path / "ground_truth_manifest.csv"
    path.write_text(FINALV1_STYLE)
    sheet, notes = st.read_table(str(path))
    assert [(r[1], r[2], r[4]) for r in sheet.rows] == [("Allocoleopsis franciscana", "2886352", "NC_019738.1; NC_019739.1"),
                                                         ("Bison bison", "9901", "NC_000001.1")]
    assert any("merged" in n for n in notes) and any("sim_tax_path" in n for n in notes)


def test_file_without_a_known_header_is_refused(tmp_path):
    path = tmp_path / "x.tsv"
    path.write_text("foo\tbar\n1\t2\n")
    with pytest.raises(SheetError):
        st.read_table(str(path))


# ------------------------------------------------------------------------------------------ checks

def problems_of(sheet, **kw):
    return [(p.row, p.severity, p.text) for p in st.validate(sheet, **kw)]


def test_clean_table_has_no_problems_with_a_taxonomy(tmp_path):
    index = fake_index(tmp_path)
    sheet = table(row("Bison bison", "5", "NC_1.1", pct="60"), row("Bison priscus", "6", "NC_2.1", pct="40"))
    assert st.validate(sheet, index=index) == []


def test_unknown_taxon_and_unknown_taxid_are_errors(tmp_path):
    index = fake_index(tmp_path)
    found = problems_of(table(row("Nothing here", "", "NC_1.1"), row("", "999", "NC_2.1")), index=index)
    assert (0, "error", "'Nothing here' is not in the loaded NCBI taxonomy: check the spelling or give the taxid") in found
    assert any(r == 1 and s == "error" and "taxid 999" in t for r, s, t in found)


def test_name_and_taxid_that_disagree_is_a_warning(tmp_path):
    index = fake_index(tmp_path)
    found = problems_of(table(row("Bison priscus", "5", "NC_1.1")), index=index)
    assert any(s == "warning" and "taxid 5 is Bison bison" in t for _r, s, t in found)


def test_without_a_taxonomy_the_taxa_are_not_checked_and_that_is_said():
    found = problems_of(table(row("Anything", "", "NC_1.1")))
    assert any(r is None and s == "warning" and "not checked" in t for r, s, t in found)
    assert not any(s == "error" for _r, s, _t in found)


def test_row_without_a_taxon_and_bad_taxid_are_errors():
    found = problems_of(table(row("", "", "NC_1.1"), row("X y", "abc", "NC_2.1")))
    assert (0, "error", "this row has no taxon: give a scientific name or an NCBI taxid") in found
    assert any(r == 1 and s == "error" and "not an NCBI taxid" in t for r, s, t in found)


def test_duplicate_taxon_in_one_library_warns_but_not_across_libraries():
    found = problems_of(table(row("A a", "1", "X1.1"), row("A a", "1", "X2.1")))
    assert any(r == 1 and s == "warning" and "repeats row 1" in t for r, s, t in found)
    found = problems_of(table(row("A a", "1", "X1.1", lib="L1"), row("A a", "1", "X1.1", lib="L2")))
    assert not any("repeats" in t for _r, _s, t in found)


def test_one_accession_for_two_taxa_is_an_error_even_across_versions():
    found = problems_of(table(row("A a", "1", "NC_1.1"), row("B b", "2", "NC_1.2")))
    assert any(r == 1 and s == "error" and "already used" in t for r, s, t in found)
    assert not [p for p in problems_of(table(row("A a", "1", "NC_1.1"), row("A a", "1", "NC_1.2"))) if p[1] == "error"]


def test_malformed_accessions_and_missing_accession():
    found = problems_of(table(row("A a", "1", "NC_1.1:-:5"), row("B b", "2", "")))
    assert any(r == 0 and s == "error" and "is not an accession" in t for r, s, t in found)
    assert any(r == 1 and s == "warning" and "no reference accession" in t for r, s, t in found)


def test_proportions_must_add_up_per_library_and_the_total_is_visible():
    sheet = table(row("A a", "1", "X1.1", pct="60"), row("B b", "2", "X2.1", pct="30"))
    found = problems_of(sheet)
    assert any(r is None and "add up to 90%" in t for r, _s, t in found)
    assert "proportions add up to 90%" in st.summarise(sheet)
    ok = table(row("A a", "1", "X1.1", pct="60.2"), row("B b", "2", "X2.1", pct="39.6"))
    assert not any("add up" in t for _r, _s, t in problems_of(ok))
    per_lib = table(row("A a", "1", "X1.1", pct="100", lib="L1"), row("B b", "2", "X2.1", pct="50", lib="L2"))
    assert any("'L2'" in t and "50%" in t for _r, _s, t in problems_of(per_lib))
    assert "L1 100%" in st.summarise(per_lib) and "L2 50%" in st.summarise(per_lib)


def test_read_pairs_pct_and_damage_values_are_checked():
    found = problems_of(table(row("A a", "1", "X1.1", rp="1.5", pct="120", damage="maybe")))
    texts = " | ".join(t for _r, _s, t in found)
    assert "read_pairs should be a whole number" in texts and "percent from 0 to 100" in texts and "damage is on or off" in texts


def test_library_not_in_the_sample_sheet_warns():
    found = problems_of(table(row("A a", "1", "X1.1", lib="L9")), libraries=["L1", "L2"])
    assert any("library 'L9' is not in the sample sheet" in t for _r, _s, t in found)
    assert not any("sample sheet" in t for _r, _s, t in problems_of(table(row("A a", "1", "X1.1", lib="*")), libraries=["L1"]))


def test_summary_counts_taxa_accessions_and_read_pairs():
    text = st.summarise(table(row("A a", "1", "X1.1; X2.1", rp="1000"), row("B b", "2", "X3.1", rp="2,500")))
    assert text.startswith("2 taxa, 3 reference accessions") and "3,500 read pairs" in text


# ------------------------------------------------------------------------------------------ manifest and design files

def test_manifest_is_exactly_what_the_engine_reads(tmp_path):
    sheet = table(row("Bison bison", "9901", "NC_000001.1; NC_000002.1"), row("Escherichia coli", "562", "NC_000913.3"),
                  row("Only name", "", "NZ_CP060822.1"))
    result = st.write_files(sheet, str(tmp_path), "my run")
    assert os.path.basename(result["manifest"]) == "my_run" + st.MANIFEST_SUFFIX
    assert open(result["manifest"]).read().splitlines()[0] == "accession,spp,taxid"
    man = simulation.load_ground_truth_manifest(result["manifest"])
    assert man.accessions == ["NC_000001.1", "NC_000002.1", "NC_000913.3", "NZ_CP060822.1"]
    assert man.entries["NC_000002.1"] == ("9901", "Bison bison")
    assert man.entries["NC_000913.3"] == ("562", "Escherichia coli")
    assert man.entries["NZ_CP060822.1"] == (None, "Only name")          # a name-only row is still a valid manifest row
    assert man.entries["CP060822"] == (None, "Only name")               # and resolves without the NZ_ prefix and the version
    assert not man.conflicts


def test_manifest_with_a_taxon_in_two_libraries_lists_the_accession_once(tmp_path):
    sheet = table(row("A a", "1", "X1.1", lib="L1"), row("A a", "1", "X1.1", lib="L2"))
    rows, conflicts = st.manifest_rows(sheet)
    assert rows == [("X1.1", "A a", "1")] and conflicts == []


def test_conflicting_accession_refuses_to_write_and_writes_nothing(tmp_path):
    sheet = table(row("A a", "1", "X1.1"), row("B b", "2", "X1.1"))
    with pytest.raises(st.SimTableError):
        st.write_files(sheet, str(tmp_path), "run")
    assert os.listdir(str(tmp_path)) == []


def test_table_without_accessions_writes_the_design_only(tmp_path):
    result = st.write_files(table(row("A a", "1", "")), str(tmp_path), "run")
    assert result["manifest"] == "" and os.path.isfile(result["design"])
    assert not os.path.exists(str(tmp_path / ("run" + st.MANIFEST_SUFFIX)))


def test_missing_folder_is_an_error_and_names_the_folder(tmp_path):
    with pytest.raises(st.SimTableError, match="does not exist"):
        st.write_files(table(row("A a", "1", "X1.1")), str(tmp_path / "nope"), "run")


def test_design_table_round_trips_through_read_table(tmp_path):
    sheet = table(row("Bison bison", "9901", "NC_1.1; NC_2.1", "tissue", "L1", "1000", "60", "on", "a note"),
                  row("E coli", "562", "NC_3.1", "bacterium", "L1", "", "40", "off", ""))
    result = st.write_files(sheet, str(tmp_path), "run")
    loaded, notes = st.read_table(result["design"])
    assert loaded.columns == sheet.columns and loaded.rows == sheet.rows and notes == []


def test_blank_rows_are_not_written(tmp_path):
    sheet = table(row("A a", "1", "X1.1"), st.blank_row())
    result = st.write_files(sheet, str(tmp_path), "run")
    assert len(open(result["design"]).read().splitlines()) == 2


def test_default_paths_sanitise_the_run_name():
    m, d = st.default_paths("/x", "Yukon run / 2026")
    assert m == "/x/Yukon_run_2026" + st.MANIFEST_SUFFIX and d == "/x/Yukon_run_2026" + st.DESIGN_SUFFIX
    assert st.default_paths("/x", "")[0] == "/x/run" + st.MANIFEST_SUFFIX


# ------------------------------------------------------------------------------------------ the profile table

def test_table_state_round_trip_and_empty_table_is_not_stored():
    sheet = table(row("A a", "1", "X1.1; X2.1", "tissue", pct="100"), row("B b", "2", "X3.1"))
    stored = st.table_to_state(sheet, folder="/x", manifest="/x/m.csv", design="/x/d.tsv")
    assert stored["folder"] == "/x" and list(stored["taxa"]) == ["001", "002"]
    assert stored["taxa"]["002"] == {"scientific_name": "B b", "taxid": "2", "accessions": "X3.1"}          # empty cells are left out
    back = st.table_from_state(stored)
    assert back.rows == sheet.rows and back.columns == sheet.columns and back.edited is False
    assert st.table_to_state(table(st.blank_row())) == {} and st.table_from_state({}).rows == []
    assert st.table_to_state(table(st.blank_row()), folder="/x") == {"folder": "/x"}        # a chosen folder is remembered


def test_profile_round_trip_keeps_the_table_and_the_manifest_option(tmp_path):
    state = WizardState(workflow="batch", name="simrun")
    state.options["simulation"] = True
    state.options["simulation-ground-truth-manifest"] = str(tmp_path / "m.csv")
    sheet = table(row("Bison bison", "9901", "NC_1.1", "tissue", pct="100", notes='quote " and\ttab'))
    state.simulation = st.table_to_state(sheet, folder=str(tmp_path), manifest=str(tmp_path / "m.csv"))
    path = str(tmp_path / "simrun.fillet_run.toml")
    text = save_profile(state, path)
    assert "[simulation.taxa.001]" in text and "[inputs]" in text and "simulation-ground-truth-manifest" in text
    loaded = load_profile(path)
    assert st.table_from_state(loaded.simulation).rows == sheet.rows
    assert loaded.options["simulation-ground-truth-manifest"] == str(tmp_path / "m.csv")
    assert render_profile(loaded).split("modified", 1)[1].split("\n", 1)[1] == text.split("modified", 1)[1].split("\n", 1)[1]


def test_unknown_keys_in_the_simulation_table_survive_a_resave(tmp_path):
    state = WizardState(workflow="batch", name="simrun")
    state.simulation = st.table_to_state(table(row("A a", "1", "X1.1")))
    path = str(tmp_path / "p.fillet_run.toml")
    save_profile(state, path)
    text = open(path).read().replace("[simulation]", "[simulation]\nfuture_key = \"kept\"", 1)
    if "[simulation]" not in open(path).read():                    # only sub-tables were written: add the parent table by hand
        text = open(path).read() + "\n[simulation]\nfuture_key = \"kept\"\n"
    open(path, "w").write(text)
    loaded = load_profile(path)
    assert loaded.simulation.get("future_key") == "kept"
    assert 'future_key = "kept"' in save_profile(loaded, path)


def test_profile_without_a_simulation_table_writes_none(tmp_path):
    state = WizardState(workflow="batch", name="plain")
    assert "[simulation" not in render_profile(state)


def test_older_profile_readers_keep_the_table_as_an_unknown_table(tmp_path):
    """A reader that does not know the table (any version before this one) must keep it: the profile keeps its raw text."""
    state = WizardState(workflow="batch", name="simrun")
    state.simulation = st.table_to_state(table(row("A a", "1", "X1.1")))
    path = str(tmp_path / "p.fillet_run.toml")
    save_profile(state, path)
    from fillet.wizard import profile
    old_reader_tables = profile.TABLE_ORDER                       # what a reader before this version iterates over
    assert "simulation" not in old_reader_tables
    loaded = load_profile(path)
    assert "simulation" in loaded.raw_passthrough                 # kept verbatim, not reported as an error
    assert not [m for m in loaded.messages if m.severity == "error"]
