"""Template files (no Qt): each template reads back through the reader the run uses; nothing is overwritten."""
from __future__ import annotations

import os

import pytest

from fillet.wizard import sheetedit, sheetops, templates as tp
from fillet.wizard.emit import read_sheet

IDS = list(tp.TEMPLATES)


def _variants():
    for tid, tpl in tp.TEMPLATES.items():
        for v in tpl.variants:
            yield tid, v


@pytest.mark.parametrize("tid,variant", list(_variants()))
def test_first_line_is_the_header_with_no_comment(tmp_path, tid, variant):
    path = tp.write(tid, str(tmp_path / "t.tsv"), variant, with_example=False)
    first = open(path, encoding="utf-8").readline().rstrip("\n")
    assert not first.startswith("#")
    assert first.split("\t") == tp.get(tid).columns(variant)
    assert len(open(path, encoding="utf-8").read().splitlines()) == 1


@pytest.mark.parametrize("tid,variant", list(_variants()))
def test_example_row_has_one_cell_per_column_and_is_marked(tmp_path, tid, variant):
    tpl = tp.get(tid)
    assert len(tpl.example(variant)) == len(tpl.columns(variant))
    text = tp.render(tid, variant, True)
    assert len(text.splitlines()) == 2
    assert all(len(line.split("\t")) == len(tpl.columns(variant)) for line in text.splitlines())


def test_metadata_columns_are_the_real_ones():
    assert tp.get("metadata").columns("Full") == sheetops.template_headers()
    assert tp.get("metadata").columns("Essential") == sheetedit.template_columns("Essential")
    assert tp.get("metadata").columns("Ecology") == sheetedit.template_columns("Ecology")


@pytest.mark.parametrize("variant", sheetedit.TEMPLATE_KINDS)
def test_metadata_round_trips_through_the_sheet_reader_and_validator(tmp_path, variant):
    path = tp.write("metadata", str(tmp_path / "m.tsv"), variant, with_example=True)
    sheet = read_sheet(path)
    assert sheet.columns == tp.get("metadata").columns(variant)
    assert len(sheet.rows) == 1
    assert not sheetops.missing_template_columns(sheet) or variant != "Full"
    res = tp.check_filled("metadata", path, variant)
    assert res.ok, res.errors
    assert res.rows == 1 and res.has_example
    assert any("example row" in w.lower() for w in res.warnings)


def test_metadata_without_example_has_no_rows_yet(tmp_path):
    path = tp.write("metadata", str(tmp_path / "m.tsv"), "Essential", with_example=False)
    res = tp.check_filled("metadata", path)
    assert not res.ok and "no rows" in res.text()


def test_fossil_round_trips_through_the_run_reader(tmp_path):
    from fillet import io as fio
    from fillet.wizard import fossiltable as ft
    path = tp.write("fossil", str(tmp_path / "f.tsv"), with_example=True)
    records = fio.read_fossil_table_structured(path)
    assert [r["taxon"] for r in records] == ["9900"]
    assert ft.read_table(path).columns == list(ft.STANDARD_COLUMNS)
    res = tp.check_filled("fossil", path)
    assert res.ok and res.has_example and res.rows == 1


def test_fossil_template_matches_the_fossil_tab_template(tmp_path):
    from fillet.wizard import fossiltable as ft
    assert tp.get("fossil").columns("") == list(ft.template_sheet().columns)
    path = ft.write_template(str(tmp_path / "a.tsv"))
    other = tp.write("fossil", str(tmp_path / "b.tsv"), with_example=True)
    a = open(path, encoding="utf-8").read().splitlines()
    b = open(other, encoding="utf-8").read().splitlines()
    assert a[0] == b[0]


def test_plausible_taxa_round_trips_through_the_loader(tmp_path):
    from fillet import palaeo_geo
    path = tp.write("plausible-taxa", str(tmp_path / "p.tsv"), with_example=True)
    assert palaeo_geo.load_plausible_taxa(path) == {"Zea mays": 1.5}
    res = tp.check_filled("plausible-taxa", path)
    assert res.ok and res.has_example


def test_never_implausible_round_trips_through_the_loader(tmp_path):
    from fillet import palaeo_geo
    path = tp.write("never-implausible", str(tmp_path / "n.tsv"), with_example=True)
    assert palaeo_geo.load_never_classes(path) == {"Canis lupus familiaris": "domesticate"}
    assert palaeo_geo.load_name_list(path) == ["Canis lupus familiaris"]
    palaeo_geo.validate_researcher_inputs(never_implausible_path=path)
    res = tp.check_filled("never-implausible", path)
    assert res.ok and any("replaces" in n for n in res.notes)


def test_captive_prone_round_trips_through_the_loader(tmp_path):
    from fillet import palaeo_geo
    path = tp.write("captive-prone", str(tmp_path / "c.tsv"), with_example=True)
    assert palaeo_geo.load_captive_prone(path) == {"Ginkgo": "ornamental"}
    palaeo_geo.validate_researcher_inputs(captive_prone_path=path)


def test_regional_taxa_round_trips_through_the_reader(tmp_path):
    from fillet import io as fio
    path = tp.write("regional-taxa", str(tmp_path / "r.tsv"), with_example=True)
    table = fio.read_regional_taxa(path)
    assert set(table) == {"Bison bison", "9901"}
    assert float(table["9901"]["weight"]) == 1.25
    res = tp.check_filled("regional-taxa", path)
    assert res.ok and res.has_example


def test_never_overwrites_and_adds_a_suffix(tmp_path):
    target = str(tmp_path / "t.tsv")
    first = tp.write("plausible-taxa", target)
    (tmp_path / "t.tsv").write_text("keep me\n", encoding="utf-8")
    second = tp.write("plausible-taxa", target)
    third = tp.write("plausible-taxa", target)
    assert first == target and second == str(tmp_path / "t_1.tsv") and third == str(tmp_path / "t_2.tsv")
    assert (tmp_path / "t.tsv").read_text(encoding="utf-8") == "keep me\n"


def test_readme_is_written_next_to_the_file_and_never_overwrites(tmp_path):
    target = str(tmp_path / "t.tsv")
    first = tp.write("captive-prone", target, readme=True)
    guide = tp.readme_path_for(first)
    assert os.path.isfile(guide)
    text = open(guide, encoding="utf-8").read()
    for column in tp.get("captive-prone").columns(""):
        assert column in text
    assert "tab-separated" in text and "replaces" in text
    (tmp_path / "t_columns.txt").write_text("mine", encoding="utf-8")
    again = tp.write("captive-prone", str(tmp_path / "t.tsv"), readme=True)
    assert again == str(tmp_path / "t_1.tsv")
    assert (tmp_path / "t_columns.txt").read_text(encoding="utf-8") == "mine"
    assert os.path.isfile(tmp_path / "t_1_columns.txt")


@pytest.mark.parametrize("tid,variant", list(_variants()))
def test_readme_names_every_column(tid, variant):
    text = tp.readme_text(tid, variant)
    for column in tp.get(tid).columns(variant):
        assert column in text
    assert "Load a filled template" in text


def test_other_extensions_become_tsv(tmp_path):
    assert tp.write("plausible-taxa", str(tmp_path / "x.csv")).endswith("x.tsv")
    assert tp.write("plausible-taxa", str(tmp_path / "y")).endswith("y.tsv")
    assert tp.write("plausible-taxa", str(tmp_path / "z.txt")).endswith("z.txt")


def test_write_in_folder_uses_the_default_name_and_rejects_a_missing_folder(tmp_path):
    path = tp.write_in_folder("fossil", str(tmp_path))
    assert os.path.basename(path) == "fossil_table_template.tsv"
    with pytest.raises(tp.TemplateError):
        tp.write_in_folder("fossil", str(tmp_path / "missing"))


def test_unknown_template_and_variant_raise():
    with pytest.raises(tp.TemplateError):
        tp.get("nope")
    with pytest.raises(tp.TemplateError):
        tp.render("metadata", "Huge")


def test_default_folder_prefers_the_profile_folder(tmp_path):
    profile = tmp_path / "run" / "x.fillet_run.toml"
    (tmp_path / "run").mkdir()
    other = tmp_path / "docs"
    other.mkdir()
    assert tp.default_folder(str(profile), str(other), str(other)) == str(tmp_path / "run")
    assert tp.default_folder(None, str(other), str(tmp_path)) == str(other)
    assert tp.default_folder(None, str(tmp_path / "gone"), str(other)) == str(other)
    assert os.path.isdir(tp.default_folder(None, None, str(tmp_path / "gone")))


def test_registry_covers_the_override_options():
    assert tp.OVERRIDE_IDS == ("plausible-taxa", "never-implausible", "captive-prone", "regional-taxa")
    assert tp.template_for_option("fossil-table").id == "fossil"
    assert tp.template_for_option("metadata").id == "metadata"
    assert tp.template_for_option("no-such-option") is None
    for tpl in tp.all_templates():
        assert tpl.live_hint and tpl.summary and tpl.title


def test_check_filled_friendly_errors(tmp_path):
    assert "does not exist" in tp.check_filled("fossil", str(tmp_path / "missing.tsv")).text()
    empty = tmp_path / "e.tsv"
    empty.write_text("", encoding="utf-8")
    assert "empty" in tp.check_filled("plausible-taxa", str(empty)).text()
    wrong = tmp_path / "w.tsv"
    wrong.write_text("colour\tsize\nred\t1\n", encoding="utf-8")
    assert "expected columns" in tp.check_filled("plausible-taxa", str(wrong)).text()
    comma = tmp_path / "c.csv.tsv"
    comma.write_text("name,plausible_from_ka_BP\nZea mays,1.5\n", encoding="utf-8")
    assert "tab" in tp.check_filled("never-implausible", str(comma)).text()
    bad = tmp_path / "b.tsv"
    bad.write_text("taxon\trank\treason\tnote\nGinkgo\tgenus\t\t\n", encoding="utf-8")
    assert "no reason" in tp.check_filled("captive-prone", str(bad)).text()
    badclass = tmp_path / "bc.tsv"
    badclass.write_text("name\treason\tclass\nX y\tdomesticate\tpet\n", encoding="utf-8")
    assert not tp.check_filled("never-implausible", str(badclass)).ok


def test_fossil_plain_list_is_accepted(tmp_path):
    plain = tmp_path / "list.txt"
    plain.write_text("9900\nBison\n", encoding="utf-8")
    assert tp.check_filled("fossil", str(plain)).ok


def test_metadata_missing_columns_warning_and_filled_file(tmp_path):
    path = tmp_path / "m.tsv"
    path.write_text("library_id\tplatform\tr1_path\nA\tNextSeq1000\t/x/a.fastq.gz\n", encoding="utf-8")
    res = tp.check_filled("metadata", str(path))
    assert res.ok and res.rows == 1 and not res.has_example and not res.warnings
    path2 = tmp_path / "m2.tsv"
    path2.write_text("library_id\tsite_name\nA\ts\n", encoding="utf-8")
    assert any("missing" in w for w in tp.check_filled("metadata", str(path2)).warnings)


def test_large_file_gets_a_size_note_and_is_not_read_in_full(tmp_path, monkeypatch):
    path = tmp_path / "big.tsv"
    path.write_text("name\tplausible_from_ka_BP\nZea mays\t1\n", encoding="utf-8")
    from fillet.wizard import bigtable
    real = bigtable.plan_load

    def fake(stat):
        plan = real(stat)
        plan.warn = True
        plan.message = "This table has 9,999,999 rows."
        return plan
    monkeypatch.setattr(bigtable, "plan_load", fake)
    monkeypatch.setattr(tp, "VERY_LARGE_BYTES", 10)
    res = tp.check_filled("plausible-taxa", str(path))
    assert res.large and "9,999,999" in res.text() and res.rows == 0
