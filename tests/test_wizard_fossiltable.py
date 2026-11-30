"""The wizard fossil table: the format the run reads, round trip, scope mapping, checks and the offline taxon lookup (no Qt)."""
from __future__ import annotations

import os

import pytest

from fillet import io as fio
from fillet.wizard import fossiltable as ft
from fillet.wizard.emit import Sheet, SheetError

REAL_YUKON = os.path.join(os.environ.get("FILLET_TEST_FINALV1_ROOT") or os.path.join(os.sep, "nonexistent-fillet-test-data", "FinalV1"), "inputs", "Yukon", "fossil_table.tsv")
REAL_TAXDB = os.environ.get("FILLET_TEST_TAXDB") or os.path.join(os.sep, "nonexistent-fillet-test-data", "taxdb")

YUKON_LIKE = ("taxid\ttaxname\tevidence_type\tnotes\n"
              "9870\tRangifer tarandus\tpalaeontological\tCaribou — common in Beringian fauna\n"
              "268291\tBison priscus\tpalaeontological\tSteppe bison\n")


def _write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8", newline="")
    return str(p)


def _fake_taxonomy(tmp_path):
    nodes = ("1\t|\t1\t|\tno rank\t|\n"
             "2\t|\t1\t|\torder\t|\n"
             "3\t|\t2\t|\tfamily\t|\n"
             "4\t|\t3\t|\tgenus\t|\n"
             "5\t|\t4\t|\tspecies\t|\n"
             "6\t|\t4\t|\tspecies\t|\n"
             "7\t|\t3\t|\tgenus\t|\n"
             "8\t|\t1\t|\tclass\t|\n")
    names = ("1\t|\troot\t|\t\t|\tscientific name\t|\n"
             "2\t|\tArtiodactyla\t|\t\t|\tscientific name\t|\n"
             "3\t|\tBovidae\t|\t\t|\tscientific name\t|\n"
             "4\t|\tBison\t|\tBison <Bison>\t|\tscientific name\t|\n"
             "5\t|\tBison bison\t|\t\t|\tscientific name\t|\n"
             "5\t|\tAmerican bison\t|\t\t|\tcommon name\t|\n"
             "6\t|\tBison priscus\t|\t\t|\tscientific name\t|\n"
             "7\t|\tBos\t|\t\t|\tscientific name\t|\n"
             "8\t|\tMammalia\t|\t\t|\tscientific name\t|\n")
    n, m = tmp_path / "nodes.dmp", tmp_path / "names.dmp"
    n.write_text(nodes)
    m.write_text(names)
    return ft.TaxonomyFiles(str(n), str(m))


# ------------------------------------------------------------------------------------------ format

def test_standard_columns_cover_everything_the_run_reads():
    assert {"taxon", "site_name", "age_min_bp", "age_max_bp", "evidence_type", "source", "notes"} <= set(ft.STANDARD_COLUMNS)
    assert set(ft.HELPER_COLUMNS).isdisjoint(ft.READ_COLUMNS)


def test_round_trip_is_byte_exact_for_a_run_style_file(tmp_path):
    src = _write(tmp_path, "in.tsv", YUKON_LIKE)
    sheet = ft.read_table(src)
    assert sheet.columns == ["taxid", "taxname", "evidence_type", "notes"]
    out = ft.save_table(sheet, str(tmp_path / "out.tsv"))
    assert open(out, encoding="utf-8", newline="").read() == YUKON_LIKE


@pytest.mark.skipif(not os.path.isfile(REAL_YUKON), reason="the real Yukon fossil table is not on this machine")
def test_round_trip_of_the_real_yukon_file(tmp_path):
    sheet = ft.read_table(REAL_YUKON)
    assert sheet.columns[:2] == ["taxid", "taxname"] and len(sheet.rows) >= 10
    out = ft.save_table(sheet, str(tmp_path / "yukon.tsv"))
    assert open(out, "rb").read() == open(REAL_YUKON, "rb").read()
    # what the run takes from it equals what this module sees
    records = fio.read_fossil_table_structured(out)
    assert [r["taxon"] for r in records] == [ft.taxon_of_row(sheet, i) for i in range(len(sheet.rows))]
    assert ft.validate(sheet) == []


def test_plain_list_is_read_with_a_taxon_column(tmp_path):
    src = _write(tmp_path, "list.txt", "# comment\n9870\nBison priscus\n")
    sheet = ft.read_table(src)
    assert sheet.columns == ["taxon"] and sheet.rows == [["9870"], ["Bison priscus"]]
    assert [r["taxon"] for r in fio.read_fossil_table_structured(src)] == ["9870", "Bison priscus"]


def test_file_without_a_taxon_column_is_refused(tmp_path):
    src = _write(tmp_path, "bad.tsv", "site_name\tnotes\nX\ty\n")
    with pytest.raises(SheetError):
        ft.read_table(src)


def test_csv_and_extension_handling(tmp_path):
    sheet = ft.template_sheet()
    out = ft.save_table(sheet, str(tmp_path / "t.csv"))
    back = ft.read_table(out)
    assert back.columns == list(ft.STANDARD_COLUMNS) and back.rows == sheet.rows
    assert ft.save_table(sheet, str(tmp_path / "noext")).endswith("noext.tsv")


def test_template_has_header_and_one_example_and_is_readable_by_the_run(tmp_path):
    path = ft.write_template(str(tmp_path / "template.tsv"))
    lines = open(path, encoding="utf-8").read().splitlines()
    assert lines[0].split("\t") == list(ft.STANDARD_COLUMNS) and len(lines) == 2
    rec = fio.read_fossil_table_structured(path)
    assert len(rec) == 1 and rec[0]["taxon"] == "9900" and rec[0]["site_name"] == "Example site"


def test_run_reader_ignores_the_helper_columns(tmp_path):
    sheet = ft.new_table()
    ft.add_rows(sheet, ft.Entry("9895", "Bovidae", "family", "bone", "report", "n"), site="Cave A", age_min="20000", age_max="10000")
    path = ft.save_table(sheet, str(tmp_path / "f.tsv"))
    [rec] = fio.read_fossil_table_structured(path)
    assert (rec["taxon"], rec["site_name"], rec["age_min_bp"], rec["age_max_bp"], rec["evidence_type"], rec["source"], rec["notes"]) == \
           ("9895", "Cave A", 20000.0, 10000.0, "bone", "report", "n")


# ------------------------------------------------------------------------------------------ scope

def _sheet():
    from fillet.wizard.emit import Sheet
    return Sheet(columns=["library_id", "site_name", "age_BP"],
                 rows=[["L1", "Cave A", "12000"], ["L2", "Cave A", "15000"], ["L3", "Bog B", ""], ["L4", "", "5"]])


def test_sites_come_from_the_sample_sheet():
    sites = ft.sites_from_sheet(_sheet())
    assert [s.name for s in sites] == ["Cave A", "Bog B"]
    assert sites[0].samples == ["L1", "L2"] and sites[0].ages == {"L1": 12000.0, "L2": 15000.0}
    assert sites[1].ages == {"L3": None}
    assert ft.sites_from_sheet(None) == []


def test_site_scope_writes_one_row_with_the_site_name():
    t = ft.new_table()
    [r] = ft.add_rows(t, ft.Entry("9900", "Bison", "genus"), scope=ft.SCOPE_SITE, site="Cave A")
    row = dict(zip(t.columns, t.rows[r]))
    assert row["site_name"] == "Cave A" and row["scope"] == "Site" and row["applies_to"] == ""
    assert row["taxon"] == "9900" and row["taxname"] == "Bison" and row["rank"] == "genus"


def test_sample_scope_writes_one_row_per_sample_with_site_and_age():
    sites = ft.sites_from_sheet(_sheet())
    ages = {s: a for info in sites for s, a in info.ages.items()}
    t = ft.new_table()
    rows = ft.add_rows(t, ft.Entry("9900", "Bison", "genus"), scope=ft.SCOPE_SAMPLE, samples=sites, sample_ids=["L1", "L3"], ages=ages)
    a, b = (dict(zip(t.columns, t.rows[r])) for r in rows)
    assert (a["applies_to"], a["site_name"], a["age_min_bp"], a["age_max_bp"]) == ("L1", "Cave A", "12000", "12000")
    assert (b["applies_to"], b["site_name"], b["age_min_bp"], b["age_max_bp"]) == ("L3", "Bog B", "", "")


def test_sample_rows_reach_only_that_sample_in_the_run():
    sites = ft.sites_from_sheet(_sheet())
    ages = {s: a for info in sites for s, a in info.ages.items()}
    t = ft.new_table()
    ft.add_rows(t, ft.Entry("9900", "Bison", "genus"), scope=ft.SCOPE_SAMPLE, samples=sites, sample_ids=["L1"], ages=ages)
    records = [fio.FossilRecord(taxon=r["taxon"], site_name=r["site_name"], age_min_bp=float(r["age_min_bp"]) if r["age_min_bp"] else None,
                                age_max_bp=float(r["age_max_bp"]) if r["age_max_bp"] else None, evidence_type="", source="", notes="")
               for r in (dict(zip(t.columns, v)) for v in t.rows)]
    assert fio.filter_fossil_taxa_for_sample(records, "Cave A", 12000)[0] == {"9900"}      # L1
    assert fio.filter_fossil_taxa_for_sample(records, "Cave A", 15000)[0] == set()         # L2, same site, other age
    assert fio.filter_fossil_taxa_for_sample(records, "Bog B", None)[0] == set()


def test_name_only_row_gets_a_taxon_column_the_run_reads(tmp_path):
    src = _write(tmp_path, "in.tsv", YUKON_LIKE)
    sheet = ft.read_table(src)
    ft.add_rows(sheet, ft.Entry("", "Jefferson's ground sloth", "species"), site="Cave A")
    assert "taxon" in sheet.columns
    out = ft.save_table(sheet, str(tmp_path / "o.tsv"))
    taxa = [r["taxon"] for r in fio.read_fossil_table_structured(out)]
    assert taxa == ["9870", "268291", "Jefferson's ground sloth"]


def test_a_taxid_goes_into_the_existing_taxid_column(tmp_path):
    sheet = ft.read_table(_write(tmp_path, "in.tsv", YUKON_LIKE))
    ft.add_rows(sheet, ft.Entry("9895", "Bovidae", "family"))
    assert "taxon" not in sheet.columns[:1] and ft.taxon_of_row(sheet, 2) == "9895"
    assert dict(zip(sheet.columns, sheet.rows[2]))["taxid"] == "9895"


# ------------------------------------------------------------------------------------------ validation

def _problems(sheet, **kw):
    return [(p.row, p.severity, p.text) for p in ft.validate(sheet, **kw)]


def test_validation_flags_each_kind_of_problem():
    t = ft.new_table()
    ft.add_rows(t, ft.Entry("9900", "Bison", "genus"), site="Cave A")
    ft.add_rows(t, ft.Entry("9900", "Bison", "genus"), site="Cave A")                          # duplicate
    ft.add_rows(t, ft.Entry("9895", "Bovidae", "tribe-ish"), site="Nowhere")                   # unknown rank, unknown site
    ft.add_rows(t, ft.Entry("9895", "Bovidae", "class"), site="Cave A")                        # broad rank
    t.rows.append([""] * len(t.columns))
    t.rows[-1][t.columns.index("notes")] = "no taxon here"                                      # empty name
    ft.add_rows(t, ft.Entry("9895", "Bovidae", "family"), scope=ft.SCOPE_SAMPLE, sample_ids=["Lx"])   # sample row without site
    ft.add_rows(t, ft.Entry("9895", "Bovidae", "family"), site="Cave A", age_min="old")         # bad age
    got = _problems(t, sites=ft.sites_from_sheet(_sheet()))
    texts = " | ".join(x[2] for x in got)
    assert "repeats row 1" in texts
    assert "not a rank Fillet knows" in texts and "no sample in the sample sheet is at site 'Nowhere'" in texts
    assert "above order" in texts
    assert any(x[0] == 4 and x[1] == "error" and "no taxon" in x[2] for x in got)
    assert any("needs the site of that sample" in x[2] for x in got)
    assert any("plain number" in x[2] and x[1] == "error" for x in got)


def test_validation_ok_for_a_clean_table_and_missing_taxon_column():
    t = ft.new_table()
    ft.add_rows(t, ft.Entry("9900", "Bison", "genus"), site="Cave A", age_min="20000", age_max="10000")
    assert ft.validate(t, sites=ft.sites_from_sheet(_sheet())) == []
    bad = Sheet(columns=["site_name"], rows=[["x"]])
    assert [p.severity for p in ft.validate(bad)] == ["error"]


def test_validation_warns_when_ages_are_swapped():
    t = ft.new_table()
    ft.add_rows(t, ft.Entry("9900", "Bison", "genus"), age_min="5000", age_max="9000")
    assert any("older bound" in p.text for p in ft.validate(t))


def test_summary_line():
    t = ft.new_table()
    ft.add_rows(t, ft.Entry("9900", "Bison", "genus"), site="Cave A")
    ft.add_rows(t, ft.Entry("9895", "Bovidae", "family"))
    assert ft.summarise(t).startswith("2 records: 1 for the whole run, 1 for 1 named site")


def test_size_warning(tmp_path):
    p = tmp_path / "x.tsv"
    p.write_text("taxon\n1\n")
    assert ft.size_warning(str(p)) == ""
    assert "large" in ft.size_warning(str(p), rows=ft.LARGE_ROW_COUNT)


# ------------------------------------------------------------------------------------------ lookup

def test_lookup_by_prefix_common_name_and_taxid(tmp_path):
    index = ft.TaxonIndex(_fake_taxonomy(tmp_path)).load()
    assert index.ready and index.error == ""
    names = [h.name for h in index.search("bison")]
    assert names[0] == "Bison" and "Bison bison" in names and "Bison priscus" in names
    assert [h.taxid for h in index.search("bov")] == ["3"]
    common = index.search("american")
    assert common[0].name == "Bison bison" and common[0].via == "common name"
    [by_id] = index.search("5")
    assert by_id.name == "Bison bison" and by_id.rank == "species"
    assert index.search("") == [] and index.search("zzz") == []


def test_lookup_ranks_are_species_to_order(tmp_path):
    index = ft.TaxonIndex(_fake_taxonomy(tmp_path)).load()
    assert index.search("mammalia") == []            # a class is not offered
    assert [h.rank for h in index.search("artio")] == ["order"]
    assert index.knows("Mammalia") and index.knows("8") and not index.knows("Unicornia")


def test_lineage_text_and_resolve(tmp_path):
    index = ft.TaxonIndex(_fake_taxonomy(tmp_path)).load()
    assert index.hit("5").lineage == "Artiodactyla > Bovidae > Bison"
    assert index.resolve("Bison priscus").taxid == "6"
    assert index.resolve("Bison") .taxid == "4"
    assert index.resolve("nothing") is None
    entry, warn = ft.entry_from_text("Bovidae", index=index)
    assert (entry.taxid, entry.name, entry.rank, warn) == ("3", "Bovidae", "family", "")
    entry, warn = ft.entry_from_text("a made up beast", index=index)
    assert entry.taxid == "" and "not found" in warn


def test_builtin_common_names_resolve_only_through_the_taxonomy(tmp_path):
    index = ft.TaxonIndex(_fake_taxonomy(tmp_path)).load()
    assert index.search("bison")[0].via in ("scientific", "built-in")
    hits = index.search("bovids")
    assert [h.name for h in hits] == ["Bovidae"] and hits[0].via == "built-in"
    assert index.search("mammoth") == []              # Mammuthus is not in this taxonomy: nothing is invented


def test_unreadable_taxonomy_reports_an_error_without_raising(tmp_path):
    index = ft.TaxonIndex(ft.TaxonomyFiles(str(tmp_path / "nope.dmp"), str(tmp_path / "nope2.dmp"))).load()
    assert not index.ready and index.error
    assert index.search("bison") == []


def test_index_is_shared_by_file_key(tmp_path):
    files = _fake_taxonomy(tmp_path)
    assert ft.TaxonIndex.for_files(files) is ft.TaxonIndex.for_files(files)


def test_taxonomy_files_from_options(tmp_path, monkeypatch):
    files = _fake_taxonomy(tmp_path)
    got = ft.taxonomy_files({"nodes": files.nodes, "names": files.names})
    assert got is not None and got.nodes == files.nodes
    monkeypatch.setattr("fillet.wizard.userconfig.prefill_options", lambda workflow="batch": {"nodes": files.nodes, "names": files.names})
    assert ft.taxonomy_files({}) is None                                  # the user's folder is only used when asked for
    assert ft.taxonomy_files({}, use_user_paths=True).names == files.names
    monkeypatch.setattr("fillet.wizard.userconfig.prefill_options", lambda workflow="batch": {})
    assert ft.taxonomy_files({}, use_user_paths=True) is None
    assert ft.taxonomy_files({"nodes": "/no/such", "names": "/no/such"}) is None


@pytest.mark.skipif(not os.path.isfile(os.path.join(REAL_TAXDB, "names.dmp")), reason="the NCBI taxonomy is not on this machine")
def test_every_builtin_common_name_exists_in_the_real_taxonomy_with_the_stated_rank():
    wanted = {sci for sci, _rank, _note in ft.COMMON_NAMES.values()}
    ids = {}
    with open(os.path.join(REAL_TAXDB, "names.dmp"), encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split("\t|\t")
            if len(parts) >= 4 and parts[3].strip().startswith("scientific name") and parts[1] in wanted:
                ids.setdefault(parts[1], []).append(parts[0])
    assert wanted <= set(ids), sorted(wanted - set(ids))
    ranks = {}
    flat = {i for v in ids.values() for i in v}
    with open(os.path.join(REAL_TAXDB, "nodes.dmp"), encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split("\t|\t")
            if parts[0] in flat:
                ranks[parts[0]] = parts[2]
    for sci, rank, _note in ft.COMMON_NAMES.values():
        assert any(ranks[i] == rank for i in ids[sci]), (sci, rank, [ranks[i] for i in ids[sci]])
    # the taxids the example row and the notes in the docs rely on
    assert "9900" in ids["Bison"] and "2576014" in ids["Megalonyx jeffersonii"]


def test_run_reader_mismatch_flags_a_suffix_the_run_reads_differently(tmp_path):
    plain = _write(tmp_path, "list.tsv", "Bison priscus\nRangifer tarandus\nOvis\n")      # a list in a table suffix
    assert "run would read 0 records" in ft.run_reader_mismatch(plain, ft.read_table(plain))
    table = _write(tmp_path, "table.txt", "taxon\tsite_name\nBison priscus\tCave\nOvis\tCave\n")  # a table in a list suffix
    assert "run would read" in ft.run_reader_mismatch(table, ft.read_table(table))
    good = _write(tmp_path, "good.tsv", "taxon\tsite_name\nBison priscus\tCave\nOvis\tCave\n")
    assert ft.run_reader_mismatch(good, ft.read_table(good)) == ""
    lst = _write(tmp_path, "list.txt", "Bison priscus\n# note\nOvis\n")
    assert ft.run_reader_mismatch(lst, ft.read_table(lst)) == ""
