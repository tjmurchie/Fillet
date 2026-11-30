"""Qt-free tests of the metadata column help and the plausibility input summary."""
from __future__ import annotations

from fillet.wizard import metahelp, sheetops
from fillet.wizard.emit import Sheet


def sheet(rows, columns=("library_id", "sample_id", "platform", "r1_path", "latitude", "longitude", "age_BP")):
    return Sheet(columns=list(columns), rows=[list(r) for r in rows], edited=False, source=None)


def test_plausibility_columns_are_the_ones_the_batch_reads():
    cols = metahelp.plausibility_columns()
    assert set(cols) == {"age_BP", "site_name", "latitude", "longitude", "eco_precision", "eco_radius_km", "eco_taxa"}
    assert cols == [c for c in sheetops.template_headers() if c in cols]          # template order


def test_every_template_column_has_help_text():
    for name in sheetops.template_headers():
        h = metahelp.column_help(name)
        assert h.known and h.meaning and h.allowed, name
        assert metahelp.tooltip_text(name).splitlines()[0].startswith(name)


def test_alias_and_unknown_columns():
    h = metahelp.column_help("age_years_bp")
    assert h.canonical == "age_BP" and h.feeds == metahelp.FEEDS_YES
    assert "read as age_BP" in metahelp.tooltip_text("age_years_bp")
    unknown = metahelp.column_help("depth_cm")
    assert not unknown.known and unknown.feeds == metahelp.FEEDS_NO
    assert "not a Fillet column" in metahelp.tooltip_text("depth_cm")


def test_feeds_marker_and_tooltip_wording():
    assert metahelp.mark("latitude").startswith("◆")
    assert metahelp.mark("platform") == "platform"
    assert "Feeds plausibility" in metahelp.tooltip_text("latitude")
    assert "Partly used by plausibility" in metahelp.tooltip_text("site_name")
    assert "Not read by the plausibility step" in metahelp.tooltip_text("notes")
    assert "15000" in metahelp.column_help("age_BP").allowed


def test_allowed_values_come_from_the_schema():
    assert "MiSeq" in metahelp.column_help("platform").allowed
    assert "precise" in metahelp.column_help("eco_precision").allowed
    assert metahelp.column_help("include").allowed.startswith("TRUE or FALSE")
    assert metahelp.column_help("skip_merge").allowed == "TRUE or FALSE"


def test_input_summary_counts_rows_and_lists_the_rest():
    s = sheet([["a", "sa", "MiSeq", "/r/a", "54.5", "-128.6", "15000"],
               ["b", "sb", "MiSeq", "/r/b", "10", "20", ""],
               ["c", "sc", "MiSeq", "/r/c", "", "", "900"],
               ["d", "sd", "MiSeq", "/r/d", "95", "20", "100"]])
    out = metahelp.summarise_inputs(s)
    assert (out.n_rows, out.n_with_coordinates, out.n_missing) == (4, 2, 2)
    assert out.missing_rows == (2, 3) and out.no_age_rows == (1,)
    assert out.n_with_age == 1 and out.n_palaeo == 1 and out.n_sites == 2
    assert "2 of 4 libraries" in out.text() and "without usable coordinates" in out.text()


def test_input_summary_respects_include_and_empty_sheets():
    s = sheet([["a", "sa", "MiSeq", "/r/a", "1", "2", "10"], ["b", "sb", "MiSeq", "/r/b", "", "", ""]],
              columns=("library_id", "sample_id", "platform", "r1_path", "latitude", "longitude", "age_BP"))
    s.columns.append("include")
    s.rows[0].append("TRUE")
    s.rows[1].append("FALSE")
    out = metahelp.summarise_inputs(s)
    assert out.n_rows == 1 and out.n_missing == 0
    empty = metahelp.summarise_inputs(Sheet(columns=[], rows=[], edited=False, source=None))
    assert empty.n_rows == 0 and "No libraries yet" in empty.text()
    assert metahelp.summarise_inputs(None).n_rows == 0


def test_summary_is_fast_for_a_large_sheet():
    import time
    rows = [["lib%d" % i, "s%d" % i, "MiSeq", "/r/%d" % i, "%.3f" % (i % 80), "%.3f" % (i % 170), "%d" % (i * 10)] for i in range(20000)]
    t = time.monotonic()
    out = metahelp.summarise_inputs(sheet(rows))
    assert out.n_rows == 20000 and out.n_with_coordinates == 20000
    assert time.monotonic() - t < 20
