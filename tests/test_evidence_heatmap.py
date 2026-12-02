"""Evidence heatmap (fillet.evidence_heatmap + ``fillet plot --type evidence-heatmap``): option parsing, table building
from small synthetic .fillet files, exact bacteria counts, tier filter, outputs (PDF fonttype 42, SVG text, PNG, TSV)
and a smoke run on a real .fillet when the test machine has it."""
from __future__ import annotations

import csv
import json
import os
import sqlite3

import pytest

from fillet import evidence_heatmap as eh

REAL = os.environ.get("FILLET_REAL_FILLET", "")          # path of a real .fillet file; the smoke test skips without it

TAXA = [  # taxid, parent, name, rank
    (1, 1, "root", "no rank"), (131567, 1, "cellular organisms", "no rank"), (2, 131567, "Bacteria", "domain"),
    (2759, 131567, "Eukaryota", "domain"), (33208, 2759, "Metazoa", "kingdom"), (40674, 33208, "Mammalia", "class"),
    (9606, 40674, "Homo sapiens", "species"), (9913, 40674, "Bos taurus", "species"),
    (561, 2, "Escherichia", "genus"), (562, 561, "Escherichia coli", "species"),
    (4751, 2759, "Fungi", "kingdom"), (5141, 4751, "Neurospora crassa", "species")]


def _summary(direct, cum, tier, **kw):
    m = {"hard_reads": cum, "direct_hard_reads": direct, "authenticity_tier": tier}
    m.update(kw)
    return json.dumps(m)


def make_fillet(path, samples, rows, assigned):
    """rows: (taxid, sample, direct, cum, tier); assigned: (sample, assigned_taxid, n_reads, status)."""
    con = sqlite3.connect(str(path))
    con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    con.execute("CREATE TABLE taxon(taxid TEXT PRIMARY KEY, parent_taxid TEXT, name TEXT, rank TEXT)")
    con.execute("CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT, flags TEXT)")
    con.execute("CREATE TABLE read_assignment(read_key TEXT, read_id TEXT, sample_id TEXT, assigned_taxid TEXT, "
                "assigned_name TEXT, assigned_rank TEXT, posterior REAL, entropy REAL, status TEXT, reason TEXT, "
                "read_len INT, read_sequence TEXT, payload_json TEXT, best_subject_id TEXT)")
    con.execute("INSERT INTO meta VALUES('samples', ?)", (json.dumps(samples),))
    con.execute("INSERT INTO meta VALUES('schema_version', '8')")
    con.executemany("INSERT INTO taxon VALUES(?,?,?,?)", [(str(a), str(b), c, d) for a, b, c, d in TAXA])
    for tid, sid, d, c, t in rows:
        con.execute("INSERT INTO summary VALUES(?,?,?,?)", (str(tid), sid, _summary(d, c, t), ""))
    k = 0
    for sid, tid, n, status in assigned:
        for _ in range(n):
            k += 1
            con.execute("INSERT INTO read_assignment(read_key, read_id, sample_id, assigned_taxid, status) VALUES(?,?,?,?,?)",
                        (str(k), "r%d" % k, sid, str(tid), status))
    con.commit()
    con.close()
    return str(path)


@pytest.fixture
def two_files(tmp_path):
    a = make_fillet(tmp_path / "libA.fillet", ["A"],
                    [(9606, "A", 120, 120, 1), (9913, "A", 30, 30, 3), (562, "A", 80, 80, 2), (5141, "A", 3, 3, 6),
                     (561, "A", 5, 85, 4)],
                    [("A", 9606, 120, "assigned"), ("A", 562, 80, "assigned;em_refined"), ("A", 561, 5, "assigned"),
                     ("A", 9913, 30, "assigned"), ("A", 5141, 3, "assigned"), ("A", 562, 7, "unclassified:no_alignment")])
    b = make_fillet(tmp_path / "libB.fillet", ["B"],
                    [(9606, "B", 400, 400, 2), (562, "B", 10, 10, 5)],
                    [("B", 9606, 400, "assigned"), ("B", 562, 10, "assigned")])
    return a, b


def test_parse_tier_filter():
    assert eh.parse_tier_filter(None) is None
    assert eh.parse_tier_filter("all") is None
    assert eh.parse_tier_filter("1,2, 3") == frozenset({1, 2, 3})
    assert eh.parse_tier_filter("1-3") == frozenset({1, 2, 3})
    assert eh.parse_tier_filter("T1,t6") == frozenset({1, 6})
    assert eh.parse_tier_filter("0") == frozenset({6})
    assert eh.parse_tier_filter([2, 4]) == frozenset({2, 4})
    with pytest.raises(ValueError):
        eh.parse_tier_filter("9")
    with pytest.raises(ValueError):
        eh.parse_tier_filter("x")


def test_bin_index_edges():
    assert eh.bin_index(0) == 0 and eh.bin_index(1) == 1 and eh.bin_index(4) == 1 and eh.bin_index(5) == 2
    assert eh.bin_index(99999) == 10 and eh.bin_index(100000) == 11 and eh.bin_index(10 ** 9) == 11


def test_collect_inputs_dir_skips_compare_and_merged(tmp_path):
    (tmp_path / "Libraries" / "Merged-Replicates").mkdir(parents=True)
    (tmp_path / "Libraries" / "Batched-Compare").mkdir()
    for p in ("Libraries/a.fillet", "Libraries/Merged-Replicates/m.fillet", "Libraries/Batched-Compare/c.fillet"):
        (tmp_path / p).write_bytes(b"x")
    got = eh.collect_inputs([str(tmp_path)])
    assert [os.path.basename(g) for g in got] == ["a.fillet"]
    explicit = eh.collect_inputs([str(tmp_path / "Libraries" / "Merged-Replicates" / "m.fillet")])
    assert len(explicit) == 1
    with pytest.raises(FileNotFoundError):
        eh.collect_inputs([str(tmp_path / "nope.fillet")])
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(ValueError):
        eh.collect_inputs([str(empty)])


def test_columns_and_table(two_files):
    cols, tax = eh.load_columns(list(two_files))
    assert [c.label for c in cols] == ["A", "B"]
    t = eh.build_table(cols, tax, top_n=10)
    taxa_rows = [r for r in t.rows if r.kind == "taxon"]
    h = next(r for r in taxa_rows if r.taxid == 9606)
    assert h.values == {"A": 120, "B": 400} and h.tiers == {"A": 1, "B": 2}
    assert h.group == "Mammals"
    # one number per cell: the number shown is the direct reads
    g = next(r for r in taxa_rows if r.taxid == 561)
    assert g.values["A"] == 5 and g.cum["A"] == 85
    # ordered by group then lineage
    assert [r.group for r in taxa_rows] == sorted([r.group for r in taxa_rows], key=eh.GROUP_ORDER.index)


def test_user_t6_marks_are_drawn_as_t6_and_the_stored_tier_is_kept(two_files, tmp_path):
    cols, tax = eh.load_columns(list(two_files), user_t6=["9606"])
    t = eh.build_table(cols, tax, top_n=10)
    h = next(r for r in t.rows if r.taxid == 9606)
    assert h.tiers == {"A": 6, "B": 6} and h.stored_tiers == {"A": 1, "B": 2}      # effective on the figure, computed kept
    e = next(r for r in t.rows if r.taxid == 562)
    assert e.tiers == {"A": 2, "B": 5} and e.stored_tiers == e.tiers                # unmarked taxa unchanged
    # the tier filter sees the effective tier, like the browser: T1 no longer keeps the marked taxon
    only1 = eh.build_table(cols, tax, top_n=10, tiers=frozenset({1}))
    assert not any(r.taxid == 9606 for r in only1.rows if r.kind == "taxon")
    paths = eh.make_evidence_heatmap(list(two_files), str(tmp_path / "hm"), user_t6=["9606"], formats=["tsv"])
    rows = list(csv.DictReader(open(paths["tsv"], encoding="utf-8"), delimiter="\t"))
    mark = [r for r in rows if r["taxid"] == "9606" and r["sample"] == "A"][0]
    assert mark["tier_shown"] == "6" and mark["tier_stored"] == "1"
    plain = eh.load_columns(list(two_files))[0]
    assert plain[0].cells[9606].tier == 1 and not plain[0].cells[9606].user_set


def test_exact_bacteria_row_counts_all_assigned_reads_below_the_domain(two_files):
    cols, tax = eh.load_columns(list(two_files))
    t = eh.build_table(cols, tax, top_n=10)
    bact = next(r for r in t.rows if r.kind == "summary" and r.taxid == 2)
    # A: 80 (E. coli) + 5 (Escherichia) assigned; the 7 unclassified reads are not counted; B: 10
    assert bact.values == {"A": 85, "B": 10}
    assert [c.n_assigned for c in cols] == [238, 410]


def test_cumulative_metric_and_top_n_and_rank(two_files):
    cols, tax = eh.load_columns(list(two_files))
    t = eh.build_table(cols, tax, top_n=1, metric="cumulative")
    taxa_rows = [r for r in t.rows if r.kind == "taxon"]
    assert [r.taxid for r in taxa_rows] == [9606]
    sp = eh.build_table(cols, tax, top_n=10, rank="species")
    assert {r.rank for r in sp.rows if r.kind == "taxon"} == {"species"}
    assert 561 not in {r.taxid for r in sp.rows}
    mr = eh.build_table(cols, tax, top_n=10, min_reads=100)
    assert {r.taxid for r in mr.rows if r.kind == "taxon"} == {9606}


def test_tier_filter_keeps_taxa_with_a_matching_cell_and_hides_other_symbols(two_files):
    cols, tax = eh.load_columns(list(two_files))
    t = eh.build_table(cols, tax, top_n=10, tiers=frozenset({1}))
    taxa_rows = [r for r in t.rows if r.kind == "taxon"]
    assert [r.taxid for r in taxa_rows] == [9606]
    row = taxa_rows[0]
    assert row.tiers == {"A": 1, "B": None}              # B is tier 2: number stays, symbol hidden
    assert row.stored_tiers == {"A": 1, "B": 2}


def test_explicit_taxa_and_samples(two_files):
    cols, tax = eh.load_columns(list(two_files), samples=["B", "A"])
    assert [c.label for c in cols] == ["B", "A"]
    t = eh.build_table(cols, tax, taxa=["bos taurus"])
    assert [r.taxid for r in t.rows if r.kind == "taxon"] == [9913]
    with pytest.raises(ValueError):
        eh.load_columns(list(two_files), samples=["nope"])


def test_duplicate_sample_ids_are_prefixed_with_the_file(tmp_path):
    a = make_fillet(tmp_path / "x.fillet", ["S"], [(9606, "S", 5, 5, 1)], [("S", 9606, 5, "assigned")])
    b = make_fillet(tmp_path / "y.fillet", ["S"], [(9606, "S", 7, 7, 1)], [("S", 9606, 7, "assigned")])
    cols, _ = eh.load_columns([a, b])
    assert [c.label for c in cols] == ["x:S", "y:S"]


def test_same_file_name_and_sample_id_in_different_folders_stay_distinct(tmp_path):
    (tmp_path / "run1").mkdir()
    (tmp_path / "run2").mkdir()
    a = make_fillet(tmp_path / "run1" / "L.fillet", ["S"], [(9606, "S", 5, 5, 1)], [("S", 9606, 5, "assigned")])
    b = make_fillet(tmp_path / "run2" / "L.fillet", ["S"], [(9606, "S", 7, 7, 1)], [("S", 9606, 7, "assigned")])
    cols, _ = eh.load_columns([a, b])
    assert [c.label for c in cols] == ["run1/L:S", "run2/L:S"]
    assert len({c.label for c in cols}) == 2


def test_no_read_table_falls_back_to_domain_node(tmp_path):
    p = make_fillet(tmp_path / "n.fillet", ["S"], [(9606, "S", 5, 5, 1), (2, "S", 0, 44, 3)], [])
    cols, tax = eh.load_columns([p])
    assert cols[0].domain_reads is None
    t = eh.build_table(cols, tax)
    bact = next(r for r in t.rows if r.kind == "summary")
    assert bact.values == {"S": 44}


def test_outputs_pdf_editable_text_svg_png_tsv(two_files, tmp_path):
    out = str(tmp_path / "out" / "hm.pdf")                 # extension is dropped, directory is created
    paths = eh.make_evidence_heatmap(list(two_files), out, top_n=10, title="demo", dpi=100)
    assert set(paths) == {"pdf", "svg", "png", "tsv"}
    assert all(os.path.getsize(p) > 0 for p in paths.values())
    pdf = open(paths["pdf"], "rb").read()
    assert b"/Type42" in pdf or b"TrueType" in pdf or b"CIDFontType2" in pdf     # fonttype 42, text not outlined
    assert b"/Type3" not in pdf
    svg = open(paths["svg"], encoding="utf-8").read()
    assert "<text" in svg and "Homo sapiens" in svg
    assert open(paths["png"], "rb").read(8) == b"\x89PNG\r\n\x1a\n"
    rows = list(csv.DictReader(open(paths["tsv"], encoding="utf-8"), delimiter="\t"))
    assert list(rows[0].keys()) == eh.TSV_COLUMNS
    cell = next(r for r in rows if r["taxid"] == "9606" and r["sample"] == "A")
    assert cell["value_shown"] == "120" and cell["tier_shown"] == "1" and cell["tier_shape"] == "hexagon"
    bact = next(r for r in rows if r["row_kind"] == "summary" and r["sample"] == "A")
    assert bact["value_shown"] == "85" and bact["tier_shown"] == ""


def test_nothing_to_draw_is_a_plain_error(two_files, tmp_path):
    with pytest.raises(ValueError, match="no taxa pass the filters"):
        eh.make_evidence_heatmap(list(two_files), str(tmp_path / "e"), min_reads=10 ** 6)


def test_inputs_are_not_modified(two_files, tmp_path):
    import hashlib
    before = [hashlib.sha256(open(p, "rb").read()).hexdigest() for p in two_files]
    eh.make_evidence_heatmap(list(two_files), str(tmp_path / "o"), dpi=60)
    assert before == [hashlib.sha256(open(p, "rb").read()).hexdigest() for p in two_files]


def test_cli_evidence_heatmap_on_a_directory(two_files, tmp_path, capsys):
    from fillet.cli import main
    rc = main(["plot", "--type", "evidence-heatmap", "-i", os.path.dirname(two_files[0]), "-o", str(tmp_path / "cli.png"),
               "--tier-filter", "1-2", "--cells", "cumulative", "--top-n", "5", "--dpi", "60"])
    assert rc == 0
    assert all(os.path.exists(str(tmp_path / ("cli." + e))) for e in ("pdf", "svg", "png", "tsv"))
    assert "evidence-heatmap" in capsys.readouterr().out


def test_cli_errors_are_plain(tmp_path, capsys):
    from fillet.cli import main
    assert main(["plot", "--type", "evidence-heatmap", "-i", str(tmp_path / "missing.fillet"), "-o", str(tmp_path / "x")]) == 1
    assert "Error:" in capsys.readouterr().err
    assert main(["plot", "--type", "evidence-heatmap", "-i", str(tmp_path), "-o", str(tmp_path / "x"),
                 "--tier-filter", "9"]) == 1


@pytest.mark.skipif(not os.path.exists(REAL), reason="real NZsub.fillet not available on this machine")
def test_cli_smoke_on_a_real_fillet(tmp_path):
    from fillet.cli import main
    out = str(tmp_path / "nz")
    assert main(["plot", "--type", "evidence-heatmap", "-i", REAL, "-o", out, "--top-n", "12", "--dpi", "60"]) == 0
    rows = list(csv.DictReader(open(out + ".tsv", encoding="utf-8"), delimiter="\t"))
    assert any(r["row_kind"] == "summary" and r["name"] == "Bacteria" and int(r["value_shown"]) > 0 for r in rows)
    assert any(r["tier_shown"] for r in rows)
