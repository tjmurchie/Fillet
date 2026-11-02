"""The virtual "Unclassified & Excluded" branch carries per-sample counts, so
the tree and Krona views scope it to the selected samples like any real
taxon instead of always showing every sample's total."""
from __future__ import annotations

import json
import sqlite3

import pytest

from fillet.relic_lca import ReadAssignment
from fillet.taxonomy import Taxon, Taxonomy


def _read(rid, sid, status, taxid="0"):
    return ReadAssignment(
        read_id=rid, sample_id=sid, assigned_taxid=taxid, assigned_name="",
        assigned_rank="", posterior=0.0, entropy=0.0, status=status, reason="",
        n_hits_raw=0, n_hits_used=0, best_hit_taxid="", best_hit_name="",
        best_bitscore=0.0, best_pident=0.0, best_qcov=0.0,
    )


@pytest.fixture
def db_path(tmp_path):
    from fillet.viewer_sqlite import write_viewer_sqlite

    tax = Taxonomy({"1": Taxon(taxid="1", parent="1", rank="root", name="root")}, root_taxid="1")
    reads = [
        _read("a1", "S1", "unclassified:lca_too_broad"),
        _read("b1", "S2", "unclassified:no_candidate_hits"),
        _read("b2", "S2", "unclassified:no_candidate_hits"),
        _read("b3", "S2", "unclassified:lca_too_broad"),
    ]
    path = tmp_path / "v.fillet"
    write_viewer_sqlite(path, tax, reads, [])
    return path


def _virtual(db_path):
    from fillet.viewer_sqlite import ViewerDB

    db = ViewerDB(str(db_path))
    try:
        tree = db.payload()["tree"]
    finally:
        db.close()
    return tree, next(c for c in tree["children"] if c["taxid"] == "__unclassified__")


def _child(node, taxid):
    return next(c for c in node["children"] if c["taxid"] == taxid)


def test_virtual_nodes_carry_per_sample_counts(db_path):
    _, virt = _virtual(db_path)
    assert virt["metrics"]["hard_reads"] == 4
    assert virt["metrics"]["by_sample"] == {
        "S1": {"hard_reads": 1, "direct_hard_reads": 1},
        "S2": {"hard_reads": 3, "direct_hard_reads": 3},
    }
    assert _child(virt, "__no_hits__")["metrics"]["by_sample"] == {
        "S2": {"hard_reads": 2, "direct_hard_reads": 2},
    }


def test_files_without_the_cached_counts_get_the_same_breakdown(db_path):
    con = sqlite3.connect(str(db_path))
    con.execute("DELETE FROM meta WHERE key='virtual_branch_counts'")
    con.commit()
    con.close()
    _, virt = _virtual(db_path)
    assert virt["metrics"]["by_sample"]["S1"]["hard_reads"] == 1
    assert virt["metrics"]["by_sample"]["S2"]["hard_reads"] == 3


def _layout_child(node, taxid):
    return next((c for c in node.children if c.taxid == taxid), None)


def test_tree_scopes_the_virtual_branch_to_the_selected_samples(db_path):
    pytest.importorskip("qtpy")
    from fillet.gui.tree_graphics import _build_layout_tree

    tree, _ = _virtual(db_path)
    s1 = _layout_child(_build_layout_tree(tree, selected_samples=["S1"]), "__unclassified__")
    assert s1.reads == 1
    assert _layout_child(s1, "__no_hits__") is None  # S1 has no no-hit reads
    s2 = _layout_child(_build_layout_tree(tree, selected_samples=["S2"]), "__unclassified__")
    assert s2.reads == 3
    none = _build_layout_tree(tree, selected_samples=[])
    assert none is None or _layout_child(none, "__unclassified__") is None


def test_krona_scopes_the_virtual_branch_to_the_selected_samples(db_path):
    pytest.importorskip("qtpy")
    from fillet.gui.krona_panel import _build_snodes

    tree, _ = _virtual(db_path)
    s1 = _build_snodes(tree, selected_samples=["S1"])
    assert next(c for c in s1.children if c.taxid == "__unclassified__").reads == 1
    none = _build_snodes(tree, selected_samples=[])
    assert none is None or all(c.taxid != "__unclassified__" for c in none.children)


def test_old_payload_without_breakdown_keeps_totals_but_not_for_an_empty_selection():
    pytest.importorskip("qtpy")
    from fillet.gui.tree_graphics import _build_layout_tree

    virt = {"taxid": "__unclassified__", "name": "U", "rank": "virtual", "is_virtual_node": True,
            "metrics": {"hard_reads": 7, "direct_hard_reads": 7}, "flags": [], "children": []}
    root = {"taxid": "1", "name": "root", "rank": "no rank",
            "metrics": {"hard_reads": 1, "by_sample": {"S1": {"hard_reads": 1}}},
            "flags": [], "children": [virt]}
    some = _build_layout_tree(root, selected_samples=["S1"])
    assert _layout_child(some, "__unclassified__").reads == 7
    none = _build_layout_tree(root, selected_samples=[])
    assert none is None or _layout_child(none, "__unclassified__") is None


def test_duplicate_sample_takes_only_the_first_sources_reads(tmp_path):
    """First occurrence wins for the whole sample: the losing source's reads
    must not be copied alongside, or the read table would disagree with the
    summary and the cached counts."""
    from fillet.viewer_sqlite import merge_viewer_dbs, write_viewer_sqlite

    tax = Taxonomy({"1": Taxon(taxid="1", parent="1", rank="root", name="root")}, root_taxid="1")
    a = tmp_path / "a.fillet"
    b = tmp_path / "b.fillet"
    write_viewer_sqlite(a, tax, [_read(f"a{i}", "S2", "unclassified:no_candidate_hits") for i in range(2)], [])
    write_viewer_sqlite(b, tax, [_read(f"b{i}", "S2", "unclassified:no_candidate_hits") for i in range(5)], [])
    out = tmp_path / "m.fillet"
    result = merge_viewer_dbs([a, b], out)
    assert result["conflicts"] == ["S2"]
    con = sqlite3.connect(str(out))
    n_reads = con.execute("SELECT COUNT(*) FROM read_assignment WHERE sample_id='S2'").fetchone()[0]
    cached = json.loads(con.execute(
        "SELECT value FROM meta WHERE key='virtual_branch_counts'").fetchone()[0])
    con.close()
    assert n_reads == 2
    assert cached["no_hits"] == 2


def test_merged_database_keeps_per_sample_virtual_counts(db_path, tmp_path):
    from fillet.viewer_sqlite import merge_viewer_dbs

    out = tmp_path / "merged.fillet"
    merge_viewer_dbs([db_path], out, select_samples=["S2"])
    con = sqlite3.connect(str(out))
    cached = json.loads(con.execute(
        "SELECT value FROM meta WHERE key='virtual_branch_counts'").fetchone()[0])
    con.close()
    assert cached["no_hits"] == 2 and cached["lca_broad"] == 1
    assert set(cached["by_sample"]) == {"S2"}
