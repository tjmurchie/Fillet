"""Tests for fillet.gui.krona_panel -- pure-Python sunburst layout logic
(_build_snodes/_subtree_reads/_assign_angles), importable without a Qt
display since none of these are QWidget subclasses.

2026-07 audit finding (Tyler: "make sure all of the info that appears in the
GUI is directly linked properly to the real data in the files"):
_subtree_reads() added a node's own `reads` (from TaxonSummary.hard_reads ==
cumulative_hard_reads, which relic_lca.py already rolls up to include every
descendant's contribution -- confirmed via
`for anc in taxonomy.ancestors(...): cum_hard[akey] += 1`) to the recursive
sum of its children's own (already-cumulative) subtree totals -- double- (or
at depth N, N-fold-) counting every descendant. Since the amount of
over-counting scales with subtree depth rather than real read count, this
distorted the sunburst's angular proportions: a genus with 100 cumulative
reads (all from one leaf species) computed a subtree total of 200 instead
of 100, and would be drawn twice as wide as a same-sized, shallower sibling.
"""
from __future__ import annotations

from fillet.gui.krona_panel import _build_snodes, _subtree_reads, _assign_angles


def _leaf(taxid, name, reads, rank="species"):
    return {"taxid": taxid, "name": name, "rank": rank,
            "metrics": {"hard_reads": reads, "by_sample": {}}, "children": []}


def _node(taxid, name, reads, children, rank="genus"):
    return {"taxid": taxid, "name": name, "rank": rank,
            "metrics": {"hard_reads": reads, "by_sample": {}}, "children": children}


class TestSubtreeReadsNoDoubleCounting:
    def test_leaf_returns_its_own_cumulative_reads(self):
        tree = _leaf("A", "A", 100)
        node = _build_snodes(tree, 0)
        assert _subtree_reads(node) == 100

    def test_parent_with_one_child_does_not_double_count(self):
        """A genus whose 100 cumulative reads all come from one leaf species
        must report a subtree total of 100, not 200."""
        tree = _node("G", "Genus", 100, [_leaf("S", "Species", 100)])
        node = _build_snodes(tree, 0)
        assert _subtree_reads(node) == 100

    def test_deeper_subtree_does_not_get_extra_weight(self):
        """Two sibling subtrees with the SAME real cumulative read count
        (one a single leaf, one a 3-level-deep chain) must produce the SAME
        subtree total and the SAME angular span -- the old bug scaled
        over-counting with depth, so the deeper one would come out larger."""
        shallow = _leaf("A", "Shallow", 100)
        deep = _node("B", "Deep", 100, [
            _node("B2", "Deep-mid", 100, [
                _leaf("B3", "Deep-leaf", 100),
            ]),
        ])
        tree = _node("root", "root", 200, [shallow, deep], rank="no rank")
        root = _build_snodes(tree, 0)
        a_node, b_node = root.children
        assert _subtree_reads(a_node) == 100
        assert _subtree_reads(b_node) == 100

        _assign_angles(root, 0.0, 360.0)
        assert a_node.span_deg == b_node.span_deg == 180.0
