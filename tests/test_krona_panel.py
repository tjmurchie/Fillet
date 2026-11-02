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

from pathlib import Path

import pytest

from fillet.gui.krona_panel import _build_snodes, _subtree_reads, _assign_angles, _snode_support_color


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


class TestVirtualBranchSurvivesSelectedSamplesPruning:
    """2026-10 audit finding: viewer_sqlite._build_virtual_nodes() emits
    virtual-node (__unclassified__ etc.) metrics with NO by_sample key at
    all. _build_snodes summed by_sample filtered to selected_samples for
    EVERY node including virtual ones -- an empty by_sample always sums to
    0, so the read-based prune ("if node.reads == 0 and not node.children")
    silently deleted the whole virtual branch whenever selected_samples was
    given. selected_samples() only ever returns None for a zero-sample
    file, so this hit every real production load."""

    def _virtual_leaf(self, taxid, name, reads):
        # Real production shape (viewer_sqlite._build_virtual_nodes): no
        # "by_sample" key at all.
        return {
            "taxid": taxid, "name": name, "rank": "virtual", "is_virtual_node": True,
            "metrics": {"hard_reads": reads, "weighted_reads": 0.0, "direct_hard_reads": reads},
            "children": [],
        }

    def test_virtual_branch_survives_a_real_selected_samples_list(self):
        tree = {
            "taxid": "1", "name": "root", "rank": "no rank",
            "metrics": {"hard_reads": 505, "by_sample": {"S1": {"hard_reads": 505}}},
            "children": [
                {
                    "taxid": "__unclassified__", "name": "Unclassified & Excluded",
                    "rank": "virtual", "is_virtual_node": True,
                    "metrics": {"hard_reads": 5, "weighted_reads": 0.0, "direct_hard_reads": 5},
                    "children": [self._virtual_leaf("__no_hits__", "No alignments", 5)],
                },
                {
                    "taxid": "9", "name": "Real taxon", "rank": "species",
                    "metrics": {"hard_reads": 500, "by_sample": {"S1": {"hard_reads": 500}}},
                    "children": [],
                },
            ],
        }
        root = _build_snodes(tree, 0, selected_samples=["S1"])
        assert root is not None
        child_taxids = {c.taxid for c in root.children}
        assert "__unclassified__" in child_taxids, "virtual branch was pruned with a real selected_samples list"
        assert "9" in child_taxids
        virtual_branch = next(c for c in root.children if c.taxid == "__unclassified__")
        assert len(virtual_branch.children) == 1
        assert virtual_branch.children[0].taxid == "__no_hits__"
        assert virtual_branch.reads == 5  # full count shown, not scoped to selected_samples

    def test_real_leaf_is_still_scoped_to_selected_samples(self):
        # Regression guard: the fix must not weaken real per-sample scoping.
        tree = _node("root", "root", 100, [
            {
                "taxid": "9", "name": "Real taxon", "rank": "species",
                "metrics": {
                    "hard_reads": 100,
                    "by_sample": {"S1": {"hard_reads": 70}, "S2": {"hard_reads": 30}},
                },
                "children": [],
            },
        ], rank="no rank")
        root = _build_snodes(tree, 0, selected_samples=["S1"])
        real_node = root.children[0]
        assert real_node.reads == 70


class TestSnodeSupportColorExcludesVirtualNodes:
    """2026-10 audit finding: _support_color()'s heuristic ("no flags + many
    reads = high support") has no concept of virtual nodes -- a real
    production "No alignments" bucket with hundreds of thousands of reads
    and no flags set painted bright GREEN ("high support"), the exact
    opposite of what it represents (zero real classification confidence)."""

    def test_virtual_node_with_many_reads_gets_neutral_not_green(self):
        from fillet.gui.krona_panel import C_BORDER, C_GREEN

        virtual = self._virtual_node("__unclassified__", "Unclassified & Excluded", 500_000)
        node = _build_snodes(virtual, 0)
        color = _snode_support_color(node)
        assert color.name() == C_BORDER.name()
        assert color.name() != C_GREEN.name()

    def test_real_node_with_many_reads_still_gets_green(self):
        from fillet.gui.krona_panel import C_GREEN

        node = _build_snodes(_leaf("9", "Real taxon", 500), 0)
        color = _snode_support_color(node)
        assert color.name() == C_GREEN.name()

    @staticmethod
    def _virtual_node(taxid, name, reads):
        return {
            "taxid": taxid, "name": name, "rank": "virtual", "is_virtual_node": True,
            "metrics": {"hard_reads": reads, "weighted_reads": 0.0, "direct_hard_reads": reads},
            "children": [],
        }


class TestAssignAnglesDenominatorIncludesOwnDirectReads:
    """2026-10 audit finding: _assign_angles()'s angular-span denominator was
    `sum(child.reads for child in children)` -- the CHILDREN's total only,
    excluding any reads assigned directly to the node itself (an
    LCA-collapsed/ambiguous call that never resolved to a specific child).
    With a single child and substantial direct-to-parent reads, that one
    child's arc filled the node's ENTIRE angular span regardless of how
    small its actual share of the node's real total was -- structurally
    overstating species-level resolution whenever a node holds direct reads
    of its own."""

    def test_single_child_does_not_fill_the_whole_parent_span(self):
        """A genus with 1000 real cumulative reads, 900 of them direct
        (ambiguous, never resolved below genus) and only 100 from one real
        species child, must give that child ~10% of the genus's span, not
        100% of it."""
        tree = _node("G", "Genus", 1000, [_leaf("S", "Species", 100)])
        genus = _build_snodes(tree, 0)
        species = genus.children[0]

        _assign_angles(genus, 0.0, 360.0)

        assert species.span_deg == 36.0, (
            f"expected 10% of 360 = 36.0 degrees (100/1000 of the genus's "
            f"real total), got {species.span_deg} -- the child must not "
            f"consume the genus's entire angular span"
        )

    def test_children_summing_to_the_parent_total_are_unaffected(self):
        """Sanity check: when the parent's own reads already equal the sum
        of its children (no direct-to-parent reads), behaviour must be
        unchanged from before this fix."""
        tree = _node("G", "Genus", 100, [
            _leaf("A", "SpeciesA", 60), _leaf("B", "SpeciesB", 40),
        ])
        genus = _build_snodes(tree, 0)
        a_node, b_node = genus.children

        _assign_angles(genus, 0.0, 360.0)

        assert a_node.span_deg == pytest.approx(216.0)  # 60% of 360
        assert b_node.span_deg == pytest.approx(144.0)  # 40% of 360


qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


class TestExportPngReportsFailureInsteadOfSilentlyDoingNothing:
    """2026-10 audit finding: both PNG export paths (_export_png, the
    UI-triggered slot, and export_png, the public programmatic API) called
    QPixmap.save(path) and discarded its return value. save() returns False
    on failure (bad path, unwritable directory, disk full) rather than
    raising -- so a failed export previously wrote no file (or a tiny blank
    one) with nothing telling the caller/user anything went wrong."""

    def _make_panel_with_data(self):
        from fillet.gui.krona_panel import KronaPanel

        panel = KronaPanel()
        tree = _node("G", "Genus", 100, [_leaf("S", "Species", 100)])
        panel.load_tree(tree, samples=["S1"])
        return panel

    def test_export_png_raises_on_an_unwritable_path(self, tmp_path):
        panel = self._make_panel_with_data()
        try:
            bad_path = str(tmp_path / "does_not_exist_dir" / "out.png")
            with pytest.raises(OSError):
                panel.export_png(bad_path)
        finally:
            panel.deleteLater()

    def test_export_png_succeeds_on_a_real_path(self, tmp_path):
        panel = self._make_panel_with_data()
        try:
            out_path = str(tmp_path / "out.png")
            panel.export_png(out_path)  # must not raise
            assert Path(out_path).exists()
        finally:
            panel.deleteLater()

    def test_ui_export_warns_instead_of_silently_failing(self, tmp_path, monkeypatch):
        from fillet.gui.krona_panel import KronaPanel

        panel = self._make_panel_with_data()
        try:
            bad_path = str(tmp_path / "does_not_exist_dir" / "out.png")
            monkeypatch.setattr(
                "qtpy.QtWidgets.QFileDialog.getSaveFileName",
                lambda *a, **kw: (bad_path, ""),
            )
            warnings = []
            monkeypatch.setattr(
                "qtpy.QtWidgets.QMessageBox.warning",
                lambda *a, **kw: warnings.append(a),
            )
            panel._export_png()
            assert warnings, "expected a warning dialog when the PNG export fails"
        finally:
            panel.deleteLater()
