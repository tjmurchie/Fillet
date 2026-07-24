"""Tests for fillet.gui.assembly_panel -- loading-indicator wiring only.

2026-07-23: the Assembly Candidates tab could sit blank for a long time on
first visit with only a small, easy-to-miss "Loading..." status label -- the
user assumed this was a rendering bug rather than a slow background load.
load_started/load_finished let MainWindow drive the shared status-bar
loading indicator (message + live % + ETA) alongside this panel's own label.
"""
from __future__ import annotations

from types import SimpleNamespace

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.assembly_panel import AssemblyPanel, _COLUMNS, _COLUMN_TOOLTIPS  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _candidate(**overrides):
    base = dict(
        sample_id="S1", taxon_id="1", taxon_name="Test taxon", taxon_rank="species",
        kingdom="animals", genome_type="nuclear", ref_mode="organelles-nuclear",
        direct_reads=500, n_covered_windows=30, mean_windows_per_ref=1.0,
        stack_concentration=0.1, composite_authenticity=0.8, direct_conflicted_fraction=0.0,
        est_mappable_reads=500.0, est_depth=10.0, est_breadth_pct=90.0, ref_genome_size_bp=16000,
        tier="A", tier_reason="reads 500 ≥ 100, windows 30 ≥ 25, stk 0.10 < 0.50",
        primary_accession=None, primary_accession_name=None, alt_accessions=[],
        competitive_flag=False, db_scope_note="", assembly_notes=[],
    )
    base.update(overrides)
    return SimpleNamespace(**base)


class TestHeaderAndTierTooltips:
    """2026-07-23 finding: no column header (including "Tier") had any
    tooltip, and the Tier A/B/C/D letter gave no explanation of what it meant
    or why a given candidate got that tier."""

    def test_every_column_has_a_header_tooltip(self):
        headers = {header for header, _, _, _ in _COLUMNS}
        missing = headers - set(_COLUMN_TOOLTIPS)
        assert not missing, f"Columns missing a header tooltip: {missing}"

    def test_header_items_actually_carry_the_tooltip(self):
        panel = AssemblyPanel()
        tier_col = [i for i, (h, *_) in enumerate(_COLUMNS) if h == "Tier"][0]
        tip = panel._table.headerItem().toolTip(tier_col)
        assert tip != ""
        assert "A (strong" in tip or "tier" in tip.lower()

    def test_tier_cell_tooltip_uses_this_candidates_own_reason(self):
        panel = AssemblyPanel()
        cand = _candidate(tier="A", tier_reason="reads 500 ≥ 100, windows 30 ≥ 25")
        panel._populate_table([cand])
        tier_col = [i for i, (h, *_) in enumerate(_COLUMNS) if h == "Tier"][0]
        cell = panel._table.topLevelItem(0)
        tip = cell.toolTip(tier_col)
        assert "reads 500" in tip
        assert tip.startswith("Tier A:")


class TestHeaderLabelOverlapAndTierSummaryTooltips:
    """2026-07-24: the Sample:/Kingdom:/Genome type:/Min tier: labels sat as
    separate sibling widgets right next to their combo boxes with no fixed
    width, overlapping at narrower panel widths. Each combo's own default
    entry ("All samples"/"All kingdoms"/"All types"/"Any tier") already says
    what it filters, so the standalone labels were dropped in favor of a
    tooltip on the combo itself. Separately, the tier summary strip
    (Tier A: N, Tier B: N, ...) had no tooltip explaining what each tier
    means, unlike the tree's own per-candidate Tier cell tooltips."""

    def test_no_standalone_filter_labels_remain(self):
        panel = AssemblyPanel()
        # Only Refresh/Export QPushButtons should remain as "buttons with
        # text" in the filter row -- no bare QLabel("Sample:")-style widgets.
        from qtpy.QtWidgets import QLabel
        labels = panel.findChildren(QLabel)
        texts = {lbl.text() for lbl in labels}
        assert "Sample:" not in texts
        assert "Kingdom:" not in texts
        assert "Genome type:" not in texts
        assert "Min tier:" not in texts

    def test_each_filter_combo_has_a_tooltip_instead(self):
        panel = AssemblyPanel()
        assert panel._sample_combo.toolTip() != ""
        assert panel._kingdom_combo.toolTip() != ""
        assert panel._genome_type_combo.toolTip() != ""
        assert panel._min_tier_combo.toolTip() != ""

    def test_every_tier_summary_label_has_a_tooltip(self):
        panel = AssemblyPanel()
        for tier in ("A", "B", "C", "D", "COMPETITIVE"):
            tip = panel._tier_labels[tier].toolTip()
            assert tip != "", f"Tier {tier} summary label has no tooltip"

    def test_tier_summary_tooltip_text_matches_the_named_tier(self):
        panel = AssemblyPanel()
        assert "Tier A" in panel._tier_labels["A"].toolTip()
        assert "Tier D" in panel._tier_labels["D"].toolTip()
        assert "competitive" in panel._tier_labels["COMPETITIVE"].toolTip().lower()


class TestSpeciesOnlyWiring:
    """2026-07-23: Assembly Candidates showed genus/family/clade-level rows
    (e.g. plant clade "lamiids") -- the GUI's background worker must request
    species_only=True from get_assembly_candidates()."""

    def test_load_worker_requests_species_only(self, tmp_path, monkeypatch):
        from fillet.gui.assembly_panel import _LoadWorker
        import fillet.assembly_readiness as ar

        captured = {}

        def _fake_get_assembly_candidates(db, **kwargs):
            captured.update(kwargs)
            return []

        monkeypatch.setattr(ar, "get_assembly_candidates", _fake_get_assembly_candidates)
        worker = _LoadWorker(str(tmp_path / "x.fillet"), None, None, None, "D")
        worker.run()
        assert captured.get("species_only") is True


class TestExpandableLineageSubRows:
    """2026-07-23: "within the species level candidate, you can click on it,
    and a few sub rows appear below showing the stats for reads to the
    species, genus, and family ranks". Genus/family stats are fetched lazily
    on first expand, not eagerly for every candidate up front."""

    def _taxon_col(self):
        return [i for i, (_, attr, _, _) in enumerate(_COLUMNS) if attr == "taxon_name"][0]

    def test_populate_adds_a_placeholder_child_without_fetching(self, monkeypatch):
        import fillet.assembly_readiness as ar
        called = []
        monkeypatch.setattr(
            ar, "get_lineage_assembly_stats",
            lambda *a, **k: called.append(1) or {"genus": None, "family": None},
        )
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        assert top.childCount() == 1  # dummy placeholder only
        assert called == []  # not fetched yet -- only on actual expand

    def test_expanding_fetches_and_replaces_dummy_with_real_rows(self, monkeypatch):
        import fillet.assembly_readiness as ar
        genus_cand = _candidate(taxon_id="100", taxon_name="TestGenus", taxon_rank="genus")
        family_cand = _candidate(taxon_id="10", taxon_name="TestFamily", taxon_rank="family")
        monkeypatch.setattr(
            ar, "get_lineage_assembly_stats",
            lambda *a, **k: {"genus": genus_cand, "family": family_cand},
        )
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        panel._on_item_expanded(top)
        assert top.childCount() == 2
        taxon_col = self._taxon_col()
        labels = {top.child(i).text(taxon_col) for i in range(top.childCount())}
        assert any("Genus" in lbl and "TestGenus" in lbl for lbl in labels)
        assert any("Family" in lbl and "TestFamily" in lbl for lbl in labels)

    def test_no_lineage_data_shows_a_real_message_not_a_crash(self, monkeypatch):
        import fillet.assembly_readiness as ar
        monkeypatch.setattr(ar, "get_lineage_assembly_stats", lambda *a, **k: {"genus": None, "family": None})
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        panel._on_item_expanded(top)
        assert top.childCount() == 1
        assert "no" in top.child(0).text(0).lower()

    def test_re_expanding_does_not_refetch(self, monkeypatch):
        import fillet.assembly_readiness as ar
        calls = []
        genus_cand = _candidate(taxon_id="100", taxon_name="TestGenus", taxon_rank="genus")

        def _fake(*a, **k):
            calls.append(1)
            return {"genus": genus_cand, "family": None}

        monkeypatch.setattr(ar, "get_lineage_assembly_stats", _fake)
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        panel._on_item_expanded(top)
        panel._on_item_expanded(top)  # collapse/re-expand -- must not re-fetch
        assert len(calls) == 1


class TestClickSelectsTaxonInMainTree:
    """2026-07-24: Assembly Candidates was one of the only panels not wired
    to select its clicked row's taxon in the main tree (unlike top_table/
    krona/detail/top_taxa/bookmarks, all connected to _show_taxid_in_tree)."""

    def _taxon_col(self):
        return [i for i, (_, attr, _, _) in enumerate(_COLUMNS) if attr == "taxon_name"][0]

    def test_clicking_species_row_emits_its_taxid(self):
        panel = AssemblyPanel()
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        captured = []
        panel.taxon_selected.connect(captured.append)
        panel._on_item_clicked(top, 0)
        assert captured == ["1000"]

    def test_clicking_genus_sub_row_emits_the_genus_taxid_not_the_species_one(self, monkeypatch):
        import fillet.assembly_readiness as ar
        genus_cand = _candidate(taxon_id="100", taxon_name="TestGenus", taxon_rank="genus")
        monkeypatch.setattr(
            ar, "get_lineage_assembly_stats",
            lambda *a, **k: {"genus": genus_cand, "family": None},
        )
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        panel._on_item_expanded(top)
        genus_row = top.child(0)
        captured = []
        panel.taxon_selected.connect(captured.append)
        panel._on_item_clicked(genus_row, 0)
        assert captured == ["100"]

    def test_clicking_placeholder_row_with_no_taxid_emits_nothing(self):
        panel = AssemblyPanel()
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        dummy_child = top.child(0)  # the "Loading…" placeholder, no taxid set
        captured = []
        panel.taxon_selected.connect(captured.append)
        panel._on_item_clicked(dummy_child, 0)
        assert captured == []


class TestLoadingSignals:
    def test_refresh_emits_load_started_before_starting_the_worker(self, tmp_path):
        panel = AssemblyPanel()
        panel._db_path = str(tmp_path / "nonexistent.fillet")
        started = []
        panel.load_started.connect(lambda: started.append(1))
        panel._refresh()
        assert started == [1]
        assert panel._status_lbl.text() == "Loading…"
        panel._worker.wait(2000)
        QApplication.processEvents()

    def test_on_loaded_emits_load_finished(self):
        panel = AssemblyPanel()
        finished = []
        panel.load_finished.connect(lambda: finished.append(1))
        panel._on_loaded([], "some error")
        assert finished == [1]
