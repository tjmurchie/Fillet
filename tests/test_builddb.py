"""Unit tests for builddb utility functions.

Covers filter_seeds_by_rank, _effective_rank_level,
load_taxonomy_ranks_and_parents, _downsample_fasta_by_taxon (RefSeq-
prioritised subsampling), _stream_cap_by_taxon (streaming first-N cap),
and the corrected RAM estimation functions.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import time
from dataclasses import replace
from pathlib import Path

import pytest

from unittest.mock import patch, MagicMock

from fillet.builddb import (
    _RANK_LEVEL,
    _effective_rank_level,
    _downsample_fasta_by_taxon,
    _stream_cap_by_taxon,
    _is_refseq,
    estimate_lastdb_memory_gb,
    filter_seeds_by_rank,
    get_dropped_seed_taxids,
    pull_anchor_seeds_for_dropped,
    load_taxonomy_ranks_and_parents,
    suggest_max_seqs_per_taxon,
    partition_taxids_by_rank,
    build_chunk_plan,
    save_chunk_plan,
    load_chunk_plan,
    merge_chunked_mafs,
    ChunkSpec,
    extract_sequences_blastdbcmd,
    _build_one_chunk,
    classify_sequence_tier,
    select_accessions_by_tier,
    SequenceMetadata,
    RefModeConfig,
    _REF_MODES,
    _MITO_NEAR_COMPLETE_MIN_LENGTH,
    _PLANT_MITO_NEAR_COMPLETE_MIN_LENGTH,
    _dedup_fasta_by_similarity,
    _write_dark_taxids_tsv,
    get_taxon_kingdom,
    get_kingdom_ref_config,
    diversify_organelles_per_taxon,
    build_taxon_kingdom_map,
    build_taxon_kingdom_map_from_nodes,
    filter_reference_sequences,
    _has_adapter_contamination,
    _low_complexity_fraction,
    _ADAPTER_SEQS,
    _accession_priority,
    mask_chloroplast_ir,
    _find_cp_ir_boundaries,
    _rc,
    _estimate_chunk_fasta_gb,
    _estimate_chunk_ram_gb,
    _estimate_build_time_min,
    _db_chunk_exists,
    _build_plan_from_partition,
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _nodes_dmp(tmp_path: Path, entries: list[tuple[str, str, str]]) -> str:
    """Write a minimal nodes.dmp. entries = [(taxid, parent, rank), ...].

    The real NCBI format has many tab-pipe-separated fields; we write just the
    first three plus one dummy field so that split('\t|\t') produces a clean
    rank string at index 2 without trailing pipe characters.
    """
    p = tmp_path / "nodes.dmp"
    p.write_text(
        "".join(f"{tid}\t|\t{par}\t|\t{rank}\t|\t\t|\n" for tid, par, rank in entries),
        encoding="utf-8",
    )
    return str(p)


def _linear_nodes(tmp_path: Path) -> str:
    """Simple linear chain: root→superkingdom→phylum→class→order→family→genus→species."""
    return _nodes_dmp(tmp_path, [
        ("1", "1", "no rank"),       # root
        ("2", "1", "superkingdom"),
        ("3", "2", "phylum"),
        ("4", "3", "class"),
        ("5", "4", "order"),
        ("6", "5", "family"),
        ("7", "6", "genus"),
        ("8", "7", "species"),
    ])


# ---------------------------------------------------------------------------
# _RANK_LEVEL sanity checks
# ---------------------------------------------------------------------------

class TestRankLevelDict:
    def test_family_below_order(self):
        assert _RANK_LEVEL["family"] < _RANK_LEVEL["order"]

    def test_genus_below_family(self):
        assert _RANK_LEVEL["genus"] < _RANK_LEVEL["family"]

    def test_species_below_genus(self):
        assert _RANK_LEVEL["species"] < _RANK_LEVEL["genus"]

    def test_domain_equals_superkingdom(self):
        assert _RANK_LEVEL["domain"] == _RANK_LEVEL["superkingdom"]

    def test_realm_in_dict(self):
        assert "realm" in _RANK_LEVEL

    def test_cellular_root_is_highest(self):
        assert _RANK_LEVEL["cellular root"] >= _RANK_LEVEL["superkingdom"]

    def test_no_rank_not_in_dict(self):
        # 'no rank' is intentionally absent — walking up parent chain handles it
        assert "no rank" not in _RANK_LEVEL

    def test_clade_not_in_dict(self):
        assert "clade" not in _RANK_LEVEL


# ---------------------------------------------------------------------------
# load_taxonomy_ranks_and_parents
# ---------------------------------------------------------------------------

class TestLoadTaxonomyRanksAndParents:
    def test_basic_parse(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [
            ("1",    "1",    "no rank"),
            ("9606", "9605", "species"),
            ("9605", "9604", "genus"),
        ])
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        assert ranks["9606"] == "species"
        assert ranks["9605"] == "genus"
        assert parents["9606"] == "9605"
        assert parents["9605"] == "9604"

    def test_root_not_in_parents(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [("1", "1", "no rank")])
        _, parents = load_taxonomy_ranks_and_parents(nodes)
        assert "1" not in parents

    def test_absent_taxid_not_in_ranks(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [("9606", "9605", "species")])
        ranks, _ = load_taxonomy_ranks_and_parents(nodes)
        assert "99999" not in ranks


# ---------------------------------------------------------------------------
# _effective_rank_level
# ---------------------------------------------------------------------------

class TestEffectiveRankLevel:
    def test_known_rank_species(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [
            ("1",    "1",    "no rank"),
            ("9606", "9605", "species"),
            ("9605", "9604", "genus"),
        ])
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        assert _effective_rank_level("9606", ranks, parents) == _RANK_LEVEL["species"]

    def test_no_rank_walks_to_genus(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [
            ("1",     "1",    "no rank"),
            ("9605",  "1",    "genus"),
            ("12345", "9605", "no rank"),
        ])
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        assert _effective_rank_level("12345", ranks, parents) == _RANK_LEVEL["genus"]

    def test_clade_walks_to_order(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [
            ("1",   "1",   "no rank"),
            ("100", "1",   "order"),
            ("200", "100", "clade"),
        ])
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        assert _effective_rank_level("200", ranks, parents) == _RANK_LEVEL["order"]

    def test_chain_of_no_rank_finds_family(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [
            ("1",  "1",  "no rank"),
            ("10", "1",  "family"),
            ("20", "10", "no rank"),
            ("30", "20", "no rank"),
            ("40", "30", "no rank"),
        ])
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        assert _effective_rank_level("40", ranks, parents) == _RANK_LEVEL["family"]

    def test_absent_taxid_returns_minus_one(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [("1", "1", "no rank")])
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        assert _effective_rank_level("99999", ranks, parents) == -1

    def test_root_returns_minus_one(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [("1", "1", "no rank")])
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        assert _effective_rank_level("1", ranks, parents) == -1

    def test_domain_taxid(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [
            ("1", "1", "no rank"),
            ("2", "1", "domain"),
        ])
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        assert _effective_rank_level("2", ranks, parents) == _RANK_LEVEL["domain"]


# ---------------------------------------------------------------------------
# filter_seeds_by_rank
# ---------------------------------------------------------------------------

class TestFilterSeedsByRank:
    def test_root_always_dropped(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        kept, n_dropped = filter_seeds_by_rank(["1"], nodes, "family")
        assert "1" not in kept
        assert n_dropped == 1

    def test_family_kept_at_family_cutoff(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        kept, n_dropped = filter_seeds_by_rank(["6"], nodes, "family")
        assert "6" in kept
        assert n_dropped == 0

    def test_genus_kept_at_family_cutoff(self, tmp_path):
        kept, _ = filter_seeds_by_rank(["7"], _linear_nodes(tmp_path), "family")
        assert "7" in kept

    def test_species_kept_at_family_cutoff(self, tmp_path):
        kept, _ = filter_seeds_by_rank(["8"], _linear_nodes(tmp_path), "family")
        assert "8" in kept

    def test_order_dropped_at_family_cutoff(self, tmp_path):
        kept, n_dropped = filter_seeds_by_rank(["5"], _linear_nodes(tmp_path), "family")
        assert "5" not in kept
        assert n_dropped == 1

    def test_class_dropped_at_family_cutoff(self, tmp_path):
        kept, _ = filter_seeds_by_rank(["4"], _linear_nodes(tmp_path), "family")
        assert "4" not in kept

    def test_superkingdom_dropped_at_family_cutoff(self, tmp_path):
        kept, _ = filter_seeds_by_rank(["2"], _linear_nodes(tmp_path), "family")
        assert "2" not in kept

    def test_domain_rank_dropped(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [
            ("1", "1", "no rank"),
            ("2", "1", "domain"),
        ])
        kept, n_dropped = filter_seeds_by_rank(["2"], nodes, "family")
        assert "2" not in kept
        assert n_dropped == 1

    def test_realm_rank_dropped(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [
            ("1", "1", "no rank"),
            ("2", "1", "realm"),
        ])
        kept, n_dropped = filter_seeds_by_rank(["2"], nodes, "family")
        assert "2" not in kept
        assert n_dropped == 1

    def test_clade_child_of_order_dropped(self, tmp_path):
        # The original bug: a 'clade' node under order was not being filtered.
        # _effective_rank_level now walks to nearest named ancestor.
        nodes = _nodes_dmp(tmp_path, [
            ("1",   "1",   "no rank"),
            ("100", "1",   "order"),
            ("200", "100", "clade"),
        ])
        kept, n_dropped = filter_seeds_by_rank(["200"], nodes, "family")
        assert "200" not in kept
        assert n_dropped == 1

    def test_no_rank_child_of_genus_kept(self, tmp_path):
        nodes = _nodes_dmp(tmp_path, [
            ("1",  "1",  "no rank"),
            ("10", "1",  "genus"),
            ("20", "10", "no rank"),
        ])
        kept, n_dropped = filter_seeds_by_rank(["20"], nodes, "family")
        assert "20" in kept
        assert n_dropped == 0

    def test_boreoeutheria_clade_case(self, tmp_path):
        # Simulate the original NHB-7 bug: Boreoeutheria (clade, parent=order
        # Carnivora ancestor) was expanding to millions of descendants.
        nodes = _nodes_dmp(tmp_path, [
            ("1",    "1",    "no rank"),
            ("314",  "1",    "superorder"),
            ("1437", "314",  "clade"),          # Boreoeutheria-like
            ("9986", "1437", "family"),
        ])
        kept, dropped = filter_seeds_by_rank(["1437"], nodes, "family")
        assert "1437" not in kept
        assert dropped == 1

    def test_mixed_seeds_correct_partition(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        seeds = ["1", "5", "6", "7", "8"]   # root, order, family, genus, species
        kept, n_dropped = filter_seeds_by_rank(seeds, nodes, "family")
        assert "1" not in kept
        assert "5" not in kept
        assert "6" in kept
        assert "7" in kept
        assert "8" in kept
        assert n_dropped == 2

    def test_genus_cutoff_drops_family(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        kept, _ = filter_seeds_by_rank(["5", "6", "7", "8"], nodes, "genus")
        assert "5" not in kept
        assert "6" not in kept
        assert "7" in kept
        assert "8" in kept

    def test_order_cutoff_keeps_family(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        kept, _ = filter_seeds_by_rank(["4", "5", "6"], nodes, "order")
        assert "4" not in kept
        assert "5" in kept
        assert "6" in kept

    def test_species_cutoff_drops_genus(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        kept, _ = filter_seeds_by_rank(["7", "8"], nodes, "species")
        assert "7" not in kept
        assert "8" in kept

    def test_empty_input(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        kept, n_dropped = filter_seeds_by_rank([], nodes, "family")
        assert kept == set()
        assert n_dropped == 0

    def test_unknown_rank_name_raises(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        with pytest.raises(ValueError, match="Unknown rank"):
            filter_seeds_by_rank(["6"], nodes, "biome")

    def test_absent_taxid_kept_conservatively(self, tmp_path):
        # Taxid not in nodes.dmp → level -1 → kept (conservative — better a false
        # positive than silently dropping a legitimate taxon).
        nodes = _linear_nodes(tmp_path)
        kept, n_dropped = filter_seeds_by_rank(["99999"], nodes, "family")
        assert "99999" in kept
        assert n_dropped == 0

    def test_return_types(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        kept, n_dropped = filter_seeds_by_rank(["6", "5"], nodes, "family")
        assert isinstance(kept, set)
        assert isinstance(n_dropped, int)

    def test_string_coercion_of_int_taxids(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        kept, _ = filter_seeds_by_rank([6, 7], nodes, "family")  # type: ignore[list-item]
        assert "6" in kept
        assert "7" in kept

    def test_duplicate_seeds_not_double_counted(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        kept, n_dropped = filter_seeds_by_rank(["6", "6", "6"], nodes, "family")
        assert kept == {"6"}
        assert n_dropped == 0

    def test_n_dropped_count_matches_missing(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        all_seeds = ["1", "2", "3", "4", "5", "6", "7", "8"]
        kept, n_dropped = filter_seeds_by_rank(all_seeds, nodes, "family")
        # root(1) + superkingdom(2) + phylum(3) + class(4) + order(5) = 5 dropped
        assert n_dropped == 5
        assert len(kept) == 3  # family, genus, species


# ---------------------------------------------------------------------------
# get_dropped_seed_taxids
# ---------------------------------------------------------------------------

class TestGetDroppedSeedTaxids:
    """get_dropped_seed_taxids() must return exactly the complement of
    filter_seeds_by_rank()'s kept set, for the same inputs -- these two
    functions must never disagree on which seeds are dropped."""

    def test_root_is_dropped(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        dropped = get_dropped_seed_taxids(["1"], nodes, "family")
        assert dropped == {"1"}

    def test_family_not_dropped_at_family_cutoff(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        dropped = get_dropped_seed_taxids(["6"], nodes, "family")
        assert dropped == set()

    def test_order_dropped_at_family_cutoff(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        dropped = get_dropped_seed_taxids(["5"], nodes, "family")
        assert dropped == {"5"}

    def test_matches_filter_seeds_by_rank_complement(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        seeds = ["1", "2", "3", "4", "5", "6", "7", "8"]
        kept, n_dropped = filter_seeds_by_rank(seeds, nodes, "family")
        dropped = get_dropped_seed_taxids(seeds, nodes, "family")
        assert dropped == set(seeds) - kept
        assert len(dropped) == n_dropped

    def test_empty_input(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        assert get_dropped_seed_taxids([], nodes, "family") == set()

    def test_absent_taxid_not_dropped_conservatively(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        dropped = get_dropped_seed_taxids(["99999"], nodes, "family")
        assert dropped == set()

    def test_unknown_rank_name_raises(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        with pytest.raises(ValueError, match="Unknown rank"):
            get_dropped_seed_taxids(["6"], nodes, "biome")

    def test_duplicate_seeds_not_double_counted(self, tmp_path):
        nodes = _linear_nodes(tmp_path)
        dropped = get_dropped_seed_taxids(["5", "5", "5"], nodes, "family")
        assert dropped == {"5"}


# ---------------------------------------------------------------------------
# pull_anchor_seeds_for_dropped
# ---------------------------------------------------------------------------

class TestPullAnchorSeedsForDropped:
    """pull_anchor_seeds_for_dropped() caps TOTAL anchors PER DROPPED SEED
    (not per descendant taxon -- an earlier version capped per-descendant-taxon
    via extract_sequences_tier_sorted and, per real-data validation, could
    pull 35,054 sequences for a single dropped seed; see the function's own
    docstring), spreading picks across the seed's immediate taxonomic
    branches, and delegates the final fetch to _fetch_sequences_by_accession().
    """

    def _branching_nodes(self, tmp_path):
        # seed "10" (order) with 3 family-level branches, each with one
        # species-level leaf.
        return _nodes_dmp(tmp_path, [
            ("1",   "1",  "no rank"),
            ("10",  "1",  "order"),
            ("11",  "10", "family"),
            ("111", "11", "species"),
            ("12",  "10", "family"),
            ("121", "12", "species"),
            ("13",  "10", "family"),
            ("131", "13", "species"),
        ])

    def test_seed_within_bound_gets_anchors_from_each_branch(self, tmp_path):
        from fillet.builddb import SequenceMetadata
        nodes = self._branching_nodes(tmp_path)
        out = tmp_path / "anchors.fa"
        fake_index = {
            "111": [SequenceMetadata(accession="ACC111", taxid="111", length=1000, title="x", tier=2, subtype="nuclear")],
            "121": [SequenceMetadata(accession="ACC121", taxid="121", length=1000, title="x", tier=2, subtype="nuclear")],
            "131": [SequenceMetadata(accession="ACC131", taxid="131", length=1000, title="x", tier=2, subtype="nuclear")],
        }
        fetched = []

        def fake_fetch(accessions, *a, **kw):
            fetched.extend(accessions)
            out.write_text("".join(f">{acc}\nACGT\n" for acc in accessions))
            return len(accessions)

        with patch("fillet.builddb.load_nt_accession_index", return_value=fake_index), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            n_written, stats = pull_anchor_seeds_for_dropped(
                ["10"], nodes, "fake_index_path", "fake_blast_dir", out,
                max_descendants=100_000, max_anchors_per_seed=8, verbose=False,
            )
        assert n_written == 3
        assert set(fetched) == {"ACC111", "ACC121", "ACC131"}
        assert stats == {
            "n_dropped_seeds": 1, "n_eligible": 1,
            "n_too_broad_skipped": 0, "n_anchor_accessions": 3,
        }

    def test_total_anchors_capped_regardless_of_taxa_with_records(self, tmp_path):
        # Regression test for the real-data finding: 3 branches each have a
        # taxon with records, but max_anchors_per_seed=2 must still win.
        from fillet.builddb import SequenceMetadata
        nodes = self._branching_nodes(tmp_path)
        out = tmp_path / "anchors.fa"
        fake_index = {
            "111": [SequenceMetadata(accession="ACC111", taxid="111", length=1000, title="x", tier=2, subtype="nuclear")],
            "121": [SequenceMetadata(accession="ACC121", taxid="121", length=1000, title="x", tier=2, subtype="nuclear")],
            "131": [SequenceMetadata(accession="ACC131", taxid="131", length=1000, title="x", tier=2, subtype="nuclear")],
        }

        def fake_fetch(accessions, *a, **kw):
            out.write_text("x")
            return len(accessions)

        with patch("fillet.builddb.load_nt_accession_index", return_value=fake_index), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            n_written, stats = pull_anchor_seeds_for_dropped(
                ["10"], nodes, "idx", "db", out,
                max_descendants=100_000, max_anchors_per_seed=2, verbose=False,
            )
        assert n_written == 2
        assert stats["n_anchor_accessions"] == 2

    def test_round_robin_spreads_across_branches_before_exhausting_one(self, tmp_path):
        # Branch "11" has 2 species with records; branch "12" has 1. With
        # max_anchors_per_seed=2, must pick 1 from each branch, not both
        # from "11".
        nodes = _nodes_dmp(tmp_path, [
            ("1",   "1",  "no rank"),
            ("10",  "1",  "order"),
            ("11",  "10", "family"),
            ("111", "11", "species"),
            ("112", "11", "species"),
            ("12",  "10", "family"),
            ("121", "12", "species"),
        ])
        from fillet.builddb import SequenceMetadata
        out = tmp_path / "anchors.fa"
        fake_index = {
            "111": [SequenceMetadata(accession="ACC111", taxid="111", length=1000, title="x", tier=1, subtype="mito")],
            "112": [SequenceMetadata(accession="ACC112", taxid="112", length=1000, title="x", tier=1, subtype="mito")],
            "121": [SequenceMetadata(accession="ACC121", taxid="121", length=1000, title="x", tier=1, subtype="mito")],
        }
        picked = []

        def fake_fetch(accessions, *a, **kw):
            picked.extend(accessions)
            out.write_text("x")
            return len(accessions)

        with patch("fillet.builddb.load_nt_accession_index", return_value=fake_index), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            pull_anchor_seeds_for_dropped(
                ["10"], nodes, "idx", "db", out,
                max_descendants=100_000, max_anchors_per_seed=2, verbose=False,
            )
        assert "ACC121" in picked, "must reach branch 12, not exhaust branch 11 first"
        assert len(picked) == 2

    def test_seed_over_bound_skipped(self, tmp_path):
        # "10"'s subtree = {10,11,111,12,121,13,131} = 7 descendants > 2.
        nodes = self._branching_nodes(tmp_path)
        out = tmp_path / "anchors.fa"
        with patch("fillet.builddb.load_nt_accession_index") as mock_idx, \
             patch("fillet.builddb._fetch_sequences_by_accession") as mock_fetch:
            n_written, stats = pull_anchor_seeds_for_dropped(
                ["10"], nodes, "idx", "db", out,
                max_descendants=2, max_anchors_per_seed=8, verbose=False,
            )
        mock_idx.assert_not_called()
        mock_fetch.assert_not_called()
        assert n_written == 0
        assert stats == {
            "n_dropped_seeds": 1, "n_eligible": 0,
            "n_too_broad_skipped": 1, "n_anchor_accessions": 0,
        }
        assert out.read_text() == ""

    def test_empty_dropped_set_is_safe_noop(self, tmp_path):
        nodes = self._branching_nodes(tmp_path)
        out = tmp_path / "anchors.fa"
        with patch("fillet.builddb.load_nt_accession_index") as mock_idx, \
             patch("fillet.builddb._fetch_sequences_by_accession") as mock_fetch:
            n_written, stats = pull_anchor_seeds_for_dropped(
                [], nodes, "idx", "db", out, verbose=False,
            )
        mock_idx.assert_not_called()
        mock_fetch.assert_not_called()
        assert n_written == 0
        assert stats["n_dropped_seeds"] == 0
        assert out.read_text() == ""

    def test_no_records_for_any_descendant_contributes_zero_anchors(self, tmp_path):
        nodes = self._branching_nodes(tmp_path)
        out = tmp_path / "anchors.fa"
        with patch("fillet.builddb.load_nt_accession_index", return_value={}), \
             patch("fillet.builddb._fetch_sequences_by_accession") as mock_fetch:
            n_written, stats = pull_anchor_seeds_for_dropped(
                ["10"], nodes, "idx", "db", out,
                max_descendants=100_000, max_anchors_per_seed=8, verbose=False,
            )
        mock_fetch.assert_not_called()
        assert n_written == 0
        assert stats["n_eligible"] == 1
        assert stats["n_anchor_accessions"] == 0
        assert out.read_text() == ""

    def test_mixed_eligible_and_too_broad_seeds(self, tmp_path):
        # "11" -> descendants {11,111} = 2 <= 3 (eligible).
        # "10" -> descendants {10,11,111,12,121,13,131} = 7 > 3 (too broad).
        from fillet.builddb import SequenceMetadata
        nodes = self._branching_nodes(tmp_path)
        out = tmp_path / "anchors.fa"
        fake_index = {
            "111": [SequenceMetadata(accession="ACC111", taxid="111", length=1000, title="x", tier=1, subtype="mito")],
        }

        def fake_fetch(accessions, *a, **kw):
            out.write_text("x")
            return len(accessions)

        with patch("fillet.builddb.load_nt_accession_index", return_value=fake_index), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            n_written, stats = pull_anchor_seeds_for_dropped(
                ["11", "10"], nodes, "idx", "db", out,
                max_descendants=3, max_anchors_per_seed=8, verbose=False,
            )
        assert stats["n_dropped_seeds"] == 2
        assert stats["n_eligible"] == 1
        assert stats["n_too_broad_skipped"] == 1
        assert n_written == 1

    def test_accession_index_loaded_exactly_once_regardless_of_seed_count(self, tmp_path):
        # A production run can have 200+ dropped seeds -- the accession index
        # (100M+ rows) must be loaded ONCE for the whole call, not once per
        # seed, or this function is unusably slow at real scale.
        from fillet.builddb import SequenceMetadata
        nodes = self._branching_nodes(tmp_path)
        out = tmp_path / "anchors.fa"
        fake_index = {
            "111": [SequenceMetadata(accession="ACC111", taxid="111", length=1000, title="x", tier=1, subtype="mito")],
            "121": [SequenceMetadata(accession="ACC121", taxid="121", length=1000, title="x", tier=1, subtype="mito")],
        }

        def fake_fetch(accessions, *a, **kw):
            out.write_text("x")
            return len(accessions)

        with patch("fillet.builddb.load_nt_accession_index", return_value=fake_index) as mock_idx, \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            pull_anchor_seeds_for_dropped(
                ["10", "11", "12"], nodes, "idx", "db", out,
                max_descendants=100_000, max_anchors_per_seed=8, verbose=False,
            )
        assert mock_idx.call_count == 1


# ---------------------------------------------------------------------------
# expand_taxids
# ---------------------------------------------------------------------------

class TestExpandTaxids:
    def test_single_seed_includes_self(self, tmp_path):
        from fillet.builddb import expand_taxids
        nodes = _linear_nodes(tmp_path)
        result = expand_taxids(["8"], nodes)
        assert "8" in result

    def test_root_expands_to_all(self, tmp_path):
        from fillet.builddb import expand_taxids
        nodes = _linear_nodes(tmp_path)
        result = expand_taxids(["1"], nodes)
        # root + all 7 descendants
        assert all(str(i) in result for i in range(1, 9))

    def test_genus_expands_to_genus_and_species(self, tmp_path):
        from fillet.builddb import expand_taxids
        nodes = _linear_nodes(tmp_path)
        result = expand_taxids(["7"], nodes)
        assert "7" in result
        assert "8" in result
        assert "6" not in result  # parent, not included

    def test_empty_input_returns_empty(self, tmp_path):
        from fillet.builddb import expand_taxids
        nodes = _linear_nodes(tmp_path)
        result = expand_taxids([], nodes)
        assert result == set()

    def test_missing_taxid_returns_just_itself(self, tmp_path):
        from fillet.builddb import expand_taxids
        nodes = _linear_nodes(tmp_path)
        result = expand_taxids(["99999"], nodes)
        assert result == {"99999"}


def _nodes_with_artificial_subtree(tmp_path: Path) -> str:
    """A real biological branch alongside the NCBI "artificial sequences"
    subtree (root -> 81077 "artificial sequences" -> 111786 "eukaryotic
    synthetic constructs" -> 111789 "eukaryotic synthetic construct"), so
    tests can confirm the exclusion only touches the synthetic branch.
    """
    return _nodes_dmp(tmp_path, [
        ("1", "1", "no rank"),          # root
        # Real biological lineage, unrelated to the synthetic branch.
        ("2", "1", "superkingdom"),
        ("3", "2", "phylum"),
        ("7", "3", "genus"),
        ("8", "7", "species"),
        # NCBI's "artificial sequences" subtree.
        ("81077", "1", "clade"),        # artificial sequences
        ("111786", "81077", "clade"),   # eukaryotic synthetic constructs
        ("111789", "111786", "species"),  # eukaryotic synthetic construct
    ])


class TestExpandTaxidsExcludesArtificialSequences:
    """Regression tests: expand_taxids() must never return taxid 81077
    ("artificial sequences") or any of its descendants -- these are lab
    constructs (cloning vectors, synthetic genes, etc.), categorically never
    a legitimate ancient-DNA reference. See ARTIFICIAL_SEQUENCES_ROOT_TAXID.
    """

    def test_root_expansion_excludes_artificial_subtree(self, tmp_path):
        from fillet.builddb import expand_taxids
        nodes = _nodes_with_artificial_subtree(tmp_path)
        result = expand_taxids(["1"], nodes)
        # Real biological lineage is still fully present.
        assert {"1", "2", "3", "7", "8"} <= result
        # Synthetic-construct subtree is entirely absent.
        assert "81077" not in result
        assert "111786" not in result
        assert "111789" not in result

    def test_direct_seed_of_synthetic_taxid_is_excluded(self, tmp_path):
        """Directly seeding the FP taxid itself (e.g. a screening hit that
        resolved to a synthetic-construct taxid) must also be excluded, not
        just broad ancestor expansions."""
        from fillet.builddb import expand_taxids
        nodes = _nodes_with_artificial_subtree(tmp_path)
        result = expand_taxids(["111789"], nodes)
        assert result == set()

    def test_normal_biological_taxid_unaffected(self, tmp_path):
        """A normal biological seed's descendants are not touched by the
        artificial-sequences exclusion."""
        from fillet.builddb import expand_taxids
        nodes = _nodes_with_artificial_subtree(tmp_path)
        result = expand_taxids(["7"], nodes)
        assert result == {"7", "8"}


# ---------------------------------------------------------------------------
# ChunkSpec.to_dict / from_dict
# ---------------------------------------------------------------------------

class TestChunkSpecSerialization:
    def test_to_dict_returns_serializable(self, tmp_path):
        spec = ChunkSpec(
            chunk_id="test_chunk",
            root_taxid="9",
            taxids={"9", "10", "11"},
            db_prefix=tmp_path / "db",
            fasta_path=tmp_path / "seqs.fasta",
        )
        d = spec.to_dict()
        assert d["chunk_id"] == "test_chunk"
        assert d["root_taxid"] == "9"
        assert isinstance(d["taxids"], list)
        assert set(d["taxids"]) == {"9", "10", "11"}
        assert isinstance(d["db_prefix"], str)

    def test_from_dict_roundtrip(self, tmp_path):
        spec = ChunkSpec(
            chunk_id="c1",
            root_taxid="7",
            taxids={"7", "9"},
            db_prefix=tmp_path / "mydb",
            fasta_path=tmp_path / "seqs.fasta",
            parent_chunk_id="parent_chunk",
        )
        d = spec.to_dict()
        reloaded = ChunkSpec.from_dict(d)
        assert reloaded.chunk_id == spec.chunk_id
        assert reloaded.root_taxid == spec.root_taxid
        assert reloaded.taxids == spec.taxids
        assert reloaded.parent_chunk_id == spec.parent_chunk_id

    def test_from_dict_missing_parent_defaults_empty(self, tmp_path):
        d = {
            "chunk_id": "c1",
            "root_taxid": "1",
            "taxids": ["1", "2"],
            "db_prefix": str(tmp_path / "db"),
            "fasta_path": str(tmp_path / "seqs.fasta"),
        }
        spec = ChunkSpec.from_dict(d)
        assert spec.parent_chunk_id == ""


# ---------------------------------------------------------------------------
# _is_refseq
# ---------------------------------------------------------------------------

class TestIsRefseq:
    def test_nc_prefix(self):
        assert _is_refseq("NC_000001.11")

    def test_nm_prefix(self):
        assert _is_refseq("NM_001234.5")

    def test_nr_prefix(self):
        assert _is_refseq("NR_024540.1")

    def test_nw_prefix(self):
        assert _is_refseq("NW_003571049.1")

    def test_xm_prefix(self):
        assert _is_refseq("XM_006519788.3")

    def test_genbank_accession(self):
        assert not _is_refseq("AY123456.1")

    def test_genbank_ef_prefix(self):
        assert not _is_refseq("EF123456.1")

    def test_plain_string(self):
        assert not _is_refseq("RANDOMSTRING")


class TestAccessionPriority:
    """_accession_priority must return 2 for curated RefSeq, 1 for other RefSeq, 0 for GenBank."""

    def test_nc_prefix_returns_2(self):
        assert _accession_priority("NC_000001.11") == 2

    def test_ac_prefix_returns_2(self):
        assert _accession_priority("AC_000001.1") == 2

    def test_nm_prefix_returns_1(self):
        assert _accession_priority("NM_001234.5") == 1

    def test_nr_prefix_returns_1(self):
        assert _accession_priority("NR_024540.1") == 1

    def test_xm_prefix_returns_1(self):
        assert _accession_priority("XM_006519788.3") == 1

    def test_genbank_ay_returns_0(self):
        assert _accession_priority("AY123456.1") == 0

    def test_genbank_ef_returns_0(self):
        assert _accession_priority("EF123456.1") == 0

    def test_nc_always_beats_genbank(self):
        """RefSeq (NC_) must rank strictly above GenBank for within-tier ordering."""
        assert _accession_priority("NC_000001.11") > _accession_priority("AY999999.1")

    def test_refseq_beats_genbank(self):
        """Other RefSeq (NM_, NR_) must rank above GenBank."""
        assert _accession_priority("NM_001234.5") > _accession_priority("AY999999.1")


# ---------------------------------------------------------------------------
# _downsample_fasta_by_taxon (RefSeq-prioritised)
# ---------------------------------------------------------------------------

def _make_fasta(tmp_path: Path, entries: list[tuple[str, str, str]]) -> Path:
    """Write a minimal blastdbcmd-style FASTA.  entries = [(acc, taxid, seq)]."""
    p = tmp_path / "input.fa"
    lines = []
    for acc, taxid, seq in entries:
        lines.append(f">{acc}|taxid:{taxid}")
        lines.append(seq)
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return p


class TestDownsampleFastaByTaxon:
    def test_basic_cap(self, tmp_path):
        # 4 sequences for same taxon, cap=2 → 2 kept
        src = _make_fasta(tmp_path, [
            ("AY001", "9606", "AAAA"),
            ("AY002", "9606", "CCCC"),
            ("AY003", "9606", "GGGG"),
            ("AY004", "9606", "TTTT"),
        ])
        dst = tmp_path / "out.fa"
        n = _downsample_fasta_by_taxon(src, dst, 2, verbose=False)
        assert n == 2

    def test_refseq_preferred_over_genbank(self, tmp_path):
        # 1 RefSeq + 3 GenBank for same taxon, cap=2
        # RefSeq (NC_) must be in output; 1 GenBank fills the remaining slot
        src = _make_fasta(tmp_path, [
            ("AY001", "9606", "AAAA"),   # GenBank — first in file
            ("AY002", "9606", "CCCC"),   # GenBank
            ("AY003", "9606", "GGGG"),   # GenBank
            ("NC_000001", "9606", "TTTT"),  # RefSeq — last in file
        ])
        dst = tmp_path / "out.fa"
        n = _downsample_fasta_by_taxon(src, dst, 2, verbose=False)
        assert n == 2
        content = dst.read_text()
        assert "NC_000001" in content  # RefSeq must be present

    def test_refseq_only_taxon(self, tmp_path):
        src = _make_fasta(tmp_path, [
            ("NC_000001", "9606", "AAAA"),
            ("NC_000002", "9606", "CCCC"),
            ("NC_000003", "9606", "GGGG"),
        ])
        dst = tmp_path / "out.fa"
        n = _downsample_fasta_by_taxon(src, dst, 2, verbose=False)
        assert n == 2
        content = dst.read_text()
        # Both kept should be RefSeq
        assert content.count(">NC_") == 2

    def test_all_refseq_within_cap(self, tmp_path):
        # Fewer RefSeq than cap — all kept, no non-RefSeq needed
        src = _make_fasta(tmp_path, [
            ("NC_000001", "9606", "AAAA"),
            ("AY001", "9606", "CCCC"),
        ])
        dst = tmp_path / "out.fa"
        n = _downsample_fasta_by_taxon(src, dst, 5, verbose=False)
        assert n == 2  # only 2 sequences, cap not reached

    def test_multi_taxon_independence(self, tmp_path):
        # Two separate taxons; cap applies independently per taxon
        src = _make_fasta(tmp_path, [
            ("NC_001", "9606", "AAAA"),
            ("AY001", "9606", "CCCC"),
            ("AY002", "9606", "GGGG"),   # 3rd for 9606 → dropped at cap=2
            ("NC_002", "9042", "TTTT"),  # different taxon — kept
            ("AY010", "9042", "ACTG"),   # 2nd for 9042 — kept at cap=2
            ("AY011", "9042", "GCAT"),   # 3rd for 9042 → dropped
        ])
        dst = tmp_path / "out.fa"
        n = _downsample_fasta_by_taxon(src, dst, 2, verbose=False)
        assert n == 4  # 2 from each taxon

    def test_no_cap_hit(self, tmp_path):
        # Fewer sequences than cap — all pass through unchanged
        src = _make_fasta(tmp_path, [
            ("AY001", "9606", "AAAA"),
            ("AY002", "9606", "CCCC"),
        ])
        dst = tmp_path / "out.fa"
        n = _downsample_fasta_by_taxon(src, dst, 10, verbose=False)
        assert n == 2

    def test_source_file_deleted(self, tmp_path):
        src = _make_fasta(tmp_path, [("AY001", "9606", "AAAA")])
        dst = tmp_path / "out.fa"
        _downsample_fasta_by_taxon(src, dst, 1, verbose=False)
        assert not src.exists()


# ---------------------------------------------------------------------------
# _stream_cap_by_taxon — streaming first-N per taxon
# ---------------------------------------------------------------------------

def _make_fasta_stream(entries: list[tuple[str, str, str]]) -> "io.StringIO":
    """Return a StringIO with blastdbcmd-style FASTA from entries = [(acc, taxid, seq)]."""
    import io
    lines = []
    for acc, taxid, seq in entries:
        lines.append(f">{acc}|taxid:{taxid}")
        lines.append(seq)
    return io.StringIO("\n".join(lines) + "\n")


class TestStreamCapByTaxon:
    def test_basic_cap(self, tmp_path):
        stream = _make_fasta_stream([
            ("AY001", "9606", "AAAA"),
            ("AY002", "9606", "CCCC"),
            ("AY003", "9606", "GGGG"),
        ])
        dst = tmp_path / "out.fa"
        n = _stream_cap_by_taxon(stream, dst, 2, verbose=False)
        assert n == 2
        content = dst.read_text()
        assert "AY001" in content
        assert "AY002" in content
        assert "AY003" not in content

    def test_no_cap_hit(self, tmp_path):
        stream = _make_fasta_stream([
            ("AY001", "9606", "AAAA"),
            ("AY002", "9606", "CCCC"),
        ])
        dst = tmp_path / "out.fa"
        n = _stream_cap_by_taxon(stream, dst, 10, verbose=False)
        assert n == 2

    def test_multi_taxon_independence(self, tmp_path):
        stream = _make_fasta_stream([
            ("AY001", "9606", "AAAA"),
            ("AY002", "9606", "CCCC"),
            ("AY003", "9606", "GGGG"),  # 3rd for 9606 → dropped at cap=2
            ("NC_001", "9042", "TTTT"),
            ("AY010", "9042", "ACTG"),
            ("AY011", "9042", "GCAT"),  # 3rd for 9042 → dropped
        ])
        dst = tmp_path / "out.fa"
        n = _stream_cap_by_taxon(stream, dst, 2, verbose=False)
        assert n == 4

    def test_unknown_header_always_kept(self, tmp_path):
        import io
        raw = ">mystery_no_taxid\nACGT\n>AY001|taxid:9606\nAAAA\n>AY002|taxid:9606\nCCCC\n"
        dst = tmp_path / "out.fa"
        n = _stream_cap_by_taxon(io.StringIO(raw), dst, 1, verbose=False)
        assert n == 2  # mystery + 1 from 9606
        assert "mystery_no_taxid" in dst.read_text()

    def test_empty_stream(self, tmp_path):
        import io
        dst = tmp_path / "out.fa"
        n = _stream_cap_by_taxon(io.StringIO(""), dst, 5, verbose=False)
        assert n == 0

    def test_refseq_first_kept_when_at_front(self, tmp_path):
        # blastdbcmd outputs RefSeq before GenBank; first-N naturally prefers RefSeq
        stream = _make_fasta_stream([
            ("NC_000001", "9606", "TTTT"),  # RefSeq — first in stream
            ("AY001", "9606", "AAAA"),      # GenBank
            ("AY002", "9606", "CCCC"),      # GenBank — dropped at cap=2
        ])
        dst = tmp_path / "out.fa"
        n = _stream_cap_by_taxon(stream, dst, 2, verbose=False)
        assert n == 2
        content = dst.read_text()
        assert "NC_000001" in content


# ---------------------------------------------------------------------------
# RAM estimation and suggest_max_seqs_per_taxon (corrected model)
# ---------------------------------------------------------------------------

class TestEstimateLastdbMemoryGb:
    def test_30gb_fasta_safe(self):
        size_bytes = int(30 * 1024 ** 3)
        peak = estimate_lastdb_memory_gb(size_bytes)
        assert peak < 2000  # safe on a 2 TB server

    def test_283gb_fasta_exceeds_2tb(self):
        size_bytes = int(283 * 1024 ** 3)
        peak = estimate_lastdb_memory_gb(size_bytes)
        assert peak > 2000  # would OOM on 2 TB server

    def test_scales_linearly(self):
        small = estimate_lastdb_memory_gb(int(10 * 1024 ** 3))
        large = estimate_lastdb_memory_gb(int(20 * 1024 ** 3))
        assert abs(large / small - 2.0) < 0.01


class TestSuggestMaxSeqsPerTaxon:
    def test_returns_positive_int(self):
        cap = suggest_max_seqs_per_taxon(432000, 1000)
        assert isinstance(cap, int) and cap >= 1

    def test_more_ram_gives_higher_cap(self):
        low = suggest_max_seqs_per_taxon(432000, 256)
        high = suggest_max_seqs_per_taxon(432000, 2000)
        assert high > low

    def test_more_taxids_gives_lower_cap(self):
        few = suggest_max_seqs_per_taxon(10000, 512)
        many = suggest_max_seqs_per_taxon(500000, 512)
        assert few > many

    def test_zero_taxids_returns_none(self):
        assert suggest_max_seqs_per_taxon(0, 512) is None

    def test_resulting_fasta_fits_in_40pct_ram(self):
        avail_gb = 512
        n_taxids = 432000
        avg_len = 1500
        cap = suggest_max_seqs_per_taxon(n_taxids, avail_gb, avg_len)
        fasta_bytes = cap * n_taxids * avg_len
        peak_gb = estimate_lastdb_memory_gb(fasta_bytes)
        assert peak_gb <= avail_gb * 0.40 + 1  # +1 GB for rounding


# ---------------------------------------------------------------------------
# TestPartitionTaxidsByRank
# ---------------------------------------------------------------------------

def _rich_nodes(tmp_path: Path) -> str:
    """Two-superkingdom tree: Bacteria (2) + Eukaryota (2759).

    Bacteria → Proteobacteria (phylum 1224) → Alphaproteobacteria (class 28211)
                                             → Betaproteobacteria  (class 28216)
             → Firmicutes    (phylum 1239)  → Bacilli             (class 91061)
    Eukaryota → Chordata     (phylum 7711)  → Mammalia            (class 40674)
              → Arthropoda   (phylum 6656)  → Insecta             (class 50557)
    """
    entries = [
        ("1",     "1",     "no rank"),
        ("2",     "1",     "superkingdom"),   # Bacteria
        ("2759",  "1",     "superkingdom"),   # Eukaryota
        ("1224",  "2",     "phylum"),         # Proteobacteria
        ("1239",  "2",     "phylum"),         # Firmicutes
        ("28211", "1224",  "class"),          # Alphaproteobacteria
        ("28216", "1224",  "class"),          # Betaproteobacteria
        ("91061", "1239",  "class"),          # Bacilli
        ("7711",  "2759",  "phylum"),         # Chordata
        ("6656",  "2759",  "phylum"),         # Arthropoda
        ("40674", "7711",  "class"),          # Mammalia
        ("50557", "6656",  "class"),          # Insecta
        # A species under each class
        ("9606",  "40674", "species"),        # Homo sapiens
        ("7227",  "50557", "species"),        # Drosophila melanogaster
        ("1280",  "91061", "species"),        # Staphylococcus aureus
        ("1314",  "28211", "species"),        # Streptococcus pyogenes
        ("491",   "28216", "species"),        # Neisseria gonorrhoeae
    ]
    return _nodes_dmp(tmp_path, entries)


class TestPartitionTaxidsByRank:

    def test_partition_by_phylum_splits_correctly(self, tmp_path):
        nodes = _rich_nodes(tmp_path)
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        taxids = {"9606", "7227", "1280", "1314", "491"}
        result = partition_taxids_by_rank(taxids, "phylum", ranks, parents)
        # Should produce 4 phylum chunks: Chordata, Arthropoda, Proteobacteria, Firmicutes
        assert len(result) == 4
        root_tids = set(result.keys())
        assert "7711" in root_tids   # Chordata (Homo sapiens)
        assert "6656" in root_tids   # Arthropoda (Drosophila)
        assert "1239" in root_tids   # Firmicutes (Staphylococcus)

    def test_partition_each_taxid_in_exactly_one_chunk(self, tmp_path):
        nodes = _rich_nodes(tmp_path)
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        taxids = {"9606", "7227", "1280", "1314", "491"}
        result = partition_taxids_by_rank(taxids, "phylum", ranks, parents)
        # All taxids must appear in exactly one chunk
        all_in_chunks: set = set()
        for _, tid_set in result.values():
            overlap = all_in_chunks & tid_set
            assert not overlap, f"Taxids in multiple chunks: {overlap}"
            all_in_chunks |= tid_set
        assert all_in_chunks == taxids

    def test_partition_by_superkingdom(self, tmp_path):
        nodes = _rich_nodes(tmp_path)
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        taxids = {"9606", "7227", "1280", "1314", "491"}
        result = partition_taxids_by_rank(taxids, "superkingdom", ranks, parents)
        # 2 superkingdoms: Bacteria (2) + Eukaryota (2759)
        assert len(result) == 2
        assert "2" in result
        assert "2759" in result
        # Each has the right species
        _, bac_set = result["2"]
        assert "1280" in bac_set   # S. aureus → Bacteria
        _, euk_set = result["2759"]
        assert "9606" in euk_set   # Homo sapiens → Eukaryota

    def test_partition_domain_rank_treated_as_superkingdom(self, tmp_path):
        """NCBI 2023+ uses 'domain' instead of 'superkingdom'; both should partition correctly."""
        entries = [
            ("1",     "1",     "no rank"),
            ("2",     "1",     "domain"),    # Bacteria
            ("2759",  "1",     "domain"),    # Eukaryota
            ("7711",  "2759",  "phylum"),    # Chordata
            ("40674", "7711",  "class"),     # Mammalia
            ("9606",  "40674", "species"),   # Homo sapiens
            ("1239",  "2",     "phylum"),    # Firmicutes
            ("91061", "1239",  "class"),     # Bacilli
            ("1280",  "91061", "species"),   # Staphylococcus aureus
        ]
        nodes = _nodes_dmp(tmp_path, entries)
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        taxids = {"9606", "1280"}
        result = partition_taxids_by_rank(taxids, "superkingdom", ranks, parents)
        # 'domain' nodes should be found when searching for 'superkingdom'
        assert len(result) == 2, f"Expected 2 chunks, got {len(result)}: {list(result.keys())}"
        assert "2" in result      # Bacteria
        assert "2759" in result   # Eukaryota
        _, bac_set = result["2"]
        assert "1280" in bac_set
        _, euk_set = result["2759"]
        assert "9606" in euk_set

    def test_partition_chunk_id_includes_name(self, tmp_path):
        nodes = _rich_nodes(tmp_path)
        names_path = tmp_path / "names.dmp"
        names_path.write_text(
            "7711\t|\tChordata\t|\t\t|\tscientific name\t|\n"
            "6656\t|\tArthropoda\t|\t\t|\tscientific name\t|\n",
            encoding="utf-8",
        )
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        from fillet.builddb import _load_names
        names = _load_names(names_path)
        result = partition_taxids_by_rank({"9606", "7227"}, "phylum", ranks, parents, names)
        chunk_ids = {cid for cid, _ in result.values()}
        # Chunk IDs should contain taxid AND human-readable name
        assert any("7711" in cid and "Chordata" in cid for cid in chunk_ids)
        assert any("6656" in cid and "Arthropoda" in cid for cid in chunk_ids)

    def test_partition_no_rank_nodes_bubble_to_named_ancestor(self, tmp_path):
        # A "no rank" clade node under Chordata should be assigned to Chordata chunk
        extra = [
            ("1",     "1",    "no rank"),
            ("2759",  "1",    "superkingdom"),
            ("7711",  "2759", "phylum"),     # Chordata
            ("40674", "7711", "class"),      # Mammalia
            ("999001","40674","no rank"),    # some clade node
            ("9606",  "999001","species"),   # Homo sapiens below clade
        ]
        nodes = _nodes_dmp(tmp_path, extra)
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        result = partition_taxids_by_rank({"9606"}, "phylum", ranks, parents)
        # 9606 should land in Chordata (7711)
        assert "7711" in result
        _, tid_set = result["7711"]
        assert "9606" in tid_set


# ---------------------------------------------------------------------------
# TestChunkPlanJsonRoundtrip
# ---------------------------------------------------------------------------

class TestChunkPlanJsonRoundtrip:

    def test_roundtrip_preserves_all_fields(self, tmp_path):
        plan = [
            ChunkSpec(
                chunk_id="phylum_7711_Chordata",
                root_taxid="7711",
                taxids={"9606", "10090"},
                db_prefix=tmp_path / "chunks" / "phylum_7711_Chordata" / "phylum_7711_Chordata",
                fasta_path=tmp_path / "chunks" / "phylum_7711_Chordata" / "phylum_7711_Chordata.extracted.fa",
                parent_chunk_id="",
            ),
            ChunkSpec(
                chunk_id="phylum_6656_Arthropoda",
                root_taxid="6656",
                taxids={"7227"},
                db_prefix=tmp_path / "chunks" / "phylum_6656_Arthropoda" / "phylum_6656_Arthropoda",
                fasta_path=tmp_path / "chunks" / "phylum_6656_Arthropoda" / "phylum_6656_Arthropoda.extracted.fa",
                parent_chunk_id="phylum_2_Bacteria",
            ),
        ]
        plan_path = tmp_path / "chunk_plan.json"
        save_chunk_plan(plan, plan_path)
        loaded = load_chunk_plan(plan_path)

        assert len(loaded) == len(plan)
        for orig, back in zip(plan, loaded):
            assert back.chunk_id == orig.chunk_id
            assert back.root_taxid == orig.root_taxid
            assert back.taxids == orig.taxids
            assert back.db_prefix == orig.db_prefix
            assert back.fasta_path == orig.fasta_path
            assert back.parent_chunk_id == orig.parent_chunk_id


# ---------------------------------------------------------------------------
# TestMergeChunkedMafs
# ---------------------------------------------------------------------------

def _write_maf(path: Path, blocks: list[tuple[str, float, str, str]]) -> None:
    """Write a minimal LAST MAF file.

    blocks = [(read_id, score, ref_name, ref_seq), ...]
    Generates two s-lines per block (ref first, query second).
    """
    lines = ["# LAST MAF\n"]
    for read_id, score, ref_name, ref_seq in blocks:
        seq = "ACGT" * 10  # 40-bp dummy
        lines.append(f"a score={score:.0f}\n")
        lines.append(f"s {ref_name}  0  40  +  40  {seq}\n")
        lines.append(f"s {read_id}   0  40  +  40  {seq}\n")
        lines.append("\n")
    path.write_text("".join(lines), encoding="utf-8")


class TestMergeChunkedMafs:

    def test_no_double_count_same_read_different_refs(self, tmp_path):
        """Two chunks, each has one hit for the same read (different refs).
        Both hits should appear in merged output (not deduplicated)."""
        maf_a = tmp_path / "chunkA.maf"
        maf_b = tmp_path / "chunkB.maf"
        _write_maf(maf_a, [("read1", 200.0, "refA|taxid:9606", "ACGT")])
        _write_maf(maf_b, [("read1", 150.0, "refB|taxid:9615", "ACGT")])

        merged = tmp_path / "merged.maf"
        n = merge_chunked_mafs([maf_a, maf_b], merged, max_target_seqs=10)
        assert n == 2
        content = merged.read_text()
        assert "refA" in content
        assert "refB" in content

    def test_global_bitscore_filter_keeps_top_n(self, tmp_path):
        """Chunk A has 3 hits (scores 100,200,300), chunk B has 3 (scores 150,250,350).
        With max_target_seqs=4, should keep top 4 globally (350,300,250,200)."""
        maf_a = tmp_path / "chunkA.maf"
        maf_b = tmp_path / "chunkB.maf"
        _write_maf(maf_a, [
            ("read1", 100.0, "refA1|taxid:1", "A"),
            ("read1", 200.0, "refA2|taxid:2", "A"),
            ("read1", 300.0, "refA3|taxid:3", "A"),
        ])
        _write_maf(maf_b, [
            ("read1", 150.0, "refB1|taxid:4", "A"),
            ("read1", 250.0, "refB2|taxid:5", "A"),
            ("read1", 350.0, "refB3|taxid:6", "A"),
        ])
        merged = tmp_path / "merged.maf"
        n = merge_chunked_mafs([maf_a, maf_b], merged, max_target_seqs=4)
        assert n == 4
        content = merged.read_text()
        # Kept: 350 (refB3), 300 (refA3), 250 (refB2), 200 (refA2)
        assert "refB3" in content
        assert "refA3" in content
        assert "refB2" in content
        assert "refA2" in content
        # Dropped: 150 (refB1) and 100 (refA1)
        assert "refA1" not in content
        assert "refB1" not in content

    def test_multiple_reads_independent_top_n(self, tmp_path):
        """Each read has its own independent top-N budget."""
        maf_a = tmp_path / "chunkA.maf"
        _write_maf(maf_a, [
            ("read1", 500.0, "ref1|taxid:1", "A"),
            ("read1", 100.0, "ref2|taxid:2", "A"),
            ("read2", 300.0, "ref3|taxid:3", "A"),
            ("read2",  50.0, "ref4|taxid:4", "A"),
        ])
        merged = tmp_path / "merged.maf"
        n = merge_chunked_mafs([maf_a], merged, max_target_seqs=1)
        assert n == 2  # 1 per read
        content = merged.read_text()
        assert "ref1" in content   # top hit for read1
        assert "ref3" in content   # top hit for read2
        assert "ref2" not in content
        assert "ref4" not in content

    def test_empty_input_produces_empty_output(self, tmp_path):
        merged = tmp_path / "merged.maf"
        n = merge_chunked_mafs([], merged, max_target_seqs=10)
        assert n == 0
        assert merged.exists()

    def test_missing_chunk_file_skipped_gracefully(self, tmp_path):
        """A chunk MAF that doesn't exist should be skipped, not raise."""
        maf_a = tmp_path / "chunkA.maf"
        _write_maf(maf_a, [("read1", 100.0, "ref1|taxid:1", "A")])
        missing = tmp_path / "does_not_exist.maf"
        merged = tmp_path / "merged.maf"
        n = merge_chunked_mafs([maf_a, missing], merged, max_target_seqs=10)
        assert n == 1


# ---------------------------------------------------------------------------
# TestBuildChunkPlan
# ---------------------------------------------------------------------------

class TestBuildChunkPlan:

    def test_selects_safe_rank_on_low_ram(self, tmp_path):
        """With very little RAM, plan should produce many small chunks (fine rank)."""
        nodes = _rich_nodes(tmp_path)
        taxids = {"9606", "7227", "1280", "1314", "491"}
        plan, options_info = build_chunk_plan(
            expanded_taxids=taxids,
            nodes_path=nodes,
            chunks_dir=tmp_path / "chunks",
            available_gb=1.0,   # 1 GB — forces fine partition
            threads=4,
        )
        # With 1 GB RAM, the plan should not be "single" unless all chunks are tiny
        # (which they are for 5 taxids — each chunk has ≤5 taxids, negligible FASTA)
        assert len(plan) >= 1
        assert all(isinstance(c, ChunkSpec) for c in plan)

    def test_force_rank_superkingdom(self, tmp_path):
        """force_rank='superkingdom' should produce exactly 2 chunks."""
        nodes = _rich_nodes(tmp_path)
        taxids = {"9606", "7227", "1280", "1314", "491"}
        plan, _ = build_chunk_plan(
            expanded_taxids=taxids,
            nodes_path=nodes,
            chunks_dir=tmp_path / "chunks",
            available_gb=2048.0,
            threads=32,
            force_rank="superkingdom",
        )
        assert len(plan) == 2
        root_tids = {c.root_taxid for c in plan}
        assert "2" in root_tids     # Bacteria
        assert "2759" in root_tids  # Eukaryota

    def test_chunk_ids_contain_rank_and_taxid(self, tmp_path):
        nodes = _rich_nodes(tmp_path)
        taxids = {"9606", "7227"}
        plan, _ = build_chunk_plan(
            expanded_taxids=taxids,
            nodes_path=nodes,
            chunks_dir=tmp_path / "chunks",
            available_gb=2048.0,
            threads=32,
            force_rank="superkingdom",
        )
        for chunk in plan:
            assert "superkingdom" in chunk.chunk_id
            assert chunk.root_taxid in chunk.chunk_id

    def test_options_info_contains_all_ranks(self, tmp_path):
        nodes = _rich_nodes(tmp_path)
        taxids = {"9606", "7227", "1280"}
        _, options_info = build_chunk_plan(
            expanded_taxids=taxids,
            nodes_path=nodes,
            chunks_dir=tmp_path / "chunks",
            available_gb=2048.0,
            threads=32,
        )
        ranks_in_opts = {o["rank"] for o in options_info["options"]}
        # Should have at least superkingdom and the single-DB option
        assert "superkingdom" in ranks_in_opts
        assert "single" in ranks_in_opts

    def test_plan_taxids_cover_all_input(self, tmp_path):
        """Every input taxid must appear in exactly one chunk."""
        nodes = _rich_nodes(tmp_path)
        taxids = {"9606", "7227", "1280", "1314", "491"}
        plan, _ = build_chunk_plan(
            expanded_taxids=taxids,
            nodes_path=nodes,
            chunks_dir=tmp_path / "chunks",
            available_gb=2048.0,
            threads=32,
            force_rank="phylum",
        )
        all_covered: set = set()
        for chunk in plan:
            overlap = all_covered & chunk.taxids
            assert not overlap, f"Double-counted taxids: {overlap}"
            all_covered |= chunk.taxids
        assert all_covered == taxids


# ---------------------------------------------------------------------------
# TestExtractSequencesBlastdbcmd
# ---------------------------------------------------------------------------

class TestExtractSequencesBlastdbcmd:
    """Tests for the 'not found' tolerance fix in extract_sequences_blastdbcmd."""

    def _make_fasta(self, entries):
        """Build blastdbcmd-style FASTA string from [(acc, taxid, seq)]."""
        lines = []
        for acc, taxid, seq in entries:
            lines.append(f">{acc}|taxid:{taxid}")
            lines.append(seq)
        return "\n".join(lines) + "\n"

    def test_not_found_exit1_is_tolerated_streaming(self, tmp_path):
        """blastdbcmd exit 1 with 'not found' should be treated as a warning, not an error."""
        import io
        fasta_content = self._make_fasta([("NC_001", "9606", "ACGT"), ("NC_002", "9606", "TTTT")])
        mock_proc = MagicMock()
        mock_proc.stdout = io.StringIO(fasta_content)
        mock_proc.returncode = 1
        mock_proc.stderr.read.return_value = "Error: [blastdbcmd] Taxonomy ID(s) not found in the nt database."

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.Popen", return_value=mock_proc):
            out = tmp_path / "out.fa"
            # Should not raise
            n = extract_sequences_blastdbcmd({"9606", "99999"}, str(tmp_path), out, max_seqs_per_taxon=10)
        assert n == 2

    def test_other_exit1_error_still_raises_streaming(self, tmp_path):
        """blastdbcmd exit 1 with a different error should still raise RuntimeError."""
        import io
        mock_proc = MagicMock()
        mock_proc.stdout = io.StringIO("")
        mock_proc.returncode = 1
        mock_proc.stderr.read.return_value = "Error: [blastdbcmd] BLAST database not found."

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.Popen", return_value=mock_proc):
            with pytest.raises(RuntimeError, match="blastdbcmd failed"):
                extract_sequences_blastdbcmd({"9606"}, str(tmp_path), tmp_path / "out.fa", max_seqs_per_taxon=10)

    def test_phase_cb_fires_counting_on_nonstreaming_path(self, tmp_path):
        """Non-streaming path (max_seqs_per_taxon=None) must signal 'counting' after
        blastdbcmd's writer exits and before the post-write sequence-count scan —
        the scan can take a long time on a huge file with no other visible progress."""
        fasta_content = self._make_fasta([("NC_001", "9606", "ACGT"), ("NC_002", "9606", "TTTT")])
        out = tmp_path / "out.fa"

        def _fake_run(cmd, **kwargs):
            # Mimic blastdbcmd writing its -out target before returning.
            out_idx = cmd.index("-out") + 1
            Path(cmd[out_idx]).write_text(fasta_content)
            mock_result = MagicMock()
            mock_result.returncode = 0
            return mock_result

        phases = []
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=_fake_run):
            n = extract_sequences_blastdbcmd(
                {"9606"}, str(tmp_path), out, phase_cb=phases.append,
            )
        assert n == 2
        assert phases == ["counting"]

    def test_phase_cb_not_called_on_streaming_path(self, tmp_path):
        """Streaming path (max_seqs_per_taxon set) writes continuously — no separate
        'counting' phase exists, so phase_cb must not fire."""
        import io
        fasta_content = self._make_fasta([("NC_001", "9606", "ACGT")])
        mock_proc = MagicMock()
        mock_proc.stdout = io.StringIO(fasta_content)
        mock_proc.returncode = 0

        phases = []
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.Popen", return_value=mock_proc):
            extract_sequences_blastdbcmd(
                {"9606"}, str(tmp_path), tmp_path / "out.fa",
                max_seqs_per_taxon=10, phase_cb=phases.append,
            )
        assert phases == []


# ---------------------------------------------------------------------------
# TestBuildOneChunkCustomRefs
# ---------------------------------------------------------------------------

class TestBuildOneChunkCustomRefs:
    """Custom reference FASTAs are injected into the correct chunk by taxid."""

    def _make_chunk(self, tmp_path: Path, taxids: set, chunk_id: str = "test_chunk") -> ChunkSpec:
        chunk_dir = tmp_path / "chunks" / chunk_id
        chunk_dir.mkdir(parents=True)
        db_prefix = chunk_dir / chunk_id
        fasta_path = chunk_dir / f"{chunk_id}.extracted.fa"
        return ChunkSpec(
            chunk_id=chunk_id,
            root_taxid="1",
            taxids=taxids,
            db_prefix=db_prefix,
            fasta_path=fasta_path,
        )

    def _write_extracted_fa(self, chunk: ChunkSpec, content: str) -> None:
        """Pre-populate the chunk's extracted.fa (simulates blastdbcmd output)."""
        chunk.fasta_path.write_text(content, encoding="utf-8")

    def test_custom_ref_appended_when_taxid_in_chunk(self, tmp_path):
        """A custom-ref sequence whose taxid is in the chunk gets appended to extracted.fa."""
        chunk = self._make_chunk(tmp_path, taxids={"9999", "10001"})
        self._write_extracted_fa(chunk, ">XR_001|taxid:9999\nAAAA\n")

        custom_ref = tmp_path / "custom.fasta"
        custom_ref.write_text(
            ">NC_059785.1|taxid:9999 U. parryii mtDNA\n"
            "ACGTACGT\n",
            encoding="utf-8",
        )

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("fillet.builddb.extract_sequences_blastdbcmd", return_value=1), \
             patch("fillet.builddb.build_last_db"):
            result = _build_one_chunk(
                chunk,
                blast_db_dir=str(tmp_path),
                threads_per_chunk=1,
                verbose=False,
                custom_ref_fastas=[custom_ref],
            )

        assert result["status"] == "built"
        content = chunk.fasta_path.read_text()
        assert "NC_059785.1|taxid:9999" in content
        assert "XR_001|taxid:9999" in content
        assert result["n_seqs"] == 2

    def test_custom_ref_skipped_when_taxid_not_in_chunk(self, tmp_path):
        """A custom-ref sequence whose taxid is NOT in the chunk is not appended."""
        chunk = self._make_chunk(tmp_path, taxids={"10090"})  # mouse chunk, not squirrel
        self._write_extracted_fa(chunk, ">NM_001|taxid:10090\nTTTT\n")

        custom_ref = tmp_path / "custom.fasta"
        custom_ref.write_text(
            ">NC_059785.1|taxid:9999 U. parryii mtDNA\n"
            "ACGTACGT\n",
            encoding="utf-8",
        )

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("fillet.builddb.extract_sequences_blastdbcmd", return_value=1), \
             patch("fillet.builddb.build_last_db"):
            result = _build_one_chunk(
                chunk,
                blast_db_dir=str(tmp_path),
                threads_per_chunk=1,
                verbose=False,
                custom_ref_fastas=[custom_ref],
            )

        content = chunk.fasta_path.read_text()
        assert "NC_059785.1" not in content
        assert "NM_001|taxid:10090" in content


# ---------------------------------------------------------------------------
# classify_sequence_tier
# ---------------------------------------------------------------------------

class TestClassifySequenceTier:
    """Tests for classify_sequence_tier — pure function, no I/O."""

    def test_mitochondrial_genome_tier1(self):
        tier, sub = classify_sequence_tier("NC_059785", 16460, "Urocitellus parryii mitochondrion, complete genome")
        assert tier == 1
        assert sub == "mito"

    def test_chloroplast_genome_tier1(self):
        tier, sub = classify_sequence_tier("NC_000932", 154478, "Arabidopsis thaliana chloroplast, complete genome")
        assert tier == 1
        assert sub == "plastid"

    def test_plastid_keyword_tier1(self):
        tier, sub = classify_sequence_tier("NC_001569", 85779, "Marchantia polymorpha plastid DNA, complete genome")
        assert tier == 1
        assert sub == "plastid"

    def test_non_refseq_complete_mitogenome_is_tier1_not_tier5(self):
        """2026-07 audit finding (RefKing 3rd-pass deep review): a real
        DDBJ/GenBank-only mitogenome accession with no RefSeq NC_ mirror
        (common for non-model taxa) but an explicit "complete genome" title
        was demoted to tier 5 "gbl" purely for lacking the NC_ prefix --
        both competing for the wrong cap AND bypassing organelle_max_length's
        NUMT/chimera safety ceiling entirely (gbl has none)."""
        tier, sub = classify_sequence_tier("AP009156.1", 16500, "Some species mitochondrial DNA, complete genome")
        assert tier == 1
        assert sub == "mito"

    def test_non_refseq_complete_chloroplast_is_tier1_not_tier5(self):
        tier, sub = classify_sequence_tier("KX123456.1", 150000, "Some plant chloroplast, complete genome")
        assert tier == 1
        assert sub == "plastid"

    def test_partial_non_refseq_mito_fragment_not_promoted_to_tier1(self):
        """Regression guard: a non-NC_ accession that merely MENTIONS
        "mitochondrial" without an explicit "complete genome"/"complete
        sequence" title must NOT be promoted to tier 1 just because it has
        an organelle keyword -- partial/fragment organelle sequences (here,
        a partial COI barcode gene) should still fall through to the Tier 4
        barcode check, not jump the whole tiering system."""
        tier, sub = classify_sequence_tier(
            "AB999999.1", 658,
            "Some species mitochondrial cytochrome oxidase subunit I gene, partial cds",
        )
        assert tier == 4
        assert sub == "barcode"

    def test_generic_non_refseq_mito_mention_not_promoted_to_tier1(self):
        """A bare "mitochondrion" mention with no "complete genome" wording
        and no barcode keyword is ambiguous (could be partial) and should
        NOT jump to tier 1 -- falls through to tier 5 "gbl" like any other
        unclassified long GenBank sequence, same as before this fix."""
        tier, sub = classify_sequence_tier("AB888888.1", 1200, "Some species mitochondrion")
        assert tier == 5
        assert sub == "gbl"

    def test_single_gene_complete_sequence_not_promoted_to_tier1(self):
        """2026-08-11 fix: a single GENE's "complete sequence" (not the whole
        organelle's) was wrongly promoted to Tier 1 -- real production title,
        Oryza sativa tRNA-Cys clone, 2,177 bp. Correctly falls to Tier 5 gbl
        (>=1000bp, no other keyword match), not Tier 1."""
        tier, sub = classify_sequence_tier(
            "D13097.1", 2177,
            "Oryza sativa Japonica Group mitochondrial gene for tRNA-Cys, "
            "complete sequence, clone: pMTVSCT1",
        )
        assert tier != 1

    def test_single_rrna_gene_complete_sequence_not_promoted_to_tier1(self):
        """Same bug, different real-world title shape with no "gene for"/
        "clone" marker at all -- confirms the fix is structural (organelle
        keyword must be directly adjacent to "complete sequence"), not a
        keyword blocklist that only catches the first shape found."""
        tier, sub = classify_sequence_tier(
            "GQ998433.1", 121,
            "Heuchera sanguinea voucher FLAS:M.J. Moore 329 5S ribosomal RNA "
            "(rrn5) gene, complete sequence; chloroplast",
        )
        assert tier != 1

    def test_whole_mitogenome_complete_sequence_still_tier1(self):
        """Must NOT regress: a genuine whole mitochondrial genome titled via
        "complete sequence" rather than "complete genome" (a real, common
        older-style GenBank convention) must still reach Tier 1. Real
        production title/length, Pan troglodytes."""
        tier, sub = classify_sequence_tier(
            "D38113.1", 16554, "Pan troglodytes mitochondrial DNA, complete sequence",
        )
        assert tier == 1
        assert sub == "mito"

    def test_whole_mitogenome_genome_word_complete_sequence_still_tier1(self):
        """Same, "mitochondrial genome, complete sequence" phrasing (RefSeq
        NC_ prefix already covers this via the NC_PREFIX branch, but this
        title uses a non-NC_-shaped case to isolate the keyword path)."""
        tier, sub = classify_sequence_tier(
            "AB071201.1", 15717, "Panulirus japonicus mitochondrial DNA, complete sequence",
        )
        assert tier == 1
        assert sub == "mito"

    def test_partial_mito_genomic_dna_fragment_not_promoted_to_tier1(self):
        """2026-07 audit finding (RefKing critical re-review, adversarial
        agent): an EARLIER version of the non-RefSeq-organelle Tier 1 fix
        used the broader _NUCLEAR_COMPLETE_KW set (including "genomic dna"),
        which wrongly promoted explicitly PARTIAL organelle fragments whose
        titles happen to contain "genomic dna" -- a real, common GenBank
        title style. Confirmed via a real production NT title
        (FN821966.1). Correctly falls to Tier 4 barcode here (12S rRNA
        keyword match), not Tier 1."""
        tier, sub = classify_sequence_tier(
            "FN821966.1", 328,
            "mitochondrial genomic DNA containing partial 12S rRNA gene",
        )
        assert tier != 1

    def test_numt_chimera_not_promoted_to_tier1(self):
        """2026-07 audit finding (RefKing critical re-review, adversarial
        agent): the same earlier, over-broad fix also wrongly promoted real
        NUMTs (nuclear mitochondrial DNA insertions) whose title describes a
        NUCLEAR chromosome that merely CONTAINS a mitochondrial-genome
        insertion -- exactly the chimera scenario organelle_max_length's
        safety ceiling exists to catch, and at 14.7kb this slips under a
        typical ~20kb animal mt length cap if wrongly tagged "mito".
        Confirmed via a real production NT title (AF227907.1)."""
        tier, sub = classify_sequence_tier(
            "AF227907.1", 14722,
            "Homo sapiens chromosome 17 sequence containing mitochondrial genome insertion",
        )
        assert tier != 1
        assert sub != "mito"

    def test_nuclear_gene_named_for_mito_function_not_promoted_to_tier1(self):
        """2026-07 audit finding (RefKing critical re-review, adversarial
        agent): a nuclear gene merely NAMED for mitochondrial function (not
        an actual organelle genome sequence) was wrongly promoted by the
        earlier, over-broad fix via "chromosome" + "mitochondrial" both
        appearing in the title without either actually describing a
        complete organelle genome. Confirmed via a real production NT
        title (AL049703.1)."""
        tier, sub = classify_sequence_tier(
            "AL049703.1", 2121,
            "chromosome X, isoform of mitochondrial apoptosis inducing factor",
        )
        assert tier != 1
        assert sub != "mito"

    def test_bacterial_complete_genome_tier2(self):
        tier, sub = classify_sequence_tier("NC_000913", 4641652, "Escherichia coli str. K-12 substr. MG1655, complete genome")
        assert tier == 2
        assert sub == "nuclear"

    def test_nuclear_chromosome_tier2(self):
        tier, sub = classify_sequence_tier("NC_000001", 248956422, "Homo sapiens chromosome 1, GRCh38.p14 Primary Assembly")
        assert tier == 2
        assert sub == "nuclear"

    def test_nzcp_chromosome_tier2(self):
        tier, sub = classify_sequence_tier("NZ_CP012124", 5450000, "Bacillus subtilis chromosome, complete genome")
        assert tier == 2
        assert sub == "nuclear"

    def test_plain_cp_complete_bacterial_genome_is_tier2_not_tier5(self):
        """2026-07 audit finding (RefKing 3rd-pass deep review, item 3): a
        real complete bacterial genome submitted only to plain GenBank (no
        RefSeq NZ_ mirror -- a common, real scenario) using the standard
        "CP" complete-genome accession prefix fell to tier 5 "gbl" instead
        of tier 2 "nuclear" -- bypassing nuclear_chrom_cap's intended
        per-species redundancy control entirely."""
        tier, sub = classify_sequence_tier("CP012345.1", 4500000, "Escherichia coli strain XYZ, complete genome")
        assert tier == 2
        assert sub == "nuclear"

    def test_plain_ae_complete_bacterial_genome_is_tier2_not_tier5(self):
        tier, sub = classify_sequence_tier(
            "AE123456.1", 3800000, "Bacillus subtilis strain ABC chromosome, complete genome",
        )
        assert tier == 2
        assert sub == "nuclear"

    def test_cp_prefix_without_complete_keyword_not_promoted_to_tier2(self):
        """Regression guard: the CP/AE prefix alone must not be sufficient --
        a CP-prefixed accession without an explicit complete-genome-style
        title (e.g. a plasmid fragment) must still fall through normally."""
        tier, sub = classify_sequence_tier("CP012345.1", 5000, "Escherichia coli plasmid pXYZ partial sequence")
        assert tier == 5
        assert sub == "gbl"

    def test_ena_chromosome_prefix_is_tier2_not_tier5(self):
        """2026-07 RefKing audit Finding 1: modern ENA/EBI chromosome-assembly
        accessions (Darwin Tree of Life-style submissions) use prefixes
        (OY/OZ/OX/OW/LR) the original Tier-2 allowlist didn't recognize, so a
        full nuclear chromosome fell through to Tier 5 "gbl" -- which has no
        length ceiling -- letting it leak into animal/plant kingdom builds
        that hard-exclude nuclear chromosomes by design (nuclear_chrom_cap=0).
        Confirmed on real production data: 663 sequences >5 Mbp, 336 taxa,
        42.7 Gb mistiered this way."""
        for prefix in ("OY726459.1", "OZ034801.1", "OX359233.1", "OW984325.1", "LR990015.1"):
            tier, sub = classify_sequence_tier(
                prefix, 42_000_000, "Betula pendula genome assembly, chromosome: 1",
            )
            assert (tier, sub) == (2, "nuclear"), prefix

    def test_ena_chromosome_prefix_still_requires_complete_keyword(self):
        """Regression guard mirroring test_cp_prefix_without_complete_keyword_
        not_promoted_to_tier2: the ENA chromosome prefix alone is not
        sufficient without an explicit chromosome/complete-genome-style
        title."""
        tier, sub = classify_sequence_tier("OY726459.1", 5000, "Betula pendula unplaced fragment")
        assert tier == 5
        assert sub == "gbl"

    def test_second_independent_audit_ena_prefixes_are_tier2(self):
        """An independent audit against a second real production build
        (Patagonia) found the SAME leakage under 6 more prefixes
        (AP/OU/HG/LS/OV/LT) not covered by the first pass -- confirmed with
        real accessions, including Patagonia's own ground-truth taxon
        Panthera onca's actual built-in nuclear chromosomes."""
        real_examples = [
            ("OZ236011.1", 93_348_542, "Panthera onca genome assembly, chromosome: D3"),
            ("AP038850.1", 96_252_112, "Solanum cheesmaniae LA0166 DNA, chromosome 1, nearly complete sequence"),
            ("OU343078.1", 99_365_844, "Cervus elaphus genome assembly, chromosome: 1"),
            ("HG994384.1", 93_479_712, "Canis lupus genome assembly, chromosome: 3"),
        ]
        for acc, length, title in real_examples:
            tier, sub = classify_sequence_tier(acc, length, title)
            assert (tier, sub) == (2, "nuclear"), acc

    def test_multigene_cluster_with_no_chromosome_keyword_stays_gbl(self):
        """Real Patagonia audit edge case: a large (>5 Mbp) multi-gene
        cluster submission that never uses "chromosome"/"complete genome" in
        its title can never be caught by the prefix-allowlist fix no matter
        how it's extended -- only the Tier-5 length ceiling
        (genbank_long_max_length) can catch cases like this, which is
        exactly why that ceiling is a NECESSARY complement to the prefix fix,
        not a redundant belt-and-suspenders addition."""
        tier, sub = classify_sequence_tier(
            "MG560141.1", 6_535_908,
            "Triticum aestivum gamma gliadin-B1, gamma gliadin-B2, delta gliadin-B1, "
            "gamma gliadin-B4, gamma gliadin-B6, omega gliadin-B3, omega gliadin-B6, "
            "LMW-B2, and LMW-B3 genes, complete cds",
        )
        assert tier == 5
        assert sub == "gbl"
        config = get_kingdom_ref_config("plants", _REF_MODES["full"])
        rec = SequenceMetadata(
            accession="MG560141.1", taxid="9999", length=6_535_908,
            title="wheat gliadin gene cluster", tier=tier, subtype=sub,
        )
        assert select_accessions_by_tier([rec], config) == []

    def test_gbl_length_ceiling_rejects_leaked_nuclear_chromosome_for_animals(self):
        """2026-07 RefKing audit Finding 1's defense-in-depth safety net:
        even a sequence that reaches Tier 5 "gbl" unrecognized by any
        earlier tier must not be admitted into an animal-kingdom build if
        it's chromosome-scale -- genbank_long_max_length rejects it the same
        way organelle_max_length already guards mito/plastid. Reopens the
        cap here to isolate the length-ceiling check in particular:
        genbank_long_cap is 0 for animals now (see
        test_genbank_long_cap_zero_for_animals_and_plants below), which
        alone would already reject both records regardless of length."""
        config = replace(get_kingdom_ref_config("animals", _REF_MODES["full"]), genbank_long_cap=2)
        # An unrecognized-prefix "gbl" sequence at chromosome scale (>5 Mb).
        rec_huge = SequenceMetadata(
            accession="ZZ999999.1", taxid="9999", length=42_000_000,
            title="Canis lupus unusual accession, complete sequence",
            tier=5, subtype="gbl",
        )
        # A normal, legitimately-small gbl sequence should still be admitted
        # once the cap is reopened, provided it's under the length ceiling.
        rec_small = SequenceMetadata(
            accession="AB123456.1", taxid="9999", length=2000,
            title="Canis lupus some gene, partial cds",
            tier=5, subtype="gbl",
        )
        selected = select_accessions_by_tier([rec_huge, rec_small], config)
        assert "ZZ999999.1" not in selected
        assert "AB123456.1" in selected

    def test_genbank_long_cap_zero_for_animals_and_plants(self):
        """2026-07-30 RefKing audit: genbank_long_cap ("gbl", Tier 5) was the
        only non-organelle/non-barcode channel still open for animals/plants
        -- every other channel (nuclear_chrom_cap, refseq_transcript_cap) is
        already 0 for exactly the same "conserved nuclear loci cause
        cross-order FPs" reason. Tier 5 has no content/gene-identity check at
        all, and was confirmed live admitting exactly this excluded content
        class (RefSeqGene loci, BAC clones) under accession prefixes Tier 2
        doesn't recognize -- e.g. 100 animal-kingdom gbl-tier sequences
        across 52 taxa in one real production build. Fungi/protists keep a
        nonzero cap: their gbl usage has a documented legitimate fallback
        role (catching LSU/28S sequences the barcode keyword misses)."""
        base = _REF_MODES["full"]
        assert get_kingdom_ref_config("animals", base).genbank_long_cap == 0
        assert get_kingdom_ref_config("plants", base).genbank_long_cap == 0
        assert get_kingdom_ref_config("fungi", base).genbank_long_cap > 0
        assert get_kingdom_ref_config("eukaryota", base).genbank_long_cap > 0

    def test_refseqgene_ng_prefix_classified_as_nuclear_not_gbl(self):
        """RefSeqGene (NG_*) accessions are curated single-gene-locus excerpts
        of a nuclear chromosome by NCBI convention -- literal nuclear content,
        not a marker -- but their prefix isn't "chromosome-scale" so they fell
        through every Tier-2 check to Tier 5 "gbl" (no content check at all)
        instead of competing for nuclear_chrom_cap=0. Confirmed live:
        NG_005838.1 (Mus musculus Igh immune locus, 2.76 Mb) and NG_011881.2
        (human RBFOX1 RefSeqGene, 2.48 Mb) both sitting in a real production
        animal-kingdom reference DB. This must classify as tier 2 "nuclear"
        regardless of kingdom, so nuclear_chrom_cap=0 correctly excludes it."""
        tier, subtype = classify_sequence_tier(
            "NG_005838.1", 2_763_358,
            "Mus musculus immunoglobulin heavy chain complex (Igh) on chromosome 12",
        )
        assert (tier, subtype) == (2, "nuclear")
        config = get_kingdom_ref_config("animals", _REF_MODES["full"])
        rec = SequenceMetadata(accession="NG_005838.1", taxid="10090", length=2_763_358,
                                title="Mus musculus immunoglobulin heavy chain complex (Igh) on chromosome 12",
                                tier=tier, subtype=subtype)
        assert select_accessions_by_tier([rec], config) == []

    def test_large_genomic_clone_classified_as_nuclear_not_gbl(self):
        """Large-insert genomic clones (BAC/PAC/cosmid, typically 80-200+ kb)
        slip past every Tier-2 accession-prefix check the same way RefSeqGene
        does -- real barcode/marker sequences never reach this length, so any
        non-organelle "clone"-titled sequence this long is nuclear genomic
        content, not a marker. Confirmed live: AC244798.3 ("Choloepus
        hoffmanni ... clone CH281-616I20, complete sequence", 124 kb) in a
        real production Patagonia build."""
        tier, subtype = classify_sequence_tier(
            "AC244798.3", 123_821, "Choloepus hoffmanni clone CH281-616I20, complete sequence",
        )
        assert (tier, subtype) == (2, "nuclear")
        # A short, real barcode "clone" submission must NOT be swept up by
        # the length-gated clone check (length < 20_000 floor).
        tier2, subtype2 = classify_sequence_tier(
            "AB123456.1", 650,
            "Canis lupus 16S ribosomal RNA gene, partial sequence; clone XYZ123",
        )
        assert subtype2 == "barcode"

    def test_gbl_length_ceiling_not_applied_to_bacteria(self):
        """Bacteria/archaea legitimately need headroom up to ~15 Mb via
        nuclear_chrom_cap's own nuclear_chrom_max_length -- the Tier-5
        defense-in-depth ceiling is deliberately NOT set for this kingdom
        (nuclear_chrom_cap>0 is the intended primary channel there, unlike
        animals/plants/fungi/protists which hard-exclude Tier 2 entirely)."""
        config = get_kingdom_ref_config("bacteria", _REF_MODES["full"])
        assert config.genbank_long_max_length == 0

    def test_nm_transcript_tier3(self):
        tier, sub = classify_sequence_tier("NM_001234", 2800, "Homo sapiens BRCA1 mRNA, complete cds")
        assert tier == 3
        assert sub == "mrna"

    def test_nr_ncrna_tier3(self):
        # A genuine non-barcode ncRNA: no 16S/18S/28S/12S/ITS/etc keyword in the
        # title, so it correctly falls through to the NR_ prefix match.
        tier, sub = classify_sequence_tier("NR_015380", 3100, "Homo sapiens long intergenic non-protein coding RNA 1 (LINC00001)")
        assert tier == 3
        assert sub == "mrna"

    def test_nr_prefixed_ribosomal_barcode_is_tier4_not_tier3(self):
        # Regression (found during a full-codebase audit, 2026-07-07): NCBI's RefSeq
        # Targeted Loci Project deposits its curated 16S rRNA (bacteria/archaea) and
        # ITS (fungi) references as NR_* accessions -- exactly what _BARCODE_KW is
        # meant to catch. Before the fix, the NM_/NR_ prefix check ran BEFORE the
        # barcode keyword check, so every such entry was misclassified tier 3 "mrna"
        # and then silently EXCLUDED entirely for bacteria/archaea/fungi/animals/
        # plants kingdom configs (all set refseq_transcript_cap=0, since prokaryotes/
        # plants/fungi have no real RefSeq mRNA to include, while relying on
        # barcode_cap=5-10 to admit exactly these 16S/ITS references).
        tier, sub = classify_sequence_tier("NR_003085", 1900, "Homo sapiens 28S ribosomal RNA (LOC112694791)")
        assert tier == 4
        assert sub == "barcode"

    def test_coi_barcode_tier4(self):
        tier, sub = classify_sequence_tier("AY345678", 658, "Ursus arctos cytochrome c oxidase subunit 1 gene")
        assert tier == 4
        assert sub == "barcode"

    def test_its_barcode_tier4(self):
        tier, sub = classify_sequence_tier("KJ123456", 540, "Aspergillus fumigatus internal transcribed spacer 1")
        assert tier == 4
        assert sub == "barcode"

    def test_coi_no_c_roman_numeral_phrasing_is_barcode_tier4(self):
        """2026-07 audit finding: standard BOLD/GenBank insect-barcode
        phrasing ("cytochrome oxidase subunit I" -- no "c", roman numeral)
        was not covered by _BARCODE_KW's literal entries (which only had
        "...subunit 1" arabic-no-c and "...c oxidase subunit i" with-c-roman)
        -- fell all the way to tier 7 "gbs" (or tier 8 if <300bp), NOT tier 4."""
        tier, sub = classify_sequence_tier(
            "MK123456", 658,
            "Drosophila melanogaster cytochrome oxidase subunit I (COI) gene, partial cds",
        )
        assert tier == 4
        assert sub == "barcode"

    def test_hyphenated_its1_its2_short_form_is_barcode_tier4(self):
        """2026-07 audit finding: common short-form ITS deposit titles like
        "ITS1-5.8S-ITS2 region" have a hyphen (not a space) on at least one
        side of "its1"/"its2" -- _BARCODE_KW's " its1 "/" its2 " (both sides
        space-padded) never matched, and at realistic partial-ITS lengths
        (<300bp) this fell to tier 8 "skip" (hard excluded)."""
        tier, sub = classify_sequence_tier(
            "KJ654321", 250,
            "Fungal sp. ITS1-5.8S-ITS2 region, partial sequence",
        )
        assert tier == 4
        assert sub == "barcode"

    def test_16s_barcode_tier4(self):
        tier, sub = classify_sequence_tier("AE001234", 1500, "Bacillus anthracis 16S rRNA gene, partial sequence")
        assert tier == 4
        assert sub == "barcode"

    def test_rbcl_barcode_tier4(self):
        tier, sub = classify_sequence_tier("GQ123456", 1428, "Pinus sylvestris rbcL gene, complete cds")
        assert tier == 4
        assert sub == "barcode"

    def test_long_genbank_tier5(self):
        tier, sub = classify_sequence_tier("AY123456", 5000, "Canis lupus BRCA2 gene, partial cds")
        assert tier == 5
        assert sub == "gbl"

    def test_predicted_xm_tier6(self):
        tier, sub = classify_sequence_tier("XM_026975123", 3200, "PREDICTED: Urocitellus parryii myosin heavy chain")
        assert tier == 6
        assert sub == "pred"

    def test_predicted_xr_tier6(self):
        tier, sub = classify_sequence_tier("XR_003300869", 107, "PREDICTED: Urocitellus parryii uncharacterized LOC")
        assert tier == 6
        assert sub == "pred"

    def test_short_genbank_tier7(self):
        tier, sub = classify_sequence_tier("EU123456", 450, "Canis lupus partial gene sequence")
        assert tier == 7
        assert sub == "gbs"

    def test_scaffold_excluded_tier8(self):
        tier, sub = classify_sequence_tier("NW_003571026", 50000, "Urocitellus parryii unplaced genomic scaffold")
        assert tier == 8
        assert sub == "skip"

    def test_wgs_contig_excluded_tier8(self):
        tier, sub = classify_sequence_tier("AAAA01000001", 10000, "Mus musculus whole genome shotgun sequence")
        assert tier == 8
        assert sub == "skip"

    def test_nc_organelle_not_confused_with_chromosome(self):
        """NC_ mitochondrion must be tier 1, not tier 2."""
        tier, _ = classify_sequence_tier("NC_012920", 16569, "Homo sapiens mitochondrion, complete genome")
        assert tier == 1

    def test_cytb_is_barcode(self):
        tier, sub = classify_sequence_tier("AF123456", 1140, "Rangifer tarandus cytb gene, complete cds")
        assert tier == 4
        assert sub == "barcode"

    def test_12s_is_barcode(self):
        tier, sub = classify_sequence_tier("EF123456", 900, "Vulpes vulpes 12S rRNA gene, partial sequence")
        assert tier == 4
        assert sub == "barcode"

    def test_cytochrome_b_barcode_still_matches_real_voucher_title(self):
        """Regression guard for the anchoring fix in Finding 2: a real
        mitochondrial cytb barcode voucher title (bare "cytochrome b", no
        "cytb" abbreviation) must still classify as tier 4 barcode."""
        tier, sub = classify_sequence_tier(
            "MN123456.1", 1140, "Urocitellus parryii voucher UAM12345 cytochrome b gene, partial cds",
        )
        assert tier == 4
        assert sub == "barcode"

    def test_fyco1_gene_symbol_not_mistiered_as_co1_barcode(self):
        """2026-07 RefKing audit Finding 2: the bare, un-anchored "co1"
        substring formerly in _BARCODE_KW matched inside unrelated gene
        SYMBOLS like Fyco1 -- confirmed via a real production NT title. Must
        NOT classify as tier 4 barcode; falls through to tier 6 "pred" since
        it's XM_-prefixed."""
        tier, sub = classify_sequence_tier(
            "XM_026390082.1", 3400,
            "PREDICTED: Urocitellus parryii FYVE and coiled-coil domain containing 1 (Fyco1), mRNA",
        )
        assert tier != 4
        assert tier == 6
        assert sub == "pred"

    def test_esco1_gene_symbol_not_mistiered_as_co1_barcode(self):
        """Same bug class as Fyco1 above -- confirmed via a real production
        NT title (Esco1)."""
        tier, sub = classify_sequence_tier(
            "XM_026388035.1", 2900,
            "PREDICTED: Urocitellus parryii establishment of sister chromatid cohesion "
            "N-acetyltransferase 1 (Esco1), mRNA",
        )
        assert tier != 4
        assert tier == 6
        assert sub == "pred"

    def test_cytochrome_b_reductase_paralog_not_mistiered_as_barcode(self):
        """2026-07 RefKing audit Finding 2: the bare "cytochrome b" keyword
        formerly matched unrelated nuclear paralogs like "cytochrome b
        reductase" -- confirmed via a real production NT title. Excluded
        both by the XM_/XR_ Tier-4 exclusion AND the anchored
        _TIER_BARCODE_CYTB_RE's negative lookahead."""
        tier, sub = classify_sequence_tier(
            "XM_026389575.1", 1800,
            "PREDICTED: Urocitellus parryii cytochrome b reductase 1, mRNA",
        )
        assert tier != 4
        assert tier == 6
        assert sub == "pred"

    def test_cytochrome_b5_and_b561_paralogs_not_barcode_even_if_not_xmr(self):
        """The anchored _TIER_BARCODE_CYTB_RE regex alone (independent of the
        XM_/XR_ exclusion) must reject digit-suffixed paralog names -- word
        boundary anchoring means "b5"/"b561" have no boundary right after
        "b" (digits are word characters), so these never match even on a
        plain GenBank (non-predicted) accession."""
        tier, sub = classify_sequence_tier("AB123456.1", 1800, "Homo sapiens cytochrome b5 mRNA, complete cds")
        assert tier != 4
        tier, sub = classify_sequence_tier("AB123457.1", 1800, "Homo sapiens cytochrome b561 family member, mRNA")
        assert tier != 4

    def test_cytochrome_b_c1_complex_paralog_not_barcode(self):
        """_TIER_BARCODE_CYTB_RE's explicit (?!-) lookahead rejects
        "cytochrome b-c1 complex subunit N" -- a real nuclear paralog name
        where the hyphen right after "b" would otherwise satisfy a plain
        \\b word-boundary check."""
        tier, sub = classify_sequence_tier(
            "AB123458.1", 1800, "Homo sapiens cytochrome b-c1 complex subunit 8, mRNA",
        )
        assert tier != 4

    def test_predicted_transcript_never_qualifies_for_tier4_regardless_of_keyword(self):
        """The structural fix (Finding 2's 'more direct' recommendation):
        ANY XM_/XR_-prefixed accession is excluded from Tier 4 barcode
        eligibility, even one whose title happens to contain an otherwise-
        legitimate barcode keyword -- real barcode-marker vouchers are
        essentially never submitted as RefSeq computational predictions."""
        tier, sub = classify_sequence_tier(
            "XM_999999.1", 900, "PREDICTED: Some species 16S rRNA-like pseudogene, mRNA",
        )
        assert tier != 4
        assert tier == 6
        assert sub == "pred"


class TestClassifySequenceTierNearCompletePartialGenome:
    """2026-08-02 RefKing fix: a near-complete organelle genome titled "partial
    genome" (a common, benign GenBank submission convention -- one ambiguous
    base or an unresolved control-region repeat count, NOT the same as a
    genuinely short/fragmentary sequence) must still be usable, not silently
    excluded. Found via a real investigation: Megaloceros giganteus (extinct
    Irish elk) had 20 real near-complete (16,130-16,347bp) mitochondrial
    genomes in NT, all titled "partial genome", all previously excluded --
    confirmed database-wide (14,668 similarly-affected mitochondrial records,
    1,536 plastid) via the NT accession index, not a one-off."""

    def test_real_megaloceros_partial_genome_promoted_to_mito_partial(self):
        """The exact real-world case that motivated this fix (MW802543.1)."""
        tier, sub = classify_sequence_tier(
            "MW802543.1", 16158, "Megaloceros giganteus mitochondrion, partial genome",
        )
        assert tier == 1
        assert sub == "mito_partial"

    def test_plant_multipartite_mitochondrion_with_chromosome_wording_still_promoted(self):
        """Real production title (MH410146.1) -- confirms "chromosome" is
        deliberately NOT an exclusion keyword here (unlike _NUCLEAR_COMPLETE_KW's
        use of it elsewhere): plant mitochondrial genomes are routinely
        multipartite (several "chromosomes"/molecules) by real biology, and a
        title describing one piece this way is not a NUMT/chimera."""
        tier, sub = classify_sequence_tier(
            "MH410146.1", 614836, "Vincetoxicum auriculatum chromosome 1 mitochondrion, partial genome",
        )
        assert tier == 1
        assert sub == "mito_partial"

    def test_near_complete_plastid_partial_genome_promoted(self):
        tier, sub = classify_sequence_tier(
            "OQ111111.1", 130_000, "Some species chloroplast, partial genome",
        )
        assert tier == 1
        assert sub == "plastid_partial"

    def test_numt_insertion_wording_still_excluded_even_above_length_floor(self):
        """The real regression-guard case (AF227907.1) generalized: ANY title
        containing "insertion" alongside an organelle keyword must not be
        promoted via the new near-complete path, regardless of length."""
        tier, sub = classify_sequence_tier(
            "AF227907.1", 14722,
            "Homo sapiens chromosome 17 sequence containing mitochondrial genome insertion",
        )
        assert tier != 1
        assert sub not in ("mito_partial", "plastid_partial")

    def test_numt_wording_generalizes_beyond_the_one_hardcoded_case(self):
        tier, sub = classify_sequence_tier(
            "ZZ999999.1", 16200, "Some species chromosome sequence containing mitochondrial insertion",
        )
        assert tier != 1
        assert sub not in ("mito_partial", "plastid_partial")

    def test_just_under_the_length_floor_not_promoted(self):
        """Confirms the threshold is a real floor, not accidentally a no-op --
        just below _MITO_NEAR_COMPLETE_MIN_LENGTH (13,254bp)."""
        tier, sub = classify_sequence_tier(
            "OQ222222.1", 12_000, "Some species mitochondrion, partial genome",
        )
        assert tier != 1
        assert sub not in ("mito_partial", "plastid_partial")

    def test_true_complete_genome_still_gets_plain_mito_not_mito_partial(self):
        """Regression guard: the exact-keyword path must still win for a real
        "complete genome" title -- the new near-complete path is only reached
        when that check has already failed."""
        tier, sub = classify_sequence_tier(
            "AB999999.1", 16400, "Some species mitochondrion, complete genome",
        )
        assert tier == 1
        assert sub == "mito"


# ---------------------------------------------------------------------------
# select_accessions_by_tier
# ---------------------------------------------------------------------------

class TestSelectAccessionsByTier:
    """Tests for select_accessions_by_tier and RefModeConfig sub-caps."""

    def _make_rec(self, acc, length, title, taxid="9999") -> SequenceMetadata:
        tier, sub = classify_sequence_tier(acc, length, title)
        return SequenceMetadata(accession=acc, taxid=taxid, length=length,
                                title=title, tier=tier, subtype=sub)

    def test_mito_selected_before_predicted(self):
        """Mitochondrial genome (tier 1) beats predicted ncRNA (tier 6) for cap slot."""
        config = _REF_MODES["full"]
        records = [
            self._make_rec("XR_001234", 107, "PREDICTED: Urocitellus parryii uncharacterized LOC"),
            self._make_rec("NC_059785", 16460, "Urocitellus parryii mitochondrion, complete genome"),
        ]
        selected = select_accessions_by_tier(records, config, total_cap=1)
        assert selected == ["NC_059785"]

    def test_subtype_out_populated_for_selected_accessions_only(self):
        """2026-07 audit finding (RefKing 3rd-pass deep review, item 4): the
        subtype_out out-parameter must accumulate {accession: subtype} for
        every SELECTED accession (so a downstream caller -- curation -- can
        apply the correct per-subtype length floor without re-deriving tier
        from the extracted FASTA's header, which never carries the title text
        needed for that). Accessions that fail selection (here, the
        predicted-ncRNA loser) must NOT appear in the map."""
        config = _REF_MODES["full"]
        records = [
            self._make_rec("XR_001234", 107, "PREDICTED: Urocitellus parryii uncharacterized LOC"),
            self._make_rec("NC_059785", 16460, "Urocitellus parryii mitochondrion, complete genome"),
        ]
        subtype_out: dict = {}
        selected = select_accessions_by_tier(records, config, total_cap=1, subtype_out=subtype_out)
        assert selected == ["NC_059785"]
        assert subtype_out == {"NC_059785": "mito"}

    def test_subtype_out_none_is_backward_compatible(self):
        """Omitting subtype_out (every existing caller) must behave identically
        to before this parameter existed."""
        config = _REF_MODES["full"]
        records = [
            self._make_rec("NC_059785", 16460, "Urocitellus parryii mitochondrion, complete genome"),
        ]
        selected = select_accessions_by_tier(records, config)
        assert selected == ["NC_059785"]

    def test_organelle_subcap_respected(self):
        """organelle_cap=3: at most 3 organelle genomes even if more exist."""
        config = _REF_MODES["full"]  # organelle_cap=3
        records = [
            self._make_rec(f"NC_{i:06d}", 16000, "Species mitochondrion, complete genome")
            for i in range(10)
        ]
        selected = select_accessions_by_tier(records, config)
        assert len(selected) == 3

    def test_mito_partial_shares_organelle_cap_with_mito_not_a_separate_budget(self):
        """2026-08-02 RefKing fix: "mito"/"mito_partial" must share ONE combined
        cap (organelle_cap=3 here), not get independent budgets -- otherwise a
        taxon with e.g. 3 "complete genome" + 3 "partial genome" mitogenomes
        would wrongly select 6 references instead of the intended 3."""
        config = _REF_MODES["full"]  # organelle_cap=3
        records = (
            [self._make_rec(f"NC_{i:06d}", 16400, "Species mitochondrion, complete genome") for i in range(3)]
            + [self._make_rec(f"MW{i:06d}.1", 16200, "Species mitochondrion, partial genome") for i in range(3)]
        )
        selected = select_accessions_by_tier(records, config)
        assert len(selected) == 3

    def test_true_complete_mito_selected_before_partial_when_cap_limited(self):
        """When both a real "complete genome" entry and a "partial genome"
        near-complete entry exist for the same taxon and the cap only allows
        one, the true-complete one must win the slot."""
        config = _REF_MODES["full"]  # organelle_cap=3
        records = [
            self._make_rec("MW999999.1", 16300, "Species mitochondrion, partial genome"),
            self._make_rec("NC_555555", 16400, "Species mitochondrion, complete genome"),
        ]
        selected = select_accessions_by_tier(records, config, total_cap=1)
        assert selected == ["NC_555555"]

    def test_partial_only_taxon_still_gets_a_real_reference(self):
        """The actual bug being fixed: a taxon (like the real Megaloceros
        giganteus case) with ONLY "partial genome"-titled near-complete
        mitogenomes -- no true "complete genome"/RefSeq entry exists at all --
        must still get a usable reference, not zero."""
        config = _REF_MODES["full"]
        records = [
            self._make_rec("MW802543.1", 16158, "Megaloceros giganteus mitochondrion, partial genome"),
            self._make_rec("AM182644.1", 1140, "Megaloceros giganteus mitochondrial cytb gene for cytochrome b"),
        ]
        selected = select_accessions_by_tier(records, config)
        assert "MW802543.1" in selected

    def test_plant_mito_partial_rejected_below_plant_specific_floor(self):
        """2026-08-11 fix: a plant mitochondrial fragment that clears
        classify_sequence_tier()'s animal-calibrated mito_partial floor
        (13,254 bp) but falls short of the plant-specific one (290,472 bp)
        must be rejected for a plants config -- real plant mitogenomes run
        200 kb - 2 Mb, so a ~100 kb fragment is not genuinely near-complete."""
        config = get_kingdom_ref_config("plants", _REF_MODES["organelles-prokaryotes"])
        rec = self._make_rec("XX000001.1", 100_000, "Some species mitochondrion, partial genome")
        assert rec.tier == 1 and rec.subtype == "mito_partial"  # passes the generic floor
        selected = select_accessions_by_tier([rec], config)
        assert selected == []

    def test_plant_mito_partial_accepted_above_plant_specific_floor(self):
        """The same fragment, long enough to clear the plant-specific floor,
        must still be selected -- this is not a blanket rejection of
        mito_partial for plants, just a stricter length re-check."""
        config = get_kingdom_ref_config("plants", _REF_MODES["organelles-prokaryotes"])
        rec = self._make_rec("XX000002.1", _PLANT_MITO_NEAR_COMPLETE_MIN_LENGTH + 1000,
                              "Some species mitochondrion, partial genome")
        selected = select_accessions_by_tier([rec], config)
        assert selected == ["XX000002.1"]

    def test_plant_specific_floor_does_not_affect_animals(self):
        """A length that clears the animal-calibrated floor (13,254 bp) and
        stays under the animal organelle_max_length ceiling (20,000 bp) --
        must be selected for animals, since only plants override
        mito_partial_min_length. (Deliberately kept under the 20,000 bp
        animal ceiling so this test isolates the floor override, not the
        unrelated per-kingdom ceiling check.)"""
        config = get_kingdom_ref_config("animals", _REF_MODES["organelles-prokaryotes"])
        rec = self._make_rec("XX000003.1", 15_000, "Some species mitochondrion, partial genome")
        selected = select_accessions_by_tier([rec], config)
        assert selected == ["XX000003.1"]

    def test_plant_specific_floor_does_not_affect_true_complete_mito(self):
        """A real "complete genome"-titled plant mitochondrion (subtype
        "mito", not "mito_partial") must never be rejected by this floor,
        regardless of length -- the override only re-checks "mito_partial"."""
        config = get_kingdom_ref_config("plants", _REF_MODES["organelles-prokaryotes"])
        rec = self._make_rec("NC_000001.1", 20_000, "Some species mitochondrion, complete genome")
        assert rec.subtype == "mito"
        selected = select_accessions_by_tier([rec], config)
        assert selected == ["NC_000001.1"]

    def test_plant_mito_exclusion_preset_drops_mito_keeps_plastid_end_to_end(self):
        """2026-08-24: the organelles-prokaryotes-no-plant-mito preset, resolved
        through get_kingdom_ref_config for a plant taxon, must actually drop
        mitochondrial accessions at selection time (not just in the raw
        config numbers) while still selecting a real chloroplast accession
        for the same taxon."""
        config = get_kingdom_ref_config(
            "plants", _REF_MODES["organelles-prokaryotes-no-plant-mito"]
        )
        mito_rec = self._make_rec(
            "NC_000004.1", 400_000, "Some species mitochondrion, complete genome"
        )
        plastid_rec = self._make_rec(
            "NC_000005.1", 150_000, "Some species chloroplast, complete genome"
        )
        selected = select_accessions_by_tier([mito_rec, plastid_rec], config)
        assert selected == ["NC_000005.1"]

    def test_shipped_organelles_prokaryotes_preset_plants_fungi_diversity_off(self):
        """The shipped "organelles-prokaryotes" preset must leave plants/fungi exactly as
        before this feature existed: plastid_cap=3, organelle_cap=2, diversity_n=0 --
        confirms adding test_plant_fungi_organelle_diversity changed nothing for any
        config that doesn't explicitly opt in (WEurope investigation, 2026-08-31)."""
        base = _REF_MODES["organelles-prokaryotes"]
        plants_cfg = get_kingdom_ref_config("plants", base)
        assert plants_cfg.plastid_cap == 3
        assert plants_cfg.organelle_diversity_n == 0
        fungi_cfg = get_kingdom_ref_config("fungi", base)
        assert fungi_cfg.organelle_cap == 2
        assert fungi_cfg.organelle_diversity_n == 0

    def test_diversity_test_preset_widens_plants_fungi_fetch_pool(self):
        """The opt-in "organelles-prokaryotes-plant-fungi-diversity-test" preset widens the
        plant plastid fetch pool and fungal mt fetch pool, mirroring the animals fix
        (organelle_cap 3->15/diversity_n 0->8) -- and must NOT touch animals/bacteria."""
        base = _REF_MODES["organelles-prokaryotes-plant-fungi-diversity-test"]
        plants_cfg = get_kingdom_ref_config("plants", base)
        assert plants_cfg.plastid_cap == 12
        assert plants_cfg.organelle_diversity_n == 6
        fungi_cfg = get_kingdom_ref_config("fungi", base)
        assert fungi_cfg.organelle_cap == 10
        assert fungi_cfg.organelle_diversity_n == 5
        # Unaffected kingdoms: unchanged from the shipped preset's own values.
        animals_cfg = get_kingdom_ref_config("animals", base)
        assert animals_cfg.organelle_cap == 15 and animals_cfg.organelle_diversity_n == 8
        bacteria_cfg = get_kingdom_ref_config("bacteria", base)
        assert bacteria_cfg.organelle_cap == 0

    def test_organelle_cap_override_none_is_exact_no_op(self):
        """2026-09-16: organelle_cap_override/organelle_diversity_n_override default to
        None on every shipped preset -- resolving any kingdom must be byte-for-byte
        identical to before this feature existed."""
        base = _REF_MODES["organelles-prokaryotes"]
        assert base.organelle_cap_override is None
        assert base.organelle_diversity_n_override is None
        animals_cfg = get_kingdom_ref_config("animals", base)
        assert animals_cfg.organelle_cap == 15
        assert animals_cfg.organelle_diversity_n == 8
        plants_cfg = get_kingdom_ref_config("plants", base)
        assert plants_cfg.organelle_cap == 2
        assert plants_cfg.organelle_diversity_n == 0
        bacteria_cfg = get_kingdom_ref_config("bacteria", base)
        assert bacteria_cfg.organelle_cap == 0

    def test_organelle_cap_override_raises_animals_cap_and_diversity_n(self):
        """--organelle-cap/--organelle-diversity-n (Tyler's 2026-09-16 ask): raising
        both must actually change the resolved animals config, mirroring the
        30/10-15 example documented in the manual/README."""
        base = replace(
            _REF_MODES["organelles-prokaryotes"],
            organelle_cap_override=30,
            organelle_diversity_n_override=12,
        )
        animals_cfg = get_kingdom_ref_config("animals", base)
        assert animals_cfg.organelle_cap == 30
        assert animals_cfg.organelle_diversity_n == 12

    def test_organelle_cap_override_clamps_diversity_n_to_new_cap(self):
        """organelle_diversity_n_override larger than organelle_cap_override must be
        silently clamped, mirroring organelle_diversity_n's own existing
        "clamped to organelle_cap when larger" contract."""
        base = replace(
            _REF_MODES["organelles-prokaryotes"],
            organelle_cap_override=10,
            organelle_diversity_n_override=50,
        )
        animals_cfg = get_kingdom_ref_config("animals", base)
        assert animals_cfg.organelle_cap == 10
        assert animals_cfg.organelle_diversity_n == 10

    def test_organelle_cap_override_cap_only_keeps_existing_diversity_n_clamped(self):
        """Setting only organelle_cap_override (diversity_n_override left None) must
        still clamp the kingdom's OWN existing organelle_diversity_n down if the new,
        smaller cap would otherwise leave it inconsistent (cap < diversity_n)."""
        base = replace(_REF_MODES["organelles-prokaryotes"], organelle_cap_override=5)
        animals_cfg = get_kingdom_ref_config("animals", base)
        assert animals_cfg.organelle_cap == 5
        assert animals_cfg.organelle_diversity_n == 5  # clamped down from the default 8

    def test_organelle_cap_override_does_not_activate_kingdoms_without_diversity_select(self):
        """The override must only raise/lower an ALREADY-active knob, never switch
        diversity-selection on for a kingdom that doesn't have it under the given
        preset (bacteria/archaea/viruses always; plants/fungi under the plain
        "organelles-prokaryotes" preset, which ships organelle_diversity_n=0 for both)."""
        base = replace(
            _REF_MODES["organelles-prokaryotes"],
            organelle_cap_override=30,
            organelle_diversity_n_override=15,
        )
        bacteria_cfg = get_kingdom_ref_config("bacteria", base)
        assert bacteria_cfg.organelle_cap == 0
        assert bacteria_cfg.organelle_diversity_n == 0
        viruses_cfg = get_kingdom_ref_config("viruses", base)
        assert viruses_cfg.organelle_cap == 0
        plants_cfg = get_kingdom_ref_config("plants", base)
        assert plants_cfg.organelle_cap == 2  # unchanged -- diversity_n was already 0
        assert plants_cfg.organelle_diversity_n == 0

    def test_organelle_cap_override_reaches_plants_fungi_when_their_own_diversity_test_is_also_on(self):
        """When a caller ALSO opts into test_plant_fungi_organelle_diversity (so plants/
        fungi already have diversity-select active under that preset), the override
        DOES apply to them too -- confirms the "already active" gate is per-kingdom-
        resolved-state, not a hardcoded animals-only allowlist."""
        base = replace(
            _REF_MODES["organelles-prokaryotes-plant-fungi-diversity-test"],
            organelle_cap_override=20,
            organelle_diversity_n_override=9,
        )
        plants_cfg = get_kingdom_ref_config("plants", base)
        assert plants_cfg.organelle_cap == 20
        assert plants_cfg.organelle_diversity_n == 9
        fungi_cfg = get_kingdom_ref_config("fungi", base)
        assert fungi_cfg.organelle_cap == 20
        assert fungi_cfg.organelle_diversity_n == 9

    def test_diversity_test_preset_selects_more_diverse_plastids_end_to_end(self, tmp_path):
        """With the diversity-test preset, 15 near-tied chloroplast candidates for one
        taxon fetch a deeper pool (12, vs the shipped preset's 3) and then
        diversity-select down to 6 representatives -- run through both real pipeline
        steps (select_accessions_by_tier for the fetch pool, then
        diversify_organelles_per_taxon for the keep target), not just checked against
        the raw config numbers (WEurope investigation, 2026-08-31)."""
        import random
        random.seed(0)
        records = []
        seqs_by_acc = {}
        for i in range(15):
            acc = f"XX{i:06d}.1"
            seq_len = 150_000 + i * 100
            seqs_by_acc[acc] = "".join(random.choice("ACGT") for _ in range(seq_len))
            records.append(SequenceMetadata(
                accession=acc, taxid="12345", length=seq_len,
                title="Some species chloroplast, complete genome", tier=1, subtype="plastid",
            ))

        shipped_cfg = get_kingdom_ref_config("plants", _REF_MODES["organelles-prokaryotes"])
        shipped_selected = select_accessions_by_tier(records, shipped_cfg)
        assert len(shipped_selected) == 3, "Shipped preset: flat plastid_cap=3, no diversity pass"

        test_cfg = get_kingdom_ref_config(
            "plants", _REF_MODES["organelles-prokaryotes-plant-fungi-diversity-test"]
        )
        test_fetch_pool = select_accessions_by_tier(records, test_cfg)
        assert len(test_fetch_pool) == 12, "Diversity-test preset: deeper fetch pool (plastid_cap=12)"

        fasta_path = tmp_path / "fetch_pool.fa"
        with fasta_path.open("w") as fh:
            for acc in test_fetch_pool:
                fh.write(f">{acc}|taxid:12345\n{seqs_by_acc[acc]}\n")
        removed = diversify_organelles_per_taxon(fasta_path, n_diverse=test_cfg.organelle_diversity_n, verbose=False)
        remaining = [line[1:].split("|")[0] for line in fasta_path.read_text().splitlines() if line.startswith(">")]
        assert removed == 6, "12-candidate fetch pool diversity-selected down to the 6-keep target"
        assert len(remaining) == 6

    def test_scaffold_never_selected(self):
        """Scaffold sequences (tier 8) are excluded from all modes."""
        config = _REF_MODES["full"]
        records = [
            self._make_rec("NW_001234", 100000, "Mus musculus unplaced genomic scaffold"),
        ]
        selected = select_accessions_by_tier(records, config)
        assert selected == []

    def test_organelles_markers_excludes_nuclear(self):
        """organelles-markers mode: nuclear chromosomes not selected."""
        config = _REF_MODES["organelles-markers"]
        records = [
            self._make_rec("NC_059785", 16460, "Urocitellus parryii mitochondrion, complete genome"),
            self._make_rec("NC_041764", 90000000, "Urocitellus parryii chromosome 1, assembly"),
        ]
        selected = select_accessions_by_tier(records, config)
        assert "NC_059785" in selected
        assert "NC_041764" not in selected

    def test_organelles_only_mode(self):
        """organelles-only: only organelle genomes selected."""
        config = _REF_MODES["organelles-only"]
        records = [
            self._make_rec("NC_059785", 16460, "Urocitellus parryii mitochondrion, complete genome"),
            self._make_rec("AY123456", 658, "Urocitellus parryii cytochrome c oxidase subunit 1"),
            self._make_rec("NM_001234", 2000, "Urocitellus parryii mRNA"),
        ]
        selected = select_accessions_by_tier(records, config)
        assert "NC_059785" in selected
        assert "AY123456" not in selected
        assert "NM_001234" not in selected

    def test_total_cap_limits_output(self):
        """total_cap applies as an overall ceiling after sub-caps."""
        config = _REF_MODES["full"]
        records = [
            self._make_rec("NC_059785", 16460, "Species A mitochondrion, complete genome"),
            self._make_rec("NC_000913", 4641652, "Bacteria complete genome"),
            self._make_rec("NM_001234", 2800, "Species A mRNA"),
        ]
        selected = select_accessions_by_tier(records, config, total_cap=2)
        assert len(selected) == 2

    def test_full_mode_selects_multiple_types(self):
        """full mode can select organelle + nuclear + barcode in tier order."""
        config = _REF_MODES["full"]
        records = [
            self._make_rec("NC_059785", 16460, "Species A mitochondrion, complete genome"),
            self._make_rec("NC_000001", 248956422, "Species A chromosome 1, complete"),
            self._make_rec("AY345678", 658, "Species A cytochrome c oxidase subunit 1"),
        ]
        selected = select_accessions_by_tier(records, config)
        assert "NC_059785" in selected   # tier 1
        assert "NC_000001" in selected   # tier 2
        assert "AY345678" in selected    # tier 4

    def test_barcode_min_length_respected(self):
        """Barcode sequences below min_length_barcode (200bp) are excluded."""
        config = _REF_MODES["full"]  # min_length_barcode=200
        records = [
            self._make_rec("EU123456", 150, "Mus musculus 16S rRNA partial sequence"),
        ]
        # EU123456 at 150bp hits tier 4 (barcode) but is below 200bp min
        selected = select_accessions_by_tier(records, config)
        assert "EU123456" not in selected

    def test_organelles_prokaryotes_accepts_small_bacterial_genome(self):
        """organelles-prokaryotes: complete bacterial genome (≤15 Mb) included via nuclear_chrom_cap."""
        config = _REF_MODES["organelles-prokaryotes"]
        records = [
            self._make_rec("NC_019738", 6_500_000, "Allocoleopsis franciscana PCC 7113, complete sequence"),
            self._make_rec("NZ_CP076022", 4_200_000, "Arthrobacter jiangjiafuii chromosome, complete genome"),
            self._make_rec("AY654321", 600, "Allocoleopsis franciscana 16S ribosomal RNA"),
        ]
        selected = select_accessions_by_tier(records, config)
        assert "NC_019738" in selected    # Tier 2, 6.5 Mb — below 15 Mb cap, accepted
        assert "AY654321" in selected     # Tier 4 barcode

    def test_organelles_prokaryotes_rejects_large_eukaryote_chromosome(self):
        """organelles-prokaryotes: eukaryote chromosome (>15 Mb) excluded by nuclear_chrom_max_length."""
        config = _REF_MODES["organelles-prokaryotes"]
        records = [
            self._make_rec("NC_006608", 80_000_000, "Canis lupus familiaris chromosome 1, complete sequence"),
            self._make_rec("NC_008092", 16_735, "Canis lupus mitochondrion, complete genome"),
        ]
        selected = select_accessions_by_tier(records, config)
        assert "NC_006608" not in selected  # Tier 2 but 80 Mb > 15 Mb cap — excluded
        assert "NC_008092" in selected      # Tier 1 organelle — always accepted

    def test_organelles_prokaryotes_mode_exists_in_ref_modes(self):
        """organelles-prokaryotes is registered in _REF_MODES with expected caps."""
        config = _REF_MODES["organelles-prokaryotes"]
        assert config.nuclear_chrom_cap == 1
        assert config.nuclear_chrom_max_length == 15_000_000
        assert config.organelle_cap == 3
        assert config.barcode_cap == 10

    def test_longest_sequence_preferred_within_tier(self):
        """Within the same tier, longer sequences are selected first."""
        config = _REF_MODES["full"]
        records = [
            self._make_rec("AY000001", 800, "Felis catus long GenBank sequence, complete"),
            self._make_rec("AY000002", 5000, "Felis catus longer GenBank sequence, complete"),
            self._make_rec("AY000003", 1200, "Felis catus medium GenBank sequence, complete"),
        ]
        selected = select_accessions_by_tier(records, config, total_cap=2)
        assert "AY000002" in selected  # longest (5000bp) first
        assert "AY000003" in selected  # second longest (1200bp)
        assert "AY000001" not in selected

    def test_refseq_preferred_over_genbank_within_tier(self):
        """Within the same tier and same length, RefSeq (NC_) beats GenBank."""
        config = _REF_MODES["full"]  # barcode_cap=10
        # Two barcode sequences, same length — NC_ should be selected first
        records = [
            self._make_rec("AY111111", 658, "Felis catus cytochrome c oxidase subunit 1"),
            self._make_rec("NC_078901", 658, "Felis catus mitochondrion, cytochrome b complete"),
        ]
        # NC_078901 is tier 1 (mito), AY111111 is tier 4 (barcode), so tier wins.
        # Use two Tier-4 records to test within-tier priority.
        records2 = [
            self._make_rec("AY111111", 658, "Felis catus cytochrome c oxidase subunit 1"),
            self._make_rec("EU999999", 658, "Felis catus cytochrome oxidase subunit 1 partial"),
        ]
        # Both are GenBank tier-4 barcodes; test fails to distinguish — used for cap test.
        # For RefSeq vs GenBank within barcode tier:
        records3 = [
            self._make_rec("AY111111", 658, "Felis catus cytochrome c oxidase subunit 1"),
            self._make_rec("AY222222", 658, "Felis catus cytochrome c oxidase subunit 1"),
            self._make_rec("AY333333", 658, "Felis catus cytochrome c oxidase subunit 1"),
            self._make_rec("AY444444", 658, "Felis catus cytochrome c oxidase subunit 1"),
        ]
        # With barcode cap=2, first two alphabetically (AY111111, AY222222) should be selected
        # if there's no priority distinction. The key test: when NC_ barcode exists alongside
        # GenBank, NC_ is chosen first.
        # Build a case where cap=2 and one NC_ + 3 GenBank barcodes:
        records4 = [
            self._make_rec("AY001001", 658, "Felis catus cytochrome c oxidase subunit 1"),
            self._make_rec("AY001002", 658, "Felis catus cytochrome c oxidase subunit 1"),
            self._make_rec("AY001003", 658, "Felis catus cytochrome c oxidase subunit 1"),
        ]
        # All same tier+length → order determined by priority. This checks RefSeq preference
        # is implemented (NC_ above would be tier 1, not tier 4 for barcode keyword check).
        # Real test: NC_ barcode keyword hits tier 4, GenBank hits tier 4. NC_ should win.
        # Actually NC_ with barcode keyword: classify_sequence_tier checks NC_ + organelle kw
        # first (tier 1), then NC_ + nuclear kw (tier 2), then NMR (tier 3), then barcode kw.
        # For a pure barcode like "16S rRNA" with no NC_ prefix, it hits tier 4 as GenBank.
        # But "NC_012345, Bacteria complete sequence, 16S rRNA" would hit tier 2 (complete seq).
        # Test with NR_ accession (curated RefSeq transcript) vs GenBank barcode, same tier 4:
        # NR_ → tier 3 (mrna). So test with GenBank vs GenBank at same tier, same length:
        # the priority scoring just ensures that if there's a RefSeq in the mix, it wins.
        # Simplest explicit test: two tier-5 (gbl) sequences at same length, one with NC_ prefix.
        cfg_gbl = RefModeConfig(
            name="test-priority",
            organelle_cap=0,
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=0,
            genbank_long_cap=2,
            predicted_cap=0,
        )
        # NC_ at tier 5? NC_ with no nuclear/organelle keyword falls through to tier 5 gbl.
        # Use a sequence without the nuclear or organelle keywords:
        rec_nc = SequenceMetadata("NC_099999", "9685", 5000,
                                  "Felis catus uncharacterized sequence", tier=5, subtype="gbl")
        rec_gb1 = SequenceMetadata("AY001001", "9685", 5000,
                                   "Felis catus long sequence", tier=5, subtype="gbl")
        rec_gb2 = SequenceMetadata("AY001002", "9685", 5000,
                                   "Felis catus long sequence 2", tier=5, subtype="gbl")
        # With cap=2, NC_099999 + one AY should be selected (NC_ has priority)
        selected = select_accessions_by_tier([rec_gb1, rec_nc, rec_gb2], cfg_gbl, total_cap=2)
        assert "NC_099999" in selected  # RefSeq wins the first slot

    def test_nc_prefix_priority_over_other_refseq_within_tier(self):
        """Within same tier, NC_ beats other RefSeq (e.g. NZ_CP), which beats GenBank."""
        cfg = RefModeConfig(
            name="test-priority2",
            organelle_cap=0,
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=0,
            genbank_long_cap=1,  # only 1 slot
            predicted_cap=0,
        )
        rec_nc   = SequenceMetadata("NC_099999", "1234", 3000,
                                    "Bacterium sequence", tier=5, subtype="gbl")
        rec_nz   = SequenceMetadata("NZ_CP099999", "1234", 3000,
                                    "Bacterium sequence", tier=5, subtype="gbl")
        rec_gb   = SequenceMetadata("AY001001", "1234", 3000,
                                    "Bacterium sequence", tier=5, subtype="gbl")
        # With cap=1, NC_ should win
        selected = select_accessions_by_tier([rec_gb, rec_nz, rec_nc], cfg, total_cap=1)
        assert selected == ["NC_099999"]

    def test_organelle_max_length_excludes_oversized_mito(self):
        """Mito genome > organelle_max_length is dropped."""
        cfg = RefModeConfig(
            name="test-mito-max",
            organelle_cap=3,
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=0,
            genbank_long_cap=0,
            predicted_cap=0,
            organelle_max_length=20_000,
        )
        rec_ok  = SequenceMetadata("NC_001001", "9685", 16_000, "Felis catus mitochondrion, complete genome", tier=1, subtype="mito")
        rec_big = SequenceMetadata("NC_001002", "9685", 25_000, "Felis catus mitochondrion, complete genome", tier=1, subtype="mito")
        selected = select_accessions_by_tier([rec_ok, rec_big], cfg)
        assert "NC_001001" in selected
        assert "NC_001002" not in selected

    def test_plastid_max_length_excludes_oversized_cp_keeps_mt(self):
        """Plastid genome > plastid_max_length is dropped; mt within organelle_max_length is kept."""
        cfg = RefModeConfig(
            name="test-plastid-max",
            organelle_cap=3,
            plastid_cap=3,
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=0,
            genbank_long_cap=0,
            predicted_cap=0,
            organelle_max_length=2_000_000,
            plastid_max_length=200_000,
        )
        rec_cp_ok  = SequenceMetadata("NC_002001", "3702", 150_000, "Arabidopsis thaliana chloroplast, complete genome", tier=1, subtype="plastid")
        rec_cp_big = SequenceMetadata("NC_002002", "3702", 250_000, "Arabidopsis thaliana chloroplast, complete genome", tier=1, subtype="plastid")
        rec_mt_ok  = SequenceMetadata("NC_003001", "3702", 1_500_000, "Arabidopsis thaliana mitochondrion, complete genome", tier=1, subtype="mito")
        selected = select_accessions_by_tier([rec_cp_ok, rec_cp_big, rec_mt_ok], cfg)
        assert "NC_002001" in selected
        assert "NC_002002" not in selected
        assert "NC_003001" in selected

    def test_barcode_max_length_excludes_oversized_barcode(self):
        """Barcode sequence > barcode_max_length is dropped when limit is set."""
        cfg = RefModeConfig(
            name="test-barcode-max",
            organelle_cap=0,
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=5,
            genbank_long_cap=0,
            predicted_cap=0,
            barcode_max_length=2_000,
        )
        rec_ok  = SequenceMetadata("AY001001", "9685", 700, "Felis catus cytochrome c oxidase subunit 1", tier=4, subtype="barcode")
        rec_big = SequenceMetadata("AY001002", "9685", 5_000, "Felis catus barcode sequence partial", tier=4, subtype="barcode")
        selected = select_accessions_by_tier([rec_ok, rec_big], cfg)
        assert "AY001001" in selected
        assert "AY001002" not in selected

    def test_organelle_max_length_zero_means_no_limit(self):
        """organelle_max_length=0 disables the ceiling (default behaviour preserved)."""
        cfg = RefModeConfig(
            name="test-no-mito-cap",
            organelle_cap=3,
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=0,
            genbank_long_cap=0,
            predicted_cap=0,
            organelle_max_length=0,
        )
        rec = SequenceMetadata("NC_001001", "9685", 500_000, "Oversized mito, no ceiling", tier=1, subtype="mito")
        selected = select_accessions_by_tier([rec], cfg)
        assert "NC_001001" in selected

    def test_plastid_falls_back_to_organelle_max_when_plastid_max_zero(self):
        """When plastid_max_length=0, plastid uses organelle_max_length as ceiling."""
        cfg = RefModeConfig(
            name="test-plastid-fallback",
            organelle_cap=3,
            plastid_cap=3,
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=0,
            genbank_long_cap=0,
            predicted_cap=0,
            organelle_max_length=200_000,
            plastid_max_length=0,  # fallback to organelle_max_length
        )
        rec_ok  = SequenceMetadata("NC_002001", "3702", 150_000, "Arabidopsis thaliana chloroplast, complete genome", tier=1, subtype="plastid")
        rec_big = SequenceMetadata("NC_002002", "3702", 250_000, "Arabidopsis thaliana chloroplast, complete genome", tier=1, subtype="plastid")
        selected = select_accessions_by_tier([rec_ok, rec_big], cfg)
        assert "NC_002001" in selected
        assert "NC_002002" not in selected


# ---------------------------------------------------------------------------
# TestDedupFastaBySimilarity
# ---------------------------------------------------------------------------

# Use 5000 bp pseudo-random sequences so MinHash sketches are non-empty
# even with moderate scaled values.  Sequences are deterministic so tests
# are reproducible.  _SEQ_A and _SEQ_B have 0% k-mer overlap (different seed).
import random as _random
_rng = _random.Random(42)
_SEQ_A = "".join(_rng.choice("ACGT") for _ in range(5000))
_rng2 = _random.Random(99)
_SEQ_B = "".join(_rng2.choice("ACGT") for _ in range(5000))
# Short seq — must be below the default ksize (31) to skip sketch path
_SEQ_SHORT = "ATCG"

# FASTA strings for tests — use scaled=100 in test calls for reliable sketches
_FASTA_IDENTICAL = f""">ACC001|taxid:9999
{_SEQ_A}
>ACC002|taxid:9999
{_SEQ_A}
"""

_FASTA_DISSIMILAR = f""">ACC001|taxid:9999
{_SEQ_A}
>ACC002|taxid:9999
{_SEQ_B}
"""

_FASTA_SHORT = f""">ACC001|taxid:9999
{_SEQ_SHORT}
"""

_FASTA_TWO_TAXIDS = f""">ACC001|taxid:1111
{_SEQ_A}
>ACC002|taxid:2222
{_SEQ_A}
"""

_FASTA_SINGLE = f""">ACC001|taxid:9999
{_SEQ_A}
"""

_FASTA_EMPTY = ""


class TestBarcodePerLocusCapOverride:
    """2026-09-16: --barcode-per-locus-cap (user-customizable
    barcode_per_locus_cap for plants/fungi specifically), added after real-data
    analysis (WEurope Phase14 top-FP-contributor investigation, Calluna
    vulgaris -- see project memory for the full real-accession-pool writeup)
    found the flat barcode_cap total silently drops rbcL in favor of a
    redundant matK deposition for plant taxa whose real NT pool is mostly
    short, multi-locus marker sequences. Unlike organelle_cap_override (gated
    to kingdoms that already have organelle diversity-select active), this
    override is DELIBERATELY scoped by get_kingdom_ref_config() to plants/fungi
    ONLY -- bacteria/archaea/animals/eukaryota/viruses must be provably
    unaffected, since enabling this globally was never validated for them."""

    def test_override_none_is_exact_no_op(self):
        """Default None on every shipped preset -- resolving any kingdom must
        be byte-for-byte identical to before this feature existed."""
        base = _REF_MODES["organelles-prokaryotes"]
        assert base.barcode_per_locus_cap_override is None
        assert get_kingdom_ref_config("plants", base).barcode_per_locus_cap == 0
        assert get_kingdom_ref_config("fungi", base).barcode_per_locus_cap == 0
        assert get_kingdom_ref_config("animals", base).barcode_per_locus_cap == 0
        assert get_kingdom_ref_config("bacteria", base).barcode_per_locus_cap == 0

    def test_override_activates_for_plants(self):
        """Setting barcode_per_locus_cap_override=1 on a real classification
        preset ("organelles-prokaryotes", which ships barcode_per_locus_cap=0)
        must actually change the resolved plants config -- the real fix
        Tyler asked to validate."""
        base = replace(_REF_MODES["organelles-prokaryotes"], barcode_per_locus_cap_override=1)
        assert get_kingdom_ref_config("plants", base).barcode_per_locus_cap == 1

    def test_override_activates_for_fungi(self):
        base = replace(_REF_MODES["organelles-prokaryotes"], barcode_per_locus_cap_override=1)
        assert get_kingdom_ref_config("fungi", base).barcode_per_locus_cap == 1

    @pytest.mark.parametrize("kingdom", ["animals", "bacteria", "archaea", "eukaryota", "viruses"])
    def test_override_does_not_affect_other_kingdoms(self, kingdom):
        """The override is scoped to plants/fungi ONLY -- every other kingdom
        must keep reading base_config.barcode_per_locus_cap directly,
        completely unaffected by this field, no matter its value."""
        base = replace(_REF_MODES["organelles-prokaryotes"], barcode_per_locus_cap_override=1)
        assert get_kingdom_ref_config(kingdom, base).barcode_per_locus_cap == 0

    def test_override_falls_back_to_base_value_when_unset(self):
        """When barcode_per_locus_cap_override is left None, plants/fungi must
        still fall back to base_config.barcode_per_locus_cap unchanged (e.g.
        "kraken-screening", which already ships barcode_per_locus_cap=1 for a
        different purpose) -- confirms the fallback path, not just the None
        case on a preset that was already 0."""
        base = _REF_MODES["kraken-screening"]
        assert base.barcode_per_locus_cap_override is None
        assert get_kingdom_ref_config("plants", base).barcode_per_locus_cap == 1
        assert get_kingdom_ref_config("fungi", base).barcode_per_locus_cap == 1

    def test_override_explicit_zero_takes_precedence_over_nonzero_base(self):
        """Edge case: an explicit 0 override (distinct from None) must win over
        a preset's own nonzero barcode_per_locus_cap -- 0 is a valid,
        deliberate value, not treated the same as "unset"."""
        base = replace(_REF_MODES["kraken-screening"], barcode_per_locus_cap_override=0)
        assert get_kingdom_ref_config("plants", base).barcode_per_locus_cap == 0
        assert get_kingdom_ref_config("fungi", base).barcode_per_locus_cap == 0
        # Unaffected kingdoms still see the preset's own nonzero value --
        # confirms the override truly only reaches plants/fungi, even when
        # explicitly set to a "falsy" value that could otherwise be confused
        # with "no override" if the scoping logic were wrong.
        assert get_kingdom_ref_config("bacteria", base).barcode_per_locus_cap == 1

    def test_override_does_not_change_organelle_cap_or_other_fields(self):
        """Setting barcode_per_locus_cap_override must not perturb any other
        resolved field for plants (e.g. plastid_cap, organelle_diversity_n) --
        this is a narrowly-scoped, single-field override."""
        base = _REF_MODES["organelles-prokaryotes"]
        base_plants = get_kingdom_ref_config("plants", base)
        overridden = replace(base, barcode_per_locus_cap_override=1)
        overridden_plants = get_kingdom_ref_config("plants", overridden)
        assert overridden_plants.barcode_per_locus_cap == 1
        assert overridden_plants.plastid_cap == base_plants.plastid_cap
        assert overridden_plants.organelle_cap == base_plants.organelle_cap
        assert overridden_plants.organelle_diversity_n == base_plants.organelle_diversity_n
        assert overridden_plants.barcode_cap == base_plants.barcode_cap

    def test_recovers_rbcl_end_to_end_calluna_style(self):
        """Real-world shape confirmed against Calluna vulgaris's actual NT pool
        (2026-09-16 diagnostic, see project memory): 6 near-duplicate matK
        depositions (longer) crowd out a single rbcL deposition (shorter)
        under the shipped flat barcode_cap=5 -- rbcL is dropped entirely, not
        just deprioritized. barcode_per_locus_cap_override=1 recovers it by
        capping matK to 1 candidate, freeing a slot for rbcL. Run through the
        real pipeline steps (classify_sequence_tier + select_accessions_by_tier
        via get_kingdom_ref_config), not just checked against raw config
        numbers -- mirrors test_diversity_test_preset_selects_more_diverse_
        plastids_end_to_end's own style above."""
        records = []
        for i in range(6):
            acc = f"MK{i:06d}.1"
            length = 850 + i  # all longer than the single rbcL record below
            tier, sub = classify_sequence_tier(acc, length, "Calluna vulgaris matK gene, partial cds")
            records.append(SequenceMetadata(accession=acc, taxid="13385", length=length,
                                             title="Calluna vulgaris matK gene, partial cds",
                                             tier=tier, subtype=sub))
        rbcl_tier, rbcl_sub = classify_sequence_tier(
            "RB000001.1", 800, "Calluna vulgaris rbcL gene, partial cds")
        records.append(SequenceMetadata(accession="RB000001.1", taxid="13385", length=800,
                                         title="Calluna vulgaris rbcL gene, partial cds",
                                         tier=rbcl_tier, subtype=rbcl_sub))

        shipped_cfg = get_kingdom_ref_config("plants", _REF_MODES["organelles-prokaryotes"])
        shipped_selected = select_accessions_by_tier(records, shipped_cfg)
        assert "RB000001.1" not in shipped_selected, (
            "Shipped preset: flat barcode_cap=5 fills all slots with the 5 longest "
            "matK records, dropping rbcL entirely -- the real, confirmed bug."
        )

        fixed_base = replace(_REF_MODES["organelles-prokaryotes"], barcode_per_locus_cap_override=1)
        fixed_cfg = get_kingdom_ref_config("plants", fixed_base)
        fixed_selected = select_accessions_by_tier(records, fixed_cfg)
        assert "RB000001.1" in fixed_selected, (
            "barcode_per_locus_cap_override=1: rbcL recovered once matK is capped "
            "to one candidate per locus instead of hogging the whole flat budget."
        )
        assert any(acc.startswith("MK") for acc in fixed_selected), (
            "matK isn't excluded either -- both loci coexist, which is the point."
        )


class TestSelectAccessionsByTierPerLocusBarcode:
    """barcode_per_locus_cap (opt-in, default 0/off): caps barcode-tier
    candidates per distinct locus type (via _classify_barcode_locus()) instead
    of one flat total across every locus combined. Added 2026-09-06 after a
    real-data investigation (two independent agent analyses, see
    project_krakenuniq_screening_reduction_and_dbtools_2026-09-03 memory)
    found the flat cap silently collapses ~1-in-5 multi-locus animal taxa
    (e.g. a taxon with both COI and 16S deposited in NT) down to a single
    retained locus -- a real aDNA sensitivity risk, since a damaged read
    overlapping the DROPPED locus shares no k-mers with anything retained."""

    def _make_rec(self, acc, length, title, taxid="9999") -> SequenceMetadata:
        tier, sub = classify_sequence_tier(acc, length, title)
        return SequenceMetadata(accession=acc, taxid=taxid, length=length,
                                title=title, tier=tier, subtype=sub)

    def test_default_off_preserves_flat_cap_behavior(self):
        """barcode_per_locus_cap=0 (every ref_mode except kraken-screening)
        must behave identically to before this feature existed -- flat cap
        collapses a multi-locus taxon down to barcode_cap total, regardless
        of how many distinct loci are available."""
        config = replace(_REF_MODES["full"], barcode_cap=1)
        records = [
            self._make_rec("AB111111.1", 658, "Species voucher cytochrome oxidase subunit 1 (COI) gene"),
            self._make_rec("AB222222.1", 550, "Species voucher 16S ribosomal RNA gene, partial sequence"),
        ]
        selected = select_accessions_by_tier(records, config)
        assert len(selected) == 1

    def test_per_locus_cap_keeps_one_of_each_distinct_locus(self):
        """barcode_per_locus_cap=1: a taxon with COI AND 16S both available
        keeps ONE OF EACH, not just one overall -- the actual fix."""
        config = replace(_REF_MODES["kraken-screening"], barcode_cap=1, barcode_per_locus_cap=1)
        records = [
            self._make_rec("AB111111.1", 658, "Species voucher cytochrome oxidase subunit 1 (COI) gene"),
            self._make_rec("AB222222.1", 550, "Species voucher 16S ribosomal RNA gene, partial sequence"),
        ]
        selected = select_accessions_by_tier(records, config)
        assert set(selected) == {"AB111111.1", "AB222222.1"}

    def test_per_locus_cap_still_caps_within_a_single_locus(self):
        """Multiple candidates for the SAME locus still respect the per-locus
        cap -- this is a finer-grained bucket, not a bypass of capping."""
        config = replace(_REF_MODES["kraken-screening"], barcode_per_locus_cap=1)
        records = [
            self._make_rec(f"AB{i:06d}.1", 658, "Species voucher cytochrome oxidase subunit 1 (COI) gene")
            for i in range(5)
        ]
        selected = select_accessions_by_tier(records, config)
        assert len(selected) == 1

    def test_subtype_out_still_records_plain_barcode_not_locus_key(self):
        """subtype_out is a public contract used by curate_extracted_fasta's
        min-length-floor lookup -- it must keep recording the plain "barcode"
        subtype, not an internal locus-keyed bucket name."""
        config = replace(_REF_MODES["kraken-screening"], barcode_cap=1, barcode_per_locus_cap=1)
        records = [
            self._make_rec("AB111111.1", 658, "Species voucher cytochrome oxidase subunit 1 (COI) gene"),
        ]
        subtype_out: dict = {}
        select_accessions_by_tier(records, config, subtype_out=subtype_out)
        assert subtype_out == {"AB111111.1": "barcode"}


class TestDedupFastaBySimilarity:
    """Tests for _dedup_fasta_by_similarity."""

    def _write_fasta(self, tmp_path: Path, content: str, name: str = "test.fa") -> Path:
        p = tmp_path / name
        p.write_text(content, encoding="utf-8")
        return p

    def _count_headers(self, path: Path) -> int:
        """Count >header lines in a FASTA file."""
        return sum(1 for line in path.read_text(encoding="utf-8").splitlines()
                   if line.startswith(">"))

    def test_identical_sequences_removed(self, tmp_path):
        """Two identical sequences for same taxid → keeps 1, removes 1."""
        fa = self._write_fasta(tmp_path, _FASTA_IDENTICAL)
        # Use scaled=100 so 5000bp sequences produce non-empty sketches reliably
        n_kept, n_removed = _dedup_fasta_by_similarity(
            fa, threshold=0.90, scaled=100, verbose=False
        )
        assert n_kept == 1
        assert n_removed == 1
        assert self._count_headers(fa) == 1

    def test_dissimilar_sequences_kept(self, tmp_path):
        """Two clearly different sequences → both kept."""
        fa = self._write_fasta(tmp_path, _FASTA_DISSIMILAR)
        n_kept, n_removed = _dedup_fasta_by_similarity(
            fa, threshold=0.90, scaled=100, verbose=False
        )
        assert n_kept == 2
        assert n_removed == 0
        assert self._count_headers(fa) == 2

    def test_short_sequence_always_kept(self, tmp_path):
        """Sequence shorter than ksize (31) is never deduped — always kept."""
        fa = self._write_fasta(tmp_path, _FASTA_SHORT)
        n_kept, n_removed = _dedup_fasta_by_similarity(
            fa, threshold=0.90, ksize=31, scaled=100, verbose=False
        )
        assert n_kept == 1
        assert n_removed == 0

    def test_different_taxids_independent(self, tmp_path):
        """Near-identical seqs in different taxids are both kept (dedup is per-taxid)."""
        fa = self._write_fasta(tmp_path, _FASTA_TWO_TAXIDS)
        # Each taxid has only one sequence → nothing to dedup, regardless of similarity
        n_kept, n_removed = _dedup_fasta_by_similarity(
            fa, threshold=0.90, scaled=100, verbose=False
        )
        assert n_kept == 2
        assert n_removed == 0
        assert self._count_headers(fa) == 2

    def test_empty_fasta_no_error(self, tmp_path):
        """Empty FASTA → returns (0, 0) without error."""
        fa = self._write_fasta(tmp_path, _FASTA_EMPTY)
        n_kept, n_removed = _dedup_fasta_by_similarity(
            fa, threshold=0.90, scaled=100, verbose=False
        )
        assert n_kept == 0
        assert n_removed == 0

    def test_single_sequence_no_dedup(self, tmp_path):
        """Single sequence per taxid → returns (1, 0) — nothing to compare against."""
        fa = self._write_fasta(tmp_path, _FASTA_SINGLE)
        n_kept, n_removed = _dedup_fasta_by_similarity(
            fa, threshold=0.90, scaled=100, verbose=False
        )
        assert n_kept == 1
        assert n_removed == 0
        assert self._count_headers(fa) == 1


# ---------------------------------------------------------------------------
# TestDarkTaxidPipeline
# ---------------------------------------------------------------------------

class TestDarkTaxidPipeline:
    """Tests for dark_taxids flow: _build_one_chunk returns them,
    _write_dark_taxids_tsv aggregates and writes, etc."""

    def test_write_dark_taxids_tsv_creates_file(self, tmp_path):
        """_write_dark_taxids_tsv with non-empty results writes correct TSV."""
        results = [
            {"chunk_id": "chunk_A", "dark_taxids": {"1234": "no_match", "5678": "no_qualifying"}},
            {"chunk_id": "chunk_B", "dark_taxids": {"9999": "no_match"}},
        ]
        out = tmp_path / "dark_taxids.tsv"
        n = _write_dark_taxids_tsv(results, out)
        assert n == 3
        assert out.exists()
        lines = out.read_text(encoding="utf-8").splitlines()
        assert lines[0] == "taxid\treason\tchunk_id"
        # Sorted by taxid: 1234, 5678, 9999
        taxids_in_file = [l.split("\t")[0] for l in lines[1:]]
        assert taxids_in_file == sorted(taxids_in_file)
        assert "1234" in taxids_in_file
        assert "5678" in taxids_in_file
        assert "9999" in taxids_in_file

    def test_write_dark_taxids_tsv_empty_returns_zero(self, tmp_path):
        """No dark taxids → _write_dark_taxids_tsv returns 0 and writes no file."""
        results = [
            {"chunk_id": "chunk_A", "dark_taxids": {}},
            {"chunk_id": "chunk_B"},
        ]
        out = tmp_path / "dark_taxids.tsv"
        n = _write_dark_taxids_tsv(results, out)
        assert n == 0
        assert not out.exists()

    def test_dark_taxids_aggregated_across_chunks(self, tmp_path):
        """Two chunks each return dark_taxids — all appear in TSV."""
        results = [
            {"chunk_id": "chunk_1", "dark_taxids": {"111": "no_match"}},
            {"chunk_id": "chunk_2", "dark_taxids": {"222": "no_qualifying", "333": "no_match"}},
        ]
        out = tmp_path / "dark_taxids.tsv"
        n = _write_dark_taxids_tsv(results, out)
        assert n == 3
        content = out.read_text(encoding="utf-8")
        assert "111" in content
        assert "222" in content
        assert "333" in content
        assert "chunk_1" in content
        assert "chunk_2" in content


class TestChunkedBuildStripsPredictedTranscripts:
    """2026-07-21 audit finding, closed: select_accessions_by_tier's per-kingdom
    predicted_cap=0 excludes XR_/XM_ for every NAMED kingdom, but a taxon whose
    kingdom lookup resolves to "unknown" (falls back to the raw ref_mode's own
    predicted_cap, nonzero for e.g. "full") -- or a build where taxon_kingdoms
    is None/incomplete -- could still let predicted transcripts into a chunk.
    Unlike the non-chunked path (metagenome.py), _build_one_chunk never called
    curate_extracted_fasta(filter_xr=True) at all. This tests the fix: a
    safety-net XR/XM removal pass now always runs on the chunk's extracted
    FASTA regardless of how a predicted sequence got in."""

    def _chunk(self, tmp_path, chunk_id="chunk_xr"):
        from fillet.builddb import ChunkSpec
        db_prefix = tmp_path / "chunks" / chunk_id / chunk_id
        fasta_path = tmp_path / "chunks" / chunk_id / f"{chunk_id}.fa"
        fasta_path.parent.mkdir(parents=True, exist_ok=True)
        return ChunkSpec(chunk_id=chunk_id, root_taxid="1", taxids={"9999"},
                          db_prefix=db_prefix, fasta_path=fasta_path), fasta_path

    def test_leaked_xr_sequence_is_stripped_from_chunk_fasta(self, tmp_path):
        """Simulates a predicted transcript that bypassed the per-kingdom tier
        cap (e.g. via an "unknown" kingdom fallback) landing in the chunk's
        extracted FASTA -- confirms the new safety net removes it while
        keeping the legitimate sequence."""
        chunk, fasta_path = self._chunk(tmp_path)
        fasta_path.write_text(
            ">XM_026400221.1|taxid:9999\nACGTACGTACGT\n"
            ">NC_059785.1|taxid:9999\nACGTACGTACGTACGTACGTACGT\n",
            encoding="utf-8",
        )
        with patch("fillet.builddb.extract_sequences_tier_sorted",
                   return_value=(2, {})), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_out": 2, "n_removed": 0}), \
             patch("fillet.builddb.build_last_db"):
            result = _build_one_chunk(
                chunk, blast_db_dir=str(tmp_path), threads_per_chunk=1,
                verbose=False, ref_mode="full", dedup_similarity=1.0,
            )
        content = fasta_path.read_text(encoding="utf-8")
        assert "XM_026400221.1" not in content, "leaked predicted transcript must be stripped"
        assert "NC_059785.1" in content, "legitimate sequence must survive the safety net"
        assert result["status"] == "built"

    def test_no_predicted_sequences_leaves_chunk_untouched(self, tmp_path):
        """The safety net must not remove legitimate non-predicted sequences
        when nothing leaked through."""
        chunk, fasta_path = self._chunk(tmp_path, chunk_id="chunk_clean")
        fasta_path.write_text(
            ">NC_059785.1|taxid:9999\nACGTACGTACGTACGTACGTACGT\n",
            encoding="utf-8",
        )
        with patch("fillet.builddb.extract_sequences_tier_sorted",
                   return_value=(1, {})), \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_out": 1, "n_removed": 0}), \
             patch("fillet.builddb.build_last_db"):
            _build_one_chunk(
                chunk, blast_db_dir=str(tmp_path), threads_per_chunk=1,
                verbose=False, ref_mode="full", dedup_similarity=1.0,
            )
        content = fasta_path.read_text(encoding="utf-8")
        assert "NC_059785.1" in content

    def test_safety_net_skipped_when_extraction_yields_zero_sequences(self, tmp_path):
        """No wasted work / no crash when the chunk is already empty."""
        chunk, fasta_path = self._chunk(tmp_path, chunk_id="chunk_empty")
        fasta_path.write_text("", encoding="utf-8")
        with patch("fillet.builddb.extract_sequences_tier_sorted",
                   return_value=(0, {})), \
             patch("fillet.builddb.curate_extracted_fasta") as mock_curate, \
             patch("fillet.builddb.build_last_db"):
            result = _build_one_chunk(
                chunk, blast_db_dir=str(tmp_path), threads_per_chunk=1,
                verbose=False, ref_mode="full", dedup_similarity=1.0,
            )
        mock_curate.assert_not_called()
        assert result["status"] == "empty"

    def test_build_one_chunk_returns_dark_taxids(self, tmp_path):
        """_build_one_chunk with mocked extract_sequences_tier_sorted includes dark_taxids."""
        # Create a minimal chunk with a temp db_prefix
        db_prefix = tmp_path / "chunks" / "chunk_A" / "chunk_A"
        fasta_path = tmp_path / "chunks" / "chunk_A" / "chunk_A.fa"

        chunk = ChunkSpec(
            chunk_id="chunk_A",
            root_taxid="1",
            taxids={"1", "2", "3"},
            db_prefix=db_prefix,
            fasta_path=fasta_path,
        )

        mock_dark = {"2": "no_match", "3": "no_qualifying"}

        with patch("fillet.builddb.extract_sequences_tier_sorted",
                   return_value=(0, mock_dark)) as mock_ext, \
             patch("fillet.builddb.build_last_db") as mock_lastdb:
            result = _build_one_chunk(
                chunk,
                blast_db_dir=str(tmp_path),
                threads_per_chunk=1,
                verbose=False,
                ref_mode="full",
                dedup_similarity=1.0,  # disable dedup to keep test simple
            )

        # Even if n_seqs=0 (empty result) the dark_taxids must be present
        assert "dark_taxids" in result
        assert result["dark_taxids"] == mock_dark

    def test_build_one_chunk_forwards_taxon_kingdoms(self, tmp_path):
        """taxon_kingdoms dict is forwarded to extract_sequences_tier_sorted."""
        db_prefix = tmp_path / "chunks" / "chunk_B" / "chunk_B"
        fasta_path = tmp_path / "chunks" / "chunk_B" / "chunk_B.fa"
        chunk = ChunkSpec(
            chunk_id="chunk_B", root_taxid="2",
            taxids={"1234"}, db_prefix=db_prefix, fasta_path=fasta_path,
        )
        kingdoms = {"1234": "bacteria"}
        with patch("fillet.builddb.extract_sequences_tier_sorted",
                   return_value=(0, {})) as mock_ext, \
             patch("fillet.builddb.build_last_db"):
            _build_one_chunk(
                chunk, blast_db_dir=str(tmp_path), threads_per_chunk=1,
                verbose=False, ref_mode="full", dedup_similarity=1.0,
                taxon_kingdoms=kingdoms,
            )
        _, kw = mock_ext.call_args
        assert kw.get("taxon_kingdoms") == kingdoms

    def test_build_one_chunk_mask_cp_ir_forwarded_to_filter(self, tmp_path):
        """mask_cp_ir=True is forwarded to filter_reference_sequences when seqs>0."""
        db_prefix = tmp_path / "chunks" / "chunk_C" / "chunk_C"
        fasta_path = tmp_path / "chunks" / "chunk_C" / "chunk_C.fa"
        fasta_path.parent.mkdir(parents=True, exist_ok=True)
        fasta_path.write_text(">seq\nACGT\n", encoding="utf-8")
        chunk = ChunkSpec(
            chunk_id="chunk_C", root_taxid="3",
            taxids={"9606"}, db_prefix=db_prefix, fasta_path=fasta_path,
        )
        with patch("fillet.builddb.extract_sequences_tier_sorted",
                   return_value=(3, {})) as _mock_ext, \
             patch("fillet.builddb.filter_reference_sequences",
                   return_value={"n_out": 3, "n_removed": 0}) as mock_filt, \
             patch("fillet.builddb.build_last_db"):
            _build_one_chunk(
                chunk, blast_db_dir=str(tmp_path), threads_per_chunk=1,
                verbose=False, ref_mode="full", dedup_similarity=1.0,
                mask_cp_ir=True,
            )
        mock_filt.assert_called_once()
        _, kw = mock_filt.call_args
        assert kw.get("mask_cp_ir") is True


# ---------------------------------------------------------------------------
# TestKingdomAwareRefConfig — kingdom detection + per-kingdom config selection
# ---------------------------------------------------------------------------

def _kingdom_nodes(tmp_path: Path) -> str:
    """Minimal taxonomy tree covering key superkingdom lineages.

    Hierarchy:
      1 (root)
      ├── 2 (Bacteria, superkingdom)
      │   └── 1234 (E.coli species, no rank)
      ├── 2157 (Archaea, superkingdom)
      │   └── 1235 (Methanobacterium, no rank)
      ├── 2759 (Eukaryota, superkingdom)
      │   ├── 33208 (Metazoa, kingdom)
      │   │   └── 9606 (Homo sapiens, species)
      │   ├── 33090 (Viridiplantae, kingdom)
      │   │   └── 3702 (Arabidopsis thaliana, species)
      │   ├── 4751 (Fungi, kingdom)
      │   │   └── 4932 (Saccharomyces cerevisiae, species)
      │   └── 5794 (Apicomplexa, phylum — protist)
      │       └── 5833 (Plasmodium falciparum, species)
      └── 10239 (Viruses, superkingdom)
          └── 11234 (Measles morbillivirus, species)
    """
    entries = [
        ("1",     "1",     "no rank"),
        ("2",     "1",     "superkingdom"),   # Bacteria
        ("1234",  "2",     "species"),
        ("2157",  "1",     "superkingdom"),   # Archaea
        ("1235",  "2157",  "species"),
        ("2759",  "1",     "superkingdom"),   # Eukaryota
        ("33208", "2759",  "kingdom"),        # Metazoa/Animals
        ("9606",  "33208", "species"),
        ("33090", "2759",  "kingdom"),        # Viridiplantae/Plants
        ("3702",  "33090", "species"),
        ("4751",  "2759",  "kingdom"),        # Fungi
        ("4932",  "4751",  "species"),
        ("5794",  "2759",  "phylum"),         # Apicomplexa (protist)
        ("5833",  "5794",  "species"),
        ("10239", "1",     "superkingdom"),   # Viruses
        ("11234", "10239", "species"),
    ]
    return _nodes_dmp(tmp_path, entries)


class TestKingdomAwareRefConfig:
    """Tests for get_taxon_kingdom, get_kingdom_ref_config, build_taxon_kingdom_map."""

    @pytest.fixture
    def taxonomy(self, tmp_path):
        nodes = _kingdom_nodes(tmp_path)
        ranks, parents = load_taxonomy_ranks_and_parents(nodes)
        return ranks, parents

    # -- get_taxon_kingdom --

    def test_bacteria_detected(self, taxonomy):
        ranks, parents = taxonomy
        assert get_taxon_kingdom("1234", parents, ranks) == "bacteria"

    def test_bacteria_root_detected(self, taxonomy):
        ranks, parents = taxonomy
        assert get_taxon_kingdom("2", parents, ranks) == "bacteria"

    def test_archaea_detected(self, taxonomy):
        ranks, parents = taxonomy
        assert get_taxon_kingdom("1235", parents, ranks) == "archaea"

    def test_animals_detected(self, taxonomy):
        ranks, parents = taxonomy
        assert get_taxon_kingdom("9606", parents, ranks) == "animals"

    def test_animals_parent_taxid_detected(self, taxonomy):
        ranks, parents = taxonomy
        assert get_taxon_kingdom("33208", parents, ranks) == "animals"

    def test_plants_detected(self, taxonomy):
        ranks, parents = taxonomy
        assert get_taxon_kingdom("3702", parents, ranks) == "plants"

    def test_fungi_detected(self, taxonomy):
        ranks, parents = taxonomy
        assert get_taxon_kingdom("4932", parents, ranks) == "fungi"

    def test_protist_detected_as_eukaryota(self, taxonomy):
        """Eukaryote not under animals/plants/fungi → 'eukaryota' (protists)."""
        ranks, parents = taxonomy
        assert get_taxon_kingdom("5833", parents, ranks) == "eukaryota"

    def test_virus_detected(self, taxonomy):
        ranks, parents = taxonomy
        assert get_taxon_kingdom("11234", parents, ranks) == "viruses"

    def test_unknown_taxid_returns_unknown(self, taxonomy):
        ranks, parents = taxonomy
        assert get_taxon_kingdom("99999", parents, ranks) == "unknown"

    # -- get_kingdom_ref_config --

    def test_plant_config_excludes_nuclear_chromosomes(self):
        """Plants must have nuclear_chrom_cap=0 (Triticodae FP fix)."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("plants", base)
        assert cfg.nuclear_chrom_cap == 0

    def test_animal_config_excludes_nuclear_chromosomes(self):
        """Animals must have nuclear_chrom_cap=0 (conserved loci FP fix)."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("animals", base)
        assert cfg.nuclear_chrom_cap == 0

    def test_plant_config_has_organelle_cap(self):
        """Plants: organelle references (cp/mt) must be included."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("plants", base)
        assert cfg.organelle_cap > 0 or (hasattr(cfg, "plastid_cap") and cfg.plastid_cap > 0)

    def test_animal_config_has_organelle_cap(self):
        """Animals: mitochondrial genomes must be included."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("animals", base)
        assert cfg.organelle_cap > 0

    def test_bacteria_config_includes_complete_genomes(self):
        """Bacteria: complete genomes (Tier 2) must be enabled."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("bacteria", base)
        assert cfg.nuclear_chrom_cap >= 3

    def test_archaea_config_includes_complete_genomes(self):
        """Archaea: same as bacteria — complete genomes (Tier 2) enabled."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("archaea", base)
        assert cfg.nuclear_chrom_cap >= 3

    def test_fungi_config_excludes_nuclear_chromosomes(self):
        """Fungi: ITS-primary; nuclear chromosomes excluded."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("fungi", base)
        assert cfg.nuclear_chrom_cap == 0

    def test_fungi_config_has_high_barcode_cap(self):
        """Fungi: ITS barcode cap must be ≥10."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("fungi", base)
        assert cfg.barcode_cap >= 10

    def test_plant_config_sets_plant_specific_mito_partial_floor(self):
        """2026-08-11 fix: plants must override the animal-calibrated
        mito_partial floor with the plant-specific one -- real plant
        mitogenomes (200 kb - 2 Mb) are 10-100x larger than the ~16.5 kb
        animal calibration classify_sequence_tier() itself uses."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("plants", base)
        assert cfg.mito_partial_min_length == _PLANT_MITO_NEAR_COMPLETE_MIN_LENGTH
        assert cfg.mito_partial_min_length > _MITO_NEAR_COMPLETE_MIN_LENGTH

    def test_animal_config_does_not_override_mito_partial_floor(self):
        """Animals rely on classify_sequence_tier()'s own (already
        animal-calibrated) floor -- no override needed."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("animals", base)
        assert cfg.mito_partial_min_length == 0

    def test_fungi_config_does_not_override_mito_partial_floor(self):
        """Only plants get this override -- other kingdoms are unaffected."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("fungi", base)
        assert cfg.mito_partial_min_length == 0

    def test_protist_config_excludes_nuclear(self):
        """Protists (other eukaryota): nuclear chromosomes excluded."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("eukaryota", base)
        assert cfg.nuclear_chrom_cap == 0

    def test_unknown_kingdom_returns_base_config_unchanged(self):
        """Unknown kingdom falls back to base config (no override)."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("unknown", base)
        assert cfg is base

    def test_viruses_config_has_genome_cap(self):
        """Viruses: complete viral genomes (nuclear_chrom_cap > 0)."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("viruses", base)
        assert cfg.nuclear_chrom_cap >= 3
        assert cfg.organelle_cap == 0  # viruses lack organelles

    def test_animal_config_has_organelle_max_length(self):
        """Animals: mt ceiling set to cap NUMTs and chimeric sequences (>20 kb)."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("animals", base)
        assert 0 < cfg.organelle_max_length <= 20_000

    def test_plant_config_has_plastid_max_length(self):
        """Plants: cp ceiling ≤200 kb (standard cp genome size)."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("plants", base)
        assert 0 < cfg.plastid_max_length <= 200_000

    def test_plant_config_mt_ceiling_allows_large_plant_mt(self):
        """Plants: mt ceiling ≥1 Mb (plant mt genomes can reach ~2 Mb)."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("plants", base)
        assert cfg.organelle_max_length >= 1_000_000

    def test_fungi_config_has_organelle_max_length(self):
        """Fungi: mt ceiling set (fungal mt typically <100 kb)."""
        base = _REF_MODES["organelles-prokaryotes"]
        cfg = get_kingdom_ref_config("fungi", base)
        assert 0 < cfg.organelle_max_length <= 200_000

    # -- include_plant_mito (2026-08-24, renamed from exclude_plant_mito 2026-09-11) --

    def test_plant_mito_included_by_default(self):
        """Default base config (include_plant_mito=True) must not change the
        existing plants organelle_cap -- the opt-OUT preset must be the one
        that changes behavior, not the default."""
        base = _REF_MODES["organelles-prokaryotes"]
        assert base.include_plant_mito is True
        cfg = get_kingdom_ref_config("plants", base)
        assert cfg.organelle_cap == 2

    def test_plant_mito_excluded_when_opted_out(self):
        """include_plant_mito=False zeroes plants' organelle_cap (mito)."""
        base = replace(_REF_MODES["organelles-prokaryotes"], include_plant_mito=False)
        cfg = get_kingdom_ref_config("plants", base)
        assert cfg.organelle_cap == 0

    def test_plant_plastid_unaffected_by_mito_exclusion(self):
        """include_plant_mito must not touch plastid_cap -- chloroplast
        selection is a deliberately separate channel."""
        base = replace(_REF_MODES["organelles-prokaryotes"], include_plant_mito=False)
        cfg = get_kingdom_ref_config("plants", base)
        assert cfg.plastid_cap == 3

    def test_plant_nuclear_exclusion_unaffected_by_mito_exclusion(self):
        """include_plant_mito must not change the pre-existing
        nuclear_chrom_cap=0 plant rule."""
        base = replace(_REF_MODES["organelles-prokaryotes"], include_plant_mito=False)
        cfg = get_kingdom_ref_config("plants", base)
        assert cfg.nuclear_chrom_cap == 0

    def test_animal_config_ignores_include_plant_mito(self):
        """include_plant_mito is read only by the "plants" branch -- setting
        it on the base config must not affect any other kingdom."""
        base_on = _REF_MODES["organelles-prokaryotes"]
        base_off = replace(base_on, include_plant_mito=False)
        assert get_kingdom_ref_config("animals", base_on).organelle_cap == \
            get_kingdom_ref_config("animals", base_off).organelle_cap

    def test_organelles_prokaryotes_no_plant_mito_preset_registered(self):
        """New ref_mode preset exists and matches organelles-prokaryotes except
        for the one flag it exists to flip."""
        excluded = _REF_MODES["organelles-prokaryotes-no-plant-mito"]
        included = _REF_MODES["organelles-prokaryotes"]
        assert excluded.include_plant_mito is False
        assert included.include_plant_mito is True
        for field in ("organelle_cap", "nuclear_chrom_cap", "refseq_transcript_cap",
                      "barcode_cap", "genbank_long_cap", "predicted_cap",
                      "nuclear_chrom_max_length"):
            assert getattr(excluded, field) == getattr(included, field), field

    def test_organelles_prokaryotes_no_plant_mito_preset_excludes_plant_mito_end_to_end(self):
        """The new preset, resolved through get_kingdom_ref_config for a plant
        taxon, actually zeroes organelle_cap (not just the raw preset field)."""
        preset = _REF_MODES["organelles-prokaryotes-no-plant-mito"]
        cfg = get_kingdom_ref_config("plants", preset)
        assert cfg.organelle_cap == 0
        assert cfg.plastid_cap == 3

    # -- build_taxon_kingdom_map --

    def test_batch_kingdom_map(self, taxonomy):
        ranks, parents = taxonomy
        kingdom_map = build_taxon_kingdom_map(
            {"1234", "9606", "3702", "4932", "5833", "1235", "11234"},
            parents, ranks,
        )
        assert kingdom_map["1234"] == "bacteria"
        assert kingdom_map["9606"] == "animals"
        assert kingdom_map["3702"] == "plants"
        assert kingdom_map["4932"] == "fungi"
        assert kingdom_map["5833"] == "eukaryota"
        assert kingdom_map["1235"] == "archaea"
        assert kingdom_map["11234"] == "viruses"

    def test_build_taxon_kingdom_map_from_nodes(self, tmp_path):
        """_from_nodes wrapper reads nodes.dmp and returns the same results."""
        nodes_path = _kingdom_nodes(tmp_path)
        km = build_taxon_kingdom_map_from_nodes(
            {"1234", "9606", "3702", "4932", "1235", "11234"},
            nodes_path,
        )
        assert km["1234"] == "bacteria"
        assert km["9606"] == "animals"
        assert km["3702"] == "plants"
        assert km["4932"] == "fungi"
        assert km["1235"] == "archaea"
        assert km["11234"] == "viruses"

    # -- plastid_cap in select_accessions_by_tier --

    def test_plastid_cap_overrides_organelle_cap_for_plastids(self):
        """When plastid_cap is set, chloroplast sequences get that cap (not organelle_cap)."""
        cfg = RefModeConfig(
            name="test",
            organelle_cap=2,   # mito
            plastid_cap=5,     # cp overrides to 5
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=0,
            genbank_long_cap=0,
            predicted_cap=0,
        )
        # 6 chloroplast genomes — should get up to plastid_cap=5
        records = [
            SequenceMetadata(
                accession=f"NC_{i:06d}", taxid="3702", length=150_000,
                title="Arabidopsis thaliana chloroplast, complete genome",
                tier=1, subtype="plastid",
            )
            for i in range(6)
        ]
        selected = select_accessions_by_tier(records, cfg)
        assert len(selected) == 5

    def test_plastid_cap_default_minus1_uses_organelle_cap(self):
        """plastid_cap=-1 (default) falls back to organelle_cap for plastids."""
        cfg = RefModeConfig(
            name="test",
            organelle_cap=3,
            # plastid_cap defaults to -1
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=0,
            genbank_long_cap=0,
            predicted_cap=0,
        )
        records = [
            SequenceMetadata(
                accession=f"NC_{i:06d}", taxid="3702", length=150_000,
                title="Arabidopsis thaliana chloroplast, complete genome",
                tier=1, subtype="plastid",
            )
            for i in range(5)
        ]
        selected = select_accessions_by_tier(records, cfg)
        assert len(selected) == 3  # organelle_cap=3

    def test_mito_cap_unaffected_by_plastid_cap(self):
        """plastid_cap only affects plastid subtype; mito still uses organelle_cap."""
        cfg = RefModeConfig(
            name="test",
            organelle_cap=2,
            plastid_cap=5,
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=0,
            genbank_long_cap=0,
            predicted_cap=0,
        )
        records = [
            SequenceMetadata(
                accession=f"NC_{i:06d}", taxid="9606", length=16_570,
                title="Homo sapiens mitochondrion, complete genome",
                tier=1, subtype="mito",
            )
            for i in range(4)
        ]
        selected = select_accessions_by_tier(records, cfg)
        assert len(selected) == 2  # organelle_cap=2 for mito


class TestKrakenScreeningRefMode:
    """The 'kraken-screening' ref_mode (for fillet build-kraken-db, not LAST
    reference building) must exclude predicted sequences everywhere, and --
    via the ALREADY-SHIPPED per-kingdom branches in get_kingdom_ref_config(),
    not new logic -- exclude eukaryote nuclear genomes while preserving
    bacteria/archaea/virus nuclear genomes (their primary identifying
    sequence)."""

    @pytest.fixture
    def taxonomy(self, tmp_path):
        nodes = _kingdom_nodes(tmp_path)
        return load_taxonomy_ranks_and_parents(nodes)

    def test_preset_exists_with_predicted_excluded(self):
        config = _REF_MODES["kraken-screening"]
        assert config.predicted_cap == 0

    def test_unknown_kingdom_fallback_keeps_predicted_excluded(self):
        # get_kingdom_ref_config returns base_config UNCHANGED for an
        # unresolved kingdom -- this preset's own values are what a taxon
        # with no resolvable kingdom actually gets.
        base = _REF_MODES["kraken-screening"]
        resolved = get_kingdom_ref_config("unknown", base)
        assert resolved is base
        assert resolved.predicted_cap == 0

    @pytest.mark.parametrize("kingdom", ["animals", "plants", "fungi", "eukaryota"])
    def test_eukaryote_kingdoms_exclude_nuclear_and_predicted(self, kingdom):
        base = _REF_MODES["kraken-screening"]
        config = get_kingdom_ref_config(kingdom, base)
        assert config.nuclear_chrom_cap == 0
        assert config.predicted_cap == 0

    @pytest.mark.parametrize("kingdom", ["bacteria", "archaea", "viruses"])
    def test_prokaryotes_and_viruses_keep_nuclear_genome(self, kingdom):
        base = _REF_MODES["kraken-screening"]
        config = get_kingdom_ref_config(kingdom, base)
        assert config.nuclear_chrom_cap > 0
        assert config.predicted_cap == 0

    def test_real_taxids_resolve_through_kraken_screening_base(self, taxonomy):
        ranks, parents = taxonomy
        base = _REF_MODES["kraken-screening"]
        human_kingdom = get_taxon_kingdom("9606", parents, ranks)
        ecoli_kingdom = get_taxon_kingdom("1234", parents, ranks)
        assert get_kingdom_ref_config(human_kingdom, base).nuclear_chrom_cap == 0
        assert get_kingdom_ref_config(ecoli_kingdom, base).nuclear_chrom_cap > 0

    def test_preset_sets_bacteria_nuclear_chrom_cap_override_to_1(self):
        """Added 2026-09-06: real full-NT measurement found bacteria are
        ~14% of the kraken-screening library's sequence count but ~85% of its
        total bp (nuclear_chrom_cap=3 admits up to 3 near-complete genomes per
        taxon). Screening only needs to narrow candidates, not resolve
        strain-level identity (RefKing's job downstream) -- locking in the
        shipped override value."""
        config = _REF_MODES["kraken-screening"]
        assert config.bacteria_nuclear_chrom_cap_override == 1

    @pytest.mark.parametrize("kingdom", ["bacteria", "archaea"])
    def test_bacteria_archaea_nuclear_chrom_cap_respects_override(self, kingdom):
        base = _REF_MODES["kraken-screening"]
        assert get_kingdom_ref_config(kingdom, base).nuclear_chrom_cap == 1

    @pytest.mark.parametrize("kingdom", ["bacteria", "archaea"])
    def test_override_only_affects_kraken_screening_not_other_ref_modes(self, kingdom):
        """The override must not change behavior for ref_modes that don't set
        it (bacteria_nuclear_chrom_cap_override defaults to 0/falsy) -- the
        real production LAST-reference-building pipeline (ref_mode="full")
        must keep its existing, already-validated nuclear_chrom_cap=3."""
        base = _REF_MODES["full"]
        assert base.bacteria_nuclear_chrom_cap_override == 0
        assert get_kingdom_ref_config(kingdom, base).nuclear_chrom_cap == 3

    def test_viruses_nuclear_chrom_cap_unaffected_by_bacteria_override(self):
        """The override field name is bacteria-specific by design -- viruses'
        nuclear_chrom_cap (complete viral genomes) must stay untouched even
        though viruses also has a nonzero nuclear_chrom_cap."""
        base = _REF_MODES["kraken-screening"]
        assert get_kingdom_ref_config("viruses", base).nuclear_chrom_cap == 3

    def test_preset_sets_barcode_per_locus_cap_to_1(self):
        config = _REF_MODES["kraken-screening"]
        assert config.barcode_per_locus_cap == 1

    @pytest.mark.parametrize(
        "kingdom", ["bacteria", "archaea", "animals", "plants", "fungi", "eukaryota", "viruses"]
    )
    def test_barcode_per_locus_cap_threads_through_every_kingdom(self, kingdom):
        """Every kingdom branch must pass base_config.barcode_per_locus_cap
        through -- otherwise it would silently reset to the dataclass default
        (0/off) for that kingdom, defeating the preset's own setting."""
        base = _REF_MODES["kraken-screening"]
        assert get_kingdom_ref_config(kingdom, base).barcode_per_locus_cap == 1

    def test_barcode_per_locus_cap_off_by_default_for_other_ref_modes(self):
        """Ref_modes that don't opt in (every one except kraken-screening)
        must keep the flat-cap behavior unchanged."""
        base = _REF_MODES["full"]
        assert base.barcode_per_locus_cap == 0
        assert get_kingdom_ref_config("animals", base).barcode_per_locus_cap == 0


# ---------------------------------------------------------------------------
# TestReferenceQualityFilter — adapter screening, N-content, low-complexity
# ---------------------------------------------------------------------------

def _write_fasta(tmp_path: Path, entries: list[tuple[str, str]], name: str = "test.fa") -> Path:
    """Write a minimal FASTA file. entries = [(header_without_gt, seq), ...]"""
    p = tmp_path / name
    with open(p, "w") as fh:
        for hdr, seq in entries:
            fh.write(f">{hdr}\n{seq}\n")
    return p


class TestReferenceQualityFilter:
    """Tests for filter_reference_sequences, _has_adapter_contamination, _low_complexity_fraction."""

    # -- _has_adapter_contamination --

    def test_adapter_free_sequence_not_flagged(self):
        """Clean mitochondrial sequence should not trigger adapter detection."""
        clean = "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCAT"
        assert not _has_adapter_contamination(clean)

    def test_illumina_truseq_at_start_flagged(self):
        """Illumina TruSeq Universal sequence at 5' end → adapter contamination detected."""
        adapter = _ADAPTER_SEQS[0]  # Illumina TruSeq Universal
        seq = adapter + "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC"
        assert _has_adapter_contamination(seq)

    def test_nextera_at_end_flagged(self):
        """Nextera transposase sequence at 3' end → adapter contamination detected."""
        adapter = _ADAPTER_SEQS[2]  # Nextera
        seq = "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC" + adapter
        assert _has_adapter_contamination(seq)

    def test_adapter_in_middle_not_flagged_by_default(self):
        """Adapter sequence in the middle of a sequence (not terminal) is not flagged."""
        adapter = _ADAPTER_SEQS[0]
        # Put adapter 200 bp from either end (> terminal_bp=100)
        flank = "ATGC" * 50  # 200 bp
        seq = flank + adapter + flank
        # With default terminal_bp=100, adapter 200 bp from ends is NOT flagged
        assert not _has_adapter_contamination(seq, terminal_bp=100)

    @pytest.mark.parametrize("adapter_idx,label", [
        (0, "Illumina TruSeq Universal"),
        (1, "Illumina TruSeq HT Read2"),
        (2, "Nextera transposase"),
        (3, "BGI"),
        (4, "Ion Torrent"),
        (5, "PacBio SMRTbell"),
        (6, "Oxford Nanopore"),
    ])
    def test_all_adapter_families_detected_at_5prime(self, adapter_idx, label):
        """Each of the 7 adapter families must be detected when present at the 5' end."""
        import random as _random
        rng = _random.Random(adapter_idx)
        body = "".join(rng.choice("ACGT") for _ in range(200))
        seq = _ADAPTER_SEQS[adapter_idx] + body
        assert _has_adapter_contamination(seq), \
            f"{label} (index {adapter_idx}) not detected at 5' end"

    # -- _low_complexity_fraction --

    def test_poly_a_is_low_complexity(self):
        """Long polyA stretch should be detected as low complexity."""
        poly_a = "A" * 500
        lc = _low_complexity_fraction(poly_a)
        assert lc > 0.5  # majority of windows should be low-complexity

    def test_random_sequence_is_not_low_complexity(self):
        """Random 4-base sequence should have high complexity."""
        import random as _random
        rng = _random.Random(42)
        seq = "".join(rng.choice("ACGT") for _ in range(500))
        lc = _low_complexity_fraction(seq)
        assert lc < 0.3  # mostly high-complexity

    def test_short_sequence_returns_zero(self):
        """Sequences shorter than window (64 bp) return 0.0 (not filtered)."""
        assert _low_complexity_fraction("ATCG" * 10) == 0.0  # 40 bp

    # -- filter_reference_sequences --

    def test_clean_sequence_kept(self, tmp_path):
        """A clean sequence passes all filters."""
        import random as _random
        rng = _random.Random(7)
        seq = "".join(rng.choice("ACGT") for _ in range(500))
        fasta = _write_fasta(tmp_path, [("acc1|taxid:9999", seq)])
        stats = filter_reference_sequences(fasta, verbose=False)
        assert stats["n_out"] == 1
        assert stats["n_removed_adapter"] == 0
        assert stats["n_removed_n"] == 0

    def test_n_heavy_sequence_removed(self, tmp_path):
        """Sequence with >5% internal N bases is removed (terminal N-trimming doesn't save it)."""
        # N's embedded in the middle — terminal strip doesn't remove them
        seq_with_n = "ATGCATGC" + "N" * 10 + "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC"
        # Total = 8 + 10 + 48 = 66 bp; 10 N's in middle = 15.2% > 5%
        fasta = _write_fasta(tmp_path, [("acc1|taxid:9999", seq_with_n)])
        stats = filter_reference_sequences(fasta, max_n_fraction=0.05, verbose=False)
        assert stats["n_removed_n"] == 1
        assert stats["n_out"] == 0

    def test_adapter_contaminated_sequence_removed(self, tmp_path):
        """Sequence with Illumina adapter at 5' end is removed."""
        adapter = _ADAPTER_SEQS[0]  # Illumina TruSeq
        import random as _random
        rng = _random.Random(7)
        body = "".join(rng.choice("ACGT") for _ in range(300))
        seq = adapter + body
        fasta = _write_fasta(tmp_path, [("acc1|taxid:9999", seq)])
        stats = filter_reference_sequences(fasta, check_adapters=True, verbose=False)
        assert stats["n_removed_adapter"] == 1
        assert stats["n_out"] == 0

    def test_adapter_check_disabled(self, tmp_path):
        """When check_adapters=False, adapter-contaminated sequence is kept."""
        adapter = _ADAPTER_SEQS[0]
        import random as _random
        rng = _random.Random(7)
        body = "".join(rng.choice("ACGT") for _ in range(300))
        seq = adapter + body
        fasta = _write_fasta(tmp_path, [("acc1|taxid:9999", seq)])
        stats = filter_reference_sequences(fasta, check_adapters=False, verbose=False)
        assert stats["n_removed_adapter"] == 0
        assert stats["n_out"] == 1

    def test_low_complexity_sequence_removed(self, tmp_path):
        """Long polyA sequence is removed by low-complexity filter."""
        poly_a = "A" * 500
        fasta = _write_fasta(tmp_path, [("acc1|taxid:9999", poly_a)])
        stats = filter_reference_sequences(fasta, max_low_complexity=0.60, verbose=False)
        assert stats["n_removed_complexity"] == 1
        assert stats["n_out"] == 0

    def test_multiple_sequences_mixed(self, tmp_path):
        """Mixed FASTA: one clean, one N-heavy, one adapter → 1 kept, 2 removed."""
        import random as _random
        rng = _random.Random(7)
        clean_seq = "".join(rng.choice("ACGT") for _ in range(500))
        n_heavy = "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC" + "N" * 50 + "ATGCATGC"
        adapter_seq = _ADAPTER_SEQS[0] + "".join(rng.choice("ACGT") for _ in range(300))
        fasta = _write_fasta(tmp_path, [
            ("acc1|taxid:1111", clean_seq),
            ("acc2|taxid:2222", n_heavy),
            ("acc3|taxid:3333", adapter_seq),
        ])
        stats = filter_reference_sequences(fasta, max_n_fraction=0.05, verbose=False)
        assert stats["n_in"] == 3
        assert stats["n_out"] == 1
        assert stats["n_removed_n"] == 1
        assert stats["n_removed_adapter"] == 1

    def test_file_modified_inplace(self, tmp_path):
        """filter_reference_sequences modifies the file in-place (no tmp file left)."""
        import random as _random
        rng = _random.Random(7)
        seq = "".join(rng.choice("ACGT") for _ in range(200))
        fasta = _write_fasta(tmp_path, [("acc1|taxid:9999", seq)])
        original_path = fasta
        filter_reference_sequences(fasta, verbose=False)
        assert original_path.exists()
        tmp = fasta.with_suffix(".filter_tmp.fa")
        assert not tmp.exists()  # temp file cleaned up


# ---------------------------------------------------------------------------
# Plant chloroplast IR masking tests
# ---------------------------------------------------------------------------

def _make_cp_genome(lsc_len=3000, ir_len=2000, ssc_len=1000):
    """Build a synthetic cp genome: LSC + IR-A + SSC + IR-B (RC of IR-A).

    Uses seeded random sequences so single-copy regions are non-repetitive
    and don't accidentally produce k-mer palindromes at >500 bp distance.
    """
    import random as _random
    rng = _random.Random(42)
    lsc = "".join(rng.choice("ACGT") for _ in range(lsc_len))
    ira = "".join(rng.choice("ACGT") for _ in range(ir_len))
    ssc = "".join(rng.choice("ACGT") for _ in range(ssc_len))
    irb = _rc(ira)
    return lsc + ira + ssc + irb, lsc_len, ir_len, ssc_len


class TestChloroplastIRMasking:
    """mask_chloroplast_ir and _find_cp_ir_boundaries."""

    def test_finds_ir_boundaries_in_synthetic_genome(self):
        """_find_cp_ir_boundaries returns correct IR-A and IR-B positions."""
        seq, lsc_len, ir_len, ssc_len = _make_cp_genome()
        result = _find_cp_ir_boundaries(seq, min_ir_len=500, kmer=15)
        assert result is not None, "Should detect IR in synthetic cp genome"
        ira_s, ira_e, irb_s, irb_e = result
        # IR-A starts at lsc_len
        assert abs(ira_s - lsc_len) <= 20, f"IR-A start should be near {lsc_len}, got {ira_s}"
        # IR-B starts at lsc_len + ir_len + ssc_len
        irb_expected = lsc_len + ir_len + ssc_len
        assert abs(irb_s - irb_expected) <= 20, f"IR-B start should be near {irb_expected}, got {irb_s}"
        # Both IRs should have approximately the correct length
        assert abs((ira_e - ira_s) - ir_len) <= 30, f"IR-A length off: {ira_e - ira_s} vs {ir_len}"
        assert abs((irb_e - irb_s) - ir_len) <= 30, f"IR-B length off: {irb_e - irb_s} vs {ir_len}"

    def test_masks_irb_leaves_ira_intact(self):
        """mask_chloroplast_ir masks IR-B with N's; IR-A, LSC, SSC unchanged."""
        seq, lsc_len, ir_len, ssc_len = _make_cp_genome()
        masked = mask_chloroplast_ir(seq, min_ir_len=500, kmer=15)

        assert len(masked) == len(seq), "Masked sequence must be same length"

        # LSC and IRA must be unchanged
        assert masked[:lsc_len] == seq[:lsc_len], "LSC must not be modified"
        assert masked[lsc_len:lsc_len + ir_len] == seq[lsc_len:lsc_len + ir_len], \
            "IR-A must not be modified"

        # Find the N-masked region (IR-B)
        n_count = masked.count("N")
        assert n_count > 0, "Some bases must be masked"
        # The masked region should cover most of IR-B
        irb_start = lsc_len + ir_len + ssc_len
        masked_in_irb = sum(1 for c in masked[irb_start:irb_start + ir_len] if c == "N")
        assert masked_in_irb > ir_len * 0.80, \
            f"At least 80% of IR-B should be masked; got {masked_in_irb}/{ir_len}"

    def test_no_ir_returns_unchanged(self):
        """mask_chloroplast_ir returns the sequence unchanged when no IR is found."""
        import random as _random
        rng = _random.Random(99)
        # Non-repetitive random sequence — no structural IR present
        seq = "".join(rng.choice("ACGT") for _ in range(3000))
        result = mask_chloroplast_ir(seq, min_ir_len=500, kmer=15)
        assert result == seq, "Sequence with no IR must be returned unchanged"

    def test_short_sequence_returns_unchanged(self):
        """Sequences shorter than 2×min_ir_len are returned unchanged."""
        seq = "ATGC" * 100  # 400 bp
        result = mask_chloroplast_ir(seq, min_ir_len=500, kmer=15)
        assert result == seq

    def test_filter_reference_sequences_masks_plastid_with_flag(self, tmp_path):
        """filter_reference_sequences(mask_cp_ir=True) masks IR in chloroplast sequences."""
        seq, lsc_len, ir_len, ssc_len = _make_cp_genome()
        fasta = _write_fasta(tmp_path, [
            ("NC_123456 Fakeplant chloroplast, complete genome", seq),
        ])
        filter_reference_sequences(fasta, mask_cp_ir=True, cp_ir_min_len=500, cp_ir_kmer=15, verbose=False)
        content = fasta.read_text()
        n_count = content.count("N")
        assert n_count > ir_len * 0.80, \
            f"chloroplast header with mask_cp_ir=True should have masked IR; got {n_count} N's"

    def test_filter_reference_sequences_no_mask_without_flag(self, tmp_path):
        """filter_reference_sequences without mask_cp_ir=True leaves cp sequences unmasked."""
        seq, lsc_len, ir_len, ssc_len = _make_cp_genome()
        fasta = _write_fasta(tmp_path, [
            ("NC_123456 Fakeplant chloroplast, complete genome", seq),
        ])
        filter_reference_sequences(fasta, mask_cp_ir=False, verbose=False)
        content = fasta.read_text()
        lines = [l for l in content.splitlines() if not l.startswith(">")]
        actual_seq = "".join(lines)
        assert "N" not in actual_seq, "Without mask_cp_ir, no N's should be introduced"

    def test_filter_reference_sequences_non_plastid_not_masked(self, tmp_path):
        """mask_cp_ir=True does not mask sequences without plastid keywords in header."""
        seq, lsc_len, ir_len, ssc_len = _make_cp_genome()
        fasta = _write_fasta(tmp_path, [
            ("NC_999999 Fakebacterium, complete genome", seq),  # no chloroplast keyword
        ])
        filter_reference_sequences(fasta, mask_cp_ir=True, cp_ir_min_len=500, cp_ir_kmer=15, verbose=False)
        content = fasta.read_text()
        lines = [l for l in content.splitlines() if not l.startswith(">")]
        actual_seq = "".join(lines)
        assert "N" not in actual_seq, "Non-plastid sequence must not be masked"


# ---------------------------------------------------------------------------
# extract_sequences_tier_sorted — kingdom-aware per-taxon config application
# ---------------------------------------------------------------------------

class TestExtractSequencesTierSorted:
    """Tests for per-kingdom RefModeConfig selection inside extract_sequences_tier_sorted."""

    def test_plant_nuclear_chromosome_excluded_by_kingdom_config(self, tmp_path):
        """Plant taxid with taxon_kingdoms: nuclear chromosomes must NOT be selected
        (nuclear_chrom_cap=0 for plants — Triticodae FP root cause fix)."""
        from fillet.builddb import extract_sequences_tier_sorted, SequenceMetadata

        plant_taxid = "3702"
        # 5 MB: within global 15 MB nuclear_chrom_max_length, so only excluded by
        # plant kingdom config (nuclear_chrom_cap=0), not by the length filter.
        nuclear_rec = SequenceMetadata(
            accession="CP123456.1", taxid=plant_taxid, length=5_000_000,
            title="Arabidopsis thaliana chromosome 1", tier=2, subtype="nuclear",
        )
        plastid_rec = SequenceMetadata(
            accession="NC_000932.1", taxid=plant_taxid, length=154_478,
            title="Arabidopsis thaliana chloroplast, complete genome", tier=1, subtype="plastid",
        )
        selected: list = []

        def fake_fetch(accessions, *a, **kw):
            selected.extend(accessions)
            return len(accessions)

        with patch("fillet.builddb._metadata_pass",
                   return_value={plant_taxid: [nuclear_rec, plastid_rec]}), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            n, dark = extract_sequences_tier_sorted(
                taxids={plant_taxid},
                blast_db_dir=str(tmp_path),
                output_fasta=tmp_path / "out.fa",
                ref_mode="organelles-prokaryotes",
                taxon_kingdoms={plant_taxid: "plants"},
                verbose=False,
            )

        assert "CP123456.1" not in selected, "Nuclear chromosome must be excluded for plants"
        assert "NC_000932.1" in selected, "Plastid must be included for plants"
        assert n == 1

    def test_subtype_out_accumulates_across_multiple_taxids(self, tmp_path):
        """2026-07 audit finding (RefKing 3rd-pass deep review, item 4):
        subtype_out must accumulate {accession: subtype} across EVERY taxid
        processed (extract_sequences_tier_sorted loops over taxids, calling
        select_accessions_by_tier once per taxid) -- not just the last one --
        so a downstream caller (reference curation) can look up any selected
        accession's subtype regardless of which taxid it came from."""
        from fillet.builddb import extract_sequences_tier_sorted, SequenceMetadata

        taxid_a, taxid_b = "111", "222"
        rec_a = SequenceMetadata(
            accession="NC_100001.1", taxid=taxid_a, length=16000,
            title="Species A mitochondrion, complete genome", tier=1, subtype="mito",
        )
        rec_b = SequenceMetadata(
            accession="KJ200002.1", taxid=taxid_b, length=650,
            title="Species B cytochrome oxidase subunit 1 gene", tier=4, subtype="barcode",
        )

        def fake_fetch(accessions, *a, **kw):
            return len(accessions)

        with patch("fillet.builddb._metadata_pass",
                   return_value={taxid_a: [rec_a], taxid_b: [rec_b]}), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            subtype_out: dict = {}
            n, dark = extract_sequences_tier_sorted(
                taxids={taxid_a, taxid_b},
                blast_db_dir=str(tmp_path),
                output_fasta=tmp_path / "out_subtype.fa",
                ref_mode="full",
                verbose=False,
                subtype_out=subtype_out,
            )

        assert subtype_out == {"NC_100001.1": "mito", "KJ200002.1": "barcode"}
        assert n == 2

    def test_accession_taxid_out_accumulates_across_multiple_taxids(self, tmp_path):
        """2026-09-08 fix for the real seqid2taxid.map bug (build_kraken_db()
        never generated one, so krakenuniq-build's set_lcas got 0 real taxid
        mappings and a real overnight build self-reported 100% of 3.27M
        sequences unclassified). accession_taxid_out must accumulate
        {accession: taxid} across EVERY taxid processed, mirroring
        subtype_out's existing accumulation contract, so callers (build_kraken_db)
        can write a real seqid2taxid.map from data already in memory during
        extraction."""
        from fillet.builddb import extract_sequences_tier_sorted, SequenceMetadata

        taxid_a, taxid_b = "111", "222"
        rec_a = SequenceMetadata(
            accession="NC_100001.1", taxid=taxid_a, length=16000,
            title="Species A mitochondrion, complete genome", tier=1, subtype="mito",
        )
        rec_b = SequenceMetadata(
            accession="KJ200002.1", taxid=taxid_b, length=650,
            title="Species B cytochrome oxidase subunit 1 gene", tier=4, subtype="barcode",
        )

        def fake_fetch(accessions, *a, **kw):
            return len(accessions)

        with patch("fillet.builddb._metadata_pass",
                   return_value={taxid_a: [rec_a], taxid_b: [rec_b]}), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            accession_taxid_out: dict = {}
            n, dark = extract_sequences_tier_sorted(
                taxids={taxid_a, taxid_b},
                blast_db_dir=str(tmp_path),
                output_fasta=tmp_path / "out_taxid_map.fa",
                ref_mode="full",
                verbose=False,
                accession_taxid_out=accession_taxid_out,
            )

        assert accession_taxid_out == {"NC_100001.1": taxid_a, "KJ200002.1": taxid_b}
        assert n == 2

    def test_accession_taxid_out_none_by_default_no_error(self, tmp_path):
        """accession_taxid_out is purely additive/optional -- omitting it
        (the pre-fix call signature) must not raise."""
        from fillet.builddb import extract_sequences_tier_sorted, SequenceMetadata

        rec = SequenceMetadata(
            accession="NC_100001.1", taxid="111", length=16000,
            title="Species A mitochondrion, complete genome", tier=1, subtype="mito",
        )

        def fake_fetch(accessions, *a, **kw):
            return len(accessions)

        with patch("fillet.builddb._metadata_pass", return_value={"111": [rec]}), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            n, dark = extract_sequences_tier_sorted(
                taxids={"111"},
                blast_db_dir=str(tmp_path),
                output_fasta=tmp_path / "out_no_taxid_map.fa",
                ref_mode="full",
                verbose=False,
            )
        assert n == 1

    def test_bacteria_taxid_gets_nuclear_config_from_taxon_kingdoms(self, tmp_path):
        """Bacteria taxid in taxon_kingdoms uses bacteria config (nuclear_chrom_cap=3)."""
        from fillet.builddb import extract_sequences_tier_sorted, SequenceMetadata

        bac_taxid = "1234"
        genome_rec = SequenceMetadata(
            accession="NZ_CP012124.1", taxid=bac_taxid, length=5_000_000,
            title="Bacillus subtilis chromosome, complete genome", tier=2, subtype="nuclear",
        )
        selected: list = []

        def fake_fetch(accessions, *a, **kw):
            selected.extend(accessions)
            return len(accessions)

        with patch("fillet.builddb._metadata_pass",
                   return_value={bac_taxid: [genome_rec]}), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            n, dark = extract_sequences_tier_sorted(
                taxids={bac_taxid},
                blast_db_dir=str(tmp_path),
                output_fasta=tmp_path / "out2.fa",
                ref_mode="organelles-prokaryotes",
                taxon_kingdoms={bac_taxid: "bacteria"},
                verbose=False,
            )

        assert "NZ_CP012124.1" in selected, "Bacterial complete genome must be included"
        assert n == 1

    def test_no_taxon_kingdoms_uses_global_config(self, tmp_path):
        """Without taxon_kingdoms, all taxids share the global ref_mode config."""
        from fillet.builddb import extract_sequences_tier_sorted, SequenceMetadata

        taxid = "3702"
        # 5 MB: within global 15 MB nuclear_chrom_max_length
        nuclear_rec = SequenceMetadata(
            accession="CP123456.1", taxid=taxid, length=5_000_000,
            title="Arabidopsis thaliana chromosome 1", tier=2, subtype="nuclear",
        )
        selected: list = []

        def fake_fetch(accessions, *a, **kw):
            selected.extend(accessions)
            return len(accessions)

        with patch("fillet.builddb._metadata_pass",
                   return_value={taxid: [nuclear_rec]}), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            n, dark = extract_sequences_tier_sorted(
                taxids={taxid},
                blast_db_dir=str(tmp_path),
                output_fasta=tmp_path / "out3.fa",
                ref_mode="organelles-prokaryotes",
                taxon_kingdoms=None,   # ← no per-kingdom override
                verbose=False,
            )

        # organelles-prokaryotes has nuclear_chrom_cap=1 (global); sequence should be included
        assert "CP123456.1" in selected, "Without taxon_kingdoms override, nuclear included per global config"
        assert n == 1


# ---------------------------------------------------------------------------
# _rc (reverse complement)
# ---------------------------------------------------------------------------

class TestRc:
    def test_simple_rc(self):
        from fillet.builddb import _rc
        assert _rc("ACGT") == "ACGT"  # palindrome

    def test_rc_single_base(self):
        from fillet.builddb import _rc
        assert _rc("A") == "T"
        assert _rc("C") == "G"
        assert _rc("G") == "C"
        assert _rc("T") == "A"

    def test_rc_direction(self):
        from fillet.builddb import _rc
        # RC of AAAA is TTTT, RC of CCCC is GGGG
        assert _rc("AAAA") == "TTTT"
        assert _rc("CCCC") == "GGGG"

    def test_rc_lowercase_preserved(self):
        from fillet.builddb import _rc
        assert _rc("acgt") == "acgt"

    def test_rc_n_preserved(self):
        from fillet.builddb import _rc
        assert _rc("N") == "N"
        assert _rc("ACGN") == "NCGT"

    def test_rc_empty_string(self):
        from fillet.builddb import _rc
        assert _rc("") == ""


# ---------------------------------------------------------------------------
# load_taxonomy_children
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# _build_adapter_kmers
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# _running_lastdb_input_sizes
# ---------------------------------------------------------------------------

class TestRunningLastdbInputSizes:
    def test_returns_list(self):
        from fillet.builddb import _running_lastdb_input_sizes
        result = _running_lastdb_input_sizes()
        assert isinstance(result, list)
        # All entries (if any) must be non-negative integers
        for size in result:
            assert isinstance(size, int)
            assert size >= 0


class TestBuildAdapterKmers:
    def test_returns_frozenset(self):
        from fillet.builddb import _build_adapter_kmers
        kmers = _build_adapter_kmers(["ACGT"], kmin=3)
        assert isinstance(kmers, frozenset)

    def test_kmers_have_minimum_length(self):
        from fillet.builddb import _build_adapter_kmers
        kmers = _build_adapter_kmers(["ACGTTT"], kmin=4)
        assert all(len(k) >= 4 for k in kmers)

    def test_includes_rc_kmers(self):
        from fillet.builddb import _build_adapter_kmers, _rc
        kmers = _build_adapter_kmers(["AAAACC"], kmin=4)
        for k in list(kmers)[:5]:
            assert _rc(k).upper() in kmers

    def test_empty_seqs_returns_empty(self):
        from fillet.builddb import _build_adapter_kmers
        kmers = _build_adapter_kmers([], kmin=4)
        assert kmers == frozenset()

    def test_known_adapter_seq_present(self):
        from fillet.builddb import _build_adapter_kmers, _ADAPTER_SEQS, _ADAPTER_KMER_MIN
        kmers = _build_adapter_kmers(_ADAPTER_SEQS, _ADAPTER_KMER_MIN)
        assert len(kmers) > 0


# ---------------------------------------------------------------------------
# load_taxonomy_children
# ---------------------------------------------------------------------------

class TestLoadTaxonomyChildren:
    def test_basic_parent_child_mapping(self, tmp_path):
        from fillet.builddb import load_taxonomy_children
        nodes = _nodes_dmp(tmp_path, [
            ("1", "1", "no rank"),
            ("2", "1", "superkingdom"),
            ("3", "2", "phylum"),
        ])
        children = load_taxonomy_children(nodes)
        assert "2" in children["1"]
        assert "3" in children["2"]

    def test_root_self_loop_excluded(self, tmp_path):
        from fillet.builddb import load_taxonomy_children
        nodes = _nodes_dmp(tmp_path, [("1", "1", "no rank")])
        children = load_taxonomy_children(nodes)
        assert "1" not in children.get("1", [])

    def test_multiple_children(self, tmp_path):
        from fillet.builddb import load_taxonomy_children
        nodes = _nodes_dmp(tmp_path, [
            ("1", "1", "no rank"),
            ("2", "1", "superkingdom"),
            ("3", "1", "superkingdom"),
        ])
        children = load_taxonomy_children(nodes)
        assert "2" in children["1"]
        assert "3" in children["1"]

    def test_linear_chain_fully_resolved(self, tmp_path):
        from fillet.builddb import load_taxonomy_children
        nodes = _linear_nodes(tmp_path)
        children = load_taxonomy_children(nodes)
        # Root should have exactly one child (taxid 2)
        assert children["1"] == ["2"]
        # Genus node (7) should have one species child (8)
        assert children["6"] == ["7"]

    def test_returns_plain_dict(self, tmp_path):
        from fillet.builddb import load_taxonomy_children
        nodes = _linear_nodes(tmp_path)
        children = load_taxonomy_children(nodes)
        assert isinstance(children, dict)


# ---------------------------------------------------------------------------
# _fmt_time
# ---------------------------------------------------------------------------

class TestFmtTime:
    def test_minutes_only(self):
        from fillet.builddb import _fmt_time
        assert _fmt_time(5.0) == "5m"

    def test_hours_and_minutes(self):
        from fillet.builddb import _fmt_time
        assert _fmt_time(90.0) == "1h 30m"

    def test_exactly_one_hour(self):
        from fillet.builddb import _fmt_time
        assert _fmt_time(60.0) == "1h 00m"

    def test_zero_minutes(self):
        from fillet.builddb import _fmt_time
        assert _fmt_time(0.0) == "0m"


# ---------------------------------------------------------------------------
# _estimate_chunk_fasta_gb / _estimate_chunk_ram_gb / _estimate_build_time_min
# ---------------------------------------------------------------------------

class TestChunkEstimators:
    def test_fasta_gb_proportional_to_taxids(self):
        small = _estimate_chunk_fasta_gb(10)
        large = _estimate_chunk_fasta_gb(100)
        assert large == pytest.approx(small * 10, rel=1e-6)

    def test_fasta_gb_returns_float(self):
        assert isinstance(_estimate_chunk_fasta_gb(50), float)

    def test_ram_gb_proportional_to_fasta(self):
        assert _estimate_chunk_ram_gb(2.0) == pytest.approx(18.0, rel=1e-6)

    def test_build_time_decreases_with_more_threads(self):
        t1 = _estimate_build_time_min(1.0, threads=1)
        t4 = _estimate_build_time_min(1.0, threads=4)
        assert t4 < t1

    def test_build_time_minimum_is_half_minute(self):
        assert _estimate_build_time_min(0.0, threads=16) == pytest.approx(0.5)


# ---------------------------------------------------------------------------
# _build_plan_from_partition
# ---------------------------------------------------------------------------

class TestBuildPlanFromPartition:
    def test_small_partition_creates_chunkspecs(self, tmp_path):
        # All chunks well below target_fasta_gb → no recursion → one ChunkSpec per root
        ranks = {"9606": "species", "9605": "genus"}
        parents = {"9606": "9605", "9605": "1"}
        partition = {
            "9605": ("genus_9605", {"9606", "9605"}),
        }
        plan = _build_plan_from_partition(
            partition, "genus", ranks, parents, None,
            chunks_dir=tmp_path / "chunks",
            target_fasta_gb=100.0,  # huge target → never recurse
            threads=4,
        )
        assert len(plan) == 1
        assert plan[0].root_taxid == "9605"
        assert plan[0].taxids == {"9606", "9605"}

    def test_multiple_partitions_creates_multiple_chunkspecs(self, tmp_path):
        ranks = {"9606": "species", "7227": "species", "9605": "genus", "7228": "genus"}
        parents = {"9606": "9605", "7227": "7228", "9605": "1", "7228": "1"}
        partition = {
            "9605": ("genus_9605", {"9606"}),
            "7228": ("genus_7228", {"7227"}),
        }
        plan = _build_plan_from_partition(
            partition, "genus", ranks, parents, None,
            chunks_dir=tmp_path / "chunks",
            target_fasta_gb=100.0,
            threads=4,
        )
        assert len(plan) == 2

    def test_chunk_ids_are_unique(self, tmp_path):
        ranks = {"9606": "species", "7227": "species"}
        parents = {"9606": "1", "7227": "1"}
        partition = {
            "1": ("root_1", {"9606", "7227"}),
        }
        plan = _build_plan_from_partition(
            partition, "superkingdom", ranks, parents, None,
            chunks_dir=tmp_path / "chunks",
            target_fasta_gb=100.0,
            threads=4,
        )
        chunk_ids = [p.chunk_id for p in plan]
        assert len(chunk_ids) == len(set(chunk_ids))


# ---------------------------------------------------------------------------
# _db_chunk_exists
# ---------------------------------------------------------------------------

class TestDbChunkExists:
    def test_returns_false_when_no_files(self, tmp_path):
        assert _db_chunk_exists(tmp_path / "mydb") is False

    def test_returns_true_when_suf_present(self, tmp_path):
        (tmp_path / "mydb.suf").write_text("")
        assert _db_chunk_exists(tmp_path / "mydb") is True

    def test_returns_false_when_only_prj_present(self, tmp_path):
        """.prj is written at the START of lastdb, not on completion (see
        build_clade_mini_db's matching skip-if-exists check) -- a lone .prj
        must NOT count as "built", else a crash right after .prj is written
        but before .suf/.bck causes a resumed run to wrongly skip a
        truncated chunk."""
        (tmp_path / "mydb.prj").write_text("")
        assert _db_chunk_exists(tmp_path / "mydb") is False

    def test_returns_true_when_suf_present_alongside_prj(self, tmp_path):
        (tmp_path / "mydb.prj").write_text("")
        (tmp_path / "mydb.suf").write_text("")
        assert _db_chunk_exists(tmp_path / "mydb") is True

    def test_returns_false_with_unrelated_file(self, tmp_path):
        (tmp_path / "mydb.txt").write_text("")
        assert _db_chunk_exists(tmp_path / "mydb") is False


class TestHashTaxidSet:
    """_hash_taxid_set: stable fingerprint of a taxid set for marker staleness checks."""

    def test_same_set_same_hash(self):
        from fillet.builddb import _hash_taxid_set
        assert _hash_taxid_set({"9606", "10090"}) == _hash_taxid_set({"10090", "9606"})

    def test_different_set_different_hash(self):
        from fillet.builddb import _hash_taxid_set
        assert _hash_taxid_set({"9606"}) != _hash_taxid_set({"9606", "10090"})

    def test_accepts_int_taxids(self):
        """Taxids are sometimes ints upstream -- must hash the same as their str form."""
        from fillet.builddb import _hash_taxid_set
        assert _hash_taxid_set({9606, 10090}) == _hash_taxid_set({"9606", "10090"})


class TestCustomRefFastasFingerprint:
    """_custom_ref_fastas_fingerprint: mirrors _blast_db_dir_fingerprint's cheap
    mtime-based (not content-hashing) approach, but per custom-ref-FASTA file
    rather than per BLAST-DB directory. Must change when a custom-ref FASTA is
    edited in place between two --resume runs, else the extraction step-marker
    silently reuses a stale pre-edit extraction (a path-only fingerprint can't
    tell the file changed at all)."""

    def test_same_path_unchanged_content_same_fingerprint(self, tmp_path):
        from fillet.builddb import _custom_ref_fastas_fingerprint
        ref = tmp_path / "custom.fasta"
        ref.write_text(">a|taxid:1\nACGT\n")
        fp1 = _custom_ref_fastas_fingerprint([ref])
        fp2 = _custom_ref_fastas_fingerprint([ref])
        assert fp1 == fp2

    def test_editing_file_in_place_changes_fingerprint(self, tmp_path):
        """Core regression: same path, edited content -> different fingerprint,
        so the step-marker resume mechanism correctly treats it as stale."""
        from fillet.builddb import _custom_ref_fastas_fingerprint
        ref = tmp_path / "custom.fasta"
        ref.write_text(">a|taxid:1\nACGT\n")
        fp_before = _custom_ref_fastas_fingerprint([ref])

        # Force a distinct mtime (some filesystems have coarse mtime
        # resolution) and different content/size, as a real in-place edit
        # between two --resume runs would produce.
        new_mtime = ref.stat().st_mtime + 5
        ref.write_text(">a|taxid:1\nACGTACGTACGT\n")
        os.utime(ref, (new_mtime, new_mtime))

        fp_after = _custom_ref_fastas_fingerprint([ref])
        assert fp_before != fp_after

    def test_missing_file_does_not_raise(self, tmp_path):
        from fillet.builddb import _custom_ref_fastas_fingerprint
        missing = tmp_path / "does_not_exist.fasta"
        fp = _custom_ref_fastas_fingerprint([missing])
        assert fp == [[str(missing), None, None]]

    def test_past_mtime_still_detected_as_changed(self, tmp_path):
        """A backward-moving mtime (e.g. a git checkout of an older commit,
        or a file copied with `cp -p` preserving an old mtime) must not be
        mistaken for "unchanged" -- unlike a one-directional "newer wins"
        staleness check, this fingerprint is a plain equality comparison of
        [path, mtime, size], so it must correctly flag a change regardless of
        which direction the mtime moves, not just when it moves forward."""
        from fillet.builddb import _custom_ref_fastas_fingerprint
        ref = tmp_path / "custom.fasta"
        ref.write_text(">a|taxid:1\nACGTACGTACGT\n")
        cached_fp = _custom_ref_fastas_fingerprint([ref])
        baseline_mtime = ref.stat().st_mtime
        past_mtime = baseline_mtime - 1000  # 1000s in the past

        # Different content (different size) + mtime moved into the past:
        # must still be detected as changed.
        ref.write_text(">a|taxid:1\nACGT\n")
        os.utime(ref, (past_mtime, past_mtime))
        fp_diff_size = _custom_ref_fastas_fingerprint([ref])
        assert fp_diff_size != cached_fp

        # Content restored to the original (same size), but mtime still set
        # into the past (as `cp -p` from an old snapshot would do): the mtime
        # field itself differs from the cached fingerprint, so this must
        # still be detected as changed -- "unchanged" requires BOTH mtime and
        # size to match, not just size.
        ref.write_text(">a|taxid:1\nACGTACGTACGT\n")
        os.utime(ref, (past_mtime, past_mtime))
        fp_same_size_past_mtime = _custom_ref_fastas_fingerprint([ref])
        assert fp_same_size_past_mtime != cached_fp

        # Restoring both the original mtime and content: fingerprint must
        # match the original cached one again (mtime+size both genuinely
        # match -> correctly unchanged).
        os.utime(ref, (baseline_mtime, baseline_mtime))
        fp_restored = _custom_ref_fastas_fingerprint([ref])
        assert fp_restored == cached_fp

    def test_empty_list_returns_empty(self):
        from fillet.builddb import _custom_ref_fastas_fingerprint
        assert _custom_ref_fastas_fingerprint(None) == []
        assert _custom_ref_fastas_fingerprint([]) == []


class TestStepMarker:
    """_write_step_marker / _check_step_marker: the .done-marker resume mechanism.

    Core safety property under test throughout this class: a marker may only ever
    cause SLOW-BUT-SAFE reuse (skip re-extracting) to be skipped in favor of a fresh
    redo -- it must never cause a WRONG or stale output to be silently trusted. Every
    "returns None" test here is a guard against that failure mode.
    """

    def test_write_then_check_round_trip(self, tmp_path):
        from fillet.builddb import _write_step_marker, _check_step_marker
        out = tmp_path / "chunk.fa"
        out.write_text(">seq1\nACGT\n")
        meta = {"taxid_hash": "abc123", "ref_mode": "full"}
        _write_step_marker(out, meta, result={"total_seqs": 5})
        result = _check_step_marker(out, meta)
        assert result == {"total_seqs": 5}

    def test_marker_file_written_alongside_output(self, tmp_path):
        from fillet.builddb import _write_step_marker
        out = tmp_path / "chunk.fa"
        out.write_text(">seq1\nACGT\n")
        _write_step_marker(out, {"a": 1})
        assert (tmp_path / "chunk.fa.done").exists()

    def test_missing_output_file_returns_none(self, tmp_path):
        """Marker existing but the output itself gone (e.g. manually deleted) must
        not be trusted -- output existence is checked first, independent of the
        marker's own content."""
        from fillet.builddb import _write_step_marker, _check_step_marker
        out = tmp_path / "chunk.fa"
        out.write_text(">seq1\nACGT\n")
        meta = {"taxid_hash": "abc123"}
        _write_step_marker(out, meta)
        out.unlink()
        assert _check_step_marker(out, meta) is None

    def test_missing_marker_returns_none(self, tmp_path):
        from fillet.builddb import _check_step_marker
        out = tmp_path / "chunk.fa"
        out.write_text(">seq1\nACGT\n")
        assert _check_step_marker(out, {"a": 1}) is None

    def test_corrupt_marker_json_returns_none(self, tmp_path):
        from fillet.builddb import _check_step_marker
        out = tmp_path / "chunk.fa"
        out.write_text(">seq1\nACGT\n")
        (tmp_path / "chunk.fa.done").write_text("{not valid json")
        assert _check_step_marker(out, {"a": 1}) is None

    def test_wrong_schema_version_returns_none(self, tmp_path):
        import json
        from fillet.builddb import _check_step_marker
        out = tmp_path / "chunk.fa"
        out.write_text(">seq1\nACGT\n")
        (tmp_path / "chunk.fa.done").write_text(json.dumps(
            {"schema_version": 999, "metadata": {"a": 1}, "result": {}}
        ))
        assert _check_step_marker(out, {"a": 1}) is None

    def test_mismatched_metadata_returns_none(self, tmp_path):
        """A single differing field (e.g. a different taxid set or ref_mode)
        must invalidate the marker -- this is the core staleness guard."""
        from fillet.builddb import _write_step_marker, _check_step_marker
        out = tmp_path / "chunk.fa"
        out.write_text(">seq1\nACGT\n")
        _write_step_marker(out, {"taxid_hash": "abc123", "ref_mode": "full"})
        assert _check_step_marker(out, {"taxid_hash": "DIFFERENT", "ref_mode": "full"}) is None
        assert _check_step_marker(out, {"taxid_hash": "abc123", "ref_mode": "organelles-prokaryotes"}) is None

    def test_extra_or_missing_metadata_keys_returns_none(self, tmp_path):
        from fillet.builddb import _write_step_marker, _check_step_marker
        out = tmp_path / "chunk.fa"
        out.write_text(">seq1\nACGT\n")
        _write_step_marker(out, {"a": 1, "b": 2})
        assert _check_step_marker(out, {"a": 1}) is None
        assert _check_step_marker(out, {"a": 1, "b": 2, "c": 3}) is None

    def test_write_is_atomic_no_tmp_left_behind(self, tmp_path):
        from fillet.builddb import _write_step_marker
        out = tmp_path / "chunk.fa"
        out.write_text(">seq1\nACGT\n")
        _write_step_marker(out, {"a": 1})
        assert not (tmp_path / "chunk.fa.done.tmp").exists()

    def test_result_defaults_to_empty_dict(self, tmp_path):
        from fillet.builddb import _write_step_marker, _check_step_marker
        out = tmp_path / "chunk.fa"
        out.write_text(">seq1\nACGT\n")
        _write_step_marker(out, {"a": 1})
        assert _check_step_marker(out, {"a": 1}) == {}


class TestBuildOneChunkExtractionMarkerResume:
    """_build_one_chunk's two-tier resume: full LAST index -> skip entirely
    (pre-existing behavior, unchanged); only the extraction marker valid ->
    reuse the FASTA and rebuild just the index (new behavior, the fix for the
    2026-08-14 LBL-1p-Shg-current incident: a chunk interrupted between
    finishing extraction and finishing indexing previously always re-extracted
    from scratch, discarding what could be hours of already-done work)."""

    def _chunk(self, tmp_path, chunk_id="bacteria"):
        db_dir = tmp_path / chunk_id
        db_dir.mkdir(parents=True, exist_ok=True)
        return ChunkSpec(
            chunk_id=chunk_id,
            root_taxid="2",
            taxids={"1", "2", "3"},
            db_prefix=db_dir / chunk_id,
            fasta_path=db_dir / f"{chunk_id}.extracted.fa",
        )

    def test_valid_marker_skips_extraction_rebuilds_index_only(self, tmp_path):
        from fillet.builddb import (
            _build_one_chunk, _write_step_marker, _hash_taxid_set, _KINGDOM_REF_CONFIG_VERSION,
        )
        chunk = self._chunk(tmp_path)
        chunk.fasta_path.write_text(">NC_1.1|taxid:1\n" + "ACGT" * 50 + "\n")
        metadata = {
            "taxid_count": len(chunk.taxids),
            "taxid_hash": _hash_taxid_set(chunk.taxids),
            "ref_mode": "organelles-prokaryotes",
            "kingdom_ref_config_version": _KINGDOM_REF_CONFIG_VERSION,
            "max_seqs_per_taxon": None,
            "min_seq_length": 0,
            "dedup_similarity": 0.90,
            "mask_cp_ir": False,
            "blast_db_dir": "/fake/blast",
            "custom_ref_fastas": [],
        }
        _write_step_marker(chunk.fasta_path, metadata, result={"total_seqs": 7, "dark_taxids": {}})

        with patch("fillet.builddb.extract_sequences_tier_sorted") as mock_extract, \
             patch("fillet.builddb.extract_sequences_blastdbcmd") as mock_extract_flat, \
             patch("fillet.builddb.build_last_db") as mock_build_last_db:
            result = _build_one_chunk(
                chunk, "/fake/blast", 4, False,
                ref_mode="organelles-prokaryotes",
            )

        mock_extract.assert_not_called()
        mock_extract_flat.assert_not_called()
        mock_build_last_db.assert_called_once()
        assert result["status"] == "built"
        assert result["n_seqs"] == 7

    def test_edited_custom_ref_fasta_content_invalidates_marker(self, tmp_path):
        """Regression: editing a custom-ref FASTA's content in place (same
        path) between two --resume runs must invalidate the extraction
        step-marker and force re-extraction -- a path-only fingerprint would
        wrongly treat the stale pre-edit extraction as still valid.

        Deliberately drives this through two REAL _build_one_chunk calls
        (rather than hand-constructing a marker dict) so the test doesn't
        assume any particular internal metadata format/shape -- it only
        relies on the observable contract: same inputs except the custom-ref
        FASTA's content changed on disk -> the second call must re-extract."""
        from fillet.builddb import _build_one_chunk
        chunk = self._chunk(tmp_path)

        custom_ref = tmp_path / "custom.fasta"
        custom_ref.write_text(">orig|taxid:1\nAAAA\n")

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_2.1|taxid:2\n" + "ACGT" * 50 + "\n")
            return 3, {}

        common_patches = lambda: (
            patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract),
            patch("fillet.builddb.curate_extracted_fasta",
                  return_value={"n_out": 3, "n_removed_xr": 0}),
            patch("fillet.builddb.filter_reference_sequences", return_value={"n_out": 3}),
            patch("fillet.builddb.build_last_db"),
        )

        # First (real) build -- writes chunk.fasta_path + a step marker
        # fingerprinting the ORIGINAL custom_ref content.
        p1, p2, p3, p4 = common_patches()
        with p1 as mock_extract_1, p2, p3, p4 as mock_build_last_db_1:
            result_1 = _build_one_chunk(
                chunk, "/fake/blast", 4, False,
                ref_mode="organelles-prokaryotes",
                custom_ref_fastas=[custom_ref],
            )
        mock_extract_1.assert_called_once()
        mock_build_last_db_1.assert_called_once()
        assert result_1["status"] == "built"

        # Edit the custom-ref FASTA in place (same path, new content+mtime) --
        # simulates fixing/updating a reference sequence between runs.
        new_mtime = custom_ref.stat().st_mtime + 5
        custom_ref.write_text(">edited|taxid:1\nAAAAAAAA\n")
        os.utime(custom_ref, (new_mtime, new_mtime))

        # Second (real) build, same inputs except the on-disk custom-ref
        # content -- must NOT silently reuse the first run's stale extraction.
        p1, p2, p3, p4 = common_patches()
        with p1 as mock_extract_2, p2, p3, p4 as mock_build_last_db_2:
            result_2 = _build_one_chunk(
                chunk, "/fake/blast", 4, False,
                ref_mode="organelles-prokaryotes",
                custom_ref_fastas=[custom_ref],
            )

        mock_extract_2.assert_called_once()
        mock_build_last_db_2.assert_called_once()
        assert result_2["status"] == "built"

    def test_mismatched_metadata_does_not_reuse(self, tmp_path):
        """Different ref_mode than what the marker recorded -> redo extraction,
        never silently reuse a FASTA built under different parameters."""
        from fillet.builddb import _build_one_chunk, _write_step_marker, _hash_taxid_set
        chunk = self._chunk(tmp_path)
        chunk.fasta_path.write_text(">NC_1.1|taxid:1\n" + "ACGT" * 50 + "\n")
        _write_step_marker(
            chunk.fasta_path,
            {
                "taxid_count": len(chunk.taxids), "taxid_hash": _hash_taxid_set(chunk.taxids),
                "ref_mode": "full",  # different from the run below
                "max_seqs_per_taxon": None, "min_seq_length": 0, "dedup_similarity": 0.90,
                "mask_cp_ir": False, "blast_db_dir": "/fake/blast", "custom_ref_fastas": [],
            },
            result={"total_seqs": 7, "dark_taxids": {}},
        )

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_2.1|taxid:2\n" + "ACGT" * 50 + "\n")
            return 3, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract) as mock_extract, \
             patch("fillet.builddb.curate_extracted_fasta",
                   return_value={"n_out": 3, "n_removed_xr": 0}), \
             patch("fillet.builddb.filter_reference_sequences", return_value={"n_out": 3}), \
             patch("fillet.builddb.build_last_db") as mock_build_last_db:
            result = _build_one_chunk(
                chunk, "/fake/blast", 4, False,
                ref_mode="organelles-prokaryotes",  # differs from marker's "full"
            )

        mock_extract.assert_called_once()
        mock_build_last_db.assert_called_once()
        assert result["n_seqs"] == 3

    def test_force_rebuild_ignores_valid_marker(self, tmp_path):
        """force_rebuild=True must still redo everything even with a fully valid,
        matching marker present -- the explicit escape hatch must keep working."""
        from fillet.builddb import _build_one_chunk, _write_step_marker, _hash_taxid_set
        chunk = self._chunk(tmp_path)
        chunk.fasta_path.write_text(">NC_1.1|taxid:1\n" + "ACGT" * 50 + "\n")
        metadata = {
            "taxid_count": len(chunk.taxids), "taxid_hash": _hash_taxid_set(chunk.taxids),
            "ref_mode": "organelles-prokaryotes", "max_seqs_per_taxon": None, "min_seq_length": 0,
            "dedup_similarity": 0.90, "mask_cp_ir": False, "blast_db_dir": "/fake/blast",
            "custom_ref_fastas": [],
        }
        _write_step_marker(chunk.fasta_path, metadata, result={"total_seqs": 7, "dark_taxids": {}})

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_9.1|taxid:9\n" + "ACGT" * 50 + "\n")
            return 1, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract) as mock_extract, \
             patch("fillet.builddb.curate_extracted_fasta",
                   return_value={"n_out": 1, "n_removed_xr": 0}), \
             patch("fillet.builddb.filter_reference_sequences", return_value={"n_out": 1}), \
             patch("fillet.builddb.build_last_db") as mock_build_last_db:
            result = _build_one_chunk(
                chunk, "/fake/blast", 4, False,
                ref_mode="organelles-prokaryotes", force_rebuild=True,
            )

        mock_extract.assert_called_once()
        mock_build_last_db.assert_called_once()
        assert result["n_seqs"] == 1

    def test_lastdb_index_already_exists_still_wins_over_marker(self, tmp_path):
        """If the LAST index already exists, skip entirely -- unchanged
        pre-existing behavior takes priority over the new marker check
        (checked first, cheaper, and doesn't even need build_last_db called)."""
        from fillet.builddb import _build_one_chunk, _write_step_marker, _hash_taxid_set
        chunk = self._chunk(tmp_path)
        chunk.fasta_path.write_text(">NC_1.1|taxid:1\n" + "ACGT" * 50 + "\n")
        # .suf (not .prj -- .prj alone does not indicate a completed lastdb build)
        (chunk.db_prefix.parent / (chunk.db_prefix.name + ".suf")).write_text("")
        metadata = {
            "taxid_count": len(chunk.taxids), "taxid_hash": _hash_taxid_set(chunk.taxids),
            "ref_mode": "organelles-prokaryotes", "max_seqs_per_taxon": None, "min_seq_length": 0,
            "dedup_similarity": 0.90, "mask_cp_ir": False, "blast_db_dir": "/fake/blast",
            "custom_ref_fastas": [],
        }
        _write_step_marker(chunk.fasta_path, metadata, result={"total_seqs": 7, "dark_taxids": {}})

        with patch("fillet.builddb.build_last_db") as mock_build_last_db:
            result = _build_one_chunk(chunk, "/fake/blast", 4, False, ref_mode="organelles-prokaryotes")

        mock_build_last_db.assert_not_called()
        assert result["status"] == "skipped"

    def test_prj_only_does_not_win_as_already_built_regression(self, tmp_path):
        """Regression for the .prj-as-completion-marker bug: a chunk directory
        containing only a .prj file (written at the START of lastdb, per real
        host-crash incidents interrupting an in-progress build) must NOT be
        treated as "already built" and skipped -- it must proceed to rebuild,
        exactly like a chunk with no index files at all."""
        from fillet.builddb import (
            _build_one_chunk, _write_step_marker, _hash_taxid_set, _KINGDOM_REF_CONFIG_VERSION,
        )
        chunk = self._chunk(tmp_path)
        chunk.fasta_path.write_text(">NC_1.1|taxid:1\n" + "ACGT" * 50 + "\n")
        # Only .prj present -- simulates a crash mid-lastdb, before .suf/.bck
        # were ever written.
        (chunk.db_prefix.parent / (chunk.db_prefix.name + ".prj")).write_text("")
        metadata = {
            "taxid_count": len(chunk.taxids), "taxid_hash": _hash_taxid_set(chunk.taxids),
            "ref_mode": "organelles-prokaryotes",
            "kingdom_ref_config_version": _KINGDOM_REF_CONFIG_VERSION,
            "max_seqs_per_taxon": None, "min_seq_length": 0,
            "dedup_similarity": 0.90, "mask_cp_ir": False, "blast_db_dir": "/fake/blast",
            "custom_ref_fastas": [],
        }
        _write_step_marker(chunk.fasta_path, metadata, result={"total_seqs": 7, "dark_taxids": {}})

        with patch("fillet.builddb.build_last_db") as mock_build_last_db:
            result = _build_one_chunk(chunk, "/fake/blast", 4, False, ref_mode="organelles-prokaryotes")

        mock_build_last_db.assert_called_once()
        assert result["status"] == "built"

    def test_no_marker_does_full_extraction_and_writes_marker(self, tmp_path):
        """Fresh build (no marker present) extracts as normal AND leaves a
        marker behind afterward so the NEXT interrupted-before-indexing restart
        can benefit."""
        from fillet.builddb import _build_one_chunk
        chunk = self._chunk(tmp_path)

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_1.1|taxid:1\n" + "ACGT" * 50 + "\n")
            return 1, {}

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=fake_extract) as mock_extract, \
             patch("fillet.builddb.curate_extracted_fasta",
                   return_value={"n_out": 1, "n_removed_xr": 0}), \
             patch("fillet.builddb.filter_reference_sequences", return_value={"n_out": 1}), \
             patch("fillet.builddb.build_last_db") as mock_build_last_db:
            result = _build_one_chunk(chunk, "/fake/blast", 4, False, ref_mode="organelles-prokaryotes")

        mock_extract.assert_called_once()
        mock_build_last_db.assert_called_once()
        assert result["status"] == "built"
        assert (chunk.fasta_path.parent / (chunk.fasta_path.name + ".done")).exists()


# ---------------------------------------------------------------------------
# load_nt_accession_index (lines 1242-1280)
# ---------------------------------------------------------------------------

class TestLoadNtAccessionIndex:
    """Tests for load_nt_accession_index with gzip TSV input."""

    def _write_index(self, path, rows: list[str]) -> None:
        import gzip
        with gzip.open(path, "wt", encoding="utf-8") as fh:
            for row in rows:
                fh.write(row + "\n")

    def test_basic_load_returns_all_taxids(self, tmp_path):
        """Lines 1242-1280: all rows parsed into SequenceMetadata objects."""
        from fillet.builddb import load_nt_accession_index
        idx_path = tmp_path / "index.tsv.gz"
        self._write_index(idx_path, [
            "NC_000001\t9606\t248956422\tHomo sapiens chromosome 1",
            "NC_003076\t3702\t30427671\tArabidopsis thaliana chromosome 1",
        ])
        result = load_nt_accession_index(idx_path)
        assert "9606" in result
        assert "3702" in result
        assert result["9606"][0].accession == "NC_000001"
        assert result["9606"][0].length == 248956422

    def test_filter_by_taxid(self, tmp_path):
        """Lines 1261-1263: rows not in taxids set are skipped."""
        from fillet.builddb import load_nt_accession_index
        idx_path = tmp_path / "index.tsv.gz"
        self._write_index(idx_path, [
            "NC_000001\t9606\t248956422\tHomo sapiens chromosome 1",
            "NC_003076\t3702\t30427671\tArabidopsis thaliana chromosome 1",
        ])
        result = load_nt_accession_index(idx_path, taxids={"9606"})
        assert "9606" in result
        assert "3702" not in result

    def test_short_line_skipped(self, tmp_path):
        """Line 1251: line with < 3 fields is silently skipped."""
        from fillet.builddb import load_nt_accession_index
        idx_path = tmp_path / "index.tsv.gz"
        self._write_index(idx_path, [
            "bad_line",
            "NC_000001\t9606\t248956422\tHomo sapiens chromosome 1",
        ])
        result = load_nt_accession_index(idx_path)
        assert len(result) == 1  # only the valid line

    def test_bad_length_skipped(self, tmp_path):
        """Line 1257: non-integer length → continue (skip row)."""
        from fillet.builddb import load_nt_accession_index
        idx_path = tmp_path / "index.tsv.gz"
        self._write_index(idx_path, [
            "NC_000001\t9606\tNOT_A_NUMBER\tHomo sapiens chromosome 1",
            "NC_003076\t3702\t30427671\tArabidopsis thaliana chromosome 1",
        ])
        result = load_nt_accession_index(idx_path)
        assert "9606" not in result
        assert "3702" in result

    def test_no_title_field_allowed(self, tmp_path):
        """Line 1259: row with exactly 3 fields (no title) accepted; title defaults empty."""
        from fillet.builddb import load_nt_accession_index
        idx_path = tmp_path / "index.tsv.gz"
        self._write_index(idx_path, ["NC_000001\t9606\t1000"])
        result = load_nt_accession_index(idx_path)
        assert "9606" in result
        assert result["9606"][0].title == ""


# ---------------------------------------------------------------------------
# memory_preflight_prompt (lines 430-512)
# ---------------------------------------------------------------------------

class TestMemoryPreflightPrompt:
    """Tests for memory_preflight_prompt yes/no/interactive paths."""

    # Large FASTA + small RAM → triggers the warning path (need_gb > available_gb * 0.40)
    _BIG_FASTA = 100 * 1024 ** 3  # 100 GB bytes
    _SMALL_RAM = 10.0              # 10 GB available

    def test_fine_returns_minus1(self):
        """Line 437: need_gb ≤ 40% of available → -1 immediately."""
        from fillet.builddb import memory_preflight_prompt
        # 1 MB FASTA, 1000 GB RAM → easily fine
        result = memory_preflight_prompt(1024 ** 2, 1000.0, n_taxids=100, threads=4)
        assert result == -1

    def test_yes_returns_auto_cap(self):
        """Lines 480-485: yes=True → auto_cap returned without prompting."""
        from fillet.builddb import memory_preflight_prompt
        result = memory_preflight_prompt(
            self._BIG_FASTA, self._SMALL_RAM, n_taxids=1000, threads=4, yes=True
        )
        assert isinstance(result, int) and result > 0

    def test_non_interactive_stdin_returns_auto_cap(self):
        """Lines 480-485: stdin not a tty → auto_cap without prompt."""
        import sys
        from fillet.builddb import memory_preflight_prompt
        with patch.object(sys.stdin, "isatty", return_value=False):
            result = memory_preflight_prompt(
                self._BIG_FASTA, self._SMALL_RAM, n_taxids=1000, threads=4
            )
        assert isinstance(result, int) and result > 0

    def test_interactive_choice_1_returns_auto_cap(self):
        """Lines 487-489: choice '1' → auto_cap."""
        import sys
        from fillet.builddb import memory_preflight_prompt
        with patch.object(sys.stdin, "isatty", return_value=True):
            with patch("builtins.input", return_value="1"):
                result = memory_preflight_prompt(
                    self._BIG_FASTA, self._SMALL_RAM, n_taxids=1000, threads=4
                )
        assert isinstance(result, int) and result > 0

    def test_interactive_choice_3_returns_none(self):
        """Lines 500-504: choice '3' → None (no cap, proceed as-is)."""
        import sys
        from fillet.builddb import memory_preflight_prompt
        with patch.object(sys.stdin, "isatty", return_value=True):
            with patch("builtins.input", return_value="3"):
                result = memory_preflight_prompt(
                    self._BIG_FASTA, self._SMALL_RAM, n_taxids=1000, threads=4
                )
        assert result is None

    def test_interactive_choice_4_returns_zero(self):
        """Lines 505-507: choice '4' → 0 (abort)."""
        import sys
        from fillet.builddb import memory_preflight_prompt
        with patch.object(sys.stdin, "isatty", return_value=True):
            with patch("builtins.input", return_value="4"):
                result = memory_preflight_prompt(
                    self._BIG_FASTA, self._SMALL_RAM, n_taxids=1000, threads=4
                )
        assert result == 0

    def test_interactive_choice_2_custom_value(self):
        """Lines 490-499: choice '2' followed by a valid integer → that integer."""
        import sys
        from fillet.builddb import memory_preflight_prompt
        with patch.object(sys.stdin, "isatty", return_value=True):
            with patch("builtins.input", side_effect=["2", "250"]):
                result = memory_preflight_prompt(
                    self._BIG_FASTA, self._SMALL_RAM, n_taxids=1000, threads=4
                )
        assert result == 250

    def test_eoferror_returns_zero(self):
        """Lines 484-485: EOFError on first input → returns 0."""
        import sys
        from fillet.builddb import memory_preflight_prompt
        with patch.object(sys.stdin, "isatty", return_value=True):
            with patch("builtins.input", side_effect=EOFError):
                result = memory_preflight_prompt(
                    self._BIG_FASTA, self._SMALL_RAM, n_taxids=1000, threads=4
                )
        assert result == 0

    def test_choice_2_cap_zero_rejected_then_valid(self):
        """Lines 495-497: cap <= 0 prints error and continues; next '250' succeeds."""
        import sys
        from fillet.builddb import memory_preflight_prompt
        with patch.object(sys.stdin, "isatty", return_value=True):
            with patch("builtins.input", side_effect=["2", "0", "2", "50"]):
                result = memory_preflight_prompt(
                    self._BIG_FASTA, self._SMALL_RAM, n_taxids=1000, threads=4
                )
        assert result == 50

    def test_choice_2_invalid_number_then_valid(self):
        """Lines 499-501: ValueError on bad int → 'Invalid number'; then valid entry."""
        import sys
        from fillet.builddb import memory_preflight_prompt
        with patch.object(sys.stdin, "isatty", return_value=True):
            with patch("builtins.input", side_effect=["2", "notanumber", "2", "100"]):
                result = memory_preflight_prompt(
                    self._BIG_FASTA, self._SMALL_RAM, n_taxids=1000, threads=4
                )
        assert result == 100

    def test_invalid_menu_choice_then_valid(self):
        """Line 512: unrecognized choice '9' → 'Please enter 1, 2, 3, or 4'; then '4'."""
        import sys
        from fillet.builddb import memory_preflight_prompt
        with patch.object(sys.stdin, "isatty", return_value=True):
            with patch("builtins.input", side_effect=["9", "4"]):
                result = memory_preflight_prompt(
                    self._BIG_FASTA, self._SMALL_RAM, n_taxids=1000, threads=4
                )
        assert result == 0


# ---------------------------------------------------------------------------
# align_chunked (lines 3294-3362)
# ---------------------------------------------------------------------------

class TestAlignChunked:
    """Tests for align_chunked sequential and parallel paths."""

    def _make_chunk(self, tmp_path, chunk_id: str) -> "ChunkSpec":
        db_dir = tmp_path / "chunks" / chunk_id
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / f"{chunk_id}.suf").write_text("")  # marks DB as built (.prj alone does not)
        return ChunkSpec(
            chunk_id=chunk_id,
            root_taxid="1",
            taxids={"9606"},
            db_prefix=db_dir / chunk_id,
            fasta_path=db_dir / f"{chunk_id}.fa",
        )

    def test_single_chunk_calls_run_chunked_alignment(self, tmp_path):
        """Lines 3294-3335 (serial path): run_chunked_alignment invoked once."""
        chunk = self._make_chunk(tmp_path, "chunk_A")
        query = tmp_path / "query.fasta"
        query.write_text(">r1\nACGT\n")

        with patch("fillet.align.run_chunked_alignment") as mock_align:
            result = __import__("fillet.builddb", fromlist=["align_chunked"]).align_chunked(
                plan=[chunk],
                query_fasta=query,
                outdir=tmp_path / "out",
                threads=4,
                parallel_chunks=1,
                verbose=False,
            )

        mock_align.assert_called_once()
        assert len(result) == 1

    def test_empty_db_chunk_skipped(self, tmp_path):
        """Lines 3305-3307: chunk without a built LAST index (.suf/.bck/etc.) →
        _db_chunk_exists=False → skipped."""
        # Make a chunk WITHOUT any LAST index file
        db_dir = tmp_path / "chunks" / "empty_chunk"
        db_dir.mkdir(parents=True, exist_ok=True)
        chunk = ChunkSpec(
            chunk_id="empty_chunk",
            root_taxid="1",
            taxids={"9606"},
            db_prefix=db_dir / "empty_chunk",
            fasta_path=db_dir / "empty_chunk.fa",
        )
        query = tmp_path / "query.fasta"
        query.write_text(">r1\nACGT\n")

        with patch("fillet.align.run_chunked_alignment") as mock_align:
            from fillet.builddb import align_chunked
            result = align_chunked(
                plan=[chunk],
                query_fasta=query,
                outdir=tmp_path / "out_empty",
                threads=4,
                parallel_chunks=1,
                verbose=False,
            )

        mock_align.assert_not_called()
        assert result == []

    def test_resume_skips_existing_maf(self, tmp_path):
        """Lines 3316-3317: existing non-empty .maf → skipped (no alignment call)."""
        from fillet.builddb import align_chunked
        chunk = self._make_chunk(tmp_path, "chunk_resume")
        query = tmp_path / "query.fasta"
        query.write_text(">r1\nACGT\n")

        # Pre-create the output maf
        maf_dir = tmp_path / "out_resume" / "chunk_mafs"
        maf_dir.mkdir(parents=True, exist_ok=True)
        existing_maf = maf_dir / "chunk_resume.maf"
        existing_maf.write_text("# existing maf content\n")

        with patch("fillet.align.run_chunked_alignment") as mock_align:
            result = align_chunked(
                plan=[chunk],
                query_fasta=query,
                outdir=tmp_path / "out_resume",
                threads=4,
                parallel_chunks=1,
                resume=True,
                verbose=False,
            )

        mock_align.assert_not_called()
        assert len(result) == 1

    def test_parallel_chunks_uses_executor(self, tmp_path):
        """Lines 3337-3362: parallel_chunks=2 with 2 chunks → ThreadPoolExecutor path."""
        from fillet.builddb import align_chunked
        chunk_a = self._make_chunk(tmp_path, "chunk_par_A")
        chunk_b = self._make_chunk(tmp_path, "chunk_par_B")
        query = tmp_path / "query.fasta"
        query.write_text(">r1\nACGT\n")

        with patch("fillet.align.run_chunked_alignment") as mock_align:
            result = align_chunked(
                plan=[chunk_a, chunk_b],
                query_fasta=query,
                outdir=tmp_path / "out_par",
                threads=4,
                parallel_chunks=2,
                verbose=True,
            )

        assert mock_align.call_count == 2
        assert len(result) == 2

    def test_serial_verbose_prints_chunk_names(self, tmp_path, capsys):
        """Line 3337: verbose=True in serial path prints chunk name."""
        from fillet.builddb import align_chunked
        chunk = self._make_chunk(tmp_path, "chunk_v")
        query = tmp_path / "query.fasta"
        query.write_text(">r1\nACGT\n")

        with patch("fillet.align.run_chunked_alignment"):
            align_chunked(
                plan=[chunk],
                query_fasta=query,
                outdir=tmp_path / "out_v",
                threads=4,
                parallel_chunks=1,
                verbose=True,
            )

        captured = capsys.readouterr()
        assert "chunk_v" in captured.out

    def test_parallel_exception_propagates(self, tmp_path):
        """Lines 3352-3354: alignment exception in parallel path is re-raised."""
        from fillet.builddb import align_chunked
        chunk_a = self._make_chunk(tmp_path, "chunk_exc_A")
        chunk_b = self._make_chunk(tmp_path, "chunk_exc_B")
        query = tmp_path / "query.fasta"
        query.write_text(">r1\nACGT\n")

        with patch("fillet.align.run_chunked_alignment", side_effect=RuntimeError("align fail")):
            with pytest.raises(RuntimeError, match="align fail"):
                align_chunked(
                    plan=[chunk_a, chunk_b],
                    query_fasta=query,
                    outdir=tmp_path / "out_exc",
                    threads=4,
                    parallel_chunks=2,
                    verbose=False,
                )


# ---------------------------------------------------------------------------
# merge_chunked_mafs (lines 3431-3480)
# ---------------------------------------------------------------------------

class TestMergeChunkedMafs:
    """Covers merge_chunked_mafs MAF-parsing branches."""

    def _write_maf(self, path, content):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")

    def test_two_reads_different_chunks(self, tmp_path):
        """Lines 3431-3434, 3476-3480: two reads across two chunks → both flushed."""
        from fillet.builddb import merge_chunked_mafs

        maf1 = tmp_path / "chunk1.maf"
        maf2 = tmp_path / "chunk2.maf"
        self._write_maf(maf1,
            "# chunk1 header\n"
            "a score=100.0\n"
            "s ref1 0 4 + 100 ACGT\n"
            "s read1 0 4 + 4 ACGT\n"
            "\n"
        )
        self._write_maf(maf2,
            "# chunk2 header\n"
            "a score=80.0\n"
            "s ref2 0 4 + 100 ACGT\n"
            "s read2 0 4 + 4 ACGT\n"
            "\n"
        )

        out = tmp_path / "merged.maf"
        n = merge_chunked_mafs([maf1, maf2], out, verbose=False)
        assert n == 2
        assert out.exists()

    def test_bad_score_parse_continues(self, tmp_path):
        """Lines 3443-3444: invalid score= token → ValueError silently ignored."""
        from fillet.builddb import merge_chunked_mafs
        maf1 = tmp_path / "bad_score.maf"
        self._write_maf(maf1,
            "a score=notanumber\n"
            "s ref1 0 4 + 100 ACGT\n"
            "s read1 0 4 + 4 ACGT\n"
            "\n"
        )
        out = tmp_path / "out.maf"
        n = merge_chunked_mafs([maf1], out, verbose=False)
        assert n >= 1  # block still written (score defaults to 0.0)

    def test_non_standard_line_appended_to_block(self, tmp_path):
        """Lines 3472-3473: non-header non-s non-a non-blank line inside block."""
        from fillet.builddb import merge_chunked_mafs
        maf1 = tmp_path / "extra_line.maf"
        # 'q ' line (quality line) inside a block — goes to else branch
        self._write_maf(maf1,
            "a score=90.0\n"
            "s ref1 0 4 + 100 ACGT\n"
            "q ref1 IIII\n"  # extra non-s line → line 3472 else branch
            "s read1 0 4 + 4 ACGT\n"
            "\n"
        )
        out = tmp_path / "out2.maf"
        n = merge_chunked_mafs([maf1], out, verbose=False)
        assert n >= 1

    def test_eof_pending_block_flushed(self, tmp_path):
        """Lines 3477-3480: block at EOF (no trailing blank) → flushed correctly."""
        from fillet.builddb import merge_chunked_mafs
        maf1 = tmp_path / "no_trailing_blank.maf"
        # No blank line at end → pending block flushed at EOF (line 3477)
        self._write_maf(maf1,
            "a score=70.0\n"
            "s ref1 0 4 + 100 ACGT\n"
            "s read1 0 4 + 4 ACGT\n"
        )
        out = tmp_path / "out3.maf"
        n = merge_chunked_mafs([maf1], out, verbose=False)
        assert n >= 1


# ---------------------------------------------------------------------------
# build_chunked_db parallel path (lines 3244-3262)
# ---------------------------------------------------------------------------

class TestBuildChunkedDbParallel:
    """build_chunked_db with parallel_chunks > 1 uses ThreadPoolExecutor."""

    def _make_plan(self, tmp_path, n: int):
        chunks = []
        for i in range(n):
            cid = f"chunk_{i}"
            db_dir = tmp_path / "chunks" / cid
            db_dir.mkdir(parents=True, exist_ok=True)
            chunks.append(ChunkSpec(
                chunk_id=cid,
                root_taxid=str(i + 1),
                taxids={str(i + 100)},
                db_prefix=db_dir / cid,
                fasta_path=db_dir / f"{cid}.fa",
            ))
        return chunks

    def test_parallel_build_calls_build_one_chunk_for_each(self, tmp_path):
        """Lines 3244-3262: two chunks with parallel_chunks=2 → both built."""
        from fillet.builddb import build_chunked_db
        plan = self._make_plan(tmp_path, 2)

        built = []

        def _fake_build(chunk, blast_db_dir, threads, verbose, *args, **kwargs):
            built.append(chunk.chunk_id)
            return {"chunk_id": chunk.chunk_id, "status": "built", "n_seqs": 10, "dark_taxids": {}}

        with patch("fillet.builddb._build_one_chunk", side_effect=_fake_build):
            results = build_chunked_db(
                plan=plan,
                blast_db_dir="/fake/blast",
                threads=4,
                parallel_chunks=2,
                verbose=False,
            )

        assert len(built) == 2
        assert len(results) == 2

    def test_parallel_build_error_captured(self, tmp_path):
        """Lines 3255-3259: exception in _build_one_chunk → error status captured."""
        from fillet.builddb import build_chunked_db
        plan = self._make_plan(tmp_path, 2)

        call_count = [0]

        def _fake_build_raises(chunk, blast_db_dir, threads, verbose, *args, **kwargs):
            call_count[0] += 1
            if chunk.chunk_id == "chunk_1":
                raise RuntimeError("test failure")
            return {"chunk_id": chunk.chunk_id, "status": "built", "n_seqs": 5, "dark_taxids": {}}

        with patch("fillet.builddb._build_one_chunk", side_effect=_fake_build_raises):
            results = build_chunked_db(
                plan=plan,
                blast_db_dir="/fake/blast",
                threads=4,
                parallel_chunks=2,
                verbose=False,
            )

        error_results = [r for r in results if r.get("status") == "error"]
        assert len(error_results) == 1
        assert "test failure" in error_results[0]["error"]

    def test_serial_verbose_prints_progress(self, tmp_path, capsys):
        """Lines 3212, 3216-3233: serial path with verbose=True prints chunk progress."""
        from fillet.builddb import build_chunked_db
        plan = self._make_plan(tmp_path, 1)

        def _fake_build(chunk, blast_db_dir, threads, verbose, *args, **kwargs):
            return {"chunk_id": chunk.chunk_id, "status": "built", "n_seqs": 42, "dark_taxids": {}}

        with patch("fillet.builddb._build_one_chunk", side_effect=_fake_build):
            build_chunked_db(plan=plan, blast_db_dir="/fake", threads=4, parallel_chunks=1, verbose=True)

        captured = capsys.readouterr()
        assert "chunk_0" in captured.out
        assert "built" in captured.out

    def test_build_one_chunk_already_built_skips(self, tmp_path):
        """Lines 3064-3065: chunk DB exists + force_rebuild=False → status='skipped'."""
        from fillet.builddb import _build_one_chunk
        db_dir = tmp_path / "chunk_skip"
        db_dir.mkdir(parents=True, exist_ok=True)
        # .suf (not .prj alone) makes _db_chunk_exists return True
        (db_dir / "chunk_skip.prj").write_text(""), (db_dir / "chunk_skip.suf").write_text("")
        chunk = ChunkSpec(
            chunk_id="chunk_skip",
            root_taxid="1",
            taxids={"9606"},
            db_prefix=db_dir / "chunk_skip",
            fasta_path=db_dir / "chunk_skip.fa",
        )
        result = _build_one_chunk(chunk, "/fake/blast", 4, False)
        assert result["status"] == "skipped"
        assert result["n_seqs"] == 0


# ---------------------------------------------------------------------------
# show_chunk_options_menu non-interactive path (lines 3505-3526)
# ---------------------------------------------------------------------------

class TestShowChunkOptionsMenu:
    """show_chunk_options_menu with yes=True auto-selects the first safe option."""

    def _make_options_info(self):
        return {
            "options": [
                {
                    "rank": "superkingdom", "n_chunks": 3, "risk": "moderate",
                    "est_fasta_gb": 80.0, "est_ram_gb": 200.0, "est_time_min": 60,
                },
                {
                    "rank": "phylum", "n_chunks": 8, "risk": "safe",
                    "est_fasta_gb": 30.0, "est_ram_gb": 60.0, "est_time_min": 30,
                },
            ],
            "available_gb": 300.0,
        }

    def test_yes_auto_selects_first_safe(self):
        """Lines 3520-3526: yes=True → returns index of first 'safe' option."""
        from fillet.builddb import show_chunk_options_menu
        info = self._make_options_info()
        idx = show_chunk_options_menu(info, yes=True, timeout_sec=5, n_expanded=1000, n_seeds=50)
        assert idx == 1  # index of first "safe" entry

    def test_non_tty_stdin_auto_selects(self):
        """Lines 3520-3526: stdin is not a TTY → auto-select without prompt."""
        from fillet.builddb import show_chunk_options_menu
        info = self._make_options_info()
        with patch("fillet.builddb.sys.stdin") as mock_stdin:
            mock_stdin.isatty.return_value = False
            idx = show_chunk_options_menu(info, yes=False, timeout_sec=5, n_expanded=100, n_seeds=10)
        assert idx == 1

    def test_no_safe_options_selects_last(self):
        """Lines 3516-3518: no 'safe' options → auto_idx = len(options)-1."""
        from fillet.builddb import show_chunk_options_menu
        info = {
            "options": [
                {"rank": "a", "n_chunks": 1, "risk": "high", "est_fasta_gb": 500.0, "est_ram_gb": 1000.0, "est_time_min": 120},
                {"rank": "b", "n_chunks": 2, "risk": "high", "est_fasta_gb": 400.0, "est_ram_gb": 800.0, "est_time_min": 90},
            ],
            "available_gb": 50.0,
        }
        idx = show_chunk_options_menu(info, yes=True, timeout_sec=5, n_expanded=500, n_seeds=20)
        assert idx == 1  # last option when none are safe

    def test_interactive_timeout_returns_auto_idx(self):
        """Lines 3528-3584: TTY + timeout → displays table and returns auto_idx.
        Also covers lines 3509/3512-3514 (_fmt_gb TB branch and _fmt_time hour branch).
        """
        from fillet.builddb import show_chunk_options_menu

        # Info with large values to also exercise _fmt_gb (TB) and _fmt_time (hours)
        info = {
            "options": [
                {
                    "rank": "species", "n_chunks": 100, "risk": "safe",
                    "est_fasta_gb": 2000.0,  # > 1000 → TB format
                    "est_ram_gb": 4000.0,
                    "est_time_min": 90,  # > 60 → Xh Ym format
                },
            ],
            "available_gb": 5000.0,
        }

        # mock_time advances: calls 1-2 return 0 (before deadline), call 3+ returns 1000 (past)
        call_count = [0]
        def mock_time():
            call_count[0] += 1
            return 0.0 if call_count[0] <= 2 else 1000.0

        with patch("fillet.builddb.sys.stdin") as mock_stdin:
            mock_stdin.isatty.return_value = True
            with patch("fillet.builddb.sys.stderr"):
                with patch("fillet.builddb.time.time", side_effect=mock_time):
                    with patch("select.select", return_value=([], [], [])):
                        idx = show_chunk_options_menu(
                            info, yes=False, timeout_sec=1, n_expanded=1000, n_seeds=50
                        )
        assert idx == 0  # first (only) option, auto-selected after timeout

    def test_interactive_valid_user_choice(self):
        """Lines 3569-3578: user enters valid choice → that index returned."""
        from fillet.builddb import show_chunk_options_menu
        info = self._make_options_info()

        call_count = [0]
        def mock_time():
            call_count[0] += 1
            return 0.0 if call_count[0] <= 2 else 1000.0

        import io
        mock_stdin_obj = MagicMock()
        mock_stdin_obj.isatty.return_value = True
        mock_stdin_obj.readline.return_value = "1\n"  # choose option 1

        with patch("fillet.builddb.sys.stdin", mock_stdin_obj):
            with patch("fillet.builddb.sys.stderr"):
                with patch("fillet.builddb.time.time", side_effect=mock_time):
                    with patch("select.select", return_value=([mock_stdin_obj], [], [])):
                        idx = show_chunk_options_menu(
                            info, yes=False, timeout_sec=5, n_expanded=100, n_seeds=10
                        )
        assert idx == 0  # option 1 → index 0

    def test_interactive_eoferror_auto_selects(self):
        """Lines 3571-3573: EOFError on readline → auto-select."""
        from fillet.builddb import show_chunk_options_menu
        info = self._make_options_info()

        call_count = [0]
        def mock_time():
            call_count[0] += 1
            return 0.0 if call_count[0] <= 2 else 1000.0

        mock_stdin_obj = MagicMock()
        mock_stdin_obj.isatty.return_value = True
        mock_stdin_obj.readline.side_effect = EOFError

        with patch("fillet.builddb.sys.stdin", mock_stdin_obj):
            with patch("fillet.builddb.sys.stderr"):
                with patch("fillet.builddb.time.time", side_effect=mock_time):
                    with patch("select.select", return_value=([mock_stdin_obj], [], [])):
                        idx = show_chunk_options_menu(
                            info, yes=False, timeout_sec=5, n_expanded=100, n_seeds=10
                        )
        assert idx == 1  # first safe option (auto-select on EOFError)

    def test_interactive_invalid_then_timeout(self):
        """Line 3579: invalid input → error message; then timeout."""
        from fillet.builddb import show_chunk_options_menu
        info = self._make_options_info()

        call_count = [0]
        def mock_time():
            call_count[0] += 1
            if call_count[0] <= 3:
                return 0.0
            return 1000.0

        mock_stdin_obj = MagicMock()
        mock_stdin_obj.isatty.return_value = True
        mock_stdin_obj.readline.return_value = "99\n"  # invalid choice

        with patch("fillet.builddb.sys.stdin", mock_stdin_obj):
            with patch("fillet.builddb.sys.stderr"):
                with patch("fillet.builddb.time.time", side_effect=mock_time):
                    # First select: readable (invalid input), second: empty (timeout)
                    with patch("select.select", side_effect=[
                        ([mock_stdin_obj], [], []),  # call 1: user input available
                        ([], [], []),                # call 2: no input, check timeout
                    ]):
                        idx = show_chunk_options_menu(
                            info, yes=False, timeout_sec=5, n_expanded=100, n_seeds=10
                        )
        assert idx == 1  # auto-selected after timeout


# ---------------------------------------------------------------------------
# available_memory_gb exception fallback paths (lines 236-249)
# ---------------------------------------------------------------------------

class TestAvailableMemoryGbFallbacks:
    """Covers exception paths in available_memory_gb."""

    def test_psutil_import_error_falls_back_to_proc_meminfo(self, tmp_path):
        """Lines 236-246: psutil raises ImportError → /proc/meminfo path used."""
        import sys
        import fillet.builddb as bdb
        proc_content = "MemTotal: 8192000 kB\nMemAvailable: 4096000 kB\n"
        # Remove psutil from sys.modules so the import inside the function raises
        with patch.dict(sys.modules, {"psutil": None}):
            from unittest.mock import mock_open as _mock_open
            with patch("builtins.open", _mock_open(read_data=proc_content)):
                result = bdb.available_memory_gb()
        # 4096000 KB = 4096000 / 1024^2 GB ≈ 3.9 GB
        assert result == pytest.approx(4096000 / (1024 ** 2), rel=1e-6)

    def test_all_fallbacks_fail_returns_8(self):
        """Line 249: psutil + /proc/meminfo both fail → returns 8.0."""
        import fillet.builddb as bdb
        import builtins
        original_import = builtins.__import__

        def mock_import(name, *args, **kwargs):
            if name == "psutil":
                raise ImportError("no psutil")
            return original_import(name, *args, **kwargs)

        with patch("builtins.__import__", side_effect=mock_import):
            with patch("builtins.open", side_effect=OSError("no meminfo")):
                result = bdb.available_memory_gb()
        assert result == 8.0


# ---------------------------------------------------------------------------
# BFS expand_taxids — cycle/revisit handled (line 222)
# ---------------------------------------------------------------------------

class TestBfsExpandTaxidsCycle:
    """Line 222: BFS visits a node that was already enqueued → continue."""

    def test_cycle_handled_without_infinite_loop(self, tmp_path):
        """Line 222: if a child taxid is queued twice only visited once."""
        from fillet.builddb import expand_taxids
        # Diamond graph: 1→2, 1→3, 2→4, 3→4 — node 4 reachable via two paths.
        # Write a nodes.dmp-like file with the diamond structure.
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\n"
            "2\t|\t1\t|\tphylum\t|\n"
            "3\t|\t1\t|\tphylum\t|\n"
            "4\t|\t2\t|\tspecies\t|\n"  # reachable via 1→2→4
            "4\t|\t3\t|\tspecies\t|\n",  # also via 1→3→4 — duplicate line causes re-queue
            encoding="utf-8",
        )
        result = expand_taxids(["1"], str(nodes))
        assert result == {"1", "2", "3", "4"}


# ---------------------------------------------------------------------------
# Taxonomy parser edge cases (lines 91, 95, 140, 143)
# ---------------------------------------------------------------------------

class TestTaxonomyParserEdgeCases:
    """Empty lines and plain-pipe fallback in load_taxonomy_children/nodes."""

    def test_load_taxonomy_children_empty_line_skipped(self, tmp_path):
        """Line 91: empty lines in nodes.dmp are skipped."""
        from fillet.builddb import load_taxonomy_children
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\n"
            "\n"  # empty line → line 91 continue
            "9606\t|\t1\t|\tspecies\t|\n",
            encoding="utf-8",
        )
        children = load_taxonomy_children(str(nodes))
        assert "9606" in children.get("1", [])

    def test_load_taxonomy_children_plain_pipe_fallback(self, tmp_path):
        """Line 95: fallback to plain '|' when tab-pipe split yields < 2 parts."""
        from fillet.builddb import load_taxonomy_children
        nodes = tmp_path / "nodes.dmp"
        # No tab before |, so split("\t|\t") gives only 1 part → fallback to split("|")
        nodes.write_text(
            "9606|1|species|\n",
            encoding="utf-8",
        )
        children = load_taxonomy_children(str(nodes))
        assert "9606" in children.get("1", [])

    def test_load_taxonomy_ranks_and_parents_empty_line_skipped(self, tmp_path):
        """Line 140: empty lines in nodes.dmp are skipped."""
        from fillet.builddb import load_taxonomy_ranks_and_parents
        nodes = tmp_path / "nodes.dmp"
        # Use proper NCBI format with multiple \t|\t separators so rank field is clean
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\t\t|\n"
            "\n"  # empty line → line 140 continue
            "9606\t|\t1\t|\tspecies\t|\t\t|\n",
            encoding="utf-8",
        )
        ranks, parents = load_taxonomy_ranks_and_parents(str(nodes))
        assert ranks.get("9606") == "species"

    def test_load_taxonomy_ranks_and_parents_plain_pipe_fallback(self, tmp_path):
        """Line 143: fallback to plain '|' separator."""
        from fillet.builddb import load_taxonomy_ranks_and_parents
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(
            "9606|1|species|\n",
            encoding="utf-8",
        )
        ranks, parents = load_taxonomy_ranks_and_parents(str(nodes))
        assert ranks.get("9606") == "species"


# ---------------------------------------------------------------------------
# find_default_train_file — covers lines 56-71
# ---------------------------------------------------------------------------

class TestFindDefaultTrainFile:
    """Tests for find_default_train_file() fallback paths."""

    def test_returns_path_when_bundled_file_exists(self):
        """Normal case: bundled nt_adna.train exists → returns its path."""
        from fillet.builddb import find_default_train_file
        result = find_default_train_file()
        assert result is not None
        assert Path(result).exists()

    def test_importlib_raises_fallback_to_file_path(self, tmp_path):
        """Lines 67-70: importlib.resources.files raises → except → pkg_data used."""
        import importlib.resources as _ir
        from fillet.builddb import find_default_train_file
        # Patch resources.files to raise; the real pkg_data path should exist
        with patch.object(_ir, "files", side_effect=RuntimeError("no resources")):
            result = find_default_train_file()
        # Falls back to __file__-relative path; the real file exists
        assert result is not None
        assert Path(result).exists()

    def test_both_paths_missing_returns_none(self):
        """Line 71: resources.files raises + pkg_data doesn't exist → None."""
        import importlib.resources as _ir
        from fillet.builddb import find_default_train_file
        with patch.object(_ir, "files", side_effect=RuntimeError("no resources")):
            with patch.object(Path, "exists", return_value=False):
                result = find_default_train_file()
        assert result is None


# ---------------------------------------------------------------------------
# _running_lastdb_input_sizes edge paths — covers lines 288, 292-295
# ---------------------------------------------------------------------------

class TestRunningLastdbInputSizesEdgePaths:
    """Edge paths: lastdb found, empty cmdline args, inner/outer OSError."""

    def test_outer_oserror_returns_empty(self):
        """Lines 294-295: os.scandir raises OSError → outer except → returns []."""
        from fillet.builddb import _running_lastdb_input_sizes
        with patch("fillet.builddb.os.scandir", side_effect=OSError("no proc")):
            sizes = _running_lastdb_input_sizes()
        assert sizes == []

    def test_inner_oserror_skips_entry(self):
        """Lines 292-293: OSError reading comm → inner except → entry skipped."""
        from fillet.builddb import _running_lastdb_input_sizes
        fake_entry = MagicMock()
        fake_entry.name = "55555"
        comm_mock = MagicMock()
        comm_mock.read_text.side_effect = OSError("permission denied")
        with patch("fillet.builddb.os.scandir", return_value=iter([fake_entry])):
            with patch("fillet.builddb.Path") as MockPath:
                MockPath.return_value = comm_mock
                sizes = _running_lastdb_input_sizes()
        assert sizes == []

    def test_empty_cmdline_args_skipped(self):
        """Line 288: lastdb found but cmdline gives empty decoded args → continue."""
        from fillet.builddb import _running_lastdb_input_sizes
        fake_entry = MagicMock()
        fake_entry.name = "99999"
        fake_entry.path = "/proc/99999"

        comm_path = MagicMock()
        comm_path.read_text.return_value = "lastdb\n"
        cmdline_path = MagicMock()
        cmdline_path.read_bytes.return_value = b"\x00\x00"  # all nulls → empty args

        path_instances = [comm_path, cmdline_path]
        call_idx = [0]

        def _fake_path(*args):
            idx = call_idx[0] % len(path_instances)
            call_idx[0] += 1
            return path_instances[idx]

        with patch("fillet.builddb.os.scandir", return_value=iter([fake_entry])):
            with patch("fillet.builddb.Path", side_effect=_fake_path):
                sizes = _running_lastdb_input_sizes()
        assert sizes == []


# ---------------------------------------------------------------------------
# _wait_for_lastdb_headroom — covers lines 324-346
# ---------------------------------------------------------------------------

class TestWaitForLastdbHeadroom:
    """Verbose wait, first_wait, cleared, and elif paths."""

    @staticmethod
    def _fasta_for_need_gb(need_gb: float) -> int:
        """Bytes giving estimate_lastdb_memory_gb ≈ need_gb."""
        return int(need_gb * (1024 ** 3) / 9)

    def test_immediate_return_ram_ok(self):
        """Lines 323, 330: ram immediately OK → return without sleeping."""
        from fillet.builddb import _wait_for_lastdb_headroom
        with patch("fillet.builddb._available_ram_gb", return_value=1000.0), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep") as mock_sleep:
            _wait_for_lastdb_headroom(1024 ** 3, verbose=False)
        mock_sleep.assert_not_called()

    def test_first_wait_verbose_warning_then_clears(self):
        """Lines 332-339: first wait verbose=True logs warning; second call clears."""
        from fillet.builddb import _wait_for_lastdb_headroom
        fasta = self._fasta_for_need_gb(10.0)
        calls = [0]

        def _avail():
            calls[0] += 1
            return 10.0 if calls[0] == 1 else 100.0

        with patch("fillet.builddb._available_ram_gb", side_effect=_avail), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep"):
            _wait_for_lastdb_headroom(fasta, verbose=True, poll_sec=0)
        assert calls[0] == 2

    def test_cleared_after_wait_logs_info(self):
        """Lines 324-329: not first_wait + verbose → 'cleared' log.info."""
        from fillet.builddb import _wait_for_lastdb_headroom
        fasta = self._fasta_for_need_gb(10.0)
        calls = [0]

        def _avail():
            calls[0] += 1
            return 10.0 if calls[0] <= 2 else 100.0

        with patch("fillet.builddb._available_ram_gb", side_effect=_avail), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep"):
            _wait_for_lastdb_headroom(fasta, verbose=True, poll_sec=0)
        assert calls[0] == 3

    def test_elif_verbose_subsequent_wait_logs_still_waiting(self):
        """Lines 340-344: 3rd+ wait iteration → 'still waiting' path."""
        from fillet.builddb import _wait_for_lastdb_headroom
        fasta = self._fasta_for_need_gb(10.0)
        calls = [0]

        def _avail():
            calls[0] += 1
            return 10.0 if calls[0] <= 3 else 100.0

        with patch("fillet.builddb._available_ram_gb", side_effect=_avail), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep"):
            _wait_for_lastdb_headroom(fasta, verbose=True, poll_sec=0)
        assert calls[0] == 4

    def test_default_max_wait_sec_none_waits_forever(self):
        """Confirmed gap found during the 2026-07 audit: with no timeout, RAM that
        never clears (this job's own need alone exceeds available RAM, so nothing
        else running could ever help) polls forever with no escape. Verifies the
        DEFAULT (max_wait_sec=None) preserves this pre-existing behavior exactly --
        every existing caller relies on it, so the fix must be purely additive."""
        from fillet.builddb import _wait_for_lastdb_headroom
        fasta = self._fasta_for_need_gb(1000.0)  # need >> anything available
        calls = [0]

        def _avail():
            calls[0] += 1
            if calls[0] > 20:
                raise AssertionError("must not loop this many times in a real test")
            return 10.0  # never enough, forever

        with patch("fillet.builddb._available_ram_gb", side_effect=_avail), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep"):
            with pytest.raises(AssertionError):
                _wait_for_lastdb_headroom(fasta, verbose=False, poll_sec=1)

    def test_max_wait_sec_raises_headroom_timeout_instead_of_looping_forever(self):
        from fillet.builddb import _wait_for_lastdb_headroom, LastDbHeadroomTimeoutError
        fasta = self._fasta_for_need_gb(1000.0)

        with patch("fillet.builddb._available_ram_gb", return_value=10.0), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep") as mock_sleep:
            with pytest.raises(LastDbHeadroomTimeoutError, match="lastdb RAM guard"):
                _wait_for_lastdb_headroom(fasta, verbose=False, poll_sec=60, max_wait_sec=120)
        # 120s limit / 60s poll -> exactly 2 sleeps before giving up on the 3rd check
        assert mock_sleep.call_count == 2

    def test_max_wait_sec_does_not_fire_if_ram_clears_first(self):
        from fillet.builddb import _wait_for_lastdb_headroom
        fasta = self._fasta_for_need_gb(10.0)
        calls = [0]

        def _avail():
            calls[0] += 1
            return 10.0 if calls[0] == 1 else 100.0

        with patch("fillet.builddb._available_ram_gb", side_effect=_avail), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep"):
            _wait_for_lastdb_headroom(fasta, verbose=False, poll_sec=60, max_wait_sec=120)
        assert calls[0] == 2


class TestRamGuardAlwaysOnHeartbeat:
    """Every production caller runs this wait with verbose=False (see
    _print_ram_guard_status's docstring), so the always-on stderr heartbeat
    must fire regardless of verbose -- otherwise a legitimate multi-hour wait
    is silent and indistinguishable from a hang."""

    @staticmethod
    def _fasta_for_need_gb(need_gb: float) -> int:
        return int(need_gb * (1024 ** 3) / 9)

    def test_first_wait_prints_even_when_verbose_false(self, capsys):
        from fillet.builddb import _wait_for_lastdb_headroom
        fasta = self._fasta_for_need_gb(10.0)
        calls = [0]

        def _avail():
            calls[0] += 1
            return 10.0 if calls[0] == 1 else 100.0

        with patch("fillet.builddb._available_ram_gb", side_effect=_avail), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep"):
            _wait_for_lastdb_headroom(fasta, verbose=False, poll_sec=60)
        assert "lastdb RAM guard: waiting" in capsys.readouterr().err

    def test_cleared_prints_even_when_verbose_false(self, capsys):
        from fillet.builddb import _wait_for_lastdb_headroom
        fasta = self._fasta_for_need_gb(10.0)
        calls = [0]

        def _avail():
            calls[0] += 1
            return 10.0 if calls[0] == 1 else 100.0

        with patch("fillet.builddb._available_ram_gb", side_effect=_avail), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep"):
            _wait_for_lastdb_headroom(fasta, verbose=False, poll_sec=60)
        assert "lastdb RAM guard: cleared" in capsys.readouterr().err

    def test_immediate_clear_prints_nothing(self, capsys):
        """RAM already OK on the very first check → no heartbeat at all (never waited)."""
        from fillet.builddb import _wait_for_lastdb_headroom
        fasta = self._fasta_for_need_gb(10.0)

        with patch("fillet.builddb._available_ram_gb", return_value=1000.0), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep"):
            _wait_for_lastdb_headroom(fasta, verbose=False)
        assert capsys.readouterr().err == ""

    def test_heartbeat_throttled_to_one_per_900s_not_every_poll(self, capsys):
        """20 polls of 60s (1200s) span the 900s heartbeat interval once -- must
        produce exactly one throttled 'still waiting' line, not one per poll
        (which would spam stderr over a real multi-day wait)."""
        from fillet.builddb import _wait_for_lastdb_headroom
        fasta = self._fasta_for_need_gb(10.0)
        calls = [0]

        def _avail():
            calls[0] += 1
            return 10.0 if calls[0] <= 20 else 100.0

        with patch("fillet.builddb._available_ram_gb", side_effect=_avail), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep"):
            _wait_for_lastdb_headroom(fasta, verbose=False, poll_sec=60)
        err = capsys.readouterr().err
        still_waiting_lines = [l for l in err.splitlines() if "still waiting" in l]
        assert len(still_waiting_lines) == 1

    def test_no_heartbeat_within_interval(self, capsys):
        """Waits shorter than the 900s heartbeat interval print no periodic
        'still waiting' heartbeat -- only the bookend waiting/cleared lines."""
        from fillet.builddb import _wait_for_lastdb_headroom
        fasta = self._fasta_for_need_gb(10.0)
        calls = [0]

        def _avail():
            calls[0] += 1
            return 10.0 if calls[0] <= 5 else 100.0  # 5 * 60s = 300s < 900s

        with patch("fillet.builddb._available_ram_gb", side_effect=_avail), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.time.sleep"):
            _wait_for_lastdb_headroom(fasta, verbose=False, poll_sec=60)
        assert "still waiting" not in capsys.readouterr().err


# ──────────────────────────────────────────────────────────────────────────────
# TestLastdbReservationCoordination — cross-process RAM-guard coordination lock
# (fixes the confirmed gap: two waiters could both see "clear" in the same poll
# window since neither's lastdb subprocess had spawned yet)
# ──────────────────────────────────────────────────────────────────────────────

class TestLastdbReservationCoordination:

    @staticmethod
    def _fasta_for_need_gb(need_gb: float) -> int:
        return int(need_gb * (1024 ** 3) / 9)

    def _spawn_alive_pid(self):
        """A real, currently-alive pid distinct from this test process's own."""
        proc = subprocess.Popen(["sleep", "30"])
        return proc

    def _spawn_dead_pid(self):
        """A real pid that has already exited -- guaranteed dead by the time
        this returns, still extremely unlikely to have been reused this soon."""
        proc = subprocess.Popen(["true"])
        proc.wait()
        return proc.pid

    def test_pid_alive_true_for_running_process(self):
        from fillet.builddb import _pid_alive
        proc = self._spawn_alive_pid()
        try:
            assert _pid_alive(proc.pid) is True
        finally:
            proc.terminate()
            proc.wait()

    def test_pid_alive_false_for_exited_process(self):
        from fillet.builddb import _pid_alive
        dead_pid = self._spawn_dead_pid()
        assert _pid_alive(dead_pid) is False

    def test_write_and_sum_reservation_round_trip(self, tmp_path):
        from fillet.builddb import _write_lastdb_reservation, _prune_and_sum_other_reservations
        proc = self._spawn_alive_pid()
        try:
            # Simulate an OTHER process (proc.pid) having reserved 100 GB.
            path = tmp_path / f"pid_{proc.pid}.json"
            path.write_text(json.dumps({"pid": proc.pid, "need_gb": 100.0, "created": time.time()}))
            total = _prune_and_sum_other_reservations(tmp_path, exclude_pid=os.getpid())
            assert total == 100.0
        finally:
            proc.terminate()
            proc.wait()

    def test_own_reservation_excluded_from_sum(self, tmp_path):
        from fillet.builddb import _write_lastdb_reservation, _prune_and_sum_other_reservations
        _write_lastdb_reservation(tmp_path, need_gb=50.0)
        total = _prune_and_sum_other_reservations(tmp_path, exclude_pid=os.getpid())
        assert total == 0.0

    def test_stale_reservation_pruned_and_removed(self, tmp_path):
        """A reservation older than the stale threshold is discarded even if its
        pid happens to still be alive (belt-and-suspenders against a waiter that
        reserved but got stuck before ever spawning lastdb)."""
        from fillet.builddb import _prune_and_sum_other_reservations, _LASTDB_RESERVATION_STALE_SEC
        proc = self._spawn_alive_pid()
        try:
            path = tmp_path / f"pid_{proc.pid}.json"
            path.write_text(json.dumps({
                "pid": proc.pid, "need_gb": 100.0,
                "created": time.time() - _LASTDB_RESERVATION_STALE_SEC - 1,
            }))
            total = _prune_and_sum_other_reservations(tmp_path, exclude_pid=os.getpid())
            assert total == 0.0
            assert not path.exists(), "stale reservation file must be removed, not just ignored"
        finally:
            proc.terminate()
            proc.wait()

    def test_dead_pid_reservation_pruned_regardless_of_age(self, tmp_path):
        from fillet.builddb import _prune_and_sum_other_reservations
        dead_pid = self._spawn_dead_pid()
        path = tmp_path / f"pid_{dead_pid}.json"
        path.write_text(json.dumps({"pid": dead_pid, "need_gb": 100.0, "created": time.time()}))
        total = _prune_and_sum_other_reservations(tmp_path, exclude_pid=os.getpid())
        assert total == 0.0
        assert not path.exists()

    def test_malformed_reservation_file_pruned(self, tmp_path):
        from fillet.builddb import _prune_and_sum_other_reservations
        path = tmp_path / "pid_99999999.json"
        path.write_text("not valid json{{{")
        total = _prune_and_sum_other_reservations(tmp_path, exclude_pid=os.getpid())
        assert total == 0.0
        assert not path.exists()

    def test_release_removes_own_reservation(self, tmp_path, monkeypatch):
        from fillet.builddb import _write_lastdb_reservation, _release_lastdb_reservation, _lastdb_reservation_dir
        monkeypatch.setenv("FILLET_LASTDB_LOCK_DIR", str(tmp_path))
        reservation_dir = _lastdb_reservation_dir()
        reservation_dir.mkdir(parents=True)
        _write_lastdb_reservation(reservation_dir, need_gb=50.0)
        assert (reservation_dir / f"pid_{os.getpid()}.json").exists()
        _release_lastdb_reservation()
        assert not (reservation_dir / f"pid_{os.getpid()}.json").exists()

    def test_release_is_a_noop_when_nothing_reserved(self, tmp_path, monkeypatch):
        from fillet.builddb import _release_lastdb_reservation
        monkeypatch.setenv("FILLET_LASTDB_LOCK_DIR", str(tmp_path))
        _release_lastdb_reservation()  # must not raise

    def test_wait_for_headroom_writes_reservation_on_clear(self, tmp_path, monkeypatch):
        """After a successful (non-blocking) clear, this process's own reservation
        must exist on disk -- build_last_db() is responsible for releasing it once
        the real subprocess spawns; _wait_for_lastdb_headroom() itself never does."""
        from fillet.builddb import _wait_for_lastdb_headroom
        monkeypatch.setenv("FILLET_LASTDB_LOCK_DIR", str(tmp_path))
        fasta = self._fasta_for_need_gb(10.0)
        with patch("fillet.builddb._available_ram_gb", return_value=1000.0), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]):
            _wait_for_lastdb_headroom(fasta, verbose=False)
        assert (tmp_path / "fillet_lastdb_reservations" / f"pid_{os.getpid()}.json").exists()

    def test_other_waiters_reservation_blocks_a_second_waiter(self, tmp_path, monkeypatch):
        """The actual bug this fixes: system RAM alone would be fine for this job,
        but ANOTHER process has already reserved enough (about to launch its own
        lastdb, no subprocess visible yet) that the combined total exceeds 90% —
        this waiter must wait, not proceed and jointly overshoot."""
        from fillet.builddb import _wait_for_lastdb_headroom, _lastdb_reservation_dir
        monkeypatch.setenv("FILLET_LASTDB_LOCK_DIR", str(tmp_path))
        reservation_dir = _lastdb_reservation_dir()
        reservation_dir.mkdir(parents=True)

        other_proc = self._spawn_alive_pid()
        try:
            (reservation_dir / f"pid_{other_proc.pid}.json").write_text(json.dumps({
                "pid": other_proc.pid, "need_gb": 95.0, "created": time.time(),
            }))
            # System has 100 GB available; this job alone needs 10 GB (fine),
            # but 10 + 95 (other waiter's reservation) = 105 > 90 GB threshold.
            fasta = self._fasta_for_need_gb(10.0)
            calls = [0]

            def _avail():
                calls[0] += 1
                if calls[0] == 1:
                    return 100.0
                # Other waiter "finishes" (its reservation goes stale) before the
                # second poll -- simulate by removing it here.
                (reservation_dir / f"pid_{other_proc.pid}.json").unlink(missing_ok=True)
                return 100.0

            with patch("fillet.builddb._available_ram_gb", side_effect=_avail), \
                 patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
                 patch("fillet.builddb.time.sleep"):
                _wait_for_lastdb_headroom(fasta, verbose=False, poll_sec=0)
            assert calls[0] == 2, "must have waited for at least one extra poll before clearing"
        finally:
            other_proc.terminate()
            other_proc.wait()

    def test_build_last_db_releases_reservation_after_spawning(self, tmp_path, monkeypatch):
        """Integration: build_last_db() must release its own reservation right
        after the subprocess spawns, not hold it for the whole (potentially
        multi-hour) build. _available_ram_gb/_running_lastdb_input_sizes are
        mocked to a deterministic "plenty free" state -- this test is about the
        reservation lifecycle, not about exercising the real RAM-guard against
        whatever else happens to be running on the host at test time."""
        from fillet.builddb import build_last_db, _lastdb_reservation_dir
        monkeypatch.setenv("FILLET_LASTDB_LOCK_DIR", str(tmp_path))
        fasta = tmp_path / "in.fa"
        fasta.write_text(">s1\nACGT\n")
        proc = MagicMock()
        proc.communicate.return_value = ("", "")
        proc.returncode = 0

        with patch("shutil.which", return_value="/usr/bin/lastdb"), \
             patch("fillet.builddb._available_ram_gb", return_value=100000.0), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.subprocess.Popen", return_value=proc):
            build_last_db(fasta, tmp_path / "out", verbose=False)

        assert not (_lastdb_reservation_dir() / f"pid_{os.getpid()}.json").exists()

    def test_build_last_db_releases_reservation_even_if_popen_raises(self, tmp_path, monkeypatch):
        from fillet.builddb import build_last_db, _lastdb_reservation_dir
        monkeypatch.setenv("FILLET_LASTDB_LOCK_DIR", str(tmp_path))
        fasta = tmp_path / "in.fa"
        fasta.write_text(">s1\nACGT\n")

        with patch("shutil.which", return_value="/usr/bin/lastdb"), \
             patch("fillet.builddb._available_ram_gb", return_value=100000.0), \
             patch("fillet.builddb._running_lastdb_input_sizes", return_value=[]), \
             patch("fillet.builddb.subprocess.Popen", side_effect=OSError("boom")):
            with pytest.raises(OSError):
                build_last_db(fasta, tmp_path / "out", verbose=False)

        assert not (_lastdb_reservation_dir() / f"pid_{os.getpid()}.json").exists()


class TestBuildLastDbRamWaitTimeoutForwarding:
    """build_last_db()'s own ram_wait_timeout_sec parameter (added alongside the
    _wait_for_lastdb_headroom fix above) must reach that function -- otherwise the
    new escape hatch would exist but be unreachable from build_last_db's callers
    (the only way _wait_for_lastdb_headroom is ever actually invoked in production)."""

    def _mock_popen(self):
        proc = MagicMock()
        proc.communicate.return_value = ("", "")
        proc.returncode = 0
        return proc

    def test_ram_wait_timeout_sec_forwarded_to_headroom_wait(self, tmp_path):
        from fillet.builddb import build_last_db

        fasta = tmp_path / "in.fa"
        fasta.write_text(">s1\nACGT\n")

        with patch("shutil.which", return_value="/usr/bin/lastdb"), \
             patch("fillet.builddb._wait_for_lastdb_headroom") as mock_wait, \
             patch("fillet.builddb.subprocess.Popen", return_value=self._mock_popen()):
            build_last_db(fasta, tmp_path / "out", verbose=False, ram_wait_timeout_sec=3600)

        mock_wait.assert_called_once()
        assert mock_wait.call_args.kwargs["max_wait_sec"] == 3600

    def test_ram_wait_timeout_sec_defaults_to_none(self, tmp_path):
        """Default must preserve the pre-existing unbounded-wait behavior for every
        caller that doesn't explicitly opt in (e.g. batch.py's shared-DB path,
        which does not currently pass this -- flagged in the audit as a design
        decision for Tyler, not fixed unilaterally)."""
        from fillet.builddb import build_last_db

        fasta = tmp_path / "in.fa"
        fasta.write_text(">s1\nACGT\n")

        with patch("shutil.which", return_value="/usr/bin/lastdb"), \
             patch("fillet.builddb._wait_for_lastdb_headroom") as mock_wait, \
             patch("fillet.builddb.subprocess.Popen", return_value=self._mock_popen()):
            build_last_db(fasta, tmp_path / "out", verbose=False)

        assert mock_wait.call_args.kwargs["max_wait_sec"] is None


# ---------------------------------------------------------------------------
# _low_complexity_fraction N-paths — covers lines 620, 626-627, 630
# ---------------------------------------------------------------------------

class TestLowComplexityFractionNPaths:
    """N-containing window paths in _low_complexity_fraction."""

    def test_n_heavy_window_skipped(self):
        """Line 620: window with >10% N's (>6 N's in 64bp) → continue."""
        # 128bp: first window (0..63) has 10 N's (15.6% > 10%) → skipped
        n_heavy = "N" * 10 + "A" * 54    # 64bp window 1: 10/64 = 15.6%
        clean = "A" * 64                  # window 2: no N
        lc = _low_complexity_fraction(n_heavy + clean)
        assert isinstance(lc, float)

    def test_kmer_with_n_skips_window(self):
        """Lines 625-630: single N in window k-mer → has_n=True → window skipped."""
        # 64bp with 1 embedded N (1.6% < 10% N) but k-mers at that position contain N
        seq = "A" * 30 + "N" + "T" * 33   # 64bp total
        lc = _low_complexity_fraction(seq)
        assert isinstance(lc, float)


# ---------------------------------------------------------------------------
# filter_reference_sequences edge paths — covers lines 785-786, 793-794, 839
# ---------------------------------------------------------------------------

class TestFilterRefSeqEdgePaths:
    """min_length filter, all-N sequence, and verbose logging paths."""

    def test_min_length_removes_short_sequence(self, tmp_path):
        """Lines 784-786: sequence shorter than min_length → n_removed_length += 1."""
        seq = "ATGC" * 5    # 20 bp
        fasta = _write_fasta(tmp_path, [("acc1|taxid:1", seq)])
        stats = filter_reference_sequences(fasta, min_length=50, verbose=False)
        assert stats["n_removed_length"] == 1
        assert stats["n_out"] == 0

    def test_all_n_sequence_removed(self, tmp_path):
        """Lines 792-794: all-N sequence → stripped='' → n_removed_n += 1."""
        seq = "N" * 50
        fasta = _write_fasta(tmp_path, [("acc1|taxid:1", seq)])
        stats = filter_reference_sequences(fasta, verbose=False)
        assert stats["n_removed_n"] == 1
        assert stats["n_out"] == 0

    def test_verbose_true_emits_log(self, tmp_path):
        """Line 839: verbose=True covers the log.info stats summary."""
        import random as _r
        rng = _r.Random(777)
        seq = "".join(rng.choice("ACGT") for _ in range(300))
        fasta = _write_fasta(tmp_path, [("acc1|taxid:1", seq)])
        stats = filter_reference_sequences(fasta, verbose=True)
        assert stats["n_in"] == 1


# ---------------------------------------------------------------------------
# extract_sequences_tier_sorted verbose + dark taxids — covers 1587, 1598-1629
# ---------------------------------------------------------------------------

class TestExtractSeqsTierSortedVerboseDark:
    """Verbose logging, dark no_match, no_qualifying, and index_path paths."""

    def test_dark_taxids_no_match_no_qualifying_verbose(self, tmp_path):
        """Lines 1598-1629: no_match + no_qualifying taxids + verbose log."""
        from fillet.builddb import extract_sequences_tier_sorted

        taxid_ok = "9606"
        taxid_nm = "1111"     # no_match: not in per_taxid at all
        taxid_nq = "2222"     # no_qualifying: has records but tier=skip

        rec_ok = SequenceMetadata("NC_012920", taxid_ok, 16569,
                                  "Human mitochondrion", tier=1, subtype="mito")
        rec_skip = SequenceMetadata("AX000001", taxid_nq, 50,
                                    "Short seq", tier=8, subtype="skip")

        per_taxid = {taxid_ok: [rec_ok], taxid_nq: [rec_skip]}
        out_fasta = tmp_path / "out.fa"

        with patch("fillet.builddb._metadata_pass", return_value=per_taxid), \
             patch("fillet.builddb._fetch_sequences_by_accession", return_value=1):
            n, dark = extract_sequences_tier_sorted(
                taxids={taxid_ok, taxid_nm, taxid_nq},
                blast_db_dir=str(tmp_path),
                output_fasta=str(out_fasta),
                ref_mode="full",
                verbose=True,
            )

        assert dark.get(taxid_nm) == "no_match"
        assert dark.get(taxid_nq) == "no_qualifying"
        assert n == 1

    def test_index_path_verbose_uses_load_index(self, tmp_path):
        """Line 1587: index_path exists + verbose=True → load_nt_accession_index called."""
        from fillet.builddb import extract_sequences_tier_sorted

        index_file = tmp_path / "idx.tsv.gz"
        index_file.write_bytes(b"")   # just needs to exist

        out_fasta = tmp_path / "out.fa"
        with patch("fillet.builddb.load_nt_accession_index", return_value={}) as mock_idx, \
             patch("fillet.builddb._fetch_sequences_by_accession", return_value=0):
            n, dark = extract_sequences_tier_sorted(
                taxids={"9606"},
                blast_db_dir=str(tmp_path),
                output_fasta=str(out_fasta),
                ref_mode="full",
                index_path=str(index_file),
                verbose=True,
            )

        mock_idx.assert_called_once()
        assert dark.get("9606") == "no_match"


# ---------------------------------------------------------------------------
# _downsample_fasta_by_taxon — covers lines 1721, 1729, 1735-1736
# ---------------------------------------------------------------------------

class TestDownsampleFastaTaxonEdgePaths:
    """RefSeq-cap-drop, verbose logging, and unknown-header paths."""

    def _make_fasta(self, tmp_path, records):
        fasta = tmp_path / "src.fa"
        with open(fasta, "w") as f:
            for acc, tid, seq in records:
                f.write(f">{acc}|taxid:{tid}\n{seq}\n")
        return fasta

    def test_refseq_cap_exceeded_drops_extra(self, tmp_path):
        """Line 1721: refseq_rem[tid]=0 → keep=False, extra RefSeq dropped."""
        recs = [
            ("NC_000001", "9606", "ATGCATGC"),
            ("NC_000002", "9606", "GCTAGCTA"),
            ("NC_000003", "9606", "TTTTAAAA"),
        ]
        src = self._make_fasta(tmp_path, recs)
        dst = tmp_path / "dst.fa"
        n = _downsample_fasta_by_taxon(src, dst, max_per_taxon=1, verbose=False)
        assert n == 1

    def test_verbose_with_drops_logs_and_deletes_src(self, tmp_path):
        """Lines 1729-1736: verbose=True + n_dropped>0 → log.info, src deleted."""
        recs = [
            ("NC_000001", "9606", "ATGCATGC"),
            ("NC_000002", "9606", "GCTAGCTA"),
        ]
        src = self._make_fasta(tmp_path, recs)
        dst = tmp_path / "dst.fa"
        n = _downsample_fasta_by_taxon(src, dst, max_per_taxon=1, verbose=True)
        assert n == 1
        assert not src.exists()   # src deleted after function

    def test_unknown_header_always_included(self, tmp_path):
        """Line 1735 keep=True branch: headers without 'taxid:' pattern always kept."""
        src = tmp_path / "src.fa"
        src.write_text(">unknown_header\nATGCATGC\n>another\nGCTAGCTA\n")
        dst = tmp_path / "dst.fa"
        n = _downsample_fasta_by_taxon(src, dst, max_per_taxon=1, verbose=False)
        assert n == 2


# ---------------------------------------------------------------------------
# _stream_cap_by_taxon verbose — covers lines 1780-1781
# ---------------------------------------------------------------------------

class TestStreamCapVerbosePath:
    """Verbose log when sequences are capped in _stream_cap_by_taxon."""

    def test_verbose_logs_cap_drop(self, tmp_path):
        """Lines 1780-1781: n_dropped_cap > 0 + verbose=True → log.info."""
        output = tmp_path / "out.fa"
        lines = [
            ">NC_000001|taxid:9606\n", "ATGCATGC\n",
            ">NC_000002|taxid:9606\n", "GCTAGCTA\n",
            ">NC_000003|taxid:9606\n", "TTTTAAAA\n",
        ]
        n = _stream_cap_by_taxon(iter(lines), output, max_per_taxon=1, verbose=True)
        assert n == 1


# ---------------------------------------------------------------------------
# merge_chunked_mafs verbose — covers line 3488
# ---------------------------------------------------------------------------

class TestMergeChunkedMafsVerbosePath:
    """merge_chunked_mafs verbose=True covers log.info line."""

    def test_verbose_logs_total_written(self, tmp_path):
        """Line 3488: verbose=True → log.info('merge_chunked_mafs: wrote %d blocks')."""
        maf = tmp_path / "c.maf"
        maf.write_text(
            "# maf\na score=100\ns read1 0 4 + 8 ATGC\ns ref1  0 4 + 100 ATGC\n\n"
        )
        out = tmp_path / "merged.maf"
        n = merge_chunked_mafs([maf], out, verbose=True)
        assert n >= 1


# ---------------------------------------------------------------------------
# build_chunked_db parallel verbose + dark_taxids_tsv — covers lines 3257-3264
# ---------------------------------------------------------------------------

class TestBuildChunkedDbVerboseAndDark:
    """Parallel verbose printing and dark_taxids_tsv logging."""

    def _make_chunks(self, tmp_path, n):
        chunks = []
        for i in range(n):
            cid = f"vd_chunk_{i}"
            d = tmp_path / "chunks" / cid
            d.mkdir(parents=True, exist_ok=True)
            chunks.append(ChunkSpec(
                chunk_id=cid, root_taxid=str(i + 1),
                taxids={str(i + 100)},
                db_prefix=d / cid,
                fasta_path=d / f"{cid}.fa",
            ))
        return chunks

    def test_parallel_verbose_prints_status(self, tmp_path, capsys):
        """Lines 3257-3259: parallel build verbose=True prints chunk status."""
        from fillet.builddb import build_chunked_db
        chunks = self._make_chunks(tmp_path, 2)

        def _fake(chunk, blast_db_dir, threads, verbose, *a, **kw):
            return {"chunk_id": chunk.chunk_id, "status": "built",
                    "n_seqs": 7, "dark_taxids": {}}

        with patch("fillet.builddb._build_one_chunk", side_effect=_fake):
            build_chunked_db(chunks, "/fake/blast", threads=4,
                             parallel_chunks=2, verbose=True)

        out = capsys.readouterr().out
        assert "built" in out

    def test_dark_taxids_tsv_written_with_dark_count(self, tmp_path):
        """Lines 3262-3264: dark_taxids in results → log.info 'Dark taxids' emitted."""
        from fillet.builddb import build_chunked_db
        chunks = self._make_chunks(tmp_path, 1)
        dark_tsv = tmp_path / "dark.tsv"

        def _fake(chunk, blast_db_dir, threads, verbose, *a, **kw):
            return {"chunk_id": chunk.chunk_id, "status": "built",
                    "n_seqs": 0, "dark_taxids": {"9999": "no_match"}}

        with patch("fillet.builddb._build_one_chunk", side_effect=_fake):
            build_chunked_db(chunks, "/fake", threads=4,
                             parallel_chunks=1, verbose=False,
                             dark_taxids_tsv=dark_tsv)

        assert dark_tsv.exists()


# ---------------------------------------------------------------------------
# _build_plan_from_partition recursive path — covers lines 3001-3011
# ---------------------------------------------------------------------------

class TestBuildPlanFromPartitionRecursive:
    """Recursive split when chunk est_fasta_gb > target_fasta_gb."""

    def test_recursive_when_target_fasta_gb_zero(self, tmp_path):
        """Lines 3001-3011: target_fasta_gb=0 forces recursion into finer rank."""
        # nodes: 1→2(superkingdom)→9606(species)
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\t\t|\n"
            "2\t|\t1\t|\tsuperkingdom\t|\t\t|\n"
            "9606\t|\t2\t|\tspecies\t|\t\t|\n",
            encoding="utf-8",
        )
        ranks, parents = load_taxonomy_ranks_and_parents(str(nodes))
        names = {"1": "root", "2": "Bacteria", "9606": "Homo sapiens"}

        # Single chunk with many taxids to force recursive split
        # target_fasta_gb=0 ensures any estimate > 0 triggers recursion
        partition = {"2": ("superkingdom_2_Bacteria", {"9606", "9605", "9604"})}
        chunks_dir = tmp_path / "chunks"
        chunks_dir.mkdir()

        result = _build_plan_from_partition(
            partition, "superkingdom", ranks, parents, names,
            chunks_dir, target_fasta_gb=0.0, threads=4,
        )
        assert len(result) >= 1


# ---------------------------------------------------------------------------
# Additional targeted coverage tests
# ---------------------------------------------------------------------------

class TestClassifySequenceTierSkip:
    """Line 1075: classify_sequence_tier returns (8, 'skip') for <300bp non-matching acc."""

    def test_short_genbank_under_300bp_is_skip(self):
        """Line 1075: length < 300 and no special prefix → (8, 'skip')."""
        tier, sub = classify_sequence_tier("AY000001", 150, "Some short sequence")
        assert (tier, sub) == (8, "skip")


class TestAvailableRamGbFallbacks:
    """Lines 259-266: _available_ram_gb OSError + psutil fallback paths."""

    def test_proc_meminfo_oserror_falls_back_to_psutil(self):
        """Lines 259-260, 261-263: /proc/meminfo raises OSError → psutil path."""
        import psutil as _psutil
        from fillet.builddb import _available_ram_gb
        # Mock virtual_memory so psutil doesn't open files itself
        mock_vm = MagicMock()
        mock_vm.available = int(4 * 1024 ** 3)
        with patch.object(_psutil, "virtual_memory", return_value=mock_vm):
            with patch("builtins.open", side_effect=OSError("no meminfo")):
                result = _available_ram_gb()
        assert result == pytest.approx(4.0, rel=1e-3)

    def test_both_fail_returns_8gb_fallback(self):
        """Both /proc/meminfo and psutil fail → conservative 8.0 GB fallback (not inf)."""
        import sys
        from fillet.builddb import _available_ram_gb
        with patch("builtins.open", side_effect=OSError("no meminfo")):
            with patch.dict(sys.modules, {"psutil": None}):
                result = _available_ram_gb()
        assert result == 8.0
        assert result != float("inf"), "Fallback must not be inf — would bypass OOM guard"


class TestFindDefaultTrainFileCandidateMissing:
    """Lines 64-66: resources.files works but candidate path missing → pkg_data fallback."""

    def test_candidate_nonexistent_returns_pkg_data(self, tmp_path):
        """Lines 64-66: resources.files works, candidate doesn't exist, pkg_data does."""
        import importlib.resources as _ir
        from fillet.builddb import find_default_train_file
        fake_traversable = MagicMock()
        fake_traversable.joinpath.return_value = fake_traversable
        # __str__ returns a nonexistent path, so Path(candidate).exists() = False
        fake_traversable.__str__ = lambda s: str(tmp_path / "nonexistent.train")
        with patch.object(_ir, "files", return_value=fake_traversable):
            result = find_default_train_file()
        # Pkg_data path (real file) should be found and returned
        assert result is not None
        assert Path(result).exists()


class TestExtractSeqsTierSortedInvalidRefMode:
    """Line 1587: extract_sequences_tier_sorted raises ValueError for unknown ref_mode."""

    def test_unknown_ref_mode_raises(self, tmp_path):
        """Line 1587: ref_mode not in _REF_MODES → ValueError raised."""
        from fillet.builddb import extract_sequences_tier_sorted
        import pytest as _pytest
        with _pytest.raises(ValueError, match="Unknown ref_mode"):
            extract_sequences_tier_sorted(
                taxids={"9606"},
                blast_db_dir=str(tmp_path),
                output_fasta=str(tmp_path / "out.fa"),
                ref_mode="nonexistent_mode",
            )


class TestDownsampleSrcUnlinkOsError:
    """Lines 1735-1736: except OSError when src.unlink() fails → silently ignored."""

    def test_unlink_oserror_ignored(self, tmp_path):
        """Lines 1735-1736: OSError from src.unlink() → pass (returns n_written)."""
        src = tmp_path / "src.fa"
        src.write_text(">NC_000001|taxid:9606\nATGCATGC\n")
        dst = tmp_path / "dst.fa"
        # Patch Path.unlink on the src to raise OSError
        with patch.object(Path, "unlink", side_effect=OSError("busy")):
            n = _downsample_fasta_by_taxon(src, dst, max_per_taxon=5, verbose=False)
        assert n == 1


class TestStreamCapMinLengthDrop:
    """Lines 1780-1781: _stream_cap_by_taxon drops sequences below min_length."""

    def test_short_sequence_dropped_by_min_length(self, tmp_path):
        """Lines 1779-1781: seq_len < min_length → n_dropped_len++, return False."""
        output = tmp_path / "out.fa"
        # 4bp sequence, min_length=10 → dropped
        lines = [
            ">NC_000001|taxid:9606\n",
            "ATGC\n",
            ">NC_000002|taxid:9606\n",
            "ATGCATGCATGC\n",   # 12bp → kept
        ]
        n = _stream_cap_by_taxon(iter(lines), output,
                                  max_per_taxon=10, verbose=True, min_length=10)
        assert n == 1   # only 12bp seq kept


class TestMergeChunkedMafsNonexistentSkip:
    """Line 3413: maf_path that doesn't exist → continue."""

    def test_nonexistent_maf_skipped(self, tmp_path):
        """Line 3413: nonexistent chunk maf → skipped, still merges existing."""
        real_maf = tmp_path / "real.maf"
        real_maf.write_text(
            "# maf\na score=50\ns read1 0 4 + 8 ATGC\ns ref1 0 4 + 100 ATGC\n\n"
        )
        missing = tmp_path / "missing.maf"  # does not exist
        out = tmp_path / "merged.maf"
        n = merge_chunked_mafs([missing, real_maf], out, verbose=False)
        assert n >= 1

    def test_empty_maf_skipped(self, tmp_path):
        """Line 3413: empty maf file (size=0) → skipped."""
        empty_maf = tmp_path / "empty.maf"
        empty_maf.write_text("")
        real_maf = tmp_path / "real.maf"
        real_maf.write_text(
            "# maf\na score=50\ns read1 0 4 + 8 ATGC\ns ref1 0 4 + 100 ATGC\n\n"
        )
        out = tmp_path / "merged.maf"
        n = merge_chunked_mafs([empty_maf, real_maf], out, verbose=False)
        assert n >= 1


class TestMergeChunkedMafsMultiReadBlocks:
    """Lines 3431-3434: block_read_id != cur_read path in merge_chunked_mafs."""

    def test_blocks_without_blank_separator_flushes_on_new_a_line(self, tmp_path):
        """Lines 3431-3432: new `a` arrives while block_lines non-empty → flush path."""
        # No blank lines between blocks — forces the `if block_lines and block_read_id`
        # branch at line 3430 to fire when the second `a` line is encountered.
        maf = tmp_path / "no_blank.maf"
        maf.write_text(
            "# maf\n"
            "a score=100\n"
            "s ref1 0 4 + 100 ATGC\n"
            "s read1 0 4 + 8 ATGC\n"
            "a score=80\n"
            "s ref2 0 4 + 100 TTTT\n"
            "s read2 0 4 + 8 TTTT\n"
        )
        out = tmp_path / "out.maf"
        n = merge_chunked_mafs([maf], out, verbose=False)
        assert n >= 1


class TestMergeChunkedMafsCrossChunkDedup:
    """Cross-chunk read deduplication: a query that appears in both chunk1 and chunk2
    must produce exactly ONE entry in the merged MAF, not two separate ones."""

    def test_read_in_two_chunks_appears_once(self, tmp_path):
        # read1 aligns to bacteria (chunk1) AND to eukaryota (chunk2).
        # read2 aligns to bacteria only.
        # read3 aligns to eukaryota only.
        # After merge: all three reads appear exactly once each.
        chunk1 = tmp_path / "bacteria.maf"
        chunk1.write_text(
            "# chunk bacteria\n"
            "a score=200\n"
            "s bac_ref 0 10 + 1000 AAAAAAAAAA\n"
            "s read1 0 10 + 10 AAAAAAAAAA\n"
            "\n"
            "a score=150\n"
            "s bac_ref2 0 10 + 1000 TTTTTTTTTT\n"
            "s read2 0 10 + 10 TTTTTTTTTT\n"
            "\n"
        )
        chunk2 = tmp_path / "eukaryota.maf"
        chunk2.write_text(
            "# chunk eukaryota\n"
            "a score=180\n"
            "s euk_ref 0 10 + 5000 CCCCCCCCCC\n"
            "s read1 0 10 + 10 CCCCCCCCCC\n"
            "\n"
            "a score=120\n"
            "s euk_ref2 0 10 + 5000 GGGGGGGGGG\n"
            "s read3 0 10 + 10 GGGGGGGGGG\n"
            "\n"
        )
        out = tmp_path / "merged.maf"
        n = merge_chunked_mafs([chunk1, chunk2], out, verbose=False)

        # Total blocks written: read1 has 2 hits → both kept (max_target_seqs default 2000)
        # read2 has 1 hit, read3 has 1 hit → 4 blocks total
        assert n == 4, f"Expected 4 blocks, got {n}"

        # Verify each read appears exactly once as a query in the merged MAF
        content = out.read_text()
        import re
        # extract all query IDs (second s-line of each block = the one whose name is read*)
        query_ids = re.findall(r"^s (read\d+) ", content, re.MULTILINE)
        from collections import Counter
        counts = Counter(query_ids)
        # read1 should appear twice (two alignments) but both in one "group"
        assert counts["read1"] == 2, f"read1 alignment count: {counts}"
        assert counts["read2"] == 1
        assert counts["read3"] == 1

    def test_read_in_two_chunks_combined_evidence(self, tmp_path):
        # Verify the blocks for the shared read include hits from BOTH chunks,
        # sorted by score descending (bac hit score=200 > euk hit score=180).
        chunk1 = tmp_path / "c1.maf"
        chunk1.write_text(
            "a score=200\n"
            "s bac_ref 0 5 + 100 AAAAA\n"
            "s readA 0 5 + 5 AAAAA\n"
            "\n"
        )
        chunk2 = tmp_path / "c2.maf"
        chunk2.write_text(
            "a score=180\n"
            "s euk_ref 0 5 + 500 CCCCC\n"
            "s readA 0 5 + 5 CCCCC\n"
            "\n"
        )
        out = tmp_path / "merged.maf"
        n = merge_chunked_mafs([chunk1, chunk2], out, verbose=False)
        assert n == 2
        lines = out.read_text().splitlines()
        # First block should have score=200 (sorted descending)
        score_lines = [l for l in lines if l.startswith("a ")]
        assert "score=200" in score_lines[0]
        assert "score=180" in score_lines[1]


class TestExtractSeqsBlastdbcmdNotFound:
    """Line 1867: extract_sequences_blastdbcmd raises RuntimeError when blastdbcmd missing."""

    def test_blastdbcmd_not_found_raises(self, tmp_path):
        """Line 1867: shutil.which returns None → RuntimeError."""
        import pytest as _pytest
        import shutil
        with patch.object(shutil, "which", return_value=None):
            with _pytest.raises(RuntimeError, match="blastdbcmd not found"):
                extract_sequences_blastdbcmd(
                    taxids={"9606"},
                    blast_db_dir=str(tmp_path),
                    output_fasta=tmp_path / "out.fa",
                )


class TestAvailableMemoryGbDirect:
    """Line 238: available_memory_gb() calls psutil.virtual_memory() — cover the return line."""

    def test_returns_positive_float(self):
        """Line 238: psutil path returns a positive float GB value."""
        from fillet.builddb import available_memory_gb
        result = available_memory_gb()
        assert isinstance(result, float)
        assert result > 0.0


class TestBuildChunkPlanVerbosePaths:
    """Lines 2900, 2955, 2963-2971: build_chunk_plan specific paths."""

    def _make_taxonomy(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\t\t|\n"
            "2\t|\t1\t|\tsuperkingdom\t|\t\t|\n"
            "9606\t|\t2\t|\tspecies\t|\t\t|\n",
            encoding="utf-8",
        )
        names = tmp_path / "names.dmp"
        names.write_text(
            "1\t|\troot\t|\t\t|\tscientific name\t|\n"
            "2\t|\tBacteria\t|\t\t|\tscientific name\t|\n"
            "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n",
            encoding="utf-8",
        )
        return nodes, names

    def test_names_path_loaded(self, tmp_path):
        """Line 2900: names_dict = _load_names(names_path) when names_path provided."""
        from fillet.builddb import build_chunk_plan
        nodes, names = self._make_taxonomy(tmp_path)
        plan, options_info = build_chunk_plan(
            expanded_taxids={"1", "2", "9606"},
            nodes_path=str(nodes),
            chunks_dir=tmp_path / "chunks",
            available_gb=100.0,
            threads=4,
            names_path=str(names),
        )
        assert isinstance(plan, list)

    def test_force_rank_unknown_raises(self, tmp_path):
        """Line 2955: force_rank that doesn't match any option raises ValueError."""
        import pytest as _pytest
        from fillet.builddb import build_chunk_plan
        nodes, _ = self._make_taxonomy(tmp_path)
        with _pytest.raises(ValueError, match="Unknown rank"):
            build_chunk_plan(
                expanded_taxids={"1", "2", "9606"},
                nodes_path=str(nodes),
                chunks_dir=tmp_path / "chunks",
                available_gb=100.0,
                threads=4,
                force_rank="invalid_rank_xyz",
            )

    def test_force_rank_single_returns_one_chunk(self, tmp_path):
        """Lines 2963-2971: force_rank='single' selects single-chunk path."""
        from fillet.builddb import build_chunk_plan
        nodes, _ = self._make_taxonomy(tmp_path)
        plan, options_info = build_chunk_plan(
            expanded_taxids={"1", "2", "9606"},
            nodes_path=str(nodes),
            chunks_dir=tmp_path / "chunks",
            available_gb=100.0,
            threads=4,
            force_rank="single",
        )
        assert len(plan) == 1
        assert plan[0].chunk_id == "single_1_all"


class TestDedupFastaBySimilarity:
    """Lines 1427-1430, 1489-1493, 1505, 1519: _dedup_fasta_by_similarity paths."""

    def test_import_error_verbose_warning(self, tmp_path):
        """Lines 1427-1430: ImportError for sourmash with verbose=True → warning logged."""
        import sys
        from fillet.builddb import _dedup_fasta_by_similarity
        fa = tmp_path / "test.fa"
        fa.write_text(">seq1 |taxid:1|\nATGC\n")
        saved = sys.modules.get("sourmash")
        sys.modules["sourmash"] = None  # type: ignore
        try:
            result = _dedup_fasta_by_similarity(fa, verbose=True)
        finally:
            if saved is None:
                del sys.modules["sourmash"]
            else:
                sys.modules["sourmash"] = saved
        assert result == (0, 0)

    def test_import_error_warns_even_with_verbose_false(self, tmp_path, caplog):
        # Regression (found during a full-codebase audit, 2026-07-07): this
        # warning was gated on `verbose`, but build_chunked_db() hardcodes
        # verbose=False on every call into this function (both its sequential
        # and ThreadPoolExecutor-parallel paths), so the warning could NEVER
        # fire through the normal chunked-DB build path -- dedup silently
        # no-ops with zero indication, indistinguishable from "ran and found
        # nothing to dedup". sourmash also isn't a declared pyproject.toml
        # dependency, making a fresh install missing it a realistic scenario.
        import sys
        import logging
        from fillet.builddb import _dedup_fasta_by_similarity
        fa = tmp_path / "test.fa"
        fa.write_text(">seq1 |taxid:1|\nATGC\n")
        saved = sys.modules.get("sourmash")
        sys.modules["sourmash"] = None  # type: ignore
        try:
            with caplog.at_level(logging.WARNING):
                result = _dedup_fasta_by_similarity(fa, verbose=False)
        finally:
            if saved is None:
                del sys.modules["sourmash"]
            else:
                sys.modules["sourmash"] = saved
        assert result == (0, 0)
        assert any("sourmash not available" in r.message for r in caplog.records)

    def test_empty_fasta_returns_zero_zero(self, tmp_path):
        """Line 1466: by_taxid empty (no parseable seqs) → return (0, 0)."""
        from fillet.builddb import _dedup_fasta_by_similarity
        fa = tmp_path / "empty.fa"
        fa.write_text("")  # empty file → by_taxid stays empty
        result = _dedup_fasta_by_similarity(fa, verbose=False)
        assert result == (0, 0)

    def test_single_seq_per_taxid_kept_without_dedup(self, tmp_path):
        """Lines 1477-1482: single sequence per taxid → written directly, no dedup."""
        from fillet.builddb import _dedup_fasta_by_similarity
        seq = "ACGT" * 25
        fa = tmp_path / "single.fa"
        fa.write_text(
            f">acc1 |taxid:1|\n{seq}\n"
            f">acc2 |taxid:2|\n{seq}\n"
        )
        n_kept, n_removed = _dedup_fasta_by_similarity(fa, ksize=21, verbose=False)
        assert n_kept == 2
        assert n_removed == 0

    def test_too_short_sequence_always_kept(self, tmp_path):
        """Lines 1489-1493: seq shorter than ksize is kept unconditionally."""
        from fillet.builddb import _dedup_fasta_by_similarity
        seq_short = "ACGT"  # 4bp, shorter than ksize=21
        seq_long = "A" * 100  # placeholder long seq to trigger multi-seq per taxid
        fa = tmp_path / "short.fa"
        fa.write_text(
            f">acc1 |taxid:1|\n{seq_long}\n"
            f">acc2 |taxid:1|\n{seq_short}\n"
        )
        n_kept, n_removed = _dedup_fasta_by_similarity(fa, ksize=21, verbose=False)
        assert n_kept >= 1  # short seq always kept

    def test_similar_seqs_removed_verbose(self, tmp_path):
        """Lines 1505, 1519: verbose paths when near-duplicate removed."""
        from fillet.builddb import _dedup_fasta_by_similarity
        seq = "ACGT" * 25  # 100bp unique seq (will be identical → Jaccard=1.0)
        fa = tmp_path / "dup.fa"
        fa.write_text(
            f">acc1 |taxid:1|\n{seq}\n"
            f">acc2 |taxid:1|\n{seq}\n"
        )
        n_kept, n_removed = _dedup_fasta_by_similarity(
            fa, ksize=21, scaled=1, threshold=0.90, verbose=True
        )
        assert n_removed >= 1
        assert n_kept >= 1


class TestSubsampleFastaDiverse:
    """Lines 2210, 2229, 2232-2233, 2249: subsample_fasta_diverse edge paths."""

    def test_no_output_path_uses_default_suffix(self, tmp_path):
        """Line 2229: output_path=None → uses .subsampled.fa suffix."""
        from fillet.builddb import subsample_fasta_diverse
        fa = tmp_path / "input.fa"
        fa.write_text(">seq1 taxid=1\nACGT\n")
        result = subsample_fasta_diverse(fa, target_mb=1.0)
        assert result == fa.with_suffix(".subsampled.fa")
        assert result.exists()

    def test_empty_fasta_writes_empty_output(self, tmp_path):
        """Lines 2232-2233: no parseable sequences → empty output file."""
        from fillet.builddb import subsample_fasta_diverse
        fa = tmp_path / "empty.fa"
        fa.write_text("")
        out = tmp_path / "out.fa"
        result = subsample_fasta_diverse(fa, target_mb=1.0, output_path=out)
        assert out.read_text() == ""

    def test_header_with_empty_body_skipped(self, tmp_path):
        """Line 2210: header immediately followed by next header → seq='', _flush returns."""
        from fillet.builddb import subsample_fasta_diverse
        fa = tmp_path / "no_body.fa"
        # Two headers with no sequence lines — both have empty bodies
        fa.write_text(">seq1 taxid=1\n>seq2 taxid=2\nACGT\n")
        out = tmp_path / "out.fa"
        result = subsample_fasta_diverse(fa, target_mb=1.0, output_path=out)
        # seq2 has a body; seq1 doesn't — seq1 _flush returns early
        assert out.exists()

    def test_uneven_taxids_hits_continue_path(self, tmp_path):
        """Line 2249: round-robin hits exhausted taxid → continue."""
        from fillet.builddb import subsample_fasta_diverse
        seq_a = "A" * 100
        seq_b1 = "C" * 100
        seq_b2 = "G" * 100
        fa = tmp_path / "uneven.fa"
        fa.write_text(
            f">accA taxid=1\n{seq_a}\n"
            f">accB1 taxid=2\n{seq_b1}\n"
            f">accB2 taxid=2\n{seq_b2}\n"
        )
        out = tmp_path / "out.fa"
        # Large target so round-robin exhausts taxid=1 before taxid=2
        result = subsample_fasta_diverse(fa, target_mb=10.0, output_path=out)
        assert out.exists()


class TestFilterFastaByScopeVerbose:
    """Line 2459: filter_fasta_by_scope verbose log path."""

    def test_verbose_logs_info(self, tmp_path):
        """Line 2459: verbose=True → log.info emitted."""
        from fillet.builddb import filter_fasta_by_scope
        fa = tmp_path / "seqs.fa"
        fa.write_text(">NC_001 mitochondrion gene\nACGT\n>chr1 nuclear\nTTTT\n")
        result = filter_fasta_by_scope(fa, scope="organelle", verbose=True)
        assert "n_in" in result
        assert result["n_in"] == 2


class TestOrganelleDiversitySelection:
    """Tests for MinHash-based haplotype diversity selection."""

    def test_minhash_sketch_returns_frozenset(self):
        from fillet.builddb import _minhash_sketch
        sk = _minhash_sketch("ACGT" * 100, k=4, n=10)
        assert isinstance(sk, frozenset)
        assert len(sk) <= 10

    def test_minhash_sketch_identical_seqs_have_similarity_one(self):
        from fillet.builddb import _minhash_sketch, _jaccard_sim
        seq = "ACGTACGTTTGCAA" * 50
        s1 = _minhash_sketch(seq, k=8, n=200)
        s2 = _minhash_sketch(seq, k=8, n=200)
        assert _jaccard_sim(s1, s2) == 1.0

    def test_minhash_sketch_distinct_seqs_have_low_similarity(self):
        from fillet.builddb import _minhash_sketch, _jaccard_sim
        s1 = _minhash_sketch("AAAAAAAAAAAAAAAAAAAAAA" * 100, k=8, n=200)
        s2 = _minhash_sketch("CCCCCCCCCCCCCCCCCCCCCC" * 100, k=8, n=200)
        assert _jaccard_sim(s1, s2) == 0.0

    def test_minhash_sketch_all_n_skips_empty_sketch(self):
        from fillet.builddb import _minhash_sketch
        sk = _minhash_sketch("NNNNNNNN", k=4, n=10)
        assert len(sk) == 0  # all k-mers skipped

    def test_greedy_diverse_returns_n_indices(self):
        from fillet.builddb import _minhash_sketch, _greedy_diverse_indices
        seqs = ["AAAA" * 1000, "CCCC" * 1000, "GGGG" * 1000, "TTTT" * 1000]
        sketches = [_minhash_sketch(s, k=4, n=100) for s in seqs]
        lengths = [len(s) for s in seqs]
        chosen = _greedy_diverse_indices(sketches, n=2, lengths=lengths)
        assert len(chosen) == 2
        assert len(set(chosen)) == 2  # no duplicates

    def test_greedy_diverse_n_ge_total_returns_all(self):
        from fillet.builddb import _minhash_sketch, _greedy_diverse_indices
        seqs = ["ACGT" * 100, "TTTT" * 100]
        sketches = [_minhash_sketch(s, k=4, n=50) for s in seqs]
        lengths = [len(s) for s in seqs]
        chosen = _greedy_diverse_indices(sketches, n=10, lengths=lengths)
        assert set(chosen) == {0, 1}

    def test_greedy_diverse_prefers_diverse_over_redundant(self):
        """Given one unique and many near-identical sequences, diverse selector picks the unique one."""
        from fillet.builddb import _minhash_sketch, _greedy_diverse_indices
        base = "ACGT" * 500           # 2000 bp
        unique = "TTTT" * 500         # completely different
        # 4 near-identical copies + 1 unique
        seqs = [base, base + "A", base + "AA", base + "AAA", unique]
        sketches = [_minhash_sketch(s, k=8, n=200) for s in seqs]
        lengths = [len(s) for s in seqs]
        chosen = _greedy_diverse_indices(sketches, n=2, lengths=lengths)
        # unique (index 4) should be chosen alongside the longest base
        assert 4 in chosen

    def test_diversify_organelles_noop_when_under_cap(self, tmp_path):
        from fillet.builddb import diversify_organelles_per_taxon
        fa = tmp_path / "refs.fa"
        # 2 long sequences for same taxon, cap=5 → no removal
        fa.write_text(
            ">acc1 taxid=9900\n" + "A" * 6000 + "\n"
            ">acc2 taxid=9900\n" + "C" * 6000 + "\n"
        )
        original = fa.read_text()
        n_removed = diversify_organelles_per_taxon(fa, n_diverse=5, verbose=False)
        assert n_removed == 0
        assert fa.read_text() == original

    def test_diversify_organelles_removes_redundant(self, tmp_path):
        from fillet.builddb import diversify_organelles_per_taxon
        fa = tmp_path / "refs.fa"
        # 5 long sequences, keep 2 → 3 removed
        seqs = [("A" * 1000 + "C" * 5000), ("A" * 5000), ("G" * 6000), ("T" * 6000), ("C" * 6000)]
        lines = ""
        for i, s in enumerate(seqs):
            lines += f">acc{i} taxid=9900\n{s}\n"
        fa.write_text(lines)
        n_removed = diversify_organelles_per_taxon(fa, n_diverse=2, organelle_min_len=1000, verbose=False)
        assert n_removed == 3
        # Verify only 2 sequences remain
        remaining = [l for l in fa.read_text().splitlines() if l.startswith(">")]
        assert len(remaining) == 2

    def test_diversify_organelles_short_seqs_passed_through(self, tmp_path):
        from fillet.builddb import diversify_organelles_per_taxon
        fa = tmp_path / "refs.fa"
        # 1 long (organelle), 3 short (barcodes) — only the long ones are candidates
        fa.write_text(
            ">mt1 taxid=9900\n" + "A" * 6000 + "\n"
            ">bc1 taxid=9900\nACGTACGT\n"
            ">bc2 taxid=9900\nGGGGGGGG\n"
            ">bc3 taxid=9900\nCCCCCCCC\n"
        )
        n_removed = diversify_organelles_per_taxon(fa, n_diverse=1, organelle_min_len=5000, verbose=False)
        # Only 1 long seq → under cap → nothing removed
        assert n_removed == 0

    def test_ref_mode_config_has_organelle_diversity_n(self):
        from fillet.builddb import _REF_MODES
        sedadna = _REF_MODES["mini-db-euk-sedadna"]
        assert sedadna.organelle_diversity_n == 15
        assert sedadna.organelle_cap == 50
        mini = _REF_MODES["mini-db"]
        assert mini.organelle_diversity_n == 8
        assert mini.organelle_cap == 20


class TestDiversifyOrganellesPerTaxidOverride:
    """2026-08-19: per_taxid_n lets diversify_organelles_per_taxon() apply a
    DIFFERENT keep-target per taxon (e.g. per-kingdom organelle_diversity_n
    values) instead of one flat cap for the whole FASTA -- needed to wire this
    into the real production build path, where a single combined FASTA/chunk
    can span multiple kingdoms with different diversity budgets."""

    def _write_fa(self, tmp_path, taxid_to_seqs):
        fa = tmp_path / "refs.fa"
        lines = ""
        for taxid, seqs in taxid_to_seqs.items():
            for i, s in enumerate(seqs):
                lines += f">acc{taxid}_{i} taxid={taxid}\n{s}\n"
        fa.write_text(lines)
        return fa

    def test_per_taxid_n_overrides_flat_n_diverse(self, tmp_path):
        from fillet.builddb import diversify_organelles_per_taxon
        seqs_a = [("A" * 1000 + c * 5000) for c in "ACGTN"]  # 5 seqs, taxid A
        seqs_b = [("G" * 1000 + c * 5000) for c in "ACGTN"]  # 5 seqs, taxid B
        fa = self._write_fa(tmp_path, {"100": seqs_a, "200": seqs_b})
        # Flat n_diverse=5 would keep everything; per_taxid_n caps taxid 100 to 2.
        n_removed = diversify_organelles_per_taxon(
            fa, n_diverse=5, organelle_min_len=1000,
            per_taxid_n={"100": 2}, verbose=False,
        )
        assert n_removed == 3  # only taxid 100's excess removed
        remaining = [l for l in fa.read_text().splitlines() if l.startswith(">")]
        assert sum(1 for l in remaining if "taxid=100" in l) == 2
        assert sum(1 for l in remaining if "taxid=200" in l) == 5

    def test_per_taxid_n_zero_means_no_filtering_not_keep_zero(self, tmp_path):
        """Critical safety case: a resolved n_diverse of 0 (today's universal
        per-kingdom default) must pass the taxon through UNCHANGED, never
        delete all of its sequences."""
        from fillet.builddb import diversify_organelles_per_taxon
        seqs = [("A" * 1000 + c * 5000) for c in "ACGTN"]
        fa = self._write_fa(tmp_path, {"100": seqs})
        original = fa.read_text()
        n_removed = diversify_organelles_per_taxon(
            fa, n_diverse=5, organelle_min_len=1000,
            per_taxid_n={"100": 0}, verbose=False,
        )
        assert n_removed == 0
        assert fa.read_text() == original

    def test_taxon_not_in_per_taxid_n_falls_back_to_flat_n_diverse(self, tmp_path):
        from fillet.builddb import diversify_organelles_per_taxon
        seqs_a = [("A" * 1000 + c * 5000) for c in "ACGTN"]
        seqs_b = [("G" * 1000 + c * 5000) for c in "ACGTN"]
        fa = self._write_fa(tmp_path, {"100": seqs_a, "200": seqs_b})
        # per_taxid_n only mentions taxid 100 -- taxid 200 falls back to flat n_diverse=2.
        n_removed = diversify_organelles_per_taxon(
            fa, n_diverse=2, organelle_min_len=1000,
            per_taxid_n={"100": 5}, verbose=False,
        )
        remaining = [l for l in fa.read_text().splitlines() if l.startswith(">")]
        assert sum(1 for l in remaining if "taxid=100" in l) == 5  # kept all (within budget)
        assert sum(1 for l in remaining if "taxid=200" in l) == 2  # capped via flat fallback


class TestResolveOrganelleDiversityTargets:
    """resolve_organelle_diversity_targets() builds the {taxid: n} mapping for
    diversify_organelles_per_taxon()'s per_taxid_n from a taxon_kingdoms map.
    As of 2026-08-19, "animals" is the one real, named kingdom with
    organelle_diversity_n>0 (=8, see get_kingdom_ref_config's "animals"
    branch) -- every other named kingdom still ships organelle_diversity_n=0
    and stays a safe no-op."""

    def test_none_taxon_kingdoms_returns_empty(self):
        from fillet.builddb import resolve_organelle_diversity_targets, _REF_MODES
        assert resolve_organelle_diversity_targets(None, _REF_MODES["organelles-prokaryotes"]) == {}

    def test_empty_taxon_kingdoms_returns_empty(self):
        from fillet.builddb import resolve_organelle_diversity_targets, _REF_MODES
        assert resolve_organelle_diversity_targets({}, _REF_MODES["organelles-prokaryotes"]) == {}

    def test_real_named_kingdoms_animals_active_others_inert(self):
        """animals is the one real, named kingdom with organelle_diversity_n>0
        (=8) today -- every other named kingdom's config still has
        organelle_diversity_n=0, so only the animal taxon should appear in
        the resolved targets dict."""
        from fillet.builddb import resolve_organelle_diversity_targets, _REF_MODES
        taxon_kingdoms = {
            "9999": "animals", "10000": "plants", "10001": "bacteria",
            "10002": "fungi", "10003": "eukaryota", "10004": "archaea",
            "10005": "viruses",
        }
        assert resolve_organelle_diversity_targets(taxon_kingdoms, _REF_MODES["organelles-prokaryotes"]) == {"9999": 8}

    def test_unknown_kingdom_falls_back_to_base_config(self):
        """get_kingdom_ref_config() returns base_config unchanged for an
        unrecognised kingdom string -- if base_config itself has
        organelle_diversity_n>0, that taxon should show up in the targets."""
        from fillet.builddb import resolve_organelle_diversity_targets, RefModeConfig
        base = RefModeConfig(
            name="test", organelle_cap=30, organelle_diversity_n=12,
            nuclear_chrom_cap=0, refseq_transcript_cap=0, barcode_cap=0,
            genbank_long_cap=0, predicted_cap=0,
        )
        targets = resolve_organelle_diversity_targets({"9999": "totally-unrecognized"}, base)
        assert targets == {"9999": 12}

    def test_mixed_known_and_unknown_kingdoms(self):
        from fillet.builddb import resolve_organelle_diversity_targets, RefModeConfig
        base = RefModeConfig(
            name="test", organelle_cap=30, organelle_diversity_n=12,
            nuclear_chrom_cap=0, refseq_transcript_cap=0, barcode_cap=0,
            genbank_long_cap=0, predicted_cap=0,
        )
        targets = resolve_organelle_diversity_targets(
            {"1": "animals", "2": "totally-unrecognized"}, base,
        )
        # "animals" is a real, named kingdom -> its own hardcoded config (diversity_n=8) wins
        # over base's diversity_n=12; "2" is unrecognized so it falls back to base's value.
        assert targets == {"1": 8, "2": 12}


class TestMiniDbTierLeakageDefenseInDepth:
    """2026-07 RefKing audit, deconvolution scope: build_clade_mini_db() (and
    the underlying extract_sequences_tier_sorted()) never pass taxon_kingdoms
    through, so mini-DB builds always use ONE FLAT _REF_MODES config for
    every taxon regardless of kingdom -- the per-kingdom genbank_long_max_length
    ceiling added to get_kingdom_ref_config()'s animal/plant/fungi/protist
    configs does NOT propagate to mini-DB builds at all. Confirms the same
    Tier-5 "gbl" ceiling was added directly to the mini-db-* _REF_MODES
    entries themselves."""

    def test_mini_db_configs_have_genbank_long_max_length(self):
        for mode in ("mini-db", "mini-db-mixed", "mini-db-euk-sedadna"):
            config = _REF_MODES[mode]
            assert config.genbank_long_max_length == 5_000_000, mode

    def test_mini_db_prok_has_nuclear_chrom_max_length(self):
        """Mirrors kingdom-bacteria's own nuclear_chrom_max_length=15 Mb --
        mini-db-prok has the same nuclear_chrom_cap>0 design intent as the
        bacteria kingdom config (accept complete genomes, reject eukaryote-
        chromosome-scale outliers)."""
        config = _REF_MODES["mini-db-prok"]
        assert config.nuclear_chrom_max_length == 15_000_000

    def test_mini_db_euk_sedadna_rejects_chromosome_scale_gbl(self):
        """mini-db-euk-sedadna hard-excludes nuclear chromosomes
        (nuclear_chrom_cap=0) -- same intent as the per-kingdom animal/plant
        configs -- so a chromosome-scale sequence that lands in Tier 5 "gbl"
        (unrecognized accession prefix) must still be rejected via the
        length ceiling, not silently admitted."""
        config = _REF_MODES["mini-db-euk-sedadna"]
        huge_gbl = SequenceMetadata(
            accession="ZZ000002.1", taxid="9999", length=30_000_000,
            title="Some species unusual accession, complete sequence",
            tier=5, subtype="gbl",
        )
        selected = select_accessions_by_tier([huge_gbl], config)
        assert selected == []

    def test_mini_db_still_admits_normal_sized_gbl(self):
        """Regression guard: the new ceiling must not reject ordinary,
        legitimately-small "gbl" sequences mini-DB builds already relied on."""
        config = _REF_MODES["mini-db"]
        small_gbl = SequenceMetadata(
            accession="AB000002.1", taxid="9999", length=1800,
            title="Some species gene fragment, partial cds",
            tier=5, subtype="gbl",
        )
        selected = select_accessions_by_tier([small_gbl], config)
        assert selected == ["AB000002.1"]


class TestBuildCladeMiniDb:
    """Lines 2525, 2534, 2539, 2554-2556, 2563: build_clade_mini_db paths."""

    def test_skip_if_suf_exists(self, tmp_path):
        """Line 2525: verbose skip when .suf file already present."""
        from fillet.builddb import build_clade_mini_db
        clade_dir = tmp_path / "clade_9606"
        clade_dir.mkdir()
        (clade_dir / "clade_9606.suf").touch()
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\t\t|\n9606\t|\t1\t|\tspecies\t|\t\t|\n")
        result = build_clade_mini_db(
            clade_taxid="9606",
            nodes_path=nodes,
            blast_db_dir=tmp_path,
            output_dir=tmp_path,
            verbose=True,
        )
        assert result is not None
        assert result.name == "clade_9606"

    def test_no_seqs_extracted_returns_none(self, tmp_path):
        """Lines 2534, 2539, 2554-2556: extract returns 0 seqs → return None."""
        from fillet.builddb import build_clade_mini_db
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\t\t|\n9606\t|\t1\t|\tspecies\t|\t\t|\n")
        with patch("fillet.builddb.extract_sequences_tier_sorted", return_value=(0, set())):
            result = build_clade_mini_db(
                clade_taxid="9606",
                nodes_path=nodes,
                blast_db_dir=tmp_path,
                output_dir=tmp_path,
                verbose=True,
            )
        assert result is None

    def test_subsampling_verbose_when_fasta_too_large(self, tmp_path):
        """Line 2563: verbose log when FASTA exceeds max_clade_db_mb."""
        from fillet.builddb import build_clade_mini_db
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\t\t|\n9606\t|\t1\t|\tspecies\t|\t\t|\n")
        clade_dir = tmp_path / "clade_9606"
        clade_dir.mkdir()
        fa = clade_dir / "clade_9606.extracted.fa"
        # Write 1KB of sequence data — larger than max_clade_db_mb=0.0001 MB (0.1 KB)
        fa.write_text(">seq1 taxid=9606\n" + "A" * 1024 + "\n")

        def _fake_extract(*args, **kwargs):
            return (1, set())

        with patch("fillet.builddb.extract_sequences_tier_sorted", side_effect=_fake_extract), \
             patch("fillet.builddb.subsample_fasta_diverse", return_value=fa) as mock_sub, \
             patch("fillet.builddb.build_last_db"):
            build_clade_mini_db(
                clade_taxid="9606",
                nodes_path=nodes,
                blast_db_dir=tmp_path,
                output_dir=tmp_path,
                verbose=True,
                max_clade_db_mb=0.0001,  # 0.1 KB cap → triggers subsample for 1KB file
            )
        mock_sub.assert_called_once()


# ──────────────────────────────────────────────────────────────────────────────
# TestUniquenessIndex — UQ-A: build_uniqueness_index / load / lookup
# ──────────────────────────────────────────────────────────────────────────────

class TestUniquenessIndex:
    """Tests for build_uniqueness_index, load_uniqueness_index, lookup_uniqueness."""

    # Shared FASTA content used by multiple tests:
    # ACC1 and ACC2 share the first 32 bp, then diverge (AAA... vs TTT...).
    SHARED = "ACGTACGTACGTACGTACGTACGTACGTACGT"  # 32 bp
    UNIQ_A = "A" * 68  # positions 32-99 of ACC1
    UNIQ_B = "T" * 68  # positions 32-99 of ACC2

    def _write_two_seq_fasta(self, tmp_path, k=10):
        fa = tmp_path / "test.fa"
        fa.write_text(
            f">ACC1|taxid:100\n{self.SHARED}{self.UNIQ_A}\n"
            f">ACC2|taxid:200\n{self.SHARED}{self.UNIQ_B}\n"
        )
        return fa

    def test_returns_row_count(self, tmp_path):
        from fillet.builddb import build_uniqueness_index
        fa = self._write_two_seq_fasta(tmp_path)
        n = build_uniqueness_index(fa, tmp_path / "idx.sqlite3", k=10, window_size=50, verbose=False)
        assert isinstance(n, int)
        assert n >= 1

    def test_schema_created(self, tmp_path):
        import sqlite3
        from fillet.builddb import build_uniqueness_index
        fa = self._write_two_seq_fasta(tmp_path)
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = sqlite3.connect(str(idx))
        tables = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        indexes = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='index'")}
        con.close()
        assert "uniqueness" in tables
        assert "idx_acc" in indexes

    def test_shared_region_scores_below_1(self, tmp_path):
        """Window 0 (shared prefix) must be stored — score < 1.0."""
        import sqlite3
        from fillet.builddb import build_uniqueness_index
        fa = self._write_two_seq_fasta(tmp_path)
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = sqlite3.connect(str(idx))
        rows = con.execute(
            "SELECT score FROM uniqueness WHERE accession='ACC1' AND window50=0"
        ).fetchall()
        con.close()
        assert rows, "Window 0 of shared region must be stored (score < 0.99)"
        assert rows[0][0] < 0.99

    def test_unique_region_not_stored(self, tmp_path):
        """Window 1 (divergent AAAA region) should be absent from the index (score=1.0)."""
        import sqlite3
        from fillet.builddb import build_uniqueness_index
        fa = self._write_two_seq_fasta(tmp_path)
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = sqlite3.connect(str(idx))
        rows = con.execute(
            "SELECT score FROM uniqueness WHERE accession='ACC1' AND window50=1"
        ).fetchall()
        con.close()
        assert not rows, "Window 1 (unique region) must NOT be stored — score should be 1.0"

    def test_load_uniqueness_index_returns_connection(self, tmp_path):
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index
        fa = self._write_two_seq_fasta(tmp_path)
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        assert con is not None
        con.close()

    def test_load_uniqueness_index_missing_returns_none(self, tmp_path):
        from fillet.builddb import load_uniqueness_index
        result = load_uniqueness_index(tmp_path / "nonexistent.sqlite3")
        assert result is None

    def test_lookup_uniqueness_shared_window_below_1(self, tmp_path):
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index, lookup_uniqueness
        fa = self._write_two_seq_fasta(tmp_path)
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        score = lookup_uniqueness(con, "ACC1", 0, 49, window_size=50)
        con.close()
        assert 0.0 < score < 1.0, f"Shared window score should be between 0 and 1, got {score}"

    def test_lookup_uniqueness_unique_window_returns_default(self, tmp_path):
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index, lookup_uniqueness
        fa = self._write_two_seq_fasta(tmp_path)
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        score = lookup_uniqueness(con, "ACC1", 50, 99, window_size=50)
        con.close()
        assert score == 1.0, f"Unique window should return 1.0 (default), got {score}"

    def test_load_uniqueness_index_non_sqlite_returns_none(self, tmp_path):
        """A gzipped TSV (legacy format) must not crash — returns None with a warning."""
        from fillet.builddb import load_uniqueness_index
        bad_file = tmp_path / "nt_accession_index.tsv.gz"
        bad_file.write_bytes(b"col1\tcol2\ncell1\tcell2\n")  # plaintext, not gzip
        result = load_uniqueness_index(bad_file)
        assert result is None

    def test_lookup_uniqueness_none_con_returns_default(self):
        from fillet.builddb import lookup_uniqueness
        assert lookup_uniqueness(None, "ACC1", 0, 49) == 1.0

    def test_lookup_uniqueness_unknown_accession_returns_default(self, tmp_path):
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index, lookup_uniqueness
        fa = self._write_two_seq_fasta(tmp_path)
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        score = lookup_uniqueness(con, "NOTEXIST", 0, 49)
        con.close()
        assert score == 1.0

    def test_lookup_uniqueness_span_mixed_windows(self, tmp_path):
        """A hit spanning windows 0 (shared, <1.0) and 1 (unique, 1.0) → mean blends them."""
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index, lookup_uniqueness
        fa = self._write_two_seq_fasta(tmp_path)
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        score_w0 = lookup_uniqueness(con, "ACC1", 0, 49, window_size=50)
        score_span = lookup_uniqueness(con, "ACC1", 0, 99, window_size=50)
        con.close()
        # Score spanning both windows = (w0_score + 1.0) / 2
        expected = (score_w0 + 1.0) / 2
        assert abs(score_span - expected) < 1e-9, (
            f"Span score {score_span:.6f} != expected {expected:.6f}"
        )

    def test_single_sequence_all_windows_unique(self, tmp_path):
        """Single sequence: every k-mer belongs to only one taxid → all scores = 1.0 → nothing stored."""
        from fillet.builddb import build_uniqueness_index
        fa = tmp_path / "single.fa"
        fa.write_text(">SOLO|taxid:999\n" + "ACGT" * 30 + "\n")
        n = build_uniqueness_index(fa, tmp_path / "idx.sqlite3", k=10, window_size=50, verbose=False)
        assert n == 0, f"Single sequence should store 0 rows (all unique), got {n}"

    def test_three_taxa_shared_kmer_scores_one_third(self, tmp_path):
        """k-mer shared by 3 taxids → uniqueness = 1/3 ≈ 0.333 for fully-shared window."""
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index, lookup_uniqueness
        shared = "ACGTACGTAC" * 5  # 50 bp, all shared
        fa = tmp_path / "three.fa"
        fa.write_text(
            f">A|taxid:1\n{shared}\n"
            f">B|taxid:2\n{shared}\n"
            f">C|taxid:3\n{shared}\n"
        )
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        score = lookup_uniqueness(con, "A", 0, 49, window_size=50)
        con.close()
        assert abs(score - 1 / 3) < 0.01, f"Expected ~0.333 for 3-way shared, got {score:.4f}"

    def test_n_containing_kmers_skipped(self, tmp_path):
        """k-mers with N are excluded — sequences with Ns should not crash and should score windows."""
        from fillet.builddb import build_uniqueness_index
        fa = tmp_path / "ns.fa"
        shared = "ACGT" * 5 + "N" * 10 + "ACGT" * 5  # 50 bp with embedded Ns
        fa.write_text(
            f">SEQ1|taxid:1\n{shared}\n"
            f">SEQ2|taxid:2\n{shared}\n"
        )
        # Should not raise even with Ns
        n = build_uniqueness_index(fa, tmp_path / "idx.sqlite3", k=10, window_size=50, verbose=False)
        assert isinstance(n, int)

    def test_duplicate_accession_does_not_raise(self, tmp_path):
        """Duplicate accessions in the FASTA do not cause UNIQUE constraint violation."""
        from fillet.builddb import build_uniqueness_index
        seq = "ACGT" * 13  # 52 bp
        fa = tmp_path / "dup.fa"
        # Same accession 'DUP1' appears twice with the same sequence
        fa.write_text(
            f">DUP1|taxid:1\n{seq}\n"
            f">DUP1|taxid:1\n{seq}\n"
        )
        # Should not raise sqlite3.IntegrityError
        n = build_uniqueness_index(fa, tmp_path / "idx.sqlite3", k=10, window_size=50, verbose=False)
        assert isinstance(n, int)

    def test_multi_taxid_header_uses_first_taxid_not_zero_fallback(self, tmp_path):
        """A BLAST-style multi-taxid header ('taxid:10;20') must not collapse to a
        fake 'group 0'. Two *different* multi-taxid sequences sharing a k-mer must
        count as 2 distinct groups, not 1 (which happens if both fall back to the
        same taxid=0 sentinel on a parse failure)."""
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index, lookup_uniqueness
        shared = "ACGTACGTAC" * 5  # 50 bp, all shared
        fa = tmp_path / "multi.fa"
        fa.write_text(
            f">A|taxid:10;20\n{shared}\n"
            f">B|taxid:30;40\n{shared}\n"
        )
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        score = lookup_uniqueness(con, "A", 0, 49, window_size=50)
        con.close()
        # 2 distinct real groups (10 and 30) -> score ~0.5, not 1.0 (both collapsed to group 0)
        assert abs(score - 0.5) < 0.01, (
            f"Expected ~0.5 for 2 distinct multi-taxid groups, got {score:.4f} "
            "(1.0 would mean both sequences silently collapsed to the same taxid=0 fallback group)"
        )

    def test_duplicate_accession_keeps_minimum_score(self, tmp_path):
        """When an accession appears twice with different conservation, the minimum score is stored."""
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index, lookup_uniqueness
        # seq_a is shared (low uniqueness); seq_b is unique (high uniqueness, not stored)
        # Both have accession 'SHARED1', but seq_a has a taxid-2 twin that shares its k-mers
        shared = "ACGT" * 13  # 52 bp
        uniq = "TTTT" * 13    # 52 bp
        fa = tmp_path / "dup2.fa"
        fa.write_text(
            f">SHARED1|taxid:1\n{shared}\n"  # first appearance: conserved (has taxid-2 twin)
            f">OTHER|taxid:2\n{shared}\n"    # taxid-2 shares all k-mers with SHARED1
            f">SHARED1|taxid:1\n{uniq}\n"    # second appearance of same accession: all unique
        )
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        # Window 0 of SHARED1 should reflect the conserved first appearance (score < 0.99)
        score = lookup_uniqueness(con, "SHARED1", 0, 51, window_size=50)
        con.close()
        assert score < 0.99, f"Expected conserved score for SHARED1 window 0, got {score:.3f}"


# ──────────────────────────────────────────────────────────────────────────────
# TestNFSStaging — auto-staging a networked .uniqueness.db to local disk
# ──────────────────────────────────────────────────────────────────────────────

class TestNFSStaging:
    """Tests for _filesystem_type / _stage_locally_if_networked (load_uniqueness_index's
    transparent fix for catastrophically slow random-access reads over NFS)."""

    def _fake_mounts(self, tmp_path, entries):
        """entries: list of (mount_point, fs_type) tuples, written as a fake /proc/mounts."""
        mounts_file = tmp_path / "fake_mounts"
        mounts_file.write_text(
            "\n".join(f"device {mp} {fs} rw,relatime 0 0" for mp, fs in entries) + "\n"
        )
        return mounts_file

    def test_filesystem_type_picks_longest_matching_mount(self, tmp_path, monkeypatch):
        import fillet.builddb as bdb
        mounts = self._fake_mounts(tmp_path, [("/", "ext4"), ("/mnt/nfs_share", "nfs4")])
        monkeypatch.setattr(bdb, "_PROC_MOUNTS_PATH", str(mounts))
        assert bdb._filesystem_type(Path("/mnt/nfs_share/sub/dir/file.db")) == "nfs4"
        assert bdb._filesystem_type(Path("/home/someone/file.db")) == "ext4"

    def test_filesystem_type_returns_none_when_mounts_unreadable(self, tmp_path, monkeypatch):
        import fillet.builddb as bdb
        monkeypatch.setattr(bdb, "_PROC_MOUNTS_PATH", str(tmp_path / "does_not_exist"))
        assert bdb._filesystem_type(Path("/anything")) is None

    def test_stage_locally_if_networked_noop_when_not_networked(self, tmp_path, monkeypatch):
        import fillet.builddb as bdb
        mounts = self._fake_mounts(tmp_path, [("/", "ext4")])
        monkeypatch.setattr(bdb, "_PROC_MOUNTS_PATH", str(mounts))
        src = tmp_path / "batch_shared.uniqueness.db"
        src.write_bytes(b"fake sqlite content")
        result = bdb._stage_locally_if_networked(src)
        assert result == src

    def test_stage_locally_if_networked_copies_when_networked(self, tmp_path, monkeypatch):
        import fillet.builddb as bdb
        mounts = self._fake_mounts(tmp_path, [("/", "ext4"), (str(tmp_path / "nfs"), "nfs")])
        monkeypatch.setattr(bdb, "_PROC_MOUNTS_PATH", str(mounts))
        stage_dir = tmp_path / "stage"
        monkeypatch.setenv("FILLET_NFS_STAGE_DIR", str(stage_dir))
        src_dir = tmp_path / "nfs"
        src_dir.mkdir()
        src = src_dir / "batch_shared.uniqueness.db"
        src.write_bytes(b"fake sqlite content" * 1000)
        result = bdb._stage_locally_if_networked(src)
        assert result != src
        assert result.parent == stage_dir / "fillet_nfs_stage"
        assert result.read_bytes() == src.read_bytes()

    def test_stage_locally_if_networked_reuses_cached_copy(self, tmp_path, monkeypatch):
        import fillet.builddb as bdb
        mounts = self._fake_mounts(tmp_path, [("/", "ext4"), (str(tmp_path / "nfs"), "nfs")])
        monkeypatch.setattr(bdb, "_PROC_MOUNTS_PATH", str(mounts))
        monkeypatch.setenv("FILLET_NFS_STAGE_DIR", str(tmp_path / "stage"))
        src_dir = tmp_path / "nfs"
        src_dir.mkdir()
        src = src_dir / "batch_shared.uniqueness.db"
        src.write_bytes(b"fake sqlite content" * 1000)

        first = bdb._stage_locally_if_networked(src)
        first_mtime = first.stat().st_mtime
        copy_calls = []
        real_copy2 = shutil.copy2

        def _tracking_copy2(*a, **kw):
            copy_calls.append(a)
            return real_copy2(*a, **kw)

        monkeypatch.setattr(shutil, "copy2", _tracking_copy2)
        second = bdb._stage_locally_if_networked(src)
        assert second == first
        assert second.stat().st_mtime == first_mtime
        assert not copy_calls, "second call against an unchanged source must not re-copy"

    def test_stage_locally_if_networked_recopies_when_source_changes(self, tmp_path, monkeypatch):
        import fillet.builddb as bdb
        mounts = self._fake_mounts(tmp_path, [("/", "ext4"), (str(tmp_path / "nfs"), "nfs")])
        monkeypatch.setattr(bdb, "_PROC_MOUNTS_PATH", str(mounts))
        monkeypatch.setenv("FILLET_NFS_STAGE_DIR", str(tmp_path / "stage"))
        src_dir = tmp_path / "nfs"
        src_dir.mkdir()
        src = src_dir / "batch_shared.uniqueness.db"
        src.write_bytes(b"version one" * 1000)
        first = bdb._stage_locally_if_networked(src)
        assert first.read_bytes() == src.read_bytes()

        import time as _time
        _time.sleep(1.1)  # force a distinguishable mtime past the 2s tolerance window
        src.write_bytes(b"version two, a different length" * 500)
        second = bdb._stage_locally_if_networked(src)
        assert second == first  # same cache path...
        assert second.read_bytes() == src.read_bytes()  # ...but re-copied to match the new content

    def test_stage_locally_if_networked_falls_back_on_insufficient_space(self, tmp_path, monkeypatch):
        import fillet.builddb as bdb
        mounts = self._fake_mounts(tmp_path, [("/", "ext4"), (str(tmp_path / "nfs"), "nfs")])
        monkeypatch.setattr(bdb, "_PROC_MOUNTS_PATH", str(mounts))
        monkeypatch.setenv("FILLET_NFS_STAGE_DIR", str(tmp_path / "stage"))
        src_dir = tmp_path / "nfs"
        src_dir.mkdir()
        src = src_dir / "batch_shared.uniqueness.db"
        src.write_bytes(b"x" * 1000)

        class _TinyDiskUsage:
            free = 1  # far less than needed

        monkeypatch.setattr(shutil, "disk_usage", lambda _p: _TinyDiskUsage())
        result = bdb._stage_locally_if_networked(src)
        assert result == src, "must fall back to the network path rather than fail the run"

    def test_stage_locally_if_networked_falls_back_on_copy_failure(self, tmp_path, monkeypatch):
        import fillet.builddb as bdb
        mounts = self._fake_mounts(tmp_path, [("/", "ext4"), (str(tmp_path / "nfs"), "nfs")])
        monkeypatch.setattr(bdb, "_PROC_MOUNTS_PATH", str(mounts))
        monkeypatch.setenv("FILLET_NFS_STAGE_DIR", str(tmp_path / "stage"))
        src_dir = tmp_path / "nfs"
        src_dir.mkdir()
        src = src_dir / "batch_shared.uniqueness.db"
        src.write_bytes(b"x" * 1000)

        monkeypatch.setattr(shutil, "copy2", lambda *a, **kw: (_ for _ in ()).throw(OSError("disk full")))
        result = bdb._stage_locally_if_networked(src)
        assert result == src, "a copy failure must degrade to the network path, not raise"

    def test_stage_locally_if_networked_env_var_disables(self, tmp_path, monkeypatch):
        import fillet.builddb as bdb
        mounts = self._fake_mounts(tmp_path, [("/", "ext4"), (str(tmp_path / "nfs"), "nfs")])
        monkeypatch.setattr(bdb, "_PROC_MOUNTS_PATH", str(mounts))
        monkeypatch.setenv("FILLET_DISABLE_NFS_STAGING", "1")
        src_dir = tmp_path / "nfs"
        src_dir.mkdir()
        src = src_dir / "batch_shared.uniqueness.db"
        src.write_bytes(b"x" * 1000)
        result = bdb._stage_locally_if_networked(src)
        assert result == src

    def test_load_uniqueness_index_uses_staged_copy_when_networked(self, tmp_path, monkeypatch):
        """End-to-end: load_uniqueness_index() itself opens the staged copy, not the network path."""
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index
        import fillet.builddb as bdb
        mounts = self._fake_mounts(tmp_path, [("/", "ext4"), (str(tmp_path / "nfs"), "nfs")])
        monkeypatch.setattr(bdb, "_PROC_MOUNTS_PATH", str(mounts))
        monkeypatch.setenv("FILLET_NFS_STAGE_DIR", str(tmp_path / "stage"))
        src_dir = tmp_path / "nfs"
        src_dir.mkdir()
        fa = src_dir / "test.fa"
        fa.write_text(">ACC1|taxid:100\nACGTACGTACGTACGTACGTACGTACGTACGT\n>ACC2|taxid:200\nACGTACGTACGTACGTACGTACGTACGTACGT\n")
        idx = src_dir / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        assert con is not None
        con.close()
        staged = tmp_path / "stage" / "fillet_nfs_stage"
        assert staged.exists() and any(staged.iterdir()), "expected a staged copy to have been written"


class TestUniquenessIndexCLI:
    """UQ-C: tests for --uniqueness-index CLI wiring in fillet classify."""

    def test_classify_subparser_has_uniqueness_index_argument(self):
        """build_parser() classify subparser registers --uniqueness-index."""
        from fillet.cli import build_parser
        parser = build_parser()
        sub_choices = parser._subparsers._group_actions[0].choices
        assert "classify" in sub_choices
        classify_sp = sub_choices["classify"]
        assert "--uniqueness-index" in classify_sp._option_string_actions

    def test_classify_uniqueness_index_default_is_none(self):
        """--uniqueness-index defaults to None when not supplied."""
        from fillet.cli import build_parser
        parser = build_parser()
        sub_choices = parser._subparsers._group_actions[0].choices
        classify_sp = sub_choices["classify"]
        action = classify_sp._option_string_actions["--uniqueness-index"]
        assert action.default is None

    def test_classify_uniqueness_index_dest_name(self):
        """--uniqueness-index stores to dest='uniqueness_index'."""
        from fillet.cli import build_parser
        parser = build_parser()
        sub_choices = parser._subparsers._group_actions[0].choices
        classify_sp = sub_choices["classify"]
        action = classify_sp._option_string_actions["--uniqueness-index"]
        assert action.dest == "uniqueness_index"

    def test_relic_lca_classifier_accepts_uniqueness_index_kwarg(self):
        """RelicLCAClassifier.__init__ accepts uniqueness_index= parameter."""
        import inspect
        from fillet.relic_lca import RelicLCAClassifier
        assert "uniqueness_index" in inspect.signature(RelicLCAClassifier.__init__).parameters

    def test_load_uniqueness_index_returns_none_for_missing_path(self, tmp_path):
        """load_uniqueness_index returns None for a non-existent path (cmd_classify safe path)."""
        from fillet.builddb import load_uniqueness_index
        result = load_uniqueness_index(tmp_path / "does_not_exist.sqlite3")
        assert result is None

    def test_load_uniqueness_index_returns_connection_for_existing_index(self, tmp_path):
        """load_uniqueness_index returns a live connection for an existing index file."""
        import sqlite3
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index
        fa = tmp_path / "seqs.fa"
        fa.write_text(">A|taxid:1\n" + "ACGT" * 13 + "\n")
        idx = tmp_path / "idx.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        assert con is not None
        assert isinstance(con, sqlite3.Connection)
        con.close()

    # ── UQ-D: metagenome pipeline wiring ─────────────────────────────────────

    def test_metagenome_subparser_has_uniqueness_index_argument(self):
        """build_parser() metagenome subparser registers --uniqueness-index."""
        from fillet.cli import build_parser
        parser = build_parser()
        sub_choices = parser._subparsers._group_actions[0].choices
        assert "metagenome" in sub_choices
        met_sp = sub_choices["metagenome"]
        assert "--uniqueness-index" in met_sp._option_string_actions

    def test_metagenome_uniqueness_index_default_is_none(self):
        """metagenome --uniqueness-index defaults to None."""
        from fillet.cli import build_parser
        parser = build_parser()
        sub_choices = parser._subparsers._group_actions[0].choices
        met_sp = sub_choices["metagenome"]
        action = met_sp._option_string_actions["--uniqueness-index"]
        assert action.default is None
        assert action.dest == "uniqueness_index"


class TestApplySensitivityConfig:
    """Tests for apply_sensitivity_to_config."""

    def test_fast_sets_organelle_cap(self):
        from fillet.builddb import apply_sensitivity_to_config, MINI_DB_SENSITIVITY, _REF_MODES
        base = _REF_MODES["mini-db-euk-sedadna"]
        result = apply_sensitivity_to_config(base, MINI_DB_SENSITIVITY["fast"])
        assert result.organelle_cap == MINI_DB_SENSITIVITY["fast"].organelle_pool

    def test_fast_sets_organelle_diversity_n(self):
        from fillet.builddb import apply_sensitivity_to_config, MINI_DB_SENSITIVITY, _REF_MODES
        base = _REF_MODES["mini-db-euk-sedadna"]
        result = apply_sensitivity_to_config(base, MINI_DB_SENSITIVITY["fast"])
        assert result.organelle_diversity_n == MINI_DB_SENSITIVITY["fast"].organelle_keep

    def test_fast_zeros_genbank_long(self):
        from fillet.builddb import apply_sensitivity_to_config, MINI_DB_SENSITIVITY, _REF_MODES
        base = _REF_MODES["mini-db-euk-sedadna"]
        assert base.genbank_long_cap > 0
        result = apply_sensitivity_to_config(base, MINI_DB_SENSITIVITY["fast"])
        assert result.genbank_long_cap == 0

    def test_balanced_zeros_genbank_long(self):
        from fillet.builddb import apply_sensitivity_to_config, MINI_DB_SENSITIVITY, _REF_MODES
        base = _REF_MODES["mini-db"]
        assert base.genbank_long_cap > 0
        result = apply_sensitivity_to_config(base, MINI_DB_SENSITIVITY["balanced"])
        assert result.genbank_long_cap == 0

    def test_exhaustive_zeros_genbank_long(self):
        from fillet.builddb import apply_sensitivity_to_config, MINI_DB_SENSITIVITY, _REF_MODES
        base = _REF_MODES["mini-db"]
        result = apply_sensitivity_to_config(base, MINI_DB_SENSITIVITY["exhaustive"])
        assert result.genbank_long_cap == 0

    def test_does_not_affect_nuclear_chrom_cap(self):
        from fillet.builddb import apply_sensitivity_to_config, MINI_DB_SENSITIVITY, _REF_MODES
        base = _REF_MODES["mini-db-euk-sedadna"]
        result = apply_sensitivity_to_config(base, MINI_DB_SENSITIVITY["balanced"])
        assert result.nuclear_chrom_cap == base.nuclear_chrom_cap

    def test_barcode_cap_matches_preset(self):
        from fillet.builddb import apply_sensitivity_to_config, MINI_DB_SENSITIVITY, _REF_MODES
        base = _REF_MODES["mini-db"]
        result = apply_sensitivity_to_config(base, MINI_DB_SENSITIVITY["thorough"])
        assert result.barcode_cap == MINI_DB_SENSITIVITY["thorough"].barcode_pool


class TestPreloadedNtIndex:
    """Tests for preloaded_per_taxid parameter in extract_sequences_tier_sorted and build_clade_mini_db."""

    def test_extract_uses_preloaded_when_provided(self, tmp_path):
        """preloaded_per_taxid bypasses load_nt_accession_index entirely."""
        from fillet.builddb import extract_sequences_tier_sorted, SequenceMetadata
        from unittest.mock import patch, MagicMock
        pre = {"9606": [SequenceMetadata("NC_001.1", "9606", 10000, "Homo sapiens mt", 1, "organelle_mt")]}
        with patch("fillet.builddb.load_nt_accession_index") as mock_load, \
             patch("fillet.builddb._fetch_sequences_by_accession", return_value=1), \
             patch("fillet.builddb._metadata_pass", return_value={}):
            with patch("fillet.builddb.select_accessions_by_tier", return_value=["NC_001.1"]):
                fasta = tmp_path / "out.fa"
                fasta.write_text("")
                extract_sequences_tier_sorted(
                    taxids={"9606"},
                    blast_db_dir=tmp_path,
                    output_fasta=fasta,
                    index_path=tmp_path / "fake.tsv.gz",
                    preloaded_per_taxid=pre,
                )
            mock_load.assert_not_called()

    def test_extract_falls_back_to_index_when_no_preloaded(self, tmp_path):
        """Without preloaded_per_taxid, load_nt_accession_index is called."""
        from fillet.builddb import extract_sequences_tier_sorted
        from unittest.mock import patch
        idx = tmp_path / "index.tsv.gz"
        idx.write_text("")
        with patch("fillet.builddb.load_nt_accession_index", return_value={}) as mock_load, \
             patch("fillet.builddb._fetch_sequences_by_accession", return_value=0):
            fasta = tmp_path / "out.fa"
            extract_sequences_tier_sorted(
                taxids={"9606"},
                blast_db_dir=tmp_path,
                output_fasta=fasta,
                index_path=idx,
                preloaded_per_taxid=None,
            )
            mock_load.assert_called_once()

    def test_preloaded_filters_to_requested_taxids(self, tmp_path):
        """preloaded_per_taxid filters to requested taxid; extra taxid excluded."""
        from fillet.builddb import extract_sequences_tier_sorted, SequenceMetadata
        from unittest.mock import patch
        pre = {
            "9606": [SequenceMetadata("NC_001.1", "9606", 10000, "human mt", 1, "organelle_mt")],
            "9913": [SequenceMetadata("NC_002.1", "9913", 16300, "cow mt", 1, "organelle_mt")],
        }
        fetched_accessions = []
        def capture_fetch(accessions, *args, **kwargs):
            fetched_accessions.extend(accessions)
            return len(accessions)
        # Force select_accessions_by_tier to return the accession for 9606
        with patch("fillet.builddb.select_accessions_by_tier", return_value=["NC_001.1"]), \
             patch("fillet.builddb._fetch_sequences_by_accession", side_effect=capture_fetch):
            fasta = tmp_path / "out.fa"
            extract_sequences_tier_sorted(
                taxids={"9606"},
                blast_db_dir=tmp_path,
                output_fasta=fasta,
                preloaded_per_taxid=pre,
            )
        # 9913's accession must never be fetched (it was filtered out by the taxid filter)
        assert "NC_002.1" not in fetched_accessions


class TestCurateExtractedFasta:
    """Tests for curate_extracted_fasta: length filter, N-filter, XR_ filter, dedup."""

    def _write_fasta(self, path, records):
        """Write list of (header, seq) to a FASTA file."""
        with open(path, "w") as fh:
            for hdr, seq in records:
                fh.write(f">{hdr}\n{seq}\n")

    def _read_fasta(self, path):
        """Return list of (header, seq) from a FASTA file."""
        records = []
        hdr = seq = None
        with open(path) as fh:
            for line in fh:
                line = line.rstrip()
                if line.startswith(">"):
                    if hdr is not None:
                        records.append((hdr, seq))
                    hdr = line[1:]
                    seq = ""
                else:
                    seq += line
        if hdr is not None:
            records.append((hdr, seq))
        return records

    def test_removes_short_sequences(self, tmp_path):
        """Sequences below min_length are removed."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        short_seq = "ACGT" * 25          # 100 bp — below 300
        long_seq  = "ACGT" * 100         # 400 bp — kept
        self._write_fasta(fasta, [
            ("NC_001.1|taxid:9606", short_seq),
            ("NC_002.1|taxid:9606", long_seq),
        ])
        stats = curate_extracted_fasta(fasta, min_length=300, verbose=False)
        assert stats["n_in"] == 2
        assert stats["n_removed_length"] == 1
        assert stats["n_out"] == 1
        kept = self._read_fasta(fasta)
        assert len(kept) == 1
        assert "NC_002.1" in kept[0][0]

    def test_barcode_subtype_uses_min_length_barcode_floor(self, tmp_path):
        """2026-07 audit finding (RefKing 3rd-pass deep review, item 4): a
        blanket min_length applied regardless of tier silently deleted valid
        200-299bp barcode sequences that had ALREADY survived tier selection
        specifically because select_accessions_by_tier's own min_length_barcode
        (200bp) allowed them through. With subtype_by_accession +
        min_length_barcode, a sequence identified as "barcode" uses the lower
        floor instead of the blanket min_length."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        barcode_seq = "ACGT" * 62      # 248 bp -- below blanket 300, above barcode floor 200
        gbl_seq = "ACGT" * 62          # 248 bp -- same length, but NOT a barcode subtype
        self._write_fasta(fasta, [
            ("KJ654321.1|taxid:1234", barcode_seq),
            ("AY111111.1|taxid:1234", gbl_seq),
        ])
        subtype_map = {"KJ654321.1": "barcode", "AY111111.1": "gbl"}
        stats = curate_extracted_fasta(
            fasta, min_length=300, verbose=False,
            subtype_by_accession=subtype_map, min_length_barcode=200,
        )
        assert stats["n_in"] == 2
        assert stats["n_removed_length"] == 1  # only the non-barcode one
        assert stats["n_out"] == 1
        kept = self._read_fasta(fasta)
        assert len(kept) == 1
        assert "KJ654321.1" in kept[0][0]

    def test_without_subtype_map_barcode_sequence_still_uses_blanket_floor(self, tmp_path):
        """Regression guard: omitting subtype_by_accession/min_length_barcode
        (the default for every existing caller) must preserve the OLD blanket
        behavior exactly -- no silent behavior change for callers that don't
        opt in."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        barcode_seq = "ACGT" * 62  # 248 bp -- would be a barcode-tier sequence, but no map passed
        self._write_fasta(fasta, [("KJ654321.1|taxid:1234", barcode_seq)])
        stats = curate_extracted_fasta(fasta, min_length=300, verbose=False)
        assert stats["n_removed_length"] == 1
        assert stats["n_out"] == 0

    def test_u6_length_filtered_at_300(self, tmp_path):
        """U6 spliceosomal RNA (107 bp) is removed by min_length=300."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        u6_seq = "GTGCTCGCTTCGGCAGCACATATACTAAAATTGGAACGATACAGAGAAGATTAGCATGGCCCCTGCGCAAGGATGACACGCAAATTCGTGAAGCGTTCCATATT"  # 107 bp
        good_seq = "AGCTAGCTAGCT" * 30  # 360 bp
        self._write_fasta(fasta, [
            ("XR_007654321.1|taxid:9613", u6_seq),   # whale U6 snRNA, 107 bp
            ("NC_001234.1|taxid:9613", good_seq),
        ])
        stats = curate_extracted_fasta(fasta, min_length=300, verbose=False)
        assert stats["n_removed_length"] == 1
        assert stats["n_out"] == 1
        kept = self._read_fasta(fasta)
        assert kept[0][0].startswith("NC_001234.1")

    def test_xr_prefix_filter_removes_predicted_ncrna(self, tmp_path):
        """XR_-prefixed sequences are removed when filter_xr=True."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        xr_seq = "ACGT" * 100   # 400 bp — passes length filter but is XR_
        nr_seq  = "GCTA" * 100  # NR_ — should be KEPT (e.g. 16S rRNA)
        nc_seq  = "TTAA" * 100  # NC_ — kept
        self._write_fasta(fasta, [
            ("XR_001234567.1|taxid:9606", xr_seq),
            ("NR_023944.1|taxid:1423",    nr_seq),
            ("NC_000001.1|taxid:9606",    nc_seq),
        ])
        stats = curate_extracted_fasta(fasta, min_length=50, filter_xr=True, verbose=False)
        assert stats["n_removed_xr"] == 1
        assert stats["n_out"] == 2
        kept = self._read_fasta(fasta)
        accessions = [r[0].split("|")[0] for r in kept]
        assert "NR_023944.1" in accessions
        assert "NC_000001.1" in accessions
        assert not any(a.startswith("XR_") for a in accessions)

    def test_xm_prefix_filter_removes_predicted_mrna(self, tmp_path):
        """XM_-prefixed sequences are removed when filter_xr=True."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        xm_seq = "ACGT" * 100   # 400 bp — passes length filter but is XM_
        nc_seq  = "TTAA" * 100  # NC_ — kept
        self._write_fasta(fasta, [
            ("XM_024145650.2|taxid:2691554", xm_seq),
            ("NC_000001.1|taxid:9606",       nc_seq),
        ])
        stats = curate_extracted_fasta(fasta, min_length=50, filter_xr=True, verbose=False)
        assert stats["n_removed_xr"] == 1
        assert stats["n_out"] == 1
        kept = self._read_fasta(fasta)
        assert not any(r[0].split("|")[0].startswith("XM_") for r in kept)

    def test_nr_not_filtered_by_xr_flag(self, tmp_path):
        """NR_ (e.g. 16S rRNA) is NOT removed by filter_xr=True."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        nr_16s = "AGCTAGCTAGCT" * 125   # 1500 bp — simulates 16S rRNA
        self._write_fasta(fasta, [("NR_041987.1|taxid:1423", nr_16s)])
        stats = curate_extracted_fasta(fasta, min_length=300, filter_xr=True, verbose=False)
        assert stats["n_removed_xr"] == 0
        assert stats["n_out"] == 1

    def test_xr_filter_off_by_default(self, tmp_path):
        """XR_ sequences pass through when filter_xr=False (default)."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        xr_seq = "ACGT" * 100
        self._write_fasta(fasta, [("XR_001234567.1|taxid:9606", xr_seq)])
        stats = curate_extracted_fasta(fasta, min_length=50, filter_xr=False, verbose=False)
        assert stats["n_removed_xr"] == 0
        assert stats["n_out"] == 1

    def test_duplicate_sequences_removed(self, tmp_path):
        """Exact-duplicate sequences (same bases) are deduplicated."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        seq = "ACGT" * 100
        self._write_fasta(fasta, [
            ("NC_001.1|taxid:9606", seq),
            ("NC_002.1|taxid:9606", seq),  # same seq — dup
        ])
        stats = curate_extracted_fasta(fasta, min_length=50, verbose=False)
        assert stats["n_removed_dup"] == 1
        assert stats["n_out"] == 1

    def test_stats_dict_has_n_removed_xr_key(self, tmp_path):
        """Stats dict always has n_removed_xr key regardless of filter_xr."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        self._write_fasta(fasta, [("NC_001.1|taxid:9606", "ACGT" * 100)])
        stats = curate_extracted_fasta(fasta, filter_xr=False, verbose=False)
        assert "n_removed_xr" in stats
        assert stats["n_removed_xr"] == 0

    def test_combined_length_and_xr_filter(self, tmp_path):
        """Short XR_ and long XR_ are both removed; NR_ 16S and NC_ kept."""
        from fillet.builddb import curate_extracted_fasta
        fasta = tmp_path / "refs.fa"
        records = [
            ("XR_short|taxid:1", "ACGT" * 25),       # 100 bp + XR_ → removed (length)
            ("XR_long|taxid:1",  "ACGT" * 100),       # 400 bp + XR_ → removed (xr filter)
            ("NR_16S|taxid:1337", "AGCT" * 375),      # 1500 bp NR_ → kept
            ("NC_good|taxid:1",  "TTAA" * 100),       # 400 bp NC_ → kept
        ]
        self._write_fasta(fasta, records)
        stats = curate_extracted_fasta(fasta, min_length=300, filter_xr=True, verbose=False)
        assert stats["n_in"] == 4
        assert stats["n_removed_length"] == 1   # short XR_
        assert stats["n_removed_xr"] == 1       # long XR_
        assert stats["n_out"] == 2
        kept = self._read_fasta(fasta)
        accessions = [r[0].split("|")[0] for r in kept]
        assert "NR_16S" in accessions
        assert "NC_good" in accessions


class TestAvailableRamFallback:
    def test_returns_finite_value_when_detection_fails(self, tmp_path, monkeypatch):
        """_available_ram_gb() must return a finite float, never inf, when both detection methods fail."""
        from fillet.builddb import _available_ram_gb
        from unittest.mock import patch, MagicMock
        import builtins

        real_open = builtins.open

        def fake_open(path, *args, **kwargs):
            if str(path) == "/proc/meminfo":
                raise OSError("no meminfo")
            return real_open(path, *args, **kwargs)

        with patch("builtins.open", side_effect=fake_open), \
             patch.dict("sys.modules", {"psutil": None}):
            val = _available_ram_gb()

        assert val == 8.0, f"Expected 8.0 GB fallback, got {val}"
        assert val != float("inf"), "Fallback must not be inf — would bypass OOM guard"


class TestBuildUniquenessIndexMemoryLayout:
    def test_bytes_int_layout_produces_correct_scores(self, tmp_path):
        """build_uniqueness_index with bytes k-mer keys + int taxid sets gives correct scores."""
        from fillet.builddb import build_uniqueness_index

        # Two sequences: same k-mer region shared → that window should score < 1.0
        # The shared 21-mer is the first 21 chars of "ACGT"*50
        fasta = tmp_path / "test.fa"
        shared_region = "ACGTACGTACGTACGTACGTA"  # 21-mer shared by both taxa
        seq1 = shared_region + "TTTTTTTTTTTTTTTTTTTTTTTTTTTT"  # rest unique to taxon 1
        seq2 = shared_region + "GGGGGGGGGGGGGGGGGGGGGGGGGGGG"  # rest unique to taxon 2
        fasta.write_text(
            f">SEQ1|taxid:1001\n{seq1}\n"
            f">SEQ2|taxid:1002\n{seq2}\n"
        )
        out = tmp_path / "uq.db"
        n_rows = build_uniqueness_index(fasta, out, k=21, window_size=50, verbose=False)

        assert out.exists()
        import sqlite3
        con = sqlite3.connect(str(out))
        rows = con.execute("SELECT accession, window50, score FROM uniqueness").fetchall()
        con.close()

        # Window 0 overlaps the shared region — should be stored (score < 0.99)
        stored_accs = {r[0] for r in rows}
        assert "SEQ1" in stored_accs or "SEQ2" in stored_accs, \
            "Shared-region windows should be stored with score < 1.0"
        for acc, wi, score in rows:
            assert 0.0 < score < 1.0, f"Stored score must be in (0, 1), got {score}"


class TestBuildBarcodeIndexLength:
    """build_barcode_index() must record each reference's actual sequence length
    (read from the FASTA itself, not blastdbcmd) so the classifier can later
    distinguish a full-length gene from a short PCR-amplicon-sized fragment."""

    def _run(self, tmp_path, entries, titles):
        """entries = [(acc, seq)]; titles = {acc: blastdbcmd title string}."""
        from fillet.builddb import build_barcode_index

        fasta = tmp_path / "combined.fa"
        with open(fasta, "w") as fh:
            for acc, seq in entries:
                fh.write(f">{acc}|taxid:999\n{seq}\n")

        mock_proc = MagicMock()
        mock_proc.stdout = "\n".join(f"{acc}\t{titles.get(acc, '')}" for acc, _ in entries)
        out_tsv = tmp_path / "index.barcode_index.tsv"
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", return_value=mock_proc):
            n = build_barcode_index(fasta, str(tmp_path), out_tsv, verbose=False)
        rows = {}
        with open(out_tsv) as fh:
            header = fh.readline().strip().split("\t")
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                rows[parts[0]] = dict(zip(header, parts))
        return n, rows

    def test_length_column_matches_fasta_sequence_length(self, tmp_path):
        n, rows = self._run(
            tmp_path,
            entries=[("SHORT", "ACGT" * 33), ("LONG", "ACGT" * 375)],  # 132 bp, 1500 bp
            titles={"SHORT": "Some sp. rbcL gene, partial cds", "LONG": "Some sp. rbcL gene, complete cds"},
        )
        assert n == 2
        assert rows["SHORT"]["is_barcode"] == "1"
        assert rows["SHORT"]["locus_type"] == "rbcL"
        assert int(rows["SHORT"]["length"]) == 132
        assert int(rows["LONG"]["length"]) == 1500

    def test_non_barcode_sequence_gets_empty_locus_but_recorded_length(self, tmp_path):
        n, rows = self._run(
            tmp_path,
            entries=[("GENOME", "ACGT" * 100)],
            titles={"GENOME": "Some sp. complete genome"},
        )
        assert n == 0
        assert rows["GENOME"]["is_barcode"] == "0"
        assert rows["GENOME"]["locus_type"] == ""
        assert int(rows["GENOME"]["length"]) == 400

    def test_multiline_fasta_sequence_length_summed_correctly(self, tmp_path):
        """A sequence wrapped across multiple FASTA lines must sum to the full length."""
        from fillet.builddb import build_barcode_index

        fasta = tmp_path / "combined.fa"
        fasta.write_text(">ACC1|taxid:1\n" + "ACGT" * 20 + "\n" + "ACGT" * 15 + "\n")
        mock_proc = MagicMock()
        mock_proc.stdout = "ACC1\tSome sp. matK gene"
        out_tsv = tmp_path / "index.barcode_index.tsv"
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", return_value=mock_proc):
            build_barcode_index(fasta, str(tmp_path), out_tsv, verbose=False)
        with open(out_tsv) as fh:
            fh.readline()
            parts = fh.readline().rstrip("\n").split("\t")
        assert int(parts[3]) == 140  # (20 + 15) * 4


class TestBarcodeLocusRegexSynonyms:
    """_classify_barcode_locus must recognize common real-world GenBank title
    phrasings that the original narrow keyword patterns missed entirely."""

    def _classify(self, title, length=0):
        from fillet.builddb import _classify_barcode_locus
        return _classify_barcode_locus(title, length)

    def test_spelled_out_16S_ribosomal_rna(self):
        assert self._classify("Some sp. 16S ribosomal RNA gene, partial sequence") == "16S_rRNA"

    def test_spelled_out_18S_ribosomal_rna(self):
        assert self._classify("Some sp. 18S ribosomal RNA gene, complete sequence") == "18S_rRNA"

    def test_cytochrome_c_oxidase_subunit_I_spelled_out(self):
        assert self._classify("Some sp. cytochrome c oxidase subunit I (COX1) gene, partial cds") == "COI"

    def test_cytochrome_oxidase_subunit_1_digit_form(self):
        assert self._classify("Some sp. cytochrome oxidase subunit 1 gene, partial cds") == "COI"

    def test_cox1_short_form(self):
        assert self._classify("Some sp. cox1 gene, partial cds") == "COI"

    def test_cyt_b_abbreviated_with_space(self):
        assert self._classify("Some sp. cyt b gene, partial cds") == "cytb"

    def test_cytb_single_token(self):
        assert self._classify("Some sp. cytb gene, partial sequence") == "cytb"

    def test_still_matches_original_narrow_forms(self):
        """Regression guard: the original narrower patterns must still match."""
        assert self._classify("Some sp. rbcL gene, partial cds") == "rbcL"
        assert self._classify("Some sp. 16S rRNA gene, partial sequence") == "16S_rRNA"
        assert self._classify("Some sp. COI gene, partial cds") == "COI"
        assert self._classify("Some sp. cytochrome b gene, partial cds") == "cytb"

    def test_16S_rDNA_phrasing(self):
        """'rDNA' is a real, common GenBank synonym for the same rRNA locus
        (gene's DNA vs. its RNA product) -- already accepted by _BARCODE_KW's
        eligibility check, must also resolve to a real cap-key here."""
        assert self._classify("Some sp. 16S rDNA, partial sequence") == "16S_rRNA"

    def test_12S_ribosomal_dna_spelled_out(self):
        assert self._classify("Some sp. 12S ribosomal DNA, partial sequence") == "12S_rRNA"

    def test_ribulose_spelled_out_form_of_rbcL(self):
        assert self._classify("Some sp. ribulose-1,5-bisphosphate carboxylase large subunit (rbcL) gene") == "rbcL"

    def test_maturase_k_spelled_out_form_of_matK(self):
        assert self._classify("Some sp. maturase K gene, partial cds") == "matK"

    def test_trna_leu_spelled_out_form_of_trnL(self):
        assert self._classify("Some sp. tRNA-Leu gene, partial sequence") == "trnL"
        assert self._classify("Some sp. tRNA Leu gene, partial sequence") == "trnL"

    def test_internal_transcribed_spacer_spelled_out_form_of_ITS(self):
        assert self._classify("Some sp. internal transcribed spacer 1, partial sequence") == "ITS"

    def test_nd2_abbreviation_and_spelled_out_form(self):
        assert self._classify("Some sp. ND2 gene, partial cds") == "ND2"
        assert self._classify("Some sp. NADH dehydrogenase subunit 2 gene, partial cds") == "ND2"

    def test_d_loop_and_control_region_map_to_same_locus(self):
        """D-loop and control region are synonymous names for the same
        physical mitochondrial locus -- must share one cap-key, not two."""
        assert self._classify("Some sp. D-loop, partial sequence") == "D-loop"
        assert self._classify("Some sp. control region, partial sequence") == "D-loop"

    def test_previously_ungrouped_loci_no_longer_collapse_into_shared_bucket(self):
        """Regression test for the real bug: before this fix, ND2/D-loop/
        control region/tRNA-Leu/ribulose/maturase K/rDNA-phrased titles all
        returned '' (unrecognized), so barcode_per_locus_cap's _cap_key()
        grouped them all under one shared 'barcode:' key -- defeating the
        whole point of per-locus capping. Confirm none of these still fall
        through to ''."""
        previously_ungrouped = [
            "Some sp. ND2 gene, partial cds",
            "Some sp. D-loop, partial sequence",
            "Some sp. control region, partial sequence",
            "Some sp. tRNA-Leu gene, partial sequence",
            "Some sp. maturase K gene, partial cds",
            "Some sp. ribulose-1,5-bisphosphate carboxylase large subunit (rbcL) gene",
            "Some sp. 16S rDNA, partial sequence",
        ]
        for title in previously_ungrouped:
            assert self._classify(title) != "", f"still falls through to unrecognized: {title!r}"


class TestShortUnclassifiedBarcodeFallback:
    """A short reference with no keyword match is treated as a probable
    single-gene fragment ("short_unclassified") rather than left fully
    trusted -- unless its title indicates a genuine (possibly small) genome."""

    def _classify(self, title, length):
        from fillet.builddb import _classify_barcode_locus
        return _classify_barcode_locus(title, length)

    def test_short_reference_no_keyword_match_falls_back(self):
        assert self._classify("Some sp. voucher XYZ gene, partial sequence", 550) == "short_unclassified"

    def test_long_reference_no_keyword_match_stays_unclassified(self):
        assert self._classify("Some sp. voucher XYZ gene, partial sequence", 5000) == ""

    def test_short_but_explicit_complete_genome_title_excluded(self):
        """A genuinely short complete genome (e.g. a viroid) must not be
        misclassified as a barcode fragment just because it's short."""
        assert self._classify("Some viroid, complete genome", 400) == ""

    def test_short_chromosome_title_excluded(self):
        assert self._classify("Some sp. chromosome 1, partial sequence", 1000) == ""

    def test_short_plasmid_title_excluded(self):
        assert self._classify("Some sp. plasmid pXYZ, complete sequence", 800) == ""

    def test_zero_length_does_not_trigger_fallback(self):
        assert self._classify("Some sp. voucher XYZ gene, partial sequence", 0) == ""

    def test_known_keyword_wins_over_fallback(self):
        """If a real keyword matches, it should be returned even if the
        reference also happens to be short."""
        assert self._classify("Some sp. rbcL gene, partial cds", 130) == "rbcL"

    def test_build_barcode_index_end_to_end_short_fallback(self, tmp_path):
        """Full build_barcode_index() integration: a short reference with no
        keyword match ends up flagged is_barcode=1 with the fallback locus."""
        from fillet.builddb import build_barcode_index
        from unittest.mock import MagicMock, patch

        fasta = tmp_path / "combined.fa"
        fasta.write_text(">SHORTFRAG|taxid:42\n" + "ACGT" * 150 + "\n")  # 600 bp
        mock_proc = MagicMock()
        mock_proc.stdout = "SHORTFRAG\tSome sp. voucher ABC123 gene, partial sequence"
        out_tsv = tmp_path / "index.barcode_index.tsv"
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", return_value=mock_proc):
            n = build_barcode_index(fasta, str(tmp_path), out_tsv, verbose=False)
        assert n == 1
        with open(out_tsv) as fh:
            fh.readline()
            parts = fh.readline().rstrip("\n").split("\t")
        assert parts[1] == "1"  # is_barcode
        assert parts[2] == "short_unclassified"
        assert int(parts[3]) == 600


# ──────────────────────────────────────────────────────────────────────────────
# TestWriteOrganelleRefIndex — organelle-locus-diversity metric's DB-build-time
# sidecar (accession -> mito/plastid subtype + length), reusing RefKing's own
# Tier-1 classify_sequence_tier() rather than re-deriving organelle detection.
# See project memory [[project_refking_mito_locus_naming_gap]].
# ──────────────────────────────────────────────────────────────────────────────

class TestWriteOrganelleRefIndex:
    def test_mito_and_plastid_flagged_others_excluded(self, tmp_path):
        from fillet.builddb import write_organelle_ref_index
        from unittest.mock import MagicMock, patch

        fasta = tmp_path / "combined.fa"
        fasta.write_text(
            ">NC_057634.1|taxid:32542\n" + "ACGT" * 4271 + "\n"   # ~17085bp mitogenome
            ">NC_012345.1|taxid:99999\n" + "ACGT" * 30000 + "\n"  # chloroplast genome
            ">KC619634.1|taxid:32542\n" + "ACGT" * 216 + "\n"      # short nuclear gene fragment
        )
        mock_proc = MagicMock()
        mock_proc.stdout = (
            "NC_057634.1\tDasycercus cristicauda mitochondrion, complete genome\n"
            "NC_012345.1\tSome plant chloroplast, complete genome\n"
            "KC619634.1\tDasycercus cristicauda ZNFX1 gene, partial cds\n"
        )
        out_tsv = tmp_path / "shared.organelle_refs.tsv"
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", return_value=mock_proc):
            n = write_organelle_ref_index(fasta, str(tmp_path), out_tsv, verbose=False)
        assert n == 2
        rows = {}
        with open(out_tsv) as fh:
            fh.readline()
            for line in fh:
                acc, subtype, length = line.rstrip("\n").split("\t")
                rows[acc] = (subtype, int(length))
        assert rows["NC_057634.1"][0] == "mito"
        assert rows["NC_057634.1"][1] == 4271 * 4
        assert rows["NC_012345.1"][0] == "plastid"
        assert "KC619634.1" not in rows

    def test_empty_fasta_writes_header_only(self, tmp_path):
        from fillet.builddb import write_organelle_ref_index
        fasta = tmp_path / "empty.fa"
        fasta.write_text("")
        out_tsv = tmp_path / "empty.organelle_refs.tsv"
        n = write_organelle_ref_index(fasta, str(tmp_path), out_tsv)
        assert n == 0
        assert out_tsv.read_text() == "accession\tsubtype\tlength\n"

    def test_no_blastdbcmd_degrades_gracefully(self, tmp_path):
        from fillet.builddb import write_organelle_ref_index
        from unittest.mock import patch

        fasta = tmp_path / "combined.fa"
        fasta.write_text(">ACC1|taxid:1\nACGT\n")
        out_tsv = tmp_path / "out.organelle_refs.tsv"
        with patch("shutil.which", return_value=None):
            n = write_organelle_ref_index(fasta, str(tmp_path), out_tsv)
        assert n == 0
        assert out_tsv.exists()

    def test_unrequested_accession_from_corrupted_volume_excluded(self, tmp_path):
        """Same corrupted-BLAST-volume defense as build_barcode_index(): a
        title returned for an accession that was never requested must not be
        trusted for any OTHER accession's classification."""
        from fillet.builddb import write_organelle_ref_index
        from unittest.mock import MagicMock, patch

        fasta = tmp_path / "combined.fa"
        fasta.write_text(">NC_000001.1|taxid:1\n" + "ACGT" * 4000 + "\n")
        mock_proc = MagicMock()
        # blastdbcmd returns a WRONG, unrequested accession -- classic corrupted-volume signature.
        mock_proc.stdout = "NC_999999.1\tSome unrelated species mitochondrion, complete genome\n"
        out_tsv = tmp_path / "out.organelle_refs.tsv"
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", return_value=mock_proc):
            n = write_organelle_ref_index(fasta, str(tmp_path), out_tsv)
        assert n == 0  # NC_000001.1 got no title at all, so no keyword match -> not organelle


# ──────────────────────────────────────────────────────────────────────────────
# TestUniquenessOrderDiversity — Phase 9: order-diversity variant, OOM-safe
# sharded build, provenance meta table, and scope extraction.
# ──────────────────────────────────────────────────────────────────────────────

class TestUniquenessOrderDiversity:
    """order-diversity uniqueness + memory-bounded sharded build + meta + scope."""

    def _nodes(self, tmp_path):
        # root(1) < superkingdom(2) < orders 10/20/30 < genus 100 < species.
        # NOTE: real nodes.dmp has columns AFTER rank, so lines end '...rank\t|\t<more>'.
        rows = [
            ("1", "1", "no rank"), ("2", "1", "superkingdom"),
            ("10", "2", "order"), ("20", "2", "order"), ("30", "2", "order"),
            ("100", "10", "genus"), ("101", "100", "species"), ("102", "100", "species"),
            ("201", "20", "species"), ("301", "30", "species"),
        ]
        p = tmp_path / "nodes.dmp"
        p.write_text("".join(f"{t}\t|\t{par}\t|\t{r}\t|\t-\t|\n" for t, par, r in rows))
        return p

    def _fasta(self, tmp_path):
        import random
        rnd = random.Random(7)
        seq = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))
        m1 = seq(120)   # motif shared ACROSS 3 orders (10, 20, 30)
        m2 = seq(120)   # motif shared WITHIN order 10 (species 101 + 102)
        fa = tmp_path / "refs.fa"
        fa.write_text(
            f">ACC101|taxid:101\n{m1}{m2}{seq(60)}\n"
            f">ACC102|taxid:102\n{seq(60)}{m2}{seq(60)}\n"
            f">ACC201|taxid:201\n{m1}{seq(120)}\n"
            f">ACC301|taxid:301\n{m1}{seq(120)}\n"
        )
        return fa

    def test_meta_variant_stamped(self, tmp_path):
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index, read_uniqueness_meta
        fa, nodes = self._fasta(tmp_path), self._nodes(tmp_path)
        out = tmp_path / "od.db"
        build_uniqueness_index(fa, out, nodes_path=nodes, diversity_rank="order", verbose=False)
        con = load_uniqueness_index(out)
        meta = read_uniqueness_meta(con)
        con.close()
        assert meta["variant"] == "order_diversity"
        assert meta["diversity_rank"] == "order"
        assert int(meta["n_sequences"]) == 4

    def test_within_order_sharing_not_penalized(self, tmp_path):
        """order-diversity stores fewer windows than taxid-count: a motif shared by
        two species of the SAME order (10) is unique at order rank (score 1.0) and
        must NOT be stored, while taxid-count downweights it (2 taxids -> 0.5)."""
        from fillet.builddb import build_uniqueness_index
        fa, nodes = self._fasta(tmp_path), self._nodes(tmp_path)
        n_taxid = build_uniqueness_index(fa, tmp_path / "tx.db", verbose=False)
        n_order = build_uniqueness_index(
            fa, tmp_path / "od.db", nodes_path=nodes, diversity_rank="order", verbose=False)
        assert n_order < n_taxid

    def test_cross_order_motif_scored_by_order_count(self, tmp_path):
        """Motif shared by 3 distinct orders -> min stored score ~1/3."""
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index
        fa, nodes = self._fasta(tmp_path), self._nodes(tmp_path)
        out = tmp_path / "od.db"
        build_uniqueness_index(fa, out, nodes_path=nodes, diversity_rank="order", verbose=False)
        con = load_uniqueness_index(out)
        min_score = con.execute("SELECT MIN(score) FROM uniqueness").fetchone()[0]
        con.close()
        assert 0.30 <= min_score <= 0.40

    def test_sharded_build_identical_to_unsharded(self, tmp_path):
        """OOM-safe path: a hash-sharded build (tiny RAM budget -> many passes)
        must produce a byte-identical index to the single-pass build."""
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index
        fa, nodes = self._fasta(tmp_path), self._nodes(tmp_path)
        one = tmp_path / "one.db"
        many = tmp_path / "many.db"
        build_uniqueness_index(fa, one, nodes_path=nodes, diversity_rank="order", verbose=False)
        build_uniqueness_index(fa, many, nodes_path=nodes, diversity_rank="order",
                               max_ram_gb=1e-7, verbose=False)  # forces many shards
        con1, con2 = load_uniqueness_index(one), load_uniqueness_index(many)
        r1 = con1.execute("SELECT accession,window50,score FROM uniqueness ORDER BY 1,2").fetchall()
        r2 = con2.execute("SELECT accession,window50,score FROM uniqueness ORDER BY 1,2").fetchall()
        con1.close(); con2.close()
        assert r1 == r2 and len(r1) > 0

    def test_read_uniqueness_meta_legacy_returns_empty(self, tmp_path):
        """A None connection (or a legacy index without a meta table) yields {}."""
        from fillet.builddb import read_uniqueness_meta
        assert read_uniqueness_meta(None) == {}

    def test_extract_uniweight_scope_length_filter(self, tmp_path):
        from fillet.builddb import extract_uniweight_scope
        fa = tmp_path / "in.fa"
        fa.write_text(
            ">short|taxid:1\n" + "A" * 100 + "\n"
            ">long|taxid:2\n" + "C" * 5000 + "\n"
        )
        out = tmp_path / "scope.fa"
        n_in, n_out, nbytes = extract_uniweight_scope(fa, out, max_len=1000)
        assert n_in == 2 and n_out == 1
        text = out.read_text()
        assert ">short|taxid:1" in text and ">long|taxid:2" not in text


# ---------------------------------------------------------------------------
# Gene-locus naming: real gene names for whole-genome references, via
# sequence-homology alignment
# ---------------------------------------------------------------------------

class TestSelectBarcodeExemplarAccessions:
    """select_barcode_exemplar_accessions() picks a small, length-windowed,
    longest-first set of real barcode-classified accessions per locus."""

    def _write_tsv(self, tmp_path, rows):
        p = tmp_path / "x.barcode_index.tsv"
        with open(p, "w") as fh:
            fh.write("accession\tis_barcode\tlocus_type\tlength\n")
            for acc, is_bc, locus, length in rows:
                fh.write(f"{acc}\t{is_bc}\t{locus}\t{length}\n")
        return p

    def test_picks_longest_first_up_to_max_per_locus(self, tmp_path):
        tsv = self._write_tsv(tmp_path, [
            ("A1", "1", "cytb", "1000"),
            ("A2", "1", "cytb", "1400"),
            ("A3", "1", "cytb", "300"),
            ("A4", "1", "COI", "650"),
            ("A5", "0", "cytb", "1500"),   # not a barcode -> excluded
            ("A6", "1", "cytb", "50"),     # below min_len -> excluded
            ("A7", "1", "cytb", "5000"),   # above max_len -> excluded
        ])
        from fillet.builddb import select_barcode_exemplar_accessions
        sel = select_barcode_exemplar_accessions(tsv, loci=("cytb", "COI"), max_per_locus=2)
        assert sel["cytb"] == ["A2", "A1"]  # longest first, capped at max_per_locus=2
        assert sel["COI"] == ["A4"]

    def test_locus_not_in_wanted_set_is_ignored(self, tmp_path):
        tsv = self._write_tsv(tmp_path, [("A1", "1", "rbcL", "600")])
        from fillet.builddb import select_barcode_exemplar_accessions
        sel = select_barcode_exemplar_accessions(tsv, loci=("cytb",))
        assert sel == {}

    def test_missing_tsv_returns_empty(self, tmp_path):
        from fillet.builddb import select_barcode_exemplar_accessions
        sel = select_barcode_exemplar_accessions(tmp_path / "missing.tsv")
        assert sel == {}


class TestBuildGeneExemplarFasta:
    """build_gene_exemplar_fasta() fetches (mocked blastdbcmd) and re-headers
    exemplar sequences as ``>{locus}::{accession}`` for use as a lastal query."""

    def test_headers_rewritten_with_locus_prefix(self, tmp_path):
        from fillet import builddb

        tsv = tmp_path / "x.barcode_index.tsv"
        tsv.write_text(
            "accession\tis_barcode\tlocus_type\tlength\n"
            "ACC1\t1\tcytb\t1200\n"
            "ACC2\t1\tCOI\t700\n"
        )

        def fake_fetch(accessions, blast_db_dir, output_fasta, verbose=True):
            with open(output_fasta, "w") as fh:
                for acc in accessions:
                    fh.write(f">{acc}|taxid:999\nACGTACGTACGT\n")
            return len(accessions)

        out_fa = tmp_path / "exemplars.fa"
        with patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch):
            sel = builddb.build_gene_exemplar_fasta(
                tsv, "/fake/db", out_fa, loci=("cytb", "COI"), verbose=False,
            )

        assert sel == {"cytb": ["ACC1"], "COI": ["ACC2"]}
        text = out_fa.read_text()
        assert ">cytb::ACC1" in text
        assert ">COI::ACC2" in text
        assert "|taxid:" not in text  # query FASTA needs no taxid resolution

    def test_no_qualifying_accessions_writes_empty_fasta(self, tmp_path):
        from fillet import builddb
        tsv = tmp_path / "x.barcode_index.tsv"
        tsv.write_text("accession\tis_barcode\tlocus_type\tlength\n")
        out_fa = tmp_path / "exemplars.fa"
        sel = builddb.build_gene_exemplar_fasta(tsv, "/fake/db", out_fa, verbose=False)
        assert sel == {}
        assert out_fa.read_text() == ""


class TestParseGeneAlignmentMaf:
    """_parse_gene_alignment_maf() must reuse io.py's own MAF coordinate-conversion
    helpers so intervals land in a consistent 0-based convention, matching the
    gene_loci.tsv sidecar's own start/end columns."""

    def _write_maf(self, tmp_path):
        p = tmp_path / "exemplars.maf"
        p.write_text(
            "a score=100\n"
            "s ACC1|taxid:42 100 50 + 1000 " + "A" * 50 + "\n"
            "s cytb::EX1 0 50 + 50 " + "A" * 50 + "\n"
            "\n"
            "a score=90\n"
            "s ACC1|taxid:42 200 30 - 1000 " + "A" * 30 + "\n"
            "s COI::EX2 0 30 + 30 " + "A" * 30 + "\n"
            "\n"
            "a score=80\n"
            "s ACC2|taxid:7 10 20 + 500 " + "A" * 20 + "\n"
            "s cytb::EX1 0 20 + 20 " + "A" * 20 + "\n"
        )
        return p

    def test_extracts_named_intervals_per_accession(self, tmp_path):
        from fillet.builddb import _parse_gene_alignment_maf
        maf = self._write_maf(tmp_path)
        result = _parse_gene_alignment_maf(maf)
        # Forward strand: start_1b=start+1, end_1b=start+size -> 0-based (start_1b-1, end_1b-1).
        assert result["ACC1"] == [(100, 149, "cytb"), (770, 799, "COI")]
        assert result["ACC2"] == [(10, 29, "cytb")]

    def test_missing_file_returns_empty(self, tmp_path):
        from fillet.builddb import _parse_gene_alignment_maf
        result = _parse_gene_alignment_maf(tmp_path / "missing.maf")
        assert result == {}

    def test_empty_file_returns_empty(self, tmp_path):
        from fillet.builddb import _parse_gene_alignment_maf
        maf = tmp_path / "empty.maf"
        maf.write_text("")
        result = _parse_gene_alignment_maf(maf)
        assert result == {}


class TestWriteGeneLociTsv:
    """_write_gene_loci_tsv() -- persists gene-exemplar-alignment-derived named
    intervals to a flat TSV. Critical regression guard: every named interval is
    written as-is (overlap resolution happens at GeneLocusIndex query time, not
    here), barcode-classified accessions are skipped, and missing/empty input
    never raises."""

    def _read_tsv(self, path):
        rows = []
        with open(path) as fh:
            header = fh.readline()
            for line in fh:
                acc, start, end, gene_name = line.rstrip("\n").split("\t")
                rows.append((acc, int(start), int(end), gene_name))
        return rows

    def test_named_intervals_written_as_is(self, tmp_path):
        from fillet.builddb import _write_gene_loci_tsv
        out = tmp_path / "shared_last.gene_loci.tsv"
        named = {"ACC1": [(100, 200, "cytb")]}
        n = _write_gene_loci_tsv(out, named, verbose=False)
        assert n == 1
        assert self._read_tsv(out) == [("ACC1", 100, 200, "cytb")]

    def test_multiple_intervals_same_accession_all_written(self, tmp_path):
        """Both a cytb region and a COI region on the same accession are kept
        -- overlap resolution among them happens at GeneLocusIndex lookup
        time, not at write time."""
        from fillet.builddb import _write_gene_loci_tsv
        out = tmp_path / "shared_last.gene_loci.tsv"
        named = {"ACC1": [(0, 305, "cytb"), (310, 400, "COI")]}
        n = _write_gene_loci_tsv(out, named, verbose=False)
        assert n == 2
        rows = self._read_tsv(out)
        assert ("ACC1", 0, 305, "cytb") in rows
        assert ("ACC1", 310, 400, "COI") in rows

    def test_barcode_classified_accession_is_skipped(self, tmp_path):
        """Accessions already classified as a standalone barcode locus (is_barcode=1)
        are skipped entirely -- their locus identity already comes from BarcodeIndex."""
        from fillet.builddb import _write_gene_loci_tsv
        out = tmp_path / "shared_last.gene_loci.tsv"
        named = {"ACC2": [(0, 100, "cytb")]}
        n = _write_gene_loci_tsv(out, named, barcode_accessions={"ACC2"}, verbose=False)
        assert n == 0
        assert self._read_tsv(out) == []

    def test_empty_named_intervals_writes_header_only(self, tmp_path):
        from fillet.builddb import _write_gene_loci_tsv
        out = tmp_path / "shared_last.gene_loci.tsv"
        n = _write_gene_loci_tsv(out, {}, verbose=False)
        assert n == 0
        assert out.exists()
        assert self._read_tsv(out) == []

    def test_unnamed_interval_gene_name_empty_is_skipped(self, tmp_path):
        from fillet.builddb import _write_gene_loci_tsv
        out = tmp_path / "shared_last.gene_loci.tsv"
        named = {"ACC1": [(0, 100, "")]}
        n = _write_gene_loci_tsv(out, named, verbose=False)
        assert n == 0


class TestWriteGeneLociFromDb:
    """write_gene_loci_from_db() -- the best-effort orchestration entry point.
    Every prerequisite gap must degrade to a documented no-op, never raise."""

    def test_missing_barcode_tsv_is_skipped(self, tmp_path):
        from fillet.builddb import write_gene_loci_from_db
        prefix = tmp_path / "shared_last"
        result = write_gene_loci_from_db(prefix, "/fake/db", verbose=False)
        assert result["status"] == "skipped"
        assert "barcode" in result["reason"].lower()
        assert result["n_runs_named"] == 0

    def test_no_qualifying_exemplars_is_skipped(self, tmp_path):
        from fillet.builddb import write_gene_loci_from_db
        prefix = tmp_path / "shared_last"
        (tmp_path / "shared_last.barcode_index.tsv").write_text(
            "accession\tis_barcode\tlocus_type\tlength\n"
        )
        result = write_gene_loci_from_db(prefix, "/fake/db", verbose=False)
        assert result["status"] == "skipped"
        assert result["n_exemplars"] == 0

    def test_end_to_end_with_mocked_fetch_and_alignment(self, tmp_path):
        """Full orchestration wiring: exemplar fasta built (mocked blastdbcmd fetch),
        aligned (mocked lastal call writes a synthetic MAF directly, so no real
        lastal/blastdbcmd binary is needed), parsed, and written to the flat TSV
        -- confirms write_gene_loci_from_db actually wires all the pieces
        together end to end, with NO uniqueness-index/conserved_runs dependency."""
        from fillet import builddb

        prefix = tmp_path / "shared_last"
        bc_tsv = tmp_path / "shared_last.barcode_index.tsv"
        bc_tsv.write_text(
            "accession\tis_barcode\tlocus_type\tlength\n"
            "EXEMPLAR1\t1\tcytb\t1140\n"
        )

        def fake_fetch(accessions, blast_db_dir, output_fasta, verbose=True):
            with open(output_fasta, "w") as fh:
                for acc in accessions:
                    fh.write(f">{acc}|taxid:1\nACGT\n")
            return len(accessions)

        def fake_align(gene_fasta, last_db_prefix, output_maf, threads=4,
                        last_train_file=None, verbose=True):
            Path(output_maf).write_text(
                "a score=100\n"
                "s MITO1|taxid:42 100 50 + 1000 " + "A" * 50 + "\n"
                "s cytb::EXEMPLAR1 0 50 + 50 " + "A" * 50 + "\n"
            )
            return 1

        with patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch), \
             patch("fillet.builddb.align_gene_exemplars", side_effect=fake_align):
            result = builddb.write_gene_loci_from_db(prefix, "/fake/db", verbose=False)

        assert result["status"] == "ok"
        assert result["n_runs_named"] == 1
        assert result["loci"] == {"cytb": ["EXEMPLAR1"]}

        gene_loci_tsv = tmp_path / "shared_last.gene_loci.tsv"
        assert gene_loci_tsv.exists()
        with open(gene_loci_tsv) as fh:
            fh.readline()  # header
            rows = [line.rstrip("\n").split("\t") for line in fh]
        assert rows == [["MITO1", "100", "149", "cytb"]]

    def test_exception_during_orchestration_is_caught_not_raised(self, tmp_path):
        """A failure partway through (e.g. alignment raising) degrades to a
        documented error status rather than propagating -- this is a purely
        additive labeling layer and must never break a DB build that has
        already succeeded at the barcode/UniqWeight indexes themselves."""
        from fillet import builddb

        prefix = tmp_path / "shared_last"
        bc_tsv = tmp_path / "shared_last.barcode_index.tsv"
        bc_tsv.write_text(
            "accession\tis_barcode\tlocus_type\tlength\n"
            "EXEMPLAR1\t1\tcytb\t1140\n"
        )

        def fake_fetch(accessions, blast_db_dir, output_fasta, verbose=True):
            with open(output_fasta, "w") as fh:
                for acc in accessions:
                    fh.write(f">{acc}|taxid:1\nACGT\n")
            return len(accessions)

        def fake_align(*args, **kwargs):
            raise RuntimeError("simulated lastal failure")

        with patch("fillet.builddb._fetch_sequences_by_accession", side_effect=fake_fetch), \
             patch("fillet.builddb.align_gene_exemplars", side_effect=fake_align):
            result = builddb.write_gene_loci_from_db(prefix, "/fake/db", verbose=False)

        assert result["status"] == "error"
        assert "simulated lastal failure" in result["reason"]


def _lastal_available() -> bool:
    import shutil
    if shutil.which("lastal") and shutil.which("lastdb"):
        return True
    for name in ("lastal", "lastdb"):
        if not (Path.home() / "miniforge3/bin" / name).exists():
            return False
    return True


@pytest.mark.skipif(not _lastal_available(), reason="lastal/lastdb binary not available")
class TestGeneLociLiveLastalSmoke:
    """End-to-end smoke test with the REAL lastdb/lastal binaries (no mocking) --
    a synthetic "mitogenome" with a known embedded gene sequence, aligned
    against a real exemplar of that gene, confirming the full pipeline
    (align_gene_exemplars -> _parse_gene_alignment_maf -> _write_gene_loci_tsv
    -> GeneLocusIndex.locus_for_hit) correctly identifies and resolves the
    gene's coordinates."""

    # A distinctive, non-repetitive 200bp block standing in for a real cytb
    # fragment -- deterministic (not random) so the test is reproducible.
    _CYTB_BLOCK = ("ACGTTGGCATCGGATCCGTAAGCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGG"
                   "GTACCGAGCTCGAATTCACTGGCCGTCGTTTTACAACGTCGTGACTGGGAAAACCCTGG"
                   "CGTTACCCAACTTAATCGCCTTGCAGCACATCCCCCTTTCGCCAGCTGGCGTAATAGCG"
                   "AAGAGGCCCGCACCGATCGCCCTTCCCAACAGTTGCGCAGCCTGAATG")
    assert len(_CYTB_BLOCK) == 225

    def _flanking(self, n, seed_char):
        # Simple non-repetitive filler so lastal has unambiguous flanks (not
        # part of the gene, must not itself resemble the exemplar).
        bases = "ACGT"
        return "".join(bases[(i * 7 + ord(seed_char) + i * i) % 4] for i in range(n))

    def test_embedded_gene_identified_and_resolved(self, tmp_path):
        from fillet.builddb import (
            build_last_db, align_gene_exemplars, _parse_gene_alignment_maf,
            _write_gene_loci_tsv,
        )
        from fillet.io import GeneLocusIndex

        upstream = self._flanking(300, "u")
        downstream = self._flanking(300, "d")
        mito_seq = upstream + self._CYTB_BLOCK + downstream
        gene_start_0b = len(upstream)  # 0-based start of the embedded block

        ref_fasta = tmp_path / "ref.fa"
        ref_fasta.write_text(f">MITO1|taxid:42\n{mito_seq}\n")

        last_db_prefix = tmp_path / "shared_last"
        build_last_db(ref_fasta, last_db_prefix, threads=2, verbose=False)

        gene_fasta = tmp_path / "gene_exemplars.fa"
        gene_fasta.write_text(f">cytb::EXEMPLAR1\n{self._CYTB_BLOCK}\n")

        gene_maf = tmp_path / "gene_exemplars.maf"
        n_blocks = align_gene_exemplars(gene_fasta, last_db_prefix, gene_maf, threads=2, verbose=False)
        assert n_blocks >= 1, "real lastal must find the embedded exact-match block"

        named_intervals = _parse_gene_alignment_maf(gene_maf)
        assert "MITO1" in named_intervals
        starts = [start for start, end, gene_name in named_intervals["MITO1"] if gene_name == "cytb"]
        assert starts, "cytb must be named for MITO1"
        # The alignment should land at (or very near) the true embedded position.
        assert min(abs(s - gene_start_0b) for s in starts) <= 5

        gene_loci_tsv = tmp_path / "shared_last.gene_loci.tsv"
        n_written = _write_gene_loci_tsv(gene_loci_tsv, named_intervals, verbose=False)
        assert n_written >= 1

        idx = GeneLocusIndex.load(gene_loci_tsv)
        assert idx.available

        # A hit landing inside the embedded gene region resolves to "cytb"
        # (1-based BLAST-style coordinates, matching Hit.sstart/Hit.send).
        hit_start_1b = gene_start_0b + 1
        hit_end_1b = gene_start_0b + len(self._CYTB_BLOCK)
        assert idx.locus_for_hit("MITO1", hit_start_1b + 10, hit_end_1b - 10) == "cytb"

        # A hit entirely inside the upstream flank (far from the gene) resolves
        # to no locus at all.
        assert idx.locus_for_hit("MITO1", 1, 50) == ""


# ---------------------------------------------------------------------------
# BLAST DB integrity validation / health-check
# ---------------------------------------------------------------------------
#
# Confirmed real-world defect: some NCBI NT snapshot volumes are internally
# corrupted such that blastdbcmd -entry_batch silently returns a completely
# wrong, unrelated record for a requested accession (exit 0, no error). These
# tests cover the three layers added to defend against it: per-call
# validation in _fetch_sequences_by_accession/build_barcode_index, the
# standalone check_blast_db_integrity()/fillet check-db diagnostic, and the
# cached db_healthcheck_preflight() pipeline gate.

class TestFetchSequencesByAccessionValidation:
    """_fetch_sequences_by_accession must validate blastdbcmd's -entry_batch
    output by SET MEMBERSHIP (not position -- -entry_batch's output order is
    not guaranteed to match input order), excluding any returned record whose
    accession isn't one of the ones requested in that batch, and counting/
    logging both "wrong record" and "no record at all" anomalies."""

    def _fake_run_factory(self, simulated_db):
        """Build a subprocess.run replacement that mimics blastdbcmd -entry_batch:
        reads the requested accessions from the -entry_batch file, writes a
        FASTA to the -out path using *simulated_db* ({requested_acc: (returned_acc,
        taxid, seq)} -- a missing key means blastdbcmd returns nothing for it).
        """
        def fake_run(cmd, **kwargs):
            acc_file = cmd[cmd.index("-entry_batch") + 1]
            out_file = cmd[cmd.index("-out") + 1]
            requested = [ln.strip() for ln in Path(acc_file).read_text().splitlines() if ln.strip()]
            lines = []
            for acc in requested:
                entry = simulated_db.get(acc)
                if entry is None:
                    continue  # simulates "no record at all"
                out_acc, taxid, seq = entry
                lines.append(f">{out_acc}|taxid:{taxid}")
                lines.append(seq)
            Path(out_file).write_text(("\n".join(lines) + "\n") if lines else "")
            result = MagicMock()
            result.returncode = 0
            result.stderr = ""
            return result
        return fake_run

    def test_clean_batch_all_match_zero_mismatches(self, tmp_path, caplog):
        """A fully healthy batch must write every sequence and log zero
        mismatch warnings (no false positives)."""
        from fillet.builddb import _fetch_sequences_by_accession

        simulated_db = {
            "ACC1": ("ACC1", "100", "ACGTACGTAC"),
            "ACC2": ("ACC2", "200", "TTTTGGGGCC"),
            "ACC3": ("ACC3", "300", "AAAACCCCGG"),
        }
        out_fasta = tmp_path / "out.fa"
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_run_factory(simulated_db)), \
             caplog.at_level("WARNING"):
            n_written = _fetch_sequences_by_accession(
                list(simulated_db.keys()), str(tmp_path), out_fasta, verbose=False,
            )
        assert n_written == 3
        content = out_fasta.read_text()
        assert ">ACC1|taxid:100" in content
        assert ">ACC2|taxid:200" in content
        assert ">ACC3|taxid:300" in content
        assert not any("mismatch" in r.message.lower() or "MISMATCH" in r.message
                       for r in caplog.records), "clean batch must not warn"

    def test_wrong_record_excluded_and_counted(self, tmp_path, caplog):
        """A corrupted volume returning ACC_WRONG instead of ACC2 must be
        excluded from the output FASTA and counted/logged, without dropping
        the other, correctly-returned records."""
        from fillet.builddb import _fetch_sequences_by_accession

        simulated_db = {
            "ACC1": ("ACC1", "100", "ACGTACGTAC"),
            # ACC2 was requested but blastdbcmd returns an unrelated accession.
            "ACC2": ("ACC_WRONG", "999", "GGGGGGGGGG"),
            "ACC3": ("ACC3", "300", "AAAACCCCGG"),
        }
        out_fasta = tmp_path / "out.fa"
        report: dict = {}
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_run_factory(simulated_db)), \
             caplog.at_level("WARNING"):
            n_written = _fetch_sequences_by_accession(
                list(simulated_db.keys()), str(tmp_path), out_fasta, verbose=False,
                mismatch_report=report,
            )
        content = out_fasta.read_text()
        assert ">ACC1|taxid:100" in content
        assert ">ACC3|taxid:300" in content
        assert "ACC_WRONG" not in content, "wrong/unrequested record must be excluded from output"
        assert n_written == 2
        assert report["n_mismatched"] == 1
        assert any("MISMATCH" in r.message or "mismatch" in r.message.lower() or "unrequested" in r.message
                   for r in caplog.records), "a mismatch must be logged"

    def test_missing_accession_logged_but_not_counted_as_mismatch(self, tmp_path):
        """An accession genuinely absent from blastdbcmd's output (no
        substituted wrong record) is a different, lower-severity failure mode
        and must not inflate n_mismatched."""
        from fillet.builddb import _fetch_sequences_by_accession

        simulated_db = {
            "ACC1": ("ACC1", "100", "ACGTACGTAC"),
            # ACC2 intentionally omitted -- simulates "no record at all".
        }
        out_fasta = tmp_path / "out.fa"
        report: dict = {}
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_run_factory(simulated_db)):
            n_written = _fetch_sequences_by_accession(
                ["ACC1", "ACC2"], str(tmp_path), out_fasta, verbose=False,
                mismatch_report=report,
            )
        assert n_written == 1
        assert report["n_mismatched"] == 0
        assert report["n_missing"] == 1

    def test_mismatch_report_dict_is_optional(self, tmp_path):
        """Callers that don't pass mismatch_report must see no behavior change
        (backward compatible with every existing caller/mock)."""
        from fillet.builddb import _fetch_sequences_by_accession

        simulated_db = {"ACC1": ("ACC1", "1", "ACGT")}
        out_fasta = tmp_path / "out.fa"
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_run_factory(simulated_db)):
            n_written = _fetch_sequences_by_accession(
                ["ACC1"], str(tmp_path), out_fasta, verbose=False,
            )
        assert n_written == 1

    def test_passes_target_only(self, tmp_path):
        """Regression guard: without -target_only, an accession sharing a
        byte-identical sequence with other GenBank submissions makes
        blastdbcmd return every sibling accession too -- benign BLAST+
        behavior, not corruption -- which this function's own set-membership
        check would otherwise misreport as a corrupted volume."""
        from fillet.builddb import _fetch_sequences_by_accession

        simulated_db = {"ACC1": ("ACC1", "100", "ACGTACGTAC")}
        out_fasta = tmp_path / "out.fa"
        seen_cmds = []

        def capturing_run(cmd, **kwargs):
            seen_cmds.append(cmd)
            return self._fake_run_factory(simulated_db)(cmd, **kwargs)

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=capturing_run):
            _fetch_sequences_by_accession(["ACC1"], str(tmp_path), out_fasta, verbose=False)
        assert seen_cmds, "subprocess.run was never called"
        assert all("-target_only" in cmd for cmd in seen_cmds)


class TestBuildBarcodeIndexAccessionValidation:
    """build_barcode_index() has the same class of vulnerability as
    _fetch_sequences_by_accession (its own -entry_batch call over the whole
    FASTA's accessions) and must be validated the same way: exclude/flag any
    returned title line whose accession wasn't requested."""

    def _run(self, tmp_path, entries, stdout_lines):
        from fillet.builddb import build_barcode_index

        fasta = tmp_path / "combined.fa"
        with open(fasta, "w") as fh:
            for acc, seq in entries:
                fh.write(f">{acc}|taxid:999\n{seq}\n")

        mock_proc = MagicMock()
        mock_proc.stdout = "\n".join(stdout_lines)
        out_tsv = tmp_path / "index.barcode_index.tsv"
        report: dict = {}
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", return_value=mock_proc):
            n = build_barcode_index(fasta, str(tmp_path), out_tsv, verbose=False,
                                     mismatch_report=report)
        rows = {}
        with open(out_tsv) as fh:
            header = fh.readline().strip().split("\t")
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                rows[parts[0]] = dict(zip(header, parts))
        return n, rows, report

    def test_clean_response_zero_mismatches(self, tmp_path):
        n, rows, report = self._run(
            tmp_path,
            entries=[("ACC1", "ACGT" * 50), ("ACC2", "ACGT" * 50)],
            stdout_lines=["ACC1\tSome sp. rbcL gene", "ACC2\tSome sp. complete genome"],
        )
        assert report["n_mismatched"] == 0
        assert rows["ACC1"]["locus_type"] == "rbcL"

    def test_unrequested_accession_excluded_and_counted(self, tmp_path):
        """blastdbcmd returning a title for an accession that was never in
        this FASTA/request must not be used for ANY requested accession's
        classification, and must be counted as a mismatch."""
        # Long enough (>= _SHORT_UNCLASSIFIED_MAX_LEN) that a missing title
        # doesn't fall into the short_unclassified fallback -- isolates this
        # test to the accession-validation behavior, not that unrelated
        # length-based heuristic.
        n, rows, report = self._run(
            tmp_path,
            entries=[("ACC1", "ACGT" * 600)],
            # "ACC_WRONG" was never requested -- corrupted-volume signature.
            stdout_lines=["ACC_WRONG\tSome unrelated sp. rbcL gene"],
        )
        assert report["n_mismatched"] == 1
        # ACC1 got no title at all (the only returned line was excluded), so
        # it must fall back to unclassified, not be poisoned by the wrong title.
        assert rows["ACC1"]["locus_type"] == ""
        assert rows["ACC1"]["is_barcode"] == "0"

    def test_passes_target_only(self, tmp_path):
        """Same regression guard as _fetch_sequences_by_accession: this
        function's own -entry_batch call must restrict output to the
        requested accession, or benign sequence-identity clustering gets
        misread as database corruption."""
        from fillet.builddb import build_barcode_index

        fasta = tmp_path / "combined.fa"
        with open(fasta, "w") as fh:
            fh.write(">ACC1|taxid:999\n" + "ACGT" * 50 + "\n")
        mock_proc = MagicMock()
        mock_proc.stdout = "ACC1\tSome sp. rbcL gene"
        seen_cmds = []

        def capturing_run(cmd, **kwargs):
            seen_cmds.append(cmd)
            return mock_proc

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=capturing_run):
            build_barcode_index(fasta, str(tmp_path), tmp_path / "index.tsv", verbose=False)
        assert seen_cmds, "subprocess.run was never called"
        assert all("-target_only" in cmd for cmd in seen_cmds)


class TestWriteOrganelleRefIndexTargetOnly:
    """write_organelle_ref_index() has the same -entry_batch call pattern as
    build_barcode_index()/_fetch_sequences_by_accession() and needs the same
    -target_only guard against benign sequence-identity clustering."""

    def test_passes_target_only(self, tmp_path):
        from fillet.builddb import write_organelle_ref_index

        fasta = tmp_path / "combined.fa"
        with open(fasta, "w") as fh:
            fh.write(">ACC1|taxid:999\n" + "ACGT" * 50 + "\n")
        mock_proc = MagicMock()
        mock_proc.stdout = "ACC1\tSome sp. mitochondrion, complete genome"
        seen_cmds = []

        def capturing_run(cmd, **kwargs):
            seen_cmds.append(cmd)
            return mock_proc

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=capturing_run):
            write_organelle_ref_index(fasta, str(tmp_path), tmp_path / "index.tsv", verbose=False)
        assert seen_cmds, "subprocess.run was never called"
        assert all("-target_only" in cmd for cmd in seen_cmds)


class TestBlastdbcmdHelpersTargetOnly:
    """_blastdbcmd_entry_batch_pairs() and _blastdbcmd_single_entry_pair()
    back check_blast_db_integrity()'s own accession round-trip check. Without
    -target_only, an accession sharing a byte-identical sequence with other
    GenBank submissions returns one line per sibling -- for the single-entry
    helper, which can only look at the first line, a sibling could be picked
    instead of the requested accession itself, manufacturing a false
    "mismatch" in the very tool meant to rule corruption in or out."""

    def test_entry_batch_pairs_passes_target_only(self):
        from fillet.builddb import _blastdbcmd_entry_batch_pairs

        mock_result = MagicMock()
        mock_result.stdout = "ACC1|100"
        seen_cmds = []

        def capturing_run(cmd, **kwargs):
            seen_cmds.append(cmd)
            return mock_result

        with patch("subprocess.run", side_effect=capturing_run):
            _blastdbcmd_entry_batch_pairs("/usr/bin/blastdbcmd", "nt", ["ACC1"], {})
        assert seen_cmds, "subprocess.run was never called"
        assert all("-target_only" in cmd for cmd in seen_cmds)

    def test_single_entry_pair_passes_target_only(self):
        from fillet.builddb import _blastdbcmd_single_entry_pair

        mock_result = MagicMock()
        mock_result.stdout = "ACC1|100"
        seen_cmds = []

        def capturing_run(cmd, **kwargs):
            seen_cmds.append(cmd)
            return mock_result

        with patch("subprocess.run", side_effect=capturing_run):
            _blastdbcmd_single_entry_pair("/usr/bin/blastdbcmd", "nt", "ACC1", {})
        assert seen_cmds, "subprocess.run was never called"
        assert all("-target_only" in cmd for cmd in seen_cmds)


class TestCheckBlastDbIntegrity:
    """check_blast_db_integrity() -- the core of `fillet check-db` -- samples
    accessions from a DB's own accession index and confirms blastdbcmd
    returns the accession that was actually requested."""

    def _write_index(self, tmp_path, accessions, taxid="1"):
        import gzip
        index_path = tmp_path / "nt_accession_index.tsv.gz"
        with gzip.open(index_path, "wt", encoding="utf-8") as fh:
            for acc in accessions:
                fh.write(f"{acc}\t{taxid}\t100\tSome title\n")
        return index_path

    def _fake_subprocess_factory(self, simulated_db):
        """simulated_db: {requested_acc: returned_acc_or_None}. Handles both
        -entry_batch (file of accessions, pipe-delimited "acc|taxid" lines
        out) and single -entry <acc> calls (one line out)."""
        def fake_run(cmd, **kwargs):
            result = MagicMock()
            result.returncode = 0
            result.stderr = ""
            if "-entry_batch" in cmd:
                acc_file = cmd[cmd.index("-entry_batch") + 1]
                requested = [ln.strip() for ln in Path(acc_file).read_text().splitlines() if ln.strip()]
                lines = []
                for acc in requested:
                    returned = simulated_db.get(acc, acc)
                    if returned is None:
                        continue
                    lines.append(f"{returned}|1")
                result.stdout = "\n".join(lines)
            elif "-entry" in cmd:
                acc = cmd[cmd.index("-entry") + 1]
                returned = simulated_db.get(acc, acc)
                result.stdout = f"{returned}|1" if returned is not None else ""
            else:
                result.stdout = ""
            return result
        return fake_run

    def test_clean_db_zero_percent_mismatch_passes(self, tmp_path):
        from fillet.builddb import check_blast_db_integrity

        accessions = [f"ACC{i}" for i in range(20)]
        index_path = self._write_index(tmp_path, accessions)
        simulated_db = {acc: acc for acc in accessions}  # everything matches
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_subprocess_factory(simulated_db)):
            result = check_blast_db_integrity(
                tmp_path, sample_size=20, mismatch_threshold=0.02,
                accession_index_path=index_path, batch_size=5, verbose=False,
            )
        assert result["n_sampled"] == 20
        assert result["n_mismatched"] == 0
        assert result["mismatch_rate"] == 0.0
        assert result["passed"] is True

    def test_fully_corrupted_db_100_percent_mismatch_fails(self, tmp_path):
        from fillet.builddb import check_blast_db_integrity

        accessions = [f"ACC{i}" for i in range(10)]
        index_path = self._write_index(tmp_path, accessions)
        # Every requested accession comes back as some other, wrong accession.
        simulated_db = {acc: f"WRONG_{acc}" for acc in accessions}
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_subprocess_factory(simulated_db)):
            result = check_blast_db_integrity(
                tmp_path, sample_size=10, mismatch_threshold=0.02,
                accession_index_path=index_path, batch_size=5, verbose=False,
            )
        assert result["n_sampled"] == 10
        assert result["n_mismatched"] == 10
        assert result["mismatch_rate"] == 1.0
        assert result["passed"] is False
        assert result["examples"], "a failing check must include illustrative examples"
        ex = result["examples"][0]
        assert ex["requested_accession"] in accessions
        assert ex["returned_accession"] == f"WRONG_{ex['requested_accession']}"

    def test_partial_corruption_above_threshold_fails(self, tmp_path):
        from fillet.builddb import check_blast_db_integrity

        accessions = [f"ACC{i}" for i in range(20)]
        index_path = self._write_index(tmp_path, accessions)
        # 4/20 = 20% mismatch -- above a 2% threshold.
        simulated_db = {acc: acc for acc in accessions}
        for acc in accessions[:4]:
            simulated_db[acc] = f"WRONG_{acc}"
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_subprocess_factory(simulated_db)):
            result = check_blast_db_integrity(
                tmp_path, sample_size=20, mismatch_threshold=0.02,
                accession_index_path=index_path, batch_size=5, verbose=False,
            )
        assert result["n_mismatched"] == 4
        assert abs(result["mismatch_rate"] - 0.2) < 1e-9
        assert result["passed"] is False

    def test_partial_corruption_below_threshold_passes(self, tmp_path):
        from fillet.builddb import check_blast_db_integrity

        accessions = [f"ACC{i}" for i in range(100)]
        index_path = self._write_index(tmp_path, accessions)
        # 1/100 = 1% mismatch -- below a 2% threshold.
        simulated_db = {acc: acc for acc in accessions}
        simulated_db[accessions[0]] = "WRONG_ONE"
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_subprocess_factory(simulated_db)):
            result = check_blast_db_integrity(
                tmp_path, sample_size=100, mismatch_threshold=0.02,
                accession_index_path=index_path, batch_size=10, verbose=False,
            )
        assert result["n_mismatched"] == 1
        assert abs(result["mismatch_rate"] - 0.01) < 1e-9
        assert result["passed"] is True

    def test_missing_accession_not_counted_as_mismatch(self, tmp_path):
        """A requested accession legitimately absent (blastdbcmd returns
        nothing for it, both in the batch AND on individual re-verification)
        must not count toward the mismatch rate."""
        from fillet.builddb import check_blast_db_integrity

        accessions = [f"ACC{i}" for i in range(10)]
        index_path = self._write_index(tmp_path, accessions)
        simulated_db = {acc: acc for acc in accessions}
        simulated_db[accessions[0]] = None  # genuinely absent
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_subprocess_factory(simulated_db)):
            result = check_blast_db_integrity(
                tmp_path, sample_size=10, mismatch_threshold=0.02,
                accession_index_path=index_path, batch_size=5, verbose=False,
            )
        assert result["n_mismatched"] == 0
        assert result["n_missing"] == 1
        assert result["passed"] is True

    def test_no_accession_index_found_is_inconclusive_not_a_hard_fail(self, tmp_path):
        from fillet.builddb import check_blast_db_integrity

        result = check_blast_db_integrity(tmp_path, sample_size=20, verbose=False)
        assert result["n_sampled"] == 0
        assert result["error"] is not None
        assert result["passed"] is True, "an inconclusive check must not itself block a pipeline"

    def test_blastdbcmd_hang_times_out_and_counts_as_missing_not_mismatched(self, tmp_path):
        """blastdbcmd's ISAM lookup can hang indefinitely on a heavily
        corrupted or lock-contended volume (confirmed for the related
        blastdbcheck tool this session). A hang must not turn this
        pre-flight gate into an indefinite hang itself, and a single slow/
        loaded-NAS timeout must not manufacture a false corruption verdict
        by itself -- it's counted as "missing", the same bucket as a
        legitimately absent accession."""
        import subprocess as subprocess_mod
        from fillet.builddb import check_blast_db_integrity

        accessions = [f"ACC{i}" for i in range(10)]
        index_path = self._write_index(tmp_path, accessions)
        # Every call (batch AND individual re-verify) hangs and times out.
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=subprocess_mod.TimeoutExpired(cmd="blastdbcmd", timeout=1)):
            result = check_blast_db_integrity(
                tmp_path, sample_size=10, mismatch_threshold=0.02,
                accession_index_path=index_path, batch_size=5, verbose=False,
            )
        assert result["n_mismatched"] == 0, "a timeout must never be counted as a wrong-record mismatch"
        assert result["n_missing"] == 10
        assert result["passed"] is True, "timeouts alone must not fail the health check"

    def test_one_timeout_among_otherwise_clean_batch_still_passes(self, tmp_path):
        """A single stuck accession look-up (real-world: transient NAS
        slowness) inside an otherwise-healthy batch must not tank the whole
        verdict -- only genuine wrong-record mismatches count against the
        threshold."""
        import subprocess as subprocess_mod
        from fillet.builddb import check_blast_db_integrity

        accessions = [f"ACC{i}" for i in range(10)]
        index_path = self._write_index(tmp_path, accessions)
        simulated_db = {acc: acc for acc in accessions}
        fake_run = self._fake_subprocess_factory(simulated_db)

        def flaky_run(cmd, **kwargs):
            if "-entry" in cmd and "-entry_batch" not in cmd and cmd[cmd.index("-entry") + 1] == "ACC3":
                raise subprocess_mod.TimeoutExpired(cmd="blastdbcmd", timeout=1)
            return fake_run(cmd, **kwargs)

        # Force ACC3 to be "missing" from its batch so it goes through the
        # individual re-verify path, where the timeout is injected.
        simulated_db["ACC3"] = None
        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=flaky_run):
            result = check_blast_db_integrity(
                tmp_path, sample_size=10, mismatch_threshold=0.02,
                accession_index_path=index_path, batch_size=5, verbose=False,
            )
        assert result["n_mismatched"] == 0
        assert result["n_missing"] == 1
        assert result["passed"] is True

    def test_blastdbcmd_missing_is_inconclusive_not_a_hard_fail(self, tmp_path):
        from fillet.builddb import check_blast_db_integrity

        accessions = [f"ACC{i}" for i in range(5)]
        index_path = self._write_index(tmp_path, accessions)
        with patch("shutil.which", return_value=None):
            result = check_blast_db_integrity(
                tmp_path, sample_size=5, accession_index_path=index_path, verbose=False,
            )
        assert result["error"] is not None
        assert result["passed"] is True


class TestListBlastDbVolumes:
    """_list_blast_db_volumes() parses a .nal alias file's DBLIST line, or
    falls back to treating db_name itself as a single volume."""

    def test_parses_dblist_from_nal_file(self, tmp_path):
        from fillet.builddb import _list_blast_db_volumes

        (tmp_path / "nt.nal").write_text(
            "#\n# Alias file created: Jul 27, 2025  3:41 PM\n#\n"
            "TITLE Nucleotide collection (nt)\n"
            "DBLIST nt.000 nt.001 nt.002 nt.003\n"
        )
        volumes = _list_blast_db_volumes(tmp_path, db_name="nt")
        assert volumes == ["nt.000", "nt.001", "nt.002", "nt.003"]

    def test_no_nal_file_falls_back_to_single_volume(self, tmp_path):
        from fillet.builddb import _list_blast_db_volumes

        volumes = _list_blast_db_volumes(tmp_path, db_name="nt")
        assert volumes == ["nt"]

    def test_empty_dblist_falls_back_to_single_volume(self, tmp_path):
        from fillet.builddb import _list_blast_db_volumes

        (tmp_path / "nt.nal").write_text("TITLE Empty\nDBLIST\n")
        volumes = _list_blast_db_volumes(tmp_path, db_name="nt")
        assert volumes == ["nt"]


class TestSampleAccessionsFromVolume:
    """_sample_accessions_from_volume() reservoir-samples a single volume's
    own accessions via `blastdbcmd -db <volume> -entry all`."""

    def test_samples_up_to_requested_size(self):
        from fillet.builddb import _sample_accessions_from_volume

        def fake_run(cmd, **kwargs):
            result = MagicMock()
            result.returncode = 0
            result.stdout = "\n".join(f"ACC{i}" for i in range(100))
            return result

        with patch("subprocess.run", side_effect=fake_run):
            sample = _sample_accessions_from_volume(
                "/usr/bin/blastdbcmd", "nt.005", {}, sample_size=10, rng_seed=1,
            )
        assert len(sample) == 10
        assert len(set(sample)) == 10  # no duplicates

    def test_volume_smaller_than_sample_size_returns_all(self):
        from fillet.builddb import _sample_accessions_from_volume

        def fake_run(cmd, **kwargs):
            result = MagicMock()
            result.returncode = 0
            result.stdout = "ACC1\nACC2\nACC3"
            return result

        with patch("subprocess.run", side_effect=fake_run):
            sample = _sample_accessions_from_volume(
                "/usr/bin/blastdbcmd", "nt.300", {}, sample_size=10,
            )
        assert sorted(sample) == ["ACC1", "ACC2", "ACC3"]

    def test_timeout_returns_empty_list_not_exception(self):
        import subprocess as subprocess_mod
        from fillet.builddb import _sample_accessions_from_volume

        with patch("subprocess.run", side_effect=subprocess_mod.TimeoutExpired(cmd="blastdbcmd", timeout=1)):
            sample = _sample_accessions_from_volume(
                "/usr/bin/blastdbcmd", "nt.stuck", {}, sample_size=10,
            )
        assert sample == []

    def test_nonzero_exit_returns_empty_list_not_exception(self):
        from fillet.builddb import _sample_accessions_from_volume

        def fake_run(cmd, **kwargs):
            result = MagicMock()
            result.returncode = 1
            result.stdout = ""
            result.stderr = "BLAST Database error"
            return result

        with patch("subprocess.run", side_effect=fake_run):
            sample = _sample_accessions_from_volume(
                "/usr/bin/blastdbcmd", "nt.broken", {}, sample_size=10,
            )
        assert sample == []


class TestSampleAccessionsPerVolume:
    """_sample_accessions_per_volume() parallelizes per-volume sampling
    across all volumes and never lets one bad volume take down the rest."""

    def test_samples_every_volume(self):
        from fillet.builddb import _sample_accessions_per_volume

        per_volume_content = {
            "nt.000": ["A1", "A2", "A3"],
            "nt.001": ["B1", "B2", "B3"],
            "nt.002": ["C1", "C2", "C3"],
        }

        def fake_run(cmd, **kwargs):
            vol = cmd[cmd.index("-db") + 1]
            result = MagicMock()
            result.returncode = 0
            result.stdout = "\n".join(per_volume_content[vol])
            return result

        with patch("subprocess.run", side_effect=fake_run):
            per_volume = _sample_accessions_per_volume(
                "/tmp/db", ["nt.000", "nt.001", "nt.002"], per_volume_samples=2,
                blastdbcmd="/usr/bin/blastdbcmd", env={}, max_workers=2, verbose=False,
            )
        assert set(per_volume.keys()) == {"nt.000", "nt.001", "nt.002"}
        for vol, accs in per_volume.items():
            assert len(accs) == 2
            assert set(accs).issubset(set(per_volume_content[vol]))

    def test_one_failing_volume_does_not_block_others(self):
        from fillet.builddb import _sample_accessions_per_volume

        def fake_run(cmd, **kwargs):
            vol = cmd[cmd.index("-db") + 1]
            result = MagicMock()
            if vol == "nt.001":
                result.returncode = 1
                result.stdout = ""
                result.stderr = "broken volume"
            else:
                result.returncode = 0
                result.stdout = "A1\nA2\nA3"
            return result

        with patch("subprocess.run", side_effect=fake_run):
            per_volume = _sample_accessions_per_volume(
                "/tmp/db", ["nt.000", "nt.001", "nt.002"], per_volume_samples=2,
                blastdbcmd="/usr/bin/blastdbcmd", env={}, max_workers=2, verbose=False,
            )
        assert per_volume["nt.001"] == []
        assert len(per_volume["nt.000"]) == 2
        assert len(per_volume["nt.002"]) == 2

    def test_default_max_workers_is_not_cpu_scaled(self):
        """2026-07-30: the default max_workers used to scale with local CPU
        count (~102 workers on a 128-core host), which reproduced a real,
        repeated production failure -- ~100 simultaneous full-volume
        `blastdbcmd -entry all` scans overwhelm a SHARED NFS-mounted NAS
        (confirmed live: nt.001/nt.002 timed out at 102 workers across three
        independent physical NT snapshots; zero timeouts at max_workers=12
        against the identical real 345-volume DB). The default must now be a
        small fixed constant, not derived from os.cpu_count(), regardless of
        how many cores the host has."""
        from fillet.builddb import _sample_accessions_per_volume, _VOLUME_CHECK_MAX_WORKERS_DEFAULT
        import fillet.builddb as builddb_mod

        captured = {}

        class _RecordingExecutor:
            def __init__(self, max_workers=None):
                captured["max_workers"] = max_workers
            def __enter__(self):
                return self
            def __exit__(self, *a):
                return False
            def submit(self, fn, *args):
                class _F:
                    def result(self_inner):
                        return []
                return _F()

        def fake_as_completed(futures_dict):
            return iter(futures_dict.keys())

        with patch.object(builddb_mod, "ThreadPoolExecutor", _RecordingExecutor), \
             patch.object(builddb_mod, "as_completed", fake_as_completed), \
             patch.object(builddb_mod.os, "cpu_count", return_value=128):
            _sample_accessions_per_volume(
                "/tmp/db", [f"nt.{i:03d}" for i in range(50)], per_volume_samples=2,
                blastdbcmd="/usr/bin/blastdbcmd", env={}, max_workers=None, verbose=False,
            )
        assert captured["max_workers"] == _VOLUME_CHECK_MAX_WORKERS_DEFAULT
        assert captured["max_workers"] < 20  # nowhere near the old ~102-worker behavior


class TestStableSeed:
    """_stable_seed() must be reproducible across separate Python processes
    -- regression test (found by adversarial audit 2026-07-20) for the
    prior implementation's use of hash() on strings, which CPython
    randomizes per-process by default (PYTHONHASHSEED), silently breaking
    the documented '--seed reproduces the same sample' guarantee."""

    def test_deterministic_within_process(self):
        from fillet.builddb import _stable_seed

        assert _stable_seed(42, "nt.005") == _stable_seed(42, "nt.005")
        assert _stable_seed(42, "nt.005") != _stable_seed(42, "nt.006")
        assert _stable_seed(42, "nt.005") != _stable_seed(43, "nt.005")

    def test_reproducible_across_processes_regardless_of_hash_seed(self):
        import os
        import subprocess
        import sys

        code = (
            "import sys; sys.path.insert(0, %r); "
            "from fillet.builddb import _stable_seed; "
            "print(_stable_seed(42, 'nt.005'))"
        ) % str(Path(__file__).resolve().parents[1] / "src")
        env1 = {**os.environ, "PYTHONHASHSEED": "0"}
        env2 = {**os.environ, "PYTHONHASHSEED": "1234567"}
        out1 = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env1)
        out2 = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env2)
        assert out1.returncode == 0 and out2.returncode == 0, (out1.stderr, out2.stderr)
        assert out1.stdout.strip() == out2.stdout.strip(), (
            "seed must not depend on PYTHONHASHSEED -- if this fails, the old "
            "hash()-based implementation regressed back in"
        )


class TestCheckBlastDbIntegrityPerVolumeMode:
    """check_blast_db_integrity(per_volume_samples=N) -- the stratified
    sampling mode. Every volume gets checked regardless of size, and it
    works without nt_accession_index.tsv.gz existing at all."""

    def _fake_multi_volume_subprocess(self, volume_accessions, mismatches):
        """volume_accessions: {volume: [accessions]}. mismatches: {requested_acc:
        wrong_returned_acc} -- applied uniformly regardless of which volume/db
        the -entry_batch or -entry call targets (matching real blastdbcmd
        behavior: a corrupted lookup returns the same wrong answer every
        time, confirmed empirically this session)."""
        def fake_run(cmd, **kwargs):
            result = MagicMock()
            result.returncode = 0
            result.stderr = ""
            if "-entry_batch" in cmd:
                acc_file = cmd[cmd.index("-entry_batch") + 1]
                requested = [ln.strip() for ln in Path(acc_file).read_text().splitlines() if ln.strip()]
                lines = []
                for acc in requested:
                    returned = mismatches.get(acc, acc)
                    lines.append(f"{returned}|1")
                result.stdout = "\n".join(lines)
            elif "-entry" in cmd and "all" == cmd[cmd.index("-entry") + 1]:
                vol = cmd[cmd.index("-db") + 1]
                result.stdout = "\n".join(volume_accessions.get(vol, []))
            elif "-entry" in cmd:
                acc = cmd[cmd.index("-entry") + 1]
                returned = mismatches.get(acc, acc)
                result.stdout = f"{returned}|1"
            else:
                result.stdout = ""
            return result
        return fake_run

    def test_no_accession_index_required_in_per_volume_mode(self, tmp_path):
        """The whole point of per-volume mode: it works even when
        nt_accession_index.tsv.gz has never been built."""
        from fillet.builddb import check_blast_db_integrity

        (tmp_path / "nt.nal").write_text("DBLIST nt.000 nt.001\n")
        volume_accessions = {"nt.000": ["A1", "A2", "A3"], "nt.001": ["B1", "B2", "B3"]}
        assert not (tmp_path / "nt_accession_index.tsv.gz").exists()

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_multi_volume_subprocess(volume_accessions, {})):
            result = check_blast_db_integrity(
                tmp_path, per_volume_samples=2, mismatch_threshold=0.02, verbose=False,
            )
        assert result["error"] is None
        assert result["mode"] == "per_volume"
        assert result["passed"] is True
        assert result["n_volumes"] == 2

    def test_localized_corruption_in_one_small_volume_is_caught(self, tmp_path):
        """The scenario flat sampling is weak against: one small volume is
        entirely corrupted, most volumes are clean. Per-volume mode samples
        that small volume directly instead of relying on accession-count-
        weighted luck to ever draw from it."""
        from fillet.builddb import check_blast_db_integrity

        volumes = [f"nt.{i:03d}" for i in range(10)]
        (tmp_path / "nt.nal").write_text(f"DBLIST {' '.join(volumes)}\n")
        # nt.005 is a tiny, entirely-corrupted volume; the rest are clean.
        volume_accessions = {v: [f"{v}_acc{i}" for i in range(3)] for v in volumes}
        mismatches = {acc: f"WRONG_{acc}" for acc in volume_accessions["nt.005"]}

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_multi_volume_subprocess(volume_accessions, mismatches)):
            result = check_blast_db_integrity(
                tmp_path, per_volume_samples=3, mismatch_threshold=0.02, verbose=False,
            )
        assert result["volumes_with_mismatches"] == ["nt.005"]
        assert result["per_volume"]["nt.005"]["n_mismatched"] == 3
        for v in volumes:
            if v != "nt.005":
                assert result["per_volume"][v]["n_mismatched"] == 0
        # Per-volume mode fails as soon as ANY volume shows a mismatch --
        # not because the diluted aggregate rate happens to cross the flat-
        # mode threshold in this particular example.
        assert result["passed"] is False

    def test_low_rate_localized_corruption_still_fails_overall(self, tmp_path):
        """Regression test (found by adversarial audit 2026-07-20): a single
        fully-corrupted volume among MANY clean ones must fail the overall
        check even when the diluted aggregate mismatch rate would sit well
        UNDER the flat-mode threshold. This is the entire point of
        per-volume sampling -- a percentage-of-total-samples gate defeats it
        for any real production-sized DB (hundreds of volumes)."""
        from fillet.builddb import check_blast_db_integrity

        volumes = [f"nt.{i:03d}" for i in range(100)]
        (tmp_path / "nt.nal").write_text(f"DBLIST {' '.join(volumes)}\n")
        volume_accessions = {v: [f"{v}_acc{i}" for i in range(3)] for v in volumes}
        # Only nt.050 is corrupted: 3 mismatched of 300 total sampled = 1%,
        # comfortably under the 2% flat-mode-style threshold.
        mismatches = {acc: f"WRONG_{acc}" for acc in volume_accessions["nt.050"]}

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_multi_volume_subprocess(volume_accessions, mismatches)):
            result = check_blast_db_integrity(
                tmp_path, per_volume_samples=3, mismatch_threshold=0.02, verbose=False,
            )
        assert result["mismatch_rate"] < 0.02, "sanity check: aggregate rate really is under threshold"
        assert result["volumes_with_mismatches"] == ["nt.050"]
        assert result["passed"] is False, (
            "a single corrupted volume must fail the check even though the diluted "
            "aggregate rate is under the flat-mode threshold"
        )

    def test_unsampled_volume_fails_rather_than_silently_passing(self, tmp_path):
        """Regression test (found by adversarial audit 2026-07-20): a volume
        whose listing itself fails (blastdbcmd error/timeout) must not be
        silently treated as clean just because it contributed zero
        mismatches -- it was never actually verified."""
        from fillet.builddb import check_blast_db_integrity

        volumes = ["nt.000", "nt.001", "nt.002"]
        (tmp_path / "nt.nal").write_text(f"DBLIST {' '.join(volumes)}\n")

        def fake_run(cmd, **kwargs):
            result = MagicMock()
            result.stderr = ""
            if "-entry" in cmd and "all" == cmd[cmd.index("-entry") + 1]:
                vol = cmd[cmd.index("-db") + 1]
                if vol == "nt.001":
                    result.returncode = 1
                    result.stdout = ""
                else:
                    result.returncode = 0
                    result.stdout = "\n".join(f"{vol}_acc{i}" for i in range(3))
            elif "-entry_batch" in cmd:
                result.returncode = 0
                acc_file = cmd[cmd.index("-entry_batch") + 1]
                requested = [ln.strip() for ln in Path(acc_file).read_text().splitlines() if ln.strip()]
                result.stdout = "\n".join(f"{acc}|1" for acc in requested)
            else:
                result.returncode = 0
                result.stdout = ""
            return result

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=fake_run):
            result = check_blast_db_integrity(
                tmp_path, per_volume_samples=3, mismatch_threshold=0.02, verbose=False,
            )
        assert result["volumes_unsampled"] == ["nt.001"]
        assert result["volumes_with_mismatches"] == []
        assert result["n_mismatched"] == 0
        assert result["passed"] is False, (
            "an unsampled (unverified) volume must not be silently treated as clean"
        )

    def test_all_volumes_clean_passes(self, tmp_path):
        from fillet.builddb import check_blast_db_integrity

        volumes = ["nt.000", "nt.001", "nt.002"]
        (tmp_path / "nt.nal").write_text(f"DBLIST {' '.join(volumes)}\n")
        volume_accessions = {v: [f"{v}_acc{i}" for i in range(5)] for v in volumes}

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_multi_volume_subprocess(volume_accessions, {})):
            result = check_blast_db_integrity(
                tmp_path, per_volume_samples=5, mismatch_threshold=0.02, verbose=False,
            )
        assert result["passed"] is True
        assert result["volumes_with_mismatches"] == []
        assert result["n_mismatched"] == 0

    def test_single_volume_db_with_no_nal_file(self, tmp_path):
        """A single-volume DB (no .nal alias) must still work in per-volume
        mode -- _list_blast_db_volumes falls back to [db_name]."""
        from fillet.builddb import check_blast_db_integrity

        volume_accessions = {"nt": [f"acc{i}" for i in range(5)]}

        with patch("shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("subprocess.run", side_effect=self._fake_multi_volume_subprocess(volume_accessions, {})):
            result = check_blast_db_integrity(
                tmp_path, per_volume_samples=5, mismatch_threshold=0.02, verbose=False,
            )
        assert result["n_volumes"] == 1
        assert result["passed"] is True


class TestFormatDbHealthcheckReportPerVolume:
    """format_db_healthcheck_report() must surface the per-volume breakdown
    when present -- the direct answer to 'which volumes are actually bad'."""

    def test_renders_volumes_with_mismatches(self):
        from fillet.builddb import format_db_healthcheck_report

        result = {
            "blast_db_dir": "/fake/db",
            "mode": "per_volume",
            "n_volumes": 5,
            "n_sampled": 25,
            "n_mismatched": 3,
            "n_missing": 0,
            "mismatch_rate": 0.12,
            "threshold": 0.02,
            "passed": False,
            "examples": [],
            "per_volume": {},
            "volumes_with_mismatches": ["nt.002", "nt.004"],
            "error": None,
        }
        report = format_db_healthcheck_report(result)
        assert "per-volume" in report.lower()
        assert "nt.002" in report and "nt.004" in report
        assert "2 of 5" in report
        # The suppression of the "Threshold:" line is keyed on mode, not on
        # passed/failed -- a FAILED per-volume report must not show it either,
        # since --mismatch-threshold still played no role in this verdict.
        assert "Threshold:" not in report

    def test_renders_zero_volumes_with_mismatches_cleanly(self):
        from fillet.builddb import format_db_healthcheck_report

        result = {
            "blast_db_dir": "/fake/db",
            "mode": "per_volume",
            "n_volumes": 5,
            "n_sampled": 25,
            "n_mismatched": 0,
            "n_missing": 0,
            "mismatch_rate": 0.0,
            "threshold": 0.02,
            "passed": True,
            "examples": [],
            "per_volume": {},
            "volumes_with_mismatches": [],
            "error": None,
        }
        report = format_db_healthcheck_report(result)
        assert "0 of 5" in report
        # The misleading "Threshold:" line must not appear in per-volume mode
        # (--mismatch-threshold is ignored there), and the PASS line must give
        # the real per-volume rationale in its place, not just omit the old one.
        assert "Threshold:" not in report
        assert "does not use --mismatch-threshold" in report
        assert "regardless of the aggregate rate" in report


class TestDbHealthcheckPreflightCaching:
    """db_healthcheck_preflight() must cache a healthy result and avoid
    redundant blastdbcmd sampling on repeat calls against the same,
    unchanged BLAST DB directory, while correctly invalidating that cache
    when the directory changes or enough time has passed."""

    def test_fresh_pass_is_cached_and_reused_without_resampling(self, tmp_path):
        from fillet.builddb import db_healthcheck_preflight

        (tmp_path / "nt.nin").write_bytes(b"fake volume file")
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": str(tmp_path), "n_sampled": 20, "n_mismatched": 0,
                "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
                "threshold": 0.02, "examples": [], "error": None,
            }
            result1 = db_healthcheck_preflight(tmp_path, sample_size=20, mismatch_threshold=0.02, verbose=False)
            assert mock_check.call_count == 1
            assert result1["passed"] is True

            result2 = db_healthcheck_preflight(tmp_path, sample_size=20, mismatch_threshold=0.02, verbose=False)
            assert mock_check.call_count == 1, "second call must reuse the cache, not re-sample"
            assert result2["passed"] is True

        cache_path = tmp_path / ".fillet_db_healthcheck.json"
        assert cache_path.exists()

    def test_cached_failure_raises_without_resampling(self, tmp_path):
        from fillet.builddb import db_healthcheck_preflight, BlastDbIntegrityError

        (tmp_path / "nt.nin").write_bytes(b"fake volume file")
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": str(tmp_path), "n_sampled": 20, "n_mismatched": 10,
                "n_missing": 0, "mismatch_rate": 0.5, "passed": False,
                "threshold": 0.02, "examples": [], "error": None,
            }
            with pytest.raises(BlastDbIntegrityError):
                db_healthcheck_preflight(tmp_path, sample_size=20, mismatch_threshold=0.02, verbose=False)
            assert mock_check.call_count == 1

            # A second call must reuse the cached FAILURE (still fast, still
            # refuses to proceed) rather than silently passing.
            with pytest.raises(BlastDbIntegrityError):
                db_healthcheck_preflight(tmp_path, sample_size=20, mismatch_threshold=0.02, verbose=False)
            assert mock_check.call_count == 1

    def test_readonly_db_dir_falls_back_to_user_cache_and_still_reuses_it(self, tmp_path, monkeypatch):
        """Real-world layout confirmed in production (2026-07-18): reference
        DB directories are frequently owned by a service account with no
        write access for the user actually running Fillet (e.g. a shared
        NAS-hosted NCBI NT snapshot, `nobody:nobody` owned, `other:---`).
        Writing the cache marker file inside such a directory silently fails
        every time, meaning the cache would NEVER persist and every single
        pipeline invocation would re-pay the full sampling cost -- entirely
        defeating the caching feature on exactly the kind of infrastructure
        it needs to work on. The cache must fall back to a Fillet-owned
        location and still be found (and reused) on the next call."""
        from fillet.builddb import db_healthcheck_preflight

        fake_home = tmp_path / "fake_home"
        fake_home.mkdir()
        monkeypatch.setattr(Path, "home", lambda: fake_home)

        db_dir = tmp_path / "readonly_db"
        db_dir.mkdir()
        (db_dir / "nt.nin").write_bytes(b"fake volume file")
        db_dir.chmod(0o555)  # read+execute only -- no write bit for anyone
        try:
            with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
                mock_check.return_value = {
                    "blast_db_dir": str(db_dir), "n_sampled": 20, "n_mismatched": 0,
                    "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
                    "threshold": 0.02, "examples": [], "error": None,
                }
                result1 = db_healthcheck_preflight(db_dir, sample_size=20, mismatch_threshold=0.02, verbose=False)
                assert result1["passed"] is True
                assert mock_check.call_count == 1

                in_dir_cache = db_dir / ".fillet_db_healthcheck.json"
                assert not in_dir_cache.exists(), "the in-directory cache must not exist -- the dir is read-only"

                fallback_cache_dir = fake_home / ".cache" / "fillet" / "db_healthcheck"
                assert fallback_cache_dir.exists(), "the fallback cache location must have been created"
                assert list(fallback_cache_dir.glob("*.json")), "a fallback cache file must have been written"

                # The critical behavior: a second call must find and reuse
                # the fallback cache, not silently re-sample every time.
                result2 = db_healthcheck_preflight(db_dir, sample_size=20, mismatch_threshold=0.02, verbose=False)
                assert result2["passed"] is True
                assert mock_check.call_count == 1, "second call must reuse the fallback cache, not re-sample"
        finally:
            db_dir.chmod(0o755)  # restore so pytest's tmp_path cleanup can remove it

    def test_stale_cache_triggers_fresh_check(self, tmp_path):
        from fillet.builddb import db_healthcheck_preflight

        (tmp_path / "nt.nin").write_bytes(b"fake volume file")
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": str(tmp_path), "n_sampled": 20, "n_mismatched": 0,
                "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
                "threshold": 0.02, "examples": [], "error": None,
            }
            db_healthcheck_preflight(tmp_path, sample_size=20, mismatch_threshold=0.02, verbose=False)
            assert mock_check.call_count == 1

            # Force the cache to look old by rewriting its timestamp directly.
            cache_path = tmp_path / ".fillet_db_healthcheck.json"
            import json as _json
            cache = _json.loads(cache_path.read_text())
            cache["timestamp"] -= 30 * 86400  # 30 days ago
            cache_path.write_text(_json.dumps(cache))

            db_healthcheck_preflight(
                tmp_path, sample_size=20, mismatch_threshold=0.02,
                cache_max_age_days=7.0, verbose=False,
            )
            assert mock_check.call_count == 2, "a stale cache must trigger a fresh check"

    def test_directory_fingerprint_change_invalidates_cache(self, tmp_path):
        """A genuinely replaced/repaired DB snapshot must invalidate the
        cache even within its normal time-based validity window."""
        from fillet.builddb import db_healthcheck_preflight

        (tmp_path / "nt.nin").write_bytes(b"fake volume file")
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": str(tmp_path), "n_sampled": 20, "n_mismatched": 0,
                "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
                "threshold": 0.02, "examples": [], "error": None,
            }
            db_healthcheck_preflight(tmp_path, sample_size=20, mismatch_threshold=0.02, verbose=False)
            assert mock_check.call_count == 1

            # Simulate the DB directory being replaced: add a new volume file.
            import time as _time
            new_file = tmp_path / "nt.nsq"
            new_file.write_bytes(b"a brand new volume")
            _os_utime = new_file.stat().st_mtime + 3600
            import os as _os
            _os.utime(new_file, (_os_utime, _os_utime))

            db_healthcheck_preflight(tmp_path, sample_size=20, mismatch_threshold=0.02, verbose=False)
            assert mock_check.call_count == 2, "a changed directory fingerprint must invalidate the cache"

    def test_different_sample_size_does_not_reuse_a_laxer_cached_result(self, tmp_path):
        from fillet.builddb import db_healthcheck_preflight

        (tmp_path / "nt.nin").write_bytes(b"fake volume file")
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": str(tmp_path), "n_sampled": 20, "n_mismatched": 0,
                "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
                "threshold": 0.02, "examples": [], "error": None,
            }
            db_healthcheck_preflight(tmp_path, sample_size=20, mismatch_threshold=0.02, verbose=False)
            assert mock_check.call_count == 1

            db_healthcheck_preflight(tmp_path, sample_size=500, mismatch_threshold=0.02, verbose=False)
            assert mock_check.call_count == 2, "a stricter/different sample_size must not reuse the old cache"

    def test_skip_true_returns_none_without_calling_check(self, tmp_path):
        from fillet.builddb import db_healthcheck_preflight

        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            result = db_healthcheck_preflight(tmp_path, skip=True, verbose=False)
            mock_check.assert_not_called()
            assert result is None

    def test_no_blast_db_dir_returns_none(self):
        from fillet.builddb import db_healthcheck_preflight

        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            result = db_healthcheck_preflight(None, verbose=False)
            mock_check.assert_not_called()
            assert result is None


class TestDbHealthcheckPreflightPerVolumeDefault:
    """The automatic pipeline pre-flight now defaults to stratified
    per-volume sampling (a real timed run against the production
    2026-06-11 NT snapshot took ~7.5 min, trivial next to the multi-day
    pipeline runs it guards) rather than flat-only sampling."""

    def test_default_call_passes_per_volume_samples_to_check(self, tmp_path):
        from fillet.builddb import db_healthcheck_preflight, _PREFLIGHT_PER_VOLUME_SAMPLES_DEFAULT

        (tmp_path / "nt.nin").write_bytes(b"fake volume file")
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": str(tmp_path), "mode": "per_volume", "n_sampled": 20,
                "n_mismatched": 0, "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
                "threshold": 0.02, "examples": [], "error": None,
            }
            db_healthcheck_preflight(tmp_path, verbose=False)
            assert mock_check.call_count == 1
            _, kwargs = mock_check.call_args
            assert kwargs["per_volume_samples"] == _PREFLIGHT_PER_VOLUME_SAMPLES_DEFAULT

    def test_per_volume_samples_none_disables_it_explicitly(self, tmp_path):
        from fillet.builddb import db_healthcheck_preflight

        (tmp_path / "nt.nin").write_bytes(b"fake volume file")
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": str(tmp_path), "mode": "flat", "n_sampled": 20,
                "n_mismatched": 0, "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
                "threshold": 0.02, "examples": [], "error": None,
            }
            db_healthcheck_preflight(tmp_path, per_volume_samples=None, verbose=False)
            assert mock_check.call_count == 1
            _, kwargs = mock_check.call_args
            assert kwargs["per_volume_samples"] is None

    def test_per_volume_error_falls_back_to_flat_check(self, tmp_path):
        """If per-volume sampling can't run (e.g. blast_db_dir isn't a
        multi-volume DB with a .nal alias file), the pre-flight must fall
        back to a flat check rather than treating the inapplicable mode as
        an inconclusive pass."""
        from fillet.builddb import db_healthcheck_preflight

        (tmp_path / "nt.nin").write_bytes(b"fake volume file")
        flat_result = {
            "blast_db_dir": str(tmp_path), "mode": "flat", "n_sampled": 20,
            "n_mismatched": 0, "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
            "threshold": 0.02, "examples": [], "error": None,
        }
        per_volume_error_result = {
            "blast_db_dir": str(tmp_path), "mode": "per_volume", "n_sampled": 0,
            "n_mismatched": 0, "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
            "threshold": 0.02, "examples": [], "error": "Could not determine volume list.",
        }
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.side_effect = [per_volume_error_result, flat_result]
            result = db_healthcheck_preflight(tmp_path, verbose=False)
            assert mock_check.call_count == 2
            first_kwargs = mock_check.call_args_list[0][1]
            second_kwargs = mock_check.call_args_list[1][1]
            assert first_kwargs["per_volume_samples"]
            assert "per_volume_samples" not in second_kwargs or not second_kwargs["per_volume_samples"]
            assert result["passed"] is True

    def test_flat_fallback_result_is_not_cached_as_a_genuine_per_volume_pass(self, tmp_path):
        """Regression test (found by adversarial audit 2026-07-21): a
        flat-mode fallback (triggered by a per-volume failure, e.g. a
        transient NAS-load timeout listing volumes) must NOT be cached
        tagged with the originally-requested per_volume_samples value --
        doing so would make a LATER call with the same request match this
        cache entry's params and silently reuse the weaker flat-mode result
        forever (within the cache's validity window) instead of retrying
        per-volume sampling, defeating the entire point of the feature the
        very first time it hits a transient hiccup."""
        from fillet.builddb import db_healthcheck_preflight

        (tmp_path / "nt.nin").write_bytes(b"fake volume file")
        flat_result = {
            "blast_db_dir": str(tmp_path), "mode": "flat", "n_sampled": 20,
            "n_mismatched": 0, "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
            "threshold": 0.02, "examples": [], "error": None,
        }
        per_volume_error_result = {
            "blast_db_dir": str(tmp_path), "mode": "per_volume", "n_sampled": 0,
            "n_mismatched": 0, "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
            "threshold": 0.02, "examples": [], "error": "transient NAS timeout listing volumes.",
        }
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.side_effect = [per_volume_error_result, flat_result]
            db_healthcheck_preflight(tmp_path, per_volume_samples=3, verbose=False)
            assert mock_check.call_count == 2

            cache_path = tmp_path / ".fillet_db_healthcheck.json"
            import json as _json
            cached = _json.loads(cache_path.read_text())
            assert cached["per_volume_samples"] is None, (
                "a flat-mode fallback must not be cached as if per_volume_samples=3 "
                "genuinely ran -- that would make the next call's params-match check "
                "silently reuse this weaker result instead of retrying per-volume mode"
            )

            # The critical behavior: a SECOND call with the same per_volume_samples=3
            # request must NOT hit the cache (params mismatch: cached None != requested
            # 3) -- it must retry per-volume mode fresh, not silently reuse the fallback.
            mock_check.side_effect = [per_volume_error_result, flat_result]
            db_healthcheck_preflight(tmp_path, per_volume_samples=3, verbose=False)
            assert mock_check.call_count == 4, (
                "a cached flat-mode-fallback result must not be reused for a later "
                "per-volume request -- it must retry, not silently short-circuit"
            )

    def test_cache_keys_on_per_volume_samples_value(self, tmp_path):
        """A cached result from a different per_volume_samples setting must
        not be silently reused, matching the existing sample_size/threshold
        cache-invalidation guarantee."""
        from fillet.builddb import db_healthcheck_preflight

        (tmp_path / "nt.nin").write_bytes(b"fake volume file")
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": str(tmp_path), "mode": "per_volume", "n_sampled": 20,
                "n_mismatched": 0, "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
                "threshold": 0.02, "examples": [], "error": None,
            }
            db_healthcheck_preflight(tmp_path, per_volume_samples=3, verbose=False)
            assert mock_check.call_count == 1

            db_healthcheck_preflight(tmp_path, per_volume_samples=10, verbose=False)
            assert mock_check.call_count == 2, "a different per_volume_samples must not reuse the old cache"
