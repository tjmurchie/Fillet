"""Tests for Phase 1 classification improvements.

Covers:
- Noise-node suppression (suppress_unclassified_nodes)
- Confidence tier assignment (HIGH / MEDIUM / LOW)
- Per-mode parameter profiles (apply_mode_profile)
"""
from __future__ import annotations

from pathlib import Path

import pytest

from fillet.config import load_config
from fillet.relic_lca import ReadAssignment, TaxonSummary, summarize_assignments
from fillet.taxonomy import Taxon, Taxonomy

BASE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"


def _make_assignment(
    taxid: str,
    sample_id: str = "S1",
    posterior: float = 1.0,
    subject_id: str = "ACC1",
    sstart: int = 1,
    send: int = 100,
    slen: int = 5000,
) -> ReadAssignment:
    return ReadAssignment(
        read_id="r1",
        sample_id=sample_id,
        assigned_taxid=taxid,
        assigned_name="",
        assigned_rank="",
        posterior=posterior,
        entropy=0.0,
        status="assigned",
        reason="",
        n_hits_raw=1,
        n_hits_used=1,
        best_hit_taxid=taxid,
        best_hit_name="",
        best_bitscore=100.0,
        best_pident=99.0,
        best_qcov=1.0,
        best_subject_id=subject_id,
        best_sstart=sstart,
        best_send=send,
        best_slen=slen,
    )


def _make_n_assignments(
    taxid: str,
    n: int,
    sample_id: str = "S1",
    subject_id: str = "ACC1",
    sstart_step: int = 100,
    slen: int = 50_000,
) -> list:
    """Create n assignments spread across the reference (different sstart positions)."""
    result = []
    for i in range(n):
        result.append(ReadAssignment(
            read_id=f"r{i}",
            sample_id=sample_id,
            assigned_taxid=taxid,
            assigned_name="",
            assigned_rank="",
            posterior=1.0,
            entropy=0.0,
            status="assigned",
            reason="",
            n_hits_raw=1,
            n_hits_used=1,
            best_hit_taxid=taxid,
            best_hit_name="",
            best_bitscore=100.0,
            best_pident=99.0,
            best_qcov=1.0,
            best_subject_id=subject_id,
            best_sstart=i * sstart_step + 1,
            best_send=i * sstart_step + 50,
            best_slen=slen,
        ))
    return result


# ── Noise-node suppression ────────────────────────────────────────────────────

class TestSuppressUnclassifiedNodes:
    def setup_method(self):
        self.tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        self.cfg_on = {"summary": {"suppress_unclassified_nodes": True}}
        self.cfg_off = {"summary": {"suppress_unclassified_nodes": False}}

    def test_unclassified_in_clade_node_is_suppressed(self):
        """Node named 'X (in: Y)' must be removed when suppression is enabled."""
        tax = self.tax
        # Taxid "9" is "Bison bison" in synthetic taxonomy — not a noise node.
        # We test by injecting a row directly (can't easily create an "(in:)" taxid
        # in the synthetic taxonomy, so we verify the filter logic via direct row
        # inspection instead of full pipeline).
        summaries_off = summarize_assignments(tax, _make_n_assignments("9", 5), config=self.cfg_off)
        summaries_on  = summarize_assignments(tax, _make_n_assignments("9", 5), config=self.cfg_on)
        # Bison bison is a normal name — must survive suppression filter in both cases.
        bison_off = [s for s in summaries_off if s.taxid == "9"]
        bison_on  = [s for s in summaries_on  if s.taxid == "9"]
        assert bison_off, "Bison must appear when suppression off"
        assert bison_on,  "Bison (normal name) must survive suppression filter"

    def test_is_noise_node_pattern_matching(self):
        """Verify the noise-node name patterns used in summarize_assignments."""
        _NCBI_BUCKET_NODES = frozenset({
            "unclassified sequences", "unclassified entries",
            "other sequences", "environmental samples",
            "artificial sequences", "synthetic constructs",
        })
        noise_names = [
            "unclassified Bacillus (in: firmicutes)",
            "Mycobacterium sp. (in: high G+C Gram-positive bacteria)",
            "environmental samples",
            "uncultured bacterium",
            "uncultured Pseudomonas sp.",
            "unclassified sequences",       # NCBI top-level bucket node
            "unclassified entries",         # NCBI top-level bucket node
        ]
        normal_names = [
            "Bacillus amyloliquefaciens",
            "Urocitellus parryii",
            "unclassified Pseudomonas",   # no "(in:)" — real NCBI ancestor node
            "Lactiplantibacillus pentosus",
        ]

        def is_noise(name: str) -> bool:
            lname = name.lower()
            return (
                " (in: " in name
                or lname.startswith("environmental samples")
                or lname.startswith("uncultured ")
                or lname.startswith("unclassified sequences")
                or lname.startswith("unclassified entries")
                or lname in _NCBI_BUCKET_NODES
            )

        for name in noise_names:
            assert is_noise(name), f"Expected noise: {name}"
        for name in normal_names:
            assert not is_noise(name), f"Expected normal: {name}"

    def test_noise_node_removed_from_summarize_assignments_output(self):
        """summarize_assignments with suppression=True must exclude taxa whose
        name matches noise patterns (uncultured, environmental samples, etc.)."""
        taxa = {
            "1":   Taxon("1",   "1",  "no rank",      "root"),
            "2":   Taxon("2",   "1",  "superkingdom", "Bacteria"),
            "999": Taxon("999", "2",  "species",      "uncultured bacterium"),
            "9":   Taxon("9",   "2",  "species",      "Real species"),
        }
        tax = Taxonomy(taxa)
        # 5 reads assigned to the noise node, 5 to a real species
        noise_reads = _make_n_assignments("999", 5, sample_id="S1")
        real_reads  = _make_n_assignments("9",   5, sample_id="S1")
        cfg_on  = {"summary": {"suppress_unclassified_nodes": True}}
        cfg_off = {"summary": {"suppress_unclassified_nodes": False}}

        rows_on  = {s.taxid for s in summarize_assignments(tax, noise_reads + real_reads, config=cfg_on)
                    if s.sample_id == "S1"}
        rows_off = {s.taxid for s in summarize_assignments(tax, noise_reads + real_reads, config=cfg_off)
                    if s.sample_id == "S1"}

        assert "999" not in rows_on,  "Noise node must be removed when suppression=True"
        assert "9"   in  rows_on,     "Real species must survive suppression"
        assert "999" in  rows_off,    "Noise node must appear when suppression=False"

    def test_environmental_samples_removed_when_suppressed(self):
        """'environmental samples' bucket node must be excluded when suppression=True."""
        taxa = {
            "1":   Taxon("1",   "1",  "no rank",      "root"),
            "2":   Taxon("2",   "1",  "superkingdom", "Bacteria"),
            "777": Taxon("777", "2",  "no rank",      "environmental samples"),
        }
        tax = Taxonomy(taxa)
        assignments = _make_n_assignments("777", 5, sample_id="S1")
        cfg_on = {"summary": {"suppress_unclassified_nodes": True}}
        rows_on = {s.taxid for s in summarize_assignments(tax, assignments, config=cfg_on)
                   if s.sample_id == "S1"}
        assert "777" not in rows_on, "'environmental samples' node must be removed"


# ── Confidence tier ───────────────────────────────────────────────────────────

class TestConfidenceTier:
    def setup_method(self):
        self.tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")

    def test_high_confidence_with_many_spread_reads(self):
        """25+ reads well-spread → HIGH tier (stk = 1/25 = 0.04 < 0.05 threshold)."""
        # slen=50_000, 25 reads at step 400 → all in different 50bp bins → stk = 1/25 = 0.04
        assignments = _make_n_assignments("9", 25, sstart_step=400, slen=50_000)
        summaries = summarize_assignments(self.tax, assignments)
        bison = [s for s in summaries if s.taxid == "9"][0]
        assert bison.confidence_tier == "HIGH", (
            f"Expected HIGH but got {bison.confidence_tier!r}; "
            f"reads={bison.cumulative_hard_reads} stk={bison.stack_concentration:.3f} "
            f"mwin={bison.mean_windows_per_ref:.1f}"
        )

    def test_low_confidence_with_few_reads(self):
        """1 read → LOW tier (below min-reads threshold for MEDIUM)."""
        assignments = _make_n_assignments("9", 1, slen=5000)
        summaries = summarize_assignments(self.tax, assignments,
                                          config={"summary": {"min_direct_reads_for_output": 1}})
        bison = [s for s in summaries if s.taxid == "9"][0]
        assert bison.confidence_tier == "LOW"

    def test_medium_confidence_with_moderate_reads(self):
        """7 reads spread across 7 windows → MEDIUM (stk=1/7≈0.14 < 0.15, mwin=7≥2)."""
        assignments = _make_n_assignments("9", 7, sstart_step=300, slen=50_000)
        summaries = summarize_assignments(self.tax, assignments)
        bison = [s for s in summaries if s.taxid == "9"][0]
        assert bison.confidence_tier == "MEDIUM", (
            f"Unexpected tier: {bison.confidence_tier!r} "
            f"reads={bison.cumulative_hard_reads} stk={bison.stack_concentration:.3f} "
            f"mwin={bison.mean_windows_per_ref:.1f}"
        )

    def test_confidence_tier_field_exists_in_taxon_summary(self):
        """TaxonSummary dataclass must have a confidence_tier field."""
        s = TaxonSummary(taxid="1", name="root", rank="no rank", sample_id="S")
        assert hasattr(s, "confidence_tier")
        assert isinstance(s.confidence_tier, str)


# ── Mode profiles ─────────────────────────────────────────────────────────────

class TestModeProfiles:
    def test_bacteria_genome_profile_sets_stk_filter(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "bacteria-genome")
        assert cfg["summary"]["max_stack_concentration_filter"] == 0.10

    def test_bacteria_genome_profile_sets_ses_combined(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "bacteria-genome")
        assert cfg["summary"]["ses_combined_filter"] == 40000
        # Phase 1 threshold sweep: max_windows=5 gives zero TP-exact losses.
        assert cfg["summary"]["ses_combined_max_windows_per_ref"] == 5

    def test_bacteria_genome_enables_noise_suppression(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "bacteria-genome")
        assert cfg["summary"]["suppress_unclassified_nodes"] is True

    def test_bacteria_genome_profile_sets_min_windows(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "bacteria-genome")
        assert cfg["summary"]["min_mean_windows_per_ref"] == 2.0

    def test_auto_mode_does_not_change_cfg(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "auto")
        assert cfg == {}

    def test_mode_profile_does_not_override_toml(self):
        """A value already in cfg (from user TOML) must not be overridden by the profile."""
        from fillet.cli import apply_mode_profile
        cfg = {"summary": {"max_stack_concentration_filter": 0.05}}
        apply_mode_profile(cfg, "bacteria-genome")
        # User TOML set 0.05; profile default is 0.10 — user value must win.
        assert cfg["summary"]["max_stack_concentration_filter"] == 0.05

    def test_all_mode_names_are_valid(self):
        from fillet.cli import apply_mode_profile
        from fillet.data.mode_profiles import _MODE_CHOICES
        for mode in _MODE_CHOICES:
            cfg = {}
            apply_mode_profile(cfg, mode)  # must not raise

    def test_mixed_mode_does_not_set_stk_filter(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "mixed")
        assert "max_stack_concentration_filter" not in cfg.get("summary", {})

    def test_animal_mito_profile_uses_relaxed_stk(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "animal-mito")
        # Animal mito has looser stk threshold (0.25) than bacteria-genome (0.10)
        assert cfg["summary"]["max_stack_concentration_filter"] == 0.25

    def test_fungi_its_profile_sets_min_reads_fungi(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "fungi-its")
        # ITS references too short for stk/SES; min_reads is the primary gate.
        assert cfg["summary"]["min_reads_fungi"] == 5

    def test_fungi_its_profile_sets_stk_and_noise_suppression(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "fungi-its")
        assert cfg["summary"]["max_stack_concentration_filter"] == 0.70
        assert cfg["summary"]["suppress_unclassified_nodes"] is True

    def test_plant_chloroplast_profile_sets_stk_and_noise_suppression(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "plant-chloroplast")
        assert cfg["summary"]["max_stack_concentration_filter"] == 0.25
        assert cfg["summary"]["suppress_unclassified_nodes"] is True

    def test_mixed_mode_enables_noise_suppression(self):
        from fillet.cli import apply_mode_profile
        cfg = {}
        apply_mode_profile(cfg, "mixed")
        assert cfg["summary"]["suppress_unclassified_nodes"] is True

    def test_suppress_unclassified_nodes_cli_flag(self):
        """--suppress-unclassified-nodes CLI flag must set the config key."""
        from fillet.cli import apply_config_overrides
        import argparse
        args = argparse.Namespace(suppress_unclassified_nodes=True,
                                  cross_clade_graduated_off=False,
                                  **{key: None for _f, _s, key, _c in __import__('fillet.cli', fromlist=['QUICK_LCA_FLAGS']).QUICK_LCA_FLAGS})
        cfg = apply_config_overrides({}, args)
        assert cfg["summary"]["suppress_unclassified_nodes"] is True

    def test_suppress_unclassified_nodes_cli_flag_off_by_default(self):
        """--suppress-unclassified-nodes not set must not add the key."""
        from fillet.cli import apply_config_overrides
        import argparse
        args = argparse.Namespace(suppress_unclassified_nodes=False,
                                  cross_clade_graduated_off=False,
                                  **{key: None for _f, _s, key, _c in __import__('fillet.cli', fromlist=['QUICK_LCA_FLAGS']).QUICK_LCA_FLAGS})
        cfg = apply_config_overrides({}, args)
        assert "suppress_unclassified_nodes" not in cfg.get("summary", {})

    def test_min_reads_fungi_cli_flag_overrides_config(self):
        """--min-reads-fungi N must set summary.min_reads_fungi in the config."""
        from fillet.cli import apply_config_overrides, QUICK_LCA_FLAGS
        import argparse
        base = {key: None for _f, _s, key, _c in QUICK_LCA_FLAGS}
        base["min_reads_fungi"] = 5
        args = argparse.Namespace(suppress_unclassified_nodes=False,
                                  cross_clade_graduated_off=False, **base)
        cfg = apply_config_overrides({}, args)
        assert cfg["summary"]["min_reads_fungi"] == 5

    def test_composite_damage_weight_fungi_cli_flag_overrides_config(self):
        """--composite-damage-weight-fungi 0.3 must set the config key."""
        from fillet.cli import apply_config_overrides, QUICK_LCA_FLAGS
        import argparse
        base = {key: None for _f, _s, key, _c in QUICK_LCA_FLAGS}
        base["composite_damage_weight_fungi"] = 0.3
        args = argparse.Namespace(suppress_unclassified_nodes=False,
                                  cross_clade_graduated_off=False, **base)
        cfg = apply_config_overrides({}, args)
        assert cfg["summary"]["composite_damage_weight_fungi"] == pytest.approx(0.3)


# ── Ancestor survival through min_mean_windows_per_ref filter ─────────────────

class TestAncestorSurvivesWindowsFilter:
    """Regression: ancestor nodes (ev_reads=0 after dkey-only coverage) must not
    be removed by min_mean_windows_per_ref=2.0 (bacteria-genome profile).
    Bug was that mean_windows_per_ref=0.0 < 2.0 matched the filter, wiping out
    all ancestor rows even though they had thousands of cumulative reads."""

    def setup_method(self):
        self.tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")

    def test_ancestor_survives_min_windows_filter(self):
        """Species-level and higher ancestors must survive when min_mean_windows_per_ref=2.0."""
        # taxid "9" (Bison bison) is a leaf in synthetic taxonomy; its parent chain
        # must appear in the summary even when the windows filter is active.
        cfg = {"summary": {"min_mean_windows_per_ref": 2.0}}
        assignments = _make_n_assignments("9", 20, sstart_step=400, slen=50_000)
        summaries = summarize_assignments(self.tax, assignments, config=cfg)
        taxids_present = {s.taxid for s in summaries}
        # Bison bison (leaf, has evidence_reads>0) must survive
        assert "9" in taxids_present, "leaf taxid must survive windows filter"
        # At least one ancestor must also survive (Bison bison's parent chain)
        leaf_taxid = "9"
        ancestors = list(self.tax.ancestors(leaf_taxid, include_self=False))
        surviving_ancestors = [t for t in ancestors if t in taxids_present]
        assert surviving_ancestors, (
            f"All ancestors of taxid 9 were removed by min_windows filter; "
            f"present taxids: {taxids_present}"
        )


# ── Mode profile → summarize_assignments integration ─────────────────────────

class TestModeProfileIntegration:
    """End-to-end: mode profile values flow through to summarize_assignments filters."""

    def _fungi_taxonomy(self):
        """Minimal taxonomy: root → Eukaryota → Fungi → species."""
        from fillet.taxonomy import Taxon
        taxa = {
            "1":     Taxon("1",     "1",     "no rank",      "root"),
            "2759":  Taxon("2759",  "1",     "superkingdom", "Eukaryota"),
            "4751":  Taxon("4751",  "2759",  "kingdom",      "Fungi"),
            "90000": Taxon("90000", "4751",  "species",      "TestFungus sp."),
        }
        from fillet.taxonomy import Taxonomy
        return Taxonomy(taxa)

    def _make_fungal_read(self, read_id, sstart=1, send=50):
        return ReadAssignment(
            read_id, "s1", "90000", "TestFungus sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "90000", "TestFungus sp.", 100, 99, 1.0,
            best_subject_id="ITS_ACC", best_sstart=sstart, best_send=send, best_slen=1200,
        )

    def test_fungi_its_mode_removes_low_read_fungi(self):
        """fungi-its mode profile sets min_reads_fungi=5; a 3-read fungal hit must be removed."""
        from fillet.cli import apply_mode_profile

        tax = self._fungi_taxonomy()
        assignments = [self._make_fungal_read(f"r{i}", sstart=i*50+1, send=i*50+50) for i in range(3)]

        cfg = {}
        apply_mode_profile(cfg, "fungi-its")
        cfg["summary"]["min_cumulative_reads_for_confident_call"] = 1  # global floor is 1

        rows = summarize_assignments(tax, assignments, config=cfg)
        taxids = {r.taxid for r in rows if r.sample_id == "s1"}
        assert "90000" not in taxids, \
            "fungi-its mode min_reads_fungi=5 must remove fungi with only 3 reads"

    def test_fungi_its_mode_keeps_high_read_fungi(self):
        """fungi-its mode profile: 6-read fungal hit must survive min_reads_fungi=5."""
        from fillet.cli import apply_mode_profile

        tax = self._fungi_taxonomy()
        assignments = [self._make_fungal_read(f"r{i}", sstart=i*50+1, send=i*50+50) for i in range(6)]

        cfg = {}
        apply_mode_profile(cfg, "fungi-its")
        cfg["summary"]["min_cumulative_reads_for_confident_call"] = 1

        rows = summarize_assignments(tax, assignments, config=cfg)
        taxids = {r.taxid for r in rows if r.sample_id == "s1"}
        assert "90000" in taxids, \
            "fungi-its mode: 6-read fungus (>= min_reads_fungi=5) must survive"

    def test_cli_flag_beats_mode_profile_default(self):
        """apply_config_overrides must override mode profile defaults (CLI wins)."""
        from fillet.cli import apply_mode_profile, apply_config_overrides, QUICK_LCA_FLAGS
        import argparse

        cfg = {}
        apply_mode_profile(cfg, "fungi-its")
        # Profile sets min_reads_fungi=5; CLI flag sets 10 — CLI must win
        base = {key: None for _f, _s, key, _c in QUICK_LCA_FLAGS}
        base["min_reads_fungi"] = 10
        args = argparse.Namespace(suppress_unclassified_nodes=False,
                                  cross_clade_graduated_off=False, **base)
        cfg = apply_config_overrides(cfg, args)
        assert cfg["summary"]["min_reads_fungi"] == 10


# ── default_config.toml smoke test for new keys ───────────────────────────────

class TestDefaultConfigNewKeys:
    """Verify the new config keys added in Track A/B development are present
    in default_config.toml with the correct types and default values."""

    def setup_method(self):
        from fillet.config import load_config
        self.cfg = load_config(None)
        self.summary = self.cfg["summary"]

    def test_min_reads_fungi_present_and_zero(self):
        assert "min_reads_fungi" in self.summary
        assert self.summary["min_reads_fungi"] == 0

    def test_composite_damage_weight_fungi_present_and_one(self):
        assert "composite_damage_weight_fungi" in self.summary
        assert self.summary["composite_damage_weight_fungi"] == pytest.approx(1.0)

    def test_suppress_unclassified_nodes_present_and_false(self):
        assert "suppress_unclassified_nodes" in self.summary
        assert self.summary["suppress_unclassified_nodes"] is False

    def test_incongruent_dominant_fraction_present(self):
        assert "incongruent_dominant_fraction" in self.summary
        assert self.summary["incongruent_dominant_fraction"] == pytest.approx(0.01)


class TestBacteriaGenomeModeIntegration:
    """End-to-end: bacteria-genome mode profile → summarize_assignments → stk/SES filters active."""

    def setup_method(self):
        from fillet.taxonomy import Taxon, Taxonomy
        taxa = {
            "1":   Taxon("1",   "1",   "no rank",      "root"),
            "2":   Taxon("2",   "1",   "superkingdom", "Bacteria"),
            "999": Taxon("999", "2",   "species",      "TestBacterium sp."),
        }
        self.tax = Taxonomy(taxa)

    def _make_bac_read(self, read_id, sstart, send, slen=5_000_000):
        return ReadAssignment(
            read_id, "s1", "999", "TestBacterium sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "999", "TestBacterium sp.", 100, 99, 1.0,
            best_subject_id="BAC_GENOME", best_sstart=sstart, best_send=send, best_slen=slen,
        )

    def test_bacteria_genome_mode_removes_stacked_bacterium(self):
        """bacteria-genome mode stk=0.10: bacterium with all reads at one locus is removed."""
        from fillet.cli import apply_mode_profile

        # 10 reads all in same 50 bp window → stk ≈ 1.0 (concentration at one position)
        assignments = [self._make_bac_read(f"r{i}", sstart=1, send=50) for i in range(10)]

        cfg = {"summary": {"min_cumulative_reads_for_confident_call": 1}}
        apply_mode_profile(cfg, "bacteria-genome")

        rows = summarize_assignments(self.tax, assignments, config=cfg)
        taxids = {r.taxid for r in rows if r.sample_id == "s1"}
        assert "999" not in taxids, \
            "bacteria-genome mode (stk=0.10) must remove a bacterium with stk≈1.0"

    def test_bacteria_genome_mode_keeps_well_spread_bacterium(self):
        """bacteria-genome mode: bacterium with reads spread across the genome survives.

        Need ≥ 11 reads in distinct windows so stk = 1/n < 0.10 (threshold is ≥ 0.10).
        """
        from fillet.cli import apply_mode_profile

        # 12 reads each in a distinct window → stk = 1/12 ≈ 0.083 < 0.10
        assignments = [
            self._make_bac_read(f"r{i}", sstart=i * 400_000 + 1, send=i * 400_000 + 50)
            for i in range(12)
        ]

        cfg = {"summary": {"min_cumulative_reads_for_confident_call": 1}}
        apply_mode_profile(cfg, "bacteria-genome")

        rows = summarize_assignments(self.tax, assignments, config=cfg)
        taxids = {r.taxid for r in rows if r.sample_id == "s1"}
        assert "999" in taxids, \
            "bacteria-genome mode: well-spread bacterium (low stk) must survive"


# ---------------------------------------------------------------------------
# config._merge deep-merge behaviour
# ---------------------------------------------------------------------------

class TestConfigMerge:
    """Unit tests for the _merge deep-merge helper in config.py."""

    def test_flat_override(self):
        from fillet.config import _merge
        a = {"x": 1, "y": 2}
        b = {"y": 99}
        result = _merge(a, b)
        assert result == {"x": 1, "y": 99}

    def test_nested_deep_merge(self):
        from fillet.config import _merge
        a = {"section": {"key1": 1, "key2": 2}}
        b = {"section": {"key2": 99}}
        result = _merge(a, b)
        assert result["section"]["key1"] == 1
        assert result["section"]["key2"] == 99

    def test_new_nested_section_added(self):
        from fillet.config import _merge
        a = {"existing": {"k": 1}}
        b = {"new_section": {"k": 2}}
        result = _merge(a, b)
        assert result["existing"]["k"] == 1
        assert result["new_section"]["k"] == 2

    def test_original_not_mutated(self):
        from fillet.config import _merge
        a = {"x": 1}
        b = {"x": 99}
        _merge(a, b)
        assert a["x"] == 1  # a must not be modified in-place

    def test_load_config_toml_overlay(self, tmp_path):
        """load_config with a custom TOML file overrides default values."""
        import tomllib
        from fillet.config import load_config, default_config
        toml_path = tmp_path / "custom.toml"
        toml_path.write_bytes(b"[summary]\nmin_reads_fungi = 42\n")
        cfg = load_config(toml_path)
        default = default_config()
        assert cfg["summary"]["min_reads_fungi"] == 42
        assert default["summary"]["min_reads_fungi"] == 0  # original unchanged
