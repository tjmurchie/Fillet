"""Regression tests for the 2026-07-21 TUI settings-printout audit.

Root cause recap: `print_lca_settings()` compared live config values against
HARDCODED Python literal "defaults" to decide whether to show the "◀
non-default/overridden" marker, but those literals had silently drifted from
Fillet's REAL packaged default (`fillet.config.default_config()`, which
`load_config()` always merges in first -- even when no --config is passed).
Confirmed live: `default_config.toml` sets min_bitscore=40.0/min_pident=80.0/
regional_prior=0.5 (0.35 prior to the 2026-07-31 Phase 3 exponent revalidation), but the
old code compared against hardcoded 0/0/0.0,
so a totally vanilla run with zero customization showed false "you changed
this" markers on all three. Separately, `min_composite_authenticity` has a
THIRD layer -- `cli.py`'s `_QUICK_LCA_CLI_DEFAULTS` silently defaults it to
0.20 for every real CLI invocation, invisible to anything that only reads
`load_config()` without also applying `apply_config_overrides()`.
"""
import io
import contextlib

import pytest


def _capture(fn, *args, **kwargs) -> str:
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        fn(*args, **kwargs)
    return buf.getvalue()


class TestNoFalseOverrideMarkerOnStockDefaults:
    """A vanilla run (no --config, no CLI quick-flags) must not show ◀ on
    settings that are simply Fillet's packaged defaults."""

    def test_min_bitscore_is_not_marked_overridden_with_no_config(self):
        from fillet.batch_display import print_lca_settings
        out = _capture(print_lca_settings, None, None, None, False)
        line = next(l for l in out.splitlines() if l.strip().startswith("min_bitscore"))
        assert "40.0" in line
        assert "◀" not in line, f"min_bitscore=40.0 is the real packaged default, not an override: {line!r}"

    def test_min_pident_is_not_marked_overridden_with_no_config(self):
        from fillet.batch_display import print_lca_settings
        out = _capture(print_lca_settings, None, None, None, False)
        line = next(l for l in out.splitlines() if l.strip().startswith("min_pident"))
        assert "80.0" in line
        assert "◀" not in line, f"min_pident=80.0 is the real packaged default, not an override: {line!r}"

    def test_regional_prior_is_not_marked_overridden_with_no_config(self):
        from fillet.batch_display import print_lca_settings
        out = _capture(print_lca_settings, None, None, None, False)
        line = next(l for l in out.splitlines() if "regional prior" in l)
        assert "0.5" in line
        assert "◀" not in line, f"regional_prior=0.5 is the real packaged default, not an override: {line!r}"

    def test_genuine_config_override_still_shows_the_marker(self, tmp_path):
        """The fix must not blanket-suppress the ◀ marker -- a REAL override
        (a value that differs from default_config()) must still show it."""
        from fillet.batch_display import print_lca_settings
        cfg_path = tmp_path / "custom.toml"
        cfg_path.write_text("[hit_filters]\nmin_bitscore = 55.0\n")
        out = _capture(print_lca_settings, str(cfg_path), None, None, False)
        line = next(l for l in out.splitlines() if l.strip().startswith("min_bitscore"))
        assert "55.0" in line
        assert "◀" in line, f"min_bitscore=55.0 genuinely differs from the 40.0 default: {line!r}"

    def test_missing_config_path_still_shows_real_defaults_not_blank(self):
        """Old bug: `cfg = load_config(config_path) if config_path else {}`
        silently returned {} instead of default_config() when config_path was
        None, so every hit-filter row showed its .get(key, 0)-style raw
        fallback instead of the true packaged default."""
        from fillet.batch_display import print_lca_settings
        out = _capture(print_lca_settings, None, None, None, False)
        assert "min_bitscore" in out and "40.0" in out
        assert "min_pident" in out and "80.0" in out


class TestCliQuickFlagLayerIsVisible:
    """min_composite_authenticity's CLI-level default (0.20, from
    cli._QUICK_LCA_CLI_DEFAULTS) must be visible when the real lca_overrides
    dict a CLI invocation produces is passed through -- not silently invisible
    behind a stale '0.0 disabled' claim."""

    def test_min_composite_authenticity_shows_true_cli_default_when_overrides_supplied(self):
        from fillet.batch_display import print_lca_settings
        from fillet.cli import QUICK_LCA_FLAGS, _QUICK_LCA_CLI_DEFAULTS
        lca_overrides = {key: _QUICK_LCA_CLI_DEFAULTS.get(key, None) for _f, _s, key, _c in QUICK_LCA_FLAGS}
        out = _capture(print_lca_settings, None, None, None, False, lca_overrides=lca_overrides)
        line = next(l for l in out.splitlines() if l.strip().startswith("min_composite_authenticity"))
        assert "0.2" in line
        assert "◀" in line, f"0.20 differs from the 0.0 code default and IS a real active override: {line!r}"
        assert "ACTIVE" in line

    def test_min_composite_authenticity_shows_disabled_with_no_overrides(self):
        from fillet.batch_display import print_lca_settings
        out = _capture(print_lca_settings, None, None, None, False)
        line = next(l for l in out.splitlines() if l.strip().startswith("min_composite_authenticity"))
        assert "0.0" in line
        assert "◀" not in line


class TestGraduatedAbsoluteQualityBandsSection:
    """The graduated absolute-quality-band system (relic_lca.py's
    _absolute_quality_factor) was previously invisible in the TUI entirely,
    despite being on by default and doing real, calibrated work."""

    def test_section_present_and_reflects_relic_lca_constants(self):
        from fillet.batch_display import print_lca_settings
        from fillet.relic_lca import describe_absolute_quality_bands
        out = _capture(print_lca_settings, None, None, None, False)
        assert "Graduated absolute-quality bands" in out
        assert "ENABLED" in out
        bands = describe_absolute_quality_bands()
        # The printed bitscore floor must match the real constant, not a
        # hardcoded duplicate that could drift independently.
        assert f"{bands['bitscore_floor']:g}" in out

    def test_disabled_status_shown_when_config_turns_it_off(self, tmp_path):
        from fillet.batch_display import print_lca_settings
        cfg_path = tmp_path / "custom.toml"
        cfg_path.write_text("[weights]\nabsolute_quality_enabled = false\n")
        out = _capture(print_lca_settings, str(cfg_path), None, None, False)
        assert "DISABLED" in out


class TestAssignmentAndDamageSectionsNowVisible:
    """[assignment]/[damage] config.toml settings (posterior floors, entropy
    caps, damage_mode) were never shown anywhere in the TUI before, despite
    damage_mode fundamentally changing how percent-identity is scored."""

    def test_assignment_settings_appear(self):
        from fillet.batch_display import print_lca_settings
        out = _capture(print_lca_settings, None, None, None, False)
        for key in ("min_node_posterior", "min_posterior_species", "max_entropy_for_species",
                    "max_assignment_rank_level"):
            assert key in out, f"{key} must be visible in the settings summary"

    def test_damage_mode_appears_with_correct_default(self):
        from fillet.batch_display import print_lca_settings
        out = _capture(print_lca_settings, None, None, None, False)
        assert "damage_mode" in out
        line = next(l for l in out.splitlines() if l.strip().startswith("damage_mode"))
        assert "auto" in line


class TestPhase1Phase2DisplayAccuracy:
    """2026-07-21 audit findings in print_batch_header: PE-merging was
    hardcoded True regardless of actual sample composition, the tier-table
    header mislabeled barcode as Tier 1 (it's Tier 4), and Resume-mode had a
    double ◀◀ marker bug."""

    def _samples(self, paired: bool):
        s = {"library_id": "s1", "r1_path": "/tmp/r1.fq"}
        if paired:
            s["r2_path"] = "/tmp/r2.fq"
        return [s]

    def _run(self, samples):
        from fillet.batch_display import print_batch_header
        return _capture(
            print_batch_header,
            samples=samples, metadata_path="/tmp/m.tsv", outdir="/tmp/o", nodes_path="/tmp/n.dmp",
            blast_db_dir="/tmp/b", kraken_db="/tmp/k", regional_taxa=None, fossil_table=None,
            config=None, uniqueness_index=None, no_uniweight=False, threads=4, resume=True,
            use_shared_db=True, n_complete=0, n_screened=0, ref_mode="full",
        )

    def test_pe_merging_reflects_single_end_samples(self):
        out = self._run(self._samples(paired=False))
        line = next(l for l in out.splitlines() if "PE read merging" in l)
        assert "single-end" in line

    def test_pe_merging_reflects_paired_end_samples(self):
        out = self._run(self._samples(paired=True))
        line = next(l for l in out.splitlines() if "PE read merging" in l)
        assert "unmerged reads kept" in line

    def test_tier_table_header_attributes_barcode_to_tier_4_not_tier_1(self):
        out = self._run(self._samples(paired=True))
        header = next(l for l in out.splitlines() if "Tier 1" in l)
        # "Tier 1 = organelles/barcodes" (the old, wrong wording) must not appear;
        # barcode must instead be attributed to its real tier (4).
        assert "organelles/barcodes" not in header.lower()
        assert "tier 4" in header.lower() and "barcode" in header.lower()

    def test_resume_mode_no_arrow_has_no_double_marker(self):
        from fillet.batch_display import print_batch_header
        out = _capture(
            print_batch_header,
            samples=self._samples(paired=True), metadata_path="/tmp/m.tsv", outdir="/tmp/o",
            nodes_path="/tmp/n.dmp", blast_db_dir="/tmp/b", kraken_db="/tmp/k", regional_taxa=None,
            fossil_table=None, config=None, uniqueness_index=None, no_uniweight=False, threads=4,
            resume=False, use_shared_db=True, n_complete=0, n_screened=0, ref_mode="full",
        )
        line = next(l for l in out.splitlines() if "Resume mode" in l)
        assert line.count("◀") == 1, f"expected exactly one ◀ marker, got: {line!r}"

    def test_plants_organelle_column_shows_plastid_cap(self):
        out = self._run(self._samples(paired=True))
        line = next(l for l in out.splitlines() if "Eukaryota (plant)" in l)
        assert "cp" in line, f"plants' separate plastid_cap subcap must be shown: {line!r}"
