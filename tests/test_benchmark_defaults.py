"""The validated benchmark configuration is the shipped default: an empty config file, the
packaged default_config.toml and the classifier's bare-dict fallbacks all give the settings
every end-to-end validation figure was measured with."""
import argparse

import pytest

from fillet.cli import (
    QUICK_LCA_FLAGS,
    _QUICK_LCA_CLI_DEFAULTS,
    apply_config_overrides,
    apply_mode_profile,
)
from fillet.config import default_config, load_config
from fillet.relic_lca import _RANK_LEVEL, RelicLCAClassifier, ReadAssignment, summarize_assignments
from fillet.taxonomy import Taxon, Taxonomy

# The benchmark configuration's keys and values (the four regional validation TOMLs are
# identical apart from comments; the outside-best-hit floor keys were added to it later).
BENCHMARK = {
    "summary": {
        "windows_rank_promote_threshold": 1.2,
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.20,
        "min_composite_authenticity_v2": 0.50,
        "min_composite_authenticity_v2_leaf": 0.35,
    },
    "weights": {
        "barcode_locus_weight": 0.05,
        "genus_evidence_alpha": 0.25,
        "genus_evidence_tie_fraction": 0.03,
        "genus_evidence_kingdoms": ["animals"],
        "isolated_penalty_mode": "quality",
        "isolated_penalty_quality_fraction": 0.90,
        "ref_taxid_mode": "max",
    },
    "assignment": {
        "outside_best_hit_floor": True,
        "outside_best_hit_floor_min_score_margin": 5.0,
        "entropy_pool_by_species": True,
        "entropy_pullup_enabled": True,
        "unranked_threshold_lookdown_enabled": True,
        "em_lineage_prior_rank_ceiling": "genus",
    },
}

# Keys the classifier reads with a code fallback that the shipped TOML does not restate.
_CODE_ONLY = {("assignment", "entropy_pool_by_species")}


def _toml_value(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, str):
        return f'"{v}"'
    if isinstance(v, list):
        return "[" + ", ".join(_toml_value(x) for x in v) + "]"
    return repr(v)


def _benchmark_toml():
    out = []
    for section, values in BENCHMARK.items():
        out.append(f"[{section}]")
        out += [f"{k} = {_toml_value(v)}" for k, v in values.items()]
        out.append("")
    return "\n".join(out)


def _effective_cli_config(path):
    """The config a plain `fillet classify --config PATH` run uses (no other flags)."""
    args = argparse.Namespace()
    for _flag, _section, key, _caster in QUICK_LCA_FLAGS:
        setattr(args, key, _QUICK_LCA_CLI_DEFAULTS.get(key, None))
    args.cross_clade_graduated_off = False
    args.suppress_unclassified_nodes = False
    cfg = load_config(path)
    cfg = apply_mode_profile(cfg, "auto")
    return apply_config_overrides(cfg, args)


@pytest.fixture(scope="module")
def tax():
    nodes = [
        ("1", "1", "no rank", "root"),
        ("131567", "1", "cellular root", "cellular organisms"),
        ("2759", "131567", "domain", "Eukaryota"),
        ("40674", "2759", "class", "Mammalia"),
        ("9625", "40674", "genus", "Vulpes"),
        ("1001", "9625", "species", "Vulpes a"),
    ]
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in nodes}, root_taxid="1")


def _classifier_settings(clf):
    return {
        "genus_evidence_alpha": clf._genus_evidence_alpha,
        "genus_evidence_enabled": clf._genus_evidence_enabled,
        "genus_evidence_tie_fraction": clf._genus_evidence_tie_fraction,
        "genus_evidence_kingdoms": clf._genus_evidence_kingdoms,
        "isolated_penalty_mode": clf._isolated_penalty_mode,
        "isolated_penalty_quality_fraction": clf._isolated_penalty_quality_fraction,
        "ref_taxid_mode": clf._ref_taxid_mode,
        "barcode_locus_weight": clf._barcode_locus_weight,
        "entropy_pool_by_species": clf._entropy_pool_by_species,
        "entropy_pullup_enabled": clf._entropy_pullup_enabled,
        "unranked_lookdown_enabled": clf._unranked_lookdown_enabled,
        "em_lineage_prior_ceiling_level": clf._em_lineage_prior_ceiling_level,
        "outside_best_hit_floor": clf._outside_best_hit_floor,
        "outside_best_hit_floor_margin": clf._outside_best_hit_floor_margin,
    }


_EXPECTED_CLASSIFIER = {
    "genus_evidence_alpha": 0.25,
    "genus_evidence_enabled": True,
    "genus_evidence_tie_fraction": 0.03,
    "genus_evidence_kingdoms": frozenset({"animals"}),
    "isolated_penalty_mode": "quality",
    "isolated_penalty_quality_fraction": 0.90,
    "ref_taxid_mode": "max",
    "barcode_locus_weight": 0.05,
    "entropy_pool_by_species": True,
    "entropy_pullup_enabled": True,
    "unranked_lookdown_enabled": True,
    "em_lineage_prior_ceiling_level": _RANK_LEVEL["genus"],
    "outside_best_hit_floor": True,
    "outside_best_hit_floor_margin": 5.0,
}


class TestShippedConfig:
    def test_shipped_toml_holds_every_benchmark_value(self):
        cfg = default_config()
        for section, values in BENCHMARK.items():
            for key, value in values.items():
                if (section, key) in _CODE_ONLY:
                    assert key not in cfg[section], key
                    continue
                if (section, key) == ("summary", "min_composite_authenticity"):
                    # Applied by the CLI (argparse default), not by the TOML.
                    assert key not in cfg[section]
                    continue
                assert cfg[section][key] == value, (section, key, cfg[section].get(key))

    def test_cli_min_composite_default_is_benchmark_value(self):
        assert _QUICK_LCA_CLI_DEFAULTS["min_composite_authenticity"] == 0.20


class TestEmptyConfigIsBenchmark:
    def test_empty_config_file_effective_settings_equal_benchmark(self, tmp_path):
        empty = tmp_path / "empty.toml"
        empty.write_text("# nothing\n", encoding="utf-8")
        eff = _effective_cli_config(str(empty))
        for section, values in BENCHMARK.items():
            for key, value in values.items():
                if (section, key) in _CODE_ONLY:
                    continue
                assert eff[section][key] == value, (section, key, eff[section].get(key))

    def test_empty_config_matches_benchmark_config_everywhere(self, tmp_path):
        empty = tmp_path / "empty.toml"
        empty.write_text("# nothing\n", encoding="utf-8")
        bench = tmp_path / "bench.toml"
        bench.write_text(_benchmark_toml(), encoding="utf-8")
        eff_empty = _effective_cli_config(str(empty))
        eff_bench = _effective_cli_config(str(bench))
        diffs = []
        for section in sorted(set(eff_empty) | set(eff_bench)):
            a, b = eff_empty.get(section, {}), eff_bench.get(section, {})
            if not isinstance(a, dict) or not isinstance(b, dict):
                if a != b:
                    diffs.append((section, a, b))
                continue
            for key in sorted(set(a) | set(b)):
                if (section, key) in _CODE_ONLY:
                    continue
                if a.get(key, "<absent>") != b.get(key, "<absent>"):
                    diffs.append((section, key, a.get(key, "<absent>"), b.get(key, "<absent>")))
        assert diffs == []

    def test_empty_config_classifier_equals_benchmark_classifier(self, tax, tmp_path):
        empty = tmp_path / "empty.toml"
        empty.write_text("# nothing\n", encoding="utf-8")
        bench = tmp_path / "bench.toml"
        bench.write_text(_benchmark_toml(), encoding="utf-8")
        got_empty = _classifier_settings(RelicLCAClassifier(tax, _effective_cli_config(str(empty))))
        got_bench = _classifier_settings(RelicLCAClassifier(tax, _effective_cli_config(str(bench))))
        assert got_empty == got_bench == _EXPECTED_CLASSIFIER


class TestBareDictFallbacks:
    def test_classifier_bare_dict_uses_benchmark_values(self, tax):
        assert _classifier_settings(RelicLCAClassifier(tax, {})) == _EXPECTED_CLASSIFIER

    def test_previous_defaults_remain_selectable(self, tax):
        clf = RelicLCAClassifier(tax, {
            "weights": {"genus_evidence_alpha": 1.0, "isolated_penalty_mode": "volume",
                        "ref_taxid_mode": "sum"},
            "assignment": {"em_lineage_prior_rank_ceiling": ""},
        })
        assert clf._genus_evidence_enabled is False
        assert clf._isolated_penalty_mode == "volume"
        assert clf._ref_taxid_mode == "sum"
        assert clf._em_lineage_prior_ceiling_level is None


class TestSettingsTable:
    def _lines(self, config_path=None):
        import contextlib
        import io

        from fillet.batch_display import print_lca_settings
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            print_lca_settings(config_path, None, None, False)
        return buf.getvalue().splitlines()

    @staticmethod
    def _row(lines, key):
        return next(l for l in lines if l.strip().split("  ")[0].strip() == key)

    def test_benchmark_keys_shown_at_their_defaults_without_marker(self):
        lines = self._lines()
        for key, value in (("composite_version", "hybrid_above_genus"),
                           ("min_composite_authenticity_v2", "0.5"),
                           ("min_composite_authenticity_v2_leaf", "0.35"),
                           ("genus_evidence_alpha", "0.25"),
                           ("genus_evidence_kingdoms", "animals"),
                           ("isolated_penalty_mode", "quality"),
                           ("ref_taxid_mode", "max"),
                           ("em_lineage_prior_rank_ceiling", "genus")):
            row = self._row(lines, key)
            assert value in row and "◀" not in row, row

    def test_previous_default_is_marked_as_override(self, tmp_path):
        cfg = tmp_path / "old.toml"
        cfg.write_text('[summary]\ncomposite_version = "1"\n[weights]\nref_taxid_mode = "sum"\n',
                       encoding="utf-8")
        lines = self._lines(str(cfg))
        assert "◀" in self._row(lines, "composite_version")
        assert "◀" in self._row(lines, "ref_taxid_mode")


# Root -> cellular organisms -> Bacteria -> phylum -> genus -> two species. Every row but
# SpeciesX has all its reads stacked on one interval (low composite scores).
def _gate_taxonomy():
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "131567": Taxon("131567", "1", "cellular root", "cellular organisms"),
        "2": Taxon("2", "131567", "domain", "Bacteria"),
        "1224": Taxon("1224", "2", "phylum", "Pseudomonadota"),
        "10": Taxon("10", "1224", "genus", "GenusX"),
        "11": Taxon("11", "10", "species", "SpeciesX"),
        "12": Taxon("12", "10", "species", "SpeciesY"),
    }
    return Taxonomy(taxa)


def _reads(taxid, name, rank, prefix, spread):
    return [
        ReadAssignment(f"{prefix}{i}", "s1", taxid, name, rank, 0.9 if spread else 0.6, 0.0,
                       "assigned", "", 1, 1, taxid, name, 100, 99, 1.0,
                       best_subject_id=f"ACC_{prefix}",
                       best_sstart=i * 500 if spread else 100,
                       best_send=(i * 500 if spread else 100) + 49, best_slen=5000)
        for i in range(10)
    ]


def _gate_reads():
    return (
        _reads("1", "root", "no rank", "r", False)
        + _reads("131567", "cellular organisms", "cellular root", "c", False)
        + _reads("2", "Bacteria", "domain", "b", False)
        + _reads("12", "SpeciesY", "species", "y", False)
        + _reads("11", "SpeciesX", "species", "x", True)
    )


class TestSummaryBareDictGate:
    def test_bare_summary_config_applies_hybrid_above_genus_gate(self):
        tax = _gate_taxonomy()
        log: dict = {}
        rows = summarize_assignments(tax, _gate_reads(),
                                     config={"summary": {"windows_rank_promote_threshold": 0.0}},
                                     filter_removal_log=log)
        kept = {r.taxid for r in rows}
        # v1 is off without the CLI's 0.20, so only the v2 side above genus removes rows;
        # the root is kept by the no-orphan guard and species rows are never judged by v2.
        assert {"1", "11", "12"} <= kept
        removed = {taxid for (_s, taxid), reason in log.items()
                   if reason.startswith("min_composite_authenticity_hybrid_v2_above_genus")}
        assert {"131567", "2"} <= removed

    def test_unset_leaf_threshold_is_035_when_v2_threshold_is_higher(self):
        # A phylum row with no live descendant (a leaf) whose v2 score lies between the
        # 0.35 leaf default and the 0.50 internal threshold: kept by the leaf default,
        # removed when the leaf threshold is set to the internal value.
        tax = _gate_taxonomy()
        reads = _reads("1224", "Pseudomonadota", "phylum", "p", True)
        base = {"windows_rank_promote_threshold": 0.0, "composite_version": "hybrid_above_genus",
                "min_composite_authenticity": 0.0, "min_composite_authenticity_v2": 0.50}
        probe = {r.taxid: r for r in summarize_assignments(
            tax, reads, config={"summary": dict(base, min_composite_authenticity_v2=0.0)})}
        assert 0.35 <= probe["1224"].composite_authenticity_v2 < 0.50
        kept = {r.taxid for r in summarize_assignments(tax, reads, config={"summary": base})}
        assert "1224" in kept
        strict = {r.taxid for r in summarize_assignments(
            tax, reads, config={"summary": dict(base, min_composite_authenticity_v2_leaf=0.50)})}
        assert "1224" not in strict

    def test_explicit_v1_only_restores_previous_gate(self):
        tax = _gate_taxonomy()
        log: dict = {}
        rows = summarize_assignments(
            tax, _gate_reads(),
            config={"summary": {"windows_rank_promote_threshold": 0.0, "composite_version": "1"}},
            filter_removal_log=log)
        assert {"1", "131567", "2", "11", "12"} <= {r.taxid for r in rows}
        assert not any(str(v).startswith("min_composite_authenticity") for v in log.values())
