from __future__ import annotations

import argparse
import functools
import os
from pathlib import Path
from typing import Any, Dict, Generator, Iterable, List, Optional, Sequence, Tuple, get_args, get_origin, get_type_hints
import sys
import time

# Default to 80% of available CPUs so at least 20% remains for other users on
# shared servers.  Always at least 4 so tiny machines still get useful parallelism.
_DEFAULT_THREADS: int = max(4, int((os.cpu_count() or 4) * 0.8))

from . import __version__
from . import palaeo_geo as _palaeo_geo
from . import dbcache as _dbcache
from .align import run_chunked_alignment
from .config import load_config
from .io import (
    group_hits_by_read,
    iter_blast_hits,
    iter_last_maf_hits,
    read_acc2taxid,
    read_contaminants,
    read_fasta_lengths,
    read_fasta_records_multi,
    read_regional_taxa,
    read_sample_sheet,
    read_support_table,
    write_tsv,
)
from .relic_lca import RelicLCAClassifier, ReadAssignment, TaxonSummary, assignments_to_rows, summaries_to_rows, summarize_assignments
from .taxonomy import Taxonomy
from .viewer import build_viewer_payload, write_viewer_html, write_viewer_json
from .viewer_sqlite import (
    write_viewer_sqlite, serve_viewer, write_plausibility_audit,
    _nodes_dmp_mtime_iso, taxonomy_age_warning_for_date,
)
from .report import write_metamerge_tables, write_megan_wide, write_holi_compat, write_read2tax, write_krona_like


def _env_flag(name: str) -> bool:
    """True when env var *name* is set to a truthy value (1/true/yes/on)."""
    return os.environ.get(name, "").strip().lower() in ("1", "true", "yes", "on")


class _EnvFlagAction(argparse.Action):
    """store_true flag that also exports an env var (nargs=0). Output-layout
    switches (damage PNG pages, viewer.json) must reach cmd_classify from
    every orchestrator (classify/metagenome/batch/...) without threading a
    kwarg through each; the env var is inherited by worker threads/processes."""

    def __init__(self, option_strings, dest, env_var=None, **kw):
        self._env_var = env_var
        super().__init__(option_strings, dest, nargs=0, default=False, **kw)

    def __call__(self, parser, namespace, values, option_string=None):
        setattr(namespace, self.dest, True)
        if self._env_var:
            os.environ[self._env_var] = "1"


def _readme_start(outdir, args) -> None:
    """Run START: write 00_README/00_INDEX/00_RUN_INFO with status RUNNING (best effort)."""
    try:
        from .runinfo import write_run_readme
        write_run_readme(outdir, args=args, argv=sys.argv, status="running", per_sample=False)
    except Exception:  # descriptive files must never block a real run
        pass


def _readme_finish(outdir, args) -> None:
    """Run END: rewrite them with status FINISHED, per-sample READMEs and VERIFY.txt (best effort)."""
    try:
        from .runinfo import write_run_readme
        write_run_readme(outdir, args=args, argv=sys.argv, status="finished", per_sample=True, verify=True)
    except Exception:
        pass


def _add_output_structure_flags(p) -> None:
    """Opt-in output-layout flags (all OFF by default; see docs/OUTPUT_STRUCTURE.md)."""
    p.add_argument("--damage-plot-pages", action=_EnvFlagAction, env_var="FILLET_DAMAGE_PLOT_PAGES",
                   dest="damage_plot_pages",
                   help="Also write one PNG per damage-plot page (default: off; the multi-page "
                        "{prefix}_damage_plots.pdf is always written and has the same content).")
    p.add_argument("--viewer-json", action=_EnvFlagAction, env_var="FILLET_VIEWER_JSON",
                   dest="viewer_json",
                   help="Also write the {prefix}.viewer.json payload (default: off; it is already "
                        "embedded in {prefix}.viewer.html and not read by Fillet).")
    p.add_argument("--benchmark-subfolder", action=_EnvFlagAction, env_var="FILLET_BENCHMARK_SUBFOLDER",
                   dest="benchmark_subfolder",
                   help="RESERVED (post-v1, no effect yet): would move simulation_* files into a "
                        "benchmark/ subfolder; documented only because the scoring harness reads the flat names.")


QUICK_LCA_FLAGS = [
    ("--min-bitscore", "hit_filters", "min_bitscore", float),
    ("--max-evalue", "hit_filters", "max_evalue", str),
    ("--min-aln-len", "hit_filters", "min_aln_len", int),
    ("--min-pident", "hit_filters", "min_pident", float),
    ("--min-qcov", "hit_filters", "min_qcov", float),
    ("--min-read-len", "hit_filters", "min_read_len", int),
    ("--max-read-len", "hit_filters", "max_read_len", int),
    ("--top-bitscore-fraction", "hit_filters", "top_bitscore_fraction", float),
    ("--max-hits-per-read", "hit_filters", "max_hits_per_read", int),
    ("--max-hits-per-taxon", "hit_filters", "max_hits_per_taxon", int),
    ("--max-hits-per-genus", "hit_filters", "max_hits_per_genus", int),
    ("--max-hits-per-family", "hit_filters", "max_hits_per_family", int),
    ("--min-node-posterior", "assignment", "min_node_posterior", float),
    ("--min-posterior-margin", "assignment", "min_posterior_margin", float),
    ("--min-posterior-family", "assignment", "min_posterior_family", float),
    ("--min-posterior-genus", "assignment", "min_posterior_genus", float),
    ("--min-posterior-species", "assignment", "min_posterior_species", float),
    ("--min-em-coherence-fraction", "assignment", "min_em_coherence_fraction", float),
    ("--em-coherence-max-lca-level", "assignment", "em_coherence_max_lca_level", int),
    ("--max-assignment-rank-level", "assignment", "max_assignment_rank_level", int),
    ("--min-cumulative-reads", "summary", "min_cumulative_reads_for_confident_call", int),
    ("--min-best-reference-breadth", "summary", "min_best_reference_breadth_for_confident_call", float),
    ("--max-top-locus-fraction", "summary", "max_top_locus_fraction", float),
    ("--max-stack-concentration-filter", "summary", "max_stack_concentration_filter", float),
    ("--max-stack-concentration-filter-eukaryotes", "summary", "max_stack_concentration_filter_eukaryotes", float),
    ("--max-eukaryote-stacking-windows", "summary", "max_stack_concentration_filter_eukaryotes_max_windows", float),
    ("--min-unique-references-for-species", "summary", "min_unique_references_for_species", int),
    ("--min-mean-windows-per-ref", "summary", "min_mean_windows_per_ref", float),
    ("--windows-rank-promote-threshold", "summary", "windows_rank_promote_threshold", float),
    ("--max-per-ref-ses-filter", "summary", "max_per_ref_ses_filter", float),
    ("--ses-filter", "summary", "max_stack_excess_score_filter", float),
    ("--ses-combined-filter", "summary", "ses_combined_filter", float),
    ("--ses-combined-max-windows", "summary", "ses_combined_max_windows_per_ref", float),
    ("--min-reads-fungi", "summary", "min_reads_fungi", int),
    ("--min-composite-authenticity", "summary", "min_composite_authenticity", float),
    ("--composite-version", "summary", "composite_version", str),
    ("--min-composite-authenticity-v2", "summary", "min_composite_authenticity_v2", float),
    ("--min-composite-authenticity-v2-leaf", "summary", "min_composite_authenticity_v2_leaf", float),
    ("--composite-damage-weight-fungi", "summary", "composite_damage_weight_fungi", float),
    ("--incongruent-dominant-fraction", "summary", "incongruent_dominant_fraction", float),
    ("--min-confident-read-fraction", "summary", "min_confident_read_fraction", float),
    ("--min-direct-reads", "summary", "min_direct_reads_for_output", int),
    ("--damage-mode", "damage", "damage_mode", str),
    ("--taxon-damage-weight", "damage", "taxon_damage_likelihood_weight", float),
    ("--regional-prior-weight", "weights", "regional_prior", float),
]


def add_taxonomy_args(p: argparse.ArgumentParser, required: bool = True) -> None:
    taxgrp = p.add_mutually_exclusive_group(required=required)
    taxgrp.add_argument("--taxonomy-tsv", help="Small/curated taxonomy TSV with columns taxid,parent_taxid,rank,name.")
    taxgrp.add_argument("--nodes", help="NCBI nodes.dmp; requires --names.")
    p.add_argument("--names", help="NCBI names.dmp when using --nodes.")
    p.add_argument("--root-taxid", default="1",
                   help="Taxid to treat as the root of the taxonomy tree (default: 1, the real "
                        "NCBI root). Rarely changed.")


def _add_last_whole_read_arg(p) -> None:
    """--last-whole-read / --no-last-whole-read (default on), shared by every
    command that runs lastal on reads.  The ONE place the option is defined."""
    p.add_argument(
        "--last-whole-read", action=argparse.BooleanOptionalAction, default=True,
        dest="last_whole_read",
        help="Score the WHOLE read (lastal -T 1; DEFAULT). This is not how LAST's local "
             "alignment (-T 0) runs by default: that clips read termini to raise the "
             "alignment score, which hid terminal C>T damage (aligned C>T at read positions "
             "0-1 was 0%%) and can occasionally produce false positives (minor effect). "
             "Fillet uses LAST both for the damage-tolerant scoring matrix (nt_adna.train) "
             "and for forced full-read alignment instead of letting termini drop to improve "
             "the score. Earlier v1 runs used local alignment and under-measured terminal "
             "damage. Pass --no-last-whole-read to restore local alignment (e.g. to "
             "reproduce an earlier run). The mode used is printed in the run log and "
             "recorded in the run settings (last_whole_read).",
    )


def _add_severity_escalate_arg(p: argparse.ArgumentParser) -> None:
    """--severity-escalate-max-tier, shared by bait-eval and bait-eval-rescore."""
    p.add_argument(
        "--severity-escalate-max-tier", type=int, default=0, choices=range(0, 7),
        dest="severity_escalate_max_tier", metavar="N",
        help="Let lineage severity tiers 1..N move a target_specific/borderline bait to "
             "off_target_risk (default: 0 = never; the severity columns are written "
             "either way). Tiers: 1 bacteria_archaea, 2 virus, 3 non_metazoan_eukaryote, "
             "4 other_phylum, 5 other_class_or_order, 6 near_neighbour. 3 is the "
             "recommended setting for eukaryote panels (prokaryote, virus and "
             "other-kingdom eukaryote calls are clear capture risks); 4-6 usually signal a "
             "mislabelled reference or a near relative and are better reviewed by hand.",
    )


_DEFAULT_MIN_OBS_GROUPS_TEXT = ",".join(f"{g}={n}" for g, n in _palaeo_geo.DEFAULT_GBIF_MIN_OBS_GROUPS)


def _add_evidence_args(p: argparse.ArgumentParser) -> None:
    """GBIF conflict / minimum-observation and pollen tiering flags, shared by plausibility and batch."""
    p.add_argument(
        "--gbif-palaeo-conflict", choices=("neutral", "support"), default="neutral",
        dest="gbif_palaeo_conflict",
        help="When a taxon meets the far-fossil implausible criteria (many records far away, "
             "none near the site) but GBIF has at least the minimum number of observations "
             "(--gbif-min-observations, or its group override) in the native/nearby "
             "windows: 'neutral' (default) writes a neutral_gbif_palaeo_conflict row (weight "
             "1.0: no support, no penalty -- such modern records at a palaeo site are mostly "
             "introductions, escapes or captive animals); 'support' lets >= 3 observations "
             "replace the verdict with a support row (earlier behaviour). With fewer "
             "observations the implausible verdict stands.",
    )
    p.add_argument(
        "--gbif-min-observations", type=int, default=3, dest="gbif_support_min_occurrences",
        metavar="N",
        help="Observations a GBIF species needs inside the native or nearby window to be "
             "supported there, or to neutralise a far-fossil verdict (default 3); with fewer "
             "it falls back to the next qualifying wider tier or gets a neutral row. Single "
             "records of strays, escapes and zoo animals then confer no support.",
    )
    p.add_argument(
        "--gbif-min-observations-groups", default=_DEFAULT_MIN_OBS_GROUPS_TEXT,
        dest="gbif_support_min_occurrences_groups", metavar="GROUP=N,...",
        help="Per-group overrides of --gbif-min-observations, groups fungi, algae, protists, "
             f"microbes (from the GBIF kingdom/phylum; default {_DEFAULT_MIN_OBS_GROUPS_TEXT}; "
             "'none' applies the global minimum to all). These organisms are recorded by few "
             "specialists, so a single observation is informative.",
    )
    p.add_argument(
        "--gbif-basis", default="HUMAN_OBSERVATION,MACHINE_OBSERVATION", dest="gbif_basis", metavar="BASIS,...",
        help="GBIF basisOfRecord values the plausibility query accepts, comma separated (default "
             "HUMAN_OBSERVATION,MACHINE_OBSERVATION: field and camera observations). Other values: "
             "OBSERVATION, OCCURRENCE, LIVING_SPECIMEN, PRESERVED_SPECIMEN, FOSSIL_SPECIMEN, "
             "MATERIAL_SAMPLE, MATERIAL_CITATION, LITERATURE. Specimen records (museum, herbarium, "
             "zoo) often have imprecise places and make a taxon look plausible where it was only "
             "collected, so a warning is printed when any is chosen.",
    )
    p.add_argument(
        "--pollen-distance-factor", type=float, default=2.5, dest="pollen_distance_factor",
        metavar="F",
        help="Pollen and spore records are wind-dispersed regional evidence: when fossil "
             "support tiers (native/nearby/broad) are assigned, their distance from the site "
             "is multiplied by F (default 2.5; most pollen source areas are tens to a few "
             "hundred km, larger for wind-pollinated trees; 1 = off). Pollen near the site "
             "still blocks an implausible verdict and far pollen counts as far evidence at "
             "its true distance.",
    )
    p.add_argument(
        "--pollen-max-tier", choices=tuple(_palaeo_geo.POLLEN_MAX_TIERS), default="nearby",
        dest="pollen_max_tier",
        help="Best fossil support tier a taxon can get when its only qualifying fossil "
             "evidence is pollen/spores (default nearby; 'native' = no ceiling). Any local "
             "record (macrofossil, bone, insect, other body fossil) in the window keeps the "
             "normal tier.",
    )
    p.add_argument(
        "--plausible-taxa", default=None, dest="plausible_taxa_path", metavar="FILE",
        help="Researcher a-priori knowledge: a TSV (columns name, optional "
             "plausible_from_ka_BP; see src/fillet/data/plausibility/plausible_taxa.tsv), or "
             "a filled-in <prefix>.plausibility_review sheet (TSV or XLSX), declaring taxa "
             "plausible at this site. Listed taxa and their descendants get "
             "full GBIF support and no palaeo verdict; plausible_from_ka_BP (e.g. 1.5 for "
             "maize in southern Ontario) restricts that to samples no older than that. By "
             "default (empty list) domesticates, crops, humans and commensals on the "
             "never-implausible list get no support from modern GBIF records "
             "(neutral_never_implausible, weight 1.0).",
    )
    p.add_argument(
        "--plausible-taxon", action="append", default=None, dest="plausible_taxon",
        metavar="NAME[:KA]",
        help="Declare one taxon plausible (repeatable), e.g. 'Zea mays:1.5' = plausible in "
             "samples no older than 1.5 ka BP; 'Zea mays' = always; 'taxid:4577' addresses a "
             "taxon by NCBI taxid. A name may contain ':' ('E. coli O157:H7'); only a "
             "numeric tail after the last ':' is read as the age. Added to --plausible-taxa.",
    )


def parse_gbif_basis(text: Any) -> Tuple[str, ...]:
    """The ``--gbif-basis`` value as a tuple of upper-case GBIF basisOfRecord names (ValueError for an unknown one)."""
    from .wizard import regionmodel
    if isinstance(text, (list, tuple)):
        text = ",".join(str(t) for t in text)
    names = [t.strip().upper().replace(" ", "_") for t in str(text or "").replace("+", ",").split(",") if t.strip()]
    if not names:
        return tuple(regionmodel.GBIF_DEFAULT_BASIS)
    bad = [n for n in names if n not in regionmodel.GBIF_BASES]
    if bad:
        raise ValueError("unknown GBIF basis %s; choose from %s" % (", ".join(bad), ", ".join(regionmodel.GBIF_BASES)))
    return tuple(dict.fromkeys(names))


def _evidence_settings_from_args(args: argparse.Namespace) -> Dict[str, Any]:
    """PlausibilityConfig evidence settings from the flags added by _add_evidence_args."""
    return {
        "gbif_basis_of_record": parse_gbif_basis(getattr(args, "gbif_basis", None)),
        "gbif_palaeo_conflict": getattr(args, "gbif_palaeo_conflict", "neutral"),
        "gbif_support_min_occurrences": getattr(args, "gbif_support_min_occurrences", 3),
        "gbif_support_min_occurrences_groups": _palaeo_geo.parse_group_minimums(
            getattr(args, "gbif_support_min_occurrences_groups", _DEFAULT_MIN_OBS_GROUPS_TEXT)),
        "pollen_distance_factor": getattr(args, "pollen_distance_factor", 2.5),
        "pollen_max_tier": getattr(args, "pollen_max_tier", "nearby"),
        "plausible_taxa_path": getattr(args, "plausible_taxa_path", None),
        "plausible_taxa_extra": list(getattr(args, "plausible_taxon", None) or []),
        "captive_prone": getattr(args, "captive_prone", True),
        "captive_prone_path": getattr(args, "captive_prone_path", None),
    }


def _batch_evidence_settings(args: argparse.Namespace) -> Dict[str, Any]:
    """Evidence settings for a batch run: the shared ones plus the region of --plausibility-region (key ``region``)."""
    from .wizard import regionmodel
    evidence = _evidence_settings_from_args(args)
    warning = regionmodel.basis_warning(evidence["gbif_basis_of_record"])
    if warning:
        print("Warning: --gbif-basis: " + warning, file=sys.stderr)
    path = getattr(args, "plausibility_region", None)
    if path:
        region = regionmodel.region_from_file(path)
        if region.realm != "both" and region.mask is None:
            print("Warning: --plausibility-region: the file has realm %r but no land/sea mask (the wizard's Map step writes "
                  "one), so GBIF is queried over the bounding box%s only." % (
                      region.realm, " and the polygon" if region.kind == regionmodel.KIND_POLYGON else ""), file=sys.stderr)
        evidence["region"] = region.backend_dict()
        note = region.wkt_note()
        if note:
            print("Warning: --plausibility-region: " + note, file=sys.stderr)
    return evidence


def _validate_plausibility_inputs(args: argparse.Namespace) -> Optional[str]:
    """Load the researcher's plausibility inputs (--plausible-taxa / --plausible-taxon /
    --captive-prone / --never-implausible) once, up front. Returns an error message for the
    first bad input (to be printed as 'Error: ...'), or None when all are fine."""
    from .preflight_guards import plausibility_input_error
    return plausibility_input_error(args)


def _add_never_implausible_args(p: argparse.ArgumentParser) -> None:
    """--never-implausible / --no-never-implausible, shared by plausibility and batch."""
    p.add_argument(
        "--never-implausible", default=None, dest="never_implausible_path", metavar="FILE",
        help="Replace the bundled never-implausible list (Homo sapiens, domesticates such as "
             "Bos taurus, Ovis aries, Canis lupus familiaris, Gallus gallus, and human "
             "commensals such as Mus musculus and Rattus spp.; src/fillet/data/plausibility/"
             "never_implausible.tsv) with your own TSV (a 'name' column; add e.g. the run's "
             "contaminant taxa). Listed taxa, their descendants, and any species/genus whose "
             "row would reach them through the regional prior never get an "
             "implausible_fossil_range verdict, and modern GBIF records alone give them no "
             "support (neutral_never_implausible, weight 1.0, unless declared with "
             "--plausible-taxa). An optional 'class' column (domesticate, crop, introduced, "
             "wild_or_human; blank = derived from 'reason') decides whether fossil support "
             "rows are also capped to neutral (all but wild_or_human). The bundled "
             "list also covers 19 crops (Zea mays, Triticum aestivum, Oryza sativa, ...) and "
             "Equus ferus. On by default.",
    )
    p.add_argument(
        "--no-never-implausible", action="store_false", dest="never_implausible", default=True,
        help="Turn the never-implausible exemptions off entirely (Homo sapiens and "
             "domesticates can then receive implausible_fossil_range verdicts like any taxon).",
    )
    p.add_argument(
        "--captive-prone", default=None, dest="captive_prone_path", metavar="FILE",
        help="Replace the bundled captive/cultivated-prone list (zoo megafauna, penguins, "
             "macaws, some cockatoos, flamingo and peafowl species, widely planted ornamental/"
             "forestry taxa such as Ginkgo, Cotoneaster, Buddleja davidii; src/fillet/data/"
             "plausibility/captive_prone.tsv; columns taxon, rank, reason, note) with your own "
             "TSV. Support of a listed taxon (or descendant) that rests on modern GBIF "
             "observations or pollen alone is capped neutral (neutral_captive_prone, weight "
             "1.0, no eco_support); real fossil/archaeological support and verdicts are "
             "unchanged. --plausible-taxa / --plausible-taxon bypass the list. On by default.",
    )
    p.add_argument(
        "--no-captive-prone", action="store_false", dest="captive_prone", default=True,
        help="Turn the captive/cultivated-prone cap off entirely.",
    )


def add_simulation_args(p: argparse.ArgumentParser) -> None:
    """--simulation and its supporting flags, shared by classify/metagenome/batch/bmet.

    See 'fillet score-simulation' for the standalone post-hoc form of the same
    scoring, and fillet.simulation's module docstring for the ART/gargammel
    ground-truth mechanism.
    """
    p.add_argument(
        "--simulation", action="store_true", default=False,
        help="Grade this run's own calls against ART/gargammel simulation ground truth "
             "(auto-recovered from read IDs -- no manual per-species read-count file "
             "needed) and write {prefix}.simulation_reads.tsv/.simulation_summary.tsv "
             "alongside the usual outputs. Requires --simulation-nt-index and/or "
             "--simulation-ground-truth-manifest. See "
             "'fillet score-simulation' to run this later against an existing run instead.",
    )
    p.add_argument(
        "--simulation-nt-index", dest="sim_nt_index", default=None, metavar="FILE",
        help="Path to the NT accession index (nt_accession_index.tsv.gz, built by "
             "'fillet build-nt-index') used by --simulation to resolve each read's true "
             "source accession to a taxid. At least one of this or "
             "--simulation-ground-truth-manifest is required when --simulation is set.",
    )
    p.add_argument(
        "--simulation-ground-truth-manifest", dest="sim_manifest", default=None, metavar="FILE",
        help="Offline, index-independent alternative (or supplement) to "
             "--simulation-nt-index: a CSV/TSV mapping simulated-read accessions to "
             "their true taxid and/or species name, for when a simulation's original "
             "reference accessions (e.g. WGS-contig genomes fetched directly from NCBI "
             "at build time) have since fallen out of the current NT snapshot. Tried "
             "AFTER the NT index, only for accessions the index couldn't resolve. "
             "Column names are auto-detected case-insensitively (accession/acc/...; "
             "taxid/tax_id/...; species/spp/name/...) -- see "
             "fillet.simulation.load_ground_truth_manifest. STRONGLY RECOMMENDED: include "
             "an explicit 'taxid' column -- it is used in preference to the species name, "
             "which can fail to resolve (synonyms/renamed taxa). Accessions are matched "
             "tolerant of version suffixes and the RefSeq NZ_ prefix.",
    )
    p.add_argument(
        "--simulation-min-resolution-fraction", dest="sim_min_resolution_fraction",
        type=float, default=0.5, metavar="FRACTION",
        help="Minimum fraction of read-header accessions that must resolve to a taxid "
             "before --simulation's ground truth is trusted (default: 0.5). See "
             "'fillet score-simulation --help' for why this exists.",
    )
    p.add_argument(
        "--simulation-strict", dest="sim_strict", action="store_true", default=False,
        help="Treat any reference accession/species in the ground truth that cannot be "
             "resolved to a taxid as a failure instead of a warning. Fatal up front, "
             "before any alignment/classification, against the ground-truth manifest "
             "(also for an accession listed twice with conflicting truth). At scoring "
             "time finished work is never thrown away: each sample's outputs and .fillet "
             "are still written, the unresolved truth is listed in "
             "{prefix}.simulation_unresolved_truth.tsv, and the run exits non-zero once "
             "every sample has finished. Without it, unresolved accessions are excluded "
             "from scoring with a loud WARNING and listed in that file.",
    )
    p.add_argument(
        "--simulation-metadata", dest="sim_metadata_file", default=None, metavar="FILE",
        help="Optional descriptive context for this simulated run (damage/fragment-"
             "length params, sequencing read length, simulated age, tool, or any "
             "free-form note) carried through into the .fillet database and GUI "
             "alongside the scores -- never used in scoring itself. 2-column TSV: "
             "one 'key<TAB>value' per line ('#' comments allowed). See "
             "fillet.simulation.SIMULATION_METADATA_FIELDS for the recognized "
             "structured keys (matching gargammel's own CLI parameter names); any "
             "other key is accepted too as free-form context.",
    )


def add_benchmark_args(p: argparse.ArgumentParser) -> None:
    """--benchmark and its supporting flags. Wired into `fillet batch`
    (per-top-level-phase granularity) and `fillet classify` (coarse:
    read+classify / summarize+deconvolve / write-reports steps). `fillet
    metagenome` routes through the same `run_pipeline()` engine as `fillet
    batch` (see cmd_metagenome), so it gets the same real per-step
    resolution `fillet batch` does, not a coarse single step. `fillet
    batch-metagenome` has mixed granularity:
    Phase 1 screening and Phase 2 shared-DB-build are sequential and get real
    per-step/per-group resolution; Phase 3 align+classify runs samples
    CONCURRENTLY via ThreadPoolExecutor, which the tracker's single-current-
    step design can't safely attribute per-sample, so it's tracked as ONE
    coarse step covering the whole concurrent phase -- see
    run_batch_metagenome_pipeline). See fillet.benchmarking's module
    docstring for the in-process CPU/RAM/I/O/wall-time tracker this enables
    (BenchMark-CSV-schema-compatible, no external screen/daemon needed).
    """
    p.add_argument(
        "--benchmark", action="store_true", default=False,
        help="Track CPU/RAM/disk-I/O/wall-time per pipeline step (in-process, no "
             "external tool needed) and write a BenchMark-schema-compatible CSV "
             "at {outdir}/Benchmarks/benchmark.csv (override with --benchmark-output). "
             "Opt-in only -- zero overhead when unused.",
    )
    p.add_argument(
        "--benchmark-output", dest="benchmark_output", default=None, metavar="PATH",
        help="Path for the --benchmark CSV (default: {outdir}/Benchmarks/benchmark.csv).",
    )


def add_read_ledger_args(p: argparse.ArgumentParser) -> None:
    """--read-ledger and its supporting flags, shared by metagenome/batch/
    batch-metagenome. ON by default (compact tier); --read-ledger off opts out.
    See FILLET_READ_FATE_LEDGER_PLAN.md."""
    p.add_argument(
        "--read-ledger", choices=["off", "compact", "full"], default="compact",
        dest="read_ledger",
        help="Per-read read-fate ledger (one row per input read, spanning "
             "preprocessing -> screening -> alignment -> hit filtering -> RELIC-LCA -> "
             "post-classification filters) written to Analyses/<sample>/"
             "<sample>.read_ledger.csv.gz alongside read_fate_report.txt. 'compact' "
             "(DEFAULT: ~64 columns, no raw alignment evidence; a few minutes and <200 MB "
             "RAM per ~1M reads, ~4.4GB gz at 50M reads), 'full' (adds the tree-walk trace "
             "and per-hit evidence JSON -- ~7x larger gzipped) or 'off' (explicit opt-out). "
             "The ledger carries both the RAW taxon (assigned_*) and the FINAL taxon (final_*, "
             "was_filtered, filter_reason: a taxon removed by a composite-authenticity/"
             "stacking filter is rolled up to its nearest surviving ancestor, "
             "final_fate=assigned_rolled_up). Keeping it on (the default) also enables the "
             "reads-that-never-aligned population and the per-read preprocessing tracking "
             "(real adapter/dedup drop TSVs, read_origin.tsv) the ledger needs. See CHANGELOG.md.",
    )
    p.add_argument(
        "--read-ledger-format", choices=["csv.gz", "tsv.gz", "csv", "tsv"], default="csv.gz",
        dest="read_ledger_format",
        help="Ledger file format/compression (default: csv.gz).",
    )
    p.add_argument(
        "--read-ledger-in-db", action="store_true", default=False,
        dest="read_ledger_in_db",
        help="Also write the full ledger into the .fillet SQLite database (random-access "
             "GUI drill-down), not just the manifest. Off by default -- .fillet is the "
             "shareable/GUI artifact; a multi-GB ledger inside it is hostile to "
             "'fillet compress' and collaborators.",
    )


_QUICK_LCA_CLI_DEFAULTS: Dict[str, Any] = {
    # min_composite_authenticity: applied by default in all CLI runs. Filters
    # out low-confidence taxon calls without losing true positives in
    # validation testing.
    # Override with --min-composite-authenticity 0 to disable.
    "min_composite_authenticity": 0.20,
}

# One-liner help text for each QUICK_LCA_FLAGS entry, keyed by its config `key`
# (third tuple element), EXCEPT min_composite_authenticity -- that one already
# gets its help text generated below from _QUICK_LCA_CLI_DEFAULTS since its
# CLI-visible default differs from its library default. Defaults quoted here
# are relic_lca.py's own internal defaults (see its RelicLCAClassifier.__init__
# / summarize_assignments config-reading code) -- keep in sync if those change.
_QUICK_LCA_HELP: Dict[str, str] = {
    # hit_filters
    "min_bitscore": "Minimum LAST/BLAST bitscore for a hit to be kept before RELIC-LCA classification (library/code default: 0 = no filter, but default_config.toml sets 40.0, so real-world behavior is always the 40.0 floor unless explicitly overridden).",
    "max_evalue": "Maximum e-value for a hit to be kept (library/code default: effectively unlimited, ~1e99 = no filter, but default_config.toml sets 1e-5, a strict filter, so real-world behavior is always 1e-5 unless explicitly overridden).",
    "min_aln_len": "Minimum alignment length (bp) for a hit to be kept (library/code default: 0 = no filter, but default_config.toml sets 24, so real-world behavior is always the 24bp floor unless explicitly overridden).",
    "min_pident": "Minimum percent identity for a hit to be kept (library/code default: 0 = no filter, but default_config.toml sets 80.0, so real-world behavior is always the 80.0 floor unless explicitly overridden).",
    "min_qcov": "Minimum query coverage (fraction of read length aligned) for a hit to be kept (library default: 0.0 = no filter).",
    "min_read_len": "Minimum read length (bp) for a read to be classified (library/code default: 0 = no filter, but default_config.toml sets 24, so real-world behavior is always the 24bp floor unless explicitly overridden).",
    "max_read_len": "Maximum read length (bp) for a read to be classified; 0 = no limit (library default: 0).",
    "top_bitscore_fraction": "Keep only hits within this fraction of each read's best bitscore (library default: 0.80).",
    "max_hits_per_read": "Maximum number of candidate hits kept per read after filtering (library default: 5000).",
    "max_hits_per_taxon": "Maximum hits per read kept per taxid, applied before the genus/family caps below; 0 = disabled (library default: 0, per default_config.toml -- the classifier's own internal fallback if this key were omitted entirely is 1, but the shipped config always sets it, so real-world behavior is always the 0/disabled default unless explicitly overridden).",
    "max_hits_per_genus": "Hard cap on hits per read kept per genus; 0 = disabled (library default: 1).",
    "max_hits_per_family": "Hard cap on hits per read kept per family; 0 = disabled (library default: 0, opt-in).",
    # assignment
    "min_node_posterior": "Minimum EM posterior probability required to accept a taxonomy node (library default: 0.65; superorder/order ranks default stricter at 0.90/0.85 unless overridden).",
    "min_posterior_margin": "Minimum posterior margin between the best and next-best candidate node for a confident call (library default: 0.10).",
    "min_posterior_family": "Override --min-node-posterior specifically for family-rank calls (library/code default: unset, falls back to --min-node-posterior, but default_config.toml sets 0.66, so real-world behavior is always the 0.66 floor unless explicitly overridden).",
    "min_posterior_genus": "Override --min-node-posterior specifically for genus-rank calls (library/code default: unset, falls back to --min-node-posterior, but default_config.toml sets 0.72, so real-world behavior is always the 0.72 floor unless explicitly overridden).",
    "min_posterior_species": "Override --min-node-posterior specifically for species-rank calls (library/code default: unset, falls back to --min-node-posterior, but default_config.toml sets 0.78, so real-world behavior is always the 0.78 floor unless explicitly overridden).",
    "min_em_coherence_fraction": "After EM, lift reads assigned to taxa with sample support below this fraction of the dominant clade toward their common ancestor (library default: 0.0 = disabled).",
    "em_coherence_max_lca_level": "Maximum tree depth the --min-em-coherence-fraction sample-coherence lift is allowed to walk up (library default: 20).",
    "max_assignment_rank_level": "Demote assignments shallower than (above) this rank level to unclassified; 0 = disabled (library default: 0).",
    # summary
    "min_cumulative_reads_for_confident_call": "Minimum cumulative (self + descendant) reads for a taxon to count as confidently supported by several soft warnings/filters below (library default: 3).",
    "min_best_reference_breadth_for_confident_call": "Best-reference genome-breadth floor below which a taxon is flagged 'low_reference_breadth' (soft warning only, not a hard filter); library default: 0.0 = disabled.",
    "max_top_locus_fraction": "Stack-concentration threshold above which a taxon is flagged 'stacked_locus_warning' (soft warning only); library default: 0.80.",
    "max_stack_concentration_filter": "Hard filter: remove taxa whose stack_concentration (peak read depth ÷ evidence reads) is at or above this value -- the fingerprint of conserved-locus stacking FPs (library default: 1.01 = disabled).",
    "max_stack_concentration_filter_eukaryotes": "Hard filter for eukaryote-kingdom taxa: remove those with stack_concentration at or above this value AND low window coverage (see --max-eukaryote-stacking-windows); library default: 0.93 (on by default). 0 = disabled.",
    "max_stack_concentration_filter_eukaryotes_max_windows": "Companion mean-windows-per-ref threshold for --max-stack-concentration-filter-eukaryotes (library default: 3.0).",
    "min_unique_references_for_species": "Hard filter: demote species/subspecies-rank calls backed by fewer than this many distinct reference accessions to their parent (library default: 0 = disabled; recommended: 2).",
    "min_mean_windows_per_ref": "Hard filter: remove taxa whose reads cover fewer than this many distinct 50bp genomic windows per reference accession on average (library default: 0.0 = disabled).",
    "windows_rank_promote_threshold": "Soft rank-promotion threshold: zero the direct reads of taxa below this mean-windows-per-ref so they float up to the nearest surviving ancestor instead of being hard-removed (library default: 1.2). Pass 0 to disable.",
    "max_per_ref_ses_filter": "Hard filter: per-accession stack-excess-score cap, catching stacking that a global SES check would dilute across clean accessions (library default: 0.0 = disabled).",
    "max_stack_excess_score_filter": "Hard filter: remove taxa with a global stack_excess_score above this value (library default: 0.0 = disabled; suggested 2000 for bacteria-heavy scenarios).",
    "ses_combined_filter": "Hard filter for bacteria-only datasets: remove taxa with stack_excess_score above this AND mean_windows_per_ref below --ses-combined-max-windows (library default: 0.0 = disabled). UNSAFE for datasets expecting large-genome eukaryote targets -- see relic_lca.py.",
    "ses_combined_max_windows_per_ref": "Companion mean-windows-per-ref threshold for --ses-combined-filter (library default: 5.0).",
    "min_reads_fungi": "Minimum cumulative reads for fungi/protist (short-reference) kingdom taxa, which lack the stacking/SES secondary quality gates (library default: falls back to --min-cumulative-reads).",
    "composite_damage_weight_fungi": "Weight of the damage term within composite_authenticity for the fungi/eukaryota bucket (includes protists) (library default: 1.0, same full weight as other kingdoms). Lowering it RAISES the composite for such taxa and makes them pass the gate more easily (FP-permissive); not validated, leave at 1.0 unless calibrated.",
    "incongruent_dominant_fraction": "Minimum fraction of a sample's direct reads a family/order must hold to count as 'dominant' when flagging phylogenetically-incongruent low-count taxa (library default: 0.01).",
    "min_confident_read_fraction": "Hard filter at genus/species rank only: remove taxa where fewer than this fraction of direct reads are free of the conflicted_cross_clade flag (library default: 1.0 = disabled; suggested 0.15).",
    "min_direct_reads_for_output": "Suppress non-ancestor taxa called with fewer than this many direct reads from the output; ancestor/passthrough rows are always kept (library default: 5).",
    "composite_version": "Which composite_authenticity formula gates the composite filter: 'hybrid_above_genus' (default, default_config.toml: remove a taxon if v1 is below --min-composite-authenticity OR, for taxa above genus rank only, v2 is below --min-composite-authenticity-v2 (nodes with a live descendant) / --min-composite-authenticity-v2-leaf (last-surviving nodes); species/genus-rank taxa are judged by v1 alone, so a species/genus call that v1 keeps is never removed), '1' (v1 only, the previous default) or 'hybrid' (v1 OR v2 at every rank; also removes correct species-level calls, not recommended). composite_authenticity_v2 is always computed and reported; this flag only controls whether it also gates the filter.",
    "min_composite_authenticity_v2": "v2 threshold for 'hybrid'/'hybrid_above_genus' --composite-version modes only (ignored for '1' and for an unrecognized value); default 0.50 (default_config.toml and library fallback). Under 'hybrid_above_genus' it governs INTERNAL above-genus nodes (those with a live descendant); see --min-composite-authenticity-v2-leaf for last-surviving nodes. 0 switches the v2 side off.",
    "min_composite_authenticity_v2_leaf": "'hybrid_above_genus' --composite-version mode only (ignored otherwise): v2 threshold for a last-surviving ('leaf') above-genus node, one with no live descendant, where removal would make its whole clade unreportable rather than merely coarsening that node's own reads. Default 0.35 (default_config.toml; validated pairing with --min-composite-authenticity-v2 0.50); keep it at or below --min-composite-authenticity-v2. If a config omits it, the library uses the lower of 0.35 and the v2 threshold.",
    # damage
    "damage_mode": "Damage-aware scoring mode: 'ancient' always applies the taxon-damage-likelihood weighting, 'auto' (library default) applies it only to samples auto-detected as ancient, anything else disables it.",
    "taxon_damage_likelihood_weight": "Weight applied to the per-taxon damage-likelihood-ratio term during scoring (library default: 0.0 = disabled).",
    # weights
    "regional_prior": "Weight applied to the regional ecological-plausibility prior from --regional-taxa during scoring (library/code default: 0.0 = disabled, but default_config.toml sets 0.5, so real-world behavior always applies this weight whenever --regional-taxa data is also supplied, unless explicitly overridden).",
}


def add_lca_override_args(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("quick RELIC-LCA overrides", "Override common config values from the command line. These are base/floor settings; RELIC-LCA still scores evidence continuously and can stop at a stable ancestor rather than forcing a brittle species call.")
    for flag, _section, key, caster in QUICK_LCA_FLAGS:
        arg_name = flag
        cli_default = _QUICK_LCA_CLI_DEFAULTS.get(key, None)
        kwargs = {"dest": key, "default": cli_default}
        if caster is int:
            kwargs["type"] = int
        elif caster is float:
            kwargs["type"] = float
        else:
            kwargs["type"] = str
        if key in _QUICK_LCA_CLI_DEFAULTS:
            # This flag's CLI-visible default differs from relic_lca.py's own
            # internal code default (0.0, unchanged -- only CLI invocations get
            # the stricter value) -- `--help` would otherwise show no default at
            # all, silently hiding the fact that a filter is active for CLI runs
            # even though the library itself defaults to off.
            kwargs["help"] = (
                f"(CLI default: {cli_default}; library/code default remains 0.0 -- "
                f"only `fillet` CLI invocations apply {cli_default} automatically). "
                f"Pass 0 to disable the v1 side; under the default --composite-version "
                f"hybrid_above_genus the v2 side for taxa above genus rank stays active "
                f"(also pass --min-composite-authenticity-v2 0, or --composite-version 1, "
                f"to switch it off)."
            )
        elif key in _QUICK_LCA_HELP:
            kwargs["help"] = _QUICK_LCA_HELP[key]
        if key == "composite_version":
            # A typo here (e.g. "hybrid-above-genus", trailing whitespace) would
            # otherwise silently fall through to '1'-only behaviour deep inside
            # summarize_assignments() with no warning, including silently ignoring
            # --min-composite-authenticity-v2 -- found by independent adversarial
            # review, 2026-10-13. Reject it at the CLI boundary instead.
            kwargs["choices"] = ["1", "hybrid", "hybrid_above_genus"]
        g.add_argument(arg_name, **kwargs)
    # Boolean flag: graduated cross-clade penalty (on by default)
    g.add_argument(
        "--no-cross-clade-graduated",
        dest="cross_clade_graduated_off",
        action="store_true",
        default=False,
        help=(
            "Disable graduated cross-clade penalty and revert to the original "
            "binary threshold + flat factor (cross_clade_hit_penalty)."
        ),
    )
    g.add_argument(
        "--no-t1-guard",
        dest="t1_guard_off",
        action="store_true",
        default=False,
        help=(
            "Switch off the T1 guard (default on): a species-level row that would be tier 1 is otherwise capped at "
            "tier 2 when its only regional support is genus-level or a same-family sister has >= 20x its reads and "
            "longer fragments. Changes only the evidence tier shown, never read assignments. "
            "Config: [authenticity] c6_t1_guard."
        ),
    )
    g.add_argument(
        "--suppress-unclassified-nodes",
        dest="suppress_unclassified_nodes",
        action="store_true",
        default=False,
        help=(
            "Remove NCBI taxonomy bucket nodes from output: 'X (in: Y)', "
            "'uncultured X', 'environmental samples', 'unclassified sequences'. "
            "These are never informative target taxa."
        ),
    )


def apply_config_overrides(cfg: Dict, args: argparse.Namespace) -> Dict:
    for _flag, section, key, _caster in QUICK_LCA_FLAGS:
        val = getattr(args, key, None)
        if val is not None:
            cfg.setdefault(section, {})[key] = val
    if getattr(args, "cross_clade_graduated_off", False):
        cfg.setdefault("weights", {})["cross_clade_graduated"] = False
    if getattr(args, "suppress_unclassified_nodes", False):
        cfg.setdefault("summary", {})["suppress_unclassified_nodes"] = True
    if getattr(args, "t1_guard_off", False):
        cfg.setdefault("authenticity", {})["c6_t1_guard"] = False
    return cfg


def apply_mode_profile(cfg: Dict, mode: Optional[str]) -> Dict:
    """Merge per-mode default parameters into *cfg* (in-place).

    Profile values only fill keys that are not already set by the user's TOML
    config, so explicit TOML settings always take priority over mode defaults.
    CLI flags applied after this call (via apply_config_overrides) will override
    both profile and TOML values.
    """
    if not mode or mode == "auto":
        return cfg
    from .data.mode_profiles import MODE_PROFILES
    profile = MODE_PROFILES.get(mode, {})
    for section, values in profile.items():
        cfg.setdefault(section, {})
        for k, v in values.items():
            cfg[section].setdefault(k, v)
    return cfg


def _cli_default_classifier_config() -> Dict:
    """Build a RelicLCAClassifier config matching a plain (no-flags) CLI run.

    Every real ``fillet classify``/``metagenome``/``batch`` invocation builds
    its config via ``load_config()`` (default_config.toml) then layers
    ``apply_mode_profile()`` and ``apply_config_overrides()`` on top -- the
    latter is what applies the CLI-only ``min_composite_authenticity=0.20``
    default (relic_lca.py's own library default remains 0.0/no-filtering, and
    default_config.toml itself has no min_composite_authenticity key at all).
    Callers that build a RelicLCAClassifier outside a real CLI invocation
    (e.g. the GUI merge dialog, or the multi-sample merge functions) need
    this exact config, not an empty ``{}``/the bare library defaults, or
    their output silently uses unfiltered defaults that don't match what a
    real CLI run on the same data would have used. Reusing the real CLI
    functions here (rather than hand-duplicating the defaults) keeps this in
    sync if those defaults ever change.
    """
    import argparse as _argparse

    from .config import load_config

    args = _argparse.Namespace()
    for _flag, _section, key, _caster in QUICK_LCA_FLAGS:
        setattr(args, key, _QUICK_LCA_CLI_DEFAULTS.get(key, None))
    args.cross_clade_graduated_off = False
    args.t1_guard_off = False
    args.suppress_unclassified_nodes = False

    cfg = load_config(None)
    cfg = apply_mode_profile(cfg, "auto")
    cfg = apply_config_overrides(cfg, args)
    return cfg


# The metagenome/batch/batch-metagenome pipelines always align with LAST and
# keep raw MAF output (metagenome.py passes aligner="last",
# last_output_format="maf"), so neither BLASTN's -evalue nor the
# blasttab-path max_target_seqs cap in align.py ever applies there; the only
# place max_target_seqs acts is builddb.merge_chunked_mafs().
_PIPELINE_EVALUE_HELP = (
    "BLASTN e-value threshold (default: 1e-5). This pipeline always aligns with LAST, so "
    "the value has no effect on alignment; it is only recorded in the run's parameters. "
    "Use --last-min-score to tighten LAST alignments."
)
_PIPELINE_MAX_TARGET_SEQS_HELP = (
    "Maximum alignments kept per read (default: 2000). This pipeline keeps LAST's MAF "
    "output, so the cap does not limit lastal itself: it applies only when the per-chunk "
    "MAFs of a chunked LAST DB are merged (top N per read by score). With a single, "
    "non-chunked LAST DB (e.g. --no-chunked-db) it has no effect."
)
def _runtime_cache_settings(args: argparse.Namespace) -> Tuple[bool, str]:
    """``(release_kraken_cache, prewarm_last_db)``: --keep-kraken-cached / --prewarm-last-db, else the [runtime]
    section of the config, else release on / pre-warm off."""
    return _dbcache.runtime_settings(
        keep_kraken_cached=getattr(args, "keep_kraken_cached", False),
        prewarm_last_db=getattr(args, "prewarm_last_db", None),
        config_path=getattr(args, "config", None),
    )


_KEEP_KRAKEN_CACHED_HELP = (
    "Keep the Kraken screening database in the operating system's page cache after screening has "
    "finished (default: it is released, so the memory is free for the alignment database; Linux only, "
    "no effect elsewhere). Does not change any result. Config key: [runtime] release_kraken_cache."
)
_PREWARM_LAST_DB_HELP = (
    "Read the LAST alignment database into memory with one sequential pass (in a background thread) "
    "before alignment: off, on, or auto (on only when the database folder is on a network file system "
    "and less than about 90%% resident). Helps when the database is memory-mapped from network storage. "
    "Does not change any result (default: off). Config key: [runtime] prewarm_last_db."
)


_LAST_M_HELP = (
    "Max initial seed matches per query position (lastal -m; default: 1000). LAST's own default "
    "is 10, which can silently exclude a read's own correct-species candidate at conserved loci "
    "shared by many congeners before it reaches classification; the higher value markedly reduces "
    "false positives at no recall cost on validation data. Pass --last-m 10 to restore LAST's "
    "behaviour. Values of 10000 or more may help with very small reference sets (for example "
    "organelle-only); they are not validated for larger databases."
)

_TOP_EPILOG = """\
Quick start:
  fillet wizard                       prepare a run step by step (window; --text for a terminal version)
  fillet run --profile P.fillet_run.toml --check     validate a saved wizard profile without a window
  fillet download-nt / update-taxonomy / build-kraken-db   set up the three databases (one time)
  fillet batch --metadata sheet.tsv ...              screen, align and classify a whole sequencing batch
  fillet metagenome ...               the same pipeline for one sample
  fillet classify --input hits.tsv ...               classify existing BLAST/LAST tabular alignments
  fillet gui RESULT.fillet            browse results (tree, authenticity, damage, coverage, plausibility)
  fillet batch-status --outdir DIR    progress of a running or finished batch
  fillet db list                      databases registered on this computer

Run 'fillet COMMAND -h' for the options of one command. Documentation: README.md, FILLET_MANUAL.md and
docs/ (INSTALLATION.md, GETTING_STARTED.md, WIZARD.md, READING_RESULTS.md, OUTPUT_STRUCTURE.md, OPTIONS_REFERENCE.md).
"""


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="fillet",
        description="Fillet: independent RELIC-LCA classifier + MEGAN-like browser for TackleBox.",
        epilog=_TOP_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--version", action="version", version=f"Fillet {__version__}")
    sub = p.add_subparsers(dest="cmd")

    c = sub.add_parser(
        "classify", help="Classify BLAST/LAST-like tabular alignments with RELIC-LCA.",
        description="Classify reads from existing BLAST outfmt6 / LAST blasttab alignments with RELIC-LCA "
                    "(damage-aware, EM-refined lowest-common-ancestor assignment). Writes the read assignment "
                    "and taxon summary tables, per-taxon evidence tiers (T1 to T6) and a .fillet database for the "
                    "GUI. Use 'fillet metagenome' or 'fillet batch' to also do screening and alignment.",
    )
    c.add_argument("--input", nargs="+", required=True, help="One or more BLAST outfmt6/LAST blasttab files.")
    c.add_argument("--sample-id", nargs="+", help="Sample IDs matching --input. If omitted, inferred from filenames.")
    c.add_argument("--columns", default=None, help="Column names for tabular input. Default expects Fillet BLAST fields; standard 12-col BLAST also works.")
    c.add_argument("--query-fasta", nargs="+", help="Optional FASTA files matching --input; enables read length, query coverage, and embedded sequence inspection.")
    c.add_argument("--acc2taxid", help="Optional accession-to-taxid map for inputs lacking staxids, e.g. LAST blasttab.")
    add_taxonomy_args(c, required=True)
    # For a stand-alone classify run this flag DECLARES how the input alignments were made
    # (whole-read lastal -T 1, the default everywhere, or local -T 0 via --no-last-whole-read);
    # it selects the composite-v2 damage anchor (see _resolve_composite_v2_damage_anchor).
    _add_last_whole_read_arg(c)
    c.add_argument("--sample-sheet", help="Optional CSV/TSV/XLSX with sample_id and role: sample, negative, positive, environmental.")
    c.add_argument("--regional-taxa", help="Optional CSV/TSV/XLSX regional taxa/prior table keyed by taxid or name "
                                           "(e.g. from 'fillet plausibility'). Rows match by taxid first; a row "
                                           "matched by name must be the same taxon (taxid, or kingdom/phylum), so "
                                           "homonyms such as the plant and bird genera Morus never share a row. "
                                           "Which tiers give eco_support is set by [summary] eco_support_min_tier "
                                           "in --config (native / nearby (default) / broad).")
    c.add_argument("--contaminants-file", dest="contaminants_file", default=None,
                   help="Optional list of contaminant taxids/names (one per line or TSV with taxid column). "
                        "Matching taxa get a 'user_contaminant' quality flag in all outputs.")
    c.add_argument("--palynology-table", dest="palynology_table", default=None,
                   help="Optional palynology/pollen taxid table (TSV/CSV/XLSX or plain taxid list). "
                        "Matching taxa get 'pal_support' flag and contribute to the evidence tier.")
    c.add_argument("--fossil-table", dest="fossil_table", default=None,
                   help="Optional fossil occurrence table (TSV/CSV/XLSX or plain taxid list). "
                        "Matching taxa get 'fos_support' flag and contribute to the evidence tier.")
    c.add_argument("--depth-file", dest="depth_file", default=None,
                   help="TSV with columns sample_id and total_reads for RPM normalization. "
                        "If omitted, total reads are inferred from the alignment input.")
    c.add_argument("--reroute-taxid", dest="reroute_taxids", action="append", default=[], metavar="SRC[:DST]",
                   help="After classification, reassign all reads at SRC taxid to DST taxid (or SRC's parent if DST "
                        "omitted). Can be specified multiple times.")
    c.add_argument("--config", help="Optional TOML config overriding defaults.")
    c.add_argument("--outdir", required=True, help="Output directory.")
    c.add_argument("--prefix", default="fillet", help="Output filename prefix.")
    c.add_argument("--max-viewer-reads", type=int, default=5000, help="Max read examples embedded in standalone HTML viewer.")
    c.add_argument("--no-viewer", action="store_true", help="Skip HTML viewer generation.")
    c.add_argument("--sqlite-viewer", action="store_true", default=True, help="Write a SQLite-backed viewer database for large projects (default: on).")
    c.add_argument("--no-sqlite-viewer", dest="sqlite_viewer", action="store_false", help="Do not write the SQLite viewer database.")
    c.add_argument("--em-iterations", type=int, default=1, dest="em_iterations",
                   help="Number of sample-level EM refinement passes (default: 1). "
                        "Set to 0 to disable. EM redistributes ambiguous reads toward "
                        "taxa already supported by other reads in the same sample. "
                        "Damage-aware scoring (damage.damage_mode='auto') is unaffected "
                        "either way -- it runs via a bounded pre-pass antiquity probe "
                        "independent of em_iterations; 0 only turns off the ambiguous-read "
                        "refinement pass, not damage awareness.")
    c.add_argument("--dirichlet-alpha", type=float, default=0.0, dest="dirichlet_alpha",
                   metavar="ALPHA",
                   help="[Experimental] Dirichlet pseudocount for EM shrinkage. "
                        "Taxa with fewer weighted reads than ALPHA receive no EM boost, "
                        "suppressing false-positive feedback from spurious assignments. "
                        "0.0 = disabled (default). Recommended: 0.5.")
    c.add_argument("--emit-unaligned-reads", action="store_true", dest="emit_unaligned_reads",
                   help="Emit a read_assignments.tsv row (status unclassified:no_alignment) for every "
                        "--query-fasta read that never appears in the alignment input at all, instead "
                        "of silently omitting it. Closes a real gap: on real aDNA samples this invisible "
                        "population has measured at 10-22%% of all preprocessed reads. Requires "
                        "--query-fasta (the full read population is only known from the FASTA, not the "
                        "alignment file). Changes reads_unassigned/pct_assigned since previously-invisible "
                        "reads are now counted; default off to keep those numbers comparable to prior runs.")
    c.add_argument("--damage-weight", type=float, default=0.0, dest="damage_weight",
                   metavar="W",
                   help="[Experimental] Weight for damage-integrated likelihood scoring. "
                        "Re-scores ambiguous reads using a binomial LR: "
                        "P(damage|ancient_taxon) / P(damage|modern). "
                        "Requires qseq/sseq alignment columns (LAST output). "
                        "0.0 = disabled (default). Recommended: 0.3.")
    c.add_argument("--no-deconvolve", action="store_true", dest="no_deconvolve",
                   help="Skip within-clade Bayesian deconvolution step.")
    c.add_argument("--no-supplementary-report", action="store_true", dest="no_supplementary_report",
                   help="Skip auto-generating {prefix}.supplementary_report.tsv/.xlsx (written by "
                        "default alongside taxon_summary.tsv). Use 'fillet supplementary-report' "
                        "to generate it later for an existing .fillet file.")
    add_simulation_args(c)
    add_benchmark_args(c)
    c.add_argument("--no-damage-plots", action="store_true", dest="no_damage_plots",
                   help="Skip auto-generating mapDamage-style smile+fragment-length-distribution "
                        "plots for the top authenticated taxa (written by default to "
                        "{prefix}_damage_plots.pdf/.png). See --damage-plots-top-n/--damage-plots-max-tier.")
    from .export_theme import add_cli_flag as _add_export_theme_flag_c
    _add_export_theme_flag_c(c)
    c.add_argument("--damage-plots-top-n", type=int, default=20, dest="damage_plots_top_n",
                   metavar="N", help="Number of top taxa to plot (default: 20).")
    c.add_argument("--damage-plots-max-tier", type=int, default=3, dest="damage_plots_max_tier",
                   metavar="TIER", help="Only plot taxa with authenticity_tier <= TIER (default: 3).")
    _add_output_structure_flags(c)
    c.add_argument("--no-legacy-final-classifications", action="store_true",
                   dest="no_legacy_final_classifications",
                   help="Do not also write the legacy-named {prefix}.final_classifications.tsv copy "
                        "(kept for one release; the file is {prefix}.FINAL_read_classifications.tsv).")
    c.add_argument("--mini-db", action="store_true", dest="mini_db",
                   help="Enable per-clade mini-DB enrichment during deconvolution. "
                        "Builds a targeted LAST DB for each ambiguous clade and re-aligns reads "
                        "for sharper species-level proportion estimates. Recommended for bone samples "
                        "with high endogenous content. Default: off (use 'fillet deconvolve' for "
                        "after-action deconvolution).")
    c.add_argument("--max-clade-seqs", type=int, default=5000, dest="max_clade_seqs_per_taxon",
                   metavar="N",
                   help="Max sequences/taxon for deconvolution mini-DBs (default: 5000).")
    c.add_argument("--max-clade-db-mb", type=float, default=50.0, dest="max_clade_db_mb",
                   help="Max FASTA size (MB) per mini-DB before diversity subsampling [default: 50]")
    c.add_argument("--mini-db-timeout-min", type=float, default=30.0, dest="mini_db_timeout_min",
                   help="Max minutes for mini-DB lastdb build; 0=no limit [default: 30]")
    c.add_argument("--max-parallel-mini-dbs", type=int, default=1, dest="max_parallel_mini_dbs",
                   help="Mini-DBs to build in parallel [default: 1]")
    c.add_argument("--no-curate-refs", action="store_true", dest="no_curate_refs",
                   help="Disable reference curation (length, N-content, deduplication) [default: enabled]")
    c.add_argument("--min-ref-length", type=int, default=300, dest="min_ref_length",
                   help="Minimum reference sequence length in bp; sequences shorter than this are excluded during extraction and curation (default: 300; prevents 107 bp predicted ncRNA from consuming alignment DB slots ahead of mitochondrial genomes and mRNA)")
    c.add_argument("--max-ref-n-fraction", type=float, default=0.5, dest="max_ref_n_fraction",
                   help="Maximum fraction of N/ambiguous bases in a reference sequence [default: 0.5]")
    c.add_argument("--verbose", action="store_true", help="Print classification progress details.")
    c.add_argument(
        "--mode", default="auto", dest="mode",
        choices=["auto", "bacteria-genome", "animal-mito", "plant-chloroplast", "fungi-its", "mixed"],
        help=(
            "Classification mode. Sets evidence-quality filter defaults appropriate for the "
            "reference DB type. 'bacteria-genome': whole-genome bacterial DB — enables stk "
            "filter (0.10), min-windows (2), SES+windows (40K/15), and noise-node suppression. "
            "'animal-mito'/'plant-chloroplast': organelle DB — stk filter (0.25), no SES. "
            "'fungi-its': barcode DB — relaxed stk filter (0.70). "
            "'mixed': multi-kingdom DB — noise-node suppression only. "
            "'auto' (default): no profile, use TOML config and explicit CLI flags only."
        ),
    )
    c.add_argument(
        "--blast-db-dir", dest="blast_db_dir", default=None, metavar="DIR",
        help="BLAST DB directory used to auto-discover sidecar indices (UniqWeight/barcode/"
             "gene-loci/organelle-ref) alongside --last-db-prefix. Not used to build a "
             "reference DB here -- classify reads already-aligned input via --input.",
    )
    c.add_argument(
        "--last-db-prefix", dest="last_db_prefix", default=None, metavar="PREFIX",
        help="Shared LAST DB prefix (e.g. .../shared_last_db/batch_shared) used to "
             "auto-discover sidecar indices (UniqWeight <prefix>.uniqueness.db, "
             "<prefix>.barcode_index.tsv, gene-loci, organelle-ref) the same way "
             "'fillet batch'/'fillet metagenome' do. Required for a standalone 'fillet "
             "classify' run to get barcode/gene-loci/organelle-ref auto-discovery; "
             "UniqWeight alone can still be pointed at directly via --uniqueness-index.",
    )
    c.add_argument(
        "--uniqueness-index", dest="uniqueness_index", default=None, metavar="PATH",
        help="SQLite order-diversity uniqueness index built by "
             "`tools/build_uniweight_index.py` (or auto-built alongside the LAST DB as "
             "<last_db_prefix>.uniqueness.db). Auto-discovered from --last-db-prefix if not "
             "provided. Do NOT pass nt_accession_index.tsv.gz -- that is a separate, "
             "plain-gzip accession-to-genome-size lookup, not a uniqueness index; passing it "
             "here will not enable UniqWeight. "
             "Applies UniqWeight: per-alignment uniqueness weights reduce false positives from "
             "conserved loci shared across many taxa (e.g. plant cp genes, rRNA).",
    )
    c.add_argument(
        "--uniqweight", "--uniweight", dest="no_uniweight", action="store_false", default=False,
        help="Enable UniqWeight per-alignment uniqueness weighting (default; reduces "
             "conserved-locus FPs when a uniqueness index is available; degrades gracefully "
             "to disabled if no index is found).",
    )
    c.add_argument(
        "--no-uniqweight", "--no-uniweight", dest="no_uniweight", action="store_true",
        help="Disable UniqWeight. Enabled by default.",
    )
    add_lca_override_args(c)

    v = sub.add_parser("view", help="Build/rebuild the standalone HTML viewer from Fillet output TSVs.")
    v.add_argument("--assignments", required=True, help="Read assignment TSV from fillet classify.")
    v.add_argument("--summary", required=True, help="Taxon summary TSV from fillet classify.")
    add_taxonomy_args(v, required=True)
    v.add_argument("--out-html", required=True, help="Path of the standalone HTML viewer to write.")
    v.add_argument("--max-viewer-reads", type=int, default=5000,
                   help="Max read examples embedded in the standalone HTML viewer (default: 5000).")
    v.add_argument("--out-sqlite", help="Optional path to also write a SQLite-backed viewer database.")

    i = sub.add_parser(
        "init", help="Create a runnable skeleton directory with config and sample sheets.",
        description="Create a directory containing an example configuration file and sample sheets to edit.",
    )
    i.add_argument("--outdir", required=True, help="Directory to create the skeleton in.")

    a = sub.add_parser("run-align", help="Restartable BLAST or LAST alignment wrapper with chunks, ETA, resume, and Fillet-friendly output.")
    a.add_argument("--aligner", choices=["blast", "last"], default="blast",
                   help="Alignment engine (default: blast).")
    a.add_argument("--query", required=True, help="Input FASTA.")
    a.add_argument("--out", required=True, help="Combined output BLAST-like table.")
    a.add_argument("--workdir", help="Working directory for chunks/logs. Default: OUT.parent/fillet_align_work.")
    a.add_argument("--threads", type=int, default=_DEFAULT_THREADS,
                   help=f"CPU threads (default: {_DEFAULT_THREADS} = 80%% of available CPUs).")
    a.add_argument("--chunk-size", type=int, default=50000,
                   help="Reads per alignment chunk (default: 50000).")
    a.add_argument("--resume", action="store_true", default=True, help="Resume from completed alignment chunks (default: on).")
    a.add_argument("--no-resume", dest="resume", action="store_false", help="Rerun all chunks from scratch.")
    a.add_argument("--db", help="BLAST DB basename; required for --aligner blast.")
    a.add_argument("--task", default="blastn", choices=["blastn", "megablast"],
                   help="BLAST task (default: blastn). BLAST only.")
    a.add_argument("--evalue", default="1e-5",
                   help="BLASTN e-value threshold (default: 1e-5). BLAST only; no effect with "
                        "--aligner last.")
    a.add_argument("--max-target-seqs", type=int, default=2000,
                   help="Maximum hits kept per read (default: 2000). Applies to BLAST and to LAST "
                        "tabular output; not applied with --last-output-format maf.")
    a.add_argument("--max-hsps", type=int, default=1,
                   help="Maximum HSPs per read-subject pair (default: 1). BLAST only.")
    a.add_argument("--with-inspection-fields", type=int, default=1, help="1 includes qlen/qcovhsp/slen/qseq/sseq/stitle/btop/sstrand for the viewer.")
    a.add_argument("--last-db-prefix", help="LAST DB prefix; required for --aligner last.")
    a.add_argument("--last-train-file", help="Optional last-train model file.")
    _add_last_whole_read_arg(a)
    a.add_argument("--last-threads", type=int, help="LAST -P threads; default uses --threads.")
    a.add_argument("--last-m", type=int, default=1000, metavar="N", dest="last_m",
                   help=_LAST_M_HELP)
    a.add_argument("--last-output-format", choices=["tab", "maf"], default="tab",
                   help="'tab' (blasttab via maf-convert, default) or 'maf' (raw MAF — preserves qseq/sseq for damage detection).")

    # Back-compatible alias. It now uses the chunked/resumable BLAST engine.
    b = sub.add_parser("run-blast", help="Restartable convenience wrapper around BLASTn/megablast that writes Fillet-friendly outfmt6.")
    b.add_argument("--query", required=True, help="Input FASTA.")
    b.add_argument("--db", required=True, help="BLAST DB basename.")
    b.add_argument("--out", required=True, help="Combined output outfmt6 table.")
    b.add_argument("--workdir", help="Working directory for chunks/logs. Default: OUT.parent/fillet_blast_work.")
    b.add_argument("--task", default="blastn", choices=["blastn", "megablast"],
                   help="BLAST task (default: blastn).")
    b.add_argument("--threads", type=int, default=_DEFAULT_THREADS,
                   help=f"BLAST threads (default: {_DEFAULT_THREADS} = 80%% of available CPUs).")
    b.add_argument("--evalue", default="1e-5", help="BLASTN e-value threshold (default: 1e-5).")
    b.add_argument("--max-target-seqs", type=int, default=2000,
                   help="Maximum hits kept per read (default: 2000).")
    b.add_argument("--max-hsps", type=int, default=1,
                   help="Maximum HSPs per read-subject pair (default: 1).")
    b.add_argument("--chunk-size", type=int, default=50000,
                   help="Reads per alignment chunk (default: 50000).")
    b.add_argument("--resume", action="store_true", default=True,
                   help="Resume from completed alignment chunks (default: on).")
    b.add_argument("--no-resume", dest="resume", action="store_false",
                   help="Rerun all chunks from scratch.")
    b.add_argument("--with-inspection-fields", dest="with_inspection_fields", action="store_true", default=True, help="Include qlen/qcovhsp/slen/qseq/sseq/stitle/btop/sstrand so the GUI can show MEGAN-like pairwise read/reference alignments. Default: on.")
    b.add_argument("--no-inspection-fields", dest="with_inspection_fields", action="store_false", help="Disable qseq/sseq/stitle/BTOP output for smaller BLAST tables.")

    w = sub.add_parser("workflow", help="Run restartable BLAST/LAST on FASTA and immediately classify with RELIC-LCA/viewer outputs.")
    w.add_argument("--aligner", choices=["blast", "last"], default="blast",
                   help="Alignment engine (default: blast).")
    w.add_argument("--query", required=True, help="Input FASTA for this sample/library.")
    w.add_argument("--sample-id", required=True, help="Sample/library ID recorded in all outputs.")
    w.add_argument("--outdir", required=True, help="Output directory (created if missing).")
    w.add_argument("--prefix", default=None, help="Output prefix. Default: sample-id.")
    w.add_argument("--threads", type=int, default=_DEFAULT_THREADS,
                   help=f"CPU threads (default: {_DEFAULT_THREADS} = 80%% of available CPUs).")
    w.add_argument("--chunk-size", type=int, default=50000,
                   help="Reads per alignment chunk (default: 50000).")
    w.add_argument("--resume", action="store_true", default=True,
                   help="Resume from completed alignment chunks (default: on).")
    w.add_argument("--no-resume", dest="resume", action="store_false",
                   help="Rerun all alignment chunks from scratch.")
    w.add_argument("--db", help="BLAST DB basename; required for --aligner blast.")
    w.add_argument("--task", default="blastn", choices=["blastn", "megablast"],
                   help="BLAST task (default: blastn). BLAST only.")
    w.add_argument("--evalue", default="1e-5",
                   help="BLASTN e-value threshold (default: 1e-5). BLAST only; no effect with "
                        "--aligner last.")
    w.add_argument("--max-target-seqs", type=int, default=2000,
                   help="Maximum hits kept per read (default: 2000). Applies to BLAST and to LAST "
                        "tabular output; not applied with --last-output-format maf.")
    w.add_argument("--max-hsps", type=int, default=1,
                   help="Maximum HSPs per read-subject pair (default: 1). BLAST only.")
    w.add_argument("--last-db-prefix", help="LAST DB prefix; required for --aligner last.")
    w.add_argument("--last-train-file", help="Optional last-train model file.")
    _add_last_whole_read_arg(w)
    w.add_argument("--last-threads", type=int, help="LAST -P threads; default uses --threads.")
    w.add_argument("--last-m", type=int, default=1000, metavar="N", dest="last_m",
                   help=_LAST_M_HELP)
    w.add_argument("--last-output-format", choices=["tab", "maf"], default="tab",
                   help="'tab' (blasttab via maf-convert, default) or 'maf' (raw MAF — preserves qseq/sseq for damage detection).")
    w.add_argument("--acc2taxid", help="Optional accession-to-taxid map, required/recommended for LAST.")
    add_taxonomy_args(w, required=True)
    w.add_argument("--sample-sheet", help="Optional sample/control sheet.")
    w.add_argument("--regional-taxa", help="Optional regional/ecological prior table.")
    w.add_argument("--config", help="Optional TOML config overriding defaults.")
    w.add_argument("--max-viewer-reads", type=int, default=5000,
                   help="Max read examples embedded in standalone HTML viewer (default: 5000).")
    w.add_argument("--no-viewer", action="store_true", help="Skip HTML viewer generation.")
    w.add_argument("--sqlite-viewer", action="store_true", default=True, help="Write a SQLite-backed viewer database (default: on).")
    w.add_argument("--no-sqlite-viewer", dest="sqlite_viewer", action="store_false",
                   help="Skip writing the .fillet SQLite viewer database.")
    w.add_argument("--em-iterations", type=int, default=1, dest="em_iterations",
                   help="Number of EM refinement passes (default: 1). Set to 0 to disable "
                        "ambiguous-read refinement; damage-aware scoring is unaffected -- "
                        "see 'fillet classify --help'.")
    w.add_argument("--verbose", action="store_true", help="Print classification progress details.")
    w.add_argument("--yes", "-y", action="store_true", help="Skip the settings confirmation prompt and run immediately.")
    w.add_argument(
        "--mode", default="auto", dest="mode",
        choices=["auto", "bacteria-genome", "animal-mito", "plant-chloroplast", "fungi-its", "mixed"],
        help="Classification mode profile. See 'fillet classify --help' for details.",
    )
    w.add_argument(
        "--uniqueness-index", dest="uniqueness_index", default=None, metavar="PATH",
        help="SQLite order-diversity uniqueness index built by "
             "`tools/build_uniweight_index.py` (or auto-built alongside the LAST DB as "
             "<last_db_prefix>.uniqueness.db). Auto-discovered from --last-db-prefix if not "
             "provided. Do NOT pass nt_accession_index.tsv.gz -- that is a separate, "
             "plain-gzip accession-to-genome-size lookup, not a uniqueness index; passing it "
             "here will not enable UniqWeight. "
             "Applies UniqWeight: per-alignment uniqueness weights reduce false positives from "
             "conserved loci shared across many taxa (e.g. plant cp genes, rRNA).",
    )
    w.add_argument(
        "--uniqweight", "--uniweight", dest="no_uniweight", action="store_false", default=False,
        help="Enable UniqWeight per-alignment uniqueness weighting (default; reduces "
             "conserved-locus FPs when a uniqueness index is available; degrades gracefully "
             "to disabled if no index is found).",
    )
    w.add_argument(
        "--no-uniqweight", "--no-uniweight", dest="no_uniweight", action="store_true",
        help="Disable UniqWeight. Enabled by default.",
    )
    add_lca_override_args(w)


    # ── plot ───────────────────────────────────────────────────────────────────
    pl = sub.add_parser("plot", help="Generate publication-quality plots from taxon_summary.tsv files.")
    pl.add_argument("--input", "-i", nargs="+", required=True, metavar="TSV",
                    help="One or more taxon_summary.tsv files (from fillet classify). For --type evidence-heatmap: "
                         ".fillet files and/or a folder holding them (every sample becomes a column).")
    pl.add_argument("--type", dest="plot_type", default="bar",
                    choices=["bar", "stacked", "bubble", "heatmap", "strat", "strat-climate", "damage",
                             "evidence-heatmap"],
                    help="Plot type: bar, stacked (bar), bubble, heatmap, strat (stratigraphic), "
                         "strat-climate (strat + climate proxy), damage, evidence-heatmap (taxa x samples, one "
                         "number per cell, each cell marked with its evidence tier; reads .fillet files). "
                         "Default: bar.")
    pl.add_argument("--out", "-o", required=True, metavar="FILE",
                    help="Output file path. Extension determines format: .png or .svg. For evidence-heatmap the "
                         "extension is dropped and PDF (editable text), SVG, PNG and the TSV of the plotted "
                         "numbers are all written next to each other.")
    pl.add_argument("--tier-filter", dest="tier_filter", default=None, metavar="TIERS",
                    help="evidence-heatmap only: show only taxa that reach one of these evidence tiers in at least "
                         "one sample, and symbols only for those tiers (e.g. 1,2,3 or 1-3). Default: all tiers.")
    pl.add_argument("--cells", dest="cells", default="direct", choices=["direct", "cumulative"],
                    help="evidence-heatmap only: the number in each cell: reads assigned directly to the taxon "
                         "(default) or reads of the taxon and its descendants.")
    pl.add_argument("--include-controls", dest="include_controls", action="store_true", default=False,
                    help="evidence-heatmap only: keep blank / negative-control samples as columns (labelled "
                         "[blank]). Default: they are left out so they do not feed the top-N ranking.")
    pl.add_argument("--metric", default="cumulative_hard_reads",
                    help="Column to use for plot values. Default: cumulative_hard_reads.")
    pl.add_argument("--rank", default=None, metavar="RANK",
                    help="Filter to a specific rank (e.g. family, genus, species).")
    pl.add_argument("--top-n", type=int, default=20, metavar="N",
                    help="Number of top taxa to show. Default: 20.")
    pl.add_argument("--min-reads", type=int, default=1, metavar="N",
                    help="Exclude taxa with fewer than N total reads across all samples.")
    pl.add_argument("--taxa", nargs="+", metavar="TAXON",
                    help="Explicit list of taxon names to include (overrides --top-n).")
    pl.add_argument("--samples", nargs="+", metavar="SAMPLE",
                    help="Explicit ordered list of sample IDs to include.")
    pl.add_argument("--title", default=None, help="Plot title.")
    pl.add_argument("--normalize", action="store_true", default=False,
                    help="Normalize values (relative abundance or percent composition).")
    pl.add_argument("--log-scale", action="store_true", default=False,
                    help="Use log scale for heatmap colour.")
    pl.add_argument("--dpi", type=int, default=150, help="DPI for PNG output. Default: 150.")
    from .export_theme import add_cli_flag as _add_export_theme_flag
    _add_export_theme_flag(pl)
    pl.add_argument("--width", type=float, default=None, help="Figure width in inches.")
    pl.add_argument("--height", type=float, default=None, help="Figure height in inches.")
    pl.add_argument("--climate-file", dest="climate_file", default=None, metavar="CSV",
                    help="User-supplied climate proxy CSV/TSV (columns: depth/age, value). "
                         "Mutually exclusive with --show-lr04/--show-gisp2-b/--show-gisp2-d/"
                         "--show-mis/--14c-dates (the bundled reference-curve overlays) -- "
                         "combining them ignores this file with a warning.")
    pl.add_argument("--climate-label", dest="climate_label", default="Climate proxy",
                    help="Label for user-supplied climate proxy panel.")
    pl.add_argument("--show-lr04", dest="show_lr04", action="store_true", default=False,
                    help="Overlay LR04 benthic δ¹⁸O stack (Lisiecki & Raymo 2005).")
    pl.add_argument("--show-gisp2-b", dest="show_gisp2_b", action="store_true", default=False,
                    help="Overlay GISP2 B-core annual accumulation (Meese et al. 1997, ~700 cal BP).")
    pl.add_argument("--show-gisp2-d", dest="show_gisp2_d", action="store_true", default=False,
                    help="Overlay GISP2 D-core depth-age model (Meese et al. 1997, 0–163 ka).")
    pl.add_argument("--show-mis", dest="show_mis", action="store_true", default=False,
                    help="Shade MIS stage boundaries on all panels.")
    pl.add_argument("--use-age", dest="use_age", action="store_true", default=False,
                    help="Use age_BP column for y-axis (default: depth_cm).")
    pl.add_argument("--14c-dates", dest="dates_14c", default=None, metavar="FILE",
                    help="TSV/CSV of pre-calibrated ¹⁴C dates to overlay as error bars. "
                         "Columns: name, depth_cm, median_BP, lo68, hi68, lo95, hi95.")

    sv = sub.add_parser(
        "serve-viewer", help="Serve a SQLite-backed Fillet viewer locally in your browser.",
        description="Serve a .fillet database as a web page, for use where the Qt GUI cannot run. "
                    "Listens on this computer only unless --host is changed.",
    )
    sv.add_argument("--db", required=True, help="Fillet .fillet database from classify/metagenome/batch.")
    sv.add_argument("--host", default="127.0.0.1", help="Address to listen on (default: 127.0.0.1, this computer only).")
    sv.add_argument("--port", type=int, default=8765, help="TCP port to listen on (default: 8765).")

    g = sub.add_parser(
        "gui", help="Launch the Fillet interactive GUI viewer (requires PyQt6).",
        description="Open the interactive Fillet browser (taxonomy tree, authenticity spider chart, damage, "
                    "coverage, evidence heatmap and assembly-candidate panels). Optionally open a .fillet database on startup. "
                    "New analyses are prepared from File > New analysis (launch wizard), or with 'fillet wizard'.",
    )
    g.add_argument("db", nargs="?", help="Optional .fillet database to open on startup.")

    # ── build-db ──────────────────────────────────────────────────────────────
    bd = sub.add_parser(
        "build-db",
        help="Build a targeted LAST database for a set of taxids (subset of NCBI NT).",
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
        description="""
Build a single-volume LAST database from NCBI NT sequences that belong to the
specified taxa (and optionally all their descendants).

Steps:
  1. Expand seed taxids to all descendants via nodes.dmp (BFS)
  2. Extract matching sequences from NCBI NT (BLAST+ format) via blastdbcmd
  3. Build a LAST database with lastdb -P threads -Q 0

The resulting database can be searched with:
  fillet run-align --aligner last --last-db-prefix OUT_PREFIX ...

Example:
  fillet build-db --taxids 9612 40674 \\
    --nodes /path/to/nodes.dmp \\
    --blast-db-dir /path/to/NCBI_NT/2025-08-05 \\
    --out-prefix /path/to/mydb/mammals_last \\
    --threads 32
""",
    )
    bd.add_argument(
        "--taxids", "-t", nargs="+", metavar="TAXID",
        help="One or more seed NCBI taxids. All descendants are included unless --no-expand.",
    )
    bd.add_argument(
        "--taxid-file", metavar="FILE",
        help="File with one taxid per line (alternative to --taxids).",
    )
    bd.add_argument(
        "--nodes", required=True, metavar="NODES_DMP",
        help="Path to NCBI taxonomy nodes.dmp.",
    )
    bd.add_argument(
        "--blast-db-dir", required=True, metavar="DIR",
        help="Directory containing NCBI NT BLAST+ database volumes (sets BLASTDB env).",
    )
    bd.add_argument(
        "--out-prefix", required=True, metavar="PREFIX",
        help="Output prefix for LAST database files and extracted FASTA.",
    )
    bd.add_argument(
        "--no-expand", action="store_true", default=False,
        help="Do not expand seed taxids to descendants (use seeds only).",
    )
    bd.add_argument(
        "--threads", type=int, default=_DEFAULT_THREADS, metavar="N",
        help=f"Threads for lastdb indexing (default: {_DEFAULT_THREADS} = 80%% of available CPUs).",
    )
    bd.add_argument(
        "--verbose", "-v", action="store_true", default=True,
        help="Print progress details (on by default; accepted for compatibility).",
    )

    # ── metagenome ────────────────────────────────────────────────────────────
    met = sub.add_parser(
        "metagenome",
        help="Full metagenomics pipeline: screen (KrakenUniq/Kraken2) → subset LAST DB → align → classify.",
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
        description="""
Full metagenomics pipeline (screen → build DB → align → classify):

  Stage 1  Kraken[Uniq] screening — fast first-pass identification of candidate taxa
  Stage 2  Subset LAST DB build — extract matching NT sequences, build single-volume LAST DB
  Stage 3  LAST alignment — sensitive MAF alignment with damage-preserving output
  Stage 4  RELIC-LCA classification — EM-refined LCA with damage detection

Example:
  fillet metagenome \\
    --query reads.fasta --sample-id NHB-7 --outdir /results/NHB-7 \\
    --kraken-db /data/krakenuniq_db \\
    --blast-db-dir /data/NCBI_NT/2026-03-31 \\
    --nodes /data/taxonomy/nodes.dmp --names /data/taxonomy/names.dmp \\
    --last-train-file /data/LAST/nt_adna.train \\
    --threads 32
""",
    )
    met_input = met.add_argument_group(
        "Input (provide one of: --query, --fastq-r1/r2, or --bam)"
    )
    met_input.add_argument("--query", metavar="FASTA",
                           help="Pre-processed FASTA input. Skip Stage 0 if provided.")
    met_input.add_argument("--fastq-r1", metavar="R1.fastq.gz",
                           help="Raw paired-end R1 FASTQ (gzip OK). Triggers Stage 0 preprocessing.")
    met_input.add_argument("--fastq-r2", metavar="R2.fastq.gz",
                           help="Raw paired-end R2 FASTQ. Omit for single-end / pre-merged.")
    met_input.add_argument("--bam", metavar="FILE.bam",
                           help="BAM file from nf-core/eager or BWA — reads extracted via samtools. "
                                "No re-trimming: BAM reads are assumed to be already processed by eager.")
    met.add_argument("--sample-id", required=True, help="Sample identifier (used in output filenames).")
    met.add_argument("--outdir", required=True, help="Output directory for this sample's pipeline run.")
    met.add_argument("--threads", type=int, default=_DEFAULT_THREADS,
                     help=f"Total CPU thread budget for this sample (default: {_DEFAULT_THREADS} = 80%% "
                          f"of available CPUs).")

    met_resume = met.add_argument_group("Step-into / resume controls")
    met_resume.add_argument(
        "--from-stage",
        choices=["screen", "build-db", "align", "classify"],
        default=None, dest="from_stage", metavar="STAGE",
        help=(
            "Start pipeline at STAGE, skipping earlier stages (prerequisite files must exist). "
            "  classify — re-run RELIC-LCA only; needs --query + existing MAF; "
            "fastest option for iterating on LCA parameters. "
            "  align — re-run LAST alignment + classification; needs --query + existing LAST DB. "
            "  build-db — re-build LAST DB + align + classify; needs --query + --taxid-file. "
            "  screen — skip preprocessing only; needs --query."
        ),
    )
    met_resume.add_argument(
        "--maf", metavar="FILE", default=None,
        help=(
            "Explicit MAF alignment file path for --from-stage classify. "
            "Defaults to {outdir}/{sample-id}.last.maf if omitted."
        ),
    )

    met_prep = met.add_argument_group("Stage 0: Read preprocessing (FASTQ/BAM input only)")
    met_prep.add_argument("--preprocess-tool", choices=["auto", "fastp", "AdapterRemoval"], default="auto",
                          help="Trimming/merging tool (default: auto, prefers fastp).")
    met_prep.add_argument("--platform", metavar="PLATFORM", default=None,
                          help="Sequencing platform (e.g. NextSeq1000, HiSeq2500). "
                               "2-colour Illumina platforms (NextSeq/NovaSeq) automatically enable poly-G trimming.")
    met_prep.add_argument("--poly-g-trim", dest="poly_g_trim", action="store_true", default=False,
                          help="Force poly-G tail trimming (auto-enabled for 2-colour platforms).")
    met_prep.add_argument("--min-length", type=int, default=24, metavar="N",
                          help="Minimum read length after trimming (default: 24 bp).")
    met_prep.add_argument("--no-dedup", dest="dedup", action="store_false", default=True,
                          help="Skip exact-sequence deduplication.")
    met_prep.add_argument("--no-adapter-check", dest="adapter_check", action="store_false", default=True,
                          help="Skip extra Hamming-1 adapter remnant filter.")
    met_prep.add_argument("--track-dropped-reads", dest="track_dropped_reads",
                          action="store_true", default=False,
                          help="Write per-read name files for dropped reads: "
                               "{sample}.dedup_dropped.txt (duplicate reads) and "
                               "{sample}.ku_screened_out.tsv (KrakenUniq-filtered reads). "
                               "Disabled by default to avoid large output files.")

    met_screen = met.add_argument_group("Stage 1: Taxonomic screening")
    met_screen.add_argument("--kraken-db", metavar="DIR",
                            help="KrakenUniq or Kraken2 database directory. Required unless --taxid-file is given.")
    met_screen.add_argument("--screener", choices=["auto", "krakenuniq", "kraken2"], default="auto",
                            help="Screening tool (default: auto, prefers krakenuniq).")
    met_screen.add_argument("--min-kraken-reads", type=int, default=5, metavar="N",
                            help="Min reads for a taxon to be included (default: 5).")
    met_screen.add_argument("--min-kraken-unique-kmers", type=int, default=50, metavar="N",
                            help="Min unique k-mers (KrakenUniq only; default: 50). Filters conserved-sequence "
                                 "false positives — taxa found only via a handful of repeated k-mers shared "
                                 "across distant lineages.")
    met_screen.add_argument("--max-kraken-dup-rate", type=float, default=None, metavar="X",
                            help="Max k-mer duplication rate (KrakenUniq only; default: no limit). "
                                 "Rejects taxa whose k-mers are highly repetitive (e.g. >20 means each "
                                 "unique k-mer was seen 20+ times on average).")
    met_screen.add_argument("--taxid-file", metavar="FILE",
                            help="Pre-computed taxid list (one per line); skips Kraken screening.")
    met_screen.add_argument("--keep-kraken-cached", action="store_true", default=False, dest="keep_kraken_cached",
                            help=_KEEP_KRAKEN_CACHED_HELP)

    met_db = met.add_argument_group("Stage 2: Subset LAST database")
    met_db.add_argument("--nodes", required=True, metavar="NODES_DMP",
                        help="NCBI taxonomy nodes.dmp — required for taxonomy expansion and classification.")
    met_db.add_argument("--blast-db-dir", metavar="DIR",
                        help="Directory containing NCBI NT BLAST+ database volumes (sets BLASTDB env). "
                             "Required unless --skip-build-db and a pre-built DB exists at --last-db-prefix.")
    met_db.add_argument("--custom-ref-fasta", nargs="+", metavar="FASTA",
                        help="One or more FASTA files to merge into the LAST DB alongside NT sequences. "
                             "Use this for FlyGuide/Spinner curated reference databases, "
                             "local species not in NT, or any supplementary reference sequences.")
    met_db.add_argument("--last-db-prefix", metavar="PREFIX",
                        help="LAST DB prefix for subset database. Default: OUTDIR/subset_last_db/SAMPLE_ID. "
                             "Point multiple samples at the same prefix to reuse a shared DB.")
    met_db.add_argument("--skip-build-db", action="store_true",
                        help="Skip DB build if LAST DB already exists at --last-db-prefix.")
    met_db.add_argument("--skip-db-healthcheck", dest="skip_db_healthcheck", action="store_true",
                        default=False,
                        help="Skip the automatic BLAST DB integrity pre-flight check (default: check runs). "
                             "By default this stratified-samples a few accessions from EVERY physical "
                             "volume of --blast-db-dir (not just an overall flat sample) and confirms "
                             "blastdbcmd returns the correct record for each -- detects corrupted NCBI NT "
                             "snapshot volumes, including ones confined to a single small volume, before "
                             "they silently poison the reference database. Cached, so repeat runs against "
                             "the same DB are fast. See 'fillet check-db --help' for the standalone "
                             "diagnostic.")
    met_db.add_argument("--max-seed-rank", default="family", metavar="RANK",
                        help="Maximum taxonomic rank allowed as a seed for DB expansion (default: family). "
                             "Seeds above this rank (order, class, phylum, …) are dropped before BFS expansion "
                             "to prevent a single high-rank k-mer hit from pulling in millions of sequences.")
    met_db.add_argument("--anchor-pull", action="store_true", default=False,
                        help="Pull back a small, bounded anchor reference set for seeds --max-seed-rank "
                             "drops entirely (default: off). Those seeds otherwise get ZERO reference "
                             "representation, which can orphan real reads whose true source sits under "
                             "them. In one real spot-check, this recovered 54.1%% of "
                             "previously-orphaned reads to the correct clade with 12.1%% cross-clade "
                             "contamination at the default settings below -- one real data point, opt-in "
                             "pending broader validation. NOT SUPPORTED on this single-sample "
                             "'fillet metagenome' path (hard error if passed) -- use 'fillet batch' "
                             "instead, which builds the shared DB anchor-pull needs. 'fillet "
                             "batch-metagenome' does not support it either (separate pipeline engine, "
                             "no anchor-pull implementation) -- this is a documented scope limit, not "
                             "an oversight.")
    met_db.add_argument("--anchor-pull-max-per-seed", type=int, default=8, metavar="N",
                        dest="anchor_pull_max_per_seed",
                        help="Max anchor sequences pulled per dropped seed, spread round-robin across its "
                             "taxonomic sub-branches (default: 8). Bounds total DB growth to "
                             "n_dropped_seeds * N regardless of clade size.")
    met_db.add_argument("--anchor-pull-max-descendants", type=int, default=100_000, metavar="N",
                        dest="anchor_pull_max_descendants",
                        help="Skip anchor-pull for a dropped seed whose subtree exceeds N descendants "
                             "(default: 100,000) -- excludes mega-basal seeds (root, Eukaryota, …) where "
                             "anchor-pull isn't meaningful; falls back to a plain drop for those.")

    met_db.add_argument("--no-chunked-db", dest="chunked_db", action="store_false", default=True,
                        help="Disable hierarchical chunked DB; use single monolithic LAST DB (legacy, "
                             "requires --max-seqs-per-taxon to avoid OOM). Default: chunked on.")
    met_db.add_argument("--chunked-db-rank", default=None, dest="chunked_db_rank", metavar="RANK",
                        help="Force partition rank for chunked DB (e.g. family, order, class). "
                             "Default: auto-select based on available RAM.")
    met_db.add_argument("--parallel-chunks", type=int, default=1, dest="parallel_chunks", metavar="N",
                        help="Number of chunk DBs to build / align in parallel (default: 1). "
                             "Each chunk uses threads/N threads. Increase on many-core servers.")
    met_db.add_argument("--chunk-timeout", type=int, default=1800, dest="chunk_timeout_sec", metavar="SEC",
                        help="Seconds to wait for user rank selection before auto-selecting safe option "
                             "(default: 1800 = 30 min).")
    met_db.add_argument("--no-keep-chunk-mafs", dest="keep_chunk_mafs", action="store_false", default=True,
                        help="Delete per-chunk MAF files after merging (saves disk, loses resumability).")

    # The following flags are reference-selection/curation/DB-build concerns
    # (Stage 2), not classification (Stage 4) -- moved here 2026-10 after an
    # audit finding they'd been misfiled under the "Stage 4: RELIC-LCA
    # classification" --help heading since met_clf's creation. Purely a
    # --help display reorganization (argparse groups don't affect parsing
    # at all), dest names/choices/defaults unchanged.
    met_db.add_argument("--names", metavar="NAMES_DMP",
                        help="NCBI names.dmp (required alongside --nodes, above, for the "
                             "DB-build/taxid-expansion stage; --taxonomy-tsv below does not "
                             "substitute for --nodes/--names here -- see its own help text).")
    met_db.add_argument("--no-curate-refs", action="store_true", dest="no_curate_refs",
                        help="Disable reference curation (length, N-content, deduplication) [default: enabled]")
    met_db.add_argument("--min-ref-length", type=int, default=300, dest="min_ref_length",
                        help="Minimum reference sequence length in bp; sequences shorter than this are excluded during extraction and curation (default: 300; prevents 107 bp predicted ncRNA from consuming alignment DB slots ahead of mitochondrial genomes and mRNA)")
    met_db.add_argument("--max-ref-n-fraction", type=float, default=0.5, dest="max_ref_n_fraction",
                        help="Maximum fraction of N/ambiguous bases in a reference sequence [default: 0.5]")
    met_db.add_argument(
        "--ref-scope", default="all", dest="ref_scope",
        choices=["all", "organelle", "markers", "organelle+markers"],
        help=(
            "Filter references to only the specified genomic scope after NT extraction "
            "[default: all]. 'organelle': mitochondrial/plastid seqs + NC_ accessions "
            "(bacterial complete genomes). 'markers': COI/16S/18S/ITS/rbcL/matK/cytb/ND2/12S/trnL. "
            "'organelle+markers': union of both. Dramatically shrinks the LAST DB for "
            "eukaryote-biased samples without losing microbial coverage (NC_ are kept). "
            "Superseded by --ref-mode when that option is specified."
        ),
    )
    met_db.add_argument(
        "--ref-mode", default="organelles-prokaryotes", dest="ref_mode",
        choices=["full", "organelles-markers", "organelles-only", "organelles-prokaryotes",
                 "organelles-prokaryotes-no-plant-mito"],
        help=(
            "Two-pass tier-sorted reference selection mode [default: organelles-prokaryotes]. "
            "Sequences are classified into priority tiers before extraction: "
            "(1) organelle genomes (mito/chloroplast), "
            "(2) RefSeq complete chromosomes/bacterial genomes, "
            "(3) RefSeq transcripts (NM_/NR_), "
            "(4) barcoding markers (COI/ITS/16S/rbcL/matK/cytb), "
            "(5) long GenBank (≥1kb), "
            "(6) predicted sequences (XM_/XR_, capped). "
            "organelles-prokaryotes: like organelles-markers but adds nuclear_chrom_cap=1 "
            "with max 15 Mb — admits complete bacterial/archaeal genomes while blocking "
            "large eukaryote chromosomes. "
            "organelles-prokaryotes-no-plant-mito: identical to organelles-prokaryotes except "
            "plant mitochondrial references are excluded (plant chloroplast references "
            "are unaffected; other kingdoms are unaffected). NOT RECOMMENDED -- validated "
            "on simulated data to INCREASE false positives in plant taxa (about +23%% aggregate FP"
            "), even in samples with no true plant-mitochondrial reads at all, "
            "because plant mitochondrial genomes commonly carry chloroplast-derived "
            "'promiscuous DNA' that lets a genuine chloroplast read also hit a related "
            "species' plant-mito reference; that competing hit is what keeps Fillet's LCA "
            "at a safe higher rank instead of committing to one wrong species. Kept only as "
            "an explicit opt-in for cases needing to test/exclude plant-mito coverage "
            "specifically, never recommended as a default. See FILLET_MANUAL.md section 6.3. "
            "Scaffold/unplaced contigs are excluded in all modes. "
            "'full': all tiers with per-type sub-caps (best for complex samples). "
            "'organelles-markers': organelle genomes + barcode markers only "
            "(smaller DB, good for aDNA with expected organelle coverage). "
            "'organelles-only': organelle genomes only (minimal DB, fastest build). "
            "When --ref-mode is set, it replaces --ref-scope filtering."
        ),
    )
    met_db.add_argument(
        "--organelle-cap", type=int, default=None, dest="organelle_cap_override", metavar="N",
        help=(
            "Override the organelle-genome fetch-pool cap for kingdoms that already have "
            "diversity-selection active (currently animals; default 15, keeping 8 diverse "
            "haplotypes). Raising this helps recover the true reference for species with many "
            "near-identical mitogenome depositions (e.g. Megaloceros giganteus, ~20 real "
            "GenBank mitogenomes) that a lower cap's length-based tie-break can arbitrarily "
            "exclude -- see the manual for a worked example. Does NOT turn on diversity-"
            "selection for a kingdom that doesn't already have it (bacteria/archaea/viruses/"
            "plants/fungi by default) -- it only raises/lowers an already-active cap. 30 is a "
            "reasonable increase to try (see --organelle-diversity-n and the manual for cost "
            "context: roughly a few extra minutes of lastdb build time at WEurope's real scale). "
            "NOT SUPPORTED on this single-sample 'fillet metagenome' path (hard error if "
            "passed) -- use 'fillet batch', which builds the shared DB this override applies to."
        ),
    )
    met_db.add_argument(
        "--organelle-diversity-n", type=int, default=None, dest="organelle_diversity_n_override",
        metavar="N",
        help=(
            "Override the organelle diversity-select keep target paired with --organelle-cap "
            "(default 8 for animals). Silently clamped to --organelle-cap when larger. 10-15 is "
            "a reasonable increase to try alongside --organelle-cap 30. Won't help every "
            "species -- some heavily-sequenced species (e.g. Alces alces, ~288 real reference "
            "depositions) need a much higher cap than 30 to reach their true accession; this "
            "setting is not a substitute for reference-completeness limits of that scale. "
            "NOT SUPPORTED on this single-sample 'fillet metagenome' path (hard error if "
            "passed) -- use 'fillet batch'."
        ),
    )
    met_db.add_argument(
        "--barcode-per-locus-cap", type=int, default=None, dest="barcode_per_locus_cap_override",
        metavar="N",
        help=(
            "Override the barcode (Tier 4) per-DISTINCT-LOCUS cap for plants/fungi "
            "specifically (bacteria/archaea/animals/eukaryota/viruses are unaffected -- "
            "see the manual for why this is scoped to plants/fungi only). Default: unset, "
            "keeps today's flat barcode_cap total-across-loci behavior. Setting 1 spreads "
            "barcode selection across distinct marker loci (rbcL, matK, ITS, trnL, etc.) "
            "instead of letting near-duplicate depositions of a single locus (e.g. matK) "
            "crowd out other loci entirely -- see the manual for a worked Calluna vulgaris "
            "example. This is the same barcode_per_locus_cap mechanism already used "
            "internally for KrakenUniq screening-DB builds, exposed here for real "
            "classification-DB builds. NOT SUPPORTED on this single-sample 'fillet "
            "metagenome' path (hard error if passed) -- use 'fillet batch'."
        ),
    )
    met_db.add_argument(
        "--nt-index", default=None, dest="nt_index", metavar="FILE",
        help=(
            "Path to a pre-built NT accession index (nt_accession_index.tsv.gz) "
            "created by 'fillet build-nt-index'. When supplied, the metadata pass "
            "reads from this file instead of querying blastdbcmd, which is faster "
            "for repeated DB builds against the same NT version. Optional."
        ),
    )
    met_db.add_argument(
        "--custom-ref-taxid-map", default=None, dest="custom_ref_taxid_map", metavar="FILE",
        help=(
            "File listing taxids present in --custom-ref-fasta (one per line). "
            "Those taxids are excluded from NT extraction to avoid duplicating sequences. "
            "Not needed when custom FASTA headers contain taxid= or |taxid: tags."
        ),
    )
    met_db.add_argument("--max-seqs-per-taxon", type=int, default=None, dest="max_seqs_per_taxon",
                        metavar="N",
                        help="Cap sequences extracted per taxon when building the subset LAST DB. "
                             "Prevents memory blowout on taxa with thousands of NT entries. "
                             "Default: auto (set based on available RAM). Use 0 to disable the cap.")
    met_db.add_argument(
        "--dedup-similarity", default=0.90, type=float, dest="dedup_similarity",
        metavar="FLOAT",
        help="Sourmash Jaccard similarity threshold for removing near-duplicate reference "
             "sequences within each taxid (0–1, default 0.90). Only active with --ref-mode. "
             "Set to 1.0 to disable.",
    )

    met_align = met.add_argument_group("Stage 3: LAST alignment")
    _add_last_whole_read_arg(met_align)
    met_align.add_argument("--last-train-file", metavar="FILE",
                           help="LAST training file (last-train output) — strongly recommended for aDNA.")
    met_align.add_argument("--last-min-score", type=int, metavar="N", dest="last_min_score",
                           help="Minimum lastal gapped alignment score (-e). Lower values recover "
                                "damaged alignments that fall below LAST's auto threshold. "
                                "Recommended for ancient DNA: 150–180. Default: LAST automatic.")
    met_align.add_argument("--last-m", type=int, default=1000, metavar="N", dest="last_m",
                           help=_LAST_M_HELP)
    met_align.add_argument("--last-threads", type=int, metavar="N",
                           help="Threads for lastal (default: --threads).")
    met_align.add_argument("--evalue", default="1e-5", help=_PIPELINE_EVALUE_HELP)
    met_align.add_argument("--max-target-seqs", type=int, default=2000,
                           help=_PIPELINE_MAX_TARGET_SEQS_HELP)
    met_align.add_argument("--chunk-size", type=int, default=50000, metavar="N",
                           help="Reads per alignment chunk (default: 50000).")
    met_align.add_argument("--prewarm-last-db", choices=["auto", "on", "off"], default=None, dest="prewarm_last_db",
                           metavar="MODE", help=_PREWARM_LAST_DB_HELP)
    met_align.add_argument("--resume", action="store_true", default=True,
                           help="Resume from completed alignment chunks (default: on).")
    met_align.add_argument("--no-resume", dest="resume", action="store_false",
                           help="Rerun all alignment chunks from scratch.")

    met_clf = met.add_argument_group("Stage 4: RELIC-LCA classification")
    met_clf.add_argument("--taxonomy-tsv", metavar="FILE",
                         help="Optional curated taxonomy TSV consulted alongside --nodes/--names "
                              "for classification. NOT an alternative to --nodes: --nodes is "
                              "required (above, in Stage 2) for the DB-build/taxid-expansion "
                              "stage that this single-sample pipeline always runs, unlike a "
                              "standalone 'fillet classify' run.")
    met_clf.add_argument("--root-taxid", default="1",
                         help="Taxid to treat as the root of the taxonomy tree (default: 1, the real "
                              "NCBI root). Rarely changed.")
    met_clf.add_argument("--sample-sheet", metavar="FILE",
                         help="Optional CSV/TSV/XLSX with sample_id and role: sample, negative, "
                              "positive, environmental.")
    met_clf.add_argument("--regional-taxa", metavar="FILE",
                         help="Optional CSV/TSV/XLSX regional taxa/prior table keyed by taxid or name.")
    met_clf.add_argument("--config", metavar="TOML",
                         help="Optional TOML config overriding RELIC-LCA defaults.")
    met_clf.add_argument("--em-iterations", type=int, default=1,
                         help="Number of sample-level EM refinement passes (default: 1). Set to 0 to "
                              "disable. EM redistributes ambiguous reads toward taxa already "
                              "supported by other reads in the same sample.")
    met_clf.add_argument("--dirichlet-alpha", type=float, default=0.0, dest="dirichlet_alpha",
                         metavar="ALPHA",
                         help="[Experimental] Dirichlet pseudocount for EM shrinkage (default: 0.0 = off).")
    met_clf.add_argument("--damage-weight", type=float, default=0.0, dest="damage_weight",
                         metavar="W",
                         help="[Experimental] Damage likelihood weight (default: 0.0 = off). Requires LAST output.")
    met_clf.add_argument("--no-deconvolve", action="store_true", dest="no_deconvolve",
                         help="Skip within-clade Bayesian deconvolution step.")
    met_clf.add_argument("--no-supplementary-report", action="store_true", dest="no_supplementary_report",
                         help="Skip auto-generating {prefix}.supplementary_report.tsv/.xlsx (written "
                              "by default alongside taxon_summary.tsv).")
    add_simulation_args(met_clf)
    add_benchmark_args(met_clf)
    add_read_ledger_args(met_clf)
    met_clf.add_argument("--no-damage-plots", action="store_true", dest="no_damage_plots",
                         help="Skip auto-generating mapDamage-style smile+FLD plots for the top "
                              "authenticated taxa (written by default to {prefix}_damage_plots.pdf/.png).")
    met_clf.add_argument("--damage-plots-top-n", type=int, default=20, dest="damage_plots_top_n", metavar="N",
                         help="Number of top taxa to plot (default: 20).")
    met_clf.add_argument("--damage-plots-max-tier", type=int, default=3, dest="damage_plots_max_tier", metavar="TIER",
                         help="Only plot taxa with authenticity_tier <= TIER (default: 3).")
    _add_output_structure_flags(met_clf)
    met_clf.add_argument("--mini-db", action="store_true", dest="mini_db",
                         help="Enable per-clade mini-DB enrichment during deconvolution. "
                              "Recommended for bone samples with high endogenous content. "
                              "Default: off. Use 'fillet deconvolve' for after-action deconvolution.")
    met_clf.add_argument("--max-clade-seqs", type=int, default=5000, dest="max_clade_seqs_per_taxon",
                         metavar="N",
                         help="Max sequences/taxon for deconvolution mini-DBs (default: 5000).")
    met_clf.add_argument("--max-clade-db-mb", type=float, default=50.0, dest="max_clade_db_mb",
                         help="Max FASTA size (MB) per mini-DB before diversity subsampling [default: 50]")
    met_clf.add_argument("--mini-db-timeout-min", type=float, default=30.0, dest="mini_db_timeout_min",
                         help="Max minutes for mini-DB lastdb build; 0=no limit [default: 30]")
    met_clf.add_argument("--max-parallel-mini-dbs", type=int, default=1, dest="max_parallel_mini_dbs",
                         help="Mini-DBs to build in parallel [default: 1]")
    met_clf.add_argument("--max-viewer-reads", type=int, default=5000,
                         help="Max read examples embedded in standalone HTML viewer (default: 5000).")
    met_clf.add_argument("--no-viewer", action="store_true",
                         help="Skip HTML viewer generation.")
    met_clf.add_argument("--no-sqlite-viewer", dest="sqlite_viewer", action="store_false", default=True,
                         help="Skip writing the .fillet SQLite viewer database.")
    met_clf.add_argument(
        "--uniqueness-index", dest="uniqueness_index", default=None, metavar="PATH",
        help="SQLite order-diversity uniqueness index built by "
             "`tools/build_uniweight_index.py` (or auto-built alongside the LAST DB as "
             "<last_db_prefix>.uniqueness.db). Auto-discovered from --last-db-prefix / "
             "--blast-db-dir if not provided. Do NOT pass nt_accession_index.tsv.gz -- that "
             "is a separate accession-to-genome-size lookup, not a uniqueness index. "
             "Enables UniqWeight: downweights conserved-locus alignments to reduce FPs.",
    )
    met_clf.add_argument(
        "--uniqweight", "--uniweight", dest="no_uniweight", action="store_false", default=False,
        help="Enable UniqWeight (default). Downweights conserved-locus alignments when index is available; "
             "the DB-build stage auto-builds the index.",
    )
    met_clf.add_argument(
        "--no-uniqweight", "--no-uniweight", dest="no_uniweight", action="store_true",
        help="Disable UniqWeight. Enabled by default.",
    )
    met_clf.add_argument("--verbose", "-v", action="store_true", default=True,
                         help="Print per-stage progress and summary tables (default: on).")
    met_clf.add_argument("--yes", "-y", action="store_true",
                         help="Skip the settings confirmation prompt.")
    met_clf.add_argument(
        "--mode", default="auto", dest="mode",
        choices=["auto", "bacteria-genome", "animal-mito", "plant-chloroplast", "fungi-its", "mixed"],
        help="Classification mode profile. See 'fillet classify --help' for details.",
    )
    add_lca_override_args(met)

    # ── batch-metagenome ──────────────────────────────────────────────────────
    bmet = sub.add_parser(
        "batch-metagenome",
        help="Run the metagenomics pipeline for multiple samples sharing one LAST DB per group.",
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
        description="""
Run the full metagenomics pipeline for a batch of samples.

Samples with the same group_id share a single LAST DB build — the screening
results for all group members are unioned before building, so each group only
pays the expensive lastdb cost once.

Sample sheet TSV columns (tab-separated, header required):
  sample_id   — required
  outdir      — required (per-sample output directory)
  group_id    — optional (default: 'default'); samples with the same group_id share a DB
  query       — preprocessed FASTA; if absent, fastq_r1 must be set
  fastq_r1    — R1 FASTQ (triggers preprocessing + screening)
  fastq_r2    — R2 FASTQ (optional, paired-end)

Example:
  fillet batch-metagenome --samples batch.tsv \\
    --shared-db-dir /results/shared_dbs \\
    --kraken-db /data/krakenuniq_nt_db \\
    --blast-db-dir /data/NCBI_NT/2026-03-31 \\
    --nodes /data/taxonomy/nodes.dmp --names /data/taxonomy/names.dmp \\
    --threads 32
""",
    )
    bmet.add_argument("--samples", required=True, metavar="TSV",
                      help="Sample sheet TSV (sample_id, outdir, group_id, query/fastq_r1/fastq_r2).")
    bmet.add_argument("--shared-db-dir", required=True, metavar="DIR", dest="shared_db_dir",
                      help="Directory where shared LAST DBs are written (one sub-dir per group).")
    bmet.add_argument(
        "--threads", type=int, default=_DEFAULT_THREADS, metavar="N",
        help=f"Total CPU thread budget for the entire batch (default: {_DEFAULT_THREADS} = 80%% of available CPUs). "
             "Phases 1–2 (screening, DB build) use all N threads. "
             "Phase 3 (align + classify) auto-splits into parallel slots: "
             "N ÷ --threads-per-sample slots run simultaneously, each using "
             "N ÷ slots threads. Example: --threads 100 --threads-per-sample 16 "
             "→ 6 samples in parallel × 16t each.",
    )
    bmet.add_argument(
        "--nodes", required=True, metavar="NODES_DMP",
        help="NCBI taxonomy nodes.dmp — required (batch-metagenome always builds a shared "
             "LAST DB, and that DB-build/taxid-expansion stage needs a real NCBI taxdump; "
             "unlike a standalone 'fillet classify' run, --taxonomy-tsv is not a substitute "
             "for --nodes here). Requires --names.",
    )
    bmet.add_argument("--taxonomy-tsv", metavar="FILE",
                      help="Curated taxonomy TSV, used only by the classification stage "
                           "(optional; supplements --nodes/--names, not an alternative to them).")
    bmet.add_argument("--names", help="NCBI names.dmp; required alongside --nodes.")
    bmet.add_argument("--root-taxid", default="1",
                      help="Taxid to treat as the root of the taxonomy tree (default: 1, the real "
                           "NCBI root). Rarely changed.")
    bmet.add_argument("--kraken-db", metavar="DIR", dest="kraken_db",
                      help="KrakenUniq or Kraken2 database directory used to screen each sample. "
                           "Required: batch-metagenome has no --taxid-file alternative (only a "
                           "sample whose screening report from an earlier run is reused can do "
                           "without it).")
    bmet.add_argument("--screener", choices=["auto", "krakenuniq", "kraken2"], default="auto",
                      help="Screening tool (default: auto, prefers krakenuniq).")
    bmet.add_argument("--min-kraken-reads", type=int, default=5, dest="min_kraken_reads",
                      help="Min reads for a taxon to be included (default: 5).")
    bmet.add_argument("--min-kraken-unique-kmers", type=int, default=50, dest="min_kraken_unique_kmers",
                      help="Min unique k-mers (KrakenUniq only; default: 50). Filters conserved-sequence "
                           "false positives — taxa found only via a handful of repeated k-mers shared "
                           "across distant lineages.")
    bmet.add_argument("--max-kraken-dup-rate", type=float, default=None, dest="max_kraken_dup_rate",
                      help="Max k-mer duplication rate (KrakenUniq only; default: no limit). "
                           "Rejects taxa whose k-mers are highly repetitive (e.g. >20 means each "
                           "unique k-mer was seen 20+ times on average).")
    bmet.add_argument("--blast-db-dir", metavar="DIR", dest="blast_db_dir",
                      help="Directory containing NCBI NT BLAST+ database volumes (sets BLASTDB env), "
                           "used to build each group's shared LAST DB.")
    bmet.add_argument("--max-seed-rank", default="family", dest="max_seed_rank",
                      help="Maximum taxonomic rank allowed as a seed for DB expansion (default: family). "
                           "Seeds above this rank (order, class, phylum, …) are dropped before BFS "
                           "expansion to prevent a single high-rank k-mer hit from pulling in millions "
                           "of sequences.")
    bmet.add_argument("--max-seqs-per-taxon", type=int, default=None, dest="max_seqs_per_taxon",
                      help="Cap sequences extracted per taxon when building each group's LAST DB. "
                           "Default: auto (set based on available RAM).")
    bmet.add_argument("--em-iterations", type=int, default=1, dest="em_iterations",
                      help="Number of sample-level EM refinement passes (default: 1). Set to 0 to "
                           "disable. EM redistributes ambiguous reads toward taxa already supported "
                           "by other reads in the same sample.")
    bmet.add_argument("--no-chunked-db", dest="chunked_db", action="store_false", default=True,
                      help="Disable hierarchical chunked DB; use single monolithic LAST DB (legacy, "
                           "consider --max-seqs-per-taxon to avoid OOM). Default: chunked on.")
    bmet.add_argument("--chunked-db-rank", default=None, dest="chunked_db_rank",
                      help="Force partition rank for chunked DB (e.g. family, order, class). "
                           "Default: auto-select based on available RAM.")
    bmet.add_argument("--parallel-chunks", type=int, default=1, dest="parallel_chunks",
                      help="Number of chunk DBs to build / align in parallel (default: 1).")
    bmet.add_argument("--last-train-file", metavar="FILE", dest="last_train_file",
                      help="LAST training file (last-train output). Default: bundled nt_adna.train.")
    _add_last_whole_read_arg(bmet)
    bmet.add_argument("--last-m", type=int, default=1000, metavar="N", dest="last_m",
                      help=_LAST_M_HELP)
    bmet.add_argument("--last-min-score", type=int, default=None, metavar="N", dest="last_min_score",
                      help="Minimum gapped alignment score for LAST (-e). "
                           "Use 150 with --damage-mode ancient to tighten specificity.")
    bmet.add_argument("--evalue", default="1e-5", help=_PIPELINE_EVALUE_HELP)
    bmet.add_argument("--max-target-seqs", type=int, default=2000, dest="max_target_seqs",
                      help=_PIPELINE_MAX_TARGET_SEQS_HELP)
    bmet.add_argument("--chunk-size", type=int, default=50000, dest="chunk_size",
                      help="Reads per alignment chunk (default: 50000).")
    bmet.add_argument("--resume", action="store_true", default=True,
                      help="Resume from completed alignment chunks (default: on).")
    bmet.add_argument("--no-resume", dest="resume", action="store_false",
                      help="Rerun all alignment chunks from scratch.")
    bmet.add_argument("--config", metavar="TOML",
                      help="Optional TOML config overriding RELIC-LCA defaults.")
    bmet.add_argument("--no-deconvolve", action="store_true", dest="no_deconvolve",
                      help="Skip within-clade Bayesian deconvolution step.")
    bmet.add_argument("--no-supplementary-report", action="store_true", dest="no_supplementary_report",
                      help="Skip auto-generating {prefix}.supplementary_report.tsv/.xlsx per sample "
                           "(written by default alongside taxon_summary.tsv).")
    add_simulation_args(bmet)
    bmet.add_argument("--no-damage-plots", action="store_true", dest="no_damage_plots",
                      help="Skip auto-generating mapDamage-style smile+FLD plots per sample (written "
                           "by default to {prefix}_damage_plots.pdf/.png).")
    bmet.add_argument("--damage-plots-top-n", type=int, default=20, dest="damage_plots_top_n", metavar="N",
                      help="Number of top taxa to plot per sample (default: 20).")
    bmet.add_argument("--damage-plots-max-tier", type=int, default=3, dest="damage_plots_max_tier", metavar="TIER",
                      help="Only plot taxa with authenticity_tier <= TIER (default: 3).")
    _add_output_structure_flags(bmet)
    bmet.add_argument("--mini-db", action="store_true", dest="mini_db",
                      help="Enable per-clade mini-DB enrichment during deconvolution (default: off).")
    bmet.add_argument("--max-clade-seqs", type=int, default=5000, dest="max_clade_seqs_per_taxon",
                      metavar="N",
                      help="Max sequences/taxon for deconvolution mini-DBs (default: 5000).")
    bmet.add_argument("--max-clade-db-mb", type=float, default=50.0, dest="max_clade_db_mb",
                      help="Max FASTA size (MB) per mini-DB before diversity subsampling [default: 50]")
    bmet.add_argument("--mini-db-timeout-min", type=float, default=30.0, dest="mini_db_timeout_min",
                      help="Max minutes for mini-DB lastdb build; 0=no limit [default: 30]")
    bmet.add_argument("--max-parallel-mini-dbs", type=int, default=1, dest="max_parallel_mini_dbs",
                      help="Mini-DBs to build in parallel [default: 1]")
    bmet.add_argument("--no-curate-refs", action="store_true", dest="no_curate_refs",
                      help="Disable reference curation (length, N-content, deduplication) [default: enabled]")
    bmet.add_argument("--min-ref-length", type=int, default=300, dest="min_ref_length",
                      help="Minimum reference sequence length in bp; sequences shorter than this are excluded during extraction and curation (default: 300; prevents 107 bp predicted ncRNA from consuming alignment DB slots ahead of mitochondrial genomes and mRNA)")
    bmet.add_argument("--max-ref-n-fraction", type=float, default=0.5, dest="max_ref_n_fraction",
                      help="Maximum fraction of N/ambiguous bases in a reference sequence [default: 0.5]")
    bmet.add_argument("--skip-db-healthcheck", dest="skip_db_healthcheck", action="store_true",
                      default=False,
                      help="Skip the automatic BLAST DB integrity pre-flight check (default: check runs). "
                           "By default this stratified-samples a few accessions from EVERY physical "
                           "volume of --blast-db-dir (not just an overall flat sample) and confirms "
                           "blastdbcmd returns the correct record for each -- detects corrupted NCBI NT "
                           "snapshot volumes, including ones confined to a single small volume, before "
                           "they silently poison the reference database. Cached, so repeat runs against "
                           "the same DB are fast. See 'fillet check-db --help' for the standalone "
                           "diagnostic.")
    bmet.add_argument(
        "--ref-scope", default="all", dest="ref_scope",
        choices=["all", "organelle", "markers", "organelle+markers"],
        help="Filter references to genomic scope after extraction [default: all]. Superseded by --ref-mode.",
    )
    bmet.add_argument(
        "--ref-mode", default="organelles-prokaryotes", dest="ref_mode",
        choices=["full", "organelles-markers", "organelles-only", "organelles-prokaryotes",
                 "organelles-prokaryotes-no-plant-mito"],
        help="Two-pass tier-sorted reference selection mode [default: organelles-prokaryotes]. See 'fillet metagenome --help'.",
    )
    bmet.add_argument(
        "--nt-index", default=None, dest="nt_index", metavar="FILE",
        help="Path to pre-built NT accession index (nt_accession_index.tsv.gz). Optional.",
    )
    bmet.add_argument(
        "--custom-ref-taxid-map", default=None, dest="custom_ref_taxid_map", metavar="FILE",
        help="File of taxids in --custom-ref-fasta to exclude from NT extraction.",
    )
    bmet.add_argument(
        "--dedup-similarity", default=0.90, type=float, dest="dedup_similarity",
        metavar="FLOAT",
        help="Sourmash Jaccard similarity threshold for removing near-duplicate reference "
             "sequences within each taxid (0–1, default 0.90). Only active with --ref-mode. "
             "Set to 1.0 to disable.",
    )
    bmet.add_argument("--no-viewer", action="store_true", dest="no_viewer",
                      help="Skip per-sample HTML viewer generation.")
    bmet.add_argument("--no-sqlite-viewer", dest="sqlite_viewer", action="store_false", default=True,
                      help="Skip writing each sample's .fillet SQLite viewer database.")
    bmet.add_argument(
        "--uniqueness-index", dest="uniqueness_index", default=None, metavar="PATH",
        help="SQLite order-diversity uniqueness index built by "
             "`tools/build_uniweight_index.py` (or auto-built alongside the LAST DB as "
             "<last_db_prefix>.uniqueness.db). Auto-discovered from --last-db-prefix / "
             "--blast-db-dir if not provided. Do NOT pass nt_accession_index.tsv.gz -- that "
             "is a separate accession-to-genome-size lookup, not a uniqueness index. "
             "Enables UniqWeight for all samples in the batch.",
    )
    bmet.add_argument(
        "--uniqweight", "--uniweight", dest="no_uniweight", action="store_false", default=False,
        help="Enable UniqWeight for all samples (default).",
    )
    bmet.add_argument(
        "--no-uniqweight", "--no-uniweight", dest="no_uniweight", action="store_true",
        help="Disable UniqWeight for all samples. Enabled by default.",
    )
    bmet.add_argument("--yes", "-y", action="store_true",
                      help="Skip the confirmation prompt.")
    bmet.add_argument("--verbose", "-v", action="store_true", default=True,
                      help="Print per-stage progress (always on; accepted for compatibility).")
    bmet.add_argument("--regional-taxa", metavar="FILE", dest="regional_taxa",
                      help="Regional/ecological prior TSV (from 'fillet plausibility'). "
                           "Applied to all samples in the batch.")
    bmet.add_argument(
        "--fossil-table", dest="fossil_table", default=None, metavar="FILE",
        help="Fossil occurrence TSV with columns taxid/taxname/evidence_type/notes "
             "(from 'fillet plausibility --fossil-table'). Applied to all samples in the batch. "
             "Matched records gain fos_support=True in TaxonSummary.",
    )
    bmet.add_argument(
        "--mode", default="auto", dest="mode",
        choices=["auto", "bacteria-genome", "animal-mito", "plant-chloroplast", "fungi-its", "mixed"],
        help="Classification mode profile. See 'fillet classify --help' for details.",
    )
    bmet.add_argument(
        "--threads-per-sample", type=int, default=16, dest="threads_per_sample", metavar="N",
        help="Minimum threads to give each sample during Phase 3 align+classify (default: 16). "
             "Controls how many samples run in parallel: parallel = --threads ÷ N. "
             "lastal scales well to ~16–32t; values above 32 give diminishing returns. "
             "The shared LAST DB is read-only page cache — not duplicated per parallel sample. "
             "Example: --threads 100 --threads-per-sample 20 → 5 samples × 20t each.",
    )
    add_lca_override_args(bmet)
    add_benchmark_args(bmet)
    add_read_ledger_args(bmet)

    dcv = sub.add_parser(
        "deconvolve",
        help="After-action within-clade deconvolution: re-analyse specific ambiguous clades "
             "using a targeted mini reference DB. Recommended for bone samples with high "
             "endogenous content, or any clade where you want sharper species-level resolution.",
    )
    dcv.add_argument(
        "--sample-dir", required=True, dest="sample_dir", metavar="DIR",
        help="Fillet output directory containing *.taxon_summary.tsv and *.read_assignments.tsv. "
             "Also reads/updates *.fillet if present (falls back to *.viewer.sqlite).",
    )
    dcv.add_argument(
        "--clades", nargs="+", dest="clades", metavar="TAXON",
        help="Taxon names or taxids to deconvolve. If omitted, auto-detects all ambiguous "
             "clades (genus/family level with ≥2 species-level assignments).",
    )
    add_taxonomy_args(dcv, required=True)
    dcv.add_argument(
        "--db", dest="blast_db_dir", metavar="BLAST_DB_DIR",
        help="Directory containing the NCBI NT BLAST+ database (the directory that holds nt.nal "
             "and the nt.* files). Required when building per-clade mini databases for enhanced "
             "resolution. Pass alongside --index for fast extraction without a blastdbcmd scan.",
    )
    dcv.add_argument(
        "--index", dest="mini_db_index_path", metavar="INDEX_TSV_GZ",
        help="Path to the pre-built NT accession index (nt_accession_index.tsv.gz). "
             "Speeds up mini-DB sequence selection by avoiding a full blastdbcmd metadata scan.",
    )
    dcv.add_argument(
        "--query", dest="query_fasta", metavar="FASTA",
        help="Original query reads (FASTA/FASTQ). Optional — mini-DB re-alignment uses "
             "read sequences stored in read_assignments.tsv (read_sequence field).",
    )
    dcv.add_argument("--threads", type=int, default=_DEFAULT_THREADS,
                     help=f"Threads for the mini-DB build and alignment (default: {_DEFAULT_THREADS} = 80%% of available CPUs).")
    dcv.add_argument(
        "--max-clade-seqs", type=int, default=5000, dest="max_clade_seqs_per_taxon", metavar="N",
        help="Max reference sequences per taxon in mini DBs (default: 5000).",
    )
    dcv.add_argument(
        "--max-clade-db-mb", type=float, default=100.0, dest="max_clade_db_mb",
        help="Max FASTA size (MB) per mini-DB before subsampling (default: 100).",
    )
    dcv.add_argument(
        "--mini-db-timeout-min", type=float, default=30.0, dest="mini_db_timeout_min",
        help="Max minutes for per-clade mini-DB build; 0 = no limit (default: 30).",
    )
    dcv.add_argument(
        "--min-species-reads", type=int, default=10, dest="min_species_reads",
        help="Minimum reads per species to include in deconvolution (default: 10). "
             "Lower for targeted analysis of low-coverage clades.",
    )
    dcv.add_argument(
        "--min-clade-reads", type=int, default=20, dest="min_clade_reads",
        help="Minimum total reads in clade to trigger deconvolution (default: 20).",
    )
    dcv.add_argument(
        "--sensitivity", default="balanced",
        choices=["fast", "balanced", "thorough", "exhaustive"],
        dest="sensitivity",
        help=(
            "Mini-DB build sensitivity (default: balanced). Controls the depth of "
            "haplogroup sampling and the taxonomic scope of reference sequences. "
            "fast: observed genera, 5 mt/taxon, ~1-3 min/clade. "
            "balanced: observed families, 15 mt/taxon, ~5-15 min/clade (recommended). "
            "thorough: observed families, 30 mt/taxon, ~15-45 min/clade. "
            "exhaustive: full clade, 50 mt/taxon, ~30-120 min/clade."
        ),
    )
    dcv.add_argument(
        "--prefix", default=None,
        help="Output file prefix. Auto-detected from existing *.taxon_summary.tsv if omitted.",
    )
    dcv.add_argument(
        "--no-length-normalize", action="store_true", dest="no_length_normalize",
        help="Disable reference-length normalization in the EM E-step (not recommended). "
             "By default, emission probabilities are divided by relative reference size to "
             "correct for database representation bias across species.",
    )
    dcv.add_argument(
        "--estimate", action="store_true", dest="estimate_runtime",
        help="Estimate deconvolution runtime at all sensitivity levels and exit without running. "
             "Useful for deciding which sensitivity to use before committing to a long job.",
    )

    mg = sub.add_parser(
        "merge",
        help="Merge two or more Fillet databases (.fillet) into one.",
        description="Merge several per-sample .fillet databases into one database so that they can be "
                    "browsed together (for example as a stratigraphic series) in the GUI.",
    )
    mg.add_argument(
        "--input", "-i",
        nargs="+",
        required=True,
        metavar="DB",
        help="Two or more .fillet files to merge (in order; first DB's taxonomy wins).",
    )
    mg.add_argument(
        "--output", "-o",
        required=True,
        metavar="OUT",
        help="Path for the merged output .fillet file.",
    )
    mg.add_argument(
        "--select-samples", nargs="+", metavar="SAMPLE",
        help="Include only these sample IDs in the merged output (applied per source).",
    )
    mg.add_argument(
        "--exclude-samples", nargs="+", metavar="SAMPLE",
        help="Exclude these sample IDs from the merged output.",
    )
    mg.add_argument(
        "--overwrite", action="store_true", default=False,
        help="Allow --output to overwrite an existing file (default: refuse).",
    )
    mg.add_argument(
        "--stage", choices=["records", "alignment", "screening"], default="records",
        help=(
            "'records' (default): concatenate --input databases as-is, each kept as its "
            "own distinct sample in --output -- a storage/viewing convenience, no "
            "reclassification. "
            "'alignment': pool each --input sample's ALREADY-ALIGNED evidence (its "
            "existing .last.maf + preprocessed query FASTA, auto-discovered from its "
            "pipeline_runtime.json) into ONE new combined pseudo-sample and classify it "
            "once -- skips re-preprocessing and re-screening entirely, since every source "
            "was already independently preprocessed+screened. Every --input must resolve "
            "to exactly one sample and must have been aligned against the SAME reference "
            "database. "
            "'screening': pool each --input sample's already-PREPROCESSED (but not yet "
            "screened) query FASTA and screen+align+classify the pool once -- skips "
            "re-preprocessing only; screening/alignment are re-run fresh against "
            "--kraken-db/--blast-db-dir, so sources need not share a prior reference "
            "database. For either reclassify stage, --output is written as a fresh "
            "single-sample .fillet (not a concatenation of the inputs) whose sample ID is "
            "the --output file name (which must differ from every input sample ID); the "
            "pipeline's working files go in a new <name>_merge_work folder beside it, and "
            "no source run is modified."
        ),
    )
    mg.add_argument(
        "--nodes", metavar="NODES_DMP", default=None,
        help="NCBI nodes.dmp, required for --stage alignment/screening (auto-discovered "
             "from a source sample's own pipeline_params if omitted).",
    )
    mg.add_argument(
        "--names", metavar="NAMES_DMP", default=None,
        help="NCBI names.dmp, used alongside --nodes for --stage alignment/screening.",
    )
    mg.add_argument(
        "--kraken-db", metavar="DIR", default=None,
        help="KrakenUniq/Kraken2 screening DB, required for --stage screening "
             "(auto-discovered from a source sample's own pipeline_params if omitted).",
    )
    mg.add_argument(
        "--blast-db-dir", metavar="DIR", default=None,
        help="BLAST NT database directory, required for --stage screening "
             "(auto-discovered from a source sample's own pipeline_params if omitted).",
    )
    mg.add_argument(
        "--threads", type=int, default=_DEFAULT_THREADS,
        help="Threads for the --stage alignment/screening classify pass (default: %(default)s).",
    )
    mg.add_argument(
        "--allow-mixed-settings", action="store_true", default=False,
        help="For --stage alignment/screening: proceed even when the source samples were run "
             "with different settings (LAST -m/-e, --ref-mode, e-value, reference/Kraken "
             "databases, config, classification thresholds). By default the merge refuses and "
             "names each differing parameter. The merge otherwise inherits the sources' "
             "common settings; with this flag the disagreeing ones come from --settings-from, "
             "or from the CLI defaults if that is not given.",
    )
    mg.add_argument(
        "--settings-from", metavar="SAMPLE", default=None,
        help="With --allow-mixed-settings: take the disagreeing settings from this source "
             "sample ID instead of the CLI defaults.",
    )

    # ── batch-status ───────────────────────────────────────────────────────────
    bs = sub.add_parser(
        "batch-status",
        help="Show batch progress summary without re-running.",
        description="Print a per-sample progress table for a running or finished 'fillet batch' "
                    "(read from batch_progress.json in the output directory). Changes nothing.",
    )
    bs.add_argument("--outdir", "-o", required=True, help="Batch output directory (contains batch_progress.json).")

    # ── migrate-output ─────────────────────────────────────────────────────────
    mig = sub.add_parser(
        "migrate-output",
        help="Migrate an output folder from Fillet 0.8 or earlier to the current layout.",
        description=(
            "Moves *.viewer.sqlite files into Libraries/ and renames them to *.fillet. "
            "Moves per-sample subdirectories into RunData/, merging away the vestigial "
            "numbered '01_sample/' scheme some older runs left behind. Moves flat "
            "per-sample TSV/HTML/JSON outputs into Analyses/<sample>/, and flat benchmark "
            "files (plus any ad hoc comparison/ figures) into Benchmarks/. Moves an "
            "existing top-level Comparisons/ or Merged-Replicates/ into their new home "
            "under Libraries/ (renamed Batched-Compare/ and Merged-Replicates/ "
            "respectively). Creates Analyses/, Metadata/, Benchmarks/, and "
            "Libraries/Batched-Compare/, Libraries/Merged-Replicates/ directories. All "
            "moves are non-destructive (originals are only removed after successful "
            "copy). Use --dry-run to preview."
        ),
    )
    mig.add_argument("outdir", metavar="OUTDIR", help="Batch or metagenome output directory to migrate.")
    mig.add_argument("--dry-run", action="store_true", default=False,
                     help="Print what would be moved without making changes.")

    # ── export-unassigned ─────────────────────────────────────────────────────
    eu = sub.add_parser(
        "export-unassigned",
        help="Export all unassigned/unclassified reads from a .fillet file as TSV.",
        description=(
            "Queries the read_assignment table in a .fillet database and writes every "
            "unclassified read (assigned taxid 0) to a TSV file. Classified reads whose "
            "status carries extra annotation tags (e.g. 'assigned;em_refined') are not "
            "included. Useful for inspecting why reads were not classified and for LCA "
            "parameter tuning."
        ),
    )
    eu.add_argument("db", metavar="FILLET_DB", help="Path to the .fillet database.")
    eu.add_argument("--output", "-o", metavar="FILE", default=None,
                    help="Output TSV file (default: stdout).")
    eu.add_argument("--status", nargs="+", metavar="STATUS", default=None,
                    help="Keep only reads whose raw status column exactly equals one of these "
                         "values, e.g. unclassified:no_alignment unclassified:no_candidate_hits "
                         "(default: all unassigned). Other unclassified outcomes are compound "
                         "strings with taxon names embedded, so omit --status and inspect the "
                         "status column instead.")
    eu.add_argument("--sample", metavar="SAMPLE_ID", default=None,
                    help="Restrict to a single sample_id.")
    eu.add_argument("--max-reads", type=int, default=0, metavar="N",
                    help="Limit output to N reads (0 = no limit).")

    # ── supplementary-report ──────────────────────────────────────────────────
    sr = sub.add_parser(
        "supplementary-report",
        help="Write a single, publication-ready per-taxon evidence table.",
        description=(
            "Combines every authenticity-relevant metric Fillet computes (damage, breadth, "
            "stacking/window metrics, composite authenticity, evidence tier, blank "
            "fraction, ecological/fossil support, fragment-length stats) with per-taxon "
            "read-level aggregates not summarized elsewhere (mean/min/max percent identity, "
            "mean bitscore, mean e-value) into one flat table, suitable for direct use as a "
            "manuscript supplementary data file. Writes TSV always, and an Excel workbook "
            "(with a second 'Field Notes' sheet) if openpyxl is installed. This is "
            "automatically written alongside taxon_summary.tsv at the end of every "
            "`fillet metagenome`/`fillet batch` run unless --no-supplementary-report is "
            "passed; use this command to regenerate it later for an existing .fillet file."
        ),
    )
    sr.add_argument("db", metavar="FILLET_DB", help="Path to the .fillet database.")
    sr.add_argument("--output", "-o", metavar="PREFIX", default=None,
                    help="Output path prefix (default: alongside the input .fillet file, "
                         "same basename).")
    sr.add_argument("--no-xlsx", dest="write_xlsx", action="store_false", default=True,
                    help="Skip writing the Excel workbook even if openpyxl is installed.")

    # ── auth-overview (W62) ───────────────────────────────────────────────────
    ao = sub.add_parser(
        "auth-overview",
        help="Write the authenticity overview PDF (all taxa, by kingdom) for an existing .fillet file.",
        description=(
            "Fully editable vector PDF (live text, no raster, white page by default) showing ALL taxa the "
            "classifier assigned reads to, organised by kingdom: posterior vs reads, damage vs breadth and "
            "C vs A scatter plots coloured by evidence tier, the largest taxa of each kingdom labelled, a "
            "combined panel plus one panel per kingdom, and a legend page. Written automatically at the end of "
            "every run (config [export] auth_overview_pdf = true); use this command for existing files. "
            "Read-only on the .fillet file: classification outputs are never touched."
        ),
    )
    ao.add_argument("db", metavar="FILLET_DB", help="Path to the .fillet database.")
    ao.add_argument("--out", "-o", metavar="PDF", default=None,
                    help="Output PDF (default: <name>_auth_overview.pdf next to the .fillet file).")
    ao.add_argument("--x-metric", dest="x_metric", default="spoke",
                    choices=["spoke", "breadth", "bins", "obs-exp", "depth"],
                    help="x axis of the damage-vs-coverage plots: spoke = the RELIC Coverage spoke (default, as in the "
                         "GUI); breadth = fraction of bases covered; bins = coarse 200-bin coverage; obs-exp = observed / "
                         "expected coverage under random placement; depth = mean depth (log). A footnote names the metric.")
    from .export_theme import add_cli_flag as _add_theme_flag
    _add_theme_flag(ao)

    # ── score-simulation ───────────────────────────────────────────────────────
    ss = sub.add_parser(
        "score-simulation",
        help="Grade an existing run's calls against known ART/gargammel simulation ground truth.",
        description=(
            "Recovers each read's TRUE source taxon by parsing its read ID's embedded "
            "reference accession (the ART/gargammel convention: "
            "'<accession>:<strand>:<start>:<end>:<frag>/<mate>') and resolving it via an "
            "NT accession index -- no manual per-species read-count file needed. Grades "
            "every read's actual classification call against that truth into 6 severity "
            "categories (TP_exact/near_TP/pTP/FP_moderate/FP_severe/unclassified) using "
            "the same lineage-distance math as the project's TAS scorer. Works against "
            "EITHER a raw *.read_assignments.tsv OR an existing .fillet database (input "
            "format auto-detected from the file), so a run can be scored retroactively "
            "even after its intermediate TSVs have been cleaned up/compressed away. "
            "This is the standalone form of the scoring that '--simulation' auto-runs "
            "inline at the end of a 'fillet batch'/'fillet metagenome' run."
        ),
    )
    ss.add_argument("input", metavar="INPUT",
                     help="Path to a *.read_assignments.tsv OR a .fillet database.")
    ss.add_argument("--sample", metavar="SAMPLE_ID", default=None,
                     help="Restrict to a single sample_id (only meaningful for a "
                          "multi-sample .fillet database; ignored for a TSV input, "
                          "which is always single-sample).")
    ss.add_argument("--nt-index", dest="sim_nt_index", default=None, metavar="FILE",
                     help="Path to the NT accession index (nt_accession_index.tsv.gz, "
                          "built by 'fillet build-nt-index') used to resolve each read's "
                          "true source accession to a taxid. At least one of this or "
                          "--manifest is required.")
    ss.add_argument("--manifest", dest="sim_manifest", default=None, metavar="FILE",
                     help="Offline, index-independent alternative (or supplement) to "
                          "--nt-index: a CSV/TSV mapping simulated-read accessions to "
                          "their true taxid and/or species name, for when a simulation's "
                          "original reference accessions are no longer in the current NT "
                          "snapshot. Tried AFTER --nt-index, only for accessions it "
                          "couldn't resolve. Include an explicit 'taxid' column (preferred "
                          "over the species name, which can fail on synonyms/renamed taxa); "
                          "accessions match tolerant of version suffixes and the NZ_ prefix. "
                          "See fillet.simulation.load_ground_truth_manifest.")
    ss.add_argument("--strict", dest="sim_strict", action="store_true", default=False,
                     help="Fail if any reference accession/species cannot be resolved to a "
                          "taxid (checked up front against --manifest, and again at scoring "
                          "time). Without it, unresolved accessions are excluded with a loud "
                          "WARNING and listed in {PREFIX}.simulation_unresolved_truth.tsv.")
    add_taxonomy_args(ss, required=True)
    ss.add_argument("--output", "-o", metavar="PREFIX", default=None,
                     help="Output path prefix for {PREFIX}.simulation_reads.tsv / "
                          "{PREFIX}.simulation_summary.tsv (default: alongside the input, "
                          "same basename).")
    ss.add_argument("--min-resolution-fraction", type=float, default=0.5,
                     dest="sim_min_resolution_fraction", metavar="FRACTION",
                     help="Minimum fraction of read-header accessions that must resolve "
                          "to a taxid before ground truth is trusted (default: 0.5). "
                          "Refuses to run below this -- a low resolution rate usually "
                          "means the input isn't ART/gargammel-simulated data.")
    ss.add_argument("--dedup-dropped-file", dest="sim_dedup_dropped_file", default=None, metavar="FILE",
                     help="Optional: path to a {prefix}.dedup_dropped.txt file (written by "
                          "preprocess_reads() when --track-dropped-reads was used for the "
                          "original run). When given, reads dropped as PCR duplicates are "
                          "graded as true negatives (TN) instead of counted as lost.")
    ss.add_argument("--query-fasta", dest="sim_query_fasta", default=None, metavar="FILE",
                     help="Optional: the POST-dedup query FASTA/FASTQ (gzip ok) this run actually "
                          "aligned (e.g. <sample>.dedup.fasta) -- NOT gargammel/ART's raw "
                          "pre-dedup output; PCR-duplicate reads are removed before this file is "
                          "written, so passing the raw file instead would badly under-report "
                          "recall_of_input/mean_tas_of_input. Without it, n_simulated/recall/"
                          "mean_tas are computed "
                          "only over reads that produced an assignment row -- a read with zero "
                          "LAST alignment blocks is invisible to those metrics, which silently "
                          "inflates recall/TAS whenever a real never-aligned fraction exists "
                          "(common on short/variable-length simulated fragments). When given, "
                          "adds n_input_reads/n_never_aligned/recall_of_input/mean_tas_of_input "
                          "columns computed against the TRUE simulated read count per taxon, "
                          "alongside (never replacing) the existing n_simulated/recall/mean_tas "
                          "columns. Lets an already-completed run be re-scored post hoc with no "
                          "reclassification needed.")
    ss.add_argument("--simulation-metadata", dest="sim_metadata_file", default=None, metavar="FILE",
                     help="Optional descriptive context for this simulated run (damage/"
                          "fragment-length params, read length, simulated age, tool, or any "
                          "free-form note), written to {PREFIX}.simulation_metadata.tsv and "
                          "persisted into the .fillet database if INPUT is one -- never used "
                          "in scoring itself. 2-column TSV: 'key<TAB>value' per line. See "
                          "fillet.simulation.SIMULATION_METADATA_FIELDS for recognized keys.")

    # ── bait-eval ──────────────────────────────────────────────────────────────
    be = sub.add_parser(
        "bait-eval",
        help="Evaluate a FlyForge bait panel's on/off-target hybridization-capture specificity.",
        description=(
            "Imports a FlyForge bare-bait FASTA (no T7/amplification-primer sites) and runs "
            "every bait through the real fillet pipeline shape -- Kraken[Uniq] screening -> "
            "subset LAST database -> lastal alignment -> RELIC-LCA -- pointed at the full NT "
            "database rather than a curated small reference, with a bait-tuned classification "
            "profile (no damage-aware scoring matrix; looser identity/candidate-inclusion "
            "floors reflecting hybridization capture's real tolerance for sequence divergence, "
            "vs. Fillet's own tighter defaults for calling a real ancient read's species "
            "identity with forensic confidence). Reports two independent things per bait: "
            "(1) taxonomic distance to its own intended target when classified "
            "(fillet.simulation.categorize_call's TP_exact/near_TP/.../FP_severe vocabulary), "
            "and (2) whether any non-target kingdom's best NT hit rivals or beats the bait's "
            "best hit within the resolved target panel -- a real capture-competition risk "
            "signal, since environmental bacterial/fungal DNA routinely outnumbers the true "
            "ancient target by orders of magnitude in a real sedaDNA extract. Baits broadly "
            "conserved ACROSS the target panel's own species are never penalized (still useful "
            "for whole-genome assembly); only competition from kingdoms outside the target "
            "panel is flagged."
        ),
    )
    be.add_argument("bait_fasta", metavar="BAIT_FASTA",
                     help="FlyForge bare-bait FASTA (e.g. *_final_baits.fa / *_probes.fna).")
    be.add_argument("--kraken-db", required=True, dest="kraken_db", metavar="DIR",
                     help="KrakenUniq/Kraken2 database for first-pass screening of the bait "
                          "FASTA (baits stand in for reads).")
    be.add_argument("--screener", choices=["auto", "krakenuniq", "kraken2"], default="auto",
                     help="Screener to use (default: auto, prefers krakenuniq).")
    be.add_argument("--min-kraken-reads", type=int, default=1, dest="min_kraken_reads", metavar="N",
                     help="Minimum reads for a screened taxon to enter the subset LAST DB "
                          "(default: 1 -- much lower than real-sample classification's default "
                          "of 5, since each bait is its own tiny one-read 'sample' and a rare "
                          "but real off-target competitor is exactly what this tool exists to "
                          "surface, not filter away before alignment).")
    be.add_argument("--min-kraken-unique-kmers", type=int, default=20, dest="min_kraken_unique_kmers", metavar="N",
                     help="KrakenUniq only: minimum unique k-mers for a screened taxon "
                          "(default: 20, looser than real-sample classification's 50).")
    be.add_argument("--max-seed-rank", default="family", dest="max_seed_rank", metavar="RANK",
                     help="Drop screened taxa above this rank BEFORE expanding to their "
                          "descendant clade (default: family, same as real-sample "
                          "classification). KrakenUniq/Kraken2 report rows are clade-cumulative, "
                          "so an overly-broad ancestor (root, a kingdom) routinely passes any "
                          "--min-kraken-reads threshold -- always rank-filtered regardless of "
                          "that setting. The resolved target panel's own taxa bypass this "
                          "filter and are always kept.")
    be.add_argument("--max-seqs-per-taxon", type=int, default=20, dest="max_seqs_per_taxon", metavar="N",
                     help="Cap sequences extracted per screened taxon (default: 20). A heavily "
                          "sequenced species (tens of thousands of NT deposits -- genome "
                          "assemblies, SNP studies, repeated mitogenome submissions) makes the "
                          "subset DB's per-taxon sequence VOLUME large even with a small taxon "
                          "count; confirmed live, this can make LAST's default seeding miss even "
                          "a bait's own perfect self-match. Works together with --last-m.")
    be.add_argument("--blast-db-dir", required=True, dest="blast_db_dir", metavar="DIR",
                     help="Directory containing the full NT BLAST+ database volumes, used to "
                          "extract the subset LAST database's sequences.")
    add_taxonomy_args(be, required=True)
    be.add_argument("--outdir", "-o", required=True, metavar="DIR",
                     help="Output directory for the screening/alignment workdir + report TSVs.")
    be.add_argument("--prefix", default="bait_eval", metavar="PREFIX",
                     help="Filename prefix for output files (default: bait_eval).")
    be.add_argument("--target-taxa", dest="target_taxa_file", default=None, metavar="FILE",
                     help="Explicit ref_hint/accession -> taxid table for target references "
                          "not (yet) resolvable via --nt-index (e.g. an unpublished assembly). "
                          "Tried before --nt-index for every bait's source reference.")
    be.add_argument("--nt-index", dest="nt_accession_index_path", default=None, metavar="FILE",
                     help="NT accession index (nt_accession_index.tsv.gz, built by "
                          "'fillet build-nt-index') for automatic target-taxon resolution from "
                          "each bait's own source-reference accession. At least one of this or "
                          "--target-taxa is required.")
    be.add_argument("--margin-threshold", type=float, default=0.10, dest="margin_threshold", metavar="FRACTION",
                     help="Relative capture-competition margin below which a bait is flagged "
                          "as at off-target risk even though its target technically still "
                          "wins on raw bitscore (default: 0.10).")
    be.add_argument("--evalue", default="1e-5", help="lastal e-value cutoff (default: 1e-5).")
    be.add_argument("--max-target-seqs", type=int, default=2000, dest="max_target_seqs", metavar="N",
                     help="Max target sequences retained per bait (default: 2000).")
    be.add_argument("--last-min-score", type=int, default=None, dest="last_min_score", metavar="N",
                     help="lastal -e (minimum gapped alignment score); default: LAST auto.")
    be.add_argument("--last-m", type=int, default=1000, dest="last_m", metavar="N",
                     help="lastal -m (max initial matches per query position); default: 1000, "
                          "much higher than LAST's own default (10) or real-sample "
                          "classification's usual value. bait-eval wants broad recall of "
                          "plausible off-target competitors, not LAST's default recall/speed "
                          "tradeoff -- confirmed live, -m 10 missed a bait's own perfect "
                          "self-match in a heavily-sequenced target species' subset DB.")
    be.add_argument("--custom-ref-fasta", nargs="+", default=None, dest="custom_ref_fasta", metavar="FASTA",
                     help="Extra reference FASTA(s) appended to the subset LAST DB, e.g. the "
                          "panel's own reference FASTA. Each header must carry taxid:N (as in "
                          ">ACC|taxid:N); records without one, or whose name (first header "
                          "token before '|') already exists in the NT extraction, are skipped. "
                          "The baits' own NT source accessions are always kept regardless of "
                          "--max-seqs-per-taxon; this flag covers references that are not NT "
                          "records verbatim (sub-regions, reverse complements, unpublished).")
    be.add_argument("--threads", type=int, default=_DEFAULT_THREADS, metavar="N",
                     help=f"Threads for screening/DB-build/alignment (default: 80%% of CPU "
                          f"count = {_DEFAULT_THREADS}).")
    be.add_argument("--keep-tiers", nargs="+", default=["target_specific", "borderline"], dest="keep_tiers",
                     metavar="TIER",
                     help="Recommendation tiers to include in the round-trip keep-FASTA "
                          "(default: target_specific borderline). Choices: "
                          "target_specific borderline off_target_risk off_target_dominant "
                          "target_unresolved.")
    be.add_argument("--no-keep-fasta", action="store_true", default=False, dest="no_keep_fasta",
                     help="Skip writing the round-trip keep-tier FASTA.")
    _add_severity_escalate_arg(be)
    be.add_argument("--verbose", "-v", action="store_true", default=False,
                    help="Print progress details.")

    # ── bait-eval-rescore ─────────────────────────────────────────────────────
    br = sub.add_parser(
        "bait-eval-rescore",
        help="Recompute lineage severity for an existing bait-eval TSV (no re-alignment).",
        description=(
            "Reads an existing *.bait_eval.tsv (any Fillet version) and recomputes the "
            "lineage-severity columns (call_status, severity_tier, off_target_severity) from "
            "each bait's already-assigned taxon and its target taxid, optionally escalating "
            "the recommendation (--severity-escalate-max-tier). Writes a new TSV, summary and "
            "keep-tier FASTA under --outdir; never modifies the input files and never re-runs "
            "screening or alignment."
        ),
    )
    br.add_argument("bait_eval_tsv", metavar="BAIT_EVAL_TSV",
                     help="Existing *.bait_eval.tsv written by 'fillet bait-eval'.")
    add_taxonomy_args(br, required=True)
    br.add_argument("--outdir", "-o", required=True, metavar="DIR",
                     help="Output directory (must not be the input file's own directory "
                          "if --prefix would collide with the input file name).")
    br.add_argument("--prefix", default="bait_eval_rescored", metavar="PREFIX",
                     help="Filename prefix for output files (default: bait_eval_rescored).")
    br.add_argument("--bait-fasta", dest="bait_fasta", default=None, metavar="FASTA",
                     help="Original bare-bait FASTA; when given, a keep-tier FASTA is written too.")
    br.add_argument("--keep-tiers", nargs="+", default=["target_specific", "borderline"], dest="keep_tiers",
                     metavar="TIER", help="Recommendation tiers for the keep-tier FASTA "
                                          "(default: target_specific borderline).")
    _add_severity_escalate_arg(br)

    # ── assembly-candidates ───────────────────────────────────────────────────
    ac = sub.add_parser(
        "assembly-candidates",
        help="Identify organisms with sufficient coverage for genome assembly.",
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
        description="""
Assess which classified organisms have sufficient read depth and breadth of
reference coverage to warrant reference-mapped (or de novo) genome assembly.

Fillet's classified reads are a conservative subset of the reads that would
actually map in a direct reference-mapping approach (conserved regions get
LCA-elevated, not called at species level). Depth and breadth estimates use
genome-type-specific correction factors to approximate true mappable coverage.

IMPORTANT — DB scope: viability can only be assessed for genome types that
are in the LAST database. If you ran in --ref-mode organelles, nuclear assembly
viability CANNOT be estimated (and is flagged as a limitation in the output).
To assess nuclear viability, re-run with a nuclear reference database.

Coverage classes A-D (assembly readiness; from the EXACT base-level depth of the taxon's primary reference, all direct reads;
not the T1-T6 evidence tiers):
  A — >=80% of the reference sequence covered at >=3x depth
  B — Partial: >=80% of the reference at >=1x, or >=50% at >=3x (not A)
  C — Low coverage: >=50% of the reference at >=1x (not A/B)
  D — Not a candidate: <50% of the reference covered at >=1x
  ? — coverage not evaluated (fewer than 10 direct reads or no alignment coordinates)
  (--threshold overrides only affect the legacy read-count estimate, reported as legacy_tier.)
  ⚡ — Competitive: 2+ species in same genus both class A/B with high conflict;
       do NOT assemble independently — use competitive mapping first

Output includes:
  - Primary reference accession (best hit accession from alignments)
  - Alternative accessions (ranked by alignment score)
  - Sibling species alternatives (for improved reference matching, e.g. Equus lambei
    may be a better reference than modern E. caballus for Yukon horse reads)
  - Competitive mapping recommendation when cross-genus conflicts detected

Examples:
  fillet assembly-candidates LBL-1c.fillet
  fillet assembly-candidates NHB-7.fillet --kingdom animals --min-tier A
  fillet assembly-candidates run/ --sample LBL-1c --format tsv > assembly.tsv
  fillet assembly-candidates study.fillet --nt-index /path/to/nt_accession_index.tsv.gz
""",
    )
    ac.add_argument("input", metavar="PATH",
                    help=".fillet database or batch output directory.")
    ac.add_argument("--sample", metavar="SAMPLE_ID", default=None,
                    help="Restrict to a specific sample_id.")
    ac.add_argument("--kingdom", metavar="KINGDOM", default=None,
                    choices=["animals", "plants", "bacteria", "fungi", "archaea", "other"],
                    help="Filter by kingdom.")
    ac.add_argument("--genome-type", metavar="TYPE", default=None,
                    choices=["mito", "chloroplast", "bacteria", "nuclear"],
                    dest="genome_type",
                    help="Filter to a specific genome type.")
    ac.add_argument("--min-tier", metavar="TIER", default="B",
                    choices=["A", "B", "C", "D"],
                    dest="ac_min_tier",
                    help="Minimum coverage class to include (default: B).")
    ac.add_argument("--format", "-f", choices=["table", "tsv", "json"], default="table",
                    metavar="FMT", dest="ac_fmt",
                    help="Output format: table (default), tsv, json.")
    ac.add_argument("--output", "-o", metavar="FILE", default=None,
                    help="Write to FILE instead of stdout.")
    ac.add_argument("--nt-index", metavar="FILE", default=None,
                    dest="ac_nt_index",
                    help="Path to nt_accession_index.tsv.gz for precise genome size estimates.")
    ac.add_argument("--threshold", metavar="KEY=VALUE", action="append", default=[],
                    dest="ac_thresholds",
                    help="Override a threshold, e.g. mito.tier_a_reads=30. Repeatable.")

    # ── add-gui-cache (W59) ───────────────────────────────────────────────────
    gcp = sub.add_parser(
        "add-gui-cache",
        help="Precompute GUI caches (Assembly tab now) for an existing .fillet into a <file>.guicache sidecar.",
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
        description="""
Build the precomputed GUI caches for a .fillet written before they existed (or with the
[export] gui_cache_* switches off). One sequential, rowid-ordered pass over the reads
computes, per sample x taxon x reference accession: read counts, reference length, bases at
>=1x/>=3x, breadth, mean depth, longest gap and the A-D readiness grade (same rules as the
Assembly tab), plus the Damage tab's per-taxon C->T / G->A counts and fragment lengths and the
Coverage tab's per-reference depth bins and intervals (exact over all reads; any node is a sum
over its taxa). The result is written to a SIDECAR SQLite file '<file>.guicache' next to the
original, which the GUI ATTACHes read-only (the original, possibly 10 GB, is never rewritten).
With --inplace (raw-SQLite files only) the same tables are copied into the .fillet instead,
in one transaction. The sidecar records which file it was built from; a mismatching sidecar
is ignored by the GUI. Refuses to run while another process is writing the file.

Examples:
  fillet add-gui-cache Libraries/LBL-1c.fillet
  fillet add-gui-cache LBL-1c.fillet --threads 8 --force
  fillet add-gui-cache LBL-1c.fillet --dry-run
  fillet add-gui-cache LBL-1c.fillet --check          # cache == live computation on a sample of taxa
""",
    )
    gcp.add_argument("input", metavar="FILE", help=".fillet database.")
    gcp.add_argument("--only", metavar="NAME", action="append", default=None,
                     help="Cache to build (repeatable). Registered: assembly (Assembly tab), topn (Alignment tab "
                          "top-500 rowids per taxon, index-only), damage (Damage tab counts per taxon), coverage "
                          "(Coverage tab depth bins + intervals per taxon/reference), annotations (gene features "
                          "parsed from GenBank records already in the annotation cache; no network: use "
                          "`fillet fetch-annotations` to fetch them). Default: all registered; "
                          "assembly/damage/coverage share ONE pass over the reads.")
    gcp.add_argument("--force", action="store_true", help="Rebuild even if a valid cache already exists.")
    gcp.add_argument("--sample", metavar="SAMPLE_ID", default=None,
                     help="Only scan this sample's reads (result is marked partial and not used by the GUI).")
    gcp.add_argument("--threads", type=int, default=1, metavar="N",
                     help="Concurrent rowid-range scanners (default 1: the scan is NFS/I-O bound, so more threads "
                          "help little and load a shared host; each thread reuses one read-only connection).")
    gcp.add_argument("--nice", type=int, default=0, metavar="N",
                     help="Raise this process's niceness by N (e.g. 19) before scanning; for I/O also prefix the "
                          "command with `ionice -c3`.")
    gcp.add_argument("--limit-reads", type=int, default=None, metavar="N", dest="limit_reads",
                     help="Benchmark only: scan the first N read rows (marked partial, never used by the GUI).")
    gcp.add_argument("--dry-run", action="store_true", dest="dry_run",
                     help="Report what would be done (nothing is written).")
    gcp.add_argument("--inplace", action="store_true",
                     help="Write the tables into the .fillet itself instead of a sidecar (raw SQLite only).")
    gcp.add_argument("--out", metavar="PATH", default=None,
                     help="Sidecar path (default <file>.guicache; the GUI only looks at the default).")
    gcp.add_argument("--check", action="store_true",
                     help="Verify the existing cache against an independent live computation on a sample of taxa.")
    gcp.add_argument("--check-taxa", type=int, default=20, metavar="N", dest="check_taxa",
                     help="Number of taxa to verify with --check (default 20).")

    # ── fetch-annotations (W65) ───────────────────────────────────────────────
    fa = sub.add_parser(
        "fetch-annotations",
        help="Pre-fetch GenBank annotations (gene tracks) for the reference accessions a .fillet shows.",
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
        description="""
Make the gene annotations of the references shown in a .fillet ready before the viewer asks for them.
The accession list is derived from the file as the viewer shows it (taxa with direct reads; the Assembly /
Coverage caches when present, else bounded indexed queries - no payload is read). For each accession the
local sources are tried first (the annotation cache ~/.cache/fillet/annotations, directories / multi-record
GBFF files given with --local-dir or [annotations] local_dirs), then NCBI efetch (db=nuccore,
rettype=gbwithparts) in small batches: at most 3 requests/s (10/s with an NCBI API key in the environment
variable named by --api-key-env), retry with backoff, resumable (cached records are never fetched again),
atomic writes. Finally the compact 'annotations' GUI cache (gui_annotations in <file>.guicache) is rebuilt
so the alignment window and Coverage tab use it automatically. Offline or failing network = a summary, never
an error. Nothing about the reads is sent to NCBI: only accession numbers.

Examples:
  fillet fetch-annotations Libraries/LBL-1c.fillet --dry-run
  fillet fetch-annotations Libraries/LBL-1c.fillet --taxa top:50
  fillet fetch-annotations Libraries/LBL-1c.fillet --offline --local-dir /data/genbank_records
""",
    )
    fa.add_argument("input", metavar="FILE", help=".fillet database.")
    fa.add_argument("--taxa", default="all-shown", metavar="SPEC",
                    help="top:N (N busiest taxa), all-shown (default: every taxon with >=10 direct reads) or a text "
                         "file of taxids and/or accessions.")
    fa.add_argument("--cache", default=None, metavar="DIR",
                    help="Annotation cache directory (default ~/.cache/fillet/annotations or $FILLET_ANNOT_CACHE).")
    fa.add_argument("--local-dir", action="append", default=[], metavar="PATH", dest="local_dirs",
                    help="Local GenBank directory (<accession>.gb/.gbk/.gbff[.gz]) or multi-record GBFF file; "
                         "repeatable; searched before the network.")
    fa.add_argument("--offline", action="store_true", help="Never use the network (local sources + cache only).")
    fa.add_argument("--max-records", type=int, default=None, metavar="N", dest="max_records",
                    help="Fetch at most N references (most important first). Default [annotations] max_records (300).")
    fa.add_argument("--dry-run", action="store_true", dest="dry_run",
                    help="Print what would be fetched (counts, estimated size); nothing is downloaded or written.")
    fa.add_argument("--api-key-env", default="NCBI_API_KEY", metavar="VAR", dest="api_key_env",
                    help="Environment variable holding an NCBI API key (raises the limit to 10 requests/s).")
    fa.add_argument("--no-table", action="store_true", dest="no_table",
                    help="Only fill the cache directory; do not (re)build the gui_annotations table.")
    fa.add_argument("--workers", type=int, default=1, metavar="N", help="Concurrent request workers (1-2; default 1).")
    fa.add_argument("--config", default=None, help="Config TOML ([annotations] section).")

    # ── make-readme ───────────────────────────────────────────────────────────
    mr = sub.add_parser(
        "make-readme",
        help="(Re)generate 00_README.txt, 00_INDEX.tsv, 00_RUN_INFO.json and per-sample READMEs for a run folder.",
        description="Describe a finished, interrupted or classify-only run folder: writes 00_README.txt, "
                    "00_INDEX.tsv, 00_RUN_INFO.json (+ COMMAND.txt if absent) at the run root and "
                    "Analyses/<sample>/<sample>.README.txt. Only small files are read; results are never modified.",
    )
    mr.add_argument("run_dir", help="Run folder (the one containing Analyses/ and Libraries/).")
    mr.add_argument("--no-sample-readmes", action="store_true", dest="no_sample_readmes",
                    help="Skip the per-sample README files.")
    mr.add_argument("--verify", action="store_true",
                    help="Also write VERIFY.txt (completeness check; exit status 1 if it fails).")
    mr.add_argument("--migrate-final-names", action="store_true", dest="migrate_final_names",
                    help="For runs made before the rename: create <s>.FINAL_read_classifications.tsv "
                         "(ALL-CAPS FINAL_* header) from the old <s>.final_classifications.tsv. Old file kept.")
    mr.add_argument("--status", default="finished", choices=["finished", "running", "interrupted"],
                    help="Status label to record (default: finished).")

    # ── read-fate ─────────────────────────────────────────────────────────────
    rf = sub.add_parser(
        "read-fate",
        help="Report what happened to every read through the pipeline.",
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
        description="""
Report the fate of every read input to the Fillet pipeline, from raw sequencer
output through preprocessing, screening, alignment, and RELIC-LCA classification.

Sources (combined automatically):
  pipeline_summary.json  — pre-classification stage counts (in RunData/<sample>/)
  .fillet SQLite         — per-read classification fates (read_fate_summary table)
  read_assignment table  — per-read detail for reads that reached classification

Outputs a funnel table showing counts and percentages at each stage:
  Input → [dedup/adapter/length dropped] → Alignment →
  [Classified | EM demoted | LCA broad | Rank capped | No hits | Novel]

Per-read name tracking for preprocessing drops is NOT yet available (counts only).
Reads that reach RELIC-LCA are fully traceable by read name via the read_assignment
table (`fillet export-unassigned` for unclassified reads).

Examples:
  fillet read-fate myrun/Libraries/sample.fillet
  fillet read-fate myrun/ --sample LBL-1c --format tsv
  fillet read-fate myrun/ --all-samples --format table > fate_report.txt
  fillet read-fate myrun/Libraries/sample.fillet --read-id NC_035568:+:5610:5661:51b20-2/1
  fillet read-fate myrun/Libraries/sample.fillet --export-tsv all_reads_fate.tsv
""",
    )
    rf.add_argument("input", metavar="PATH",
                    help=".fillet database or batch output directory.")
    rf.add_argument("--sample", metavar="SAMPLE_ID", default=None,
                    help="Restrict to a specific sample_id.")
    rf.add_argument("--all-samples", action="store_true",
                    help="Report all samples (default when no --sample given).")
    rf.add_argument("--format", "-f", choices=["table", "tsv", "json"], default="table",
                    metavar="FMT", dest="fate_fmt",
                    help="Output format: table (default), tsv, json.")
    rf.add_argument("--output", "-o", metavar="FILE", default=None,
                    help="Write to FILE instead of stdout.")
    rf.add_argument("--read-id", metavar="READ_ID", default=None,
                    help="Look up the fate of one specific read by its read_id "
                         "(requires a .fillet database, not a batch directory). "
                         "Reports whether the read's assigned taxon was later "
                         "removed by a hard taxon-level filter.")
    rf.add_argument("--export-tsv", metavar="FILE", default=None,
                    help="Export the resolved fate of EVERY read in the database "
                         "to FILE (TSV), including filter-removal attribution. "
                         "Requires a .fillet database, not a batch directory.")
    rf.add_argument("--rebuild-ledger", action="store_true", dest="rebuild_ledger",
                    help="Build a read-fate ledger for an ALREADY-COMPLETED run, "
                         "from files already on disk -- no re-run required. Works "
                         "even for runs made before --read-ledger existed (recovers "
                         "adapter-remnant/dedup drops via reconstruct_preprocess_drops(), "
                         "and always closes the zero-alignment gap from dedup.fasta "
                         "alone); automatically prefers real per-read tracking files "
                         "over reconstruction when a run already has them (e.g. "
                         "--read-ledger was off but preprocessing tracking wasn't). "
                         "PATH must be a batch/metagenome output directory, not a "
                         ".fillet file. Rebuilds --sample if given, else every sample "
                         "found under Libraries/.")
    rf.add_argument("--ledger-tier", choices=["compact", "full"], default="compact",
                    dest="ledger_tier",
                    help="Tier for --rebuild-ledger (default: compact).")
    rf.add_argument("--ledger-format", choices=["csv.gz", "tsv.gz", "csv", "tsv"], default="csv.gz",
                    dest="ledger_format",
                    help="File format/compression for --rebuild-ledger (default: csv.gz).")

    # ── compress ──────────────────────────────────────────────────────────────
    cmp = sub.add_parser(
        "compress",
        help="Compress a .fillet or .fltcomp database for sharing or archiving.",
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
        description="""
Compress a Fillet database (.fillet / .fltcomp / .viewer.sqlite) into a compact
archive for sharing with collaborators or long-term storage.

Fillet databases compress extremely well (~10× typical ratio) because SQLite page
structure and alignment records are highly repetitive.

Formats:
  zip (default) — Standard ZIP archive (zip + metadata.json sidecar). Readable
                  on Windows/macOS/Linux without any special software.
                  Python stdlib only; no extra dependencies.

  zst            — Zstandard stream. Slightly smaller and faster than zip; uses
                   all available CPU cores. Requires: pip install zstandard

A metadata.json sidecar is embedded in the zip archive (not available for .zst).
It contains: fillet version, creation date, sample list, taxon count, total reads.

Examples:
  fillet compress LBL-1c.fillet
  fillet compress NHB-7.fillet --format zst --level 9
  fillet compress *.fillet --outdir /share/collaborators/
  fillet compress study.fltcomp --info   # show what's inside without decompressing
""",
    )
    cmp.add_argument("input", nargs="+", metavar="FILE",
                     help="One or more .fillet / .fltcomp / .viewer.sqlite files to compress.")
    cmp.add_argument("--output", "-o", metavar="FILE", default=None,
                     help="Output archive path (only valid for a single input file).")
    cmp.add_argument("--outdir", metavar="DIR", default=None,
                     help="Output directory for compressed files (batch mode).")
    cmp.add_argument("--format", "-f", choices=("zip", "zst"), default="zip",
                     dest="compress_fmt",
                     help="Archive format: zip (default, portable) or zst (fastest/smallest).")
    cmp.add_argument("--level", "-l", type=int, default=9, metavar="N",
                     help="Compression level: 1–9 for zip; 1–22 for zst (default: 9).")
    cmp.add_argument("--info", action="store_true", default=False,
                     help="Print metadata from an existing archive without decompressing it.")
    cmp.add_argument("--overwrite", action="store_true", default=False,
                     help="Overwrite existing output files.")

    # ── decompress ────────────────────────────────────────────────────────────
    dcmp = sub.add_parser(
        "decompress",
        help="Decompress a .fillet.zip or .fillet.zst archive back to a SQLite database.",
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
        description="""
Decompress a compressed Fillet archive (.zip or .zst) back to a SQLite database.

Supports both zip (--format zip) and zstandard (.zst) archives created by
`fillet compress`. The decompressed file is a regular .fillet / .fltcomp / .viewer.sqlite
that can be opened by `fillet gui`, `fillet view`, or any SQLite browser.

Examples:
  fillet decompress LBL-1c.fillet.zip
  fillet decompress NHB-7.fillet.zst --outdir /data/
  fillet decompress *.fillet.zip --outdir /data/working/
""",
    )
    dcmp.add_argument("input", nargs="+", metavar="FILE",
                      help="One or more .zip or .zst archives to decompress.")
    dcmp.add_argument("--output", "-o", metavar="FILE", default=None,
                      help="Output file path (only valid for a single input file).")
    dcmp.add_argument("--outdir", metavar="DIR", default=None,
                      help="Output directory (batch mode).")
    dcmp.add_argument("--overwrite", action="store_true", default=False,
                      help="Overwrite existing output files.")

    # ── versions ──────────────────────────────────────────────────────────────
    vr = sub.add_parser(
        "versions",
        help="Show versions of Fillet and all dependencies.",
        description="Show the versions of Fillet and the external tools and Python packages it uses "
                    "(useful for methods sections and bug reports).",
    )
    vr.add_argument("--export", "-o", metavar="FILE", default=None,
                    help="Write versions table to a TSV file.")
    vr.add_argument("--methods", action="store_true", default=False,
                    help="Print a methods-section paragraph ready for copy-paste.")
    vr.add_argument("--nodes", metavar="NODES_DMP", default=None,
                    help="Path to NCBI nodes.dmp (reports taxonomy DB date).")
    vr.add_argument("--blast-db-dir", metavar="DIR", default=None, dest="blast_db_dir",
                    help="NT BLAST database directory (reports NT DB date).")
    vr.add_argument("--kraken-db", metavar="DIR", default=None, dest="kraken_db",
                    help="KrakenUniq database directory (reports DB date).")

    # ── update-taxonomy ────────────────────────────────────────────────────────
    ut = sub.add_parser(
        "update-taxonomy",
        help="Download a fresh NCBI taxdump and extract nodes.dmp / names.dmp.",
        description=(
            "Downloads NCBI's taxdump.tar.gz directly (no manual browser download needed) and "
            "extracts nodes.dmp/names.dmp/merged.dmp/delnodes.dmp. Note: 'fillet download-nt' "
            "also runs this same download automatically as one of its own steps (skippable via "
            "its --skip-taxonomy) -- use this standalone command when you want a taxonomy "
            "refresh independent of any particular NT download, e.g. a shared taxonomy "
            "directory reused across multiple NT snapshots."
        ),
    )
    ut.add_argument(
        "--outdir", "-o", required=True,
        help="Directory to extract into. A dated subdirectory (YYYY-MM-DD) is created automatically.",
    )
    ut.add_argument(
        "--no-date-subdir", action="store_true", default=False,
        help="Write directly into --outdir instead of creating a YYYY-MM-DD subdirectory.",
    )
    ut.add_argument(
        "--keep-tarball", action="store_true", default=False,
        help="Keep the downloaded taxdump.tar.gz after extraction.",
    )

    # ── plausibility ─────────────────────────────────────────────────────────
    plaus = sub.add_parser(
        "plausibility",
        help="Build an ecological plausibility TSV from GBIF and palaeo databases (FlyGuide integration).",
        description=(
            "Queries GBIF observation records (human and machine observations only, no "
            "museum specimens) in three concentric boxes around the site, and judges every "
            "dated, geolocated record of Fillet's bundled palaeo database (PBDB, Neotoma, "
            "MEGA14C, FosSahul, PHYLACINE) by its distance from the site, landmass and age. "
            "Produces a regional-taxa TSV that can be passed to 'fillet classify "
            "--regional-taxa': native/nearby/broad support rows, plus (with --nodes/--names) "
            "implausible_fossil_range rows for taxa with many independent fossil records far "
            "from the site and none near it. The search area is automatically expanded based "
            "on sample age to account for past biogeographic range shifts."
        ),
    )
    plaus_origin = plaus.add_mutually_exclusive_group(required=True)
    plaus_origin.add_argument(
        "--point", metavar="lat,lon",
        help="Sample origin as a single WGS84 coordinate pair (e.g. 64.06,-139.43 for "
             "Dawson City, Yukon) -- the common case: one GPS point from the field, not a "
             "hand-computed bounding box. Combine with --precision (or --radius-km for exact "
             "control) to say how well that point is actually known; Fillet builds the "
             "native-tier bounding box around it automatically. See FILLET_MANUAL.md's "
             "'Ecological plausibility' section for a full walkthrough.",
    )
    plaus_origin.add_argument(
        "--bbox", metavar="minLon,minLat,maxLon,maxLat",
        help="WGS84 bounding box for the site (e.g. -130,48,-120,55 for Vancouver Island) -- "
             "the advanced/precise alternative to --point, for when you already know the "
             "exact search extent you want (e.g. reproducing a specific published study area).",
    )
    plaus.add_argument(
        "--precision", default="site",
        choices=["precise", "site", "local", "region"],
        help="How well is --point actually known? Sets the native-tier search radius: "
             "precise=15km (an exact GPS-logged sample/excavation point), site=60km (default -- "
             "the general locality/cave/site area), local=200km (roughly know the valley or "
             "drainage), region=600km (only know the general area, e.g. 'somewhere in the "
             "Klondike'). Deliberately generous at every tier -- palaeo/occurrence databases "
             "have their own real sampling-density bias, so a tight radius risks reading "
             "'no records from here' as 'not present' rather than 'not well sampled here'. "
             "Ignored when --bbox is used instead of --point. Overridden by "
             "--radius-km if both are given.",
    )
    plaus.add_argument(
        "--radius-km", type=float, default=None, dest="radius_km", metavar="KM",
        help="Exact native-tier search radius around --point, in kilometers -- overrides "
             "--precision's preset when given. Ignored when --bbox is used instead of --point.",
    )
    plaus.add_argument(
        "--age-years", type=float, default=0.0, dest="age_years", metavar="YEARS",
        help="Estimated sample age in years BP (e.g. 12000 for late Holocene).  "
             "Used to scale the geographic search radius and select a palaeo time period.",
    )
    plaus.add_argument(
        "--taxa", nargs="+", default=["animals", "plants"],
        dest="taxa_groups", metavar="GROUP",
        help="Organism groups to query (e.g. animals plants mammals birds).  "
             "Bacteria/Archaea are silently skipped for palaeo queries.",
    )
    plaus.add_argument(
        "--out", "-o", required=True, metavar="FILE", dest="output",
        help="Output path for the plausibility TSV (e.g. plausibility.tsv).",
    )
    plaus.add_argument(
        "--flyguide-dir", default=None, dest="flyguide_dir", metavar="DIR",
        help="Path to the FlyGuide directory (default: FLYGUIDE_DIR env var or "
             "~/software/TackleBox/FlyGuide).",
    )
    plaus.add_argument(
        "--no-gbif", action="store_true", default=False, dest="no_gbif",
        help="Skip GBIF queries (use palaeo sources only).",
    )
    plaus.add_argument(
        "--no-palaeo", action="store_true", default=False, dest="no_palaeo",
        help="Skip the palaeo layer (bundled fossil database) entirely; GBIF rows only.",
    )
    plaus.add_argument(
        "--no-builtin-db", action="store_true", default=False, dest="no_builtin_db",
        help="Do not use Fillet's bundled offline palaeo database (the palaeo layer's "
             "evidence pool), so the table holds GBIF rows only. Rarely needed.",
    )
    plaus.add_argument(
        "--builtin-db-path", default=None, dest="builtin_db_path", metavar="FILE",
        help="Path to the bundled palaeo database SQLite file (default: FILLET_PALAEO_DB "
             "env var, then Fillet's packaged copy if one is installed).",
    )
    plaus.add_argument(
        "--plausible-weight", type=float, default=1.25, dest="plausible_weight", metavar="W",
        help="Weight assigned to taxa confirmed at Tier 1, the native/age-scaled bbox "
             "(default 1.25).  Used with --regional-prior-weight in classify.",
    )
    plaus.add_argument(
        "--tier2-scale", type=float, default=2.5, dest="tier2_scale_multiplier", metavar="X",
        help="Tier 2 (regional buffer) bbox size as a multiplier on top of the "
             "age-based scale (default 2.5).",
    )
    plaus.add_argument(
        "--tier3-scale", type=float, default=7.0, dest="tier3_scale_multiplier", metavar="X",
        help="Tier 3 (continental) bbox size as a multiplier on top of the "
             "age-based scale (default 7.0).",
    )
    plaus.add_argument(
        "--tier2-weight", type=float, default=0.875, dest="tier2_weight", metavar="W",
        help="Weight for taxa found only at Tier 2 -- plausible, found nearby "
             "but outside the native window (default 0.875).",
    )
    plaus.add_argument(
        "--tier3-weight", type=float, default=0.55, dest="tier3_weight", metavar="W",
        help="Weight for taxa found only at Tier 3 -- plausible at a broad "
             "geographic scale, real caution warranted (default 0.55).",
    )
    plaus.add_argument(
        "--cache-dir", default=None, dest="cache_dir", metavar="DIR",
        help="Cache directory for GBIF/palaeo results (default: ~/.cache/fillet/plausibility).",
    )
    plaus.add_argument(
        "--nodes", default=None, dest="nodes", metavar="NODES_DMP",
        help="NCBI nodes.dmp (with --names). Enables NCBI name resolution of palaeo records "
             "(synonyms, ranks, eco-groups) and with it the palaeo layer's "
             "implausible_fossil_range verdicts; without a taxonomy the palaeo layer only "
             "adds support rows.",
    )
    plaus.add_argument(
        "--names", default=None, dest="names", metavar="NAMES_DMP",
        help="NCBI names.dmp (with --nodes); its synonym entries are also used.",
    )
    plaus.add_argument(
        "--implausible-weight", type=float, default=0.50, dest="implausible_fossil_weight",
        metavar="W",
        help="Weight of implausible_fossil_range(_genus) rows (default 0.50; applied per hit "
             "through --regional-prior-weight, so it lowers but never removes a taxon). A "
             "verdict needs many independent fossil records far from the site, none near it, "
             "fossil coverage of that taxon's group spread all around the site, a loaded GBIF "
             "layer (no verdicts at all when GBIF could not be queried), no exemption and no "
             "no-verdict clade (marine, migratory). Ectotherm groups with thin local coverage "
             "only get verdicts from a documented same-continent range edge.",
    )
    _add_evidence_args(plaus)
    _add_never_implausible_args(plaus)
    plaus.add_argument("--verbose", "-v", action="store_true", default=False,
                       help="Print progress details.")

    # ── build-nt-index ────────────────────────────────────────────────────────
    bni = sub.add_parser(
        "build-nt-index",
        help="Build a pre-computed NT accession metadata index for faster tier-sorted DB builds.",
        description=(
            "Runs blastdbcmd once over the entire NT database to extract accession, taxid, "
            "length, and title metadata for every sequence (~2-4 hours for 124M sequences). "
            "The resulting nt_accession_index.tsv.gz can be passed to 'fillet metagenome "
            "--nt-index' to skip the per-build metadata pass and speed up repeated DB builds "
            "against the same NT version. Shows a live progress bar (real percentage, from "
            "blastdbcmd's own reported sequence total) for the duration of the run."
        ),
    )
    bni.add_argument("--blast-db-dir", required=True, dest="blast_db_dir", metavar="DIR",
                     help="Directory containing the NT BLAST+ database volumes.")
    bni.add_argument("--output", "-o", default=None, dest="output", metavar="FILE",
                     help="Output path for the index (default: {blast_db_dir}/nt_accession_index.tsv.gz).")

    # ── check-db ─────────────────────────────────────────────────────────────
    cdb = sub.add_parser(
        "check-db",
        help="Validate a BLAST database's accession integrity (detects corrupted NCBI NT snapshot volumes).",
        description=(
            "Randomly samples accessions from the database's own accession index "
            "(nt_accession_index.tsv.gz, built by 'fillet build-nt-index') and confirms "
            "'blastdbcmd -entry' returns the SAME accession/record that was requested.\n\n"
            "Background: some NCBI NT snapshot volumes have a confirmed formatting defect "
            "where 'blastdbcmd -entry <accession>' silently returns a completely wrong, "
            "unrelated sequence for a fraction of accessions -- exit code 0, no error, a "
            "real-looking but entirely wrong record. This is an external NCBI download/"
            "formatting defect, not a Fillet bug -- but Fillet's extraction code writes "
            "blastdbcmd's output verbatim with no validation, so a corrupted volume can "
            "silently poison a reference database and propagate through a multi-hour "
            "pipeline run undetected. This command is the standalone diagnostic; "
            "'fillet batch'/'fillet metagenome' also run it automatically before building "
            "a reference database (cached; see --skip-db-healthcheck on those commands). "
            "--per-volume-samples mode shows a live 'N / total volumes' progress readout as "
            "the check proceeds; flat (default) mode shows elapsed time only, since it has no "
            "meaningful sub-step to report a percentage against."
        ),
    )
    cdb.add_argument("--blast-db-dir", required=True, dest="blast_db_dir", metavar="DIR",
                     help="Directory containing the BLAST+ database volumes.")
    cdb.add_argument("--accession-index", dest="accession_index_path", default=None, metavar="FILE",
                     help="Path to nt_accession_index.tsv.gz (default: auto-discovered as "
                          "<blast-db-dir>/nt_accession_index.tsv.gz).")
    cdb.add_argument("--sample-size", type=int, default=200, dest="sample_size", metavar="N",
                     help="Number of accessions to randomly sample and verify (default: 200).")
    cdb.add_argument("--mismatch-threshold", type=float, default=0.02, dest="mismatch_threshold", metavar="X",
                     help="Fail if the sampled mismatch rate exceeds this fraction (default: 0.02 = 2%%). "
                          "Flat (default) mode only -- ignored when --per-volume-samples is set, where "
                          "ANY volume with even one mismatch fails the check regardless of this value "
                          "(see --per-volume-samples).")
    cdb.add_argument("--db-name", default="nt", dest="db_name", metavar="NAME",
                     help="BLAST DB name passed to 'blastdbcmd -db' (default: nt).")
    cdb.add_argument("--seed", type=int, default=None, dest="seed", metavar="N",
                     help="Random seed for reproducible sampling (default: unseeded).")
    cdb.add_argument("--per-volume-samples", type=int, default=None, dest="per_volume_samples", metavar="N",
                     help="Stratified mode: sample N accessions from EVERY volume individually "
                          "instead of one flat sample across the whole DB. Real corruption is "
                          "confined to whole volumes, not spread evenly across every accession -- "
                          "flat sampling can miss a small entirely-broken volume no matter how "
                          "large --sample-size is, since sampling is implicitly accession-count-"
                          "weighted. Per-volume mode checks every volume regardless of its size, "
                          "and does NOT require --accession-index / nt_accession_index.tsv.gz to "
                          "exist. Costs more wall-clock time (roughly proportional to volume "
                          "count) but runs volumes in parallel. Recommend 5-10 for a thorough "
                          "one-off check. When set, --sample-size AND --mismatch-threshold are "
                          "both ignored: pass/fail is zero-tolerance per volume (any volume with "
                          "even one mismatch fails), not a diluted aggregate rate against a "
                          "threshold.")
    cdb.add_argument("--volume-workers", type=int, default=None, dest="volume_workers", metavar="N",
                     help="Parallel workers for --per-volume-samples (default: 80%% of CPU count, "
                          "capped at the number of volumes).")

    # ── download-nt ──────────────────────────────────────────────────────────
    dnt = sub.add_parser(
        "download-nt",
        help="Download/update the NT BLAST database and prepare it for Fillet use.",
        description=(
            "Wraps NCBI's own update_blastdb.pl for the actual multi-volume "
            "download/decompress/resume (not reimplemented here -- that tool "
            "already handles it robustly). After downloading, automatically "
            "builds the accession index ('fillet build-nt-index'), runs a "
            "per-volume integrity check ('fillet check-db'), and downloads NCBI's "
            "taxonomy dump ('fillet update-taxonomy') so you get everything "
            "'fillet build-kraken-db' needs from a single command. Also writes "
            "a fillet_manifest.json build manifest into --outdir recording tool "
            "versions, the integrity-check result, and file fingerprints, then "
            "prints a ready-to-run 'fillet build-kraken-db' command with real "
            "paths already filled in (see 'fillet build-kraken-db --help' and "
            "FILLET_MANUAL.md §6.11). Shows one continuous live-progress TUI "
            "across all steps: the download itself streams update_blastdb.pl's "
            "own native progress, the rest each show a real percentage."
        ),
    )
    dnt.add_argument("--outdir", "-o", required=True, metavar="DIR",
                      help="Directory to download NT into.")
    dnt.add_argument("--skip-index", action="store_true", default=False,
                      help="Skip building the accession index after download.")
    dnt.add_argument("--skip-healthcheck", action="store_true", default=False,
                      help="Skip the post-download integrity check.")
    dnt.add_argument("--skip-taxonomy", action="store_true", default=False,
                      help="Skip downloading NCBI's taxonomy dump (nodes.dmp/names.dmp). "
                           "Use this if you already maintain a separate, shared taxonomy "
                           "directory across multiple NT downloads and don't want a redundant "
                           "copy written alongside this one.")
    dnt.add_argument("--taxonomy-outdir", default=None, dest="taxonomy_outdir", metavar="DIR",
                      help="Where to extract the taxonomy dump (default: <outdir>/taxonomy, "
                           "written directly with no dated subfolder -- unlike 'fillet "
                           "update-taxonomy' run standalone, which dates its own subfolder by "
                           "default). Ignored if --skip-taxonomy is set.")

    # ── build-kraken-db ──────────────────────────────────────────────────────
    bkd = sub.add_parser(
        "build-kraken-db",
        help="Build a KrakenUniq screening database from an NT BLAST DB snapshot.",
        description=(
            "Builds a KrakenUniq database for Fillet's screening step (narrows "
            "candidate species before the real LAST-alignment/RELIC-LCA "
            "classification -- RefKing expands the real reference panel "
            "afterward). Uses the 'kraken-screening' reference mode, which "
            "excludes predicted sequences and eukaryote nuclear genomes "
            "(screening never needs strain/subspecies resolution) while "
            "keeping bacteria/archaea/virus genomes intact, plus a per-locus "
            "barcode cap and a targeted bacteria/archaea genome cap (see "
            "FILLET_MANUAL.md §6.10 for detail). By default runs krakenuniq-build "
            "with --work-on-disk (disk-backed, not RAM-resident) and, unless "
            "--build-tier hpc is chosen, --max-db-size to shrink the k-mer "
            "set before the expensive sort/LCA steps. --no-work-on-disk lets "
            "krakenuniq-build use its default RAM-resident (-M) mode instead "
            "-- measured evidence suggests this may be dramatically "
            "faster for the set_lcas step specifically, but is not yet fully "
            "validated at production scale; only use it with real host RAM "
            "sized against the resulting k-mer database. Always writes a "
            "fillet_manifest.json build manifest (citable build ID, tool/source "
            "versions, exclusions applied, file fingerprints) into --db-dir when "
            "finished -- see FILLET_MANUAL.md §6.11. Shows a live progress bar for "
            "the krakenuniq-build step itself -- real percentages during the "
            "jellyfish/set_lcas/self-check-classify stages (parsed from its own "
            "stdout), honest elapsed-time-only during db_sort, which has no internal "
            "progress signal to parse."
        ),
    )
    bkd.add_argument("--db-dir", required=True, dest="db_dir", metavar="DIR",
                      help="Directory to build the KrakenUniq database in. With "
                           "--auto-name-db-dir, this is treated as a PARENT directory instead "
                           "and the actual build directory is auto-named underneath it (see "
                           "--auto-name-db-dir).")
    bkd.add_argument("--blast-db-dir", required=True, dest="blast_db_dir", metavar="DIR",
                      help="NT BLAST+ database directory (e.g. from 'fillet download-nt'). "
                           "The real NT snapshot date is read from this DB's own metadata "
                           "(`blastdbcmd -info`), not this directory's name -- the two can "
                           "genuinely differ (a directory named after the day someone ran a "
                           "download is not necessarily the day NCBI formatted that snapshot).")
    bkd.add_argument("--auto-name-db-dir", action="store_true", default=False,
                      help="Treat --db-dir as a parent directory and auto-name the real build "
                           "directory as '{prefix}_KrakenUniq-RefKingKeep_NT{snapshot_date}"
                           "_{suffix}' underneath it, using the real NT snapshot date (never a "
                           "directory name or today's date -- see --blast-db-dir). Fails loud "
                           "if that date can't be determined, rather than silently guessing. "
                           "Default: off (--db-dir is used exactly as given).")
    bkd.add_argument("--db-name-prefix", default="", metavar="STR",
                      help="Optional prefix for --auto-name-db-dir's generated directory name. "
                           "Purely organizational -- has no effect without --auto-name-db-dir.")
    bkd.add_argument("--db-name-suffix", default="", metavar="STR",
                      help="Optional suffix for --auto-name-db-dir's generated directory name. "
                           "Purely organizational -- has no effect without --auto-name-db-dir.")
    bkd.add_argument("--nodes", required=True, dest="nodes_path", metavar="FILE",
                      help="Path to NCBI taxonomy nodes.dmp (e.g. from 'fillet update-taxonomy').")
    bkd.add_argument("--accession-index", required=True, dest="accession_index_path", metavar="FILE",
                      help="Path to nt_accession_index.tsv.gz (e.g. from 'fillet download-nt').")
    bkd.add_argument("--build-tier", default="server", dest="build_tier",
                      choices=["workstation", "server", "hpc"],
                      help="Resource tier controlling krakenuniq-build's --max-db-size k-mer-set "
                           "shrink and the preflight disk-space check (default: server). "
                           "workstation: --max-db-size 180GB, ~400GB free disk needed, for a "
                           "single machine (a few hundred GB RAM). server: --max-db-size 700GB, "
                           "~1.4TB free disk needed, for a lab server (~1TB RAM). hpc: no shrink "
                           "(full-resolution DB), ~1.5TB free disk needed, peak RAM roughly equal "
                           "to the final (unshrunk) k-mer database size. NOTE: 'no shrink' does "
                           "NOT mean full-unfiltered-NT scale -- this tool always builds the "
                           "reduced kraken-screening library (excludes eukaryote nuclear genomes/ "
                           "predicted sequences/synthetic constructs) regardless of tier; a real "
                           "completed build confirmed that the unshrunk "
                           "library is ~738GB, not tens of TB, so hpc is now a practical default "
                           "for any ~1TB+-RAM/~1.5TB+-free-disk host, not a rare special-"
                           "infrastructure-only choice (server's own 700GB shrink target barely "
                           "differs from hpc's real unshrunk size now). Wall-clock time: that "
                           "same production build (work_on_disk=False) finished its set_lcas "
                           "step in ~7h15m for 3,273,146 sequences -- krakenuniq-build's own "
                           "reported total was 19h41m30s, Fillet's wrapper total 23.31h. "
                           "workstation/server's own shrunk scale is not independently timed yet "
                           "-- budget generously there. See FILLET_MANUAL.md §6.10.1 for the "
                           "full derivation and the still-open work_on_disk RAM-fit caveat.")
    bkd.add_argument("--threads", type=int, default=None,
                      help="Threads for krakenuniq-build (default: 80%% of CPU count).")
    bkd.add_argument("--no-work-on-disk", dest="work_on_disk", action="store_false", default=True,
                      help="Let krakenuniq-build use its default RAM-resident (-M) mode instead "
                           "of --work-on-disk. Default: --work-on-disk (disk-backed) stays on, "
                           "matching prior behavior -- NOT flipped by default despite favorable "
                           "evidence below, since that evidence doesn't cover the case where the "
                           "k-mer database doesn't comfortably fit in host RAM. In one measured "
                           "build with this flag set, we found its set_lcas step ran "
                           "~66x faster per-sequence than the disk-backed default, when the "
                           "resulting ~730GB k-mer database comfortably fit a ~2TB-RAM host -- "
                           "worth trying if your host RAM clearly exceeds your target database "
                           "size (see FILLET_MANUAL.md §6.10.2 for the full numbers).")
    bkd.add_argument("--force", action="store_true", default=False,
                      help="Proceed even if --db-dir already contains output from a previous "
                           "build (database.kdb/database0.kdb/database.jdb/taxDB/seqid2taxid.map/"
                           "fillet_manifest.json/database.report.tsv/library/added/nt_screening.fna). "
                           "Default: off -- refuses and raises rather than silently resuming/"
                           "overwriting into a directory that may hold ~20-24h of prior build "
                           "work. Pass this to intentionally rebuild in that exact directory "
                           "(e.g. redoing a known-bad or crashed build).")

    # ── build-palaeo-db ────────────────────────────────────────────────────────
    bpd = sub.add_parser(
        "build-palaeo-db",
        help="(Re)build Fillet's bundled offline Quaternary palaeo-database.",
        description=(
            "Builds the offline ecological-plausibility fallback database plausibility.py "
            "uses when live FlyGuide/GBIF/Neotoma/PBDB queries aren't available -- combining "
            "6 confirmed sources (PHYLACINE 1.2, PBDB, FosSahul 2.0, Neotoma, USGS Packrat "
            "Midden DB v5.0, MEGA14C) into one SQLite file. 4 of the 6 (PHYLACINE/FosSahul/"
            "Packrat/MEGA14C) auto-download by default (git clone / figshare's public API / "
            "ScienceBase's public API respectively) -- pass the matching --*-dir/--*-csv/"
            "--*-xlsx flag to use an already-downloaded local copy instead. PBDB/Neotoma "
            "already auto-fetch live from their own REST APIs regardless. Also auto-downloads "
            "the geoBoundaries country-polygon data phylacine/pbdb/fossahul need for offline "
            "geocoding. Each source's own per-run output is cached under --work-dir, so "
            "re-running after a partial failure only redoes the source(s) that didn't "
            "complete, not all 6 (see --force to redo everything anyway). Requires the "
            "'palaeo-build' extra (pip install -e .[palaeo-build]) -- shapely/tifffile/"
            "imagecodecs/openpyxl are not needed at ordinary Fillet runtime, only to (re)build "
            "this database. Default --output is the packaged location Fillet already looks "
            "for at runtime (src/fillet/data/palaeo_db/builtin_palaeo.sqlite), so running this "
            "command with no arguments at all produces a working bundled database. Always "
            "writes a fillet_manifest.json build manifest (per-source status/row counts, "
            "citable build ID) alongside --output."
        ),
    )
    bpd.add_argument("--output", "-o", default=None, dest="output", metavar="FILE",
                      help="Output SQLite path (default: the packaged src/fillet/data/palaeo_db/"
                           "builtin_palaeo.sqlite location Fillet already looks for at runtime).")
    bpd.add_argument("--work-dir", default=None, dest="work_dir", metavar="DIR",
                      help="Directory for per-source intermediate downloads/caches and per-source "
                           "SQLite output, used for resuming after a partial failure (default: "
                           "'{output-stem}_build' next to --output).")
    bpd.add_argument("--sources", default=None, metavar="LIST",
                      help="Comma-separated subset of sources to (re)run: phylacine,pbdb,fossahul,"
                           "neotoma,packrat,mega14c (default: all 6).")
    bpd.add_argument("--phylacine-dir", default=None, dest="phylacine_dir", metavar="DIR",
                      help="Use an already-downloaded PHYLACINE_1.2 checkout instead of "
                           "auto-cloning it.")
    bpd.add_argument("--phylacine-range-variant", default="Present_natural",
                      dest="phylacine_range_variant", choices=["Present_natural", "Current"],
                      help="PHYLACINE range raster variant to extract (default: Present_natural, "
                           "the pre-anthropogenic baseline range).")
    bpd.add_argument("--fossahul-csv", default=None, dest="fossahul_csv", metavar="FILE",
                      help="Use an already-downloaded FosSahul2.0.csv instead of "
                           "auto-downloading it from figshare.")
    bpd.add_argument("--packrat-data-dir", default=None, dest="packrat_data_dir", metavar="DIR",
                      help="Use an already-downloaded USGS Packrat Midden DB CSV-tables directory "
                           "instead of auto-downloading it. Currently the ONLY reliable way to "
                           "include this source: ScienceBase's public item API (which "
                           "auto-download depends on) is confirmed blocked by a Cloudflare "
                           "bot-challenge when last tested -- download the '..._csv_data_tables' "
                           "folder manually from https://www.sciencebase.gov/catalog/item/"
                           "5f723cbb82cef8d183971808 in a real browser and point this at it.")
    bpd.add_argument("--mega14c-xlsx", default=None, dest="mega14c_xlsx", metavar="FILE",
                      help="Use an already-downloaded MEGA14C_Dataset_figshare.xlsx instead of "
                           "auto-downloading it from figshare.")
    bpd.add_argument("--pbdb-base-names", default=None, dest="pbdb_base_names", metavar="LIST",
                      help="Comma-separated PBDB base_name taxonomic groups to query (default: "
                           "Mammalia,Aves,Reptilia,Amphibia,Actinopterygii,Viridiplantae).")
    bpd.add_argument("--neotoma-dataset-types", default=None, dest="neotoma_dataset_types", metavar="LIST",
                      help="Comma-separated Neotoma datasettype values to query (default: "
                           "'vertebrate fauna').")
    bpd.add_argument("--neotoma-max-datasets", type=int, default=0, dest="neotoma_max_datasets", metavar="N",
                      help="Cap total Neotoma datasets fetched (0 = no cap); for smoke-testing.")
    bpd.add_argument("--geoboundaries-geojson", default=None, dest="geoboundaries_geojson", metavar="FILE",
                      help="Use an already-downloaded/simplified geoBoundaries CGAZ ADM0 GeoJSON "
                           "instead of auto-downloading+simplifying it. Ignored if --sources "
                           "excludes all of phylacine/pbdb/fossahul.")
    bpd.add_argument("--geoboundaries-metadata", default=None, dest="geoboundaries_metadata", metavar="FILE",
                      help="Use an already-downloaded geoBoundaries ALL/ADM0 metadata JSON instead "
                           "of auto-downloading it. Same scope as --geoboundaries-geojson.")
    bpd.add_argument("--force", action="store_true", default=False,
                      help="Overwrite an existing --output file, and redo every source's "
                           "download+extraction even if a cached per-source result already "
                           "exists under --work-dir. Default: off -- refuses to overwrite an "
                           "existing --output, and resumes by reusing any already-completed "
                           "source's cached result.")

    # ── batch ──────────────────────────────────────────────────────────────────
    bt = sub.add_parser(
        "batch",
        help="Run the full metagenomics pipeline on a whole sequencing batch from a metadata sheet.",
        formatter_class=__import__("argparse").RawDescriptionHelpFormatter,
        description="""
Run the full metagenomics pipeline (preprocess → screen → build DB → align → classify)
on every library listed in a metadata Excel/TSV/CSV file.

Each library gets its own working directory under RunData/LibraryID/.
Progress is checkpointed after every sample so the batch can be resumed if interrupted.
A live stats spreadsheet (batch_stats.tsv / .xlsx) is updated after each sample.
At the end, all Fillet databases are merged into Libraries/Batched-Compare/batch.fltcomp.

Metadata file format (one row per library):
  Required columns:  library_id, r1_path, platform
  Key columns:       sample_id, r2_path, batch_id, library_type,
                     sample_age_type, material_type, is_control, control_type,
                     age_BP, site_name, group, include

Generate a template with:
  fillet batch --generate-template samples_template.xlsx

Example run:
  fillet batch \\
    --metadata samples.xlsx \\
    --outdir /results/batch1 \\
    --kraken-db /data/krakenuniq_db \\
    --blast-db-dir /data/NCBI_NT/2026-03-31 \\
    --nodes /data/taxonomy/nodes.dmp \\
    --names /data/taxonomy/names.dmp \\
    --threads 32 --resume -y
""",
    )
    bt.add_argument("--metadata", metavar="FILE",
                    help="Metadata Excel (.xlsx), TSV, or CSV file. One row per library.")
    bt.add_argument("--generate-template", metavar="FILE",
                    help="Write an empty metadata template to FILE and exit.")
    bt.add_argument("--outdir", metavar="DIR",
                    help="Batch output directory (required unless --generate-template).")
    bt.add_argument("--threads", type=int, default=_DEFAULT_THREADS,
                    help=f"CPU threads for each sample (default: {_DEFAULT_THREADS} = 80%% of available CPUs). "
                         "'fillet batch' processes samples one at a time, each using all N threads; "
                         "use 'fillet batch-metagenome' to run several samples concurrently.")
    bt.add_argument("--threads-per-sample", type=int, default=None, dest="threads_per_sample",
                    metavar="N",
                    help="Has no effect for 'fillet batch' (default: unset): samples always run "
                         "sequentially with the full --threads. Accepted for command-line "
                         "compatibility with 'fillet batch-metagenome', where it sets the per-sample "
                         "thread count for concurrent samples; a warning is printed if it is given here.")
    bt.add_argument("--resume", action="store_true", default=True,
                    help="Skip already-complete samples (default: on).")
    bt.add_argument("--no-resume", dest="resume", action="store_false",
                    help="Rerun every sample from scratch, ignoring any already-complete output.")
    bt.add_argument("--stop-on-error", action="store_true",
                    help="Halt batch on first failure (default: continue and log error).")
    bt.add_argument("--yes", "-y", action="store_true", help="Skip confirmation prompt.")
    bt.add_argument("--no-shared-db", dest="use_shared_db", action="store_false", default=True,
                    help="Build a separate LAST database per library instead of one shared DB per batch. "
                         "Cannot be combined with --anchor-pull, --organelle-cap, "
                         "--organelle-diversity-n or --barcode-per-locus-cap, which only apply to the "
                         "shared-DB build (error if combined).")

    bt_screen = bt.add_argument_group("Stage 1: Taxonomic screening")
    bt_screen.add_argument("--kraken-db", metavar="DIR",
                           help="KrakenUniq or Kraken2 database directory. Required unless every "
                                "library's metadata row gives a taxid_file.")
    bt_screen.add_argument("--screener", choices=["auto", "krakenuniq", "kraken2"], default="auto",
                           help="Screening tool (default: auto, prefers krakenuniq).")
    bt_screen.add_argument("--min-kraken-reads", type=int, default=5, metavar="N",
                           help="Min reads for a taxon to be included (default: 5).")
    bt_screen.add_argument("--min-kraken-unique-kmers", type=int, default=50, metavar="N",
                           help="Min unique k-mers (KrakenUniq only; default: 50). Filters conserved-sequence "
                                "false positives — taxa found only via a handful of repeated k-mers shared "
                                "across distant lineages.")
    bt_screen.add_argument("--max-kraken-dup-rate", type=float, default=None, metavar="X",
                           help="Max k-mer duplication rate (KrakenUniq only; default: no limit). "
                                "Rejects taxa whose k-mers are highly repetitive (e.g. >20 means each "
                                "unique k-mer was seen 20+ times on average).")
    bt_screen.add_argument("--keep-kraken-cached", action="store_true", default=False, dest="keep_kraken_cached",
                           help=_KEEP_KRAKEN_CACHED_HELP)

    bt_db = bt.add_argument_group("Stage 2: Subset LAST database")
    bt_db.add_argument("--nodes", required=False, metavar="NODES_DMP",
                       help="NCBI taxonomy nodes.dmp (required).")
    bt_db.add_argument("--blast-db-dir", metavar="DIR",
                       help="Directory containing NCBI NT BLAST+ database volumes (sets BLASTDB env). "
                            "Required unless --custom-ref-fasta supplies the references, or "
                            "--skip-build-db and pre-built per-sample DBs already exist.")
    bt_db.add_argument("--custom-ref-fasta", nargs="+", metavar="FASTA",
                       help="Custom reference FASTAs (FlyGuide/Spinner) merged into every sample's LAST DB.")
    bt_db.add_argument("--last-db-prefix-base", metavar="DIR",
                       help="Base directory for per-sample LAST DBs. Default: OUTDIR/shared_last_db/")
    bt_db.add_argument("--skip-build-db", action="store_true",
                       help="Skip DB build if a LAST DB already exists at the per-sample prefix.")
    bt_db.add_argument("--skip-db-healthcheck", dest="skip_db_healthcheck", action="store_true",
                       default=False,
                       help="Skip the automatic BLAST DB integrity pre-flight check (default: check runs). "
                            "By default this stratified-samples a few accessions from EVERY physical "
                            "volume of --blast-db-dir (not just an overall flat sample) and confirms "
                            "blastdbcmd returns the correct record for each -- detects corrupted NCBI NT "
                            "snapshot volumes, including ones confined to a single small volume, before "
                            "they silently poison the reference database. Cached, so repeat runs against "
                            "the same DB are fast. See 'fillet check-db --help' for the standalone "
                            "diagnostic.")
    bt_db.add_argument("--max-seed-rank", default="family", metavar="RANK",
                       help="Maximum rank allowed as a DB expansion seed (default: family). "
                            "Seeds above this rank are dropped before BFS expansion.")
    bt_db.add_argument("--anchor-pull", action="store_true", default=False,
                       help="Pull back a small, bounded anchor reference set for seeds --max-seed-rank "
                            "drops entirely (default: off). In one real spot-check, this "
                            "recovered 54.1%% of previously-orphaned reads to the correct clade with "
                            "12.1%% cross-clade contamination at the default settings below -- one real "
                            "data point, opt-in pending broader validation.")
    bt_db.add_argument("--anchor-pull-max-per-seed", type=int, default=8, metavar="N",
                       dest="anchor_pull_max_per_seed",
                       help="Max anchor sequences pulled per dropped seed (default: 8).")
    bt_db.add_argument("--anchor-pull-max-descendants", type=int, default=100_000, metavar="N",
                       dest="anchor_pull_max_descendants",
                       help="Skip anchor-pull for a dropped seed whose subtree exceeds N descendants "
                            "(default: 100,000).")
    bt_db.add_argument("--max-seqs-per-taxon", type=int, default=None, dest="max_seqs_per_taxon",
                       metavar="N",
                       help="Cap sequences extracted per taxon from NT (default: no cap). "
                            "Recommended: 300. Prevents OOM when --no-chunked-db is used.")
    bt_db.add_argument("--no-chunked-db", dest="chunked_db", action="store_false", default=True,
                       help="Disable hierarchical chunked DB; use single monolithic LAST DB.")
    bt_db.add_argument("--chunked-db-rank", default=None, dest="chunked_db_rank", metavar="RANK",
                       help="Force partition rank for chunked DB (e.g. family, order, class).")
    bt_db.add_argument("--parallel-chunks", type=int, default=1, dest="parallel_chunks", metavar="N",
                       help="Number of chunk DBs to build/align in parallel (default: 1).")
    bt_db.add_argument("--chunk-timeout", type=int, default=1800, dest="chunk_timeout_sec", metavar="SEC",
                       help="Seconds to wait for rank selection before auto-selecting (default: 1800).")
    bt_db.add_argument("--no-keep-chunk-mafs", dest="keep_chunk_mafs", action="store_false", default=True,
                       help="Delete per-chunk MAF files after merging.")

    bt_db.add_argument(
        "--ref-mode", default="organelles-prokaryotes", dest="ref_mode",
        choices=["full", "organelles-markers", "organelles-only", "organelles-prokaryotes",
                 "organelles-prokaryotes-no-plant-mito"],
        help="Two-pass tier-sorted reference selection mode [default: organelles-prokaryotes]. See 'fillet metagenome --help'.",
    )
    bt_db.add_argument(
        "--organelle-cap", type=int, default=None, dest="organelle_cap_override", metavar="N",
        help="Override the organelle fetch-pool cap for kingdoms with diversity-selection "
             "active (default 15/animals). 30 is a reasonable increase. See 'fillet metagenome "
             "--help' for the full rationale.",
    )
    bt_db.add_argument(
        "--organelle-diversity-n", type=int, default=None, dest="organelle_diversity_n_override",
        metavar="N",
        help="Override the organelle diversity-select keep target paired with --organelle-cap "
             "(default 8/animals). 10-15 is a reasonable increase alongside --organelle-cap 30.",
    )
    bt_db.add_argument(
        "--barcode-per-locus-cap", type=int, default=None, dest="barcode_per_locus_cap_override",
        metavar="N",
        help="Override the barcode per-distinct-locus cap for plants/fungi specifically "
             "(other kingdoms unaffected). Default: unset, keeps today's flat barcode_cap "
             "total-across-loci behavior. See 'fillet metagenome --help' for the full "
             "rationale.",
    )
    bt_db.add_argument(
        "--refking-locus-fix", action="store_true", default=False, dest="refking_locus_fix",
        help="RefKing locus fix (opt-in, OFF by default in 1.1.x): recognise the plastid "
             "spacer/gene marker loci the default reference selection misses (psbA-trnH, "
             "trnS-trnG, rpl32-trnL, atpF-atpH, trnS-psbZ, ycf6-psbM, ndhF, rps16, rpl16, "
             "rpoB, rpoC1/C2, ycf1, accD), keep at most --refking-locus-cap records per "
             "locus per taxon (deterministic tie-break), and write a per-locus completeness "
             "report (<shared-db-prefix>.locus_completeness.json/.tsv). Changes which "
             "references enter the shared LAST DB, so results differ from the validated v1.1.0 "
             "benchmark; leave off to reproduce it. Shared-DB build only.",
    )
    bt_db.add_argument(
        "--refking-locus-cap", type=int, default=None, dest="refking_locus_cap", metavar="N",
        help="Per-taxon cap on records kept per plastid marker locus when --refking-locus-fix "
             "is on (default 2; 1 spreads selection across loci most aggressively). "
             "Ignored (error) without --refking-locus-fix.",
    )
    bt_db.add_argument("--no-curate-refs", action="store_true", dest="no_curate_refs",
                       help="Disable reference curation (length, N-content, deduplication) [default: enabled]")
    bt_db.add_argument("--min-ref-length", type=int, default=300, dest="min_ref_length",
                       help="Minimum reference sequence length in bp; sequences shorter than this are excluded during extraction and curation (default: 300; prevents 107 bp predicted ncRNA from consuming alignment DB slots ahead of mitochondrial genomes and mRNA)")
    bt_db.add_argument("--max-ref-n-fraction", type=float, default=0.5, dest="max_ref_n_fraction",
                       help="Maximum fraction of N/ambiguous bases in a reference sequence [default: 0.5]")
    bt_db.add_argument(
        "--ref-scope", default="all", dest="ref_scope",
        choices=["all", "organelle", "markers", "organelle+markers"],
        help="Filter references to genomic scope after extraction [default: all]. Superseded by --ref-mode.",
    )
    bt_db.add_argument(
        "--nt-index", default=None, dest="nt_index", metavar="FILE",
        help="Path to pre-built NT accession index (nt_accession_index.tsv.gz). Optional.",
    )
    bt_db.add_argument(
        "--custom-ref-taxid-map", default=None, dest="custom_ref_taxid_map", metavar="FILE",
        help="File of taxids in --custom-ref-fasta to exclude from NT extraction.",
    )
    bt_db.add_argument(
        "--dedup-similarity", default=0.90, type=float, dest="dedup_similarity",
        metavar="FLOAT",
        help="Sourmash Jaccard similarity threshold for removing near-duplicate reference "
             "sequences within each taxid (0–1, default 0.90). Only active with --ref-mode. "
             "Set to 1.0 to disable.",
    )

    bt_align = bt.add_argument_group("Stage 3: LAST alignment")
    _add_last_whole_read_arg(bt_align)
    bt_align.add_argument("--last-train-file", metavar="FILE",
                          help="LAST training file. Default: bundled nt_adna.train.")
    bt_align.add_argument("--last-m", type=int, default=1000, metavar="N", dest="last_m",
                          help=_LAST_M_HELP)
    bt_align.add_argument("--last-min-score", type=int, default=None, metavar="N", dest="last_min_score",
                          help="Minimum gapped alignment score for LAST (-e). "
                               "Use 150 with --damage-mode ancient to tighten specificity.")
    bt_align.add_argument("--evalue", default="1e-5", help=_PIPELINE_EVALUE_HELP)
    bt_align.add_argument("--max-target-seqs", type=int, default=2000,
                          help=_PIPELINE_MAX_TARGET_SEQS_HELP)
    bt_align.add_argument("--chunk-size", type=int, default=50000, metavar="N",
                          help="Reads per alignment chunk (default: 50000).")
    bt_align.add_argument("--prewarm-last-db", choices=["auto", "on", "off"], default=None, dest="prewarm_last_db",
                          metavar="MODE", help=_PREWARM_LAST_DB_HELP)

    bt_clf = bt.add_argument_group("Stage 4: Classification")
    bt_clf.add_argument(
        "--mode", default="auto", dest="mode",
        choices=["auto", "bacteria-genome", "animal-mito", "plant-chloroplast", "fungi-its", "mixed"],
        help="Classification mode profile (default: auto). See 'fillet classify --help'.",
    )
    bt_clf.add_argument("--names", metavar="NAMES_DMP",
                        help="NCBI names.dmp (required alongside --nodes).")
    bt_clf.add_argument("--taxonomy-tsv", metavar="FILE",
                        help="Optional curated taxonomy TSV consulted alongside --nodes/--names "
                             "for classification. NOT an alternative to --nodes.")
    bt_clf.add_argument("--root-taxid", default="1",
                        help="Taxid to treat as the root of the taxonomy tree (default: 1, the real "
                             "NCBI root). Rarely changed.")
    bt_clf.add_argument("--sample-sheet", metavar="FILE",
                        help="Fillet sample sheet (roles/groups). Defaults to batch metadata roles.")
    bt_clf.add_argument("--regional-taxa", metavar="FILE",
                        help="Fallback regional/ecological prior table applied to any sample "
                             "row with no latitude/longitude of its own (see --no-per-sample-"
                             "plausibility below). Applied to every sample if per-sample "
                             "plausibility is disabled entirely.")
    bt_clf.add_argument(
        "--no-per-sample-plausibility", action="store_false", dest="per_sample_plausibility",
        default=True,
        help="Disable automatic per-sample ecological plausibility. By default, any batch "
             "metadata row with both latitude and longitude gets its own plausibility table "
             "built (and cached, so samples sharing a site/age only pay the query cost once) "
             "from those coordinates plus its age_BP/eco_precision/eco_radius_km/eco_taxa "
             "columns -- see FILLET_MANUAL.md Section 13.2.8. Pass this flag to restore the "
             "old behavior (a single global --regional-taxa applied to the whole batch, "
             "latitude/longitude columns stay display-only).",
    )
    bt_clf.add_argument(
        "--eco-cache-dir", dest="eco_cache_dir", default=None, metavar="DIR",
        help="Where per-sample-generated plausibility tables are cached (default: "
             "~/.cache/fillet/plausibility/per_sample/). Reusing an existing cache directory "
             "across batch runs avoids re-querying GBIF/palaeo for sites already seen before.",
    )
    _add_evidence_args(bt_clf)
    bt_clf.add_argument(
        "--plausibility-region", default=None, dest="plausibility_region", metavar="FILE",
        help="A regions.json written by the launch wizard's Map step. Its (first usable) region REPLACES the "
             "per-sample 'point plus radius' search box when the per-sample plausibility tables are built: the "
             "native GBIF tier is queried over the region's polygon (cut by the realm mask when the file has one; "
             "simplified to GBIF's length limit, with the bounding box used instead if that would lose a sample "
             "site) and the wider tiers over its bounding box, for every sample that has coordinates. Without it "
             "each sample keeps its own point and radius.",
    )
    _add_never_implausible_args(bt_clf)
    bt_clf.add_argument(
        "--fossil-table", dest="fossil_table", default=None, metavar="FILE",
        help="Fossil occurrence TSV with columns taxid/taxname/evidence_type/notes. "
             "Applied to all samples in the batch. Matched records gain fos_support=True.",
    )
    bt_clf.add_argument("--config", metavar="TOML",
                        help="Optional TOML config overriding RELIC-LCA defaults.")
    bt_clf.add_argument("--em-iterations", type=int, default=1,
                        help="Number of sample-level EM refinement passes (default: 1). Set to 0 to "
                             "disable. EM redistributes ambiguous reads toward taxa already "
                             "supported by other reads in the same sample.")
    bt_clf.add_argument("--max-viewer-reads", type=int, default=5000,
                        help="Max read examples embedded in each sample's standalone HTML viewer "
                             "(default: 5000).")
    bt_clf.add_argument("--no-viewer", action="store_true", dest="no_viewer",
                        help="Skip per-sample HTML viewer generation.")
    bt_clf.add_argument("--no-sqlite-viewer", dest="sqlite_viewer", action="store_false", default=True,
                        help="Skip writing each sample's .fillet SQLite viewer database.")
    bt_clf.add_argument("--no-deconvolve", action="store_true", dest="no_deconvolve",
                        help="Skip within-clade Bayesian deconvolution step.")
    bt_clf.add_argument("--no-supplementary-report", action="store_true", dest="no_supplementary_report",
                        help="Skip auto-generating {prefix}.supplementary_report.tsv/.xlsx per sample "
                             "(written by default alongside taxon_summary.tsv).")
    add_simulation_args(bt_clf)
    add_benchmark_args(bt_clf)
    add_read_ledger_args(bt_clf)
    bt_clf.add_argument("--no-damage-plots", action="store_true", dest="no_damage_plots",
                        help="Skip auto-generating mapDamage-style smile+FLD plots per sample "
                             "(written by default to {prefix}_damage_plots.pdf/.png).")
    bt_clf.add_argument("--damage-plots-top-n", type=int, default=20, dest="damage_plots_top_n", metavar="N",
                        help="Number of top taxa to plot per sample (default: 20).")
    bt_clf.add_argument("--damage-plots-max-tier", type=int, default=3, dest="damage_plots_max_tier", metavar="TIER",
                        help="Only plot taxa with authenticity_tier <= TIER (default: 3).")
    _add_output_structure_flags(bt_clf)
    bt_clf.add_argument("--mini-db", action="store_true", dest="mini_db",
                        help="Enable per-clade mini-DB enrichment during deconvolution. "
                             "Recommended for bone samples with high endogenous content. "
                             "Default: off. Use 'fillet deconvolve' for after-action deconvolution.")
    bt_clf.add_argument("--max-clade-seqs", type=int, default=5000, dest="max_clade_seqs_per_taxon",
                        metavar="N",
                        help="Max sequences/taxon for deconvolution mini-DBs (default: 5000).")
    bt_clf.add_argument("--max-clade-db-mb", type=float, default=50.0, dest="max_clade_db_mb",
                        help="Max FASTA size (MB) per mini-DB before diversity subsampling [default: 50]")
    bt_clf.add_argument("--mini-db-timeout-min", type=float, default=30.0, dest="mini_db_timeout_min",
                        help="Max minutes for mini-DB lastdb build; 0=no limit [default: 30]")
    bt_clf.add_argument("--max-parallel-mini-dbs", type=int, default=1, dest="max_parallel_mini_dbs",
                        help="Mini-DBs to build in parallel [default: 1]")
    bt_clf.add_argument("--no-merge", dest="merge_at_end", action="store_false", default=True,
                        help="Skip merging all SQLite outputs at the end -- both the final "
                             "batch-level .fltcomp comparison file AND the (more expensive) "
                             "per-replicate-group .fltmerge reclassification pass.")
    bt_clf.add_argument("--no-pool-blanks", dest="pool_blanks", action="store_false", default=True,
                        help="Do not pool the batch's blank (negative-control) libraries into each "
                             "other library's classification. By default the blanks are aligned first and "
                             "their reads are used as evidence only (blank fraction, contaminant flags) in "
                             "every other library's result; they are not added to those libraries' outputs.")
    bt_clf.add_argument(
        "--comparison-name", dest="comparison_name", default=None, metavar="NAME",
        help="Base name for the batch-level comparison file(s) written to "
             "Libraries/Batched-Compare/ (default: the output directory's own name, e.g. "
             "--outdir /results/Yukon writes Batched-Compare/Yukon.fltcomp instead of the "
             "generic Batched-Compare/batch.fltcomp). "
             "The merged-replicates comparison, if any, is named '{NAME}.merged.fltcomp'.",
    )
    bt_clf.add_argument(
        "--uniqueness-index", dest="uniqueness_index", default=None, metavar="PATH",
        help="SQLite order-diversity uniqueness index built by "
             "`tools/build_uniweight_index.py` (or auto-built alongside the LAST DB as "
             "<last_db_prefix>.uniqueness.db). Auto-discovered from --last-db-prefix / "
             "--blast-db-dir if not provided. Do NOT pass nt_accession_index.tsv.gz -- that "
             "is a separate accession-to-genome-size lookup, not a uniqueness index. "
             "Enables UniqWeight.",
    )
    bt_clf.add_argument(
        "--uniqweight", "--uniweight", dest="no_uniweight", action="store_false", default=False,
        help="Enable UniqWeight (default). Downweights conserved-locus alignments.",
    )
    bt_clf.add_argument(
        "--no-uniqweight", "--no-uniweight", dest="no_uniweight", action="store_true",
        help="Disable UniqWeight. Enabled by default.",
    )
    add_lca_override_args(bt)

    bt_prep = bt.add_argument_group("Stage 0: Preprocessing")
    bt_prep.add_argument("--min-length", type=int, default=24, metavar="N",
                         help="Minimum read length after trimming (default: 24 bp).")
    bt_prep.add_argument("--no-dedup", dest="dedup", action="store_false", default=True,
                         help="Skip exact-sequence deduplication.")
    bt_prep.add_argument("--no-adapter-check", dest="adapter_check", action="store_false", default=True,
                         help="Skip extra Hamming-1 adapter remnant filter.")
    bt_prep.add_argument("--track-dropped-reads", dest="track_dropped_reads",
                         action="store_true", default=False,
                         help="Write per-read name files for dedup and KU screening drops.")
    bt_prep.add_argument("--preprocess-tool", choices=["auto", "fastp", "AdapterRemoval"], default="auto",
                         help="Trimming/merging tool (default: auto, prefers fastp).")

    bt_out = bt.add_argument_group("Output & logging")
    bt_out.add_argument(
        "--log-file", dest="log_file", default=None, metavar="PATH",
        help="Write a clean (no ANSI codes) copy of all batch output to this file.",
    )

    from .wizard.cli_args import add_parsers as _add_wizard_parsers
    _add_wizard_parsers(sub)
    from .dbcli import add_parser as _add_db_parser
    _add_db_parser(sub)

    return p


def _progress_groups(
    groups: Iterable[Tuple[str, list]],
    sid: str,
    verbose: bool,
    interval: int = 50_000,
    live_display_active: bool = False,
) -> Generator[Tuple[str, list], None, None]:
    """Wrap a read-group iterator and print periodic progress to stderr.

    *live_display_active* signals that a `LiveBatchDisplay` footer (the
    scroll-region TUI used by `fillet batch`) is already driving a per-sample
    read-count/rate readout for this exact classification stage -- see
    `batch_display.py`'s "Stage" row. In that case this print is pure
    redundant noise (and, worse, an unsynchronized write to stdout/stderr
    racing the footer's own direct-to-tty ANSI redraws -- see
    `LiveBatchDisplay._draw_footer`'s resize-notice comment for the same
    cross-channel race), so it's suppressed entirely rather than merely
    coarsened. When no live TUI is active (plain `--verbose`, e.g. piped to
    a log file or `--log-file`), the interval is coarsened from the old
    10,000 to 50,000 reads -- still useful for a long unattended run without
    flooding scrollback for every sample.
    """
    if not verbose or live_display_active:
        yield from groups
        return
    t0 = time.monotonic()
    for n, item in enumerate(groups, 1):
        yield item
        if n % interval == 0:
            elapsed = time.monotonic() - t0
            rate = n / elapsed if elapsed > 0 else 0.0
            print(f"[Fillet] {sid}: {n:,} reads @ {rate:.0f} reads/s", file=sys.stderr, flush=True)


def infer_sample_id(path: str) -> str:
    name = Path(path).name
    for suffix in [".outfmt6.gz", ".outfmt6", ".blasttab.gz", ".blasttab", ".tab.gz", ".tsv.gz", ".tab", ".tsv", ".gz"]:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return Path(name).stem


def _resolve_composite_v2_damage_anchor(cfg: Dict, args: argparse.Namespace) -> float:
    """Pick the composite-v2 damage anchor for this run's LAST alignment mode and
    store it in ``cfg["summary"]["composite_v2_damage_anchor"]`` (the key
    ``summarize_assignments`` reads). Returns the value applied.

    ``[summary] composite_v2_damage_anchor`` (default 0.10) is the pooled
    terminal C>T/G>A rate at which the v2 damage term saturates, calibrated on
    LOCAL alignments (lastal -T 0). Whole-read alignment (lastal -T 1, the
    default) reports ~4x higher pooled terminal rates, so for a whole-read run
    ``[summary] composite_v2_damage_anchor_whole_read`` is used instead. Its
    default is also 0.10 (gate unchanged): a 0.40 whole-read anchor removes the
    ~+0.09 v2 uplift every above-genus row gets under whole-read alignment, but
    was measured (four-region benchmark, 2026-11) to act like a uniform ~0.59 v2
    bar, i.e. less targeted than the high-rank/outside-floor clauses; the knob is
    kept so the calibration can be chosen per alignment mode. The alignment mode comes from
    ``args.__last_whole_read__`` (injected by run_metagenome_pipeline(), i.e.
    every batch/metagenome run) or ``args.last_whole_read`` (a direct
    ``fillet classify`` invocation that declares how its MAF was made); when
    neither is set the MAF's origin is unknown and the local-alignment anchor is
    kept, exactly as before this knob existed.
    """
    from .relic_lca import COMPOSITE_V2_DAMAGE_ANCHOR_DEFAULT, COMPOSITE_V2_DAMAGE_ANCHOR_WHOLE_READ_DEFAULT
    summary = cfg.setdefault("summary", {})
    local_anchor = float(summary.get("composite_v2_damage_anchor", COMPOSITE_V2_DAMAGE_ANCHOR_DEFAULT) or COMPOSITE_V2_DAMAGE_ANCHOR_DEFAULT)
    whole = getattr(args, "__last_whole_read__", None)
    if whole is None:
        whole = getattr(args, "last_whole_read", None)
    if whole:
        anchor = float(summary.get("composite_v2_damage_anchor_whole_read", COMPOSITE_V2_DAMAGE_ANCHOR_WHOLE_READ_DEFAULT) or local_anchor)
    else:
        anchor = local_anchor
    summary["composite_v2_damage_anchor"] = anchor
    return anchor


def _read_depth_file(path: Optional[str]) -> Dict[str, int]:
    """Read a TSV with sample_id and total_reads columns; returns {sample_id: int}."""
    if not path:
        return {}
    import csv as _csv
    out: Dict[str, int] = {}
    with open(path, "r", encoding="utf-8", newline="") as fh:
        for row in _csv.DictReader(fh, delimiter="\t"):
            sid = row.get("sample_id") or row.get("sample") or row.get("library_id")
            depth = row.get("total_reads") or row.get("reads") or row.get("depth")
            if sid and depth:
                try:
                    out[str(sid).strip()] = int(float(str(depth).strip()))
                except ValueError:
                    pass
    return out


def _sample_roles(sheet: Dict[str, Dict[str, str]]) -> Dict[str, str]:
    out = {}
    for sid, row in sheet.items():
        role = row.get("role") or row.get("type") or row.get("control_type") or row.get("sample_type") or "sample"
        out[sid] = role
    return out


def _neg_ids_for_antiquity(sample_roles: Dict[str, str]) -> List[str]:
    """W79: blank / negative-control sample ids (the Blank ctrl spoke's definition)."""
    from .authenticity_spokes import negative_samples_from_roles
    return negative_samples_from_roles(sample_roles)


def _load_tax(args: argparse.Namespace) -> Taxonomy:
    nodes_path = getattr(args, "nodes", None)
    if nodes_path:
        warning = taxonomy_age_warning_for_date(_nodes_dmp_mtime_iso(nodes_path))
        if warning:
            print(f"[Fillet] WARNING: {warning} (path: {nodes_path})")
    return Taxonomy.from_paths(nodes=args.nodes, names=args.names, taxonomy_tsv=args.taxonomy_tsv, root_taxid=args.root_taxid)


def _resolve_uniweight_for_classify(args: argparse.Namespace, argv: Sequence[str]):
    """Resolve the UniqWeight index for a standalone `classify` run.

    UniqWeight is enabled by default, but a bare `classify` run (unlike
    metagenome/batch) never builds a DB itself, so it has no way to produce a
    missing index -- only fail loudly when the user explicitly asked for it
    (the exact silent-inertness that made UniqWeight never actually run in
    earlier benchmark phases); otherwise degrade gracefully to disabled, same
    as if it had never been requested at all.

    Returns (uq_con, uq_path); both None when UniqWeight is disabled or no
    index could be resolved.
    """
    if getattr(args, "no_uniweight", False):
        return None, None
    from .metagenome import _auto_discover_uniweight_index
    from .builddb import load_uniqueness_index

    uq_path = getattr(args, "uniqueness_index", None) or _auto_discover_uniweight_index(
        getattr(args, "blast_db_dir", None),
        getattr(args, "last_db_prefix", None),
    )
    uq_con = load_uniqueness_index(Path(uq_path)) if uq_path else None
    if uq_con is not None:
        return uq_con, uq_path

    _explicit = any(a in ("--uniqweight", "--uniweight") for a in argv)
    if _explicit:
        raise SystemExit(
            "UniqWeight was requested (--uniqweight) but no valid uniqueness index "
            f"could be loaded (resolved path: {uq_path!r}).\n"
            "  • For a batch/metagenome run it is auto-built at "
            "<last_db_prefix>.uniqueness.db — check the build stage succeeded.\n"
            "  • Or pass --uniqueness-index PATH to a SQLite index built by "
            "tools/build_uniweight_index.py.\n"
            "  • Do NOT pass nt_accession_index.tsv.gz (that is the accession lookup, "
            "not a uniqueness index).\n"
            "Refusing to run with UniqWeight silently disabled."
        )
    print(
        "[Fillet] UniqWeight is enabled by default but no uniqueness index was found "
        "-- continuing with UniqWeight disabled. Pass --uniqueness-index PATH to enable "
        "it, or --no-uniqweight to silence this message.",
        file=sys.stderr,
    )
    return None, None


def _simulation_preflight(args: argparse.Namespace) -> int:
    """Run-start ground-truth manifest check for ``--simulation`` (before any
    alignment/classification compute): every manifest accession/species must
    resolve to a taxid. Prints a loud WARNING for unresolved ones; with
    ``--simulation-strict`` returns 1 so the caller aborts early. Returns 0
    otherwise (including when there is no manifest to check or the taxonomy
    isn't available yet -- the scoring stage still reports unresolved truth)."""
    if not getattr(args, "simulation", False) or not getattr(args, "sim_manifest", None):
        return 0
    from .simulation import UnresolvedTruthError, preflight_ground_truth
    try:
        tax = _load_tax(args)
    except (AttributeError, ValueError, OSError) as exc:
        print(f"[Fillet] WARNING: --simulation preflight skipped (taxonomy not loadable: {exc})",
              file=sys.stderr)
        return 0
    try:
        preflight_ground_truth(
            args.sim_manifest, getattr(args, "sim_nt_index", None), tax,
            strict=getattr(args, "sim_strict", False),
        )
    except UnresolvedTruthError as exc:
        print(f"Error: --simulation-strict: {exc}", file=sys.stderr)
        return 1
    except (FileNotFoundError, ValueError) as exc:
        print(f"Error: --simulation-ground-truth-manifest: {exc}", file=sys.stderr)
        return 1
    return 0


def _run_inline_simulation_scoring(
    args: argparse.Namespace,
    assignments: "List[ReadAssignment]",
    tax: "Taxonomy",
    outdir: Path,
    filter_removal_log: "Optional[Dict[Tuple[str, str], str]]" = None,
) -> "Optional[Tuple[List[Dict], List[Dict], Dict[str, str]]]":
    """The --simulation hook fired at the end of cmd_classify (and therefore
    every metagenome/batch/bmet run, all of which construct a classify_args
    Namespace and call cmd_classify internally).

    A failure here does NOT abort the run -- this sample's real
    classification outputs are already written and valid by the time this
    is called; simulation scoring is a diagnostic layered on top, not part
    of the pipeline's own correctness. The warning is deliberately loud
    (printed to stderr, not swallowed) so a misconfigured --simulation run
    is never silently a no-op -- matching this project's established
    fail-loud-not-silent convention for ground-truth/weighting features.

    Returns (read_rows, taxon_rows, metadata) -- read_rows/taxon_rows are the
    same row lists written to the TSVs below, and metadata is the parsed
    --simulation-metadata file ({} if none given or unreadable, Phase F) --
    so the caller can also persist all three into the .fillet SQLite via
    write_viewer_sqlite()'s simulation_read_rows/simulation_taxon_rows/
    simulation_metadata params (Phase D/F). Returns None if scoring didn't
    run at all (missing index, unresolvable ground truth) -- the caller must
    not write empty simulation tables in that case, since that would look
    identical to "ran, found nothing."
    """
    sim_nt_index = getattr(args, "sim_nt_index", None)
    sim_manifest = getattr(args, "sim_manifest", None)
    if not sim_nt_index and not sim_manifest:
        print("[Fillet] WARNING: --simulation requires --simulation-nt-index and/or "
              "--simulation-ground-truth-manifest -- skipping simulation scoring.",
              file=sys.stderr)
        return None

    from .simulation import (
        ReadScore, UNRESOLVED_TRUTH_FIELDS, UnresolvedTruthError, iter_dedup_dropped_ids,
        read_scores_to_rows, score_dedup_dropped_as_tn, score_simulation_from_read_rows,
        taxon_summaries_to_rows,
    )
    min_resolution_fraction = getattr(args, "sim_min_resolution_fraction", 0.5)
    sim_strict = getattr(args, "sim_strict", False)
    dedup_unresolved: Dict[str, int] = {}

    # --simulation-strict at SCORING time never aborts here: this sample's
    # classification outputs are already written, but its .fillet is written
    # AFTER this hook returns, so an abort would lose the .fillet (and, in a
    # batch, kill every later library). Instead the scoring is retried
    # non-strictly so the normal outputs/.fillet/unresolved-truth file are all
    # written, the failure is recorded (strict_failures -> args attribute ->
    # pipeline summary/provenance), and the process exits non-zero at the end
    # (cmd_classify returns 1; fillet batch/metagenome exit 1 after every
    # sample has finished). Strict stays fatal at PREFLIGHT (before any compute).
    strict_failures: List[str] = []

    def _strict_record(exc: Exception) -> None:
        msg = str(exc)
        if msg not in strict_failures:
            strict_failures.append(msg)
            print(f"Error: --simulation-strict: {args.prefix}: {msg} -- outputs for this "
                  f"sample are still being written; the run will exit non-zero.",
                  file=sys.stderr)

    def _strict_or_retry(call):
        """call(strict) -> result. Strict first; on UnresolvedTruthError record it
        and redo the identical call non-strictly so the outputs can be written."""
        try:
            return call(sim_strict)
        except UnresolvedTruthError as e:
            if not sim_strict:
                raise
            _strict_record(e)
            return call(False)

    # Row-preserving scoring straight off the in-memory `assignments` list --
    # NOT via a {read_id: ...} dict (see score_simulation_from_read_rows's
    # docstring): high-read-depth ART/gargammel simulations can legitimately
    # emit the same read_id for many distinct physical reads, and a dict
    # built from `assignments` here would silently keep only one of them.
    # `assignments` is already fully in memory, so iterating it twice (once
    # to resolve accessions, once to score) costs nothing extra.
    #
    # Third element: reuses the EXACT SAME "{sample_id}::{read_id}::{i}"
    # formula, over this SAME `assignments` list in this SAME order, that
    # write_viewer_sqlite()'s read_assignment-writing loop independently
    # computes for this row -- guarantees the two tables agree on read_key
    # for the same physical read (see ReadScore.source_key's docstring for
    # why this used to silently diverge).
    def _assignment_pairs():
        return (
            (a.read_id, (a.assigned_taxid or None), f"{a.sample_id}::{a.read_id}::{i}")
            for i, a in enumerate(assignments, start=1)
        )

    _query_fasta_path = args.query_fasta[0] if getattr(args, "query_fasta", None) else None

    # True-negative accounting: reads dropped as PCR duplicates never reach
    # `assignments` at all, so they're invisible to the scoring below unless
    # explicitly folded in. Computed BEFORE scoring (not after, via a
    # post-hoc rebuild) so score_simulation_from_read_rows's own
    # extra_scores/query_fasta_path machinery -- the input-read-count fields,
    # the zero-row-taxon synthesis -- sees the true-negative population from
    # the start instead of having it silently discarded by a rebuild.
    # Best-effort: a missing/unreadable dedup-dropped file just means no TN
    # accounting this run, not a failure.
    tn_scores: List["ReadScore"] = []
    sim_dedup_dropped_path = getattr(args, "sim_dedup_dropped_path", None)
    if sim_dedup_dropped_path:
        try:
            def _dedup_call(strict_flag):
                dedup_unresolved.clear()
                return score_dedup_dropped_as_tn(
                    lambda: iter_dedup_dropped_ids(sim_dedup_dropped_path), tax,
                    sim_nt_index, min_resolution_fraction=min_resolution_fraction,
                    manifest_path=sim_manifest, strict=strict_flag,
                    unresolved_counts=dedup_unresolved,
                )
            tn_scores, _n_dropped_rows, _n_dropped_distinct = _strict_or_retry(_dedup_call)
        except (FileNotFoundError, ValueError) as e:
            print(f"[Fillet] WARNING: --simulation could not incorporate dedup-dropped "
                  f"reads for {args.prefix} (continuing without true-negative "
                  f"accounting): {e}", file=sys.stderr)
            tn_scores = []

    try:
        sim_result = _strict_or_retry(lambda strict_flag: score_simulation_from_read_rows(
            _assignment_pairs, tax, sim_nt_index,
            min_resolution_fraction=min_resolution_fraction,
            manifest_path=sim_manifest, source_desc=f"{args.prefix} read assignments",
            query_fasta_path=_query_fasta_path,
            extra_scores=tn_scores or None,
            strict=strict_flag, dedup_unresolved_counts=dedup_unresolved,
        ))
    except ValueError as e:
        print(f"[Fillet] WARNING: --simulation scoring skipped for {args.prefix}: {e}",
              file=sys.stderr)
        if sim_strict:
            # Nothing could be graded (e.g. resolution fraction below threshold:
            # a real library in a simulation batch). Same non-fatal-now,
            # non-zero-at-the-end treatment as unresolved truth.
            _strict_record(e)
            setattr(args, "__sim_strict_failure__", "; ".join(strict_failures))
        return None

    # Final-gated scoring: same ground truth, but the CALLED side is each
    # read's final_taxid (post taxon-level authenticity/stacking filters --
    # what the GUI/taxon_summary actually shows) instead of the raw pre-filter
    # assigned_taxid above. This is the scoring basis that should be trusted
    # for TAS/recall/FP judgments going forward -- the raw-based
    # simulation_reads.tsv/simulation_summary.tsv above are kept unchanged
    # alongside it specifically so the two remain directly comparable (are
    # the taxon-level filters themselves too strict/not strict enough?).
    # Reuses the identical accession/ground-truth resolution machinery, so
    # this costs one more full pass over `assignments`, not a rebuilt index.
    from .read_fate import resolve_final_read_taxa
    _final_cache = resolve_final_read_taxa(assignments, filter_removal_log or {}, tax)

    def _final_pairs():
        return (
            (
                a.read_id,
                (_final_cache[(a.sample_id, a.assigned_taxid)][0] or None),
                f"{a.sample_id}::{a.read_id}::{i}",
            )
            for i, a in enumerate(assignments, start=1)
        )

    try:
        sim_result_final = _strict_or_retry(lambda strict_flag: score_simulation_from_read_rows(
            _final_pairs, tax, sim_nt_index,
            min_resolution_fraction=min_resolution_fraction,
            manifest_path=sim_manifest, source_desc=f"{args.prefix} final classifications",
            query_fasta_path=_query_fasta_path,
            # Same TN population applies unchanged to the final-gated result:
            # dropped-as-duplicate reads never reached classification at all,
            # so there's no raw-vs-final distinction for them.
            extra_scores=tn_scores or None,
            strict=strict_flag, dedup_unresolved_counts=dedup_unresolved,
        ))
    except ValueError as e:
        sim_result_final = None
        print(f"[Fillet] WARNING: --simulation final-gated scoring skipped for "
              f"{args.prefix}: {e}", file=sys.stderr)

    sim_reads_path = outdir / f"{args.prefix}.simulation_reads.tsv"
    sim_summary_path = outdir / f"{args.prefix}.simulation_summary.tsv"
    read_rows = read_scores_to_rows(sim_result.scores)
    taxon_rows = taxon_summaries_to_rows(sim_result.taxon_summaries)
    write_tsv(sim_reads_path, read_rows,
              ["read_id", "true_taxid", "called_taxid", "category",
               "lineage_recall", "lineage_divergence", "tas", "fp_specificity"])
    write_tsv(sim_summary_path, taxon_rows,
              ["taxid", "name", "n_simulated", "n_TP_exact", "n_TP_conservative", "n_near_TP", "n_pTP",
               "n_FP_moderate", "n_FP_severe", "n_FP_moderate_species", "n_FP_moderate_ancestral",
               "n_FP_severe_species", "n_FP_severe_ancestral", "n_unclassified", "n_TN", "recall",
               "divergence", "mean_tas", "n_input_reads", "n_never_aligned", "recall_of_input",
               "mean_tas_of_input"])
    print(f"[Fillet] Wrote: {sim_reads_path} ({sim_result.n_scored_reads} reads) [raw, pre-filter]")
    if sim_result.n_ground_truth_taxa_with_zero_rows:
        print(
            f"[Fillet] Note: {args.prefix}: {sim_result.n_ground_truth_taxa_with_zero_rows} "
            f"ground-truth taxon/taxa had zero scored reads (100% never aligned) and would "
            f"otherwise be absent from {sim_summary_path.name} entirely -- now present with "
            f"n_simulated=0, n_input_reads>0.",
        )
    print(f"[Fillet] Wrote: {sim_summary_path} ({len(sim_result.taxon_summaries)} simulated taxa) [raw, pre-filter]")
    # Always written (header-only when everything resolved) so a clean run is
    # distinguishable from one that never checked.
    sim_unresolved_path = outdir / f"{args.prefix}.simulation_unresolved_truth.tsv"
    write_tsv(sim_unresolved_path, sim_result.unresolved_truth, UNRESOLVED_TRUTH_FIELDS)
    print(f"[Fillet] Wrote: {sim_unresolved_path} "
          f"({len(sim_result.unresolved_truth)} unresolved reference accession(s))")
    if sim_result.n_duplicate_id_rows:
        print(
            f"[Fillet] Note: {args.prefix}: {sim_result.n_rows} simulated read(s), "
            f"{sim_result.n_distinct_read_ids} distinct read ID(s) -- "
            f"{sim_result.n_duplicate_id_rows} duplicate-ID row(s) scored individually "
            f"rather than collapsed (expected for high-read-depth ART/gargammel "
            f"simulation against a small reference set).",
        )

    # Final-gated counterpart -- the recommended scoring basis (reflects what
    # a real user sees after taxon-level filtering), written alongside the
    # raw files above rather than replacing them, so the two stay directly
    # comparable (see this function's own comment above `_final_pairs`).
    if sim_result_final is not None:
        sim_reads_final_path = outdir / f"{args.prefix}.simulation_reads_final.tsv"
        sim_summary_final_path = outdir / f"{args.prefix}.simulation_summary_final.tsv"
        read_rows_final = read_scores_to_rows(sim_result_final.scores)
        taxon_rows_final = taxon_summaries_to_rows(sim_result_final.taxon_summaries)
        write_tsv(sim_reads_final_path, read_rows_final,
                  ["read_id", "true_taxid", "called_taxid", "category",
                   "lineage_recall", "lineage_divergence", "tas", "fp_specificity"])
        write_tsv(sim_summary_final_path, taxon_rows_final,
                  ["taxid", "name", "n_simulated", "n_TP_exact", "n_TP_conservative", "n_near_TP", "n_pTP",
                   "n_FP_moderate", "n_FP_severe", "n_FP_moderate_species", "n_FP_moderate_ancestral",
                   "n_FP_severe_species", "n_FP_severe_ancestral", "n_unclassified", "n_TN", "recall",
                   "divergence", "mean_tas", "n_input_reads", "n_never_aligned", "recall_of_input",
                   "mean_tas_of_input"])
        print(f"[Fillet] Wrote: {sim_reads_final_path} ({sim_result_final.n_scored_reads} reads) [final-gated]")
        print(f"[Fillet] Wrote: {sim_summary_final_path} ({len(sim_result_final.taxon_summaries)} simulated taxa) [final-gated]")

    # Phase F: optional descriptive context (damage/fragment-length params,
    # age, free-form notes) -- purely informational, never fed back into the
    # scoring above. A missing/unreadable file is a warning, not a failure.
    sim_metadata: Dict[str, str] = {}
    sim_metadata_file = getattr(args, "sim_metadata_file", None)
    if sim_metadata_file:
        from .simulation import parse_simulation_metadata_file, simulation_metadata_to_rows
        try:
            sim_metadata = parse_simulation_metadata_file(sim_metadata_file)
            sim_metadata_path = outdir / f"{args.prefix}.simulation_metadata.tsv"
            write_tsv(sim_metadata_path, simulation_metadata_to_rows(sim_metadata),
                      ["key", "label", "value"])
            print(f"[Fillet] Wrote: {sim_metadata_path} ({len(sim_metadata)} field(s))")
        except (FileNotFoundError, ValueError) as e:
            print(f"[Fillet] WARNING: --simulation-metadata could not be read for "
                  f"{args.prefix} (continuing without it): {e}", file=sys.stderr)
            sim_metadata = {}

    if strict_failures:
        # Surfaced to the caller (cmd_classify -> exit code; run_metagenome_pipeline ->
        # pipeline_summary.json / .fillet provenance / batch exit code) only now,
        # after every normal output above has been written.
        setattr(args, "__sim_strict_failure__", "; ".join(strict_failures))
        print(f"[Fillet] ERROR: --simulation-strict: {args.prefix}: simulation truth was NOT "
              f"fully resolved (see {sim_unresolved_path.name}). All outputs were still "
              f"written; this run will exit non-zero.", file=sys.stderr)

    return read_rows, taxon_rows, sim_metadata


def _gate_params_for_display(cfg) -> Optional[Dict[str, str]]:
    """The composite-gate settings of this run (display only: the RELIC chart's
    gate text in the tooltip/legend), taken from the effective config; None when none are present."""
    sc = cfg.get("summary", {}) if isinstance(cfg, dict) else {}
    keys = ("composite_version", "min_composite_authenticity",
            "min_composite_authenticity_v2", "min_composite_authenticity_v2_leaf")
    out = {k: str(sc[k]) for k in keys if k in sc}
    return out or None


def cmd_classify(args: argparse.Namespace) -> int:
    from .preflight_guards import classify_guard_errors
    _guard_errors, _guard_warnings = classify_guard_errors(args)
    if _guard_errors:
        print(f"Error: {_guard_errors[0]}", file=sys.stderr)
        return 1
    for _guard_warning in _guard_warnings:
        print(f"Warning: {_guard_warning}", file=sys.stderr)
    # Direct `fillet classify` only: batch/metagenome callers (which set
    # analyses_outdir) already ran the preflight once at their own start.
    if not getattr(args, "analyses_outdir", None):
        _rc = _simulation_preflight(args)
        if _rc:
            return _rc
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    # Per-sample outputs -- read_assignments/taxon_summary/filter_removals/
    # plausibility_audit, the viewer json/html, damage plots, supplementary
    # report, and sim/deconv TSVs -- land under Analyses/<sample>/ when the
    # caller sets analyses_outdir (metagenome.py's run_metagenome_pipeline,
    # for every batch/metagenome run); a bare `fillet classify` invocation
    # has no such directory and keeps writing all of these flat into outdir,
    # same as before. The .fillet database is the one exception: it's always
    # written flat here and moved into Libraries/ afterward by the caller
    # (metagenome.py) -- see its own move-after-write comment there.
    analyses_outdir = Path(getattr(args, "analyses_outdir", None) or outdir)
    analyses_outdir.mkdir(parents=True, exist_ok=True)

    # Benchmark Mode Phase E (stretch): coarse per-phase tracking for a
    # direct `fillet classify` run. Internal callers (run_metagenome_pipeline's
    # constructed classify_args Namespace) never set benchmark=True, so this
    # is inert unless a user runs `fillet classify --benchmark` directly.
    from .benchmarking import ResourceTracker, finalize_benchmark_tracker
    tracker = None
    if getattr(args, "benchmark", False):
        tracker = ResourceTracker(
            session_name=outdir.name, dataset=getattr(args, "prefix", "classify") or "classify",
        )
        tracker.set_run_context(
            threads=getattr(args, "threads", None),
            n_samples=len(args.input) if getattr(args, "input", None) else 0,
        )
        tracker.start_step("Read inputs + classify")
    benchmark_output = getattr(args, "benchmark_output", None)
    verbose = getattr(args, "verbose", False)
    # Same signal _progress_groups() already uses (see its docstring): a
    # LiveBatchDisplay footer (fillet batch's scroll-region TUI) is already
    # showing this library's phase/progress, so the per-input "[Fillet] ..."
    # info lines and the per-output-file "[Fillet] Wrote: ..." lines below are
    # pure duplicated noise that floods scrollback once per library in a
    # batch. Condensed rather than removed -- collected into _written_files
    # and reported as one summary line near the end of this function instead.
    # Standalone `fillet classify` runs never set this, so their output is
    # unaffected.
    live_display_active = getattr(args, "live_display_active", False)
    _written_files: List[str] = []

    cfg = load_config(args.config)
    cfg = apply_mode_profile(cfg, getattr(args, "mode", "auto"))
    cfg = apply_config_overrides(cfg, args)
    # Composite-v2 damage anchor follows the MAF's alignment mode (whole-read
    # lastal -T 1 vs local -T 0) -- see _resolve_composite_v2_damage_anchor.
    _composite_v2_anchor_applied = _resolve_composite_v2_damage_anchor(cfg, args)
    tax = _load_tax(args)
    acc2taxid = read_acc2taxid(args.acc2taxid)
    sample_sheet = read_sample_sheet(args.sample_sheet)
    sample_roles = _sample_roles(sample_sheet)
    regional = read_regional_taxa(args.regional_taxa)
    # Auto-discover the coverage-density safeguard's companion file alongside
    # --regional-taxa, same naming convention generate_plausibility() writes
    # it under (<plausibility_tsv_stem>.coverage_density.tsv). Absent for any
    # hand-curated plausibility.tsv, or one generated by a Fillet version that
    # predates this safeguard -- read_coverage_density() returns {} in that
    # case, which summarize_assignments() treats as "safeguard off, keep
    # eco_checked kingdom-only" (see its coverage_density docstring).
    _coverage_density: Dict[str, Dict[str, float]] = {}
    if args.regional_taxa:
        from .plausibility import _coverage_density_path, read_coverage_density
        _coverage_density = read_coverage_density(_coverage_density_path(args.regional_taxa))
        if _coverage_density and getattr(args, "verbose", False) and not live_display_active:
            print(
                f"[Fillet] Coverage-density safeguard active: "
                f"{len(_coverage_density)} taxa_group(s) from "
                f"{_coverage_density_path(args.regional_taxa)}",
                file=sys.stderr,
            )
    contaminants = read_contaminants(getattr(args, "contaminants_file", None))
    palynology_taxa = read_support_table(getattr(args, "palynology_table", None))
    # Per-sample override (injected by batch for UDG library-prep treatment --
    # see feature_udg_treatment_plan_2026-09-17.md). Always defined (unlike
    # __fossil_taxa_override__ below, "none" is itself the valid default value,
    # not a sentinel for "not supplied"): a bare `fillet classify` invocation
    # that never goes through run_metagenome_pipeline() simply has no such
    # attribute on args, so this getattr() falls back to "none" -- identical to
    # current behavior for every existing caller.
    _udg_treatment_override = getattr(args, "__udg_treatment_override__", None) or "none"
    # Per-sample override (injected by batch for site/age-resolved fossil support)
    _fos_override = getattr(args, "__fossil_taxa_override__", None)
    if _fos_override is not None:
        fossil_taxa = None  # batch-wide set not used; per-sample dict takes over
    else:
        fossil_taxa = read_support_table(getattr(args, "fossil_table", None))
    # __sample_depths_override__ (injected by run_pipeline() with the real
    # post-dedup input read count it already computed for this sample) takes
    # priority over --depth-file -- same in-process-value convention as
    # __fossil_taxa_override__/__udg_treatment_override__ above, avoiding a
    # throwaway depth-file write to disk for a value the caller already has.
    _depths_override = getattr(args, "__sample_depths_override__", None)
    sample_depths = _depths_override if _depths_override is not None else _read_depth_file(
        getattr(args, "depth_file", None)
    )
    uq_con, uq_path = _resolve_uniweight_for_classify(args, sys.argv)
    if uq_con is not None and getattr(args, "verbose", False) and not live_display_active:
        from .builddb import read_uniqueness_meta
        _uq_meta = read_uniqueness_meta(uq_con)
        print(
            f"[Fillet] UniqWeight index: {uq_path} "
            f"(variant={_uq_meta.get('variant', 'unknown')}, "
            f"rank={_uq_meta.get('diversity_rank', '?') or 'n/a'}, "
            f"rows={_uq_meta.get('n_rows', '?')})",
            file=sys.stderr,
        )
    dirichlet_alpha = float(getattr(args, "dirichlet_alpha", 0.0))
    damage_weight = float(getattr(args, "damage_weight", 0.0))
    # Default so the Bayesian-classifier branch below (which has no organelle-ref
    # discovery of its own -- this metric is reporting-only, independent of which
    # classifier variant ran) still has a defined value to pass to
    # summarize_assignments() further down.
    _or_index = None
    # Same "defined on both branches" convention as _or_index above -- the Bayesian
    # classifier variant below has no damage-recovery wiring of its own (out of scope,
    # see fillet.damage_recovery's module docstring), so this stays None on that path;
    # the per-sample verbose logging further down needs it defined either way.
    _flank_recoverer = None
    if dirichlet_alpha > 0.0 or damage_weight > 0.0:
        from .relic_lca_bayes import BayesianRelicLCAClassifier
        clf = BayesianRelicLCAClassifier(
            tax, cfg, regional_taxa=regional,
            dirichlet_alpha=dirichlet_alpha,
            damage_likelihood_weight=damage_weight,
        )
        # BayesianRelicLCAClassifier has no constructor path for
        # uniqueness_index/barcode_index at all, and its own EM loop skips the
        # base classifier's post-EM coherence-lift and rank-cap cleanup steps
        # (copied-then-diverged code) -- always print this, not gated on
        # --verbose, since it's a correctness caveat, not routine progress info.
        print(
            "[Fillet] WARNING: --dirichlet-alpha/--damage-weight select the "
            "experimental Bayesian classifier variant, which does NOT support "
            "UniqWeight, the barcode-locus downweight, or the standard "
            "classifier's post-EM coherence-lift/rank-cap cleanup steps -- all "
            "silently unavailable for this run, regardless of --uniqweight/"
            "--uniqueness-index/other flags. Results are not directly "
            "comparable to a standard (non-Bayesian) run.",
            file=sys.stderr,
        )
        if args.verbose:
            print(
                f"[Fillet] Experimental Bayesian mode: "
                f"dirichlet_alpha={dirichlet_alpha}, damage_weight={damage_weight}",
                file=sys.stderr,
            )
    else:
        # Auto-discover barcode index from blast_db_dir or from args.barcode_index_path
        _bc_index = None
        _bc_path = getattr(args, "barcode_index_path", None)
        if not _bc_path:
            from .metagenome import _auto_discover_barcode_index
            _bc_tsv = _auto_discover_barcode_index(
                getattr(args, "blast_db_dir", None),
                getattr(args, "last_db_prefix", None),
            )
            if _bc_tsv:
                _bc_path = str(_bc_tsv)
        if _bc_path:
            from .io import BarcodeIndex
            _bc_index = BarcodeIndex.load(Path(_bc_path))
            if getattr(args, "verbose", False) and not live_display_active:
                print(f"[Fillet] Barcode index: {_bc_path}", file=sys.stderr)
        # Auto-discover gene-loci index alongside the barcode index (same
        # discovery order — blast_db_dir / last_db_prefix — as BarcodeIndex above).
        from .metagenome import _auto_discover_gene_loci_index
        _gl_tsv = _auto_discover_gene_loci_index(
            getattr(args, "blast_db_dir", None),
            getattr(args, "last_db_prefix", None),
        )
        _gl_index = None
        if _gl_tsv:
            from .io import GeneLocusIndex
            _gl_index = GeneLocusIndex.load(_gl_tsv)
            if getattr(args, "verbose", False) and not live_display_active:
                print(f"[Fillet] Gene-loci index: {_gl_tsv}", file=sys.stderr)
        # Auto-discover organelle-ref index (same discovery order as barcode/gene-loci
        # above). Reporting-only metric (organelle_locus_clusters/organelle_locus_weight
        # on TaxonSummary) -- not consumed by RelicLCAClassifier itself, only threaded
        # into summarize_assignments() below.
        from .metagenome import _auto_discover_organelle_ref_index
        _or_tsv = _auto_discover_organelle_ref_index(
            getattr(args, "blast_db_dir", None),
            getattr(args, "last_db_prefix", None),
        )
        _or_index = None
        if _or_tsv:
            from .io import OrganelleRefIndex
            _or_index = OrganelleRefIndex.load(_or_tsv)
            if getattr(args, "verbose", False) and not live_display_active:
                print(f"[Fillet] Organelle-ref index: {_or_tsv}", file=sys.stderr)
        # Post-hoc soft-clip damage recovery (RELIC-LCA holistic-fix, Cluster 3) -- see
        # fillet.damage_recovery's module docstring. Returns None (feature disabled,
        # zero behavior change) unless [damage.recovery].blastdb_dir is explicitly
        # configured; never raises even if blastdbcmd is unavailable.
        from .damage_recovery import build_recoverer_from_config
        _flank_recoverer = build_recoverer_from_config(cfg)
        if _flank_recoverer is not None and args.verbose and not live_display_active:
            print(
                f"[Fillet] Damage recovery: blastdb={_flank_recoverer.blast_db_dir} "
                f"db_name={_flank_recoverer.db_name} max_clip={_flank_recoverer.max_clip}",
                file=sys.stderr,
            )
        clf = RelicLCAClassifier(
            tax, cfg, regional_taxa=regional,
            uniqueness_index=uq_con,
            barcode_index=_bc_index,
            gene_locus_index=_gl_index,
            flank_recoverer=_flank_recoverer,
        )

    inputs = list(args.input)
    sample_ids = args.sample_id or [infer_sample_id(x) for x in inputs]
    if len(sample_ids) != len(inputs):
        finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
        raise SystemExit("--sample-id must have same number of values as --input")
    fastas = args.query_fasta or [None] * len(inputs)
    if len(fastas) != len(inputs):
        finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
        raise SystemExit("--query-fasta must have same number of values as --input")

    em_iterations = int(getattr(args, "em_iterations", 1))
    emit_unaligned_reads = bool(getattr(args, "emit_unaligned_reads", False))
    assignments: List[ReadAssignment] = []
    for path, sid, fasta in zip(inputs, sample_ids, fastas):
        if args.verbose and not live_display_active:
            print(f"[Fillet] Reading {path} as sample {sid}", file=sys.stderr)
        qlens = read_fasta_lengths(fasta) if fasta else {}
        seqs = read_fasta_records_multi(fasta) if fasta else {}
        _emit_unaligned_this_sample = emit_unaligned_reads and bool(fasta)
        if emit_unaligned_reads and not fasta and not live_display_active:
            print(f"[Fillet] {sid}: --emit-unaligned-reads has no effect without "
                  f"--query-fasta (the full read population isn't known otherwise)",
                  file=sys.stderr)
        is_maf = str(path).endswith('.maf') or str(path).endswith('.maf.gz')
        if is_maf:
            hits = iter_last_maf_hits(path, acc2taxid=acc2taxid, query_lengths=qlens, sample_id=sid)
        else:
            hits = iter_blast_hits(path, columns=args.columns, acc2taxid=acc2taxid, query_lengths=qlens, sample_id=sid)
        groups = _progress_groups(
            group_hits_by_read(hits), sid, args.verbose,
            live_display_active=live_display_active,
        )
        # Damage-recovery flank-resolution counters (fix-round item 3): n_requests/
        # n_resolved are cumulative on the FlankRecoverer instance across every batch
        # AND every sample processed by this one `clf`, so snapshot before/after this
        # sample's classify call to report a per-sample delta below -- otherwise a
        # DB-path misconfiguration or NT-snapshot mismatch that silently drops
        # resolution to near-0% would look identical to "recovery is on and working"
        # from the CLI's own output (see fillet.damage_recovery's module docstring).
        _n_req_before = _flank_recoverer.n_requests if _flank_recoverer is not None else 0
        _n_res_before = _flank_recoverer.n_resolved if _flank_recoverer is not None else 0
        sample_assignments = clf.classify_groups_with_em(
            groups, sample_id=sid, sequences=seqs, em_iterations=em_iterations,
            emit_unaligned=_emit_unaligned_this_sample,
            udg_treatment=_udg_treatment_override,
        )
        assignments.extend(sample_assignments)
        if args.verbose and not live_display_active:
            # W77: which damage mode the classifier resolved for this sample, and why (record only).
            try:
                from .antiquity_record import describe as _antiq_describe
                _antiq_rec = getattr(clf, "antiquity_decisions", lambda: {})().get(sid)
                if _antiq_rec:
                    _antiq_rec["damage_mode_source"] = (
                        "per-sample" if getattr(args, "__damage_mode_source__", None) == "per-sample" else "run-wide")
                    # W79: control flag = sample-sheet role in the Blank ctrl spoke's vocabulary (warning only)
                    _antiq_rec["is_control"] = sid in set(_neg_ids_for_antiquity(sample_roles))
                    print(f"[Fillet] {_antiq_describe(sid, _antiq_rec)}", file=sys.stderr)
                    from .antiquity_record import control_warning as _antiq_cw
                    _cw = _antiq_cw(sid, _antiq_rec)
                    if _cw:
                        print(f"[Fillet] WARNING: {_cw}", file=sys.stderr)
            except Exception:  # pragma: no cover - never fail a run over a log line
                pass
            n_assigned = sum(1 for a in sample_assignments if a.assigned_taxid != "0")
            n_em = sum(1 for a in sample_assignments if a.em_refined)
            n_dmg = sum(1 for a in sample_assignments if a.damage_score > 0)
            print(f"[Fillet] {sid}: {n_assigned}/{len(sample_assignments)} reads assigned", file=sys.stderr)
            if em_iterations > 0:
                print(f"[Fillet] {sid}: {n_em} reads refined by EM pass", file=sys.stderr)
            if n_dmg:
                dmg_vals = [a.damage_score for a in sample_assignments if a.damage_score > 0]
                print(f"[Fillet] {sid}: {n_dmg} reads have damage metrics (mean={sum(dmg_vals)/len(dmg_vals):.3f})", file=sys.stderr)
            if _flank_recoverer is not None:
                _n_req_delta = _flank_recoverer.n_requests - _n_req_before
                _n_res_delta = _flank_recoverer.n_resolved - _n_res_before
                if _n_req_delta > 0:
                    _pct = 100.0 * _n_res_delta / _n_req_delta
                    print(
                        f"[Fillet] {sid}: damage-recovery flank resolution "
                        f"{_n_res_delta}/{_n_req_delta} requests ({_pct:.1f}%)",
                        file=sys.stderr,
                    )
                else:
                    print(
                        f"[Fillet] {sid}: damage-recovery flank resolution: 0 flank "
                        f"requests made this sample (no eligible soft-clips found)",
                        file=sys.stderr,
                    )

    # Pooled blanks (`fillet batch`, injected by run_metagenome_pipeline as __pooled_blanks__): each batch
    # library is classified in its own cmd_classify call, so the negative-control libraries' already-aligned
    # reads are classified here with the SAME classifier and fed to summarize_assignments() as extra samples,
    # which is all the existing blank machinery (blank_fraction, blank_rate_ratio, T6 flag, A cap, the c6
    # 'Blank control' line) needs. They are evidence only: their summary rows are dropped right after
    # summarize_assignments() and their read assignments never reach any output.
    pooled_blank_assignments: List[ReadAssignment] = []
    pooled_blank_ids: List[str] = []
    pooled_blank_depths: Dict[str, int] = {}
    for _pb in list(getattr(args, "__pooled_blanks__", None) or []):
        _bsid = str(_pb["sample_id"])
        if _bsid in sample_ids or _bsid in pooled_blank_ids:
            continue
        if _bsid not in set(_neg_ids_for_antiquity(sample_roles)):
            print(f"[Fillet] WARNING: '{_bsid}' is not a negative-control role in the sample sheet; "
                  f"not pooled.", file=sys.stderr)
            continue
        _bpath = _pb["maf"]
        _bfasta = _pb.get("query")
        if not Path(_bpath).exists():
            print(f"[Fillet] WARNING: blank '{_bsid}' alignment not found ({_bpath}); not pooled into "
                  f"{', '.join(sample_ids)}.", file=sys.stderr)
            continue
        _bqlens = read_fasta_lengths(_bfasta) if _bfasta else {}
        _bseqs = read_fasta_records_multi(_bfasta) if _bfasta else {}
        if str(_bpath).endswith('.maf') or str(_bpath).endswith('.maf.gz'):
            _bhits = iter_last_maf_hits(_bpath, acc2taxid=acc2taxid, query_lengths=_bqlens, sample_id=_bsid)
        else:
            _bhits = iter_blast_hits(_bpath, columns=args.columns, acc2taxid=acc2taxid, query_lengths=_bqlens,
                                     sample_id=_bsid)
        pooled_blank_assignments.extend(clf.classify_groups_with_em(
            group_hits_by_read(_bhits), sample_id=_bsid, sequences=_bseqs, em_iterations=em_iterations,
            emit_unaligned=False, udg_treatment=_udg_treatment_override,
        ))
        pooled_blank_ids.append(_bsid)
        # Blank depth only joins the depth map when every real library here has one too (same denominator
        # basis on both sides of blank_rate_ratio); otherwise both sides fall back to their read counts.
        if _pb.get("depth") and all((sample_depths or {}).get(_s) for _s in sample_ids):
            pooled_blank_depths[_bsid] = int(_pb["depth"])
    if pooled_blank_ids and not live_display_active:
        print(f"[Fillet] Pooled blank control(s) {', '.join(pooled_blank_ids)} into {', '.join(sample_ids)} "
              f"for blank-fraction / contamination flags (blank reads are evidence only, not reported).",
              file=sys.stderr)

    # Apply manual taxon re-routing (Item 12): reassign reads at SRC taxid to DST (or parent).
    reroute_map: Dict[str, str] = {}
    for spec in getattr(args, "reroute_taxids", []):
        if ":" in spec:
            src, dst = spec.split(":", 1)
        else:
            src = spec
            dst = tax.parent(src) or "1"
        reroute_map[src.strip()] = dst.strip()
    if reroute_map:
        for a in assignments + pooled_blank_assignments:
            if a.assigned_taxid in reroute_map:
                a.assigned_taxid = reroute_map[a.assigned_taxid]

    # Build per-sample fossil dicts — either from batch override or from flat file
    _fos_override = getattr(args, "__fossil_taxa_override__", None)
    if _fos_override is not None:
        _fos_ev = getattr(args, "__fos_evidence_texts_override__", []) or []
        _fossil_taxa_by_sample = {sid: _fos_override for sid in sample_ids}
        _fos_evidence_by_sample = {sid: _fos_ev for sid in sample_ids}
    else:
        _fossil_taxa_by_sample = None
        _fos_evidence_by_sample = None

    # Per-sample UDG-treatment dict for summarize_assignments() -- same
    # uniform-value-across-sample_ids convention as _fossil_taxa_by_sample above
    # (this cmd_classify invocation's sample_ids all share one
    # __udg_treatment_override__, set once per run_metagenome_pipeline() call,
    # which is always a single sample in the batch-driven pipeline).
    _sample_udg_treatment = {sid: _udg_treatment_override for sid in sample_ids}
    for _bsid in pooled_blank_ids:
        _sample_udg_treatment[_bsid] = _udg_treatment_override

    if tracker is not None:
        tracker.start_step("Summarize + deconvolve")

    _filter_removal_log: dict = {}
    _plausibility_audit_log: list = []
    summaries = summarize_assignments(
        tax, assignments + pooled_blank_assignments if pooled_blank_assignments else assignments,
        sample_roles=sample_roles,
        config=cfg,
        contaminants=contaminants,
        regional_taxa=regional,
        palynology_taxa=palynology_taxa,
        fossil_taxa=fossil_taxa,
        sample_depths=({**(sample_depths or {}), **pooled_blank_depths} if pooled_blank_depths else sample_depths),
        fossil_taxa_by_sample=_fossil_taxa_by_sample,
        fos_evidence_by_sample=_fos_evidence_by_sample,
        filter_removal_log=_filter_removal_log,
        organelle_index=_or_index,
        plausibility_audit_log=_plausibility_audit_log,
        coverage_density=_coverage_density,
        sample_udg_treatment=_sample_udg_treatment,
    )
    if pooled_blank_ids:
        # Evidence only: the blanks' rows, filter-removal and audit entries never leave this function.
        _pb_set = set(pooled_blank_ids)
        summaries = [s for s in summaries if str(s.sample_id) not in _pb_set]
        for _k in [k for k in _filter_removal_log if str(k[0]) in _pb_set]:
            del _filter_removal_log[_k]
        _plausibility_audit_log[:] = [r for r in _plausibility_audit_log if str(r.get("sample_id")) not in _pb_set]
    if dirichlet_alpha > 0.0 or damage_weight > 0.0:
        from .relic_lca_bayes import annotate_dirichlet_ci, estimate_taxon_damage_rates
        dmg_rates = {}
        for sid in {a.sample_id for a in assignments}:
            dmg_rates.update(estimate_taxon_damage_rates(assignments, sid))
        summaries = annotate_dirichlet_ci(summaries, dirichlet_alpha, dmg_rates)

    # Within-clade deconvolution (default on; skip with --no-deconvolve).
    deconv_rows: list = []
    if not getattr(args, "no_deconvolve", False):
        from .deconvolution import run_deconvolution, deconvolution_to_rows
        deconv_results = run_deconvolution(
            tax, summaries, assignments,
            nodes_path=getattr(args, 'nodes', None),
            blast_db_dir=getattr(args, 'blast_db_dir', None),
            query_fasta=Path(args.query_fasta[0]) if getattr(args, 'query_fasta', None) else None,
            deconv_db_dir=None,  # auto-derives from query_fasta.parent
            threads=getattr(args, 'threads', 8),
            max_clade_seqs_per_taxon=getattr(args, 'max_clade_seqs_per_taxon', 5000),
            use_mini_db=getattr(args, 'mini_db', False),
            max_clade_db_mb=getattr(args, 'max_clade_db_mb', 50.0),
            mini_db_timeout_sec=int(getattr(args, 'mini_db_timeout_min', 30.0) * 60) if getattr(args, 'mini_db_timeout_min', 30.0) > 0 else None,
            max_parallel_mini_dbs=getattr(args, 'max_parallel_mini_dbs', 1),
            mini_db_index_path=getattr(args, 'nt_index', None),
        )
        if deconv_results:
            deconv_rows = deconvolution_to_rows(deconv_results)
            deconv_path = analyses_outdir / f"{args.prefix}.deconvolution.tsv"
            deconv_fields = list(deconv_rows[0].keys()) if deconv_rows else []
            write_tsv(deconv_path, deconv_rows, deconv_fields)
            _written_files.append(str(deconv_path))
            if not live_display_active:
                print(f"[Fillet] Wrote: {deconv_path} ({len(deconv_results)} clade(s))")

    # RELIC C/A display scores (v4): fill the display_* fields AFTER all gating, so
    # nothing downstream of a gate ever reads them. Display only.
    try:
        from .authenticity_spokes import (
            annotate_display_scores as _annotate_display, contexts_for_summaries as _ca_ctxs,
            negative_samples_from_roles as _neg_from_roles,
        )
        _ca_alignment = (
            getattr(args, "__last_whole_read__", None)
            if getattr(args, "__last_whole_read__", None) is not None
            else getattr(args, "last_whole_read", None)
        )
        _ca_ctx_map = _ca_ctxs(
            summaries, alignment_mode=_ca_alignment, udg_treatment=_udg_treatment_override,
            negative_samples=_neg_from_roles(sample_roles),
            gate_params=_gate_params_for_display(cfg), regional_provided=bool(regional),
        )
        from .evidence_tier import apply_config_to_contexts as _apply_cov_cfg
        _apply_cov_cfg(_ca_ctx_map, cfg)   # W91: C uses the run's Coverage-adjustment settings
        _annotate_display(summaries, _ca_ctx_map)
        # Evidence tier ([authenticity] tier_scheme; display + output selection only): re-applied
        # here with the run's real alignment mode (summarize_assignments used a best-effort one).
        from .evidence_tier import annotate_evidence_tiers as _annotate_tiers
        _annotate_tiers(summaries, config=cfg, negative_samples=_neg_from_roles(sample_roles),
                        ctx_by_sample=_ca_ctx_map, taxonomy=tax)
    except Exception as _ca_exc:  # display-only: never fail a run over it
        print(f"[Fillet] WARNING: RELIC C/A display scores / evidence tiers not computed: {_ca_exc}")

    if tracker is not None:
        tracker.start_step("Write reports")

    assignment_fields = list(assignments_to_rows(assignments[:1])[0].keys()) if assignments else list(ReadAssignment.__dataclass_fields__.keys())
    summary_fields = list(summaries_to_rows(summaries[:1])[0].keys()) if summaries else list(TaxonSummary.__dataclass_fields__.keys())
    assign_path = analyses_outdir / f"{args.prefix}.read_assignments.tsv"
    summary_path = analyses_outdir / f"{args.prefix}.taxon_summary.tsv"
    write_tsv(assign_path, assignments_to_rows(assignments), assignment_fields)
    write_tsv(summary_path, summaries_to_rows(summaries), summary_fields)
    if _filter_removal_log:
        filter_removals_path = analyses_outdir / f"{args.prefix}.filter_removals.tsv"
        write_tsv(
            filter_removals_path,
            [{"sample_id": sid, "taxid": tid, "filter_name": fname}
             for (sid, tid), fname in _filter_removal_log.items()],
            ["sample_id", "taxid", "filter_name"],
        )
    # Final-gated per-read classification: what a read's raw assigned_taxid
    # collapses to once summarize_assignments()'s taxon-level authenticity/
    # stacking filters have run -- i.e. what the GUI/taxon_summary actually
    # shows for that read, not the pre-filter algorithm output. Additive:
    # read_assignments.tsv above keeps its existing raw semantics unchanged.
    if assignments:
        from .read_fate import final_classification_rows
        final_rows = final_classification_rows(assignments, _filter_removal_log, tax)
        # <prefix>.FINAL_read_classifications.tsv (ALL-CAPS FINAL_* header) plus,
        # for one release, the legacy-named copy with the old lower-case header.
        from .io import write_final_classification_files
        write_final_classification_files(
            analyses_outdir, args.prefix, final_rows,
            legacy_copy=not getattr(args, "no_legacy_final_classifications", False),
        )
    if _plausibility_audit_log:
        plausibility_audit_path = analyses_outdir / f"{args.prefix}.plausibility_audit.tsv"
        write_tsv(
            plausibility_audit_path,
            _plausibility_audit_log,
            ["sample_id", "taxid", "name", "plausibility_category", "weight",
             "composite_before", "composite_after", "suppressed"],
        )
    # Researcher review sheet for ambiguous plausibility treatment (annotation only; also an
    # input for --plausible-taxa). Secondary output: never abort a classified sample.
    if regional and summaries:
        try:
            from .plausibility_review import (
                build_review_rows, site_age_years, write_review_sheet,
            )
            _review_rows = build_review_rows(
                summaries, regional, tax, site_age_years(args.regional_taxa),
                min_tier=((cfg or {}).get("summary") or {}).get("eco_support_min_tier"))
            for _p in write_review_sheet(
                    analyses_outdir / f"{args.prefix}.plausibility_review.tsv", _review_rows):
                _written_files.append(str(_p))
        except Exception as exc:  # pragma: no cover - defensive
            print(f"[Fillet] Warning: could not write the plausibility review sheet: {exc}",
                  file=sys.stderr)
    # The interop exports are secondary outputs: a file-system problem with
    # them (no space, no lock support, permissions) is reported but must not
    # throw away a fully classified sample before its .fillet is written.
    try:
        if analyses_outdir.resolve() != outdir.resolve():
            # Pipeline run: outdir is a run/batch folder shared by many samples
            # (possibly classified concurrently), so this sample's exports go in
            # its own Analyses/<sample>/ folder and the top-level run-wide files
            # are rebuilt from those folders under a lock -- or once at the end
            # of the batch, when the caller defers it.
            from .report import rebuild_combined_exports, write_sample_exports
            write_sample_exports(analyses_outdir, sample_ids, summaries, assignments, tax, lock_dir=outdir,
                                 filter_removal_log=_filter_removal_log or {}, prefix=args.prefix)
            if not getattr(args, "defer_combined_exports", False):
                rebuild_combined_exports(outdir, analyses_outdir.parent)
        else:
            write_metamerge_tables(outdir, summaries, sample_ids=sample_ids)
            write_megan_wide(outdir, summaries, sample_ids=sample_ids)
            write_holi_compat(outdir, summaries, taxonomy=tax, sample_ids=sample_ids)
            write_read2tax(outdir, assignments, sample_ids=sample_ids,
                           filter_removal_log=_filter_removal_log or {}, taxonomy=tax)
            write_krona_like(outdir, assignments, tax, sample_ids=sample_ids,
                             filter_removal_log=_filter_removal_log or {})
    except OSError as exc:
        print(
            f"[Fillet] Warning: could not write the MetaMerge/MEGAN/read2tax export files "
            f"({exc.filename or outdir}): {exc}. Classification results and the .fillet "
            f"database are unaffected; re-run to regenerate the exports.",
            file=sys.stderr,
        )

    # --simulation: grade this run's own calls against ART/gargammel ground truth
    # (opt-in, off by default -- see 'fillet score-simulation' for the standalone
    # post-hoc form of the same scoring). sim_rows_for_db feeds write_viewer_sqlite()
    # below (Phase D persistence) so results are queryable by the GUI without
    # re-parsing the sidecar TSVs -- None when scoring didn't run at all. Runs
    # BEFORE the supplementary-report block below so its per-taxon rows are
    # available in time to fold into that report's own optional simulation
    # section/sheet (Phase B follow-up, deferred at the time it shipped).
    sim_rows_for_db = None
    if getattr(args, "simulation", False):
        sim_rows_for_db = _run_inline_simulation_scoring(
            args, assignments, tax, analyses_outdir, filter_removal_log=_filter_removal_log,
        )

    # Publication-ready per-taxon supplementary table (default on; see cmd_supplementary_report
    # for the standalone command that regenerates this from an existing .fillet file).
    if not getattr(args, "no_supplementary_report", False):
        from .supplementary_report import (
            aggregate_read_stats_by_taxon, build_supplementary_rows, write_supplementary_report,
        )
        read_stats = aggregate_read_stats_by_taxon(assignments)
        supp_rows = build_supplementary_rows(summaries, read_stats)
        _sim_taxon_rows_for_report = sim_rows_for_db[1] if sim_rows_for_db else None
        if supp_rows:
            supp_written = write_supplementary_report(
                supp_rows, analyses_outdir / args.prefix,
                simulation_rows=_sim_taxon_rows_for_report,
            )
            for _fmt, _path in supp_written.items():
                _written_files.append(str(_path))
                if not live_display_active:
                    print(f"[Fillet] Wrote: {_path} ({_fmt})")

    # Auto-generated mapDamage-style smile+FLD plots for the top authenticated taxa
    # (default on; see docs/PAPER_DRAFT.md-style A51 mapDamage_DamageFLD_Plots.R for
    # the visual design this reproduces natively from Fillet's own alignment evidence).
    if not getattr(args, "no_damage_plots", False):
        from .damage_plots import generate_damage_plots
        from .authenticity_spokes import negative_samples_from_roles
        dmg_written = generate_damage_plots(
            assignments, summaries, analyses_outdir,
            prefix=args.prefix,
            top_n=getattr(args, "damage_plots_top_n", 20),
            max_tier=getattr(args, "damage_plots_max_tier", 3),
            # PNG pages duplicate the multi-page PDF: opt-in (--damage-plot-pages).
            write_png=_env_flag("FILLET_DAMAGE_PLOT_PAGES") or bool(getattr(args, "damage_plot_pages", False)),
            taxonomy=tax,
            export_theme=getattr(args, "export_theme", "light") or "light",
            ref_mode=getattr(args, "ref_mode", "organelles-prokaryotes"),
            # Run context for the spoke panel (display only): alignment mode,
            # UDG treatment, and whether the run contains any blank control.
            alignment_mode=(
                getattr(args, "__last_whole_read__", None)
                if getattr(args, "__last_whole_read__", None) is not None
                else getattr(args, "last_whole_read", None)
            ),
            udg_treatment=_udg_treatment_override,
            has_negative_control=bool(negative_samples_from_roles(sample_roles)),
            # The gate thresholds actually in force (tooltip/legend only; not drawn on the face).
            gate_params=_gate_params_for_display(cfg),
            regional_provided=bool(regional),
        )
        for _fmt, _paths in dmg_written.items():
            for _path in _paths:
                _written_files.append(str(_path))
                if not live_display_active:
                    print(f"[Fillet] Wrote: {_path} ({_fmt})")

    if not args.no_viewer:
        payload = build_viewer_payload(tax, assignments, summaries, max_reads=args.max_viewer_reads)
        # The standalone .viewer.html embeds the payload; the separate .viewer.json
        # (~120 MB duplicate, read by nothing in Fillet) is opt-in.
        if _env_flag("FILLET_VIEWER_JSON") or getattr(args, "viewer_json", False):
            write_viewer_json(payload, analyses_outdir / f"{args.prefix}.viewer.json")
        write_viewer_html(payload, analyses_outdir / f"{args.prefix}.viewer.html")
    if getattr(args, "sqlite_viewer", True):
        sqlite_path = outdir / f"{args.prefix}.fillet"
        _dark_tsv = outdir / "dark_taxids.tsv"
        # W77: the classifier's per-sample antiquity decision (output only; {} if the classifier has none)
        try:
            _antiquity_for_db = {sid: r for sid, r in getattr(clf, "antiquity_decisions", lambda: {})().items()
                                 if sid in set(sample_ids)} or None
            _neg_ids_aq = set(_neg_ids_for_antiquity(sample_roles))
            for _sid_aq, _r in (_antiquity_for_db or {}).items():
                _r["damage_mode_source"] = (
                    "per-sample" if getattr(args, "__damage_mode_source__", None) == "per-sample" else "run-wide")
                _r["is_control"] = _sid_aq in _neg_ids_aq     # W79: warning only
        except Exception:  # pragma: no cover
            _antiquity_for_db = None
        _sim_read_rows, _sim_taxon_rows, _sim_metadata = (
            sim_rows_for_db if sim_rows_for_db else (None, None, None)
        )
        _nt_db_manifest = None
        _kraken_db_manifest = None
        try:
            from .manifest import load_manifest
            _blast_db_dir_arg = getattr(args, "blast_db_dir", None)
            if _blast_db_dir_arg:
                _nt_db_manifest = load_manifest(_blast_db_dir_arg)
            _kraken_db_arg = getattr(args, "kraken_db", None)
            if _kraken_db_arg:
                _kraken_db_manifest = load_manifest(_kraken_db_arg)
        except Exception:
            # Provenance is a nice-to-have, never a reason to fail a real
            # classification run -- same posture as manifest.py's own
            # load_manifest(), belt-and-braces here at the call site too.
            pass
        from .gui_cache import export_cache_names as _export_cache_names
        _gc_names = _export_cache_names((cfg.get("export", {}) or {}) if isinstance(cfg, dict) else {})
        write_viewer_sqlite(sqlite_path, tax, assignments, summaries,
                            nodes_dmp_path=getattr(args, "nodes", None),
                            deconvolution_rows=deconv_rows or None,
                            dark_taxids_tsv=_dark_tsv if _dark_tsv.exists() else None,
                            simulation_sample_id=args.prefix,
                            simulation_read_rows=_sim_read_rows,
                            simulation_taxon_rows=_sim_taxon_rows,
                            simulation_metadata=_sim_metadata,
                            nt_db_manifest=_nt_db_manifest,
                            kraken_db_manifest=_kraken_db_manifest,
                            antiquity_decisions=_antiquity_for_db,
                            gui_cache_assembly="assembly" in _gc_names,
                            gui_cache_topn="topn" in _gc_names,
                            gui_cache_damage="damage" in _gc_names,
                            gui_cache_coverage="coverage" in _gc_names)
        # 1.1.1: the GUI cache is built by default as the last step of producing the viewer file. The writer
        # builds it in-transaction; if any part failed (it only warns), retry from the finished file. Never fails
        # the run. `[export] gui_cache = false` (or the per-cache keys) opts out.
        if _gc_names:
            from .gui_cache import ensure_gui_cache
            ensure_gui_cache(sqlite_path, _gc_names)
        if _plausibility_audit_log:
            write_plausibility_audit(sqlite_path, _plausibility_audit_log)
        # W62: authenticity overview PDF (all taxa, by kingdom; editable vector, white page). Output only and strictly
        # after the .fillet is final: it reads the file exactly as the GUI does and never touches a classification
        # result. [export] auth_overview_pdf = false switches it off; a failure never fails the run.
        _exp_cfg = (cfg.get("export", {}) or {}) if isinstance(cfg, dict) else {}
        if bool(_exp_cfg.get("auth_overview_pdf", True)) and not getattr(args, "no_damage_plots", False):
            try:
                from .auth_plots import auth_overview_from_fillet
                _ao_pdf = auth_overview_from_fillet(
                    str(sqlite_path), str(analyses_outdir / f"{args.prefix}_auth_overview.pdf"),
                    theme=getattr(args, "export_theme", "light") or "light", title=str(args.prefix))
                if _ao_pdf:
                    _written_files.append(_ao_pdf)
                    if not live_display_active:
                        print(f"[Fillet] Wrote: {_ao_pdf} (authenticity overview PDF)")
            except Exception as _ao_exc:      # pragma: no cover - never fail a classification run over a figure
                print(f"[Fillet] Note: authenticity overview PDF skipped ({_ao_exc})", file=sys.stderr)
        # W65: pre-fetch the GenBank annotations of the references shown (gene tracks ready for the viewer), strictly
        # AFTER the .fillet is final; writes only the <file>.guicache sidecar + the annotation cache directory and never
        # changes a classification result. [annotations] prefetch = auto|true|false; a failure never fails the run.
        try:
            from . import annotations_fetch as _af
            _ast = _af.settings_from_config(cfg)
            if _af.hook_enabled(_ast):
                _ares = _af.prefetch_for_fillet(str(sqlite_path), _ast, probe=(_ast.prefetch == "auto"))
                print(f"[Fillet] {_ares['line']}")
        except Exception as _af_exc:        # pragma: no cover - never fail a classification run over annotations
            print(f"[Fillet] Note: annotation prefetch skipped ({_af_exc})", file=sys.stderr)

    _written_files.append(str(assign_path))
    _written_files.append(str(summary_path))
    if not args.no_viewer:
        _written_files.append(str(analyses_outdir / (args.prefix + '.viewer.html')))
    if getattr(args, "sqlite_viewer", True):
        _written_files.append(str(outdir / (args.prefix + '.fillet')))

    if live_display_active:
        # Condensed to one line -- fillet batch's own print_batch_summary()
        # already lists the per-library .fillet DB (with size) plus the
        # comparison DB / stats TSV / run log paths under its own "Output
        # files" section once, at the end of the whole batch; repeating every
        # individual path here for every library was pure duplication.
        print(f"[Fillet] Wrote {len(_written_files)} output file(s) to {outdir}")
    else:
        for _wf in _written_files:
            print(f"[Fillet] Wrote: {_wf}")
        if getattr(args, "sqlite_viewer", True):
            print(f"[Fillet] Serve large viewer with: fillet serve-viewer --db {outdir / (args.prefix + '.fillet')} --port 8765")
    if tracker is not None:
        finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
    if getattr(args, "__sim_strict_failure__", None):
        # --simulation-strict at scoring time: outputs (incl. the .fillet) are all
        # written above; only the exit status reports the unresolved truth.
        return 1
    return 0


def _read_tsv(path: str) -> List[Dict[str, str]]:
    import csv
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _coerce_tsv_value(raw: object, hint: object) -> object:
    """Coerce one raw TSV string to the type declared by *hint* (a resolved
    typing hint from get_type_hints(), e.g. bool/int/float/str/Optional[int]).

    Used by _coerce_row_for_dataclass() below -- see its docstring for why
    this is type-driven rather than a hand-maintained allowlist of which
    fields to coerce.
    """
    origin = get_origin(hint)
    if origin is not None:  # Optional[X] == Union[X, None]
        args = [a for a in get_args(hint) if a is not type(None)]
        if raw in ("", None, "None") and type(None) in get_args(hint):
            return None
        return _coerce_tsv_value(raw, args[0]) if args else raw
    if hint is bool:
        if isinstance(raw, bool):
            return raw
        return str(raw).strip().lower() in {"true", "1", "yes"}
    if hint is int:
        return int(float(raw)) if raw not in ("", None) else 0
    if hint is float:
        return float(raw) if raw not in ("", None) else 0.0
    return raw if raw is not None else ""  # str (or anything else): pass through


def _coerce_row_for_dataclass(cls: type, r: Dict[str, str]) -> Dict[str, object]:
    """Coerce every field in TSV row *r* to the real type *cls* (a
    @dataclass) declares for it.

    2026-10 audit finding: the previous implementation coerced only a
    hand-picked allowlist of fields, leaving every OTHER field -- including
    every bool field -- as a raw TSV string. Python's bool("False") == True,
    so every implausibility/suspicion flag `fillet view`/`fillet deconvolve`
    displayed read as True regardless of its real value, and numeric
    comparisons/sorts on the 50+ un-coerced float/int fields crashed or
    silently compared lexicographically ("10" < "9" as strings). Driving
    coercion from the dataclass's own declared types instead means this
    cannot drift out of sync again if fields are added/renamed.

    A column absent from *r* (a TSV written before that field existed) is
    left out so the dataclass's own default applies -- coercing it from ""
    would turn e.g. a 1.0-default weight into 0.0. Fields with no default
    still get the "" coercion, since the constructor needs a value.
    """
    out: Dict[str, object] = {}
    for name, hint, has_default in _dataclass_coercion_spec(cls):
        if name in r:
            out[name] = _coerce_tsv_value(r[name], hint)
        elif not has_default:
            out[name] = _coerce_tsv_value("", hint)
    return out


@functools.lru_cache(maxsize=None)
def _dataclass_coercion_spec(cls: type) -> Tuple[Tuple[str, object, bool], ...]:
    """(name, resolved type hint, has_default) per init field of *cls*.
    Cached because get_type_hints() re-evaluates every annotation string on
    each call, which dominated row coercion time for large TSVs."""
    import dataclasses

    hints = get_type_hints(cls)
    return tuple(
        (
            f.name,
            hints[f.name],
            f.default is not dataclasses.MISSING or f.default_factory is not dataclasses.MISSING,
        )
        for f in dataclasses.fields(cls)
        if f.init
    )


def _coerce_assignment_row(r: Dict[str, str]) -> ReadAssignment:
    return ReadAssignment(**_coerce_row_for_dataclass(ReadAssignment, r))


def _coerce_summary_row(r: Dict[str, str]) -> TaxonSummary:
    return TaxonSummary(**_coerce_row_for_dataclass(TaxonSummary, r))


def cmd_view(args: argparse.Namespace) -> int:
    tax = _load_tax(args)
    assignments = [_coerce_assignment_row(r) for r in _read_tsv(args.assignments)]
    summaries = [_coerce_summary_row(r) for r in _read_tsv(args.summary)]
    payload = build_viewer_payload(tax, assignments, summaries, max_reads=args.max_viewer_reads)
    write_viewer_html(payload, args.out_html)
    if getattr(args, "out_sqlite", None):
        write_viewer_sqlite(args.out_sqlite, tax, assignments, summaries)
        print(f"[Fillet] Wrote: {args.out_sqlite}")
    print(f"[Fillet] Wrote: {args.out_html}")
    return 0


def cmd_init(args: argparse.Namespace) -> int:
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    from importlib import resources
    cfg_text = resources.files("fillet.data").joinpath("default_config.toml").read_text(encoding="utf-8")
    (out / "fillet_config.toml").write_text(cfg_text, encoding="utf-8")
    (out / "samplesheet.tsv").write_text(
        "sample_id\trole\tgroup\tnotes\n"
        "Sample_01\tsample\tLayer_A\tregular sediment sample\n"
        "Blank_01\tnegative\tcontrols\textraction or library blank\n"
        "Positive_01\tpositive\tcontrols\toptional positive control\n",
        encoding="utf-8",
    )
    (out / "regional_taxa.tsv").write_text(
        "taxid\tscientific_name\tstatus\thabitat\tweight\tnotes\n"
        "9903\tBos taurus\tintroduced_modern\tterrestrial\t0.80\tExample only\n"
        "9901\tBison bison\tpresent_past_or_regional\tterrestrial\t1.35\tExample only\n",
        encoding="utf-8",
    )
    print(f"[Fillet] Initialized skeleton in {out}")
    return 0


def cmd_run_align(args: argparse.Namespace) -> int:
    out = Path(args.out)
    workdir = Path(args.workdir) if getattr(args, 'workdir', None) else out.parent / 'fillet_align_work'
    run_chunked_alignment(
        aligner=args.aligner,
        query=args.query,
        output=out,
        workdir=workdir,
        blast_db=args.db,
        blast_task=getattr(args, 'task', 'blastn'),
        evalue=getattr(args, 'evalue', '1e-5'),
        max_target_seqs=args.max_target_seqs,
        max_hsps=args.max_hsps,
        threads=args.threads,
        chunk_size=args.chunk_size,
        resume=bool(args.resume),
        with_inspection_fields=bool(args.with_inspection_fields),
        last_db_prefix=args.last_db_prefix,
        last_train_file=args.last_train_file,
        last_threads=args.last_threads,
        last_m=getattr(args, 'last_m', None),
        last_whole_read=bool(getattr(args, 'last_whole_read', True)),
        last_output_format=getattr(args, 'last_output_format', 'tab'),
    )
    return 0


def cmd_run_blast(args: argparse.Namespace) -> int:
    # Back-compatible wrapper. If --with-inspection-fields was not supplied, v0.3 behavior is preserved;
    # workflow/run-align default to inspection fields because the viewer benefits greatly from qseq/sseq/stitle.
    out = Path(args.out)
    workdir = Path(args.workdir) if args.workdir else out.parent / 'fillet_blast_work'
    run_chunked_alignment(
        aligner='blast',
        query=args.query,
        output=out,
        workdir=workdir,
        blast_db=args.db,
        blast_task=args.task,
        evalue=args.evalue,
        max_target_seqs=args.max_target_seqs,
        max_hsps=args.max_hsps,
        threads=args.threads,
        chunk_size=args.chunk_size,
        resume=bool(args.resume),
        with_inspection_fields=bool(args.with_inspection_fields),
    )
    return 0


def _estimate_runtime(n_reads: int, threads: int, with_inspection: bool, db_path: str | None = None) -> str:
    """Return a human-readable BLAST + classify runtime estimate."""
    db_gb = 0.0
    if db_path:
        for ext in [".nal", ".nin", ".nsq", ""]:
            p = Path(str(db_path) + ext)
            if p.exists():
                db_gb += p.stat().st_size / 1e9
        if db_gb == 0:
            base = Path(db_path)
            for p in base.parent.glob(base.name + "*"):
                db_gb += p.stat().st_size / 1e9
    rate_per_thread = 30 if with_inspection else 60
    blast_lo = n_reads / max(1, rate_per_thread * 1.5 * threads)
    blast_hi = n_reads / max(1, rate_per_thread * 0.5 * threads)
    classify_est = n_reads / 500

    def _hms(s: float) -> str:
        if s < 120:
            return f"{int(s)}s"
        if s < 7200:
            return f"{int(s // 60)}m"
        h = int(s // 3600)
        m = int((s % 3600) // 60)
        return f"{h}h {m}m"

    db_note = f"  DB: ~{db_gb:.0f} GB" if db_gb > 0 else ""
    total_lo = blast_lo + classify_est
    total_hi = blast_hi + classify_est
    return (
        f"FASTA: {n_reads:,} reads  Threads: {threads}{db_note}\n"
        f"  BLAST: {_hms(blast_lo)} – {_hms(blast_hi)}"
        + (" (inspection mode — includes qseq/sseq)" if with_inspection else "") + "\n"
        f"  Classify: ~{_hms(classify_est)}\n"
        f"  TOTAL: ~{_hms(total_lo)} – {_hms(total_hi)}"
    )


def _display_workflow_settings(args: argparse.Namespace, cfg: dict, n_reads: int | None = None) -> None:
    """Print a MEGAN7-style settings summary to stdout before a workflow run."""
    W = 76  # total width including ║ borders
    lca = cfg.get("hit_filters", {})
    asgn = cfg.get("assignment", {})
    # ║  {content}  ║ — 3 chars on each side → inner = W - 6
    inner = W - 6

    def _line(label: str, val: str) -> str:
        avail = inner - len(label) - 1
        val_trunc = val if len(val) <= avail else val[:avail - 1] + "…"
        gap = inner - len(label) - len(val_trunc)
        return f"║  {label}{' ' * max(1, gap)}{val_trunc}  ║"

    def _note(text: str) -> str:
        text_trunc = text if len(text) <= inner else text[:inner - 1] + "…"
        gap = inner - len(text_trunc)
        return f"║  {text_trunc}{' ' * max(0, gap)}  ║"

    border_top = "╔" + "═" * (W - 2) + "╗"
    border_mid = "╠" + "═" * (W - 2) + "╣"
    border_bot = "╚" + "═" * (W - 2) + "╝"

    def _section(title: str) -> str:
        pad = inner - len(title)
        return f"║  {title}{'─' * max(1, pad)}  ║"

    lines = [
        border_top,
        _line("Fillet workflow", f"v{__import__('fillet').__version__}"),
        border_mid,
        _section("Input"),
        _line("Query FASTA", str(getattr(args, "query", ""))),
        _line("Sample ID", str(getattr(args, "sample_id", ""))),
        _line("Output directory", str(getattr(args, "outdir", ""))),
    ]
    if n_reads is not None:
        lines.append(_line("Reads in FASTA", f"{n_reads:,}"))
    lines += [
        border_mid,
        _section("BLAST"),
        _line("Aligner", str(getattr(args, "aligner", "blast"))),
        _line("Database", str(getattr(args, "db", "") or getattr(args, "last_db_prefix", ""))),
        _line("Threads", str(getattr(args, "threads", 16))),
        _line("Max target seqs", str(getattr(args, "max_target_seqs", 2000))),
        _line("E-value", str(getattr(args, "evalue", "1e-5"))),
        _line("Inspection fields", "yes (qseq/sseq — required for damage & alignment viewer)"),
        border_mid,
        _section("RELIC-LCA"),
        _line("Min bitscore", str(lca.get("min_bitscore", 40.0))),
        _line("Top bitscore fraction", str(lca.get("top_bitscore_fraction", 0.80))),
        _note("  └─ 0.80 keeps hits within 80% of best (MEGAN uses 0.95 → reference-bias FP)"),
        _line("Min alignment length", str(lca.get("min_aln_len", 24)) + " bp"),
        _line("Min % identity", str(lca.get("min_pident", 80.0))),
        _line("Min query coverage", str(lca.get("min_qcov", 0.0))),
        _line("EM iterations", str(getattr(args, "em_iterations", 1))),
        _line("Min node posterior", str(asgn.get("min_node_posterior", 0.65))),
        _line("Min posterior margin", str(asgn.get("min_posterior_margin", 0.10))),
        _line("Min posterior (family)", str(asgn.get("min_posterior_family", 0.66))),
        _line("Min posterior (genus)", str(asgn.get("min_posterior_genus", 0.72))),
        _line("Min posterior (species)", str(asgn.get("min_posterior_species", 0.78))),
    ]

    if n_reads is not None:
        with_inspection = True
        est = _estimate_runtime(
            n_reads,
            getattr(args, "threads", 16),
            with_inspection,
            getattr(args, "db", None) or getattr(args, "last_db_prefix", None),
        )
        lines += [border_mid, _section("Runtime estimate")]
        for row in est.splitlines():
            lines.append(_note(row.strip()))

    lines.append(border_bot)
    print("\n".join(lines), flush=True)


def cmd_build_db(args: argparse.Namespace) -> int:
    """Build a targeted single-volume LAST database for a set of taxids."""
    import sys
    import logging
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)

    from .builddb import build_subset_db

    # Collect seed taxids
    taxids: list = []
    if args.taxids:
        taxids.extend(args.taxids)
    if getattr(args, "taxid_file", None):
        from pathlib import Path as _P
        for line in _P(args.taxid_file).read_text().splitlines():
            line = line.strip()
            if line and not line.startswith("#"):
                taxids.append(line)
    if not taxids:
        print("Error: provide --taxids or --taxid-file.", file=sys.stderr)
        return 1

    print(
        f"[fillet build-db] Seed taxids: {len(taxids)}  |  "
        f"expand descendants: {not args.no_expand}  |  "
        f"threads: {args.threads}",
        file=sys.stderr,
    )
    print(f"[fillet build-db] BLAST DB dir: {args.blast_db_dir}", file=sys.stderr)
    print(f"[fillet build-db] Output prefix: {args.out_prefix}", file=sys.stderr)

    result = build_subset_db(
        taxids=taxids,
        nodes_path=args.nodes,
        blast_db_dir=args.blast_db_dir,
        output_prefix=args.out_prefix,
        expand_descendants=not args.no_expand,
        threads=args.threads,
        verbose=args.verbose,
    )
    print(
        f"[fillet build-db] Done.  "
        f"taxids: {result['n_taxids']:,}  |  "
        f"sequences: {result['n_sequences']:,}  |  "
        f"LAST DB: {result['output_prefix']}",
        file=sys.stderr,
    )
    _register_built_databases([("last", str(result["output_prefix"]))])
    return 0


def _parse_iso_ts(s: str) -> Optional[float]:
    """Parse ISO 8601 timestamp to epoch seconds, or None."""
    if not s:
        return None
    try:
        from datetime import datetime
        return datetime.fromisoformat(s).timestamp()
    except Exception:
        return None


def _fmt_elapsed(started: str, ended: str) -> str:
    """Return human-readable elapsed time between two ISO timestamps."""
    t0 = _parse_iso_ts(started)
    t1 = _parse_iso_ts(ended)
    if t0 is None or t1 is None:
        return ""
    secs = max(0, t1 - t0)
    h, rem = divmod(int(secs), 3600)
    m, s = divmod(rem, 60)
    if h:
        return f"{h}h{m:02d}m"
    return f"{m}m{s:02d}s"


def cmd_batch_status(args: argparse.Namespace) -> int:
    """Show batch progress summary without re-running."""
    import json as _json
    outdir = Path(args.outdir)
    progress_file = outdir / "batch_progress.json"
    stats_file = outdir / "batch_stats.tsv"

    if not progress_file.exists():
        print(f"No batch_progress.json found in {outdir}", file=sys.stderr)
        return 1

    state = _json.loads(progress_file.read_text(encoding="utf-8"))
    counts: Dict[str, int] = {"pending": 0, "running": 0, "complete": 0, "failed": 0, "screened": 0}
    rows = []
    for lib_id, info in state.items():
        status = info.get("status", "pending")
        counts[status] = counts.get(status, 0) + 1
        started = info.get("started_at", "")
        ended = info.get("completed_at") or info.get("failed_at", "")
        elapsed = _fmt_elapsed(started, ended)
        error = (info.get("error", "") or "")[:60]
        sqlite = info.get("sqlite", "")
        if sqlite:
            sqlite = Path(sqlite).name  # show filename only
        rows.append((lib_id, status, started[:16], ended[:16], elapsed, error, sqlite))

    total = len(rows)
    n_complete = counts.get("complete", 0)
    n_failed = counts.get("failed", 0)
    n_running = counts.get("running", 0)
    n_pending = counts.get("pending", 0)

    print(f"\n  Batch: {outdir}")
    print(f"  Total: {total}  |  Complete: {n_complete}  |  Failed: {n_failed}"
          f"  |  Running: {n_running}  |  Pending: {n_pending}")
    print()

    w = max((len(r[0]) for r in rows), default=20)
    marks = {"complete": "✓", "failed": "✗", "running": "→", "pending": "·", "screened": "~"}
    print(f"  {'':1}  {'Library':<{w}}  {'Status':<10}  {'Started':<16}  {'Ended':<16}  {'Elapsed':>8}  Detail")
    print("  " + "─" * (w + 70))
    for lib_id, status, started, ended, elapsed, error, sqlite in sorted(rows, key=lambda r: r[0]):
        mark = marks.get(status, " ")
        detail = error if error else sqlite
        print(f"  {mark}  {lib_id:<{w}}  {status:<10}  {started:<16}  {ended:<16}  {elapsed:>8}  {detail}")

    print()

    # Show paths to error logs for failed samples
    failed_libs = [(lib_id, state[lib_id]) for lib_id, *_ in rows if state[lib_id].get("status") == "failed"]
    if failed_libs:
        print("  Failed samples — error logs:")
        for lib_id, info in failed_libs:
            sample_dir = info.get("outdir", "")
            if sample_dir:
                err_log = Path(sample_dir) / "error.log"
                print(f"    {lib_id}: {err_log}")
        print()

    if stats_file.exists():
        print(f"  Stats spreadsheet: {stats_file}")
    runtime_file = outdir / "pipeline_runtime.json"
    if runtime_file.exists():
        rt = _json.loads(runtime_file.read_text(encoding="utf-8"))
        total_s = rt.get("cumulative_elapsed") or rt.get("total_elapsed", 0)
        from .progress import hms
        print(f"  Total runtime: {hms(total_s)}")
    return 0


def cmd_batch(args: argparse.Namespace) -> int:
    """Run the full metagenomics pipeline on a sequencing batch."""
    # Handle --generate-template
    if getattr(args, "generate_template", None):
        from .batchmeta import write_metadata_template
        path = args.generate_template
        write_metadata_template(path)
        print(f"  Template written to: {path}")
        print("  Fill in your library details, then run:")
        print(f"    fillet batch --metadata {path} --outdir /results/mybatch ...")
        return 0

    # Argument guards (required options, plausibility inputs, shared-DB-only flags under
    # --no-shared-db, the --threads-per-sample warning) live in preflight_guards so the launch
    # wizard runs the same checks. The first error is the one that has always been reported.
    from .preflight_guards import batch_guard_errors
    _guard_errors, _guard_warnings = batch_guard_errors(args)
    if _guard_errors:
        print(f"Error: {_guard_errors[0]}", file=sys.stderr)
        return 1
    for _guard_warning in _guard_warnings:
        print(f"Warning: {_guard_warning}", file=sys.stderr)
    if _simulation_preflight(args):
        return 1

    if not getattr(args, "yes", False):
        from .batchmeta import load_batch_metadata
        try:
            samples = load_batch_metadata(args.metadata)
            n = len(samples)
        except Exception:
            n = "?"
        print()
        print("  Fillet Batch Metagenomics Pipeline")
        print("  " + "─" * 60)
        print(f"  Metadata:   {args.metadata}")
        print(f"  Libraries:  {n}")
        print(f"  Output:     {args.outdir}")
        print(f"  Screener:   {args.screener}  (DB: {getattr(args, 'kraken_db', None) or 'N/A'})")
        print(f"  BLAST dir:  {getattr(args, 'blast_db_dir', None) or 'N/A'}")
        print(f"  Threads:    {args.threads}")
        print(f"  Resume:     {args.resume}")
        print()
        try:
            ans = input("  Proceed? [Y/n]: ").strip().lower()
        except EOFError:
            ans = "y"
        if ans and ans not in ("y", "yes"):
            print("  Aborted.")
            return 1

    from .batch import run_batch_pipeline
    _readme_start(args.outdir, args)  # crash-safe: a killed run still has 00_README.txt
    batch_result = run_batch_pipeline(
        metadata_path=args.metadata,
        outdir=args.outdir,
        # Unlike the sibling metagenome/batch-metagenome commands (which both
        # forward this), cmd_batch never passed its own -y/--yes through to
        # the pipeline -- so a non-interactive "fillet batch -y" run (e.g.
        # inside a screen session, this project's own standing convention)
        # could still block indefinitely at an un-timed interactive
        # per-library memory-preflight prompt deeper in the pipeline.
        yes=getattr(args, "yes", False),
        lca_overrides={
            **{key: getattr(args, key, None) for _f, _s, key, _c in QUICK_LCA_FLAGS},
            "suppress_unclassified_nodes": getattr(args, "suppress_unclassified_nodes", False),
            "cross_clade_graduated_off": getattr(args, "cross_clade_graduated_off", False),
            "t1_guard_off": getattr(args, "t1_guard_off", False),
        },
        kraken_db=getattr(args, "kraken_db", None),
        screener=args.screener,
        min_kraken_reads=args.min_kraken_reads,
        min_kraken_unique_kmers=args.min_kraken_unique_kmers,
        max_kraken_dup_rate=getattr(args, "max_kraken_dup_rate", None),
        nodes_path=args.nodes,
        blast_db_dir=getattr(args, "blast_db_dir", None),
        last_db_prefix_base=getattr(args, "last_db_prefix_base", None),
        skip_build_if_exists=bool(getattr(args, "skip_build_db", False)) or bool(getattr(args, "resume", False)),
        skip_db_healthcheck=bool(getattr(args, "skip_db_healthcheck", False)),
        custom_ref_fastas=getattr(args, "custom_ref_fasta", None) or [],
        max_seed_rank=getattr(args, "max_seed_rank", "family"),
        anchor_pull=bool(getattr(args, "anchor_pull", False)),
        anchor_pull_max_per_seed=getattr(args, "anchor_pull_max_per_seed", 8),
        anchor_pull_max_descendants=getattr(args, "anchor_pull_max_descendants", 100_000),
        max_seqs_per_taxon=getattr(args, "max_seqs_per_taxon", None) or None,
        min_ref_length=getattr(args, "min_ref_length", 300),
        curate_refs=not getattr(args, "no_curate_refs", False),
        max_ref_n_fraction=getattr(args, "max_ref_n_fraction", 0.5),
        ref_scope=getattr(args, "ref_scope", "all"),
        nt_index_path=getattr(args, "nt_index", None),
        custom_ref_taxid_map=getattr(args, "custom_ref_taxid_map", None),
        dedup_similarity=getattr(args, "dedup_similarity", 0.90),
        chunked_db=getattr(args, "chunked_db", True),
        chunked_db_rank=getattr(args, "chunked_db_rank", None),
        parallel_chunks=getattr(args, "parallel_chunks", 1),
        chunk_timeout_sec=getattr(args, "chunk_timeout_sec", 1800),
        keep_chunk_mafs=getattr(args, "keep_chunk_mafs", True),
        last_train_file=getattr(args, "last_train_file", None),
        last_min_score=getattr(args, "last_min_score", None),
        last_m=getattr(args, "last_m", None),
        last_whole_read=bool(getattr(args, "last_whole_read", True)),
        evalue=args.evalue,
        max_target_seqs=args.max_target_seqs,
        chunk_size=args.chunk_size,
        threads=args.threads,
        taxonomy_tsv=getattr(args, "taxonomy_tsv", None),
        names_path=getattr(args, "names", None),
        root_taxid=getattr(args, "root_taxid", "1"),
        sample_sheet=getattr(args, "sample_sheet", None),
        regional_taxa=getattr(args, "regional_taxa", None),
        per_sample_plausibility=getattr(args, "per_sample_plausibility", True),
        eco_cache_dir=getattr(args, "eco_cache_dir", None),
        never_implausible=getattr(args, "never_implausible", True),
        never_implausible_path=getattr(args, "never_implausible_path", None),
        evidence_settings=_batch_evidence_settings(args),
        config=getattr(args, "config", None),
        ref_mode=getattr(args, "ref_mode", "organelles-prokaryotes"),
        organelle_cap_override=getattr(args, "organelle_cap_override", None),
        organelle_diversity_n_override=getattr(args, "organelle_diversity_n_override", None),
        barcode_per_locus_cap_override=getattr(args, "barcode_per_locus_cap_override", None),
        refking_locus_fix=getattr(args, "refking_locus_fix", False),
        refking_locus_cap=getattr(args, "refking_locus_cap", None),
        mode=getattr(args, "mode", "auto"),
        em_iterations=getattr(args, "em_iterations", 1),
        no_deconvolve=getattr(args, "no_deconvolve", False),
        no_supplementary_report=getattr(args, "no_supplementary_report", False),
        simulation=getattr(args, "simulation", False),
        sim_nt_index=getattr(args, "sim_nt_index", None),
        sim_manifest=getattr(args, "sim_manifest", None),
        sim_min_resolution_fraction=getattr(args, "sim_min_resolution_fraction", 0.5),
        sim_metadata_file=getattr(args, "sim_metadata_file", None),
        sim_strict=getattr(args, "sim_strict", False),
        no_damage_plots=getattr(args, "no_damage_plots", False),
        damage_plots_top_n=getattr(args, "damage_plots_top_n", 20),
        damage_plots_max_tier=getattr(args, "damage_plots_max_tier", 3),
        use_mini_db=getattr(args, "mini_db", False),
        max_clade_seqs_per_taxon=getattr(args, "max_clade_seqs_per_taxon", 5000),
        max_clade_db_mb=getattr(args, "max_clade_db_mb", 50.0),
        mini_db_timeout_min=getattr(args, "mini_db_timeout_min", 30.0),
        max_parallel_mini_dbs=getattr(args, "max_parallel_mini_dbs", 1),
        max_viewer_reads=getattr(args, "max_viewer_reads", 5000),
        no_viewer=getattr(args, "no_viewer", False),
        sqlite_viewer=getattr(args, "sqlite_viewer", True),
        min_length=getattr(args, "min_length", 24),
        dedup=getattr(args, "dedup", True),
        adapter_check=getattr(args, "adapter_check", True),
        track_dropped_reads=getattr(args, "track_dropped_reads", False),
        read_ledger=getattr(args, "read_ledger", "compact"),
        read_ledger_format=getattr(args, "read_ledger_format", "csv.gz"),
        read_ledger_in_db=getattr(args, "read_ledger_in_db", False),
        preprocess_tool=getattr(args, "preprocess_tool", "auto"),
        resume=getattr(args, "resume", True),
        merge_at_end=getattr(args, "merge_at_end", True),
        pool_blanks=getattr(args, "pool_blanks", True),
        comparison_name=getattr(args, "comparison_name", None),
        stop_on_error=getattr(args, "stop_on_error", False),
        use_shared_db=getattr(args, "use_shared_db", True),
        release_kraken_cache=_runtime_cache_settings(args)[0],
        prewarm_last_db=_runtime_cache_settings(args)[1],
        fossil_table=getattr(args, "fossil_table", None),
        uniqueness_index=getattr(args, "uniqueness_index", None),
        no_uniweight=getattr(args, "no_uniweight", False),
        log_file=getattr(args, "log_file", None),
        benchmark=getattr(args, "benchmark", False),
        benchmark_output=getattr(args, "benchmark_output", None),
        verbose=True,
    )
    from .metagenome import write_output_readme
    try:
        write_output_readme(args.outdir)
    except OSError:
        pass  # purely descriptive index file -- never block a real run over it
    _readme_finish(args.outdir, args)
    # A failed replicate-group merge does not stop the batch, but the run as a
    # whole must not look successful to a script or scheduler.
    if (batch_result or {}).get("merged_group_errors"):
        return 1
    # --simulation-strict: unresolved ground truth at scoring time. All samples
    # ran to completion and wrote their outputs; the exit status carries it.
    if (batch_result or {}).get("simulation_strict_failures"):
        return 1
    return 0


def cmd_metagenome(args: argparse.Namespace) -> int:
    """Stage-by-stage metagenomics pipeline with nice progress display."""
    from .batch import run_pipeline
    from .batchmeta import is_two_color_platform

    # Argument guards (sample id, exactly one input, flags that only work on the shared-DB
    # build path) live in preflight_guards so the launch wizard runs the same checks. The first
    # error is the one that has always been reported.
    from .preflight_guards import metagenome_guard_errors
    _guard_errors, _guard_warnings = metagenome_guard_errors(args)
    if _guard_errors:
        print(f"Error: {_guard_errors[0]}", file=sys.stderr)
        return 1
    for _guard_warning in _guard_warnings:
        print(f"Warning: {_guard_warning}", file=sys.stderr)
    if _simulation_preflight(args):
        return 1

    has_fastq = bool(getattr(args, "fastq_r1", None))
    has_bam = bool(getattr(args, "bam", None))

    # Resolve poly-G trim: explicit flag OR auto-detected from platform
    poly_g = getattr(args, "poly_g_trim", False)
    platform = getattr(args, "platform", None)
    if platform and not poly_g:
        poly_g = is_two_color_platform(platform)

    if not getattr(args, "yes", False):
        print()
        print("  Fillet metagenome pipeline")
        print("  " + "─" * 60)
        if has_bam:
            print(f"  Input BAM:  {args.bam}")
        elif has_fastq:
            print(f"  Input R1:   {args.fastq_r1}")
            if getattr(args, "fastq_r2", None):
                print(f"  Input R2:   {args.fastq_r2}")
        else:
            print(f"  Query:      {args.query}")
        print(f"  Sample:     {args.sample_id}")
        print(f"  Output:     {args.outdir}")
        if platform:
            poly_g_label = " (2-colour → poly-G trim ON)" if poly_g else ""
            print(f"  Platform:   {platform}{poly_g_label}")
        elif poly_g:
            print("  Poly-G trim: enabled")
        if getattr(args, "from_stage", None):
            print(f"  From stage: {args.from_stage}  (earlier stages skipped)")
            if getattr(args, "maf", None):
                print(f"  MAF:        {args.maf}")
        print(f"  Screener:   {args.screener}  (DB: {getattr(args, 'kraken_db', None) or 'N/A'})")
        print(f"  BLAST dir:  {getattr(args, 'blast_db_dir', None) or 'N/A'}")
        _train = getattr(args, 'last_train_file', None) or "(bundled nt_adna.train)"
        print(f"  LAST train: {_train}")
        print("  LAST align: " + ("whole-read (lastal -T 1)" if getattr(args, "last_whole_read", True)
                                  else "local (lastal -T 0)"))
        print(f"  Threads:    {args.threads}")
        print()
        try:
            ans = input("  Proceed? [Y/n]: ").strip().lower()
        except EOFError:
            ans = "y"
        if ans and ans not in ("y", "yes"):
            print("  Aborted.")
            return 1

    verbose = getattr(args, "verbose", True)

    # A single ad-hoc sample, routed through the same shared pipeline engine
    # `fillet batch`/`fillet batch-metagenome` use -- gives standalone `fillet
    # metagenome` the wave-footer TUI and full --benchmark sub-step tracking
    # for free. use_shared_db=False selects the per-library code path (no
    # group-DB concept makes sense for a single sample); batch_bookkeeping=
    # False suppresses batch_progress.json/batch_stats.* (this isn't a batch).
    sample = {
        "library_id": args.sample_id,
        "r1_path": getattr(args, "fastq_r1", None),
        "r2_path": getattr(args, "fastq_r2", None),
        "bam_path": getattr(args, "bam", None),
        "query": getattr(args, "query", None),
        "taxid_file": getattr(args, "taxid_file", None),
        "from_stage": getattr(args, "from_stage", None),
        "maf_path": getattr(args, "maf", None),
        "last_db_prefix": getattr(args, "last_db_prefix", None),
        "two_color_chemistry": poly_g,
    }

    _readme_start(args.outdir, args)  # crash-safe: a killed run still has 00_README.txt
    _pipeline_result = run_pipeline(
        [sample],
        outdir=args.outdir,
        use_shared_db=False,
        release_kraken_cache=_runtime_cache_settings(args)[0],
        prewarm_last_db=_runtime_cache_settings(args)[1],
        batch_bookkeeping=False,
        # A real batch keeps going after one library fails (stop_on_error=
        # False is run_pipeline's default); a single ad-hoc sample has no
        # "other samples" to keep going for, so its failure must propagate
        # (non-zero exit, real traceback) exactly like standalone `fillet
        # metagenome` did before routing through this shared engine.
        stop_on_error=True,
        preprocess_tool=getattr(args, "preprocess_tool", "auto"),
        min_length=getattr(args, "min_length", 24),
        dedup=getattr(args, "dedup", True),
        adapter_check=getattr(args, "adapter_check", True),
        track_dropped_reads=getattr(args, "track_dropped_reads", False),
        read_ledger=getattr(args, "read_ledger", "compact"),
        read_ledger_format=getattr(args, "read_ledger_format", "csv.gz"),
        read_ledger_in_db=getattr(args, "read_ledger_in_db", False),
        kraken_db=getattr(args, "kraken_db", None),
        screener=args.screener,
        min_kraken_reads=args.min_kraken_reads,
        min_kraken_unique_kmers=args.min_kraken_unique_kmers,
        max_kraken_dup_rate=getattr(args, "max_kraken_dup_rate", None),
        nodes_path=args.nodes,
        blast_db_dir=getattr(args, "blast_db_dir", None),
        custom_ref_fastas=getattr(args, "custom_ref_fasta", None) or [],
        skip_build_if_exists=bool(getattr(args, "skip_build_db", False)),
        skip_db_healthcheck=bool(getattr(args, "skip_db_healthcheck", False)),
        max_seed_rank=getattr(args, "max_seed_rank", "family"),
        anchor_pull=bool(getattr(args, "anchor_pull", False)),
        anchor_pull_max_per_seed=getattr(args, "anchor_pull_max_per_seed", 8),
        anchor_pull_max_descendants=getattr(args, "anchor_pull_max_descendants", 100_000),
        last_train_file=getattr(args, "last_train_file", None),
        last_min_score=getattr(args, "last_min_score", None),
        last_m=getattr(args, "last_m", None),
        last_whole_read=bool(getattr(args, "last_whole_read", True)),
        evalue=args.evalue,
        max_target_seqs=args.max_target_seqs,
        max_hsps=getattr(args, "max_hsps", 1),
        chunk_size=args.chunk_size,
        resume=bool(args.resume),
        threads=args.threads,
        last_threads=getattr(args, "last_threads", None),
        taxonomy_tsv=getattr(args, "taxonomy_tsv", None),
        names_path=getattr(args, "names", None),
        root_taxid=getattr(args, "root_taxid", "1"),
        sample_sheet=getattr(args, "sample_sheet", None),
        regional_taxa=getattr(args, "regional_taxa", None),
        config=getattr(args, "config", None),
        em_iterations=getattr(args, "em_iterations", 1),
        dirichlet_alpha=getattr(args, "dirichlet_alpha", 0.0),
        damage_weight=getattr(args, "damage_weight", 0.0),
        no_deconvolve=getattr(args, "no_deconvolve", False),
        no_supplementary_report=getattr(args, "no_supplementary_report", False),
        simulation=getattr(args, "simulation", False),
        sim_nt_index=getattr(args, "sim_nt_index", None),
        sim_manifest=getattr(args, "sim_manifest", None),
        sim_min_resolution_fraction=getattr(args, "sim_min_resolution_fraction", 0.5),
        sim_metadata_file=getattr(args, "sim_metadata_file", None),
        sim_strict=getattr(args, "sim_strict", False),
        no_damage_plots=getattr(args, "no_damage_plots", False),
        damage_plots_top_n=getattr(args, "damage_plots_top_n", 20),
        damage_plots_max_tier=getattr(args, "damage_plots_max_tier", 3),
        use_mini_db=getattr(args, "mini_db", False),
        max_clade_seqs_per_taxon=getattr(args, "max_clade_seqs_per_taxon", 5000),
        max_clade_db_mb=getattr(args, "max_clade_db_mb", 50.0),
        mini_db_timeout_min=getattr(args, "mini_db_timeout_min", 30.0),
        max_parallel_mini_dbs=getattr(args, "max_parallel_mini_dbs", 1),
        curate_refs=not getattr(args, 'no_curate_refs', False),
        min_ref_length=getattr(args, 'min_ref_length', 300),
        max_ref_n_fraction=getattr(args, 'max_ref_n_fraction', 0.5),
        ref_scope=getattr(args, 'ref_scope', 'all'),
        ref_mode=getattr(args, 'ref_mode', 'organelles-prokaryotes'),
        organelle_cap_override=getattr(args, "organelle_cap_override", None),
        organelle_diversity_n_override=getattr(args, "organelle_diversity_n_override", None),
        barcode_per_locus_cap_override=getattr(args, "barcode_per_locus_cap_override", None),
        nt_index_path=getattr(args, 'nt_index', None),
        custom_ref_taxid_map=getattr(args, 'custom_ref_taxid_map', None),
        dedup_similarity=getattr(args, 'dedup_similarity', 0.90),
        max_seqs_per_taxon=getattr(args, "max_seqs_per_taxon", None) or None,
        chunked_db=getattr(args, "chunked_db", True),
        chunked_db_rank=getattr(args, "chunked_db_rank", None),
        parallel_chunks=getattr(args, "parallel_chunks", 1),
        chunk_timeout_sec=getattr(args, "chunk_timeout_sec", 1800),
        keep_chunk_mafs=getattr(args, "keep_chunk_mafs", True),
        yes=getattr(args, "yes", False),
        max_viewer_reads=getattr(args, "max_viewer_reads", 5000),
        no_viewer=getattr(args, "no_viewer", False),
        sqlite_viewer=getattr(args, "sqlite_viewer", True),
        verbose=verbose,
        lca_overrides={
            **{key: getattr(args, key, None) for _f, _s, key, _c in QUICK_LCA_FLAGS},
            "suppress_unclassified_nodes": getattr(args, "suppress_unclassified_nodes", False),
            "cross_clade_graduated_off": getattr(args, "cross_clade_graduated_off", False),
            "t1_guard_off": getattr(args, "t1_guard_off", False),
        },
        mode=getattr(args, "mode", "auto"),
        uniqueness_index=getattr(args, "uniqueness_index", None),
        no_uniweight=getattr(args, "no_uniweight", False),
        benchmark=getattr(args, "benchmark", False),
        benchmark_output=getattr(args, "benchmark_output", None),
    )
    from .metagenome import write_output_readme
    try:
        write_output_readme(args.outdir)
    except OSError:
        pass  # purely descriptive index file -- never block a real run over it
    _readme_finish(args.outdir, args)
    if (_pipeline_result or {}).get("simulation_strict_failures"):
        return 1  # --simulation-strict: unresolved truth at scoring time (outputs were written)
    return 0


def cmd_workflow(args: argparse.Namespace) -> int:
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix or args.sample_id

    # Count reads and show settings summary before doing anything expensive
    cfg = load_config(args.config)
    cfg = apply_mode_profile(cfg, getattr(args, "mode", "auto"))
    cfg = apply_config_overrides(cfg, args)
    n_reads: int | None = None
    try:
        from .align import count_fasta_records
        n_reads = count_fasta_records(args.query)
    except Exception:
        pass  # non-fatal; estimate skipped

    if not getattr(args, "yes", False):
        _display_workflow_settings(args, cfg, n_reads)
        try:
            ans = input("\nProceed with these settings? [Y/n]: ").strip().lower()
        except EOFError:
            ans = "y"
        if ans and ans not in ("y", "yes"):
            print("[Fillet] Aborted by user.")
            return 1

    last_fmt = getattr(args, 'last_output_format', 'tab')
    aligned_ext = '.maf' if (args.aligner == 'last' and last_fmt == 'maf') else '.outfmt6'
    aligned = outdir / f"{prefix}.{args.aligner}{aligned_ext}"
    workdir = outdir / f"{prefix}.align_work"
    run_chunked_alignment(
        aligner=args.aligner,
        query=args.query,
        output=aligned,
        workdir=workdir,
        blast_db=args.db,
        blast_task=args.task,
        evalue=args.evalue,
        max_target_seqs=args.max_target_seqs,
        max_hsps=args.max_hsps,
        threads=args.threads,
        chunk_size=args.chunk_size,
        resume=bool(args.resume),
        with_inspection_fields=True,
        last_db_prefix=args.last_db_prefix,
        last_train_file=args.last_train_file,
        last_threads=args.last_threads,
        last_m=getattr(args, 'last_m', None),
        last_whole_read=bool(getattr(args, 'last_whole_read', True)),
        last_output_format=last_fmt,
    )
    if args.aligner == 'last' and last_fmt == 'tab' and not args.acc2taxid:
        print('[Fillet workflow] WARNING: LAST blasttab usually lacks taxids. Provide --acc2taxid or few/no hits may classify.', file=sys.stderr)
    classify_args = argparse.Namespace(
        input=[str(aligned)],
        sample_id=[args.sample_id],
        columns=None,
        query_fasta=[args.query],
        acc2taxid=args.acc2taxid,
        nodes=args.nodes,
        names=args.names,
        taxonomy_tsv=args.taxonomy_tsv,
        root_taxid=args.root_taxid,
        sample_sheet=args.sample_sheet,
        regional_taxa=args.regional_taxa,
        config=args.config,
        outdir=str(outdir),
        prefix=prefix,
        max_viewer_reads=args.max_viewer_reads,
        no_viewer=args.no_viewer,
        sqlite_viewer=args.sqlite_viewer,
        verbose=True if args.verbose else False,
        em_iterations=getattr(args, "em_iterations", 1),
        uniqueness_index=getattr(args, "uniqueness_index", None),
        no_uniweight=getattr(args, "no_uniweight", False),
        # Mode profile, LCA toggles and DB locations must reach cmd_classify
        # exactly as they would via `fillet classify`; last_db_prefix/
        # blast_db_dir also drive UniqWeight and barcode/locus auto-discovery.
        mode=getattr(args, "mode", "auto"),
        suppress_unclassified_nodes=getattr(args, "suppress_unclassified_nodes", False),
        cross_clade_graduated_off=getattr(args, "cross_clade_graduated_off", False),
        t1_guard_off=getattr(args, "t1_guard_off", False),
        last_db_prefix=getattr(args, "last_db_prefix", None),
        blast_db_dir=getattr(args, "blast_db_dir", None),
    )
    # transfer quick LCA override attributes
    for _flag, _section, key, _caster in QUICK_LCA_FLAGS:
        setattr(classify_args, key, getattr(args, key, None))
    return cmd_classify(classify_args)


def _cmd_plot_evidence_heatmap(args: argparse.Namespace) -> int:
    """``fillet plot --type evidence-heatmap``: taxa x samples from .fillet files (see fillet.evidence_heatmap)."""
    from . import evidence_heatmap as eh

    try:
        tiers = eh.parse_tier_filter(getattr(args, "tier_filter", None))
        paths = eh.make_evidence_heatmap(
            args.input, args.out,
            top_n=args.top_n, rank=args.rank, min_reads=args.min_reads, tiers=tiers,
            metric=getattr(args, "cells", "direct") or "direct", taxa=args.taxa, samples=args.samples,
            title=args.title or "", width=args.width, height=args.height,
            dpi=max(args.dpi, 300) if args.dpi == 150 else args.dpi,
            include_controls=bool(getattr(args, "include_controls", False)))
    except (ValueError, FileNotFoundError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    print("Saved evidence-heatmap plot to " + ", ".join(paths[k] for k in ("pdf", "svg", "png", "tsv") if k in paths))
    return 0


def cmd_plot(args: argparse.Namespace) -> int:
    """Generate a publication-quality plot from taxon_summary.tsv files."""
    import matplotlib
    matplotlib.use("Agg")  # headless backend

    if args.plot_type == "evidence-heatmap":
        return _cmd_plot_evidence_heatmap(args)

    from .plot import (
        load_taxon_summary_tsv, bar_chart, stacked_bar_chart, bubble_plot,
        heatmap, stratigraphic_plot, stratigraphic_with_climate,
        stratigraphic_with_paleoclimate,
        damage_distribution, load_climate_series, save_figure,
    )

    rows = []
    for path in args.input:
        rows.extend(load_taxon_summary_tsv(path))

    if not rows:
        print("Error: no data loaded from input files.", file=sys.stderr)
        return 1

    figsize = (args.width or 12, args.height or 6)
    title = args.title or ""
    kwargs: Dict[str, Any] = dict(
        metric=args.metric,
        rank_filter=args.rank,
        min_reads=args.min_reads,
        top_n=args.top_n,
        taxa=args.taxa,
        samples=args.samples,
        title=title,
        figsize=figsize,
        normalize=args.normalize,
    )

    plot_type = args.plot_type
    if plot_type == "bar":
        fig = bar_chart(rows, **kwargs)
    elif plot_type == "stacked":
        fig = stacked_bar_chart(rows, **kwargs)
    elif plot_type == "bubble":
        del kwargs["normalize"]
        fig = bubble_plot(rows, **kwargs)
    elif plot_type == "heatmap":
        del kwargs["normalize"]
        fig = heatmap(rows, log_scale=args.log_scale, **kwargs)
    elif plot_type == "strat":
        fig = stratigraphic_plot(rows, **kwargs)
    elif plot_type == "strat-climate":
        show_lr04 = getattr(args, "show_lr04", False)
        show_gisp2_b = getattr(args, "show_gisp2_b", False)
        show_gisp2_d = getattr(args, "show_gisp2_d", False)
        show_mis = getattr(args, "show_mis", False)
        use_age = getattr(args, "use_age", False)
        dates_14c_path = getattr(args, "dates_14c", None)
        radiocarbon_dates = None
        if dates_14c_path:
            from .paleoclimate import load_14c_dates
            radiocarbon_dates = load_14c_dates(dates_14c_path)
        if show_lr04 or show_gisp2_b or show_gisp2_d or show_mis or radiocarbon_dates:
            # Bundled overlays. stratigraphic_with_paleoclimate() has no
            # parameter for a user-supplied climate series at all -- this
            # isn't just a CLI wiring gap, --climate-file and the bundled
            # overlay flags are genuinely mutually exclusive at the function
            # level. Warn rather than silently dropping a --climate-file the
            # user explicitly asked for.
            if getattr(args, "climate_file", None):
                print(
                    "[Fillet] WARNING: --climate-file is ignored when combined with "
                    "--show-lr04/--show-gisp2-b/--show-gisp2-d/--show-mis/--14c-dates "
                    "(the bundled-overlay plot has no support for a custom climate "
                    "series). Drop those flags to use --climate-file instead.",
                    file=sys.stderr,
                )
            del kwargs["normalize"]  # stratigraphic_with_paleoclimate handles it
            fig = stratigraphic_with_paleoclimate(
                rows,
                show_lr04=show_lr04,
                show_gisp2_b=show_gisp2_b,
                show_gisp2_d=show_gisp2_d,
                show_mis=show_mis,
                use_age=use_age,
                normalize=args.normalize,
                radiocarbon_dates=radiocarbon_dates,
                **kwargs,
            )
        else:
            # Legacy path: user-supplied CSV
            climate_rows = None
            if getattr(args, "climate_file", None):
                climate_rows = load_climate_series(args.climate_file)
            fig = stratigraphic_with_climate(rows, climate_rows,
                                             climate_label=getattr(args, "climate_label", "Climate proxy"),
                                             **kwargs)
    elif plot_type == "damage":
        fig = damage_distribution(rows, top_n=args.top_n, taxa=args.taxa,
                                  title=title or "Damage score distribution",
                                  figsize=figsize)
    else:
        print(f"Unknown plot type: {plot_type}", file=sys.stderr)
        return 1

    save_figure(fig, args.out, dpi=args.dpi, export_theme=getattr(args, "export_theme", "light"))
    print(f"Saved {args.plot_type} plot to {args.out}")
    return 0


def cmd_update_taxonomy(args: argparse.Namespace) -> int:
    """Download fresh NCBI taxdump and extract nodes.dmp / names.dmp.

    Thin CLI wrapper around :func:`fillet.dbfetch.download_taxonomy` -- see
    that function's docstring for detail. Note 'fillet download-nt' also runs
    this same download automatically as one of its own steps (skippable via
    --skip-taxonomy); reach for this standalone command when you want a
    taxonomy refresh independent of any particular NT download.
    """
    from .dbfetch import download_taxonomy

    result = download_taxonomy(
        args.outdir,
        no_date_subdir=args.no_date_subdir,
        keep_tarball=args.keep_tarball,
        verbose=True,
    )
    nodes, names = result["nodes_path"], result["names_path"]
    print(f"\n  Use with:  --nodes {nodes} --names {names}")
    _register_built_databases([("taxonomy", os.path.dirname(str(nodes)))])
    return 0


def cmd_batch_metagenome(args: argparse.Namespace) -> int:
    """Run batch metagenomics pipeline: shared DB per sample group."""
    import csv
    from .metagenome import run_batch_metagenome_pipeline

    if _simulation_preflight(args):
        return 1

    # Parse sample sheet TSV
    samples = []
    with open(args.samples, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            row = {k.strip().lower(): v.strip() for k, v in row.items()}
            if not row.get("sample_id"):
                continue
            s = {
                "sample_id": row["sample_id"],
                "outdir": row["outdir"],
                "group_id": row.get("group_id", "default") or "default",
                "query": row.get("query") or None,
                "fastq_r1": row.get("fastq_r1") or row.get("r1") or None,
                "fastq_r2": row.get("fastq_r2") or row.get("r2") or None,
            }
            # Collect any per-sample LCA override columns present in the TSV row
            lca_cols = {key for _f, _s, key, _c in QUICK_LCA_FLAGS}
            per_sample_lca = {k: v for k, v in row.items() if k in lca_cols and v}
            if per_sample_lca:
                s["_lca_overrides"] = per_sample_lca
            samples.append(s)

    if not samples:
        print("Error: no samples found in sample sheet", file=sys.stderr)
        return 1
    from .batchmeta import sample_id_errors
    _sid_errors = sample_id_errors([s.get("sample_id") for s in samples], "sample_id")
    if _sid_errors:
        for _err in _sid_errors:
            print(f"Error: {_err}", file=sys.stderr)
        return 1
    # W77: a per-sample damage_mode column (it is one of the per-sample LCA override columns) must be a real mode;
    # an unknown value would otherwise silently disable the damage-aware path for that sample.
    from .batchmeta import damage_mode_error
    _dm_errors = [e for e in (damage_mode_error((s.get("_lca_overrides") or {}).get("damage_mode"), s["sample_id"])
                              for s in samples) if e]
    if _dm_errors:
        for _err in _dm_errors:
            print(f"Error: {_err}", file=sys.stderr)
        return 1

    groups = {}
    for s in samples:
        groups.setdefault(s["group_id"], []).append(s["sample_id"])
    print(f"  Batch metagenome: {len(samples)} samples, {len(groups)} DB group(s)")
    for gid, sids in groups.items():
        print(f"    group '{gid}': {', '.join(sids)}")
    print()

    if not getattr(args, "yes", False):
        try:
            ans = input("  Proceed? [Y/n]: ").strip().lower()
        except EOFError:
            ans = "y"
        if ans and ans not in ("y", "yes"):
            print("  Aborted.")
            return 1

    global_lca_overrides = {
        **{key: getattr(args, key, None) for _f, _s, key, _c in QUICK_LCA_FLAGS},
        "suppress_unclassified_nodes": getattr(args, "suppress_unclassified_nodes", False),
        "cross_clade_graduated_off": getattr(args, "cross_clade_graduated_off", False),
        "t1_guard_off": getattr(args, "t1_guard_off", False),
    }
    for _od in {s["outdir"] for s in samples if s.get("outdir")}:
        _readme_start(_od, args)  # crash-safe: a killed run still has 00_README.txt
    _bmet_result = run_batch_metagenome_pipeline(
        samples,
        shared_db_outdir=args.shared_db_dir,
        kraken_db=getattr(args, "kraken_db", None),
        screener=args.screener,
        min_kraken_reads=args.min_kraken_reads,
        min_kraken_unique_kmers=args.min_kraken_unique_kmers,
        max_kraken_dup_rate=getattr(args, "max_kraken_dup_rate", None),
        nodes_path=args.nodes,
        names_path=getattr(args, "names", None),
        taxonomy_tsv=getattr(args, "taxonomy_tsv", None),
        root_taxid=getattr(args, "root_taxid", "1"),
        blast_db_dir=getattr(args, "blast_db_dir", None),
        max_seed_rank=getattr(args, "max_seed_rank", "family"),
        max_seqs_per_taxon=getattr(args, "max_seqs_per_taxon", None) or None,
        chunked_db=getattr(args, "chunked_db", True),
        chunked_db_rank=getattr(args, "chunked_db_rank", None),
        parallel_chunks=getattr(args, "parallel_chunks", 1),
        last_train_file=getattr(args, "last_train_file", None),
        last_m=getattr(args, "last_m", None),
        last_whole_read=bool(getattr(args, "last_whole_read", True)),
        last_min_score=getattr(args, "last_min_score", None),
        evalue=args.evalue,
        max_target_seqs=args.max_target_seqs,
        chunk_size=args.chunk_size,
        resume=bool(args.resume),
        threads=args.threads,
        config=getattr(args, "config", None),
        em_iterations=getattr(args, "em_iterations", 1),
        no_deconvolve=getattr(args, "no_deconvolve", False),
        no_supplementary_report=getattr(args, "no_supplementary_report", False),
        simulation=getattr(args, "simulation", False),
        sim_nt_index=getattr(args, "sim_nt_index", None),
        sim_manifest=getattr(args, "sim_manifest", None),
        sim_min_resolution_fraction=getattr(args, "sim_min_resolution_fraction", 0.5),
        sim_metadata_file=getattr(args, "sim_metadata_file", None),
        sim_strict=getattr(args, "sim_strict", False),
        no_damage_plots=getattr(args, "no_damage_plots", False),
        damage_plots_top_n=getattr(args, "damage_plots_top_n", 20),
        damage_plots_max_tier=getattr(args, "damage_plots_max_tier", 3),
        use_mini_db=getattr(args, "mini_db", False),
        max_clade_seqs_per_taxon=getattr(args, "max_clade_seqs_per_taxon", 5000),
        max_clade_db_mb=getattr(args, "max_clade_db_mb", 50.0),
        mini_db_timeout_min=getattr(args, "mini_db_timeout_min", 30.0),
        max_parallel_mini_dbs=getattr(args, "max_parallel_mini_dbs", 1),
        curate_refs=not getattr(args, 'no_curate_refs', False),
        min_ref_length=getattr(args, 'min_ref_length', 300),
        max_ref_n_fraction=getattr(args, 'max_ref_n_fraction', 0.5),
        ref_scope=getattr(args, 'ref_scope', 'all'),
        ref_mode=getattr(args, 'ref_mode', 'organelles-prokaryotes'),
        nt_index_path=getattr(args, 'nt_index', None),
        custom_ref_taxid_map=getattr(args, 'custom_ref_taxid_map', None),
        dedup_similarity=getattr(args, 'dedup_similarity', 0.90),
        no_viewer=getattr(args, "no_viewer", False),
        sqlite_viewer=getattr(args, "sqlite_viewer", True),
        lca_overrides=global_lca_overrides,
        regional_taxa=getattr(args, "regional_taxa", None),
        fossil_table=getattr(args, "fossil_table", None),
        uniqueness_index=getattr(args, "uniqueness_index", None),
        no_uniweight=getattr(args, "no_uniweight", False),
        track_dropped_reads=getattr(args, "track_dropped_reads", False),
        read_ledger=getattr(args, "read_ledger", "compact"),
        read_ledger_format=getattr(args, "read_ledger_format", "csv.gz"),
        read_ledger_in_db=getattr(args, "read_ledger_in_db", False),
        yes=getattr(args, "yes", True),
        verbose=getattr(args, "verbose", True),
        threads_per_sample=getattr(args, "threads_per_sample", 16),
        benchmark=getattr(args, "benchmark", False),
        benchmark_output=getattr(args, "benchmark_output", None),
        skip_db_healthcheck=bool(getattr(args, "skip_db_healthcheck", False)),
        mode=getattr(args, "mode", "auto"),
    )
    # Each sample sheet row can point at its own outdir (shared_db_outdir is
    # only the group DB location) -- write one README per distinct outdir
    # actually used, rather than assuming a single batch root like
    # cmd_batch/cmd_metagenome can.
    from .metagenome import write_output_readme
    for _outdir in {s["outdir"] for s in samples if s.get("outdir")}:
        try:
            write_output_readme(_outdir)
        except OSError:
            pass  # purely descriptive index file -- never block a real run over it
        _readme_finish(_outdir, args)
    if (_bmet_result or {}).get("simulation_strict_failures"):
        return 1  # --simulation-strict: unresolved truth at scoring time (outputs were written)
    return 0


def cmd_deconvolve(args: argparse.Namespace) -> int:
    """After-action within-clade deconvolution for specific ambiguous clades."""
    import time

    sample_dir = Path(args.sample_dir)
    if not sample_dir.is_dir():
        print(f"Error: --sample-dir {sample_dir} is not a directory.", file=sys.stderr)
        return 1

    # Auto-detect summary and assignment files
    summary_files = sorted(sample_dir.glob("*.taxon_summary.tsv"))
    assign_files  = sorted(sample_dir.glob("*.read_assignments.tsv"))
    if not summary_files:
        print(f"Error: no *.taxon_summary.tsv found in {sample_dir}", file=sys.stderr)
        return 1
    if not assign_files:
        print(f"Error: no *.read_assignments.tsv found in {sample_dir}", file=sys.stderr)
        return 1

    prefix = getattr(args, "prefix", None)
    if prefix:
        summary_path = sample_dir / f"{prefix}.taxon_summary.tsv"
        assign_path  = sample_dir / f"{prefix}.read_assignments.tsv"
    else:
        summary_path = summary_files[0]
        assign_path  = assign_files[0]
        prefix = summary_path.name.replace(".taxon_summary.tsv", "")

    print(f"[fillet deconvolve] Sample dir : {sample_dir}")
    print(f"[fillet deconvolve] Summary    : {summary_path.name}")
    print(f"[fillet deconvolve] Assignments: {assign_path.name}")

    tax = _load_tax(args)


    # Resolve target clade taxids early (before reading assignments) so we can
    # stream-filter the (potentially very large) read_assignments.tsv file.
    target_clades: Optional[set] = None
    if getattr(args, "clades", None):
        target_clades = set()
        for c in args.clades:
            c = c.strip()
            if c.isdigit():
                target_clades.add(c)
            else:
                for t in tax.taxa.values():
                    if t.name.lower() == c.lower():
                        target_clades.add(t.taxid)
                        break
        if not target_clades:
            print("Warning: none of the requested clades found in taxonomy.", file=sys.stderr)
        else:
            print(f"[fillet deconvolve] Targeting {len(target_clades)} clade(s): "
                  f"{', '.join(sorted(target_clades))}")

    summaries = [_coerce_summary_row(r) for r in _read_tsv(str(summary_path))]

    # Build a taxid filter from clade descendants so we only load relevant reads.
    # For Carnivora with 8.6M total reads, this avoids parsing a 7 GB file in full.
    if target_clades:
        _desc_filter: set = set()
        for tc in target_clades:
            for d in tax.descendants(tc):
                _desc_filter.add(str(d))
        assignments = [
            _coerce_assignment_row(r)
            for r in _read_tsv(str(assign_path))
            if r.get("assigned_taxid", "0") in _desc_filter
        ]
        print(f"[fillet deconvolve] Loaded {len(summaries)} taxa, "
              f"{len(assignments)} reads (pre-filtered to clade descendants)")
    else:
        assignments = [_coerce_assignment_row(r) for r in _read_tsv(str(assign_path))]
        print(f"[fillet deconvolve] Loaded {len(summaries)} taxa, {len(assignments)} reads")

    from .deconvolution import (
        run_deconvolution, deconvolution_to_rows, detect_ambiguous_clades,
        estimate_deconvolution_runtime,
    )

    # --estimate: print runtime estimates for all sensitivity levels and exit
    if getattr(args, "estimate_runtime", False):
        _min_sp_reads = getattr(args, "min_species_reads", 10)
        _min_cl_reads = getattr(args, "min_clade_reads", 20)
        _ambig = detect_ambiguous_clades(
            tax, summaries, assignments,
            min_reads_per_species=_min_sp_reads,
            min_reads_clade=_min_cl_reads,
        )
        # Build clade_species dict from summaries for the ambiguous clades
        _clade_sp: Dict[Tuple[str, str], List[str]] = {}
        for ts in summaries:
            for ct, sid in _ambig:
                if sid == ts.sample_id and tax.is_descendant(ts.taxid, ct):
                    _clade_sp.setdefault((ct, sid), [])
                    if ts.taxid not in _clade_sp[(ct, sid)]:
                        _clade_sp[(ct, sid)].append(ts.taxid)
        _read_counts = {}
        for ct, sid in _ambig:
            _read_counts[(ct, sid)] = sum(
                1 for a in assignments
                if a.sample_id == sid
                and a.assigned_taxid != "0"
                and tax.is_descendant(a.assigned_taxid, ct)
            )
        estimates = estimate_deconvolution_runtime(
            _ambig, _clade_sp, _read_counts, tax,
            min_reads_clade=_min_cl_reads,
            min_species=2,
        )
        print()
        print("Deconvolution Runtime Estimates")
        print("═" * 60)
        for est in estimates:
            print(f"\n  {est.label}")
            print(f"  {est.description}")
            print(f"  Estimated time: {est.summary}  ({est.walk_away_threshold})")
            print(f"  Clades: {est.n_clades}  |  Total reads: {est.total_reads:,}")
            if est.per_clade:
                print(f"  {'Clade':<30} {'Reads':>10} {'Spp':>5} {'Min (low–high)'}")
                for c in sorted(est.per_clade, key=lambda x: -x.n_reads):
                    print(f"  {c.clade_name:<30} {c.n_reads:>10,} {c.n_species:>5}  "
                          f"{c.est_minutes_low:.0f}–{c.est_minutes_high:.0f} min")
        print()
        return 0

    # Mini-DB enrichment requires --db; --query is optional (reads come from read_sequence field)
    use_mini_db = bool(getattr(args, "blast_db_dir", None))
    sensitivity = getattr(args, "sensitivity", "balanced")
    if use_mini_db:
        from .builddb import MINI_DB_SENSITIVITY
        _sens = MINI_DB_SENSITIVITY.get(sensitivity, MINI_DB_SENSITIVITY["balanced"])
        print(f"[fillet deconvolve] Mini-DB enrichment: ON (db={args.blast_db_dir})")
        print(f"[fillet deconvolve] Sensitivity        : {_sens.label} — {_sens.description}")
        print(f"[fillet deconvolve] Est. build time    : {_sens.est_time}")
        if getattr(args, "mini_db_index_path", None):
            print(f"[fillet deconvolve] NT index           : {args.mini_db_index_path}")
    else:
        print("[fillet deconvolve] Mini-DB enrichment: OFF (no --db provided; "
              "using existing alignment evidence only)")
        if getattr(args, "mini_db_index_path", None):
            # run_deconvolution() only reads mini_db_index_path inside its own
            # `_do_mini_db` branch (gated on blast_db_dir being set) -- so without this
            # warning, --index without --db would reach run_deconvolution as a kwarg
            # and be silently dropped there, with no visible symptom at all.
            print(
                "Warning: --index has no effect without --db -- it only accelerates "
                "mini-DB reference extraction, which requires --db (BLAST DB dir). "
                "Ignoring --index.",
                file=sys.stderr,
            )

    # Use sensitivity-named db dir so different runs don't clobber each other
    deconv_db_dir = sample_dir / f"deconvolution_dbs_{sensitivity}" if use_mini_db \
        else sample_dir / "deconvolution_dbs"

    t0 = time.time()
    deconv_results = run_deconvolution(
        tax, summaries, assignments,
        nodes_path=getattr(args, "nodes", None),
        blast_db_dir=getattr(args, "blast_db_dir", None),
        query_fasta=Path(args.query_fasta) if getattr(args, "query_fasta", None) else None,
        deconv_db_dir=deconv_db_dir,
        threads=getattr(args, "threads", 8),
        max_clade_seqs_per_taxon=getattr(args, "max_clade_seqs_per_taxon", 5000),
        use_mini_db=use_mini_db,
        max_clade_db_mb=getattr(args, "max_clade_db_mb", 100.0),
        mini_db_timeout_sec=int(getattr(args, "mini_db_timeout_min", 30.0) * 60)
            if getattr(args, "mini_db_timeout_min", 30.0) > 0 else None,
        min_reads_per_species=getattr(args, "min_species_reads", 10),
        min_reads_clade=getattr(args, "min_clade_reads", 20),
        mini_db_index_path=getattr(args, "mini_db_index_path", None),
        restrict_to_ancestors=target_clades,
        sensitivity=sensitivity,
        length_normalize=not getattr(args, "no_length_normalize", False),
    )
    elapsed = time.time() - t0

    # Filter results to requested clades if specified.
    # Match clades that are equal to OR descendants of any requested taxid.
    if target_clades and deconv_results:
        deconv_results = [
            r for r in deconv_results
            if str(r.clade_taxid) in target_clades
            or any(tax.is_descendant(str(r.clade_taxid), tc) for tc in target_clades)
        ]

    if not deconv_results:
        print("[fillet deconvolve] No deconvolvable clades found (need ≥2 species-level taxa "
              "with ≥10 reads each at genus/family level).")
        return 0

    deconv_rows = deconvolution_to_rows(deconv_results)
    deconv_path = sample_dir / f"{prefix}.deconvolution.tsv"
    deconv_fields = list(deconv_rows[0].keys()) if deconv_rows else []
    write_tsv(deconv_path, deconv_rows, deconv_fields)
    print(f"[fillet deconvolve] {len(deconv_results)} clade(s) deconvolved in {elapsed:.1f}s")
    print(f"[fillet deconvolve] Wrote: {deconv_path}")

    # Update Fillet viewer if present (.fillet is primary; .viewer.sqlite for legacy)
    sqlite_files = sorted(sample_dir.glob("*.fillet")) or sorted(sample_dir.glob("*.viewer.sqlite"))
    if sqlite_files:
        from .viewer_sqlite import update_deconvolution_in_sqlite
        sqlite_path = sqlite_files[0]
        try:
            update_deconvolution_in_sqlite(sqlite_path, deconv_rows)
            print(f"[fillet deconvolve] Updated: {sqlite_path.name}")
        except (AttributeError, ImportError):
            print("[fillet deconvolve] Note: SQLite viewer update not available "
                  "(update_deconvolution_in_sqlite not found). "
                  "Reload the viewer to see results.")

    # Print summary per clade
    print()
    print("─" * 60)
    for result in deconv_results:
        clade_name = tax.name(result.clade_taxid) or result.clade_taxid
        print(f"  {clade_name} (taxid {result.clade_taxid})")
        if hasattr(result, "species"):
            for sp in sorted(result.species, key=lambda s: -getattr(s, "proportion_mean", 0)):
                prop = getattr(sp, "proportion_mean", 0)
                bf   = getattr(sp, "bayes_factor", 0)
                nm   = getattr(sp, "name", "?")
                print(f"    {nm:40s}  {prop:.3f}  BF={bf:.1f}")
    print("─" * 60)
    return 0


def cmd_plausibility(args: argparse.Namespace) -> int:
    import logging
    if args.verbose:
        logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    from .plausibility import POINT_PRECISION_RADIUS_KM, PlausibilityConfig, generate_plausibility, point_to_bbox

    if (err := _validate_plausibility_inputs(args)) is not None:
        print(f"Error: {err}", file=sys.stderr)
        return 1
    if args.point:
        try:
            lat_s, lon_s = args.point.split(",")
            lat, lon = float(lat_s), float(lon_s)
        except ValueError:
            print("Error: --point must be lat,lon (two numbers, e.g. 64.06,-139.43).",
                  file=sys.stderr)
            return 1
        radius_km = args.radius_km if args.radius_km is not None else POINT_PRECISION_RADIUS_KM[args.precision]
        try:
            bbox = point_to_bbox(lat, lon, radius_km)
        except ValueError as e:
            print(f"Error: {e}", file=sys.stderr)
            return 1
        if args.verbose:
            print(
                f"[fillet plausibility] --point {lat},{lon} + {radius_km}km radius "
                f"-> native-tier bbox {bbox}",
                file=sys.stderr,
            )
    else:
        try:
            parts = [float(x) for x in args.bbox.split(",")]
            if len(parts) != 4:
                raise ValueError
            bbox = (parts[0], parts[1], parts[2], parts[3])
        except ValueError:
            print("Error: --bbox must be minLon,minLat,maxLon,maxLat (four numbers).",
                  file=sys.stderr)
            return 1
    cfg = PlausibilityConfig(
        bbox=bbox,
        age_years=args.age_years,
        taxa_groups=args.taxa_groups,
        flyguide_dir=args.flyguide_dir,
        include_gbif=not args.no_gbif,
        include_palaeo=not args.no_palaeo,
        cache_dir=args.cache_dir,
        plausible_weight=args.plausible_weight,
        tier2_scale_multiplier=args.tier2_scale_multiplier,
        tier3_scale_multiplier=args.tier3_scale_multiplier,
        tier2_weight=args.tier2_weight,
        tier3_weight=args.tier3_weight,
        include_builtin_db=not args.no_builtin_db,
        builtin_db_path=args.builtin_db_path,
        implausible_fossil_weight=args.implausible_fossil_weight,
        **_evidence_settings_from_args(args),
        never_implausible=args.never_implausible,
        never_implausible_path=args.never_implausible_path,
        taxonomy_nodes=args.nodes,
        taxonomy_names=args.names,
    )
    if bool(args.nodes) != bool(args.names):
        print("Error: --nodes and --names must be given together.", file=sys.stderr)
        return 1
    weights = generate_plausibility(cfg, output_path=args.output, verbose=args.verbose)
    print(f"[fillet plausibility] {len(weights)} taxa written → {args.output}")
    if weights:
        print("[fillet plausibility] Pass to classify with:")
        print(f"  fillet classify --regional-taxa {args.output} --regional-prior-weight 1.0 ...")
    return 0


def cmd_auth_overview(args: argparse.Namespace) -> int:
    """Write the authenticity overview PDF (W62) for an existing .fillet file (read-only on the file)."""
    from .auth_plots import auth_overview_from_fillet
    db_path = Path(args.db)
    if not db_path.exists():
        print(f"Error: {db_path} not found.", file=sys.stderr)
        return 1
    out = auth_overview_from_fillet(str(db_path), getattr(args, "out", None),
                                    theme=getattr(args, "export_theme", "light") or "light",
                                    x_metric=getattr(args, "x_metric", "spoke") or "spoke")
    if out is None:
        print(f"Warning: no taxa with reads in {db_path}; nothing written.", file=sys.stderr)
        return 0
    print(f"[Fillet] Wrote: {out} (authenticity overview PDF)")
    return 0


def cmd_supplementary_report(args: argparse.Namespace) -> int:
    """Write a publication-ready per-taxon supplementary table from an existing .fillet file."""
    from .supplementary_report import (
        build_supplementary_rows, write_supplementary_report,
        load_summaries_from_fillet_db, load_read_stats_from_fillet_db,
        simulation_summary_dict_to_rows,
    )

    db_path = Path(args.db)
    if not db_path.exists():
        print(f"Error: {db_path} not found.", file=sys.stderr)
        return 1

    summaries = load_summaries_from_fillet_db(db_path)
    read_stats = load_read_stats_from_fillet_db(db_path)
    rows = build_supplementary_rows(summaries, read_stats)
    if not rows:
        print(f"Warning: no classified taxa found in {db_path}.", file=sys.stderr)

    # Fold in a Simulation Mode summary section/sheet if this .fillet file has
    # any (--simulation run, or scored after the fact via `fillet
    # score-simulation` against it) -- absent entirely for a non-simulation
    # run, matching write_supplementary_report()'s own "omit, don't write
    # empty" convention.
    sim_rows = None
    from .viewer_sqlite import ViewerDB
    db = ViewerDB(db_path)
    try:
        if db.has_simulation_data():
            sim_rows = simulation_summary_dict_to_rows(db.simulation_summary())
            sim_sample_ids = db.simulation_sample_ids()
            if len(sim_sample_ids) > 1:
                print(
                    f"[Fillet] Note: Simulation Summary is aggregated across "
                    f"{len(sim_sample_ids)} samples in {db_path} (no per-sample "
                    f"scoring split, unlike the main report's per-sample rows) "
                    f"-- rerun with `fillet score-simulation --sample <id>` "
                    f"against a single sample for a per-sample breakdown.",
                    file=sys.stderr,
                )
    finally:
        db.close()

    out_prefix = Path(args.output) if getattr(args, "output", None) else db_path.with_suffix("")
    written = write_supplementary_report(
        rows, out_prefix, write_xlsx=args.write_xlsx, simulation_rows=sim_rows,
    )
    for fmt, path in written.items():
        print(f"[Fillet] Wrote: {path} ({fmt})")
    return 0


def cmd_score_simulation(args: argparse.Namespace) -> int:
    """Grade an existing run's classification calls against ART/gargammel simulation ground truth."""
    from .simulation import (
        ReadScore, UNRESOLVED_TRUTH_FIELDS, UnresolvedTruthError, iter_dedup_dropped_ids,
        iter_fillet_db_read_pairs, iter_read_assignment_pairs, preflight_ground_truth,
        read_scores_to_rows, score_dedup_dropped_as_tn, score_simulation_from_read_rows,
        taxon_summaries_to_rows,
    )
    from .viewer_sqlite import _detect_fillet_fmt, _extract_db_from_zip

    input_path = Path(args.input)
    if not input_path.exists():
        print(f"Error: {input_path} not found.", file=sys.stderr)
        return 1

    # _detect_fillet_fmt only distinguishes zip vs. not-zip (it defaults to
    # "sqlite" on anything that isn't a zip, including a plain TSV) -- also
    # check the real SQLite magic bytes before trusting a non-zip file is a
    # .fillet database rather than a *.read_assignments.tsv.
    with open(input_path, "rb") as fh:
        magic = fh.read(16)
    is_fillet_db = _detect_fillet_fmt(input_path) == "zip" or magic[:6] == b"SQLite"

    # Row-preserving scoring (score_simulation_from_read_rows) reads its
    # source TWICE via a zero-arg provider (once to resolve accessions, once
    # to score) rather than collapsing it into a {read_id: ...} dict first --
    # see that function's docstring for why the dict approach silently drops
    # reads under high-read-depth ART/gargammel simulation. A zip-container
    # .fillet is extracted ONCE here (re-extracting per pass would be
    # wasteful I/O) and cleaned up in the `finally` below.
    zip_cleanup: Optional[Any] = None
    try:
        if is_fillet_db:
            sqlite_path = str(input_path)
            if _detect_fillet_fmt(input_path) == "zip":
                sqlite_path, zip_cleanup = _extract_db_from_zip(str(input_path))
            sample_id = args.sample

            def pairs_provider(_sqlite_path=sqlite_path, _sample_id=sample_id):
                return iter_fillet_db_read_pairs(_sqlite_path, _sample_id)
        else:
            def pairs_provider(_input_path=input_path):
                return iter_read_assignment_pairs(_input_path)

        if next(pairs_provider(), None) is None:
            sample_note = f" for sample {args.sample!r}" if args.sample else ""
            print(f"Error: no read assignments found in {input_path}{sample_note}.", file=sys.stderr)
            return 1

        sim_manifest = getattr(args, "sim_manifest", None)
        if not args.sim_nt_index and not sim_manifest:
            print("Error: at least one of --nt-index or --manifest is required.", file=sys.stderr)
            return 1

        # Loaded before ground-truth resolution so it can be passed in for the
        # manifest's species-name fallback tier.
        taxonomy = _load_tax(args)
        sim_strict = getattr(args, "sim_strict", False)

        # Preflight: every manifest accession/species must resolve (fail early
        # in --strict mode, loud WARNING otherwise), before any scoring work.
        if sim_manifest:
            try:
                preflight_ground_truth(sim_manifest, args.sim_nt_index, taxonomy, strict=sim_strict)
            except (FileNotFoundError, ValueError) as e:
                print(f"Error: --manifest: {e}", file=sys.stderr)
                return 1

        query_fasta_path = getattr(args, "sim_query_fasta", None)

        # Optional true-negative accounting: reads dropped as PCR duplicates
        # never reach the read_assignment population above, so they're
        # invisible to the scoring below unless explicitly supplied here.
        # Computed BEFORE scoring (not folded in afterward via a rebuild) so
        # score_simulation_from_read_rows's own extra_scores/query_fasta_path
        # machinery sees the true-negative population from the start.
        tn_scores: List["ReadScore"] = []
        dedup_unresolved: Dict[str, int] = {}
        dedup_dropped_path = getattr(args, "sim_dedup_dropped_file", None)
        if dedup_dropped_path:
            try:
                tn_scores, _n_dropped_rows, _n_dropped_distinct = score_dedup_dropped_as_tn(
                    lambda: iter_dedup_dropped_ids(dedup_dropped_path), taxonomy,
                    args.sim_nt_index, min_resolution_fraction=args.sim_min_resolution_fraction,
                    manifest_path=sim_manifest, strict=sim_strict,
                    unresolved_counts=dedup_unresolved,
                )
            except (FileNotFoundError, ValueError) as e:
                print(f"Error: --dedup-dropped-file: {e}", file=sys.stderr)
                return 1

        try:
            result = score_simulation_from_read_rows(
                pairs_provider, taxonomy, args.sim_nt_index,
                min_resolution_fraction=args.sim_min_resolution_fraction,
                manifest_path=sim_manifest, source_desc=str(input_path),
                query_fasta_path=query_fasta_path,
                extra_scores=tn_scores or None,
                strict=sim_strict, dedup_unresolved_counts=dedup_unresolved,
            )
        except ValueError as e:  # includes UnresolvedTruthError (strict)
            print(f"Error: {e}", file=sys.stderr)
            return 1

        out_prefix = Path(args.output) if getattr(args, "output", None) else input_path.with_suffix("")
        reads_fields = ["read_id", "true_taxid", "called_taxid", "category",
                         "lineage_recall", "lineage_divergence", "tas", "fp_specificity"]
        summary_fields = ["taxid", "name", "n_simulated", "n_TP_exact", "n_TP_conservative", "n_near_TP", "n_pTP",
                           "n_FP_moderate", "n_FP_severe", "n_FP_moderate_species", "n_FP_moderate_ancestral",
                           "n_FP_severe_species", "n_FP_severe_ancestral", "n_unclassified", "n_TN", "recall",
                           "divergence", "mean_tas", "n_input_reads", "n_never_aligned", "recall_of_input",
                           "mean_tas_of_input"]
        reads_path = Path(f"{out_prefix}.simulation_reads.tsv")
        summary_path = Path(f"{out_prefix}.simulation_summary.tsv")
        read_rows = read_scores_to_rows(result.scores)
        taxon_rows = taxon_summaries_to_rows(result.taxon_summaries)
        write_tsv(reads_path, read_rows, reads_fields)
        write_tsv(summary_path, taxon_rows, summary_fields)
        unresolved_path = Path(f"{out_prefix}.simulation_unresolved_truth.tsv")
        write_tsv(unresolved_path, result.unresolved_truth, UNRESOLVED_TRUTH_FIELDS)
        print(f"[Fillet] Wrote: {unresolved_path} "
              f"({len(result.unresolved_truth)} unresolved reference accession(s))")

        print(f"[Fillet] Wrote: {reads_path} ({result.n_scored_reads} reads)")
        print(f"[Fillet] Wrote: {summary_path} ({len(result.taxon_summaries)} simulated taxa)")
        if result.n_ground_truth_taxa_with_zero_rows:
            print(
                f"[Fillet] Note: {result.n_ground_truth_taxa_with_zero_rows} ground-truth "
                f"taxon/taxa had zero scored reads (100% never aligned) and would otherwise be "
                f"absent from {summary_path.name} entirely -- now present with n_simulated=0, "
                f"n_input_reads>0."
            )
        if result.n_duplicate_id_rows:
            print(
                f"[Fillet] Note: {result.n_rows} read row(s), {result.n_distinct_read_ids} "
                f"distinct read ID(s) -- {result.n_duplicate_id_rows} duplicate-ID row(s) "
                f"scored individually rather than collapsed (expected for high-read-depth "
                f"ART/gargammel simulation against a small reference set)."
            )

        # Phase F: optional descriptive context (damage/fragment-length params,
        # age, free-form notes) -- purely informational, never fed into scoring.
        sim_metadata: Dict[str, str] = {}
        sim_metadata_file = getattr(args, "sim_metadata_file", None)
        if sim_metadata_file:
            from .simulation import parse_simulation_metadata_file, simulation_metadata_to_rows
            try:
                sim_metadata = parse_simulation_metadata_file(sim_metadata_file)
                metadata_path = Path(f"{out_prefix}.simulation_metadata.tsv")
                write_tsv(metadata_path, simulation_metadata_to_rows(sim_metadata),
                          ["key", "label", "value"])
                print(f"[Fillet] Wrote: {metadata_path} ({len(sim_metadata)} field(s))")
            except (FileNotFoundError, ValueError) as e:
                print(f"Error: --simulation-metadata: {e}", file=sys.stderr)
                return 1

        return _persist_score_simulation_results(
            input_path, is_fillet_db, args, read_rows, taxon_rows, sim_metadata, taxonomy,
        )
    finally:
        if zip_cleanup is not None:
            zip_cleanup()


def _persist_score_simulation_results(
    input_path: Path,
    is_fillet_db: bool,
    args: argparse.Namespace,
    read_rows: List[Dict],
    taxon_rows: List[Dict],
    sim_metadata: Dict[str, str],
    taxonomy: "Taxonomy",
) -> int:
    """The tail end of ``cmd_score_simulation``: persist results into the
    ORIGINAL ``input_path`` (not any zip-extracted temp copy --
    ``write_simulation_results_to_db`` only supports a raw SQLite file in
    place, matching its own long-standing documented limitation for a
    zip-container ``.fillet``; unchanged by the read-ID-collision fix).
    Split out only so ``cmd_score_simulation`` can wrap the scoring/zip-
    extraction lifetime in one `try/finally` without this whole tail sharing
    that indentation level.
    """
    # Also persist into the .fillet database itself (Phase D), not just sidecar
    # TSVs, so the GUI can query results without re-parsing anything -- only
    # when the input WAS a .fillet file and --sample unambiguously scopes every
    # row to one sample_id (an unfiltered multi-sample DB has no per-read
    # sample attribution left in `read_rows` to key the DB rows on).
    if is_fillet_db and args.sample:
        from .viewer_sqlite import write_simulation_results_to_db
        try:
            write_simulation_results_to_db(input_path, args.sample, read_rows, taxon_rows, taxonomy=taxonomy)
            print(f"[Fillet] Persisted simulation results into {input_path} (sample={args.sample!r})")
        except Exception as e:
            print(f"[Fillet] WARNING: could not persist simulation results into "
                  f"{input_path}: {e}", file=sys.stderr)
    elif is_fillet_db and not args.sample:
        print(f"[Fillet] Note: not persisted into {input_path} -- pass --sample to scope "
              f"results to one sample_id for database persistence (TSVs above already "
              f"cover all samples).")

    # Metadata is run-level, not per-sample -- persisted whenever the input
    # is a .fillet file at all, regardless of --sample (unlike the read/taxon
    # rows above, which need --sample to key rows to one sample_id).
    if is_fillet_db and sim_metadata:
        from .viewer_sqlite import write_simulation_metadata_to_db
        try:
            write_simulation_metadata_to_db(input_path, sim_metadata)
            print(f"[Fillet] Persisted simulation metadata into {input_path}")
        except Exception as e:
            print(f"[Fillet] WARNING: could not persist simulation metadata into "
                  f"{input_path}: {e}", file=sys.stderr)
    return 0


def cmd_bait_eval(args: argparse.Namespace) -> int:
    """Evaluate a FlyForge bait panel's on/off-target capture specificity."""
    from .baiteval import (
        keep_tier_fasta, run_bait_eval, write_bait_eval_summary, write_bait_eval_tsv,
    )
    from .config import load_config

    bait_fasta = Path(args.bait_fasta)
    if not bait_fasta.exists():
        print(f"Error: {bait_fasta} not found.", file=sys.stderr)
        return 1
    if not args.target_taxa_file and not args.nt_accession_index_path:
        print("Error: at least one of --target-taxa or --nt-index is required.", file=sys.stderr)
        return 1
    for ref_fa in args.custom_ref_fasta or []:
        if not Path(ref_fa).is_file():
            print(f"Error: --custom-ref-fasta {ref_fa} not found.", file=sys.stderr)
            return 1
    if not args.nodes:
        print("Error: --nodes/--names (real NCBI taxdump) is required, not --taxonomy-tsv -- "
              "the subset LAST DB build expands seed taxids to their full descendant clade "
              "directly from nodes.dmp, which a curated taxonomy TSV cannot provide.",
              file=sys.stderr)
        return 1

    taxonomy = _load_tax(args)
    config = load_config(None)  # bait_eval_config() inside run_bait_eval() applies the bait tuning

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    workdir = outdir / f"{args.prefix}.workdir"

    rows = run_bait_eval(
        bait_fasta,
        taxonomy=taxonomy,
        config=config,
        workdir=workdir,
        kraken_db=args.kraken_db,
        blast_db_dir=args.blast_db_dir,
        nodes_path=args.nodes,
        target_taxa_file=args.target_taxa_file,
        nt_accession_index_path=args.nt_accession_index_path,
        margin_threshold=args.margin_threshold,
        threads=args.threads,
        screener=args.screener,
        min_kraken_reads=args.min_kraken_reads,
        min_kraken_unique_kmers=args.min_kraken_unique_kmers,
        max_seed_rank=args.max_seed_rank,
        max_seqs_per_taxon=args.max_seqs_per_taxon,
        evalue=args.evalue,
        max_target_seqs=args.max_target_seqs,
        last_min_score=args.last_min_score,
        last_m=args.last_m,
        verbose=args.verbose,
        severity_escalate_max_tier=args.severity_escalate_max_tier,
        custom_ref_fastas=args.custom_ref_fasta,
    )

    report_path = outdir / f"{args.prefix}.bait_eval.tsv"
    summary_path = outdir / f"{args.prefix}.bait_eval_summary.tsv"
    write_bait_eval_tsv(report_path, rows)
    write_bait_eval_summary(summary_path, rows)
    print(f"[Fillet] Wrote: {report_path} ({len(rows)} baits)")
    print(f"[Fillet] Wrote: {summary_path}")

    if not args.no_keep_fasta:
        keep_path = outdir / f"{args.prefix}.keep_baits.fa"
        n_kept = keep_tier_fasta(bait_fasta, rows, keep_path, keep_tiers=args.keep_tiers)
        print(f"[Fillet] Wrote: {keep_path} ({n_kept}/{len(rows)} baits kept: {', '.join(args.keep_tiers)})")

    return 0


def cmd_bait_eval_rescore(args: argparse.Namespace) -> int:
    """Recompute lineage severity for an existing bait-eval TSV (no re-alignment)."""
    from .baiteval import (
        keep_tier_fasta, read_bait_eval_tsv, rescore_bait_eval_rows,
        write_bait_eval_summary, write_bait_eval_tsv,
    )

    src = Path(args.bait_eval_tsv)
    if not src.is_file():
        print(f"Error: {src} not found.", file=sys.stderr)
        return 1
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    report_path = outdir / f"{args.prefix}.bait_eval.tsv"
    if report_path.resolve() == src.resolve():
        print("Error: output would overwrite the input TSV; choose another --outdir/--prefix.",
              file=sys.stderr)
        return 1

    taxonomy = _load_tax(args)
    rows = rescore_bait_eval_rows(read_bait_eval_tsv(src), taxonomy=taxonomy,
                                  severity_escalate_max_tier=args.severity_escalate_max_tier)
    summary_path = outdir / f"{args.prefix}.bait_eval_summary.tsv"
    write_bait_eval_tsv(report_path, rows)
    write_bait_eval_summary(summary_path, rows)
    print(f"[Fillet] Wrote: {report_path} ({len(rows)} baits)")
    print(f"[Fillet] Wrote: {summary_path}")
    if args.bait_fasta:
        keep_path = outdir / f"{args.prefix}.keep_baits.fa"
        n_kept = keep_tier_fasta(args.bait_fasta, rows, keep_path, keep_tiers=args.keep_tiers)
        print(f"[Fillet] Wrote: {keep_path} ({n_kept}/{len(rows)} baits kept: {', '.join(args.keep_tiers)})")
    return 0


def cmd_export_unassigned(args: argparse.Namespace) -> int:
    """Export unassigned/unclassified reads from a .fillet file as TSV."""
    import csv
    import json as _json
    import sqlite3
    from .viewer_sqlite import _detect_fillet_fmt, _extract_db_from_zip

    db_path = args.db
    if not Path(db_path).exists():
        print(f"Error: {db_path} not found.", file=sys.stderr)
        return 1

    filter_statuses = getattr(args, "status", None) or None
    sample_filter = getattr(args, "sample", None)
    max_reads = getattr(args, "max_reads", 0) or 0

    # A .fillet file may be a raw SQLite file or a Phase-B zip container
    # (see viewer_sqlite.py's zip-container helpers) -- ViewerDB already
    # handles both transparently; this bare sqlite3.connect() didn't, and
    # would raise "file is not a database" on any zip-format .fillet.
    zip_cleanup = None
    sqlite_path = db_path
    if _detect_fillet_fmt(db_path) == "zip":
        sqlite_path, zip_cleanup = _extract_db_from_zip(db_path)

    con = sqlite3.connect(sqlite_path)
    con.row_factory = sqlite3.Row

    # A read is genuinely unassigned/unclassified iff assigned_taxid == "0" (the
    # sentinel relic_lca.py writes for every unclassified read -- see
    # viewer_sqlite.py's own __unclassified__ virtual-branch logic for the same
    # test). `status` is NOT an enum: a successfully classified read's status
    # starts at "assigned" and then has quality-annotation tags appended
    # (";conflicted_cross_clade", ";em_refined", ";high_entropy_*", etc.), so a
    # naive `status != 'assigned'` test wrongly matches every annotated-but-
    # classified read as well.
    where_clauses = ["assigned_taxid = '0'"]
    params = []
    if filter_statuses:
        placeholders = ",".join("?" * len(filter_statuses))
        where_clauses.append(f"status IN ({placeholders})")
        params.extend(filter_statuses)
    if sample_filter:
        where_clauses.append("sample_id = ?")
        params.append(sample_filter)

    limit_clause = f"LIMIT {max_reads}" if max_reads > 0 else ""
    sql = (f"SELECT read_id, sample_id, status, reason, read_len, read_sequence, "
           f"payload_json FROM read_assignment "
           f"WHERE {' AND '.join(where_clauses)} "
           f"ORDER BY status, read_id {limit_clause}")

    cols = ["read_id", "sample_id", "status", "reason", "read_len",
            "top_hit_accession", "top_hit_bitscore", "top_hit_identity",
            "top_hit_taxid", "top_hit_taxname", "read_sequence"]

    out_fh = open(args.output, "w", newline="", encoding="utf-8") if getattr(args, "output", None) else sys.stdout
    try:
        writer = csv.DictWriter(out_fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        n = 0
        for row in con.execute(sql, params):
            payload = {}
            try:
                payload = _json.loads(row["payload_json"] or "{}")
            except Exception:
                pass
            # Extract top hit from payload or from the ReadAssignment fields stored in payload
            top_hits = payload.get("top_hits") or []
            top = top_hits[0] if top_hits else {}
            writer.writerow({
                "read_id": row["read_id"],
                "sample_id": row["sample_id"],
                "status": row["status"],
                "reason": row["reason"],
                "read_len": row["read_len"] or "",
                "top_hit_accession": top.get("accession", payload.get("best_subject_id", "")),
                "top_hit_bitscore": top.get("bitscore", payload.get("best_bitscore", "")),
                "top_hit_identity": top.get("identity", payload.get("best_pident", "")),
                "top_hit_taxid": top.get("taxid", payload.get("best_hit_taxid", "")),
                "top_hit_taxname": top.get("taxname", payload.get("best_hit_name", "")),
                "read_sequence": row["read_sequence"] or "",
            })
            n += 1
    finally:
        if getattr(args, "output", None):
            out_fh.close()
        con.close()
        if zip_cleanup is not None:
            zip_cleanup()

    if getattr(args, "output", None):
        print(f"[fillet export-unassigned] {n} reads → {args.output}", file=sys.stderr)
    return 0


def cmd_check_db(args: argparse.Namespace) -> int:
    """Validate a BLAST database's accession integrity (fillet check-db).

    Standalone diagnostic wrapping :func:`fillet.builddb.check_blast_db_integrity`
    -- see that function and the 'check-db' subparser help for background on
    the corrupted-NCBI-NT-volume defect this detects.

    Drives a live TUI footer for the duration of the check -- in
    ``--per-volume-samples`` mode this shows a real ``N / total volumes``
    completion count as each volume finishes (see
    :func:`fillet.builddb._sample_accessions_per_volume`); flat mode has no
    per-step signal to parse, so it just shows elapsed time.
    """
    from .builddb import check_blast_db_integrity, format_db_healthcheck_report
    from .batch_display import LiveBatchDisplay

    display = LiveBatchDisplay(n_samples=1, verbose=True)
    display.start()
    display.set_phase(1, 1, "fillet check-db", n_samples=0)
    try:
        display.set_db_substage("[1/1] Verifying BLAST DB integrity", total=1)
        result = check_blast_db_integrity(
            args.blast_db_dir,
            sample_size=args.sample_size,
            mismatch_threshold=args.mismatch_threshold,
            accession_index_path=getattr(args, "accession_index_path", None),
            db_name=getattr(args, "db_name", "nt"),
            rng_seed=getattr(args, "seed", None),
            per_volume_samples=getattr(args, "per_volume_samples", None),
            volume_workers=getattr(args, "volume_workers", None),
            verbose=True,
            display=display,
        )
    finally:
        display.stop()
    print(format_db_healthcheck_report(result))
    if result.get("error"):
        # Inconclusive (no index, no blastdbcmd, ...) rather than a confirmed
        # failure -- don't report success, but don't claim corruption either.
        return 2
    return 0 if result.get("passed", True) else 1


def cmd_download_nt(args: argparse.Namespace) -> int:
    """Download/update the NT BLAST database (fillet download-nt).

    Thin CLI wrapper around :func:`fillet.dbfetch.download_nt` -- see that
    function's docstring for the live-TUI/step sequencing detail. Returns 1
    on a download failure or a failed post-download integrity check, 0
    otherwise (an inconclusive/skipped healthcheck does not fail the run).
    """
    from .dbfetch import download_nt

    try:
        result = download_nt(
            args.outdir,
            skip_index=args.skip_index,
            skip_healthcheck=args.skip_healthcheck,
            skip_taxonomy=getattr(args, "skip_taxonomy", False),
            taxonomy_outdir=getattr(args, "taxonomy_outdir", None),
            verbose=True,
        )
    except RuntimeError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    healthcheck = result.get("healthcheck")
    if healthcheck and not healthcheck.get("passed", True) and not healthcheck.get("error"):
        return 1
    try:
        built = [("nt_blast", str(result.get("outdir") or args.outdir))]
        tax = result.get("taxonomy")
        if isinstance(tax, dict) and tax.get("nodes_path"):
            built.append(("taxonomy", os.path.dirname(str(tax["nodes_path"]))))
    except Exception:  # noqa: BLE001 - registering is optional
        built = []
    if built:
        _register_built_databases(built)
    return 0


def _register_built_databases(items) -> None:
    """After a successful build: record the new database(s) in the local registry (never fails the command)."""
    try:
        from .dbregistry import register_built
        register_built(items)
    except Exception as exc:  # noqa: BLE001 - the registry must never fail a finished build
        print(f"note: could not record the new database in the Fillet database registry ({exc})", file=sys.stderr)


def cmd_build_kraken_db(args: argparse.Namespace) -> int:
    """Build a KrakenUniq screening database (fillet build-kraken-db).

    Thin CLI wrapper around :func:`fillet.dbfetch.build_kraken_db` -- see
    that function's docstring for the live-TUI progress mechanism (real
    percentages during jellyfish/set_lcas/self-check-classify, honest
    elapsed-time-only where krakenuniq-build has no internal signal to
    parse). Returns 1 on a preflight disk-space failure or any other
    RuntimeError from the build itself.
    """
    from .dbfetch import build_kraken_db, InsufficientDiskSpaceError

    try:
        _kraken_result = build_kraken_db(
            args.db_dir,
            args.blast_db_dir,
            args.nodes_path,
            args.accession_index_path,
            tier=args.build_tier,
            threads=args.threads,
            work_on_disk=getattr(args, "work_on_disk", True),
            auto_name_db_dir=getattr(args, "auto_name_db_dir", False),
            db_name_prefix=getattr(args, "db_name_prefix", ""),
            db_name_suffix=getattr(args, "db_name_suffix", ""),
            force=getattr(args, "force", False),
            verbose=True,
        )
    except (InsufficientDiskSpaceError, RuntimeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    try:
        _kraken_dir = _kraken_result["db_dir"]
    except Exception:  # noqa: BLE001 - registering is optional
        _kraken_dir = None
    if _kraken_dir:
        _register_built_databases([("kraken", str(_kraken_dir))])
    return 0


def cmd_build_palaeo_db(args: argparse.Namespace) -> int:
    """(Re)build Fillet's bundled offline palaeo database (fillet build-palaeo-db).

    Thin CLI wrapper around :func:`fillet.palaeo_dbfetch.build_palaeo_db` -- see
    that function's docstring for the resume/force semantics and the
    per-source auto-download detail. Returns 1 on any RuntimeError from the
    build itself (e.g. an existing --output refused without --force, or every
    requested source failing).
    """
    from .palaeo_dbfetch import build_palaeo_db

    sources = [s.strip() for s in args.sources.split(",") if s.strip()] if args.sources else None
    pbdb_base_names = (
        [b.strip() for b in args.pbdb_base_names.split(",") if b.strip()] if args.pbdb_base_names else None
    )
    neotoma_dataset_types = (
        [t.strip() for t in args.neotoma_dataset_types.split(",") if t.strip()]
        if args.neotoma_dataset_types else None
    )

    try:
        _palaeo_result = build_palaeo_db(
            args.output,
            work_dir=args.work_dir,
            sources=sources,
            phylacine_dir=args.phylacine_dir,
            phylacine_range_variant=args.phylacine_range_variant,
            fossahul_csv=args.fossahul_csv,
            packrat_data_dir=args.packrat_data_dir,
            mega14c_xlsx=args.mega14c_xlsx,
            pbdb_base_names=pbdb_base_names,
            neotoma_dataset_types=neotoma_dataset_types,
            neotoma_max_datasets=args.neotoma_max_datasets,
            geoboundaries_geojson=args.geoboundaries_geojson,
            geoboundaries_metadata=args.geoboundaries_metadata,
            force=args.force,
            verbose=True,
        )
    except RuntimeError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    try:
        _palaeo_out = _palaeo_result["output"]
    except Exception:  # noqa: BLE001 - registering is optional
        _palaeo_out = None
    if _palaeo_out:
        _register_built_databases([("palaeo", str(_palaeo_out))])
    return 0


def cmd_versions(args: argparse.Namespace) -> int:
    """Print software version table."""
    from .versions import collect_versions, versions_as_tsv, versions_methods_paragraph
    versions = collect_versions(
        nodes_dmp_path=getattr(args, "nodes", None),
        blast_db_dir=getattr(args, "blast_db_dir", None),
        kraken_db=getattr(args, "kraken_db", None),
    )
    if getattr(args, "methods", False):
        print(versions_methods_paragraph(versions))
        return 0
    tsv = versions_as_tsv(versions)
    if getattr(args, "export", None):
        Path(args.export).write_text(tsv, encoding="utf-8")
        print(f"Versions written to: {args.export}", file=sys.stderr)
    else:
        print(tsv, end="")
    return 0


def _merge_dir_into(src_dir: Path, dest_dir: Path, tag: str, dry: bool,
                     label: str) -> tuple[int, int]:
    """Move every FILE under *src_dir* (recursively) into the same relative
    path under *dest_dir*, then remove *src_dir* if it ends up empty.

    Skips (does not overwrite) a file whose destination already exists --
    that's real duplicate content in every known caller of this helper
    (a resume-cache file already regenerated at its real location, or a
    genuinely identical file), not something to clobber silently. Returns
    ``(moved, errors)``.
    """
    import shutil as _shutil
    moved = 0
    errors = 0
    if not src_dir.is_dir():
        return moved, errors
    for old_item in sorted(src_dir.rglob("*")):
        if old_item.is_dir():
            continue
        rel = old_item.relative_to(src_dir)
        dest = dest_dir / rel
        if dest.exists():
            print(f"{tag}skip    {label}/{rel}  (already exists at destination)")
            continue
        print(f"{tag}move    {label}/{rel}  →  {dest_dir.name}/{rel}")
        if not dry:
            try:
                dest.parent.mkdir(parents=True, exist_ok=True)
                _shutil.copy2(old_item, dest)
                old_item.unlink()
                moved += 1
            except Exception as exc:
                print(f"  Error: {exc}", file=sys.stderr)
                errors += 1
    if not dry:
        # Remove now-empty subdirectories bottom-up, then the root itself --
        # only ever removes directories confirmed empty, never files (a
        # skipped duplicate leaves its source file in place, which correctly
        # blocks removal of whatever directory still contains it).
        for sub in sorted(src_dir.rglob("*"), key=lambda p: -len(p.parts)):
            if sub.is_dir() and not any(sub.iterdir()):
                sub.rmdir()
        if src_dir.is_dir() and not any(src_dir.iterdir()):
            src_dir.rmdir()
            print(f"{tag}rmdir   {label}/  (now empty)")
        elif src_dir.is_dir():
            print(f"  Note: {label}/ left in place -- not empty after migration "
                  f"(some item skipped or failed to move; see above).")
    return moved, errors


def cmd_migrate_output(args: argparse.Namespace) -> int:
    """Migrate a pre-v0.9 output directory to the v0.9 layout."""
    import re
    import shutil as _shutil
    outdir = Path(args.outdir)
    if not outdir.is_dir():
        print(f"Error: {outdir} is not a directory.", file=sys.stderr)
        return 1

    dry = args.dry_run
    tag = "[dry-run] " if dry else ""
    moved = 0
    errors = 0

    # 1. Create standard v0.9 directories
    from .metagenome import (
        _DIR_LIBRARIES, _DIR_RUNDATA, _DIR_ANALYSES,
        _DIR_METADATA, _DIR_COMPS, _DIR_MERGED, _DIR_BENCHMARKS,
        FILLET_EXT,
    )
    for d in (_DIR_LIBRARIES, _DIR_RUNDATA, _DIR_ANALYSES,
              _DIR_METADATA, _DIR_COMPS, _DIR_MERGED, _DIR_BENCHMARKS):
        dest = outdir / d
        if not dest.exists():
            print(f"{tag}mkdir  {dest}")
            if not dry:
                dest.mkdir(parents=True, exist_ok=True)

    # 2. Rename *.viewer.sqlite → Libraries/*.fillet
    lib_dir = outdir / _DIR_LIBRARIES
    for old_sqlite in sorted(outdir.glob("*/*.viewer.sqlite")):
        stem = old_sqlite.stem.replace(".viewer", "")
        new_path = lib_dir / f"{stem}{FILLET_EXT}"
        print(f"{tag}rename  {old_sqlite.relative_to(outdir)}  →  Libraries/{new_path.name}")
        if not dry:
            try:
                _shutil.copy2(old_sqlite, new_path)
                old_sqlite.unlink()
                moved += 1
            except Exception as exc:
                print(f"  Error: {exc}", file=sys.stderr)
                errors += 1

    for old_sqlite in sorted(outdir.glob("*.viewer.sqlite")):
        stem = old_sqlite.stem.replace(".viewer", "")
        new_path = lib_dir / f"{stem}{FILLET_EXT}"
        print(f"{tag}rename  {old_sqlite.name}  →  Libraries/{new_path.name}")
        if not dry:
            try:
                _shutil.copy2(old_sqlite, new_path)
                old_sqlite.unlink()
                moved += 1
            except Exception as exc:
                print(f"  Error: {exc}", file=sys.stderr)
                errors += 1

    # 3. Move per-sample subdirs into RunData/ (skip the new standard dirs)
    run_dir = outdir / _DIR_RUNDATA
    skip = {_DIR_LIBRARIES, _DIR_RUNDATA, _DIR_ANALYSES,
            _DIR_METADATA, _DIR_COMPS, _DIR_MERGED, _DIR_BENCHMARKS}
    for sub in sorted(outdir.iterdir()):
        if not sub.is_dir() or sub.name in skip:
            continue
        # Only move directories that look like numbered sample dirs
        if not (sub.name[0].isdigit() or (len(sub.name) > 3 and "_" in sub.name)):
            continue
        dest = run_dir / sub.name
        print(f"{tag}move    {sub.name}/  →  RunData/{sub.name}/")
        if not dry:
            try:
                _shutil.move(str(sub), str(dest))
                moved += 1
            except Exception as exc:
                print(f"  Error: {exc}", file=sys.stderr)
                errors += 1

    # 4. Move flat per-sample outputs into Analyses/<sample>/ -- cmd_classify
    # only started routing these through analyses_outdir once the caller
    # (fillet batch/metagenome) set one; older runs have them sitting flat
    # at the root, one set per sample, unlike every other per-sample output.
    analyses_dir = outdir / _DIR_ANALYSES
    _per_sample_suffixes = (
        ".read_assignments.tsv", ".taxon_summary.tsv", ".filter_removals.tsv",
        ".plausibility_audit.tsv", ".viewer.html", ".viewer.json",
    )
    for suffix in _per_sample_suffixes:
        for old_path in sorted(outdir.glob(f"*{suffix}")):
            stem = old_path.name[: -len(suffix)]
            dest = analyses_dir / stem / old_path.name
            print(f"{tag}move    {old_path.name}  →  {_DIR_ANALYSES}/{stem}/{old_path.name}")
            if not dry:
                try:
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    _shutil.copy2(old_path, dest)
                    old_path.unlink()
                    moved += 1
                except Exception as exc:
                    print(f"  Error: {exc}", file=sys.stderr)
                    errors += 1

    # 5. Move benchmark outputs into Benchmarks/, and merge the ad hoc
    # "comparison/" (singular) directory's contents into it too -- a past
    # manual TAS-benchmarking session's own convention for cross-classifier
    # comparison output, now formalized as Benchmarks/ instead.
    bench_dir = outdir / _DIR_BENCHMARKS
    for pattern in ("benchmark*.csv", "benchmark*.json", "benchmark*.png", "benchmark*.pdf"):
        for old_path in sorted(outdir.glob(pattern)):
            dest = bench_dir / old_path.name
            print(f"{tag}move    {old_path.name}  →  {_DIR_BENCHMARKS}/{old_path.name}")
            if not dry:
                try:
                    _shutil.copy2(old_path, dest)
                    old_path.unlink()
                    moved += 1
                except Exception as exc:
                    print(f"  Error: {exc}", file=sys.stderr)
                    errors += 1

    _m, _e = _merge_dir_into(outdir / "comparison", bench_dir, tag, dry, "comparison")
    moved += _m
    errors += _e

    # 6. Move an existing TOP-LEVEL Comparisons/ or Merged-Replicates/ (the
    # pre-this-change location) into their new home nested under Libraries/.
    # Both _DIR_COMPS/_DIR_MERGED are now "Libraries/Batched-Compare" /
    # "Libraries/Merged-Replicates" -- an already-migrated run never has a
    # bare top-level "Comparisons"/"Merged-Replicates" dir, so this is a
    # no-op for those.
    for old_name, dest_const, label in (
        ("Comparisons", _DIR_COMPS, "Comparisons"),
        ("Merged-Replicates", _DIR_MERGED, "Merged-Replicates"),
    ):
        old_dir = outdir / old_name
        if old_dir.resolve() == (outdir / dest_const).resolve():
            continue  # already the new nested path -- nothing to do
        _m, _e = _merge_dir_into(old_dir, outdir / dest_const, tag, dry, label)
        moved += _m
        errors += _e

    # 7. Merge RunData/'s vestigial numbered dirs ('01_sample/', holding only
    # a screen_taxids.txt resume-cache file and maybe an error.log) into the
    # real non-numbered RunData/sample/ dir _SampleDirs already uses -- a
    # duplicate-directory artifact from batch.py's now-removed numbered-dir
    # scheme, found on every real batch run made before this fix.
    if run_dir.is_dir():
        for sub in sorted(run_dir.iterdir()):
            if not sub.is_dir():
                continue
            m = re.match(r"^\d+_(.+)$", sub.name)
            if not m:
                continue
            real_lib_dir = run_dir / m.group(1)
            _m, _e = _merge_dir_into(sub, real_lib_dir, tag, dry, f"{_DIR_RUNDATA}/{sub.name}")
            moved += _m
            errors += _e

    print()
    print(f"Migration {'preview' if dry else 'complete'}: {moved} item(s) moved, {errors} error(s).")
    if dry:
        print("Re-run without --dry-run to apply changes.")
    return 0 if errors == 0 else 1


def cmd_assembly_candidates(args: argparse.Namespace) -> int:
    """Assess assembly readiness for classified taxa."""
    from .assembly_readiness import get_assembly_candidates, format_candidates_table

    path = Path(args.input)

    # Find .fillet files if given a directory
    if path.is_dir():
        fillet_files = (
            list((path / "Libraries").glob("*.fillet")) +
            list(path.glob("*.fillet"))
        )
        fillet_files = list({f.resolve(): f for f in fillet_files}.values())
        if not fillet_files:
            print(f"Error: no .fillet files found in {path}", file=sys.stderr)
            return 1
        db_path = fillet_files[0]
        if len(fillet_files) > 1 and not args.sample:
            print(f"Found {len(fillet_files)} .fillet files; using {db_path.name}. "
                  f"Use --sample to select a specific sample.", file=sys.stderr)
    else:
        db_path = path

    # Parse threshold overrides: "mito.tier_a_reads=30"
    thr_overrides: dict = {}
    for item in (args.ac_thresholds or []):
        try:
            key, val = item.split("=", 1)
            gt, param = key.split(".", 1)
            thr_overrides.setdefault(gt, {})[param] = float(val)
        except Exception:
            print(f"Warning: ignoring malformed --threshold '{item}' (expected genome_type.key=value)",
                  file=sys.stderr)

    try:
        candidates = get_assembly_candidates(
            db_path=db_path,
            sample_id=args.sample,
            kingdom_filter=args.kingdom,
            min_tier=args.ac_min_tier,
            genome_type_filter=args.genome_type,
            thresholds=thr_overrides or None,
            accession_index_path=args.ac_nt_index,
        )
    except FileNotFoundError as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1

    if not candidates:
        print("No assembly candidates found at the requested coverage class.", file=sys.stderr)
        return 0

    output = format_candidates_table(candidates, fmt=args.ac_fmt)

    if args.output:
        Path(args.output).write_text(output, encoding="utf-8")
        print(f"Assembly candidates written to {args.output} ({len(candidates)} taxa)",
              file=sys.stderr)
    else:
        print(output)
    return 0


def cmd_add_gui_cache(args: argparse.Namespace) -> int:
    """Build / check the precomputed GUI caches of a .fillet (see gui_cache.py)."""
    from . import gui_cache as gc

    path = Path(args.input)
    if not path.is_file():
        print(f"Error: file not found: {path}", file=sys.stderr)
        return 1
    names = args.only or list(gc.REGISTRY)
    unknown = [n for n in names if n not in gc.REGISTRY]
    if unknown:
        print(f"Error: unknown cache(s) {unknown}; registered: {sorted(gc.REGISTRY)}", file=sys.stderr)
        return 2
    rc = 0
    if args.check:
        for n in names:
            res = gc.REGISTRY[n].check(str(path), n_taxa=args.check_taxa, sample=args.sample)
            if res["ok"]:
                print(f"[add-gui-cache] {n}: OK -- cache == live computation on {res['checked']} taxa")
            else:
                st = res.get("state", {})
                # the annotations cache is optional (it needs GenBank records fetched separately): its absence is
                # only an error when it was asked for explicitly
                if not (n == "annotations" and not args.only and res["checked"] == 0):
                    rc = 1
                if res["checked"] == 0:
                    print(f"[add-gui-cache] {n}: no valid cache to check ({st.get('state')}: {st.get('reason')})")
                else:
                    print(f"[add-gui-cache] {n}: MISMATCH on {len(res['mismatches'])} of {res['checked']} taxa")
                    for m in res["mismatches"][:20]:
                        print(f"    {m}")
        return rc

    last = {"t": 0.0}
    is_tty = sys.stderr.isatty()

    def progress(done: int, total: int, note: str) -> None:
        now = time.time()
        if done < total and now - last["t"] < (0.2 if is_tty else 10.0):
            return
        last["t"] = now
        pct = 100.0 * done / max(1, total)
        bar = "#" * int(pct / 4) + "-" * (25 - int(pct / 4))
        end = "\r" if is_tty else "\n"
        print(f"[add-gui-cache] {note}: [{bar}] {pct:5.1f}% ({done:,}/{total:,})", end=end, file=sys.stderr, flush=True)

    if getattr(args, "nice", 0):
        try:
            os.nice(int(args.nice))
        except OSError:
            pass
    opts = gc.BuildOptions(sample=args.sample, threads=max(1, args.threads), limit_reads=args.limit_reads,
                           force=args.force, dry_run=args.dry_run, inplace=args.inplace, out=args.out)
    import threading
    cancel = threading.Event()
    try:
        # W63: every payload-fed cache that is still missing is produced by ONE sequential pass (each payload decoded
        # once); topn is index-only and runs separately.
        reports = gc.build_caches(str(path), names, opts, progress, cancel)
    except KeyboardInterrupt:
        cancel.set()
        print("\n[add-gui-cache] interrupted (nothing was modified)", file=sys.stderr)
        return 130
    for rep in reports:
        if is_tty and rep.status == "built":
            print(file=sys.stderr)
        print(f"[add-gui-cache] {rep.cache}: {rep.status}: {rep.message}"
              + (f" -> {rep.out_path} ({rep.seconds:.1f}s, {rep.reads_scanned:,} read rows scanned)"
                 if rep.status == "built" else ""))
        if rep.status in ("error", "refused"):
            rc = 1
    return rc


def cmd_fetch_annotations(args: argparse.Namespace) -> int:
    """Pre-fetch GenBank annotations for a .fillet's references and (re)build its annotations cache (W65)."""
    from . import annotations_fetch as af

    path = Path(args.input)
    if not path.is_file():
        print(f"Error: file not found: {path}", file=sys.stderr)
        return 1
    try:
        mode, taxa_arg = af.parse_taxa_arg(args.taxa)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    try:
        cfg = load_config(args.config) if args.config else None
    except Exception:
        cfg = None
    st = af.settings_from_config(cfg)
    if args.cache:
        st.cache_dir = args.cache
    st.local_dirs = list(st.local_dirs) + list(args.local_dirs or [])
    if args.max_records is not None:
        st.max_records = int(args.max_records)
    st.api_key_env = args.api_key_env
    is_tty = sys.stderr.isatty()

    def progress(done: int, total: int, note: str) -> None:
        print(f"[fetch-annotations] {note}: {done}/{total}", end="\r" if is_tty else "\n", file=sys.stderr, flush=True)

    res = af.prefetch_for_fillet(str(path), st, mode=mode, taxa_arg=taxa_arg, offline=bool(args.offline),
                                 dry_run=bool(args.dry_run), workers=max(1, min(2, int(args.workers))),
                                 build_table=not args.no_table, probe=False, progress=progress)
    if is_tty:
        print(file=sys.stderr)
    summ = res["summary"]
    print(f"[fetch-annotations] references from: {res['source']}")
    print(f"[fetch-annotations] {res['line']}")
    for e in summ.errors[:5]:
        print(f"[fetch-annotations]   note: {e}", file=sys.stderr)
    return 0


def cmd_make_readme(args: argparse.Namespace) -> int:
    """(Re)generate the run-level README/INDEX/RUN_INFO for an existing run folder."""
    from . import runinfo
    run_dir = Path(args.run_dir)
    if not run_dir.is_dir():
        print(f"Error: {run_dir} is not a directory", file=sys.stderr)
        return 1
    if getattr(args, "migrate_final_names", False):
        for p in runinfo.migrate_final_names(run_dir):
            print(f"[Fillet] Wrote: {p}")
    written = runinfo.write_run_readme(
        # argv=None: sys.argv here is make-readme itself, not the run's command; any
        # previously recorded command (00_RUN_INFO.json) is preserved.
        run_dir, argv=None, status=getattr(args, "status", "finished"),
        per_sample=not getattr(args, "no_sample_readmes", False),
    )
    for p in written:
        print(f"[Fillet] Wrote: {p}")
    if not written:
        print("Error: could not write any README files (read-only folder?)", file=sys.stderr)
        return 1
    if getattr(args, "verify", False):
        vp = runinfo.write_verify(run_dir)
        print(f"[Fillet] Wrote: {vp}")
        ok, _bad, _n = runinfo.verify_run(run_dir)
        return 0 if ok else 1
    return 0


def cmd_read_fate(args: argparse.Namespace) -> int:
    """Report read fate funnel for one or more samples."""
    from .read_fate import (
        read_fate_from_sqlite, read_fate_from_outdir, format_fate_table,
        lookup_read_fate, export_all_read_fates,
    )

    path = Path(args.input)
    sample_id = getattr(args, "sample", None)

    read_id = getattr(args, "read_id", None)
    if read_id is not None:
        if not (path.is_file() and path.suffix in (".fillet", ".fltcomp", ".fltmerge", ".sqlite")):
            print(f"Error: --read-id requires a .fillet database, not {path}", file=sys.stderr)
            return 1
        results = lookup_read_fate(path, read_id)
        if not results:
            print(
                f"No record found for read_id={read_id!r}. Either it was never "
                f"classified (dropped during preprocessing -- only aggregate "
                f"counts are tracked for that stage, see `fillet read-fate {path}`), "
                f"or the read_id/sample doesn't exist in this database.",
                file=sys.stderr,
            )
            return 1
        for r in results:
            print(f"read_id:            {r['read_id']}")
            print(f"sample_id:          {r['sample_id']}")
            print(f"fate:               {r['fate']} ({r['fate_label']})")
            print(f"status:             {r['status']}")
            print(f"assigned_taxid:     {r['assigned_taxid']}")
            print(f"assigned_name:      {r['assigned_name']}")
            print(f"assigned_rank:      {r['assigned_rank']}")
            print(f"posterior:          {r['posterior']}")
            print(f"entropy:            {r['entropy']}")
            if r["excluded_by_filter"]:
                print(f"excluded_by_filter: {r['excluded_by_filter']}  "
                      f"(assigned taxon no longer appears in taxon_summary)")
            print(f"reason:             {r['reason']}")
            print()
        return 0

    export_tsv = getattr(args, "export_tsv", None)
    if export_tsv is not None:
        if not (path.is_file() and path.suffix in (".fillet", ".fltcomp", ".fltmerge", ".sqlite")):
            print(f"Error: --export-tsv requires a .fillet database, not {path}", file=sys.stderr)
            return 1
        n = export_all_read_fates(path, Path(export_tsv), sample_id=sample_id)
        print(f"Wrote fate for {n:,} reads to {export_tsv}", file=sys.stderr)
        return 0

    if getattr(args, "rebuild_ledger", False):
        from .read_ledger import rebuild_ledger

        if not path.is_dir():
            print(f"Error: --rebuild-ledger requires a batch/metagenome output "
                  f"directory, not {path}", file=sys.stderr)
            return 1
        tier = getattr(args, "ledger_tier", "compact")
        fmt = getattr(args, "ledger_format", "csv.gz")

        if sample_id:
            sample_ids = [sample_id]
        else:
            libs_dir = path / "Libraries"
            sample_ids = sorted(p.stem for p in libs_dir.glob("*.fillet")) if libs_dir.is_dir() else []
            if not sample_ids:
                print(f"Error: no samples found under {libs_dir} -- pass --sample "
                      f"explicitly if your layout differs.", file=sys.stderr)
                return 1

        rc = 0
        for sid in sample_ids:
            try:
                manifest = rebuild_ledger(path, sid, tier=tier, fmt=fmt)
                print(f"[{sid}] {manifest['n_rows']:,} rows -> {manifest['ledger_path']}"
                      f"  (recovered {manifest['recovered_adapter_remnant_drops']:,} adapter + "
                      f"{manifest['recovered_dedup_drops']:,} dedup drops retroactively)",
                      file=sys.stderr)
            except Exception as exc:
                print(f"[{sid}] FAILED: {exc}", file=sys.stderr)
                rc = 1
        return rc

    if path.is_file() and path.suffix in (".fillet", ".fltcomp", ".fltmerge", ".sqlite"):
        reports = read_fate_from_sqlite(path, sample_id=sample_id)
    elif path.is_dir():
        reports = read_fate_from_outdir(path, sample_id=sample_id)
    else:
        print(f"Error: {path} is not a .fillet file or output directory.", file=sys.stderr)
        return 1

    if not reports:
        print("No read fate data found. Run the pipeline first (pipeline_summary.json required for full detail).",
              file=sys.stderr)
        return 1

    fmt = getattr(args, "fate_fmt", "table")
    out_lines: list[str] = []

    for report in reports:
        out_lines.append(format_fate_table(report, fmt=fmt))
        if fmt == "table":
            out_lines.append("")  # blank line between samples

    output = "\n".join(out_lines)

    if args.output:
        Path(args.output).write_text(output, encoding="utf-8")
        print(f"Read fate report written to {args.output}", file=sys.stderr)
    else:
        print(output)
    return 0


def cmd_compress(args: argparse.Namespace) -> int:
    """Compress one or more Fillet databases."""
    import glob as _glob
    from .compress import (
        compress, read_metadata, detect_format, FORMATS,
    )

    inputs = []
    for pattern in args.input:
        expanded = _glob.glob(pattern)
        inputs.extend(expanded if expanded else [pattern])

    if not inputs:
        print("Error: no input files found.", file=sys.stderr)
        return 1

    # --info mode: show metadata from existing archives
    if args.info:
        for path in inputs:
            fmt = detect_format(path)
            print(f"\n{path}  [{fmt}]")
            if fmt == "zip":
                meta = read_metadata(path)
                if meta:
                    print(f"  Fillet version : {meta.get('fillet_version', '?')}")
                    print(f"  Created        : {meta.get('created_utc', '?')}")
                    print(f"  Original file  : {meta.get('original_filename', '?')}")
                    sz = meta.get('original_size_bytes', 0)
                    print(f"  Original size  : {sz / 1024**3:.2f} GB")
                    print(f"  Compressed size: {Path(path).stat().st_size / 1024**2:.0f} MB")
                    print(f"  Ratio          : {sz / max(Path(path).stat().st_size, 1):.1f}×")
                    print(f"  Samples        : {', '.join(meta.get('samples', []))}")
                    print(f"  Taxa           : {meta.get('taxon_count', '?')}")
                    print(f"  Total reads    : {meta.get('total_reads', '?'):,}" if isinstance(meta.get('total_reads'), int) else "  Total reads    : ?")
                else:
                    print("  (no metadata.json found in archive)")
            else:
                print("  (use --format zip to embed readable metadata)")
        return 0

    # Validate argument combinations
    if args.output and len(inputs) > 1:
        print("Error: --output can only be used with a single input file.", file=sys.stderr)
        return 1
    if args.output and args.outdir:
        print("Error: --output and --outdir are mutually exclusive.", file=sys.stderr)
        return 1
    if args.outdir and Path(args.outdir).exists() and not Path(args.outdir).is_dir():
        print(f"Error: --outdir exists and is not a directory: {args.outdir}", file=sys.stderr)
        return 1
    if args.compress_fmt not in FORMATS:
        print(f"Error: unknown format '{args.compress_fmt}'. Choose: {FORMATS}", file=sys.stderr)
        return 1

    ext_map = {"zip": ".zip", "zst": ".zst"}
    total = len(inputs)
    errors = 0

    for idx, src in enumerate(inputs, 1):
        if not Path(src).exists():
            print(f"  [{idx}/{total}] Error: not found: {src}", file=sys.stderr)
            errors += 1
            continue

        # Determine destination
        if args.output:
            dst = args.output
        elif args.outdir:
            Path(args.outdir).mkdir(parents=True, exist_ok=True)
            dst = str(Path(args.outdir) / (Path(src).name + ext_map[args.compress_fmt]))
        else:
            dst = src + ext_map[args.compress_fmt]

        if Path(dst).exists() and not args.overwrite:
            print(f"  [{idx}/{total}] Skip (exists): {dst}  (use --overwrite to replace)")
            continue

        src_size = Path(src).stat().st_size
        _last_pct = [0]

        def _prog(done: int, total_b: int, _idx=idx, _total=total, _src=src) -> None:
            pct = int(done / max(total_b, 1) * 100)
            if pct >= _last_pct[0] + 5:
                _last_pct[0] = pct
                print(f"\r  [{_idx}/{_total}] Compressing {Path(_src).name}  {pct:3d}%", end="", flush=True)

        print(f"  [{idx}/{total}] Compressing {Path(src).name}  ({src_size / 1024**3:.2f} GB → {args.compress_fmt}) ...", end="", flush=True)
        t0 = time.time()
        try:
            out = compress(src, dst=dst, fmt=args.compress_fmt, level=args.level, progress=_prog)
            elapsed = time.time() - t0
            out_size = Path(out).stat().st_size
            ratio = src_size / max(out_size, 1)
            print(f"\r  [{idx}/{total}] {Path(src).name}  →  {Path(out).name}  "
                  f"({src_size / 1024**3:.2f} GB → {out_size / 1024**2:.0f} MB  "
                  f"{ratio:.1f}×  in {elapsed:.1f}s)")
        except Exception as exc:
            print(f"\r  [{idx}/{total}] Error: {exc}", file=sys.stderr)
            errors += 1

    if errors:
        print(f"\n{errors} error(s) occurred.", file=sys.stderr)
        return 1
    return 0


def cmd_decompress(args: argparse.Namespace) -> int:
    """Decompress one or more compressed Fillet archives."""
    import glob as _glob
    from .compress import decompress, detect_format

    inputs = []
    for pattern in args.input:
        expanded = _glob.glob(pattern)
        inputs.extend(expanded if expanded else [pattern])

    if not inputs:
        print("Error: no input files found.", file=sys.stderr)
        return 1
    if args.output and len(inputs) > 1:
        print("Error: --output can only be used with a single input file.", file=sys.stderr)
        return 1
    if args.outdir and Path(args.outdir).exists() and not Path(args.outdir).is_dir():
        print(f"Error: --outdir exists and is not a directory: {args.outdir}", file=sys.stderr)
        return 1

    total = len(inputs)
    errors = 0

    for idx, src in enumerate(inputs, 1):
        if not Path(src).exists():
            print(f"  [{idx}/{total}] Error: not found: {src}", file=sys.stderr)
            errors += 1
            continue

        fmt = detect_format(src)
        if fmt == "unknown":
            print(f"  [{idx}/{total}] Error: unrecognised format: {src}", file=sys.stderr)
            errors += 1
            continue

        # Determine destination path
        dst_arg = args.output if (args.output and idx == 1) else None
        dst_dir = args.outdir
        if dst_dir and not dst_arg:
            # decompress() treats a non-existent `dst` as a literal FILE path
            # (compress.py's `elif os.path.isdir(dst)` check), not a directory
            # to create -- so a brand-new --outdir would make every archive in
            # this batch extract onto and overwrite the same single path. Create
            # it up front, matching cmd_compress's existing --outdir handling.
            Path(dst_dir).mkdir(parents=True, exist_ok=True)

        # Check if output would overwrite
        if dst_arg:
            dst_check = dst_arg
        else:
            from .compress import _original_name_from_archive
            name = _original_name_from_archive(src, None)
            check_dir = dst_dir if dst_dir else str(Path(src).parent)
            dst_check = str(Path(check_dir) / name)

        if Path(dst_check).exists() and not args.overwrite:
            print(f"  [{idx}/{total}] Skip (exists): {dst_check}  (use --overwrite to replace)")
            continue

        src_size = Path(src).stat().st_size
        _last_pct = [0]

        def _prog(done: int, total_b: int, _idx=idx, _total=total, _src=src) -> None:
            pct = int(done / max(total_b, 1) * 100)
            if pct >= _last_pct[0] + 5:
                _last_pct[0] = pct
                print(f"\r  [{_idx}/{_total}] Decompressing {Path(_src).name}  {pct:3d}%", end="", flush=True)

        print(f"  [{idx}/{total}] Decompressing {Path(src).name}  ({src_size / 1024**2:.0f} MB) ...", end="", flush=True)
        t0 = time.time()
        try:
            out = decompress(src, dst=dst_arg or dst_dir, progress=_prog)
            elapsed = time.time() - t0
            out_size = Path(out).stat().st_size
            print(f"\r  [{idx}/{total}] {Path(src).name}  →  {Path(out).name}  "
                  f"({src_size / 1024**2:.0f} MB → {out_size / 1024**3:.2f} GB  "
                  f"in {elapsed:.1f}s)")
        except Exception as exc:
            print(f"\r  [{idx}/{total}] Error: {exc}", file=sys.stderr)
            errors += 1

    if errors:
        print(f"\n{errors} error(s) occurred.", file=sys.stderr)
        return 1
    return 0


# Flags whose value is commonly a negative-leading compound (e.g. a southern/
# western-hemisphere coordinate pair like "-41.5,-72.3") that argparse's own
# negative-number heuristic doesn't recognize (it only matches a bare negative
# number, not a comma-separated one) -- without this, argparse treats the
# leading "-" as a new option and errors "expected one argument". Even
# FILLET_MANUAL.md's own literal --bbox example ("-130,48,-120,55") fails as
# written in the natural space-separated form; only the undiscoverable
# "--bbox=-130,48,-120,55" form works without this normalization. Handled
# generally here rather than per-flag so any future flag with the same shape
# doesn't need its own workaround.
_NEGATIVE_VALUE_FLAGS = ("--point", "--bbox")


def _normalize_negative_valued_args(argv: List[str]) -> List[str]:
    """Rewrite space-separated '--point -41.5,-72.3' into '--point=-41.5,-72.3'
    so argparse doesn't mistake the leading '-' for a new option. A no-op for
    the already-working '--point=...' form (single token, doesn't match)."""
    out: List[str] = []
    i = 0
    while i < len(argv):
        tok = argv[i]
        if tok in _NEGATIVE_VALUE_FLAGS and i + 1 < len(argv) and argv[i + 1].startswith("-"):
            out.append(f"{tok}={argv[i + 1]}")
            i += 2
            continue
        out.append(tok)
        i += 1
    return out


def _cmd_merge_alignment_stage(args: argparse.Namespace) -> int:
    """`fillet merge --stage alignment` -- pool each --input sample's
    already-aligned evidence into one new combined pseudo-sample and
    classify it once. See metagenome.merge_samples_at_alignment_stage()'s
    docstring for the full correctness rationale (shared read-ID namespacing,
    reference-DB compatibility check, routing through the real pipeline's
    own --from-stage classify entry point instead of a parallel
    reimplementation).
    """
    import json as _json

    from .metagenome import _detect_sample_info, _discover_nodes_path, merge_samples_at_alignment_stage
    from .viewer_sqlite import ViewerDB

    infos = []
    for path in args.input:
        try:
            db = ViewerDB(path)
            try:
                samples = _json.loads(db.meta().get("samples", "[]"))
            finally:
                db.close()
        except Exception as exc:
            print(f"Error: could not open {path}: {exc}", file=sys.stderr)
            return 1
        if len(samples) != 1:
            print(
                f"Error: --stage alignment requires each --input to contain exactly one "
                f"sample; {path} has {len(samples)}: {samples}. Use --stage records to "
                f"combine multi-sample databases as-is, or point --input at single-sample "
                f".fillet files (e.g. Libraries/<sample>.fillet).",
                file=sys.stderr,
            )
            return 1
        info = _detect_sample_info(path, samples[0])
        if not info.config_found:
            print(
                f"Error: no run artefacts found for {path} (sample {samples[0]!r}). Looked for "
                f"RunData/{samples[0]}/ next to the Libraries folder, then a pipeline_runtime.json "
                f"naming this sample beside the .fillet or one folder up. --stage alignment needs "
                f"the original run's MAF/query-FASTA and can't proceed without them.",
                file=sys.stderr,
            )
            return 1
        infos.append(info)

    try:
        sources = [info.to_merge_source() for info in infos]
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    nodes_path = args.nodes or _discover_nodes_path(infos)
    if not nodes_path:
        print(
            "Error: --nodes not given and could not be auto-discovered from any "
            "selected sample's own pipeline_params. Pass --nodes explicitly.",
            file=sys.stderr,
        )
        return 1

    out_path = Path(args.output)
    merged_name = out_path.stem if out_path.suffix == ".fillet" else out_path.name
    outdir = out_path.parent if str(out_path.parent) else Path(".")

    print(
        f"Merging {len(sources)} samples at the alignment stage → {args.output} "
        f"(sample_id={merged_name!r})",
        file=sys.stderr,
    )
    try:
        result = merge_samples_at_alignment_stage(
            sources, merged_name, outdir, nodes_path=nodes_path, names_path=args.names,
            threads=getattr(args, "threads", _DEFAULT_THREADS), verbose=True,
            output_path=out_path, overwrite=getattr(args, "overwrite", False),
            allow_mixed_settings=getattr(args, "allow_mixed_settings", False),
            settings_from=getattr(args, "settings_from", None),
        )
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    return _report_stage_merge_result(result, merged_name)


def _report_stage_merge_result(result: Dict[str, Any], merged_name: str) -> int:
    """Report where a stage merge's .fillet really is -- and fail if it is
    not there, rather than announcing a path nothing was written to."""
    written = result.get("fillet_path")
    if not written or not Path(written).exists():
        print(
            f"Error: the merge finished but no merged database was found"
            f"{' at ' + str(written) if written else ''}.",
            file=sys.stderr,
        )
        return 1
    print(f"Done. Merged sample {merged_name!r} written to {written}", file=sys.stderr)
    if result.get("merge_work_dir"):
        print(f"Merge working files (merged MAF/FASTA, logs): {result['merge_work_dir']}", file=sys.stderr)
    return 0


def _cmd_merge_screening_stage(args: argparse.Namespace) -> int:
    """`fillet merge --stage screening` -- pool each --input sample's
    already-preprocessed (but not yet screened) query FASTA into one new
    combined pseudo-sample and screen+align+classify it once. See
    metagenome.merge_samples_at_screening_stage()'s docstring for the full
    correctness rationale (shared read-ID namespacing, routing through the
    real pipeline's own --from-stage screen entry point instead of a
    parallel reimplementation).
    """
    import json as _json

    from .metagenome import _detect_sample_info, _discover_nodes_path, merge_samples_at_screening_stage
    from .viewer_sqlite import ViewerDB

    infos = []
    for path in args.input:
        try:
            db = ViewerDB(path)
            try:
                samples = _json.loads(db.meta().get("samples", "[]"))
            finally:
                db.close()
        except Exception as exc:
            print(f"Error: could not open {path}: {exc}", file=sys.stderr)
            return 1
        if len(samples) != 1:
            print(
                f"Error: --stage screening requires each --input to contain exactly one "
                f"sample; {path} has {len(samples)}: {samples}. Use --stage records to "
                f"combine multi-sample databases as-is, or point --input at single-sample "
                f".fillet files (e.g. Libraries/<sample>.fillet).",
                file=sys.stderr,
            )
            return 1
        info = _detect_sample_info(path, samples[0])
        if not info.config_found:
            print(
                f"Error: no run artefacts found for {path} (sample {samples[0]!r}). Looked for "
                f"RunData/{samples[0]}/ next to the Libraries folder, then a pipeline_runtime.json "
                f"naming this sample beside the .fillet or one folder up. --stage screening needs "
                f"the original run's preprocessed query and can't proceed without it.",
                file=sys.stderr,
            )
            return 1
        infos.append(info)

    try:
        sources = [info.to_screening_merge_source() for info in infos]
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    nodes_path = args.nodes or _discover_nodes_path(infos)
    if not nodes_path:
        print(
            "Error: --nodes not given and could not be auto-discovered from any "
            "selected sample's own pipeline_params. Pass --nodes explicitly.",
            file=sys.stderr,
        )
        return 1

    # --kraken-db/--blast-db-dir win when given; otherwise each source's own
    # recorded value is inherited (and a disagreement between sources refused)
    # inside merge_samples_at_screening_stage().
    kraken_db = args.kraken_db
    blast_db_dir = args.blast_db_dir

    out_path = Path(args.output)
    merged_name = out_path.stem if out_path.suffix == ".fillet" else out_path.name
    outdir = out_path.parent if str(out_path.parent) else Path(".")

    print(
        f"Merging {len(sources)} samples at the screening stage → {args.output} "
        f"(sample_id={merged_name!r})",
        file=sys.stderr,
    )
    try:
        result = merge_samples_at_screening_stage(
            sources, merged_name, outdir, nodes_path=nodes_path, names_path=args.names,
            kraken_db=kraken_db, blast_db_dir=blast_db_dir,
            threads=getattr(args, "threads", _DEFAULT_THREADS), verbose=True,
            output_path=out_path, overwrite=getattr(args, "overwrite", False),
            allow_mixed_settings=getattr(args, "allow_mixed_settings", False),
            settings_from=getattr(args, "settings_from", None),
        )
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    return _report_stage_merge_result(result, merged_name)


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    if argv is None:
        argv = sys.argv[1:]
    args = parser.parse_args(_normalize_negative_valued_args(list(argv)))
    if args.cmd == "classify":
        return cmd_classify(args)
    if args.cmd == "view":
        return cmd_view(args)
    if args.cmd == "init":
        return cmd_init(args)
    if args.cmd == "run-align":
        return cmd_run_align(args)
    if args.cmd == "run-blast":
        return cmd_run_blast(args)
    if args.cmd == "workflow":
        return cmd_workflow(args)
    if args.cmd == "metagenome":
        return cmd_metagenome(args)
    if args.cmd == "batch-metagenome":
        return cmd_batch_metagenome(args)
    if args.cmd == "deconvolve":
        return cmd_deconvolve(args)
    if args.cmd == "plausibility":
        return cmd_plausibility(args)
    if args.cmd == "batch":
        return cmd_batch(args)
    if args.cmd == "serve-viewer":
        serve_viewer(args.db, host=args.host, port=args.port)
        return 0
    if args.cmd == "gui":
        from .gui.app import main as gui_main
        return gui_main(db_path=getattr(args, "db", None))
    if args.cmd == "build-db":
        return cmd_build_db(args)
    if args.cmd == "batch-status":
        return cmd_batch_status(args)
    if args.cmd == "plot":
        return cmd_plot(args)
    if args.cmd == "update-taxonomy":
        return cmd_update_taxonomy(args)
    if args.cmd == "build-nt-index":
        from .dbfetch import build_nt_index_standalone
        out = build_nt_index_standalone(
            blast_db_dir=args.blast_db_dir,
            output_path=args.output,
            verbose=True,
        )
        print(f"NT accession index written: {out}", file=__import__("sys").stderr)
        return 0
    if args.cmd == "check-db":
        return cmd_check_db(args)
    if args.cmd == "download-nt":
        return cmd_download_nt(args)
    if args.cmd == "build-kraken-db":
        return cmd_build_kraken_db(args)
    if args.cmd == "build-palaeo-db":
        return cmd_build_palaeo_db(args)
    if args.cmd == "assembly-candidates":
        return cmd_assembly_candidates(args)
    if args.cmd == "add-gui-cache":
        return cmd_add_gui_cache(args)
    if args.cmd == "fetch-annotations":
        return cmd_fetch_annotations(args)
    if args.cmd == "read-fate":
        return cmd_read_fate(args)
    if args.cmd == "make-readme":
        return cmd_make_readme(args)
    if args.cmd == "compress":
        return cmd_compress(args)
    if args.cmd == "decompress":
        return cmd_decompress(args)
    if args.cmd == "export-unassigned":
        return cmd_export_unassigned(args)
    if args.cmd == "supplementary-report":
        return cmd_supplementary_report(args)
    if args.cmd == "auth-overview":
        return cmd_auth_overview(args)
    if args.cmd == "score-simulation":
        return cmd_score_simulation(args)
    if args.cmd == "bait-eval":
        return cmd_bait_eval(args)
    if args.cmd == "bait-eval-rescore":
        return cmd_bait_eval_rescore(args)
    if args.cmd == "versions":
        return cmd_versions(args)
    if args.cmd == "migrate-output":
        return cmd_migrate_output(args)
    if args.cmd == "run":
        from .wizard.runner import run_main
        return run_main(args)
    if args.cmd == "wizard":
        from .wizard.runner import wizard_main
        return wizard_main(args)
    if args.cmd == "db":
        from .dbcli import run_db
        return run_db(args)
    if args.cmd == "merge":
        from .viewer_sqlite import merge_viewer_dbs
        if len(args.input) < 2:
            print("Error: --input requires at least two databases.", file=__import__("sys").stderr)
            return 1
        _out_resolved = Path(args.output).resolve()
        _in_resolved = [Path(p).resolve() for p in args.input]
        if _out_resolved in _in_resolved:
            print(
                f"Error: --output ({args.output}) is the same file as one of the --input "
                f"databases. merge_viewer_dbs() deletes --output before reading any input, "
                f"so this would destroy that source database. Choose a different --output path.",
                file=__import__("sys").stderr,
            )
            return 1
        if _out_resolved.exists() and not getattr(args, "overwrite", False):
            print(
                f"Error: --output ({args.output}) already exists. Use --overwrite to replace it.",
                file=__import__("sys").stderr,
            )
            return 1
        if getattr(args, "stage", "records") == "alignment":
            return _cmd_merge_alignment_stage(args)
        if getattr(args, "stage", "records") == "screening":
            return _cmd_merge_screening_stage(args)
        print(f"Merging {len(args.input)} databases → {args.output}", file=__import__("sys").stderr)
        result = merge_viewer_dbs(
            args.input, args.output,
            select_samples=getattr(args, "select_samples", None),
            exclude_samples=getattr(args, "exclude_samples", None),
        )
        print(
            f"Done. {result['n_sources']} sources · "
            f"{len(result['samples'])} samples: {', '.join(result['samples'])}",
            file=__import__("sys").stderr,
        )
        if result["conflicts"]:
            print(
                f"Warning: {len(result['conflicts'])} duplicate sample(s) skipped "
                f"(first occurrence kept): {', '.join(result['conflicts'])}",
                file=__import__("sys").stderr,
            )
        return 0
    parser.print_help()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
