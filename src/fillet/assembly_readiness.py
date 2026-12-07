"""Assembly readiness assessment — identifies organisms with sufficient coverage
to warrant reference-mapped or de novo genome assembly.

Core concept
------------
Fillet's classified reads are a conservative diagnostic subset of the reads
that would actually map to a reference (conserved regions are LCA-elevated, not
called at species level). Assembly viability thresholds are therefore applied to
the Fillet metrics with genome-type-specific correction factors.

Correction factors (diagnostic read → total mappable read estimate), empirically
derived from simulated-read benchmarks measuring sim_reads / fillet_direct_reads
for well-classified true-positive taxa (direct_reads ≥ 100, stack_concentration <
0.5) across a multi-kingdom set of ground-truth taxa spanning bacteria, animals,
and plants:
  Mitogenome:   ×2.0  median ~2.0x for animals
  Chloroplast:  ×3.0  limited data (one plant data point at 7.5x);
                       3.0x is conservative given complex cpDNA repeat structure
  Bacteria:     ×2.5  median ~1.3x for well-classified bacteria,
                       upper-quartile ~2.2x; 2.5x adds buffer for preprocessing losses
                       (taxa with unusually high within-genus conservation excluded
                       as outliers)
  Nuclear:      ×7.0  rough estimate only; highly variable (20-1000x range —
                       most nuclear reads are LCA-elevated and assembly
                       viability is driven by db coverage, not correction factor alone)

Coverage classes A-D (redefined 2026-11-25; display/export only -- no classification step reads them; not the T1-T6 evidence tiers)
-----
Computed from the EXACT base-level depth of the taxon's primary reference
(coarse_coverage.assembly_tier), using all of the taxon's directly-assigned reads:
  A — >=80% of the reference sequence covered at >=3x depth
  B — >=80% of the reference at >=1x, or >=50% at >=3x (not A)
  C — >=50% of the reference at >=1x (not A/B)
  D — <50% of the reference covered at >=1x (not a candidate)
  ? — coverage not evaluated (too few reads / no coordinates)
The earlier read-count / window / stack-concentration grade is kept in
AssemblyCandidate.legacy_tier for reference only.
  COMPETITIVE — Multiple species in same genus, both class A/B, high conflict rate.
                Do not assemble independently; competitive-map first.

Database scope limitation
-------------------------
Viability can only be assessed for genome types that are in the LAST database.
For example, if `ref_mode=organelles`, nuclear assembly viability CANNOT be
estimated. This is flagged explicitly in `AssemblyCandidate.db_scope_note`.

Public API
----------
  get_assembly_candidates(db_path, ...)  → list[AssemblyCandidate]
  format_candidates_table(candidates)    → str
  TIER_DESCRIPTIONS                      — human-readable tier labels
"""
from __future__ import annotations

import json
import sqlite3
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple


class LoadCancelled(Exception):
    """Raised when a caller-supplied ``cancel_check`` asks a load to stop (W56)."""

from .coarse_coverage import _sweep_cumulative, assembly_tier, assembly_tier_criterion

# Taxa with fewer direct reads than this are not scanned for per-reference coverage (they cannot
# reach class A/B on any reference longer than a few hundred bp); their tier is "?".
MIN_COV_READS = 10

__all__ = [
    "AssemblyCandidate",
    "SiblingAlternative",
    "CompetitiveGroup",
    "get_assembly_candidates",
    "get_lineage_assembly_stats",
    "assess_candidates_from_summaries",
    "format_candidates_table",
    "TIER_DESCRIPTIONS",
    "GENOME_TYPE_SIZES",
    "CORRECTION_FACTORS",
    "DEFAULT_THRESHOLDS",
    "SPECIES_OR_BELOW_RANKS",
]

# ── Constants ──────────────────────────────────────────────────────────────────

TIER_DESCRIPTIONS: Dict[str, str] = {
    "A":           "Assembly candidate — >=80% of reference covered at >=3x",
    "B":           "Partial — >=80% at >=1x or >=50% at >=3x",
    "C":           "Low coverage — >=50% at >=1x",
    "D":           "Not a candidate — <50% of reference covered at >=1x",
    "COMPETITIVE": "Cross-mapping risk — competitive-map multiple references first",
    "?":           "Insufficient data to assess",
}

# Approximate reference genome sizes (bp) used when accession index unavailable.
# These inform the denominator for breadth% and depth estimates.
GENOME_TYPE_SIZES: Dict[str, int] = {
    "mito_mammal":      16_500,
    "mito_bird":        16_800,
    "mito_fish":        16_600,
    "mito_insect":      15_800,
    "mito_default":     16_500,
    "chloroplast":     155_000,
    "bacteria":      4_000_000,
    "nuclear_mammal": 2_500_000_000,
    "nuclear_bird":   1_200_000_000,
    "nuclear_plant":    500_000_000,
    "nuclear_default": 2_000_000_000,
}

# Diagnostic-read → mappable-read correction factors (per genome type).
# A correction of 2.5 means: (direct Fillet reads) × 2.5 ≈ reads that would
# map if you aligned all preprocessed reads directly against the reference.
CORRECTION_FACTORS: Dict[str, float] = {
    "mito":        2.0,   # empirical median 2.0x for animal taxa
    "chloroplast": 3.0,   # limited data; kept conservative
    "bacteria":    2.5,   # empirical median 1.3x; 2.5x includes preprocessing buffer
    "nuclear":     7.0,   # rough estimate; highly variable (20-1000x range observed)
}

DEFAULT_THRESHOLDS: Dict[str, Dict[str, object]] = {
    "mito": {
        "tier_a_reads": 50,   "tier_a_windows": 8,   "tier_a_stk": 0.50,
        "tier_b_reads": 15,   "tier_b_windows": 3,   "tier_b_stk": 0.75,
        "tier_d_depth": 20.0, "tier_d_breadth": 0.80,
    },
    "chloroplast": {
        "tier_a_reads": 100,  "tier_a_windows": 25,  "tier_a_stk": 0.50,
        "tier_b_reads": 30,   "tier_b_windows": 6,   "tier_b_stk": 0.75,
        "tier_d_depth": 20.0, "tier_d_breadth": 0.80,
    },
    "bacteria": {
        "tier_a_reads": 200,  "tier_a_windows": 30,  "tier_a_stk": 0.30,
        "tier_b_reads": 50,   "tier_b_windows": 8,   "tier_b_stk": 0.60,
        "tier_d_depth": 20.0, "tier_d_breadth": 0.70,
    },
    "nuclear": {
        "tier_a_reads": 500,  "tier_a_windows": 50,  "tier_a_stk": 0.20,
        "tier_b_reads": 150,  "tier_b_windows": 15,  "tier_b_stk": 0.40,
        "tier_d_depth": 30.0, "tier_d_breadth": 0.50,
    },
}

# Competitive mapping trigger
COMPETITIVE_CONFLICT_THRESHOLD = 0.30
COMPETITIVE_MIN_TIER = {"A", "B"}

# ── Data classes ───────────────────────────────────────────────────────────────

@dataclass
class SiblingAlternative:
    taxon_id: str
    taxon_name: str
    direct_reads: int
    best_accession: Optional[str]
    note: str = ""


@dataclass
class CompetitiveGroup:
    genus_taxid: str
    genus_name: str
    species: List[Tuple[str, str, int]]   # [(taxid, name, reads), ...]
    conflict_fraction: float
    note: str = ""


@dataclass
class AssemblyCandidate:
    sample_id: str
    taxon_id: str
    taxon_name: str
    taxon_rank: str
    kingdom: str                         # "animals" | "plants" | "bacteria" | "fungi" | "other"
    genome_type: str                     # "mito" | "chloroplast" | "bacteria" | "nuclear" | "unknown"
    ref_mode: str                        # ref_mode from pipeline_params

    # Raw Fillet metrics
    direct_reads: int
    n_covered_windows: int
    mean_windows_per_ref: float
    stack_concentration: float
    composite_authenticity: float
    direct_conflicted_fraction: float

    # Derived estimates
    est_mappable_reads: float
    est_depth: float
    est_breadth_pct: float
    ref_genome_size_bp: int

    # Tier assignment
    tier: str                            # "A" | "B" | "C" | "D" | "COMPETITIVE" | "?"
    tier_reason: str

    # Reference accessions
    primary_accession: Optional[str]
    primary_accession_name: Optional[str]
    alt_accessions: List[str] = field(default_factory=list)
    sibling_alternatives: List[SiblingAlternative] = field(default_factory=list)
    competitive_flag: bool = False
    competitive_group: Optional[CompetitiveGroup] = None

    # Scope awareness
    db_scope_note: str = ""              # e.g. "DB built in organelles mode; nuclear not assessed"
    assembly_notes: str = ""

    # Exact base-level coverage of the primary reference (all direct reads); None = not evaluated
    cov_ge1: Optional[float] = None      # fraction of reference bases at >= 1x
    cov_ge3: Optional[float] = None      # fraction of reference bases at >= 3x
    cov_ref_len: Optional[int] = None    # length of the primary reference (bp)
    legacy_tier: str = ""                # old read-count/window/stack tier (reference only)


# ── Public API ─────────────────────────────────────────────────────────────────

# Ranks at or below species -- used by get_assembly_candidates(species_only=True)
# to exclude genus/family/order/clade-level rows (e.g. "lamiids") that only
# ever showed up because `summary` stores an independent row for every rank
# an LCA call landed on, not because they're genuine assembly candidates.
SPECIES_OR_BELOW_RANKS = {"species", "subspecies", "strain", "varietas", "forma"}


def get_assembly_candidates(
    db_path: str | Path,
    sample_id: Optional[str] = None,
    kingdom_filter: Optional[str] = None,
    min_tier: str = "B",
    genome_type_filter: Optional[str] = None,
    thresholds: Optional[Dict] = None,
    accession_index_path: Optional[str | Path] = None,
    species_only: bool = False,
    cancel_check: Optional[Callable[[], bool]] = None,
    progress_cb: Optional[Callable[[int, int, str], None]] = None,
    row_cb: Optional[Callable[[List[AssemblyCandidate], str], None]] = None,
    use_cache: bool = True,
    cache_info: Optional[Dict] = None,
) -> List[AssemblyCandidate]:
    """Compute assembly readiness for all taxa in a .fillet database.

    use_cache           : W59. When the file (or its ``<file>.guicache`` sidecar) carries a valid
                          precomputed ``assembly_candidates`` table the reference accession and exact
                          coverage come from it (instant, indexed) instead of scanning read_assignment.
                          The result is identical to the lazy path.  ``cache_info`` (a dict, optional) is
                          filled with the cache state (``state``/``where``/``rows``/``reason``).
    progress_cb         : lazy path only: ``progress_cb(done, total, note)`` after each taxon.
    row_cb              : lazy path only: ``row_cb(candidates, stage)`` streams rows -- stage
                          "provisional" (all taxa at once, from the summary table alone) then "refined"
                          (batches, in descending direct-read order, once the taxon's accession and
                          coverage are known).  The returned list is still the complete final result.

    cancel_check        : optional callable polled during SQL execution (every ~10k VM
                          steps) and between stages; when it returns True the load is
                          interrupted and LoadCancelled is raised (W56: lets a superseded
                          GUI load stop promptly instead of scanning a multi-GB file).

    Parameters
    ----------
    db_path             : Path to .fillet / .viewer.sqlite database.
    sample_id           : Restrict to one sample (default: first sample found).
    kingdom_filter      : One of "animals", "plants", "bacteria", "fungi", "archaea".
    min_tier            : Minimum tier to include (A, B, C, D). Default "B".
    genome_type_filter  : One of "mito", "chloroplast", "bacteria", "nuclear".
    thresholds          : Override DEFAULT_THRESHOLDS (nested dict, same structure).
    accession_index_path: Path to nt_accession_index.tsv.gz for precise genome sizes.
    species_only        : Exclude genus/family/order/clade-level rows (e.g. "lamiids") --
                          `summary` has one row per rank an LCA call ever landed on, so
                          without this filter non-species candidates leak into the list.

    Returns list of AssemblyCandidate sorted by (tier, -direct_reads).
    """
    db_path = Path(db_path)
    if not db_path.exists():
        raise FileNotFoundError(f"Database not found: {db_path}")

    thr = _merge_thresholds(thresholds)

    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row

    def _chk() -> None:
        if cancel_check is not None and cancel_check():
            raise LoadCancelled()

    if cancel_check is not None:
        con.set_progress_handler(lambda: 1 if cancel_check() else 0, 10000)

    try:
        # Determine sample
        if sample_id is None:
            row = con.execute("SELECT DISTINCT sample_id FROM summary LIMIT 1").fetchone()
            sample_id = row[0] if row else None
        if sample_id is None:
            return []

        # Read pipeline params to determine ref_mode
        ref_mode = _get_ref_mode(con)

        # Read taxonomy
        taxon_map = _load_taxon_map(con)  # {taxid: (name, rank, parent_taxid)}

        # Read taxon summaries
        rows = con.execute(
            "SELECT taxid, metrics_json FROM summary WHERE sample_id=?",
            (sample_id,),
        ).fetchall()

        # Load accession index if provided
        acc_sizes = _load_accession_sizes(accession_index_path) if accession_index_path else {}

        parsed = [(row["taxid"], json.loads(row["metrics_json"])) for row in rows]
        filters = dict(species_only=species_only, kingdom_filter=kingdom_filter,
                       genome_type_filter=genome_type_filter, min_tier=min_tier)

        # W59: precomputed cache (in the file or its sidecar) -> no read_assignment scan at all.
        state = None
        if use_cache:
            try:
                from . import gui_cache as _gc
                state = _gc.cache_state(con, db_path)
            except Exception:
                state = None
        if cache_info is not None:
            cache_info.clear()
            cache_info.update(state or {"state": "absent", "where": None, "schema": None, "rows": 0,
                                        "reason": "cache disabled" if not use_cache else "unavailable"})
        if state and state.get("state") == "present":
            from . import gui_cache as _gc
            prim = _gc.cached_primary_rows(con, state["schema"], sample_id)
            primary_accs = {t: r["accession"] for t, r in prim.items()}
            primary_covs = _covs_from_cache_rows(prim, parsed)
            _chk()
            return _candidates_for_sample(sample_id, parsed, taxon_map, ref_mode, thr, acc_sizes,
                                          primary_accs, primary_covs, **filters)

        # Lazy path (no cache): per taxon, descending direct reads, with streaming + progress (W59).
        # Primary reference accession per taxon (most-common best_subject_id among this taxon's
        # directly-assigned reads) -- see _load_primary_accessions().
        def _reads_of(m: Dict) -> int:
            return int(m.get("direct_weighted_reads", 0) or m.get("direct_hard_reads", 0) or 0)

        def _has_stored_cov(m: Dict) -> bool:
            return m.get("coarse_cov_ge3") is not None and float(m["coarse_cov_ge3"]) >= 0.0

        taxon_map_ = taxon_map
        # Streamed rows ignore the min-tier filter (pending rows are tier "?" until their coverage is read;
        # the receiver applies its own filters) -- the RETURNED list still honours every filter.
        sfilters = dict(filters, min_tier="?")
        if row_cb is not None:
            prov = []
            for taxid_, metrics in parsed:
                c = _assess_taxon(taxid=taxid_, metrics=metrics, taxon_map=taxon_map_, sample_id=sample_id,
                                  ref_mode=ref_mode, thr=thr, acc_sizes=acc_sizes,
                                  primary_acc=None, primary_cov=None)
                if c is not None and _passes_filters(c, **sfilters):
                    prov.append(c)
            prov.sort(key=lambda c: -c.direct_reads)
            row_cb(prov, "provisional")
        order = sorted(parsed, key=lambda tm: -_reads_of(tm[1]))
        primary_accs: Dict[str, str] = {}
        primary_covs: Dict[str, Tuple[float, float, int]] = {}
        batch: List[AssemblyCandidate] = []
        for i, (taxid_, metrics) in enumerate(order):
            _chk()
            acc = _primary_accession_for_taxon(con, sample_id, taxid_)
            _chk()  # an interrupted query is swallowed as OperationalError inside the loader
            cov = None
            if acc:
                primary_accs[taxid_] = acc
                if not _has_stored_cov(metrics):
                    cov = _load_primary_coverage(con, sample_id, {taxid_: acc},
                                                 {taxid_: _reads_of(metrics)}).get(taxid_)
                    _chk()
                    if cov is not None:
                        primary_covs[taxid_] = cov
            if row_cb is not None:
                c = _assess_taxon(taxid=taxid_, metrics=metrics, taxon_map=taxon_map_, sample_id=sample_id,
                                  ref_mode=ref_mode, thr=thr, acc_sizes=acc_sizes, primary_acc=acc, primary_cov=cov)
                if c is not None and _passes_filters(c, **sfilters):
                    batch.append(c)
                if len(batch) >= 10 or i + 1 == len(order):
                    if batch:
                        row_cb(list(batch), "refined")
                    batch = []
            if progress_cb is not None:
                progress_cb(i + 1, len(order), "reading references")
        return _candidates_for_sample(sample_id, parsed, taxon_map, ref_mode, thr, acc_sizes,
                                      primary_accs, primary_covs, **filters)

    finally:
        con.close()


def get_lineage_assembly_stats(
    db_path: str | Path,
    taxid: str,
    sample_id: Optional[str] = None,
    thresholds: Optional[Dict] = None,
    accession_index_path: Optional[str | Path] = None,
) -> Dict[str, Optional[AssemblyCandidate]]:
    """Genus/family-level read+coverage stats for a species-level candidate's
    expandable sub-rows in the GUI.

    `summary` already stores an independent metrics row at EVERY rank an LCA
    call ever landed on (species, genus, family, ...) -- that's exactly why
    get_assembly_candidates() needs species_only filtering to exclude
    non-species rows. This reuses those same rows to answer "what does
    this species' genus/family ancestor look like as its own candidate",
    without any new aggregation: just walk to the ancestor taxid and look up
    its own summary row, if one exists (an ancestor with NO reads directly
    assigned to it -- e.g. it was never itself an LCA call -- returns None).

    Returns {"genus": AssemblyCandidate | None, "family": AssemblyCandidate | None}.
    """
    db_path = Path(db_path)
    if not db_path.exists():
        raise FileNotFoundError(f"Database not found: {db_path}")

    thr = _merge_thresholds(thresholds)
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    try:
        if sample_id is None:
            row = con.execute("SELECT DISTINCT sample_id FROM summary LIMIT 1").fetchone()
            sample_id = row[0] if row else None
        if sample_id is None:
            return {"genus": None, "family": None}

        ref_mode = _get_ref_mode(con)
        taxon_map = _load_taxon_map(con)
        acc_sizes = _load_accession_sizes(accession_index_path) if accession_index_path else {}
        # W59: per-taxon lookups only (cache when present, else indexed per-taxon queries) -- never a
        # whole-sample scan just to expand one row.
        try:
            from . import gui_cache as _gc
            _state = _gc.cache_state(con, db_path)
        except Exception:
            _state = {"state": "absent"}

        result: Dict[str, Optional[AssemblyCandidate]] = {"genus": None, "family": None}
        ancestor_taxids = {
            "genus": _get_genus_taxid(taxid, taxon_map),
            "family": _get_family_taxid(taxid, taxon_map),
        }
        for level, atid in ancestor_taxids.items():
            if not atid or atid == taxid:
                continue
            row = con.execute(
                "SELECT metrics_json FROM summary WHERE taxid=? AND sample_id=?",
                (atid, sample_id),
            ).fetchone()
            if row is None:
                continue
            metrics = json.loads(row["metrics_json"])
            if _state.get("state") == "present":
                _prow = _gc.cached_primary_rows(con, _state["schema"], sample_id, taxids=[atid])
                _acc = _prow[atid]["accession"] if atid in _prow else None
                _cov = _covs_from_cache_rows(_prow, [(atid, metrics)]).get(atid)
            else:
                _acc = _primary_accession_for_taxon(con, sample_id, atid)
                _cov = _load_primary_coverage(
                    con, sample_id, {atid: _acc} if _acc else {},
                    {atid: int(metrics.get("direct_weighted_reads", 0)
                               or metrics.get("direct_hard_reads", 0) or 0)}).get(atid)
            cand = _assess_taxon(
                taxid=atid, metrics=metrics, taxon_map=taxon_map, sample_id=sample_id,
                ref_mode=ref_mode, thr=thr, acc_sizes=acc_sizes,
                primary_acc=_acc, primary_cov=_cov,
            )
            result[level] = cand
        return result
    finally:
        con.close()


class _LiveTaxonomyAdapter:
    """Duck-types the {taxid: (name, rank, parent_taxid)} dict that
    _kingdom_from_taxon_map()/_get_genus_taxid()/_assess_taxon() expect, backed
    by a live Taxonomy object (taxonomy.py) instead of rows read back from a
    .fillet SQLite file. Lets in-process callers (e.g. damage_plots.py, during
    the same run that produces `summaries`, before any .fillet file exists)
    reuse the exact same tiering logic as get_assembly_candidates().
    """

    def __init__(self, taxonomy) -> None:
        self._tax = taxonomy

    def get(self, taxid, default=None):
        if not self._tax.exists(taxid):
            return default
        return (self._tax.name(taxid), self._tax.rank(taxid), self._tax.parent(taxid))


def _primary_accessions_from_assignments(assignments) -> Dict[str, str]:
    """In-memory equivalent of _load_primary_accessions() for callers that
    already hold a List[ReadAssignment] in process (ReadAssignment.best_subject_id
    is a flat field here, unlike the SQLite path's payload_json blob)."""
    from collections import Counter

    counts: Dict[str, Counter] = {}
    for a in assignments:
        if not a.assigned_taxid or a.assigned_taxid == "0":
            continue
        acc = getattr(a, "best_subject_id", "") or ""
        if acc:
            counts.setdefault(a.assigned_taxid, Counter())[acc] += 1
    return {taxid: _pick_primary(ctr) for taxid, ctr in counts.items() if ctr}


def _coverage_from_assignments(assignments, primary_accs: Dict[str, str]
                               ) -> Dict[str, Tuple[float, float, int]]:
    """In-memory equivalent of _load_primary_coverage(): exact >=1x/>=3x fractions of each
    taxon's primary reference from ALL its directly-assigned reads."""
    ivs: Dict[str, list] = {}
    slens: Dict[str, int] = {}
    for a in assignments:
        t = a.assigned_taxid
        if not t or t == "0" or primary_accs.get(t) != getattr(a, "best_subject_id", None):
            continue
        s0, s1, sl = a.best_sstart, a.best_send, a.best_slen
        if s0 is None or s1 is None or not sl:
            continue
        ivs.setdefault(t, []).append((min(int(s0), int(s1)), max(int(s0), int(s1))))
        slens[t] = max(slens.get(t, 0), int(sl))
    out = {}
    for t, v in ivs.items():
        if len(v) < MIN_COV_READS:
            continue
        cov = _coverage_from_intervals(v, slens[t])
        if cov is not None:
            out[t] = cov
    return out


def assess_candidates_from_summaries(
    summaries: List,
    taxonomy,
    ref_mode: str = "",
    thresholds: Optional[Dict] = None,
    assignments: Optional[List] = None,
    species_only: bool = False,
) -> List[AssemblyCandidate]:
    """In-process equivalent of get_assembly_candidates() that works directly
    off a pipeline run's live TaxonSummary objects, without requiring a
    .fillet SQLite file to already exist.

    TaxonSummary's own field names (direct_weighted_reads, n_covered_windows,
    stack_concentration, composite_authenticity, direct_conflicted_fraction,
    median_frag_len, ...) are identical to the metrics_json keys _assess_taxon()
    reads from the SQLite path, so dataclasses.asdict(summary) is a drop-in
    `metrics` dict for that same function -- no duplicated tiering logic.

    species_only mirrors get_assembly_candidates(species_only=...): `summaries`
    carries one independent row per rank an LCA call ever landed on (species,
    genus, family, ...), so without this filter non-species rows (e.g. a
    genus/family-level LCA collapse) leak into the candidate list exactly as
    they did for the SQLite-backed path before that filter existed.
    """
    import dataclasses

    thr = _merge_thresholds(thresholds)
    taxon_map = _LiveTaxonomyAdapter(taxonomy)
    primary_accs = _primary_accessions_from_assignments(assignments) if assignments else {}
    primary_covs = _coverage_from_assignments(assignments, primary_accs) if assignments else {}

    candidates: List[AssemblyCandidate] = []
    for s in summaries:
        metrics = dataclasses.asdict(s)
        cand = _assess_taxon(
            taxid=s.taxid,
            metrics=metrics,
            taxon_map=taxon_map,
            sample_id=s.sample_id,
            ref_mode=ref_mode,
            thr=thr,
            acc_sizes={},
            primary_acc=primary_accs.get(s.taxid),
            primary_cov=primary_covs.get(s.taxid),
        )
        if cand is None:
            continue
        if species_only and cand.taxon_rank not in SPECIES_OR_BELOW_RANKS:
            continue
        candidates.append(cand)

    _detect_competitive(candidates, taxon_map)

    _tier_order = {"A": 0, "B": 1, "C": 2, "D": 3, "COMPETITIVE": 4, "?": 5}
    candidates.sort(key=lambda c: (_tier_order.get(c.tier, 6), -c.direct_reads))
    return candidates


def format_candidates_table(
    candidates: List[AssemblyCandidate],
    fmt: str = "table",
) -> str:
    """Format assembly candidates as a human-readable table, TSV, or JSON."""
    if fmt == "json":
        import dataclasses
        return json.dumps([dataclasses.asdict(c) for c in candidates], indent=2)

    if fmt == "tsv":
        headers = [
            "sample_id", "taxon_name", "taxon_id", "kingdom", "genome_type",
            "tier", "direct_reads", "est_mappable_reads", "est_depth_x",
            "est_breadth_pct", "n_covered_windows", "stack_concentration",
            "composite_authenticity", "primary_accession",
            "frac_ref_ge1x", "frac_ref_ge3x", "ref_len_bp", "legacy_tier",
            "alt_accessions", "sibling_alternatives",
            "competitive_flag", "db_scope_note", "assembly_notes", "tier_reason",
        ]
        rows = ["\t".join(headers)]
        for c in candidates:
            rows.append("\t".join(str(v) for v in [
                c.sample_id, c.taxon_name, c.taxon_id, c.kingdom, c.genome_type,
                c.tier, c.direct_reads, f"{c.est_mappable_reads:.0f}",
                f"{c.est_depth:.1f}", f"{c.est_breadth_pct:.1f}",
                c.n_covered_windows, f"{c.stack_concentration:.3f}",
                f"{c.composite_authenticity:.3f}",
                c.primary_accession or "",
                "" if c.cov_ge1 is None else f"{c.cov_ge1:.4f}",
                "" if c.cov_ge3 is None else f"{c.cov_ge3:.4f}",
                c.cov_ref_len or "", c.legacy_tier,
                ";".join(c.alt_accessions),
                ";".join(f"{s.taxon_name}({s.direct_reads}r)" for s in c.sibling_alternatives),
                "YES" if c.competitive_flag else "",
                c.db_scope_note, c.assembly_notes, c.tier_reason,
            ]))
        return "\n".join(rows)

    # Human-readable table
    lines = []
    W = 100
    lines.append("╔" + "═" * W + "╗")
    sid = candidates[0].sample_id if candidates else "?"
    n_a = sum(1 for c in candidates if c.tier == "A")
    n_b = sum(1 for c in candidates if c.tier == "B")
    n_d = sum(1 for c in candidates if c.tier == "D")
    n_comp = sum(1 for c in candidates if c.competitive_flag)
    lines.append("║" + f"  Assembly Readiness — {sid}".ljust(W) + "║")
    lines.append("║" + f"  Class A: {n_a}  |  Class B: {n_b}  |  Class D: {n_d}  |  Competitive: {n_comp}".ljust(W) + "║")
    lines.append("╠" + "═" * W + "╣")
    hdr = (f"  {'Taxon':<30}  {'Type':<10}  {'Class':<5}  {'Reads':>8}  "
           f"{'Est depth':>10}  {'Breadth%':>8}  {'Primary ref':<20}  {'Notes'}")
    lines.append("║" + hdr[:W].ljust(W) + "║")
    lines.append("╠" + "─" * W + "╣")

    current_kingdom = None
    for c in candidates:
        if c.kingdom != current_kingdom:
            current_kingdom = c.kingdom
            lines.append("║" + f"  ── {c.kingdom.title()} ──".ljust(W) + "║")

        tier_disp = c.tier if not c.competitive_flag else f"⚡{c.tier}"
        acc_short = (c.primary_accession or "")[:18]
        note = c.db_scope_note[:20] if c.db_scope_note else c.assembly_notes[:20]
        row = (f"  {c.taxon_name:<30}  {c.genome_type:<10}  {tier_disp:<5}  "
               f"{c.direct_reads:>8,}  {c.est_depth:>8.1f}×  "
               f"{c.est_breadth_pct:>7.1f}%  {acc_short:<20}  {note}")
        lines.append("║" + row[:W].ljust(W) + "║")

        if c.sibling_alternatives:
            for sib in c.sibling_alternatives[:2]:
                sib_row = f"    ↳ sibling alt: {sib.taxon_name} ({sib.direct_reads} reads, {sib.note})"
                lines.append("║" + sib_row[:W].ljust(W) + "║")

        if c.competitive_flag and c.competitive_group:
            g = c.competitive_group
            comp_row = (f"    ⚡ Competitive: {g.conflict_fraction:.0%} conflict "
                        f"→ map simultaneously: {', '.join(n for _, n, _ in g.species[:3])}")
            lines.append("║" + comp_row[:W].ljust(W) + "║")

    lines.append("╚" + "═" * W + "╝")

    # Scope warnings
    scope_notes = set(c.db_scope_note for c in candidates if c.db_scope_note)
    if scope_notes:
        lines.append("")
        lines.append("DB scope notes:")
        for note in sorted(scope_notes):
            lines.append(f"  ⚠ {note}")

    return "\n".join(lines)


# ── Internal helpers ───────────────────────────────────────────────────────────

def _get_ref_mode(con: sqlite3.Connection) -> str:
    try:
        row = con.execute(
            "SELECT param_value FROM pipeline_params WHERE param_key='ref_mode' LIMIT 1"
        ).fetchone()
        return (row[0] or "").strip() if row else ""
    except Exception:
        return ""


def _load_taxon_map(con: sqlite3.Connection) -> Dict[str, Tuple[str, str, str]]:
    rows = con.execute("SELECT taxid, name, rank, parent_taxid FROM taxon").fetchall()
    return {r["taxid"]: (r["name"], r["rank"], r["parent_taxid"]) for r in rows}


def _load_accession_sizes(path: str | Path) -> Dict[str, int]:
    """Load accession → genome_size_bp from nt_accession_index.tsv.gz."""
    path = Path(path)
    if not path.exists():
        return {}
    sizes: Dict[str, int] = {}
    try:
        import gzip
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 3:
                    acc, _, length_str = parts[0], parts[1], parts[2]
                    try:
                        sizes[acc] = int(length_str)
                    except ValueError:
                        pass
    except Exception:
        pass
    return sizes


def _load_primary_accessions(con: sqlite3.Connection, sample_id: str) -> Dict[str, str]:
    """Return {taxid: most_common_best_subject_id} for reads directly assigned to
    each taxon in this sample.

    TaxonSummary (the `summary` table's metrics_json) never tracked a per-taxon
    reference accession at all -- an earlier version of _assess_taxon() looked up
    metrics.get("top_accession")/metrics.get("best_subject_id") directly on the
    metrics_json blob, both of which are read_assignment-level (per-read) fields,
    not TaxonSummary fields, so primary_accession was always None regardless of
    real data. The accession has to be aggregated here, from read_assignment.

    Picks the most frequent accession per taxon (the reference most of its reads
    actually hit) rather than the first/last read's accession, since that is the
    more meaningful choice for "which reference should I map against."

    Fast path: SCHEMA_VERSION 7+ .fillet files persist best_subject_id as its own
    indexed read_assignment column (populated at write time in viewer_sqlite.py's
    write_viewer_sqlite(), straight from the in-memory ReadAssignment -- no
    re-parsing involved), so this can do a plain column scan instead of
    json.loads()-ing every row's payload_json (~6.7KB each) just to pull this one
    field back out -- measured at 228s of a 265s total runtime against a real
    production DB before this column existed.

    Slow path: a .fillet file written before SCHEMA_VERSION 7 has no such column
    (detected via PRAGMA table_info, the project's established "absence means
    degrade gracefully, don't crash" convention -- see ViewerDB._table_columns())
    -- falls back to the original payload_json-parsing method so those files keep
    working exactly as before, just without the speedup.
    """
    import json as _json
    from collections import Counter

    try:
        cols = {r[1] for r in con.execute("PRAGMA table_info(read_assignment)").fetchall()}
    except sqlite3.OperationalError:
        return {}
    has_best_subject_col = "best_subject_id" in cols

    counts: Dict[str, Counter] = {}
    try:
        if has_best_subject_col:
            for r in con.execute(
                "SELECT assigned_taxid, best_subject_id FROM read_assignment "
                "WHERE sample_id=? AND assigned_taxid != '0'",
                (sample_id,),
            ):
                taxid = r["assigned_taxid"]
                acc = r["best_subject_id"]
                if acc:
                    counts.setdefault(taxid, Counter())[acc] += 1
        else:
            for r in con.execute(
                "SELECT assigned_taxid, payload_json FROM read_assignment "
                "WHERE sample_id=? AND assigned_taxid != '0'",
                (sample_id,),
            ):
                taxid = r["assigned_taxid"]
                try:
                    payload = _json.loads(r["payload_json"] or "{}")
                except (_json.JSONDecodeError, TypeError):
                    continue
                acc = payload.get("best_subject_id")
                if acc:
                    counts.setdefault(taxid, Counter())[acc] += 1
    except sqlite3.OperationalError:
        return {}

    return {taxid: _pick_primary(ctr) for taxid, ctr in counts.items() if ctr}


def _coverage_from_intervals(ivs, slen) -> Optional[Tuple[float, float, int]]:
    """(frac >=1x, frac >=3x, slen) from 1-based inclusive intervals of one reference."""
    if not ivs or not slen or slen <= 0:
        return None
    cum = _sweep_cumulative(ivs, int(slen), (1, 3))
    return (cum[1], cum[3], int(slen))


def _load_primary_coverage(con: sqlite3.Connection, sample_id: str,
                           primary_accs: Dict[str, str],
                           reads_by_taxid: Dict[str, int]) -> Dict[str, Tuple[float, float, int]]:
    """{taxid: (frac>=1x, frac>=3x, ref_len)} for each taxon's primary reference, from ALL of the
    taxon's directly-assigned reads (best_sstart/best_send/best_slen live in payload_json; one
    indexed per-taxon query, only for taxa with >= MIN_COV_READS direct reads)."""
    import json as _json

    out: Dict[str, Tuple[float, float, int]] = {}
    for taxid, acc in primary_accs.items():
        if reads_by_taxid.get(taxid, 0) < MIN_COV_READS:
            continue
        ivs = []
        slen = 0
        try:
            for (pj,) in con.execute(
                    "SELECT payload_json FROM read_assignment WHERE assigned_taxid=? AND +sample_id=?",
                    (taxid, sample_id)):
                try:
                    p = _json.loads(pj or "{}")
                except (_json.JSONDecodeError, TypeError):
                    continue
                if p.get("best_subject_id") != acc:
                    continue
                a, b, sl = p.get("best_sstart"), p.get("best_send"), p.get("best_slen")
                if a is None or b is None or not sl:
                    continue
                ivs.append((min(int(a), int(b)), max(int(a), int(b))))
                slen = max(slen, int(sl))
        except sqlite3.OperationalError:
            return out
        cov = _coverage_from_intervals(ivs, slen)
        if cov is not None:
            out[taxid] = cov
    return out


def _kingdom_from_taxon_map(taxid: str, taxon_map: Dict) -> str:
    """Walk ancestors to determine kingdom."""
    _KINGDOM_TAXIDS = {
        "2": "bacteria",
        "2157": "archaea",
        "4751": "fungi",
        "33090": "plants",
        "33208": "animals",
        "2759": "eukaryotes",
    }
    visited: set = set()
    current = taxid
    while current and current not in visited:
        visited.add(current)
        entry = taxon_map.get(current)
        if entry is None:
            break
        name, rank, parent = entry
        if current in _KINGDOM_TAXIDS:
            return _KINGDOM_TAXIDS[current]
        current = parent
    return "other"


def _genome_type_from_context(kingdom: str, ref_mode: str) -> str:
    """Infer genome type from kingdom + pipeline ref_mode."""
    # Bacteria/archaea are always chromosome-scale regardless of ref_mode
    if kingdom in ("bacteria", "archaea"):
        return "bacteria"
    rm = (ref_mode or "").lower()
    if "organelles" in rm or "mito" in rm:
        if kingdom == "plants":
            return "chloroplast"
        return "mito"
    if "nuclear" in rm:
        return "nuclear"
    if "bacteria" in rm:
        return "bacteria"
    # mixed / unknown — use kingdom as a hint
    if kingdom == "plants":
        return "chloroplast"
    if kingdom in ("animals", "fungi", "eukaryotes"):
        return "mito"
    return "unknown"


def _ref_genome_size(genome_type: str, kingdom: str, acc_sizes: Dict[str, int],
                     primary_accession: Optional[str]) -> int:
    """Get reference genome size: from accession index first, then approximations."""
    if primary_accession and primary_accession in acc_sizes:
        return acc_sizes[primary_accession]
    if genome_type == "mito":
        if kingdom == "animals":
            return GENOME_TYPE_SIZES["mito_mammal"]
        return GENOME_TYPE_SIZES["mito_default"]
    if genome_type == "chloroplast":
        return GENOME_TYPE_SIZES["chloroplast"]
    if genome_type == "bacteria":
        return GENOME_TYPE_SIZES["bacteria"]
    if genome_type == "nuclear":
        if kingdom == "animals":
            return GENOME_TYPE_SIZES["nuclear_mammal"]
        if kingdom == "plants":
            return GENOME_TYPE_SIZES["nuclear_plant"]
        return GENOME_TYPE_SIZES["nuclear_default"]
    return 1_000_000  # safe fallback


def _db_scope_note(genome_type: str, ref_mode: str) -> str:
    """Explain what genome types the DB actually covers."""
    rm = (ref_mode or "").lower()
    if "organelles" in rm and genome_type == "nuclear":
        return "DB built in organelles mode; nuclear assembly cannot be assessed from these alignments"
    if "nuclear" in rm and genome_type in ("mito", "chloroplast"):
        return "DB built in nuclear mode; organelle assembly assessment may be underestimated"
    if "bacteria" in rm and genome_type not in ("bacteria", "archaea"):
        return "DB built in bacteria mode; eukaryote assembly cannot be assessed"
    return ""


def _assess_taxon(
    taxid: str,
    metrics: Dict,
    taxon_map: Dict,
    sample_id: str,
    ref_mode: str,
    thr: Dict,
    acc_sizes: Dict[str, int],
    primary_acc: Optional[str] = None,
    primary_cov: Optional[Tuple[float, float, int]] = None,
) -> Optional[AssemblyCandidate]:
    """Build an AssemblyCandidate for a single taxon, or None if excluded."""
    # NOTE: the fallback must be direct_hard_reads, NOT hard_reads --
    # hard_reads is cumulative_hard_reads (relic_lca.py rolls this up to
    # include every descendant's reads too). Falling back to it here would
    # report a passthrough ancestor node (direct_hard_reads == 0, e.g. a
    # genus/family-level LCA collapse) as having thousands of "direct"
    # reads scattered across many descendant species -- nonsensical for
    # assembly viability, which needs reads actually assigned to this taxon.
    direct_reads = int(metrics.get("direct_weighted_reads", 0) or
                       metrics.get("direct_hard_reads", 0) or 0)
    if direct_reads < 1:
        return None

    n_windows = int(metrics.get("n_covered_windows", 0) or 0)
    mean_win = float(metrics.get("mean_windows_per_ref", 0) or 0)
    stk = float(metrics.get("stack_concentration", 0) or 0)
    comp_auth = float(metrics.get("composite_authenticity", 0) or 0)
    conflict_frac = float(metrics.get("direct_conflicted_fraction", 0) or 0)

    taxon_entry = taxon_map.get(taxid)
    if taxon_entry is None:
        return None
    taxon_name, taxon_rank, _ = taxon_entry

    kingdom = _kingdom_from_taxon_map(taxid, taxon_map)
    genome_type = _genome_type_from_context(kingdom, ref_mode)

    # primary_acc is passed in by get_assembly_candidates() from
    # _load_primary_accessions() (aggregated from read_assignment.payload_json --
    # TaxonSummary/metrics_json never tracked a per-taxon reference accession at
    # all, so an earlier version of this function's own metrics.get() lookup here
    # was always None regardless of real data).

    # Genome size (for depth/breadth estimation)
    ref_size = _ref_genome_size(genome_type, kingdom, acc_sizes, primary_acc)

    # Correction factor
    corr = CORRECTION_FACTORS.get(genome_type, 3.0)
    est_mappable = direct_reads * corr
    # "mean_read_len" is not a real TaxonSummary field (always missing --
    # this always silently used the hardcoded 60bp fallback regardless of
    # the taxon's actual observed fragment lengths). median_frag_len is the
    # real per-taxon field (relic_lca.py); aDNA fragment lengths vary widely
    # from 60bp, so this materially changes the depth estimate.
    mean_read_len = float(metrics.get("median_frag_len", 0) or 60)
    est_depth = (est_mappable * mean_read_len) / max(1, ref_size)

    # Breadth estimate: n_covered_windows / expected_total_windows.
    # n_covered_windows counts distinct 50 bp bins (relic_lca.py's own definition:
    # "count of distinct (accession, 50bp-bin) pairs with >=1 read") -- the window
    # size used here MUST match that, or est_breadth_pct is off by whatever ratio
    # separates the two window sizes. An earlier version of this line used 1000 bp
    # (~20x too large), which made total_windows_est ~20x too SMALL and therefore
    # inflated est_breadth_pct by ~20x -- e.g. a taxon covering only 16 of 330 real
    # 50bp windows in a 16,500bp mitogenome (4.8% true breadth) computed 100%
    # breadth pre-fix, potentially misclassifying near-empty coverage as class D.
    #
    # n_covered_windows is summed across EVERY reference accession a taxon's reads
    # hit (relic_lca.py's _interval_stats accumulates it per-taxon, not per-accession
    # -- see mean_windows_per_ref = n_covered_windows / unique_references there for
    # the same cross-accession-sum convention), while ref_size is a SINGLE genome's
    # size (the primary accession, or a fixed per-genome-type approximation) --
    # a mismatched numerator/denominator scope. A taxon with reads spread thinly
    # across many accessions (e.g. 10 mitogenome deposits for the same species)
    # would otherwise report near-100% breadth from minimal per-accession coverage.
    # Scale the expected-window budget by unique_references to match.
    n_refs_for_breadth = max(1, int(metrics.get("unique_references", 1) or 1))
    window_size_est = 50  # bp; must match relic_lca.py's n_covered_windows bin size
    total_windows_est = max(1, (ref_size // window_size_est) * n_refs_for_breadth)
    est_breadth_pct = 100.0 * min(1.0, n_windows / total_windows_est)

    # Tier
    gt = genome_type
    gt_thr = thr.get(gt, thr.get("mito", DEFAULT_THRESHOLDS["mito"]))
    legacy_tier, legacy_reason = _assign_tier(
        direct_reads, n_windows, stk, est_depth, est_breadth_pct, gt_thr
    )
    # Tier proper = exact coverage of the primary reference (owner criterion: A = >=80% of the
    # reference at >=3x).  Never defaults to A: without coverage data it is "?".
    cov_ge1 = cov_ge3 = cov_len = None
    if ((metrics.get("coarse_cov_ge3") is not None)
            and float(metrics.get("coarse_cov_ge3")) >= 0.0
            and int(metrics.get("coarse_ref_len", 0) or 0) > 0):
        # stored all-reads fractions (relic_lca patch W12): no payload scan needed
        primary_cov = (float(metrics.get("coarse_cov_ge1", 0.0)), float(metrics["coarse_cov_ge3"]),
                       int(metrics["coarse_ref_len"]))
    if primary_cov is not None:
        cov_ge1, cov_ge3, cov_len = primary_cov
        tier = assembly_tier(cov_ge1, cov_ge3)
        tier_reason = (f"{cov_ge3 * 100:.1f}% of reference at >=3x, {cov_ge1 * 100:.1f}% at >=1x "
                       f"({cov_len:,} bp, all direct reads) -- {assembly_tier_criterion(tier)}")
    else:
        tier = "?"
        tier_reason = (f"per-reference coverage not evaluated (fewer than {MIN_COV_READS} direct "
                       f"reads, or no alignment coordinates)")

    scope_note = _db_scope_note(genome_type, ref_mode)

    return AssemblyCandidate(
        sample_id=sample_id,
        taxon_id=taxid,
        taxon_name=taxon_name,
        taxon_rank=taxon_rank,
        kingdom=kingdom,
        genome_type=genome_type,
        ref_mode=ref_mode,
        direct_reads=direct_reads,
        n_covered_windows=n_windows,
        mean_windows_per_ref=mean_win,
        stack_concentration=stk,
        composite_authenticity=comp_auth,
        direct_conflicted_fraction=conflict_frac,
        est_mappable_reads=est_mappable,
        est_depth=est_depth,
        est_breadth_pct=est_breadth_pct,
        ref_genome_size_bp=ref_size,
        tier=tier,
        tier_reason=tier_reason,
        primary_accession=primary_acc,
        primary_accession_name=None,
        db_scope_note=scope_note,
        cov_ge1=cov_ge1,
        cov_ge3=cov_ge3,
        cov_ref_len=cov_len,
        legacy_tier=legacy_tier,
    )


def _assign_tier(
    direct_reads: int,
    n_windows: int,
    stk: float,
    est_depth: float,
    est_breadth_pct: float,
    gt_thr: Dict,
) -> Tuple[str, str]:
    """Return (tier, reason) given metrics and thresholds."""
    # De novo tier (highest threshold; checked first)
    if est_depth >= gt_thr["tier_d_depth"] and est_breadth_pct / 100 >= gt_thr["tier_d_breadth"]:
        return "D", f"est. depth {est_depth:.1f}× ≥ {gt_thr['tier_d_depth']}× and breadth {est_breadth_pct:.0f}% ≥ {gt_thr['tier_d_breadth']*100:.0f}%"

    # Tier A
    if (direct_reads >= gt_thr["tier_a_reads"]
            and n_windows >= gt_thr["tier_a_windows"]
            and stk <= gt_thr["tier_a_stk"]):
        return "A", (f"reads {direct_reads} ≥ {gt_thr['tier_a_reads']}, "
                     f"windows {n_windows} ≥ {gt_thr['tier_a_windows']}, "
                     f"stk {stk:.2f} ≤ {gt_thr['tier_a_stk']}")

    # Tier B
    if (direct_reads >= gt_thr["tier_b_reads"]
            and n_windows >= gt_thr["tier_b_windows"]
            and stk <= gt_thr["tier_b_stk"]):
        return "B", (f"reads {direct_reads} ≥ {gt_thr['tier_b_reads']}, "
                     f"windows {n_windows} ≥ {gt_thr['tier_b_windows']}, "
                     f"stk {stk:.2f} ≤ {gt_thr['tier_b_stk']}")

    # Tier C — has reads but doesn't meet B thresholds
    if direct_reads > 0:
        reasons = []
        if direct_reads < gt_thr["tier_b_reads"]:
            reasons.append(f"reads {direct_reads} < {gt_thr['tier_b_reads']} (class B minimum)")
        if n_windows < gt_thr["tier_b_windows"]:
            reasons.append(f"windows {n_windows} < {gt_thr['tier_b_windows']}")
        if stk > gt_thr["tier_b_stk"]:
            reasons.append(f"stack concentration {stk:.2f} > {gt_thr['tier_b_stk']} (reads too concentrated)")
        return "C", "; ".join(reasons) or "below class B thresholds"

    return "?", "no direct reads"


def _detect_competitive(
    candidates: List[AssemblyCandidate],
    taxon_map: Dict,
) -> None:
    """Flag taxa that should be competitively mapped rather than independently assembled.

    Modifies candidates in place.
    """
    # Group candidates by genus (parent taxid if rank==species, else grandparent)
    by_genus: Dict[str, List[AssemblyCandidate]] = {}
    for c in candidates:
        if c.tier not in COMPETITIVE_MIN_TIER:
            continue
        genus_tid = _get_genus_taxid(c.taxon_id, taxon_map)
        if genus_tid:
            by_genus.setdefault(genus_tid, []).append(c)

    for genus_tid, group in by_genus.items():
        if len(group) < 2:
            continue
        # Average conflict fraction for the group
        avg_conflict = sum(c.direct_conflicted_fraction for c in group) / len(group)
        if avg_conflict < COMPETITIVE_CONFLICT_THRESHOLD:
            continue

        genus_name = taxon_map.get(genus_tid, ("unknown", "", ""))[0]
        comp_group = CompetitiveGroup(
            genus_taxid=genus_tid,
            genus_name=genus_name,
            species=[(c.taxon_id, c.taxon_name, c.direct_reads) for c in group],
            conflict_fraction=avg_conflict,
            note=(f"Map simultaneously against all {len(group)} references; "
                  f"use mapping quality ≥20 to partition reads post-alignment"),
        )
        for c in group:
            c.competitive_flag = True
            c.competitive_group = comp_group


def _get_genus_taxid(taxid: str, taxon_map: Dict) -> Optional[str]:
    """Return the genus-level ancestor taxid, or None."""
    visited: set = set()
    current = taxid
    while current and current not in visited:
        visited.add(current)
        entry = taxon_map.get(current)
        if entry is None:
            break
        name, rank, parent = entry
        if rank == "genus":
            return current
        current = parent
    return None


def _get_family_taxid(taxid: str, taxon_map: Dict) -> Optional[str]:
    """Return the family-level ancestor taxid, or None. Mirrors _get_genus_taxid
    one rank higher -- used to build genus/family-level lineage stats for a
    species candidate's expandable sub-rows in the GUI."""
    visited: set = set()
    current = taxid
    while current and current not in visited:
        visited.add(current)
        entry = taxon_map.get(current)
        if entry is None:
            break
        name, rank, parent = entry
        if rank == "family":
            return current
        current = parent
    return None


def _passes_min_tier(tier: str, min_tier: str) -> bool:
    order = {"A": 0, "B": 1, "C": 2, "D": 3, "COMPETITIVE": 4, "?": 5}
    return order.get(tier, 6) <= order.get(min_tier, 6)


def _merge_thresholds(user_thr: Optional[Dict]) -> Dict:
    if not user_thr:
        return DEFAULT_THRESHOLDS.copy()
    merged = {k: v.copy() for k, v in DEFAULT_THRESHOLDS.items()}
    for gt, overrides in user_thr.items():
        if gt in merged:
            merged[gt].update(overrides)
        else:
            merged[gt] = overrides
    return merged


# ── W59 helpers: shared candidate assembly, cache adapters, per-taxon lookups ──────────

def _pick_primary(counts: Dict[str, int]) -> Optional[str]:
    """Most frequent accession; ties -> smallest accession string (deterministic; the pre-W59 tie rule was
    scan order, i.e. arbitrary).  Same rule as gui_cache.pick_primary."""
    if not counts:
        return None
    return sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]


def _passes_filters(cand: AssemblyCandidate, species_only: bool = False, kingdom_filter: Optional[str] = None,
                    genome_type_filter: Optional[str] = None, min_tier: str = "B") -> bool:
    if species_only and cand.taxon_rank not in SPECIES_OR_BELOW_RANKS:
        return False
    if kingdom_filter and cand.kingdom != kingdom_filter:
        return False
    if genome_type_filter and cand.genome_type != genome_type_filter:
        return False
    return _passes_min_tier(cand.tier, min_tier)


def _candidates_for_sample(sample_id: str, parsed: List[Tuple[str, Dict]], taxon_map: Dict, ref_mode: str,
                           thr: Dict, acc_sizes: Dict[str, int], primary_accs: Dict[str, str],
                           primary_covs: Dict[str, Tuple[float, float, int]], **filters) -> List[AssemblyCandidate]:
    """Assess every summary row, filter, flag competitive groups, sort -- the shared tail of
    get_assembly_candidates (lazy and cached paths) and of the cache builder."""
    candidates: List[AssemblyCandidate] = []
    for taxid_, metrics in parsed:
        cand = _assess_taxon(
            taxid=taxid_, metrics=metrics, taxon_map=taxon_map, sample_id=sample_id, ref_mode=ref_mode,
            thr=thr, acc_sizes=acc_sizes, primary_acc=primary_accs.get(taxid_),
            primary_cov=primary_covs.get(taxid_),
        )
        if cand is None or not _passes_filters(cand, **filters):
            continue
        candidates.append(cand)
    # Detect competitive mapping groups
    _detect_competitive(candidates, taxon_map)
    # Sort: tier order A < B < C < D < COMPETITIVE < ?, then by direct_reads desc.
    _tier_order = {"A": 0, "B": 1, "C": 2, "D": 3, "COMPETITIVE": 4, "?": 5}
    candidates.sort(key=lambda c: (_tier_order.get(c.tier, 6), -c.direct_reads))
    return candidates


def _covs_from_cache_rows(prim: Dict[str, Dict], parsed: List[Tuple[str, Dict]]
                          ) -> Dict[str, Tuple[float, float, int]]:
    """{taxid: (frac>=1x, frac>=3x, ref_len)} from cached primary rows, with the live gate (taxon
    direct reads >= MIN_COV_READS) so the result equals _load_primary_coverage."""
    out: Dict[str, Tuple[float, float, int]] = {}
    for taxid, m in parsed:
        r = prim.get(taxid)
        if not r or not r.get("ref_len") or r.get("bases_ge1x") is None:
            continue
        if int(m.get("direct_weighted_reads", 0) or m.get("direct_hard_reads", 0) or 0) < MIN_COV_READS:
            continue
        out[taxid] = (r["breadth_1x"], r["breadth_3x"], int(r["ref_len"]))
    return out


def _primary_accession_for_taxon(con: sqlite3.Connection, sample_id: str, taxid: str) -> Optional[str]:
    """Primary accession of ONE taxon (indexed by assigned_taxid) -- the per-taxon form of
    _load_primary_accessions, so a lookup never has to scan the whole sample."""
    try:
        cols = {r[1] for r in con.execute("PRAGMA table_info(read_assignment)").fetchall()}
        counts: Dict[str, int] = {}
        if "best_subject_id" in cols:
            for acc, n in con.execute(
                    "SELECT best_subject_id, COUNT(*) FROM read_assignment WHERE assigned_taxid=? AND +sample_id=? "
                    "AND best_subject_id IS NOT NULL AND best_subject_id != '' GROUP BY best_subject_id",
                    (taxid, sample_id)):
                counts[acc] = n
        else:
            for (pj,) in con.execute("SELECT payload_json FROM read_assignment WHERE assigned_taxid=? AND +sample_id=?",
                                     (taxid, sample_id)):
                try:
                    acc = json.loads(pj or "{}").get("best_subject_id")
                except (json.JSONDecodeError, TypeError):
                    continue
                if acc:
                    counts[acc] = counts.get(acc, 0) + 1
    except sqlite3.OperationalError:
        return None
    return _pick_primary(counts)


def assembly_cache_status(db_path: str | Path) -> Dict:
    """State of the precomputed assembly cache for a .fillet: {'state': present|absent|stale|partial,
    'where': main|sidecar|None, 'rows': int, 'reason': str}.  Cheap (opens the file read-only,
    reads two tiny tables / one fingerprint query)."""
    from . import gui_cache as _gc
    db_path = Path(db_path)
    if not db_path.exists():
        raise FileNotFoundError(f"Database not found: {db_path}")
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        st = _gc.cache_state(con, db_path)
    finally:
        con.close()
    return {k: st.get(k) for k in ("state", "where", "rows", "reason")}
