"""baiteval — evaluate FlyForge bait panels for on/off-target capture competition.

``fillet bait-eval`` imports a FlyForge bare-bait FASTA (no T7/amplification-primer
sites — the tiled probe sequences themselves) and runs it through Fillet's real
NT classification pipeline to answer two independent questions per bait:

1. **Taxonomic distance to target** (``categorize_call()`` from :mod:`fillet.simulation`,
   reused verbatim): when this bait is classified, does the call land on its own
   intended source taxon, a near-target relative, or something taxonomically distant?
2. **Off-target capture competition** (new here): among this bait's raw NT hits, does
   any non-target kingdom (bacteria, archaea, fungi, plants, animals, other
   eukaryotes, viruses — whichever kingdom(s) the target panel itself does NOT
   belong to) score close to or better than the bait's best hit within the target
   panel? Real hybridization capture is a competition for finite bait binding
   capacity, not an absolute specificity threshold — a bait whose off-target
   affinity rivals its on-target affinity risks being outcompeted by the vastly
   more abundant environmental DNA (bacterial/fungal) in a real sedaDNA extract,
   even if its raw identity/e-value against the target would look "fine" in
   isolation.

Both dimensions are reported per bait, never collapsed into one score — a bait can
be a taxonomically clean hit to a near-target relative (fine) while still losing a
capture-competition margin to a conserved bacterial locus (a real problem), or vice
versa.

Baits are run through Fillet's REAL production alignment pipeline, not a bespoke
shortcut: Kraken[Uniq] screening of the bait FASTA (baits stand in for "reads")
identifies candidate taxa, :func:`fillet.builddb.build_subset_db` extracts and
indexes a subset LAST database from those taxa (plus the resolved target panel's own
taxa, so a target is never missing from its own competition check even if Kraken's
k-mer screening under-calls it), then :func:`fillet.align.run_chunked_alignment`
aligns with ``lastal`` — the same three-stage shape (screen → subset DB → align)
every real `fillet batch`/`fillet metagenome` sample goes through, just pointed at
the FULL NT database rather than a curated small reference, and read as "would this
bait plausibly hybridize" rather than "is this read authentically ancient."

No damage-aware scoring matrix is used (``last_train_file=None``): a synthetic bait
is not aDNA, so training LAST's substitution matrix on deamination patterns would
apply a leniency that doesn't belong here and would only slow the search down.

Dimension A's classification call (see below) uses a DELIBERATELY different hit
tuning than Fillet's own real-sample defaults — see :func:`bait_eval_config` for why.

Target-panel provenance is resolved from each bait's own ID (FlyForge's tiling
scheme embeds the source reference accession — see :func:`parse_bait_id`) either
automatically via the NT accession index Simulation Mode/UniqWeight already use, or
explicitly via a user-supplied accession/taxid table for references not (yet) in NT.

Dimension B's "risk kingdom" set is the FULL kingdom vocabulary minus whichever
kingdom(s) the resolved target panel itself belongs to — not a hardcoded
bacteria/fungi/archaea list, so a bait panel targeting microbes still gets a
meaningful (non-empty) off-target check against animals/plants/etc. Dimension B
always scores from the RAW, unfiltered per-bait hit list straight off the LAST
alignment — it never goes through RELIC-LCA's own hit filters/config at all, so
:func:`bait_eval_config`'s looser tuning only affects Dimension A.
"""
from __future__ import annotations

import copy
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from .align import run_chunked_alignment
from .io import Hit, group_hits_by_read, iter_last_maf_hits, read_fasta_lengths, write_tsv
from .relic_lca import RelicLCAClassifier, _taxon_kingdom, _KINGDOM_DETECT_ORDER
from .simulation import SimCategory, categorize_call
from .taxonomy import Taxonomy

# Full kingdom vocabulary, including the "unknown" fallback _taxon_kingdom() can
# return for a taxid outside every anchor's subtree (e.g. some root-level/
# unclassified NCBI nodes).
ALL_KINGDOMS: Tuple[str, ...] = tuple(k for k, _ in _KINGDOM_DETECT_ORDER) + ("unknown",)

# Relative margin buffer below which the target is judged to be at real risk of
# losing the capture competition, even though it still nominally "wins" on raw
# bitscore. Reasoned from the abundance-disparity argument, not derived from any
# benchmark: real sedaDNA extracts routinely carry bacterial/fungal DNA several
# orders of magnitude more abundant than the true ancient target, so a bare
# tied-or-worse cutoff would systematically under-flag real risk. 10% keeps
# comfortably-winning baits clear while catching anything within shouting
# distance of the competing kingdom.
DEFAULT_MARGIN_THRESHOLD = 0.10

RECOMMENDATION_TIERS = (
    "target_specific",
    "borderline",
    "off_target_risk",
    "off_target_dominant",
    "target_unresolved",
)


# ── Bait-ID parsing (ported from FlyForge.py's parse_probe_header_metadata) ──

@dataclass
class BaitIdInfo:
    bait_id: str
    ref_hint: Optional[str]
    start: Optional[int]
    end: Optional[int]
    scheme: str
    trusted: bool


def parse_bait_id(bait_id: str, seqlen: int) -> BaitIdInfo:
    """Extract the source-reference hint and tiled position from a bait ID.

    Mirrors FlyForge.py's ``parse_probe_header_metadata()`` exactly (same three
    header schemes, same fallback order, same "trusted" flag) so bait panels
    designed by FlyForge are recognized identically here without re-deriving the
    parsing logic independently.
    """
    m = re.match(r"^(?P<ref>.+)\|[^|]+\|pos(?P<start>\d+)-(?P<end>\d+)$", bait_id)
    if m:
        return BaitIdInfo(bait_id, m.group("ref"), int(m.group("start")), int(m.group("end")), "explicit_pos", True)

    m = re.match(r"^(?P<ref>.+)_pos(?P<start>\d+)-(?P<end>\d+)$", bait_id)
    if m:
        return BaitIdInfo(bait_id, m.group("ref"), int(m.group("start")), int(m.group("end")), "suffix_pos", True)

    m = re.match(r"^(?P<ref>.+)_(?P<start0>\d+)$", bait_id)
    if m:
        start0 = int(m.group("start0"))
        return BaitIdInfo(bait_id, m.group("ref"), start0 + 1, start0 + seqlen, "suffix_start0", False)

    return BaitIdInfo(bait_id, None, None, None, "none", False)


# ── Target-panel provenance resolution ──────────────────────────────────────

def load_target_taxa_file(path: str | Path) -> Dict[str, str]:
    """Parse an explicit ref-hint/accession -> taxid table.

    Accepted columns (header required, matched case-insensitively): a first
    column named one of ``ref_hint``/``accession``/``acc``/``ref_id``, and a
    second named ``taxid``/``tax_id``. Whitespace/tab or comma delimited.

    For target references not (yet) present in NT's accession index — e.g. an
    unpublished or very recently deposited assembly — this is the only way to
    tell bait-eval what a bait's ``ref_hint`` actually is.
    """
    import csv

    path = Path(path)
    with path.open("r", encoding="utf-8", newline="") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        first_line = sample.splitlines()[0] if sample.splitlines() else ""
        delim = "\t" if "\t" in first_line else ","
        reader = csv.DictReader(fh, delimiter=delim)
        if not reader.fieldnames:
            return {}
        cols = {c.lower().strip(): c for c in reader.fieldnames}
        ref_col = next((cols[c] for c in ("ref_hint", "accession", "acc", "ref_id") if c in cols), None)
        taxid_col = next((cols[c] for c in ("taxid", "tax_id") if c in cols), None)
        if ref_col is None or taxid_col is None:
            raise ValueError(
                f"{path}: expected a ref_hint/accession column and a taxid column, "
                f"found columns: {reader.fieldnames}"
            )
        mapping: Dict[str, str] = {}
        for row in reader:
            ref = (row.get(ref_col) or "").strip()
            taxid = (row.get(taxid_col) or "").strip()
            if ref and taxid:
                mapping[ref] = taxid
    return mapping


def resolve_target_taxa(
    ref_hints: Sequence[str],
    *,
    target_taxa_file: Optional[str | Path] = None,
    nt_accession_index_path: Optional[str | Path] = None,
) -> Dict[str, str]:
    """Resolve each distinct bait ``ref_hint`` to its intended-target taxid.

    Tries the explicit ``target_taxa_file`` first (exact match, then a
    version-stripped fallback, e.g. ``NC_003427`` matching a file entry for
    ``NC_003427.1``), then falls back to the NT accession index for any
    ``ref_hint`` the file didn't cover. Returns ``{ref_hint: taxid}`` — hints
    that resolve through neither path are simply absent, so callers can report
    "target unresolved" rather than guessing.
    """
    wanted = {r for r in ref_hints if r}
    resolved: Dict[str, str] = {}

    if target_taxa_file:
        table = load_target_taxa_file(target_taxa_file)
        bare_table = {k.split(".", 1)[0]: v for k, v in table.items()}
        for ref in list(wanted):
            if ref in table:
                resolved[ref] = table[ref]
            elif ref.split(".", 1)[0] in bare_table:
                resolved[ref] = bare_table[ref.split(".", 1)[0]]
        wanted -= set(resolved)

    if wanted and nt_accession_index_path:
        from .simulation import resolve_accessions_to_taxid

        resolved.update(resolve_accessions_to_taxid(wanted, nt_accession_index_path))

    return resolved


# ── Per-bait evaluation result ──────────────────────────────────────────────

@dataclass
class BaitEvalRow:
    bait_id: str
    ref_hint: Optional[str]
    seqlen: int
    target_taxid: Optional[str]
    target_resolved: bool
    # Dimension A: taxonomic distance to THIS bait's own nominal target.
    assigned_taxid: str
    assigned_name: str
    assigned_rank: str
    sim_category: str
    lineage_recall: float
    lineage_divergence: float
    tas: float
    # Dimension B: capture competition vs. the whole target panel.
    n_hits_raw: int
    best_target_score: float
    best_offtarget_score: float
    best_offtarget_kingdom: str
    competition_margin_fraction: Optional[float]
    matches_other_target_in_panel: bool
    recommendation: str


def _kingdom_scores(hits: List[Hit], taxonomy: Taxonomy) -> Dict[str, float]:
    best: Dict[str, float] = {}
    for h in hits:
        k = _taxon_kingdom(h.taxid, taxonomy)
        if h.bitscore > best.get(k, 0.0):
            best[k] = h.bitscore
    return best


def _recommend(best_target_score: float, margin: Optional[float], threshold: float) -> str:
    if best_target_score <= 0.0 or margin is None:
        return "target_unresolved"
    if margin >= threshold:
        return "target_specific"
    if margin >= 0.0:
        return "borderline"
    if margin >= -threshold:
        return "off_target_risk"
    return "off_target_dominant"


def evaluate_bait(
    bait_id: str,
    seqlen: int,
    hits: List[Hit],
    *,
    ref_hint: Optional[str],
    nominal_target_taxid: Optional[str],
    target_taxids: Set[str],
    risk_kingdoms: Set[str],
    classifier: RelicLCAClassifier,
    taxonomy: Taxonomy,
    margin_threshold: float = DEFAULT_MARGIN_THRESHOLD,
) -> BaitEvalRow:
    """Score one bait on both dimensions from its raw NT hit list."""
    # Dimension A — classify the bait exactly as a real read would be, then
    # grade the call against its own nominal target via categorize_call().
    assignment = classifier.classify_read(bait_id, hits, sample_id="bait_eval", sequence="")
    category, recall, divergence, tas = categorize_call(nominal_target_taxid, assignment.assigned_taxid, taxonomy)

    # Dimension B — capture competition vs. the whole resolved target panel
    # (so a bait broadly conserved ACROSS the target panel's own species is
    # never penalized), scored against every kingdom the panel does not itself
    # occupy.
    target_hits = [h for h in hits if any(taxonomy.is_descendant(h.taxid, t) for t in target_taxids)]
    best_target_score = max((h.bitscore for h in target_hits), default=0.0)
    matches_other_target = bool(nominal_target_taxid) and any(
        not taxonomy.is_descendant(h.taxid, nominal_target_taxid) for h in target_hits
    )

    kingdom_scores = _kingdom_scores(hits, taxonomy)
    offtarget_scores = {k: v for k, v in kingdom_scores.items() if k in risk_kingdoms}
    if offtarget_scores:
        best_offtarget_kingdom, best_offtarget_score = max(offtarget_scores.items(), key=lambda kv: kv[1])
    else:
        best_offtarget_kingdom, best_offtarget_score = "", 0.0

    margin: Optional[float] = None
    if best_target_score > 0.0:
        margin = (best_target_score - best_offtarget_score) / best_target_score
    recommendation = _recommend(best_target_score, margin, margin_threshold)

    return BaitEvalRow(
        bait_id=bait_id,
        ref_hint=ref_hint,
        seqlen=seqlen,
        target_taxid=nominal_target_taxid,
        target_resolved=nominal_target_taxid is not None,
        assigned_taxid=assignment.assigned_taxid,
        assigned_name=assignment.assigned_name,
        assigned_rank=assignment.assigned_rank,
        sim_category=str(category.value),
        lineage_recall=recall,
        lineage_divergence=divergence,
        tas=tas,
        n_hits_raw=len(hits),
        best_target_score=best_target_score,
        best_offtarget_score=best_offtarget_score,
        best_offtarget_kingdom=best_offtarget_kingdom,
        competition_margin_fraction=margin,
        matches_other_target_in_panel=matches_other_target,
        recommendation=recommendation,
    )


# ── Bait-tuned RELIC-LCA config (Dimension A only) ──────────────────────────

def bait_eval_config(base_config: Dict) -> Dict:
    """Build the RELIC-LCA config used for Dimension A's classify_read() call.

    Deliberately NOT the same tuning real-sample classification uses. Fillet's
    packaged defaults (``hit_filters.min_pident=80``, ``top_bitscore_fraction=0.80``)
    are calibrated for calling a real ancient read's species identity with
    forensic confidence — appropriate caution when the question is "did this
    physical DNA fragment truly come from species X." A bait's question is
    different: "would this designed probe plausibly hybridize to species X's
    DNA in a capture reaction," and hybridization tolerates real, substantial
    sequence divergence that would be too weak a signal to call a read's true
    origin. Loosening these three floors lets a genuinely divergent
    competing/near-target hit enter the LCA walk instead of being discarded
    before scoring ever sees it, without touching the rest of RELIC-LCA's
    logic (cross-clade penalty, genus caps, posterior thresholds), which model
    concerns — database-representation bias, evidence coherence — that apply
    just as validly here as to a real read.

    Dimension B (the capture-competition margin) never calls classify_read()
    at all — it scores directly off each bait's raw, unfiltered hit list — so
    none of this affects it; only Dimension A's assigned_taxid/sim_category.
    """
    cfg = copy.deepcopy(base_config)
    damage = cfg.setdefault("damage", {})
    hit_filters = cfg.setdefault("hit_filters", {})
    # A synthetic bait is not aDNA -- no deamination-aware leniency.
    damage["damage_mode"] = "modern"
    # 80% -> 65%: hybridization capture literature broadly tolerates
    # considerably more mismatch than a confident species-level read call.
    hit_filters["min_pident"] = 65.0
    # 0.80 -> 0.60: admit more divergent competing candidates into the LCA
    # walk (Fillet's own default is already looser than MEGAN's 0.95 for the
    # same reason, at a smaller scale -- this widens it further for baits).
    hit_filters["top_bitscore_fraction"] = 0.60
    # 40.0 -> 20.0: at 65% identity a real 80bp hit's bitscore is well below
    # the real-read floor -- keeping that floor would silently re-impose the
    # stricter identity requirement this override is meant to relax.
    hit_filters["min_bitscore"] = 20.0
    return cfg


# ── Orchestration ────────────────────────────────────────────────────────────

def run_bait_eval(
    bait_fasta: str | Path,
    *,
    taxonomy: Taxonomy,
    config: Dict,
    workdir: str | Path,
    kraken_db: str,
    blast_db_dir: str,
    nodes_path: str,
    target_taxa_file: Optional[str | Path] = None,
    nt_accession_index_path: Optional[str | Path] = None,
    margin_threshold: float = DEFAULT_MARGIN_THRESHOLD,
    threads: int = 16,
    screener: str = "auto",
    min_kraken_reads: int = 1,
    min_kraken_unique_kmers: int = 20,
    max_seed_rank: str = "family",
    max_seqs_per_taxon: int = 20,
    evalue: str = "1e-5",
    max_target_seqs: int = 2000,
    last_min_score: Optional[int] = None,
    last_m: int = 1000,
    chunk_size: int = 50000,
    resume: bool = True,
    verbose: bool = True,
) -> List[BaitEvalRow]:
    """Run a full bait-eval pass: screen, build a subset LAST DB, align, score.

    Mirrors the real `fillet batch`/`fillet metagenome` pipeline shape (Kraken
    screen -> subset LAST DB -> lastal), pointed at the full NT database rather
    than a curated small reference. ``config`` is passed through
    :func:`bait_eval_config` internally before Dimension A's classify_read()
    call — callers don't need to apply that tuning themselves.

    ``min_kraken_reads``/``min_kraken_unique_kmers`` default much lower than
    Fillet's real-sample screening defaults (5 / 50): each bait is its own tiny
    "sample" of one read, so requiring several reads' worth of k-mer support
    before a candidate taxon even enters the subset database would silently
    exclude genuine but rare off-target competitors -- exactly the risk this
    tool exists to surface, not filter away before alignment.

    ``max_seed_rank`` (default "family", same as real-sample classification):
    screened taxa are ALWAYS rank-filtered before BFS expansion, regardless of
    ``min_kraken_reads``. KrakenUniq/Kraken2 report rows are clade-cumulative,
    so an overly-broad ancestor (root, a kingdom, "Bilateria") routinely picks
    up nonzero cumulative reads and would otherwise pass any min_reads
    threshold -- expanding such a seed to its full descendant clade is not
    merely wasteful, it can mean extracting a large fraction of NCBI taxonomy
    from NT. The resolved target panel's own taxa bypass this filter (an
    explicit target is always kept regardless of its own rank).

    ``max_seqs_per_taxon`` (default 20) and ``last_m`` (default 1000, vs.
    LAST's own default of 10) both address the same real failure mode,
    confirmed live against the bear-mitogenome validation panel: a heavily
    sequenced target species (tens of thousands of NT deposits for one
    taxon -- genome assemblies, SNP studies, repeated mitogenome submissions)
    makes the subset DB's per-taxon sequence VOLUME large even though its
    TAXON count is small. LAST's adaptive seeding ranks only its top ``m``
    candidate positions per seed; with enough near-identical same-species
    deposits crowding that ranking, the position holding the TRUE match
    (even a bait's own tiling source, at 100% identity) can fail to make the
    cut at all -- confirmed directly: a bait with a perfect self-match in the
    DB produced zero lastal hits at ``-m 10`` and 952 hits (including that
    self-match) at ``-m 1000``. Capping sequences-per-taxon shrinks the
    haystack; raising ``last_m`` is a second, independent safety margin on
    top of that -- bait-eval wants broad recall of plausible competitors, not
    LAST's default recall/speed tradeoff tuned for routine read mapping.
    """
    bait_fasta = Path(bait_fasta)
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)

    seqlens = read_fasta_lengths(bait_fasta)
    id_info = {bid: parse_bait_id(bid, seqlens.get(bid, 0)) for bid in seqlens}
    ref_hints = {info.ref_hint for info in id_info.values() if info.ref_hint}

    target_map = resolve_target_taxa(
        sorted(ref_hints),
        target_taxa_file=target_taxa_file,
        nt_accession_index_path=nt_accession_index_path,
    )
    target_taxids: Set[str] = {t for t in target_map.values() if taxonomy.exists(t)}
    target_kingdoms = {_taxon_kingdom(t, taxonomy) for t in target_taxids}
    risk_kingdoms = set(ALL_KINGDOMS) - target_kingdoms
    if verbose:
        print(f"[Fillet bait-eval] {len(seqlens):,} baits | {len(ref_hints)} distinct source reference(s) | "
              f"{len(target_taxids)} resolved target taxon/taxa | target kingdom(s): {sorted(target_kingdoms) or ['none']} | "
              f"risk kingdom(s): {sorted(risk_kingdoms)}")

    from .builddb import build_subset_db, filter_seeds_by_rank
    from .krakenutils import screen_reads

    screen_dir = workdir / "screening"
    raw_taxids, report_path, tool_used, _dropped = screen_reads(
        query=bait_fasta,
        db=kraken_db,
        outdir=screen_dir,
        sample_id="bait_eval",
        threads=threads,
        screener=screener,
        min_reads=min_kraken_reads,
        min_unique_kmers=min_kraken_unique_kmers,
        log_path=screen_dir / "screen.log",
    )
    # KrakenUniq/Kraken2 report rows are clade-CUMULATIVE (a species' reads
    # also count toward every one of its ancestors up to root) -- min_reads
    # alone cannot exclude an overly-broad ancestor like "root" or "Bilateria"
    # picking up enough cumulative signal to pass the threshold, since that's
    # guaranteed for any non-trivial screening result. Expanding such a seed
    # to its full descendant clade is not merely wasteful, it's computationally
    # catastrophic (root's clade is effectively all of NCBI taxonomy) -- this
    # is why the real production pipeline always rank-filters seeds before
    # expansion, and skipping it here (confirmed live: a "root" seed drove a
    # 2.8-million-taxid extraction that ran for 12+ hours with zero output)
    # is not something a --min-kraken-reads tweak alone can fix.
    filtered_taxids, n_seed_dropped = filter_seeds_by_rank(raw_taxids, str(nodes_path), max_seed_rank)
    if verbose and n_seed_dropped:
        print(f"[Fillet bait-eval] rank filter ({max_seed_rank}): dropped {n_seed_dropped:,} "
              f"overly-broad screened taxa (e.g. root/kingdom-level), {len(filtered_taxids):,} remaining")
    # The target panel's own taxa must always be present in the subset DB --
    # otherwise best_target_score would silently read 0.0 for any bait whose
    # k-mer profile happened not to clear the screener's own thresholds,
    # mistaking "Kraken under-called this" for "no real target hit exists."
    # Never rank-filtered: an explicitly resolved target is always kept
    # regardless of its own rank.
    seed_taxids = filtered_taxids | target_taxids
    if verbose:
        print(f"[Fillet bait-eval] {tool_used} screening: {len(raw_taxids):,} candidate taxa "
              f"(report: {report_path}) | seeding subset DB with {len(seed_taxids):,} taxa "
              f"(incl. {len(target_taxids)} target-panel taxa)")

    subset_prefix = workdir / "subset_last_db" / "bait_eval"
    build_result = build_subset_db(
        taxids=seed_taxids,
        nodes_path=str(nodes_path),
        blast_db_dir=str(blast_db_dir),
        output_prefix=subset_prefix,
        expand_descendants=True,
        threads=threads,
        verbose=verbose,
        max_seqs_per_taxon=max_seqs_per_taxon,
    )
    if verbose:
        print(f"[Fillet bait-eval] subset LAST DB: {build_result['n_taxids']:,} taxa, "
              f"{build_result['n_sequences']:,} sequences -> {build_result['output_prefix']}")

    align_output = workdir / "bait_eval.last.maf"
    run_chunked_alignment(
        aligner="last",
        query=bait_fasta,
        output=align_output,
        workdir=workdir / "align_work",
        last_db_prefix=build_result["output_prefix"],
        last_train_file=None,  # no damage-aware matrix -- a bait is not aDNA
        last_min_score=last_min_score,
        last_m=last_m,
        last_output_format="maf",
        evalue=evalue,
        max_target_seqs=max_target_seqs,
        threads=threads,
        chunk_size=chunk_size,
        resume=resume,
        verbose=verbose,
    )

    classifier = RelicLCAClassifier(taxonomy, bait_eval_config(config))
    rows: List[BaitEvalRow] = []
    seen: Set[str] = set()
    for bait_id, hits in group_hits_by_read(iter_last_maf_hits(align_output, query_lengths=seqlens)):
        seen.add(bait_id)
        info = id_info.get(bait_id) or parse_bait_id(bait_id, seqlens.get(bait_id, 0))
        nominal_target = target_map.get(info.ref_hint) if info.ref_hint else None
        rows.append(evaluate_bait(
            bait_id, seqlens.get(bait_id, 0), hits,
            ref_hint=info.ref_hint,
            nominal_target_taxid=nominal_target,
            target_taxids=target_taxids,
            risk_kingdoms=risk_kingdoms,
            classifier=classifier,
            taxonomy=taxonomy,
            margin_threshold=margin_threshold,
        ))

    # Baits with zero NT hits at all never appear in the alignment output, so
    # group_hits_by_read() never sees them — without this pass they would
    # silently vanish from the report instead of surfacing as the (very real,
    # very informative) "target_unresolved" / no-evidence case.
    for bait_id in seqlens:
        if bait_id in seen:
            continue
        info = id_info.get(bait_id) or parse_bait_id(bait_id, seqlens.get(bait_id, 0))
        nominal_target = target_map.get(info.ref_hint) if info.ref_hint else None
        rows.append(evaluate_bait(
            bait_id, seqlens.get(bait_id, 0), [],
            ref_hint=info.ref_hint,
            nominal_target_taxid=nominal_target,
            target_taxids=target_taxids,
            risk_kingdoms=risk_kingdoms,
            classifier=classifier,
            taxonomy=taxonomy,
            margin_threshold=margin_threshold,
        ))

    return rows


BAIT_EVAL_FIELDS = [
    "bait_id", "ref_hint", "seqlen", "target_taxid", "target_resolved",
    "assigned_taxid", "assigned_name", "assigned_rank",
    "sim_category", "lineage_recall", "lineage_divergence", "tas",
    "n_hits_raw", "best_target_score", "best_offtarget_score", "best_offtarget_kingdom",
    "competition_margin_fraction", "matches_other_target_in_panel", "recommendation",
]


def bait_eval_rows_to_dicts(rows: Sequence[BaitEvalRow]) -> List[Dict[str, object]]:
    out = []
    for r in rows:
        d = {
            "bait_id": r.bait_id,
            "ref_hint": r.ref_hint or "",
            "seqlen": r.seqlen,
            "target_taxid": r.target_taxid or "",
            "target_resolved": r.target_resolved,
            "assigned_taxid": r.assigned_taxid,
            "assigned_name": r.assigned_name,
            "assigned_rank": r.assigned_rank,
            "sim_category": r.sim_category,
            "lineage_recall": round(r.lineage_recall, 6),
            "lineage_divergence": round(r.lineage_divergence, 6),
            "tas": round(r.tas, 6),
            "n_hits_raw": r.n_hits_raw,
            "best_target_score": round(r.best_target_score, 3),
            "best_offtarget_score": round(r.best_offtarget_score, 3),
            "best_offtarget_kingdom": r.best_offtarget_kingdom,
            "competition_margin_fraction": (
                round(r.competition_margin_fraction, 6) if r.competition_margin_fraction is not None else ""
            ),
            "matches_other_target_in_panel": r.matches_other_target_in_panel,
            "recommendation": r.recommendation,
        }
        out.append(d)
    return out


def write_bait_eval_tsv(path: str | Path, rows: Sequence[BaitEvalRow]) -> None:
    write_tsv(path, bait_eval_rows_to_dicts(rows), BAIT_EVAL_FIELDS)


def summarize_bait_eval(rows: Sequence[BaitEvalRow]) -> Dict[str, object]:
    """Aggregate counts for the run-level summary: one row per recommendation
    tier and one per Dimension-A category, plus overall bait/target counts."""
    tier_counts: Dict[str, int] = {t: 0 for t in RECOMMENDATION_TIERS}
    category_counts: Dict[str, int] = {c.value: 0 for c in SimCategory}
    for r in rows:
        tier_counts[r.recommendation] = tier_counts.get(r.recommendation, 0) + 1
        category_counts[r.sim_category] = category_counts.get(r.sim_category, 0) + 1
    return {
        "n_baits": len(rows),
        "n_target_unresolved": sum(1 for r in rows if not r.target_resolved),
        "tier_counts": tier_counts,
        "category_counts": category_counts,
    }


def write_bait_eval_summary(path: str | Path, rows: Sequence[BaitEvalRow]) -> None:
    summary = summarize_bait_eval(rows)
    out_rows: List[Dict[str, object]] = [{"metric": "n_baits", "value": summary["n_baits"]},
                                          {"metric": "n_target_unresolved", "value": summary["n_target_unresolved"]}]
    for tier, count in summary["tier_counts"].items():
        out_rows.append({"metric": f"recommendation.{tier}", "value": count})
    for cat, count in summary["category_counts"].items():
        out_rows.append({"metric": f"sim_category.{cat}", "value": count})
    write_tsv(path, out_rows, ["metric", "value"])


def keep_tier_fasta(bait_fasta: str | Path, rows: Sequence[BaitEvalRow], output: str | Path,
                     keep_tiers: Sequence[str] = ("target_specific", "borderline")) -> int:
    """Write a bare bait FASTA containing only baits in *keep_tiers*.

    Same header/sequence format as the input (no T7/primer sites added), so
    the result round-trips directly into FlyForgeAudit's ``opool`` mode for
    building the final synthesizable oligo pool from the filtered panel.
    Returns the number of baits written.
    """
    keep_ids = {r.bait_id for r in rows if r.recommendation in keep_tiers}
    written = 0
    out_path = Path(output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with Path(bait_fasta).open("r", encoding="utf-8") as src, out_path.open("w", encoding="utf-8") as dst:
        keep = False
        for line in src:
            if line.startswith(">"):
                bait_id = line[1:].strip().split()[0]
                keep = bait_id in keep_ids
                if keep:
                    written += 1
            if keep:
                dst.write(line)
    return written
