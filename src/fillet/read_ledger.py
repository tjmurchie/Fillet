"""read_ledger — read-fate ledger: per-read pipeline history and sequence.

This module is being built incrementally across the read-fate ledger plan's
phases (see FILLET_READ_FATE_LEDGER_PLAN.md). Phase 3 added the retroactive-
recovery helper for preprocessing-stage drops (reconstruct_preprocess_drops).
Phase 5 (this addition) adds the ledger builder itself: the compact-tier
column schema, LedgerRow, build_ledger(), write_ledger(), ledger_manifest().
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import tempfile
from dataclasses import dataclass, asdict, fields
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, List, Optional, Set, Tuple

from .read_fate import _status_to_fate


def _iter_fasta(path: Path) -> Iterator[Tuple[str, str]]:
    """Yield (read_id, sequence) pairs from a FASTA file, in file order,
    O(1) memory (one record buffered at a time)."""
    name = None
    seq_parts: list = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq_parts)
                name = line[1:]
                seq_parts = []
            else:
                seq_parts.append(line)
        if name is not None:
            yield name, "".join(seq_parts)


def _iter_dropped_by_coiteration(parent_path: Path, child_path: Path) -> Iterator[Tuple[str, str]]:
    """Yield (read_id, sequence) for every record present in *parent_path*
    but absent from *child_path*, assuming *child_path* is an ORDER-
    PRESERVING subsequence of *parent_path* (true for every Fillet
    preprocessing stage -- each stage streams its input in order and writes
    kept records in the same order, never reordering or re-inserting).

    O(1) memory: two-pointer co-iteration, never buffers more than one
    record from each file at a time. This is the retroactive-recovery path
    for runs made before Phase 3's dropped_path/dropped_tsv_path tracking
    existed -- reconstructs the same information from files already on
    disk, no re-run required (read-fate ledger plan Part 1.2(c), Gap C6).
    """
    child_iter = _iter_fasta(child_path)
    next_child = next(child_iter, None)
    for read_id, seq in _iter_fasta(parent_path):
        if next_child is not None and next_child[0] == read_id:
            next_child = next(child_iter, None)
        else:
            yield read_id, seq
    if next_child is not None:
        # child had a record the parent didn't -- child is not actually an
        # order-preserving subsequence of parent (a real precondition
        # violation), surfaced rather than silently miscounting.
        raise ValueError(
            f"{child_path} is not an order-preserving subsequence of {parent_path} "
            f"(unexpected extra record: {next_child[0]!r})"
        )


def reconstruct_preprocess_drops(
    prep_dir: str | Path,
    sample_id: str,
) -> Iterator[Dict[str, str]]:
    """Retroactively recover adapter-remnant and dedup drops (read_id +
    sequence) for a sample preprocessed BEFORE Phase 3's live tracking
    (``track_read_fate``) existed, from files ``preprocess_reads()`` already
    leaves on disk: ``{sample_id}.trimmed.fasta`` (or ``.from_bam.fasta`` for
    BAM input) -> ``{sample_id}.adapter-checked.fasta`` ->
    ``{sample_id}.dedup.fasta``.

    Yields one dict per dropped read: ``{"read_id", "sequence",
    "dropped_at"}`` where ``dropped_at`` is ``"adapter_remnant"`` or
    ``"dedup"``. O(1) memory throughout (streaming generator, no full-file
    loads) -- suitable for tens-of-millions-of-reads samples.

    Handles the case where ``filter_adapters_fasta()`` removed zero reads: in
    that case ``adapter-checked.fasta`` is byte-identical in content to
    ``trimmed.fasta`` (``preprocess_reads()`` only advances its own internal
    ``work_fasta`` pointer past it when something was actually removed), so
    co-iterating still correctly yields zero drops rather than requiring
    special-casing which file was "really" used downstream.

    Missing files are handled gracefully: if ``adapter-checked.fasta``
    doesn't exist (``adapter_check`` was off for that run), that stage is
    skipped and dedup drops are recovered directly against the root FASTA
    instead. Only recovers read_id + sequence -- the richer detail live
    tracking captures (adapter pattern/offset/mismatches, duplicate_of) is
    not recoverable retroactively and is left blank by callers that need it.
    """
    prep_dir = Path(prep_dir)
    root = prep_dir / f"{sample_id}.trimmed.fasta"
    if not root.exists():
        root = prep_dir / f"{sample_id}.from_bam.fasta"
    checked = prep_dir / f"{sample_id}.adapter-checked.fasta"
    deduped = prep_dir / f"{sample_id}.dedup.fasta"

    if not deduped.exists():
        raise FileNotFoundError(f"dedup.fasta not found for {sample_id!r} under {prep_dir}")

    dedup_predecessor = checked if checked.exists() else root
    if not dedup_predecessor.exists():
        raise FileNotFoundError(
            f"neither adapter-checked.fasta nor a root (trimmed/from_bam) fasta "
            f"found for {sample_id!r} under {prep_dir}"
        )

    if checked.exists() and root.exists():
        for read_id, seq in _iter_dropped_by_coiteration(root, checked):
            yield {"read_id": read_id, "sequence": seq, "dropped_at": "adapter_remnant"}

    for read_id, seq in _iter_dropped_by_coiteration(dedup_predecessor, deduped):
        yield {"read_id": read_id, "sequence": seq, "dropped_at": "dedup"}


# ── Phase 5: the ledger itself (compact tier) ───────────────────────────────

# Ordered so the first ten columns answer "what happened and why" without
# scrolling (plan Part 2.4). Every value is stored as str -- the ledger's
# only consumers are CSV/TSV writers and later re-parsers, so a single
# uniform type avoids coercion errors on missing/malformed upstream data.
LEDGER_COMPACT_FIELDS: Tuple[str, ...] = (
    # Identity (6)
    "ledger_key", "sample_id", "read_id", "read_occurrence", "template_id", "mate",
    # Verdict (4) -- the columns Tyler actually asked for
    "final_fate", "fate_stage", "decision_maker", "decision_detail",
    # Stage 0 preprocessing (11)
    "stage0_status", "stage0_tool", "raw_len", "adapter_trimmed", "merged", "post_trim_len",
    "adapter_remnant_pattern", "adapter_remnant_offset", "adapter_remnant_mismatches",
    "dedup_status", "dedup_representative_id",
    # Sequence (2)
    "sequence", "sequence_stage",
    # Stage 1 screening (5, informational -- never gates fate_stage)
    "kraken_status", "kraken_taxid", "kraken_name", "kraken_hit_groups", "kraken_taxid_in_last_db",
    # Stage 2 alignment / hit filtering (5)
    "n_hits_raw", "n_hits_taxid_unresolved", "n_hits_used", "hit_filter_reason", "hit_filter_breakdown",
    # Stage 3 best hit (11)
    "best_subject_id", "best_hit_taxid", "best_hit_name", "best_bitscore", "best_evalue",
    "best_pident", "best_qcov", "best_aln_len", "best_sstart", "best_send", "best_slen",
    # Stage 4 RELIC-LCA (13)
    "status", "assigned_taxid", "assigned_name", "assigned_rank", "posterior", "entropy",
    "lca_taxid", "lca_name", "second_path_taxid", "second_path_name", "second_path_posterior",
    "em_refined", "mean_hit_uniqueness",
    # Stage 4b damage / locus (7)
    "damage_ct_5p", "damage_ga_3p", "damage_score", "damage_computable", "damage_log_lr",
    "is_barcode_dominant", "locus_type", "best_barcode_weight",
    # Stage 5 post-classification (2)
    "excluded_by_filter", "taxon_survived_to_report",
)

# `full` tier appends the verbose tree-walk trace and the raw candidate-hit
# evidence -- 94% of every row's bytes on real data (plan Part 2.2), which is
# exactly why they're opt-in rather than always included.
LEDGER_FULL_EXTRA_FIELDS: Tuple[str, ...] = ("reason", "alignment_evidence_json")
LEDGER_FULL_FIELDS: Tuple[str, ...] = LEDGER_COMPACT_FIELDS + LEDGER_FULL_EXTRA_FIELDS

# fate_stage: closed vocabulary, every value build_ledger() can produce.
FATE_STAGES: Tuple[str, ...] = (
    "preprocess_trim", "preprocess_adapter_remnant", "preprocess_dedup",
    "alignment", "hit_filter", "relic_lca", "post_filter", "passed",
)

# decision_maker: the STATIC values build_ledger() can produce. Two are
# dynamic prefixes, not literal members of this set -- see
# decision_maker_is_valid() below, which is the actual closed-vocabulary
# check (a plain `in DECISION_MAKERS` would reject every real
# hit_filter/post_filter row, since those two are legitimately parameterized
# by the exact predicate/filter name that fired).
DECISION_MAKERS: Tuple[str, ...] = (
    "",  # passed reads have no decision to explain
    "fastp:length_filter", "fastp:quality_filter", "fastp:too_many_n",
    "fastp:too_long", "fastp:low_complexity",
    "AdapterRemoval:discarded",
    "filter_adapters_fasta",
    "dedup_fasta",
    "lastal:no_alignment",
    "iter_last_maf_hits:taxid_unresolved",
    "RelicLCAClassifier._hit_passes",
    "RelicLCAClassifier._walk_tree",
    "RelicLCAClassifier._walk_tree:lca_too_broad",
    "em_coherence_lift",
    "_apply_rank_cap",
)
_DECISION_MAKER_DYNAMIC_PREFIXES: Tuple[str, ...] = (
    "RelicLCAClassifier._hit_passes:",  # + one of relic_lca._hit_reject_reason()'s 8 values
    "summarize_assignments:",           # + the exact hard-filter name that fired
)


def decision_maker_is_valid(value: str) -> bool:
    """True if *value* is a real decision_maker build_ledger() can produce --
    either a literal DECISION_MAKERS member or one of the two dynamic,
    colon-parameterized forms (hit-filter predicate name / hard-filter
    name), which cannot be enumerated as a flat closed set since their
    suffix is itself an open-ended-but-well-defined identifier."""
    if value in DECISION_MAKERS:
        return True
    return any(value.startswith(p) and len(value) > len(p) for p in _DECISION_MAKER_DYNAMIC_PREFIXES)


@dataclass
class LedgerRow:
    """One row of the read-fate ledger. All fields default to "" (blank) --
    build_ledger() degrades gracefully when an optional input is absent,
    per the design in plan Part 4, Phase 5: every missing input yields
    blanks plus a manifest note, never a crash."""
    ledger_key: str = ""
    sample_id: str = ""
    read_id: str = ""
    read_occurrence: str = ""
    template_id: str = ""
    mate: str = ""
    final_fate: str = ""
    fate_stage: str = ""
    decision_maker: str = ""
    decision_detail: str = ""
    stage0_status: str = ""
    stage0_tool: str = ""
    raw_len: str = ""
    adapter_trimmed: str = ""
    merged: str = ""
    post_trim_len: str = ""
    adapter_remnant_pattern: str = ""
    adapter_remnant_offset: str = ""
    adapter_remnant_mismatches: str = ""
    dedup_status: str = ""
    dedup_representative_id: str = ""
    sequence: str = ""
    sequence_stage: str = ""
    kraken_status: str = ""
    kraken_taxid: str = ""
    kraken_name: str = ""
    kraken_hit_groups: str = ""
    kraken_taxid_in_last_db: str = ""
    n_hits_raw: str = ""
    n_hits_taxid_unresolved: str = ""
    n_hits_used: str = ""
    hit_filter_reason: str = ""
    hit_filter_breakdown: str = ""
    best_subject_id: str = ""
    best_hit_taxid: str = ""
    best_hit_name: str = ""
    best_bitscore: str = ""
    best_evalue: str = ""
    best_pident: str = ""
    best_qcov: str = ""
    best_aln_len: str = ""
    best_sstart: str = ""
    best_send: str = ""
    best_slen: str = ""
    status: str = ""
    assigned_taxid: str = ""
    assigned_name: str = ""
    assigned_rank: str = ""
    posterior: str = ""
    entropy: str = ""
    lca_taxid: str = ""
    lca_name: str = ""
    second_path_taxid: str = ""
    second_path_name: str = ""
    second_path_posterior: str = ""
    em_refined: str = ""
    mean_hit_uniqueness: str = ""
    damage_ct_5p: str = ""
    damage_ga_3p: str = ""
    damage_score: str = ""
    damage_computable: str = ""
    damage_log_lr: str = ""
    is_barcode_dominant: str = ""
    locus_type: str = ""
    best_barcode_weight: str = ""
    excluded_by_filter: str = ""
    taxon_survived_to_report: str = ""
    reason: str = ""
    alignment_evidence_json: str = ""


def _template_and_mate(read_id: str, origin_mate: str = "") -> Tuple[str, str]:
    """template_id = read_id with a trailing /1 or /2 mate suffix stripped;
    mate is the caller-supplied provenance tag when known, else inferred
    from the suffix itself (plan Part 2.1)."""
    if read_id.endswith("/1") or read_id.endswith("/2"):
        return read_id[:-2], (origin_mate or read_id[-1].replace("1", "R1").replace("2", "R2"))
    return read_id, (origin_mate or "merged")


def _fate_stage_and_decision(
    fate: str, hit_filter_reason: str, reason: str,
) -> Tuple[str, str]:
    """Map a read_fate._status_to_fate() key to (fate_stage, decision_maker).
    Single source of truth for this mapping so build_ledger()'s several
    branches (assignment rows, retro-reconstructed drops) stay consistent."""
    if fate == "assigned":
        return "passed", ""
    if fate == "no_alignments":
        return "alignment", "lastal:no_alignment"
    if fate == "unclassified_no_hits":
        if hit_filter_reason:
            return "hit_filter", f"RelicLCAClassifier._hit_passes:{hit_filter_reason}"
        return "hit_filter", "RelicLCAClassifier._hit_passes"
    if fate == "unclassified_lca_broad":
        return "relic_lca", "RelicLCAClassifier._walk_tree:lca_too_broad"
    if fate == "unclassified_em_demoted":
        return "relic_lca", "em_coherence_lift"
    if fate == "unclassified_rank_capped":
        return "relic_lca", "_apply_rank_cap"
    return "relic_lca", "RelicLCAClassifier._walk_tree"


def _load_tsv_dict(path: Optional[str | Path], key_col: str) -> Dict[str, Dict[str, str]]:
    """Load a TSV into {key_col value: row dict}, or {} if path is None/
    missing. Used for the Stage 0/1 enrichment joins below -- a real memory
    tradeoff for a large sample (documented on build_ledger() itself), not
    a streaming join; acceptable for the samples Fillet can classify in one
    pass today (plan D5), revisit if/when streaming classification lands."""
    if not path or not Path(path).exists():
        return {}
    out: Dict[str, Dict[str, str]] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            k = row.get(key_col)
            if k:
                out[k] = row
    return out


def build_ledger(
    sample_id: str,
    *,
    assignments_tsv_path: Optional[str | Path] = None,
    dedup_fasta_path: Optional[str | Path] = None,
    filter_removals_path: Optional[str | Path] = None,
    origin_tsv_path: Optional[str | Path] = None,
    adapter_dropped_tsv_path: Optional[str | Path] = None,
    dedup_dropped_tsv_path: Optional[str | Path] = None,
    kraken_per_read_path: Optional[str | Path] = None,
    kraken_fmt: str = "krakenuniq",
    kraken_taxid_in_last_db: Optional[Set[str]] = None,
    taxonomy: Optional[Any] = None,
) -> Iterator[LedgerRow]:
    """Stream one LedgerRow per input read record, spanning preprocessing ->
    screening -> alignment -> hit filtering -> RELIC-LCA -> post-
    classification taxon filters (plan Part 2).

    Every parameter besides *sample_id* is optional and independently
    missing-tolerant: an absent file yields blank columns for the rows that
    would have come from it, never a crash or a skipped population (plan
    Part 4, Phase 5's own design note). The four read populations are
    combined in this fixed order, each keyed by read_id with a per-read_id
    occurrence counter shared across all of them (real data has duplicate
    read IDs -- 86,016 records under 32,741 distinct IDs on one measured
    sample -- see plan Part 1.2(e)):

      1. Reads with a read_assignments.tsv row (assigned, no_candidate_hits,
         and -- when emit_unaligned was used -- no_alignment reads too).
      2. Reads dropped at the adapter-remnant check (adapter_dropped_tsv_path).
      3. Reads dropped at dedup (dedup_dropped_tsv_path).
      4. Reads present in dedup.fasta but absent from population 1 -- the
         invisible zero-alignment population this whole plan exists to
         close (only reachable when emit_unaligned was NOT used at
         classification time; otherwise population 1 already covers them
         and this population is empty).

    kraken_taxid_in_last_db: the post-threshold screener taxid set (plan
    Part 3/4, Gap D) -- when given alongside kraken_per_read_path, populates
    the single most valuable screening column: "Kraken called this read
    taxid X; did X survive screening into the subset LAST DB". Screening
    never gates fate_stage regardless (informational only).
    """
    occurrence: Dict[str, int] = {}

    def _next_occurrence(rid: str) -> int:
        n = occurrence.get(rid, 0)
        occurrence[rid] = n + 1
        return n

    def _ledger_key(rid: str, occ: int) -> str:
        return f"{sample_id}::{rid}::{occ}"

    origin_by_id = _load_tsv_dict(origin_tsv_path, "read_id")
    kraken_by_id: Dict[str, Dict[str, str]] = {}
    if kraken_per_read_path and Path(kraken_per_read_path).exists():
        from .krakenutils import parse_krakenuniq_per_read
        for rec in parse_krakenuniq_per_read(kraken_per_read_path, fmt=kraken_fmt):
            kraken_by_id[rec["read_id"]] = rec

    removed_by_taxid: Dict[str, str] = {}
    if filter_removals_path and Path(filter_removals_path).exists():
        with open(filter_removals_path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("sample_id", sample_id) == sample_id:
                    removed_by_taxid[row["taxid"]] = row["filter_name"]

    def _kraken_fields(rid: str, template_id: str) -> Tuple[str, str, str, str, str]:
        kr = kraken_by_id.get(rid) or kraken_by_id.get(template_id)
        if not kr:
            return "", "", "", "", ""
        taxid = kr.get("taxid", "")
        name = taxonomy.name(taxid) if (taxonomy is not None and taxid and taxid != "0") else ""
        in_db = ""
        if kraken_taxid_in_last_db is not None and taxid:
            in_db = str(int(taxid in kraken_taxid_in_last_db))
        fifth = kr.get("hit_groups", kr.get("lca_map", ""))
        return kr.get("status", ""), taxid, name, fifth, in_db

    consumed_ids: Set[str] = set()

    # ── Population 1: read_assignments.tsv ──────────────────────────────
    if assignments_tsv_path and Path(assignments_tsv_path).exists():
        with open(assignments_tsv_path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                rid = row.get("read_id", "")
                if not rid:
                    continue
                consumed_ids.add(rid)
                occ = _next_occurrence(rid)
                origin_row = origin_by_id.get(rid, {})
                template_id, mate = _template_and_mate(rid, origin_row.get("mate", ""))
                status = row.get("status", "") or ""
                fate = _status_to_fate(status)
                assigned_taxid = row.get("assigned_taxid", "0") or "0"
                hit_filter_reason = row.get("hit_filter_reason", "")
                fate_stage, decision_maker = _fate_stage_and_decision(
                    fate, hit_filter_reason, row.get("reason", ""),
                )
                excluded_by = ""
                taxon_survived = ""
                if assigned_taxid not in ("0", ""):
                    excluded_by = removed_by_taxid.get(assigned_taxid, "")
                    taxon_survived = str(int(not excluded_by))
                    if excluded_by:
                        fate = "excluded_by_filter"
                        fate_stage = "post_filter"
                        decision_maker = f"summarize_assignments:{excluded_by}"
                k_status, k_taxid, k_name, k_fifth, k_in_db = _kraken_fields(rid, template_id)
                yield LedgerRow(
                    ledger_key=_ledger_key(rid, occ), sample_id=sample_id,
                    read_id=rid, read_occurrence=str(occ),
                    template_id=template_id, mate=mate,
                    final_fate=fate, fate_stage=fate_stage,
                    decision_maker=decision_maker,
                    decision_detail=(row.get("reason", "") or "")[:160],
                    sequence=row.get("read_sequence", ""),
                    sequence_stage="dedup" if row.get("read_sequence") else "unavailable",
                    kraken_status=k_status, kraken_taxid=k_taxid, kraken_name=k_name,
                    kraken_hit_groups=k_fifth, kraken_taxid_in_last_db=k_in_db,
                    n_hits_raw=row.get("n_hits_raw", ""),
                    n_hits_used=row.get("n_hits_used", ""),
                    hit_filter_reason=hit_filter_reason,
                    hit_filter_breakdown=row.get("hit_filter_breakdown", ""),
                    best_subject_id=row.get("best_subject_id", ""),
                    best_hit_taxid=row.get("best_hit_taxid", ""),
                    best_hit_name=row.get("best_hit_name", ""),
                    best_bitscore=row.get("best_bitscore", ""),
                    best_evalue=row.get("best_evalue", ""),
                    best_pident=row.get("best_pident", ""),
                    best_qcov=row.get("best_qcov", ""),
                    best_aln_len=row.get("best_aln_len", ""),
                    best_sstart=row.get("best_sstart", ""),
                    best_send=row.get("best_send", ""),
                    best_slen=row.get("best_slen", ""),
                    status=status, assigned_taxid=assigned_taxid,
                    assigned_name=row.get("assigned_name", ""),
                    assigned_rank=row.get("assigned_rank", ""),
                    posterior=row.get("posterior", ""), entropy=row.get("entropy", ""),
                    lca_taxid=row.get("lca_taxid", ""), lca_name=row.get("lca_name", ""),
                    second_path_taxid=row.get("second_path_taxid", ""),
                    second_path_name=row.get("second_path_name", ""),
                    second_path_posterior=row.get("second_path_posterior", ""),
                    em_refined=row.get("em_refined", ""),
                    mean_hit_uniqueness=row.get("mean_hit_uniqueness", ""),
                    damage_ct_5p=row.get("damage_ct_5p", ""),
                    damage_ga_3p=row.get("damage_ga_3p", ""),
                    damage_score=row.get("damage_score", ""),
                    damage_computable=row.get("damage_computable", ""),
                    damage_log_lr=row.get("damage_log_lr", ""),
                    is_barcode_dominant=row.get("is_barcode_dominant", ""),
                    locus_type=row.get("locus_type", ""),
                    best_barcode_weight=row.get("best_barcode_weight", ""),
                    excluded_by_filter=excluded_by,
                    taxon_survived_to_report=taxon_survived,
                    reason=row.get("reason", ""),
                    alignment_evidence_json=row.get("alignment_evidence_json", ""),
                )

    # ── Population 2: dropped at the adapter-remnant check ──────────────
    if adapter_dropped_tsv_path and Path(adapter_dropped_tsv_path).exists():
        with open(adapter_dropped_tsv_path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                rid = row.get("read_id", "")
                if not rid:
                    continue
                occ = _next_occurrence(rid)
                template_id, mate = _template_and_mate(rid, origin_by_id.get(rid, {}).get("mate", ""))
                pattern = row.get("pattern", "")
                offset = row.get("offset", "")
                mismatches = row.get("mismatches", "")
                detail = f"pattern={pattern} offset={offset} mismatches={mismatches}"[:160]
                yield LedgerRow(
                    ledger_key=_ledger_key(rid, occ), sample_id=sample_id,
                    read_id=rid, read_occurrence=str(occ),
                    template_id=template_id, mate=mate,
                    final_fate="dropped_adapter", fate_stage="preprocess_adapter_remnant",
                    decision_maker="filter_adapters_fasta", decision_detail=detail,
                    sequence=row.get("sequence", ""), sequence_stage="trimmed",
                    adapter_remnant_pattern=pattern, adapter_remnant_offset=offset,
                    adapter_remnant_mismatches=mismatches,
                )

    # ── Population 3: dropped at dedup ───────────────────────────────────
    if dedup_dropped_tsv_path and Path(dedup_dropped_tsv_path).exists():
        with open(dedup_dropped_tsv_path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                rid = row.get("read_id", "")
                if not rid:
                    continue
                occ = _next_occurrence(rid)
                template_id, mate = _template_and_mate(rid, origin_by_id.get(rid, {}).get("mate", ""))
                rep = row.get("duplicate_of", "")
                yield LedgerRow(
                    ledger_key=_ledger_key(rid, occ), sample_id=sample_id,
                    read_id=rid, read_occurrence=str(occ),
                    template_id=template_id, mate=mate,
                    final_fate="dropped_dedup", fate_stage="preprocess_dedup",
                    decision_maker="dedup_fasta",
                    decision_detail=f"duplicate_of={rep}"[:160],
                    sequence=row.get("sequence", ""), sequence_stage="adapter_checked",
                    dedup_status="dropped", dedup_representative_id=rep,
                )

    # ── Population 4: the invisible zero-alignment gap ───────────────────
    # Reads present in dedup.fasta (passed all of preprocessing) but with NO
    # row anywhere above -- the exact population this plan's investigation
    # measured at 10-22% of all preprocessed reads on real data. Only
    # non-empty when emit_unaligned was NOT used at classification time
    # (with it on, these reads already have unclassified:no_alignment rows
    # in population 1 and are excluded here via consumed_ids).
    if dedup_fasta_path and Path(dedup_fasta_path).exists():
        for rid, seq in _iter_fasta(Path(dedup_fasta_path)):
            if rid in consumed_ids:
                continue
            occ = _next_occurrence(rid)
            template_id, mate = _template_and_mate(rid, origin_by_id.get(rid, {}).get("mate", ""))
            k_status, k_taxid, k_name, k_fifth, k_in_db = _kraken_fields(rid, template_id)
            yield LedgerRow(
                ledger_key=_ledger_key(rid, occ), sample_id=sample_id,
                read_id=rid, read_occurrence=str(occ),
                template_id=template_id, mate=mate,
                final_fate="no_alignments", fate_stage="alignment",
                decision_maker="lastal:no_alignment",
                decision_detail="Read had zero LAST alignment blocks (retroactively closed gap).",
                sequence=seq, sequence_stage="dedup",
                kraken_status=k_status, kraken_taxid=k_taxid, kraken_name=k_name,
                kraken_hit_groups=k_fifth, kraken_taxid_in_last_db=k_in_db,
                n_hits_raw="0", status="unclassified:no_alignment", assigned_taxid="0",
            )


def ledger_row_to_dict(row: LedgerRow, tier: str = "compact") -> Dict[str, str]:
    """Project a LedgerRow to the column subset *tier* actually writes."""
    d = asdict(row)
    field_list = LEDGER_FULL_FIELDS if tier == "full" else LEDGER_COMPACT_FIELDS
    return {k: d.get(k, "") for k in field_list}


def write_ledger(
    rows: Iterable[LedgerRow],
    path: str | Path,
    tier: str = "compact",
    fmt: str = "csv.gz",
) -> Dict[str, int]:
    """Stream *rows* to *path* in the given tier/format.

    fmt: one of "csv.gz" (default), "tsv.gz", "csv", "tsv". Compression and
    delimiter are independent of tier -- e.g. "full" + "tsv" is valid.
    Streaming throughout: rows are written as they're consumed from the
    *rows* iterable, never buffered as a full list (plan Part 2.3/2.2).

    Returns {"n_rows": int} -- ledger_manifest() wraps this with the rest of
    the manifest fields (sha256, tier, tool-version metadata, etc.).
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    delimiter = "\t" if fmt.startswith("tsv") else ","
    field_list = LEDGER_FULL_FIELDS if tier == "full" else LEDGER_COMPACT_FIELDS
    gz = fmt.endswith(".gz")

    opener = gzip.open(path, "wt", encoding="utf-8", newline="") if gz \
        else open(path, "w", encoding="utf-8", newline="")
    n_rows = 0
    with opener as fh:
        writer = csv.DictWriter(fh, fieldnames=list(field_list), delimiter=delimiter)
        writer.writeheader()
        for row in rows:
            writer.writerow(ledger_row_to_dict(row, tier=tier))
            n_rows += 1
    return {"n_rows": n_rows}


def ledger_manifest(
    path: str | Path,
    tier: str,
    n_rows: int,
    reconciliation: Optional[Dict[str, object]] = None,
) -> Dict[str, object]:
    """Build the {sample}.read_ledger.manifest.json content: tier, row
    count, sha256 of the ledger file, and (when available) the same
    reconciliation block Phase 0 writes to pipeline_summary.json, so a
    reader can sanity-check the ledger against the rest of the run without
    re-deriving anything."""
    path = Path(path)
    sha256 = ""
    if path.exists():
        h = hashlib.sha256()
        with path.open("rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        sha256 = h.hexdigest()
    manifest: Dict[str, object] = {
        "ledger_path": str(path),
        "tier": tier,
        "n_rows": n_rows,
        "sha256": sha256,
        "fields": list(LEDGER_FULL_FIELDS if tier == "full" else LEDGER_COMPACT_FIELDS),
    }
    if reconciliation is not None:
        manifest["reconciliation"] = reconciliation
    return manifest


def rebuild_ledger(
    outdir: str | Path,
    sample_id: str,
    tier: str = "compact",
    fmt: str = "csv.gz",
) -> Dict[str, object]:
    """Retroactively build a read-fate ledger for a run completed BEFORE
    ``track_read_fate``/``emit_unaligned_reads`` existed, from files
    already on disk -- no re-run required (``fillet read-fate
    --rebuild-ledger``).

    Recovers what reconstruct_preprocess_drops() can (adapter-remnant and
    dedup drops: read_id + sequence, not the richer live-tracked detail --
    pattern/offset/mismatches, duplicate_of -- which isn't derivable after
    the fact) into temporary TSVs matching build_ledger()'s expected
    dropped-file column formats, then delegates to build_ledger() exactly
    as a live ``--read-ledger`` run would.

    The zero-alignment population (build_ledger()'s Population 4) needs no
    MAF at all here -- it is already computed purely as "present in
    dedup.fasta, absent from read_assignments.tsv" -- so no on-disk MAF
    join is needed for the retroactive case either, despite the MAF not
    being in query-FASTA order (plan Part 1.2(d)): that fact only matters
    for a hypothetical *finer* retroactive distinction (genuinely-
    unaligned vs. aligned-but-taxid-unresolved), which build_ledger()
    itself does not yet make for ANY run, live or retroactive (deferred --
    see the "n_hits_taxid_unresolved" column, still always blank).

    origin_tsv_path/kraken_per_read_path are NOT recoverable retroactively
    (no raw per-read screening/preprocessing-origin file was ever written
    for a pre-track_read_fate run) and are left absent; build_ledger()
    degrades those columns to blank, same as any other missing-input case.

    Returns the ledger_manifest() dict (with two extra keys,
    ``rebuilt_retroactively`` and ``recovered_adapter_remnant_drops``/
    ``recovered_dedup_drops``), after writing the ledger + manifest files
    to the same ``Analyses/<sample>/`` location a live run would use.
    """
    outdir = Path(outdir)
    prep_dir = outdir / "RunData" / sample_id / "preprocessing"
    screen_dir = outdir / "RunData" / sample_id / "screening"
    analyses_dir = outdir / "Analyses" / sample_id

    assignments_tsv_path = analyses_dir / f"{sample_id}.read_assignments.tsv"
    if not assignments_tsv_path.exists():
        # Pre-migration / bare `fillet classify` flat layout fallback.
        assignments_tsv_path = outdir / f"{sample_id}.read_assignments.tsv"
    dedup_fasta_path = prep_dir / f"{sample_id}.dedup.fasta"
    filter_removals_path = analyses_dir / f"{sample_id}.filter_removals.tsv"

    # A run that had track_read_fate=True but simply didn't request a
    # ledger at the time already has the REAL, richer files -- prefer them
    # outright over retroactive reconstruction, which only ever recovers
    # read_id + sequence (no pattern/offset/mismatches, no duplicate_of).
    # origin/kraken files have no retroactive-recovery fallback at all (see
    # this function's own docstring), so "use if present, else blank" is
    # the whole story for them.
    origin_tsv_path = prep_dir / f"{sample_id}.read_origin.tsv"
    real_adapter_dropped = prep_dir / f"{sample_id}.adapter_remnant_dropped.tsv"
    real_dedup_dropped = prep_dir / f"{sample_id}.dedup_dropped.tsv"
    kraken_per_read_path: Optional[Path] = None
    kraken_fmt = "krakenuniq"
    for _fmt, _fname in (
        ("krakenuniq", f"{sample_id}.krakenuniq.per_read.tsv.gz"),
        ("kraken2", f"{sample_id}.kraken2.per_read.tsv.gz"),
    ):
        _candidate = screen_dir / _fname
        if _candidate.exists():
            kraken_per_read_path, kraken_fmt = _candidate, _fmt
            break

    n_recovered = {"adapter_remnant": 0, "dedup": 0}
    adapter_dropped_path = real_adapter_dropped if real_adapter_dropped.exists() else None
    dedup_dropped_path = real_dedup_dropped if real_dedup_dropped.exists() else None

    with tempfile.TemporaryDirectory(prefix="fillet_rebuild_ledger_") as _tmp:
        tmp_dir = Path(_tmp)
        tmp_adapter_dropped = tmp_dir / "adapter_remnant_dropped.tsv"
        tmp_dedup_dropped = tmp_dir / "dedup_dropped.tsv"

        # Only fall back to reconstruction for whichever of the two the
        # real file didn't already cover.
        if (adapter_dropped_path is None or dedup_dropped_path is None) and dedup_fasta_path.exists():
            try:
                with open(tmp_adapter_dropped, "w", newline="", encoding="utf-8") as _af, \
                     open(tmp_dedup_dropped, "w", newline="", encoding="utf-8") as _df:
                    _aw = csv.writer(_af, delimiter="\t")
                    _dw = csv.writer(_df, delimiter="\t")
                    _aw.writerow(["read_id", "sequence", "pattern", "offset", "mismatches"])
                    _dw.writerow(["read_id", "duplicate_of", "sequence"])
                    for rec in reconstruct_preprocess_drops(prep_dir, sample_id):
                        if rec["dropped_at"] == "adapter_remnant":
                            _aw.writerow([rec["read_id"], rec["sequence"], "", "", ""])
                            n_recovered["adapter_remnant"] += 1
                        else:
                            _dw.writerow([rec["read_id"], "", rec["sequence"]])
                            n_recovered["dedup"] += 1
                if adapter_dropped_path is None and n_recovered["adapter_remnant"]:
                    adapter_dropped_path = tmp_adapter_dropped
                if dedup_dropped_path is None and n_recovered["dedup"]:
                    dedup_dropped_path = tmp_dedup_dropped
            except FileNotFoundError:
                # Preprocessing intermediates incomplete/already cleaned up for
                # this run -- degrade to no recovered drops rather than fail
                # the whole rebuild; assignments + dedup.fasta alone still
                # close the (larger) zero-alignment gap via Population 4.
                pass

        rows = build_ledger(
            sample_id,
            assignments_tsv_path=assignments_tsv_path if assignments_tsv_path.exists() else None,
            dedup_fasta_path=dedup_fasta_path if dedup_fasta_path.exists() else None,
            filter_removals_path=filter_removals_path if filter_removals_path.exists() else None,
            origin_tsv_path=origin_tsv_path if origin_tsv_path.exists() else None,
            adapter_dropped_tsv_path=adapter_dropped_path,
            dedup_dropped_tsv_path=dedup_dropped_path,
            kraken_per_read_path=kraken_per_read_path,
            kraken_fmt=kraken_fmt,
        )
        ledger_path = analyses_dir / f"{sample_id}.read_ledger.{fmt}"
        stats = write_ledger(rows, ledger_path, tier=tier, fmt=fmt)

    manifest = ledger_manifest(ledger_path, tier, stats["n_rows"])
    manifest["rebuilt_retroactively"] = True
    manifest["used_real_adapter_dropped_file"] = real_adapter_dropped.exists()
    manifest["used_real_dedup_dropped_file"] = real_dedup_dropped.exists()
    # Report only what reconstruction actually CONTRIBUTED to the ledger --
    # reconstruct_preprocess_drops() has no way to know a real file already
    # covers one category, so it still counts that category's drops even
    # when the real file (not the reconstruction) is what build_ledger()
    # actually used.
    if real_adapter_dropped.exists():
        n_recovered["adapter_remnant"] = 0
    if real_dedup_dropped.exists():
        n_recovered["dedup"] = 0
    manifest["recovered_adapter_remnant_drops"] = n_recovered["adapter_remnant"]
    manifest["recovered_dedup_drops"] = n_recovered["dedup"]
    manifest_path = analyses_dir / f"{sample_id}.read_ledger.manifest.json"
    analyses_dir.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2, default=str), encoding="utf-8")
    manifest["manifest_path"] = str(manifest_path)
    return manifest
