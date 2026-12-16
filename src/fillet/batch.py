"""Fillet batch pipeline — run the full metagenomics pipeline on a sequencing batch.

Reads a metadata Excel/TSV/CSV file describing all libraries, then runs each
through the complete pipeline (preprocess → screen → build DB → align → classify)
with numbered output directories, resumable progress tracking, and a live-updating
stats spreadsheet.

Two-phase shared-DB design (default, use_shared_db=True)
---------------------------------------------------------
1. Preprocess + Kraken2-screen ALL samples first.
2. Union the taxid hits across ALL samples, expand via taxonomy, run blastdbcmd ONCE.
3. Align + classify each sample against the single shared LAST database.

This means blastdbcmd (the main bottleneck for large taxid lists) runs exactly once
per batch rather than once per library.  Pass --no-shared-db to fall back to the
old per-library DB behaviour.

Usage::

    fillet batch \\
      --metadata samples.xlsx \\
      --outdir /results/batch1 \\
      --kraken-db /data/krakenuniq_db \\
      --blast-db-dir /data/NCBI_NT/2026-03-31 \\
      --nodes /data/taxonomy/nodes.dmp \\
      --names /data/taxonomy/names.dmp \\
      --threads 32 --resume -y

Directory layout (v0.9+)::

    outdir/
      Libraries/                    — self-contained .fillet viewer databases
        NHB-7-Lib1.fillet
        Blank-01.fillet
        ...
        Batched-Compare/            — cross-sample comparison files
          batch.fltcomp             — all samples in one comparison view
        Merged-Replicates/          — merged-replicate working files (if defined in metadata)
      Analyses/                     — default export target for plots and reports
      Metadata/                     — pipeline parameters, software versions, manifests
        batch_metadata_copy.tsv
        software_versions.tsv
      RunData/                      — intermediate pipeline files per sample
        01_NHB-7-Lib1/
          preprocessing/
          screening/
          alignment/
            subset_last_db/
            NHB-7-Lib1.last.maf
            NHB-7-Lib1.align_work/
          logs/
      shared_last_db/               — single shared LAST DB (two-phase mode)
      batch_progress.json           — per-sample status tracking
      batch_stats.tsv / .xlsx / .json
"""
from __future__ import annotations

import dataclasses
import functools
import json
import shutil
import sys
import time
import traceback
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from .batchmeta import (load_batch_metadata, validate_batch_metadata,
                        get_merged_groups)
from .batchstats import BatchStats
from .batch_display import (
    LiveBatchDisplay, print_batch_header, print_phase_header, print_lca_settings,
    print_tools_section, print_batch_summary,
    _tui_width, _fmt_elapsed, _mini_bar, _ram_str,
)
# Aliased under its old private name so every existing call site/regression
# test in this module keeps working unchanged -- lives in benchmarking.py so
# fillet classify's own --benchmark support (cmd_classify, cli.py) can reuse it too.
from .benchmarking import finalize_benchmark_tracker as _finalize_benchmark_tracker
from .io import read_fossil_table_structured, filter_fossil_taxa_for_sample
from .plausibility import build_sample_plausibility
from .metagenome import (
    run_metagenome_pipeline, run_screening_phase,
    AlignClassifyConfig, run_sample_align_classify,
)


def _rebuild_run_exports(outdir: Path, verbose: bool) -> None:
    """Rebuild the batch folder's shared run-wide export files from the
    per-sample exports under Analyses/. Per-sample classification defers
    this (defer_combined_exports) so it runs once, not once per sample."""
    from .report import rebuild_combined_exports
    try:
        rebuild_combined_exports(outdir)
    except Exception as exc:  # noqa: BLE001
        # The per-sample exports are intact; only the run-wide copy is stale.
        print(f"  !  Could not rebuild run-wide export files in {outdir}: {exc}", file=sys.stderr)


def _discard_failed_group_outputs(outdir: Path, group_name: str, verbose: bool) -> None:
    """After a replicate-group merge fails, remove what it may have left
    half-made: the un-renamed Libraries/<group>.fillet (a successful merge
    always renames it to .fltmerge) and the group's export sidecar, whose
    presence would make every later rebuild fold the failed group's rows
    into the run-wide files. Then rebuild those files without it."""
    from .metagenome import FILLET_EXT, _DIR_ANALYSES, _DIR_LIBRARIES
    from .report import SAMPLES_SIDECAR
    for stale in (
        Path(outdir) / _DIR_LIBRARIES / f"{group_name}{FILLET_EXT}",
        Path(outdir) / _DIR_ANALYSES / group_name / SAMPLES_SIDECAR,
    ):
        try:
            stale.unlink()
        except FileNotFoundError:
            pass
        except OSError as exc:
            print(f"  !  Could not remove {stale}: {exc}", file=sys.stderr)
    _rebuild_run_exports(Path(outdir), verbose)


# ---------------------------------------------------------------------------
# Log file tee-stream — writes stdout to a file (ANSI codes stripped for file)
# ---------------------------------------------------------------------------

import re as _re
_ANSI_RE = _re.compile(r'\x1b(?:[@-Z\\-_]|\[[0-?]*[ -/]*[@-~])')


class _TeeStream:
    """Wraps sys.stdout to also write (ANSI-stripped) to a log file."""

    def __init__(self, real_stdout, log_file):
        self._real = real_stdout
        self._log = log_file

    def write(self, data: str) -> int:
        self._real.write(data)
        clean = _ANSI_RE.sub("", data)
        self._log.write(clean)
        return len(data)

    def flush(self) -> None:
        self._real.flush()
        self._log.flush()

    def isatty(self) -> bool:
        return self._real.isatty()

    def fileno(self) -> int:
        return self._real.fileno()

    def __getattr__(self, name: str):
        return getattr(self._real, name)


# Phase descriptions shown below each phase header
_PHASE1_DESC = (
    "Removing adapters and low-quality bases, deduplicating reads, then running "
    "KrakenUniq to identify which organisms are present in each sample. "
    "Taxid hits from all samples are pooled before the shared DB build."
)
_PHASE_DB_DESC = (
    "Fetching reference sequences from NCBI NT for all taxa identified by screening, "
    "curating and filtering sequences (removing predicted transcripts, duplicates, and "
    "short sequences), then building the shared LAST database for alignment."
)
_PHASE2_DESC = (
    "Aligning preprocessed reads against the shared LAST DB using score-optimal local "
    "alignment (LAST), then classifying with RELIC-LCA: reads are scored by bitscore, "
    "query coverage, identity, deamination pattern, and UniqWeight uniqueness, then "
    "assigned to taxa via EM-refined lowest common ancestor."
)


# ---------------------------------------------------------------------------
# Progress state machine (JSON-backed)
# ---------------------------------------------------------------------------

class BatchProgress:
    """Simple JSON-backed state machine for per-library pipeline status.

    Valid statuses: pending → screened → complete | failed
    """

    def __init__(self, path: Path, write_enabled: bool = True):
        self.path = path
        self._state: Dict[str, Any] = {}
        # Standalone single-sample callers (batch_bookkeeping=False in
        # run_pipeline) still want the in-memory resume-detection logic to
        # work normally -- they just don't want batch_progress.json written
        # to disk at all.
        self._write_enabled = write_enabled
        if path.exists():
            try:
                self._state = json.loads(path.read_text(encoding="utf-8"))
            except Exception:
                self._state = {}

    def status(self, lib_id: str) -> str:
        return self._state.get(lib_id, {}).get("status", "pending")

    def set_status(self, lib_id: str, status: str, **kwargs: Any) -> None:
        if lib_id not in self._state:
            self._state[lib_id] = {}
        self._state[lib_id]["status"] = status
        self._state[lib_id].update(kwargs)
        self._save()

    def sample_outdir(self, lib_id: str) -> Optional[str]:
        return self._state.get(lib_id, {}).get("outdir")

    def get_field(self, lib_id: str, field: str) -> Any:
        return self._state.get(lib_id, {}).get(field)

    def _save(self) -> None:
        if not self._write_enabled:
            return
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(
            json.dumps(self._state, indent=2, default=str), encoding="utf-8"
        )

    def summary(self) -> Dict[str, int]:
        counts: Dict[str, int] = {"pending": 0, "screened": 0, "running": 0, "complete": 0, "failed": 0}
        for s in self._state.values():
            key = s.get("status", "pending")
            counts[key] = counts.get(key, 0) + 1
        return counts


def _remember_resumed_strict_failure(progress: "BatchProgress", lib_id: str, into: Dict[str, str]) -> None:
    """A library skipped on resume keeps the ``--simulation-strict`` failure its first run recorded in ``batch_progress.json``:
    collect it so the rerun reports it and still exits non-zero (it is cleared when the library is run again and scores cleanly)."""
    failure = progress.get_field(lib_id, "simulation_strict_failure")
    if failure:
        into[lib_id] = str(failure)


_VALID_FROM_STAGES = {"screen", "build-db", "align", "classify"}


# H9: reconciles batchmeta.py's already-normalized `sample_type` vocabulary
# (see its _CONTROL_TYPE_TO_SAMPLE_TYPE / _infer_sample_type -- always one of
# "sample", "extraction_blank", "library_blank", "field_blank", "positive_ctrl",
# or a material type treated as "sample") with the FIXED literal vocabulary
# relic_lca.py's summarize_assignments() actually recognizes for its
# blank-fraction contamination machinery: {"negative", "neg", "blank",
# "control_negative", "extraction_blank", "library_blank"} (see its
# `negative_samples = {... in {...}}` line). "extraction_blank"/"library_blank"
# already match verbatim; "field_blank" has no literal counterpart so maps to
# the closest recognized synonym, "negative"; "positive_ctrl" is deliberately
# NOT mapped into that set (a positive control is not a blank/negative control
# -- treating it as one would corrupt blank_fraction for every other sample)
# and instead gets a purely descriptive, functionally-inert role name so it's
# still visible in the synthesized sheet.
_BATCHMETA_SAMPLE_TYPE_TO_RELIC_ROLE: Dict[str, str] = {
    "extraction_blank": "extraction_blank",
    "library_blank": "library_blank",
    "field_blank": "negative",
    "positive_ctrl": "positive_control",
}


def _relic_role_for_batch_sample(sample: Dict[str, Any]) -> Optional[str]:
    """Map one parsed batch-metadata sample dict's is_control/control_type/
    sample_type fields to a role in relic_lca.py's recognized vocabulary.
    Returns None for an ordinary (non-control) sample -- no sheet entry needed."""
    sample_type = str(sample.get("sample_type") or "").strip().lower()
    if sample_type in _BATCHMETA_SAMPLE_TYPE_TO_RELIC_ROLE:
        return _BATCHMETA_SAMPLE_TYPE_TO_RELIC_ROLE[sample_type]
    # Defensive fallback for a sample dict that (unlike anything produced by
    # load_batch_metadata()) lacks a normalized sample_type but does carry the
    # raw is_control flag -- e.g. a hand-built sample dict from a caller other
    # than batchmeta.py. is_control=TRUE with no more specific type is treated
    # as a generic negative control (batchmeta.py's own _infer_sample_type
    # applies the same "safe default for untyped controls" reasoning).
    if sample.get("is_control") in (True, "True", "TRUE", "true", "1", 1):
        return "negative"
    return None


def _synthesize_sample_sheet_from_batch_metadata(
    samples: List[Dict[str, Any]], outdir: Path,
) -> Optional[Path]:
    """Write a read_sample_sheet()-compatible TSV (sample_id, role columns)
    derived from the batch metadata's own is_control/control_type/sample_type
    fields, so a separate --sample-sheet file is genuinely optional (as
    FILLET_MANUAL.md already claims) instead of being the ONLY way to get
    control-library labelling into RELIC-LCA's blank-fraction machinery.

    Returns None (writes nothing) when no sample has any control designation
    -- keeps a plain non-control batch's outdir free of a pointless empty file.
    """
    rows = []
    for sample in samples:
        lib_id = sample.get("library_id")
        if not lib_id:
            continue
        role = _relic_role_for_batch_sample(sample)
        if role:
            rows.append((str(lib_id), role))
    if not rows:
        return None
    sheet_path = Path(outdir) / "Metadata" / "batch_sample_roles.auto.tsv"
    sheet_path.parent.mkdir(parents=True, exist_ok=True)
    with open(sheet_path, "w", encoding="utf-8") as fh:
        fh.write("sample_id\trole\n")
        for lib_id, role in rows:
            fh.write(f"{lib_id}\t{role}\n")
    return sheet_path


def _blank_library_ids(samples: List[Dict[str, Any]], sample_sheet: Optional[str]) -> List[str]:
    """Library ids of this batch that the sample sheet marks as negative controls (the same role
    vocabulary as the Blank ctrl spoke), in batch order. [] when there is no sheet or no blank."""
    if not sample_sheet:
        return []
    try:
        from .authenticity_spokes import negative_samples_from_roles
        from .cli import _sample_roles
        from .io import read_sample_sheet
        negs = set(negative_samples_from_roles(_sample_roles(read_sample_sheet(sample_sheet))))
    except Exception:
        return []
    return [str(s["library_id"]) for s in samples if str(s.get("library_id")) in negs]


def _blanks_first(samples: List[Dict[str, Any]], blank_ids: List[str]) -> List[Dict[str, Any]]:
    """Stable reorder putting the blank libraries first, so their alignments exist when the other
    libraries are classified. Returns the input order unchanged when there are no blanks."""
    if not blank_ids:
        return list(samples)
    b = set(blank_ids)
    return [s for s in samples if str(s["library_id"]) in b] + [s for s in samples if str(s["library_id"]) not in b]


def _pooled_blank_entries(
    lib_id: str, blank_ids: List[str], samples: List[Dict[str, Any]], outdir: Path,
    progress: Any, results: List[Dict[str, Any]], screening_cache: Dict[str, Dict[str, Any]],
) -> List[Dict[str, Any]]:
    """The already-aligned blank libraries to pool into *lib_id*'s final classification (evidence only).

    One entry per usable blank: {"sample_id", "maf", "query", "depth"}. A blank is usable when it finished
    (progress status 'complete') and its MAF exists; others are skipped (the caller logs which). A blank
    never pools into itself or into another blank."""
    if lib_id in blank_ids:
        return []
    from .metagenome import _SampleDirs
    by_id = {str(s["library_id"]): s for s in samples}
    res_by_id = {str(r.get("library_id")): r for r in results if r.get("status") == "complete"}
    entries: List[Dict[str, Any]] = []
    for b in blank_ids:
        if progress.status(b) != "complete":
            continue
        d = _SampleDirs(Path(outdir), b)
        meta = by_id.get(b, {})
        maf = (res_by_id.get(b) or {}).get("maf_path") or meta.get("maf_path") or str(d.maf_path)
        if not Path(maf).exists():
            continue
        scr = screening_cache.get(b) or {}
        prep = scr.get("preprocess_stats") or (res_by_id.get(b) or {}).get("preprocess_stats") or {}
        query = scr.get("query") or meta.get("query")
        if not query:
            for cand in (d.prep_dir / f"{b}.dedup.fasta", Path(outdir) / "preprocessing" / f"{b}.dedup.fasta"):
                if cand.exists():
                    query = str(cand)
                    break
        entries.append({"sample_id": b, "maf": str(maf), "query": str(query) if query else None,
                        "depth": prep.get("after_dedup")})
    return entries


def validate_sample_options(
    samples: List[Dict[str, Any]], outdir: str | Path, use_shared_db: bool,
) -> Tuple[List[str], List[str]]:
    """Validate per-sample from_stage/maf_path/taxid_file/last_db_prefix/
    skip_build_db overrides before any expensive pipeline work starts --
    surfaces the same prerequisite checks run_metagenome_pipeline() already
    does internally (mirrors its _FROM_MAP/auto-discovery logic exactly),
    just per-sample and up front instead of failing mid-batch on sample 187.

    Returns ``(errors, warnings)``. Errors are fatal (caller should abort
    before running anything); warnings describe a harmless-but-pointless
    flag combination and do not stop the run.
    """
    from .metagenome import _SampleDirs, _find_existing, _db_exists

    outdir = Path(outdir)
    errors: List[str] = []
    warnings: List[str] = []

    for s in samples:
        lib_id = s.get("library_id", "?")
        from_stage = s.get("from_stage")
        maf_path = s.get("maf_path")
        taxid_file = s.get("taxid_file")
        last_db_prefix = s.get("last_db_prefix")
        query = s.get("query")
        skip_build_db = s.get("skip_build_db")

        if not from_stage:
            if maf_path:
                warnings.append(
                    f"{lib_id}: maf_path is set but from_stage is not given -- ignored "
                    "(maf_path only has an effect with from_stage='classify')"
                )
            continue

        if from_stage not in _VALID_FROM_STAGES:
            errors.append(
                f"{lib_id}: from_stage={from_stage!r} is not one of "
                f"{sorted(_VALID_FROM_STAGES)}"
            )
            continue

        # Per-sample stage overrides only make sense against the per-library
        # ("legacy"/--no-shared-db) code path today -- a shared DB's build
        # depends on the union of every sample's screened taxids, so one
        # sample silently skipping screening/DB-build via from_stage would
        # either exclude it from that union or need it to reuse a DB built
        # for a different, larger taxid set. Not yet supported; Phase D
        # scope, not this one.
        if use_shared_db:
            errors.append(
                f"{lib_id}: from_stage={from_stage!r} is only supported with "
                "use_shared_db=False (--no-shared-db) currently -- shared-DB "
                "batches don't yet support per-sample stage overrides"
            )
            continue

        _dirs = _SampleDirs(outdir, lib_id)

        if not query:
            _auto_q = _find_existing(
                _dirs.prep_dir / f"{lib_id}.dedup.fasta",
                outdir / "preprocessing" / f"{lib_id}.dedup.fasta",
            )
            if not _auto_q.exists():
                errors.append(
                    f"{lib_id}: from_stage={from_stage!r} requires query (a "
                    f"preprocessed FASTA) -- none given and none found at {_auto_q}"
                )

        if from_stage == "classify":
            _maf = Path(maf_path) if maf_path else _find_existing(
                _dirs.maf_path, outdir / f"{lib_id}.last.maf",
            )
            if not _maf.exists():
                errors.append(
                    f"{lib_id}: from_stage='classify' requires an existing MAF "
                    f"file -- none given and none found at {_maf}"
                )
        elif maf_path:
            warnings.append(
                f"{lib_id}: maf_path is set but from_stage={from_stage!r}, not "
                "'classify' -- ignored"
            )

        if from_stage == "build-db" and not taxid_file:
            _report = _find_existing(
                _dirs.screen_dir / f"{lib_id}.krakenuniq.report.txt",
                outdir / "screening" / f"{lib_id}.krakenuniq.report.txt",
            )
            if not _report.exists():
                _report = _find_existing(
                    _dirs.screen_dir / f"{lib_id}.kraken2.report.txt",
                    outdir / "screening" / f"{lib_id}.kraken2.report.txt",
                )
            if not _report.exists():
                errors.append(
                    f"{lib_id}: from_stage='build-db' requires either taxid_file "
                    f"or an existing screening report -- none found at {_report}"
                )

        if from_stage == "align":
            # A LAST DB "prefix" is never itself a real file/dir -- the actual
            # files are <prefix>.suf/.prj/etc (siblings). _find_existing()'s
            # Path.exists() check is always False on a bare prefix, so it can
            # never distinguish the new nested layout from the legacy flat one
            # -- mirror run_metagenome_pipeline()'s own _db_exists()-driven
            # candidate resolution (metagenome.py) instead of _find_existing.
            if last_db_prefix:
                _db = Path(last_db_prefix)
            else:
                _legacy_db = outdir / "subset_last_db" / lib_id
                if _db_exists(_dirs.last_db_prefix):
                    _db = _dirs.last_db_prefix
                elif _db_exists(_legacy_db):
                    _db = _legacy_db
                else:
                    _db = _dirs.last_db_prefix
            if not _db_exists(_db):
                errors.append(
                    f"{lib_id}: from_stage='align' requires an existing LAST DB "
                    f"-- none found at {_db}"
                )

        if from_stage in ("align", "classify") and taxid_file:
            warnings.append(
                f"{lib_id}: taxid_file is set but from_stage={from_stage!r} "
                "already skips screening -- ignored"
            )

        if skip_build_db and from_stage in ("align", "classify"):
            warnings.append(
                f"{lib_id}: skip_build_db is set but from_stage={from_stage!r} "
                "already skips the DB build -- redundant"
            )

    return errors, warnings


def _derived_batch_stats(
    prep: Dict[str, Any], unclass_frac: Optional[float]
) -> Dict[str, Any]:
    """Compute batch_stats.tsv's pct_merged/reads_classified/pct_classified from
    data the pipeline already produces but never threaded into stats.update() --
    these three columns were defined in batchstats.py's output schema and even
    shown in that module's own docstring usage example, but silently always
    empty/"NA" in every batch_stats.tsv/xlsx/json ever written by `fillet batch`.
    Several other defined-but-unpopulated columns remain (not addressed here).

    prep: a sample's preprocess_stats dict (may be {} if preprocessing was
        skipped, e.g. a pre-processed FASTA was supplied directly).
    unclass_frac: the screener's unclassified-read fraction (0.0-1.0), or None
        if unavailable (e.g. --taxid-file bypassed screening entirely).
    """
    out: Dict[str, Any] = {}
    merged = prep.get("merged_reads")
    unmerged = prep.get("unmerged_reads", 0) or 0
    if isinstance(merged, int):
        denom = merged + unmerged
        if denom > 0:
            out["pct_merged"] = 100.0 * merged / denom
    if unclass_frac is not None:
        out["pct_classified"] = 100.0 * (1.0 - unclass_frac)
        into_screening = prep.get("after_dedup")
        if isinstance(into_screening, int):
            out["reads_classified"] = round(into_screening * (1.0 - unclass_frac))
    return out


# ---------------------------------------------------------------------------
# Shared DB build helper
# ---------------------------------------------------------------------------

def _build_shared_db(
    *,
    all_raw_taxids: Set[str],
    nodes_path: str | Path,
    blast_db_dir: Optional[str | Path],
    custom_ref_fastas: Optional[List[str | Path]],
    custom_ref_taxid_map: Optional[str | Path] = None,
    shared_db_prefix: Path,
    threads: int,
    verbose: bool,
    max_seed_rank: str = "family",
    max_seqs_per_taxon: Optional[int] = None,
    min_ref_length: int = 300,
    no_uniweight: bool = False,
    ref_mode: str = "full",
    skip_build_if_exists: bool = True,
    skip_db_healthcheck: bool = False,
    anchor_pull: bool = False,
    anchor_pull_max_per_seed: int = 8,
    anchor_pull_max_descendants: int = 100_000,
    organelle_cap_override: Optional[int] = None,
    organelle_diversity_n_override: Optional[int] = None,
    barcode_per_locus_cap_override: Optional[int] = None,
    refking_locus_fix: bool = False,
    refking_locus_cap: Optional[int] = None,
    substage_cb=None,  # optional callable(label: str) to update TUI footer substage
) -> Dict[str, Any]:
    """Expand taxids from all samples, run kingdom-aware tiered extraction once, build shared lastdb.

    ``ref_mode`` drives :func:`extract_sequences_tier_sorted`'s per-taxon reference
    selection (organelle genomes, complete prokaryote genomes, barcode markers, etc.)
    with a per-kingdom override (:func:`get_kingdom_ref_config`) so animals/plants/fungi
    get mitochondrial/chloroplast + barcode references only (no nuclear chromosomes —
    those cause cross-order FPs at short aDNA read lengths) while bacteria/archaea still
    get their complete genome. Extracted sequences are then quality-filtered for adapter
    contamination and low-complexity regions (:func:`filter_reference_sequences`) before
    the LAST DB is built.
    """
    from .builddb import (
        expand_taxids, filter_seeds_by_rank, extract_sequences_tier_sorted,
        filter_reference_sequences, build_taxon_kingdom_map_from_nodes, build_last_db,
        estimate_lastdb_memory_gb, _available_ram_gb,
        _hash_taxid_set, _check_step_marker, _write_step_marker,
        diversify_organelles_per_taxon, resolve_organelle_diversity_targets, _REF_MODES,
        get_dropped_seed_taxids, pull_anchor_seeds_for_dropped,
        extract_taxids_from_fasta,
    )
    from .metagenome import _load_taxids_from_file
    import io as _io
    import logging

    shared_db_prefix.parent.mkdir(parents=True, exist_ok=True)
    fasta_path = shared_db_prefix.parent / (shared_db_prefix.name + ".combined.fa")
    union_taxid_file = shared_db_prefix.parent / "batch_union_taxids.txt"

    log_buf = _io.StringIO()
    handler = logging.StreamHandler(log_buf)
    logger = logging.getLogger("fillet.builddb")
    logger.addHandler(handler)

    # A resume/restart where the LAST DB index itself already exists (the
    # expensive multi-hour extraction/filter/curate/build_last_db work) but
    # UniqWeight's own index hadn't finished building yet (e.g. interrupted
    # mid-build) must not silently skip UniqWeight: the caller's coarse
    # _db_exists(shared_db_prefix) check treats "lastdb built" and "lastdb+
    # UniqWeight built" as the same thing. _lastdb_already_built short-circuits
    # straight to the UniqWeight
    # section below (idempotent via its own `if not _uq_path.exists()` check)
    # using the already-on-disk fasta_path, instead of skipping this whole
    # function -- run_pipeline's own caller now always calls this function.
    from .metagenome import _db_exists
    _lastdb_already_built = skip_build_if_exists and _db_exists(shared_db_prefix)

    # Extraction-step marker: covers extraction + quality filtering + custom-ref
    # injection + curation below (everything that mutates fasta_path before
    # build_last_db runs on it). Lets a restart that finds this exact reference
    # set already fully extracted+curated -- but never indexed, e.g. interrupted
    # mid-way through what the log calls "the slow step" -- skip straight to
    # rebuilding just the lastdb index, instead of redoing a multi-hour blastdbcmd
    # extraction from scratch. Any parameter mismatch (different taxid union,
    # different ref_mode/caps/custom refs) safely falls back to redoing the work
    # -- see _check_step_marker's docstring.
    _extraction_metadata = {
        "taxid_count": len(all_raw_taxids),
        "taxid_hash": _hash_taxid_set(all_raw_taxids),
        "ref_mode": ref_mode,
        "max_seed_rank": max_seed_rank,
        "max_seqs_per_taxon": max_seqs_per_taxon,
        "min_ref_length": min_ref_length,
        "custom_ref_fastas": sorted(str(p) for p in (custom_ref_fastas or [])),
        "custom_ref_taxid_map": str(custom_ref_taxid_map) if custom_ref_taxid_map else None,
        "blast_db_dir": str(blast_db_dir) if blast_db_dir else None,
        "anchor_pull": anchor_pull,
        "anchor_pull_max_per_seed": anchor_pull_max_per_seed if anchor_pull else None,
        "anchor_pull_max_descendants": anchor_pull_max_descendants if anchor_pull else None,
    }
    if refking_locus_fix:
        # Only added when on, so the marker (and resume behaviour) of every
        # default build is byte-identical to v1.1.0.
        from .builddb import REFKING_LOCUS_CAP_DEFAULT as _RLC_DEFAULT
        _extraction_metadata["refking_locus_fix"] = True
        _extraction_metadata["refking_locus_cap"] = (
            refking_locus_cap if refking_locus_cap is not None else _RLC_DEFAULT
        )
    _reuse_extraction = (
        not _lastdb_already_built
        and skip_build_if_exists
        and _check_step_marker(fasta_path, _extraction_metadata) is not None
    )

    n_expanded = n_nt_seqs = n_custom_seqs = 0
    _locus_report = None  # LocusCompletenessReport, set only when --refking-locus-fix is on
    _locus_report_paths: Dict[str, Any] = {}
    try:
        if _lastdb_already_built:
            if verbose:
                print()
                print("  \u2500\u2500 Shared LAST database already built \u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500")
                print(f"     Output prefix:       {shared_db_prefix}")
                print("     Skipping extraction/curation/lastdb build; "
                      "checking UniqWeight index ...", flush=True)
        elif _reuse_extraction:
            if verbose:
                print()
                print("  ── Reusing already-extracted+curated reference FASTA ───────────")
                print(f"     Output prefix:       {shared_db_prefix}")
                print("     Extraction marker verified — skipping re-extraction/curation; "
                      "rebuilding lastdb index only ...", flush=True)
            # Cap lastdb threads at 16 -- see the matching comment on the fresh-build
            # call below for why.
            _lastdb_threads = min(threads, 16)
            build_last_db(
                input_fasta=fasta_path,
                output_prefix=shared_db_prefix,
                threads=_lastdb_threads,
                verbose=False,
            )
        else:
            if verbose:
                print()
                print("  ── Building shared LAST database ──────────────────────────────")
                print(f"     Seed taxids (union): {len(all_raw_taxids):,}")
                print(f"     Output prefix:       {shared_db_prefix}", flush=True)

            # Pre-flight BLAST DB integrity check -- refuses to build a
            # reference database from a corrupted NT snapshot (confirmed real
            # defect: some NCBI volumes have blastdbcmd silently return wrong
            # records for a fraction of accessions). Cached per blast_db_dir
            # (see db_healthcheck_preflight's own docstring), so this is a
            # fast no-op on repeat batch runs against the same, already-
            # verified DB directory. Runs before the (slow) taxonomy
            # expansion below, not after, so a failure aborts as early as
            # possible.
            if blast_db_dir:
                from .builddb import db_healthcheck_preflight
                if verbose:
                    print("  ── Verifying reference DB integrity ────────────────────────────")
                _healthcheck_t0 = time.time()
                _healthcheck_result = db_healthcheck_preflight(
                    blast_db_dir, skip=skip_db_healthcheck, verbose=verbose
                )
                if verbose:
                    if skip_db_healthcheck:
                        print("     Skipped (--skip-db-healthcheck).", flush=True)
                    elif _healthcheck_result is not None:
                        print(f"     ✓ Passed in {time.time() - _healthcheck_t0:.1f}s.", flush=True)
                        _hc_n_vol = _healthcheck_result.get("n_volumes")
                        _hc_pv_samples = _healthcheck_result.get("per_volume_samples")
                        _hc_n_sampled = _healthcheck_result.get("n_sampled", 0)
                        _hc_n_mismatched = _healthcheck_result.get("n_mismatched", 0)
                        if _hc_n_vol and _hc_pv_samples:
                            print(f"     Verified via per-volume sampling: {_hc_pv_samples}/volume "
                                  f"across {_hc_n_vol} volumes ({_hc_n_sampled:,} accessions checked), "
                                  f"{_hc_n_mismatched} accession mismatch(es).", flush=True)
                        else:
                            print(f"     Verified via flat sampling: {_hc_n_sampled:,} accessions "
                                  f"checked, {_hc_n_mismatched} accession mismatch(es).", flush=True)

            filtered_seeds, n_rank_dropped = filter_seeds_by_rank(
                all_raw_taxids, str(nodes_path), max_seed_rank
            )
            if verbose and n_rank_dropped:
                print(f"     Rank filter ({max_seed_rank}): dropped {n_rank_dropped:,} high-rank seeds, "
                      f"{len(filtered_seeds):,} remaining", flush=True)

            # Anchor-pull: rank-dropped seeds above get ZERO reference
            # representation by design (that's the whole point of the rank
            # filter -- stop one coarse hit from BFS-pulling in an entire
            # order/class/phylum). Real validation (2026-09-03/04, see
            # project_anchor_pull_generalization memory) showed this can
            # orphan real reads whose true source sits under a dropped seed
            # with no nearby reference to align to. Pulling back a small,
            # per-seed-capped anchor set (not a per-descendant-taxon cap --
            # that was tried first and doesn't bound anything, see
            # pull_anchor_seeds_for_dropped's own docstring) recovers a real
            # majority of those reads to the correct clade in production-
            # scale spot checks (54.1% correct-clade recovery, 12.1%
            # cross-clade contamination at max_anchors_per_seed=8, one real
            # data point so far -- opt-in, off by default, pending broader
            # validation before flipping the default).
            anchor_fasta_path: Optional[Path] = None
            n_anchor_seqs = 0
            if anchor_pull and blast_db_dir:
                _anchor_index_path = Path(str(blast_db_dir)) / "nt_accession_index.tsv.gz"
                if not _anchor_index_path.exists():
                    _anchor_index_path = None
                if _anchor_index_path is not None:
                    dropped_seeds = get_dropped_seed_taxids(
                        all_raw_taxids, str(nodes_path), max_seed_rank
                    )
                    if dropped_seeds:
                        anchor_fasta_path = shared_db_prefix.parent / (
                            shared_db_prefix.name + ".anchor_pull.fa"
                        )
                        n_anchor_seqs, _anchor_stats = pull_anchor_seeds_for_dropped(
                            dropped_seeds, str(nodes_path), _anchor_index_path,
                            blast_db_dir, anchor_fasta_path,
                            max_descendants=anchor_pull_max_descendants,
                            max_anchors_per_seed=anchor_pull_max_per_seed,
                            verbose=verbose,
                        )
                        if verbose:
                            print(
                                f"     Anchor-pull: {_anchor_stats['n_eligible']}/"
                                f"{_anchor_stats['n_dropped_seeds']} dropped seeds eligible "
                                f"({_anchor_stats['n_too_broad_skipped']} too broad, plain-dropped) "
                                f"-> {n_anchor_seqs:,} anchor sequences", flush=True,
                            )
                elif verbose:
                    print(
                        "     Anchor-pull: requested but no nt_accession_index.tsv.gz found "
                        f"in {blast_db_dir} -- skipped.", flush=True,
                    )

            expanded = expand_taxids(filtered_seeds, str(nodes_path))
            n_expanded = len(expanded)
            if verbose:
                print(f"     After expansion:     {n_expanded:,}", flush=True)

            # H5: exclude taxids already covered by custom refs from NT extraction.
            # This prevents pulling lower-quality NT copies when a curated version
            # already exists -- mirrors run_metagenome_pipeline()'s own per-library
            # path (metagenome.py, "Exclude taxids already covered by custom refs
            # from NT extraction" comment) exactly, since that path already got
            # this right and this shared-DB path did not.
            _excluded_taxids: Set[str] = set()
            if custom_ref_fastas and blast_db_dir:
                for _crf in custom_ref_fastas:
                    try:
                        _excluded_taxids.update(extract_taxids_from_fasta(Path(_crf)))
                    except Exception:
                        pass
            if custom_ref_taxid_map:
                _excluded_taxids.update(_load_taxids_from_file(custom_ref_taxid_map))
            if _excluded_taxids:
                _n_excl = len(expanded & _excluded_taxids)
                expanded -= _excluded_taxids
                n_expanded = len(expanded)
                if verbose and _n_excl:
                    print(
                        f"     Custom-ref dedup: {_n_excl:,} taxid(s) excluded from NT extraction "
                        f"(already covered by custom reference FASTAs)", flush=True,
                    )

            _effective_cap: Optional[int] = max_seqs_per_taxon  # tracks the cap actually used
            # Accumulates {accession: subtype} across extraction so curation can apply
            # the correct per-subtype length floor (e.g. barcode markers) instead of
            # one blanket cutoff. Declared here (not inside the branch below) so it's
            # always defined by the time curate_extracted_fasta is called further down,
            # even when the branch below is skipped (empty taxid set).
            _subtype_map: Dict[str, str] = {}

            if blast_db_dir and expanded:
                taxon_kingdoms = build_taxon_kingdom_map_from_nodes(expanded, str(nodes_path))
                if verbose:
                    from collections import Counter as _Counter
                    _kc = _Counter(taxon_kingdoms.values())
                    print(f"     Kingdom map ({ref_mode}): "
                          + ", ".join(f"{k}={v:,}" for k, v in sorted(_kc.items())), flush=True)

                _nt_index_path = Path(str(blast_db_dir)) / "nt_accession_index.tsv.gz"
                if not _nt_index_path.exists():
                    _nt_index_path = None

                # Proactively suggest a per-taxon cap BEFORE extraction when none was
                # given, matching run_metagenome_pipeline()'s own non-chunked-DB path
                # (suggest_max_seqs_per_taxon) instead of always extracting fully
                # uncapped first and only reactively re-extracting if the result
                # would need >90% of RAM (below) -- avoids ever materializing an
                # oversized intermediate FASTA for a very large taxid set. The
                # reactive check stays in place as a safety net: this estimate runs
                # before any sequences are pulled (conservative per its own
                # docstring), while the reactive check uses the ACTUAL resulting
                # FASTA size and can still tighten the cap further in the rare case
                # this estimate wasn't conservative enough.
                _eff_max_seqs = max_seqs_per_taxon
                if _eff_max_seqs is None and n_expanded > 0:
                    from .builddb import suggest_max_seqs_per_taxon
                    _avail_gb_pre = _available_ram_gb()
                    _eff_max_seqs = suggest_max_seqs_per_taxon(n_expanded, _avail_gb_pre)
                    if _eff_max_seqs is not None:
                        _effective_cap = _eff_max_seqs
                        if verbose:
                            print(
                                f"     Memory auto-cap: {_avail_gb_pre:.0f} GB available → "
                                f"max {_eff_max_seqs:,} seqs/taxon "
                                f"(override with --max-seqs-per-taxon)", flush=True,
                            )

                # User-facing organelle_cap/organelle_diversity_n/barcode_per_locus_cap
                # override (CLI: --organelle-cap/--organelle-diversity-n/
                # --barcode-per-locus-cap). None (all) = exactly today's resolution, no
                # behavior change. Computed once and reused for BOTH
                # extract_sequences_tier_sorted() calls below (fetch step) and the
                # diversity-select step further down, so a single CLI override is applied
                # consistently across the whole build rather than only affecting one step.
                _ref_mode_override = None
                if (
                    organelle_cap_override is not None
                    or organelle_diversity_n_override is not None
                    or barcode_per_locus_cap_override is not None
                    or refking_locus_fix
                ):
                    _base_for_override = _REF_MODES.get(ref_mode, _REF_MODES["full"]) if ref_mode else _REF_MODES["full"]
                    _ref_mode_override = dataclasses.replace(
                        _base_for_override,
                        organelle_cap_override=organelle_cap_override,
                        organelle_diversity_n_override=organelle_diversity_n_override,
                        barcode_per_locus_cap_override=barcode_per_locus_cap_override,
                    )
                    if refking_locus_fix:
                        # RefKing locus fix (opt-in; see RefModeConfig.refking_locus_fix).
                        from .builddb import REFKING_LOCUS_CAP_DEFAULT
                        _ref_mode_override = dataclasses.replace(
                            _ref_mode_override,
                            refking_locus_fix=True,
                            refking_locus_cap=(
                                refking_locus_cap if refking_locus_cap is not None
                                else REFKING_LOCUS_CAP_DEFAULT
                            ),
                        )
                # Per-locus completeness report (only when the locus fix is on).
                _locus_report = None
                if refking_locus_fix:
                    from .builddb import LocusCompletenessReport
                    _locus_report = LocusCompletenessReport(_ref_mode_override.refking_locus_cap)

                if verbose:
                    print("     Extracting tier-sorted references (this is the slow step) ...", flush=True)
                if substage_cb:
                    # Real step count varies with which optional sub-builds run: extract
                    # + lastdb + barcode always happen here, +1 more when UniqWeight is
                    # on. A stale hardcoded total previously made the footer's DB-build
                    # bar hit "100%" a full step early (right as barcode building
                    # started) and sit there through the rest of the build.
                    _expected_db_steps = 3 + (0 if no_uniweight else 1)
                    substage_cb("Extracting tier-sorted references",
                                [str(fasta_path), str(fasta_path.with_suffix(".tmp"))],
                                total=_expected_db_steps)

                n_nt_seqs, _dark_taxids = extract_sequences_tier_sorted(
                    taxids=expanded,
                    blast_db_dir=str(blast_db_dir),
                    output_fasta=fasta_path,
                    ref_mode=ref_mode,
                    ref_mode_override=_ref_mode_override,
                    max_seqs_per_taxon=_eff_max_seqs,
                    verbose=False,
                    index_path=_nt_index_path,
                    taxon_kingdoms=taxon_kingdoms,
                    subtype_out=_subtype_map,
                    locus_report=_locus_report,
                )

                # Kingdom-aware tiering already excludes eukaryote nuclear chromosomes
                # (organelle genomes + barcode markers only) and caps bacteria/archaea to
                # complete genomes, so the FASTA is far smaller than the old flat extraction
                # ever produced. Kept as a safety net in case a huge bacteria-heavy taxid set
                # still exceeds lastdb's RAM budget.
                if n_nt_seqs > 0 and max_seqs_per_taxon is None:
                    fasta_bytes = fasta_path.stat().st_size
                    need_gb = estimate_lastdb_memory_gb(fasta_bytes)
                    avail_gb = _available_ram_gb()
                    if need_gb > avail_gb * 0.90:
                        avg_seq_bytes = fasta_bytes / n_nt_seqs
                        target_bytes = (avail_gb * 0.40 / 9.0) * (1024 ** 3)
                        auto_cap = max(1, int(target_bytes / avg_seq_bytes / n_expanded))
                        if verbose:
                            print(
                                f"     WARNING: FASTA is {fasta_bytes / (1024**3):.0f} GB — lastdb "
                                f"would need ~{need_gb:.0f} GB RAM (only {avail_gb:.0f} GB available).",
                                flush=True,
                            )
                            print(
                                f"     Auto-capping to {auto_cap} seqs/taxon and re-extracting ...",
                                flush=True,
                            )
                        fasta_path.unlink()
                        # This re-extraction selects an entirely different (smaller)
                        # accession subset than the discarded first attempt -- reset
                        # the subtype map rather than accumulating stale entries.
                        _subtype_map.clear()
                        if _locus_report is not None:
                            # Fresh report: the discarded first pass must not leak in.
                            _locus_report = LocusCompletenessReport(_locus_report.locus_cap)
                        n_nt_seqs, _dark_taxids = extract_sequences_tier_sorted(
                            taxids=expanded,
                            blast_db_dir=str(blast_db_dir),
                            output_fasta=fasta_path,
                            ref_mode=ref_mode,
                            ref_mode_override=_ref_mode_override,
                            max_seqs_per_taxon=auto_cap,
                            verbose=False,
                            index_path=_nt_index_path,
                            taxon_kingdoms=taxon_kingdoms,
                            subtype_out=_subtype_map,
                            locus_report=_locus_report,
                        )
                        _effective_cap = auto_cap

                # Organelle haplotype diversity-select (per-kingdom organelle_diversity_n).
                # STALE COMMENT CORRECTED 2026-09-15 -- this was accurate only before
                # _KINGDOM_REF_CONFIG_VERSION was bumped to 3 (2026-08-19): the "animals"
                # branch of get_kingdom_ref_config() now ships organelle_diversity_n=8 (not
                # 0), so for any real batch containing animal taxa this block DOES run and
                # DOES rewrite fasta_path (confirmed against real production data: WEurope's
                # actual Phase14 combined FASTA logged "Organelle diversity-select: removed
                # 1,261 redundant haplotype sequence(s)." and its own Megaloceros giganteus
                # entries show exactly 8 diversity-selected mitogenomes, matching the fix).
                # Plants/fungi/eukaryota/bacteria/archaea/viruses still resolve to 0 under
                # every currently-shipped config (only the opt-in
                # test_plant_fungi_organelle_diversity preset changes that for plants/fungi),
                # so this is a real no-op for those kingdoms specifically, not universally.
                # Mirrors the chunked path's own equivalent step in builddb.py's
                # _build_one_chunk() and the existing mini-DB path (build_clade_mini_db()'s
                # step 2b).
                if n_nt_seqs > 0 and fasta_path.exists() and fasta_path.stat().st_size > 0:
                    _base_ref_config = _ref_mode_override or (
                        _REF_MODES.get(ref_mode, _REF_MODES["full"]) if ref_mode else _REF_MODES["full"]
                    )
                    _diversity_targets = resolve_organelle_diversity_targets(taxon_kingdoms, _base_ref_config)
                    _flat_diversity_n = _base_ref_config.organelle_diversity_n if not taxon_kingdoms else 0
                    if _diversity_targets or _flat_diversity_n > 0:
                        _n_div_removed = diversify_organelles_per_taxon(
                            fasta_path,
                            n_diverse=_flat_diversity_n,
                            per_taxid_n=_diversity_targets or None,
                            verbose=False,
                        )
                        if _n_div_removed > 0:
                            n_nt_seqs -= _n_div_removed
                            if verbose:
                                print(
                                    f"     Organelle diversity-select: removed {_n_div_removed:,} "
                                    "redundant haplotype sequence(s).",
                                    flush=True,
                                )

                # Phase C quality filters: N-content, adapter contamination, low-complexity.
                # Applied after extraction (streaming, low-memory safe for large FASTAs).
                if n_nt_seqs > 0 and fasta_path.exists() and fasta_path.stat().st_size > 0:
                    if substage_cb:
                        substage_cb("Filtering references (adapter/low-complexity contamination)",
                                    [str(fasta_path)], total=_expected_db_steps)
                    # cp-IR masking (see filter_reference_sequences's own docstring):
                    # applied here on the same condition as run_metagenome_pipeline()'s
                    # legacy flat path (mask_cp_ir=(taxon_kingdoms is not None)) -- this
                    # shared-DB build is ALSO always a flat/monolithic build (never
                    # chunked), and taxon_kingdoms is always populated by this point
                    # (built unconditionally above, just like that path's own
                    # _taxon_kingdoms_flat), so omitting this left every default
                    # `fillet batch` run's chloroplast references IR-unmasked.
                    _qf_stats = filter_reference_sequences(
                        fasta_path, verbose=False,
                        mask_cp_ir=(taxon_kingdoms is not None),
                    )
                    n_nt_seqs = _qf_stats["n_out"]
                    if verbose:
                        print(
                            f"     Reference QC: {_qf_stats['n_in']:,} → {_qf_stats['n_out']:,} sequences "
                            f"({_qf_stats['n_removed_adapter']:,} adapter-contaminated, "
                            f"{_qf_stats['n_removed_complexity']:,} low-complexity, "
                            f"{_qf_stats['n_removed_n']:,} N-heavy removed)",
                            flush=True,
                        )
            else:
                fasta_path.write_text("", encoding="utf-8")

            if custom_ref_fastas:
                from .metagenome import _append_fasta
                for ref in custom_ref_fastas:
                    n_custom_seqs += _append_fasta(ref, fasta_path)

            if anchor_fasta_path is not None and anchor_fasta_path.exists() and anchor_fasta_path.stat().st_size > 0:
                from .metagenome import _append_fasta
                n_custom_seqs += _append_fasta(anchor_fasta_path, fasta_path)

            if verbose:
                print(f"     NT sequences:        {n_nt_seqs:,}", flush=True)

            # Curate: dedup + remove short sequences and XR_/NR_ predicted ncRNA (e.g. U6
            # snRNA at 107 bp) that cause spurious cross-eukaryote hits. Runs after the
            # tier-sorted extraction + adapter/low-complexity filtering above.
            if fasta_path.exists() and fasta_path.stat().st_size > 0:
                from .builddb import curate_extracted_fasta
                _curate_stats = curate_extracted_fasta(
                    fasta_path=fasta_path,
                    min_length=min_ref_length,
                    filter_xr=True,
                    verbose=verbose,
                    subtype_by_accession=_subtype_map,
                    # 200bp matches RefModeConfig.min_length_barcode's default
                    # (confirmed universal across every shipped ref_mode preset --
                    # none override it), i.e. the same floor select_accessions_by_tier
                    # already used when it originally admitted these barcode sequences.
                    min_length_barcode=200,
                )
                if verbose:
                    print(
                        f"     Curation: {_curate_stats['n_in']:,} → {_curate_stats['n_out']:,} sequences "
                        f"({_curate_stats['n_removed_length']:,} short, "
                        f"{_curate_stats.get('n_removed_xr', 0):,} predicted (XR_/XM_), "
                        f"{_curate_stats['n_removed_dup']:,} dupes removed)",
                        flush=True,
                    )
                n_nt_seqs = _curate_stats["n_out"]

            if _locus_report is not None:
                # RefKing locus fix: persist the per-locus completeness report
                # (loci requested, records kept/dropped per locus, loci with zero
                # records) next to the LAST DB as a build manifest + TSV.
                from .builddb import write_locus_completeness_report
                _locus_report_paths = write_locus_completeness_report(
                    _locus_report, shared_db_prefix, n_sequences=n_nt_seqs + n_custom_seqs,
                )
                if verbose:
                    _lr = _locus_report.to_dict()
                    print(
                        f"     Locus completeness: {len(_lr['loci_requested'])} plastid loci requested, "
                        f"{len(_lr['loci_with_zero_records'])} with zero records, "
                        f"{len(_lr['loci_with_zero_kept'])} with candidates but none kept "
                        f"-> {_locus_report_paths['json'].name}",
                        flush=True,
                    )

            _write_step_marker(
                fasta_path, _extraction_metadata,
                result={"n_nt_seqs": n_nt_seqs, "n_custom_seqs": n_custom_seqs},
            )

            if verbose:
                print("     Building lastdb index ...", flush=True)
            if substage_cb:
                # lastdb writes these index files (not the combined.fa) — watch their
                # combined size so the footer moves during indexing.
                _lastdb_exts = (".suf", ".bck", ".tis", ".sds", ".ssp", ".des", ".prj")
                substage_cb("Building lastdb index ...",
                            [str(shared_db_prefix) + e for e in _lastdb_exts])

            # Cap lastdb threads at 16 — lastdb's suffix array sort does not scale
            # beyond ~16 threads and can stall indefinitely with 100 threads due to
            # memory bandwidth contention on large (>100 GB) databases.
            _lastdb_threads = min(threads, 16)
            build_last_db(
                input_fasta=fasta_path,
                output_prefix=shared_db_prefix,
                threads=_lastdb_threads,
                verbose=False,
            )

        # Build the order-diversity UniqWeight index so per-sample
        # run_metagenome_pipeline() calls find it automatically at
        # {shared_db_prefix}.uniqueness.db without a pre-built global index.
        #
        # Scope: only references <= 300 kb (organellar genomes, rRNA operons,
        # single-gene/barcode fragments) — the class that produces cross-order
        # conserved-motif FPs (fish clade). Multi-Mb nuclear/bacterial chromosomes
        # are excluded (not the FP source, and the k-mer-key RAM hog).
        #
        # OOM-safe: build_uniqueness_index() shards Pass 1 by k-mer hash to fit
        # max_ram_gb, trading time (more passes) for memory — it never skips and
        # never subsamples. The LAST DB keeps the full curated FASTA regardless.
        if not no_uniweight:
            from .builddb import (
                build_uniqueness_index as _build_uq_index,
                extract_uniweight_scope as _extract_scope,
            )
            _uq_path = shared_db_prefix.parent / (shared_db_prefix.name + ".uniqueness.db")
            # An EXISTING file must still be validated, not just present: a
            # `.uniqueness.db` left behind by a killed mid-write build (a
            # `.uniqueness.db-journal` sitting next to it is the tell) can fail
            # to even open ("attempt to write a readonly database"). A bare
            # existence check would silently trust it and skip straight to
            # classification -- silently classifying with UniqWeight inert,
            # just one layer deeper (an unreadable file instead of a readable-
            # but-wrong one).
            _uq_valid = False
            _uq_meta: Dict[str, Any] = {}
            if _uq_path.exists():
                from .builddb import load_uniqueness_index, read_uniqueness_meta
                _uq_con = load_uniqueness_index(_uq_path)
                if _uq_con is not None:
                    _uq_meta = read_uniqueness_meta(_uq_con)
                    _uq_con.close()
                    _uq_valid = _uq_meta.get("variant") == "order_diversity"
                    if not _uq_valid and verbose:
                        print(
                            f"     [UniqWeight] existing index has unexpected variant "
                            f"{_uq_meta.get('variant')!r} — rebuilding", flush=True,
                        )
                elif verbose:
                    print(
                        f"     [UniqWeight] existing index at {_uq_path.name} failed "
                        "validation (likely from an interrupted build) — rebuilding",
                        flush=True,
                    )
                if not _uq_valid:
                    # Clear the broken file (and any leftover rollback journal)
                    # so the fresh build below starts from a clean slate.
                    _uq_path.unlink(missing_ok=True)
                    Path(str(_uq_path) + "-journal").unlink(missing_ok=True)
                elif verbose:
                    print(
                        f"     UniqWeight index: {_uq_path.name} (existing, validated) "
                        f"variant={_uq_meta.get('variant')}, rank={_uq_meta.get('diversity_rank')}, "
                        f"rows={_uq_meta.get('n_rows')}", flush=True,
                    )
            if _uq_valid:
                pass
            elif not (fasta_path.exists() and fasta_path.stat().st_size > 0):
                # The validation check above runs regardless of fasta_path (an
                # EXISTING index doesn't need it to be re-opened and checked),
                # but actually building/rebuilding one does -- it's the source
                # extract_uniweight_scope() reads from. This must not be gated
                # on fasta_path.exists() at the top of the whole block: nothing
                # in this file ever cleans up a missing combined.fa today, but
                # disk-space pressure is a real future possibility given how
                # large it gets, and gating here would silently skip
                # validating -- let alone rebuilding -- an existing-but-corrupt
                # index entirely, with no warning at all.
                if verbose:
                    print(
                        f"     [UniqWeight] WARNING: cannot verify/build the UniqWeight "
                        f"index — {fasta_path.name} (combined reference FASTA) is "
                        "missing. UniqWeight will be unavailable until the shared DB "
                        "is rebuilt.", flush=True,
                    )
            else:
                _scope_fa = shared_db_prefix.parent / (shared_db_prefix.name + ".uq_scope.fa")
                _n_in, _n_out, _scope_bytes = _extract_scope(fasta_path, _scope_fa)
                _scope_gb = _scope_bytes / (1024 ** 3)
                if verbose:
                    print(
                        f"     UniqWeight scope: {_n_out:,}/{_n_in:,} refs <=300 kb "
                        f"({_scope_gb:.2f} GB) -> order-diversity index",
                        flush=True,
                    )
                if _n_out == 0:
                    print(
                        "     [UniqWeight] WARNING: scope is empty (no refs <=300 kb) — "
                        "no uniqueness index built. UniqWeight will be unavailable.",
                        flush=True,
                    )
                    _scope_fa.unlink(missing_ok=True)
                else:
                    if substage_cb:
                        # This build can run long (OOM-safe sharded, trades time
                        # for memory) with no other console output in between --
                        # previously had NO substage_cb call at all, so the footer
                        # sat frozen on "Building lastdb index" (or worse, already
                        # misreported "100%") for the whole thing.
                        substage_cb("Building UniqWeight index ...", [str(_uq_path)])
                    # Give the build ~60% of available RAM; it shards to fit.
                    _uq_budget_gb = max(1.0, _available_ram_gb() * 0.60)
                    _build_uq_index(
                        _scope_fa, _uq_path,
                        nodes_path=nodes_path,
                        diversity_rank="order",
                        max_ram_gb=_uq_budget_gb,
                        verbose=verbose,
                    )
                    _scope_fa.unlink(missing_ok=True)
                    # Verify NOW, in the main build thread (before the parallel
                    # classify stage), that a valid order-diversity index was
                    # produced — fail loud and early rather than silently classifying
                    # all samples with UniqWeight inert (the Phase 6/7/8 failure mode).
                    from .builddb import load_uniqueness_index, read_uniqueness_meta
                    _uq_con = load_uniqueness_index(_uq_path)
                    if _uq_con is None:
                        raise RuntimeError(
                            f"UniqWeight requested but the built index {_uq_path} did not "
                            "load as a valid SQLite uniqueness database. Aborting before "
                            "classification rather than running with UniqWeight silently off."
                        )
                    _uq_meta = read_uniqueness_meta(_uq_con)
                    _uq_con.close()
                    if _uq_meta.get("variant") != "order_diversity":
                        raise RuntimeError(
                            f"UniqWeight index {_uq_path} has variant "
                            f"{_uq_meta.get('variant')!r}, expected 'order_diversity'. Aborting."
                        )
                    if verbose:
                        print(
                            f"     UniqWeight index: {_uq_path.name} "
                            f"({_uq_path.stat().st_size / 1e6:.0f} MB, variant="
                            f"{_uq_meta.get('variant')}, rank={_uq_meta.get('diversity_rank')}, "
                            f"rows={_uq_meta.get('n_rows')})",
                            flush=True,
                        )
    finally:
        logger.removeHandler(handler)

    # Write the union taxid file so later runs can inspect it
    union_taxid_file.write_text("\n".join(sorted(all_raw_taxids)) + "\n", encoding="utf-8")

    # Build barcode locus index alongside the LAST DB so per-sample classification
    # can automatically down-weight conserved marker sequences (rbcL, matK, 16S, COI, etc.)
    if blast_db_dir and fasta_path.exists() and fasta_path.stat().st_size > 0:
        from .builddb import build_barcode_index as _build_barcode_index
        _bc_tsv = shared_db_prefix.parent / (shared_db_prefix.name + ".barcode_index.tsv")
        if not _bc_tsv.exists():
            if substage_cb:
                # No trailing "ready" call needed -- unlike the other substages this
                # is the LAST one, and the extra call didn't represent new work, just
                # a re-announcement that also (harmlessly) overflowed the total by 1.
                substage_cb("Building barcode index ...", [str(_bc_tsv)])
            _build_barcode_index(fasta_path, blast_db_dir, _bc_tsv, verbose=verbose)

        # Gene-locus naming: best-effort real gene names (cytb, 16S_rRNA, COI, etc.)
        # for whole-genome (non-barcode-classified) references, via sequence-
        # homology alignment against barcode-classified exemplars already in this
        # DB -- purely additive labeling layer (see builddb.py's
        # write_gene_loci_from_db() docstring). Never raises and never changes any
        # score/weight directly; degrades to a documented no-op "status" when a
        # prerequisite is missing (e.g. no qualifying exemplar accessions for this
        # DB's taxa). Gated only on the barcode TSV existing -- no UniqWeight/
        # uniqueness-index dependency at all.
        _gene_loci_tsv = shared_db_prefix.parent / (shared_db_prefix.name + ".gene_loci.tsv")
        if not _gene_loci_tsv.exists():
            from .builddb import write_gene_loci_from_db as _write_gene_loci_from_db
            if substage_cb:
                substage_cb("Naming gene loci ...", [str(_gene_loci_tsv)])
            _gene_naming_result = _write_gene_loci_from_db(
                shared_db_prefix, blast_db_dir, gene_loci_tsv_path=_gene_loci_tsv,
                threads=min(threads, 8), verbose=verbose,
            )
            if verbose and _gene_naming_result.get("status") == "ok" and _gene_naming_result.get("n_runs_named"):
                print(
                    f"     Gene naming: {_gene_naming_result['n_runs_named']:,} gene-locus intervals "
                    f"named from {_gene_naming_result['n_exemplars']} exemplar sequences", flush=True,
                )

        # Organelle-reference index: flags which accessions RefKing's own tiering
        # already classifies as whole mitochondrial/plastid genomes, so the
        # organelle-locus-diversity metric (organelle_locus.py) can tell whether a
        # taxon's evidence on such a reference spans multiple genuinely separate
        # regions or is confined to a narrow conserved hotspot -- purely additive
        # reporting-only sidecar, same as barcode_index/gene_loci above (never
        # changes classification/scoring).
        _organelle_tsv = shared_db_prefix.parent / (shared_db_prefix.name + ".organelle_refs.tsv")
        if not _organelle_tsv.exists():
            from .builddb import write_organelle_ref_index as _write_organelle_ref_index
            if substage_cb:
                substage_cb("Building organelle-ref index ...", [str(_organelle_tsv)])
            _write_organelle_ref_index(fasta_path, blast_db_dir, _organelle_tsv, verbose=verbose)

    if verbose:
        print(f"     ✓  Shared LAST DB ready: {shared_db_prefix}", flush=True)

    return {
        # On the _lastdb_already_built fast path, n_expanded/n_nt_seqs are never
        # reassigned from their 0 initializer (the extraction/curation that would
        # compute real values is exactly what's being skipped) -- returning 0
        # here would render as a misleading literal "0" (not "unknown") in the
        # per-sample stats TSV/JSON downstream, since callers guard on isinstance
        # int, not on truthiness. Report None on that path instead, matching the
        # full-skip-of-this-whole-function dict (which never had these keys at
        # all).
        "taxids_expanded": n_expanded if not _lastdb_already_built else None,
        "n_sequences": (n_nt_seqs + n_custom_seqs) if not _lastdb_already_built else None,
        "shared_db_prefix": str(shared_db_prefix),
        **(
            {"locus_completeness_report": str(_locus_report_paths["json"])}
            if _locus_report_paths else {}
        ),
    }


# ---------------------------------------------------------------------------
# --benchmark step-callback wrappers (Phase B): wrap the EXISTING stage_callback/
# substage_cb hooks already threaded through for the TUI footer so --benchmark
# gets real sub-step resolution (preprocess vs. screening, each DB-build
# sub-stage, per-sample align vs. classify) with no new instrumentation needed
# at any lower-level call site. Module-level (not nested in run_batch_pipeline)
# so they're independently unit-testable with a mock display/tracker.
# ---------------------------------------------------------------------------

def _bench_stage_cb(display, tracker, lib_id: str, phase_tag: str = ""):
    """Returns a stage_callback(lbl) closure: updates the TUI footer AND, if
    benchmarking is on, starts a tracker step named '{lib_id}: {lbl}' tagged
    with *phase_tag* (Phase C's condensed-phase grouping key -- e.g. every
    per-sample preprocess/screen sub-step rolls back up to "Preprocess +
    Screen" in the condensed summary CSV/terminal printout)."""
    def _cb(lbl: str) -> None:
        display.sample_stage(lib_id, lbl)
        if tracker:
            tracker.start_step(f"{lib_id}: {lbl}", phase_tag=phase_tag or None)
    return _cb


def _bench_substage_cb(display, tracker, label: str, watch: Optional[List[str]] = None,
                        total: Optional[int] = None, phase_tag: str = "Build shared LAST DB") -> None:
    """substage_cb(label, watch, total) -- same signature as
    BatchDisplay.set_db_substage, since this REPLACES it as the substage_cb
    passed to _build_shared_db(); updates the TUI footer AND, if benchmarking
    is on, starts a tracker step named 'DB build: {label}' tagged with
    *phase_tag* (every DB-build sub-stage rolls up to one phase)."""
    display.set_db_substage(label, watch, total=total)
    if tracker:
        tracker.start_step(f"DB build: {label}", phase_tag=phase_tag)


_AGELESS_PLAUSIBILITY_WARNED = False


def _warn_ageless_plausibility_once() -> None:
    """Say once per process that samples without age_BP get no bundled
    palaeo/extinct-range database (the age gate is what keeps that source
    from over-confirming taxa in modern samples)."""
    global _AGELESS_PLAUSIBILITY_WARNED
    if _AGELESS_PLAUSIBILITY_WARNED:
        return
    _AGELESS_PLAUSIBILITY_WARNED = True
    print("  Warning: at least one sample has no age_BP; its ecological plausibility uses live "
          "GBIF occurrences only. The bundled palaeo/extinct-range database (including "
          "PHYLACINE present-natural ranges) is applied only to samples older than 500 years, "
          "so taxa known only from it are not confirmed for these samples. Add an age_BP "
          "column value (years before present) to the batch metadata to enable it.",
          file=sys.stderr)


def sample_regional_taxa_override(
    sample: Dict[str, Any],
    per_sample_plausibility: bool = True,
    eco_cache_dir: Optional[str] = None,
    verbose: bool = False,
    *,
    never_implausible: bool = True,
    never_implausible_path: Optional[str] = None,
    nodes_path: Optional[str] = None,
    names_path: Optional[str] = None,
    evidence_settings: Optional[Dict[str, Any]] = None,
) -> Optional[str]:
    """Per-sample ecological-plausibility table path for one batch row, or
    None to fall back to the batch's global --regional-taxa (unchanged
    behavior) -- fires only when *sample* has both latitude and longitude
    (see batchmeta.py's schema docstring: eco_precision/eco_radius_km/
    eco_taxa are the optional tuning columns, each defaulted if blank).

    *never_implausible*/*never_implausible_path* control the palaeo layer's
    exemption list; *nodes_path*/*names_path* (the run's NCBI taxonomy) enable its
    name resolution and implausible verdicts (see build_sample_plausibility());
    *evidence_settings* carries the GBIF conflict policy, GBIF minimum-observation and
    pollen tiering settings.

    Network/query failures are logged and treated the same as "no override"
    rather than aborting the whole batch over one sample's site -- the
    global --regional-taxa (if any) still applies to that one sample as a
    safe fallback. A module-level function (not a run_pipeline()-local
    closure) specifically so it's directly unit-testable without needing to
    drive a full run_pipeline() call.
    """
    if not per_sample_plausibility:
        return None
    lat_s, lon_s = sample.get("latitude"), sample.get("longitude")
    if not lat_s or not lon_s:
        return None
    try:
        lat, lon = float(lat_s), float(lon_s)
    except (TypeError, ValueError):
        print(f"  Warning: sample {sample.get('library_id')} has non-numeric "
              f"latitude/longitude ({lat_s!r}, {lon_s!r}) -- skipping per-sample "
              f"plausibility, falling back to the batch's global --regional-taxa.",
              file=sys.stderr)
        return None
    age_bp_s = sample.get("age_BP")
    try:
        age_years = float(age_bp_s) if age_bp_s else 0.0
    except (TypeError, ValueError):
        age_years = 0.0
    if age_years <= 0.0:
        _warn_ageless_plausibility_once()
    radius_km_s = sample.get("eco_radius_km")
    try:
        radius_km = float(radius_km_s) if radius_km_s else None
    except (TypeError, ValueError):
        radius_km = None
    eco_taxa_s = sample.get("eco_taxa")
    taxa_groups = [t.strip() for t in eco_taxa_s.split(",") if t.strip()] if eco_taxa_s else None
    try:
        return str(build_sample_plausibility(
            lat, lon, age_years=age_years,
            precision=sample.get("eco_precision") or "site",
            radius_km=radius_km, taxa_groups=taxa_groups,
            cache_dir=eco_cache_dir, verbose=verbose,
            never_implausible=never_implausible,
            never_implausible_path=never_implausible_path,
            nodes_path=nodes_path, names_path=names_path,
            evidence_settings=evidence_settings,
        ))
    except Exception as exc:
        print(f"  Warning: per-sample plausibility generation failed for "
              f"{sample.get('library_id')} ({lat}, {lon}): {exc} -- falling back "
              f"to the batch's global --regional-taxa for this sample.",
              file=sys.stderr)
        return None


# ---------------------------------------------------------------------------
# Main batch runner
# ---------------------------------------------------------------------------

def run_pipeline(
    samples: List[Dict[str, Any]],
    *,
    metadata_path: Optional[str | Path] = None,
    outdir: str | Path,
    # Screening
    kraken_db: Optional[str | Path] = None,
    screener: str = "auto",
    min_kraken_reads: int = 5,
    min_kraken_unique_kmers: int = 50,
    max_kraken_dup_rate: Optional[float] = None,
    # DB build
    nodes_path: str | Path,
    blast_db_dir: Optional[str | Path] = None,
    last_db_prefix_base: Optional[str | Path] = None,
    skip_build_if_exists: bool = True,
    skip_db_healthcheck: bool = False,
    custom_ref_fastas: Optional[List[str | Path]] = None,
    use_shared_db: bool = True,
    release_kraken_cache: bool = True,
    prewarm_last_db: str = "off",
    max_seed_rank: str = "family",
    max_seqs_per_taxon: Optional[int] = None,
    min_ref_length: int = 300,
    anchor_pull: bool = False,
    anchor_pull_max_per_seed: int = 8,
    anchor_pull_max_descendants: int = 100_000,
    chunked_db: bool = True,
    chunked_db_rank: Optional[str] = None,
    parallel_chunks: int = 1,
    chunk_timeout_sec: int = 1800,
    keep_chunk_mafs: bool = True,
    ref_scope: str = "all",
    curate_refs: bool = True,
    max_ref_n_fraction: float = 0.5,
    dedup_similarity: float = 0.9,
    nt_index_path: Optional[str | Path] = None,
    custom_ref_taxid_map: Optional[str | Path] = None,
    # Alignment
    last_train_file: Optional[str | Path] = None,
    last_min_score: Optional[int] = None,
    last_m: Optional[int] = None,
    last_whole_read: bool = True,
    evalue: str = "1e-5",
    max_target_seqs: int = 2000,
    chunk_size: int = 50000,
    threads: int = 16,
    last_threads: Optional[int] = None,
    max_hsps: int = 1,
    # Classify
    taxonomy_tsv: Optional[str] = None,
    names_path: Optional[str] = None,
    root_taxid: str = "1",
    sample_sheet: Optional[str] = None,
    regional_taxa: Optional[str] = None,
    per_sample_plausibility: bool = True,
    eco_cache_dir: Optional[str] = None,
    never_implausible: bool = True,
    never_implausible_path: Optional[str] = None,
    evidence_settings: Optional[Dict[str, Any]] = None,
    config: Optional[str] = None,
    ref_mode: str = "full",
    organelle_cap_override: Optional[int] = None,
    organelle_diversity_n_override: Optional[int] = None,
    barcode_per_locus_cap_override: Optional[int] = None,
    refking_locus_fix: bool = False,
    refking_locus_cap: Optional[int] = None,
    mode: str = "auto",
    em_iterations: int = 1,
    dirichlet_alpha: float = 0.0,
    damage_weight: float = 0.0,
    no_deconvolve: bool = False,
    no_supplementary_report: bool = False,
    simulation: bool = False,
    sim_nt_index: Optional[str] = None,
    sim_manifest: Optional[str] = None,
    sim_min_resolution_fraction: float = 0.5,
    sim_metadata_file: Optional[str] = None,
    sim_strict: bool = False,
    no_damage_plots: bool = False,
    damage_plots_top_n: int = 20,
    damage_plots_max_tier: int = 3,
    max_viewer_reads: int = 5000,
    no_viewer: bool = False,
    sqlite_viewer: bool = True,
    # Preprocessing defaults (overridden per-sample by platform)
    min_length: int = 24,
    dedup: bool = True,
    adapter_check: bool = True,
    track_dropped_reads: bool = False,
    read_ledger: str = "off",
    read_ledger_format: str = "csv.gz",
    read_ledger_in_db: bool = False,
    preprocess_tool: str = "auto",
    # Mini-DB deconvolution (post-classification, ambiguous-clade re-analysis)
    use_mini_db: bool = False,
    max_clade_seqs_per_taxon: int = 5000,
    max_clade_db_mb: float = 50.0,
    mini_db_timeout_min: float = 30.0,
    max_parallel_mini_dbs: int = 1,
    # Batch control
    resume: bool = True,
    # Standalone single-sample callers (e.g. fillet metagenome) don't want
    # batch_progress.json/batch_stats.* cluttering their output dir -- set
    # False to skip writing them (real multi-sample batches keep True).
    batch_bookkeeping: bool = True,
    merge_at_end: bool = True,
    # Pool the batch's negative-control (blank) libraries into every other library's final
    # classification (blank_fraction / contaminant flags). --no-pool-blanks sets False.
    pool_blanks: bool = True,
    # Base name for the batch-level comparison file(s) in Libraries/Batched-Compare/
    # (default: None, which falls back to outdir's own directory name -- e.g. an
    # outdir of ".../Yukon" writes "Batched-Compare/Yukon.fltcomp" instead of the
    # generic "Batched-Compare/batch.fltcomp"). Sanitized to a safe filename
    # fragment. Only meaningful when merge_at_end produces 2+ merged samples;
    # harmless no-op for a single-sample `fillet metagenome` caller otherwise.
    comparison_name: Optional[str] = None,
    verbose: bool = True,
    stop_on_error: bool = False,
    # Auto-confirm the interactive chunk-rank-options menu (and any other
    # yes/no prompts inside run_metagenome_pipeline) instead of blocking on
    # stdin -- needed for standalone `fillet metagenome --yes` parity.
    yes: bool = False,
    # Age/site-resolved fossil support
    fossil_table: Optional[str] = None,
    # UniqWeight
    uniqueness_index: Optional[str | Path] = None,
    no_uniweight: bool = False,
    # Log file
    log_file: Optional[str | Path] = None,
    # Quick RELIC-LCA overrides (min_composite_authenticity, stacking/SES filters, etc.)
    lca_overrides: Optional[Dict[str, Any]] = None,
    # Benchmark Mode (opt-in; see fillet.benchmarking.ResourceTracker)
    benchmark: bool = False,
    benchmark_output: Optional[str | Path] = None,
) -> Dict[str, Any]:
    """Run the full metagenomics pipeline on every sample in *samples*.

    This is the shared engine underneath fillet batch/metagenome/batch-metagenome
    -- callers build their own in-memory samples list from whatever input shape
    they have (a metadata TSV, a single ad-hoc sample, a sample sheet) and hand
    it here. See run_batch_pipeline() for the metadata-TSV-driven thin wrapper
    most callers actually want.

    Parameters
    ----------
    metadata_path : optional, only used for display/provenance (banner text,
        benchmark dataset naming, copying the original file into the output
        dir's Metadata/ folder for the record) -- never used to load *samples*
        itself, which the caller must already have built.
    use_shared_db : build one shared LAST database from the union of all Kraken2
        hits across the whole batch, then align every library against it.
        This runs blastdbcmd exactly once per batch instead of once per library.
        Default: True.  Pass False to build a separate DB per library (old behaviour).
    release_kraken_cache : when screening is finished (after the last library in the two-phase
        shared-DB mode; after the only library of a single-sample run), ask the kernel to drop the
        Kraken database pages from the page cache so the alignment database can use the memory.
        Default: True. Never affects classification.
    prewarm_last_db : "off" (default), "on" or "auto": read the LAST database sequentially into
        the page cache in a background thread before alignment ("auto" = only for a network file
        system when the database is under about 90% resident).
    last_db_prefix_base : override the base directory for the shared (or per-sample)
        LAST DB.  Default: OUTDIR/shared_last_db/
    stop_on_error : if True, halt the batch on first failure. Default: continue.
    """
    from .metagenome import (_setup_batch_dirs, _SampleDirs,
                             FILLET_EXT, FLTCOMP_EXT, FLTMERGE_EXT, _DIR_MERGED, _DIR_COMPS,
                             _DIR_LIBRARIES)

    metadata_path = Path(metadata_path) if metadata_path else None
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    _setup_batch_dirs(outdir)

    # --benchmark: in-process CPU/RAM/disk-I/O/wall-time tracking. Phase A wired
    # only the 4 top-level phase boundaries; Phase B additionally wraps the
    # existing stage_callback/substage_cb hooks (already threaded through for
    # the TUI footer) so --benchmark gets real sub-step resolution -- preprocess
    # vs. screening, each DB-build sub-stage, and per-sample align vs. classify
    # -- with no new instrumentation needed at any lower-level call site.
    tracker = None
    if benchmark:
        from .benchmarking import ResourceTracker
        tracker = ResourceTracker(
            session_name=outdir.name,
            dataset=metadata_path.stem if metadata_path else outdir.name,
        )
        tracker.start()

    # --simulation needs the per-read dedup-dropped list (see preprocess_reads()'s
    # track_dropped_reads) to count PCR duplicates as true negatives -- auto-enable
    # it so this works without the user separately remembering --track-dropped-reads.
    if simulation:
        track_dropped_reads = True

    # ── Log file setup ───────────────────────────────────────────────────────
    _log_fh = None
    _orig_stdout = sys.stdout
    if log_file and verbose:
        _log_path = Path(log_file)
        _log_path.parent.mkdir(parents=True, exist_ok=True)
        _log_fh = open(_log_path, "w", encoding="utf-8", buffering=1)
        sys.stdout = _TeeStream(_orig_stdout, _log_fh)  # type: ignore[assignment]

    # ── Validate the (already-loaded) sample list ────────────────────────────
    if verbose and metadata_path:
        print(f"\n  Loaded metadata from {metadata_path} ...")
    if not samples:
        _finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
        raise ValueError(
            "No samples found" + (f" in {metadata_path}" if metadata_path else "")
        )

    # validate_batch_metadata() enforces TSV-sheet conventions (platform column
    # required, r1_path/bam_path required, is_control key present) that don't
    # apply to a standalone ad-hoc sample built directly by e.g. `fillet
    # metagenome` (which may use --query/--from-stage with no platform at
    # all) -- only enforce it for real metadata-sheet-loaded batches.
    if metadata_path:
        errors = validate_batch_metadata(samples)
        if errors:
            print("\n  Metadata validation errors:", file=sys.stderr)
            for e in errors:
                print(f"    ✗  {e}", file=sys.stderr)
            _finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
            raise ValueError(f"{len(errors)} metadata error(s) — fix before running batch")

    # Sample and replicate-group IDs become folder/file names -- check them
    # for every batch, not only sheet-loaded ones, before any work starts.
    from .batchmeta import sample_id_errors
    _id_errors = sample_id_errors([s.get("library_id") for s in samples], "library_id")
    _id_errors += sample_id_errors(
        sorted({s["merged_sample"] for s in samples if s.get("merged_sample")}), "merged_sample",
    )
    if _id_errors:
        print("\n  Sample ID errors:", file=sys.stderr)
        for e in _id_errors:
            print(f"    ✗  {e}", file=sys.stderr)
        _finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
        raise ValueError(f"{len(_id_errors)} sample ID error(s) — fix before running batch")

    # Per-sample stage-override validation (from_stage/maf_path/taxid_file/
    # last_db_prefix/skip_build_db) -- runs regardless of metadata_path, since
    # an ad-hoc in-memory sample (e.g. fillet metagenome) can carry these keys
    # too. Fails fast, before any real screening/DB-build work starts, rather
    # than mid-batch on whichever sample happens to have the bad override.
    _stage_errors, _stage_warnings = validate_sample_options(samples, outdir, use_shared_db)
    if _stage_warnings and verbose:
        print("\n  Stage-override warnings:", file=sys.stderr)
        for w in _stage_warnings:
            print(f"    !  {w}", file=sys.stderr)
    if _stage_errors:
        print("\n  Stage-override errors:", file=sys.stderr)
        for e in _stage_errors:
            print(f"    ✗  {e}", file=sys.stderr)
        _finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
        raise ValueError(f"{len(_stage_errors)} stage-override error(s) — fix before running batch")

    # H9: labelling controls in the batch-metadata sheet (is_control/
    # control_type/sample_type) previously had ZERO functional connection to
    # RELIC-LCA's blank-fraction contamination machinery -- only a separate,
    # optional --sample-sheet file (with a different, unreconciled vocabulary)
    # fed sample_roles/negative_samples. An explicit --sample-sheet always
    # wins here (never overridden) -- this only fills the gap when none was
    # given, matching FILLET_MANUAL.md's claim that metadata-sheet labelling
    # alone is sufficient.
    if sample_sheet is None:
        _auto_sample_sheet = _synthesize_sample_sheet_from_batch_metadata(samples, outdir)
        if _auto_sample_sheet is not None:
            sample_sheet = str(_auto_sample_sheet)
            if verbose:
                print(f"  Control librar(y/ies) auto-detected from batch metadata → {_auto_sample_sheet}")

    # Blank pooling: every negative-control library is aligned FIRST (stable reorder, only when the
    # batch has blanks) and then pooled, as evidence only, into each other library's final
    # classification. --no-pool-blanks (pool_blanks=False) restores the old per-library behaviour.
    _blank_ids = _blank_library_ids(samples, sample_sheet) if pool_blanks else []
    _phase3_samples = _blanks_first(samples, _blank_ids)
    if _blank_ids and verbose:
        print(f"  Blank pooling ON: {', '.join(_blank_ids)} will be aligned first and pooled into every other "
              f"library's classification as contamination evidence (disable with --no-pool-blanks).")

    def _pool_kwargs(lib_id: str, cache: Dict[str, Dict[str, Any]]) -> Dict[str, Any]:
        """pooled_blanks kwarg for run_sample_align_classify ({} when nothing to pool: byte-identical path),
        plus a log line naming the blanks pooled into this library and any blank that could not be."""
        if not _blank_ids or lib_id in _blank_ids:
            return {}
        entries = _pooled_blank_entries(lib_id, _blank_ids, samples, outdir, progress, results, cache)
        missing = [b for b in _blank_ids if b not in {e["sample_id"] for e in entries}]
        if entries:
            print(f"  [blank pooling] {lib_id}: pooling blank(s) {', '.join(e['sample_id'] for e in entries)} "
                  f"(evidence only; not added to this library's reported results)", flush=True)
        if missing:
            print(f"  [blank pooling] WARNING: {lib_id}: blank(s) {', '.join(missing)} not pooled "
                  f"(not completed / no alignment available)", file=sys.stderr, flush=True)
        return {"pooled_blanks": entries} if entries else {}

    # ── Load fossil records (age/site-resolved) ──────────────────────────────
    _fossil_records = read_fossil_table_structured(fossil_table) if fossil_table else []

    if metadata_path:
        shutil.copy2(metadata_path, outdir / "Metadata" / f"batch_metadata_copy{metadata_path.suffix}")

    n_samples = len(samples)
    progress = BatchProgress(outdir / "batch_progress.json", write_enabled=batch_bookkeeping)
    stats = BatchStats(samples)

    stats_json = outdir / "batch_stats.json"
    if resume and stats_json.exists():
        try:
            saved = BatchStats.load_from_json(stats_json)
            for lib_id in [s["library_id"] for s in samples]:
                if progress.status(lib_id) in ("complete", "screened"):
                    row = saved.get(lib_id)
                    if row:
                        stats.update(lib_id, row)
        except Exception:
            pass

    # ── Banner ────────────────────────────────────────────────────────────────
    if verbose:
        n_complete = sum(1 for s in samples if progress.status(s["library_id"]) == "complete")
        n_screened = sum(1 for s in samples if progress.status(s["library_id"]) == "screened")
        print_batch_header(
            samples=samples,
            metadata_path=metadata_path,
            outdir=outdir,
            nodes_path=nodes_path,
            blast_db_dir=blast_db_dir,
            kraken_db=kraken_db,
            regional_taxa=regional_taxa,
            fossil_table=fossil_table,
            config=config,
            uniqueness_index=uniqueness_index,
            no_uniweight=no_uniweight,
            threads=threads,
            resume=resume,
            use_shared_db=use_shared_db,
            n_complete=n_complete,
            n_screened=n_screened,
            last_train_file=last_train_file,
            last_whole_read=last_whole_read,
            min_length=min_length,
            dedup=dedup,
            adapter_check=adapter_check,
            min_kraken_unique_kmers=min_kraken_unique_kmers,
            max_kraken_dup_rate=max_kraken_dup_rate,
            min_kraken_reads=min_kraken_reads,
            max_seqs_per_taxon=max_seqs_per_taxon,
            chunked_db=chunked_db,
            min_ref_length=min_ref_length,
            ref_mode=ref_mode,
            em_iterations=em_iterations,
        )
        if _fossil_records:
            print(f"  Fossil records loaded: {len(_fossil_records)} occurrence(s) from {fossil_table}")
            print(flush=True)

    # Resolve actual tool names for display labels and print_tools_section
    _prep_label = preprocess_tool if preprocess_tool != "auto" else "fastp"
    _screen_label = screener if screener != "auto" else "krakenuniq"
    try:
        from .preprocessing import find_preprocessor
        _, _prep_label = find_preprocessor(preprocess_tool)
    except Exception:
        pass
    try:
        from .krakenutils import find_screener
        _, _screen_label = find_screener(screener)
    except Exception:
        pass

    if verbose:
        print_tools_section(
            preprocess_tool=preprocess_tool,
            screener=screener,
            kraken_db=kraken_db,
            blast_db_dir=blast_db_dir,
            no_uniweight=no_uniweight,
            uniqueness_index=uniqueness_index,
        )

    batch_start = time.time()
    results: List[Dict[str, Any]] = []
    # Strict-scoring failures of libraries that were complete in an earlier invocation and are skipped on resume: read back from the
    # run state (batch_progress.json) so a rerun still reports them and exits non-zero until the library is re-scored.
    resumed_strict_failures: Dict[str, str] = {}
    n_complete = 0
    n_failed = 0
    shared_db_prefix: Optional[Path] = None  # set in shared-DB mode

    display = LiveBatchDisplay(
        n_samples,
        global_total=n_samples * 2 if use_shared_db else n_samples,
        verbose=verbose,
    )
    # Feed per-sample input sizes (R1+R2 bytes) to the display so its ETA is
    # weighted by sample size — otherwise uneven samples (e.g. 86k vs 944k reads)
    # make a per-item-average ETA lurch when the big sample finishes.
    _sample_weights: Dict[str, float] = {}
    for _s in samples:
        _bytes = 0.0
        for _k in ("r1_path", "r2_path", "bam_path"):
            _p = _s.get(_k)
            if _p:
                try:
                    _bytes += Path(_p).stat().st_size
                except OSError:
                    pass
        if _bytes > 0:
            _sample_weights[_s["library_id"]] = _bytes
    if _sample_weights:
        display.set_sample_weights(_sample_weights)
    _total_input_bytes = sum(_sample_weights.values())
    if tracker:
        tracker.set_run_context(
            threads=threads, n_samples=n_samples, ref_mode=ref_mode,
            total_input_bytes=_total_input_bytes,
        )
    display.set_heuristic_eta_inputs(_total_input_bytes, threads)
    if _total_input_bytes > 0:
        from .batch_display import _heuristic_eta_hours
        _h_lo, _h_hi = _heuristic_eta_hours(_total_input_bytes, threads)
        print(f"  Rough total-batch estimate: ~{_h_lo:.0f}-{_h_hi:.0f} hours  "
              f"({_total_input_bytes / 1e9:.2f} GB input, {n_samples} sample(s), {threads} threads — "
              f"heuristic only, refines automatically once processing begins)")
        print()
    display.start()

    # The ~48 run_metagenome_pipeline() config params that are identical for
    # every sample in this batch -- built once here rather than re-listed at
    # each per-sample align+classify call site (see AlignClassifyConfig's own
    # docstring for why this consolidation matters).
    #
    # adapter_check must be passed through explicitly here: without it, the
    # Phase 3 (shared-DB) run_metagenome_pipeline(...) call falls back to the
    # function's hardcoded default (True) regardless of --no-adapter-check --
    # silently re-running the Hamming-1 adapter-remnant check a second time on
    # a FASTA Phase 1 already checked (see run_metagenome_pipeline's own
    # "apply the same adapter remnant check... for FASTQ inputs" comment --
    # its intent is always to mirror Phase 1's flag, not hardcode True). With
    # adapter_check=adapter_check reaching Phase 3 unconditionally via this
    # shared config, --no-adapter-check correctly skips that redundant second
    # pass.
    align_classify_cfg = AlignClassifyConfig(
        nodes_path=nodes_path,
        names_path=names_path,
        blast_db_dir=blast_db_dir,
        custom_ref_taxid_map=custom_ref_taxid_map,
        nt_index_path=nt_index_path,
        ref_scope=ref_scope,
        ref_mode=ref_mode,
        curate_refs=curate_refs,
        max_ref_n_fraction=max_ref_n_fraction,
        dedup_similarity=dedup_similarity,
        last_train_file=last_train_file,
        last_min_score=last_min_score,
        last_m=last_m,
        last_whole_read=last_whole_read,
        max_hsps=max_hsps,
        evalue=evalue,
        max_target_seqs=max_target_seqs,
        chunk_size=chunk_size,
        resume=resume,
        taxonomy_tsv=taxonomy_tsv,
        root_taxid=root_taxid,
        sample_sheet=sample_sheet,
        regional_taxa=regional_taxa,
        config=config,
        em_iterations=em_iterations,
        dirichlet_alpha=dirichlet_alpha,
        damage_weight=damage_weight,
        no_deconvolve=no_deconvolve,
        no_supplementary_report=no_supplementary_report,
        simulation=simulation,
        sim_nt_index=sim_nt_index,
        sim_manifest=sim_manifest,
        sim_min_resolution_fraction=sim_min_resolution_fraction,
        sim_metadata_file=sim_metadata_file,
        sim_strict=sim_strict,
        no_damage_plots=no_damage_plots,
        damage_plots_top_n=damage_plots_top_n,
        damage_plots_max_tier=damage_plots_max_tier,
        use_mini_db=use_mini_db,
        max_clade_seqs_per_taxon=max_clade_seqs_per_taxon,
        max_clade_db_mb=max_clade_db_mb,
        mini_db_timeout_min=mini_db_timeout_min,
        max_parallel_mini_dbs=max_parallel_mini_dbs,
        max_viewer_reads=max_viewer_reads,
        no_viewer=no_viewer,
        sqlite_viewer=sqlite_viewer,
        uniqueness_index=uniqueness_index,
        no_uniweight=no_uniweight,
        track_dropped_reads=track_dropped_reads,
        track_read_fate=(read_ledger != "off"),
        read_ledger=read_ledger,
        read_ledger_format=read_ledger_format,
        read_ledger_in_db=read_ledger_in_db,
        yes=yes,
        custom_ref_fastas=custom_ref_fastas or [],
        max_seed_rank=max_seed_rank,
        max_seqs_per_taxon=max_seqs_per_taxon,
        chunked_db=chunked_db,
        chunked_db_rank=chunked_db_rank,
        parallel_chunks=parallel_chunks,
        chunk_timeout_sec=chunk_timeout_sec,
        keep_chunk_mafs=keep_chunk_mafs,
        skip_db_healthcheck=skip_db_healthcheck,
        mode=mode,
        preprocess_tool=preprocess_tool,
        min_length=min_length,
        dedup=dedup,
        adapter_check=adapter_check,
        kraken_db=kraken_db,
        screener=screener,
        min_kraken_reads=min_kraken_reads,
        min_kraken_unique_kmers=min_kraken_unique_kmers,
        max_kraken_dup_rate=max_kraken_dup_rate,
        # Every sample shares this batch folder: per-sample exports are
        # written as each sample finishes and the run-wide files are rebuilt
        # once afterwards (_rebuild_run_exports).
        defer_combined_exports=True,
        # Single-library per-library runs (`fillet metagenome`): release the screening database after the
        # screening stage and optionally pre-warm the LAST database. A multi-library per-library batch
        # screens a library at a time between alignments, so nothing is released there.
        release_kraken_cache=bool(release_kraken_cache and not use_shared_db and n_samples == 1),
        prewarm_last_db=(prewarm_last_db if (not use_shared_db and n_samples == 1) else "off"),
    )
    # Phase 3 (shared-DB align+classify) always supplies an already-
    # preprocessed FASTA directly and has already screened via Phase 1 --
    # kraken_db=None matches run_metagenome_pipeline's own "no screening
    # requested" signal exactly (today's code hardcodes this too), unlike
    # the legacy per-library loop above, which does its own Stage 1
    # screening per sample and needs the real kraken_db value.
    align_classify_cfg_prescreened = dataclasses.replace(align_classify_cfg, kraken_db=None)

    # ═══════════════════════════════════════════════════════════════════════════
    # TWO-PHASE SHARED-DB MODE
    # ═══════════════════════════════════════════════════════════════════════════
    if use_shared_db:
        db_base = Path(last_db_prefix_base) if last_db_prefix_base else outdir / "shared_last_db"
        shared_db_prefix = db_base / "batch_shared"

        # ── Phase 1: Preprocess + Screen all samples ───────────────────────────
        if verbose:
            print_phase_header(1, 3, "Preprocess + screen all samples", n_samples,
                               description=_PHASE1_DESC)
        display.set_phase(1, 3, f"Preprocess + Screen  ({_prep_label} → {_screen_label})", n_samples=n_samples)
        if tracker:
            tracker.start_step("Preprocess + Screen")

        all_raw_taxids: Set[str] = set()
        screening_cache: Dict[str, Dict[str, Any]] = {}  # lib_id → {query, raw_taxids, ...}

        for idx, sample in enumerate(samples, start=1):
            lib_id = sample["library_id"]
            sample_outdir = _SampleDirs(outdir, lib_id).run_dir
            cur_status = progress.status(lib_id)

            # "running" is included here alongside "screened"/"complete": Phase 3
            # (below) unconditionally overwrites a sample's status to "running" the
            # moment it starts align+classify (see progress.set_status(lib_id,
            # "running", ...) in the Phase 3 loop), clobbering the "screened" marker
            # this same Phase 1 loop set moments earlier -- even though set_status
            # merges kwargs rather than replacing the record, so screened_at/
            # preprocessed_query/taxids_file/preprocess_stats all survive that
            # overwrite intact. Without "running" in this tuple, a process killed
            # mid-Phase-3 (e.g. mid-alignment) leaves status="running" on disk,
            # and a resumed run's Phase 1 loop wouldn't recognize that as
            # "already screened", silently redoing preprocessing + KrakenUniq
            # screening from scratch for that sample despite fully valid cached
            # data sitting right there in the same progress record. The file-
            # existence check two lines below (Path(cached_taxids_file).exists())
            # is the real safety net -- if a "running" record's cache is somehow
            # missing/stale, it still falls through to "Fall through to re-run
            # screening if cache is stale" below, so widening this tuple cannot
            # cause a "running" sample with genuinely absent cache to be misused.
            #
            # "failed" is included for the same reason: a sample that failed
            # during Phase 3 (align/classify) AFTER Phase 1 screening completed
            # fine still has its screening fields intact on disk (set_status()
            # merges kwargs into the existing record rather than replacing it,
            # confirmed above/below), but without "failed" here, a --resume run
            # would silently redo preprocessing + KrakenUniq screening from
            # scratch for that sample instead of reusing the still-valid cache.
            # The same file-existence check two lines below is the safety net
            # if a "failed" record's cache turns out to be genuinely missing.
            if resume and cur_status in ("screened", "running", "complete", "failed"):
                # Already screened — reload cached taxids and query path
                cached_query = progress.get_field(lib_id, "preprocessed_query")
                cached_taxids_file = progress.get_field(lib_id, "taxids_file")
                if cached_query and cached_taxids_file and Path(cached_taxids_file).exists():
                    cached_taxids = set(Path(cached_taxids_file).read_text().splitlines())
                    cached_taxids.discard("")
                    all_raw_taxids.update(cached_taxids)
                    cached_prep_stats = progress.get_field(lib_id, "preprocess_stats") or {}
                    if not cached_prep_stats:
                        # This sample was screened by an earlier run, before
                        # preprocess_stats started being cached -- recover what
                        # we can from the preprocessing files that run still
                        # left on disk, rather than showing nothing.
                        from .metagenome import reconstruct_preprocess_stats_from_disk
                        cached_prep_stats = reconstruct_preprocess_stats_from_disk(
                            Path(cached_query).parent, lib_id
                        )
                    cached_unclass_frac = progress.get_field(lib_id, "screener_unclassified_fraction")
                    if cached_unclass_frac is None:
                        # Same backfill idea as preprocess_stats above, for entries
                        # that predate caching this field: the KrakenUniq/Kraken2
                        # report itself is still on disk, so re-derive it directly.
                        # NOTE: screening/ is a SIBLING of preprocessing/ under
                        # RunData/<lib_id>/ (via _SampleDirs, keyed by lib_id, not
                        # the numbered dir sample_outdir uses) -- derive from
                        # cached_query's parent, matching reconstruct_preprocess_
                        # stats_from_disk's own path derivation just above.
                        _screen_dir = Path(cached_query).parent.parent / "screening"
                        for _cand in (
                            _screen_dir / f"{lib_id}.krakenuniq.report.txt",
                            _screen_dir / f"{lib_id}.kraken2.report.txt",
                        ):
                            if _cand.exists():
                                from .krakenutils import get_unclassified_fraction
                                cached_unclass_frac = get_unclassified_fraction(_cand)
                                break
                    screening_cache[lib_id] = {
                        "query": cached_query,
                        "raw_taxids": cached_taxids,
                        "preprocess_stats": cached_prep_stats,
                        "screener_unclassified_fraction": cached_unclass_frac,
                    }
                    if verbose:
                        mark = "✓" if cur_status == "complete" else "~"
                        print(f"\n  {mark}  [{idx}/{n_samples}]  {lib_id}  — screening already done "
                              f"({len(cached_taxids):,} taxids)")
                        if cached_prep_stats:
                            from .metagenome import print_preprocess_stats
                            print_preprocess_stats(cached_prep_stats, lib_id)
                    # H8: this is the DOMINANT resume path (a genuinely valid
                    # on-disk screening cache for cur_status in ("screened",
                    # "running", "complete", "failed")) -- Phase 1's own unit
                    # of global work for this sample is done (screening
                    # genuinely already succeeded), regardless of what
                    # happens to it later in Phase 3. Without this call,
                    # LiveBatchDisplay's global_total (= n_samples * 2 in
                    # shared-DB mode) never gets this sample's Phase-1 slot
                    # credited, so the footer's global bar stays permanently
                    # short by 1 unit per resumed sample -- this was the
                    # dominant real-world cause of H8 (the 3 previously-
                    # patched call sites only covered rarer fallback/edge
                    # branches this loop otherwise falls through to). Pass
                    # the sample's own known weight, exactly like the other
                    # resume-skip call sites -- this sample was never made
                    # "active" via sample_starting() in this invocation, so
                    # _active_weight would otherwise be 0.0 for it.
                    display.sample_done(lib_id, 0.0, weight=_sample_weights.get(lib_id))
                    continue
                # Fall through to re-run screening if cache is stale

            # This check requires the `resume` gate, matching its sibling above
            # (and the analogous Phase 3 check): without it, `--no-resume` on an
            # outdir with a leftover batch_progress.json from an earlier run
            # would silently skip screening any sample already marked
            # "complete" -- its taxids would never reach all_raw_taxids, and it
            # would vanish from Phase 3 too (no entry in screening_cache). If
            # every sample was previously complete, all_raw_taxids stays empty
            # and the pipeline raises "No taxids found across any sample"
            # immediately.
            if resume and cur_status == "complete":
                n_complete += 1
                display.sample_done(lib_id, 0.0, weight=_sample_weights.get(lib_id))
                if verbose:
                    print(f"  ✓  [{idx}/{n_samples}]  {lib_id}  — already complete")
                continue

            _screen_t0 = time.time()
            display.sample_starting(idx, lib_id)
            if verbose:
                print(f"\n  [{idx}/{n_samples}]  {lib_id}  — screening ...", flush=True)

            try:
                sample_poly_g = sample.get("two_color_chemistry", False)
                screen_result = run_screening_phase(
                    fastq_r1=sample.get("r1_path") or None,
                    fastq_r2=sample.get("r2_path") or None,
                    bam=sample.get("bam_path") or None,
                    # A sample may supply an already-preprocessed FASTA directly
                    # (skips Stage 0) or an already-known taxid file (skips Stage
                    # 1 Kraken2/KrakenUniq entirely) -- neither key exists on a
                    # metadata-TSV-loaded sample today (load_batch_metadata has
                    # no such columns), so this is purely additive for existing
                    # `fillet batch` callers; it's how a single ad-hoc sample
                    # (e.g. `fillet metagenome --query ...`) can flow through
                    # this same engine.
                    query=sample.get("query") or None,
                    taxid_file=sample.get("taxid_file") or None,
                    preprocess_tool=preprocess_tool,
                    min_length=min_length,
                    dedup=dedup,
                    adapter_check=adapter_check,
                    poly_g_trim=sample_poly_g,
                    # Per-sample dataset-onramps skip flags (tri-state None/
                    # True/False from load_batch_metadata() -- `or False`
                    # normalizes to the plain bool preprocess_reads() expects;
                    # see feature_dataset_onramps_plan_2026-09-17.md).
                    skip_adapter_trim=sample.get("skip_adapter_trim") or False,
                    skip_merge=sample.get("skip_merge") or False,
                    skip_dedup=sample.get("skip_dedup") or False,
                    sample_id=lib_id,
                    outdir=outdir,
                    kraken_db=kraken_db,
                    screener=screener,
                    min_kraken_reads=min_kraken_reads,
                    min_kraken_unique_kmers=min_kraken_unique_kmers,
                    max_kraken_dup_rate=max_kraken_dup_rate,
                    threads=threads,
                    verbose=verbose,
                    track_dropped_reads=track_dropped_reads,
                    track_read_fate=(read_ledger != "off"),
                    stage_callback=_bench_stage_cb(display, tracker, lib_id, "Preprocess + Screen"),
                )

                raw_taxids = screen_result["raw_taxids"]
                all_raw_taxids.update(raw_taxids)

                # Cache the taxid list for this sample so we can reload on resume
                sample_taxids_file = sample_outdir / "screening" / f"{lib_id}.screen_taxids.txt"
                sample_taxids_file.parent.mkdir(parents=True, exist_ok=True)
                sample_taxids_file.write_text("\n".join(sorted(raw_taxids)) + "\n", encoding="utf-8")

                screening_cache[lib_id] = screen_result
                progress.set_status(
                    lib_id, "screened",
                    outdir=str(sample_outdir),
                    preprocessed_query=screen_result["query"],
                    taxids_file=str(sample_taxids_file),
                    preprocess_stats=screen_result.get("preprocess_stats", {}),
                    screener_unclassified_fraction=screen_result.get("screener_unclassified_fraction"),
                    screened_at=time.strftime("%Y-%m-%dT%H:%M:%S"),
                )

                prep = screen_result.get("preprocess_stats", {})
                stats.update(lib_id, {
                    "raw_reads": prep.get("raw_reads"),
                    "after_polyg_trim": prep.get("after_polyg_trim"),
                    "after_adapter_trim": prep.get("after_trim"),
                    "after_length_filter": prep.get("after_length_filter"),
                    "after_adapter_check": prep.get("after_adapter_check"),
                    "after_dedup": prep.get("after_dedup"),
                    "pct_dedup": prep.get("pct_dedup"),
                    "mean_read_length": prep.get("mean_read_length"),
                    "reads_into_screening": prep.get("after_dedup"),
                    "taxids_raw": screen_result.get("taxids_from_screener"),
                    **_derived_batch_stats(prep, screen_result.get("screener_unclassified_fraction")),
                })
                if batch_bookkeeping:
                    _write_batch_stats(stats, outdir, stats_json)
                display.sample_done(lib_id, time.time() - _screen_t0,
                                    reads=prep.get("after_dedup", 0) or 0,
                                    taxa=len(raw_taxids))

            except Exception as exc:
                n_failed += 1
                tb = traceback.format_exc()
                progress.set_status(lib_id, "failed",
                                    error=str(exc),
                                    failed_at=time.strftime("%Y-%m-%dT%H:%M:%S"))
                err_log = sample_outdir / "error.log"
                sample_outdir.mkdir(parents=True, exist_ok=True)
                err_log.write_text(tb, encoding="utf-8")
                if verbose:
                    print(f"  ✗  {lib_id}  screening FAILED: {exc}", file=sys.stderr)
                display.sample_failed(lib_id)
                if stop_on_error:
                    _rebuild_run_exports(outdir, verbose)
                    display.stop()
                    _finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
                    raise

        # Screening (Phase 1) is over for every library: the screening database is not needed again,
        # so hand its page-cache memory back before the alignment phase (opt out: --keep-kraken-cached).
        if release_kraken_cache and kraken_db and screening_cache:
            from .dbcache import release_kraken_db
            release_kraken_db(str(kraken_db), screener, log=(print if verbose else (lambda _t: None)))

        if not all_raw_taxids:
            display.stop()
            _finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
            raise RuntimeError("No taxids found across any sample — check Kraken2 results.")

        # ── Build shared LAST DB (once for the whole batch) ────────────────────
        from .metagenome import _db_exists

        display.set_phase(2, 3, "Build shared LAST DB  (blastdbcmd → lastdb)", n_samples=0)
        if tracker:
            tracker.start_step("Build shared LAST DB")

        # _build_shared_db() is now ALWAYS called (not skipped entirely when the
        # LAST DB already exists) -- it has its own internal, finer-grained
        # _lastdb_already_built fast path that reuses the on-disk LAST DB but
        # still checks/builds the UniqWeight index if that hadn't finished yet.
        # A coarse "skip the whole function" shortcut here would silently leave
        # UniqWeight permanently unbuilt on any resume/restart where the LAST DB
        # happened to already exist.
        if not (skip_build_if_exists and _db_exists(shared_db_prefix)):
            if not blast_db_dir and not custom_ref_fastas:
                display.stop()
                _finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
                raise ValueError("--blast-db-dir or --custom-ref-fasta is required to build the LAST database")
        db_build_result = _build_shared_db(
            all_raw_taxids=all_raw_taxids,
            nodes_path=nodes_path,
            blast_db_dir=blast_db_dir,
            custom_ref_fastas=custom_ref_fastas,
            custom_ref_taxid_map=custom_ref_taxid_map,
            shared_db_prefix=shared_db_prefix,
            threads=threads,
            verbose=verbose,
            max_seed_rank=max_seed_rank,
            max_seqs_per_taxon=max_seqs_per_taxon,
            min_ref_length=min_ref_length,
            no_uniweight=no_uniweight,
            ref_mode=ref_mode,
            skip_build_if_exists=skip_build_if_exists,
            skip_db_healthcheck=skip_db_healthcheck,
            anchor_pull=anchor_pull,
            anchor_pull_max_per_seed=anchor_pull_max_per_seed,
            anchor_pull_max_descendants=anchor_pull_max_descendants,
            organelle_cap_override=organelle_cap_override,
            organelle_diversity_n_override=organelle_diversity_n_override,
            barcode_per_locus_cap_override=barcode_per_locus_cap_override,
            refking_locus_fix=refking_locus_fix,
            refking_locus_cap=refking_locus_cap,
            substage_cb=functools.partial(_bench_substage_cb, display, tracker),
        )

        if tracker:
            _db_prefix = Path(db_build_result["shared_db_prefix"])
            _db_size_bytes = sum(
                p.stat().st_size for p in _db_prefix.parent.glob(_db_prefix.name + ".*")
                if p.is_file()
            )
            tracker.set_run_context(
                n_sequences=db_build_result.get("n_sequences"), db_size_bytes=_db_size_bytes,
            )

        # Write union taxid list for reference
        union_taxid_file = db_base / "batch_union_taxids.txt"
        if not union_taxid_file.exists():
            union_taxid_file.write_text("\n".join(sorted(all_raw_taxids)) + "\n", encoding="utf-8")

        # Optional (--prewarm-last-db): read the shared LAST database into the page cache in the
        # background while the first library starts aligning. Never raises; stopped after Phase 3.
        from .dbcache import start_prewarm
        _prewarm_thread = start_prewarm(prewarm_last_db, str(db_build_result.get("shared_db_prefix") or shared_db_prefix),
                                        log=(print if verbose else (lambda _t: None)))

        # ── Phase 3: Align + Classify each sample ──────────────────────────────
        if verbose:
            print_phase_header(3, 3, "Align + classify each sample", n_samples,
                               description=_PHASE2_DESC)
            print_lca_settings(config, last_train_file, uniqueness_index, no_uniweight,
                               blast_db_dir=blast_db_dir, lca_overrides=lca_overrides,
                               last_whole_read=last_whole_read)
        display.set_phase(3, 3, "Align + Classify  (lastal → RELIC-LCA)", n_samples=n_samples)
        if tracker:
            tracker.start_step("Align + Classify")

        for idx, sample in enumerate(_phase3_samples, start=1):
            lib_id = sample["library_id"]
            sample_outdir = _SampleDirs(outdir, lib_id).run_dir
            cur_status = progress.status(lib_id)

            if resume and cur_status == "complete":
                n_complete += 1
                _remember_resumed_strict_failure(progress, lib_id, resumed_strict_failures)
                display.sample_done(lib_id, 0.0, weight=_sample_weights.get(lib_id))
                if verbose:
                    print(f"  ✓  [{idx}/{n_samples}]  {lib_id}  — already complete")
                continue

            if cur_status == "failed" and lib_id not in screening_cache:
                if verbose:
                    print(f"  ✗  [{idx}/{n_samples}]  {lib_id}  — failed in Phase 1, skipping")
                # H8: this sample's Phase 1 (screening) genuinely failed --
                # display.sample_failed() was already called for it once,
                # in THIS invocation's Phase 1 loop (n_failed was
                # incremented there too, so it is NOT repeated here --
                # n_complete/n_failed count physical SAMPLES, once each,
                # not phase-slots). But that only credited Phase 1's global
                # slot; without resolving Phase 3's slot too, the footer's
                # global bar is permanently stuck below 100% after ANY
                # screening failure, resumed or not. weight= since this
                # sample was never made "active" via sample_starting() in
                # Phase 3 (we are skipping before that call).
                display.sample_failed(lib_id, weight=_sample_weights.get(lib_id))
                continue

            screen_data = screening_cache.get(lib_id)
            if screen_data is None:
                if verbose:
                    print(f"  !  [{idx}/{n_samples}]  {lib_id}  — no screening data, skipping")
                # H8: defensive sibling of the branch just above -- covers
                # any sample that reaches Phase 3 with no usable screening
                # data at all (e.g. Phase 1's own "complete but cache
                # missing" fallback leaving no screening_cache entry,
                # should cur_status ever not already be caught by this
                # loop's own "resume and complete" check above). Nothing
                # can run for this sample in Phase 3, so it resolves as a
                # failure, matching the branch above; not counted in
                # n_complete/n_failed here for the same double-counting
                # reason given above -- only the display bookkeeping (this
                # sample's Phase-3 global slot) is genuinely unresolved.
                display.sample_failed(lib_id, weight=_sample_weights.get(lib_id))
                continue

            preprocessed_query = screen_data["query"]
            # Phase 1 already ran preprocess_reads() (fresh or resumed-from-cache
            # via BatchProgress) -- its dedup-dropped-reads path (when tracked)
            # lives in the cached preprocess_stats, since this call supplies
            # `query=` directly and never re-triggers Stage 0 itself.
            sim_dedup_dropped_path = screen_data.get("preprocess_stats", {}).get("dedup_dropped_path")
            # Same situation as sim_dedup_dropped_path immediately above: this
            # call supplies `query=` directly (Stage 0 already ran in Phase 1),
            # so run_metagenome_pipeline's own prep_stats-derived read count
            # would stay empty -- pass the real count through explicitly so
            # reads_per_million doesn't silently fall back to counting
            # assignment rows for every fillet batch run.
            after_dedup_count = screen_data.get("preprocess_stats", {}).get("after_dedup")
            display.sample_starting(idx, lib_id)

            if verbose:
                # atomic_print: holds the same lock the background footer-redraw
                # thread needs before it can run _draw_footer() (including a
                # resize's scroll-push) -- without it, that push can land its
                # blank lines physically between two of these print() calls,
                # looking like the info between them (e.g. Site:) went missing
                # even though nothing was actually erased. See atomic_print's
                # own docstring for details.
                with display.atomic_print():
                    print(f"\n  ┌─ [{idx}/{n_samples}]  {lib_id}")
                    print(f"  │   Output: {sample_outdir}")
                    # Show site/age/type from metadata if available
                    meta_parts = []
                    if sample.get("site_name"):
                        meta_parts.append(sample["site_name"])
                    if sample.get("country"):
                        meta_parts.append(sample["country"])
                    if sample.get("age_BP"):
                        meta_parts.append(f"{int(float(sample['age_BP'])):,} BP")
                    if meta_parts:
                        print(f"  │   Site:   {', '.join(meta_parts)}")
                    print("  │", flush=True)

            progress.set_status(lib_id, "running", started_at=time.strftime("%Y-%m-%dT%H:%M:%S"))
            stats.start(lib_id)
            _sample_t0 = time.time()

            try:
                sample_poly_g = sample.get("two_color_chemistry", False)

                _fos_taxa, _fos_ev = filter_fossil_taxa_for_sample(
                    _fossil_records, sample.get("site_name"), sample.get("age_BP")
                ) if _fossil_records else (None, [])

                _pool_kw = _pool_kwargs(lib_id, screening_cache)
                sample_result = run_sample_align_classify(
                    sample, align_classify_cfg_prescreened,
                    # Supply preprocessed FASTA directly (skip Stage 0)
                    query=preprocessed_query,
                    sample_id=lib_id,
                    outdir=outdir,
                    sim_dedup_dropped_path=sim_dedup_dropped_path,
                    after_dedup_override=after_dedup_count,
                    # Supply union taxid file (skip Stage 1 Kraken2)
                    taxid_file=str(union_taxid_file),
                    # Point at pre-built shared DB (skip Stage 2)
                    last_db_prefix=shared_db_prefix,
                    skip_build_if_exists=True,
                    last_threads=last_threads,
                    threads=threads,
                    lca_overrides=lca_overrides,
                    fossil_taxa_override=_fos_taxa if _fos_taxa else None,
                    fos_evidence_texts_override=_fos_ev if _fos_ev else None,
                    regional_taxa_override=sample_regional_taxa_override(
                        sample, per_sample_plausibility, eco_cache_dir, verbose,
                        never_implausible=never_implausible,
                        never_implausible_path=never_implausible_path,
                        evidence_settings=evidence_settings,
                        nodes_path=str(nodes_path) if nodes_path else None,
                        names_path=names_path,
                    ),
                    verbose=verbose,
                    stage_callback=_bench_stage_cb(display, tracker, lib_id, "Align + Classify"),
                    **_pool_kw,
                )

                prep = screen_data.get("preprocess_stats", {})
                stats.update(lib_id, {
                    "raw_reads": prep.get("raw_reads"),
                    "after_polyg_trim": prep.get("after_polyg_trim"),
                    "after_adapter_trim": prep.get("after_trim"),
                    "after_length_filter": prep.get("after_length_filter"),
                    "after_adapter_check": prep.get("after_adapter_check"),
                    "after_dedup": prep.get("after_dedup"),
                    "pct_dedup": prep.get("pct_dedup"),
                    "mean_read_length": prep.get("mean_read_length"),
                    "reads_into_screening": prep.get("after_dedup"),
                    "taxids_raw": screen_data.get("taxids_from_screener"),
                    "taxids_expanded": db_build_result.get("taxids_expanded"),
                    "nt_sequences": db_build_result.get("n_sequences"),
                    "align_chunks": sample_result.get("align_chunks"),
                    "align_resumed": sample_result.get("align_resumed"),
                    "reads_assigned": sample_result.get("reads_assigned"),
                    "reads_unassigned": sample_result.get("reads_unassigned"),
                    "pct_assigned": sample_result.get("pct_assigned"),
                    "taxa_with_reads": sample_result.get("taxa_with_reads"),
                    "reads_with_damage": sample_result.get("reads_with_damage"),
                    "mean_damage_score": sample_result.get("mean_damage_score"),
                    **_derived_batch_stats(prep, screen_data.get("screener_unclassified_fraction")),
                })
                stats.complete(lib_id)
                progress.set_status(lib_id, "complete",
                                    completed_at=time.strftime("%Y-%m-%dT%H:%M:%S"),
                                    sqlite=sample_result.get("sqlite_path"),
                                    simulation_strict_failure=sample_result.get("simulation_strict_failure") or None)
                _sample_elapsed = time.time() - _sample_t0
                n_complete += 1
                reads_done = sample_result.get("reads_assigned", 0) or 0
                taxa_done = sample_result.get("taxa_with_reads", 0) or 0
                if verbose:
                    # Phase 1's per-sample block prints raw/trimmed/merged/dedup
                    # counts; the Phase 3 completion line surfaces
                    # reads_unassigned/pct_assigned/mean_damage_score here too
                    # (already computed for batch_stats.tsv) alongside the
                    # "reads assigned / taxa" summary, instead of leaving them
                    # only in the post-hoc TSV.
                    _extra = [f"{reads_done:,} reads assigned", f"{taxa_done:,} taxa"]
                    _unassigned = sample_result.get("reads_unassigned")
                    if _unassigned is not None:
                        _extra.append(f"{int(_unassigned):,} unassigned")
                    _pct = sample_result.get("pct_assigned")
                    if _pct is not None:
                        _extra.append(f"{_pct:.1f}% assigned")
                    _dmg = sample_result.get("mean_damage_score")
                    if _dmg is not None:
                        _extra.append(f"damage={_dmg:.3f}")
                    print(f"  └─ ✓  {lib_id}  "
                          f"[{_fmt_elapsed(_sample_elapsed)}]  "
                          + "  ·  ".join(_extra))
                display.sample_done(lib_id, _sample_elapsed,
                                    reads=reads_done, taxa=taxa_done)
                results.append({"library_id": lib_id, "status": "complete", **sample_result})

            except Exception as exc:
                n_failed += 1
                tb = traceback.format_exc()
                stats.complete(lib_id, failed=True)
                progress.set_status(lib_id, "failed",
                                    error=str(exc),
                                    failed_at=time.strftime("%Y-%m-%dT%H:%M:%S"))
                err_log = sample_outdir / "error.log"
                sample_outdir.mkdir(parents=True, exist_ok=True)
                err_log.write_text(tb, encoding="utf-8")
                if verbose:
                    print(f"  └─ ✗  {lib_id}  FAILED: {exc}", file=sys.stderr)
                display.sample_failed(lib_id)
                if stop_on_error:
                    _rebuild_run_exports(outdir, verbose)
                    display.stop()
                    _finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
                    raise

            if batch_bookkeeping:
                _write_batch_stats(stats, outdir, stats_json)

        if _prewarm_thread is not None:
            _prewarm_thread.stop(5.0)

    # ═══════════════════════════════════════════════════════════════════════════
    # PER-LIBRARY DB MODE (legacy / --no-shared-db)
    # ═══════════════════════════════════════════════════════════════════════════
    else:
        if verbose:
            print_phase_header(1, 1, "Preprocess + screen + align + classify", n_samples,
                               description=(
                                   "Each sample runs the full pipeline independently: preprocess → "
                                   "KrakenUniq screen → build per-sample LAST DB → align → RELIC-LCA classify."
                               ))
            print_lca_settings(config, last_train_file, uniqueness_index, no_uniweight,
                               blast_db_dir=blast_db_dir, lca_overrides=lca_overrides,
                               last_whole_read=last_whole_read)
        display.set_phase(1, 1, f"Full pipeline  ({_prep_label} → {_screen_label} → lastal → RELIC-LCA)", n_samples=n_samples)
        if tracker:
            tracker.start_step("Full pipeline")

        for idx, sample in enumerate(_phase3_samples, start=1):
            lib_id = sample["library_id"]
            sample_outdir = _SampleDirs(outdir, lib_id).run_dir

            if resume and progress.status(lib_id) == "complete":
                n_complete += 1
                _remember_resumed_strict_failure(progress, lib_id, resumed_strict_failures)
                display.sample_done(lib_id, 0.0, weight=_sample_weights.get(lib_id))
                if verbose:
                    print(f"  ✓  [{idx:>{len(str(n_samples))}}/{n_samples}]  {lib_id}  — already complete")
                continue

            # A sample's own last_db_prefix/skip_build_db override the engine-
            # computed defaults below -- neither key exists on a metadata-TSV
            # sample today, so this is purely additive; it's how a single
            # ad-hoc sample (e.g. `fillet metagenome --last-db-prefix ...`)
            # flows through this same engine.
            if sample.get("last_db_prefix"):
                db_prefix = Path(sample["last_db_prefix"])
            elif last_db_prefix_base:
                db_prefix = Path(last_db_prefix_base) / lib_id / lib_id
            else:
                db_prefix = outdir / "shared_last_db" / lib_id / lib_id
            _sample_skip_build = sample.get("skip_build_db")
            _skip_build_if_exists = (
                _sample_skip_build if _sample_skip_build is not None else skip_build_if_exists
            )

            display.sample_starting(idx, lib_id)
            if verbose:
                # atomic_print: see the shared-DB path above for details on
                # what this guards against (a footer resize's scroll-push
                # racing these print() calls on a separate fd).
                with display.atomic_print():
                    print()
                    print(f"  ┌─ [{idx}/{n_samples}]  {lib_id}")
                    print(f"  │   Output: {sample_outdir}")
                    meta_parts = []
                    if sample.get("site_name"):
                        meta_parts.append(sample["site_name"])
                    if sample.get("country"):
                        meta_parts.append(sample["country"])
                    if sample.get("age_BP"):
                        meta_parts.append(f"{int(float(sample['age_BP'])):,} BP")
                    if meta_parts:
                        print(f"  │   Site:   {', '.join(meta_parts)}")
                    print("  │", flush=True)

            progress.set_status(lib_id, "running", outdir=str(sample_outdir),
                                started_at=time.strftime("%Y-%m-%dT%H:%M:%S"))
            stats.start(lib_id)
            _sample_t0 = time.time()

            try:
                sample_poly_g = sample.get("two_color_chemistry", False)
                _fos_taxa, _fos_ev = filter_fossil_taxa_for_sample(
                    _fossil_records, sample.get("site_name"), sample.get("age_BP")
                ) if _fossil_records else (None, [])
                _pool_kw = _pool_kwargs(lib_id, {})
                sample_result = run_sample_align_classify(
                    sample, align_classify_cfg,
                    fastq_r1=sample.get("r1_path") or None,
                    fastq_r2=sample.get("r2_path") or None,
                    bam=sample.get("bam_path") or None,
                    query=sample.get("query") or None,
                    taxid_file=sample.get("taxid_file") or None,
                    from_stage=sample.get("from_stage") or None,
                    maf_path=sample.get("maf_path") or None,
                    poly_g_trim=sample_poly_g,
                    sample_id=lib_id,
                    outdir=outdir,
                    last_db_prefix=db_prefix,
                    skip_build_if_exists=_skip_build_if_exists,
                    last_threads=last_threads,
                    threads=threads,
                    lca_overrides=lca_overrides,
                    fossil_taxa_override=_fos_taxa if _fos_taxa else None,
                    fos_evidence_texts_override=_fos_ev if _fos_ev else None,
                    regional_taxa_override=sample_regional_taxa_override(
                        sample, per_sample_plausibility, eco_cache_dir, verbose,
                        never_implausible=never_implausible,
                        never_implausible_path=never_implausible_path,
                        evidence_settings=evidence_settings,
                        nodes_path=str(nodes_path) if nodes_path else None,
                        names_path=names_path,
                    ),
                    verbose=verbose,
                    stage_callback=_bench_stage_cb(display, tracker, lib_id, "Full pipeline"),
                    **_pool_kw,
                )

                prep = sample_result.get("preprocess_stats", {})
                stats.update(lib_id, {
                    "raw_reads": prep.get("raw_reads"),
                    "after_polyg_trim": prep.get("after_polyg_trim"),
                    "after_adapter_trim": prep.get("after_trim"),
                    "after_length_filter": prep.get("after_length_filter"),
                    "after_adapter_check": prep.get("after_adapter_check"),
                    "after_dedup": prep.get("after_dedup"),
                    "pct_dedup": prep.get("pct_dedup"),
                    "mean_read_length": prep.get("mean_read_length"),
                    "reads_into_screening": prep.get("after_dedup"),
                    "taxids_raw": sample_result.get("taxids_from_screener"),
                    "taxids_expanded": sample_result.get("taxids_expanded")
                        if isinstance(sample_result.get("taxids_expanded"), int) else None,
                    "nt_sequences": sample_result.get("n_sequences")
                        if isinstance(sample_result.get("n_sequences"), int) else None,
                    "align_chunks": sample_result.get("align_chunks"),
                    "align_resumed": sample_result.get("align_resumed"),
                    "reads_assigned": sample_result.get("reads_assigned"),
                    "reads_unassigned": sample_result.get("reads_unassigned"),
                    "pct_assigned": sample_result.get("pct_assigned"),
                    "taxa_with_reads": sample_result.get("taxa_with_reads"),
                    "reads_with_damage": sample_result.get("reads_with_damage"),
                    "mean_damage_score": sample_result.get("mean_damage_score"),
                    **_derived_batch_stats(prep, sample_result.get("screener_unclassified_fraction")),
                })
                stats.complete(lib_id)
                progress.set_status(lib_id, "complete",
                                    completed_at=time.strftime("%Y-%m-%dT%H:%M:%S"),
                                    sqlite=sample_result.get("sqlite_path"),
                                    simulation_strict_failure=sample_result.get("simulation_strict_failure") or None)
                _sample_elapsed = time.time() - _sample_t0
                n_complete += 1
                reads_done = sample_result.get("reads_assigned", 0) or 0
                taxa_done = sample_result.get("taxa_with_reads", 0) or 0
                if verbose:
                    # Phase 1's per-sample block prints raw/trimmed/merged/dedup
                    # counts; the Phase 3 completion line surfaces
                    # reads_unassigned/pct_assigned/mean_damage_score here too
                    # (already computed for batch_stats.tsv) alongside the
                    # "reads assigned / taxa" summary, instead of leaving them
                    # only in the post-hoc TSV.
                    _extra = [f"{reads_done:,} reads assigned", f"{taxa_done:,} taxa"]
                    _unassigned = sample_result.get("reads_unassigned")
                    if _unassigned is not None:
                        _extra.append(f"{int(_unassigned):,} unassigned")
                    _pct = sample_result.get("pct_assigned")
                    if _pct is not None:
                        _extra.append(f"{_pct:.1f}% assigned")
                    _dmg = sample_result.get("mean_damage_score")
                    if _dmg is not None:
                        _extra.append(f"damage={_dmg:.3f}")
                    print(f"  └─ ✓  {lib_id}  "
                          f"[{_fmt_elapsed(_sample_elapsed)}]  "
                          + "  ·  ".join(_extra))
                display.sample_done(lib_id, _sample_elapsed,
                                    reads=reads_done, taxa=taxa_done)
                results.append({"library_id": lib_id, "status": "complete", **sample_result})

            except Exception as exc:
                n_failed += 1
                tb = traceback.format_exc()
                stats.complete(lib_id, failed=True)
                progress.set_status(lib_id, "failed",
                                    error=str(exc),
                                    failed_at=time.strftime("%Y-%m-%dT%H:%M:%S"))
                err_log = sample_outdir / "error.log"
                sample_outdir.mkdir(parents=True, exist_ok=True)
                err_log.write_text(tb, encoding="utf-8")
                if verbose:
                    print(f"  └─ ✗  {lib_id}  FAILED: {exc}", file=sys.stderr)
                display.sample_failed(lib_id)
                if stop_on_error:
                    _rebuild_run_exports(outdir, verbose)
                    display.stop()
                    _finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)
                    raise

            if batch_bookkeeping:
                _write_batch_stats(stats, outdir, stats_json)

    # Each sample wrote its own exports under Analyses/<sample>/; assemble the
    # shared run-wide files once now that every sample has finished.
    _rebuild_run_exports(outdir, verbose)

    # ── Merged-replicate files (.fltmerge) ───────────────────────────────────
    # M9: this block used to run independent of merge_at_end (--no-merge),
    # even though --no-merge's own help text ("Skip merging all SQLite
    # outputs at the end") reads as covering ALL merging -- and this is the
    # MORE expensive half (merge_mafs() + a full run_metagenome_pipeline(
    # from_stage="classify") reclassification pass per replicate group), not
    # just the final .fltcomp comparison-file join below. Gating it on
    # merge_at_end too means --no-merge now genuinely skips both.
    merged_groups = get_merged_groups(samples)
    fltmerge_paths: List[str] = []
    merged_group_errors: Dict[str, str] = {}
    simulation_strict_failures: Dict[str, str] = {}
    if merge_at_end and merged_groups and n_complete > 0:
        from .align import merge_mafs
        results_by_lib = {r["library_id"]: r for r in results if r.get("status") == "complete"}
        merged_reps_dir = outdir / _DIR_MERGED
        merged_reps_dir.mkdir(parents=True, exist_ok=True)

        for group_name, group_samples in merged_groups.items():
            lib_ids_in_group = [s["library_id"] for s in group_samples]
            group_results = [results_by_lib[lid] for lid in lib_ids_in_group if lid in results_by_lib]
            if len(group_results) < 2:
                if verbose:
                    print(f"  !  Skipping merged group '{group_name}': only {len(group_results)} completed sample(s)")
                continue

            maf_paths_for_group = [r["maf_path"] for r in group_results if r.get("maf_path")]
            completed_lib_ids = [r["library_id"] for r in group_results if r.get("maf_path")]
            if len(maf_paths_for_group) < 2:
                continue

            merged_maf = merged_reps_dir / f"{group_name}.last.maf"
            fltmerge_out = outdir / _DIR_LIBRARIES / f"{group_name}{FLTMERGE_EXT}"

            if verbose:
                print()
                print(f"  Merging {len(maf_paths_for_group)} MAFs for group '{group_name}' → {merged_maf.name}")

            try:
                # A missing replicate MAF fails this group's merge outright
                # (FileNotFoundError, reported below) rather than producing a
                # .fltmerge that silently holds fewer replicates than it names.
                merge_mafs(maf_paths_for_group, merged_maf,
                           sample_ids=completed_lib_ids, verbose=verbose)

                # Use shared DB (or first group member's DB) for LCA
                db_prefix = (group_results[0].get("last_db_prefix")
                             or (str(shared_db_prefix) if shared_db_prefix else None))

                # NOTE: no sim_dedup_dropped_path here -- a merged MAF combines reads
                # from multiple libraries, each with its own dedup-dropped file, so
                # there's no single per-library path to attribute. --simulation's
                # true-negative accounting is intentionally skipped for merged output
                # (falls back to counting those reads as unclassified, not wrong data).
                merge_result = run_metagenome_pipeline(
                    query=None,
                    sample_id=group_name,
                    outdir=outdir,
                    from_stage="classify",
                    maf_path=str(merged_maf),
                    nodes_path=nodes_path,
                    names_path=names_path,
                    blast_db_dir=blast_db_dir,
                    last_db_prefix=db_prefix,
                    skip_build_if_exists=True,
                    taxonomy_tsv=taxonomy_tsv,
                    root_taxid=root_taxid,
                    config=config,
                    lca_overrides=lca_overrides,
                    mode=mode,
                    em_iterations=em_iterations,
                    dirichlet_alpha=dirichlet_alpha,
                    damage_weight=damage_weight,
                    no_deconvolve=no_deconvolve,
                    yes=yes,
                    no_supplementary_report=no_supplementary_report,
                    simulation=simulation,
                    sim_nt_index=sim_nt_index,
                    sim_manifest=sim_manifest,
                    sim_min_resolution_fraction=sim_min_resolution_fraction,
                    sim_metadata_file=sim_metadata_file,
                    sim_strict=sim_strict,
                    no_damage_plots=no_damage_plots,
                    damage_plots_top_n=damage_plots_top_n,
                    damage_plots_max_tier=damage_plots_max_tier,
                    max_viewer_reads=max_viewer_reads,
                    no_viewer=no_viewer,
                    sqlite_viewer=sqlite_viewer,
                    verbose=verbose,
                )
                if merge_result.get("simulation_strict_failure"):
                    simulation_strict_failures[group_name] = str(merge_result["simulation_strict_failure"])
                # Rename output .fillet → .fltmerge to distinguish merged type
                fillet_out = Path(merge_result.get("fillet_path", ""))
                if fillet_out.exists() and fillet_out != fltmerge_out:
                    import shutil as _shutil
                    _shutil.move(str(fillet_out), str(fltmerge_out))
                elif not fltmerge_out.exists():
                    # fillet_path already at correct location
                    pass

                # Store merged_from provenance in meta table
                if fltmerge_out.exists():
                    try:
                        import sqlite3 as _sqlite3
                        import json as _json
                        con = _sqlite3.connect(str(fltmerge_out))
                        con.execute("INSERT OR REPLACE INTO meta(key,value) VALUES(?,?)",
                                    ("merged_from", _json.dumps(completed_lib_ids)))
                        con.execute("INSERT OR REPLACE INTO meta(key,value) VALUES(?,?)",
                                    ("file_type", "fltmerge"))
                        con.commit()
                        con.close()
                    except Exception:
                        pass
                    fltmerge_paths.append(str(fltmerge_out))
                    if verbose:
                        print(f"  ✓  {group_name}.fltmerge — {len(completed_lib_ids)} libraries merged")

            except Exception as exc:
                # Reported even when not verbose: a missing replicate must not
                # be mistaken for a successful group merge.
                merged_group_errors[group_name] = str(exc)
                print(f"  !  Merged group '{group_name}' failed: {exc}", file=sys.stderr)
                _discard_failed_group_outputs(outdir, group_name, verbose)

    # ── Batch-level comparison (.fltcomp) ────────────────────────────────────
    # Base filename for both comparison files below: an explicit --comparison-name
    # if given, else the output directory's own name (e.g. outdir=".../Yukon"
    # -> "Yukon.fltcomp") rather than the previous hardcoded, meaningless "batch"
    # -- multiple batch runs no longer all produce an identically-named
    # Batched-Compare/batch.fltcomp that's indistinguishable out of context.
    comp_base = _comparison_base_name(comparison_name, outdir)

    merged_sqlite = None
    if merge_at_end and n_complete > 0:
        sqlite_paths = []
        for s in samples:
            p = outdir / "Libraries" / f"{s['library_id']}{FILLET_EXT}"
            if p.exists():
                sqlite_paths.append(str(p))

        if len(sqlite_paths) >= 2:
            from .viewer_sqlite import merge_viewer_dbs
            merged_sqlite = outdir / _DIR_COMPS / f"{comp_base}{FLTCOMP_EXT}"
            merged_sqlite.parent.mkdir(parents=True, exist_ok=True)
            if verbose:
                print()
                print(f"  Merging {len(sqlite_paths)} databases → {merged_sqlite.name}")
            merge_result = merge_viewer_dbs(sqlite_paths, merged_sqlite)
            # Tag the fltcomp with its type
            try:
                import sqlite3 as _sqlite3
                import json as _json
                con = _sqlite3.connect(str(merged_sqlite))
                con.execute("INSERT OR REPLACE INTO meta(key,value) VALUES(?,?)",
                            ("file_type", "fltcomp"))
                con.execute("INSERT OR REPLACE INTO meta(key,value) VALUES(?,?)",
                            ("comparison_type", "individual"))
                con.commit()
                con.close()
            except Exception:
                pass
            if verbose:
                samples_str = ", ".join(merge_result["samples"][:5])
                if len(merge_result["samples"]) > 5:
                    samples_str += f" + {len(merge_result['samples'])-5} more"
                print(f"  ✓  Comparison: {samples_str}")

        # Also produce a merged-replicates comparison if any .fltmerge were created
        if fltmerge_paths and len(fltmerge_paths) >= 2:
            from .viewer_sqlite import merge_viewer_dbs
            merges_comp = outdir / _DIR_COMPS / f"{comp_base}.merged{FLTCOMP_EXT}"
            merges_comp.parent.mkdir(parents=True, exist_ok=True)
            merge_viewer_dbs(fltmerge_paths, merges_comp)
            try:
                import sqlite3 as _sqlite3
                con = _sqlite3.connect(str(merges_comp))
                con.execute("INSERT OR REPLACE INTO meta(key,value) VALUES(?,?)",
                            ("file_type", "fltcomp"))
                con.execute("INSERT OR REPLACE INTO meta(key,value) VALUES(?,?)",
                            ("comparison_type", "merged_replicates"))
                con.commit()
                con.close()
            except Exception:
                pass
            if verbose:
                print(f"  ✓  Merged-replicates comparison → {merges_comp.name}")

    # ── Final summary ─────────────────────────────────────────────────────────
    display.stop()
    elapsed = time.time() - batch_start
    if verbose:
        w = _tui_width()
        sep = "═" * w
        print()
        print(sep)
        print(f"  Batch complete  ·  {_fmt_elapsed(elapsed)}  ·  {n_complete}/{n_samples} libraries OK"
              + (f"  ·  {n_failed} failed" if n_failed else ""))
        if batch_bookkeeping:
            print(f"  Stats:    {outdir / 'batch_stats.tsv'}")
        if merged_sqlite:
            print(f"  Compare:  {merged_sqlite}")
            print(f"  Open GUI: fillet gui {merged_sqlite}")
        bar = _mini_bar(n_complete, n_samples, width=28)
        # RAM only, not CPU: _cpu_str() needs a warm process-cache across repeated
        # calls to report a meaningful delta (see its docstring) -- a fresh
        # one-shot call here would always read "0%", which is as misleading as
        # the system-wide-average bug that _cpu_str was built to fix in the
        # live footer. Not worth threading a cache through for a single print.
        ram = _ram_str()
        print(f"  {bar}  {ram}" if ram else f"  {bar}")
        print(sep)
        print()
        stats.print_summary()
        run_log_path = outdir / "batch_run_log.txt"
        if batch_bookkeeping:
            stats.write_run_log(run_log_path)
            print(f"\n  Run log: {run_log_path}")

        # ── End-of-run summary with output files and top taxa ─────────────────
        print_batch_summary(
            outdir=outdir,
            samples=samples,
            elapsed_sec=time.time() - batch_start,
            n_ok=n_complete,
            n_failed=n_failed,
            run_log_path=run_log_path if batch_bookkeeping else None,
            batch_stats_path=(outdir / "batch_stats.tsv") if batch_bookkeeping else None,
            merged_sqlite=merged_sqlite,
            config_path=config,
        )

    # --simulation-strict failures at scoring time (unresolved ground truth): the
    # affected samples' outputs and .fillet files were still written and every
    # other sample ran; the run as a whole is reported as failed (cmd_batch /
    # cmd_metagenome exit 1). Same visibility treatment as failed merges.
    for _r in results:
        if _r.get("simulation_strict_failure"):
            simulation_strict_failures.setdefault(
                str(_r.get("library_id")), str(_r["simulation_strict_failure"]))
    # Libraries skipped on resume keep the failure recorded in the run state, so the exit code does not turn to 0 on a rerun.
    _resumed_only = {k: v for k, v in resumed_strict_failures.items() if k not in simulation_strict_failures}
    for _lib, _err in _resumed_only.items():
        simulation_strict_failures[_lib] = _err
    if simulation_strict_failures:
        _ss_lines = [f"--simulation-strict: ground truth NOT fully resolved for "
                     f"{len(simulation_strict_failures)} sample(s) (outputs were still written):"]
        _ss_lines += [f"  {g}: {err}" for g, err in sorted(simulation_strict_failures.items())]
        if _resumed_only:
            _ss_lines.append(f"  ({len(_resumed_only)} of them recorded by an earlier run and skipped on resume; fix the truth and "
                             f"re-score them by running without resume, or by removing their entry from batch_progress.json)")
        print()
        for _line in _ss_lines:
            print(f"  !  {_line}")
        print()
        if batch_bookkeeping:
            try:
                with open(outdir / "batch_run_log.txt", "a", encoding="utf-8") as _rl:
                    _rl.write("\n" + "\n".join(_ss_lines) + "\n")
            except OSError:
                pass

    # Failed replicate-group merges: on stdout (which --log-file tees) whether
    # or not verbose, and in batch_run_log.txt, so they cannot be missed
    # among the mid-run stderr output.
    if merged_group_errors:
        lines = [f"Merged-replicate groups FAILED ({len(merged_group_errors)}):"]
        lines += [f"  {g}: {err}" for g, err in sorted(merged_group_errors.items())]
        print()
        for line in lines:
            print(f"  !  {line}")
        print()
        if batch_bookkeeping:
            try:
                with open(outdir / "batch_run_log.txt", "a", encoding="utf-8") as _rl:
                    _rl.write("\n" + "\n".join(lines) + "\n")
            except OSError:
                pass

    # ── Restore stdout / close log file ──────────────────────────────────────
    if _log_fh is not None:
        try:
            sys.stdout = _orig_stdout
            _log_fh.close()
        except Exception:
            pass

    _bench_paths = _finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)

    return {
        "n_samples": n_samples,
        "n_complete": n_complete,
        "n_failed": n_failed,
        "simulation_strict_failures": simulation_strict_failures,
        "merged_sqlite": str(merged_sqlite) if merged_sqlite else None,
        "merged_group_errors": merged_group_errors,
        "stats_tsv": str(outdir / "batch_stats.tsv"),
        "outdir": str(outdir),
        "benchmark_csv": _bench_paths["benchmark_csv"],
        "benchmark_summary_csv": _bench_paths["benchmark_summary_csv"],
        "benchmark_context_json": _bench_paths["benchmark_context_json"],
    }


def _comparison_base_name(comparison_name: Optional[str], outdir: str | Path) -> str:
    """Base filename (no extension) for a batch's Libraries/Batched-Compare/
    .fltcomp file(s): an explicit *comparison_name* if given, else the output
    directory's own name -- e.g. outdir=".../Yukon" -> "Yukon", instead of the
    previous hardcoded, meaningless "batch" that every batch run produced
    identically regardless of project. Sanitized to a safe filename fragment
    (falls back to "batch" if nothing usable survives sanitization, e.g. an
    outdir with no name component or a comparison_name of only punctuation)."""
    base = comparison_name or Path(outdir).name or "batch"
    base = _re.sub(r"[^A-Za-z0-9._-]+", "_", base).strip("_")
    return base or "batch"


def run_batch_pipeline(
    *,
    metadata_path: str | Path,
    outdir: str | Path,
    # Screening
    kraken_db: Optional[str | Path] = None,
    screener: str = "auto",
    min_kraken_reads: int = 5,
    min_kraken_unique_kmers: int = 50,
    max_kraken_dup_rate: Optional[float] = None,
    # DB build
    nodes_path: str | Path,
    blast_db_dir: Optional[str | Path] = None,
    last_db_prefix_base: Optional[str | Path] = None,
    skip_build_if_exists: bool = True,
    skip_db_healthcheck: bool = False,
    custom_ref_fastas: Optional[List[str | Path]] = None,
    use_shared_db: bool = True,
    release_kraken_cache: bool = True,
    prewarm_last_db: str = "off",
    max_seed_rank: str = "family",
    max_seqs_per_taxon: Optional[int] = None,
    min_ref_length: int = 300,
    anchor_pull: bool = False,
    anchor_pull_max_per_seed: int = 8,
    anchor_pull_max_descendants: int = 100_000,
    chunked_db: bool = True,
    chunked_db_rank: Optional[str] = None,
    parallel_chunks: int = 1,
    chunk_timeout_sec: int = 1800,
    keep_chunk_mafs: bool = True,
    ref_scope: str = "all",
    curate_refs: bool = True,
    max_ref_n_fraction: float = 0.5,
    dedup_similarity: float = 0.9,
    nt_index_path: Optional[str | Path] = None,
    custom_ref_taxid_map: Optional[str | Path] = None,
    # Alignment
    last_train_file: Optional[str | Path] = None,
    last_min_score: Optional[int] = None,
    last_m: Optional[int] = None,
    last_whole_read: bool = True,
    evalue: str = "1e-5",
    max_target_seqs: int = 2000,
    chunk_size: int = 50000,
    threads: int = 16,
    last_threads: Optional[int] = None,
    max_hsps: int = 1,
    # Classify
    taxonomy_tsv: Optional[str] = None,
    names_path: Optional[str] = None,
    root_taxid: str = "1",
    sample_sheet: Optional[str] = None,
    regional_taxa: Optional[str] = None,
    per_sample_plausibility: bool = True,
    eco_cache_dir: Optional[str] = None,
    never_implausible: bool = True,
    never_implausible_path: Optional[str] = None,
    evidence_settings: Optional[Dict[str, Any]] = None,
    config: Optional[str] = None,
    ref_mode: str = "full",
    organelle_cap_override: Optional[int] = None,
    organelle_diversity_n_override: Optional[int] = None,
    barcode_per_locus_cap_override: Optional[int] = None,
    refking_locus_fix: bool = False,
    refking_locus_cap: Optional[int] = None,
    mode: str = "auto",
    em_iterations: int = 1,
    dirichlet_alpha: float = 0.0,
    damage_weight: float = 0.0,
    no_deconvolve: bool = False,
    no_supplementary_report: bool = False,
    simulation: bool = False,
    sim_nt_index: Optional[str] = None,
    sim_manifest: Optional[str] = None,
    sim_min_resolution_fraction: float = 0.5,
    sim_metadata_file: Optional[str] = None,
    sim_strict: bool = False,
    no_damage_plots: bool = False,
    damage_plots_top_n: int = 20,
    damage_plots_max_tier: int = 3,
    max_viewer_reads: int = 5000,
    no_viewer: bool = False,
    sqlite_viewer: bool = True,
    # Preprocessing defaults (overridden per-sample by platform)
    min_length: int = 24,
    dedup: bool = True,
    adapter_check: bool = True,
    track_dropped_reads: bool = False,
    read_ledger: str = "off",
    read_ledger_format: str = "csv.gz",
    read_ledger_in_db: bool = False,
    preprocess_tool: str = "auto",
    # Mini-DB deconvolution (post-classification, ambiguous-clade re-analysis)
    use_mini_db: bool = False,
    max_clade_seqs_per_taxon: int = 5000,
    max_clade_db_mb: float = 50.0,
    mini_db_timeout_min: float = 30.0,
    max_parallel_mini_dbs: int = 1,
    # Batch control
    resume: bool = True,
    # Standalone single-sample callers (e.g. fillet metagenome) don't want
    # batch_progress.json/batch_stats.* cluttering their output dir -- set
    # False to skip writing them (real multi-sample batches keep True).
    batch_bookkeeping: bool = True,
    merge_at_end: bool = True,
    pool_blanks: bool = True,
    # Base name for the batch-level comparison file(s) in Libraries/Batched-Compare/
    # (default: None, which falls back to outdir's own directory name -- e.g. an
    # outdir of ".../Yukon" writes "Batched-Compare/Yukon.fltcomp" instead of the
    # generic "Batched-Compare/batch.fltcomp"). Sanitized to a safe filename fragment.
    comparison_name: Optional[str] = None,
    verbose: bool = True,
    stop_on_error: bool = False,
    # Auto-confirm the interactive chunk-rank-options menu (and any other
    # yes/no prompts inside run_metagenome_pipeline) instead of blocking on
    # stdin -- needed for standalone `fillet metagenome --yes` parity.
    yes: bool = False,
    # Age/site-resolved fossil support
    fossil_table: Optional[str] = None,
    # UniqWeight
    uniqueness_index: Optional[str | Path] = None,
    no_uniweight: bool = False,
    # Log file
    log_file: Optional[str | Path] = None,
    # Quick RELIC-LCA overrides (min_composite_authenticity, stacking/SES filters, etc.)
    lca_overrides: Optional[Dict[str, Any]] = None,
    # Benchmark Mode (opt-in; see fillet.benchmarking.ResourceTracker)
    benchmark: bool = False,
    benchmark_output: Optional[str | Path] = None,
) -> Dict[str, Any]:
    """Thin wrapper around run_pipeline(): loads *metadata_path* into an
    in-memory samples list, then delegates everything else. See
    run_pipeline() for the full parameter documentation -- every parameter
    here is forwarded through unchanged.
    """
    metadata_path = Path(metadata_path)
    samples = load_batch_metadata(metadata_path)
    return run_pipeline(
        samples,
        metadata_path=metadata_path,
        outdir=outdir,
        kraken_db=kraken_db,
        screener=screener,
        min_kraken_reads=min_kraken_reads,
        min_kraken_unique_kmers=min_kraken_unique_kmers,
        max_kraken_dup_rate=max_kraken_dup_rate,
        nodes_path=nodes_path,
        blast_db_dir=blast_db_dir,
        last_db_prefix_base=last_db_prefix_base,
        skip_build_if_exists=skip_build_if_exists,
        skip_db_healthcheck=skip_db_healthcheck,
        custom_ref_fastas=custom_ref_fastas,
        use_shared_db=use_shared_db,
        release_kraken_cache=release_kraken_cache,
        prewarm_last_db=prewarm_last_db,
        max_seed_rank=max_seed_rank,
        max_seqs_per_taxon=max_seqs_per_taxon,
        min_ref_length=min_ref_length,
        anchor_pull=anchor_pull,
        anchor_pull_max_per_seed=anchor_pull_max_per_seed,
        anchor_pull_max_descendants=anchor_pull_max_descendants,
        chunked_db=chunked_db,
        chunked_db_rank=chunked_db_rank,
        parallel_chunks=parallel_chunks,
        chunk_timeout_sec=chunk_timeout_sec,
        keep_chunk_mafs=keep_chunk_mafs,
        ref_scope=ref_scope,
        curate_refs=curate_refs,
        max_ref_n_fraction=max_ref_n_fraction,
        dedup_similarity=dedup_similarity,
        nt_index_path=nt_index_path,
        custom_ref_taxid_map=custom_ref_taxid_map,
        last_train_file=last_train_file,
        last_min_score=last_min_score,
        last_m=last_m,
        last_whole_read=last_whole_read,
        evalue=evalue,
        max_target_seqs=max_target_seqs,
        chunk_size=chunk_size,
        threads=threads,
        last_threads=last_threads,
        max_hsps=max_hsps,
        taxonomy_tsv=taxonomy_tsv,
        names_path=names_path,
        root_taxid=root_taxid,
        sample_sheet=sample_sheet,
        regional_taxa=regional_taxa,
        per_sample_plausibility=per_sample_plausibility,
        eco_cache_dir=eco_cache_dir,
        never_implausible=never_implausible,
        never_implausible_path=never_implausible_path,
        evidence_settings=evidence_settings,
        config=config,
        ref_mode=ref_mode,
        organelle_cap_override=organelle_cap_override,
        organelle_diversity_n_override=organelle_diversity_n_override,
        barcode_per_locus_cap_override=barcode_per_locus_cap_override,
        refking_locus_fix=refking_locus_fix,
        refking_locus_cap=refking_locus_cap,
        mode=mode,
        em_iterations=em_iterations,
        dirichlet_alpha=dirichlet_alpha,
        damage_weight=damage_weight,
        no_deconvolve=no_deconvolve,
        no_supplementary_report=no_supplementary_report,
        simulation=simulation,
        sim_nt_index=sim_nt_index,
        sim_manifest=sim_manifest,
        sim_min_resolution_fraction=sim_min_resolution_fraction,
        sim_metadata_file=sim_metadata_file,
        sim_strict=sim_strict,
        no_damage_plots=no_damage_plots,
        damage_plots_top_n=damage_plots_top_n,
        damage_plots_max_tier=damage_plots_max_tier,
        max_viewer_reads=max_viewer_reads,
        no_viewer=no_viewer,
        sqlite_viewer=sqlite_viewer,
        min_length=min_length,
        dedup=dedup,
        adapter_check=adapter_check,
        track_dropped_reads=track_dropped_reads,
        read_ledger=read_ledger,
        read_ledger_format=read_ledger_format,
        read_ledger_in_db=read_ledger_in_db,
        preprocess_tool=preprocess_tool,
        use_mini_db=use_mini_db,
        max_clade_seqs_per_taxon=max_clade_seqs_per_taxon,
        max_clade_db_mb=max_clade_db_mb,
        mini_db_timeout_min=mini_db_timeout_min,
        max_parallel_mini_dbs=max_parallel_mini_dbs,
        resume=resume,
        batch_bookkeeping=batch_bookkeeping,
        merge_at_end=merge_at_end,
        pool_blanks=pool_blanks,
        comparison_name=comparison_name,
        verbose=verbose,
        stop_on_error=stop_on_error,
        yes=yes,
        fossil_table=fossil_table,
        uniqueness_index=uniqueness_index,
        no_uniweight=no_uniweight,
        log_file=log_file,
        lca_overrides=lca_overrides,
        benchmark=benchmark,
        benchmark_output=benchmark_output,
    )


def _write_batch_stats(stats: BatchStats, outdir: Path, json_path: Path) -> None:
    stats.write_tsv(outdir / "batch_stats.tsv")
    stats.write_json(json_path)
    try:
        stats.write_excel(outdir / "batch_stats.xlsx")
    except Exception:
        pass
