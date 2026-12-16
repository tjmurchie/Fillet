"""Fillet metagenomics pipeline: screen → build subset DB → align (LAST) → classify.

Typical usage::

    from fillet.metagenome import run_metagenome_pipeline

    run_metagenome_pipeline(
        query="reads.fasta",
        sample_id="NHB-7",
        outdir="/results/NHB-7",
        kraken_db="/data/krakenuniq_db",
        nodes_path="/data/taxonomy/nodes.dmp",
        names_path="/data/taxonomy/names.dmp",
        blast_db_dir="/data/NCBI_NT/2026-03-31",
        last_train_file="/data/LAST/nt_adna.train",
        custom_ref_fasta="/data/flyguide/local_taxa.fasta",  # optional
        threads=32,
    )

Why single-volume LAST is fast
-------------------------------
The full NT LAST database spans 106 volumes (≈110 GB each, ≈11.6 TB total).
lastal searches each volume in sequence even with -P32, so the NFS I/O of loading
11 TB of suffix arrays dominates runtime — not the alignment itself.

A subset DB extracted for KrakenUniq-identified taxa is a single volume that fits in
RAM, so lastal -P{threads} genuinely parallelises across all query chunks within
that one volume. In practice this gives ~30× speedup over the full NT DB on the same
hardware.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sqlite3
import sys
import time
from contextlib import nullcontext
from dataclasses import dataclass, field, fields, replace
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Set

from .align import (count_fasta_records, run_chunked_alignment, merge_mafs, merge_query_fastas,
                    last_alignment_mode_label)
from .builddb import expand_taxids, filter_seeds_by_rank, extract_sequences_tier_sorted, build_last_db
from .progress import PipelineDisplay, BatchSamplesDisplay, hms
from .batch_display import LiveBatchDisplay


FILLET_EXT = ".fillet"       # single-sample viewer database
FLTCOMP_EXT = ".fltcomp"    # cross-sample comparison database
FLTMERGE_EXT = ".fltmerge"  # merged-replicate database


def _auto_discover_uniweight_index(
    blast_db_dir: Optional[str | Path] = None,
    last_db_prefix: Optional[str | Path] = None,
) -> Optional[Path]:
    """Return a pre-built UniqWeight SQLite index if one is discoverable, else None.

    Only returns a path when the file is a valid SQLite UniqWeight database
    (magic bytes b"SQLite").  The NT accession TSV index
    (nt_accession_index.tsv.gz) is intentionally excluded — that file is used
    for sequence extraction and is NOT a UniqWeight index.

    Search order:
    1. FILLET_UNIQWEIGHT_INDEX environment variable
    2. <last_db_prefix>.uniqueness.db  (where the batch/pipeline build writes it)
    3. <blast_db_dir>/*.uniqueness.db
    4. <blast_db_dir parent>/*.uniqueness.db
    """
    def _is_sqlite_uniweight(path: Path) -> bool:
        try:
            with open(path, "rb") as fh:
                return fh.read(6) == b"SQLite"
        except OSError:
            return False

    env = os.environ.get("FILLET_UNIQWEIGHT_INDEX")
    if env:
        p = Path(env)
        if p.exists() and _is_sqlite_uniweight(p):
            return p

    # The batch shared-DB build and the per-sample pipeline both write the index
    # to <last_db_prefix>.uniqueness.db — check that first (blast_db_dir is often
    # None in batch runs, so this is the only reliable location there).
    if last_db_prefix:
        cand = Path(str(last_db_prefix) + ".uniqueness.db")
        if cand.exists() and _is_sqlite_uniweight(cand):
            return cand

    if blast_db_dir:
        for search_dir in (Path(blast_db_dir), Path(blast_db_dir).parent):
            for candidate in sorted(search_dir.glob("*.uniqueness.db")):
                if _is_sqlite_uniweight(candidate):
                    return candidate
    return None


# Keep the old name as an alias so existing call-sites in metagenome.py work.
# The NT accession tsv.gz is NOT a UniqWeight index — do not return it here.
_auto_discover_nt_index = _auto_discover_uniweight_index


def _auto_discover_barcode_index(
    blast_db_dir: Optional[str | Path] = None,
    last_db_prefix: Optional[str | Path] = None,
) -> Optional[Path]:
    """Return a pre-built barcode index TSV if one is discoverable, else None.

    ``build_barcode_index()`` (builddb.py) writes the TSV alongside the LAST DB
    prefix (e.g. ``<last_db_prefix>.barcode_index.tsv``), not in the NT BLAST
    DB directory — so ``last_db_prefix``'s directory must be searched too.
    """
    if last_db_prefix:
        candidate = Path(str(last_db_prefix) + ".barcode_index.tsv")
        if candidate.exists():
            return candidate
    if blast_db_dir:
        for search_dir in (Path(blast_db_dir), Path(blast_db_dir).parent):
            for candidate in sorted(search_dir.glob("*.barcode_index.tsv")):
                if candidate.exists():
                    return candidate
    return None


def _auto_discover_gene_loci_index(
    blast_db_dir: Optional[str | Path] = None,
    last_db_prefix: Optional[str | Path] = None,
) -> Optional[Path]:
    """Return a pre-built gene-loci TSV if one is discoverable, else None.

    ``write_gene_loci_from_db()`` (builddb.py) writes the TSV alongside the LAST
    DB prefix (e.g. ``<last_db_prefix>.gene_loci.tsv``), not in the NT BLAST DB
    directory — mirrors ``_auto_discover_barcode_index``'s search order exactly.
    """
    if last_db_prefix:
        candidate = Path(str(last_db_prefix) + ".gene_loci.tsv")
        if candidate.exists():
            return candidate
    if blast_db_dir:
        for search_dir in (Path(blast_db_dir), Path(blast_db_dir).parent):
            for candidate in sorted(search_dir.glob("*.gene_loci.tsv")):
                if candidate.exists():
                    return candidate
    return None


def _auto_discover_organelle_ref_index(
    blast_db_dir: Optional[str | Path] = None,
    last_db_prefix: Optional[str | Path] = None,
) -> Optional[Path]:
    """Return a pre-built organelle-ref TSV if one is discoverable, else None.

    ``write_organelle_ref_index()`` (builddb.py) writes the TSV alongside the
    LAST DB prefix (e.g. ``<last_db_prefix>.organelle_refs.tsv``) — mirrors
    ``_auto_discover_barcode_index``'s search order exactly.
    """
    if last_db_prefix:
        candidate = Path(str(last_db_prefix) + ".organelle_refs.tsv")
        if candidate.exists():
            return candidate
    if blast_db_dir:
        for search_dir in (Path(blast_db_dir), Path(blast_db_dir).parent):
            for candidate in sorted(search_dir.glob("*.organelle_refs.tsv")):
                if candidate.exists():
                    return candidate
    return None

# Standard sub-directory names under a batch/sample outdir
_DIR_LIBRARIES  = "Libraries"
_DIR_RUNDATA    = "RunData"
_DIR_ANALYSES   = "Analyses"
_DIR_METADATA   = "Metadata"
# Both nested under Libraries/ -- they're library-family artifacts (combined-library
# merges, pre-LCA replicate merges), not independent top-level concerns.
_DIR_COMPS      = "Libraries/Batched-Compare"   # .fltcomp combined-library merges (was top-level "Comparisons")
_DIR_MERGED     = "Libraries/Merged-Replicates"  # pre-LCA replicate-merge working files
# Benchmark CSV/dashboard + simulation/TAS cross-classifier comparison output --
# distinct from Batched-Compare/, which holds .fltcomp combined-library merges.
_DIR_BENCHMARKS = "Benchmarks"


class _SampleDirs:
    """Derived paths for v0.9 output directory structure.

    All intermediate files (preprocessing, screening, alignment) live under
    RunData/<sample_id>/ so they do not clutter the top-level outdir and can
    be archived or deleted without affecting the self-contained .fillet file.
    """
    __slots__ = (
        "run_dir", "lib_dir", "analyses_dir", "metadata_dir",
        "logs_dir", "prep_dir", "screen_dir", "align_dir",
        "fillet_path", "prep_log", "screen_log", "build_log",
        "maf_path", "align_work", "last_db_prefix",
    )

    def __init__(self, outdir: Path, sample_id: str) -> None:
        self.run_dir      = outdir / _DIR_RUNDATA / sample_id
        self.lib_dir      = outdir / _DIR_LIBRARIES
        self.analyses_dir = outdir / _DIR_ANALYSES
        self.metadata_dir = outdir / _DIR_METADATA
        self.logs_dir     = self.run_dir / "logs"
        self.prep_dir     = self.run_dir / "preprocessing"
        self.screen_dir   = self.run_dir / "screening"
        self.align_dir    = self.run_dir / "alignment"
        self.fillet_path  = self.lib_dir / f"{sample_id}{FILLET_EXT}"
        self.prep_log     = self.logs_dir / "preprocessing.log"
        self.screen_log   = self.logs_dir / "screening.log"
        self.build_log    = self.logs_dir / "builddb.log"
        self.maf_path     = self.align_dir / f"{sample_id}.last.maf"
        self.align_work   = self.align_dir / f"{sample_id}.align_work"
        self.last_db_prefix = self.align_dir / "subset_last_db" / sample_id

    def makedirs(self) -> None:
        for d in (
            self.run_dir, self.lib_dir, self.analyses_dir, self.metadata_dir,
            self.logs_dir, self.prep_dir, self.screen_dir, self.align_dir,
            self.last_db_prefix.parent,
        ):
            d.mkdir(parents=True, exist_ok=True)


def _move_fillet_with_sidecars(src: Path, dst: Path) -> None:
    """Move a ``.fillet`` file to ``dst`` together with its ``<file>.guicache`` sidecar (and SQLite journal files).

    The GUI looks for the sidecar only next to the ``.fillet`` file, so the two must always travel together.
    """
    src = Path(src)
    dst = Path(dst)
    src.rename(dst)
    for suffix in (".guicache", ".guicache-wal", ".guicache-shm", ".guicache-journal"):
        side = Path(str(src) + suffix)
        if side.exists():
            target = Path(str(dst) + suffix)
            if not target.exists():
                side.rename(target)


def _setup_batch_dirs(outdir: Path) -> None:
    """Pre-create the top-level v0.9 batch directory structure."""
    for d in (
        outdir / _DIR_LIBRARIES,
        outdir / _DIR_RUNDATA,
        outdir / _DIR_ANALYSES,
        outdir / _DIR_METADATA,
        outdir / _DIR_COMPS,
        outdir / _DIR_MERGED,
        outdir / _DIR_BENCHMARKS,
    ):
        d.mkdir(parents=True, exist_ok=True)


def write_output_readme(outdir: str | Path) -> Path:
    """Write a plain-text index of a batch/metagenome run's output layout.

    Introspects which of the standard Libraries/(Batched-Compare/,
    Merged-Replicates/)/RunData/Analyses/Metadata/Benchmarks directories --
    plus the batch-root summary files (batch_progress.json/batch_stats.tsv/
    pipeline_runtime.json) -- are actually present under *outdir* and writes
    a short README.txt describing what's where. A single `fillet metagenome`
    run only ever populates a subset of these (no Batched-Compare/, no
    batch_progress.json, ...), so this only lists sections that actually
    exist rather than the full v0.9 convention regardless of what this
    particular run produced.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    lines: List[str] = [f"Fillet output layout for: {outdir}", ""]

    lib_dir = outdir / _DIR_LIBRARIES
    if lib_dir.is_dir() and any(lib_dir.iterdir()):
        lines.append(f"{_DIR_LIBRARIES}/")
        lines.append("    Self-contained per-library SQLite viewer databases (.fillet),")
        lines.append("    plus any merged-replicate pre-LCA databases (.fltmerge).")
        for p in sorted(lib_dir.glob("*" + FILLET_EXT)) + sorted(lib_dir.glob("*" + FLTMERGE_EXT)):
            lines.append(f"        {p}")
        comps_dir = outdir / _DIR_COMPS
        if comps_dir.is_dir() and any(comps_dir.iterdir()):
            lines.append(f"    {_DIR_COMPS}/")
            lines.append("        Multi-sample comparison database(s) (.fltcomp).")
            for p in sorted(comps_dir.glob("*" + FLTCOMP_EXT)):
                lines.append(f"            {p}")
        merged_dir = outdir / _DIR_MERGED
        if merged_dir.is_dir() and any(merged_dir.iterdir()):
            lines.append(f"    {_DIR_MERGED}/")
            lines.append("        Merged-replicate working files (pre-LCA MAF merges).")
        lines.append("")

    run_dir = outdir / _DIR_RUNDATA
    if run_dir.is_dir() and any(run_dir.iterdir()):
        lines.append(f"{_DIR_RUNDATA}/")
        lines.append("    Per-sample intermediate working files (screening, alignment,")
        lines.append("    subset DB) -- safe to delete/archive once the .fillet is built.")
        for p in sorted(d for d in run_dir.iterdir() if d.is_dir()):
            lines.append(f"        {p}/")
        lines.append("")

    analyses_dir = outdir / _DIR_ANALYSES
    if analyses_dir.is_dir() and any(analyses_dir.iterdir()):
        lines.append(f"{_DIR_ANALYSES}/")
        lines.append("    Per-sample outputs: read_assignments/taxon_summary/")
        lines.append("    filter_removals/plausibility_audit TSVs, the viewer html/json,")
        lines.append("    damage/FLD plots, the supplementary report, and")
        lines.append("    simulation/deconvolution TSVs.")
        for p in sorted(d for d in analyses_dir.iterdir() if d.is_dir()):
            lines.append(f"        {p}/")
        lines.append("")

    bench_dir = outdir / _DIR_BENCHMARKS
    if bench_dir.is_dir() and any(bench_dir.iterdir()):
        lines.append(f"{_DIR_BENCHMARKS}/")
        lines.append("    Benchmark CSV/summary/context + the run-at-a-glance dashboard")
        lines.append("    plot (--benchmark), and any simulation/TAS cross-classifier")
        lines.append(f"    comparison output. Distinct from {_DIR_COMPS}/, which holds")
        lines.append("    combined-library merge databases, not comparison analyses.")
        lines.append("")

    metadata_dir = outdir / _DIR_METADATA
    if metadata_dir.is_dir() and any(metadata_dir.iterdir()):
        lines.append(f"{_DIR_METADATA}/")
        lines.append("    Batch metadata spreadsheets and plausibility support tables.")
        lines.append("")

    batch_root_files = [
        ("batch_progress.json", "Per-library run status (see 'fillet batch-status')."),
        ("batch_stats.tsv", "Per-library summary spreadsheet."),
        ("pipeline_runtime.json", "Machine-readable stage timing and read counts."),
    ]
    present_root = [(name, desc) for name, desc in batch_root_files if (outdir / name).exists()]
    if present_root:
        lines.append("Batch-root summary files:")
        for name, desc in present_root:
            lines.append(f"    {outdir / name}  -- {desc}")
        lines.append("")

    readme_path = outdir / "README.txt"
    readme_path.write_text("\n".join(lines).rstrip("\n") + "\n", encoding="utf-8")
    return readme_path


def _find_existing(new_path: Path, *legacy_paths: Path) -> Path:
    """Return new_path if it exists, else the first legacy path that exists, else new_path."""
    if new_path.exists():
        return new_path
    for lp in legacy_paths:
        if lp.exists():
            return lp
    return new_path


def _load_taxids_from_file(path: str | Path) -> Set[str]:
    taxids: Set[str] = set()
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            t = line.strip()
            if t and not t.startswith("#"):
                taxids.add(t)
    return taxids


def _file_sha256(path: Optional[str | Path]) -> str:
    """Hex SHA-256 of *path*'s content, or "" if it is unset or unreadable."""
    if not path:
        return ""
    try:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for block in iter(lambda: fh.read(1 << 20), b""):
                h.update(block)
        return h.hexdigest()
    except OSError:
        return ""


def _db_exists(prefix: Path) -> bool:
    return (
        (prefix.with_suffix(".suf")).exists()
        or bool(list(prefix.parent.glob(prefix.name + "*.suf")))
        or (prefix.parent / "chunk_plan.json").exists()
    )


def _open_fasta(path: str | Path):
    p = str(path)
    if p.endswith(".gz"):
        import gzip
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, "r", encoding="utf-8", errors="replace")


def _append_fasta(src: str | Path, dst: str | Path) -> int:
    """Append sequences from src FASTA to dst (already open for appending). Returns record count."""
    n = 0
    with open(dst, "a", encoding="utf-8") as out:
        with _open_fasta(src) as fh:
            for line in fh:
                out.write(line)
                if line.startswith(">"):
                    n += 1
    return n


def print_preprocess_stats(prep_stats: Dict[str, Any], sample_id: str) -> None:
    """Print the per-sample preprocessing read-funnel (Input/Adapter-trimmed/Merged/
    Dedup counts). Shared by the fresh-run path (run_screening_phase, right after
    preprocessing finishes) and batch.py's resume path (reprinted for an
    already-screened sample from its cached stats), so both show identical detail.
    """
    s = prep_stats
    _p = f"  [{sample_id}]   "
    _n = lambda v: f"{v:,}" if isinstance(v, int) else str(v)
    raw = s.get("raw_reads")
    if isinstance(raw, int):
        print(f"{_p}Input reads:         {_n(raw)}  (R1+R2 for paired-end)", flush=True)
    if isinstance(s.get("adapter_trimmed_reads"), int):
        print(f"{_p}Adapter-trimmed:     {_n(s['adapter_trimmed_reads'])}", flush=True)
    if isinstance(s.get("merged_reads"), int):
        um = s.get("unmerged_reads", 0)
        _um = f"  (+ {_n(um)} unmerged mates kept (2 per pair))" if um else ""
        print(f"{_p}Merged (PE overlap): {_n(s['merged_reads'])}{_um}", flush=True)
    after_trim = s.get("after_trim")
    after_ac = s.get("after_adapter_check")
    if isinstance(after_trim, int) and isinstance(after_ac, int) and after_ac != after_trim:
        print(f"{_p}Adapter-remnant chk: {_n(after_ac)}  (dropped {_n(after_trim - after_ac)})", flush=True)
    after = s.get("after_dedup", "?")
    dropped = s.get("dedup_dropped", 0)
    _dd = f"  (dropped {_n(dropped)} duplicates)" if dropped else ""
    print(f"{_p}After dedup:         {_n(after)}{_dd}", flush=True)


def reconstruct_preprocess_stats_from_disk(prep_dir: str | Path, lib_id: str) -> Dict[str, Any]:
    """Best-effort reconstruction of preprocess_stats from files left on disk by a
    prior run, for samples that finished screening BEFORE BatchProgress started
    caching this dict -- so a batch_progress.json populated by an earlier run
    can still show real detail on resume instead of nothing.

    Recovers raw_reads from the fastp JSON report, and after_trim/
    after_adapter_check/after_dedup/dedup_dropped by counting FASTA records in the
    intermediate files preprocess_reads() leaves on disk. Cannot recover the
    merged/unmerged PE-overlap breakdown -- the intermediate FASTQ files it comes
    from are deleted once trimmed.fasta is built (see preprocess_reads(),
    unm.unlink()). print_preprocess_stats() already skips any field that's
    missing, so this is a partial-but-still-useful recovery, not a wrong answer.
    """
    prep_dir = Path(prep_dir)
    stats: Dict[str, Any] = {}
    fastp_json = prep_dir / f"{lib_id}.fastp.json"
    if fastp_json.exists():
        from .preprocessing import _parse_fastp_stats
        fastp_stats = _parse_fastp_stats(fastp_json)
        if "raw_reads" in fastp_stats:
            stats["raw_reads"] = fastp_stats["raw_reads"]
    trimmed = prep_dir / f"{lib_id}.trimmed.fasta"
    if trimmed.exists():
        stats["after_trim"] = count_fasta_records(trimmed)
    checked = prep_dir / f"{lib_id}.adapter-checked.fasta"
    if checked.exists():
        stats["after_adapter_check"] = count_fasta_records(checked)
    dedup_fasta_path = prep_dir / f"{lib_id}.dedup.fasta"
    if dedup_fasta_path.exists():
        n_dedup = count_fasta_records(dedup_fasta_path)
        stats["after_dedup"] = n_dedup
        n_before_dedup = stats.get("after_adapter_check", stats.get("after_trim"))
        n_trim = stats.get("after_trim")
        if (isinstance(n_trim, int) and n_trim > n_dedup
                and (not isinstance(n_before_dedup, int) or n_before_dedup <= n_dedup)):
            # adapter-checked.fasta is missing or STALE (v1-era runs regenerated
            # it after dedup, so it equals dedup.fasta and would attribute every
            # dedup drop to the adapter check): recover the adapter-vs-dedup
            # split from the sequences instead.
            try:
                from .read_ledger import reconstruct_preprocess_drops
                _rep: Dict[str, Any] = {}
                for _ in reconstruct_preprocess_drops(prep_dir, lib_id, report=_rep):
                    pass
                stats["after_adapter_check"] = n_trim - _rep.get("n_adapter", 0)
                stats["dedup_dropped"] = _rep.get("n_dedup", 0)
                return stats
            except Exception:
                pass
        if isinstance(n_before_dedup, int):
            stats["dedup_dropped"] = n_before_dedup - n_dedup
    return stats


def run_screening_phase(
    *,
    fastq_r1: Optional[str | Path] = None,
    fastq_r2: Optional[str | Path] = None,
    bam: Optional[str | Path] = None,
    preprocess_tool: str = "auto",
    min_length: int = 24,
    dedup: bool = True,
    adapter_check: bool = True,
    poly_g_trim: bool = False,
    # ── Per-sample dataset-onramps skip flags (injected by batch from
    # load_batch_metadata()'s skip_adapter_trim/skip_merge/skip_dedup columns)
    # -- see feature_dataset_onramps_plan_2026-09-17.md. Each defaults False,
    # matching preprocess_reads()'s own bool-typed parameters (zero behavior
    # change for every existing sample without these columns).
    skip_adapter_trim: bool = False,
    skip_merge: bool = False,
    skip_dedup: bool = False,
    query: Optional[str | Path] = None,
    sample_id: str,
    outdir: str | Path,
    kraken_db: Optional[str | Path] = None,
    screener: str = "auto",
    min_kraken_reads: int = 5,
    min_kraken_unique_kmers: int = 50,
    max_kraken_dup_rate: Optional[float] = None,
    taxid_file: Optional[str | Path] = None,
    nodes_path: Optional[str | Path] = None,
    threads: int = 16,
    verbose: bool = True,
    track_dropped_reads: bool = False,
    track_read_fate: bool = False,
    stage_callback: Optional[Any] = None,
) -> Dict[str, Any]:
    """Run Stage 0 (preprocessing) and Stage 1 (Kraken2/KrakenUniq screening) only.

    Returns a dict with:
      ``query``           — path to the preprocessed FASTA (input to Stage 3)
      ``raw_taxids``      — set of taxid strings from the screener (or taxid_file)
      ``preprocess_stats``— preprocessing statistics dict (empty if query was given)
      ``screener_unclassified_fraction`` — fraction (0.0-1.0) of screened reads the
                             screener found no taxid for; absent if taxid_file was
                             given instead of running a real screener.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    _sdirs = _SampleDirs(outdir, sample_id)
    _sdirs.makedirs()
    result: Dict[str, Any] = {"preprocess_stats": {}}

    do_preprocess = fastq_r1 is not None or bam is not None

    # Resolve actual tool names for stage callbacks
    _prep_name = "preprocessor"
    _screen_name = "screener"
    if stage_callback:
        try:
            from .preprocessing import find_preprocessor
            _, _prep_name = find_preprocessor(preprocess_tool)
        except Exception:
            pass
        try:
            from .krakenutils import find_screener
            _, _screen_name = find_screener(screener)
        except Exception:
            pass

    # ── Stage 0: Preprocessing ────────────────────────────────────────────────
    if do_preprocess:
        prep_outdir = _sdirs.prep_dir
        prep_log = _sdirs.prep_log
        if verbose:
            print(f"  [{sample_id}] Stage 0: preprocessing ...", flush=True)
        if stage_callback:
            stage_callback(f"preprocessing ({_prep_name})")
        from .preprocessing import preprocess_reads, find_preprocessor
        if not bam:
            find_preprocessor(preprocess_tool)
        preprocessed_fasta, prep_stats = preprocess_reads(
            outdir=prep_outdir,
            prefix=sample_id,
            r1=fastq_r1,
            r2=fastq_r2,
            bam=bam,
            min_length=min_length,
            threads=threads,
            tool=preprocess_tool,
            dedup=dedup,
            adapter_check=adapter_check,
            poly_g_trim=poly_g_trim,
            log_path=prep_log,
            track_dropped_reads=track_dropped_reads,
            track_read_fate=track_read_fate,
            skip_adapter_trim=skip_adapter_trim,
            skip_merge=skip_merge,
            skip_dedup=skip_dedup,
        )
        query = preprocessed_fasta
        result["preprocess_stats"] = prep_stats
        if verbose:
            print_preprocess_stats(prep_stats, sample_id)
    else:
        if query is None:
            raise ValueError(f"[{sample_id}] Provide --query, --fastq-r1, or --bam as input")
        query = Path(query)

    result["query"] = str(query)

    # ── Stage 1: Screening ────────────────────────────────────────────────────
    raw_taxids: Set[str] = set()
    if taxid_file is not None:
        raw_taxids = _load_taxids_from_file(taxid_file)
        result["taxids_from_screener"] = len(raw_taxids)
    else:
        if not kraken_db:
            raise ValueError(f"[{sample_id}] --kraken-db is required unless --taxid-file is given")
        screen_outdir = _sdirs.screen_dir
        screen_log = _sdirs.screen_log
        if verbose:
            print(f"  [{sample_id}] Stage 1: Kraken2 screening ...", flush=True)
        if stage_callback:
            stage_callback(f"screening ({_screen_name})")
        from .krakenutils import screen_reads
        raw_taxids, report_path, tool_used, ku_dropped_path = screen_reads(
            query=query,
            db=kraken_db,
            outdir=screen_outdir,
            sample_id=sample_id,
            threads=threads,
            screener=screener,
            min_reads=min_kraken_reads,
            min_unique_kmers=min_kraken_unique_kmers,
            max_dup_rate=max_kraken_dup_rate,
            log_path=screen_log,
            track_dropped_reads=track_dropped_reads,
            track_read_fate=track_read_fate,
        )
        if not raw_taxids:
            raise RuntimeError(
                f"[{sample_id}] No taxa found with ≥{min_kraken_reads} reads in {tool_used} report.\n"
                f"Check {report_path} and consider lowering --min-kraken-reads."
            )
        result["taxids_from_screener"] = len(raw_taxids)
        if ku_dropped_path:
            result["ku_screened_out_path"] = str(ku_dropped_path)
        if track_read_fate:
            _per_read_screen_path = screen_outdir / f"{sample_id}.{tool_used}.per_read.tsv.gz"
            if _per_read_screen_path.exists():
                result["screen_per_read_path"] = str(_per_read_screen_path)
        # Mirror run_metagenome_pipeline()'s own Stage 1 screening block (this same
        # file, ~line 894), since this separate, smaller helper is the one
        # batch.py's shared-DB Phase 1 loop actually calls, and
        # batch_stats.tsv's Classified_Reads/Pct_Classified columns depend on
        # this value being set here too.
        from .krakenutils import get_unclassified_fraction
        result["screener_unclassified_fraction"] = get_unclassified_fraction(report_path)
        if verbose:
            _screened = result.get("preprocess_stats", {}).get("after_dedup")
            _in = f"{_screened:,} reads screened → " if isinstance(_screened, int) else ""
            print(f"  [{sample_id}]   Screened: {_in}{len(raw_taxids):,} taxa passed (≥{min_kraken_reads} reads)",
                  flush=True)

    result["raw_taxids"] = raw_taxids
    return result


def _negative_samples_for_params(sample_sheet: Optional[str]) -> List[str]:
    """Blank/negative-control sample ids named in the sample sheet (display-only
    provenance for the RELIC spider's Blank ctrl N/A state). Never raises."""
    try:
        from .authenticity_spokes import negative_samples_from_roles
        from .cli import _sample_roles
        from .io import read_sample_sheet
        return negative_samples_from_roles(_sample_roles(read_sample_sheet(sample_sheet)))
    except Exception:
        return []


def run_metagenome_pipeline(
    *,
    # ── FASTQ / BAM input (Stage 0) ──────────────────────────────────────────
    fastq_r1: Optional[str | Path] = None,
    fastq_r2: Optional[str | Path] = None,
    bam: Optional[str | Path] = None,
    preprocess_tool: str = "auto",
    min_length: int = 24,
    dedup: bool = True,
    adapter_check: bool = True,
    track_dropped_reads: bool = False,
    track_read_fate: bool = False,
    read_ledger: str = "off",
    read_ledger_format: str = "csv.gz",
    read_ledger_in_db: bool = False,
    # ── Per-sample dataset-onramps skip flags (injected by batch from
    # load_batch_metadata()'s skip_adapter_trim/skip_merge/skip_dedup columns)
    # -- see feature_dataset_onramps_plan_2026-09-17.md. Each defaults False,
    # matching preprocess_reads()'s own bool-typed parameters (zero behavior
    # change for every existing sample without these columns).
    skip_adapter_trim: bool = False,
    skip_merge: bool = False,
    skip_dedup: bool = False,
    # ── Step-into controls ───────────────────────────────────────────────────
    from_stage: Optional[str] = None,   # "screen"|"build-db"|"align"|"classify"
    maf_path: Optional[str | Path] = None,  # explicit MAF when from_stage="classify"
    poly_g_trim: bool = False,
    # ── FASTA input (or output of Stage 0) ───────────────────────────────────
    query: Optional[str | Path] = None,
    sample_id: str,
    outdir: str | Path,
    # ── Stage 1: Taxonomic screening ─────────────────────────────────────────
    kraken_db: Optional[str | Path] = None,
    screener: str = "auto",
    min_kraken_reads: int = 5,
    min_kraken_unique_kmers: int = 50,
    max_kraken_dup_rate: Optional[float] = None,
    taxid_file: Optional[str | Path] = None,
    # ── Stage 2: Subset LAST DB build ────────────────────────────────────────
    nodes_path: str | Path,
    blast_db_dir: Optional[str | Path] = None,
    last_db_prefix: Optional[str | Path] = None,
    skip_build_if_exists: bool = True,
    skip_db_healthcheck: bool = False,
    release_kraken_cache: bool = False,
    prewarm_last_db: str = "off",
    custom_ref_fastas: Optional[List[str | Path]] = None,
    max_seed_rank: str = "family",
    max_seqs_per_taxon: Optional[int] = None,
    # Chunked DB options
    chunked_db: bool = True,
    chunked_db_rank: Optional[str] = None,  # None = auto-select
    parallel_chunks: int = 1,
    chunk_timeout_sec: int = 1800,
    keep_chunk_mafs: bool = True,
    # ── Stage 3: LAST alignment ───────────────────────────────────────────────
    last_train_file: Optional[str | Path] = None,
    last_min_score: Optional[int] = None,   # -e: min gapped alignment score; None = LAST auto
    last_m: Optional[int] = None,           # -m: max initial matches per query position; None = LAST default (10)
    last_whole_read: bool = True,           # -T 1 whole-read alignment (default); False = local alignment (-T 0)
    evalue: str = "1e-5",
    max_target_seqs: int = 2000,
    max_hsps: int = 1,
    chunk_size: int = 50000,
    resume: bool = True,
    threads: int = 16,
    last_threads: Optional[int] = None,
    # ── Stage 4: RELIC-LCA classification ────────────────────────────────────
    taxonomy_tsv: Optional[str] = None,
    names_path: Optional[str] = None,
    root_taxid: str = "1",
    sample_sheet: Optional[str] = None,
    regional_taxa: Optional[str] = None,
    config: Optional[str] = None,
    em_iterations: int = 1,
    emit_unaligned_reads: bool = False,
    dirichlet_alpha: float = 0.0,
    damage_weight: float = 0.0,
    no_deconvolve: bool = False,
    no_supplementary_report: bool = False,
    simulation: bool = False,
    sim_nt_index: Optional[str] = None,
    sim_manifest: Optional[str] = None,
    sim_min_resolution_fraction: float = 0.5,
    sim_dedup_dropped_path: Optional[str] = None,
    sim_metadata_file: Optional[str] = None,
    sim_strict: bool = False,
    after_dedup_override: Optional[int] = None,
    no_damage_plots: bool = False,
    damage_plots_top_n: int = 20,
    damage_plots_max_tier: int = 3,
    use_mini_db: bool = False,
    max_clade_seqs_per_taxon: int = 5000,
    max_clade_db_mb: float = 50.0,
    mini_db_timeout_min: float = 30.0,
    max_parallel_mini_dbs: int = 1,
    curate_refs: bool = True,
    min_ref_length: int = 300,
    max_ref_n_fraction: float = 0.5,
    ref_scope: str = "all",
    ref_mode: str = "full",
    nt_index_path: Optional[str | Path] = None,
    custom_ref_taxid_map: Optional[str | Path] = None,
    dedup_similarity: float = 0.90,
    max_viewer_reads: int = 5000,
    no_viewer: bool = False,
    sqlite_viewer: bool = True,
    yes: bool = False,
    # ── RELIC-LCA CLI overrides (QUICK_LCA_FLAGS) ────────────────────────────
    # Mapping of config-key → value; None values are ignored.  Allows callers
    # such as cmd_metagenome to pass through --top-bitscore-fraction etc.
    lca_overrides: Optional[Dict[str, Any]] = None,
    # ── Classification mode profile ───────────────────────────────────────────
    mode: str = "auto",
    # ── UniqWeight uniqueness index ────────────────────────────────────────────
    uniqueness_index: Optional[str | Path] = None,
    no_uniweight: bool = False,
    # ── Per-sample fossil support (site/age-resolved, injected by batch) ──────
    fossil_taxa_override: Optional[Set[str]] = None,
    fos_evidence_texts_override: Optional[List[str]] = None,
    # ── Per-sample UDG (uracil-DNA glycosylase) library-prep treatment
    # (injected by batch from load_batch_metadata()'s udg_treatment column) --
    # see feature_udg_treatment_plan_2026-09-17.md. "none" (default) is itself
    # a valid, backward-compatible value, not a sentinel for "not supplied" --
    # unlike fossil_taxa_override there is no separate file-based fallback path.
    udg_treatment: str = "none",
    # ── Per-sample ecological plausibility (site/age-resolved, injected by
    # batch -- see plausibility.build_sample_plausibility()) ─────────────────
    regional_taxa_override: Optional[str | Path] = None,
    # ── Run-wide exports: a batch caller sets this and rebuilds the shared
    # top-level export files once at the end (report.rebuild_combined_exports)
    # instead of after every sample.
    defer_combined_exports: bool = False,
    # ── Blank pooling (fillet batch): already-aligned negative-control libraries whose reads
    # are classified alongside this library as evidence only (blank_fraction, T6 flag,
    # blank_rate_ratio, 'Blank control' line); never reported as output. Each entry:
    # {"sample_id", "maf", "query" (FASTA, optional), "depth" (input reads, optional)}.
    pooled_blanks: Optional[List[Dict[str, Any]]] = None,
    # ── Display ───────────────────────────────────────────────────────────────
    verbose: bool = True,
    stage_callback: Optional[Any] = None,
) -> Dict[str, Any]:
    """Full metagenomics pipeline.

    Stages
    ------
    0. (Optional) FASTQ/BAM preprocessing — trim, merge PE reads, adapter check, dedup
    1. Kraken[Uniq] screening — fast first-pass over all reads
    2. Subset LAST DB — NT extraction + optional custom reference merge + lastdb index
    3. LAST alignment — multi-threaded MAF output with aligned qseq/sseq for damage
    4. RELIC-LCA classification — EM-refined LCA, damage detection, SQLite viewer

    Input
    -----
    Provide one of:
    - ``query`` — pre-processed FASTA (skip Stage 0)
    - ``fastq_r1`` / ``fastq_r2`` — raw paired-end FASTQ (fastp/AdapterRemoval)
    - ``fastq_r1`` alone — single-end or pre-merged FASTQ
    - ``bam`` — BAM from eager/BWA; reads extracted by samtools

    The subset DB is single-volume so lastal -P{threads} genuinely parallelises
    all query chunks (unlike the 106-volume full NT DB which forces sequential I/O).

    last_train_file
    ---------------
    If None, the bundled aDNA training file (nt_adna.train) is used automatically.
    It encodes substitution rates and gap penalties appropriate for aDNA
    (including C→T deamination at read ends); a custom matrix developed for Fillet.

    Parameters
    ----------
    custom_ref_fastas : list of FASTA paths (from FlyGuide/Spinner or other curated
        sources) that are appended to the NT extraction before running lastdb.
        Useful for local/regional taxa not well-represented in NT.
    """
    from .batchmeta import sample_id_errors
    _sid_errors = sample_id_errors([sample_id])
    if _sid_errors:
        raise ValueError(_sid_errors[0])
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    _dirs = _SampleDirs(outdir, sample_id)
    _dirs.makedirs()
    # Analyses/ (unlike lib_dir/metadata_dir) is shared across every sample in
    # a batch, so per-sample downstream outputs (damage plots, supplementary
    # report, sim/deconv TSVs) get their own subdirectory underneath it --
    # see cmd_classify's analyses_outdir handling in cli.py.
    _sample_analyses_dir = _dirs.analyses_dir / sample_id
    _sample_analyses_dir.mkdir(parents=True, exist_ok=True)

    # --simulation needs the per-read dedup-dropped list (see preprocess_reads()'s
    # track_dropped_reads) to count PCR duplicates as true negatives rather than
    # lumping them in with genuinely lost reads -- auto-enable it so this works
    # without requiring the user to separately remember --track-dropped-reads.
    if simulation:
        track_dropped_reads = True

    # read-fate ledger plan D7: --read-ledger implies both emit_unaligned_reads
    # (closing the zero-alignment gap the ledger exists to make visible) and
    # track_read_fate (the preprocessing/screening per-read detail the ledger's
    # Stage 0/1 columns are sourced from) -- reassigned here rather than via
    # separate `or` expressions at every downstream use site, so every later
    # reference to either name in this function picks up the effective value.
    if read_ledger != "off":
        emit_unaligned_reads = True
        track_read_fate = True

    # Auto-discover a pre-built UniqWeight SQLite index if not explicitly provided.
    # Only SQLite *.uniqueness.db files are accepted — the NT accession tsv.gz
    # is intentionally ignored (it is for sequence extraction, not UniqWeight scoring).
    # Pass last_db_prefix (the caller-supplied one, if any) so <last_db_prefix>.
    # uniqueness.db -- the ONE reliable location in batch/shared-DB mode, where
    # blast_db_dir's own directory never holds the index (see the function's own
    # docstring) -- is found even when --from-stage classify (or similar) skips
    # Stage 2's own build/reuse block further down, which would otherwise
    # recompute this same path from last_db_prefix directly and depend on that
    # instead.
    if not no_uniweight and uniqueness_index is None:
        uniqueness_index = _auto_discover_uniweight_index(blast_db_dir, last_db_prefix)
        if uniqueness_index and verbose:
            print(f"  [UniqWeight] pre-built index found: {uniqueness_index}", flush=True)
    elif no_uniweight:
        uniqueness_index = None


    # Auto-select bundled training file if not provided
    if last_train_file is None:
        from .builddb import find_default_train_file
        last_train_file = find_default_train_file()

    do_preprocess = fastq_r1 is not None or bam is not None
    # Pure custom-ref mode: user supplies curated FASTA(s), no KrakenUniq, no NT extraction.
    _pure_custom_ref = (
        bool(custom_ref_fastas)
        and not blast_db_dir
        and not kraken_db
        and not taxid_file
    )
    skip_screening = (taxid_file is not None and kraken_db is None) or _pure_custom_ref
    do_screening = not skip_screening

    # ── from_stage: resolve skip level and validate prereqs ──────────────────
    _FROM_MAP = {"screen": 1, "build-db": 2, "align": 3, "classify": 4}
    _from = _FROM_MAP.get(from_stage, 0) if from_stage else 0

    if _from >= 1:
        # Resuming after preprocessing — query must be given or discoverable
        do_preprocess = False
        if query is None:
            _auto_q = _find_existing(
                _dirs.prep_dir / f"{sample_id}.dedup.fasta",
                outdir / "preprocessing" / f"{sample_id}.dedup.fasta",  # legacy path
            )
            if _auto_q.exists():
                query = _auto_q
            else:
                raise ValueError(
                    f"--from-stage {from_stage!r} requires --query (preprocessed FASTA). "
                    f"Auto-discovery failed at {_auto_q}."
                )

    if _from >= 2:
        # Skip screening entirely; raw_taxids loaded from taxid_file if given
        skip_screening = True
        do_screening = False

    if _from >= 3:
        # Assume existing LAST DB; skip the build stage
        skip_build_if_exists = True

    # Pre-resolve last_db_prefix and MAF path (needed even for skipped stages)
    if last_db_prefix is None:
        _legacy_db = outdir / "subset_last_db" / sample_id
        if _db_exists(_dirs.last_db_prefix):
            last_db_prefix = _dirs.last_db_prefix
        elif _db_exists(_legacy_db):
            last_db_prefix = _legacy_db  # backward compat: pre-v0.9 flat layout
        else:
            last_db_prefix = _dirs.last_db_prefix
    last_db_prefix = Path(last_db_prefix)

    # Auto-discover barcode locus index (written alongside the LAST DB prefix by
    # build_barcode_index() — must resolve after last_db_prefix, not before).
    _barcode_index_path: Optional[Path] = _auto_discover_barcode_index(blast_db_dir, last_db_prefix)
    if _barcode_index_path and verbose:
        print(f"  [BarcodeIndex] found: {_barcode_index_path}", flush=True)

    _override_maf: Optional[Path] = None
    if _from == 4:
        _override_maf = Path(maf_path) if maf_path else _find_existing(
            _dirs.maf_path,
            outdir / f"{sample_id}.last.maf",  # legacy path
        )
        if not _override_maf.exists():
            raise FileNotFoundError(
                f"--from-stage classify requires an existing MAF file.\n"
                f"Expected: {_override_maf}\n"
                f"Use --maf to specify an alternate path."
            )

    if _from == 3 and not _db_exists(last_db_prefix):
        # --from-stage align needs the DB; --from-stage classify only needs the MAF (checked above)
        raise FileNotFoundError(
            f"--from-stage {from_stage!r} requires an existing LAST DB at {last_db_prefix}.\n"
            "Run the full pipeline first or specify --last-db-prefix."
        )

    # Stage count: only count stages that will display
    if _from > 0:
        n_stages = sum([
            1 if _from <= 1 else 0,  # screening (or taxid load)
            1 if _from <= 2 else 0,  # DB build
            1 if _from <= 3 else 0,  # alignment
            1,                        # classification always
        ])
    else:
        n_stages = (1 if do_preprocess else 0) + 4

    # For banner: count reads if FASTA given, else show "?" until after preprocessing
    n_reads: Optional[int] = None
    if query is not None and not do_preprocess:
        try:
            n_reads = count_fasta_records(query)
        except Exception:
            pass

    reads_str = f"{n_reads:,}" if n_reads else "?"
    subtitle = f"Sample: {sample_id}  |  Reads: {reads_str}  |  Threads: {threads}"
    runtime_log = outdir / "pipeline_runtime.json"

    # Write config snapshot before PipelineDisplay loads the file so the
    # merge wizard can discover database paths and input files later.
    _pipeline_config = {
        "sample_id": sample_id,
        "outdir": str(outdir),
        "blast_db_dir": str(blast_db_dir) if blast_db_dir else None,
        "last_db_prefix": str(last_db_prefix) if last_db_prefix else None,
        "fastq_r1": str(fastq_r1) if fastq_r1 else None,
        "fastq_r2": str(fastq_r2) if fastq_r2 else None,
        "bam": str(bam) if bam else None,
        "query": str(query) if query else None,
        "kraken_db": str(kraken_db) if kraken_db else None,
        "maf_path": str(_dirs.maf_path),
        "fillet_path": str(_dirs.fillet_path),
    }
    try:
        _prior = {}
        if runtime_log.exists():
            _prior = json.loads(runtime_log.read_text(encoding="utf-8"))
        _prior["config"] = _pipeline_config
        runtime_log.write_text(json.dumps(_prior, indent=2, default=str), encoding="utf-8")
    except Exception:
        pass

    disp = PipelineDisplay(n_stages=n_stages, title="Fillet Metagenomics Pipeline",
                           subtitle=subtitle, runtime_path=runtime_log,
                           animate=(stage_callback is None),
                           live_display_active=(stage_callback is not None))

    if verbose:
        disp.banner()
        if do_preprocess:
            if bam:
                disp.info(f"Input BAM: {bam}")
            else:
                disp.info(f"Input R1:  {fastq_r1}")
                if fastq_r2:
                    disp.info(f"Input R2:  {fastq_r2}")
        else:
            disp.info(f"Query:   {query}")
        disp.info(f"Output:  {outdir}")
        if last_train_file:
            disp.info(f"LAST train: {last_train_file}")
        disp.info(f"LAST alignment: {last_alignment_mode_label(last_whole_read)}")
        if custom_ref_fastas:
            for ref in custom_ref_fastas:
                disp.info(f"Custom ref: {ref}")
        print(flush=True)

    result: Dict[str, Any] = {}
    prep_stats: Dict[str, Any] = {}  # stays {} when do_preprocess is False (resumed/query-direct runs)
    stage = 0

    # ── STAGE 0: FASTQ / BAM preprocessing ───────────────────────────────────
    if do_preprocess:
        stage += 1
        prep_outdir = _dirs.prep_dir
        prep_log = _dirs.prep_log
        prep_label = "BAM → FASTA" if bam else ("Paired-end FASTQ preprocessing" if fastq_r2 else "Single-end FASTQ preprocessing")

        if verbose:
            disp.stage_start(stage, prep_label)
            if bam:
                disp.info(f"Input:     {bam}")
            else:
                disp.info(f"R1:        {fastq_r1}")
                if fastq_r2:
                    disp.info(f"R2:        {fastq_r2}")
            disp.info(f"Min length:    {min_length} bp  |  Dedup: {dedup}  |  Adapter check: {adapter_check}")

        from .preprocessing import preprocess_reads, find_preprocessor

        if not bam:
            binary, tool_name = find_preprocessor(preprocess_tool)
            if verbose:
                disp.info(f"Tool:      {tool_name}")

        ctx = disp.spinner("Trimming, merging and deduplicating reads ...") if verbose else nullcontext()
        with ctx:
            from .preprocessing import preprocess_reads
            preprocessed_fasta, prep_stats = preprocess_reads(
                outdir=prep_outdir,
                prefix=sample_id,
                r1=fastq_r1,
                r2=fastq_r2,
                bam=bam,
                min_length=min_length,
                threads=threads,
                tool=preprocess_tool,
                dedup=dedup,
                adapter_check=adapter_check,
                poly_g_trim=poly_g_trim,
                log_path=prep_log,
                track_dropped_reads=track_dropped_reads,
                track_read_fate=track_read_fate,
                skip_adapter_trim=skip_adapter_trim,
                skip_merge=skip_merge,
                skip_dedup=skip_dedup,
            )

        query = preprocessed_fasta
        result["preprocess_stats"] = prep_stats
        if verbose:
            after_trim = prep_stats.get("after_trim", "?")
            after_dedup = prep_stats.get("after_dedup", "?")
            dedup_dropped = prep_stats.get("dedup_dropped", 0)
            dedup_lines = [
                f"After trim/merge:    {after_trim:,}" if isinstance(after_trim, int) else f"After trim:  {after_trim}",
                f"After adapter check: {prep_stats.get('after_adapter_check', '?')}",
                f"After dedup:         {after_dedup:,}" if isinstance(after_dedup, int) else f"After dedup: {after_dedup}",
            ]
            if dedup_dropped:
                dedup_lines.append(f"Dedup dropped:       {dedup_dropped:,}")
            if prep_stats.get("dedup_dropped_path"):
                dedup_lines.append(f"Dedup dropped names: {prep_stats['dedup_dropped_path']}")
            dedup_lines.append(f"Output FASTA:        {query}")
            dedup_lines.append(f"Log:                 {prep_log}")
            disp.stage_done(stage, prep_label, dedup_lines)
    else:
        if query is None:
            raise ValueError("Provide --query (FASTA), --fastq-r1, or --bam as input")
        query = Path(query)
        # When using a pre-processed FASTA, apply the same adapter remnant check
        # that runs inside preprocess_reads for FASTQ inputs.
        if adapter_check and _from <= 0:
            from .preprocessing import filter_adapters_fasta
            prep_outdir = _dirs.prep_dir
            prep_outdir.mkdir(parents=True, exist_ok=True)
            # Deliberately NOT "{sample_id}.adapter-checked.fasta"/".done": that
            # name belongs to preprocess_reads() (trimmed -> adapter-checked ->
            # dedup). Re-running the check here on an already-deduplicated
            # --query used to OVERWRITE that file with a post-dedup copy and
            # stamp a ".done" saying n_removed=0, which later made the read-fate
            # ledger's retroactive rebuild label every dedup drop as an adapter
            # remnant. Keep the query-side check in its own files.
            checked_fasta = prep_outdir / f"{sample_id}.query-adapter-checked.fasta"
            done_flag = prep_outdir / f"{sample_id}.query-adapter-checked.done"
            _n_removed = 0
            if not done_flag.exists():
                if verbose:
                    disp.info(f"Adapter remnant check on input FASTA ({query.name}) ...")
                _n_in, _n_removed = filter_adapters_fasta(query, checked_fasta)
                done_flag.write_text(
                    f"n_in={_n_in} n_removed={_n_removed}\n", encoding="utf-8"
                )
                if verbose:
                    if _n_removed > 0:
                        disp.info(
                            f"Adapter check: removed {_n_removed:,} reads with remnants "
                            f"({_n_in:,} → {_n_in - _n_removed:,})"
                        )
                    else:
                        disp.info(f"Adapter check: no remnants in {_n_in:,} reads")
            else:
                try:
                    _vals = dict(kv.split("=") for kv in done_flag.read_text(encoding="utf-8").split())
                    _n_removed = int(_vals.get("n_removed", 0))
                except Exception:
                    _n_removed = 0
                if verbose:
                    disp.info(f"Adapter check (resume): n_removed={_n_removed}")
            if _n_removed > 0 and checked_fasta.exists() and checked_fasta.stat().st_size > 0:
                query = checked_fasta

    # ── STAGE: Taxonomic screening / taxid loading ───────────────────────────
    raw_taxids: Set[str] = set()

    if _from <= 1:
        stage += 1

        if do_screening:
            if not kraken_db:
                raise ValueError("--kraken-db is required unless --taxid-file is given")
            screen_outdir = _dirs.screen_dir
            screen_log = _dirs.screen_log

            if verbose:
                disp.stage_start(stage, "Taxonomic screening")
                tool_label = screener if screener != "auto" else "auto (krakenuniq preferred)"
                disp.info(f"Screener:  {tool_label}")
                disp.info(f"Database:  {kraken_db}")
                disp.info(f"Min reads: {min_kraken_reads}"
                          + (f"  |  Min unique k-mers: {min_kraken_unique_kmers}" if min_kraken_unique_kmers else "")
                          + (f"  |  Max dup rate: {max_kraken_dup_rate}" if max_kraken_dup_rate is not None else ""))

            from .krakenutils import screen_reads, find_screener
            _, tool_name = find_screener(screener)

            ctx = disp.spinner(f"Running {tool_name} ...") if verbose else nullcontext()
            with ctx:
                raw_taxids, report_path, tool_used, ku_dropped_path = screen_reads(
                    query=query,
                    db=kraken_db,
                    outdir=screen_outdir,
                    sample_id=sample_id,
                    threads=threads,
                    screener=screener,
                    min_reads=min_kraken_reads,
                    min_unique_kmers=min_kraken_unique_kmers,
                    max_dup_rate=max_kraken_dup_rate,
                    log_path=screen_log,
                    track_dropped_reads=track_dropped_reads,
                    track_read_fate=track_read_fate,
                )

            # Screening is finished for this single-sample run: hand the Kraken database's page-cache
            # memory back before alignment (opt out: --keep-kraken-cached). Never raises.
            if release_kraken_cache:
                from .dbcache import release_kraken_db
                release_kraken_db(str(kraken_db), screener, log=(disp.info if verbose else (lambda _t: None)))

            if not raw_taxids:
                raise RuntimeError(
                    f"No taxa found with ≥{min_kraken_reads} reads in {tool_used} report.\n"
                    f"Check {report_path} and consider lowering --min-kraken-reads."
                )

            result["taxids_from_screener"] = len(raw_taxids)
            if ku_dropped_path:
                result["ku_screened_out_path"] = str(ku_dropped_path)
            if track_read_fate:
                _per_read_screen_path = screen_outdir / f"{sample_id}.{tool_used}.per_read.tsv.gz"
                if _per_read_screen_path.exists():
                    result["screen_per_read_path"] = str(_per_read_screen_path)
            from .krakenutils import get_unclassified_fraction
            unclass_frac = get_unclassified_fraction(report_path)
            result["screener_unclassified_fraction"] = unclass_frac
            if verbose:
                screen_lines = [
                    f"Tool:        {tool_used}",
                    f"Report:      {report_path}",
                    f"Taxa found:  {len(raw_taxids):,}  (≥{min_kraken_reads} reads)",
                    f"Unclassified: {unclass_frac:.1%}",
                    f"Log:         {screen_log}",
                ]
                if ku_dropped_path:
                    screen_lines.append(f"Screened-out reads: {ku_dropped_path}")
                disp.stage_done(stage, "Taxonomic screening", screen_lines)
            if unclass_frac > 0.50:
                import warnings
                warnings.warn(
                    f"[{sample_id}] {unclass_frac:.1%} of reads were UNCLASSIFIED by {tool_used}. "
                    f"Organisms not covered by the screening database will be ABSENT from the "
                    f"LAST reference database and may generate false-positive hits to related taxa. "
                    f"Consider using a more comprehensive database (e.g. KrakenUniq NT) or "
                    f"supplying --taxid-file with known taxa of interest.",
                    stacklevel=2,
                )
        else:
            if verbose:
                disp.stage_start(stage, "Loading taxid list")
            if not taxid_file:
                raise ValueError("Provide --kraken-db for screening or --taxid-file to bypass it")
            raw_taxids = _load_taxids_from_file(taxid_file)
            result["taxids_from_screener"] = len(raw_taxids)
            if verbose:
                disp.stage_done(stage, "Loading taxid list", [
                    f"Source:  {taxid_file}",
                    f"Taxids:  {len(raw_taxids):,}",
                ])

    elif _from == 2:
        # from_stage=build-db: load taxids from file or auto-discover existing report
        if taxid_file:
            raw_taxids = _load_taxids_from_file(taxid_file)
        else:
            _auto_report = _find_existing(
                _dirs.screen_dir / f"{sample_id}.krakenuniq.report.txt",
                outdir / "screening" / f"{sample_id}.krakenuniq.report.txt",  # legacy
            )
            if not _auto_report.exists():
                _auto_report = _find_existing(
                    _dirs.screen_dir / f"{sample_id}.kraken2.report.txt",
                    outdir / "screening" / f"{sample_id}.kraken2.report.txt",  # legacy
                )
            if _auto_report.exists():
                from .krakenutils import parse_krakenuniq_report
                raw_taxids = parse_krakenuniq_report(
                    _auto_report, min_reads=min_kraken_reads,
                    min_unique_kmers=min_kraken_unique_kmers,
                    max_dup_rate=max_kraken_dup_rate,
                )
                if verbose:
                    print(f"  Auto-discovered screening report: {_auto_report.name} "
                          f"({len(raw_taxids):,} taxids)", flush=True)
            else:
                raise ValueError(
                    f"--from-stage build-db requires either --taxid-file or an existing "
                    f"screening report in {outdir}/screening/. No report found at {_auto_report}."
                )
        result["taxids_from_screener"] = len(raw_taxids)
    # else: from_stage >= align/classify — raw_taxids not needed (DB already exists)

    # Post-threshold screener taxid set, exposed the same way
    # run_screening_phase() already does (result["raw_taxids"] there) -- read-
    # fate ledger plan Part 3/4, Gap D: this is what a later ledger-building
    # phase computes kraken_taxid_in_last_db from ("did Kraken call this
    # read's taxon, and did that taxon survive screening thresholds into the
    # subset LAST DB"). raw_taxids is always defined (initialized to an empty
    # set above) even when this branch didn't run.
    result["raw_taxids"] = raw_taxids

    # ── STAGE: Build subset LAST database ────────────────────────────────────
    # last_db_prefix already resolved above (before stage guards)
    _uq_chunk_plan = None   # populated during build-db; reused by UniqWeight block
    _uq_fasta_path: Optional[Path] = None  # combined.fa for non-chunked builds
    if _from <= 2:
        stage += 1

    if _from <= 2 and verbose:
        disp.stage_start(stage, "Building subset LAST database")
        disp.info(f"Output prefix: {last_db_prefix}")
        disp.info(f"BLAST DB dir:  {blast_db_dir or 'N/A'}")
        disp.info(f"Custom refs:   {len(custom_ref_fastas or [])}")
        disp.info(f"Nodes:         {nodes_path}")

    taxid_cache = last_db_prefix.parent / (last_db_prefix.name + ".taxids.txt")

    if _from >= 3:
        # DB existence already validated; skip stage display entirely
        result["taxids_expanded"] = "skipped"
        result["n_sequences"] = "skipped"
    elif skip_build_if_exists and _db_exists(last_db_prefix):
        if verbose:
            disp.info("LAST database already exists — skipping build.")
        cached_expanded = 0
        if taxid_cache.exists():
            cached_expanded = sum(1 for ln in taxid_cache.read_text().splitlines() if ln.strip())
        result["taxids_expanded"] = cached_expanded or "cached"
        result["n_sequences"] = "cached"
        if verbose:
            disp.stage_done(stage, "Building subset LAST database", ["Reused existing database."])
    else:
        if not blast_db_dir and not custom_ref_fastas:
            raise ValueError("--blast-db-dir or --custom-ref-fasta is required to build the LAST database")

        # Pre-flight BLAST DB integrity check -- refuses to build a reference
        # database from a corrupted NT snapshot (some NCBI volumes have
        # blastdbcmd silently return wrong records). Cached
        # (see db_healthcheck_preflight's own docstring), so this is a no-op
        # on repeat runs against the same, already-verified DB directory.
        if blast_db_dir:
            from .builddb import db_healthcheck_preflight
            if verbose:
                disp.info("── Verifying reference DB integrity ──")
            _healthcheck_t0 = time.time()
            _healthcheck_result = db_healthcheck_preflight(
                blast_db_dir, skip=skip_db_healthcheck, verbose=verbose
            )
            if verbose:
                if skip_db_healthcheck:
                    disp.info("Skipped (--skip-db-healthcheck).")
                elif _healthcheck_result is not None:
                    disp.info(f"✓ Passed in {time.time() - _healthcheck_t0:.1f}s.")
                    _hc_n_vol = _healthcheck_result.get("n_volumes")
                    _hc_pv_samples = _healthcheck_result.get("per_volume_samples")
                    _hc_n_sampled = _healthcheck_result.get("n_sampled", 0)
                    _hc_n_mismatched = _healthcheck_result.get("n_mismatched", 0)
                    if _hc_n_vol and _hc_pv_samples:
                        disp.info(f"Verified via per-volume sampling: {_hc_pv_samples}/volume "
                                  f"across {_hc_n_vol} volumes ({_hc_n_sampled:,} accessions checked), "
                                  f"{_hc_n_mismatched} accession mismatch(es).")
                    else:
                        disp.info(f"Verified via flat sampling: {_hc_n_sampled:,} accessions "
                                  f"checked, {_hc_n_mismatched} accession mismatch(es).")

        build_log = _dirs.build_log
        fasta_path = last_db_prefix.parent / (last_db_prefix.name + ".combined.fa")
        fasta_path.parent.mkdir(parents=True, exist_ok=True)

        n_expanded = 0
        n_nt_sequences = 0
        n_custom_sequences = 0

        ctx = disp.spinner("Expanding taxonomy + extracting sequences + indexing LAST DB ...") if verbose else nullcontext()
        with ctx:
            import logging
            import io as _io

            log_buf = _io.StringIO()
            builddb_log = logging.getLogger("fillet.builddb")
            handler = logging.StreamHandler(log_buf)
            builddb_log.addHandler(handler)

            try:
                # Step 1: Filter seeds above max_seed_rank, then BFS expand
                filtered_seeds, n_rank_dropped = filter_seeds_by_rank(
                    raw_taxids, str(nodes_path), max_seed_rank
                )
                if n_rank_dropped and verbose:
                    disp.info(
                        f"Rank filter ({max_seed_rank}): dropped {n_rank_dropped:,} "
                        f"high-rank seeds, {len(filtered_seeds):,} remaining"
                    )
                expanded_taxids = expand_taxids(filtered_seeds, str(nodes_path))
                n_expanded = len(expanded_taxids)

                # Exclude taxids already covered by custom refs from NT extraction.
                # This prevents pulling lower-quality NT copies when a curated version exists.
                _excluded_taxids: Set[str] = set()
                if custom_ref_fastas and blast_db_dir:
                    from .builddb import extract_taxids_from_fasta
                    for _crf in custom_ref_fastas:
                        try:
                            _excluded_taxids.update(extract_taxids_from_fasta(Path(_crf)))
                        except Exception:
                            pass
                if custom_ref_taxid_map:
                    _excluded_taxids.update(_load_taxids_from_file(custom_ref_taxid_map))
                if _excluded_taxids:
                    _n_excl = len(expanded_taxids & _excluded_taxids)
                    expanded_taxids -= _excluded_taxids
                    n_expanded = len(expanded_taxids)
                    if verbose and _n_excl:
                        disp.info(
                            f"Custom-ref dedup: {_n_excl:,} taxid(s) excluded from NT extraction "
                            f"(already covered by custom reference FASTAs)"
                        )

                # Auto-suggest a per-taxon cap if none given, based on available RAM.
                _eff_max_seqs = max_seqs_per_taxon
                if _eff_max_seqs is None and n_expanded > 0:
                    from .builddb import available_memory_gb, suggest_max_seqs_per_taxon
                    _avail = available_memory_gb()
                    _eff_max_seqs = suggest_max_seqs_per_taxon(n_expanded, _avail)
                    if _eff_max_seqs is not None and verbose:
                        disp.info(
                            f"Memory auto-cap: {_avail:.0f} GB available → "
                            f"max {_eff_max_seqs:,} seqs/taxon "
                            f"(override with --max-seqs-per-taxon)"
                        )

                # Step 2: Extract matching NT sequences → combined.fa (non-chunked path only).
                # The chunked path (step 4a) extracts per-chunk directly; extracting to
                # combined.fa first and then ignoring it is ~2× wasted blastdbcmd time.
                # Uses the same kingdom-aware tiered extraction + adapter/low-complexity
                # filtering as the chunked path (build_chunked_db/_build_one_chunk) — this
                # branch only differs in NOT splitting into multiple chunk DBs.
                _will_chunk = chunked_db and blast_db_dir and n_expanded > 0
                # Accumulates {accession: subtype} across extraction so curation
                # (below) can apply the correct per-subtype length floor (e.g.
                # barcode markers) instead of one blanket cutoff. Declared before
                # both branches below so it's always defined by the time
                # curate_extracted_fasta is called further down.
                _subtype_map_flat: Dict[str, str] = {}

                # Extraction-step marker (monolithic/non-chunked path): covers
                # extraction + custom-ref append + ref-scope filter + curation below
                # -- everything that mutates fasta_path before the chunked-vs-single
                # branching further down builds the actual lastdb. Lets a restart
                # find this exact reference set already fully extracted+curated (but
                # never indexed) and skip straight past all four steps, instead of
                # redoing a multi-hour blastdbcmd extraction. Any parameter mismatch
                # safely falls back to redoing the work -- see _check_step_marker.
                _reused_monolithic_extraction = False
                if not _will_chunk and blast_db_dir and expanded_taxids:
                    from .builddb import _hash_taxid_set, _check_step_marker
                    _mono_extraction_metadata = {
                        "taxid_count": len(expanded_taxids),
                        "taxid_hash": _hash_taxid_set(expanded_taxids),
                        "ref_mode": ref_mode,
                        "max_seqs_per_taxon": _eff_max_seqs,
                        "custom_ref_fastas": sorted(str(p) for p in (custom_ref_fastas or [])),
                        "ref_scope": ref_scope,
                        "curate_refs": curate_refs,
                        "min_ref_length": min_ref_length,
                        "max_ref_n_fraction": max_ref_n_fraction,
                        "blast_db_dir": str(blast_db_dir),
                    }
                    if skip_build_if_exists:
                        _mono_marker_result = _check_step_marker(fasta_path, _mono_extraction_metadata)
                        if _mono_marker_result is not None:
                            _reused_monolithic_extraction = True
                            n_nt_sequences = _mono_marker_result.get("n_nt_sequences", 0)
                            n_custom_sequences = _mono_marker_result.get("n_custom_sequences", 0)
                            if verbose:
                                disp.info(
                                    "Reusing already-extracted+curated reference FASTA "
                                    "(extraction marker verified) -- skipping re-extraction."
                                )

                if blast_db_dir and expanded_taxids and not _will_chunk and not _reused_monolithic_extraction:
                    from .builddb import build_taxon_kingdom_map_from_nodes, filter_reference_sequences
                    _taxon_kingdoms_flat = (
                        build_taxon_kingdom_map_from_nodes(expanded_taxids, str(nodes_path))
                        if nodes_path else None
                    )
                    n_nt_sequences, _dark_taxids_flat = extract_sequences_tier_sorted(
                        taxids=expanded_taxids,
                        blast_db_dir=str(blast_db_dir),
                        output_fasta=fasta_path,
                        ref_mode=ref_mode,
                        max_seqs_per_taxon=_eff_max_seqs,
                        verbose=False,
                        index_path=nt_index_path,
                        taxon_kingdoms=_taxon_kingdoms_flat,
                        subtype_out=_subtype_map_flat,
                    )
                    if n_nt_sequences > 0:
                        # L4: chloroplast inverted-repeat masking is applied in the
                        # chunked (default) path (see _build_chunked_db's own
                        # mask_cp_ir=(_taxon_kingdoms is not None) below) but was
                        # silently omitted here in the legacy --no-chunked-db path --
                        # mirror the exact same condition (a taxon-kingdom map was
                        # built, i.e. nodes_path was given) for parity.
                        _qf_flat = filter_reference_sequences(
                            fasta_path, verbose=False,
                            mask_cp_ir=(_taxon_kingdoms_flat is not None),
                        )
                        n_nt_sequences = _qf_flat["n_out"]
                        if verbose:
                            disp.info(
                                f"Reference QC: {_qf_flat['n_in']:,} → {_qf_flat['n_out']:,} sequences "
                                f"({_qf_flat['n_removed_adapter']:,} adapter-contaminated, "
                                f"{_qf_flat['n_removed_complexity']:,} low-complexity, "
                                f"{_qf_flat['n_removed_n']:,} N-heavy removed)"
                            )
                elif not _will_chunk and not _reused_monolithic_extraction:
                    # No NT extraction — seed the file for custom-ref-only mode
                    fasta_path.write_text("", encoding="utf-8")

                # Step 3: Append custom reference FASTAs (FlyGuide/Spinner etc.).
                # For the chunked path, custom refs are injected at the chunk level (each
                # chunk already contains its taxon's NT sequences; custom refs go alongside).
                # If no chunked path: append to combined.fa as usual.
                if custom_ref_fastas and not _will_chunk and not _reused_monolithic_extraction:
                    for ref in custom_ref_fastas:
                        n_custom_sequences += _append_fasta(ref, fasta_path)

                # Apply reference scope filter (before curation: scope first, then quality)
                if (ref_scope != "all" and not _will_chunk and not _reused_monolithic_extraction
                        and fasta_path.exists() and fasta_path.stat().st_size > 0):
                    from .builddb import filter_fasta_by_scope
                    _scope_stats = filter_fasta_by_scope(fasta_path, ref_scope, verbose=False)
                    if verbose:
                        disp.info(
                            f"Ref scope ({ref_scope}): {_scope_stats['n_in']:,} → "
                            f"{_scope_stats['n_kept']:,} sequences "
                            f"({_scope_stats['n_removed']:,} removed)"
                        )

                # Curate combined FASTA (length filter, N-filter, dedup)
                if (curate_refs and not _will_chunk and not _reused_monolithic_extraction
                        and fasta_path.exists() and fasta_path.stat().st_size > 0):
                    from .builddb import curate_extracted_fasta
                    _curate_stats = curate_extracted_fasta(
                        fasta_path=fasta_path,
                        min_length=min_ref_length,
                        max_n_fraction=max_ref_n_fraction,
                        filter_xr=True,
                        verbose=verbose,
                        subtype_by_accession=_subtype_map_flat,
                        # 200bp matches RefModeConfig.min_length_barcode's default
                        # (no ref_mode preset overrides it), i.e. the same floor
                        # select_accessions_by_tier already used when it originally
                        # admitted these barcode sequences.
                        min_length_barcode=200,
                    )
                    if verbose:
                        disp.info(
                            f"Reference curation: {_curate_stats['n_in']:,} → "
                            f"{_curate_stats['n_out']:,} sequences "
                            f"({_curate_stats['n_removed_dup']:,} dupes, "
                            f"{_curate_stats['n_removed_length']:,} short, "
                            f"{_curate_stats.get('n_removed_xr', 0):,} predicted ncRNA, "
                            f"{_curate_stats['n_removed_n']:,} N-heavy removed)"
                        )

                if not _will_chunk and not _reused_monolithic_extraction and blast_db_dir and expanded_taxids:
                    from .builddb import _write_step_marker
                    _write_step_marker(
                        fasta_path, _mono_extraction_metadata,
                        result={"n_nt_sequences": n_nt_sequences, "n_custom_sequences": n_custom_sequences},
                    )

                # Step 4a (chunked): partition by rank, build N small DBs.
                # Step 4b (single):  legacy monolithic DB with preflight RAM check.
                if chunked_db and blast_db_dir and n_expanded > 0:
                    from .builddb import (
                        available_memory_gb, build_chunk_plan, save_chunk_plan,
                        build_chunked_db as _build_chunked_db, show_chunk_options_menu,
                        build_taxon_kingdom_map_from_nodes,
                    )
                    _avail_gb = available_memory_gb()
                    _chunks_dir = last_db_prefix.parent / "chunks"
                    chunk_plan_path = last_db_prefix.parent / "chunk_plan.json"

                    if chunk_plan_path.exists() and skip_build_if_exists and _from < 2:
                        from .builddb import load_chunk_plan
                        _chunk_plan = load_chunk_plan(chunk_plan_path)
                        if verbose:
                            disp.info(f"Loaded chunk plan: {len(_chunk_plan)} chunks from {chunk_plan_path}")
                    else:
                        _chunk_plan, _options_info = build_chunk_plan(
                            expanded_taxids=expanded_taxids,
                            nodes_path=nodes_path,
                            chunks_dir=_chunks_dir,
                            available_gb=_avail_gb,
                            threads=threads,
                            names_path=names_path,
                            force_rank=chunked_db_rank,
                        )
                        # Interactive menu when rank not forced and we have options
                        if not chunked_db_rank and _options_info.get("options"):
                            _sel_idx = show_chunk_options_menu(
                                _options_info,
                                yes=yes,
                                timeout_sec=chunk_timeout_sec,
                                n_expanded=n_expanded,
                                n_seeds=len(raw_taxids),
                            )
                            _sel_opt = _options_info["options"][_sel_idx]
                            # Re-build plan if user picked a different rank
                            auto_rank = _chunk_plan[0].chunk_id.split("_")[0] if _chunk_plan else ""
                            if _sel_opt["rank"] != auto_rank:
                                _chunk_plan, _ = build_chunk_plan(
                                    expanded_taxids=expanded_taxids,
                                    nodes_path=nodes_path,
                                    chunks_dir=_chunks_dir,
                                    available_gb=_avail_gb,
                                    threads=threads,
                                    names_path=names_path,
                                    force_rank=_sel_opt["rank"],
                                )
                        save_chunk_plan(_chunk_plan, chunk_plan_path)
                        if verbose:
                            disp.info(f"Chunk plan saved: {len(_chunk_plan)} chunk(s) → {chunk_plan_path}")

                    # Pre-compute per-taxon kingdom map so each taxon gets the
                    # appropriate reference type selection (plants→cp/mt only,
                    # animals→mt only, fungi→ITS-primary, etc.).
                    _taxon_kingdoms: Optional[Dict[str, str]] = None
                    if nodes_path:
                        _all_chunk_taxids: Set[str] = set()
                        for _cs in _chunk_plan:
                            _all_chunk_taxids.update(_cs.taxids)
                        _taxon_kingdoms = build_taxon_kingdom_map_from_nodes(
                            _all_chunk_taxids, nodes_path
                        )
                        if verbose:
                            from collections import Counter as _Counter
                            _kc = _Counter(_taxon_kingdoms.values())
                            disp.info(
                                "[build-db] Kingdom map: "
                                + ", ".join(f"{k}={v:,}" for k, v in sorted(_kc.items()))
                            )

                    # M10: _eff_max_seqs (above) was auto-computed ONCE from the
                    # whole run's BFS-expanded taxid count (n_expanded, often
                    # hundreds of thousands) via suggest_max_seqs_per_taxon(), which
                    # divides a fixed RAM budget by that count -- so a huge
                    # n_expanded yields a tiny per-taxon cap. build_chunk_plan()
                    # (above) already has its OWN independent per-chunk RAM-safety
                    # mechanism: it picks a partition rank specifically so the
                    # LARGEST chunk's estimated peak RAM fits within the same 40%
                    # budget. Applying the whole-run cap uniformly to every chunk
                    # gives small chunks (often the vast majority) no RAM benefit
                    # at all -- they were never going to approach that budget on
                    # their own -- while systematically thinning their reference
                    # coverage for no reason. Re-scale using the LARGEST chunk's
                    # own taxid count instead: since build_chunk_plan() already
                    # guarantees that chunk fits the RAM budget, the resulting cap
                    # is still RAM-safe for every chunk (the largest is the worst
                    # case) but far less restrictive for smaller ones. Only
                    # recomputed when the user didn't pass an explicit
                    # --max-seqs-per-taxon (mirrors the same "auto-suggest only
                    # when unset" gate used for _eff_max_seqs itself, above).
                    _eff_max_seqs_chunked = _eff_max_seqs
                    if max_seqs_per_taxon is None and _chunk_plan:
                        from .builddb import suggest_max_seqs_per_taxon as _suggest_per_chunk
                        _max_chunk_taxids = max(len(_cs.taxids) for _cs in _chunk_plan)
                        if _max_chunk_taxids > 0:
                            _eff_max_seqs_chunked = _suggest_per_chunk(_max_chunk_taxids, _avail_gb)
                            if verbose and _eff_max_seqs_chunked is not None:
                                disp.info(
                                    f"Memory auto-cap (per-chunk): {_avail_gb:.0f} GB available, "
                                    f"largest chunk {_max_chunk_taxids:,} taxids → "
                                    f"max {_eff_max_seqs_chunked:,} seqs/taxon "
                                    f"(override with --max-seqs-per-taxon)"
                                )

                    _build_chunked_db(
                        _chunk_plan,
                        blast_db_dir=str(blast_db_dir),
                        threads=threads,
                        parallel_chunks=parallel_chunks,
                        verbose=verbose,
                        max_seqs_per_taxon=_eff_max_seqs_chunked,
                        # Previously hardcoded to (_from == 2) -- meant *every*
                        # `--from-stage build-db` invocation unconditionally forced
                        # every chunk to fully re-extract+re-index from scratch, even
                        # when a chunk's index (or, with the extraction-marker feature
                        # in _build_one_chunk, its already-extracted+filtered FASTA)
                        # already existed and was reusable. That's what "--from-stage
                        # build-db" is FOR (resuming at this stage) -- forcing a full
                        # rebuild is what `skip_build_if_exists=False` (--no wiring of
                        # --skip-build-db) already means, tested by
                        # test_force_rebuild_ignores_existing_db_when_skip_build_if_exists_false
                        # in test_batch.py for the sibling _build_shared_db path. Tying
                        # force_rebuild to that same flag instead makes both paths
                        # consistent and lets --from-stage build-db actually resume.
                        force_rebuild=(not skip_build_if_exists),
                        custom_ref_fastas=custom_ref_fastas or [],
                        min_seq_length=min_ref_length,
                        ref_mode=ref_mode,
                        nt_index_path=nt_index_path,
                        dark_taxids_tsv=_dirs.align_dir / "dark_taxids.tsv",
                        dedup_similarity=dedup_similarity,
                        taxon_kingdoms=_taxon_kingdoms,
                        mask_cp_ir=(_taxon_kingdoms is not None),
                    )
                    _dark_tsv = _dirs.align_dir / "dark_taxids.tsv"
                    if _dark_tsv.exists() and _dark_tsv.stat().st_size > 0:
                        _n_dark = sum(1 for _l in open(_dark_tsv, encoding="utf-8") if _l.strip() and not _l.startswith("taxid"))
                        if verbose:
                            disp.info(
                                f"[build-db] Dark taxids: {_n_dark} taxid(s) had no qualifying sequences "
                                f"in the reference DB.\n"
                                f"           These reads will be assigned to the nearest represented ancestor.\n"
                                f"           List: {_dark_tsv}"
                            )
                    result["chunk_plan"] = str(chunk_plan_path)
                    result["n_chunks"] = len(_chunk_plan)
                    _uq_chunk_plan = _chunk_plan  # pass to UniqWeight block
                else:
                    # Single monolithic DB path
                    _chunk_plan = None
                    if fasta_path.exists() and _eff_max_seqs is None:
                        from .builddb import (
                            available_memory_gb, memory_preflight_prompt,
                        )
                        _fasta_bytes = fasta_path.stat().st_size
                        _avail_gb = available_memory_gb()
                        _choice = memory_preflight_prompt(
                            fasta_size_bytes=_fasta_bytes,
                            available_gb=_avail_gb,
                            n_taxids=n_expanded,
                            threads=threads,
                            yes=yes,
                        )
                        if _choice == 0:
                            raise RuntimeError("Aborted by user at memory pre-flight check.")
                        elif _choice != -1 and _choice is not None:
                            from .builddb import _downsample_fasta_by_taxon
                            _tmp = fasta_path.with_suffix(".precap.tmp")
                            fasta_path.rename(_tmp)
                            n_nt_sequences = _downsample_fasta_by_taxon(
                                _tmp, fasta_path, _choice, verbose=True
                            )
                            if verbose:
                                disp.info(
                                    f"Applied cap: {_choice:,} seqs/taxon → "
                                    f"{fasta_path.stat().st_size / 1024**3:.1f} GB FASTA"
                                )
                    build_last_db(
                        input_fasta=fasta_path,
                        output_prefix=last_db_prefix,
                        threads=threads,
                        verbose=False,
                    )
                    _uq_fasta_path = fasta_path  # pass to UniqWeight block
            finally:
                builddb_log.removeHandler(handler)

        with open(build_log, "a", encoding="utf-8") as f:
            f.write(log_buf.getvalue())

        taxid_cache.parent.mkdir(parents=True, exist_ok=True)
        taxid_cache.write_text("\n".join(sorted(raw_taxids)) + "\n", encoding="utf-8")

        result["taxids_expanded"] = n_expanded
        result["n_sequences"] = n_nt_sequences + n_custom_sequences
        if verbose:
            lines = [
                f"Seed taxids:      {len(raw_taxids):,}",
                f"After expansion:  {n_expanded:,}",
            ]
            if blast_db_dir:
                lines.append(f"NT sequences:     {n_nt_sequences:,}")
            if custom_ref_fastas:
                lines.append(f"Custom seqs:      {n_custom_sequences:,}")
            lines += [
                f"Total sequences:  {n_nt_sequences + n_custom_sequences:,}",
                f"LAST DB prefix:   {last_db_prefix}",
                f"Log:              {build_log}",
            ]
            disp.stage_done(stage, "Building subset LAST database", lines)

    result["last_db_prefix"] = str(last_db_prefix)

    # ── Auto-build UniqWeight index from subset FASTA ──────────────────────────
    # Builds once per DB (or on --from-stage build-db) from the curated reference
    # FASTA so that mean_hit_uniqueness is populated without needing a pre-built index.
    # Uses _uq_chunk_plan / _uq_fasta_path set by the build-db stage to avoid
    # re-reading chunk_plan.json a second time.
    if not no_uniweight and not uniqueness_index and _from <= 3:
        _uq_path = last_db_prefix.parent / (last_db_prefix.name + ".uniqueness.db")
        _should_build_uq = (not _uq_path.exists()) or (_from == 2)
        if _should_build_uq:
            from .builddb import (
                build_uniqueness_index as _build_uq_index,
                extract_uniweight_scope as _extract_scope,
                _available_ram_gb,
            )
            # Assemble the source FASTA (merged chunks or the curated subset), then
            # scope it to <=300 kb refs and build the order-diversity index with an
            # OOM-safe (sharded) build — never skip, never subsample.
            _src_fa: Optional[Path] = None
            _cleanup_src = False
            if _uq_chunk_plan is not None:
                _chunks_dir = last_db_prefix.parent / "chunks"
                _chunk_fas = [
                    _chunks_dir / cs.chunk_id / f"{cs.chunk_id}.extracted.fa"
                    for cs in _uq_chunk_plan
                    if (_chunks_dir / cs.chunk_id / f"{cs.chunk_id}.extracted.fa").exists()
                ]
                if _chunk_fas:
                    _src_fa = _uq_path.with_suffix(".merge_tmp.fa")
                    _cleanup_src = True
                    with open(_src_fa, "wb") as _mout:
                        for _cfa in _chunk_fas:
                            with open(_cfa, "rb") as _cin:
                                shutil.copyfileobj(_cin, _mout)
            elif _uq_fasta_path is not None and _uq_fasta_path.exists() and _uq_fasta_path.stat().st_size > 0:
                _src_fa = _uq_fasta_path
            if _src_fa is not None:
                _scope_fa = _uq_path.with_suffix(".uq_scope.fa")
                try:
                    _n_in, _n_out, _scope_bytes = _extract_scope(_src_fa, _scope_fa)
                    if verbose:
                        disp.info(
                            f"[UniqWeight] scope: {_n_out:,}/{_n_in:,} refs <=300 kb "
                            f"({_scope_bytes / (1024 ** 3):.2f} GB) -> order-diversity"
                        )
                    if _n_out > 0:
                        _budget_gb = max(1.0, _available_ram_gb() * 0.60)
                        _build_uq_index(
                            _scope_fa, _uq_path,
                            nodes_path=nodes_path,
                            diversity_rank="order",
                            max_ram_gb=_budget_gb,
                            verbose=verbose,
                        )
                    elif verbose:
                        disp.info("[UniqWeight] scope empty (no refs <=300 kb) — no index built.")
                finally:
                    _scope_fa.unlink(missing_ok=True)
                    if _cleanup_src:
                        _src_fa.unlink(missing_ok=True)
        if _uq_path.exists():
            uniqueness_index = _uq_path
            if verbose:
                _uq_mb = _uq_path.stat().st_size / 1e6
                _action = "built" if _should_build_uq else "reused"
                disp.info(f"[UniqWeight] Index {_action}: {_uq_path.name} ({_uq_mb:.0f} MB)")

    # ── STAGE: LAST alignment ────────────────────────────────────────────────
    # Pre-resolve MAF path (used by both alignment stage and classification)
    aligned = _override_maf or _dirs.maf_path
    align_workdir = _dirs.align_work
    # batch.py's merged-replicate (.fltmerge) logic reads this back from the
    # returned result dict (result["maf_path"]) to find each completed sample's
    # MAF for merge_mafs() -- this key must actually be set here, not only
    # written into the separate pipeline_runtime.json snapshot
    # (_pipeline_config["maf_path"], below), which batch.py never reads.
    # Omitting it would silently leave every merged-replicate group's
    # maf_paths_for_group list empty, so the `< 2` check would always fire and
    # no group would ever actually merge via `fillet batch`, regardless of how
    # many samples in it completed successfully.
    result["maf_path"] = str(aligned)

    if _from <= 3:
        stage += 1

    # Chunked alignment: use chunk_plan.json if present and chunked_db enabled.
    _chunk_plan_path = last_db_prefix.parent / "chunk_plan.json"
    _use_chunked_align = chunked_db and _chunk_plan_path.exists()

    # Optional (--prewarm-last-db): read the LAST database into the page cache in the background
    # while lastal starts. Never raises; it is stopped when the alignment ends.
    _prewarm_thread = None
    if _from != 4 and prewarm_last_db and str(prewarm_last_db).lower() != "off":
        from .dbcache import start_prewarm
        _prewarm_thread = start_prewarm(prewarm_last_db, str(last_db_prefix),
                                        log=(disp.info if verbose else (lambda _t: None)))

    if _from == 4:
        # Alignment skipped — MAF already validated above
        result["align_resumed"] = "skipped"
        if verbose:
            disp.info(f"Alignment skipped (--from-stage classify): using {aligned}")
    elif _use_chunked_align:
        from .builddb import load_chunk_plan, align_chunked, merge_chunked_mafs
        _loaded_chunk_plan = load_chunk_plan(_chunk_plan_path)

        if stage_callback:
            stage_callback("aligning (lastal)")
        if verbose:
            disp.stage_start(stage, f"LAST alignment — chunked ({len(_loaded_chunk_plan)} DB(s))")
            disp.info(f"Query:         {query}")
            disp.info(f"Chunk MAFs:    {align_workdir / 'chunk_mafs'}")
            print(flush=True)

        chunk_maf_paths = align_chunked(
            plan=_loaded_chunk_plan,
            query_fasta=Path(query),
            outdir=align_workdir,
            threads=threads,
            parallel_chunks=parallel_chunks,
            last_train_file=str(last_train_file) if last_train_file else None,
            last_min_score=last_min_score,
            last_m=last_m,
            last_whole_read=last_whole_read,
            evalue=evalue,
            max_target_seqs=max_target_seqs,
            chunk_size=chunk_size,
            resume=resume,
            keep_chunk_mafs=keep_chunk_mafs,
            verbose=verbose,
            live_display_active=(stage_callback is not None),
        )

        if verbose:
            disp.info(f"Merging {len(chunk_maf_paths)} chunk MAF(s) -> {aligned}")

        n_blocks = merge_chunked_mafs(
            chunk_maf_paths=chunk_maf_paths,
            output_maf=aligned,
            max_target_seqs=max_target_seqs,
            verbose=verbose,
        )

        result["align_chunks"] = len(chunk_maf_paths)
        result["align_resumed"] = 0
        result["align_blocks"] = n_blocks
        if verbose:
            disp.stage_done(stage, "LAST alignment — chunked", [
                f"Chunk MAFs:  {len(chunk_maf_paths):,}",
                f"Blocks kept: {n_blocks:,}",
                f"Output:      {aligned}",
            ])

    else:
        if stage_callback:
            stage_callback("aligning (lastal)")
        if verbose:
            disp.stage_start(stage, "LAST alignment (MAF, multi-threaded)")
            disp.info(f"LAST DB:       {last_db_prefix}  (single-volume — true -P{last_threads or threads} threading)")
            if last_train_file:
                disp.info(f"Training file: {last_train_file}")
            disp.info(f"Output:        {aligned}")
            disp.info(f"Chunk size:    {chunk_size:,} reads  |  Resume: {resume}")
            print(flush=True)

        align_result = run_chunked_alignment(
            aligner="last",
            query=query,
            output=aligned,
            workdir=align_workdir,
            last_db_prefix=str(last_db_prefix),
            last_train_file=str(last_train_file) if last_train_file else None,
            last_min_score=last_min_score,
            last_m=last_m,
            last_whole_read=last_whole_read,
            last_threads=last_threads or threads,
            threads=threads,
            evalue=evalue,
            max_target_seqs=max_target_seqs,
            max_hsps=max_hsps,
            chunk_size=chunk_size,
            resume=resume,
            last_output_format="maf",
            verbose=verbose,
            live_display_active=(stage_callback is not None),
            stage_callback=stage_callback,
        )

        result["align_chunks"] = align_result.chunks_total
        result["align_resumed"] = align_result.resumed_chunks
        if verbose:
            disp.stage_done(stage, "LAST alignment (MAF, multi-threaded)", [
                f"Chunks:    {align_result.chunks_total:,}  (resumed: {align_result.resumed_chunks:,})",
                f"Output:    {aligned}",
            ])

    if _prewarm_thread is not None:
        _prewarm_thread.stop(5.0)

    # ── STAGE: RELIC-LCA classification ──────────────────────────────────────
    stage += 1
    if stage_callback:
        stage_callback("classifying (RELIC-LCA)")
    if verbose:
        disp.stage_start(stage, "RELIC-LCA classification")
        print(flush=True)

    from .cli import cmd_classify, QUICK_LCA_FLAGS

    classify_args = argparse.Namespace(
        input=[str(aligned)],
        sample_id=[sample_id],
        columns=None,
        query_fasta=[str(query)],
        acc2taxid=None,
        nodes=str(nodes_path) if not taxonomy_tsv else None,
        names=names_path,
        taxonomy_tsv=taxonomy_tsv,
        root_taxid=root_taxid,
        sample_sheet=sample_sheet,
        regional_taxa=str(regional_taxa_override) if regional_taxa_override is not None else regional_taxa,
        contaminants_file=None,
        palynology_table=None,
        fossil_table=None,
        depth_file=None,
        reroute_taxids=[],
        config=config,
        outdir=str(outdir),
        # Per-sample downstream analysis outputs (damage plots, supplementary
        # report, sim/deconv TSVs) land here instead of the bare outdir --
        # read_assignments/taxon_summary/viewer/.fillet stay put (see
        # cmd_classify's analyses_outdir handling in cli.py).
        analyses_outdir=str(_sample_analyses_dir),
        defer_combined_exports=defer_combined_exports,
        prefix=sample_id,
        max_viewer_reads=max_viewer_reads,
        no_viewer=no_viewer,
        sqlite_viewer=sqlite_viewer,
        verbose=verbose,
        em_iterations=em_iterations,
        emit_unaligned_reads=emit_unaligned_reads,
        dirichlet_alpha=dirichlet_alpha,
        damage_weight=damage_weight,
        no_deconvolve=no_deconvolve,
        no_supplementary_report=no_supplementary_report,
        simulation=simulation,
        sim_nt_index=sim_nt_index,
        sim_manifest=sim_manifest,
        sim_min_resolution_fraction=sim_min_resolution_fraction,
        sim_dedup_dropped_path=sim_dedup_dropped_path or prep_stats.get("dedup_dropped_path"),
        sim_metadata_file=sim_metadata_file,
        sim_strict=sim_strict,
        no_damage_plots=no_damage_plots,
        damage_plots_top_n=damage_plots_top_n,
        damage_plots_max_tier=damage_plots_max_tier,
        mini_db=use_mini_db,
        threads=threads,
        max_clade_seqs_per_taxon=max_clade_seqs_per_taxon,
        max_clade_db_mb=max_clade_db_mb,
        mini_db_timeout_min=mini_db_timeout_min,
        max_parallel_mini_dbs=max_parallel_mini_dbs,
        blast_db_dir=str(blast_db_dir) if blast_db_dir else None,
        nt_index=str(nt_index_path) if nt_index_path else None,
        mode=mode,
        uniqueness_index=str(uniqueness_index) if uniqueness_index else None,
        no_uniweight=no_uniweight,
        last_db_prefix=str(last_db_prefix) if last_db_prefix else None,
        barcode_index_path=str(_barcode_index_path) if _barcode_index_path else None,
        # stage_callback is only ever supplied by fillet batch's run_pipeline
        # (via _bench_stage_cb), which means a LiveBatchDisplay footer is
        # already rendering per-sample read-count/rate progress for this exact
        # classification stage. Tell cmd_classify's _progress_groups() so it
        # doesn't ALSO flood stderr with the same information every 50k reads
        # -- redundant noise that also races the footer's direct-tty writes
        # (see LiveBatchDisplay._draw_footer's resize-notice comment).
        live_display_active=(stage_callback is not None),
    )
    # Inject per-sample fossil support so cmd_classify can skip file-based loading.
    if fossil_taxa_override is not None:
        classify_args.__fossil_taxa_override__ = fossil_taxa_override
        classify_args.__fos_evidence_texts_override__ = fos_evidence_texts_override or []
    # Inject per-sample UDG treatment so cmd_classify can thread it into
    # classify_groups_with_em()/summarize_assignments() -- always set (never
    # conditional), since "none" is itself the valid default value, not merely
    # "not supplied" (see udg_treatment parameter docstring above).
    classify_args.__udg_treatment_override__ = udg_treatment
    # Alignment mode of the MAF being classified (whole-read lastal -T 1 vs local
    # -T 0): cmd_classify picks the composite-v2 damage anchor
    # ([summary] composite_v2_damage_anchor_whole_read vs composite_v2_damage_anchor)
    # from it, because whole-read alignment reports pooled terminal damage rates
    # ~4x those of local alignment and saturates the gate's damage term otherwise.
    classify_args.__last_whole_read__ = bool(last_whole_read)
    # Real post-preprocessing input read count for THIS sample -- feeds
    # reads_per_million's denominator so it reflects the true input
    # population rather than silently falling back to a count of assignment
    # rows (which undercounts whenever any input read never produced a
    # single LAST alignment block; see simulation.py's matching
    # n_never_aligned fix for the same root cause on the recall/TAS side).
    # `prep_stats` stays {} whenever Stage 0 was skipped (a caller -- e.g.
    # fillet batch's shared-DB path -- already ran its own preprocessing and
    # supplies the count directly via *after_dedup_override* instead, mirroring
    # how *sim_dedup_dropped_path* is threaded through the same call chain).
    _after_dedup = after_dedup_override if after_dedup_override is not None else prep_stats.get("after_dedup")
    if _after_dedup:
        classify_args.__sample_depths_override__ = {sample_id: _after_dedup}
    # Apply LCA overrides from the caller (e.g. CLI flags passed through cmd_metagenome).
    # Values not in lca_overrides (or None values) fall back to config/TOML defaults.
    _overrides = lca_overrides or {}
    for _flag, _section, key, _caster in QUICK_LCA_FLAGS:
        setattr(classify_args, key, _overrides.get(key, None))
    # Boolean flags that live outside QUICK_LCA_FLAGS (handled by apply_config_overrides).
    # W77: where this library's damage_mode came from (record only; read by cmd_classify's antiquity record).
    classify_args.__damage_mode_source__ = _overrides.get("_damage_mode_source")
    classify_args.suppress_unclassified_nodes = bool(_overrides.get("suppress_unclassified_nodes", False))
    classify_args.cross_clade_graduated_off = bool(_overrides.get("cross_clade_graduated_off", False))
    classify_args.t1_guard_off = bool(_overrides.get("t1_guard_off", False))
    if pooled_blanks:
        classify_args.__pooled_blanks__ = list(pooled_blanks)
        result["pooled_blanks"] = [str(b["sample_id"]) for b in pooled_blanks]

    cmd_classify(classify_args)
    # --simulation-strict at scoring time: cmd_classify finished writing every
    # output (and the .fillet) and recorded the failure instead of aborting.
    # Carried on the result so the caller (run_pipeline) can finish every other
    # sample and exit non-zero at the END of the run.
    _sim_strict_failure = getattr(classify_args, "__sim_strict_failure__", None)
    if _sim_strict_failure:
        result["simulation_strict_failure"] = str(_sim_strict_failure)

    # cmd_classify writes the .fillet flat in outdir; if it landed there instead of
    # Libraries/, move it so the v0.9 directory structure is correct.
    _flat_fillet = outdir / f"{sample_id}.fillet"
    if _flat_fillet.exists() and not _dirs.fillet_path.exists():
        _dirs.lib_dir.mkdir(parents=True, exist_ok=True)
        _move_fillet_with_sidecars(_flat_fillet, _dirs.fillet_path)

    sqlite_path = _dirs.fillet_path
    result["sqlite_path"] = str(sqlite_path) if sqlite_path.exists() else None
    result["fillet_path"] = result["sqlite_path"]  # alias with new name

    # Write pipeline provenance into the .fillet database
    if sqlite_path.exists():
        try:
            from .viewer_sqlite import write_pipeline_params
            from .cli import QUICK_LCA_FLAGS
            from .config import load_config as _load_config
            import time as _time
            _params: Dict[str, object] = {
                "fillet_version": __import__("fillet").__version__,
                "run_timestamp": _time.strftime("%Y-%m-%dT%H:%M:%S"),
                "sample_id": sample_id,
                # Which composite_authenticity field is the "official"/gating one
                # (TaxonSummary.composite_authenticity == v1, .composite_authenticity_v2
                # == v2, reporting-only unless composite_version="hybrid" -- see
                # relic_lca.py's filter-gate comment). Consumers (GUI RELIC C/A display,
                # filters, offline analysis) must branch on THIS field, never on
                # whether composite_authenticity_v2 happens to be populated.
                # Read from the real run's own classify_args (was hardcoded "1" before
                # Cluster 6 added real composite_version wiring -- found during Cluster
                # 6's final review: the hardcoded value silently lied about which mode
                # actually gated a "hybrid" run's output, while min_composite_
                # authenticity_v2 WAS correctly recorded alongside it via the
                # QUICK_LCA_FLAGS loop below, producing an internally inconsistent
                # provenance record). Without the flag the classifier takes the value
                # from default_config.toml merged with --config, so record that same
                # value: a hardcoded fallback would misstate the gate, and a later stage
                # merge would inherit the misstated value as an explicit setting.
                "composite_version": str(
                    getattr(classify_args, "composite_version", None)
                    or _load_config(config).get("summary", {}).get(
                        "composite_version", "hybrid_above_genus")
                ),
                "nodes_path": str(nodes_path or ""),
                "names_path": str(names_path or ""),
                "blast_db_dir": str(blast_db_dir or ""),
                "last_db_prefix": str(last_db_prefix),
                "evalue": str(evalue),
                "em_iterations": str(em_iterations),
                "root_taxid": str(root_taxid),
                "from_stage": str(from_stage or ""),
                "kraken_db": str(kraken_db or ""),
                # LAST alignment settings
                # Read from this function's own arguments: classify_args never
                # carries the alignment/reference settings, so they used to be
                # recorded blank, which made a later merge unable to inherit them.
                "last_min_score": str(last_min_score) if last_min_score is not None else "",
                "last_m": str(last_m) if last_m is not None else "",
                # Alignment mode: True = whole-read (lastal -T 1, default),
                # False = local alignment (-T 0, what earlier v1 runs used).
                "last_whole_read": str(bool(last_whole_read)),
                # Display-only run context for the RELIC spider chart (read by
                # authenticity_spokes.context_from_pipeline_params): the UDG
                # library treatment and the blank/negative-control sample ids
                # ("" = the run has no blank, so Blank ctrl is N/A).
                "udg_treatment": str(udg_treatment or "none"),
                "negative_samples": ",".join(_negative_samples_for_params(sample_sheet)),
                "last_train_file": str(last_train_file or ""),
                "mode": str(getattr(classify_args, "mode", "") or ""),
                "ref_mode": str(ref_mode or ""),
                "ref_scope": str(ref_scope or ""),
                "max_hsps": str(max_hsps),
                "max_target_seqs": str(max_target_seqs),
                "dedup_similarity": str(dedup_similarity),
                "curate_refs": str(bool(curate_refs)),
                "max_ref_n_fraction": str(max_ref_n_fraction),
                "min_ref_length": str(min_ref_length),
                "screener": str(screener or ""),
                "min_kraken_reads": str(min_kraken_reads),
                "min_kraken_unique_kmers": str(min_kraken_unique_kmers),
                "max_kraken_dup_rate": str(max_kraken_dup_rate) if max_kraken_dup_rate is not None else "",
                "config_path": str(config or ""),
                "config_sha256": _file_sha256(config),
                # Soft caps / algorithmic flags
                "cross_clade_graduated": str(not bool(getattr(classify_args, "cross_clade_graduated_off", False))),
                "genus_soft_cap_tbf": str(getattr(classify_args, "genus_soft_cap_tbf", "") or ""),
                "max_hits_per_genus": str(getattr(classify_args, "max_hits_per_genus", "") or ""),
                "damage_mode": str(getattr(classify_args, "damage_mode", "") or ""),
                "regional_prior": str(getattr(classify_args, "regional_prior", "") or ""),
                "regional_taxa": str(getattr(classify_args, "regional_taxa", "") or ""),
                # Self-describes which population reads_per_million was divided
                # by for this file -- "input_reads" (the real post-dedup count,
                # via __sample_depths_override__/--depth-file) or
                # "assignment_rows" (the pre-existing fallback, a silent
                # undercount whenever any input read never produced a single
                # LAST alignment block). Lets a downstream consumer comparing
                # RPM across files (e.g. an offline re-score population mixing
                # pre- and post-fix outputs) detect a denominator mismatch
                # instead of silently comparing two different things.
                "rpm_denominator": (
                    "input_reads" if getattr(classify_args, "__sample_depths_override__", None)
                    or getattr(classify_args, "depth_file", None) else "assignment_rows"
                ),
            }
            # All QUICK_LCA_FLAGS — stores the explicitly-set value or empty string for default
            for _flag, _section, _key, _caster in QUICK_LCA_FLAGS:
                if _key not in _params:
                    val = getattr(classify_args, _key, None)
                    _params[_key] = str(val) if val is not None else ""
            # Effective evidence-tier config ([authenticity] tier_scheme + thresholds, the T0
            # [summary] keys) so popups/tooltips can quote the thresholds this run really used.
            from .evidence_tier import tier_params_for_record as _tier_params
            _params.update(_tier_params(_load_config(config)))
            if pooled_blanks:
                # Only present when blank libraries were pooled in (absent otherwise: unchanged records).
                _params["pooled_blanks"] = ",".join(str(b["sample_id"]) for b in pooled_blanks)
            if result.get("simulation_strict_failure"):
                # Only present when --simulation-strict failed at scoring time.
                _params["simulation_strict_failure"] = str(result["simulation_strict_failure"])
            write_pipeline_params(sqlite_path, "classify", _params)
        except Exception:
            pass  # non-fatal

    # Parse classify output for BatchStats
    assign_path = _sample_analyses_dir / f"{sample_id}.read_assignments.tsv"
    if assign_path.exists():
        import csv as _csv
        reads_assigned = reads_unassigned = reads_with_damage = 0
        damage_scores: List[float] = []
        assigned_taxids: Set[str] = set()
        with assign_path.open("r", encoding="utf-8") as _fh:
            for row in _csv.DictReader(_fh, delimiter="\t"):
                if row.get("assigned_taxid", "0") not in ("0", ""):
                    reads_assigned += 1
                    assigned_taxids.add(row["assigned_taxid"])
                else:
                    reads_unassigned += 1
                ds = float(row.get("damage_score") or 0)
                if ds > 0:
                    reads_with_damage += 1
                    damage_scores.append(ds)
        total_reads = reads_assigned + reads_unassigned
        result["reads_assigned"] = reads_assigned
        result["reads_unassigned"] = reads_unassigned
        result["pct_assigned"] = 100.0 * reads_assigned / max(1, total_reads)
        result["taxa_with_reads"] = len(assigned_taxids)
        result["reads_with_damage"] = reads_with_damage
        result["mean_damage_score"] = sum(damage_scores) / len(damage_scores) if damage_scores else 0.0

    # Classification-only entry (from_stage=classify / a pre-preprocessed
    # --query): Stage 0 never ran in this process, so preprocess_stats is {}.
    # That left pipeline_summary.json / read_fate_summary without an input-read
    # count (every report percentage "N/A -- no input-read count available").
    # Fall back to the stats left on disk by the earlier preprocessing run,
    # then to the caller-supplied post-dedup count.
    if not result.get("preprocess_stats"):
        _fb_prep: Dict[str, Any] = {}
        try:
            _fb_prep = reconstruct_preprocess_stats_from_disk(_dirs.prep_dir, sample_id)
        except Exception:
            _fb_prep = {}
        if not _fb_prep and after_dedup_override:
            _fb_prep = {"after_dedup": after_dedup_override}
        if _fb_prep:
            result["preprocess_stats"] = _fb_prep
            result["preprocess_stats_source"] = "reconstructed_from_disk"

    # ── Write pipeline_summary.json (incl. read-stage reconciliation) ───────
    try:
        from .read_fate import build_pipeline_summary
        import csv as _csv2
        _classify_counts: Dict[str, int] = {}
        _n_assignment_rows = 0
        _assign_path2 = _sample_analyses_dir / f"{sample_id}.read_assignments.tsv"
        if _assign_path2.exists():
            from .read_fate import _status_to_fate
            with _assign_path2.open("r", encoding="utf-8") as _fh2:
                for _row2 in _csv2.DictReader(_fh2, delimiter="\t"):
                    _fate = _status_to_fate(_row2.get("status", "") or "")
                    _classify_counts[_fate] = _classify_counts.get(_fate, 0) + 1
                    _n_assignment_rows += 1
        # n_maf_reads: distinct reads with >=1 LAST alignment block, regardless
        # of taxid resolution -- cheap enough to always compute (one more
        # linear pass, same style as the read_assignments.tsv passes above)
        # and it's what makes the zero-alignment gap measurable per-run.
        _n_maf_reads: Optional[int] = None
        _maf_for_reconcile = result.get("maf_path")
        if _maf_for_reconcile and Path(_maf_for_reconcile).exists():
            from .io import iter_maf_query_ids
            _n_maf_reads = len(set(iter_maf_query_ids(_maf_for_reconcile)))
        _ps_dict = build_pipeline_summary(
            sample_id=sample_id,
            preprocess_stats=result.get("preprocess_stats"),
            screen_stats={
                "taxids_from_screener": result.get("taxids_from_screener"),
                "screener_unclassified_fraction": result.get("screener_unclassified_fraction"),
            },
            classify_counts=_classify_counts,
            n_assignment_rows=_n_assignment_rows,
            n_maf_reads=_n_maf_reads,
        )
        if result.get("simulation_strict_failure"):
            _ps_dict["simulation_strict_failure"] = str(result["simulation_strict_failure"])
        _ps_path = _dirs.run_dir / "pipeline_summary.json"
        _ps_path.parent.mkdir(parents=True, exist_ok=True)
        _ps_path.write_text(json.dumps(_ps_dict, indent=2, default=str), encoding="utf-8")
        result["pipeline_summary_path"] = str(_ps_path)
        result["read_stage_reconciliation"] = _ps_dict.get("reconciliation")
    except Exception:
        pass  # non-fatal

    # ── Write read_fate_summary to SQLite ───────────────────────────────────
    if sqlite_path.exists():
        try:
            from .read_fate import fate_counts_from_assignments as _fca
            from .viewer_sqlite import write_read_fate_summary as _wrf
            import csv as _csv3
            _assign_path3 = _sample_analyses_dir / f"{sample_id}.read_assignments.tsv"
            if _assign_path3.exists():
                _fake_assignments: list = []
                class _FakeAssign:
                    __slots__ = ("sample_id", "status")
                    def __init__(self, s, st): self.sample_id = s; self.status = st
                with _assign_path3.open("r", encoding="utf-8") as _fh3:
                    for _row3 in _csv3.DictReader(_fh3, delimiter="\t"):
                        _fake_assignments.append(_FakeAssign(sample_id, _row3.get("status", "") or ""))
                _fate_counts = _fca(
                    _fake_assignments,
                    preprocess_stats=result.get("preprocess_stats"),
                    screen_stats={
                        "taxids_from_screener": result.get("taxids_from_screener"),
                        "screener_unclassified_fraction": result.get("screener_unclassified_fraction"),
                    },
                )
                _wrf(sqlite_path, _fate_counts)
        except Exception:
            pass  # non-fatal

        # ── Write filter_removals sidecar (if any hard taxon-level filter fired) ──
        try:
            import csv as _csv4
            from .viewer_sqlite import write_filter_removals as _wfr
            _removals_path = _sample_analyses_dir / f"{sample_id}.filter_removals.tsv"
            if _removals_path.exists():
                with _removals_path.open("r", encoding="utf-8") as _fh4:
                    _removal_rows = list(_csv4.DictReader(_fh4, delimiter="\t"))
                _wfr(sqlite_path, _removal_rows)
        except Exception:
            pass  # non-fatal

        # ── Reconcile read_fate_summary's classification counts (write time) ──
        # Must run AFTER both blocks above: it needs read_fate_summary's raw
        # counts (just written) and the filter_removals SQL table (just
        # populated, if any hard filter fired) to correctly move
        # filtered-taxon/contaminant-flagged reads out of "assigned" and into
        # excluded_by_filter/contamination_flagged. Doing this ONCE here,
        # instead of on every later read_fate_from_sqlite() call, is what
        # keeps `fillet read-fate`/the GUI panel/batch_display.py's
        # per-.fillet scan fast -- see reconcile_and_persist_classification_
        # fates()'s docstring in read_fate.py for the measured cost this
        # avoids.
        try:
            from .read_fate import reconcile_and_persist_classification_fates as _rpcf
            _rpcf(sqlite_path, sample_id)
        except Exception:
            pass  # non-fatal

        # ── Write read_stage_reconciliation ─────────────────────────────────
        try:
            from .viewer_sqlite import write_read_stage_reconciliation as _wrsr
            _reconciliation = result.get("read_stage_reconciliation")
            if _reconciliation:
                _wrsr(sqlite_path, {sample_id: _reconciliation})
        except Exception:
            pass  # non-fatal

    # ── Build the read-fate ledger ───────────────────────────────────────────
    # Degrades gracefully like every block above: any missing input (no
    # assignments yet, preprocessing tracking wasn't on, etc.) just yields
    # fewer/blanker rows, never a crash (read-fate ledger plan Part 4, Phase 5).
    if read_ledger != "off":
        try:
            from .read_ledger import build_ledger, write_ledger, ledger_manifest
            from .viewer_sqlite import write_read_ledger_manifest as _wrlm

            def _existing(p: Path) -> Optional[Path]:
                return p if p.exists() else None

            _assign_path5 = _existing(_sample_analyses_dir / f"{sample_id}.read_assignments.tsv")
            _dedup_fasta_path = _existing(_dirs.prep_dir / f"{sample_id}.dedup.fasta")
            _removals_path5 = _existing(_sample_analyses_dir / f"{sample_id}.filter_removals.tsv")
            _origin_path5 = _existing(_dirs.prep_dir / f"{sample_id}.read_origin.tsv")
            _adapter_dropped5 = _existing(_dirs.prep_dir / f"{sample_id}.adapter_remnant_dropped.tsv")
            _dedup_dropped_tsv5 = _existing(_dirs.prep_dir / f"{sample_id}.dedup_dropped.tsv")
            _kraken_per_read = result.get("screen_per_read_path")
            _kraken_fmt = "kraken2" if (_kraken_per_read and "kraken2" in str(_kraken_per_read)) else "krakenuniq"
            _raw_taxids_for_ledger = result.get("raw_taxids")
            from .io import final_classifications_path as _final_cls_resolver
            _final_cls5 = _existing(_final_cls_resolver(_sample_analyses_dir, sample_id))

            _ledger_path = _sample_analyses_dir / f"{sample_id}.read_ledger.{read_ledger_format}"
            _ledger_manifest_path = _sample_analyses_dir / f"{sample_id}.read_ledger.manifest.json"
            if _dedup_fasta_path is not None and (_adapter_dropped5 is None or _dedup_dropped_tsv5 is None):
                # Classification-only entry (from_stage=classify / pre-preprocessed
                # query): the live adapter/dedup drop TSVs were never written in
                # this run. Recover the preprocessing drops from the intermediates
                # on disk (sequence-based split, see read_ledger.
                # reconstruct_preprocess_drops) instead of silently shipping a
                # ledger that lacks every dropped read.
                from .read_ledger import rebuild_ledger
                _ledger_manifest_dict = rebuild_ledger(
                    outdir, sample_id, tier=read_ledger, fmt=read_ledger_format,
                )
                _ledger_manifest_dict["reconciliation"] = result.get("read_stage_reconciliation")
                _ledger_path = Path(_ledger_manifest_dict["ledger_path"])
            else:
                _ledger_bstats: Dict[str, Any] = {}
                _ledger_rows = build_ledger(
                    sample_id,
                    assignments_tsv_path=_assign_path5,
                    dedup_fasta_path=_dedup_fasta_path,
                    filter_removals_path=_removals_path5,
                    origin_tsv_path=_origin_path5,
                    adapter_dropped_tsv_path=_adapter_dropped5,
                    dedup_dropped_tsv_path=_dedup_dropped_tsv5,
                    kraken_per_read_path=_kraken_per_read,
                    kraken_fmt=_kraken_fmt,
                    kraken_taxid_in_last_db=(_raw_taxids_for_ledger if isinstance(_raw_taxids_for_ledger, set) else None),
                    final_classifications_path=_final_cls5,
                    fastp_failed_path=_existing(_dirs.prep_dir / f"{sample_id}.fastp_failed.fastq.gz"),
                    ar2_discarded_path=_existing(_dirs.prep_dir / f"{sample_id}.discarded.gz"),
                    stats=_ledger_bstats,
                )
                _ledger_stats = write_ledger(_ledger_rows, _ledger_path, tier=read_ledger, fmt=read_ledger_format)
                _ledger_manifest_dict = ledger_manifest(
                    _ledger_path, read_ledger, _ledger_stats["n_rows"],
                    reconciliation=result.get("read_stage_reconciliation"),
                )
                _ledger_manifest_dict["fate_counts"] = _ledger_stats.get("fate_counts", {})
                _ledger_manifest_dict["warnings"] = list(_ledger_bstats.get("warnings", []))
            _ledger_manifest_path.write_text(
                json.dumps(_ledger_manifest_dict, indent=2, default=str), encoding="utf-8",
            )
            result["read_ledger_path"] = str(_ledger_path)
            result["read_ledger_manifest_path"] = str(_ledger_manifest_path)

            if sqlite_path.exists():
                _wrlm(sqlite_path, sample_id, _ledger_manifest_dict)
                if read_ledger_in_db:
                    from .viewer_sqlite import write_read_ledger as _wrl
                    _wrl(sqlite_path, sample_id, _ledger_path, tier=read_ledger)
        except Exception as _ledger_exc:
            # Non-fatal for the run, but never silent: the ledger is on by
            # default, so a failure to build it must be visible.
            result["read_ledger_error"] = f"{type(_ledger_exc).__name__}: {_ledger_exc}"
            if verbose:
                print(f"[Fillet] WARNING: read-fate ledger not written for {sample_id}: "
                      f"{result['read_ledger_error']}", file=sys.stderr)

    if verbose:
        disp.stage_done(stage, "RELIC-LCA classification", [
            f"Fillet viewer:  {sqlite_path}" if sqlite_path.exists() else "Classification complete.",
            f"Open with:      fillet gui {sqlite_path}" if sqlite_path.exists() else "",
        ])

        n_screener = result.get("taxids_from_screener")
        n_expanded = result.get("taxids_expanded")
        n_seq = result.get("n_sequences")
        n_assigned = result.get("reads_assigned")
        n_taxa = result.get("taxa_with_reads")
        mean_dmg = result.get("mean_damage_score")
        disp.pipeline_done([
            f"Screener taxa:    {n_screener:,}" if isinstance(n_screener, int) else "",
            f"Expanded taxids:  {n_expanded:,}" if isinstance(n_expanded, int) else "",
            f"Sequences in DB:  {n_seq:,}" if isinstance(n_seq, int) else "",
            f"Reads assigned:   {n_assigned:,}" if isinstance(n_assigned, int) else "",
            f"Taxa with reads:  {n_taxa:,}" if isinstance(n_taxa, int) else "",
            f"Mean damage:      {mean_dmg:.4f}" if isinstance(mean_dmg, float) else "",
            f"Fillet viewer:    {result.get('sqlite_path') or 'N/A'}",
        ])

    return result


@dataclass(frozen=True)
class AlignClassifyConfig:
    """The ~48 run_metagenome_pipeline() config params that are identical
    across every one of this project's per-sample align+classify call sites
    (run_pipeline's Phase 3 loop and legacy per-library loop in batch.py;
    run_batch_metagenome_pipeline's group-DB-build and Phase 3 _run_one in
    this file) -- built once per caller/run and passed by reference into
    run_sample_align_classify(), instead of each call site re-listing all 48
    kwargs independently. That triplication was a real drift risk -- config
    changes made at one call site silently failing to reach the others --
    not just verbose.

    Deliberately excludes params that genuinely vary per sample/invocation
    (query, sample_id, outdir, last_db_prefix, threads, last_threads, verbose,
    lca_overrides, from_stage, maf_path, taxid_file, skip_build_if_exists,
    sim_dedup_dropped_path, fossil_taxa_override, fos_evidence_texts_override,
    stage_callback) -- those stay explicit arguments on
    run_sample_align_classify() itself.
    """
    nodes_path: str | Path = None
    names_path: Optional[str] = None
    blast_db_dir: Optional[str | Path] = None
    custom_ref_taxid_map: Optional[str | Path] = None
    nt_index_path: Optional[str | Path] = None
    ref_scope: str = "all"
    ref_mode: str = "full"
    curate_refs: bool = True
    max_ref_n_fraction: float = 0.5
    dedup_similarity: float = 0.9
    last_train_file: Optional[str | Path] = None
    last_min_score: Optional[int] = None
    last_m: Optional[int] = None
    last_whole_read: bool = True
    max_hsps: int = 1
    evalue: str = "1e-5"
    max_target_seqs: int = 2000
    chunk_size: int = 50000
    resume: bool = True
    taxonomy_tsv: Optional[str] = None
    root_taxid: str = "1"
    sample_sheet: Optional[str] = None
    regional_taxa: Optional[str] = None
    config: Optional[str] = None
    em_iterations: int = 1
    emit_unaligned_reads: bool = False
    dirichlet_alpha: float = 0.0
    damage_weight: float = 0.0
    no_deconvolve: bool = False
    no_supplementary_report: bool = False
    simulation: bool = False
    sim_nt_index: Optional[str] = None
    sim_manifest: Optional[str] = None
    sim_min_resolution_fraction: float = 0.5
    sim_metadata_file: Optional[str] = None
    sim_strict: bool = False
    no_damage_plots: bool = False
    damage_plots_top_n: int = 20
    damage_plots_max_tier: int = 3
    use_mini_db: bool = False
    max_clade_seqs_per_taxon: int = 5000
    max_clade_db_mb: float = 50.0
    mini_db_timeout_min: float = 30.0
    max_parallel_mini_dbs: int = 1
    max_viewer_reads: int = 5000
    no_viewer: bool = False
    sqlite_viewer: bool = True
    uniqueness_index: Optional[str | Path] = None
    no_uniweight: bool = False
    track_dropped_reads: bool = False
    track_read_fate: bool = False
    read_ledger: str = "off"
    read_ledger_format: str = "csv.gz"
    read_ledger_in_db: bool = False
    yes: bool = False
    # These 10 are constant within a single orchestrator's own run (batch.py's
    # run_pipeline passes real values at both its call sites) but are NOT
    # currently supported by run_batch_metagenome_pipeline's own 2 call sites
    # (no --custom-ref-fasta/--mode/chunked-DB-family equivalents there) --
    # kept in this shared config with defaults matching run_metagenome_
    # pipeline's own, so a future caller that doesn't set them gets today's
    # unsupported-there behavior exactly, not a silent new capability.
    custom_ref_fastas: Optional[List[str | Path]] = None
    max_seed_rank: str = "family"
    max_seqs_per_taxon: Optional[int] = None
    chunked_db: bool = True
    chunked_db_rank: Optional[str] = None
    parallel_chunks: int = 1
    chunk_timeout_sec: int = 1800
    keep_chunk_mafs: bool = True
    min_ref_length: int = 300
    mode: str = "auto"
    # Stage 0/1 (preprocessing + screening) config -- only meaningful for a
    # caller whose sample hasn't already been preprocessed/screened by a
    # separate phase (e.g. run_pipeline's legacy per-library loop, which runs
    # the FULL pipeline per sample). Phase-3-style callers (already-screened
    # samples, pre-built shared DB) leave these at their defaults, which
    # matches run_metagenome_pipeline's own "no preprocessing requested"
    # behavior exactly since they also don't pass fastq_r1/bam.
    preprocess_tool: str = "auto"
    min_length: int = 24
    dedup: bool = True
    adapter_check: bool = True
    kraken_db: Optional[str | Path] = None
    screener: str = "auto"
    min_kraken_reads: int = 5
    min_kraken_unique_kmers: int = 50
    max_kraken_dup_rate: Optional[float] = None
    skip_db_healthcheck: bool = False
    # Memory/IO tweaks that never touch classification: release the Kraken database pages from the page
    # cache once this run's screening stage is over, and optionally pre-warm the LAST database.
    release_kraken_cache: bool = False
    prewarm_last_db: str = "off"
    # Batch callers set True and call report.rebuild_combined_exports() once
    # per output folder after all samples finish.
    defer_combined_exports: bool = False


def run_sample_align_classify(
    sample: Dict[str, Any],
    cfg: AlignClassifyConfig,
    *,
    query: Optional[str | Path] = None,
    fastq_r1: Optional[str | Path] = None,
    fastq_r2: Optional[str | Path] = None,
    bam: Optional[str | Path] = None,
    poly_g_trim: bool = False,
    sample_id: str,
    outdir: str | Path,
    last_db_prefix: str | Path,
    threads: int,
    last_threads: Optional[int] = None,
    verbose: bool = True,
    from_stage: Optional[str] = None,
    maf_path: Optional[str | Path] = None,
    taxid_file: Optional[str | Path] = None,
    skip_build_if_exists: bool = True,
    sim_dedup_dropped_path: Optional[str] = None,
    after_dedup_override: Optional[int] = None,
    fossil_taxa_override: Optional[List[str]] = None,
    fos_evidence_texts_override: Optional[List[str]] = None,
    regional_taxa_override: Optional[str | Path] = None,
    lca_overrides: Optional[Dict[str, Any]] = None,
    stage_callback: Optional[Callable] = None,
    pooled_blanks: Optional[List[Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Thin adapter shared by every per-sample align+classify call site in
    this project: builds the run_metagenome_pipeline(...) call from a shared
    AlignClassifyConfig plus this invocation's per-sample/per-call args,
    returns sample_result, raises on failure.

    Deliberately owns NO display/stats/progress/results-list mutation --
    those stay caller-side, since run_pipeline's Phase 3 (LiveBatchDisplay,
    scalar single-active-sample state) and run_batch_metagenome_pipeline's
    Phase 3 (BatchSamplesDisplay, slot-indexed concurrent state) have
    incompatible per-sample event APIs that can't be unified here without a
    genuine multi-slot LiveBatchDisplay (deferred, separate future work).
    `sample` supplies values directly today: udg_treatment (Track A/B/C's
    UDG-treatment feature, see feature_udg_treatment_plan_2026-09-17.md) is read
    straight off the batch-metadata sample dict here and forwarded to
    run_metagenome_pipeline()'s own udg_treatment parameter, rather than being
    added as yet another explicit keyword argument at all 3 call sites -- this
    is exactly the extensibility `sample` was kept around for (see below).
    skip_adapter_trim/skip_merge/skip_dedup (dataset-onramps plan, see
    feature_dataset_onramps_plan_2026-09-17.md) are read the same way, `or
    False` normalizing load_batch_metadata()'s tri-state None/True/False to
    the plain bool run_metagenome_pipeline()/preprocess_reads() expect. This
    only has a real effect for the legacy per-library call site (this
    adapter's other caller supplies an already-preprocessed `query`, so Stage
    0 never runs there regardless of these flags -- see run_screening_phase(),
    which is where that path's own skip_* forwarding lives instead).
    Otherwise unused by the adapter body (every other value it could supply is
    already passed explicitly by the caller) -- kept as the first positional
    argument so callers can extend it later (e.g. reading a new per-sample
    override key) without changing every call site's argument order.

    *regional_taxa_override*: per-sample ecological-plausibility table path
    (see plausibility.build_sample_plausibility()), taking precedence over
    cfg.regional_taxa's batch-wide value for this one call -- passed straight
    through to run_metagenome_pipeline()'s own regional_taxa_override
    parameter, mirroring fossil_taxa_override's placement exactly (unlike
    fossil, no in-memory dunder-attribute mechanism is needed here since this
    is just a different real file path -- generate_plausibility()'s own
    coverage-density companion-file convention keeps working unmodified).

    *after_dedup_override*: the real post-preprocessing read count for this
    sample, when the caller already ran its own preprocessing and supplies an
    already-preprocessed `query` (Stage 0 skipped here, so
    run_metagenome_pipeline's own `prep_stats` stays empty and could never
    derive this itself) -- forwarded to feed reads_per_million's denominator,
    mirroring *sim_dedup_dropped_path*'s own same-situation handling exactly.
    """
    kwargs = {f.name: getattr(cfg, f.name) for f in fields(cfg)}
    # W77: per-library damage mode from the batch metadata (`damage_mode` column: auto|ancient|modern).
    # Blank/absent = no change at all (the run-wide setting applies, exactly as before). An explicit value
    # takes the same path as the run-wide --damage-mode for THIS library only, so a library left on auto
    # is untouched by its neighbours' designations (each library is classified by its own classifier).
    _sample_dm = str((sample or {}).get("damage_mode") or "").strip().lower()
    if _sample_dm:
        from .batchmeta import damage_mode_error
        _dm_err = damage_mode_error(_sample_dm, str((sample or {}).get("library_id") or sample_id))
        if _dm_err:
            raise ValueError(_dm_err)
        lca_overrides = {**(lca_overrides or {}), "damage_mode": _sample_dm, "_damage_mode_source": "per-sample"}
    return run_metagenome_pipeline(
        query=query,
        fastq_r1=fastq_r1,
        fastq_r2=fastq_r2,
        bam=bam,
        poly_g_trim=poly_g_trim,
        sample_id=sample_id,
        outdir=outdir,
        last_db_prefix=last_db_prefix,
        threads=threads,
        last_threads=last_threads,
        verbose=verbose,
        from_stage=from_stage,
        maf_path=maf_path,
        taxid_file=taxid_file,
        skip_build_if_exists=skip_build_if_exists,
        sim_dedup_dropped_path=sim_dedup_dropped_path,
        after_dedup_override=after_dedup_override,
        fossil_taxa_override=fossil_taxa_override,
        fos_evidence_texts_override=fos_evidence_texts_override,
        regional_taxa_override=regional_taxa_override,
        lca_overrides=lca_overrides,
        stage_callback=stage_callback,
        udg_treatment=sample.get("udg_treatment", "none"),
        skip_adapter_trim=sample.get("skip_adapter_trim") or False,
        skip_merge=sample.get("skip_merge") or False,
        skip_dedup=sample.get("skip_dedup") or False,
        **({"pooled_blanks": pooled_blanks} if pooled_blanks else {}),
        **kwargs,
    )


@dataclass
class _SampleInfo:
    """A sample's auto-discovered pipeline provenance, keyed off its .fillet
    SQLite path. Shared between the CLI (multi-sample merge) and the GUI
    merge dialog, which used to define this independently -- moved here so
    both call the SAME discovery logic instead of risking drift between two
    copies."""
    db_path: str
    sample_id: str
    blast_db_dir: Optional[str] = None
    last_db_prefix: Optional[str] = None
    fastq_r1: Optional[str] = None
    fastq_r2: Optional[str] = None
    bam: Optional[str] = None
    query: Optional[str] = None
    kraken_db: Optional[str] = None
    outdir: Optional[str] = None
    maf_path: Optional[str] = None
    config_found: bool = False      # this sample's own run artefacts were located
    maf_exists: bool = False        # MAF file exists on disk
    # This sample's own recorded run settings (see read_recorded_run_settings)
    # and where each value came from.
    settings: Dict[str, Optional[str]] = field(default_factory=dict)
    settings_sources: Dict[str, str] = field(default_factory=dict)

    def to_merge_source(self) -> "MergeSampleSource":
        """Adapt to the narrower shape merge_samples_at_alignment_stage()
        actually needs. Raises ValueError if maf_path/query were never
        discovered (e.g. no pipeline_runtime.json found at all) -- those are
        hard requirements for an alignment-stage merge, unlike every other
        field here, which is best-effort."""
        if not self.maf_path:
            raise ValueError(f"{self.sample_id}: no MAF path discovered (maf_exists={self.maf_exists})")
        if not self.query:
            raise ValueError(
                f"{self.sample_id}: no preprocessed query FASTA discovered in pipeline_runtime.json "
                f"-- required alongside the MAF for an alignment-stage merge."
            )
        return MergeSampleSource(
            sample_id=self.sample_id, maf_path=self.maf_path, query_fasta_path=self.query,
            last_db_prefix=self.last_db_prefix, blast_db_dir=self.blast_db_dir,
            fillet_path=self.db_path,
            recorded_settings=dict(self.settings), settings_sources=dict(self.settings_sources),
        )

    def to_screening_merge_source(self) -> "ScreeningMergeSampleSource":
        """Adapt to the narrower shape merge_samples_at_screening_stage()
        actually needs. Raises ValueError if query (the preprocessed FASTA)
        was never discovered -- unlike an alignment-stage merge, no MAF is
        required here since screening/alignment are re-run fresh on the
        merged pool."""
        if not self.query:
            raise ValueError(
                f"{self.sample_id}: no preprocessed query FASTA discovered in pipeline_runtime.json "
                f"-- required for a screening-stage merge."
            )
        return ScreeningMergeSampleSource(
            sample_id=self.sample_id, query_fasta_path=self.query, fillet_path=self.db_path,
            recorded_settings=dict(self.settings), settings_sources=dict(self.settings_sources),
        )


def _detect_sample_info(db_path: str, sample_id: str) -> _SampleInfo:
    """Scan for pipeline_runtime.json near the SQLite to extract run config."""
    info = _SampleInfo(db_path=db_path, sample_id=sample_id)
    sqlite_dir = Path(db_path).parent

    # pipeline_runtime.json lives in the run outdir; .fillet is in Libraries/{sample_id}.fillet
    candidates = [
        sqlite_dir / "pipeline_runtime.json",
        sqlite_dir.parent / "pipeline_runtime.json",
    ]
    # A batch folder has ONE pipeline_runtime.json shared by all its samples
    # (the last sample to start wins), so its "config" block is only trusted
    # for this sample when it names this sample; the per-sample artefacts
    # (the .fillet's own pipeline_params, RunData/<sample_id>/...) are the
    # canonical source.
    runtime_cfg: Dict[str, Any] = {}
    runtime_matched = False
    for candidate in candidates:
        if candidate.exists():
            try:
                runtime = json.loads(candidate.read_text(encoding="utf-8"))
                cfg = runtime.get("config") or {}
                if cfg.get("sample_id") == sample_id or not cfg.get("sample_id"):
                    runtime_cfg = cfg
                    runtime_matched = True
                    break
            except Exception:
                pass

    run_root = sqlite_dir.parent
    rundata = run_root / _DIR_RUNDATA / sample_id
    canonical_maf = rundata / "alignment" / f"{sample_id}.last.maf"
    canonical_query = rundata / "preprocessing" / f"{sample_id}.dedup.fasta"

    info.settings, info.settings_sources = read_recorded_run_settings(
        db_path, runtime_cfg if runtime_matched else None
    )
    info.blast_db_dir = info.settings.get("blast_db_dir")
    info.last_db_prefix = info.settings.get("last_db_prefix")
    info.kraken_db = info.settings.get("kraken_db")

    if runtime_matched:
        info.fastq_r1 = runtime_cfg.get("fastq_r1")
        info.fastq_r2 = runtime_cfg.get("fastq_r2")
        info.bam = runtime_cfg.get("bam")
        info.query = runtime_cfg.get("query")
        info.outdir = runtime_cfg.get("outdir") or str(sqlite_dir)
        info.maf_path = runtime_cfg.get("maf_path") or str(Path(info.outdir) / f"{sample_id}.last.maf")
    if canonical_query.exists() and not (info.query and Path(info.query).exists()):
        info.query = str(canonical_query)
    if canonical_maf.exists() and not (info.maf_path and Path(info.maf_path).exists()):
        info.maf_path = str(canonical_maf)
    info.config_found = runtime_matched or rundata.is_dir()

    if not info.config_found:
        # Guess outdir + MAF from SQLite location and sample_id
        info.outdir   = str(sqlite_dir)
        info.maf_path = str(sqlite_dir / f"{sample_id}.last.maf")
    elif not info.outdir:
        info.outdir = str(run_root)
    if info.maf_path is None and info.config_found:
        info.maf_path = str(canonical_maf)

    if info.maf_path:
        info.maf_exists = Path(info.maf_path).exists()

    return info


# ---------------------------------------------------------------------------
# Settings inheritance for the alignment-/screening-stage merges.
#
# A merged run has no command line of its own, so it must take its settings
# from the source runs. Each source's own recorded parameters are read, and
# the merge refuses when the sources disagree on anything that changes
# alignment, screening or classification results.
# ---------------------------------------------------------------------------

_MERGE_PATH_KEYS = frozenset({
    "last_db_prefix", "blast_db_dir", "kraken_db", "nodes_path", "names_path",
    "last_train_file", "config_path",
})
_MERGE_HASH_KEYS = frozenset({"config_sha256"})
# Reference/alignment settings (compared in both stages).
_MERGE_ALIGN_KEYS = (
    "last_db_prefix", "blast_db_dir", "last_m", "last_min_score", "last_whole_read",
    "last_train_file", "evalue", "max_target_seqs", "max_hsps", "ref_mode", "ref_scope",
    "dedup_similarity", "curate_refs", "max_ref_n_fraction", "min_ref_length", "mode",
)
_MERGE_SCREEN_KEYS = (
    "kraken_db", "screener", "min_kraken_reads", "min_kraken_unique_kmers", "max_kraken_dup_rate",
)
_MERGE_CLASSIFY_KEYS = ("em_iterations", "root_taxid", "config_sha256")
# The screening-stage merge always builds a fresh LAST DB, so a source's own
# subset-DB prefix is neither compared nor inherited there.
_MERGE_SCREENING_IGNORED = frozenset({"last_db_prefix"})

# What the CLI would use for a setting no source recorded.
STAGE_MERGE_DEFAULTS: Dict[str, str] = {
    "last_m": "1000", "last_whole_read": "True", "ref_mode": "organelles-prokaryotes", "ref_scope": "all",
    "evalue": "1e-5", "max_target_seqs": "2000", "max_hsps": "1",
    "dedup_similarity": "0.9", "curate_refs": "True", "max_ref_n_fraction": "0.5",
    "min_ref_length": "300", "mode": "auto", "screener": "auto",
    "min_kraken_reads": "5", "min_kraken_unique_kmers": "50",
    "em_iterations": "1", "root_taxid": "1",
}


def _merge_lca_keys() -> tuple:
    from .cli import QUICK_LCA_FLAGS
    return tuple(k for _f, _s, k, _c in QUICK_LCA_FLAGS)


def stage_merge_setting_keys(stage: str) -> tuple:
    """The settings a merge at *stage* ('alignment' or 'screening') compares
    across sources and inherits."""
    keys = list(_MERGE_ALIGN_KEYS)
    if stage == "screening":
        keys = [k for k in keys if k not in _MERGE_SCREENING_IGNORED]
    keys += _MERGE_SCREEN_KEYS + _MERGE_CLASSIFY_KEYS + _merge_lca_keys()
    seen: Set[str] = set()
    return tuple(k for k in keys if not (k in seen or seen.add(k)))


def _clean_setting(key: str, value: Any) -> Optional[str]:
    """Recorded value -> clean string, or None when blank/unrecorded."""
    if value is None:
        return None
    s = str(value).strip()
    if s in ("", "None", "none", "null"):
        return None
    if key in _MERGE_PATH_KEYS:
        return os.path.normpath(s)
    return s


def _setting_cmp_key(key: str, value: Optional[str]) -> Optional[str]:
    """Canonical form for equality (1000 == 1000.0, 1e-5 == 1e-05)."""
    if value is None:
        return None
    if key in _MERGE_PATH_KEYS or key in _MERGE_HASH_KEYS:
        return value
    try:
        return repr(float(value))
    except ValueError:
        return value.lower()


def read_recorded_run_settings(
    db_path: str | Path, runtime_cfg: Optional[Dict[str, Any]] = None,
) -> tuple:
    """Return (settings, sources) for one source sample.

    Primary source: the sample's own ``.fillet`` ``pipeline_params`` table
    (classify stage), which belongs to that sample alone. *runtime_cfg* (the
    ``config`` block of a pipeline_runtime.json) is a fallback for database/
    path settings only and must be passed only when it is unambiguously this
    sample's. A value that is absent or blank is None. *sources* maps each
    recorded key to where it came from.
    """
    keys = set(stage_merge_setting_keys("alignment")) | set(stage_merge_setting_keys("screening")) | {
        "names_path", "config_path",
    }
    settings: Dict[str, Optional[str]] = {k: None for k in keys}
    sources: Dict[str, str] = {}
    try:
        con = sqlite3.connect(str(db_path))
        try:
            rows = con.execute(
                "SELECT param_key, param_value FROM pipeline_params WHERE stage = ?", ("classify",)
            ).fetchall()
        finally:
            con.close()
    except Exception:
        rows = []
    for k, v in rows:
        if k in settings:
            cleaned = _clean_setting(k, v)
            if cleaned is not None:
                settings[k] = cleaned
                sources[k] = "pipeline_params"
    for k in ("blast_db_dir", "last_db_prefix", "kraken_db"):
        if settings.get(k) is None and runtime_cfg:
            cleaned = _clean_setting(k, runtime_cfg.get(k))
            if cleaned is not None:
                settings[k] = cleaned
                sources[k] = "pipeline_runtime.json"
    return settings, sources


def resolve_stage_merge_settings(
    sources_settings: Dict[str, Dict[str, Optional[str]]],
    stage: str,
    explicit: Optional[Dict[str, Any]] = None,
    allow_mixed: bool = False,
    settings_from: Optional[str] = None,
) -> tuple:
    """Decide the settings a stage merge runs with.

    *sources_settings* maps sample_id -> that sample's recorded settings.
    Returns (settings, provenance): a dict of the chosen value per setting
    (only those with a value) and how each was chosen. Order of precedence:
    caller *explicit* values; the value every source recorded; else, for
    a setting no source recorded, the CLI default (STAGE_MERGE_DEFAULTS).
    A source that did not record a setting is treated as unknown: it never
    conflicts with a recorded value, which is used instead (and the
    unrecorded sources are listed in the provenance). When sources record
    different values
    a ValueError names each parameter and each source's value, unless
    *allow_mixed*: then the disagreeing settings come from the source named
    by *settings_from*, or from the CLI defaults when none is named.
    """
    explicit = {k: v for k, v in (explicit or {}).items() if v not in (None, "")}
    sample_ids = list(sources_settings)
    if settings_from is not None and not allow_mixed:
        raise ValueError(
            "--settings-from only applies together with --allow-mixed-settings; "
            "add --allow-mixed-settings or drop --settings-from."
        )
    if settings_from is not None and settings_from not in sources_settings:
        raise ValueError(
            f"--settings-from {settings_from!r} is not one of the merged samples: {sample_ids}"
        )
    settings: Dict[str, str] = {}
    provenance: Dict[str, str] = {}
    conflicts: List[str] = []
    for key in stage_merge_setting_keys(stage):
        if key in explicit:
            settings[key] = str(explicit[key])
            provenance[key] = "explicit"
            continue
        per_source = {sid: _clean_setting(key, sources_settings[sid].get(key)) for sid in sample_ids}
        # An unrecorded value is unknown, not a disagreement: it must not
        # conflict with a recorded one (legacy sources record nothing).
        distinct = {_setting_cmp_key(key, v) for v in per_source.values() if v is not None}
        if len(distinct) > 1:
            shown = ", ".join(f"{sid}={v if v is not None else '<not recorded>'}" for sid, v in per_source.items())
            if not allow_mixed:
                conflicts.append(f"{key}: {shown}")
                continue
            if settings_from is not None:
                chosen = per_source[settings_from]
                provenance[key] = f"mixed-settings override: taken from {settings_from} ({shown})"
            else:
                chosen = None
                provenance[key] = f"mixed-settings override: defaults used ({shown})"
            if chosen is None and key in STAGE_MERGE_DEFAULTS:
                chosen = STAGE_MERGE_DEFAULTS[key]
            if chosen is not None:
                settings[key] = chosen
            continue
        value = next((v for v in per_source.values() if v is not None), None)
        if value is not None:
            settings[key] = value
            unrecorded = [sid for sid, v in per_source.items() if v is None]
            if unrecorded:
                provenance[key] = (
                    f"inherited (recorded by {len(sample_ids) - len(unrecorded)} of "
                    f"{len(sample_ids)} sources; not recorded by: {', '.join(unrecorded)})"
                )
            else:
                provenance[key] = f"inherited (identical in all {len(sample_ids)} sources)"
        elif key in STAGE_MERGE_DEFAULTS:
            settings[key] = STAGE_MERGE_DEFAULTS[key]
            provenance[key] = "CLI default (not recorded by any source)"
    # The config file is inherited by path; sources may keep identical copies
    # in different places, so only a differing content hash (compared above)
    # or, when no hash was recorded, a differing path is a disagreement.
    if "config_path" not in explicit:
        paths = {sid: _clean_setting("config_path", sources_settings[sid].get("config_path")) for sid in sample_ids}
        distinct_paths = {p for p in paths.values() if p is not None}
        if len(distinct_paths) > 1 and "config_sha256" not in settings:
            shown = ", ".join(f"{sid}={p if p is not None else '<not recorded>'}" for sid, p in paths.items())
            if not allow_mixed:
                conflicts.append(f"config_path: {shown}")
        if distinct_paths:
            pick = settings_from if (settings_from and paths.get(settings_from)) else next(
                sid for sid in sample_ids if paths[sid] is not None
            )
            settings["config_path"] = paths[pick]
            provenance["config_path"] = f"inherited from {pick}"
    else:
        settings["config_path"] = str(explicit["config_path"])
        provenance["config_path"] = "explicit"
    if conflicts:
        raise ValueError(
            "Cannot merge: the source samples were run with different settings for parameters "
            "that change the results:\n  " + "\n  ".join(conflicts)
            + "\nRe-run the sources with identical settings, or explicitly accept mixed settings "
            "(CLI: --allow-mixed-settings, optionally --settings-from SAMPLE to take the "
            "disagreeing values from one source instead of the defaults)."
        )
    return settings, provenance


def stage_merge_setting_conflicts(infos: List[Any], stage: str) -> List[str]:
    """One "parameter: sample=value, ..." line per setting the *infos*
    (_SampleInfo objects) disagree on for a merge at *stage*; empty when they
    all agree. Uses exactly the resolution the merge itself applies."""
    try:
        resolve_stage_merge_settings({i.sample_id: dict(i.settings) for i in infos}, stage)
    except ValueError as exc:
        return [ln.strip() for ln in str(exc).splitlines() if ln.startswith("  ")]
    return []


def _settings_to_pipeline_kwargs(settings: Dict[str, str]) -> tuple:
    """Split resolved settings into (AlignClassifyConfig kwargs, lca_overrides)."""
    def _bool(v: str) -> bool:
        return str(v).strip().lower() in ("1", "true", "yes")

    casters: Dict[str, Callable] = {
        "last_m": int, "last_min_score": int, "max_target_seqs": int, "max_hsps": int,
        "last_whole_read": _bool,
        "dedup_similarity": float, "curate_refs": _bool, "max_ref_n_fraction": float,
        "min_ref_length": int, "min_kraken_reads": int, "min_kraken_unique_kmers": int,
        "max_kraken_dup_rate": float, "em_iterations": int,
    }
    plain = (
        "last_train_file", "evalue", "ref_mode", "ref_scope", "mode", "screener",
        "root_taxid", "kraken_db", "blast_db_dir",
    )
    kwargs: Dict[str, Any] = {}
    for key in plain + tuple(casters):
        if key in settings:
            kwargs[key] = casters[key](settings[key]) if key in casters else settings[key]
    if settings.get("config_path"):
        kwargs["config"] = settings["config_path"]
    from .cli import QUICK_LCA_FLAGS
    lca: Dict[str, Any] = {}
    for _flag, _section, key, caster in QUICK_LCA_FLAGS:
        if key in settings:
            lca[key] = caster(settings[key])
    return kwargs, lca


def _read_nodes_path_from_pipeline_params(db_path: str) -> Optional[str]:
    """Read the nodes.dmp path a sample's pipeline run used, if recorded.

    ``write_pipeline_params()`` (this module) stores this under
    stage="classify", param_key="nodes_path" in the .fillet SQLite's own
    ``pipeline_params`` table -- a different (and more complete) source than
    the pipeline_runtime.json "config" snapshot read by ``_detect_sample_info``
    above, which does not include nodes_path at all.
    """
    try:
        con = sqlite3.connect(db_path)
        try:
            row = con.execute(
                "SELECT param_value FROM pipeline_params WHERE stage = ? AND param_key = ?",
                ("classify", "nodes_path"),
            ).fetchone()
        finally:
            con.close()
    except Exception:
        return None
    if not row:
        return None
    value = str(row[0] or "").strip()
    return value or None


def _discover_nodes_path(infos: List[_SampleInfo]) -> str:
    """Best-effort auto-discovery of the NCBI nodes.dmp path used by the
    original pipeline run(s), so an alignment-stage merge doesn't force a
    manual file picker when the provenance is already on disk.

    Checks each selected sample's own ``pipeline_params`` table in turn and
    returns the first recorded nodes_path that still exists on disk. Returns
    "" (never raises) if none is found -- callers should fall back to a
    manual file picker / explicit --nodes in that case.
    """
    for info in infos:
        candidate = _read_nodes_path_from_pipeline_params(info.db_path)
        if candidate and Path(candidate).exists():
            return candidate
    return ""


@dataclass
class MergeSampleSource:
    """One source sample for merge_samples_at_alignment_stage()."""
    sample_id: str
    maf_path: str | Path
    query_fasta_path: str | Path
    last_db_prefix: Optional[str] = None
    blast_db_dir: Optional[str] = None
    # The source's own .fillet, when known -- only used to refuse an output
    # path that would overwrite it.
    fillet_path: Optional[str | Path] = None
    # This sample's own recorded run settings (see read_recorded_run_settings);
    # settings_sources says where each value was read from.
    recorded_settings: Optional[Dict[str, Optional[str]]] = None
    settings_sources: Optional[Dict[str, str]] = None


def _same_file(a: Path, b: Path) -> bool:
    """True if *a* and *b* name the same file. samefile() also catches
    hardlinks and symlinks; resolve() equality covers paths not created yet."""
    try:
        if a.exists() and b.exists():
            return os.path.samefile(a, b)
    except OSError:
        pass
    return a.resolve() == b.resolve()


def _prepare_stage_merge(
    sample_ids: List[str],
    source_files: List[tuple],
    protected_files: List[str | Path],
    merged_name: str,
    outdir: str | Path,
    output_path: Optional[str | Path],
    overwrite: bool,
) -> tuple:
    """Validate a stage merge before any work starts and pick where it runs.

    *source_files* is a list of (sample_id, description, path) that must all
    exist; *protected_files* are source files the output must never replace.

    Returns (work_dir, final_path). The pipeline writes a whole run layout
    (Libraries/, RunData/, Analyses/, pipeline_runtime.json, batch-root
    exports) into its outdir and reuses any same-named .fillet it finds
    there, so it must never run in a directory that holds a source run or an
    earlier merge -- it gets a brand-new working folder next to the output,
    and only the finished .fillet is moved to *final_path*.
    """
    if not merged_name or merged_name in (".", "..") or "/" in merged_name or os.sep in merged_name:
        raise ValueError(f"Invalid merged sample name {merged_name!r}: must be a plain name, not a path.")

    seen: Set[str] = set()
    dupes: List[str] = []
    for sid in sample_ids:
        if sid in seen and sid not in dupes:
            dupes.append(sid)
        seen.add(sid)
    if dupes:
        raise ValueError(
            "Each merge input must be a different sample, but these sample IDs appear more "
            f"than once: {', '.join(dupes)}. Merging a sample with itself would count its "
            "evidence twice."
        )
    if merged_name in seen:
        raise ValueError(
            f"The merged sample name {merged_name!r} is the same as one of the source "
            "samples; choose a different name so the merged result cannot be confused "
            "with, or written over, that source's files."
        )

    missing = [f"{sid}: {desc} {p}" for sid, desc, p in source_files if not p or not Path(p).exists()]
    if missing:
        raise ValueError(
            "Cannot merge: these source files do not exist (a merge without them would "
            "silently leave those samples' reads out):\n  " + "\n  ".join(missing)
        )

    outdir = Path(outdir)
    final_path = Path(output_path) if output_path is not None else outdir / f"{merged_name}{FILLET_EXT}"
    for src in protected_files:
        if src and _same_file(final_path, Path(src)):
            raise ValueError(
                f"The output path {final_path} is one of the merge's own source files ({src}); "
                "writing there would destroy it. Choose a different output path."
            )
    if final_path.is_dir():
        raise ValueError(
            f"The output path {final_path} is a directory; give a file path for the "
            f"merged .fillet (e.g. {final_path / (merged_name + FILLET_EXT)})."
        )
    if final_path.exists() and not overwrite:
        raise ValueError(f"The output path {final_path} already exists.")

    final_path.parent.mkdir(parents=True, exist_ok=True)
    work_dir = final_path.parent / f"{merged_name}_merge_work"
    n = 2
    while work_dir.exists():
        work_dir = final_path.parent / f"{merged_name}_merge_work_{n}"
        n += 1
    work_dir.mkdir(parents=True)
    return work_dir, final_path


def _resolve_stage_merge(
    stage: str,
    sources: List[Any],
    explicit: Dict[str, Any],
    allow_mixed_settings: bool,
    settings_from: Optional[str],
) -> tuple:
    """Resolve the settings a stage merge runs with from its sources.

    Returns (settings, provenance, config_kwargs, lca_overrides); see
    resolve_stage_merge_settings(). Sources built without recorded settings
    (hand-made MergeSampleSource objects) still contribute their
    last_db_prefix/blast_db_dir fields.
    """
    per_source: Dict[str, Dict[str, Optional[str]]] = {}
    for s in sources:
        rec = dict(getattr(s, "recorded_settings", None) or {})
        for k in ("last_db_prefix", "blast_db_dir"):
            if rec.get(k) is None and getattr(s, k, None):
                rec[k] = str(getattr(s, k))
        per_source[s.sample_id] = rec
    settings, provenance = resolve_stage_merge_settings(
        per_source, stage, explicit=explicit,
        allow_mixed=allow_mixed_settings, settings_from=settings_from,
    )
    cfg_path = settings.get("config_path")
    if cfg_path and not Path(cfg_path).is_file():
        raise ValueError(
            f"The config file the source run(s) used no longer exists: {cfg_path}. A merge "
            "cannot reproduce their classification settings without it; restore the file."
        )
    if cfg_path and provenance.get("config_path") != "explicit":
        recorded_sha = settings.get("config_sha256")
        current_sha = _file_sha256(cfg_path)
        if recorded_sha and current_sha != recorded_sha:
            if not allow_mixed_settings:
                raise ValueError(
                    f"The config file {cfg_path} was modified after the source run(s) used it: "
                    f"recorded sha256 {recorded_sha}, current sha256 {current_sha}. Restore the "
                    "original file, or accept the edited one with --allow-mixed-settings."
                )
            provenance["config_sha256"] = (
                f"mixed-settings override: edited config accepted (recorded {recorded_sha}, "
                f"current {current_sha})"
            )
        if current_sha:
            settings["config_sha256"] = current_sha
    train = settings.get("last_train_file")
    if train and provenance.get("last_train_file") != "explicit" and not Path(train).is_file():
        raise ValueError(
            f"The LAST training file the source run(s) used no longer exists: {train}. "
            "Restore it, or re-run the sources with an available training file."
        )
    kwargs, lca = _settings_to_pipeline_kwargs(settings)
    return settings, provenance, kwargs, lca


def _record_stage_merge_settings(
    fillet_path: Path, stage: str, sample_ids: List[str], settings: Dict[str, str],
    provenance: Dict[str, str], allow_mixed_settings: bool, settings_from: Optional[str],
) -> None:
    """Write the merge's inherited settings and where each came from into the
    merged .fillet's pipeline_params so the result can be reproduced."""
    from .viewer_sqlite import write_pipeline_params
    info = dict(settings)
    if "config_path" in settings:
        info["config_sha256"] = _file_sha256(settings["config_path"]) or info.get("config_sha256") or ""
    write_pipeline_params(fillet_path, "merge_inherited", info)
    write_pipeline_params(fillet_path, "merge_provenance", provenance)
    write_pipeline_params(fillet_path, "merge", {
        "merge_stage": stage,
        "source_samples": json.dumps(sample_ids),
        "allow_mixed_settings": str(bool(allow_mixed_settings)),
        "settings_from": settings_from or "",
    })


def _finish_stage_merge(
    result: Optional[Dict[str, Any]], final_path: Path, work_dir: Path,
    record: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Move the pipeline's .fillet from the working folder to *final_path*
    and make the returned paths point at where the file really is. *record*
    (keyword arguments of _record_stage_merge_settings, minus the path) is
    written into the moved database."""
    result = dict(result or {})
    produced = result.get("fillet_path") or result.get("sqlite_path")
    if not produced or not Path(produced).exists():
        raise RuntimeError(
            f"The merge pipeline finished without producing a .fillet database "
            f"(working folder: {work_dir})."
        )
    produced = Path(produced)
    if not _same_file(produced, final_path):
        shutil.move(str(produced), str(final_path))
    result["sqlite_path"] = str(final_path)
    result["fillet_path"] = str(final_path)
    result["merge_work_dir"] = str(work_dir)
    if record:
        try:
            _record_stage_merge_settings(final_path, **record)
        except Exception as exc:
            print(f"Warning: could not record the merge's inherited settings in {final_path}: {exc}",
                  file=sys.stderr)
    return result


def merge_samples_at_alignment_stage(
    sources: List[MergeSampleSource],
    merged_name: str,
    outdir: str | Path,
    nodes_path: str | Path,
    names_path: Optional[str] = None,
    threads: int = 16,
    last_threads: Optional[int] = None,
    verbose: bool = True,
    lca_overrides: Optional[Dict[str, Any]] = None,
    stage_callback: Optional[Callable] = None,
    output_path: Optional[str | Path] = None,
    overwrite: bool = False,
    allow_mixed_settings: bool = False,
    settings_from: Optional[str] = None,
) -> Dict[str, Any]:
    """Pool 2+ samples' already-finished alignment output into one new
    combined pseudo-sample and classify it ONCE.

    Settings are inherited from the sources' own recorded run parameters
    (see resolve_stage_merge_settings): identical settings are used as-is and
    recorded, with their provenance, in the merged database's pipeline_params;
    sources that disagree on any setting that changes alignment, screening or
    classification make this raise ValueError naming the parameter and each
    source's value, unless *allow_mixed_settings* is set (the disagreeing
    settings then come from the source named by *settings_from*, else from
    the CLI defaults). *lca_overrides* given by the caller win over both.

    Each source sample must already have been independently preprocessed
    and screened (it has its own finished `.last.maf` + preprocessed query
    FASTA on disk) -- this does NOT re-run preprocessing or screening, which
    is exactly what makes it faster than a FASTQ/screening-stage merge: the
    only new work is merging the already-produced evidence and classifying
    it once. All sources must have been aligned against the SAME reference
    database (same `last_db_prefix`/`blast_db_dir`), or the merged MAF's
    accession/taxid mappings would be scientifically meaningless -- this is
    checked and raises ValueError rather than silently producing garbage.

    Read IDs are namespaced "<sample_id>:<original_id>" in both the merged
    MAF (align.merge_mafs) and the merged query FASTA
    (align.merge_query_fastas) using the SAME explicit sample_ids list, so
    the classify stage's own sequence-pool lookup resolves correctly and two
    sources sharing a bare read ID (routine for coordinate-derived
    simulated-read IDs) cannot collide or silently fuse into one record.

    This calls the real run_sample_align_classify()/run_metagenome_pipeline()
    machinery via --from-stage classify (skipping straight to classification
    on the merged evidence), so it gets full UniWeight/barcode-downweight/
    blank-control/flank-recovery wiring and the real LCA config application
    for free -- the same correctness guarantee any other `fillet metagenome`
    invocation has, rather than a parallel, independently-maintained
    reimplementation of that wiring.

    The merged database is written to *output_path* (default
    ``<outdir>/<merged_name>.fillet``); an existing file there is only
    replaced when *overwrite* is true. The pipeline itself runs in a new
    ``<merged_name>_merge_work`` folder beside that output (holding the
    merged MAF/FASTA, logs and per-run exports), so no source run's files or
    pipeline_runtime.json are ever touched. Raises ValueError, before any
    work starts, for duplicate source sample IDs, a merged name equal to a
    source sample, a missing source MAF/FASTA, or an output path that is a
    source file.

    Returns the result dict run_sample_align_classify() returns, with
    ``fillet_path``/``sqlite_path`` pointing at the final output and
    ``merge_work_dir`` at the working folder. Raises RuntimeError if the
    pipeline produced no .fillet.
    """
    if len(sources) < 2:
        raise ValueError(
            f"merge_samples_at_alignment_stage requires at least 2 source samples, got {len(sources)}"
        )

    last_db_prefixes = {str(s.last_db_prefix) for s in sources if s.last_db_prefix}
    if len(last_db_prefixes) > 1:
        raise ValueError(
            "Cannot merge samples aligned against different reference databases "
            f"(different --last-db-prefix): {sorted(last_db_prefixes)}"
        )
    blast_db_dirs = {str(s.blast_db_dir) for s in sources if s.blast_db_dir}
    if not last_db_prefixes and len(blast_db_dirs) > 1:
        raise ValueError(
            "Cannot merge samples built against different reference databases "
            f"(different --blast-db-dir): {sorted(blast_db_dirs)}"
        )

    # names.dmp has no auto-discovery inside Taxonomy.from_paths() (it raises
    # if names is falsy even when nodes is given) -- derive the NCBI-taxdump
    # sibling convention here so callers don't have to pass --names separately
    # when it lives right next to nodes.dmp, which it always does in a real
    # taxdump download.
    if not names_path:
        names_path = Path(nodes_path).parent / "names.dmp"
    if not Path(names_path).exists():
        raise ValueError(
            f"names.dmp not found at {names_path} (expected alongside nodes.dmp -- "
            "an NCBI taxdump always ships both files together). Pass names_path "
            "explicitly if it lives elsewhere."
        )

    # lca_overrides=None must still behave like a real CLI invocation (which
    # always applies _QUICK_LCA_CLI_DEFAULTS via apply_config_overrides), not
    # like the bare, unfiltered library defaults -- run_sample_align_classify()
    # only applies whatever is explicitly in lca_overrides, since it bypasses
    # argparse's own default-filling entirely. Caller-supplied overrides win.
    from .cli import _QUICK_LCA_CLI_DEFAULTS
    settings, provenance, _cfg_kwargs, _inherited_lca = _resolve_stage_merge(
        "alignment", sources, {}, allow_mixed_settings, settings_from,
    )
    settings["nodes_path"] = str(nodes_path)
    provenance["nodes_path"] = "explicit"
    _effective_lca_overrides = dict(_QUICK_LCA_CLI_DEFAULTS)
    _effective_lca_overrides.update(_inherited_lca)
    _effective_lca_overrides.update(lca_overrides or {})

    sample_ids = [s.sample_id for s in sources]
    work_dir, final_path = _prepare_stage_merge(
        sample_ids,
        [(s.sample_id, "alignment MAF", s.maf_path) for s in sources]
        + [(s.sample_id, "query FASTA", s.query_fasta_path) for s in sources],
        [p for s in sources for p in (s.maf_path, s.query_fasta_path, s.fillet_path)],
        merged_name, outdir, output_path, overwrite,
    )

    if stage_callback:
        stage_callback(f"merging {len(sources)} samples' MAF + query FASTA")
    merged_maf = work_dir / f"{merged_name}.last.maf"
    merged_fasta = work_dir / f"{merged_name}.dedup.fasta"
    merge_mafs(
        [s.maf_path for s in sources], merged_maf, sample_ids=sample_ids, verbose=verbose,
    )
    merge_query_fastas(
        [s.query_fasta_path for s in sources], merged_fasta, sample_ids=sample_ids, verbose=verbose,
    )

    cfg = AlignClassifyConfig(
        nodes_path=nodes_path,
        names_path=names_path,
        **{**_cfg_kwargs, "blast_db_dir": _cfg_kwargs.get("blast_db_dir")
           or next((s.blast_db_dir for s in sources if s.blast_db_dir), None)},
    )
    result = run_sample_align_classify(
        sample={"sample_id": merged_name},
        cfg=cfg,
        query=merged_fasta,
        sample_id=merged_name,
        outdir=work_dir,
        last_db_prefix=next(iter(last_db_prefixes), None) or settings.get("last_db_prefix"),
        threads=threads,
        last_threads=last_threads,
        verbose=verbose,
        from_stage="classify",
        maf_path=merged_maf,
        lca_overrides=_effective_lca_overrides,
        stage_callback=stage_callback,
    )
    return _finish_stage_merge(result, final_path, work_dir, record=dict(
        stage="alignment", sample_ids=sample_ids, settings=settings, provenance=provenance,
        allow_mixed_settings=allow_mixed_settings, settings_from=settings_from,
    ))


@dataclass
class ScreeningMergeSampleSource:
    """One source sample for merge_samples_at_screening_stage()."""
    sample_id: str
    query_fasta_path: str | Path
    # See MergeSampleSource.fillet_path.
    fillet_path: Optional[str | Path] = None
    recorded_settings: Optional[Dict[str, Optional[str]]] = None
    settings_sources: Optional[Dict[str, str]] = None


def merge_samples_at_screening_stage(
    sources: List[ScreeningMergeSampleSource],
    merged_name: str,
    outdir: str | Path,
    nodes_path: str | Path,
    kraken_db: Optional[str | Path] = None,
    blast_db_dir: Optional[str | Path] = None,
    names_path: Optional[str] = None,
    screener: Optional[str] = None,
    threads: int = 16,
    last_threads: Optional[int] = None,
    verbose: bool = True,
    lca_overrides: Optional[Dict[str, Any]] = None,
    stage_callback: Optional[Callable] = None,
    output_path: Optional[str | Path] = None,
    overwrite: bool = False,
    allow_mixed_settings: bool = False,
    settings_from: Optional[str] = None,
) -> Dict[str, Any]:
    """Pool 2+ samples' already-preprocessed (but not yet screened) query
    reads into one new combined pseudo-sample, then screen+align+classify
    the pool ONCE via --from-stage screen.

    Every setting not passed explicitly (*kraken_db*, *blast_db_dir*,
    *screener*, *lca_overrides*) is inherited from the sources' own recorded
    run parameters -- LAST -m/-e/score settings, ref_mode, e-value, caps,
    config file, thresholds -- so the pooled pool is aligned the way the
    sources were, not with library defaults. Sources that disagree on a
    setting that changes alignment, screening or classification make this
    raise ValueError naming the parameter and each source's value, unless
    *allow_mixed_settings* is set (disagreeing settings then come from the
    source named by *settings_from*, else from the CLI defaults). The
    inherited settings and their provenance are recorded in the merged
    database's pipeline_params.

    Each source sample must already have been independently preprocessed
    (adapter-trimmed/merged/deduplicated) -- this does NOT re-run
    preprocessing, which is the expensive, inherently per-FASTQ-library step
    this merge boundary is designed to skip redoing. Unlike
    merge_samples_at_alignment_stage() (which pools already-produced
    alignment evidence and is only meaningful when every source was aligned
    against the SAME reference database), merging here happens BEFORE any
    screening or alignment -- the merged pool is screened and aligned fresh
    against whichever reference database the caller specifies (kraken_db/
    blast_db_dir), so there is no cross-source reference-DB compatibility
    check to make; last_db_prefix is always left to build fresh inside the
    merge's own new working folder, the same as any other new `fillet
    metagenome` run, so a subset LAST DB from an earlier merge is never reused.

    Read IDs are namespaced "<sample_id>:<original_id>" in the merged query
    FASTA (align.merge_query_fastas), matching merge_samples_at_alignment_
    stage()'s own convention, so two sources sharing a bare read ID cannot
    collide.

    This calls the real run_sample_align_classify()/run_metagenome_pipeline()
    machinery via --from-stage screen, so it gets full screening/alignment/
    UniWeight/barcode-downweight/blank-control/flank-recovery wiring and the
    real LCA config application for free -- the same correctness guarantee
    any other `fillet metagenome` invocation has, rather than a parallel,
    independently-maintained reimplementation of that wiring.

    Output location, working folder, up-front validation and the returned
    dict follow merge_samples_at_alignment_stage() exactly (minus the MAF).
    """
    if len(sources) < 2:
        raise ValueError(
            f"merge_samples_at_screening_stage requires at least 2 source samples, got {len(sources)}"
        )

    # names.dmp has no auto-discovery inside Taxonomy.from_paths() -- see the
    # matching comment in merge_samples_at_alignment_stage().
    if not names_path:
        names_path = Path(nodes_path).parent / "names.dmp"
    if not Path(names_path).exists():
        raise ValueError(
            f"names.dmp not found at {names_path} (expected alongside nodes.dmp -- "
            "an NCBI taxdump always ships both files together). Pass names_path "
            "explicitly if it lives elsewhere."
        )

    # lca_overrides=None must still behave like a real CLI invocation -- see
    # the matching comment in merge_samples_at_alignment_stage().
    from .cli import _QUICK_LCA_CLI_DEFAULTS
    settings, provenance, _cfg_kwargs, _inherited_lca = _resolve_stage_merge(
        "screening", sources,
        {"kraken_db": kraken_db and str(kraken_db), "blast_db_dir": blast_db_dir and str(blast_db_dir),
         "screener": screener},
        allow_mixed_settings, settings_from,
    )
    for _needed, _flag in (("kraken_db", "--kraken-db"), ("blast_db_dir", "--blast-db-dir")):
        if not settings.get(_needed):
            raise ValueError(
                f"No {_needed} given and none recorded by the source samples; pass {_flag}."
            )
    settings["nodes_path"] = str(nodes_path)
    provenance["nodes_path"] = "explicit"
    _effective_lca_overrides = dict(_QUICK_LCA_CLI_DEFAULTS)
    _effective_lca_overrides.update(_inherited_lca)
    _effective_lca_overrides.update(lca_overrides or {})

    sample_ids = [s.sample_id for s in sources]
    work_dir, final_path = _prepare_stage_merge(
        sample_ids,
        [(s.sample_id, "query FASTA", s.query_fasta_path) for s in sources],
        [p for s in sources for p in (s.query_fasta_path, s.fillet_path)],
        merged_name, outdir, output_path, overwrite,
    )

    if stage_callback:
        stage_callback(f"merging {len(sources)} samples' preprocessed reads")
    merged_fasta = work_dir / f"{merged_name}.dedup.fasta"
    merge_query_fastas(
        [s.query_fasta_path for s in sources], merged_fasta, sample_ids=sample_ids, verbose=verbose,
    )

    cfg = AlignClassifyConfig(nodes_path=nodes_path, names_path=names_path, **_cfg_kwargs)
    result = run_sample_align_classify(
        sample={"sample_id": merged_name},
        cfg=cfg,
        query=merged_fasta,
        sample_id=merged_name,
        outdir=work_dir,
        last_db_prefix=None,
        threads=threads,
        last_threads=last_threads,
        verbose=verbose,
        from_stage="screen",
        skip_build_if_exists=False,
        lca_overrides=_effective_lca_overrides,
        stage_callback=stage_callback,
    )
    return _finish_stage_merge(result, final_path, work_dir, record=dict(
        stage="screening", sample_ids=sample_ids, settings=settings, provenance=provenance,
        allow_mixed_settings=allow_mixed_settings, settings_from=settings_from,
    ))


def run_batch_metagenome_pipeline(
    samples: List[Dict[str, Any]],
    *,
    shared_db_outdir: str | Path,
    kraken_db: Optional[str | Path] = None,
    screener: str = "auto",
    min_kraken_reads: int = 5,
    min_kraken_unique_kmers: int = 50,
    max_kraken_dup_rate: Optional[float] = None,
    nodes_path: str | Path,
    names_path: Optional[str | Path] = None,
    blast_db_dir: Optional[str | Path] = None,
    custom_ref_fastas: Optional[List[str | Path]] = None,
    max_seed_rank: str = "family",
    max_seqs_per_taxon: Optional[int] = None,
    chunked_db: bool = True,
    chunked_db_rank: Optional[str] = None,
    parallel_chunks: int = 1,
    chunk_timeout_sec: int = 1800,
    keep_chunk_mafs: bool = True,
    last_train_file: Optional[str | Path] = None,
    last_min_score: Optional[int] = None,
    last_m: Optional[int] = None,
    last_whole_read: bool = True,
    evalue: str = "1e-5",
    max_target_seqs: int = 2000,
    max_hsps: int = 1,
    chunk_size: int = 50000,
    resume: bool = True,
    threads: int = 16,
    last_threads: Optional[int] = None,
    taxonomy_tsv: Optional[str] = None,
    root_taxid: str = "1",
    sample_sheet: Optional[str] = None,
    regional_taxa: Optional[str] = None,
    fossil_table: Optional[str] = None,
    config: Optional[str] = None,
    em_iterations: int = 1,
    emit_unaligned_reads: bool = False,
    dirichlet_alpha: float = 0.0,
    damage_weight: float = 0.0,
    no_deconvolve: bool = False,
    no_supplementary_report: bool = False,
    simulation: bool = False,
    sim_nt_index: Optional[str] = None,
    sim_manifest: Optional[str] = None,
    sim_min_resolution_fraction: float = 0.5,
    sim_dedup_dropped_path: Optional[str] = None,
    sim_metadata_file: Optional[str] = None,
    sim_strict: bool = False,
    no_damage_plots: bool = False,
    damage_plots_top_n: int = 20,
    damage_plots_max_tier: int = 3,
    use_mini_db: bool = False,
    max_clade_seqs_per_taxon: int = 5000,
    max_clade_db_mb: float = 50.0,
    mini_db_timeout_min: float = 30.0,
    max_parallel_mini_dbs: int = 1,
    curate_refs: bool = True,
    min_ref_length: int = 300,
    max_ref_n_fraction: float = 0.5,
    ref_scope: str = "all",
    ref_mode: str = "full",
    nt_index_path: Optional[str | Path] = None,
    custom_ref_taxid_map: Optional[str | Path] = None,
    dedup_similarity: float = 0.90,
    no_viewer: bool = False,
    sqlite_viewer: bool = True,
    max_viewer_reads: int = 5000,
    lca_overrides: Optional[Dict[str, Any]] = None,
    uniqueness_index: Optional[str | Path] = None,
    no_uniweight: bool = False,
    track_dropped_reads: bool = False,
    track_read_fate: bool = False,
    read_ledger: str = "off",
    read_ledger_format: str = "csv.gz",
    read_ledger_in_db: bool = False,
    yes: bool = True,
    verbose: bool = True,
    threads_per_sample: int = 16,
    benchmark: bool = False,
    benchmark_output: Optional[str | Path] = None,
    skip_db_healthcheck: bool = False,
    mode: str = "auto",
) -> None:
    """Run the metagenomics pipeline for multiple samples sharing one LAST DB per group.

    Each dict in ``samples`` must contain:
      ``sample_id``  — str
      ``outdir``     — str | Path (per-sample output directory)
      ``group_id``   — str (optional, default 'default'); samples with the same
                       group_id share one LAST DB build, paying the cost only once.

    Plus one of:
      ``query``      — path to a preprocessed FASTA (skips preprocessing)
      ``fastq_r1``   — raw R1 FASTQ (triggers preprocessing + screening)
      ``fastq_r2``   — R2 FASTQ for paired-end (optional)

    Pipeline phases
    ---------------
    1. Screen every sample with KrakenUniq/Kraken2 (or auto-discover existing reports).
    2. For each group: union all taxids, build **one** shared subset LAST DB.
       The first sample in the group is also aligned and classified during this phase.
    3. Align and classify every remaining sample against the group's shared DB.

    The shared DBs are written to ``shared_db_outdir/<group_id>/``.
    """
    # Sample IDs become folder names; reject unusable ones before any work.
    from .batchmeta import sample_id_errors
    _sid_errors = sample_id_errors([s.get("sample_id") for s in samples])
    if _sid_errors:
        raise ValueError("; ".join(_sid_errors))
    shared_db_outdir = Path(shared_db_outdir)
    shared_db_outdir.mkdir(parents=True, exist_ok=True)

    # --simulation needs the per-read dedup-dropped list (see run_metagenome_pipeline's
    # own identical override) so PCR duplicates can be graded as true negatives.
    if simulation:
        track_dropped_reads = True

    # ── Load fossil records (mirrors run_batch_pipeline's own loading in
    # batch.py) ── this sample sheet's columns (sample_id/outdir/group_id/
    # query/fastq_r1/fastq_r2) carry no site_name/age_BP the way `fillet
    # batch`'s Excel metadata sheet does, so filter_fossil_taxa_for_sample()
    # below is called with site_name=None/age_BP=None for every sample here
    # -- only records with no site/age restriction of their own can match,
    # which is exactly what this flag's own help text documents ("Applied to
    # all samples in the batch").
    from .io import read_fossil_table_structured, filter_fossil_taxa_for_sample
    _fossil_records = read_fossil_table_structured(fossil_table) if fossil_table else []
    if _fossil_records and verbose:
        print(f"  Fossil records loaded: {len(_fossil_records)} occurrence(s) from {fossil_table}", flush=True)

    # Benchmark-mode tracker owned here (mirrors run_batch_pipeline's own
    # internal-construction convention), not by the CLI layer. Phase 3 runs
    # samples CONCURRENTLY via ThreadPoolExecutor --
    # ResourceTracker.start_step() assumes one step is open at a time, so
    # per-sample sub-steps there would race. Phase 3 is tracked as ONE coarse
    # step instead (no stage_callback threaded into its per-sample calls);
    # Phase 1 (sequential screening) and Phase 2 (sequential per-group DB
    # build + first-sample run) get real step-level resolution since nothing
    # runs concurrently there.
    tracker = None
    if benchmark:
        from .benchmarking import ResourceTracker
        tracker = ResourceTracker(session_name=shared_db_outdir.name, dataset=f"{len(samples)} samples")
        tracker.set_run_context(
            threads=threads, n_samples=len(samples), threads_per_sample=threads_per_sample,
        )
        tracker.start_step("Phase 1: Screening")

    def _finalize_bench() -> None:
        if tracker is not None:
            from .benchmarking import finalize_benchmark_tracker
            finalize_benchmark_tracker(tracker, shared_db_outdir, benchmark_output, verbose)

    def _guarded(fn, *a, **kw):
        """Call fn(*a, **kw); on any exception, flush whatever benchmark data
        was already collected before letting the exception propagate --
        otherwise a failure partway through Phase 1/2 would silently discard
        it. Every exception-escape path needs its own finalize call, not
        just the bottom of the function (mirrors run_batch_pipeline's own
        benchmark-wiring safeguard)."""
        try:
            return fn(*a, **kw)
        except Exception:
            _finalize_bench()
            raise

    def _sample_lca(s: Dict) -> Dict[str, Any]:
        """Merge global lca_overrides with any per-sample _lca_overrides from the sample sheet."""
        merged = dict(lca_overrides or {})
        merged.update(s.get("_lca_overrides") or {})
        return merged

    # Shared per-sample align+classify config -- same AlignClassifyConfig/
    # run_sample_align_classify adapter run_pipeline's Phase 3/legacy loops
    # already use (batch.py), collapsing this function's own 2 duplicated
    # ~55-70-kwarg run_metagenome_pipeline(...) calls (Phase 2's first-sample
    # build-db, Phase 3's per-remaining-sample align). Screening-only fields
    # (kraken_db, screener, min_kraken_reads, min_kraken_unique_kmers,
    # max_kraken_dup_rate, preprocess_tool, min_length, dedup, adapter_check)
    # are deliberately left at the dataclass's own defaults -- this
    # function has no CLI-level control over them at all (absent from its
    # own signature above), and neither of its 2 call sites passes them
    # either (screening's already done by Phase 1's own direct
    # run_screening_phase() call, unrelated to this config).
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
        emit_unaligned_reads=emit_unaligned_reads,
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
        track_read_fate=track_read_fate,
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
        min_ref_length=min_ref_length,
        skip_db_healthcheck=skip_db_healthcheck,
        mode=mode,
        # Samples may share an outdir and run concurrently: each writes its
        # own per-sample exports, and the shared run-wide files are rebuilt
        # once per outdir after Phase 3 (see the end of this function).
        defer_combined_exports=True,
    )

    # Wave-footer TUI for Phase 1/2's sequential work -- mirrors run_pipeline's
    # own construction (batch.py). Phase 3's concurrent work keeps
    # BatchSamplesDisplay (a fixed slot-grid; LiveBatchDisplay models one
    # active sample and has no multi-slot concept, so it isn't reused there).
    # live_display.stop() is called unconditionally before Phase 3 begins
    # (see the try/finally below), so the hand-off from one display to the
    # other is always clean even if Phase 1/2 raises.
    live_display = LiveBatchDisplay(
        len(samples), global_total=len(samples) * 2, verbose=verbose,
    )
    live_display.start()

    try:
        # ── Phase 1: Screen (or auto-discover) all samples ─────────────────────
        screened: Dict[str, Dict[str, Any]] = {}
        if verbose:
            print(f"\n[batch] Phase 1 — screening {len(samples)} sample(s)", flush=True)
        live_display.set_phase(1, 3, "Screen  (KrakenUniq/Kraken2)", n_samples=len(samples))

        for idx, s in enumerate(samples, start=1):
            sid = s["sample_id"]
            outdir = Path(s["outdir"])

            # Check for an existing screening report (new path first, legacy fallback)
            _sdirs2 = _SampleDirs(outdir, sid)
            report = _find_existing(
                _sdirs2.screen_dir / f"{sid}.krakenuniq.report.txt",
                outdir / "screening" / f"{sid}.krakenuniq.report.txt",
            )
            if not report.exists():
                report = _find_existing(
                    _sdirs2.screen_dir / f"{sid}.kraken2.report.txt",
                    outdir / "screening" / f"{sid}.kraken2.report.txt",
                )
            auto_query = s.get("query") or str(_find_existing(
                _sdirs2.prep_dir / f"{sid}.dedup.fasta",
                outdir / "preprocessing" / f"{sid}.dedup.fasta",
            ))
            if report.exists() and Path(auto_query).exists():
                from .krakenutils import parse_krakenuniq_report
                raw_taxids = parse_krakenuniq_report(
                    report,
                    min_reads=min_kraken_reads,
                    min_unique_kmers=min_kraken_unique_kmers,
                    max_dup_rate=max_kraken_dup_rate,
                )
                if verbose:
                    print(f"  [{sid}] reusing existing screening report: {len(raw_taxids):,} taxids",
                          flush=True)
                screened[sid] = {"query": auto_query, "raw_taxids": raw_taxids}
                # No display calls here -- an instant report-reuse never has an
                # "in progress" period this run (mirrors run_pipeline's own
                # resumed-and-skipped samples, which likewise skip
                # sample_starting/sample_done -- see batch.py's Phase 3
                # "already complete" continue).
            else:
                live_display.sample_starting(idx, sid)
                _screen_t0 = time.time()
                try:
                    result = _guarded(
                        run_screening_phase,
                        query=s.get("query"),
                        fastq_r1=s.get("fastq_r1"),
                        fastq_r2=s.get("fastq_r2"),
                        sample_id=sid,
                        outdir=outdir,
                        kraken_db=kraken_db,
                        screener=screener,
                        min_kraken_reads=min_kraken_reads,
                        min_kraken_unique_kmers=min_kraken_unique_kmers,
                        max_kraken_dup_rate=max_kraken_dup_rate,
                        nodes_path=nodes_path,
                        threads=threads,
                        verbose=verbose,
                        track_dropped_reads=track_dropped_reads,
                        stage_callback=lambda lbl, _sid=sid: live_display.sample_stage(_sid, lbl),
                    )
                except Exception:
                    live_display.sample_failed(sid)
                    raise
                screened[sid] = result
                live_display.sample_done(
                    sid, time.time() - _screen_t0,
                    reads=result.get("preprocess_stats", {}).get("after_dedup", 0) or 0,
                    taxa=len(result["raw_taxids"]),
                )

        # ── Phase 2: Build one shared DB per group ──────────────────────────────
        groups: Dict[str, List[Dict]] = {}
        for s in samples:
            gid = s.get("group_id", "default")
            groups.setdefault(gid, []).append(s)

        group_db_prefixes: Dict[str, Path] = {}
        done_samples: Set[str] = set()

        if verbose:
            print(f"\n[batch] Phase 2 — building {len(groups)} shared DB(s)", flush=True)
        live_display.set_phase(2, 3, "Build shared DB(s)  (blastdbcmd → lastdb)", n_samples=0)

        for _gidx, (gid, group_samples) in enumerate(groups.items(), start=1):
            group_db_dir = shared_db_outdir / gid
            group_db_dir.mkdir(parents=True, exist_ok=True)
            group_db_prefix = group_db_dir / gid
            group_db_prefixes[gid] = group_db_prefix

            if _db_exists(group_db_prefix):
                if verbose:
                    print(f"  [group:{gid}] shared DB exists — skipping build", flush=True)
                continue

            # Union taxids from all samples in this group
            all_taxids: Set[str] = set()
            for s in group_samples:
                all_taxids |= screened[s["sample_id"]]["raw_taxids"]

            if verbose:
                n_sids = [s["sample_id"] for s in group_samples]
                print(
                    f"  [group:{gid}] unioning {len(all_taxids):,} taxids "
                    f"from {len(group_samples)} samples: {', '.join(n_sids)}",
                    flush=True,
                )

            taxid_file = group_db_dir / f"{gid}.taxids.txt"
            taxid_file.write_text(
                "\n".join(sorted(all_taxids)) + "\n", encoding="utf-8"
            )

            if tracker is not None:
                tracker.start_step(f"Phase 2 [{gid}]: build shared DB", phase_tag="Build shared DB(s)")

            # Run full pipeline for the first sample using the unioned taxid file.
            # from_stage='build-db' + taxid_file → skip screen → build DB + align + classify.
            # The DB is placed at group_db_prefix (shared location). Sequential
            # (one group at a time, no concurrency here) so a per-substep
            # stage_callback is safe, unlike Phase 3 below.
            first = group_samples[0]
            fsid = first["sample_id"]

            def _group_stage_cb(label: str, _gid: str = gid, _fsid: str = fsid) -> None:
                live_display.sample_stage(_fsid, label)
                if tracker is not None:
                    tracker.start_step(f"Phase 2 [{_gid}]: {label}", phase_tag="Build shared DB(s)")

            _first_sim_dedup_dropped_path = screened[fsid].get("preprocess_stats", {}).get("dedup_dropped_path")
            _first_after_dedup = screened[fsid].get("preprocess_stats", {}).get("after_dedup")
            _first_fos_taxa, _first_fos_ev = filter_fossil_taxa_for_sample(
                _fossil_records, first.get("site_name"), first.get("age_BP")
            ) if _fossil_records else (None, [])
            live_display.sample_starting(_gidx, fsid)
            _group_t0 = time.time()
            try:
                _group_result = _guarded(
                    run_sample_align_classify,
                    first, align_classify_cfg,
                    query=screened[fsid]["query"],
                    sample_id=fsid,
                    outdir=first["outdir"],
                    from_stage="build-db",
                    taxid_file=str(taxid_file),
                    last_db_prefix=group_db_prefix,
                    threads=threads,
                    last_threads=last_threads,
                    sim_dedup_dropped_path=_first_sim_dedup_dropped_path,
                    after_dedup_override=_first_after_dedup,
                    fossil_taxa_override=_first_fos_taxa if _first_fos_taxa else None,
                    fos_evidence_texts_override=_first_fos_ev if _first_fos_ev else None,
                    lca_overrides=_sample_lca(first),
                    verbose=verbose,
                    stage_callback=_group_stage_cb,
                )
            except Exception:
                live_display.sample_failed(fsid)
                raise
            done_samples.add(fsid)
            # taxa_with_reads (real post-classification count) matches
            # run_pipeline's own sample_done convention (batch.py); falls back
            # to the pre-classification screened-taxid union only if the
            # pipeline result doesn't carry it (e.g. a bare {} in tests).
            _group_taxa = (_group_result or {}).get("taxa_with_reads")
            if _group_taxa is None:
                _group_taxa = len(all_taxids)
            live_display.sample_done(fsid, time.time() - _group_t0, taxa=_group_taxa)
    finally:
        live_display.stop()

    # ── Phase 3: Align + classify remaining samples ────────────────────────────
    import concurrent.futures as _cf
    import queue as _queue

    remaining = [s for s in samples if s["sample_id"] not in done_samples]

    # Auto-compute parallelism from total thread budget
    _tps = max(4, threads_per_sample)        # threads per sample (floor at 4)
    _n_parallel = max(1, threads // _tps)    # how many samples run at once
    _actual_tps = threads // _n_parallel     # evenly distribute (may be > _tps)

    # Phase 3 aligns against an already-built shared DB (from_stage="align"),
    # so blast_db_dir is irrelevant here -- matches the old direct call,
    # which always hardcoded blast_db_dir=None for this exact reason (unlike
    # Phase 2's build-db call above, which needs the real value).
    align_classify_cfg_aligned = replace(align_classify_cfg, blast_db_dir=None)

    if tracker is not None and remaining:
        tracker.start_step(
            f"Phase 3: Align + classify ({len(remaining)} samples, {_n_parallel} concurrent)",
            phase_tag="Align + Classify",
        )

    if verbose and remaining:
        print(
            f"\n[batch] Phase 3 — {len(remaining)} sample(s) to align & classify",
            flush=True,
        )
        if _n_parallel > 1:
            print(
                f"  Thread split: {threads}t total → {_n_parallel} parallel "
                f"× {_actual_tps}t each",
                flush=True,
            )

    display: Optional[BatchSamplesDisplay] = None
    if _n_parallel > 1 and verbose and remaining:
        display = BatchSamplesDisplay(
            total=len(remaining),
            n_slots=_n_parallel,
            threads_per_slot=_actual_tps,
            verbose=True,
        )
        display.start()

    # Slot pool: each running thread claims one slot index, returns it when done
    _slot_pool: _queue.Queue = _queue.Queue()
    for _i in range(_n_parallel):
        _slot_pool.put(_i)

    # --simulation-strict failures at scoring time (outputs were still written).
    _sim_strict_failures: Dict[str, str] = {}

    def _run_one(s: Dict) -> tuple:
        sid = s["sample_id"]
        gid = s.get("group_id", "default")
        db_prefix = group_db_prefixes[gid]
        slot = _slot_pool.get()
        t0 = time.time()
        if display is not None:
            display.slot_start(slot, sid, str(s.get("outdir", "")))
        try:
            _fos_taxa, _fos_ev = filter_fossil_taxa_for_sample(
                _fossil_records, s.get("site_name"), s.get("age_BP")
            ) if _fossil_records else (None, [])
            _sac_result = run_sample_align_classify(
                s, align_classify_cfg_aligned,
                query=screened[sid]["query"],
                sample_id=sid,
                outdir=s["outdir"],
                from_stage="align",
                last_db_prefix=db_prefix,
                threads=_actual_tps,
                last_threads=last_threads or _actual_tps,
                sim_dedup_dropped_path=screened[sid].get("preprocess_stats", {}).get("dedup_dropped_path"),
                after_dedup_override=screened[sid].get("preprocess_stats", {}).get("after_dedup"),
                fossil_taxa_override=_fos_taxa if _fos_taxa else None,
                fos_evidence_texts_override=_fos_ev if _fos_ev else None,
                lca_overrides=_sample_lca(s),
                verbose=(verbose and _n_parallel == 1),
            )
            elapsed = time.time() - t0
            if (_sac_result or {}).get("simulation_strict_failure"):
                _sim_strict_failures[sid] = str(_sac_result["simulation_strict_failure"])
            if display is not None:
                display.slot_done(slot, elapsed, success=True)
            elif verbose:
                print(f"  [batch] [{sid}] done  [{hms(elapsed)}]", flush=True)
            return sid, None
        except Exception as exc:
            elapsed = time.time() - t0
            if display is not None:
                display.slot_done(slot, elapsed, success=False)
            print(f"  [batch] [{sid}] FAILED: {exc}", flush=True)
            return sid, exc
        finally:
            _slot_pool.put(slot)

    errors = []
    try:
        if _n_parallel == 1:
            for s in remaining:
                _sid, exc = _run_one(s)
                if exc is not None:
                    errors.append((_sid, exc))
        else:
            with _cf.ThreadPoolExecutor(max_workers=_n_parallel) as pool:
                futures = {pool.submit(_run_one, s): s["sample_id"] for s in remaining}
                for fut in _cf.as_completed(futures):
                    _sid, exc = fut.result()
                    if exc is not None:
                        errors.append((_sid, exc))
    finally:
        if display is not None:
            display.stop()
        # Runs exactly once regardless of outcome (success, an escaped
        # exception from the executor itself, or falling through to the
        # errors-list raise below) -- per-sample failures inside _run_one
        # never escape this try, so this is the one place that needs it.
        _finalize_bench()
        # Per-sample exports were written as each sample finished; build the
        # shared run-wide files once, covering whichever samples completed.
        from .report import rebuild_combined_exports
        for _outdir in sorted({str(s["outdir"]) for s in samples if s.get("outdir")}):
            try:
                rebuild_combined_exports(_outdir)
            except Exception as exc:  # noqa: BLE001
                errors.append((f"run-wide exports in {_outdir}", exc))

    if errors:
        msg = "\n".join(f"  {sid}: {exc}" for sid, exc in errors)
        raise RuntimeError(
            f"[batch] Phase 3 — {len(errors)} sample(s) failed:\n{msg}"
        )

    if _sim_strict_failures:
        print()
        print(f"  !  --simulation-strict: ground truth NOT fully resolved for "
              f"{len(_sim_strict_failures)} sample(s) (outputs were still written):")
        for _sid, _err in sorted(_sim_strict_failures.items()):
            print(f"  !    {_sid}: {_err}")
        print()
    return {"simulation_strict_failures": _sim_strict_failures}
