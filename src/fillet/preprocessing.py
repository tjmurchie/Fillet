"""Read preprocessing for the Fillet metagenomics pipeline.

Converts raw FASTQ (paired-end or single-end) or BAM files into a deduplicated,
adapter-trimmed, length-filtered FASTA ready for KrakenUniq screening.

Supported tools (in priority order):
  - fastp       — fast, handles PE merging, dedup, adapter trim in one pass
  - AdapterRemoval2 — aDNA gold standard for paired-end collapsing
  - fallback    — Python-only trimming/dedup (no merging; for single-end only)

Ancient DNA note
----------------
For paired-end aDNA libraries, overlapping read pairs must be *merged* (collapsed)
rather than just trimmed. Short aDNA fragments are shorter than 2× read length,
so the reads overlap. Merged reads correctly represent the fragment; unmerged pairs
introduce artificial duplication and biased GC / damage patterns.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Optional, Tuple

# Illumina TruSeq Read 1 and Read 2 adapter sequences
_ADAPTER1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
_ADAPTER2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
_ADAPTER1_SHORT = "AGATCGGAA"  # for hamming-distance extra check
_ADAPTER2_SHORT = "TTCCGATCT"  # RC of _ADAPTER1_SHORT


# ── Tool detection ────────────────────────────────────────────────────────────

def find_preprocessor(preference: str = "auto") -> Tuple[str, str]:
    """Return (binary_path, tool_name) for the best available preprocessor.

    Priority: fastp > AdapterRemoval (unless overridden by preference).
    Checks PATH and common conda/miniforge locations.
    """
    _conda_bins = [
        Path.home() / "miniforge3" / "bin",
        Path.home() / "miniforge3" / "envs" / "ngsLCA" / "bin",
        Path.home() / "miniconda3" / "bin",
        Path("/usr/local/bin"),
    ]
    order = ["fastp", "AdapterRemoval"] if preference == "auto" else [preference]
    for name in order:
        p = shutil.which(name)
        if p:
            return p, name
        for base in _conda_bins:
            candidate = base / name
            if candidate.exists():
                return str(candidate), name
    raise RuntimeError(
        f"No read preprocessor found ({', '.join(order)}).\n"
        "Install with: conda install -c bioconda fastp\n"
        "          or: conda install -c bioconda adapterremoval"
    )


def _find_samtools() -> str:
    p = shutil.which("samtools")
    if p:
        return p
    for base in [Path.home() / "miniforge3" / "bin", Path("/usr/local/bin")]:
        c = base / "samtools"
        if c.exists():
            return str(c)
    raise RuntimeError("samtools not found in PATH. Install with: conda install -c bioconda samtools")


# ── BAM → FASTA ───────────────────────────────────────────────────────────────

def bam_to_fasta(
    bam_path: str | Path,
    fasta_path: str | Path,
    min_length: int = 24,
    mapped_only: bool = False,
    unmapped_only: bool = False,
) -> int:
    """Extract reads from a BAM file and write to FASTA.

    By default all reads are extracted. Use mapped_only or unmapped_only
    to restrict to one class.

    Returns the number of sequences written.
    """
    samtools = _find_samtools()
    bam_path = Path(bam_path)
    fasta_path = Path(fasta_path)
    fasta_path.parent.mkdir(parents=True, exist_ok=True)

    flag_filter = []
    if mapped_only:
        flag_filter = ["-F", "4"]    # exclude unmapped
    elif unmapped_only:
        flag_filter = ["-f", "4"]    # require unmapped

    cmd = [samtools, "view"] + flag_filter + ["-F", "256", str(bam_path)]
    n = 0
    with fasta_path.open("w", encoding="utf-8") as out:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        assert proc.stdout is not None
        for raw in proc.stdout:
            fields = raw.split(b"\t")
            if len(fields) < 10:
                continue
            name = fields[0].decode("utf-8", errors="replace")
            seq = fields[9].decode("utf-8", errors="replace")
            if len(seq) >= min_length:
                out.write(f">{name}\n{seq}\n")
                n += 1
        proc.wait()
        if proc.returncode != 0:
            raise RuntimeError(f"samtools view failed on {bam_path}")
    return n


# ── FASTQ utilities ───────────────────────────────────────────────────────────

def _open_fastq(path: str | Path):
    p = str(path)
    if p.endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, "r", encoding="utf-8")


def fastq_to_fasta(
    fastq_path: str | Path,
    fasta_path: str | Path,
    min_length: int = 24,
    append: bool = False,
    mate_suffix: Optional[str] = None,
) -> int:
    """Convert a (possibly gzipped) FASTQ to FASTA, dropping reads shorter than min_length.

    mate_suffix: appended to each read name (e.g. "/1", "/2") unless the name
    already ends with it -- real Illumina/bcl2fastq2 headers put the mate
    number in a SPACE-separated descriptor (`@<id> <mate>:N:0:<index>`), which
    this function's own whitespace-split name parsing below silently drops,
    so R1 and R2 of an unmerged pair would otherwise write the IDENTICAL name
    into a shared FASTA and get incorrectly grouped as one read downstream
    (`io.py:group_hits_by_read` groups purely by read_id equality). Only
    needed by callers writing separate mates into the same FASTA (unmerged PE
    reads); the primary merged-read path has no such collision since each
    merged pair already collapses to one name.
    """
    fasta_path = Path(fasta_path)
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    mode = "a" if append else "w"
    with _open_fastq(fastq_path) as fq, fasta_path.open(mode, encoding="utf-8") as fa:
        while True:
            header = fq.readline()
            if not header:
                break
            seq = fq.readline().rstrip("\n")
            fq.readline()   # +
            fq.readline()   # qual
            if len(seq) >= min_length:
                name = header[1:].rstrip("\n").split()[0]
                if mate_suffix and not name.endswith(mate_suffix):
                    name += mate_suffix
                fa.write(f">{name}\n{seq}\n")
                n += 1
    return n


# ── Adapter extra-check ────────────────────────────────────────────────────────

def _hamming_contains(seq: str, pattern: str, max_mm: int) -> bool:
    """Return True if pattern appears anywhere in seq with ≤ max_mm mismatches."""
    plen = len(pattern)
    for i in range(len(seq) - plen + 1):
        mm = sum(a != b for a, b in zip(seq[i:i + plen], pattern))
        if mm <= max_mm:
            return True
    return False


def filter_adapters_fasta(
    input_path: str | Path,
    output_path: str | Path,
    max_mismatches: int = 1,
) -> Tuple[int, int]:
    """Remove FASTA records containing adapter sequence with up to max_mismatches.

    Checks for AGATCGGAA and TTCCGATCT (RC) — Illumina TruSeq 9-mer signature.
    Returns (n_in, n_removed).
    """
    input_path = Path(input_path)
    output_path = Path(output_path)
    n_in = n_removed = 0
    current_name = current_seq = ""

    def _flush(name: str, seq: str, out) -> int:
        nonlocal n_in, n_removed
        if not name:
            return 0
        n_in += 1
        if (
            _hamming_contains(seq, _ADAPTER1_SHORT, max_mismatches)
            or _hamming_contains(seq, _ADAPTER2_SHORT, max_mismatches)
        ):
            n_removed += 1
            return 0
        out.write(f">{name}\n{seq}\n")
        return 1

    with input_path.open("r", encoding="utf-8") as inp, \
         output_path.open("w", encoding="utf-8") as out:
        for line in inp:
            line = line.rstrip("\n")
            if line.startswith(">"):
                _flush(current_name, current_seq, out)
                current_name = line[1:]
                current_seq = ""
            else:
                current_seq += line
        _flush(current_name, current_seq, out)

    return n_in, n_removed


# ── Deduplication ─────────────────────────────────────────────────────────────

def dedup_fasta(
    input_path: str | Path,
    output_path: str | Path,
    dropped_path: Optional[str | Path] = None,
) -> Tuple[int, int]:
    """Exact-sequence deduplication of a FASTA file.

    Keeps the first occurrence of each unique sequence (case-insensitive).
    Returns (n_in, n_unique).

    Parameters
    ----------
    dropped_path : if given, write one dropped read name per line to this file.
    """
    input_path = Path(input_path)
    output_path = Path(output_path)
    seen: set = set()
    n_in = n_unique = 0
    current_name = current_seq = ""
    dropped_fh = open(dropped_path, "w", encoding="utf-8") if dropped_path else None

    def _flush(name: str, seq: str, out) -> None:
        nonlocal n_in, n_unique
        if not name:
            return
        n_in += 1
        key = seq.upper()
        if key not in seen:
            seen.add(key)
            out.write(f">{name}\n{seq}\n")
            n_unique += 1
        elif dropped_fh is not None:
            dropped_fh.write(name + "\n")

    try:
        with input_path.open("r", encoding="utf-8") as inp, \
             output_path.open("w", encoding="utf-8") as out:
            for line in inp:
                line = line.rstrip("\n")
                if line.startswith(">"):
                    _flush(current_name, current_seq, out)
                    current_name = line[1:]
                    current_seq = ""
                else:
                    current_seq += line
            _flush(current_name, current_seq, out)
    finally:
        if dropped_fh is not None:
            dropped_fh.close()

    return n_in, n_unique


# ── fastp ─────────────────────────────────────────────────────────────────────

def run_fastp(
    r1: str | Path,
    r2: Optional[str | Path],
    outdir: str | Path,
    prefix: str,
    min_length: int = 24,
    threads: int = 16,
    dedup: bool = True,
    poly_g_trim: bool = False,
    log_path: Optional[str | Path] = None,
    binary: str = "fastp",
) -> Tuple[Path, Optional[Path], Optional[Path]]:
    """Run fastp with PE merging (if r2 given).

    Returns (merged_fq, unmerged_r1, unmerged_r2).  For PE input, reads that
    do not overlap are kept in unmerged_r1 / unmerged_r2 so callers can
    include them rather than discarding them.  For single-end input, the last
    two elements are None.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    merged_fq = outdir / f"{prefix}.merged.fastq.gz"
    json_out = outdir / f"{prefix}.fastp.json"
    html_out = outdir / f"{prefix}.fastp.html"

    cmd = [
        binary,
        "--in1", str(r1),
        "--adapter_sequence", _ADAPTER1,
        "--length_required", str(min_length),
        "--thread", str(threads),
        "--json", str(json_out),
        "--html", str(html_out),
        "--disable_quality_filtering",   # length filter is primary; quality is handled by aDNA train file
    ]

    if r2:
        unmerged_r1 = outdir / f"{prefix}.unmerged_r1.fastq.gz"
        unmerged_r2 = outdir / f"{prefix}.unmerged_r2.fastq.gz"
        cmd += [
            "--in2", str(r2),
            "--adapter_sequence_r2", _ADAPTER2,
            "--merge",
            "--merged_out", str(merged_fq),
            "--out1", str(unmerged_r1),
            "--out2", str(unmerged_r2),
            "--failed_out", "/dev/null",
        ]
    else:
        unmerged_r1 = unmerged_r2 = None
        cmd += ["--out1", str(merged_fq)]

    if dedup:
        cmd.append("--dedup")

    if poly_g_trim:
        # 2-colour chemistry (NextSeq/NovaSeq) produces poly-G artefacts in low-quality regions
        cmd.extend(["--trim_poly_g", "--poly_g_min_len", "10"])

    if log_path:
        with open(log_path, "a", encoding="utf-8") as log:
            log.write("[fastp] " + " ".join(cmd) + "\n")
            log.flush()
            subprocess.check_call(cmd, stdout=log, stderr=subprocess.STDOUT)
    else:
        subprocess.check_call(cmd)

    return merged_fq, unmerged_r1, unmerged_r2


def _parse_fastp_stats(json_path: str | Path) -> dict:
    """Pull the read-funnel counts out of fastp's JSON report.

    Returns a dict with any of: raw_reads (total input reads, both mates for PE),
    adapter_trimmed_reads, fastp_merged_reads.  Empty on any read/parse failure.
    """
    out: dict = {}
    try:
        with open(json_path, "r", encoding="utf-8") as fh:
            d = json.load(fh)
    except (OSError, ValueError):
        return out
    bf = d.get("summary", {}).get("before_filtering", {})
    if isinstance(bf.get("total_reads"), int):
        out["raw_reads"] = bf["total_reads"]
    ac = d.get("adapter_cutting", {})
    if isinstance(ac.get("adapter_trimmed_reads"), int):
        out["adapter_trimmed_reads"] = ac["adapter_trimmed_reads"]
    mf = d.get("merged_and_filtered", {})
    if isinstance(mf.get("total_reads"), int):
        out["fastp_merged_reads"] = mf["total_reads"]
    return out


# ── AdapterRemoval2 ───────────────────────────────────────────────────────────

def run_adapterremoval(
    r1: str | Path,
    r2: Optional[str | Path],
    outdir: str | Path,
    prefix: str,
    min_length: int = 24,
    threads: int = 16,
    log_path: Optional[str | Path] = None,
    binary: str = "AdapterRemoval",
) -> Tuple[Path, Optional[Path], Optional[Path]]:
    """Run AdapterRemoval2 with aDNA paired-end collapse settings.

    Returns (merged_fq, pair1_fq, pair2_fq).  For PE input, non-overlapping
    pairs are returned as pair1_fq / pair2_fq so callers can include them.
    For SE input, the last two elements are None.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    base = outdir / prefix

    cmd = [
        binary,
        "--file1", str(r1),
        "--basename", str(base),
        "--adapter1", _ADAPTER1,
        "--gzip",
        "--minlength", str(min_length),
        "--trimqualities",
        "--threads", str(threads),
    ]
    if r2:
        cmd += [
            "--file2", str(r2),
            "--adapter2", _ADAPTER2,
            "--collapse",          # merge overlapping PE reads
        ]

    if log_path:
        with open(log_path, "a", encoding="utf-8") as log:
            log.write("[AdapterRemoval] " + " ".join(cmd) + "\n")
            log.flush()
            subprocess.check_call(cmd, stdout=log, stderr=subprocess.STDOUT)
    else:
        subprocess.check_call(cmd)

    if r2:
        # AdapterRemoval2 names: {basename}.collapsed.gz + {basename}.collapsed.truncated.gz
        # Combine both into one merged file
        merged_fq = outdir / f"{prefix}.merged.fastq.gz"
        with gzip.open(merged_fq, "wb") as out:
            for suffix in [".collapsed.gz", ".collapsed.truncated.gz"]:
                p = outdir / f"{prefix}{suffix}"
                if p.exists():
                    with gzip.open(p, "rb") as src:
                        shutil.copyfileobj(src, out)
        # Non-overlapping pairs
        pair1 = outdir / f"{prefix}.pair1.truncated.gz"
        pair2 = outdir / f"{prefix}.pair2.truncated.gz"
        return merged_fq, pair1 if pair1.exists() else None, pair2 if pair2.exists() else None
    else:
        return outdir / f"{prefix}.truncated.gz", None, None


# ── Main entry point ──────────────────────────────────────────────────────────

def preprocess_reads(
    outdir: str | Path,
    prefix: str,
    r1: Optional[str | Path] = None,
    r2: Optional[str | Path] = None,
    bam: Optional[str | Path] = None,
    min_length: int = 24,
    threads: int = 16,
    tool: str = "auto",
    dedup: bool = True,
    adapter_check: bool = True,
    poly_g_trim: bool = False,
    log_path: Optional[str | Path] = None,
    track_dropped_reads: bool = False,
) -> Tuple[Path, dict]:
    """Full preprocessing pipeline: raw input → clean FASTA for Fillet.

    Parameters
    ----------
    r1, r2 : paired-end FASTQ paths (r2=None for single-end/pre-merged)
    bam    : BAM file input (alternative to FASTQ)
    tool   : "fastp", "AdapterRemoval", or "auto" (prefers fastp)
    dedup  : perform exact-sequence deduplication (FASTA level; always on)
    adapter_check : extra Hamming-1 adapter remnant filter after primary trimming

    Returns
    -------
    (fasta_path, stats_dict)  where stats_dict has keys:
        raw_reads, after_trim, after_adapter_check, after_dedup
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    stats: dict = {}

    if bam is not None:
        # Path 1: BAM → FASTA (samtools) — reads are already trimmed/merged by eager
        raw_fasta = outdir / f"{prefix}.from_bam.fasta"
        n = bam_to_fasta(bam, raw_fasta, min_length=min_length)
        stats["raw_reads"] = n
        stats["after_trim"] = n
        work_fasta = raw_fasta

    elif r1 is not None:
        # Path 2: FASTQ → trim/merge → FASTQ → FASTA
        binary, tool_name = find_preprocessor(tool)

        fastp_stats: dict = {}
        if tool_name == "fastp":
            merged_fq, unmerged_r1, unmerged_r2 = run_fastp(
                r1=r1, r2=r2, outdir=outdir, prefix=prefix,
                min_length=min_length, threads=threads,
                dedup=False,        # we do FASTA-level dedup ourselves for full control
                poly_g_trim=poly_g_trim,
                log_path=log_path, binary=binary,
            )
            # fastp's JSON carries the pre-trim counts the file-based counting can't see.
            fastp_stats = _parse_fastp_stats(outdir / f"{prefix}.fastp.json")
        else:
            merged_fq, unmerged_r1, unmerged_r2 = run_adapterremoval(
                r1=r1, r2=r2, outdir=outdir, prefix=prefix,
                min_length=min_length, threads=threads,
                log_path=log_path, binary=binary,
            )

        trimmed_fasta = outdir / f"{prefix}.trimmed.fasta"
        n_trimmed = fastq_to_fasta(merged_fq, trimmed_fasta, min_length=min_length)

        # Append non-overlapping reads — they still carry taxonomic signal.
        # mate_suffix disambiguates R1 from R2 in the shared FASTA -- real
        # Illumina headers have no whitespace-free mate marker (see
        # fastq_to_fasta's own docstring), so without this R1 and R2 of the
        # same unmerged pair would write the identical name and get silently
        # grouped as one read downstream.
        n_unmerged = 0
        for mate_num, unm in enumerate((unmerged_r1, unmerged_r2), start=1):
            if unm and unm.exists() and unm.stat().st_size > 0:
                n_unmerged += fastq_to_fasta(
                    unm, trimmed_fasta, min_length=min_length, append=True,
                    mate_suffix=f"/{mate_num}",
                )
                unm.unlink(missing_ok=True)

        stats["raw_reads"] = fastp_stats.get("raw_reads")   # total input reads (both mates for PE)
        if "adapter_trimmed_reads" in fastp_stats:
            stats["adapter_trimmed_reads"] = fastp_stats["adapter_trimmed_reads"]
        stats["merged_reads"] = n_trimmed          # overlapping PE pairs collapsed to one read
        stats["after_trim"] = n_trimmed + n_unmerged
        if n_unmerged:
            stats["unmerged_reads"] = n_unmerged
        work_fasta = trimmed_fasta

    else:
        raise ValueError("Provide r1/r2 (FASTQ) or bam as input to preprocess_reads")

    # Extra adapter remnant check (Hamming-1 on AGATCGGAA / TTCCGATCT)
    if adapter_check:
        checked_fasta = outdir / f"{prefix}.adapter-checked.fasta"
        n_in, n_removed = filter_adapters_fasta(work_fasta, checked_fasta)
        stats["after_adapter_check"] = n_in - n_removed
        if n_removed > 0:
            work_fasta = checked_fasta
    else:
        stats["after_adapter_check"] = stats.get("after_trim")

    # Exact-sequence deduplication
    if dedup:
        dedup_fasta_path = outdir / f"{prefix}.dedup.fasta"
        dropped_path = outdir / f"{prefix}.dedup_dropped.txt" if track_dropped_reads else None
        n_in, n_unique = dedup_fasta(work_fasta, dedup_fasta_path, dropped_path=dropped_path)
        stats["after_dedup"] = n_unique
        stats["dedup_dropped"] = n_in - n_unique
        if dropped_path:
            stats["dedup_dropped_path"] = str(dropped_path)
        final_fasta = dedup_fasta_path
    else:
        stats["after_dedup"] = stats.get("after_adapter_check")
        stats["dedup_dropped"] = 0
        final_fasta = work_fasta

    return final_fasta, stats
