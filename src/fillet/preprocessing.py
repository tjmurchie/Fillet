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
import shutil
import subprocess
from pathlib import Path
from typing import Optional, Tuple

# Illumina TruSeq Read 1 and Read 2 adapter sequences
_ADAPTER1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
_ADAPTER2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
_ADAPTER1_SHORT = "AGATCGGAA"  # for hamming-distance extra check
_ADAPTER2_SHORT = "TTCCGATCT"  # RC of _ADAPTER1_SHORT


# ── Tool detection ────────────────────────────────────────────────────────────

def extra_bin_dirs() -> list:
    """Folders searched after PATH for the trimming tools (shared with the launch wizard's tool detection)."""
    return [
        Path.home() / "miniforge3" / "bin",
        Path.home() / "miniforge3" / "envs" / "ngsLCA" / "bin",
        Path.home() / "miniconda3" / "bin",
        Path("/usr/local/bin"),
    ]


def find_preprocessor(preference: str = "auto") -> Tuple[str, str]:
    """Return (binary_path, tool_name) for the best available preprocessor.

    Priority: fastp > AdapterRemoval (unless overridden by preference).
    Checks PATH and common conda/miniforge locations.
    """
    _conda_bins = extra_bin_dirs()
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
    origin_path: Optional[str | Path] = None,
    origin_mate: str = "",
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

    origin_path: if given, append "read_id\tmate" for every read WRITTEN by
    this call to this TSV, tagged with *origin_mate* (e.g. "merged", "R1",
    "singleton") -- read-fate ledger plan Part 3, Gap C3. Written inline in
    the same pass as the FASTA itself (no re-read), always in append mode
    regardless of *append* (preprocess_reads() calls this once per source
    file and expects the manifest to accumulate across all of them).
    """
    fasta_path = Path(fasta_path)
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    mode = "a" if append else "w"
    origin_fh = open(origin_path, "a", encoding="utf-8") if origin_path else None
    try:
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
                    if origin_fh is not None:
                        origin_fh.write(f"{name}\t{origin_mate}\n")
    finally:
        if origin_fh is not None:
            origin_fh.close()
    return n


# ── Adapter extra-check ────────────────────────────────────────────────────────

def _hamming_find(seq: str, pattern: str, max_mm: int) -> Optional[Tuple[int, int]]:
    """Return (offset, mismatches) for the first position where *pattern*
    matches *seq* with <= max_mm mismatches, or None if no such position
    exists."""
    plen = len(pattern)
    for i in range(len(seq) - plen + 1):
        mm = sum(a != b for a, b in zip(seq[i:i + plen], pattern))
        if mm <= max_mm:
            return i, mm
    return None


def _hamming_contains(seq: str, pattern: str, max_mm: int) -> bool:
    """Return True if pattern appears anywhere in seq with ≤ max_mm mismatches."""
    return _hamming_find(seq, pattern, max_mm) is not None


def filter_adapters_fasta(
    input_path: str | Path,
    output_path: str | Path,
    max_mismatches: int = 1,
    dropped_path: Optional[str | Path] = None,
) -> Tuple[int, int]:
    """Remove FASTA records containing adapter sequence with up to max_mismatches.

    Checks for AGATCGGAA and TTCCGATCT (RC) — Illumina TruSeq 9-mer signature.
    Returns (n_in, n_removed).

    Parameters
    ----------
    dropped_path : if given, write one dropped read per line to this TSV
        (read_id, sequence, pattern, offset, mismatches) instead of
        discarding the ID and sequence entirely (read-fate ledger plan Part
        3, Gap C4).
    """
    input_path = Path(input_path)
    output_path = Path(output_path)
    n_in = n_removed = 0
    current_name = current_seq = ""
    dropped_fh = open(dropped_path, "w", encoding="utf-8") if dropped_path else None
    if dropped_fh is not None:
        dropped_fh.write("read_id\tsequence\tpattern\toffset\tmismatches\n")

    def _flush(name: str, seq: str, out) -> int:
        nonlocal n_in, n_removed
        if not name:
            return 0
        n_in += 1
        hit = _hamming_find(seq, _ADAPTER1_SHORT, max_mismatches)
        pattern = _ADAPTER1_SHORT
        if hit is None:
            hit = _hamming_find(seq, _ADAPTER2_SHORT, max_mismatches)
            pattern = _ADAPTER2_SHORT
        if hit is not None:
            n_removed += 1
            if dropped_fh is not None:
                offset, mismatches = hit
                dropped_fh.write(f"{name}\t{seq}\t{pattern}\t{offset}\t{mismatches}\n")
            return 0
        out.write(f">{name}\n{seq}\n")
        return 1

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

    return n_in, n_removed


# ── Deduplication ─────────────────────────────────────────────────────────────

def dedup_fasta(
    input_path: str | Path,
    output_path: str | Path,
    dropped_path: Optional[str | Path] = None,
    dropped_tsv_path: Optional[str | Path] = None,
) -> Tuple[int, int]:
    """Exact-sequence deduplication of a FASTA file.

    Keeps the first occurrence of each unique sequence (case-insensitive).
    Returns (n_in, n_unique).

    `seen` is keyed by a blake2b digest of the uppercased sequence
    (digest_size=16), not the sequence itself -- this REDUCES memory (the
    prior implementation held every unique sequence in full) while making it
    affordable to also track which representative read each duplicate
    matches, for dropped_tsv_path below. Collision probability at 50M
    sequences ~ 10^-24 (128-bit digest, birthday bound), negligible next to
    any other error source in this pipeline.

    Parameters
    ----------
    dropped_path : if given, write one dropped read NAME per line to this
        file (legacy format, unchanged by the blake2b switch above) --
        consumed by simulation.load_dedup_dropped_ids() for
        --track-dropped-reads' true-negative accounting.
    dropped_tsv_path : if given, write a richer TSV (read_id, duplicate_of,
        sequence) for every dropped read -- the read-fate ledger's raw
        material (plan Part 3, Gap C5). Independent of dropped_path/
        track_dropped_reads above; either, both, or neither may be given.
    """
    input_path = Path(input_path)
    output_path = Path(output_path)
    seen: dict = {}   # blake2b(sequence) -> representative read_id
    n_in = n_unique = 0
    current_name = current_seq = ""
    dropped_fh = open(dropped_path, "w", encoding="utf-8") if dropped_path else None
    dropped_tsv_fh = open(dropped_tsv_path, "w", encoding="utf-8") if dropped_tsv_path else None
    if dropped_tsv_fh is not None:
        dropped_tsv_fh.write("read_id\tduplicate_of\tsequence\n")

    def _flush(name: str, seq: str, out) -> None:
        nonlocal n_in, n_unique
        if not name:
            return
        n_in += 1
        key = hashlib.blake2b(seq.upper().encode("utf-8"), digest_size=16).digest()
        rep = seen.get(key)
        if rep is None:
            seen[key] = name
            out.write(f">{name}\n{seq}\n")
            n_unique += 1
        else:
            if dropped_fh is not None:
                dropped_fh.write(name + "\n")
            if dropped_tsv_fh is not None:
                dropped_tsv_fh.write(f"{name}\t{rep}\t{seq}\n")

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
        if dropped_tsv_fh is not None:
            dropped_tsv_fh.close()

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
    failed_out: Optional[str | Path] = None,
    skip_adapter_trim: bool = False,
    skip_merge: bool = False,
) -> Tuple[Optional[Path], Optional[Path], Optional[Path]]:
    """Run fastp with PE merging (if r2 given).

    Returns (merged_fq, unmerged_r1, unmerged_r2).  For PE input, reads that
    do not overlap are kept in unmerged_r1 / unmerged_r2 so callers can
    include them rather than discarding them.  For single-end input, the last
    two elements are None.

    Parameters
    ----------
    failed_out : if given, fastp writes every read that fails its own
        internal filters (length/quality/N-content/complexity) here, each
        tagged with a `failed_<reason>` token in its header -- read-fate
        ledger plan Part 3, Gap C1. Defaults to `/dev/null` for PE input
        (matching prior behavior exactly) and is omitted entirely for SE
        input when not given (also matching prior behavior) -- this is a
        pure wiring change, not a new default.
    skip_adapter_trim : pass fastp's own --disable_adapter_trimming instead
        of --adapter_sequence(_r2) -- for input already adapter-trimmed by an
        external pipeline (dataset-onramps plan). Quality trimming/merging is
        unaffected.
    skip_merge : for PE input, omit --merge/--merged_out entirely -- reads
        are written only via --out1/--out2 (i.e. ALL reads become "unmerged"
        R1/R2 pairs, not just non-overlapping ones). merged_fq is returned as
        None in this case (there is no merged bucket at all). No effect for
        SE input, which never merges.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    merged_fq: Optional[Path] = outdir / f"{prefix}.merged.fastq.gz"
    json_out = outdir / f"{prefix}.fastp.json"
    html_out = outdir / f"{prefix}.fastp.html"

    cmd = [
        binary,
        "--in1", str(r1),
        "--length_required", str(min_length),
        "--thread", str(threads),
        "--json", str(json_out),
        "--html", str(html_out),
        "--disable_quality_filtering",   # length filter is primary; quality is handled by aDNA train file
    ]
    if skip_adapter_trim:
        cmd.append("--disable_adapter_trimming")
    else:
        cmd += ["--adapter_sequence", _ADAPTER1]

    if r2:
        unmerged_r1 = outdir / f"{prefix}.unmerged_r1.fastq.gz"
        unmerged_r2 = outdir / f"{prefix}.unmerged_r2.fastq.gz"
        cmd += ["--in2", str(r2)]
        if not skip_adapter_trim:
            cmd += ["--adapter_sequence_r2", _ADAPTER2]
        if skip_merge:
            merged_fq = None   # no merge attempted -- everything is unmerged R1/R2
        else:
            cmd += ["--merge", "--merged_out", str(merged_fq)]
        cmd += [
            "--out1", str(unmerged_r1),
            "--out2", str(unmerged_r2),
            "--failed_out", str(failed_out) if failed_out else "/dev/null",
        ]
    else:
        unmerged_r1 = unmerged_r2 = None
        cmd += ["--out1", str(merged_fq)]
        if failed_out:
            cmd += ["--failed_out", str(failed_out)]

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
    skip_adapter_trim: bool = False,
    skip_merge: bool = False,
) -> Tuple[Optional[Path], Optional[Path], Optional[Path]]:
    """Run AdapterRemoval2 with aDNA paired-end collapse settings.

    Returns (merged_fq, pair1_fq, pair2_fq).  For PE input, non-overlapping
    pairs are returned as pair1_fq / pair2_fq so callers can include them.
    For SE input, the last two elements are None.

    skip_adapter_trim : omit --adapter1/--adapter2 entirely (quality
        trimming/collapsing still run) -- for input already adapter-trimmed
        by an external pipeline (dataset-onramps plan).
    skip_merge : omit --collapse for PE input -- AdapterRemoval2 then never
        attempts to overlap-merge pairs; its normal --pair1/--pair2 truncated
        output holds ALL trimmed reads (not just non-overlapping ones), and
        no .collapsed*.gz files are produced. merged_fq is returned as None
        in this case. No effect for SE input, which never collapses.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    base = outdir / prefix

    cmd = [
        binary,
        "--file1", str(r1),
        "--basename", str(base),
        "--gzip",
        "--minlength", str(min_length),
        "--trimqualities",
        "--threads", str(threads),
    ]
    if not skip_adapter_trim:
        cmd += ["--adapter1", _ADAPTER1]
    if r2:
        cmd += ["--file2", str(r2)]
        if not skip_adapter_trim:
            cmd += ["--adapter2", _ADAPTER2]
        if not skip_merge:
            cmd += ["--collapse"]          # merge overlapping PE reads

    if log_path:
        with open(log_path, "a", encoding="utf-8") as log:
            log.write("[AdapterRemoval] " + " ".join(cmd) + "\n")
            log.flush()
            subprocess.check_call(cmd, stdout=log, stderr=subprocess.STDOUT)
    else:
        subprocess.check_call(cmd)

    if r2:
        pair1 = outdir / f"{prefix}.pair1.truncated.gz"
        pair2 = outdir / f"{prefix}.pair2.truncated.gz"
        if skip_merge:
            # No --collapse was requested -- there is no collapsed/merged
            # bucket at all; pair1/pair2 truncated hold ALL trimmed reads.
            return None, pair1 if pair1.exists() else None, pair2 if pair2.exists() else None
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
    track_read_fate: bool = False,
    skip_adapter_trim: bool = False,
    skip_merge: bool = False,
    skip_dedup: bool = False,
) -> Tuple[Path, dict]:
    """Full preprocessing pipeline: raw input → clean FASTA for Fillet.

    Parameters
    ----------
    r1, r2 : paired-end FASTQ paths (r2=None for single-end/pre-merged)
    bam    : BAM file input (alternative to FASTQ)
    tool   : "fastp", "AdapterRemoval", or "auto" (prefers fastp)
    dedup  : perform exact-sequence deduplication (FASTA level; always on)
    adapter_check : extra Hamming-1 adapter remnant filter after primary trimming
    track_dropped_reads : simulation-oriented (--simulation's true-negative
        scoring); writes only {prefix}.dedup_dropped.txt (bare read-ID list).
    track_read_fate : read-fate ledger-oriented (distinct from
        track_dropped_reads above); turns on, as a unit: fastp's
        --failed_out (raw sequence + exact reason for every fastp-internal
        drop), filter_adapters_fasta's widened dropped TSV (pattern/offset/
        mismatches), dedup_fasta's widened dropped TSV (duplicate_of +
        sequence), and a per-read origin TSV recording which source file
        (merged/R1/R2/singleton) each read in the final FASTA came from.
    skip_adapter_trim : per-sample dataset-onramps flag (batch_metadata.tsv
        column of the same name) -- the FASTQ is already adapter-trimmed by
        an external pipeline. Passes fastp's --disable_adapter_trimming, or
        omits AdapterRemoval2's --adapter1/--adapter2. No effect for BAM
        input (bam is never re-trimmed regardless of this flag). Default
        False is byte-for-byte identical to pre-existing behavior.
    skip_merge : per-sample dataset-onramps flag -- the FASTQ's PE reads are
        already merged/collapsed externally (or the caller wants them kept
        as unmerged pairs). Omits fastp's --merge/--merged_out or
        AdapterRemoval2's --collapse; all reads are then handled through the
        same "unmerged mates kept" bucket this funnel already has for
        non-overlapping reads. No effect for BAM input or single-end FASTQ
        (neither ever merges). Default False is byte-for-byte identical to
        pre-existing behavior.
    skip_dedup : per-sample dataset-onramps flag -- the FASTA is already
        deduplicated externally. Skips the dedup_fasta() call (combines with
        the pre-existing `dedup` toggle: the step runs only if `dedup=True`
        AND `skip_dedup=False`). filter_adapters_fasta() (adapter-remnant
        safety net) always still runs regardless of any of these 3 flags.
        Default False is byte-for-byte identical to pre-existing behavior.

    When both skip_adapter_trim and skip_merge are True for FASTQ (non-BAM)
    input, fastp/AdapterRemoval2 are not invoked at all -- the FASTQ(s) are
    converted straight to FASTA, the same treatment BAM input already gets
    (avoids a wasteful no-op subprocess call for fully pre-processed input).

    Returns
    -------
    (fasta_path, stats_dict)  where stats_dict has keys:
        raw_reads, after_trim, after_adapter_check, after_dedup, and
        (only when the corresponding flag is True) adapter_trim_skipped,
        merge_skipped, dedup_skipped -- so a skipped stage's unchanged count
        is never mistaken for evidence that real processing happened.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    stats: dict = {}

    # Per-read origin (merged/R1/R2/singleton) manifest -- read-fate ledger
    # plan Part 3, Gap C3. Truncated fresh here since fastq_to_fasta() below
    # only ever appends to it across the several source files a sample's
    # reads can come from.
    origin_path = outdir / f"{prefix}.read_origin.tsv" if track_read_fate else None
    if origin_path is not None:
        origin_path.write_text("read_id\tmate\n", encoding="utf-8")

    if bam is not None:
        # Path 1: BAM → FASTA (samtools) — reads are already trimmed/merged by eager.
        # No merged/unmerged distinction exists for pre-processed BAM input, so
        # track_read_fate's per-read origin manifest is not populated here.
        raw_fasta = outdir / f"{prefix}.from_bam.fasta"
        n = bam_to_fasta(bam, raw_fasta, min_length=min_length)
        stats["raw_reads"] = n
        stats["after_trim"] = n
        work_fasta = raw_fasta

    elif r1 is not None and skip_adapter_trim and skip_merge:
        # Path 2a: fully pre-processed FASTQ (dataset-onramps plan) -- both
        # adapter-trim and merge are already done externally, so fastp/
        # AdapterRemoval2 would be a wasteful no-op subprocess call. Convert
        # straight to FASTA, the same treatment BAM input already gets above.
        trimmed_fasta = outdir / f"{prefix}.trimmed.fasta"
        if r2 is not None:
            n_r1 = fastq_to_fasta(
                r1, trimmed_fasta, min_length=min_length, mate_suffix="/1",
                origin_path=origin_path, origin_mate="R1",
            )
            n_r2 = fastq_to_fasta(
                r2, trimmed_fasta, min_length=min_length, append=True,
                mate_suffix="/2",
                origin_path=origin_path, origin_mate="R2",
            )
            n_total = n_r1 + n_r2
            stats["merged_reads"] = 0
            stats["unmerged_reads"] = n_total
        else:
            n_total = fastq_to_fasta(
                r1, trimmed_fasta, min_length=min_length,
                origin_path=origin_path, origin_mate="merged",
            )
            stats["merged_reads"] = n_total
        stats["raw_reads"] = n_total
        stats["after_trim"] = n_total
        stats["adapter_trim_skipped"] = True
        stats["merge_skipped"] = True
        work_fasta = trimmed_fasta

    elif r1 is not None:
        # Path 2b: FASTQ → trim/merge → FASTQ → FASTA
        binary, tool_name = find_preprocessor(tool)

        fastp_stats: dict = {}
        if tool_name == "fastp":
            failed_out = outdir / f"{prefix}.fastp_failed.fastq.gz" if track_read_fate else None
            merged_fq, unmerged_r1, unmerged_r2 = run_fastp(
                r1=r1, r2=r2, outdir=outdir, prefix=prefix,
                min_length=min_length, threads=threads,
                dedup=False,        # we do FASTA-level dedup ourselves for full control
                poly_g_trim=poly_g_trim,
                log_path=log_path, binary=binary,
                failed_out=failed_out,
                skip_adapter_trim=skip_adapter_trim,
                skip_merge=skip_merge,
            )
            # fastp's JSON carries the pre-trim counts the file-based counting can't see.
            fastp_stats = _parse_fastp_stats(outdir / f"{prefix}.fastp.json")
            if failed_out is not None and failed_out.exists() and failed_out.stat().st_size > 0:
                stats["fastp_failed_path"] = str(failed_out)
            singleton_fq = None
        else:
            merged_fq, unmerged_r1, unmerged_r2 = run_adapterremoval(
                r1=r1, r2=r2, outdir=outdir, prefix=prefix,
                min_length=min_length, threads=threads,
                log_path=log_path, binary=binary,
                skip_adapter_trim=skip_adapter_trim,
                skip_merge=skip_merge,
            )
            # AdapterRemoval2 always writes these two alongside collapsed/
            # pair1/pair2 -- record their paths (free, already on disk;
            # read-fate ledger plan Part 3, Gap C2) whether or not
            # track_read_fate is on.
            discarded_path = outdir / f"{prefix}.discarded.gz"
            if discarded_path.exists() and discarded_path.stat().st_size > 0:
                stats["ar2_discarded_path"] = str(discarded_path)
            singleton_fq = outdir / f"{prefix}.singleton.truncated.gz"
            if not (singleton_fq.exists() and singleton_fq.stat().st_size > 0):
                singleton_fq = None

        trimmed_fasta = outdir / f"{prefix}.trimmed.fasta"
        n_trimmed = 0
        if merged_fq is not None:
            n_trimmed = fastq_to_fasta(
                merged_fq, trimmed_fasta, min_length=min_length,
                origin_path=origin_path, origin_mate="merged",
            )
        else:
            # skip_merge=True -- no merged bucket was ever produced. Ensure
            # trimmed_fasta exists even in the (unusual) case that the
            # unmerged/singleton loops below also write nothing.
            trimmed_fasta.touch()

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
                    origin_path=origin_path, origin_mate=f"R{mate_num}",
                )
                unm.unlink(missing_ok=True)

        # AdapterRemoval2 singleton reads (mate discarded, this read itself
        # survived intact) were previously silently lost entirely -- a real
        # independent read-loss bug found while building the read-fate
        # ledger, fixed here regardless of track_read_fate (unlike the
        # tracking features above, this is a correctness fix, not new
        # tracking). See CHANGELOG.md for its own bullet.
        n_singleton = 0
        if singleton_fq is not None:
            n_singleton = fastq_to_fasta(
                singleton_fq, trimmed_fasta, min_length=min_length, append=True,
                origin_path=origin_path, origin_mate="singleton",
            )

        stats["raw_reads"] = fastp_stats.get("raw_reads")   # total input reads (both mates for PE)
        if "adapter_trimmed_reads" in fastp_stats:
            stats["adapter_trimmed_reads"] = fastp_stats["adapter_trimmed_reads"]
        stats["merged_reads"] = n_trimmed          # overlapping PE pairs collapsed to one read
        stats["after_trim"] = n_trimmed + n_unmerged + n_singleton
        if n_unmerged:
            stats["unmerged_reads"] = n_unmerged
        if n_singleton:
            stats["singleton_reads"] = n_singleton
        if skip_adapter_trim:
            stats["adapter_trim_skipped"] = True
        if skip_merge:
            stats["merge_skipped"] = True
        work_fasta = trimmed_fasta

    else:
        raise ValueError("Provide r1/r2 (FASTQ) or bam as input to preprocess_reads")

    # Extra adapter remnant check (Hamming-1 on AGATCGGAA / TTCCGATCT)
    if adapter_check:
        checked_fasta = outdir / f"{prefix}.adapter-checked.fasta"
        adapter_dropped_path = outdir / f"{prefix}.adapter_remnant_dropped.tsv" if track_read_fate else None
        n_in, n_removed = filter_adapters_fasta(work_fasta, checked_fasta, dropped_path=adapter_dropped_path)
        stats["after_adapter_check"] = n_in - n_removed
        if adapter_dropped_path and n_removed:
            stats["adapter_remnant_dropped_path"] = str(adapter_dropped_path)
        if n_removed > 0:
            work_fasta = checked_fasta
    else:
        stats["after_adapter_check"] = stats.get("after_trim")

    # Exact-sequence deduplication (combines the pre-existing `dedup` toggle
    # with the per-sample `skip_dedup` dataset-onramps flag -- the step runs
    # only if both agree it should; default skip_dedup=False leaves `dedup`
    # in sole control, unchanged from before this flag existed).
    if dedup and not skip_dedup:
        dedup_fasta_path = outdir / f"{prefix}.dedup.fasta"
        dropped_path = outdir / f"{prefix}.dedup_dropped.txt" if track_dropped_reads else None
        dropped_tsv_path = outdir / f"{prefix}.dedup_dropped.tsv" if track_read_fate else None
        n_in, n_unique = dedup_fasta(
            work_fasta, dedup_fasta_path,
            dropped_path=dropped_path, dropped_tsv_path=dropped_tsv_path,
        )
        stats["after_dedup"] = n_unique
        stats["dedup_dropped"] = n_in - n_unique
        if dropped_path:
            stats["dedup_dropped_path"] = str(dropped_path)
        if dropped_tsv_path and n_in != n_unique:
            stats["dedup_dropped_tsv_path"] = str(dropped_tsv_path)
        final_fasta = dedup_fasta_path
    else:
        stats["after_dedup"] = stats.get("after_adapter_check")
        stats["dedup_dropped"] = 0
        if skip_dedup:
            stats["dedup_skipped"] = True
        final_fasta = work_fasta

    if origin_path is not None:
        stats["read_origin_path"] = str(origin_path)

    return final_fasta, stats
