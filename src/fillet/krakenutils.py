"""KrakenUniq / Kraken2 screening utilities for the Fillet metagenomics pipeline."""
from __future__ import annotations

import gzip
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, Iterator, Optional, Set, Tuple


def find_screener(preference: str = "auto") -> Tuple[str, str]:
    """Return (binary_path, tool_name) for the best available screener.

    Preference is 'krakenuniq' > 'kraken2' unless overridden.
    Checks PATH and common conda/miniforge locations.
    """
    order = ["krakenuniq", "kraken2"] if preference == "auto" else [preference]
    common_bases = [
        Path.home() / "miniforge3" / "bin",
        Path.home() / "miniconda3" / "bin",
        Path("/usr/local/bin"),
    ]
    for name in order:
        p = shutil.which(name)
        if p:
            return p, name
        for base in common_bases:
            candidate = base / name
            if candidate.exists():
                return str(candidate), name
    names_str = " or ".join(order)
    raise RuntimeError(
        f"{names_str} not found in PATH.\n"
        "Install with:\n"
        "  conda install -c bioconda krakenuniq\n"
        "  conda install -c bioconda kraken2"
    )


def parse_krakenuniq_report(
    report_path: str | Path,
    min_reads: int = 5,
    min_unique_kmers: int = 50,
    max_dup_rate: Optional[float] = None,
) -> Set[str]:
    """Parse a KrakenUniq report file and return qualifying taxids.

    KrakenUniq ≥1.0 report columns (tab-separated, may have # header lines):
      0: %reads  1: reads (clade cumulative)  2: taxReads (direct)
      3: kmers   4: dup_rate  5: cov          6: taxID  7: rank  8+: name

    Parameters
    ----------
    min_unique_kmers:
        Minimum number of unique k-mers required.  The default (50) removes
        conserved-sequence false positives — taxa detected only via a handful
        of repeated k-mers shared across distant lineages (e.g. a catfish
        appearing with 9 unique k-mers at dup=68 in a squirrel library).
    max_dup_rate:
        If set, reject any taxon whose k-mer duplication rate exceeds this
        value.  Complements min_unique_kmers: a taxon with many but
        heavily-duplicated k-mers is still likely a conserved-sequence hit.
    """
    taxids: Set[str] = set()
    with open(report_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 7:
                continue
            # Skip the column-header row if present (e.g. "%\treads\ttaxReads…")
            if parts[0].strip() == "%":
                continue
            try:
                cum_reads = int(parts[1])
                raw_kmers = parts[3].strip() if len(parts) > 3 else "0"
                kmers = int(raw_kmers) if raw_kmers.isdigit() else 0
                dup = float(parts[4].strip()) if len(parts) > 4 else 0.0
                taxid = parts[6].strip()
            except (ValueError, IndexError):
                continue
            if not taxid or taxid == "0":
                continue
            if cum_reads < min_reads:
                continue
            if kmers < min_unique_kmers:
                continue
            if max_dup_rate is not None and dup > max_dup_rate:
                continue
            taxids.add(taxid)
    return taxids


def parse_kraken2_report(
    report_path: str | Path,
    min_reads: int = 5,
) -> Set[str]:
    """Parse a Kraken2 report file and return qualifying taxids.

    Kraken2 report columns (tab-separated):
      0: % clade  1: cum_reads  2: direct_reads  3: rank_code  4: taxID  5+: name
    """
    taxids: Set[str] = set()
    with open(report_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                continue
            try:
                cum_reads = int(parts[1])
                taxid = parts[4].strip()
            except (ValueError, IndexError):
                continue
            if not taxid or taxid == "0":
                continue
            if cum_reads >= min_reads:
                taxids.add(taxid)
    return taxids


def run_krakenuniq(
    query: str | Path,
    db: str | Path,
    report_path: str | Path,
    log_path: Optional[str | Path] = None,
    classified_out: Optional[str | Path] = None,
    output_path: Optional[str | Path] = None,
    threads: int = 16,
    binary: str = "krakenuniq",
) -> None:
    """Run KrakenUniq, writing a report to report_path.

    Parameters
    ----------
    output_path : per-read assignment file path; /dev/null if None (default).
    """
    cmd = [
        binary,
        "--db", str(db),
        "--report-file", str(report_path),
        "--threads", str(threads),
        "--output", str(output_path) if output_path else "/dev/null",
    ]
    if classified_out:
        cmd.extend(["--classified-out", str(classified_out)])
    cmd.append(str(query))

    from ._proc import child_preexec
    if log_path:
        with open(log_path, "a", encoding="utf-8") as log:
            log.write("[krakenuniq] " + " ".join(cmd) + "\n")
            log.flush()
            subprocess.check_call(cmd, stdout=log, stderr=subprocess.STDOUT,
                                  preexec_fn=child_preexec)
    else:
        subprocess.check_call(cmd, preexec_fn=child_preexec)


def run_kraken2(
    query: str | Path,
    db: str | Path,
    report_path: str | Path,
    log_path: Optional[str | Path] = None,
    classified_out: Optional[str | Path] = None,
    threads: int = 16,
    binary: str = "kraken2",
    output_path: Optional[str | Path] = None,
) -> None:
    """Run Kraken2, writing a report to report_path.

    Parameters
    ----------
    output_path : per-read assignment file path (read-fate ledger plan Part
        3/4, Gap D); /dev/null if None (default -- Kraken2 previously had no
        per-read support at all, hardcoded to /dev/null unconditionally).
    """
    cmd = [
        binary,
        "--db", str(db),
        "--report", str(report_path),
        "--threads", str(threads),
        "--output", str(output_path) if output_path else "/dev/null",
    ]
    # kraken2 ≥2.1.2 autodetects FASTA/FASTQ — --fasta-input is not a valid flag
    # in recent builds (the underlying classify binary handles detection internally)
    if classified_out:
        cmd.extend(["--classified-out", str(classified_out)])
    cmd.append(str(query))

    from ._proc import child_preexec
    if log_path:
        with open(log_path, "a", encoding="utf-8") as log:
            log.write("[kraken2] " + " ".join(cmd) + "\n")
            log.flush()
            subprocess.check_call(cmd, stdout=log, stderr=subprocess.STDOUT,
                                  preexec_fn=child_preexec)
    else:
        subprocess.check_call(cmd, preexec_fn=child_preexec)


def get_unclassified_fraction(report_path: str | Path) -> float:
    """Return the fraction of reads that were unclassified (taxid 0) from a report.

    Works for both Kraken2 (taxid at col 4, rank code 'U' at col 3) and
    KrakenUniq ≥1.0 (taxid at col 6).
    Returns 0.0 if the report is unreadable or unclassified count is absent.
    """
    try:
        with open(report_path, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                # Skip column-header rows
                if parts[0].strip() in ("%", "% reads", "%reads"):
                    continue
                # KrakenUniq ≥1.0: 9 columns, taxid at index 6
                if len(parts) >= 7 and parts[6].strip() == "0":
                    try:
                        return float(parts[0].strip().rstrip("%")) / 100.0
                    except ValueError:
                        return 0.0
                # Kraken2: 6 columns, rank code 'U' at index 3 or taxid '0' at index 4
                if len(parts) >= 5 and (parts[4].strip() == "0" or parts[3].strip() == "U"):
                    try:
                        return float(parts[0].strip().rstrip("%")) / 100.0
                    except ValueError:
                        return 0.0
    except Exception:
        pass
    return 0.0


def _write_screened_out_reads(
    ku_output_path: Path,
    passing_taxids: Set[str],
    dropped_path: Path,
) -> int:
    """Parse a KrakenUniq per-read output file and write screened-out reads.

    KU output columns: status (C/U), read_id, taxid, length, hit_groups
    A read is screened out if:
      - status == 'U' (unclassified by KU)
      - status == 'C' but taxid is not in passing_taxids

    Writes a TSV (read_id, reason, taxid) to dropped_path.
    Returns the count of screened-out reads.
    """
    n_dropped = 0
    with open(ku_output_path, "r", encoding="utf-8") as inp, \
         open(dropped_path, "w", encoding="utf-8") as out:
        out.write("read_id\treason\ttaxid\n")
        for line in inp:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            status = parts[0].strip()
            read_id = parts[1].strip()
            taxid = parts[2].strip()
            if status == "U":
                out.write(f"{read_id}\tunclassified\t0\n")
                n_dropped += 1
            elif taxid not in passing_taxids:
                out.write(f"{read_id}\ttaxid_filtered\t{taxid}\n")
                n_dropped += 1
    return n_dropped


def parse_krakenuniq_per_read(path: str | Path, fmt: str = "krakenuniq") -> Iterator[Dict[str, str]]:
    """Yield one dict per read from a KrakenUniq or Kraken2 per-read
    ``--output`` file, for ALL reads -- not just the screened-out subset
    ``_write_screened_out_reads()`` covers (read-fate ledger plan Part 3/4,
    Gap D).

    Both tools write the same 5-column TSV shape (status, read_id, taxid,
    length, <5th column>); *fmt* only controls how the 5th column is
    labeled in the returned dict (``"hit_groups"`` for ``"krakenuniq"``,
    ``"lca_map"`` for ``"kraken2"``) -- the parsing itself is identical, so
    one function serves both rather than duplicating it.

    Transparently handles gzip-compressed input (the retained tracking file
    written by ``screen_reads(track_read_fate=True)`` is always gzipped).
    """
    fifth_col = "hit_groups" if fmt == "krakenuniq" else "lca_map"
    path = str(path)
    opener = gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") \
        else open(path, "r", encoding="utf-8", errors="replace")
    with opener as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                continue
            yield {
                "status": parts[0].strip(),
                "read_id": parts[1].strip(),
                "taxid": parts[2].strip(),
                "length": parts[3].strip(),
                fifth_col: parts[4].strip(),
            }


def screen_reads(
    query: str | Path,
    db: str | Path,
    outdir: str | Path,
    sample_id: str,
    threads: int = 16,
    screener: str = "auto",
    min_reads: int = 5,
    min_unique_kmers: int = 50,
    max_dup_rate: Optional[float] = None,
    log_path: Optional[str | Path] = None,
    track_dropped_reads: bool = False,
    track_read_fate: bool = False,
) -> Tuple[Set[str], Path, str, Optional[Path]]:
    """Run Kraken screening and return (taxids, report_path, tool_name, dropped_path).

    Parameters
    ----------
    min_unique_kmers : KrakenUniq only; ignored for Kraken2.
    max_dup_rate : KrakenUniq only; rejects taxa with k-mer dup rate above this.
    log_path : captures all tool stdout/stderr; useful when running under a spinner.
    track_dropped_reads : if True, write per-read screened-out TSV (KU only).
    track_read_fate : read-fate ledger-oriented (distinct from
        track_dropped_reads above); retains the FULL per-read output
        (gzipped, all reads, not just screened-out ones) at a deterministic
        path this function does not itself return -- callers check for
        ``{outdir}/{sample_id}.krakenuniq.per_read.tsv.gz`` or
        ``{outdir}/{sample_id}.kraken2.per_read.tsv.gz`` (same pattern as
        the pre-existing ``{sample_id}.ku_screened_out.tsv``), keeping this
        function's return signature stable for its several existing
        callers. Screening is informational only (does not gate reads) --
        these columns are read-fate-ledger detail, never a status gate.
    """
    binary, tool = find_screener(screener)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    report_path = outdir / f"{sample_id}.{tool}.report.txt"
    dropped_path: Optional[Path] = None

    if tool == "krakenuniq":
        _need_raw_output = track_dropped_reads or track_read_fate
        if _need_raw_output:
            with tempfile.NamedTemporaryFile(
                suffix=".ku_output.tsv", dir=outdir, delete=False
            ) as _tmp_fh:
                ku_output_tmp = Path(_tmp_fh.name)
        else:
            ku_output_tmp = None
        try:
            run_krakenuniq(
                query=query, db=db, report_path=report_path,
                log_path=log_path, threads=threads, binary=binary,
                output_path=ku_output_tmp,
            )
            taxids = parse_krakenuniq_report(
                report_path, min_reads=min_reads, min_unique_kmers=min_unique_kmers,
                max_dup_rate=max_dup_rate,
            )
            if ku_output_tmp and ku_output_tmp.exists():
                if track_dropped_reads:
                    dropped_path = outdir / f"{sample_id}.ku_screened_out.tsv"
                    _write_screened_out_reads(ku_output_tmp, taxids, dropped_path)
                if track_read_fate:
                    per_read_path = outdir / f"{sample_id}.krakenuniq.per_read.tsv.gz"
                    with open(ku_output_tmp, "rb") as _src, gzip.open(per_read_path, "wb") as _dst:
                        shutil.copyfileobj(_src, _dst)
        finally:
            # Always clean up the raw per-read temp file, even when run_krakenuniq()
            # or report parsing raises (e.g. a crashed/incompatible screener binary) --
            # without this, a failed run leaks a *.ku_output.tsv temp file into outdir
            # on every failure, silently accumulating across retries/batch runs.
            if ku_output_tmp is not None:
                ku_output_tmp.unlink(missing_ok=True)
    else:
        if track_read_fate:
            with tempfile.NamedTemporaryFile(
                suffix=".kraken2_output.tsv", dir=outdir, delete=False
            ) as _tmp_fh:
                k2_output_tmp = Path(_tmp_fh.name)
        else:
            k2_output_tmp = None
        try:
            run_kraken2(
                query=query, db=db, report_path=report_path,
                log_path=log_path, threads=threads, binary=binary,
                output_path=k2_output_tmp,
            )
            taxids = parse_kraken2_report(report_path, min_reads=min_reads)
            if k2_output_tmp and k2_output_tmp.exists():
                per_read_path = outdir / f"{sample_id}.kraken2.per_read.tsv.gz"
                with open(k2_output_tmp, "rb") as _src, gzip.open(per_read_path, "wb") as _dst:
                    shutil.copyfileobj(_src, _dst)
        finally:
            # Same leak-on-failure fix as the krakenuniq branch above.
            if k2_output_tmp is not None:
                k2_output_tmp.unlink(missing_ok=True)

    return taxids, report_path, tool, dropped_path
