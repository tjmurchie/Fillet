"""align — LAST alignment runner with chunked parallelism and resume support.

Wraps ``lastdb`` and ``lastal`` to align ancient-DNA reads against a targeted
LAST database.  Large query FASTAs are split into chunks so alignment can be
parallelised and partially resumed if interrupted.  Chunk MAFs are merged after
all chunks complete.

Key classes / functions:
  run_chunked_alignment()  — main entry point; chunks FASTA, runs lastal, merges
  merge_mafs()             — concatenate MAF files from multiple libraries,
                             prefixing query read IDs to prevent collisions
  iter_fasta_chunks()      — generator yielding FASTA record batches
  count_fasta_records()    — fast record count for progress display

Called by: metagenome.py (Stage 3 — alignment)
Calls:     lastdb, lastal (external); gzip (stdlib)
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterator, List, Optional
import gzip
import math
import shutil
import subprocess
import time


@dataclass
class AlignResult:
    output: Path
    chunks_total: int
    chunks_done: int
    resumed_chunks: int


def _is_milestone_chunk(idx: int, total: int) -> bool:
    """True for the sparse subset of chunk indices worth a scrolling
    "finished chunk" print: the first, the last, and each ~quarter-boundary
    (e.g. for a 20-chunk alignment: 1, 5, 10, 15, 20). Below 9 chunks there's
    no meaningful flooding risk, so every chunk still gets a line -- the
    reduction only kicks in where it actually matters (a run with dozens of
    chunks, e.g. hundreds of samples each with many chunks, would otherwise
    flood the log with one line per chunk regardless of anyone watching)."""
    if total <= 8 or idx in (1, total):
        return True
    for frac in (0.25, 0.50, 0.75):
        if idx == round(total * frac):
            return True
    return False


def _open_text(path: str | Path):
    path = str(path)
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return open(path, 'r', encoding='utf-8', errors='replace')


def count_fasta_records(path: str | Path) -> int:
    n = 0
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith('>'):
                n += 1
    return n


def iter_fasta_chunks(path: str | Path, chunk_size: int) -> Iterator[List[str]]:
    """Yield FASTA records as raw strings, chunked by number of records."""
    chunk: List[str] = []
    cur: List[str] = []
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if cur:
                    chunk.append(''.join(cur))
                    if len(chunk) >= chunk_size:
                        yield chunk
                        chunk = []
                cur = [line]
            else:
                if cur:
                    cur.append(line)
        if cur:
            chunk.append(''.join(cur))
    if chunk:
        yield chunk


def write_fasta_chunk(records: List[str], path: str | Path) -> None:
    Path(path).write_text(''.join(records), encoding='utf-8')


def format_hms(seconds: float) -> str:
    seconds = max(0, int(seconds))
    h = seconds // 3600
    m = (seconds % 3600) // 60
    s = seconds % 60
    return f"{h:02d}:{m:02d}:{s:02d}"


def fillet_blast_fields(with_inspection_fields: bool = True) -> List[str]:
    fields = [
        'qseqid', 'saccver', 'pident', 'length', 'mismatch', 'gapopen',
        'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore', 'staxids', 'sscinames',
    ]
    if with_inspection_fields:
        fields.extend(['qlen', 'qcovhsp', 'slen', 'qseq', 'sseq', 'stitle', 'btop', 'sstrand'])
    return fields


# ONE central setting for the lastal alignment mode.  Whole-read alignment
# (``lastal -T 1``) is the default because local alignment clips read termini
# and so hides the terminal C>T damage that damage-aware scoring depends on.
DEFAULT_LAST_WHOLE_READ = True


def last_whole_read_args(whole_read: bool = DEFAULT_LAST_WHOLE_READ) -> List[str]:
    """lastal arguments selecting the alignment mode (``-T 1`` = whole read).

    Local alignment is LAST's own default (``-T 0``), so the opt-out adds
    nothing to the command line.
    """
    return ['-T', '1'] if whole_read else []


def last_alignment_mode_label(whole_read: bool = DEFAULT_LAST_WHOLE_READ) -> str:
    """Human/provenance label for the alignment mode."""
    return 'whole-read (lastal -T 1)' if whole_read else 'local (lastal -T 0)'


def _run(cmd: List[str], log_path: Optional[Path] = None) -> None:
    if log_path:
        with log_path.open('a', encoding='utf-8') as log:
            log.write('[Fillet align] Running: ' + ' '.join(cmd) + '\n')
            log.flush()
            subprocess.check_call(cmd, stdout=log, stderr=subprocess.STDOUT)
    else:
        subprocess.check_call(cmd)


def _log_run_line(log_path: Optional[Path], cmd: List[str]) -> None:
    """Append a "[Fillet align] Running: ..." line to *log_path*, in the
    same format _run() writes for the BLAST branch.

    The LAST branch can't route its subprocess.check_call through _run()
    itself (it needs stdout=<the MAF file> plus preexec_fn=child_preexec for
    orphan-process cleanup, neither of which _run() supports), so without
    this it never recorded anything about the lastal command it ran -- not
    even to the console, since the existing `print(...)` for it is gated on
    `verbose and not live_display_active`, and metagenome.py's Stage 3 (the
    real production pipeline, aligner="last") always sets
    live_display_active=True whenever a live-TUI stage_callback is active.
    That made BLAST's alignment.log (fixed to log unconditionally,
    regardless of verbose/live_display_active) strictly more informative
    than LAST's for exactly the aligner production runs actually use.
    """
    if log_path:
        with log_path.open('a', encoding='utf-8') as log:
            log.write('[Fillet align] Running: ' + ' '.join(cmd) + '\n')
            log.flush()


def _query_fingerprint(path: Path) -> str:
    """Cheap content fingerprint of a (potentially very large) query FASTA:
    file size plus a hash of its first and last 1 MiB. Bounded I/O cost
    regardless of file size (no full-file hash), while still catching the
    realistic ways a query FASTA changes between runs -- different content,
    truncation, a different preprocessing pass -- that same-size-and-mtime
    alone would miss (mtime is not compared at all, since copying/rsyncing
    a file can preserve mtime while changing content, and a resumed run may
    legitimately touch the file without changing it)."""
    import hashlib
    size = path.stat().st_size
    h = hashlib.sha256()
    with path.open('rb') as fh:
        head = fh.read(1024 * 1024)
        h.update(head)
        if size > len(head):
            fh.seek(max(0, size - 1024 * 1024))
            h.update(fh.read())
    return f"{size}:{h.hexdigest()}"


def _combine_chunks(chunk_paths: List[Path], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_suffix(output.suffix + '.tmp')
    with tmp.open('w', encoding='utf-8') as out:
        for p in chunk_paths:
            if p.exists() and p.stat().st_size > 0:
                with p.open('r', encoding='utf-8', errors='replace') as fh:
                    shutil.copyfileobj(fh, out)
    tmp.replace(output)


def run_chunked_alignment(
    *,
    aligner: str,
    query: str | Path,
    output: str | Path,
    workdir: str | Path,
    blast_db: str | None = None,
    blast_task: str = 'blastn',
    evalue: str = '1e-5',
    max_target_seqs: int = 2000,
    max_hsps: int = 1,
    threads: int = 16,
    chunk_size: int = 50000,
    resume: bool = True,
    with_inspection_fields: bool = True,
    last_db_prefix: str | None = None,
    last_train_file: str | None = None,
    last_threads: Optional[int] = None,
    last_output_format: str = 'tab',  # 'tab' (default, blasttab via maf-convert) or 'maf' (raw MAF, preserves qseq/sseq for damage)
    last_min_score: Optional[int] = None,  # -e: minimum gapped alignment score (None = LAST auto)
    last_m: Optional[int] = None,  # -m: max initial matches per query position (None = LAST default=10); increase for small DBs
    last_whole_read: bool = DEFAULT_LAST_WHOLE_READ,  # -T 1 whole-read alignment (default); False = local alignment (-T 0)
    verbose: bool = True,
    # Same signal as cli.py's classify_args.live_display_active / metagenome.py's
    # PipelineDisplay(live_display_active=...): a LiveBatchDisplay footer is
    # already rendering this library's align-stage progress, so the startup
    # banner, the raw full-path lastal command line (repeated once per chunk),
    # and the per-chunk "running chunk N/M"/"already done" announcements are
    # pure duplicated noise here -- suppressed even though verbose=True.
    live_display_active: bool = False,
    # Chunk-level detail (elapsed/pct/ETA) goes to the LIVE FOOTER on every
    # chunk via this callback (LiveBatchDisplay.sample_stage, the same hook
    # batch.py's _bench_stage_cb wires up) rather than only to the scrolling
    # "finished chunk" print below -- a 200-sample batch with many chunks each
    # would otherwise flood the log with one line per chunk. The scrolling
    # print itself stays sparse (see _is_milestone_chunk): first, last, and
    # ~quarter-boundaries only, so a plain (non-footer) log/terminal still
    # gets periodic checkpoints without per-chunk spam. stage_callback's own
    # footer update is silent in live-TTY mode (LiveBatchDisplay.sample_stage
    # only prints when NOT a real tty), so calling it every chunk costs
    # nothing extra there.
    stage_callback: Optional[Any] = None,
) -> AlignResult:
    """Run BLAST or LAST in restartable chunks with progress/ETA.

    Completion is tracked per chunk using .done flag files. Interrupted chunks are rerun.
    The final output is concatenated from chunk outputs in FASTA order.

    ``resume`` trusts existing chunk outputs/.done flags purely by name+
    existence, with no link to *query*'s own content -- reusing the SAME
    *workdir* for a query FASTA that has since changed (different
    preprocessing, a bugfix, a restart with different input) would silently
    reuse stale alignment results. A fingerprint of *query* is checked before
    trusting any cached chunks; a mismatch wipes ``alignment_chunks/`` so
    everything reruns cleanly, rather than mixing old and new chunk outputs.
    """
    query = Path(query)
    output = Path(output)
    workdir = Path(workdir)
    chunk_dir = workdir / 'alignment_chunks'
    if resume:
        fp_path = workdir / 'query.fingerprint'
        current_fp = _query_fingerprint(query)
        if aligner.lower() == 'last':
            # The alignment mode changes the MAF content, so cached chunks from
            # the other mode (or from a pre-T1 run, which has no suffix) must
            # not be reused.
            current_fp += '|T1' if last_whole_read else '|T0'
        if fp_path.exists() and fp_path.read_text(encoding='utf-8').strip() != current_fp:
            if verbose:
                print(f"[Fillet align] query FASTA changed since the cached chunks in "
                      f"{chunk_dir} were built -- discarding them and realigning from scratch")
            shutil.rmtree(chunk_dir, ignore_errors=True)
        workdir.mkdir(parents=True, exist_ok=True)
        fp_path.write_text(current_fp, encoding='utf-8')
    chunk_dir.mkdir(parents=True, exist_ok=True)
    log_path = workdir / 'alignment.log'

    aligner = aligner.lower()
    if aligner not in {'blast', 'last'}:
        raise ValueError("aligner must be 'blast' or 'last'")
    if aligner == 'blast':
        if not blast_db:
            raise ValueError('blast_db is required for BLAST')
        if not shutil.which('blastn'):
            raise RuntimeError('blastn not found in PATH')
    if aligner == 'last':
        if not last_db_prefix:
            raise ValueError('last_db_prefix is required for LAST')
        _lastal = shutil.which('lastal') or str(Path.home() / 'miniforge3/bin/lastal')
        if not Path(_lastal).exists():
            raise RuntimeError('lastal not found in PATH')
        if last_output_format == 'tab' and not shutil.which('maf-convert'):
            raise RuntimeError('maf-convert not found in PATH (required for tab output; use last_output_format="maf" to skip)')
        # Determine actual chunk output suffix
        _last_suffix = '.maf' if last_output_format == 'maf' else '.outfmt6'

    total_records = count_fasta_records(query)
    if total_records == 0:
        raise RuntimeError(f'No FASTA records found in {query}')
    chunks_total = math.ceil(total_records / max(1, chunk_size))
    if verbose and not live_display_active:
        print(f"[Fillet align] {aligner.upper()} restartable alignment")
        print(f"[Fillet align] Query: {query}")
        print(f"[Fillet align] Records: {total_records:,} | chunk size: {chunk_size:,} | chunks: {chunks_total:,}")
        print(f"[Fillet align] Output: {output}")
        print(f"[Fillet align] Workdir: {workdir}")

    chunk_outputs: List[Path] = []
    chunks_done = 0
    resumed = 0
    start = time.time()

    # LAST: determine per-chunk output suffix based on output format
    _chunk_suffix = '.maf' if (aligner == 'last' and last_output_format == 'maf') else '.outfmt6'

    for idx, records in enumerate(iter_fasta_chunks(query, chunk_size), start=1):
        stem = f"{output.stem}.chunk{idx:05d}"
        chunk_fa = chunk_dir / f"{stem}.fasta"
        chunk_out = chunk_dir / f"{stem}{_chunk_suffix}"
        done_flag = chunk_dir / f"{stem}.done"
        chunk_outputs.append(chunk_out)
        if resume and done_flag.exists() and chunk_out.exists():
            resumed += 1
            chunks_done += 1
            if verbose and not live_display_active:
                pct = 100 * chunks_done / chunks_total
                print(f"[Fillet align] chunk {idx}/{chunks_total} already done ({pct:.1f}%)")
            continue
        write_fasta_chunk(records, chunk_fa)
        chunk_start = time.time()
        if verbose and not live_display_active:
            print(f"[Fillet align] running chunk {idx}/{chunks_total} ({len(records):,} reads)...")

        if aligner == 'blast':
            fields = fillet_blast_fields(with_inspection_fields)
            cmd = [
                'blastn', '-task', blast_task, '-query', str(chunk_fa), '-db', str(blast_db),
                '-num_threads', str(threads), '-evalue', str(evalue),
                '-max_target_seqs', str(max_target_seqs), '-max_hsps', str(max_hsps),
                '-outfmt', '6 ' + ' '.join(fields), '-out', str(chunk_out) + '.tmp',
            ]
            _run(cmd, log_path=log_path)
            Path(str(chunk_out) + '.tmp').replace(chunk_out)
        else:
            # LAST: always run lastal → MAF first
            maf_tmp = chunk_dir / f"{stem}.maf.tmp"
            _lastal_bin = shutil.which('lastal') or str(Path.home() / 'miniforge3/bin/lastal')
            last_cmd = [_lastal_bin, '-P', str(last_threads or threads)]
            if last_train_file:
                last_cmd.extend(['-p', str(last_train_file)])
            if last_min_score is not None:
                last_cmd.extend(['-e', str(last_min_score)])
            if last_m is not None:
                last_cmd.extend(['-m', str(last_m)])
            last_cmd.extend(last_whole_read_args(last_whole_read))
            last_cmd.extend([str(last_db_prefix), str(chunk_fa)])

            from ._proc import child_preexec as _child_preexec
            if last_output_format == 'maf':
                # Keep raw MAF (preserves aligned sequences for damage detection)
                if verbose and not live_display_active:
                    print('[Fillet align] Running:', ' '.join(last_cmd), '(MAF output)')
                _log_run_line(log_path, last_cmd)
                with maf_tmp.open('w', encoding='utf-8') as maf:
                    subprocess.check_call(last_cmd, stdout=maf, preexec_fn=_child_preexec)
                maf_tmp.replace(chunk_out)
            else:
                # Convert MAF → blasttab and cap at max_target_seqs
                tab_tmp = Path(str(chunk_out) + '.tmp')
                if verbose and not live_display_active:
                    print('[Fillet align] Running:', ' '.join(last_cmd), '| maf-convert blasttab')
                _log_run_line(log_path, last_cmd)
                with maf_tmp.open('w', encoding='utf-8') as maf:
                    subprocess.check_call(last_cmd, stdout=maf, preexec_fn=_child_preexec)
                with tab_tmp.open('w', encoding='utf-8') as tab:
                    p1 = subprocess.Popen(['maf-convert', 'blasttab', str(maf_tmp)], stdout=subprocess.PIPE)
                    assert p1.stdout is not None
                    p2 = subprocess.Popen(
                        ['awk', '-v', f'max={max_target_seqs}',
                         'BEGIN{FS=OFS="\t"}{if(prev==""||$1!=prev){prev=$1;count=0} count++; if(count<=max) print}'],
                        stdin=p1.stdout, stdout=tab,
                    )
                    p1.stdout.close()
                    p2.communicate()
                    if p1.wait() != 0 or p2.returncode != 0:
                        raise RuntimeError('LAST maf-convert/awk conversion failed')
                tab_tmp.replace(chunk_out)
                maf_tmp.unlink(missing_ok=True)
        done_flag.write_text(time.strftime('%Y-%m-%d %H:%M:%S') + '\n', encoding='utf-8')
        chunks_done += 1
        elapsed = time.time() - start
        avg = elapsed / max(1, chunks_done - resumed if chunks_done != resumed else chunks_done)
        remaining = chunks_total - chunks_done
        eta = avg * remaining
        dur = time.time() - chunk_start
        pct = 100 * chunks_done / chunks_total
        if stage_callback:
            # Every chunk, not just milestones -- this is silent in live-TTY mode
            # (LiveBatchDisplay.sample_stage only prints in the non-tty fallback),
            # so the footer's "Active" line always reflects the CURRENT chunk even
            # though the scrolling print below is now sparse.
            stage_callback(
                f"aligning (lastal): chunk {idx}/{chunks_total} ({pct:.0f}%, "
                f"elapsed {format_hms(elapsed)}, ETA {format_hms(eta)})"
            )
        if verbose and _is_milestone_chunk(idx, chunks_total):
            print(f"[Fillet align] finished chunk {idx}/{chunks_total} in {format_hms(dur)} | {pct:.1f}% | elapsed {format_hms(elapsed)} | ETA {format_hms(eta)}")

    _combine_chunks(chunk_outputs, output)
    if verbose and not live_display_active:
        print(f"[Fillet align] combined {len(chunk_outputs)} chunk outputs -> {output}")
        print(f"[Fillet align] done chunks: {chunks_done}/{chunks_total}; reused from resume: {resumed}")
    return AlignResult(output=output, chunks_total=chunks_total, chunks_done=chunks_done, resumed_chunks=resumed)


def _raise_on_missing_sources(paths: List[str | Path], missing_ok: bool) -> None:
    """A merge that quietly skips an absent source looks like a successful
    N-sample merge while holding fewer samples, so absence is an error unless
    the caller explicitly opts out."""
    if missing_ok:
        return
    missing = [str(p) for p in paths if not Path(p).exists()]
    if missing:
        raise FileNotFoundError(
            "Cannot merge: source file(s) not found: " + ", ".join(missing)
        )


def merge_mafs(
    maf_paths: List[str | Path],
    output_path: str | Path,
    sample_ids: Optional[List[str]] = None,
    verbose: bool = False,
    missing_ok: bool = False,
) -> Path:
    """Merge multiple MAF alignment files into one, prefixing query read IDs.

    Each query sequence name in the merged output becomes ``<sample_id>:<original_name>``
    so read IDs from different libraries cannot collide.  If sample_ids is None,
    the stem of each maf_path is used as the prefix.

    Only ``a`` (score) and ``s`` (sequence) lines are preserved; ``q`` (quality)
    and ``p`` (probability) lines are dropped to keep the merged file compact.

    A missing source raises FileNotFoundError (before the output is opened)
    unless *missing_ok* is true, in which case it is skipped.

    Returns the output path.
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if sample_ids is None:
        sample_ids = [Path(p).stem.split(".")[0] for p in maf_paths]
    if len(sample_ids) != len(maf_paths):
        raise ValueError("sample_ids length must match maf_paths length")

    # output_path is opened in truncating "w" mode below, then each source is
    # read afterward in the same pass. If output_path resolves to the same
    # file as one of the sources (e.g. merging back into the same directory
    # the sources already live in, using an output name that collides with
    # one of them), opening it for writing destroys that source before it's
    # ever read. Refuse outright rather than risk silent data loss.
    _resolved_out = output_path.resolve() if output_path.exists() else None
    if _resolved_out is not None:
        for p in maf_paths:
            p = Path(p)
            if p.exists() and p.resolve() == _resolved_out:
                raise ValueError(
                    f"Refusing to merge: output_path ({output_path}) is the same "
                    f"file as source {p}. Choose a different output path."
                )
    _raise_on_missing_sources(maf_paths, missing_ok)

    total_blocks = 0
    _open = lambda p: gzip.open(p, "rt", encoding="utf-8") if str(p).endswith(".gz") else open(p, "r", encoding="utf-8")

    with open(output_path, "w", encoding="utf-8") as out:
        out.write(f"# merged MAF — {len(maf_paths)} source(s)\n")

        for path, sid in zip(maf_paths, sample_ids):
            path = Path(path)
            if not path.exists():
                if verbose:
                    print(f"[merge_mafs] skipping missing: {path}")
                continue

            in_block = False
            block_lines: List[str] = []

            with _open(path) as fh:
                for raw_line in fh:
                    line = raw_line.rstrip("\n")
                    if line.startswith("#"):
                        continue
                    if line.startswith("a"):
                        in_block = True
                        block_lines = [line]
                    elif line.startswith("s") and in_block:
                        parts = line.split(None, 6)
                        if len(parts) >= 2:
                            # parts[1] is the sequence name; prefix query reads (src != ref scaffold)
                            # Convention: first s-line in a block is the reference; second is the query
                            if len(block_lines) >= 2:
                                parts[1] = f"{sid}:{parts[1]}"
                            block_lines.append("\t".join(parts) if "\t" in line else " ".join(parts))
                        else:
                            block_lines.append(line)
                    elif line == "" and in_block:
                        out.write("\n".join(block_lines) + "\n\n")
                        total_blocks += 1
                        in_block = False
                        block_lines = []
                    # q/p lines are dropped

                # flush last block if file doesn't end with blank line
                if in_block and block_lines:
                    out.write("\n".join(block_lines) + "\n\n")
                    total_blocks += 1

    if verbose:
        print(f"[merge_mafs] {total_blocks} alignment blocks → {output_path}")
    return output_path


def merge_query_fastas(
    fasta_paths: List[str | Path],
    output_path: str | Path,
    sample_ids: Optional[List[str]] = None,
    verbose: bool = False,
    missing_ok: bool = False,
) -> Path:
    """Merge multiple preprocessed query FASTAs into one, prefixing read IDs
    with the SAME ``<sample_id>:<original_name>`` convention merge_mafs()
    uses for its MAF query lines -- so a read's merged FASTA header and its
    merged-MAF query-sequence name agree, letting the classify stage's own
    sequence-pool lookup (``--query-fasta``, used for damage detection and as
    a fallback read-length source) resolve correctly against the already-
    merged MAF. ``sample_ids`` should be the SAME list passed to merge_mafs()
    for the same merge -- pass it explicitly to both calls rather than
    relying on each function's own filename-derived default, since the two
    defaults are not guaranteed to agree for arbitrary file naming.

    Only the record header's FIRST whitespace-delimited token is treated as
    the read ID (prefixed); any description text after it is left as-is,
    matching FASTA convention and how aligners/BLAST readers already parse
    headers elsewhere in this project.

    Missing sources are handled as in merge_mafs() (*missing_ok*).
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if sample_ids is None:
        sample_ids = [Path(p).stem.split(".")[0] for p in fasta_paths]
    if len(sample_ids) != len(fasta_paths):
        raise ValueError("sample_ids length must match fasta_paths length")

    # See the matching guard in merge_mafs() above -- output_path opened in
    # truncating "w" mode could otherwise destroy a source sharing its path.
    _resolved_out = output_path.resolve() if output_path.exists() else None
    if _resolved_out is not None:
        for p in fasta_paths:
            p = Path(p)
            if p.exists() and p.resolve() == _resolved_out:
                raise ValueError(
                    f"Refusing to merge: output_path ({output_path}) is the same "
                    f"file as source {p}. Choose a different output path."
                )
    _raise_on_missing_sources(fasta_paths, missing_ok)

    n_records = 0
    with open(output_path, "w", encoding="utf-8") as out:
        for path, sid in zip(fasta_paths, sample_ids):
            path = Path(path)
            if not path.exists():
                if verbose:
                    print(f"[merge_query_fastas] skipping missing: {path}")
                continue
            with _open_text(path) as fh:
                line = "\n"
                for line in fh:
                    if line.startswith(">"):
                        n_records += 1
                        rest = line[1:]
                        if " " in rest or "\t" in rest:
                            sep_idx = min(
                                i for i in (rest.find(" "), rest.find("\t")) if i != -1
                            )
                            read_id, desc = rest[:sep_idx], rest[sep_idx:]
                        else:
                            read_id, desc = rest.rstrip("\n"), "\n" if rest.endswith("\n") else ""
                        out.write(f">{sid}:{read_id}{desc}")
                    else:
                        out.write(line)
                # Without this, a source whose last line lacks a newline would
                # have the next source's first header glued onto its sequence.
                if not line.endswith("\n"):
                    out.write("\n")

    if verbose:
        print(f"[merge_query_fastas] {n_records} record(s) → {output_path}")
    return output_path
