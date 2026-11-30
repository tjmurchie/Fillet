"""report — Interop output writers for Fillet classification results.

Writes third-party-compatible outputs consumed by MetaMerge/downstream tools:
MetaMerge-friendly rectangular tables, a MEGAN-style wide count matrix,
HOLI/metaDMG-compatible damage output, a per-read assignment TSV, and a
lineage-count TSV for Krona-style visualization.

Layout. A pipeline run (fillet metagenome / batch / batch-metagenome) writes
each sample's five files into its own Analyses/<sample>/ folder
(write_sample_exports), and the five run-wide files in the top-level folder
are rebuilt from those folders (rebuild_combined_exports) -- once per sample,
or once at the end of a batch. A plain `fillet classify -o DIR` writes the
five files directly into DIR with the public writers, which MERGE into an
existing file: rows/columns of the samples being written are replaced
wholesale (explicit sample_ids, so a re-run with zero rows still clears
them) and every other sample's are kept.

Every shared file is updated under exports_lock() (threads and processes),
streamed rather than loaded whole, and swapped in with os.replace(), so
concurrent runs into one folder cannot lose or tear rows and a crash never
leaves a half-written file.

Key functions:
  write_metamerge_tables() — MetaMerge-joinable per-taxon TSV
  write_megan_wide()       — MEGAN7-style wide count matrix (one column/sample)
  write_holi_compat()      — HOLI/metaDMG-compatible damage CSV
  write_read2tax()         — per-read assignment TSV (read_id → taxon + posterior)
  write_krona_like()       — lineage-count TSV (not real Krona XML)

FINAL calls (w16): read2tax and lineage counts hold the FINAL (taxon-gated,
rolled-up) call per read -- the same resolution as
<sample>.FINAL_read_classifications.tsv -- not the raw pre-gate assignment.
Per-sample copies are named <sample>.read2tax.tsv / <sample>.lineage_counts.tsv;
the batch-root fillet_read2tax.tsv / fillet_lineage_counts.tsv are rebuilt from
them. The MetaMerge tables (metamerge_input, megan_counts, damage) are unchanged.

Note: the primary *.taxon_summary.tsv/*.read_assignments.tsv outputs are NOT
written here — cmd_classify (cli.py) writes those directly via
relic_lca.summaries_to_rows()/assignments_to_rows() + io.write_tsv(). The
standalone HTML/JSON viewer (write_viewer_html()/write_viewer_json()) also
lives elsewhere, in viewer.py, not this module.

Called by: cli.py (cmd_classify)
Calls:     relic_lca.py (ReadAssignment, TaxonSummary types)
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Set, Tuple
import contextlib
import csv
import math
import os
import tempfile
import threading

try:
    import fcntl
except ImportError:  # pragma: no cover - non-POSIX
    fcntl = None

from .relic_lca import ReadAssignment, TaxonSummary
from .taxonomy import Taxonomy


METAMERGE_FILE = "fillet_metamerge_input.tsv"
MEGAN_FILE = "fillet_megan_counts.tsv"
HOLI_FILE = "fillet_damage.csv"
READ2TAX_FILE = "fillet_read2tax.tsv"
LINEAGE_FILE = "fillet_lineage_counts.tsv"
# Lists which sample IDs a per-sample export folder covers -- needed because a
# sample whose re-run yields zero rows has no row to say so.
SAMPLES_SIDECAR = "fillet_exports.samples"
_LOCK_NAME = ".fillet_exports.lock"

_METAMERGE_FIELDS = [
    "sample_id", "taxid", "name", "rank", "direct_hard_reads", "direct_weighted_reads",
    "cumulative_hard_reads", "cumulative_weighted_reads", "mean_posterior",
    "conflicted_reads", "negative_weighted_reads", "blank_fraction",
    "evidence_reads", "unique_references", "best_reference_breadth",
    "mean_reference_breadth", "max_stack_depth", "top_locus_fraction", "flags",
]
_HOLI_FIELDS = [
    "sample", "tax_id", "tax_name", "tax_rank", "tax_path",
    "N_reads", "N_alignments", "damage", "significance", "rho_Ac", "MAP_valid",
]
_READ2TAX_FIELDS = ["read_id", "sample_id", "taxid", "scientific_name", "rank", "posterior", "status"]
_LINEAGE_FIELDS = ["sample_id", "weighted_reads", "lineage"]
_MEGAN_KEYS = ("tax_id", "tax_name", "tax_rank")

# (file name, header, sample column name, delimiter) for the four row-per-record
# exports; the MEGAN matrix (one column per sample) is handled separately.
_ROW_EXPORTS = (
    (METAMERGE_FILE, _METAMERGE_FIELDS, "sample_id", "\t"),
    (HOLI_FILE, _HOLI_FIELDS, "sample", ","),
    (READ2TAX_FILE, _READ2TAX_FIELDS, "sample_id", "\t"),
    (LINEAGE_FILE, _LINEAGE_FIELDS, "sample_id", "\t"),
)

# Read once at import (single-threaded) so temp files get the permissions a
# plain open() would have given them; mkstemp() always creates them 0600.
_UMASK = os.umask(0)
os.umask(_UMASK)

_thread_locks: Dict[str, threading.RLock] = {}
_thread_locks_guard = threading.Lock()
_held = threading.local()


@contextlib.contextmanager
def exports_lock(directory: str | Path) -> Iterator[None]:
    """Exclusive lock over the shared export files in *directory*, across
    threads (batch-metagenome runs samples in a thread pool) and processes
    (separate runs writing into the same folder). Re-entrant per thread."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    key = str(directory.resolve())
    with _thread_locks_guard:
        tlock = _thread_locks.setdefault(key, threading.RLock())
    held = getattr(_held, "keys", None)
    if held is None:
        held = _held.keys = {}
    with tlock:
        if held.get(key):
            held[key] += 1
            try:
                yield
            finally:
                held[key] -= 1
            return
        held[key] = 1
        try:
            if fcntl is None:
                yield
            else:
                # flock() locks conflict even between two descriptors in one
                # process, so it must be taken once per thread, not re-entered.
                with open(directory / _LOCK_NAME, "a", encoding="utf-8") as lock_fh:
                    fcntl.flock(lock_fh.fileno(), fcntl.LOCK_EX)
                    try:
                        yield
                    finally:
                        fcntl.flock(lock_fh.fileno(), fcntl.LOCK_UN)
        finally:
            held[key] = 0


_STALE_TEMP_AGE_SEC = 60.0


def _remove_stale_temp_files(path: Path) -> None:
    import fnmatch
    import time

    pattern = f".{path.name}.*.tmp"
    cutoff = time.time() - _STALE_TEMP_AGE_SEC
    try:
        entries = list(os.scandir(path.parent))
    except OSError:
        return
    for entry in entries:
        if not fnmatch.fnmatchcase(entry.name, pattern):
            continue
        try:
            if entry.is_file(follow_symlinks=False) and entry.stat(follow_symlinks=False).st_mtime < cutoff:
                os.unlink(entry.path)
        except OSError:
            pass


@contextlib.contextmanager
def _atomic_text_writer(path: Path) -> Iterator:
    """Write to a temp file beside *path* and os.replace() it in only after
    the whole file is written, so a crash never leaves a truncated export.

    Callers hold exports_lock(), so no other writer of *path* is active: a
    temp file of this exact naming left more than a minute ago can only be
    debris from a killed writer, and is removed. Nothing else is touched."""
    _remove_stale_temp_files(path)
    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    try:
        os.chmod(tmp, 0o666 & ~_UMASK)
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as fh:
            yield fh
        os.replace(tmp, path)
    except BaseException:
        with contextlib.suppress(OSError):
            os.unlink(tmp)
        raise


def _iter_rows_as(path: Path, header: Sequence[str], delimiter: str) -> Iterator[Tuple[Dict[str, str], List[str]]]:
    """Stream (row-as-dict, row-in-*header*-order) from an existing export,
    mapping by column name and skipping malformed rows."""
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter=delimiter)
        file_header = next(reader, None)
        if not file_header:
            return
        width = len(file_header)
        for raw in reader:
            if len(raw) != width:
                continue
            row = dict(zip(file_header, raw))
            yield row, [row.get(h, "") for h in header]


def _merge_write_rows(
    path: Path, header: Sequence[str], new_rows: List[list], sample_col: str,
    replace_ids: Optional[Iterable[str]] = None, delimiter: str = "\t",
) -> None:
    """Replace the rows of *replace_ids* (default: the samples present in
    *new_rows*) in the shared export at *path*, keeping every other sample's
    rows. Streams the old file and swaps the result in atomically, all under
    exports_lock(), so concurrent writers can neither lose nor tear rows."""
    idx = list(header).index(sample_col)
    replace: Set[str] = (
        {str(s) for s in replace_ids} if replace_ids is not None
        else {str(r[idx]) for r in new_rows}
    )
    with exports_lock(path.parent):
        with _atomic_text_writer(path) as out:
            writer = csv.writer(out, delimiter=delimiter)
            writer.writerow(header)
            if path.exists() and path.stat().st_size > 0:
                for row, ordered in _iter_rows_as(path, header, delimiter):
                    if row.get(sample_col) not in replace:
                        writer.writerow(ordered)
            for r in new_rows:
                writer.writerow(r)


def _metamerge_rows(summaries: List[TaxonSummary]) -> List[list]:
    return [[getattr(s, k) for k in _METAMERGE_FIELDS] for s in summaries]


_HOLI_MIN_OBS = 20          # terminal reference-C/G observations needed for a significance score


def _holi_significance(s: TaxonSummary) -> Optional[float]:
    """One-sided Z-like score of the terminal damage excess over the interior background:
    per terminus (rate - interior rate) / sqrt(p0 (1 - p0) / n) (normal approximation, p0 floored
    at 0.002), combined over the stored termini by Stouffer's method and clipped at 0. None when the
    summary carries fewer than _HOLI_MIN_OBS terminal observations (older files: not measurable)."""
    zs = []
    for rate, n, bg in (
        (getattr(s, "terminus_ct_5p", 0.0), getattr(s, "terminus_ct_n", 0), getattr(s, "interior_ct_rate", 0.0)),
        (getattr(s, "terminus_ga_3p", 0.0), getattr(s, "terminus_ga_n", 0), getattr(s, "interior_ga_rate", 0.0)),
    ):
        n = float(n or 0)
        if n <= 0:
            continue
        p0 = min(max(float(bg or 0.0), 0.002), 0.998)
        zs.append((float(rate or 0.0) - float(bg or 0.0)) / math.sqrt(p0 * (1.0 - p0) / n))
    if not zs or (float(getattr(s, "terminus_ct_n", 0) or 0) + float(getattr(s, "terminus_ga_n", 0) or 0)) < _HOLI_MIN_OBS:
        return None
    return round(max(0.0, sum(zs) / math.sqrt(len(zs))), 3)


def _holi_rows(summaries: List[TaxonSummary], taxonomy: Optional[Taxonomy]) -> List[list]:
    # Column semantics (W23; the 11 columns are kept for MetaMerge / metaDMG-style readers):
    #   damage        = mean per-read damage score (fraction 0-1; DILUTED, about 0.6-0.85x the pooled
    #                   terminal rate) -- NOT a metaDMG amplitude.
    #   significance  = one-sided Z-like score of the terminal excess over the interior background
    #                   (see _holi_significance); EMPTY when the terminal counts are not stored.
    #   rho_Ac        = not computed by Fillet: EMPTY (it used to be a constant 0.0).
    #   MAP_valid     = True only when the significance-gated terminal damage peak
    #                   (max_terminus_ct_5p / max_terminus_ga_3p: exact binomial, Sidak-corrected) is
    #                   non-zero, i.e. damage was detected; it used to be (damage > 0), True for
    #                   every row, including an undamaged library.
    rows = []
    for s in summaries:
        if s.taxid == "0":
            continue
        if taxonomy is not None:
            tax_path = ";".join(taxonomy.name(t) for t in taxonomy.lineage(s.taxid))
        else:
            tax_path = ""
        sig = _holi_significance(s)
        peak = (float(getattr(s, "max_terminus_ct_5p", 0.0) or 0.0) > 0
                or float(getattr(s, "max_terminus_ga_3p", 0.0) or 0.0) > 0)
        rows.append([
            s.sample_id, s.taxid, s.name, s.rank, tax_path, s.cumulative_hard_reads,
            s.evidence_reads, round(s.mean_damage_score, 6), "" if sig is None else sig, "", peak,
        ])
    return rows


def _read2tax_rows(
    assignments: List[ReadAssignment],
    filter_removal_log: Optional[Dict[Tuple[str, str], str]] = None,
    taxonomy: Optional[Taxonomy] = None,
) -> List[list]:
    """One row per assigned read. With *filter_removal_log* + *taxonomy* these
    are the FINAL calls (taxon-level gates applied, a filtered taxon rolled up
    to its nearest surviving ancestor -- the same resolution as
    ``<sample>.FINAL_read_classifications.tsv``); reads with no final taxon
    are left out. Without them (legacy callers) the raw assignment is used."""
    if filter_removal_log is not None and taxonomy is not None:
        from .read_fate import resolve_final_read_taxa
        assignments = list(assignments)
        cache = resolve_final_read_taxa(assignments, filter_removal_log, taxonomy)
        rows = []
        for a in assignments:
            final_taxid, _was = cache[(a.sample_id, a.assigned_taxid)]
            if not final_taxid or final_taxid == "0":
                continue
            rows.append([a.read_id, a.sample_id, final_taxid, taxonomy.name(final_taxid),
                         taxonomy.rank(final_taxid), f"{a.posterior:.6g}", a.status])
        return rows
    return [
        [a.read_id, a.sample_id, a.assigned_taxid, a.assigned_name, a.assigned_rank, f"{a.posterior:.6g}", a.status]
        for a in assignments if a.assigned_taxid != "0"
    ]


def _lineage_rows(
    assignments: List[ReadAssignment], taxonomy: Taxonomy,
    filter_removal_log: Optional[Dict[Tuple[str, str], str]] = None,
) -> List[list]:
    """Posterior-weighted lineage counts; FINAL (rolled-up) calls when
    *filter_removal_log* is given, raw assignments otherwise."""
    cache = None
    if filter_removal_log is not None:
        from .read_fate import resolve_final_read_taxa
        assignments = list(assignments)
        cache = resolve_final_read_taxa(assignments, filter_removal_log, taxonomy)
    counts: Dict[tuple, float] = {}
    for a in assignments:
        taxid = a.assigned_taxid
        if cache is not None:
            taxid = cache[(a.sample_id, a.assigned_taxid)][0]
        if not taxid or taxid == "0":
            continue
        lineage = tuple(taxonomy.name(t) for t in taxonomy.lineage(taxid))
        counts[(a.sample_id, lineage)] = counts.get((a.sample_id, lineage), 0.0) + a.posterior
    return [
        [sample, f"{w:.6g}", ";".join(lin)]
        for (sample, lin), w in sorted(counts.items(), key=lambda kv: (kv[0][0], -kv[1]))
    ]


def _parse_count(raw: str) -> Optional[int]:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return None


class _MeganMatrix:
    """Taxon x sample count matrix. Summary-level (one row per taxon), so it
    is small enough to hold in memory even for large batches."""

    def __init__(self) -> None:
        self.samples: List[str] = []
        self.taxa: Dict[str, tuple] = {}
        self.counts: Dict[tuple, int] = {}

    def add_sample(self, sid: str) -> None:
        if sid not in self.samples:
            self.samples.append(sid)

    def add_file(self, path: Path, skip: Set[str] = frozenset(), only: Optional[Set[str]] = None) -> None:
        if not path.exists() or path.stat().st_size == 0:
            return
        with path.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            header = next(reader, None) or []
            cols = [
                (i, h) for i, h in enumerate(header)
                if h not in _MEGAN_KEYS and h not in skip and (only is None or h in only)
            ]
            for _, sid in cols:
                self.add_sample(sid)
            for raw in reader:
                if len(raw) != len(header):
                    continue
                row = dict(zip(header, raw))
                taxid = row.get("tax_id", "")
                if not taxid:
                    continue
                self.taxa.setdefault(taxid, (row.get("tax_name", ""), row.get("tax_rank", "")))
                for i, sid in cols:
                    n = _parse_count(raw[i])
                    if n:
                        self.counts[(taxid, sid)] = n

    def add_summaries(self, summaries: List[TaxonSummary]) -> None:
        for s in summaries:
            if s.taxid == "0":
                continue
            self.add_sample(s.sample_id)
            self.taxa.setdefault(s.taxid, (s.name, s.rank))
            self.counts[(s.taxid, s.sample_id)] = s.cumulative_hard_reads

    def write(self, path: Path) -> None:
        with _atomic_text_writer(path) as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(list(_MEGAN_KEYS) + self.samples)
            for taxid, (name, rank) in sorted(self.taxa.items(), key=lambda kv: kv[0]):
                writer.writerow([taxid, name, rank] + [self.counts.get((taxid, sid), 0) for sid in self.samples])


def write_metamerge_tables(
    outdir: str | Path, summaries: List[TaxonSummary], sample_ids: Optional[Iterable[str]] = None,
) -> None:
    """Write simple MetaMerge-friendly tables.

    These are intentionally rectangular TSVs that can be joined to Holi/metaDMG
    output by sample_id + taxid/scientific_name.

    Merges into an existing file (see the module docstring); *sample_ids*
    names the samples whose old rows to replace, so a re-run that now yields
    no rows still removes them. Defaults to the samples present in the rows.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    _merge_write_rows(outdir / METAMERGE_FILE, _METAMERGE_FIELDS, _metamerge_rows(summaries),
                      "sample_id", sample_ids)


def write_megan_wide(
    outdir: str | Path, summaries: List[TaxonSummary], sample_ids: Optional[Iterable[str]] = None,
) -> None:
    """Write a MEGAN-compatible wide count matrix for MetaMerge.

    Format: one row per taxon, one column per sample, values are
    cumulative_hard_reads (integer counts, matching MEGAN7 export style).
    MetaMerge expects columns named: tax_id, tax_name, tax_rank, then
    one column per library using the exact library names from the linker.

    Columns of *sample_ids* (default: the samples in *summaries*) are
    replaced wholesale, every other sample's column is kept.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / MEGAN_FILE
    replace = (
        {str(s) for s in sample_ids} if sample_ids is not None
        else {s.sample_id for s in summaries if s.taxid != "0"}
    )
    with exports_lock(outdir):
        existed = path.exists()
        matrix = _MeganMatrix()
        matrix.add_file(path, skip=replace)
        matrix.add_summaries(summaries)
        if not matrix.taxa and not existed:
            return
        matrix.write(path)


def write_holi_compat(
    outdir: str | Path,
    summaries: List[TaxonSummary],
    taxonomy: Optional[Taxonomy] = None,
    sample_ids: Optional[Iterable[str]] = None,
) -> None:
    """Write a Holi/metaDMG-compatible damage CSV for MetaMerge.

    Columns match what MetaMerge reads from a metaDMG output:
      sample, tax_id, tax_name, tax_rank, tax_path, N_reads, N_alignments,
      damage, significance, rho_Ac, MAP_valid

    The columns are kept for compatibility but are NOT metaDMG's quantities (W23):
      damage       mean per-read damage score, fraction 0-1 (diluted, about 0.6-0.85x the pooled
                   first/last-5-position terminal rate); not an amplitude.
      significance one-sided Z-like score of the terminal excess over the interior background
                   (Fillet's own, not metaDMG's); empty when the terminal counts are not stored.
      rho_Ac       not computed by Fillet: empty.
      MAP_valid    True only when the significance-gated terminal damage peak is non-zero (damage
                   detected); False for an undamaged library or when nothing was measurable.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    _merge_write_rows(outdir / HOLI_FILE, _HOLI_FIELDS, _holi_rows(summaries, taxonomy),
                      "sample", sample_ids, delimiter=",")


def write_read2tax(
    outdir: str | Path, assignments: List[ReadAssignment], sample_ids: Optional[Iterable[str]] = None,
    filter_removal_log: Optional[Dict[Tuple[str, str], str]] = None,
    taxonomy: Optional[Taxonomy] = None,
) -> None:
    """Per-read taxon table (read_id, sample_id, taxid, scientific_name, rank,
    posterior, status). Pass *filter_removal_log* and *taxonomy* to write the
    FINAL (gated, rolled-up) calls; without them the raw assignment is written."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    _merge_write_rows(outdir / READ2TAX_FILE, _READ2TAX_FIELDS,
                      _read2tax_rows(assignments, filter_removal_log, taxonomy),
                      "sample_id", sample_ids)


def write_krona_like(
    outdir: str | Path, assignments: List[ReadAssignment], taxonomy: Taxonomy,
    sample_ids: Optional[Iterable[str]] = None,
    filter_removal_log: Optional[Dict[Tuple[str, str], str]] = None,
) -> None:
    """Write a simple lineage table that many visualization tools can consume.

    Not a real Krona XML writer; intentionally a minimal lineage TSV for downstream
    custom plotting or possible Krona import. With *filter_removal_log* the
    counts are of FINAL (gated, rolled-up) calls, else of raw assignments.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    _merge_write_rows(outdir / LINEAGE_FILE, _LINEAGE_FIELDS,
                      _lineage_rows(assignments, taxonomy, filter_removal_log),
                      "sample_id", sample_ids)


def sample_export_name(kind_file: str, prefix: str) -> str:
    """Per-sample, sample-prefixed name of the read2tax / lineage-count file
    (``<prefix>.read2tax.tsv`` / ``<prefix>.lineage_counts.tsv``); every other
    export keeps its ``fillet_*`` name."""
    if kind_file == READ2TAX_FILE:
        return f"{prefix}.read2tax.tsv"
    if kind_file == LINEAGE_FILE:
        return f"{prefix}.lineage_counts.tsv"
    return kind_file


_PER_SAMPLE_GLOB = {READ2TAX_FILE: "*.read2tax.tsv", LINEAGE_FILE: "*.lineage_counts.tsv"}


def write_sample_exports(
    sample_dir: str | Path,
    sample_ids: Iterable[str],
    summaries: List[TaxonSummary],
    assignments: List[ReadAssignment],
    taxonomy: Taxonomy,
    lock_dir: Optional[str | Path] = None,
    filter_removal_log: Optional[Dict[Tuple[str, str], str]] = None,
    prefix: Optional[str] = None,
) -> None:
    """Write this run's five exports into its own per-sample folder.

    read2tax and lineage counts are FINAL calls (gated/rolled-up via
    resolve_final_read_taxa) and are named ``<prefix>.read2tax.tsv`` /
    ``<prefix>.lineage_counts.tsv`` (*prefix* defaults to the first sample id);
    *filter_removal_log* None means no taxon was filtered.

    Used by pipeline runs, where many samples share one top-level folder:
    each sample's files live in its own subfolder (nothing shared is
    rewritten here), and rebuild_combined_exports() assembles the top-level
    run-wide files from them. The files are replaced, not merged, so a
    re-run with zero rows leaves header-only files. *lock_dir* is the
    top-level folder whose rebuild must not read these files mid-write.
    """
    sample_dir = Path(sample_dir)
    sample_dir.mkdir(parents=True, exist_ok=True)
    ids = [str(s) for s in sample_ids]
    prefix = prefix or (ids[0] if ids else sample_dir.name)
    flog = filter_removal_log if filter_removal_log is not None else {}
    rows_by_file = {
        METAMERGE_FILE: _metamerge_rows(summaries),
        HOLI_FILE: _holi_rows(summaries, taxonomy),
        READ2TAX_FILE: _read2tax_rows(assignments, flog, taxonomy),
        LINEAGE_FILE: _lineage_rows(assignments, taxonomy, flog),
    }
    with exports_lock(lock_dir or sample_dir):
        for name, header, _col, delimiter in _ROW_EXPORTS:
            with _atomic_text_writer(sample_dir / sample_export_name(name, prefix)) as fh:
                writer = csv.writer(fh, delimiter=delimiter)
                writer.writerow(header)
                writer.writerows(rows_by_file[name])
        matrix = _MeganMatrix()
        for sid in ids:
            matrix.add_sample(sid)
        matrix.add_summaries(summaries)
        matrix.write(sample_dir / MEGAN_FILE)
        with _atomic_text_writer(sample_dir / SAMPLES_SIDECAR) as fh:
            fh.write("".join(f"{sid}\n" for sid in ids))


def _per_sample_export_dirs(samples_root: Path) -> List[Tuple[Path, Set[str]]]:
    if not samples_root.is_dir():
        return []
    # Recursive, so a per-sample folder nested deeper than one level is not
    # silently left out of the run-wide files.
    found = []
    for sidecar in sorted(samples_root.rglob(SAMPLES_SIDECAR)):
        if sidecar.is_file():
            ids = {line.strip() for line in sidecar.read_text(encoding="utf-8").splitlines() if line.strip()}
            found.append((sidecar.parent, ids))
    return found


def rebuild_combined_exports(outdir: str | Path, samples_root: Optional[str | Path] = None) -> None:
    """(Re)build the five run-wide export files in *outdir* from the
    per-sample folders under *samples_root* (default ``<outdir>/Analyses``).

    Rows already in a top-level file for samples that have no per-sample
    folder (files written before per-sample exports existed) are kept; a
    sample that has a folder is taken only from that folder, so its stale
    rows disappear even when its latest run produced none. Streams every
    file (no full load) and replaces each output atomically, under
    exports_lock(outdir).
    """
    outdir = Path(outdir)
    root = Path(samples_root) if samples_root is not None else outdir / "Analyses"
    with exports_lock(outdir):
        dirs = _per_sample_export_dirs(root)
        covered: Set[str] = set().union(*(ids for _, ids in dirs)) if dirs else set()
        for name, header, sample_col, delimiter in _ROW_EXPORTS:
            target = outdir / name
            if not dirs and not target.exists():
                continue
            with _atomic_text_writer(target) as fh:
                writer = csv.writer(fh, delimiter=delimiter)
                writer.writerow(header)
                if target.exists() and target.stat().st_size > 0:
                    for row, ordered in _iter_rows_as(target, header, delimiter):
                        if row.get(sample_col) not in covered:
                            writer.writerow(ordered)
                for d, ids in dirs:
                    srcs = [d / name]
                    pat = _PER_SAMPLE_GLOB.get(name)
                    if pat:  # sample-prefixed per-sample file; legacy name as fallback
                        found = sorted(p for p in d.glob(pat) if p.is_file())
                        if found:
                            srcs = found
                    for src in srcs:
                        if not src.exists():
                            continue
                        for row, ordered in _iter_rows_as(src, header, delimiter):
                            if row.get(sample_col) in ids:
                                writer.writerow(ordered)
        target = outdir / MEGAN_FILE
        if dirs or target.exists():
            matrix = _MeganMatrix()
            matrix.add_file(target, skip=covered)
            for d, ids in dirs:
                matrix.add_file(d / MEGAN_FILE, only=ids)
                for sid in sorted(ids):
                    matrix.add_sample(sid)
            matrix.write(target)
