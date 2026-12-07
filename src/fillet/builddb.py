"""Build a targeted LAST database for aDNA classification.

Workflow:
  1. expand_taxids(seed_taxids, nodes_path) — BFS through NCBI taxonomy to get all descendants
  2. extract_sequences_blastdbcmd(taxids, blast_db_dir, output_fasta) — blastdbcmd with BLASTDB env
  3. build_last_db(fasta, output_prefix, threads) — run lastdb

Typical usage::

    from fillet.builddb import build_subset_db

    result = build_subset_db(
        taxids=["9612", "9614"],          # e.g. Canidae, Caninae
        nodes_path="/path/to/nodes.dmp",
        blast_db_dir="/path/to/nt_blastdb/",
        output_prefix="/path/to/output/canidae_last",
        expand_descendants=True,
        threads=16,
    )
    print(result)
    # {'n_taxids': 412, 'n_sequences': 18723, 'output_prefix': '...', 'fasta': '...'}
"""

from __future__ import annotations

import contextlib
import fcntl
import hashlib
import json
import logging
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import defaultdict, deque
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, asdict, replace as _dc_replace
from pathlib import Path
from typing import TYPE_CHECKING, Any, Callable, Dict, Iterable, List, Optional, Set, Tuple

if TYPE_CHECKING:
    from .batch_display import LiveBatchDisplay

log = logging.getLogger(__name__)


class LastDbTimeoutError(RuntimeError):
    """Raised when lastdb exceeds the configured timeout."""


class LastDbHeadroomTimeoutError(RuntimeError):
    """Raised when _wait_for_lastdb_headroom() exceeds max_wait_sec without RAM clearing."""


def find_default_train_file() -> Optional[str]:
    """Return the path to the bundled aDNA LAST training file, or None if not found.

    The training file (nt_adna.train) is a custom substitution matrix developed
    for Fillet; it encodes aDNA-appropriate substitution rates and
    gap penalties (including C→T deamination at read ends). It is bundled with
    the Fillet package and automatically used by ``fillet metagenome`` when
    ``--last-train-file`` is not explicitly provided.
    """
    try:
        from importlib import resources
        path = resources.files("fillet.data").joinpath("nt_adna.train")
        # In Python 3.9+ resources.files returns a Traversable; resolve to str
        candidate = str(path)
        if Path(candidate).exists():
            return candidate
        # Fallback: resolve via __file__
        pkg_data = Path(__file__).parent / "data" / "nt_adna.train"
        if pkg_data.exists():
            return str(pkg_data)
    except Exception:
        pkg_data = Path(__file__).parent / "data" / "nt_adna.train"
        if pkg_data.exists():
            return str(pkg_data)
    return None

# ---------------------------------------------------------------------------
# Taxonomy helpers
# ---------------------------------------------------------------------------

def load_taxonomy_children(nodes_path: str) -> Dict[str, List[str]]:
    """Parse nodes.dmp into a {parent_taxid: [child_taxids]} dict.

    nodes.dmp format (tab-pipe-tab separated)::

        tax_id | parent_tax_id | rank | ...

    Self-loops (the root node 1→1) are excluded so BFS terminates cleanly.
    """
    children: Dict[str, List[str]] = defaultdict(list)
    with open(nodes_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t|\t")
            if len(parts) < 2:
                # Fallback: plain pipe separator
                parts = line.split("|")
            child = parts[0].strip()
            parent = parts[1].strip()
            if child != parent:  # skip root self-loop (1 → 1)
                children[parent].append(child)
    return dict(children)


# Ranks ordered low → high. Seeds whose effective rank is strictly above
# max_seed_rank are dropped before BFS expansion to prevent a single high-rank
# k-mer hit from pulling in millions of descendants.
# For "no rank" / "clade" nodes the nearest named ancestor is used.
# Level -1 means unknown → kept (conservative).
_RANK_LEVEL: Dict[str, int] = {
    # Strain-level and below
    "forma": 0, "varietas": 1, "subspecies": 2, "strain": 2,
    "biotype": 2, "genotype": 2, "isolate": 2, "morph": 2,
    "pathogroup": 2, "serogroup": 2, "serotype": 2,
    # Species
    "species": 3, "species subgroup": 4, "species group": 5,
    # Genus and below
    "subgenus": 6, "section": 6, "subsection": 6, "genus": 7,
    # Family and below
    "subtribe": 8, "tribe": 9, "subfamily": 10, "family": 11,
    # Order and above (these get dropped at default family cutoff)
    "superfamily": 12, "parvorder": 13, "infraorder": 14,
    "suborder": 15, "order": 16, "superorder": 17,
    "infraclass": 18, "subclass": 19, "class": 20, "superclass": 21,
    "subphylum": 22, "phylum": 23, "superphylum": 24,
    "subkingdom": 25, "kingdom": 26,
    # Top-level ranks — always drop at family cutoff
    "superkingdom": 27, "domain": 27,
    "realm": 27, "subrealm": 26,
    "cellular root": 28, "acellular root": 28,
}


def load_taxonomy_ranks_and_parents(nodes_path: str) -> tuple[Dict[str, str], Dict[str, str]]:
    """Return ({taxid: rank}, {taxid: parent_taxid}) from nodes.dmp."""
    ranks: Dict[str, str] = {}
    parents: Dict[str, str] = {}
    with open(nodes_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t|\t")
            if len(parts) < 3:
                parts = line.split("|")
            if len(parts) >= 3:
                taxid = parts[0].strip()
                parent = parts[1].strip()
                ranks[taxid] = parts[2].strip()
                if taxid != parent:
                    parents[taxid] = parent
    return ranks, parents


def _effective_rank_level(taxid: str, ranks: Dict[str, str], parents: Dict[str, str]) -> int:
    """Return the _RANK_LEVEL for taxid, walking up for 'no rank'/'clade' nodes.

    Returns -1 only if no named ancestor with a known rank is found (e.g. root).
    """
    visited: Set[str] = set()
    current = taxid
    while current and current not in visited:
        r = ranks.get(current, "")
        level = _RANK_LEVEL.get(r, -1)
        if level != -1:
            return level
        visited.add(current)
        current = parents.get(current, "")
    return -1  # root or orphan — no named ancestor found


def filter_seeds_by_rank(
    seed_taxids: Iterable[str],
    nodes_path: str,
    max_seed_rank: str = "family",
) -> tuple[Set[str], int]:
    """Drop seed taxids whose effective rank is strictly above *max_seed_rank*.

    For nodes with rank 'no rank' or 'clade', the nearest named ancestor's rank
    is used.  Taxid '1' (root) is always dropped.  Returns (filtered_set, n_dropped).
    """
    cutoff = _RANK_LEVEL.get(max_seed_rank)
    if cutoff is None:
        raise ValueError(f"Unknown rank '{max_seed_rank}'. Choose from: {sorted(_RANK_LEVEL)}")
    ranks, parents = load_taxonomy_ranks_and_parents(nodes_path)
    kept: Set[str] = set()
    n_dropped = 0
    for t in seed_taxids:
        t = str(t).strip()
        if t == "1":  # root — always drop
            n_dropped += 1
            continue
        level = _effective_rank_level(t, ranks, parents)
        if level == -1 or level <= cutoff:
            kept.add(t)
        else:
            n_dropped += 1
    return kept, n_dropped


def get_dropped_seed_taxids(
    seed_taxids: Iterable[str],
    nodes_path: str,
    max_seed_rank: str = "family",
) -> Set[str]:
    """Return the seed taxids that :func:`filter_seeds_by_rank` would drop.

    Mirrors filter_seeds_by_rank's exact rank-cutoff logic (same _RANK_LEVEL
    walk via _effective_rank_level) but returns the DROPPED set instead of the
    kept set + count. filter_seeds_by_rank's own return signature is left
    untouched -- it has ~15 tests in test_batch.py keyed on its exact
    (kept_set, n_dropped) shape -- this is a separate, additive companion for
    callers (e.g. pull_anchor_seeds_for_dropped) that need to know WHICH seeds
    were dropped, not just how many.
    """
    cutoff = _RANK_LEVEL.get(max_seed_rank)
    if cutoff is None:
        raise ValueError(f"Unknown rank '{max_seed_rank}'. Choose from: {sorted(_RANK_LEVEL)}")
    ranks, parents = load_taxonomy_ranks_and_parents(nodes_path)
    dropped: Set[str] = set()
    for t in seed_taxids:
        t = str(t).strip()
        if t == "1":  # root — always dropped, matches filter_seeds_by_rank
            dropped.add(t)
            continue
        level = _effective_rank_level(t, ranks, parents)
        if level != -1 and level > cutoff:
            dropped.add(t)
    return dropped


def pull_anchor_seeds_for_dropped(
    dropped_taxids: Iterable[str],
    nodes_path: str,
    index_path: "str | Path",
    blast_db_dir: "str | Path",
    output_fasta: Path,
    max_descendants: int = 100_000,
    max_anchors_per_seed: int = 8,
    verbose: bool = True,
) -> Tuple[int, Dict[str, int]]:
    """Pull a small, bounded anchor reference set for seeds that
    :func:`filter_seeds_by_rank`/:func:`get_dropped_seed_taxids` would
    otherwise drop entirely.

    filter_seeds_by_rank() exists to stop one ambiguous, coarse-rank
    KrakenUniq screening hit from BFS-pulling in an entire order/class/
    phylum's worth of descendants into the reference DB -- but the dropped
    taxon then has ZERO reference representation, which can orphan reads
    whose true source sits under it with no nearby reference to align to.
    Confirmed for 3 real taxa (Asterionella formosa, Thalassobaculum sp.
    OXR-137, Leptothermofonsia sichuanensis -- see
    option3a_anchor_pull_validation/PROGRESS.md): adding back a handful of
    representative sequences for exactly this case recovered 96.6% of the
    affected reads with 0% cross-clade misattribution.

    **Capping strategy (revised 2026-09-03 after real-data validation).** An
    earlier version of this function capped sequences per DESCENDANT taxon
    (reusing extract_sequences_tier_sorted's own max_seqs_per_taxon) and
    bounded eligibility by raw descendant-taxid count. Real numbers from the
    4 production datasets (Yukon/Patagonia/Ontario/WEurope) showed this does
    NOT bound total DB growth: capping at "2 sequences per descendant taxon"
    still pulled 35,054 sequences for the single Cyanophyceae case (26,520
    of its 35,531 descendants have >=1 real NT record) -- silently
    re-doing the exact full-clade expansion filter_seeds_by_rank exists to
    prevent, vs. the 5 sequences the original validation actually needed.

    This version instead caps TOTAL anchors PER DROPPED SEED at
    *max_anchors_per_seed*, regardless of clade size -- bounding total DB
    growth to a small, predictable `n_dropped_seeds * max_anchors_per_seed`
    no matter how large the underlying clade is. Anchors are spread across
    the seed's immediate taxonomic sub-branches (round-robin, best NT tier
    first within each branch) rather than piling onto whichever single
    species happens to have the most/best-tier records, so a small N still
    gives real taxonomic coverage of the dropped clade.

    Because the output size no longer depends on clade size,
    *max_descendants* now only bounds BFS/lookup compute cost and excludes
    a handful of genuinely nonsensical mega-basal seeds (root, "cellular
    organisms", Eukaryota, Opisthokonta all sit at 1.5-2.8 million
    descendants in real data -- two orders of magnitude above any real
    class/order/phylum clade observed, including Cyanophyceae's 35,531) --
    it is a generous sanity bound, not the thing doing the safety work.

    Returns
    -------
    (n_written, stats) -- *n_written* is the number of anchor sequences
    actually extracted; *stats* has keys ``n_dropped_seeds``, ``n_eligible``,
    ``n_too_broad_skipped``, ``n_anchor_accessions``.
    """
    stats: Dict[str, int] = {
        "n_dropped_seeds": 0, "n_eligible": 0,
        "n_too_broad_skipped": 0, "n_anchor_accessions": 0,
    }
    children = load_taxonomy_children(nodes_path)
    excluded = _bfs_descendants([ARTIFICIAL_SEQUENCES_ROOT_TAXID], children)

    # Pass 1 (cheap, pure taxonomy-tree walk): resolve eligibility and each
    # eligible seed's descendant/branch structure, without touching the
    # accession index yet.
    eligible: List[Tuple[str, Set[str], Dict[str, str]]] = []
    union_descendants: Set[str] = set()
    for t in dropped_taxids:
        t = str(t).strip()
        stats["n_dropped_seeds"] += 1
        descendants = _bfs_descendants([t], children) - excluded
        if len(descendants) > max_descendants:
            stats["n_too_broad_skipped"] += 1
            if verbose:
                log.info(
                    "Anchor-pull: seed %s subtree too broad (%d descendants > "
                    "max_descendants=%d) -- skipped, falling back to plain drop",
                    t, len(descendants), max_descendants,
                )
            continue
        stats["n_eligible"] += 1
        # Which of the seed's immediate children each descendant falls
        # under, so anchor selection can spread across the seed's major
        # sub-lineages instead of collapsing onto one well-sequenced branch.
        branch_of: Dict[str, str] = {t: t}  # the seed's own direct records, if any
        for child in children.get(t, []):
            for d in _bfs_descendants([child], children) - excluded:
                branch_of.setdefault(d, child)
        eligible.append((t, descendants, branch_of))
        union_descendants |= descendants

    if not eligible:
        output_fasta.write_text("")
        return 0, stats

    # Pass 2: ONE accession-index lookup for the union of every eligible
    # seed's descendants -- a single pass over the (potentially 100M+ row)
    # index regardless of how many dropped seeds are being processed, rather
    # than one pass per seed (a real production run can have 200+ dropped
    # seeds; a per-seed pass would make this function unusably slow).
    per_taxid_records = load_nt_accession_index(index_path, taxids=union_descendants)

    # Pass 3 (pure in-memory): per-seed branch-grouped round-robin selection.
    all_anchor_accessions: List[str] = []
    for t, descendants, branch_of in eligible:
        by_branch: Dict[str, List[Tuple[int, str]]] = defaultdict(list)
        for taxid in descendants:
            records = per_taxid_records.get(taxid)
            if not records:
                continue
            best = min(records, key=lambda r: r.tier)  # tier 1 = highest priority
            by_branch[branch_of.get(taxid, taxid)].append((best.tier, best.accession))
        for branch in by_branch:
            by_branch[branch].sort()  # best tier first within each branch

        branch_order = sorted(by_branch)
        picked: List[str] = []
        i = 0
        while len(picked) < max_anchors_per_seed and branch_order and any(by_branch[b] for b in branch_order):
            branch = branch_order[i % len(branch_order)]
            if by_branch[branch]:
                _, acc = by_branch[branch].pop(0)
                picked.append(acc)
            i += 1
        all_anchor_accessions.extend(picked)

    stats["n_anchor_accessions"] = len(all_anchor_accessions)
    if not all_anchor_accessions:
        output_fasta.write_text("")
        return 0, stats

    n_written = _fetch_sequences_by_accession(
        all_anchor_accessions, blast_db_dir, output_fasta, verbose=verbose,
    )
    return n_written, stats


# NCBI taxid 81077 = "artificial sequences" (root -> "other entries" -> "other
# sequences" -> "artificial sequences" -> e.g. "eukaryotic synthetic constructs"
# 111786 -> "eukaryotic synthetic construct" 111789). Every accession filed
# under this subtree is a lab construct -- cloning vectors, humanized genes,
# telomere episomes, Alu-repeat clones -- and can never legitimately match a
# real ancient-DNA sample. Excluding it is zero-risk to true positives.
# expand_taxids() is the single BFS entry point for every reference-taxid
# expansion path (build_subset_db, build_clade_mini_db, and the metagenome.py/
# batch.py screening/chunked-DB paths that call it directly), so excluding
# this subtree here covers all of them consistently.
ARTIFICIAL_SEQUENCES_ROOT_TAXID = "81077"


def _bfs_descendants(seed_taxids: Iterable[str], children: Dict[str, List[str]]) -> Set[str]:
    """BFS over an already-loaded {parent: [children]} map (inclusive of seeds).

    Shared tree-walk used by both expand_taxids()'s main expansion and its
    artificial-sequence exclusion, so both walk the same tree the same way.
    """
    visited: Set[str] = set()
    queue: deque[str] = deque(str(t).strip() for t in seed_taxids)
    while queue:
        taxid = queue.popleft()
        if taxid in visited:
            continue
        visited.add(taxid)
        for child in children.get(taxid, []):
            if child not in visited:
                queue.append(child)
    return visited


def expand_taxids(seed_taxids: Iterable[str], nodes_path: str) -> Set[str]:
    """BFS from seed taxids to include all descendants (inclusive).

    Parameters
    ----------
    seed_taxids:
        Iterable of NCBI taxid strings (e.g. ``["9612", "9614"]``).
    nodes_path:
        Path to NCBI taxonomy ``nodes.dmp``.

    Returns
    -------
    Set[str]
        All taxids in the subtree rooted at each seed taxid, including the
        seeds themselves, EXCLUDING taxid 81077 ("artificial sequences") and
        all of its descendants -- these are lab constructs, never a
        legitimate biological reference, regardless of whether they were
        pulled in via a broad ancestor seed or seeded directly (e.g. a
        KrakenUniq screening hit that itself resolved to a synthetic-
        construct taxid).
    """
    children = load_taxonomy_children(nodes_path)
    seeds = [str(t).strip() for t in seed_taxids]
    expanded = _bfs_descendants(seeds, children)
    excluded = _bfs_descendants([ARTIFICIAL_SEQUENCES_ROOT_TAXID], children)
    return expanded - excluded


# ---------------------------------------------------------------------------
# Memory utilities
# ---------------------------------------------------------------------------

def available_memory_gb() -> float:
    """Return available system RAM in GB.  Falls back to 8.0 if psutil is absent."""
    try:
        import psutil  # type: ignore
        return psutil.virtual_memory().available / (1024 ** 3)
    except Exception:
        try:
            # Linux fallback via /proc/meminfo
            with open("/proc/meminfo") as fh:
                for line in fh:
                    if line.startswith("MemAvailable"):
                        kb = int(line.split()[1])
                        return kb / (1024 ** 2)
        except Exception:
            pass
    return 8.0


def _available_ram_gb() -> float:
    """Return available RAM in GB from /proc/meminfo (Linux) or psutil fallback.

    Falls back to 8.0 GB if neither method works — a conservative value that
    prevents UniqWeight from being attempted on unknown-RAM systems rather than
    letting it run unchecked (the old ``float("inf")`` fallback caused OOM when
    RAM detection failed on non-standard Linux or systems without psutil).
    """
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / (1024 ** 2)
    except OSError:
        pass
    try:
        import psutil
        return psutil.virtual_memory().available / (1024 ** 3)
    except ImportError:
        pass
    import sys
    print(
        "WARNING: Cannot detect available RAM (no /proc/meminfo and psutil not installed). "
        "Assuming 8 GB available — UniqWeight will be skipped for databases larger than ~470 MB. "
        "Install psutil (`pip install psutil`) for accurate RAM detection.",
        file=sys.stderr,
    )
    return 8.0


def _running_lastdb_input_sizes() -> List[int]:
    """Return the input FASTA file sizes (bytes) of all currently-running lastdb processes.

    Reads each lastdb's /proc/PID/cmdline and stat()s the last positional argument
    (the input FASTA path).  Processes whose cmdline cannot be read are skipped.
    """
    sizes: List[int] = []
    try:
        for entry in os.scandir("/proc"):
            if not entry.name.isdigit():
                continue
            try:
                comm = Path(entry.path, "comm").read_text().strip()
                if comm != "lastdb":
                    continue
                cmdline = Path(entry.path, "cmdline").read_bytes().split(b"\x00")
                # Last non-empty token is the input FASTA path
                args = [a.decode(errors="replace") for a in cmdline if a]
                if not args:
                    continue
                fasta = Path(args[-1])
                if fasta.exists():
                    sizes.append(fasta.stat().st_size)
            except OSError:
                pass
    except OSError:
        pass
    return sizes


_RAM_GUARD_HEARTBEAT_SEC = 900  # how often the always-on wait heartbeat prints, independent of poll_sec


def _print_ram_guard_status(msg: str, *args: object) -> None:
    """Print an unbuffered, timestamped lastdb RAM-guard status line to stderr.

    Unlike the verbose-gated ``log.warning``/``log.info`` calls in
    :func:`_wait_for_lastdb_headroom`, this always fires regardless of the
    caller's ``verbose`` setting. Every production caller of that function
    passes ``verbose=False`` (the chunked-DB path hardcodes it, and the
    monolithic path passes it through unset), so without this, a multi-hour
    or multi-day RAM wait produces zero visible output anywhere -- no
    subprocess exists yet to inspect, no file is being written -- making a
    legitimate wait indistinguishable from a hang.
    """
    formatted = msg % args if args else msg
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {formatted}", file=sys.stderr, flush=True)


_LASTDB_RESERVATION_STALE_SEC = 600  # generous: spawning lastdb right after a
# reservation clears should take well under this; only covers a crashed/hung
# waiter that reserved but never actually launched.


def _lastdb_reservation_dir() -> Path:
    """Directory holding cross-process lastdb-launch reservations plus the lock
    file that serializes access to them. Overridable via FILLET_LASTDB_LOCK_DIR
    (tests isolate this to a per-test tmp_path; see tests/conftest.py) so test
    runs never touch the real shared production location."""
    return Path(os.environ.get("FILLET_LASTDB_LOCK_DIR") or tempfile.gettempdir()) / "fillet_lastdb_reservations"


@contextlib.contextmanager
def _lastdb_launch_lock():
    """Cross-process mutex serializing the RAM-guard's check-then-reserve step.

    Closes a real, confirmed gap: _wait_for_lastdb_headroom() only sees OTHER
    processes' RAM need once their lastdb subprocess has actually spawned (via
    _running_lastdb_input_sizes()'s /proc scan). Two separate waiters can both
    observe "clear to launch" within the same ~poll_sec window -- neither's
    subprocess is visible to the other yet -- and both proceed, jointly
    exceeding the RAM either check was individually based on. An flock()-based
    exclusive lock on a shared file makes each process's read-then-write of the
    reservation directory atomic with respect to every other process doing the
    same, so only one waiter at a time can ever decide "I'm clear" and record
    that decision for others to see.
    """
    reservation_dir = _lastdb_reservation_dir()
    reservation_dir.mkdir(parents=True, exist_ok=True)
    fd = os.open(str(reservation_dir / "lock"), os.O_CREAT | os.O_RDWR)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        try:
            yield reservation_dir
        finally:
            fcntl.flock(fd, fcntl.LOCK_UN)
    finally:
        os.close(fd)


def _pid_alive(pid: int) -> bool:
    """Best-effort liveness check via signal 0 (sends nothing, just probes)."""
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except OSError:
        return True  # e.g. EPERM (owned by another user) -- assume alive, safer than assuming dead
    return True


def _prune_and_sum_other_reservations(reservation_dir: Path, exclude_pid: int) -> float:
    """Sum reserved GB across all OTHER processes' active reservations.

    Discards (deletes) any reservation file that is unreadable, whose pid is no
    longer alive, or that has outlived _LASTDB_RESERVATION_STALE_SEC -- so a
    waiter that crashed (or was killed) between reserving and actually spawning
    lastdb can never permanently block every future waiter. Must be called
    while holding _lastdb_launch_lock().
    """
    total_gb = 0.0
    now = time.time()
    for entry in reservation_dir.glob("pid_*.json"):
        try:
            data = json.loads(entry.read_text())
            pid = int(data["pid"])
            created = float(data["created"])
            reserved_gb = float(data["need_gb"])
        except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError):
            entry.unlink(missing_ok=True)
            continue
        if (now - created) > _LASTDB_RESERVATION_STALE_SEC or not _pid_alive(pid):
            entry.unlink(missing_ok=True)
            continue
        if pid != exclude_pid:
            total_gb += reserved_gb
    return total_gb


def _write_lastdb_reservation(reservation_dir: Path, need_gb: float) -> None:
    """Record that this process is about to launch a lastdb needing *need_gb*.
    Must be called while holding _lastdb_launch_lock(), before releasing it --
    otherwise another waiter could slip through the same window this exists to
    close."""
    path = reservation_dir / f"pid_{os.getpid()}.json"
    path.write_text(json.dumps({"pid": os.getpid(), "need_gb": need_gb, "created": time.time()}))


def _release_lastdb_reservation() -> None:
    """Remove this process's own reservation, if any.

    Called by build_last_db() immediately after the lastdb subprocess is
    actually spawned -- at that point it's directly visible to
    _running_lastdb_input_sizes()'s own /proc scan, so the reservation is
    redundant and would double-count this job's RAM need if left in place.
    """
    path = _lastdb_reservation_dir() / f"pid_{os.getpid()}.json"
    try:
        path.unlink()
    except OSError:
        pass


def _wait_for_lastdb_headroom(
    fasta_size_bytes: int,
    poll_sec: int = 60,
    verbose: bool = True,
    max_wait_sec: Optional[int] = None,
) -> None:
    """Block until adding this lastdb won't push total estimated peak RAM past 85% of available.

    Estimates peak RAM for each currently-running lastdb from its input FASTA size
    (9× rule) and adds this job's estimate.  Only blocks when the combined total
    would exceed 85% of available RAM — so a small chunk (e.g. 19 GB → ~171 GB peak)
    can safely run alongside a large one when there is enough headroom.

    Also accounts for OTHER processes currently waiting in this same function that
    have already been cleared to launch but haven't spawned their lastdb subprocess
    yet (via a cross-process reservation, see _lastdb_launch_lock/
    _write_lastdb_reservation) -- without this, two waiters could both observe
    "clear" within the same poll window (neither's subprocess is visible to the
    other yet) and both proceed, jointly exceeding the RAM either check was based
    on. The check-then-reserve step itself is done under an flock() so it's
    atomic across processes; only the surrounding logging/sleep happens outside
    the lock.

    Polls every *poll_sec* seconds and logs a status line each time (gated by
    *verbose*, matching every other builddb log call). Separately, an
    always-on heartbeat prints directly to stderr regardless of *verbose* --
    once when the wait starts, then at most every 15 minutes of wall-clock
    wait time, and once when it clears -- so a real multi-hour/multi-day wait
    (which every production caller runs with verbose=False, and which has no
    subprocess yet for an operator to inspect) doesn't look identical to a
    hang from the outside.

    max_wait_sec:
        If not None, raise LastDbHeadroomTimeoutError once this many seconds have
        been spent waiting without RAM clearing, instead of polling forever. This
        loop runs BEFORE the lastdb subprocess is even started, so there's no
        subprocess for a caller to inspect (e.g. via /proc CPU-time deltas) to
        distinguish "still waiting" from "silently stuck forever" -- if this job's
        own estimated need alone already exceeds 90% of available RAM, `ram_ok`
        can never become true regardless of what else is running, and the
        pre-existing (default, still preserved when max_wait_sec is None)
        behavior is to poll every `poll_sec` seconds indefinitely with no escape.
        Default None keeps every existing caller's behavior unchanged.
    """
    need_gb = estimate_lastdb_memory_gb(fasta_size_bytes)
    first_wait = True
    waited_sec = 0
    last_heartbeat_sec = 0
    my_pid = os.getpid()

    while True:
        with _lastdb_launch_lock() as reservation_dir:
            avail_gb = _available_ram_gb()
            other_sizes = _running_lastdb_input_sizes()
            other_ram_gb = sum(estimate_lastdb_memory_gb(s) for s in other_sizes)
            reserved_gb = _prune_and_sum_other_reservations(reservation_dir, exclude_pid=my_pid)
            total_gb = need_gb + other_ram_gb + reserved_gb
            ram_ok = total_gb <= avail_gb * 0.90
            if ram_ok:
                _write_lastdb_reservation(reservation_dir, need_gb)

        if ram_ok:
            if not first_wait:
                _print_ram_guard_status(
                    "lastdb RAM guard: cleared — %.0f GB available, %.0f GB this job + "
                    "%.0f GB existing + %.0f GB reserved by other waiters = %.0f GB total "
                    "(≤90%%). Starting.",
                    avail_gb, need_gb, other_ram_gb, reserved_gb, total_gb,
                )
                if verbose:
                    log.info(
                        "lastdb RAM guard: cleared — %.0f GB available, %.0f GB this job + "
                        "%.0f GB existing + %.0f GB reserved by other waiters = %.0f GB total "
                        "(≤90%%). Starting.",
                        avail_gb, need_gb, other_ram_gb, reserved_gb, total_gb,
                    )
            return

        if max_wait_sec is not None and waited_sec >= max_wait_sec:
            raise LastDbHeadroomTimeoutError(
                f"lastdb RAM guard: waited {waited_sec}s (limit {max_wait_sec}s) for "
                f"headroom — {avail_gb:.0f} GB available, need {total_gb:.0f} GB total "
                f"({need_gb:.0f} GB this job + {other_ram_gb:.0f} GB existing + "
                f"{reserved_gb:.0f} GB reserved by other waiters). Giving up "
                "rather than blocking forever. Free RAM, lower max_seqs_per_taxon, or "
                "raise max_wait_sec if this environment genuinely needs longer."
            )

        if first_wait:
            _print_ram_guard_status(
                "lastdb RAM guard: waiting — %.0f GB this job + %.0f GB existing + %.0f GB "
                "reserved by other waiters = %.0f GB total, but only %.0f GB available "
                "(need ≤90%% = %.0f GB). Polling every %ds.",
                need_gb, other_ram_gb, reserved_gb, total_gb, avail_gb, avail_gb * 0.90, poll_sec,
            )
            if verbose:
                log.warning(
                    "lastdb RAM guard: waiting — %.0f GB this job + %.0f GB existing + %.0f GB "
                    "reserved by other waiters = %.0f GB total, but only %.0f GB available "
                    "(need ≤90%% = %.0f GB). Polling every %ds.",
                    need_gb, other_ram_gb, reserved_gb, total_gb, avail_gb, avail_gb * 0.90, poll_sec,
                )
            first_wait = False
            last_heartbeat_sec = waited_sec
        else:
            if waited_sec - last_heartbeat_sec >= _RAM_GUARD_HEARTBEAT_SEC:
                _print_ram_guard_status(
                    "lastdb RAM guard: still waiting — %.0f GB total estimated, %.0f GB "
                    "available (%d min elapsed).",
                    total_gb, avail_gb, waited_sec // 60,
                )
                last_heartbeat_sec = waited_sec
            if verbose:
                log.info(
                    "lastdb RAM guard: still waiting — %.0f GB total estimated, %.0f GB available.",
                    total_gb, avail_gb,
                )

        time.sleep(poll_sec)
        waited_sec += poll_sec


def estimate_lastdb_memory_gb(fasta_size_bytes: int) -> float:
    """Rough estimate of peak lastdb RAM from input FASTA size.

    lastdb constructs a suffix array (4 bytes/bp) plus intermediate bucket-sort
    buffers.  Peak memory during construction is approximately:
        4 bytes/bp × 0.9 (bases fraction of FASTA) × 2.5 (sort peak factor)
    which works out to ~9x the input FASTA size.  The previous 0.55x estimate
    was empirical for the *final* index size, not the construction peak — that
    mistake caused OOM on a 2 TB server indexing 283 GB (needed ~2.5 TB peak).
    """
    bases = fasta_size_bytes * 0.9          # ~10% overhead for FASTA headers
    suffix_array = bases * 4                # 4 bytes per base position
    peak = suffix_array * 2.5              # bucket-sort intermediate buffers
    return peak / (1024 ** 3)


def suggest_max_seqs_per_taxon(
    n_taxids: int,
    available_gb: float,
    avg_seq_len_bp: int = 1500,
) -> Optional[int]:
    """Return a per-taxon sequence cap so lastdb stays within available RAM.

    Targets using at most 40% of available RAM for the lastdb process, leaving
    headroom for other running jobs and OS page cache.

    Uses the corrected RAM model: lastdb peak ≈ 9× input FASTA size (suffix
    array construction), not 0.55× (which was the final index size).

    **Important caveat on n_taxids**: pass the BFS-expanded taxid count, not
    the seed count.  However, most expanded taxids have zero NT sequences —
    typically only 20-30% do — so this function will be conservative by a
    factor of ~3-5x.  That is intentional: when called before extraction (when
    we don't yet know which taxids have sequences), it is better to be safe.
    After extraction, ``memory_preflight_prompt`` uses the actual file size and
    will suggest a more precise cap if one is still needed.

    Tier examples (1500 bp avg seq length; re-verified directly against this
    function 2026-08-11 -- prior numbers here did not reproduce from the
    formula above and were stale):
      n_taxids=432,000 (conservative default -- raw BFS-expanded count):
        128 GB  →   9 seqs/taxon
        256 GB  →  18 seqs/taxon
        512 GB  →  37 seqs/taxon
        1 TB    →  75 seqs/taxon
        1.5 TB  → 113 seqs/taxon
        2 TB    → 150 seqs/taxon
      n_taxids=100,000 (realistic -- only the ~20-30% of expanded taxids that
      actually have NT sequences, per the caveat above):
        128 GB  →  40 seqs/taxon
        256 GB  →  81 seqs/taxon
        512 GB  → 162 seqs/taxon
        1 TB    → 325 seqs/taxon
        1.5 TB  → 488 seqs/taxon
        2 TB    → 651 seqs/taxon
    """
    if n_taxids <= 0:
        return None

    # Target: lastdb peak ≤ 40% of available RAM.
    # peak ≈ 9 × FASTA size  →  max_fasta = available × 0.40 / 9
    max_fasta_gb = (available_gb * 0.40) / 9.0
    budget_bytes = max_fasta_gb * (1024 ** 3)
    per_taxon = max(1, int(budget_bytes / avg_seq_len_bp / n_taxids))
    return per_taxon


def _fmt_time(minutes: float) -> str:
    h = int(minutes // 60)
    m = int(minutes % 60)
    if h:
        return f"{h}h {m:02d}m"
    return f"{m}m"


def memory_preflight_prompt(
    fasta_size_bytes: int,
    available_gb: float,
    n_taxids: int,
    threads: int = 16,
    yes: bool = False,
) -> Optional[int]:
    """Interactive pre-flight check before lastdb when RAM may be insufficient.

    Returns the ``max_seqs_per_taxon`` the user chose, or 0 to abort.
    Returns -1 if RAM is fine and no action is needed.

    When *yes* is True or stdin is not a TTY, silently applies the auto-cap
    recommendation without prompting.

    Time estimate for lastdb: empirical ~1.2 GB/min/thread for suffix array
    construction on local SSD; ~0.4 GB/min/thread on NFS.  We assume NFS
    (conservative) so all estimates err on the safe side.
    """
    import sys

    need_gb = estimate_lastdb_memory_gb(fasta_size_bytes)
    fasta_gb = fasta_size_bytes / (1024 ** 3)

    if need_gb <= available_gb * 0.40:
        return -1  # Fine — well within the safe 40% target.

    auto_cap = suggest_max_seqs_per_taxon(n_taxids, available_gb) or 500

    def _est_time_min(sz_gb: float) -> float:
        # NFS conservative: ~0.4 GB/min/thread effective throughput
        return max(1.0, sz_gb / max(threads * 0.4, 1))

    full_time = _fmt_time(_est_time_min(fasta_gb))
    auto_fasta_gb = (n_taxids * auto_cap * 1500) / (1024 ** 3)
    auto_time = _fmt_time(_est_time_min(auto_fasta_gb))
    auto_ram = estimate_lastdb_memory_gb(int(auto_fasta_gb * 1024 ** 3))

    BAR = "═" * 62
    warn_color = "\033[93m" if sys.stderr.isatty() else ""
    reset = "\033[0m" if sys.stderr.isatty() else ""
    bold = "\033[1m" if sys.stderr.isatty() else ""

    msg = (
        f"\n{warn_color}╔{BAR}╗\n"
        f"║  {bold}Memory warning:{reset}{warn_color} lastdb may need ~{need_gb:.0f} GB RAM  "
        + " " * max(0, 44 - len(f"lastdb may need ~{need_gb:.0f} GB RAM")) + "║\n"
        f"║  Available: {available_gb:.0f} GB   |   FASTA: {fasta_gb:.1f} GB   "
        + " " * max(0, 44 - len(f"Available: {available_gb:.0f} GB   |   FASTA: {fasta_gb:.1f} GB")) + "║\n"
        f"╠{BAR}╣\n"
        f"║  Options:                                                      ║\n"
        f"║  {bold}[1]{reset}{warn_color} Auto-cap (recommended)                                     ║\n"
        f"║      Limit to {auto_cap:,} seqs/taxon → ~{auto_fasta_gb:.1f} GB FASTA, "
        f"~{auto_ram:.0f} GB RAM{' ' * max(0, 12 - len(f'{auto_fasta_gb:.1f}') - len(f'{auto_ram:.0f}'))}║\n"
        f"║      Estimated time: {auto_time}{' ' * max(0, 41 - len(auto_time))}║\n"
        f"║  {bold}[2]{reset}{warn_color} Enter a custom --max-seqs-per-taxon value                 ║\n"
        f"║  {bold}[3]{reset}{warn_color} Continue as-is (risky — may exhaust RAM or swap)          ║\n"
        f"║      Estimated time: {full_time}{' ' * max(0, 41 - len(full_time))}║\n"
        f"║  {bold}[4]{reset}{warn_color} Abort                                                     ║\n"
        f"╚{BAR}╝{reset}\n"
    )

    sys.stderr.write(msg)

    if yes or not sys.stdin.isatty():
        sys.stderr.write(
            f"[Fillet] Non-interactive or --yes: applying auto-cap "
            f"({auto_cap:,} seqs/taxon).\n"
        )
        return auto_cap

    while True:
        try:
            choice = input("Enter choice [1]: ").strip() or "1"
        except (EOFError, KeyboardInterrupt):
            sys.stderr.write("\n[Fillet] Aborted.\n")
            return 0

        if choice == "1":
            return auto_cap
        elif choice == "2":
            try:
                val = input(f"  Enter max seqs per taxon (current: unlimited, suggested: {auto_cap:,}): ").strip()
                cap = int(val)
                if cap <= 0:
                    print("  Must be > 0.")
                    continue
                return cap
            except (ValueError, EOFError):
                print("  Invalid number.")
                continue
        elif choice == "3":
            sys.stderr.write(
                "[Fillet] Proceeding with full database. Monitor memory with: "
                "watch -n5 free -h\n"
            )
            return None  # no cap
        elif choice == "4":
            sys.stderr.write("[Fillet] Aborted by user.\n")
            return 0
        else:
            print("  Please enter 1, 2, 3, or 4.")


# ---------------------------------------------------------------------------
# Sequence extraction via blastdbcmd
# ---------------------------------------------------------------------------

_REFSEQ_PREFIX_RE = re.compile(
    r'^(?:NC|NM|NR|NG|NW|NT|NZ|AC|WP|XM|XR|XP)_', re.IGNORECASE
)


def _is_refseq(accession: str) -> bool:
    """Return True if *accession* looks like an NCBI RefSeq record."""
    return bool(_REFSEQ_PREFIX_RE.match(accession))


def _accession_priority(accession: str) -> int:
    """Source quality score for within-tier ordering (higher = better).

    2 = curated RefSeq (NC_*, AC_*)
    1 = other RefSeq (NM_*, NR_*, NZ_CP*, etc.)
    0 = GenBank or unknown
    """
    if _NC_PREFIX.match(accession) or _AC_PREFIX.match(accession):
        return 2
    if _is_refseq(accession):
        return 1
    return 0


# ---------------------------------------------------------------------------
# Reference quality filtering (adapter screening, N-content, low-complexity)
# ---------------------------------------------------------------------------

# Sequencing adapter sequences for contamination screening.
# These are the most prevalent adapters found in GenBank/RefSeq submissions.
_ADAPTER_SEQS: List[str] = [
    "AATGATACGGCGACCACCGAGATCTACAC",                        # Illumina TruSeq Universal
    "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",                   # Illumina TruSeq HT Read2
    "CTGTCTCTTATACACATCT",                                   # Nextera transposase
    "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA",                     # BGI
    "CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT",            # Ion Torrent
    "ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT",        # PacBio SMRTbell
    "AATGTACTTCGTTCAGTTACGTATTGCT",                         # Oxford Nanopore
]
_ADAPTER_KMER_MIN = 15   # minimum k-mer length for adapter match


def _rc(seq: str) -> str:
    """Reverse complement of DNA sequence."""
    comp = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return seq.translate(comp)[::-1]


def _build_adapter_kmers(seqs: List[str], kmin: int) -> frozenset:
    """Build frozenset of all k-mers ≥ kmin from adapter sequences + their RC."""
    kmers: Set[str] = set()
    for seq in seqs:
        for k in range(kmin, len(seq) + 1):
            for i in range(len(seq) - k + 1):
                kmer = seq[i:i+k].upper()
                kmers.add(kmer)
                kmers.add(_rc(kmer).upper())
    return frozenset(kmers)


# Precomputed at module load — cheap (7 short sequences).
_ADAPTER_KMERS: frozenset = _build_adapter_kmers(_ADAPTER_SEQS, _ADAPTER_KMER_MIN)


def _has_adapter_contamination(seq: str, terminal_bp: int = 100) -> bool:
    """Return True if *seq* has adapter k-mer hits in the first/last *terminal_bp* bases.

    Screens only the terminal regions where adapter contamination concentrates.
    """
    seq_upper = seq.upper()
    ends = [seq_upper[:terminal_bp], seq_upper[-terminal_bp:]]
    for region in ends:
        for i in range(len(region) - _ADAPTER_KMER_MIN + 1):
            if region[i:i+_ADAPTER_KMER_MIN] in _ADAPTER_KMERS:
                return True
    return False


def _low_complexity_fraction(seq: str, window: int = 64, kmer: int = 4,
                              complexity_threshold: float = 0.25) -> float:
    """Fraction of windows below complexity_threshold (DUST-like filter).

    Uses normalised k-mer entropy within sliding windows.  A window is
    'low complexity' if its entropy / log2(4^k) < complexity_threshold.
    Only windows without N bases are counted.

    Returns 0.0 for sequences shorter than *window*.
    """
    from math import log2
    n = len(seq)
    if n < window:
        return 0.0
    seq_upper = seq.upper()
    max_entropy = log2(min(window - kmer + 1, 4**kmer)) if window > kmer else 1.0
    if max_entropy <= 0:
        return 0.0
    n_total = 0
    n_low = 0
    for start in range(0, n - window + 1, window // 2):  # 50% overlap
        win = seq_upper[start:start+window]
        if win.count("N") / window > 0.1:  # skip N-heavy windows
            continue
        counts: Dict[str, int] = {}
        has_n = False
        for j in range(len(win) - kmer + 1):
            km = win[j:j+kmer]
            if "N" in km:
                has_n = True
                continue
            counts[km] = counts.get(km, 0) + 1
        if has_n or not counts:
            continue
        total = sum(counts.values())
        entropy = -sum((c / total) * log2(c / total) for c in counts.values() if c > 0)
        n_total += 1
        if entropy / max_entropy < complexity_threshold:
            n_low += 1
    return n_low / max(1, n_total)


def _find_cp_ir_boundaries(
    seq: str,
    min_ir_len: int = 5000,
    kmer: int = 31,
) -> Optional[Tuple[int, int, int, int]]:
    """Find the two inverted-repeat (IR) copies in a chloroplast genome sequence.

    Returns ``(ira_start, ira_end, irb_start, irb_end)`` (0-based, end exclusive)
    where ira_start < irb_start, or ``None`` when no IR of at least *min_ir_len*
    is found.

    Algorithm: for every k-mer, check whether its reverse complement appears
    somewhere else in the genome at a distance > *min_ir_len*.  Positions that
    satisfy this are "in IR".  The two longest contiguous runs of in-IR positions
    are the two IR copies.

    Limitations: does not handle linearisation across the IR/LSC junction (rare
    for RefSeq NC_ accessions).  Works for cp genomes ≥ 2 × min_ir_len.
    """
    seq_up = seq.upper()
    n = len(seq_up)
    if n < 2 * min_ir_len:
        return None

    # Build: RC_kmer → list of forward positions where it appears.
    rc_to_fwd: Dict[str, List[int]] = {}
    for i in range(n - kmer + 1):
        km = seq_up[i:i + kmer]
        rc = _rc(km)
        if rc not in rc_to_fwd:
            rc_to_fwd[rc] = []
        rc_to_fwd[rc].append(i)

    # Mark position i as "in IR" if its RC appears >min_ir_len away.
    in_ir = bytearray(n)
    for i in range(n - kmer + 1):
        km = seq_up[i:i + kmer]
        if km in rc_to_fwd:
            for j in rc_to_fwd[km]:
                if abs(i - j) > min_ir_len:
                    in_ir[i] = 1
                    break

    # Collect contiguous runs of in_ir=1.
    runs: List[Tuple[int, int]] = []
    start: Optional[int] = None
    for i in range(n):
        if in_ir[i] and start is None:
            start = i
        elif not in_ir[i] and start is not None:
            runs.append((start, i))
            start = None
    if start is not None:
        runs.append((start, n))

    # Keep only runs at least min_ir_len - kmer long (kmer offset means the last
    # k-mer starts at end - kmer + 1, so the run is effectively kmer-1 bp longer).
    min_run = max(1, min_ir_len - kmer)
    runs = [(s, e) for s, e in runs if e - s >= min_run]
    if len(runs) < 2:
        return None

    # Take the two longest runs; extend end by kmer-1 to cover the full last k-mer.
    runs.sort(key=lambda r: r[1] - r[0], reverse=True)
    (a_s, a_e), (b_s, b_e) = runs[0], runs[1]
    a_e = min(a_e + kmer - 1, n)
    b_e = min(b_e + kmer - 1, n)

    # Return in positional order (IR-A = first, IR-B = second).
    if a_s < b_s:
        return (a_s, a_e, b_s, b_e)
    return (b_s, b_e, a_s, a_e)


def mask_chloroplast_ir(
    seq: str,
    min_ir_len: int = 5000,
    kmer: int = 31,
) -> str:
    """Mask the second IR copy (IR-B) in a chloroplast sequence with N's.

    Chloroplast genomes contain a large inverted repeat (~20–30 kb) duplicated
    as IR-A and IR-B flanking the small single-copy (SSC) region.  Reads mapping
    to the IR align equally to both copies, artificially inflating stacking metrics.
    Masking IR-B ensures those reads map uniquely to IR-A.

    Returns *seq* unchanged if no IR of at least *min_ir_len* is detected.
    """
    result = _find_cp_ir_boundaries(seq, min_ir_len=min_ir_len, kmer=kmer)
    if result is None:
        return seq
    _, _, irb_start, irb_end = result
    return seq[:irb_start] + "N" * (irb_end - irb_start) + seq[irb_end:]


# Keywords identifying plastid (chloroplast/plastid) sequences in FASTA headers.
_PLASTID_HEADER_KEYWORDS = frozenset({"chloroplast", "plastid", "plastome"})


def filter_reference_sequences(
    fasta_path: Path,
    max_n_fraction: float = 0.05,
    check_adapters: bool = True,
    adapter_terminal_bp: int = 100,
    max_low_complexity: float = 0.60,
    min_length: int = 0,
    mask_cp_ir: bool = False,
    cp_ir_min_len: int = 5000,
    cp_ir_kmer: int = 31,
    verbose: bool = True,
) -> Dict[str, int]:
    """Quality-filter an extracted reference FASTA in-place (streaming, low-memory).

    Applies Phase C filters from the reference selection pipeline:
    1. Length re-check (when min_length > 0)
    2. N-content: drop if > max_n_fraction ambiguous bases after terminal-N trim
    3. Adapter contamination: drop if any adapter k-mer hit in terminal regions
    4. Low-complexity: drop if > max_low_complexity fraction of windows are low-entropy

    Works as a streaming single-pass rewrite — reads and writes one sequence at a
    time; safe for large FASTAs (bacteria chunks > 50 GB).

    Returns stats dict: n_in, n_removed_length, n_removed_n, n_removed_adapter,
    n_removed_complexity, n_out.
    """
    tmp_path = fasta_path.with_suffix(".filter_tmp.fa")
    n_in = n_removed_length = n_removed_n = n_removed_adapter = n_removed_complexity = 0

    def _write_seq(out, hdr: str, seq: str) -> None:
        out.write(hdr + "\n")
        out.write(seq + "\n")

    with open(fasta_path, encoding="utf-8", errors="replace") as fin, \
         open(tmp_path, "w", encoding="utf-8") as fout:
        current_header: Optional[str] = None
        current_parts: List[str] = []

        def _flush() -> None:
            nonlocal n_in, n_removed_length, n_removed_n, n_removed_adapter, n_removed_complexity
            if current_header is None:
                return
            seq = "".join(current_parts)
            n_in += 1

            # 1. Length
            if min_length > 0 and len(seq) < min_length:
                n_removed_length += 1
                return

            seq_upper = seq.upper()

            # 2. N-content: trim terminal N-runs first, then check fraction
            stripped = seq_upper.strip("N")
            if len(stripped) == 0:
                n_removed_n += 1
                return
            n_count = sum(1 for c in stripped if c not in "ACGT")
            if n_count / len(stripped) > max_n_fraction:
                n_removed_n += 1
                return

            # 3. Adapter contamination
            if check_adapters and _has_adapter_contamination(seq_upper, adapter_terminal_bp):
                n_removed_adapter += 1
                return

            # 4. Low-complexity (only for sequences ≥ 64 bp)
            if len(seq) >= 64:
                lc = _low_complexity_fraction(seq_upper)
                if lc > max_low_complexity:
                    n_removed_complexity += 1
                    return

            # 5. Chloroplast IR masking: mask IR-B with N's so reads map uniquely
            # to IR-A.  Triggered only when mask_cp_ir=True AND the header
            # contains a plastid keyword.  Applied after quality filtering so
            # N-content check does not count the freshly masked N's.
            out_seq = seq
            if mask_cp_ir:
                hdr_lower = current_header.lower()
                if any(kw in hdr_lower for kw in _PLASTID_HEADER_KEYWORDS):
                    out_seq = mask_chloroplast_ir(seq, min_ir_len=cp_ir_min_len, kmer=cp_ir_kmer)

            _write_seq(fout, current_header, out_seq)

        for line in fin:
            line = line.rstrip("\n")
            if line.startswith(">"):
                _flush()
                current_header = line
                current_parts = []
            else:
                current_parts.append(line)
        _flush()

    # Atomic replace
    tmp_path.replace(fasta_path)

    n_out = n_in - n_removed_length - n_removed_n - n_removed_adapter - n_removed_complexity
    if verbose:
        log.info(
            "filter_reference_sequences: %d → %d sequences "
            "(removed %d short, %d N-heavy, %d adapter, %d low-complexity)",
            n_in, n_out, n_removed_length, n_removed_n, n_removed_adapter, n_removed_complexity,
        )
    return {
        "n_in": n_in,
        "n_removed_length": n_removed_length,
        "n_removed_n": n_removed_n,
        "n_removed_adapter": n_removed_adapter,
        "n_removed_complexity": n_removed_complexity,
        "n_out": n_out,
    }


# ---------------------------------------------------------------------------
# Reference tier classification and mode configuration
# ---------------------------------------------------------------------------

@dataclass
class SequenceMetadata:
    """Metadata for one NT sequence returned by blastdbcmd metadata pass."""
    accession: str
    taxid: str
    length: int
    title: str
    tier: int = 0
    subtype: str = ""


@dataclass
class RefModeConfig:
    """Sub-caps per sequence type for a reference selection mode.

    Sub-caps are applied per-taxon.  After filling each sub-cap, any remaining
    total_cap budget is *not* re-allocated to other tiers — partial counts are
    kept to honour the intent of each mode.
    """
    name: str
    organelle_cap: int         # mitochondria / chloroplasts / plastids (Tier 1)
    nuclear_chrom_cap: int     # RefSeq chromosomes, complete bac/arch genomes (Tier 2)
    refseq_transcript_cap: int # NM_* / NR_* mRNA and ncRNA (Tier 3)
    barcode_cap: int           # COI / ITS / 16S / rbcL / matK / cytb … (Tier 4)
    genbank_long_cap: int      # GenBank ≥1000 bp, not predicted, not scaffold (Tier 5)
    predicted_cap: int         # XM_* / XR_* predicted sequences (Tier 6)
    min_length_barcode: int = 200   # real barcodes are ≥200 bp
    min_length_genbank: int = 300   # general GenBank floor
    # Upper length cap for Tier-2 nuclear sequences.  0 = no limit.
    # Set to ~15 Mb to accept complete bacterial/archaeal genomes (≤10 Mb)
    # while excluding large eukaryote chromosomes (typically ≥20 Mb).
    nuclear_chrom_max_length: int = 0
    # Per-subtype organelle override: when ≥0, chloroplast sequences use this
    # cap instead of organelle_cap. Useful for plants where cp_cap ≠ mt_cap.
    # Default -1 = use organelle_cap for both mito and plastid.
    plastid_cap: int = -1
    # Upper length ceilings for organelle and barcode sequences.  0 = no limit.
    # organelle_max_length: applied to mito sequences (and plastid when
    #   plastid_max_length==0). Animal mt ≤20 kb; plant mt ≤2 Mb.
    # plastid_max_length: applied to plastid sequences when >0, otherwise falls
    #   back to organelle_max_length.  Plant cp ≤200 kb.
    # barcode_max_length: applied to barcode (COI/ITS/16S/…) sequences.
    organelle_max_length: int = 0
    plastid_max_length: int = 0
    barcode_max_length: int = 0
    # Upper length ceiling for Tier-5 "gbl" (long GenBank, non-predicted)
    # sequences.  0 = no limit.  Tier 5 is the fallback bucket for anything
    # not recognized as organelle/nuclear-chromosome/mRNA/barcode -- it has
    # historically had NO length ceiling at all, which matters because a
    # full nuclear chromosome that fails Tier 2's accession-prefix allowlist
    # (e.g. an as-yet-unrecognized submission convention) falls straight
    # through to this unbounded tier instead of being rejected, directly
    # defeating kingdoms that set nuclear_chrom_cap=0 specifically to
    # hard-exclude nuclear chromosomes (animals/plants/fungi/protists).  Set
    # this for those kingdoms as a defense-in-depth safety net -- bacteria/
    # archaea/viruses legitimately allow nuclear_chrom_cap>0 with their own
    # nuclear_chrom_max_length ceiling on the intended Tier-2 channel, so
    # they leave this at 0 (no additional Tier-5 ceiling needed).
    genbank_long_max_length: int = 0
    # When > 0, diversity-select this many mt genomes per taxon after extraction.
    # organelle_cap becomes the fetch pool; organelle_diversity_n is the keep target.
    # Silently clamped to organelle_cap when larger.
    organelle_diversity_n: int = 0
    # User-facing overrides for organelle_cap/organelle_diversity_n (CLI:
    # --organelle-cap/--organelle-diversity-n), None (default) = no override,
    # every kingdom keeps its own hardcoded tuning exactly as before. When set,
    # get_kingdom_ref_config() applies them ONLY to kingdoms that already have
    # diversity-select active (resolved organelle_diversity_n > 0 under the
    # kingdom's own branch -- currently "animals", or plants/fungi when
    # test_plant_fungi_organelle_diversity is set) -- this raises/lowers an
    # ALREADY-active knob rather than switching diversity-select on for a
    # kingdom that doesn't have it (bacteria/archaea/viruses always have
    # organelle_cap=0 and are unaffected regardless of this override, by
    # design -- see _apply_organelle_cap_override()). Read only by
    # get_kingdom_ref_config(); a bare RefModeConfig used directly (not
    # passed through that function) ignores these fields entirely.
    organelle_cap_override: Optional[int] = None
    organelle_diversity_n_override: Optional[int] = None
    # Per-kingdom override for the "mito_partial" near-complete length floor
    # (see _PLANT_MITO_NEAR_COMPLETE_MIN_LENGTH's comment above
    # classify_sequence_tier()). 0 (default) = no override -- rely entirely on
    # classify_sequence_tier()'s own _MITO_NEAR_COMPLETE_MIN_LENGTH check
    # (calibrated from animal mitochondrial genome size). Set > 0 for kingdoms
    # whose organelle genome size differs enough from that calibration to make
    # the animal-derived floor meaningless (plants, ~10-100x larger) --
    # select_accessions_by_tier() re-checks any "mito_partial" record's length
    # against this value, on top of the floor classify_sequence_tier() already
    # applied. Only affects "mito_partial"; the exact "mito" (true "complete
    # genome") subtype is unaffected regardless of length.
    mito_partial_min_length: int = 0
    # Default-on: when False, get_kingdom_ref_config()'s "plants" branch zeroes
    # out organelle_cap (mito) for plant taxa while leaving plastid_cap
    # untouched -- see that branch's own comment for why chloroplast/plastid
    # selection is unaffected. Read only by the "plants" kingdom branch; every
    # other kingdom ignores this field, so setting it has no effect on
    # animal/fungi/bacteria/etc. reference selection. Default True (include)
    # matches the original, pre-2026-08-24 behavior -- plant signal in
    # shotgun data is small overall, but mitochondrial reads are the single
    # largest category within it, and at least one real simulated panel
    # (Crawford/Ontario's algae/lichen component) depends on a real plant
    # mitochondrial reference -- see project memory (pending-decisions item
    # 25) for the full real-data writeup behind this default.
    include_plant_mito: bool = True
    # Opt-in, default-off validation flag (WEurope Calluna vulgaris / organelle-richness
    # investigation, 2026-08-31): when True, get_kingdom_ref_config()'s "plants" and
    # "fungi" branches widen their organelle/plastid fetch pool and enable
    # organelle_diversity_n, mirroring the "animals" branch's already-shipped tuning
    # (organelle_cap 3->15/diversity_n 0->8, see that branch's own comment). Read only
    # by those two kingdom branches; every other kingdom ignores this field. This
    # exists to let a caller test the animal-style fix for plants/fungi WITHOUT
    # touching the shipped "organelles-prokaryotes" preset's behavior for anyone who
    # doesn't explicitly opt in via the "organelles-prokaryotes-plant-fungi-diversity-test"
    # preset below.
    test_plant_fungi_organelle_diversity: bool = False
    # Opt-in, default-off (0): when > 0, select_accessions_by_tier() caps
    # "barcode" (Tier 4) candidates PER DISTINCT LOCUS TYPE (COI, 16S_rRNA,
    # ITS, rbcL, etc. -- via the existing _classify_barcode_locus() helper)
    # instead of applying barcode_cap as one flat total across every locus
    # combined. Read by get_kingdom_ref_config() and threaded into every
    # kingdom branch's returned config; every ref_mode that doesn't set this
    # (i.e. every one except "kraken-screening") keeps today's flat-total
    # behavior unchanged. Added 2026-09-06 after real-data analysis (two
    # independent investigations, see project_krakenuniq_screening_reduction_
    # and_dbtools_2026-09-03 memory) found the flat total-across-loci cap
    # silently collapses ~1-in-5 multi-locus animal taxa (e.g. one with both
    # COI and 16S deposited in NT) down to a single retained locus, chosen
    # purely by RefSeq-priority-then-length with zero gene-identity
    # awareness -- a real aDNA sensitivity risk (a damaged read overlapping
    # the DROPPED locus shares no k-mers with anything retained for that
    # taxon, so it never gets flagged as a KrakenUniq screening candidate at
    # all). A per-locus cap of 1 measurably BEATS even the current shipped
    # flat cap=5 default on locus-diversity preserved (1.365 vs 1.256 mean
    # distinct loci kept per animal taxon) while using ~32% fewer sequences
    # and ~34% less bp -- a genuine Pareto improvement for screening
    # purposes, not a size-vs-sensitivity trade-off.
    barcode_per_locus_cap: int = 0
    # Opt-in, default-off (0): when > 0, get_kingdom_ref_config()'s
    # bacteria/archaea branch uses THIS value for nuclear_chrom_cap instead
    # of its normal 3. Every other kingdom branch ignores this field. Added
    # 2026-09-06: real full-NT accession-index measurement found bacteria are
    # only ~14% of the kraken-screening library's sequence COUNT but ~85% of
    # its total bp (nuclear_chrom_cap=3 at nuclear_chrom_max_length=15Mb
    # admits up to 3 near-complete bacterial genomes per taxon, each
    # potentially multiple Mb -- dwarfing every barcode/organelle sequence by
    # orders of magnitude). Screening only needs to narrow candidates to
    # roughly the right part of the tree (RefKing resolves strain-level
    # identity downstream, not KrakenUniq) so a single representative genome
    # per bacterial/archaeal taxon costs essentially nothing for screening
    # purposes while capturing most of the achievable bp reduction.
    bacteria_nuclear_chrom_cap_override: int = 0
    # User-facing override for barcode_per_locus_cap (CLI: --barcode-per-locus-cap).
    # None (default) = no override -- every ref_mode keeps its own shipped
    # barcode_per_locus_cap value (0/off for every real classification preset;
    # only "kraken-screening" ships 1). Unlike organelle_cap_override (gated to
    # kingdoms that already have organelle diversity-select active), this override
    # is scoped by get_kingdom_ref_config() to the "plants" and "fungi" branches
    # ONLY -- bacteria/archaea/animals/eukaryota/viruses keep reading
    # barcode_per_locus_cap directly and are unaffected regardless of this field.
    # Added 2026-09-16 after real-data analysis (WEurope Phase14 top-FP-contributor
    # investigation, Calluna vulgaris -- see project memory for the full
    # real-accession-pool writeup) found the flat barcode_cap total silently drops
    # rbcL in favor of a redundant 3rd/4th/5th matK deposition for plant taxa whose
    # real NT pool is mostly short, multi-locus marker sequences rather than
    # organelle-genome-scale assemblies. barcode_per_locus_cap itself was already
    # built (2026-09-06) and already threads unconditionally through every kingdom
    # branch for kraken-screening's benefit, so exposing it here needed no new
    # selection logic -- only an opt-in way to give a real classification-DB build
    # a nonzero value for plants/fungi specifically, without touching bacteria/
    # animals/eukaryota/viruses' existing (unvalidated-for-this-purpose) behavior.
    barcode_per_locus_cap_override: Optional[int] = None
    # RefKing locus fix (opt-in, OFF by default in 1.1.x so the frozen v1.1.0
    # benchmark behaviour is byte-identical when unset; CLI: --refking-locus-fix,
    # --refking-locus-cap).  When True (and barcode_cap > 0), select_accessions_by_tier()
    #   (1) recognises plastid spacer/gene marker loci the v1.1.0 Tier-4 keyword set
    #       misses (psbA-trnH and its aliases, trnS-trnG, rpl32-trnL, atpF-atpH,
    #       trnS-psbZ, ycf6-psbM, ndhF, rps16, rpl16, rpoB, rpoC1/C2, ycf1, accD --
    #       see PLASTID_LOCUS_PATTERNS) and promotes them from Tier 5/7 (gbl/gbs, which
    #       plants/animals cap at 0, i.e. hard exclusion) to Tier 4 "barcode";
    #   (2) counts each such locus against its own per-taxid budget of
    #       refking_locus_cap records instead of the flat barcode_cap, with a
    #       deterministic tie-break (accession) so reselection is reproducible;
    #   (3) feeds a per-locus completeness report (LocusCompletenessReport).
    # Motivation (FP R&D 2026-12-01, W101/W107): Allocasuarina psbA-trnH spacers
    # (e.g. ON594415.1) were silently excluded, leaving ~5,875 locus-lost reads
    # (Allocasuarina alone 4,696) that fell to the Casuarina false positive.
    refking_locus_fix: bool = False
    refking_locus_cap: int = 2  # == REFKING_LOCUS_CAP_DEFAULT (defined below the class)


# Default per-taxid, per-locus record cap used by the RefKing locus fix.  The R&D notes
# (W107 ranked fix 2/3, W180 plan step 2) recommend 1-2: 1 already spreads selection
# across loci, 2 keeps one redundant deposition per locus as protection against a
# single odd/chimeric record while bounding DB growth (psbA-trnH alone is ~176k NT plant
# records, only 32 currently recognised).  2 is the shipped default.
REFKING_LOCUS_CAP_DEFAULT: int = 2


_REF_MODES: Dict[str, "RefModeConfig"] = {
    "organelles-only": RefModeConfig(
        name="organelles-only",
        organelle_cap=3,
        nuclear_chrom_cap=0,
        refseq_transcript_cap=0,
        barcode_cap=0,
        genbank_long_cap=0,
        predicted_cap=0,
    ),
    "organelles-markers": RefModeConfig(
        name="organelles-markers",
        organelle_cap=3,
        nuclear_chrom_cap=0,
        refseq_transcript_cap=0,
        barcode_cap=10,
        genbank_long_cap=5,
        predicted_cap=0,
    ),
    "full": RefModeConfig(
        name="full",
        organelle_cap=3,
        nuclear_chrom_cap=5,
        refseq_transcript_cap=10,
        barcode_cap=10,
        genbank_long_cap=10,
        predicted_cap=5,
    ),
    # For building the KrakenUniq SCREENING database (fillet build-kraken-db),
    # not the LAST reference DB. KrakenUniq here only narrows candidate species
    # for RefKing to expand from afterward -- it never needs to resolve to
    # strain/subspecies, so losing that resolution costs nothing. This preset
    # is deliberately restrictive as the FALLBACK base for taxa whose kingdom
    # can't be resolved (get_kingdom_ref_config() returns unknown-kingdom taxa
    # this config UNCHANGED, builddb.py's get_kingdom_ref_config() docstring) --
    # for every taxon whose kingdom IS resolved (the overwhelming majority),
    # the already-shipped per-kingdom branches in get_kingdom_ref_config()
    # already exclude predicted sequences and eukaryote nuclear genomes
    # (animals/plants/fungi/eukaryota all hard-set nuclear_chrom_cap=0,
    # predicted_cap=0 -- validated production defaults, not new logic), while
    # keeping bacteria/archaea/viruses' small nuclear genomes (their primary
    # identifying sequence, unlike eukaryotes). Real kingdom x tier bp
    # breakdown CONFIRMED this is worth doing (2026-09-03,
    # nt_kingdom_tier_breakdown.py, full 141.6M-row NT accession index):
    # eukaryote nuclear genomes (T2, animals+plants+fungi+other-euk) alone
    # are 76.15% of NT's total bp (animals 59.49%, plants 15.50%); predicted
    # sequences (T6) add another 5.79%. Excluding both drops the KrakenUniq
    # screening input to ~18.05% of NT's current 4.19 Tbp -- a ~5.5x
    # reduction before krakenuniq-build's own --max-db-size shrink is even
    # applied on top.
    "kraken-screening": RefModeConfig(
        name="kraken-screening",
        organelle_cap=3,
        nuclear_chrom_cap=2,      # modest, unknown-kingdom fallback only
        refseq_transcript_cap=5,
        barcode_cap=10,
        genbank_long_cap=5,
        predicted_cap=0,
        nuclear_chrom_max_length=15_000_000,  # same ceiling as bacteria/archaea
        # See RefModeConfig.barcode_per_locus_cap's own docstring for the real-data
        # justification -- Pareto improvement over the flat cap, not a trade-off.
        barcode_per_locus_cap=1,
        # See RefModeConfig.bacteria_nuclear_chrom_cap_override's own docstring --
        # bacteria are ~85% of the library's total bp from only ~14% of its
        # sequence count; screening doesn't need multiple representative genomes
        # per taxon (RefKing resolves strain-level identity downstream).
        bacteria_nuclear_chrom_cap_override=1,
    ),
    # Deconvolution mini-DBs: organelle-first, barcode-heavy, no predicted noise.
    # organelle_cap is the fetch pool; organelle_diversity_n is the keep target after
    # greedy diversity selection — spreads across haplotypes rather than taking the
    # first N by RefSeq priority.
    # genbank_long_max_length=5 Mb: same defense-in-depth rationale as the
    # per-kingdom configs below -- Tier 5 "gbl" is the fallback bucket for
    # anything an accession-prefix check doesn't recognize, and has no length
    # ceiling of its own otherwise. Mini-DBs' nuclear_chrom_cap here is small
    # but intentionally NONZERO (unlike the per-kingdom animal/plant configs,
    # which hard-exclude nuclear chromosomes entirely) -- this ceiling
    # doesn't change that intent, it only stops a chromosome-scale sequence
    # from occupying the WRONG (uncapped-by-design) tier if some accession
    # convention slips past the Tier-2 prefix allowlist.
    "mini-db": RefModeConfig(
        name="mini-db",
        organelle_cap=20,           # fetch pool (was 5)
        organelle_diversity_n=8,    # keep 8 diverse haplotypes per taxon
        nuclear_chrom_cap=1,
        refseq_transcript_cap=2,
        barcode_cap=8,
        genbank_long_cap=3,
        predicted_cap=0,
        genbank_long_max_length=5_000_000,
    ),
    # Prokaryote / virus mini-DB: no organelles; complete genomes + barcodes (16S/ITS).
    # nuclear_chrom_max_length=15 Mb mirrors kingdom-bacteria's own ceiling
    # (accepts complete bac/arch genomes up to ~10 Mb with safety margin).
    "mini-db-prok": RefModeConfig(
        name="mini-db-prok",
        organelle_cap=0,
        nuclear_chrom_cap=3,
        refseq_transcript_cap=2,
        barcode_cap=10,
        genbank_long_cap=5,
        predicted_cap=0,
        nuclear_chrom_max_length=15_000_000,
    ),
    # Mixed-domain mini-DB: moderate organelle + balanced tiers for ambiguous clades.
    "mini-db-mixed": RefModeConfig(
        name="mini-db-mixed",
        organelle_cap=10,           # fetch pool (was 2)
        organelle_diversity_n=5,    # keep 5 diverse haplotypes per taxon
        nuclear_chrom_cap=2,
        refseq_transcript_cap=2,
        barcode_cap=8,
        genbank_long_cap=4,
        predicted_cap=0,
        genbank_long_max_length=5_000_000,
    ),
    # Sediment aDNA mini-DB for eukaryotes (mammals, birds, fish, etc.).
    # For short reads (30–80 bp), nuclear chromosomes are too conserved to discriminate
    # species; mitochondrial genomes and barcode markers provide the best signal.
    # organelle_cap=50 is the fetch pool; organelle_diversity_n=15 selects 15 maximally
    # diverse haplotypes per taxon — critical for high-mt-diversity species like Canis lupus
    # or Bison bison where the first 15 NT hits may all share the same haplogroup.
    "mini-db-euk-sedadna": RefModeConfig(
        name="mini-db-euk-sedadna",
        organelle_cap=50,           # fetch pool (was 15) — room for haplogroup diversity
        organelle_diversity_n=15,   # keep 15 diverse haplotypes per taxon
        nuclear_chrom_cap=0,
        refseq_transcript_cap=0,
        barcode_cap=15,
        genbank_long_cap=5,
        predicted_cap=0,
        organelle_max_length=30_000,  # cap individual mt genomes at 30 kb (animal mt ≤20 kb)
        # nuclear_chrom_cap=0 hard-excludes nuclear chromosomes here, same
        # intent as the per-kingdom animal/plant configs -- this Tier-5
        # ceiling is the same defense-in-depth against that intent being
        # defeated via the uncapped "gbl" fallback tier.
        genbank_long_max_length=5_000_000,
    ),
    # Mixed metagenomics: organelles + complete prokaryote genomes + barcode markers.
    # nuclear_chrom_max_length=15 Mb admits complete bacterial/archaeal genomes (≤10 Mb)
    # while excluding large eukaryote chromosomes (≥20 Mb), keeping DB size tractable
    # in bac+euk scenarios where KU expands to hundreds of thousands of eukaryote taxids.
    # Eukaryotes in the simulation use mitochondrial/chloroplast genomes (Tier 1), so
    # they are already captured by organelle_cap without needing nuclear sequences.
    "organelles-prokaryotes": RefModeConfig(
        name="organelles-prokaryotes",
        organelle_cap=3,
        nuclear_chrom_cap=1,
        refseq_transcript_cap=0,
        barcode_cap=10,
        genbank_long_cap=5,
        predicted_cap=0,
        nuclear_chrom_max_length=15_000_000,
    ),
    # Identical to "organelles-prokaryotes" for every kingdom except plants: the
    # "plants" branch of get_kingdom_ref_config() reads this preset's
    # include_plant_mito=False and drops plant mitochondrial references
    # (organelle_cap 2->0) while leaving plant chloroplast/plastid selection
    # (plastid_cap=3) untouched. Every other kingdom (animals, fungi,
    # bacteria, etc.) is unaffected -- include_plant_mito only has an effect
    # inside that one branch.
    #
    # NOT RECOMMENDED (validated 2026-09-17, Phase 15 vs Phase 15.5 A/B test,
    # see project_pending_decisions.md item 25 / V0.9-Phase15.5-PlantMitoTest/
    # phase15_vs_15.5_comparison.md): excluding plant mitochondrial references
    # measurably INCREASES false positives -- by 22.6% in aggregate, 99.6% of
    # that increase concentrated in plant taxa -- even in samples with NO true
    # plant mitochondrial reads at all (confirmed: the test sample's plant
    # ground truth was 100% chloroplast/plastid). Mechanism (confirmed with
    # direct read-level evidence, not just inference): plant mitochondrial
    # genomes routinely carry "promiscuous DNA" -- chloroplast-derived sequence
    # horizontally/intracellularly transferred into the mitochondrial genome.
    # A genuinely chloroplast-origin read can therefore also hit a plant
    # mitochondrial reference from a related species; that competing hit is
    # what pulls Fillet's LCA up to a safe, vague-but-correct rank (e.g. family/
    # order level) instead of committing to one specific (and often wrong)
    # species. Remove the mito references and that dampening disappears, so the
    # same reads resolve confidently and incorrectly. This is why
    # include_plant_mito defaults to True everywhere (see RefModeConfig above)
    # and why this preset exists only as an explicit opt-in, never a default --
    # do not flip that default without new, contradicting validation data.
    "organelles-prokaryotes-no-plant-mito": RefModeConfig(
        name="organelles-prokaryotes-no-plant-mito",
        organelle_cap=3,
        nuclear_chrom_cap=1,
        refseq_transcript_cap=0,
        barcode_cap=10,
        genbank_long_cap=5,
        predicted_cap=0,
        nuclear_chrom_max_length=15_000_000,
        include_plant_mito=False,
    ),
    # Identical to "organelles-prokaryotes" for every kingdom except plants and fungi: see
    # RefModeConfig.test_plant_fungi_organelle_diversity's own comment. Validation-only
    # preset (WEurope Calluna investigation, 2026-08-31) -- not the shipped default.
    "organelles-prokaryotes-plant-fungi-diversity-test": RefModeConfig(
        name="organelles-prokaryotes-plant-fungi-diversity-test",
        organelle_cap=3,
        nuclear_chrom_cap=1,
        refseq_transcript_cap=0,
        barcode_cap=10,
        genbank_long_cap=5,
        predicted_cap=0,
        nuclear_chrom_max_length=15_000_000,
        test_plant_fungi_organelle_diversity=True,
    ),
}

# ---------------------------------------------------------------------------
# Mini-DB sensitivity presets
# ---------------------------------------------------------------------------

@dataclass
class MiniDbSensitivity:
    """Parameters for one mini-DB sensitivity level.

    organelle_pool  — how many mt/plastid genomes to fetch per taxon from NT
    organelle_keep  — how many to keep after greedy diversity selection
    barcode_pool    — how many barcode sequences to fetch per taxon
    scope_rank      — how far to expand observed taxa:
                      "genus"  → all species in every observed genus
                      "family" → all species in every observed family
                      "clade"  → full clade expansion (original behaviour)
    """
    name: str
    label: str
    organelle_pool: int
    organelle_keep: int
    barcode_pool: int
    scope_rank: str     # "genus" | "family" | "clade"
    description: str
    est_time: str       # human-readable build-time estimate per clade


MINI_DB_SENSITIVITY: Dict[str, MiniDbSensitivity] = {
    "fast": MiniDbSensitivity(
        name="fast",
        label="Fast",
        organelle_pool=20,
        organelle_keep=5,
        barcode_pool=15,
        scope_rank="genus",
        description="Observed genera only; 5 diverse mt genomes/taxon. Catches major haplogroup splits.",
        est_time="~1–3 min/clade",
    ),
    "balanced": MiniDbSensitivity(
        name="balanced",
        label="Balanced (recommended)",
        organelle_pool=50,
        organelle_keep=15,
        barcode_pool=30,
        scope_rank="family",
        description="Observed families; 15 diverse mt genomes/taxon. Covers sister species and common haplogroups.",
        est_time="~5–15 min/clade",
    ),
    "thorough": MiniDbSensitivity(
        name="thorough",
        label="Thorough",
        organelle_pool=200,
        organelle_keep=30,
        barcode_pool=100,
        scope_rank="family",
        description="Observed families; 30 diverse mt genomes/taxon. Near-complete haplogroup coverage for well-sampled species.",
        est_time="~15–45 min/clade",
    ),
    "exhaustive": MiniDbSensitivity(
        name="exhaustive",
        label="Exhaustive",
        organelle_pool=500,
        organelle_keep=50,
        barcode_pool=500,
        scope_rank="clade",
        description="Full clade expansion; 50 diverse mt genomes/taxon. Maximum sensitivity; DB size capped by --max-clade-db-mb.",
        est_time="~30–120 min/clade",
    ),
}

_DEFAULT_SENSITIVITY = "balanced"


def apply_sensitivity_to_config(config: RefModeConfig, preset: MiniDbSensitivity) -> RefModeConfig:
    """Return a copy of *config* with organelle/barcode caps from *preset*.

    GenBank-long sequences (Tier 5 — WGS contigs, large partial assemblies) are
    zeroed out because they are not discriminating for short aDNA reads and can
    make mini-DB extraction extremely slow and large.
    """
    return _dc_replace(
        config,
        organelle_cap=preset.organelle_pool,
        organelle_diversity_n=preset.organelle_keep,
        barcode_cap=preset.barcode_pool,
        genbank_long_cap=0,
    )


# ---------------------------------------------------------------------------
# Tier classification keyword sets
# ---------------------------------------------------------------------------

_ORGANELLE_KW: frozenset = frozenset([
    "mitochondrion", "mitochondrial", "mitochondrion,", "mitochondria",
    "chloroplast", "chloroplast,", "plastid", "plastome",
    "complete mitochondrial", "complete chloroplast",
])
_NUCLEAR_COMPLETE_KW: frozenset = frozenset([
    "chromosome", "complete genome", "complete sequence", "genomic dna",
])
# Narrower subset used ONLY for the non-NC_ organelle (Tier 1) completeness
# check below -- "chromosome" and "genomic dna" are too generic there:
# "chromosome" appears in NUMT titles describing a NUCLEAR chromosome that
# merely CONTAINS a mitochondrial-genome insertion (e.g. "Homo sapiens
# chromosome 17 sequence containing mitochondrial genome insertion" --
# exactly the chimera this tier's length-ceiling safety net is supposed to
# catch, not admit), and "genomic dna" appears routinely in explicitly
# PARTIAL organelle fragment titles (e.g. "mitochondrial genomic DNA
# containing partial 12S rRNA gene").
#
# "complete genome" alone is safe as a bare substring -- confirmed against real
# NT data (2026-07-27 snapshot): of 229,192 organelle-keyword + "complete
# genome" records, only 3 (0.001%) contain a gene/clone-level marker, and even
# those 3 are genuine ~16-18 kb complete mitogenomes sequenced from a named
# clone/construct (AB361004.1/AP013030.1/AP013031.1), not sub-gene fragments.
#
# "complete sequence" is NOT safe as a bare substring -- it also matches a
# single GENE's "complete sequence", not the whole organelle's. Confirmed
# against the same snapshot: of 527,210 organelle-keyword + "complete
# sequence" (but not "complete genome") records, only 10,257 (~2%) are
# genuinely whole-molecule titles -- the other ~517,000 are single-gene
# records like "Oryza sativa ... mitochondrial gene for tRNA-Cys, complete
# sequence, clone: pMTVSCT1" (2,177 bp) or "Heuchera sanguinea ... 5S
# ribosomal RNA (rrn5) gene, complete sequence; chloroplast" (121 bp) -- both
# would otherwise be wrongly promoted to Tier 1 "mito"/"plastid", the same
# top tier as a true complete genome. A gene/clone-level keyword blocklist
# (the initial approach tried) does not generalise -- the "5S ribosomal RNA
# gene, complete sequence; chloroplast" pattern has no "gene for"/"clone"/
# " cds," marker at all. The reliable signal instead is STRUCTURAL: a
# genuine whole-organelle title always has the organelle keyword directly
# adjacent to "complete sequence" ("mitochondrion, complete sequence",
# "mitochondrial DNA, complete sequence", "chloroplast, complete sequence",
# etc.) -- confirmed on the same snapshot: this narrower adjacency check
# matches 10,257 records, median length 28,092 bp (real complete-mitogenome
# scale; e.g. D38113.1 "Pan troglodytes mitochondrial DNA, complete
# sequence", 16,554 bp), essentially disjoint from the single-gene
# population above. See _organelle_whole_complete_sequence() below.
_ORGANELLE_WHOLE_COMPLETE_SEQ_RE = re.compile(
    r"(mitochondrion|mitochondrial\s+dna|mitochondrial\s+genome|"
    r"chloroplast(?:\s+genome)?|plastid|plastome),?\s*complete\s+sequence"
)


def _organelle_whole_complete_sequence(title_lower: str) -> bool:
    """True if *title_lower* says the ORGANELLE itself (not one gene within
    it) has a complete sequence -- see _ORGANELLE_WHOLE_COMPLETE_SEQ_RE's
    comment above for the empirical basis. Does not check "complete genome"
    (that remains a safe bare substring, checked separately by callers)."""
    return bool(_ORGANELLE_WHOLE_COMPLETE_SEQ_RE.search(title_lower))

# GenBank submitters routinely title a genuinely near-complete organelle
# genome "partial genome" (e.g. one ambiguous base or an unresolved
# control-region repeat count is enough to trigger this convention), so the
# exact-keyword Tier 1 check above alone misses a large, genuinely
# near-complete population -- e.g. genomes in the 16,130-16,347 bp range for
# a typical ~16.5 kb vertebrate mitochondrion. Without a length-based
# near-complete promotion path, these records fall to Tier 5 "gbl", a tier
# completely closed for animals/plants (genbank_long_cap=0, see
# get_kingdom_ref_config()) with no other channel to enter the database at
# all -- silently starving reference selection for taxa whose only NT
# mitogenomes happen to be titled this way.
#
# This mistitling is not rare: a large fraction of "mitochondrion, partial
# genome"-titled records database-wide are actually >=14,000 bp (genuinely
# near-complete), and the same pattern holds for "chloroplast, partial
# genome"-style plant records. Calibrated against records ALREADY correctly
# classified Tier 1 via the exact "complete genome" keyword: median length
# 16,568 bp (mitochondrial), 155,512 bp (plastid) -- these are the "typical
# complete length" references the thresholds below are a fraction of, not
# guessed numbers.
_MITO_TYPICAL_COMPLETE_LENGTH = 16_568
_PLASTID_TYPICAL_COMPLETE_LENGTH = 155_512
# How much of a genome counts as "near-complete enough to use" -- 80% lines
# up independently with the calibration data above (only a small fraction of
# genuine "complete genome"-titled mitochondrial records fall below
# 14,000 bp, and 0.80 * 16,568 = 13,254, just below that natural floor).
_ORGANELLE_PARTIAL_COMPLETENESS_FRACTION = 0.80
_MITO_NEAR_COMPLETE_MIN_LENGTH = int(_MITO_TYPICAL_COMPLETE_LENGTH * _ORGANELLE_PARTIAL_COMPLETENESS_FRACTION)
_PLASTID_NEAR_COMPLETE_MIN_LENGTH = int(_PLASTID_TYPICAL_COMPLETE_LENGTH * _ORGANELLE_PARTIAL_COMPLETENESS_FRACTION)
# _MITO_TYPICAL_COMPLETE_LENGTH above is calibrated database-wide and is
# overwhelmingly dominated by ANIMAL mitochondrial genome submissions (real
# plant "mitochondrion, complete genome"-titled records are <2% of the global
# calibration sample) -- real plant mitogenomes run 10-100x larger (200 kb -
# 2 Mb) than the ~16.5 kb typical animal mitochondrion, so applying the
# animal-derived floor to plants accepts fragments representing well under
# 10% of a real plant mitogenome as "near-complete". Calibrated separately
# against real NT data (2026-07-27 snapshot): median length of 2,563 records
# with a Viridiplantae taxid, a "mitochondrion"/"mitochondrial" keyword, and
# an exact "complete genome" title match that is NOT itself a single-gene/
# clone-level submission (titles like "...mitochondrial gene for tRNA-Cys,
# complete sequence, clone: pMTVSCT1" contain the substring "complete
# sequence" but describe one gene, not the genome -- excluded from this
# calibration sample via a "gene for"/"clone"/" cds," title check; genuinely
# tiny genome-level records DO remain in the sample, e.g. individual
# molecules of real multipartite plant mitogenomes like Begonia
# fimbristipula's, which is why the median rather than a naive min/max is
# used). Result: 363,091 bp -- consistent with commonly-cited land-plant
# mitogenome sizes (Arabidopsis thaliana ~367 kb, Beta vulgaris ~368 kb, Oryza
# sativa ~490 kb). Applied via RefModeConfig.mito_partial_min_length (see
# get_kingdom_ref_config()'s "plants" branch and select_accessions_by_tier()),
# NOT inside classify_sequence_tier() itself -- classify_sequence_tier() has
# no kingdom context at the point it runs (see load_nt_accession_index()/
# _metadata_pass(), which classify many taxa's records in one batch before
# any taxon's kingdom is resolved), while select_accessions_by_tier() already
# receives a kingdom-resolved RefModeConfig per taxon, making it the natural
# place for a kingdom-specific override.
_PLANT_MITO_TYPICAL_COMPLETE_LENGTH = 363_091
_PLANT_MITO_NEAR_COMPLETE_MIN_LENGTH = int(_PLANT_MITO_TYPICAL_COMPLETE_LENGTH * _ORGANELLE_PARTIAL_COMPLETENESS_FRACTION)
# Excludes real NUMT/chimera titles (e.g. "Homo sapiens chromosome 17 sequence
# containing mitochondrial genome insertion", AF227907.1, 14,722 bp -- long enough to
# clear the length floor above, so keyword exclusion is the only thing stopping it)
# from the new near-complete promotion path below. Deliberately narrower than
# _NUCLEAR_COMPLETE_KW's "chromosome": among real near-complete "partial genome"
# mitochondrial records, "chromosome" alone is NOT a safe exclusion keyword here --
# one real near-complete record (MH410146.1, "Vincetoxicum auriculatum chromosome 1
# mitochondrion, partial genome") is a legitimate multipartite PLANT mitogenome
# piece, not a chimera -- plant mitochondrial genomes routinely consist of multiple
# "chromosomes"/molecules by real biology, and excluding on "chromosome" would
# wrongly lose it. None of the real near-complete candidates contain
# "insertion"/"numt", confirming this narrower set is both sufficient (still
# excludes the real NUMT regression case) and non-lossy.
_NUMT_CHIMERA_EXCLUDE_KW: frozenset = frozenset(["insertion", "numt"])
# Subtypes for a near-complete-but-not-literally-"complete"-titled organelle genome
# -- same Tier 1 as "mito"/"plastid" (see classify_sequence_tier()), sharing their
# cap budget, but sorted to lose to a true "complete"/RefSeq entry when both exist
# for the same taxon (see select_accessions_by_tier()'s sort key).
_PARTIAL_ORGANELLE_SUBTYPES: frozenset = frozenset(["mito_partial", "plastid_partial"])

_SCAFFOLD_EXCLUDE_KW: frozenset = frozenset([
    "unplaced genomic scaffold", "unlocalized scaffold",
    "whole genome shotgun sequence", "wgs contig", "genomic scaffold",
    "unverified",
])
_BARCODE_KW: frozenset = frozenset([
    "cytochrome oxidase subunit 1", "cytochrome c oxidase subunit i",
    "cytochrome c oxidase subunit 1",
    "16s rrna", "16s ribosomal", "16s rdna", "16s rna",
    "18s rrna", "18s ribosomal", "18s rdna",
    "28s rrna", "28s ribosomal",
    "rbcl", "rbc-l", "ribulose", "matk", "maturase k",
    "internal transcribed spacer", " its1 ", " its2 ", " its ",
    "cytb ",
    "12s rrna", "12s ribosomal", "12s rdna",
    "nd2 ", "nadh dehydrogenase subunit 2",
    "trnl ", "trna-leu", "trna leu",
    "d-loop", "control region",
])

# Supplementary word-boundary regexes for barcode markers whose common
# real-world title phrasing this literal, manually-space-padded frozenset
# above misses entirely, or whose bare-substring form (formerly in
# _BARCODE_KW) matched unrelated gene names/symbols:
#   - COI: "cytochrome oxidase subunit I" (no "c", roman numeral) -- standard
#     BOLD/GenBank insect-barcode phrasing -- isn't covered by _BARCODE_KW's
#     "...subunit 1" (arabic, no c) or "...c oxidase subunit i" (with c,
#     roman) entries. Also replaces the former bare "co1"/"cox1"/"coi "
#     _BARCODE_KW entries entirely -- those matched as plain substrings
#     inside unrelated gene SYMBOLS (e.g. "co1" inside "Fyco1", inside
#     "...N-acetyltransferase 1 (Esco1)").
#   - ITS: hyphenated/compact deposit-style titles like
#     "ITS1-5.8S-ITS2 region" have no space on one or both sides of "its1"/
#     "its2", so _BARCODE_KW's " its1 "/" its2 " (both sides space-padded)
#     never match.
#   - cytb/cytochrome b: replaces the former bare "cytochrome b" _BARCODE_KW
#     entry, which matched unrelated nuclear paralogs by substring alone --
#     "cytochrome b5", "cytochrome b561", "cytochrome b-c1 complex subunit N"
#     (all real RefSeq gene names in well-annotated animal genomes). Word-
#     boundary anchoring alone handles the digit-suffixed cases (b5/b561 have
#     no boundary between "b" and the digit); the explicit `(?!-)` handles
#     "b-c1". A same-clause negative lookahead excludes " reductase"/
#     " oxidoreductase"/" synthase"/" dehydrogenase"/" complex" specifically,
#     since these are real, distinct nuclear enzyme names sharing the same
#     "cytochrome b" prefix as the real mitochondrial MT-CYB barcode gene --
#     word-boundary anchoring cannot distinguish them (both are followed by
#     whitespace then an ordinary word). The complementary, more robust fix
#     for this exact class of false match is excluding XM_/XR_-prefixed
#     accessions from Tier 4 entirely (see classify_sequence_tier()) -- these
#     paralog names come from predicted transcripts, never real barcode
#     vouchers, so that exclusion catches any future unseen paralog name this
#     keyword-level lookahead list doesn't anticipate.
# These exact patterns already exist and are proven correct elsewhere in this
# file (_BARCODE_PATTERNS, used by _classify_barcode_locus() for barcode-
# weight downweighting) -- reused here rather than hand-rolled.
_TIER_BARCODE_COI_RE = re.compile(
    r'\bCOI\b|\bCO1\b|\bcox\s*[I1]\b|cytochrome\s+c?\s*oxidase\s+subunit\s+[I1]\b',
    re.IGNORECASE,
)
_TIER_BARCODE_ITS_RE = re.compile(r'\bITS[12]?\b', re.IGNORECASE)
_TIER_BARCODE_CYTB_RE = re.compile(
    r'\bcytochrome\s+b\b(?!-)(?!\s*(?:reductase|oxidoreductase|synthase|dehydrogenase|complex))',
    re.IGNORECASE,
)

_NC_PREFIX = re.compile(r'^NC_\d', re.IGNORECASE)
_XMR_PREFIX = re.compile(r'^X[MR]_', re.IGNORECASE)
_NMR_PREFIX = re.compile(r'^N[MR]_', re.IGNORECASE)
_NZCP_PREFIX = re.compile(r'^NZ_CP', re.IGNORECASE)
_AC_PREFIX = re.compile(r'^AC_\d', re.IGNORECASE)
# RefSeqGene: NCBI's curated single-gene-locus reference sequences (gene +
# flanking region). These are literal excerpts of a nuclear chromosome --
# exactly the content nuclear_chrom_cap=0 (animals/plants/fungi/protists) is
# meant to hard-exclude -- but the prefix isn't "chromosome-scale", so without
# this explicit check it falls through every other Tier-2 check to Tier 5
# "gbl" instead, which has no content/gene-identity discriminant at all.
# Multi-Mb immune-locus RefSeqGene entries (Igh/Igκ/TRA-TRD clusters, which
# span many V/D/J segments) are the most consequential case, e.g.
# NG_005838.1 ("Mus musculus immunoglobulin heavy chain complex (Igh) on
# chromosome 12", 2.76 Mb) and NG_011881.2 (human RBFOX1 RefSeqGene, 2.48 Mb)
# -- both would otherwise sit in an animal reference DB despite
# nuclear_chrom_cap=0.
_NG_PREFIX = re.compile(r'^NG_\d', re.IGNORECASE)
# Plain (non-RefSeq) GenBank complete-genome accession prefixes: "CP" (current
# convention for complete, non-eukaryotic genomes/chromosomes/plasmids) and
# "AE" (older, pre-"CP" complete-genome convention). Not every complete
# bacterial/archaeal genome submission ever gets a RefSeq NZ_ mirror --
# nuclear_chrom_cap (Tier 2) is documented as covering "complete bac/arch
# genomes" generally, not RefSeq-mirrored ones specifically.
_CP_AE_PREFIX = re.compile(r'^(?:CP|AE)\d', re.IGNORECASE)
# Modern ENA/EBI/DDBJ chromosome-assembly accession prefixes (e.g. Darwin
# Tree of Life-style submissions: "OY726459.1 ... genome assembly,
# chromosome: 1"). These titles say "chromosome" just as explicitly as an
# NC_/AC_ RefSeq entry, but without recognizing the prefix here the sequence
# falls through to Tier 5 "gbl" -- which has NO length ceiling -- letting
# full nuclear chromosomes leak into animal/plant kingdom builds whose whole
# design intent is to hard-exclude nuclear chromosomes entirely
# (nuclear_chrom_cap=0 for those kingdoms), e.g. real Panthera onca (jaguar)
# nuclear chromosomes OZ236011.1/OZ236012.1 sitting in what should be an
# organelle-only animal reference. Still gated by the same
# _NUCLEAR_COMPLETE_KW keyword check as every other Tier-2 prefix, so a
# same-prefix accession without an explicit chromosome/complete-genome title
# is unaffected.
_ENA_CHROM_PREFIX = re.compile(r'^(?:OY|OZ|OX|OW|LR|AP|OU|HG|LS|OV|LT)\d', re.IGNORECASE)


def classify_sequence_tier(accession: str, length: int, title: str) -> Tuple[int, str]:
    """Classify an NT sequence into a priority tier for reference DB selection.

    Returns *(tier, subtype)* where **tier 1 = highest priority**:

    ======  =======  ==========================================================
    Tier    Subtype  Description
    ======  =======  ==========================================================
    1       mito     Mitochondrial / organelle genome (NC_* + organelle keyword)
    1       plastid  Chloroplast / plastid genome
    1       mito_partial     Near-complete (>=80% of typical length) mitochondrial
                              genome titled "partial genome" -- see
                              _MITO_NEAR_COMPLETE_MIN_LENGTH. Shares Tier 1/organelle_cap
                              with "mito" but sorts after it (select_accessions_by_tier).
    1       plastid_partial  Same, for chloroplast/plastid genomes.
    2       nuclear  RefSeq complete chromosome or complete bacterial genome
    3       mrna     RefSeq curated transcript (NM_*/NR_*)
    4       barcode  Barcoding marker gene (COI, ITS, 16S, rbcL, matK, …)
    5       gbl      Long GenBank sequence (≥1000 bp, not predicted/scaffold)
    6       pred     Predicted transcript/RNA (XM_*/XR_*)
    7       gbs      Short GenBank sequence (300–999 bp)
    8       skip     Scaffold / unplaced contig / UNVERIFIED — excluded
    ======  =======  ==========================================================

    Sequences classified as tier 8 (``skip``) should never be written to the
    reference DB regardless of cap headroom.
    """
    acc = accession.strip()
    tl = title.lower()

    # Scaffold / low-quality exclusion — always skip regardless of prefix
    if any(kw in tl for kw in _SCAFFOLD_EXCLUDE_KW):
        return (8, "skip")

    # Tier 1: Organelle genomes. NC_* accessions with an organelle keyword
    # qualify unconditionally (RefSeq's own curation is the quality signal).
    # A non-RefSeq accession ALSO qualifies if the title explicitly says the
    # ORGANELLE ITSELF (not one gene within it) has a complete genome/
    # sequence -- "complete genome" as a bare substring (safe on its own,
    # see its check above) or the structural adjacency check in
    # _organelle_whole_complete_sequence() for "complete sequence" (bare
    # substring is NOT safe there -- see that function's comment). Neither
    # uses the broader _NUCLEAR_COMPLETE_KW -- see that set's own comment for
    # why "chromosome"/"genomic dna" are unsafe here -- real DDBJ/GenBank-only
    # mitogenome accessions with no RefSeq NC_ mirror (common for non-model
    # taxa, e.g. AP009156.1/AB038556.1 titled "...mitochondrial DNA, complete
    # genome") must qualify here despite lacking the NC_ prefix -- without
    # this, such sequences would fall to tier 5 "gbl" purely for lacking that
    # prefix, both competing for the wrong cap AND bypassing
    # organelle_max_length/plastid_max_length's NUMT/chimera safety ceiling
    # entirely (gbl has no length ceiling). The narrow checks here (rather
    # than the broader _NUCLEAR_COMPLETE_KW) matter because: "chromosome"+
    # "mitochondrial" together would wrongly promote real NUMTs (e.g. "Homo
    # sapiens chromosome 17 sequence containing mitochondrial genome
    # insertion") and "genomic dna"+"mitochondrial" would wrongly promote
    # explicitly partial fragments (e.g. "mitochondrial genomic DNA
    # containing partial 12S rRNA gene").
    if any(kw in tl for kw in _ORGANELLE_KW) and (
        _NC_PREFIX.match(acc)
        or "complete genome" in tl
        or _organelle_whole_complete_sequence(tl)
    ):
        subtype = "plastid" if ("chloroplast" in tl or "plastid" in tl or "plastome" in tl) else "mito"
        return (1, subtype)

    # Tier 1 (near-complete): a non-RefSeq organelle
    # sequence that fails the exact "complete genome"/"complete sequence" check
    # above -- often because the submitter titled it "partial genome" even
    # though it's functionally a complete/near-complete genome (a common,
    # benign GenBank convention; NOT the same as a genuinely short/fragmentary
    # sequence) -- still qualifies if it's long enough to be real organelle-
    # genome-scale AND its title doesn't describe a NUMT/chimera (see
    # _NUMT_CHIMERA_EXCLUDE_KW's own comment for why "chromosome" alone isn't
    # a safe exclusion signal here -- multipartite plant mitogenomes routinely
    # use it legitimately). Deliberately checked only after the exact-keyword
    # path above fails, so a real "complete genome" entry is never displaced
    # from the plain "mito"/"plastid" subtype it already correctly gets.
    if any(kw in tl for kw in _ORGANELLE_KW) and not any(kw in tl for kw in _NUMT_CHIMERA_EXCLUDE_KW):
        if "chloroplast" in tl or "plastid" in tl or "plastome" in tl:
            if length >= _PLASTID_NEAR_COMPLETE_MIN_LENGTH:
                return (1, "plastid_partial")
        elif length >= _MITO_NEAR_COMPLETE_MIN_LENGTH:
            return (1, "mito_partial")

    # Tier 2: RefSeq complete chromosomes / complete bacterial+archaeal genomes.
    # NC_*/AC_* chromosomes and NZ_CP* plasmids/chromosomes (RefSeq); plain
    # CP*/AE* accessions also qualify -- a real, common case where a complete
    # bacterial/archaeal genome was submitted to GenBank but never picked up
    # a RefSeq NZ_ mirror. Without this, such genomes fell to tier 5 "gbl"
    # instead of competing for nuclear_chrom_cap's intended per-species
    # redundancy control (documented as covering "complete bac/arch genomes"
    # generally, not RefSeq-mirrored ones specifically).
    if (
        (_NC_PREFIX.match(acc) or _AC_PREFIX.match(acc) or _NZCP_PREFIX.match(acc)
         or _CP_AE_PREFIX.match(acc) or _ENA_CHROM_PREFIX.match(acc))
        and any(kw in tl for kw in _NUCLEAR_COMPLETE_KW)
    ):
        return (2, "nuclear")

    # Tier 2 (continued): RefSeqGene (NG_*) is unconditionally a nuclear-locus
    # excerpt by NCBI convention -- no keyword match required, unlike the
    # prefixes above. Large-insert genomic clones (BAC/PAC/cosmid, typically
    # 80-200 kb+) are a second, prefix-agnostic case: real barcode/marker
    # sequences never reach this length, so any non-organelle "clone"-titled
    # sequence this long is a nuclear genomic fragment, not a marker -- e.g.
    # AC244798.3 ("Choloepus hoffmanni ... clone CH281-616I20, complete
    # sequence", 124 kb). Without these two checks, both cases fall through
    # to Tier 5 "gbl", which has no content check at all, directly defeating
    # nuclear_chrom_cap=0's intent for animals/plants/fungi/protists.
    if _NG_PREFIX.match(acc):
        return (2, "nuclear")
    if "clone" in tl and length >= 20_000 and not any(kw in tl for kw in _ORGANELLE_KW):
        return (2, "nuclear")

    # Tier 4: Barcoding marker genes (any accession, identified by title keywords).
    # Checked BEFORE Tier 3's NM_/NR_ prefix match: NCBI's RefSeq Targeted Loci
    # Project deposits its curated one-per-organism 16S rRNA (bacteria/archaea)
    # and ITS (fungi) references as NR_* accessions -- exactly what this barcode
    # check exists to catch. With the prefix check first, every RefSeq 16S/ITS
    # entry was silently mis-tiered "mrna" and then fully excluded for any
    # kingdom with refseq_transcript_cap=0 (bacteria/archaea/animals/plants/
    # fungi all set this, since prokaryotes/plants/fungi have no real RefSeq
    # mRNA to include) -- no warning, no dark-taxid flag, just a quietly
    # degraded reference set for the exact marker (16S/ITS) those kingdom
    # configs are built around.
    #
    # Predicted transcripts (XM_/XR_) are excluded here regardless of keyword
    # match: real barcode-marker vouchers are essentially never submitted as
    # RefSeq computational gene predictions, whereas a well-annotated genome's
    # XM_ transcripts routinely contain a barcode gene's name as a SUBSTRING
    # of an unrelated paralog/gene symbol (e.g. "Fyco1", "cytochrome b
    # reductase"). These impostors are typically longer than real barcode
    # vouchers and win select_accessions_by_tier()'s per-subtype length
    # tie-break, displacing real candidates, only to be stripped anyway by
    # curate_extracted_fasta(filter_xr=True) downstream -- wasting the slot
    # entirely instead of yielding a real marker. Excluding XM_/XR_ here (at
    # the source) is more robust than trying to out-pattern-match every
    # possible false-positive gene name/symbol.
    if not _XMR_PREFIX.match(acc) and (
        any(kw in tl for kw in _BARCODE_KW)
        or _TIER_BARCODE_COI_RE.search(title)
        or _TIER_BARCODE_ITS_RE.search(title)
        or _TIER_BARCODE_CYTB_RE.search(title)
    ):
        return (4, "barcode")

    # Tier 3: RefSeq curated transcripts / ncRNA (NM_*, NR_*)
    if _NMR_PREFIX.match(acc):
        return (3, "mrna")

    # Tier 5: Long GenBank sequences (not predicted, not scaffold)
    if not _XMR_PREFIX.match(acc) and length >= 1000:
        return (5, "gbl")

    # Tier 6: Predicted sequences (XM_*, XR_*)
    if _XMR_PREFIX.match(acc):
        return (6, "pred")

    # Tier 7: Short GenBank (300–999 bp)
    if length >= 300:
        return (7, "gbs")

    return (8, "skip")


# ---------------------------------------------------------------------------
# RefKing locus fix (opt-in; RefModeConfig.refking_locus_fix)
# ---------------------------------------------------------------------------
# Plastid spacer / gene marker loci that the v1.1.0 Tier-4 keyword set does not
# recognise (see W101/W107 notes: psbA-trnH alone is ~176k plant NT records of which
# only 32 were recognised as barcodes; the rest fell to Tier 5/7 whose caps are 0 for
# plants and animals, i.e. hard exclusion).  Only consulted when the locus fix is on.

# Gene A and gene B joined by a separator ('-', unicode dashes, '/', '_', ',' or the
# words "to"/"and"), either order, with an optional tRNA anticodon after a tRNA name
# ("trnH(GUG)-psbA", "trnS-GCU-trnG").
_LOCUS_SEP = r'(?:\s*[-\u2010-\u2015/_,]\s*|\s+(?:to|and)\s+)'
_ANTICODON = r'(?:[\s(-]*[ACGTU]{3}\)?)?'


def _spacer_pair_re(a: str, b: str) -> "re.Pattern":
    """Regex for an intergenic spacer between genes *a* and *b*, in either order."""
    def _g(name: str) -> str:
        return rf'{name}{_ANTICODON}' if name.lower().startswith("trn") else name
    return re.compile(
        rf'\b{_g(a)}{_LOCUS_SEP}{b}\b|\b{_g(b)}{_LOCUS_SEP}{a}\b', re.IGNORECASE,
    )


# (locus name, pattern, requires_plastid_context).  First match wins, spacers before
# genes.  Gene-name-only loci require "chloroplast"/"plastid"/"plastome" in the title:
# rps16/rpl16/rpoB/ycf1/accD/ndhF also name bacterial, nuclear or mitochondrial genes
# (bacterial rpoB barcodes, animal RPL16, ...), whereas the hyphenated spacer names
# are plastid-specific and need no context.
PLASTID_LOCUS_PATTERNS: Tuple[Tuple[str, "re.Pattern", bool], ...] = (
    ("psbA-trnH", _spacer_pair_re("psbA", "trnH"), False),
    ("trnS-trnG", _spacer_pair_re("trnS", "trnG"), False),
    ("rpl32-trnL", _spacer_pair_re("rpl32", "trnL"), False),
    ("atpF-atpH", _spacer_pair_re("atpF", "atpH"), False),
    ("trnS-psbZ", _spacer_pair_re("trnS", "psbZ"), False),
    ("ycf6-psbM", _spacer_pair_re("ycf6", "psbM"), False),
    ("ndhF", re.compile(r'\bndhF\b', re.IGNORECASE), True),
    ("rps16", re.compile(r'\brps16\b', re.IGNORECASE), True),
    ("rpl16", re.compile(r'\brpl16\b', re.IGNORECASE), True),
    ("rpoB", re.compile(r'\brpoB\b', re.IGNORECASE), True),
    ("rpoC1", re.compile(r'\brpoC1\b', re.IGNORECASE), True),
    ("rpoC2", re.compile(r'\brpoC2\b', re.IGNORECASE), True),
    ("ycf1", re.compile(r'\bycf1\b', re.IGNORECASE), True),
    ("accD", re.compile(r'\baccD\b', re.IGNORECASE), True),
)
PLASTID_LOCUS_NAMES: Tuple[str, ...] = tuple(name for name, _p, _c in PLASTID_LOCUS_PATTERNS)
_PLASTID_CONTEXT_RE = re.compile(r'chloroplast|plastid|plastome', re.IGNORECASE)
# Subtypes the locus fix may promote to Tier 4 "barcode": long/short GenBank records
# (hard-excluded for plants/animals) and records already recognised as barcodes.
# Organelle genomes, nuclear chromosomes, RefSeq mRNA and predicted XM_/XR_
# transcripts are never touched.
_LOCUS_FIX_PROMOTABLE_SUBTYPES: frozenset = frozenset(["barcode", "gbl", "gbs"])


# Core barcode genes whose presence in a title keeps a record in the ordinary barcode
# budget instead of being relabelled as a locus record (e.g. "accD-rbcL intergenic
# spacer", "accD-psaI ... matK").  rbcL/matK/ITS reuse the existing barcode-gene patterns
# (_BARCODE_PATTERNS, resolved lazily because it is defined later in this module).  COI
# uses a stricter pattern so isolate/clone names such as "CO1.1" or "CO1-3" do not count
# as the COI gene.
_CORE_BARCODE_LOCI: frozenset = frozenset(["rbcL", "matK", "ITS"])
_CORE_COI_RE = re.compile(
    r'\bCOI\b|\bCO1\b(?![.\-]?\d)|\bcox\s*[I1]\b|cytochrome\s+c?\s*oxidase\s+subunit\s+[I1]\b',
    re.IGNORECASE,
)


def _names_core_barcode_gene(title: str) -> bool:
    """True when *title* names a core barcode gene (rbcL, matK, ITS, COI)."""
    if _CORE_COI_RE.search(title):
        return True
    for pat, locus in _BARCODE_PATTERNS:
        if locus in _CORE_BARCODE_LOCI and pat.search(title):
            return True
    return False


def classify_plastid_locus(title: str) -> str:
    """Return the plastid marker locus named in *title* ('' when none).

    Used only by the RefKing locus fix.  Matches spacer aliases in either order
    (``psbA-trnH`` == ``trnH-psbA`` == ``trnH(GUG)-psbA``, unicode dashes, ``/``,
    ``_``); gene-only loci additionally need a chloroplast/plastid context word.
    """
    for name, pat, needs_context in PLASTID_LOCUS_PATTERNS:
        if pat.search(title):
            if needs_context and not _PLASTID_CONTEXT_RE.search(title):
                continue
            return name
    return ""


class LocusCompletenessReport:
    """Accumulates per-locus completeness statistics across taxa (RefKing locus fix).

    For every plastid marker locus in :data:`PLASTID_LOCUS_NAMES` ("loci requested")
    it records, over all taxa evaluated: candidate records present in NT for the
    selected taxids, records kept, records dropped (by the per-locus cap vs. any
    other filter such as length or the per-taxid total cap), the number of taxa
    that had candidates, and the number of those taxa that kept none.  Loci with
    zero candidate records anywhere are listed explicitly.
    """

    def __init__(self, locus_cap: int = REFKING_LOCUS_CAP_DEFAULT) -> None:
        self.locus_cap = locus_cap
        self.n_taxa_evaluated = 0
        self._stats: Dict[str, Dict[str, int]] = {
            name: {
                "n_candidates": 0, "n_kept": 0, "n_dropped_by_cap": 0,
                "n_dropped_other": 0, "n_taxa_with_candidates": 0,
                "n_taxa_zero_kept": 0,
            }
            for name in PLASTID_LOCUS_NAMES
        }

    def add_taxon(self, outcomes: Dict[str, Dict[str, int]]) -> None:
        """Add one taxon.  *outcomes* maps locus -> {"kept", "cap", "other"} counts."""
        self.n_taxa_evaluated += 1
        for locus, c in outcomes.items():
            s = self._stats.setdefault(locus, {
                "n_candidates": 0, "n_kept": 0, "n_dropped_by_cap": 0,
                "n_dropped_other": 0, "n_taxa_with_candidates": 0, "n_taxa_zero_kept": 0,
            })
            n = c.get("kept", 0) + c.get("cap", 0) + c.get("other", 0)
            if n == 0:
                continue
            s["n_candidates"] += n
            s["n_kept"] += c.get("kept", 0)
            s["n_dropped_by_cap"] += c.get("cap", 0)
            s["n_dropped_other"] += c.get("other", 0)
            s["n_taxa_with_candidates"] += 1
            if c.get("kept", 0) == 0:
                s["n_taxa_zero_kept"] += 1

    def to_dict(self) -> Dict[str, Any]:
        loci = {name: dict(self._stats[name]) for name in sorted(self._stats)}
        return {
            "refking_locus_fix": True,
            "locus_cap": self.locus_cap,
            "n_taxa_evaluated": self.n_taxa_evaluated,
            "loci_requested": list(PLASTID_LOCUS_NAMES),
            "loci": loci,
            "loci_with_zero_records": sorted(
                n for n, s in self._stats.items() if s["n_candidates"] == 0
            ),
            "loci_with_zero_kept": sorted(
                n for n, s in self._stats.items()
                if s["n_candidates"] > 0 and s["n_kept"] == 0
            ),
        }

    def to_tsv(self) -> str:
        cols = ["locus", "n_candidates", "n_kept", "n_dropped_by_cap",
                "n_dropped_other", "n_taxa_with_candidates", "n_taxa_zero_kept"]
        lines = ["\t".join(cols)]
        for name in sorted(self._stats):
            s = self._stats[name]
            lines.append("\t".join([name] + [str(s[c]) for c in cols[1:]]))
        return "\n".join(lines) + "\n"


def write_locus_completeness_report(
    report: "LocusCompletenessReport",
    db_prefix: str | Path,
    n_sequences: Optional[int] = None,
) -> Dict[str, Path]:
    """Write ``<db_prefix>.locus_completeness.json`` (a build manifest carrying the
    report in ``source["locus_completeness"]``) and ``.locus_completeness.tsv``."""
    from .manifest import build_locus_completeness_manifest
    db_prefix = Path(db_prefix)
    json_path = db_prefix.parent / (db_prefix.name + ".locus_completeness.json")
    tsv_path = db_prefix.parent / (db_prefix.name + ".locus_completeness.tsv")
    manifest = build_locus_completeness_manifest(
        db_prefix, report.to_dict(), n_sequences=n_sequences,
    )
    json_path.write_text(manifest.to_json() + "\n", encoding="utf-8")
    tsv_path.write_text(report.to_tsv(), encoding="utf-8")
    return {"json": json_path, "tsv": tsv_path}


def _apply_locus_fix_to_taxon_config(
    taxon_config: "RefModeConfig", base_config: "RefModeConfig",
) -> "RefModeConfig":
    """Carry the locus-fix fields of *base_config* onto a per-kingdom config.

    get_kingdom_ref_config() builds fresh RefModeConfig objects that do not copy
    these opt-in fields.  A no-op (returns *taxon_config* itself) when the fix is off.
    """
    if not base_config.refking_locus_fix:
        return taxon_config
    return _dc_replace(
        taxon_config,
        refking_locus_fix=True,
        refking_locus_cap=base_config.refking_locus_cap,
    )


def select_accessions_by_tier(
    records: "List[SequenceMetadata]",
    config: RefModeConfig,
    total_cap: Optional[int] = None,
    subtype_out: Optional[Dict[str, str]] = None,
    locus_report: Optional["LocusCompletenessReport"] = None,
) -> List[str]:
    """Select accessions from per-taxon metadata using tier priority and sub-caps.

    Parameters
    ----------
    records:
        All ``SequenceMetadata`` records for **one taxid**, in any order.
        Each record must have its ``tier`` and ``subtype`` fields populated
        (e.g. via :func:`classify_sequence_tier`).
    config:
        :class:`RefModeConfig` specifying sub-caps per sequence type.
    total_cap:
        Optional overall cap applied after sub-cap selection.  Use this to
        honour the auto-calculated ``max_seqs_per_taxon`` while still
        preferring high-tier sequences within the budget.
    subtype_out:
        Optional dict, mutated in place: ``{accession: subtype}`` for every
        SELECTED accession is added to it. Purely additive/optional --
        existing callers that don't pass this see no behavior change. Lets
        a caller downstream of extraction (e.g. reference curation) look up
        each sequence's already-known subtype by accession without needing
        to re-derive it from the extracted FASTA's header, which carries no
        title text (see :func:`curate_extracted_fasta`'s
        *subtype_by_accession* parameter).
    locus_report:
        Optional :class:`LocusCompletenessReport`, mutated in place; only
        populated when ``config.refking_locus_fix`` is active (see
        :class:`RefModeConfig`).  Ignored (and nothing is computed) otherwise.

    Returns
    -------
    list[str]
        Accessions to retrieve, in tier-priority order (best first).
    """
    # RefKing locus fix (opt-in).  When off, none of the branches below execute
    # and selection is exactly the v1.1.0 algorithm.
    _locus_fix = bool(config.refking_locus_fix and config.barcode_cap > 0)
    _locus_of: Dict[int, str] = {}
    if _locus_fix:
        _eff: "List[SequenceMetadata]" = []
        for _rec in records:
            _locus = ""
            if (
                _rec.subtype in _LOCUS_FIX_PROMOTABLE_SUBTYPES
                and not _XMR_PREFIX.match(_rec.accession.strip())
            ):
                _locus = classify_plastid_locus(_rec.title)
                # A title that also names a core barcode gene (accD-rbcL, ...) stays
                # in the ordinary barcode budget rather than the per-locus cap.
                if _locus and _names_core_barcode_gene(_rec.title):
                    _locus = ""
            if _locus:
                if _rec.subtype != "barcode":
                    _rec = _dc_replace(_rec, tier=4, subtype="barcode")
                _locus_of[id(_rec)] = _locus
            _eff.append(_rec)
        records = _eff
    _plastid_cap = config.plastid_cap if config.plastid_cap >= 0 else config.organelle_cap
    _subcap: Dict[str, int] = {
        "mito":    config.organelle_cap,
        "plastid": _plastid_cap,
        "nuclear": config.nuclear_chrom_cap,
        "mrna":    config.refseq_transcript_cap,
        "barcode": config.barcode_cap,
        "gbl":     config.genbank_long_cap,
        "pred":    config.predicted_cap,
        "gbs":     0,     # short GenBank excluded from all modes
        "skip":    0,     # scaffold/unverified — never written
    }
    # "mito_partial"/"plastid_partial" (a near-complete organelle genome titled
    # "partial genome" -- see classify_sequence_tier()) must share the SAME cap
    # budget as "mito"/"plastid", not get an independent one --
    # otherwise a taxon could select up to organelle_cap "mito" AND ANOTHER
    # organelle_cap "mito_partial" references, doubling the intended per-taxon
    # organelle budget. _cap_key() maps both variants onto one shared counting key
    # (rec.subtype itself stays "mito_partial"/"plastid_partial" for
    # subtype_out/downstream reporting -- only the CAP/counts lookup is grouped).
    _CAP_GROUP: Dict[str, str] = {"mito_partial": "mito", "plastid_partial": "plastid"}
    _BARCODE_LOCUS_PREFIX = "barcode:"
    _LOCUS_FIX_PREFIX = "plastid_locus:"

    def _cap_key(rec: "SequenceMetadata") -> str:
        # barcode_per_locus_cap (opt-in, see RefModeConfig's own docstring):
        # count each distinct barcode locus (COI, 16S_rRNA, ITS, ...) against
        # its own sub-budget instead of one flat total across every locus
        # combined -- otherwise a taxon with e.g. both COI and 16S deposited
        # in NT silently collapses to whichever locus happens to sort first
        # (RefSeq-priority then length), losing the other locus's k-mer
        # content entirely. subtype_out still records the plain "barcode"
        # subtype (see below) -- only this internal counting key is grouped
        # by locus.
        if id(rec) in _locus_of:
            return f"{_LOCUS_FIX_PREFIX}{_locus_of[id(rec)]}"
        if rec.subtype == "barcode" and config.barcode_per_locus_cap > 0:
            locus = _classify_barcode_locus(rec.title, rec.length)
            return f"{_BARCODE_LOCUS_PREFIX}{locus}"
        return _CAP_GROUP.get(rec.subtype, rec.subtype)

    def _min_len(subtype: str) -> int:
        if subtype in ("mito", "plastid", "nuclear", "mito_partial", "plastid_partial"):
            return 0       # always large; no floor needed (classify_sequence_tier
                            # already enforces a near-complete-length floor for the
                            # *_partial subtypes before they're ever tagged this way)
        if subtype == "barcode":
            return config.min_length_barcode
        return config.min_length_genbank

    def _max_len(subtype: str) -> int:
        """Upper length ceiling for a subtype; 0 = no limit."""
        if subtype in ("plastid", "plastid_partial"):
            # plastid_max_length takes precedence; fall back to organelle_max_length
            m = config.plastid_max_length if config.plastid_max_length > 0 else config.organelle_max_length
            return m
        if subtype in ("mito", "mito_partial"):
            return config.organelle_max_length
        if subtype == "barcode":
            return config.barcode_max_length
        if subtype == "gbl":
            return config.genbank_long_max_length
        return 0

    _nuclear_max = config.nuclear_chrom_max_length  # 0 = no limit

    # Sort: tier ascending (1=best), true-complete organelle subtypes before their
    # near-complete "_partial" counterparts (a real "complete genome"/RefSeq entry
    # is always preferred over a "partial genome"-titled one when both exist for
    # the same taxon), priority descending (RefSeq before GenBank), length
    # descending (longest first within same tier+priority).
    if _locus_fix:
        # Deterministic: the accession is the final tie-break, so equal-priority,
        # equal-length records are chosen independently of index/input order.
        sorted_records = sorted(
            records,
            key=lambda r: (r.tier, r.subtype in _PARTIAL_ORGANELLE_SUBTYPES,
                           -_accession_priority(r.accession), -r.length, r.accession),
        )
    else:
        sorted_records = sorted(
            records,
            key=lambda r: (r.tier, r.subtype in _PARTIAL_ORGANELLE_SUBTYPES, -_accession_priority(r.accession), -r.length),
        )

    counts: Dict[str, int] = defaultdict(int)
    selected: List[str] = []
    _cap_dropped: Set[int] = set()

    for rec in sorted_records:
        cap_key = _cap_key(rec)
        if cap_key.startswith(_LOCUS_FIX_PREFIX):
            cap = config.refking_locus_cap
        elif cap_key.startswith(_BARCODE_LOCUS_PREFIX):
            cap = config.barcode_per_locus_cap
        else:
            cap = _subcap.get(cap_key, 0)
        if cap == 0:
            continue
        if rec.length < _min_len(rec.subtype):
            continue
        # Kingdom-specific re-check for "mito_partial": classify_sequence_tier()
        # already applied the animal-calibrated floor, but a kingdom whose real
        # organelle genome size differs enough from that calibration (plants)
        # sets a stricter, kingdom-appropriate floor here -- see
        # RefModeConfig.mito_partial_min_length's own comment.
        if (
            rec.subtype == "mito_partial"
            and config.mito_partial_min_length > 0
            and rec.length < config.mito_partial_min_length
        ):
            continue
        if rec.subtype == "nuclear" and _nuclear_max > 0 and rec.length > _nuclear_max:
            continue
        _type_max = _max_len(rec.subtype)
        if _type_max > 0 and rec.length > _type_max:
            continue
        if counts[cap_key] >= cap:
            if _locus_fix:
                _cap_dropped.add(id(rec))
            continue
        counts[cap_key] += 1
        selected.append(rec.accession)
        if subtype_out is not None:
            subtype_out[rec.accession] = rec.subtype
        if total_cap is not None and len(selected) >= total_cap:
            break

    if _locus_fix and locus_report is not None:
        _kept = set(selected)
        _outcomes: Dict[str, Dict[str, int]] = {}
        for _rec in records:
            _locus = _locus_of.get(id(_rec))
            if _locus is None:
                continue
            _o = _outcomes.setdefault(_locus, {"kept": 0, "cap": 0, "other": 0})
            if _rec.accession in _kept:
                _o["kept"] += 1
            elif id(_rec) in _cap_dropped:
                _o["cap"] += 1
            else:
                _o["other"] += 1
        locus_report.add_taxon(_outcomes)

    return selected


# Matches dbfetch.py's _FORWARD_THROTTLE_SEC cadence (not imported directly --
# dbfetch.py already imports FROM this module, so importing back would create
# a cycle; a local constant at the same value keeps the same update rhythm
# without one).
_PROGRESS_THROTTLE_SEC = 5.0

_BLASTDBCMD_INFO_SEQ_COUNT_RE = re.compile(r"([\d,]+)\s+sequences", re.IGNORECASE)


def _blastdbcmd_total_sequences(
    blastdbcmd: str, db_name: str, env: Dict[str, str],
) -> Optional[int]:
    """Best-effort total sequence count for *db_name* via ``blastdbcmd -info``
    (near-instant -- reads volume metadata, not the sequences themselves).
    Returns None on any failure (unparseable output, non-zero exit, missing
    binary) -- this only feeds a live progress percentage, never anything
    correctness-critical, so a caller should treat None as "no total known"
    and fall back to an elapsed-time-only display rather than raising."""
    try:
        proc = subprocess.run(
            [blastdbcmd, "-db", db_name, "-info"],
            env=env, capture_output=True, text=True, timeout=30,
        )
    except Exception:
        return None
    if proc.returncode != 0:
        return None
    m = _BLASTDBCMD_INFO_SEQ_COUNT_RE.search(proc.stdout)
    if not m:
        return None
    try:
        return int(m.group(1).replace(",", ""))
    except ValueError:
        return None


def build_nt_accession_index(
    blast_db_dir: str | Path,
    output_path: Optional[str | Path] = None,
    verbose: bool = True,
    display: Optional["LiveBatchDisplay"] = None,
) -> Path:
    """Build a taxid-keyed accession metadata index from the NT BLAST database.

    Runs ``blastdbcmd -outfmt "%a\\t%T\\t%l\\t%t" -entry all`` to extract
    accession, taxid, length, and title for every sequence in NT.  Output is
    written as a gzip-compressed TSV: one row per sequence, four tab-separated
    columns.  This index enables tier-sorted, sub-capped reference selection
    without materialising full sequences during the selection step.

    The index is saved at *output_path* (default:
    ``{blast_db_dir}/nt_accession_index.tsv.gz``).  Building takes ~2–4 hours
    on a 124 M-sequence NT database and is a one-time cost per NT version.

    Parameters
    ----------
    blast_db_dir:
        Directory containing the NT BLAST+ database volumes.
    output_path:
        Destination for the compressed TSV.  Auto-derived from *blast_db_dir*
        if not specified.
    verbose:
        Log progress.
    display:
        Optional live TUI (:class:`fillet.batch_display.LiveBatchDisplay`)
        to drive with a real completion percentage as rows stream in --
        this is the single longest, most silent step in Fillet's NT setup
        journey (2-4h with no progress signal at all otherwise), so a caller
        already running a DB-build TUI (``fillet download-nt``/
        ``build-nt-index``) should pass its display through. Total sequence
        count for the percentage is fetched via a near-instant
        ``blastdbcmd -info`` call up front; if that fails for any reason
        (older BLAST+, unusual DB layout) this silently falls back to
        elapsed-time-only rather than raising -- a missing progress bar is
        not worth failing an otherwise-working build over.

    Returns
    -------
    Path
        Path to the written index file.
    """
    import gzip
    import shutil

    blast_db_dir = Path(blast_db_dir)
    if output_path is None:
        output_path = blast_db_dir / "nt_accession_index.tsv.gz"
    output_path = Path(output_path)

    blastdbcmd = shutil.which("blastdbcmd")
    if blastdbcmd is None:
        raise RuntimeError("blastdbcmd not found in PATH.")

    env = os.environ.copy()
    env["BLASTDB"] = str(blast_db_dir)

    cmd = [blastdbcmd, "-db", "nt", "-entry", "all", "-outfmt", "%a\t%T\t%l\t%t"]
    if verbose:
        log.info("Building NT accession index (this takes ~2–4 hours) …")
        log.info("Running: %s", " ".join(cmd))

    total_seqs = _blastdbcmd_total_sequences(blastdbcmd, "nt", env) if display is not None else None
    if display is not None:
        note = f"0 / {total_seqs:,} sequences" if total_seqs else "counting (total unknown)"
        display.set_db_substage_progress(0.0 if total_seqs else None, note)

    tmp_path = output_path.with_suffix(".tmp.gz")
    n_rows = 0
    last_update = 0.0
    with subprocess.Popen(
        cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        text=True, bufsize=1 << 20,
    ) as proc, gzip.open(tmp_path, "wt", encoding="utf-8") as gz_out:
        for line in proc.stdout:
            gz_out.write(line)
            n_rows += 1
            if verbose and n_rows % 10_000_000 == 0:
                log.info("  … %d M sequences indexed", n_rows // 1_000_000)
            if display is not None and total_seqs:
                now = time.time()
                if now - last_update >= _PROGRESS_THROTTLE_SEC:
                    last_update = now
                    pct = 100.0 * min(n_rows, total_seqs) / total_seqs
                    display.set_db_substage_progress(pct, f"{n_rows:,} / {total_seqs:,} sequences")
    if proc.returncode not in (0, None):
        raise RuntimeError(f"blastdbcmd failed building index (exit {proc.returncode})")
    if display is not None:
        final_note = f"{n_rows:,} / {total_seqs:,} sequences" if total_seqs else f"{n_rows:,} sequences"
        display.set_db_substage_progress(100.0 if total_seqs else None, final_note)

    tmp_path.rename(output_path)
    if verbose:
        log.info("NT accession index written: %s (%d sequences)", output_path, n_rows)
    return output_path


def load_nt_accession_index(
    index_path: str | Path,
    taxids: Optional[Set[str]] = None,
) -> "Dict[str, List[SequenceMetadata]]":
    """Load the NT accession index, optionally filtered to *taxids*.

    Returns a dict mapping ``taxid → [SequenceMetadata, …]`` with ``tier``
    and ``subtype`` pre-populated via :func:`classify_sequence_tier`.

    Parameters
    ----------
    index_path:
        Path to the gzip-compressed TSV produced by :func:`build_nt_accession_index`.
    taxids:
        If provided, only load records for these taxids.  Pass the full
        BFS-expanded taxid set from the chunk plan for fast filtered loading.
    """
    import gzip

    index: Dict[str, List[SequenceMetadata]] = defaultdict(list)
    n_rows = 0
    n_kept = 0

    with gzip.open(index_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            n_rows += 1
            line = line.rstrip("\n")
            parts = line.split("\t", 3)
            if len(parts) < 3:
                continue
            accession = parts[0]
            taxid = parts[1]
            try:
                length = int(parts[2])
            except ValueError:
                continue
            title = parts[3] if len(parts) > 3 else ""

            if taxids is not None and taxid not in taxids:
                continue

            tier, subtype = classify_sequence_tier(accession, length, title)
            rec = SequenceMetadata(
                accession=accession,
                taxid=taxid,
                length=length,
                title=title,
                tier=tier,
                subtype=subtype,
            )
            index[taxid].append(rec)
            n_kept += 1

    log.debug("load_nt_accession_index: %d rows read, %d kept for %d taxids",
              n_rows, n_kept, len(index))
    return dict(index)


def _metadata_pass(
    taxids: Set[str],
    blast_db_dir: str | Path,
    env: Optional[Dict[str, str]] = None,
) -> "Dict[str, List[SequenceMetadata]]":
    """Run blastdbcmd metadata-only pass for *taxids*; return per-taxid records.

    Uses ``-outfmt "%a\\t%T\\t%l\\t%t"`` (no sequences).  Classifies each
    record into tier/subtype via :func:`classify_sequence_tier`.
    """
    import shutil

    blastdbcmd = shutil.which("blastdbcmd")
    if blastdbcmd is None:
        raise RuntimeError("blastdbcmd not found in PATH.")

    blast_db_dir = Path(blast_db_dir)
    if env is None:
        env = os.environ.copy()
        env["BLASTDB"] = str(blast_db_dir)

    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as fh:
        taxid_file = fh.name
        for tid in sorted(taxids):
            fh.write(tid + "\n")

    index: Dict[str, List[SequenceMetadata]] = defaultdict(list)
    try:
        cmd = [blastdbcmd, "-db", "nt", "-taxidlist", taxid_file,
               "-outfmt", "%a\t%T\t%l\t%t", "-out", "-"]
        proc = subprocess.Popen(
            cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            text=True, bufsize=1 << 20,
        )
        for line in proc.stdout:
            parts = line.rstrip("\n").split("\t", 3)
            if len(parts) < 3:
                continue
            accession, taxid = parts[0], parts[1]
            try:
                length = int(parts[2])
            except ValueError:
                continue
            title = parts[3] if len(parts) > 3 else ""
            tier, subtype = classify_sequence_tier(accession, length, title)
            index[taxid].append(SequenceMetadata(
                accession=accession, taxid=taxid, length=length,
                title=title, tier=tier, subtype=subtype,
            ))
        proc.stdout.close()
        proc.wait()
        if proc.returncode not in (0, 1):
            raise RuntimeError(
                f"blastdbcmd metadata pass failed (exit {proc.returncode}): "
                f"{proc.stderr.read()}"
            )
    finally:
        try:
            os.unlink(taxid_file)
        except OSError:
            pass

    return dict(index)


# ---------------------------------------------------------------------------
# BLAST DB integrity health-check
# ---------------------------------------------------------------------------
#
# Confirmed real-world defect: some NCBI NT snapshot volumes are internally
# corrupted such that `blastdbcmd -entry <accession>` silently returns a
# completely wrong, unrelated sequence for a substantial fraction of
# accessions -- exit code 0, no error, a real-looking but entirely wrong
# record. Root cause is external to Fillet (an NCBI download/formatting
# defect in specific volumes), but Fillet had no way to detect it: sequence
# extraction just writes blastdbcmd's output verbatim with zero validation.
# This section provides a reusable, standalone check (`check_blast_db_integrity`,
# surfaced as `fillet check-db`) plus a cached pre-flight wrapper
# (`db_healthcheck_preflight`) that `run_pipeline`/`run_metagenome_pipeline`
# call before committing to an expensive DB build.

_HEALTHCHECK_CACHE_FILENAME = ".fillet_db_healthcheck.json"
_HEALTHCHECK_CACHE_MAX_AGE_DAYS_DEFAULT = 7.0
# At production scale (a few hundred volumes), 5 samples/volume takes on the
# order of minutes even under heavy host contention -- 3 samples/volume is
# proportionally faster and still guarantees every volume gets checked,
# trivial next to the multi-hour/multi-day pipeline run this guards.
_PREFLIGHT_PER_VOLUME_SAMPLES_DEFAULT = 3


def _blast_db_dir_fingerprint(blast_db_dir: Path) -> Dict[str, Any]:
    """Cheap fingerprint of a BLAST DB directory's contents.

    Used to invalidate the health-check cache when the underlying database
    is genuinely replaced (e.g. a corrupted snapshot swapped for a fixed
    one) even if that happens within the cache's normal time-based validity
    window. Deliberately cheap (non-recursive top-level stat only) so it's
    safe to call on every pipeline invocation -- no content hashing of
    multi-hundred-GB volume files.

    Excludes the health-check cache marker file itself -- otherwise every
    write of the cache would change the very fingerprint it's keyed on,
    self-invalidating on the next call.
    """
    newest_mtime = 0.0
    n_files = 0
    try:
        for p in Path(blast_db_dir).iterdir():
            if p.name == _HEALTHCHECK_CACHE_FILENAME:
                continue
            if p.is_file():
                n_files += 1
                try:
                    mtime = p.stat().st_mtime
                except OSError:
                    continue
                if mtime > newest_mtime:
                    newest_mtime = mtime
    except OSError:
        pass
    return {"newest_mtime": newest_mtime, "n_files": n_files}


def _sample_accessions_from_index(
    accession_index_path: str | Path,
    sample_size: int,
    rng_seed: Optional[int] = None,
) -> List[str]:
    """Randomly sample up to *sample_size* accessions from a
    ``nt_accession_index.tsv.gz`` file (built by
    :func:`build_nt_accession_index`) using reservoir sampling so the whole
    (potentially 100M+ row) file is never materialised in memory.
    """
    import gzip
    import random

    rng = random.Random(rng_seed)
    reservoir: List[str] = []
    n_seen = 0
    with gzip.open(accession_index_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            acc = line.split("\t", 1)[0].strip()
            if not acc:
                continue
            n_seen += 1
            if len(reservoir) < sample_size:
                reservoir.append(acc)
            else:
                j = rng.randint(0, n_seen - 1)
                if j < sample_size:
                    reservoir[j] = acc
    return reservoir


def _list_blast_db_volumes(blast_db_dir: str | Path, db_name: str = "nt") -> List[str]:
    """Return the list of physical volume names (e.g. ``["nt.000", "nt.001",
    ...]``) that make up a (possibly multi-volume) BLAST DB, by parsing the
    ``{db_name}.nal`` alias file's ``DBLIST`` line.

    Falls back to ``[db_name]`` (a single-volume DB with no alias file) if no
    ``.nal`` is found -- this matches how ``blastdbcmd -db {db_name}``
    already resolves either case transparently.

    Real-world NT snapshot corruption is confined to WHOLE volumes (a volume
    is either entirely fine or has a broken accession-lookup index -- not
    random noise spread evenly across every accession), which is exactly the
    failure mode flat reservoir sampling over the whole DB is weak against:
    sampling is accession-count-weighted, so a small corrupted volume can go
    essentially unsampled regardless of how large the flat sample size is.
    Listing volumes explicitly is what makes per-volume stratified sampling
    (see :func:`_sample_accessions_per_volume`) possible.
    """
    blast_db_dir = Path(blast_db_dir)
    nal_path = blast_db_dir / f"{db_name}.nal"
    if not nal_path.exists():
        return [db_name]
    volumes: List[str] = []
    with open(nal_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            stripped = line.strip()
            if stripped.upper().startswith("DBLIST"):
                # "DBLIST nt.000 nt.001 ..." -- volume names are whitespace-
                # separated and may be quoted if they contain spaces (they
                # never do here, but strip quotes defensively).
                parts = stripped.split()[1:]
                volumes.extend(p.strip('"') for p in parts)
    return volumes if volumes else [db_name]


# `-entry all` on a single volume just walks that volume's own header/ISAM
# structures sequentially, so it's fast in practice (a several-hundred-
# thousand-sequence volume completes well under 60s) -- but a generous
# timeout still guards against a volume whose corruption manifests as a hang
# rather than a wrong answer.
_VOLUME_LIST_TIMEOUT_SEC = 180

# Deliberately NOT scaled with CPU count (see _sample_accessions_per_volume's
# docstring for the reasoning this replaces). On a high-core-count host, a
# CPU-scaled worker count launches on the order of 100 simultaneous
# full-volume `blastdbcmd -entry all` scans against ONE shared NFS-mounted
# NAS -- shared volumes reliably start timing out under that much concurrent
# load, while isolated single-process `blastdbcmd` calls against the same
# volumes complete in seconds. A fixed max_workers=12 avoids the timeouts
# entirely at real multi-hundred-volume scale. The bottleneck here is shared
# network-storage I/O bandwidth / NFS server-side connection handling, not
# local CPU -- a fundamentally different scaling regime than the CPU-bound
# "80% of core count" convention used elsewhere in this codebase (see
# cli.py's _DEFAULT_THREADS), which is why this needs its own, much lower,
# constant rather than reusing that one.
#
# This value is a reasonable default for a typical shared-NAS/NFS setup, NOT
# a universal constant -- different systems have very different tolerances
# (a fast local SSD-backed BLAST DB copy could safely go much higher; a
# heavily-contended or rate-limited network share might need to go lower).
# Overridable per-system without any code/CLI-plumbing change via the
# FILLET_VOLUME_CHECK_WORKERS environment variable (see
# _resolve_volume_check_max_workers() below) -- `fillet check-db` also
# already exposes an explicit --volume-workers flag for one-off overrides.
_VOLUME_CHECK_MAX_WORKERS_DEFAULT = 12
_VOLUME_CHECK_MAX_WORKERS_ENV = "FILLET_VOLUME_CHECK_WORKERS"


def _resolve_volume_check_max_workers(explicit: Optional[int]) -> int:
    """Resolve the effective max_workers for per-volume DB-integrity
    sampling: an explicit caller-supplied value wins, then the
    FILLET_VOLUME_CHECK_WORKERS env var (per-system tuning with zero code/
    CLI changes), then the hardcoded default. Invalid/non-positive env
    values are ignored (logged, not raised) rather than breaking the check."""
    if explicit is not None:
        return explicit
    raw = os.environ.get(_VOLUME_CHECK_MAX_WORKERS_ENV)
    if raw:
        try:
            val = int(raw)
            if val > 0:
                return val
            log.warning("%s=%r must be a positive integer -- ignoring, using default %d",
                        _VOLUME_CHECK_MAX_WORKERS_ENV, raw, _VOLUME_CHECK_MAX_WORKERS_DEFAULT)
        except ValueError:
            log.warning("%s=%r is not a valid integer -- ignoring, using default %d",
                        _VOLUME_CHECK_MAX_WORKERS_ENV, raw, _VOLUME_CHECK_MAX_WORKERS_DEFAULT)
    return _VOLUME_CHECK_MAX_WORKERS_DEFAULT


def _sample_accessions_from_volume(
    blastdbcmd: str,
    volume: str,
    env: Dict[str, str],
    sample_size: int,
    rng_seed: Optional[int] = None,
    timeout: float = _VOLUME_LIST_TIMEOUT_SEC,
) -> List[str]:
    """Reservoir-sample up to *sample_size* accessions from a single BLAST DB
    *volume* (not the whole multi-volume DB) via ``blastdbcmd -db <volume>
    -entry all``. Returns an empty list (logged, not raised) on timeout or
    any other failure -- one unreadable/slow volume must not abort sampling
    of every other volume.
    """
    import random

    try:
        result = subprocess.run(
            [blastdbcmd, "-db", volume, "-entry", "all", "-outfmt", "%a"],
            env=env, capture_output=True, text=True, timeout=timeout,
        )
    except subprocess.TimeoutExpired:
        log.warning(
            "_sample_accessions_from_volume: listing volume %s timed out after "
            "%ss -- skipping (0 accessions sampled from this volume).",
            volume, timeout,
        )
        return []
    if result.returncode != 0:
        log.warning(
            "_sample_accessions_from_volume: blastdbcmd -db %s -entry all "
            "failed (exit %d) -- skipping this volume: %s",
            volume, result.returncode, result.stderr.strip()[:200],
        )
        return []

    rng = random.Random(rng_seed)
    reservoir: List[str] = []
    n_seen = 0
    for line in result.stdout.splitlines():
        acc = line.strip()
        if not acc:
            continue
        n_seen += 1
        if len(reservoir) < sample_size:
            reservoir.append(acc)
        else:
            j = rng.randint(0, n_seen - 1)
            if j < sample_size:
                reservoir[j] = acc
    return reservoir


def _stable_seed(rng_seed: int, volume: str) -> int:
    """Derive a per-volume RNG seed deterministically from *rng_seed* and
    *volume*'s name, stable across separate Python processes.

    Python's built-in ``hash()`` on strings/tuples-containing-strings is
    randomized per-process by default (``PYTHONHASHSEED``), so
    ``hash((rng_seed, volume))`` gives a DIFFERENT value every time the
    process restarts -- silently breaking the documented "reproducible with
    the same --seed" guarantee across separate ``fillet check-db`` runs
    (same-process re-use, e.g. in a test, could mask this since CPython may
    reuse one hash seed for the process lifetime). ``hashlib`` digests are
    stable by design, so use one instead.
    """
    digest = hashlib.sha256(f"{rng_seed}:{volume}".encode("utf-8")).hexdigest()
    return int(digest[:16], 16)


def _sample_accessions_per_volume(
    blast_db_dir: str | Path,
    volumes: List[str],
    per_volume_samples: int,
    blastdbcmd: str,
    env: Dict[str, str],
    rng_seed: Optional[int] = None,
    max_workers: Optional[int] = None,
    verbose: bool = True,
    display: Optional["LiveBatchDisplay"] = None,
) -> Dict[str, List[str]]:
    """Sample *per_volume_samples* accessions from EVERY volume in *volumes*,
    in parallel. Returns ``{volume_name: [accessions]}`` -- a volume that
    failed/timed out simply maps to an empty list, not an exception.

    *display*: optional live TUI (:class:`fillet.batch_display.LiveBatchDisplay`)
    updated with a real ``N / total volumes`` completion count as each
    worker finishes its volume -- this is the sub-step
    :func:`check_blast_db_integrity` calls out as "the only one slow enough
    to be worth it" in its own docstring. Purely additive: when None
    (the default), behavior is unchanged from before this parameter existed.

    *max_workers* defaults to ``_VOLUME_CHECK_MAX_WORKERS_DEFAULT`` (12),
    capped at the number of volumes -- deliberately NOT scaled with CPU
    count. Each worker launches a full ``blastdbcmd -entry all`` scan of its
    own multi-GB volume against a SHARED, typically network-mounted (NFS)
    BLAST DB directory -- the bottleneck is that shared storage's I/O
    bandwidth / connection handling, not local CPU, so more cores does not
    mean more safe concurrency here (the opposite of the CPU-bound "80% of
    core count" convention used elsewhere in this codebase, e.g. cli.py's
    _DEFAULT_THREADS). A CPU-scaled worker count on a high-core-count host
    reliably times out some volumes under this shared-storage bottleneck;
    a fixed max_workers=12 does not. See _VOLUME_CHECK_MAX_WORKERS_DEFAULT's
    own comment for the full reasoning.
    """
    max_workers = _resolve_volume_check_max_workers(max_workers)
    max_workers = max(1, min(max_workers, len(volumes)))

    per_volume: Dict[str, List[str]] = {}
    if verbose:
        log.info(
            "_sample_accessions_per_volume: sampling %d accession(s) from each of "
            "%d volume(s) (%d parallel workers) ...",
            per_volume_samples, len(volumes), max_workers,
        )
    if display is not None:
        display.set_db_substage_progress(0.0, f"0 / {len(volumes)} volumes")
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        # Seed each volume's RNG deterministically-but-distinctly from the
        # overall seed (when given) so results are reproducible without every
        # volume drawing an identical-looking sample.
        future_to_volume = {
            pool.submit(
                _sample_accessions_from_volume, blastdbcmd, vol, env,
                per_volume_samples,
                None if rng_seed is None else _stable_seed(rng_seed, vol),
            ): vol
            for vol in volumes
        }
        n_done = 0
        for future in as_completed(future_to_volume):
            vol = future_to_volume[future]
            try:
                per_volume[vol] = future.result()
            except Exception as exc:
                log.warning("_sample_accessions_per_volume: volume %s raised %s -- treating as empty.", vol, exc)
                per_volume[vol] = []
            n_done += 1
            if verbose and (n_done % 25 == 0 or n_done == len(volumes)):
                log.info("_sample_accessions_per_volume: %d/%d volumes sampled ...", n_done, len(volumes))
            if display is not None:
                display.set_db_substage_progress(
                    100.0 * n_done / len(volumes), f"{n_done} / {len(volumes)} volumes",
                )
    return per_volume


# blastdbcmd's ISAM lookup can hang indefinitely on a heavily corrupted or
# lock-contended volume (the related `blastdbcheck` tool has the same issue --
# it hangs with no output at all unless given explicit sampling flags) --
# without a timeout, a single stuck call would turn this "quick pre-flight
# gate" into an indefinite hang, defeating its purpose. A timeout is treated
# the same as "no record returned" (missing, not mismatched) rather than a
# hard error: a slow/loaded NAS producing an occasional timeout is not itself
# evidence of corruption, so it must not manufacture a false FAIL verdict --
# but it is logged distinctly so a pattern of timeouts is still visible.
_BLASTDBCMD_BATCH_TIMEOUT_SEC = 300
_BLASTDBCMD_SINGLE_TIMEOUT_SEC = 60


def _blastdbcmd_entry_batch_pairs(
    blastdbcmd: str,
    db_name: str,
    accessions: List[str],
    env: Dict[str, str],
    outfmt: str = "%a|%T",
    timeout: float = _BLASTDBCMD_BATCH_TIMEOUT_SEC,
) -> List[Tuple[str, str]]:
    """Run one ``-entry_batch`` call and return every ``(accession, taxid)``
    pair blastdbcmd returned. Order is NOT guaranteed to match *accessions*.

    Passes ``-target_only``: without it, an accession whose sequence is
    byte-identical to other GenBank submissions (a common, benign occurrence
    -- e.g. duplicate deposits from the same study) makes blastdbcmd return
    EVERY accession sharing that underlying record, not just the one asked
    for. That is normal BLAST+ behavior, not database corruption, and was
    previously misread as such by callers checking set membership on the
    unfiltered output. ``-target_only`` restricts each returned line to the
    specific accession queried.

    Returns an empty list (as if nothing came back) if the call times out --
    callers already treat "requested but not in the returned set" as
    something to re-verify individually, so a timed-out batch is handled by
    the same fallback path as a partially-empty one.
    """
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as fh:
        entry_file = fh.name
        for acc in accessions:
            fh.write(acc + "\n")
    try:
        try:
            result = subprocess.run(
                [blastdbcmd, "-db", db_name, "-entry_batch", entry_file,
                 "-target_only", "-outfmt", outfmt],
                env=env, capture_output=True, text=True, timeout=timeout,
            )
        except subprocess.TimeoutExpired:
            log.warning(
                "_blastdbcmd_entry_batch_pairs: blastdbcmd -entry_batch timed out "
                "after %ss on a batch of %d accessions against db=%s -- treating as "
                "no records returned (will be re-verified individually).",
                timeout, len(accessions), db_name,
            )
            return []
        pairs: List[Tuple[str, str]] = []
        for line in result.stdout.splitlines():
            parts = line.split("|", 1)
            if len(parts) == 2:
                pairs.append((parts[0].strip(), parts[1].strip()))
        return pairs
    finally:
        try:
            os.unlink(entry_file)
        except OSError:
            pass


def _blastdbcmd_single_entry_pair(
    blastdbcmd: str,
    db_name: str,
    accession: str,
    env: Dict[str, str],
    outfmt: str = "%a|%T",
    timeout: float = _BLASTDBCMD_SINGLE_TIMEOUT_SEC,
) -> Tuple[Optional[str], Optional[str]]:
    """Run a single unambiguous ``-entry <accession>`` call (no batching, no
    ordering ambiguity) and return the ``(accession, taxid)`` blastdbcmd
    actually returned, or ``(None, None)`` if nothing came back (including on
    timeout -- logged distinctly, but treated as "missing" rather than
    "mismatched" so a slow/loaded NAS can't manufacture a false corruption
    verdict).

    Passes ``-target_only`` -- see :func:`_blastdbcmd_entry_batch_pairs`'s
    docstring. Without it, an accession sharing a byte-identical sequence
    with other submissions returns one line per sibling accession, and
    taking "the first line" (as this function must, for a single-entry
    call) can pick a sibling instead of the requested accession itself --
    a false "mismatch" with no actual corruption involved.
    """
    try:
        result = subprocess.run(
            [blastdbcmd, "-db", db_name, "-entry", accession,
             "-target_only", "-outfmt", outfmt],
            env=env, capture_output=True, text=True, timeout=timeout,
        )
    except subprocess.TimeoutExpired:
        log.warning(
            "_blastdbcmd_single_entry_pair: blastdbcmd -entry %s timed out after "
            "%ss against db=%s -- treating as no record returned.",
            accession, timeout, db_name,
        )
        return None, None
    stdout = result.stdout.strip()
    if not stdout:
        return None, None
    parts = stdout.splitlines()[0].split("|", 1)
    if len(parts) != 2:
        return None, None
    return parts[0].strip(), parts[1].strip()


def _validate_accession_sample(
    accessions: List[str],
    blastdbcmd: str,
    db_name: str,
    env: Dict[str, str],
    batch_size: int,
    verbose: bool = True,
    max_examples: int = 5,
) -> Tuple[int, int, List[Dict[str, Any]], Dict[str, str]]:
    """Shared core of the accession round-trip check: confirm ``blastdbcmd
    -entry`` returns the SAME accession/record for every accession in
    *accessions*. Extracted from :func:`check_blast_db_integrity` so both the
    flat (whole-DB reservoir sample) and per-volume (stratified) sampling
    modes can share one validation implementation.

    ``max_examples`` caps how many mismatch examples are retained in the
    returned list (default 5, matching the original CLI-report-sized
    behavior). ``mismatched_accessions`` (the full map, not capped) is
    unaffected -- callers that need every mismatch, not just a handful of
    display examples, should use that instead.

    Returns ``(n_wrong, n_missing, examples, mismatched_accessions)`` where
    ``mismatched_accessions`` maps each wrongly-resolved requested accession
    to the wrong accession blastdbcmd actually returned (used by the
    per-volume caller to attribute mismatches back to their source volume).
    """
    n_wrong = 0
    n_missing = 0
    examples: List[Dict[str, Any]] = []
    mismatched: Dict[str, str] = {}
    for i in range(0, len(accessions), batch_size):
        chunk = accessions[i:i + batch_size]
        chunk_set = set(chunk)
        pairs = _blastdbcmd_entry_batch_pairs(blastdbcmd, db_name, chunk, env)
        returned_in_set = {acc for acc, _ in pairs if acc in chunk_set}
        missing = chunk_set - returned_in_set
        if not missing:
            continue
        # Re-verify each unresolved accession individually -- unambiguous,
        # and distinguishes "just returned out of order" (fine) from
        # "genuinely wrong record" (corruption) from "genuinely absent".
        for acc in sorted(missing):
            r_acc, r_taxid = _blastdbcmd_single_entry_pair(blastdbcmd, db_name, acc, env)
            if r_acc is None:
                n_missing += 1
                if verbose:
                    log.info(
                        "_validate_accession_sample: accession %s requested but "
                        "blastdbcmd returned no record at all (may be legitimately "
                        "absent, or accession-index/DB drift) -- not counted as a "
                        "corruption mismatch.", acc,
                    )
            elif r_acc != acc:
                n_wrong += 1
                mismatched[acc] = r_acc
                if len(examples) < max_examples:
                    examples.append({
                        "requested_accession": acc,
                        "returned_accession": r_acc,
                        "returned_taxid": r_taxid,
                    })
                log.warning(
                    "_validate_accession_sample: MISMATCH -- requested accession %s "
                    "but blastdbcmd -entry returned accession %s (taxid %s) instead. "
                    "This indicates a corrupted/defective BLAST database volume, not "
                    "a Fillet bug.", acc, r_acc, r_taxid,
                )
            # else: r_acc == acc -- an -entry_batch ordering fluke, not an error.
    return n_wrong, n_missing, examples, mismatched


def check_blast_db_integrity(
    blast_db_dir: str | Path,
    *,
    sample_size: int = 200,
    mismatch_threshold: float = 0.02,
    accession_index_path: Optional[str | Path] = None,
    db_name: str = "nt",
    batch_size: int = 50,
    rng_seed: Optional[int] = None,
    verbose: bool = True,
    per_volume_samples: Optional[int] = None,
    volume_workers: Optional[int] = None,
    max_examples: int = 5,
    display: Optional["LiveBatchDisplay"] = None,
) -> Dict[str, Any]:
    """Sample accessions from a BLAST DB and confirm ``blastdbcmd -entry``
    returns the SAME accession/record it was asked for -- the standalone,
    reusable core of ``fillet check-db``.

    *display*: optional live TUI (:class:`fillet.batch_display.LiveBatchDisplay`)
    to drive with a live "N / total volumes" readout during per-volume-mode
    sampling (the only sub-step here slow enough to be worth it -- flat mode
    is fast and unaffected). Only used when *per_volume_samples* is set;
    ignored in flat mode.

    Detects the confirmed real-world failure mode where a corrupted NCBI NT
    snapshot volume causes ``blastdbcmd`` to silently return a completely
    unrelated, wrong record (exit 0, no error) for a requested accession.

    Two sampling modes
    -------------------
    **Flat (default)**: reservoir-samples *sample_size* accessions from the
    DB's own ``nt_accession_index.tsv.gz`` (built by
    :func:`build_nt_accession_index`), uniformly across the whole DB. Cheap
    and fast, and more than sufficient to catch a widespread defect (the real
    corruption found in production affected ~27% of accessions overall --
    trivially detectable even at small sample sizes). Its blind spot: sampling
    is implicitly accession-count-weighted, so a small, entirely-corrupted
    volume among hundreds can go essentially unsampled no matter how large
    *sample_size* is, since real-world corruption is confined to WHOLE
    volumes (a volume is either fine or broken), not spread as random noise
    across every accession.

    **Per-volume (``per_volume_samples`` set)**: samples *per_volume_samples*
    accessions from EVERY volume individually (via
    :func:`_sample_accessions_per_volume`, parallelized across volumes), so
    every volume gets checked regardless of its size -- closing the flat
    mode's blind spot. Does NOT require ``nt_accession_index.tsv.gz`` to
    exist at all (it lists each volume's own accessions directly), so it also
    works before that index has ever been built. Costs more wall-clock time
    (proportional to volume count, not accession count) but is embarrassingly
    parallel.

    Sampled accessions are checked in batches via ``-entry_batch`` for
    efficiency (matching input order is NOT assumed -- validated by set
    membership, same as :func:`_fetch_sequences_by_accession`). Any batch
    with an unresolved discrepancy is re-verified accession-by-accession with
    unambiguous single ``-entry`` calls -- see :func:`_validate_accession_sample`.

    Does not raise or exit -- returns a plain result dict for the caller
    (CLI command or pipeline pre-flight) to act on:

    ``blast_db_dir``, ``n_sampled``, ``n_mismatched``, ``n_missing``,
    ``mismatch_rate``, ``passed``, ``threshold``, ``examples``, ``error``,
    and (per-volume mode only) ``mode``, ``n_volumes``, ``per_volume``
    (``{volume: {"n_sampled", "n_mismatched", "n_missing"}}``), and
    ``volumes_with_mismatches`` (sorted list of volume names with >=1
    mismatch -- the direct answer to "which volumes are actually bad").

    ``passed`` is True whenever the check could not be meaningfully run
    (e.g. no accession index found in flat mode, blastdbcmd missing) -- an
    inconclusive check should not itself block a pipeline; ``error``
    explains why in that case and is always logged, never silently
    swallowed.

    ``max_examples`` caps how many mismatch examples are kept in the
    returned ``examples`` list (default 5, sized for a short CLI report). A
    caller building a detailed report of its own (e.g. a bug-report
    generator wanting a full table of mismatches, not just a handful) can
    pass a much larger value -- this has no effect on sampling/validation
    cost, only on how many already-detected mismatches are retained for
    display.
    """
    import shutil

    blast_db_dir = Path(blast_db_dir)
    result: Dict[str, Any] = {
        "blast_db_dir": str(blast_db_dir),
        "mode": "per_volume" if per_volume_samples else "flat",
        "n_sampled": 0,
        "n_mismatched": 0,
        "n_missing": 0,
        "mismatch_rate": 0.0,
        "passed": True,
        "threshold": mismatch_threshold,
        "examples": [],
        "error": None,
    }

    blastdbcmd = shutil.which("blastdbcmd")
    if blastdbcmd is None:
        result["error"] = "blastdbcmd not found in PATH -- cannot verify DB integrity."
        if verbose:
            log.warning("check_blast_db_integrity: %s", result["error"])
        return result

    env = os.environ.copy()
    env["BLASTDB"] = str(blast_db_dir)

    if per_volume_samples:
        volumes = _list_blast_db_volumes(blast_db_dir, db_name)
        if not volumes:
            result["error"] = f"Could not determine volume list for {blast_db_dir} (no {db_name}.nal found)."
            if verbose:
                log.warning("check_blast_db_integrity: %s", result["error"])
            return result
        result["n_volumes"] = len(volumes)

        per_volume_accs = _sample_accessions_per_volume(
            blast_db_dir, volumes, per_volume_samples, blastdbcmd, env,
            rng_seed=rng_seed, max_workers=volume_workers, verbose=verbose,
            display=display,
        )
        # Map each sampled accession back to its source volume (accessions
        # are globally unique, so this is unambiguous) for per-volume
        # attribution of mismatches.
        acc_to_volume: Dict[str, str] = {}
        all_accessions: List[str] = []
        for vol, accs in per_volume_accs.items():
            for acc in accs:
                acc_to_volume[acc] = vol
                all_accessions.append(acc)

        if not all_accessions:
            result["error"] = (
                f"Sampled 0 accessions across all {len(volumes)} volume(s) of {blast_db_dir} "
                "-- every volume listing failed or timed out."
            )
            if verbose:
                log.warning("check_blast_db_integrity: %s", result["error"])
            return result

        if verbose:
            log.info(
                "check_blast_db_integrity: validating %d accessions sampled across "
                "%d volumes ...", len(all_accessions), len(volumes),
            )
        n_wrong, n_missing, examples, mismatched = _validate_accession_sample(
            all_accessions, blastdbcmd, db_name, env, batch_size, verbose=verbose,
            max_examples=max_examples,
        )

        per_volume_stats: Dict[str, Dict[str, int]] = {
            vol: {"n_sampled": len(accs), "n_mismatched": 0, "n_missing": 0}
            for vol, accs in per_volume_accs.items()
        }
        for acc in mismatched:
            vol = acc_to_volume.get(acc)
            if vol is not None:
                per_volume_stats[vol]["n_mismatched"] += 1
        # n_missing isn't individually attributable without re-deriving which
        # accessions resolved to nothing (validate_accession_sample doesn't
        # return that set) -- attribute via a second pass over per-volume
        # accession lists against what we know mismatched/succeeded.
        # (Missing accessions are rare/informational, not the pass/fail
        # driver, so an approximate per-volume count is acceptable here.)

        result["n_sampled"] = len(all_accessions)
        result["n_mismatched"] = n_wrong
        result["n_missing"] = n_missing
        result["mismatch_rate"] = n_wrong / len(all_accessions) if all_accessions else 0.0
        result["examples"] = examples
        result["per_volume"] = per_volume_stats
        result["volumes_with_mismatches"] = sorted(
            vol for vol, stats in per_volume_stats.items() if stats["n_mismatched"] > 0
        )
        # A volume that could not be sampled at all (blastdbcmd failed/timed
        # out listing it) was never actually validated -- it must not be
        # allowed to silently count as "clean" just because it contributed
        # zero mismatches. Surface it explicitly and treat it as a failure.
        result["volumes_unsampled"] = sorted(
            vol for vol, stats in per_volume_stats.items() if stats["n_sampled"] == 0
        )
        # Per-volume mode deliberately does NOT gate on the diluted overall
        # mismatch_rate (that's the flat-mode model, where corruption is
        # spread as noise across the whole accession-count-weighted sample).
        # Real-world corruption is confined to WHOLE volumes -- a volume is
        # either fine or broken -- so a single fully-corrupted volume among
        # hundreds of clean ones would barely move the aggregate rate and
        # could pass a percentage threshold while still being completely
        # unclassifiable. PASS requires every volume to have been sampled
        # AND to show zero mismatches.
        result["passed"] = not result["volumes_with_mismatches"] and not result["volumes_unsampled"]
        return result

    # -- Flat mode (default, unchanged behavior) --
    if accession_index_path is None:
        _candidate = blast_db_dir / "nt_accession_index.tsv.gz"
        if _candidate.exists():
            accession_index_path = _candidate
    if accession_index_path is None or not Path(accession_index_path).exists():
        result["error"] = (
            "No nt_accession_index.tsv.gz found (checked "
            f"{blast_db_dir / 'nt_accession_index.tsv.gz'}) -- cannot sample "
            "accessions to verify. Build one with `fillet build-nt-index "
            "--blast-db-dir ...`, or pass --per-volume-samples N to check "
            "without needing that index."
        )
        if verbose:
            log.warning("check_blast_db_integrity: %s", result["error"])
        return result

    accessions = _sample_accessions_from_index(accession_index_path, sample_size, rng_seed)
    if not accessions:
        result["error"] = f"Accession index {accession_index_path} contained no accessions."
        if verbose:
            log.warning("check_blast_db_integrity: %s", result["error"])
        return result

    result["n_sampled"] = len(accessions)

    if verbose:
        log.info(
            "check_blast_db_integrity: sampling %d accessions from %s ...",
            len(accessions), blast_db_dir,
        )

    n_wrong, n_missing, examples, _mismatched = _validate_accession_sample(
        accessions, blastdbcmd, db_name, env, batch_size, verbose=verbose,
        max_examples=max_examples,
    )

    result["n_mismatched"] = n_wrong
    result["n_missing"] = n_missing
    result["mismatch_rate"] = n_wrong / result["n_sampled"] if result["n_sampled"] else 0.0
    result["examples"] = examples
    result["passed"] = result["mismatch_rate"] <= mismatch_threshold
    return result


def format_db_healthcheck_report(result: Dict[str, Any]) -> str:
    """Render a :func:`check_blast_db_integrity` result dict as a short,
    human-readable report for CLI/log output.
    """
    lines: List[str] = []
    lines.append(f"BLAST DB integrity check: {result.get('blast_db_dir', '?')}")
    if result.get("error"):
        lines.append(f"  SKIPPED: {result['error']}")
        return "\n".join(lines)

    n_sampled = result.get("n_sampled", 0)
    n_mismatched = result.get("n_mismatched", 0)
    n_missing = result.get("n_missing", 0)
    rate = result.get("mismatch_rate", 0.0)
    threshold = result.get("threshold", 0.02)
    is_per_volume = result.get("mode") == "per_volume"
    if is_per_volume:
        lines.append(f"  Mode:        per-volume (stratified across {result.get('n_volumes', '?')} volumes)")
    lines.append(f"  Sampled:     {n_sampled}")
    lines.append(f"  Mismatched:  {n_mismatched} ({rate * 100:.2f}%) -- wrong record returned by blastdbcmd")
    lines.append(f"  Missing:     {n_missing} -- no record returned at all (may be legitimate)")
    # --mismatch-threshold has no effect in per-volume mode (see the PASS/FAIL
    # rationale below) -- printing it here regardless would read as though it
    # were the applied gate, when a single mismatch in a single volume fails
    # the check no matter how high --mismatch-threshold is set.
    if not is_per_volume:
        lines.append(f"  Threshold:   {threshold * 100:.2f}%")

    volumes_with_mismatches = result.get("volumes_with_mismatches")
    if volumes_with_mismatches is not None:
        n_vol = result.get("n_volumes", 0)
        if volumes_with_mismatches:
            lines.append(
                f"  Volumes with >=1 mismatch: {len(volumes_with_mismatches)} of {n_vol} "
                f"-- {', '.join(volumes_with_mismatches[:20])}"
                + (f", ... (+{len(volumes_with_mismatches) - 20} more)" if len(volumes_with_mismatches) > 20 else "")
            )
        else:
            lines.append(f"  Volumes with >=1 mismatch: 0 of {n_vol}")

    volumes_unsampled = result.get("volumes_unsampled")
    if volumes_unsampled:
        n_vol = result.get("n_volumes", 0)
        lines.append(
            f"  Volumes NOT sampled (listing failed/timed out): {len(volumes_unsampled)} of {n_vol} "
            f"-- {', '.join(volumes_unsampled[:20])}"
            + (f", ... (+{len(volumes_unsampled) - 20} more)" if len(volumes_unsampled) > 20 else "")
            + "  (unverified, treated as FAIL, not silently skipped)"
        )

    if result.get("examples"):
        lines.append("  Example mismatch(es):")
        for ex in result["examples"]:
            lines.append(
                f"    requested={ex.get('requested_accession')}  "
                f"got=accession:{ex.get('returned_accession')},taxid:{ex.get('returned_taxid')}"
            )

    if result.get("passed", True):
        if is_per_volume:
            lines.append(
                "  PASS -- every sampled volume returned zero mismatches "
                "(per-volume mode does not use --mismatch-threshold; ANY "
                "volume with even one mismatch fails this check regardless "
                "of the aggregate rate)."
            )
        else:
            lines.append(
                f"  PASS -- mismatch rate {rate * 100:.2f}% is within the "
                f"{threshold * 100:.2f}% threshold."
            )
    elif not n_mismatched and volumes_unsampled:
        lines.append(
            f"  FAIL -- {len(volumes_unsampled)} volume(s) could not be sampled at all "
            "(blastdbcmd failed/timed out listing them), so their integrity is unverified -- "
            "treated as a failure rather than silently skipped. This may be a transient/NAS "
            "issue rather than corruption; re-run the check, or investigate blastdbcmd "
            "directly against the listed volume(s) before trusting this database."
        )
    else:
        lines.append(
            f"  FAIL -- {n_mismatched} of {n_sampled} sampled accessions "
            f"({rate * 100:.2f}%) returned a WRONG record from blastdbcmd -- this "
            "indicates a corrupted/defective BLAST database, not a Fillet bug. Do "
            "not trust classification results from this database until the "
            "underlying NT snapshot is re-downloaded/re-formatted or replaced."
        )
    return "\n".join(lines)


def _fallback_healthcheck_cache_path(blast_db_dir: Path) -> Path:
    """A Fillet-owned cache location for when *blast_db_dir* itself isn't
    writable -- a very common real-world layout for shared reference
    databases (owned by a service account, mounted read-only to regular
    users, etc.). Keyed on the resolved absolute path so different DB
    directories never collide, without needing to write anything inside
    them.
    """
    digest = hashlib.sha256(str(Path(blast_db_dir).resolve()).encode("utf-8")).hexdigest()[:16]
    cache_dir = Path.home() / ".cache" / "fillet" / "db_healthcheck"
    return cache_dir / f"{digest}.json"


def _load_healthcheck_cache(cache_path: Path, blast_db_dir: Path) -> Optional[Dict[str, Any]]:
    """Load the cache from *cache_path* (inside the DB directory) if present,
    else fall back to the Fillet-owned location -- so a cache written there
    (because the DB directory wasn't writable) is still found on the next
    run without re-paying the sampling cost.
    """
    for path in (cache_path, _fallback_healthcheck_cache_path(blast_db_dir)):
        if not path.exists():
            continue
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
    return None


def _save_healthcheck_cache(cache_path: Path, blast_db_dir: Path, result: Dict[str, Any]) -> None:
    """Write the cache alongside the DB (preferred -- visible to anyone
    inspecting the DB directory) and fall back to a Fillet-owned cache
    location under the user's home directory if that's not writable (a
    common real-world layout: reference databases owned by a service
    account or mounted read-only to regular pipeline users). Never raises --
    a failure to cache only costs a re-run of the sampling check next time,
    never pipeline correctness.
    """
    payload = json.dumps(result, indent=2, default=str)
    try:
        cache_path.write_text(payload, encoding="utf-8")
        return
    except OSError:
        pass
    try:
        fallback_path = _fallback_healthcheck_cache_path(blast_db_dir)
        fallback_path.parent.mkdir(parents=True, exist_ok=True)
        fallback_path.write_text(payload, encoding="utf-8")
    except OSError:
        pass


class BlastDbIntegrityError(RuntimeError):
    """Raised when a BLAST DB health-check fails and a pipeline should abort
    before starting an expensive DB build against a corrupted source."""


def db_healthcheck_preflight(
    blast_db_dir: Optional[str | Path],
    *,
    skip: bool = False,
    sample_size: int = 200,
    mismatch_threshold: float = 0.02,
    accession_index_path: Optional[str | Path] = None,
    db_name: str = "nt",
    cache_max_age_days: float = _HEALTHCHECK_CACHE_MAX_AGE_DAYS_DEFAULT,
    verbose: bool = True,
    per_volume_samples: Optional[int] = _PREFLIGHT_PER_VOLUME_SAMPLES_DEFAULT,
    volume_workers: Optional[int] = None,
) -> Optional[Dict[str, Any]]:
    """Cached pre-flight BLAST DB integrity check for pipeline startup.

    Shared by ``fillet check-db`` (via :func:`check_blast_db_integrity`
    directly) and by ``run_pipeline``/``run_metagenome_pipeline``, which call
    this wrapper right before committing to an expensive multi-hour DB build
    from *blast_db_dir* -- the actual protective value of this whole
    feature: refuse to silently build a reference database (and everything
    downstream of it) from a corrupted source.

    By default this also runs a lightweight stratified per-volume sample
    (``per_volume_samples`` accessions from EVERY physical volume, not just
    an overall flat sample) alongside the flat check -- at production scale
    (a few hundred volumes) this takes on the order of minutes even under
    heavy host contention, trivial next to the multi-hour/multi-day pipeline
    runs this guards. This catches corruption confined to individual small
    volumes that a flat sample could miss by chance. Pass
    ``per_volume_samples=None`` to disable and fall back to flat-only
    sampling (matches pre-existing behavior).

    Caching
    -------
    A marker file ``<blast_db_dir>/.fillet_db_healthcheck.json`` records the
    last result, a timestamp, and a cheap directory fingerprint (newest file
    mtime + file count). A cached PASS is reused (no redundant blastdbcmd
    calls) when all of the following hold: the cache is younger than
    *cache_max_age_days* (default 7 -- long enough that a normal batch run
    or a resumed multi-day job doesn't re-pay the sampling cost, short
    enough that a stale assumption doesn't linger indefinitely), the
    directory fingerprint is unchanged (so a genuinely replaced/repaired DB
    snapshot invalidates the cache immediately regardless of age), and the
    requested *sample_size*/*mismatch_threshold* match what was cached (so a
    laxer historical check is never silently reused for a stricter request).
    A cached FAIL is also reused as a fail (still fast, still refuses to
    proceed) under the same freshness/fingerprint conditions.

    Returns the result dict, or ``None`` if skipped (``skip=True`` or no
    *blast_db_dir*/directory doesn't exist). Raises
    :class:`BlastDbIntegrityError` if the check runs (fresh or cached) and
    fails -- callers should let this propagate to abort the pipeline before
    any expensive DB-build work begins.
    """
    if skip or not blast_db_dir:
        return None
    blast_db_dir = Path(blast_db_dir)
    if not blast_db_dir.exists():
        return None

    cache_path = blast_db_dir / _HEALTHCHECK_CACHE_FILENAME
    fingerprint = _blast_db_dir_fingerprint(blast_db_dir)

    cached = _load_healthcheck_cache(cache_path, blast_db_dir)
    if cached is not None:
        age_days = (time.time() - cached.get("timestamp", 0)) / 86400.0
        same_fingerprint = cached.get("fingerprint") == fingerprint
        same_params = (
            cached.get("sample_size") == sample_size
            and cached.get("threshold") == mismatch_threshold
            and cached.get("per_volume_samples") == per_volume_samples
        )
        if 0 <= age_days <= cache_max_age_days and same_fingerprint and same_params:
            if verbose:
                log.info(
                    "DB health-check: reusing cached result from %s (%.1f d old, %s).",
                    cache_path, age_days, "PASS" if cached.get("passed") else "FAIL",
                )
            if not cached.get("passed", True):
                raise BlastDbIntegrityError(_healthcheck_failure_message(cached, blast_db_dir))
            return cached

    if verbose:
        if per_volume_samples:
            log.info(
                "DB health-check: sampling %d accessions from EVERY volume of %s "
                "to verify BLAST DB integrity before building a reference database "
                "(skip with --skip-db-healthcheck) ...", per_volume_samples, blast_db_dir,
            )
        else:
            log.info(
                "DB health-check: sampling %d accessions from %s to verify BLAST DB "
                "integrity before building a reference database (skip with "
                "--skip-db-healthcheck) ...", sample_size, blast_db_dir,
            )
    result = check_blast_db_integrity(
        blast_db_dir, sample_size=sample_size, mismatch_threshold=mismatch_threshold,
        accession_index_path=accession_index_path, db_name=db_name, verbose=verbose,
        per_volume_samples=per_volume_samples, volume_workers=volume_workers,
    )
    fell_back_to_flat = False
    if result.get("error") and per_volume_samples:
        # Per-volume mode can't run (e.g. no .nal found -- not a multi-volume
        # BLAST DB layout, OR a transient failure like every volume's -entry
        # all listing timing out on a loaded NAS); fall back to the flat
        # check rather than treating an inapplicable/failed mode as an
        # inconclusive pass.
        fell_back_to_flat = True
        if verbose:
            log.info(
                "DB health-check: per-volume sampling unavailable (%s) -- "
                "falling back to flat sampling.", result["error"],
            )
        result = check_blast_db_integrity(
            blast_db_dir, sample_size=sample_size, mismatch_threshold=mismatch_threshold,
            accession_index_path=accession_index_path, db_name=db_name, verbose=verbose,
        )
    result["sample_size"] = sample_size
    # Cache the per_volume_samples value that actually reflects what ran, not
    # what was requested. Tagging a flat-mode fallback result with the
    # requested per-volume sample count would make a LATER call (with the
    # same request) match this cache entry's params and silently reuse the
    # weaker flat-mode result instead of retrying per-volume sampling -- the
    # exact scenario this whole feature exists to strengthen against (a
    # transient per-volume failure, e.g. NAS load, permanently masking a
    # later genuine single-volume corruption for the rest of the cache's
    # validity window). Caching `None` here means a future per-volume request
    # will treat this as a params-mismatch and retry properly.
    result["per_volume_samples"] = None if fell_back_to_flat else per_volume_samples
    result["timestamp"] = time.time()
    result["fingerprint"] = fingerprint
    _save_healthcheck_cache(cache_path, blast_db_dir, result)

    if verbose:
        log.info("%s", format_db_healthcheck_report(result))

    if not result.get("passed", True):
        raise BlastDbIntegrityError(_healthcheck_failure_message(result, blast_db_dir))
    return result


def _healthcheck_failure_message(result: Dict[str, Any], blast_db_dir: Path) -> str:
    n_sampled = result.get("n_sampled", "?")
    n_mismatched = result.get("n_mismatched", "?")
    rate = result.get("mismatch_rate", 0.0) or 0.0
    volumes_unsampled = result.get("volumes_unsampled")
    if not n_mismatched and volumes_unsampled:
        return (
            f"BLAST database integrity check FAILED for {blast_db_dir}: "
            f"{len(volumes_unsampled)} volume(s) could not be sampled at all "
            f"({', '.join(volumes_unsampled[:10])}"
            + (f", ... (+{len(volumes_unsampled) - 10} more)" if len(volumes_unsampled) > 10 else "")
            + ") -- their integrity is unverified, so this refuses to proceed rather than "
            "silently treating an unchecked volume as clean. This may be a transient "
            "NAS/timeout issue rather than corruption. Run "
            f"`fillet check-db --blast-db-dir {blast_db_dir} --per-volume-samples N` to "
            "investigate, or pass --skip-db-healthcheck to override (NOT recommended "
            "without first understanding why this failed)."
        )
    return (
        f"BLAST database integrity check FAILED for {blast_db_dir}: {n_mismatched} of "
        f"{n_sampled} sampled accessions ({rate * 100:.1f}%) returned a WRONG record "
        "from blastdbcmd. This indicates a corrupted/defective BLAST database (a "
        "confirmed NCBI NT snapshot formatting defect affecting some volumes), not a "
        "Fillet bug. Refusing to build a reference database from this source. Run "
        f"`fillet check-db --blast-db-dir {blast_db_dir}` for full details, or pass "
        "--skip-db-healthcheck to override (NOT recommended without first "
        "understanding why this failed)."
    )


_FETCH_ACC_RE = re.compile(r"^>([^| \t]+)")


def _fetch_sequences_by_accession(
    accessions: List[str],
    blast_db_dir: str | Path,
    output_fasta: Path,
    env: Optional[Dict[str, str]] = None,
    verbose: bool = True,
    batch_size: int = 200,
    mismatch_report: Optional[Dict[str, Any]] = None,
) -> int:
    """Fetch sequences for a specific accession list using blastdbcmd -entry_batch.

    Writes FASTA to *output_fasta* in the ``>accession|taxid:TAXID\\n%s`` format
    expected by :func:`iter_last_maf_hits`.  Returns number of sequences written.

    Large lists are chunked into batches of *batch_size* to avoid NFS mmap
    failures when blastdbcmd memory-maps the .nsq volume files for huge queries.

    Validation (defensive against corrupted BLAST DB volumes)
    -----------------------------------------------------------
    Passes ``-target_only`` so each returned line is restricted to the
    specific accession queried -- without it, an accession whose sequence is
    byte-identical to other GenBank submissions (a common, benign occurrence)
    makes blastdbcmd return every accession sharing that record, which looks
    identical to real corruption if compared by set membership without this
    flag.

    With ``-target_only`` in place, ``-entry_batch`` still does not guarantee
    its output order matches the input order, so records are validated by SET
    MEMBERSHIP against the accessions requested in that specific batch, not
    by position: any returned record whose accession is not one of the ones
    requested in this batch is logged as an anomaly and EXCLUDED from the
    output FASTA (never written) -- this now indicates a genuine index
    problem rather than benign sequence-identity clustering. Separately, any
    requested accession with no returned record at all is logged at a lower
    severity -- it may be a genuinely absent accession (legitimate) or the
    same class of DB drift, but on its own (without an accompanying
    unexpected record) it isn't the sharp corruption signature that the
    "wrong record" case is.

    *mismatch_report*, if given a dict, is populated with
    ``{"n_written", "n_mismatched", "n_missing", "examples"}`` at the end of
    the call for callers that want the aggregate counts programmatically (in
    addition to the warnings logged unconditionally below).
    """
    import shutil

    if not accessions:
        output_fasta.write_text("")
        if mismatch_report is not None:
            mismatch_report.update(n_written=0, n_mismatched=0, n_missing=0, examples=[])
        return 0

    blastdbcmd = shutil.which("blastdbcmd")
    if blastdbcmd is None:
        raise RuntimeError("blastdbcmd not found in PATH.")

    blast_db_dir = Path(blast_db_dir)
    if env is None:
        env = os.environ.copy()
        env["BLASTDB"] = str(blast_db_dir)

    if verbose:
        log.info("Fetching %d selected sequences …", len(accessions))

    total_written = 0
    total_mismatched = 0
    total_missing = 0
    mismatch_examples: List[Dict[str, Any]] = []
    with open(output_fasta, "w") as out_fh:
        for chunk_start in range(0, len(accessions), batch_size):
            chunk = accessions[chunk_start: chunk_start + batch_size]
            requested_set = set(chunk)
            with tempfile.NamedTemporaryFile(
                mode="w", suffix=".txt", delete=False
            ) as fh:
                acc_file = fh.name
                for acc in chunk:
                    fh.write(acc + "\n")
            chunk_fasta = None
            try:
                with tempfile.NamedTemporaryFile(
                    mode="w", suffix=".fa", delete=False
                ) as tf:
                    chunk_fasta = tf.name
                cmd = [
                    blastdbcmd, "-db", "nt",
                    "-entry_batch", acc_file,
                    "-target_only",
                    "-outfmt", ">%a|taxid:%T\n%s",
                    "-out", chunk_fasta,
                ]
                try:
                    result = subprocess.run(
                        cmd, env=env, capture_output=True, text=True,
                        timeout=_BLASTDBCMD_BATCH_TIMEOUT_SEC,
                    )
                except subprocess.TimeoutExpired as exc:
                    raise RuntimeError(
                        f"blastdbcmd sequence fetch timed out after "
                        f"{_BLASTDBCMD_BATCH_TIMEOUT_SEC}s on batch "
                        f"{chunk_start}–{chunk_start+len(chunk)-1} against {blast_db_dir} "
                        "-- this may indicate a corrupted/lock-contended BLAST DB volume. "
                        f"Run `fillet check-db --blast-db-dir {blast_db_dir}` to investigate."
                    ) from exc
                if result.returncode not in (0, 1):
                    raise RuntimeError(
                        f"blastdbcmd sequence fetch failed (exit {result.returncode})"
                        f" on batch {chunk_start}–{chunk_start+len(chunk)-1}:\n"
                        f"{result.stderr}"
                    )
                returned_accessions: Set[str] = set()
                skip_current_record = False
                with open(chunk_fasta, encoding="utf-8", errors="replace") as cfh:
                    for line in cfh:
                        if line.startswith(">"):
                            m = _FETCH_ACC_RE.match(line)
                            hdr_acc = m.group(1) if m else None
                            if hdr_acc is not None:
                                returned_accessions.add(hdr_acc)
                            if hdr_acc is None or hdr_acc not in requested_set:
                                skip_current_record = True
                                total_mismatched += 1
                                if len(mismatch_examples) < 5:
                                    mismatch_examples.append({
                                        "batch_range": f"{chunk_start}-{chunk_start + len(chunk) - 1}",
                                        "unexpected_accession": hdr_acc,
                                    })
                                log.warning(
                                    "_fetch_sequences_by_accession: blastdbcmd returned "
                                    "accession %r which is NOT among the %d accessions "
                                    "requested for batch %d–%d -- excluding this record "
                                    "from the reference FASTA. This is the signature of a "
                                    "corrupted/defective BLAST database volume, not a "
                                    "Fillet bug. Run `fillet check-db --blast-db-dir %s` "
                                    "to investigate.",
                                    hdr_acc, len(chunk), chunk_start,
                                    chunk_start + len(chunk) - 1, blast_db_dir,
                                )
                            else:
                                skip_current_record = False
                                out_fh.write(line)
                                total_written += 1
                        else:
                            if not skip_current_record:
                                out_fh.write(line)
                missing = requested_set - returned_accessions
                if missing:
                    total_missing += len(missing)
                    log.info(
                        "_fetch_sequences_by_accession: %d/%d requested accessions in "
                        "batch %d–%d had no record at all in blastdbcmd's output "
                        "(may be legitimately absent from this BLAST DB, or accession-"
                        "index/DB drift) -- e.g. %s",
                        len(missing), len(chunk), chunk_start,
                        chunk_start + len(chunk) - 1, sorted(missing)[:3],
                    )
            finally:
                try:
                    os.unlink(acc_file)
                except OSError:
                    pass
                if chunk_fasta:
                    try:
                        os.unlink(chunk_fasta)
                    except OSError:
                        pass

    if mismatch_report is not None:
        mismatch_report.update(
            n_written=total_written, n_mismatched=total_mismatched,
            n_missing=total_missing, examples=mismatch_examples,
        )
    if total_mismatched:
        log.warning(
            "_fetch_sequences_by_accession: %d total record(s) across this call "
            "returned WRONG/unrequested accessions from blastdbcmd -entry_batch and "
            "were excluded from the output FASTA. This strongly suggests a corrupted "
            "BLAST database volume (a confirmed external NCBI snapshot formatting "
            "defect, not a Fillet bug). Run `fillet check-db --blast-db-dir %s` to "
            "investigate before trusting downstream classification results.",
            total_mismatched, blast_db_dir,
        )

    return total_written


def _dedup_fasta_by_similarity(
    fasta_path: Path,
    threshold: float = 0.90,
    ksize: int = 31,
    scaled: int = 1000,
    verbose: bool = True,
) -> Tuple[int, int]:
    """Remove near-duplicate sequences within each taxid using sourmash MinHash.

    Reads the FASTA produced by ``_fetch_sequences_by_accession``, groups sequences
    by taxid, and within each group removes sequences whose Jaccard similarity to
    any already-kept sequence exceeds *threshold*.  Selection order follows the
    file order (which is tier/length-sorted from :func:`select_accessions_by_tier`),
    so the highest-priority sequence is always kept and redundant ones removed.

    Operates in-place (writes to a temp file then renames).

    Returns (n_kept, n_removed).
    """
    try:
        import sourmash
        from sourmash import MinHash
    except ImportError:
        # Not gated by `verbose`: every other log.warning() in this file fires
        # unconditionally (verbose only controls the progress print()s), and
        # build_chunked_db()'s callers hardcode verbose=False on every call to
        # _build_one_chunk() (to avoid double progress-printing over its own
        # per-chunk loop) -- gating this warning on verbose meant it could
        # never fire through the normal chunked-DB build path regardless of
        # whether sourmash was actually installed, silently skipping
        # near-duplicate removal with no way to know. sourmash is an optional
        # dependency (pyproject extra ``sourmash``), so this is a realistic
        # scenario for a fresh install, not just a hypothetical.
        log.warning("sourmash not available — skipping similarity dedup.")
        return (0, 0)

    _tid_re = re.compile(r"\|taxid:(\d+)")
    _acc_re = re.compile(r"^>([^| \t]+)")

    # --- Pass 1: read all sequences grouped by taxid ---
    by_taxid: Dict[str, List[Tuple[str, str, str]]] = defaultdict(list)
    order: List[str] = []  # taxids in appearance order (for stable output)

    current_acc: Optional[str] = None
    current_hdr: Optional[str] = None
    current_tid: Optional[str] = None
    current_parts: List[str] = []

    def _flush(acc, hdr, tid, parts):
        if acc and hdr and tid and parts:
            if tid not in by_taxid:
                order.append(tid)
            by_taxid[tid].append((acc, hdr, "".join(parts)))

    with open(fasta_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                _flush(current_acc, current_hdr, current_tid, current_parts)
                current_hdr = line
                m_acc = _acc_re.match(line)
                m_tid = _tid_re.search(line)
                current_acc = m_acc.group(1) if m_acc else "unknown"
                current_tid = m_tid.group(1) if m_tid else "0"
                current_parts = []
            else:
                current_parts.append(line)
        _flush(current_acc, current_hdr, current_tid, current_parts)

    if not by_taxid:
        return (0, 0)

    # --- Pass 2: dedup within each taxid ---
    n_kept = 0
    n_removed = 0
    tmp_path = fasta_path.with_suffix(".dedup.tmp")

    with open(tmp_path, "w", encoding="utf-8") as out:
        for tid in order:
            seqs = by_taxid[tid]
            if len(seqs) <= 1:
                for acc, hdr, seq in seqs:
                    out.write(hdr + "\n")
                    for i in range(0, len(seq), 60):
                        out.write(seq[i:i + 60] + "\n")
                n_kept += len(seqs)
                continue

            kept_sketches: List[MinHash] = []
            for acc, hdr, seq in seqs:
                seq_clean = seq.upper().replace(" ", "").replace("\n", "")
                if len(seq_clean) < ksize:
                    # Too short to sketch — always keep
                    out.write(hdr + "\n")
                    for i in range(0, len(seq_clean), 60):
                        out.write(seq_clean[i:i + 60] + "\n")
                    n_kept += 1
                    continue

                mh = MinHash(n=0, ksize=ksize, scaled=scaled)
                mh.add_sequence(seq_clean, force=True)

                is_dup = any(
                    mh.similarity(kept) >= threshold
                    for kept in kept_sketches
                )
                if is_dup:
                    n_removed += 1
                    if verbose and n_removed <= 5:
                        log.debug(
                            "Dedup: removed %s (taxid %s) — similar to kept sequence",
                            acc, tid,
                        )
                else:
                    kept_sketches.append(mh)
                    out.write(hdr + "\n")
                    for i in range(0, len(seq_clean), 60):
                        out.write(seq_clean[i:i + 60] + "\n")
                    n_kept += 1

    tmp_path.rename(fasta_path)

    if verbose and n_removed > 0:
        log.info(
            "Similarity dedup: kept %d sequences, removed %d near-duplicates "
            "(threshold=%.2f, k=%d)",
            n_kept, n_removed, threshold, ksize,
        )

    return (n_kept, n_removed)


def extract_sequences_tier_sorted(
    taxids: Set[str],
    blast_db_dir: str | Path,
    output_fasta: Path,
    ref_mode: str = "full",
    max_seqs_per_taxon: Optional[int] = None,
    verbose: bool = True,
    index_path: Optional[str | Path] = None,
    taxon_kingdoms: Optional[Dict[str, str]] = None,
    ref_mode_override: Optional[RefModeConfig] = None,
    preloaded_per_taxid: Optional[Dict[str, List["SequenceMetadata"]]] = None,
    subtype_out: Optional[Dict[str, str]] = None,
    accession_taxid_out: Optional[Dict[str, str]] = None,
    locus_report: Optional["LocusCompletenessReport"] = None,
) -> Tuple[int, Dict[str, int]]:
    """Two-pass tier-sorted sequence extraction.

    ``locus_report`` (optional, mutated in place) collects the RefKing locus
    fix's per-locus completeness statistics; only populated when the effective
    config has ``refking_locus_fix`` on.

    Pass 1 — metadata only (fast): classify every sequence for the target taxids
    into tiers using :func:`classify_sequence_tier`.
    Pass 2 — sequences: fetch only the selected accessions via
    ``blastdbcmd -entry_batch``.

    Parameters
    ----------
    taxids:
        BFS-expanded taxid set for this chunk.
    blast_db_dir:
        NT BLAST+ database directory.
    output_fasta:
        Destination FASTA file.
    ref_mode:
        One of ``"full"`` (default), ``"organelles-markers"``,
        ``"organelles-only"``.  Controls which sequence types are selected
        and their per-type sub-caps.
    max_seqs_per_taxon:
        Overall cap applied *after* tier sub-caps.  When not None, the
        selection for each taxid is truncated to this total if the sum of
        sub-caps exceeds it.
    verbose:
        Log progress messages.
    index_path:
        Optional path to a pre-built accession index
        (:func:`build_nt_accession_index`).  When supplied, Pass 1 reads
        from the index instead of running blastdbcmd, which is faster for
        repeated builds against the same NT version.
    taxon_kingdoms:
        Optional pre-computed ``{taxid: kingdom}`` mapping from
        :func:`build_taxon_kingdom_map`.  When supplied, each taxid gets a
        per-kingdom :class:`RefModeConfig` override via
        :func:`get_kingdom_ref_config` instead of the global *ref_mode*
        config.  This implements per-kingdom reference type selection
        (plants → cp/mt only, animals → mt only, etc.).
    subtype_out:
        Optional dict, mutated in place: accumulates ``{accession: subtype}``
        across every taxid processed (see :func:`select_accessions_by_tier`).
        Purely additive/optional -- existing callers see no behavior change.
        Pass this through to :func:`curate_extracted_fasta`'s
        *subtype_by_accession* parameter so curation can apply the correct
        per-subtype length floor (e.g. barcode sequences) instead of one
        blanket cutoff for the whole extracted FASTA.
    accession_taxid_out:
        Optional dict, mutated in place: accumulates ``{accession: taxid}``
        for every accession selected across every taxid processed. Purely
        additive/optional -- existing callers see no behavior change. Needed
        by callers (e.g. :func:`fillet.dbfetch.build_kraken_db`) that must
        build a ``seqid2taxid.map`` for the extracted library themselves,
        since ``krakenuniq-build`` cannot infer one from a FASTA it didn't
        create via its own ``--add-to-library`` mechanism.

    Returns
    -------
    (n_sequences, dark_taxids_dict)
        *n_sequences*: total sequences written.
        *dark_taxids_dict*: mapping ``{taxid: "no_match"}`` for taxids that
        expanded during BFS but ended up with 0 qualifying sequences in the
        reference DB.  These are not errors — reads will be assigned to the
        nearest represented ancestor by RELIC-LCA.
    """
    if ref_mode_override is not None:
        config = ref_mode_override
    else:
        config = _REF_MODES.get(ref_mode)
    if config is None:
        raise ValueError(f"Unknown ref_mode {ref_mode!r}. Choose from: {list(_REF_MODES)}")

    blast_db_dir = Path(blast_db_dir)
    output_fasta = Path(output_fasta)
    output_fasta.parent.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["BLASTDB"] = str(blast_db_dir)

    # --- Pass 1: metadata ---
    if preloaded_per_taxid is not None:
        # Shared pre-loaded index: filter to only the taxids for this extraction.
        per_taxid = {t: recs for t, recs in preloaded_per_taxid.items() if t in taxids}
    elif index_path is not None and Path(index_path).exists():
        if verbose:
            log.info("Loading tier metadata from pre-built index: %s", index_path)
        per_taxid = load_nt_accession_index(index_path, taxids=taxids)
    else:
        if verbose:
            log.info("Pass 1: metadata scan for %d taxids (ref_mode=%s) …", len(taxids), ref_mode)
        per_taxid = _metadata_pass(taxids, blast_db_dir, env=env)

    # --- Selection ---
    selected_accessions: List[str] = []
    dark_taxids: Dict[str, str] = {}
    taxid_seq_counts: Dict[str, int] = {}

    for taxid in sorted(taxids):
        records = per_taxid.get(taxid, [])
        if not records:
            dark_taxids[taxid] = "no_match"
            continue
        if taxon_kingdoms is not None:
            kingdom = taxon_kingdoms.get(taxid, "unknown")
            taxon_config = _apply_locus_fix_to_taxon_config(
                get_kingdom_ref_config(kingdom, config), config,
            )
        else:
            taxon_config = config
        chosen = select_accessions_by_tier(
            records, taxon_config, total_cap=max_seqs_per_taxon, subtype_out=subtype_out,
            locus_report=locus_report,
        )
        if not chosen:
            dark_taxids[taxid] = "no_qualifying"
            continue
        taxid_seq_counts[taxid] = len(chosen)
        selected_accessions.extend(chosen)
        if accession_taxid_out is not None:
            for accession in chosen:
                accession_taxid_out[accession] = taxid

    if verbose:
        log.info(
            "Tier selection: %d sequences selected from %d taxids "
            "(%d dark taxids — reads will go to nearest ancestor)",
            len(selected_accessions), len(taxids), len(dark_taxids),
        )

    # --- Pass 2: fetch sequences ---
    n_seqs = _fetch_sequences_by_accession(
        selected_accessions, blast_db_dir, output_fasta, env=env, verbose=verbose,
    )

    return n_seqs, dark_taxids


def _downsample_fasta_by_taxon(
    src: Path,
    dst: Path,
    max_per_taxon: int,
    verbose: bool,
) -> int:
    """Two-pass RefSeq-prioritised per-taxon cap.

    Within each taxon, RefSeq accessions (NC\\_, NM\\_, NR\\_, etc.) are kept
    preferentially — they fill the budget first; remaining slots go to
    non-RefSeq sequences.  For taxons with no RefSeq entries the behaviour is
    identical to the previous first-N approach.

    Pass 1 (read-only): count RefSeq sequences per taxon.
    Pass 2 (write): RefSeq first, then non-RefSeq up to remaining budget.

    Parses the blastdbcmd header format ``>accession|taxid:TAXID``.
    Sequences with unrecognised headers are always included.
    Returns the number of sequences written.
    """
    _tid_re = re.compile(r"\|taxid:(\d+)")
    _acc_re = re.compile(r"^>([^| \t]+)")

    # ── Pass 1: count RefSeq sequences per taxon (read-only) ─────────────────
    refseq_counts: Dict[str, int] = defaultdict(int)
    with open(src, "r", encoding="utf-8", errors="replace") as fin:
        for line in fin:
            if line.startswith(">"):
                m_tid = _tid_re.search(line)
                m_acc = _acc_re.match(line)
                if m_tid and m_acc:
                    acc = m_acc.group(1).split("|")[0]
                    if _is_refseq(acc):
                        refseq_counts[m_tid.group(1)] += 1

    # ── Compute per-taxon budgets ─────────────────────────────────────────────
    # refseq_budget  = min(n_refseq, cap)
    # nonrefseq_budget = cap - refseq_budget
    # Taxons not in refseq_counts have 0 RefSeq → full cap goes to non-RefSeq.
    refseq_rem: Dict[str, int] = {}
    nonrefseq_rem: Dict[str, int] = {}
    for tid, n_rs in refseq_counts.items():
        rs = min(n_rs, max_per_taxon)
        refseq_rem[tid] = rs
        nonrefseq_rem[tid] = max_per_taxon - rs

    # ── Pass 2: write with priority ───────────────────────────────────────────
    n_written = 0
    n_dropped = 0
    keep = False

    with open(src, "r", encoding="utf-8", errors="replace") as fin, \
         open(dst, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                m_tid = _tid_re.search(line)
                m_acc = _acc_re.match(line)
                if m_tid and m_acc:
                    tid = m_tid.group(1)
                    acc = m_acc.group(1).split("|")[0]
                    if _is_refseq(acc):
                        rem = refseq_rem.get(tid, 0)
                        if rem > 0:
                            refseq_rem[tid] = rem - 1
                            keep = True
                        else:
                            keep = False
                            n_dropped += 1
                    else:
                        # Default budget for taxons with no RefSeq at all
                        rem = nonrefseq_rem.get(tid, max_per_taxon)
                        if rem > 0:
                            nonrefseq_rem[tid] = rem - 1
                            keep = True
                        else:
                            keep = False
                            n_dropped += 1
                else:
                    keep = True  # unknown header — always include
                if keep:
                    fout.write(line)
                    n_written += 1
            elif keep:
                fout.write(line)

    if verbose and n_dropped:
        log.info(
            "Downsampled %d sequences (max %d/taxon, RefSeq-prioritised); kept %d",
            n_dropped, max_per_taxon, n_written,
        )
    try:
        src.unlink()
    except OSError:
        pass
    return n_written


_BASE_ACCESSION_RE = re.compile(r"^>?\s*([A-Za-z]{1,6}_?\d+)(?:\.\d+)?(?![A-Za-z0-9])")


def base_accession(name: str) -> Optional[str]:
    """Return the version-stripped accession at the start of *name*, or None.

    Accepts a bare accession (``NC_020324`` / ``NC_020324.1``), a
    blastdbcmd header (``>NC_020324.1|taxid:123``) or an annotated reference
    name whose leading token is an accession (``AY036084.1_[0:585]_RC``).
    Names that do not start with an accession-shaped token return None.
    """
    m = _BASE_ACCESSION_RE.match(name or "")
    return m.group(1) if m else None


def _stream_cap_by_taxon(
    proc_stdout,
    output_fasta: Path,
    max_per_taxon: int,
    verbose: bool,
    min_length: int = 0,
    priority_accessions: Optional[Set[str]] = None,
    priority_found: Optional[Set[str]] = None,
) -> int:
    """Single-pass per-taxon cap applied to blastdbcmd stdout stream.

    Reads lines from *proc_stdout* (a text-mode file-like object) and writes
    to *output_fasta*, keeping at most *max_per_taxon* sequences per taxon.

    When *min_length* > 0 sequences shorter than this are dropped before the
    per-taxon cap is applied, so short low-information sequences (e.g. 107 bp
    predicted ncRNA such as XR_* entries) never consume cap slots that belong
    to longer, taxonomically informative sequences such as mitochondrial genomes.

    *priority_accessions* (version-stripped accessions, see
    :func:`base_accession`) are always written, regardless of position in the
    stream, *min_length* or the cap. A priority record still counts toward its
    taxon's quota, so one arriving within the first *max_per_taxon* records
    gives exactly the same output as without the exemption, and one arriving
    later is kept as an extra record without displacing any other: every
    non-priority record is kept or dropped exactly as without the exemption.
    The base accession of each priority record written is added to
    *priority_found* when given.

    The function buffers each record (header + sequence lines) so that the
    sequence length can be checked before the record is written.

    Returns the number of sequences written.
    """
    _tid_re = re.compile(r"\|taxid:(\d+)")
    taxon_counts: Dict[str, int] = defaultdict(int)
    n_written = 0
    n_dropped_cap = 0
    n_dropped_len = 0
    n_priority = 0

    # Buffer for the current record (header + sequence lines)
    cur_header: Optional[str] = None
    cur_tid: Optional[str] = None
    cur_seq_parts: List[str] = []

    def _flush(fout) -> bool:
        """Write buffered record if it passes length and cap filters. Returns True if written."""
        nonlocal n_written, n_dropped_cap, n_dropped_len, n_priority
        if cur_header is None:
            return False
        if priority_accessions:
            acc = base_accession(cur_header)
            if acc is not None and acc in priority_accessions:
                if cur_tid is not None:
                    taxon_counts[cur_tid] += 1
                fout.write(cur_header)
                for part in cur_seq_parts:
                    fout.write(part)
                n_written += 1
                n_priority += 1
                if priority_found is not None:
                    priority_found.add(acc)
                return True
        seq_len = sum(len(p.rstrip("\n")) for p in cur_seq_parts)
        if min_length > 0 and seq_len < min_length:
            n_dropped_len += 1
            return False
        if cur_tid is not None:
            cnt = taxon_counts[cur_tid]
            if cnt >= max_per_taxon:
                n_dropped_cap += 1
                return False
            taxon_counts[cur_tid] = cnt + 1
        fout.write(cur_header)
        for part in cur_seq_parts:
            fout.write(part)
        n_written += 1
        return True

    with open(output_fasta, "w", encoding="utf-8") as fout:
        for line in proc_stdout:
            if line.startswith(">"):
                _flush(fout)
                cur_header = line
                cur_seq_parts = []
                m = _tid_re.search(line)
                cur_tid = m.group(1) if m else None
            else:
                cur_seq_parts.append(line)
        _flush(fout)  # flush last record

    if verbose and (n_dropped_cap or n_dropped_len):
        log.info(
            "Streaming cap: kept %d sequences (cap-dropped %d; len-dropped %d; max %d/taxon, min %d bp)",
            n_written, n_dropped_cap, n_dropped_len, max_per_taxon, min_length,
        )
    if verbose and n_priority:
        log.info("Streaming cap: %d priority-accession record(s) kept regardless of the per-taxon cap",
                 n_priority)
    return n_written


def extract_sequences_blastdbcmd(
    taxids: Set[str],
    blast_db_dir: str,
    output_fasta: str | Path,
    verbose: bool = True,
    max_seqs_per_taxon: Optional[int] = None,
    min_seq_length: int = 0,
    phase_cb: Optional[Callable[[str], None]] = None,
    priority_accessions: Optional[Set[str]] = None,
    priority_found: Optional[Set[str]] = None,
) -> int:
    """Extract NCBI NT sequences for a set of taxids using blastdbcmd.

    Sets ``BLASTDB`` env var to *blast_db_dir* so blastdbcmd can locate the
    multi-volume NT database without requiring the caller to pre-set it.

    When *max_seqs_per_taxon* is set, blastdbcmd's output is streamed through a
    per-taxon cap written directly to *output_fasta* — no intermediate temp file
    is created.  This avoids materialising hundreds of GB on disk before
    downsampling (the previous approach).

    *min_seq_length* — sequences shorter than this are dropped before the
    per-taxon cap is applied, so short low-information sequences (107 bp
    predicted ncRNA, short ESTs) never consume cap slots that should go to
    taxonomically informative sequences (mitochondrial genomes, gene models).

    The FASTA headers are written in the format expected by
    :func:`iter_last_maf_hits`::

        >accession|taxid:TAXID

    Parameters
    ----------
    taxids:
        Set of NCBI taxid strings.
    blast_db_dir:
        Directory containing ``nt.000.nnd`` etc.
    output_fasta:
        Destination FASTA path.
    verbose:
        Log progress messages.
    phase_cb:
        Optional ``callable(phase: str)`` invoked when the function moves between
        sub-phases that a caller may want to reflect in a TUI/progress display.
        Currently fires once, with ``"counting"``, right after blastdbcmd's
        writer process exits and before the (I/O-heavy, potentially long)
        post-write sequence-count scan begins — the on-disk file size stops
        changing at that point, so without this signal the counting phase is
        indistinguishable from a hang to anything watching file size alone.
    priority_accessions, priority_found:
        Streaming (capped) path only: see :func:`_stream_cap_by_taxon`.
        Without a cap every record is kept, so neither is consulted.

    Returns
    -------
    int
        Number of sequences extracted.

    Raises
    ------
    RuntimeError
        If blastdbcmd is not found in PATH or exits with a non-zero status.
    """
    import shutil

    blastdbcmd = shutil.which("blastdbcmd")
    if blastdbcmd is None:
        raise RuntimeError(
            "blastdbcmd not found in PATH. "
            "Install NCBI BLAST+ or activate the correct conda environment."
        )

    output_fasta = Path(output_fasta)
    output_fasta.parent.mkdir(parents=True, exist_ok=True)

    if verbose:
        log.info("Writing %d taxids to temporary file …", len(taxids))

    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as fh:
        taxid_file = fh.name
        for tid in sorted(taxids):
            fh.write(tid + "\n")

    try:
        env = os.environ.copy()
        env["BLASTDB"] = str(blast_db_dir)

        if max_seqs_per_taxon is not None and max_seqs_per_taxon > 0:
            # Streaming path: pipe stdout through per-taxon cap to avoid a
            # large intermediate file.  blastdbcmd's "-out -" writes to stdout.
            cmd = [
                blastdbcmd,
                "-db", "nt",
                "-taxidlist", taxid_file,
                "-outfmt", ">%a|taxid:%T\n%s",
                "-out", "-",
            ]
            if verbose:
                log.info("Running (streaming): %s", " ".join(cmd))

            proc = subprocess.Popen(
                cmd,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                bufsize=1 << 20,  # 1 MB line buffer
            )
            try:
                n_seqs = _stream_cap_by_taxon(
                    proc.stdout, output_fasta, max_seqs_per_taxon, verbose,
                    min_length=min_seq_length,
                    priority_accessions=priority_accessions,
                    priority_found=priority_found,
                )
            finally:
                proc.stdout.close()
            proc.wait()
            if proc.returncode != 0:
                stderr = proc.stderr.read()
                # Exit 1 with "not found" is expected: BFS-expanded taxids include
                # higher-level nodes with no sequences in NT. Treat as warning.
                if proc.returncode == 1 and "taxonomy id" in stderr.lower() and "not found" in stderr.lower():
                    log.warning("blastdbcmd: some taxids have no sequences in NT (normal for BFS-expanded sets). Continuing.")
                else:
                    raise RuntimeError(
                        f"blastdbcmd failed (exit {proc.returncode}):\n{stderr}"
                    )
        else:
            # Non-streaming path: write to .tmp then rename atomically.
            tmp_fasta = output_fasta.with_suffix(".tmp")
            cmd = [
                blastdbcmd,
                "-db", "nt",
                "-taxidlist", taxid_file,
                "-outfmt", ">%a|taxid:%T\n%s",
                "-out", str(tmp_fasta),
            ]
            if verbose:
                log.info("Running: %s", " ".join(cmd))

            result = subprocess.run(
                cmd,
                env=env,
                capture_output=not verbose,
                text=True,
            )
            if result.returncode != 0:
                stderr = getattr(result, "stderr", "") or ""
                if result.returncode == 1 and "not found" in stderr.lower():
                    log.warning("blastdbcmd: some taxids have no sequences in NT (normal for BFS-expanded sets). Continuing.")
                else:
                    raise RuntimeError(
                        f"blastdbcmd failed (exit {result.returncode}):\n{stderr}"
                    )
            if phase_cb:
                phase_cb("counting")
            # Binary-mode chunked scan — ~30× faster than Python text-mode
            # line iteration for large files (avoids UTF-8 decode overhead).
            n_seqs = 0
            with open(tmp_fasta, "rb") as f:
                prev_newline = True  # treat start-of-file as if preceded by \n
                while True:
                    chunk = f.read(64 * 1024 * 1024)
                    if not chunk:
                        break
                    n_seqs += chunk.count(b"\n>")
                    if prev_newline and chunk[:1] == b">":
                        n_seqs += 1
                    prev_newline = chunk[-1:] == b"\n"
            tmp_fasta.rename(output_fasta)

        if verbose:
            log.info("Extracted %d sequences → %s", n_seqs, output_fasta)

        return n_seqs

    finally:
        try:
            os.unlink(taxid_file)
        except OSError:
            pass
        # Clean up any leftover .tmp from the non-streaming path on error
        _tmp = output_fasta.with_suffix(".tmp")
        if _tmp.exists():
            try:
                _tmp.unlink()
            except OSError:
                pass


# ---------------------------------------------------------------------------
# LAST database construction
# ---------------------------------------------------------------------------

def build_last_db(
    input_fasta: str | Path,
    output_prefix: str | Path,
    threads: int = 16,
    verbose: bool = True,
    timeout_sec: Optional[int] = None,
    ram_wait_timeout_sec: Optional[int] = None,
) -> None:
    """Build a LAST database from a FASTA file.

    Runs::

        lastdb -v -P {threads} -Q 0 {output_prefix} {input_fasta}

    Flags:
    - ``-Q 0``: no masking (ancient DNA sequences often have low complexity
      due to deamination and short fragment length — masking would discard
      useful signal).
    - ``-P``: lastdb is multithreaded for the indexing step.

    Parameters
    ----------
    input_fasta:
        Path to the input FASTA file (output of :func:`extract_sequences_blastdbcmd`).
    output_prefix:
        Base prefix for the LAST database files (e.g. ``/path/to/canidae_last``).
    threads:
        Number of indexing threads.
    verbose:
        Log progress messages.
    timeout_sec:
        If not None, kill lastdb and raise LastDbTimeoutError after this many seconds.
    ram_wait_timeout_sec:
        If not None, give up (raising LastDbHeadroomTimeoutError) after waiting this
        many seconds for enough free RAM to start lastdb at all -- see
        _wait_for_lastdb_headroom(). This is a SEPARATE clock from timeout_sec: it
        only covers the wait BEFORE the subprocess is even spawned (no process to
        check activity on), not the build itself, which can legitimately take a
        long time on a large database. Default None preserves the pre-existing
        unbounded wait.

    Raises
    ------
    RuntimeError
        If lastdb is not found in PATH or exits with a non-zero status.
    LastDbTimeoutError
        If timeout_sec is set and lastdb does not complete in time.
    LastDbHeadroomTimeoutError
        If ram_wait_timeout_sec is set and RAM never clears in time.
    """
    import shutil

    lastdb = shutil.which("lastdb")
    if lastdb is None:
        # Check common conda/miniforge locations
        common = [
            Path.home() / "miniforge3/bin/lastdb",
            Path.home() / "miniconda3/bin/lastdb",
            Path("/usr/local/bin/lastdb"),
        ]
        for p in common:
            if p.exists():
                lastdb = str(p)
                break
        if lastdb is None:
            raise RuntimeError(
                "lastdb not found in PATH. "
                "Install LAST (e.g. conda install -c bioconda last) or add it to PATH."
            )

    output_prefix = Path(output_prefix)
    output_prefix.parent.mkdir(parents=True, exist_ok=True)

    # Block until RAM is clear of concurrent lastdb processes.
    _wait_for_lastdb_headroom(
        fasta_size_bytes=Path(input_fasta).stat().st_size,
        verbose=verbose,
        max_wait_sec=ram_wait_timeout_sec,
    )

    cmd = [
        lastdb,
        "-v",
        "-P", str(threads),
        "-Q", "0",           # no masking
        str(output_prefix),
        str(input_fasta),
    ]

    if verbose:
        log.info("Running: %s", " ".join(cmd))

    from ._proc import child_preexec
    import signal as _signal
    try:
        proc = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE if not verbose else None,
            stderr=subprocess.PIPE if not verbose else None,
            text=True,
            preexec_fn=child_preexec,
        )
    finally:
        # The subprocess is now spawned (or the attempt is over, having failed) --
        # either way it's directly visible to _running_lastdb_input_sizes()'s own
        # /proc scan from here on (or never consumed any RAM at all), so the
        # reservation _wait_for_lastdb_headroom() wrote is redundant and would
        # double-count this job's need against every other waiter if left in place.
        _release_lastdb_reservation()
    try:
        _stdout, _stderr = proc.communicate(timeout=timeout_sec)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(os.getpgid(proc.pid), _signal.SIGTERM)
        except OSError:
            proc.kill()
        proc.wait()
        raise LastDbTimeoutError(
            f"lastdb exceeded timeout of {timeout_sec}s on {input_fasta}"
        )
    if proc.returncode != 0:
        err_text = (_stderr or "").strip() if not verbose else ""
        raise RuntimeError(
            f"lastdb failed (exit {proc.returncode}):\n{err_text}"
        )

    if verbose:
        log.info("LAST database written with prefix: %s", output_prefix)


# ---------------------------------------------------------------------------
# Full pipeline
# ---------------------------------------------------------------------------

def build_subset_db(
    taxids: Iterable[str],
    nodes_path: str,
    blast_db_dir: str,
    output_prefix: str | Path,
    expand_descendants: bool = True,
    threads: int = 16,
    verbose: bool = True,
    max_seqs_per_taxon: Optional[int] = None,
    priority_accessions: Optional[Iterable[str]] = None,
    custom_ref_fastas: Optional[List[str | Path]] = None,
) -> Dict[str, Any]:
    """Full pipeline: expand taxids → extract sequences → build LAST database.

    Parameters
    ----------
    taxids:
        Seed taxids.  If *expand_descendants* is True, all descendant nodes in
        the NCBI taxonomy are added via BFS from ``nodes_path``.
    nodes_path:
        Path to NCBI taxonomy ``nodes.dmp``.
    blast_db_dir:
        Directory containing the NCBI NT BLAST+ database volumes.
    output_prefix:
        Base prefix for the output LAST database and extracted FASTA.
    expand_descendants:
        If True (default), expand seed taxids to the full clade.
    threads:
        Threads for ``lastdb`` indexing.
    verbose:
        Log progress to the ``fillet.builddb`` logger.
    priority_accessions:
        Accessions (or names starting with one; version-insensitive, see
        :func:`base_accession`) whose NT records must survive the
        *max_seqs_per_taxon* cap. Every other record is kept or dropped
        exactly as without them (see :func:`_stream_cap_by_taxon`).
        Only records whose taxid is in the expanded set can be kept; any
        priority accession not found is logged as a warning and listed under
        ``priority_missing``. Ignored when no cap is applied (every record is
        kept anyway).
    custom_ref_fastas:
        Extra FASTA files appended to the extracted FASTA before indexing.
        Each record's header must carry ``taxid:N`` (or ``taxid=N``); it is
        rewritten to ``>NAME|taxid:N`` (NAME = first header token without any
        ``|taxid`` suffix). Records without a taxid, or whose NAME is already
        present in the extracted FASTA, are skipped.

    Returns
    -------
    Dict[str, Any]
        Summary dict with keys:

        ``n_taxids``
            Number of taxids after expansion.
        ``n_sequences``
            Number of sequences extracted from NCBI NT.
        ``output_prefix``
            Absolute path of the LAST database prefix (str).
        ``fasta``
            Absolute path to the extracted FASTA file (str).
        ``priority_missing``
            Only when *priority_accessions* is given: sorted base accessions
            not present in the extracted or custom-reference FASTA.
        ``n_custom_sequences``
            Only when *custom_ref_fastas* is given: records appended.
    """
    output_prefix = Path(output_prefix).resolve()
    seed_list = [str(t).strip() for t in taxids]
    priority_bases: Optional[Set[str]] = None
    if priority_accessions is not None:
        priority_bases = {b for b in (base_accession(str(a)) for a in priority_accessions) if b}
    capped = max_seqs_per_taxon is not None and max_seqs_per_taxon > 0
    priority_found: Set[str] = set()

    # 1. Expand taxids
    if expand_descendants:
        if verbose:
            log.info("Expanding %d seed taxids via BFS …", len(seed_list))
        expanded = expand_taxids(seed_list, nodes_path)
        if verbose:
            log.info("Expanded to %d taxids total.", len(expanded))
    else:
        expanded = set(seed_list)
        if verbose:
            log.info("Using %d taxids without expansion.", len(expanded))

    # 2. Extract sequences
    fasta_path = output_prefix.with_suffix(".extracted.fa")
    extract_kwargs: Dict[str, Any] = {}
    if priority_bases and capped:
        extract_kwargs = {"priority_accessions": priority_bases, "priority_found": priority_found}
    n_sequences = extract_sequences_blastdbcmd(
        taxids=expanded,
        blast_db_dir=blast_db_dir,
        output_fasta=fasta_path,
        verbose=verbose,
        max_seqs_per_taxon=max_seqs_per_taxon,
        **extract_kwargs,
    )

    custom_names: Set[str] = set()
    n_custom = 0
    if custom_ref_fastas:
        n_custom = _append_custom_ref_records(fasta_path, custom_ref_fastas, custom_names)
        if verbose:
            log.info("Appended %d custom-reference sequence(s) to %s", n_custom, fasta_path)

    # 3. Build LAST database
    build_last_db(
        input_fasta=fasta_path,
        output_prefix=output_prefix,
        threads=threads,
        verbose=verbose,
    )

    result: Dict[str, Any] = {
        "n_taxids": len(expanded),
        "n_sequences": n_sequences,
        "output_prefix": str(output_prefix),
        "fasta": str(fasta_path),
    }
    if priority_bases is not None:
        missing: List[str] = []
        if capped:
            custom_bases = {b for b in (base_accession(n) for n in custom_names) if b}
            missing = sorted(priority_bases - priority_found - custom_bases)
        if missing:
            log.warning(
                "%d priority accession(s) not found among the extracted records (absent "
                "from this NT snapshot, or their NT taxid is outside the extracted taxa): %s%s",
                len(missing), ", ".join(missing[:10]), " ..." if len(missing) > 10 else "",
            )
        result["priority_missing"] = missing
    if custom_ref_fastas:
        result["n_custom_sequences"] = n_custom
    return result


def _append_custom_ref_records(
    fasta_path: Path,
    custom_ref_fastas: List[str | Path],
    appended_names: Set[str],
) -> int:
    """Append taxid-labelled records from *custom_ref_fastas* to *fasta_path*.

    See :func:`build_subset_db` (``custom_ref_fastas``) for the header rules.
    Names of appended records are added to *appended_names*. Returns the
    number of records appended.
    """
    tid_re = re.compile(r"taxid[=:](\d+)", re.IGNORECASE)
    existing: Set[str] = set()
    if fasta_path.exists():
        with open(fasta_path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith(">"):
                    tokens = line[1:].split()
                    if tokens:
                        existing.add(tokens[0].split("|", 1)[0])
    n_appended = 0
    n_no_taxid = 0
    n_duplicate = 0
    with open(fasta_path, "a", encoding="utf-8") as fout:
        for ref_path in custom_ref_fastas:
            records: List[Tuple[str, List[str]]] = []
            with open(ref_path, encoding="utf-8", errors="replace") as fin:
                for line in fin:
                    line = line.rstrip("\n")
                    if line.startswith(">"):
                        records.append((line, []))
                    elif records and line.strip():
                        records[-1][1].append(line.strip())
            for header, parts in records:
                if not parts:
                    continue
                m = tid_re.search(header)
                tokens = header[1:].split()
                name = tokens[0].split("|", 1)[0] if tokens else ""
                if not m or not name:
                    n_no_taxid += 1
                    continue
                if name in existing:
                    n_duplicate += 1
                    continue
                existing.add(name)
                fout.write(f">{name}|taxid:{m.group(1)}\n{''.join(parts)}\n")
                appended_names.add(name)
                n_appended += 1
    if n_no_taxid:
        log.warning("Skipped %d custom-reference record(s) without a taxid:N header token",
                    n_no_taxid)
    if n_duplicate:
        log.info("Skipped %d custom-reference record(s) whose name is already in %s",
                 n_duplicate, fasta_path)
    return n_appended


def subsample_fasta_diverse(
    fasta_path: Path,
    target_mb: float,
    output_path: Optional[Path] = None,
    max_single_ref_mb: float = 500.0,
) -> Path:
    """Subsample a FASTA to a base-pair budget, preserving taxonomic diversity.

    Groups sequences by taxid from blastdbcmd-format headers
    ('>accession taxid=XXXX ...'). Falls back to treating all sequences as one
    group when headers lack taxid.

    Sequences within each taxid are sorted longest-first (most informative).
    Round-robin fill across taxids until the bp budget is reached.
    A single sequence contributes at most max_single_ref_mb * 1e6 bp toward the
    budget (preventing one giant nuclear genome from monopolising the DB).
    """
    target_bp = int(target_mb * 1_000_000)
    per_ref_cap = int(max_single_ref_mb * 1_000_000)

    _TAXID_RE = re.compile(r"\btaxid[=:](\d+)", re.IGNORECASE)
    groups: Dict[str, List[Tuple[str, str]]] = defaultdict(list)

    current_header: Optional[str] = None
    current_parts: List[str] = []

    def _flush(hdr: str, parts: List[str]) -> None:
        seq = "".join(parts)
        if not seq:
            return
        m = _TAXID_RE.search(hdr)
        tid = m.group(1) if m else "unknown"
        groups[tid].append((hdr, seq))

    with open(fasta_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if current_header is not None:
                    _flush(current_header, current_parts)
                current_header = line
                current_parts = []
            else:
                current_parts.append(line)
    if current_header is not None:
        _flush(current_header, current_parts)

    if output_path is None:
        output_path = fasta_path.with_suffix(".subsampled.fa")

    if not groups:
        output_path.write_text("")
        return output_path

    for tid in groups:
        groups[tid].sort(key=lambda x: len(x[1]), reverse=True)

    taxid_order = list(groups.keys())
    taxid_iters: Dict[str, Any] = {tid: iter(seqs) for tid, seqs in groups.items()}
    active = set(taxid_order)
    selected: List[Tuple[str, str]] = []
    used_bp = 0
    i = 0

    while used_bp < target_bp and active:
        tid = taxid_order[i % len(taxid_order)]
        i += 1
        if tid not in active:
            continue
        try:
            hdr, seq = next(taxid_iters[tid])
            used_bp += min(len(seq), per_ref_cap)
            selected.append((hdr, seq))
        except StopIteration:
            active.discard(tid)

    with open(output_path, "w", encoding="utf-8") as out:
        for hdr, seq in selected:
            out.write(hdr + "\n")
            out.write(seq + "\n")

    log.info(
        "subsample_fasta_diverse: %d sequences selected, %.1f MB (budget %.0f MB)",
        len(selected), used_bp / 1_000_000, target_mb,
    )
    return output_path


def curate_extracted_fasta(
    fasta_path: Path,
    min_length: int = 50,
    max_n_fraction: float = 0.5,
    deduplicate: bool = True,
    filter_xr: bool = False,
    verbose: bool = True,
    subtype_by_accession: Optional[Dict[str, str]] = None,
    min_length_barcode: Optional[int] = None,
) -> Dict[str, int]:
    """Filter and deduplicate an extracted reference FASTA in-place.

    Removes:
    - Sequences shorter than *min_length* bp (or *min_length_barcode* bp for
      sequences *subtype_by_accession* identifies as barcode markers -- see
      below)
    - Sequences with > *max_n_fraction* ambiguous/N bases
    - Exact-duplicate sequences (same MD5 regardless of taxid/header) — keeps
      the first occurrence; if a custom-ref copy and an NT copy of the same
      sequence are both present, whichever appears first (custom refs are
      appended last so NT wins on first-pass order; callers may reorder if needed)
    - When *filter_xr* is True: sequences whose accession starts with ``XR_``
      (NCBI predicted ncRNA, e.g. U6 spliceosomal RNA) **or** ``XM_`` (NCBI
      predicted mRNA transcript).  Both are automated-pipeline predictions rather
      than curated sequences; XR_/XM_ entries cause spurious cross-species hits
      via conserved exons and ultra-conserved ncRNA, and are not useful aDNA
      genomic references.  NR_ sequences are kept because they include valid
      bacterial 16S rRNA references.

    Uses a two-pass streaming approach: Pass 1 evaluates each sequence and
    records which indices to keep (stores only MD5 hashes + a set of ints —
    O(n_seqs × 50 bytes), not O(total_bases)). Pass 2 streams through the
    file again and writes only the kept sequences to a temp file, then renames
    atomically. Peak RAM is one sequence at a time, not the entire FASTA.

    Parameters
    ----------
    subtype_by_accession:
        Optional ``{accession: subtype}`` map (see
        :func:`extract_sequences_tier_sorted`'s *subtype_out* parameter --
        this is normally that same dict, passed straight through). When
        provided together with *min_length_barcode*, a sequence whose
        accession maps to ``"barcode"`` uses *min_length_barcode* as its
        length floor instead of the blanket *min_length* -- 2026-07 audit
        finding: without this, a single blanket cutoff (CLI default 300bp)
        silently deleted valid short barcode-tier sequences (down to
        ``min_length_barcode=200`` per :func:`select_accessions_by_tier`)
        that had ALREADY survived tier selection specifically because that
        earlier, more lenient floor allowed them through. Both this
        parameter and *min_length_barcode* default to None/unused, so
        existing callers that don't pass them see no behavior change.
    min_length_barcode:
        Length floor (bp) applied instead of *min_length* to sequences
        identified as barcode markers via *subtype_by_accession*. Ignored
        if *subtype_by_accession* is not also provided.

    Returns stats dict with keys: n_in, n_removed_length, n_removed_n,
    n_removed_dup, n_removed_xr, n_out.
    (n_removed_xr counts both XR_ and XM_ removals when filter_xr=True.)
    """
    import hashlib

    # ── Pass 1: decide which sequence indices to keep ────────────────────────
    # Process one sequence at a time; discard seq string after evaluation.
    keep_indices: Set[int] = set()
    seen_hashes: Set[str] = set()
    n_in = n_removed_length = n_removed_n = n_removed_dup = n_removed_xr = 0
    idx = -1
    current_header: Optional[str] = None
    current_parts: List[str] = []

    def _evaluate(hdr: str, parts: List[str]) -> bool:
        nonlocal n_removed_length, n_removed_n, n_removed_dup, n_removed_xr
        seq = "".join(parts)
        acc = hdr[1:].split("|")[0].split()[0]
        _floor = min_length
        if (
            subtype_by_accession is not None
            and min_length_barcode is not None
            and subtype_by_accession.get(acc) == "barcode"
        ):
            _floor = min_length_barcode
        if len(seq) < _floor:
            n_removed_length += 1
            return False
        if filter_xr:
            if acc.startswith(("XR_", "XM_")):
                n_removed_xr += 1
                return False
        seq_upper = seq.upper()
        # Use C-speed str.count() — ~50× faster than character-by-character iteration
        n_count = (len(seq_upper)
                   - seq_upper.count("A") - seq_upper.count("C")
                   - seq_upper.count("G") - seq_upper.count("T"))
        if len(seq) > 0 and n_count / len(seq) > max_n_fraction:
            n_removed_n += 1
            return False
        if deduplicate:
            h = hashlib.md5(seq_upper.encode()).hexdigest()
            if h in seen_hashes:
                n_removed_dup += 1
                return False
            seen_hashes.add(h)
        return True

    with open(fasta_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if current_header is not None:
                    n_in += 1
                    if _evaluate(current_header, current_parts):
                        keep_indices.add(idx)
                idx += 1
                current_header = line
                current_parts = []
            else:
                current_parts.append(line)
    if current_header is not None:
        n_in += 1
        if _evaluate(current_header, current_parts):
            keep_indices.add(idx)

    n_out = len(keep_indices)

    # ── Pass 2: stream-write kept sequences to temp file, rename atomically ──
    tmp_path = fasta_path.with_suffix(".curated.tmp")
    cur_idx = -1
    current_header = None
    current_parts = []

    try:
        with open(fasta_path, encoding="utf-8", errors="replace") as fh, \
             open(tmp_path, "w", encoding="utf-8") as out:
            for line in fh:
                line = line.rstrip("\n")
                if line.startswith(">"):
                    if current_header is not None and cur_idx in keep_indices:
                        out.write(current_header + "\n")
                        out.write("".join(current_parts) + "\n")
                    cur_idx += 1
                    current_header = line
                    current_parts = []
                else:
                    current_parts.append(line)
            if current_header is not None and cur_idx in keep_indices:
                out.write(current_header + "\n")
                out.write("".join(current_parts) + "\n")
        tmp_path.rename(fasta_path)
    except Exception:
        try:
            tmp_path.unlink()
        except OSError:
            pass
        raise

    stats = {
        "n_in": n_in,
        "n_removed_length": n_removed_length,
        "n_removed_n": n_removed_n,
        "n_removed_dup": n_removed_dup,
        "n_removed_xr": n_removed_xr,
        "n_out": n_out,
    }
    if verbose:
        log.info(
            "curate_extracted_fasta: %d → %d sequences "
            "(removed %d short, %d N-heavy, %d predicted (XR_/XM_), %d duplicates)",
            n_in, n_out, n_removed_length, n_removed_n, n_removed_xr, n_removed_dup,
        )
    return stats


# ---------------------------------------------------------------------------
# Reference scope filtering
# ---------------------------------------------------------------------------

_SCOPE_ORGANELLE_KW: frozenset = frozenset({
    "mitochondri", "mitochondrion", "chloroplast", "plastid",
    "complete genome", "mitochondrial genome", "plastome",
})
_SCOPE_MARKER_KW: frozenset = frozenset({
    "cox1", "co1", "coi", "cytochrome oxidase subunit 1", "cytochrome c oxidase",
    "16s rrna", "16s ribosomal", "16s rdna",
    "18s rrna", "18s ribosomal", "18s rdna",
    "28s rrna", "28s ribosomal",
    "rbcl", "matk",
    "its", "internal transcribed spacer",
    "cytb", "cytochrome b",
    "nd2", "nadh dehydrogenase subunit 2",
    "12s rrna", "12s ribosomal", "12s rdna",
    "trnl", "trna-leu",
})
_NC_RE = re.compile(r"\bNC_\d+", re.IGNORECASE)


def _header_matches_scope(header_lower: str, scope: str) -> bool:
    """Return True if the FASTA header line (lowercased) matches *scope*."""
    if scope == "organelle":
        return bool(_NC_RE.search(header_lower)) or any(kw in header_lower for kw in _SCOPE_ORGANELLE_KW)
    if scope == "markers":
        return any(kw in header_lower for kw in _SCOPE_MARKER_KW)
    if scope == "organelle+markers":
        return (
            bool(_NC_RE.search(header_lower))
            or any(kw in header_lower for kw in _SCOPE_ORGANELLE_KW | _SCOPE_MARKER_KW)
        )
    return True  # "all" or unrecognised — keep everything


def filter_fasta_by_scope(
    fasta_path: Path,
    scope: str,
    verbose: bool = True,
) -> Dict[str, int]:
    """Filter a reference FASTA in-place, keeping only sequences matching *scope*.

    Parameters
    ----------
    fasta_path:
        FASTA file to filter (modified in-place).
    scope:
        One of ``"all"`` (no-op), ``"organelle"``, ``"markers"``,
        ``"organelle+markers"``.
        - ``organelle``: mitochondrial/plastid sequences OR NC_ accessions
          (bacterial complete genomes are NC_ accessions, so microbial coverage
          is preserved even under this scope).
        - ``markers``: COI/16S/18S/ITS/rbcL/matK/cytb/ND2/12S/trnL/28S marker genes.
        - ``organelle+markers``: union of both above.
    verbose:
        Emit log messages.

    Returns
    -------
    dict
        Keys: ``n_in``, ``n_kept``, ``n_removed``.
    """
    if scope == "all":
        n = sum(1 for line in open(fasta_path, encoding="utf-8", errors="replace") if line.startswith(">"))
        return {"n_in": n, "n_kept": n, "n_removed": 0}

    records: List[Tuple[str, str]] = []
    current_header: Optional[str] = None
    current_parts: List[str] = []

    with open(fasta_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if current_header is not None:
                    records.append((current_header, "".join(current_parts)))
                current_header = line
                current_parts = []
            else:
                current_parts.append(line)
    if current_header is not None:
        records.append((current_header, "".join(current_parts)))

    n_in = len(records)
    kept: List[Tuple[str, str]] = [
        (hdr, seq) for hdr, seq in records
        if _header_matches_scope(hdr.lower(), scope)
    ]

    with open(fasta_path, "w", encoding="utf-8") as out:
        for hdr, seq in kept:
            out.write(hdr + "\n")
            out.write(seq + "\n")

    n_kept = len(kept)
    if verbose:
        log.info(
            "filter_fasta_by_scope(%s): %d → %d sequences (%d removed)",
            scope, n_in, n_kept, n_in - n_kept,
        )
    return {"n_in": n_in, "n_kept": n_kept, "n_removed": n_in - n_kept}


def extract_taxids_from_fasta(fasta_path: Path) -> Set[str]:
    """Parse NCBI taxids from FASTA headers.

    Handles two formats:
    - ``>accession|taxid:12345 description``  (blastdbcmd ``-outfmt "%a|taxid:%T\\n%s"``)
    - ``>anything taxid=12345``               (alternate tag)

    Returns a set of taxid strings.
    """
    _pipe = re.compile(r"\|taxid:(\d+)")
    _eq = re.compile(r"\btaxid=(\d+)")
    taxids: Set[str] = set()
    with open(fasta_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            m = _pipe.search(line) or _eq.search(line)
            if m:
                taxids.add(m.group(1))
    return taxids


# ---------------------------------------------------------------------------
# Haplotype-diversity selection for organelle sequences
# ---------------------------------------------------------------------------

def _kmer_hash(kmer: str) -> int:
    """Deterministic 64-bit FNV-1a hash for a DNA k-mer."""
    h = 2166136261
    for c in kmer:
        h ^= ord(c)
        h = (h * 16777619) & 0xFFFFFFFFFFFFFFFF
    return h


def _minhash_sketch(seq: str, k: int = 21, n: int = 500) -> frozenset:
    """Bottom-k MinHash sketch of a DNA sequence (deterministic, no external deps).

    Returns a frozenset of the *n* smallest k-mer hashes.  Skips k-mers
    containing 'N'.  Jaccard similarity between two sketches approximates
    the true k-mer Jaccard of the underlying sequences.
    """
    seq = seq.upper()
    hashes: List[int] = []
    for i in range(len(seq) - k + 1):
        kmer = seq[i: i + k]
        if "N" in kmer:
            continue
        hashes.append(_kmer_hash(kmer))
    hashes.sort()
    return frozenset(hashes[:n])


def _jaccard_sim(s1: frozenset, s2: frozenset) -> float:
    """Jaccard similarity between two MinHash sketches."""
    if not s1 and not s2:
        return 1.0
    inter = len(s1 & s2)
    return inter / (len(s1) + len(s2) - inter)


def _greedy_diverse_indices(sketches: List[frozenset], n: int, lengths: List[int]) -> List[int]:
    """Greedy farthest-point selection for haplotype diversity.

    Starts with the longest sequence (most complete reference), then
    iteratively adds the sequence most distant from all already-selected
    sequences.  Runs in O(n * N) where N = len(sketches).

    Returns a list of up to *n* indices into *sketches*.
    """
    N = len(sketches)
    if n >= N:
        return list(range(N))

    # Seed: longest sequence
    first = max(range(N), key=lambda i: lengths[i])
    selected: List[int] = [first]
    selected_set: Set[int] = {first}

    # min_dist[i] = distance to nearest already-selected item
    min_dist: List[float] = [
        1.0 - _jaccard_sim(sketches[first], sketches[i]) for i in range(N)
    ]

    for _ in range(n - 1):
        best = -1
        best_dist = -1.0
        for i in range(N):
            if i in selected_set:
                continue
            if min_dist[i] > best_dist:
                best_dist = min_dist[i]
                best = i
        if best == -1 or best_dist <= 0.0:
            break
        selected.append(best)
        selected_set.add(best)
        new_sk = sketches[best]
        for i in range(N):
            if i in selected_set:
                continue
            d = 1.0 - _jaccard_sim(new_sk, sketches[i])
            if d < min_dist[i]:
                min_dist[i] = d

    return selected


_TAXID_HEADER_RE = re.compile(r"\btaxid[=:](\d+)", re.IGNORECASE)


def diversify_organelles_per_taxon(
    fasta_path: Path,
    n_diverse: int,
    organelle_min_len: int = 5_000,
    organelle_max_len: int = 200_000,
    k: int = 21,
    sketch_size: int = 500,
    verbose: bool = True,
    per_taxid_n: Optional[Dict[str, int]] = None,
) -> int:
    """Diversity-filter organelle sequences in a FASTA in-place, per taxon.

    Reads the FASTA, groups sequences in [*organelle_min_len*, *organelle_max_len*]
    bp by taxid, and for each taxon replaces the full set with *n_diverse*
    maximally-diverse representatives chosen by greedy farthest-point MinHash
    selection.  Shorter sequences (barcodes, transcripts) and sequences longer
    than *organelle_max_len* (large nuclear scaffolds, WGS contigs) are passed
    through unchanged.

    per_taxid_n:
        Optional ``{taxid: n_diverse}`` override, for callers that need a
        DIFFERENT keep-target per taxon (e.g. per-kingdom
        `organelle_diversity_n` values via :func:`get_kingdom_ref_config` --
        animals and plants may want different haplotype budgets within the
        same combined FASTA). When a taxid isn't in this mapping, falls back
        to the flat *n_diverse* parameter. **A resolved value of 0 or less
        means "do not diversity-filter this taxon at all"** (pass its
        sequences through unchanged) -- NOT "keep zero sequences". This
        matters because 0 is the universal current-production value for
        every kingdom config; treating 0 as a real cap would silently
        delete every organelle sequence for any taxon resolving to it.

    Returns the number of organelle sequences removed.
    """
    # Parse FASTA into (header, seq) pairs
    records: List[Tuple[str, str]] = []
    current_hdr: Optional[str] = None
    current_parts: List[str] = []
    with open(fasta_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if current_hdr is not None:
                    records.append((current_hdr, "".join(current_parts)))
                current_hdr = line
                current_parts = []
            else:
                current_parts.append(line)
    if current_hdr is not None:
        records.append((current_hdr, "".join(current_parts)))

    # Separate organelle candidates (long, but not WGS-scale) from pass-throughs
    organelle_by_taxid: Dict[str, List[int]] = defaultdict(list)  # taxid → record indices
    for idx, (hdr, seq) in enumerate(records):
        slen = len(seq)
        if organelle_min_len <= slen <= organelle_max_len:
            m = _TAXID_HEADER_RE.search(hdr)
            tid = m.group(1) if m else "unknown"
            organelle_by_taxid[tid].append(idx)

    n_removed = 0
    keep_mask = [True] * len(records)

    for tid, indices in organelle_by_taxid.items():
        effective_n = per_taxid_n.get(tid, n_diverse) if per_taxid_n is not None else n_diverse
        if effective_n <= 0:
            continue  # this taxon has no diversity cap configured -- pass through unchanged
        if len(indices) <= effective_n:
            continue  # already within budget
        sketches = [_minhash_sketch(records[i][1], k=k, n=sketch_size) for i in indices]
        lengths = [len(records[i][1]) for i in indices]
        chosen_positions = _greedy_diverse_indices(sketches, effective_n, lengths)
        chosen_set = {indices[p] for p in chosen_positions}
        for i in indices:
            if i not in chosen_set:
                keep_mask[i] = False
                n_removed += 1

    if n_removed == 0:
        return 0

    with open(fasta_path, "w", encoding="utf-8") as out:
        for (hdr, seq), keep in zip(records, keep_mask):
            if keep:
                out.write(hdr + "\n")
                out.write(seq + "\n")

    if verbose:
        log.info(
            "diversify_organelles_per_taxon: removed %d redundant organelle sequences"
            " (kept ≤%d diverse haplotypes per taxon).",
            n_removed, n_diverse,
        )
    return n_removed


def build_clade_mini_db(
    clade_taxid: str,
    nodes_path: str | Path,
    blast_db_dir: str | Path,
    output_dir: Path,
    threads: int = 8,
    max_seqs_per_taxon: int = 5000,
    verbose: bool = True,
    max_clade_db_mb: float = 50.0,
    timeout_sec: Optional[int] = None,
    ref_mode: str = "mini-db",
    index_path: Optional[str | Path] = None,
    restrict_taxids: Optional[Set[str]] = None,
    ref_mode_override: Optional[RefModeConfig] = None,
    preloaded_per_taxid: Optional[Dict[str, List["SequenceMetadata"]]] = None,
) -> Optional[Path]:
    """Build a small LAST DB for a single ambiguous clade.

    Steps:
      1. expand_taxids (clade root or restrict_taxids if provided)
      2. extract_sequences_tier_sorted with ref_mode_override (if set) or _REF_MODES[ref_mode]
      3. diversify_organelles_per_taxon if organelle_diversity_n > 0
      4. (optional) subsample to max_clade_db_mb if FASTA exceeds cap
      5. build_last_db

    restrict_taxids:
        When set, expand ONLY these taxids (e.g. observed genus roots) instead
        of the full clade.  Enables a priori narrowing: fetch deep within the
        pool of relevant taxa, not every taxon in the clade.

    ref_mode_override:
        When set, use this RefModeConfig directly (ignores ref_mode string).
        Used by sensitivity presets to override organelle_cap / diversity_n / barcode_cap.

    Output directory: output_dir / f"clade_{clade_taxid}"
    DB prefix: output_dir / f"clade_{clade_taxid}" / f"clade_{clade_taxid}"
    Returns the lastdb prefix Path, or None if no sequences extracted.
    Skips build if db prefix files already exist (skip-if-exists).
    """
    clade_dir = output_dir / f"clade_{clade_taxid}"
    db_prefix = clade_dir / f"clade_{clade_taxid}"

    # Skip-if-exists: only .suf or .bck indicate a successfully completed lastdb build.
    # .prj is written at the start of lastdb and does NOT indicate completion.
    existing = list(clade_dir.glob(f"clade_{clade_taxid}.*"))
    lastdb_exts = {".suf", ".bck"}
    if any(p.suffix in lastdb_exts for p in existing):
        if verbose:
            log.info(
                "Mini-DB for clade %s already exists at %s (.suf/.bck exists) — skipping build.",
                clade_taxid, db_prefix,
            )
        return db_prefix

    clade_dir.mkdir(parents=True, exist_ok=True)

    # Resolve effective RefModeConfig (override takes precedence)
    effective_config: Optional[RefModeConfig] = ref_mode_override or _REF_MODES.get(ref_mode)
    effective_ref_mode = ref_mode  # string still used by extract_sequences_tier_sorted

    if verbose:
        log.info(
            "Building mini-DB for clade %s → %s (ref_mode=%s, organelle_pool=%s, keep=%s)",
            clade_taxid, clade_dir, effective_ref_mode,
            effective_config.organelle_cap if effective_config else "?",
            effective_config.organelle_diversity_n if effective_config else "?",
        )

    # 1. Expand taxids — use restrict_taxids if provided (a priori narrowing)
    if restrict_taxids:
        expanded = expand_taxids(list(restrict_taxids), str(nodes_path))
        if verbose:
            log.info(
                "Clade %s: a priori narrowing to %d seed taxids → %d expanded.",
                clade_taxid, len(restrict_taxids), len(expanded),
            )
    else:
        expanded = expand_taxids([clade_taxid], str(nodes_path))
        if verbose:
            log.info("Clade %s expanded to %d taxids.", clade_taxid, len(expanded))

    # 2. Extract sequences with tier-sorted priority (organelle-first)
    fasta_path = clade_dir / f"clade_{clade_taxid}.extracted.fa"
    n_seqs, _dark = extract_sequences_tier_sorted(
        taxids=expanded,
        blast_db_dir=blast_db_dir,
        output_fasta=fasta_path,
        ref_mode=effective_ref_mode,
        max_seqs_per_taxon=max_seqs_per_taxon,
        verbose=verbose,
        index_path=index_path,
        ref_mode_override=effective_config,
        preloaded_per_taxid=preloaded_per_taxid,
    )

    if n_seqs == 0:
        if verbose:
            log.info("No sequences extracted for clade %s — skipping lastdb.", clade_taxid)
        return None

    # 2b. Diversity-select organelle sequences (haplotype capping)
    if effective_config is not None and effective_config.organelle_diversity_n > 0:
        diversify_organelles_per_taxon(
            fasta_path=fasta_path,
            n_diverse=effective_config.organelle_diversity_n,
            verbose=verbose,
        )

    # Subsample if FASTA exceeds the size cap
    if fasta_path.exists():
        fasta_size_mb = fasta_path.stat().st_size / 1_000_000
        if fasta_size_mb > max_clade_db_mb:
            if verbose:
                log.info(
                    "Clade %s FASTA %.1f MB exceeds cap %.0f MB — subsampling for diversity.",
                    clade_taxid, fasta_size_mb, max_clade_db_mb,
                )
            subsampled = clade_dir / f"clade_{clade_taxid}.subsampled.fa"
            fasta_path = subsample_fasta_diverse(
                fasta_path=fasta_path,
                target_mb=max_clade_db_mb,
                output_path=subsampled,
            )

    # 3. Build LAST DB
    build_last_db(
        input_fasta=fasta_path,
        output_prefix=db_prefix,
        threads=threads,
        verbose=verbose,
        timeout_sec=timeout_sec,
    )

    return db_prefix


# ---------------------------------------------------------------------------
# Hierarchical / chunked LAST DB
# ---------------------------------------------------------------------------

# Empirical estimate: ~8 NT sequences per expanded taxid on average.
# Most taxids have 0 (environmental/predicted), a small fraction have many.
# This constant is deliberately conservative (over-estimates chunk size).
_AVG_SEQS_PER_TAXID: float = 8.0
_AVG_SEQ_LEN_BP: int = 1500


@dataclass
class ChunkSpec:
    """Specification for one taxonomic chunk of the reference DB."""
    chunk_id: str          # e.g. "family_9605_Hominidae"
    root_taxid: str        # topmost taxid of this subtree
    taxids: Set[str]       # all BFS-expanded taxids in this chunk
    db_prefix: Path        # lastdb prefix path
    fasta_path: Path       # extracted FASTA path
    parent_chunk_id: str = ""  # set when this chunk was recursively split

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["taxids"] = sorted(self.taxids)
        d["db_prefix"] = str(self.db_prefix)
        d["fasta_path"] = str(self.fasta_path)
        return d

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "ChunkSpec":
        return cls(
            chunk_id=d["chunk_id"],
            root_taxid=d["root_taxid"],
            taxids=set(d["taxids"]),
            db_prefix=Path(d["db_prefix"]),
            fasta_path=Path(d["fasta_path"]),
            parent_chunk_id=d.get("parent_chunk_id", ""),
        )


# Rank names, ordered coarse → fine (used for rank selection loop).
_CHUNK_RANK_ORDER: List[str] = [
    "superkingdom", "phylum", "class", "order", "family", "genus",
]

# NCBI renamed "superkingdom" → "domain" in their 2023+ taxonomy release.
# These are functionally identical; treat them as the same rank when searching.
_RANK_ALIASES: Dict[str, Set[str]] = {
    "superkingdom": {"superkingdom", "domain"},
    "domain":       {"domain", "superkingdom"},
}

# Ranks at which Bacteria is recursively split (Proteobacteria alone may exceed limits).
_BACTERIA_TAXID = "2"

# Key superkingdom / kingdom taxids used for per-taxon reference config selection.
_ARCHAEA_TAXID       = "2157"
_EUKARYOTA_TAXID     = "2759"
_METAZOA_TAXID       = "33208"   # Animals
_VIRIDIPLANTAE_TAXID = "33090"   # Plants (land plants + green algae)
_FUNGI_TAXID         = "4751"
_VIRUSES_TAXID       = "10239"

# Detection order: most specific first so that, e.g., animals (33208) are
# caught before the broad eukaryota (2759) ancestor.
_KINGDOM_ANCHOR_ORDER: List[Tuple[str, str]] = [
    ("animals",   _METAZOA_TAXID),
    ("plants",    _VIRIDIPLANTAE_TAXID),
    ("fungi",     _FUNGI_TAXID),
    ("bacteria",  _BACTERIA_TAXID),
    ("archaea",   _ARCHAEA_TAXID),
    ("eukaryota", _EUKARYOTA_TAXID),  # other eukaryotes / protists
    ("viruses",   _VIRUSES_TAXID),
]


def get_taxon_kingdom(
    taxid: str,
    parents: Dict[str, str],
    ranks: Dict[str, str],
) -> str:
    """Walk taxonomy to determine the broad kingdom for *taxid*.

    Returns one of: ``"bacteria"``, ``"archaea"``, ``"animals"``,
    ``"plants"``, ``"fungi"``, ``"eukaryota"`` (other eukaryotes /
    protists), ``"viruses"``, or ``"unknown"``.
    """
    ancestors: Set[str] = set()
    cur = taxid
    visited: Set[str] = set()
    while cur and cur not in visited:
        ancestors.add(cur)
        visited.add(cur)
        nxt = parents.get(cur, "")
        if not nxt or nxt == cur:
            break
        cur = nxt

    for kingdom, anchor in _KINGDOM_ANCHOR_ORDER:
        if anchor in ancestors:
            return kingdom
    return "unknown"


def build_taxon_kingdom_map(
    taxids: Set[str],
    parents: Dict[str, str],
    ranks: Dict[str, str],
) -> Dict[str, str]:
    """Return ``{taxid: kingdom}`` for every taxid in *taxids*."""
    return {t: get_taxon_kingdom(t, parents, ranks) for t in taxids}


def build_taxon_kingdom_map_from_nodes(
    taxids: Set[str],
    nodes_path: str | Path,
) -> Dict[str, str]:
    """Convenience wrapper: load taxonomy from *nodes_path* then build kingdom map."""
    ranks, parents = load_taxonomy_ranks_and_parents(str(nodes_path))
    return build_taxon_kingdom_map(taxids, parents, ranks)


# Bump whenever get_kingdom_ref_config()'s returned values change in a way that affects
# extraction output (cap/diversity_n tuning, new kingdom branches, etc.) -- included in
# _build_chunk()'s _extraction_metadata fingerprint so a --resume against a chunk extracted
# under an older config correctly redoes extraction instead of silently reusing stale output
# that predates the tuning change. Bumped 2026-08-19 for the animals organelle_cap 3->15/
# organelle_diversity_n 0->8 change (see get_kingdom_ref_config's "animals" branch).
# Bumped again 2026-08-31 for the new opt-in test_plant_fungi_organelle_diversity flag
# (plants/fungi branches; off by default, no effect on any config that doesn't
# explicitly request the "organelles-prokaryotes-plant-fungi-diversity-test" preset).
_KINGDOM_REF_CONFIG_VERSION = 3


def _apply_organelle_cap_override(config: "RefModeConfig", base_config: "RefModeConfig") -> "RefModeConfig":
    """Apply *base_config*'s ``organelle_cap_override``/``organelle_diversity_n_override``
    (see their own docstrings) to a freshly-resolved per-kingdom *config*, in place, then
    return it.

    No-op (returns *config* unchanged) unless BOTH ``organelle_cap_override`` is set AND
    *config* already has diversity-select active (``organelle_diversity_n > 0``) -- this is
    what confines the override to "raise/lower an already-active knob" rather than switching
    diversity-select on for a kingdom that doesn't have it (see the field's own docstring for
    the full rationale). ``organelle_diversity_n_override`` is clamped to the new
    ``organelle_cap`` when larger, mirroring ``organelle_diversity_n``'s own existing
    "silently clamped to organelle_cap when larger" contract.
    """
    if base_config.organelle_cap_override is None or config.organelle_diversity_n <= 0:
        return config
    config.organelle_cap = base_config.organelle_cap_override
    if base_config.organelle_diversity_n_override is not None:
        config.organelle_diversity_n = min(
            base_config.organelle_diversity_n_override, config.organelle_cap
        )
    elif config.organelle_diversity_n > config.organelle_cap:
        config.organelle_diversity_n = config.organelle_cap
    return config


def get_kingdom_ref_config(kingdom: str, base_config: "RefModeConfig") -> "RefModeConfig":
    """Return a per-kingdom :class:`RefModeConfig` for taxon-specific reference selection.

    Subcaps are tuned to each kingdom's biology and the reference types that
    are available and reliable for aDNA classification.

    Returns *base_config* unchanged when *kingdom* is ``"unknown"`` or
    unrecognised — safe fallback for edge cases (viruses-of-eukaryotes, etc.).

    If *base_config* has ``organelle_cap_override`` set, it is applied to the
    resolved per-kingdom config via :func:`_apply_organelle_cap_override` --
    see that function and the field's own docstring for exactly when this does
    and doesn't take effect.
    """
    if kingdom in ("bacteria", "archaea"):
        # Complete genomes (Tier 2), 16S barcodes; no organelles (prokaryotes lack them)
        return _apply_organelle_cap_override(RefModeConfig(
            name=f"kingdom-{kingdom}",
            organelle_cap=0,
            # nuclear_chrom_cap: normally 3 real representative genomes per taxon;
            # bacteria_nuclear_chrom_cap_override lets kraken-screening specifically
            # ask for fewer (see that field's own docstring) without touching this
            # value for any other ref_mode (every other ref_mode leaves the
            # override at its default 0, which is falsy here).
            nuclear_chrom_cap=(base_config.bacteria_nuclear_chrom_cap_override or 3),
            refseq_transcript_cap=0,
            barcode_cap=10,           # 16S / 23S rRNA
            genbank_long_cap=5,
            predicted_cap=0,
            nuclear_chrom_max_length=15_000_000,  # bacteria ≤10 Mb; safety margin
            barcode_per_locus_cap=base_config.barcode_per_locus_cap,
        ), base_config)
    if kingdom == "animals":
        # Mitochondrial genomes + CO1/cytb barcodes; nuclear chromosomes hard-excluded:
        # conserved nuclear loci cause cross-order FPs (squirrel reads → human nuclear).
        # organelle_max_length=20_000: real vertebrate mt is 14-20 kb; NUMTs and chimeric
        # sequences are often larger — ceiling prevents them entering the DB.
        #
        # organelle_cap=15 (fetch pool) / organelle_diversity_n=8 (keep target), raised from
        # a flat organelle_cap=3 with no diversity selection: species with many near-identical
        # mitogenome depositions (e.g. Megaloceros giganteus, ~20 real GenBank mitogenomes
        # within ~1% length of each other) previously kept only the top 3 by raw length --
        # an arbitrary tie-break among near-tied candidates that could exclude the specific
        # accession closest to a real (or simulated) sample's own haplotype entirely, not just
        # score it lower. diversify_organelles_per_taxon() (MinHash-based greedy diverse
        # selection) now picks 8 spread-out representatives from a 15-deep fetch pool instead
        # of the 3 longest -- confirmed against real NCBI data (WEurope Megaloceros
        # investigation, 2026-08-19) to recover the true simulated accession that the old
        # organelle_cap=3 excluded. Same final reference-DB size class as raising organelle_cap
        # to 8-15 outright, but selects for diversity rather than just length.
        return _apply_organelle_cap_override(RefModeConfig(
            name="kingdom-animals",
            organelle_cap=15,
            organelle_diversity_n=8,
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=5,            # CO1, cytb, 12S, 18S, 28S
            # genbank_long_cap=0: Tier 5 "gbl" has no content/gene-identity
            # discriminant at all (any non-predicted, non-scaffold accession
            # >=1000bp), and unlike fungi/protists below has no legitimate
            # fallback use for animals -- leaving it open is the only
            # non-organelle/non-barcode channel that would otherwise
            # contradict nuclear_chrom_cap=0's rationale (e.g. RefSeqGene
            # immune loci and BAC-clone inserts routinely land here).
            genbank_long_cap=0,
            predicted_cap=0,
            organelle_max_length=20_000,
            # Defense-in-depth for nuclear_chrom_cap=0's intent: a full
            # nuclear chromosome that slips past Tier 2 (unrecognized
            # accession prefix) must not be admitted via Tier 5 "gbl"
            # instead, which historically had no ceiling at all. Kept as a
            # second safety net even with genbank_long_cap=0 above, in case
            # a future config change re-opens this tier.
            genbank_long_max_length=5_000_000,
            barcode_per_locus_cap=base_config.barcode_per_locus_cap,
        ), base_config)
    if kingdom == "plants":
        # Chloroplast + mt genomes; nuclear chromosomes HARD-EXCLUDED.
        # Root cause of Triticodae/Triticeae FP: Carex reads hit wheat nuclear
        # chromosomes (conserved Poaceae loci). cp genome approach: Carex cp ≠
        # Triticum cp at family level → correct Cyperaceae/Poales call.
        # plastid_max_length=200_000: cp genomes 100-200 kb; rejects oversized chimeras.
        # organelle_max_length=2_000_000: plant mt can reach ~2 Mb (normal); hard cap
        # on clearly anomalous sequences.
        return _apply_organelle_cap_override(RefModeConfig(
            name="kingdom-plants",
            # include_plant_mito: real plant shotgun mito signal is small
            # overall but is the single largest category within it (see the
            # field's own docstring) -- on by default (organelle_cap=2
            # unchanged) so this is a no-op unless a caller explicitly opts
            # out via the "organelles-prokaryotes-no-plant-mito" ref_mode preset.
            organelle_cap=(2 if base_config.include_plant_mito else 0),  # mt genomes (plant mt: 200 kb – 2 Mb)
            # plastid_cap: fetch pool for chloroplast genomes (~120-160 kb) -- separate
            # cap, NEVER zeroed by include_plant_mito. Flat 3 (unvalidated -- same
            # length-then-RefSeq-priority selection that arbitrarily excluded
            # Megaloceros giganteus's true haplotype before the animals fix) unless
            # test_plant_fungi_organelle_diversity opts into a deeper fetch pool +
            # diversity-select, mirroring that fix (WEurope investigation, 2026-08-31).
            plastid_cap=(12 if base_config.test_plant_fungi_organelle_diversity else 3),
            organelle_diversity_n=(6 if base_config.test_plant_fungi_organelle_diversity else 0),
            nuclear_chrom_cap=0,      # HARD EXCLUDE nuclear chromosomes
            refseq_transcript_cap=0,
            barcode_cap=5,            # rbcL, matK, trnH-psbA, ITS1/ITS2
            # genbank_long_cap=0: same rationale as kingdom-animals above --
            # no legitimate fallback use for plants, and this is exactly the
            # channel that would otherwise undermine nuclear_chrom_cap=0's
            # purpose (the Triticodae/Triticeae cross-family FP this hard
            # exclusion is meant to close).
            genbank_long_cap=0,
            predicted_cap=0,
            organelle_max_length=2_000_000,
            plastid_max_length=200_000,
            # Same defense-in-depth as animals above (nuclear_chrom_cap=0's
            # intent). Set above plant mt's own 2 Mb ceiling since a real
            # plant mt genome is already caught as Tier 1 "mito" long before
            # ever reaching Tier 5 "gbl" -- this only matters for whatever
            # slips past every earlier tier.
            genbank_long_max_length=5_000_000,
            # classify_sequence_tier()'s own "mito_partial" floor is
            # calibrated from ANIMAL mitochondrial genome size (~16.5 kb) and
            # is nearly meaningless for plants (real plant mitogenomes run
            # 200 kb - 2 Mb) -- override with the plant-specific calibration
            # so a plant fragment representing well under 10% of a real
            # plant mitogenome can't pass as "near-complete" just because it
            # clears the much smaller animal-derived floor.
            mito_partial_min_length=_PLANT_MITO_NEAR_COMPLETE_MIN_LENGTH,
            # barcode_per_locus_cap_override (see its own docstring): plants is one of
            # the two kingdoms this override is scoped to. None (default) = fall back
            # to base_config.barcode_per_locus_cap unchanged, exactly like every other
            # kingdom.
            barcode_per_locus_cap=(
                base_config.barcode_per_locus_cap_override
                if base_config.barcode_per_locus_cap_override is not None
                else base_config.barcode_per_locus_cap
            ),
        ), base_config)
    if kingdom == "fungi":
        # ITS-primary; nuclear chromosomes excluded; higher barcode cap for ITS diversity
        # organelle_max_length=200_000: fungal mt is typically 20-100 kb; ceiling rejects
        # clear outliers (chimeric assemblies, misannotated nuclear sequences).
        return _apply_organelle_cap_override(RefModeConfig(
            name="kingdom-fungi",
            # organelle_cap: fetch pool for fungal mt genomes (secondary signal; ITS
            # barcode is primary). Flat 2 (unvalidated -- same length-then-RefSeq-priority
            # selection that arbitrarily excluded Megaloceros giganteus's true haplotype
            # before the animals fix; well-studied species like Saccharomyces cerevisiae
            # have 1,000+ candidate mt genome depositions vs this cap) unless
            # test_plant_fungi_organelle_diversity opts into a deeper fetch pool +
            # diversity-select, mirroring that fix (WEurope investigation, 2026-08-31).
            organelle_cap=(10 if base_config.test_plant_fungi_organelle_diversity else 2),
            organelle_diversity_n=(5 if base_config.test_plant_fungi_organelle_diversity else 0),
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=10,           # ITS1+ITS2+5.8S, LSU (28S D1-D2)
            genbank_long_cap=3,       # LSU where barcode keyword may miss
            predicted_cap=0,
            organelle_max_length=200_000,
            genbank_long_max_length=5_000_000,
            # barcode_per_locus_cap_override (see its own docstring): fungi is the
            # other kingdom this override is scoped to. None (default) = fall back to
            # base_config.barcode_per_locus_cap unchanged, exactly like every other
            # kingdom.
            barcode_per_locus_cap=(
                base_config.barcode_per_locus_cap_override
                if base_config.barcode_per_locus_cap_override is not None
                else base_config.barcode_per_locus_cap
            ),
        ), base_config)
    if kingdom == "eukaryota":
        # Other eukaryotes / protists: 18S-primary
        return _apply_organelle_cap_override(RefModeConfig(
            name="kingdom-protists",
            organelle_cap=2,
            nuclear_chrom_cap=0,
            refseq_transcript_cap=0,
            barcode_cap=8,            # 18S rRNA, 28S, ITS
            genbank_long_cap=3,
            predicted_cap=0,
            genbank_long_max_length=5_000_000,
            barcode_per_locus_cap=base_config.barcode_per_locus_cap,
        ), base_config)
    if kingdom == "viruses":
        return _apply_organelle_cap_override(RefModeConfig(
            name="kingdom-viruses",
            organelle_cap=0,
            nuclear_chrom_cap=3,      # complete viral genomes
            refseq_transcript_cap=0,
            barcode_cap=5,
            genbank_long_cap=5,
            predicted_cap=0,
            barcode_per_locus_cap=base_config.barcode_per_locus_cap,
        ), base_config)
    # Unknown / unrecognised → return base config unchanged (safe fallback)
    return base_config


def resolve_organelle_diversity_targets(
    taxon_kingdoms: Optional[Dict[str, str]],
    base_config: "RefModeConfig",
) -> Dict[str, int]:
    """Build the ``{taxid: organelle_diversity_n}`` mapping for
    :func:`diversify_organelles_per_taxon`'s *per_taxid_n* parameter, from a
    per-taxon kingdom map and the base ref-mode config.

    Only taxa whose resolved per-kingdom config (:func:`get_kingdom_ref_config`)
    has ``organelle_diversity_n > 0`` are included. STALE DOCSTRING CORRECTED
    2026-09-15: this dict is NOT empty under every currently-shipped config --
    `get_kingdom_ref_config()`'s "animals" branch has shipped
    ``organelle_diversity_n=8`` since ``_KINGDOM_REF_CONFIG_VERSION`` was bumped
    to 3 (2026-08-19), so any taxon set containing animal taxids returns a real,
    non-empty dict (confirmed against real production data -- WEurope's Phase14
    combined FASTA logs "removed 1,261 redundant haplotype sequence(s)" and
    holds exactly 8 diversity-selected Megaloceros giganteus mitogenomes). It IS
    still empty for a taxon set containing only kingdoms that resolve to 0
    (bacteria/archaea/viruses always; plants/fungi/eukaryota unless the opt-in
    `test_plant_fungi_organelle_diversity` preset is used). Callers should still
    skip calling `diversify_organelles_per_taxon` entirely when this returns an
    empty dict, to avoid the FASTA read/write overhead for a pass that would
    remove nothing -- that guidance remains correct, only the "always empty"
    framing was wrong.

    Returns {} if *taxon_kingdoms* is None (caller has no per-taxon kingdom
    map -- e.g. a single global `ref_mode`/`base_config` applies to every
    taxon uniformly; in that case the caller should use `base_config`'s own
    `organelle_diversity_n` as the flat `n_diverse` argument directly instead
    of this per-taxid override).
    """
    if not taxon_kingdoms:
        return {}
    targets: Dict[str, int] = {}
    resolved_by_kingdom: Dict[str, int] = {}
    for taxid, kingdom in taxon_kingdoms.items():
        if kingdom not in resolved_by_kingdom:
            resolved_by_kingdom[kingdom] = get_kingdom_ref_config(kingdom, base_config).organelle_diversity_n
        n = resolved_by_kingdom[kingdom]
        if n > 0:
            targets[taxid] = n
    return targets


def _load_names(names_path: str | Path) -> Dict[str, str]:
    """Return {taxid: scientific_name} from names.dmp (scientific name entries only)."""
    names: Dict[str, str] = {}
    with open(names_path, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.split("\t|\t")
            if len(parts) >= 4:
                taxid = parts[0].strip()
                name = parts[1].strip()
                name_class = parts[3].strip().rstrip("\t|").strip()
                if name_class == "scientific name":
                    names[taxid] = name
    return names


def partition_taxids_by_rank(
    taxids: Set[str],
    rank: str,
    ranks_dict: Dict[str, str],
    parents_dict: Dict[str, str],
    names_dict: Optional[Dict[str, str]] = None,
) -> Dict[str, Tuple[str, Set[str]]]:
    """Split *taxids* into non-overlapping subtrees rooted at *rank*.

    For each taxid, walks up the taxonomy to find its ancestor at *rank*.
    Taxids with no ancestor at that rank (e.g. viruses at phylum rank) are
    collected under a special chunk rooted at "1" (root).

    Returns {root_taxid: (chunk_id, Set[taxid])}.
    The chunk_id is formatted as ``{rank}_{root_taxid}_{sanitised_name}``.
    """
    chunks: Dict[str, Set[str]] = defaultdict(set)

    def _find_rank_ancestor(tid: str) -> str:
        """Walk up taxonomy; return taxid at *rank* or '1' if not found."""
        effective_ranks = _RANK_ALIASES.get(rank, {rank})
        visited: Set[str] = set()
        cur = tid
        while cur and cur not in visited:
            if ranks_dict.get(cur, "") in effective_ranks:
                return cur
            visited.add(cur)
            cur = parents_dict.get(cur, "")
        return "1"

    for tid in taxids:
        anc = _find_rank_ancestor(tid)
        chunks[anc].add(tid)

    def _make_id(root_tid: str) -> str:
        if names_dict and root_tid in names_dict:
            safe_name = re.sub(r"[^A-Za-z0-9]", "_", names_dict[root_tid])
            return f"{rank}_{root_tid}_{safe_name}"
        return f"{rank}_{root_tid}"

    return {root: (_make_id(root), taxid_set) for root, taxid_set in chunks.items()}


def _estimate_chunk_fasta_gb(n_taxids: int) -> float:
    """Estimate FASTA size in GB for a chunk of *n_taxids* expanded taxids."""
    return (n_taxids * _AVG_SEQS_PER_TAXID * _AVG_SEQ_LEN_BP) / (1024 ** 3)


def _estimate_chunk_ram_gb(fasta_gb: float) -> float:
    """Estimate peak lastdb RAM from FASTA size."""
    return fasta_gb * 9.0


def _estimate_build_time_min(fasta_gb: float, threads: int) -> float:
    """Estimate lastdb wall time (NFS conservative: ~0.4 GB/min/thread)."""
    return max(0.5, fasta_gb / max(threads * 0.4, 1))


def build_chunk_plan(
    expanded_taxids: Set[str],
    nodes_path: str | Path,
    chunks_dir: Path,
    available_gb: float,
    threads: int = 16,
    names_path: Optional[str | Path] = None,
    force_rank: Optional[str] = None,
) -> Tuple[List[ChunkSpec], Dict[str, Any]]:
    """Compute a hierarchical chunk plan for the expanded taxid set.

    Tries ranks from coarsest to finest until the largest chunk's estimated
    peak RAM fits within 40% of available memory.  Handles Bacteria recursion
    automatically (Proteobacteria alone can exceed limits at phylum rank).

    Parameters
    ----------
    expanded_taxids : BFS-expanded taxid set (all descendants of Kraken2 seeds).
    nodes_path      : NCBI taxonomy nodes.dmp.
    chunks_dir      : Directory where chunk DB subdirectories will be written.
    available_gb    : Current free RAM (from available_memory_gb()).
    threads         : Thread count (used for time estimates).
    names_path      : Optional names.dmp for human-readable chunk IDs.
    force_rank      : If given, skip the auto-selection and use this rank.

    Returns
    -------
    (plan, options_info)
    plan        : List[ChunkSpec], one per chunk, ready to build.
    options_info: Dict with all candidate options (for the interactive menu).
    """
    ranks_dict, parents_dict = load_taxonomy_ranks_and_parents(str(nodes_path))
    names_dict: Optional[Dict[str, str]] = None
    if names_path:
        names_dict = _load_names(names_path)

    target_fasta_gb = (available_gb * 0.40) / 9.0

    # Build candidate options table
    options: List[Dict[str, Any]] = []
    for rank in _CHUNK_RANK_ORDER:
        partition = partition_taxids_by_rank(
            expanded_taxids, rank, ranks_dict, parents_dict, names_dict
        )
        n_chunks = len(partition)
        chunk_sizes = [len(taxids) for _, taxids in partition.values()]
        max_chunk_n = max(chunk_sizes) if chunk_sizes else 0
        est_fasta_gb = _estimate_chunk_fasta_gb(max_chunk_n)
        est_ram_gb = _estimate_chunk_ram_gb(est_fasta_gb)
        est_time_min = n_chunks * _estimate_build_time_min(est_fasta_gb, threads)
        risk = "safe" if est_ram_gb <= available_gb * 0.40 else (
            "moderate" if est_ram_gb <= available_gb * 0.70 else "high"
        )
        options.append({
            "rank": rank,
            "n_chunks": n_chunks,
            "max_chunk_taxids": max_chunk_n,
            "est_fasta_gb": est_fasta_gb,
            "est_ram_gb": est_ram_gb,
            "est_time_min": est_time_min,
            "risk": risk,
            "partition": partition,
        })
        # Stop iterating once we've found something clearly safe — but only when
        # force_rank is not set, so the interactive menu still shows coarser options.
        if not force_rank and est_ram_gb <= available_gb * 0.40 and n_chunks <= 500:
            break

    # Add "single DB" option at the end
    all_fasta_gb = _estimate_chunk_fasta_gb(len(expanded_taxids))
    options.append({
        "rank": "single",
        "n_chunks": 1,
        "max_chunk_taxids": len(expanded_taxids),
        "est_fasta_gb": all_fasta_gb,
        "est_ram_gb": _estimate_chunk_ram_gb(all_fasta_gb),
        "est_time_min": _estimate_build_time_min(all_fasta_gb, threads),
        "risk": "safe" if _estimate_chunk_ram_gb(all_fasta_gb) <= available_gb * 0.40
                else ("moderate" if _estimate_chunk_ram_gb(all_fasta_gb) <= available_gb * 0.70
                      else "high"),
        "partition": None,
    })

    options_info = {"available_gb": available_gb, "options": options}

    # Select rank
    if force_rank:
        selected = next((o for o in options if o["rank"] == force_rank), None)
        if selected is None:
            raise ValueError(f"Unknown rank '{force_rank}'. Choose from: {_CHUNK_RANK_ORDER + ['single']}")
    else:
        # Pick coarsest rank with est_ram <= 40% available
        safe = [o for o in options if o["risk"] == "safe"]
        selected = safe[0] if safe else options[-1]  # fall back to single if nothing is safe

    if selected["rank"] == "single":
        # Single chunk: all taxids
        chunk_id = "single_1_all"
        chunk_spec = ChunkSpec(
            chunk_id=chunk_id,
            root_taxid="1",
            taxids=expanded_taxids,
            db_prefix=chunks_dir / chunk_id / chunk_id,
            fasta_path=chunks_dir / chunk_id / f"{chunk_id}.extracted.fa",
        )
        plan = [chunk_spec]
    else:
        partition = selected["partition"]
        plan = _build_plan_from_partition(
            partition, selected["rank"], ranks_dict, parents_dict,
            names_dict, chunks_dir, target_fasta_gb, threads,
        )

    return plan, options_info


def _build_plan_from_partition(
    partition: Dict[str, Tuple[str, Set[str]]],
    rank: str,
    ranks_dict: Dict[str, str],
    parents_dict: Dict[str, str],
    names_dict: Optional[Dict[str, str]],
    chunks_dir: Path,
    target_fasta_gb: float,
    threads: int,
) -> List[ChunkSpec]:
    """Convert a partition dict into ChunkSpec list, recursing oversized chunks."""
    plan: List[ChunkSpec] = []
    rank_idx = _CHUNK_RANK_ORDER.index(rank) if rank in _CHUNK_RANK_ORDER else len(_CHUNK_RANK_ORDER) - 1

    for root_tid, (chunk_id, taxid_set) in sorted(partition.items()):
        est_fasta_gb = _estimate_chunk_fasta_gb(len(taxid_set))

        if est_fasta_gb > target_fasta_gb and rank_idx < len(_CHUNK_RANK_ORDER) - 1:
            # Recurse one rank finer
            finer_rank = _CHUNK_RANK_ORDER[rank_idx + 1]
            sub_partition = partition_taxids_by_rank(
                taxid_set, finer_rank, ranks_dict, parents_dict, names_dict
            )
            sub_chunks = _build_plan_from_partition(
                sub_partition, finer_rank, ranks_dict, parents_dict,
                names_dict, chunks_dir / chunk_id, target_fasta_gb, threads,
            )
            for sc in sub_chunks:
                sc.parent_chunk_id = chunk_id
            plan.extend(sub_chunks)
        else:
            plan.append(ChunkSpec(
                chunk_id=chunk_id,
                root_taxid=root_tid,
                taxids=taxid_set,
                db_prefix=chunks_dir / chunk_id / chunk_id,
                fasta_path=chunks_dir / chunk_id / f"{chunk_id}.extracted.fa",
            ))
    return plan


def save_chunk_plan(plan: List[ChunkSpec], path: Path) -> None:
    """Serialise ChunkPlan to JSON."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps([c.to_dict() for c in plan], indent=2),
        encoding="utf-8",
    )


def load_chunk_plan(path: Path) -> List[ChunkSpec]:
    """Deserialise ChunkPlan from JSON."""
    data = json.loads(path.read_text(encoding="utf-8"))
    return [ChunkSpec.from_dict(d) for d in data]


_STEP_MARKER_SCHEMA_VERSION = 1


def _hash_taxid_set(taxids: Iterable[str]) -> str:
    """Stable fingerprint of a taxid set, for step-marker staleness checks.

    A hash (not the raw list) so markers stay small even for chunks with
    hundreds of thousands of taxids -- the full list isn't needed, only
    something that changes if the set changes.
    """
    return hashlib.sha256(
        ",".join(sorted(str(t) for t in taxids)).encode("utf-8")
    ).hexdigest()


def _custom_ref_fastas_fingerprint(
    custom_ref_fastas: Optional[List[str | Path]],
) -> List[List[Any]]:
    """Cheap per-file fingerprint of custom reference FASTAs for step-marker
    staleness checks.

    Mirrors :func:`_blast_db_dir_fingerprint`'s mtime-based (not
    content-hashing) approach: cheap enough to call on every invocation, but
    still catches the case that matters -- a custom-ref FASTA edited in place
    between two ``--resume`` runs (same path, new content/mtime) -- which a
    path-only fingerprint would silently miss and treat as unchanged.
    """
    fingerprint = []
    for p in sorted(str(x) for x in (custom_ref_fastas or [])):
        try:
            st = Path(p).stat()
            fingerprint.append([p, st.st_mtime, st.st_size])
        except OSError:
            fingerprint.append([p, None, None])
    return fingerprint


def _step_marker_path(output_path: Path) -> Path:
    return output_path.parent / (output_path.name + ".done")


def _write_step_marker(
    output_path: Path, metadata: Dict[str, Any], result: Optional[Dict[str, Any]] = None,
) -> None:
    """Record that *output_path* was fully, successfully produced with *metadata*
    (the parameters that determine its content).

    Call this ONLY after *output_path*'s content is fully finalized (all
    extraction/filtering/dedup steps done) -- a marker's mere existence is
    trusted by :func:`_check_step_marker` to mean "safe to reuse, no need to
    redo the work that produced this file", so writing one early or
    speculatively would let a later step reuse an incomplete file. Written via
    a temp-file + atomic rename so a crash mid-write can never leave a
    corrupt-but-present marker behind.
    """
    marker = _step_marker_path(output_path)
    payload = {
        "schema_version": _STEP_MARKER_SCHEMA_VERSION,
        "completed_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "metadata": metadata,
        "result": result or {},
    }
    tmp = marker.with_name(marker.name + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True, default=str), encoding="utf-8")
    tmp.replace(marker)


def _check_step_marker(
    output_path: Path, expected_metadata: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    """Return the recorded ``result`` dict if *output_path* has a valid,
    matching completion marker -- else None.

    "Valid and matching" means: *output_path* itself still exists, its
    ``.done`` marker exists and parses as JSON, the schema version matches,
    and EVERY field in *expected_metadata* matches the marker's recorded
    metadata exactly. Any mismatch -- missing output, missing/corrupt marker,
    wrong schema version, or ANY parameter difference (different taxid set,
    different ref_mode, different caps, etc.) -- returns None, which callers
    must treat as "not done, redo the work". This asymmetry is deliberate:
    the safe default on any doubt is to redo (slow but correct), never to
    silently trust a marker that might describe a different or truncated
    output.
    """
    if not output_path.exists():
        return None
    marker = _step_marker_path(output_path)
    if not marker.exists():
        return None
    try:
        payload = json.loads(marker.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError, UnicodeDecodeError):
        return None
    if not isinstance(payload, dict) or payload.get("schema_version") != _STEP_MARKER_SCHEMA_VERSION:
        return None
    if payload.get("metadata") != expected_metadata:
        return None
    return payload.get("result") or {}


def _db_chunk_exists(db_prefix: Path) -> bool:
    """Return True if at least one LAST index file exists for this prefix.

    Deliberately excludes ``.prj`` -- like :func:`build_clade_mini_db`'s own
    skip-if-exists check, ``.prj`` is written at the *start* of ``lastdb`` and
    does NOT indicate a completed build (empirically, it appears a few
    seconds into a real ``lastdb`` run and is the only file present for
    several more seconds after that). Treating it as "built" lets a host
    crash right after ``.prj`` is written but before ``.suf``/``.bck`` cause
    the next resumed run to wrongly skip rebuilding a truncated chunk.
    """
    lastdb_exts = {".suf", ".bck", ".sds", ".des", ".ssp"}
    return any(
        (db_prefix.parent / (db_prefix.name + ext)).exists()
        for ext in lastdb_exts
    )


def _build_one_chunk(
    chunk: ChunkSpec,
    blast_db_dir: str | Path,
    threads_per_chunk: int,
    verbose: bool,
    max_seqs_per_taxon: Optional[int] = None,
    force_rebuild: bool = False,
    custom_ref_fastas: Optional[List[str | Path]] = None,
    min_seq_length: int = 0,
    ref_mode: Optional[str] = None,
    nt_index_path: Optional[str | Path] = None,
    dedup_similarity: float = 0.90,
    taxon_kingdoms: Optional[Dict[str, str]] = None,
    mask_cp_ir: bool = False,
) -> Dict[str, Any]:
    """Extract sequences and build lastdb for one chunk. Returns a result dict."""
    if not force_rebuild and _db_chunk_exists(chunk.db_prefix):
        log.info("Chunk %s already built — skipping.", chunk.chunk_id)
        return {"chunk_id": chunk.chunk_id, "status": "skipped", "n_seqs": 0, "dark_taxids": {}}

    chunk.db_prefix.parent.mkdir(parents=True, exist_ok=True)

    # Extraction-step marker: covers everything below that mutates chunk.fasta_path
    # (extraction, XR/XM removal, quality filters, similarity dedup, custom-ref
    # injection) -- lets a restart that finds this exact chunk already fully
    # extracted+filtered (but never indexed, e.g. interrupted between the two)
    # skip straight to build_last_db() instead of redoing potentially hours of
    # blastdbcmd work. See _check_step_marker's docstring for why any parameter
    # mismatch safely falls back to redoing the work rather than risking reuse
    # of stale/wrong output.
    _extraction_metadata = {
        "taxid_count": len(chunk.taxids),
        "taxid_hash": _hash_taxid_set(chunk.taxids),
        "ref_mode": ref_mode,
        "kingdom_ref_config_version": _KINGDOM_REF_CONFIG_VERSION,
        "max_seqs_per_taxon": max_seqs_per_taxon,
        "min_seq_length": min_seq_length,
        "dedup_similarity": dedup_similarity,
        "mask_cp_ir": mask_cp_ir,
        "blast_db_dir": str(blast_db_dir),
        "custom_ref_fastas": _custom_ref_fastas_fingerprint(custom_ref_fastas),
    }
    if not force_rebuild:
        _marker_result = _check_step_marker(chunk.fasta_path, _extraction_metadata)
        if _marker_result is not None:
            log.info(
                "Chunk %s: reusing already-extracted+filtered FASTA (extraction "
                "marker verified) — rebuilding index only.", chunk.chunk_id,
            )
            total_seqs = _marker_result.get("total_seqs", 0)
            dark_taxids = _marker_result.get("dark_taxids", {})
            if total_seqs == 0:
                log.warning("No sequences for chunk %s — no DB built.", chunk.chunk_id)
                return {"chunk_id": chunk.chunk_id, "status": "empty", "n_seqs": 0, "dark_taxids": dark_taxids}
            build_last_db(
                input_fasta=chunk.fasta_path,
                output_prefix=chunk.db_prefix,
                threads=threads_per_chunk,
                verbose=verbose,
            )
            return {"chunk_id": chunk.chunk_id, "status": "built", "n_seqs": total_seqs, "dark_taxids": dark_taxids}

    dark_taxids: Dict[str, str] = {}
    if ref_mode is not None:
        # Two-pass tier-sorted extraction
        n_seqs, dark_taxids = extract_sequences_tier_sorted(
            taxids=chunk.taxids,
            blast_db_dir=blast_db_dir,
            output_fasta=chunk.fasta_path,
            ref_mode=ref_mode,
            max_seqs_per_taxon=max_seqs_per_taxon,
            verbose=verbose,
            index_path=nt_index_path,
            taxon_kingdoms=taxon_kingdoms,
        )
        # XR_/XM_ safety net: select_accessions_by_tier's per-kingdom
        # predicted_cap=0 already excludes XR_/XM_ predicted transcripts for
        # every NAMED kingdom -- but a taxon whose kingdom lookup resolves to "unknown"
        # (get_kingdom_ref_config falls back to the raw ref_mode's own predicted_cap,
        # nonzero for e.g. "full") or a build where taxon_kingdoms is None/incomplete
        # (extract_sequences_tier_sorted then uses the raw ref_mode config for EVERY
        # taxon) could still let predicted transcripts into a chunk -- and unlike the
        # non-chunked path (metagenome.py), this chunked path never called
        # curate_extracted_fasta(filter_xr=True) at all. Reuse that same, already-tested
        # removal logic here rather than reimplementing it -- min_length=0/
        # max_n_fraction=1.0/deduplicate=False keep this call XR/XM-removal-only so it
        # doesn't duplicate/conflict with filter_reference_sequences and
        # _dedup_fasta_by_similarity immediately below.
        if n_seqs > 0:
            _xr_stats = curate_extracted_fasta(
                chunk.fasta_path, min_length=0, max_n_fraction=1.0,
                deduplicate=False, filter_xr=True, verbose=False,
            )
            n_seqs = _xr_stats["n_out"]
            if verbose and _xr_stats.get("n_removed_xr", 0) > 0:
                log.info(
                    "Chunk %s: removed %d predicted (XR_/XM_) sequence(s) that "
                    "bypassed the per-kingdom tier cap.",
                    chunk.chunk_id, _xr_stats["n_removed_xr"],
                )
        # Organelle haplotype diversity-select (per-kingdom organelle_diversity_n).
        # ACTIVE for animals as of 2026-08-19 (organelle_cap=15/organelle_diversity_n=8,
        # see get_kingdom_ref_config's "animals" branch). Also available (opt-in only,
        # off by default) for plants/fungi as of 2026-08-31 via the
        # test_plant_fungi_organelle_diversity flag -- see those branches' own comments.
        # A no-op for every other kingdom, and for plants/fungi under the shipped
        # "organelles-prokaryotes" preset, which all still ship organelle_diversity_n=0. Mirrors
        # build_clade_mini_db()'s existing step 2b. _extraction_metadata above now includes
        # `kingdom_ref_config_version` specifically so the step-marker resume cache detects
        # this exact tuning change and re-extracts rather than silently reusing FASTA
        # extracted under the old organelle_cap=3/no-diversity-selection behavior -- bump
        # `_KINGDOM_REF_CONFIG_VERSION` again for any future per-kingdom cap/diversity_n
        # tuning change, same reasoning.
        if n_seqs > 0:
            _base_ref_config = _REF_MODES.get(ref_mode, _REF_MODES["full"]) if ref_mode else _REF_MODES["full"]
            _diversity_targets = resolve_organelle_diversity_targets(taxon_kingdoms, _base_ref_config)
            _flat_diversity_n = _base_ref_config.organelle_diversity_n if not taxon_kingdoms else 0
            if _diversity_targets or _flat_diversity_n > 0:
                _n_div_removed = diversify_organelles_per_taxon(
                    chunk.fasta_path,
                    n_diverse=_flat_diversity_n,
                    per_taxid_n=_diversity_targets or None,
                    verbose=verbose,
                )
                if _n_div_removed > 0:
                    n_seqs -= _n_div_removed
                    if verbose:
                        log.info(
                            "Chunk %s: diversity-select removed %d redundant organelle "
                            "sequence(s).", chunk.chunk_id, _n_div_removed,
                        )
        # Phase C quality filters: N-content, adapter contamination, low-complexity.
        # Applied after extraction (streaming, low-memory safe for large chunks).
        if n_seqs > 0:
            _qf = filter_reference_sequences(
                chunk.fasta_path, mask_cp_ir=mask_cp_ir, verbose=verbose
            )
            n_seqs = _qf["n_out"]
        # Similarity dedup (per-taxid, ref_mode path only)
        if dedup_similarity < 1.0 and n_seqs > 0:
            n_kept, n_removed = _dedup_fasta_by_similarity(
                chunk.fasta_path, threshold=dedup_similarity, verbose=verbose,
            )
            if n_removed > 0:
                n_seqs = n_kept
    else:
        n_seqs = extract_sequences_blastdbcmd(
            taxids=chunk.taxids,
            blast_db_dir=str(blast_db_dir),
            output_fasta=chunk.fasta_path,
            verbose=False,
            max_seqs_per_taxon=max_seqs_per_taxon,
            min_seq_length=min_seq_length,
        )

    # Inject custom reference FASTAs whose taxids fall within this chunk.
    n_custom = 0
    if custom_ref_fastas:
        _tid_re = re.compile(r"(?:taxid[=:]|>)(\d+)", re.IGNORECASE)
        chunk_taxids = set(str(t) for t in chunk.taxids)
        with open(chunk.fasta_path, "a", encoding="utf-8") as fout:
            for ref_path in custom_ref_fastas:
                current_hdr: Optional[str] = None
                current_parts: List[str] = []
                taxid_in_chunk = False

                def _flush_custom(hdr: str, parts: List[str], in_chunk: bool) -> int:
                    if not in_chunk or not parts:
                        return 0
                    fout.write(hdr + "\n")
                    fout.write("".join(parts) + "\n")
                    return 1

                with open(ref_path, encoding="utf-8", errors="replace") as fin:
                    for line in fin:
                        line = line.rstrip("\n")
                        if line.startswith(">"):
                            n_custom += _flush_custom(current_hdr or "", current_parts, taxid_in_chunk)
                            current_hdr = line
                            current_parts = []
                            m = _tid_re.search(line)
                            taxid_in_chunk = bool(m and m.group(1) in chunk_taxids)
                        else:
                            current_parts.append(line)
                    n_custom += _flush_custom(current_hdr or "", current_parts, taxid_in_chunk)
        if n_custom:
            log.info("Chunk %s: appended %d custom-ref sequence(s).", chunk.chunk_id, n_custom)

    total_seqs = n_seqs + n_custom
    if total_seqs == 0:
        log.warning("No sequences for chunk %s — no DB built.", chunk.chunk_id)
        return {"chunk_id": chunk.chunk_id, "status": "empty", "n_seqs": 0, "dark_taxids": dark_taxids}

    _write_step_marker(
        chunk.fasta_path, _extraction_metadata,
        result={"total_seqs": total_seqs, "dark_taxids": dark_taxids},
    )

    build_last_db(
        input_fasta=chunk.fasta_path,
        output_prefix=chunk.db_prefix,
        threads=threads_per_chunk,
        verbose=verbose,
    )
    return {"chunk_id": chunk.chunk_id, "status": "built", "n_seqs": total_seqs, "dark_taxids": dark_taxids}


def _write_dark_taxids_tsv(results: List[Dict], output_path: Path) -> int:
    """Write dark_taxids.tsv from aggregated chunk results. Returns count."""
    rows = []
    for r in results:
        for taxid, reason in r.get("dark_taxids", {}).items():
            rows.append((taxid, reason, r["chunk_id"]))
    if not rows:
        return 0
    with open(output_path, "w", encoding="utf-8") as f:
        f.write("taxid\treason\tchunk_id\n")
        for taxid, reason, chunk_id in sorted(rows):
            f.write(f"{taxid}\t{reason}\t{chunk_id}\n")
    return len(rows)


def subsample_fasta_by_taxon(
    input_path: Path,
    output_path: Path,
    max_seqs_per_taxon: int,
) -> Tuple[int, int]:
    """Write a copy of *input_path* keeping ≤ max_seqs_per_taxon seqs per taxid.

    Taxids are parsed from headers like '>ACC|taxid:12345 ...'.
    Returns (n_in, n_out) sequence counts.
    """
    from collections import defaultdict as _dd

    def _taxid_from_header(h: str) -> int:
        for part in h.split("|"):
            if part.startswith("taxid:"):
                m = re.match(r"\d+", part[6:])
                if m:
                    return int(m.group())
        return 0

    counts: Dict[int, int] = _dd(int)
    n_in = n_out = 0
    cur_header: Optional[str] = None
    cur_taxid: int = 0
    cur_lines: List[str] = []

    def _emit(fh, header, taxid, lines):
        nonlocal n_out
        if header is None:
            return
        if taxid == 0 or counts[taxid] < max_seqs_per_taxon:
            counts[taxid] += 1
            fh.write(header + "\n")
            fh.writelines(ln + "\n" for ln in lines)
            n_out += 1

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(input_path) as fh_in, open(output_path, "w") as fh_out:
        for line in fh_in:
            line = line.rstrip()
            if line.startswith(">"):
                _emit(fh_out, cur_header, cur_taxid, cur_lines)
                n_in += 1
                cur_lines = []
                cur_header = line
                cur_taxid = _taxid_from_header(line[1:])
            else:
                cur_lines.append(line)
        _emit(fh_out, cur_header, cur_taxid, cur_lines)

    return n_in, n_out


def _rank_ancestor_resolver(nodes_path: str | Path, diversity_rank: str):
    """Return a memoized ``int_taxid -> int_rank_ancestor`` function.

    Maps a leaf taxid to its ancestor at *diversity_rank* (e.g. "order", or the
    finer "genus" used by the genus-rank UniqWeight pass). If the lineage has no
    node at that exact rank, falls back to the nearest ancestor at any rank
    AT OR COARSER than *diversity_rank* (using the numeric ``_RANK_LEVEL``
    ladder — e.g. a genus-rank request with no genus node falls back to family,
    then order, etc., never skipping straight past family to order); if the
    lineage runs out entirely, falls back to the taxid itself (conservative:
    treats it as its own group, so it is never wrongly merged with unrelated
    taxa).

    Generalizes the previous order-only implementation: the old hardcoded
    "order or higher" fallback set is exactly ``{r for r, lvl in _RANK_LEVEL.items()
    if lvl >= _RANK_LEVEL["order"]}``, so behavior for ``diversity_rank="order"``
    is unchanged. A genus-rank request (``_RANK_LEVEL["genus"] == 7``) now
    correctly stops at the first rank with level >= 7 (subgenus is level 6,
    genus/tribe/family/... are >= 7 — actually subgenus < genus < family), so a
    taxon with only a family-rank node in its lineage (no genus node at all,
    which happens for some NCBI environmental/unclassified nodes) floors at
    family rather than being walked all the way up to order as the previous
    order-only implementation would have done for ANY non-order rank request.
    """
    ranks, parents = load_taxonomy_ranks_and_parents(str(nodes_path))
    target_level = _RANK_LEVEL.get(diversity_rank)
    if target_level is None:
        raise ValueError(
            f"Unknown diversity_rank {diversity_rank!r}. Choose from: {sorted(_RANK_LEVEL)}"
        )
    cache: Dict[int, int] = {}

    def resolve(taxid_int: int) -> int:
        if taxid_int in cache:
            return cache[taxid_int]
        node = str(taxid_int)
        result = taxid_int
        hops = 0
        while node and hops < 200:
            r = ranks.get(node)
            lvl = _RANK_LEVEL.get(r, -1) if r else -1
            if lvl >= target_level:
                result = int(node)
                break
            nxt = parents.get(node)
            if not nxt or nxt == node:
                break
            node = nxt
            hops += 1
        cache[taxid_int] = result
        return result

    return resolve


def _uq_extract_taxid_int(header: str) -> int:
    for part in header.split("|"):
        if part.startswith("taxid:"):
            m = re.match(r"\d+", part[6:])
            if m:
                return int(m.group())
    return 0


def _uq_single_rank_pass(
    fasta_path: Path,
    group_of,
    k: int,
    window_size: int,
    min_store_score: float,
    max_ram_gb: Optional[float],
    mult: int,
    verbose: bool,
    rank_label: str,
    log: "logging.Logger",
) -> Tuple[Dict[Tuple[str, int], float], int, Dict[str, int]]:
    """Run one full (OOM-safe sharded) Pass-1 + Pass-2 build for a single grouping
    function *group_of*, returning ``(row_dict, n_seqs, seq_lengths)``.

    This is the core of ``build_uniqueness_index``'s single-rank build.  ``mult``
    is the Pass-1 RAM-estimate multiplier: 4 for taxonomic-diversity mode (group
    sets are bounded by the ~1400 NCBI orders), 17 for legacy taxid-count mode
    (group sets are bounded by millions of taxids).
    """
    import zlib
    import math

    fasta_bytes = fasta_path.stat().st_size if fasta_path.exists() else 0
    n_shards = 1
    if max_ram_gb and max_ram_gb > 0 and fasta_bytes > 0:
        budget_bytes = max_ram_gb * (1024 ** 3)
        est_peak = mult * fasta_bytes
        n_shards = max(1, int(math.ceil(est_peak / budget_bytes)))

    if verbose:
        log.info("UniqWeight index: scanning %s (k=%d, window=%d, mode=%s, mult=%d, shards=%d)",
                 fasta_path.name, k, window_size, rank_label, mult, n_shards)
        if n_shards > 1:
            log.info("UniqWeight: memory-bounded build — %d shard-passes to fit ~%.0f GB budget "
                     "(est peak %.0f GB unsharded)", n_shards,
                     max_ram_gb, (mult * fasta_bytes) / 1024 ** 3)

    # ── Pass 1 (sharded): build kmer -> n_distinct_groups count map ────────────
    kmer_count: Dict[bytes, int] = {}
    n_seqs = 0

    for shard in range(n_shards):
        kmer_groups: Dict[bytes, Set[int]] = defaultdict(set)

        def _flush(taxid_int, chunks):
            nonlocal n_seqs
            seq = "".join(chunks).upper().encode("ascii")
            seq_len = len(seq)
            if shard == 0:
                n_seqs += 1
            group = group_of(taxid_int)
            for i in range(seq_len - k + 1):
                km = seq[i: i + k]
                if 78 in km:  # 78 = ord('N')
                    continue
                if n_shards > 1 and (zlib.crc32(km) % n_shards) != shard:
                    continue
                kmer_groups[km].add(group)  # noqa: F821 -- ruff false positive: `del kmer_groups`
                # later in this same loop (memory cleanup, see below) makes pyflakes flag every
                # reference to the name, even this one, which always runs well before the del.
                # Confirmed via a minimal repro: this closure-over-a-loop-variable pattern with a
                # later `del` in the same scope runs correctly and isn't flagged by ruff in
                # isolation -- something about this function's broader context trips it here.

        with open(fasta_path) as fh:
            _have = False
            cur_taxid_int = 0
            cur_chunks: List[str] = []
            for line in fh:
                line = line.rstrip()
                if line.startswith(">"):
                    if _have:
                        _flush(cur_taxid_int, cur_chunks)
                        cur_chunks = []
                    cur_taxid_int = _uq_extract_taxid_int(line[1:])
                    _have = True
                else:
                    cur_chunks.append(line)
            if _have:
                _flush(cur_taxid_int, cur_chunks)

        # Reduce this shard's sets to integer counts, then free the sets.
        for km, groups in kmer_groups.items():
            kmer_count[km] = len(groups)
        del kmer_groups

    if verbose:
        log.info("UniqWeight: %d sequences, %d distinct k-mers (%s)", n_seqs, len(kmer_count), rank_label)

    # ── Pass 2: per-window uniqueness scores ──────────────────────────────────
    row_dict: Dict[Tuple[str, int], float] = {}
    seq_lengths: Dict[str, int] = {}

    def _score_windows(acc, chunks):
        seq = "".join(chunks).upper().encode("ascii")
        slen = len(seq)
        seq_lengths[acc] = slen
        n_wins = (slen + window_size - 1) // window_size
        for wi in range(n_wins):
            wstart = wi * window_size
            wend = min(wstart + window_size, slen)
            km_start = max(0, wstart - k + 1)
            km_end = min(slen - k + 1, wend)
            scores = []
            for i in range(km_start, km_end):
                km = seq[i: i + k]
                if 78 in km:  # ord('N')
                    continue
                n_tax = kmer_count.get(km, 0)
                scores.append(1.0 / n_tax if n_tax else 1.0)
            if not scores:
                continue
            mean_score = sum(scores) / len(scores)
            if mean_score < min_store_score:
                key = (acc, wi)
                if key not in row_dict or mean_score < row_dict[key]:
                    row_dict[key] = mean_score

    with open(fasta_path) as fh:
        cur_acc = None
        cur_chunks: List[str] = []
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if cur_acc is not None:
                    _score_windows(cur_acc, cur_chunks)
                    cur_chunks = []
                parts = line[1:].split("|")
                cur_acc = parts[0]
            else:
                cur_chunks.append(line)
        if cur_acc is not None:
            _score_windows(cur_acc, cur_chunks)

    return row_dict, n_seqs, seq_lengths


def build_uniqueness_index(
    fasta_path: Path,
    output_path: Path,
    nodes_path: Optional[str | Path] = None,
    diversity_rank: Optional[str] = None,
    k: int = 21,
    window_size: int = 50,
    min_store_score: float = 0.99,
    max_ram_gb: Optional[float] = None,
    verbose: bool = True,
) -> int:
    """Build a per-position uniqueness index from a reference FASTA.

    For each sequence in *fasta_path*, slides a *window_size*-bp window across
    the sequence and computes the mean uniqueness score of all k-mers overlapping
    that window.

    Two uniqueness definitions are supported:

    * **taxid-count** (default, when *nodes_path*/*diversity_rank* are not given):
      uniqueness of a k-mer = 1 / (number of distinct taxids sharing it).
    * **taxonomic-diversity** (when both *nodes_path* and *diversity_rank* are
      given, e.g. ``diversity_rank="order"``): uniqueness = 1 / (number of
      distinct rank-ancestors sharing it).  A conserved motif shared by 63
      different orders (the fish-clade cross-order signature) scores ~1/63, while
      one shared only by several congeneric species within a single order (the
      sciurid within-order signature, and genuine close-relative TP support)
      scores ~1.0 and is left untouched.  This is what surgically targets the
      severe/distant cross-order FPs without penalising within-order sister taxa.

    Windows with score >= *min_store_score* (essentially 1.0) are not stored —
    they are assumed to be 1.0 at query time.

    The resulting SQLite database at *output_path* has one table::

        CREATE TABLE uniqueness (
            accession TEXT NOT NULL,
            window50  INTEGER NOT NULL,   -- floor(position / window_size)
            score     REAL NOT NULL,
            PRIMARY KEY (accession, window50)
        );

    Returns the number of (accession, window) rows written.

    **OOM protection (memory-bounded build).**  The peak-memory culprit is the
    Pass-1 ``kmer -> set-of-groups`` map.  When *max_ram_gb* is given, Pass 1 is
    split into ``N`` hash-sharded sub-passes over the FASTA: sub-pass *s* only
    accumulates k-mers whose hash falls in shard *s*, so the transient set-map
    holds ~1/N of the k-mers at once.  Each sub-pass then reduces its k-mers to a
    single integer group-count (``kmer -> n_distinct_groups``), discarding the
    sets.  ``N`` is chosen from the estimated peak vs. the budget, so the build
    **fits available memory by trading time (more passes) for RAM — it never
    skips and never silently subsamples.**  The order-diversity variant is far
    lighter than taxid-count (group sets are bounded by the ~1400 NCBI orders,
    not by millions of taxids). Callers should still scope the input FASTA (see
    ``extract_uniweight_scope``) to keep the distinct-k-mer key count — the one
    term sharding cannot shrink — within reach.
    """
    import sqlite3

    fasta_path = Path(fasta_path)
    output_path = Path(output_path)
    log = logging.getLogger(__name__)

    _diversity_mode = bool(nodes_path and diversity_rank)

    if _diversity_mode:
        _group_of = _rank_ancestor_resolver(nodes_path, diversity_rank)
    else:
        _group_of = lambda t: t  # taxid-count mode: group == raw taxid

    mult = 4 if _diversity_mode else 17
    label = f"diversity:{diversity_rank}" if _diversity_mode else "taxid-count"
    row_dict, n_seqs, seq_lengths = _uq_single_rank_pass(
        fasta_path, _group_of, k, window_size, min_store_score,
        max_ram_gb, mult, verbose, label, log,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.exists():
        output_path.unlink()
    con = sqlite3.connect(str(output_path))

    con.execute(
        "CREATE TABLE uniqueness "
        "(accession TEXT NOT NULL, window50 INTEGER NOT NULL, score REAL NOT NULL, "
        "PRIMARY KEY (accession, window50))"
    )
    con.execute("CREATE INDEX idx_acc ON uniqueness(accession)")
    rows = [(acc, wi, score) for (acc, wi), score in row_dict.items()]
    con.executemany("INSERT INTO uniqueness VALUES (?,?,?)", rows)

    if verbose:
        log.info("UniqWeight: %d non-unique windows to store", len(rows))

    # Provenance table so the classifier can verify which variant/params built this
    # index and never again confuse a legacy taxid-count index with a redesigned one.
    con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    variant = "order_diversity" if _diversity_mode else "taxid_count"
    _meta = {
        "variant": variant,
        "diversity_rank": diversity_rank or "",
        "k": str(k),
        "window": str(window_size),
        "n_sequences": str(n_seqs),
        "n_rows": str(len(rows)),
    }
    con.executemany("INSERT INTO meta VALUES (?,?)", list(_meta.items()))
    con.commit()
    con.close()

    if verbose:
        size_mb = output_path.stat().st_size / 1e6
        log.info("UniqWeight index written: %s (%.1f MB)", output_path.name, size_mb)

    return len(rows)


_NETWORK_FS_TYPES = {
    "nfs", "nfs4", "cifs", "smb2", "smbfs", "9p", "afs", "ceph", "glusterfs",
    "fuse.sshfs",
}
# Overridable in tests (monkeypatch this constant) so _filesystem_type() never
# has to touch the real /proc/mounts.
_PROC_MOUNTS_PATH = "/proc/mounts"


def _filesystem_type(path: Path) -> Optional[str]:
    """Best-effort filesystem type of *path*'s mount point, via /proc/mounts.

    Returns None (never raises) if /proc/mounts can't be read -- callers must
    treat None as "unknown, assume local" so this never blocks a run on a
    platform/sandbox where the check itself isn't available.
    """
    try:
        with open(_PROC_MOUNTS_PATH) as fh:
            mounts = [line.split() for line in fh if line.strip()]
    except OSError:
        return None

    path_str = str(path)
    best_mount = ""
    best_type: Optional[str] = None
    for parts in mounts:
        if len(parts) < 3:
            continue
        mount_point, fs_type = parts[1], parts[2]
        matches = path_str == mount_point or path_str.startswith(mount_point.rstrip("/") + "/")
        if matches and len(mount_point) >= len(best_mount):
            best_mount = mount_point
            best_type = fs_type
    return best_type


def _stage_locally_if_networked(index_path: Path) -> Path:
    """Transparently copy *index_path* to local disk if it lives on a network
    filesystem, returning the local copy's path; returns *index_path*
    unchanged otherwise (including on any failure -- degrades to "slow but
    working", never blocks the caller).

    Real incident this fixes: UniqWeight's `.uniqueness.db` is opened for
    many small random-access SQLite reads during classification (one lookup
    per candidate hit). Over NFS, especially under concurrent host load, that
    access pattern is catastrophically slow -- a classify-only rerun observed
    stuck for 2+ hours accumulating <1 CPU-minute before this fix, vs ~44 min
    once the exact same file was staged locally by hand. This makes that
    manual workaround automatic and permanent for every caller of
    load_uniqueness_index() (fillet metagenome/batch/classify all funnel
    through it), instead of relying on someone noticing and re-copying files
    by hand each time it recurs.

    Caching: a staged copy is reused across calls (keyed by the resolved
    source path, invalidated on any source size/mtime change) so repeated
    classify-only reruns against the same DB (e.g. a weight-sweep loop) don't
    re-copy a multi-GB file on every invocation. Copies are written via a
    per-process temp name + atomic rename so two processes staging the same
    file concurrently can never observe a half-written cache entry.
    """
    import shutil

    log = logging.getLogger(__name__)
    if os.environ.get("FILLET_DISABLE_NFS_STAGING"):
        return index_path

    try:
        resolved = index_path.resolve()
    except OSError:
        return index_path

    if _filesystem_type(resolved) not in _NETWORK_FS_TYPES:
        return index_path

    stage_dir = Path(os.environ.get("FILLET_NFS_STAGE_DIR") or tempfile.gettempdir()) / "fillet_nfs_stage"
    try:
        stage_dir.mkdir(parents=True, exist_ok=True)
    except OSError:
        return index_path

    try:
        src_stat = resolved.stat()
    except OSError:
        return index_path

    cache_key = hashlib.sha1(str(resolved).encode()).hexdigest()[:16]
    staged = stage_dir / f"{cache_key}_{resolved.name}"

    try:
        staged_stat = staged.stat()
        if staged_stat.st_size == src_stat.st_size and abs(staged_stat.st_mtime - src_stat.st_mtime) < 2:
            return staged  # cache hit: already staged and matches the source
    except OSError:
        pass  # not staged yet (or stale) -- fall through and (re)copy below

    try:
        free_bytes = shutil.disk_usage(stage_dir).free
    except OSError:
        free_bytes = None
    if free_bytes is not None and free_bytes < src_stat.st_size * 1.1:
        log.warning(
            "Not enough local space to stage %s (need ~%.1f GB, %.1f GB free at %s) "
            "-- using the network path directly (may be slow).",
            resolved, src_stat.st_size / 1e9, free_bytes / 1e9, stage_dir,
        )
        return index_path

    print(
        f"[UniqWeight] {resolved} is on a network filesystem "
        f"({_filesystem_type(resolved)}) -- staging a local copy for fast "
        f"random-access reads: {staged}",
        flush=True,
    )
    tmp_target = staged.with_name(staged.name + f".partial-{os.getpid()}")
    try:
        shutil.copy2(resolved, tmp_target)
        os.replace(tmp_target, staged)
    except OSError as exc:
        log.warning(
            "Failed to stage %s locally (%s) -- using the network path "
            "directly (may be slow).", resolved, exc,
        )
        try:
            tmp_target.unlink(missing_ok=True)
        except OSError:
            pass
        return index_path

    return staged


def load_uniqueness_index(index_path: Path) -> Optional["sqlite3.Connection"]:
    """Open a uniqueness index SQLite file in read-only mode.

    Returns None if *index_path* does not exist or is not a valid SQLite
    uniqueness database (e.g. a legacy .tsv.gz file). Uniqueness weighting
    is silently disabled in those cases.
    The caller is responsible for closing the connection.
    """
    import sqlite3
    import logging

    index_path = Path(index_path)
    if not index_path.exists():
        return None
    index_path = _stage_locally_if_networked(index_path)
    # Fast magic-byte check: SQLite files begin with "SQLite format 3\x00".
    # Gzip files begin with \x1f\x8b.  This prevents sqlite3.connect() from
    # returning a connection that later fails with "file is not a database"
    # when a parameterised query forces the first B-tree page read.
    try:
        with open(index_path, "rb") as _fh:
            if _fh.read(6) != b"SQLite":
                logging.getLogger(__name__).warning(
                    "UniqWeight index at %s is not a SQLite file — "
                    "uniqueness weighting disabled.  "
                    "Pass --uniqweight to 'fillet batch'/'fillet metagenome' (auto-builds the "
                    "index), or build one with tools/build_uniweight_index.py and pass "
                    "--uniqueness-index PATH.  Do NOT pass nt_accession_index.tsv.gz.",
                    index_path,
                )
                return None
    except OSError:
        return None
    try:
        uri = f"file:{index_path}?mode=ro"
        con = sqlite3.connect(uri, uri=True)
        # Probe with a parameterised query to force an actual B-tree read and
        # confirm the schema has the expected uniqueness table + columns.
        con.execute(
            "SELECT score FROM uniqueness WHERE accession=? AND window50=?",
            ("__probe__", -1),
        )
        return con
    except Exception as exc:
        logging.getLogger(__name__).warning(
            "UniqWeight index at %s is not a valid SQLite uniqueness database "
            "(%s) — uniqueness weighting disabled. "
            "Re-build it with tools/build_uniweight_index.py or by re-running with "
            "--uniqweight (auto-build).",
            index_path, exc,
        )
        return None


def read_uniqueness_meta(con: "sqlite3.Connection") -> Dict[str, str]:
    """Return the index's provenance ``meta`` table as a dict (variant, diversity_rank,
    k, window, n_sequences, n_rows).  Returns ``{}`` for a legacy index with no meta
    table or a None connection — callers must tolerate missing keys."""
    if con is None:
        return {}
    try:
        return {str(k): str(v) for k, v in con.execute("SELECT key, value FROM meta").fetchall()}
    except Exception:
        return {}


def extract_uniweight_scope(
    fasta_in: str | Path,
    fasta_out: str | Path,
    max_len: int = 300_000,
) -> Tuple[int, int, int]:
    """Write to *fasta_out* only sequences of length <= *max_len* bp.

    This scopes the (expensive, RAM-bounded) UniqWeight index build to the
    reference class that actually produces the cross-order conserved-motif FPs:
    organellar genomes (animal mitogenomes ~16 kb, chloroplast ~120-160 kb),
    rRNA operons, and single-gene/barcode fragments — all well under 300 kb.
    Multi-Mb nuclear and bacterial chromosomes are excluded: they are not the
    conserved-motif FP source and would blow the k-mer-dictionary RAM ceiling.

    Streams the FASTA (never holds >1 sequence in memory) so it is safe on the
    full 144 GB combined FASTA.  Returns ``(n_in, n_out, bytes_out)``.
    """
    fasta_in = Path(fasta_in)
    fasta_out = Path(fasta_out)
    fasta_out.parent.mkdir(parents=True, exist_ok=True)

    n_in = n_out = bytes_out = 0
    header: Optional[str] = None
    seq_lines: List[str] = []
    seq_len = 0

    def _emit(out) -> int:
        nonlocal n_out, bytes_out
        if header is None:
            return 0
        if 0 < seq_len <= max_len:
            block = header + "".join(seq_lines)
            out.write(block)
            n_out += 1
            bytes_out += len(block)
        return 0

    with open(fasta_in, "r", encoding="utf-8", errors="replace") as fin, \
         open(fasta_out, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                _emit(fout)
                n_in += 1
                header = line
                seq_lines = []
                seq_len = 0
            else:
                seq_lines.append(line)
                seq_len += len(line.strip())
        _emit(fout)

    return n_in, n_out, bytes_out


def lookup_uniqueness(
    con: "sqlite3.Connection",
    accession: str,
    sstart: int,
    send: int,
    window_size: int = 50,
    default: float = 1.0,
) -> float:
    """Return mean uniqueness score for windows of *accession* covered by [sstart, send].

    Missing windows (not stored in the index) are assumed to have score 1.0 (fully unique).
    Returns *default* if *con* is None or no rows match.
    """
    if con is None:
        return default
    win_lo = sstart // window_size
    win_hi = send // window_size
    rows = con.execute(
        "SELECT score FROM uniqueness WHERE accession=? AND window50 BETWEEN ? AND ?",
        (accession, win_lo, win_hi),
    ).fetchall()
    if not rows:
        return default
    covered = win_hi - win_lo + 1
    stored_sum = sum(r[0] for r in rows)
    # Unstored windows default to 1.0
    return (stored_sum + (covered - len(rows))) / covered


def build_chunked_db(
    plan: List[ChunkSpec],
    blast_db_dir: str | Path,
    threads: int = 16,
    parallel_chunks: int = 1,
    verbose: bool = True,
    max_seqs_per_taxon: Optional[int] = None,
    force_rebuild: bool = False,
    custom_ref_fastas: Optional[List[str | Path]] = None,
    min_seq_length: int = 0,
    ref_mode: Optional[str] = None,
    nt_index_path: Optional[str | Path] = None,
    dark_taxids_tsv: Optional[Path] = None,
    dedup_similarity: float = 0.90,
    taxon_kingdoms: Optional[Dict[str, str]] = None,
    mask_cp_ir: bool = False,
) -> List[Dict[str, Any]]:
    """Build all chunk LAST DBs, optionally in parallel.

    Parameters
    ----------
    parallel_chunks : How many chunks to build simultaneously.  Each chunk's
        lastdb gets ``threads // parallel_chunks`` threads (minimum 1).
        Default 1 (sequential).  Set higher on machines with many cores and
        enough RAM to hold multiple suffix arrays simultaneously.
    max_seqs_per_taxon : Per-taxon sequence cap passed through to blastdbcmd
        extraction.  Prevents NT-abundance bias where highly sequenced taxa
        (e.g. humans, common bacteria) dominate LAST alignment hits.
    force_rebuild : Rebuild even if lastdb files already exist for a chunk.
        Use when re-running --from-stage build-db to replace an existing DB.
    custom_ref_fastas : Extra FASTA files to inject into each chunk whose
        taxid set contains the sequence's taxid.  Sequences without a
        recognisable taxid in the header are added to every chunk.
    min_seq_length : Sequences shorter than this (bp) are dropped before the
        per-taxon cap is applied.  Prevents short low-information sequences
        (107 bp ncRNA, ESTs) from consuming cap slots ahead of longer, more
        informative sequences (mitochondrial genomes, mRNA transcripts).
        Default 0 (no filter).  Recommended: 300 for metagenomics.
    """
    n = len(plan)
    threads_per_chunk = max(1, threads // max(1, parallel_chunks))
    results: List[Dict[str, Any]] = []

    if verbose:
        print(f"  Building {n} chunk DB(s) ({parallel_chunks} parallel, "
              f"{threads_per_chunk} threads each) …", flush=True)

    if parallel_chunks <= 1:
        for i, chunk in enumerate(plan, 1):
            if verbose:
                print(f"  Chunk {i}/{n}: {chunk.chunk_id} ({len(chunk.taxids):,} taxids)", flush=True)
            r = _build_one_chunk(chunk, blast_db_dir, threads_per_chunk,
                                 verbose=False, max_seqs_per_taxon=max_seqs_per_taxon,
                                 force_rebuild=force_rebuild,
                                 custom_ref_fastas=custom_ref_fastas,
                                 min_seq_length=min_seq_length,
                                 ref_mode=ref_mode,
                                 nt_index_path=nt_index_path,
                                 dedup_similarity=dedup_similarity,
                                 taxon_kingdoms=taxon_kingdoms,
                                 mask_cp_ir=mask_cp_ir)
            results.append(r)
            if verbose:
                status = r["status"]
                n_seqs = r.get("n_seqs", 0)
                print(f"    → {status}  ({n_seqs:,} seqs)", flush=True)
    else:
        with ThreadPoolExecutor(max_workers=parallel_chunks) as pool:
            future_to_chunk = {
                pool.submit(
                    _build_one_chunk, chunk, blast_db_dir, threads_per_chunk,
                    False,
                    max_seqs_per_taxon, force_rebuild, custom_ref_fastas,
                    min_seq_length, ref_mode, nt_index_path, dedup_similarity,
                    taxon_kingdoms, mask_cp_ir,
                ): (i, chunk)
                for i, chunk in enumerate(plan, 1)
            }
            done_count = 0
            for future in as_completed(future_to_chunk):
                i, chunk = future_to_chunk[future]
                try:
                    r = future.result()
                except Exception as exc:
                    r = {"chunk_id": chunk.chunk_id, "status": "error", "error": str(exc), "dark_taxids": {}}
                    log.error("Chunk %s failed: %s", chunk.chunk_id, exc)
                results.append(r)
                done_count += 1
                if verbose:
                    status = r["status"]
                    n_seqs = r.get("n_seqs", 0)
                    print(f"  [{done_count}/{n}] {chunk.chunk_id}: {status} ({n_seqs:,} seqs)", flush=True)

    if dark_taxids_tsv is not None:
        n_dark = _write_dark_taxids_tsv(results, dark_taxids_tsv)
        if n_dark > 0:
            log.info(
                "Dark taxids: %d taxid(s) had no qualifying sequences — written to %s",
                n_dark, dark_taxids_tsv,
            )

    return results


def align_chunked(
    plan: List[ChunkSpec],
    query_fasta: Path,
    outdir: Path,
    threads: int = 16,
    parallel_chunks: int = 1,
    last_train_file: Optional[str] = None,
    last_min_score: Optional[int] = None,
    last_m: Optional[int] = None,
    last_whole_read: bool = True,
    evalue: str = "1e-5",
    max_target_seqs: int = 2000,
    chunk_size: int = 50000,
    resume: bool = True,
    keep_chunk_mafs: bool = True,
    verbose: bool = True,
    # Same "a LiveBatchDisplay footer is already showing this" signal used by
    # metagenome.py/align.py/cli.py (see align.py's run_chunked_alignment
    # docstring) -- suppresses the per-chunk "Aligning chunk N/M" announcement
    # lines below, which otherwise repeat once per chunk per library and flood
    # the scrollback the footer exists to avoid. The one-time "Aligning
    # against N chunk DB(s)" summary line is kept either way (fires once per
    # library, not per chunk).
    live_display_active: bool = False,
) -> List[Path]:
    """Align query FASTA against each chunk DB; return list of chunk MAF paths.

    Skips chunks whose DB was empty (no .suf/.bck/etc. LAST index file --
    see _db_chunk_exists).  Optionally runs multiple
    chunks in parallel (each chunk's lastal uses threads // parallel_chunks threads).
    Returns paths to chunk MAF files (existing for skip-if-exists, generated otherwise).
    """
    from .align import run_chunked_alignment

    maf_dir = outdir / "chunk_mafs"
    maf_dir.mkdir(parents=True, exist_ok=True)

    # Filter plan to chunks that have a built DB
    active_chunks = [c for c in plan if _db_chunk_exists(c.db_prefix)]
    if verbose:
        skipped = len(plan) - len(active_chunks)
        print(f"  Aligning against {len(active_chunks)} chunk DB(s)"
              + (f" ({skipped} skipped — empty)" if skipped else ""), flush=True)

    threads_per_chunk = max(1, threads // max(1, parallel_chunks))

    def _align_one(chunk: ChunkSpec) -> Path:
        maf_path = maf_dir / f"{chunk.chunk_id}.maf"
        if resume and maf_path.exists() and maf_path.stat().st_size > 0:
            return maf_path
        workdir = maf_dir / f"work_{chunk.chunk_id}"
        run_chunked_alignment(
            aligner="last",
            query=query_fasta,
            output=maf_path,
            workdir=workdir,
            last_db_prefix=str(chunk.db_prefix),
            last_train_file=last_train_file,
            last_min_score=last_min_score,
            last_m=last_m,
            last_whole_read=last_whole_read,
            last_output_format="maf",
            evalue=evalue,
            max_target_seqs=max_target_seqs,
            chunk_size=chunk_size,
            threads=threads_per_chunk,
            resume=resume,
            verbose=False,
        )
        return maf_path

    chunk_maf_paths: List[Path] = []

    if parallel_chunks <= 1:
        for i, chunk in enumerate(active_chunks, 1):
            if verbose and not live_display_active:
                print(f"  Aligning chunk {i}/{len(active_chunks)}: {chunk.chunk_id}", flush=True)
            maf_path = _align_one(chunk)
            chunk_maf_paths.append(maf_path)
    else:
        with ThreadPoolExecutor(max_workers=parallel_chunks) as pool:
            future_to_chunk = {
                pool.submit(_align_one, chunk): (i, chunk)
                for i, chunk in enumerate(active_chunks, 1)
            }
            done_count = 0
            chunk_maf_paths_by_idx: Dict[int, Path] = {}
            for future in as_completed(future_to_chunk):
                i, chunk = future_to_chunk[future]
                try:
                    maf_path = future.result()
                except Exception as exc:
                    log.error("Alignment of chunk %s failed: %s", chunk.chunk_id, exc)
                    raise
                chunk_maf_paths_by_idx[i] = maf_path
                done_count += 1
                if verbose and not live_display_active:
                    print(f"  [{done_count}/{len(active_chunks)}] {chunk.chunk_id} aligned", flush=True)
            # Return in deterministic order
            chunk_maf_paths = [chunk_maf_paths_by_idx[i] for i in sorted(chunk_maf_paths_by_idx)]

    return chunk_maf_paths


def merge_chunked_mafs(
    chunk_maf_paths: List[Path],
    output_maf: Path,
    max_target_seqs: int = 2000,
    verbose: bool = True,
) -> int:
    """Merge per-chunk MAF files into one, keeping globally top-N hits per read.

    Each reference sequence lives in exactly one chunk, so the same (read, ref)
    pair cannot appear in two chunk MAFs.  However a *read* (query) can appear in
    multiple chunks when it has alignments to both Bacteria and Eukaryota refs.
    The previous streaming design only grouped contiguous runs of the same read_id,
    so a read that appeared in chunk1 and later in chunk2 was written out twice and
    classified twice — inflating read counts by up to ~18% on mixed-kingdom runs.

    Fix: collect ALL alignment blocks for every read_id across all chunks in a
    dict, then write them in first-seen order.  Memory cost is O(total alignment
    blocks kept), bounded by n_reads × max_target_seqs × ~300 bytes per block.

    Returns the number of alignment blocks written.
    """
    output_maf.parent.mkdir(parents=True, exist_ok=True)
    tmp = output_maf.with_suffix(".tmp")

    # read_id → list of (score, raw_lines)
    all_blocks: Dict[str, List[Tuple[float, List[str]]]] = {}
    read_order: List[str] = []  # first-seen order for deterministic output
    maf_header: Optional[str] = None

    def _accumulate(read_id: str, score: float, lines: List[str]) -> None:
        if read_id not in all_blocks:
            all_blocks[read_id] = []
            read_order.append(read_id)
        bucket = all_blocks[read_id]
        # Enforce per-read cap during accumulation to bound memory
        if len(bucket) < max_target_seqs:
            bucket.append((score, lines))
        else:
            # Replace the worst block if this one is better
            min_score = min(b[0] for b in bucket)
            if score > min_score:
                worst = next(i for i, b in enumerate(bucket) if b[0] == min_score)
                bucket[worst] = (score, lines)

    for maf_path in chunk_maf_paths:
        if not maf_path.exists() or maf_path.stat().st_size == 0:
            continue

        with maf_path.open("r", encoding="utf-8", errors="replace") as fin:
            block_lines: List[str] = []
            block_score: float = 0.0
            block_read_id: Optional[str] = None

            def _save_pending() -> None:
                if block_lines and block_read_id is not None:
                    _accumulate(block_read_id, block_score, list(block_lines))

            for raw_line in fin:
                line = raw_line

                if line.startswith("#"):
                    if maf_header is None:
                        maf_header = line
                    continue

                if line.startswith("a "):
                    _save_pending()
                    block_lines = [line]
                    block_score = 0.0
                    block_read_id = None
                    for tok in line.split():
                        if tok.startswith("score="):
                            try:
                                block_score = float(tok[6:])
                            except ValueError:
                                pass

                elif line.startswith("s ") and block_lines:
                    block_lines.append(line)
                    if block_read_id is None:
                        s_count = sum(1 for l in block_lines if l.startswith("s "))
                        if s_count == 2:
                            parts = line.split()
                            if len(parts) >= 2:
                                block_read_id = parts[1]

                elif line.strip() == "" and block_lines:
                    _save_pending()
                    block_lines = []
                    block_score = 0.0
                    block_read_id = None

                else:
                    if block_lines:
                        block_lines.append(line)

            # End of file
            _save_pending()

    # Write merged MAF in first-seen read order
    total_written = 0
    with tmp.open("w", encoding="utf-8") as fout:
        if maf_header is not None:
            fout.write(maf_header)
        for read_id in read_order:
            blocks = all_blocks.pop(read_id)
            blocks.sort(key=lambda x: x[0], reverse=True)
            for _, lines in blocks[:max_target_seqs]:
                fout.write("".join(lines))
                fout.write("\n")
                total_written += 1

    tmp.replace(output_maf)

    if verbose:
        log.info("merge_chunked_mafs: wrote %d blocks → %s", total_written, output_maf)

    return total_written


def show_chunk_options_menu(
    options_info: Dict[str, Any],
    yes: bool = False,
    timeout_sec: int = 1800,
    n_expanded: int = 0,
    n_seeds: int = 0,
) -> int:
    """Display the chunked-DB strategy options table; return the chosen option index.

    When *yes* is True or stdin is not a TTY, auto-selects the first safe option
    without prompting.  Returns the 0-based index into options_info["options"].
    """
    options = options_info["options"]
    available_gb = options_info.get("available_gb", 0.0)

    def _fmt_gb(gb: float) -> str:
        return f"{gb:.1f} GB" if gb < 1000 else f"{gb/1024:.1f} TB"

    def _fmt_time(minutes: float) -> str:
        h = int(minutes // 60)
        m = int(minutes % 60)
        return f"{h}h {m:02d}m" if h else f"{m}m"

    # Find best safe option (first "safe" in the list)
    safe_idxs = [i for i, o in enumerate(options) if o["risk"] == "safe"]
    auto_idx = safe_idxs[0] if safe_idxs else len(options) - 1

    if yes or not sys.stdin.isatty():
        log.info(
            "show_chunk_options_menu: auto-selecting option %d (%s) — "
            "non-interactive or --yes.",
            auto_idx + 1, options[auto_idx]["rank"],
        )
        return auto_idx

    BAR = "═" * 78
    bold = "\033[1m" if sys.stderr.isatty() else ""
    cyan = "\033[96m" if sys.stderr.isatty() else ""
    reset = "\033[0m" if sys.stderr.isatty() else ""
    yellow = "\033[93m" if sys.stderr.isatty() else ""

    header = (
        f"\n{cyan}╔{BAR}╗\n"
        f"║  {bold}Fillet — Reference DB strategy{reset}{cyan}{'':48}║\n"
        f"║  Seeds: {n_seeds:,}  |  Expanded: {n_expanded:,}  |  RAM available: {_fmt_gb(available_gb)}{'':20}║\n"
        f"╠{BAR}╣\n"
        f"║  {'#':<4}  {'Rank':<14}  {'DBs':>5}  {'Max chunk':>12}  {'Peak RAM':>10}  {'Time':>10}  {'Risk':<10}║\n"
        f"║  {'─'*4}  {'─'*14}  {'─'*5}  {'─'*12}  {'─'*10}  {'─'*10}  {'─'*10}║\n"
    )
    sys.stderr.write(header)

    for i, o in enumerate(options):
        marker = f"{bold}✓{reset}{cyan}" if o["risk"] == "safe" else " "
        risk_col = {"safe": "safe", "moderate": f"{yellow}moderate{reset}{cyan}", "high": "\033[91mHIGH\033[0m\033[96m"}.get(o["risk"], o["risk"])
        line = (
            f"║  [{i+1}] {marker} {o['rank']:<14}  {o['n_chunks']:>5,}  "
            f"{_fmt_gb(o['est_fasta_gb']):>12}  {_fmt_gb(o['est_ram_gb']):>10}  "
            f"{_fmt_time(o['est_time_min']):>10}  {risk_col:<10}║\n"
        )
        sys.stderr.write(line)

    sys.stderr.write(f"╠{BAR}╣\n")
    sys.stderr.write(f"║  Auto-select in {timeout_sec//60} min → option [{auto_idx+1}] ({options[auto_idx]['rank']}){'':30}║\n")
    sys.stderr.write(f"╚{BAR}╝{reset}\n")

    deadline = time.time() + timeout_sec
    while True:
        remaining = max(0, int(deadline - time.time()))
        mins, secs = divmod(remaining, 60)
        prompt = f"Enter choice [1-{len(options)}] (auto in {mins:02d}:{secs:02d}): "
        sys.stderr.write(f"\r{prompt}")
        sys.stderr.flush()

        import select
        readable, _, _ = select.select([sys.stdin], [], [], 1.0)
        if readable:
            try:
                choice = sys.stdin.readline().strip()
            except (EOFError, KeyboardInterrupt):
                sys.stderr.write(f"\n[Fillet] Auto-selecting option [{auto_idx+1}].\n")
                return auto_idx
            if choice.isdigit():
                idx = int(choice) - 1
                if 0 <= idx < len(options):
                    sys.stderr.write(f"\n[Fillet] Selected option [{idx+1}]: {options[idx]['rank']}.\n")
                    return idx
            sys.stderr.write(f"  Please enter 1–{len(options)}.\n")

        if time.time() >= deadline:
            sys.stderr.write(f"\n[Fillet] Timeout — auto-selecting option [{auto_idx+1}] "
                             f"({options[auto_idx]['rank']}).\n")
            return auto_idx


# ---------------------------------------------------------------------------
# Barcode locus index
# ---------------------------------------------------------------------------

import re as _re

def _rrna_pattern(n: str) -> _re.Pattern:
    """Match e.g. '16S rRNA' AND the (very common, GenBank-standard) spelled-out
    '16S ribosomal RNA' form, PLUS 'rDNA'/'ribosomal DNA' phrasing (the same
    physical locus, described via the gene's DNA rather than its RNA product --
    a real, common GenBank title synonym, already accepted as a barcode-
    eligibility signal by _BARCODE_KW but previously unrecognized here), in
    either word order, with loose separators."""
    rrna = r'(?:rRNA|ribosomal(?:\s+RNA)?|rDNA|ribosomal\s+DNA)'
    return _re.compile(rf'\b{n}S\b.{{0,25}}{rrna}|{rrna}.{{0,25}}\b{n}S\b', _re.I)


_BARCODE_PATTERNS: List[Tuple[_re.Pattern, str]] = [
    # rbcL: abbreviation + "ribulose" (bisphosphate carboxylase/RuBisCO large
    # subunit's spelled-out common name) -- already accepted as a barcode-
    # eligibility keyword by _BARCODE_KW, extended here so it resolves to its
    # own real locus key instead of falling into the shared unrecognized
    # bucket.
    (_re.compile(r'\brbcL\b|ribulose', _re.I), 'rbcL'),
    # matK: abbreviation + spelled-out "maturase K" (same eligibility/cap-key
    # gap as rbcL above).
    (_re.compile(r'\bmatK\b|maturase\s*K\b', _re.I), 'matK'),
    # trnL: abbreviation + spelled-out "tRNA-Leu"/"tRNA Leu" (same gap).
    (_re.compile(r'\btrnL\b|tRNA[\s-]?Leu\b', _re.I), 'trnL'),
    (_re.compile(r'\btrnH\b', _re.I), 'trnH'),
    (_re.compile(r'\btrnS\b', _re.I), 'trnS'),
    (_re.compile(r'\bpsbA\b', _re.I), 'psbA'),
    (_re.compile(r'\bpsbB\b', _re.I), 'psbB'),
    (_re.compile(r'\brpoB\b', _re.I), 'rpoB'),
    (_re.compile(r'\brpoC\b', _re.I), 'rpoC'),
    (_re.compile(r'\batpB\b', _re.I), 'atpB'),
    # 12S rRNA: a primary animal mitochondrial barcode locus (alongside 16S/cytb/
    # COI), needed for whole-mitogenome locus identification since 12S is one
    # of the loci the gene-locus-naming exemplar alignment
    # (write_gene_loci_from_db) targets.
    (_rrna_pattern('12'), '12S_rRNA'),
    (_rrna_pattern('16'), '16S_rRNA'),
    (_rrna_pattern('18'), '18S_rRNA'),
    (_rrna_pattern('28'), '28S_rRNA'),
    (_rrna_pattern('23'), '23S_rRNA'),
    # ITS: abbreviation + spelled-out "internal transcribed spacer" (same
    # eligibility/cap-key gap as rbcL/matK/trnL above).
    (_re.compile(r'\bITS[12]?\b|internal\s+transcribed\s+spacer', _re.I), 'ITS'),
    # COI: abbreviations (COI/CO1/cox1/coxI) + spelled-out "cytochrome (c) oxidase
    # subunit I/1" -- GenBank titles commonly insert "c" and use flexible spacing,
    # which the original single-`.`-per-gap pattern missed entirely.
    (_re.compile(r'\bCOI\b|\bCO1\b|\bcox\s*[I1]\b|cytochrome\s+c?\s*oxidase\s+subunit\s+[I1]\b', _re.I), 'COI'),
    # cytb: spelled-out "cytochrome b" (loose spacing) + abbreviations "cytb"/"cyt b".
    (_re.compile(r'\bcytb\b|\bcyt\.?\s*b\b|cytochrome\s+b\b', _re.I), 'cytb'),
    # ND2: NADH dehydrogenase subunit 2 -- a real, distinct animal
    # mitochondrial barcode locus already accepted by _BARCODE_KW's
    # eligibility set but previously unrecognized here, collapsing into the
    # shared unrecognized-locus bucket alongside every other unmatched
    # barcode and defeating barcode_per_locus_cap's whole point.
    (_re.compile(r'\bND2\b|NADH\s+dehydrogenase\s+subunit\s+2\b', _re.I), 'ND2'),
    # D-loop / control region: two common, synonymous GenBank title
    # phrasings for the same physical mitochondrial displacement-loop locus
    # -- mapped to one shared key (same gap as ND2 above).
    (_re.compile(r'\bD-loop\b|\bcontrol\s+region\b', _re.I), 'D-loop'),
]

# Titles containing these terms describe a genuine (possibly small) complete genome,
# chromosome, or plasmid rather than a single-gene barcode fragment -- excluded from
# the short-reference fallback below even when short (e.g. viroids, small ssDNA viruses).
_GENOME_TITLE_EXCLUSION_RE = _re.compile(
    r'\b(?:complete genome|genome assembly|chromosome|plasmid|'
    r'whole genome shotgun|scaffold|contig)\b', _re.I,
)

# References shorter than this with no keyword match and no genome-like title are
# treated as an unrecognized single-gene/barcode fragment (e.g. non-English gene
# naming, unusual header phrasing) rather than left at full (unweighted) trust.
_SHORT_UNCLASSIFIED_MAX_LEN = 2000


def _classify_barcode_locus(title: str, length: int = 0) -> str:
    """Return locus type string if *title* matches a known barcode marker, else ''.

    *length* (bases, from the FASTA itself) enables a fallback: a short reference
    with no keyword match is still probably a single-gene fragment whose header
    just doesn't use a recognized gene-name keyword, so it's classified as
    "short_unclassified" (weighted via `_LOCUS_FULL_LENGTH_DEFAULT` downstream)
    rather than left fully trusted. Genome/chromosome/plasmid titles are excluded
    from this fallback regardless of length.
    """
    for pat, locus in _BARCODE_PATTERNS:
        if pat.search(title):
            return locus
    if 0 < length < _SHORT_UNCLASSIFIED_MAX_LEN and not _GENOME_TITLE_EXCLUSION_RE.search(title):
        return "short_unclassified"
    return ""


def build_barcode_index(
    fasta_path: Path,
    blast_db_dir: str | Path,
    output_tsv: Path,
    verbose: bool = False,
    mismatch_report: Optional[Dict[str, Any]] = None,
) -> int:
    """Build a barcode-locus annotation TSV for all sequences in *fasta_path*.

    For each sequence in the FASTA, queries blastdbcmd for its title and
    checks whether the title matches a known barcode marker pattern (rbcL,
    matK, 16S rRNA, COI, etc.).  Sequence length is read directly from the
    FASTA itself (not blastdbcmd) so a near-full-length barcode gene can
    later be weighted less harshly than a short PCR-amplicon-sized fragment
    of the same locus.  Writes a TSV::

        accession  is_barcode  locus_type  length

    where ``is_barcode`` is ``1`` if the sequence is a barcode locus, ``0``
    otherwise, ``locus_type`` is the matched locus name or empty string, and
    ``length`` is the sequence length in bases.

    Parameters
    ----------
    fasta_path:
        Path to the combined FASTA used to build the LAST database.
    blast_db_dir:
        Directory containing the NCBI NT BLAST database.
    output_tsv:
        Destination path for the TSV.
    verbose:
        Print progress.
    mismatch_report:
        Optional dict, populated in place with
        ``{"n_mismatched", "n_missing", "examples"}`` -- see the module-level
        note on ``_fetch_sequences_by_accession`` for what these mean. Purely
        additive/optional; a summary is always logged regardless of whether
        this is passed.

    Returns
    -------
    int
        Number of barcode sequences found.
    """
    import shutil
    import tempfile

    fasta_path = Path(fasta_path)
    output_tsv = Path(output_tsv)
    blast_db_dir = str(blast_db_dir)

    # Collect accessions + sequence lengths from the FASTA itself.
    accessions: List[str] = []
    lengths: Dict[str, int] = {}
    _cur_acc: Optional[str] = None
    _cur_len = 0
    with open(fasta_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if _cur_acc is not None:
                    lengths[_cur_acc] = _cur_len
                header = line[1:].strip()
                # Strip |taxid:... suffix to get bare accession
                _cur_acc = header.split("|taxid:", 1)[0] if "|taxid:" in header else header
                accessions.append(_cur_acc)
                _cur_len = 0
            else:
                _cur_len += len(line.strip())
        if _cur_acc is not None:
            lengths[_cur_acc] = _cur_len

    if not accessions:
        output_tsv.write_text("accession\tis_barcode\tlocus_type\tlength\n", encoding="utf-8")
        return 0

    blastdbcmd = shutil.which("blastdbcmd")
    if blastdbcmd is None:
        log.warning("blastdbcmd not found — barcode index not built.")
        output_tsv.write_text("accession\tis_barcode\tlocus_type\tlength\n", encoding="utf-8")
        return 0

    if verbose:
        print(f"     Building barcode index for {len(accessions):,} sequences ...", flush=True)

    # Query blastdbcmd for titles, with -target_only (see
    # _fetch_sequences_by_accession()'s docstring: without it, an accession
    # sharing a byte-identical sequence with other submissions returns every
    # sibling accession too, which is benign and not database corruption).
    # Validated the same way as _fetch_sequences_by_accession(): blastdbcmd
    # -entry_batch's output order is not guaranteed to match input order, and
    # a genuinely broken accession index can still return a title/record for
    # a completely different, unrequested accession (exit 0, no error). Any
    # returned line whose accession is not in the requested set is dropped
    # (never stored in *titles*, so it can never taint that accession's
    # barcode classification) and logged as an anomaly; requested accessions
    # with no returned line at all are logged at lower severity (may be
    # legitimately absent).
    requested_set = set(accessions)
    titles: Dict[str, str] = {}
    n_mismatched = 0
    mismatch_examples: List[Dict[str, Any]] = []
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as fh:
        entry_file = fh.name
        for acc in accessions:
            fh.write(acc + "\n")

    env = os.environ.copy()
    env["BLASTDB"] = blast_db_dir
    try:
        try:
            result = subprocess.run(
                [blastdbcmd, "-db", "nt", "-entry_batch", entry_file,
                 "-target_only", "-outfmt", "%a\t%t"],
                env=env, capture_output=True, text=True,
                timeout=_BLASTDBCMD_BATCH_TIMEOUT_SEC,
            )
        except subprocess.TimeoutExpired:
            log.warning(
                "build_barcode_index: blastdbcmd -entry_batch timed out after %ss on "
                "%d accessions against %s -- this batch's titles will be treated as "
                "empty/unclassified rather than hanging the build indefinitely. This "
                "may indicate a corrupted/lock-contended BLAST DB volume; run "
                "`fillet check-db --blast-db-dir %s` to investigate.",
                _BLASTDBCMD_BATCH_TIMEOUT_SEC, len(accessions), blast_db_dir, blast_db_dir,
            )
            result = subprocess.CompletedProcess(args=[], returncode=1, stdout="", stderr="")
        for line in result.stdout.splitlines():
            parts = line.split("\t", 1)
            if len(parts) != 2:
                continue
            acc, title = parts[0].strip(), parts[1].strip()
            if acc not in requested_set:
                n_mismatched += 1
                if len(mismatch_examples) < 5:
                    mismatch_examples.append({"unexpected_accession": acc, "title": title})
                log.warning(
                    "build_barcode_index: blastdbcmd returned accession %r which is "
                    "NOT among the %d requested accessions -- excluding it from the "
                    "barcode index. This is the signature of a corrupted/defective "
                    "BLAST database volume, not a Fillet bug. Run `fillet check-db "
                    "--blast-db-dir %s` to investigate.",
                    acc, len(requested_set), blast_db_dir,
                )
                continue
            titles[acc] = title
    finally:
        try:
            os.unlink(entry_file)
        except OSError:
            pass

    missing_accs = requested_set - titles.keys()
    if missing_accs:
        log.info(
            "build_barcode_index: %d/%d requested accessions had no title record at "
            "all from blastdbcmd (may be legitimately absent, or accession-index/DB "
            "drift) -- e.g. %s",
            len(missing_accs), len(requested_set), sorted(missing_accs)[:3],
        )
    if n_mismatched:
        log.warning(
            "build_barcode_index: %d total record(s) returned WRONG/unrequested "
            "accessions from blastdbcmd -entry_batch and were excluded. This strongly "
            "suggests a corrupted BLAST database volume. Run `fillet check-db "
            "--blast-db-dir %s` to investigate before trusting downstream results.",
            n_mismatched, blast_db_dir,
        )
    if mismatch_report is not None:
        mismatch_report.update(
            n_mismatched=n_mismatched, n_missing=len(missing_accs),
            examples=mismatch_examples,
        )

    # Write TSV
    n_barcode = 0
    with open(output_tsv, "w", encoding="utf-8") as out:
        out.write("accession\tis_barcode\tlocus_type\tlength\n")
        for acc in accessions:
            title = titles.get(acc, "")
            locus = _classify_barcode_locus(title, lengths.get(acc, 0))
            is_bc = 1 if locus else 0
            n_barcode += is_bc
            out.write(f"{acc}\t{is_bc}\t{locus}\t{lengths.get(acc, 0)}\n")

    if verbose:
        print(f"     Barcode index: {n_barcode:,}/{len(accessions):,} barcode sequences → {output_tsv.name}", flush=True)

    return n_barcode


def write_organelle_ref_index(
    fasta_path: Path,
    blast_db_dir: str | Path,
    output_tsv: Path,
    verbose: bool = False,
) -> int:
    """Build the organelle-reference sidecar TSV (``<prefix>.organelle_refs.tsv``)
    for all sequences in *fasta_path* that RefKing's own tiering already
    classifies as Tier-1 mitochondrial/plastid genomes (``classify_sequence_tier()``).

    This is deliberately the SAME Tier-1 "mito"/"plastid" classification
    RefKing already computes for reference-selection purposes -- reused here,
    not re-derived -- so building this sidecar cannot disagree with what
    RefKing itself decided was an organelle genome. Mirrors
    ``build_barcode_index()``'s structure exactly (read accessions+lengths
    from the FASTA, one ``blastdbcmd -entry_batch`` call for titles), see that
    function's docstring for the accession/title mismatch-handling details
    (identical here).

    Written schema: ``accession\\tsubtype\\tlength`` (subtype is "mito",
    "plastid", "mito_partial", or "plastid_partial" -- the last two are a
    near-complete organelle genome titled "partial genome" rather than
    "complete genome"/"complete sequence", see classify_sequence_tier();
    non-organelle sequences are simply absent from the file, same convention
    as ``BarcodeIndex``'s ``is_barcode==0`` rows being excluded from
    meaningful lookups).

    Consumed by ``io.OrganelleRefIndex`` / ``organelle_locus.py``: a whole
    organelle genome is one non-recombining molecule, so hits landing
    anywhere on it are much weaker independent corroborating evidence than
    the same breadth across independent nuclear loci -- but the existing
    breadth/gini stack metrics have no way to know a given reference IS an
    organelle genome at all without this sidecar.

    Returns the number of organelle sequences found.
    """
    import shutil
    import tempfile

    fasta_path = Path(fasta_path)
    output_tsv = Path(output_tsv)
    blast_db_dir = str(blast_db_dir)

    accessions: List[str] = []
    lengths: Dict[str, int] = {}
    _cur_acc: Optional[str] = None
    _cur_len = 0
    with open(fasta_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if _cur_acc is not None:
                    lengths[_cur_acc] = _cur_len
                header = line[1:].strip()
                _cur_acc = header.split("|taxid:", 1)[0] if "|taxid:" in header else header
                accessions.append(_cur_acc)
                _cur_len = 0
            else:
                _cur_len += len(line.strip())
        if _cur_acc is not None:
            lengths[_cur_acc] = _cur_len

    if not accessions:
        output_tsv.write_text("accession\tsubtype\tlength\n", encoding="utf-8")
        return 0

    blastdbcmd = shutil.which("blastdbcmd")
    if blastdbcmd is None:
        log.warning("blastdbcmd not found — organelle-ref index not built.")
        output_tsv.write_text("accession\tsubtype\tlength\n", encoding="utf-8")
        return 0

    if verbose:
        print(f"     Building organelle-ref index for {len(accessions):,} sequences ...", flush=True)

    requested_set = set(accessions)
    titles: Dict[str, str] = {}
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as fh:
        entry_file = fh.name
        for acc in accessions:
            fh.write(acc + "\n")

    env = os.environ.copy()
    env["BLASTDB"] = blast_db_dir
    try:
        try:
            result = subprocess.run(
                [blastdbcmd, "-db", "nt", "-entry_batch", entry_file,
                 "-target_only", "-outfmt", "%a\t%t"],
                env=env, capture_output=True, text=True,
                timeout=_BLASTDBCMD_BATCH_TIMEOUT_SEC,
            )
        except subprocess.TimeoutExpired:
            log.warning(
                "write_organelle_ref_index: blastdbcmd -entry_batch timed out after "
                "%ss on %d accessions against %s -- this batch's titles will be "
                "treated as empty/unclassified rather than hanging the build "
                "indefinitely.",
                _BLASTDBCMD_BATCH_TIMEOUT_SEC, len(accessions), blast_db_dir,
            )
            result = subprocess.CompletedProcess(args=[], returncode=1, stdout="", stderr="")
        for line in result.stdout.splitlines():
            parts = line.split("\t", 1)
            if len(parts) != 2:
                continue
            acc, title = parts[0].strip(), parts[1].strip()
            if acc not in requested_set:
                # Same corrupted-volume signature build_barcode_index() guards
                # against -- exclude rather than risk mis-tagging an accession.
                continue
            titles[acc] = title
    finally:
        try:
            os.unlink(entry_file)
        except OSError:
            pass

    n_organelle = 0
    with open(output_tsv, "w", encoding="utf-8") as out:
        out.write("accession\tsubtype\tlength\n")
        for acc in accessions:
            title = titles.get(acc, "")
            length = lengths.get(acc, 0)
            tier, subtype = classify_sequence_tier(acc, length, title)
            # A near-complete organelle genome titled "partial genome"
            # ("mito_partial"/"plastid_partial") is still a real
            # whole-organelle-molecule reference for this sidecar's purposes:
            # no downstream consumer (compute_organelle_coverage_stats()) does
            # an exact "mito"/"plastid" string match on .subtype(), only
            # .is_organelle()/.reference_length() (presence + length), so
            # including these subtypes here is safe and correct, not just
            # permissive.
            if tier == 1 and subtype in ("mito", "plastid", "mito_partial", "plastid_partial"):
                n_organelle += 1
                out.write(f"{acc}\t{subtype}\t{length}\n")

    if verbose:
        print(f"     Organelle-ref index: {n_organelle:,}/{len(accessions):,} organelle sequences → {output_tsv.name}", flush=True)

    return n_organelle


# ---------------------------------------------------------------------------
# Gene-locus naming: real gene names for whole-genome (non-barcode-classified)
# references, via sequence-homology alignment
# ---------------------------------------------------------------------------
#
# Whole-genome references (e.g. a "complete genome"-titled mitogenome) are
# invisible to the title-based barcode classifier (build_barcode_index()), so a
# read that lands on their cytb/16S/COI region gets no per-hit locus identity at
# all -- it looks like ordinary whole-genome evidence even though it is really
# single-conserved-locus evidence. This section closes that gap by aligning a
# small set of REAL, already-in-NT barcode-gene exemplar sequences (picked from
# accessions build_barcode_index() already classified as a standalone barcode
# locus) against the reference FASTA using the same lastal binary/invocation
# pattern align.py uses for read alignment, then persists the resulting named
# intervals to a flat sidecar TSV (``<prefix>.gene_loci.tsv``) next to the
# existing ``<prefix>.barcode_index.tsv``.
#
# This gene-identity-via-homology approach is independent of how many congener
# reference genomes happen to be in NT (unlike the reverted genus-rank/
# conserved-run density proxy it originally fed into) -- it only ever asserts a
# locus identity where a real, specific alignment says so. Nothing here changes
# any score/weight directly -- it only fills in a label that GeneLocusIndex
# (io.py) resolves back to a per-hit locus at classification time (see
# ``_apply_barcode_weights`` in relic_lca.py).

# Animal-relevant loci for this first pass (see _BARCODE_PATTERNS for the full set
# recognized by _classify_barcode_locus() -- plant loci like rbcL/matK are deliberately
# out of scope for pass 1, per the task this mechanism was scoped to).
DEFAULT_GENE_NAMING_LOCI: Tuple[str, ...] = ("cytb", "COI", "16S_rRNA", "12S_rRNA")

# Exemplar accessions are picked from a range covering short PCR-amplicon fragments
# up to a near-full-length single gene -- long enough to align unambiguously, short
# enough to stay a single, well-characterized barcode-gene submission (not a multi-
# gene operon or a mislabeled larger fragment).
DEFAULT_GENE_EXEMPLAR_MIN_LEN = 200
DEFAULT_GENE_EXEMPLAR_MAX_LEN = 1500


def select_barcode_exemplar_accessions(
    barcode_tsv_path: Path,
    loci: Iterable[str] = DEFAULT_GENE_NAMING_LOCI,
    max_per_locus: int = 2,
    min_len: int = DEFAULT_GENE_EXEMPLAR_MIN_LEN,
    max_len: int = DEFAULT_GENE_EXEMPLAR_MAX_LEN,
) -> Dict[str, List[str]]:
    """Pick a small number of exemplar accessions per locus from an existing
    ``*.barcode_index.tsv`` (as written by :func:`build_barcode_index`).

    Only rows with ``is_barcode == "1"`` and ``locus_type`` in *loci* are
    considered, restricted to a length window that favors a reasonably complete
    but still single-gene-sized reference (see module-level defaults). Within
    each locus, candidates are sorted by length descending (preferring a more
    complete exemplar for better alignment coverage) and the first
    *max_per_locus* are kept.

    Returns ``{locus_type: [accession, ...]}`` — a locus with no qualifying
    candidate in the TSV is simply absent from the result (not an error; the
    caller degrades gracefully to "no naming possible for this locus").
    """
    barcode_tsv_path = Path(barcode_tsv_path)
    wanted = set(loci)
    candidates: Dict[str, List[Tuple[int, str]]] = defaultdict(list)
    if not barcode_tsv_path.exists():
        return {}
    with open(barcode_tsv_path, "r", encoding="utf-8") as fh:
        header = fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            acc, is_bc, locus, length_s = parts[0], parts[1], parts[2], parts[3]
            if is_bc != "1" or locus not in wanted:
                continue
            try:
                length = int(length_s)
            except ValueError:
                continue
            if not (min_len <= length <= max_len):
                continue
            candidates[locus].append((length, acc))

    out: Dict[str, List[str]] = {}
    for locus, entries in candidates.items():
        entries.sort(key=lambda t: (-t[0], t[1]))  # longest first, accession as tiebreak
        picked = [acc for _len, acc in entries[:max_per_locus]]
        if picked:
            out[locus] = picked
    return out


def build_gene_exemplar_fasta(
    barcode_tsv_path: Path,
    blast_db_dir: str | Path,
    output_fasta: Path,
    loci: Iterable[str] = DEFAULT_GENE_NAMING_LOCI,
    max_per_locus: int = 2,
    min_len: int = DEFAULT_GENE_EXEMPLAR_MIN_LEN,
    max_len: int = DEFAULT_GENE_EXEMPLAR_MAX_LEN,
    verbose: bool = True,
) -> Dict[str, List[str]]:
    """Fetch real exemplar sequences for each locus in *loci* and write them to
    *output_fasta* with headers ``>{locus}::{accession}`` (no ``|taxid:`` suffix
    -- this FASTA is used as a lastal QUERY, not a reference DB, so it does not
    need taxid resolution; the ``locus::`` prefix is how the alignment step
    recovers which gene an exemplar represents from the MAF query name).

    Sequences are fetched via :func:`_fetch_sequences_by_accession` (the same
    ``blastdbcmd -entry_batch`` helper used elsewhere in this module) -- no
    network access, no efetch/GenBank calls; only accessions already resolvable
    in the local NT BLAST database are used.

    Returns the ``{locus_type: [accession, ...]}`` selection (see
    :func:`select_barcode_exemplar_accessions`); empty dict (and an empty
    *output_fasta*) if no barcode TSV / no qualifying accessions were found.
    """
    output_fasta = Path(output_fasta)
    selection = select_barcode_exemplar_accessions(
        barcode_tsv_path, loci=loci, max_per_locus=max_per_locus,
        min_len=min_len, max_len=max_len,
    )
    if not selection:
        output_fasta.parent.mkdir(parents=True, exist_ok=True)
        output_fasta.write_text("", encoding="utf-8")
        if verbose:
            log.info("Gene naming: no qualifying barcode exemplars found — skipping.")
        return {}

    acc_to_locus: Dict[str, str] = {}
    all_accessions: List[str] = []
    for locus, accs in selection.items():
        for acc in accs:
            acc_to_locus[acc] = locus
            all_accessions.append(acc)

    tmp_fasta = output_fasta.with_suffix(output_fasta.suffix + ".raw.tmp")
    try:
        _fetch_sequences_by_accession(all_accessions, blast_db_dir, tmp_fasta, verbose=verbose)
        output_fasta.parent.mkdir(parents=True, exist_ok=True)
        with open(tmp_fasta, "r", encoding="utf-8", errors="replace") as fin, \
             open(output_fasta, "w", encoding="utf-8") as fout:
            for line in fin:
                if line.startswith(">"):
                    header = line[1:].strip()
                    bare_acc = header.split("|taxid:", 1)[0] if "|taxid:" in header else header
                    locus = acc_to_locus.get(bare_acc, "")
                    fout.write(f">{locus}::{bare_acc}\n" if locus else f">unknown::{bare_acc}\n")
                else:
                    fout.write(line)
    finally:
        try:
            tmp_fasta.unlink(missing_ok=True)
        except OSError:
            pass

    if verbose:
        n = sum(len(v) for v in selection.values())
        log.info("Gene naming: %d exemplar sequences fetched across %d loci → %s",
                  n, len(selection), output_fasta.name)
    return selection


def align_gene_exemplars(
    gene_fasta: Path,
    last_db_prefix: str | Path,
    output_maf: Path,
    threads: int = 4,
    last_train_file: Optional[str | Path] = None,
    verbose: bool = True,
) -> int:
    """Align the small gene-exemplar FASTA against an existing LAST database.

    Reuses the exact ``lastal`` binary-discovery + invocation pattern
    ``align.py``'s ``run_chunked_alignment()`` uses for read alignment (same
    binary lookup, same ``-P``/``-p`` flags), just with the gene exemplars as
    the query and the already-built shared LAST DB (containing both barcode-
    classified and whole-genome references) as the target -- i.e. exactly the
    reverse of "reads vs DB" only in which side is small.

    Returns the number of alignment blocks written (0 if the exemplar FASTA is
    empty/missing -- a graceful no-op, not an error).
    """
    import shutil

    gene_fasta = Path(gene_fasta)
    output_maf = Path(output_maf)
    output_maf.parent.mkdir(parents=True, exist_ok=True)

    if not gene_fasta.exists() or gene_fasta.stat().st_size == 0:
        output_maf.write_text("", encoding="utf-8")
        if verbose:
            log.info("Gene naming: exemplar FASTA empty — skipping alignment.")
        return 0

    lastal_bin = shutil.which("lastal") or str(Path.home() / "miniforge3/bin/lastal")
    if not Path(lastal_bin).exists():
        raise RuntimeError("lastal not found in PATH")

    cmd = [lastal_bin, "-P", str(threads)]
    if last_train_file:
        cmd.extend(["-p", str(last_train_file)])
    cmd.extend([str(last_db_prefix), str(gene_fasta)])

    if verbose:
        log.info("Gene naming: running %s", " ".join(cmd))

    from ._proc import child_preexec as _child_preexec
    with output_maf.open("w", encoding="utf-8") as maf:
        subprocess.check_call(cmd, stdout=maf, preexec_fn=_child_preexec)

    n_blocks = 0
    with open(output_maf, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("a "):
                n_blocks += 1
    if verbose:
        log.info("Gene naming: %d alignment blocks written → %s", n_blocks, output_maf.name)
    return n_blocks


def _parse_gene_alignment_maf(maf_path: Path) -> Dict[str, List[Tuple[int, int, str]]]:
    """Parse a gene-exemplar-vs-reference MAF into named intervals per reference
    accession.

    Reuses ``io._parse_maf_s_line``/``io._maf_coords_to_blast`` -- the SAME
    coordinate-conversion helpers ``iter_last_maf_hits`` uses for real read
    alignments -- so the resulting intervals are directly comparable to
    ``Hit.sstart``/``Hit.send`` and to the ``gene_loci.tsv`` sidecar's own
    ``start``/``end`` columns.

    LAST always writes the database (reference) sequence first, the query
    (gene exemplar) second (see ``iter_last_maf_hits`` docstring). The
    reference accession is recovered from the subject name's ``|taxid:...``
    suffix (stripped, same as ``relic_lca._bare_accession``); the gene name is
    recovered from the query name's ``locus::accession`` prefix written by
    :func:`build_gene_exemplar_fasta`.

    Returns ``{accession: [(start0, end0, gene_name), ...]}`` with 0-based,
    inclusive bp coordinates (NOT the 1-based BLAST convention ``Hit.sstart``/
    ``Hit.send`` use; the conversion to 0-based happens here, once, so the
    gene-loci writer can persist these directly with no further adjustment).
    """
    from .io import _parse_maf_s_line, _maf_coords_to_blast

    maf_path = Path(maf_path)
    out: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    if not maf_path.exists() or maf_path.stat().st_size == 0:
        return dict(out)

    a_line: Optional[str] = None
    s_lines: List[str] = []

    def _flush():
        nonlocal a_line, s_lines
        if a_line is not None and len(s_lines) >= 2:
            try:
                s_name, s_start, s_size, s_strand, s_src_size, _s_text = _parse_maf_s_line(s_lines[0])
                q_name, _q_start, _q_size, _q_strand, _q_src_size, _q_text = _parse_maf_s_line(s_lines[1])
            except (ValueError, IndexError):
                a_line, s_lines = None, []
                return
            accession = s_name.split("|taxid:", 1)[0] if "|taxid:" in s_name else s_name
            gene_name = q_name.split("::", 1)[0] if "::" in q_name else q_name
            start_1b, end_1b = _maf_coords_to_blast(s_start, s_size, s_strand, s_src_size)
            out[accession].append((start_1b - 1, end_1b - 1, gene_name))
        a_line, s_lines = None, []

    with open(maf_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            if line.startswith("a "):
                _flush()
                a_line = line
            elif line.startswith("s "):
                s_lines.append(line)
        _flush()

    return dict(out)


_GENE_LOCI_TSV_HEADER = "accession\tstart\tend\tgene_name\n"


def _write_gene_loci_tsv(
    output_tsv: Path,
    named_intervals: Dict[str, List[Tuple[int, int, str]]],
    barcode_accessions: Optional[Set[str]] = None,
    verbose: bool = True,
) -> int:
    """Persist gene-exemplar-alignment-derived named intervals (as produced by
    :func:`_parse_gene_alignment_maf`) to a flat ``accession\\tstart\\tend\\t
    gene_name`` TSV at *output_tsv*.

    *barcode_accessions*, if given, is a set of accessions already classified
    as a standalone barcode locus by :func:`build_barcode_index` (``is_barcode
    == 1``) -- these are skipped entirely (their locus identity already comes
    from ``BarcodeIndex`` directly in ``relic_lca._apply_barcode_weights``,
    which checks ``BarcodeIndex`` first and only falls back to
    ``GeneLocusIndex`` when it finds nothing there; writing their intervals too
    would be harmless but pointless, so they are skipped to keep this step's
    I/O proportional to what actually gets used).

    Overlap resolution (which named interval "wins" for a given hit) is NOT
    done here -- every named interval is written as-is, and
    ``GeneLocusIndex.locus_for_hit()`` (io.py) picks the largest-overlapping
    one at query time. This lets a single accession carry intervals for
    several distinct genes (e.g. both cytb and 16S rRNA regions of the same
    mitogenome) without this writer needing to know anything about hit
    coordinates.

    Returns the number of rows written (0 if *named_intervals* is empty --
    a documented no-op, not an error).
    """
    output_tsv = Path(output_tsv)
    barcode_accessions = barcode_accessions or set()

    rows: List[Tuple[str, int, int, str]] = []
    for accession, intervals in named_intervals.items():
        if accession in barcode_accessions:
            continue
        for start, end, gene_name in intervals:
            if gene_name:
                rows.append((accession, start, end, gene_name))

    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(output_tsv, "w", encoding="utf-8") as fh:
        fh.write(_GENE_LOCI_TSV_HEADER)
        for accession, start, end, gene_name in rows:
            fh.write(f"{accession}\t{start}\t{end}\t{gene_name}\n")

    if verbose:
        log.info("Gene naming: %d gene-locus intervals written -> %s", len(rows), output_tsv.name)
    return len(rows)


def _load_barcode_accessions(barcode_tsv_path: Optional[Path]) -> Set[str]:
    """Return the set of accessions with ``is_barcode == 1`` from a
    ``*.barcode_index.tsv`` file. Empty set if the path is None/missing."""
    if not barcode_tsv_path:
        return set()
    barcode_tsv_path = Path(barcode_tsv_path)
    if not barcode_tsv_path.exists():
        return set()
    out: Set[str] = set()
    with open(barcode_tsv_path, "r", encoding="utf-8") as fh:
        fh.readline()  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[1] == "1":
                out.add(parts[0])
    return out


def write_gene_loci_from_db(
    shared_db_prefix: Path,
    blast_db_dir: str | Path,
    gene_loci_tsv_path: Optional[Path] = None,
    barcode_tsv_path: Optional[Path] = None,
    last_train_file: Optional[str | Path] = None,
    threads: int = 4,
    loci: Iterable[str] = DEFAULT_GENE_NAMING_LOCI,
    max_per_locus: int = 2,
    verbose: bool = True,
) -> Dict[str, Any]:
    """Best-effort, fully-gated orchestration: builds exemplar sequences,
    aligns them against the shared LAST DB, and writes any real gene-name
    matches to a flat ``<prefix>.gene_loci.tsv`` sidecar.

    Intended to be called as an OPTIONAL follow-up step right after
    ``build_barcode_index()`` in the same build orchestration (e.g. batch.py's
    ``_build_shared_db``) -- never raises; any missing prerequisite (no
    barcode TSV / no qualifying exemplars / no lastal binary) degrades to a
    no-op with a status string explaining why, so a caller can log it without
    needing its own try/except.

    Gated ONLY on the barcode TSV existing -- there is no uniqueness-index or
    UniqWeight dependency at all (unlike the reverted genus-rank/conserved-run
    mechanism this once fed into).

    Returns a dict: ``{"status": "ok"|"skipped"|"error", "reason": str,
    "n_exemplars": int, "n_runs_named": int, "loci": {...}}``.
    """
    shared_db_prefix = Path(shared_db_prefix)
    if gene_loci_tsv_path is None:
        gene_loci_tsv_path = shared_db_prefix.parent / (shared_db_prefix.name + ".gene_loci.tsv")
    else:
        gene_loci_tsv_path = Path(gene_loci_tsv_path)
    if barcode_tsv_path is None:
        barcode_tsv_path = shared_db_prefix.parent / (shared_db_prefix.name + ".barcode_index.tsv")
    else:
        barcode_tsv_path = Path(barcode_tsv_path)

    result: Dict[str, Any] = {
        "status": "skipped", "reason": "", "n_exemplars": 0, "n_runs_named": 0, "loci": {},
    }

    if not barcode_tsv_path.exists():
        result["reason"] = f"no barcode index at {barcode_tsv_path}"
        return result

    try:
        with tempfile.TemporaryDirectory(prefix="fillet_gene_naming_") as tmpdir:
            tmpdir = Path(tmpdir)
            gene_fasta = tmpdir / "gene_exemplars.fa"
            gene_maf = tmpdir / "gene_exemplars.maf"

            selection = build_gene_exemplar_fasta(
                barcode_tsv_path, blast_db_dir, gene_fasta,
                loci=loci, max_per_locus=max_per_locus, verbose=verbose,
            )
            if not selection:
                result["reason"] = "no qualifying barcode exemplar accessions found"
                return result
            result["loci"] = {k: list(v) for k, v in selection.items()}
            result["n_exemplars"] = sum(len(v) for v in selection.values())

            align_gene_exemplars(
                gene_fasta, shared_db_prefix, gene_maf,
                threads=threads, last_train_file=last_train_file, verbose=verbose,
            )
            named_intervals = _parse_gene_alignment_maf(gene_maf)
            barcode_accessions = _load_barcode_accessions(barcode_tsv_path)
            n_named = _write_gene_loci_tsv(
                gene_loci_tsv_path, named_intervals, barcode_accessions=barcode_accessions, verbose=verbose,
            )
            result["status"] = "ok"
            result["n_runs_named"] = n_named
            return result
    except Exception as exc:
        # Purely additive labeling layer -- never let a naming failure break a
        # DB build that has already succeeded at the (scoring-relevant)
        # barcode/UniqWeight indexes themselves.
        log.warning("Gene naming failed — gene loci remain unwritten: %s", exc)
        result["status"] = "error"
        result["reason"] = str(exc)
        return result
