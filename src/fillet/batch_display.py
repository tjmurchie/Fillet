"""
Live batch TUI — scroll-region sticky footer with scrolling sample output.

Architecture
------------
- A terminal scroll region (\033[1;{N}r) reserves the bottom FOOTER_HEIGHT
  rows for a persistent footer.  Normal output (Python prints + subprocess
  stdout) scrolls in the top region and never overwrites the footer — exactly
  like a tmux status bar.
- A background thread redraws the footer every 2 seconds unconditionally (no
  pausing during subprocess execution).
- Non-TTY fallback (piped / tee / nohup): periodic one-line status prints.
- Scales to 200+ samples: footer is fixed height, shows recent-5 only.

Footer layout (8 lines):
  ─────────────────────────────────────────────────────
  ● Phase 1/2: Preprocess + screen   (2 samples)
  Global  [████░░░░░░░░░░░░░░░░]  0/2  elapsed: 0s  ETA: warming up...
  Phase 1 [░░░░░░░░░░░░░░░░░░░░]  0/2  RAM: 45.2/2163 GB (2%)  CPU: 8%
  Active: ▶ garg_up   Stage 0: preprocessing   [0m 12s]
  Recent: (none yet)
  ─────────────────────────────────────────────────────
"""
from __future__ import annotations

import os
import sys
import threading
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

_RECENT_MAX = 5
_BURNIN = 2
_REFRESH_SEC = 2.0
_FALLBACK_SEC = 30.0
FOOTER_HEIGHT = 8  # lines reserved at bottom of terminal


# ---------------------------------------------------------------------------
# Module-level TUI helpers (also imported by batch.py)
# ---------------------------------------------------------------------------

def _tui_width() -> int:
    try:
        return max(os.get_terminal_size().columns, 72)
    except OSError:
        return 100


def _fmt_elapsed(seconds: float) -> str:
    s = int(seconds)
    h, rem = divmod(s, 3600)
    m, sec = divmod(rem, 60)
    if h > 0:
        return f"{h}h {m:02d}m {sec:02d}s"
    if m > 0:
        return f"{m}m {sec:02d}s"
    return f"{sec}s"


def _mini_bar(done: int, total: int, width: int = 24) -> str:
    if total <= 0:
        return "░" * width + "   ---"
    frac = min(1.0, done / total)
    filled = int(frac * width)
    pct = f"{frac * 100:4.0f}%"
    return "█" * filled + "░" * (width - filled) + "  " + pct


def _ram_str() -> str:
    try:
        import psutil
        vm = psutil.virtual_memory()
        return f"RAM {vm.used / 1e9:.1f}/{vm.total / 1e9:.0f} GB ({vm.percent:.0f}%)"
    except Exception:
        return ""


def _cpu_str() -> str:
    try:
        import psutil
        return f"CPU {psutil.cpu_percent(interval=None):.0f}%"
    except Exception:
        return ""


def _get_tool_version(binary: str) -> str:
    """Run `binary --version` and return the first non-empty line, or empty string."""
    import subprocess
    try:
        result = subprocess.run(
            [binary, "--version"],
            capture_output=True, text=True, timeout=5
        )
        out = (result.stdout or result.stderr or "").strip()
        for line in out.splitlines():
            line = line.strip()
            if line:
                return line[:80]
    except Exception:
        pass
    return ""


def _eta_str(elapsed: float, done: int, total: int, times: List[float]) -> str:
    if done <= 0 or total <= done:
        return ""
    if len(times) < _BURNIN:
        return "ETA: warming up..."
    avg = sum(times) / len(times)
    return f"ETA: ~{_fmt_elapsed(avg * (total - done))}"


# ---------------------------------------------------------------------------
# Static display helpers (printed once, not part of the live footer)
# ---------------------------------------------------------------------------

def print_tools_section(
    preprocess_tool: str = "auto",
    screener: str = "auto",
    kraken_db: Any = None,
    blast_db_dir: Any = None,
    no_uniweight: bool = False,
    uniqueness_index: Any = None,
) -> None:
    """Print a Tools section showing which programs will be used and their versions."""
    try:
        from .preprocessing import find_preprocessor
        prep_bin, prep_name = find_preprocessor(preprocess_tool)
        prep_ver = _get_tool_version(prep_bin)
        prep_str = prep_name
        if prep_ver:
            # Extract just version number portion if present
            import re
            m = re.search(r'[\d]+\.[\d]+[\.\d]*', prep_ver)
            if m:
                prep_str = f"{prep_name} v{m.group()}"
            else:
                prep_str = f"{prep_name}  ({prep_ver[:40]})"
    except Exception:
        prep_str = f"{preprocess_tool} (not found)"

    try:
        from .krakenutils import find_screener
        screen_bin, screen_name = find_screener(screener)
        screen_ver = _get_tool_version(screen_bin)
        screen_str = screen_name
        if screen_ver:
            import re
            m = re.search(r'[\d]+\.[\d]+[\.\d]*', screen_ver)
            if m:
                screen_str = f"{screen_name} v{m.group()}"
            else:
                screen_str = f"{screen_name}  ({screen_ver[:40]})"
    except Exception:
        screen_str = f"{screener} (not found)"

    import shutil
    lastal_bin = shutil.which("lastal") or ""
    aligner_str = "lastal (not found)"
    if lastal_bin:
        last_ver = _get_tool_version(lastal_bin)
        if last_ver:
            import re
            m = re.search(r'[\d]+', last_ver)
            aligner_str = f"lastal v{m.group()}" if m else f"lastal  ({last_ver[:40]})"
        else:
            aligner_str = "lastal"

    w = _tui_width()
    sep_l = "─" * w

    print()
    print("  Tools")
    print("  " + sep_l[2:])
    print(f"  {'Preprocessor':<20}  {prep_str}")
    print(f"  {'Screener':<20}  {screen_str}"
          + (f"  (DB: {kraken_db})" if kraken_db else ""))
    print(f"  {'Aligner':<20}  {aligner_str}")
    print(f"  {'Classifier':<20}  RELIC-LCA (Fillet internal)")

    from . import __version__
    print(f"  {'Fillet':<20}  v{__version__}")
    print(flush=True)


def print_batch_header(
    samples: List[Dict[str, Any]],
    metadata_path: Any,
    outdir: Any,
    nodes_path: Any,
    blast_db_dir: Any,
    kraken_db: Any,
    regional_taxa: Any,
    fossil_table: Any,
    config: Any,
    uniqueness_index: Any,
    no_uniweight: bool,
    threads: int,
    resume: bool,
    use_shared_db: bool,
    n_complete: int,
    n_screened: int,
    last_train_file: Any = None,
    # Phase 1 settings
    min_length: int = 24,
    dedup: bool = True,
    adapter_check: bool = True,
    min_kraken_unique_kmers: int = 50,
    max_kraken_dup_rate: Optional[float] = None,
    min_kraken_reads: int = 5,
    # Phase 2 settings
    max_seqs_per_taxon: Optional[int] = None,
    chunked_db: bool = True,
    # Phase 3 settings
    em_iterations: int = 1,
) -> None:
    from . import __version__
    import time as _time
    w = _tui_width()
    sep_d = "═" * w
    sep_l = "─" * w
    K = 24  # key column width

    def _kv(k: str, v_display: str, raw: Any = None, default: Any = None, note: str = "") -> None:
        """Print a key-value row.  Pass raw= and default= for the ◀ non-default marker."""
        marker = "  ◀" if (default is not None and raw is not None and raw != default) else ""
        note_str = f"  ({note})" if note else ""
        print(f"  {k:<{K}}  {v_display}{marker}{note_str}")

    def _kv_bool(k: str, v: bool, default: bool = True, yes: str = "yes", no: str = "no",
                 note_yes: str = "", note_no: str = "") -> None:
        val_str = yes if v else no
        marker = "  ◀" if v != default else ""
        note = note_yes if v else note_no
        note_str = f"  ({note})" if note else ""
        print(f"  {k:<{K}}  {val_str}{marker}{note_str}")

    print()
    print(sep_d)
    print(f"  Fillet Batch Metagenomics Pipeline  v{__version__}")
    print(f"  {_time.strftime('%Y-%m-%d  %H:%M:%S')}")
    print(sep_d)

    # ── Inputs & outputs ──────────────────────────────────────────────────────
    print()
    print("  Inputs & outputs")
    print("  " + sep_l[2:])
    _kv("Metadata", str(metadata_path))
    _kv("Output dir", str(outdir))
    _kv("Taxonomy nodes", str(nodes_path))
    _kv("BLAST DB dir", str(blast_db_dir) if blast_db_dir else "— (not set)")
    _kv("Kraken DB", str(kraken_db) if kraken_db else "— (not set)")
    if last_train_file:
        _kv("LAST train file", str(last_train_file))
    else:
        _kv("LAST train file", "built-in aDNA model")
    _kv("Plausibility TSV", str(regional_taxa) if regional_taxa else "— not used")
    _kv("Fossil table TSV", str(fossil_table) if fossil_table else "— not used")
    _kv("Config TOML", str(config) if config else "— using defaults")
    if no_uniweight:
        _kv("UniWeight index", "disabled  (--no-uniweight)")
    elif uniqueness_index:
        _kv("UniWeight index", str(uniqueness_index))
    else:
        _kv("UniWeight index", "auto-discover from BLAST DB dir")

    # ── Phase 1 — Preprocessing & Screening ───────────────────────────────────
    print()
    print("  Phase 1  —  Preprocessing & Screening")
    print("  " + sep_l[2:])
    _kv("Preprocessor", "fastp  (auto-detected)")
    _kv("Min read length", f"{min_length} bp", raw=min_length, default=24)
    _kv_bool("Adapter trimming", adapter_check, default=True,
             yes="yes  (auto-detect)", no="no  (disabled)")
    _kv_bool("PE read merging", True, default=True,
             yes="yes  (unmerged reads kept)", no="n/a  (single-end only)")
    _kv_bool("PCR deduplication", dedup, default=True,
             yes="yes", no="no  (disabled)")
    print()
    _kv("Screener", "KrakenUniq  (auto-detected)")
    _kv("Min unique k-mers", f"{min_kraken_unique_kmers}",
        raw=min_kraken_unique_kmers, default=50,
        note="reads below threshold excluded")
    _kv("Min screened reads", f"{min_kraken_reads}",
        raw=min_kraken_reads, default=5,
        note="taxon min to pass to DB build")
    if max_kraken_dup_rate is not None:
        _kv("Max duplicate rate", f"{max_kraken_dup_rate:.2f}",
            note="stacking artifact filter")
    else:
        _kv("Max duplicate rate", "— not set  (all dup rates pass)")

    # ── Phase 2 — Reference DB Build ──────────────────────────────────────────
    print()
    print("  Phase 2  —  Reference DB Build")
    print("  " + sep_l[2:])
    _kv("DB mode", "shared — one LAST DB for all samples" if use_shared_db
        else "per-library — separate DB per sample",
        raw=use_shared_db, default=True)
    _kv("Max seqs per taxon", str(max_seqs_per_taxon) if max_seqs_per_taxon
        else "auto-scaled  (based on screened taxon count)")
    _kv("Min ref length", "300 bp  (conserved sequences removed below this)")
    _kv("XR/XM filter", "enabled  (cross-reference / multi-mapped refs excluded)")
    _kv_bool("Chunked alignment DB", chunked_db, default=True,
             yes="yes  (large DBs split by taxonomy rank)",
             no="no  (single-volume DB)")

    # ── Phase 3 — Alignment & Classification ──────────────────────────────────
    print()
    print("  Phase 3  —  Alignment & Classification  (RELIC-LCA)")
    print("  " + sep_l[2:])
    _kv("LAST E-value cutoff", "1e-5  (high-sensitivity aDNA alignment)")
    _kv("Max target seqs", "2000  (per query read)")
    _kv("EM iterations", f"{em_iterations}", raw=em_iterations, default=1,
        note="0 = streaming mode for very large files")
    _kv("Cross-clade penalty", "graduated  (≤family=1.0, ≤order=0.60, ≤class=0.25, ≤phylum=0.08, >phylum=0.02)")
    _kv("Genus soft-cap", "enabled  (TP + sister-FP species within 90% of genus-best bitscore)")
    _kv("Max hits per genus", "1  (collapses multi-species genera to best hit)")
    if no_uniweight:
        _kv("UniWeight scoring", "disabled  (all alignments weighted equally)")
    else:
        _kv("UniWeight scoring", "enabled  (alignments down-weighted by k-mer uniqueness)")
    if config:
        _kv("Config overrides", f"see {config}  (◀ marks non-default values below)")
    else:
        _kv("Config overrides", "none  (all classification settings at defaults)")

    # ── Batch control ─────────────────────────────────────────────────────────
    print()
    print("  Batch control")
    print("  " + sep_l[2:])
    n_samples = len(samples)
    n_pending = n_samples - n_complete - n_screened
    _kv("Libraries", f"{n_samples}  ({n_complete} complete, {n_screened} screened, {n_pending} pending)")
    _kv("Threads", f"{threads}")
    _kv_bool("Resume mode", resume, default=True,
             yes="yes  (skip completed stages)", no="no  (full fresh run)  ◀")

    try:
        import psutil
        vm = psutil.virtual_memory()
        cpu_count = psutil.cpu_count(logical=True)
        sys_line = (f"{cpu_count} logical CPUs  ·  {vm.total / 1e9:.0f} GB RAM total"
                    f"  ·  {vm.available / 1e9:.1f} GB available")
    except Exception:
        sys_line = f"{threads} threads"
    print()
    print("  System")
    print("  " + sep_l[2:])
    _kv("Resources", sys_line)

    # ── Sample list ───────────────────────────────────────────────────────────
    print()
    print("  Samples")
    print("  " + sep_l[2:])
    id_w = max((len(s["library_id"]) for s in samples), default=10)
    for i, s in enumerate(samples, 1):
        lib_id = s["library_id"]
        meta_parts = []
        if s.get("site_name"):
            meta_parts.append(s["site_name"])
        if s.get("site_country"):
            meta_parts.append(s["site_country"])
        if s.get("age_years_bp"):
            meta_parts.append(f"{s['age_years_bp']:,} BP")
        if s.get("sample_type"):
            meta_parts.append(s["sample_type"])
        meta_str = "  [" + ", ".join(meta_parts) + "]" if meta_parts else ""
        print(f"  {i:>{len(str(n_samples))}}.  {lib_id:<{id_w}}{meta_str}")

    print()
    print(sep_d)
    print(flush=True)


def print_phase_header(n: int, total: int, label: str, n_samples: int,
                       description: str = "") -> None:
    w = _tui_width()
    sep = "─" * w
    phase_str = f"Phase {n} of {total}  ──  {label}  ({n_samples} sample{'s' if n_samples != 1 else ''})"
    print()
    print(sep)
    print(f"  {phase_str}")
    print(sep)
    if description:
        words = description.split()
        line = "  "
        for word in words:
            if len(line) + len(word) + 1 > w - 2:
                print(line)
                line = "  " + word
            else:
                line += (" " if len(line) > 2 else "") + word
        if line.strip():
            print(line)
    print(flush=True)


def print_lca_settings(config_path: Optional[str],
                       last_train_file: Any,
                       uniqueness_index: Any,
                       no_uniweight: bool,
                       blast_db_dir: Any = None) -> None:
    """Print a summary of RELIC-LCA classification settings before Phase 2."""
    from .config import load_config
    cfg = load_config(config_path) if config_path else {}
    summary_cfg = cfg.get("summary", {})

    w = _tui_width()
    sep = "─" * w

    # Default values for every key we show
    DEFAULTS = {
        "windows_rank_promote_threshold":                   0.0,
        "max_stack_concentration_filter":                   1.01,
        "max_stack_concentration_filter_eukaryotes":        0.93,
        "max_stack_concentration_filter_eukaryotes_max_windows": 3.0,
        "min_direct_reads_for_output":                      5,
        "min_mean_windows_per_ref":                         0.0,
        "ses_combined_filter":                              0.0,
        "ses_combined_max_windows_per_ref":                 5.0,
        "min_composite_authenticity":                       0.0,
        "suppress_unclassified_nodes":                      False,
        "em_iterations":                                    1,
        "min_confident_read_fraction":                      1.0,
    }

    def _row(label: str, value: Any, default: Any, note: str = "") -> None:
        val_str = str(value)
        marker = ""
        if value != default:
            marker = "  ◀"
        note_str = f"  ({note})" if note else ""
        print(f"  {label:<48}  {val_str}{marker}{note_str}")

    print()
    print(sep)
    print("  RELIC-LCA classification settings")
    print(sep)

    # UniWeight
    if no_uniweight:
        print(f"  {'UniWeight':<48}  disabled  (--no-uniweight)")
    elif uniqueness_index:
        print(f"  {'UniWeight':<48}  {uniqueness_index}")
    else:
        print(f"  {'UniWeight':<48}  auto-discover from BLAST DB dir  (*.uniqueness.db)")

    if last_train_file:
        print(f"  {'LAST train file':<48}  {last_train_file}")

    print()
    print(f"  {'Setting':<48}  {'Value':<10}  Notes")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")

    _row("windows_rank_promote_threshold",
         float(summary_cfg.get("windows_rank_promote_threshold", 0.0)),
         DEFAULTS["windows_rank_promote_threshold"],
         "promotes single-window stacking to ancestor")

    _row("max_stack_concentration_filter",
         float(summary_cfg.get("max_stack_concentration_filter", 1.01)),
         DEFAULTS["max_stack_concentration_filter"],
         "hard stacking filter (all taxa)")

    _row("max_stack_concentration_filter_eukaryotes",
         float(summary_cfg.get("max_stack_concentration_filter_eukaryotes", 0.93)),
         DEFAULTS["max_stack_concentration_filter_eukaryotes"],
         "eukaryote stacking filter")

    _row("min_direct_reads_for_output",
         int(summary_cfg.get("min_direct_reads_for_output", 5)),
         DEFAULTS["min_direct_reads_for_output"],
         "min direct reads to report a taxon")

    ses = float(summary_cfg.get("ses_combined_filter", 0.0))
    ses_win = float(summary_cfg.get("ses_combined_max_windows_per_ref", 5.0))
    _row("ses_combined_filter",
         ses, DEFAULTS["ses_combined_filter"],
         f"paired with ses_combined_max_windows={ses_win}" if ses > 0 else "disabled")

    _row("min_composite_authenticity",
         float(summary_cfg.get("min_composite_authenticity", 0.0)),
         DEFAULTS["min_composite_authenticity"],
         "0.0 = disabled")

    _row("suppress_unclassified_nodes",
         bool(summary_cfg.get("suppress_unclassified_nodes", False)),
         DEFAULTS["suppress_unclassified_nodes"])

    using_defaults = not any(k in summary_cfg for k in DEFAULTS)
    if using_defaults:
        print()
        print("  All settings are at their defaults.  Use --config or a TOML file to override.")

    print(sep, flush=True)


def print_batch_summary(
    outdir: Any,
    samples: List[Dict[str, Any]],
    elapsed_sec: float,
    n_ok: int,
    n_failed: int,
    run_log_path: Any = None,
    batch_stats_path: Any = None,
    batch_fltcomp_path: Any = None,
) -> None:
    """Print end-of-run summary with output file locations and per-sample top taxa."""
    import sqlite3 as _sqlite3
    import os as _os

    w = _tui_width()
    sep_d = "═" * w
    sep_l = "─" * w

    print()
    print(sep_d)
    print(f"  Batch complete  ──  {_fmt_elapsed(elapsed_sec)}"
          f"  ──  {n_ok} ok"
          + (f"  ·  {n_failed} FAILED" if n_failed else ""))
    print(sep_d)

    # ── Output files ─────────────────────────────────────────────────────────
    print()
    print("  Output files")
    print("  " + sep_l[2:])

    outdir_p = Path(str(outdir))
    libs_dir = outdir_p / "Libraries"

    fillet_files: List[Path] = []
    if libs_dir.exists():
        fillet_files = sorted(libs_dir.glob("*.fillet")) + sorted(libs_dir.glob("*.fltmerge"))

    if fillet_files:
        print(f"  {'Viewer databases':<22}  {libs_dir}")
        for fp in fillet_files:
            try:
                sz = fp.stat().st_size
                sz_str = f"{sz / 1e6:.1f} MB" if sz < 1e9 else f"{sz / 1e9:.2f} GB"
            except OSError:
                sz_str = "?"
            print(f"    {fp.name:<40}  {sz_str}")
    else:
        print(f"  Viewer databases  {libs_dir}  (none found)")

    # batch comparison file
    fltcomp = batch_fltcomp_path or (outdir_p / "Libraries" / "batch.fltcomp")
    if Path(str(fltcomp)).exists():
        try:
            sz = Path(str(fltcomp)).stat().st_size
            sz_str = f"{sz / 1e6:.1f} MB" if sz < 1e9 else f"{sz / 1e9:.2f} GB"
        except OSError:
            sz_str = "?"
        print(f"  {'Comparison DB':<22}  {fltcomp}  ({sz_str})")
    else:
        print(f"  {'Comparison DB':<22}  (not yet generated)")

    # batch_stats
    stats_p = batch_stats_path or (outdir_p / "batch_stats.tsv")
    if Path(str(stats_p)).exists():
        print(f"  {'Batch stats TSV':<22}  {stats_p}")

    # run log
    log_p = run_log_path or (outdir_p / "batch_run_log.txt")
    if Path(str(log_p)).exists():
        print(f"  {'Run log':<22}  {log_p}")

    # ── Per-sample top taxa ───────────────────────────────────────────────────
    print()
    print("  Top taxa per sample  (by direct weighted reads)")
    print("  " + sep_l[2:])

    RANKS = ("species", "genus", "family")
    TOP_N = 3

    def _query_top_taxa(fillet_path: Path) -> Optional[List[tuple]]:
        try:
            con = _sqlite3.connect(str(fillet_path), timeout=5.0)
            cur = con.execute(
                """
                SELECT taxon_name, rank, COALESCE(direct_weighted_reads, 0)
                FROM   taxon_summary
                WHERE  rank IN ('species','genus','family')
                  AND  COALESCE(direct_weighted_reads, 0) > 0
                ORDER BY direct_weighted_reads DESC
                LIMIT ?
                """,
                (TOP_N * len(RANKS),)
            )
            rows = cur.fetchall()
            con.close()
            return rows
        except Exception:
            return None

    for s in samples:
        lib_id = s["library_id"]
        fillet_p = libs_dir / f"{lib_id}.fillet"
        # Also check .fltmerge
        if not fillet_p.exists():
            fillet_p = libs_dir / f"{lib_id}.fltmerge"

        print(f"  {lib_id}")
        if not fillet_p.exists():
            print(f"    (output not found — may have failed)")
            continue

        rows = _query_top_taxa(fillet_p)
        if rows is None:
            print(f"    (could not read database)")
            continue
        if not rows:
            print(f"    (no taxa with direct reads)")
            continue

        # Group by rank
        by_rank: Dict[str, List[tuple]] = {}
        for name, rank, reads in rows:
            by_rank.setdefault(rank, []).append((name, reads))

        for rank in RANKS:
            entries = by_rank.get(rank, [])[:TOP_N]
            if entries:
                top_str = "  |  ".join(
                    f"{name}  ({reads:,.0f})" for name, reads in entries
                )
                print(f"    {rank:<10}  {top_str}")

    # ── GUI launch hint ───────────────────────────────────────────────────────
    print()
    print(sep_l)
    print("  To explore results:")
    if fillet_files:
        print(f"    fillet gui {fillet_files[0]}")
    fltcomp_p = Path(str(fltcomp))
    if fltcomp_p.exists():
        print(f"    fillet gui {fltcomp_p}  (comparison view — all samples)")
    print()
    print(sep_d)
    print(flush=True)


# ---------------------------------------------------------------------------
# LiveBatchDisplay — scroll-region sticky footer
# ---------------------------------------------------------------------------

class LiveBatchDisplay:
    """
    Persistent footer using a terminal scroll region.

    On TTY: reserves the bottom FOOTER_HEIGHT rows via ANSI DECSTBM
    (\033[1;{N}r).  Normal output scrolls in rows 1 to N; the footer stays
    pinned below.  Background thread redraws every 2 s unconditionally —
    subprocess output does NOT affect the footer.

    On non-TTY (piped/tee): periodic one-line status prints to stdout.
    """

    def __init__(self, n_samples: int, global_total: int = 0, verbose: bool = True):
        self._n_samples = n_samples
        self._verbose = verbose
        self._is_tty = verbose and sys.stdout.isatty()

        # Phase state
        self._phase_n = 0
        self._phase_total = 2
        self._phase_label = ""
        self._phase_n_samples = n_samples
        self._phase_done = 0
        self._phase_start = time.time()
        self._phase_times: List[float] = []

        # Global state
        self._global_start = time.time()

        # Active sample
        self._active_lib_id: Optional[str] = None
        self._active_stage: str = ""
        self._active_t0: float = 0.0

        # Recent completions: (lib_id, right_label)
        self._recent: List[Tuple[str, str]] = []

        # Scroll region tracking
        self._scroll_bottom: int = 0

        # Threading
        self._lock = threading.Lock()
        self._stop_event = threading.Event()
        self._thread: Optional[threading.Thread] = None
        self._last_fallback: float = 0.0

        # Global / cross-phase tracking
        self._global_done: int = 0
        self._global_n: int = global_total if global_total > 0 else n_samples
        self._total_reads: int = 0   # accumulates within current phase
        self._total_taxa: int = 0

        # Differential redraw cache
        self._last_lines: List[str] = []
        self._last_w: int = 0

    # ── Lifecycle ─────────────────────────────────────────────────────────────

    def start(self) -> None:
        if not self._verbose:
            return
        if self._is_tty:
            self._setup_scroll_region()
            with self._lock:
                self._draw_footer()
            self._thread = threading.Thread(target=self._bg_thread, daemon=True)
            self._thread.start()

    def stop(self) -> None:
        self._stop_event.set()
        if self._thread:
            self._thread.join(timeout=3)
        if self._is_tty:
            # Final footer draw then restore full scroll region
            with self._lock:
                self._draw_footer(final=True)
            sys.stdout.write("\033[r")           # reset scroll region
            sys.stdout.write(f"\033[{self._scroll_bottom + FOOTER_HEIGHT};1H\n")
            sys.stdout.flush()
        elif self._verbose:
            self._print_fallback()

    # ── Phase / sample events ─────────────────────────────────────────────────

    def set_phase(self, n: int, total: int, label: str,
                  n_samples: Optional[int] = None) -> None:
        with self._lock:
            self._phase_n = n
            self._phase_total = total
            self._phase_label = label
            self._phase_n_samples = n_samples if n_samples is not None else self._n_samples
            self._phase_done = 0
            self._phase_start = time.time()
            self._phase_times = []
            self._recent = []
            self._total_reads = 0
            self._total_taxa = 0
            self._last_lines = []   # force full redraw on phase change
            if self._is_tty:
                self._draw_footer()

    def sample_starting(self, idx: int, lib_id: str) -> None:
        with self._lock:
            self._active_lib_id = lib_id
            self._active_stage = "starting"
            self._active_t0 = time.time()
            if self._is_tty:
                self._draw_footer()

    def sample_stage(self, lib_id: str, stage_label: str) -> None:
        with self._lock:
            if lib_id == self._active_lib_id:
                self._active_stage = stage_label
                if not self._is_tty and self._verbose:
                    now = time.time()
                    elapsed = _fmt_elapsed(now - self._active_t0) if self._active_t0 else ""
                    print(f"  ▶ {lib_id}  {stage_label}"
                          + (f"  [{elapsed}]" if elapsed else ""), flush=True)

    def sample_done(self, lib_id: str, elapsed: float,
                    reads: int = 0, taxa: int = 0) -> None:
        with self._lock:
            parts = [_fmt_elapsed(elapsed)]
            if reads:
                parts.append(f"{reads:,} reads")
            if taxa:
                parts.append(f"{taxa:,} taxa")
            self._recent.append((lib_id, "  ".join(parts)))
            if len(self._recent) > _RECENT_MAX:
                self._recent.pop(0)
            self._phase_times.append(elapsed)
            self._phase_done += 1
            self._global_done += 1
            self._total_reads += reads
            self._total_taxa += taxa
            self._active_lib_id = None
            self._active_stage = ""
            if self._is_tty:
                self._draw_footer()
            elif self._verbose:
                self._print_fallback()

    def sample_failed(self, lib_id: str) -> None:
        with self._lock:
            self._recent.append((lib_id, "FAILED"))
            if len(self._recent) > _RECENT_MAX:
                self._recent.pop(0)
            self._phase_done += 1
            self._active_lib_id = None
            self._active_stage = ""
            if self._is_tty:
                self._draw_footer()
            elif self._verbose:
                self._print_fallback()

    # ── Background thread ─────────────────────────────────────────────────────

    def _bg_thread(self) -> None:
        while not self._stop_event.is_set():
            time.sleep(_REFRESH_SEC)
            with self._lock:
                if self._is_tty:
                    self._draw_footer()
                else:
                    now = time.time()
                    if now - self._last_fallback > _FALLBACK_SEC:
                        self._print_fallback()
                        self._last_fallback = now

    # ── Scroll region management ──────────────────────────────────────────────

    def _setup_scroll_region(self) -> None:
        try:
            _, rows = os.get_terminal_size()
        except OSError:
            rows = 24
        self._scroll_bottom = max(10, rows - FOOTER_HEIGHT)
        # Set scroll region: rows 1 to scroll_bottom
        sys.stdout.write(f"\033[1;{self._scroll_bottom}r")
        # Clear footer area
        sys.stdout.write(f"\033[{self._scroll_bottom + 1};1H\033[J")
        # Return cursor to top of scroll region
        sys.stdout.write("\033[1;1H")
        sys.stdout.flush()

    def _update_scroll_region(self) -> None:
        """Re-establish scroll region (handles terminal resize)."""
        try:
            _, rows = os.get_terminal_size()
        except OSError:
            rows = 24
        self._scroll_bottom = max(10, rows - FOOTER_HEIGHT)
        sys.stdout.write(f"\033[1;{self._scroll_bottom}r")

    # ── Footer rendering ──────────────────────────────────────────────────────

    def _draw_footer(self, final: bool = False) -> None:
        if not self._is_tty:
            return
        try:
            w, rows = os.get_terminal_size()
        except OSError:
            w, rows = 100, 24

        scroll_bottom = max(10, rows - FOOTER_HEIGHT)

        # On first call or terminal resize: re-establish scroll region and force full redraw
        if scroll_bottom != self._scroll_bottom or w != self._last_w:
            self._scroll_bottom = scroll_bottom
            self._last_w = w
            self._last_lines = []
            sys.stdout.write(f"\033[1;{scroll_bottom}r")
            sys.stdout.write(f"\033[{scroll_bottom + 1};1H\033[J")
            sys.stdout.write(f"\033[{scroll_bottom};1H")

        lines = self._build_footer_lines(w, final=final)

        # Differential update — only write lines that changed.
        # Use padded overwrite instead of \033[2K to avoid the erase flash.
        for i, line in enumerate(lines):
            if i >= len(self._last_lines) or self._last_lines[i] != line:
                row = scroll_bottom + 1 + i
                # Pad to exact terminal width so any previous longer content is overwritten
                padded = line[:w].ljust(w)
                sys.stdout.write(f"\033[{row};1H{padded}")

        self._last_lines = list(lines)
        sys.stdout.write(f"\033[{scroll_bottom};1H")
        sys.stdout.flush()

    def _build_footer_lines(self, w: int, final: bool = False) -> List[str]:
        sep = "─" * w
        now = time.time()
        BAR_W = 22   # both bars same width → columns align

        # Row 1 — top separator
        lines: List[str] = [sep]

        # Row 2 — stage label + active sample combined on one line
        if self._phase_n:
            stage_label = f"  Phase {self._phase_n}/{self._phase_total}  {self._phase_label}"
        else:
            stage_label = "  Initializing ..."
        if self._active_lib_id and not final:
            active_elapsed = _fmt_elapsed(now - self._active_t0)
            stage_str = f"  {self._active_stage}" if self._active_stage else ""
            active_part = f"   ▶ {self._active_lib_id}{stage_str}  [{active_elapsed}]"
            combined = stage_label + active_part
            lines.append(combined[:w])
        else:
            lines.append(stage_label)

        # Row 3 — current stage progress bar (or running timer for DB-build with 0 samples)
        if self._phase_n_samples > 0:
            ph_bar = _mini_bar(self._phase_done, self._phase_n_samples, width=BAR_W)
            reads_str = f"  {self._total_reads:,} reads" if self._total_reads else ""
            taxa_str = f"  {self._total_taxa:,} taxa" if self._total_taxa else ""
            lines.append(
                f"  {'Stage':<7}[{ph_bar}]  {self._phase_done}/{self._phase_n_samples}"
                f"{reads_str}{taxa_str}"
            )
        else:
            # Non-sample phase (e.g. DB build): show running timer
            ph_elapsed = now - self._phase_start
            lines.append(f"  {'Stage':<7}  running ...  [{_fmt_elapsed(ph_elapsed)}]")

        # Row 4 — global / total progress bar + elapsed + ETA
        g_elapsed = now - self._global_start
        g_bar = _mini_bar(self._global_done, self._global_n, width=BAR_W)
        g_eta = _eta_str(g_elapsed, self._global_done, self._global_n, self._phase_times)
        g_line = (
            f"  {'Total':<7}[{g_bar}]  {self._global_done}/{self._global_n}"
            f"  elapsed: {_fmt_elapsed(g_elapsed)}"
        )
        if g_eta:
            g_line += f"  {g_eta}"
        lines.append(g_line)

        # Row 5 — system resources
        ram = _ram_str()
        cpu = _cpu_str()
        res_parts: List[str] = []
        if ram:
            res_parts.append(ram)
        if cpu:
            res_parts.append(cpu)
        lines.append("  " + "  ·  ".join(res_parts) if res_parts else "")

        # Row 6 — bottom separator
        lines.append(sep)

        # Row 7 — recent completions
        if self._recent:
            entries = [f"✓ {lid}  {right}" for lid, right in self._recent[-5:]]
            recent_line = "  " + "   │   ".join(entries)
            if len(recent_line) > w:
                entries = [f"✓ {lid}  {right}" for lid, right in self._recent[-3:]]
                recent_line = "  " + "   │   ".join(entries)
            lines.append(recent_line[:w])
        else:
            lines.append("  (none yet)")

        # Row 8 — blank padding
        lines.append("")

        return lines

    def _print_fallback(self) -> None:
        now = time.time()
        elapsed = now - self._global_start
        ph_elapsed = now - self._phase_start
        eta = _eta_str(ph_elapsed, self._phase_done, self._phase_n_samples, self._phase_times)
        bar = _mini_bar(self._phase_done, self._phase_n_samples, width=18)
        ram = _ram_str()
        active_part = ""
        if self._active_lib_id:
            sample_elapsed = _fmt_elapsed(now - self._active_t0) if self._active_t0 else ""
            stage = f"  {self._active_stage}" if self._active_stage else ""
            active_part = f"  ·  ▶ {self._active_lib_id}{stage}"
            if sample_elapsed:
                active_part += f"  [{sample_elapsed}]"
        parts = [
            f"  [{self._phase_done}/{self._phase_n_samples}  {self._phase_label}]"
            f"  [{bar}]  elapsed: {_fmt_elapsed(elapsed)}"
            + active_part
        ]
        if eta:
            parts.append(eta)
        if ram:
            parts.append(ram)
        print("  ".join(parts), flush=True)
