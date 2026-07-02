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

import math
import os
import sys
import threading
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

_RECENT_MAX = 5
_BURNIN = 1
_REFRESH_SEC = 0.5
_FALLBACK_SEC = 30.0
FOOTER_HEIGHT = 8  # lines reserved at bottom of terminal

# ---------------------------------------------------------------------------
# Ocean wave animation — multi-row sinusoidal wave with bobbing boat
# ---------------------------------------------------------------------------
_WAVE_ROWS = 3         # rows used for the wave block inside the footer

_WAVE_OMEGA_A = 0.30   # main wave spatial frequency (rad/char)
_WAVE_OMEGA_B = 0.18   # second-harmonic spatial frequency
_WAVE_SPEED_A = 1.2    # main wave scroll speed (rad/sec)
_WAVE_SPEED_B = 0.75   # second-harmonic scroll speed

_WATER_DEEP  = 18      # ANSI-256 dark navy
_WATER_MID   = 27      # ANSI-256 mid blue
_WATER_SURF  = 39      # ANSI-256 lighter blue
_WATER_FOAM  = 87      # ANSI-256 cyan-ish
_WATER_CREST = 123     # ANSI-256 light cyan
_BOAT_CHAR   = "⛵"    # 2-column wide emoji

_REFRESH_SEC = 0.5     # animation refresh rate (seconds)


def _wave_grid(width: int, elapsed: float, n_rows: int = _WAVE_ROWS) -> List[str]:
    """Return n_rows ANSI-coloured strings forming a scrolling 2-D ocean wave.

    Row 0 = top (sky / wave crests).  Row n_rows-1 = bottom (deep water).
    A two-harmonic sine drives the surface height at every column; the boat
    (⛵, 2-cols wide) is fixed at width//3 and bobs with that surface.

    Characters used:
      Above surface : space
      At surface    : ≋ / ~   (crest; brighter at high crests)
      Below surface : ▒ ▓ █   (shallow → deep; colour darkens with depth)
    """
    if n_rows < 2:
        n_rows = 2
    boat_col = max(2, width // 3)

    # Surface row for each column: float in [0, n_rows-1].
    # Mean at 35 % from top; amplitude covers ±40 % of height.
    mid_row = (n_rows - 1) * 0.35
    amp     = (n_rows - 1) * 0.40

    surf: List[float] = []
    for x in range(width):
        v = (math.sin(_WAVE_OMEGA_A * x - _WAVE_SPEED_A * elapsed)
             + 0.45 * math.sin(_WAVE_OMEGA_B * x - _WAVE_SPEED_B * elapsed + 1.2))
        v /= 1.45                              # normalise to ≈ [-1, 1]
        surf.append(max(0.0, min(float(n_rows - 1), mid_row + amp * v)))

    # Boat sits on surface; cap so at least one water row remains below.
    boat_row = min(int(surf[boat_col]), n_rows - 2)

    crest_chars = "≋~"
    fill_chars  = "▒▓█"    # shallow → deep

    lines: List[str] = []
    for row in range(n_rows):
        parts: List[str] = []
        col = 0
        while col < width:
            s = surf[col]
            is_boat = (col == boat_col)

            if is_boat:
                # ⛵ occupies 2 terminal columns
                if row == boat_row:
                    parts.append(f"\033[38;5;231m{_BOAT_CHAR}\033[0m")
                elif row < boat_row:
                    parts.append("  ")   # sky above boat
                else:
                    depth_frac = (row - s) / max(0.1, (n_rows - 1) - s)
                    fi    = min(len(fill_chars) - 1, int(depth_frac * len(fill_chars)))
                    color = (_WATER_SURF if depth_frac < 0.4
                             else _WATER_MID if depth_frac < 0.7 else _WATER_DEEP)
                    fc = fill_chars[fi]
                    parts.append(f"\033[38;5;{color}m{fc}{fc}\033[0m")
                col += 2
            else:
                s_int = int(s)
                if row < s_int:
                    # Sky — above surface
                    parts.append(" ")
                elif row == s_int:
                    # Wave surface — crest character
                    frac = s - s_int
                    ci = int(frac * len(crest_chars)) % len(crest_chars)
                    height_frac = 1.0 - s / max(1, n_rows - 1)
                    color = (_WATER_CREST if height_frac > 0.60
                             else _WATER_FOAM if height_frac > 0.30
                             else _WATER_SURF)
                    parts.append(f"\033[38;5;{color}m{crest_chars[ci]}\033[0m")
                else:
                    # Below surface — water fill, darker deeper
                    depth_frac = (row - s) / max(0.1, (n_rows - 1) - s)
                    fi    = min(len(fill_chars) - 1, int(depth_frac * len(fill_chars)))
                    color = (_WATER_SURF if depth_frac < 0.4
                             else _WATER_MID if depth_frac < 0.7 else _WATER_DEEP)
                    parts.append(f"\033[38;5;{color}m{fill_chars[fi]}\033[0m")
                col += 1

        lines.append("".join(parts))

    return lines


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
    min_ref_length: int = 300,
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
    print("  Phase 2  —  Reference DB Build  (RefKing tier selection)")
    print("  " + sep_l[2:])
    _kv("DB mode", "shared — one LAST DB for all samples" if use_shared_db
        else "per-library — separate DB per sample",
        raw=use_shared_db, default=True)
    _kv("Max seqs per taxon", str(max_seqs_per_taxon) if max_seqs_per_taxon
        else "auto-scaled  (based on screened taxon count + available RAM)")
    _kv("Min ref sequence length", f"{min_ref_length} bp",
        raw=min_ref_length, default=300,
        note="short highly-conserved refs removed below this threshold")
    _kv("XR_/XM_ filter", "enabled  (predicted/alternative-splice refs excluded)")
    _kv_bool("Chunked alignment DB", chunked_db, default=True,
             yes="yes  (large DBs split at family rank for parallel alignment)",
             no="no  (single-volume DB)")
    print()
    print(f"  Reference tier caps  (per-kingdom; Tier 1 = organelles/barcodes, Tier 2 = chromosomes)")
    print(f"  {'─' * 24}  {'─' * 8}  {'─' * 8}  {'─' * 8}  {'─' * 8}  {'─' * 8}")
    print(f"  {'Kingdom':<24}  {'Organelle':>8}  {'Chr/Geno':>8}  {'Barcode':>8}  {'GenBank':>8}  {'Predict':>8}")
    print(f"  {'─' * 24}  {'─' * 8}  {'─' * 8}  {'─' * 8}  {'─' * 8}  {'─' * 8}")
    for kname, org, chr_, bar, gen, pred in [
        ("Bacteria/Archaea",  "—",  "3", "10", "5",  "—"),
        ("Eukaryota (anim.)", "3",  "5", "10", "10", "5"),
        ("Eukaryota (plant)", "3",  "0", "10", "5",  "—"),
        ("Fungi",             "3",  "2", "10", "5",  "—"),
        ("Virus",             "—",  "3", "10", "5",  "—"),
    ]:
        print(f"  {kname:<24}  {org:>8}  {chr_:>8}  {bar:>8}  {gen:>8}  {pred:>8}")
    print(f"  (organelle diversity selection: up to 15 haplotypes per taxon for mammals/fish)")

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

    hit_cfg = cfg.get("hit_filters", {})
    weights_cfg = cfg.get("weights", {})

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

    # ── Hit filters ───────────────────────────────────────────────────────────
    print()
    print(f"  Hit filters  (applied to each LAST alignment before scoring)")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")

    top_frac = float(hit_cfg.get("top_bitscore_fraction", 0.80))
    _row("top_bitscore_fraction", top_frac, 0.80,
         "only hits within this fraction of the read's best bitscore are kept")
    min_bs = float(hit_cfg.get("min_bitscore", 0))
    _row("min_bitscore", min_bs, 0,
         "hard bitscore floor — 0 = disabled (relative window does the filtering)")
    min_pid = float(hit_cfg.get("min_pident", 0))
    _row("min_pident (%)", min_pid, 0,
         "hard percent-identity floor — 0 = disabled")
    min_qcov = float(hit_cfg.get("min_qcov", 0.0))
    _row("min_query_coverage", min_qcov, 0.0,
         "fraction of read covered by alignment — 0 = disabled")

    # ── Per-read RELIC scoring weights ────────────────────────────────────────
    print()
    print(f"  Per-read RELIC score  =  bitscore^w₁ × qcov^w₂ × identity^w₃ × ...")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")

    _row("w₁  bitscore exponent",
         float(weights_cfg.get("bitscore", 1.0)), 1.0,
         "primary alignment quality signal")
    _row("w₂  query coverage exponent",
         float(weights_cfg.get("query_coverage", 0.85)), 0.85,
         "fraction of read covered by alignment")
    _row("w₃  identity exponent",
         float(weights_cfg.get("identity", 0.65)), 0.65,
         "% match between read and reference")
    _row("w₄  alignment length exponent",
         float(weights_cfg.get("alignment_length", 0.30)), 0.30,
         "longer alignments are more informative")
    _row("w₅  EM support boost",
         float(weights_cfg.get("em_support", 0.30)), 0.30,
         "reads consistent with prior EM round are up-weighted")
    _row("w₆  taxonomic coherence",
         float(weights_cfg.get("taxonomic_coherence", 0.60)), 0.60,
         "sibling hits from the same taxon reinforce each other")
    _row("w₇  isolated hit penalty",
         float(weights_cfg.get("isolated_hit_penalty", 0.45)), 0.45,
         "single hit with no sibling support is penalised")
    w_reg = float(weights_cfg.get("regional_prior", 0.0))
    _row("w₈  regional prior",
         w_reg, 0.0,
         "ecological plausibility boost — 0 = disabled unless --regional-taxa supplied")

    # ── Post-classification output filters (summary section) ──────────────────
    print()
    print(f"  Post-classification output filters")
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

    # ── Composite authenticity formula ────────────────────────────────────────
    print()
    print(f"  Composite authenticity score  (0–1; used for filtering and spider chart)")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")
    print(f"  {'Component':<48}  {'Weight':>6}  Description")
    print(f"  {'─' * 48}  {'─' * 6}  ─────────")
    for label, weight, note in [
        ("Posterior probability (LCA fit)",    "25%", "Bayesian posterior mean across assigned reads"),
        ("Genomic windows (breadth proxy)",    "20%", "log-scaled distinct reference windows covered"),
        ("Gini uniformity (anti-stacking)",    "15%", "1 − Gini: 0=stacked, 1=uniform coverage"),
        ("SES uniformity (anti-stacking)",     "15%", "1 / stack_excess_score"),
        ("Reference breadth",                 "10%", "fraction of reference length covered"),
        ("aDNA damage score",                  " 7%", "terminal C→T / G→A rate (scaled by kingdom)"),
        ("Per-reference SES",                  " 5%", "catches stacking diluted by clean accessions"),
        ("Read count (log-scaled)",            " 3%", "saturates at ~10,000 reads"),
    ]:
        print(f"  {label:<48}  {weight:>6}  {note}")
    print(f"  (damage weight reduced for short-reference kingdoms: fungi, protists)")

    using_defaults = not any(k in summary_cfg for k in DEFAULTS) and not hit_cfg and not weights_cfg
    if using_defaults:
        print()
        print("  All settings at defaults.  Override via --config TOML.")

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
    merged_sqlite: Any = None,
) -> None:
    """Print end-of-run summary with output file locations and per-sample top taxa."""
    import sqlite3 as _sqlite3
    import json as _json
    import csv as _csv

    w = _tui_width()
    sep_d = "═" * w
    sep_l = "─" * w

    print()
    print(sep_d)
    print(f"  Batch complete  ──  {_fmt_elapsed(elapsed_sec)}"
          f"  ──  {n_ok} ok"
          + (f"  ·  {n_failed} FAILED" if n_failed else ""))
    print(sep_d)

    outdir_p = Path(str(outdir))
    libs_dir = outdir_p / "Libraries"

    fillet_files: List[Path] = []
    if libs_dir.exists():
        fillet_files = sorted(libs_dir.glob("*.fillet"))

    # ── Parse batch_stats.tsv ────────────────────────────────────────────────
    stats_p = Path(str(batch_stats_path or (outdir_p / "batch_stats.tsv")))
    stats_rows: Dict[str, Dict[str, str]] = {}
    if stats_p.exists():
        try:
            with open(stats_p, newline="", encoding="utf-8") as _f:
                reader = _csv.DictReader(_f, delimiter="\t")
                for row in reader:
                    lib_id = row.get("Library_ID", "")
                    if lib_id:
                        stats_rows[lib_id] = row
        except Exception:
            pass

    def _si(key: str, row: Dict[str, str], default: str = "?") -> str:
        v = row.get(key, "")
        return v if v else default

    def _fi(key: str, row: Dict[str, str]) -> Optional[float]:
        v = row.get(key, "")
        try:
            return float(v)
        except (ValueError, TypeError):
            return None

    # ── Read funnel (aggregate across all samples) ────────────────────────────
    print()
    print("  Read processing funnel")
    print("  " + sep_l[2:])

    if stats_rows:
        # Column widths
        id_w = max((len(s["library_id"]) for s in samples), default=10)
        id_w = max(id_w, 8)
        cols_h = f"  {'Library':<{id_w}}  {'Raw':>10}  {'Dedup':>10}  {'Screened':>10}  {'LAST hits':>10}  {'Assigned':>10}  {'Taxa':>6}  {'Dmg%':>5}  Status"
        print(cols_h)
        print("  " + "─" * (len(cols_h) - 2))

        total_raw = total_dedup = total_hits = total_assigned = total_taxa = 0
        failed_libs: List[str] = []

        for s in samples:
            lib_id = s["library_id"]
            row = stats_rows.get(lib_id, {})
            # Raw: prefer Raw_Reads; fall back to After_Adapter_Trim as best proxy
            raw = _fi("Raw_Reads", row) or _fi("After_Adapter_Trim", row)
            dedup = _fi("After_Dedup", row)
            # Into LAST aligner
            into_last = _fi("Into_Screening", row) or dedup
            # LAST hits: prefer explicit column; fall back to assigned + unassigned
            hits = _fi("Reads_With_Hits", row)
            if hits is None:
                _assigned = _fi("Reads_Assigned", row) or 0
                _unass = _fi("Reads_Unassigned", row) or 0
                if _assigned or _unass:
                    hits = _assigned + _unass
            assigned = _fi("Reads_Assigned", row)
            taxa = _fi("Taxa_With_Reads", row)
            dmg = _fi("Mean_Damage_Score", row)
            status = _si("Status", row, "?")

            def _fmt_n(v: Optional[float]) -> str:
                return f"{int(v):,}" if v is not None else "?"

            dmg_str = f"{dmg * 100:.1f}" if dmg is not None else "?"
            print(
                f"  {lib_id:<{id_w}}"
                f"  {_fmt_n(raw):>10}"
                f"  {_fmt_n(dedup):>10}"
                f"  {_fmt_n(into_last):>10}"
                f"  {_fmt_n(hits):>10}"
                f"  {_fmt_n(assigned):>10}"
                f"  {_fmt_n(taxa):>6}"
                f"  {dmg_str:>5}"
                f"  {status}"
            )
            if raw:
                total_raw += int(raw)
            if dedup:
                total_dedup += int(dedup)
            if hits:
                total_hits += int(hits)
            if assigned:
                total_assigned += int(assigned)
            if taxa:
                total_taxa += int(taxa)
            if status not in ("complete", "ok"):
                failed_libs.append(lib_id)

        print("  " + "─" * (len(cols_h) - 2))
        pct_ass = f"{total_assigned / total_raw * 100:.1f}%" if total_raw > 0 else "?"
        print(
            f"  {'TOTAL':<{id_w}}"
            f"  {total_raw:>10,}"
            f"  {total_dedup:>10,}"
            f"  {'—':>10}"
            f"  {total_hits:>10,}"
            f"  {total_assigned:>10,}"
            f"  {total_taxa:>6,}"
            f"  {'':>5}"
            f"  {pct_ass} assigned"
        )
        if failed_libs:
            print()
            print(f"  WARNINGS: {len(failed_libs)} librar{'ies' if len(failed_libs) != 1 else 'y'} did not complete: {', '.join(failed_libs)}")
    else:
        print("  (batch_stats.tsv not found)")

    # ── Per-sample top taxa ───────────────────────────────────────────────────
    print()
    print("  Top taxa per sample  (by direct weighted reads)")
    print("  " + sep_l[2:])

    RANKS = ("species", "genus", "family")
    TOP_N = 3

    def _query_fillet(fillet_path: Path) -> Optional[Dict[str, Any]]:
        """Return dict with top_taxa, versions_json, damage_summary from a .fillet SQLite DB."""
        try:
            con = _sqlite3.connect(str(fillet_path), timeout=5.0,
                                   check_same_thread=False)
            con.row_factory = _sqlite3.Row

            # Top taxa by direct_weighted_reads (stored inside metrics_json)
            rows = con.execute(
                """
                SELECT t.name, t.rank, s.metrics_json
                FROM   taxon t
                JOIN   summary s ON t.taxid = s.taxid
                WHERE  t.rank IN ('species','genus','family')
                """
            ).fetchall()
            by_rank: Dict[str, List[tuple]] = {}
            dmg_scores: List[float] = []
            for row in rows:
                try:
                    m = _json.loads(row["metrics_json"])
                    dwr = float(m.get("direct_weighted_reads", 0) or 0)
                    if dwr > 0:
                        by_rank.setdefault(row["rank"], []).append((row["name"], dwr))
                    dmg = m.get("mean_damage_score")
                    if dmg:
                        dmg_scores.append(float(dmg))
                except Exception:
                    pass

            for rank in by_rank:
                by_rank[rank].sort(key=lambda x: x[1], reverse=True)

            # Software versions
            versions_json: str = ""
            try:
                v_row = con.execute(
                    "SELECT value FROM meta WHERE key='versions_json'"
                ).fetchone()
                if v_row:
                    versions_json = v_row[0]
            except Exception:
                pass

            con.close()
            return {
                "by_rank": by_rank,
                "mean_dmg": sum(dmg_scores) / len(dmg_scores) if dmg_scores else None,
                "versions_json": versions_json,
            }
        except Exception:
            return None

    versions_json_str: str = ""
    for s in samples:
        lib_id = s["library_id"]
        fillet_p = libs_dir / f"{lib_id}.fillet"
        if not fillet_p.exists():
            fillet_p = libs_dir / f"{lib_id}.fltmerge"

        print(f"  {lib_id}")
        if not fillet_p.exists():
            print(f"    (output not found — may have failed or still running)")
            continue

        result = _query_fillet(fillet_p)
        if result is None:
            print(f"    (could not read database)")
            continue

        by_rank = result["by_rank"]
        if not by_rank:
            print(f"    (no taxa with direct reads)")
        else:
            for rank in RANKS:
                entries = by_rank.get(rank, [])[:TOP_N]
                if entries:
                    top_str = "  |  ".join(
                        f"{name}  ({reads:,.0f})" for name, reads in entries
                    )
                    print(f"    {rank:<10}  {top_str}")

        dmg = result.get("mean_dmg")
        if dmg is not None:
            print(f"    {'mean damage':<10}  {dmg * 100:.2f}%  (across taxa with direct reads)")

        if result.get("versions_json") and not versions_json_str:
            versions_json_str = result["versions_json"]

    # ── Software versions ─────────────────────────────────────────────────────
    if versions_json_str:
        try:
            vd = _json.loads(versions_json_str)
            print()
            print("  Software versions  (recorded in output databases)")
            print("  " + sep_l[2:])
            KEY_TOOLS = ["fillet", "fastp", "krakenuniq", "kraken2", "lastdb", "lastal",
                         "blastdbcmd", "PyQt6"]
            for tool in KEY_TOOLS:
                info = vd.get(tool)
                if info:
                    ver = info.get("version", "?")
                    if ver and ver not in ("not found", "unknown flag: --version", "USAGE"):
                        # strip "lastdb 1650" → "1650" (tool name repeated in version string)
                        if ver.lower().startswith(tool.lower() + " "):
                            ver = ver[len(tool) + 1:].strip()
                        print(f"  {tool:<18}  {ver}")
        except Exception:
            pass

    # ── Output files ─────────────────────────────────────────────────────────
    print()
    print("  Output files")
    print("  " + sep_l[2:])

    if fillet_files:
        print(f"  {'Individual DBs':<22}  {libs_dir}/")
        for fp in fillet_files:
            try:
                sz = fp.stat().st_size
                sz_str = f"{sz / 1e6:.1f} MB" if sz < 1e9 else f"{sz / 1e9:.2f} GB"
            except OSError:
                sz_str = "?"
            print(f"    {fp.name:<40}  {sz_str}")
    else:
        print(f"  {'Individual DBs':<22}  (none found in {libs_dir})")

    # comparison .fltcomp
    fltcomp_p: Optional[Path] = None
    if merged_sqlite:
        fltcomp_p = Path(str(merged_sqlite))
    else:
        candidate = outdir_p / "Libraries" / "batch.fltcomp"
        if candidate.exists():
            fltcomp_p = candidate

    if fltcomp_p and fltcomp_p.exists():
        try:
            sz = fltcomp_p.stat().st_size
            sz_str = f"{sz / 1e6:.1f} MB" if sz < 1e9 else f"{sz / 1e9:.2f} GB"
        except OSError:
            sz_str = "?"
        print(f"  {'Comparison DB':<22}  {fltcomp_p}  ({sz_str})")
    else:
        print(f"  {'Comparison DB':<22}  (not generated — use 'fillet merge' to create)")

    if stats_p.exists():
        print(f"  {'Batch stats TSV':<22}  {stats_p}")
        print(f"  {'Batch stats XLSX':<22}  {stats_p.with_suffix('.xlsx')}")

    log_p = Path(str(run_log_path or (outdir_p / "batch_run_log.txt")))
    if log_p.exists():
        print(f"  {'Run log':<22}  {log_p}")

    screening_dir = outdir_p / "screening"
    if screening_dir.exists():
        print(f"  {'Screening reports':<22}  {screening_dir}/")

    shared_db = outdir_p / "shared_last_db"
    if shared_db.exists():
        try:
            total_sz = sum(f.stat().st_size for f in shared_db.iterdir() if f.is_file())
            sz_str = f"{total_sz / 1e9:.1f} GB"
        except OSError:
            sz_str = "?"
        print(f"  {'Shared LAST DB':<22}  {shared_db}/  ({sz_str})")

    # ── Next steps ────────────────────────────────────────────────────────────
    print()
    print("  Next steps")
    print("  " + sep_l[2:])
    print("  1.  Open the GUI to explore results interactively:")
    if fltcomp_p and fltcomp_p.exists():
        print(f"        fillet gui {fltcomp_p}")
        print(f"        (comparison view — all {n_ok} samples side-by-side)")
    elif fillet_files:
        for fp in fillet_files[:3]:
            print(f"        fillet gui {fp}")
    else:
        print(f"        fillet gui <path/to/library.fillet>")
    print()
    print("  2.  Compare samples (if not already done):")
    print(f"        fillet merge {libs_dir}/*.fillet --output comparison.fltcomp")
    print()
    print("  3.  Review per-sample stats:")
    print(f"        {stats_p}")
    if log_p.exists():
        print(f"        {log_p}")
    print()
    print("  4.  Check plausibility / ecological context (if --regional-taxa was used):")
    print(f"        Look for eco_support / pal_support badges in the auth panel")
    print()
    print("  5.  For publication figures:")
    print(f"        File → Export publication figure  (in the GUI)")
    print(f"        Or: fillet plot <library.fillet> --format pdf")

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

        # Open /dev/tty directly so the footer renders even when stdout is piped
        # to an external `tee` command (which makes isatty() return False on the
        # pipe end, breaking scroll-region mode).  Falls back to the real stdout
        # if /dev/tty cannot be opened (CI, batch job, true non-TTY run).
        _dev_tty = None
        try:
            _dev_tty = open("/dev/tty", "w")  # noqa: WPS515
        except OSError:
            pass

        if _dev_tty is not None:
            self._is_tty = bool(verbose)
            self._tty_out = _dev_tty
            self._owns_tty = True
        else:
            _real = getattr(sys.stdout, "_real", sys.stdout)
            self._is_tty = verbose and _real.isatty()
            self._tty_out = _real
            self._owns_tty = False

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

        # Animation state (plasma wave during idle DB-build phases)
        self._anim_frame: int = 0

        # DB build sub-stage label (shown in footer during Phase 2)
        self._db_substage: str = ""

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
            self._tty_out.write("\033[r")           # reset scroll region
            self._tty_out.write(f"\033[{self._scroll_bottom + FOOTER_HEIGHT};1H\n")
            self._tty_out.flush()
        elif self._verbose:
            self._print_fallback()
        # Close /dev/tty if we opened it
        if self._owns_tty:
            try:
                self._tty_out.close()
            except OSError:
                pass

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
            self._db_substage = ""  # clear sub-stage label from previous phase
            self._anim_frame = 0
            if self._is_tty:
                self._draw_footer()

    def set_db_substage(self, label: str) -> None:
        """Update the sub-stage label shown in the footer during DB build phases."""
        with self._lock:
            self._db_substage = label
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

    def _terminal_size(self) -> Tuple[int, int]:
        """Return (columns, rows) for the real terminal.

        When we own /dev/tty (stdout was piped to an external tee), query the
        tty fd directly — os.get_terminal_size() with no args queries stdout
        (fd 1), which is a pipe and raises OSError, causing a wrong 24-row
        fallback that places the footer in the middle of the screen.
        """
        try:
            return os.get_terminal_size(self._tty_out.fileno())
        except OSError:
            pass
        try:
            return os.get_terminal_size()
        except OSError:
            return (100, 24)

    def _setup_scroll_region(self) -> None:
        w, rows = self._terminal_size()
        self._scroll_bottom = max(10, rows - FOOTER_HEIGHT)
        self._last_w = w
        # Set scroll region: rows 1 to scroll_bottom
        self._tty_out.write(f"\033[1;{self._scroll_bottom}r")
        # Clear footer area
        self._tty_out.write(f"\033[{self._scroll_bottom + 1};1H\033[J")
        # Return cursor to top of scroll region
        self._tty_out.write("\033[1;1H")
        self._tty_out.flush()

    def _update_scroll_region(self) -> None:
        """Re-establish scroll region (handles terminal resize)."""
        w, rows = self._terminal_size()
        self._scroll_bottom = max(10, rows - FOOTER_HEIGHT)
        self._tty_out.write(f"\033[1;{self._scroll_bottom}r")

    # ── Footer rendering ──────────────────────────────────────────────────────

    def _draw_footer(self, final: bool = False) -> None:
        if not self._is_tty:
            return
        w, rows = self._terminal_size()

        scroll_bottom = max(10, rows - FOOTER_HEIGHT)

        # On first call or terminal resize: re-establish scroll region and force full redraw
        if scroll_bottom != self._scroll_bottom or w != self._last_w:
            self._scroll_bottom = scroll_bottom
            self._last_w = w
            self._last_lines = []
            self._tty_out.write(f"\033[1;{scroll_bottom}r")
            self._tty_out.write(f"\033[{scroll_bottom + 1};1H\033[J")
            self._tty_out.write(f"\033[{scroll_bottom};1H")

        lines = self._build_footer_lines(w, final=final)

        # Differential update — only write lines that changed.
        # Lines with ANSI escape codes (e.g. plasma animation) use \033[2K to clear
        # before writing, since their raw string length includes escape sequences and
        # can't be padded to terminal width with ljust().  Plain lines use padded
        # overwrite to avoid the erase flash.
        for i, line in enumerate(lines):
            has_ansi = "\033[" in line
            changed = (i >= len(self._last_lines) or self._last_lines[i] != line)
            if changed or has_ansi:
                row = scroll_bottom + 1 + i
                if has_ansi:
                    self._tty_out.write(f"\033[{row};1H\033[2K{line}\033[0m")
                else:
                    padded = line[:w].ljust(w)
                    self._tty_out.write(f"\033[{row};1H{padded}")

        self._last_lines = list(lines)
        self._tty_out.write(f"\033[{scroll_bottom};1H")
        self._tty_out.flush()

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

        # Row 3 — current stage progress bar, or start of DB-build wave block
        if self._phase_n_samples > 0:
            ph_bar = _mini_bar(self._phase_done, self._phase_n_samples, width=BAR_W)
            reads_str = f"  {self._total_reads:,} reads" if self._total_reads else ""
            taxa_str = f"  {self._total_taxa:,} taxa" if self._total_taxa else ""
            lines.append(
                f"  {'Stage':<7}[{ph_bar}]  {self._phase_done}/{self._phase_n_samples}"
                f"{reads_str}{taxa_str}"
            )
        else:
            # DB-build phase: rows 3-8 = timer / wave (3 rows) / resources / count.
            # The global progress bar is omitted — it is always 0/N here and uninformative.
            ph_elapsed = now - self._phase_start
            substage_str = f"  {self._db_substage}" if self._db_substage else ""
            # Row 3: running timer + substage label
            lines.append(
                f"  {'Stage':<7}  running  [{_fmt_elapsed(ph_elapsed)}]{substage_str}"
            )
            # Rows 4-6: three-row wave animation spanning the full terminal width.
            # Time-based position so speed is consistent at any refresh rate.
            # Written to /dev/tty only; never reaches _TeeStream or log files.
            for wl in _wave_grid(w, ph_elapsed):
                lines.append(wl)
            # Row 7: system resources
            ram = _ram_str()
            cpu = _cpu_str()
            res_parts: List[str] = []
            if ram:
                res_parts.append(ram)
            if cpu:
                res_parts.append(cpu)
            lines.append("  " + "  ·  ".join(res_parts) if res_parts else "")
            # Row 8: completion count
            count_str = f"  Completed: {self._global_done}/{self._global_n}"
            if self._recent:
                entries = [f"✓ {lid}  {right}" for lid, right in self._recent[-3:]]
                recent_line = count_str + "   ─   " + "   │   ".join(entries)
                lines.append(recent_line[:w] if len(recent_line) > w else recent_line)
            else:
                lines.append(count_str)
            return lines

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

        # Row 7 — completion count + recent completions
        count_str = f"  Completed: {self._global_done}/{self._global_n}"
        if self._recent:
            entries = [f"✓ {lid}  {right}" for lid, right in self._recent[-5:]]
            recent_line = count_str + "   ─   " + "   │   ".join(entries)
            if len(recent_line) > w:
                entries = [f"✓ {lid}  {right}" for lid, right in self._recent[-3:]]
                recent_line = count_str + "   ─   " + "   │   ".join(entries)
            lines.append(recent_line[:w])
        else:
            lines.append(count_str)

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
