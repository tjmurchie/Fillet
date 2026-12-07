"""Single definition of the coarse (default 200-bin) reference-coverage profile.

Shared by the static damage-page "Reference Coverage" panel
(damage_plots.taxon_coverage_profile) and the summary statistics that feed the
Coverage spoke (relic_lca coarse_* TaxonSummary fields), so the panel and the
spoke can never disagree about what "bin breadth" means.

Bin rule: bin = int(pos / slen * bins); a read increments every bin from its
start bin through its end bin. The profile is for the PRIMARY reference (the
accession with the most coordinate-bearing reads).
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

DEFAULT_BINS = 200
MIN_BINS = 10

# Cumulative-depth thresholds shown in the coverage inset (PDF + GUI) and used by the
# coverage class: exact fraction of reference bases covered at >= 1x / 3x / 10x.
CUM_THRESHOLDS = (1, 3, 10)

# Coverage class A-D (display only; nothing in classification reads it; not the T1-T6 evidence tier).  Owner criterion:
# Class A = at least 80% of the reference sequence covered at >= 3x depth.
ASSEMBLY_A_FRAC3 = 0.80   # A: >= 80% of bases at >= 3x
ASSEMBLY_B_FRAC1 = 0.80   # B: >= 80% at >= 1x ...
ASSEMBLY_B_FRAC3 = 0.50   # ... or >= 50% at >= 3x
ASSEMBLY_C_FRAC1 = 0.50   # C: >= 50% at >= 1x; D: below


def assembly_tier(frac_ge1: Optional[float], frac_ge3: Optional[float]) -> str:
    """Coverage class A/B/C/D (assembly readiness) from the exact base-level coverage fractions of one reference
    (fraction of bases at >= 1x and >= 3x).  '?' when the coverage is unknown."""
    if frac_ge1 is None or frac_ge3 is None:
        return "?"
    eps = 1e-9
    if frac_ge3 >= ASSEMBLY_A_FRAC3 - eps:
        return "A"
    if frac_ge1 >= ASSEMBLY_B_FRAC1 - eps or frac_ge3 >= ASSEMBLY_B_FRAC3 - eps:
        return "B"
    if frac_ge1 >= ASSEMBLY_C_FRAC1 - eps:
        return "C"
    return "D"


def assembly_tier_criterion(tier: str) -> str:
    """Short human-readable criterion for a coverage class (tooltips / docs)."""
    return {
        "A": "Coverage class A: >=80% of reference at >=3x",
        "B": "Coverage class B: >=80% at >=1x or >=50% at >=3x (not A)",
        "C": "Coverage class C: >=50% at >=1x (not A/B)",
        "D": "Coverage class D: <50% of reference at >=1x",
    }.get(tier, "Coverage class ?: coverage not available")


def assembly_tier_text(frac_ge1: Optional[float], frac_ge3: Optional[float]) -> str:
    """One-line coverage-class text for the coverage header: 'Coverage class A (99% at >=3x)'
    or an honest negative such as 'Assembly: not a candidate (3x coverage 0%)'."""
    t = assembly_tier(frac_ge1, frac_ge3)
    if t == "?":
        return "Coverage class n/a (no coverage data)"
    if t == "A":
        return f"Coverage class A ({fmt_pct(frac_ge3)} at ≥3×)"
    if t == "B":
        return f"Coverage class B, partial (≥3× {fmt_pct(frac_ge3)})"
    if t == "C":
        return f"Coverage class C, low (≥3× {fmt_pct(frac_ge3)})"
    return f"Assembly: not a candidate (3× cov {fmt_pct(frac_ge3)})"


def merged_bases(intervals: Sequence[Tuple[int, int]]) -> int:
    """Number of distinct reference bases covered by 1-based inclusive intervals."""
    total = 0
    cur_a = cur_b = None
    for a, b in sorted((min(x, y), max(x, y)) for x, y in intervals):
        if cur_b is None or a > cur_b + 1:
            if cur_b is not None:
                total += cur_b - cur_a + 1
            cur_a, cur_b = a, b
        else:
            cur_b = max(cur_b, b)
    if cur_b is not None:
        total += cur_b - cur_a + 1
    return total


def coarse_profile(
    intervals: Sequence[Tuple[int, int]], slen: int, n_bins: int = DEFAULT_BINS
) -> Optional[Dict[str, object]]:
    """Coarse profile + statistics for one reference, or None when unusable.

    Keys: depth (reads per bin), bins, bin_bp, n_reads, bin_breadth (fraction),
    expected_bin_breadth (fraction expected if the same reads landed uniformly
    at random), max_gap (largest contiguous empty run / bins), base_breadth
    (fraction of bases covered), mean_base_depth (aligned bases / slen).
    """
    if not intervals or not slen or slen <= 0:
        return None
    bins = max(1, min(n_bins, slen))
    if bins < MIN_BINS:
        return None
    depth = [0] * bins
    span_sum = 0
    aligned = 0
    for a, b in intervals:
        lo, hi = (a, b) if a <= b else (b, a)
        ba = max(0, min(bins - 1, int((lo / slen) * bins)))
        bb = max(0, min(bins - 1, int((hi / slen) * bins)))
        span_sum += bb - ba + 1
        aligned += hi - lo + 1
        for i in range(ba, bb + 1):
            depth[i] += 1
    n = len(intervals)
    covered = sum(1 for d in depth if d > 0)
    p = min(1.0, (span_sum / n) / bins)
    gap = run = 0
    for d in depth:
        run = 0 if d else run + 1
        gap = max(gap, run)
    return {
        "depth": depth,
        "bins": bins,
        "bin_bp": slen / bins,
        "n_reads": n,
        "bin_breadth": covered / bins,
        "expected_bin_breadth": 1.0 - (1.0 - p) ** n,
        "max_gap": gap / bins,
        "base_breadth": min(1.0, merged_bases(intervals) / slen),
        "mean_base_depth": aligned / slen,
    }


# ---------------------------------------------------------------------------
# Depth-in-x plotting profile (panel + GUI).  Separate from the coarse profile
# above: the coarse 200-bin definition feeds the Coverage spoke and is NOT
# changed; this is display-only and may use a different resolution.
# ---------------------------------------------------------------------------
PLOT_BINS_DEFAULT = 200        # target bin count for references > PLOT_SMALL_REF_BP
PLOT_SMALL_REF_BP = 50_000     # at/below this (organelles, plasmids) use near base-level bins
PLOT_SMALL_BIN_BP = (50, 100)  # bin width (bp) for refs <= 10 kb / <= PLOT_SMALL_REF_BP
PLOT_MAX_BINS = 1000
PLOT_MIN_BINS = 40             # never coarser than this
PLOT_MIN_EXPECTED_READS = 5.0  # want >= this many expected reads overlapping each bin


def fmt_depth_x(d: float) -> str:
    """Mean depth text: '0.021', '0.21', '3.4', '85' (caller appends the x)."""
    if d < 0.095:
        return f"{d:.3f}"
    if d < 10:
        return f"{d:.2f}" if d < 1 else f"{d:.1f}"
    return f"{d:.0f}"


def fmt_pct(frac: float) -> str:
    p = 100.0 * frac
    if 0 < p < 1:
        return f"{p:.1f}%"
    return f"{p:.0f}%"


def plot_bin_count(slen: int, n_reads: int, mean_read_len: float) -> int:
    """Number of plotting bins for one reference.

    Rule: start from a preferred resolution -- 50 bp bins (reference <= 10 kb), 100 bp bins
    (<= 50 kb), otherwise 200 bins -- then coarsen so the Poisson expectation is meaningful:
    the expected number of reads overlapping a bin under uniform placement is
    n * (L + w) / slen with w = slen / bins; when the mean depth n*L/slen is below
    PLOT_MIN_EXPECTED_READS the bin count is capped at n / (5 - depth) so that this is >= 5
    where possible.  Never fewer than PLOT_MIN_BINS (or the reference length), never more
    than PLOT_MAX_BINS."""
    if slen <= 0:
        return 1
    if slen <= 10_000:
        pref = math.ceil(slen / PLOT_SMALL_BIN_BP[0])
    elif slen <= PLOT_SMALL_REF_BP:
        pref = math.ceil(slen / PLOT_SMALL_BIN_BP[1])
    else:
        pref = PLOT_BINS_DEFAULT
    pref = min(pref, PLOT_MAX_BINS)
    depth = (n_reads * mean_read_len / slen) if slen else 0.0
    cap = pref
    if n_reads > 0 and depth < PLOT_MIN_EXPECTED_READS:
        cap = int(n_reads / (PLOT_MIN_EXPECTED_READS - depth))
    return max(1, min(slen, max(PLOT_MIN_BINS, min(pref, cap))))


def _sweep_cumulative(intervals: Sequence[Tuple[int, int]], slen: int,
                      thresholds: Sequence[int]) -> Dict[int, float]:
    """Exact fraction of reference bases covered at depth >= each threshold (1-based inclusive
    intervals; clipped to [1, slen])."""
    ev: Dict[int, int] = {}
    for a, b in intervals:
        lo, hi = (a, b) if a <= b else (b, a)
        lo = max(1, lo)
        hi = min(slen, hi)
        if hi < lo:
            continue
        ev[lo] = ev.get(lo, 0) + 1
        ev[hi + 1] = ev.get(hi + 1, 0) - 1
    out = {t: 0 for t in thresholds}
    cur = 0
    prev = 1
    for pos in sorted(ev):
        if cur > 0:
            for t in thresholds:
                if cur >= t:
                    out[t] += pos - prev
        cur += ev[pos]
        prev = pos
    return {t: out[t] / slen for t in thresholds}


def depth_profile(
    intervals: Sequence[Tuple[int, int]], slen: int, n_bins: Optional[int] = None
) -> Optional[Dict[str, object]]:
    """Depth (in x) per bin for the plotting panels (PDF damage page and GUI).

    depth_x[i] = (sum over reads of the number of read bases inside bin i) / bin width, i.e. the
    mean per-base depth in the bin.  Keys: bins, bin_bp, depth_x, mean_depth (aligned bases /
    slen), band_lo/band_hi (mean +/- 2 sd of the per-bin depth expected if the same reads were
    placed uniformly at random: compound Poisson, variance = sum_i I(L_i, w) / (slen * w^2),
    I = 2m^3/3 + m^2 (M - m), m = min(L, w), M = max(L, w); lower bound clipped at 0),
    cum (exact fraction of bases at >= 1x / 3x / 10x, CUM_THRESHOLDS), n_reads, empty (fraction of empty bins).
    None when unusable."""
    if not intervals or not slen or slen <= 0:
        return None
    ivs = []
    for a, b in intervals:
        lo, hi = (a, b) if a <= b else (b, a)
        lo = max(1, int(lo))
        hi = min(int(slen), int(hi))
        if hi >= lo:
            ivs.append((lo, hi))
    if not ivs:
        return None
    n = len(ivs)
    aligned = sum(hi - lo + 1 for lo, hi in ivs)
    if n_bins is None:
        n_bins = plot_bin_count(slen, n, aligned / n)
    bins = max(1, min(int(n_bins), slen, PLOT_MAX_BINS))
    w = slen / bins
    ov = [0.0] * bins
    for lo, hi in ivs:
        s0, e0 = lo - 1, hi                      # half-open [s0, e0)
        ba = max(0, min(bins - 1, int(s0 / w)))
        bb = max(0, min(bins - 1, int((e0 - 1e-9) / w)))
        for i in range(ba, bb + 1):
            ov[i] += max(0.0, min(e0, (i + 1) * w) - max(s0, i * w))
    depth_x = [v / w for v in ov]
    mean_depth = aligned / slen
    var = 0.0
    for lo, hi in ivs:
        L = hi - lo + 1
        m, M = (L, w) if L <= w else (w, L)
        var += 2.0 * m ** 3 / 3.0 + m * m * (M - m)
    sd = math.sqrt(var / (slen * w * w))
    return {
        "bins": bins,
        "bin_bp": w,
        "depth_x": depth_x,
        "mean_depth": mean_depth,
        "band_lo": max(0.0, mean_depth - 2.0 * sd),
        "band_hi": mean_depth + 2.0 * sd,
        "cum": _sweep_cumulative(ivs, slen, CUM_THRESHOLDS),
        "n_reads": n,
        "empty": sum(1 for d in depth_x if d <= 1e-12) / bins,
    }


def primary_cumulative_from_intervals(
    intervals_by_ref: Dict[str, List[Tuple[int, int, Optional[int]]]],
) -> Optional[Tuple[float, float, int]]:
    """(fraction of bases >=1x, fraction >=3x, reference length) of the primary reference (same
    selection rule as coarse_stats_from_intervals) from ALL of its reads -- the exact numbers the
    coverage class needs; meant to be stored on the taxon summary (see W12_relic_lca_patch.txt)."""
    best_ref, best_n = None, 0
    for ref, vals in intervals_by_ref.items():
        if any(s for _a, _b, s in vals) and len(vals) > best_n:
            best_ref, best_n = ref, len(vals)
    if best_ref is None:
        return None
    vals = intervals_by_ref[best_ref]
    slen = max(s for _a, _b, s in vals if s)
    cum = _sweep_cumulative([(a, b) for a, b, _s in vals], slen, (1, 3))
    return (cum[1], cum[3], int(slen))


def coarse_stats_from_intervals(
    intervals_by_ref: Dict[str, List[Tuple[int, int, Optional[int]]]],
    n_bins: int = DEFAULT_BINS,
) -> Tuple[bool, float, float, float, int]:
    """(available, bin_breadth, expected, max_gap, n_reads) for the primary
    (most reads, known slen) reference of a {ref: [(a, b, slen), ...]} map --
    the shape relic_lca's coverage accumulator uses."""
    best_ref, best_n = None, 0
    for ref, vals in intervals_by_ref.items():
        if any(s for _a, _b, s in vals) and len(vals) > best_n:
            best_ref, best_n = ref, len(vals)
    if best_ref is None:
        return False, 0.0, 0.0, 0.0, 0
    vals = intervals_by_ref[best_ref]
    slen = max(s for _a, _b, s in vals if s)
    prof = coarse_profile([(a, b) for a, b, _s in vals], slen, n_bins)
    if prof is None:
        return False, 0.0, 0.0, 0.0, 0
    return (True, prof["bin_breadth"], prof["expected_bin_breadth"], prof["max_gap"], prof["n_reads"])
