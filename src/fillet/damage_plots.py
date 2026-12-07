"""damage_plots — automatic per-taxon mapDamage-style authentication plots.

Generates, for the top N most-supported taxa in a run, a 5-panel row:
  1. 5' C->T deamination (red)
  2. 3' G->A deamination (blue, x-axis reversed so both curves rise toward
     the outer edges -- the classic "smile" shape)
  3. fragment-length distribution (green)
  4. reference coverage depth profile (teal) -- validates breadth of
     coverage and visually flags read-stacking on a single locus
  5. authentication spoke chart -- the same 7-spoke authenticity display
     used by the GUI's spider chart (gui/spider_widget.py: damage, coverage,
     posterior, reads, blank-control, robustness, identity), ringed by two
     scores, C (classification quality) and A (authenticity), plus a neutral
     ecological-context badge (display summaries, NOT the classifier's gate
     composite, which is in the tooltip/legend -- see authenticity_spokes.py).
     Every number comes from authenticity_spokes.spoke_panel(), the same
     function the GUI calls, so the PDF and the GUI always agree.

Panels 1-3 match the visual design of Murchie et al.'s
mapDamage_DamageFLD_Plots.R (Supplementary Code, A51 Bone Paper) but are
computed directly from a Fillet run's own alignment evidence rather than
external mapDamage result directories.

Unlike the GUI's on-demand damage/coverage/spider panels (Qt-based, load on
click), this module is standalone (matplotlib only, no Qt dependency) and
writes static PDF/PNG files as part of the normal pipeline run, so this
authentication view is available without opening the GUI at all.

Key functions:
  select_top_taxa()             -- top-N taxa by cumulative_hard_reads,
                                    restricted to authenticity_tier <= max_tier,
                                    plus any coverage class A/B assembly candidates
  taxon_damage_and_fld()         -- per-taxon (sample_id, taxid) C->T/G->A
                                    position rates + fragment-length histogram,
                                    computed from ReadAssignment.alignment_evidence_json
  taxon_coverage_profile()       -- per-taxon binned read-depth profile across
                                    its primary reference accession, from
                                    ReadAssignment.best_sstart/best_send/best_slen
  render_damage_fld_page()       -- one matplotlib Figure, one row per taxon
  generate_damage_plots()        -- top-level orchestrator: selects taxa,
                                    paginates, writes PDF (+ PNG per page)

Called by: cli.py (cmd_classify, gated by --no-damage-plots)
Calls:     relic_lca.py (ReadAssignment, TaxonSummary, compute_damage_pattern),
           authenticity_spokes.py (spoke_panel, SpokeContext, zone_for, SPOKE_DOCS)
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple
import dataclasses
import json

from .relic_lca import ReadAssignment, TaxonSummary, compute_damage_pattern
from .authenticity_spokes import (
    SPOKE_NAMES, SPOKE_DOCS, SPOKE_LEGEND_LINE, ZONE_LEGEND, RELIC_FULLNAME, SPOKE_IN_SHORT,
    SpokeContext, SpokePanel, make_context, spoke_panel, zone_for,
    WEDGE_MIN_FRAC, WEDGE_NA_GHOST_FRAC, NOT_SCORED_SUFFIX,
    SPOKE_DISPLAY_ORDER, SPOKE_GROUP, GROUP_GAP_DEG, spoke_angle_deg, a_sector_deg,
    BLANK_CALIBRATION_NOTE,
)
from .assembly_readiness import SPECIES_OR_BELOW_RANKS

COL_CT = "#C0392B"   # 5' C->T (red)
COL_GA = "#2980B9"   # 3' G->A (blue)
COL_FLD = "#5DC288"  # fragment length distribution (green)
COL_FLD_LINE = "#1B5E20"  # FLD smoothed trendline + mean/median markers (dark green)
COL_COV = "#17A2A2"  # reference coverage depth (teal)

# Authentication-spoke zone colors (5 shades, matches gui/spider_widget.py's palette)
COL_ZONE = {
    "green": "#2ECC71", "yellow_green": "#8BC34A", "yellow": "#F1C40F",
    "orange": "#E67E22", "red": "#E03838",
}

# Neutral "not applicable / unmeasurable" colour, matching the SAME NaN
# convention already shipped in gui/spider_widget.py (_C_NA = QColor(124,
# 138, 152) == #7C8A98) -- a NaN spoke value (authenticity_spokes.
# metrics_to_values's udg_treatment=="full" Damage sentinel, or its
# evidence_reads==0 Coverage sentinel) is neither "bad" (zone_for(nan)
# otherwise falls through to "red", since NaN comparisons are always False)
# nor "good"; it genuinely has no measurement to show. Deliberately not one
# of the 5 real zone colours in COL_ZONE, so it reads at a glance as "N/A",
# not as data.
COL_NA = "#7C8A98"


def _is_na(v: float) -> bool:
    return isinstance(v, float) and math.isnan(v)


def _zone_color(v: float) -> str:
    """NaN-aware zone colour for a spoke/RELIC-score value -- COL_NA for
    NaN, else the normal COL_ZONE[zone_for(v)] lookup."""
    if _is_na(v):
        return COL_NA
    return COL_ZONE[zone_for(v)]


def _darken(hex_color: str, factor: float = 0.55) -> str:
    """Scale an RGB hex colour's channels down toward black -- used for
    in-wedge value text, since the same bright hue as the wedge's own fill
    (COL_ZONE) is low-contrast against it."""
    r = int(hex_color[1:3], 16)
    g = int(hex_color[3:5], 16)
    b = int(hex_color[5:7], 16)
    return f"#{int(r * factor):02X}{int(g * factor):02X}{int(b * factor):02X}"

DEFAULT_TOP_N = 20
DEFAULT_MAX_TIER = 3       # only evidence tiers 1-3 (strongest evidence-line support; not an authenticity verdict)
DEFAULT_N_POS = 25         # positions from each terminus, matching the GUI's damage_panel.py
DEFAULT_ROWS_PER_PAGE = 4  # matches the R script's page layout
DEFAULT_FLD_MAX_BP = 90
DEFAULT_COV_BINS = 200     # bins across the primary reference for the coverage panel
# Fixed y-axis ceiling for the C->T/G->A damage panels so every taxon (and
# both termini within one taxon) plot on the SAME scale -- comparing curve
# height across taxa/pages is meaningless if each panel autoscales to its
# own max. 0.3 (30%) comfortably covers real aDNA terminal deamination rates;
# the true max is still reported in the panel title even when it's clipped.
DEFAULT_DAMAGE_YMAX = 0.3
# Below this many reads the per-position damage curve is too noisy for an
# interior "max" to mean anything: report the terminal (position 1) value
# instead and flag the panel.
LOW_N_DAMAGE = 500


def _damage_ylim(ct, ga, base: float = DEFAULT_DAMAGE_YMAX) -> float:
    """Shared y ceiling for the C->T/G->A panels: the fixed `base` unless the
    data exceed it, in which case extend (rounded up to the next 0.05) so
    high curves (e.g. 35% G->A) are not clipped."""
    peak = max([v for v in list(ct) + list(ga) if v == v] or [0.0])
    if peak <= base:
        return base
    return math.ceil(peak * 1.05 / 0.05) * 0.05


def _damage_peak(vals, n_reads: int) -> float:
    """Headline max damage: the curve maximum normally; for low-count taxa the
    terminal (position 1) value, so a noisy interior spike is never reported."""
    if not vals:
        return 0.0
    if n_reads < LOW_N_DAMAGE:
        return vals[0]
    return max(vals)


def _pooled_header_rate(summary, vals, which: str, window: int = 5):
    """(rate, from_curve) for the panel header: the taxon's stored POOLED terminal rate over the first
    (C->T, 5') / last (G->A, 3') ``window`` aligned positions (terminus_ct_5p / terminus_ga_3p;
    sum(count)/sum(denominator) over the clade), so the header agrees with the details pane and the
    Damage spoke popup. W23: the header used to show the curve maximum, which is position 1 under -T 1
    (~1.5x the pooled rate) and a position-4 value under -T 0 (position 1 is 0 there). When the summary
    stores no terminal rate the unweighted mean of the curve's first ``window`` positions is used
    (from_curve True -> shown with a '~')."""
    attr, nattr = (("terminus_ct_5p", "terminus_ct_n") if which == "ct"
                   else ("terminus_ga_3p", "terminus_ga_n"))
    r = float(getattr(summary, attr, 0) or 0)
    n = float(getattr(summary, nattr, 0) or 0)
    if r > 0 or n > 0:
        return r, False
    first = [v for v in list(vals or [])[:window] if v == v]
    return (sum(first) / len(first) if first else 0.0), True


def select_top_taxa(
    summaries: List[TaxonSummary],
    top_n: int = DEFAULT_TOP_N,
    max_tier: int = DEFAULT_MAX_TIER,
    taxonomy=None,
    ref_mode: str = "",
    assignments: Optional[Sequence[ReadAssignment]] = None,
    include_assembly_candidates: bool = True,
) -> List[TaxonSummary]:
    """Return the top-N taxa by cumulative_hard_reads (restricted to taxa whose
    authenticity_tier is between 1 and max_tier inclusive), plus -- when
    `taxonomy` is supplied -- any additional taxa with coverage class A/B genome-assembly
    readiness (assembly_readiness.py), even if they fall outside the top-N/
    max_tier cut. A taxon with enough coverage to be assembly-viable is worth a
    damage/FLD authentication plot regardless of read-count rank, so it isn't
    silently dropped just because reads are concentrated on a smaller number
    of well-supported taxa above it.

    Flagged taxa (tier 6 under scheme c6, tier 0 under c5/legacy) are still excluded from the top-N-by-reads
    pass, but NOT from the assembly-candidate top-up -- a high-coverage taxon
    flagged as a likely contaminant is exactly the case where a damage plot is
    most useful (little/no terminal deamination there corroborates the flag).
    Tier 0 is only ever excluded via the hard-coded `s.taxid != "0"` check
    below (the virtual unclassified bucket, not a real taxon).

    `summaries` carries one independent row per rank an LCA call ever landed
    on (species, genus, family, ...) -- both the top-N pass and the
    assembly-candidate top-up are restricted to species-or-below rows
    (assembly_readiness.SPECIES_OR_BELOW_RANKS), mirroring
    get_assembly_candidates(species_only=True)/assess_candidates_from_summaries
    (species_only=True), so a rank like "Eukaryota" never gets its own
    damage-plot page.
    """
    candidates = [
        s for s in summaries
        if s.taxid != "0"
        and 1 <= getattr(s, "authenticity_tier", 5) <= min(max_tier, 5)  # W24: tier 6 (c6 flagged) is never selected, like tier 0
        and (getattr(s, "rank", "") or "").lower() in SPECIES_OR_BELOW_RANKS
    ]
    candidates.sort(key=lambda s: s.cumulative_hard_reads, reverse=True)
    selected = candidates[:top_n]

    if taxonomy is not None and include_assembly_candidates:
        from .assembly_readiness import assess_candidates_from_summaries

        selected_taxids = {s.taxid for s in selected}
        assembly_cands = assess_candidates_from_summaries(
            summaries, taxonomy, ref_mode=ref_mode, assignments=assignments,
            species_only=True,
        )
        extra_taxids = {
            c.taxon_id for c in assembly_cands
            if c.tier in ("A", "B") and c.taxon_id not in selected_taxids
        }
        if extra_taxids:
            by_taxid = {s.taxid: s for s in summaries if s.taxid != "0"}
            extras = [by_taxid[t] for t in extra_taxids if t in by_taxid]
            extras.sort(key=lambda s: s.cumulative_hard_reads, reverse=True)
            selected = selected + extras

    return selected


def _best_hit_qseq_sseq(assignment: ReadAssignment) -> Tuple[str, str]:
    """Extract the best hit's (qseq, sseq) from a ReadAssignment's stored
    alignment_evidence_json, mirroring viewer_sqlite.py's ViewerDB.damage_pattern()
    (which does the same extraction from the persisted payload_json blob).

    Prefers qseq_ext/sseq_ext (RELIC-LCA holistic-fix, Cluster 3 soft-clip recovery)
    when present -- the recovered/extended alignment columns, un-censored at the
    terminal positions LAST's local alignment otherwise clips away. Older .fillet
    files (or any hit recovery didn't extend) simply lack the _ext keys and this
    falls back to the original aligned-only qseq/sseq unchanged."""
    try:
        hits = json.loads(assignment.alignment_evidence_json or "[]")
    except (json.JSONDecodeError, TypeError):
        return "", ""
    for hit in hits:
        qseq = hit.get("qseq_ext") or hit.get("qseq") or ""
        sseq = hit.get("sseq_ext") or hit.get("sseq") or ""
        if qseq and sseq:
            return qseq, sseq
    return "", ""


def taxon_damage_and_fld(
    assignments: Sequence[ReadAssignment],
    sample_id: str,
    taxid: str,
    n_pos: int = DEFAULT_N_POS,
) -> Dict[str, object]:
    """Compute per-position C->T/G->A rates and a fragment-length histogram for
    reads directly assigned to (sample_id, taxid)."""
    alignments: List[Tuple[str, str]] = []
    lengths: List[int] = []
    for a in assignments:
        if a.sample_id != sample_id or a.assigned_taxid != taxid:
            continue
        qseq, sseq = _best_hit_qseq_sseq(a)
        if qseq and sseq:
            alignments.append((qseq, sseq))
        if a.read_len:
            lengths.append(int(a.read_len))

    pattern = compute_damage_pattern(alignments, n_pos=n_pos)
    return {
        "ct_5p": pattern["ct_5p"],
        "ga_3p": pattern["ga_3p"],
        "n_reads_damage": pattern["n_reads"],
        "lengths": lengths,
    }


def taxon_coverage_profile(
    assignments: Sequence[ReadAssignment],
    sample_id: str,
    taxid: str,
    n_bins: int = DEFAULT_COV_BINS,
) -> Dict[str, object]:
    """Compute a binned read-depth profile across the taxon's primary (most-
    supported) reference accession, from ReadAssignment.best_sstart/
    best_send/best_slen -- the same per-read alignment coordinates the GUI's
    on-demand coverage track (gui/coverage_panel.py) bins per reference, used
    here to build a static depth profile for one accession instead of an
    interactive multi-reference QGraphicsScene.

    "Primary" reference = the accession with the most directly-assigned
    reads carrying usable coordinates, matching
    assembly_readiness._load_primary_accessions()'s definition of "primary".

    Returns {"accession": str, "slen": int, "depth": [int, ...] len n_bins,
    "n_reads": int, "breadth_pct": float}. accession is "" (empty depth,
    breadth_pct 0.0) when no read for this taxon has usable
    best_subject_id/best_sstart/best_send/best_slen coordinates.
    """
    from collections import Counter

    acc_counts: Counter = Counter()
    per_acc_intervals: Dict[str, List[Tuple[int, int]]] = {}
    per_acc_slen: Dict[str, int] = {}
    for a in assignments:
        if a.sample_id != sample_id or a.assigned_taxid != taxid:
            continue
        acc = a.best_subject_id
        if not acc or a.best_sstart is None or a.best_send is None or not a.best_slen:
            continue
        acc_counts[acc] += 1
        per_acc_intervals.setdefault(acc, []).append(
            (min(a.best_sstart, a.best_send), max(a.best_sstart, a.best_send))
        )
        per_acc_slen[acc] = a.best_slen

    if not acc_counts:
        return {"accession": "", "slen": 0, "depth": [], "n_reads": 0, "breadth_pct": 0.0}

    primary_acc = acc_counts.most_common(1)[0][0]
    slen = per_acc_slen[primary_acc]
    intervals = per_acc_intervals[primary_acc]

    # Single shared definition of the coarse profile (also feeds the Coverage
    # spoke's coarse_* summary fields) -- see coarse_coverage.coarse_profile.
    from .coarse_coverage import coarse_profile

    prof = coarse_profile(intervals, slen, n_bins)
    if prof is None:  # reference too short for a meaningful coarse profile
        bins = max(1, min(n_bins, slen))
        depth = [0] * bins
        for a_start, a_end in intervals:
            bi_a = max(0, min(bins - 1, int((a_start / slen) * bins)))
            bi_b = max(0, min(bins - 1, int((a_end / slen) * bins)))
            for bi in range(bi_a, bi_b + 1):
                depth[bi] += 1
        covered = sum(1 for d in depth if d > 0)
        return {
            "accession": primary_acc, "slen": slen, "depth": depth,
            "n_reads": len(intervals), "breadth_pct": 100.0 * covered / bins,
        }
    from .coarse_coverage import depth_profile

    return {
        "accession": primary_acc,
        "slen": slen,
        # Display-only depth-in-x profile (adaptive bins, Poisson band, cumulative >=1/3/10x);
        # the coarse keys below are unchanged and still define the Coverage spoke's bins.
        "plot": depth_profile(intervals, slen),
        "depth": prof["depth"],
        "n_reads": prof["n_reads"],
        "breadth_pct": 100.0 * prof["bin_breadth"],  # bin breadth (legacy key name)
        "bin_breadth_pct": 100.0 * prof["bin_breadth"],
        "base_breadth_pct": 100.0 * prof["base_breadth"],
        "mean_base_depth": prof["mean_base_depth"],
        "max_gap_pct": 100.0 * prof["max_gap"],
        "expected_bin_breadth_pct": 100.0 * prof["expected_bin_breadth"],
        "bin_bp": prof["bin_bp"],
    }


def _assembly_note_for_candidate(cand) -> str:
    """Optional suffix for the coverage header's assembly line.  The coverage class itself is no
    longer taken from here: it is computed from the plotted reference's exact coverage
    (coarse_coverage.assembly_tier: A = >=80% of the reference at >=3x) so the header, the
    tooltips and the exports cannot disagree.  Only a competitive-mapping flag (2+ congeneric
    A/B candidates with high conflict) is passed through; "" otherwise."""
    if cand.tier in ("A", "B") and cand.competitive_flag and cand.competitive_group:
        return "⚡ competitive"
    return ""


def _apply_bp_axis_formatter(ax, slen: int, threshold: int = 0) -> None:
    """Human-readable base-pair ticks on the coverage x-axis (shared with the GUI via
    bp_format): plain numbers below 1 kb, K (5K, 12.5K, 250K) below 1 Mb, M (0.5M, 1M, 3.5M)
    from 1 Mb; round tick positions, one unit per axis, no scientific notation.
    threshold is kept for backward compatibility and ignored."""
    import matplotlib.ticker as mticker
    from .bp_format import bp_axis_ticks

    ticks, labels = bp_axis_ticks(float(slen))
    ax.xaxis.set_major_locator(mticker.FixedLocator(ticks))
    ax.xaxis.set_major_formatter(mticker.FixedFormatter(labels))


def _fit_title_lines(ax, lines: List[str], fs_max: float = 7.0, fs_min: float = 5.2) -> Tuple[str, float]:
    """Fit a multi-line left-aligned axes title inside the axes width: shrink the font (down to
    fs_min), then truncate any still-too-wide line with an ellipsis. Returns (title, fontsize)."""
    fig = ax.figure
    rend = fig.canvas.get_renderer()
    ax.apply_aspect()
    avail = ax.get_window_extent(rend).width - 2.0

    def w(txt: str, fs: float) -> float:
        t = ax.text(0, 0, txt, fontsize=fs, transform=ax.transAxes)
        px = t.get_window_extent(rend).width
        t.remove()
        return px

    # The font shrinks only to fit the first two (information) lines; longer note lines are truncated.
    widest = max((w(x, fs_max) for x in lines[:2] if x), default=0.0)
    fs = fs_max if widest <= avail or widest <= 0 else max(fs_min, fs_max * 0.95 * avail / widest)
    out = []
    for x in lines:
        while x and w(x, fs) > avail and len(x) > 4:
            x = x[:-2].rstrip() + "…" if not x.endswith("…") else x[:-2] + "…"
        out.append(x)
    return "\n".join(out), fs


from .coarse_coverage import CUM_THRESHOLDS, assembly_tier_text, fmt_depth_x, fmt_pct  # noqa: E402  (shared with the GUI)

# Coverage header: a FIXED 5-line block, identical structure and font size on every row.  Long text
# is shortened by a fixed character rule (never by shrinking the font).
HEADER_FS = 6.5
HEADER_N_LINES = 5
HEADER_MAX_CHARS = 40


def _fixed_trunc(text: str, n: int = HEADER_MAX_CHARS) -> str:
    return text if len(text) <= n else text[: n - 1].rstrip() + "…"


def coverage_header_lines(cov: Dict[str, object], competitive: bool = False) -> List[str]:
    """Exactly HEADER_N_LINES lines for the depth panel (shared in text form with the GUI rows):
    1 accession | taxid; 2 mean depth; 3 bases >=1x / >=3x; 4 bins + longest gap (always shown);
    5 coverage class (never defaults to A)."""
    from .bp_format import format_bin_width

    p = cov["plot"]
    acc = str(cov.get("accession", "") or "")
    if acc:
        ref, _, tid = acc.partition("|")
        tid = tid.replace("taxid:", "").strip()
        head = "Coverage — "
        tail = f" | taxid {tid}" if tid else ""
        room = HEADER_MAX_CHARS - len(head) - len(tail)
        if len(ref) > room:
            ref = ref[: max(1, room - 1)] + "…"
        l1 = head + ref + tail
    else:
        l1 = "Reference Coverage"
    l2 = f"mean depth {fmt_depth_x(p['mean_depth'])}×"
    l3 = f"bases ≥1× {fmt_pct(p['cum'][1])} · ≥3× {fmt_pct(p['cum'][3])}"
    gap = cov.get("max_gap_pct")
    gap_txt = f"longest gap {gap:.0f}%" if gap is not None else "longest gap n/a"
    bin_b = cov.get("bin_breadth_pct", cov.get("breadth_pct"))
    n_coarse = len(cov.get("depth") or [])
    if bin_b is not None and n_coarse:
        w = cov.get("bin_bp") or (float(cov.get("slen") or 0) / n_coarse)
        l4 = f"bins {bin_b:.0f}% ({n_coarse} × {format_bin_width(w)}) · {gap_txt}"
        if len(l4) > HEADER_MAX_CHARS:
            l4 = f"bins {bin_b:.0f}% · {gap_txt}"
    else:
        l4 = gap_txt
    l5 = assembly_tier_text(p["cum"][1], p["cum"][3])
    if competitive:
        l5 += " · ⚡ competitive"
    return [_fixed_trunc(x) for x in (l1, l2, l3, l4, l5)]


def _render_coverage_depth(ax, cov: Dict[str, object], assembly_note: str = "") -> None:
    """Reference coverage as DEPTH (x) per bin: sum of aligned read bases overlapping a bin /
    bin width, with the uniform-random (Poisson) expectation band for the same mean depth, a
    1x reference line, empty bins shaded and a >=1x/3x/10x cumulative inset.  Bin width is
    adaptive (coarse_coverage.plot_bin_count)."""
    from matplotlib.patches import Rectangle
    from .bp_format import format_bin_width

    p = cov["plot"]
    slen = int(cov.get("slen") or 0)
    dx = p["depth_x"]
    nb = len(dx)
    w = p["bin_bp"]
    pos = [(i + 0.5) * w for i in range(nb)]
    mean_d, lo, hi = p["mean_depth"], p["band_lo"], p["band_hi"]
    # Empty bins (the dropouts the Coverage spoke penalises) shaded as contiguous runs.
    i = 0
    while i < nb:
        if dx[i] <= 1e-12:
            j = i
            while j + 1 < nb and dx[j + 1] <= 1e-12:
                j += 1
            ax.axvspan(i * w, (j + 1) * w, color="#D9534F", alpha=0.13, linewidth=0)
            i = j + 1
        else:
            i += 1
    ax.axhspan(lo, hi, color="#9AA5B1", alpha=0.28, linewidth=0, zorder=1)
    ax.fill_between(pos, dx, color=COL_COV, alpha=0.35, step="mid", zorder=2)
    ax.plot(pos, dx, color=COL_COV, linewidth=0.8, drawstyle="steps-mid", zorder=3)
    ax.axhline(mean_d, color="#666666", linewidth=0.7, linestyle="--", zorder=2)
    ax.axhline(1.0, color="#222222", linewidth=0.6, linestyle=":", zorder=2)

    # Inset corner: the one (right/left) whose data region is lower; headroom keeps data
    # below the inset box.
    BOX_Y0, BOX_H, DATA_CAP = 0.58, 0.40, 0.55
    top_data = max(max(dx), hi, 1.0)
    k = max(1, int(round(nb * 0.36)))
    reg_r = max(dx[-k:] + [hi, 1.0])
    reg_l = max(dx[:k] + [hi, 1.0])
    side_right = reg_r <= reg_l
    reg = reg_r if side_right else reg_l
    ytop = max(top_data * 1.12, 1.15, reg / DATA_CAP)
    ax.set_ylim(0, ytop)
    ax.set_xlim(0, slen)
    x0 = 0.64 if side_right else 0.012
    bw = 0.35
    tr = ax.transAxes
    ax.add_patch(Rectangle((x0, BOX_Y0), bw, BOX_H, transform=tr, facecolor="white",
                           edgecolor="#C5CCD3", linewidth=0.5, alpha=0.9, zorder=6))
    rowh = BOX_H / 5.0
    ax.text(x0 + 0.012, BOX_Y0 + BOX_H - rowh * 0.5, "bases covered at depth", transform=tr,
            fontsize=4.6, va="center", ha="left", color="#333333", zorder=7)
    for r, t in enumerate(CUM_THRESHOLDS):
        frac = float(p["cum"][t])
        yc = BOX_Y0 + BOX_H - rowh * (1.5 + r)
        ax.text(x0 + 0.012, yc, f"≥{t}×", transform=tr, fontsize=5, va="center", ha="left",
                color="#333333", zorder=7)
        bx0, bmax = x0 + 0.10, bw - 0.10 - 0.105
        ax.add_patch(Rectangle((bx0, yc - rowh * 0.28), bmax, rowh * 0.56, transform=tr,
                               facecolor="#E4E8EC", linewidth=0, zorder=6.5))
        ax.add_patch(Rectangle((bx0, yc - rowh * 0.28), bmax * frac, rowh * 0.56, transform=tr,
                               facecolor=COL_COV, linewidth=0, zorder=6.8))
        if t == 3:  # the coverage class A criterion: 80% of the reference at >=3x
            ax.plot([bx0 + 0.8 * bmax] * 2, [yc - rowh * 0.4, yc + rowh * 0.4], transform=tr,
                    color="#B03A36", linewidth=0.7, zorder=7.2)
        ax.text(x0 + bw - 0.008, yc, fmt_pct(frac), transform=tr, fontsize=5, va="center",
                ha="right", color="#333333", zorder=7)
    yl = BOX_Y0 + rowh * 0.5
    ax.add_patch(Rectangle((x0 + 0.012, yl - rowh * 0.28), 0.045, rowh * 0.56, transform=tr,
                           facecolor="#9AA5B1", alpha=0.5, linewidth=0, zorder=6.8))
    ax.text(x0 + 0.065, yl, "random ±2 sd", transform=tr, fontsize=4.6, va="center",
            ha="left", color="#333333", zorder=7)

    lines = coverage_header_lines(cov, competitive="competitive" in (assembly_note or ""))
    ax.set_title("\n".join(lines), fontsize=HEADER_FS, loc="left", linespacing=1.15)
    ax.set_xlabel("Position along reference (bp)", fontsize=7)
    ylab = "Depth (×)"
    n_coarse = len(cov.get("depth") or [])
    if n_coarse != nb:
        ylab += f" · {format_bin_width(w)} bins"
    ax.set_ylabel(ylab, fontsize=7, labelpad=2)
    ax.tick_params(labelsize=6, pad=2)
    _apply_bp_axis_formatter(ax, slen)


def _render_coverage_panel(ax, cov: Dict[str, object], assembly_note: str = "") -> None:
    """Panel 4: reference coverage depth profile -- validates breadth of
    coverage across the primary reference and visually flags stacking
    (a single tall spike vs. reads spread broadly).

    assembly_note: optional extra title line (assembly_readiness.py's coverage class/
    competitive-mapping verdict for this taxon's primary accession -- see
    generate_damage_plots()), shown only when the taxon is an assembly
    candidate.
    """
    if cov.get("plot"):
        _render_coverage_depth(ax, cov, assembly_note)
        return
    depth = cov.get("depth") or []
    if not depth:
        ax.text(0.5, 0.5, "No coordinate data available", ha="center", va="center",
                fontsize=7, color="grey", transform=ax.transAxes)
        ax.set_title("Reference Coverage", fontsize=8, loc="left")
        ax.set_xlabel("Position along reference", fontsize=7)
        ax.set_ylabel("Read depth", fontsize=7, labelpad=2)
        ax.tick_params(labelsize=6, pad=2)
        return

    # Real bp coordinates, not bin index -- a 200-bin x-axis reading "1-200"
    # falsely implies a ~200bp reference regardless of the real accession
    # length (which can be 16 kb, 4.6 Mb, etc.). Each bin's x position is its
    # bp midpoint, so the depth profile is directly readable against the
    # real genome coordinates.
    slen = int(cov.get("slen") or 0) or len(depth)
    bin_width_bp = slen / len(depth)
    positions = [(i + 0.5) * bin_width_bp for i in range(len(depth))]
    # Units, stated honestly: the y-axis is READS PER BIN (a bin = slen/n_bins bp,
    # a read counts in every bin it overlaps), NOT per-base depth. The true mean
    # per-base depth (aligned bases / reference length) and the base-level
    # breadth are separate, explicitly labelled numbers in the title.
    mean_per_bin = sum(depth) / len(depth)
    peak_depth = max(depth)
    n_bins_drawn = len(depth)
    # Empty bins (the coverage gaps the Coverage spoke penalises) are shaded
    # so a dropout is visible at a glance, merged into contiguous runs.
    i = 0
    while i < n_bins_drawn:
        if depth[i] == 0:
            j = i
            while j + 1 < n_bins_drawn and depth[j + 1] == 0:
                j += 1
            ax.axvspan(i * bin_width_bp, (j + 1) * bin_width_bp, color="#D9534F", alpha=0.13, linewidth=0)
            i = j + 1
        else:
            i += 1
    ax.fill_between(positions, depth, color=COL_COV, alpha=0.35, step="mid")
    ax.plot(positions, depth, color=COL_COV, linewidth=0.8, drawstyle="steps-mid")
    if mean_per_bin > 0:
        # Mean reads/bin = the flat level a perfectly even (uniform) spread would show.
        ax.axhline(mean_per_bin, color="#888888", linewidth=0.8, linestyle="--")
    acc = cov.get("accession", "")
    # Reference length used to sit in a "(N bp)" parenthetical here, but it's
    # now directly readable from the x-axis itself (see
    # _apply_bp_axis_formatter/set_xlim above) -- dropped to shorten the
    # title line, which was overflowing past the panel's own right edge for
    # long accessions.
    bin_b = cov.get("bin_breadth_pct", cov.get("breadth_pct", 0.0))
    base_b = cov.get("base_breadth_pct")
    mbd = cov.get("mean_base_depth")
    bin_kb = (slen / n_bins_drawn) / 1000.0
    # Compact title (fits the axes width for any accession/name length): accession line,
    # one stats line, optional assembly note.
    stats = f"bins {bin_b:.0f}% ({n_bins_drawn})"
    if base_b is not None:
        stats += f" · bases {base_b:.1f}%"
    stats += f" · {mbd:.2f}×" if mbd is not None else f" · mean {mean_per_bin:.1f}/bin"
    stats += f" · peak {peak_depth}/bin"
    lines = [f"Coverage — {acc}" if acc else "Reference Coverage", stats]
    gap_pct = cov.get("max_gap_pct")
    if gap_pct is not None and gap_pct >= 10.0:
        ax.text(0.99, 0.97, f"longest gap {gap_pct:.0f}%", transform=ax.transAxes, ha="right",
                va="top", fontsize=6, color="#B03A36")
    if assembly_note:
        # The recommended reference is already the accession named on the first
        # title line; repeating it made this line overflow, so drop the duplicate.
        if acc and f"recommended reference: {acc}" in assembly_note:
            assembly_note = assembly_note.replace(f" — recommended reference: {acc}", "")
        lines += [x for x in assembly_note.split("\n") if x]
    title, tfs = _fit_title_lines(ax, lines)
    ax.set_title(title, fontsize=tfs, loc="left")
    ax.set_xlabel("Position along reference (bp)", fontsize=7)
    from .bp_format import format_bin_width
    ax.set_ylabel(f"Reads per bin ({format_bin_width(bin_kb * 1000.0)})", fontsize=7, labelpad=2)
    ax.set_xlim(0, slen)
    ax.set_ylim(bottom=0)
    ax.tick_params(labelsize=6, pad=2)
    _apply_bp_axis_formatter(ax, slen)


LEGEND_WRAP_SPOKES = 150   # characters per line on legend page 1 (SPOKE_DOCS verbatim, wrapped)
LEGEND_WRAP_CA = 118       # ... and on the C/A legend page (the ring diagram sits at the top right)
COL_ECO = "#3B5A78"        # eco badge outline/text (neutral blue-grey; never a zone colour)
COL_ECO_AMBER = "#C8A010"  # only for 'implausible'
COL_GREY_TXT = "#7C8A98"
COL_TICK = "#8A97A6"


def _arc(ax, a0_deg: float, a1_deg: float, r: float, color: str, lw: float, dashed: bool = False,
         z: float = 8, outline: bool = True) -> None:
    """Draw an arc of the split ring (angles in degrees clockwise from north) with a
    white under-stroke so neighbouring arcs of similar hue stay distinct."""
    n = 80
    th = [math.radians(a0_deg + (a1_deg - a0_deg) * k / n) for k in range(n + 1)]
    if outline and not dashed:
        ax.plot(th, [r] * len(th), color="white", lw=lw + 1.6, solid_capstyle="butt", zorder=z - 0.5,
                clip_on=False)
    ax.plot(th, [r] * len(th), color=color, lw=lw, solid_capstyle="butt", zorder=z,
            linestyle=(0, (3, 2)) if dashed else "-", clip_on=False)


def _fit_fs(width_at_ref: float, ref_fs: float, budget: float, fs_max: float, fs_min: float) -> float:
    """Largest font size in [fs_min, fs_max] whose (linearly scaled) width fits ``budget``;
    fs_min when none does."""
    if width_at_ref <= 0:
        return fs_max
    fs = min(fs_max, budget / width_at_ref * ref_fs)
    return max(fs_min, fs)


def _draw_ca_header(ax, panel: SpokePanel, avoid_px: Optional[float] = None) -> List[object]:
    """Header over the polar chart: line 1 'RELIC  C 0.98  A 0.91 [basis]' (bold numbers with a
    zone-coloured underline tied to the arcs), line 2 the neutral eco badge (the slot the grey
    gate line used to occupy; the gate composite now lives in the tooltip/legend/exports), line 3
    small grey notes. Every line is measured and fitted to the panel's slot (shrunk, then
    truncated with an ellipsis), so a long name/badge/note can never overflow or collide.
    Returns the text artists (for the overlap test)."""
    from matplotlib.lines import Line2D

    fig = ax.figure
    ax.apply_aspect()
    rend = fig.canvas.get_renderer()
    dpi = fig.dpi
    inv = ax.transAxes.inverted()
    try:
        cell = ax.get_subplotspec().get_position(fig)
        slot_l, slot_r = fig.transFigure.transform((cell.x0, 0))[0], fig.transFigure.transform((cell.x1, 0))[0]
    except Exception:
        bb = ax.get_window_extent(rend)
        slot_l, slot_r = bb.x0 - 0.35 * bb.width, bb.x1 + 0.35 * bb.width
    slot_r = min(slot_r, fig.bbox.width - 2.0)
    slot_l = max(slot_l, 2.0)
    if avoid_px is not None:
        slot_l = max(slot_l, avoid_px)
    budget = max(40.0, slot_r - slot_l - 4.0)
    cx = ax.transAxes.transform((0.5, 0.5))[0]
    texts: List[object] = []

    def mk(txt, fs, **kw):
        t = ax.text(0, 0, txt, transform=ax.transAxes, fontsize=fs, clip_on=False, **kw)
        texts.append(t)
        return t

    def width(t) -> float:
        return t.get_window_extent(rend).width

    def place_x(x_px: float, y_ax: float, t, ha="left") -> None:
        xa, _ = inv.transform((x_px, 0))
        t.set_position((xa, y_ax))
        t.set_ha(ha)

    # ---- line 1: RELIC C x A y [basis]
    c_txt, a_txt = panel.c_text, panel.a_text
    basis_short = {"damage only": "damage only", "blank only": "blank only",
                   "none": "no A evidence"}.get(panel.ca.basis, "")
    REF = 8.0
    t_lab, t_c, t_a = (mk("RELIC", REF, fontweight="bold", color="#111111", va="baseline"),
                       mk(c_txt, REF, fontweight="bold", color="#111111", va="baseline"),
                       mk(a_txt, REF, fontweight="bold", color="#111111", va="baseline"))
    t_b = mk(basis_short, REF * 0.72, color=COL_GREY_TXT, va="baseline") if basis_short else None
    gap = lambda fs: 0.9 * fs * dpi / 72.0
    w_main = width(t_lab) + width(t_c) + width(t_a)
    w_b = width(t_b) if t_b is not None else 0.0
    # Try with the basis text on line 1, else drop it to line 2.
    basis_on_line1 = t_b is not None
    fs1 = _fit_fs(w_main + (w_b if basis_on_line1 else 0.0) + 3 * gap(REF), REF, budget, REF, 6.0)
    if basis_on_line1 and fs1 < 7.0:
        basis_on_line1 = False
    fs1 = _fit_fs(w_main + (w_b if basis_on_line1 else 0.0) + (3 if basis_on_line1 else 2) * gap(REF),
                  REF, budget, REF, 5.0)
    k = fs1 / REF
    for t in (t_lab, t_c, t_a):
        t.set_fontsize(fs1)
    total = (width(t_lab) + width(t_c) + width(t_a) + 2 * gap(fs1)
             + ((width(t_b) * k + gap(fs1)) if basis_on_line1 else 0.0))
    if t_b is not None:
        t_b.set_fontsize(REF * 0.72 * k)
        total = (width(t_lab) + width(t_c) + width(t_a) + 2 * gap(fs1)
                 + ((width(t_b) + gap(fs1)) if basis_on_line1 else 0.0))
    x = min(max(cx - total / 2.0, slot_l + 2.0), slot_r - total - 2.0)
    Y1 = 1.30
    pos = {}
    for key, t in (("lab", t_lab), ("c", t_c), ("a", t_a)):
        pos[key] = (x, x + width(t))
        place_x(x, Y1, t)
        x += width(t) + gap(fs1)
    if t_b is not None:
        if basis_on_line1:
            place_x(x, Y1, t_b)
        else:
            t_b.set_visible(False)
    # underlines tied to the numbers (zone colour; dashed grey when N/A)
    for key, score in (("c", panel.ca.C), ("a", panel.ca.A)):
        x0, x1 = pos[key]
        xa0, ya = inv.transform((x0, 0))[0], Y1 - 0.030
        xa1 = inv.transform((x1, 0))[0]
        na = _is_na(score)
        dashed = na or (key == "c" and bool(panel.ca.c_partial))
        ax.add_line(Line2D([xa0, xa1], [ya, ya], transform=ax.transAxes, color=COL_NA if na else _zone_color(score),
                           lw=1.0 if na else 2.4, linestyle=(0, (3, 2)) if dashed else "-",
                           solid_capstyle="butt", clip_on=False))

    # ---- line 2: neutral eco badge (+ basis text when it did not fit on line 1)
    amber = panel.eco_state == "implausible"
    ecol = COL_ECO_AMBER if amber else COL_ECO
    eco = panel.eco_text
    pad_px = 0.30 * 5.5 * dpi / 72.0 * 2
    e_ref = 5.5
    t_e = mk(eco, e_ref, color=ecol, va="center",
             bbox=dict(boxstyle="round,pad=0.25", fc="none", ec=ecol, lw=0.7,
                       ls=":" if panel.eco_state in ("not_provided", "no_record", "not_found") else "-"))
    pre = ""
    t_b2 = None
    if t_b is not None and not basis_on_line1:
        t_b2 = mk(basis_short, e_ref, color=COL_GREY_TXT, va="center")
    wb2 = (width(t_b2) + gap(e_ref)) if t_b2 is not None else 0.0
    fs2 = _fit_fs(width(t_e) + pad_px + wb2, e_ref, budget, e_ref, 4.5)
    t_e.set_fontsize(fs2)
    if t_b2 is not None:
        t_b2.set_fontsize(fs2)
    truncated = False
    while width(t_e) + 0.30 * fs2 * dpi / 72.0 * 2 + (width(t_b2) + gap(fs2) if t_b2 is not None else 0) > budget \
            and len(eco) > 6:
        eco = eco[:-2].rstrip() + "…" if not eco.endswith("…") else eco[:-2] + "…"
        t_e.set_text(eco)
        truncated = True
    w2 = width(t_e) + 0.30 * fs2 * dpi / 72.0 * 2 + (width(t_b2) + gap(fs2) if t_b2 is not None else 0)
    x2 = min(max(cx - w2 / 2.0, slot_l + 2.0), slot_r - w2 - 2.0)
    Y2 = 1.222
    if t_b2 is not None:
        place_x(x2, Y2, t_b2)
        x2 += width(t_b2) + gap(fs2)
    place_x(x2 + 0.30 * fs2 * dpi / 72.0, Y2, t_e)
    panel._eco_truncated = truncated  # type: ignore[attr-defined]

    # ---- line 3: A-component notes (below library damage, blank-enriched, ...)
    note = " · ".join(panel.ca.notes)
    if note:
        t_n = mk(note, 5.0, color=COL_GREY_TXT, va="center")
        fs3 = _fit_fs(width(t_n), 5.0, budget, 5.0, 4.2)
        t_n.set_fontsize(fs3)
        while width(t_n) > budget and len(note) > 6:
            note = note[:-2].rstrip() + "…" if not note.endswith("…") else note[:-2] + "…"
            t_n.set_text(note)
        xn = min(max(cx - width(t_n) / 2.0, slot_l + 2.0), slot_r - width(t_n) - 2.0)
        place_x(xn, 1.168, t_n)
    return texts


def _render_spoke_panel(ax, panel: SpokePanel, avoid_px: Optional[float] = None) -> None:
    """Panel 5: authentication spoke chart, drawn from a ``SpokePanel``
    (authenticity_spokes.spoke_panel), the SAME object the GUI's SpiderGraphWidget uses, so
    the 7 values, N/A states, C and A, basis and eco badge are identical in both. Nothing is
    computed here.

    RELIC C/A layout (v4): wedges in SPOKE_DISPLAY_ORDER (Damage and Blank ctrl adjacent at the
    top); the split ring has an A arc over their sector only and a C arc over the other five
    spokes (grey boundary ticks, 6 degree gaps); each header number has a zone-coloured
    underline. Wedge styling is the v3 style: value labels in bold with a white halo,
    spoke names rotated along the ring (A group bold), web rings, dashed ghost wedge for N/A,
    grey hatched true-length wedge for measured-but-not-judged Damage, library tick."""
    import numpy as _np
    from fillet.figure_export import add_text_halo

    by_name = dict(zip(panel.names, zip(panel.values, panel.labels)))
    n = len(SPOKE_DISPLAY_ORDER)
    step = 2 * math.pi / n
    th_of = {nm: math.radians(spoke_angle_deg(nm)) for nm in SPOKE_DISPLAY_ORDER}
    all_texts: List[object] = []

    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.spines["polar"].set_visible(False)
    ax.set_ylim(0, 1)
    ax.set_xticks([])
    ax.set_yticks([])

    # Web rings under the wedges (visible on empty spokes) ...
    ring_theta = _np.linspace(0, 2 * math.pi, 100)
    for r in (0.2, 0.4, 0.6, 0.8, 1.0):
        ax.plot(ring_theta, [r] * len(ring_theta), color="#B9C0C9", linewidth=0.7, zorder=1)

    muted = bool(panel.damage_muted)
    dstate = panel.ca.damage_state
    for nm in SPOKE_DISPLAY_ORDER:
        v, lbl = by_name[nm]
        th = th_of[nm]
        if _is_na(v):
            ax.bar([th], [WEDGE_NA_GHOST_FRAC * 0.98], width=step, bottom=0.0,
                   facecolor=(0.486, 0.541, 0.596, 0.10), edgecolor="#5F6B78", linestyle=(0, (3, 2)),
                   linewidth=1.1, align="center", zorder=3)
            continue
        h = max(WEDGE_MIN_FRAC, v)
        if nm == "Damage" and muted:
            ax.bar([th], [h], width=step, bottom=0.0, facecolor="#9AA2AB", edgecolor="#5F6870",
                   linewidth=1.2, hatch="////", align="center", zorder=3, alpha=0.85)
            ax.bar([th], [1.0], width=step, bottom=0.0, facecolor="none", edgecolor="#8A939C",
                   linewidth=0.7, linestyle=":", align="center", zorder=3)
        else:
            ax.bar([th], [h], width=step, bottom=0.0, facecolor=_zone_color(v), edgecolor="white",
                   linewidth=1.0, align="center", zorder=3, alpha=0.85)

    # Library damage tick across the Damage wedge.
    if panel.lib_tick is not None and not _is_na(panel.lib_tick):
        tick_r = max(WEDGE_MIN_FRAC, min(1.0, panel.lib_tick))
        half = step * 0.40
        tt = _np.linspace(th_of["Damage"] - half, th_of["Damage"] + half, 20)
        ax.plot(tt, [tick_r] * len(tt), color="#1a1a1a", linewidth=1.8, zorder=7, solid_capstyle="butt")

    # Web rings OVER the wedges, clearly visible (owner request, v5): a thin white under-stroke
    # plus a dark-grey semi-opaque 0.8 px line, so the spider-web reads on green/yellow/red fills
    # and on empty spokes alike.
    for r in (0.2, 0.4, 0.6, 0.8, 1.0):
        ax.plot(ring_theta, [r] * len(ring_theta), color="white", linewidth=1.9, alpha=0.55, zorder=4)
        ax.plot(ring_theta, [r] * len(ring_theta), color="#3C434B", linewidth=0.8, alpha=0.62, zorder=4.1)

    # Split ring: A arc over Damage+Blank ctrl, C arc over the other five.
    gap = GROUP_GAP_DEG["pdf"]
    a0, a1 = a_sector_deg()
    RING_R = 1.07
    if _is_na(panel.ca.A):
        _arc(ax, a0 + gap / 2, a1 - gap / 2, RING_R, COL_NA, 3.2 * 0.6, dashed=True)
    else:
        _arc(ax, a0 + gap / 2, a1 - gap / 2, RING_R, _zone_color(panel.ca.A), 3.2)
    if _is_na(panel.ca.C):
        _arc(ax, a1 + gap / 2, 360 + a0 - gap / 2, RING_R, COL_NA, 3.2 * 0.6, dashed=True)
    else:
        _arc(ax, a1 + gap / 2, 360 + a0 - gap / 2, RING_R, _zone_color(panel.ca.C), 3.2,
             dashed=bool(panel.ca.c_partial))     # Coverage N/A: C is partial -> dashed, never a solid green
    for b in (a0, a1):
        ax.plot([math.radians(b)] * 2, [0.94, 1.15], color=COL_TICK, lw=1.0, zorder=9, clip_on=False)

    # Spoke names: rotated tangent to the ring, flipped upright; A group bold.
    LABEL_R = 1.20
    for nm in SPOKE_DISPLAY_ORDER:
        ang = th_of[nm]
        disp_deg = math.degrees(math.pi / 2 - ang)
        rot = (disp_deg - 90) % 360
        if rot > 180:
            rot -= 360
        if rot > 90 or rot < -90:
            rot = ((rot + 180 + 180) % 360) - 180
        t = ax.text(ang, LABEL_R, nm, ha="center", va="center", fontsize=6.2,
                    fontweight="normal", color="#222222",
                    rotation=rot, rotation_mode="anchor", clip_on=False)
        all_texts.append(t)

    # Value labels INSIDE each wedge: larger, bold, white halo (always legible).
    VALUE_R = 0.62
    for nm in SPOKE_DISPLAY_ORDER:
        v, lbl = by_name[nm]
        if _is_na(v):
            t = ax.text(th_of[nm], 0.55, "N/A", ha="center", va="center", fontsize=6.5, fontweight="bold",
                        color="#5F6B78", clip_on=False, zorder=6)
            add_text_halo(t, 2.0)
            all_texts.append(t)
            continue
        col = _darken(_zone_color(v))
        two_line = False
        if nm == "Damage" and muted:
            col = "#4F5861"
            if "(not judged)" in lbl or "(not scored)" in lbl:
                lbl = lbl.replace(NOT_SCORED_SUFFIX, "\n(not judged)")
            elif "(inconclusive)" in lbl:
                lbl = lbl.replace(" (inconclusive)", "\n(inconclusive)")
            two_line = True
        elif nm == "Damage" and dstate == "below_library":
            col = "#8A5A00"
            lbl = lbl + "\nbelow library"
            two_line = True
        t = ax.text(th_of[nm], VALUE_R, lbl, ha="center", va="center", fontsize=6.4 if two_line else 7.2,
                    fontweight="bold", color=col, clip_on=False, zorder=6, linespacing=1.05)
        add_text_halo(t, 2.2)
        all_texts.append(t)

    # Header (C/A numbers + underlines, eco badge, notes).
    all_texts += _draw_ca_header(ax, panel, avoid_px=avoid_px)

    # No per-panel footnotes in the PDF (v6): N/A reasons, 'not judged' states, the '~ approximate'
    # note and the full eco text are in the GUI tooltip (spoke_tooltip_text) and the legend pages.
    ax._relic_text_artists = all_texts  # type: ignore[attr-defined]
    ax.tick_params(labelsize=6)


def render_spoke_legend_page(page_title: str = "RELIC spider chart -- how to read it") -> "Any":
    """Legend page 1: SPOKE_DOCS VERBATIM for the seven spokes (the same strings the GUI
    tooltip shows), appended to the damage-plot PDF."""
    import textwrap

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(11, 8.5))
    fig.suptitle(page_title, fontsize=12, fontweight="bold", x=0.04, ha="left", y=0.97)
    y = 0.92
    fig.text(0.04, y, f"RELIC-LCA: {RELIC_FULLNAME}", fontsize=8, color="#555555")
    y -= 0.04
    for name in list(SPOKE_NAMES):
        fig.text(0.04, y, name, fontsize=9, fontweight="bold")
        y -= 0.022
        # W15: the same plain-language 'In short' line the GUI popups show (SPOKE_IN_SHORT), then the full text
        for line in textwrap.wrap("In short: " + SPOKE_IN_SHORT[name], LEGEND_WRAP_SPOKES):
            fig.text(0.06, y, line, fontsize=7.5, fontstyle="italic", color="#1F3A5A")
            y -= 0.020
        for line in textwrap.wrap(SPOKE_DOCS[name], LEGEND_WRAP_SPOKES):
            fig.text(0.06, y, line, fontsize=7.5)
            y -= 0.020
        y -= 0.012
    fig.text(0.04, y, ZONE_LEGEND, fontsize=7.5, color="#555555")
    return fig


def render_ca_legend_page(page_title: str = "RELIC C and A -- how to read the two scores") -> "Any":
    """Legend page 2: the 'C and A' block: C / A / Ecological context docs (SPOKE_DOCS verbatim),
    a tiny ring diagram with the two sectors labelled, the swatch legend, the eco badge table,
    the gate-composite explanation (kept off the chart face) and the blank-evidence calibration."""
    import textwrap

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(11, 8.5))
    fig.suptitle(page_title, fontsize=12, fontweight="bold", x=0.04, ha="left", y=0.97)
    # ring diagram
    axd = fig.add_axes([0.80, 0.70, 0.17, 0.22], projection="polar")
    axd.set_theta_zero_location("N")
    axd.set_theta_direction(-1)
    axd.set_ylim(0, 1)
    axd.set_xticks([])
    axd.set_yticks([])
    axd.spines["polar"].set_visible(False)
    a0, a1 = a_sector_deg()
    gap = GROUP_GAP_DEG["pdf"]
    # neutral colours (a diagram, not a score): dark blue-grey for A, mid grey for C
    _arc(axd, a0 + gap / 2, a1 - gap / 2, 0.95, "#3B5A78", 4.0)
    _arc(axd, a1 + gap / 2, 360 + a0 - gap / 2, 0.95, "#9AA2AB", 4.0)
    for nm in SPOKE_DISPLAY_ORDER:
        th = math.radians(spoke_angle_deg(nm))
        axd.plot([th, th], [0, 0.8], color="#BBBBBB", lw=0.6)
        axd.text(th, 0.62, nm.replace(" ctrl", "\nctrl"), fontsize=4.5, ha="center", va="center",
                 fontweight="normal")
    axd.text(0, 0.0, "", fontsize=5)
    fig.text(0.885, 0.93, "A arc (Damage + Blank ctrl)\nC arc (other five)", fontsize=6.5, ha="center",
             va="bottom", color="#333333")
    y = 0.92
    for name in ("C", "A", "Ecological context", "RELIC C.A"):
        fig.text(0.04, y, name if name != "RELIC C.A" else "RELIC C·A (table number)", fontsize=9, fontweight="bold")
        y -= 0.0175
        _short = SPOKE_IN_SHORT.get({"Ecological context": "eco"}.get(name, name))
        if _short:        # W15: same plain-language line as the GUI popups
            for line in textwrap.wrap("In short: " + _short, LEGEND_WRAP_CA):
                fig.text(0.06, y, line, fontsize=7.5, fontstyle="italic", color="#1F3A5A")
                y -= 0.0143
        for line in textwrap.wrap(SPOKE_DOCS[name], LEGEND_WRAP_CA):
            fig.text(0.06, y, line, fontsize=7.5)
            y -= 0.0143
        y -= 0.007
    fig.text(0.04, y, "Gate composite (not drawn on the chart face)", fontsize=9, fontweight="bold")
    y -= 0.0175
    for line in textwrap.wrap(
            "The classifier's own gate composite (v1 at genus/species, plus v2 above genus under the default "
            "hybrid_above_genus setting) and its thresholds are NOT part of C or A. They are listed in the "
            "chart tooltip (GUI), in the taxon_summary export (composite_authenticity / "
            "composite_authenticity_v2) and in the run settings.", 150):
        fig.text(0.06, y, line, fontsize=7.5)
        y -= 0.0143
    y -= 0.007
    fig.text(0.04, y, "Blank-control evidence weighting (calibration)", fontsize=9, fontweight="bold")
    y -= 0.0175
    for line in textwrap.wrap(BLANK_CALIBRATION_NOTE, 150):
        fig.text(0.06, y, line, fontsize=7.5)
        y -= 0.0143
    y -= 0.007
    fig.text(0.04, y, "Badge states: eco: fossil|GBIF, native|nearby|broad | neutral (reason) | implausible "
             "(amber) | no record (checked, none found; dotted) | not checked (outside the plausibility step; "
             "dotted) | not provided (dotted)", fontsize=7.0, color="#3B5A78")
    y -= 0.019
    fig.text(0.04, y, "Notes that are NOT printed under each chart (also in the GUI tooltip):", fontsize=9,
             fontweight="bold")
    y -= 0.0175
    for line in textwrap.wrap(
            "'Blank ctrl: N/A (no blank in run)' and other 'X: N/A (reason)' = the spoke could not be measured "
            "(dashed ghost wedge); it is left out of C or A. 'A damage: not judged' = the Damage wedge is drawn "
            "grey and hatched at its true length because the library shows no damaged reference (modern, "
            "UDG-treated), merged libraries disagree, the taxon has too few terminal observations, or the "
            "library is half-UDG (CpG-restricted signal not comparable); A then rests on the blank evidence "
            "alone. 'below library damage' = the taxon is confidently under half the library's damage. "
            "'~ approximate' = the file predates stored terminal counts, so Damage/Identity are derived "
            "estimates. A truncated eco badge shows its full text in the GUI tooltip. Each measure is one "
            "line of evidence; together they build a case for the call, and a single spoke does not by "
            "itself establish presence or age.", 150):
        fig.text(0.06, y, line, fontsize=7.5)
        y -= 0.0143
    y -= 0.007
    fig.text(0.04, y, ZONE_LEGEND + ".  Underline under C and A = the zone colour of the matching arc; "
             "dashed grey = not assessable.", fontsize=7.5, color="#555555")
    return fig


def _detect_fld_spike(counts, min_count: int = 30, mad_k: float = 8.0) -> Optional[int]:
    """Flag a single fragment-length histogram bin as a likely sequencer-
    artefact spike (e.g. unmerged paired-end reads padded to the raw
    machine read length -- commonly 50/51bp for a 2x50 run -- piling up at
    exactly that length) rather than part of the genuine fragment-length
    distribution.

    Real aDNA fragment-length distributions are smooth and unimodal; an
    artefact spike is a narrow, disproportionate outlier relative to its own
    immediate neighbours. Detected via median absolute deviation (MAD)
    against each bin's own neighbourhood (excluding itself) rather than a
    fixed count threshold, so a real (even if tall) peak bin in a smooth
    distribution does not trip this -- only a bin far outside what its
    neighbours would predict does. Returns the flagged bin's index, or None
    if nothing stands out enough to treat as an artefact.
    """
    import numpy as np

    counts = np.asarray(counts, dtype=float)
    n = len(counts)
    if n < 5:
        return None
    best_idx = None
    best_ratio = 1.0
    for i in range(n):
        neighbourhood = np.delete(counts, i)
        median = np.median(neighbourhood)
        mad = np.median(np.abs(neighbourhood - median)) or 1.0
        threshold = median + mad_k * mad
        if counts[i] > threshold and counts[i] >= min_count:
            ratio = counts[i] / max(threshold, 1.0)
            if ratio > best_ratio:
                best_ratio = ratio
                best_idx = i
    return best_idx


def render_damage_fld_page(
    rows_data: List[Tuple[TaxonSummary, Dict[str, object]]],
    page_title: str,
    fld_max_bp: int = DEFAULT_FLD_MAX_BP,
    damage_ymax: float = DEFAULT_DAMAGE_YMAX,
    ctx: Optional[SpokeContext] = None,
) -> "Any":
    """Render one page (one row per taxon) as a matplotlib Figure.

    ``ctx`` (authenticity_spokes.SpokeContext) is the default run context for
    the spoke panel; a row's own ``data["ctx"]`` overrides it.

    Each row has 5 panels: 5' C->T, 3' G->A, fragment-length distribution,
    reference coverage depth, and an authentication spoke chart. The coverage
    and spoke panels are populated only when `data` carries the optional
    "coverage" / "spoke_values" keys (see generate_damage_plots()); otherwise
    they render an explanatory placeholder rather than a misleading blank
    panel, so this function stays usable with the older 3-key data shape.
    """
    import statistics

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.gridspec import GridSpec

    n_rows = len(rows_data)
    # Every gap is now an explicit, empty spacer COLUMN with its own
    # width_ratio (not GridSpec's automatic wspace fraction-of-average-width
    # padding, wspace=0 below) -- lets ROW_H/PANEL_W map directly to real
    # inches with no fractional-padding math to invert, so the 4 rectangular
    # panels come out at a precise, predictable aspect ratio regardless of
    # how tight the gaps are. The polar spoke panel keeps a narrower column
    # (a polar Axes holds an equal aspect ratio internally, so a full-width
    # column just centres a smaller circle in empty space); the CT/GA->FLD
    # boundary keeps an extra-wide gap since the standalone G->A y-axis tick
    # labels (on its right, facing FLD) and FLD's own left-side "Read count"
    # ylabel both need room in that one spot.
    ROW_H = 1.9            # panel height, in inches -- smallest that kept tick/title text legible
    PANEL_W = ROW_H * 1.18  # slightly WIDER than tall (not a perfect square) -- extra width helps
                            # the coverage panel show its spread more clearly
    # Gaps are FIXED absolute inches, not scaled by ROW_H -- the tick-label/
    # ylabel text they need to clear is a fixed font size regardless of how
    # small the panels themselves get, so a gap that scaled down with ROW_H
    # (as an earlier version of this function did) stopped being wide enough
    # for that text the moment ROW_H shrank, even though it "looked"
    # proportionally the same.
    GAP_TIGHT = 0.06   # inside the CT/GA pair (neither has a competing label here)
    GAP_WIDE = 0.72    # CT/GA pair -> FLD (extra room -- both sides' tick labels compete here)
    GAP_NORM = 0.34    # FLD->Coverage, Coverage->Spoke
    SPOKE_W = 1.45 * ROW_H  # wide enough that rotated category labels (Posterior etc.) are not clipped at the figure edge
    GAP_COV = 0.58     # FLD -> Coverage: the coverage y tick labels + "Reads per bin (x kb)" ylabel sit here
    col_ratios = [PANEL_W, GAP_TIGHT, PANEL_W, GAP_WIDE, PANEL_W, GAP_COV, PANEL_W, GAP_NORM, SPOKE_W]
    LEFT, RIGHT = 0.04, 0.998  # left margin leaves room for the rotated "C->T frequency" ylabel
    fig_width = sum(col_ratios) / (RIGHT - LEFT)
    # Vertical margins are ALSO fixed absolute inches, not fractions of the
    # figure height (GridSpec's top/bottom/hspace are fractions by default)
    # -- the same fixed-font-size problem as the horizontal gaps above. A
    # fixed fraction of a shrinking ROW_H*n_rows figure height would eat a
    # growing share of each row's own axes height, squashing the panels back
    # into landscape rectangles rather than keeping them square as ROW_H
    # shrinks. TITLE_H covers each row's own (up to 2-line) title above its
    # panels; XLABEL_H covers the x tick labels + xlabel below them;
    # SUPTITLE_H is the extra one-time space the page-level suptitle needs
    # above row 0's own title.
    # The coverage header is a fixed 5-line block (HEADER_N_LINES at HEADER_FS) on EVERY row.
    TITLE_H = 0.80
    XLABEL_H, SUPTITLE_H = 0.95, 0.30  # XLABEL_H also holds the spoke panel's footnotes
    fig_height = SUPTITLE_H + n_rows * (ROW_H + TITLE_H + XLABEL_H)
    fig = plt.figure(figsize=(fig_width, fig_height))
    top = 1.0 - (SUPTITLE_H + TITLE_H) / fig_height
    bottom = XLABEL_H / fig_height
    hspace = (TITLE_H + XLABEL_H) / ROW_H
    gs = GridSpec(n_rows, 9, figure=fig, width_ratios=col_ratios,
                  wspace=0.0, hspace=hspace, top=top, bottom=bottom,
                  left=LEFT, right=RIGHT)
    fig.suptitle(page_title, fontsize=11, fontweight="bold", x=0.02, y=0.99, ha="left", va="top")

    for row_i, (summary, data) in enumerate(rows_data):
        # Columns: 0=CT, 1=gap, 2=GA, 3=gap, 4=FLD, 5=gap, 6=Coverage, 7=gap, 8=Spoke.
        ax_ct = fig.add_subplot(gs[row_i, 0])
        ax_ga = fig.add_subplot(gs[row_i, 2])
        ax_fld = fig.add_subplot(gs[row_i, 4])
        ax_cov = fig.add_subplot(gs[row_i, 6])
        ax_spoke = fig.add_subplot(gs[row_i, 8], projection="polar")

        ct = data["ct_5p"]
        ga = data["ga_3p"]
        lengths = data["lengths"]
        n_pos = len(ct)
        positions = list(range(1, n_pos + 1))
        n_reads = int(summary.cumulative_hard_reads or 0)
        low_n = n_reads < LOW_N_DAMAGE
        hdr_ct, hdr_ct_curve = _pooled_header_rate(summary, ct, "ct")
        hdr_ga, hdr_ga_curve = _pooled_header_rate(summary, ga, "ga")
        row_ymax = _damage_ylim(ct, ga, damage_ymax)
        # Tick set that excludes the final position: the C->T panel's right-edge
        # "25" and the (reversed) G->A panel's left-edge "25" sat in the same
        # tiny gap and printed over each other.
        dmg_ticks = list(range(5, n_pos, 5)) or None

        # Panel 1: 5' C->T. Fixed y-axis ceiling (damage_ymax) so every
        # taxon/page is on the SAME scale -- an autoscaled axis makes curve
        # height meaningless when comparing taxa side by side. The real max
        # is still reported in the title even if the curve itself is clipped.
        ax_ct.fill_between(positions, ct, color=COL_CT, alpha=0.18)
        ax_ct.plot(positions, ct, color=COL_CT, linewidth=1.2, marker="o", markersize=2)
        title = (
            f"{summary.name}\n"
            f"n = {summary.cumulative_hard_reads:,}   "
            f"C→T (pooled pos. 1-5) = {'~' if hdr_ct_curve else ''}{hdr_ct * 100:.1f}%"
        )
        ax_ct.set_title(title, fontsize=8, loc="left", fontweight="bold")
        ax_ct.set_xlabel("Position from 5' end", fontsize=7)
        ax_ct.set_ylabel("C→T frequency", fontsize=7, labelpad=2)
        ax_ct.set_xlim(1, n_pos)
        ax_ct.set_ylim(0, row_ymax)
        if dmg_ticks:
            ax_ct.set_xticks(dmg_ticks)
        ax_ct.tick_params(labelsize=6, pad=2)
        if low_n:
            ax_ct.text(0.97, 0.95, f"n<{LOW_N_DAMAGE}: noisy", transform=ax_ct.transAxes,
                       ha="right", va="top", fontsize=6, style="italic", color="#B33A3A")

        # Panel 2: 3' G->A, x-axis reversed so both panels rise toward outer
        # edges. Y-axis moved to the right side (mirroring the C->T panel's
        # left-side axis) since the pair sits right next to each other now --
        # reads as one shared "smile plot" unit with axes on the OUTSIDE
        # edges rather than a duplicate axis sitting in the middle gap.
        ax_ga.fill_between(positions, ga, color=COL_GA, alpha=0.18)
        ax_ga.plot(positions, ga, color=COL_GA, linewidth=1.2, marker="o", markersize=2)
        ax_ga.set_title(
            f"3' G→A (pooled pos. 1-5) = {'~' if hdr_ga_curve else ''}{hdr_ga * 100:.1f}%",
            fontsize=8, loc="left")
        ax_ga.set_xlabel("Position from 3' end", fontsize=7)
        # No text ylabel here (unlike the C->T panel) -- with the pair now
        # sitting right next to each other, a rotated "G->A frequency" label
        # on the right competed for the same narrow gap the FLD panel's own
        # left-side ylabel needs, and the two visibly overlapped. The C->T
        # panel's label plus this panel's own title/tick numbers already
        # make it clear both share the same frequency scale.
        ax_ga.yaxis.tick_right()
        ax_ga.set_xlim(n_pos, 1)  # reversed
        ax_ga.set_ylim(0, row_ymax)
        if dmg_ticks:
            ax_ga.set_xticks(dmg_ticks)
        ax_ga.tick_params(labelsize=6, pad=2)
        if low_n:
            ax_ga.text(0.03, 0.95, f"n<{LOW_N_DAMAGE}: noisy", transform=ax_ga.transAxes,
                       ha="left", va="top", fontsize=6, style="italic", color="#B33A3A")

        # Panel 3: fragment length distribution -- bars (raw histogram) with
        # a smoothed trendline drawn ON TOP (not instead of) the bars. Mean/
        # median are reported in the title text only, not as vertical lines
        # (keeps the plot area free of clutter).
        if lengths:
            capped = [min(l, fld_max_bp) for l in lengths]
            # Edges offset by half a bp so each integer length value falls
            # at the CENTRE of its own bin (e.g. bin [50.5, 51.5) for the
            # 51bp value) rather than at a bin boundary -- otherwise a
            # single-length pile-up (e.g. the unmerged-read artefact spike
            # below) gets its bin CENTRE reported as one off from its real
            # value (51bp reads showing as "52 bp").
            bins = [x - 0.5 for x in range(min(capped), fld_max_bp + 2)]
            counts, edges, _patches = ax_fld.hist(capped, bins=bins, color=COL_FLD, edgecolor="none")
            mean_len = sum(lengths) / len(lengths)
            median_len = statistics.median(lengths)
            bin_centers = (np.asarray(edges[:-1]) + np.asarray(edges[1:])) / 2

            # Unmerged paired-end reads sometimes pad out to the raw
            # sequencer read length (commonly 50/51bp for a 2x50 run) rather
            # than a genuine aDNA fragment length, producing one narrow bin
            # wildly taller than the rest of an otherwise smooth
            # distribution. Left alone, autoscaling to that bin's height
            # squashes the real distribution's shape into an unreadable
            # sliver -- detect it and rescale the VISIBLE axis to the bulk
            # of the distribution instead, letting that one bar run off the
            # top of the plot with a label reporting its true height rather
            # than distorting the whole panel's scale.
            spike_idx = _detect_fld_spike(counts)
            smoothing_counts = counts
            if spike_idx is not None:
                bulk_counts = np.delete(counts, spike_idx)
                bulk_max = bulk_counts.max() if bulk_counts.size else counts.max()
                ymax = bulk_max * 1.25 if bulk_max > 0 else counts[spike_idx]
                ax_fld.set_ylim(0, ymax)
                # De-spiked only for the smoothing input -- the huge raw
                # value would otherwise pull the trendline up for several
                # neighbouring bins too (the smoothing kernel's own window),
                # distorting the "real" shape the trendline is meant to show.
                smoothing_counts = counts.copy()
                smoothing_counts[spike_idx] = np.median(bulk_counts) if bulk_counts.size else 0.0
                ax_fld.annotate(
                    f"{bin_centers[spike_idx]:.0f} bp spike, n={int(counts[spike_idx]):,}\n"
                    f"(off-scale -- likely unmerged-read artefact)",
                    xy=(bin_centers[spike_idx], ymax), xytext=(bin_centers[spike_idx], ymax * 0.82),
                    ha="center", va="top", fontsize=5.5, color="#B33A3A",
                    arrowprops=dict(arrowstyle="-|>", color="#B33A3A", lw=1.0),
                )

            if len(counts) >= 3:
                # Gaussian-weighted smoothing (no scipy dependency, matching
                # this module's minimal-deps design) -- a wide window relative
                # to the data range so the trendline reads as a broad shape
                # guide, not a curve hugging every bar.
                window = max(9, (len(counts) // 3) | 1)  # odd, scales with data range
                window = min(window, len(counts) if len(counts) % 2 == 1 else len(counts) - 1)
                window = max(3, window)
                sigma = window / 4.0
                xs = np.arange(window) - window // 2
                kernel = np.exp(-0.5 * (xs / sigma) ** 2)
                kernel /= kernel.sum()
                smoothed = np.convolve(smoothing_counts, kernel, mode="same")
                ax_fld.plot(bin_centers, smoothed, color=COL_FLD_LINE, linewidth=1.6, alpha=0.85)

            ax_fld.set_title(
                f"Fragment Length Distribution\n"
                f"mean = {mean_len:.1f} bp   median = {median_len:.0f} bp",
                fontsize=8, loc="left",
            )
        else:
            ax_fld.text(0.5, 0.5, "No length data available", ha="center", va="center",
                        fontsize=7, color="grey", transform=ax_fld.transAxes)
            ax_fld.set_title("Fragment Length Distribution", fontsize=8, loc="left")
        ax_fld.set_xlabel("Fragment length (bp)", fontsize=7)
        ax_fld.set_ylabel("Read count", fontsize=7, labelpad=2)
        ax_fld.tick_params(labelsize=6, pad=2)

        # Panel 4: reference coverage depth profile
        _render_coverage_panel(ax_cov, data.get("coverage") or {}, assembly_note=data.get("assembly_note", ""))

        # Panel 5: authentication spoke chart, drawn from the SAME shared
        # spoke_panel() the GUI's SpiderGraphWidget calls (identical values,
        # N/A states, RELIC display score). The per-run context (alignment
        # mode, UDG, blank control, library damage) comes from the row.
        row_ctx = data.get("ctx") if data.get("ctx") is not None else ctx
        panel = spoke_panel(dataclasses.asdict(summary), row_ctx)
        # Keep the header clear of this row's coverage title (it can run past its own axes).
        _avoid = None
        try:
            _avoid = ax_cov._left_title.get_window_extent(fig.canvas.get_renderer()).x1 + 3.0
        except Exception:
            _avoid = None
        _render_spoke_panel(ax_spoke, panel, avoid_px=_avoid)

    fig.text(0.995, 0.004, SPOKE_LEGEND_LINE, ha="right", va="bottom", fontsize=5.5, color="#555555")
    return fig


# Superkingdom / sub-kingdom taxids used to group the PDF into per-kingdom
# sections -- same taxid/name/order mapping as gui/top_taxa_panel.py's
# _KINGDOMS. Duplicated here (not imported) since this module is
# deliberately Qt-independent (matplotlib only, see module docstring), and
# top_taxa_panel.py imports qtpy at module scope.
_KINGDOM_TAXIDS: List[Tuple[str, str]] = [
    ("Bacteria",  "2"),
    ("Animals",   "33208"),  # Metazoa
    ("Plants",    "33090"),  # Viridiplantae
    ("Fungi",     "4751"),
    ("Eukaryota", "2759"),   # other eukaryotes (protists etc.)
    ("Archaea",   "2157"),
    ("Viruses",   "10239"),
]
_KINGDOM_TAXID_MAP: Dict[str, str] = {taxid: kname for kname, taxid in _KINGDOM_TAXIDS}
_KINGDOM_ORDER: List[str] = [k for k, _ in _KINGDOM_TAXIDS] + ["Other"]


def _kingdom_for_taxid(taxid: str, taxonomy) -> str:
    """Nearest-ancestor kingdom/sub-kingdom label for a taxid, mirroring
    top_taxa_panel.py's taxid-driven kingdom tracking (Metazoa/Viridiplantae/
    Fungi override the parent Eukaryota assignment) -- walked from the taxon
    up to the root (nearest match wins) rather than a tree-descent override,
    since this module only has a flat TaxonSummary list, not a nested
    payload tree to descend."""
    for anc in reversed(taxonomy.lineage(taxid)):
        kname = _KINGDOM_TAXID_MAP.get(anc)
        if kname:
            return kname
    return "Other"


def _group_rows_by_kingdom_phylum(
    rows_data: List[Tuple[TaxonSummary, Dict[str, object]]], taxonomy,
) -> List[Tuple[str, Optional[str], List[Tuple[TaxonSummary, Dict[str, object]]]]]:
    """Group already-selected (summary, data) rows into ordered
    (kingdom, phylum, rows) buckets for the PDF's section-header dividers.

    Kingdom order follows _KINGDOM_ORDER (Bacteria, Animals, Plants, Fungi,
    Eukaryota, Archaea, Viruses, then "Other"); phylum order is first-seen
    within each kingdom. `phylum` is None (no phylum divider) whenever a
    kingdom's selected taxa all share one phylum (or have none) -- a divider
    is only useful when there's an actual split to call out.
    """
    by_kingdom: Dict[str, List[Tuple[TaxonSummary, Dict[str, object], str]]] = {
        k: [] for k in _KINGDOM_ORDER
    }
    for summary, data in rows_data:
        kingdom = _kingdom_for_taxid(summary.taxid, taxonomy)
        phylum_taxid = taxonomy.ranked_ancestor(summary.taxid, ["phylum"])
        phylum_name = taxonomy.name(phylum_taxid) if phylum_taxid else "(unassigned phylum)"
        by_kingdom.setdefault(kingdom, []).append((summary, data, phylum_name))

    groups: List[Tuple[str, Optional[str], List[Tuple[TaxonSummary, Dict[str, object]]]]] = []
    for kingdom in _KINGDOM_ORDER:
        entries = by_kingdom.get(kingdom) or []
        if not entries:
            continue
        distinct_phyla = {p for _, _, p in entries}
        if len(distinct_phyla) <= 1:
            groups.append((kingdom, None, [(s, d) for s, d, _ in entries]))
            continue
        seen_phyla: List[str] = []
        by_phylum: Dict[str, List[Tuple[TaxonSummary, Dict[str, object]]]] = {}
        for s, d, p in entries:
            if p not in by_phylum:
                by_phylum[p] = []
                seen_phyla.append(p)
            by_phylum[p].append((s, d))
        for p in seen_phyla:
            groups.append((kingdom, p, by_phylum[p]))
    return groups


def _render_section_divider_page(kingdom: Optional[str] = None, phylum: Optional[str] = None) -> "Any":
    """A plain full-page section-header divider between kingdom (or
    kingdom/phylum) groups in the damage-plots PDF -- lets a reader jump
    straight to (e.g.) the "Animals" section without reading every page
    title. Not counted in the data pages' own "page X/Y" numbering."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(8.5, 3.0))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")
    if kingdom:
        ax.text(0.5, 0.62 if phylum else 0.5, kingdom, ha="center", va="center",
                fontsize=26, fontweight="bold")
    if phylum:
        ax.text(0.5, 0.30 if kingdom else 0.5, phylum, ha="center", va="center",
                fontsize=18, fontweight="bold" if not kingdom else "normal",
                color="#444444" if kingdom else "black")
    return fig


def generate_damage_plots(
    assignments: List[ReadAssignment],
    summaries: List[TaxonSummary],
    outdir: str | Path,
    prefix: str = "fillet",
    top_n: int = DEFAULT_TOP_N,
    max_tier: int = DEFAULT_MAX_TIER,
    n_pos: int = DEFAULT_N_POS,
    rows_per_page: int = DEFAULT_ROWS_PER_PAGE,
    write_png: bool = True,
    taxonomy=None,
    ref_mode: str = "",
    include_assembly_candidates: bool = True,
    damage_ymax: float = DEFAULT_DAMAGE_YMAX,
    alignment_mode: object = None,
    udg_treatment: Optional[str] = None,
    has_negative_control: Optional[bool] = None,
    gate_params: Optional[Dict[str, object]] = None,
    regional_provided: Optional[bool] = None,
    export_theme: str = "light",
) -> Dict[str, List[str]]:
    """Select the top-N taxa (plus any coverage class A/B assembly candidates, see
    select_top_taxa()), compute damage + FLD data for each, and write a
    multi-page PDF (always) plus one PNG per page (if write_png).

    Run context for the spoke panel (authenticity_spokes.SpokeContext):
    ``alignment_mode`` (True/"whole_read" = lastal -T 1, False/"local" = -T 0;
    None = assumed whole-read), ``udg_treatment``, ``has_negative_control``
    (None/False -> Blank ctrl is N/A). The library damage tick comes from each
    sample's own root summary row (taxid "1"). A final PDF page carries the
    spoke legend (SPOKE_DOCS verbatim, as in the GUI tooltip).

    `taxonomy` (a taxonomy.Taxonomy instance) is optional; when omitted, taxa
    are selected purely by top-N/max_tier, matching pre-existing behaviour.

    Returns {"pdf": [path], "png": [path, path, ...]}. Returns an empty dict
    (writes nothing) if no taxa meet the tier/read-count selection criteria --
    a run with no sufficiently-authenticated taxa produces no plots, silently,
    rather than an empty or placeholder file.
    """
    top_taxa = select_top_taxa(
        summaries, top_n=top_n, max_tier=max_tier,
        taxonomy=taxonomy, ref_mode=ref_mode, assignments=assignments,
        include_assembly_candidates=include_assembly_candidates,
    )
    if not top_taxa:
        return {}

    # Recommended-reference/coverage-class annotation for the coverage panel,
    # when a taxonomy is available -- reuses assembly_readiness.py's own
    # tiering rather than recomputing anything.
    assembly_notes_by_taxid: Dict[str, str] = {}
    if taxonomy is not None:
        from .assembly_readiness import assess_candidates_from_summaries
        try:
            cands = assess_candidates_from_summaries(
                summaries, taxonomy, ref_mode=ref_mode, assignments=assignments,
            )
            assembly_notes_by_taxid = {
                c.taxon_id: _assembly_note_for_candidate(c) for c in cands
            }
        except Exception:
            assembly_notes_by_taxid = {}

    root_by_sample = {x.sample_id: x for x in summaries if str(x.taxid) == "1"}
    _ctx_cache: Dict[str, SpokeContext] = {}

    def _ctx_for(sample_id: str) -> SpokeContext:
        if sample_id not in _ctx_cache:
            root = root_by_sample.get(sample_id)
            _ctx_cache[sample_id] = make_context(
                alignment_mode=alignment_mode, udg_treatment=udg_treatment,
                has_negative_control=has_negative_control,
                library_metrics=dataclasses.asdict(root) if root is not None else None,
                gate_params=gate_params,
                library_rows=[x.__dict__ for x in summaries if x.sample_id == sample_id],
                regional_provided=regional_provided,
            )
        return _ctx_cache[sample_id]

    rows_data = []
    for s in top_taxa:
        row = taxon_damage_and_fld(assignments, s.sample_id, s.taxid, n_pos=n_pos)
        row["coverage"] = taxon_coverage_profile(assignments, s.sample_id, s.taxid)
        row["ctx"] = _ctx_for(s.sample_id)
        row["assembly_note"] = assembly_notes_by_taxid.get(s.taxid, "")
        rows_data.append((s, row))

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    pdf_path = outdir / f"{prefix}_damage_plots.pdf"

    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.backends.backend_pdf import PdfPages
    from fillet.figure_export import apply_vector_defaults
    apply_vector_defaults()  # Type 42 fonts: real, Illustrator-editable text (not Type 3)

    # Kingdom-grouped (optionally phylum-grouped one level deeper) section
    # dividers, when a taxonomy is available -- without one, taxa are simply
    # paginated in selection order as a single unlabelled group (pre-existing
    # behaviour). Dividers are their own PDF pages, interleaved with the
    # fixed-size data pages, and are NOT counted in "page X/Y" numbering.
    if taxonomy is not None:
        groups = _group_rows_by_kingdom_phylum(rows_data, taxonomy)
    else:
        groups = [(None, None, rows_data)]

    page_plan: List[Tuple[str, object]] = []
    for kingdom, phylum, group_rows in groups:
        if kingdom is not None:
            page_plan.append(("kingdom_divider", kingdom))
        if phylum is not None:
            page_plan.append(("phylum_divider", phylum))
        for pg_start in range(0, len(group_rows), rows_per_page):
            page_plan.append(("data", group_rows[pg_start:pg_start + rows_per_page]))

    n_pages = sum(1 for kind, _ in page_plan if kind == "data")
    png_paths: List[str] = []
    data_page_i = 0
    import matplotlib.pyplot as plt
    from .export_theme import THEMES, apply_export_theme, normalise_theme, rc_for
    export_theme = normalise_theme(export_theme)   # 'light' (white page, default) | 'dark' (navy page)
    _page_bg = THEMES[export_theme]["fig_bg"]

    def _themed(fig):
        apply_export_theme(fig, export_theme)
        return fig

    # rc_context: figure creation never inherits another panel's (leaked) rcParams
    with plt.rc_context(rc_for(export_theme)), PdfPages(str(pdf_path)) as pdf:
        for kind, payload in page_plan:
            if kind == "kingdom_divider":
                fig = _themed(_render_section_divider_page(kingdom=payload))
                pdf.savefig(fig, facecolor=_page_bg)
                plt.close(fig)
                continue
            if kind == "phylum_divider":
                fig = _themed(_render_section_divider_page(phylum=payload))
                pdf.savefig(fig, facecolor=_page_bg)
                plt.close(fig)
                continue

            data_page_i += 1
            page_rows = payload
            page_title = (
                f"{prefix} — top authenticated taxa ({data_page_i}/{n_pages})"
                if n_pages > 1 else f"{prefix} — top authenticated taxa"
            )
            fig = _themed(render_damage_fld_page(page_rows, page_title, damage_ymax=damage_ymax))
            pdf.savefig(fig, facecolor=_page_bg)
            if write_png:
                png_path = outdir / f"{prefix}_damage_plots_page{data_page_i:02d}.png"
                fig.savefig(str(png_path), dpi=200, facecolor=_page_bg)
                png_paths.append(str(png_path))
            plt.close(fig)
        # Legend page: SPOKE_DOCS verbatim (identical to the GUI tooltip text).
        fig = _themed(render_spoke_legend_page())
        pdf.savefig(fig, facecolor=_page_bg)
        plt.close(fig)
        fig = _themed(render_ca_legend_page())
        pdf.savefig(fig, facecolor=_page_bg)
        plt.close(fig)

    return {"pdf": [str(pdf_path)], "png": png_paths}
