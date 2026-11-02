"""damage_plots — automatic per-taxon mapDamage-style authentication plots.

Generates, for the top N most-supported taxa in a run, a 5-panel row:
  1. 5' C->T deamination (red)
  2. 3' G->A deamination (blue, x-axis reversed so both curves rise toward
     the outer edges -- the classic "smile" shape)
  3. fragment-length distribution (green)
  4. reference coverage depth profile (teal) -- validates breadth of
     coverage and visually flags read-stacking on a single locus
  5. authentication spoke chart -- the same 7-spoke authenticity scoring
     used by the GUI's spider chart (gui/spider_widget.py: damage, coverage,
     posterior, reads, blank-control, robustness, identity), bordered by the
     RELIC Score (composite_authenticity, not a spoke -- see
     authenticity_spokes.py), visible alongside a taxon's smile/FLD plots
     without opening the GUI.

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
                                    plus any Tier A/B assembly candidates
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
           authenticity_spokes.py (metrics_to_values, zone_for, relic_score_from_metrics)
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple
import dataclasses
import json

from .relic_lca import ReadAssignment, TaxonSummary, compute_damage_pattern
from .authenticity_spokes import SPOKE_NAMES, metrics_to_values, relic_score_from_metrics, zone_for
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
DEFAULT_MAX_TIER = 3       # only tiers 1-3 (highest/high/moderate authenticity)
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
    `taxonomy` is supplied -- any additional taxa with Tier A/B genome-assembly
    readiness (assembly_readiness.py), even if they fall outside the top-N/
    max_tier cut. A taxon with enough coverage to be assembly-viable is worth a
    damage/FLD authentication plot regardless of read-count rank, so it isn't
    silently dropped just because reads are concentrated on a smaller number
    of well-supported taxa above it.

    Tier 0 (flagged/contaminant) is still excluded from the top-N-by-reads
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
        and 1 <= getattr(s, "authenticity_tier", 5) <= max_tier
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

    bins = max(1, min(n_bins, slen))
    depth = [0] * bins
    for a_start, a_end in intervals:
        bi_a = max(0, min(bins - 1, int((a_start / slen) * bins)))
        bi_b = max(0, min(bins - 1, int((a_end / slen) * bins)))
        for bi in range(bi_a, bi_b + 1):
            depth[bi] += 1

    covered = sum(1 for d in depth if d > 0)
    return {
        "accession": primary_acc,
        "slen": slen,
        "depth": depth,
        "n_reads": len(intervals),
        "breadth_pct": 100.0 * covered / bins,
    }


def _assembly_note_for_candidate(cand) -> str:
    """One-line coverage-panel annotation from an assembly_readiness
    AssemblyCandidate: assembly tier + primary reference, plus a
    competitive-mapping warning when relevant. Empty for Tier C/D/"?"
    candidates -- only A/B (viable-now/worth-attempting) are worth calling
    out on the plot."""
    if cand.tier not in ("A", "B"):
        return ""
    note = f"Tier {cand.tier} assembly candidate"
    if cand.primary_accession:
        note += f" — recommended reference: {cand.primary_accession}"
    if cand.competitive_flag and cand.competitive_group:
        others = [n for _, n, _ in cand.competitive_group.species if n != cand.taxon_name][:2]
        if others:
            note += f"\n⚡ competitive-map alongside: {', '.join(others)}"
    return note


def _apply_bp_axis_formatter(ax, slen: int, threshold: int = 1_000_000) -> None:
    """Format the x-axis ticks of a bp-coordinate axis as consistent
    scientific notation (e.g. "1E6", "2E6") for large references.

    Matplotlib's default ScalarFormatter shows a single shared "1e6"
    multiplier text off to the side of the axis rather than labelling each
    tick, which reads oddly next to plain "0", "1", "2" tick numbers. Left
    as plain integers for shorter (organelle-scale, <1 Mb) references where
    that default formatting is already clear.
    """
    if slen < threshold:
        return
    import math
    import matplotlib.ticker as mticker

    exp = int(math.floor(math.log10(slen)))

    def _fmt(x, _pos, _exp=exp):
        if x == 0:
            return "0"
        val = x / (10 ** _exp)
        if abs(val - round(val)) < 1e-6:
            return f"{int(round(val))}E{_exp}"
        return f"{val:.1f}E{_exp}"

    ax.xaxis.set_major_formatter(mticker.FuncFormatter(_fmt))


def _render_coverage_panel(ax, cov: Dict[str, object], assembly_note: str = "") -> None:
    """Panel 4: reference coverage depth profile -- validates breadth of
    coverage across the primary reference and visually flags stacking
    (a single tall spike vs. reads spread broadly).

    assembly_note: optional extra title line (assembly_readiness.py's tier/
    competitive-mapping verdict for this taxon's primary accession -- see
    generate_damage_plots()), shown only when the taxon is an assembly
    candidate.
    """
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
    mean_depth = sum(depth) / len(depth)
    peak_depth = max(depth)
    ax.fill_between(positions, depth, color=COL_COV, alpha=0.35, step="mid")
    ax.plot(positions, depth, color=COL_COV, linewidth=0.8, drawstyle="steps-mid")
    if mean_depth > 0:
        ax.axhline(mean_depth, color="#888888", linewidth=0.8, linestyle="--")
    acc = cov.get("accession", "")
    # Reference length used to sit in a "(N bp)" parenthetical here, but it's
    # now directly readable from the x-axis itself (see
    # _apply_bp_axis_formatter/set_xlim above) -- dropped to shorten the
    # title line, which was overflowing past the panel's own right edge for
    # long accessions.
    title = (
        f"Reference Coverage — {acc}\n"
        f"breadth {cov.get('breadth_pct', 0.0):.0f}%  peak {peak_depth}×  mean {mean_depth:.1f}×"
    )
    if assembly_note:
        title += f"\n{assembly_note}"
    ax.set_title(title, fontsize=8, loc="left")
    ax.set_xlabel("Position along reference (bp)", fontsize=7)
    ax.set_ylabel("Read depth", fontsize=7, labelpad=2)
    ax.set_xlim(0, slen)
    ax.set_ylim(bottom=0)
    ax.tick_params(labelsize=6, pad=2)
    _apply_bp_axis_formatter(ax, slen)


def _render_spoke_panel(
    ax,
    names: List[str],
    values: List[float],
    relic_score: Optional[float] = None,
    value_labels: Optional[List[str]] = None,
) -> None:
    """Panel 5: authentication spoke chart -- the same 7-spoke authenticity
    scoring used by the GUI's spider chart (authenticity_spokes.metrics_to_values:
    Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity),
    rendered as a small radar/polar plot for direct visual/data consistency
    with the GUI's 4th (Authentication) panel.

    Each spoke is rendered as a filled WEDGE (a polar bar, like a nightingale/
    rose chart) rather than a line-and-marker radar spoke -- all wedges meet
    at the centre, and adjacent wedges share an edge, so the whole shape
    reads as one continuous ring of varying radius rather than a spider-web
    outline. Each wedge is coloured independently by its OWN zone (one of 5
    shades, red through green, authenticity_spokes.zone_for()) -- a single
    weak spoke (e.g. Coverage) is never hidden inside an overall-green shape.
    Category-name labels wrap tangentially around the circle's circumference
    (rotated to align with it, flipped upright wherever that rotation would
    otherwise render upside-down) rather than sitting straight out
    horizontally -- keeps adjacent labels from colliding regardless of where
    around the circle they land. Value labels sit INSIDE their own wedge
    (white-outlined so they read over any fill colour) rather than as a
    separate outside layer, saving the horizontal room that used to reserve.

    `relic_score` (composite_authenticity, normalised via
    authenticity_spokes.relic_score_from_metrics()) is NOT one of the 7
    spokes -- it's a weighted recombination of most of the others, not an
    independent evidence axis -- so it's rendered as the chart's outer border
    colour instead of a wedge. Falls back to a plain mean(values) when
    omitted, for callers supplying a custom, non-standard spoke set.
    """
    import math

    import numpy as _np
    from matplotlib import patheffects

    if relic_score is None:
        relic_score = sum(values) / len(values) if values else 0.0
    if value_labels is None:
        value_labels = ["N/A" if _is_na(v) else f"{v:.2f}" for v in values]

    n = len(values)
    step = 2 * math.pi / n
    angles = [step * i for i in range(n)]

    # RELIC Score border: the "how does this all add up" verdict, kept
    # visually separate from the individual evidence spokes that feed it.
    # Thin relative to the wedges themselves so it doesn't crowd the
    # category labels just outside it.
    border_color = _zone_color(relic_score)
    ax.spines["polar"].set_color(border_color)
    ax.spines["polar"].set_linewidth(1.5)

    # A true-zero (or near-zero) value renders as a literally invisible
    # sliver in a polar bar chart, which reads as "no data for this spoke"
    # rather than "very weak evidence" -- floor the rendered bar height only
    # (not the colour zone or the printed value) so every spoke stays visible.
    # Needs to clear the wedge's own 1pt white edge stroke, which otherwise
    # swallows the entire fill at very small heights (a 0.03 floor renders as
    # pure white -- edge-on-edge -- not a visible coloured sliver).
    MIN_WEDGE = 0.08
    # NaN ("not applicable/unmeasurable" -- see authenticity_spokes.
    # metrics_to_values's docstring) gets a FIXED neutral wedge height
    # instead: a raw ``max(MIN_WEDGE, v)`` silently collapses NaN to the
    # near-zero floor (NaN comparisons are always False, so max() with a NaN
    # argument just returns MIN_WEDGE unchanged), visually indistinguishable
    # from "genuinely near-zero evidence" -- the opposite of "unmeasurable".
    # Matches the same neutral-radius convention already shipped for this in
    # gui/spider_widget.py's _spoke_radius_frac()/_NA_RADIUS_FRAC.
    NA_WEDGE_HEIGHT = 0.5
    bar_heights = [NA_WEDGE_HEIGHT if _is_na(v) else max(MIN_WEDGE, v) for v in values]
    bar_colors = [_zone_color(v) for v in values]
    ax.bar(angles, bar_heights, width=step, bottom=0.0, color=bar_colors,
           edgecolor="white", linewidth=1.0, align="center", zorder=3, alpha=0.85)

    # Zone-boundary rings drawn ON TOP of the wedges (semi-transparent white)
    # so the scale stays visible regardless of wedge colour underneath.
    ring_theta = _np.linspace(0, 2 * math.pi, 100)
    for r in (0.2, 0.4, 0.6, 0.8, 1.0):
        ax.plot(ring_theta, [r] * len(ring_theta), color="white", linewidth=0.6, alpha=0.6, zorder=4)

    ax.set_ylim(0, 1)
    ax.set_theta_offset(math.pi / 2)
    ax.set_theta_direction(-1)
    ax.set_xticks(angles)
    # Default tick-label placement is bypassed in favour of the two-line
    # annotations below -- matplotlib's polar tick-label "pad" does not
    # reliably keep enough radial clearance from a second, independently
    # radius-placed text layer, and the two would otherwise visually merge.
    ax.set_xticklabels([""] * n)
    ax.tick_params(axis="x", length=0)
    # No radial (0.5/1.0) tick labels -- the zone-boundary rings already mark
    # the scale visually and bare numbers here just clutter the centre.
    ax.set_yticks([])

    # Category-name labels: rotated tangent to the circle ("wrap around it")
    # instead of sitting straight out horizontally, so a label's footprint
    # runs ALONG the circumference rather than radiating outward into its
    # neighbours' space -- the classic circular-barplot label trick. The
    # raw tangent angle is corrected (+180) whenever it would render text
    # upside-down, so every label still reads left-to-right the normal way:
    # top labels sit ~horizontal, side labels rotate up to ~90 deg to hug the
    # circle, bottom labels rotate the same way top ones do (never flipped
    # to upside-down), matching top/side treatment.
    LABEL_R = 1.12
    for ang, name in zip(angles, names):
        disp_deg = math.degrees(math.pi / 2 - ang)
        rot = (disp_deg - 90) % 360
        if rot > 180:
            rot -= 360
        if rot > 90 or rot < -90:
            rot = ((rot + 180 + 180) % 360) - 180
        ax.text(ang, LABEL_R, name, ha="center", va="center", fontsize=6,
                 color="#333333", rotation=rot, rotation_mode="anchor",
                 clip_on=False)

    # Value labels: placed INSIDE their own wedge (not a separate outside
    # layer) at roughly its half-radius, coloured to match the wedge's zone
    # coloured a few shades DARKER than the wedge's own zone colour (not the
    # same bright hue -- illegible on a similar-lightness fill) with a thin
    # white outline as extra insurance. Fixed radius (not scaled off the
    # wedge's own height) so every value sits in the same predictable spot
    # regardless of that spoke's value -- avoids several adjacent low
    # wedges' labels landing at slightly different radii and colliding.
    VALUE_R = 0.62
    for ang, lbl, v in zip(angles, value_labels, values):
        txt = ax.text(ang, VALUE_R, lbl, ha="center", va="center", fontsize=6,
                       fontweight="bold", color=_darken(_zone_color(v)),
                       clip_on=False, zorder=6)
        txt.set_path_effects([patheffects.withStroke(linewidth=1.5, foreground="white")])

    # Modest pad -- the Damage spoke's name label sits near-horizontal
    # directly above the circle (top/north position), so the title still
    # needs a little clearance from it.
    ax.set_title(f"RELIC Score = {relic_score:.2f}", fontsize=8, loc="left", pad=14)
    ax.tick_params(labelsize=6)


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
) -> "Any":
    """Render one page (one row per taxon) as a matplotlib Figure.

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
    SPOKE_W = 0.85 * ROW_H
    col_ratios = [PANEL_W, GAP_TIGHT, PANEL_W, GAP_WIDE, PANEL_W, GAP_NORM, PANEL_W, GAP_NORM, SPOKE_W]
    LEFT, RIGHT = 0.025, 0.998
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
    TITLE_H, XLABEL_H, SUPTITLE_H = 0.42, 0.34, 0.30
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
        max_ct = max(ct) if ct else 0.0
        max_ga = max(ga) if ga else 0.0

        # Panel 1: 5' C->T. Fixed y-axis ceiling (damage_ymax) so every
        # taxon/page is on the SAME scale -- an autoscaled axis makes curve
        # height meaningless when comparing taxa side by side. The real max
        # is still reported in the title even if the curve itself is clipped.
        ax_ct.fill_between(positions, ct, color=COL_CT, alpha=0.18)
        ax_ct.plot(positions, ct, color=COL_CT, linewidth=1.2, marker="o", markersize=2)
        title = (
            f"{summary.name}\n"
            f"n = {summary.cumulative_hard_reads:,}   max C→T = {max_ct * 100:.0f}%"
        )
        ax_ct.set_title(title, fontsize=8, loc="left", fontweight="bold")
        ax_ct.set_xlabel("Position from 5' end", fontsize=7)
        ax_ct.set_ylabel("C→T frequency", fontsize=7, labelpad=2)
        ax_ct.set_xlim(1, n_pos)
        ax_ct.set_ylim(0, damage_ymax)
        ax_ct.tick_params(labelsize=6, pad=2)

        # Panel 2: 3' G->A, x-axis reversed so both panels rise toward outer
        # edges. Y-axis moved to the right side (mirroring the C->T panel's
        # left-side axis) since the pair sits right next to each other now --
        # reads as one shared "smile plot" unit with axes on the OUTSIDE
        # edges rather than a duplicate axis sitting in the middle gap.
        ax_ga.fill_between(positions, ga, color=COL_GA, alpha=0.18)
        ax_ga.plot(positions, ga, color=COL_GA, linewidth=1.2, marker="o", markersize=2)
        ax_ga.set_title(f"3' G→A   max G→A = {max_ga * 100:.0f}%", fontsize=8, loc="left")
        ax_ga.set_xlabel("Position from 3' end", fontsize=7)
        # No text ylabel here (unlike the C->T panel) -- with the pair now
        # sitting right next to each other, a rotated "G->A frequency" label
        # on the right competed for the same narrow gap the FLD panel's own
        # left-side ylabel needs, and the two visibly overlapped. The C->T
        # panel's label plus this panel's own title/tick numbers already
        # make it clear both share the same frequency scale.
        ax_ga.yaxis.tick_right()
        ax_ga.set_xlim(n_pos, 1)  # reversed
        ax_ga.set_ylim(0, damage_ymax)
        ax_ga.tick_params(labelsize=6, pad=2)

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

        # Panel 5: authentication spoke chart. metrics_to_values() already
        # includes Identity (from TaxonSummary.mean_pident/mean_qcov) and
        # Robustness (mean_entropy/mean_hit_uniqueness) as their own spokes,
        # shared with the GUI spider chart -- no separate computation needed
        # here. The RELIC Score (border colour) is computed independently
        # from the same metrics dict, since composite_authenticity is no
        # longer one of the spoke values at all.
        summary_metrics = dataclasses.asdict(summary)
        spoke_values = data.get("spoke_values")
        if spoke_values is None:
            spoke_values = metrics_to_values(summary_metrics)
        spoke_values = list(spoke_values)
        relic_score = relic_score_from_metrics(summary_metrics)
        spoke_names = list(SPOKE_NAMES[:len(spoke_values)])
        identity_idx = spoke_names.index("Identity") if "Identity" in spoke_names else None
        spoke_labels = [
            f"{summary.mean_pident:.1f}%" if i == identity_idx
            else ("N/A" if _is_na(v) else f"{v:.2f}")
            for i, v in enumerate(spoke_values)
        ]
        _render_spoke_panel(ax_spoke, spoke_names, spoke_values, relic_score=relic_score, value_labels=spoke_labels)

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
) -> Dict[str, List[str]]:
    """Select the top-N taxa (plus any Tier A/B assembly candidates, see
    select_top_taxa()), compute damage + FLD data for each, and write a
    multi-page PDF (always) plus one PNG per page (if write_png).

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

    # Recommended-reference/assembly-tier annotation for the coverage panel,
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

    rows_data = []
    for s in top_taxa:
        row = taxon_damage_and_fld(assignments, s.sample_id, s.taxid, n_pos=n_pos)
        row["coverage"] = taxon_coverage_profile(assignments, s.sample_id, s.taxid)
        row["spoke_values"] = metrics_to_values(dataclasses.asdict(s))
        row["assembly_note"] = assembly_notes_by_taxid.get(s.taxid, "")
        rows_data.append((s, row))

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    pdf_path = outdir / f"{prefix}_damage_plots.pdf"

    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.backends.backend_pdf import PdfPages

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
    with PdfPages(str(pdf_path)) as pdf:
        for kind, payload in page_plan:
            if kind == "kingdom_divider":
                fig = _render_section_divider_page(kingdom=payload)
                pdf.savefig(fig)
                plt.close(fig)
                continue
            if kind == "phylum_divider":
                fig = _render_section_divider_page(phylum=payload)
                pdf.savefig(fig)
                plt.close(fig)
                continue

            data_page_i += 1
            page_rows = payload
            page_title = (
                f"{prefix} — top authenticated taxa ({data_page_i}/{n_pages})"
                if n_pages > 1 else f"{prefix} — top authenticated taxa"
            )
            fig = render_damage_fld_page(page_rows, page_title, damage_ymax=damage_ymax)
            pdf.savefig(fig)
            if write_png:
                png_path = outdir / f"{prefix}_damage_plots_page{data_page_i:02d}.png"
                fig.savefig(str(png_path), dpi=200)
                png_paths.append(str(png_path))
            plt.close(fig)

    return {"pdf": [str(pdf_path)], "png": png_paths}
