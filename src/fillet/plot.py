"""Publication-quality plots for Fillet taxon summaries.

Supports bar, stacked bar, bubble, heatmap, and stratigraphic plots.
All functions accept a list of TaxonSummary or a pre-loaded DataFrame,
and return a matplotlib Figure that can be saved as PNG or SVG.

CLI entry point: ``fillet plot``
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import csv

# Matplotlib import is deferred inside functions so that importing this module
# does not fail on headless systems before plot functions are actually called.


# ---------------------------------------------------------------------------
# Data loading helpers
# ---------------------------------------------------------------------------

def load_taxon_summary_tsv(path: str | Path) -> List[Dict[str, str]]:
    """Load a taxon_summary.tsv produced by ``fillet classify``."""
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def pivot_for_plot(
    rows: List[Dict[str, str]],
    *,
    metric: str = "cumulative_hard_reads",
    rank_filter: Optional[str] = None,
    min_reads: int = 1,
    taxa: Optional[Sequence[str]] = None,
    samples: Optional[Sequence[str]] = None,
    top_n: int = 20,
) -> Tuple["Any", List[str], List[str]]:
    """Return (DataFrame, taxa_list, sample_list) pivoted for plotting.

    Parameters
    ----------
    rows : taxon_summary rows (dicts).
    metric : column to use as value; default ``cumulative_hard_reads``.
    rank_filter : if set, only include rows where ``rank == rank_filter``.
    min_reads : exclude taxa below this cumulative read count.
    taxa : explicit list of taxa names to include (overrides top_n).
    samples : explicit list of sample IDs (ordered).
    top_n : number of top taxa to show when ``taxa`` is not supplied.
    """
    import pandas as pd  # type: ignore

    df = pd.DataFrame(rows)
    if df.empty:
        return df, [], []

    if rank_filter:
        df = df[df["rank"] == rank_filter]

    df[metric] = pd.to_numeric(df[metric], errors="coerce").fillna(0)

    # Restrict to the selected samples BEFORE the min_reads/top_n totals below
    # are computed -- otherwise a taxon could pass min_reads (or rank in
    # top_n) using reads from a sample the caller explicitly excluded via
    # `samples=`, then show up with a misleadingly small count for the
    # samples actually being plotted.
    all_samples = samples or sorted(df["sample_id"].unique())
    df = df[df["sample_id"].isin(all_samples)]

    if min_reads > 0:
        totals = df.groupby("name")[metric].sum()
        keep = totals[totals >= min_reads].index
        df = df[df["name"].isin(keep)]

    if taxa:
        all_taxa = list(taxa)
    else:
        top = df.groupby("name")[metric].sum().nlargest(top_n).index
        all_taxa = list(top)

    pivot = df[df["name"].isin(all_taxa)].pivot_table(
        index="name", columns="sample_id", values=metric, aggfunc="sum", fill_value=0
    ).reindex(columns=all_samples, fill_value=0)

    return pivot, list(pivot.index), all_samples


# ---------------------------------------------------------------------------
# Colour helpers
# ---------------------------------------------------------------------------

def _palette(n: int) -> List[str]:
    import matplotlib.pyplot as plt  # type: ignore
    cmap = plt.get_cmap("tab20" if n > 10 else "tab10")
    return [cmap(i / max(n - 1, 1)) for i in range(n)]


# ---------------------------------------------------------------------------
# Bar chart
# ---------------------------------------------------------------------------

def bar_chart(
    rows: List[Dict[str, str]],
    *,
    metric: str = "cumulative_hard_reads",
    rank_filter: Optional[str] = None,
    min_reads: int = 1,
    top_n: int = 20,
    taxa: Optional[Sequence[str]] = None,
    samples: Optional[Sequence[str]] = None,
    title: str = "Read counts by taxon",
    figsize: Tuple[float, float] = (12, 6),
    normalize: bool = False,
) -> "Any":
    """Grouped bar chart: one bar group per taxon, one bar per sample."""
    import matplotlib.pyplot as plt
    import numpy as np

    pivot, taxa_list, sample_list = pivot_for_plot(
        rows, metric=metric, rank_filter=rank_filter, min_reads=min_reads,
        top_n=top_n, taxa=taxa, samples=samples,
    )
    if pivot.empty:
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes)
        return fig

    if normalize:
        pivot = pivot.div(pivot.sum(axis=0) + 1e-9, axis=1)

    n_taxa = len(taxa_list)
    n_samples = len(sample_list)
    x = np.arange(n_taxa)
    width = 0.8 / max(n_samples, 1)
    colors = _palette(n_samples)

    fig, ax = plt.subplots(figsize=figsize)
    for i, sid in enumerate(sample_list):
        vals = [pivot.loc[t, sid] if t in pivot.index else 0 for t in taxa_list]
        ax.bar(x + i * width - (n_samples - 1) * width / 2, vals, width * 0.9,
               label=sid, color=colors[i])

    ax.set_xticks(x)
    ax.set_xticklabels(taxa_list, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("Reads / million" if normalize else metric.replace("_", " ").title())
    ax.set_title(title)
    if n_samples > 1:
        ax.legend(fontsize=8, ncol=min(4, n_samples))
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Stacked bar chart
# ---------------------------------------------------------------------------

def stacked_bar_chart(
    rows: List[Dict[str, str]],
    *,
    metric: str = "cumulative_hard_reads",
    rank_filter: Optional[str] = None,
    min_reads: int = 1,
    top_n: int = 20,
    taxa: Optional[Sequence[str]] = None,
    samples: Optional[Sequence[str]] = None,
    title: str = "Read composition by sample",
    figsize: Tuple[float, float] = (10, 6),
    normalize: bool = False,
) -> "Any":
    """Stacked bar chart: one bar per sample, taxa stacked."""
    import matplotlib.pyplot as plt
    import numpy as np

    pivot, taxa_list, sample_list = pivot_for_plot(
        rows, metric=metric, rank_filter=rank_filter, min_reads=min_reads,
        top_n=top_n, taxa=taxa, samples=samples,
    )
    if pivot.empty:
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes)
        return fig

    if normalize:
        col_totals = pivot.sum(axis=0)
        pivot = pivot.div(col_totals + 1e-9, axis=1) * 100

    colors = _palette(len(taxa_list))
    x = np.arange(len(sample_list))
    fig, ax = plt.subplots(figsize=figsize)
    bottoms = np.zeros(len(sample_list))
    for i, taxon in enumerate(taxa_list):
        vals = [pivot.loc[taxon, sid] if taxon in pivot.index and sid in pivot.columns else 0
                for sid in sample_list]
        ax.bar(x, vals, bottom=bottoms, label=taxon, color=colors[i])
        bottoms += np.array(vals, dtype=float)

    ax.set_xticks(x)
    ax.set_xticklabels(sample_list, rotation=45, ha="right", fontsize=9)
    ax.set_ylabel("% composition" if normalize else metric.replace("_", " ").title())
    ax.set_title(title)
    ax.legend(fontsize=7, ncol=2, loc="upper right", bbox_to_anchor=(1.18, 1))
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Bubble plot (taxon × sample matrix)
# ---------------------------------------------------------------------------

def bubble_plot(
    rows: List[Dict[str, str]],
    *,
    metric: str = "cumulative_hard_reads",
    rank_filter: Optional[str] = None,
    min_reads: int = 1,
    top_n: int = 30,
    taxa: Optional[Sequence[str]] = None,
    samples: Optional[Sequence[str]] = None,
    title: str = "Taxon × sample bubble plot",
    figsize: Tuple[float, float] = (10, 8),
    max_bubble_size: float = 1500,
) -> "Any":
    """Bubble plot: taxa as rows, samples as columns; bubble size = read count."""
    import matplotlib.pyplot as plt

    pivot, taxa_list, sample_list = pivot_for_plot(
        rows, metric=metric, rank_filter=rank_filter, min_reads=min_reads,
        top_n=top_n, taxa=taxa, samples=samples,
    )
    if pivot.empty:
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes)
        return fig

    fig, ax = plt.subplots(figsize=figsize)
    flat_max = max(pivot.values.max(), 1)
    for i, taxon in enumerate(taxa_list):
        for j, sid in enumerate(sample_list):
            val = pivot.loc[taxon, sid] if taxon in pivot.index and sid in pivot.columns else 0
            if val > 0:
                size = (val / flat_max) * max_bubble_size
                ax.scatter(j, i, s=size, alpha=0.6, color="#2196F3")
                if size > 80:
                    ax.text(j, i, f"{int(val):,}", ha="center", va="center",
                            fontsize=6, color="white", fontweight="bold")

    ax.set_xticks(range(len(sample_list)))
    ax.set_xticklabels(sample_list, rotation=45, ha="right", fontsize=9)
    ax.set_yticks(range(len(taxa_list)))
    ax.set_yticklabels(taxa_list, fontsize=8)
    ax.set_title(title)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Heatmap
# ---------------------------------------------------------------------------

def heatmap(
    rows: List[Dict[str, str]],
    *,
    metric: str = "cumulative_hard_reads",
    rank_filter: Optional[str] = None,
    min_reads: int = 1,
    top_n: int = 30,
    taxa: Optional[Sequence[str]] = None,
    samples: Optional[Sequence[str]] = None,
    title: str = "Taxon abundance heatmap",
    figsize: Tuple[float, float] = (10, 8),
    log_scale: bool = True,
    colormap: str = "YlOrRd",
) -> "Any":
    """Heatmap: taxa × samples, colour = log read count."""
    import matplotlib.pyplot as plt
    import numpy as np

    pivot, taxa_list, sample_list = pivot_for_plot(
        rows, metric=metric, rank_filter=rank_filter, min_reads=min_reads,
        top_n=top_n, taxa=taxa, samples=samples,
    )
    if pivot.empty:
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes)
        return fig

    data = pivot.values.astype(float)
    if log_scale:
        data = np.log10(data + 1)

    fig, ax = plt.subplots(figsize=figsize)
    from .figure_export import vector_matrix
    im = vector_matrix(ax, data, cmap=colormap)  # vector cells, not an embedded bitmap
    ax.set_xticks(range(len(sample_list)))
    from .figure_export import heatmap_label
    ax.set_xticklabels([heatmap_label(s_, 24) for s_ in sample_list], rotation=45, ha="right", fontsize=9)
    ax.set_yticks(range(len(taxa_list)))
    ax.set_yticklabels([heatmap_label(t_, 40) for t_ in taxa_list], fontsize=8)
    cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.04)
    cbar.set_label("log₁₀(reads + 1)" if log_scale else metric.replace("_", " ").title(), fontsize=8)
    ax.set_title(title)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Stratigraphic / temporal plot (Item 6)
# ---------------------------------------------------------------------------

def stratigraphic_plot(
    rows: List[Dict[str, str]],
    *,
    metric: str = "cumulative_hard_reads",
    rank_filter: Optional[str] = None,
    min_reads: int = 1,
    top_n: int = 15,
    taxa: Optional[Sequence[str]] = None,
    samples: Optional[Sequence[str]] = None,
    depth_col: str = "depth_cm",
    age_col: str = "age_BP",
    use_age: bool = False,
    title: str = "Stratigraphic abundance",
    figsize: Tuple[float, float] = (14, 8),
    normalize: bool = False,
) -> "Any":
    """Horizontal bar chart ordered by depth/age, suitable for sediment cores.

    ``rows`` must include ``depth_cm`` or ``age_BP`` per sample.
    These are typically added to the taxon_summary from batch metadata columns.
    """
    import matplotlib.pyplot as plt
    import numpy as np

    pivot, taxa_list, sample_list = pivot_for_plot(
        rows, metric=metric, rank_filter=rank_filter, min_reads=min_reads,
        top_n=top_n, taxa=taxa, samples=samples,
    )

    if pivot.empty:
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes)
        return fig

    # Build depth/age index from rows
    depth_key = age_col if use_age else depth_col
    sample_depth: Dict[str, float] = {}
    for r in rows:
        sid = r.get("sample_id", "")
        val = r.get(depth_key)
        if sid and val:
            try:
                sample_depth[sid] = float(val)
            except (ValueError, TypeError):
                pass

    # Assign depths to samples (fallback: 0-indexed order)
    depths = [sample_depth.get(sid, i) for i, sid in enumerate(sample_list)]
    sort_order = np.argsort(depths)[::-1]  # deepest (oldest) at bottom
    sorted_samples = [sample_list[i] for i in sort_order]
    sorted_depths = [depths[i] for i in sort_order]

    if normalize:
        col_totals = pivot.sum(axis=0)
        pivot = pivot.div(col_totals + 1e-9, axis=1) * 100

    colors = _palette(len(taxa_list))
    y = np.arange(len(sorted_samples))

    fig, ax = plt.subplots(figsize=figsize)
    lefts = np.zeros(len(sorted_samples))
    for i, taxon in enumerate(taxa_list):
        vals = np.array([
            pivot.loc[taxon, sid] if taxon in pivot.index and sid in pivot.columns else 0
            for sid in sorted_samples
        ], dtype=float)
        ax.barh(y, vals, left=lefts, height=0.8, label=taxon, color=colors[i], alpha=0.85)
        lefts += vals

    ax.set_yticks(y)
    depth_labels = [f"{sid}\n({d:.0f} {'BP' if use_age else 'cm'})"
                    if sid in sample_depth else sid
                    for sid, d in zip(sorted_samples, sorted_depths)]
    ax.set_yticklabels(depth_labels, fontsize=8)
    ax.set_xlabel("% composition" if normalize else metric.replace("_", " ").title())
    ax.set_ylabel("Age (cal BP)" if use_age else "Depth (cm)")
    ax.set_title(title)
    ax.legend(fontsize=7, ncol=2, loc="lower right")
    ax.invert_yaxis()  # oldest at bottom
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Climate / isotope overlay on stratigraphic plot (Item 7)
# ---------------------------------------------------------------------------

def load_climate_series(path: str | Path) -> List[Dict[str, str]]:
    """Load a user-supplied climate/isotope CSV/TSV with age_BP (or depth_cm) and value columns."""
    with open(path, "r", encoding="utf-8", newline="") as fh:
        delim = "\t" if str(path).endswith((".tsv", ".tab")) else ","
        return list(csv.DictReader(fh, delimiter=delim))


def _age_to_yindex(ages: "Any", sorted_depths: List[float], y: "Any") -> "Any":
    """Map real depth/age values onto the taxa panel's discrete y=0..N-1 index
    positions via linear interpolation against the (sorted_depths, y) sample
    anchors.

    ax_taxa's bars are drawn at integer index positions (one per sample row),
    with the real depth/age value shown only as a tick label -- never as the
    bar's actual y-DATA-coordinate. Any panel sharing ax_taxa's y-axis (climate
    overlays, radiocarbon dates, MIS shading) must therefore plot in this same
    index space, not in raw age/depth units, or its data silently renders on
    a completely different scale (thousands of years vs. a handful of integer
    rows) and the shared axis autoscales to whichever data dominates -- which
    can make the taxa bars collapse to an invisible sliver.
    """
    import numpy as np
    sorted_depths = np.asarray(sorted_depths, dtype=float)
    y = np.asarray(y, dtype=float)
    order = np.argsort(sorted_depths)
    return np.interp(ages, sorted_depths[order], y[order])


def _build_strat_taxa_panel(
    ax: "Any",
    rows: List[Dict[str, str]],
    pivot: "Any",
    taxa_list: List[str],
    sorted_samples: List[str],
    sorted_depths: List[float],
    sample_depth: Dict[str, float],
    mis_boundaries: Optional[List] = None,
    use_age: bool = False,
    normalize: bool = False,
    metric: str = "cumulative_hard_reads",
) -> None:
    """Draw taxa bars onto ax; optionally shade MIS zones."""
    import numpy as np

    colors = _palette(len(taxa_list))
    y = np.arange(len(sorted_samples))
    lefts = np.zeros(len(sorted_samples))
    for i, taxon in enumerate(taxa_list):
        vals = np.array([
            pivot.loc[taxon, sid] if taxon in pivot.index and sid in pivot.columns else 0
            for sid in sorted_samples
        ], dtype=float)
        ax.barh(y, vals, left=lefts, height=0.8, label=taxon, color=colors[i], alpha=0.85)
        lefts += vals

    ax.set_yticks(y)
    depth_labels = [
        f"{sid}\n({d:.0f} {'BP' if use_age else 'cm'})" if sid in sample_depth else sid
        for sid, d in zip(sorted_samples, sorted_depths)
    ]
    ax.set_yticklabels(depth_labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("% composition" if normalize else metric.replace("_", " ").title(), fontsize=9)
    ax.set_ylabel("Age (cal BP)" if use_age else "Depth (cm)", fontsize=9)
    ax.legend(fontsize=7, ncol=2, loc="lower right")

    if mis_boundaries and sorted_depths:
        _shade_mis_on_ax(ax, mis_boundaries, sorted_depths, y, min(sorted_depths), max(sorted_depths))


def _shade_mis_on_ax(
    ax: "Any",
    mis_boundaries: List,
    sorted_depths: List[float],
    y: "Any",
    age_min: float,
    age_max: float,
) -> None:
    """Draw alternating shaded MIS bands on ax.

    ax's y-axis is always the taxa panel's discrete index space (0..N-1) --
    every panel that shares ax_taxa's y-axis (this one included) must plot in
    that same space, so MIS boundary ages are converted via _age_to_yindex
    before drawing. (Previously this function had a "y_is_index" toggle whose
    two branches were byte-identical dead code -- it never actually performed
    an age->index conversion, which silently misplaced these shaded bands
    whenever they were drawn on ax_taxa's index-space axis.)
    """
    MIS_COLORS = ["#E3F2FD", "#FFF8E1"]   # alternating pale blue / pale yellow
    for i in range(len(mis_boundaries) - 1):
        b0 = mis_boundaries[i]
        b1 = mis_boundaries[i + 1]
        a0 = b0.age_BP
        a1 = b1.age_BP
        if a1 < age_min or a0 > age_max:
            continue
        clipped_lo = max(a0, age_min)
        clipped_hi = min(a1, age_max)
        y_lo, y_hi = _age_to_yindex([clipped_lo, clipped_hi], sorted_depths, y)
        color = MIS_COLORS[i % 2]
        ax.axhspan(min(y_lo, y_hi), max(y_lo, y_hi), alpha=0.12, color=color, zorder=0)
        mid = (y_lo + y_hi) / 2
        label = f"MIS {b0.label.split('/')[0]}"
        ax.text(
            1.01, mid, label, transform=ax.get_yaxis_transform(),
            fontsize=6, va="center", color="#5D4037", clip_on=False,
        )


def _draw_14c_panel(
    ax: "Any",
    dates: List,
    sorted_depths: List[float],
    y: "Any",
    age_min: float,
    age_max: float,
) -> None:
    """Draw pre-calibrated radiocarbon dates onto ax as horizontal error bars.

    Each date is plotted at its median_BP on the y-axis (shared with the taxa
    panel).  Two sets of caps are drawn:
      - Thin outer bar  = 95% HPD interval
      - Thick inner bar = 68% HPD interval
    A filled diamond marks the median.

    Parameters
    ----------
    ax : axes sharing ax_taxa's index-space (0..N-1) y-axis.
    dates : list of :class:`~fillet.paleoclimate.RadiocarbonDate` objects.
    sorted_depths, y : sample anchor points for converting each date's real
        age (median_BP/lo95/hi95/lo68/hi68) into that same index space via
        _age_to_yindex -- ax_taxa's y-axis is index-based, not real-age-based,
        so these must be converted, not plotted as raw age values.
    age_min, age_max : the visible age range for clipping.
    """

    C_95 = "#546e7a"    # steel blue-grey for 95% bar
    C_68 = "#0d47a1"    # dark blue for 68% bar
    C_MED = "#e65100"   # orange diamond for median

    # x positions: stack dates left-to-right at unit x increments
    x_positions = list(range(len(dates)))
    ax.set_xlim(-0.5, max(len(dates) - 0.5, 0.5))

    for x, d in zip(x_positions, dates):
        med = d.median_BP
        # Skip if median is well outside the visible range
        if med < age_min - 0.3 * (age_max - age_min):
            continue
        if med > age_max + 0.3 * (age_max - age_min):
            continue

        y_med, y_lo95, y_hi95, y_lo68, y_hi68 = _age_to_yindex(
            [med, d.lo95, d.hi95, d.lo68, d.hi68], sorted_depths, y
        )

        # 95% bar (thin)
        ax.plot([x, x], [y_lo95, y_hi95], color=C_95, linewidth=1.0, zorder=2)
        ax.plot([x - 0.15, x + 0.15], [y_lo95, y_lo95], color=C_95, linewidth=1.0, zorder=2)
        ax.plot([x - 0.15, x + 0.15], [y_hi95, y_hi95], color=C_95, linewidth=1.0, zorder=2)

        # 68% bar (thick)
        ax.plot([x, x], [y_lo68, y_hi68], color=C_68, linewidth=2.5, zorder=3)
        ax.plot([x - 0.18, x + 0.18], [y_lo68, y_lo68], color=C_68, linewidth=2.0, zorder=3)
        ax.plot([x - 0.18, x + 0.18], [y_hi68, y_hi68], color=C_68, linewidth=2.0, zorder=3)

        # Median diamond
        ax.scatter([x], [y_med], marker="D", s=28, color=C_MED, zorder=4)

        # Label (rotated, at median)
        ax.text(
            x, y_med, f"  {d.name}", ha="left", va="center",
            fontsize=5, color="#555555", rotation=0, clip_on=True,   # dark grey: legible on the white page
        )

    ax.set_xlabel("¹⁴C dates\n(cal BP)", fontsize=7)
    ax.set_xticks(x_positions)
    ax.set_xticklabels([d.name for d in dates], rotation=70, ha="right", fontsize=5)
    ax.yaxis.set_visible(False)
    ax.tick_params(axis="x", labelsize=5)


def stratigraphic_with_paleoclimate(
    rows: List[Dict[str, str]],
    *,
    metric: str = "cumulative_hard_reads",
    rank_filter: Optional[str] = None,
    min_reads: int = 1,
    top_n: int = 15,
    taxa: Optional[Sequence[str]] = None,
    samples: Optional[Sequence[str]] = None,
    depth_col: str = "depth_cm",
    age_col: str = "age_BP",
    use_age: bool = True,
    normalize: bool = False,
    # Bundled overlays (selectable)
    show_lr04: bool = False,
    show_gisp2_b: bool = False,
    show_gisp2_d: bool = False,
    show_mis: bool = False,
    # Radiocarbon date overlay
    radiocarbon_dates: Optional[List] = None,
    # User-supplied extra climate series
    extra_series: Optional[List] = None,
    # Custom user zone boundaries (deprecated — use show_mis for bundled MIS)
    zone_boundaries: Optional[List[Dict[str, Any]]] = None,
    title: str = "Stratigraphic abundance with paleoclimate overlays",
    figsize: Optional[Tuple[float, float]] = None,
) -> "Any":
    """Stratigraphic taxa chart with optional bundled and user-supplied climate overlays.

    Each selected climate series appears as its own right-hand panel sharing
    the y-axis (age cal BP). MIS stage boundaries are shaded across all panels.

    Parameters
    ----------
    show_lr04          : overlay LR04 benthic δ¹⁸O (Lisiecki & Raymo 2005).
    show_gisp2_b       : overlay GISP2 B-core annual accumulation (Meese et al. 1997).
    show_gisp2_d       : overlay GISP2 D-core depth–age curve (Meese et al. 1997).
    show_mis           : shade MIS stage bands on all panels.
    radiocarbon_dates  : list of :class:`~fillet.paleoclimate.RadiocarbonDate` objects;
                         adds a ¹⁴C error-bar panel to the right.
    extra_series       : additional ``ClimateSeries`` objects to append.
    """
    import matplotlib.pyplot as plt
    import matplotlib.gridspec as gridspec
    import numpy as np
    from .paleoclimate import (
        load_lr04, load_gisp2_b, load_gisp2_d,
        load_mis_boundaries, ClimateSeries,
    )

    # ── Collect active climate series ─────────────────────────────────────────
    active: list[ClimateSeries] = []
    if show_lr04:
        active.append(load_lr04())
    if show_gisp2_b:
        active.append(load_gisp2_b())
    if show_gisp2_d:
        active.append(load_gisp2_d())
    if extra_series:
        active.extend(extra_series)

    mis_bounds = load_mis_boundaries() if show_mis else []
    has_14c = bool(radiocarbon_dates)

    # ── Layout ────────────────────────────────────────────────────────────────
    n_climate = len(active)
    n_14c = 1 if has_14c else 0
    n_panels = 1 + n_climate + n_14c
    if figsize is None:
        figsize = (9 + 2.5 * n_climate + 2.0 * n_14c, 8)
    width_ratios = [3] + [1] * n_climate + ([1] * n_14c)

    fig = plt.figure(figsize=figsize)
    gs = gridspec.GridSpec(1, n_panels, width_ratios=width_ratios, wspace=0.07)
    ax_taxa = fig.add_subplot(gs[0])

    # ── Taxon data ────────────────────────────────────────────────────────────
    pivot, taxa_list, sample_list = pivot_for_plot(
        rows, metric=metric, rank_filter=rank_filter, min_reads=min_reads,
        top_n=top_n, taxa=taxa, samples=samples,
    )

    if pivot.empty:
        ax_taxa.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax_taxa.transAxes)
        fig.tight_layout()
        return fig

    depth_key = age_col if use_age else depth_col
    sample_depth: Dict[str, float] = {}
    for r in rows:
        sid = r.get("sample_id", "")
        val = r.get(depth_key)
        if sid and val:
            try:
                sample_depth[sid] = float(val)
            except (ValueError, TypeError):
                pass

    depths = [sample_depth.get(sid, i) for i, sid in enumerate(sample_list)]
    sort_order = np.argsort(depths)[::-1]
    sorted_samples = [sample_list[i] for i in sort_order]
    sorted_depths = [depths[i] for i in sort_order]

    if normalize:
        col_totals = pivot.sum(axis=0)
        pivot = pivot.div(col_totals + 1e-9, axis=1) * 100

    # ax_taxa's y-axis is always this discrete index space (0..N-1), never raw
    # age/depth units -- every panel below that shares ax_taxa's y-axis must
    # convert real ages into this space via _age_to_yindex before plotting.
    y = np.arange(len(sorted_samples))

    # ── Taxa panel ────────────────────────────────────────────────────────────
    _build_strat_taxa_panel(
        ax_taxa, rows, pivot, taxa_list, sorted_samples, sorted_depths, sample_depth,
        mis_boundaries=mis_bounds if show_mis else None,
        use_age=use_age, normalize=normalize, metric=metric,
    )
    ax_taxa.set_title(title, fontsize=10)

    # ── Climate panels ────────────────────────────────────────────────────────
    age_range_min = min(sorted_depths)
    age_range_max = max(sorted_depths)

    for panel_idx, series in enumerate(active, start=1):
        ax_c = fig.add_subplot(gs[panel_idx], sharey=ax_taxa)

        # Subset to the sample age range with padding
        sub = series.subset(age_range_min, age_range_max, pad=0.05)

        if len(sub.ages_BP) > 1:
            y_series = _age_to_yindex(sub.ages_BP, sorted_depths, y)
            ax_c.plot(sub.values, y_series,
                      color=series.color, linewidth=1.2, linestyle=series.linestyle)
            ax_c.fill_betweenx(y_series, sub.values, alpha=0.08, color=series.color)

        ax_c.set_xlabel(f"{series.label}\n({series.units})", fontsize=7)
        ax_c.yaxis.set_visible(False)

        # MIS shading on climate panels too
        if show_mis and mis_bounds:
            _shade_mis_on_ax(ax_c, mis_bounds, sorted_depths, y, age_range_min, age_range_max)

        # Flip δ¹⁸O so lighter (warmer) is right (conventional)
        if series.key == "lr04":
            ax_c.invert_xaxis()
            ax_c.set_xlabel(f"{series.label}\n({series.units}) →colder", fontsize=7)

    # ── ¹⁴C date panel ───────────────────────────────────────────────────────
    if has_14c:
        ax_14c = fig.add_subplot(gs[1 + n_climate], sharey=ax_taxa)
        _draw_14c_panel(ax_14c, radiocarbon_dates, sorted_depths, y, age_range_min, age_range_max)
        if show_mis and mis_bounds:
            _shade_mis_on_ax(ax_14c, mis_bounds, sorted_depths, y, age_range_min, age_range_max)

    # Legacy zone_boundaries support
    if zone_boundaries and not show_mis:
        for zone in zone_boundaries:
            z_start = float(zone.get("start", 0))
            z_end = float(zone.get("end", 0))
            y_start, y_end = _age_to_yindex([z_start, z_end], sorted_depths, y)
            ax_taxa.axhspan(min(y_start, y_end), max(y_start, y_end), alpha=0.08, color="grey", zorder=0)
            ax_taxa.text(
                0.01, (y_start + y_end) / 2, zone.get("label", ""),
                transform=ax_taxa.get_yaxis_transform(), fontsize=7, va="center", color="grey",
            )

    fig.tight_layout()
    return fig


def stratigraphic_with_climate(
    rows: List[Dict[str, str]],
    climate_series: Optional[List[Dict[str, str]]] = None,
    *,
    metric: str = "cumulative_hard_reads",
    rank_filter: Optional[str] = None,
    min_reads: int = 1,
    top_n: int = 15,
    taxa: Optional[Sequence[str]] = None,
    samples: Optional[Sequence[str]] = None,
    depth_col: str = "depth_cm",
    age_col: str = "age_BP",
    use_age: bool = False,
    climate_x_col: str = "value",
    climate_depth_col: str = "age_BP",
    climate_label: str = "Climate proxy",
    zone_boundaries: Optional[List[Dict[str, Any]]] = None,
    title: str = "Stratigraphic abundance with climate overlay",
    figsize: Tuple[float, float] = (16, 8),
    normalize: bool = False,
) -> "Any":
    """Legacy two-panel plot: stratigraphic taxa (left) + user CSV climate proxy (right).

    For new code, prefer ``stratigraphic_with_paleoclimate`` which supports the
    bundled LR04, GISP2, and MIS overlay records with checkboxes.
    """
    import matplotlib.pyplot as plt
    import matplotlib.gridspec as gridspec
    import numpy as np

    has_climate = bool(climate_series)
    n_panels = 2 if has_climate else 1
    fig = plt.figure(figsize=figsize)
    gs = gridspec.GridSpec(1, n_panels, width_ratios=[3, 1] if has_climate else [1], wspace=0.05)

    ax_taxa = fig.add_subplot(gs[0])

    pivot, taxa_list, sample_list = pivot_for_plot(
        rows, metric=metric, rank_filter=rank_filter, min_reads=min_reads,
        top_n=top_n, taxa=taxa, samples=samples,
    )

    # Sample age/depth anchors for converting the climate panel's real ages
    # into ax_taxa's index-space y-axis below; stay empty if there's no taxa
    # data to anchor against (pivot.empty), so the climate panel can skip
    # plotting rather than raise on an empty interpolation table.
    sorted_depths: List[float] = []
    y = np.arange(0)

    if not pivot.empty:
        depth_key = age_col if use_age else depth_col
        sample_depth: Dict[str, float] = {}
        for r in rows:
            sid = r.get("sample_id", "")
            val = r.get(depth_key)
            if sid and val:
                try:
                    sample_depth[sid] = float(val)
                except (ValueError, TypeError):
                    pass

        depths = [sample_depth.get(sid, i) for i, sid in enumerate(sample_list)]
        sort_order = np.argsort(depths)[::-1]
        sorted_samples = [sample_list[i] for i in sort_order]
        sorted_depths = [depths[i] for i in sort_order]
        y = np.arange(len(sorted_samples))

        if normalize:
            col_totals = pivot.sum(axis=0)
            pivot = pivot.div(col_totals + 1e-9, axis=1) * 100

        _build_strat_taxa_panel(
            ax_taxa, rows, pivot, taxa_list, sorted_samples, sorted_depths, sample_depth,
            use_age=use_age, normalize=normalize, metric=metric,
        )

    ax_taxa.set_title(title)

    if has_climate and climate_series:
        ax_clim = fig.add_subplot(gs[1], sharey=ax_taxa)
        clim_depths, clim_vals = [], []
        for row in climate_series:
            d = row.get(climate_depth_col)
            v = row.get(climate_x_col)
            if d and v:
                try:
                    clim_depths.append(float(d))
                    clim_vals.append(float(v))
                except (ValueError, TypeError):
                    pass
        # ax_clim shares ax_taxa's index-space (0..N-1) y-axis, not raw age
        # units -- convert via _age_to_yindex, same as the paleoclimate-panel
        # fix above. Skip plotting if there's no taxa data to anchor against
        # (sorted_depths empty, e.g. pivot was empty).
        if clim_depths and len(sorted_depths) > 0:
            y_clim = _age_to_yindex(clim_depths, sorted_depths, y)
            ax_clim.plot(clim_vals, y_clim, "-", color="#1565C0", linewidth=1.5)
        ax_clim.set_xlabel(climate_label, fontsize=8)
        ax_clim.yaxis.set_visible(False)
        ax_clim.invert_yaxis()

    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Damage score distribution (strip/violin)
# ---------------------------------------------------------------------------

def damage_distribution(
    rows: List[Dict[str, str]],
    *,
    top_n: int = 15,
    taxa: Optional[Sequence[str]] = None,
    title: str = "Damage score distribution",
    figsize: Tuple[float, float] = (10, 6),
) -> "Any":
    """Strip plot of mean_damage_score per taxon across samples."""
    import matplotlib.pyplot as plt

    all_taxa = taxa or None
    if all_taxa is None:
        # Pick top_n taxa by mean damage (use rows directly)
        by_taxon: Dict[str, List[float]] = {}
        for r in rows:
            t = r.get("name", "")
            d = r.get("mean_damage_score")
            if t and d:
                try:
                    by_taxon.setdefault(t, []).append(float(d))
                except (ValueError, TypeError):
                    pass
        ranked = sorted(by_taxon, key=lambda t: -sum(by_taxon[t]) / len(by_taxon[t]))
        all_taxa = ranked[:top_n]

    all_taxa_list = list(all_taxa)
    data_by_taxon = {t: [] for t in all_taxa_list}
    for r in rows:
        t = r.get("name", "")
        d = r.get("mean_damage_score")
        if t in data_by_taxon and d:
            try:
                data_by_taxon[t].append(float(d))
            except (ValueError, TypeError):
                pass

    fig, ax = plt.subplots(figsize=figsize)
    for i, taxon in enumerate(all_taxa_list):
        vals = data_by_taxon[taxon]
        if vals:
            ax.scatter([i] * len(vals), vals, alpha=0.7, s=40, color="#E57373")
            ax.plot([i - 0.3, i + 0.3], [sum(vals) / len(vals)] * 2, "k-", lw=2)

    ax.set_xticks(range(len(all_taxa_list)))
    ax.set_xticklabels(all_taxa_list, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("Mean damage score")
    ax.set_title(title)
    ax.axhline(0.02, color="orange", linestyle="--", alpha=0.6, label="2% mean damage (reference line)")
    ax.axhline(0.05, color="red", linestyle="--", alpha=0.6, label="5% mean damage (reference line)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Save helper
# ---------------------------------------------------------------------------

def save_figure(fig: "Any", path: str | Path, dpi: int = 150, export_theme: str = "light") -> None:
    """Save a matplotlib figure to PNG or SVG based on file extension.

    ``export_theme``: 'light' (default; white page, dark ink) or 'dark' (navy page, light ink)."""
    from .figure_export import apply_vector_defaults
    from .export_theme import THEMES, apply_export_theme, normalise_theme
    apply_vector_defaults()  # PDF/SVG: real (Type 42 / <text>) fonts, vector colorbars
    export_theme = normalise_theme(export_theme)
    if export_theme == "dark":
        apply_export_theme(fig, "dark")
    path = Path(path)
    fmt = path.suffix.lstrip(".").lower() or "png"
    fig.savefig(str(path), format=fmt, dpi=dpi if fmt != "svg" else None, bbox_inches="tight",
                facecolor=THEMES[export_theme]["fig_bg"] if export_theme == "dark" else "white")
