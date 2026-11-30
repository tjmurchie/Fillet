"""W34: render every heatmap variant (analysis heatmap with tier strip, correlation matrix, community heatmap,
plot.heatmap CLI) to a themed Figure and measure text overlaps. Shared by tests/test_w34_heatmap_layout.py and the
proof script R/W34/scripts/render_proofs.py."""
from __future__ import annotations

LONG = "Rhododendron groenlandicum subsp. very long taxon name for layout"
NAMES = ["Mammuthus primigenius", "Bison priscus", "Salix", "Betula nana", LONG, "Picea", "Rangifer tarandus",
         "Ovis dalli", "Equus", "Poaceae"]


def _nodes(names=NAMES, samples=("S1", "S2", "S3")):
    out = []
    for i, nm in enumerate(names):
        by = {s: {"hard_reads": 10 * (i + 1) + k, "weighted_reads": 10 * (i + 1) + k, "mean_damage_score": 0.05 * k}
              for k, s in enumerate(samples)}
        out.append({"taxid": str(10 + i), "name": nm, "rank": "species", "children": [],
                    "metrics": {"authenticity_tier": 1 + i % 6, "hard_reads": 10 * (i + 1),
                                "cumulative_hard_reads": 10 * (i + 1), "by_sample": by}})
    return out


def analysis_panel(chart, names=NAMES, samples=("S1", "S2", "S3")):
    from fillet.gui.analysis_panel import AnalysisPanel
    p = AnalysisPanel()
    p._get_active = lambda: (_nodes(names, samples), list(samples),
                             {s: c for s, c in zip(samples, ("#3498e0", "#e08028", "#50b840"))})
    p._current_chart = chart
    return p


def analysis_figure(chart, theme, names=NAMES, samples=("S1", "S2", "S3")):
    return analysis_panel(chart, names, samples)._render_export_figure(theme)


def community_figure(theme, names=NAMES, samples=("S1", "S2", "S3")):
    import numpy as np
    from fillet.gui import community_panel as cp
    panel = cp.CommunityAnalysisPanel()
    slot = panel._slots[0]
    mat = np.arange(len(names) * len(samples), dtype=float).reshape(len(names), len(samples)) + 1
    slot.set_data(list(names), mat, list(samples), {s: "g" for s in samples}, {"g": "#4e79a7"}, {"g": "o"},
                  [], {})
    slot._chart = "Heatmap"
    return slot.render_export_figure(theme)


def plot_cli_figure(theme, names=NAMES, samples=("S1", "S2", "S3")):
    import matplotlib
    matplotlib.use("Agg")
    from fillet import plot as fp
    from fillet.export_theme import apply_export_theme
    rows = []
    for i, nm in enumerate(names):
        for k, s in enumerate(samples):
            rows.append({"name": nm, "sample_id": s, "rank": "species", "cumulative_hard_reads": str(10 * (i + 1) + k)})
    fig = fp.heatmap(rows, top_n=len(names), min_reads=1, figsize=(8, 6))
    if theme == "dark":
        apply_export_theme(fig, "dark")
    return fig


def all_axes(fig):
    return list(fig.axes) + [c for a in fig.axes for c in a.child_axes]


def tier_strip(fig):
    """The tier-strip axes of an analysis heatmap figure (an inset of the heatmap axes), or None."""
    for a in all_axes(fig):
        if a.patches and a.get_xlim() == (0.0, 1.0):
            return a
    return None


def _bbox(t, r):
    return t.get_window_extent(r)


def overlaps(fig):
    """List of (what, text_a, text_b) for overlapping visible text boxes among tick labels / axis labels / titles, and
    tick labels that intrude into an axes that is not their own (the tier strip or the colour bar)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    items = []
    for ax in all_axes(fig):
        for kind, labs in (("ytick", ax.get_yticklabels()), ("xtick", ax.get_xticklabels())):
            for t in labs:
                if t.get_visible() and t.get_text().strip():
                    items.append((ax, kind, t))
        for kind, t in (("xlabel", ax.xaxis.label), ("ylabel", ax.yaxis.label), ("title", ax.title)):
            if t.get_visible() and t.get_text().strip():
                items.append((ax, kind, t))
    bad = []
    for i in range(len(items)):
        ai, ki, ti = items[i]
        bi = _bbox(ti, r)
        for j in range(i + 1, len(items)):
            aj, kj, tj = items[j]
            if ki == "xtick" and kj == "xtick":
                continue            # rotated sample labels overlap their own boxes by construction
            if bi.overlaps(_bbox(tj, r)):
                bad.append(("text-text", ti.get_text(), tj.get_text()))
    # y tick labels (of any axes) must not intrude into another axes' patch area
    for ax, kind, t in items:
        if kind != "ytick":
            continue
        bt = _bbox(t, r)
        own = ax.get_window_extent(r)
        if bt.x1 > own.x0 + 0.5 and bt.x0 < own.x1 and bt.y1 > own.y0 and bt.y0 < own.y1:
            bad.append(("label-in-own-axes", t.get_text(), ""))
        for other in all_axes(fig):
            if other is ax:
                continue
            bo = other.get_window_extent(r)
            if bt.x1 > bo.x0 + 0.5 and bt.x0 < bo.x1 - 0.5 and bt.y1 > bo.y0 and bt.y0 < bo.y1:
                bad.append(("label-in-axes", t.get_text(), "axes@%.0f" % bo.x0))
        fb = fig.bbox
        if bt.x0 < fb.x0 - 0.5 or bt.x1 > fb.x1 + 0.5:
            bad.append(("label-off-figure", t.get_text(), ""))
    return bad
