"""Authenticity PROFILE plots (W62): many taxa at once, per kingdom, built from the SAME numbers as the spider chart.

Everything here is pure matplotlib / numpy (no Qt) so the Authentication tab, the ``fillet auth-overview`` command and
the end-of-run PDF share one implementation.

Computation sources (nothing is recomputed with a different formula):

* the seven spoke values  -> ``authenticity_spokes.metrics_to_values``
* C and A                 -> ``authenticity_spokes.ca_scores`` (the single shared C/A computation)
* tier                    -> the node's own ``authenticity_tier`` (merged-node rule already applied by ViewerDB.payload)
* posterior colour bands  -> ``posterior_zones`` (the one posterior colour scheme)
* spoke / C / A zones     -> ``authenticity_spokes.zone_for`` with the palette of ``damage_plots.COL_ZONE``
* tier colours            -> ``TIER_COLORS`` below (the same hex values the Authentication tab always used)

Styling is a :class:`PlotStyle` (screen themes follow the app's C_* colours; exports use ``export_theme``: white by
default).  All figure text is real text (Type 42 in PDFs); nothing is rasterised.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from .authenticity_spokes import (
    SPOKE_NAMES, SPOKE_SHORT, C_IDN_RANKS, NAN, TIER_GLYPHS, TIER_SHORT,
    ca_scores, metrics_to_values, is_blank_control_node, zone_for, _best, _flag,
)
from .posterior_zones import (LEGEND_TITLE as POSTERIOR_LEGEND_TITLE, POSTERIOR_BANDS, TIER_PASS_MARK, TIER_PASS_MARK_LABEL, band_label,
                              posterior_hex)

# ── palettes ─────────────────────────────────────────────────────────────────
from .tier_symbols import tier_hex_map as _tier_hex_map  # noqa: E402

TIER_COLORS: Dict[int, str] = _tier_hex_map()   # the unified T1-T6 symbol palette (tier_symbols.py)
UNGRADED_COLOR = "#9aa5b1"
TIER_KEYS: Tuple[int, ...] = (1, 2, 3, 4, 5, 6)
# Same 5-zone palette as damage_plots.COL_ZONE / the spider chart.
COL_ZONE: Dict[str, str] = {"green": "#2ECC71", "yellow_green": "#8BC34A", "yellow": "#F1C40F",
                            "orange": "#E67E22", "red": "#E03838"}
COL_NA = "#7C8A98"

#: (display name, ancestor taxid, colour).  The nearest ancestor in this table decides a taxon's kingdom.
KINGDOMS: Tuple[Tuple[str, Optional[str], str], ...] = (
    ("Animals", "33208", "#e08028"), ("Plants", "33090", "#50b840"), ("Fungi", "4751", "#a0522d"),
    ("Bacteria", "2", "#3498e0"), ("Archaea", "2157", "#9b59b6"), ("Viruses", "10239", "#e03838"),
    ("Protists", "2759", "#17a2a2"), ("Other", None, "#7890a0"),
)
KINGDOM_NAMES: Tuple[str, ...] = tuple(k for k, _t, _c in KINGDOMS)
KINGDOM_COLORS: Dict[str, str] = {k: c for k, _t, c in KINGDOMS}
_KINGDOM_BY_TAXID: Dict[str, str] = {t: k for k, t, _c in KINGDOMS if t}

# Absolute damage / breadth guides: identical to the Authentication tab's single-node plot.
DMG_LOW, DMG_MID, DMG_HIGH = 0.02, 0.05, 0.10
BREADTH_LOW, BREADTH_WELL = 0.05, 0.20

RANK_SPECIES = set(C_IDN_RANKS)

SPOKE_INDEX: Dict[str, int] = {n: i for i, n in enumerate(SPOKE_NAMES)}

MODES = (("selected", "Selected node"), ("top_reads", "Top N by reads"), ("top_clade", "Top N in a clade"),
         ("kingdom", "Entire kingdom"), ("nodes", "Selected nodes"))
MODE_KEYS = tuple(k for k, _l in MODES)
COLOR_BY = (("zone", "Zone"), ("tier", "Evidence tier"), ("kingdom", "Kingdom"))
RANK_FILTERS = (("species", "Species and below"), ("genus", "Genus"), ("all", "All ranks"))
DENSITY = (("none", "No density layer"), ("hexbin", "Hexbin"), ("kde", "Smoothed density"))


def kingdom_of(path: Sequence[str], taxid: str = "") -> str:
    """Kingdom of a taxon: the nearest ancestor (or the taxon itself) in KINGDOMS.  Eukaryota itself and anything
    above it map to 'Other'; other eukaryotes below Eukaryota map to 'Protists'."""
    chain = [str(t) for t in path]
    if taxid:
        chain.append(str(taxid))
    for i, t in enumerate(reversed(chain)):
        k = _KINGDOM_BY_TAXID.get(t)
        if k is None:
            continue
        if t == "2759" and i == 0:
            return "Other"           # the Eukaryota node itself is not a protist
        return k
    return "Other"


# ── data model ───────────────────────────────────────────────────────────────

@dataclass
class AuthPoint:
    taxid: str
    name: str
    rank: str
    kingdom: str
    reads: int
    direct_reads: int
    breadth: float                    # best-reference breadth (NaN = unknown)
    damage: float                     # pooled terminal C->T, first 5 positions (NaN = not measured)
    posterior: float
    c: float
    a: float
    tier: Optional[int]               # 1..5, 6 = flagged (0 is folded into 6), None = ungraded (e.g. blank control)
    spokes: Tuple[float, ...]         # SPOKE_NAMES order; NaN = not applicable
    sample: str = ""
    # W67: coverage descriptors for the x-axis selector of the damage plots (NaN = not available for this row)
    cov_bins: float = NAN             # fraction of the ~200 coarse bins covered (coverage-v2 files only)
    cov_ratio: float = NAN            # observed / expected coverage under random placement (1 = as random reads would give)
    depth: float = NAN                # mean depth of the best reference (reads x length / reference length)
    exp_breadth: float = NAN          # base-level breadth that random placement of these reads would give

    @property
    def ca(self) -> float:
        if _na(self.c):
            return NAN
        return self.c if _na(self.a) else math.sqrt(self.c * self.a)

    def spoke(self, name: str) -> float:
        return self.spokes[SPOKE_INDEX[name]]

    @property
    def tier_text(self) -> str:
        if self.tier is None:
            return "ungraded"
        return f"{TIER_GLYPHS.get(self.tier, '')} T{self.tier}" if self.tier != 6 else f"{TIER_GLYPHS[6]} flagged"

    def tooltip(self) -> str:
        def f(v, d=2):
            return "n/a" if _na(v) else f"{v:.{d}f}"
        dmg = "n/a" if _na(self.damage) else f"{self.damage * 100:.1f}%"
        cov = self.spokes[SPOKE_INDEX["Coverage"]] if len(self.spokes) > SPOKE_INDEX["Coverage"] else NAN
        exp = "n/a" if _na(self.exp_breadth) else f"{self.exp_breadth * 100:.1f}%"
        bpc = "n/a" if _na(self.breadth) else f"{self.breadth * 100:.1f}%"
        return (f"{self.name}  ({self.rank or 'no rank'}, taxid {self.taxid})\n{self.kingdom}  ·  {self.reads:,} reads\n"
                f"terminal C→T {dmg}  ·  posterior {f(self.posterior, 3)}\n"
                f"coverage spoke {f(cov)} (evidence)  ·  bases ≥1× {bpc} (random placement would give {exp})\n"
                f"C {f(self.c)}  ·  A {f(self.a)}  ·  evidence tier {self.tier_text}")


def _na(v: Any) -> bool:
    try:
        return v is None or math.isnan(float(v))
    except (TypeError, ValueError):
        return True


def _f(v: Any, default: float = NAN) -> float:
    try:
        x = float(v)
    except (TypeError, ValueError):
        return default
    return default if math.isnan(x) else x


def _tier_key(t: Any) -> Optional[int]:
    if t is None:
        return None
    try:
        t = int(t)
    except (TypeError, ValueError):
        return None
    if t in (0, 6):
        return 6
    return t if t in TIER_COLORS else None


def point_from_metrics(taxid: str, name: str, rank: str, kingdom: str, m: Dict[str, Any], ctx: Any = None) -> AuthPoint:
    """One AuthPoint from a node metrics dict, via the shared spoke / C / A helpers."""
    mm = dict(m)
    mm.setdefault("rank", rank)
    vals = metrics_to_values(mm, ctx)
    ca = ca_scores(vals, mm, ctx)
    post = m.get("mean_posterior")
    if post is None:
        post = m.get("posterior_probability")
    breadth = m.get("best_reference_breadth")
    if breadth is None:
        breadth = m.get("breadth_of_coverage")
    ct = _f(m.get("terminus_ct_5p"))
    cov = coverage_descriptors(m, _f(breadth))
    return AuthPoint(
        taxid=str(taxid), name=str(name or taxid), rank=str(rank or ""), kingdom=kingdom,
        reads=int(_f(m.get("hard_reads"), 0.0) or 0), direct_reads=int(_f(m.get("direct_hard_reads"), 0.0) or 0),
        breadth=_f(breadth), damage=(ct if (not _na(ct) and ct > 0) else NAN), posterior=_f(post),
        c=ca.C, a=ca.A, tier=(None if is_blank_control_node(m) else _tier_key(m.get("authenticity_tier"))),
        spokes=tuple(float(v) for v in vals), cov_bins=cov["bins"], cov_ratio=cov["ratio"], depth=cov["depth"],
        exp_breadth=cov["expected"])


def coverage_descriptors(m: Dict[str, Any], breadth: float) -> Dict[str, float]:
    """W67: the quantities that tell base-level breadth apart from evidence of spread.

    depth     = evidence reads x median read length / reference length  (mean depth of the best reference)
    expected  = 1 - exp(-depth): the breadth (bases >=1x) that reads placed AT RANDOM would give
    ratio     = observed / expected coverage; the classifier's own ``windows_ratio`` (distinct 50 bp windows, exact per
                reference) when the file has it, else breadth / expected.  1 = what random placement predicts
    bins      = fraction of the ~200 coarse bins covered (coverage-v2 files only; NaN for older files)
    Everything is read from the stored metrics; nothing is re-derived from reads."""
    reads = _best(m, "evidence_reads") or _best(m, "direct_hard_reads") or _best(m, "hard_reads")
    length = _best(m, "median_frag_len")
    ref = _best(m, "effective_ref_length") or _best(m, "best_ref_length")
    depth = reads * length / ref if (reads > 0 and length > 0 and ref > 0) else NAN
    expected = (1.0 - math.exp(-depth)) if not _na(depth) else NAN
    ratio = NAN
    wr = _best(m, "windows_ratio")
    if _flag(m, "coverage_terms_available") and wr > 0:
        ratio = wr
    elif not _na(expected) and expected > 1e-4 and not _na(breadth):
        ratio = breadth / expected
    bins = NAN
    if _flag(m, "coarse_terms_available") and _best(m, "coarse_expected_200") > 0:
        bins = _best(m, "coarse_breadth_200")
    return {"depth": depth, "expected": expected, "ratio": ratio, "bins": bins}


def points_from_tree(tree: Dict[str, Any], ctx: Any = None, direct_only: bool = True,
                     min_reads: int = 1) -> List[AuthPoint]:
    """Walk a ViewerDB.payload() tree.  ``direct_only`` keeps the taxa the classifier actually assigned reads to
    (direct_hard_reads > 0); False keeps every node with clade reads (ancestors included)."""
    out: List[AuthPoint] = []
    stack: List[Tuple[Dict[str, Any], Tuple[str, ...]]] = [(tree, ())]
    while stack:
        node, path = stack.pop()
        tid = str(node.get("taxid", ""))
        for ch in node.get("children") or []:
            stack.append((ch, path + (tid,)))
        m = node.get("metrics") or {}
        if node.get("is_virtual_node") or not m:
            continue
        reads = int(_f(m.get("hard_reads"), 0.0) or 0)
        if reads < max(1, min_reads):
            continue
        if direct_only and int(_f(m.get("direct_hard_reads"), 0.0) or 0) <= 0:
            continue
        if is_blank_control_node(m):
            continue
        out.append(point_from_metrics(tid, node.get("name") or tid, node.get("rank") or m.get("rank") or "",
                                      kingdom_of(path, tid), m, ctx))
    out.sort(key=lambda p: (-p.reads, p.name))
    return out


def points_from_nodes(nodes: Iterable[Dict[str, Any]], ctx: Any = None,
                      kingdoms: Optional[Dict[str, str]] = None) -> List[AuthPoint]:
    """AuthPoints for explicit node dicts (the 'Selected nodes' mode)."""
    out = []
    for nd in nodes:
        m = nd.get("metrics") or {}
        if not m:
            continue
        tid = str(nd.get("taxid", ""))
        out.append(point_from_metrics(tid, nd.get("name") or tid, nd.get("rank") or m.get("rank") or "",
                                      (kingdoms or {}).get(tid, "Other"), m, ctx))
    return out


def load_fillet_points(path: str, direct_only: bool = True) -> Tuple[List[AuthPoint], Any, Dict[str, Any]]:
    """(points, SpokeContext, meta) of a .fillet file, read exactly as the GUI reads it (ViewerDB.payload +
    context_from_fillet_connection)."""
    from .authenticity_spokes import context_from_fillet_connection
    from .viewer_sqlite import ViewerDB
    db = ViewerDB(path)
    try:
        payload = db.payload()
        ctx = context_from_fillet_connection(db.con)
    finally:
        try:
            db.close()
        except Exception:
            pass
    pts = points_from_tree(payload.get("tree") or {}, ctx, direct_only=direct_only)
    return pts, ctx, {"samples": list(payload.get("samples") or [])}


# ── selection (the multi-taxon modes) ────────────────────────────────────────

@dataclass
class ViewConfig:
    mode: str = "selected"
    n: int = 25
    clade: str = "Animals"           # kingdom name for 'top_clade' / 'kingdom'
    rank: str = "species"
    min_reads: int = 1
    color_by: str = "zone"
    label_k: int = 8
    density: str = "none"
    layout: str = "panels"           # profile cards: 'panels' (one per kingdom) | 'colour'
    font_scale: float = 1.0
    x_metric: str = "coverage_spoke"  # W67: x axis of the damage-vs-coverage plots (XMETRICS key)
    left_plot: str = "posterior_reads"   # W67: which plot each of the two main slots shows (CARD_BY_KEY key)
    right_plot: str = "damage_breadth"
    dot_size: int = 8                # W67: dot diameter in points (2-40); 8 = the long-standing look
    dot_mode: str = "reads"          # 'reads' (size follows reads / breadth, scaled by dot_size) | 'fixed'
    posterior_scale: str = "linear"  # posterior-vs-reads y axis: 'linear' (zoomed 0.78-1.03) | 'log_error' (1 - posterior, inverted log)
    damage_legacy: bool = False      # set by the GUI for files without a pooled terminal C->T (plots mean damage score)
    show_title: bool = True          # False on screen (the card header already names the plot); exports keep the title

    colors: Dict[str, str] = field(default_factory=dict)   # taxid -> colour override (the Ctrl+click overlay colours)

    def to_dict(self) -> Dict[str, Any]:
        d = dict(self.__dict__)
        d.pop("colors", None)                 # session state, not a setting
        d.pop("damage_legacy", None)
        d.pop("show_title", None)
        return d

    @classmethod
    def from_dict(cls, d: Optional[Dict[str, Any]]) -> "ViewConfig":
        c = cls()
        for k, v in (d or {}).items():
            if hasattr(c, k):
                try:
                    setattr(c, k, type(getattr(c, k))(v))
                except (TypeError, ValueError):
                    pass
        return c


def rank_ok(rank: str, flt: str) -> bool:
    r = (rank or "").lower()
    if flt == "all":
        return True
    if flt == "genus":
        return r == "genus"
    return r in RANK_SPECIES


def select_points(points: Sequence[AuthPoint], cfg: ViewConfig, selected: Sequence[str] = ()) -> List[AuthPoint]:
    """Apply the view mode, rank and min-reads filters.  'selected' / 'nodes' ignore the rank filter (an explicit
    choice is honoured as made); 'top_*' cut to N after sorting by reads."""
    sel = {str(s) for s in selected}
    if cfg.mode in ("selected", "nodes"):
        return [p for p in points if p.taxid in sel]
    pool = [p for p in points if rank_ok(p.rank, cfg.rank) and p.reads >= max(1, cfg.min_reads)]
    if cfg.mode in ("top_clade", "kingdom"):
        pool = [p for p in pool if p.kingdom == cfg.clade]
    pool.sort(key=lambda p: (-p.reads, p.name))
    if cfg.mode in ("top_reads", "top_clade"):
        return pool[:max(1, int(cfg.n))]
    return pool


# ── style ────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class PlotStyle:
    name: str
    dark: bool
    fig_bg: str
    axes_bg: str
    fg: str
    dim: str
    spine: str
    grid: str
    legend_face: str
    legend_edge: str


def _lum_hex(h: str) -> float:
    from .export_theme import luminance
    import matplotlib.colors as mc
    return luminance(mc.to_rgb(h))


def export_style(theme: str = "light") -> PlotStyle:
    from .export_theme import THEMES, normalise_theme
    t = THEMES[normalise_theme(theme)]
    return PlotStyle(name=t["name"], dark=(t["name"] == "dark"), fig_bg=t["fig_bg"], axes_bg=t["axes_bg"], fg=t["fg"],
                     dim=t["fg_dim"], spine=t["spine"], grid=t["grid"], legend_face=t["legend_face"],
                     legend_edge=t["legend_edge"])


def gui_style() -> PlotStyle:
    """Screen style from the app's live C_* colours (so Solarized Dark, Light Classic, ... all follow)."""
    try:
        from .gui import main_window as mw
        bg, panel, border = mw.C_BG.name(), mw.C_PANEL.name(), mw.C_BORDER.name()
        text, dim = mw.C_TEXT.name(), mw.C_DIM.name()
    except Exception:
        return export_style("dark")
    dark = _lum_hex(bg) < 0.4
    return PlotStyle(name="gui", dark=dark, fig_bg=bg, axes_bg=panel, fg=text, dim=dim, spine=border, grid=border,
                     legend_face=panel, legend_edge=border)


def _ink(color: str, style: PlotStyle) -> str:
    """A tier/zone colour made legible as TEXT on the style's page (hue kept)."""
    from .export_theme import ensure_contrast
    import matplotlib.colors as mc
    r = ensure_contrast(mc.to_rgb(color), mc.to_rgb(style.axes_bg), 4.5)
    return mc.to_hex(r)


def style_axes(ax, style: PlotStyle, fs: float = 1.0) -> None:
    ax.set_facecolor(style.axes_bg)
    for sp in ax.spines.values():
        sp.set_color(style.spine)
    ax.tick_params(colors=style.fg, labelsize=7 * fs, length=3, pad=2)
    ax.xaxis.label.set_color(style.fg)
    ax.yaxis.label.set_color(style.fg)
    ax.title.set_color(style.fg)
    ax.grid(True, color=style.grid, alpha=0.35 if style.dark else 0.6, linewidth=0.5)
    ax.set_axisbelow(True)


def new_figure(width: float = 5.0, height: float = 3.6, style: Optional[PlotStyle] = None, dpi: int = 100):
    from matplotlib.figure import Figure
    style = style or export_style("light")
    fig = Figure(figsize=(width, height), dpi=dpi, facecolor=style.fig_bg, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.04, h_pad=0.04, wspace=0.04, hspace=0.04)
    return fig


# ── drawing primitives ───────────────────────────────────────────────────────

@dataclass
class HoverLayer:
    ax: Any
    xy: np.ndarray                    # (n, 2) DATA coordinates
    taxids: List[str]
    tips: List[str]


@dataclass
class RenderInfo:
    hover: List[HoverLayer] = field(default_factory=list)
    n_plotted: int = 0
    n_missing: int = 0                # points without the plotted measurements (e.g. no damage estimate)
    note: str = ""


def _sizes(pts: Sequence[AuthPoint], scale: float = 1.0, by: str = "reads") -> np.ndarray:
    if by == "breadth":
        b = np.array([0.0 if _na(p.breadth) else p.breadth for p in pts], dtype=float)
        return np.clip(30 + b * 250, 25, 220) * scale
    r = np.array([max(1, p.reads) for p in pts], dtype=float)
    return np.clip(14 + 18 * np.log10(r), 14, 150) * scale


def dot_sizes(pts: Sequence[AuthPoint], cfg: "ViewConfig", by: str = "reads", scale: float = 1.0) -> np.ndarray:
    """Marker areas (pt^2) for ``pts`` from the user's dot-size setting (W67).  'fixed': every dot has diameter
    ``cfg.dot_size`` pt.  'reads': the long-standing size-by-reads (or breadth) look, scaled so that dot_size 8 = as before."""
    d = float(max(2, min(40, int(cfg.dot_size))))
    if cfg.dot_mode == "fixed":
        return np.full(len(pts), d * d * scale, dtype=float)
    return _sizes(pts, scale, by) * (d / 8.0) ** 2


def size_legend_label(cfg: "ViewConfig", by: str = "reads") -> str:
    if cfg.dot_mode == "fixed":
        return f"dot size {int(cfg.dot_size)} pt (fixed)"
    return "size ∝ breadth" if by == "breadth" else "size ∝ reads"


@dataclass(frozen=True)
class XMetric:
    """One choice for the x axis of the damage-vs-coverage plots."""
    key: str
    label: str                        # drop-down text
    axis: str                         # axis label
    short: str                        # words used in titles
    foot: str                         # one-line footnote naming the metric
    value: Callable[[AuthPoint], float]
    xlim: Optional[Tuple[float, float]] = (-0.02, 1.04)
    xlog: bool = False
    thr: Optional[Tuple[float, float]] = None   # (poor below, good at/above): vertical guides and quadrant captions
    lo_word: str = ""
    hi_word: str = ""
    xpct: bool = False
    tip: str = ""


def _cov_spoke(p: AuthPoint) -> float:
    return p.spoke("Coverage")


def _ratio_val(p: AuthPoint) -> float:
    return NAN if _na(p.cov_ratio) else min(1.3, max(0.0, p.cov_ratio))


XMETRICS: Dict[str, XMetric] = {x.key: x for x in (
    XMetric("coverage_spoke", "Coverage spoke (evidence, as in the spider chart)", "Coverage spoke (evidence)",
            "coverage spoke",
            "x = Coverage spoke: the spider chart's evidence-based spread value, not the fraction of bases covered",
            _cov_spoke, thr=(0.4, 0.6), lo_word="weak coverage", hi_word="good coverage",
            tip="Coverage spoke: how well the reads are spread over the reference compared with what random placement "
                "would give (v1: windows ratio, breadth on a log scale, distinct loci; v2 adds the coarse 200-bin "
                "check and the largest gap), zeroed by stacking. It is the value on the spider chart's Coverage spoke."),
    XMetric("breadth", "Breadth (bases ≥1×)", "Breadth (fraction of bases covered ≥1×)", "breadth",
            "x = breadth: fraction of bases covered ≥1×; small for a large genome at modest read counts",
            lambda p: p.breadth, thr=(0.05, 0.20), lo_word="low breadth", hi_word="high breadth",
            tip="Breadth: fraction of the best reference covered by at least one read. Reads x length / genome length "
                "sets how high it can get: 5,470 reads of 51 bp on a 3.4 Mb genome can cover at most about 8%."),
    XMetric("bin_evenness", "Bin evenness (coarse, ~200 bins)", "Bins covered (~200 coarse bins)", "bin coverage",
            "x = share of ~200 coarse bins holding a read; about 100% for random placement, so it only flags big gaps",
            lambda p: p.cov_bins, thr=(0.5, 0.9), lo_word="gappy bins", hi_word="even bins",
            tip="Share of the ~200 equal-sized bins of the best reference that contain a read (coverage-v2 files only). "
                "Random placement fills almost every bin, so a high value is expected and weak evidence by itself."),
    XMetric("breadth_ratio", "Observed / expected breadth (random placement)", "Observed / expected coverage",
            "observed vs expected",
            "x = observed / expected coverage for the same reads placed at random (1 = as random; capped at 1.3)",
            _ratio_val, xlim=(-0.02, 1.34), thr=(0.5, 0.8), lo_word="below expected", hi_word="near expected",
            tip="Observed coverage divided by the coverage that reads placed uniformly at random would give (from reads "
                "x length / reference length). Near 1 = spread like a genuine genome-wide source; much below 1 = "
                "reads pile up in a few places."),
    XMetric("depth", "Mean depth (log)", "Mean depth (×, log scale)", "mean depth",
            "x = mean depth of the best reference (reads × length / reference length), log scale",
            lambda p: p.depth, xlim=None, xlog=True, thr=None,
            tip="Mean depth of the best reference: reads x mean read length / reference length. Compare taxa with "
                "different genome sizes on equal footing; no zone thresholds are drawn."),
)}
X_METRIC_KEYS = tuple(XMETRICS)
X_DEFAULT = "coverage_spoke"


def xmetric_for(cfg: "ViewConfig") -> XMetric:
    return XMETRICS.get(getattr(cfg, "x_metric", X_DEFAULT), XMETRICS[X_DEFAULT])


def zone_color_ca(p: AuthPoint) -> str:
    v = p.ca
    return COL_NA if _na(v) else COL_ZONE[zone_for(v)]


def zone_color_posterior(p: AuthPoint) -> str:
    return COL_NA if _na(p.posterior) else posterior_hex(p.posterior)


#: legacy files with no pooled terminal rate fall back to the mean per-read damage score (lower absolute values)
DMG_LEGACY = (0.008, 0.02, 0.04)


def _damage_zone(lo: float, hi: float) -> Callable[[AuthPoint], str]:
    def fn(p: AuthPoint) -> str:
        """Same rule as the single-node Authentication plot (breadth x terminal C->T)."""
        b, d = p.breadth, p.damage
        if _na(b) or _na(d):
            return COL_NA
        if b >= BREADTH_WELL and d >= hi:
            return "#50b840"
        if d >= hi and b < BREADTH_WELL:
            return "#e0c040"
        if b >= BREADTH_WELL and d < lo:
            return "#e08028"
        if b < BREADTH_LOW and d < lo:
            return "#f05050"
        return "#c8a010"
    return fn


zone_color_damage = _damage_zone(DMG_LOW, DMG_HIGH)
zone_color_damage_legacy = _damage_zone(DMG_LEGACY[0], DMG_LEGACY[2])


def damage_zone_fn(xm: "XMetric", legacy: bool = False) -> Callable[[AuthPoint], str]:
    """Zone colour of a point of the damage-vs-x plot for the chosen x metric (W67).  Same damage thresholds as ever;
    the x thresholds come from the metric (``xm.thr``), and a metric without thresholds colours by damage alone."""
    lo, hi = (DMG_LEGACY[0], DMG_LEGACY[2]) if legacy else (DMG_LOW, DMG_HIGH)

    def fn(p: AuthPoint) -> str:
        x, d = xm.value(p), p.damage
        if _na(x) or _na(d):
            return COL_NA
        if xm.thr is None:
            return "#50b840" if d >= hi else ("#e08028" if d < lo else "#c8a010")
        xl, xw = xm.thr
        if x >= xw and d >= hi:
            return "#50b840"
        if d >= hi:
            return "#e0c040"
        if x >= xw and d < lo:
            return "#e08028"
        if x < xl and d < lo:
            return "#f05050"
        return "#c8a010"
    return fn


def zone_color_spoke(v: float) -> str:
    return COL_NA if _na(v) else COL_ZONE[zone_for(v)]


def zone_color_damage_spoke(p: AuthPoint) -> str:
    """Dot colour of the damage-vs-x plots: the zone of the point's RELIC Damage spoke (the same value and the same
    ``zone_for`` cuts as the Damage wedge of the spider chart).  Grey when the Damage spoke is not available (no damage
    measured, library 'not judged', N/A).  The raw C->T guide lines on the plot are NOT zones."""
    try:
        v = p.spoke("Damage")
    except (IndexError, KeyError):
        return COL_NA
    return zone_color_spoke(v)


def color_of(p: AuthPoint, color_by: str, zone_fn: Callable[[AuthPoint], str]) -> str:
    if color_by == "tier":
        return TIER_COLORS.get(p.tier, UNGRADED_COLOR) if p.tier is not None else UNGRADED_COLOR
    if color_by == "kingdom":
        return KINGDOM_COLORS.get(p.kingdom, KINGDOM_COLORS["Other"])
    return zone_fn(p)


def _fmt_reads(x, _p=None):
    return f"{int(round(x)):,}" if x >= 1 else f"{x:.1g}"


def _log_reads_axis(ax, vals: Sequence[float], which: str = "x") -> None:
    import matplotlib.ticker as mt
    axis = ax.xaxis if which == "x" else ax.yaxis
    lo, hi = min(vals), max(vals)
    decades = math.log10(max(hi, 1.0) / max(lo, 1.0)) if hi > lo else 0.0
    if decades < 0.4:                              # (nearly) one value: give the log axis a few ticks to sit between
        lo, hi = lo / 3.0, hi * 3.0
    pad = 1.25
    # W67: set a POSITIVE view before switching to the log scale (switching first made matplotlib warn
    # 'Attempt to set non-positive xlim on a log-scaled axis' because a fresh axes starts at 0..1)
    (ax.set_xlim if which == "x" else ax.set_ylim)(max(0.5, lo / pad), hi * pad)
    (ax.set_xscale if which == "x" else ax.set_yscale)("log")
    axis.set_major_locator(mt.LogLocator(base=10, subs=(1.0, 3.0) if decades < 2.5 else (1.0,), numticks=8))
    axis.set_major_formatter(mt.FuncFormatter(_fmt_reads))
    axis.set_minor_locator(mt.NullLocator())


def _log_depth_axis(ax, vals: Sequence[float]) -> None:
    """Log x axis for mean depth (values like 0.003x - 40x), ticks 1-3-10 with an 'x' unit."""
    import matplotlib.ticker as mt
    v = [x for x in vals if x > 0]
    lo, hi = (min(v), max(v)) if v else (0.01, 1.0)
    if hi / lo < 2.0:
        lo, hi = lo / 3.0, hi * 3.0
    ax.set_xlim(lo / 1.4, hi * 1.4)
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(mt.LogLocator(base=10, subs=(1.0, 3.0), numticks=10))
    ax.xaxis.set_major_formatter(mt.FuncFormatter(lambda x, _p: f"{x:g}×"))
    ax.xaxis.set_minor_locator(mt.NullLocator())


def _pct_axis(ax, which: str = "y") -> None:
    import matplotlib.ticker as mt
    axis = ax.yaxis if which == "y" else ax.xaxis
    axis.set_major_formatter(mt.FuncFormatter(lambda v, _p: f"{v * 100:.0f}%"))


def _density_cmap(style: PlotStyle):
    from matplotlib.colors import LinearSegmentedColormap
    hi = "#5fb0e8" if style.dark else "#2b6ea8"
    return LinearSegmentedColormap.from_list("w62_density", [style.axes_bg, hi])


def _blur(z: np.ndarray, sigma: float) -> np.ndarray:
    r = max(1, int(3 * sigma))
    k = np.exp(-0.5 * (np.arange(-r, r + 1) / sigma) ** 2)
    k /= k.sum()
    z = np.apply_along_axis(lambda v: np.convolve(v, k, mode="same"), 0, z)
    return np.apply_along_axis(lambda v: np.convolve(v, k, mode="same"), 1, z)


def draw_density(ax, xs: np.ndarray, ys: np.ndarray, style: PlotStyle, kind: str, xlog: bool = False) -> bool:
    """Optional density gradient under the points.  Both kinds are VECTOR artists (hexbin polygons / contour fills)."""
    if kind in (None, "", "none") or len(xs) < 5:
        return False
    try:
        cmap = _density_cmap(style)
        if kind == "hexbin":
            ax.hexbin(xs, ys, gridsize=(22, 14), mincnt=1, cmap=cmap, linewidths=0.0, alpha=0.55, zorder=1,
                      xscale="log" if xlog else "linear")
            return True
        tx = np.log10(np.maximum(xs, 1e-9)) if xlog else xs
        xr = (tx.min() - 0.05 * (np.ptp(tx) or 1), tx.max() + 0.05 * (np.ptp(tx) or 1))
        yr = (ys.min() - 0.05 * (np.ptp(ys) or 1), ys.max() + 0.05 * (np.ptp(ys) or 1))
        h, xe, ye = np.histogram2d(tx, ys, bins=48, range=[xr, yr])
        z = _blur(h, 1.6)
        if z.max() <= 0:
            return False
        xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
        xg = 10 ** xc if xlog else xc
        ax.contourf(xg, yc, z.T, levels=np.linspace(z.max() * 0.06, z.max(), 7), cmap=cmap, alpha=0.6, zorder=1,
                    extend="max")
        return True
    except Exception:
        return False


def clear_figure(fig) -> None:
    """fig.clear() without matplotlib's 'non-positive xlim on a log-scaled axis' warning (W67): clearing shared-x axes that
    were log-scaled resets their limits to 0..1 while a sibling is still log; put the scales back to linear first."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for ax in list(fig.axes):
            try:
                ax.set_xscale("linear")
                ax.set_yscale("linear")
            except Exception:
                pass
        fig.clear()


def layout_renderer(fig):
    """Run the (constrained) layout without drawing and return an Agg renderer for text measurements."""
    import warnings
    if not hasattr(fig.canvas, "get_renderer"):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        FigureCanvasAgg(fig)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fig.draw_without_rendering()
    return fig.canvas.get_renderer()


def text_boxes(fig, with_ticks: bool = True, renderer=None) -> List[Tuple[str, Any, Any]]:
    """Window-space boxes of every visible, non-empty text of ``fig`` as (kind, artist, Bbox).  Tick labels
    outside their axis' view are skipped.  Legend frames are returned as kind 'legend'.  ``renderer``: reuse an
    already laid-out figure's renderer (skips the layout pass)."""
    from matplotlib.legend import Legend
    from matplotlib.text import Text
    r = renderer if renderer is not None else layout_renderer(fig)
    out: List[Tuple[str, Any, Any]] = []
    legend_children = set()
    for lg in fig.findobj(Legend):
        if lg.get_visible():
            out.append(("legend", lg, lg.get_window_extent(r)))
            legend_children.update(id(t) for t in lg.get_texts())
            legend_children.add(id(lg.get_title()))
    tick_ids: Dict[int, Tuple[Any, str]] = {}
    for ax in fig.axes:
        for which, axis in (("x", ax.xaxis), ("y", ax.yaxis)):
            for t in axis.get_ticklabels():
                tick_ids[id(t)] = (ax, which)
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text().strip() or id(t) in legend_children:
            continue
        if t.get_gid() == "text-halo":
            continue
        try:
            bb = t.get_window_extent(r)
        except Exception:
            continue
        if bb.width <= 0 or bb.height <= 0:
            continue
        kind = "text"
        if id(t) in tick_ids:
            if not with_ticks:
                continue
            ax, which = tick_ids[id(t)]
            axb = ax.get_window_extent(r)
            cx, cy = (bb.x0 + bb.x1) / 2, (bb.y0 + bb.y1) / 2
            if which == "x" and not (axb.x0 - 1 <= cx <= axb.x1 + 1):
                continue
            if which == "y" and not (axb.y0 - 1 <= cy <= axb.y1 + 1):
                continue
            kind = "tick"
        out.append((kind, t, bb))
    return out


def find_overlaps(fig, tol: float = 1.0) -> List[Tuple[str, str]]:
    """Pairs of overlapping text / legend boxes plus texts that run off the figure.  Used by the tests and by the
    label placer.  Tick labels of different axes may touch only within ``tol`` pixels."""
    boxes = text_boxes(fig)
    problems: List[Tuple[str, str]] = []
    fb = fig.bbox
    for kind, art, bb in boxes:
        if kind == "legend":
            if bb.x0 < fb.x0 - tol or bb.x1 > fb.x1 + tol or bb.y0 < fb.y0 - tol or bb.y1 > fb.y1 + tol:
                problems.append(("off-figure", _desc(art)))
            continue
        if bb.x0 < fb.x0 - tol or bb.y0 < fb.y0 - tol or bb.x1 > fb.x1 + tol or bb.y1 > fb.y1 + tol:
            problems.append(("off-figure", _desc(art)))
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            ki, ai, bi = boxes[i]
            kj, aj, bj = boxes[j]
            if ki == "legend" and kj == "legend":
                continue
            if ki == "legend" or kj == "legend":
                lg, other = (ai, aj) if ki == "legend" else (aj, ai)
                lb, ob = (bi, bj) if ki == "legend" else (bj, bi)
                # a legend placed INSIDE an axes legitimately sits over plot area; only texts are problems
                if _inter(lb, ob, tol):
                    problems.append(("legend-text", f"{_desc(lg)} / {_desc(other)}"))
                continue
            if _inter(bi, bj, tol):
                problems.append(("text-text", f"{_desc(ai)} / {_desc(aj)}"))
    return problems


def _desc(a: Any) -> str:
    try:
        return f"{type(a).__name__}:{a.get_text()[:40]!r}"
    except Exception:
        return type(a).__name__


def _inter(a, b, tol: float = 1.0) -> bool:
    return (min(a.x1, b.x1) - max(a.x0, b.x0) > tol) and (min(a.y1, b.y1) - max(a.y0, b.y0) > tol)


def place_labels(ax, items: Sequence[Tuple[float, float, str, str]], style: PlotStyle, fs: float = 1.0,
                 max_labels: int = 12, avoid_xy: Optional[np.ndarray] = None, renderer=None) -> List[Any]:
    """Greedy collision-free point labels.  ``items`` = (x, y, text, colour) in priority order.  A label is tried at
    six positions around its point and dropped (it stays available on hover) when none is free of every other text,
    already placed label and point marker, or when it would leave the axes."""
    if not items or max_labels <= 0:
        return []
    fig = ax.figure
    r = renderer if renderer is not None else layout_renderer(fig)
    boxes = [bb for _k, _a, bb in text_boxes(fig, renderer=r)]
    axb = ax.get_window_extent(r)
    dpi = fig.dpi
    ppx = 72.0 / dpi                                   # points per pixel
    from matplotlib.transforms import Bbox
    marks: List[Any] = []
    if avoid_xy is not None and len(avoid_xy):
        disp = ax.transData.transform(avoid_xy)
        for (px, py) in disp:
            marks.append(Bbox([[px - 4, py - 4], [px + 4, py + 4]]))
    placed: List[Any] = []
    arts: List[Any] = []
    size = 5.6 * fs
    for (x, y, text, colour) in items:
        if len(arts) >= max_labels:
            break
        px, py = ax.transData.transform((x, y))
        if not (axb.x0 <= px <= axb.x1 and axb.y0 <= py <= axb.y1):
            continue
        t = ax.annotate(text, xy=(x, y), xytext=(0, 0), textcoords="offset points", fontsize=size, color=colour,
                        ha="left", va="bottom", annotation_clip=True, zorder=6)
        w, h = t.get_window_extent(r).width, t.get_window_extent(r).height
        cands = [(6, 3, "left", "bottom"), (6, -3, "left", "top"), (-6, 3, "right", "bottom"),
                 (-6, -3, "right", "top"), (0, 8, "center", "bottom"), (0, -8, "center", "top")]
        chosen = None
        for dx, dy, ha, va in cands:
            x0 = px + dx / ppx * 1.0 - (w if ha == "right" else (w / 2 if ha == "center" else 0))
            y0 = py + dy / ppx * 1.0 - (h if va == "top" else 0)
            box = Bbox([[x0, y0], [x0 + w, y0 + h]])
            if box.x0 < axb.x0 + 1 or box.x1 > axb.x1 - 1 or box.y0 < axb.y0 + 1 or box.y1 > axb.y1 - 1:
                continue
            if any(_inter(box, o, 0.5) for o in boxes) or any(_inter(box, o, 0.5) for o in placed) \
                    or any(_inter(box, o, 0.5) for o in marks):
                continue
            chosen = (dx, dy, ha, va, box)
            break
        if chosen is None:
            t.remove()
            continue
        dx, dy, ha, va, box = chosen
        t.set_position((x, y))
        t.xyann = (dx, dy)
        t.set_ha(ha)
        t.set_va(va)
        placed.append(box)
        arts.append(t)
    return arts


def queue_labels(jobs: Optional[list], ax, items, style: PlotStyle, fs: float, max_labels: int,
                 avoid_xy: Optional[np.ndarray]) -> None:
    """Labels are placed LAST (after every axes, legend and title exists) because the constrained layout moves the
    axes while the figure is being assembled.  ``jobs`` None -> place right now."""
    if jobs is None:
        place_labels(ax, items, style, fs, max_labels, avoid_xy)
    else:
        jobs.append((ax, items, style, fs, max_labels, avoid_xy))


def run_label_jobs(jobs: Sequence[Any]) -> None:
    """One layout pass for all jobs of a figure (every job reuses the renderer; labels never cross axes)."""
    if not jobs:
        return
    r = layout_renderer(jobs[0][0].figure)
    for (ax, items, style, fs, k, avoid) in jobs:
        place_labels(ax, items, style, fs, k, avoid, renderer=r)


def _legend(fig, handles, style: PlotStyle, fs: float, title: Optional[str] = None, ncol: int = 6,
            tfs: Optional[float] = None):
    # W67: never wider than the figure: fewer columns (more rows) when the labels are long or the figure is narrow
    try:
        longest = max(len(str(h.get_label())) for h in handles) if len(handles) else 8
        per_col = longest * 3.5 * fs + 22 * fs          # points per legend column (6 pt text + marker + spacing)
        ncol = int(max(1, min(ncol, (fig.get_figwidth() * 72 * 0.94) // per_col)))
    except Exception:
        pass
    lg = fig.legend(handles=handles, loc="outside lower center", ncol=ncol, fontsize=6 * fs, title=title,
                    title_fontsize=(tfs or 6 * fs), frameon=True, framealpha=0.95, facecolor=style.legend_face,
                    edgecolor=style.legend_edge, labelcolor=style.fg, borderpad=0.5, handletextpad=0.4,
                    columnspacing=1.0)
    if lg is not None and lg.get_title() is not None:
        lg.get_title().set_color(style.fg)
    return lg


def legend_handles(pts: Sequence[AuthPoint], color_by: str, zone_kind: str, style: PlotStyle,
                   size_label: str = "size ∝ reads", xm: Optional["XMetric"] = None):
    from matplotlib.lines import Line2D

    def dot(c, label):
        return Line2D([], [], marker="o", linestyle="", markersize=5, markerfacecolor=c, markeredgecolor=style.fig_bg,
                      label=label)
    hs = []
    if color_by == "tier":
        present = sorted({p.tier for p in pts if p.tier is not None})
        hs = [dot(TIER_COLORS[t], f"{TIER_GLYPHS[t]} T{t}" if t != 6 else f"{TIER_GLYPHS[6]} flagged") for t in present]
        if any(p.tier is None for p in pts):
            hs.append(dot(UNGRADED_COLOR, "ungraded"))
    elif color_by == "kingdom":
        for k in KINGDOM_NAMES:
            if any(p.kingdom == k for p in pts):
                hs.append(dot(KINGDOM_COLORS[k], k))
    elif zone_kind == "posterior":
        hs = [dot(POSTERIOR_BANDS[i][2], band_label(i)) for i in range(len(POSTERIOR_BANDS))]
    elif zone_kind == "damage":
        # dots are coloured by the Damage spoke zone (as the RELIC wedge); the raw C->T guide lines are not zones
        names = ("green", "yellow_green", "yellow", "orange", "red")
        rng = ("≥ 0.8", "0.6-0.8", "0.4-0.6", "0.2-0.4", "< 0.2")
        hs = [dot(COL_ZONE[n], f"Damage spoke {r}") for n, r in zip(names, rng)]
        if any(zone_color_damage_spoke(p) == COL_NA for p in pts):
            hs.append(dot(COL_NA, "Damage spoke not judged / N/A (grey)"))
    else:
        names = ("red", "orange", "yellow", "yellow_green", "green")
        rng = ("< 0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "≥ 0.8")
        hs = [dot(COL_ZONE[n], r) for n, r in zip(names, rng)]
    hs.append(Line2D([], [], linestyle="", label=size_label))
    return hs


# ── scatter plots ────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class ScatterDef:
    key: str
    title: str
    xlabel: str
    ylabel: str
    x: Callable[[AuthPoint], float]
    y: Callable[[AuthPoint], float]
    zone_fn: Callable[[AuthPoint], str]
    zone_kind: str                    # 'posterior' | 'damage' | 'ca' | 'spoke'
    xlog: bool = False
    xlim: Optional[Tuple[float, float]] = (-0.02, 1.04)
    ylim: Optional[Tuple[float, float]] = (-0.03, 1.06)
    xpct: bool = False
    ypct: bool = False
    guides: str = ""                  # 'posterior' | 'damage' | 'ca' | 'diag' | ''


POSTERIOR_ZOOM_FLOOR = 0.78     # just under the Posterior spoke's zero (0.80) so dots at 0.80 are not cut by the axis
POSTERIOR_ZOOM_TOP = 1.03


def posterior_ylim(values) -> Tuple[float, float]:
    """Adaptive y range of the posterior-vs-reads plot.  Nearly every taxon has a posterior in 0.80-1.00, so the axis is
    zoomed: it starts at 0.78 (keeping the zone edges 0.84-0.96 and the 0.90 pass mark in view) and is extended down
    (in steps of 0.05, never below 0) when a taxon scores lower, so no taxon is clipped.  Empty data -> the default zoom."""
    import math
    vals = [float(v) for v in values if v is not None and not _na(v)]
    lo = POSTERIOR_ZOOM_FLOOR
    if vals:
        m = min(vals)
        if m < lo + 0.02:
            lo = math.floor(m / 0.05 + 1e-9) * 0.05 - 0.02
    return (round(max(0.0, lo), 2), POSTERIOR_ZOOM_TOP)


POSTERIOR_SCALES = (("linear", "Linear zoom"), ("log_error", "Log error (1 − posterior)"))
POSTERIOR_ERR_FLOOR = 1e-4      # a posterior of exactly 1.0 has error 0 (no place on a log axis): it is drawn at this error


def posterior_error(p: float) -> float:
    """'Posterior error' 1 - posterior for the log view, floored at POSTERIOR_ERR_FLOOR (posterior 1.0 -> 1e-4)."""
    return max(1.0 - float(p), POSTERIOR_ERR_FLOOR)


def posterior_log_ylim(values) -> Tuple[float, float]:
    """Inverted y limits (bottom, top) of the log-error view: the bottom is the error of the linear view's floor (so the
    same taxa stay in view), the top sits just under the error floor so floored dots are not cut by the frame."""
    lo, _hi = posterior_ylim(values)
    return (round(1.0 - lo, 3), POSTERIOR_ERR_FLOOR / 2.0)


def _log_error_axis(ax, ylim: Tuple[float, float]) -> None:
    """Inverted log y axis for 1 - posterior: ticks at 1e-4 ... 0.3 labelled with the error value."""
    import matplotlib.ticker as mt
    ax.set_ylim(*sorted(ylim))                           # positive view before the log scale (no matplotlib warning)
    ax.set_yscale("log")
    ax.set_ylim(*ylim)                                   # (bottom = large error, top = small error): high posterior on top
    ticks = [t for t in (1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3) if min(ylim) <= t <= max(ylim)]
    ax.yaxis.set_major_locator(mt.FixedLocator(ticks))
    ax.yaxis.set_major_formatter(mt.FuncFormatter(lambda v, _p: f"{v:g}"))
    ax.yaxis.set_minor_locator(mt.NullLocator())


def _spk(name: str) -> Callable[[AuthPoint], float]:
    return lambda p: p.spoke(name)


SCATTERS: Dict[str, ScatterDef] = {d.key: d for d in (
    ScatterDef("posterior_reads", "Classification evidence: posterior vs reads", "Reads (clade)", "Posterior probability",
               lambda p: float(p.reads), lambda p: p.posterior, zone_color_posterior, "posterior", xlog=True, xlim=None,
               ylim=(-0.03, 1.08), guides="posterior"),
    ScatterDef("damage_breadth", "Authentication: damage vs breadth", "Breadth of coverage",
               "Terminal C→T (pooled first 5 positions)", lambda p: p.breadth, lambda p: p.damage, zone_color_damage_spoke,
               "damage", ylim=(-0.005, 0.32), ypct=True, guides="damage"),
    ScatterDef("damage_breadth_legacy", "Authentication: damage vs breadth", "Breadth of coverage",
               "Mean damage score", lambda p: p.breadth, lambda p: p.damage, zone_color_damage_spoke,
               "damage", ylim=(-0.002, 0.08), ypct=True, guides="damage_legacy"),
    ScatterDef("c_vs_a", "C score vs A score", "C  (classification quality)", "A  (authenticity)",
               lambda p: p.c, lambda p: p.a, zone_color_ca, "ca", guides="ca"),
    ScatterDef("damage_coverage", "Damage vs Coverage (spokes)", "Coverage spoke", "Damage spoke", _spk("Coverage"),
               _spk("Damage"), lambda p: zone_color_spoke(p.spoke("Damage")), "spoke", guides="ca"),
    ScatterDef("posterior_robustness", "Posterior vs Robustness (spokes)", "Robustness spoke", "Posterior spoke",
               _spk("Robustness"), _spk("Posterior"), lambda p: zone_color_spoke(p.spoke("Posterior")), "spoke",
               guides="ca"),
    ScatterDef("reads_identity", "Reads vs Identity (spokes)", "Reads spoke", "Identity spoke", _spk("Reads"),
               _spk("Identity"), lambda p: zone_color_spoke(p.spoke("Identity")), "spoke", guides="ca"),
    ScatterDef("blank_damage", "Blank control vs Damage (spokes)", "Blank ctrl spoke", "Damage spoke", _spk("Blank ctrl"),
               _spk("Damage"), lambda p: zone_color_spoke(p.spoke("Blank ctrl")), "spoke", guides="ca"),
)}


def fit_font(text: str, size: float, avail_in: float, bold: bool = False, floor: float = 4.5) -> float:
    """Font size (pt) that keeps ``text`` within ``avail_in`` inches (DejaVu Sans averages ~0.56 em per character,
    0.62 when bold); never above ``size``, never below ``floor``."""
    per = 0.62 if bold else 0.56
    need = max(1, len(text)) * per
    return float(max(floor, min(size, avail_in * 72.0 / need)))


_YLABEL_SHORT = {"posterior_reads": "Posterior", "damage_breadth": "Terminal C→T", "damage_breadth_legacy": "Mean damage",
                 "c_vs_a": "A", "damage_coverage": "Damage spoke", "posterior_robustness": "Posterior spoke",
                 "reads_identity": "Identity spoke", "blank_damage": "Damage spoke"}


def _zbox(style: PlotStyle) -> Dict[str, Any]:
    """Backing plate that keeps a zone label readable where markers pass behind it."""
    return dict(boxstyle="round,pad=0.15", facecolor=style.axes_bg, edgecolor="none", alpha=0.78)


def _guides(ax, kind: str, style: PlotStyle, fs: float, corner_labels: bool, xm: Optional["XMetric"] = None) -> List[Any]:
    arts = []
    if kind == "posterior":
        # the RELIC Posterior spoke's zone edges, drawn at their raw-posterior equivalents (see posterior_zones); the
        # band words are in the figure legend (the edges are only ~0.04 apart, too close for in-plot labels)
        for i, (lo, _w, col) in enumerate(POSTERIOR_BANDS[:-1]):
            ax.axhline(lo, color=col, linewidth=0.8, linestyle="--", alpha=0.8, zorder=2)
        # the evidence tier's Posterior pass mark is a RULE, not a colour zone: a separate dotted line
        ax.axhline(TIER_PASS_MARK, color=style.fg, linewidth=0.9, linestyle=":", alpha=0.85, zorder=3)
        if corner_labels:
            arts.append(ax.text(0.985, TIER_PASS_MARK, TIER_PASS_MARK_LABEL,
                                transform=ax.get_yaxis_transform(), fontsize=5.0 * fs, color=style.fg, va="center",
                                ha="right", zorder=6, bbox=_zbox(style)))
    elif kind == "posterior_err":
        # the same RELIC zone edges and tier pass mark as the linear view, converted to error = 1 - posterior (0.84 -> 0.16)
        for i, (lo, _w, col) in enumerate(POSTERIOR_BANDS[:-1]):
            ax.axhline(1.0 - lo, color=col, linewidth=0.8, linestyle="--", alpha=0.8, zorder=2)
        ax.axhline(1.0 - TIER_PASS_MARK, color=style.fg, linewidth=0.9, linestyle=":", alpha=0.85, zorder=3)
        if corner_labels:
            arts.append(ax.text(0.985, 1.0 - TIER_PASS_MARK, TIER_PASS_MARK_LABEL + f" = error {1.0 - TIER_PASS_MARK:.2f}",
                                transform=ax.get_yaxis_transform(), fontsize=5.0 * fs, color=style.fg, va="center",
                                ha="right", zorder=6, bbox=_zbox(style)))
    elif kind in ("damage", "damage_legacy"):
        thr = (DMG_LOW, DMG_MID, DMG_HIGH) if kind == "damage" else DMG_LEGACY
        # raw terminal C->T guides: neutral ink (dot colours are the Damage spoke zones, not these bands) and labelled raw
        what = "raw C→T" if kind == "damage" else "raw mean damage"
        for v, ls in ((thr[0], ":"), (thr[1], "--"), (thr[2], "-.")):
            ax.axhline(v, color=style.dim, linewidth=0.8, linestyle=ls, alpha=0.75, zorder=2)
            if corner_labels:
                arts.append(ax.text(0.5, v, f"{what} {v * 100:g}%", transform=ax.get_yaxis_transform(),
                                    fontsize=4.6 * fs, color=style.dim, va="bottom", ha="center", zorder=5))
        xm = xm or XMETRICS["breadth"]
        if xm.thr is not None:
            ax.axvline(xm.thr[0], color=style.dim, linewidth=0.8, linestyle=":", alpha=0.6, zorder=2)
            ax.axvline(xm.thr[1], color=style.dim, linewidth=0.8, linestyle="--", alpha=0.5, zorder=2)
        # W67: the captions name the plotted x metric ("low breadth", "weak coverage evidence"); they no longer
        # assert "poor coverage" for a metric that is not about coverage quality
        axw_in = ax.get_position().width * ax.figure.get_figwidth()
        if corner_labels and xm.thr is not None and axw_in >= 1.9:      # a narrow axes keeps the legend only
            for (x, y, s, c, ha, va) in ((0.985, 0.985, f"Damaged,\n{xm.hi_word}", style.fg, "right", "top"),
                                         (0.015, 0.985, f"Damaged,\n{xm.lo_word}", style.fg, "left", "top"),
                                         (0.015, 0.015, f"Little damage,\n{xm.lo_word}", style.fg, "left", "bottom"),
                                         (0.985, 0.015, f"Little damage,\n{xm.hi_word}", style.fg, "right", "bottom")):
                arts.append(ax.text(x, y, s, transform=ax.transAxes, fontsize=5.5 * fs, color=c,
                                    ha=ha, va=va, fontweight="bold", zorder=6, bbox=_zbox(style)))
    elif kind == "ca":
        for v in (0.2, 0.4, 0.6, 0.8):
            ax.axhline(v, color=style.dim, linewidth=0.5, linestyle=":", alpha=0.45, zorder=2)
            ax.axvline(v, color=style.dim, linewidth=0.5, linestyle=":", alpha=0.45, zorder=2)
    return arts


def render_scatter(fig, pts: Sequence[AuthPoint], key: str, cfg: ViewConfig, style: PlotStyle,
                   highlight: Sequence[str] = (), corner_labels: bool = True, show_legend: bool = True,
                   ax=None, title: Optional[str] = None, label_k: Optional[int] = None,
                   show_title: bool = True, jobs: Optional[list] = None, size_by: Optional[str] = None,
                   colors: Optional[Dict[str, str]] = None) -> RenderInfo:
    """One scatter into ``ax`` (or a fresh axes filling ``fig``).  Colour = zone | tier | kingdom, size = reads (or
    breadth on the posterior-vs-reads plot; fixed when ``cfg.dot_mode == 'fixed'``), the top ``label_k`` taxa by
    reads are labelled (collision-free), the rest are available on hover.  The damage plots take their x axis from
    ``cfg.x_metric`` (W67)."""
    d = SCATTERS[key]
    own = ax is None
    colors = colors or getattr(cfg, "colors", None) or None
    if own:
        clear_figure(fig)
        fig.set_facecolor(style.fig_bg)
        ax = fig.add_subplot(111)
    fs = cfg.font_scale
    style_axes(ax, style, fs)
    info = RenderInfo()
    is_dmg = key in ("damage_breadth", "damage_breadth_legacy")
    xm = xmetric_for(cfg) if is_dmg else None
    fell_back = None
    if is_dmg and xm.key != "breadth" and len(pts) and not any(not _na(xm.value(p)) for p in pts) \
            and any(not _na(p.breadth) for p in pts):
        # none of these taxa has the chosen coverage measure (old file / no coordinate evidence): show breadth instead
        # of an empty plot, and say so
        fell_back, xm = xm, XMETRICS["breadth"]
    xfn = xm.value if is_dmg else d.x
    zone_fn = zone_color_damage_spoke if is_dmg else d.zone_fn      # dot colour = the Damage wedge's zone (not raw bands)
    xlabel = xm.axis if is_dmg else d.xlabel
    xlim = (xm.xlim if is_dmg else d.xlim)
    xlog = (xm.xlog if is_dmg else d.xlog)
    if size_by is None:
        size_by = "breadth" if key == "posterior_reads" else "reads"
    ok = [p for p in pts if not (_na(xfn(p)) or _na(d.y(p)) or (xlog and is_dmg and xfn(p) <= 0))]
    info.n_missing = len(pts) - len(ok)
    info.n_plotted = len(ok)
    avail_in = max(0.6, ax.get_position().width * fig.get_figwidth() * 0.82)     # width the axes will really get
    ax.set_xlabel(xlabel, fontsize=fit_font(xlabel, 7 * fs, avail_in))
    # a long y label would be clipped on a short figure: use the compact wording below ~3 in of height
    ylab = d.ylabel
    zoom_ylim = None
    log_err = key == "posterior_reads" and str(getattr(cfg, "posterior_scale", "linear")) == "log_error"
    if log_err:
        zoom_ylim = posterior_log_ylim([d.y(p) for p in ok])
        # "<=" with a float tolerance: posterior 0.9999 has error 1.0000000000000009e-4 and IS drawn at the floor
        n_floor = sum(1 for p in ok if 1.0 - float(d.y(p)) <= POSTERIOR_ERR_FLOOR * (1.0 + 1e-9))
        ylab = ("1 − posterior (log, better = up)" if fig.get_figheight() < 3.0
                else "Posterior error, 1 − posterior (log scale; top = most certain)")
    elif key == "posterior_reads":
        zoom_ylim = posterior_ylim([d.y(p) for p in ok])
        zoomed = zoom_ylim[0] > 0.0
        if fig.get_figheight() < 3.0:
            ylab = f"Posterior (from {zoom_ylim[0]:.2f})" if zoomed else "Posterior"
        else:
            ylab = f"{ylab} (y axis starts at {zoom_ylim[0]:.2f})" if zoomed else ylab
    elif fig.get_figheight() < 3.0:
        ylab = _YLABEL_SHORT.get(key, ylab)
    ax.set_ylabel(ylab, fontsize=fit_font(ylab, 7 * fs, max(0.6, fig.get_figheight() * ax.get_position().height * 0.8)))
    if show_title and cfg.show_title:
        ttl = title or (f"Authentication: {'C→T' if key == 'damage_breadth' else 'damage score'} vs {xm.short}"
                        if is_dmg else d.title)
        ax.set_title(ttl, fontsize=fit_font(ttl, 8 * fs, avail_in, bold=True), fontweight="bold", pad=3)
    if d.ypct:
        _pct_axis(ax, "y")
    xs = np.array([xfn(p) for p in ok], dtype=float)
    ys = np.array([d.y(p) for p in ok], dtype=float)
    if log_err:
        ys = np.array([posterior_error(v) for v in ys], dtype=float)
    if xlog and is_dmg:
        _log_depth_axis(ax, list(xs))
    elif xlog and len(xs):
        _log_reads_axis(ax, list(xs), "x")
    elif xlim:
        ax.set_xlim(*xlim)
    if log_err:
        _log_error_axis(ax, zoom_ylim)
    elif zoom_ylim is not None:
        ax.set_ylim(*zoom_ylim)
    elif d.ylim:
        ymax = d.ylim[1]
        if d.ypct and len(ys) and ys.max() > ymax * 0.95:
            ymax = float(ys.max()) * 1.12
        ax.set_ylim(d.ylim[0], ymax)
    zone_arts = _guides(ax, "posterior_err" if log_err else d.guides, style, fs, corner_labels, xm)
    if log_err and n_floor and corner_labels:
        ax.text(0.015, 0.985, f"{n_floor} taxa at posterior ≥ {1.0 - POSTERIOR_ERR_FLOOR:.4f} (incl. exactly 1.0) are drawn at error {POSTERIOR_ERR_FLOOR:g}",
                transform=ax.transAxes, fontsize=5.0 * fs, color=style.dim, ha="left", va="top", zorder=6, bbox=_zbox(style))
    if len(ok) == 0:
        ax.text(0.5, 0.5, "no taxa with these measurements", transform=ax.transAxes, ha="center", va="center",
                color=style.dim, fontsize=7 * fs)
        info.note = "empty"
        return info
    draw_density(ax, xs, ys, style, "none" if log_err else cfg.density, xlog=xlog)   # the density layer is linear-axis only
    cols = [(colors or {}).get(p.taxid) or color_of(p, cfg.color_by, zone_fn) for p in ok]
    sizes = dot_sizes(ok, cfg, size_by)
    ax.scatter(xs, ys, c=cols, s=sizes, alpha=0.82, edgecolors=style.fig_bg, linewidths=0.5, zorder=3)
    hl = {str(h) for h in highlight}
    hp = [i for i, p in enumerate(ok) if p.taxid in hl]
    if hp:
        ax.scatter(xs[hp], ys[hp], s=sizes[hp] * 2.6 + 40, facecolors="none", edgecolors=style.fg, linewidths=1.4,
                   zorder=4)
    info.hover.append(HoverLayer(ax, np.column_stack([xs, ys]) if len(xs) else np.zeros((0, 2)),
                                 [p.taxid for p in ok], [p.tooltip() for p in ok]))
    k = cfg.label_k if label_k is None else label_k
    if show_legend and own:
        if colors:
            from matplotlib.lines import Line2D
            hs = [Line2D([], [], marker="o", linestyle="", markersize=5, markerfacecolor=colors[p.taxid],
                         markeredgecolor=style.fig_bg, label=_short(p.name, 22)) for p in ok if p.taxid in colors][:12]
            hs.append(Line2D([], [], linestyle="", label=size_legend_label(cfg, size_by)))
        else:
            hs = legend_handles(ok, cfg.color_by, d.zone_kind, style, size_label=size_legend_label(cfg, size_by),
                                xm=xm)
        # W67: the one-line footnote naming the x metric rides on the legend (as its title), so it sits right under the
        # plot and can never collide with the legend
        foot = xm.foot if is_dmg else (POSTERIOR_LEGEND_TITLE if d.zone_kind == "posterior" and cfg.color_by == "zone" else None)
        if log_err:
            foot = ((foot + " ") if foot else "") + "Log view: y = 1 − posterior, axis inverted (top = posterior 1.0)."
        if fell_back is not None:
            foot = f"{fell_back.short} not available for these taxa; showing " + xm.foot
        tfs = None
        if foot:
            import textwrap
            tfs = 5.4 * fs
            per_line = max(24, int(fig.get_figwidth() * 72 * 0.80 / (0.56 * tfs)))
            foot = "\n".join(textwrap.wrap(foot, per_line)) if len(foot) > per_line else foot   # never wider than the figure
        _legend(fig, hs, style, fs, ncol=min(7, max(2, len(hs))), title=foot, tfs=tfs)
    if k > 0:
        order = sorted(range(len(ok)), key=lambda i: (-ok[i].reads, ok[i].name))
        first = [i for i in order if ok[i].taxid in hl] + [i for i in order if ok[i].taxid not in hl]
        items = [(xs[i], ys[i], _short(ok[i].name), _ink(cols[i], style)) for i in first]
        queue_labels(jobs, ax, items, style, fs, k, np.column_stack([xs, ys]))
    return info


def render_pair(fig, pts_left: Sequence[AuthPoint], pts_right: Sequence[AuthPoint], right_key: str,
                cfg: ViewConfig, style: PlotStyle, highlight: Sequence[str] = (),
                label_k: Optional[int] = None,
                colors: Optional[Dict[str, str]] = None, left_key: str = "posterior_reads"
                ) -> Tuple[RenderInfo, RenderInfo]:
    """Two scatter plots side by side on one constrained-layout figure (the original posterior-vs-reads | damage-vs-x
    pair by default; the GUI now uses one figure per slot, see gui/auth_panel): axis titles, y labels and the legend
    (OUTSIDE the axes, under both plots) can never collide or be clipped."""
    clear_figure(fig)
    fig.set_facecolor(style.fig_bg)
    ax1, ax2 = fig.subplots(1, 2)
    jobs: List[Any] = []
    left = render_scatter(fig, pts_left, left_key, cfg, style, highlight, ax=ax1, show_legend=False,
                          jobs=jobs, label_k=label_k,
                          title=("Classification Evidence" if left_key == "posterior_reads" else None),
                          colors=colors)
    right = render_scatter(fig, pts_right, right_key, cfg, style, highlight, ax=ax2, show_legend=False, jobs=jobs,
                           label_k=label_k, colors=colors, title=None)
    if colors:
        from matplotlib.lines import Line2D
        hs = [Line2D([], [], marker="o", linestyle="", markersize=5, markerfacecolor=colors[p.taxid],
                     markeredgecolor=style.fig_bg, label=_short(p.name, 22)) for p in pts_left if p.taxid in colors][:12]
        hs.append(Line2D([], [], linestyle="", label="size ∝ breadth (left), reads (right)"))
        _legend(fig, hs, style, cfg.font_scale, ncol=min(4, len(hs)))
    else:
        hs = legend_handles(list(pts_left) + list(pts_right), cfg.color_by,
                            SCATTERS[left_key].zone_kind if cfg.color_by == "zone" else "", style,
                            size_label=("size ∝ breadth (left), reads (right)" if cfg.dot_mode != "fixed"
                                        else size_legend_label(cfg)))
        _legend(fig, hs, style, cfg.font_scale, ncol=min(8, len(hs)),
                title=(POSTERIOR_LEGEND_TITLE if left_key == "posterior_reads" else "Zone (left plot dots)")
                if cfg.color_by == "zone" else None)
    run_label_jobs(jobs)
    return left, right


def _short(name: str, n: int = 24) -> str:
    return name if len(name) <= n else name[: n - 1].rstrip() + "…"


# ── profile (per kingdom) ────────────────────────────────────────────────────

PROFILE_AXES = {
    "breadth": ("Breadth of coverage", lambda p: p.breadth, False, (-0.02, 1.04), False),
    "reads": ("Reads (clade)", lambda p: float(p.reads), True, None, False),
    "damage": ("Terminal C→T (first 5 positions)", lambda p: p.damage, False, (-0.005, 0.32), True),
    "posterior": ("Posterior probability", lambda p: p.posterior, False, (-0.03, 1.08), False),
    "c": ("C score", lambda p: p.c, False, (-0.03, 1.06), False),
    "a": ("A score", lambda p: p.a, False, (-0.03, 1.06), False),
}


def render_profile(fig, pts: Sequence[AuthPoint], cfg: ViewConfig, style: PlotStyle, x: str = "breadth",
                   y: str = "damage", highlight: Sequence[str] = (), title: str = "") -> RenderInfo:
    """Whole taxonomic profile per kingdom: one small panel per kingdom (shared axes) or one panel coloured by
    kingdom; optional density gradient; the biggest taxa of each panel are labelled."""
    clear_figure(fig)
    fig.set_facecolor(style.fig_bg)
    fs = cfg.font_scale
    jobs: List[Any] = []
    xl, xf, xlog, xlim, xpct = PROFILE_AXES[x]
    yl, yf, ylog, ylim, ypct = PROFILE_AXES[y]
    depth_x = False
    if x == "breadth":                                   # W67: the damage profile follows the x-metric choice too
        _xm = xmetric_for(cfg)
        xl, xf, xlim = _xm.axis, _xm.value, _xm.xlim
        depth_x = xlog = _xm.xlog
    ok = [p for p in pts if not (_na(xf(p)) or _na(yf(p)) or (depth_x and xf(p) <= 0))]
    if y == "posterior":                         # same zoomed axis as the posterior-vs-reads scatter (nearly all taxa are 0.9-1.0)
        ylim = posterior_ylim([yf(p) for p in ok])
    info = RenderInfo(n_plotted=len(ok), n_missing=len(pts) - len(ok))
    kings = [k for k in KINGDOM_NAMES if any(p.kingdom == k for p in ok)]
    hl = {str(h) for h in highlight}

    def setup(ax, show_x: bool, show_y: bool):
        style_axes(ax, style, fs * (0.9 if len(kings) > 1 else 1.0))
        if xlog and ok and depth_x:
            _log_depth_axis(ax, [xf(p) for p in ok])
        elif xlog and ok:
            _log_reads_axis(ax, [xf(p) for p in ok], "x")
        elif xlim:
            ax.set_xlim(*xlim)
        if ylim:
            ax.set_ylim(*ylim)
        if xpct:
            _pct_axis(ax, "x")
        if ypct:
            _pct_axis(ax, "y")
        if show_x:
            ax.set_xlabel(xl, fontsize=7 * fs)
        if show_y:
            ax.set_ylabel(yl + (f" (from {ylim[0]:.2f})" if y == "posterior" and ylim and ylim[0] > 0 else ""), fontsize=7 * fs)

    def fill(ax, group: List[AuthPoint], color_by: str):
        if not group:
            return
        xs = np.array([xf(p) for p in group], float)
        ys = np.array([yf(p) for p in group], float)
        draw_density(ax, xs, ys, style, cfg.density, xlog=xlog)
        cols = [color_of(p, color_by, lambda q: KINGDOM_COLORS.get(q.kingdom, UNGRADED_COLOR)) for p in group]
        ax.scatter(xs, ys, c=cols, s=dot_sizes(group, cfg, "reads", 0.7), alpha=0.8, edgecolors=style.fig_bg,
                   linewidths=0.4, zorder=3)
        hp = [i for i, p in enumerate(group) if p.taxid in hl]
        if hp:
            ax.scatter(xs[hp], ys[hp], s=90, facecolors="none", edgecolors=style.fg, linewidths=1.3, zorder=4)
        info.hover.append(HoverLayer(ax, np.column_stack([xs, ys]), [p.taxid for p in group],
                                     [p.tooltip() for p in group]))

    if not ok:
        ax = fig.add_subplot(111)
        style_axes(ax, style, fs)
        ax.text(0.5, 0.5, "no taxa with these measurements", transform=ax.transAxes, ha="center", va="center",
                color=style.dim, fontsize=7 * fs)
        return info
    if cfg.layout == "colour" or len(kings) <= 1:
        ax = fig.add_subplot(111)
        setup(ax, True, True)
        fill(ax, ok, "kingdom" if cfg.color_by == "kingdom" or cfg.layout == "colour" else cfg.color_by)
        if cfg.show_title:
            ax.set_title(title or f"{yl.split(' (')[0]} vs {xl.split(' (')[0]}", fontsize=8 * fs, fontweight="bold",
                         pad=3)
        if cfg.label_k > 0:
            order = sorted(ok, key=lambda p: (-p.reads, p.name))
            cols = {p.taxid: _ink(KINGDOM_COLORS.get(p.kingdom, UNGRADED_COLOR), style) for p in ok}
            queue_labels(jobs, ax, [(xf(p), yf(p), _short(p.name), cols[p.taxid]) for p in order], style, fs,
                         cfg.label_k, np.column_stack([[xf(p) for p in ok], [yf(p) for p in ok]]))
        from matplotlib.lines import Line2D
        hs = [Line2D([], [], marker="o", linestyle="", markersize=5, markerfacecolor=KINGDOM_COLORS[k],
                     markeredgecolor=style.fig_bg, label=k) for k in kings]
        hs.append(Line2D([], [], linestyle="", label=size_legend_label(cfg)))
        _legend(fig, hs, style, fs, ncol=min(8, len(hs)))
        run_label_jobs(jobs)
        return info
    n = len(kings)
    ncol = 2 if n <= 4 else 3
    nrow = int(math.ceil(n / ncol))
    axes = fig.subplots(nrow, ncol, squeeze=False, sharex=True, sharey=True)
    flat = [a for row in axes for a in row]
    for i, ax in enumerate(flat):
        if i >= n:
            ax.set_visible(False)
            continue
        k = kings[i]
        grp = [p for p in ok if p.kingdom == k]
        setup(ax, i >= (nrow - 1) * ncol or i + ncol >= n, i % ncol == 0)
        fill(ax, grp, cfg.color_by if cfg.color_by in ("tier",) else "kingdom")
        ax.set_title(f"{k} (n={len(grp)})", fontsize=7.5 * fs, fontweight="bold", pad=2, color=style.fg)
        if cfg.label_k > 0:
            order = sorted(grp, key=lambda p: (-p.reads, p.name))
            cc = (lambda p: _ink(TIER_COLORS.get(p.tier, UNGRADED_COLOR), style)) if cfg.color_by == "tier" \
                else (lambda p: _ink(KINGDOM_COLORS.get(p.kingdom, UNGRADED_COLOR), style))
            queue_labels(jobs, ax, [(xf(p), yf(p), _short(p.name, 18), cc(p)) for p in order], style, fs * 0.9,
                         min(3, cfg.label_k), np.column_stack([[xf(p) for p in grp], [yf(p) for p in grp]]))
    if title:
        fig.suptitle(title, fontsize=8 * fs, fontweight="bold", color=style.fg)
    _legend(fig, legend_handles(ok, "tier" if cfg.color_by == "tier" else "kingdom", "", style,
                                size_label=size_legend_label(cfg)), style, fs, ncol=8)
    run_label_jobs(jobs)
    return info


# ── spoke small multiples ────────────────────────────────────────────────────

def _spoke_cmap():
    from matplotlib.colors import BoundaryNorm, ListedColormap
    cols = [COL_ZONE[n] for n in ("red", "orange", "yellow", "yellow_green", "green")]
    return ListedColormap(cols), BoundaryNorm([0, 0.2, 0.4, 0.6, 0.8, 1.0001], 5)


def render_heatstrip(fig, pts: Sequence[AuthPoint], cfg: ViewConfig, style: PlotStyle,
                     highlight: Sequence[str] = ()) -> RenderInfo:
    """Rows = the top N taxa by reads, columns = the seven spokes + C + A, cells in the spider's zone colours
    (vector cells; N/A shown as a dash)."""
    from .figure_export import vector_matrix, heatmap_label
    clear_figure(fig)
    fig.set_facecolor(style.fig_bg)
    fs = cfg.font_scale
    top = sorted(pts, key=lambda p: (-p.reads, p.name))[:max(1, min(60, int(cfg.n)))]
    info = RenderInfo(n_plotted=len(top))
    ax = fig.add_subplot(111)
    style_axes(ax, style, fs)
    ax.grid(False)
    if not top:
        ax.text(0.5, 0.5, "no taxa", transform=ax.transAxes, ha="center", va="center", color=style.dim)
        return info
    cols = list(SPOKE_SHORT) + ["C", "A"]
    data = np.array([list(p.spokes) + [p.c, p.a] for p in top], dtype=float)
    cmap, norm = _spoke_cmap()
    vector_matrix(ax, data, cmap=cmap, vmin=0, vmax=1)
    ax.collections[-1].set_norm(norm)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, fontsize=6.5 * fs)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(top)))
    hl = {str(h) for h in highlight}
    ax.set_yticklabels([heatmap_label(f"{TIER_GLYPHS.get(p.tier, '·') if p.tier is not None else '·'} {p.name}", 28)
                        for p in top], fontsize=min(6.5, 120 / max(6, len(top))) * fs)
    for tl, p in zip(ax.get_yticklabels(), top):
        tl.set_color(_ink(TIER_COLORS.get(p.tier, UNGRADED_COLOR), style))
        if p.taxid in hl:
            tl.set_fontweight("bold")
    for (i, j), v in np.ndenumerate(data):
        txt = "–" if math.isnan(v) else f"{v:.2f}"
        ax.text(j, i, txt, ha="center", va="center", fontsize=min(6.0, 90 / max(6, len(top))) * fs, color="#111111",
                gid="on_cell")
    ax.axvline(6.5, color=style.fig_bg, linewidth=2.0)
    ax.tick_params(length=0)
    if cfg.show_title:
        ax.set_title("Spokes, C and A of top taxa", fontsize=8 * fs, fontweight="bold", pad=16)
    return info


def render_radars(fig, pts: Sequence[AuthPoint], cfg: ViewConfig, style: PlotStyle,
                  highlight: Sequence[str] = ()) -> RenderInfo:
    """Mini radar charts (the seven spokes) for the top taxa, outline coloured by evidence tier."""
    clear_figure(fig)
    fig.set_facecolor(style.fig_bg)
    fs = cfg.font_scale
    fw, fh = fig.get_size_inches()
    cap = max(4, int(fw * fh / 1.6))                 # as many mini charts as the card can hold legibly
    top = sorted(pts, key=lambda p: (-p.reads, p.name))[:max(1, min(24, cap, int(cfg.n)))]
    info = RenderInfo(n_plotted=len(top))
    if not top:
        ax = fig.add_subplot(111)
        style_axes(ax, style, fs)
        ax.text(0.5, 0.5, "no taxa", transform=ax.transAxes, ha="center", va="center", color=style.dim)
        return info
    n = len(top)
    ncol = min(6, max(1, int(math.ceil(math.sqrt(n * 1.5)))))
    nrow = int(math.ceil(n / ncol))
    ang = np.linspace(0, 2 * np.pi, len(SPOKE_NAMES), endpoint=False)
    for i, p in enumerate(top):
        ax = fig.add_subplot(nrow, ncol, i + 1, projection="polar")
        ax.set_facecolor(style.axes_bg)
        ax.set_ylim(0, 1)
        ax.set_yticks([0.5, 1.0])
        ax.set_yticklabels([])
        ax.set_xticks(ang)
        ax.set_xticklabels([s[:2] for s in SPOKE_SHORT], fontsize=5 * fs, color=style.dim)
        ax.grid(color=style.grid, alpha=0.5, linewidth=0.5)
        ax.spines["polar"].set_color(style.spine)
        vals = np.array([0.0 if _na(v) else v for v in p.spokes], float)
        col = TIER_COLORS.get(p.tier, UNGRADED_COLOR) if p.tier is not None else UNGRADED_COLOR
        ax.plot(np.r_[ang, ang[:1]], np.r_[vals, vals[:1]], color=col, linewidth=1.2)
        ax.fill(ang, vals, color=col, alpha=0.30)
        for a_, v in zip(ang, p.spokes):
            if _na(v):
                ax.plot([a_], [0.0], marker="x", color=style.dim, markersize=3)
        tsz = min(6.0 * fs, max(3.6, fw * 72.0 / ncol / (0.62 * 14)))
        ax.set_title(_short(p.name, 14), fontsize=tsz, pad=4, color=style.fg,
                     fontweight="bold" if p.taxid in {str(h) for h in highlight} else "normal")
    fig.suptitle("Spokes (Dmg Cov Post Rds Blk Rob Idn); outline = tier", fontsize=min(7 * fs, fw * 72 / 52),
                 color=style.fg)
    return info


# ── card registry (GUI strip + docs) ─────────────────────────────────────────

@dataclass(frozen=True)
class CardSpec:
    key: str
    title: str
    family: str                       # 'Profile' | 'Spokes' | 'Scores' | 'Classification' | 'Damage'
    render: Callable[..., RenderInfo]
    uses: Tuple[str, ...]             # settings that matter: color_by density rank min_reads label_k n layout dots x_metric
    group: str = ""                   # W67: the drop-down group: Classification | Damage | Spokes | Profiles
    whole: bool = False               # True: always the whole (filtered) profile (kingdom panels, heat strip, radars)


def _r_scatter(key):
    return lambda fig, pts, cfg, style, hl=(): render_scatter(fig, pts, key, cfg, style, hl)


def _r_damage(fig, pts, cfg, style, hl=()):
    """Terminal C->T vs the chosen x metric; legacy files (no pooled terminal rate) fall back to the mean damage score."""
    return render_scatter(fig, pts, "damage_breadth_legacy" if cfg.damage_legacy else "damage_breadth", cfg, style, hl)


_SC = ("color_by", "density", "rank", "min_reads", "label_k", "dots")
_PR = ("color_by", "density", "rank", "min_reads", "label_k", "layout", "dots")

CARDS: Tuple[CardSpec, ...] = (
    CardSpec("posterior_reads", "Classification evidence: posterior vs reads", "Classification",
             _r_scatter("posterior_reads"), _SC + ("post_scale",), group="Classification"),
    CardSpec("damage_breadth", "Authentication: terminal C→T vs coverage", "Damage", _r_damage, _SC + ("x_metric",),
             group="Damage"),
    CardSpec("damage_coverage", "Damage vs Coverage", "Spokes", _r_scatter("damage_coverage"), _SC, group="Damage"),
    CardSpec("blank_damage", "Blank control vs Damage", "Spokes", _r_scatter("blank_damage"), _SC, group="Damage"),
    CardSpec("c_vs_a", "C score vs A score", "Scores", _r_scatter("c_vs_a"), _SC, group="Spokes"),
    CardSpec("posterior_robustness", "Posterior vs Robustness", "Spokes", _r_scatter("posterior_robustness"), _SC,
             group="Spokes"),
    CardSpec("reads_identity", "Reads vs Identity", "Spokes", _r_scatter("reads_identity"), _SC, group="Spokes"),
    CardSpec("heatstrip", "Spoke heat strip, top taxa", "Spokes",
             lambda fig, pts, cfg, style, hl=(): render_heatstrip(fig, pts, cfg, style, hl), ("rank", "min_reads", "n"),
             group="Spokes", whole=True),
    CardSpec("radars", "Spoke radars, top taxa", "Spokes",
             lambda fig, pts, cfg, style, hl=(): render_radars(fig, pts, cfg, style, hl), ("rank", "min_reads", "n"),
             group="Spokes", whole=True),
    CardSpec("profile_damage_breadth", "Profile: damage vs coverage, by kingdom", "Profile",
             lambda fig, pts, cfg, style, hl=(): render_profile(fig, pts, cfg, style, "breadth", "damage", hl),
             _PR + ("x_metric",), group="Profiles", whole=True),
    CardSpec("profile_posterior_reads", "Profile: posterior vs reads, by kingdom", "Profile",
             lambda fig, pts, cfg, style, hl=(): render_profile(fig, pts, cfg, style, "reads", "posterior", hl),
             _PR, group="Profiles", whole=True),
    CardSpec("profile_c_a", "Profile: C vs A, by kingdom", "Profile",
             lambda fig, pts, cfg, style, hl=(): render_profile(fig, pts, cfg, style, "c", "a", hl),
             _PR, group="Profiles", whole=True),
)
CARD_GROUPS = ("Classification", "Damage", "Spokes", "Profiles")
MAIN_DEFAULTS = ("posterior_reads", "damage_breadth")
CARD_BY_KEY: Dict[str, CardSpec] = {c.key: c for c in CARDS}


def filter_for_cards(points: Sequence[AuthPoint], cfg: ViewConfig) -> List[AuthPoint]:
    """Profile cards always show the whole (filtered) profile, not just the selected node: rank / min-reads / clade
    filters of the view apply; N only cuts the top-N heat strip and radar cards."""
    pool = [p for p in points if rank_ok(p.rank, cfg.rank) and p.reads >= max(1, cfg.min_reads)]
    if cfg.mode in ("top_clade", "kingdom"):
        pool = [p for p in pool if p.kingdom == cfg.clade]
    if cfg.mode == "top_reads":
        pool = sorted(pool, key=lambda p: (-p.reads, p.name))[:max(1, int(cfg.n))]
    return pool


# ── end-of-run / post-hoc PDF ────────────────────────────────────────────────

PDF_PAGE = (11.0, 8.5)
PDF_KINDS = (("posterior_reads", "Posterior vs reads"), ("damage_breadth", "Damage vs coverage"),
             ("c_vs_a", "C score vs A score"))


def _top_labels_per_group(pts: Sequence[AuthPoint], k: int) -> set:
    keep = set()
    for kd in KINGDOM_NAMES:
        grp = sorted([p for p in pts if p.kingdom == kd], key=lambda p: (-p.reads, -(0 if _na(p.c) else p.c), p.name))
        keep.update(p.taxid for p in grp[:k])
    return keep


# W69: --x-metric choices of `fillet auth-overview` -> XMETRICS keys (the default is the Coverage spoke, as in the GUI)
CLI_XMETRICS = {"spoke": "coverage_spoke", "breadth": "breadth", "bins": "bin_evenness", "obs-exp": "breadth_ratio",
                "depth": "depth"}


def resolve_xmetric(name: Optional[str]) -> str:
    """Accept a CLI alias (spoke|breadth|bins|obs-exp|depth) or an XMETRICS key; unknown -> ValueError."""
    n = (name or "spoke").strip().lower()
    if n in CLI_XMETRICS:
        return CLI_XMETRICS[n]
    if n in XMETRICS:
        return n
    raise ValueError(f"unknown x metric {name!r}; choose one of {', '.join(CLI_XMETRICS)}")


def _overview_foot(x_metric: str) -> str:
    """W69: footnote naming the x metric of the damage-vs-coverage plots (legend title)."""
    return "Damage plot " + XMETRICS[x_metric].foot


def _render_page_combined(pts, style, title, label_k, x_metric="coverage_spoke"):
    fig = new_figure(*PDF_PAGE, style=style, dpi=72)
    cfg = ViewConfig(mode="kingdom", color_by="tier", label_k=label_k, rank="all", font_scale=1.1, x_metric=x_metric)
    axes = fig.subplots(1, 3)
    jobs: List[Any] = []
    for ax, (key, _lbl) in zip(axes, PDF_KINDS):
        render_scatter(fig, pts, key, cfg, style, ax=ax, corner_labels=True, show_legend=False, title=_lbl,
                       label_k=label_k, jobs=jobs)
    _legend(fig, legend_handles(pts, "tier", "", style), style, 1.1, ncol=8, title=_overview_foot(x_metric))
    fig.suptitle(title, fontsize=11, fontweight="bold", color=style.fg)
    run_label_jobs(jobs)
    return fig


def _render_page_kingdoms(pts, style, key, title, label_k, x_metric="coverage_spoke"):
    fig = new_figure(*PDF_PAGE, style=style, dpi=72)
    cfg = ViewConfig(mode="kingdom", color_by="tier", label_k=label_k, rank="all", font_scale=0.9, x_metric=x_metric)
    kings = [k for k in KINGDOM_NAMES if any(p.kingdom == k for p in pts)]
    panels = ["All kingdoms"] + kings
    ncol = 3 if len(panels) <= 6 else 4
    nrow = int(math.ceil(len(panels) / ncol))
    axes = fig.subplots(nrow, ncol, squeeze=False)
    flat = [a for row in axes for a in row]
    jobs: List[Any] = []
    for i, ax in enumerate(flat):
        if i >= len(panels):
            ax.set_visible(False)
            continue
        name = panels[i]
        grp = list(pts) if i == 0 else [p for p in pts if p.kingdom == name]
        n = len(grp)
        render_scatter(fig, grp, key, cfg, style, ax=ax, corner_labels=False, show_legend=False,
                       title=f"{name} (n={n})", label_k=(label_k if i else label_k * 2), jobs=jobs)
        if i % ncol:
            ax.set_ylabel("")
        if i + ncol < len(panels):
            ax.set_xlabel("")
    _legend(fig, legend_handles(pts, "tier", "", style), style, 1.0, ncol=8,
            title=(_overview_foot(x_metric) if key.startswith("damage") else None))
    fig.suptitle(title, fontsize=11, fontweight="bold", color=style.fg)
    run_label_jobs(jobs)
    return fig


def _wrap(s: str, n: int) -> List[str]:
    import textwrap
    return textwrap.wrap(s, n) or [""]


def _render_legend_page(pts, style, source, x_metric="coverage_spoke"):
    from matplotlib.figure import Figure
    fig = Figure(figsize=PDF_PAGE, dpi=72, facecolor=style.fig_bg)
    ax = fig.add_axes([0.05, 0.04, 0.9, 0.9])
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    y = 0.98
    ax.text(0.0, y, "How to read the authenticity overview", fontsize=14, fontweight="bold", color=style.fg, va="top")
    y -= 0.07
    ax.text(0.0, y, "Evidence tier (point colour). A yes/no tally of evidence lines for the taxon; not a verdict that "
                    "the DNA is ancient.", fontsize=8.5, color=style.fg, va="top")
    y -= 0.045
    for t in TIER_KEYS:
        ax.scatter([0.012], [y - 0.008], s=46, color=TIER_COLORS[t], transform=ax.transAxes, clip_on=False)
        word = TIER_SHORT.get(t, "").split(":")[0]
        ax.text(0.03, y, f"{TIER_GLYPHS[t]} T{t}" if t != 6 else f"{TIER_GLYPHS[6]} flagged", fontsize=8.5, color=style.fg,
                va="top", fontweight="bold")
        ax.text(0.12, y, word, fontsize=8.5, color=style.fg, va="top")
        y -= 0.038
    ax.scatter([0.012], [y - 0.008], s=46, color=UNGRADED_COLOR, transform=ax.transAxes, clip_on=False)
    ax.text(0.03, y, "ungraded", fontsize=8.5, color=style.fg, va="top", fontweight="bold")
    ax.text(0.12, y, "no tier (for example a blank-control row)", fontsize=8.5, color=style.fg, va="top")
    y -= 0.06
    blocks = (
        ("Plots", "Posterior vs reads: mean posterior of the taxon's reads (y) against its clade read count (x, log); "
                  "colours and dashed lines are the RELIC Posterior spoke's zones (0.80 = 0, 1.00 = 1; zone edges at raw 0.84 / 0.88 / 0.92 / 0.96, written as in the plot legend: green above 0.96, yellow-green from 0.92, yellow above 0.88, orange above 0.84); "
                  "the dotted line is the evidence tier's default 0.90 pass mark. "
                  "Damage vs coverage: pooled terminal C->T over the first 5 aligned positions (y) against "
                  + XMETRICS[x_metric].foot.replace("x = ", "") + " (x); dots take the colour of the taxon's Damage spoke zone (grey = not judged); guide lines at raw C->T 2 / 5 / 10 %"
                  + (f" and {XMETRICS[x_metric].thr[0]:g} / {XMETRICS[x_metric].thr[1]:g} on the x axis" if XMETRICS[x_metric].thr else "")
                  + ". Re-run `fillet auth-overview --x-metric spoke|breadth|bins|obs-exp|depth` for another x axis. "
                  "C vs A: the spider chart's two scores (C = classification quality from Coverage, Reads, Posterior, "
                  "Robustness and Identity; A = authenticity from Damage and Blank ctrl; faint lines every 0.2)."),
        ("Size and labels", "Point size grows with the taxon's clade read count. Only the largest taxa of each "
                            "panel are labelled (top 6 per kingdom, top 12 in the combined panels); labels that "
                            "would collide are left out. Colours and numbers come from the same computation as the "
                            "spider chart; see the Spider chart legend in the damage-plots PDF."),
        ("What is plotted", "Every taxon the classifier assigned reads to directly (all ranks), pooled across samples as "
                            "in the Fillet viewer. Taxa without a measured value for a plot's axes (for example no "
                            "terminal-damage estimate, or no blank control for a Blank spoke) are absent from that "
                            "plot only."),
    )
    for head, body in blocks:
        ax.text(0.0, y, head, fontsize=9.5, fontweight="bold", color=style.fg, va="top")
        y -= 0.034
        for line in _wrap(body, 150):
            ax.text(0.0, y, line, fontsize=8, color=style.fg, va="top")
            y -= 0.028
        y -= 0.02
    counts = ", ".join(f"{k} {sum(1 for p in pts if p.kingdom == k)}" for k in KINGDOM_NAMES
                       if any(p.kingdom == k for p in pts))
    ax.text(0.0, max(y, 0.04), f"{len(pts)} taxa: {counts}.   Source: {source}", fontsize=8, color=style.dim, va="top")
    return fig


def write_auth_overview_pdf(points: Sequence[AuthPoint], path: str, title: str = "Authenticity overview",
                            theme: str = "light", source: str = "", top_k: int = 6,
                            x_metric: str = "spoke") -> str:
    """Fully editable vector PDF (live text, Type 42 fonts, no raster) of ALL taxa, kingdom-organised.

    Pages: 1 combined overview (three plots) | one small-multiple page per plot (combined panel + one per kingdom) |
    legend page.  Output only: never touches classification results."""
    import matplotlib
    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from .export_theme import apply_export_theme, normalise_theme, rc_for
    from .figure_export import apply_vector_defaults
    apply_vector_defaults()
    theme = normalise_theme(theme)
    style = export_style(theme)
    pts = list(points)
    xk = resolve_xmetric(x_metric)          # W69: default = Coverage spoke (the GUI's default x)
    with plt.rc_context(rc_for(theme)), PdfPages(str(path)) as pdf:
        figs = [_render_page_combined(pts, style, f"{title} — all taxa", top_k * 2, xk)]
        for key, lbl in PDF_KINDS:
            figs.append(_render_page_kingdoms(pts, style, key, f"{title} — {lbl}, by kingdom", top_k, xk))
        figs.append(_render_legend_page(pts, style, source or "Fillet viewer data", xk))
        for f in figs:
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            if f.canvas is None or not hasattr(f.canvas, "print_figure"):
                FigureCanvasAgg(f)
            pdf.savefig(f, facecolor=style.fig_bg)
    return str(path)


def auth_overview_from_fillet(fillet_path: str, out_path: Optional[str] = None, theme: str = "light",
                              title: Optional[str] = None, x_metric: str = "spoke") -> Optional[str]:
    """Post-hoc path (also used by the end-of-run hook): read ``fillet_path`` exactly as the GUI does and write the
    overview PDF.  Returns the PDF path, or None when the file has no taxa with reads."""
    import os
    pts, _ctx, _meta = load_fillet_points(fillet_path)
    if not pts:
        return None
    stem = os.path.splitext(os.path.basename(fillet_path))[0]
    out = out_path or os.path.join(os.path.dirname(os.path.abspath(fillet_path)), f"{stem}_auth_overview.pdf")
    return write_auth_overview_pdf(pts, out, title=title or f"{stem}", theme=theme,
                                   source=os.path.basename(fillet_path), x_metric=x_metric)
