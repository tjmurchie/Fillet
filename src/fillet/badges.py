"""Node badges: ONE place that defines which badges a taxon carries, what they look like and how they are worded.

Four badge FAMILIES (slot order = priority):

    tier     Evidence tier symbol (hexagon ... X), drawn by ``tier_symbols`` (always present on nodes with reads)
    review   YOUR review mark (right-click mark): rounded tag with a white vector mark
    context  Ecological context: regional list (circle + grid lines), fossil record (bone), flagged (ring + !)
    caveat   Read caveats: conflicted (wave), deconvolved (split disc), both (split disc + wave)

The tree (``gui.tree_graphics``), the Legend tab and the hover card all call the painter functions below, so a badge
can never look different in the legend and on the tree. Every glyph is vector-drawn (no emoji, no font dependency).

The data model (``node_badges`` / ``visible_badges`` / ``count_states`` / ``LEGEND``) is pure Python; Qt is imported
lazily inside the painter functions (same pattern as ``tier_symbols``). Nothing here changes any classification output
or any ``.fillet`` content: badges are derived from fields the viewer already reads.
"""
from __future__ import annotations

import math
import os
import tempfile
from collections import Counter
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from . import tier_symbols

FAMILIES: Tuple[str, ...] = ("tier", "review", "context", "caveat")

#: Fraction of direct reads flagged conflicted_cross_clade at/above which the caveat badge appears.
CONFLICTED_THRESHOLD = 0.50

# ------------------------------------------------------------------------------------------------------ settings
DEFAULT_SIZE = 12
SIZE_MIN = 9
SIZE_MAX = 20
DEFAULT_DETAIL = "auto"
#: (key, label) of the Display "Detail" choices.
DETAIL_MODES: Tuple[Tuple[str, str], ...] = (
    ("auto", "Auto (zoom-dependent)"),
    ("all", "Always all"),
    ("warnings", "Warnings only"),
    ("hidden", "Hidden"),
)
DEFAULT_INTENSITY = 100
INTENSITY_MIN = 40
INTENSITY_MAX = 100
#: Below this view zoom (QTransform.m11) the strip is in "overview" mode (Auto detail).
OVERVIEW_ZOOM = 0.8
#: Overview badges are drawn at this fraction of the configured size.
OVERVIEW_SCALE = 0.85
#: Gap between slots and between the node rim and the strip, in pixels.
SLOT_GAP = 2.0
RIM_GAP = 4.0


def families_to_setting(families: Iterable[str]) -> str:
    return ",".join(f for f in FAMILIES if f in set(families))


def families_from_setting(value) -> frozenset:
    """Parse the ``tree/badges/families`` value; missing/garbled values fall back to every family."""
    if value is None:
        return frozenset(FAMILIES)
    if isinstance(value, (list, tuple, set, frozenset)):
        parts = [str(v).strip() for v in value]
    else:
        text = str(value).strip()
        if text == "":
            return frozenset()          # explicitly empty = every family switched off
        parts = [p.strip() for p in text.split(",")]
    got = frozenset(p for p in parts if p in FAMILIES)
    return got if got else frozenset(FAMILIES)   # unknown garbage -> default (all on)


def clamp_size(value) -> int:
    try:
        v = int(round(float(value)))
    except (TypeError, ValueError):
        return DEFAULT_SIZE
    return max(SIZE_MIN, min(SIZE_MAX, v))


def clamp_intensity(value) -> int:
    try:
        v = int(round(float(value)))
    except (TypeError, ValueError):
        return DEFAULT_INTENSITY
    return max(INTENSITY_MIN, min(INTENSITY_MAX, v))


def clean_detail(value) -> str:
    v = str(value or "").strip().lower()
    return v if v in dict(DETAIL_MODES) else DEFAULT_DETAIL


# ------------------------------------------------------------------------------------------------------ colours
# Chosen to avoid the tier palette (gold/silver/sky/purple/grey), the search-match gold, the multi-select cyan
# and the Color-by greens/reds. Shape + inner mark carry the meaning; colour is secondary.
REVIEW_COLORS: Dict[str, str] = {"reviewed": "#2E9E44", "uncertain": "#8A97A6", "rejected": "#C62828",
                                 "contaminant": "#7B1FA2"}
CONTEXT_COLORS: Dict[str, str] = {"regional": "#1F8A70", "fossil": "#1F8A70", "flagged": "#E4572E"}
CAVEAT_COLORS: Dict[str, str] = {"conflicted": "#E69F00", "deconvolved": "#E69F00", "both": "#E69F00"}
OUTLINE = "#05080C"
WHITE = "#FFFFFF"

STATES: Dict[str, Tuple] = {
    "tier": (1, 2, 3, 4, 5, 6),
    "review": ("reviewed", "uncertain", "rejected", "contaminant"),
    "context": ("regional", "fossil", "flagged"),
    "caveat": ("conflicted", "deconvolved", "both"),
}

#: The ONLY source of badge wording (Legend, hover card, explainers): family -> (title, one line, [(state, label)]).
LEGEND: Dict[str, Tuple[str, str, List[Tuple[object, str]]]] = {
    "tier": ("Evidence tier", "A yes/no tally of the evidence lines met (tier 1 strongest, 6 flagged); always shown.",
             [(1, "Tier 1: very high confidence"), (2, "Tier 2: high confidence"), (3, "Tier 3: supported"),
              (4, "Tier 4: tentative"), (5, "Tier 5: weak support"), (6, "Tier 6: flagged (blank-associated)")]),
    "review": ("Your review", "Marks you set with right-click; stored per file.",
               [("reviewed", "Reviewed: accepted"), ("uncertain", "Uncertain: look again"),
                ("rejected", "Rejected"), ("contaminant", "Contaminant")]),
    "context": ("Ecological context", "Regional species list and fossil records for the site.",
                [("regional", "On the regional species list (GBIF / regional taxa)"),
                 ("fossil", "Fossil / palaeo occurrence record (may also be on the regional list)"),
                 ("flagged", "Flagged: ecologically implausible or organelle gap (see Plausibility Audit)")]),
    "caveat": ("Read caveats", "Assignment quirks worth a look before trusting the call.",
               [("conflicted", "50% or more of direct reads conflicted (cross-clade)"),
                ("deconvolved", "Deconvolved node"),
                ("both", "Conflicted and deconvolved")]),
}

#: One- to three-sentence explanation of every non-tier badge entry, for the Legend tool-tips (wording follows the
#: ``tree.badges`` explainer). The tier entries are explained from ``authenticity_spokes.TIER_SHORT`` (see ``tier_tip``).
TIPS: Dict[Tuple[str, object], str] = {
    ("review", "reviewed"): "Your own mark: you accepted this taxon. Set with a right-click on a node and stored "
                            "in this file only; it never changes the classification.",
    ("review", "uncertain"): "Your own mark: you want to look at this taxon again. Set with a right-click on a "
                             "node; it never changes the classification.",
    ("review", "rejected"): "Your own mark: you rejected this taxon as not real. It stays visible as a warning "
                            "and never changes the classification.",
    ("review", "contaminant"): "Your own mark: you judged this taxon to be contamination. It stays visible as a "
                               "warning and never changes the classification.",
    ("context", "regional"): "The taxon is on the regional species list for the site (GBIF or your regional "
                             "table). It is one line of supporting context, to read alongside the other evidence.",
    ("context", "fossil"): "A fossil or palaeo occurrence record supports the taxon here. Also drawn when the "
                           "taxon is on the regional list as well.",
    ("context", "flagged"): "A plausibility check doubted this taxon: ecologically implausible here, or an "
                            "organelle gap. It points you to the Plausibility Audit and is not a verdict.",
    ("caveat", "conflicted"): "At least half of this node's direct reads are conflicted: they match another "
                              "clade about as well. Treat the call as tentative.",
    ("caveat", "deconvolved"): "The node went through deconvolution, which separates reads from several "
                               "sources into components.",
    ("caveat", "both"): "Both caveats: at least half of the direct reads are conflicted and the node was "
                        "deconvolved.",
}

#: Tool-tips of the four family headings in the Legend.
FAMILY_TIPS: Dict[str, str] = {
    "tier": "The evidence tier: a yes/no tally of the evidence lines the taxon meets. Not a probability.",
    "review": "Marks you set yourself with a right-click. Stored per file.",
    "context": "Where the taxon is known from: the regional species list, fossil records, or a plausibility doubt.",
    "caveat": "Assignment quirks worth a look before trusting the call.",
}


def tier_tip(tier: int) -> str:
    """Legend tool-tip of one evidence tier (wording from ``authenticity_spokes.TIER_SHORT``)."""
    from . import authenticity_spokes as S
    short = S.TIER_SHORT.get(int(tier), "")
    return (f"Tier {tier}: {short}. The tier is a yes/no tally of evidence lines, not a probability "
            f"or a verdict.") if short else ""


def badge_tip(family: str, state) -> str:
    """The Legend tool-tip of one badge entry ('' for an unknown entry)."""
    if family == "tier":
        return tier_tip(int(state))
    return TIPS.get((family, state), "")


#: States that need attention (kept visible in overview / "Warnings only").
_ATTENTION = {("review", "rejected"), ("review", "contaminant"), ("context", "flagged"),
              ("caveat", "conflicted"), ("caveat", "deconvolved"), ("caveat", "both")}


def state_label(family: str, state) -> str:
    for st, lab in LEGEND[family][2]:
        if st == state:
            return lab
    return ""


# ------------------------------------------------------------------------------------------------------ data model
@dataclass(frozen=True)
class Badge:
    family: str
    state: object            # tier int, or the state string of the family
    attention: bool = False  # shown in overview / "Warnings only"
    detail: str = ""         # one line for the hover card
    user_set: bool = False   # tier badge only: the tier is your own T6 mark, not the computed one

    @property
    def key(self) -> Tuple[str, object]:
        return (self.family, self.state)

    @property
    def label(self) -> str:
        return state_label(self.family, self.state)


def _g(node, name, default=None):
    if isinstance(node, dict):
        return node.get(name, default)
    return getattr(node, name, default)


def node_badges(node, review_mark: str = "") -> List[Badge]:
    """Ordered badge list for one node (tier, review, context, caveat). ``node`` is a ``_LayoutNode`` or a dict with
    the same field names. Virtual (synthetic) nodes carry no badges. Rules reproduce the pre-badges.py conditions."""
    out: List[Badge] = []
    if _g(node, "is_virtual_node", False):
        return out
    tier = _g(node, "authenticity_tier")
    if _g(node, "authenticity_badge", "") and tier is not None:
        t = int(tier)
        t = 6 if t == 0 else t            # legacy 0 = flagged: same glyph and wording as tier 6
        if t in STATES["tier"]:
            usr = bool(_g(node, "user_tier_set", False))
            det = state_label("tier", t)
            if usr:
                comp = _g(node, "computed_tier", None)
                det += f" - set by you (computed {'T' + str(int(comp)) if comp is not None else 'no tier'})"
            out.append(Badge("tier", t, attention=usr, detail=det, user_set=usr))
    if review_mark in STATES["review"]:
        out.append(Badge("review", review_mark, attention=review_mark in ("rejected", "contaminant"),
                         detail=state_label("review", review_mark)))
    fos = bool(_g(node, "fos_support", False))
    eco = bool(_g(node, "eco_support", False))
    flagged = bool(_g(node, "eco_implausibility_flag", False) or _g(node, "organelle_gap_flag", False))
    if flagged:
        w = float(_g(node, "eco_gate_weight", 1.0) if _g(node, "eco_gate_weight", None) is not None else 1.0)
        sev = max(0.0, min(1.0, 1.0 - w))
        det = "Flagged: implausible here or organelle gap" + (f" (severity {sev:.2f})" if sev > 0 else "")
        if fos:
            det += "; also has a fossil record"
        if eco:
            det += "; on the regional list in another sample"
        out.append(Badge("context", "flagged", attention=True, detail=det))
    elif fos:
        out.append(Badge("context", "fossil", attention=False,
                         detail="Fossil record" + (" + regional list" if eco else "")))
    elif eco:
        out.append(Badge("context", "regional", attention=False, detail="On the regional species list"))
    conf = (not _g(node, "is_virtual_node", False)
            and float(_g(node, "direct_conflicted_fraction", 0.0) or 0.0) >= CONFLICTED_THRESHOLD
            and int(_g(node, "direct_reads", 0) or 0) > 0)
    deconv = bool(_g(node, "deconvolution_sensitivity", None))
    if conf or deconv:
        parts = []
        if conf:
            parts.append(f"{100.0 * float(_g(node, 'direct_conflicted_fraction', 0.0)):.0f}% of direct reads conflicted (cross-clade)")
        if deconv:
            parts.append(f"Deconvolved ({_g(node, 'deconvolution_sensitivity')} sensitivity)")
        state = "both" if (conf and deconv) else ("conflicted" if conf else "deconvolved")
        out.append(Badge("caveat", state, attention=True, detail="; ".join(parts)))
    return out


def visible_badges(badges: Sequence[Badge], families_on: Iterable[str], detail_mode: str,
                   overview: bool = False, focused: bool = False) -> List[Badge]:
    """Level-of-detail decision: which of a node's badges are drawn right now."""
    fams = set(families_on)
    mode = clean_detail(detail_mode)
    if mode == "hidden":
        return []
    cand = [b for b in badges if b.family in fams]
    if mode == "all":
        return cand
    attn_only = (mode == "warnings") or (mode == "auto" and overview and not focused)
    if not attn_only:
        return cand
    return [b for b in cand if b.family == "tier" or b.attention]


def is_overview(zoom: float) -> bool:
    return zoom < OVERVIEW_ZOOM


def count_states(nodes: Iterable, review_marks: Optional[Dict[str, str]] = None) -> Dict[Tuple[str, object], int]:
    """Number of nodes carrying each (family, state), for the Legend's per-file counts."""
    marks = review_marks or {}
    c: Counter = Counter()
    for n in nodes:
        for b in node_badges(n, marks.get(str(_g(n, "taxid", "")), "")):
            c[b.key] += 1
    return dict(c)


def strip_width(n: int, size: float) -> float:
    return 0.0 if n <= 0 else n * size + (n - 1) * SLOT_GAP


# ------------------------------------------------------------------------------------------------------ rim geometry
#: Fixed angular slot of each family on the node rim, in degrees on the SCREEN (0 = east, positive = clockwise, y down).
#: Clockwise in family order: tier upper right, review lower right, ecological context lower left, read caveats upper
#: left. The four diagonals keep clear of the four label positions (above / below / right / left of the node).
SLOT_ANGLES: Dict[str, float] = {"tier": -45.0, "review": 45.0, "context": 135.0, "caveat": 225.0}
#: The tier symbol is painted 15% larger than the other badges (optical compensation, see ``paint_badge``).
TIER_SCALE = 1.15
#: A badge centre is never closer to the node centre than ``size/2 + MIN_CLEAR * r`` (tiny nodes: pushed outward).
MIN_CLEAR = 0.5


def badge_extent(family: str, size: float) -> float:
    """Half the drawn width of a badge (px)."""
    return size * (TIER_SCALE if family == "tier" else 1.0) / 2.0


def rim_distance(r_px: float, size: float, n: int = 1) -> float:
    """Distance (px) of the badge centres from the node centre. On the rim for a big node; for a tiny node the badges
    are moved radially outward until they still touch the rim but never cover the node centre, and (when several are
    shown) until neighbouring slots do not overlap."""
    r = max(0.0, float(r_px))
    d = max(r, size * TIER_SCALE / 2.0 + MIN_CLEAR * r)
    if n >= 2:
        d = max(d, (size * TIER_SCALE + SLOT_GAP) / math.sqrt(2.0))   # diagonal neighbours are 90 degrees apart
    return d


def rim_layout(families: Sequence[str], r_px: float, size: float, n: Optional[int] = None) -> List[Tuple[str, float, float]]:
    """(family, cx, cy) for each family, in px relative to the node centre (y down). ``n`` = how many badges the node
    carries in total (default ``len(families)``); it fixes the radial distance so positions do not jump when the set
    of SHOWN badges changes (hover, zoom level of detail)."""
    n = len(families) if n is None else n
    d = rim_distance(r_px, size, n)
    out = []
    for fam in families:
        a = math.radians(SLOT_ANGLES[fam])
        out.append((fam, d * math.cos(a), d * math.sin(a)))
    return out


def rim_rects(families: Sequence[str], r_px: float, size: float, n: Optional[int] = None,
              pad: float = 0.0) -> List[Tuple[str, float, float, float, float]]:
    """(family, left, top, right, bottom) bounding box of each badge, px relative to the node centre."""
    out = []
    for fam, cx, cy in rim_layout(families, r_px, size, n):
        h = badge_extent(fam, size) + pad
        out.append((fam, cx - h, cy - h, cx + h, cy + h))
    return out


# ------------------------------------------------------------------------------------------------------ Qt painter
def _pen(c, w):
    from qtpy.QtCore import Qt
    from qtpy.QtGui import QColor, QPen
    p = QPen(QColor(c), w)
    p.setJoinStyle(Qt.RoundJoin)
    p.setCapStyle(Qt.RoundCap)
    return p


def paint_badge(p, family: str, state, cx: float, cy: float, size: float, user_set: bool = False) -> None:
    """Draw one badge centred at (cx, cy); ``size`` is the full width in device pixels.  ``user_set`` (tier badges only)
    adds a small purple dot at the lower right: the tier is your own T6 mark, not the computed one."""
    from qtpy.QtCore import QPointF, QRectF, Qt
    from qtpy.QtGui import QBrush, QColor, QPainter, QPainterPath

    halo = QColor(255, 255, 255, 70)   # 1 px light halo so dark outlines survive on the dark navy theme
    p.save()
    p.setRenderHint(QPainter.Antialiasing, True)
    r = size / 2.0
    lw = max(1.0, size / 12.0)
    if family == "tier":
        # optical size compensation: inscribed polygons read ~15% smaller than the filled circle/tag badges
        tier_symbols.paint_tier_symbol(p, cx, cy, size * 1.15, int(state))
        if user_set:
            dr = max(1.8, size * 0.2)
            p.setPen(_pen(WHITE, max(1.0, size / 14.0)))
            p.setBrush(QBrush(QColor(REVIEW_COLORS["contaminant"])))
            p.drawEllipse(QPointF(cx + r * 0.78, cy + r * 0.78), dr, dr)
    elif family == "review":
        col = QColor(REVIEW_COLORS[state])
        rect = QRectF(cx - r, cy - r, size, size)
        p.setPen(_pen(halo, lw + 2))
        p.setBrush(Qt.NoBrush)
        p.drawRoundedRect(rect, r * 0.45, r * 0.45)
        p.setPen(_pen(OUTLINE, lw))
        p.setBrush(QBrush(col))
        p.drawRoundedRect(rect.adjusted(lw / 2, lw / 2, -lw / 2, -lw / 2), r * 0.45, r * 0.45)
        w = max(1.4, size / 7.0)
        p.setPen(_pen(WHITE, w))
        p.setBrush(Qt.NoBrush)
        s = r * 0.55
        if state == "reviewed":
            path = QPainterPath(QPointF(cx - s, cy + 0.05 * r))
            path.lineTo(cx - 0.2 * s, cy + 0.75 * s)
            path.lineTo(cx + s, cy - 0.7 * s)
            p.drawPath(path)
        elif state == "rejected":
            p.drawLine(QPointF(cx - s, cy - s), QPointF(cx + s, cy + s))
            p.drawLine(QPointF(cx - s, cy + s), QPointF(cx + s, cy - s))
        elif state == "uncertain":
            path = QPainterPath()
            arc = QRectF(cx - 0.6 * s, cy - 1.05 * s, 1.2 * s, 1.1 * s)
            path.arcMoveTo(arc, 160)
            path.arcTo(arc, 160, -230)
            path.lineTo(cx, cy + 0.25 * s)
            p.drawPath(path)
            p.setPen(Qt.NoPen)
            p.setBrush(QBrush(QColor(WHITE)))
            p.drawEllipse(QPointF(cx, cy + 0.8 * s), w * 0.6, w * 0.6)
        elif state == "contaminant":
            # open "C" arc + dot: reads as a contamination stamp, no font needed
            p.drawArc(QRectF(cx - s, cy - s, 2 * s, 2 * s), 45 * 16, 270 * 16)
            p.setPen(Qt.NoPen)
            p.setBrush(QBrush(QColor(WHITE)))
            p.drawEllipse(QPointF(cx, cy), w * 0.6, w * 0.6)
    elif family == "context":
        col = QColor(CONTEXT_COLORS[state])
        p.setPen(_pen(halo, lw + 2))
        p.setBrush(Qt.NoBrush)
        p.drawEllipse(QPointF(cx, cy), r - lw / 2, r - lw / 2)
        if state == "flagged":
            # hollow warning ring: different silhouette from a supported (filled) context badge
            p.setPen(_pen(col, max(1.6, size / 6.5)))
            p.setBrush(QBrush(QColor("#1a0d0a")))
            p.drawEllipse(QPointF(cx, cy), r - size / 11, r - size / 11)
            w = max(1.4, size / 7.0)
            p.setPen(_pen(col, w))
            p.drawLine(QPointF(cx, cy - 0.45 * r), QPointF(cx, cy + 0.12 * r))
            p.setPen(Qt.NoPen)
            p.setBrush(QBrush(col))
            p.drawEllipse(QPointF(cx, cy + 0.42 * r), w * 0.6, w * 0.6)
        else:
            p.setPen(_pen(OUTLINE, lw))
            p.setBrush(QBrush(col))
            p.drawEllipse(QPointF(cx, cy), r - lw / 2, r - lw / 2)
            w = max(1.1, size / 10.0)
            p.setPen(_pen(WHITE, w))
            p.setBrush(Qt.NoBrush)
            g = r * 0.58
            if state == "regional":
                # circle + equator + meridian ellipse
                p.drawEllipse(QPointF(cx, cy), g, g)
                p.drawLine(QPointF(cx - g, cy), QPointF(cx + g, cy))
                p.drawEllipse(QPointF(cx, cy), g * 0.42, g)
            else:
                # bone: shaft + four knuckles
                k = g * 0.33
                p.drawLine(QPointF(cx - g * 0.6, cy + g * 0.6), QPointF(cx + g * 0.6, cy - g * 0.6))
                p.setPen(Qt.NoPen)
                p.setBrush(QBrush(QColor(WHITE)))
                for dx, dy in ((-0.85, 0.45), (-0.45, 0.85), (0.85, -0.45), (0.45, -0.85)):
                    p.drawEllipse(QPointF(cx + dx * g, cy + dy * g), k, k)
    elif family == "caveat":
        col = QColor(CAVEAT_COLORS[state])
        p.setPen(_pen(halo, lw + 2))
        p.setBrush(Qt.NoBrush)
        p.drawEllipse(QPointF(cx, cy), r - lw / 2, r - lw / 2)
        rr = r - lw / 2
        if state in ("deconvolved", "both"):
            # "split disc" = reads separated into components; left half filled, right half dark
            p.setPen(Qt.NoPen)
            p.setBrush(QBrush(QColor("#1b1406")))
            p.drawEllipse(QPointF(cx, cy), rr, rr)
            p.setBrush(QBrush(col))
            p.drawPie(QRectF(cx - rr, cy - rr, 2 * rr, 2 * rr), 90 * 16, 180 * 16)
            p.setPen(_pen(col, lw))
            p.setBrush(Qt.NoBrush)
            p.drawEllipse(QPointF(cx, cy), rr, rr)
        else:
            p.setPen(_pen(OUTLINE, lw))
            p.setBrush(QBrush(col))
            p.drawEllipse(QPointF(cx, cy), rr, rr)
        if state in ("conflicted", "both"):
            w = max(1.3, size / 7.5)
            s = r * 0.6
            path = QPainterPath(QPointF(cx - s, cy + 0.15 * s))
            path.cubicTo(QPointF(cx - 0.5 * s, cy - 0.75 * s), QPointF(cx, cy - 0.1 * s), QPointF(cx, cy))
            path.cubicTo(QPointF(cx, cy + 0.1 * s), QPointF(cx + 0.5 * s, cy + 0.75 * s),
                         QPointF(cx + s, cy - 0.15 * s))
            if state == "both":
                p.setPen(_pen(WHITE, w + 1.2))   # light stroke under the dark one so the wave reads over both halves
                p.drawPath(path)
            p.setPen(_pen(OUTLINE, w))
            p.drawPath(path)
    p.restore()


def paint_strip(p, badges: Sequence[Badge], x: float, cy: float, size: float, gap: float = SLOT_GAP) -> float:
    """Draw a horizontal strip starting at x (left edge), vertically centred on cy. Returns the strip width."""
    cur = x
    for b in badges:
        paint_badge(p, b.family, b.state, cur + size / 2.0, cy, size, user_set=b.user_set)
        cur += size + gap
    return max(0.0, cur - x - gap)


_IMG_CACHE: Dict[Tuple, object] = {}


def badge_image(family: str, state, size_px: int = 14, dpr: float = 2.0):
    """Transparent QImage (device-pixel-ratio aware) of one badge, for the Legend / tables. Needs a QGuiApplication.
    Painted by ``paint_badge``: byte-identical to what the tree draws at this size."""
    key = (family, state, int(size_px), float(dpr))
    img = _IMG_CACHE.get(key)
    if img is not None:
        return img
    from qtpy.QtCore import Qt
    from qtpy.QtGui import QImage, QPainter
    pad = 2
    side = int(round((size_px + 2 * pad) * dpr))
    img = QImage(side, side, QImage.Format_ARGB32_Premultiplied)
    img.setDevicePixelRatio(dpr)
    img.fill(Qt.transparent)
    p = QPainter(img)
    c = (size_px + 2 * pad) / 2.0
    paint_badge(p, family, state, c, c, float(size_px))
    p.end()
    _IMG_CACHE[key] = img
    return img


def badge_png_path(family: str, state, size_px: int = 14) -> str:
    """Path of a cached PNG of the badge (Qt tool-tips can only show images from files). '' if it cannot be written."""
    try:
        d = os.path.join(tempfile.gettempdir(), f"fillet_badges_{os.getuid()}")
        os.makedirs(d, exist_ok=True)
        path = os.path.join(d, f"{family}_{state}_{int(size_px)}.png")
        if not os.path.exists(path):
            if not badge_image(family, state, size_px, 2.0).save(path, "PNG"):
                return ""
        return path
    except Exception:
        return ""


def html_img(family: str, state, size_px: int = 14) -> str:
    """Rich-text <img> for a tool-tip row ('' when the PNG cannot be produced)."""
    path = badge_png_path(family, state, size_px)
    return f'<img src="{path}" width="{size_px}" height="{size_px}">' if path else ""


# ------------------------------------------------------------------------------------------------------ SVG
def svg_badge(family: str, state, size: int = 14) -> str:
    """Self-contained inline SVG of a badge (HTML exports); same geometry as ``paint_badge`` in simplified form."""
    if family == "tier":
        return tier_symbols.svg_symbol(int(state), size)
    c = size / 2.0
    r = size / 2.0 - 0.8
    sw = max(1.0, size / 12.0)
    mk = max(1.2, size / 7.0)
    body = ""
    if family == "review":
        col = REVIEW_COLORS[state]
        body = (f'<rect x="{c - r:.2f}" y="{c - r:.2f}" width="{2 * r:.2f}" height="{2 * r:.2f}" rx="{r * 0.45:.2f}" '
                f'fill="{col}" stroke="{OUTLINE}" stroke-width="{sw:.2f}"/>')
        s = r * 0.55
        st = f'stroke="{WHITE}" stroke-width="{mk:.2f}" stroke-linecap="round" stroke-linejoin="round" fill="none"'
        if state == "reviewed":
            body += f'<polyline points="{c - s:.2f},{c + .05 * r:.2f} {c - .2 * s:.2f},{c + .75 * s:.2f} {c + s:.2f},{c - .7 * s:.2f}" {st}/>'
        elif state == "rejected":
            body += (f'<path d="M{c - s:.2f},{c - s:.2f}L{c + s:.2f},{c + s:.2f}M{c - s:.2f},{c + s:.2f}'
                     f'L{c + s:.2f},{c - s:.2f}" {st}/>')
        elif state == "uncertain":
            body += (f'<path d="M{c - .6 * s:.2f},{c - .7 * s:.2f}A{.6 * s:.2f},{.55 * s:.2f} 0 1 1 {c:.2f},{c + .1 * s:.2f}'
                     f'L{c:.2f},{c + .25 * s:.2f}" {st}/><circle cx="{c:.2f}" cy="{c + .8 * s:.2f}" r="{mk * .6:.2f}" fill="{WHITE}"/>')
        else:
            body += (f'<path d="M{c + .7 * s:.2f},{c - .7 * s:.2f}A{s:.2f},{s:.2f} 0 1 0 {c + .7 * s:.2f},{c + .7 * s:.2f}" {st}/>'
                     f'<circle cx="{c:.2f}" cy="{c:.2f}" r="{mk * .6:.2f}" fill="{WHITE}"/>')
    elif family == "context":
        col = CONTEXT_COLORS[state]
        g = r * 0.58
        if state == "flagged":
            body = (f'<circle cx="{c:.2f}" cy="{c:.2f}" r="{r - size / 11:.2f}" fill="#1a0d0a" stroke="{col}" '
                    f'stroke-width="{max(1.6, size / 6.5):.2f}"/>'
                    f'<line x1="{c:.2f}" y1="{c - .45 * r:.2f}" x2="{c:.2f}" y2="{c + .12 * r:.2f}" stroke="{col}" '
                    f'stroke-width="{mk:.2f}" stroke-linecap="round"/><circle cx="{c:.2f}" cy="{c + .42 * r:.2f}" '
                    f'r="{mk * .6:.2f}" fill="{col}"/>')
        else:
            body = f'<circle cx="{c:.2f}" cy="{c:.2f}" r="{r:.2f}" fill="{col}" stroke="{OUTLINE}" stroke-width="{sw:.2f}"/>'
            st = f'stroke="{WHITE}" stroke-width="{max(1.1, size / 10):.2f}" fill="none" stroke-linecap="round"'
            if state == "regional":
                body += (f'<circle cx="{c:.2f}" cy="{c:.2f}" r="{g:.2f}" {st}/><line x1="{c - g:.2f}" y1="{c:.2f}" '
                         f'x2="{c + g:.2f}" y2="{c:.2f}" {st}/><ellipse cx="{c:.2f}" cy="{c:.2f}" rx="{g * .42:.2f}" ry="{g:.2f}" {st}/>')
            else:
                body += (f'<line x1="{c - g * .6:.2f}" y1="{c + g * .6:.2f}" x2="{c + g * .6:.2f}" y2="{c - g * .6:.2f}" {st}/>'
                         + "".join(f'<circle cx="{c + dx * g:.2f}" cy="{c + dy * g:.2f}" r="{g * .33:.2f}" fill="{WHITE}"/>'
                                   for dx, dy in ((-.85, .45), (-.45, .85), (.85, -.45), (.45, -.85))))
    elif family == "caveat":
        col = CAVEAT_COLORS[state]
        rr = r - sw / 2
        if state in ("deconvolved", "both"):
            body = (f'<circle cx="{c:.2f}" cy="{c:.2f}" r="{rr:.2f}" fill="#1b1406" stroke="{col}" stroke-width="{sw:.2f}"/>'
                    f'<path d="M{c:.2f},{c - rr:.2f}A{rr:.2f},{rr:.2f} 0 0 0 {c:.2f},{c + rr:.2f}Z" fill="{col}"/>')
        else:
            body = f'<circle cx="{c:.2f}" cy="{c:.2f}" r="{rr:.2f}" fill="{col}" stroke="{OUTLINE}" stroke-width="{sw:.2f}"/>'
        if state in ("conflicted", "both"):
            s = r * 0.6
            body += (f'<path d="M{c - s:.2f},{c + .15 * s:.2f}C{c - .5 * s:.2f},{c - .75 * s:.2f} {c:.2f},{c - .1 * s:.2f} {c:.2f},{c:.2f}'
                     f'C{c:.2f},{c + .1 * s:.2f} {c + .5 * s:.2f},{c + .75 * s:.2f} {c + s:.2f},{c - .15 * s:.2f}" '
                     f'stroke="{OUTLINE}" stroke-width="{max(1.3, size / 7.5):.2f}" fill="none" stroke-linecap="round"/>')
    if not body:
        return ""
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" viewBox="0 0 {size} {size}" '
            f'style="vertical-align:middle" role="img" aria-label="{family} {state}">{body}</svg>')
