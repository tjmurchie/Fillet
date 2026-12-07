"""The Fillet Manual: ONE searchable manual that holds every explainer, the glossary and the visual keys of the GUI.

Qt-free content model; ``gui/manual_window.py`` shows it.  Nothing here is typed twice: the pages are assembled from the
existing sources at call time, so the manual always matches the version of the program it ships with.

Sources
-------
* every explainer in ``fillet.explainers`` (one page each; the ``?`` buttons open these pages by their stable ids),
* ``fillet.relic_overview`` (what RELIC is, the pipeline, the evidence tiers, reading the evidence together),
* ``fillet.glossary`` + the explainer glossary additions (one searchable glossary page),
* ``fillet.badges`` / ``fillet.tier_symbols`` / ``fillet.authenticity_spokes`` / ``fillet.sim_colors`` (the badge gallery, the
  tier symbols, the seven spokes, the simulation-truth colours), shown as IMAGES painted by the same painters the GUI uses,
* the launch-wizard help pages in ``fillet/data/help`` (wizard overview and per-page help).

Page ids
--------
Explainer pages use the explainer id (``"tree.badges"``).  Other pages: ``start.welcome``, ``guide.badges``,
``guide.tiers``, ``guide.legend``, ``guide.spokes``, ``relic.<part>``, ``glossary`` and ``wizard.<topic>``.  Anchors are
``explainer-...`` (explainers), ``gloss-<id>`` (glossary terms) and ``spoke-<key>`` (spoke entries).

Images are written as ``<img src="fillet-img:KIND/...">`` and resolved by the window's text browser with the real painters.
Colours in the HTML are tokens (``@FG@``, ``@HEAD@`` ...) replaced by :func:`apply_colours` so every theme works.

CLI: ``python -m fillet.manual --check`` (integrity: every link resolves, every explainer has a page, every image token is
known) and ``--toc`` (print the table of contents).
"""
from __future__ import annotations

import ast
import html as _html
import re
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Dict, List, Optional, Sequence, Tuple

from . import explainers as _ex
from . import tip_details as _td
from .explainers import AREAS, GLOSSARY_ADDITIONS, paragraph_html

# ── model ───────────────────────────────────────────────────────────────────────────────────────────────────────────

#: tokens replaced at render time (see ``apply_colours``)
TOKENS = ("@FG@", "@HEAD@", "@LINK@", "@DIM@", "@BAND@", "@BANDFG@", "@RULE@")
DEFAULT_COLOURS = {"@FG@": "#e6edf3", "@HEAD@": "#7fb4e0", "@LINK@": "#8cc4f0", "@DIM@": "#9bb0c2",
                   "@BAND@": "#183049", "@BANDFG@": "#ffffff", "@RULE@": "#3d5570"}

IMG_PREFIX = "fillet-img:"
_IMG_RE = re.compile(r'src="(fillet-img:[^"]+)"')
_HREF_RE = re.compile(r'href="([^"]+)"')


@dataclass(frozen=True)
class Page:
    id: str
    title: str
    section: str
    html: str                      # rich text with colour tokens and fillet-img: images
    kind: str = "html"             # "html" | "md" (md pages hold Markdown in ``html``; no colour tokens, no images)
    anchors: Tuple[str, ...] = ()  # extra anchors inside the page
    explainer: str = ""            # explainer id when this page is an explainer page
    text: str = field(default="", compare=False)   # plain text for search (filled by ``_finish``)


@dataclass(frozen=True)
class Section:
    id: str
    title: str


def apply_colours(html_text: str, colours: Optional[Dict[str, str]] = None) -> str:
    """Replace the colour tokens in ``html_text``."""
    c = dict(DEFAULT_COLOURS)
    if colours:
        c.update(colours)
    for k, v in c.items():
        html_text = html_text.replace(k, v)
    return html_text


def plain_text(html_text: str) -> str:
    t = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", html_text, flags=re.S)
    t = re.sub(r"<[^>]+>", " ", t)
    return " ".join(_html.unescape(t).split())


# ── small html helpers (tokens, Qt rich-text subset) ────────────────────────────────────────────────────────────────

def _esc(s: str) -> str:
    return _html.escape(s)


def _h1(title: str, anchor: str = "") -> str:
    a = f'<a name="{anchor}"></a>' if anchor else ""
    return f'{a}<h1 style="color:@HEAD@; font-size:17pt; margin-bottom:4px;">{_esc(title)}</h1>'


def _h2(title: str, anchor: str = "") -> str:
    a = f'<a name="{anchor}"></a>' if anchor else ""
    return f'{a}<h2 style="color:@HEAD@; font-size:13pt; margin-top:16px; margin-bottom:3px;">{_esc(title)}</h2>'


def _band(text_html: str) -> str:
    return (f'<table width="100%" cellspacing="0" cellpadding="8" style="margin:6px 0;"><tr><td bgcolor="@BAND@" '
            f'style="color:@BANDFG@; font-size:11pt; font-weight:bold;">{text_html}</td></tr></table>')


def _p(text_html: str, dim: bool = False) -> str:
    col = "@DIM@" if dim else "@FG@"
    return f'<p style="margin:5px 0; color:{col}; font-size:10pt;">{text_html}</p>'


def _link(href: str, label: str) -> str:
    return f'<a href="{_esc(href)}" style="color:@LINK@;">{_esc(label)}</a>'


def img(kind: str, *parts: object, size: int = 16, alt: str = "") -> str:
    """``<img>`` for a painted image: kind ``badge`` (family, state), ``tier`` (tier), ``dot`` (hex colour), ``swatch`` (hex)."""
    path = "/".join(str(p).lstrip("#") if kind in ("dot", "swatch") else str(p) for p in parts)
    w = size * 2 if kind == "swatch" else size
    return f'<img src="{IMG_PREFIX}{kind}/{path}" width="{w}" height="{size}" alt="{_esc(alt)}">'


def _row(cells: Sequence[str], head: bool = False) -> str:
    tag = "th" if head else "td"
    return "<tr>" + "".join(f'<{tag} style="padding:3px 8px; text-align:left; color:@FG@;" valign="middle">{c}</{tag}>'
                            for c in cells) + "</tr>"


def _table(rows: Sequence[Sequence[str]], head: Optional[Sequence[str]] = None) -> str:
    body = (_row(head, True) if head else "") + "".join(_row(r) for r in rows)
    return f'<table cellspacing="0" cellpadding="2" style="margin:6px 0; font-size:10pt;">{body}</table>'


def markup_html(text: str) -> str:
    """Explainer / glossary mini markup -> manual html (links resolve to manual pages)."""
    return _ex.markup_to_html(text, "@LINK@")


# ── reading constants straight from the source files (Qt-free, nothing typed twice) ────────────────────────────────

def sim_truth_entries() -> List[Tuple[str, str, str]]:
    """[(category, label, hex)] of the simulation-truth key: labels from the GUI Legend, colours from ``sim_colors``."""
    from . import sim_colors as sc
    hexes = {"TP_exact": sc.SIM_TP_EXACT, "TP_conservative": sc.SIM_TP_CONSERVATIVE, "pTP": sc.SIM_PTP,
             "near_TP": sc.SIM_NEAR_TP, "FP_moderate": sc.SIM_FP_MODERATE_SPECIES, "FP_severe": sc.SIM_FP_SEVERE_SPECIES,
             "TN": "#4c53a8", "unclassified": "#7890a0"}
    legend = _find_sim_legend()
    return [(cat, label, hexes.get(cat, "#7890a0")) for cat, label in legend]


def _find_sim_legend():
    tree = ast.parse(_ex.read_source("gui/main_window.py"))
    for node in ast.walk(tree):
        if isinstance(node, ast.ClassDef):
            for sub in node.body:
                if isinstance(sub, ast.Assign) and len(sub.targets) == 1 and getattr(sub.targets[0], "id", "") == "_SIM_LEGEND":
                    return ast.literal_eval(sub.value)
    return []


def zone_colours() -> Dict[str, str]:
    return _ex.literal_from_source("auth_plots.py", "COL_ZONE")


# ── page builders ───────────────────────────────────────────────────────────────────────────────────────────────────

SECTIONS: List[Section] = [
    Section("start", "Start here"),
    Section("tiers", "Tiers, scores, spider chart"),
    Section("legend", "Badges and the Legend"),
    *[Section(a, t) for a, t in AREAS.items() if a not in ("tier",)],
    Section("wizard", "Launch wizard"),
    Section("reference", "Reference"),
]


def _explainer_extra(eid: str) -> str:
    """Images appended to explainer pages whose subject is a visual key."""
    if eid == "tree.badges":
        return _badge_gallery(with_heading=True)
    if eid in ("tier.legend", "tier.evidence", "tier.overlay"):
        return _tier_gallery(with_heading=True)
    return ""


def explainer_page(ex: "_ex.Explainer") -> Page:
    parts = [_h1(ex.title, ex.anchor()), _band(markup_html(ex.short_text()))]
    for p in ex.paragraphs():
        parts.append(paragraph_html(p, "@LINK@", "@FG@", "@HEAD@"))
    lim = ex.limits_text()
    if lim:
        parts.append(_h2("Limits"))
        parts.append(paragraph_html(lim, "@LINK@", "@FG@", "@HEAD@"))
    parts.append(_explainer_extra(ex.id))
    rel = [r for r in ex.related if _ex.has(r)]
    if rel:
        parts.append(_p("See also: " + " &middot; ".join(_link(f"expl:{r}", _ex.get(r).title) for r in rel), dim=True))
    return Page(ex.id, ex.title, "tiers" if ex.area == "tier" else ex.area, "".join(parts), anchors=(ex.anchor(),), explainer=ex.id)


def _badge_gallery(with_heading: bool = False) -> str:
    from . import badges as bd
    out = [_h2("The badges, as drawn on the tree", "badge-gallery")] if with_heading else []
    out.append(_p("Each icon below is painted by the same code that draws it on a node's rim, so it always matches the tree "
                  "and the Legend tab."))
    for fam in bd.FAMILIES:
        title, line, states = bd.LEGEND[fam]
        out.append(f'<h3 style="color:@HEAD@; font-size:11pt; margin-top:10px; margin-bottom:2px;">{_esc(title)}</h3>')
        out.append(_p(_esc(line), dim=True))
        out.append(_table([[img("badge", fam, st, size=18, alt=label), _esc(label)] for st, label in states]))
    return "".join(out)


def _tier_gallery(with_heading: bool = False) -> str:
    from . import tier_symbols as ts
    from .authenticity_spokes import TIER_SHORT
    out = [_h2("The six tier symbols", "tier-symbols")] if with_heading else []
    rows = []
    for tier, shape, desc in ts.legend_rows():
        rows.append([img("tier", tier, size=20, alt=shape), f"<b>Tier {tier}</b>", _esc(desc), _esc(TIER_SHORT.get(tier, ""))])
    out.append(_table(rows, head=["Symbol", "Tier", "Look", "Meaning"]))
    return "".join(out)


def _spoke_page_html() -> str:
    from .authenticity_spokes import SPOKE_IN_SHORT, SPOKE_NAMES
    zc = zone_colours()
    out = [_h1("The seven spokes, C and A", "guide-spokes"),
           _band("The spider chart shows seven independent lines of evidence for the selected taxon. Colour tells you how "
                 "each one looks; none of them is a verdict on its own.")]
    out.append(_h2("Colour zones"))
    out.append(_p("Every spoke and the C and A rings use the same five colour zones (the normalised value in fifths)."))
    names = {"red": "0.0 to 0.2: weak", "orange": "0.2 to 0.4", "yellow": "0.4 to 0.6: middling",
             "yellow_green": "0.6 to 0.8", "green": "0.8 to 1.0: strong"}
    out.append(_table([[img("dot", zc.get(z, "#888888"), size=14, alt=z), _esc(names[z])]
                       for z in ("red", "orange", "yellow", "yellow_green", "green") if z in names]))
    out.append(_h2("The seven spokes"))
    rows = [[f'<a name="spoke-{_esc(k)}"></a><b>{_esc(k)}</b>', _esc(SPOKE_IN_SHORT.get(k, ""))] for k in SPOKE_NAMES]
    out.append(_table(rows))
    out.append(_h2("C, A, eco and the evidence tier"))
    rows = [[f'<a name="spoke-{k}"></a><b>{lab}</b>', _esc(SPOKE_IN_SHORT.get(k, ""))]
            for k, lab in (("C", "C (classification quality)"), ("A", "A (authenticity)"), ("eco", "Eco"),
                           ("tier", "Evidence tier"))]
    out.append(_table(rows))
    out.append(_p("Click a spoke, a ring or the word RELIC in the chart header for the full explanation with your own "
                  "numbers. See also " + _link("expl:tier.evidence", "Evidence tier") + " and "
                  + _link("page:relic.chart", "the spider chart overview") + ".", dim=True))
    return "".join(out)


def _legend_page_html() -> str:
    from . import tier_symbols as ts
    out = [_h1("The Legend tab", "guide-legend"),
           _band("The Legend tab (left side panel) is the key to the colours and symbols on the tree. What it lists follows "
                 "the file you opened: sample colours, node badges, the colour-mode key and node size. Samples, Node badges, the "
                 "colour key and Node size are separate sections, each with its own ? help button next to its heading; hover any "
                 "row for a one- to three-sentence explanation."),
           _h2("Samples"),
           _p("One coloured square per loaded sample, in the order of the Samples tab; the colour is the node colour in the "
              "sample-colour modes."),
           _h2("Node badges"),
           _p("The small icons around each node's rim. " + _link("expl:tree.badges", "Read how the badges work") + "."),
           _badge_gallery(),
           _h2("Evidence tiers"),
           _p("In the Colour-by evidence tier mode the node fill is the tier colour, and the same symbols are drawn on "
              "charts. " + _link("page:guide.tiers", "Tier symbols at a glance") + "."),
           "".join(img("tier", t, size=18, alt=f"tier {t}") + "&nbsp;" for t in range(1, 7)),
           _h2("Simulation truth"),
           _p("Only for simulated libraries with known ground truth: how the reads called at a node were graded against the "
              "truth. Two modes: Simulation truth (pie per node) draws a node with mixed outcomes as a pie of the proportions; "
              "Simulation truth (dominant outcome) draws every node as one flat colour, the outcome of most of its called reads."),
           _table([[img("dot", hx, size=14, alt=label), _esc(label)] for _cat, label, hx in sim_truth_entries()]),
           _h2("Node size"),
           _p("The Node size key shows four or five example nodes with their read counts at the real on-screen size. The Size "
              "slider (25 to 300 percent; 100 percent is the standard size) scales every node, and the Scaling selector "
              "(Linear / Square root / Log) chooses how read counts become node sizes. It is the same setting as the Display "
              "panel's Node scale; the defaults (100 percent, Square root) reproduce the earlier sizes exactly. "
              + _link("expl:display.count_norm", "Count, Norm and Node scale") + ".")]
    _ = ts  # painters are resolved by the window
    return "".join(out)


def _tiers_page_html() -> str:
    out = [_h1("Evidence tiers at a glance", "guide-tiers"),
           _band("The evidence tier is a yes/no tally of the independent evidence lines that could be assessed for a taxon. "
                 "Tier 1 is the strongest; tier 6 is flagged as likely contamination. It is not an authenticity verdict "
                 "(that is the A score) and not a probability."),
           _tier_gallery()]
    from .relic_overview import tier_explanation_text
    for para in tier_explanation_text():
        out.append(_p(_ex.markup_to_html(para, "@LINK@")))
    out.append(_p("More: " + _link("expl:tier.evidence", "Evidence tier") + " &middot; "
                  + _link("expl:tier.legend", "The tier legend and badges") + " &middot; "
                  + _link("expl:tier.heatmap", "Evidence heatmap") + ".", dim=True))
    return "".join(out)


def _welcome_html() -> str:
    out = [_h1("The Fillet Manual", "start-welcome"),
           _band("Everything the interface shows, in one place. Open it at any time with F1 or Help, Fillet Manual. Every "
                 "<b>?</b> button in the program opens the page that explains that part."),
           _h2("How to use this manual"),
           "<ul style='color:@FG@; font-size:10pt;'>"
           "<li>The <b>contents</b> on the left list every page. Click one to open it.</li>"
           "<li><b>Search</b> looks through all pages; click a result to jump to it.</li>"
           "<li><b>Back</b> and <b>Forward</b> (or Alt+Left and Alt+Right) retrace the pages you read.</li>"
           "<li>Underlined words are links: to other pages, to the glossary, or to the explanation of a chart element.</li>"
           "<li>Esc closes the window; the window never blocks the main program, so you can keep it open beside your "
           "results.</li></ul>",
           _h2("Where to start"),
           "<ul style='color:@FG@; font-size:10pt;'>"
           f"<li>{_link('page:relic.intro', 'What RELIC means')} and {_link('page:relic.chart', 'the spider chart')}</li>"
           f"<li>{_link('expl:tree.node', 'Reading a tree node')} and {_link('expl:tree.badges', 'node badges')}</li>"
           f"<li>{_link('page:guide.tiers', 'Evidence tiers at a glance')}</li>"
           f"<li>{_link('expl:details.table', 'The Taxon details table')}</li>"
           f"<li>{_link('page:guide.legend', 'The Legend tab')} and {_link('page:glossary', 'the glossary')}</li>"
           f"<li>{_link('page:wizard.overview', 'The launch wizard')}</li></ul>"]
    return "".join(out)


def _relic_pages() -> List[Page]:
    from . import relic_overview as ro
    pages: List[Page] = []
    for anchor, title, _blocks in ro.overview_sections():
        sec = [s for s in ro.overview_sections() if s[0] == anchor][0]
        body = ro.section_html(sec)
        body = (body.replace(ro._FG, "@FG@").replace(ro._TITLE, "@HEAD@").replace(ro._DIM, "@DIM@")
                .replace("#8cc4f0", "@LINK@").replace("#183049", "@BAND@").replace("#ffffff", "@BANDFG@"))
        body = re.sub(r'<a name="[^"]*"></a>', "", body, count=1)
        body = re.sub(r"<h2 [^>]*>.*?</h2>", "", body, count=1, flags=re.S)
        pages.append(Page(f"relic.{anchor}", title, "tiers", _h1(title, f"relic-{anchor}") + body))
    return pages


def _glossary_page() -> Page:
    from .glossary import GLOSSARY
    entries = {**GLOSSARY, **{k: v for k, v in GLOSSARY_ADDITIONS.items() if k not in GLOSSARY}}
    out = [_h1("Glossary", "glossary"),
           _band("Plain-language definitions of the words used in Fillet. Words you see underlined elsewhere in the "
                 "manual link here.")]
    ids = sorted(entries, key=lambda k: entries[k][0].lower())
    letters = sorted({entries[k][0][:1].upper() for k in ids})
    out.append(_p(" ".join(_link(f"#gloss-letter-{c}", c) for c in letters), dim=True))
    cur = ""
    for k in ids:
        term, aliases, defn = entries[k]
        if term[:1].upper() != cur:
            cur = term[:1].upper()
            out.append(f'<a name="gloss-letter-{cur}"></a><h2 style="color:@HEAD@; font-size:13pt; margin-top:14px;">{cur}</h2>')
        also = f' <span style="color:@DIM@;">(also: {_esc(", ".join(aliases))})</span>' if aliases else ""
        out.append(f'<a name="gloss-{_esc(k)}"></a>' + _p(f"<b>{_esc(term)}</b>{also}<br>{_esc(defn)}"))
    anchors = tuple(f"gloss-{k}" for k in ids)
    return Page("glossary", "Glossary", "reference", "".join(out), anchors=anchors)


def _wizard_pages() -> List[Page]:
    from .wizard import helpcore
    pages = [Page("wizard.overview", "Launch wizard: the six stages and what Fillet does", "wizard",
                  _wizard_md(helpcore.excerpt_markdown("overview") or ""), kind="md")]
    seen = {"overview"}
    for topic in helpcore.page_topics():
        if topic in seen:
            continue
        md = helpcore.page_markdown(topic)
        if not md:
            continue
        seen.add(topic)
        pages.append(Page(f"wizard.{topic}", _topic_title(topic), "wizard", _wizard_md(md), kind="md"))
    for topic in helpcore.excerpt_topics():
        if topic in seen:
            continue
        md = helpcore.excerpt_markdown(topic)
        if not md:
            continue
        seen.add(topic)
        pages.append(Page(f"wizard.{topic}", _topic_title(topic) + " (manual excerpt)", "wizard", _wizard_md(md), kind="md"))
    return pages


_TOPIC_TITLES = {"welcome": "Welcome", "mode": "Choosing a mode", "samples": "Samples", "site": "Site and map",
                 "databases": "Databases", "prepare_dbs": "Preparing databases", "key_decisions": "Key decisions",
                 "advanced": "Advanced options", "compute": "Compute", "plausibility": "Plausibility",
                 "fossil": "Fossil records", "review": "Review", "launch": "Launch and monitor", "tutorial": "Tutorial",
                 "presetup": "Pre-setup", "reports": "Reports"}


def _topic_title(topic: str) -> str:
    if topic in _TOPIC_TITLES:
        return "Wizard: " + _TOPIC_TITLES[topic]
    m = re.match(r"stage(\d)$", topic)
    if m:
        return f"Pipeline stage {m.group(1)}"
    return "Wizard: " + topic.replace("_", " ").capitalize()


_MD_LINK = re.compile(r"\[([^\]]+)\]\((fillet-[a-z]+:[^)]*)\)")


def _wizard_md(md: str) -> str:
    """Wizard help Markdown: help links become manual links, option / glossary links become plain text."""
    def sub(m):
        label, url = m.group(1), m.group(2)
        if url.startswith("fillet-help:"):
            topic = url.split(":", 1)[1].strip("/").replace("-", "_")
            return f"[{label}](page:wizard.{topic})"
        return label
    return _MD_LINK.sub(sub, md)


def _extra_pages() -> List[Page]:
    return [
        Page("start.welcome", "Welcome", "start", _welcome_html()),
        Page("guide.layout", "The window at a glance", "start", _layout_html(), anchors=("guide-layout",)),
        Page("guide.analysis", "The Analysis tab: exploratory charts", "reference", _analysis_html(),
             anchors=("guide-analysis",)),
        Page("guide.exports", "Exporting", "reference", _exports_html(), anchors=("guide-exports",)),
        Page(_td.PAGE_ID, "Controls in detail", "reference", _controls_html(),
             anchors=tuple(_td.anchor(k) for k in _td.keys())),
        Page("guide.badges", "Node badge gallery", "legend",
             _h1("Node badge gallery", "guide-badges") + _band(
                 "Small icons sit around the rim of each node, clockwise from the upper right, in four families: the evidence "
                 "tier (upper right), your own review mark (lower right), ecological context (lower left) and read caveats "
                 "(upper left).") + _badge_gallery()
             + _p(_link("expl:tree.badges", "How the badges behave") + " (size, detail, hover cards).", dim=True),
             anchors=("badge-gallery",)),
        Page("guide.legend", "The Legend tab", "legend", _legend_page_html(), anchors=("guide-legend",)),
        Page("guide.tiers", "Evidence tiers at a glance", "tiers", _tiers_page_html(), anchors=("tier-symbols",)),
        Page("guide.spokes", "The seven spokes, C and A", "tiers", _spoke_page_html(),
             anchors=tuple(f"spoke-{k}" for k in _spoke_keys())),
    ]


def _ul(items: Sequence[str]) -> str:
    return "<ul style='color:@FG@; font-size:10pt;'>" + "".join(f"<li style='margin:2px 0;'>{i}</li>" for i in items) + "</ul>"


def _layout_html() -> str:
    t = lambda eid: _link(f"expl:{eid}", _ex.get(eid).title)       # noqa: E731
    return "".join([
        _h1("The window at a glance", "guide-layout"),
        _band("The main window has a toolbar across the top, the taxonomy tree in the middle, side panels for the Legend, "
              "samples and metadata on the left, the Taxon details and spider chart on the right, and the alignment, "
              "coverage, damage and authentication tabs along the bottom."),
        _h2("Where each part is explained"),
        _ul([f"<b>Toolbar and filters:</b> {t('toolbar.rank_clade')}, {t('toolbar.evidence_filter')}.",
             f"<b>Tree:</b> {t('tree.node')}, {t('tree.badges')}, {t('tree.color_by')}; display settings: "
             f"{t('display.layout_shape')}, {t('display.count_norm')}, {t('display.labels')}.",
             f"<b>Left panels:</b> {_link('page:guide.legend', 'The Legend tab')}, {t('samples.types')}, {t('toptaxa.table')}.",
             f"<b>Right panels:</b> {t('details.table')} and the spider chart ({_link('page:guide.spokes', 'the seven spokes, C and A')}).",
             f"<b>Bottom tabs:</b> {t('alignment.window')}, {t('coverage.plot')}, {t('damage.plot')}, {t('authtab.plots')}.",
             f"<b>Further views:</b> {t('assembly.readiness')}, {t('readfate.funnel')}, {t('plausibility.audit')}.",
             f"<b>Selection and review:</b> {t('selection.presets')}, {t('review.marks')}, {t('tier.user_t6')}.",
             f"<b>Exports:</b> {_link('page:guide.exports', 'Exporting')}."])])


def _analysis_html() -> str:
    return "".join([
        _h1("The Analysis tab: exploratory charts", "guide-analysis"),
        _band("Open it from View, Analyze (or press A). It has three sub-tabs: Exploratory charts, Assembly Candidates and "
              "Read Fate."),
        _p("Choose a chart (heatmap, bubble plot, bar chart, damage versus reads and more) from the left panel. Sample and "
           "taxon filters are on the left; global options (log or linear scale, font size, figure size and the Reads option) "
           "are in the bar at the top. Charts export as PNG, SVG or CSV."),
        _ul(["<b>Reads: Clade or Direct.</b> Selecting a higher-rank node aggregates its whole subtree (clade reads); Direct "
             "counts only reads assigned exactly at the taxon. Proportion, diversity and ordination charts switch to Direct "
             "automatically if a taxon and one of its descendants are both selected, and the figure says so.",
             "<b>Samples.</b> Charts, the CSV and the R export use the ticked samples only, so the numbers on screen equal "
             "the export. Blank (negative-control) samples carry a [blank] badge and start unticked.",
             "<b>Exploratory.</b> Diversity, rarefaction, PCoA, PCA and sample-correlation charts are headed "
             "(exploratory): they use raw read counts (not rarefied, no library-size correction) and are not for "
             "statistical inference. They are computed over the selected taxa only (so 'Observed' is the richness of "
             "your selection, not of the sample), and the figure says so.",
             "<b>Stacked Bar</b> keeps the taxa with the most reads (the Max taxa box sets how many) and pools the "
             "rest into an 'Other' band, so the bars add up and Proportional reads as the true share. "
             "<b>PCA</b> plots the principal-component scores; PCoA percentages use the positive eigenvalues, in the "
             "viewer and in the R export alike.",
             "<b>Exports record their context.</b> The reproducible-code README (and a .provenance.txt next to a CSV) "
             "lists the toolbar tier / read filter (which the Analysis panel does not apply), the taxa you marked T6 "
             "(a user_t6 column in the data), the ticked and unticked samples and how blanks were handled.",
             "<b>Damage charts</b> plot the mean per-read damage score, a different quantity from the pooled terminal C to "
             "T shown in the Authentication tab; the dashed line is the median, not a cut-off.",
             "Nothing is drawn, and nothing is written, when no taxon or sample is selected."]),
        _p("See also " + _link("expl:assembly.readiness", "Assembly readiness") + " and "
           + _link("expl:readfate.funnel", "Read fate") + ".", dim=True)])


def _exports_html() -> str:
    return "".join([
        _h1("Exporting", "guide-exports"),
        _band("Everything you see can be saved: the tables as CSV, the charts as PNG or SVG, and a whole analysis as "
              "a self-contained report or archive."),
        _ul(["<b>File, Export top taxa CSV:</b> all taxa in the current view.",
             "<b>File, Export BIOM v1.0:</b> a taxa by samples count matrix for QIIME2, phyloseq or R.",
             "<b>File, Export HTML report:</b> a standalone summary report with top taxa, statistics and damage overview.",
             "<b>File, Export compressed archive:</b> compress the current .fillet file for sharing; Open compressed "
             "database opens it again without manual decompression.",
             "<b>Analysis tab, Export:</b> PNG, SVG or CSV from any chart; Export reproducible code writes the data, a "
             "standalone R script that redraws the chart, and a README."]),
        _p("More: " + _link("expl:export.theme", "Export theme") + " &middot; "
           + _link("expl:export.auth_overview", "The authenticity overview PDF") + ".", dim=True)])


def _controls_html() -> str:
    out = [_h1("Controls in detail", "guide-controls"),
           _band("Hover text in Fillet is kept to a line or two. The longer explanation of a control is here; pressing F1 "
                 "while the control is focused, or its ? button, opens this page at the right entry.")]
    for k in _td.keys():
        out.append(_h2(_td.title(k), _td.anchor(k)))
        out.append(_p("<b>Hover text:</b> " + _esc(_td.short(k)), dim=True))
        out.extend(_p(_esc(para)) for para in _td.detail(k))
    return "".join(out)


def _spoke_keys() -> List[str]:
    from .authenticity_spokes import SPOKE_NAMES
    return [*SPOKE_NAMES, "C", "A", "eco", "tier"]


@lru_cache(maxsize=1)
def pages() -> Tuple[Page, ...]:
    """All pages in table-of-contents order (cached; the content does not change while the program runs)."""
    ps: List[Page] = []
    ps += _extra_pages()
    ps += _relic_pages()
    area_order = list(AREAS)
    level_order = {lv: i for i, lv in enumerate(_ex.LEVELS)}
    for area in area_order:
        for ex in sorted((e for e in _ex.all_explainers() if e.area == area), key=lambda e: (level_order[e.level], e.title.lower())):
            ps.append(explainer_page(ex))
    ps += _wizard_pages()
    ps.append(_glossary_page())
    order = {s.id: i for i, s in enumerate(SECTIONS)}
    ps.sort(key=lambda p: order.get(p.section, 99))        # stable: keeps the order inside a section
    return tuple(_finish(p) for p in ps)


def _finish(p: Page) -> Page:
    body = p.html if p.kind == "md" else plain_text(p.html)
    return Page(p.id, p.title, p.section, p.html, p.kind, p.anchors, p.explainer, (p.title + " " + body).strip())


@lru_cache(maxsize=1)
def _index() -> Dict[str, Page]:
    return {p.id: p for p in pages()}


def page(page_id: str) -> Optional[Page]:
    return _index().get(page_id)


def has_page(page_id: str) -> bool:
    return page_id in _index()


def sections() -> List[Tuple[Section, List[Page]]]:
    """[(section, pages)] for the sections that have pages, in order."""
    out = []
    for s in SECTIONS:
        ps = [p for p in pages() if p.section == s.id]
        if ps:
            out.append((s, ps))
    return out


@lru_cache(maxsize=1)
def _anchor_index() -> Dict[str, str]:
    idx: Dict[str, str] = {}
    for p in pages():
        for a in p.anchors:
            idx.setdefault(a, p.id)
    return idx


def page_of_anchor(anchor: str) -> Optional[str]:
    return _anchor_index().get(anchor)


def resolve(target: str) -> Optional[Tuple[str, str]]:
    """Resolve a link target to ``(page id, anchor)``; ``None`` if it does not exist.

    Accepts an explainer id (``tree.badges``), ``expl:ID``, ``page:ID[#anchor]``, ``gloss:ID``, ``spoke:KEY`` and a bare
    anchor name."""
    t = (target or "").strip()
    if not t:
        return None
    if t.startswith("expl:"):
        t = t[5:]
    if t.startswith("gloss:"):
        gid = t[6:]
        return ("glossary", f"gloss-{gid}") if f"gloss-{gid}" in _anchor_index() else None
    if t.startswith("spoke:"):
        k = t[6:]
        return ("guide.spokes", f"spoke-{k}") if f"spoke-{k}" in _anchor_index() else None
    if t.startswith("page:"):
        pid, _, anc = t[5:].partition("#")
        return (pid, anc) if has_page(pid) else None
    if has_page(t):
        p = page(t)
        return (t, p.anchors[0] if p.anchors and p.explainer else "")
    pid = page_of_anchor(t)
    return (pid, t) if pid else None


def search(query: str) -> List[Tuple[Page, str]]:
    """Pages containing every word of ``query`` (title hits first), each with a short text snippet."""
    words = [w for w in re.split(r"\s+", (query or "").lower().strip()) if w]
    if not words:
        return []
    hits: List[Tuple[int, int, Page, str]] = []
    for i, p in enumerate(pages()):
        low = p.text.lower()
        if all(w in low for w in words):
            tl = p.title.lower()
            score = 0 if all(w in tl for w in words) else 1
            j = low.find(words[0])
            snip = p.text[max(0, j - 40): j + 90].strip()
            hits.append((score, i, p, snip))
    hits.sort(key=lambda h: (h[0], h[1]))
    return [(p, s) for _sc, _i, p, s in hits]


# ── integrity ───────────────────────────────────────────────────────────────────────────────────────────────────────

def image_tokens() -> List[str]:
    out = []
    for p in pages():
        if p.kind == "html":
            out += _IMG_RE.findall(p.html)
    return out


def check() -> List[str]:
    """Problems with the manual (empty = fine): unresolved links, explainers without a page, unknown image tokens."""
    errs: List[str] = []
    for eid in _ex.all_ids():
        if not has_page(eid):
            errs.append(f"explainer {eid!r} has no manual page")
    ids = [p.id for p in pages()]
    for d in {i for i in ids if ids.count(i) > 1}:
        errs.append(f"duplicate page id {d!r}")
    for p in pages():
        if p.kind == "html":
            for href in _HREF_RE.findall(p.html):
                if href.startswith("#"):
                    if href[1:] not in p.html:
                        errs.append(f"[{p.id}] in-page link {href!r} has no anchor")
                elif href.startswith(("expl:", "gloss:", "spoke:", "page:")) and resolve(href) is None:
                    errs.append(f"[{p.id}] link {href!r} does not resolve")
        else:
            for m in re.finditer(r"\]\((page:[^)]+)\)", p.html):
                if resolve(m.group(1)) is None:
                    errs.append(f"[{p.id}] link {m.group(1)!r} does not resolve")
    known = ("badge/", "tier/", "dot/", "swatch/")
    for tok in image_tokens():
        if not tok[len(IMG_PREFIX):].startswith(known):
            errs.append(f"unknown image token {tok!r}")
    return errs


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse
    ap = argparse.ArgumentParser(prog="python -m fillet.manual", description="Check or list the Fillet Manual.")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true", help="exit 1 when a link, anchor or image token does not resolve")
    g.add_argument("--toc", action="store_true", help="print the table of contents")
    a = ap.parse_args(argv)
    from fillet import manual as me      # the imported copy (same reason as fillet.explainers.main)
    if a.toc:
        for s, ps in me.sections():
            print(s.title)
            for p in ps:
                print(f"  {p.id}  {p.title}")
        return 0
    errs = me.check()
    for e in errs:
        print(e)
    return 1 if errs else 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
