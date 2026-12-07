"""Explainer registry: one stable id -> one plain-language help page.

Qt-free. Every clickable ``?`` / "Learn more" in the GUI resolves an id here (see ``gui/explainer_widgets.py``), and the
manual page ``docs/EXPLAINERS_GENERATED.md`` is rendered from the same data (``render_markdown``), so GUI and manual cannot
drift apart.

Model
-----
``Explainer`` = id, title, one-line ``tooltip``, short paragraph (``short``), ``learn_more`` paragraphs, ``related`` ids,
``doc_anchor``, ``level`` (high / medium / low), ``area``, an internal ``source`` field
(file:line citations of the code each claim was checked against; never shown to users) and ``limits`` (an honest-limits
paragraph).  Any text field may be a string or a zero-argument callable returning a string (or list of strings): callables
are how the pages stay in sync with live code constants (tier wording, support thresholds, shipped defaults).  Tier text is
ALWAYS taken from ``authenticity_spokes`` / ``evidence_tier``; never typed here.

Mini markup inside text
-----------------------
``{{term|label}}`` glossary link (``fillet.glossary`` id, or one of ``GLOSSARY_ADDITIONS`` below),
``{{@Spoke|label}}`` spoke popup link (a key of ``relic_overview.POPUP_KEYS``),
``{{#explainer.id|label}}`` link to another explainer.
Paragraph conventions (for ``learn_more``): ``"## Heading"``; a paragraph whose lines all start with ``"- "`` is a bullet list;
a paragraph whose lines all start with ``"|"`` is a table (first row = header).

CLI: ``python -m fillet.explainers --write docs/EXPLAINERS_GENERATED.md`` / ``--check docs/EXPLAINERS_GENERATED.md``.
"""
from __future__ import annotations

import ast
import html as _html
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple, Union

Text = Union[str, Callable[[], Union[str, Sequence[str]]]]

LEVELS: Tuple[str, ...] = ("high", "medium", "low")
#: display order of the manual: area key -> heading
AREAS: Dict[str, str] = {
    "tree": "Tree view",
    "toolbar": "Toolbar and filters",
    "details": "Taxon details panel",
    "tier": "Evidence tier",
    "display": "Display options",
    "selection": "Selection, presets and review marks",
    "samples": "Samples",
    "toptaxa": "Top Taxa",
    "damage": "Damage plot and fragment length",
    "coverage": "Coverage plot",
    "alignment": "Alignment viewer",
    "authtab": "Authentication tab",
    "assembly": "Assembly readiness",
    "readfate": "Read fate",
    "plausibility": "Plausibility audit",
    "run": "Run dialog",
    "export": "Export",
    "simulation": "Simulation summary and explorer",
}

_ID_RE = re.compile(r"^[a-z][a-z0-9_]*(\.[a-z][a-z0-9_]*)+$")
_MARK_RE = re.compile(r"\{\{([#@]?[A-Za-z0-9_. ]+)\|([^{}]+)\}\}")
_SRC_RE = re.compile(r"^[\w./\-]+\.(py|toml|md):\d+(-\d+)?$")

#: glossary entries this module proposes (not yet in glossary.py: merge them there).  Same shape as
#: ``fillet.glossary.GLOSSARY``: id -> (term, aliases, definition).  Every definition checked against the code (see source).
GLOSSARY_ADDITIONS: Dict[str, Tuple[str, Tuple[str, ...], str]] = {
    "direct_reads": (
        "Direct reads", ("direct hard reads", "direct"),
        "Reads whose final assignment stopped at exactly this taxon (not at one of its descendants). The count of "
        "reads assigned to this node itself."),
    "clade_reads": (
        "Clade reads", ("cumulative reads", "clade total"),
        "Reads assigned to this taxon plus every taxon below it in the tree. Always at least as large as the direct reads."),
    "rpm": (
        "RPM (reads per million)", ("reads per million",),
        "A read count divided by the total number of input reads, times one million. It lets you compare samples that "
        "were sequenced to different depths."),
    "stack_ses": (
        "Stack excess score (SES)", ("ses", "stack excess", "per-reference ses"),
        "How much more concentrated the reads are on the busiest 50-base stretch of a reference than an even spread "
        "would predict. About 1 means evenly spread; large values mean a pile-up on one spot, a classic false-positive sign."),
    "assembly_readiness": (
        "Assembly readiness (A to D)", ("assembly tier", "coverage class", "readiness"),
        "A grade for whether a taxon's reads cover enough of a reference genome to try assembling it. It is not the "
        "evidence tier: it says nothing about how strong the evidence for the call is."),
    "read_fate": (
        "Read fate", ("fate", "read fate ledger"),
        "Where each read ended up as it moved through the pipeline: dropped in preprocessing, not aligned, left "
        "unclassified, or assigned to a taxon."),
    "novel_reads": (
        "Novel reads", ("novel", "unknown reads"),
        "Reads that aligned to a reference but could not be confidently assigned to any taxon, for example because the "
        "true source is not in the database or only distant relatives are."),
    "krakenuniq": (
        "KrakenUniq", ("krakenuniq screening", "kraken screening"),
        "A fast k-mer based classifier used as a first pass to find which taxa are probably present, so that the slower "
        "alignment step only has to consider references for those taxa."),
    "review_mark": (
        "Review mark", ("review marks", "mark as"),
        "A personal label you can put on a taxon in the tree (reviewed, uncertain, rejected, contaminant) to keep track of "
        "your own decisions. It is stored on your computer and does not change any score or the classification."),
    "badge_strip": (
        "Node badges", ("badges", "badge ring"),
        "The small icons around a tree node's rim, in four families placed clockwise from the upper right: the evidence tier, "
        "your own review mark, ecological context (regional list, fossil record, flagged) and read caveats (conflicted reads, "
        "deconvolved node). Each keeps the same screen size at every zoom and never covers the node centre; the Legend paints the same icons."),
}


# ── model ───────────────────────────────────────────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class Explainer:
    id: str
    title: str
    tooltip: Text                       # one line, no newline, shown on hover of the ? button
    short: Text                         # short paragraph (popup "In short" band, manual blurb)
    learn_more: Tuple[Text, ...]        # the long text (paragraph conventions in the module docstring)
    area: str
    level: str = "medium"
    related: Tuple[str, ...] = ()
    doc_anchor: str = ""
    source: Tuple[str, ...] = ()        # INTERNAL: file:line citations of the code the text was checked against
    limits: Text = ""                   # honest limits ("tuned on simulated libraries", ...); rendered under learn_more
    glossary: Tuple[str, ...] = ()      # extra glossary ids to offer as "Glossary" links (markup links are found automatically)

    def anchor(self) -> str:
        return self.doc_anchor or ("explainer-" + self.id.replace(".", "-").replace("_", "-"))

    # -- resolved text ------------------------------------------------------------------------------------------
    def tooltip_text(self) -> str:
        return " ".join(_resolve_one(self.tooltip).split())

    def short_text(self) -> str:
        return _resolve_one(self.short).strip()

    def paragraphs(self) -> List[str]:
        """Resolved learn_more paragraphs; adjacent bullet items (or table rows) are merged into one list (or table)."""
        raw: List[str] = []
        for t in self.learn_more:
            raw.extend(_resolve_many(t))
        out: List[str] = []
        for p in raw:
            k = _para_kind(p)
            if out and k in ("bullets", "table") and _para_kind(out[-1]) == k:
                out[-1] = out[-1] + "\n" + p
            else:
                out.append(p)
        return out

    def limits_text(self) -> str:
        return _resolve_one(self.limits).strip()

    def all_text(self) -> str:
        """Everything a user can read (title + tooltip + short + learn_more + limits), markup removed."""
        parts = [self.title, self.tooltip_text(), self.short_text(), *self.paragraphs(), self.limits_text()]
        return "\n".join(strip_markup(p) for p in parts if p)

    def referenced_ids(self) -> Dict[str, List[str]]:
        """Markup targets found in the text: {'gloss': [...], 'spoke': [...], 'expl': [...]}."""
        found: Dict[str, List[str]] = {"gloss": [], "spoke": [], "expl": []}
        for chunk in [self.tooltip_text(), self.short_text(), *self.paragraphs(), self.limits_text()]:
            for key, _label in _MARK_RE.findall(chunk or ""):
                kind, target = _classify(key)
                found[kind].append(target)
        return found


def _resolve_one(t: Text) -> str:
    v = t() if callable(t) else t
    if isinstance(v, str):
        return v
    return "\n\n".join(v)


def _resolve_many(t: Text) -> List[str]:
    v = t() if callable(t) else t
    if isinstance(v, str):
        return [v]
    return [str(x) for x in v]


def _classify(key: str) -> Tuple[str, str]:
    key = key.strip()
    if key.startswith("@"):
        return "spoke", key[1:]
    if key.startswith("#"):
        return "expl", key[1:]
    return "gloss", key


# ── registry ────────────────────────────────────────────────────────────────────────────────────────────────────────

REGISTRY: Dict[str, Explainer] = {}
_LOADED = False


def register(ex: Explainer) -> Explainer:
    """Add an explainer; raises ValueError on a duplicate id."""
    if ex.id in REGISTRY:
        raise ValueError(f"duplicate explainer id: {ex.id}")
    REGISTRY[ex.id] = ex
    return ex


def _ensure_loaded() -> None:
    global _LOADED
    if _LOADED:
        return
    _LOADED = True
    from . import explainers_content_a, explainers_content_b, explainers_content_c  # noqa: F401  (they call register() at import)


def get(explainer_id: str) -> Explainer:
    _ensure_loaded()
    try:
        return REGISTRY[explainer_id]
    except KeyError:
        raise KeyError(f"unknown explainer id: {explainer_id!r}") from None


def has(explainer_id: str) -> bool:
    _ensure_loaded()
    return explainer_id in REGISTRY


def all_ids() -> List[str]:
    _ensure_loaded()
    return sorted(REGISTRY)


def all_explainers() -> List[Explainer]:
    _ensure_loaded()
    return [REGISTRY[i] for i in sorted(REGISTRY)]


def by_level(level: str) -> List[Explainer]:
    return [e for e in all_explainers() if e.level == level]


def search(text: str) -> List[Explainer]:
    """Case-insensitive search over title, tooltip and short text (for a future Help-menu index)."""
    t = (text or "").strip().lower()
    if not t:
        return all_explainers()
    return [e for e in all_explainers() if t in e.title.lower() or t in e.tooltip_text().lower() or t in e.short_text().lower()]


def glossary_entry(term_id: str) -> Optional[Tuple[str, Tuple[str, ...], str]]:
    """(term, aliases, definition) from ``fillet.glossary`` or, failing that, ``GLOSSARY_ADDITIONS``."""
    from .glossary import GLOSSARY
    return GLOSSARY.get(term_id) or GLOSSARY_ADDITIONS.get(term_id)


# ── markup ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def strip_markup(text: str) -> str:
    """Plain text: ``{{target|label}}`` -> ``label``."""
    return _MARK_RE.sub(lambda m: m.group(2), text or "")


def markup_to_html(text: str, link_colour: str = "#8cc4f0") -> str:
    """Escape ``text`` and turn the three link kinds into ``<a href="gloss:ID|spoke:KEY|expl:ID">`` anchors."""
    out: List[str] = []
    pos = 0
    for mo in _MARK_RE.finditer(text or ""):
        out.append(_html.escape(text[pos:mo.start()]))
        kind, target = _classify(mo.group(1))
        out.append(f'<a href="{kind}:{_html.escape(target)}" '
                   f'style="color:{link_colour};">{_html.escape(mo.group(2))}</a>')
        pos = mo.end()
    out.append(_html.escape((text or "")[pos:]))
    return "".join(out)


def _para_kind(p: str) -> str:
    if p.startswith("## "):
        return "heading"
    lines = [ln for ln in p.split("\n") if ln.strip()]
    if lines and all(ln.lstrip().startswith("- ") for ln in lines):
        return "bullets"
    if lines and all(ln.lstrip().startswith("|") for ln in lines):
        return "table"
    return "para"


def _table_rows(p: str) -> List[List[str]]:
    rows = []
    for ln in p.split("\n"):
        ln = ln.strip()
        if not ln:
            continue
        protected = re.sub(r"\{\{[^{}]*\}\}", lambda m: m.group(0).replace("|", "\x00"), ln)   # keep {{id|label}} whole
        cells = [c.strip().replace("\x00", "|") for c in protected.strip("|").split("|")]
        if all(set(c) <= set("-: ") and c for c in cells):    # the "| --- | --- |" separator row
            continue
        rows.append(cells)
    return rows


def paragraph_html(p: str, link_colour: str = "#8cc4f0", fg: str = "#e6edf3", head: str = "#7fb4e0",
                   size_pt: float = 10.0) -> str:
    """One learn_more paragraph as rich text (Qt's HTML subset: div/b/ul/table only)."""
    kind = _para_kind(p)
    if kind == "heading":
        return (f'<div style="color:{head}; font-weight:bold; font-size:{size_pt + 1.5}pt; margin-top:12px; margin-bottom:3px;">'
                f'{_html.escape(p[3:].strip())}</div>')
    if kind == "bullets":
        items = "".join(f'<li style="margin:2px 0;">{markup_to_html(ln.lstrip()[2:], link_colour)}</li>'
                        for ln in p.split("\n") if ln.strip())
        return f'<ul style="margin:4px 0 4px 14px; color:{fg}; font-size:{size_pt}pt;">{items}</ul>'
    if kind == "table":
        rows = _table_rows(p)
        body = []
        for i, r in enumerate(rows):
            tag = "th" if i == 0 else "td"
            cells = "".join(f'<{tag} style="padding:2px 8px; text-align:left; color:{fg};">'
                            f'{markup_to_html(c, link_colour)}</{tag}>' for c in r)
            body.append(f"<tr>{cells}</tr>")
        return f'<table cellspacing="0" cellpadding="2" style="margin:4px 0; font-size:{size_pt - 0.5}pt;">{"".join(body)}</table>'
    return f'<div style="margin:4px 0; color:{fg}; font-size:{size_pt}pt; line-height:130%;">{markup_to_html(p, link_colour)}</div>'


# ── validation ──────────────────────────────────────────────────────────────────────────────────────────────────────

def validate_explainer(ex: Explainer, known_ids: Optional[Iterable[str]] = None) -> List[str]:
    """Problems with one explainer (empty list = fine)."""
    from .relic_overview import POPUP_KEYS
    ids = set(known_ids) if known_ids is not None else set(REGISTRY)
    errs: List[str] = []
    tag = f"[{ex.id}]"
    if not _ID_RE.match(ex.id):
        errs.append(f"{tag} id must look like 'area.name' (lowercase, dot-separated)")
    if ex.level not in LEVELS:
        errs.append(f"{tag} level {ex.level!r} not in {LEVELS}")
    if ex.area not in AREAS:
        errs.append(f"{tag} area {ex.area!r} not in AREAS")
    if not ex.title.strip():
        errs.append(f"{tag} empty title")
    tip = ex.tooltip_text()
    if not tip or "\n" in _resolve_one(ex.tooltip).strip() or len(tip) > 160:
        errs.append(f"{tag} tooltip must be one non-empty line of at most 160 characters (got {len(tip)})")
    if tip.rstrip().endswith("(click for more)") or "Click ? for more" in tip:
        errs.append(f"{tag} tooltip must not carry the 'click for more' hint (the widget helper appends it)")
    sh = ex.short_text()
    if not sh or len(sh) > 700:
        errs.append(f"{tag} short paragraph must be 1-700 characters (got {len(sh)})")
    if not ex.paragraphs():
        errs.append(f"{tag} learn_more is empty")
    if not ex.source:
        errs.append(f"{tag} source citations missing")
    for s in ex.source:
        if not _SRC_RE.match(s):
            errs.append(f"{tag} bad source citation {s!r} (expected path/to/file.py:123)")
    for r in ex.related:
        if r not in ids:
            errs.append(f"{tag} related id {r!r} does not resolve")
        if r == ex.id:
            errs.append(f"{tag} lists itself as related")
    for g in ex.glossary:
        if glossary_entry(g) is None:
            errs.append(f"{tag} glossary id {g!r} unknown")
    refs = ex.referenced_ids()
    for g in refs["gloss"]:
        if glossary_entry(g) is None:
            errs.append(f"{tag} markup links unknown glossary id {g!r}")
    for k in refs["spoke"]:
        if k not in POPUP_KEYS:
            errs.append(f"{tag} markup links unknown spoke key {k!r}")
    for e in refs["expl"]:
        if e not in ids:
            errs.append(f"{tag} markup links unknown explainer id {e!r}")
    return errs


def validate_registry() -> List[str]:
    """All problems in the registry, including duplicate doc anchors."""
    _ensure_loaded()
    errs: List[str] = []
    seen_anchor: Dict[str, str] = {}
    for ex in all_explainers():
        errs.extend(validate_explainer(ex))
        a = ex.anchor()
        if a in seen_anchor:
            errs.append(f"[{ex.id}] doc anchor {a!r} already used by {seen_anchor[a]}")
        seen_anchor[a] = ex.id
    return errs


# ── live code constants (Qt-free access; the content modules use these) ─────────────────────────────────────────────

_PKG = Path(__file__).resolve().parent


def source_path(rel: str) -> Path:
    """Path of a file inside the fillet package (e.g. ``gui/tree_graphics.py``)."""
    return _PKG / rel


def read_source(rel: str) -> str:
    return source_path(rel).read_text(encoding="utf-8")


def literal_from_source(rel: str, name: str) -> Any:
    """``ast.literal_eval`` of a module-level ``NAME = {...}`` / ``NAME: T = {...}`` in a package file, WITHOUT importing it
    (so Qt-free).  Raises KeyError when the assignment is missing or not a literal (a code-sync test then fails loudly)."""
    tree = ast.parse(read_source(rel))
    for node in tree.body:
        tgt = None
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            tgt, val = node.targets[0].id, node.value
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) and node.value is not None:
            tgt, val = node.target.id, node.value
        if tgt == name:
            try:
                return ast.literal_eval(val)
            except ValueError as exc:
                raise KeyError(f"{rel}:{name} is not a plain literal ({exc})") from exc
    raise KeyError(f"{rel}: no module-level assignment named {name}")


def support_levels() -> Dict[str, dict]:
    """The Min. support thresholds (``tree_graphics._SUPPORT_LEVELS``), read from source."""
    return literal_from_source("gui/tree_graphics.py", "_SUPPORT_LEVELS")


def tier_colours() -> Dict[int, str]:
    """Tier -> colour hex of the tier symbol (``tier_symbols``): tree_graphics._AUTH_TIER_COLORS (the tier-mode
    node fill) is built from the same palette, so this is also the node colour. Flagged tiers 0/6 use the red X."""
    from . import tier_symbols as ts
    out = {t: ts.fill_colour(t).lower() for t in (1, 2, 3, 4, 5)}
    out[0] = out[6] = ts.FLAG_RED.lower()
    return out


# ── Markdown manual ─────────────────────────────────────────────────────────────────────────────────────────────────

_LEVEL_LABEL = {"high": "high priority", "medium": "medium priority", "low": "low priority"}
_GENERATED_HEADER = (
    "<!-- GENERATED by `python -m fillet.explainers --write docs/EXPLAINERS_GENERATED.md`. Do not edit by hand. -->\n"
)


def _md_inline(text: str) -> str:
    """Markup -> Markdown: explainer links become in-page anchors, glossary/spoke links plain bold-free text."""
    def sub(m):
        kind, target = _classify(m.group(1))
        label = m.group(2)
        if kind == "expl" and target in REGISTRY:
            return f"[{label}](#{REGISTRY[target].anchor()})"
        return label
    return _MARK_RE.sub(sub, text)


def _md_paragraph(p: str) -> str:
    kind = _para_kind(p)
    if kind == "heading":
        return "#### " + p[3:].strip()
    if kind == "bullets":
        return "\n".join("- " + _md_inline(ln.lstrip()[2:]) for ln in p.split("\n") if ln.strip())
    if kind == "table":
        rows = _table_rows(p)
        head = "| " + " | ".join(_md_inline(c) for c in rows[0]) + " |"
        sep = "| " + " | ".join("---" for _ in rows[0]) + " |"
        body = ["| " + " | ".join(_md_inline(c) for c in r) + " |" for r in rows[1:]]
        return "\n".join([head, sep, *body])
    return _md_inline(p)


def render_markdown() -> str:
    """The whole registry as one Markdown document (deterministic: sorted by area order, level, id)."""
    _ensure_loaded()
    area_order = list(AREAS)
    level_order = {lv: i for i, lv in enumerate(LEVELS)}
    out: List[str] = [_GENERATED_HEADER, "# Fillet GUI explainers (generated)\n",
                      "Every `?` button and \"Learn more\" link in the Fillet GUI opens one of the pages below. "
                      "The text is written for a reader with no background in bioinformatics. Thresholds and wording "
                      "shown here are read from the code, so this page follows the version it was generated from.\n"]
    out.append("## Contents\n")
    for area in area_order:
        items = [e for e in all_explainers() if e.area == area]
        if not items:
            continue
        out.append(f"- **{AREAS[area]}**: " + ", ".join(f"[{e.title}](#{e.anchor()})" for e in
                   sorted(items, key=lambda e: (level_order[e.level], e.id))))
    out.append("")
    for area in area_order:
        items = sorted((e for e in all_explainers() if e.area == area), key=lambda e: (level_order[e.level], e.id))
        if not items:
            continue
        out.append(f"## {AREAS[area]}\n")
        for e in items:
            out.append(f'<a id="{e.anchor()}"></a>\n### {e.title}\n')
            out.append(f"*Id `{e.id}`*\n")
            out.append(f"> {_md_inline(e.tooltip_text())}\n")
            out.append(_md_inline(e.short_text()) + "\n")
            for p in e.paragraphs():
                out.append(_md_paragraph(p) + "\n")
            if e.limits_text():
                out.append("**Limits.** " + _md_inline(e.limits_text()) + "\n")
            if e.related:
                out.append("See also: " + ", ".join(f"[{REGISTRY[r].title}](#{REGISTRY[r].anchor()})" for r in e.related) + "\n")
    out.append("## Glossary additions proposed by this page set\n")
    out.append("| Term | Definition |\n| --- | --- |")
    for tid in sorted(GLOSSARY_ADDITIONS):
        term, _al, d = GLOSSARY_ADDITIONS[tid]
        out.append(f"| {term} | {d} |")
    out.append("")
    return "\n".join(out).rstrip() + "\n"


def write_markdown(path: Union[str, Path]) -> Path:
    p = Path(path)
    p.write_text(render_markdown(), encoding="utf-8")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse
    import sys
    ap = argparse.ArgumentParser(prog="python -m fillet.explainers", description="Render or check the explainer manual page.")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", metavar="PATH", help="write the Markdown manual page")
    g.add_argument("--check", metavar="PATH", help="exit 1 when PATH differs from the freshly rendered page")
    g.add_argument("--validate", action="store_true", help="print registry problems (exit 1 if any)")
    a = ap.parse_args(argv)
    # When run with ``python -m fillet.explainers`` this file is ``__main__``, while the content modules register into the
    # imported ``fillet.explainers``: always operate on the imported copy so both see the same registry.
    from fillet import explainers as me
    if a.validate:
        errs = me.validate_registry()
        for e in errs:
            print(e)
        return 1 if errs else 0
    if a.write:
        me.write_markdown(a.write)
        return 0
    cur = Path(a.check).read_text(encoding="utf-8") if Path(a.check).exists() else ""
    if cur != me.render_markdown():
        print(f"{a.check} is out of date; regenerate with: python -m fillet.explainers --write {a.check}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
