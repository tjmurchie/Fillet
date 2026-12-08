"""Find a setting by name, flag, key or help words (Qt-free; the wizard's search box calls :func:`search`).

Every catalogue record applying to the current workflow is a candidate. All words of the query must be found
(a word also counts as found when one of its synonyms is). Results are ranked: an exact flag or id first, then
names that start with the word, then other name matches, group names, and finally words in the summary and help
text. Settings the pipeline never reads ("not wired") are left out.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from .catalogue import Catalogue, Record, load_catalogue

DEFAULT_LIMIT = 30

# Everyday words people use for a setting, mapped to the words the catalogue uses.
SYNONYMS: Dict[str, Tuple[str, ...]] = {
    "cpu": ("threads", "cores"), "cpus": ("threads", "cores"), "cores": ("threads", "cpu"), "thread": ("threads",),
    "ram": ("memory",), "memory": ("ram",),
    "adapter": ("adapters", "trim", "trimming", "fastp"), "adapters": ("adapter", "trim"),
    "trim": ("trimming", "adapter"), "trimming": ("trim", "adapter"),
    "fp": ("false", "positive", "implausible"), "false": ("fp",),
    "kraken": ("screening", "krakenuniq"), "krakenuniq": ("kraken", "screening"), "screen": ("screening", "kraken"),
    "db": ("database",), "database": ("db", "databases"), "databases": ("database", "db"),
    "nt": ("blast",), "blast": ("nt",),
    "fossil": ("palaeo", "paleo", "fossils"), "palaeo": ("fossil", "paleo"), "paleo": ("fossil", "palaeo"),
    "ecology": ("plausibility", "gbif", "regional"), "plausible": ("plausibility",), "gbif": ("plausibility",),
    "age": ("date", "bp", "years"), "date": ("age",),
    "damage": ("deamination", "ancient"), "deamination": ("damage",),
    "dedup": ("duplicates", "duplicate", "deduplication"), "duplicates": ("dedup",),
    "lat": ("latitude",), "lon": ("longitude",), "long": ("longitude",), "coords": ("latitude", "longitude"),
    "output": ("outdir", "folder"), "outdir": ("output",), "folder": ("directory", "dir"),
    "reads": ("fastq", "query"), "fastq": ("reads",),
    "tax": ("taxonomy",), "taxonomy": ("nodes", "names"), "taxa": ("taxon", "taxonomy"),
    "control": ("blank", "negative"), "blank": ("control",),
    "resume": ("restart", "continue"),
}


@dataclass
class Hit:
    """One search result."""

    id: str
    label: str
    page: str
    group: str
    flag: str = ""
    level: str = ""
    score: int = 0
    why: str = ""                       # where the query matched: "name", "flag", "key", "group", "text"
    snippet: str = ""

    @property
    def caption(self) -> str:
        return self.label if not self.flag else "%s   %s" % (self.label, self.flag)


def words(text: str) -> List[str]:
    """Lower-case query words; a leading ``--`` or ``-`` is dropped so ``--min-length`` and ``min length`` agree."""
    return [w for w in re.split(r"[\s,;]+", (text or "").lower().strip()) if w]


def _norm(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", (text or "").lower()).strip()


@dataclass
class _Entry:
    rec: Record
    label: str
    ident: str
    flags: Tuple[str, ...]
    keys: str
    aliases: str
    group: str
    summary: str
    text: str


@lru_cache(maxsize=4)
def _entries(cat: Catalogue) -> Tuple[_Entry, ...]:
    out: List[_Entry] = []
    for rec in cat.records:
        flags = tuple((rec.cli or {}).get("flags", []) or [])
        cfg = ""
        if rec.config:
            cfg = "%s %s" % (rec.config.get("section", ""), rec.config.get("key", ""))
        try:
            group = cat.group_title(rec.group)
        except (KeyError, IndexError):
            group = rec.group
        sheet = ""
        if rec.sheet:
            sheet = str(rec.sheet.get("column", "") or "")
        out.append(_Entry(
            rec=rec, label=_norm(rec.label or rec.id), ident=_norm(rec.id), flags=tuple(f.lower() for f in flags),
            keys=_norm(cfg + " " + sheet), aliases=_norm(" ".join(rec.aliases)), group=_norm(group),
            summary=_norm(rec.summary or ""),
            text=_norm(" ".join((rec.help or "", rec.why_default or "", rec.when_to_change or "", rec.effects or "")))))
    return tuple(out)


def _word_in(word: str, hay: str) -> bool:
    """True when *word* starts a word of *hay* (so ``ram`` does not match ``program``)."""
    return bool(word) and (hay.startswith(word) or (" " + word) in hay)


def _starts(word: str, hay: str) -> bool:
    return hay.startswith(word) or (" " + word) in hay


def _score_word(entry: _Entry, word: str, raw: str) -> Tuple[int, str]:
    """Best (score, where) for one word against one entry; (0, "") when it does not occur."""
    bare = raw.lstrip("-")
    flag_names = [f.lstrip("-") for f in entry.flags]
    if raw.startswith("-") and bare in flag_names:
        return 120, "flag"
    if bare in flag_names:
        return 100, "flag"
    if bare == entry.ident.replace(" ", "-") or word == entry.ident:
        return 100, "name"
    best, where = 0, ""
    options = (
        (80, "name", _starts(word, entry.label) and (entry.label.startswith(word) or word in entry.label.split())),
        (70, "flag", any(_starts(word, _norm(f)) for f in entry.flags)),
        (60, "name", _starts(word, entry.label)),
        (55, "key", _word_in(word, entry.keys) or _word_in(word, entry.ident)),
        (45, "name", _word_in(word, entry.label)),
        (40, "flag", any(_word_in(word, _norm(f)) for f in entry.flags)),
        (35, "name", _word_in(word, entry.aliases)),
        (20, "group", _word_in(word, entry.group)),
        (12, "text", _word_in(word, entry.summary)),
        (5, "text", _word_in(word, entry.text)),
    )
    for score, kind, ok in options:
        if ok and score > best:
            best, where = score, kind
    return best, where


def _expand(word: str) -> List[str]:
    return [word] + [s for s in SYNONYMS.get(word.lstrip("-"), ()) if s != word]


def score_entry(entry: _Entry, query_words: Sequence[str]) -> Tuple[int, str]:
    """Total score of *entry* for the query (0 when any word is missing) and the best place it matched."""
    total, best_where, best_score = 0, "", 0
    for raw in query_words:
        word = _norm(raw)
        if not word:
            continue
        got, where = _score_word(entry, word, raw)
        for alt in _expand(word)[1:]:                          # a synonym counts for half
            s, w = _score_word(entry, _norm(alt), alt)
            if s // 2 > got:
                got, where = s // 2, w
        if got == 0:
            return 0, ""
        total += got
        if got > best_score:
            best_score, best_where = got, where
    return total, best_where


def _snippet(rec: Record) -> str:
    text = " ".join((rec.summary or rec.help or "").split())
    match = re.search(r"(?<=[.!?])\s+(?=[A-Z])", text)
    text = text[:match.start()] if match else text
    return text if len(text) <= 110 else text[:107].rstrip() + "..."


# Options whose catalogue page (which also fixes the order of the emitted command line, so it is left alone) is no
# longer where the wizard shows them: the simulation mark, the truth manifest and the description file are on the Samples
# page; the grading settings (NT index, minimum resolution fraction, strict) are on the Simulation page.
SEARCH_PAGE_OVERRIDES = {
    "simulation": "samples", "simulation-ground-truth-manifest": "samples", "simulation-metadata": "samples",
    "simulation-nt-index": "simulation", "simulation-min-resolution-fraction": "simulation", "simulation-strict": "simulation",
}


def search(query: str, workflow: str = "batch", *, pages: Optional[Iterable[str]] = None, limit: int = DEFAULT_LIMIT,
           catalogue: Optional[Catalogue] = None) -> List[Hit]:
    """Ranked hits for *query* among the settings of *workflow*.

    *pages* limits the results to those page keys (the window passes the pages the workflow shows). An empty
    query returns an empty list."""
    qwords = words(query)
    if not qwords:
        return []
    cat = catalogue or load_catalogue()
    allowed: Optional[Set[str]] = set(pages) if pages is not None else None
    from . import optionrows
    unwired = {r.id for r in optionrows.unwired_records(workflow, cat)}
    order = {p: i for i, p in enumerate(cat.pages)}
    scored: List[Tuple[int, int, int, str, Hit]] = []
    for entry in _entries(cat):
        rec = entry.rec
        if not rec.applies_to(workflow) or rec.id in unwired:
            continue
        page = SEARCH_PAGE_OVERRIDES.get(rec.id, rec.page)
        if allowed is not None and page not in allowed:
            continue
        score, where = score_entry(entry, qwords)
        if score <= 0:
            continue
        flag = (rec.cli or {}).get("flags", [""])[0] if rec.cli else ""
        hit = Hit(id=rec.id, label=rec.label or rec.id, page=page, group=entry.group, flag=flag or "",
                  level=rec.level, score=score, why=where, snippet=_snippet(rec))
        scored.append((-score, order.get(page, 99), len(hit.label), hit.label.lower(), hit))
    scored.sort(key=lambda t: t[:4])
    return [t[4] for t in scored[:limit]]
