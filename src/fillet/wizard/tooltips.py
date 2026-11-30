"""Tooltips of the launch wizard (no Qt): one text builder for every option row and every custom control.

A tooltip has up to four parts, always in the same order:

* What it does
* Why the default is what it is (marked "Optimised default." only when the catalogue text sets ``optimised = true`` for the
  value, otherwise "Standard default.")
* Effect of changing it
* When to change it

The parts come from the catalogue record (``summary`` or the parser help, ``why_default``, ``risk`` or ``effects``,
``when_to_change``). A part the source does not supply is left out; nothing is guessed. Custom controls that are not
catalogue options build the same layout with :func:`tooltip_from_parts`.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from html import escape
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

MAX_WIDTH_PX = 440
OPTIMISED = "Optimised default."
STANDARD = "Standard default."
HEADINGS = ("What it does", "Why this default", "Effect of changing it", "When to change it")

# Statuses whose value is not a validated default: the status itself says how to read the setting.
_STATUS_LINE = {
    "opt-in": "Off by default and not part of the validated settings.",
    "experimental": "Experimental: off by default and not validated.",
    "provisional": "Provisional: not yet calibrated by a validation run.",
    "unwired": "This setting has no effect.",
    "deprecated": "Superseded by another setting.",
}


@dataclass(frozen=True)
class TipParts:
    """The four parts of one tooltip (empty string = not supplied) and the optimised flag."""

    title: str
    flag: str
    what: str
    why: str
    effect: str
    when: str
    optimised: bool
    standard: bool = True       # say "Standard default." when no rationale is supplied (settings, not buttons)

    def present(self) -> Tuple[str, ...]:
        names = ("what", "why", "effect", "when")
        return tuple(n for n in names if getattr(self, n))

    def missing(self) -> Tuple[str, ...]:
        return tuple(n for n in ("what", "why", "effect", "when") if not getattr(self, n))


def _clean(text: Optional[str]) -> str:
    return " ".join((text or "").split())


def _sentence(text: str) -> str:
    text = _clean(text)
    if text and text[-1] not in ".!?":
        text += "."
    return text


def is_optimised(rec: Any) -> bool:
    """True only when the catalogue text marks the record ``optimised = true`` and it is a validated default."""
    return getattr(rec, "status", "") == "validated-default" and getattr(rec, "optimised", False) is True


def parts_of(rec: Any) -> TipParts:
    """The tooltip parts of a catalogue record. Rationale-less records get no ``why`` part."""
    what = _clean(getattr(rec, "summary", None)) or _clean(getattr(rec, "help", None))
    config = getattr(rec, "config", None)
    if not what and config:
        what = _clean(config.get("comment")) or (
            "Sets \"%s\" in the [%s] section of the Fillet configuration file." % (
                _clean(getattr(rec, "label", None)) or config.get("key", ""), config.get("section", "")))
    why = _clean(getattr(rec, "why_default", None))
    effect = _clean(getattr(rec, "risk", None))
    extra = _clean(getattr(rec, "effects", None))
    if extra and extra not in effect:
        effect = (effect + " " + extra).strip()
    when = _clean(getattr(rec, "when_to_change", None))
    status_line = _STATUS_LINE.get(getattr(rec, "status", ""), "")
    note = _clean(getattr(rec, "user_status_note", None))
    if status_line and not why:
        why = note or status_line
    elif status_line and note and note not in why:
        why = "%s %s" % (_sentence(why), _sentence(note))
    flag = ""
    cli = getattr(rec, "cli", None)
    if cli:
        flag = " ".join(str(f) for f in (cli.get("flags") or []))
    return TipParts(title=_clean(getattr(rec, "label", None)) or getattr(rec, "id", ""), flag=flag, what=what, why=why,
                    effect=effect, when=when, optimised=is_optimised(rec))


def render(parts: TipParts) -> str:
    """HTML of *parts*: a bold title, then one paragraph per supplied part, wrapped to a maximum width."""
    out: List[str] = []
    head = "<b>%s</b>" % escape(parts.title)
    if parts.flag:
        head += " <code>%s</code>" % escape(parts.flag)
    out.append(head)
    if parts.what:
        out.append("<b>%s.</b> %s" % (HEADINGS[0], escape(_sentence(parts.what))))
    if parts.why:
        mark = OPTIMISED if parts.optimised else ""
        body = escape(_sentence(parts.why))
        out.append("<b>%s.</b> %s%s" % (HEADINGS[1], ("<i>%s</i> " % escape(mark)) if mark else "", body))
    elif parts.what and parts.standard:
        out.append("<b>%s.</b> %s" % (HEADINGS[1], STANDARD))
    if parts.effect:
        out.append("<b>%s.</b> %s" % (HEADINGS[2], escape(_sentence(parts.effect))))
    if parts.when:
        out.append("<b>%s.</b> %s" % (HEADINGS[3], escape(_sentence(parts.when))))
    return "<div style='max-width: %dpx'>%s</div>" % (MAX_WIDTH_PX, "<br><br>".join(out))


def tooltip_html(rec: Any) -> str:
    """The tooltip of a catalogue record (see the module docstring)."""
    return render(parts_of(rec))


def tooltip_from_parts(title: str, what: str, why: str = "", effect: str = "", when: str = "", *, flag: str = "",
                       optimised: bool = False) -> str:
    """The tooltip of a control that is not a catalogue option, in the same layout."""
    if not _clean(what):
        raise ValueError("a tooltip needs a 'What it does' part")
    return render(TipParts(title=_clean(title), flag=flag, what=_clean(what), why=_clean(why), effect=_clean(effect),
                           when=_clean(when), optimised=optimised, standard=False))


def with_note(html_text: str, heading: str, text: str) -> str:
    """*html_text* (a tooltip from :func:`render`) with one more paragraph ``<b>heading.</b> text`` at the end."""
    if not _clean(text):
        return html_text
    extra = "<br><br><b>%s.</b> %s" % (escape(heading), escape(_clean(text)))
    return html_text[:-len("</div>")] + extra + "</div>" if html_text.endswith("</div>") else html_text + extra


def plain_text(html_text: str) -> str:
    """The tooltip without markup (for tests and accessible descriptions)."""
    text = re.sub(r"<br\s*/?>", "\n", html_text)
    text = re.sub(r"<[^>]+>", "", text)
    from html import unescape
    return unescape(text).strip()


def has_what(html_text: str) -> bool:
    return ("%s." % HEADINGS[0]) in plain_text(html_text)


# ---------------------------------------------------------------------------- coverage

def coverage(records: Iterable[Any]) -> Dict[str, Any]:
    """Counts of records with all four parts, some parts and none, and the per-record gap list."""
    full = some = none = 0
    gaps: List[Tuple[str, Tuple[str, ...]]] = []
    for rec in records:
        p = parts_of(rec)
        have = p.present()
        if len(have) == 4:
            full += 1
        elif have:
            some += 1
        else:
            none += 1
        if p.missing():
            gaps.append((rec.id, p.missing()))
    return {"all_four": full, "some": some, "none": none, "gaps": gaps}


def gap_table(records: Sequence[Any]) -> str:
    """A markdown table (option, label, missing parts) of the records that lack rationale parts."""
    cov = coverage(records)
    by_id = {r.id: r for r in records}
    names = {"what": "what it does", "why": "why the default", "effect": "effect of changing", "when": "when to change"}
    lines = ["| option | label | status | missing parts |", "|---|---|---|---|"]
    for rid, missing in sorted(cov["gaps"]):
        rec = by_id[rid]
        lines.append("| %s | %s | %s | %s |" % (rid, _clean(getattr(rec, "label", "")) or "-", getattr(rec, "status", ""),
                                                  ", ".join(names[m] for m in missing)))
    return "\n".join(lines)
