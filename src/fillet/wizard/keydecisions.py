"""The ten key decisions of the launch wizard (no Qt): which options each card edits, where the others are set, and
the text and plans the Key decisions page shows.

A decision card shows the question, the recommended answer, the current value and either editors for its options or a
link to the page that sets them. The question, why-it-matters line and "what changes" text come from the catalogue
record tagged with the decision id; this module only says which options belong to which card.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

from . import optionrows as rows
from .catalogue import Catalogue, Record
from .state import WizardState


@dataclass(frozen=True)
class Decision:
    id: str
    editable: Tuple[str, ...] = ()           # option ids edited on the card
    link_page: Optional[str] = None          # page key to jump to for the options not edited here
    link_text: str = ""                      # what the link says
    recommended_note: str = ""               # recommended answer when no option carries it
    fixed_question: str = ""                 # used only when no record carries the question
    tier: str = "primary"                    # "primary" (always shown), "more" (collapsed group), "elsewhere" (checklist line)
    also_resets: Tuple[str, ...] = ()        # options that moved to Advanced but are still put back by "Reset all to recommended"


DECISIONS: Tuple[Decision, ...] = (
    Decision("K1", editable=("ref-mode",)),
    Decision("K2", editable=("min-kraken-unique-kmers", "min-kraken-reads"), tier="more",
             link_page="databases", link_text="Set the screening database on Databases",
             also_resets=("screener",)),
    Decision("K3", editable=("damage-mode",), also_resets=("config.damage.ancient_damage_threshold",)),
    Decision("K4", editable=("min-composite-authenticity", "composite-version", "min-direct-reads"), tier="more",
             also_resets=("min-composite-authenticity-v2", "min-composite-authenticity-v2-leaf",
                          "config.assignment.outside_best_hit_floor",
                          "config.assignment.outside_best_hit_floor_min_score_margin"),
             recommended_note="Keep every default (the false-positive-first v1 settings)"),
    Decision("K5", tier="elsewhere", link_page="plausibility", link_text="Set on Plausibility",
             recommended_note="Curated regional table when you have one; otherwise per-sample (the default)"),
    Decision("K6", tier="elsewhere", link_page="samples", link_text="Set on Samples",
             recommended_note="Include blank controls"),
    Decision("K7", tier="elsewhere", link_page="samples", link_text="Set on Samples",
             recommended_note="Fill in platform and UDG treatment for every library"),
    Decision("K8", editable=("shared-db",), also_resets=("max-seqs-per-taxon",),
             link_page="databases", link_text="Reuse an existing LAST database on Databases"),
    Decision("K9", editable=("mode",), tier="more"),     # W141: demoted (the profile "mixed" currently equals "auto")
    Decision("K10", tier="elsewhere", link_page="compute", link_text="Set on Compute",
             recommended_note="Automatic threads, one chunk at a time, one EM pass"),
)
BY_ID: Dict[str, Decision] = {d.id: d for d in DECISIONS}

CHECKLIST_TITLES: Dict[str, str] = {"K5": "Geography and age", "K6": "Negative controls (blanks)",
                                    "K7": "Library build (UDG)", "K10": "Computing resources"}
TIERS = ("primary", "more", "elsewhere")


def by_tier(tier: str) -> List[Decision]:
    return [d for d in DECISIONS if d.tier == tier]


PAGE_TITLES: Dict[str, str] = {"databases": "Databases", "plausibility": "Plausibility", "samples": "Samples", "compute": "Compute"}


def moved_records(cat: Catalogue, decision: Decision, workflow: str) -> List[Record]:
    """Records that used to be edited on the card and now live on Advanced (``also_resets``)."""
    out = []
    for rid in decision.also_resets:
        rec = cat.find(rid)
        if rec is not None and rec.applies_to(workflow):
            out.append(rec)
    return out


def related_summary(state: WizardState, decision: Decision) -> Tuple[int, int]:
    """``(settings, changed)`` of the options that moved from the card to Advanced."""
    recs = moved_records(state.catalogue, decision, state.workflow)
    return len(recs), sum(1 for r in recs if rows.is_changed(state, r))


def tagged_records(cat: Catalogue, decision_id: str) -> List[Record]:
    """Catalogue records carrying *decision_id*, in catalogue order."""
    return [r for r in cat.records if r.decision == decision_id and r.scope != "sample"] or \
           [r for r in cat.records if r.decision == decision_id]


def lead_record(cat: Catalogue, decision_id: str) -> Optional[Record]:
    """The record whose text frames the card: the first tagged record that has a question."""
    recs = tagged_records(cat, decision_id)
    for rec in recs:
        if rec.question:
            return rec
    return recs[0] if recs else None


def question_of(cat: Catalogue, decision_id: str) -> str:
    rec = lead_record(cat, decision_id)
    return (rec.question if rec is not None and rec.question else "") or "Decision %s" % decision_id


def editable_records(cat: Catalogue, decision: Decision, workflow: str) -> List[Record]:
    """Records the card edits that exist and apply to *workflow* (unknown ids are skipped)."""
    out = []
    for rid in decision.editable:
        rec = cat.find(rid)
        if rec is not None and rec.applies_to(workflow):
            out.append(rec)
    return out


def recommended_answer(state: WizardState, decision: Decision) -> str:
    """The recommended answer as text: the validated defaults of the card's tagged options, else the fixed note."""
    if decision.recommended_note:
        return decision.recommended_note
    cat = state.catalogue
    parts: List[str] = []
    defaults = state.defaults()
    for rec in tagged_records(cat, decision.id):
        if rec.scope == "sample" or rec.id not in defaults or rec.id not in decision.editable:
            continue
        text = rows.recommended_text(rec, defaults.get(rec.id))
        if text:
            parts.append(text)
    return " / ".join(parts)


def current_answer(state: WizardState, decision: Decision) -> str:
    """The current answer as text: ``recommended`` while nothing on the card was changed, else the changed values."""
    cat = state.catalogue
    parts: List[str] = []
    for rec in editable_records(cat, decision, state.workflow):
        if rows.is_changed(state, rec):
            parts.append("%s %s" % (rec.label or rec.id, rows.format_value(rec, rows.get_value(state, rec))))
    return "; ".join(parts) if parts else "recommended"


def decision_changed(state: WizardState, decision: Decision) -> bool:
    cat = state.catalogue
    return any(rows.is_changed(state, r) for r in editable_records(cat, decision, state.workflow))


def card_details(rec: Optional[Record]) -> List[Tuple[str, str]]:
    """(heading, text) pairs of the "What changes if I pick something else" block."""
    if rec is None:
        return []
    out: List[Tuple[str, str]] = []
    for heading, name in (("When to change it", "when_to_change"), ("Risk", "risk"), ("Measured effect", "effects")):
        text = (getattr(rec, name, None) or "").strip()
        if text:
            out.append((heading, text))
    for value, note in (rec.choice_notes or {}).items():
        out.append(("Choice: %s" % value, str(note)))
    return out


# ----------------------------------------------------------------------------------- keep recommended

@dataclass(frozen=True)
class PlanItem:
    option_id: str
    label: str
    current: str
    recommended: str


def recommended_plan(state: WizardState) -> List[PlanItem]:
    """The key options that currently differ from their recommended (default) value, for "Keep all recommended"."""
    cat = state.catalogue
    defaults = state.defaults()
    plan: List[PlanItem] = []
    seen = set()
    for decision in DECISIONS:
        for rec in editable_records(cat, decision, state.workflow) + moved_records(cat, decision, state.workflow):
            if rec.id in seen or not rows.is_changed(state, rec):
                continue
            seen.add(rec.id)
            plan.append(PlanItem(rec.id, rec.label or rec.id, rows.format_value(rec, rows.get_value(state, rec)),
                                 rows.recommended_text(rec, defaults.get(rec.id)) or "default"))
    return plan


def plan_text(plan: Sequence[PlanItem]) -> str:
    return "\n".join("%s: %s -> %s" % (p.label, p.current, p.recommended) for p in plan)


def apply_plan(state: WizardState, plan: Sequence[PlanItem]) -> int:
    """Reset the options in *plan* to their defaults. Returns how many were reset."""
    cat = state.catalogue
    done = 0
    for item in plan:
        rec = cat.find(item.option_id)
        if rec is not None:
            rows.reset_value(state, rec)
            done += 1
    return done


# ----------------------------------------------------------------------------------------- checklist

def checklist(state: WizardState, facts: Optional[Dict[str, int]] = None) -> List[Tuple[str, str, str, str]]:
    """The decisions set on other pages as ``(status, title, current, page)`` lines; status is ``ok`` or ``attention``."""
    out: List[Tuple[str, str, str, str]] = []
    cat = state.catalogue
    for decision in by_tier("elsewhere"):
        status = "ok"
        if facts is not None:
            if decision.id == "K6" and facts.get("controls", 0) == 0:
                status = "attention"
            if decision.id == "K7" and facts.get("no_udg", 0) > 0:
                status = "attention"
        current = link_summary(decision.id, state, facts)
        if current.startswith("Current: "):
            current = current[len("Current: "):]
        out.append((status, CHECKLIST_TITLES.get(decision.id) or question_of(cat, decision.id), current, decision.link_page or ""))
    return out


# ----------------------------------------------------------------------------------------- link text

def sheet_facts(columns: Sequence[str], sheet_rows: Sequence[Sequence[str]]) -> Dict[str, int]:
    """Counts the K6/K7 cards show: libraries, controls and libraries without a UDG treatment."""
    from . import sheetops
    from .emit import Sheet

    sheet = Sheet(columns=list(columns), rows=[list(r) for r in sheet_rows])
    loaded = sheetops.loaded_row_map(sheet)
    controls = 0
    no_udg = 0
    for r in loaded:
        if sheetops.cell(sheet, r, "is_control").strip().lower() in ("true", "yes", "1", "t", "y"):
            controls += 1
        if not sheetops.cell(sheet, r, "udg_treatment"):
            no_udg += 1
    return {"libraries": len(loaded), "controls": controls, "no_udg": no_udg}


def link_summary(decision_id: str, state: WizardState, facts: Optional[Dict[str, int]] = None) -> str:
    """Current-value line of a decision that is set on another page."""
    if decision_id == "K5":
        from .plausmodel import MODE_TITLES, mode_of
        return "Current: %s" % MODE_TITLES[mode_of(state)]
    if decision_id == "K6":
        if facts is None:
            return "Open Samples to see the control count"
        return "Current: %d of %d libraries %s marked as controls" % (facts["controls"], facts["libraries"], "is" if facts["controls"] == 1 else "are")
    if decision_id == "K7":
        if facts is None:
            return "Open Samples to see the UDG treatment of each library"
        return "Current: %d of %d libraries %s no UDG treatment" % (facts["no_udg"], facts["libraries"], "has" if facts["no_udg"] == 1 else "have")
    if decision_id == "K10":
        from .computemodel import threads_summary
        return "Current: " + threads_summary(state)
    return ""
