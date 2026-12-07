"""Option-row model of the launch wizard (no Qt): everything a setting row needs to know about one catalogue option.

A row shows one option: its label, level, status, an editor chosen by type, the effective default and where it comes
from, whether the value was changed, and whether the row can be edited at all. All of that is computed here from a
catalogue :class:`~fillet.wizard.catalogue.Record` and a :class:`~fillet.wizard.state.WizardState`, so the logic is
testable without a display. The widgets only draw the result and write edits back through :func:`set_value`, which
routes a flag to ``state.set_option`` and a configuration-file-only key to ``state.set_config`` (values equal to the
default are dropped by the state itself).

Also here: filtering and level selection for the Advanced page, section planning (catalogue groups in pipeline order),
changed-value counting, preset loading and diffing, and value coercion for text editors.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from functools import lru_cache
from html import escape
from importlib import resources
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from . import _toml
from .catalogue import Catalogue, Record, load_catalogue
from .defaults import Default
from .state import WizardState, values_equal

# Level combo of the Advanced page: each entry shows the options up to and including that level.
SHOWN_LEVELS: Tuple[str, ...] = ("common", "advanced", "expert")
LEVEL_TITLES: Dict[str, str] = {"common": "Common", "advanced": "Advanced", "expert": "Expert"}
LEVEL_TAGS: Dict[str, str] = {"key": "key", "common": "common", "advanced": "advanced", "expert": "expert"}

# Options whose label names the switch (a "do not" sentence), so the box shows the opposite of the stored value.
INVERTED_DISPLAY = frozenset(("no-captive-prone", "no-never-implausible"))
# Text-typed options that hold a file path.
PATH_LIKE_STR = frozenset((
    "captive-prone", "never-implausible", "maf", "fastq-r1", "fastq-r2", "acc2taxid", "bam", "query", "benchmark-output",
))
# Units shown after a numeric editor (only where the catalogue summary states the unit).
UNITS: Dict[str, str] = {
    "min-length": "bases",
    "min-kraken-unique-kmers": "k-mers",
    "min-kraken-reads": "reads",
    "min-direct-reads": "reads",
    "chunk-timeout": "seconds",
    "chunk-size": "reads",
    "max-viewer-reads": "reads",
    "em-iterations": "passes",
    "max-seqs-per-taxon": "sequences",
    "parallel-chunks": "chunks",
}
SOURCE_WORDS: Dict[str, str] = {
    "argparse": "built in", "cli_only": "built in", "code_fallback": "built in", "toml": "shipped configuration",
    "auto": "automatic", "runtime": "set when the job runs",
}
# Phrase used in the row when a command accepts the option but never reads it.
INERT_REASON = "This command accepts the setting but does not use it."
UNWIRED_FALLBACK = "This setting has no effect in this version."
NO_FLAG_REASON = "The command line has no flag that sets this value, so the default is the only choice."
NOT_WORKFLOW_REASON = "This setting does not apply to the chosen workflow."
EXPERIMENTAL_GROUP = "experimental"
MAX_DEFAULT_CHARS = 36
# Never listed in the Not-wired list: not an option of a run.
_NOT_LISTED = frozenset(("generate-template",))
# Options that shape the workflow itself; a bulk reset must not touch them.
NEVER_BULK_RESET = frozenset(("from-stage",))


# ------------------------------------------------------------------------------------------ kinds

def _tokens(rid: str) -> List[str]:
    return [t for t in re.split(r"[^A-Za-z0-9]+", rid) if t]


def path_like(rec: Record) -> bool:
    if rec.type in ("path", "path_list"):
        return True
    if rec.id in PATH_LIKE_STR:
        return True
    return rec.type == "str" and bool(_tokens(rec.id)) and _tokens(rec.id)[-1] == "dir"


def path_mode(rec: Record) -> str:
    """``dir``, ``prefix`` or ``file`` for a path-like option."""
    last = _tokens(rec.id)[-1] if _tokens(rec.id) else ""
    if last in ("dir", "outdir") or rec.id.endswith("outdir"):
        return "dir"
    if last == "prefix":
        return "prefix"
    return "file"


def path_must_exist(rec: Record) -> bool:
    """False for a path the run creates (output folder, log file, caches); True for one it reads."""
    rid = rec.id
    return not (rid in ("outdir", "log-file", "benchmark-output", "generate-template")
                or rid.endswith(("outdir", "cache-dir", "-output")))


def effective_choices(rec: Record) -> Optional[List[str]]:
    """Legal values of a choice option: the parser choices, else the values the catalogue describes."""
    if rec.choices:
        return [str(c) for c in rec.choices]
    if rec.choice_notes:
        return [str(c) for c in rec.choice_notes]
    return None


# Choices that a casual click must not select: option id -> {value: why it is guarded}. The Databases page offers them
# behind an explicit advanced tick; a row elsewhere lists them only when the loaded value already is one of them.
KRAKEN2_WARNING = (
    "Kraken2 does not report unique k-mer counts. Fillet's screening keeps a taxon only when it has enough unique "
    "k-mers (50 by default) and, optionally, a low k-mer duplication rate; these filters remove conserved-sequence "
    "false positives and are applied to KrakenUniq reports only. With Kraken2 only the read-count minimum is used, so "
    "more spurious taxa can enter the reference database. Use it only when KrakenUniq cannot be installed.")
GUARDED_CHOICES: Dict[str, Dict[str, str]] = {"screener": {"kraken2": KRAKEN2_WARNING}}


def guarded_choices(rec: Record) -> Dict[str, str]:
    """Choices of *rec* that need an explicit advanced opt-in (empty for most options)."""
    return dict(GUARDED_CHOICES.get(rec.id, {}))


# Choices that do nothing for taxa of known kingdom (CODE_ISSUES section 1): the per-kingdom caps override the preset, so
# these three behave exactly like the default. They stay legal for the command line and for loaded profiles, but the wizard
# does not offer them (a loaded profile that holds one still shows it).
INERT_CHOICES: Dict[str, Dict[str, str]] = {
    "ref-mode": {
        "organelles-only": "organelles-only",
        "organelles-markers": "organelles-markers",
        "full": "full",
    },
}
INERT_CHOICE_NOTE = ("The choices organelles-only, organelles-markers and full are not listed: per-kingdom reference caps "
                     "override the preset for every taxon of known kingdom, so they would change nothing. They remain "
                     "valid on the command line (they only affect taxa of undetermined kingdom).")


def inert_choices(rec: Record) -> Dict[str, str]:
    """Choices of *rec* that the wizard hides because they have no effect (empty for most options)."""
    return dict(INERT_CHOICES.get(rec.id, {}))


def selectable_choices(rec: Record, current: Any = None) -> List[str]:
    """The choices a combo offers: all of them except the guarded and inert ones, which appear only while they are the value."""
    hidden = set(guarded_choices(rec)) | set(inert_choices(rec))
    return [c for c in (effective_choices(rec) or []) if c not in hidden or str(current) == c]


def editor_kind(rec: Record) -> str:
    """One of ``bool choice int float text path_file path_dir path_prefix path_list str_list threads``."""
    if rec.type == "threads":
        return "threads"
    if rec.type == "bool":
        return "bool"
    if rec.type == "path_list":
        return "path_list"
    if rec.type == "str_list" or rec.type == "enum_multi":
        return "str_list"
    if rec.type == "choice" or (rec.type == "str" and effective_choices(rec)):
        return "choice" if effective_choices(rec) else "text"
    if path_like(rec):
        return "path_" + path_mode(rec)
    if rec.type == "int":
        return "int"
    if rec.type == "float":
        return "float"
    return "text"


def is_config_only(rec: Record) -> bool:
    return rec.cli is None and rec.config is not None


def unit_of(rec: Record) -> str:
    return UNITS.get(rec.id, "")


def range_hint(rec: Record) -> str:
    rng = rec.range or {}
    lo, hi = rng.get("min"), rng.get("max")
    if lo is not None and hi is not None:
        return "%s to %s" % (lo, hi)
    if lo is not None:
        return "at least %s" % lo
    if hi is not None:
        return "at most %s" % hi
    return ""


# ------------------------------------------------------------------------------------------ values

def get_value(state: WizardState, rec: Record) -> Any:
    """Current value: the stored one, else the effective default value."""
    if is_config_only(rec):
        return state.get_config(rec.config["section"], rec.config["key"])
    return state.get_option(rec.id)


def set_value(state: WizardState, rec: Record, value: Any) -> bool:
    """Write a value (None or a value equal to the default removes it). True when stored."""
    if is_config_only(rec):
        return state.set_config(rec.config["section"], rec.config["key"], value)
    return state.set_option(rec.id, value)


def is_changed(state: WizardState, rec: Record) -> bool:
    if is_config_only(rec):
        return rec.config["key"] in state.config_overrides.get(rec.config["section"], {})
    return rec.id in state.options


def reset_value(state: WizardState, rec: Record) -> None:
    if is_config_only(rec):
        state.set_config(rec.config["section"], rec.config["key"], None)
    else:
        state.reset_option(rec.id)


def default_of(state: WizardState, rec: Record, defaults: Optional[Mapping[str, Default]] = None) -> Optional[Default]:
    table = defaults if defaults is not None else state.defaults()
    return table.get(rec.id)


def to_display(rec: Record, value: Any) -> Any:
    """Value as the editor shows it (the two "do not" switches are shown inverted)."""
    if rec.id in INVERTED_DISPLAY and isinstance(value, bool):
        return not value
    return value


def from_display(rec: Record, value: Any) -> Any:
    return to_display(rec, value)        # inversion is its own inverse


def format_value(rec: Record, value: Any) -> str:
    """Plain text of a value for "default: X" lines and diffs."""
    value = to_display(rec, value)
    if value is None:
        return "none"
    if isinstance(value, bool):
        return "on" if value else "off"
    if isinstance(value, (list, tuple)):
        return ", ".join(str(v) for v in value) if value else "none"
    if isinstance(value, float):
        return repr(value)
    text = str(value)
    return text if text else "none"


@dataclass(frozen=True)
class DefaultInfo:
    text: str          # "default: 50 (built in)"
    tooltip: str       # source sentence and note
    automatic: bool


def default_info(rec: Record, default: Optional[Default]) -> DefaultInfo:
    """The dim "default: X (source)" text of a row and its tooltip."""
    if default is None:
        return DefaultInfo("default: not set", "", False)
    source = SOURCE_WORDS.get(default.source, default.source)
    note = (default.note or "").strip()
    if default.source in ("auto", "runtime"):
        tip = "Left empty, Fillet chooses." + ((" " + note) if note else "")
        return DefaultInfo("default: automatic", tip, True)
    body = format_value(rec, default.value)
    tip = "Default from: %s." % source + ((" " + note) if note else "")
    if len(body) > MAX_DEFAULT_CHARS:
        tip = "Default: %s. %s" % (body, tip)
        body = body[:MAX_DEFAULT_CHARS - 3].rstrip() + "..."
    return DefaultInfo("default: %s (%s)" % (body, source), tip, False)


def hint_text(rec: Record, default: Optional[Default], changed: bool = False, *, automatic_text: str = "automatic") -> str:
    """The short hint at the right of a setting row (no source: that is in the ``?`` card and the hint's tooltip).

    ``"default"`` while the value is the default (the editor already shows it), ``"default 50"`` once it was changed,
    ``"default: automatic"`` when Fillet chooses (*automatic_text* replaces the word for a file Fillet supplies) and
    ``"default: not set"`` without a default. A long default is cut at :data:`MAX_DEFAULT_CHARS`."""
    if default is None:
        return "default: not set"
    if default.source in ("auto", "runtime"):
        return "default: %s" % automatic_text
    if not changed:
        return "default"
    body = format_value(rec, default.value)
    if len(body) > MAX_DEFAULT_CHARS:
        body = body[:MAX_DEFAULT_CHARS - 3].rstrip() + "..."
    return "default %s" % body


# Catalogue statuses that are worth a mark next to a label ("validated-default" is the silent normal case).
STATUS_WORDS: Dict[str, str] = {
    "opt-in": "opt-in", "experimental": "experimental", "provisional": "provisional", "unwired": "not wired",
    "deprecated": "deprecated",
}


def status_suffix(rec: Record) -> str:
    """The word that follows a row's label when the option is not a validated default (``""`` for a validated default
    or an unknown status), for example ``"opt-in"``; the row draws it as "Label  ·  opt-in"."""
    return STATUS_WORDS.get(getattr(rec, "status", "") or "", "")


# ---------------------------------------------------------------------------------------- coercion

def parse_list_text(text: str) -> List[str]:
    """Split a list typed into one line: commas, semicolons or line breaks separate items."""
    items = [p.strip() for p in re.split(r"[,;\n]+", text or "")]
    return [p for p in items if p]


def validate_value(rec: Record, value: Any) -> Optional[str]:
    """Reason *value* is not allowed for the option, or None."""
    if value is None:
        return None
    kind = editor_kind(rec)
    rng = rec.range or {}
    if kind in ("int", "float") and not isinstance(value, bool):
        if isinstance(value, float) and (math.isnan(value) or math.isinf(value)):
            return "enter a finite number"
        lo, hi = rng.get("min"), rng.get("max")
        if lo is not None and value < lo:
            return "must be at least %s" % lo
        if hi is not None and value > hi:
            return "must be at most %s" % hi
    if kind == "choice":
        choices = effective_choices(rec) or []
        if str(value) not in choices:
            return "choose one of: %s" % ", ".join(choices)
    return None


def coerce_text(rec: Record, text: str) -> Tuple[Any, Optional[str]]:
    """Turn editor text into a value: ``(value, error)``. Empty text means "no value" (``(None, None)``)."""
    kind = editor_kind(rec)
    raw = (text or "").strip()
    if kind == "str_list" or kind == "path_list":
        items = parse_list_text(raw)
        return (items or None), None
    if not raw:
        return None, None
    if kind == "int":
        try:
            value: Any = int(raw)
        except ValueError:
            try:
                as_float = float(raw)
            except ValueError:
                return None, "enter a whole number"
            if not as_float.is_integer():
                return None, "enter a whole number"
            value = int(as_float)
        err = validate_value(rec, value)
        return (None, err) if err else (value, None)
    if kind == "float":
        try:
            value = float(raw)
        except ValueError:
            return None, "enter a number"
        err = validate_value(rec, value)
        return (None, err) if err else (value, None)
    if kind == "choice":
        err = validate_value(rec, raw)
        return (None, err) if err else (raw, None)
    return raw, None


# ------------------------------------------------------------------------------- conditions / blocking

def _truthy(value: Any) -> bool:
    if value is None or value is False:
        return False
    if isinstance(value, (list, tuple, str)):
        return len(value) > 0
    return True


def condition_met(state: WizardState, cond: Mapping[str, Any]) -> bool:
    """Evaluate one ``depends_on`` entry ``{id, when}``. ``set``/``true`` need a value, ``false``/``unset`` need none;
    ``== X`` and ``!= X`` compare text. An id or condition this model does not know counts as met."""
    cat = state.catalogue
    dep = cat.find(str(cond.get("id", "")))
    when = str(cond.get("when", "set")).strip()
    if dep is None:
        return True
    try:
        value = get_value(state, dep)
    except KeyError:
        return True
    if when in ("set", "true"):
        return _truthy(value)
    if when in ("false", "unset"):
        return not _truthy(value)
    if when.startswith("=="):
        return str(value) == when[2:].strip()
    if when.startswith("!="):
        return str(value) != when[2:].strip()
    return True


def unmet_dependency(state: WizardState, rec: Record) -> Optional[str]:
    """Sentence saying which other setting must be on first, or None when every dependency holds."""
    for cond in rec.depends_on:
        if condition_met(state, cond):
            continue
        dep = state.catalogue.find(str(cond.get("id", "")))
        name = (dep.label or dep.id) if dep is not None else str(cond.get("id"))
        when = str(cond.get("when", "set"))
        verb = "turned off" if when in ("false", "unset") else "turned on or filled in"
        return "Used only when \"%s\" is %s." % (name, verb)
    return None


def bool_blocked(rec: Record, workflow: str) -> bool:
    """True when a boolean has no command-line flag for its non-default value (the default is the only choice)."""
    if rec.type != "bool" or not rec.cli:
        return False
    default = rec.cli.get("bool_default")
    if default is None:
        return False
    other = not bool(default)
    wanted = rec.cli.get("positive_flag") if other else rec.cli.get("inverse")
    return not wanted


def blocked_reason(state: WizardState, rec: Record) -> Optional[str]:
    """Why the row cannot be edited (None when it can)."""
    if rec.status == "unwired":
        return rec.user_status_note or UNWIRED_FALLBACK
    if state.workflow in rec.inert_in:
        return INERT_REASON
    if not rec.applies_to(state.workflow):
        return NOT_WORKFLOW_REASON
    if rec.scope != "sample" and bool_blocked(rec, state.workflow):
        return NO_FLAG_REASON
    return unmet_dependency(state, rec)


@lru_cache(maxsize=8)
def _dependents(cat: Catalogue) -> Dict[str, Tuple[str, ...]]:
    out: Dict[str, List[str]] = {}
    for rec in cat.records:
        for cond in rec.depends_on:
            dep = cat.find(str(cond.get("id", "")))
            if dep is not None:
                out.setdefault(dep.id, []).append(rec.id)
    return {k: tuple(v) for k, v in out.items()}


def dependents_of(option_id: str, cat: Optional[Catalogue] = None) -> Tuple[str, ...]:
    """Ids of the options whose enabled state depends on *option_id*."""
    return _dependents(cat or load_catalogue()).get(option_id, ())


# ------------------------------------------------------------------------------------------ row info

@dataclass
class RowInfo:
    """Everything a setting row draws, computed from the state."""

    id: str
    label: str
    level: str
    status: str
    kind: str
    value: Any
    display_value: Any
    changed: bool
    default: DefaultInfo
    enabled: bool
    disabled_reason: str
    unit: str = ""
    range_text: str = ""
    choices: List[str] = field(default_factory=list)
    choice_notes: Dict[str, str] = field(default_factory=dict)
    summary: str = ""
    why: str = ""
    recommended: str = ""


def row_info(state: WizardState, rec: Record, defaults: Optional[Mapping[str, Default]] = None) -> RowInfo:
    default = default_of(state, rec, defaults)
    reason = blocked_reason(state, rec)
    value = get_value(state, rec)
    summary = (rec.summary or rec.help or "").strip()
    return RowInfo(
        id=rec.id,
        label=(rec.label or rec.id),
        level=rec.level,
        status=rec.status,
        kind=editor_kind(rec),
        value=value,
        display_value=to_display(rec, value),
        changed=is_changed(state, rec),
        default=default_info(rec, default),
        enabled=reason is None,
        disabled_reason=reason or "",
        unit=unit_of(rec),
        range_text=range_hint(rec),
        choices=effective_choices(rec) or [],
        choice_notes={str(k): str(v) for k, v in (rec.choice_notes or {}).items()},
        summary=summary,
        why=first_sentence(rec.why_default or ""),
        recommended=recommended_text(rec, default),
    )


def recommended_text(rec: Record, default: Optional[Default]) -> str:
    """Recommended value as text: the catalogue's recommendation, else the validated default."""
    if rec.recommended is not None:
        return format_value(rec, rec.recommended)
    if default is None or default.source in ("auto", "runtime") or default.value is None:
        return "automatic" if default is not None else ""
    return format_value(rec, default.value)


def first_sentence(text: str) -> str:
    """First sentence of *text* (the whole text when it has no sentence end followed by a capital)."""
    text = " ".join((text or "").split())
    match = re.search(r"(?<=[.!?])\s+(?=[A-Z])", text)
    return text[:match.start()] if match else text


def changed_reason(rec: Record, first: Any = None) -> str:
    """One-line reason shown beside a changed setting (README and Review).

    The record's summary, else the first sentence of its help, else why its default is what it is. For an option that is
    not a validated default and has no summary, the status line (for example "Do not use in production") is appended,
    so the permanent record keeps the warning."""
    first = first or first_sentence
    base = (rec.summary or first(rec.help or "") or rec.why_default or "").strip()
    note = rec.user_status_note
    if rec.status != "validated-default" and not rec.summary and note:
        if not base:
            return note
        if note.strip().lower() not in base.lower():
            return "%s %s" % (base if base.endswith((".", "!", "?")) else base + ".", note)
    return base or (note or "")


def rich_tooltip(rec: Record) -> str:
    """HTML tooltip of an option: what it does, why the default, the effect of changing it and when to change it."""
    from .tooltips import tooltip_html
    return tooltip_html(rec)


# ---------------------------------------------------------------------------- filter / level / sections

def parse_filter(text: str) -> List[str]:
    return [t for t in (text or "").lower().split() if t]


@lru_cache(maxsize=2048)
def _haystack(rid: str, cat_id: int) -> str:
    rec = load_catalogue().find(rid)
    if rec is None:
        return ""
    flags = " ".join((rec.cli or {}).get("flags", []) or [])
    cfg = ""
    if rec.config:
        cfg = "%s %s" % (rec.config.get("section", ""), rec.config.get("key", ""))
    return " ".join((rec.id, rec.label or "", rec.summary or "", flags, cfg, rec.group)).lower()


def matches_filter(rec: Record, tokens: Sequence[str]) -> bool:
    """True when every token occurs in the label, summary, flag, key or id of *rec*."""
    if not tokens:
        return True
    hay = _haystack(rec.id, id(load_catalogue()))
    return all(t in hay for t in tokens)


def level_allows(rec: Record, shown_level: str) -> bool:
    cat = load_catalogue()
    return cat.level_rank(rec.level) <= cat.level_rank(shown_level)


def group_hidden_below_expert(rec: Record) -> bool:
    return rec.group == EXPERIMENTAL_GROUP


def visible_in_advanced(state: WizardState, rec: Record, shown_level: str, tokens: Sequence[str],
                        changed_only: bool) -> bool:
    """Whether the Advanced page shows *rec*. A changed value is always shown (a hidden change is a trap)."""
    changed = is_changed(state, rec)
    if changed_only and not changed:
        return False
    if not matches_filter(rec, tokens):
        return False
    if changed:
        return True
    if not level_allows(rec, shown_level):
        return False
    if group_hidden_below_expert(rec) and shown_level != "expert":
        return False
    return True


@dataclass
class SectionPlan:
    group_id: str
    title: str
    stage: Optional[int]
    records: List[Record]


def advanced_records(workflow: str, cat: Optional[Catalogue] = None) -> List[Record]:
    """Records the Advanced page can show for *workflow* (run options assigned to it, not-wired ones excluded)."""
    cat = cat or load_catalogue()
    return [r for r in cat.records_for(workflow, "expert", scope="run", page="advanced") if r.status != "unwired"]


def unwired_records(workflow: str, cat: Optional[Catalogue] = None) -> List[Record]:
    cat = cat or load_catalogue()
    return [r for r in cat.records_for(workflow, "expert", scope="run")
            if r.status == "unwired" and r.id not in _NOT_LISTED]


def section_plan(workflow: str, cat: Optional[Catalogue] = None) -> List[SectionPlan]:
    """Advanced-page sections in catalogue group order (pipeline order); empty groups are left out."""
    cat = cat or load_catalogue()
    out = []
    for group, records in cat.by_group(advanced_records(workflow, cat)):
        out.append(SectionPlan(group["id"], group["title"], group.get("stage"), list(records)))
    return out


def resettable(rec: Record) -> bool:
    """True for a tuning setting that "Reset all" and a preset may put back. Input and environment values (file and
    folder paths, the sample and database pages' options) are never reset in bulk: losing them would break the run."""
    if rec.scope != "run" or rec.id in NEVER_BULK_RESET:
        return False
    if rec.page in ("samples", "databases"):
        return False
    return not path_like(rec)


def all_setting_records(workflow: str, cat: Optional[Catalogue] = None) -> List[Record]:
    """Every tuning option that applies to *workflow* and has an effect (the "M" of "N of M settings changed")."""
    cat = cat or load_catalogue()
    return [r for r in cat.records_for(workflow, "expert", scope="run")
            if r.status != "unwired" and r.id not in _NOT_LISTED and resettable(r)]


def count_changed(state: WizardState, records: Iterable[Record]) -> int:
    return sum(1 for r in records if is_changed(state, r))


def changed_line(state: WizardState) -> str:
    records = all_setting_records(state.workflow)
    return "%d of %d settings changed from default." % (count_changed(state, records), len(records))


def filter_summary(state: WizardState, records: Sequence[Record], shown_level: str, tokens: Sequence[str],
                   changed_only: bool) -> Tuple[int, int]:
    """(shown, hidden-by-level matches): how many records show and how many more match only at a higher level."""
    shown = 0
    hidden = 0
    for rec in records:
        if visible_in_advanced(state, rec, shown_level, tokens, changed_only):
            shown += 1
        elif visible_in_advanced(state, rec, "expert", tokens, changed_only):
            hidden += 1
    return shown, hidden


# --------------------------------------------------------------------------------------------- presets

@dataclass(frozen=True)
class Preset:
    id: str
    label: str
    level: str
    reset_all: bool
    options: Dict[str, Any]
    summary: str
    evidence: str


@lru_cache(maxsize=1)
def load_presets() -> Tuple[Preset, ...]:
    with resources.files("fillet.data").joinpath("wizard").joinpath("presets.toml").open("rb") as fh:
        data = _toml.load(fh)
    out = []
    for item in data.get("preset", []):
        out.append(Preset(
            id=str(item["id"]), label=str(item["label"]), level=str(item.get("level", "common")),
            reset_all=bool(item.get("reset_all", False)), options=dict(item.get("options", {})),
            summary=str(item.get("summary", "")), evidence=str(item.get("evidence", "")),
        ))
    return tuple(out)


def presets_for_level(shown_level: str) -> List[Preset]:
    cat = load_catalogue()
    return [p for p in load_presets() if cat.level_rank(p.level) <= cat.level_rank(shown_level)]


@dataclass(frozen=True)
class Change:
    option_id: str
    label: str
    old: str
    new: str


def _label(rec: Record) -> str:
    return rec.label or rec.id


def preset_changes(state: WizardState, preset: Preset) -> List[Change]:
    """What applying *preset* would change, as old and new text (nothing for values already equal)."""
    cat = state.catalogue
    defaults = state.defaults()
    changes: List[Change] = []
    wanted: Dict[str, Any] = {}
    for rid, value in preset.options.items():
        rec = cat.find(rid)
        if rec is not None:
            wanted[rec.id] = value
    if preset.reset_all:
        for rec in cat.records:
            if not resettable(rec) or rec.id in wanted or not is_changed(state, rec):
                continue
            default = defaults.get(rec.id)
            new = recommended_text(rec, default) if default is not None else "default"
            changes.append(Change(rec.id, _label(rec), format_value(rec, get_value(state, rec)), new + " (default)"))
    for rid, value in wanted.items():
        rec = cat.get(rid)
        old = get_value(state, rec)
        if values_equal(old, value) or (rec.type == "bool" and bool(old) == bool(value)):
            continue
        changes.append(Change(rec.id, _label(rec), format_value(rec, old), format_value(rec, value)))
    return changes


def apply_preset(state: WizardState, preset: Preset) -> List[Change]:
    """Apply *preset* (reset first when it says so). Returns the changes that were made."""
    changes = preset_changes(state, preset)
    if preset.reset_all:
        reset_settings(state)
    cat = state.catalogue
    for rid, value in preset.options.items():
        rec = cat.find(rid)
        if rec is not None:
            set_value(state, rec, value)
    return changes


def reset_all_changes(state: WizardState) -> List[Change]:
    """What "Reset all" would change: every changed tuning setting (see :func:`resettable`)."""
    cat = state.catalogue
    out = []
    for rec in cat.records:
        if not resettable(rec) or not is_changed(state, rec):
            continue
        out.append(Change(rec.id, _label(rec), format_value(rec, get_value(state, rec)), "default"))
    return out


def reset_settings(state: WizardState) -> int:
    """Put every changed tuning setting back to its default. Paths and the options of the Samples and Databases pages
    stay as they are. Returns how many settings were reset."""
    cat = state.catalogue
    done = 0
    for rec in cat.records:
        if resettable(rec) and is_changed(state, rec):
            reset_value(state, rec)
            done += 1
    return done


def changes_text(changes: Sequence[Change], limit: int = 25) -> str:
    """Multi-line text for a confirmation dialog."""
    lines = ["%s: %s -> %s" % (c.label, c.old, c.new) for c in changes[:limit]]
    if len(changes) > limit:
        lines.append("... and %d more" % (len(changes) - limit))
    return "\n".join(lines)
