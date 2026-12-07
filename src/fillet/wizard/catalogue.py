"""Wizard option catalogue: the machine-generated structure merged with the hand-written text.

``catalogue_generated.json`` (built from the live parser and ``default_config.toml``) says what
options exist; ``catalogue_text.toml`` says how they are classified and described. This module
merges them into :class:`Record` objects, indexes them, and refuses to load an inconsistent pair.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from . import _toml

RUN_WORKFLOWS: Tuple[str, ...] = ("batch", "metagenome", "classify")
PREPARE_WORKFLOW = "prepare-databases"
SITE_WORKFLOW = "prepare-site"
# Workflows that write a script of ordered preparation steps instead of a run.
PREPARE_WORKFLOWS: Tuple[str, ...] = (PREPARE_WORKFLOW, SITE_WORKFLOW)

# Text-file keys that are copied onto the Record unchanged.
_TEXT_FIELDS = (
    "level", "group", "page", "stage", "status", "status_note", "label", "summary", "why_default",
    "when_to_change", "risk", "effects", "depends_on", "conflicts", "rules", "manual", "requires_tool",
    "aliases", "default_note", "recommended", "range", "choices", "type", "code_fallback_default", "inert_in",
    "question", "choice_notes", "decision", "source", "draft", "optimised",
)
_NUMERIC_TYPES = ("bool", "int", "float")
# Last word of an id that marks a filesystem path (type inference only; the text file may override).
_PATHISH = frozenset((
    "dir", "file", "path", "fasta", "fastq", "table", "tsv", "csv", "db", "bam", "index", "prefix", "base",
    "map", "manifest", "nodes", "names", "sheet", "metadata", "config", "query", "taxa",
    "outdir",
))


def _last_token(rid: str) -> str:
    return rid.replace(".", "-").rsplit("-", 1)[-1]


class CatalogueError(Exception):
    """The generated and text halves of the catalogue disagree, or an index would be ambiguous."""


@dataclass
class Record:
    """One user-visible option: a CLI flag, a TOML-only key, a sheet column or a prepare option."""

    id: str
    scope: str                                  # run | sample | prepare | site
    commands: List[str]
    cli: Optional[Dict[str, Any]]
    config: Optional[Dict[str, Any]]
    help: str
    type: str
    sheet: Optional[Dict[str, Any]] = None
    choices: Optional[List[Any]] = None
    range: Optional[Dict[str, Any]] = None
    group: str = ""
    page: str = ""
    stage: Optional[int] = None
    level: str = "advanced"
    status: str = "validated-default"
    status_note: Optional[str] = None
    label: Optional[str] = None
    summary: Optional[str] = None
    why_default: Optional[str] = None
    when_to_change: Optional[str] = None
    risk: Optional[str] = None
    effects: Optional[str] = None
    depends_on: List[Dict[str, Any]] = field(default_factory=list)
    conflicts: List[Dict[str, Any]] = field(default_factory=list)
    rules: List[str] = field(default_factory=list)
    manual: Optional[Dict[str, Any]] = None
    requires_tool: Optional[str] = None
    aliases: List[str] = field(default_factory=list)
    # Commands that accept this option but never read it (the option is wired in the others).
    inert_in: List[str] = field(default_factory=list)
    default_note: Optional[str] = None
    recommended: Optional[Any] = None
    # Key-decision text: the framing question, a note per choice value, the decision id (K1..K10),
    # a source pointer and a review marker. ``source`` and ``draft`` are for maintainers, never shown.
    question: Optional[str] = None
    choice_notes: Dict[str, str] = field(default_factory=dict)
    decision: Optional[str] = None
    source: Optional[str] = None
    draft: Optional[str] = None
    # True only for records whose shipped value was set from a validation or measurement (explicit, never inferred).
    optimised: bool = False
    has_code_fallback: bool = False
    code_fallback_default: Any = None

    @property
    def emit(self) -> Optional[str]:
        """``cli`` when the option has a flag, ``config`` when TOML-only, else None."""
        if self.cli is not None:
            return "cli"
        if self.config is not None:
            return "config"
        return None

    @property
    def user_status_note(self) -> Optional[str]:
        """The status note, or None while it is still an unfinished placeholder (starts with ``TODO``)."""
        note = (self.status_note or "").strip()
        if not note or note.upper().startswith("TODO"):
            return None
        return note

    @property
    def is_quick_lca(self) -> bool:
        return bool(self.cli and self.cli.get("quick_lca"))

    @property
    def is_bool(self) -> bool:
        return self.type == "bool"

    def dest_for(self, workflow: str) -> Optional[str]:
        """argparse dest of this option in *workflow* (None for TOML-only/sheet records)."""
        if not self.cli:
            return None
        per = self.cli.get("per_command", {}).get(workflow)
        return per["dest"] if per else self.cli.get("dest")

    def argparse_default_for(self, workflow: str) -> Any:
        if not self.cli:
            return None
        per = self.cli.get("per_command", {}).get(workflow)
        return per["argparse_default"] if per else self.cli.get("argparse_default")

    def applies_to(self, workflow: str) -> bool:
        if workflow == PREPARE_WORKFLOW:
            return self.scope == "prepare"
        if workflow == SITE_WORKFLOW:
            return self.scope == "site"
        return workflow in self.commands


def _infer_type(raw: Mapping[str, Any]) -> str:
    cli, config = raw.get("cli"), raw.get("config")
    if cli:
        if cli["action"] in ("store_true", "store_false", "boolean_optional"):
            return "bool"
        if raw["id"] in ("threads", "prepare.threads"):
            return "threads"
        if cli.get("choices"):
            return "choice"
        if cli["action"] == "append":
            return "str_list"
        multi = cli.get("nargs") in ("+", "*")
        if cli.get("type") == "int":
            return "int"
        if cli.get("type") == "float":
            return "float"
        if multi:
            return "path_list" if _last_token(raw["id"]) in _PATHISH or raw["id"] == "input" else "str_list"
        if _last_token(raw["id"]) in _PATHISH:
            return "path"
        return "str"
    if config:
        value = config.get("toml_default")
        if isinstance(value, bool):
            return "bool"
        if isinstance(value, int):
            return "int"
        if isinstance(value, float):
            return "float"
        if isinstance(value, list):
            return "str_list"
        raw_text = config.get("toml_default_raw")
        if value is None and isinstance(raw_text, str):
            stripped = raw_text.strip()
            if stripped in ("true", "false"):
                return "bool"
            try:
                int(stripped)
                return "int"
            except ValueError:
                pass
            try:
                float(stripped)
                return "float"
            except ValueError:
                pass
        if config.get("choices"):
            return "choice"
        return "str"
    sheet = raw.get("sheet") or {}
    return "choice" if sheet.get("choices") else "str"


def _merge_record(raw: Mapping[str, Any], text: Mapping[str, Any]) -> Record:
    rid = raw["id"]
    inferred = _infer_type(raw)
    rtype = inferred
    if "type" in text:
        declared = text["type"]
        if declared != inferred and inferred in _NUMERIC_TYPES and declared in _NUMERIC_TYPES:
            raise CatalogueError("%s: text says type=%s but the generated catalogue says %s" % (rid, declared, inferred))
        rtype = declared
    choices = text.get("choices")
    generated_choices = (raw.get("cli") or {}).get("choices") or (raw.get("sheet") or {}).get("choices")
    if choices is not None and generated_choices is not None and list(choices) != list(generated_choices):
        raise CatalogueError("%s: text choices %r differ from generated %r" % (rid, choices, generated_choices))
    if choices is None:
        choices = generated_choices
    kwargs: Dict[str, Any] = {}
    for name in _TEXT_FIELDS:
        if name in text and name not in ("type", "choices", "code_fallback_default"):
            kwargs[name] = text[name]
    return Record(
        id=rid,
        scope=raw["scope"],
        commands=list(raw["commands"]),
        cli=raw.get("cli"),
        config=raw.get("config"),
        help=raw.get("help", ""),
        type=rtype,
        sheet=raw.get("sheet"),
        choices=list(choices) if choices is not None else None,
        has_code_fallback="code_fallback_default" in text,
        code_fallback_default=text.get("code_fallback_default"),
        **kwargs,
    )


class Catalogue:
    """Merged, indexed option catalogue."""

    def __init__(self, meta: Mapping[str, Any], records: Sequence[Record]) -> None:
        self.meta: Dict[str, Any] = dict(meta)
        self.levels: List[str] = list(meta["levels"])
        self.pages: List[str] = list(meta["pages"])
        self.groups: List[Dict[str, Any]] = [dict(g) for g in meta["groups"]]
        self._group_index = {g["id"]: i for i, g in enumerate(self.groups)}
        self._by_id: Dict[str, Record] = {}
        self._by_flag: Dict[Tuple[str, str], Record] = {}
        self._by_dest: Dict[Tuple[str, str], Record] = {}
        self._by_config: Dict[Tuple[str, str], Record] = {}
        self._by_alias: Dict[str, Record] = {}
        for rec in records:
            self._index(rec)
        self.records: List[Record] = sorted(self._by_id.values(), key=self._sort_key)

    # ---------------------------------------------------------------- indexing

    def _sort_key(self, rec: Record) -> Tuple[int, int, str]:
        page = self.pages.index(rec.page) if rec.page in self.pages else len(self.pages)
        return (page, self._group_index.get(rec.group, len(self.groups)), rec.id)

    @staticmethod
    def _claim(table: Dict, key: Any, rec: Record, what: str) -> None:
        other = table.get(key)
        if other is not None and other is not rec:
            raise CatalogueError("%s %r is claimed by both %r and %r" % (what, key, other.id, rec.id))
        table[key] = rec

    def _index(self, rec: Record) -> None:
        if rec.id in self._by_id:
            raise CatalogueError("duplicate record id %r" % rec.id)
        self._by_id[rec.id] = rec
        if rec.cli:
            for command in rec.commands:
                per = rec.cli["per_command"][command]
                for flag in per["flags"]:
                    self._claim(self._by_flag, (command, flag), rec, "flag %s of %s" % (flag, command))
                self._claim(self._by_dest, (command, per["dest"]), rec, "dest %s of %s" % (per["dest"], command))
        if rec.config:
            self._claim(self._by_config, (rec.config["section"], rec.config["key"]), rec, "config key")
        for alias in rec.aliases:
            self._claim(self._by_alias, alias, rec, "alias")

    # ----------------------------------------------------------------- lookups

    def __len__(self) -> int:
        return len(self.records)

    def __contains__(self, rid: str) -> bool:
        return rid in self._by_id

    def get(self, rid: str) -> Record:
        try:
            return self._by_id[rid]
        except KeyError:
            raise KeyError("no catalogue record with id %r" % rid) from None

    def find(self, rid: str) -> Optional[Record]:
        """Record by id, or by a renamed-from alias; None when unknown."""
        return self._by_id.get(rid) or self._by_alias.get(rid)

    def by_flag(self, flag: str, workflow: Optional[str] = None) -> Optional[Record]:
        """Record owning a CLI flag (long, short or alias spelling)."""
        for command in ((workflow,) if workflow else RUN_WORKFLOWS + tuple(self.meta["prepare_commands"])):
            rec = self._by_flag.get((command, flag))
            if rec:
                return rec
        return None

    def by_dest(self, dest: str, workflow: str) -> Optional[Record]:
        return self._by_dest.get((workflow, dest))

    def by_config(self, section: str, key: str) -> Optional[Record]:
        return self._by_config.get((section, key))

    def by_alias(self, alias: str) -> Optional[Record]:
        return self._by_alias.get(alias)

    def config_sections(self) -> List[str]:
        return sorted({s for s, _k in self._by_config})

    def config_keys(self, section: Optional[str] = None) -> List[Tuple[str, str]]:
        return sorted(sk for sk in self._by_config if section is None or sk[0] == section)

    # ---------------------------------------------------------------- selection

    def level_rank(self, level: str) -> int:
        return self.levels.index(level)

    def group_title(self, group_id: str) -> str:
        return self.groups[self._group_index[group_id]]["title"]

    def records_for(
        self,
        workflow: str,
        level: str = "expert",
        *,
        scope: Optional[str] = None,
        page: Optional[str] = None,
    ) -> List[Record]:
        """Records that apply to *workflow* at or below *level*, in page/group/id order.

        ``level`` is the most advanced level to include (``common`` yields key + common).
        """
        limit = self.level_rank(level)
        out = []
        for rec in self.records:
            if not rec.applies_to(workflow):
                continue
            if self.level_rank(rec.level) > limit:
                continue
            if scope is not None and rec.scope != scope:
                continue
            if page is not None and rec.page != page:
                continue
            out.append(rec)
        return out

    def by_group(self, records: Iterable[Record]) -> List[Tuple[Dict[str, Any], List[Record]]]:
        """Group *records* in catalogue group order: [(group dict, [records])]."""
        buckets: Dict[str, List[Record]] = {}
        for rec in records:
            buckets.setdefault(rec.group, []).append(rec)
        return [(g, buckets[g["id"]]) for g in self.groups if g["id"] in buckets]


def _read_json(name: str) -> Dict[str, Any]:
    with resources.files("fillet.data").joinpath("wizard").joinpath(name).open("rb") as fh:
        return json.loads(fh.read().decode("utf-8"))


def _read_text_toml() -> Dict[str, Any]:
    with resources.files("fillet.data").joinpath("wizard").joinpath("catalogue_text.toml").open("rb") as fh:
        return _toml.load(fh)


def build_catalogue(generated: Mapping[str, Any], text: Mapping[str, Any]) -> Catalogue:
    """Merge already-parsed generated and text data; raise CatalogueError on any disagreement."""
    meta = generated["meta"]
    text_options = text.get("option", {})
    raw_by_id = {r["id"]: r for r in generated["records"]}
    stray = sorted(set(text_options) - set(raw_by_id))
    if stray:
        raise CatalogueError("text entries without a generated record: %s" % ", ".join(stray))
    missing = sorted(set(raw_by_id) - set(text_options))
    if missing:
        raise CatalogueError("generated records without a text entry: %s" % ", ".join(missing))
    records = []
    for rid, raw in raw_by_id.items():
        entry = text_options[rid]
        for required, legal in (("level", meta["levels"]), ("status", meta["statuses"]), ("page", meta["pages"])):
            if entry.get(required) not in legal:
                raise CatalogueError("%s: %s %r is not one of %s" % (rid, required, entry.get(required), legal))
        if entry.get("group") not in {g["id"] for g in meta["groups"]}:
            raise CatalogueError("%s: unknown group %r" % (rid, entry.get("group")))
        records.append(_merge_record(raw, entry))
    return Catalogue(meta, records)


@lru_cache(maxsize=1)
def load_catalogue() -> Catalogue:
    """Load and cache the packaged catalogue (generated JSON + hand-written TOML)."""
    return build_catalogue(_read_json("catalogue_generated.json"), _read_text_toml())
