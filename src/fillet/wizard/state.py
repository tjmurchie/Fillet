"""Wizard state: everything a page can edit, as plain data.

The state holds option values keyed by catalogue id and keeps only values that differ from the
effective default (see :mod:`fillet.wizard.defaults`), so "what the user changed" is always just
``changed_options()``. How the state maps to a profile file is decided in :mod:`fillet.wizard.profile`.
"""
from __future__ import annotations

import datetime as _dt
import os
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Union

from .catalogue import PREPARE_WORKFLOWS, RUN_WORKFLOWS, Catalogue, Record, load_catalogue
from .defaults import Default, code_only_default, code_read_keys, effective_defaults

SPEC_VERSION = "1.0"
WORKFLOWS = RUN_WORKFLOWS + PREPARE_WORKFLOWS
THREADS_ID = "threads"

ThreadIntent = Union[str, int]   # "auto" | "NN%" | positive int


@dataclass
class ImportMessage:
    """A note produced while loading a profile or importing a config file."""

    severity: str                    # error | warning | info
    code: str
    message: str
    key: Optional[str] = None
    suggestion: Optional[str] = None


# --------------------------------------------------------------------------- thread intent

def parse_threads(value: Any) -> ThreadIntent:
    """Normalise a thread setting to ``"auto"``, ``"NN%"`` (1-100) or a positive int.

    Raises ValueError for anything else (zero, negative, fractions, text).
    """
    if value is None:
        return "auto"
    if isinstance(value, bool):
        raise ValueError("threads must be 'auto', a percentage such as '60%', or a whole number")
    if isinstance(value, int):
        if value < 1:
            raise ValueError("threads must be at least 1")
        return value
    if isinstance(value, float):
        if value.is_integer() and value >= 1:
            return int(value)
        raise ValueError("threads must be a whole number")
    if isinstance(value, str):
        text = value.strip().lower()
        if text in ("", "auto"):
            return "auto"
        if text.endswith("%"):
            body = text[:-1].strip()
            if body.isdigit() and 1 <= int(body) <= 100:
                return "%d%%" % int(body)
            raise ValueError("a thread percentage must be between 1% and 100%")
        if text.isdigit() and int(text) >= 1:
            return int(text)
    raise ValueError("threads must be 'auto', a percentage such as '60%', or a whole number")


def resolve_threads(intent: ThreadIntent, cpu_count: int) -> Optional[int]:
    """Thread count for *cpu_count* CPUs; None for ``"auto"`` (the flag is then omitted)."""
    intent = parse_threads(intent)
    if intent == "auto":
        return None
    if isinstance(intent, str):
        return max(1, (cpu_count * int(intent[:-1])) // 100)
    return intent


def thread_warnings(intent: ThreadIntent, cpu_count: Optional[int] = None) -> List[str]:
    """Advisory messages (never errors) for a valid thread intent."""
    cpu_count = cpu_count or os.cpu_count() or 1
    count = resolve_threads(intent, cpu_count)
    if count is not None and count > int(cpu_count * 0.8):
        return ["%d threads is more than 80%% of this computer's %d CPUs" % (count, cpu_count)]
    return []


# ------------------------------------------------------------------------------ value tests

def values_equal(a: Any, b: Any) -> bool:
    """Equality for option values: 5 equals 5.0, but True does not equal 1."""
    if isinstance(a, bool) or isinstance(b, bool):
        return isinstance(a, bool) and isinstance(b, bool) and a == b
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(values_equal(x, y) for x, y in zip(a, b))
    return a == b


@dataclass
class WizardState:
    """Complete, serialisable wizard state (one instance, shared by all pages)."""

    workflow: str = "batch"
    name: str = ""
    description: str = ""
    created: Optional[_dt.datetime] = None
    modified: Optional[_dt.datetime] = None
    spec_version: str = SPEC_VERSION
    # Profile-table extras that are not catalogue options (e.g. inputs.metadata_sha256).
    inputs: Dict[str, Any] = field(default_factory=dict)
    databases: Dict[str, Any] = field(default_factory=dict)
    plausibility: Dict[str, Any] = field(default_factory=dict)
    outputs: Dict[str, Any] = field(default_factory=dict)
    compute: Dict[str, Any] = field(default_factory=dict)
    # The [site] table of a site-preparation profile (name, mode, lat, lon, ...; see fillet.wizard.sitegeo).
    site: Dict[str, Any] = field(default_factory=dict)
    # The [simulation] table: the record of a simulated community (the files written and one sub-table per taxon; see
    # fillet.wizard.simtable). Not a catalogue option; older Fillet versions keep it as an unknown table.
    simulation: Dict[str, Any] = field(default_factory=dict)
    # Option values keyed by catalogue id; only values that differ from the effective default
    # (plus pinned ids). Threads are stored as intent ("auto" is never stored).
    options: Dict[str, Any] = field(default_factory=dict)
    # TOML-only scoring keys: {"summary": {"key": value}, "damage.recovery": {...}}.
    config_overrides: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    launch: Dict[str, Any] = field(default_factory=dict)
    provenance: Dict[str, Any] = field(default_factory=dict)
    wizard_ui: Dict[str, Any] = field(default_factory=dict)
    raw_passthrough: Dict[str, Any] = field(default_factory=dict)
    loaded_emit: Dict[str, Any] = field(default_factory=dict)
    # Not persisted: file the state came from / was saved to, load notes, read-only flag,
    # and raw paths the wizard moved (renamed or misplaced keys) so a save does not duplicate them.
    profile_path: Optional[str] = None
    messages: List[ImportMessage] = field(default_factory=list)
    read_only: bool = False
    relocated: List[List[str]] = field(default_factory=list)
    # Not persisted: True while the Simulation step has the NCBI taxonomy loaded and checks the taxon names of the truth table (the
    # Validation panel says "not checked yet" otherwise).
    sim_taxa_checked: bool = field(default=False, repr=False, compare=False)

    # ---------------------------------------------------------------- catalogue / defaults

    @property
    def catalogue(self) -> Catalogue:
        return load_catalogue()

    @property
    def mode(self) -> str:
        return self.options.get("mode", "auto")

    def defaults(self) -> Dict[str, Default]:
        """Effective defaults for this workflow and the currently selected ``--mode``."""
        return effective_defaults(self.workflow, self.mode)

    def default_of(self, option_id: str) -> Default:
        return self.defaults()[option_id]

    def pinned(self) -> List[str]:
        return list(self.launch.get("pin", []))

    # ------------------------------------------------------------------------- options

    def _record(self, option_id: str) -> Record:
        rec = self.catalogue.find(option_id)
        if rec is None or rec.scope == "sample":
            raise KeyError("unknown option id %r" % (option_id,))
        return rec

    def set_option(self, option_id: str, value: Any) -> bool:
        """Set an option; values equal to the effective default (and None) remove it.

        Returns True when the value is stored, False when it was dropped. Pinned ids are kept even
        when equal to the default. Raises KeyError for an unknown id and ValueError for an invalid
        thread setting.
        """
        rec = self._record(option_id)
        rid = rec.id
        if value is None:
            self.options.pop(rid, None)
            return False
        if rid in (THREADS_ID, "prepare.threads"):
            value = parse_threads(value)
            if value == "auto":
                self.options.pop(rid, None)
                return False
            self.options[rid] = value
            return True
        if isinstance(value, tuple):
            value = list(value)
        default = self.defaults().get(rid)
        if default is not None and default.source != "auto" and values_equal(value, default.value) \
                and rid not in self.pinned():
            self.options.pop(rid, None)
            return False
        self.options[rid] = value
        return True

    def get_option(self, option_id: str) -> Any:
        """Current value: the stored value, else the effective default value."""
        rid = self._record(option_id).id
        if rid in self.options:
            return self.options[rid]
        default = self.defaults().get(rid)
        return default.value if default is not None else None

    def is_changed(self, option_id: str) -> bool:
        return self._record(option_id).id in self.options

    def reset_option(self, option_id: str) -> None:
        self.options.pop(self._record(option_id).id, None)

    def changed_options(self) -> Dict[str, Any]:
        """Options that differ from their default, in catalogue order."""
        order = {r.id: i for i, r in enumerate(self.catalogue.records)}
        return {k: self.options[k] for k in sorted(self.options, key=lambda k: (order.get(k, 10 ** 9), k))}

    def normalize(self) -> int:
        """Re-drop stored values that became equal to the default (e.g. after a mode change)."""
        dropped = 0
        for rid, value in list(self.options.items()):
            if not self.set_option(rid, value):
                dropped += 1
        return dropped

    # ----------------------------------------------------------------- TOML-only config

    def set_config(self, section: str, key: str, value: Any) -> bool:
        """Set a TOML-only scoring key (dropped when equal to its default).

        Keys that also have a command-line flag are routed to :meth:`set_option` instead, because
        the flag always wins over the file and the file value would be silently ignored.
        """
        rec = self.catalogue.by_config(section, key)
        if rec is None:
            if section and key in code_read_keys():
                # Real classifier setting that default_config.toml does not list: kept as written.
                if value is None:
                    self.config_overrides.get(section, {}).pop(key, None)
                    if section in self.config_overrides and not self.config_overrides[section]:
                        del self.config_overrides[section]
                    return False
                self.config_overrides.setdefault(section, {})[key] = value
                return True
            raise KeyError("unknown config key %s.%s" % (section, key))
        if rec.cli is not None:
            return self.set_option(rec.id, value)
        default = self.defaults().get(rec.id)
        bucket = self.config_overrides.get(section, {})
        if value is None or (default is not None and default.source != "auto" and values_equal(value, default.value)):
            bucket.pop(key, None)
            if not bucket:
                self.config_overrides.pop(section, None)
            return False
        self.config_overrides.setdefault(section, {})[key] = value
        return True

    def get_config(self, section: str, key: str) -> Any:
        rec = self.catalogue.by_config(section, key)
        if rec is None:
            if section and key in code_read_keys():
                return self.config_overrides.get(section, {}).get(key, code_only_default(key))
            raise KeyError("unknown config key %s.%s" % (section, key))
        if rec.cli is not None:
            return self.get_option(rec.id)
        if key in self.config_overrides.get(section, {}):
            return self.config_overrides[section][key]
        default = self.defaults().get(rec.id)
        return default.value if default is not None else None

    def changed_config(self) -> Dict[str, Dict[str, Any]]:
        return {s: dict(v) for s, v in sorted(self.config_overrides.items()) if v}

    def reset_all(self) -> None:
        """Drop every option and config override (the "validated defaults" preset)."""
        self.options.clear()
        self.config_overrides.clear()
