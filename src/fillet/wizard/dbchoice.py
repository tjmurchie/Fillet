"""Qt-free logic behind the Databases page's registry list: rows with snapshot badges, consistent proposals,
date-skew assessment, and turning a choice into option values plus a provenance block.

Everything works on :class:`fillet.dbregistry.Registry` objects (or a list of entries); the file system is only
touched to see whether a registered path still exists. The page formats the results; nothing here imports Qt.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

from fillet import dbregistry as R

from .provenance import DB_CHOICE_KEY

RegistryLike = Union[R.Registry, Sequence[R.Entry], None]

KIND_LABELS = {
    "nt_blast": "NT BLAST database", "taxonomy": "NCBI taxonomy", "kraken": "Kraken screening database",
    "last": "LAST database", "uniqueness_index": "Uniqueness index", "regional_table": "Regional taxa table",
    "fossil_table": "Fossil table", "custom_ref": "Custom reference", "palaeo": "Palaeo database",
}
# registry kind -> option id(s) the choice fills in
KIND_OPTIONS = {
    "nt_blast": ("blast-db-dir",), "taxonomy": ("nodes", "names"), "kraken": ("kraken-db",), "last": ("last-db-prefix",),
    "uniqueness_index": ("uniqueness-index",), "regional_table": ("regional-taxa",), "fossil_table": ("fossil-table",),
}
_SOURCE_TEXT = {"manifest": "manifest", "folder_name": "from folder name", "explicit": "entered by hand",
                "file_mtime": "from file date"}


def _entries(registry: RegistryLike) -> List[R.Entry]:
    if registry is None:
        return R.load().entries
    if isinstance(registry, R.Registry):
        return list(registry.entries)
    return list(registry)


def _by_id(registry: RegistryLike) -> Dict[str, R.Entry]:
    return {e.id: e for e in _entries(registry)}


# ----------------------------------------------------------------------------------------- rows

@dataclass
class Row:
    """One registered database as the Databases page lists it."""

    id: str
    kind: str
    kind_label: str
    path: str
    exists: bool
    badge: str                      # e.g. "snapshot 2026-07-20 (manifest)"
    dates: Dict[str, str] = field(default_factory=dict)
    how: str = ""
    size_bytes: Optional[int] = None
    notes: str = ""
    skew_note: str = ""


def _present(entry: R.Entry) -> bool:
    return os.path.exists(entry.path + ".prj" if entry.kind == "last" else entry.path)


def badge_for(entry: R.Entry) -> str:
    """The date badge text of one entry (manifest date first, folder name second, as in design section 6.4)."""
    def src(key: str) -> str:
        return _SOURCE_TEXT.get(entry.date_sources.get(key, ""), "")

    def with_src(text: str, key: str) -> str:
        s = src(key)
        return "%s (%s)" % (text, s) if s else text

    if entry.kind == "nt_blast":
        return with_src("snapshot %s" % entry.nt_date, "nt_snapshot_date") if entry.nt_date else "snapshot date unknown"
    if entry.kind == "taxonomy":
        if _present(entry):
            from . import dbstatus
            info = dbstatus.taxonomy_info(entry.path)
            if info.dump or info.folder:
                return info.display[len("taxonomy "):]
        return with_src("dated %s" % entry.tax_date, "taxonomy_date") if entry.tax_date else "date unknown"
    if entry.kind == "kraken":
        parts = []
        if entry.nt_date:
            parts.append("NT %s" % entry.nt_date)
        from . import dbstatus
        k_tax = dbstatus.registry_taxonomy_date(entry)
        if k_tax:
            parts.append("taxonomy %s" % k_tax)
        if parts:
            return with_src("built from " + ", ".join(parts), "nt_snapshot_date" if entry.nt_date else "taxonomy_date")
        return "build date unknown"
    if entry.dates:
        return ", ".join("%s %s" % (k.replace("_", " "), v) for k, v in sorted(entry.dates.items()))
    return ""


def _kraken_build_text(entry: R.Entry) -> str:
    """Build date and sequence count of a screening database, read cheaply from its small manifest ('' when unknown)."""
    if entry.kind != "kraken" or not entry.manifest_path:
        return ""
    from . import dbstatus
    try:
        info = dbstatus.kraken_summary_for_path(os.path.dirname(entry.manifest_path))
    except Exception:
        return ""
    bits = []
    if info.get("built"):
        bits.append("built %s" % info["built"])
    if info.get("sequences"):
        bits.append("%s sequences" % info["sequences"])
    return ("; " + ", ".join(bits)) if bits else ""


def registry_view(registry: RegistryLike = None, kind: Optional[str] = None) -> List[Row]:
    """Rows for the list on the Databases page: kind, path, still-there flag, snapshot badge, how it got registered."""
    rows = []
    for e in _entries(registry):
        if kind and e.kind != kind:
            continue
        rows.append(Row(id=e.id, kind=e.kind, kind_label=KIND_LABELS.get(e.kind, e.kind), path=e.path, exists=_present(e),
                        badge=badge_for(e) + _kraken_build_text(e), dates=dict(e.dates), how=e.registered_how, size_bytes=e.size_bytes,
                        notes=e.notes, skew_note=e.links.get("skew_note", "")))
    order = {k: i for i, k in enumerate(("nt_blast", "taxonomy", "kraken", "last"))}
    rows.sort(key=lambda r: (order.get(r.kind, 99), r.kind, r.id))
    return rows


# ------------------------------------------------------------------------------------ proposals

def propose(registry: RegistryLike = None) -> List[R.Combination]:
    """Consistent Kraken + NT + taxonomy sets (sets without date skew first), see :func:`fillet.dbregistry.propose_combinations`."""
    return R.propose_combinations(_entries(registry))


def skew_assessment(registry: RegistryLike, nt: Optional[str] = None, taxonomy: Optional[str] = None,
                    kraken: Optional[str] = None) -> R.Skew:
    """Date-skew assessment for the chosen registry ids (any may be None)."""
    ents = _by_id(registry)
    return R.assess_skew(ents.get(nt or ""), ents.get(taxonomy or ""), ents.get(kraken or ""))


# ----------------------------------------------------------------------------------- selection

@dataclass
class Selection:
    """What choosing registry entries sets: option values for the state and the provenance block to store."""

    fields: Dict[str, str] = field(default_factory=dict)      # option id -> value
    provenance: Dict[str, str] = field(default_factory=dict)  # stored as state.provenance["db_choice"]
    skew: R.Skew = field(default_factory=R.Skew)
    problems: List[str] = field(default_factory=list)         # unknown id, wrong kind, path no longer there


_ARG_KINDS = (("nt", "nt_blast"), ("taxonomy", "taxonomy"), ("kraken", "kraken"), ("last", "last"),
              ("uniqueness_index", "uniqueness_index"), ("regional_table", "regional_table"), ("fossil_table", "fossil_table"))


def select(registry: RegistryLike = None, *, nt: Optional[str] = None, taxonomy: Optional[str] = None,
           kraken: Optional[str] = None, last: Optional[str] = None, uniqueness_index: Optional[str] = None,
           regional_table: Optional[str] = None, fossil_table: Optional[str] = None) -> Selection:
    """Fields to set for the chosen registry ids, plus the provenance block (ids and snapshot dates) to record.

    Unknown ids, ids of the wrong kind and paths that no longer exist are reported in ``problems`` (the entry is
    still used for the other fields so the page can show everything at once).
    """
    ents = _by_id(registry)
    chosen = {"nt": nt, "taxonomy": taxonomy, "kraken": kraken, "last": last, "uniqueness_index": uniqueness_index,
              "regional_table": regional_table, "fossil_table": fossil_table}
    sel = Selection()
    got: Dict[str, R.Entry] = {}
    for arg, kind in _ARG_KINDS:
        eid = chosen[arg]
        if not eid:
            continue
        e = ents.get(eid)
        if e is None:
            sel.problems.append("%s is not in the database registry" % eid)
            continue
        if e.kind != kind:
            sel.problems.append("%s is a %s, not a %s" % (eid, KIND_LABELS.get(e.kind, e.kind), KIND_LABELS.get(kind, kind)))
            continue
        if not _present(e):
            sel.problems.append("%s: %s no longer exists" % (eid, e.path))
        got[arg] = e
        if kind == "taxonomy":
            sel.fields["nodes"] = os.path.join(e.path, "nodes.dmp")
            sel.fields["names"] = os.path.join(e.path, "names.dmp")
        else:
            sel.fields[KIND_OPTIONS[kind][0]] = e.path
    prov = sel.provenance
    if "nt" in got:
        prov["nt_id"] = got["nt"].id
        if got["nt"].nt_date:
            prov["nt_snapshot_date"] = got["nt"].nt_date
    if "taxonomy" in got:
        prov["taxonomy_id"] = got["taxonomy"].id
        from . import dbstatus
        tax_date = dbstatus.registry_taxonomy_date(got["taxonomy"])
        if tax_date:
            prov["taxonomy_date"] = tax_date
        if _present(got["taxonomy"]):
            kraken_entry = got.get("kraken")
            prov["taxonomy_display"] = dbstatus.taxonomy_display(
                got["taxonomy"].path, kraken_entry.path if kraken_entry is not None and _present(kraken_entry) else "")
    if "kraken" in got:
        k = got["kraken"]
        prov["kraken_id"] = k.id
        if k.nt_date:
            prov["kraken_nt_snapshot_date"] = k.nt_date
        from . import dbstatus
        k_tax = dbstatus.registry_taxonomy_date(k)
        if k_tax:
            prov["kraken_taxonomy_date"] = k_tax
        if k.build_id:
            prov["kraken_build_id"] = k.build_id
    for arg in ("last", "uniqueness_index", "regional_table", "fossil_table"):
        if arg in got:
            prov["%s_id" % arg] = got[arg].id
    sel.skew = R.assess_skew(got.get("nt"), got.get("taxonomy"), got.get("kraken"))
    if sel.skew.level != "none":
        prov["skew_level"] = sel.skew.level
        prov["skew"] = "; ".join(sel.skew.messages)
    return sel


def apply_selection(state: Any, selection: Selection) -> List[str]:
    """Write *selection* into a :class:`~fillet.wizard.state.WizardState`: option values (only those that apply
    to its workflow) and ``state.provenance["db_choice"]``. Returns the option ids that were left out."""
    skipped: List[str] = []
    for rid, value in selection.fields.items():
        rec = state.catalogue.find(rid)
        if rec is None or not rec.applies_to(state.workflow):
            skipped.append(rid)
            continue
        state.set_option(rid, value)
    if selection.provenance:
        state.provenance[DB_CHOICE_KEY] = dict(selection.provenance)
    else:
        state.provenance.pop(DB_CHOICE_KEY, None)
    return skipped


def split_found(found: Sequence[R.Entry], registry: R.Registry) -> Tuple[List[R.Entry], List[R.Entry]]:
    """Split scan results into ``(new, already_registered)`` by kind and path. Only looks at *registry*; writes nothing."""
    new: List[R.Entry] = []
    known: List[R.Entry] = []
    for e in found:
        (known if registry.find_path(e.path, e.kind) is not None else new).append(e)
    return new, known


# ------------------------------------------------------------------------------------- display text

_SKEW_MARKS = {"none": "", "info": " (date skew noted)", "warning": " (check the dates)"}


def combination_label(combo: R.Combination) -> str:
    """One-line text for a proposed set, with a short mark when its dates are skewed."""
    return (combo.label or "empty set") + _SKEW_MARKS.get(combo.skew.level, "")


def skew_text(skew: Optional[R.Skew]) -> Tuple[str, str]:
    """``(level, text)`` for the skew line under a proposed or chosen set. Never an error level:
    ``none`` (dates agree or nothing to compare), ``info`` (recorded or merely unknown) or ``warning`` (unrecorded skew)."""
    if skew is None or skew.level == "none":
        return "none", "The dates of this set agree."
    text = "; ".join(skew.messages) if skew.messages else "the dates differ"
    if skew.level == "warning":
        return "warning", "Check the dates: " + text
    return "info", "Note: " + text


def describe_choice(block: Optional[Dict[str, Any]]) -> str:
    """Text for the provenance block recorded by :func:`apply_selection` ('' when nothing was chosen from the registry)."""
    if not block:
        return ""
    parts = []
    if block.get("nt_id"):
        parts.append("NT %s%s" % (block["nt_id"], " (snapshot %s)" % block["nt_snapshot_date"] if block.get("nt_snapshot_date") else ""))
    if block.get("taxonomy_id"):
        parts.append("taxonomy %s%s" % (block["taxonomy_id"], " (%s)" % block["taxonomy_date"] if block.get("taxonomy_date") else ""))
    if block.get("kraken_id"):
        parts.append("screening database %s" % block["kraken_id"])
    if not parts:
        return ""
    text = "Chosen from the registry: " + ", ".join(parts)
    if block.get("skew_level") and block["skew_level"] != "none":
        text += " [%s]" % ("date skew recorded" if block["skew_level"] == "info" else "dates need a check")
    return text


def clear_choice(state: Any) -> None:
    """Forget the recorded registry choice (for example when the user types a path by hand)."""
    state.provenance.pop(DB_CHOICE_KEY, None)
