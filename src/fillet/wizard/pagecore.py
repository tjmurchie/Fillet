"""Page logic of the launch wizard that needs no Qt: run-name check, workflow choice, values that stop applying,
database provenance facts and "already present" detection for the prepare-databases page.

The functions that touch the file system (``database_facts``, ``prepare_presence``, ``path_status``) are meant to be
called from a worker thread; the GUI only formats their results.
"""
from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .catalogue import PREPARE_WORKFLOW, RUN_WORKFLOWS, SITE_WORKFLOW
from .state import WizardState

# ------------------------------------------------------------------------------------------ run name

_SLUG = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
MAX_NAME = 60


def slug_problem(name: str) -> Optional[str]:
    """Why *name* cannot be the run name (it becomes the session and file prefix), or None when it is fine."""
    text = name or ""
    if not text.strip():
        return "give the run a name"
    if text != text.strip():
        return "the name must not start or end with a space"
    if len(text) > MAX_NAME:
        return "the name is longer than %d characters" % MAX_NAME
    if not _SLUG.match(text):
        bad = sorted({c for c in text if not re.match(r"[A-Za-z0-9_.-]", c)})
        if bad:
            shown = ", ".join("'%s'" % ("space" if c == " " else c) for c in bad[:5])
            return "use letters, digits, '_', '-' and '.' only (not %s)" % shown
        return "the name must start with a letter or a digit"
    return None


# ------------------------------------------------------------------------------------------ workflow

MODE_CHOICES = ("batch", "single", "reclassify", "prepare", "site")
RECLASSIFY_KINDS = ("tabular", "metagenome")


def mode_of(state: WizardState) -> Tuple[str, str]:
    """(mode, reclassify kind) shown by the Mode page for *state*; the kind is '' unless the mode is ``reclassify``."""
    wf = state.workflow
    if wf == PREPARE_WORKFLOW:
        return "prepare", ""
    if wf == SITE_WORKFLOW:
        return "site", ""
    if wf == "batch":
        return "batch", ""
    if wf == "classify":
        return "reclassify", "tabular"
    if state.options.get("from-stage") == "classify":
        return "reclassify", "metagenome"
    return "single", ""


def apply_mode(state: WizardState, mode: str, kind: str = "tabular") -> List[str]:
    """Set the workflow for a Mode-page choice and return the option ids that stop applying (kept in the state)."""
    if mode == "batch":
        state.workflow = "batch"
        state.options.pop("from-stage", None)
    elif mode == "single":
        state.workflow = "metagenome"
        state.options.pop("from-stage", None)
    elif mode == "reclassify":
        if kind == "metagenome":
            state.workflow = "metagenome"
            state.options["from-stage"] = "classify"
        else:
            state.workflow = "classify"
            state.options.pop("from-stage", None)
    elif mode == "prepare":
        state.workflow = PREPARE_WORKFLOW
    elif mode == "site":
        state.workflow = SITE_WORKFLOW
    else:
        raise ValueError("unknown mode %r" % (mode,))
    state.normalize()
    return irrelevant_options(state)


def irrelevant_options(state: WizardState, workflow: Optional[str] = None) -> List[str]:
    """Ids of values in the state that the workflow does not use (they stay in the profile, the command leaves them out)."""
    wf = workflow or state.workflow
    cat = state.catalogue
    out: List[str] = []
    for rid in state.options:
        rec = cat.find(rid)
        if rec is None:
            continue
        if wf == PREPARE_WORKFLOW:
            applies = rid.startswith("prepare.")
        elif wf == SITE_WORKFLOW:
            applies = rid.startswith("site.")
        else:
            applies = (not rid.startswith(("prepare.", "site."))) and rec.applies_to(wf)
        if not applies:
            out.append(rid)
    return out


def irrelevant_summary(state: WizardState) -> str:
    """Plain-language note about values that do not apply to the chosen workflow ('' when there are none)."""
    ids = irrelevant_options(state)
    if not ids:
        return ""
    n = len(ids)
    shown = ", ".join(ids[:6]) + (", ..." if n > 6 else "")
    return "%d setting%s do%s not apply to this workflow (%s). They are kept in the profile but not used." % (
        n, "" if n == 1 else "s", "es" if n == 1 else "", shown)


# ------------------------------------------------------------------------------------------ files

def path_status(path: str, mode: str = "file", must_exist: bool = True) -> str:
    """``empty``, ``ok``, ``missing``, ``wrong_type`` or ``new`` (a missing path that will be created). Touches the disk."""
    if not path or not path.strip():
        return "empty"
    real = os.path.expanduser(path.strip())
    try:
        if mode == "prefix":          # a database prefix is not itself a file: its folder must exist
            parent = os.path.dirname(os.path.abspath(real))
            return "ok" if os.path.isdir(parent) else "missing"
        exists = os.path.exists(real)
        if not exists:
            return "missing" if must_exist else "new"
        if mode == "file" and not os.path.isfile(real):
            return "wrong_type"
        if mode == "dir" and not os.path.isdir(real):
            return "wrong_type"
    except OSError:
        return "missing"
    return "ok"


# ------------------------------------------------------------------------------------------ databases

NT_INDEX_NAME = "nt_accession_index.tsv.gz"


@dataclass
class DbFacts:
    """What is known about the chosen databases without running a tool (badge texts and the consistency lines)."""

    taxonomy: str = ""
    nt: str = ""
    nt_index: str = ""
    nt_index_found: Optional[bool] = None
    kraken: str = ""
    kraken_layout: str = ""
    consistency: List[Tuple[str, str]] = field(default_factory=list)      # (ok | warning | error | info, text)
    dates: Dict[str, Any] = field(default_factory=dict)
    pairing: Any = None                                                    # dbstatus.Pairing when anything is set


def _from(value: Optional[str], source: str) -> str:
    return "%s (%s)" % (value, source)


def database_facts(nodes: Optional[str], names: Optional[str], blast_dir: Optional[str], kraken_db: Optional[str],
                   screener: str = "auto", uniqueness_index: Optional[str] = None,
                   nt_index: Optional[str] = None) -> DbFacts:
    """Collect dates (manifest first, folder name second), the Kraken layout and the cross-checks of design section 6.4."""
    from . import dbstatus, preflight
    nodes, names = (os.path.expanduser(nodes) if nodes else None), (os.path.expanduser(names) if names else None)
    blast_dir = os.path.expanduser(blast_dir) if blast_dir else None
    kraken_db = os.path.expanduser(kraken_db) if kraken_db else None
    dates = preflight.database_dates(nodes, blast_dir, kraken_db)
    facts = DbFacts(dates=dates)

    tax = dates["taxonomy"]["folder"]
    if nodes:
        facts.taxonomy = dbstatus.taxonomy_display(nodes, kraken_db or "")
    if blast_dir:
        nt = dates["nt"]
        if nt["manifest"]:
            facts.nt = "snapshot " + _from(nt["manifest"], "manifest")
        elif nt["folder"]:
            facts.nt = "snapshot " + _from(nt["folder"], "from folder name")
        else:
            facts.nt = "snapshot date unknown (no manifest, folder name is not a date)"
        index = os.path.expanduser(nt_index) if nt_index else os.path.join(blast_dir, NT_INDEX_NAME)
        facts.nt_index_found = os.path.isfile(index)
        facts.nt_index = "%s %s" % (index, "found" if facts.nt_index_found else "not found (it is built or found automatically when needed)")
    if kraken_db:
        k = dates["kraken"]
        if k["manifest_nt"] or k["manifest_taxonomy"]:
            parts = []
            if k["manifest_nt"]:
                parts.append("NT " + k["manifest_nt"])
            note = "(manifest)"
            if k["manifest_taxonomy"] and k.get("manifest_taxonomy_source") == "path":
                parts.append("taxonomy folder " + k["manifest_taxonomy"])
                note = "(manifest; taxonomy date from the recorded folder name)"
            elif k["manifest_taxonomy"]:
                parts.append("taxonomy " + k["manifest_taxonomy"])
            facts.kraken = "built from " + ", ".join(parts) + " " + note
        elif k["folder"]:
            facts.kraken = "built from NT " + _from(k["folder"], "from folder name")
        else:
            facts.kraken = "build date unknown (no manifest)"
        if os.path.isdir(kraken_db):
            layout = preflight.kraken_layout(kraken_db)
            if layout["krakenuniq"]:
                facts.kraken_layout = "KrakenUniq database"
            elif layout["kraken2"]:
                facts.kraken_layout = "Kraken 2 database"
            elif layout["nested"]:
                facts.kraken_layout = "not a database folder; try the sub-folder %s" % layout["nested"][0]
            else:
                facts.kraken_layout = "no Kraken database files found"

    lines: List[Tuple[str, str]] = []
    issues = []
    # the pairing lines below replace the folder-name based DB_DATE_MISMATCH check
    issues.extend(i for i in preflight.check_db_dates(nodes, blast_dir, kraken_db) if i.code != "DB_DATE_MISMATCH")
    if kraken_db:
        issues.extend(preflight.check_kraken_db(kraken_db, screener or "auto"))
    if nodes or names:
        issues.extend(i for i in preflight.check_taxonomy(nodes, names) if i.code == "DB_NAMES_NODES_FOLDER_DIFFER")
    if uniqueness_index:
        issues.extend(preflight.check_uniqueness_index(os.path.expanduser(uniqueness_index)))
    for item in issues:
        if item.code == "DB_DATE_UNKNOWN":
            lines.append(("info", item.message))
        else:
            lines.append((item.severity if item.severity in ("error", "warning") else "warning", item.message))
    # Pairing against what the Kraken manifest records. Nothing here claims consistency without a manifest.
    if nodes or blast_dir or kraken_db:
        pairing = dbstatus.pairing_check(blast_dir or "", os.path.dirname(os.path.abspath(nodes)) if nodes else "", kraken_db or "")
        facts.pairing = pairing
        if blast_dir or nodes:
            if pairing.nt == "no_kraken":
                lines.append(("info", "No screening database is set, so the NT snapshot and the taxonomy cannot be checked against one."))
            else:
                for verdict, text in ((pairing.nt, pairing.nt_text), (pairing.tax, pairing.tax_text)):
                    if verdict == "paired":
                        lines.append(("ok", text))
                    elif verdict == "not_paired":
                        lines.append(("warning", text))
                    elif verdict == "unknown":
                        lines.append(("info", text))
    facts.consistency = lines
    return facts


def guess_names_path(nodes: str) -> str:
    """The names.dmp that goes with a nodes.dmp (same folder); '' when *nodes* is not a nodes.dmp. No file access."""
    text = (nodes or "").strip()
    if os.path.basename(text) == "nodes.dmp":
        return os.path.join(os.path.dirname(text), "names.dmp")
    return ""


def settings_path_defaults(taxonomy: str, blast_db: str) -> Dict[str, str]:
    """Option values implied by the main GUI's Paths settings (taxonomy folder or nodes.dmp, NT folder)."""
    out: Dict[str, str] = {}
    tax = (taxonomy or "").strip()
    if tax:
        if tax.lower().endswith(".dmp"):
            folder = os.path.dirname(tax)
        else:
            folder = tax
        out["nodes"] = os.path.join(folder, "nodes.dmp")
        out["names"] = os.path.join(folder, "names.dmp")
    if (blast_db or "").strip():
        out["blast-db-dir"] = blast_db.strip()
    return out


# ------------------------------------------------------------------------------------------ prepare

PREPARE_STEPS = ("taxonomy", "nt", "index", "check", "kraken")


def _has(folder: str, names: Sequence[str]) -> bool:
    return all(os.path.isfile(os.path.join(folder, n)) for n in names)


def _dated_children(folder: str) -> List[str]:
    try:
        return [os.path.join(folder, e) for e in sorted(os.listdir(folder)) if os.path.isdir(os.path.join(folder, e))]
    except OSError:
        return []


def prepare_presence(taxonomy: Optional[str], nt: Optional[str], kraken: Optional[str], *, auto_name: bool = False,
                     prefix: str = "", suffix: str = "", blast_dir: Optional[str] = None) -> Dict[str, str]:
    """Which prepare steps already have their product (``{step: note}``; a missing key means nothing was found).

    A taxonomy folder counts when it holds the files itself or in one dated sub-folder (the date sub-folders the download
    makes). The screening database counts only in the folder the build would write into: the folder itself, or with
    *auto_name* the sub-folder named from the NT snapshot date (of *blast_dir*, else *nt*), so an older build next to it
    does not count.
    """
    from . import preflight
    out: Dict[str, str] = {}
    if taxonomy:
        tax = os.path.expanduser(taxonomy)
        hits = [d for d in [tax] + _dated_children(tax) if _has(d, ("nodes.dmp", "names.dmp"))]
        if hits:
            out["taxonomy"] = "already present in %s" % hits[-1]
    if nt:
        folder = os.path.expanduser(nt)
        import glob
        if os.path.isfile(os.path.join(folder, "fillet_manifest.json")):
            out["nt"] = "NT download already complete"
        elif os.path.isdir(folder) and any(glob.glob(os.path.join(folder, pat)) for pat in preflight.NT_VOLUME_PATTERNS):
            out["nt"] = "a partial NT download is present; the generated script resumes it"
        if os.path.isfile(os.path.join(folder, NT_INDEX_NAME)):
            out["index"] = "%s already present" % NT_INDEX_NAME
    if kraken:
        folder = os.path.expanduser(kraken)
        if os.path.isdir(folder):
            # The build writes its manifest last, so only a folder with one counts as finished. The folder the build
            # writes into is the folder itself, or (automatic naming) one sub-folder named from the NT snapshot date.
            if auto_name:
                expected = expected_kraken_name(blast_dir or nt, prefix, suffix)
                cands = [os.path.join(folder, expected)] if expected else []
            else:
                cands = [folder]
            for cand in cands:
                if os.path.isfile(os.path.join(cand, "fillet_manifest.json")):
                    out["kraken"] = "database already present in %s" % cand
                    break
            else:
                for cand in cands:
                    layout = preflight.kraken_layout(cand)
                    if layout["krakenuniq"] or layout["kraken2"]:
                        out["kraken"] = "an unfinished build is present in %s; the generated script runs this step again" % cand
                        break
    return out


def expected_kraken_name(blast_dir: Optional[str], prefix: str = "", suffix: str = "") -> str:
    """Name of the folder an automatically named screening-database build uses, from the NT snapshot date recorded in the
    NT folder's manifest; '' when that date is not known yet (the NT database is not downloaded)."""
    if not blast_dir:
        return ""
    try:
        with open(os.path.join(os.path.expanduser(blast_dir), "fillet_manifest.json"), "r", encoding="utf-8") as fh:
            date = (json.load(fh).get("source") or {}).get("nt_snapshot_date")
    except (OSError, ValueError, AttributeError):
        return ""
    if not date:
        return ""
    from fillet.manifest import generate_kraken_db_name
    return generate_kraken_db_name(str(date), prefix or "", suffix or "")


def step_will_skip(note: str) -> bool:
    """True when a :func:`prepare_presence` note says the step is already finished (so the script skips it)."""
    return "already" in note and "partial" not in note and "unfinished" not in note


DEFAULT_PREPARE_ROOT = "~/fillet_databases"
_PREPARE_FOLDER_KINDS = (("prepare.outdir", "nt_blast", "nt"), ("prepare.taxonomy-outdir", "taxonomy", "taxonomy"),
                         ("prepare.db-dir", "kraken", "kraken"))
_DATED = re.compile(r"\d{4}-\d{2}-\d{2}")


def suggest_prepare_folders(entries: Optional[Sequence[Any]] = None, today: Optional[str] = None) -> Dict[str, str]:
    """Folders to offer for the three database downloads/builds: ``{option id: folder}``.

    A kind that is already registered is offered next to its newest registered copy: the taxonomy and screening
    database use the parent folder when that copy sits in a dated sub-folder (their builds make a dated sub-folder
    themselves), while an NT download makes none, so it gets a new dated folder (*today*, ``YYYY-MM-DD``) beside the
    old one. Anything else gets a folder under ``~/fillet_databases``. *entries* are registry entries; ``None`` reads
    the registry (never raises).
    """
    from_user_file = entries is None
    if entries is None:
        try:
            from fillet import dbregistry
            entries = dbregistry.load().entries
        except Exception:          # noqa: BLE001 - a broken registry must not stop the page opening
            entries = []
    user_paths: Dict[str, str] = {}
    if from_user_file:
        try:                       # the registry comes first; the per-user paths file fills the kinds it does not know
            from . import userconfig
            data = userconfig.load()
            user_paths = {k: os.path.expanduser(data.get(key)) for k, key in userconfig.KIND_KEYS.items() if data.get(key)}
        except Exception:          # noqa: BLE001
            user_paths = {}
    root = os.path.expanduser(DEFAULT_PREPARE_ROOT)
    out: Dict[str, str] = {}
    for option_id, kind, leaf in _PREPARE_FOLDER_KINDS:
        mine = [e for e in entries if getattr(e, "kind", "") == kind and getattr(e, "path", "")]
        if not mine and kind in user_paths:
            from types import SimpleNamespace
            mine = [SimpleNamespace(kind=kind, path=user_paths[kind], dates={}, registered_at="")]
        mine.sort(key=lambda e: (max((v for v in (getattr(e, "dates", None) or {}).values() if v), default=""), getattr(e, "registered_at", "")))
        if mine:
            path = os.path.normpath(os.path.expanduser(mine[-1].path))
            dated = bool(_DATED.search(os.path.basename(path)))
            if kind == "nt_blast" and dated:
                from datetime import date
                out[option_id] = os.path.join(os.path.dirname(path), today or date.today().isoformat())
            else:
                out[option_id] = os.path.dirname(path) if dated else path
        else:
            out[option_id] = os.path.join(root, leaf)
    return out


def _is_under(path: str, root: str) -> bool:
    try:
        a, b = os.path.realpath(os.path.expanduser(path)), os.path.realpath(os.path.expanduser(root))
        return os.path.commonpath([a, b]) == b
    except ValueError:
        return False


def newest_per_kind(entries: Sequence[Any], since: Optional[str] = None) -> List[Any]:
    """Keep, per kind, the entries registered at or after *since* (an ISO timestamp); when a kind has none, only its
    most recently registered entry (a step that was skipped because its product already existed). Without *since* every
    entry is kept."""
    if not since:
        return list(entries)
    out: List[Any] = []
    for kind in sorted({e.kind for e in entries}):
        mine = [e for e in entries if e.kind == kind]
        fresh = [e for e in mine if (getattr(e, "registered_at", "") or "") >= since]
        out.extend(fresh or [max(mine, key=lambda e: getattr(e, "registered_at", "") or "")])
    order = {id(e): i for i, e in enumerate(entries)}
    return sorted(out, key=lambda e: order[id(e)])


def drop_stale_screening(entries: Sequence[Any], since: Optional[str]) -> List[Any]:
    """Leave out a screening database that was not built in this chain and comes from a different NT snapshot than
    the NT database this chain registered, so an old screening database is never offered together with a new NT.
    Without *since*, or when either date is unknown, nothing is dropped."""
    entries = list(entries)
    if not since:
        return entries
    nts = [e for e in entries if e.kind == "nt_blast" and (getattr(e, "registered_at", "") or "") >= since]
    dates = {getattr(e, "nt_date", None) for e in nts if getattr(e, "nt_date", None)}
    if not dates:
        return entries
    out = []
    for e in entries:
        if e.kind == "kraken" and (getattr(e, "registered_at", "") or "") < since:
            kdate = getattr(e, "nt_date", None)
            if kdate and kdate not in dates:
                continue
        out.append(e)
    return out


def fresh_database_set(roots: Sequence[str], rescan: bool = False, since: Optional[str] = None) -> Tuple[List[Any], Optional[Any]]:
    """After a prepare chain: the registry entries that live under *roots* and the best Kraken + NT + taxonomy set among them.

    ``rescan`` first scans *roots* and registers what is found (used when the script's own registration step failed).
    ``since`` (when the chain started, as the registry writes times) keeps older snapshots that share a folder with the
    new ones from being offered: see :func:`newest_per_kind`.
    Returns ``(entries, combination)``; the combination is None when not even an NT database was registered.
    Reads (and with ``rescan`` writes) the registry; call it from a worker.
    """
    from fillet import dbregistry
    roots = [r for r in roots if r]
    if rescan and roots:
        dbregistry.register_scan(dbregistry.scan(roots))
    entries = newest_per_kind([e for e in dbregistry.load().entries if any(_is_under(e.path, r) for r in roots)], since)
    entries = drop_stale_screening(entries, since)
    combos = dbregistry.propose_combinations(entries)
    best = next((c for c in combos if c.kraken and c.nt and c.taxonomy), None) or next((c for c in combos if c.nt), None)
    return entries, best


def count_table_rows(path: str) -> int:
    """Data rows of a tab-separated table: lines that are not comments, minus the header (0 for a missing file)."""
    try:
        with open(os.path.expanduser(path), "r", encoding="utf-8", errors="replace") as fh:
            lines = [ln for ln in fh if ln.strip() and not ln.startswith("#")]
    except OSError:
        return 0
    return max(0, len(lines) - 1)


def register_site_table(path: str, entry_id: str, note: str) -> Tuple[int, Optional[str], str]:
    """Count the taxa of a freshly built site table and register it as a ``regional_table`` (reads and writes the registry).

    Returns ``(taxa, registry id or None, problem text)``. An empty table is not registered; a registry failure is
    reported in the third item and never raised. Call it from a worker."""
    from fillet import dbregistry
    taxa = count_table_rows(path)
    if taxa == 0:
        return 0, None, "the table has no taxa"
    try:
        existing = dbregistry.load().find(entry_id)
        if existing is not None and os.path.realpath(existing.path) != os.path.realpath(path):
            entry_id = None                                     # the id belongs to another table: take a free one
        entry = dbregistry.register(path, "regional_table", entry_id=entry_id, how="built_by_fillet", notes=note)
    except Exception as exc:                                    # noqa: BLE001 - registering is a convenience only
        return taxa, None, str(exc)
    return taxa, entry.id, ""


def describe_database_set(entries: Sequence[Any]) -> str:
    """One line naming the registered databases with their snapshot dates (empty when there are none)."""
    labels = {"nt_blast": "NT", "taxonomy": "taxonomy", "kraken": "screening database"}
    parts = []
    for kind in ("nt_blast", "taxonomy", "kraken"):
        for e in entries:
            if e.kind == kind:
                if kind == "taxonomy":
                    from . import dbstatus                      # the one taxonomy date rule
                    date = dbstatus.registry_taxonomy_date(e)
                else:
                    date = e.nt_date if kind == "nt_blast" else (e.nt_date or e.dates.get("kraken_build_date"))
                parts.append("%s %s%s" % (labels[kind], e.id, " (%s)" % date if date else ""))
    return "Registered: " + ", ".join(parts) if parts else ""


def disk_line(path: Optional[str], need_gb: float) -> str:
    """'needs about N GB; M GB free on <volume>' for the folder *path* (reads free space; call from a worker)."""
    from . import preflight
    if not path or not need_gb:
        return ""
    free = preflight.free_gb(os.path.expanduser(path))
    if free is None:
        return "needs about %d GB; free space unknown" % int(need_gb)
    flag = "" if free >= need_gb else " (not enough)"
    return "needs about %d GB; %d GB free%s" % (int(need_gb), int(free), flag)
