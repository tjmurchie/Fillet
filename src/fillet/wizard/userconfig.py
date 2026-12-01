"""Per-user paths file (no Qt): where this user keeps the big databases, so the wizard can fill them in.

The file is TOML and holds only user-specific paths. Every key is optional::

    source = "free-text note about where the paths came from"
    nt_blastdb = "/data/ncbi-nt/blastdb/2026-07-20"   # folder of the dated NT BLAST / LAST source
    taxdb = "/data/ncbi-nt/taxdb/2026-06-11"          # folder with nodes.dmp and names.dmp
    kraken_db = "/data/kraken/KrakenUniq-RefKingKeep_NT2026-07-20"
    kraken_db_name = "KrakenUniq-RefKingKeep_NT2026-07-20"

    [builtin]                                          # optional: where to find files Fillet itself supplies
    last_train = "/path/to/another/nt_adna.train"

Lookup order (first file that exists wins):

1. the file named by the ``FILLET_USER_PATHS`` environment variable (when it is set, no other file is looked at);
2. ``fillet_user_paths.local.toml`` in the root of the source checkout (only when the package lives in a checkout);
3. ``$XDG_CONFIG_HOME/fillet/user_paths.toml`` (else ``~/.config/fillet/user_paths.toml``).

Nothing here raises on a missing or damaged file: :func:`load` returns what it could read plus a list of warnings.
Writes are atomic (temporary file in the same folder, then rename).
"""
from __future__ import annotations

import os
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from . import _toml, tomlw

ENV_VAR = "FILLET_USER_PATHS"
LOCAL_NAME = "fillet_user_paths.local.toml"
SYSTEM_NAME = "user_paths.toml"
PATH_KEYS = ("nt_blastdb", "taxdb", "kraken_db")
TEXT_KEYS = ("source", "kraken_db_name")
KEYS = PATH_KEYS + ("kraken_db_name", "source")
# registry kind (see fillet.dbregistry) -> key of this file
KIND_KEYS = {"nt_blast": "nt_blastdb", "taxonomy": "taxdb", "kraken": "kraken_db"}
HEADER = "Fillet per-user paths. Edit freely; Fillet rewrites this file after it builds or registers a database."


# ---------------------------------------------------------------------------------------------- locations

def clone_root() -> Optional[Path]:
    """Root of the source checkout this package runs from, or None for an installed copy."""
    root = Path(__file__).resolve().parents[3]
    if (root / "pyproject.toml").is_file() and (root / "src" / "fillet").is_dir():
        return root
    return None


def config_home() -> Path:
    base = os.environ.get("XDG_CONFIG_HOME") or ""
    return Path(base).expanduser() if base else Path.home() / ".config"


def system_path() -> Path:
    return config_home() / "fillet" / SYSTEM_NAME


def candidates() -> List[Path]:
    """The files that are looked at, in order (they need not exist)."""
    out: List[Path] = []
    env = (os.environ.get(ENV_VAR) or "").strip()
    if env:
        out.append(Path(env).expanduser())
    root = clone_root()
    if root is not None:
        out.append(root / LOCAL_NAME)
    out.append(system_path())
    return out


def active_path() -> Optional[Path]:
    """First existing file of the lookup order, else None. When ``FILLET_USER_PATHS`` is set it is the only
    place looked at (a file that does not exist there means no stored paths)."""
    if (os.environ.get(ENV_VAR) or "").strip():
        p = candidates()[0]
        return p if p.is_file() else None
    for p in candidates():
        if p.is_file():
            return p
    return None


def target_path() -> Path:
    """File that :func:`save_paths` writes: the active file, else the one named by the environment variable,
    else the per-user config folder."""
    found = active_path()
    if found is not None:
        return found
    env = (os.environ.get(ENV_VAR) or "").strip()
    return Path(env).expanduser() if env else system_path()


# ---------------------------------------------------------------------------------------------- reading

@dataclass
class UserPaths:
    """What the user file says."""

    values: Dict[str, str] = field(default_factory=dict)
    builtin: Dict[str, str] = field(default_factory=dict)
    file: Optional[str] = None
    warnings: List[str] = field(default_factory=list)

    def get(self, key: str) -> str:
        return self.values.get(key, "")


def _clean(raw: Any, warnings: List[str], where: str) -> Tuple[Dict[str, str], Dict[str, str]]:
    values: Dict[str, str] = {}
    builtin: Dict[str, str] = {}
    if not isinstance(raw, Mapping):
        warnings.append("%s: not a table of settings" % where)
        return values, builtin
    for key, value in raw.items():
        if key == "builtin":
            if isinstance(value, Mapping):
                for k, v in value.items():
                    if isinstance(v, str) and v.strip():
                        builtin[str(k)] = v.strip()
                    else:
                        warnings.append("%s: [builtin] %s is not a text value; ignored" % (where, k))
            else:
                warnings.append("%s: [builtin] is not a table; ignored" % where)
        elif key in KEYS:
            if isinstance(value, str):
                if value.strip():
                    values[key] = value.strip()
            else:
                warnings.append("%s: %s is not a text value; ignored" % (where, key))
        # unknown keys are kept out silently so newer files still load
    return values, builtin


def load(path: Optional[os.PathLike] = None) -> UserPaths:
    """Read the user file (the lookup result, or *path*). Never raises; problems are listed in ``warnings``."""
    result = UserPaths()
    target = Path(path) if path is not None else active_path()
    if target is None:
        return result
    result.file = str(target)
    try:
        with open(target, "rb") as fh:
            raw = _toml.load(fh)
    except FileNotFoundError:
        result.file = None
        return result
    except (OSError, _toml.TOMLDecodeError, UnicodeDecodeError, ValueError) as exc:
        result.warnings.append("%s could not be read (%s)" % (target, exc))
        return result
    result.values, result.builtin = _clean(raw, result.warnings, str(target))
    return result


def path(key: str, default: str = "") -> str:
    """One stored value (``nt_blastdb``, ``taxdb``, ``kraken_db``, ``kraken_db_name``, ``source``), expanded for ``~``."""
    value = load().get(key)
    if not value:
        return default
    return os.path.expanduser(value) if key in PATH_KEYS else value


# ---------------------------------------------------------------------------------------------- writing

def _atomic_write(target: Path, text: str) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".%s." % target.name, suffix=".tmp", dir=str(target.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, target)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def _render(values: Mapping[str, str], builtin: Mapping[str, str]) -> str:
    doc: Dict[str, Any] = {k: values[k] for k in KEYS if values.get(k)}
    if builtin:
        doc["builtin"] = dict(builtin)
    return tomlw.dumps(doc, header=HEADER)


def save_paths(updates: Mapping[str, Optional[str]], *, path: Optional[os.PathLike] = None) -> Tuple[bool, str]:
    """Merge *updates* into the user file and write it atomically. A value of None or '' removes the key.

    Returns ``(ok, message)``: the file written, or the reason nothing was written. Never raises. A damaged
    existing file is left alone (and reported) rather than overwritten.
    """
    try:
        target = Path(path) if path is not None else target_path()
        current = UserPaths()
        if target.is_file():
            current = load(target)
            if any("could not be read" in w for w in current.warnings):
                return False, "left %s unchanged because it could not be read" % target
        values = dict(current.values)
        for key, value in updates.items():
            if key not in KEYS:
                continue
            if value is None or not str(value).strip():
                values.pop(key, None)
            else:
                values[key] = str(value).strip()
        _atomic_write(target, _render(values, current.builtin))
        return True, str(target)
    except Exception as exc:        # deliberately broad: a config problem must never fail a build or a wizard page
        return False, "could not write the user paths file (%s)" % exc


def record_built_database(kind: str, db_path: str, *, path: Optional[os.PathLike] = None) -> Tuple[bool, str]:
    """Remember a database that was just built or registered (kinds: nt_blast, taxonomy, kraken).

    Other kinds are ignored. A Kraken database also stores its folder name as ``kraken_db_name``. Never raises."""
    key = KIND_KEYS.get(kind)
    if key is None or not db_path:
        return False, "kind %s is not stored" % kind
    folder = os.path.abspath(os.path.expanduser(str(db_path)))
    updates: Dict[str, Optional[str]] = {key: folder}
    if kind == "kraken":
        updates["kraken_db_name"] = os.path.basename(folder.rstrip(os.sep))
    return save_paths(updates, path=path)


# ---------------------------------------------------------------------------------------------- existing databases

KIND_TITLES = {"nt_blast": "NCBI nt BLAST database", "taxonomy": "NCBI taxonomy dump", "kraken": "KrakenUniq database"}


@dataclass
class ExistingDbResult:
    """Outcome of :func:`save_existing_databases` (never raises; read ``ok`` and ``message``)."""

    ok: bool = False
    message: str = ""
    paths_file: str = ""
    registry_file: str = ""
    saved: Dict[str, str] = field(default_factory=dict)        # paths-file key -> folder stored
    problems: Dict[str, str] = field(default_factory=dict)     # paths-file key -> why it was not stored


def check_database(kind: str, path: str) -> Tuple[bool, str, str]:
    """Look at one folder: ``(ok, line to show, folder to store)``. Reads names and the manifest only; never raises."""
    text = (path or "").strip()
    if not text:
        return False, "", ""
    try:
        from fillet import dbregistry
        found = dbregistry.detect_kind(text)
        if found is None:
            if kind == "taxonomy":
                return False, "no nodes.dmp and names.dmp in this folder", ""
            return False, "this folder does not look like a %s" % KIND_TITLES.get(kind, kind), ""
        if found != kind:
            return False, "this looks like a %s, not a %s" % (KIND_TITLES.get(found, found), KIND_TITLES.get(kind, kind)), ""
        info = dbregistry.inspect_path(text, kind, compute_size=False)
    except Exception as exc:
        return False, str(exc) or "could not be read", ""
    dates = info.get("dates") or {}
    date = dates.get("nt_snapshot_date") or dates.get("taxonomy_date") or dates.get("kraken_build_date") or ""
    line = "%s%s" % (KIND_TITLES.get(kind, kind), (", " + date) if date else "")
    return True, line, str(info["path"])


def save_existing_databases(nt_blastdb: str = "", taxdb: str = "", kraken_db: str = "", *,
                            paths_file: Optional[os.PathLike] = None) -> ExistingDbResult:
    """Register databases the user already has and keep them as the defaults of every new run (no Qt).

    Each non-empty folder is checked (:func:`check_database`); a good one is registered in the database registry
    (``registered_manually``) and then all good ones are merged into the user paths file with :func:`save_paths`. A folder
    that fails its check is reported in ``problems`` and not stored. A damaged paths file is left alone and reported."""
    from fillet import dbregistry

    result = ExistingDbResult()
    updates: Dict[str, Optional[str]] = {}
    for kind, raw in (("nt_blast", nt_blastdb), ("taxonomy", taxdb), ("kraken", kraken_db)):
        key = KIND_KEYS[kind]
        if not (raw or "").strip():
            continue
        ok, line, folder = check_database(kind, raw)
        if not ok:
            result.problems[key] = line
            continue
        try:
            dbregistry.register(folder, kind, how="registered_manually")
        except Exception as exc:
            result.problems[key] = "could not be registered (%s)" % exc
            continue
        updates[key] = folder
        if kind == "kraken":
            updates["kraken_db_name"] = os.path.basename(folder.rstrip(os.sep))
        result.saved[key] = folder
    try:
        result.registry_file = dbregistry.registry_path()
    except Exception:
        result.registry_file = ""
    if not updates:
        result.message = ("Nothing was saved: " + "; ".join("%s %s" % (k, v) for k, v in result.problems.items())
                          if result.problems else "Nothing to save: enter at least one folder")
        return result
    ok, where = save_paths(updates, path=paths_file)
    if not ok:
        result.message = "Registered, but the paths file was not written: %s" % where
        result.saved = {}
        return result
    result.ok = True
    result.paths_file = where
    result.message = "Saved %d folder%s to %s and registered %s in %s. Every new run reads this file when it opens the Databases step." % (
        len(result.saved), "" if len(result.saved) == 1 else "s", where,
        "it" if len(result.saved) == 1 else "them", result.registry_file or "the database registry")
    if result.problems:
        result.message += " Not saved: " + "; ".join("%s (%s)" % (k, v) for k, v in result.problems.items()) + "."
    return result


def _under(child: str, parent: str) -> bool:
    try:
        c = os.path.realpath(os.path.expanduser(child))
        p = os.path.realpath(parent)
        return c == p or c.startswith(p.rstrip(os.sep) + os.sep)
    except (OSError, ValueError):
        return False


def sandboxed() -> bool:
    """True for a sandboxed or test run that must not touch the user's real paths file.

    That is: ``FILLET_SANDBOX`` is set; or a test is running; or the database registry is redirected into the
    system temporary folder while this file is not redirected. A registry redirected to a real shared location
    (a lab folder, a project disk) is a real run, so a finished build updates the paths file."""
    if os.environ.get("FILLET_SANDBOX", "").strip().lower() not in ("", "0", "false", "no"):
        return True
    if os.environ.get(ENV_VAR, "").strip():
        return False
    if os.environ.get("PYTEST_CURRENT_TEST"):
        return True
    registry = os.environ.get("FILLET_DB_REGISTRY", "").strip()
    return bool(registry) and _under(registry, tempfile.gettempdir())


# ---------------------------------------------------------------------------------------------- dismissed notices

def dismissed_path() -> Path:
    """File that remembers which 'a newer database was built' notices the user declined.

    It lives in the per-user config folder (never next to a checkout's paths file). When ``FILLET_USER_PATHS`` names a
    file, it sits beside that file as ``<name>.dismissed.json`` so a redirected run stays self-contained."""
    env = (os.environ.get(ENV_VAR) or "").strip()
    if env:
        target = Path(env).expanduser()
        return target.with_name(target.stem + ".dismissed.json")
    return config_home() / "fillet" / "user_paths.dismissed.json"


def dismissed_notices() -> List[str]:
    import json
    try:
        data = json.loads(dismissed_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    items = data.get("dismissed") if isinstance(data, dict) else None
    return [str(x) for x in items] if isinstance(items, list) else []


def dismiss_notice(key: str) -> bool:
    """Remember that the notice *key* was declined. Never raises."""
    import json
    if sandboxed():
        return False
    try:
        items = dismissed_notices()
        if key not in items:
            items.append(key)
        _atomic_write(dismissed_path(), json.dumps({"dismissed": items[-200:]}, indent=1))
        return True
    except Exception:
        return False


def update_from_registry(entries: Optional[Iterable[Any]] = None, *, path: Optional[os.PathLike] = None) -> Tuple[bool, str]:
    """Store the newest registered NT, taxonomy and Kraken database (by snapshot date, then registration time).

    *entries* are :class:`fillet.dbregistry.Entry` objects (default: the whole registry). Entries whose folder no
    longer exists are skipped. Never raises."""
    try:
        if entries is None:
            from fillet import dbregistry
            entries = dbregistry.load().entries
        best: Dict[str, Any] = {}
        for e in entries:
            if e.kind not in KIND_KEYS or not os.path.exists(e.path):
                continue
            rank = (str(getattr(e, "nt_date", None) or getattr(e, "tax_date", None) or ""), str(getattr(e, "registered_at", "") or ""))
            if e.kind not in best or rank >= best[e.kind][0]:
                best[e.kind] = (rank, e)
        if not best:
            return False, "no registered database to store"
        updates: Dict[str, Optional[str]] = {}
        for kind, (_rank, e) in best.items():
            updates[KIND_KEYS[kind]] = e.path
            if kind == "kraken":
                updates["kraken_db_name"] = os.path.basename(e.path.rstrip(os.sep))
        return save_paths(updates, path=path)
    except Exception as exc:
        return False, "could not update the user paths file (%s)" % exc


def prefill_options(workflow: str = "batch") -> Dict[str, str]:
    """Option values (catalogue ids) the wizard can fill in from the user file; only folders that exist are used.

    ``taxdb`` gives ``nodes`` and ``names``; ``nt_blastdb`` gives ``blast-db-dir``; ``kraken_db`` gives ``kraken-db``
    (not for the classify workflow, which has no screening step)."""
    data = load()
    out: Dict[str, str] = {}
    tax = os.path.expanduser(data.get("taxdb"))
    if tax and os.path.isdir(tax):
        out["nodes"] = os.path.join(tax, "nodes.dmp")
        out["names"] = os.path.join(tax, "names.dmp")
    nt = os.path.expanduser(data.get("nt_blastdb"))
    if nt and os.path.isdir(nt):
        out["blast-db-dir"] = nt
    kr = os.path.expanduser(data.get("kraken_db"))
    if kr and os.path.isdir(kr) and workflow != "classify":
        out["kraken-db"] = kr
    return out


# ---------------------------------------------------------------------------------------------- built-in files

def _data_dir() -> Path:
    return Path(__file__).resolve().parent.parent / "data"


# name -> (relative path under fillet/data, kind, option id that takes it or None, what it is)
_BUILTIN: Tuple[Tuple[str, str, str, Optional[str], str], ...] = (
    ("last_train", "nt_adna.train", "file", "last-train-file",
     "LAST scoring matrix and training file for ancient DNA (used when no training file is given)"),
    ("last_train_aggressive", "nt_adna_aggressive.train", "file", None, "LAST training file, aggressive damage model"),
    ("last_train_deamination_aware", "nt_adna_deamination_aware.train", "file", None,
     "LAST training file, deamination-aware model"),
    ("default_config", "default_config.toml", "file", "config", "Shipped scoring configuration"),
    ("plausibility_dir", "plausibility", "dir", None, "Packaged ecological plausibility tables"),
    ("plausible_taxa", "plausibility/plausible_taxa.tsv", "file", None, "Packaged table of plausible taxa"),
    ("never_implausible", "plausibility/never_implausible.tsv", "file", "never-implausible",
     "Taxa that are never judged implausible (humans, domesticates)"),
    ("captive_prone", "plausibility/captive_prone.tsv", "file", "captive-prone", "Zoo, garden and cultivated taxa"),
    ("no_verdict_clades", "plausibility/no_verdict_clades.tsv", "file", None, "Clades that get no plausibility verdict"),
    ("palaeo_db_dir", "palaeo_db", "dir", None, "Bundled palaeo database folder"),
    ("palaeo_db", "palaeo_db/builtin_palaeo.sqlite", "file", None, "Bundled palaeo database (may be absent)"),
    ("name_aliases", "palaeo_db/name_aliases.tsv", "file", None, "Taxon name alias table"),
    ("map_dir", "map", "dir", None, "Map data"),
    ("map_land", "map/ne_110m_land.geojson", "file", None, "Land outlines for the site map"),
    ("reference_dir", "reference", "dir", None, "Climate reference series"),
)
# options whose empty field means "the built-in file"
BUILTIN_OPTION_NAMES: Dict[str, str] = {opt: name for name, _rel, _kind, opt, _desc in _BUILTIN if opt}


def builtin_files() -> Dict[str, Dict[str, Any]]:
    """Locations of the files Fillet itself supplies: ``{name: {path, exists, kind, option, description, overridden}}``.

    A ``[builtin]`` table in the user file replaces a location (used when a file is kept elsewhere). ``exists`` is
    False for anything that is missing, for example the bundled palaeo database in a lean install."""
    overrides = load().builtin
    base = _data_dir()
    out: Dict[str, Dict[str, Any]] = {}
    for name, rel, kind, option, desc in _BUILTIN:
        loc = os.path.expanduser(overrides[name]) if name in overrides else str(base / rel)
        p = Path(loc)
        out[name] = {"path": loc, "exists": p.is_dir() if kind == "dir" else p.is_file(), "kind": kind,
                     "option": option, "description": desc, "overridden": name in overrides}
    return out


def builtin_for_option(option_id: str) -> Optional[Dict[str, Any]]:
    """The built-in file an option falls back to when it is left empty, or None."""
    name = BUILTIN_OPTION_NAMES.get(option_id)
    return builtin_files().get(name) if name else None


def builtin_label(option_id: str) -> str:
    """Text for an empty path field of an option that has a built-in file, e.g. ``Built in (nt_adna.train)``."""
    info = builtin_for_option(option_id)
    if info is None:
        return ""
    return "Built in (%s)" % Path(info["path"]).name


def present_paths(names: Sequence[str] = ()) -> List[str]:
    """Names of built-in files that exist (all, or only those in *names*)."""
    return [n for n, v in builtin_files().items() if v["exists"] and (not names or n in names)]
