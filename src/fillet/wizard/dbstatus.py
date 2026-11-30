"""Status of the three databases a run needs (no Qt): NCBI nt, NCBI taxonomy and the KrakenUniq screening database.

Everything here is read only, cheap and offline. A probe only calls ``os.stat`` / ``os.scandir`` on the top level of a
database folder and reads small manifest or log files (never more than :data:`MAX_READ` bytes, and only the files named
in :data:`READ_ALLOWED`). It never opens the multi-gigabyte database files themselves.

Each part is probed on its own thread with a deadline, so a slow or unavailable network drive is reported as the state
``unreadable`` instead of freezing the caller.

States: ``valid`` (found and looks complete), ``missing`` (no path set, or the folder is not there), ``invalid`` (the folder
is there but is not that kind of database) and ``unreadable`` (the storage did not answer in time, or an error occurred).

The paths come from the per-user paths file (:mod:`fillet.wizard.userconfig`); a part with no stored path falls back to the
newest database of that kind in the registry (:mod:`fillet.dbregistry`).
"""
from __future__ import annotations

import json
import os
import re
import threading
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Callable, Dict, List, Mapping, Optional

from fillet import dbregistry as R
from fillet.manifest import MANIFEST_FILENAME

PARTS = ("nt", "taxonomy", "kraken")
PART_TITLES = {"nt": "NCBI nt (BLAST database)", "taxonomy": "NCBI taxonomy", "kraken": "KrakenUniq screening database"}
PART_KINDS = {"nt": "nt_blast", "taxonomy": "taxonomy", "kraken": "kraken"}
PART_KEYS = {"nt": "nt_blastdb", "taxonomy": "taxdb", "kraken": "kraken_db"}

VALID, MISSING, INVALID, UNREADABLE = "valid", "missing", "invalid", "unreadable"
STATES = (VALID, MISSING, INVALID, UNREADABLE)

MAX_READ = 1024 * 1024
DEFAULT_TIMEOUT_S = 5.0
SLOW_TEXT = "could not be read (slow or unavailable storage)"
NT_INDEX_NAME = "nt_accession_index.tsv.gz"
DOWNLOAD_LOG = "download.log"
# the only files a probe ever opens; everything else is only stat-ed
READ_ALLOWED = frozenset((MANIFEST_FILENAME, DOWNLOAD_LOG))
_LOG_HEAD = 4096
_ISO = re.compile(r"^\d{4}-\d{2}-\d{2}$")
_LOG_DATE = re.compile(r"started\s+\w{3}\s+(\d{1,2})\s+(\w{3})\s+(\d{4})")


@dataclass
class PartStatus:
    """What is known about one of the three databases."""

    part: str
    state: str = MISSING
    path: str = ""
    fields: Dict[str, str] = field(default_factory=dict)
    messages: List[str] = field(default_factory=list)
    pairing: str = ""               # taxonomy only: "paired with NT snapshot 2026-07-20" when the Kraken manifest says so

    @property
    def title(self) -> str:
        return PART_TITLES.get(self.part, self.part)

    @property
    def ok(self) -> bool:
        return self.state == VALID

    def get(self, key: str, default: str = "") -> str:
        return self.fields.get(key, default)


@dataclass
class DbStatus:
    """The status of all three parts."""

    parts: Dict[str, PartStatus] = field(default_factory=dict)
    pairing: Any = None             # a Pairing, set when all three parts were checked

    @property
    def all_valid(self) -> bool:
        return all(p in self.parts and self.parts[p].ok for p in PARTS)

    def __getitem__(self, part: str) -> PartStatus:
        return self.parts[part]

    def needing_setup(self) -> List[str]:
        return [p for p in PARTS if p in self.parts and self.parts[p].state in (MISSING, INVALID)]


# ------------------------------------------------------------------------------------------------ small readers

def human_size(n: Optional[int]) -> str:
    if not isinstance(n, int) or isinstance(n, bool) or n < 0:
        return ""
    value = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if value < 1000 or unit == "TB":
            return ("%d %s" % (value, unit)) if unit == "B" else ("%.1f %s" % (value, unit))
        value /= 1000.0
    return ""


def _read_small(path: str) -> Optional[bytes]:
    """The first :data:`MAX_READ` bytes of a small allowed file, or None. Refuses any other file name."""
    if os.path.basename(path) not in READ_ALLOWED:
        return None
    try:
        with open(path, "rb") as fh:
            return fh.read(MAX_READ + 1)[:MAX_READ]
    except OSError:
        return None


def read_manifest(folder: str) -> Optional[Dict[str, Any]]:
    """The build manifest of a database folder (a JSON object of at most 1 MB), or None when there is none or it is damaged."""
    path = os.path.join(folder, MANIFEST_FILENAME)
    try:
        if os.stat(path).st_size > MAX_READ:
            return None
    except OSError:
        return None
    raw = _read_small(path)
    if raw is None:
        return None
    try:
        data = json.loads(raw.decode("utf-8"))
    except (ValueError, UnicodeDecodeError):
        return None
    return data if isinstance(data, dict) else None


def _date_text(stamp: Any) -> str:
    return stamp[:10] if isinstance(stamp, str) and _ISO.match(stamp[:10]) else ""


def _int(value: Any) -> Optional[int]:
    return value if isinstance(value, int) and not isinstance(value, bool) else None


def _scan_top(folder: str) -> Dict[str, int]:
    """``{file name: size}`` of the regular files at the top of *folder* (stat only). Raises OSError."""
    out: Dict[str, int] = {}
    with os.scandir(folder) as it:
        for e in it:
            try:
                if e.is_file():
                    out[e.name] = e.stat().st_size
            except OSError:
                continue
    return out


def _tax_source(manifest: Optional[Mapping[str, Any]]) -> Dict[str, str]:
    """The taxonomy a Kraken manifest records: ``{version, path}`` (empty values when absent)."""
    source = (manifest or {}).get("source")
    tax = source.get("ncbi_taxonomy") if isinstance(source, dict) else None
    if not isinstance(tax, dict):
        return {"version": "", "path": ""}
    return {"version": str(tax.get("version") or ""), "path": str(tax.get("path") or "")}


def kraken_manifest_summary(manifest: Optional[Mapping[str, Any]]) -> Dict[str, str]:
    """The displayable facts of a KrakenUniq ``fillet_manifest.json`` (only keys that are present)."""
    out: Dict[str, str] = {}
    if not manifest:
        return out
    if manifest.get("build_id"):
        out["build_id"] = str(manifest["build_id"])
    built = _date_text(manifest.get("created_at"))
    if built:
        out["built"] = built
    tools = manifest.get("tool_versions")
    versions: List[str] = []
    if isinstance(tools, dict):
        ku = tools.get("krakenuniq")
        if isinstance(ku, dict) and ku.get("version"):
            versions.append("KrakenUniq %s" % ku["version"])
    if manifest.get("fillet_version"):
        versions.append("Fillet %s" % manifest["fillet_version"])
    if versions:
        out["tool_versions"] = ", ".join(versions)
    source = manifest.get("source")
    if isinstance(source, dict) and source.get("nt_snapshot_date"):
        out["nt_snapshot_date"] = str(source["nt_snapshot_date"])
    tax = _tax_source(manifest)
    if tax["version"]:
        out["taxonomy_version"] = tax["version"]
    n = _int(manifest.get("n_sequences"))
    if n is not None:
        out["sequences"] = "{:,}".format(n)
    size = _int(manifest.get("size_bytes"))
    if size is not None:
        out["size"] = human_size(size)
    excl = manifest.get("exclusions_applied")
    if isinstance(excl, list) and excl:
        out["exclusions"] = "; ".join(str(x).split(" (")[0].replace("_", " ") for x in excl)
    return out


def kraken_summary_for_path(folder: str) -> Dict[str, str]:
    """Same as :func:`kraken_manifest_summary` for the manifest in *folder* (empty when it has none)."""
    return kraken_manifest_summary(read_manifest(folder))


def _norm(path: str) -> str:
    return os.path.normpath(os.path.abspath(os.path.expanduser(path))) if path else ""


# ------------------------------------------------------------------------------------------------ one source of dates

@dataclass
class TaxInfo:
    """The dates of one taxonomy folder. The same facts feed every page, so the date reads the same everywhere."""

    folder_path: str = ""
    dump: str = ""              # the dump date: the Kraken manifest's record of this taxonomy, else the file date of nodes.dmp
    dump_source: str = ""       # "Kraken manifest" | "file date" | ""
    file_date: str = ""         # modification date of nodes.dmp (a file date, not an NCBI statement)
    folder: str = ""            # the date the folder is named after, if any
    display: str = ""           # for example: taxonomy dump 2026-06-12 (folder 2026-06-11)

    @property
    def best(self) -> str:
        """The single date to compare with other dates: the dump date, else the folder date."""
        return self.dump or self.folder


def _taxonomy_folder(path: str) -> str:
    text = os.path.expanduser(str(path or "").strip())
    if text.lower().endswith(".dmp"):
        return os.path.dirname(text)
    return text


def _file_date(path: str) -> str:
    try:
        return datetime.fromtimestamp(os.stat(path).st_mtime, tz=timezone.utc).strftime("%Y-%m-%d")
    except OSError:
        return ""


def _tax_display(dump: str, folder: str, source: str = "Kraken manifest") -> str:
    word = "file date" if source == "file date" else "dump"       # a modification time is not a dump date
    if dump and folder and dump != folder:
        return "taxonomy %s %s (folder %s)" % (word, dump, folder)
    if dump:
        return "taxonomy %s %s" % (word, dump)
    if folder:
        return "taxonomy folder %s (dump date not available)" % folder
    return "taxonomy date not recorded"


def taxonomy_info(path: str, kraken_path: str = "") -> TaxInfo:
    """Dump date, folder-name date and display text of a taxonomy folder (*path* may also be its nodes.dmp).

    The dump date is the one the Kraken database's manifest records for this taxonomy (when it names this folder or
    the same date); otherwise the modification date of nodes.dmp. Reads at most one small manifest."""
    folder = _taxonomy_folder(path)
    info = TaxInfo(folder_path=folder)
    if not folder:
        info.display = _tax_display("", "")
        return info
    info.folder = R._folder_date(folder) or ""
    info.file_date = _file_date(os.path.join(folder, "nodes.dmp")) or _file_date(os.path.join(folder, "names.dmp"))
    if info.file_date:
        info.dump, info.dump_source = info.file_date, "file date"
    if kraken_path and os.path.isdir(os.path.expanduser(kraken_path)):
        tax = _tax_source(read_manifest(os.path.expanduser(kraken_path)))
        if tax["version"] and taxonomy_match(tax, folder, info.file_date)[0] != "not_paired":
            info.dump, info.dump_source = tax["version"], "Kraken manifest"
    info.display = _tax_display(info.dump, info.folder, info.dump_source)
    return info


def registry_taxonomy_date(entry: Any) -> str:
    """The taxonomy date of a registry entry by the same rule as :func:`taxonomy_info`.

    A taxonomy entry gives its dump date (nodes.dmp file date, else folder name). A screening-database entry gives the
    taxonomy version its manifest records (the nodes.dmp date at build time), else the date of the recorded folder."""
    if getattr(entry, "kind", "") == "taxonomy":
        path = getattr(entry, "path", "")
        if path and os.path.isdir(path):
            return taxonomy_info(path).best or str(entry.tax_date or "")
        return str(entry.tax_date or "")
    if getattr(entry, "kind", "") == "kraken":
        mp = getattr(entry, "manifest_path", "")
        if mp:
            version = _tax_source(read_manifest(os.path.dirname(mp)))["version"]
            if version:
                return version
    return str(getattr(entry, "tax_date", "") or "")


def taxonomy_match(recorded: Mapping[str, str], folder: str, file_date: str) -> "tuple[str, str]":
    """Is *folder* the taxonomy a screening database recorded? ``(paired | not_paired | unknown, reason)``.

    One rule for every page. The recorded folder path and the recorded date (the file date of nodes.dmp when the
    database was built) are compared with this folder and the file date of its nodes.dmp. The folder name is only a
    label and counts as no evidence. A date match in a different folder is not a confirmation."""
    rec_path, rec_date = str(recorded.get("path") or ""), str(recorded.get("version") or "")
    if not _ISO.match(rec_date):
        rec_date = ""                       # "unknown" and other free text are not a date
    same_path = bool(rec_path) and _norm(rec_path) == _norm(folder)
    if same_path:
        if rec_date and file_date and rec_date != file_date:
            return "not_paired", ("same folder, but nodes.dmp is dated %s and the build recorded %s (the taxonomy files "
                                  "changed after the build)" % (file_date, rec_date))
        return "paired", "same folder as recorded%s" % ((", nodes.dmp dated %s" % file_date) if file_date and rec_date else "")
    if rec_path:
        if rec_date and file_date and rec_date == file_date:
            return "unknown", ("probably the same taxonomy: same date %s, but the build recorded another folder (%s)"
                               % (file_date, rec_path))
        if rec_date and file_date:
            return "not_paired", ("different folder (%s) and a different date (nodes.dmp %s, recorded %s)"
                                  % (rec_path, file_date, rec_date))
        named_rec, named_here = R._folder_date(rec_path), R._folder_date(folder)
        if named_rec and named_here and named_rec != named_here:
            return "not_paired", ("different folder (%s) and the folder names carry different dates (%s vs %s)"
                                  % (rec_path, named_rec, named_here))
        return "unknown", "the build recorded the folder %s; this folder cannot be matched to it" % rec_path
    if rec_date and file_date:
        if rec_date == file_date:
            return "unknown", "same date %s, but the build recorded no folder" % file_date
        return "not_paired", "nodes.dmp is dated %s and the build recorded %s" % (file_date, rec_date)
    return "unknown", "the build recorded no usable date or folder"


def taxonomy_display(path: str, kraken_path: str = "") -> str:
    """The one text every page uses for a taxonomy date, e.g. ``taxonomy dump 2026-06-12 (folder 2026-06-11)``."""
    return taxonomy_info(path, kraken_path).display


def nt_snapshot(path: str) -> "tuple[str, str]":
    """``(snapshot date, where it came from)`` of an NT folder: its build manifest, else the folder name, else ('', '')."""
    folder = os.path.expanduser(str(path or ""))
    if not folder:
        return "", ""
    source = (read_manifest(folder) or {}).get("source")
    if isinstance(source, dict) and source.get("nt_snapshot_date"):
        return str(source["nt_snapshot_date"]), "build manifest"
    named = R._folder_date(folder)
    return (named, "folder name") if named else ("", "")


@dataclass
class Pairing:
    """Whether the NT folder and the taxonomy match what the screening database was built from."""

    nt: str = "unknown"         # paired | not_paired | unknown | no_kraken | no_nt
    nt_text: str = ""
    tax: str = "unknown"        # paired | not_paired | unknown | no_kraken | no_tax
    tax_text: str = ""

    @property
    def lines(self) -> List[str]:
        return [t for t in (self.nt_text, self.tax_text) if t]

    @property
    def any_not_paired(self) -> bool:
        return "not_paired" in (self.nt, self.tax)

    @property
    def all_paired(self) -> bool:
        return self.nt == "paired" and self.tax == "paired"


def pairing_check(nt_path: str = "", tax_path: str = "", kraken_path: str = "") -> Pairing:
    """Compare the NT snapshot and the taxonomy with what the Kraken manifest records. Makes no claim without a manifest."""
    out = Pairing()
    kraken = os.path.expanduser(str(kraken_path or ""))
    if not kraken or not os.path.isdir(kraken):
        none = "No screening database is set, so the pairing with the screening database cannot be checked."
        out.nt, out.nt_text = "no_kraken", "NT snapshot: " + none
        out.tax, out.tax_text = "no_kraken", "Taxonomy: " + none
        return out
    manifest = read_manifest(kraken)
    if manifest is None:
        none = "The screening database has no build manifest, so the pairing cannot be checked."
        out.nt, out.nt_text = "unknown", "NT snapshot: " + none
        out.tax, out.tax_text = "unknown", "Taxonomy: " + none
        return out
    source = manifest.get("source") if isinstance(manifest.get("source"), dict) else {}
    built_nt = str(source.get("nt_snapshot_date") or "")
    nt_date, _where = nt_snapshot(nt_path)
    if not nt_path:
        out.nt, out.nt_text = "no_nt", "NT snapshot: no NT folder is set."
    elif not built_nt:
        out.nt, out.nt_text = "unknown", "NT snapshot: the screening database manifest does not record its NT snapshot."
    elif not nt_date:
        out.nt, out.nt_text = "unknown", "NT snapshot: the date of the NT folder is not known (screening database built from NT %s)." % built_nt
    elif nt_date == built_nt:
        out.nt, out.nt_text = "paired", "NT snapshot: paired (NT %s, screening database built from NT %s)" % (nt_date, built_nt)
    else:
        out.nt, out.nt_text = "not_paired", "NT snapshot: NOT paired (NT %s vs Kraken built from %s)" % (nt_date, built_nt)
    recorded = _tax_source(manifest)
    if not tax_path:
        out.tax, out.tax_text = "no_tax", "Taxonomy: no taxonomy folder is set."
    elif not (recorded["version"] or recorded["path"]):
        out.tax, out.tax_text = "unknown", "Taxonomy: the screening database manifest does not record its taxonomy."
    else:
        info = taxonomy_info(tax_path, kraken)
        verdict, why = taxonomy_match(recorded, info.folder_path, info.file_date)
        built = ", ".join(x for x in (recorded["version"], recorded["path"]) if x)
        if verdict == "paired":
            out.tax, out.tax_text = "paired", "Taxonomy: paired (%s; %s)" % (info.display, why)
        elif verdict == "not_paired":
            out.tax, out.tax_text = "not_paired", "Taxonomy: NOT paired (%s; Kraken built with taxonomy %s; %s)" % (
                info.display, built, why)
        else:
            out.tax, out.tax_text = "unknown", "Taxonomy: pairing unknown (%s; %s)" % (info.display, why)
    return out


# ------------------------------------------------------------------------------------------------ probes

def _probe_nt(path: str, kraken_path: str = "") -> PartStatus:
    st = PartStatus("nt", path=path)
    if not path or not os.path.isdir(path):
        st.state = MISSING
        st.messages.append("No NT BLAST database folder is set." if not path else "The folder %s was not found." % path)
        return st
    names = _scan_top(path)
    if not R._is_nt(names):
        st.state = INVALID
        st.messages.append("The folder holds no NT BLAST database files (nt.*.nhr, nt.*.nin).")
        return st
    st.state = VALID
    manifest = read_manifest(path)
    source = (manifest or {}).get("source") if manifest else None
    snapshot, where = "", ""
    if isinstance(source, dict) and source.get("nt_snapshot_date"):
        snapshot, where = str(source["nt_snapshot_date"]), "build manifest"
    if not snapshot:
        folder = R._folder_date(path)
        if folder:
            snapshot, where = folder, "folder name"
    if snapshot:
        st.fields["snapshot"] = snapshot
        st.fields["snapshot_source"] = where
    else:
        st.messages.append("The snapshot date is not recorded and the folder name is not a date.")
    log = _read_small(os.path.join(path, DOWNLOAD_LOG)) if DOWNLOAD_LOG in names else None
    if log:
        m = _LOG_DATE.search(log[:_LOG_HEAD].decode("utf-8", "replace"))
        if m:
            try:
                st.fields["downloaded"] = datetime.strptime(" ".join(m.groups()), "%d %b %Y").strftime("%Y-%m-%d")
            except ValueError:
                pass
    size = sum(names.values())
    if size:
        st.fields["size"] = human_size(size)
        st.fields["size_note"] = "top-level files only"
    has_index = NT_INDEX_NAME in names
    st.fields["accession_index"] = "present" if has_index else "absent"
    if not has_index:
        st.messages.append("%s is not in the folder; UniqWeight needs it." % NT_INDEX_NAME)
    return st


def _probe_taxonomy(path: str, kraken_path: str = "") -> PartStatus:
    st = PartStatus("taxonomy", path=path)
    if not path or not os.path.isdir(path):
        st.state = MISSING
        st.messages.append("No taxonomy folder is set." if not path else "The folder %s was not found." % path)
        return st
    names = _scan_top(path)
    if "nodes.dmp" not in names or "names.dmp" not in names:
        st.state = INVALID
        st.messages.append("The folder lacks nodes.dmp or names.dmp.")
        return st
    st.state = VALID
    st.fields["files"] = "nodes.dmp and names.dmp present"
    info = taxonomy_info(path, kraken_path)
    st.fields["file_date"] = info.file_date
    if info.folder:
        st.fields["folder_date"] = info.folder
    st.fields["dump_date"] = info.dump
    st.fields["dump_source"] = info.dump_source
    st.fields["tax_display"] = info.display
    if kraken_path and os.path.isdir(kraken_path):
        manifest = read_manifest(kraken_path)
        tax = _tax_source(manifest)
        nt = str(((manifest or {}).get("source") or {}).get("nt_snapshot_date") or "") if isinstance((manifest or {}).get("source"), dict) else ""
        if tax["version"] or tax["path"]:
            verdict, why = taxonomy_match(tax, os.path.expanduser(path), info.file_date)
            if verdict == "paired":
                st.fields["version"] = tax["version"]
                if nt:
                    st.pairing = "paired with NT snapshot %s (recorded in the screening database manifest; %s)" % (nt, why)
                    st.fields["paired_nt_snapshot"] = nt
            elif verdict == "not_paired":
                st.messages.append("The screening database was built with a different taxonomy (%s): %s." % (
                    tax["path"] or tax["version"], why))
            else:
                st.messages.append("Whether this is the taxonomy the screening database was built with is not certain: %s." % why)
    if not st.pairing:
        st.messages.append("No pairing with an NT snapshot is recorded for this taxonomy.")
    return st


def _probe_kraken(path: str, kraken_path: str = "") -> PartStatus:
    st = PartStatus("kraken", path=path)
    if not path or not os.path.isdir(path):
        st.state = MISSING
        st.messages.append("No screening database folder is set." if not path else "The folder %s was not found." % path)
        return st
    names = _scan_top(path)
    if not R._is_kraken(set(names)):
        st.state = INVALID
        st.messages.append("The folder holds no KrakenUniq or Kraken 2 database files.")
        return st
    st.state = VALID
    manifest = read_manifest(path)
    if manifest is None:
        st.messages.append("No build manifest was found; the build date and snapshot are not recorded.")
        size = sum(names.values())
        if size:
            st.fields["size"] = human_size(size)
            st.fields["size_note"] = "top-level files only"
        return st
    st.fields.update(kraken_manifest_summary(manifest))
    if "size" not in st.fields:
        size = sum(names.values())
        if size:
            st.fields["size"] = human_size(size)
    return st


PROBES: Dict[str, Callable[..., PartStatus]] = {"nt": _probe_nt, "taxonomy": _probe_taxonomy, "kraken": _probe_kraken}


# ------------------------------------------------------------------------------------------------ paths and deadlines

def configured_paths() -> Dict[str, str]:
    """``{part: folder}`` from the per-user paths file; a part without a stored path takes the newest registered one."""
    from . import userconfig
    stored = userconfig.load()
    out: Dict[str, str] = {}
    for part in PARTS:
        value = os.path.expanduser(stored.get(PART_KEYS[part]))
        out[part] = value
    if not all(out.values()):
        try:
            entries = R.load().entries
        except Exception:                       # a damaged registry must not stop the check
            entries = []
        for part in PARTS:
            if out[part]:
                continue
            best = None
            for e in entries:
                if e.kind != PART_KINDS[part] or not os.path.exists(e.path):
                    continue
                rank = (str(e.nt_date or e.tax_date or ""), str(e.registered_at or ""))
                if best is None or rank >= best[0]:
                    best = (rank, e.path)
            if best:
                out[part] = best[1]
    return out


def _unreadable(part: str, path: str, why: str = "") -> PartStatus:
    st = PartStatus(part, state=UNREADABLE, path=path)
    st.messages.append("%s %s" % (PART_TITLES[part], why or SLOW_TEXT))
    return st


def check_part(part: str, path: str, kraken_path: str = "", timeout_s: float = DEFAULT_TIMEOUT_S) -> PartStatus:
    """Probe one part with a deadline."""
    return check_all({part: path, "kraken": kraken_path or path if part == "kraken" else kraken_path}, timeout_s, only=(part,)).parts[part]


def check_all(paths: Optional[Mapping[str, str]] = None, timeout_s: float = DEFAULT_TIMEOUT_S,
              only: Optional[tuple] = None) -> DbStatus:
    """Status of the three parts. *paths* is ``{part: folder}`` (default: :func:`configured_paths`).

    The probes run in parallel on daemon threads; a probe that has not answered within *timeout_s* seconds is reported
    as ``unreadable`` and left to finish (or hang) on its own thread."""
    if paths is None:
        paths = configured_paths()
    wanted = tuple(only) if only else PARTS
    results: Dict[str, PartStatus] = {}
    kraken_path = str(paths.get("kraken") or "")

    def run(part: str) -> None:
        path = str(paths.get(part) or "")
        try:
            results[part] = PROBES[part](path, kraken_path)
        except OSError as exc:
            results[part] = _unreadable(part, path, "could not be read (%s)" % (exc.strerror or exc))
        except Exception as exc:                # a probe must never raise into the caller
            results[part] = _unreadable(part, path, "could not be read (%s)" % exc)

    threads = {}
    for part in wanted:
        t = threading.Thread(target=run, args=(part,), name="dbstatus-" + part, daemon=True)
        threads[part] = t
        t.start()
    import time
    end = time.monotonic() + timeout_s
    for part, t in threads.items():
        t.join(max(0.0, end - time.monotonic()))
    status = DbStatus()
    for part in wanted:
        got = results.get(part)
        status.parts[part] = got if got is not None else _unreadable(part, str(paths.get(part) or ""))
    if wanted == PARTS and all(status.parts[p].state in (VALID, MISSING) for p in PARTS):
        try:
            status.pairing = pairing_check(str(paths.get("nt") or ""), str(paths.get("taxonomy") or ""), kraken_path)
        except Exception:                       # noqa: BLE001 - a pairing problem must not hide the status
            status.pairing = None
    return status


# ------------------------------------------------------------------------------------------------ display text

def headline(st: PartStatus) -> str:
    """One-line date text of a part: the snapshot, the dump date or the build date."""
    if st.state != VALID:
        return ""
    if st.part == "nt":
        return ("snapshot %s" % st.get("snapshot")) if st.get("snapshot") else "snapshot date not recorded"
    if st.part == "taxonomy":
        return st.get("tax_display") or _tax_display(st.get("version") or st.get("file_date"), st.get("folder_date"))
    return ("built %s" % st.get("built")) if st.get("built") else "build date not recorded"


def detail_lines(st: PartStatus) -> List[str]:
    """The facts of a part as short ``label: value`` lines (messages first when it is not valid)."""
    if st.state != VALID:
        return list(st.messages)
    lines: List[str] = []
    g = st.get
    if st.part == "nt":
        first = []
        if g("snapshot"):
            first.append("Snapshot %s (from %s)" % (g("snapshot"), g("snapshot_source")))
        if g("downloaded"):
            first.append("downloaded %s" % g("downloaded"))
        if first:
            lines.append("; ".join(first))
        second = []
        if g("size"):
            second.append("Size %s (%s)" % (g("size"), g("size_note") or "top-level files"))
        second.append("accession index (%s) %s" % (NT_INDEX_NAME, g("accession_index")))
        lines.append("; ".join(second))
    elif st.part == "taxonomy":
        shown = g("tax_display") or _tax_display(g("version") or g("file_date"), g("folder_date"))
        note = {"Kraken manifest": "dump date from the screening database manifest",
                "file date": "the date shown is the modification date of nodes.dmp, not an NCBI dump date"}.get(g("dump_source"), "")
        lines.append("%s; %s" % (shown[0].upper() + shown[1:], "; ".join(x for x in (note, g("files")) if x)))
        if st.pairing:
            lines.append(st.pairing[0].upper() + st.pairing[1:])
    else:
        if g("build_id"):
            lines.append("Build id: %s" % g("build_id"))
        if g("tool_versions"):
            lines.append("Built with %s" % g("tool_versions"))
        origin = []
        if g("nt_snapshot_date"):
            origin.append("NT snapshot %s" % g("nt_snapshot_date"))
        if g("taxonomy_version"):
            origin.append("taxonomy %s" % g("taxonomy_version"))
        if origin:
            lines.append("Built from " + " and ".join(origin))
        counts = [x for x in (("%s sequences" % g("sequences")) if g("sequences") else "", ("size %s" % g("size")) if g("size") else "") if x]
        if counts:
            text = ", ".join(counts)
            lines.append(text[0].upper() + text[1:])
        if g("exclusions"):
            lines.append("Excluded: %s" % g("exclusions"))
    lines.extend(m for m in st.messages if m not in lines)
    return lines


# ------------------------------------------------------------------------------------------------ saved paths vs registry

NOTICE_LABEL = {"nt": "NT", "taxonomy": "taxonomy", "kraken": "screening database"}


@dataclass
class Notice:
    """A registered or freshly built database that is newer than the saved path (or replaces a saved path that is gone)."""

    part: str
    stored_path: str
    stored_date: str
    new_path: str
    new_date: str
    source: str = "registry"            # "registry" | "build marker"
    reason: str = "newer"               # "newer" | "stored_missing"

    @property
    def key(self) -> str:
        return "%s|%s" % (self.part, _norm(self.new_path))

    @property
    def text(self) -> str:
        label = NOTICE_LABEL.get(self.part, self.part)
        if self.reason == "stored_missing":
            return "The saved %s folder %s is not there, but a registered one is (%s): use it?" % (
                label, self.stored_path, self.new_path)
        shown = ("%s %s" % ("NT" if self.part == "nt" else label, self.new_date)) if self.new_date else label
        return "A newer database was built (%s): use it?" % shown

    @property
    def detail(self) -> str:
        return "Saved: %s%s. %s: %s%s." % (self.stored_path, (" (%s)" % self.stored_date) if self.stored_date else "",
                                           "Newly built" if self.source == "build marker" else "Registered", self.new_path,
                                           (" (%s)" % self.new_date) if self.new_date else "")


def entry_date(e: Any) -> str:
    """The date a registry entry is ranked by: NT snapshot, taxonomy date or Kraken NT snapshot / build date."""
    if e.kind == "taxonomy":
        return str(e.tax_date or "")
    if e.kind == "nt_blast":
        return str(e.nt_date or "")
    return str(e.nt_date or (getattr(e, "dates", None) or {}).get("kraken_build_date") or "")


def _entries() -> List[Any]:
    try:
        return list(R.load().entries)
    except Exception:                           # a damaged registry must not stop the check
        return []


def registry_best(entries: Optional[List[Any]] = None) -> Dict[str, Any]:
    """``{part: Entry}`` of the newest registered database of each kind whose folder exists."""
    entries = _entries() if entries is None else entries
    out: Dict[str, Any] = {}
    ranks: Dict[str, Any] = {}
    for part in PARTS:
        for e in entries:
            if e.kind != PART_KINDS[part] or not os.path.exists(e.path):
                continue
            rank = (entry_date(e), str(e.registered_at or ""))
            if part not in out or rank >= ranks[part]:
                out[part], ranks[part] = e, rank
    return out


def stored_date(part: str, path: str, entries: Optional[List[Any]] = None) -> str:
    """The date of a saved folder: the registry entry for it, else its manifest or folder name."""
    entries = _entries() if entries is None else entries
    for e in entries:
        if e.kind == PART_KINDS[part] and _norm(e.path) == _norm(path):
            d = entry_date(e)
            if d:
                return d
    if part == "nt":
        return nt_snapshot(path)[0]
    if part == "taxonomy":
        return taxonomy_info(path).best
    manifest = read_manifest(os.path.expanduser(path)) or {}
    source = manifest.get("source") if isinstance(manifest.get("source"), dict) else {}
    return str(source.get("nt_snapshot_date") or "") or R._folder_date(path) or ""


def newer_than_saved(stored: Optional[Mapping[str, str]] = None, entries: Optional[List[Any]] = None,
                     markers: Optional[List[Mapping[str, Any]]] = None, include_dismissed: bool = False) -> List[Notice]:
    """Registered (or freshly built) databases that are newer than the saved paths. Never switches anything itself.

    *stored* is ``{part: folder}`` from the per-user paths file (default: read it now). A part with no saved folder is
    not listed: it is filled from the registry without a question."""
    from . import userconfig
    if stored is None:
        data = userconfig.load()
        stored = {p: os.path.expanduser(data.get(PART_KEYS[p])) for p in PARTS}
    entries = _entries() if entries is None else entries
    best = registry_best(entries)
    candidates: Dict[str, Any] = {p: (entry_date(e), e.path, "registry") for p, e in best.items()}
    for m in markers or []:
        if m.get("status") != "ok":
            continue
        for b in m.get("built") or []:
            part = {"nt_blast": "nt", "taxonomy": "taxonomy", "kraken": "kraken"}.get(str(b.get("kind")))
            path = str(b.get("path") or "")
            if not part or not path or not os.path.exists(path):
                continue
            date = str(b.get("snapshot") or b.get("taxonomy_date") or b.get("kraken_nt_snapshot") or b.get("built") or "")
            have = candidates.get(part)
            if have is None or date > have[0]:
                candidates[part] = (date, path, "build marker")
    dismissed = set() if include_dismissed else set(userconfig.dismissed_notices())
    out: List[Notice] = []
    for part in PARTS:
        saved = str(stored.get(part) or "")
        cand = candidates.get(part)
        if not saved or cand is None:
            continue
        new_date, new_path, source = cand
        if _norm(saved) == _norm(new_path):
            continue
        if not os.path.isdir(os.path.expanduser(saved)):
            note = Notice(part, saved, "", new_path, new_date, source, "stored_missing")
        else:
            old = stored_date(part, saved, entries)
            if not new_date or new_date <= old:
                continue
            note = Notice(part, saved, old, new_path, new_date, source, "newer")
        if note.key not in dismissed:
            out.append(note)
    return out


def accept_notice(notice: Notice) -> "tuple[bool, str]":
    """The user chose 'Use it': store the newer folder in the per-user paths file."""
    from . import userconfig
    if userconfig.sandboxed():
        return False, "a sandboxed or test run does not write the user paths file"
    return userconfig.record_built_database(PART_KINDS[notice.part], notice.new_path)


def decline_notice(notice: Notice) -> bool:
    """The user chose 'Keep my saved paths': do not ask about this folder again."""
    from . import userconfig
    return userconfig.dismiss_notice(notice.key)


def saved_vs_registry_differences(stored: Optional[Mapping[str, str]] = None, entries: Optional[List[Any]] = None) -> List[str]:
    """Plain lines where the saved path and the newest registered database of a kind are different folders."""
    from . import userconfig
    if stored is None:
        data = userconfig.load()
        stored = {p: os.path.expanduser(data.get(PART_KEYS[p])) for p in PARTS}
    best = registry_best(entries)
    lines = []
    for part in PARTS:
        saved, e = str(stored.get(part) or ""), best.get(part)
        if saved and e is not None and _norm(saved) != _norm(e.path):
            lines.append("%s: the saved path (%s) is not the newest registered one (%s)" % (
                PART_TITLES[part], saved, e.path))
    return lines


def configured_sources(stored: Optional[Mapping[str, str]] = None) -> Dict[str, str]:
    """Where each part of :func:`configured_paths` came from: ``saved`` (paths file), ``registry`` or ``none``."""
    from . import userconfig
    data = userconfig.load()
    out: Dict[str, str] = {}
    paths = configured_paths()
    for part in PARTS:
        saved = os.path.expanduser(data.get(PART_KEYS[part]))
        out[part] = "saved" if saved else ("registry" if paths.get(part) else "none")
    return out


TAXONOMY_TIP = ("The taxonomy dump is a separate NCBI download with its own date. NT snapshots are not tied to a taxdump "
                "date, so the two dates normally differ. The dump date shown is the one the screening database manifest "
                "records for this taxonomy, or else the modification date of nodes.dmp; the folder date is the date in the "
                "folder name. What matters is the pairing: the screening database manifest records which taxonomy was "
                "used with which NT snapshot.")
