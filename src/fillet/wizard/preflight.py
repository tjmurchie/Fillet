"""Pure pre-launch checks for the wizard: reads, databases, dates, output folder, disk, host, tools.

Every function returns ``List[Issue]`` and has no side effect: files are only stat-ed or read for
their first bytes, nothing is created (a missing output folder is judged by its nearest existing
parent), and no program is run. Results that depend on a file are cached by (path, size, mtime) so
re-validating after an unrelated edit costs nothing; :func:`clear_cache` empties the cache.
"""
from __future__ import annotations

import gzip
import json
import os
import re
import shutil
import zlib
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from .issues import Issue, issue

_ISO = re.compile(r"(\d{4}-\d{2}-\d{2})")
_ISO_FULL = re.compile(r"^\d{4}-\d{2}-\d{2}$")

LAST_DB_SUFFIXES = (".bck", ".des", ".prj", ".sds", ".ssp", ".suf", ".tis")
KRAKENUNIQ_FILES = ("database.kdb", "database.idx")
KRAKEN2_FILES = ("hash.k2d", "taxo.k2d")
NT_VOLUME_PATTERNS = ("nt.nal", "nt.*.nhr", "nt.*.nin", "nt.nhr", "nt.nin")
NT_INDEX_NAME = "nt_accession_index.tsv.gz"
MIN_FREE_GB = 50
HIGH_LOAD_FRACTION = 0.8
LOW_RAM_GB = 8.0

_CACHE: Dict[Tuple[Any, ...], List[Issue]] = {}


def clear_cache() -> None:
    _CACHE.clear()


def _stamp(path: str) -> Optional[Tuple[int, int]]:
    try:
        st = os.stat(path)
    except OSError:
        return None
    return (st.st_size, st.st_mtime_ns)


def _cached(kind: str, path: str, extra: Tuple[Any, ...], compute: Callable[[], List[Issue]]) -> List[Issue]:
    key = (kind, os.path.abspath(path), _stamp(path)) + extra
    hit = _CACHE.get(key)
    if hit is None:
        hit = compute()
        _CACHE[key] = hit
    return list(hit)


def which(tool: str, extra_dirs: Sequence[str] = ()) -> Optional[str]:
    """``shutil.which`` that also looks in *extra_dirs* (for example the launch interpreter's folder)."""
    found = shutil.which(tool)
    if found:
        return found
    for folder in extra_dirs:
        candidate = os.path.join(folder, tool)
        if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            return candidate
    return None


def nearest_existing_parent(path: str) -> str:
    """The deepest existing ancestor of *path* (or *path* itself when it exists)."""
    current = os.path.abspath(os.path.expanduser(path))
    while not os.path.exists(current):
        parent = os.path.dirname(current)
        if parent == current:
            break
        current = parent
    return current


# -------------------------------------------------------------------------------------- reads

def _read_head_records(path: str, is_gzip: bool) -> List[str]:
    """First four lines of a FASTQ (plain or gzip)."""
    opener = gzip.open if is_gzip else open
    lines: List[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:  # type: ignore[operator]
        for _ in range(4):
            line = fh.readline()
            if not line:
                break
            lines.append(line.rstrip("\r\n"))
    return lines


def _read_id(header: str) -> str:
    """Read name without the leading '@', the comment and a trailing /1 or /2."""
    name = header[1:].split()[0] if len(header) > 1 else ""
    return re.sub(r"/[12]$", "", name)


def sniff_fastq(path: str) -> Tuple[List[Issue], Optional[str]]:
    """Check one read file; returns (issues without field/row, first read name or None)."""
    issues: List[Issue] = []
    if not os.path.exists(path):
        return [issue("FASTQ_MISSING", "%s does not exist" % path, page="samples", source="preflight")], None
    if not os.path.isfile(path):
        return [issue("FASTQ_NOT_A_FILE", "%s is not a file" % path, page="samples", source="preflight")], None
    if os.path.getsize(path) == 0:
        return [issue("FASTQ_EMPTY", "%s is empty" % path, page="samples", source="preflight")], None
    try:
        with open(path, "rb") as raw:
            magic = raw.read(2)
    except OSError as exc:
        return [issue("FASTQ_UNREADABLE", "%s cannot be opened: %s" % (path, exc), page="samples", source="preflight")], None
    is_gzip = magic == b"\x1f\x8b"
    if path.lower().endswith(".gz") and not is_gzip:
        return [issue("FASTQ_BAD_GZIP", "%s is named .gz but is not gzip-compressed" % path, page="samples",
                      source="preflight", fix="compress it with gzip or rename it")], None
    if is_gzip and not path.lower().endswith(".gz"):
        issues.append(issue("FASTQ_GZIP_NAME", "%s is gzip-compressed but its name does not end in .gz" % path,
                            page="samples", source="preflight", fix="rename it to end in .gz"))
    try:
        lines = _read_head_records(path, is_gzip)
    except (OSError, EOFError, gzip.BadGzipFile, zlib.error) as exc:
        issues.append(issue("FASTQ_BAD_GZIP", "%s could not be decompressed (%s)" % (path, exc), page="samples",
                            source="preflight"))
        return issues, None
    if not lines:
        issues.append(issue("FASTQ_EMPTY", "%s contains no reads" % path, page="samples", source="preflight"))
        return issues, None
    problem = None
    if len(lines) < 4:
        problem = "the first record has %d line(s); a FASTQ record has 4" % len(lines)
    elif not lines[0].startswith("@"):
        problem = "the first line does not start with '@'"
    elif not lines[2].startswith("+"):
        problem = "the third line of the first record does not start with '+'"
    elif len(lines[1]) != len(lines[3]):
        problem = "the first record has %d bases but %d quality characters" % (len(lines[1]), len(lines[3]))
    elif re.search(r"[^A-Za-z.*\-]", lines[1]):
        problem = "the first sequence line contains characters that are not bases"
    if problem:
        issues.append(issue("FASTQ_BAD_RECORD", "%s: %s" % (path, problem), page="samples", source="preflight",
                            fix="check that this is an uncompressed or gzip FASTQ file"))
        return issues, None
    return issues, _read_id(lines[0])


def check_fastq(path: str, *, field: Optional[str] = None, row: Optional[int] = None, label: str = "") -> List[Issue]:
    """FASTQ sniff for one file: exists, readable, gzip magic, first record parses."""
    if not path:
        return []
    found = _cached("fastq", path, (), lambda: sniff_fastq(path)[0])
    out = []
    for item in found:
        prefix = "%s: " % label if label else ""
        out.append(Issue(item.severity, item.code, prefix + item.message, item.page, field, row, item.fix, item.source))
    return out


def first_read_id(path: str) -> Optional[str]:
    """Name of the first read of a file that passed the sniff (None when it did not)."""
    key = ("fastq-id", os.path.abspath(path), _stamp(path))
    if key in _CACHE_IDS:
        return _CACHE_IDS[key]
    found = sniff_fastq(path)[1] if os.path.isfile(path) else None
    _CACHE_IDS[key] = found
    return found


_CACHE_IDS: Dict[Tuple[Any, ...], Optional[str]] = {}

_PAIR_TOKEN = re.compile(r"(?<![A-Za-z0-9])(R?)([12])(?![0-9])")


def _swap_pair_token(name: str) -> str:
    """Name of the file the mate should have (first R1/_1 token becomes R2/_2)."""
    return _PAIR_TOKEN.sub(lambda m: m.group(1) + ("2" if m.group(2) == "1" else "1"), name, count=1)


def check_fastq_pair(r1: str, r2: str, *, field: Optional[str] = None, row: Optional[int] = None,
                     label: str = "") -> List[Issue]:
    """Pairing checks between an R1 and R2 file: same path, file names, first read names."""
    if not (r1 and r2):
        return []
    prefix = "%s: " % label if label else ""
    if os.path.abspath(r1) == os.path.abspath(r2):
        return [issue("FASTQ_SAME_FILE", prefix + "R1 and R2 are the same file (%s)" % r1, page="samples", field=field,
                      row=row, source="preflight")]
    out: List[Issue] = []
    b1, b2 = os.path.basename(r1), os.path.basename(r2)
    if _PAIR_TOKEN.search(b1) and _swap_pair_token(b1) != b2:
        out.append(issue("FASTQ_PAIR_NAMES", prefix + "%s and %s do not look like an R1/R2 pair" % (b1, b2), page="samples",
                         field=field, row=row, source="preflight",
                         fix="check that R2 is the mate of R1"))
    id1, id2 = first_read_id(r1), first_read_id(r2)
    if id1 and id2 and id1 != id2:
        out.append(issue("FASTQ_PAIR_READ_IDS", prefix + "the first reads of R1 (%s) and R2 (%s) have different names" % (id1, id2),
                         page="samples", field=field, row=row, source="preflight",
                         fix="R1 and R2 must list the same reads in the same order"))
    return out


# --------------------------------------------------------------------------------- databases

def _missing(folder: str, names: Iterable[str]) -> List[str]:
    return [n for n in names if not os.path.isfile(os.path.join(folder, n))]


def kraken_layout(folder: str) -> Dict[str, Any]:
    """Which Kraken flavours the folder holds: ``{"krakenuniq": bool, "kraken2": bool, "nested": [dirs]}``."""
    uniq = not _missing(folder, KRAKENUNIQ_FILES)
    two = not _missing(folder, KRAKEN2_FILES)
    nested: List[str] = []
    if not (uniq or two):
        try:
            for entry in sorted(os.listdir(folder)):
                sub = os.path.join(folder, entry)
                if os.path.isdir(sub) and (not _missing(sub, KRAKENUNIQ_FILES) or not _missing(sub, KRAKEN2_FILES)):
                    nested.append(entry)
        except OSError:
            pass
    return {"krakenuniq": uniq, "kraken2": two, "nested": nested}


def check_kraken_db(path: str, screener: str = "auto", *, field: str = "kraken-db") -> List[Issue]:
    """Screening database folder: exists and holds the files the chosen screener needs."""
    if not path:
        return []
    if not os.path.isdir(path):
        return [issue("DB_KRAKEN_MISSING", "the screening database folder %s does not exist" % path,
                      page="databases", field=field, source="preflight")]

    def compute() -> List[Issue]:
        layout = kraken_layout(path)
        if screener == "krakenuniq" and not layout["krakenuniq"]:
            if layout["kraken2"]:
                return [issue("DB_KRAKEN_SCREENER_MISMATCH",
                              "the screener is krakenuniq but %s holds a Kraken 2 database (hash.k2d, taxo.k2d)" % path,
                              page="databases", field=field, source="preflight",
                              fix="set the screener to kraken2 or choose a KrakenUniq database")]
        elif screener == "kraken2" and not layout["kraken2"]:
            if layout["krakenuniq"]:
                return [issue("DB_KRAKEN_SCREENER_MISMATCH",
                              "the screener is kraken2 but %s holds a KrakenUniq database (database.kdb, database.idx)" % path,
                              page="databases", field=field, source="preflight",
                              fix="set the screener to krakenuniq or choose a Kraken 2 database")]
        if (screener == "krakenuniq" and layout["krakenuniq"]) or (screener == "kraken2" and layout["kraken2"]) \
                or (screener == "auto" and (layout["krakenuniq"] or layout["kraken2"])):
            return []
        needs = {"krakenuniq": "database.kdb and database.idx", "kraken2": "hash.k2d and taxo.k2d",
                 "auto": "database.kdb and database.idx (KrakenUniq) or hash.k2d and taxo.k2d (Kraken 2)"}[screener]
        hint = ""
        if layout["nested"]:
            hint = "; the database is in the sub-folder %s, choose that folder" % layout["nested"][0]
        return [issue("DB_KRAKEN_LAYOUT", "%s does not hold %s%s" % (path, needs, hint), page="databases", field=field,
                      source="preflight")]

    return _cached("kraken", path, (screener,), compute)


def check_last_db_prefix(prefix: str, *, field: str = "last-db-prefix", must_exist: bool = True) -> List[Issue]:
    """LAST database prefix: the single-file layout (.suf plus the other index files) or the chunked layout."""
    if not prefix:
        return []
    parent = os.path.dirname(os.path.abspath(prefix))
    name = os.path.basename(prefix)
    if not os.path.isdir(parent):
        return [issue("DB_LAST_PREFIX_MISSING", "the folder %s for the LAST database does not exist" % parent,
                      page="databases", field=field, source="preflight")] if must_exist else []
    single = os.path.join(parent, name + ".suf")
    chunk_plan = os.path.join(parent, "chunk_plan.json")
    try:
        chunk_files = [e for e in os.listdir(parent) if e.startswith(name) and e.endswith(".suf")]
    except OSError:
        chunk_files = []
    if os.path.isfile(single):
        absent = [s for s in LAST_DB_SUFFIXES if not os.path.isfile(os.path.join(parent, name + s))]
        if absent:
            return [issue("DB_LAST_PREFIX_INCOMPLETE", "the LAST database %s lacks %s" % (prefix, ", ".join(absent)),
                          page="databases", field=field, source="preflight",
                          fix="rebuild the database (lastdb writes all of %s)" % ", ".join(LAST_DB_SUFFIXES))]
        return []
    if chunk_files or os.path.isfile(chunk_plan):
        problems = []
        if not os.path.isfile(chunk_plan):
            problems.append("chunk_plan.json")
        if not chunk_files:
            problems.append("any %s*.suf chunk files" % name)
        if problems:
            return [issue("DB_LAST_PREFIX_INCOMPLETE", "the chunked LAST database at %s lacks %s" % (prefix, " and ".join(problems)),
                          page="databases", field=field, source="preflight")]
        return []
    if not must_exist:
        return []
    return [issue("DB_LAST_PREFIX_MISSING", "no LAST database was found at %s (no %s.suf, no chunk files, no chunk_plan.json)" % (prefix, name),
                  page="databases", field=field, source="preflight")]


def check_last_db_memory(prefix: Optional[str], *, field: str = "last-db-prefix", available: Optional[int] = None,
                         mounts_text: Optional[str] = None, runner: Optional[Callable[[Sequence[str]], str]] = None) -> List[Issue]:
    """Warnings (never errors) for an EXISTING LAST database: larger than the memory available for caching, or on a
    network file system and not resident (a cold cache). Reads file sizes, /proc/meminfo, /proc/mounts and, when it is
    installed, ``fincore``; opens no database file. A database that is still to be built has no size yet and is not checked."""
    if not prefix:
        return []
    from fillet import dbcache
    out: List[Issue] = []
    for code, text in dbcache.alignment_db_warnings(prefix, available=available, mounts_text=mounts_text, runner=runner):
        if code == "LAST_DB_MEMORY":
            out.append(issue("LAST_DB_MEMORY", text, page="databases", field=field, source="preflight"))
        else:
            out.append(issue("LAST_DB_NETWORK_COLD", text, page="databases", field=field, source="preflight"))
    return out


def check_taxonomy(nodes: Optional[str], names: Optional[str]) -> List[Issue]:
    """nodes.dmp / names.dmp: exist, look like NCBI dump files, sit in the same folder."""
    out: List[Issue] = []
    for path, code, field in ((nodes, "DB_NODES_MISSING", "nodes"), (names, "DB_NAMES_MISSING", "names")):
        if path and not os.path.isfile(path):
            out.append(issue(code, "%s does not exist" % path, page="databases", field=field, source="preflight"))
    if nodes and os.path.isfile(nodes):
        def compute() -> List[Issue]:
            try:
                with open(nodes, "r", encoding="utf-8", errors="replace") as fh:
                    first = fh.readline()
            except OSError:
                return []
            if "\t|\t" not in first:
                return [issue("DB_NODES_FORMAT", "%s does not look like an NCBI nodes.dmp (no tab-bar separators)" % nodes,
                              page="databases", field="nodes", source="preflight")]
            return []
        out.extend(_cached("nodes", nodes, (), compute))
    if nodes and names and os.path.dirname(os.path.abspath(nodes)) != os.path.dirname(os.path.abspath(names)):
        out.append(issue("DB_NAMES_NODES_FOLDER_DIFFER", "nodes.dmp and names.dmp are in different folders, so they may come from different taxonomy downloads",
                         page="databases", field="names", source="preflight"))
    return out


def check_nt_dir(path: Optional[str], *, require_index: bool = False) -> List[Issue]:
    """NT BLAST folder: exists, holds volumes, has an accession index next to it."""
    if not path:
        return []
    if not os.path.isdir(path):
        return [issue("DB_BLAST_DIR_MISSING", "the NT BLAST folder %s does not exist" % path, page="databases",
                      field="blast-db-dir", source="preflight")]

    def compute() -> List[Issue]:
        import glob
        out: List[Issue] = []
        if not any(glob.glob(os.path.join(path, pat)) for pat in NT_VOLUME_PATTERNS):
            out.append(issue("DB_BLAST_NO_VOLUMES", "no NT BLAST volumes (nt.*.nin / nt.nal) were found in %s" % path,
                             page="databases", field="blast-db-dir", source="preflight"))
        if not os.path.isfile(os.path.join(path, NT_INDEX_NAME)):
            out.append(issue("DB_NT_INDEX_MISSING", "%s has no %s; it is built or found automatically when needed" % (path, NT_INDEX_NAME),
                             page="databases", field="blast-db-dir", source="preflight",
                             severity="warning" if require_index else None))
        return out

    return _cached("ntdir", path, (require_index,), compute)


def check_uniqueness_index(path: Optional[str], *, field: str = "uniqueness-index") -> List[Issue]:
    """``--uniqueness-index`` must be a UniqWeight index, never the NT accession index."""
    if not path:
        return []
    if os.path.basename(path) == NT_INDEX_NAME:
        return [issue("UNIQUENESS_INDEX_IS_NT_INDEX",
                      "--uniqueness-index points at %s, which is the NT accession index, not a UniqWeight index" % NT_INDEX_NAME,
                      page="databases", field=field, source="preflight",
                      fix="leave --uniqueness-index empty so the index is built next to the LAST database")]
    return []


# ----------------------------------------------------------------------------------- dates

def _iso_in(text: Optional[str]) -> Optional[str]:
    if not text:
        return None
    hit = _ISO.search(str(text))
    return hit.group(1) if hit else None


def _folder_date(path: Optional[str]) -> Optional[str]:
    if not path:
        return None
    name = os.path.basename(str(path).rstrip("/"))
    return name if _ISO_FULL.match(name) else None


def _manifest(path: Optional[str]) -> Optional[Dict[str, Any]]:
    if not path:
        return None
    from fillet.manifest import load_manifest
    return load_manifest(path)


def database_dates(nodes: Optional[str], blast_db_dir: Optional[str], kraken_db: Optional[str]) -> Dict[str, Dict[str, Optional[str]]]:
    """Every date known without running a tool: ``{"taxonomy": {...}, "nt": {...}, "kraken": {...}}``."""
    tax_dir = os.path.dirname(os.path.abspath(nodes)) if nodes else None
    out: Dict[str, Dict[str, Optional[str]]] = {
        "taxonomy": {"folder": _folder_date(tax_dir)},
        "nt": {"folder": _folder_date(blast_db_dir), "manifest": None},
        "kraken": {"folder": _iso_in(os.path.basename(str(kraken_db).rstrip("/")) if kraken_db else None),
                   "manifest_nt": None, "manifest_taxonomy": None, "manifest_taxonomy_source": None},
    }
    nt_manifest = _manifest(blast_db_dir)
    if nt_manifest:
        out["nt"]["manifest"] = ((nt_manifest.get("source") or {}).get("nt_snapshot_date")) or None
    k_manifest = _manifest(kraken_db)
    if k_manifest:
        source = k_manifest.get("source") or {}
        out["kraken"]["manifest_nt"] = source.get("nt_snapshot_date") or None
        tax = source.get("ncbi_taxonomy") or {}
        version = _iso_in(tax.get("version"))
        if version:
            out["kraken"]["manifest_taxonomy"], out["kraken"]["manifest_taxonomy_source"] = version, "version"
        else:
            out["kraken"]["manifest_taxonomy"] = _folder_date(tax.get("path")) or _iso_in(tax.get("path"))
            out["kraken"]["manifest_taxonomy_source"] = "path" if out["kraken"]["manifest_taxonomy"] else None
    return out


def check_db_dates(nodes: Optional[str], blast_db_dir: Optional[str], kraken_db: Optional[str]) -> List[Issue]:
    """Taxonomy, NT and screening-database dates must agree (manifests first, folder names second)."""
    if not (nodes or blast_db_dir or kraken_db):
        return []
    dates = database_dates(nodes, blast_db_dir, kraken_db)
    out: List[Issue] = []
    nt = dates["nt"]
    if nt["manifest"] and nt["folder"] and nt["manifest"] != nt["folder"]:
        out.append(issue("DB_DATE_FOLDER_DISAGREES",
                         "the NT folder is named %s but its manifest says the snapshot is %s" % (nt["folder"], nt["manifest"]),
                         page="databases", field="blast-db-dir", source="preflight",
                         fix="trust the manifest; the folder name is only a label"))
    nt_date = nt["manifest"] or nt["folder"]
    kraken = dates["kraken"]
    kraken_nt = kraken["manifest_nt"] or kraken["folder"]
    if nt_date and kraken_nt and nt_date != kraken_nt:
        out.append(issue("DB_DATE_MISMATCH",
                         "the NT snapshot is %s but the screening database was built from NT %s" % (nt_date, kraken_nt),
                         page="databases", field="kraken-db", source="preflight",
                         fix="screening and alignment should use the same NT snapshot; later merges can fail otherwise"))
    tax_date = ""
    k_tax = kraken["manifest_taxonomy"]
    if nodes:
        from . import dbstatus                      # the one taxonomy-date rule (dump date, file date, folder date)
        info = dbstatus.taxonomy_info(nodes, kraken_db or "")
        tax_date = info.best
        recorded = {}
        k_manifest = dbstatus.read_manifest(os.path.expanduser(kraken_db)) if kraken_db and os.path.isdir(os.path.expanduser(kraken_db)) else None
        if k_manifest:
            recorded = dbstatus._tax_source(k_manifest)
        if recorded.get("version") or recorded.get("path"):
            verdict, why = dbstatus.taxonomy_match(recorded, info.folder_path, info.file_date)
            if verdict == "not_paired":
                out.append(issue("DB_DATE_MISMATCH",
                                 "the taxonomy (%s) is not the one the screening database was built with: %s" % (info.display, why),
                                 page="databases", field="nodes", source="preflight"))
        elif tax_date and k_tax and k_tax not in (info.dump, info.file_date, info.folder):
            out.append(issue("DB_DATE_MISMATCH",
                             "the taxonomy is dated %s but the screening database was built with taxonomy %s" % (tax_date, k_tax),
                             page="databases", field="nodes", source="preflight"))
    unknown = []
    if blast_db_dir and not nt_date:
        unknown.append("the NT snapshot")
    if nodes and not tax_date:
        unknown.append("the taxonomy")
    if kraken_db and not kraken_nt:
        unknown.append("the screening database")
    if unknown:
        out.append(issue("DB_DATE_UNKNOWN", "the date of %s could not be determined from a manifest or a dated folder name" % " and ".join(unknown),
                         page="databases", source="preflight"))
    return out


# ------------------------------------------------------------------------- output, disk, host

def check_outdir(outdir: Optional[str], *, resume: bool = True, field: str = "outdir") -> List[Issue]:
    """Output folder: writable parent, existing contents (resume information)."""
    if not outdir:
        return []
    path = os.path.abspath(os.path.expanduser(outdir))
    if os.path.exists(path) and not os.path.isdir(path):
        return [issue("OUTDIR_IS_FILE", "%s exists and is a file" % path, page="compute", field=field, source="preflight")]
    anchor = nearest_existing_parent(path)
    if not os.access(anchor, os.W_OK | os.X_OK):
        return [issue("OUTDIR_PARENT_NOT_WRITABLE", "%s cannot be created because %s is not writable" % (path, anchor),
                      page="compute", field=field, source="preflight")]
    out: List[Issue] = []
    if os.path.isdir(path):
        try:
            entries = os.listdir(path)
        except OSError:
            entries = []
        if entries:
            libs = os.path.join(path, "Libraries")
            done = len([e for e in os.listdir(libs) if e.endswith(".fillet")]) if os.path.isdir(libs) else 0
            detail = "%d finished library database(s)" % done if done else "%d item(s)" % len(entries)
            if resume:
                out.append(issue("RESUME_STATE", "%s already holds %s; resume is on, so finished work is reused" % (path, detail),
                                 page="compute", field=field, source="preflight"))
            else:
                out.append(issue("OUTDIR_NONEMPTY_NO_RESUME", "%s already holds %s and resume is off, so results may be overwritten" % (path, detail),
                                 page="compute", field=field, source="preflight",
                                 fix="turn resume on or choose an empty folder"))
    return out


def free_gb(path: str) -> Optional[float]:
    """Free space in GB at the nearest existing parent of *path* (never creates anything)."""
    anchor = nearest_existing_parent(path)
    try:
        from fillet.dbfetch import check_disk_space
        return float(check_disk_space(anchor, 0)["free_gb"])
    except Exception:
        return None


def check_disk(path: Optional[str], required_gb: float = MIN_FREE_GB, *, label: str = "the output folder",
               field: Optional[str] = "outdir", page: str = "compute") -> List[Issue]:
    """Warn when the volume that will hold *path* has less than *required_gb* free."""
    if not path:
        return []
    free = free_gb(path)
    if free is None:
        return [issue("DISK_UNKNOWN", "free space for %s could not be read" % label, page=page, field=field, source="preflight")]
    if free < required_gb:
        return [issue("DISK_LOW", "%s has about %d GB free; %d GB is recommended" % (label, int(free), int(required_gb)),
                      page=page, field=field, source="preflight")]
    return []


def total_size_gb(paths: Iterable[str]) -> float:
    total = 0
    for p in paths:
        try:
            total += os.path.getsize(p)
        except OSError:
            continue
    return total / (1024 ** 3)


def host_facts() -> Dict[str, Any]:
    """CPU count, one-minute load and available RAM (None when unknown)."""
    facts: Dict[str, Any] = {"cpus": os.cpu_count() or 1, "load1": None, "ram_available_gb": None}
    try:
        facts["load1"] = os.getloadavg()[0]
    except (OSError, AttributeError):
        pass
    try:
        import psutil  # type: ignore
        facts["ram_available_gb"] = psutil.virtual_memory().available / (1024 ** 3)
    except Exception:
        pass
    return facts


def check_host(facts: Optional[Mapping[str, Any]] = None) -> List[Issue]:
    """Warn when this computer is already loaded or short of memory."""
    facts = dict(facts or host_facts())
    out: List[Issue] = []
    cpus = int(facts.get("cpus") or 1)
    load = facts.get("load1")
    if load is not None and load > HIGH_LOAD_FRACTION * cpus:
        out.append(issue("HOST_LOAD_HIGH", "this computer is already busy (load above %d%% of its %d CPUs)" % (int(HIGH_LOAD_FRACTION * 100), cpus),
                         page="compute", field="threads", source="preflight",
                         fix="start later or ask whoever is using it"))
    ram = facts.get("ram_available_gb")
    if ram is not None and ram < LOW_RAM_GB:
        out.append(issue("HOST_RAM_LOW", "this computer has under %d GB of free memory" % int(LOW_RAM_GB), page="compute",
                         source="preflight"))
    return out


# ------------------------------------------------------------------------------------ tools

def check_tools(required: Mapping[str, Sequence[str]], optional: Optional[Mapping[str, Sequence[str]]] = None,
                extra_dirs: Sequence[str] = ()) -> List[Issue]:
    """Each entry maps a label to alternative program names, any one of which satisfies it."""
    out: List[Issue] = []
    for label, names in required.items():
        if not any(which(n, extra_dirs) for n in names):
            out.append(issue("TOOL_MISSING", "%s was not found (looked for %s)" % (label, " or ".join(names)),
                             page="welcome", source="preflight",
                             fix="install it or put it on PATH"))
    for label, names in (optional or {}).items():
        if not any(which(n, extra_dirs) for n in names):
            out.append(issue("TOOL_OPTIONAL_MISSING", "%s was not found (looked for %s)" % (label, " or ".join(names)),
                             page="welcome", source="preflight"))
    return out


# --------------------------------------------------------------------------- sheet coordinates

def _to_float(text: Any) -> Optional[float]:
    try:
        return float(str(text).replace(",", "").strip())
    except (TypeError, ValueError):
        return None


def check_row_geography(sample: Mapping[str, Any], row: int) -> List[Issue]:
    """Latitude, longitude and age of one sheet row."""
    lid = sample.get("library_id", "?")
    out: List[Issue] = []
    lat_raw, lon_raw, age_raw = sample.get("latitude"), sample.get("longitude"), sample.get("age_BP")
    lat = _to_float(lat_raw) if lat_raw not in (None, "") else None
    lon = _to_float(lon_raw) if lon_raw not in (None, "") else None
    if lat_raw not in (None, "") and lat is None:
        out.append(issue("SHEET_COORD_NOT_NUMBER", "%s: latitude %r is not a number" % (lid, lat_raw), page="samples",
                         field="sheet.latitude", row=row, source="preflight"))
    if lon_raw not in (None, "") and lon is None:
        out.append(issue("SHEET_COORD_NOT_NUMBER", "%s: longitude %r is not a number" % (lid, lon_raw), page="samples",
                         field="sheet.longitude", row=row, source="preflight"))
    if lat is not None and not -90.0 <= lat <= 90.0:
        out.append(issue("SHEET_LAT_RANGE", "%s: latitude %s is outside -90 to 90" % (lid, lat_raw), page="samples",
                         field="sheet.latitude", row=row, source="preflight"))
    if lon is not None and not -180.0 <= lon <= 180.0:
        out.append(issue("SHEET_LON_RANGE", "%s: longitude %s is outside -180 to 180" % (lid, lon_raw), page="samples",
                         field="sheet.longitude", row=row, source="preflight"))
    if (lat_raw not in (None, "")) != (lon_raw not in (None, "")):
        out.append(issue("SHEET_COORD_PARTIAL", "%s: only one of latitude and longitude is given, so the place is ignored" % lid,
                         page="samples", field="sheet.latitude", row=row, source="preflight"))
    if age_raw not in (None, ""):
        age = _to_float(age_raw)
        if age is None:
            out.append(issue("SHEET_AGE_NOT_NUMBER", "%s: age %r is not a number, so the palaeo layer is skipped for this library" % (lid, age_raw),
                             page="samples", field="sheet.age_BP", row=row, source="preflight"))
        elif age < 0:
            out.append(issue("SHEET_AGE_RANGE", "%s: age %s is negative" % (lid, age_raw), page="samples",
                             field="sheet.age_BP", row=row, source="preflight"))
        elif age > 1_000_000:
            out.append(issue("SHEET_AGE_LARGE", "%s: age %s years BP is above one million years" % (lid, age_raw), page="samples",
                             field="sheet.age_BP", row=row, source="preflight"))
    return out


def read_json_quiet(path: str) -> Optional[Dict[str, Any]]:
    try:
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None
