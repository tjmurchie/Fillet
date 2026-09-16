"""Fillet file compression utilities.

Supports two archive formats:

  zip  (default) — standard ZIP archive containing `data.db` + `metadata.json`.
                   Readable on Windows/macOS without any extra software.
                   Python stdlib only (zipfile module).

  zst            — zstandard stream.  Fastest and smallest; uses all CPU cores.
                   Requires the `zstandard` package (pip install zstandard).
                   No sidecar metadata (use `fillet compress --info` on zip for that).

Benchmarks on real Fillet databases (SQLite with alignment data):
  LBL-1p-E.viewer.sqlite  0.67 GB → 72 MB zip / 72 MB zst   (9–10× ratio)
  Extrapolated 10 GB file → ~1 GB zip / ~700 MB zst in ~60–120 s

The extreme compression ratio (10×) is due to SQLite page structure and the
highly repetitive nature of alignment records, taxon names, and NCBI accessions.

Public API
----------
compress(src, dst, fmt, level, progress)
decompress(src, dst, progress)
read_metadata(path)           — reads metadata.json from a .zip without decompressing the DB
build_metadata(db_path)       — extract summary stats from an open SQLite .fillet/.fltcomp
detect_format(path)           — "zip" | "zst" | "unknown"
"""
from __future__ import annotations

import json
import os
import sqlite3
import sys
import zipfile
from typing import Callable, Dict, Optional

__all__ = [
    "compress",
    "decompress",
    "read_metadata",
    "build_metadata",
    "detect_format",
    "FORMATS",
    "DEFAULT_FORMAT",
    "DEFAULT_LEVEL",
]

FORMATS = ("zip", "zst")
DEFAULT_FORMAT = "zip"
DEFAULT_LEVEL = 9          # for zip; zstd level 9 is also used

# zstd is optional — fall back to gzip in stdlib if not installed
_ZST_AVAILABLE: Optional[bool] = None

def _check_zst() -> bool:
    global _ZST_AVAILABLE
    if _ZST_AVAILABLE is None:
        try:
            import zstandard  # noqa: F401
            _ZST_AVAILABLE = True
        except ImportError:
            _ZST_AVAILABLE = False
    return _ZST_AVAILABLE


# ─────────────────────────────────────────────────────────────────────────────
# Metadata helpers
# ─────────────────────────────────────────────────────────────────────────────

def build_metadata(db_path: str) -> Dict:
    """Extract summary stats from a Fillet SQLite database for the sidecar JSON."""
    meta: Dict = {
        "fillet_version": _fillet_version(),
        "created_utc": _utc_now(),
        "original_filename": os.path.basename(db_path),
        "original_size_bytes": os.path.getsize(db_path),
        "format": "fillet_v1",
        "samples": [],
        "taxon_count": 0,
        "total_reads": 0,
        "schema_version": None,
        "pipeline_params": {},
    }
    try:
        con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
        con.row_factory = sqlite3.Row
        cur = con.cursor()

        # Real .fillet schema (viewer_sqlite.py): key/value "meta" table
        # (not "fillet_meta"), per-(taxid,sample_id) "summary" table with
        # metrics packed into a metrics_json TEXT column (not "taxon_summary"
        # with a "hard_reads" SQL column), and "read_assignment" singular
        # (not "read_assignments"). Every query below used to reference a
        # table name that has never existed in a real Fillet database.
        root_taxid = None
        try:
            rows = cur.execute("SELECT key, value FROM meta").fetchall()
            kv = {r[0]: r[1] for r in rows}
            meta["schema_version"] = kv.get("schema_version")
            if "samples" in kv:
                meta["samples"] = json.loads(kv["samples"])
            root_taxid = kv.get("root_taxid")
        except sqlite3.OperationalError:
            pass

        if meta["samples"]:
            first_sample = meta["samples"][0]

            # Taxon count: rows in "summary" for the first sample.
            try:
                row = cur.execute(
                    "SELECT COUNT(*) FROM summary WHERE sample_id = ?",
                    (first_sample,),
                ).fetchone()
                if row:
                    meta["taxon_count"] = row[0]
            except sqlite3.OperationalError:
                pass

            # Total reads: read the ROOT taxon's own metrics_json.hard_reads
            # (cumulative_hard_reads, already rolled up to include every
            # descendant) rather than SUM()-ing every taxon's hard_reads,
            # which would massively double/N-fold count reads that are
            # rolled up through multiple ancestor levels.
            if root_taxid:
                try:
                    row = cur.execute(
                        "SELECT metrics_json FROM summary WHERE sample_id = ? AND taxid = ?",
                        (first_sample, root_taxid),
                    ).fetchone()
                    if row:
                        m = json.loads(row[0])
                        meta["total_reads"] = int(m.get("hard_reads", 0) or 0)
                except Exception:
                    pass

        # Pipeline params: real table is "pipeline_params" with columns
        # (stage, param_key, param_value), not "fillet_meta" (key/value).
        try:
            rows = cur.execute(
                "SELECT stage, param_key, param_value FROM pipeline_params"
            ).fetchall()
            meta["pipeline_params"] = {f"{r[0]}.{r[1]}": r[2] for r in rows}
        except sqlite3.OperationalError:
            pass

        con.close()
    except Exception:
        pass
    return meta


def read_metadata(path: str) -> Optional[Dict]:
    """Read metadata.json from a .zip archive without decompressing the database."""
    if not zipfile.is_zipfile(path):
        return None
    try:
        with zipfile.ZipFile(path, "r") as zf:
            if "metadata.json" in zf.namelist():
                return json.loads(zf.read("metadata.json").decode())
    except Exception:
        pass
    return None


def detect_format(path: str) -> str:
    """Return "zip", "zst", or "unknown" based on file magic bytes."""
    try:
        with open(path, "rb") as f:
            magic = f.read(4)
        if magic[:4] == b"PK\x03\x04":
            return "zip"
        if magic[:4] == b"\x28\xb5\x2f\xfd":   # zstd magic (little-endian 0xFD2FB528)
            return "zst"
        if magic[:4] in (b"\x1f\x8b\x08\x00",  # gzip
                         b"\x1f\x8b\x08\x08"):
            return "gzip"
    except OSError:
        pass
    return "unknown"


# ─────────────────────────────────────────────────────────────────────────────
# Core compress / decompress
# ─────────────────────────────────────────────────────────────────────────────

def compress(
    src: str,
    dst: Optional[str] = None,
    fmt: str = DEFAULT_FORMAT,
    level: int = DEFAULT_LEVEL,
    progress: Optional[Callable[[int, int], None]] = None,
) -> str:
    """Compress a Fillet database file.

    Parameters
    ----------
    src     : Path to .fillet / .fltcomp / .viewer.sqlite database.
    dst     : Output path. Defaults to src + ".zip" or ".zst".
    fmt     : "zip" (default, portable) or "zst" (fastest, smallest).
    level   : Compression level. 1-9 for zip; 1-22 for zst. Default 9.
    progress: Optional callback(bytes_done, bytes_total) for progress reporting.

    Returns the output path.
    """
    src = os.path.abspath(src)
    if not os.path.exists(src):
        raise FileNotFoundError(f"Source not found: {src}")

    if fmt not in FORMATS:
        raise ValueError(f"Unknown format '{fmt}'. Choose from: {FORMATS}")

    if fmt == "zst" and not _check_zst():
        raise ImportError(
            "The 'zstandard' package is required for zst format.\n"
            "Install it with:  pip install zstandard\n"
            "Or use --format zip (no extra dependencies)."
        )

    if dst is None:
        ext = ".zip" if fmt == "zip" else ".fillet.zst" if src.endswith(".fillet") else ".fltcomp.zst" if src.endswith(".fltcomp") else ".zst"
        # Avoid double extension for .fillet → .fillet.zip
        if fmt == "zip":
            dst = src + ".zip"
        else:
            dst = src + ".zst"

    dst = os.path.abspath(dst)
    src_size = os.path.getsize(src)

    if fmt == "zip":
        _compress_zip(src, dst, level=level, progress=progress, src_size=src_size)
    else:
        _compress_zst(src, dst, level=level, progress=progress, src_size=src_size)

    return dst


def decompress(
    src: str,
    dst: Optional[str] = None,
    progress: Optional[Callable[[int, int], None]] = None,
) -> str:
    """Decompress a .zip or .zst Fillet archive to a SQLite database file.

    Parameters
    ----------
    src     : Path to .fillet.zip / .fltcomp.zip / .zst file.
    dst     : Output directory or full path. Defaults to same directory as src.
    progress: Optional callback(bytes_done, bytes_total).

    Returns the path of the decompressed database file.
    """
    src = os.path.abspath(src)
    if not os.path.exists(src):
        raise FileNotFoundError(f"Source not found: {src}")

    fmt = detect_format(src)
    if fmt == "unknown":
        raise ValueError(f"Unknown archive format: {src}\nExpected a .zip or .zst file.")

    # Determine output path
    if dst is None:
        out_dir = os.path.dirname(src)
    elif os.path.isdir(dst):
        out_dir = dst
    else:
        # dst is a full file path
        return _decompress_to_path(src, dst, fmt, progress)

    if fmt == "zip":
        return _decompress_zip(src, out_dir, progress)
    else:
        return _decompress_zst(src, out_dir, progress)


# ─────────────────────────────────────────────────────────────────────────────
# Format-specific implementations
# ─────────────────────────────────────────────────────────────────────────────

_CHUNK = 4 * 1024 * 1024  # 4 MB read chunks


def _compress_zip(
    src: str,
    dst: str,
    level: int,
    progress: Optional[Callable],
    src_size: int,
) -> None:
    """Write a ZIP archive containing data.db + metadata.json.

    Written to a ``<dst>.fillet_tmp`` sibling first, then atomically renamed
    onto ``dst`` only once the archive is fully and successfully written. An
    interruption (Ctrl-C, disk-full, crash) part-way through therefore never
    leaves a truncated/corrupt file at ``dst`` -- at worst it leaves (and
    cleans up) the ``.fillet_tmp`` file, and ``dst`` is left exactly as it
    was before the call (absent, or the previous valid file untouched).
    """
    # Build metadata before compressing (requires DB access)
    meta = build_metadata(src)

    db_entry_name = _db_entry_name(src)
    compress_type = zipfile.ZIP_DEFLATED
    # zipfile supports compresslevel from Python 3.7+
    kw = {"compresslevel": level} if sys.version_info >= (3, 7) else {}

    tmp_dst = dst + ".fillet_tmp"
    try:
        with zipfile.ZipFile(tmp_dst, "w", compression=compress_type, **kw) as zf:
            # Add metadata.json first (fast, small)
            zf.writestr("metadata.json", json.dumps(meta, indent=2, ensure_ascii=False))

            # Add database with progress reporting
            written = 0
            with open(src, "rb") as f_in:
                with zf.open(db_entry_name, "w", force_zip64=True) as f_out:
                    while True:
                        chunk = f_in.read(_CHUNK)
                        if not chunk:
                            break
                        f_out.write(chunk)
                        written += len(chunk)
                        if progress:
                            progress(written, src_size)
        os.replace(tmp_dst, dst)
    except BaseException:
        if os.path.exists(tmp_dst):
            os.unlink(tmp_dst)
        raise


def _compress_zst(
    src: str,
    dst: str,
    level: int,
    progress: Optional[Callable],
    src_size: int,
) -> None:
    """Write a zstandard-compressed stream.

    Written to a ``<dst>.fillet_tmp`` sibling first, then atomically renamed
    onto ``dst`` only once the stream is fully and successfully written --
    see ``_compress_zip`` for why this matters on interruption.
    """
    import zstandard
    threads = _cpu_count()
    cctx = zstandard.ZstdCompressor(level=level, threads=threads)
    tmp_dst = dst + ".fillet_tmp"
    written = 0
    try:
        with open(src, "rb") as f_in, open(tmp_dst, "wb") as f_out:
            with cctx.stream_writer(f_out, size=src_size, closefd=False) as compressor:
                while True:
                    chunk = f_in.read(_CHUNK)
                    if not chunk:
                        break
                    compressor.write(chunk)
                    written += len(chunk)
                    if progress:
                        progress(written, src_size)
        os.replace(tmp_dst, dst)
    except BaseException:
        if os.path.exists(tmp_dst):
            os.unlink(tmp_dst)
        raise


def _decompress_zip(src: str, out_dir: str, progress: Optional[Callable]) -> str:
    """Extract the database from a zip archive; return the extracted path.

    Extracted to a ``<out_path>.fillet_tmp`` sibling first, then atomically
    renamed onto ``out_path`` only once fully and successfully extracted --
    see ``_compress_zip`` for why this matters on interruption.
    """
    with zipfile.ZipFile(src, "r") as zf:
        names = zf.namelist()
        # Find the database entry (anything that isn't metadata.json)
        db_entries = [n for n in names if n != "metadata.json" and not n.endswith("/")]
        if not db_entries:
            raise ValueError(f"No database found inside {src}")
        db_entry = db_entries[0]

        # Determine output filename from entry name or original archive name.
        # `db_entry` is read from inside the archive, which is not
        # necessarily one Fillet's own compress() produced -- a user can
        # point `fillet decompress` at any .zip they were handed. Resolve
        # it defensively so a crafted entry name (e.g. "../../.bashrc" or
        # an absolute path) can never redirect the write outside `out_dir`
        # (the classic "Zip Slip" vulnerability class); zipfile's own
        # namelist()/open() do not sanitize entry names for us here since
        # we bypass ZipFile.extract() to stream with progress reporting.
        out_name = _original_name_from_archive(src, db_entry)
        out_path = _safe_extract_path(out_dir, out_name)
        tmp_path = out_path + ".fillet_tmp"

        info = zf.getinfo(db_entry)
        total = info.file_size
        written = 0
        try:
            with zf.open(db_entry) as f_in, open(tmp_path, "wb") as f_out:
                while True:
                    chunk = f_in.read(_CHUNK)
                    if not chunk:
                        break
                    f_out.write(chunk)
                    written += len(chunk)
                    if progress:
                        progress(written, total)
            os.replace(tmp_path, out_path)
        except BaseException:
            if os.path.exists(tmp_path):
                os.unlink(tmp_path)
            raise
    return out_path


def _decompress_zst(src: str, out_dir: str, progress: Optional[Callable]) -> str:
    """Decompress a .zst stream to the output directory.

    Decompressed to a ``<out_path>.fillet_tmp`` sibling first, then
    atomically renamed onto ``out_path`` only once fully and successfully
    decompressed -- see ``_compress_zip`` for why this matters on
    interruption.
    """
    if not _check_zst():
        raise ImportError(
            "zstandard package required to decompress .zst files.\n"
            "Install: pip install zstandard"
        )
    import zstandard

    out_name = _original_name_from_archive(src, None)
    out_path = os.path.join(out_dir, out_name)
    tmp_path = out_path + ".fillet_tmp"
    src_size = os.path.getsize(src)

    dctx = zstandard.ZstdDecompressor()
    written = 0
    try:
        with open(src, "rb") as f_in, open(tmp_path, "wb") as f_out:
            with dctx.stream_reader(f_in) as reader:
                while True:
                    chunk = reader.read(_CHUNK)
                    if not chunk:
                        break
                    f_out.write(chunk)
                    written += len(chunk)
                    if progress:
                        # For zst we track input bytes for progress (compressed size)
                        progress(min(f_in.tell(), src_size), src_size)
        os.replace(tmp_path, out_path)
    except BaseException:
        if os.path.exists(tmp_path):
            os.unlink(tmp_path)
        raise
    return out_path


def _decompress_to_path(
    src: str,
    dst_path: str,
    fmt: str,
    progress: Optional[Callable],
) -> str:
    """Decompress to an explicit output file path.

    ``_decompress_zip``/``_decompress_zst`` already extract to a temp name
    and atomically rename onto their own output path before returning, so
    the path each returns is always either a complete, valid file or absent
    (never partial/corrupt) -- an exception propagates instead. If that
    path differs from the caller-requested ``dst_path`` (i.e. the entry/
    original name inferred from the archive doesn't match what the caller
    asked for), do one more atomic rename onto ``dst_path``; ``os.replace``
    is itself a single atomic filesystem op, so this never leaves a partial
    file at ``dst_path`` either.
    """
    out_dir = os.path.dirname(dst_path) or "."
    os.makedirs(out_dir, exist_ok=True)
    if fmt == "zip":
        written_path = _decompress_zip(src, out_dir, progress)
    else:
        written_path = _decompress_zst(src, out_dir, progress)
    if written_path != dst_path:
        os.replace(written_path, dst_path)
    return dst_path


# ─────────────────────────────────────────────────────────────────────────────
# Name inference helpers
# ─────────────────────────────────────────────────────────────────────────────

def _safe_extract_path(out_dir: str, name: str) -> str:
    """Resolve *name* (a filename read from inside an archive) against
    *out_dir*, refusing to build a path outside it.

    Archive entry names are untrusted data as far as this function is
    concerned -- the archive being decompressed may not have been produced
    by this module's own `compress()` (a user can run `fillet decompress`
    on any .zip/.zst they were handed) -- so a crafted or malformed entry
    name such as `"../../etc/cron.d/x"` or an absolute path must never be
    able to redirect the extracted file outside `out_dir` (the classic
    "Zip Slip" path-traversal class). Raises ValueError if it would.
    """
    # Legitimate archives produced by this module's own compress() always
    # store the database under a bare filename with no path separators (see
    # `_db_entry_name()`, which uses os.path.basename()). Reject anything
    # else outright rather than trying to reinterpret a path-like entry name
    # as "safe": this catches directory traversal ("../../etc/x"), absolute
    # paths ("/etc/x", "C:\\Windows\\x"), and nested subdirectories in one
    # rule, with no ambiguity and no risk of os.path.join silently dropping
    # `out_dir` (which it does whenever the second argument is absolute).
    cleaned = name.replace("\\", "/")
    if "/" in cleaned or cleaned in ("", ".", ".."):
        raise ValueError(
            f"Refusing to extract archive entry with an unexpected name "
            f"{name!r} (expected a plain filename with no path separators)"
        )

    out_dir_resolved = os.path.realpath(out_dir)
    candidate = os.path.realpath(os.path.join(out_dir_resolved, cleaned))
    # Belt-and-braces: with no "/" in `cleaned` this can only fail to hold
    # if `cleaned` were "..", already rejected above.
    if candidate != out_dir_resolved and not candidate.startswith(out_dir_resolved + os.sep):
        raise ValueError(
            f"Refusing to extract archive entry outside the output directory "
            f"({name!r} resolves outside {out_dir!r})"
        )
    return candidate


def _db_entry_name(src: str) -> str:
    """Entry name for the database inside a zip archive."""
    base = os.path.basename(src)
    return base  # store under the original filename


def _original_name_from_archive(archive: str, entry_name: Optional[str]) -> str:
    """Infer the original database filename from the archive path or entry name."""
    if entry_name and entry_name != "metadata.json":
        return entry_name

    base = os.path.basename(archive)
    # Strip known compression extensions
    for ext in (".zip", ".zst", ".gz", ".bz2"):
        if base.endswith(ext):
            return base[: -len(ext)]
    return base


# ─────────────────────────────────────────────────────────────────────────────
# Utility
# ─────────────────────────────────────────────────────────────────────────────

def _fillet_version() -> str:
    try:
        from importlib.metadata import version
        return version("fillet")
    except Exception:
        return "unknown"


def _utc_now() -> str:
    from datetime import datetime, timezone
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _cpu_count() -> int:
    try:
        return max(1, (os.cpu_count() or 1))
    except Exception:
        return 1
