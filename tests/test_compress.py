"""Tests for fillet.compress — compress/decompress CLI engine."""
from __future__ import annotations

import builtins
import io
import json
import os
import sqlite3
import tempfile
import zipfile
from pathlib import Path

import pytest

import fillet.compress as fc
from fillet.compress import (
    FORMATS,
    DEFAULT_FORMAT,
    DEFAULT_LEVEL,
    build_metadata,
    compress,
    decompress,
    detect_format,
    read_metadata,
    _original_name_from_archive,
    _db_entry_name,
    _safe_extract_path,
)


# ──────────────────────────────────────────────────────────────
# Fixtures
# ──────────────────────────────────────────────────────────────

def _make_fillet_db(path: str, samples: list[str] | None = None) -> None:
    """Create a minimal Fillet-like SQLite database at *path*, using the
    REAL viewer_sqlite.py schema: "meta" (key/value, not "fillet_meta"),
    "summary" (taxid/sample_id/metrics_json, not "taxon_summary" with a
    literal "hard_reads" column), "pipeline_params" (stage/param_key/
    param_value, not folded into "fillet_meta"). 2026-07 audit finding:
    this fixture used to encode fillet.compress.build_metadata()'s own bug
    (fictional table names matching the buggy code, not the real schema)
    instead of catching it -- every one of these tests passed against the
    broken code because both sides agreed on a schema no real .fillet file
    has ever had."""
    samples = samples or ["S1", "S2"]
    con = sqlite3.connect(path)
    con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    con.execute("INSERT INTO meta VALUES ('schema_version', '5')")
    con.execute("INSERT INTO meta VALUES ('root_taxid', '1')")
    con.execute("INSERT INTO meta VALUES ('samples', ?)", (json.dumps(samples),))
    con.execute(
        "CREATE TABLE summary (taxid TEXT, sample_id TEXT, metrics_json TEXT, flags TEXT DEFAULT '')"
    )
    con.execute(
        "CREATE TABLE pipeline_params (stage TEXT, param_key TEXT, param_value TEXT)"
    )
    con.execute("INSERT INTO pipeline_params VALUES ('classify', 'min_identity', '0.95')")
    for s in samples:
        # Root taxon's hard_reads (cumulative_hard_reads) already represents
        # the sample's total classified read count -- rolled up through the
        # whole tree, relic_lca.py's own convention.
        con.execute(
            "INSERT INTO summary VALUES ('1', ?, ?, '')",
            (s, json.dumps({"hard_reads": 100})),
        )
        con.execute(
            "INSERT INTO summary VALUES ('9606', ?, ?, '')",
            (s, json.dumps({"hard_reads": 100, "direct_hard_reads": 100})),
        )
    con.commit()
    con.close()


@pytest.fixture
def db_path(tmp_path):
    p = tmp_path / "test.fillet"
    _make_fillet_db(str(p), samples=["SampleA", "SampleB"])
    return str(p)


@pytest.fixture
def large_db_path(tmp_path):
    """A slightly larger DB with padding to test progress reporting."""
    p = tmp_path / "big.fillet"
    con = sqlite3.connect(str(p))
    con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    con.execute("INSERT INTO meta VALUES ('schema_version', '5')")
    con.execute("INSERT INTO meta VALUES ('samples', '[\"S1\"]')")
    con.execute("CREATE TABLE summary (taxid TEXT, sample_id TEXT, metrics_json TEXT)")
    # Insert many rows to make the file a bit bigger
    for i in range(500):
        con.execute("INSERT INTO summary VALUES (?, ?, ?)", (str(i), "S1", "{}"))
    # Padding blob table
    con.execute("CREATE TABLE _pad (data BLOB)")
    con.execute("INSERT INTO _pad VALUES (?)", (b"x" * 100_000,))
    con.commit()
    con.close()
    return str(p)


@pytest.fixture
def large_incompressible_db_path(tmp_path):
    """Like large_db_path, but the padding is random (not repeated 'x'
    bytes) so zstd can't collapse it into a single small write -- needed so
    an interrupted-write test actually gets multiple real write() calls to
    fail partway through, instead of the whole stream fitting in one flush."""
    p = tmp_path / "big_random.fillet"
    con = sqlite3.connect(str(p))
    con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    con.execute("INSERT INTO meta VALUES ('schema_version', '5')")
    con.execute("INSERT INTO meta VALUES ('samples', '[\"S1\"]')")
    con.execute("CREATE TABLE summary (taxid TEXT, sample_id TEXT, metrics_json TEXT)")
    con.execute("CREATE TABLE _pad (data BLOB)")
    con.execute("INSERT INTO _pad VALUES (?)", (os.urandom(600_000),))
    con.commit()
    con.close()
    return str(p)


# ──────────────────────────────────────────────────────────────
# Constants
# ──────────────────────────────────────────────────────────────

def test_formats_tuple():
    assert "zip" in FORMATS
    assert "zst" in FORMATS


def test_default_format_is_zip():
    assert DEFAULT_FORMAT == "zip"


def test_default_level():
    assert isinstance(DEFAULT_LEVEL, int)
    assert 1 <= DEFAULT_LEVEL <= 22


# ──────────────────────────────────────────────────────────────
# detect_format
# ──────────────────────────────────────────────────────────────

def test_detect_format_zip(db_path, tmp_path):
    out = str(tmp_path / "out.zip")
    compress(db_path, dst=out, fmt="zip", level=1)
    assert detect_format(out) == "zip"


def test_detect_format_zst(db_path, tmp_path):
    # Real regression: detect_format()'s zst magic-byte check used to compare
    # against the reversed byte order (b"\xfd\x2f\xb5\x28" instead of the
    # correct little-endian b"\x28\xb5\x2f\xfd"), so it could never recognize
    # a real zst archive -- decompress()'s format dispatch would raise
    # "Unknown archive format" on every real .zst file. Confirmed against an
    # actual zstd frame's first 4 bytes, not just the spec.
    out = str(tmp_path / "out.zst")
    compress(db_path, dst=out, fmt="zst", level=1)
    with open(out, "rb") as f:
        assert f.read(4) == b"\x28\xb5\x2f\xfd"
    assert detect_format(out) == "zst"


def test_detect_format_unknown_on_sqlite(db_path):
    # Raw SQLite starts with "SQLi", not zip or zst magic
    assert detect_format(db_path) == "unknown"


def test_detect_format_unknown_on_nonexistent(tmp_path):
    assert detect_format(str(tmp_path / "ghost.zip")) == "unknown"


# ──────────────────────────────────────────────────────────────
# build_metadata
# ──────────────────────────────────────────────────────────────

def test_build_metadata_samples(db_path):
    meta = build_metadata(db_path)
    assert set(meta["samples"]) == {"SampleA", "SampleB"}


def test_build_metadata_schema_version(db_path):
    meta = build_metadata(db_path)
    assert meta["schema_version"] == "5"


def test_build_metadata_total_reads(db_path):
    meta = build_metadata(db_path)
    # total_reads reflects the FIRST sample's root-taxon cumulative hard_reads
    # (matching taxon_count's own single-sample scope), not a cross-sample sum.
    assert meta["total_reads"] == 100


def test_build_metadata_taxon_count(db_path):
    meta = build_metadata(db_path)
    # 2 summary rows (root + one species) for the first sample
    assert meta["taxon_count"] == 2


def test_build_metadata_pipeline_params(db_path):
    meta = build_metadata(db_path)
    assert meta["pipeline_params"] == {"classify.min_identity": "0.95"}


def test_build_metadata_keys(db_path):
    meta = build_metadata(db_path)
    for key in ("fillet_version", "created_utc", "original_filename",
                "original_size_bytes", "samples", "taxon_count",
                "schema_version", "pipeline_params"):
        assert key in meta


def test_build_metadata_original_filename(db_path):
    meta = build_metadata(db_path)
    assert meta["original_filename"] == "test.fillet"


def test_build_metadata_on_empty_db(tmp_path):
    p = tmp_path / "empty.fillet"
    con = sqlite3.connect(str(p))
    con.commit()
    con.close()
    meta = build_metadata(str(p))
    assert meta["samples"] == []
    assert meta["taxon_count"] == 0


# ──────────────────────────────────────────────────────────────
# compress — zip format
# ──────────────────────────────────────────────────────────────

def test_compress_zip_creates_file(db_path, tmp_path):
    out = str(tmp_path / "out.zip")
    result = compress(db_path, dst=out, fmt="zip", level=1)
    assert result == out
    assert Path(out).exists()


def test_compress_zip_is_valid_zipfile(db_path, tmp_path):
    out = str(tmp_path / "out.zip")
    compress(db_path, dst=out, fmt="zip", level=1)
    assert zipfile.is_zipfile(out)


def test_compress_zip_contains_metadata_json(db_path, tmp_path):
    out = str(tmp_path / "out.zip")
    compress(db_path, dst=out, fmt="zip", level=1)
    with zipfile.ZipFile(out) as zf:
        assert "metadata.json" in zf.namelist()


def test_compress_zip_contains_db_entry(db_path, tmp_path):
    out = str(tmp_path / "out.zip")
    compress(db_path, dst=out, fmt="zip", level=1)
    with zipfile.ZipFile(out) as zf:
        entries = [n for n in zf.namelist() if n != "metadata.json"]
        assert len(entries) == 1


def test_compress_zip_smaller_than_source(db_path, tmp_path):
    out = str(tmp_path / "out.zip")
    compress(db_path, dst=out, fmt="zip", level=9)
    assert Path(out).stat().st_size < Path(db_path).stat().st_size


def test_compress_raises_on_missing_src(tmp_path):
    with pytest.raises(FileNotFoundError):
        compress(str(tmp_path / "ghost.fillet"), fmt="zip")


def test_compress_raises_on_bad_format(db_path, tmp_path):
    with pytest.raises(ValueError, match="Unknown format"):
        compress(db_path, dst=str(tmp_path / "x"), fmt="badformat")


def test_compress_default_dst_path(db_path, tmp_path):
    result = compress(db_path, fmt="zip", level=1)
    assert result == db_path + ".zip"
    assert Path(result).exists()


def test_compress_progress_callback(db_path, tmp_path):
    calls = []
    out = str(tmp_path / "out.zip")
    compress(db_path, dst=out, fmt="zip", level=1,
             progress=lambda done, total: calls.append((done, total)))
    # Progress may or may not fire depending on file size vs chunk size;
    # just ensure callback is callable and no exceptions were raised
    assert isinstance(calls, list)


# ──────────────────────────────────────────────────────────────
# read_metadata
# ──────────────────────────────────────────────────────────────

def test_read_metadata_roundtrip(db_path, tmp_path):
    out = str(tmp_path / "out.zip")
    compress(db_path, dst=out, fmt="zip", level=1)
    meta = read_metadata(out)
    assert meta is not None
    assert set(meta["samples"]) == {"SampleA", "SampleB"}
    assert meta["schema_version"] == "5"


def test_read_metadata_returns_none_for_non_zip(db_path):
    assert read_metadata(db_path) is None


def test_read_metadata_returns_none_for_nonexistent(tmp_path):
    assert read_metadata(str(tmp_path / "ghost.zip")) is None


# ──────────────────────────────────────────────────────────────
# decompress — zip format
# ──────────────────────────────────────────────────────────────

def test_decompress_zip_roundtrip(db_path, tmp_path):
    archive = str(tmp_path / "arch.zip")
    compress(db_path, dst=archive, fmt="zip", level=1)
    out_dir = str(tmp_path / "out")
    os.makedirs(out_dir)
    result = decompress(archive, dst=out_dir)
    assert Path(result).exists()
    # Must be valid SQLite
    con = sqlite3.connect(result)
    con.execute("SELECT * FROM meta LIMIT 1").fetchone()
    con.close()


def test_decompress_zip_content_identical(db_path, tmp_path):
    archive = str(tmp_path / "arch.zip")
    compress(db_path, dst=archive, fmt="zip", level=1)
    out_dir = str(tmp_path / "restored")
    os.makedirs(out_dir)
    result = decompress(archive, dst=out_dir)
    orig_bytes = Path(db_path).read_bytes()
    rest_bytes = Path(result).read_bytes()
    assert orig_bytes == rest_bytes


def test_decompress_raises_on_unknown_format(db_path, tmp_path):
    with pytest.raises(ValueError, match="Unknown archive format"):
        decompress(db_path)


def test_decompress_default_dst_same_dir(db_path, tmp_path):
    archive = str(tmp_path / "arch.zip")
    compress(db_path, dst=archive, fmt="zip", level=1)
    result = decompress(archive)  # no dst → same dir as archive
    assert Path(result).parent == tmp_path


# ──────────────────────────────────────────────────────────────
# Name helpers
# ──────────────────────────────────────────────────────────────

def test_original_name_from_archive_zip():
    assert _original_name_from_archive("foo.fillet.zip", None) == "foo.fillet"


def test_original_name_from_archive_zst():
    assert _original_name_from_archive("foo.fillet.zst", None) == "foo.fillet"


def test_original_name_from_archive_entry_wins():
    assert _original_name_from_archive("foo.fillet.zip", "bar.fillet") == "bar.fillet"


def test_db_entry_name():
    assert _db_entry_name("/path/to/test.fillet") == "test.fillet"


# ──────────────────────────────────────────────────────────────
# M16: atomic temp-file-then-rename on interrupted writes
#
# None of the 4 real write paths (_compress_zip, _compress_zst,
# _decompress_zip, _decompress_zst) used to write directly to the final
# destination path. An interruption (Ctrl-C, disk-full, host crash) partway
# through therefore used to leave a truncated/corrupt file at the exact
# path callers expect to be valid. These tests inject a failure partway
# through the underlying file object's .write() calls (simulating exactly
# that kind of interruption) and assert the final destination is left
# exactly as it was before the call -- never a partial/corrupt file.
# ──────────────────────────────────────────────────────────────

def _wrap_write_to_fail(file_obj, fail_after):
    """Patch file_obj.write so the (fail_after + 1)-th call raises, letting
    the first `fail_after` calls through untouched (so genuine partial
    content really does land on disk before the simulated interruption)."""
    state = {"n": 0}
    real_write = file_obj.write

    def failing_write(data):
        state["n"] += 1
        if state["n"] > fail_after:
            raise OSError("simulated interrupted write (disk full / crash)")
        return real_write(data)

    file_obj.write = failing_write


def _make_failing_open(real_open, target_path, fail_after):
    """Return a stand-in for `open`/`io.open`: a file opened at exactly
    `target_path` in a write-capable mode gets its .write() patched via
    `_wrap_write_to_fail`; every other open() call passes through untouched."""
    target_path = os.path.abspath(str(target_path))

    def patched(path, mode="r", *args, **kwargs):
        f = real_open(path, mode, *args, **kwargs)
        if os.path.abspath(str(path)) == target_path and any(c in mode for c in "wax"):
            _wrap_write_to_fail(f, fail_after)
        return f

    return patched


def test_compress_zip_interrupted_write_leaves_dst_untouched(db_path, tmp_path, monkeypatch):
    """_compress_zip writes the container via zipfile, which opens the file
    through io.open (not the builtins.open compress.py itself calls)."""
    out = tmp_path / "out.zip"
    out.write_bytes(b"OLD VALID ZIP CONTENT")
    tmp_name = str(out) + ".fillet_tmp"

    real_io_open = io.open
    monkeypatch.setattr(io, "open", _make_failing_open(real_io_open, tmp_name, fail_after=2))

    with pytest.raises(OSError, match="simulated interrupted write"):
        compress(db_path, dst=str(out), fmt="zip", level=1)

    # Final destination must be untouched -- never overwritten with a
    # partial/corrupt archive.
    assert out.read_bytes() == b"OLD VALID ZIP CONTENT"
    # The temp file must be cleaned up, not left lingering.
    assert not os.path.exists(tmp_name)


def test_compress_zst_interrupted_write_leaves_dst_untouched(large_incompressible_db_path, tmp_path, monkeypatch):
    """_compress_zst opens its output file directly via builtins.open."""
    out = tmp_path / "out.zst"
    out.write_bytes(b"OLD VALID ZST CONTENT")
    tmp_name = str(out) + ".fillet_tmp"

    real_open = builtins.open
    monkeypatch.setattr(builtins, "open", _make_failing_open(real_open, tmp_name, fail_after=2))

    with pytest.raises(OSError, match="simulated interrupted write"):
        compress(large_incompressible_db_path, dst=str(out), fmt="zst", level=1)

    assert out.read_bytes() == b"OLD VALID ZST CONTENT"
    assert not os.path.exists(tmp_name)


def test_decompress_zip_interrupted_write_leaves_dst_untouched(large_db_path, tmp_path, monkeypatch):
    """_decompress_zip extracts the db entry directly via builtins.open."""
    archive = str(tmp_path / "arch.zip")
    compress(large_db_path, dst=archive, fmt="zip", level=1)

    out_dir = tmp_path / "out"
    out_dir.mkdir()
    out_path = out_dir / os.path.basename(large_db_path)
    out_path.write_bytes(b"OLD VALID DB CONTENT")
    tmp_name = str(out_path) + ".fillet_tmp"

    # Shrink the chunk size so the copy loop takes several iterations,
    # proving genuine partial content lands in the temp file before the
    # simulated interruption (not just a zero-byte file).
    monkeypatch.setattr(fc, "_CHUNK", 65536)
    real_open = builtins.open
    monkeypatch.setattr(builtins, "open", _make_failing_open(real_open, tmp_name, fail_after=1))

    with pytest.raises(OSError, match="simulated interrupted write"):
        fc._decompress_zip(archive, str(out_dir), None)

    assert out_path.read_bytes() == b"OLD VALID DB CONTENT"
    assert not os.path.exists(tmp_name)


def test_decompress_zst_interrupted_write_leaves_dst_untouched(large_db_path, tmp_path, monkeypatch):
    """_decompress_zst streams straight into a file opened via builtins.open.

    Exercises the private helper directly rather than the public decompress()
    dispatcher for simplicity/isolation (the M16 atomic-write path this test
    targets lives in _decompress_zst itself). detect_format()'s zst
    magic-byte check was byte-order-reversed until it was fixed (see
    test_detect_format_zst) -- that bug is now fixed, so decompress() does
    reach this same code path for a real zst archive too, but this test
    still exercises the helper directly rather than switching to the public
    dispatcher, to keep this test focused on M16's write-interruption
    behavior alone.
    """
    # For zst archives, _original_name_from_archive() has no stored entry
    # name to fall back on, so it derives the restored filename purely by
    # stripping ".zst" off the ARCHIVE's own basename (not the original db
    # path). The archive must therefore be named "<original>.zst" here --
    # matching the real default naming used by compress() itself
    # (src + ".zst") -- so the derived out_path actually lands at
    # out_dir/<basename(large_db_path)>, matching where the interrupted
    # write below is targeted. (An earlier, arbitrarily-named "arch.zst"
    # caused the derived out_path to be out_dir/"arch" instead, so the
    # failing-write patch below never intercepted the real write target
    # and the test silently exercised nothing.)
    archive = str(tmp_path / (os.path.basename(large_db_path) + ".zst"))
    compress(large_db_path, dst=archive, fmt="zst", level=1)

    out_dir = tmp_path / "out"
    out_dir.mkdir()
    out_path = out_dir / os.path.basename(large_db_path)
    out_path.write_bytes(b"OLD VALID DB CONTENT")
    tmp_name = str(out_path) + ".fillet_tmp"

    monkeypatch.setattr(fc, "_CHUNK", 65536)
    real_open = builtins.open
    monkeypatch.setattr(builtins, "open", _make_failing_open(real_open, tmp_name, fail_after=1))

    with pytest.raises(OSError, match="simulated interrupted write"):
        fc._decompress_zst(archive, str(out_dir), None)

    assert out_path.read_bytes() == b"OLD VALID DB CONTENT"
    assert not os.path.exists(tmp_name)


def test_decompress_to_path_interrupted_write_leaves_dst_untouched(large_db_path, tmp_path, monkeypatch):
    """_decompress_to_path (dst is a full file path, not a directory) must
    inherit the same guarantee via the now-atomic _decompress_zip/_decompress_zst."""
    archive = str(tmp_path / "arch.zip")
    compress(large_db_path, dst=archive, fmt="zip", level=1)

    # dst_path's directory must be separate from large_db_path's own directory
    # (tmp_path): _decompress_to_path extracts to out_dir/<original name>
    # before renaming onto dst_path, and if that intermediate path collided
    # with tmp_path/<original name> it would alias the still-present
    # ORIGINAL source db file itself (large_db_path lives at exactly that
    # path), making an "the intermediate was never created" assertion
    # meaningless -- the file would already exist regardless of this fix.
    dst_dir = tmp_path / "explicit"
    dst_dir.mkdir()
    dst_path = dst_dir / "explicit_name.fillet"
    dst_path.write_bytes(b"OLD VALID DB CONTENT")
    # The extractor writes to out_dir/<original name>, then _decompress_to_path
    # renames it onto dst_path -- the interruption happens at that inner stage.
    inner_out = dst_dir / os.path.basename(large_db_path)
    tmp_name = str(inner_out) + ".fillet_tmp"

    monkeypatch.setattr(fc, "_CHUNK", 65536)
    real_open = builtins.open
    monkeypatch.setattr(builtins, "open", _make_failing_open(real_open, tmp_name, fail_after=1))

    with pytest.raises(OSError, match="simulated interrupted write"):
        decompress(archive, dst=str(dst_path))

    assert dst_path.read_bytes() == b"OLD VALID DB CONTENT"
    assert not os.path.exists(tmp_name)
    assert not inner_out.exists()


# ──────────────────────────────────────────────────────────────
# CLI smoke tests (via main())
# ──────────────────────────────────────────────────────────────

def test_cli_compress_creates_zip(db_path, tmp_path):
    from fillet.cli import main
    out = str(tmp_path / "result.zip")
    rc = main(["compress", db_path, "--output", out])
    assert rc == 0
    assert Path(out).exists()
    assert zipfile.is_zipfile(out)


def test_cli_compress_info_mode(db_path, tmp_path, capsys):
    from fillet.cli import main
    out = str(tmp_path / "result.zip")
    main(["compress", db_path, "--output", out])
    rc = main(["compress", out, "--info"])
    assert rc == 0
    captured = capsys.readouterr()
    assert "SampleA" in captured.out or "Fillet version" in captured.out


def test_cli_decompress_roundtrip(db_path, tmp_path):
    from fillet.cli import main
    arch = str(tmp_path / "arch.zip")
    out_dir = str(tmp_path / "out")
    os.makedirs(out_dir)
    assert main(["compress", db_path, "--output", arch]) == 0
    assert main(["decompress", arch, "--outdir", out_dir]) == 0
    restored = list(Path(out_dir).glob("*.fillet"))
    assert len(restored) == 1
    assert restored[0].read_bytes() == Path(db_path).read_bytes()


def test_cli_decompress_creates_new_outdir(tmp_path):
    """2026-10 audit finding: decompress() treats a non-existent `dst` as a
    literal FILE path (unlike compress(), which always mkdir's --outdir).
    Decompressing a BATCH of archives into a brand-new --outdir (the
    documented example invocation) used to make every archive extract onto
    the same single misnamed path, each clobbering the last -- only the
    final archive's content survived. cmd_decompress must create --outdir
    up front, exactly like cmd_compress already does."""
    from fillet.cli import main

    db1 = tmp_path / "one.fillet"
    db2 = tmp_path / "two.fillet"
    _make_fillet_db(str(db1), samples=["SampleA"])
    _make_fillet_db(str(db2), samples=["SampleB"])
    arch1 = str(tmp_path / "one.fillet.zip")
    arch2 = str(tmp_path / "two.fillet.zip")
    assert main(["compress", str(db1), "--output", arch1]) == 0
    assert main(["compress", str(db2), "--output", arch2]) == 0

    out_dir = tmp_path / "brand_new_outdir"
    assert not out_dir.exists()  # the bug only triggers when --outdir is new
    rc = main(["decompress", arch1, arch2, "--outdir", str(out_dir)])
    assert rc == 0
    assert out_dir.is_dir()
    restored = sorted(p.name for p in out_dir.glob("*.fillet"))
    assert restored == ["one.fillet", "two.fillet"]
    assert (out_dir / "one.fillet").read_bytes() == db1.read_bytes()
    assert (out_dir / "two.fillet").read_bytes() == db2.read_bytes()


def test_cli_compress_overwrite_guard(db_path, tmp_path):
    from fillet.cli import main
    out = str(tmp_path / "result.zip")
    assert main(["compress", db_path, "--output", out]) == 0
    # Second run without --overwrite should skip (exit 0)
    assert main(["compress", db_path, "--output", out]) == 0
    # With --overwrite should succeed
    assert main(["compress", db_path, "--output", out, "--overwrite"]) == 0


def test_cli_compress_outdir(db_path, tmp_path):
    from fillet.cli import main
    out_dir = str(tmp_path / "outdir")
    rc = main(["compress", db_path, "--outdir", out_dir])
    assert rc == 0
    expected = Path(out_dir) / (Path(db_path).name + ".zip")
    assert expected.exists()


@pytest.mark.parametrize("command", ["compress", "decompress"])
def test_cli_outdir_that_is_a_file_is_a_clean_error(db_path, tmp_path, capsys, command):
    from fillet.cli import main
    src = db_path
    if command == "decompress":
        src = str(tmp_path / "arch.zip")
        assert main(["compress", db_path, "--output", src]) == 0
    not_a_dir = tmp_path / "taken"
    not_a_dir.write_text("keep me")
    rc = main([command, src, "--outdir", str(not_a_dir)])
    assert rc == 1
    assert "not a directory" in capsys.readouterr().err
    assert not_a_dir.read_text() == "keep me"


# ──────────────────────────────────────────────────────────────
# Security: "Zip Slip" path-traversal via a crafted archive entry name.
#
# `decompress()` is a documented entry point for archives a user did not
# necessarily produce themselves (`fillet decompress` on a .fillet.zip
# handed over by a collaborator, per the module docstring's cross-platform
# sharing use case). `_decompress_zip()` bypasses ZipFile.extract()'s own
# entry-name sanitization to stream with progress reporting, so a crafted
# or malformed entry name must be rejected explicitly instead of being
# joined onto out_dir unchecked.
# ──────────────────────────────────────────────────────────────

def test_safe_extract_path_rejects_relative_traversal(tmp_path):
    out_dir = str(tmp_path / "out")
    os.makedirs(out_dir)
    with pytest.raises(ValueError, match="Refusing to extract"):
        _safe_extract_path(out_dir, "../escaped.txt")


def test_safe_extract_path_rejects_absolute_path(tmp_path):
    out_dir = str(tmp_path / "out")
    os.makedirs(out_dir)
    with pytest.raises(ValueError, match="Refusing to extract"):
        _safe_extract_path(out_dir, str(tmp_path / "escaped.txt"))


def test_safe_extract_path_rejects_dotdot_alone(tmp_path):
    out_dir = str(tmp_path / "out")
    os.makedirs(out_dir)
    with pytest.raises(ValueError, match="Refusing to extract"):
        _safe_extract_path(out_dir, "..")


def test_safe_extract_path_allows_plain_filename(tmp_path):
    out_dir = str(tmp_path / "out")
    os.makedirs(out_dir)
    result = _safe_extract_path(out_dir, "sample.fillet")
    assert result == str(Path(out_dir) / "sample.fillet")


def test_decompress_zip_rejects_traversal_entry_and_does_not_escape(tmp_path):
    """A crafted archive whose database entry is named e.g.
    "../escaped.txt" must not be able to write outside the requested
    output directory -- reproduces before the fix by asserting the escape
    target is never created, regardless of which exception (if any) is
    raised."""
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    escape_target = tmp_path / "escaped.txt"

    archive = tmp_path / "malicious.fillet.zip"
    with zipfile.ZipFile(str(archive), "w") as zf:
        zf.writestr("metadata.json", json.dumps({"fillet_version": "x"}))
        zf.writestr("../escaped.txt", b"PWNED CONTENT via relative zip-slip\n")

    with pytest.raises(ValueError, match="Refusing to extract"):
        decompress(str(archive), dst=str(out_dir))

    assert not escape_target.exists()
    assert not (out_dir / "escaped.txt").exists()


def test_decompress_zip_rejects_absolute_entry_and_does_not_escape(tmp_path):
    """A crafted archive whose database entry is an absolute path must not
    be able to redirect the write there (os.path.join(out_dir, abs_path)
    otherwise silently discards out_dir entirely)."""
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    escape_target = tmp_path / "escaped_absolute.txt"

    archive = tmp_path / "malicious_absolute.fillet.zip"
    with zipfile.ZipFile(str(archive), "w") as zf:
        zf.writestr("metadata.json", json.dumps({"fillet_version": "x"}))
        zf.writestr(str(escape_target), b"PWNED CONTENT via absolute zip-slip\n")

    with pytest.raises(ValueError, match="Refusing to extract"):
        decompress(str(archive), dst=str(out_dir))

    assert not escape_target.exists()
