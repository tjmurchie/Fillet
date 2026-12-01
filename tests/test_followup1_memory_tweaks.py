"""Follow-up 1: page-cache tweaks (release the Kraken database after screening, optional pre-warm of the LAST database),
the launch warnings about an alignment database that does not fit in memory, and the 'unmerged mates' wording.

Nothing here touches classification. Every probe (fincore, /proc/mounts, /proc/meminfo, posix_fadvise) is replaced."""
from __future__ import annotations

import contextlib
import io
import os
import sys
import threading
from types import SimpleNamespace
from unittest import mock

import pytest

from fillet import dbcache
from fillet.wizard import issues as wissues
from fillet.wizard import preflight, readiness
from fillet.wizard.state import WizardState

GB = 1024 ** 3


def _real(path) -> str:
    return os.path.realpath(str(path))


def _mounts(path, fstype="nfs4") -> str:
    return "srv:/export %s %s rw,relatime 0 0\n/dev/sda1 / xfs rw 0 0\n" % (_real(path), fstype)


def _make_last_db(folder, name="batch_shared", sizes=None):
    sizes = sizes or {".suf": 3000, ".bck": 2000, ".tis": 1000, ".des": 500, ".sds": 400, ".ssp": 300, ".prj": 200}
    folder.mkdir(parents=True, exist_ok=True)
    paths = []
    for suffix, size in sizes.items():
        p = folder / (name + suffix)
        p.write_bytes(bytes(size))
        paths.append(str(p))
    return str(folder / name), paths


def _fincore(resident_by_name):
    """A fake fincore runner: the resident bytes of the file named on the command line."""
    def run(cmd):
        return "%d\n" % resident_by_name(os.path.basename(cmd[-1]))
    return run


# ------------------------------------------------------------------------------------ fadvise helper

def test_fadvise_dontneed_runs_on_a_real_file_without_error(tmp_path):
    p = tmp_path / "f.bin"
    p.write_bytes(b"x" * 4096)
    result = dbcache.fadvise_dontneed(str(p))
    assert result is (hasattr(os, "posix_fadvise"))


def test_fadvise_dontneed_is_called_with_dontneed_on_the_whole_file(tmp_path, monkeypatch):
    p = tmp_path / "f.bin"
    p.write_bytes(b"x" * 4096)
    calls = []
    monkeypatch.setattr(os, "posix_fadvise", lambda fd, off, ln, adv: calls.append((off, ln, adv)), raising=False)
    monkeypatch.setattr(os, "POSIX_FADV_DONTNEED", 4, raising=False)
    assert dbcache.fadvise_dontneed(str(p)) is True
    assert calls == [(0, 0, 4)]


def test_fadvise_dontneed_never_raises(tmp_path, monkeypatch):
    p = tmp_path / "f.bin"
    p.write_bytes(b"x")
    assert dbcache.fadvise_dontneed(str(tmp_path / "missing")) is False

    def boom(*a):
        raise OSError("unsupported file system")

    monkeypatch.setattr(os, "posix_fadvise", boom, raising=False)
    assert dbcache.fadvise_dontneed(str(p)) is False
    monkeypatch.delattr(os, "posix_fadvise")                       # a platform without posix_fadvise
    assert dbcache.fadvise_dontneed(str(p)) is False


# ------------------------------------------------------------------------------------ Kraken release

def _kraken_dir(tmp_path, names):
    d = tmp_path / "kdb"
    d.mkdir()
    for n in names:
        (d / n).write_bytes(b"k" * 100)
    return str(d)


def test_kraken_db_files_krakenuniq_and_kraken2(tmp_path):
    ku = _kraken_dir(tmp_path, ["database.kdb", "database.idx", "database.kdb.counts", "taxDB", "other.txt"])
    got = [os.path.basename(p) for p in dbcache.kraken_db_files(ku, "krakenuniq")]
    assert got == ["database.kdb", "database.idx", "database.kdb.counts", "taxDB"]
    k2 = tmp_path / "k2"
    k2.mkdir()
    for n in ("hash.k2d", "opts.k2d", "taxo.k2d"):
        (k2 / n).write_bytes(b"1")
    assert [os.path.basename(p) for p in dbcache.kraken_db_files(str(k2), "kraken2")] == ["hash.k2d", "opts.k2d", "taxo.k2d"]
    assert len(dbcache.kraken_db_files(str(k2), "auto")) == 3         # auto looks for both layouts


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="Linux only")
def test_release_kraken_db_advises_every_file_and_logs_one_line_with_numbers(tmp_path, monkeypatch):
    d = _kraken_dir(tmp_path, ["database.kdb", "database.idx", "taxDB"])
    advised = []
    monkeypatch.setattr(dbcache, "fadvise_dontneed", lambda p: advised.append(os.path.basename(p)) or True)
    lines = []
    # fincore is asked once per file before the advice (3 x 2 GB = 6 GB resident) and once per file after it (nothing)
    calls = {"n": 0}

    def runner2(cmd):
        calls["n"] += 1
        return "%d\n" % (2 * GB if calls["n"] <= 3 else 0)

    assert dbcache.release_kraken_db(d, "krakenuniq", log=lines.append, runner=runner2) is True
    assert advised == ["database.kdb", "database.idx", "taxDB"]
    assert lines == ["Released Kraken database pages from the page cache (6.0 GB resident before, 0.0 after)"]


def test_release_kraken_db_without_fincore_logs_the_line_without_numbers(tmp_path, monkeypatch):
    d = _kraken_dir(tmp_path, ["database.kdb"])
    monkeypatch.setattr(dbcache, "fadvise_dontneed", lambda p: True)
    monkeypatch.setattr(dbcache.sys, "platform", "linux")

    def no_fincore(cmd):
        raise FileNotFoundError("fincore")

    lines = []
    assert dbcache.release_kraken_db(d, "auto", log=lines.append, runner=no_fincore) is True
    assert lines == ["Released Kraken database pages from the page cache"]


def test_release_kraken_db_is_a_noop_off_linux_and_for_missing_folders(tmp_path, monkeypatch):
    d = _kraken_dir(tmp_path, ["database.kdb"])
    called = []
    monkeypatch.setattr(dbcache, "fadvise_dontneed", lambda p: called.append(p) or True)
    monkeypatch.setattr(dbcache.sys, "platform", "darwin")
    lines = []
    assert dbcache.release_kraken_db(d, "auto", log=lines.append) is False
    assert called == [] and lines == []
    monkeypatch.setattr(dbcache.sys, "platform", "linux")
    assert dbcache.release_kraken_db(str(tmp_path / "nope"), "auto", log=lines.append) is False
    assert dbcache.release_kraken_db(None, "auto", log=lines.append) is False
    assert lines == []


def test_release_kraken_db_never_fails_the_run(tmp_path, monkeypatch):
    d = _kraken_dir(tmp_path, ["database.kdb"])
    monkeypatch.setattr(dbcache.sys, "platform", "linux")

    def boom(p):
        raise RuntimeError("kernel said no")

    monkeypatch.setattr(dbcache, "fadvise_dontneed", boom)
    assert dbcache.release_kraken_db(d, "auto", log=lambda t: None) is False

    def bad_log(t):
        raise ValueError("log closed")

    monkeypatch.setattr(dbcache, "fadvise_dontneed", lambda p: True)
    assert dbcache.release_kraken_db(d, "auto", log=bad_log, runner=lambda c: "0\n") is True      # a failing logger is swallowed


def test_fadvise_unsupported_everywhere_means_no_log_line(tmp_path, monkeypatch):
    d = _kraken_dir(tmp_path, ["database.kdb"])
    monkeypatch.setattr(dbcache.sys, "platform", "linux")
    monkeypatch.setattr(dbcache, "fadvise_dontneed", lambda p: False)
    lines = []
    assert dbcache.release_kraken_db(d, "auto", log=lines.append, runner=lambda c: "0\n") is False
    assert lines == []


# ------------------------------------------------------------------------------------ opt-out flag and config key

def _parse(command, *extra):
    from fillet import cli
    parser = cli.build_parser()
    base = {"batch": ["batch", "--metadata", "m.tsv", "--outdir", "o", "--nodes", "n"],
            "metagenome": ["metagenome", "--sample-id", "s", "--outdir", "o", "--nodes", "n", "--query", "q.fa"]}[command]
    return parser.parse_args(base + list(extra))


@pytest.mark.parametrize("command", ["batch", "metagenome"])
def test_flags_exist_with_the_right_defaults(command):
    ns = _parse(command)
    assert ns.keep_kraken_cached is False and ns.prewarm_last_db is None
    ns = _parse(command, "--keep-kraken-cached", "--prewarm-last-db", "auto")
    assert ns.keep_kraken_cached is True and ns.prewarm_last_db == "auto"
    with pytest.raises(SystemExit):
        _parse(command, "--prewarm-last-db", "maybe")


def _rt(ns):
    from fillet import cli
    return cli._runtime_cache_settings(ns)


def test_runtime_defaults_release_on_prewarm_off():
    assert _rt(SimpleNamespace()) == (True, "off")
    assert _rt(_parse("batch")) == (True, "off")


def test_keep_flag_switches_the_release_off_and_prewarm_flag_wins_over_the_config(tmp_path):
    cfg = tmp_path / "c.toml"
    cfg.write_text('[runtime]\nprewarm_last_db = "on"\n')
    ns = _parse("batch", "--keep-kraken-cached", "--prewarm-last-db", "off")
    ns.config = str(cfg)
    assert _rt(ns) == (False, "off")
    ns = _parse("batch")
    ns.config = str(cfg)
    assert _rt(ns) == (True, "on")           # no flag: the config key applies


def test_config_key_release_false_and_bad_values_are_safe(tmp_path):
    cfg = tmp_path / "c.toml"
    cfg.write_text('[runtime]\nrelease_kraken_cache = false\nprewarm_last_db = "auto"\n')
    ns = _parse("metagenome")
    ns.config = str(cfg)
    assert _rt(ns) == (False, "auto")
    cfg.write_text('[runtime]\nrelease_kraken_cache = "yes"\nprewarm_last_db = "sometimes"\n')
    assert _rt(ns) == (True, "off")
    ns.config = str(tmp_path / "missing.toml")
    assert _rt(ns) == (True, "off")          # an unreadable config never breaks the tweak


def test_shipped_default_config_has_the_runtime_section():
    from fillet.config import default_config
    sec = default_config()["runtime"]
    assert sec == {"release_kraken_cache": True, "prewarm_last_db": "off"}


@pytest.mark.parametrize("command,entry", [("batch", "run_batch_pipeline"), ("metagenome", "run_pipeline")])
def test_commands_pass_the_settings_to_the_pipeline(command, entry, tmp_path):
    import fillet.batch
    import fillet.cli
    import fillet.metagenome
    seen = {}

    def fake(*a, **k):
        seen.update(k)
        return {}

    argv = {"batch": ["batch", "--metadata", "/nonexistent/m.tsv", "--outdir", "/nonexistent/o", "--nodes", "/nonexistent/n.dmp", "--yes"],
            "metagenome": ["metagenome", "--sample-id", "s1", "--outdir", "/nonexistent/o", "--nodes", "/nonexistent/n.dmp",
                           "--query", "/nonexistent/q.fa", "--yes"]}[command]
    with contextlib.ExitStack() as stack:
        stack.enter_context(mock.patch.object(fillet.batch, "run_batch_pipeline", fake if entry == "run_batch_pipeline" else mock.DEFAULT))
        stack.enter_context(mock.patch.object(fillet.batch, "run_pipeline", fake if entry == "run_pipeline" else mock.DEFAULT))
        stack.enter_context(mock.patch.object(fillet.metagenome, "write_output_readme", lambda *a, **k: None))
        stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
        stack.enter_context(contextlib.redirect_stderr(io.StringIO()))
        fillet.cli.main(argv)
        assert seen["release_kraken_cache"] is True and seen["prewarm_last_db"] == "off"
        seen.clear()
        fillet.cli.main(argv + ["--keep-kraken-cached", "--prewarm-last-db", "on"])
        assert seen["release_kraken_cache"] is False and seen["prewarm_last_db"] == "on"


# ------------------------------------------------------------------------------------ network file systems

@pytest.mark.parametrize("fstype", ["nfs", "nfs4", "cifs", "lustre", "gpfs", "beegfs"])
def test_network_fs_types_are_detected(tmp_path, fstype):
    f = tmp_path / "db" / "x.suf"
    f.parent.mkdir()
    f.write_bytes(b"1")
    assert dbcache.network_fs_type(str(f), _mounts(tmp_path, fstype)) == fstype


def test_local_file_systems_and_longest_mount_win(tmp_path):
    f = tmp_path / "db" / "x.suf"
    f.parent.mkdir()
    f.write_bytes(b"1")
    assert dbcache.network_fs_type(str(f), "/dev/sda1 / xfs rw 0 0\n") is None
    assert dbcache.network_fs_type(str(f), "/dev/sda1 / ext4 rw 0 0\n%s %s tmpfs rw 0 0\n" % ("srv:/e /", "")) is None
    # a local mount nested INSIDE a network mount is judged by the nested (longest) mount
    nested = "srv:/x %s nfs4 rw 0 0\n/dev/nvme0 %s xfs rw 0 0\n" % (_real(tmp_path), _real(tmp_path / "db"))
    assert dbcache.network_fs_type(str(f), nested) is None
    outer_only = "srv:/x %s nfs4 rw 0 0\n/dev/nvme0 %s xfs rw 0 0\n" % (_real(tmp_path), _real(tmp_path / "other"))
    assert dbcache.network_fs_type(str(f), outer_only) == "nfs4"


def test_network_fs_detection_never_raises(tmp_path):
    assert dbcache.network_fs_type(str(tmp_path / "x"), "garbage line\n\n") is None
    assert dbcache.network_fs_type(str(tmp_path / "x"), None) in (None, "nfs", "nfs4", "cifs", "lustre", "gpfs", "beegfs", "smb3", "smbfs")


def test_mount_point_with_an_escaped_space_is_read(tmp_path):
    folder = tmp_path / "my data"
    folder.mkdir()
    f = folder / "x.suf"
    f.write_bytes(b"1")
    text = "srv:/x %s nfs rw 0 0\n" % _real(folder).replace(" ", "\\040")
    assert dbcache.network_fs_type(str(f), text) == "nfs"


# ------------------------------------------------------------------------------------ pre-warm

def test_last_db_files_lists_the_existing_index_files_once(tmp_path):
    prefix, paths = _make_last_db(tmp_path / "db")
    got = dbcache.last_db_files(prefix)
    assert sorted(got) == sorted(paths)
    assert len(got) == len(set(got))
    assert dbcache.last_db_files(str(tmp_path / "db" / "nothing")) == []


def test_last_db_files_falls_back_to_chunk_files(tmp_path):
    d = tmp_path / "chunks"
    d.mkdir()
    for n in ("batch_shared.c1.suf", "batch_shared.c1.bck", "batch_shared.c2.suf", "unrelated.suf"):
        (d / n).write_bytes(b"1")
    got = sorted(os.path.basename(p) for p in dbcache.last_db_files(str(d / "batch_shared")))
    assert got == ["batch_shared.c1.bck", "batch_shared.c1.suf", "batch_shared.c2.suf"]


def test_prewarm_reads_every_byte_and_reports_progress(tmp_path):
    _prefix, files = _make_last_db(tmp_path / "db", sizes={".suf": 10_000, ".bck": 5_000, ".tis": 1})
    total = sum(os.path.getsize(f) for f in files)
    ticks = iter(range(0, 10 ** 6, 100))
    lines = []
    seen = []
    real_open = open

    def spy_open(path, mode="r", *a, **k):
        fh = real_open(path, mode, *a, **k)
        seen.append(str(path))
        return fh

    with mock.patch("builtins.open", spy_open):
        done = dbcache.prewarm_last_db(files, lines.append, chunk=1024, report_seconds=60.0, clock=lambda: float(next(ticks)))
    assert done == total
    assert sorted(seen) == sorted(files)
    progress = [t for t in lines if t.startswith("Pre-warming LAST database: ")]
    assert len(progress) >= 2 and "GB" in progress[0] and " of " in progress[0]
    assert progress[-1].endswith("(finished)")


def test_prewarm_uses_large_reads_by_default():
    assert dbcache.PREWARM_CHUNK == 64 * 1024 * 1024
    assert dbcache.PREWARM_REPORT_SECONDS == 60.0


def test_prewarm_can_be_interrupted_cleanly(tmp_path):
    _prefix, files = _make_last_db(tmp_path / "db", sizes={".suf": 50_000, ".bck": 50_000})
    stop = threading.Event()
    stop.set()
    lines = []
    assert dbcache.prewarm_last_db(files, lines.append, stop, chunk=1024) == 0
    assert not any("finished" in t for t in lines)


def test_prewarm_thread_runs_and_stops(tmp_path):
    _prefix, files = _make_last_db(tmp_path / "db", sizes={".suf": 20_000})
    lines = []
    thread = dbcache.PrewarmThread(files, lines.append, chunk=1024).start()
    thread.join(10)
    assert thread.bytes_read == 20_000
    thread.stop()                                                 # stopping a finished thread is harmless
    assert lines[-1].endswith("(finished)")


def test_prewarm_never_raises(tmp_path):
    lines = []
    assert dbcache.prewarm_last_db([str(tmp_path / "missing.suf")], lines.append) == 0
    assert any(t.startswith("Warning: pre-warm skipped") for t in lines)

    def bad_log(t):
        raise ValueError("closed")

    _prefix, files = _make_last_db(tmp_path / "db", sizes={".suf": 100})
    assert dbcache.prewarm_last_db(files, bad_log, chunk=10) == 100      # a failing logger changes nothing


def test_prewarm_survives_a_read_error(tmp_path):
    _prefix, files = _make_last_db(tmp_path / "db", sizes={".suf": 100})

    class Broken:
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def fileno(self):
            return 0

        def read(self, n):
            raise OSError("stale NFS handle")

    lines = []
    with mock.patch("builtins.open", lambda *a, **k: Broken()):
        assert dbcache.prewarm_last_db(files, lines.append) == 0
    assert any("stopped reading" in t for t in lines)


# ------------------------------------------------------------------------------------ auto mode

def test_auto_is_off_on_local_storage(tmp_path):
    _prefix, files = _make_last_db(tmp_path / "db")
    go, reason = dbcache.decide_prewarm("auto", files, mounts_text="/dev/sda1 / xfs rw 0 0\n", runner=_fincore(lambda n: 0))
    assert go is False and "not on a network file system" in reason


def test_auto_is_on_for_a_cold_database_on_nfs(tmp_path):
    _prefix, files = _make_last_db(tmp_path / "db")
    go, reason = dbcache.decide_prewarm("auto", files, mounts_text=_mounts(tmp_path), runner=_fincore(lambda n: 0))
    assert go is True and "nfs4" in reason


def test_auto_threshold_is_ninety_percent_resident(tmp_path):
    _prefix, files = _make_last_db(tmp_path / "db", sizes={".suf": 1000})
    mounts = _mounts(tmp_path)
    assert dbcache.decide_prewarm("auto", files, mounts, _fincore(lambda n: 899))[0] is True
    go, reason = dbcache.decide_prewarm("auto", files, mounts, _fincore(lambda n: 900))
    assert go is False and "already 90% resident" in reason
    assert dbcache.decide_prewarm("auto", files, mounts, _fincore(lambda n: 1000))[0] is False


def test_auto_without_fincore_assumes_cold_on_nfs(tmp_path):
    _prefix, files = _make_last_db(tmp_path / "db")

    def none(cmd):
        raise FileNotFoundError

    assert dbcache.decide_prewarm("auto", files, _mounts(tmp_path), none)[0] is True


def test_on_and_off_and_missing_files(tmp_path):
    _prefix, files = _make_last_db(tmp_path / "db")
    assert dbcache.decide_prewarm("on", files, "/dev/sda1 / xfs rw 0 0\n")[0] is True
    assert dbcache.decide_prewarm("off", files)[0] is False
    assert dbcache.decide_prewarm("", files)[0] is False
    assert dbcache.decide_prewarm("on", [])[0] is False


def test_start_prewarm_off_does_nothing_and_on_starts_a_thread(tmp_path):
    prefix, _files = _make_last_db(tmp_path / "db", sizes={".suf": 5000})
    lines = []
    assert dbcache.start_prewarm("off", prefix, lines.append) is None
    assert lines == []
    thread = dbcache.start_prewarm("on", prefix, lines.append, chunk=1024)
    assert thread is not None
    thread.join(10)
    assert thread.bytes_read == 5000
    assert lines[0].startswith("Pre-warming LAST database in the background")
    # auto on a local disk logs the reason once and starts nothing
    lines.clear()
    with mock.patch.object(dbcache, "network_fs_type", lambda p, m=None: None):
        assert dbcache.start_prewarm("auto", prefix, lines.append) is None
    assert lines == ["LAST database pre-warm skipped (auto: the database is not on a network file system)"]


def test_start_prewarm_never_raises(tmp_path):
    assert dbcache.start_prewarm("on", None) is None
    assert dbcache.start_prewarm("on", str(tmp_path / "nothing")) is None
    with mock.patch.object(dbcache, "last_db_files", side_effect=RuntimeError("boom")):
        assert dbcache.start_prewarm("on", str(tmp_path / "x"), lambda t: None) is None


# ------------------------------------------------------------------------------------ preflight warnings

MEMORY_TEXT = ("The alignment database (%s GB) is larger than the memory currently available for caching (%s GB). "
               "Alignment can be much slower when the database cannot stay in memory; consider --prewarm-last-db, "
               "freeing memory, or local fast storage.")


def test_memory_warning_text_and_threshold(tmp_path):
    prefix, files = _make_last_db(tmp_path / "db", sizes={".suf": 20 * 1024 ** 2})
    size = sum(os.path.getsize(f) for f in files)
    margin = 10 * 1024 ** 2
    got = dbcache.alignment_db_warnings(prefix, available=size + margin - 1, mounts_text="/dev/sda1 / xfs rw 0 0\n", margin=margin)
    assert [c for c, _t in got] == ["LAST_DB_MEMORY"]
    expected = MEMORY_TEXT % ("%.1f" % (size / GB), "%.1f" % ((size - 1) / GB))
    assert got[0][1] == expected
    assert dbcache.alignment_db_warnings(prefix, available=size + margin, mounts_text="/dev/sda1 / xfs rw 0 0\n", margin=margin) == []


def test_network_cold_warning_with_and_without_fincore(tmp_path):
    prefix, files = _make_last_db(tmp_path / "db", sizes={".suf": 1000})
    mounts = _mounts(tmp_path)
    got = dbcache.alignment_db_warnings(prefix, available=100 * GB, mounts_text=mounts, runner=_fincore(lambda n: 10))
    assert [c for c, _t in got] == ["LAST_DB_NETWORK_COLD"]
    assert "--prewarm-last-db" in got[0][1] and "nfs4" in got[0][1]
    # resident: no warning
    assert dbcache.alignment_db_warnings(prefix, available=100 * GB, mounts_text=mounts, runner=_fincore(lambda n: 1000)) == []

    def none(cmd):
        raise FileNotFoundError

    got = dbcache.alignment_db_warnings(prefix, available=100 * GB, mounts_text=mounts, runner=none)
    assert [c for c, _t in got] == ["LAST_DB_NETWORK_COLD"]       # only the network part when fincore is missing
    assert "--prewarm-last-db" in got[0][1]
    # a local disk: neither
    assert dbcache.alignment_db_warnings(prefix, available=100 * GB, mounts_text="/dev/sda1 / xfs rw 0 0\n", runner=none) == []


def test_no_database_or_unknown_memory_means_no_warning(tmp_path):
    assert dbcache.alignment_db_warnings(None) == []
    assert dbcache.alignment_db_warnings(str(tmp_path / "none")) == []
    prefix, _ = _make_last_db(tmp_path / "db")
    assert dbcache.alignment_db_warnings(prefix, available=None, mounts_text="/dev/sda1 / xfs rw 0 0\n") in ([], [])  # reads real meminfo; tiny db


def test_last_db_codes_are_info_so_strict_check_is_unaffected():
    for code in ("LAST_DB_MEMORY", "LAST_DB_NETWORK_COLD"):
        assert wissues.CODES[code][0] == "info"


def test_validate_layer_issues_have_the_exact_texts(tmp_path):
    prefix, files = _make_last_db(tmp_path / "db", sizes={".suf": 4096})
    got = preflight.check_last_db_memory(prefix, available=0, mounts_text=_mounts(tmp_path), runner=_fincore(lambda n: 0))
    assert [i.code for i in got] == ["LAST_DB_MEMORY", "LAST_DB_NETWORK_COLD"]
    assert all(i.severity == "info" for i in got)
    assert got[0].message.startswith("The alignment database (0.0 GB) is larger than the memory currently available for caching (0.0 GB). "
                                     "Alignment can be much slower when the database cannot stay in memory; consider --prewarm-last-db, "
                                     "freeing memory, or local fast storage.")
    assert preflight.check_last_db_memory("", available=0) == []


def test_run_check_database_issues_include_the_warning(tmp_path):
    """`fillet run --check` goes through validate._database_issues: the warning appears for a reused database."""
    from fillet.wizard import validate
    prefix, _files = _make_last_db(tmp_path / "db", sizes={".suf": 4096})
    state = WizardState(workflow="batch", name="demo")
    ns = SimpleNamespace(nodes=None, names=None, blast_db_dir=None, kraken_db=None, last_db_prefix=prefix, last_db_prefix_base=None,
                         skip_build_db=False, use_shared_db=True, uniqueness_index=None, simulation=False, outdir=str(tmp_path / "out"))
    with mock.patch.object(dbcache, "memory_available_bytes", lambda *a, **k: 0), \
            mock.patch.object(dbcache, "network_fs_type", lambda p, m=None: None):
        issues = validate._database_issues(state, ns)
    assert "LAST_DB_MEMORY" in {i.code for i in issues}
    # a shared database in the output folder (a resumed run) is judged too
    shared_prefix, _ = _make_last_db(tmp_path / "out" / "shared_last_db", sizes={".suf": 4096})
    ns.last_db_prefix = None
    with mock.patch.object(dbcache, "memory_available_bytes", lambda *a, **k: 0), \
            mock.patch.object(dbcache, "network_fs_type", lambda p, m=None: None):
        issues = validate._database_issues(state, ns)
    assert "LAST_DB_MEMORY" in {i.code for i in issues}


def test_review_page_readiness_list_includes_the_warning(tmp_path):
    prefix, _files = _make_last_db(tmp_path / "db", sizes={".suf": 4096})
    state = WizardState(workflow="batch", name="demo")
    state.set_option("last-db-prefix", prefix)
    with mock.patch.object(dbcache, "network_fs_type", lambda p, m=None: "nfs4"), \
            mock.patch.object(dbcache, "resident_bytes", lambda paths, runner=None: 0):
        checks = readiness.check_last_db_memory(state, lambda: (64 * GB, 0))
    assert [c.key for c in checks] == ["last_db_memory", "last_db_network"]
    assert all(c.status == readiness.NOTE for c in checks)       # notes, never blockers or warnings
    assert readiness.blockers(checks) == []
    assert "consider --prewarm-last-db, freeing memory, or local fast storage." in checks[0].text
    # and through the whole run_checks list
    from fillet.wizard import readiness as rd
    with mock.patch.object(dbcache, "network_fs_type", lambda p, m=None: None):
        allc = rd.run_checks(state, method="foreground", which=lambda n: "/usr/bin/" + n, flyguide=lambda: "/x",
                             meminfo=lambda: (64 * GB, 0), free_gb=lambda p: 1000.0, exists=lambda p: False)
    assert "last_db_memory" in {c.key for c in allc}


def test_readiness_check_is_silent_without_an_existing_database(tmp_path):
    state = WizardState(workflow="batch", name="demo")
    state.set_option("outdir", str(tmp_path / "out"))
    assert readiness.check_last_db_memory(state, lambda: (64 * GB, 0)) == []
    assert readiness.check_last_db_memory(WizardState(workflow="classify", name="x"), lambda: (64 * GB, 0)) == []


# ------------------------------------------------------------------------------------ pipeline wiring

def test_align_classify_config_defaults_do_not_change_other_runs():
    from fillet.metagenome import AlignClassifyConfig
    cfg = AlignClassifyConfig()
    assert cfg.release_kraken_cache is False and cfg.prewarm_last_db == "off"


# ------------------------------------------------------------------------------------ wording fix

def test_unmerged_funnel_line_counts_mates():
    from fillet import metagenome
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        metagenome.print_preprocess_stats({"raw_reads": 10, "merged_reads": 4, "unmerged_reads": 6}, "s1")
    out = buf.getvalue()
    assert "(+ 6 unmerged mates kept (2 per pair))" in out
    assert "unmerged pairs kept" not in out
