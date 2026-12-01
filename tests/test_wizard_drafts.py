"""Draft autosave (no Qt): atomic writes, history cap, lease and crash detection, never-delete rules, recovery round trip."""
from __future__ import annotations

import json
import os
import socket
import subprocess
import sys
import time

import pytest

from fillet.wizard import drafts
from fillet.wizard.emit import Sheet
from fillet.wizard.state import WizardState


@pytest.fixture
def root(tmp_path):
    return tmp_path / "drafts"


def _state(name="demo", **options):
    st = WizardState(workflow="batch", name=name)
    for k, v in options.items():
        st.set_option(k, v)
    return st


def _write(session, text="a", **kw):
    return session.write(text, run_name="demo", workflow="batch", **kw)


# ------------------------------------------------------------------------------------------ location

def test_root_uses_env_then_xdg(monkeypatch, tmp_path):
    monkeypatch.setenv(drafts.ENV_DIR, str(tmp_path / "x"))
    assert drafts.drafts_root() == tmp_path / "x"
    monkeypatch.delenv(drafts.ENV_DIR)
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "cfg"))
    assert drafts.drafts_root() == tmp_path / "cfg" / "fillet" / "wizard_drafts"


def test_construction_touches_nothing(root):
    drafts.DraftSession(root)
    assert not root.exists()


# ------------------------------------------------------------------------------------------ atomic writes

def test_atomic_write_leaves_no_temp_and_survives_failure(tmp_path, monkeypatch):
    target = tmp_path / "f.txt"
    drafts._atomic_write(target, "one")
    assert target.read_text() == "one"
    real = os.replace

    def boom(src, dst):
        raise OSError("disk full")
    monkeypatch.setattr(os, "replace", boom)
    with pytest.raises(OSError):
        drafts._atomic_write(target, "two")
    monkeypatch.setattr(os, "replace", real)
    assert target.read_text() == "one"                       # the old file is untouched
    assert sorted(p.name for p in tmp_path.iterdir()) == ["f.txt"]


def test_write_creates_expected_files(root):
    s = drafts.DraftSession(root)
    assert _write(s, "profile", page_key="mode", sheet_text="a\tb\n1\t2\n")
    names = sorted(p.name for p in s.dir.iterdir())
    assert names == ["draft.toml", "history", "lease.json", "manifest.json", "sheet.tsv"]
    m = s.manifest()
    assert m["run_name"] == "demo" and m["page_key"] == "mode" and m["state"] == drafts.OPEN
    assert "visited" in m["pages"]["mode"] and "saved" in m["pages"]["mode"]


def test_identical_content_adds_no_snapshot_but_updates_page(root):
    s = drafts.DraftSession(root)
    assert _write(s, "same", page_key="mode")
    assert not _write(s, "same", page_key="samples")
    assert len(s.snapshots()) == 1
    assert s.manifest()["page_key"] == "samples"
    assert "samples" in s.manifest()["pages"]


# ------------------------------------------------------------------------------------------ history cap

def test_history_cap_prunes_only_oldest_auto(root):
    s = drafts.DraftSession(root)
    for i in range(drafts.HISTORY_LIMIT + 7):
        _write(s, "v%d" % i, kind="auto")
    snaps = s.snapshots()
    assert len(snaps) == drafts.HISTORY_LIMIT
    assert snaps[-1].seq == drafts.HISTORY_LIMIT + 7
    assert snaps[0].seq == 8


def test_newest_snapshot_of_each_page_is_kept(root):
    s = drafts.DraftSession(root)
    _write(s, "first", kind="page", page_key="mode")
    for i in range(drafts.HISTORY_LIMIT + 5):
        _write(s, "v%d" % i, kind="auto", page_key="samples")
    texts = [drafts.read_snapshot(s.dir, n.name).profile_text for n in s.snapshots()]
    assert "first" in texts


def test_markers_and_kept_sessions_are_never_pruned(root):
    s = drafts.DraftSession(root)
    _write(s, "m")
    s.add_marker("save", drafts.DraftData("saved text", meta={"page_key": "launch"}))
    for i in range(drafts.HISTORY_LIMIT + 6):
        _write(s, "v%d" % i)
    kinds = [x.kind for x in s.snapshots()]
    assert "save" in kinds
    k = drafts.DraftSession(root)
    _write(k, "k0")
    k.set_flag("kept", True)
    for i in range(drafts.HISTORY_LIMIT + 6):
        _write(k, "w%d" % i)
    assert len(k.snapshots()) == drafts.HISTORY_LIMIT + 7


def test_prune_never_touches_outside_history(root, tmp_path):
    s = drafts.DraftSession(root)
    precious = s.dir / "notes.txt"
    for i in range(drafts.HISTORY_LIMIT + 3):
        _write(s, "v%d" % i)
        if i == 0:
            precious.write_text("mine")
    assert precious.read_text() == "mine"
    assert (s.dir / drafts.PROFILE).is_file()


# ------------------------------------------------------------------------------------------ lease and crash detection

def test_own_live_session_is_not_offered(root):
    s = drafts.DraftSession(root)
    _write(s, "x")
    assert drafts.list_sessions(root) == []
    live = drafts.list_sessions(root, include_live=True)
    assert len(live) == 1 and live[0].live


def _dead_pid():
    p = subprocess.Popen([sys.executable, "-c", "pass"])
    p.wait()
    return p.pid


def test_dead_process_on_this_host_is_crashed(root):
    s = drafts.DraftSession(root)
    _write(s, "x")
    lease = json.loads((s.dir / drafts.LEASE).read_text())
    lease["pid"] = _dead_pid()
    (s.dir / drafts.LEASE).write_text(json.dumps(lease))
    found = drafts.recoverable(root)
    assert len(found) == 1 and found[0].crashed and found[0].recoverable
    assert found[0].status_text == "window closed unexpectedly"


def test_other_host_lease_is_live_until_stale():
    now = time.time()
    lease = {"pid": 1, "host": "elsewhere", "heartbeat": now - 5}
    assert drafts.lease_is_live(lease, now=now)
    lease["heartbeat"] = now - drafts.LEASE_TTL - 1
    assert not drafts.lease_is_live(lease, now=now)
    assert not drafts.lease_is_live(None)
    assert not drafts.lease_is_live({"pid": "x", "heartbeat": "y", "host": "z"})


def test_same_host_live_process_with_old_heartbeat_still_live_within_ttl():
    lease = {"pid": os.getpid(), "host": socket.gethostname(), "heartbeat": time.time() - 600}
    assert drafts.lease_is_live(lease)
    lease["heartbeat"] = time.time() - drafts.SAME_HOST_TTL - 5
    assert not drafts.lease_is_live(lease)


def test_missing_lease_on_open_session_is_crashed(root):
    s = drafts.DraftSession(root)
    _write(s, "x")
    os.unlink(s.dir / drafts.LEASE)
    assert [i.session_id for i in drafts.recoverable(root)] == [s.session_id]


def test_clean_close_not_offered_unsaved_close_is_(root):
    a = drafts.DraftSession(root, "a")
    _write(a, "x")
    a.close(clean=True)
    b = drafts.DraftSession(root, "b")
    _write(b, "y")
    b.close(clean=False)
    ids = [i.session_id for i in drafts.recoverable(root)]
    assert ids == ["b"]
    info = drafts.list_sessions(root)[0]
    assert info.status_text == "closed with unsaved changes"
    assert {i.session_id for i in drafts.list_sessions(root, include_clean=True)} == {"a", "b"}
    assert not (b.dir / drafts.LEASE).exists()


def test_close_without_any_draft_creates_nothing(root):
    s = drafts.DraftSession(root)
    s.close(clean=True)
    assert not root.exists()


def test_exclude_and_deferred(root):
    a = drafts.DraftSession(root, "a")
    _write(a, "x")
    a.close(clean=False)
    assert drafts.recoverable(root, exclude=("a",)) == []
    info = drafts.recoverable(root)[0]
    drafts.set_deferred(info)
    assert drafts.recoverable(root) == []
    still = drafts.list_sessions(root)
    assert len(still) == 1 and still[0].deferred and still[0].kept


# ------------------------------------------------------------------------------------------ never delete

def _closed(root, sid="a", text="keep me"):
    a = drafts.DraftSession(root, sid)
    _write(a, text, sheet_text="c\n1\n")
    a.close(clean=False)
    return a


def test_discard_deletes_the_session_folder(root):
    _closed(root)
    info = drafts.recoverable(root)[0]
    assert drafts.discard(info) is None
    assert not (root / "a").exists()
    assert not (root / drafts.DISCARDED).exists()                    # nothing is moved any more
    assert drafts.list_sessions(root, include_clean=True) == []


def test_discard_twice_leaves_no_trace(root):
    for _ in range(2):
        _closed(root)
        drafts.discard(drafts.recoverable(root)[0])
    assert os.listdir(root) == []


def test_discard_refuses_a_live_session(root):
    a = drafts.DraftSession(root, "a")
    _write(a, "mine")                                                # lease of this process: live
    info = drafts.list_sessions(root, include_live=True)[0]
    with pytest.raises(ValueError):
        drafts.discard(info)
    assert (root / "a" / drafts.PROFILE).is_file()


def test_discard_refuses_a_protected_session_id(root):
    _closed(root)
    info = drafts.recoverable(root)[0]
    with pytest.raises(ValueError):
        drafts.discard(info, protect=("a",))
    assert (root / "a").exists()


def test_discard_refuses_a_folder_outside_the_root(root, tmp_path):
    _closed(root)
    info = drafts.recoverable(root)[0]
    with pytest.raises(ValueError):
        drafts.discard(info, root=tmp_path / "elsewhere")
    assert (root / "a").exists()


def test_discard_refuses_a_symlink_and_a_non_draft(root, tmp_path):
    _closed(root)
    info = drafts.recoverable(root)[0]
    real = tmp_path / "precious"
    real.mkdir()
    (real / "file.txt").write_text("x")
    link = root / "link"
    link.symlink_to(real, target_is_directory=True)
    with pytest.raises(ValueError):
        drafts.discard(drafts.DraftInfo(**{**info.__dict__, "path": link, "session_id": "link"}), root=root)
    assert (real / "file.txt").exists()
    plain = root / "plain"
    plain.mkdir()
    (plain / "x.txt").write_text("x")
    with pytest.raises(ValueError):
        drafts.discard(drafts.DraftInfo(**{**info.__dict__, "path": plain, "session_id": "plain"}), root=root)
    assert (plain / "x.txt").exists()


def test_discard_of_a_missing_folder_raises_cleanly(root):
    _closed(root)
    info = drafts.recoverable(root)[0]
    drafts.discard(info)
    with pytest.raises(OSError):
        drafts.discard(info)


def test_only_prunable_kinds_are_ever_removed(root):
    s = drafts.DraftSession(root)
    for i in range(3):
        s.add_marker("save", drafts.DraftData("t%d" % i))
    for i in range(drafts.HISTORY_LIMIT * 2):
        _write(s, "a%d" % i)
    assert sum(1 for x in s.snapshots() if x.kind == "save") == 3


def test_read_snapshot_rejects_path_tricks(root):
    s = drafts.DraftSession(root)
    _write(s, "x")
    assert drafts.read_snapshot(s.dir, "../..") is None
    assert drafts.read_snapshot(s.dir, "") is None


# ------------------------------------------------------------------------------------------ recovery round trip

def test_round_trip_state_sheet_fossil(root):
    state = _state("round", threads=4)
    state.options["metadata"] = "/data/sheet.tsv"
    state.profile_path = "/somewhere/round.fillet_run.toml"
    sheet = Sheet(columns=["sample_id", "site_name", "note"], rows=[["S1", "Cave", "a\tb"], ["S2", "", "x\ny"], ["", "", ""]],
                  edited=True, source="/data/sheet.tsv")
    fossil = Sheet(columns=["taxon", "site_name"], rows=[["Bison", "*"]], edited=True)
    s = drafts.DraftSession(root)
    assert drafts.write_state(s, state, sheet=sheet, fossil=fossil, page_key="fossil", unsaved=True)
    assert drafts.recoverable(root) == []                    # the window is still open
    s.close(clean=False)
    info = drafts.recoverable(root)[0]
    assert (info.name, info.workflow, info.page_key, info.n_samples, info.has_sheet, info.has_fossil) == \
        ("round", "batch", "fossil", 3, True, True)
    data = drafts.read_session(info.path)
    st2, sh2, fo2 = drafts.restore_state(data)
    assert st2.name == "round" and st2.workflow == "batch"
    assert st2.options["threads"] == 4 and st2.options["metadata"] == "/data/sheet.tsv"
    assert st2.profile_path == "/somewhere/round.fillet_run.toml"
    assert sh2.columns == sheet.columns and sh2.rows == sheet.rows and sh2.edited and sh2.source == "/data/sheet.tsv"
    assert fo2.columns == fossil.columns and fo2.rows == fossil.rows


def test_state_without_sheets_has_no_side_files(root):
    s = drafts.DraftSession(root)
    drafts.write_state(s, _state("plain"), page_key="mode")
    assert not (s.dir / drafts.SHEET).exists() and not (s.dir / drafts.FOSSIL).exists()
    st, sh, fo = drafts.restore_state(drafts.read_session(s.dir))
    assert sh is None and fo is None and st.name == "plain"


def test_snapshot_restore_gives_earlier_version(root):
    s = drafts.DraftSession(root)
    drafts.write_state(s, _state("one"), page_key="mode")
    drafts.write_state(s, _state("two"), page_key="mode")
    snaps = s.snapshots()
    assert len(snaps) == 2
    old, _, _ = drafts.restore_state(s.read_snapshot(snaps[0].name))
    new, _, _ = drafts.restore_state(s.read_snapshot(snaps[1].name))
    assert (old.name, new.name) == ("one", "two")


def test_read_only_state_is_not_drafted(root):
    st = _state("ro")
    st.read_only = True
    s = drafts.DraftSession(root)
    assert drafts.write_state(s, st) is False
    assert not root.exists()


def test_adopt_resumes_same_history(root):
    s = drafts.DraftSession(root, "a")
    drafts.write_state(s, _state("one"), page_key="mode")
    s.close(clean=False)
    info = drafts.recoverable(root)[0]
    again = drafts.adopt(info)
    drafts.write_state(again, _state("two"), page_key="mode")
    assert len(again.snapshots()) == 2 and again.snapshots()[-1].seq == 2
    assert drafts.list_sessions(root) == []                  # open again, and live
    assert again.manifest()["state"] == drafts.OPEN


def test_damaged_manifest_is_skipped(root):
    s = drafts.DraftSession(root, "a")
    _write(s, "x")
    (s.dir / drafts.MANIFEST).write_text("{not json")
    assert drafts.list_sessions(root, include_clean=True) == []


def test_sheet_text_round_trip_keeps_empty_rows():
    text = drafts.sheet_to_text(["a"], [[""], ["x"]])
    assert drafts.sheet_from_text(text) == (["a"], [[""], ["x"]])
