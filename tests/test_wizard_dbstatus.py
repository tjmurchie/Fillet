"""Qt-free tests of the database status probes: fake folders, a guard that no big file is opened, the deadline,
missing and invalid cases, and one read-only check against the real databases when they exist."""
from __future__ import annotations

import builtins
import json
import os
import time
from pathlib import Path

import pytest

from fillet.wizard import dbchoice, dbstatus

NT_SNAPSHOT = "2026-07-20"
KRAKEN_MANIFEST = {
    "build_id": "FILLET-KRAKEN-2026-07-20-6a33038d", "artifact_type": "krakenuniq_db",
    "created_at": "2026-09-09T16:42:52.333691+00:00", "fillet_version": "0.10.5",
    "tool_versions": {"python": {"version": "3.12.9"}, "krakenuniq": {"version": "1.0.4"}},
    "exclusions_applied": ["eukaryote_nuclear_genomes (animals/plants)", "predicted_sequences (RefSeq XM_/XR_)",
                           "synthetic_constructs (taxid 81077)"],
    "source": {"ncbi_taxonomy": {"version": "2026-06-12", "path": "PLACEHOLDER"}, "nt_snapshot_date": NT_SNAPSHOT},
    "size_bytes": 738544176061, "n_sequences": 3273146,
}


def _sparse(path: Path, size: int) -> None:
    with open(path, "wb") as fh:
        fh.truncate(size)


@pytest.fixture
def dbs(tmp_path):
    nt = tmp_path / "blastdb" / NT_SNAPSHOT
    nt.mkdir(parents=True)
    _sparse(nt / "nt.000.nhr", 3 * 1024 ** 3)
    _sparse(nt / "nt.000.nin", 1024 ** 2)
    (nt / "nt.nal").write_text("TITLE nt\n")
    (nt / "nt_accession_index.tsv.gz").write_bytes(b"x" * 100)
    (nt / "download.log").write_text("=== started Mon 27 Jul 2026 11:25:20 AM PDT ===\nmore\n")
    tax = tmp_path / "taxdb" / "2026-06-11"
    tax.mkdir(parents=True)
    (tax / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    (tax / "names.dmp").write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
    os.utime(tax / "nodes.dmp", (1781259200, 1781259200))                      # 2026-06-12 UTC, the date the build manifest records
    kr = tmp_path / "kraken" / "KrakenUniq-RefKingKeep_NT2026-07-20"
    kr.mkdir(parents=True)
    _sparse(kr / "database.kdb", 5 * 1024 ** 3)
    (kr / "database.idx").write_bytes(b"i")
    (kr / "taxDB").write_bytes(b"t")
    manifest = json.loads(json.dumps(KRAKEN_MANIFEST))
    manifest["source"]["ncbi_taxonomy"]["path"] = str(tax)
    (kr / "fillet_manifest.json").write_text(json.dumps(manifest))
    return {"nt": str(nt), "taxonomy": str(tax), "kraken": str(kr)}


@pytest.fixture
def open_guard(monkeypatch):
    """Record every file opened below a fake database folder and fail when it is not an allowed small file."""
    opened = []
    real = builtins.open

    def guarded(file, *a, **k):
        name = os.fspath(file) if isinstance(file, (str, bytes, os.PathLike)) else ""
        if isinstance(name, str) and "blastdb" in name or isinstance(name, str) and ("taxdb" in name or "kraken" in name):
            base = os.path.basename(name)
            opened.append(base)
            assert base in dbstatus.READ_ALLOWED, "a database file was opened: %s" % name
        return real(file, *a, **k)

    monkeypatch.setattr(builtins, "open", guarded)
    return opened


def test_all_valid_with_facts(dbs, open_guard):
    status = dbstatus.check_all(dbs)
    assert status.all_valid
    nt, tax, kr = status["nt"], status["taxonomy"], status["kraken"]
    assert nt.get("snapshot") == NT_SNAPSHOT and nt.get("snapshot_source") == "folder name"
    assert nt.get("downloaded") == "2026-07-27"
    assert nt.get("accession_index") == "present"
    assert nt.get("size").endswith("GB")
    assert tax.get("version") == "2026-06-12" and tax.get("file_date")
    assert tax.pairing == "paired with NT snapshot 2026-07-20 (recorded in the screening database manifest; same folder as recorded, nodes.dmp dated 2026-06-12)"
    assert kr.get("build_id") == KRAKEN_MANIFEST["build_id"]
    assert kr.get("built") == "2026-09-09"
    assert kr.get("tool_versions") == "KrakenUniq 1.0.4, Fillet 0.10.5"
    assert kr.get("nt_snapshot_date") == NT_SNAPSHOT
    assert kr.get("sequences") == "3,273,146" and kr.get("size") == "738.5 GB"
    assert "synthetic constructs" in kr.get("exclusions") and "eukaryote nuclear genomes" in kr.get("exclusions")
    assert set(open_guard) <= dbstatus.READ_ALLOWED and "fillet_manifest.json" in open_guard


def test_big_files_are_never_opened(dbs, open_guard):
    dbstatus.check_all(dbs)
    assert "database.kdb" not in open_guard and "nt.000.nhr" not in open_guard


def test_read_small_refuses_other_names(tmp_path):
    f = tmp_path / "database.kdb"
    f.write_bytes(b"abc")
    assert dbstatus._read_small(str(f)) is None


def test_oversized_manifest_is_ignored(dbs):
    p = Path(dbs["kraken"]) / "fillet_manifest.json"
    p.write_text(" " * (dbstatus.MAX_READ + 10) + "{}")
    assert dbstatus.read_manifest(dbs["kraken"]) is None
    st = dbstatus.check_all(dbs)["kraken"]
    assert st.state == dbstatus.VALID and "No build manifest" in " ".join(st.messages)


def test_kraken_without_manifest_is_valid_with_message(dbs):
    os.rename(Path(dbs["kraken"]) / "fillet_manifest.json", Path(dbs["kraken"]) / "old.json")
    status = dbstatus.check_all(dbs)
    assert status["kraken"].state == dbstatus.VALID
    assert not status["taxonomy"].pairing
    assert any("No pairing" in m for m in status["taxonomy"].messages)


def test_damaged_manifest_is_ignored(dbs):
    (Path(dbs["kraken"]) / "fillet_manifest.json").write_text("{not json")
    assert dbstatus.check_all(dbs)["kraken"].state == dbstatus.VALID


def test_different_taxonomy_is_reported(dbs, tmp_path):
    other = tmp_path / "taxdb" / "2026-09-21"
    other.mkdir()
    (other / "nodes.dmp").write_text("x")
    (other / "names.dmp").write_text("x")
    os.utime(other / "nodes.dmp", (1_700_000_000, 1_700_000_000))
    st = dbstatus.check_all(dict(dbs, taxonomy=str(other)))["taxonomy"]
    assert st.state == dbstatus.VALID and not st.pairing
    assert any("different taxonomy" in m for m in st.messages)


def test_missing_unset_and_invalid(tmp_path, dbs):
    status = dbstatus.check_all({"nt": "", "taxonomy": str(tmp_path / "nope"), "kraken": str(tmp_path)})
    assert status["nt"].state == dbstatus.MISSING
    assert status["taxonomy"].state == dbstatus.MISSING
    assert status["kraken"].state == dbstatus.INVALID
    assert not status.all_valid
    assert status.needing_setup() == ["nt", "taxonomy", "kraken"]
    bad_tax = tmp_path / "empty_tax"
    bad_tax.mkdir()
    (bad_tax / "nodes.dmp").write_text("x")
    assert dbstatus.check_all(dict(dbs, taxonomy=str(bad_tax)))["taxonomy"].state == dbstatus.INVALID
    bad_nt = tmp_path / "bad_nt"
    bad_nt.mkdir()
    assert dbstatus.check_all(dict(dbs, nt=str(bad_nt)))["nt"].state == dbstatus.INVALID


def test_nt_without_index_is_valid_with_message(dbs):
    os.rename(Path(dbs["nt"]) / "nt_accession_index.tsv.gz", Path(dbs["nt"]) / "other.gz")
    st = dbstatus.check_all(dbs)["nt"]
    assert st.state == dbstatus.VALID and st.get("accession_index") == "absent"
    assert any("UniqWeight" in m for m in st.messages)


def test_slow_probe_is_reported_unreadable(dbs, monkeypatch):
    def slow(path, kraken_path=""):
        time.sleep(3)
        return dbstatus.PartStatus("nt", state=dbstatus.VALID, path=path)

    monkeypatch.setitem(dbstatus.PROBES, "nt", slow)
    t0 = time.monotonic()
    status = dbstatus.check_all(dbs, timeout_s=0.3)
    assert time.monotonic() - t0 < 2.0
    assert status["nt"].state == dbstatus.UNREADABLE
    assert "slow or unavailable storage" in " ".join(status["nt"].messages)
    assert status["taxonomy"].state == dbstatus.VALID and status["kraken"].state == dbstatus.VALID


def test_failing_probe_is_contained(dbs, monkeypatch):
    def boom(path, kraken_path=""):
        raise OSError(5, "Input/output error")

    monkeypatch.setitem(dbstatus.PROBES, "kraken", boom)
    st = dbstatus.check_all(dbs)["kraken"]
    assert st.state == dbstatus.UNREADABLE and "Input/output error" in " ".join(st.messages)


def test_configured_paths_from_user_file(dbs, tmp_path, monkeypatch):
    f = tmp_path / "paths.toml"
    f.write_text('nt_blastdb = "%s"\ntaxdb = "%s"\nkraken_db = "%s"\n' % (dbs["nt"], dbs["taxonomy"], dbs["kraken"]))
    monkeypatch.setenv("FILLET_USER_PATHS", str(f))
    assert dbstatus.configured_paths() == dbs
    assert dbstatus.check_all().all_valid


def test_configured_paths_fall_back_to_registry(dbs, tmp_path, monkeypatch):
    from fillet import dbregistry
    monkeypatch.setenv("FILLET_USER_PATHS", str(tmp_path / "none.toml"))
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "registry.json"))
    dbregistry.register(dbs["kraken"], "kraken")
    got = dbstatus.configured_paths()
    assert got["kraken"] == dbs["kraken"] and got["nt"] == ""


def test_registry_row_shows_kraken_build_info(dbs, tmp_path, monkeypatch):
    from fillet import dbregistry
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "registry.json"))
    dbregistry.register(dbs["kraken"], "kraken")
    rows = dbchoice.registry_view(dbregistry.load())
    assert len(rows) == 1
    assert "NT 2026-07-20" in rows[0].badge
    assert "built 2026-09-09" in rows[0].badge and "3,273,146 sequences" in rows[0].badge


def test_human_size_and_detail_lines():
    assert dbstatus.human_size(738544176061) == "738.5 GB"
    assert dbstatus.human_size(None) == ""
    st = dbstatus.PartStatus("nt", state=dbstatus.MISSING, messages=["No NT BLAST database folder is set."])
    assert dbstatus.detail_lines(st) == ["No NT BLAST database folder is set."]


REAL = {
    "nt": os.environ.get("FILLET_TEST_NT_DIR") or os.path.join(os.sep, "nonexistent-fillet-test-data", "nt"),
    "taxonomy": os.environ.get("FILLET_TEST_TAXDB") or os.path.join(os.sep, "nonexistent-fillet-test-data", "taxdb"),
    "kraken": os.environ.get("FILLET_TEST_KRAKEN_DB") or os.path.join(os.sep, "nonexistent-fillet-test-data", "kraken_db"),
}


@pytest.mark.skipif(not all(os.path.isdir(p) for p in REAL.values()), reason="the real databases are not on this machine")
def test_real_databases_read_only(open_guard):
    status = dbstatus.check_all(REAL, timeout_s=20)
    assert status.all_valid, [p.messages for p in status.parts.values()]
    assert status["nt"].get("snapshot") == "2026-07-20" and status["nt"].get("accession_index") == "present"
    assert status["taxonomy"].get("file_date") == "2026-06-12"
    assert status["taxonomy"].pairing.startswith("paired with NT snapshot 2026-07-20")
    kr = status["kraken"]
    assert kr.get("build_id") == "FILLET-KRAKEN-2026-07-20-6a33038d"
    assert kr.get("built") == "2026-09-09" and kr.get("sequences") == "3,273,146" and kr.get("size") == "738.5 GB"
    assert "KrakenUniq 1.0.4" in kr.get("tool_versions") and "Fillet 0.10.5" in kr.get("tool_versions")
    assert kr.get("nt_snapshot_date") == "2026-07-20"
    assert "synthetic constructs" in kr.get("exclusions")
