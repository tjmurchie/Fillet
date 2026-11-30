"""The run manifest written beside a saved profile (Qt-free, fake folders only)."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from fillet.wizard import launch, manifest_run, emit
from fillet.wizard.emit import Sheet

import wizard_golden_support as gold

FAKE_VERSIONS = lambda: {"fastp": "fastp 0.23.4", "lastal": "not found"}   # noqa: E731


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _dbs(tmp_path: Path):
    nt = tmp_path / "blastdb" / "2026-06-11"
    nt.mkdir(parents=True)
    tax = tmp_path / "taxdb" / "2026-06-11"
    tax.mkdir(parents=True)
    (tax / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    kr = tmp_path / "kraken"
    kr.mkdir()
    (kr / "fillet_manifest.json").write_text(json.dumps({
        "build_id": "kb-123", "created_at": "2026-07-01T00:00:00Z",
        "source": {"nt_snapshot_date": "2026-06-11", "ncbi_taxonomy": {"version": "2026-06-11"}}}))
    return nt, tax, kr


def test_manifest_content_with_fake_folders(tmp_path):
    nt, tax, kr = _dbs(tmp_path)
    small = tmp_path / "reads_R1.fastq"
    small.write_text("@r\nACGT\n+\nIIII\n")
    big = tmp_path / "big.fastq"
    with open(big, "wb") as fh:
        fh.truncate(manifest_run.SMALL_FILE_BYTES + 10)
    table = tmp_path / "regional.tsv"
    table.write_text("taxid\tname\n9606\tHomo sapiens\n")
    state = gold.batch_minimal()
    state.options.update({"blast-db-dir": str(nt), "nodes": str(tax), "kraken-db": str(kr), "regional-taxa": str(table)})
    sheet = Sheet(columns=["library_id", "r1_path", "r2_path"],
                  rows=[["A", str(small), ""], ["B", str(big), ""], ["C", str(small), ""]])
    data, warnings = manifest_run.build_manifest(state, None, sheet=sheet, versions=FAKE_VERSIONS)
    assert warnings == []
    assert data["manifest_format"] == 1 and data["created_utc"].endswith("Z")
    assert data["databases"]["nt"]["snapshot_date"] == "2026-06-11"
    assert data["databases"]["kraken"]["build_id"] == "kb-123"
    assert "2026-06-11" in data["databases"]["taxonomy"]["date"]
    assert data["tool_versions"] == FAKE_VERSIONS()
    files = {Path(f["path"]).name: f for f in data["inputs"]}
    assert len(data["inputs"]) == 2                                   # the repeated file is listed once
    assert files["reads_R1.fastq"]["sha256"] == _sha(small)
    assert files["big.fastq"]["sha256"] is None and files["big.fastq"]["size_bytes"] > manifest_run.SMALL_FILE_BYTES
    assert "mtime_utc" in files["big.fastq"]
    assert data["tables"]["regional-taxa"]["sha256"] == _sha(table)
    assert "blast-db-dir" in data["changed_options"]
    assert data["fillet"]["version"] and data["python"]["version"]
    assert data["fillet"]["uncommitted_changes"] in ("unknown", True, False)


def test_missing_files_are_recorded_not_fatal(tmp_path):
    state = gold.batch_minimal()
    state.options["regional-taxa"] = str(tmp_path / "nope.tsv")
    data, warnings = manifest_run.build_manifest(state, None, versions=FAKE_VERSIONS)
    assert data["tables"]["regional-taxa"]["exists"] is False and warnings == []


def test_write_is_atomic_and_keeps_the_previous_copy(tmp_path):
    state = gold.batch_minimal()
    path, warnings = manifest_run.write_run_manifest(state, str(tmp_path), versions=FAKE_VERSIONS)
    assert path == tmp_path / "minimal.fillet_run.manifest.json" and warnings == []
    first = path.read_text()
    json.loads(first)
    state.options["min-length"] = 31
    path2, _ = manifest_run.write_run_manifest(state, str(tmp_path), versions=FAKE_VERSIONS)
    assert path2 == path and (tmp_path / "minimal.fillet_run.manifest.json.1").read_text() == first
    assert json.loads(path.read_text())["changed_options"]["min-length"] == 31
    assert not [p for p in tmp_path.iterdir() if ".tmp-" in p.name]


def test_never_fails_the_save(tmp_path, monkeypatch):
    state = gold.batch_minimal()
    monkeypatch.setattr(manifest_run, "database_identities", lambda o: 1 / 0)
    path, warnings = manifest_run.write_run_manifest(state, str(tmp_path), versions=FAKE_VERSIONS)
    assert path is not None and any("databases" in w for w in warnings)
    assert json.loads(path.read_text())["warnings"]
    blocked = tmp_path / "file_not_folder"
    blocked.write_text("x")
    path, warnings = manifest_run.write_run_manifest(state, str(blocked), versions=FAKE_VERSIONS)
    assert path is None and warnings and "not written" in warnings[-1]


def test_write_artifacts_writes_manifest_with_profile_checksum(tmp_path, monkeypatch):
    monkeypatch.setattr(manifest_run, "tool_versions", FAKE_VERSIONS)
    state = gold.batch_minimal()
    written = launch.write_artifacts(state, str(tmp_path / "f"), now=gold.FIXED_NOW, write_manifest=True)
    names = [p.name for p in written]
    assert names[-1] == "minimal.fillet_run.manifest.json"
    data = json.loads(written[-1].read_text())
    assert data["profile"]["sha256"] == _sha(written[0])


def test_default_save_has_no_manifest(tmp_path):
    written = launch.write_artifacts(gold.batch_minimal(), str(tmp_path), now=gold.FIXED_NOW)
    assert all("manifest" not in p.name for p in written)


def test_manifest_name_does_not_clash_with_database_manifest():
    assert manifest_run.manifest_name("my run") != "fillet_manifest.json"
    assert manifest_run.manifest_name("x").endswith(".fillet_run.manifest.json")
