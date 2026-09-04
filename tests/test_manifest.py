"""Unit tests for fillet.manifest: build-manifest generation (Phase 1 of the
DB reproducibility feature -- see project memory
project_db_manifest_reproducibility_proposal_2026-09-03)."""
from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import patch

import pytest

from fillet.manifest import (
    BuildManifest,
    MANIFEST_FILENAME,
    generate_build_id,
    build_nt_manifest,
    build_kraken_manifest,
    _fingerprint_file,
)


class TestGenerateBuildId:
    def test_format(self):
        build_id = generate_build_id("kraken", "2026-09-03T12:00:00+00:00", "/tmp/db")
        assert build_id.startswith("FILLET-KRAKEN-2026-09-03-")
        # 8-hex-char suffix
        suffix = build_id.rsplit("-", 1)[-1]
        assert len(suffix) == 8
        int(suffix, 16)  # raises if not valid hex

    def test_deterministic_for_same_inputs(self):
        a = generate_build_id("nt", "2026-09-03T12:00:00+00:00", "/data/nt")
        b = generate_build_id("nt", "2026-09-03T12:00:00+00:00", "/data/nt")
        assert a == b

    def test_differs_by_content(self):
        a = generate_build_id("nt", "2026-09-03T12:00:00+00:00", "/data/nt")
        b = generate_build_id("nt", "2026-09-03T12:00:00+00:00", "/data/other")
        assert a != b


class TestFingerprintFile:
    def test_missing_file(self, tmp_path):
        fp = _fingerprint_file(tmp_path / "nope.txt")
        assert fp == {"exists": False}

    def test_small_file_gets_real_sha256(self, tmp_path):
        p = tmp_path / "small.txt"
        p.write_text("hello world")
        fp = _fingerprint_file(p)
        assert fp["exists"] is True
        assert fp["size_bytes"] == 11
        assert fp["sha256"] is not None
        assert len(fp["sha256"]) == 64

    def test_large_file_skips_sha256(self, tmp_path):
        p = tmp_path / "big.txt"
        p.write_text("x")
        with patch("fillet.manifest._HASH_MAX_BYTES", 0):
            fp = _fingerprint_file(p)
        assert fp["exists"] is True
        assert fp["sha256"] is None


class TestBuildManifest:
    def test_write_creates_json_file(self, tmp_path):
        manifest = BuildManifest(
            build_id="FILLET-KRAKEN-2026-09-03-abcd1234",
            artifact_type="krakenuniq_db",
            created_at="2026-09-03T12:00:00+00:00",
            fillet_version="0.10.5",
        )
        out_path = manifest.write(tmp_path)
        assert out_path == tmp_path / MANIFEST_FILENAME
        assert out_path.exists()
        data = json.loads(out_path.read_text())
        assert data["build_id"] == "FILLET-KRAKEN-2026-09-03-abcd1234"

    def test_to_json_round_trips(self):
        manifest = BuildManifest(
            build_id="x", artifact_type="nt_blastdb", created_at="t",
            fillet_version="0.10.5", exclusions_applied=["a", "b"],
        )
        data = json.loads(manifest.to_json())
        assert data["exclusions_applied"] == ["a", "b"]


class TestBuildNtManifest:
    def test_basic_fields(self, tmp_path):
        with patch("fillet.manifest.collect_versions", return_value={
            "fillet": {"version": "0.10.5"},
            "blastdbcmd": {"version": "2.14.0"},
        }):
            manifest = build_nt_manifest(tmp_path, healthcheck={"passed": True, "n_sampled": 10, "n_mismatched": 0})
        assert manifest.artifact_type == "nt_blastdb"
        assert manifest.fillet_version == "0.10.5"
        assert manifest.build_id.startswith("FILLET-NT-")
        assert "PASSED" in manifest.notes[0]

    def test_healthcheck_failed_noted(self, tmp_path):
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_nt_manifest(tmp_path, healthcheck={"passed": False, "n_sampled": 10, "n_mismatched": 3})
        assert "FAILED" in manifest.notes[0]

    def test_healthcheck_skipped_noted(self, tmp_path):
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_nt_manifest(tmp_path, healthcheck=None)
        assert "skipped" in manifest.notes[0]

    def test_volume_files_fingerprinted(self, tmp_path):
        (tmp_path / "nt.000.nsq").write_text("x" * 100)
        (tmp_path / "nt.001.nsq").write_text("y" * 200)
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_nt_manifest(tmp_path)
        assert "nt.000.nsq" in manifest.file_fingerprints
        assert "nt.001.nsq" in manifest.file_fingerprints
        assert manifest.size_bytes == 300


class TestBuildKrakenManifest:
    class _FakeTier:
        name = "server"
        max_db_size_gb = 2000

    def test_basic_fields_and_exclusions(self, tmp_path):
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_kraken_manifest(
                tmp_path, tier=self._FakeTier(), n_library_sequences=1234,
                n_dark_taxids=5, n_synthetic_excluded=42,
                hash_size=999, threads=16,
            )
        assert manifest.artifact_type == "krakenuniq_db"
        assert manifest.build_id.startswith("FILLET-KRAKEN-")
        assert manifest.build_parameters["build_tier"] == "server"
        assert manifest.build_parameters["max_db_size_gb"] == 2000
        assert manifest.build_parameters["threads"] == 16
        assert manifest.n_sequences == 1234
        assert any("nuclear" in e for e in manifest.exclusions_applied)
        assert any("predicted" in e for e in manifest.exclusions_applied)
        assert any("synthetic" in e for e in manifest.exclusions_applied)
        assert manifest.source["n_synthetic_excluded"] == 42

    def test_persistent_artifacts_fingerprinted(self, tmp_path):
        (tmp_path / "database.idx").write_text("x" * 50)
        (tmp_path / "taxDB").write_text("y" * 20)
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_kraken_manifest(tmp_path, tier=self._FakeTier())
        assert manifest.file_fingerprints["database.idx"]["exists"] is True
        assert manifest.file_fingerprints["taxDB"]["exists"] is True
        assert manifest.file_fingerprints["database.kdb"] == {"exists": False}
        assert manifest.size_bytes == 70
