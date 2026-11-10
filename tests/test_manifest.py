"""Unit tests for fillet.manifest: build-manifest generation (Phase 1 of the
DB reproducibility feature -- see project memory
project_db_manifest_reproducibility_proposal_2026-09-03)."""
from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import patch, MagicMock

import pytest

from fillet.manifest import (
    BuildManifest,
    MANIFEST_FILENAME,
    generate_build_id,
    generate_kraken_db_name,
    get_nt_snapshot_date,
    UnresolvableNtSnapshotDateError,
    build_nt_manifest,
    build_kraken_manifest,
    build_palaeo_manifest,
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

    def test_date_override_replaces_created_at_date(self):
        """2026-09-07: a KrakenUniq build's citable ID should reflect the real
        NT snapshot date, not the day the build happened to run -- a rebuild
        of the same snapshot weeks later shouldn't get a new date just
        because the build reran."""
        build_id = generate_build_id(
            "kraken", "2026-09-07T10:33:00+00:00", "/tmp/db",
            date_override="2026-07-20",
        )
        assert build_id.startswith("FILLET-KRAKEN-2026-07-20-")

    def test_no_override_keeps_created_at_date(self):
        build_id = generate_build_id("kraken", "2026-09-07T10:33:00+00:00", "/tmp/db")
        assert build_id.startswith("FILLET-KRAKEN-2026-09-07-")


class TestGetNtSnapshotDate:
    """Deliberately does NOT trust a BLAST DB directory's own name, or
    today's date -- both can silently diverge from the real underlying NT
    snapshot. Real example (2026-09-07): a directory named '2026-07-27'
    actually contains a snapshot whose own metadata reports 'Jul 20, 2026'."""

    def test_parses_real_blastdbcmd_info_date_line(self):
        fake_result = MagicMock(
            returncode=0,
            stdout="Database: Nucleotide collection (nt)\n"
                   "\t128,892,279 sequences; 4,119,290,809,084 total bases\n\n"
                   "Date: Jul 20, 2026  7:46 PM\tLongest sequence: 99,996,439 bases\n",
        )
        with patch("fillet.manifest.shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("fillet.manifest.subprocess.run", return_value=fake_result):
            assert get_nt_snapshot_date("/some/2026-07-27") == "2026-07-20"

    def test_ignores_misleading_directory_name_when_real_date_available(self):
        """The whole point: directory says 2026-07-27, real metadata says
        2026-07-20 -- the real metadata must win."""
        fake_result = MagicMock(returncode=0, stdout="Date: Jul 20, 2026  7:46 PM\n")
        with patch("fillet.manifest.shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("fillet.manifest.subprocess.run", return_value=fake_result):
            date = get_nt_snapshot_date("/anything/2026-07-27")
        assert date == "2026-07-20"
        assert date != "2026-07-27"

    def test_falls_back_to_directory_name_when_blastdbcmd_missing(self):
        with patch("fillet.manifest.shutil.which", return_value=None):
            assert get_nt_snapshot_date("/some/2026-07-27") == "2026-07-27"

    def test_falls_back_to_directory_name_when_info_has_no_date_line(self):
        fake_result = MagicMock(returncode=0, stdout="Database: nt\nno date here\n")
        with patch("fillet.manifest.shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("fillet.manifest.subprocess.run", return_value=fake_result):
            assert get_nt_snapshot_date("/some/2026-07-27") == "2026-07-27"

    def test_raises_when_no_real_date_and_no_iso_directory_name(self):
        """Must fail loud rather than silently guess today's date -- exactly
        the inaccuracy this function exists to prevent."""
        with patch("fillet.manifest.shutil.which", return_value=None):
            with pytest.raises(UnresolvableNtSnapshotDateError):
                get_nt_snapshot_date("/some/my-custom-nt-dir")

    def test_never_raises_on_malformed_subprocess_result(self):
        """Defensive: an unexpected/malformed result.stdout (e.g. subprocess
        mocked elsewhere for an unrelated reason) must degrade to the
        directory-name fallback, not crash."""
        with patch("fillet.manifest.shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("fillet.manifest.subprocess.run", return_value=MagicMock(returncode=0)):
            assert get_nt_snapshot_date("/some/2026-07-27") == "2026-07-27"

    def test_uses_real_date_even_when_blastdbcmd_exits_nonzero(self):
        """blastdbcmd has been observed to exit non-zero (version/alias
        warnings on some BLAST+ builds) while still emitting a fully valid,
        parseable -info block including a real Date: line. Gating on
        returncode == 0 before attempting the regex match previously
        discarded that good data and silently fell back to the directory
        name -- exactly the unreliable-guess failure mode this function
        exists to avoid, and a real, demonstrated disagreement with
        versions.py's parallel _parse_blastdb_info_date (which never checks
        returncode and parses the identical stdout correctly)."""
        fake_result = MagicMock(
            returncode=1,
            stdout="Database: Nucleotide collection (nt)\n"
                   "\t126,000,000 sequences; 3,800,000,000,000 total bases\n\n"
                   "Date: Jul 20, 2026  3:01 PM\tLongest sequence: 99,996,439 bases\n",
        )
        with patch("fillet.manifest.shutil.which", return_value="/usr/bin/blastdbcmd"), \
             patch("fillet.manifest.subprocess.run", return_value=fake_result):
            date = get_nt_snapshot_date("/some/2026-07-27")
        assert date == "2026-07-20"
        assert date != "2026-07-27"


class TestGenerateKrakenDbName:
    def test_no_prefix_or_suffix(self):
        assert generate_kraken_db_name("2026-07-20") == "KrakenUniq-RefKingKeep_NT2026-07-20"

    def test_prefix_only(self):
        name = generate_kraken_db_name("2026-07-20", prefix="myproject")
        assert name == "myproject_KrakenUniq-RefKingKeep_NT2026-07-20"

    def test_suffix_only(self):
        name = generate_kraken_db_name("2026-07-20", suffix="v2")
        assert name == "KrakenUniq-RefKingKeep_NT2026-07-20_v2"

    def test_prefix_and_suffix(self):
        name = generate_kraken_db_name("2026-07-20", prefix="myproject", suffix="v2")
        assert name == "myproject_KrakenUniq-RefKingKeep_NT2026-07-20_v2"

    def test_no_dangling_underscores_when_empty(self):
        name = generate_kraken_db_name("2026-07-20")
        assert not name.startswith("_")
        assert not name.endswith("_")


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


class TestLoadManifest:
    def test_round_trips_a_written_manifest(self, tmp_path):
        from fillet.manifest import load_manifest
        manifest = BuildManifest(
            build_id="FILLET-KRAKEN-2026-09-03-abcd1234",
            artifact_type="krakenuniq_db",
            created_at="2026-09-03T12:00:00+00:00",
            fillet_version="0.10.5",
        )
        manifest.write(tmp_path)
        loaded = load_manifest(tmp_path)
        assert loaded is not None
        assert loaded["build_id"] == "FILLET-KRAKEN-2026-09-03-abcd1234"
        assert loaded["artifact_type"] == "krakenuniq_db"

    def test_returns_none_for_missing_manifest(self, tmp_path):
        from fillet.manifest import load_manifest
        assert load_manifest(tmp_path) is None

    def test_returns_none_for_nonexistent_dir(self):
        from fillet.manifest import load_manifest
        assert load_manifest("/nonexistent/path/hopefully") is None

    def test_returns_none_for_corrupt_json(self, tmp_path):
        from fillet.manifest import load_manifest
        (tmp_path / MANIFEST_FILENAME).write_text("{not valid json")
        assert load_manifest(tmp_path) is None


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

    def test_uses_real_nt_snapshot_date_not_mtime_derived_version(self, tmp_path):
        """H2 (2026-09-12): build_nt_manifest() must call
        get_nt_snapshot_date() itself for the citable build_id and recorded
        source date, rather than trusting collect_versions()'s ncbi_nt
        "version" (derived only from nt.nal/nt.nia file mtime -- live-
        confirmed 3 days wrong on the real production DB). Here the mtime-
        derived version deliberately disagrees with the real snapshot date
        so the two can't be confused with each other."""
        with patch("fillet.manifest.collect_versions", return_value={
            "fillet": {"version": "0.10.5"},
            "ncbi_nt": {"version": "2026-07-27"},  # wrong: file-mtime-derived
        }), patch("fillet.manifest.get_nt_snapshot_date", return_value="2026-07-20"):
            manifest = build_nt_manifest(tmp_path)
        assert manifest.build_id.startswith("FILLET-NT-2026-07-20-")
        assert manifest.source["nt_snapshot_date"] == "2026-07-20"

    def test_falls_back_gracefully_when_snapshot_date_unresolvable(self, tmp_path):
        """None (real date couldn't be determined) must not break the
        manifest -- falls back to the build's own run date, and
        source["nt_snapshot_date"] is recorded as None rather than a guess."""
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}), \
             patch("fillet.manifest.get_nt_snapshot_date", side_effect=UnresolvableNtSnapshotDateError("nope")):
            manifest = build_nt_manifest(tmp_path)
        assert manifest.build_id.startswith("FILLET-NT-")
        assert manifest.source["nt_snapshot_date"] is None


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

    def test_work_on_disk_defaults_true(self, tmp_path):
        """Matches build_kraken_db()'s own default -- backward compatible."""
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_kraken_manifest(tmp_path, tier=self._FakeTier())
        assert manifest.build_parameters["work_on_disk"] is True

    def test_work_on_disk_false_recorded_accurately(self, tmp_path):
        """Real bug fixed 2026-09-07: this was previously hardcoded True in
        the manifest regardless of the real value used to build the DB."""
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_kraken_manifest(tmp_path, tier=self._FakeTier(), work_on_disk=False)
        assert manifest.build_parameters["work_on_disk"] is False

    def test_nt_snapshot_date_used_as_build_id_date_when_given(self):
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_kraken_manifest(
                "/tmp/nonexistent-db", tier=self._FakeTier(), nt_snapshot_date="2026-07-20",
            )
        assert manifest.build_id.startswith("FILLET-KRAKEN-2026-07-20-")
        assert manifest.source["nt_snapshot_date"] == "2026-07-20"

    def test_no_nt_snapshot_date_falls_back_gracefully(self, tmp_path):
        """None (real date couldn't be determined) must not break the
        manifest -- falls back to the build's own run date, matching the
        pre-existing behavior before this parameter existed."""
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_kraken_manifest(tmp_path, tier=self._FakeTier())
        assert manifest.build_id.startswith("FILLET-KRAKEN-")
        assert manifest.source["nt_snapshot_date"] is None

    def test_seqid2taxid_fingerprint_param_used_when_given(self, tmp_path):
        """Real bug fixed 2026-09-11: krakenuniq-build --clean deletes
        seqid2taxid.map before this function is ever called, so reading it
        fresh from disk always recorded exists:false -- identically for a
        healthy build and the 2026-09-08 catastrophic all-unclassified one.
        A caller that captured the fingerprint BEFORE --clean ran (this
        param) must have that real evidence recorded instead, even though
        the file is genuinely gone from disk by the time this runs."""
        pre_clean_fp = {"exists": True, "size_bytes": 12345, "mtime": "2026-09-09T00:00:00+00:00", "sha256": "abc123"}
        assert not (tmp_path / "seqid2taxid.map").exists()  # simulates post---clean state
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_kraken_manifest(
                tmp_path, tier=self._FakeTier(), seqid2taxid_fingerprint=pre_clean_fp,
            )
        assert manifest.file_fingerprints["seqid2taxid.map"] == pre_clean_fp

    def test_seqid2taxid_fingerprint_falls_back_to_disk_when_not_given(self, tmp_path):
        """Backward compatible: an older/other caller that doesn't pass this
        new param gets the same disk-read behavior as before it existed."""
        (tmp_path / "seqid2taxid.map").write_text("x" * 30)
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "0.10.5"}}):
            manifest = build_kraken_manifest(tmp_path, tier=self._FakeTier())
        assert manifest.file_fingerprints["seqid2taxid.map"]["exists"] is True
        assert manifest.file_fingerprints["seqid2taxid.map"]["size_bytes"] == 30


class TestBuildPalaeoManifest:
    """fillet build-palaeo-db's manifest -- see fillet.palaeo_dbfetch.build_palaeo_db.
    Per-source status recording (not just an aggregate row count) is the one thing
    genuinely specific to this artifact type vs. build_nt_manifest/build_kraken_manifest."""

    def test_basic_fields(self, tmp_path):
        output_path = tmp_path / "builtin_palaeo.sqlite"
        output_path.write_text("x" * 100)
        source_results = {
            "phylacine": {"status": "ok", "n_records": 500, "error": None},
            "pbdb": {"status": "ok", "n_records": 4000, "error": None},
        }
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "1.0.0"}}):
            manifest = build_palaeo_manifest(
                output_path, source_results=source_results, n_records_total=4500,
            )
        assert manifest.artifact_type == "palaeo_db"
        assert manifest.build_id.startswith("FILLET-PALAEO-")
        assert manifest.n_sequences == 4500
        assert manifest.source["sources"] == source_results
        assert manifest.file_fingerprints[output_path.name]["exists"] is True

    def test_failed_source_recorded_in_notes_without_failing_manifest(self, tmp_path):
        """A source failing (e.g. the confirmed ScienceBase Cloudflare block for
        packrat) must be visible in the manifest, not silently absorbed into a
        clean-looking build."""
        output_path = tmp_path / "builtin_palaeo.sqlite"
        output_path.write_text("x")
        source_results = {
            "pbdb": {"status": "ok", "n_records": 100, "error": None},
            "packrat": {"status": "failed", "n_records": None, "error": "Cloudflare bot-challenge"},
        }
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "1.0.0"}}):
            manifest = build_palaeo_manifest(
                output_path, source_results=source_results, n_records_total=100,
            )
        assert any("packrat" in note and "failed" in note for note in manifest.notes)
        assert any("Cloudflare" in note for note in manifest.notes)

    def test_skipped_cached_source_not_flagged_as_a_problem_note(self, tmp_path):
        output_path = tmp_path / "builtin_palaeo.sqlite"
        output_path.write_text("x")
        source_results = {"neotoma": {"status": "skipped_cached", "n_records": 50, "error": None}}
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "1.0.0"}}):
            manifest = build_palaeo_manifest(
                output_path, source_results=source_results, n_records_total=50,
            )
        # skipped_cached is still worth recording (it's not "ok" from a
        # freshly-run-this-time perspective) but is not an error/failure.
        assert any("skipped_cached" in note for note in manifest.notes)
        assert not any("error" in note.lower() for note in manifest.notes)

    def test_duplicates_removed_recorded_in_notes(self, tmp_path):
        output_path = tmp_path / "builtin_palaeo.sqlite"
        output_path.write_text("x")
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "1.0.0"}}):
            manifest = build_palaeo_manifest(
                output_path, source_results={"pbdb": {"status": "ok", "n_records": 99, "error": None}},
                n_records_total=99, n_duplicates_removed=7,
            )
        assert any("7" in note and "duplicate" in note for note in manifest.notes)
        assert manifest.source["dedup_removed"] == 7

    def test_work_dir_recorded_in_build_parameters(self, tmp_path):
        output_path = tmp_path / "builtin_palaeo.sqlite"
        output_path.write_text("x")
        with patch("fillet.manifest.collect_versions", return_value={"fillet": {"version": "1.0.0"}}):
            manifest = build_palaeo_manifest(
                output_path, source_results={}, n_records_total=0, work_dir=tmp_path / "work",
            )
        assert manifest.build_parameters["work_dir"] == str(tmp_path / "work")
