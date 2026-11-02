"""Unit tests for fillet.dbfetch: download-nt / build-kraken-db orchestration.

Follows test_builddb.py's mocking conventions -- patch subprocess/external
tool calls and Fillet functions dbfetch delegates to, verify orchestration
logic (ordering, error handling, resource-tier resolution) rather than
re-testing the delegated functions themselves.
"""
from __future__ import annotations

import subprocess
from pathlib import Path
from unittest.mock import patch, MagicMock

import pytest

from fillet.dbfetch import (
    KrakenBuildTier,
    ExistingBuildDirectoryError,
    InsufficientDiskSpaceError,
    KrakenBuildMappingFailedError,
    TaxonomyExtractionError,
    _KRAKEN_BUILD_TIERS,
    _check_build_classified_sequences,
    _find_existing_kraken_build_artifacts,
    _parse_kraken_build_chunk,
    _print_download_nt_next_steps,
    _print_nt_snapshot_date_info,
    _run_krakenuniq_build_live,
    compute_jellyfish_hash_size,
    resolve_kraken_build_tier,
    check_disk_space,
    download_nt,
    download_taxonomy,
    build_kraken_db,
    build_nt_index_standalone,
)


def _configure_fake_tarfile_extracts_taxonomy_files(mock_tarfile_open, names=("nodes.dmp", "names.dmp")):
    """Configure a patched ``tarfile.open`` MagicMock so that its
    ``getmembers()``/``extract()`` pair actually writes real (empty, content
    doesn't matter for these tests) files to disk -- needed because
    download_taxonomy() now verifies nodes.dmp/names.dmp genuinely exist
    after extraction (see TaxonomyExtractionError) rather than trusting the
    extraction loop unconditionally succeeded."""
    class _FakeMember:
        def __init__(self, name):
            self.name = name
            self.size = 1

    fake_members = [_FakeMember(n) for n in names]
    tf = mock_tarfile_open.return_value.__enter__.return_value
    tf.getmembers.return_value = fake_members
    tf.extract.side_effect = lambda member, path: (Path(path) / member.name).write_text("x")


def _make_fake_build_live(calls, returncode=0, on_call=None):
    """Test stand-in for _run_krakenuniq_build_live: records the cmd it was
    called with instead of actually invoking krakenuniq-build via a real
    subprocess, matching the real function's (cmd, display, n_expected_seqs,
    verbose) call signature. build_kraken_db()'s own tests patch this rather
    than fillet.dbfetch.subprocess.run for the --build step specifically,
    since that step now goes through subprocess.Popen (for live progress
    parsing) inside _run_krakenuniq_build_live, not a plain subprocess.run
    call in dbfetch.py's own namespace -- the --clean/update_blastdb.pl/
    blastdbcmd-info calls are unaffected and still go through subprocess.run."""
    def _fake(cmd, display, n_expected_seqs, verbose=True):
        calls.append(cmd)
        if on_call is not None:
            on_call(cmd)
        return returncode
    return _fake


# ---------------------------------------------------------------------------
# compute_jellyfish_hash_size
# ---------------------------------------------------------------------------

class TestComputeJellyfishHashSize:
    def test_matches_manual_calculation(self):
        # 100 GB * 0.65 budget / 8.5147 bytes-per-slot
        expected = int(100 * (1024 ** 3) * 0.65 / 8.5147)
        assert compute_jellyfish_hash_size(avail_ram_gb=100) == expected

    def test_scales_with_available_ram(self):
        small = compute_jellyfish_hash_size(avail_ram_gb=10)
        large = compute_jellyfish_hash_size(avail_ram_gb=1000)
        assert large > small

    def test_custom_budget_fraction_and_ratio(self):
        default = compute_jellyfish_hash_size(avail_ram_gb=100)
        smaller_budget = compute_jellyfish_hash_size(avail_ram_gb=100, ram_budget_fraction=0.1)
        assert smaller_budget < default

    def test_falls_back_to_available_memory_gb(self):
        with patch("fillet.dbfetch.available_memory_gb", return_value=64.0):
            result = compute_jellyfish_hash_size()
        assert result == compute_jellyfish_hash_size(avail_ram_gb=64.0)


# ---------------------------------------------------------------------------
# resolve_kraken_build_tier
# ---------------------------------------------------------------------------

class TestResolveKrakenBuildTier:
    def test_known_tiers_resolve(self):
        for name in _KRAKEN_BUILD_TIERS:
            config = resolve_kraken_build_tier(name)
            assert config.name == name

    def test_unknown_tier_raises(self):
        with pytest.raises(ValueError, match="Unknown build tier"):
            resolve_kraken_build_tier("nonexistent-tier")

    def test_override_takes_precedence(self):
        custom = KrakenBuildTier(
            name="custom", max_db_size_gb=42,
            description="test", est_disk_gb=1, est_time="1s",
        )
        result = resolve_kraken_build_tier("server", tier_override=custom)
        assert result is custom

    def test_hpc_tier_has_no_shrink(self):
        assert _KRAKEN_BUILD_TIERS["hpc"].max_db_size_gb == 0


# ---------------------------------------------------------------------------
# check_disk_space
# ---------------------------------------------------------------------------

class TestCheckDiskSpace:
    def test_sufficient_space(self, tmp_path):
        fake_usage = MagicMock(free=200 * (1024 ** 3))
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage):
            result = check_disk_space(tmp_path, required_gb=100)
        assert result["sufficient"] is True
        assert result["free_gb"] == pytest.approx(200.0)

    def test_insufficient_space(self, tmp_path):
        fake_usage = MagicMock(free=50 * (1024 ** 3))
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage):
            result = check_disk_space(tmp_path, required_gb=100)
        assert result["sufficient"] is False

    def test_creates_target_dir_if_missing(self, tmp_path):
        target = tmp_path / "new_subdir"
        fake_usage = MagicMock(free=200 * (1024 ** 3))
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage):
            check_disk_space(target, required_gb=1)
        assert target.exists()


# ---------------------------------------------------------------------------
# download_nt
# ---------------------------------------------------------------------------

class TestDownloadNt:
    def test_raises_if_updater_not_on_path(self, tmp_path):
        with patch("fillet.dbfetch.shutil.which", return_value=None):
            with pytest.raises(RuntimeError, match="update_blastdb.pl"):
                download_nt(tmp_path)

    def test_raises_on_updater_failure(self, tmp_path):
        with patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/update_blastdb.pl"), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=1)):
            with pytest.raises(RuntimeError, match="did not complete successfully"):
                download_nt(tmp_path)

    def test_success_runs_index_healthcheck_and_taxonomy(self, tmp_path):
        healthcheck_result = {"passed": True, "n_sampled": 10}
        taxonomy_result = {"outdir": tmp_path / "taxonomy", "nodes_path": tmp_path / "taxonomy" / "nodes.dmp",
                            "names_path": tmp_path / "taxonomy" / "names.dmp"}
        with patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/update_blastdb.pl"), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)), \
             patch("fillet.dbfetch.build_nt_accession_index") as mock_index, \
             patch("fillet.dbfetch.check_blast_db_integrity", return_value=healthcheck_result) as mock_check, \
             patch("fillet.dbfetch.format_db_healthcheck_report", return_value="report"), \
             patch("fillet.dbfetch.download_taxonomy", return_value=taxonomy_result) as mock_taxonomy, \
             patch("fillet.dbfetch.build_nt_manifest", return_value=MagicMock()):
            result = download_nt(tmp_path, verbose=False)
        mock_index.assert_called_once()
        mock_check.assert_called_once()
        mock_taxonomy.assert_called_once()
        # default taxonomy_outdir is {outdir}/taxonomy, written with no dated subfolder
        _, kwargs = mock_taxonomy.call_args
        assert mock_taxonomy.call_args[0][0] == tmp_path / "taxonomy"
        assert kwargs["no_date_subdir"] is True
        assert result["healthcheck"] == healthcheck_result
        assert result["taxonomy"] == taxonomy_result

    def test_skip_index_healthcheck_and_taxonomy(self, tmp_path):
        with patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/update_blastdb.pl"), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)), \
             patch("fillet.dbfetch.build_nt_accession_index") as mock_index, \
             patch("fillet.dbfetch.check_blast_db_integrity") as mock_check, \
             patch("fillet.dbfetch.download_taxonomy") as mock_taxonomy, \
             patch("fillet.dbfetch.build_nt_manifest", return_value=MagicMock()):
            result = download_nt(
                tmp_path, verbose=False,
                skip_index=True, skip_healthcheck=True, skip_taxonomy=True,
            )
        mock_index.assert_not_called()
        mock_check.assert_not_called()
        mock_taxonomy.assert_not_called()
        assert result["accession_index_path"] is None
        assert result["healthcheck"] is None
        assert result["taxonomy"] is None

    def test_custom_taxonomy_outdir_passed_through(self, tmp_path):
        custom_dir = tmp_path / "my_taxonomy"
        with patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/update_blastdb.pl"), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)), \
             patch("fillet.dbfetch.build_nt_accession_index"), \
             patch("fillet.dbfetch.check_blast_db_integrity", return_value={"passed": True}), \
             patch("fillet.dbfetch.format_db_healthcheck_report", return_value="report"), \
             patch("fillet.dbfetch.download_taxonomy", return_value={"nodes_path": custom_dir / "nodes.dmp"}) as mock_taxonomy, \
             patch("fillet.dbfetch.build_nt_manifest", return_value=MagicMock()):
            download_nt(tmp_path, verbose=False, taxonomy_outdir=custom_dir)
        assert mock_taxonomy.call_args[0][0] == custom_dir

    def test_verbose_prints_real_snapshot_date_info_with_resolved_date(self, tmp_path):
        """download_nt() must surface the real NT snapshot date it already
        computes internally (via build_nt_manifest -> get_nt_snapshot_date)
        for the manifest -- not just bury it inside build_id. Verifies the
        wiring (real value from manifest.source passed through) rather than
        re-testing _print_nt_snapshot_date_info's own print/warn logic,
        which TestPrintNtSnapshotDateInfo below covers directly."""
        fake_manifest = MagicMock()
        fake_manifest.source = {"nt_snapshot_date": "2026-07-20"}
        taxonomy_result = {"nodes_path": tmp_path / "taxonomy" / "nodes.dmp"}
        with patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/update_blastdb.pl"), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)), \
             patch("fillet.dbfetch.build_nt_accession_index"), \
             patch("fillet.dbfetch.check_blast_db_integrity", return_value={"passed": True}), \
             patch("fillet.dbfetch.format_db_healthcheck_report", return_value="report"), \
             patch("fillet.dbfetch.download_taxonomy", return_value=taxonomy_result), \
             patch("fillet.dbfetch.build_nt_manifest", return_value=fake_manifest), \
             patch("fillet.dbfetch._print_nt_snapshot_date_info") as mock_print_info:
            download_nt(tmp_path, verbose=True)
        mock_print_info.assert_called_once_with(tmp_path, "2026-07-20")

    def test_non_verbose_does_not_print_snapshot_date_info(self, tmp_path):
        fake_manifest = MagicMock()
        fake_manifest.source = {"nt_snapshot_date": "2026-07-20"}
        with patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/update_blastdb.pl"), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)), \
             patch("fillet.dbfetch.build_nt_accession_index"), \
             patch("fillet.dbfetch.check_blast_db_integrity", return_value={"passed": True}), \
             patch("fillet.dbfetch.format_db_healthcheck_report", return_value="report"), \
             patch("fillet.dbfetch.download_taxonomy", return_value={"nodes_path": tmp_path / "taxonomy" / "nodes.dmp"}), \
             patch("fillet.dbfetch.build_nt_manifest", return_value=fake_manifest), \
             patch("fillet.dbfetch._print_nt_snapshot_date_info") as mock_print_info:
            download_nt(tmp_path, verbose=False)
        mock_print_info.assert_not_called()


class TestDownloadTaxonomy:
    def test_downloads_and_extracts_expected_files(self, tmp_path):
        def fake_urlretrieve(url, tarball_path, reporthook=None):
            if reporthook:
                reporthook(1, 100, 100)
            Path(tarball_path).write_bytes(b"fake")

        fake_members = ["nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp", "citations.dmp"]

        class _FakeMember:
            def __init__(self, name):
                self.name = name
                self.size = 123

        class _FakeTarfile:
            def __enter__(self):
                return self

            def __exit__(self, *a):
                return False

            def getmembers(self):
                return [_FakeMember(n) for n in fake_members]

            def extract(self, member, path):
                (Path(path) / member.name).write_text("x")

        with patch("urllib.request.urlretrieve", side_effect=fake_urlretrieve), \
             patch("tarfile.open", return_value=_FakeTarfile()):
            result = download_taxonomy(tmp_path, no_date_subdir=True, verbose=False)

        assert result["nodes_path"] == tmp_path / "nodes.dmp"
        assert result["names_path"] == tmp_path / "names.dmp"
        assert (tmp_path / "nodes.dmp").exists()
        assert (tmp_path / "merged.dmp").exists()
        assert not (tmp_path / "citations.dmp").exists()  # not in the extracted-files set
        assert not (tmp_path / "taxdump.tar.gz").exists()  # deleted by default

    def test_no_date_subdir_false_creates_dated_directory(self, tmp_path):
        from datetime import date

        with patch("urllib.request.urlretrieve"), \
             patch("tarfile.open") as mock_tarfile_open:
            _configure_fake_tarfile_extracts_taxonomy_files(mock_tarfile_open)
            result = download_taxonomy(tmp_path, no_date_subdir=False, keep_tarball=True, verbose=False)
        assert result["outdir"] == tmp_path / date.today().isoformat()

    def test_keep_tarball(self, tmp_path):
        def fake_urlretrieve(url, tarball_path, reporthook=None):
            Path(tarball_path).write_bytes(b"fake")

        with patch("urllib.request.urlretrieve", side_effect=fake_urlretrieve), \
             patch("tarfile.open") as mock_tarfile_open:
            _configure_fake_tarfile_extracts_taxonomy_files(mock_tarfile_open)
            download_taxonomy(tmp_path, no_date_subdir=True, keep_tarball=True, verbose=False)
        assert (tmp_path / "taxdump.tar.gz").exists()

    def test_raises_when_nodes_or_names_missing_after_extraction(self, tmp_path):
        """Real gap: the tar-extraction loop never verified nodes.dmp/
        names.dmp actually landed on disk -- it unconditionally printed
        "Done." and returned the expected paths regardless. Must now raise
        TaxonomyExtractionError instead of silently returning paths to
        nonexistent files, and must leave the tarball in place (regardless
        of keep_tarball) for inspection."""
        def fake_urlretrieve(url, tarball_path, reporthook=None):
            Path(tarball_path).write_bytes(b"fake")

        with patch("urllib.request.urlretrieve", side_effect=fake_urlretrieve), \
             patch("tarfile.open") as mock_tarfile_open:
            # Only names.dmp actually gets written -- nodes.dmp is missing.
            _configure_fake_tarfile_extracts_taxonomy_files(mock_tarfile_open, names=("names.dmp",))
            with pytest.raises(TaxonomyExtractionError, match="nodes.dmp"):
                download_taxonomy(tmp_path, no_date_subdir=True, keep_tarball=False, verbose=False)
        assert (tmp_path / "taxdump.tar.gz").exists(), \
            "tarball must be preserved for inspection when extraction verification fails"


class TestPrintDownloadNtNextSteps:
    def test_fills_in_real_paths_when_available(self, tmp_path, capsys):
        _print_download_nt_next_steps(
            tmp_path,
            accession_index_path=tmp_path / "nt_accession_index.tsv.gz",
            taxonomy={"nodes_path": tmp_path / "taxonomy" / "nodes.dmp"},
        )
        out = capsys.readouterr().out
        assert "fillet build-kraken-db" in out
        assert str(tmp_path / "nt_accession_index.tsv.gz") in out
        assert str(tmp_path / "taxonomy" / "nodes.dmp") in out
        assert str(tmp_path) in out  # --blast-db-dir

    def test_placeholders_when_steps_were_skipped(self, tmp_path, capsys):
        _print_download_nt_next_steps(tmp_path, accession_index_path=None, taxonomy=None)
        out = capsys.readouterr().out
        assert "--skip-taxonomy" in out or "update-taxonomy" in out
        assert "--skip-index" in out or "build-nt-index" in out


class TestPrintNtSnapshotDateInfo:
    """Real bug this fixes: download_nt() already computed the real NT
    snapshot date internally (via build_nt_manifest -> get_nt_snapshot_date)
    but never surfaced it clearly to the operator -- it was buried inside an
    opaque build_id string, so a directory literally named 2026-07-27 (whose
    real snapshot was Jul 20, 2026) went unnoticed. This is print/warn only;
    it must never rename or otherwise touch the directory."""

    def test_prints_real_snapshot_date_line(self, tmp_path, capsys):
        outdir = tmp_path / "my_nt_copy"
        _print_nt_snapshot_date_info(outdir, "2026-07-20")
        out = capsys.readouterr().out
        assert "Real NT snapshot date (from BLAST DB metadata): 2026-07-20" in out

    def test_warns_when_date_shaped_dirname_mismatches_real_date(self, tmp_path, capsys):
        # The exact real-world incident: a directory named 2026-07-27 whose
        # real embedded snapshot date was actually 2026-07-20.
        outdir = tmp_path / "2026-07-27"
        _print_nt_snapshot_date_info(outdir, "2026-07-20")
        out = capsys.readouterr().out
        assert "WARNING" in out
        assert "2026-07-20" in out
        assert "2026-07-27" in out
        assert "mv " in out  # suggested rename, never executed
        # Must never actually perform the rename it suggests.
        assert outdir.name == "2026-07-27"

    def test_no_warning_when_date_shaped_dirname_matches_real_date(self, tmp_path, capsys):
        outdir = tmp_path / "2026-07-20"
        _print_nt_snapshot_date_info(outdir, "2026-07-20")
        out = capsys.readouterr().out
        assert "WARNING" not in out
        assert "Real NT snapshot date (from BLAST DB metadata): 2026-07-20" in out

    def test_no_warning_when_dirname_is_not_date_shaped(self, tmp_path, capsys):
        outdir = tmp_path / "my_nt_copy"
        _print_nt_snapshot_date_info(outdir, "2026-07-20")
        out = capsys.readouterr().out
        assert "WARNING" not in out
        assert "Real NT snapshot date (from BLAST DB metadata): 2026-07-20" in out

    def test_unresolved_snapshot_date_prints_note_and_never_warns(self, tmp_path, capsys):
        # Even a date-shaped dirname must not trigger the mismatch warning
        # when there's nothing real to compare it against.
        outdir = tmp_path / "2026-07-27"
        _print_nt_snapshot_date_info(outdir, None)
        out = capsys.readouterr().out
        assert "unresolved" in out
        assert "WARNING" not in out
        assert "Real NT snapshot date (from BLAST DB metadata)" not in out


class TestBuildNtIndexStandalone:
    """build_nt_index_standalone() is the 'fillet build-nt-index' CLI
    command's implementation (cf07910's live-TUI-progress feature) -- unlike
    download_nt()/build_kraken_db()/check_blast_db_integrity() (each with
    extensive dedicated coverage), this thin wrapper around
    build_nt_accession_index() had zero direct tests."""

    def test_default_output_path_derived_from_blast_db_dir(self, tmp_path):
        with patch("fillet.dbfetch.build_nt_accession_index") as mock_index:
            mock_index.return_value = tmp_path / "nt_accession_index.tsv.gz"
            result = build_nt_index_standalone(tmp_path, verbose=False)
        args, kwargs = mock_index.call_args
        assert kwargs["output_path"] == tmp_path / "nt_accession_index.tsv.gz"
        assert result == tmp_path / "nt_accession_index.tsv.gz"

    def test_custom_output_path_passed_through(self, tmp_path):
        custom_output = tmp_path / "custom" / "index.tsv.gz"
        with patch("fillet.dbfetch.build_nt_accession_index") as mock_index:
            mock_index.return_value = custom_output
            build_nt_index_standalone(tmp_path, output_path=custom_output, verbose=False)
        args, kwargs = mock_index.call_args
        assert kwargs["output_path"] == custom_output

    def test_custom_output_path_as_string_is_converted_to_path(self, tmp_path):
        """The real caller (``fillet build-nt-index``'s CLI handler) always
        passes ``args.output`` -- a plain argparse string, never a ``Path``
        -- so the ``str`` branch of ``Path(output_path) if output_path else
        ...`` is the one production traffic actually exercises, not the
        ``Path``-object case above."""
        custom_output_str = str(tmp_path / "custom" / "index.tsv.gz")
        with patch("fillet.dbfetch.build_nt_accession_index") as mock_index:
            mock_index.return_value = Path(custom_output_str)
            build_nt_index_standalone(tmp_path, output_path=custom_output_str, verbose=False)
        args, kwargs = mock_index.call_args
        assert kwargs["output_path"] == Path(custom_output_str)
        assert isinstance(kwargs["output_path"], Path)

    def test_passes_verbose_and_a_live_display_through(self, tmp_path):
        with patch("fillet.dbfetch.build_nt_accession_index") as mock_index:
            mock_index.return_value = tmp_path / "nt_accession_index.tsv.gz"
            build_nt_index_standalone(tmp_path, verbose=False)
        args, kwargs = mock_index.call_args
        assert args[0] == tmp_path
        assert kwargs["verbose"] is False
        assert kwargs["display"] is not None

    def test_display_stopped_even_when_build_raises(self, tmp_path):
        """The LiveBatchDisplay is started before build_nt_accession_index()
        runs and stopped in a finally block -- a failed build must not leave
        the footer/scroll-region reservation dangling."""
        fake_display = MagicMock()
        with patch("fillet.dbfetch.build_nt_accession_index", side_effect=RuntimeError("boom")), \
             patch("fillet.dbfetch.LiveBatchDisplay", return_value=fake_display):
            with pytest.raises(RuntimeError, match="boom"):
                build_nt_index_standalone(tmp_path, verbose=False)
        fake_display.start.assert_called_once()
        fake_display.stop.assert_called_once()


# ---------------------------------------------------------------------------
# build_kraken_db
# ---------------------------------------------------------------------------

class TestBuildKrakenDb:
    def test_insufficient_disk_space_raises_before_any_work(self, tmp_path):
        fake_usage = MagicMock(free=1 * (1024 ** 3))
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted") as mock_extract:
            with pytest.raises(InsufficientDiskSpaceError):
                build_kraken_db(
                    tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                    tier="hpc", verbose=False,
                )
        mock_extract.assert_not_called()

    def test_excludes_synthetic_construct_taxids(self, tmp_path):
        # taxid "999" sits under the artificial-sequences subtree (81077) and
        # must never reach extract_sequences_tier_sorted's taxid set.
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        fake_children = {"81077": ["999"]}
        build_calls = []
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index",
                   return_value={"1234": [], "999": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value=fake_children), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})) as mock_extract, \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="workstation", verbose=False,
            )
        called_taxids = mock_extract.call_args.kwargs["taxids"]
        assert "999" not in called_taxids
        assert "1234" in called_taxids

    def test_uses_kraken_screening_ref_mode(self, tmp_path):
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})) as mock_extract, \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="workstation", verbose=False,
            )
        assert mock_extract.call_args.kwargs["ref_mode"] == "kraken-screening"

    def test_work_on_disk_passed_by_default(self, tmp_path):
        """work_on_disk defaults to True, matching the original (unconditional)
        behavior before the parameter existed."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", verbose=False,
            )
        build_cmd = build_calls[0]
        assert "--work-on-disk" in build_cmd
        assert "--max-db-size" not in build_cmd  # hpc tier = 0 = no shrink

    def test_jellyfish_bin_passed_explicitly(self, tmp_path):
        """Real bug found 2026-09-07 via the first-ever real end-to-end run
        of build_kraken_db(): krakenuniq-build's own build_db.sh (v1.0.4-4)
        references $JELLYFISH_BIN unguarded under `set -u` -- when
        --jellyfish-bin is never passed, the variable is never declared and
        the script crashes with "unbound variable" instead of reaching its
        own "default to plain 'jellyfish'" fallback line. Must always be
        resolved via shutil.which() and passed explicitly."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []

        def fake_which(name):
            return {"krakenuniq-build": "/usr/bin/krakenuniq-build",
                    "jellyfish": "/usr/bin/jellyfish"}.get(name)

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", side_effect=fake_which), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", verbose=False,
            )
        build_cmd = build_calls[0]
        assert "--jellyfish-bin" in build_cmd
        assert build_cmd[build_cmd.index("--jellyfish-bin") + 1] == "/usr/bin/jellyfish"

    def test_missing_jellyfish_raises_before_any_build_work(self, tmp_path):
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))

        def fake_which(name):
            return {"krakenuniq-build": "/usr/bin/krakenuniq-build"}.get(name)  # jellyfish: None

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.shutil.which", side_effect=fake_which), \
             patch("fillet.dbfetch.subprocess.run") as mock_run:
            with pytest.raises(RuntimeError, match="jellyfish"):
                build_kraken_db(
                    tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                    tier="hpc", verbose=False,
                )
        mock_run.assert_not_called()

    def test_auto_name_db_dir_appends_generated_name(self, tmp_path):
        """auto_name_db_dir=True treats db_dir as a PARENT and auto-names the
        real build directory using the real NT snapshot date -- added
        2026-09-07 so a directory name always tells you which NT snapshot
        went in, without a user having to hand-craft this themselves."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        info_result = MagicMock(returncode=0, stdout="Date: Jul 20, 2026  7:46 PM\n")
        build_calls = []

        def fake_run(cmd, **kw):
            return info_result if "-info" in cmd else MagicMock(returncode=0)

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest") as mock_manifest, \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            mock_manifest.return_value = MagicMock()
            build_kraken_db(
                tmp_path, "blastdb/2026-07-27", "nodes.dmp", "index.tsv.gz",
                tier="hpc", auto_name_db_dir=True, verbose=False,
            )
        expected_dir = tmp_path / "KrakenUniq-RefKingKeep_NT2026-07-20"
        assert expected_dir.exists()
        assert mock_manifest.call_args.kwargs["nt_snapshot_date"] == "2026-07-20"

    def test_captures_seqid2taxid_fingerprint_before_clean_and_passes_through(self, tmp_path):
        """Real bug fixed 2026-09-11: krakenuniq-build --clean deletes
        seqid2taxid.map, and build_kraken_manifest() is only ever called
        AFTER --clean runs -- so without this capture, the manifest always
        recorded exists:false for this file, identically for a healthy build
        and the catastrophic all-unclassified one. build_kraken_db() must
        fingerprint the file itself right after --build (while it still
        exists) and pass that through to build_kraken_manifest()."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))

        def fake_run(cmd, **kw):
            return MagicMock(returncode=0)

        def on_build_call(cmd):
            db_dir = Path(cmd[cmd.index("--db") + 1]) if "--db" in cmd else tmp_path / "db"
            (tmp_path / "db").mkdir(parents=True, exist_ok=True)
            (tmp_path / "db" / "seqid2taxid.map").write_text("1234\t9606\n")

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest") as mock_manifest, \
             patch("fillet.dbfetch._run_krakenuniq_build_live",
                   side_effect=_make_fake_build_live([], on_call=on_build_call)), \
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            mock_manifest.return_value = MagicMock()
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", verbose=False,
            )
        fp = mock_manifest.call_args.kwargs["seqid2taxid_fingerprint"]
        assert fp is not None
        assert fp["exists"] is True

    def test_auto_name_db_dir_with_prefix_and_suffix(self, tmp_path):
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        info_result = MagicMock(returncode=0, stdout="Date: Jul 20, 2026  7:46 PM\n")
        build_calls = []

        def fake_run(cmd, **kw):
            return info_result if "-info" in cmd else MagicMock(returncode=0)

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            build_kraken_db(
                tmp_path, "blastdb/2026-07-27", "nodes.dmp", "index.tsv.gz",
                tier="hpc", auto_name_db_dir=True,
                db_name_prefix="myproj", db_name_suffix="v2", verbose=False,
            )
        expected_dir = tmp_path / "myproj_KrakenUniq-RefKingKeep_NT2026-07-20_v2"
        assert expected_dir.exists()

    def test_auto_name_db_dir_raises_when_date_unresolvable(self, tmp_path):
        """Auto-naming without a trustworthy date would defeat its own
        purpose -- must fail loud, not silently fall back to today's date."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.shutil.which", return_value=None):
            with pytest.raises(Exception, match="snapshot date"):
                build_kraken_db(
                    tmp_path, "not-a-date-dir", "nodes.dmp", "index.tsv.gz",
                    tier="hpc", auto_name_db_dir=True, verbose=False,
                )

    def test_db_dir_used_literally_when_auto_name_disabled(self, tmp_path):
        """Default behavior (auto_name_db_dir=False) must be completely
        unchanged -- db_dir is used exactly as given."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []

        def fake_which(name):
            return {"krakenuniq-build": "/usr/bin/krakenuniq-build",
                    "jellyfish": "/usr/bin/jellyfish"}.get(name)  # blastdbcmd: None

        def fake_run(cmd, **kw):
            return MagicMock(returncode=0)

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", side_effect=fake_which), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            build_kraken_db(
                tmp_path / "my-exact-dir", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", verbose=False,
            )
        assert (tmp_path / "my-exact-dir").exists()
        assert not (tmp_path / "my-exact-dir" / "KrakenUniq-RefKingKeep_NT2026-07-27").exists()

    def test_work_on_disk_false_omits_the_flag(self, tmp_path):
        """work_on_disk=False lets krakenuniq-build use its default
        RAM-resident (-M) mode instead -- added 2026-09-06 after real evidence
        this may be dramatically faster for set_lcas (see
        project_krakenuniq_screening_reduction_and_dbtools_2026-09-03 memory);
        not yet the default, opt-in only."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", work_on_disk=False, verbose=False,
            )
        build_cmd = build_calls[0]
        assert "--work-on-disk" not in build_cmd

    def test_max_db_size_passed_for_shrinking_tier(self, tmp_path):
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="workstation", verbose=False,
            )
        build_cmd = build_calls[0]
        assert "--max-db-size" in build_cmd
        idx = build_cmd.index("--max-db-size")
        assert build_cmd[idx + 1] == str(_KRAKEN_BUILD_TIERS["workstation"].max_db_size_gb)

    def test_clean_runs_after_build(self, tmp_path):
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        run_calls = []
        build_calls = []

        def fake_run(cmd, **kw):
            run_calls.append(cmd)
            return MagicMock(returncode=0)

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="server", verbose=False,
            )
        # The build step itself no longer goes through subprocess.run (see
        # _run_krakenuniq_build_live, mocked above) -- run_calls now only
        # ever contains the --clean call.
        assert "--clean" in run_calls[-1]

    def test_removes_stale_database0_kdb_after_clean(self, tmp_path):
        """Real gap found 2026-09-09 in a production build: krakenuniq-build's
        own --clean does not remove database0.kdb (the pre-finalization
        intermediate copy of database.kdb) -- confirmed via `stat` that it
        survives as a separate-inode ~730GB file, inflating post-clean disk
        footprint to ~1.9x the final DB size instead of the intended ~1.2x.
        build_kraken_db() must remove it itself after --clean runs."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        db_dir = tmp_path / "db"
        db_dir.mkdir()
        stale_db0 = db_dir / "database0.kdb"
        stale_db0.write_bytes(b"stale intermediate")
        (db_dir / "database.kdb").write_bytes(b"finalized")

        build_calls = []
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            # force=True: this test pre-populates db_dir with
            # database0.kdb/database.kdb to simulate the on-disk state right
            # after a (here, mocked) --build step, which the
            # existing-build-directory guard added 2026-09-12 would
            # otherwise (correctly) refuse to build into.
            build_kraken_db(
                db_dir, "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="server", force=True, verbose=False,
            )
        assert not stale_db0.exists(), "database0.kdb must be removed after --clean"
        assert (db_dir / "database.kdb").exists(), "finalized database.kdb must survive"

    def test_missing_database0_kdb_is_not_an_error(self, tmp_path):
        """Older/differently-configured krakenuniq-build runs may not leave a
        database0.kdb behind at all -- the post-clean removal must be a no-op
        in that case, not an error."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="server", verbose=False,
            )

    def test_clean_step_failure_converted_to_runtime_error(self, tmp_path):
        """The --build step's own failure is deliberately converted to a
        clean RuntimeError (returncode != 0 check above) -- but the --clean
        step used a bare subprocess.run(..., check=True) with no equivalent
        conversion, so its failure raised an uncaught
        subprocess.CalledProcessError (a raw traceback) instead of a clean
        ERROR message. Must be wrapped the same way."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []

        def fake_run(cmd, **kw):
            if "--clean" in cmd:
                raise subprocess.CalledProcessError(returncode=137, cmd=cmd)
            return MagicMock(returncode=0)

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            with pytest.raises(RuntimeError, match="--clean") as excinfo:
                build_kraken_db(
                    tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                    tier="hpc", verbose=False,
                )
        # Must be a clean RuntimeError, not the raw CalledProcessError itself.
        assert not isinstance(excinfo.value, subprocess.CalledProcessError)

    def test_n_threads_default_survives_none_cpu_count(self, tmp_path):
        """os.cpu_count() can return None on some containerized/restricted
        platforms -- the 80%-of-CPU thread default must not crash with
        TypeError in that case (`None * 0.8`), matching cli.py's own
        `(os.cpu_count() or 4)` guard used for this exact same convention."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.os.cpu_count", return_value=None), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", threads=None, verbose=False,
            )
        build_cmd = build_calls[0]
        idx = build_cmd.index("--threads")
        assert build_cmd[idx + 1] == "4"

    def test_raises_if_krakenuniq_build_not_on_path(self, tmp_path):
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.shutil.which", return_value=None):
            with pytest.raises(RuntimeError, match="krakenuniq-build"):
                build_kraken_db(
                    tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                    tier="server", verbose=False,
                )

    def test_writes_real_seqid2taxid_map_matching_header_format(self, tmp_path):
        """Real bug found 2026-09-08 via a real overnight end-to-end run:
        build_kraken_db() never wrote a seqid2taxid.map, so krakenuniq-build's
        set_lcas got 0 real taxid mappings and the build self-reported
        "3,273,146 sequences unclassified (100.00%)". The map's key must
        exactly match the FASTA header token blastdbcmd writes
        (">%a|taxid:%T", i.e. "ACCESSION|taxid:N" with no separating space)
        -- confirmed against krakenuniq's own error text ("Didn't find
        taxonomy ID mapping for sequence ACCESSION|taxid:N")."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []

        def fake_extract(*a, accession_taxid_out=None, **kw):
            if accession_taxid_out is not None:
                accession_taxid_out["NC_100001.1"] = "111"
                accession_taxid_out["KJ200002.1"] = "222"
            return (2, {})

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", side_effect=fake_extract), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", verbose=False,
            )
        map_path = tmp_path / "db" / "seqid2taxid.map"
        assert map_path.exists()
        lines = sorted(map_path.read_text().splitlines())
        assert lines == sorted([
            "NC_100001.1|taxid:111\t111",
            "KJ200002.1|taxid:222\t222",
        ])

    def test_does_not_pass_taxids_for_genome_or_sequence_flags(self, tmp_path):
        """--taxids-for-genomes/--taxids-for-sequences don't mean "read taxid
        from header" (despite the names) -- per krakenuniq-build --help they
        assign brand-new synthetic per-genome/per-sequence taxids LAYERED ON
        TOP of an existing real seqid2taxid.map. Passing them compounded the
        empty-map bug (with no real map, krakenuniq-build hit "No ID mappings
        present!!" immediately). A screening DB has no use for this
        finer-than-species resolution, so these must not be passed."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", verbose=False,
            )
        build_cmd = build_calls[0]
        assert "--taxids-for-genomes" not in build_cmd
        assert "--taxids-for-sequences" not in build_cmd

    def test_raises_when_build_report_shows_mapping_failure(self, tmp_path):
        """Real functional check, not just rc=0 -- the exact gap that let the
        empty-seqid2taxid.map bug ship unnoticed through a full 15h build.
        If krakenuniq-build's own database.report.tsv shows the library came
        out mostly unclassified, build_kraken_db() must raise rather than
        silently completing (and must not proceed to --clean, which would
        delete the evidence)."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        run_calls = []

        def fake_run(cmd, **kw):
            run_calls.append(cmd)
            return MagicMock(returncode=0)

        def fake_build_live(cmd, display, n_expected_seqs, verbose=True):
            db_dir = Path(cmd[cmd.index("--db") + 1])
            (db_dir / "database.report.tsv").write_text(
                "# KrakenUniq v1.0.4\n"
                "%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\ttaxName\n"
                "100\t100\t100\t1000\t1.0\t0.5\t0\tno rank\tunclassified\n"
            )
            return 0

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=fake_build_live), \
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            with pytest.raises(KrakenBuildMappingFailedError, match="unclassified"):
                build_kraken_db(
                    tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                    tier="hpc", verbose=False,
                )
        assert not any("--clean" in c for c in run_calls), \
            "must not clean up (destroy evidence) after a detected mapping failure"


class TestExistingBuildDirectoryGuard:
    """Regression tests for the real gap found 2026-09-12: with
    auto_name_db_dir's default empty prefix/suffix,
    generate_kraken_db_name() is fully deterministic from the NT snapshot
    date alone, but nothing checked whether the resolved db_dir already had
    a previous build before proceeding -- mkdir(exist_ok=True) would succeed
    silently, seqid2taxid.map would be reopened "w" (overwriting it), and
    krakenuniq-build --build would re-run in a directory that may already
    hold a prior ~20-24h build."""

    def test_find_existing_kraken_build_artifacts_empty_dir(self, tmp_path):
        assert _find_existing_kraken_build_artifacts(tmp_path) == []

    def test_find_existing_kraken_build_artifacts_detects_database_kdb(self, tmp_path):
        (tmp_path / "database.kdb").write_bytes(b"x")
        assert "database.kdb" in _find_existing_kraken_build_artifacts(tmp_path)

    def test_build_kraken_db_refuses_when_db_dir_has_prior_build(self, tmp_path):
        db_dir = tmp_path / "db"
        db_dir.mkdir()
        (db_dir / "database.kdb").write_bytes(b"prior build")
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted") as mock_extract:
            with pytest.raises(ExistingBuildDirectoryError, match="database.kdb"):
                build_kraken_db(
                    db_dir, "blastdb", "nodes.dmp", "index.tsv.gz",
                    tier="hpc", verbose=False,
                )
        mock_extract.assert_not_called()

    def test_build_kraken_db_force_true_proceeds_despite_prior_build(self, tmp_path):
        db_dir = tmp_path / "db"
        db_dir.mkdir()
        (db_dir / "database.kdb").write_bytes(b"prior build")
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        build_calls = []

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})), \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
             patch("fillet.dbfetch._run_krakenuniq_build_live", side_effect=_make_fake_build_live(build_calls)), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)):
            build_kraken_db(
                db_dir, "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", force=True, verbose=False,
            )
        assert len(build_calls) == 1

    def test_auto_name_db_dir_refuses_when_generated_dir_already_has_prior_build(self, tmp_path):
        """The exact real scenario H3 describes: auto_name_db_dir's default
        empty prefix/suffix makes the generated directory name fully
        deterministic from the NT snapshot date alone -- a second run
        against the same snapshot must not silently re-enter (and start
        overwriting) a directory that already has a build in it."""
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        info_result = MagicMock(returncode=0, stdout="Date: Jul 20, 2026  7:46 PM\n")

        def fake_run(cmd, **kw):
            return info_result if "-info" in cmd else MagicMock(returncode=0)

        generated_dir = tmp_path / "KrakenUniq-RefKingKeep_NT2026-07-20"
        generated_dir.mkdir(parents=True)
        (generated_dir / "seqid2taxid.map").write_text("1234\t9606\n")

        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted") as mock_extract, \
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            with pytest.raises(ExistingBuildDirectoryError, match="seqid2taxid.map"):
                build_kraken_db(
                    tmp_path, "blastdb/2026-07-27", "nodes.dmp", "index.tsv.gz",
                    tier="hpc", auto_name_db_dir=True, verbose=False,
                )
        mock_extract.assert_not_called()


class TestCheckBuildClassifiedSequences:
    """Unit tests for _check_build_classified_sequences, the real
    functional-check gap-closer added 2026-09-08 after a real overnight
    build silently completed (rc=0) with 100% of its library unclassified
    due to the seqid2taxid.map bug -- nothing had ever read this report file
    programmatically before."""

    def _write_report(self, tmp_path, unclassified_reads, total_reads):
        report = tmp_path / "database.report.tsv"
        classified_reads = total_reads - unclassified_reads
        lines = [
            "# KrakenUniq v1.0.4 DATE:2026-09-08T00:00:00Z DB:. DB_SIZE:1 WD:.",
            "# CL:krakenuniq --preload --db . --report-file database.report.tsv",
            "%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\ttaxName",
        ]
        if unclassified_reads:
            pct = 100 * unclassified_reads / total_reads
            lines.append(f"{pct:.2f}\t{unclassified_reads}\t{unclassified_reads}\t1\t1.0\t1.0\t0\tno rank\tunclassified")
        if classified_reads:
            pct = 100 * classified_reads / total_reads
            lines.append(f"{pct:.2f}\t{classified_reads}\t{classified_reads}\t1\t1.0\t1.0\t9606\tspecies\tHomo sapiens")
        report.write_text("\n".join(lines) + "\n")
        return report

    def test_raises_on_total_mapping_failure(self, tmp_path):
        self._write_report(tmp_path, unclassified_reads=100, total_reads=100)
        with pytest.raises(KrakenBuildMappingFailedError, match="100.0%"):
            _check_build_classified_sequences(tmp_path)

    def test_no_raise_on_tiny_expected_unclassified_fraction(self, tmp_path):
        """A real full-NT-scope library has a tiny, expected number of
        accessions blastdbcmd itself can't resolve a taxid for (confirmed:
        5 of 3,273,146, ~0.00015%) -- must not false-positive on that."""
        self._write_report(tmp_path, unclassified_reads=5, total_reads=3_273_146)
        _check_build_classified_sequences(tmp_path)  # must not raise

    def test_no_raise_when_report_missing(self, tmp_path):
        """Report generation failing/missing isn't itself grounds to fail an
        otherwise-rc=0 build -- older krakenuniq-build versions may not
        always produce this file."""
        _check_build_classified_sequences(tmp_path)  # no database.report.tsv here at all

    def test_no_raise_on_zero_unclassified(self, tmp_path):
        self._write_report(tmp_path, unclassified_reads=0, total_reads=100)
        _check_build_classified_sequences(tmp_path)  # must not raise

    def test_boundary_just_above_threshold_raises(self, tmp_path):
        self._write_report(tmp_path, unclassified_reads=2, total_reads=100)  # 2% > 1%
        with pytest.raises(KrakenBuildMappingFailedError):
            _check_build_classified_sequences(tmp_path)

    def test_boundary_at_threshold_does_not_raise(self, tmp_path):
        self._write_report(tmp_path, unclassified_reads=1, total_reads=100)  # 1% == threshold
        _check_build_classified_sequences(tmp_path)  # must not raise

    def test_uses_exclusive_taxreads_not_clade_cumulative_reads(self, tmp_path):
        """Regression test for a real bug: krakenuniq's report.tsv 'reads'
        column (index 2) is clade-CUMULATIVE (includes every descendant
        taxon's reads too), so summing it double/triple/N-counts most reads
        up the whole ancestor chain to 'root' -- confirmed on a real
        production report this inflated total_reads ~19.8x. Column 3
        ('taxReads') is the exclusive per-taxon count and is the one whose
        sum across all rows equals the true total exactly once. This
        fixture's 'root' row mimics that real shape (huge cumulative reads,
        tiny taxReads) -- the old (buggy) code would compute a fraction far
        below the real one and silently miss a real mapping failure."""
        report = tmp_path / "database.report.tsv"
        report.write_text(
            "# KrakenUniq v1.0.4 DATE:2026-09-08T00:00:00Z DB:. DB_SIZE:1 WD:.\n"
            "# CL:krakenuniq --preload --db . --report-file database.report.tsv\n"
            "%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\ttaxName\n"
            # unclassified: reads == taxReads (a real leaf pseudo-node)
            "50.00\t50\t50\t1\t1.0\t1.0\t0\tno rank\tunclassified\n"
            # root: reads is the whole-library clade-cumulative count (100),
            # but its OWN taxReads (exclusive) is 0 -- everything below it
            # was assigned more specifically.
            "100.0\t100\t0\t1\t1.0\t1.0\t1\tno rank\troot\n"
            # one real taxon: exclusive taxReads=50, so exclusive total is
            # 50 (unclassified) + 0 (root) + 50 (taxon) = 100, giving the
            # true 50% unclassified fraction -- above the 1% threshold.
            "50.00\t50\t50\t1\t1.0\t1.0\t9606\tspecies\tHomo sapiens\n"
        )
        with pytest.raises(KrakenBuildMappingFailedError, match="50.0%"):
            _check_build_classified_sequences(tmp_path)


# ---------------------------------------------------------------------------
# krakenuniq-build live progress parsing (_parse_kraken_build_chunk /
# _run_krakenuniq_build_live) -- added so fillet build-kraken-db shows a real
# live stage/percentage for krakenuniq-build's own internal steps instead of
# being a multi-hour opaque single subprocess.run() call. krakenuniq-build's
# stdout DOES carry real, parseable progress (jellyfish's own "NN%" meter,
# and critically "Processed N sequences" during set_lcas) -- confirmed
# against a real completed production build's log this session, just never
# previously captured/parsed.
# ---------------------------------------------------------------------------

class _FakeDisplay:
    """Records set_db_substage_label/set_db_substage_progress calls without
    any real LiveBatchDisplay machinery (no TTY/threading) -- for focused
    unit tests of the pure-function parser."""

    def __init__(self):
        self.labels = []
        self.progress = []  # (pct, note) tuples

    def set_db_substage_label(self, label):
        self.labels.append(label)

    def set_db_substage_progress(self, pct, note=""):
        self.progress.append((pct, note))


class TestParseKrakenBuildChunk:
    def test_jellyfish_stage_transition_sets_label(self):
        display = _FakeDisplay()
        state = {"stage": "krakenuniq-build: starting"}
        _parse_kraken_build_chunk("Creating k-mer set (step 1 of 6)...", state, display, 1000)
        assert "jellyfish" in display.labels[-1]
        assert "jellyfish" in state["stage"]

    def test_jellyfish_percent_only_parsed_during_jellyfish_stage(self):
        display = _FakeDisplay()
        state = {"stage": "krakenuniq-build: starting"}
        # A stray "%" before the jellyfish stage has even started must not be
        # misread as jellyfish's own meter.
        _parse_kraken_build_chunk("   42K .......... ..........  42%  1.2M 3s", state, display, 1000)
        assert display.progress == []

        _parse_kraken_build_chunk("Creating k-mer set (step 1 of 6)...", state, display, 1000)
        display.progress.clear()
        _parse_kraken_build_chunk("   42K .......... ..........  42%  1.2M 3s", state, display, 1000)
        assert display.progress[-1][0] == 42.0

    def test_jellyfish_percent_uses_last_percent_on_line(self):
        """jellyfish's real meter format has multiple numbers on one line
        (byte offset, running total) -- only the trailing running-total %
        (the LAST %-match) is the real completion fraction."""
        display = _FakeDisplay()
        state = {"stage": "krakenuniq-build: jellyfish k-mer counting"}
        _parse_kraken_build_chunk("   42K .......... .......... .......... .......... ..........  17%  1.2M 3s",
                                   state, display, 1000)
        assert display.progress[-1][0] == 17.0

    def test_processed_sequences_computes_percent_against_expected_total(self):
        display = _FakeDisplay()
        state = {"stage": "krakenuniq-build: set_lcas -- building LCA database"}
        _parse_kraken_build_chunk("Processed 500 sequences", state, display, 1000)
        pct, note = display.progress[-1]
        assert pct == 50.0
        assert "500" in note and "1,000" in note

    def test_processed_sequences_clamped_if_it_overshoots_expected_total(self):
        """A real library can have a handful more/fewer processed-lines than
        the extraction step's own n_seqs in edge cases -- must clamp to 100%,
        never show e.g. 103%."""
        display = _FakeDisplay()
        state = {"stage": "set_lcas"}
        _parse_kraken_build_chunk("Processed 1030 sequences", state, display, 1000)
        assert display.progress[-1][0] == 100.0

    def test_no_percent_computed_when_expected_total_unknown(self):
        display = _FakeDisplay()
        state = {"stage": "set_lcas"}
        _parse_kraken_build_chunk("Processed 500 sequences", state, display, 0)
        assert display.progress == []

    def test_self_check_classified_percent_uses_krakens_own_reported_percent(self):
        display = _FakeDisplay()
        state = {"stage": "krakenuniq-build: self-check -- loading database for classification"}
        _parse_kraken_build_chunk("  596668 sequences classified (18.23%)", state, display, 3_273_146)
        pct, note = display.progress[-1]
        assert pct == 18.23
        assert "596,668" in note

    def test_mapping_line_sets_informative_label_not_a_percent(self):
        """"got N mappings" is a real, useful sanity signal (the exact line
        used this session to confirm the seqid2taxid.map fix worked at
        production scale) but is NOT itself a completion fraction -- must
        update the label only, not fabricate a percentage."""
        display = _FakeDisplay()
        state = {"stage": "set_lcas"}
        _parse_kraken_build_chunk(
            "Reading sequence ID to taxonomy ID mapping ...  got 3273146 mappings.",
            state, display, 3_273_146,
        )
        assert "3,273,146 mappings" in display.labels[-1]
        assert display.progress == []

    def test_db_sort_sorting_phase_clears_stale_percentage_honestly(self):
        """db_sort's actual sort pass has no internal progress signal at all
        -- entering it must clear any percentage left over from the PRIOR
        substage (e.g. jellyfish's 100%) rather than leaving a stale number
        that looks like it still applies."""
        display = _FakeDisplay()
        state = {"stage": "krakenuniq-build: jellyfish k-mer counting"}
        _parse_kraken_build_chunk("db_sort: Sorting ...", state, display, 1000)
        assert display.progress[-1] == (None, "")


class TestRunKrakenuniqBuildLive:
    def test_forwards_output_and_returns_real_exit_code(self, capsys):
        display = _FakeDisplay()
        cmd = ["python3", "-c", "print('Building taxonomy index from x'); print('hello world')"]
        rc = _run_krakenuniq_build_live(cmd, display, 100, verbose=True)
        assert rc == 0
        out = capsys.readouterr().out
        assert "hello world" in out
        assert any("taxonomy index" in lbl for lbl in display.labels)

    def test_nonzero_exit_code_surfaces_to_caller(self):
        display = _FakeDisplay()
        cmd = ["python3", "-c", "import sys; sys.exit(3)"]
        rc = _run_krakenuniq_build_live(cmd, display, 100, verbose=False)
        assert rc == 3

    def test_processed_sequences_progress_reaches_display_live(self):
        """A real subprocess emitting '\\r'-delimited "Processed N sequences"
        updates (krakenuniq-build's actual style) must drive the display's
        percentage, not just a single flush at exit."""
        display = _FakeDisplay()
        script = (
            "import sys, time\n"
            "for n in (100, 500, 1000):\n"
            "    sys.stdout.write(f'Processed {n} sequences\\r')\n"
            "    sys.stdout.flush()\n"
            "sys.stdout.write('\\n')\n"
        )
        cmd = ["python3", "-c", script]
        rc = _run_krakenuniq_build_live(cmd, display, 1000, verbose=False)
        assert rc == 0
        assert (10.0, "100 / 1,000 sequences") in display.progress
        assert (50.0, "500 / 1,000 sequences") in display.progress
        assert (100.0, "1,000 / 1,000 sequences") in display.progress
