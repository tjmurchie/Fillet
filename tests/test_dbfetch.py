"""Unit tests for fillet.dbfetch: download-nt / build-kraken-db orchestration.

Follows test_builddb.py's mocking conventions -- patch subprocess/external
tool calls and Fillet functions dbfetch delegates to, verify orchestration
logic (ordering, error handling, resource-tier resolution) rather than
re-testing the delegated functions themselves.
"""
from __future__ import annotations

from pathlib import Path
from unittest.mock import patch, MagicMock

import pytest

from fillet.dbfetch import (
    KrakenBuildTier,
    InsufficientDiskSpaceError,
    _KRAKEN_BUILD_TIERS,
    compute_jellyfish_hash_size,
    resolve_kraken_build_tier,
    check_disk_space,
    download_nt,
    build_kraken_db,
)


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

    def test_success_runs_index_and_healthcheck(self, tmp_path):
        healthcheck_result = {"passed": True, "n_sampled": 10}
        with patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/update_blastdb.pl"), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)), \
             patch("fillet.dbfetch.build_nt_accession_index") as mock_index, \
             patch("fillet.dbfetch.check_blast_db_integrity", return_value=healthcheck_result) as mock_check, \
             patch("fillet.dbfetch.format_db_healthcheck_report", return_value="report"), \
             patch("fillet.dbfetch.build_nt_manifest", return_value=MagicMock()):
            result = download_nt(tmp_path, verbose=False)
        mock_index.assert_called_once()
        mock_check.assert_called_once()
        assert result["healthcheck"] == healthcheck_result

    def test_skip_index_and_healthcheck(self, tmp_path):
        with patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/update_blastdb.pl"), \
             patch("fillet.dbfetch.subprocess.run", return_value=MagicMock(returncode=0)), \
             patch("fillet.dbfetch.build_nt_accession_index") as mock_index, \
             patch("fillet.dbfetch.check_blast_db_integrity") as mock_check, \
             patch("fillet.dbfetch.build_nt_manifest", return_value=MagicMock()):
            result = download_nt(tmp_path, verbose=False, skip_index=True, skip_healthcheck=True)
        mock_index.assert_not_called()
        mock_check.assert_not_called()
        assert result["accession_index_path"] is None
        assert result["healthcheck"] is None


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
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index",
                   return_value={"1234": [], "999": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value=fake_children), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})) as mock_extract, \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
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
        with patch("fillet.dbfetch.shutil.disk_usage", return_value=fake_usage), \
             patch("fillet.dbfetch.load_nt_accession_index", return_value={"1234": []}), \
             patch("fillet.dbfetch.load_taxonomy_children", return_value={}), \
             patch("fillet.dbfetch.build_taxon_kingdom_map_from_nodes", return_value={"1234": "bacteria"}), \
             patch("fillet.dbfetch.extract_sequences_tier_sorted", return_value=(100, {})) as mock_extract, \
             patch("fillet.dbfetch.compute_jellyfish_hash_size", return_value=12345), \
             patch("fillet.dbfetch.shutil.which", return_value="/usr/bin/krakenuniq-build"), \
             patch("fillet.dbfetch.build_kraken_manifest", return_value=MagicMock()), \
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
        run_calls = []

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
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", verbose=False,
            )
        build_cmd = next(c for c in run_calls if "--build" in c)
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
        run_calls = []

        def fake_run(cmd, **kw):
            run_calls.append(cmd)
            return MagicMock(returncode=0)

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
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", verbose=False,
            )
        build_cmd = run_calls[0]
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
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            mock_manifest.return_value = MagicMock()
            build_kraken_db(
                tmp_path, "blastdb/2026-07-27", "nodes.dmp", "index.tsv.gz",
                tier="hpc", auto_name_db_dir=True, verbose=False,
            )
        expected_dir = tmp_path / "KrakenUniq-RefKingKeep_NT2026-07-20"
        assert expected_dir.exists()
        assert mock_manifest.call_args.kwargs["nt_snapshot_date"] == "2026-07-20"

    def test_auto_name_db_dir_with_prefix_and_suffix(self, tmp_path):
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        info_result = MagicMock(returncode=0, stdout="Date: Jul 20, 2026  7:46 PM\n")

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
        run_calls = []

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
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="hpc", work_on_disk=False, verbose=False,
            )
        build_cmd = run_calls[0]
        assert "--work-on-disk" not in build_cmd

    def test_max_db_size_passed_for_shrinking_tier(self, tmp_path):
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        run_calls = []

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
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="workstation", verbose=False,
            )
        build_cmd = next(c for c in run_calls if "--build" in c)
        assert "--max-db-size" in build_cmd
        idx = build_cmd.index("--max-db-size")
        assert build_cmd[idx + 1] == str(_KRAKEN_BUILD_TIERS["workstation"].max_db_size_gb)

    def test_clean_runs_after_build(self, tmp_path):
        fake_usage = MagicMock(free=1_000_000 * (1024 ** 3))
        run_calls = []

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
             patch("fillet.dbfetch.subprocess.run", side_effect=fake_run):
            build_kraken_db(
                tmp_path / "db", "blastdb", "nodes.dmp", "index.tsv.gz",
                tier="server", verbose=False,
            )
        assert "--clean" in run_calls[-1]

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
