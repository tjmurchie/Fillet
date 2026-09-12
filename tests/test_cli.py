"""Tests for fillet.cli argparse defaults and UniqWeight resolution.

UniqWeight is enabled by default across classify/metagenome/batch/
batch-metagenome. `classify` (unlike metagenome/batch) never builds a DB
itself, so `_resolve_uniweight_for_classify` must degrade gracefully to
disabled when no index is found -- unless the user explicitly passed
--uniqweight, in which case it should fail loudly rather than silently
running without it (the exact silent-inertness bug that made UniqWeight
never actually engage in earlier benchmark phases).
"""
from __future__ import annotations

import argparse

import pytest

import os
import time

from fillet.cli import build_parser, _resolve_uniweight_for_classify, _progress_groups, _load_tax


def _parse(argv):
    return build_parser().parse_args(argv)


class TestQuickLcaOverrideDefaults:
    def test_min_composite_authenticity_cli_default_is_020_not_code_default(self):
        # relic_lca.py's own internal default is 0.0 -- only CLI invocations
        # apply the stricter 0.20 (Phase 2 calibrated) value automatically.
        ns = _parse(["classify", "--input", "x", "--outdir", "y", "--nodes", "z"])
        assert ns.min_composite_authenticity == 0.20

    def test_min_composite_authenticity_help_text_documents_the_cli_default(self):
        # `--help` previously showed NO help text at all for this flag (or any
        # of the other ~25 "quick RELIC-LCA overrides" flags), hiding the exact
        # CLI-default-vs-code-default gap that made earlier benchmark phases
        # believe a filter was inactive when the CLI had silently applied one.
        subparsers = build_parser()._subparsers._group_actions[0].choices
        help_text = subparsers["classify"].format_help()
        assert "--min-composite-authenticity" in help_text
        # Skip the first (usage-line) occurrence -- the actual help text sits
        # under the second occurrence, in the argument-group listing below it.
        idx = help_text.index("--min-composite-authenticity", help_text.index("--min-composite-authenticity") + 1)
        snippet = help_text[idx:idx + 400]
        assert "0.2" in snippet

    def test_min_composite_authenticity_explicit_zero_disables(self):
        ns = _parse([
            "classify", "--input", "x", "--outdir", "y", "--nodes", "z",
            "--min-composite-authenticity", "0",
        ])
        assert ns.min_composite_authenticity == 0.0


class TestEmitUnalignedReadsFlag:
    """--emit-unaligned-reads (read-fate ledger plan Phase 1): default off,
    to keep reads_unassigned/pct_assigned comparable to pre-existing runs."""

    def test_defaults_false(self):
        ns = _parse(["classify", "--input", "x", "--outdir", "y", "--nodes", "z"])
        assert ns.emit_unaligned_reads is False

    def test_flag_sets_true(self):
        ns = _parse([
            "classify", "--input", "x", "--outdir", "y", "--nodes", "z",
            "--emit-unaligned-reads",
        ])
        assert ns.emit_unaligned_reads is True


class TestReadLedgerFlags:
    """--read-ledger and friends (read-fate ledger plan Phase 5), shared by
    metagenome/batch/batch-metagenome via add_read_ledger_args()."""

    @pytest.mark.parametrize("sub,argv", [
        ("metagenome", ["metagenome", "--outdir", "x", "--query", "q", "--sample-id", "s", "--nodes", "n"]),
        ("batch", ["batch", "--outdir", "x", "--metadata", "m", "--nodes", "n"]),
        ("batch-metagenome", ["batch-metagenome", "--samples", "m", "--nodes", "n", "--shared-db-dir", "d"]),
    ])
    def test_defaults_off(self, sub, argv):
        ns = _parse(argv)
        assert ns.read_ledger == "off"
        assert ns.read_ledger_format == "csv.gz"
        assert ns.read_ledger_in_db is False

    def test_read_ledger_accepts_compact_and_full(self):
        for tier in ("compact", "full"):
            ns = _parse([
                "metagenome", "--outdir", "x", "--query", "q", "--sample-id", "s",
                "--nodes", "n", "--read-ledger", tier,
            ])
            assert ns.read_ledger == tier

    def test_read_ledger_rejects_invalid_tier(self):
        with pytest.raises(SystemExit):
            _parse([
                "metagenome", "--outdir", "x", "--query", "q", "--sample-id", "s",
                "--nodes", "n", "--read-ledger", "bogus",
            ])

    def test_read_ledger_format_and_in_db_flags(self):
        ns = _parse([
            "metagenome", "--outdir", "x", "--query", "q", "--sample-id", "s",
            "--nodes", "n", "--read-ledger", "full",
            "--read-ledger-format", "tsv", "--read-ledger-in-db",
        ])
        assert ns.read_ledger_format == "tsv"
        assert ns.read_ledger_in_db is True


class TestUniweightDefaultsEnabled:
    def test_classify_defaults_enabled(self):
        ns = _parse(["classify", "--input", "x", "--outdir", "y", "--nodes", "z"])
        assert ns.no_uniweight is False

    def test_metagenome_defaults_enabled(self):
        ns = _parse(["metagenome", "--sample-id", "x", "--outdir", "y", "--nodes", "z"])
        assert ns.no_uniweight is False

    def test_batch_defaults_enabled(self):
        ns = _parse(["batch"])
        assert ns.no_uniweight is False

    def test_batch_metagenome_defaults_enabled(self):
        ns = _parse([
            "batch-metagenome", "--samples", "x", "--shared-db-dir", "y", "--nodes", "z",
        ])
        assert ns.no_uniweight is False

    def test_no_uniqweight_flag_disables(self):
        ns = _parse([
            "classify", "--input", "x", "--outdir", "y", "--nodes", "z", "--no-uniqweight",
        ])
        assert ns.no_uniweight is True

    def test_explicit_uniqweight_flag_still_enables(self):
        ns = _parse([
            "classify", "--input", "x", "--outdir", "y", "--nodes", "z", "--uniqweight",
        ])
        assert ns.no_uniweight is False

    def test_workflow_defaults_enabled(self):
        """Audit finding, fixed 2026-07-15: `fillet workflow` had no
        --uniqweight/--no-uniqweight/--uniqueness-index flags at all -- UniqWeight
        was completely unreachable via this one-shot subcommand, unlike every
        other classify/metagenome/batch/bmet entry point."""
        ns = _parse([
            "workflow", "--query", "x.fa", "--sample-id", "s1", "--outdir", "y",
            "--db", "db", "--nodes", "z", "--names", "z2",
        ])
        assert ns.no_uniweight is False
        assert ns.uniqueness_index is None

    def test_workflow_no_uniqweight_flag_disables(self):
        ns = _parse([
            "workflow", "--query", "x.fa", "--sample-id", "s1", "--outdir", "y",
            "--db", "db", "--nodes", "z", "--names", "z2", "--no-uniqweight",
        ])
        assert ns.no_uniweight is True


class TestWorkflowThreadsUniweightIntoClassifyArgs:
    """The flags existing on the parser isn't enough on its own -- cmd_workflow()
    builds a SEPARATE classify_args Namespace it hands to cmd_classify(), and
    the audit's own documented "5th silent-failure path" was this exact
    threading gap (a flag that looks like it should work but silently never
    reaches the actual classifier)."""

    def test_no_uniweight_and_uniqueness_index_reach_classify_args(self, tmp_path, monkeypatch):
        from fillet import cli as cli_mod

        query = tmp_path / "x.fa"
        query.write_text(">r1\nACGT\n")
        ns = _parse([
            "workflow", "--query", str(query), "--sample-id", "s1",
            "--outdir", str(tmp_path / "out"), "--db", "db",
            "--nodes", "z", "--names", "z2", "--yes",
            "--uniqweight", "--uniqueness-index", "/path/to/index.db",
        ])

        captured = {}
        monkeypatch.setattr(cli_mod, "run_chunked_alignment", lambda **kw: None)

        def _fake_cmd_classify(classify_args):
            captured["args"] = classify_args
            return 0

        monkeypatch.setattr(cli_mod, "cmd_classify", _fake_cmd_classify)
        assert cli_mod.cmd_workflow(ns) == 0
        assert captured["args"].no_uniweight is False
        assert captured["args"].uniqueness_index == "/path/to/index.db"

    def test_no_uniqweight_reaches_classify_args(self, tmp_path, monkeypatch):
        from fillet import cli as cli_mod

        query = tmp_path / "x.fa"
        query.write_text(">r1\nACGT\n")
        ns = _parse([
            "workflow", "--query", str(query), "--sample-id", "s1",
            "--outdir", str(tmp_path / "out"), "--db", "db",
            "--nodes", "z", "--names", "z2", "--yes", "--no-uniqweight",
        ])

        captured = {}
        monkeypatch.setattr(cli_mod, "run_chunked_alignment", lambda **kw: None)

        def _fake_cmd_classify(classify_args):
            captured["args"] = classify_args
            return 0

        monkeypatch.setattr(cli_mod, "cmd_classify", _fake_cmd_classify)
        assert cli_mod.cmd_workflow(ns) == 0
        assert captured["args"].no_uniweight is True


class TestBatchMetagenomeAcceptsTaxonomyTsv:
    """Audit finding, fixed 2026-07-15: batch-metagenome was locked into NCBI
    --nodes/--names, unlike classify/metagenome/batch/workflow which all
    already support --taxonomy-tsv as a curated-taxonomy alternative."""

    def test_taxonomy_tsv_accepted_as_alternative_to_nodes(self):
        ns = _parse([
            "batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "d",
            "--taxonomy-tsv", "tax.tsv",
        ])
        assert ns.taxonomy_tsv == "tax.tsv"
        assert ns.nodes is None
        assert ns.root_taxid == "1"

    def test_nodes_still_works_as_before(self):
        ns = _parse([
            "batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "d",
            "--nodes", "n.dmp", "--names", "nm.dmp",
        ])
        assert ns.nodes == "n.dmp"
        assert ns.taxonomy_tsv is None

    def test_neither_nodes_nor_taxonomy_tsv_is_an_error(self):
        with pytest.raises(SystemExit):
            _parse(["batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "d"])

    def test_taxonomy_tsv_and_root_taxid_reach_run_batch_metagenome_pipeline(self, tmp_path, monkeypatch):
        from fillet import cli as cli_mod
        import fillet.metagenome as metagenome_mod

        samples_tsv = tmp_path / "samples.tsv"
        samples_tsv.write_text(
            "sample_id\toutdir\tquery\n"
            "s1\t" + str(tmp_path / "s1_out") + "\t" + str(tmp_path / "s1.fa") + "\n"
        )
        ns = _parse([
            "batch-metagenome", "--samples", str(samples_tsv), "--shared-db-dir", str(tmp_path / "shared"),
            "--taxonomy-tsv", "tax.tsv", "--root-taxid", "131567", "--yes",
        ])

        captured = {}

        def _fake_run(samples, **kw):
            captured.update(kw)

        # cmd_batch_metagenome does `from .metagenome import run_batch_metagenome_pipeline`
        # INSIDE the function body -- patch the source module, not fillet.cli's own
        # namespace (which never holds a module-level reference to it at all).
        monkeypatch.setattr(metagenome_mod, "run_batch_metagenome_pipeline", _fake_run)
        assert cli_mod.cmd_batch_metagenome(ns) == 0
        assert captured["taxonomy_tsv"] == "tax.tsv"
        assert captured["root_taxid"] == "131567"
        assert captured["nodes_path"] is None


class TestLoadTaxWarnsOnStaleNodesDmp:
    """Found 2026-08-24: every completed Phase 13 region + LBL-1p-Shg-current used a
    ~1-year-stale taxonomy dump because a launch script hardcoded a stale path -- the
    mismatch was only ever surfaced later, at GUI-open time, via ViewerDB.taxonomy_age_warning().
    _load_tax() now checks nodes.dmp's own mtime at launch time (the same threshold/wording,
    via taxonomy_age_warning_for_date()), so a stale --nodes path is visible immediately in the
    run's own console output instead of silently propagating through a multi-day batch."""

    @staticmethod
    def _write_minimal_dmp_pair(tmp_path, mtime=None):
        nodes = tmp_path / "nodes.dmp"
        names = tmp_path / "names.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        names.write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
        if mtime is not None:
            os.utime(nodes, (mtime, mtime))
        return nodes, names

    def _namespace(self, nodes, names):
        return argparse.Namespace(
            nodes=str(nodes), names=str(names), taxonomy_tsv=None, root_taxid="1",
        )

    def test_stale_nodes_dmp_prints_warning(self, tmp_path, capsys):
        stale_mtime = time.time() - 200 * 86400  # 200 days old, over the 180-day threshold
        nodes, names = self._write_minimal_dmp_pair(tmp_path, mtime=stale_mtime)
        _load_tax(self._namespace(nodes, names))
        out = capsys.readouterr().out
        assert "[Fillet] WARNING" in out
        assert "months old" in out
        assert str(nodes) in out

    def test_fresh_nodes_dmp_prints_no_warning(self, tmp_path, capsys):
        nodes, names = self._write_minimal_dmp_pair(tmp_path, mtime=time.time())
        _load_tax(self._namespace(nodes, names))
        out = capsys.readouterr().out
        assert "[Fillet] WARNING" not in out

    def test_taxonomy_tsv_path_is_not_checked_for_age(self, tmp_path, capsys):
        tsv = tmp_path / "tax.tsv"
        tsv.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n")
        ns = argparse.Namespace(nodes=None, names=None, taxonomy_tsv=str(tsv), root_taxid="1")
        _load_tax(ns)
        out = capsys.readouterr().out
        assert "[Fillet] WARNING" not in out


class TestPlantMitoExclusionRefModeChoice:
    """2026-08-24: the opt-in `organelles-nuclear-no-plant-mito` ref_mode preset
    (builddb.py's RefModeConfig.include_plant_mito) needs a real --ref-mode
    choice on every subcommand that exposes --ref-mode at all, or it's
    unreachable from the CLI regardless of how correct the underlying config
    logic is -- the exact class of gap flagged before for other flags
    (see TestWorkflowThreadsUniweightIntoClassifyArgs)."""

    @pytest.mark.parametrize("command", ["metagenome", "batch", "batch-metagenome"])
    def test_new_preset_is_a_valid_ref_mode_choice(self, command):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        action = next(a for a in subparsers[command]._actions if a.dest == "ref_mode")
        assert "organelles-nuclear-no-plant-mito" in action.choices


class TestResolveUniweightForClassify:
    def test_disabled_returns_none(self):
        args = argparse.Namespace(no_uniweight=True)
        assert _resolve_uniweight_for_classify(args, []) == (None, None)

    def test_implicit_default_with_no_index_degrades_gracefully(self, capsys):
        # UniqWeight enabled by default, but no index resolvable and the
        # user never typed --uniqweight -- must not raise, just warn.
        args = argparse.Namespace(
            no_uniweight=False, uniqueness_index=None,
            blast_db_dir=None, last_db_prefix=None,
        )
        uq_con, uq_path = _resolve_uniweight_for_classify(args, ["fillet", "classify"])
        assert uq_con is None
        assert uq_path is None
        assert "continuing with UniqWeight disabled" in capsys.readouterr().err

    def test_explicit_request_with_no_index_raises(self):
        args = argparse.Namespace(
            no_uniweight=False, uniqueness_index=None,
            blast_db_dir=None, last_db_prefix=None,
        )
        with pytest.raises(SystemExit, match="Refusing to run with UniqWeight silently disabled"):
            _resolve_uniweight_for_classify(args, ["fillet", "classify", "--uniqweight"])

    def test_explicit_request_with_invalid_index_path_raises(self, tmp_path):
        bad = tmp_path / "not_sqlite.tsv.gz"
        bad.write_bytes(b"\x1f\x8bnot a sqlite file")
        args = argparse.Namespace(
            no_uniweight=False, uniqueness_index=str(bad),
            blast_db_dir=None, last_db_prefix=None,
        )
        with pytest.raises(SystemExit):
            _resolve_uniweight_for_classify(args, ["fillet", "classify", "--uniweight"])

    def test_valid_index_path_loads_successfully(self, tmp_path):
        import sqlite3

        index_path = tmp_path / "index.uniqueness.db"
        con = sqlite3.connect(index_path)
        con.execute("CREATE TABLE meta (key TEXT, value TEXT)")
        con.execute("CREATE TABLE uniqueness (accession TEXT, window50 INTEGER, score REAL)")
        con.commit()
        con.close()

        args = argparse.Namespace(
            no_uniweight=False, uniqueness_index=str(index_path),
            blast_db_dir=None, last_db_prefix=None,
        )
        uq_con, uq_path = _resolve_uniweight_for_classify(args, ["fillet", "classify"])
        assert uq_con is not None
        assert uq_path == str(index_path)
        uq_con.close()


class TestProgressGroups:
    """_progress_groups() prints periodic stderr progress during classification.

    Under `fillet batch`, cmd_classify is invoked in-process for every library
    while a LiveBatchDisplay footer is already rendering its own per-sample
    read-count/rate readout for this exact stage -- this print used to fire
    regardless, flooding scrollback and racing the footer's own direct-to-tty
    writes. It must now be suppressed whenever `live_display_active=True`,
    stay silent when verbose is off (unchanged prior behavior), and otherwise
    print at the (coarsened) interval.
    """

    def _drain(self, n_items, **kwargs):
        groups = [(f"read{i}", []) for i in range(n_items)]
        return list(_progress_groups(iter(groups), "sampleA", **kwargs))

    def test_yields_all_items_unchanged(self, capsys):
        out = self._drain(5, verbose=True, interval=2)
        assert [g[0] for g in out] == [f"read{i}" for i in range(5)]

    def test_not_verbose_prints_nothing(self, capsys):
        self._drain(200_000, verbose=False)
        captured = capsys.readouterr()
        assert captured.err == ""

    def test_live_display_active_suppresses_all_output(self, capsys):
        # Even with verbose=True and a small interval, an active live TUI
        # footer means this print is pure redundant/racy noise -- suppress
        # entirely rather than just coarsening it.
        self._drain(100_000, verbose=True, interval=10, live_display_active=True)
        captured = capsys.readouterr()
        assert captured.err == ""

    def test_live_display_inactive_prints_at_interval(self, capsys):
        self._drain(25, verbose=True, interval=10, live_display_active=False)
        captured = capsys.readouterr()
        lines = [l for l in captured.err.splitlines() if l]
        assert len(lines) == 2  # fires at n=10 and n=20, not at the final n=25
        assert "sampleA" in lines[0]
        assert "10 reads" in lines[0]
        assert "20 reads" in lines[1]

    def test_default_interval_is_coarsened_to_50000(self, capsys):
        # Regression guard: the old default (10_000) flooded scrollback with
        # dozens of lines per library on a real (hundreds-of-thousands-of-
        # reads) sample; the new default should print far less often.
        self._drain(60_000, verbose=True)
        captured = capsys.readouterr()
        lines = [l for l in captured.err.splitlines() if l]
        assert len(lines) == 1
        assert "50,000 reads" in lines[0]

    def test_live_display_active_default_is_false(self, capsys):
        # Plain `fillet classify` (no batch/metagenome wrapper) never sets
        # live_display_active -- must default to the old (non-suppressed)
        # behavior so standalone --verbose runs are unaffected.
        self._drain(10, verbose=True, interval=5)
        captured = capsys.readouterr()
        assert len([l for l in captured.err.splitlines() if l]) == 2


class TestUpdateTaxonomyCommand:
    """`fillet update-taxonomy` -- now a thin wrapper around dbfetch.download_taxonomy."""

    def test_delegates_to_download_taxonomy_and_prints_hint(self, tmp_path, capsys):
        from fillet.cli import cmd_update_taxonomy
        from unittest.mock import patch

        args = _parse(["update-taxonomy", "--outdir", str(tmp_path)])
        fake_result = {"outdir": tmp_path, "nodes_path": tmp_path / "nodes.dmp", "names_path": tmp_path / "names.dmp"}
        with patch("fillet.dbfetch.download_taxonomy", return_value=fake_result) as mock_dl:
            rc = cmd_update_taxonomy(args)
        assert rc == 0
        mock_dl.assert_called_once_with(
            str(tmp_path), no_date_subdir=False, keep_tarball=False, verbose=True,
        )
        out = capsys.readouterr().out
        assert str(tmp_path / "nodes.dmp") in out
        assert str(tmp_path / "names.dmp") in out


class TestDownloadNtCommand:
    """`fillet download-nt` -- taxonomy step flags (--skip-taxonomy/--taxonomy-outdir)."""

    def test_parses_new_taxonomy_flags(self):
        args = _parse([
            "download-nt", "--outdir", "/data/nt",
            "--skip-taxonomy", "--taxonomy-outdir", "/data/taxo",
        ])
        assert args.skip_taxonomy is True
        assert args.taxonomy_outdir == "/data/taxo"

    def test_taxonomy_flags_default_off(self):
        args = _parse(["download-nt", "--outdir", "/data/nt"])
        assert args.skip_taxonomy is False
        assert args.taxonomy_outdir is None

    def test_cmd_passes_taxonomy_args_through(self):
        from fillet.cli import cmd_download_nt
        from unittest.mock import patch

        args = _parse([
            "download-nt", "--outdir", "/data/nt",
            "--skip-taxonomy", "--taxonomy-outdir", "/data/taxo",
        ])
        with patch("fillet.dbfetch.download_nt", return_value={"healthcheck": None}) as mock_dl:
            rc = cmd_download_nt(args)
        assert rc == 0
        mock_dl.assert_called_once_with(
            "/data/nt", skip_index=False, skip_healthcheck=False,
            skip_taxonomy=True, taxonomy_outdir="/data/taxo", verbose=True,
        )


class TestCheckDbCommand:
    """`fillet check-db` -- standalone BLAST DB integrity diagnostic CLI."""

    def test_parses_required_and_optional_args(self):
        args = _parse([
            "check-db", "--blast-db-dir", "/data/nt",
            "--sample-size", "50", "--mismatch-threshold", "0.05", "--seed", "7",
        ])
        assert args.cmd == "check-db"
        assert args.blast_db_dir == "/data/nt"
        assert args.sample_size == 50
        assert args.mismatch_threshold == 0.05
        assert args.seed == 7

    def test_defaults(self):
        args = _parse(["check-db", "--blast-db-dir", "/data/nt"])
        assert args.sample_size == 200
        assert args.mismatch_threshold == 0.02
        assert args.db_name == "nt"
        assert args.seed is None
        assert args.accession_index_path is None

    def test_passing_result_returns_exit_0(self, capsys):
        from fillet.cli import cmd_check_db
        from unittest.mock import patch

        args = _parse(["check-db", "--blast-db-dir", "/data/nt"])
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": "/data/nt", "n_sampled": 200, "n_mismatched": 0,
                "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
                "threshold": 0.02, "examples": [], "error": None,
            }
            rc = cmd_check_db(args)
        assert rc == 0
        out = capsys.readouterr().out
        assert "PASS" in out

    def test_failing_result_returns_exit_1_with_example(self, capsys):
        from fillet.cli import cmd_check_db
        from unittest.mock import patch

        args = _parse(["check-db", "--blast-db-dir", "/data/nt"])
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": "/data/nt", "n_sampled": 200, "n_mismatched": 60,
                "n_missing": 2, "mismatch_rate": 0.3, "passed": False,
                "threshold": 0.02,
                "examples": [{"requested_accession": "MK123456.1",
                              "returned_accession": "XY999999.1", "returned_taxid": "9999"}],
                "error": None,
            }
            rc = cmd_check_db(args)
        assert rc == 1
        out = capsys.readouterr().out
        assert "FAIL" in out
        assert "MK123456.1" in out
        assert "XY999999.1" in out

    def test_inconclusive_result_returns_exit_2(self, capsys):
        from fillet.cli import cmd_check_db
        from unittest.mock import patch

        args = _parse(["check-db", "--blast-db-dir", "/data/nt"])
        with patch("fillet.builddb.check_blast_db_integrity") as mock_check:
            mock_check.return_value = {
                "blast_db_dir": "/data/nt", "n_sampled": 0, "n_mismatched": 0,
                "n_missing": 0, "mismatch_rate": 0.0, "passed": True,
                "threshold": 0.02, "examples": [],
                "error": "No nt_accession_index.tsv.gz found",
            }
            rc = cmd_check_db(args)
        assert rc == 2


class TestSkipDbHealthcheckFlag:
    """--skip-db-healthcheck must be exposed on both fillet batch and
    fillet metagenome (default off -- the check runs by default)."""

    def test_batch_flag_defaults_false(self):
        args = _parse([
            "batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp",
        ])
        assert args.skip_db_healthcheck is False

    def test_batch_flag_can_be_set(self):
        args = _parse([
            "batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp",
            "--skip-db-healthcheck",
        ])
        assert args.skip_db_healthcheck is True

    def test_metagenome_flag_defaults_false(self):
        args = _parse([
            "metagenome", "--query", "q.fa", "--sample-id", "s1", "--outdir", "/out",
            "--nodes", "n.dmp",
        ])
        assert args.skip_db_healthcheck is False

    def test_metagenome_flag_can_be_set(self):
        args = _parse([
            "metagenome", "--query", "q.fa", "--sample-id", "s1", "--outdir", "/out",
            "--nodes", "n.dmp", "--skip-db-healthcheck",
        ])
        assert args.skip_db_healthcheck is True

    def test_batch_metagenome_flag_defaults_false(self):
        """Regression test (found by adversarial audit 2026-07-20):
        batch-metagenome never got this flag, so its own mandatory DB
        integrity pre-flight had no way to be disabled/bypassed, unlike
        every other command that builds a shared reference DB."""
        args = _parse([
            "batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "/out",
            "--nodes", "n.dmp",
        ])
        assert args.skip_db_healthcheck is False

    def test_batch_metagenome_flag_can_be_set(self):
        args = _parse([
            "batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "/out",
            "--nodes", "n.dmp", "--skip-db-healthcheck",
        ])
        assert args.skip_db_healthcheck is True

    def test_batch_metagenome_flag_forwarded_to_pipeline(self, tmp_path):
        """The parsed flag must actually reach run_batch_metagenome_pipeline,
        not just parse -- cmd_batch_metagenome() previously never forwarded
        it at all."""
        from unittest.mock import patch

        samples_tsv = tmp_path / "s.tsv"
        samples_tsv.write_text("sample_id\toutdir\tquery\ns1\t/out/s1\tq.fa\n")
        args = _parse([
            "batch-metagenome", "--samples", str(samples_tsv), "--shared-db-dir", "/out",
            "--nodes", "n.dmp", "--skip-db-healthcheck", "--yes",
        ])
        with patch("fillet.metagenome.run_batch_metagenome_pipeline") as mock_run:
            from fillet import cli as cli_module
            cli_module.cmd_batch_metagenome(args)
        assert mock_run.call_count == 1
        assert mock_run.call_args.kwargs["skip_db_healthcheck"] is True


class TestAnchorPullFlags:
    """--anchor-pull/--anchor-pull-max-per-seed/--anchor-pull-max-descendants:
    opt-in (off by default) companion to --max-seed-rank, wired into `batch`
    and `metagenome` (both route through batch.py's run_pipeline()/
    _build_shared_db() engine, per project_anchor_pull_generalization memory).
    NOT wired into `batch-metagenome`, which uses a separate engine
    (metagenome.py's run_batch_metagenome_pipeline) -- a documented scope
    limit, not an oversight."""

    def test_batch_defaults_off(self):
        args = _parse([
            "batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp",
        ])
        assert args.anchor_pull is False
        assert args.anchor_pull_max_per_seed == 8
        assert args.anchor_pull_max_descendants == 100_000

    def test_metagenome_defaults_off(self):
        args = _parse([
            "metagenome", "--query", "q.fa", "--sample-id", "s1", "--outdir", "/out",
            "--nodes", "n.dmp",
        ])
        assert args.anchor_pull is False
        assert args.anchor_pull_max_per_seed == 8
        assert args.anchor_pull_max_descendants == 100_000

    def test_batch_flags_can_be_set(self):
        args = _parse([
            "batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp",
            "--anchor-pull", "--anchor-pull-max-per-seed", "3", "--anchor-pull-max-descendants", "5000",
        ])
        assert args.anchor_pull is True
        assert args.anchor_pull_max_per_seed == 3
        assert args.anchor_pull_max_descendants == 5000

    def test_batch_flag_forwarded_to_pipeline(self):
        """The parsed flags must actually reach run_batch_pipeline, not just parse."""
        from unittest.mock import patch

        args = _parse([
            "batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp",
            "--anchor-pull", "--anchor-pull-max-per-seed", "3", "--yes",
        ])
        with patch("fillet.batch.run_batch_pipeline") as mock_run:
            from fillet import cli as cli_module
            cli_module.cmd_batch(args)
        assert mock_run.call_count == 1
        assert mock_run.call_args.kwargs["anchor_pull"] is True
        assert mock_run.call_args.kwargs["anchor_pull_max_per_seed"] == 3
        assert mock_run.call_args.kwargs["anchor_pull_max_descendants"] == 100_000

    def test_metagenome_flag_forwarded_to_pipeline(self):
        """The parsed flags must actually reach run_pipeline, not just parse."""
        from unittest.mock import patch

        args = _parse([
            "metagenome", "--query", "q.fa", "--sample-id", "s1", "--outdir", "/out",
            "--nodes", "n.dmp", "--anchor-pull", "--anchor-pull-max-descendants", "5000", "--yes",
        ])
        with patch("fillet.batch.run_pipeline") as mock_run:
            from fillet import cli as cli_module
            cli_module.cmd_metagenome(args)
        assert mock_run.call_count == 1
        assert mock_run.call_args.kwargs["anchor_pull"] is True
        assert mock_run.call_args.kwargs["anchor_pull_max_per_seed"] == 8
        assert mock_run.call_args.kwargs["anchor_pull_max_descendants"] == 5000


class TestAnalysesOutdirRouting:
    """cmd_classify previously wrote damage plots/supplementary report/sim
    and deconvolution TSVs flat into `outdir`, ignoring the v0.9
    Analyses/<sample>/ directory metagenome.py's _SampleDirs already defines
    (README.md documents Analyses/ as exactly where these belong). A bare
    `fillet classify` invocation (no analyses_outdir attribute at all) must
    keep writing flat into outdir, unchanged -- only pipeline-driven runs
    (which set analyses_outdir) get the new routing.

    read_assignments.tsv/taxon_summary.tsv/filter_removals.tsv/
    plausibility_audit.tsv/viewer.html/viewer.json get the same routing --
    they must land in analyses_outdir when set, same as the other per-sample
    outputs above. Only the .fillet database is deliberately flat-then-moved
    (see metagenome.py's own post-hoc rename into Libraries/, which this
    doesn't touch)."""

    def _minimal_args(self, tmp_path, outdir, **extra):
        from fillet.cli import build_parser

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\n"
            "9606\t|\t1\t|\tspecies\t|\n"
        )
        names = tmp_path / "names.dmp"
        names.write_text(
            "1\t|\troot\t|\t\t|\tscientific name\t|\n"
            "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n"
        )
        acc2taxid = tmp_path / "acc2taxid.tsv"
        acc2taxid.write_text("ACC1\t9606\n")
        blast_hits = tmp_path / "hits.tsv"
        blast_hits.write_text(
            "read1\tACC1\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n"
        )
        parser = build_parser()
        args = parser.parse_args([
            "classify", "--input", str(blast_hits), "--outdir", str(outdir),
            "--nodes", str(nodes), "--names", str(names),
            "--acc2taxid", str(acc2taxid),
            "--no-viewer", "--no-deconvolve",
            "--em-iterations", "0",
            # A single-hit/single-read taxon is dropped from the output
            # entirely by the default min_direct_reads_for_output=5 and
            # min_composite_authenticity=0.20 CLI floors -- bypass both so
            # the supplementary report actually has a row to write.
            "--min-composite-authenticity", "0", "--min-direct-reads", "1",
        ])
        for k, v in extra.items():
            setattr(args, k, v)
        return args

    def test_no_analyses_outdir_keeps_flat_outdir_layout(self, tmp_path):
        """Bare `fillet classify` (no analyses_outdir set) must behave
        exactly as before this change -- everything flat in outdir."""
        import fillet.cli as cli_mod

        outdir = tmp_path / "out"
        args = self._minimal_args(tmp_path, outdir)
        rc = cli_mod.cmd_classify(args)
        assert rc == 0
        assert (outdir / "fillet.supplementary_report.tsv").exists()
        assert (outdir / "fillet.read_assignments.tsv").exists()
        assert (outdir / "fillet.taxon_summary.tsv").exists()
        assert not (outdir / "Analyses").exists()

    def test_analyses_outdir_routes_supplementary_report(self, tmp_path):
        import fillet.cli as cli_mod

        outdir = tmp_path / "out"
        analyses_dir = outdir / "Analyses" / "fillet"
        args = self._minimal_args(tmp_path, outdir, analyses_outdir=str(analyses_dir))
        rc = cli_mod.cmd_classify(args)
        assert rc == 0
        assert (analyses_dir / "fillet.supplementary_report.tsv").exists()
        assert not (outdir / "fillet.supplementary_report.tsv").exists()

    def test_analyses_outdir_routes_read_assignments_and_taxon_summary(self, tmp_path):
        """read_assignments.tsv/taxon_summary.tsv must move into
        analyses_outdir when set, same as the supplementary report --
        these six file types used to be the one exception that stayed
        flat in outdir regardless of analyses_outdir."""
        import fillet.cli as cli_mod

        outdir = tmp_path / "out"
        analyses_dir = outdir / "Analyses" / "fillet"
        args = self._minimal_args(tmp_path, outdir, analyses_outdir=str(analyses_dir))
        rc = cli_mod.cmd_classify(args)
        assert rc == 0
        assert (analyses_dir / "fillet.read_assignments.tsv").exists()
        assert (analyses_dir / "fillet.taxon_summary.tsv").exists()
        assert not (outdir / "fillet.read_assignments.tsv").exists()
        assert not (outdir / "fillet.taxon_summary.tsv").exists()

    def test_analyses_outdir_routes_viewer_html_and_json(self, tmp_path):
        import fillet.cli as cli_mod

        outdir = tmp_path / "out"
        analyses_dir = outdir / "Analyses" / "fillet"
        args = self._minimal_args(tmp_path, outdir, analyses_outdir=str(analyses_dir))
        args.no_viewer = False  # base args pass --no-viewer; override to exercise this path
        rc = cli_mod.cmd_classify(args)
        assert rc == 0
        assert (analyses_dir / "fillet.viewer.html").exists()
        assert (analyses_dir / "fillet.viewer.json").exists()
        assert not (outdir / "fillet.viewer.html").exists()
        assert not (outdir / "fillet.viewer.json").exists()

    def test_analyses_outdir_does_not_move_the_fillet_database(self, tmp_path):
        """The .fillet database is the one deliberate exception: it's always
        written flat into outdir here, then moved into Libraries/ afterward
        by the caller (metagenome.py) -- not cmd_classify's job to route it
        into analyses_outdir."""
        import fillet.cli as cli_mod

        outdir = tmp_path / "out"
        analyses_dir = outdir / "Analyses" / "fillet"
        args = self._minimal_args(tmp_path, outdir, analyses_outdir=str(analyses_dir))
        rc = cli_mod.cmd_classify(args)
        assert rc == 0
        assert (outdir / "fillet.fillet").exists()
        assert not (analyses_dir / "fillet.fillet").exists()


class TestBuildKrakenDbWorkOnDiskFlag:
    """--no-work-on-disk (opt-in, default off -- --work-on-disk stays on by
    default): lets krakenuniq-build use its default RAM-resident (-M) mode.
    Added 2026-09-06 after real evidence this may be dramatically faster for
    set_lcas specifically (see
    project_krakenuniq_screening_reduction_and_dbtools_2026-09-03 memory)."""

    def test_defaults_to_work_on_disk_true(self):
        args = _parse([
            "build-kraken-db", "--db-dir", "/db", "--blast-db-dir", "/blast",
            "--nodes", "n.dmp", "--accession-index", "idx.tsv.gz",
        ])
        assert args.work_on_disk is True

    def test_no_work_on_disk_flag_sets_false(self):
        args = _parse([
            "build-kraken-db", "--db-dir", "/db", "--blast-db-dir", "/blast",
            "--nodes", "n.dmp", "--accession-index", "idx.tsv.gz",
            "--no-work-on-disk",
        ])
        assert args.work_on_disk is False

    def test_flag_forwarded_to_build_kraken_db(self):
        from unittest.mock import patch
        args = _parse([
            "build-kraken-db", "--db-dir", "/db", "--blast-db-dir", "/blast",
            "--nodes", "n.dmp", "--accession-index", "idx.tsv.gz",
            "--no-work-on-disk",
        ])
        with patch("fillet.dbfetch.build_kraken_db") as mock_build:
            from fillet import cli as cli_module
            cli_module.cmd_build_kraken_db(args)
        assert mock_build.call_count == 1
        assert mock_build.call_args.kwargs["work_on_disk"] is False


class TestBuildKrakenDbAutoNameFlags:
    """--auto-name-db-dir/--db-name-prefix/--db-name-suffix (opt-in, default
    off -- --db-dir is used literally by default): auto-names the real build
    directory using the real NT snapshot date. Added 2026-09-07."""

    def test_defaults_off(self):
        args = _parse([
            "build-kraken-db", "--db-dir", "/db", "--blast-db-dir", "/blast",
            "--nodes", "n.dmp", "--accession-index", "idx.tsv.gz",
        ])
        assert args.auto_name_db_dir is False
        assert args.db_name_prefix == ""
        assert args.db_name_suffix == ""

    def test_flags_can_be_set(self):
        args = _parse([
            "build-kraken-db", "--db-dir", "/db", "--blast-db-dir", "/blast",
            "--nodes", "n.dmp", "--accession-index", "idx.tsv.gz",
            "--auto-name-db-dir", "--db-name-prefix", "myproj", "--db-name-suffix", "v2",
        ])
        assert args.auto_name_db_dir is True
        assert args.db_name_prefix == "myproj"
        assert args.db_name_suffix == "v2"

    def test_flags_forwarded_to_build_kraken_db(self):
        from unittest.mock import patch
        args = _parse([
            "build-kraken-db", "--db-dir", "/db", "--blast-db-dir", "/blast",
            "--nodes", "n.dmp", "--accession-index", "idx.tsv.gz",
            "--auto-name-db-dir", "--db-name-prefix", "myproj", "--db-name-suffix", "v2",
        ])
        with patch("fillet.dbfetch.build_kraken_db") as mock_build:
            from fillet import cli as cli_module
            cli_module.cmd_build_kraken_db(args)
        assert mock_build.call_count == 1
        assert mock_build.call_args.kwargs["auto_name_db_dir"] is True
        assert mock_build.call_args.kwargs["db_name_prefix"] == "myproj"
        assert mock_build.call_args.kwargs["db_name_suffix"] == "v2"
