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
        # Match "--min-composite-authenticity " (trailing space) specifically, not
        # "--min-composite-authenticity-v2" (a real, later-added, separate flag that
        # contains this flag's name as a literal prefix and would otherwise satisfy a
        # plain substring .index() search without actually being the flag in question).
        # Skip the first (usage-line) occurrence -- the actual help text sits under the
        # second occurrence, in the argument-group listing below it.
        needle = "--min-composite-authenticity "
        idx = help_text.index(needle, help_text.index(needle) + 1)
        snippet = help_text[idx:idx + 400]
        assert "0.2" in snippet

    def test_min_composite_authenticity_explicit_zero_disables(self):
        ns = _parse([
            "classify", "--input", "x", "--outdir", "y", "--nodes", "z",
            "--min-composite-authenticity", "0",
        ])
        assert ns.min_composite_authenticity == 0.0


class TestCompositeVersionFlag:
    """--composite-version (Cluster 6): a typo previously fell through silently to
    '1'-only behaviour deep inside summarize_assignments() with no warning -- found
    by independent adversarial review, 2026-10-13. Must be rejected at the CLI
    boundary via argparse `choices` instead."""

    @pytest.mark.parametrize("value", ["1", "hybrid", "hybrid_above_genus"])
    def test_accepts_known_values(self, value):
        ns = _parse([
            "classify", "--input", "x", "--outdir", "y", "--nodes", "z",
            "--composite-version", value,
        ])
        assert ns.composite_version == value

    @pytest.mark.parametrize("value", [
        "hybrid-above-genus", "Hybrid_above_genus", "hybrid ", "2", "",
    ])
    def test_rejects_unknown_values(self, value):
        with pytest.raises(SystemExit):
            _parse([
                "classify", "--input", "x", "--outdir", "y", "--nodes", "z",
                "--composite-version", value,
            ])

    def test_help_text_documents_hybrid_above_genus(self):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        help_text = subparsers["classify"].format_help()
        assert "hybrid_above_genus" in help_text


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
    def test_defaults_on_compact(self, sub, argv):
        # The read-fate ledger is ON by default (compact tier); the in-DB copy
        # stays opt-in and "--read-ledger off" is the explicit opt-out.
        ns = _parse(argv)
        assert ns.read_ledger == "compact"
        assert ns.read_ledger_format == "csv.gz"
        assert ns.read_ledger_in_db is False
        assert _parse(argv + ["--read-ledger", "off"]).read_ledger == "off"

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


class TestRunAlignWorkflowDefaultLastM:
    """run-align and workflow silently ran lastal at LAST's own -m 10 default
    (no --last-m flag existed on either parser) while metagenome/batch/
    batch-metagenome/bait-eval all default to 1000 -- the same silent
    sensitivity-gap bug the 2026-08-18 fix addressed for the other three
    commands, just missed on these two. Confirmed via real production data
    (two regions' real .last.maf files had m=10 baked in, generated via one
    of these two commands). Fixed by adding --last-m (default 1000) to both
    parsers and threading it through to run_chunked_alignment()."""

    def test_run_align_last_m_defaults_to_1000(self, tmp_path, monkeypatch):
        from fillet import cli as cli_mod

        query = tmp_path / "x.fa"
        query.write_text(">r1\nACGT\n")
        ns = _parse([
            "run-align", "--aligner", "last", "--query", str(query),
            "--out", str(tmp_path / "out.tab"),
            "--last-db-prefix", str(tmp_path / "db"),
        ])

        captured = {}
        monkeypatch.setattr(
            cli_mod, "run_chunked_alignment",
            lambda **kw: captured.update(kw),
        )
        assert cli_mod.cmd_run_align(ns) == 0
        assert captured["last_m"] == 1000

    def test_run_align_last_m_explicit_override_reaches_alignment(self, tmp_path, monkeypatch):
        from fillet import cli as cli_mod

        query = tmp_path / "x.fa"
        query.write_text(">r1\nACGT\n")
        ns = _parse([
            "run-align", "--aligner", "last", "--query", str(query),
            "--out", str(tmp_path / "out.tab"),
            "--last-db-prefix", str(tmp_path / "db"), "--last-m", "10",
        ])

        captured = {}
        monkeypatch.setattr(
            cli_mod, "run_chunked_alignment",
            lambda **kw: captured.update(kw),
        )
        assert cli_mod.cmd_run_align(ns) == 0
        assert captured["last_m"] == 10

    def test_workflow_last_m_defaults_to_1000(self, tmp_path, monkeypatch):
        from fillet import cli as cli_mod

        query = tmp_path / "x.fa"
        query.write_text(">r1\nACGT\n")
        ns = _parse([
            "workflow", "--query", str(query), "--sample-id", "s1",
            "--outdir", str(tmp_path / "out"), "--aligner", "last",
            "--last-db-prefix", str(tmp_path / "db"),
            "--nodes", "z", "--names", "z2", "--yes",
        ])

        captured = {}
        monkeypatch.setattr(
            cli_mod, "run_chunked_alignment",
            lambda **kw: captured.update(kw),
        )
        monkeypatch.setattr(cli_mod, "cmd_classify", lambda classify_args: 0)
        assert cli_mod.cmd_workflow(ns) == 0
        assert captured["last_m"] == 1000


class TestBatchMetagenomeRequiresNodes:
    """H7 (2026-09-12): the 2026-07-15 fix let --taxonomy-tsv alone satisfy
    batch-metagenome's --nodes/--taxonomy-tsv mutually-exclusive-required
    group, so a run picking --taxonomy-tsv alone parsed fine -- but
    run_batch_metagenome_pipeline()'s DB-build stage (batch-metagenome always
    builds a shared LAST DB) unconditionally needs a real nodes_path, so that
    combination crashed at runtime with FileNotFoundError instead of failing
    fast at the CLI layer. Fixed by making --nodes unconditionally required
    for batch-metagenome specifically (mirroring `fillet metagenome`'s own
    --nodes required=True and cmd_batch()'s already-correct required-nodes
    handling for plain `fillet batch`), with --taxonomy-tsv now a genuinely
    optional classification-stage extra rather than a fake DB-build
    alternative. See also M11 (help text correction) for the sibling finding."""

    def test_taxonomy_tsv_alone_without_nodes_is_now_an_error(self):
        with pytest.raises(SystemExit):
            _parse([
                "batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "d",
                "--taxonomy-tsv", "tax.tsv",
            ])

    def test_neither_nodes_nor_taxonomy_tsv_is_an_error(self):
        with pytest.raises(SystemExit):
            _parse(["batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "d"])

    def test_nodes_still_works_as_before(self):
        ns = _parse([
            "batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "d",
            "--nodes", "n.dmp", "--names", "nm.dmp",
        ])
        assert ns.nodes == "n.dmp"
        assert ns.taxonomy_tsv is None
        assert ns.root_taxid == "1"

    def test_nodes_plus_taxonomy_tsv_both_accepted_together(self):
        """--taxonomy-tsv is now an optional classification-stage extra,
        combinable with the required --nodes -- not an alternative to it."""
        ns = _parse([
            "batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "d",
            "--nodes", "n.dmp", "--names", "nm.dmp", "--taxonomy-tsv", "tax.tsv",
        ])
        assert ns.nodes == "n.dmp"
        assert ns.taxonomy_tsv == "tax.tsv"

    def test_nodes_and_root_taxid_reach_run_batch_metagenome_pipeline(self, tmp_path, monkeypatch):
        from fillet import cli as cli_mod
        import fillet.metagenome as metagenome_mod

        samples_tsv = tmp_path / "samples.tsv"
        samples_tsv.write_text(
            "sample_id\toutdir\tquery\n"
            "s1\t" + str(tmp_path / "s1_out") + "\t" + str(tmp_path / "s1.fa") + "\n"
        )
        ns = _parse([
            "batch-metagenome", "--samples", str(samples_tsv), "--shared-db-dir", str(tmp_path / "shared"),
            "--nodes", "n.dmp", "--names", "nm.dmp", "--root-taxid", "131567", "--yes",
        ])

        captured = {}

        def _fake_run(samples, **kw):
            captured.update(kw)

        # cmd_batch_metagenome does `from .metagenome import run_batch_metagenome_pipeline`
        # INSIDE the function body -- patch the source module, not fillet.cli's own
        # namespace (which never holds a module-level reference to it at all).
        monkeypatch.setattr(metagenome_mod, "run_batch_metagenome_pipeline", _fake_run)
        assert cli_mod.cmd_batch_metagenome(ns) == 0
        assert captured["nodes_path"] == "n.dmp"
        assert captured["root_taxid"] == "131567"


class TestMetagenomeTaxonomyTsvHelpTextNotAFalseAlternative:
    """M11: `fillet metagenome --taxonomy-tsv`/`--names` help text used to
    claim --taxonomy-tsv was an unconditional alternative to --nodes/--names,
    but --nodes is registered required=True (Stage 2, DB-build/taxid-expansion)
    with no mutually-exclusive grouping -- the claim was simply false for this
    command (unlike plain 'fillet classify', which never builds a DB and so
    genuinely accepts --taxonomy-tsv as a standalone alternative)."""

    @staticmethod
    def _action(dest):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        met = subparsers["metagenome"]
        return next(a for a in met._actions if a.dest == dest)

    def test_names_help_no_longer_claims_unconditional_alternative(self):
        help_text = self._action("names").help
        assert "alternative: --taxonomy-tsv" not in help_text.lower()
        assert "required" in help_text.lower()

    def test_taxonomy_tsv_help_no_longer_claims_unconditional_alternative(self):
        help_text = self._action("taxonomy_tsv").help
        assert "not an alternative" in help_text.lower()

    def test_nodes_is_still_actually_required_argparse_action(self):
        # The help text fix only makes sense if --nodes really is required;
        # confirm that invariant hasn't drifted out from under the new wording.
        assert self._action("nodes").required is True


class TestHelpTextDoesNotLeakInternalsViaUnescapedPercent:
    """2026-10 audit finding: `metagenome --help`'s --ref-mode text contained a
    literal, unescaped `%` (in "+22.6% aggregate FP"). argparse's HelpFormatter
    applies %-style substitution to help strings, and a `%` not followed by a
    valid format spec doesn't raise -- it silently leaks ~2KB of the action's
    own internals (option_strings/dest/default/choices/etc., via `ascii(vars(
    action))`) into the rendered --help output instead of the intended prose,
    truncating the real explanation mid-sentence."""

    def test_metagenome_help_does_not_leak_action_internals(self):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        help_text = subparsers["metagenome"].format_help()
        assert "option_strings" not in help_text
        assert "'dest':" not in help_text
        assert "aggregate FP" in help_text  # the real prose must still render

    def test_no_subcommand_help_leaks_action_internals(self):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        for name, sub in subparsers.items():
            help_text = sub.format_help()
            assert "option_strings" not in help_text, f"{name} --help leaks action internals"
            assert "'dest':" not in help_text, f"{name} --help leaks action internals"


class TestBatchAndMetagenomeFlagsAllHaveHelpText:
    """2026-10 audit finding (chunk 36-38): 25 `fillet batch` flags and 15
    `fillet metagenome` flags were defined via bare add_argument() calls with
    no help= kwarg at all -- rendering as either no --help entry or a bare
    flag name with no description. Driven directly off the real parser
    (every action with option_strings must have non-empty help), not a
    hand-compiled list, so this can't silently regress if a future flag is
    added the same way."""

    def test_every_batch_flag_has_help_text(self):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        missing = [
            a.option_strings[0] for a in subparsers["batch"]._actions
            if a.option_strings and not a.help
        ]
        assert missing == []

    def test_every_metagenome_flag_has_help_text(self):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        missing = [
            a.option_strings[0] for a in subparsers["metagenome"]._actions
            if a.option_strings and not a.help
        ]
        assert missing == []

    @pytest.mark.parametrize("command", ["batch-metagenome", "workflow", "run-blast", "run-align"])
    def test_every_flag_of_the_other_pipeline_commands_has_help_text(self, command):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        missing = [
            a.option_strings[0] for a in subparsers[command]._actions
            if a.option_strings and not a.help
        ]
        assert missing == []

    @pytest.mark.parametrize("command", ["metagenome", "batch", "batch-metagenome"])
    def test_pipeline_evalue_and_max_target_seqs_help_matches_the_last_maf_path(self, command):
        """These pipelines always align with LAST and keep MAF output, so
        --evalue never reaches an aligner and --max-target-seqs acts only when
        chunked-DB MAFs are merged (builddb.merge_chunked_mafs)."""
        subparsers = build_parser()._subparsers._group_actions[0].choices
        helps = {a.dest: a.help for a in subparsers[command]._actions}
        assert "no effect" in helps["evalue"]
        assert "chunked" in helps["max_target_seqs"]
        assert "capped post-conversion" not in helps["max_target_seqs"]

    def test_export_unassigned_help_matches_the_taxid_zero_filter(self):
        """The command selects assigned_taxid = '0'; the read_assignment
        status values are compound strings, not the viewer's category names."""
        subparsers = build_parser()._subparsers._group_actions[0].choices
        eu = subparsers["export-unassigned"]
        assert "status other than 'assigned'" not in eu.description
        assert "taxid 0" in eu.description
        status_help = next(a.help for a in eu._actions if "--status" in a.option_strings)
        assert "em_demoted" not in status_help
        assert "unclassified:no_candidate_hits" in status_help

    def test_batch_kraken_db_help_does_not_cite_a_flag_batch_lacks(self):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        batch = subparsers["batch"]
        opts = {o for a in batch._actions for o in a.option_strings}
        assert "--taxid-file" not in opts
        kraken_help = next(a.help for a in batch._actions if "--kraken-db" in a.option_strings)
        assert "--taxid-file" not in kraken_help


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
    """2026-08-24: the opt-in `organelles-prokaryotes-no-plant-mito` ref_mode preset
    (builddb.py's RefModeConfig.include_plant_mito) needs a real --ref-mode
    choice on every subcommand that exposes --ref-mode at all, or it's
    unreachable from the CLI regardless of how correct the underlying config
    logic is -- the exact class of gap flagged before for other flags
    (see TestWorkflowThreadsUniweightIntoClassifyArgs)."""

    @pytest.mark.parametrize("command", ["metagenome", "batch", "batch-metagenome"])
    def test_new_preset_is_a_valid_ref_mode_choice(self, command):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        action = next(a for a in subparsers[command]._actions if a.dest == "ref_mode")
        assert "organelles-prokaryotes-no-plant-mito" in action.choices


_ORGANELLE_CAP_TEST_MINIMAL_ARGV = {
    "metagenome": ["--query", "q.fa", "--sample-id", "s1", "--outdir", "/out", "--nodes", "n.dmp"],
    "batch": ["--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp"],
}


class TestOrganelleCapOverrideCliFlags:
    """2026-09-16: --organelle-cap/--organelle-diversity-n (user-customizable
    organelle_cap/organelle_diversity_n, current shipped values as default,
    Tyler's ask) must exist on the two production build commands and default
    to None (no behavior change) when not passed."""

    @pytest.mark.parametrize("command", ["metagenome", "batch"])
    def test_flags_default_to_none(self, command):
        ns = _parse([command] + _ORGANELLE_CAP_TEST_MINIMAL_ARGV[command])
        assert ns.organelle_cap_override is None
        assert ns.organelle_diversity_n_override is None

    @pytest.mark.parametrize("command", ["metagenome", "batch"])
    def test_flags_parse_to_correct_dest_and_type(self, command):
        ns = _parse(
            [command] + _ORGANELLE_CAP_TEST_MINIMAL_ARGV[command]
            + ["--organelle-cap", "30", "--organelle-diversity-n", "12"]
        )
        assert ns.organelle_cap_override == 30
        assert ns.organelle_diversity_n_override == 12


class TestBarcodePerLocusCapOverrideCliFlags:
    """2026-09-16: --barcode-per-locus-cap (plants/fungi-specific
    barcode_per_locus_cap override, Tyler's "do 3 now before v1" ask -- see
    project memory for the real Calluna vulgaris rbcL-recovery writeup) must
    exist on the two production build commands and default to None (no
    behavior change) when not passed, mirroring
    TestOrganelleCapOverrideCliFlags's own pattern above."""

    @pytest.mark.parametrize("command", ["metagenome", "batch"])
    def test_flag_defaults_to_none(self, command):
        ns = _parse([command] + _ORGANELLE_CAP_TEST_MINIMAL_ARGV[command])
        assert ns.barcode_per_locus_cap_override is None

    @pytest.mark.parametrize("command", ["metagenome", "batch"])
    def test_flag_parses_to_correct_dest_and_type(self, command):
        ns = _parse(
            [command] + _ORGANELLE_CAP_TEST_MINIMAL_ARGV[command]
            + ["--barcode-per-locus-cap", "1"]
        )
        assert ns.barcode_per_locus_cap_override == 1

    def test_flag_not_present_on_batch_metagenome(self):
        """batch-metagenome is a separate, more limited pipeline engine that
        doesn't support --organelle-cap either (documented scope limit) --
        --barcode-per-locus-cap follows the same precedent."""
        subparsers = build_parser()._subparsers._group_actions[0].choices
        dests = {a.dest for a in subparsers["batch-metagenome"]._actions}
        assert "barcode_per_locus_cap_override" not in dests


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


class TestBatchGbifEvidenceFlags:
    """The GBIF conflict / minimum-observation flags exist on fillet batch."""

    def test_defaults_match_plausibility_command(self):
        from fillet.cli import _evidence_settings_from_args
        from fillet.plausibility import PlausibilityConfig
        args = _parse(["batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp"])
        settings = _evidence_settings_from_args(args)
        cfg = PlausibilityConfig()
        assert settings == {
            "gbif_palaeo_conflict": cfg.gbif_palaeo_conflict,
            "gbif_support_min_occurrences": cfg.gbif_support_min_occurrences,
            "gbif_support_min_occurrences_groups": tuple(cfg.gbif_support_min_occurrences_groups),
            "pollen_distance_factor": cfg.pollen_distance_factor,
            "pollen_max_tier": cfg.pollen_max_tier,
            "plausible_taxa_path": cfg.plausible_taxa_path,
            "plausible_taxa_extra": list(cfg.plausible_taxa_extra),
            "captive_prone": cfg.captive_prone,
            "captive_prone_path": cfg.captive_prone_path,
            "gbif_basis_of_record": tuple(cfg.gbif_basis_of_record),
        }

    def test_values_parsed(self):
        from fillet.cli import _evidence_settings_from_args
        args = _parse(["batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp",
                       "--gbif-palaeo-conflict", "support", "--gbif-min-observations", "5",
                       "--gbif-min-observations-groups", "none",
                       "--pollen-distance-factor", "1", "--pollen-max-tier", "native"])
        assert _evidence_settings_from_args(args) == {
            "gbif_palaeo_conflict": "support", "gbif_support_min_occurrences": 5,
            "gbif_support_min_occurrences_groups": (),
            "pollen_distance_factor": 1.0, "pollen_max_tier": "native",
            "plausible_taxa_path": None, "plausible_taxa_extra": [],
            "captive_prone": True, "captive_prone_path": None,
            "gbif_basis_of_record": ("HUMAN_OBSERVATION", "MACHINE_OBSERVATION"),
        }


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


class TestBatchMetagenomeFossilTableFlag:
    """--fossil-table is defined on the batch-metagenome subparser (help text:
    "Applied to all samples in the batch. Matched records gain fos_support=True"),
    the same as it is on `fillet batch` -- but cmd_batch_metagenome() never read
    args.fossil_table at all, and run_batch_metagenome_pipeline() had no
    fossil_table parameter or any fossil-related code anywhere in its body.
    The flag parsed fine and was silently and completely ignored: the same bug
    SHAPE as H6 (a defined-but-never-forwarded flag), found during a later
    systematic re-check of batch-metagenome's remaining flags."""

    def test_flag_parses(self):
        args = _parse([
            "batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "d",
            "--nodes", "n.dmp", "--fossil-table", "fossils.tsv",
        ])
        assert args.fossil_table == "fossils.tsv"

    def test_flag_defaults_to_none(self):
        args = _parse([
            "batch-metagenome", "--samples", "s.tsv", "--shared-db-dir", "d",
            "--nodes", "n.dmp",
        ])
        assert args.fossil_table is None

    def test_flag_forwarded_to_run_batch_metagenome_pipeline(self, tmp_path):
        """The parsed flag must actually reach run_batch_metagenome_pipeline,
        not just parse -- cmd_batch_metagenome() previously never forwarded
        it at all (this call would have raised a KeyError on
        mock_run.call_args.kwargs["fossil_table"] before the fix, since the
        kwarg was never passed)."""
        from unittest.mock import patch

        samples_tsv = tmp_path / "s.tsv"
        samples_tsv.write_text("sample_id\toutdir\tquery\ns1\t/out/s1\tq.fa\n")
        args = _parse([
            "batch-metagenome", "--samples", str(samples_tsv), "--shared-db-dir", "/out",
            "--nodes", "n.dmp", "--fossil-table", "fossils.tsv", "--yes",
        ])
        with patch("fillet.metagenome.run_batch_metagenome_pipeline") as mock_run:
            from fillet import cli as cli_module
            cli_module.cmd_batch_metagenome(args)
        assert mock_run.call_count == 1
        assert mock_run.call_args.kwargs["fossil_table"] == "fossils.tsv"


class TestAnchorPullFlags:
    """--anchor-pull/--anchor-pull-max-per-seed/--anchor-pull-max-descendants:
    opt-in (off by default) companion to --max-seed-rank. The real
    implementation lives entirely inside batch.py's run_pipeline()
    `if use_shared_db:` branch (_build_shared_db()'s BFS-expansion step, per
    project_anchor_pull_generalization memory). `fillet batch` uses
    use_shared_db=True, so anchor-pull genuinely works there. `fillet
    metagenome` (H4 fix, 2026-09-12) always calls run_pipeline() with
    use_shared_db=False (single sample, no group-DB concept applies), which
    routes to run_metagenome_pipeline() instead -- a function with no
    anchor_pull parameter anywhere -- so --anchor-pull on `fillet metagenome`
    is now a hard CLI error rather than a silent no-op. NOT wired into
    `batch-metagenome` either, which uses a separate engine (metagenome.py's
    run_batch_metagenome_pipeline) -- a documented scope limit, not an
    oversight."""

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

    def test_metagenome_anchor_pull_is_a_hard_error_not_a_silent_no_op(self):
        """H4: --anchor-pull on 'fillet metagenome' has no implementation on the
        single-sample (use_shared_db=False) path -- run_metagenome_pipeline()
        has no anchor_pull parameter at all. Before the fix, cmd_metagenome
        forwarded anchor_pull=True to run_pipeline() anyway, where it was
        silently dropped (never reached any code that acts on it). Now it
        must fail loudly instead, and must NOT call run_pipeline() at all."""
        from unittest.mock import patch

        args = _parse([
            "metagenome", "--query", "q.fa", "--sample-id", "s1", "--outdir", "/out",
            "--nodes", "n.dmp", "--anchor-pull", "--anchor-pull-max-descendants", "5000", "--yes",
        ])
        with patch("fillet.batch.run_pipeline") as mock_run:
            from fillet import cli as cli_module
            rc = cli_module.cmd_metagenome(args)
        assert rc == 1
        assert mock_run.call_count == 0

    def test_metagenome_without_anchor_pull_still_calls_run_pipeline(self):
        """Sanity check: the new hard-error guard must not fire for ordinary
        runs that never pass --anchor-pull."""
        from unittest.mock import patch

        args = _parse([
            "metagenome", "--query", "q.fa", "--sample-id", "s1", "--outdir", "/out",
            "--nodes", "n.dmp", "--yes",
        ])
        with patch("fillet.batch.run_pipeline") as mock_run:
            from fillet import cli as cli_module
            cli_module.cmd_metagenome(args)
        assert mock_run.call_count == 1
        assert mock_run.call_args.kwargs["anchor_pull"] is False

    def test_metagenome_organelle_cap_is_a_hard_error_not_a_silent_no_op(self):
        """2026-10 audit finding: --organelle-cap/--organelle-diversity-n/
        --barcode-per-locus-cap are only consumed inside _build_shared_db()'s
        `if use_shared_db:` branch (batch.py) -- same root cause as the
        --anchor-pull guard above. 'fillet metagenome' always calls
        run_pipeline() with use_shared_db=False, so these were silently
        ignored rather than doing what their help text promises. Now a hard
        error, matching the --anchor-pull precedent."""
        from unittest.mock import patch

        args = _parse([
            "metagenome", "--query", "q.fa", "--sample-id", "s1", "--outdir", "/out",
            "--nodes", "n.dmp", "--organelle-cap", "30", "--yes",
        ])
        with patch("fillet.batch.run_pipeline") as mock_run:
            from fillet import cli as cli_module
            rc = cli_module.cmd_metagenome(args)
        assert rc == 1
        assert mock_run.call_count == 0

    def test_metagenome_organelle_diversity_n_is_also_a_hard_error(self):
        from unittest.mock import patch

        args = _parse([
            "metagenome", "--query", "q.fa", "--sample-id", "s1", "--outdir", "/out",
            "--nodes", "n.dmp", "--organelle-diversity-n", "12", "--yes",
        ])
        with patch("fillet.batch.run_pipeline") as mock_run:
            from fillet import cli as cli_module
            rc = cli_module.cmd_metagenome(args)
        assert rc == 1
        assert mock_run.call_count == 0

    def test_metagenome_barcode_per_locus_cap_is_also_a_hard_error(self):
        from unittest.mock import patch

        args = _parse([
            "metagenome", "--query", "q.fa", "--sample-id", "s1", "--outdir", "/out",
            "--nodes", "n.dmp", "--barcode-per-locus-cap", "4", "--yes",
        ])
        with patch("fillet.batch.run_pipeline") as mock_run:
            from fillet import cli as cli_module
            rc = cli_module.cmd_metagenome(args)
        assert rc == 1
        assert mock_run.call_count == 0

    def test_metagenome_without_organelle_flags_still_calls_run_pipeline(self):
        """Sanity check: the new hard-error guard must not fire for ordinary
        runs that never pass any of the three shared-DB-only flags."""
        from unittest.mock import patch

        args = _parse([
            "metagenome", "--query", "q.fa", "--sample-id", "s1", "--outdir", "/out",
            "--nodes", "n.dmp", "--yes",
        ])
        with patch("fillet.batch.run_pipeline") as mock_run:
            from fillet import cli as cli_module
            cli_module.cmd_metagenome(args)
        assert mock_run.call_count == 1

    @pytest.mark.parametrize("extra", [
        ["--anchor-pull"], ["--organelle-cap", "30"],
        ["--organelle-diversity-n", "12"], ["--barcode-per-locus-cap", "1"],
    ])
    def test_batch_no_shared_db_refuses_shared_db_only_flags(self, extra, capsys):
        """The --no-shared-db per-sample path never reaches _build_shared_db(),
        the only consumer of these flags."""
        from unittest.mock import patch

        args = _parse(
            ["batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp",
             "--no-shared-db", "--yes"] + extra
        )
        with patch("fillet.batch.run_batch_pipeline") as mock_run:
            from fillet import cli as cli_module
            rc = cli_module.cmd_batch(args)
        assert rc == 1
        assert mock_run.call_count == 0
        assert extra[0] in capsys.readouterr().err

    @pytest.mark.parametrize("no_shared", [True, False])
    def test_batch_still_runs_when_the_combination_is_valid(self, no_shared):
        from unittest.mock import patch

        argv = ["batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp", "--yes"]
        argv += ["--no-shared-db"] if no_shared else ["--organelle-cap", "30", "--anchor-pull"]
        args = _parse(argv)
        with patch("fillet.batch.run_batch_pipeline") as mock_run:
            from fillet import cli as cli_module
            cli_module.cmd_batch(args)
        assert mock_run.call_count == 1

    def test_metagenome_help_says_the_three_overrides_are_unsupported(self):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        helps = {a.dest: a.help for a in subparsers["metagenome"]._actions}
        for dest in ("organelle_cap_override", "organelle_diversity_n_override",
                     "barcode_per_locus_cap_override"):
            assert "NOT SUPPORTED" in helps[dest], dest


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
        args.viewer_json = True  # w16: the duplicate .viewer.json is opt-in (--viewer-json)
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


class TestBuildKrakenDbForceFlag:
    """--force (opt-in, default off): bypasses ExistingBuildDirectoryError so a
    caller can intentionally rebuild into a --db-dir that already holds output
    from a previous build. dbfetch.build_kraken_db()'s own docstring and
    ExistingBuildDirectoryError's message both advertise this as "--force on
    the CLI", but the flag itself was never actually registered on the
    build-kraken-db subparser nor forwarded by cmd_build_kraken_db -- so the
    documented recovery path for a crashed/partial build (real scenario: a
    host reboot mid-build) had no way to actually be invoked from the CLI."""

    def test_defaults_to_false(self):
        args = _parse([
            "build-kraken-db", "--db-dir", "/db", "--blast-db-dir", "/blast",
            "--nodes", "n.dmp", "--accession-index", "idx.tsv.gz",
        ])
        assert args.force is False

    def test_flag_sets_true(self):
        args = _parse([
            "build-kraken-db", "--db-dir", "/db", "--blast-db-dir", "/blast",
            "--nodes", "n.dmp", "--accession-index", "idx.tsv.gz",
            "--force",
        ])
        assert args.force is True

    def test_flag_forwarded_to_build_kraken_db(self):
        from unittest.mock import patch
        args = _parse([
            "build-kraken-db", "--db-dir", "/db", "--blast-db-dir", "/blast",
            "--nodes", "n.dmp", "--accession-index", "idx.tsv.gz",
            "--force",
        ])
        with patch("fillet.dbfetch.build_kraken_db") as mock_build:
            from fillet import cli as cli_module
            cli_module.cmd_build_kraken_db(args)
        assert mock_build.call_count == 1
        assert mock_build.call_args.kwargs["force"] is True

    def test_default_false_forwarded_to_build_kraken_db(self):
        from unittest.mock import patch
        args = _parse([
            "build-kraken-db", "--db-dir", "/db", "--blast-db-dir", "/blast",
            "--nodes", "n.dmp", "--accession-index", "idx.tsv.gz",
        ])
        with patch("fillet.dbfetch.build_kraken_db") as mock_build:
            from fillet import cli as cli_module
            cli_module.cmd_build_kraken_db(args)
        assert mock_build.call_count == 1
        assert mock_build.call_args.kwargs["force"] is False


class TestBuildPalaeoDbCommand:
    """`fillet build-palaeo-db` -- mirrors TestDownloadNtCommand's structure:
    argument parsing + defaults, then wiring (cmd_build_palaeo_db actually
    calls fillet.palaeo_dbfetch.build_palaeo_db with the parsed values)."""

    def test_defaults(self):
        args = _parse(["build-palaeo-db"])
        assert args.output is None
        assert args.work_dir is None
        assert args.sources is None
        assert args.phylacine_dir is None
        assert args.phylacine_range_variant == "Present_natural"
        assert args.fossahul_csv is None
        assert args.packrat_data_dir is None
        assert args.mega14c_xlsx is None
        assert args.pbdb_base_names is None
        assert args.neotoma_dataset_types is None
        assert args.neotoma_max_datasets == 0
        assert args.geoboundaries_geojson is None
        assert args.geoboundaries_metadata is None
        assert args.force is False

    def test_parses_all_overrides(self):
        args = _parse([
            "build-palaeo-db",
            "--output", "/tmp/out.sqlite",
            "--work-dir", "/tmp/work",
            "--sources", "pbdb,neotoma",
            "--phylacine-dir", "/data/phylacine",
            "--phylacine-range-variant", "Current",
            "--fossahul-csv", "/data/fossahul.csv",
            "--packrat-data-dir", "/data/packrat",
            "--mega14c-xlsx", "/data/mega14c.xlsx",
            "--pbdb-base-names", "Mammalia,Aves",
            "--neotoma-dataset-types", "vertebrate fauna,plant macrofossils",
            "--neotoma-max-datasets", "50",
            "--geoboundaries-geojson", "/data/gb.geojson",
            "--geoboundaries-metadata", "/data/gb_meta.json",
            "--force",
        ])
        assert args.output == "/tmp/out.sqlite"
        assert args.work_dir == "/tmp/work"
        assert args.sources == "pbdb,neotoma"
        assert args.phylacine_dir == "/data/phylacine"
        assert args.phylacine_range_variant == "Current"
        assert args.fossahul_csv == "/data/fossahul.csv"
        assert args.packrat_data_dir == "/data/packrat"
        assert args.mega14c_xlsx == "/data/mega14c.xlsx"
        assert args.pbdb_base_names == "Mammalia,Aves"
        assert args.neotoma_dataset_types == "vertebrate fauna,plant macrofossils"
        assert args.neotoma_max_datasets == 50
        assert args.geoboundaries_geojson == "/data/gb.geojson"
        assert args.geoboundaries_metadata == "/data/gb_meta.json"
        assert args.force is True

    def test_cmd_calls_build_palaeo_db_with_parsed_values(self):
        from unittest.mock import patch

        from fillet.cli import cmd_build_palaeo_db

        args = _parse([
            "build-palaeo-db", "--output", "/tmp/out.sqlite",
            "--sources", "pbdb,neotoma", "--pbdb-base-names", "Mammalia,Aves",
            "--neotoma-dataset-types", "vertebrate fauna", "--force",
        ])
        with patch("fillet.palaeo_dbfetch.build_palaeo_db", return_value={}) as mock_build:
            rc = cmd_build_palaeo_db(args)
        assert rc == 0
        mock_build.assert_called_once()
        _, kwargs = mock_build.call_args
        assert mock_build.call_args[0][0] == "/tmp/out.sqlite"
        assert kwargs["sources"] == ["pbdb", "neotoma"]
        assert kwargs["pbdb_base_names"] == ["Mammalia", "Aves"]
        assert kwargs["neotoma_dataset_types"] == ["vertebrate fauna"]
        assert kwargs["force"] is True

    def test_cmd_passes_none_lists_through_when_not_given(self):
        from unittest.mock import patch

        from fillet.cli import cmd_build_palaeo_db

        args = _parse(["build-palaeo-db"])
        with patch("fillet.palaeo_dbfetch.build_palaeo_db", return_value={}) as mock_build:
            cmd_build_palaeo_db(args)
        _, kwargs = mock_build.call_args
        assert kwargs["sources"] is None
        assert kwargs["pbdb_base_names"] is None
        assert kwargs["neotoma_dataset_types"] is None
        assert kwargs["force"] is False

    def test_cmd_returns_1_and_prints_error_on_runtime_error(self, capsys):
        from unittest.mock import patch

        from fillet.cli import cmd_build_palaeo_db

        args = _parse(["build-palaeo-db", "--output", "/tmp/out.sqlite"])
        with patch("fillet.palaeo_dbfetch.build_palaeo_db", side_effect=RuntimeError("already exists")):
            rc = cmd_build_palaeo_db(args)
        assert rc == 1
        assert "already exists" in capsys.readouterr().err

    def test_dispatch_routes_to_cmd_build_palaeo_db(self):
        from unittest.mock import patch

        import fillet.cli as cli_module

        args = _parse(["build-palaeo-db"])
        with patch.object(cli_module, "cmd_build_palaeo_db", return_value=0) as mock_cmd:
            rc = cli_module.main(["build-palaeo-db"])
        mock_cmd.assert_called_once()
        assert rc == 0


class TestBatchParityFlags:
    """`fillet batch` previously lacked ~20 flags that run_batch_pipeline()
    already accepts and that `fillet metagenome`/`batch-metagenome` already
    expose (H6), plus never forwarded an already-parsed --max-kraken-dup-rate
    (M7). Both fixed together since they touch the same cmd_batch() call
    site to run_batch_pipeline()."""

    def _base_argv(self, **extra):
        argv = [
            "batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp", "--yes",
        ]
        for k, v in extra.items():
            argv.append(k)
            if v is not True:
                argv.append(str(v))
        return argv

    def test_new_flags_parse_with_expected_defaults(self):
        args = _parse(self._base_argv())
        assert args.no_deconvolve is False
        assert args.no_curate_refs is False
        assert args.no_viewer is False
        assert args.sqlite_viewer is True
        assert args.mini_db is False
        assert args.max_clade_db_mb == 50.0
        assert args.mini_db_timeout_min == 30.0
        assert args.max_clade_seqs_per_taxon == 5000
        assert args.max_parallel_mini_dbs == 1
        assert args.min_ref_length == 300
        assert args.max_ref_n_fraction == 0.5
        assert args.dedup_similarity == 0.90
        assert args.ref_scope == "all"
        assert args.nt_index is None
        assert args.custom_ref_taxid_map is None
        assert args.max_kraken_dup_rate is None

    def test_new_flags_can_be_set(self):
        args = _parse(self._base_argv(**{
            "--no-deconvolve": True,
            "--no-curate-refs": True,
            "--no-viewer": True,
            "--no-sqlite-viewer": True,
            "--mini-db": True,
            "--max-clade-db-mb": 12.5,
            "--mini-db-timeout-min": 5,
            "--max-clade-seqs": 111,
            "--max-parallel-mini-dbs": 4,
            "--min-ref-length": 250,
            "--max-ref-n-fraction": 0.25,
            "--dedup-similarity": 0.95,
            "--ref-scope": "organelle",
            "--nt-index": "idx.tsv.gz",
            "--custom-ref-taxid-map": "map.txt",
            "--max-kraken-dup-rate": 0.3,
        }))
        assert args.no_deconvolve is True
        assert args.no_curate_refs is True
        assert args.no_viewer is True
        assert args.sqlite_viewer is False
        assert args.mini_db is True
        assert args.max_clade_db_mb == 12.5
        assert args.mini_db_timeout_min == 5.0
        assert args.max_clade_seqs_per_taxon == 111
        assert args.max_parallel_mini_dbs == 4
        assert args.min_ref_length == 250
        assert args.max_ref_n_fraction == 0.25
        assert args.dedup_similarity == 0.95
        assert args.ref_scope == "organelle"
        assert args.nt_index == "idx.tsv.gz"
        assert args.custom_ref_taxid_map == "map.txt"
        assert args.max_kraken_dup_rate == 0.3

    def test_new_flags_forwarded_to_run_batch_pipeline(self):
        from unittest.mock import patch

        args = _parse(self._base_argv(**{
            "--no-deconvolve": True,
            "--no-curate-refs": True,
            "--no-viewer": True,
            "--no-sqlite-viewer": True,
            "--mini-db": True,
            "--max-clade-db-mb": 12.5,
            "--mini-db-timeout-min": 5,
            "--max-clade-seqs": 111,
            "--max-parallel-mini-dbs": 4,
            "--min-ref-length": 250,
            "--max-ref-n-fraction": 0.25,
            "--dedup-similarity": 0.95,
            "--ref-scope": "organelle",
            "--nt-index": "idx.tsv.gz",
            "--custom-ref-taxid-map": "map.txt",
            "--max-kraken-dup-rate": 0.3,
        }))
        with patch("fillet.batch.run_batch_pipeline") as mock_run:
            from fillet import cli as cli_module
            cli_module.cmd_batch(args)
        assert mock_run.call_count == 1
        kw = mock_run.call_args.kwargs
        assert kw["no_deconvolve"] is True
        assert kw["curate_refs"] is False  # no_curate_refs=True inverted
        assert kw["no_viewer"] is True
        assert kw["sqlite_viewer"] is False
        assert kw["use_mini_db"] is True
        assert kw["max_clade_db_mb"] == 12.5
        assert kw["mini_db_timeout_min"] == 5.0
        assert kw["max_clade_seqs_per_taxon"] == 111
        assert kw["max_parallel_mini_dbs"] == 4
        assert kw["min_ref_length"] == 250
        assert kw["max_ref_n_fraction"] == 0.25
        assert kw["dedup_similarity"] == 0.95
        assert kw["ref_scope"] == "organelle"
        assert kw["nt_index_path"] == "idx.tsv.gz"
        assert kw["custom_ref_taxid_map"] == "map.txt"
        assert kw["max_kraken_dup_rate"] == 0.3


class TestBatchThreadsPerSampleWarnsItHasNoEffect:
    """2026-10 audit finding (chunk 36-38): `fillet batch --threads-per-sample`
    is accepted with detailed help text promising real per-sample concurrency
    (matching the sibling `batch-metagenome` subcommand, which genuinely has
    it), but run_batch_pipeline()/batch.py has NO concurrency machinery at
    all -- cmd_batch() never even reads args.threads_per_sample. A user
    relying on the documented behavior (e.g. --threads 128
    --threads-per-sample 16, expecting 8 parallel samples x 16 threads) would
    silently get 128 threads on ONE sample at a time instead -- an
    operationally dangerous silent mismatch given this project's own past
    host-load-crisis history. cmd_batch() now warns loudly (even under -y,
    the exact non-interactive case most likely to hide this) instead of
    silently doing the wrong thing."""

    def _base_argv(self, **extra):
        argv = [
            "batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp", "--yes",
        ]
        for k, v in extra.items():
            argv.append(k)
            if v is not True:
                argv.append(str(v))
        return argv

    def test_warns_when_threads_per_sample_implies_real_parallelism(self, capsys):
        from unittest.mock import patch
        from fillet import cli as cli_module

        args = _parse(self._base_argv(**{"--threads": 128, "--threads-per-sample": 16}))
        with patch("fillet.batch.run_batch_pipeline"):
            cli_module.cmd_batch(args)
        err = capsys.readouterr().err
        assert "no concurrency support" in err
        assert "sequentially" in err
        assert "batch-metagenome" in err

    def test_no_warning_when_threads_per_sample_implies_no_parallelism(self, capsys):
        from unittest.mock import patch
        from fillet import cli as cli_module

        # threads // threads_per_sample == 1 here -- the implied parallelism
        # (1 sample at a time) already matches the real sequential behavior,
        # so nothing is actually being silently violated.
        args = _parse(self._base_argv(**{"--threads": 16, "--threads-per-sample": 16}))
        with patch("fillet.batch.run_batch_pipeline"):
            cli_module.cmd_batch(args)
        err = capsys.readouterr().err
        assert "no concurrency support" not in err

    def test_no_warning_on_a_default_run_that_never_mentions_the_flag(self, capsys, tmp_path):
        from unittest.mock import patch
        from fillet import cli as cli_module

        argv = ["batch", "--metadata", "m.xlsx", "--outdir", str(tmp_path / "out"),
                "--nodes", "n.dmp", "--yes", "--threads", "128"]
        args = _parse(argv)
        with patch("fillet.batch.run_batch_pipeline"):
            cli_module.cmd_batch(args)
        assert "--threads-per-sample" not in capsys.readouterr().err
        assert args.threads_per_sample is None

    def test_help_no_longer_promises_concurrency_or_a_default_of_16(self):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        actions = {a.dest: a for a in subparsers["batch"]._actions}
        tps_help = actions["threads_per_sample"].help
        assert "default: 16" not in tps_help
        assert "no effect" in tps_help.lower()
        assert "--threads-per-sample" not in actions["threads"].help


class TestQuickLcaOverrideFlagsHaveHelpText:
    """M12: 41 of the 42 'quick RELIC-LCA override' flags rendered with zero
    help text in --help output because add_lca_override_args() only set
    help= for min_composite_authenticity (the one key present in
    _QUICK_LCA_CLI_DEFAULTS). Every other flag must now have real, non-empty
    help text sourced from _QUICK_LCA_HELP."""

    def test_every_quick_lca_flag_key_has_help_or_cli_default_entry(self):
        from fillet.cli import QUICK_LCA_FLAGS, _QUICK_LCA_HELP, _QUICK_LCA_CLI_DEFAULTS

        missing = [
            key for _flag, _section, key, _caster in QUICK_LCA_FLAGS
            if key not in _QUICK_LCA_HELP and key not in _QUICK_LCA_CLI_DEFAULTS
        ]
        assert missing == []

    def test_sample_of_previously_blank_flags_render_real_help_text(self):
        # Spot-check a handful of the 41 flags the finding named explicitly.
        subparsers = build_parser()._subparsers._group_actions[0].choices
        help_text = subparsers["classify"].format_help()
        for flag, expect_substring in [
            ("--ses-combined-filter", "bacteria-only"),
            ("--windows-rank-promote-threshold", "rank-promotion"),
            ("--damage-mode", "damage-aware"),
            ("--taxon-damage-weight", "damage-likelihood"),
            ("--regional-prior-weight", "regional-taxa"),
        ]:
            assert flag in help_text
            idx = help_text.index(flag, help_text.index(flag) + 1)
            # Collapse argparse's line-wrapping whitespace so a substring
            # split across a wrapped line doesn't spuriously fail the check.
            snippet = " ".join(help_text[idx:idx + 400].lower().split())
            assert expect_substring in snippet, f"{flag} help text missing expected content: {snippet!r}"

    def test_no_quick_lca_flag_has_argparse_default_help_suppress(self):
        # Regression guard: previously argparse.add_argument() was called with
        # no help= kwarg at all for 41/42 flags, which renders as either no
        # entry or a bare flag name with no description in --help. Assert
        # every flag's help attribute (as stored on the action) is a
        # non-empty string.
        parser = build_parser()
        subparsers = parser._subparsers._group_actions[0].choices
        classify_parser = subparsers["classify"]
        from fillet.cli import QUICK_LCA_FLAGS

        flag_names = {flag for flag, _s, _k, _c in QUICK_LCA_FLAGS}
        checked = 0
        for action in classify_parser._actions:
            if action.option_strings and action.option_strings[0] in flag_names:
                assert action.help, f"{action.option_strings[0]} has no help text"
                checked += 1
        assert checked == len(flag_names)


class TestQuickLcaHelpDefaultsMatchDefaultConfigToml:
    """2026-10 audit finding (chunk 36-38): 6 _QUICK_LCA_HELP entries claimed
    "library default: X = no filter" where X is relic_lca.py's own bare
    internal fallback -- technically true about the CODE-level default, but
    misleading about what a user actually experiences, since every real CLI
    invocation loads default_config.toml first (via load_config(None)), which
    sets a DIFFERENT, usually stricter value. Driven directly off the real
    parsed TOML (not a hardcoded second copy of the numbers) so this can't
    silently drift out of sync again if default_config.toml ever changes."""

    def test_previously_wrong_defaults_now_state_the_real_effective_value(self):
        import re
        from fillet.cli import _QUICK_LCA_HELP
        from fillet.config import load_config

        _re_tokens = re.compile(r"(?<![\w.])\d+(?:\.\d+)?(?:[eE][+-]?\d+)?")

        cfg = load_config(None)
        cases = [
            ("min_bitscore", "hit_filters"),
            ("max_evalue", "hit_filters"),
            ("min_aln_len", "hit_filters"),
            ("min_pident", "hit_filters"),
            ("min_read_len", "hit_filters"),
            ("regional_prior", "weights"),
            ("min_posterior_species", "assignment"),
            ("min_posterior_genus", "assignment"),
            ("min_posterior_family", "assignment"),
        ]
        for key, section in cases:
            real_value = cfg[section][key]
            help_text = _QUICK_LCA_HELP[key]
            # Compare whole numeric tokens, not substrings: "2" or "4" is a
            # substring of "24", so substring matching would pass on real drift.
            help_numbers = set(_re_tokens.findall(help_text))
            # Accept either Python's str() formatting or TOML-style scientific
            # notation (str(1e-05) == "1e-05", but default_config.toml itself
            # literally reads "1e-5", and a human-written help string would
            # naturally match the TOML's own notation) -- both represent the
            # identical value, this just avoids a spurious failure over float
            # repr style (e.g. exponent zero-padding).
            import re as _re
            candidates = {str(real_value)}
            if isinstance(real_value, float) and real_value != 0:
                candidates.add(f"{real_value:g}")
                candidates.add(_re.sub(r"e([+-])0*(\d)", r"e\1\2", f"{real_value:g}"))
            assert candidates & help_numbers, (
                f"{key}: default_config.toml's real value {real_value!r} not "
                f"mentioned in its help text: {help_text!r}"
            )
            # Must also name default_config.toml explicitly, not just the number
            # (a coincidental number match without the explanatory context
            # would still mislead a user about WHY the real behavior differs
            # from the stated library/code default).
            assert "default_config.toml" in help_text


class TestMetagenomeStage2FlagsFiledUnderStage2Heading:
    """2026-10 audit finding (chunk 36-38): 12 `fillet metagenome` flags were
    filed under the "Stage 4: RELIC-LCA classification" --help group, even
    though they're all reference-selection/curation/DB-build concerns
    (Stage 2) -- several even SAID SO in their own help text (e.g. --names:
    "required... for the DB-build/taxid-expansion stage"). Purely a --help
    display fix: argparse groups don't affect parsing, dest/choices/defaults
    are unchanged, only which heading each flag's entry renders under."""

    _MOVED_FLAGS = [
        "--names", "--no-curate-refs", "--min-ref-length", "--max-ref-n-fraction",
        "--ref-scope", "--ref-mode", "--organelle-cap", "--organelle-diversity-n",
        "--barcode-per-locus-cap", "--nt-index", "--custom-ref-taxid-map",
        "--max-seqs-per-taxon", "--dedup-similarity",
    ]

    def _metagenome_parser(self):
        subparsers = build_parser()._subparsers._group_actions[0].choices
        return subparsers["metagenome"]

    def test_moved_flags_are_now_under_stage_2_not_stage_4(self):
        met = self._metagenome_parser()
        for flag in self._MOVED_FLAGS:
            action = next(a for a in met._actions if flag in a.option_strings)
            assert action.container.title == "Stage 2: Subset LAST database", (
                f"{flag} is filed under {action.container.title!r}, expected Stage 2"
            )

    def test_moved_flags_still_parse_with_unchanged_dest_and_default(self):
        met = self._metagenome_parser()
        args = met.parse_args([
            "--sample-id", "x", "--outdir", "o", "--nodes", "n.dmp",
            "--names", "nm.dmp", "--ref-mode", "full", "--min-ref-length", "500",
            "--dedup-similarity", "0.75",
        ])
        assert args.names == "nm.dmp"
        assert args.ref_mode == "full"
        assert args.min_ref_length == 500
        assert args.dedup_similarity == 0.75
        # Defaults for flags not passed must be unchanged by the move.
        assert args.ref_scope == "all"
        assert args.no_curate_refs is False

    def test_taxonomy_tsv_and_classification_flags_remain_under_stage_4(self):
        # Regression guard: the move must not have accidentally pulled a
        # genuinely Stage-4 flag along with it.
        met = self._metagenome_parser()
        for flag in ("--taxonomy-tsv", "--em-iterations", "--mini-db", "--uniqueness-index"):
            action = next(a for a in met._actions if flag in a.option_strings)
            assert action.container.title == "Stage 4: RELIC-LCA classification", (
                f"{flag} is filed under {action.container.title!r}, expected Stage 4"
            )


class TestDeconvolveIndexWithoutDbWarns:
    """`fillet deconvolve --index` (mini_db_index_path) only speeds up
    per-clade mini-DB reference extraction, which itself requires --db
    (--blast-db-dir) -- cmd_deconvolve derives use_mini_db solely from
    whether --db was passed, and deconvolution.run_deconvolution() only ever
    reads mini_db_index_path inside its own `if _do_mini_db` branch (gated on
    blast_db_dir being set). So --index without --db reached
    run_deconvolution as a kwarg but was never read anywhere -- a silent,
    completely undetectable no-op. cmd_deconvolve now warns on stderr in
    that specific combination instead of staying silent."""

    @staticmethod
    def _make_sample_dir(tmp_path):
        sample_dir = tmp_path / "sample_out"
        sample_dir.mkdir()
        (sample_dir / "s1.taxon_summary.tsv").write_text("taxid\tname\trank\tsample_id\n")
        (sample_dir / "s1.read_assignments.tsv").write_text("read_id\tsample_id\tassigned_taxid\n")
        return sample_dir

    @staticmethod
    def _make_taxdump(tmp_path):
        nodes = tmp_path / "nodes.dmp"
        names = tmp_path / "names.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        names.write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
        return nodes, names

    def _namespace(self, tmp_path, *, blast_db_dir=None, mini_db_index_path=None):
        sample_dir = self._make_sample_dir(tmp_path)
        nodes, names = self._make_taxdump(tmp_path)
        return argparse.Namespace(
            sample_dir=str(sample_dir), clades=None, prefix=None,
            nodes=str(nodes), names=str(names), taxonomy_tsv=None, root_taxid="1",
            blast_db_dir=blast_db_dir, mini_db_index_path=mini_db_index_path, query_fasta=None,
            threads=4, max_clade_seqs_per_taxon=5000, max_clade_db_mb=100.0,
            mini_db_timeout_min=30.0, min_species_reads=10, min_clade_reads=20,
            sensitivity="balanced", no_length_normalize=False, estimate_runtime=False,
        )

    def test_index_without_db_warns_and_is_ignored(self, tmp_path, capsys):
        from fillet import cli as cli_mod

        index_path = tmp_path / "nt_accession_index.tsv.gz"
        index_path.write_text("")
        ns = self._namespace(tmp_path, blast_db_dir=None, mini_db_index_path=str(index_path))
        rc = cli_mod.cmd_deconvolve(ns)
        assert rc == 0
        captured = capsys.readouterr()
        assert "no effect without --db" in captured.err
        assert "Ignoring --index" in captured.err

    def test_no_warning_when_index_not_passed(self, tmp_path, capsys):
        from fillet import cli as cli_mod

        ns = self._namespace(tmp_path, blast_db_dir=None, mini_db_index_path=None)
        rc = cli_mod.cmd_deconvolve(ns)
        assert rc == 0
        captured = capsys.readouterr()
        assert "no effect without --db" not in captured.err

    def test_no_warning_when_index_passed_with_db(self, tmp_path, capsys):
        from fillet import cli as cli_mod

        index_path = tmp_path / "nt_accession_index.tsv.gz"
        index_path.write_text("")
        blast_dir = tmp_path / "blastdb"
        blast_dir.mkdir()
        ns = self._namespace(tmp_path, blast_db_dir=str(blast_dir), mini_db_index_path=str(index_path))
        rc = cli_mod.cmd_deconvolve(ns)
        assert rc == 0
        captured = capsys.readouterr()
        assert "no effect without --db" not in captured.err

    def test_no_warning_when_db_passed_without_index(self, tmp_path, capsys):
        """--db alone (no --index) is the normal mini-DB path: mini-DB
        enrichment turns on and no --index warning should be printed."""
        from fillet import cli as cli_mod

        blast_dir = tmp_path / "blastdb"
        blast_dir.mkdir()
        ns = self._namespace(tmp_path, blast_db_dir=str(blast_dir), mini_db_index_path=None)
        rc = cli_mod.cmd_deconvolve(ns)
        assert rc == 0
        captured = capsys.readouterr()
        assert "no effect without --db" not in captured.err
        assert "Mini-DB enrichment: ON" in captured.out


class TestUdgTreatmentCliWiring:
    """UDG-treatment feature (feature_udg_treatment_plan_2026-09-17.md), final
    plumbing layer: cmd_classify reads args.__udg_treatment_override__
    (injected by run_metagenome_pipeline/run_sample_align_classify from a
    batch-metadata sample's udg_treatment field -- see metagenome.py) and
    threads it into both RelicLCAClassifier.classify_groups_with_em() (single
    string -- called once per sample/library) and summarize_assignments()
    (per-sample dict, same convention as sample_roles/fossil_taxa_by_sample).
    Wraps (not replaces) the real implementations so this exercises the actual
    end-to-end call, not a mocked stand-in -- and rc==0 confirms neither
    function rejects the new kwarg."""

    def _args(self, tmp_path, extra=()):
        from fillet.cli import build_parser

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n9606\t|\t1\t|\tspecies\t|\n")
        names = tmp_path / "names.dmp"
        names.write_text(
            "1\t|\troot\t|\t\t|\tscientific name\t|\n"
            "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n"
        )
        acc2taxid = tmp_path / "acc2taxid.tsv"
        acc2taxid.write_text("ACC1\t9606\n")
        blast_hits = tmp_path / "hits.tsv"
        blast_hits.write_text("read1\tACC1\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n")
        outdir = tmp_path / "out"
        parser = build_parser()
        return parser.parse_args([
            "classify", "--input", str(blast_hits), "--outdir", str(outdir),
            "--nodes", str(nodes), "--names", str(names),
            "--acc2taxid", str(acc2taxid),
            "--no-viewer", "--no-deconvolve", "--no-supplementary-report",
            "--no-damage-plots", "--em-iterations", "0",
            *extra,
        ])

    def _run_with_capture(self, args):
        from unittest.mock import patch
        import fillet.cli as cli_mod
        from fillet.relic_lca import RelicLCAClassifier
        from fillet.relic_lca_bayes import BayesianRelicLCAClassifier

        captured = {}
        orig_classify = RelicLCAClassifier.classify_groups_with_em
        orig_bayes_classify = BayesianRelicLCAClassifier.classify_groups_with_em
        orig_summarize = cli_mod.summarize_assignments

        def spy_classify(self, *a, **kw):
            captured["udg_treatment"] = kw.get("udg_treatment")
            return orig_classify(self, *a, **kw)

        def spy_bayes_classify(self, *a, **kw):
            captured["udg_treatment"] = kw.get("udg_treatment")
            return orig_bayes_classify(self, *a, **kw)

        def spy_summarize(*a, **kw):
            captured["sample_udg_treatment"] = kw.get("sample_udg_treatment")
            return orig_summarize(*a, **kw)

        with patch.object(RelicLCAClassifier, "classify_groups_with_em", spy_classify), \
             patch.object(BayesianRelicLCAClassifier, "classify_groups_with_em", spy_bayes_classify), \
             patch.object(cli_mod, "summarize_assignments", spy_summarize):
            rc = cli_mod.cmd_classify(args)
        return rc, captured

    def test_override_full_reaches_classify_and_summarize(self, tmp_path):
        """A sample carrying udg_treatment="full" (as injected by the batch
        pipeline) must reach classify_groups_with_em() as a plain string and
        summarize_assignments() as a {sample_id: "full"} dict."""
        args = self._args(tmp_path)
        args.__udg_treatment_override__ = "full"
        rc, captured = self._run_with_capture(args)

        assert rc == 0
        assert captured["udg_treatment"] == "full"
        assert captured["sample_udg_treatment"]
        assert set(captured["sample_udg_treatment"].values()) == {"full"}

    def test_no_override_attribute_defaults_to_none_everywhere(self, tmp_path):
        """Critical backward-compat case: a bare parsed args Namespace (as
        every pre-existing caller of cmd_classify produces -- nothing sets
        __udg_treatment_override__ unless run through the batch pipeline)
        must resolve to "none" at both call sites, identical to behavior
        before this feature existed."""
        args = self._args(tmp_path)  # no __udg_treatment_override__ set at all
        rc, captured = self._run_with_capture(args)

        assert rc == 0
        assert captured["udg_treatment"] == "none"
        assert captured["sample_udg_treatment"]
        assert set(captured["sample_udg_treatment"].values()) == {"none"}

    def test_bayesian_branch_accepts_udg_treatment_override(self, tmp_path):
        """Regression test: cmd_classify calls clf.classify_groups_with_em()
        polymorphically -- when --damage-weight/--dirichlet-alpha select
        BayesianRelicLCAClassifier (relic_lca_bayes.py), its own
        classify_groups_with_em() override must also accept udg_treatment
        (added alongside this plumbing) or every such call would TypeError
        the moment cmd_classify started passing the new kwarg unconditionally."""
        args = self._args(tmp_path, extra=["--damage-weight", "0.3"])
        args.__udg_treatment_override__ = "full"
        rc, captured = self._run_with_capture(args)

        assert rc == 0
        assert captured["udg_treatment"] == "full"


class TestSampleDepthsOverrideCliWiring:
    """reads_per_million's denominator plumbing: cmd_classify reads
    args.__sample_depths_override__ (injected by run_metagenome_pipeline's
    classify_args construction, metagenome.py, from the real post-dedup input
    read count it already computed for this sample) and threads it into
    summarize_assignments()'s sample_depths kwarg in preference to
    --depth-file. Without this, sample_depths silently stayed {} for every
    batch/metagenome run (--depth-file is never set by the pipeline itself),
    so reads_per_million fell back to counting assignment ROWS -- which
    undercounts the true input population whenever any read never produced a
    single alignment block (see simulation.py's matching n_never_aligned fix
    for the same root cause on the recall/TAS side)."""

    def _args(self, tmp_path, extra=()):
        from fillet.cli import build_parser

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n9606\t|\t1\t|\tspecies\t|\n")
        names = tmp_path / "names.dmp"
        names.write_text(
            "1\t|\troot\t|\t\t|\tscientific name\t|\n"
            "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n"
        )
        acc2taxid = tmp_path / "acc2taxid.tsv"
        acc2taxid.write_text("ACC1\t9606\n")
        blast_hits = tmp_path / "hits.tsv"
        blast_hits.write_text("read1\tACC1\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n")
        outdir = tmp_path / "out"
        parser = build_parser()
        return parser.parse_args([
            "classify", "--input", str(blast_hits), "--outdir", str(outdir),
            "--nodes", str(nodes), "--names", str(names),
            "--acc2taxid", str(acc2taxid),
            "--no-viewer", "--no-deconvolve", "--no-supplementary-report",
            "--no-damage-plots", "--em-iterations", "0",
            *extra,
        ])

    def _run_with_capture(self, args):
        from unittest.mock import patch
        import fillet.cli as cli_mod

        captured = {}
        orig_summarize = cli_mod.summarize_assignments

        def spy_summarize(*a, **kw):
            captured["sample_depths"] = kw.get("sample_depths")
            return orig_summarize(*a, **kw)

        with patch.object(cli_mod, "summarize_assignments", spy_summarize):
            rc = cli_mod.cmd_classify(args)
        return rc, captured

    def test_override_reaches_summarize_assignments(self, tmp_path):
        args = self._args(tmp_path)
        args.__sample_depths_override__ = {"sample1": 2_000_000}
        rc, captured = self._run_with_capture(args)

        assert rc == 0
        assert captured["sample_depths"] == {"sample1": 2_000_000}

    def test_no_override_falls_back_to_depth_file(self, tmp_path):
        """Critical backward-compat case: a bare parsed args Namespace (every
        pre-existing caller, and any direct 'fillet classify' CLI invocation)
        must behave exactly as before -- either the user's --depth-file, or
        {} if that's also unset."""
        args = self._args(tmp_path)  # no __sample_depths_override__ set at all
        rc, captured = self._run_with_capture(args)

        assert rc == 0
        assert captured["sample_depths"] == {}

    def test_no_override_still_honors_explicit_depth_file(self, tmp_path):
        depth_file = tmp_path / "depths.tsv"
        depth_file.write_text("sample_id\ttotal_reads\nsample1\t500000\n")
        args = self._args(tmp_path, extra=["--depth-file", str(depth_file)])
        rc, captured = self._run_with_capture(args)

        assert rc == 0
        assert captured["sample_depths"] == {"sample1": 500000}

    def test_override_takes_priority_over_depth_file_when_both_set(self, tmp_path):
        """The override represents a value the pipeline itself already
        computed for this exact run -- it must win over a (presumably stale
        or unrelated) --depth-file rather than being silently shadowed."""
        depth_file = tmp_path / "depths.tsv"
        depth_file.write_text("sample_id\ttotal_reads\nsample1\t500000\n")
        args = self._args(tmp_path, extra=["--depth-file", str(depth_file)])
        args.__sample_depths_override__ = {"sample1": 2_000_000}
        rc, captured = self._run_with_capture(args)

        assert rc == 0
        assert captured["sample_depths"] == {"sample1": 2_000_000}


class TestScoreSimulationCliCombinesQueryFastaWithDedupDroppedFile:
    """CLI-level regression guard for the shape of bug that slipped through
    unit-level testing entirely: score_simulation_from_read_rows(query_fasta_path=...,
    extra_scores=...) was tested in isolation, but the real defect lived in
    cmd_score_simulation's OWN sequencing (a post-hoc summarize_by_true_taxon()
    rebuild after scoring, discarding everything query_fasta_path populated) --
    invisible to any test that doesn't go through the actual CLI entry point
    with BOTH --query-fasta and --dedup-dropped-file together, which is the
    exact combination every real `fillet batch`/`fillet metagenome` run with
    --track-dropped-reads produces."""

    def _build_fixture(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\n"
            "9605\t|\t1\t|\tgenus\t|\n"
            "9606\t|\t9605\t|\tspecies\t|\n"
            "9598\t|\t9605\t|\tspecies\t|\n"
        )
        names = tmp_path / "names.dmp"
        names.write_text(
            "1\t|\troot\t|\t\t|\tscientific name\t|\n"
            "9605\t|\tHomo\t|\t\t|\tscientific name\t|\n"
            "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n"
            "9598\t|\tPan troglodytes\t|\t\t|\tscientific name\t|\n"
        )
        idx = tmp_path / "idx.tsv.gz"
        import gzip
        with gzip.open(idx, "wt") as fh:
            fh.write("NC_1.1\t9606\t10\ta\nNC_2.1\t9598\t10\tb\n")

        ra = tmp_path / "x.read_assignments.tsv"
        ra.write_text(
            "read_id\tsample_id\tassigned_taxid\n"
            "NC_1.1:+:1:2:a/1\tx\t9606\n"
            "NC_1.1:+:3:4:b/1\tx\t9606\n"
        )
        # Post-dedup query FASTA (what run_metagenome_pipeline actually passes):
        # 5 reads of taxon 9606 (2 aligned above, 3 never aligned) + 3 reads of
        # taxon 9598 (0 aligned -- the "ground-truth taxon with zero rows" case).
        qf = tmp_path / "x.dedup.fasta"
        qf.write_text("".join(
            f">{rid}\nACGT\n" for rid in [
                "NC_1.1:+:1:2:a/1", "NC_1.1:+:3:4:b/1", "NC_1.1:+:5:6:c/1",
                "NC_1.1:+:7:8:d/1", "NC_1.1:+:9:10:e/1",
                "NC_2.1:+:1:2:x/1", "NC_2.1:+:3:4:y/1", "NC_2.1:+:5:6:z/1",
            ]
        ))
        # One PCR-duplicate of taxon 9606, dropped BEFORE alignment -- NOT in
        # the post-dedup FASTA above, and disjoint from n_input_reads.
        dd = tmp_path / "x.dedup_dropped.txt"
        dd.write_text("NC_1.1:+:11:12:f/1\n")
        return dict(nodes=nodes, names=names, idx=idx, ra=ra, qf=qf, dd=dd)

    def _args(self, f, tmp_path, label, with_dedup_file):
        parser = build_parser()
        argv = [
            "score-simulation", str(f["ra"]),
            "--nt-index", str(f["idx"]),
            "--nodes", str(f["nodes"]), "--names", str(f["names"]),
            "--query-fasta", str(f["qf"]),
            "--output", str(tmp_path / label),
        ]
        if with_dedup_file:
            argv += ["--dedup-dropped-file", str(f["dd"])]
        return parser.parse_args(argv)

    def _rows(self, tmp_path, label):
        import csv
        with open(tmp_path / f"{label}.simulation_summary.tsv") as fh:
            return {r["taxid"]: r for r in csv.DictReader(fh, delimiter="\t")}

    def test_tn_fold_in_does_not_discard_query_fasta_fields(self, tmp_path):
        from fillet.cli import cmd_score_simulation

        f = self._build_fixture(tmp_path)

        rc_a = cmd_score_simulation(self._args(f, tmp_path, "no_dedup_file", with_dedup_file=False))
        rc_b = cmd_score_simulation(self._args(f, tmp_path, "with_dedup_file", with_dedup_file=True))
        assert rc_a == 0
        assert rc_b == 0

        a = self._rows(tmp_path, "no_dedup_file")
        b = self._rows(tmp_path, "with_dedup_file")

        # Both runs must still see the SAME true input population (5 reads of
        # 9606, 3 of 9598) and the SAME never-aligned counts -- adding a TN
        # fold-in must not change n_input_reads/n_never_aligned/recall_of_input
        # for either taxon (round-1's bug wiped these to 0/0.0 for every taxon
        # the moment a dedup-dropped file was supplied).
        for taxid in ("9606", "9598"):
            assert taxid in b, f"taxon {taxid} vanished from output once --dedup-dropped-file was added"
            assert b[taxid]["n_input_reads"] == a[taxid]["n_input_reads"] != "0"
            assert b[taxid]["n_never_aligned"] == a[taxid]["n_never_aligned"]
            assert abs(float(b[taxid]["recall_of_input"]) - float(a[taxid]["recall_of_input"])) < 1e-9

        # The zero-row ground-truth taxon (9598, 3 input reads, 0 aligned) must
        # still be present and correctly all-zero-scored, not deleted by the
        # TN-fold-in's rebuild.
        assert b["9598"]["n_simulated"] == "0"
        assert b["9598"]["n_input_reads"] == "3"
        assert b["9598"]["n_never_aligned"] == "3"

        # taxon 9606: 5 post-dedup input reads, 2 aligned+scored, 1 TN (outside
        # the post-dedup population entirely) -- n_never_aligned must be 5-2=3
        # (the disjoint-population fix), NOT 5-2-1=2 (the old, wrong formula
        # that treated n_TN as part of n_input_reads) and NOT stuck at 0 (the
        # TN-wipe bug).
        assert b["9606"]["n_TN"] == "1"
        assert b["9606"]["n_never_aligned"] == "3"
        assert b["9606"]["recall_of_input"] == a["9606"]["recall_of_input"] == "0.4"
