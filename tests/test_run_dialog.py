"""Tests for fillet.gui.run_dialog.RunAnalysisDialog -- confirms the built
'fillet metagenome' command is actually a VALID command for that subcommand,
not just internally consistent with itself.

2026-07 audit finding: _build_cmd() built commands using --sample-id NEVER
included (a required argument for `fillet metagenome`), --aligner (not a
flag `metagenome` has at all -- it always aligns with LAST; --aligner only
exists on the unrelated run-align/workflow subcommands), and --last-db/
--blast-db (the real flags are --last-db-prefix/--blast-db-dir). Also,
--query was given ALL input files even though metagenome's --query takes
exactly one path (no nargs="+"), so any multi-file input silently produced
an "unrecognized arguments" argparse failure. Confirmed every one of these
via a direct `build_parser().parse_args(...)` repro before fixing -- the
"Classify samples" dialog's Start/Show-command actions could never have
produced a runnable command.
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.run_dialog import RunAnalysisDialog, _infer_sample_id  # noqa: E402
from fillet.cli import build_parser  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _configured_dialog(input_text="/tmp/sample1.fastq.gz"):
    dlg = RunAnalysisDialog()
    dlg._input_list.setPlainText(input_text)
    dlg._outdir.setText("/tmp/out")
    dlg._nodes.setText("/tmp/nodes.dmp")
    dlg._last_db.setText("/tmp/lastdb_prefix")
    return dlg


class TestBuildCmdIsValidMetagenomeInvocation:
    def test_single_input_produces_parseable_command(self):
        dlg = _configured_dialog()
        cmd = dlg._build_cmd()
        assert cmd, "expected a non-empty command"
        parser = build_parser()
        args = parser.parse_args(cmd[1:])  # cmd[0] is the fillet binary path
        assert args.cmd == "metagenome"
        assert args.query == "/tmp/sample1.fastq.gz"
        assert args.sample_id == "sample1"
        assert args.last_db_prefix == "/tmp/lastdb_prefix"

    def test_explicit_sample_id_field_is_used_over_inferred(self):
        dlg = _configured_dialog()
        dlg._sample_id.setText("MyLibrary")
        cmd = dlg._build_cmd()
        args = build_parser().parse_args(cmd[1:])
        assert args.sample_id == "MyLibrary"

    def test_command_never_contains_dead_aligner_flag(self):
        dlg = _configured_dialog()
        cmd = dlg._build_cmd()
        assert "--aligner" not in cmd
        assert "--last-db" not in cmd  # must be --last-db-prefix, not --last-db
        assert "--last-db-prefix" in cmd

    def test_blast_db_dir_flag_used_when_set(self):
        dlg = _configured_dialog()
        dlg._blast_db.setText("/tmp/nt_blast_dir")
        cmd = dlg._build_cmd()
        assert "--blast-db-dir" in cmd
        assert "--blast-db" not in [c for c in cmd if c == "--blast-db"]
        args = build_parser().parse_args(cmd[1:])
        assert args.blast_db_dir == "/tmp/nt_blast_dir"


class TestMinBitscoreAndMinNodePosteriorAreEmitted:
    """2026-07-21 audit finding, fixed: the 'Min bitscore' and 'Min node
    posterior' spin boxes on the RELIC-LCA Settings tab were built and
    pre-filled with real default values, but _build_cmd() never read
    .value() from either -- a user editing those two fields had their edit
    silently discarded, with no error and no indication the flag was never
    emitted. Confirmed via the same build_parser().parse_args() validation
    style as the rest of this file."""

    def test_min_bitscore_default_value_is_emitted(self):
        dlg = _configured_dialog()
        cmd = dlg._build_cmd()
        assert "--min-bitscore" in cmd
        args = build_parser().parse_args(cmd[1:])
        assert args.min_bitscore == pytest.approx(40.0)

    def test_min_bitscore_edited_value_is_emitted(self):
        dlg = _configured_dialog()
        dlg._min_bitscore.setValue(55.0)
        cmd = dlg._build_cmd()
        args = build_parser().parse_args(cmd[1:])
        assert args.min_bitscore == pytest.approx(55.0)

    def test_min_node_posterior_default_value_is_emitted(self):
        dlg = _configured_dialog()
        cmd = dlg._build_cmd()
        assert "--min-node-posterior" in cmd
        args = build_parser().parse_args(cmd[1:])
        assert args.min_node_posterior == pytest.approx(0.65)

    def test_min_node_posterior_edited_value_is_emitted(self):
        dlg = _configured_dialog()
        dlg._min_posterior.setValue(0.80)
        cmd = dlg._build_cmd()
        args = build_parser().parse_args(cmd[1:])
        assert args.min_node_posterior == pytest.approx(0.80)


class TestMultiFileInputValidation:
    def test_multiple_inputs_produce_empty_command_not_a_broken_one(self):
        dlg = _configured_dialog(input_text="/tmp/a.fastq\n/tmp/b.fastq")
        assert dlg._build_cmd() == []

    def test_multiple_inputs_error_message_is_specific(self):
        dlg = _configured_dialog(input_text="/tmp/a.fastq\n/tmp/b.fastq")
        err = dlg._input_error(dlg._input_paths())
        assert err is not None
        assert "one sample at a time" in err

    def test_no_input_error_message_differs_from_multi_input(self):
        dlg = _configured_dialog(input_text="")
        err = dlg._input_error(dlg._input_paths())
        assert err == "Add at least one input file."


class TestInferSampleId:
    @pytest.mark.parametrize("path,expected", [
        ("/data/sample1.fastq.gz", "sample1"),
        ("/data/LBL-1c.fasta", "LBL-1c"),
        ("/data/reads.fq.gz", "reads"),
        ("/data/library.bam", "library"),
    ])
    def test_strips_known_double_extensions(self, path, expected):
        assert _infer_sample_id(path) == expected
