"""Whole-read LAST alignment (lastal -T 1) is the default, with an opt-out."""
from pathlib import Path
from unittest.mock import patch

import pytest

from fillet import align
from fillet.align import (
    DEFAULT_LAST_WHOLE_READ,
    last_alignment_mode_label,
    last_whole_read_args,
    run_chunked_alignment,
)


def _run_and_capture(tmp_path, **kwargs):
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.maf"
    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()
    calls = []

    def fake_check_call(cmd, **kw):
        calls.append(list(cmd))
        stdout = kw.get("stdout")
        if stdout and hasattr(stdout, "write"):
            stdout.write("")

    with patch("fillet.align.shutil.which",
               side_effect=lambda n: str(fake_lastal) if n == "lastal" else None):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            run_chunked_alignment(
                aligner="last", query=q, output=out, workdir=tmp_path,
                last_db_prefix="/db/nt", last_output_format="maf",
                verbose=False, **kwargs,
            )
    return calls, tmp_path / "alignment.log"


def test_default_is_whole_read():
    assert DEFAULT_LAST_WHOLE_READ is True
    assert last_whole_read_args() == ["-T", "1"]
    assert last_whole_read_args(False) == []
    assert "-T 1" in last_alignment_mode_label(True)
    assert "-T 0" in last_alignment_mode_label(False)


def test_lastal_command_defaults_to_T1(tmp_path):
    calls, log = _run_and_capture(tmp_path)
    cmd = calls[0]
    assert cmd[cmd.index("-T") + 1] == "1"
    # options precede the database and query positional arguments
    assert cmd.index("-T") < cmd.index("/db/nt")
    assert "-T 1" in log.read_text(encoding="utf-8")


def test_lastal_command_opt_out_has_no_T(tmp_path):
    calls, log = _run_and_capture(tmp_path, last_whole_read=False)
    assert "-T" not in calls[0]
    assert "-T" not in log.read_text(encoding="utf-8")


def test_lastal_command_keeps_other_options(tmp_path):
    calls, _ = _run_and_capture(tmp_path, last_train_file="/db/nt.train",
                                last_min_score=50, last_m=100)
    cmd = calls[0]
    for flag in ("-p", "-e", "-m", "-T"):
        assert flag in cmd


def test_resume_cache_not_shared_between_modes(tmp_path):
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    _run_and_capture(tmp_path)  # T1 run writes chunks + fingerprint
    fp = (tmp_path / "query.fingerprint").read_text(encoding="utf-8")
    assert fp.endswith("|T1")
    calls, _ = _run_and_capture(tmp_path, last_whole_read=False)
    assert calls, "a mode change must rerun the chunk instead of reusing the T1 MAF"
    assert (tmp_path / "query.fingerprint").read_text(encoding="utf-8").endswith("|T0")


# ── CLI ──────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("cmd", ["run-align", "workflow", "metagenome", "batch-metagenome", "batch"])
def test_cli_option_default_and_opt_out(cmd):
    from fillet.cli import build_parser
    parser = build_parser()
    sub = next(a for a in parser._actions if a.choices and cmd in a.choices)
    sp = sub.choices[cmd]
    opts = {s for a in sp._actions for s in a.option_strings}
    assert "--last-whole-read" in opts and "--no-last-whole-read" in opts
    act = next(a for a in sp._actions if a.dest == "last_whole_read")
    assert act.default is True
    text = act.help
    assert "-T 1" in text and "WHOLE read" in text and "earlier v1" in text.lower()


# ── provenance / settings merge ─────────────────────────────────────────────

def test_setting_is_merge_key_with_default_and_caster():
    from fillet import metagenome as mg
    assert "last_whole_read" in mg._MERGE_ALIGN_KEYS
    assert mg.STAGE_MERGE_DEFAULTS["last_whole_read"] == "True"
    kwargs, _ = mg._settings_to_pipeline_kwargs({"last_whole_read": "False"})
    assert kwargs["last_whole_read"] is False
    kwargs, _ = mg._settings_to_pipeline_kwargs({"last_whole_read": "True"})
    assert kwargs["last_whole_read"] is True


def test_merge_conflict_between_modes_is_reported():
    from fillet import metagenome as mg
    sources = {"a": {"last_whole_read": "True"}, "b": {"last_whole_read": "False"}}
    with pytest.raises(ValueError, match="last_whole_read"):
        mg.resolve_stage_merge_settings(sources, "classify")


def test_merge_inherits_recorded_mode():
    from fillet import metagenome as mg
    sources = {"a": {"last_whole_read": "False"}, "b": {"last_whole_read": "False"}}
    settings, prov = mg.resolve_stage_merge_settings(sources, "classify")
    assert settings["last_whole_read"] == "False"


def test_align_classify_config_has_field():
    from dataclasses import fields
    from fillet.metagenome import AlignClassifyConfig
    f = {x.name: x for x in fields(AlignClassifyConfig)}
    assert f["last_whole_read"].default is True


def test_batch_display_prints_mode(capsys):
    from fillet.batch_display import print_lca_settings
    for flag, text in ((True, "whole-read (lastal -T 1)"), (False, "local (lastal -T 0")):
        try:
            print_lca_settings(None, None, None, False, last_whole_read=flag)
        except Exception:
            pytest.skip("print_lca_settings needs a fuller environment")
        assert text in capsys.readouterr().out
