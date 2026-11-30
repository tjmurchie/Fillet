"""W79: warning (only) when a blank / negative-control library resolves as ancient. Changes no result."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from fillet import antiquity_record as aq
from test_w77_antiquity_record import _clf, _damaged, _digest, _classify_args

_ANC = {"mode": "ancient", "method": "probe", "probe_mean": 0.0911, "probe_computable_reads": 49987,
        "probe_scanned_reads": 50000, "threshold": 0.05}
_MOD = {"mode": "modern", "method": "probe:below-threshold", "probe_mean": 0.01, "probe_computable_reads": 100,
        "probe_scanned_reads": 100, "threshold": 0.05}


def test_control_plus_ancient_warns():
    w = aq.control_warning("BLK1", dict(_ANC, is_control=True))
    assert w == ("Control library BLK1 resolved as ANCIENT (probe mean 0.0911 over 49,987 reads): "
                 "possible carry-over / cross-contamination from ancient libraries")
    assert "WARNING: " + w in aq.describe("BLK1", dict(_ANC, is_control=True))


def test_control_plus_ancient_forced_warns_without_probe_numbers():
    w = aq.control_warning("BLK1", {"mode": "ancient", "method": "forced:ancient", "is_control": True})
    assert w and "forced:ancient" in w


def test_control_plus_modern_is_silent():
    assert aq.control_warning("BLK1", dict(_MOD, is_control=True)) is None
    assert "WARNING" not in aq.describe("BLK1", dict(_MOD, is_control=True))


def test_non_control_ancient_is_silent():
    assert aq.control_warning("S1", dict(_ANC, is_control=False)) is None
    assert "WARNING" not in aq.describe("S1", dict(_ANC, is_control=False))


def test_no_control_info_is_silent():
    assert aq.control_warning("S1", dict(_ANC)) is None
    assert aq.describe("S1", dict(_ANC)) == \
        "S1: damage mode = ancient (probe mean 0.0911 over 49,987 computable reads > 0.05)"


def test_is_control_round_trips_through_param_rows_and_json():
    rows = aq.to_param_rows({"B": dict(_ANC, is_control=True), "S": dict(_ANC, is_control=False), "U": dict(_ANC)})
    assert rows["antiquity.B.is_control"] == "True" and rows["antiquity.S.is_control"] == "False"
    assert rows["antiquity.U.is_control"] == ""
    back = aq.from_param_rows(rows)
    assert back["B"]["is_control"] is True and back["S"]["is_control"] is False and back["U"]["is_control"] is None
    assert aq.loads(aq.dumps({"B": dict(_ANC, is_control=True)}))["B"]["is_control"] is True


def test_classification_is_byte_identical_for_a_control_resolved_ancient():
    """The flag lives only in the record; the classifier never sees it."""
    a = _clf()
    d1 = _digest(a.classify_groups_with_em(iter(_damaged("d", 12)), sample_id="BLK1", em_iterations=1))
    rec = a.antiquity_decisions()["BLK1"]
    assert rec["mode"] == "ancient"
    rec["is_control"] = True
    assert aq.control_warning("BLK1", rec)
    b = _clf()
    d2 = _digest(b.classify_groups_with_em(iter(_damaged("d", 12)), sample_id="BLK1", em_iterations=1))
    assert d1 == d2


def _write_sheet(tmp_path, role):
    p = tmp_path / "sheet.tsv"
    p.write_text(f"sample_id\trole\nhits\t{role}\n")
    return str(p)


def test_run_info_field_and_readme(tmp_path):
    from fillet import runinfo
    blk = runinfo.antiquity_block({"BLK1": dict(_ANC, is_control=True), "S1": dict(_ANC, is_control=False)})
    assert blk["control_resolved_ancient"] is True
    assert blk["samples"]["BLK1"]["control_resolved_ancient"] is True
    assert "control_resolved_ancient" not in blk["samples"]["S1"]
    assert len(blk["control_warnings"]) == 1 and "BLK1" in blk["control_warnings"][0]
    json.dumps(blk)
    txt = runinfo.render_readme({"antiquity": blk}, []) if hasattr(runinfo, "render_readme") else ""
    assert "Control library BLK1 resolved as ANCIENT" in txt


def test_run_info_block_has_no_field_without_a_control_warning():
    from fillet import runinfo
    for recs in ({"S1": dict(_ANC, is_control=False)}, {"S1": dict(_ANC)},
                 {"B": dict(_MOD, is_control=True)}):
        blk = runinfo.antiquity_block(recs)
        assert "control_resolved_ancient" not in blk and "control_warnings" not in blk


def test_gui_parameters_rows_show_the_warning():
    pytest.importorskip("qtpy")
    from fillet.gui.main_window import PipelineParamsPanel
    rows = PipelineParamsPanel._antiquity_rows(aq.to_param_rows({"BLK1": dict(_ANC, is_control=True)}))
    assert rows[0][0] == "_SECTION_"
    assert "WARNING: Control library BLK1 resolved as ANCIENT" in rows[1][1]
    rows = PipelineParamsPanel._antiquity_rows(aq.to_param_rows({"S1": dict(_ANC, is_control=False)}))
    assert "WARNING" not in rows[1][1]


def test_cmd_classify_control_resolved_ancient_warns_and_results_identical(tmp_path, capsys):
    import fillet.cli as cli_mod
    from fillet.viewer_sqlite import ViewerDB
    outs = {}
    for role in ("blank", "sample"):
        out = tmp_path / role
        args = _classify_args(tmp_path, out, damage_mode="ancient", sample_sheet=_write_sheet(tmp_path, role),
                              sqlite_viewer=True)
        assert cli_mod.cmd_classify(args) == 0
        outs[role] = (capsys.readouterr().err, out)
    err_b, out_b = outs["blank"]
    err_s, out_s = outs["sample"]
    assert "WARNING: Control library hits resolved as ANCIENT" in err_b
    assert "Control library" not in err_s
    rec = ViewerDB(out_b / "fillet.fillet").antiquity_decisions()["hits"]
    assert rec["is_control"] is True
    assert ViewerDB(out_s / "fillet.fillet").antiquity_decisions()["hits"]["is_control"] is False
    # per-read assignments are byte-identical whether or not the library is a control
    a = sorted(out_b.rglob("*FINAL_read_classifications.tsv"))
    b = sorted(out_s.rglob("*FINAL_read_classifications.tsv"))
    assert a and b and a[0].read_bytes() == b[0].read_bytes()
