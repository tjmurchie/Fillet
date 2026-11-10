"""Stage-merge settings drift / unrecorded-value handling, and the plausibility
age-gate messaging and confirmed-taxa accounting."""
from __future__ import annotations

import hashlib
import logging
import sqlite3
from pathlib import Path

import pytest

from test_stage_merge_inheritance import BASE, _nodes, _pipeline_mock, _sources
from fillet.metagenome import resolve_stage_merge_settings


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _params(fillet: str, stage: str) -> dict:
    con = sqlite3.connect(fillet)
    try:
        return dict(con.execute(
            "SELECT param_key, param_value FROM pipeline_params WHERE stage = ?", (stage,)
        ).fetchall())
    finally:
        con.close()


# ---------------------------------------------------------------- config drift

def test_edited_config_is_refused_naming_both_hashes(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_screening_stage

    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", _pipeline_mock())
    cfg = tmp_path / "run.toml"
    cfg.write_text("[summary]\n", encoding="utf-8")
    old = _sha(cfg)
    p = {**BASE, "config_path": str(cfg), "config_sha256": old}
    srcs = _sources(tmp_path, p, p, "screening")
    cfg.write_text("[summary]\nedited = 1\n", encoding="utf-8")
    new = _sha(cfg)
    with pytest.raises(ValueError) as ei:
        merge_samples_at_screening_stage(
            srcs, "m", tmp_path / "o", nodes_path=_nodes(tmp_path), verbose=False)
    msg = str(ei.value)
    assert str(cfg) in msg and old in msg and new in msg


def test_edited_config_accepted_under_mixed_records_the_new_hash(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_screening_stage

    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", _pipeline_mock())
    cfg = tmp_path / "run.toml"
    cfg.write_text("[summary]\n", encoding="utf-8")
    old = _sha(cfg)
    p = {**BASE, "config_path": str(cfg), "config_sha256": old}
    srcs = _sources(tmp_path, p, p, "screening")
    cfg.write_text("[summary]\nedited = 1\n", encoding="utf-8")
    new = _sha(cfg)
    res = merge_samples_at_screening_stage(
        srcs, "m", tmp_path / "o", nodes_path=_nodes(tmp_path), verbose=False,
        allow_mixed_settings=True)
    inherited = _params(res["fillet_path"], "merge_inherited")
    assert inherited["config_sha256"] == new
    prov = _params(res["fillet_path"], "merge_provenance")
    assert old in prov["config_sha256"] and new in prov["config_sha256"]


def test_unchanged_config_records_its_hash(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_screening_stage

    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", _pipeline_mock())
    cfg = tmp_path / "run.toml"
    cfg.write_text("[summary]\n", encoding="utf-8")
    p = {**BASE, "config_path": str(cfg), "config_sha256": _sha(cfg)}
    srcs = _sources(tmp_path, p, p, "screening")
    res = merge_samples_at_screening_stage(
        srcs, "m", tmp_path / "o", nodes_path=_nodes(tmp_path), verbose=False)
    assert _params(res["fillet_path"], "merge_inherited")["config_sha256"] == _sha(cfg)


# ---------------------------------------------------- unrecorded = unknown

def test_unrecorded_value_does_not_conflict_and_uses_the_recorded_one():
    srcs = {
        "legacy": {},
        "new": {"last_m": "777"},
        "new2": {"last_m": "777.0"},
    }
    settings, prov = resolve_stage_merge_settings(srcs, "alignment")
    assert settings["last_m"] == "777"
    assert "legacy" in prov["last_m"]


def test_different_recorded_values_still_conflict_with_an_unrecorded_source():
    srcs = {"legacy": {}, "a": {"last_m": "777"}, "b": {"last_m": "500"}}
    with pytest.raises(ValueError, match="last_m"):
        resolve_stage_merge_settings(srcs, "alignment")


def test_all_unrecorded_sources_still_get_cli_defaults():
    settings, prov = resolve_stage_merge_settings({"a": {}, "b": {}}, "alignment")
    assert settings["last_m"] == "1000"
    assert "CLI default" in prov["last_m"]


def test_settings_from_without_allow_mixed_is_an_error():
    with pytest.raises(ValueError, match="allow-mixed-settings"):
        resolve_stage_merge_settings({"a": {}, "b": {}}, "alignment", settings_from="a")
    settings, _ = resolve_stage_merge_settings(
        {"a": {"last_m": "5"}, "b": {"last_m": "6"}}, "alignment",
        allow_mixed=True, settings_from="a")
    assert settings["last_m"] == "5"


# ------------------------------------------------------- last_train_file

def test_missing_inherited_train_file_fails_clearly(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_screening_stage

    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", _pipeline_mock())
    p = {**BASE, "last_train_file": str(tmp_path / "gone.train")}
    srcs = _sources(tmp_path, p, p, "screening")
    with pytest.raises(ValueError, match="training file"):
        merge_samples_at_screening_stage(
            srcs, "m", tmp_path / "o", nodes_path=_nodes(tmp_path), verbose=False)


# ------------------------------------------------------------ CLI error text

def test_cli_error_describes_discovery_order():
    src = (Path(__file__).resolve().parent.parent / "src" / "fillet" / "cli.py").read_text()
    assert "no pipeline_runtime.json found" not in src
    assert "Looked for" in src


# ------------------------------------------------------------------- GUI

def test_gui_mixed_confirmation_asks_for_disagreeing_database_dirs(monkeypatch, tmp_path):
    pytest.importorskip("qtpy")
    from qtpy.QtWidgets import QApplication
    from fillet.gui.merge_dialog import MergeWizardDialog, _SampleInfo

    app = QApplication.instance() or QApplication([])
    assert app is not None
    nodes = tmp_path / "nodes.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n", encoding="utf-8")
    asked = []

    class _Sig:
        def connect(self, *a, **k):
            pass

    captured: dict = {}

    class _W:
        def __init__(self, **kw):
            captured.update(kw)
            self.progress = self.done = self.error = _Sig()

        def start(self):
            pass

    monkeypatch.setattr("fillet.gui.merge_dialog._ScreeningMergeWorker", _W)
    monkeypatch.setattr("fillet.gui.merge_dialog._discover_nodes_path", lambda infos: str(nodes))

    def _pick(*a, **k):
        asked.append(a[1] if len(a) > 1 else "")
        return str(tmp_path / "chosen")

    monkeypatch.setattr("fillet.gui.merge_dialog.QFileDialog.getExistingDirectory", _pick)
    infos = [
        _SampleInfo(db_path=str(tmp_path / f"{s}.fillet"), sample_id=s,
                    kraken_db=f"/k/{s}", blast_db_dir=f"/b/{s}")
        for s in ("a", "b")
    ]
    dlg = MergeWizardDialog(db=None)
    dlg._run_screening(infos, "m", str(tmp_path / "o.fillet"), allow_mixed=True)
    assert len(asked) == 2
    assert captured["kraken_db"] == str(tmp_path / "chosen")
    assert captured["blast_db_dir"] == str(tmp_path / "chosen")


# ------------------------------------------------------------ plausibility

def test_ageless_batch_sample_warns_once(monkeypatch, capsys):
    import fillet.batch as b

    monkeypatch.setattr(b, "_AGELESS_PLAUSIBILITY_WARNED", False)
    monkeypatch.setattr(b, "build_sample_plausibility", lambda *a, **k: "/x.tsv")
    s = {"latitude": "45", "longitude": "-80", "library_id": "L"}
    assert b.sample_regional_taxa_override(s) == "/x.tsv"
    assert b.sample_regional_taxa_override(s) == "/x.tsv"
    err = capsys.readouterr().err
    assert err.count("no age_BP") == 1
    assert "500 years" in err and "PHYLACINE" in err
    b.sample_regional_taxa_override({**s, "age_BP": "12000"})
    assert capsys.readouterr().err == ""


def test_flyguide_missing_warning_describes_the_age_gate(monkeypatch, tmp_path, caplog):
    from fillet.plausibility import PlausibilityConfig, generate_plausibility

    monkeypatch.setattr("fillet.plausibility._find_flyguide_dir", lambda cfg: None)
    cfg = PlausibilityConfig(bbox=(-82.0, 44.0, -78.0, 47.0), age_years=0.0, taxa_groups=["mammals"])
    with caplog.at_level(logging.WARNING, logger="fillet.plausibility"):
        generate_plausibility(cfg, tmp_path / "p.tsv")
    text = " ".join(r.getMessage() for r in caplog.records)
    assert "500 years" in text
    assert "Falling back to the bundled" not in text


def test_genus_only_rows_are_not_counted_as_confirmed(monkeypatch, tmp_path):
    import csv
    from fillet.plausibility import PlausibilityConfig, generate_plausibility

    src = tmp_path / "g.csv"
    with open(src, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["species", "genus"])
        w.writerow(["Bos gaurus", "Bos"])

    def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
        out_csv.write_text(src.read_text())
        return True

    monkeypatch.setattr("fillet.plausibility._find_flyguide_dir", lambda cfg: tmp_path)
    monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
    cfg = PlausibilityConfig(
        bbox=(-82.0, 44.0, -78.0, 47.0), taxa_groups=["mammals"],
        include_palaeo=False, include_builtin_db=False,
    )
    weights = generate_plausibility(cfg, tmp_path / "p.tsv")
    assert "Bos gaurus" in weights
    assert "Bos" not in weights
    assert "genus_only_neutral" in (tmp_path / "p.tsv").read_text()
