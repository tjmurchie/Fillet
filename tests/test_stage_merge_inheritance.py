"""Settings inheritance for the alignment- and screening-stage merges.

A merged run has no command line of its own: it must take the settings the
source runs actually used, refuse sources that disagree on anything that
changes alignment/screening/classification, record what it inherited, and
find each source's own artefacts even in a batch folder whose single
pipeline_runtime.json only describes the last sample.
"""
from __future__ import annotations

import contextlib
import io
import json
import sqlite3
from pathlib import Path
from unittest.mock import MagicMock

import pytest

from test_merge_stage_e2e import SEQ, _write_taxdump

BASE = {
    "last_m": "777", "ref_mode": "organelles-only", "evalue": "1e-7", "last_min_score": "150",
    "last_db_prefix": "/db/shared_last", "blast_db_dir": "/db/nt", "kraken_db": "/db/kraken",
    "mode": "animal-mito", "min_pident": "92.0",
}


def _write_params(db: Path, params: dict, stage: str = "classify") -> None:
    from fillet.viewer_sqlite import write_pipeline_params
    write_pipeline_params(db, stage, params)


def _pipeline_mock():
    def _fake(**kwargs):
        lib = Path(kwargs["outdir"]) / "Libraries"
        lib.mkdir(parents=True, exist_ok=True)
        fillet = lib / f"{kwargs['sample_id']}.fillet"
        con = sqlite3.connect(str(fillet))
        con.execute("CREATE TABLE IF NOT EXISTS t(x)")
        con.commit()
        con.close()
        return {"sqlite_path": str(fillet), "fillet_path": str(fillet)}
    return MagicMock(side_effect=_fake)


def _source_run(root: Path, sid: str, params: dict | None, write_runtime: bool = False):
    """Per-sample layout of a batch folder: Libraries/<sid>.fillet plus
    RunData/<sid>/{alignment,preprocessing}."""
    (root / "Libraries").mkdir(parents=True, exist_ok=True)
    maf_dir = root / "RunData" / sid / "alignment"
    prep_dir = root / "RunData" / sid / "preprocessing"
    maf_dir.mkdir(parents=True, exist_ok=True)
    prep_dir.mkdir(parents=True, exist_ok=True)
    maf = maf_dir / f"{sid}.last.maf"
    maf.write_text(
        f"a score=120 EG2=1e-30 E=1e-25\ns NC_0001.1|taxid:9606 0 50 + 100000 {SEQ}\n"
        f"s r1 0 50 + 50 {SEQ}\n\n", encoding="utf-8",
    )
    query = prep_dir / f"{sid}.dedup.fasta"
    query.write_text(f">r1\n{SEQ}\n", encoding="utf-8")
    fillet = root / "Libraries" / f"{sid}.fillet"
    _write_params(fillet, params if params is not None else {})
    if write_runtime:
        (root / "pipeline_runtime.json").write_text(json.dumps({"config": {
            "sample_id": sid, "outdir": str(root), "query": str(query), "maf_path": str(maf),
            "last_db_prefix": "/db/runtime_last", "blast_db_dir": "/db/runtime_nt",
        }}), encoding="utf-8")
    return fillet, maf, query


def _sources(tmp_path, params_a, params_b, stage):
    from fillet.metagenome import MergeSampleSource, ScreeningMergeSampleSource, _detect_sample_info

    out = []
    for sid, params in (("S1", params_a), ("S2", params_b)):
        fillet, maf, query = _source_run(tmp_path / f"run_{sid}", sid, params)
        info = _detect_sample_info(str(fillet), sid)
        out.append(info.to_merge_source() if stage == "alignment" else info.to_screening_merge_source())
    return out


def _nodes(tmp_path) -> str:
    return _write_taxdump(tmp_path)


# --------------------------------------------------------------------------
# reading each source's own settings
# --------------------------------------------------------------------------

def test_recorded_settings_come_from_the_samples_own_pipeline_params(tmp_path):
    from fillet.metagenome import read_recorded_run_settings

    db = tmp_path / "s.fillet"
    _write_params(db, BASE)
    settings, sources = read_recorded_run_settings(db)
    assert settings["last_m"] == "777" and settings["ref_mode"] == "organelles-only"
    assert settings["last_db_prefix"] == "/db/shared_last"
    assert sources["last_m"] == "pipeline_params"
    assert settings["last_train_file"] is None  # blank means unrecorded


def test_runtime_json_is_only_a_fallback_for_database_paths(tmp_path):
    from fillet.metagenome import read_recorded_run_settings

    db = tmp_path / "s.fillet"
    _write_params(db, {"last_m": "5"})
    settings, sources = read_recorded_run_settings(
        db, {"kraken_db": "/k", "blast_db_dir": "/b", "last_m": "99"}
    )
    assert settings["kraken_db"] == "/k" and sources["kraken_db"] == "pipeline_runtime.json"
    assert settings["last_m"] == "5"


def test_batch_with_shared_runtime_json_resolves_each_samples_own_settings(tmp_path):
    """One pipeline_runtime.json per batch folder describes only the last
    sample; every other sample must still resolve its own files and settings."""
    from fillet.metagenome import _detect_sample_info

    root = tmp_path / "batch"
    fa, maf_a, q_a = _source_run(root, "A", {**BASE, "last_m": "500"})
    fb, maf_b, q_b = _source_run(root, "B", {**BASE, "last_m": "1000"}, write_runtime=True)  # runtime names B

    info_a = _detect_sample_info(str(fa), "A")
    info_b = _detect_sample_info(str(fb), "B")
    assert info_a.config_found and info_b.config_found
    assert Path(info_a.query) == q_a and Path(info_a.maf_path) == maf_a and info_a.maf_exists
    assert Path(info_b.query) == q_b and Path(info_b.maf_path) == maf_b
    assert info_a.settings["last_m"] == "500" and info_b.settings["last_m"] == "1000"
    # B's runtime-json paths must not leak into A.
    assert info_a.last_db_prefix == "/db/shared_last"
    assert "run_" not in (info_a.query or "")
    # and a sources built from them are mergeable
    assert info_a.to_merge_source().recorded_settings["last_m"] == "500"
    assert info_a.to_screening_merge_source().query_fasta_path == str(q_a)


# --------------------------------------------------------------------------
# screening-stage merge
# --------------------------------------------------------------------------

def test_screening_merge_inherits_the_sources_common_settings(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_screening_stage

    mock = _pipeline_mock()
    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", mock)
    srcs = _sources(tmp_path, BASE, BASE, "screening")
    merge_samples_at_screening_stage(srcs, "merged", tmp_path / "out", nodes_path=_nodes(tmp_path), verbose=False)

    kw = mock.call_args.kwargs
    assert kw["last_m"] == 777 and kw["last_min_score"] == 150
    assert kw["ref_mode"] == "organelles-only" and kw["evalue"] == "1e-7" and kw["mode"] == "animal-mito"
    assert str(kw["kraken_db"]) == "/db/kraken" and str(kw["blast_db_dir"]) == "/db/nt"
    assert kw["last_db_prefix"] is None  # screening always builds a fresh DB
    assert kw["lca_overrides"]["min_pident"] == 92.0
    assert kw["lca_overrides"]["min_composite_authenticity"] == 0.20  # CLI floor kept


def test_unrecorded_settings_fall_back_to_cli_defaults_not_library_defaults(tmp_path, monkeypatch):
    """Library defaults are LAST -m 10 and ref_mode 'full'; the CLI's are 1000
    and organelles-prokaryotes."""
    from fillet.metagenome import merge_samples_at_screening_stage

    mock = _pipeline_mock()
    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", mock)
    srcs = _sources(tmp_path, {}, {}, "screening")
    merge_samples_at_screening_stage(
        srcs, "merged", tmp_path / "out", nodes_path=_nodes(tmp_path),
        kraken_db="/k", blast_db_dir="/b", verbose=False,
    )
    kw = mock.call_args.kwargs
    assert kw["last_m"] == 1000 and kw["ref_mode"] == "organelles-prokaryotes"


@pytest.mark.parametrize("key,a,b", [("last_m", "1000", "10"), ("ref_mode", "full", "organelles-only")])
def test_screening_merge_refuses_differing_alignment_settings(tmp_path, monkeypatch, key, a, b):
    from fillet.metagenome import merge_samples_at_screening_stage

    mock = _pipeline_mock()
    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", mock)
    srcs = _sources(tmp_path, {**BASE, key: a}, {**BASE, key: b}, "screening")
    with pytest.raises(ValueError) as exc:
        merge_samples_at_screening_stage(srcs, "merged", tmp_path / "out", nodes_path=_nodes(tmp_path), verbose=False)
    msg = str(exc.value)
    assert key in msg and f"S1={a}" in msg and f"S2={b}" in msg
    mock.assert_not_called()
    assert not (tmp_path / "out").exists()  # refused before any work started


def test_mixed_settings_override_uses_defaults_or_the_named_source(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_screening_stage

    mock = _pipeline_mock()
    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", mock)
    srcs = _sources(tmp_path, {**BASE, "last_m": "300"}, {**BASE, "last_m": "10"}, "screening")
    nodes = _nodes(tmp_path)

    merge_samples_at_screening_stage(
        srcs, "m1", tmp_path / "o1", nodes_path=nodes, verbose=False, allow_mixed_settings=True,
    )
    assert mock.call_args.kwargs["last_m"] == 1000  # CLI default for the disagreeing one
    assert mock.call_args.kwargs["ref_mode"] == "organelles-only"  # agreeing one still inherited

    merge_samples_at_screening_stage(
        srcs, "m2", tmp_path / "o2", nodes_path=nodes, verbose=False,
        allow_mixed_settings=True, settings_from="S1",
    )
    assert mock.call_args.kwargs["last_m"] == 300

    with pytest.raises(ValueError, match="not one of the merged samples"):
        merge_samples_at_screening_stage(
            srcs, "m3", tmp_path / "o3", nodes_path=nodes, verbose=False,
            allow_mixed_settings=True, settings_from="nope",
        )


def test_explicit_database_arguments_win_over_recorded_ones(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_screening_stage

    mock = _pipeline_mock()
    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", mock)
    srcs = _sources(tmp_path, {**BASE, "kraken_db": "/k1"}, {**BASE, "kraken_db": "/k2"}, "screening")
    merge_samples_at_screening_stage(
        srcs, "merged", tmp_path / "out", nodes_path=_nodes(tmp_path), kraken_db="/chosen", verbose=False,
    )
    assert str(mock.call_args.kwargs["kraken_db"]) == "/chosen"


def test_merged_database_records_inherited_settings_and_provenance(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_screening_stage

    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", _pipeline_mock())
    srcs = _sources(tmp_path, {**BASE, "last_m": "300"}, {**BASE, "last_m": "10"}, "screening")
    res = merge_samples_at_screening_stage(
        srcs, "merged", tmp_path / "out", nodes_path=_nodes(tmp_path), verbose=False,
        allow_mixed_settings=True, settings_from="S1",
    )
    con = sqlite3.connect(res["fillet_path"])
    try:
        rows = {(s, k): v for s, k, v in con.execute("SELECT stage, param_key, param_value FROM pipeline_params")}
    finally:
        con.close()
    assert rows[("merge_inherited", "ref_mode")] == "organelles-only"
    assert rows[("merge_inherited", "last_m")] == "300"
    assert "inherited" in rows[("merge_provenance", "ref_mode")]
    assert "taken from S1" in rows[("merge_provenance", "last_m")]
    assert rows[("merge", "merge_stage")] == "screening"
    assert json.loads(rows[("merge", "source_samples")]) == ["S1", "S2"]
    assert rows[("merge", "allow_mixed_settings")] == "True"


# --------------------------------------------------------------------------
# alignment-stage merge
# --------------------------------------------------------------------------

def test_alignment_merge_inherits_classification_thresholds(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_alignment_stage

    mock = _pipeline_mock()
    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", mock)
    srcs = _sources(tmp_path, BASE, BASE, "alignment")
    merge_samples_at_alignment_stage(srcs, "merged", tmp_path / "out", nodes_path=_nodes(tmp_path), verbose=False)
    kw = mock.call_args.kwargs
    assert kw["from_stage"] == "classify"
    assert kw["lca_overrides"]["min_pident"] == 92.0
    assert kw["mode"] == "animal-mito" and kw["last_m"] == 777
    assert str(kw["last_db_prefix"]) == "/db/shared_last"


def test_alignment_merge_refuses_sources_aligned_with_different_settings(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_alignment_stage

    mock = _pipeline_mock()
    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", mock)
    srcs = _sources(tmp_path, {**BASE, "last_m": "1000"}, {**BASE, "last_m": "10"}, "alignment")
    with pytest.raises(ValueError, match=r"last_m: S1=1000, S2=10"):
        merge_samples_at_alignment_stage(srcs, "merged", tmp_path / "out", nodes_path=_nodes(tmp_path), verbose=False)
    mock.assert_not_called()


def test_alignment_merge_with_different_last_dbs_is_never_overridable(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_alignment_stage

    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", _pipeline_mock())
    srcs = _sources(tmp_path, BASE, {**BASE, "last_db_prefix": "/db/other"}, "alignment")
    with pytest.raises(ValueError, match="different reference databases"):
        merge_samples_at_alignment_stage(
            srcs, "merged", tmp_path / "out", nodes_path=_nodes(tmp_path), verbose=False,
            allow_mixed_settings=True,
        )


def test_config_file_is_inherited_and_must_still_exist(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_screening_stage

    mock = _pipeline_mock()
    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", mock)
    cfg = tmp_path / "run.toml"
    cfg.write_text("[summary]\n", encoding="utf-8")
    srcs = _sources(tmp_path, {**BASE, "config_path": str(cfg)}, {**BASE, "config_path": str(cfg)}, "screening")
    nodes = _nodes(tmp_path)
    merge_samples_at_screening_stage(srcs, "m1", tmp_path / "o1", nodes_path=nodes, verbose=False)
    assert str(mock.call_args.kwargs["config"]) == str(cfg)

    cfg.rename(tmp_path / "moved.toml")
    with pytest.raises(ValueError, match="config file"):
        merge_samples_at_screening_stage(srcs, "m2", tmp_path / "o2", nodes_path=nodes, verbose=False)


def test_differing_config_content_hash_is_refused(tmp_path, monkeypatch):
    from fillet.metagenome import merge_samples_at_screening_stage

    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", _pipeline_mock())
    srcs = _sources(tmp_path, {**BASE, "config_sha256": "aa"}, {**BASE, "config_sha256": "bb"}, "screening")
    with pytest.raises(ValueError, match="config_sha256"):
        merge_samples_at_screening_stage(srcs, "merged", tmp_path / "out", nodes_path=_nodes(tmp_path), verbose=False)


# --------------------------------------------------------------------------
# the real pipeline records what the merge needs to inherit
# --------------------------------------------------------------------------

def test_real_classify_stage_records_alignment_settings(tmp_path):
    """The classify-stage pipeline_params used to hold blank last_m/ref_mode,
    so nothing could be inherited from a real run."""
    from fillet.metagenome import MergeSampleSource, merge_samples_at_alignment_stage

    nodes = _write_taxdump(tmp_path)
    sources = []
    for sid in ("S1", "S2"):
        fillet, maf, query = _source_run(tmp_path / f"run_{sid}", sid, BASE)
        sources.append(MergeSampleSource(
            sample_id=sid, maf_path=str(maf), query_fasta_path=str(query), fillet_path=str(fillet),
            last_db_prefix="/db/shared_last", recorded_settings={k: v for k, v in BASE.items()},
        ))
    res = merge_samples_at_alignment_stage(
        sources, "pooled", tmp_path / "out", nodes_path=nodes, threads=1, verbose=False,
    )
    con = sqlite3.connect(res["fillet_path"])
    try:
        rows = {(s, k): v for s, k, v in con.execute("SELECT stage, param_key, param_value FROM pipeline_params")}
    finally:
        con.close()
    assert rows[("classify", "last_m")] == "777"
    assert rows[("classify", "ref_mode")] == "organelles-only"
    assert rows[("classify", "min_pident")] == "92.0"
    assert rows[("merge_inherited", "last_m")] == "777"


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def _viewer_fillet(path: Path, sid: str) -> None:
    """Give an existing params-only .fillet the content the CLI reads."""
    from fillet.relic_lca import ReadAssignment
    from fillet.taxonomy import Taxon, Taxonomy
    from fillet.viewer_sqlite import write_viewer_sqlite

    params = {}
    con = sqlite3.connect(str(path))
    try:
        params = {k: v for k, v in con.execute(
            "SELECT param_key, param_value FROM pipeline_params WHERE stage='classify'")}
    finally:
        con.close()
    taxo = Taxonomy({"1": Taxon(taxid="1", parent="1", rank="root", name="root")}, root_taxid="1")
    a = ReadAssignment(
        read_id="r1", sample_id=sid, assigned_taxid="1", assigned_name="root", assigned_rank="root",
        posterior=0.5, entropy=0.0, status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
        best_hit_taxid="1", best_hit_name="root", best_bitscore=10.0, best_pident=90.0, best_qcov=0.5,
    )
    write_viewer_sqlite(path, taxo, [a], [])
    _write_params(path, params)


def _cli(argv):
    from fillet.cli import main

    log = io.StringIO()
    with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
        rc = main(argv)
    return rc, log.getvalue()


def _cli_inputs(tmp_path, params_a, params_b):
    inputs = []
    for sid, params in (("S1", params_a), ("S2", params_b)):
        fillet, _maf, _q = _source_run(tmp_path / f"run_{sid}", sid, params)
        _viewer_fillet(fillet, sid)
        inputs.append(str(fillet))
    return inputs


def test_cli_screening_merge_refuses_mixed_settings_then_accepts_the_override(tmp_path, monkeypatch):
    mock = _pipeline_mock()
    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", mock)
    nodes = _nodes(tmp_path)
    inputs = _cli_inputs(tmp_path, {**BASE, "last_m": "300"}, {**BASE, "last_m": "10"})
    out = tmp_path / "res" / "pooled.fillet"
    argv = ["merge", "--stage", "screening", "-i", *inputs, "-o", str(out), "--nodes", nodes, "--threads", "1"]

    rc, log = _cli(argv)
    assert rc == 1 and "last_m" in log and "S1=300" in log and "S2=10" in log and "--allow-mixed-settings" in log
    mock.assert_not_called()

    rc, log = _cli(argv + ["--allow-mixed-settings", "--settings-from", "S2"])
    assert rc == 0, log
    assert mock.call_args.kwargs["last_m"] == 10
    assert str(mock.call_args.kwargs["kraken_db"]) == "/db/kraken"  # inherited, not asked for


def test_cli_screening_merge_on_batch_output_uses_each_samples_own_files(tmp_path, monkeypatch):
    """Both samples live in ONE batch folder whose runtime json names only B."""
    mock = _pipeline_mock()
    monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", mock)
    nodes = _nodes(tmp_path)
    root = tmp_path / "batch"
    fa, _m, qa = _source_run(root, "A", BASE)
    fb, _m2, qb = _source_run(root, "B", BASE, write_runtime=True)
    _viewer_fillet(fa, "A")
    _viewer_fillet(fb, "B")
    out = tmp_path / "pooled.fillet"
    rc, log = _cli(["merge", "--stage", "screening", "-i", str(fa), str(fb), "-o", str(out),
                    "--nodes", nodes, "--threads", "1"])
    assert rc == 0, log
    merged = (tmp_path / "pooled_merge_work" / "pooled.dedup.fasta").read_text(encoding="utf-8")
    assert ">A:r1\n" in merged and ">B:r1\n" in merged
    assert str(mock.call_args.kwargs["blast_db_dir"]) == "/db/nt"  # A's own, not the runtime json's


# --------------------------------------------------------------------------
# GUI compatibility check
# --------------------------------------------------------------------------

def test_gui_compatibility_flags_differing_last_dbs_even_without_blast_db_dir():
    pytest.importorskip("qtpy")
    from fillet.gui.merge_dialog import _analyse_compatibility
    from fillet.metagenome import _SampleInfo

    infos = [
        _SampleInfo(db_path="a", sample_id="a", last_db_prefix="/db/one"),
        _SampleInfo(db_path="b", sample_id="b", last_db_prefix="/db/two"),
    ]
    status, _c, msg = _analyse_compatibility(infos)
    assert status == "warn" and "different LAST databases" in msg


def test_gui_compatibility_reports_setting_disagreements():
    pytest.importorskip("qtpy")
    from fillet.gui.merge_dialog import _analyse_compatibility
    from fillet.metagenome import _SampleInfo

    infos = [
        _SampleInfo(db_path="a", sample_id="a", blast_db_dir="/nt", settings={"last_m": "10"}),
        _SampleInfo(db_path="b", sample_id="b", blast_db_dir="/nt", settings={"last_m": "1000"}),
    ]
    status, _c, msg = _analyse_compatibility(infos)
    assert status == "ok" and "last_m" in msg and "a=10" in msg and "b=1000" in msg
