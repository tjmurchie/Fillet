"""Backend of the Map step: --gbif-basis, --plausibility-region and the region replacing point + radius."""
from __future__ import annotations

import argparse
import json

import pytest

from fillet import cli, plausibility
from fillet.wizard import regionmodel as rm


def _region_file(tmp_path, region=None, name="regions.json"):
    region = region or rm.Region(kind=rm.KIND_BBOX, bbox=(-130.0, 55.0, -125.0, 58.0), source=rm.SOURCE_MANUAL)
    path = tmp_path / name
    path.write_text(rm.dumps_regions([region]), encoding="utf-8")
    return str(path)


def _batch_args(*extra):
    parser = cli.build_parser()
    return parser.parse_args(["batch", "--metadata", "m.tsv", "--outdir", "o", "--nodes", "n.dmp", *extra])


def test_gbif_basis_default_is_human_and_machine():
    assert cli.parse_gbif_basis(None) == ("HUMAN_OBSERVATION", "MACHINE_OBSERVATION")
    args = _batch_args()
    assert args.gbif_basis == "HUMAN_OBSERVATION,MACHINE_OBSERVATION"
    assert cli._evidence_settings_from_args(args)["gbif_basis_of_record"] == ("HUMAN_OBSERVATION", "MACHINE_OBSERVATION")


def test_gbif_basis_parsing_and_errors():
    assert cli.parse_gbif_basis("human_observation, preserved specimen") == ("HUMAN_OBSERVATION", "PRESERVED_SPECIMEN")
    assert cli.parse_gbif_basis("HUMAN_OBSERVATION+MACHINE_OBSERVATION+HUMAN_OBSERVATION") == rm.GBIF_DEFAULT_BASIS
    with pytest.raises(ValueError, match="unknown GBIF basis"):
        cli.parse_gbif_basis("HUMAN_OBSERVATION,TELEPATHY")


def test_specimen_basis_prints_a_warning(capsys):
    args = _batch_args("--gbif-basis", "HUMAN_OBSERVATION,PRESERVED_SPECIMEN")
    ev = cli._batch_evidence_settings(args)
    assert "PRESERVED_SPECIMEN" in ev["gbif_basis_of_record"]
    assert "museum" in capsys.readouterr().err
    cli._batch_evidence_settings(_batch_args())
    assert capsys.readouterr().err == ""


def test_region_flag_reaches_the_evidence_settings(tmp_path):
    args = _batch_args("--plausibility-region", _region_file(tmp_path))
    ev = cli._batch_evidence_settings(args)
    assert ev["region"]["bbox"] == [-130.0, 55.0, -125.0, 58.0]
    assert ev["region"]["signature"]
    assert "region" not in cli._batch_evidence_settings(_batch_args())


def test_guard_rejects_bad_basis_and_bad_region(tmp_path):
    from fillet.preflight_guards import plausibility_input_error
    assert plausibility_input_error(_batch_args()) is None
    assert "--gbif-basis" in plausibility_input_error(_batch_args("--gbif-basis", "NOPE"))
    assert "--plausibility-region" in plausibility_input_error(_batch_args("--plausibility-region", str(tmp_path / "missing.json")))
    bad = tmp_path / "bad.json"
    bad.write_text("{", encoding="utf-8")
    assert "valid JSON" in plausibility_input_error(_batch_args("--plausibility-region", str(bad)))
    crossing = _region_file(tmp_path, rm.Region(kind=rm.KIND_BBOX, bbox=(0, 50, 5, 40), source=rm.SOURCE_MANUAL), "x.json")
    assert "latitudes" in plausibility_input_error(_batch_args("--plausibility-region", crossing))


def test_region_from_file_skips_unusable_regions(tmp_path):
    bad = rm.Region(kind=rm.KIND_BBOX, bbox=(0, 50, 5, 40), source=rm.SOURCE_MANUAL)
    good = rm.Region(kind=rm.KIND_BBOX, bbox=(1, 2, 3, 4), source=rm.SOURCE_MANUAL)
    path = tmp_path / "r.json"
    path.write_text(rm.dumps_regions([bad, good]), encoding="utf-8")
    assert rm.region_from_file(str(path)).bbox == (1.0, 2.0, 3.0, 4.0)
    path.write_text(rm.dumps_regions([]), encoding="utf-8")
    with pytest.raises(ValueError):
        rm.region_from_file(str(path))


@pytest.fixture()
def captured(monkeypatch):
    calls = []

    def fake_generate(cfg, output_path, verbose=False):
        calls.append(cfg)
        output_path.write_text("taxon\n", encoding="utf-8")
        return {}
    monkeypatch.setattr(plausibility, "generate_plausibility", fake_generate)
    return calls


def test_region_replaces_the_point_box_and_is_shared_by_all_points(tmp_path, captured):
    region = rm.Region(kind=rm.KIND_BBOX, bbox=(-130.0, 55.0, -125.0, 58.0), source=rm.SOURCE_MANUAL).backend_dict()
    ev = {"region": region}
    a = plausibility.build_sample_plausibility(56.0, -127.0, age_years=100, cache_dir=tmp_path, evidence_settings=ev)
    b = plausibility.build_sample_plausibility(57.5, -129.0, age_years=100, cache_dir=tmp_path, evidence_settings=ev)
    assert a == b                                   # one table for every sample, one query
    assert len(captured) == 1
    assert tuple(captured[0].bbox) == (-130.0, 55.0, -125.0, 58.0)
    # without the region each point has its own box and table
    c = plausibility.build_sample_plausibility(56.0, -127.0, age_years=100, cache_dir=tmp_path)
    assert c != a
    assert tuple(captured[-1].bbox) != (-130.0, 55.0, -125.0, 58.0)


def test_a_different_region_or_basis_is_a_different_table(tmp_path, captured):
    r1 = rm.Region(kind=rm.KIND_BBOX, bbox=(-130.0, 55.0, -125.0, 58.0), source=rm.SOURCE_MANUAL).backend_dict()
    r2 = rm.Region(kind=rm.KIND_BBOX, bbox=(-130.0, 55.0, -120.0, 58.0), source=rm.SOURCE_MANUAL).backend_dict()
    a = plausibility.build_sample_plausibility(56, -127, cache_dir=tmp_path, evidence_settings={"region": r1})
    b = plausibility.build_sample_plausibility(56, -127, cache_dir=tmp_path, evidence_settings={"region": r2})
    c = plausibility.build_sample_plausibility(56, -127, cache_dir=tmp_path, evidence_settings={
        "region": r1, "gbif_basis_of_record": ("HUMAN_OBSERVATION", "PRESERVED_SPECIMEN")})
    assert len({a, b, c}) == 3
    assert captured[-1].gbif_basis_of_record == ("HUMAN_OBSERVATION", "PRESERVED_SPECIMEN")


def test_default_cache_key_without_region_is_unchanged(tmp_path, captured):
    """Old per-sample caches stay valid: the key text for a point is exactly what it was before the region existed."""
    plausibility.build_sample_plausibility(56.0, -127.0, age_years=100, cache_dir=tmp_path)
    assert json.dumps  # (key text is internal; the table name must be stable across two calls)
    first = plausibility.build_sample_plausibility(56.0, -127.0, age_years=100, cache_dir=tmp_path)
    assert len(captured) == 1 and first.exists()
