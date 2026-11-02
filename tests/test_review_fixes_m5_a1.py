from __future__ import annotations

import logging
from pathlib import Path

import pytest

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

    def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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
