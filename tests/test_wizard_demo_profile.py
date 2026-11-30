"""The demonstration run profile for the Yukon libraries loads and opens in the wizard.

Skipped when the demo file is not present, so the package never depends on it.
"""
from __future__ import annotations

import csv
import os

import pytest

DEMO_DIR = os.environ.get("FILLET_TEST_DEMO_DIR") or os.path.join(os.sep, "nonexistent-fillet-test-data", "demo")
DEMO = os.path.join(DEMO_DIR, "Yukon_demo.fillet_run.toml")

pytestmark = pytest.mark.skipif(not os.path.isfile(DEMO), reason="demo profile not present")


def _load():
    from fillet.wizard.profile import load_profile
    return load_profile(DEMO)


def test_demo_profile_parses_with_seven_samples_and_databases():
    state = _load()
    assert state.workflow == "batch"
    assert state.name == "Yukon_demo"
    assert not state.read_only
    assert not [m for m in state.messages if m.severity in ("error", "warning")]
    assert state.options["blast-db-dir"].endswith("blastdb/2026-07-20")
    assert state.options["kraken-db"].endswith("KrakenUniq-RefKingKeep_NT2026-07-20")
    assert state.options["nodes"].endswith("taxdb/2026-06-11/nodes.dmp")
    assert state.options["regional-taxa"].endswith("regional_taxa_v3final10.tsv")
    assert state.options["fossil-table"].endswith("Yukon_demo_fossil_table.tsv")
    assert os.path.dirname(state.options["fossil-table"]) == DEMO_DIR
    meta = state.options["metadata"]
    if not os.path.isfile(meta):
        pytest.skip("metadata file not present")
    with open(meta, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("library_id")]
    assert len(rows) == 7
    assert all(r["latitude"] and r["longitude"] and r["age_years_bp"] for r in rows)
    assert {r["latitude"] for r in rows} == {"64.06"} and {r["longitude"] for r in rows} == {"-139.43"}
    assert {r["age_years_bp"] for r in rows} == {"20000"}


def test_demo_metadata_uses_only_schema_columns_and_is_rich():
    from fillet import batchmeta
    from fillet.wizard import metahelp
    meta = os.path.join(DEMO_DIR, "Yukon_demo_metadata.tsv")
    if not os.path.isfile(meta):
        pytest.skip("metadata file not present")
    with open(meta, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        cols = list(reader.fieldnames)
        rows = list(reader)
    known = set(batchmeta._TEMPLATE_HEADERS) | {"age_years_bp", "site_country"}
    assert not [c for c in cols if c not in known]
    for extra in ("sample_id", "site_name", "material_type", "context", "region", "age_uncertainty", "batch_id"):
        assert extra in cols
        assert all(r[extra] for r in rows)
    assert len({r["sample_id"] for r in rows}) == 7
    assert len(cols) >= 25
    assert all(metahelp.column_help(c).known or c in ("age_years_bp", "site_country") for c in cols)
    # the run's own reader accepts it
    samples = batchmeta.load_batch_metadata(meta)
    assert len(samples) == 7
    assert not batchmeta.validate_batch_metadata(samples)
    assert {s["material_type"] for s in samples} == {"coprolite"}


def test_demo_fossil_table_is_the_real_yukon_table_and_reads_with_the_run_reader():
    fossil = os.path.join(DEMO_DIR, "Yukon_demo_fossil_table.tsv")
    if not os.path.isfile(fossil):
        pytest.skip("fossil table not present")
    from fillet.wizard import fossiltable as ft
    sheet = ft.read_table(fossil)
    assert len(sheet.rows) == 21
    assert "taxname" in [c.lower() for c in sheet.columns]
    # the real table has no scope/applies_to helper columns; it must still be readable
    assert not [p for p in ft.validate(sheet) if p.severity == "error"]


def test_demo_profile_opens_in_the_wizard_window():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    from fillet.gui.launch_wizard.window import FilletLaunchWizard
    from fillet.wizard.issues import make_report

    win = FilletLaunchWizard(profile_path=DEMO, validate_fn=lambda state, tiers=(), **kw: make_report([], tiers))
    try:
        app.processEvents()
        assert win.state.workflow == "batch"
        assert win.state.name == "Yukon_demo"
        assert win.state.options["metadata"].endswith("Yukon_demo_metadata.tsv")
    finally:
        win.close_forced()
