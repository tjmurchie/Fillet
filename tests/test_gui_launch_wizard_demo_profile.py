"""The Yukon demonstration profile opens offscreen and its Samples (Full metadata), Fossil and Plausibility pages show data.

Skipped when the demo files are not present, so the package never depends on them.
"""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

DEMO_DIR = os.environ.get("FILLET_TEST_DEMO_DIR") or os.path.join(os.sep, "nonexistent-fillet-test-data", "demo")
DEMO = os.path.join(DEMO_DIR, "Yukon_demo.fillet_run.toml")

pytestmark = pytest.mark.skipif(
    not (os.path.isfile(DEMO) and os.path.isfile(os.path.join(DEMO_DIR, "Yukon_demo_fossil_table.tsv"))),
    reason="demo profile not present")


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def settle(ms: int = 300):
    from fillet.gui.launch_wizard.workers import wait_for_tasks
    QTest.qWait(ms)
    # the Fossil page reads the real NCBI taxonomy on a worker (can take a minute on a loaded host)
    assert wait_for_tasks(180)
    QTest.qWait(30)


def test_demo_pages_open_and_show_rows():
    from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard
    from fillet.wizard.issues import make_report

    win = FilletLaunchWizard(profile_path=DEMO, validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    win.resize(1400, 900)
    win.show()
    try:
        settle()
        # Samples: libraries tab, then the Full metadata tab with the extra columns
        win.jump_to(KEY_TO_ID["samples"])
        settle()
        samples = win.pages[KEY_TO_ID["samples"]]
        assert samples.model().rowCount() == 7
        samples.show_full_metadata()
        settle()
        fm = samples.full_metadata
        model = fm.model()
        assert model.rowCount() == 7
        names = [model.column_name(i) for i in range(model.columnCount())]
        for col in ("sample_id", "site_name", "material_type", "context", "region", "age_uncertainty", "latitude", "longitude"):
            assert col in names
        assert len(names) >= 25
        # Fossil: the real Yukon table is loaded and its rows are visible
        win.jump_to(KEY_TO_ID["fossil"])
        settle(500)
        fossil = win.pages[KEY_TO_ID["fossil"]]
        assert fossil.read_error == ""
        assert fossil.model().rowCount() == 21
        assert fossil.table.isVisible()
        assert fossil.path_field.text().endswith("Yukon_demo_fossil_table.tsv")
        # Plausibility: the regional table is set and the sites map shows the one Yukon site
        win.jump_to(KEY_TO_ID["plausibility"])
        settle(500)
        plaus = win.pages[KEY_TO_ID["plausibility"]]
        assert win.state.options["regional-taxa"].endswith("regional_taxa_v3final10.tsv")
        markers = plaus.site_map.markers()
        assert markers
        assert abs(markers[0][1] - 64.06) < 1e-6 and abs(markers[0][2] + 139.43) < 1e-6
    finally:
        win.close_forced()
