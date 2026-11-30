"""W40: the Heatmap R/ggplot code export reproduces the on-screen (matplotlib) heatmap: same row order, labels,
label colours, strip colours, cell values and colour scale."""
import csv
import io
import os
import re
import shutil
import subprocess

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

_app = QApplication.instance() or QApplication([])

from fillet.gui import analysis_panel as ap  # noqa: E402
from fillet.figure_export import heatmap_label  # noqa: E402

NAMES = ["Leptothermofonsia sichuanensis E412", "Allocoleopsis franciscana PCC 7113",
         "Mycolicibacterium fortuitum subsp. fortuitum", "Streptomyces sp. T12", "Urocitellus parryii"]
READS = [9042, 8872, 6794, 6011, 28944]
TIERS = [2, 2, 3, 2, 1]
SID = "s1"


def _panel(annot=True, strip=True):
    nodes = []
    for i, (nm, r, t) in enumerate(zip(NAMES, READS, TIERS)):
        nodes.append({"taxid": str(100 + i), "name": nm, "rank": "species", "children": [],
                      "metrics": {"authenticity_tier": t, "hard_reads": r, "cumulative_hard_reads": r,
                                  "by_sample": {SID: {"hard_reads": r, "weighted_reads": r,
                                                      "mean_damage_score": 0.05}}}})
    p = ap.AnalysisPanel()
    p._get_active = lambda: (nodes, [SID], {SID: "#3498e0"})
    p._current_chart = "Heatmap"
    p._opts_builders["Heatmap"](p)
    p._hm_annot.setChecked(annot)
    p._hm_tier.setChecked(strip)
    return p, nodes


def test_data_csv_order_and_values_match_figure():
    p, nodes = _panel()
    files = p._build_reproducible_bundle("Heatmap", nodes, [SID], {SID: "#3498e0"}, dark=False)
    rows = list(csv.DictReader(io.StringIO(files["data.csv"].decode())))
    assert [r["taxon"] for r in rows] == NAMES
    assert [int(r["reads_" + SID]) for r in rows] == READS
    fig = p._render_export_figure("light")
    inset = [c for a in fig.axes for c in a.child_axes][0]
    labels = [t.get_text() for t in inset.get_yticklabels()]
    assert labels == [heatmap_label(n) for n in NAMES]          # same top-to-bottom order, same elision
    assert inset.get_ylim()[0] > inset.get_ylim()[1]            # row 0 at the top
    texts = [t.get_text() for a in fig.axes for t in a.texts]
    assert texts == [str(r) for r in READS]                      # plain integers, no thousands separators


def test_script_label_colours_match_figure_light_and_dark():
    import matplotlib.colors as mc
    p, nodes = _panel()
    for theme in ("light", "dark"):
        fig = p._render_export_figure(theme)
        inset = [c for a in fig.axes for c in a.child_axes][0]
        got = [mc.to_hex(t.get_color()) for t in inset.get_yticklabels()]
        want = [ap._heatmap_label_colors(theme)[t] for t in TIERS]
        assert got == want
        files = p._build_reproducible_bundle("Heatmap", nodes, [SID], {SID: "#3498e0"}, dark=(theme == "dark"))
        script = files["plot.R"].decode()
        for col in want:
            assert col in script
    # strip patches use the plain tier colours
    strip = [pt.get_facecolor() for pt in inset.patches]
    assert [mc.to_hex(c) for c in strip] == [ap._TIER_COLORS[t] for t in TIERS]


def test_script_has_viewer_features():
    p, nodes = _panel()
    s = p._build_reproducible_bundle("Heatmap", nodes, [SID], {SID: "#3498e0"})["plot.R"].decode()
    assert "angle = 35" in s and "big.mark" in s and "elide" in s and "ramp256" in s
    assert "facet_grid" in s and "space = \"free_x\"" in s
    assert '"#111111"' in s            # light ink = export theme fg
    assert re.search(r"fs <- 9\b", s)


def test_readme_lists_columns_and_provenance():
    p, nodes = _panel()
    r = p._build_reproducible_bundle("Heatmap", nodes, [SID], {SID: "#3498e0"})["README.txt"].decode()
    assert "Columns: taxon, taxid, rank, tier" in r and "taxon_color" in r
    assert "FINAL gated classification summary" in r


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not installed")
@pytest.mark.parametrize("dark", [False, True])
@pytest.mark.parametrize("strip", [True, False])
def test_rscript_runs(tmp_path, dark, strip):
    p, nodes = _panel(strip=strip)
    for name, blob in p._build_reproducible_bundle("Heatmap", nodes, [SID], {SID: "#3498e0"}, dark=dark).items():
        (tmp_path / name).write_bytes(blob)
    r = subprocess.run(["Rscript", "plot.R"], cwd=tmp_path, capture_output=True, text=True, timeout=180)
    assert r.returncode == 0, r.stderr[-500:]
    assert (tmp_path / "plot.png").stat().st_size > 5000
