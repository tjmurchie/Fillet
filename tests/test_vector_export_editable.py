"""Regression tests: every figure Fillet writes as PDF/SVG must be fully editable in Illustrator.

Rules (PDF): no Type 3 fonts, every font embedded, text extractable, zero raster images (whitelist = none).
Rules (SVG): real <text> elements, no <image>/data:image bitmaps.
Proposed home: tests/test_vector_export_editable.py
"""
from __future__ import annotations

import json
import os
import random
import re
import types

import pytest

import sqlite3  # noqa: F401  (load before PyMuPDF: fitz pulls in a libstdc++ that breaks a later sqlite3 import)

os.environ.setdefault("MPLBACKEND", "Agg")
fitz = pytest.importorskip("fitz")  # PyMuPDF (pypdf is not required)
np = pytest.importorskip("numpy")


def pdf_report(path):
    """Return dict(fonts=[(name, type, embedded)], images=int, nchars=int, pages=int)."""
    doc = fitz.open(str(path))
    fonts, imgs, nchars = set(), set(), 0
    for pg in doc:
        # full=True also walks form XObjects, so nested images/fonts are seen
        for f in pg.get_fonts(full=True):
            # (xref, ext, type, basefont, name, encoding); ext == "n/a" -> not embedded
            fonts.add((str(f[3]), str(f[2]), f[2] == "Type3" or f[1] != "n/a"))
        for im in pg.get_images(full=True):
            imgs.add(im[0])
        nchars += len((pg.get_text() or "").strip())
    n = len(doc)
    doc.close()
    return dict(fonts=sorted(fonts), images=len(imgs), nchars=nchars, pages=n)



def assert_editable_pdf(path, expect_text=True):
    rep = pdf_report(path)
    assert not [f for f in rep["fonts"] if f[1] == "Type3"], f"Type 3 fonts in {path}: {rep['fonts']}"
    assert all(f[2] for f in rep["fonts"]), f"unembedded fonts in {path}: {rep['fonts']}"
    assert rep["images"] == 0, f"{rep['images']} raster image(s) in {path}"
    if expect_text:
        assert rep["nchars"] > 0, f"no extractable text in {path} (text outlined?)"
    return rep


def assert_editable_svg(path):
    s = open(path, encoding="utf-8").read()
    assert "<text" in s, "SVG text is outlined (svg.fonttype != 'none')"
    assert not re.search(r"<image\b|data:image/", s), "bitmap embedded in SVG"


# ---------------------------------------------------------------- fixtures -------------------------------
def _damage_fixture(tmp_path):
    from fillet.relic_lca import ReadAssignment, TaxonSummary
    from fillet.damage_plots import generate_damage_plots
    random.seed(1)
    asg, sums = [], []
    for taxid, name in (("9", "Bison bison"), ("10", "Ursus arctos")):
        sums.append(TaxonSummary(taxid=taxid, name=name, rank="species", sample_id="s1", direct_hard_reads=50,
                                 cumulative_hard_reads=50, authenticity_tier=1, mean_pident=96.0))
        for i in range(50):
            L = random.randint(35, 80)
            q = "T" + "A" * (L - 1)
            s = "C" + "A" * (L - 1)
            st = random.randint(1, 15000)
            asg.append(ReadAssignment(
                read_id=f"{taxid}_{i}", sample_id="s1", assigned_taxid=taxid, assigned_name="", assigned_rank="species",
                posterior=0.9, entropy=0.1, status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
                best_hit_taxid=taxid, best_hit_name="", best_bitscore=100.0, best_pident=96.0, best_qcov=1.0,
                read_len=L, alignment_evidence_json=json.dumps([{"qseq": q, "sseq": s}]),
                best_subject_id="NC_1.1", best_sstart=st, best_send=st + L - 1, best_slen=16000))
    return generate_damage_plots(asg, sums, tmp_path, prefix="t", write_png=False)["pdf"][0]


def test_damage_plots_pdf_is_editable(tmp_path):
    """Spider/damage/coverage pages + both legend pages (incl. white-halo value labels)."""
    rep = assert_editable_pdf(_damage_fixture(tmp_path))
    assert rep["pages"] >= 3


def test_halo_labels_stay_real_text(tmp_path):
    """The spider value labels have a halo: matplotlib path effects would outline them (not text)."""
    import matplotlib.pyplot as plt
    from fillet.figure_export import add_text_halo, apply_vector_defaults
    apply_vector_defaults()
    fig, ax = plt.subplots()
    t = ax.text(0.5, 0.5, "0.85", fontweight="bold")
    add_text_halo(t, 2.0)
    p = tmp_path / "h.pdf"
    fig.savefig(p)
    _d = fitz.open(str(p))
    assert "0.85" in (_d[0].get_text() or "")
    assert_editable_pdf(p)


def test_plot_heatmap_pdf_and_svg_are_vector(tmp_path):
    from fillet import plot as P
    rows = [dict(sample_id=s, name=t, rank="species", cumulative_hard_reads=str(5 + i * 7 + j), direct_hard_reads="1",
                 taxid="1", authenticity_tier="1")
            for j, s in enumerate(("S1", "S2", "S3")) for i, t in enumerate(("A a", "B b", "C c", "D d"))]
    fig = P.heatmap(rows)           # imshow + colorbar are the two classic raster sources
    P.save_figure(fig, tmp_path / "h.pdf")
    P.save_figure(fig, tmp_path / "h.svg")
    assert_editable_pdf(tmp_path / "h.pdf")
    assert_editable_svg(tmp_path / "h.svg")


def test_benchmark_dashboard_pdf_is_editable(tmp_path):
    from fillet import benchmark_plots as BP
    S = types.SimpleNamespace
    steps = [S(step_name=f"s{i}", wall_time_s=10 + i, cpu_efficiency=0.5, peak_mem_mb=10 * i, disk_read_mb=1,
               disk_write_mb=1, cpu_total_s=5) for i in range(1, 6)]
    tr = S(steps=steps, session_name="t", condensed_phase_rows=lambda: steps[:3],
           total_row=lambda: S(wall_time_s=1, cpu_total_s=1, peak_mem_mb=1))
    assert_editable_pdf(BP.generate_benchmark_plots(tr, tmp_path)["pdf"])


def test_gui_damage_plot_svg_is_vector(tmp_path):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    qtw = pytest.importorskip("qtpy.QtWidgets")
    from qtpy.QtGui import QColor
    app = qtw.QApplication.instance() or qtw.QApplication([])  # noqa: F841
    from fillet.gui import damage_panel as D
    pl = D._DamagePlot()
    pl.resize(700, 220)
    pat = dict(total_reads=300, ct_5p=[0.4 * 0.7 ** i for i in range(25)], ga_3p=[0.3 * 0.7 ** i for i in range(25)],
               fld={k: 0.02 for k in range(30, 80)}, fld_mean=55.0, fld_mode=50)
    pl.set_data([("x", pat)], {"x": QColor("#e04040")})
    pl.render_to_svg(str(tmp_path / "d.svg"))
    assert_editable_svg(tmp_path / "d.svg")


def test_qt_scene_svg_has_text_no_bitmap(tmp_path):
    """Tree / coverage / Krona exports all go through main_window._render_scene_to_svg."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    qtw = pytest.importorskip("qtpy.QtWidgets")
    from qtpy.QtCore import QRectF
    app = qtw.QApplication.instance() or qtw.QApplication([])  # noqa: F841
    from fillet.gui.main_window import _render_scene_to_svg
    sc = qtw.QGraphicsScene()
    sc.addText("Bison bison")
    sc.addRect(QRectF(0, 30, 50, 20))
    _render_scene_to_svg(sc, sc.itemsBoundingRect(), str(tmp_path / "s.svg"))
    assert_editable_svg(tmp_path / "s.svg")
