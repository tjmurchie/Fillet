"""W25 regression tests (proposed home: tests/test_svg_fonts_and_damage_vector.py).

1. Every matplotlib SVG export must write a short font-family list (no Bitstream Vera / Geneva / Lucid / ...
   that Illustrator reports as 'unknown problem').
2. The real damage-plots PDF path is pure vector: no image XObjects, Type 42 fonts, no rasterized=True in source.
"""
from __future__ import annotations

import io
import os
import re
from pathlib import Path

import pytest

os.environ.setdefault("MPLBACKEND", "Agg")

BAD_FONTS = ("Bitstream Vera", "Computer Modern", "Geneva", "Lucid", "Avant Garde", "Lucida Grande", "Verdana")


def _svg_families(svg: str):
    fams = set(re.findall(r"font-family:\s*([^;\"]+)", svg))
    assert fams, "no font-family found; svg.fonttype=none not applied?"
    return fams


def test_svg_font_family_is_short_and_clean():
    import matplotlib
    import matplotlib.pyplot as plt
    from fillet.figure_export import apply_vector_defaults

    apply_vector_defaults()
    fig, ax = plt.subplots()
    ax.set_title("t")
    ax.set_xlabel("x")
    buf = io.StringIO()
    fig.savefig(buf, format="svg")
    plt.close(fig)
    for fam in _svg_families(buf.getvalue()):
        assert not any(b in fam for b in BAD_FONTS), fam
        assert fam.strip().startswith("'DejaVu Sans'"), fam
        assert fam.strip().endswith("sans-serif"), fam
        assert fam.count(",") <= 4, fam


def test_vector_rc_also_sets_clean_fonts():
    from fillet.figure_export import VECTOR_RC
    assert VECTOR_RC["font.sans-serif"][0] == "DejaVu Sans"
    assert len(VECTOR_RC["font.sans-serif"]) <= 4


def test_damage_plots_pdf_is_vector(tmp_path):
    fitz = pytest.importorskip("fitz")
    import json
    import random
    from fillet.relic_lca import ReadAssignment, TaxonSummary
    import fillet.damage_plots as dp

    random.seed(1)
    n, slen = 120, 16000
    reads = []
    for i in range(n):
        L = random.randint(35, 80)
        q = list("ACGT" * 30)[:L]
        s = q[:]
        if random.random() < 0.4:
            s[0], q[0] = "C", "T"
        st = random.randint(1, slen - L)
        reads.append(ReadAssignment(
            read_id=f"r{i}", sample_id="s1", assigned_taxid="9", assigned_name="", assigned_rank="species",
            posterior=0.9, entropy=0.1, status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
            best_hit_taxid="9", best_hit_name="", best_bitscore=100.0, best_pident=96.0, best_qcov=1.0,
            read_len=L, alignment_evidence_json=json.dumps([{"qseq": "".join(q), "sseq": "".join(s)}]),
            best_subject_id="NC_000001.1", best_sstart=st, best_send=st + L - 1, best_slen=slen))
    summ = [TaxonSummary(taxid="9", name="Bison bison", rank="species", sample_id="s1", direct_hard_reads=n,
                         cumulative_hard_reads=n, authenticity_tier=1, mean_pident=96.0)]
    out = dp.generate_damage_plots(reads, summ, tmp_path, prefix="t", write_png=False)
    pdf = out["pdf"][0]
    doc = fitz.open(pdf)
    assert len(doc) >= 2
    for page in doc:
        assert page.get_images(full=True) == [], "raster image in damage plots PDF"
    fonts = {f[2] for page in doc for f in page.get_fonts(full=True)}
    assert "Type3" not in fonts, fonts


def test_no_rasterized_artists_in_sources():
    import fillet
    root = Path(fillet.__file__).parent
    for p in list(root.glob("*.py")) + list(root.glob("gui/*.py")):
        if "_before_" in p.name or p.name == "figure_export.py":  # docstring mentions the phrase
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        assert not re.search(r"rasterized\s*=\s*True", txt), p
