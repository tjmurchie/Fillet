"""W69: overview-PDF x-metric option (default = Coverage spoke, footnote names the metric) and the Coverage tab
'Cov. score (loaded reads)' relabel (formulas unchanged)."""
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(__file__))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from fillet import auth_plots as ap                                                   # noqa: E402
from test_w62_auth_plots import synth_points, _assert_editable_pdf                     # noqa: E402


def test_resolve_xmetric_aliases_and_default():
    assert ap.resolve_xmetric(None) == "coverage_spoke"
    assert ap.resolve_xmetric("spoke") == "coverage_spoke"
    assert ap.resolve_xmetric("breadth") == "breadth"
    assert ap.resolve_xmetric("bins") == "bin_evenness"
    assert ap.resolve_xmetric("obs-exp") == "breadth_ratio"
    assert ap.resolve_xmetric("depth") == "depth"
    assert ap.resolve_xmetric("breadth_ratio") == "breadth_ratio"
    with pytest.raises(ValueError):
        ap.resolve_xmetric("nonsense")


@pytest.mark.parametrize("alias,needle", [("spoke", "Coverage spoke"), ("breadth", "breadth"),
                                          ("obs-exp", "observed / expected"), ("depth", "mean depth")])
def test_overview_pdf_footnote_names_metric_and_stays_editable(tmp_path, alias, needle):
    fitz = pytest.importorskip("fitz")
    out = tmp_path / f"{alias}.pdf"
    ap.write_auth_overview_pdf(synth_points(120), str(out), title="demo", x_metric=alias)
    _assert_editable_pdf(out)
    doc = fitz.open(str(out))
    text = "\n".join(pg.get_text() for pg in doc)
    doc.close()
    assert "Damage plot x = " in text.replace("\n", " ") or "Damage plot" in text
    assert needle.lower() in text.lower()


def test_default_overview_uses_spoke_not_breadth(tmp_path):
    fitz = pytest.importorskip("fitz")
    out = tmp_path / "d.pdf"
    ap.write_auth_overview_pdf(synth_points(120), str(out))
    doc = fitz.open(str(out))
    page1 = doc[0].get_text().replace("\n", " ")
    doc.close()
    assert "Coverage spoke" in page1
    assert "x = breadth" not in page1


def test_cli_x_metric_option(tmp_path):
    pytest.importorskip("fitz")
    from fillet import cli
    from test_w62_auth_plots import _make_fillet
    fp = tmp_path / "lib.fillet"
    _make_fillet(fp)
    out = tmp_path / "o.pdf"
    rc = cli.main(["auth-overview", str(fp), "--out", str(out), "--x-metric", "breadth"])
    assert rc in (0, None) and out.exists()
    with pytest.raises(SystemExit):
        cli.main(["auth-overview", str(fp), "--x-metric", "bogus"])


def test_run_end_hook_uses_default_spoke():
    from fillet import cli
    import inspect
    src = inspect.getsource(cli)
    i = src.index("W62: authenticity overview PDF")
    assert "x_metric" not in src[i:i + 1400]          # hook keeps the function default (spoke)
    assert ap.write_auth_overview_pdf.__defaults__ is not None
    import inspect as _i
    assert _i.signature(ap.write_auth_overview_pdf).parameters["x_metric"].default == "spoke"


# ---- Coverage tab badge ----
@pytest.fixture(scope="module")
def _qapp():
    pytest.importorskip("qtpy")
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    yield app



def _cov(n=5, frac=1.0):
    from test_coverage_panel import _make_subject
    subs = [_make_subject(f"s{i}", n_reads=n, breadth_frac=frac) for i in range(3)]
    return {"subjects": subs, "all_subjects": subs, "total_reads": 3 * n}


def test_badge_label_and_tooltip_without_spoke(_qapp):
    pytest.importorskip("qtpy")
    from fillet.gui.coverage_panel import CoveragePanel
    p = CoveragePanel()
    p._taxon_name = "T"
    p._node_metrics = {}
    p._on_loaded(_cov())
    t = p._score_badge.text()
    assert t.startswith("Cov. score ") and t.endswith("(loaded reads)") and "spoke" not in t
    tip = p._score_badge.toolTip()
    assert "not the RELIC Coverage spoke" in tip.replace("NOT", "not")
    assert "depends on how many reads are loaded" in tip
    assert "RELIC Coverage spoke 0." not in tip


def test_badge_shows_spoke_beside_it_when_available(_qapp):
    pytest.importorskip("qtpy")
    from fillet.gui.coverage_panel import CoveragePanel, _spoke_coverage_value
    m = {"best_reference_breadth": 0.0765, "mean_windows_per_ref": 5129.0, "coverage_gini": 0.929,
         "stack_concentration": 0.0005, "evidence_reads": 5470, "coverage_terms_available": True,
         "windows_ratio": 0.9756}
    v = _spoke_coverage_value(m)
    assert v is not None and abs(v - 0.745) < 0.02
    p = CoveragePanel()
    p._taxon_name = "T"
    p._node_metrics = m
    p._on_loaded(_cov())
    assert "RELIC Coverage spoke 0.7" in p._score_badge.text()
    assert "RELIC Coverage spoke 0.7" in p._score_badge.toolTip()


def test_spoke_value_none_without_metrics():
    from fillet.gui.coverage_panel import _spoke_coverage_value
    assert _spoke_coverage_value(None) is None
    assert _spoke_coverage_value({}) is None
    assert _spoke_coverage_value({"evidence_reads": 0}) is None


def test_explainer_describes_cov_score():
    from fillet import explainers
    e = explainers.get("coverage.plot")
    body = " ".join([e.short] + list(e.learn_more))
    assert "Cov. score" in body and "RELIC Coverage spoke" in body and "2,000" in body
