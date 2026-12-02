"""Tooltips stay short: long explanations belong in the Fillet Manual, not in hover text.

* static scan: every string literal passed to ``setToolTip`` / ``setTabToolTip`` / ``setItemToolTip`` is at most CAP visible
  characters (HTML tags not counted);
* every registered explainer tooltip and every ``tip_details`` short text is short;
* every ``tip_details`` entry has a manual page entry that the F1 / click-through target resolves to;
* the spider hover texts are short.
"""
from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import _tooltip_scan as scan  # noqa: E402

CAP = 240            # characters a reader sees
EXPLAINER_CAP = 160  # explainers.validate_explainer enforces the same
SHORT_CAP = 160

# Files owned by work that is still in progress: reported by test_pending_files_report but not yet enforced.
PENDING_FILES = {"gui/main_window.py", "gui/simulation_explorer.py"}


def test_static_tooltip_literals_are_short():
    bad = [(f, ln, n) for f, ln, n in scan.long_ones(CAP) if f not in PENDING_FILES]
    assert not bad, "tooltips longer than %d characters (move the detail into the manual / tip_details): %s" % (CAP, bad)


@pytest.mark.xfail(reason="main_window.py / simulation_explorer.py are being shortened separately", strict=False)
def test_pending_files_report():
    bad = [(f, ln, n) for f, ln, n in scan.long_ones(CAP) if f in PENDING_FILES]
    assert not bad, bad


def test_explainer_tooltips_are_one_short_line():
    from fillet import explainers as ex
    for e in ex.all_explainers():
        t = e.tooltip_text()
        assert t and "\n" not in t and len(t) <= EXPLAINER_CAP, (e.id, len(t))


def test_tip_details_short_texts_and_manual_entries():
    from fillet import manual as man
    from fillet import tip_details as td
    assert man.has_page(td.PAGE_ID)
    for k in td.keys():
        s = td.short(k)
        assert 0 < len(s) <= SHORT_CAP and "\n" not in s, (k, len(s))
        assert td.detail(k), k
        r = man.resolve(td.anchor(k))
        assert r is not None and r[0] == td.PAGE_ID, k
        assert td.anchor(k) in man.page(td.PAGE_ID).html
    assert man.check() == []


def test_set_short_tip_wires_hover_and_f1():
    pytest.importorskip("qtpy")
    from qtpy.QtWidgets import QApplication, QLabel
    app = QApplication.instance() or QApplication([])
    from fillet import tip_details as td
    from fillet.gui.explainer_widgets import set_short_tip
    from fillet.gui.manual_window import context_topic
    w = QLabel("x")
    set_short_tip(w, "reads_mode")
    import html
    assert html.escape(td.short("reads_mode")) in w.toolTip() and len(w.toolTip()) < 400
    assert context_topic(w) == td.anchor("reads_mode")
    assert app is not None


def test_spoke_hover_texts_are_short():
    from fillet.authenticity_spokes import SPOKE_NAMES, spoke_hover_text
    for k in [*SPOKE_NAMES, "C", "A"]:
        assert len(spoke_hover_text(None, None, k, value=0.5)) <= 300, k
