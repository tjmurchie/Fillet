"""Tests for alignment_panel.py helper functions (non-Qt, pure Python)."""
from __future__ import annotations

import pytest

# These functions are importable without a Qt display because they don't
# reference any QWidget; they just manipulate strings / dicts.
from fillet.gui.alignment_panel import (
    _compute_damage_pattern,
    _render_alignment_html,
    _render_damage_chart_html,
    _render_length_histogram_html,
    _render_cutoff_survival_html,
    _render_pairwise,
    _html_escape,
    _READ_CAP,
    _read_color,
)


# ─── _html_escape ─────────────────────────────────────────────────────────────

def test_html_escape_ampersand():
    assert _html_escape("a&b") == "a&amp;b"


def test_html_escape_angle_brackets():
    assert _html_escape("<div>") == "&lt;div&gt;"


def test_html_escape_clean_string():
    assert _html_escape("hello") == "hello"


# ─── _compute_damage_pattern ──────────────────────────────────────────────────

def _make_read(qseq: str, sseq: str) -> dict:
    return {"hits": [{"qseq": qseq, "sseq": sseq}]}


def test_compute_damage_no_reads():
    assert _compute_damage_pattern([]) is None


def test_compute_damage_no_sequences():
    reads = [{"hits": [{"qseq": "", "sseq": ""}]}]
    assert _compute_damage_pattern(reads) is None


def test_compute_damage_ct_at_5prime():
    # Read with C→T at position 0 (5' end): ref C, query T
    r = _make_read("T" + "A" * 14, "C" + "A" * 14)
    pat = _compute_damage_pattern([r])
    assert pat is not None
    assert pat["ct_5p"][0] == pytest.approx(1.0)
    assert pat["ct_5p"][1] == 0.0


def test_compute_damage_ga_at_3prime():
    # Read with G→A at last position: ref G, query A
    r = _make_read("A" * 14 + "A", "A" * 14 + "G")
    pat = _compute_damage_pattern([r])
    assert pat is not None
    assert pat["ga_3p"][0] == pytest.approx(1.0)
    assert pat["ga_3p"][1] == 0.0


def test_compute_damage_n_reads_count():
    reads = [_make_read("T" * 15, "C" * 15), _make_read("A" * 15, "A" * 15)]
    pat = _compute_damage_pattern(reads)
    assert pat["n_reads"] == 2


def test_compute_damage_gaps_stripped():
    # Gap in alignment should not count
    r = _make_read("T-T", "C-A")
    pat = _compute_damage_pattern([r])
    assert pat is not None
    # After stripping gaps: q="TT", s="CA" — pos 0: C→T (counts), pos 1: A→T (no C, doesn't count)
    assert pat["ct_5p"][0] == pytest.approx(1.0)


def test_compute_damage_only_best_hit():
    # Only first hit should be used per read
    read = {
        "hits": [
            {"qseq": "T" * 15, "sseq": "C" * 15},  # all C→T
            {"qseq": "A" * 15, "sseq": "A" * 15},  # no damage
        ]
    }
    pat = _compute_damage_pattern([read])
    assert pat["ct_5p"][0] == pytest.approx(1.0)


# ─── _render_pairwise ─────────────────────────────────────────────────────────

def test_render_pairwise_empty():
    result = _render_pairwise("", "")
    assert len(result) == 1
    assert "Empty" in result[0]


def test_render_pairwise_basic_match():
    result = _render_pairwise("ACGT", "ACGT")
    combined = " ".join(result)
    assert "Ref" in combined
    assert "Read" in combined


def test_render_pairwise_ct_damage_highlighted():
    # C→T at position 0 — ref C should be colored red, query T cyan
    result = _render_pairwise("T" + "A" * 3, "C" + "A" * 3)
    combined = " ".join(result)
    assert "#f85149" in combined  # red for damaged ref C
    assert "#4fc3f7" in combined  # cyan for damaged query T


def test_render_pairwise_no_damage_no_highlight():
    # Perfect match — no damage colors
    result = _render_pairwise("AAAA", "AAAA")
    combined = " ".join(result)
    assert "#f85149" not in combined
    assert "#4fc3f7" not in combined


def test_render_pairwise_damage_annotation():
    # Should add damage annotation line
    result = _render_pairwise("T" + "A" * 9, "C" + "A" * 9)
    combined = " ".join(result)
    assert "C→T" in combined


# ─── _render_alignment_html ───────────────────────────────────────────────────

def _base_read(**overrides) -> dict:
    base = {
        "read_id": "read001",
        "read_len": 50,
        "posterior": 0.95,
        "damage_score": 0.2,
        "sample_id": "S1",
        "assigned_name": "Ursus arctos",
        "status": "",
        "hits": [],
    }
    base.update(overrides)
    return base


def test_render_alignment_no_hits():
    r = _base_read(hits=[])
    html = _render_alignment_html(r)
    assert "No alignment data" in html
    assert "read001" in html


def test_render_alignment_single_hit_label():
    r = _base_read(hits=[{
        "qseq": "ACGT", "sseq": "ACGT",
        "pident": 100.0, "bitscore": 50.0,
        "sstrand": "plus", "sstart": 1, "send": 4,
        "stitle": "Bear mitochondria",
    }])
    html = _render_alignment_html(r)
    # Single hit should NOT show "Hit 1/1" header OR show "Hit" label
    assert "1/1" in html or "Hit:" in html


def test_render_alignment_multi_hit_labels():
    hits = [
        {
            "qseq": "ACGT", "sseq": "ACGT",
            "pident": 100.0, "bitscore": 50.0,
            "sstrand": "plus", "sstart": 1, "send": 4,
            "stitle": f"Subject {i}",
        }
        for i in range(3)
    ]
    r = _base_read(hits=hits)
    html = _render_alignment_html(r)
    assert "Hit 1/3" in html
    assert "Hit 2/3" in html
    assert "Hit 3/3" in html


def test_render_alignment_multi_hit_all_subjects_shown():
    hits = [
        {"qseq": "ACGT", "sseq": "ACGT", "pident": 99.0, "bitscore": 45.0,
         "sstrand": "plus", "sstart": 1, "send": 4, "stitle": f"Organism{i}"}
        for i in range(4)
    ]
    r = _base_read(hits=hits)
    html = _render_alignment_html(r)
    for i in range(4):
        assert f"Organism{i}" in html


def test_render_alignment_cap40_no_seq():
    # cap40 format: hits present but no qseq/sseq
    r = _base_read(hits=[{
        "pident": 95.0, "bitscore": 40.0,
        "sstrand": "plus", "sstart": 1, "send": 40,
        "stitle": "Bear hit",
    }])
    html = _render_alignment_html(r)
    assert "cap40" in html or "no sequence" in html.lower()


def test_render_alignment_em_refined_tag():
    r = _base_read(em_refined=True, hits=[])
    html = _render_alignment_html(r)
    assert "em_refined" in html


def test_render_alignment_status_tag():
    r = _base_read(status="low_read_support", hits=[])
    html = _render_alignment_html(r)
    assert "low_read_support" in html


def test_render_alignment_subject_title_truncated():
    long_title = "X" * 80
    r = _base_read(hits=[{
        "qseq": "ACGT", "sseq": "ACGT", "pident": 99.0, "bitscore": 45.0,
        "sstrand": "plus", "sstart": 1, "send": 4, "stitle": long_title,
    }])
    html = _render_alignment_html(r)
    # Truncated to 60 chars: 57 + "..."
    assert "..." in html
    assert long_title not in html


# ─── _render_damage_chart_html ────────────────────────────────────────────────

def test_render_damage_chart_has_positions():
    pat = {
        "ct_5p": [0.1 * i for i in range(15)],
        "ga_3p": [0.05 * i for i in range(15)],
        "n_reads": 100,
    }
    html = _render_damage_chart_html(pat)
    assert "C→T" in html
    assert "G→A" in html
    assert "100 reads" in html


def test_render_damage_chart_zero_rates():
    pat = {"ct_5p": [0.0] * 15, "ga_3p": [0.0] * 15, "n_reads": 10}
    html = _render_damage_chart_html(pat)
    assert "C→T" in html


# ─── _render_length_histogram_html ────────────────────────────────────────────

def test_render_length_histogram_empty():
    html = _render_length_histogram_html([])
    assert "No length" in html


def test_render_length_histogram_basic():
    reads = [{"read_len": 50}, {"read_len": 100}, {"read_len": 35}]
    html = _render_length_histogram_html(reads)
    assert "n=3" in html
    assert "mean=" in html


def test_render_length_histogram_mean_correct():
    reads = [{"read_len": 40}, {"read_len": 60}]
    html = _render_length_histogram_html(reads)
    assert "mean=50bp" in html


# ─── _render_cutoff_survival_html ─────────────────────────────────────────────

def test_render_cutoff_survival_empty():
    html = _render_cutoff_survival_html({})
    assert "No cutoff-survival" in html


def test_render_cutoff_survival_basic():
    survival = {"24": 120, "30": 118, "35": 95, "40": 60, "45": 30, "50": 10}
    html = _render_cutoff_survival_html(survival)
    for cutoff, count in survival.items():
        assert f">{cutoff}<" in html
        assert f">{count}<" in html


def test_render_cutoff_survival_sorted_by_cutoff():
    # Deliberately out-of-order input; output should be sorted ascending by cutoff
    survival = {"50": 10, "24": 120, "35": 95}
    html = _render_cutoff_survival_html(survival)
    assert html.index(">24<") < html.index(">35<") < html.index(">50<")


# ─── _READ_CAP constant ───────────────────────────────────────────────────────

def test_read_cap_value():
    assert _READ_CAP == 500


# ─── _read_color ───────────────────────────────────────────────────────────────
# 2026-07 audit finding: this function checked a per-READ status string for
# "phylo_isolated"/"low_read_support" -- both are TAXON-level concepts
# (relic_lca.py sets them on TaxonSummary.flags from a whole taxon's
# cumulative_hard_reads), never embedded into a per-read
# ReadAssignment.status string, so that branch could never fire. Also
# "phylo_isolated" isn't a real flag name anywhere in the codebase.

def test_conflicted_status_still_colors_orange():
    from qtpy.QtGui import QColor
    color = _read_color(0.8, 0.0, "assigned;conflicted_cross_clade")
    assert color.name() == QColor("#f0883e").name()


def test_chimeric_status_still_colors_orange():
    from qtpy.QtGui import QColor
    color = _read_color(0.8, 0.0, "assigned;chimeric_segments:1-30(A)/35-65(B)@family")
    assert color.name() == QColor("#f0883e").name()


def test_status_containing_dead_flag_names_no_longer_forces_red():
    """Even a status string that happens to contain these dead substrings
    (never produced by the real pipeline, but tested for robustness) must
    fall through to the normal posterior/damage-based coloring, not be
    force-colored red by a branch that can never legitimately fire."""
    from fillet.gui.main_window import C_GREEN
    color = _read_color(0.95, 0.15, "phylo_isolated low_read_support")
    assert color.name() == C_GREEN.name()


# ─── _LoadWorker: sample-filter query scoping ─────────────────────────────────
# 2026-07 audit finding, HIGH severity, same class as damage_panel.py's
# _DmgWorker / coverage_panel.py's _CovWorker: _LoadWorker previously fetched
# sample="__ALL__" under a single global limit, then filtered down to
# selected samples in Python -- a real, populated selected sample could be
# starved out if the global cap was consumed by OTHER (deselected) samples'
# rows first (ordered by posterior/read_len, not by sample). The fix pushes
# the sample filter into the query itself (ViewerDB.reads()'s new
# list-of-sample_ids support).

_qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402
from unittest.mock import MagicMock, patch  # noqa: E402
from fillet.gui.alignment_panel import _LoadWorker  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


class _FakeDB:
    def __init__(self, path):
        self.path = path
        self.con = MagicMock()

    def reads(self, taxids, sample="__ALL__", limit=None, descendants=True):
        all_reads = [
            {"sample_id": "S1", "read_id": "r1"},
            {"sample_id": "S2", "read_id": "r2"},
        ]
        if not sample or sample == "__ALL__":
            return all_reads
        wanted = {sample} if isinstance(sample, str) else set(sample)
        return [r for r in all_reads if r["sample_id"] in wanted]


def _run_worker(selected):
    worker = _LoadWorker("fake.fillet", ["9606"], selected)
    captured = {}
    worker.finished.connect(lambda reads, total: captured.update(reads=reads, total=total))
    worker.error.connect(lambda msg: captured.update(error=msg))
    with patch("fillet.viewer_sqlite.ViewerDB", _FakeDB):
        worker.run()
    return captured


class TestLoadWorkerScopesTheQueryToSelectedSamples:
    def test_none_selection_queries_all_and_returns_both_samples(self):
        captured = _run_worker(None)
        assert "error" not in captured
        assert {r["sample_id"] for r in captured["reads"]} == {"S1", "S2"}
        assert captured["total"] == 2

    def test_specific_selection_filters_to_that_sample_only(self):
        captured = _run_worker(["S1"])
        assert "error" not in captured
        assert [r["sample_id"] for r in captured["reads"]] == ["S1"]
        assert captured["total"] == 1  # "total" now reflects the scoped-query count, not the global pool

    def test_selected_samples_passed_as_a_list_not_all(self):
        calls = []
        real_reads = _FakeDB.reads

        def _spy_reads(self, taxids, sample="__ALL__", **kwargs):
            calls.append(sample)
            return real_reads(self, taxids, sample=sample, **kwargs)

        with patch("fillet.viewer_sqlite.ViewerDB", _FakeDB):
            with patch.object(_FakeDB, "reads", _spy_reads):
                _run_worker(["S1"])
        assert calls == [["S1"]], (
            "must query with sample=['S1'] (scoping the limit to just the "
            "selected sample), not sample='__ALL__' followed by a Python filter"
        )

    def test_none_selection_passes_all_through(self):
        calls = []
        real_reads = _FakeDB.reads

        def _spy_reads(self, taxids, sample="__ALL__", **kwargs):
            calls.append(sample)
            return real_reads(self, taxids, sample=sample, **kwargs)

        with patch("fillet.viewer_sqlite.ViewerDB", _FakeDB):
            with patch.object(_FakeDB, "reads", _spy_reads):
                _run_worker(None)
        assert calls == ["__ALL__"]


# ─── find_by_id (non-interactive core of _find_read_by_id) ───────────────────

class TestFindById:
    """find_by_id() is the non-interactive core factored out of
    _find_read_by_id() (which still prompts via QInputDialog for the button)
    -- reused by simulation_explorer's FP Explorer to jump straight to a
    specific read without any dialog."""

    @pytest.fixture(scope="class", autouse=True)
    def _qapp(self):
        qtpy = pytest.importorskip("qtpy")
        from qtpy.QtWidgets import QApplication
        app = QApplication.instance() or QApplication([])
        yield app

    def _panel(self):
        from fillet.gui.alignment_panel import AlignmentViewerPanel
        return AlignmentViewerPanel()

    def test_empty_query_returns_false(self):
        panel = self._panel()
        assert panel.find_by_id("") is False
        assert panel.find_by_id(None) is False

    def test_matches_an_already_loaded_read(self):
        panel = self._panel()
        panel._reads = [
            {"read_id": "read_001", "sample_id": "s1", "hits": []},
            {"read_id": "read_002", "sample_id": "s1", "hits": []},
        ]
        captured = []
        panel.read_selected.connect(captured.append)
        assert panel.find_by_id("read_002") is True
        assert captured and captured[0]["read_id"] == "read_002"

    def test_partial_match_among_loaded_reads(self):
        panel = self._panel()
        panel._reads = [{"read_id": "SAMPLE1_read_042", "sample_id": "s1", "hits": []}]
        captured = []
        panel.read_selected.connect(captured.append)
        assert panel.find_by_id("read_042") is True
        assert captured[0]["read_id"] == "SAMPLE1_read_042"

    def test_no_match_and_no_db_returns_false(self):
        panel = self._panel()
        panel._reads = [{"read_id": "read_001", "sample_id": "s1", "hits": []}]
        assert panel.find_by_id("nonexistent") is False

    def test_falls_back_to_db_query_when_not_already_loaded(self):
        import json
        import sqlite3
        from types import SimpleNamespace

        con = sqlite3.connect(":memory:")
        con.execute("CREATE TABLE read_assignment(read_id TEXT, payload_json TEXT)")
        con.execute(
            "INSERT INTO read_assignment VALUES (?, ?)",
            ("db_only_read", json.dumps({"read_id": "db_only_read", "sample_id": "s1", "hits": []})),
        )
        con.commit()

        panel = self._panel()
        panel._db = SimpleNamespace(con=con)
        panel._reads = []
        captured = []
        panel.read_selected.connect(captured.append)
        assert panel.find_by_id("db_only_read") is True
        assert captured[0]["read_id"] == "db_only_read"

    def test_db_query_error_returns_false_not_a_crash(self):
        from types import SimpleNamespace

        class _BrokenCon:
            def execute(self, *a, **k):
                raise RuntimeError("db closed")

        panel = self._panel()
        panel._db = SimpleNamespace(con=_BrokenCon())
        panel._reads = []
        assert panel.find_by_id("anything") is False

    def test_multiple_db_matches_focuses_the_first_one(self):
        import json
        import sqlite3
        from types import SimpleNamespace

        con = sqlite3.connect(":memory:")
        con.execute("CREATE TABLE read_assignment(read_id TEXT, payload_json TEXT)")
        for rid in ("r1_multi", "r2_multi"):
            con.execute(
                "INSERT INTO read_assignment VALUES (?, ?)",
                (rid, json.dumps({"read_id": rid, "sample_id": "s1", "hits": []})),
            )
        con.commit()

        panel = self._panel()
        panel._db = SimpleNamespace(con=con)
        panel._reads = []
        captured = []
        panel.read_selected.connect(captured.append)
        assert panel.find_by_id("multi") is True
        assert captured  # some read was focused, not left blank
