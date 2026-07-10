"""Tests for fillet.progress — pipeline display helpers (BatchSamplesDisplay's
phase-detection heuristic in particular; PipelineDisplay's runtime-log writing
and stage lifecycle are covered incidentally through metagenome.py's own tests)."""
from __future__ import annotations

from pathlib import Path

from fillet.progress import BatchSamplesDisplay, hms, progress_bar


class TestHms:
    def test_formats_hours_minutes_seconds(self):
        assert hms(3661) == "01:01:01"

    def test_zero(self):
        assert hms(0) == "00:00:00"

    def test_negative_clamped_to_zero(self):
        assert hms(-5) == "00:00:00"


class TestProgressBar:
    def test_zero_total_shows_dashes(self):
        assert progress_bar(0, 0).endswith("---")

    def test_full_bar_at_completion(self):
        s = progress_bar(10, 10, width=10)
        assert "100.0%" in s
        assert "█" * 10 in s

    def test_partial_fraction(self):
        s = progress_bar(5, 10, width=10)
        assert " 50.0%" in s


class TestBatchSamplesDisplayPhaseDetection:
    """2026-07 audit finding: _phase()'s "alignment done -> now classifying"
    heuristic only ever checked a flat legacy MAF path (outdir/{sid}.last.maf)
    that no v0.9 pipeline run has ever written to -- the real path
    (_SampleDirs.maf_path in metagenome.py) nests it under
    RunData/{sid}/alignment/{sid}.last.maf. Confirmed real: made the live status
    grid (bmet's Phase 3 parallel align+classify display) perpetually show
    "aligning" for every active sample, even deep into classification, right up
    until it finished."""

    def _make_display(self):
        return BatchSamplesDisplay(total=1, n_slots=1, threads_per_slot=4, verbose=False)

    def test_v09_nested_maf_path_detected(self, tmp_path):
        disp = self._make_display()
        maf = tmp_path / "RunData" / "sample1" / "alignment" / "sample1.last.maf"
        maf.parent.mkdir(parents=True)
        maf.write_text("# real maf content\n")

        slot = {"sid": "sample1", "phase": "aligning", "outdir": str(tmp_path), "start_t": 0.0}
        assert disp._phase(slot) == "classifying"

    def test_still_aligning_when_no_maf_exists_yet(self, tmp_path):
        disp = self._make_display()
        slot = {"sid": "sample1", "phase": "aligning", "outdir": str(tmp_path), "start_t": 0.0}
        assert disp._phase(slot) == "aligning"

    def test_empty_maf_file_not_treated_as_done(self, tmp_path):
        """An empty (0-byte) MAF means the alignment step just created the file
        but hasn't written any real output yet -- must not report classifying."""
        disp = self._make_display()
        maf = tmp_path / "RunData" / "sample1" / "alignment" / "sample1.last.maf"
        maf.parent.mkdir(parents=True)
        maf.touch()

        slot = {"sid": "sample1", "phase": "aligning", "outdir": str(tmp_path), "start_t": 0.0}
        assert disp._phase(slot) == "aligning"

    def test_legacy_flat_path_still_supported_as_fallback(self, tmp_path):
        """Backward-compat: a pre-v0.9 flat-layout output should still be
        recognized, matching the established _find_existing() pattern used
        elsewhere in this codebase for the same kind of legacy path."""
        disp = self._make_display()
        maf = tmp_path / "sample1.last.maf"
        maf.write_text("# legacy flat maf\n")

        slot = {"sid": "sample1", "phase": "aligning", "outdir": str(tmp_path), "start_t": 0.0}
        assert disp._phase(slot) == "classifying"

    def test_non_aligning_phase_passed_through_unchanged(self, tmp_path):
        disp = self._make_display()
        slot = {"sid": "sample1", "phase": "queued", "outdir": str(tmp_path), "start_t": 0.0}
        assert disp._phase(slot) == "queued"

    def test_empty_slot_passed_through_unchanged(self, tmp_path):
        disp = self._make_display()
        slot = {"sid": None, "phase": "queued", "outdir": None, "start_t": 0.0}
        assert disp._phase(slot) == "queued"
