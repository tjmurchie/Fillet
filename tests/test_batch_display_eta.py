"""Tests for the size-weighted, elapsed-aware batch ETA (fixes the 'frozen ETA'
between sample completions)."""

from fillet.batch_display import (
    _eta_seconds, _eta_str, _heuristic_eta_hours, _overall_remaining_str,
    _cpu_str, LiveBatchDisplay,
)


class TestEtaSeconds:
    def test_none_before_any_completion(self):
        # No finished work yet → not estimable ("warming up").
        assert _eta_seconds(phase_elapsed=30.0, weight_done=0.0, weight_total=4.0) is None

    def test_none_when_done(self):
        assert _eta_seconds(phase_elapsed=100.0, weight_done=4.0, weight_total=4.0) is None

    def test_none_when_no_total(self):
        assert _eta_seconds(phase_elapsed=10.0, weight_done=0.0, weight_total=0.0) is None

    def test_counts_down_as_current_item_runs(self):
        # 2 of 4 equal items done in 100s (rate 0.02 work/s). As the 3rd item runs,
        # the ETA must DECREASE, not sit frozen.
        eta0 = _eta_seconds(phase_elapsed=100.0, weight_done=2.0, weight_total=4.0, cur_item_elapsed=0.0)
        eta20 = _eta_seconds(phase_elapsed=120.0, weight_done=2.0, weight_total=4.0, cur_item_elapsed=20.0)
        eta40 = _eta_seconds(phase_elapsed=140.0, weight_done=2.0, weight_total=4.0, cur_item_elapsed=40.0)
        assert eta0 == 100.0
        assert eta20 == 80.0
        assert eta40 == 60.0
        assert eta0 > eta20 > eta40  # monotonic countdown

    def test_bigger_remaining_weight_gives_bigger_eta(self):
        # Same throughput, more remaining work → longer ETA (handles uneven samples).
        small = _eta_seconds(phase_elapsed=100.0, weight_done=100.0, weight_total=200.0)
        big = _eta_seconds(phase_elapsed=100.0, weight_done=100.0, weight_total=1000.0)
        assert big > small

    def test_weighting_reflects_size_not_count(self):
        # One small item done (weight 100) in 100s; a huge item (weight 900) remains.
        # A count-based estimate would say "1 item ≈ 100s"; the weighted one must be ~900s.
        eta = _eta_seconds(phase_elapsed=100.0, weight_done=100.0, weight_total=1000.0)
        assert eta == 900.0

    def test_never_negative(self):
        # Current item overran the average badly → clamp at 0, not negative.
        eta = _eta_seconds(phase_elapsed=1000.0, weight_done=2.0, weight_total=4.0, cur_item_elapsed=990.0)
        assert eta == 0.0


class TestEtaStr:
    def test_warming_up_before_completion(self):
        assert _eta_str(30.0, 0.0, 4.0) == "ETA: warming up..."

    def test_empty_when_done(self):
        assert _eta_str(100.0, 4.0, 4.0) == ""

    def test_shows_estimate(self):
        s = _eta_str(100.0, 2.0, 4.0, cur_item_elapsed=0.0)
        assert s.startswith("ETA: ~") and "warming" not in s

    def test_heuristic_range_replaces_warming_up_before_completion(self):
        s = _eta_str(30.0, 0.0, 4.0, heuristic_hours=(2.0, 10.0))
        assert "warming" not in s
        assert "2-10h" in s

    def test_real_throughput_overrides_heuristic_once_available(self):
        # Once an item has finished, the real weighted ETA wins even if a
        # heuristic range was also supplied.
        s = _eta_str(100.0, 2.0, 4.0, cur_item_elapsed=0.0, heuristic_hours=(2.0, 10.0))
        assert s.startswith("ETA: ~") and "rough estimate" not in s


class TestHeuristicEtaHours:
    def test_more_input_gives_longer_estimate(self):
        small_lo, small_hi = _heuristic_eta_hours(total_bytes=1e8, threads=100)
        big_lo, big_hi = _heuristic_eta_hours(total_bytes=1e11, threads=100)
        assert big_lo > small_lo
        assert big_hi > small_hi

    def test_low_bound_never_exceeds_high_bound(self):
        for total_bytes in (0.0, 1e6, 1e9, 1e12):
            for threads in (1, 16, 100, 400):
                lo, hi = _heuristic_eta_hours(total_bytes, threads)
                assert lo <= hi

    def test_more_threads_shrinks_estimate(self):
        lo_slow, hi_slow = _heuristic_eta_hours(total_bytes=1e10, threads=20)
        lo_fast, hi_fast = _heuristic_eta_hours(total_bytes=1e10, threads=200)
        assert lo_fast < lo_slow
        assert hi_fast < hi_slow

    def test_zero_bytes_still_returns_finite_positive_hours(self):
        # A batch with no readable input files (stat() failures) shouldn't blow up
        # or return a nonsensical estimate — just the flat DB-build-only floor.
        lo, hi = _heuristic_eta_hours(total_bytes=0.0, threads=100)
        assert 0.0 < lo <= hi < float("inf")

    def test_extreme_thread_counts_dont_blow_up(self):
        # Thread scaling is clamped, so absurd thread counts can't collapse the
        # estimate to ~0 or make a tiny thread count blow it up to infinity.
        lo_hi_threads, hi_hi_threads = _heuristic_eta_hours(total_bytes=1e10, threads=100_000)
        lo_lo_threads, hi_lo_threads = _heuristic_eta_hours(total_bytes=1e10, threads=1)
        assert lo_hi_threads > 0.0
        assert hi_lo_threads < float("inf")


class TestDisplayWeightAccounting:
    def test_weighted_phase_tracks_completed_size(self):
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp.set_sample_weights({"a": 100.0, "b": 300.0})
        disp.set_phase(1, 3, "Screen", n_samples=2)
        assert disp._weight_total == 400.0
        assert disp._weight_done == 0.0

        disp.sample_starting(1, "a")
        assert disp._active_weight == 100.0
        disp.sample_done("a", elapsed=10.0)
        assert disp._weight_done == 100.0
        assert disp._active_weight == 0.0

        disp.sample_starting(2, "b")
        assert disp._active_weight == 300.0
        disp.sample_done("b", elapsed=30.0)
        assert disp._weight_done == 400.0

    def test_unweighted_fallback_counts_items(self):
        disp = LiveBatchDisplay(n_samples=3, global_total=3, verbose=False)
        disp.set_phase(1, 1, "Full", n_samples=3)
        assert disp._weight_total == 3.0  # count-based fallback
        disp.sample_starting(1, "x")
        assert disp._active_weight == 1.0
        disp.sample_done("x", elapsed=5.0)
        assert disp._weight_done == 1.0

    def test_failed_sample_still_advances_weight(self):
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp.set_sample_weights({"a": 100.0, "b": 300.0})
        disp.set_phase(1, 3, "Screen", n_samples=2)
        disp.sample_starting(1, "a")
        disp.sample_failed("a")
        assert disp._weight_done == 100.0  # failed work still counts as "processed"
        assert disp._active_weight == 0.0

    def test_failed_sample_still_advances_global_done(self):
        # Regression: sample_failed() didn't increment _global_done (unlike
        # sample_done()), so "Total"/"Completed" got permanently stuck below
        # 100% for the rest of a batch after any single sample failure, even
        # once every sample had actually finished (successfully or not).
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp.set_phase(1, 1, "Screen", n_samples=2)
        assert disp._global_done == 0
        disp.sample_starting(1, "a")
        disp.sample_failed("a")
        assert disp._global_done == 1
        disp.sample_starting(2, "b")
        disp.sample_done("b", elapsed=5.0)
        assert disp._global_done == 2   # batch fully resolved -> reaches global_n

    def test_unlisted_sample_uses_mean_weight(self):
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp.set_sample_weights({"a": 100.0, "b": 300.0})  # mean 200
        disp.set_phase(1, 3, "Screen", n_samples=2)
        disp.sample_starting(1, "unlisted")
        assert disp._active_weight == 200.0  # mean, not zero

    def test_heuristic_eta_inputs_populate_and_feed_the_footer(self):
        disp = LiveBatchDisplay(n_samples=1, global_total=1, verbose=False)
        assert disp._heuristic_hours is None
        disp.set_heuristic_eta_inputs(total_bytes=1e9, threads=100)
        assert disp._heuristic_hours is not None
        lo, hi = disp._heuristic_hours
        assert 0.0 < lo <= hi
        disp.set_phase(1, 3, "Screen", n_samples=1)
        line = next(ln for ln in disp._build_footer_lines(160) if "Total" in ln)
        # The Total row shows the whole-batch "Overall" estimate, not the
        # current-phase-only wording ("rough estimate, refining...") -- that
        # phase-scoped text belongs on the Stage row (see TestStageVsTotalRowEtaScope).
        assert "Overall" in line and "(rough)" in line


class TestSampleDoneResumeSkipResolution:
    """Regression coverage for H8: batch.py's n_samples/global_total are
    always the FULL batch sample count, never filtered down to 'still
    pending' on a --resume run (see e.g. LiveBatchDisplay(n_samples, ...)
    and set_phase(..., n_samples=n_samples) in batch.py, both always passed
    the whole-batch count). A sample that a resume-skip branch resolves as
    'already complete' (from a PRIOR invocation) never goes through
    sample_starting() in THIS run -- there's no real work, hence no
    _active_weight set for it. sample_done() must still be usable as the
    'already-complete' resolution call for such a sample, correctly
    advancing both the count-based bars and the weighted-ETA bookkeeping, or
    the denominator (fixed, full-batch) can never be caught by the numerator
    (only ever incremented for samples this run actually touches), leaving
    the footer/ETA permanently stuck below 100% for the rest of an
    otherwise-successful run."""

    def test_resume_skipped_sample_reaches_full_completion_via_weight_override(self):
        # 3-sample batch; "b" was already completed by a prior invocation, so
        # this run's resume-skip branch never calls sample_starting("b") --
        # it has no real elapsed time or tracked active weight to report, but
        # DOES know b's own weight (from the same full-batch weights dict
        # passed to set_sample_weights()).
        disp = LiveBatchDisplay(n_samples=3, global_total=3, verbose=False)
        disp.set_sample_weights({"a": 100.0, "b": 300.0, "c": 200.0})
        disp.set_phase(1, 1, "Full", n_samples=3)
        assert disp._weight_total == 600.0

        disp.sample_done("b", elapsed=0.0, weight=300.0)
        assert disp._phase_done == 1
        assert disp._global_done == 1
        assert disp._weight_done == 300.0
        assert disp._active_weight == 0.0   # untouched by the override

        disp.sample_starting(1, "a")
        disp.sample_done("a", elapsed=10.0)
        disp.sample_starting(3, "c")
        disp.sample_done("c", elapsed=20.0)

        # Numerator fully catches the (full-batch, unfiltered-by-resume)
        # denominator -- the footer reaches 100%, not stuck below it.
        assert disp._phase_done == 3
        assert disp._global_done == disp._global_n == 3
        # Weight bookkeeping also fully resolved -- the phase ETA correctly
        # reports "done" rather than perpetually claiming time remains for
        # work that was actually already complete before this run started.
        assert disp._weight_done == disp._weight_total == 600.0
        stage_line = next(l for l in disp._build_footer_lines(160) if "Stage" in l)
        assert "3/3" in stage_line
        assert "ETA:" not in stage_line

    def test_weight_override_does_not_disturb_active_weight_of_a_concurrently_tracked_sample(self):
        # A resume-skip resolution call for one lib_id must not clobber the
        # bookkeeping of a genuinely in-progress sample being tracked
        # separately.
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp.set_sample_weights({"a": 100.0, "b": 300.0})
        disp.set_phase(1, 1, "Full", n_samples=2)
        disp.sample_starting(1, "a")
        assert disp._active_weight == 100.0
        disp.sample_done("b", elapsed=0.0, weight=300.0)   # resolve "b" (already complete)
        assert disp._active_weight == 100.0   # "a" still active, untouched
        disp.sample_done("a", elapsed=5.0)
        assert disp._weight_done == 400.0
        assert disp._global_done == 2


class TestStageIndexMatchesLog:
    """The footer 'Stage' row must show the 1-indexed sample being worked on
    (matching the scrolling log's '[idx/n]'), not the completed count — otherwise
    it reads one behind (footer '3/6' while the log says '[4/6] screening')."""

    def _stage_line(self, disp):
        for ln in disp._build_footer_lines(120):
            if "Stage" in ln:
                return ln
        return ""

    def test_stage_shows_current_sample_while_active(self):
        disp = LiveBatchDisplay(n_samples=6, global_total=12, verbose=False)
        disp.set_phase(1, 3, "Screen", n_samples=6)
        # 3 samples completed, now working on the 4th.
        for i in range(1, 4):
            disp.sample_starting(i, f"s{i}")
            disp.sample_done(f"s{i}", elapsed=10.0)
        disp.sample_starting(4, "s4")
        assert disp._phase_done == 3           # 3 actually completed
        assert disp._active_idx == 4
        assert "4/6" in self._stage_line(disp)  # footer matches the log's "[4/6]"

    def test_stage_shows_completed_between_samples(self):
        disp = LiveBatchDisplay(n_samples=6, global_total=12, verbose=False)
        disp.set_phase(1, 3, "Screen", n_samples=6)
        for i in range(1, 4):
            disp.sample_starting(i, f"s{i}")
            disp.sample_done(f"s{i}", elapsed=10.0)
        # No sample active (between completions) → show the completed count.
        assert "3/6" in self._stage_line(disp)

    def test_stage_zero_before_first_sample(self):
        disp = LiveBatchDisplay(n_samples=6, global_total=12, verbose=False)
        disp.set_phase(1, 3, "Screen", n_samples=6)
        assert "0/6" in self._stage_line(disp)


class TestCompletedLineFits:
    """The 'Completed: …' checklist must pack only COMPLETE entries that fit before
    the right-side wave panel — never cut an entry mid-text (the reported overwrite)."""

    def test_empty_recent_shows_count_only(self):
        from fillet.batch_display import _completed_line
        assert _completed_line("  Completed: 0/6", [], avail=200) == "  Completed: 0/6"

    def test_wide_fits_all_entries_complete(self):
        from fillet.batch_display import _completed_line
        recent = [("s1", "10s"), ("s2", "20s"), ("s3", "30s")]
        line = _completed_line("  Completed: 3/12", recent, avail=200)
        for lid, right in recent:
            assert f"✓ {lid}  {right}" in line   # every entry present in full
        assert len(line) <= 200                   # never exceeds available width

    def test_tight_width_prefers_newest_and_never_cuts(self):
        count_str = "  Completed: 1/6"
        recent = [("old", "1s"), ("mid", "2s"), ("new", "3s")]
        from fillet.batch_display import _completed_line
        prefix = count_str + "   ─   "
        avail = len(prefix) + len("✓ new  3s")    # room for exactly one (the newest)
        line = _completed_line(count_str, recent, avail)
        assert "✓ new  3s" in line
        assert "mid" not in line and "old" not in line
        assert len(line) <= avail

    def test_no_entry_fits_falls_back_to_count(self):
        from fillet.batch_display import _completed_line
        recent = [("some_long_library_name", "12m34s")]
        line = _completed_line("  Completed: 5/6", recent, avail=20)  # too small for any entry
        assert line == "  Completed: 5/6"

    def test_footer_row6_stays_left_of_wave(self):
        # End-to-end: with a wave panel present, the visible checklist text must not
        # run past (terminal_width - wave_width).
        from fillet.batch_display import LiveBatchDisplay, _WAVE_W
        disp = LiveBatchDisplay(n_samples=6, global_total=12, verbose=False)
        disp.set_phase(1, 3, "Screen", n_samples=6)
        for i in range(1, 5):
            disp.sample_starting(i, f"garg_sample_{i}")
            disp.sample_done(f"garg_sample_{i}", elapsed=90.0 + i, reads=200000, taxa=150)
        w = 160
        row = next(ln for ln in disp._build_footer_lines(w) if "Completed:" in ln)
        # Strip ANSI (the wave panel) then check the plain-text checklist ends before
        # the wave column (w - _WAVE_W).
        import re
        left = re.split(r"\033\[", row, maxsplit=1)[0].rstrip()
        assert len(left) <= (w - _WAVE_W)


class TestDbBuildProgress:
    """The DB-build footer shows a LIVE byte/throughput readout of the active
    substage (extraction / lastdb / barcode) so the row moves instead of sitting
    frozen at 0%/33% for tens of minutes."""

    def _db_disp(self):
        from fillet.batch_display import LiveBatchDisplay
        d = LiveBatchDisplay(2, global_total=2, verbose=False)
        d.set_phase(2, 3, "Build shared LAST DB", n_samples=0)
        return d

    def test_watched_bytes_sums_existing_files(self, tmp_path):
        a = tmp_path / "a"; a.write_bytes(b"x" * 1000)
        b = tmp_path / "b"; b.write_bytes(b"y" * 2000)
        d = self._db_disp()
        d.set_db_substage("Extracting", [str(a), str(b), str(tmp_path / "missing")])
        assert d._db_watched_bytes() == 3000     # missing file contributes 0, no crash

    def test_substage_sets_label_and_watch(self, tmp_path):
        a = tmp_path / "a"; a.write_bytes(b"x" * 10)
        d = self._db_disp()
        d.set_db_substage("Building lastdb index", [str(a)])
        assert d._db_substage == "Building lastdb index"
        assert d._db_watch == [str(a)]

    def test_footer_shows_live_bytes(self, tmp_path):
        import re
        f = tmp_path / "batch_shared.combined.tmp"; f.write_bytes(b"x" * (5 * 1024 * 1024))
        d = self._db_disp()
        d.set_db_substage("Extracting NT sequences", [str(f)])
        line = next(l for l in d._build_footer_lines(120) if "DB Build" in l)
        assert "GB" in re.sub(r"\033\[[0-9;]*m", "", line)

    def test_rate_computed_from_growth(self, tmp_path):
        import time
        f = tmp_path / "grow"; f.write_bytes(b"x" * (1024 * 1024))
        d = self._db_disp()
        d.set_db_substage("Extracting", [str(f)])
        f.write_bytes(b"x" * (21 * 1024 * 1024))          # grew ~20 MB
        d._db_rate_t = time.time() - 2.0                   # pretend 2 s elapsed
        d._db_rate_bytes = 1024 * 1024
        d._sample_db_rate()
        assert d._db_rate_bps > 0                          # throughput registered

    def test_phase_change_clears_watch(self, tmp_path):
        a = tmp_path / "a"; a.write_bytes(b"x" * 10)
        d = self._db_disp()
        d.set_db_substage("Extracting", [str(a)])
        assert d._db_watch
        d.set_phase(3, 3, "Align + Classify", n_samples=6)
        assert d._db_watch == [] and d._db_rate_bps == 0.0

    def test_default_total_is_three(self):
        # Backward-compatible default when no caller passes total= (matches the
        # 3 always-present substages: extract, lastdb, barcode).
        d = self._db_disp()
        assert d._db_steps_total == 3

    def test_dynamic_total_reflected_in_footer(self):
        # Regression: total was hardcoded to 3, so a build with a 4th real
        # substage (UniqWeight enabled) hit "100%" a full step early (right as
        # barcode building STARTED) and sat there through the rest of the work.
        d = self._db_disp()
        d.set_db_substage("Extracting NT sequences", total=4)
        assert d._db_steps_total == 4
        d.set_db_substage("Building lastdb index ...")
        d.set_db_substage("Building UniqWeight index ...")
        line = next(l for l in d._build_footer_lines(120) if "DB Build" in l)
        assert "step 3/4" in line   # NOT "3/3" (100%) -- one real step still ahead
        d.set_db_substage("Building barcode index ...")
        line = next(l for l in d._build_footer_lines(120) if "DB Build" in l)
        assert "step 4/4" in line

    def test_total_reset_on_phase_change(self):
        d = self._db_disp()
        d.set_db_substage("Extracting", total=4)
        assert d._db_steps_total == 4
        d.set_phase(2, 3, "Build shared LAST DB (next sample batch)", n_samples=0)
        assert d._db_steps_total == 3   # back to the default, not stuck at 4

    def test_steps_done_never_exceeds_total_in_bar(self):
        # A trailing/extra substage_cb call beyond the declared total (e.g. a
        # stray announcement) must clamp, not show "5/4" or wrap the bar past 100%.
        d = self._db_disp()
        d.set_db_substage("a", total=2)
        d.set_db_substage("b")
        d.set_db_substage("c")   # 3rd call, but total was declared as 2
        line = next(l for l in d._build_footer_lines(120) if "DB Build" in l)
        assert "step 2/2" in line


class TestOverallRemainingStr:
    """The 'Total' row must show a WHOLE-BATCH remaining estimate, not the
    current-phase-only throughput ETA — a phase-scoped figure says nothing about
    the (usually much slower) phases that haven't started yet."""

    def test_none_heuristic_gives_empty_string(self):
        assert _overall_remaining_str(None, global_elapsed_seconds=100.0) == ""

    def test_before_low_bound_shows_full_range(self):
        s = _overall_remaining_str((2.0, 10.0), global_elapsed_seconds=0.0)
        assert "1.9-10.0h" in s or "2.0-10.0h" in s  # allow for float formatting

    def test_between_low_and_high_collapses_to_upper_bound_only(self):
        # 4.5h elapsed, heuristic was 1.8-12.7h: past the optimistic case but
        # still comfortably inside the pessimistic one -- must NOT show a
        # negative or nonsensical low bound (this was the reported bug: a run
        # 4.5h in showing "ETA: ~30min" against an 8-more-phases-to-go count).
        s = _overall_remaining_str((1.8, 12.7), global_elapsed_seconds=4.5 * 3600)
        assert "-" not in s.split("~")[-1].split("h")[0]  # no "lo-hi" range left
        assert "8.2h" in s  # 12.7 - 4.5 = 8.2 remaining on the high bound

    def test_past_high_bound_says_so_without_negative_numbers(self):
        s = _overall_remaining_str((1.0, 2.0), global_elapsed_seconds=10 * 3600)
        assert "-" not in s or "past" in s.lower()
        assert "past" in s.lower()

    def test_empty_when_batch_actually_complete(self):
        # Regression (found in a second-pass review): a batch that finished
        # FASTER than even the heuristic's optimistic low bound must not keep
        # claiming "N hours remaining" once every sample is actually done --
        # global_done/global_n say the batch is finished, so this must defer
        # to that over the heuristic's own math.
        s = _overall_remaining_str((0.5, 6.0), global_elapsed_seconds=1.0,
                                    global_done=2, global_n=2)
        assert s == ""

    def test_shows_estimate_when_not_yet_complete(self):
        s = _overall_remaining_str((0.5, 6.0), global_elapsed_seconds=1.0,
                                    global_done=1, global_n=2)
        assert s != ""


class TestStageVsTotalRowEtaScope:
    """Regression test for the reported bug: the Total row (cross-phase 6/14
    progress) showed a phase-scoped ETA ('ETA: ~30min') that had no bearing on
    the un-started, much slower phases still ahead -- confusing next to a
    global count implying the whole batch was nearly done."""

    def test_stage_row_carries_the_phase_eta_not_total_row(self):
        d = LiveBatchDisplay(n_samples=2, global_total=4, verbose=False)
        d.set_sample_weights({"a": 100.0, "b": 100.0})
        d.set_phase(1, 3, "Screen", n_samples=2)
        d.sample_starting(1, "a")
        d.sample_done("a", elapsed=10.0)
        d.sample_starting(2, "b")
        lines = d._build_footer_lines(160)
        stage_line = next(l for l in lines if "Stage" in l)
        total_line = next(l for l in lines if "Total" in l)
        assert "ETA:" in stage_line
        assert "ETA:" not in total_line

    def test_total_row_shows_overall_not_phase_scoped_when_heuristic_set(self):
        d = LiveBatchDisplay(n_samples=2, global_total=4, verbose=False)
        d.set_sample_weights({"a": 100.0, "b": 100.0})
        d.set_heuristic_eta_inputs(total_bytes=1e9, threads=100)
        d.set_phase(1, 3, "Screen", n_samples=2)
        d.sample_starting(1, "a")
        d.sample_done("a", elapsed=10.0)
        lines = d._build_footer_lines(160)
        total_line = next(l for l in lines if "Total" in l)
        assert "Overall" in total_line

    def test_total_row_has_no_eta_claim_before_heuristic_set(self):
        # No heuristic inputs given (e.g. no readable sample files) -> the Total
        # row should simply omit the overall estimate, never show a bare
        # phase-scoped number mislabeled as if it covered the whole batch.
        d = LiveBatchDisplay(n_samples=2, global_total=4, verbose=False)
        d.set_sample_weights({"a": 100.0, "b": 100.0})
        d.set_phase(1, 3, "Screen", n_samples=2)
        d.sample_starting(1, "a")
        d.sample_done("a", elapsed=10.0)
        lines = d._build_footer_lines(160)
        total_line = next(l for l in lines if "Total" in l)
        assert "ETA:" not in total_line
        assert "Overall" not in total_line


class TestCpuStrOwnProcessTree:
    """CPU% must reflect Fillet's own subprocess tree, not
    psutil.cpu_percent()'s system-wide-across-all-cores average -- on a big
    shared box a fully-busy single-threaded child rounds to '0%' against e.g.
    128 cores, which reads as hung when it's actually working."""

    def test_first_call_primes_cache_without_crashing(self):
        cache = {}
        s = _cpu_str(cache)
        assert s.startswith("CPU ")
        # Our own pid (at minimum) should now be cached.
        import os
        assert os.getpid() in cache

    def test_second_call_returns_a_numeric_percentage(self):
        cache = {}
        _cpu_str(cache)               # primes
        s = _cpu_str(cache)            # real reading
        assert s.startswith("CPU ")
        pct_str = s[len("CPU "):-1]
        float(pct_str)                 # must parse as a number, no crash

    def test_dead_pid_is_evicted_from_cache(self):
        cache = {999_999_999: object()}   # a pid that can't be alive
        _cpu_str(cache)
        assert 999_999_999 not in cache

    def test_empty_cache_is_mutated_in_place_not_replaced(self):
        cache = {}
        _cpu_str(cache)
        assert len(cache) > 0   # the same dict object gained entries


class TestCpuStrScanTimeout:
    """Regression coverage for a real production incident (Phase 10, Patagonia
    project, 2026-07-15): psutil's Process.children(recursive=True) walks a
    system-wide /proc ppid map internally, and a single misbehaving process
    ANYWHERE on a shared multi-tenant box hung that scan indefinitely.
    _cpu_str() runs under LiveBatchDisplay's redraw lock, so the hang didn't
    just freeze the footer -- it held that lock hostage, which would have
    deadlocked the whole pipeline the next time the main thread needed it for
    a phase transition. These tests confirm the scan is now bounded by a
    timeout, reuses one persistent worker (no per-tick thread leak), and
    recovers once the underlying scan eventually completes."""

    def setup_method(self):
        # Module-level scan state persists by design (across real _bg_thread
        # ticks) -- reset it before each test so tests don't leak into each
        # other via shared globals.
        import fillet.batch_display as bd
        if bd._cpu_scan_executor is not None:
            bd._cpu_scan_executor.shutdown(wait=False, cancel_futures=False)
        bd._cpu_scan_executor = None
        bd._cpu_scan_future = None
        bd._cpu_scan_last_pids = set()

    teardown_method = setup_method

    def test_hung_scan_does_not_block_past_the_timeout(self, monkeypatch):
        import time
        import threading
        import fillet.batch_display as bd

        never_returns = threading.Event()

        def _hanging_scan(root_pid):
            never_returns.wait()   # blocks forever in this test (event never set)
            return {root_pid}

        monkeypatch.setattr(bd, "_scan_child_pids", _hanging_scan)
        monkeypatch.setattr(bd, "_CPU_SCAN_TIMEOUT_SEC", 0.2)

        try:
            t0 = time.monotonic()
            s = _cpu_str({})
            elapsed = time.monotonic() - t0

            assert s.startswith("CPU ")            # falls back gracefully, no crash
            assert elapsed < 2.0                    # bounded, not an indefinite hang
        finally:
            # Independent-audit finding (2026-07-15): this MUST run even if an
            # assertion above fails, not just on the happy path -- concurrent.
            # futures registers an atexit hook that unconditionally joins every
            # worker thread ever created by any ThreadPoolExecutor with no
            # timeout, so leaving this event unset on a failed assertion would
            # hang the entire pytest process at interpreter shutdown, not just
            # fail this one test.
            never_returns.set()

    def test_hung_scan_reuses_one_worker_not_one_per_tick(self, monkeypatch):
        """A permanently-stuck scan must not spawn a new background thread on
        every redraw tick (Fillet's real redraw loop calls this every ~2s for
        the life of a multi-day run -- one leaked thread for the whole hang is
        acceptable, thousands would not be)."""
        import threading
        import fillet.batch_display as bd

        never_returns = threading.Event()
        call_count = {"n": 0}

        def _hanging_scan(root_pid):
            call_count["n"] += 1
            never_returns.wait()
            return {root_pid}

        monkeypatch.setattr(bd, "_scan_child_pids", _hanging_scan)
        monkeypatch.setattr(bd, "_CPU_SCAN_TIMEOUT_SEC", 0.05)

        try:
            cache = {}
            for _ in range(5):
                _cpu_str(cache)

            assert call_count["n"] == 1   # only the first tick submitted a scan
        finally:
            # See the sibling test above -- must run even on assertion failure.
            never_returns.set()

    def test_recovers_once_the_hung_scan_finally_completes(self, monkeypatch):
        import threading
        import fillet.batch_display as bd

        gate = threading.Event()
        real_pid = __import__("os").getpid()
        fake_child_pid = real_pid + 1  # doesn't need to be a real process for this check

        def _gated_scan(root_pid):
            gate.wait()
            return {root_pid, fake_child_pid}

        monkeypatch.setattr(bd, "_scan_child_pids", _gated_scan)
        monkeypatch.setattr(bd, "_CPU_SCAN_TIMEOUT_SEC", 0.05)

        cache = {}
        _cpu_str(cache)          # times out immediately, scan still pending
        assert fake_child_pid not in cache

        gate.set()               # let the background scan finish
        import time
        # Poll briefly for the future to resolve rather than sleeping a fixed,
        # possibly-flaky duration.
        deadline = time.monotonic() + 2.0
        while bd._cpu_scan_future is not None and not bd._cpu_scan_future.done():
            if time.monotonic() > deadline:
                break
            time.sleep(0.01)

        _cpu_str(cache)          # this call should now observe the real result
        assert bd._cpu_scan_last_pids == {real_pid, fake_child_pid}

    def test_scan_raising_an_exception_falls_back_gracefully_not_blank(self, monkeypatch):
        """Independent-audit finding (2026-07-15): a scan that RAISES (rather
        than hangs) wasn't caught by the timeout's except clause, so it fell
        through to _cpu_str()'s own outer `except Exception: return ""` --
        blanking the CPU line for that tick entirely instead of degrading to
        the last-known pid set the way a timeout does."""
        import fillet.batch_display as bd

        def _raising_scan(root_pid):
            raise RuntimeError("simulated psutil failure")

        monkeypatch.setattr(bd, "_scan_child_pids", _raising_scan)
        monkeypatch.setattr(bd, "_CPU_SCAN_TIMEOUT_SEC", 1.0)

        s = _cpu_str({})
        assert s.startswith("CPU "), "must degrade gracefully, not return a blank string"

