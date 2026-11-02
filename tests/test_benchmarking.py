"""Tests for fillet.benchmarking -- Benchmark Mode's in-process
CPU/RAM/I/O/wall-time tracker (Phase A: core ResourceTracker + BenchMark-
schema-compatible CSV writer, ahead of pipeline wiring).
"""
from __future__ import annotations

import csv
import time
from pathlib import Path
from unittest.mock import patch

import pytest

from fillet.benchmarking import (
    CSV_COLUMNS, ResourceTracker, StepRecord, _cpu_model, _Sampler,
    finalize_benchmark_tracker,
)


class TestCsvColumnsSchemaCompatibility:
    """CSV_COLUMNS must match BenchMark's own reporter.py::CSV_COLUMNS
    verbatim (name AND order) -- BenchMark merge/its R plotting script read
    columns by name, but the header row itself is what a human/tool first
    checks for 'is this the same schema'."""

    def test_exact_column_list(self):
        assert CSV_COLUMNS == [
            "run_id", "session_name", "tool_name", "dataset", "run_date", "hostname",
            "cpu_model", "cpu_count_logical", "cpu_count_physical", "total_ram_gb",
            "step_num", "step_name", "start_time", "end_time", "wall_time_s",
            "cpu_user_s", "cpu_system_s", "cpu_total_s", "cpu_efficiency",
            "peak_mem_mb", "avg_mem_mb", "max_threads", "peak_processes",
            "disk_read_mb", "disk_write_mb", "is_summary", "notes",
        ]


class TestCpuModel:
    def test_never_raises_and_returns_nonempty_string(self):
        result = _cpu_model()
        assert isinstance(result, str)
        assert result  # never "" -- falls back to "unknown"


class TestResourceTrackerStepLifecycle:
    def test_start_step_increments_step_num(self):
        t = ResourceTracker("test-session", interval_s=0.05)
        t.start()
        t.start_step("step-one")
        assert t._step_num == 1
        t.start_step("step-two")
        assert t._step_num == 2
        t.stop()

    def test_start_step_auto_closes_previous_step(self):
        # No paired "end phase 1" event exists in batch.py/metagenome.py --
        # a new start_step() must implicitly close whatever was open.
        t = ResourceTracker("test-session", interval_s=0.05)
        t.start()
        t.start_step("step-one")
        time.sleep(0.15)
        t.start_step("step-two")  # implicitly ends step-one
        t.stop()  # implicitly ends step-two
        assert len(t.steps) == 2
        assert t.steps[0].step_name == "step-one"
        assert t.steps[1].step_name == "step-two"
        assert t.steps[0].wall_time_s > 0

    def test_stop_finalizes_an_open_step(self):
        t = ResourceTracker("test-session", interval_s=0.05)
        t.start()
        t.start_step("only-step")
        time.sleep(0.1)
        t.stop()
        assert len(t.steps) == 1
        assert t.steps[0].step_name == "only-step"
        assert t.steps[0].wall_time_s >= 0.05  # generous lower bound, avoids CI flakiness

    def test_end_step_with_no_open_step_returns_none(self):
        t = ResourceTracker("test-session", interval_s=0.05)
        t.start()
        assert t.end_step() is None
        t.stop()

    def test_no_steps_recorded_gives_none_total_row(self):
        t = ResourceTracker("test-session", interval_s=0.05)
        t.start()
        t.stop()
        assert t.steps == []
        assert t.total_row() is None

    def test_start_step_auto_starts_sampler_if_not_already_started(self):
        # Forgetting the explicit start() call must not crash/no-op silently.
        t = ResourceTracker("test-session", interval_s=0.05)
        t.start_step("step-one")
        time.sleep(0.1)
        t.stop()
        assert len(t.steps) == 1


class TestTotalRowAggregation:
    """Deterministic aggregation checks using directly-constructed
    StepRecords (bypasses timing-based start_step/end_step to avoid flaky
    real-clock assertions)."""

    def _tracker_with_synthetic_steps(self):
        t = ResourceTracker("synthetic", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="a", start_time="t0", end_time="t1",
                wall_time_s=10.0, cpu_user_s=4.0, cpu_system_s=1.0, cpu_total_s=5.0,
                cpu_efficiency=0.5, peak_mem_mb=100.0, avg_mem_mb=80.0,
                max_threads=4, peak_processes=3, disk_read_mb=1.0, disk_write_mb=2.0,
            ),
            StepRecord(
                step_num=2, step_name="b", start_time="t1", end_time="t2",
                wall_time_s=20.0, cpu_user_s=8.0, cpu_system_s=2.0, cpu_total_s=10.0,
                cpu_efficiency=0.5, peak_mem_mb=200.0, avg_mem_mb=150.0,
                max_threads=8, peak_processes=6, disk_read_mb=3.0, disk_write_mb=4.0,
            ),
        ]
        return t

    def test_total_row_sums_wall_and_cpu_time(self):
        t = self._tracker_with_synthetic_steps()
        total = t.total_row()
        assert total.step_num == 0
        assert total.step_name == "TOTAL"
        assert total.is_summary is True
        assert total.wall_time_s == pytest.approx(30.0)
        assert total.cpu_user_s == pytest.approx(12.0)
        assert total.cpu_system_s == pytest.approx(3.0)
        assert total.cpu_total_s == pytest.approx(15.0)

    def test_total_row_maxes_peak_mem_and_process_counts(self):
        t = self._tracker_with_synthetic_steps()
        total = t.total_row()
        assert total.peak_mem_mb == pytest.approx(200.0)
        assert total.max_threads == 8
        assert total.peak_processes == 6

    def test_total_row_sums_disk_io(self):
        t = self._tracker_with_synthetic_steps()
        total = t.total_row()
        assert total.disk_read_mb == pytest.approx(4.0)
        assert total.disk_write_mb == pytest.approx(6.0)

    def test_total_row_cpu_efficiency_recomputed_from_totals(self):
        t = self._tracker_with_synthetic_steps()
        total = t.total_row()
        assert total.cpu_efficiency == pytest.approx(15.0 / 30.0)

    def test_cpu_efficiency_recompute_actually_differs_from_naive_average(self):
        # 2026-07 adversarial-verification finding: the shared synthetic
        # fixture's two steps both happen to have cpu_efficiency=0.5, so a
        # naive mean-of-per-step-efficiencies bug would produce the exact
        # same 0.5 as the correct recompute-from-summed-totals -- the test
        # above could not actually tell the two implementations apart. This
        # uses steps with genuinely different per-step efficiencies so a
        # regression to naive averaging would be caught.
        t = ResourceTracker("discriminating-test", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="a", start_time="t0", end_time="t1",
                wall_time_s=10.0, cpu_user_s=4.0, cpu_system_s=1.0, cpu_total_s=5.0,
                cpu_efficiency=0.5, peak_mem_mb=1.0, avg_mem_mb=1.0,
                max_threads=1, peak_processes=1, disk_read_mb=0.0, disk_write_mb=0.0,
            ),
            StepRecord(
                step_num=2, step_name="b", start_time="t1", end_time="t2",
                wall_time_s=100.0, cpu_user_s=8.0, cpu_system_s=2.0, cpu_total_s=10.0,
                cpu_efficiency=0.1, peak_mem_mb=1.0, avg_mem_mb=1.0,
                max_threads=1, peak_processes=1, disk_read_mb=0.0, disk_write_mb=0.0,
            ),
        ]
        total = t.total_row()
        naive_average = (0.5 + 0.1) / 2  # == 0.3, the bug this guards against
        correct_recompute = 15.0 / 110.0  # == ~0.136, from summed totals
        assert total.cpu_efficiency == pytest.approx(correct_recompute)
        assert total.cpu_efficiency != pytest.approx(naive_average)

    def test_zero_wall_time_gives_zero_efficiency_not_zerodivision(self):
        t = ResourceTracker("edge-case", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="instant", start_time="t0", end_time="t0",
                wall_time_s=0.0, cpu_user_s=0.0, cpu_system_s=0.0, cpu_total_s=0.0,
                cpu_efficiency=0.0, peak_mem_mb=1.0, avg_mem_mb=1.0,
                max_threads=1, peak_processes=1, disk_read_mb=0.0, disk_write_mb=0.0,
            ),
        ]
        total = t.total_row()
        assert total.cpu_efficiency == 0.0

    def test_avg_mem_mb_is_wall_time_weighted_not_a_naive_mean_of_means(self):
        # 2026-07 adversarial-verification finding: `sum(avg_mem_mb) / len()`
        # ignores each step's duration -- a long, low-memory step and a
        # short, high-memory step contributed EQUALLY, badly overstating the
        # combined average. Repro: a 1000s step averaging 200 MB plus a 1s
        # step averaging 9000 MB. Naive mean-of-means = 4600 MB; the correct
        # time-weighted average is ~208.9 MB.
        t = ResourceTracker("weighted-avg-test", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="long-low-mem", start_time="t0", end_time="t1",
                wall_time_s=1000.0, cpu_user_s=0.0, cpu_system_s=0.0, cpu_total_s=0.0,
                cpu_efficiency=0.0, peak_mem_mb=200.0, avg_mem_mb=200.0,
                max_threads=1, peak_processes=1, disk_read_mb=0.0, disk_write_mb=0.0,
            ),
            StepRecord(
                step_num=2, step_name="short-high-mem", start_time="t1", end_time="t2",
                wall_time_s=1.0, cpu_user_s=0.0, cpu_system_s=0.0, cpu_total_s=0.0,
                cpu_efficiency=0.0, peak_mem_mb=9000.0, avg_mem_mb=9000.0,
                max_threads=1, peak_processes=1, disk_read_mb=0.0, disk_write_mb=0.0,
            ),
        ]
        total = t.total_row()
        naive_mean_of_means = (200.0 + 9000.0) / 2  # == 4600, the bug
        correct_weighted = (200.0 * 1000.0 + 9000.0 * 1.0) / 1001.0  # ~208.99
        assert total.avg_mem_mb == pytest.approx(correct_weighted, rel=1e-3)
        assert total.avg_mem_mb != pytest.approx(naive_mean_of_means, rel=0.1)

    def test_avg_mem_mb_falls_back_to_plain_mean_when_total_wall_time_is_zero(self):
        t = ResourceTracker("zero-wall-test", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="a", start_time="t0", end_time="t0",
                wall_time_s=0.0, cpu_user_s=0.0, cpu_system_s=0.0, cpu_total_s=0.0,
                cpu_efficiency=0.0, peak_mem_mb=10.0, avg_mem_mb=10.0,
                max_threads=1, peak_processes=1, disk_read_mb=0.0, disk_write_mb=0.0,
            ),
            StepRecord(
                step_num=2, step_name="b", start_time="t0", end_time="t0",
                wall_time_s=0.0, cpu_user_s=0.0, cpu_system_s=0.0, cpu_total_s=0.0,
                cpu_efficiency=0.0, peak_mem_mb=20.0, avg_mem_mb=20.0,
                max_threads=1, peak_processes=1, disk_read_mb=0.0, disk_write_mb=0.0,
            ),
        ]
        total = t.total_row()
        assert total.avg_mem_mb == pytest.approx(15.0)  # plain mean, no ZeroDivisionError


class TestWriteCsv:
    def test_header_matches_csv_columns_exactly(self, tmp_path):
        t = ResourceTracker("csv-test", tool_name="fillet", dataset="unit-test", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="a", start_time="t0", end_time="t1",
                wall_time_s=5.0, cpu_user_s=2.0, cpu_system_s=1.0, cpu_total_s=3.0,
                cpu_efficiency=0.6, peak_mem_mb=50.0, avg_mem_mb=40.0,
                max_threads=2, peak_processes=2, disk_read_mb=0.5, disk_write_mb=0.5,
            ),
        ]
        out = tmp_path / "bench.csv"
        t.write_csv(out)
        with open(out, newline="") as fh:
            reader = csv.reader(fh)
            header = next(reader)
        assert header == CSV_COLUMNS

    def test_writes_one_row_per_step_plus_total_row(self, tmp_path):
        t = ResourceTracker("csv-test", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="a", start_time="t0", end_time="t1",
                wall_time_s=5.0, cpu_user_s=2.0, cpu_system_s=1.0, cpu_total_s=3.0,
                cpu_efficiency=0.6, peak_mem_mb=50.0, avg_mem_mb=40.0,
                max_threads=2, peak_processes=2, disk_read_mb=0.5, disk_write_mb=0.5,
            ),
            StepRecord(
                step_num=2, step_name="b", start_time="t1", end_time="t2",
                wall_time_s=5.0, cpu_user_s=2.0, cpu_system_s=1.0, cpu_total_s=3.0,
                cpu_efficiency=0.6, peak_mem_mb=50.0, avg_mem_mb=40.0,
                max_threads=2, peak_processes=2, disk_read_mb=0.5, disk_write_mb=0.5,
            ),
        ]
        out = tmp_path / "bench.csv"
        t.write_csv(out)
        with open(out, newline="") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 3  # 2 steps + 1 TOTAL
        assert rows[-1]["step_name"] == "TOTAL"
        assert rows[-1]["is_summary"] == "True"
        assert rows[0]["is_summary"] == "False"

    def test_run_context_columns_constant_across_all_rows(self, tmp_path):
        t = ResourceTracker("csv-test", tool_name="fillet", dataset="my-dataset", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="a", start_time="t0", end_time="t1",
                wall_time_s=5.0, cpu_user_s=2.0, cpu_system_s=1.0, cpu_total_s=3.0,
                cpu_efficiency=0.6, peak_mem_mb=50.0, avg_mem_mb=40.0,
                max_threads=2, peak_processes=2, disk_read_mb=0.5, disk_write_mb=0.5,
            ),
        ]
        out = tmp_path / "bench.csv"
        t.write_csv(out)
        with open(out, newline="") as fh:
            rows = list(csv.DictReader(fh))
        for row in rows:
            assert row["tool_name"] == "fillet"
            assert row["dataset"] == "my-dataset"
            assert row["session_name"] == "csv-test"
            assert row["run_id"] == t.run_id

    def test_no_steps_writes_header_only_no_total_row(self, tmp_path):
        t = ResourceTracker("csv-test", interval_s=1.0)
        out = tmp_path / "bench.csv"
        t.write_csv(out)
        with open(out, newline="") as fh:
            rows = list(csv.DictReader(fh))
        assert rows == []

    def test_creates_parent_directories(self, tmp_path):
        t = ResourceTracker("csv-test", interval_s=1.0)
        out = tmp_path / "nested" / "dirs" / "bench.csv"
        t.write_csv(out)
        assert out.exists()


class TestRealTimingSmoke:
    """One end-to-end real-clock test (loose bounds, tolerant of CI jitter)
    to confirm the sampler thread + step lifecycle actually measure
    something plausible against a real running process, not just synthetic
    data structures."""

    def test_sleep_step_reports_plausible_wall_time(self):
        t = ResourceTracker("smoke-test", interval_s=0.05)
        t.start()
        t.start_step("sleep-step")
        time.sleep(0.2)
        t.stop()
        assert len(t.steps) == 1
        step = t.steps[0]
        # Generous bounds -- this is a real wall-clock measurement, not exact.
        assert 0.1 <= step.wall_time_s <= 3.0
        assert step.peak_mem_mb > 0
        assert step.max_threads >= 1
        assert step.peak_processes >= 1


class TestPhaseTagAndCondensedRows:
    """Phase C: condensed 3(-4)-phase merge -- every fine-grained step
    (Phase B's per-sample/per-substage granularity) rolls back up to its
    top-level phase via phase_tag, recovering a meaningful 'how long did
    Preprocess+Screen actually take' number."""

    def _tracker_with_synthetic_steps(self):
        t = ResourceTracker("condensed-test", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="Yukon: preprocessing (fastp)",
                start_time="t0", end_time="t1", wall_time_s=10.0,
                cpu_user_s=4.0, cpu_system_s=1.0, cpu_total_s=5.0, cpu_efficiency=0.5,
                peak_mem_mb=100.0, avg_mem_mb=80.0, max_threads=4, peak_processes=3,
                disk_read_mb=1.0, disk_write_mb=2.0, phase_tag="Preprocess + Screen",
            ),
            StepRecord(
                step_num=2, step_name="Yukon: screening (krakenuniq)",
                start_time="t1", end_time="t2", wall_time_s=20.0,
                cpu_user_s=8.0, cpu_system_s=2.0, cpu_total_s=10.0, cpu_efficiency=0.5,
                peak_mem_mb=200.0, avg_mem_mb=150.0, max_threads=8, peak_processes=6,
                disk_read_mb=3.0, disk_write_mb=4.0, phase_tag="Preprocess + Screen",
            ),
            StepRecord(
                step_num=3, step_name="DB build: Building lastdb index ...",
                start_time="t2", end_time="t3", wall_time_s=30.0,
                cpu_user_s=12.0, cpu_system_s=3.0, cpu_total_s=15.0, cpu_efficiency=0.5,
                peak_mem_mb=300.0, avg_mem_mb=250.0, max_threads=12, peak_processes=2,
                disk_read_mb=5.0, disk_write_mb=6.0, phase_tag="Build shared LAST DB",
            ),
        ]
        return t

    def test_condensed_rows_group_by_phase_tag(self):
        t = self._tracker_with_synthetic_steps()
        rows = t.condensed_phase_rows()
        assert [r.step_name for r in rows] == ["Preprocess + Screen", "Build shared LAST DB"]

    def test_condensed_row_sums_wall_and_cpu_time_within_a_phase(self):
        t = self._tracker_with_synthetic_steps()
        rows = t.condensed_phase_rows()
        preprocess = rows[0]
        assert preprocess.wall_time_s == pytest.approx(30.0)  # 10 + 20
        assert preprocess.cpu_total_s == pytest.approx(15.0)  # 5 + 10

    def test_condensed_rows_are_numbered_sequentially_not_from_original_step_num(self):
        t = self._tracker_with_synthetic_steps()
        rows = t.condensed_phase_rows()
        assert [r.step_num for r in rows] == [1, 2]

    def test_condensed_rows_empty_when_no_steps(self):
        t = ResourceTracker("empty-test", interval_s=1.0)
        assert t.condensed_phase_rows() == []

    def test_start_step_defaults_phase_tag_to_step_name(self):
        t = ResourceTracker("default-tag-test", interval_s=0.05)
        t.start()
        t.start_step("solo-step")  # no phase_tag given
        t.stop()
        assert t.steps[0].phase_tag == "solo-step"

    def test_start_step_uses_explicit_phase_tag_when_given(self):
        t = ResourceTracker("explicit-tag-test", interval_s=0.05)
        t.start()
        t.start_step("Yukon: aligning (lastal)", phase_tag="Align + Classify")
        t.stop()
        assert t.steps[0].phase_tag == "Align + Classify"

    def test_to_row_encodes_phase_tag_into_notes_not_a_new_csv_column(self):
        # Full per-step CSV must stay byte-for-byte BenchMark-schema-compatible
        # -- phase_tag rides in the existing `notes` column, not a new one.
        record = StepRecord(
            step_num=1, step_name="a", start_time="t0", end_time="t1",
            wall_time_s=1.0, cpu_user_s=0.0, cpu_system_s=0.0, cpu_total_s=0.0,
            cpu_efficiency=0.0, peak_mem_mb=0.0, avg_mem_mb=0.0,
            max_threads=0, peak_processes=0, disk_read_mb=0.0, disk_write_mb=0.0,
            phase_tag="Preprocess + Screen",
        )
        row = record.to_row()
        assert set(row.keys()) == set(CSV_COLUMNS) - {
            "run_id", "session_name", "tool_name", "dataset", "run_date",
            "hostname", "cpu_model", "cpu_count_logical", "cpu_count_physical",
            "total_ram_gb",
        }
        assert row["notes"] == "phase:Preprocess + Screen"

    def test_total_row_never_gets_a_phase_note(self):
        t = self._tracker_with_synthetic_steps()
        total = t.total_row()
        assert total.to_row()["notes"] == ""


class TestRunContext:
    def test_set_run_context_merges_not_replaces(self):
        t = ResourceTracker("ctx-test", interval_s=1.0)
        t.set_run_context(threads=100)
        t.set_run_context(n_samples=1)
        assert t.run_context == {"threads": 100, "n_samples": 1}

    def test_write_context_json_includes_host_spec_and_run_context(self, tmp_path):
        t = ResourceTracker("ctx-test", interval_s=1.0)
        t.set_run_context(threads=100, n_samples=1, ref_mode="organelles-prokaryotes")
        out = tmp_path / "ctx.json"
        t.write_context_json(out)
        import json
        payload = json.loads(out.read_text())
        assert payload["threads"] == 100
        assert payload["ref_mode"] == "organelles-prokaryotes"
        assert payload["hostname"] == t.hostname
        assert payload["cpu_count_logical"] == t.cpu_count_logical


class TestWriteSummaryCsv:
    def test_summary_csv_has_one_row_per_phase_plus_total(self, tmp_path):
        t = ResourceTracker("summary-test", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="a", start_time="t0", end_time="t1",
                wall_time_s=5.0, cpu_user_s=2.0, cpu_system_s=1.0, cpu_total_s=3.0,
                cpu_efficiency=0.6, peak_mem_mb=50.0, avg_mem_mb=40.0,
                max_threads=2, peak_processes=2, disk_read_mb=0.5, disk_write_mb=0.5,
                phase_tag="Phase 1",
            ),
            StepRecord(
                step_num=2, step_name="b", start_time="t1", end_time="t2",
                wall_time_s=5.0, cpu_user_s=2.0, cpu_system_s=1.0, cpu_total_s=3.0,
                cpu_efficiency=0.6, peak_mem_mb=50.0, avg_mem_mb=40.0,
                max_threads=2, peak_processes=2, disk_read_mb=0.5, disk_write_mb=0.5,
                phase_tag="Phase 2",
            ),
        ]
        out = tmp_path / "summary.csv"
        t.write_summary_csv(out)
        with open(out, newline="") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 3  # 2 phases + TOTAL
        assert [r["step_name"] for r in rows] == ["Phase 1", "Phase 2", "TOTAL"]

    def test_summary_csv_header_matches_full_csv_schema(self, tmp_path):
        t = ResourceTracker("summary-test", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="a", start_time="t0", end_time="t1",
                wall_time_s=5.0, cpu_user_s=2.0, cpu_system_s=1.0, cpu_total_s=3.0,
                cpu_efficiency=0.6, peak_mem_mb=50.0, avg_mem_mb=40.0,
                max_threads=2, peak_processes=2, disk_read_mb=0.5, disk_write_mb=0.5,
            ),
        ]
        out = tmp_path / "summary.csv"
        t.write_summary_csv(out)
        with open(out, newline="") as fh:
            header = next(csv.reader(fh))
        assert header == CSV_COLUMNS


class TestTerminalSummary:
    def test_no_steps_gives_a_clear_no_data_message(self):
        t = ResourceTracker("term-test", interval_s=1.0)
        assert "no --benchmark steps" in t.terminal_summary()

    def test_summary_includes_each_phase_and_a_total_line(self):
        t = ResourceTracker("term-test", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=1, step_name="a", start_time="t0", end_time="t1",
                wall_time_s=5.0, cpu_user_s=2.0, cpu_system_s=1.0, cpu_total_s=3.0,
                cpu_efficiency=0.6, peak_mem_mb=50.0, avg_mem_mb=40.0,
                max_threads=2, peak_processes=2, disk_read_mb=0.5, disk_write_mb=0.5,
                phase_tag="Preprocess + Screen",
            ),
        ]
        text = t.terminal_summary()
        assert "Preprocess + Screen" in text
        assert "TOTAL" in text


class _FakeProc:
    """Minimal stand-in for psutil.Process, just enough for _Sampler._poll_once()."""

    def __init__(self, pid, cpu_user, cpu_system, rss=0, threads=1,
                 io_read=0, io_write=0):
        self.pid = pid
        self._cpu_user = cpu_user
        self._cpu_system = cpu_system
        self._rss = rss
        self._threads = threads
        self._io_read = io_read
        self._io_write = io_write

    def oneshot(self):
        import contextlib
        return contextlib.nullcontext()

    def cpu_times(self):
        from collections import namedtuple
        return namedtuple("cpu_times", ["user", "system"])(self._cpu_user, self._cpu_system)

    def memory_info(self):
        from collections import namedtuple
        return namedtuple("memory_info", ["rss"])(self._rss)

    def num_threads(self):
        return self._threads

    def io_counters(self):
        from collections import namedtuple
        return namedtuple("io_counters", ["read_bytes", "write_bytes"])(self._io_read, self._io_write)

    def children(self, recursive=True):
        return []


class TestSamplerPidReuseDoesNotUncountWork:
    """2026-07 adversarial-verification finding: `cum_cpu_*_s` was computed
    as `sum(last-seen-value-per-pid)`, which is NOT actually monotonic --
    the OS can reuse a pid for an unrelated new process after the original
    exits, and a naive per-pid overwrite silently replaces the old (larger)
    value with the new process's smaller one, making the cumulative total
    visibly DECREASE. Fixed via a permanent closed-accumulator that absorbs
    a pid's last-known value before its dict entry is ever overwritten with
    a smaller one (or dropped because the pid vanished from a later poll)."""

    def _sampler_with_one_fake_child(self, pid, cpu_user, cpu_system):
        s = _Sampler.__new__(_Sampler)  # bypass __init__'s real _poll_once() seed
        s._root_pid = 1
        s._interval_s = 1.0
        import threading
        s._lock = threading.Lock()
        s._stop_evt = threading.Event()
        s._thread = None
        s.cum_cpu_user_s = 0.0
        s.cum_cpu_system_s = 0.0
        s.cum_disk_read_b = 0
        s.cum_disk_write_b = 0
        s._last_cpu = {}
        s._last_io = {}
        s._closed_cpu_user_s = 0.0
        s._closed_cpu_system_s = 0.0
        s._closed_disk_read_b = 0
        s._closed_disk_write_b = 0
        s.step_peak_rss_b = 0
        s.step_rss_sum_b = 0
        s.step_rss_n = 0
        s.step_max_threads = 0
        s.step_peak_processes = 0
        self._poll_with_child(s, pid, cpu_user, cpu_system)
        return s

    def _poll_with_child(self, sampler, pid, cpu_user, cpu_system):
        root = _FakeProc(1, 0.0, 0.0)
        root.children = lambda recursive=True: [_FakeProc(pid, cpu_user, cpu_system)]
        with patch("psutil.Process", return_value=root):
            sampler._poll_once()

    def test_cumulative_cpu_never_decreases_across_a_pid_reuse_event(self):
        sampler = self._sampler_with_one_fake_child(pid=500, cpu_user=30.0, cpu_system=20.0)
        assert sampler.cum_cpu_user_s == pytest.approx(30.0)
        assert sampler.cum_cpu_system_s == pytest.approx(20.0)
        before = sampler.cum_cpu_user_s + sampler.cum_cpu_system_s

        # Same pid, but now a smaller cpu_times() -- only possible via pid reuse
        # (a real process's own cpu_times() only grows over its lifetime).
        self._poll_with_child(sampler, pid=500, cpu_user=0.1, cpu_system=0.0)
        after = sampler.cum_cpu_user_s + sampler.cum_cpu_system_s

        assert after >= before, (
            f"cumulative CPU total decreased from {before} to {after} across a "
            "simulated pid-reuse event -- violates the documented monotonic invariant"
        )
        # The old process's full 50.0s must still be counted, plus the new one's 0.1s.
        assert after == pytest.approx(before + 0.1)

    def test_pid_that_disappears_entirely_is_folded_into_closed_not_lost(self):
        sampler = self._sampler_with_one_fake_child(pid=600, cpu_user=12.0, cpu_system=3.0)
        assert sampler.cum_cpu_user_s == pytest.approx(12.0)
        before = sampler.cum_cpu_user_s + sampler.cum_cpu_system_s

        # Next poll: the pid-600 process is gone, no children reported at all.
        root = _FakeProc(1, 0.0, 0.0)
        root.children = lambda recursive=True: []
        with patch("psutil.Process", return_value=root):
            sampler._poll_once()

        after = sampler.cum_cpu_user_s + sampler.cum_cpu_system_s
        assert after == pytest.approx(before)  # not lost, not double-counted
        assert 600 not in sampler._last_cpu  # pruned, bounding memory growth


class TestFinalizeBenchmarkTrackerDefaultLocation:
    """finalize_benchmark_tracker()'s default (no --benchmark-output) fallback
    location moved from a flat outdir/benchmark.csv to outdir/Benchmarks/
    benchmark.csv -- the batch-root litter this whole change targets."""

    def _tracker(self, name="bench-test"):
        t = ResourceTracker(name, interval_s=0.05)
        t.start()
        t.start_step("step-1")
        return t

    def test_default_writes_under_benchmarks_subdir(self, tmp_path):
        result = finalize_benchmark_tracker(self._tracker(), tmp_path, None, verbose=False)
        bench_dir = tmp_path / "Benchmarks"
        assert Path(result["benchmark_csv"]).parent == bench_dir
        assert Path(result["benchmark_summary_csv"]).parent == bench_dir
        assert Path(result["benchmark_context_json"]).parent == bench_dir
        assert (bench_dir / "benchmark.csv").exists()
        assert (bench_dir / "benchmark_summary.csv").exists()
        assert (bench_dir / "benchmark_context.json").exists()
        assert not (tmp_path / "benchmark.csv").exists()

    def test_explicit_benchmark_output_overrides_default(self, tmp_path):
        explicit = tmp_path / "custom_dir" / "mybench.csv"
        result = finalize_benchmark_tracker(self._tracker(), tmp_path, explicit, verbose=False)
        assert Path(result["benchmark_csv"]) == explicit
        assert explicit.exists()
        assert not (tmp_path / "Benchmarks").exists()

    def test_none_tracker_is_a_noop(self, tmp_path):
        result = finalize_benchmark_tracker(None, tmp_path, None, verbose=False)
        assert result == {"benchmark_csv": None, "benchmark_summary_csv": None, "benchmark_context_json": None}
        assert not (tmp_path / "Benchmarks").exists()
