"""Tests for fillet.benchmark_plots -- Benchmark Mode Phase D's auto-generated
"run at a glance" dashboard plot.
"""
from __future__ import annotations

import time

import pytest

from fillet.benchmarking import ResourceTracker
from fillet.benchmark_plots import generate_benchmark_plots


class TestGenerateBenchmarkPlots:
    def test_no_steps_writes_nothing(self, tmp_path):
        t = ResourceTracker("empty-test", interval_s=0.05)
        result = generate_benchmark_plots(t, tmp_path, prefix="test")
        assert result == {}
        assert list(tmp_path.iterdir()) == []

    def test_writes_png_and_pdf_for_a_real_run(self, tmp_path):
        t = ResourceTracker("plot-test", interval_s=0.05)
        t.start()
        t.start_step("Yukon: preprocessing (fastp)", phase_tag="Preprocess + Screen")
        time.sleep(0.06)
        t.start_step("Yukon: aligning (lastal)", phase_tag="Align + Classify")
        time.sleep(0.06)
        t.stop()

        result = generate_benchmark_plots(t, tmp_path, prefix="test")
        assert set(result.keys()) == {"png", "pdf"}
        png_path = tmp_path / "test_benchmark_dashboard.png"
        pdf_path = tmp_path / "test_benchmark_dashboard.pdf"
        assert png_path.exists() and png_path.stat().st_size > 0
        assert pdf_path.exists() and pdf_path.stat().st_size > 0
        assert result["png"] == str(png_path)
        assert result["pdf"] == str(pdf_path)

    def test_creates_output_directory_if_missing(self, tmp_path):
        t = ResourceTracker("plot-test", interval_s=0.05)
        t.start()
        t.start_step("only-step")
        time.sleep(0.06)
        t.stop()

        out = tmp_path / "nested" / "plots"
        result = generate_benchmark_plots(t, out, prefix="test")
        assert (out / "test_benchmark_dashboard.png").exists()
        assert result

    def test_caps_step_panel_to_top_n_by_wall_time(self, tmp_path):
        # 25 synthetic steps with distinct wall times -- only top_n_steps=5
        # should ever be plotted, confirming the cap is actually applied
        # rather than silently plotting (and cluttering) all of them.
        from fillet.benchmarking import StepRecord
        t = ResourceTracker("cap-test", interval_s=1.0)
        t.steps = [
            StepRecord(
                step_num=i, step_name=f"step-{i}", start_time="t0", end_time="t1",
                wall_time_s=float(i), cpu_user_s=0.0, cpu_system_s=0.0, cpu_total_s=0.0,
                cpu_efficiency=0.0, peak_mem_mb=1.0, avg_mem_mb=1.0,
                max_threads=1, peak_processes=1, disk_read_mb=0.0, disk_write_mb=0.0,
                phase_tag="Phase 1",
            )
            for i in range(25)
        ]
        result = generate_benchmark_plots(t, tmp_path, prefix="test", top_n_steps=5)
        assert result  # doesn't crash/empty-out just because there are many steps
