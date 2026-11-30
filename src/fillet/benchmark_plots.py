"""benchmark_plots — Benchmark Mode Phase D: auto-generated "run at a glance"
plots from a ResourceTracker's recorded steps.

One composite dashboard figure (5 panels): wall-time-per-step (top N by
duration, since Phase B's per-sample/per-substage granularity can produce many
rows), wall-time-per-phase (condensed), CPU efficiency per phase, peak memory
per phase, disk I/O per phase. Matplotlib only, no Qt dependency -- same
"static-file, no GUI needed" precedent already established by damage_plots.py.

Called by: batch.py (run_batch_pipeline, gated by --benchmark; a plotting
failure must never abort the pipeline run itself -- see generate_benchmark_plots'
own try/except-free design note below)
Calls: fillet.benchmarking (ResourceTracker, StepRecord)
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict

from .benchmarking import ResourceTracker

_COL_WALL = "#3498e0"
_COL_CPU = "#50b840"
_COL_MEM = "#e08028"
_COL_READ = "#3498e0"
_COL_WRITE = "#c8a010"

DEFAULT_TOP_N_STEPS = 20


def _dark_style() -> dict:
    return {
        "figure.facecolor": "#131a28",
        "axes.facecolor": "#131a28",
        "axes.edgecolor": "#2c3a4a",
        "axes.labelcolor": "#e6edf3",
        "text.color": "#e6edf3",
        "xtick.color": "#7890a0",
        "ytick.color": "#7890a0",
        "grid.color": "#1e2a38",
        "font.size": 9,
    }


def generate_benchmark_plots(
    tracker: ResourceTracker,
    outdir: str | Path,
    prefix: str = "fillet",
    top_n_steps: int = DEFAULT_TOP_N_STEPS,
    export_theme: str = "light",
) -> Dict[str, str]:
    """Write a single composite dashboard PNG (+ PDF) summarizing a
    --benchmark run. Returns {} (writes nothing) if the tracker recorded no
    steps at all -- an empty/placeholder plot would be misleading, matching
    damage_plots.py's own "no data -> no file" convention.

    Deliberately does not catch exceptions itself -- the caller (batch.py)
    wraps this in its own try/except so a plotting failure (e.g. matplotlib
    misconfigured) can never abort an otherwise-successful pipeline run, the
    same convention already used for --no-damage-plots' own call site.
    """
    if not tracker.steps:
        return {}

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    phases = tracker.condensed_phase_rows()
    top_steps = sorted(tracker.steps, key=lambda s: -s.wall_time_s)[:top_n_steps]
    top_steps = list(reversed(top_steps))  # barh draws bottom-to-top

    from .figure_export import VECTOR_RC, apply_vector_defaults
    from .export_theme import THEMES, apply_export_theme, normalise_theme, rc_for
    apply_vector_defaults()
    export_theme = normalise_theme(export_theme)   # 'light' (white page, default) | 'dark' (navy)
    ink = THEMES[export_theme]["fg"]
    style = {**_dark_style(), **rc_for(export_theme), "font.size": 9} if export_theme == "light" else _dark_style()
    with plt.rc_context({**style, **VECTOR_RC}):
        fig, axes = plt.subplots(2, 3, figsize=(16, 9))
        ((ax_steps, ax_phase_wall, ax_phase_cpu), (ax_phase_mem, ax_phase_io, ax_blank)) = axes
        ax_blank.axis("off")

        # Panel 1: wall time per step (top N by duration)
        ax_steps.barh([s.step_name for s in top_steps], [s.wall_time_s for s in top_steps],
                      color=_COL_WALL)
        ax_steps.set_xlabel("Wall time (s)")
        ax_steps.set_title(f"Wall time per step (top {len(top_steps)})")
        ax_steps.tick_params(axis="y", labelsize=7)

        # Panel 2: wall time per phase (condensed)
        ax_phase_wall.bar([p.step_name for p in phases], [p.wall_time_s for p in phases],
                           color=_COL_WALL)
        ax_phase_wall.set_ylabel("Wall time (s)")
        ax_phase_wall.set_title("Wall time per phase")
        ax_phase_wall.tick_params(axis="x", labelrotation=25, labelsize=7)

        # Panel 3: CPU efficiency per phase
        ax_phase_cpu.bar([p.step_name for p in phases], [p.cpu_efficiency for p in phases],
                          color=_COL_CPU)
        ax_phase_cpu.set_ylabel("CPU efficiency (cpu_s / wall_s)")
        ax_phase_cpu.set_title("CPU efficiency per phase")
        ax_phase_cpu.tick_params(axis="x", labelrotation=25, labelsize=7)
        ax_phase_cpu.axhline(1.0, color="#7890a0", linewidth=0.8, linestyle="--")

        # Panel 4: peak memory per phase
        ax_phase_mem.bar([p.step_name for p in phases], [p.peak_mem_mb for p in phases],
                          color=_COL_MEM)
        ax_phase_mem.set_ylabel("Peak memory (MB)")
        ax_phase_mem.set_title("Peak memory per phase")
        ax_phase_mem.tick_params(axis="x", labelrotation=25, labelsize=7)

        # Panel 5: disk I/O per phase (stacked read/write)
        names = [p.step_name for p in phases]
        reads = [p.disk_read_mb for p in phases]
        writes = [p.disk_write_mb for p in phases]
        ax_phase_io.bar(names, reads, label="read", color=_COL_READ)
        ax_phase_io.bar(names, writes, bottom=reads, label="write", color=_COL_WRITE)
        ax_phase_io.set_ylabel("Disk I/O (MB)")
        ax_phase_io.set_title("Disk I/O per phase")
        ax_phase_io.tick_params(axis="x", labelrotation=25, labelsize=7)
        ax_phase_io.legend(fontsize=7)

        total = tracker.total_row()
        fig.suptitle(
            f"{tracker.session_name} — benchmark dashboard  "
            f"(total: {total.wall_time_s:.0f}s wall, {total.cpu_total_s:.0f}s CPU, "
            f"peak {total.peak_mem_mb:.0f} MB)",
            color=ink, fontsize=11,
        )
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        apply_export_theme(fig, export_theme)

        png_path = outdir / f"{prefix}_benchmark_dashboard.png"
        pdf_path = outdir / f"{prefix}_benchmark_dashboard.pdf"
        fig.savefig(str(png_path), dpi=150, facecolor=fig.get_facecolor())
        fig.savefig(str(pdf_path), facecolor=fig.get_facecolor())
        plt.close(fig)

    return {"png": str(png_path), "pdf": str(pdf_path)}
