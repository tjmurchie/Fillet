"""Pre-build the per-sample plausibility tables of a sample sheet in a separate process (Qt-free).

``python -m fillet.wizard.prebuild jobs.json`` reads the jobs written by :func:`write_jobs` and builds each one with
``plausibility.build_sample_plausibility`` (the call a batch run makes for a sheet row), printing the build's progress
events plus one ``sample`` event per site, so the wizard can show "site k of n" over the usual stage list. A site that
fails is reported and the others still run. A finished table stays in the cache folder, so stopping the process keeps
everything built so far.
"""
from __future__ import annotations

import json
import os
import sys
from typing import Any, Dict, List, Optional, Sequence

JOBS_VERSION = 1


def write_jobs(path: str, jobs: Sequence[Any]) -> str:
    """Write *jobs* (``plausmodel.PrefetchJob`` items) as a JSON file the runner reads. Returns *path*."""
    data = {"version": JOBS_VERSION,
            "jobs": [{"label": j.label, "lat": j.lat, "lon": j.lon, "kwargs": j.kwargs} for j in jobs]}
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=1, default=str)
    return path


def runner_argv(jobs_path: str, python: Optional[str] = None) -> List[str]:
    return [python or sys.executable, "-m", "fillet.wizard.prebuild", jobs_path]


def _line(event: str, **fields: Any) -> None:
    from fillet.plausibility import PROGRESS_PREFIX
    payload: Dict[str, Any] = {"event": event, **fields}
    sys.stderr.write(PROGRESS_PREFIX + json.dumps(payload, default=str, sort_keys=True) + "\n")
    sys.stderr.flush()


def main(argv: Optional[Sequence[str]] = None, builder: Any = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) != 1:
        sys.stderr.write("usage: python -m fillet.wizard.prebuild jobs.json\n")
        return 2
    with open(args[0], encoding="utf-8") as fh:
        jobs = json.load(fh).get("jobs", [])
    previous = os.environ.get("FILLET_PROGRESS_EVENTS")
    os.environ["FILLET_PROGRESS_EVENTS"] = "1"
    try:
        return _run_jobs(jobs, builder)
    finally:                                              # an in-process call must not leave progress output on
        if previous is None:
            os.environ.pop("FILLET_PROGRESS_EVENTS", None)
        else:
            os.environ["FILLET_PROGRESS_EVENTS"] = previous


def _run_jobs(jobs: Sequence[Any], builder: Any) -> int:
    if builder is None:
        from fillet import plausibility
        builder = plausibility.build_sample_plausibility
    _line("samples", total=len(jobs))
    failed = 0
    for k, job in enumerate(jobs, start=1):
        label = str(job.get("label") or "site %d" % k)
        _line("sample", state="start", k=k, total=len(jobs), label=label)
        try:
            out = builder(float(job["lat"]), float(job["lon"]), **dict(job.get("kwargs") or {}))
        except KeyboardInterrupt:
            raise
        except Exception as exc:                          # noqa: BLE001 - one bad site must not stop the others
            failed += 1
            _line("sample", state="failed", k=k, total=len(jobs), label=label, error=str(exc) or type(exc).__name__)
        else:
            _line("sample", state="done", k=k, total=len(jobs), label=label, output=str(out))
    return 1 if failed == len(jobs) and jobs else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        sys.exit(130)
