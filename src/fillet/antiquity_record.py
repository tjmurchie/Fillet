"""Per-sample record of the classifier's antiquity ("ancient" / "modern") decision (W77).

Output only.  The classifier decides, per sample, whether to run its damage-aware ("ancient")
scoring.  Under ``damage_mode = "auto"`` that is decided from the sample's own reads (a bounded
probe of the first reads, plus a whole-sample check); under ``"ancient"`` / ``"modern"`` it is
forced.  This module only DESCRIBES that decision so it can be stored in the run outputs; nothing
here is ever read back by the classifier.

A record is a plain dict::

    mode                        "ancient" | "modern"
    method                      how it was decided (see METHODS)
    damage_mode_setting         the damage.damage_mode setting in force ("auto"/"ancient"/"modern")
    damage_mode_source          where that setting came from: "run-wide" (--damage-mode / config / default)
                                or "per-sample" (the batch metadata `damage_mode` column for this library)
    threshold                   damage.ancient_damage_threshold in force
    probe_mean                  mean damage_score over the computable assigned probe reads (None = n/a)
    probe_computable_reads      number of those reads the mean is over
    probe_scanned_reads         number of reads the probe scanned
    probe_selected_reads        number of reads the probe used to decide (= scanned at stride 1)
    probe_stride                antiquity_probe_stride in force
    whole_sample_mean           mean over the whole first pass (None = not evaluated / n/a)
    whole_sample_computable_reads  number of reads that mean is over
    whole_sample_reads          number of reads in the first pass at that point
    is_control                  True when the library is a blank / negative control (the sample-sheet role, same
                                vocabulary as the Blank ctrl spoke: authenticity_spokes.negative_samples_from_roles);
                                False for a non-control; None = no control information (W79, warning only)

``method`` values: ``forced:ancient``, ``forced:modern`` (explicit damage_mode), ``udg:full``
(fully UDG-treated library under auto), ``probe`` (the bounded probe crossed the threshold),
``whole-sample`` (the probe did not, the whole-sample check did), ``first-pass`` (probe disabled,
legacy full first pass), ``probe:below-threshold`` / ``first-pass:below-threshold`` (resolved
modern from the measured mean), ``probe:no-computable-reads`` (nothing to measure; modern).
"""
from __future__ import annotations

import json
import math
from typing import Any, Dict, Iterable, List, Optional, Tuple

#: Fields stored per sample, in display order.
FIELDS: Tuple[str, ...] = (
    "mode", "method", "damage_mode_setting", "damage_mode_source", "threshold",
    "probe_mean", "probe_computable_reads", "probe_scanned_reads", "probe_selected_reads", "probe_stride",
    "whole_sample_mean", "whole_sample_computable_reads", "whole_sample_reads", "is_control",
)
_BOOL_FIELDS = {"is_control"}
_FLOAT_FIELDS = {"threshold", "probe_mean", "whole_sample_mean"}
_INT_FIELDS = {
    "probe_computable_reads", "probe_scanned_reads", "probe_selected_reads", "probe_stride",
    "whole_sample_computable_reads", "whole_sample_reads",
}

PARAM_PREFIX = "antiquity."
META_KEY = "antiquity_json"


def _num(x: Any) -> Optional[float]:
    """float, or None for None / NaN / inf / non-numeric (so a no-computable-reads mean is null)."""
    if x is None or isinstance(x, bool):
        return None
    try:
        f = float(x)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _bool(x: Any) -> Optional[bool]:
    if isinstance(x, bool):
        return x
    if x is None:
        return None
    t = str(x).strip().lower()
    if t in ("true", "1", "yes"):
        return True
    if t in ("false", "0", "no"):
        return False
    return None


def mean_or_none(values: Iterable[float]) -> Optional[float]:
    vals = list(values)
    return (sum(vals) / len(vals)) if vals else None


def normalize(rec: Dict[str, Any]) -> Dict[str, Any]:
    """Return *rec* restricted to FIELDS with JSON-safe types (NaN/inf -> None)."""
    out: Dict[str, Any] = {}
    for k in FIELDS:
        v = rec.get(k)
        if k in _BOOL_FIELDS:
            out[k] = _bool(v)
        elif k in _FLOAT_FIELDS:
            out[k] = _num(v)
        elif k in _INT_FIELDS:
            f = _num(v)
            out[k] = int(f) if f is not None else None
        else:
            out[k] = None if v is None else str(v)
    return out


def dumps(decisions: Dict[str, Dict[str, Any]]) -> str:
    return json.dumps({sid: normalize(r) for sid, r in decisions.items()}, sort_keys=True)


def loads(text: Any) -> Dict[str, Dict[str, Any]]:
    """Parse the ``antiquity_json`` meta value; {} on anything unusable."""
    if not text:
        return {}
    try:
        d = json.loads(text)
    except (TypeError, ValueError):
        return {}
    if not isinstance(d, dict):
        return {}
    return {str(s): normalize(r) for s, r in d.items() if isinstance(r, dict)}


def to_param_rows(decisions: Dict[str, Dict[str, Any]]) -> Dict[str, str]:
    """Flat ``antiquity.<sample>.<field>`` -> string rows for the pipeline_params table (stage 'classify').
    Missing values are written as '' (not 'None')."""
    rows: Dict[str, str] = {}
    for sid, rec in decisions.items():
        n = normalize(rec)
        for k in FIELDS:
            v = n[k]
            rows[f"{PARAM_PREFIX}{sid}.{k}"] = "" if v is None else (repr(v) if isinstance(v, float) else str(v))
    return rows


def from_param_rows(params: Dict[str, Any]) -> Dict[str, Dict[str, Any]]:
    """Inverse of to_param_rows (sample ids may contain dots: the field is the last dotted part)."""
    out: Dict[str, Dict[str, Any]] = {}
    for key, val in params.items():
        if not str(key).startswith(PARAM_PREFIX):
            continue
        body = str(key)[len(PARAM_PREFIX):]
        sid, _, field = body.rpartition(".")
        if not sid or field not in FIELDS:
            continue
        out.setdefault(sid, {})[field] = None if val in ("", None) else val
    return {sid: normalize(r) for sid, r in out.items()}


def control_warning(sample_id: str, rec: Dict[str, Any]) -> Optional[str]:
    """W79 (warning only): a message when *sample_id* is a blank / negative control AND its antiquity decision
    resolved to ancient; None otherwise (non-control, modern, or no control information).  Changes no result."""
    r = normalize(rec)
    if r["is_control"] is not True or r["mode"] != "ancient":
        return None
    pm, pn = r["probe_mean"], r["probe_computable_reads"]
    if pm is not None:
        how = f"probe mean {pm:.4f} over {pn:,} reads"
    elif r["whole_sample_mean"] is not None:
        how = f"whole-sample mean {r['whole_sample_mean']:.4f} over {r['whole_sample_computable_reads'] or 0:,} reads"
    else:
        how = r["method"] or "method not recorded"
    return (f"Control library {sample_id} resolved as ANCIENT ({how}): "
            "possible carry-over / cross-contamination from ancient libraries")


def describe(sample_id: str, rec: Dict[str, Any], *, with_sample: bool = True) -> str:
    """One human-readable line, e.g.
    ``NZ: damage mode = ancient (probe mean 0.0911 over 49,987 computable reads > 0.05)``."""
    r = normalize(rec)
    mode = r["mode"] or "unknown"
    method = r["method"] or ""
    thr = r["threshold"]
    thr_s = f"{thr:g}" if thr is not None else "?"
    pm, pn = r["probe_mean"], r["probe_computable_reads"]
    scanned = r["probe_scanned_reads"]
    wm, wn = r["whole_sample_mean"], r["whole_sample_computable_reads"]

    def probe_txt() -> str:
        if pm is None:
            return f"probe: no computable reads among {scanned if scanned is not None else 0:,} scanned"
        return f"probe mean {pm:.4f} over {pn:,} computable reads"

    if method.startswith("forced"):
        why = f"set explicitly (damage_mode = {mode})"
    elif method == "udg:full":
        why = "fully UDG-treated library: ancient scoring is applied regardless of the measured damage"
    elif method == "probe":
        why = f"{probe_txt()} > {thr_s}"
    elif method == "whole-sample":
        why = (f"{probe_txt()} <= {thr_s}; whole-sample mean {wm:.4f} over {wn:,} computable reads > {thr_s}"
               if wm is not None and wn is not None else f"whole-sample mean > {thr_s}")
    elif method.startswith("first-pass"):
        if wm is None:
            why = f"first pass: no computable reads (threshold {thr_s})"
        else:
            why = f"first-pass mean {wm:.4f} over {wn:,} computable reads {'>' if mode == 'ancient' else '<='} {thr_s}"
    elif method.endswith("no-computable-reads"):
        why = f"{probe_txt()}; " + (
            f"whole-sample mean {wm:.4f} over {wn:,} computable reads <= {thr_s}" if wm is not None
            else f"no whole-sample damage measurement either (threshold {thr_s})")
    elif method.startswith("probe"):
        why = f"{probe_txt()} <= {thr_s}" + (
            f"; whole-sample mean {wm:.4f} over {wn:,} computable reads <= {thr_s}" if wm is not None else "")
    else:
        why = method or "method not recorded"
    if r["damage_mode_source"] == "per-sample":
        why += f"; damage_mode = {r['damage_mode_setting']} set for this library in the batch metadata"
    head = f"{sample_id}: " if with_sample else ""
    warn = control_warning(sample_id, r)
    return f"{head}damage mode = {mode} ({why})" + (f" -- WARNING: {warn}" if warn else "")


def describe_all(decisions: Dict[str, Dict[str, Any]]) -> List[Tuple[str, str]]:
    """[(sample_id, text without the sample prefix)] sorted by sample id."""
    return [(sid, describe(sid, decisions[sid], with_sample=False)) for sid in sorted(decisions)]
