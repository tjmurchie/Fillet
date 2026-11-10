#!/usr/bin/env python3
"""Apply the v1 tier-weight transform ("A2m") to a directory of frozen plausibility tables.

The v1 frozen tables are built by ``tools/build_frozen_plausibility.py`` at the default tier
weights (native 1.25 / nearby 0.875 / broad 0.55 / implausible 0.50) and then passed through
this post-hoc transform. In every ``<batch>/regional_taxa.tsv`` found under SRC_DIR, a row's
``weight`` becomes 1.0 when

* its weight is 0.875 or 0.55 (the nearby / broad tier weights),
* its ``plausibility_category`` does not start with ``implausible``, and
* its ``plausibility_source`` is not ``gbif+palaeo_conflict`` (rows where modern observations
  conflict with a far-fossil verdict keep their softened 0.55 / 0.875).

Only the ``weight`` column changes. Every other file of every batch folder is copied
byte-for-byte; ``regional_taxa.provenance.json`` is such a copy and therefore still records
the build weights (0.875 / 0.55), not the transform. DST_DIR must not exist (nothing is ever
overwritten). A ``MANIFEST.md`` in DST_DIR records this script's sha256, the rule, per-batch
change counts and the sha256 of every source and output table. The script verifies per batch
that only weight cells differ and exits 1 if that check fails.

Usage:  python tools/apply_tier_weight_variant.py SRC_DIR DST_DIR
        (a batch is any immediate sub-directory of SRC_DIR that holds regional_taxa.tsv)
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import shutil
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence

TABLE = "regional_taxa.tsv"
TARGET_WEIGHTS = {0.875, 0.55}
KEEP_SOURCE = "gbif+palaeo_conflict"


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _is_target_weight(cell: str) -> bool:
    """True when *cell* is numerically 0.875 or 0.55 ('0.875', '.875', '0.8750', '0.550' ...)."""
    try:
        val = float(cell.strip())
    except ValueError:
        return False
    return any(abs(val - t) < 1e-9 for t in TARGET_WEIGHTS)


def _weight_value(cell: str) -> object:
    try:
        return float(cell.strip())
    except ValueError:
        return cell


def transform_table(src: Path, dst: Path) -> Dict[str, object]:
    """Write the transformed copy of one regional_taxa.tsv; return counts and the check result."""
    with open(src, newline="", encoding="utf-8") as fh:
        lines = fh.readlines()
    header = lines[0].rstrip("\r\n").split("\t")
    wi, ci, si = (header.index(c) for c in ("weight", "plausibility_category", "plausibility_source"))
    out = [lines[0]]
    changed: Counter = Counter()
    kept: Counter = Counter()
    plain_rule = total = 0
    for ln in lines[1:]:
        body = ln.rstrip("\r\n")
        eol = ln[len(body):]
        f = body.split("\t")
        total += 1
        if len(f) > max(wi, ci, si) and _is_target_weight(f[wi]) \
                and not f[ci].startswith("implausible"):
            plain_rule += 1
            if f[si] == KEEP_SOURCE:
                kept[(f[wi].strip(), f[ci])] += 1
            else:
                changed[(f[wi].strip(), f[ci], f[si])] += 1
                f[wi] = "1.0"
                ln = "\t".join(f) + eol
        out.append(ln)
    with open(dst, "w", newline="", encoding="utf-8") as fh:
        fh.writelines(out)
    with open(src, newline="", encoding="utf-8") as a, open(dst, newline="", encoding="utf-8") as c:
        ra, rc = list(csv.DictReader(a, delimiter="\t")), list(csv.DictReader(c, delimiter="\t"))
    non_weight = sum(1 for x, y in zip(ra, rc) for k in x if k != "weight" and x[k] != y[k])
    weight_diff = sum(1 for x, y in zip(ra, rc)
                      if _weight_value(x["weight"]) != _weight_value(y["weight"]))
    n_changed = sum(changed.values())
    ok = (len(ra) == len(rc) and non_weight == 0 and weight_diff == n_changed
          and plain_rule == n_changed + sum(kept.values()))
    return {"rows": total, "changed": n_changed, "plain_rule": plain_rule,
            "conflict_kept": sum(kept.values()), "non_weight_diffs": non_weight, "ok": ok,
            "changed_detail": changed, "kept_detail": kept}


def apply_variant(src_dir: Path, dst_dir: Path, batches: Optional[Sequence[str]] = None) -> int:
    """Transform every batch under *src_dir* into *dst_dir*; returns the process exit code."""
    src_dir, dst_dir = Path(src_dir), Path(dst_dir)
    if dst_dir.exists():
        raise FileExistsError(f"refusing to overwrite {dst_dir}")
    names = list(batches) if batches else sorted(
        d.name for d in src_dir.iterdir() if d.is_dir() and (d / TABLE).is_file())
    if not names:
        raise FileNotFoundError(f"no <batch>/{TABLE} found under {src_dir}")
    dst_dir.mkdir(parents=True)
    report: List[str] = []
    shas: List[tuple] = []
    bad = 0
    for b in names:
        sdir, ddir = src_dir / b, dst_dir / b
        ddir.mkdir()
        for f in sdir.iterdir():
            if f.is_file() and f.name != TABLE:
                shutil.copy2(f, ddir / f.name)
        res = transform_table(sdir / TABLE, ddir / TABLE)
        bad += not res["ok"]
        detail = " ".join(f"{w}/{c}={n}" for (w, c, _s), n in sorted(res["changed_detail"].items()))
        kept = " ".join(f"{w}/{c}={n}" for (w, c), n in sorted(res["kept_detail"].items()))
        msg = (f"{b}: rows={res['rows']} changed={res['changed']} "
               f"plain_rule_would_change={res['plain_rule']} conflict_rows_kept={res['conflict_kept']} "
               f"non-weight-diffs={res['non_weight_diffs']} verify={'OK' if res['ok'] else 'FAIL'}"
               f" {detail} | kept: {kept}")
        print(msg)
        report.append(msg)
        for f in sorted(sdir.iterdir()):
            if f.is_file():
                shas.append((b, f.name, _sha256(f), _sha256(ddir / f.name)))
    me = Path(__file__).resolve()
    with open(dst_dir / "MANIFEST.md", "w", encoding="utf-8") as fh:
        fh.write(f"# {dst_dir.name} manifest (tier-weight variant A2m)\n\n")
        fh.write(f"- transform script: {me} (sha256 {_sha256(me)})\n")
        fh.write(f"- source tables: {src_dir.resolve()}\n")
        fh.write("- rule: in regional_taxa.tsv, weight 0.875 or 0.55 -> 1.0 when plausibility_category does "
                 "not start with 'implausible' AND plausibility_source != 'gbif+palaeo_conflict'. Only the "
                 "weight column differs from the source; every other file in each batch folder is a byte copy.\n")
        fh.write("- NOTE: `<batch>/regional_taxa.provenance.json` is a byte copy of the source's and therefore "
                 "records the build tier weights (nearby 0.875 / broad 0.55); the tables here are the A2m "
                 "variant. The conflict-policy rows (source gbif+palaeo_conflict, category "
                 "extant_broad_region) keep 0.55 / 0.875.\n\n")
        fh.write("## Per-batch change counts\n\n")
        for m in report:
            fh.write(f"- {m}\n")
        fh.write("\n## sha256 of every file (regional_taxa.tsv is the only one that may differ)\n\n"
                 "| batch | file | source | output (this dir) |\n|---|---|---|---|\n")
        for b, name, s1, s2 in shas:
            fh.write(f"| {b} | {name} | {s1} | {s2} |\n")
    return 1 if bad else 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("src_dir", help="directory of <batch>/regional_taxa.tsv built at default tier weights")
    ap.add_argument("dst_dir", help="new output directory (must not exist)")
    ap.add_argument("--batches", nargs="+", default=None,
                    help="batch sub-directory names (default: every sub-directory with a regional_taxa.tsv)")
    args = ap.parse_args(argv)
    try:
        return apply_variant(Path(args.src_dir), Path(args.dst_dir), args.batches)
    except (FileExistsError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
