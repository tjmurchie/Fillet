#!/usr/bin/env python3
"""Stratified per-volume BLAST DB integrity check, with a built-in report.
Stdlib only, no dependencies besides a working `blastdbcmd` on PATH -- does
NOT import fillet or require a Fillet install. Copy this one file anywhere
(a machine with no Python packages beyond stdlib, a collaborator's laptop,
an email attachment to a database provider) and run it directly.

Why this exists
----------------
A multi-volume BLAST DB (like NCBI's `nt`) is built from many independent
volumes (nt.000, nt.001, ...), each with its own accession lookup index.
We found real cases (see FILLET_MANUAL.md Sec. 6.8 and CHANGELOG.md) where
`blastdbcmd -db nt -entry <accession>` silently returns a completely
different, unrelated record for a valid accession -- no error, exit code 0,
just the wrong (but internally self-consistent) sequence. Two independently
downloaded NT snapshots reproduced this identically, and in both cases every
affected volume was either entirely broken (~100% mismatch on its own sample)
or entirely fine, with all broken volumes forming one contiguous block at the
high-numbered end of the volume sequence -- pointing at something in the
database provider's own build/release pipeline, not local corruption.

Because the defect is confined to specific whole volumes rather than
scattered individual records, a flat random sample across the whole database
under-samples small volumes and can miss an affected volume entirely by
chance. This script instead samples N accessions from EVERY volume
individually (via `blastdbcmd -entry all` on each volume) and confirms
`-entry` hands each one back its own record, not someone else's.

Relationship to `fillet check-db` / the automatic pipeline pre-flight
----------------------------------------------------------------------
This standalone script and Fillet's built-in integrity check
(`fillet check-db`, and the automatic `db_healthcheck_preflight()` gate that
every `fillet batch`/`fillet metagenome` run performs before building a
reference database from `--blast-db-dir`) share the same core algorithm --
`fillet check-db` re-implements this exact stratified per-volume design
in `src/fillet/builddb.py` (`check_blast_db_integrity()`), tested and wired
into the pipeline. Use whichever fits the situation:

  - `fillet check-db --blast-db-dir /path/to/nt --per-volume-samples 100`
    -- if you already have Fillet installed. Integrates with Fillet's
    result caching (`.fillet_db_healthcheck.json`) so a batch/metagenome run
    against the same, already-verified DB directory doesn't re-pay the cost.
  - THIS SCRIPT -- if you don't have (or don't want to require) a Fillet
    install: handing a DB integrity report to a third party (a database
    provider, e.g. NCBI, or a collaborator), running on a bare compute node,
    or a CI/cron job you'd rather not couple to Fillet's dependency stack.
    Every run of `fillet batch`/`fillet metagenome` already runs a quick
    (default 3 accessions/volume) version of this same check automatically
    before committing to an expensive DB build -- pass --skip-db-healthcheck
    to disable that if you've already verified the DB yourself, e.g. with
    this script.

The default --per-volume-samples here is 100 (a thorough, one-off audit),
deliberately heavier than the pipeline's automatic quick gate (3/volume) --
run this script when standing up a NEW reference database, or after any
provider announces a rebuild, rather than on every single classification run.

Usage:
    python3 check_blastdb_integrity_standalone.py /path/to/nt
    python3 check_blastdb_integrity_standalone.py /path/to/nt --per-volume-samples 100 --seed 42
    python3 check_blastdb_integrity_standalone.py db1_dir db2_dir --labels buildA,buildB
    python3 check_blastdb_integrity_standalone.py /path/to/nt --dry-run   # just list volume counts
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

# How long we'll wait on a single blastdbcmd call before giving up on it.
# These are generous; a real, healthy volume responds in well under a
# second. A timeout is treated as "no answer", not as evidence of
# corruption, so a slow/busy disk can't produce a false positive.
VOLUME_LIST_TIMEOUT_SEC = 180
BATCH_TIMEOUT_SEC = 300
SINGLE_TIMEOUT_SEC = 60

log = logging.getLogger("check_blastdb_integrity_standalone")


def list_volumes(db_dir: Path, db_name: str) -> list[str]:
    """A multi-volume BLAST DB (like nt) has a top-level "<name>.nal" file
    that just lists its volume names on a "DBLIST" line, e.g.
    "DBLIST nt.000 nt.001 ...". We read that line to get the volume list.
    If there's no .nal file, it's a single-volume DB, so we just return the
    db_name itself as the only "volume"."""
    nal_path = db_dir / f"{db_name}.nal"
    if not nal_path.exists():
        return [db_name]
    volumes = []
    with open(nal_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            stripped = line.strip()
            if stripped.upper().startswith("DBLIST"):
                volumes.extend(p.strip('"') for p in stripped.split()[1:])
    return volumes or [db_name]


def stable_seed(seed: int, volume: str) -> int:
    """We want each volume to sample a different-looking, but reproducible,
    set of accessions. Python's built-in hash() is randomized per-run, so
    two different volumes seeded from a hash() of their name would not
    reproduce across separate runs. Hashing with sha256 instead gives the
    same number every time for the same (seed, volume) pair."""
    digest = hashlib.sha256(f"{seed}:{volume}".encode()).hexdigest()
    return int(digest[:16], 16)


def sample_volume(blastdbcmd: str, volume: str, env: dict, sample_size: int, seed: int | None) -> list[str]:
    """Ask blastdbcmd to list every accession in this one volume, then keep
    a random sample of up to sample_size of them (a "reservoir sample",
    which lets us pick a fair random subset while only reading the list
    once, without knowing in advance how many accessions the volume has)."""
    try:
        result = subprocess.run(
            [blastdbcmd, "-db", volume, "-entry", "all", "-outfmt", "%a"],
            env=env, capture_output=True, text=True, timeout=VOLUME_LIST_TIMEOUT_SEC,
        )
    except subprocess.TimeoutExpired:
        log.warning("volume %s: listing timed out, skipping", volume)
        return []
    if result.returncode != 0:
        log.warning("volume %s: blastdbcmd -entry all failed: %s", volume, result.stderr.strip()[:200])
        return []

    rng = random.Random(seed)
    reservoir: list[str] = []
    n_seen = 0
    for line in result.stdout.splitlines():
        acc = line.strip()
        if not acc:
            continue
        n_seen += 1
        if len(reservoir) < sample_size:
            reservoir.append(acc)
        else:
            # Standard reservoir-sampling swap: as we see more accessions,
            # each new one gets a shrinking chance of bumping an existing
            # pick, so every accession we've seen ends up equally likely
            # to be in the final sample.
            j = rng.randint(0, n_seen - 1)
            if j < sample_size:
                reservoir[j] = acc
    return reservoir


def sample_all_volumes(volumes: list[str], per_volume_samples: int, blastdbcmd: str,
                        env: dict, seed: int | None, workers: int) -> dict[str, list[str]]:
    """Run sample_volume() for every volume. Volumes don't depend on each
    other, so we do this in parallel with a thread pool to cut down wall
    clock time (this is I/O-bound work waiting on blastdbcmd subprocesses,
    not CPU-bound, so threads are fine here, no need for separate processes)."""
    workers = max(1, min(workers, len(volumes)))
    per_volume: dict[str, list[str]] = {}
    log.info("sampling %d accession(s) from each of %d volume(s), %d workers", per_volume_samples, len(volumes), workers)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(sample_volume, blastdbcmd, vol, env, per_volume_samples,
                        None if seed is None else stable_seed(seed, vol)): vol
            for vol in volumes
        }
        n_done = 0
        for future in as_completed(futures):
            vol = futures[future]
            per_volume[vol] = future.result()
            n_done += 1
            if n_done % 25 == 0 or n_done == len(volumes):
                log.info("%d/%d volumes sampled", n_done, len(volumes))
    return per_volume


def entry_batch_pairs(blastdbcmd: str, db_name: str, accessions: list[str], env: dict) -> list[tuple[str, str]]:
    """Look up a whole batch of accessions in one blastdbcmd call (much
    faster than one call per accession). blastdbcmd wants the accession
    list in a file, not on the command line, so we write one to a temp
    file, run the lookup, and clean the temp file up afterward. Returns
    whatever (accession, taxid) pairs blastdbcmd handed back; it does not
    promise to return them in the same order we asked."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as fh:
        entry_file = fh.name
        fh.write("\n".join(accessions) + "\n")
    try:
        try:
            result = subprocess.run(
                [blastdbcmd, "-db", db_name, "-entry_batch", entry_file, "-outfmt", "%a|%T"],
                env=env, capture_output=True, text=True, timeout=BATCH_TIMEOUT_SEC,
            )
        except subprocess.TimeoutExpired:
            log.warning("entry_batch of %d accessions timed out, will re-verify individually", len(accessions))
            return []
        pairs = []
        for line in result.stdout.splitlines():
            parts = line.split("|", 1)
            if len(parts) == 2:
                pairs.append((parts[0].strip(), parts[1].strip()))
        return pairs
    finally:
        try:
            os.unlink(entry_file)
        except OSError:
            pass


def single_entry_pair(blastdbcmd: str, db_name: str, accession: str, env: dict) -> tuple[str | None, str | None]:
    """Look up exactly one accession by itself. We fall back to this,
    slower, one-at-a-time lookup only for accessions a batch call didn't
    clearly account for, so there's no ambiguity about which requested
    accession a given answer belongs to."""
    try:
        result = subprocess.run(
            [blastdbcmd, "-db", db_name, "-entry", accession, "-outfmt", "%a|%T"],
            env=env, capture_output=True, text=True, timeout=SINGLE_TIMEOUT_SEC,
        )
    except subprocess.TimeoutExpired:
        log.warning("single -entry %s timed out", accession)
        return None, None
    stdout = result.stdout.strip()
    if not stdout:
        return None, None
    parts = stdout.splitlines()[0].split("|", 1)
    return (parts[0].strip(), parts[1].strip()) if len(parts) == 2 else (None, None)


def validate_accessions(accessions: list[str], blastdbcmd: str, db_name: str, env: dict,
                         batch_size: int, max_examples: int) -> tuple[int, int, list[dict], dict[str, str]]:
    """This is the actual bug check: for every accession we sampled, ask
    blastdbcmd for it and confirm it hands back that SAME accession's
    record, not some other one.

    We do this in batches for speed. If every accession in a batch comes
    back accounted for, we move on. If some don't show up in the batch's
    results, that's ambiguous (could be a batch-ordering quirk, could be a
    real mismatch), so we re-check those specific ones individually to get
    an unambiguous answer, then classify each as:
      - "missing": blastdbcmd returned nothing at all for it
      - "wrong": blastdbcmd returned a different accession's record
      - (anything else means it just came back fine)
    """
    n_wrong = n_missing = 0
    examples: list[dict] = []
    mismatched: dict[str, str] = {}
    for i in range(0, len(accessions), batch_size):
        chunk = accessions[i:i + batch_size]
        chunk_set = set(chunk)
        pairs = entry_batch_pairs(blastdbcmd, db_name, chunk, env)
        returned = {acc for acc, _ in pairs if acc in chunk_set}
        missing = chunk_set - returned
        if not missing:
            continue
        for acc in sorted(missing):
            r_acc, r_taxid = single_entry_pair(blastdbcmd, db_name, acc, env)
            if r_acc is None:
                n_missing += 1
            elif r_acc != acc:
                # This is the actual defect: we asked for `acc` and got a
                # completely different accession's record back instead.
                n_wrong += 1
                mismatched[acc] = r_acc
                if len(examples) < max_examples:
                    examples.append({"requested_accession": acc, "returned_accession": r_acc, "returned_taxid": r_taxid})
                log.warning("MISMATCH: requested %s, blastdbcmd -entry returned %s (taxid %s) instead", acc, r_acc, r_taxid)
    return n_wrong, n_missing, examples, mismatched


def check_db(db_dir: Path, db_name: str, per_volume_samples: int, seed: int, workers: int,
             batch_size: int, max_examples: int, blastdbcmd: str) -> dict:
    """Run the full check against one BLAST DB directory: list its volumes,
    sample accessions from each one, validate them, and roll everything up
    into per-volume and overall stats."""
    env = os.environ.copy()
    env["BLASTDB"] = str(db_dir)

    volumes = list_volumes(db_dir, db_name)
    per_volume_accs = sample_all_volumes(volumes, per_volume_samples, blastdbcmd, env, seed, workers)

    # Flatten the per-volume sample lists into one big list to validate,
    # while remembering which volume each accession came from (accessions
    # are globally unique, so this mapping is unambiguous) so we can later
    # attribute a mismatch back to the volume it came from.
    acc_to_volume = {}
    all_accessions = []
    for vol, accs in per_volume_accs.items():
        for acc in accs:
            acc_to_volume[acc] = vol
            all_accessions.append(acc)

    if not all_accessions:
        return {"blast_db_dir": str(db_dir), "error": f"sampled 0 accessions across {len(volumes)} volume(s)", "passed": False}

    log.info("validating %d accessions sampled across %d volumes", len(all_accessions), len(volumes))
    n_wrong, n_missing, examples, mismatched = validate_accessions(
        all_accessions, blastdbcmd, db_name, env, batch_size, max_examples,
    )

    # Tally mismatches back up to the volume level: this is what lets us
    # say "these specific volumes are broken" rather than just an overall
    # percentage.
    per_volume_stats = {vol: {"n_sampled": len(accs), "n_mismatched": 0} for vol, accs in per_volume_accs.items()}
    for acc in mismatched:
        per_volume_stats[acc_to_volume[acc]]["n_mismatched"] += 1

    volumes_with_mismatches = sorted(v for v, s in per_volume_stats.items() if s["n_mismatched"] > 0)
    # A volume where blastdbcmd never even successfully listed its
    # accessions (see sample_volume's failure paths) wasn't actually
    # checked at all, so it shouldn't silently count as "clean".
    volumes_unsampled = sorted(v for v, s in per_volume_stats.items() if s["n_sampled"] == 0)

    return {
        "blast_db_dir": str(db_dir),
        "n_volumes": len(volumes),
        "n_sampled": len(all_accessions),
        "n_mismatched": n_wrong,
        "n_missing": n_missing,
        "mismatch_rate": n_wrong / len(all_accessions),
        "passed": n_wrong == 0 and not volumes_unsampled,
        "examples": examples,
        "per_volume": per_volume_stats,
        "volumes_with_mismatches": volumes_with_mismatches,
        "volumes_unsampled": volumes_unsampled,
    }


# --------------------------------------------------------------------------
# Report: everything below just turns the result dict(s) from check_db()
# into a human-readable summary. No blastdbcmd calls happen here.

def _volume_index(name: str) -> int | None:
    """Pull the trailing number out of a volume name, e.g. "nt.184" -> 184,
    so we can sort/group volumes in build order rather than alphabetically."""
    m = re.search(r"(\d+)$", name)
    return int(m.group(1)) if m else None


def _contiguous_ranges(volumes: list[str]) -> list[str]:
    """Turn a list of affected volume names into short ranges instead of a
    long comma-separated list, e.g.
    ["nt.181", "nt.182", "nt.183", "nt.200"] -> ["nt.181-nt.183", "nt.200"].
    Whether affected volumes cluster together like this, versus being
    scattered randomly, is itself a useful clue about where the problem
    comes from."""
    indexed = sorted((v, _volume_index(v)) for v in volumes if _volume_index(v) is not None)
    if not indexed:
        return sorted(volumes)
    ranges: list[str] = []
    start_name, start_idx = indexed[0]
    prev_name, prev_idx = indexed[0]
    for name, idx in indexed[1:]:
        if idx == prev_idx + 1:
            prev_name, prev_idx = name, idx
            continue
        ranges.append(start_name if start_idx == prev_idx else f"{start_name}-{prev_name}")
        start_name, start_idx = name, idx
        prev_name, prev_idx = name, idx
    ranges.append(start_name if start_idx == prev_idx else f"{start_name}-{prev_name}")
    return ranges


def build_report(results: list[dict]) -> str:
    """Build a plain markdown report: one summary table row per database
    checked, then, for any database with problems, which volumes were
    affected and a few concrete example mismatches."""
    lines = ["# BLAST DB integrity check report", ""]

    lines.append("| label | db dir | volumes | sampled | mismatched | mismatch rate | volumes affected | unsampled | result |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for r in results:
        if r.get("error") and "n_volumes" not in r:
            lines.append(f"| {r.get('label', '?')} | {r.get('blast_db_dir', '?')} | - | - | - | - | - | - | ERROR: {r['error']} |")
            continue
        n_vol = r.get("n_volumes", "?")
        bad = r.get("volumes_with_mismatches") or []
        unsampled = r.get("volumes_unsampled") or []
        status = "PASS" if r.get("passed") else "FAIL"
        lines.append(
            f"| {r.get('label', '?')} | {r.get('blast_db_dir', '?')} | {n_vol} | {r.get('n_sampled', 0)} | "
            f"{r.get('n_mismatched', 0)} | {r.get('mismatch_rate', 0.0) * 100:.3f}% | "
            f"{len(bad)}/{n_vol} | {len(unsampled)} | {status} |"
        )
    lines.append("")

    # One section per database that actually had bad volumes, listing which
    # ones (collapsed into ranges so a long run of broken volumes reads as
    # one line, not hundreds).
    for r in results:
        bad = r.get("volumes_with_mismatches") or []
        if not bad:
            continue
        lines.append(f"## {r.get('label', '?')}: affected volumes ({len(bad)}/{r.get('n_volumes', '?')})")
        lines.append("")
        lines.append(", ".join(_contiguous_ranges(bad)))
        lines.append("")

    # And a table of concrete mismatch examples, so this isn't just a
    # count, it shows exactly which accession returned which wrong record.
    for r in results:
        examples = r.get("examples") or []
        if not examples:
            continue
        lines.append(f"## {r.get('label', '?')}: mismatch examples")
        lines.append("")
        lines.append("| requested accession | returned accession | returned taxid |")
        lines.append("|---|---|---|")
        for ex in examples:
            lines.append(f"| {ex.get('requested_accession', '')} | {ex.get('returned_accession', '')} | {ex.get('returned_taxid', '')} |")
        lines.append("")

    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("db_dirs", nargs="+", help="BLAST DB directory (or directories) to check")
    parser.add_argument("--db-name", default="nt", help="BLAST DB alias name (default: nt)")
    parser.add_argument("--labels", default=None, help="Comma-separated labels, one per db_dir (default: directory name)")
    parser.add_argument("--per-volume-samples", type=int, default=100, help="Accessions to sample per volume (default: 100)")
    parser.add_argument("--seed", type=int, default=42, help="RNG seed for reproducible sampling")
    parser.add_argument("--workers", type=int, default=8, help="Parallel workers for sampling (default: 8)")
    parser.add_argument("--batch-size", type=int, default=50, help="Accessions per -entry_batch call (default: 50)")
    parser.add_argument("--max-examples", type=int, default=200, help="Max mismatch examples kept per DB")
    parser.add_argument("--output-dir", default="audit_results", help="Where to write result JSON + report")
    parser.add_argument("--dry-run", action="store_true", help="List volume counts and exit, no checks run")
    args = parser.parse_args()

    # Default each database's "label" (used in filenames and the report) to
    # its directory name, unless the caller gave explicit --labels.
    labels = args.labels.split(",") if args.labels else [Path(d).name for d in args.db_dirs]
    if len(labels) != len(args.db_dirs):
        parser.error("--labels must have one entry per db_dir")

    if args.dry_run:
        # Just report volume counts, no blastdbcmd -entry calls at all, so
        # you can sanity-check paths before committing to a real run.
        for d in args.db_dirs:
            path = Path(d)
            if not path.exists():
                print(f"{d}: does not exist")
                continue
            print(f"{d}: {len(list_volumes(path, args.db_name))} volumes")
        return 0

    blastdbcmd = shutil.which("blastdbcmd")
    if blastdbcmd is None:
        print("blastdbcmd not found in PATH", file=sys.stderr)
        return 1

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=[logging.FileHandler(output_dir / "run_log.txt", mode="a"), logging.StreamHandler(sys.stdout)],
    )

    # Check each requested database directory in turn, writing its raw
    # result out to JSON (in case you want to inspect it programmatically
    # later) as soon as it finishes.
    all_results = []
    for label, db_dir in zip(labels, args.db_dirs):
        db_path = Path(db_dir)
        if not db_path.exists():
            log.error("SKIP %s: path does not exist (%s)", label, db_dir)
            all_results.append({"label": label, "blast_db_dir": db_dir, "error": "path does not exist"})
            continue

        log.info("checking %s (%s) ...", label, db_path)
        start = time.monotonic()
        result = check_db(
            db_path, args.db_name, args.per_volume_samples, args.seed, args.workers,
            args.batch_size, args.max_examples, blastdbcmd,
        )
        elapsed = time.monotonic() - start
        result["label"] = label
        result["elapsed_seconds"] = round(elapsed, 1)
        all_results.append(result)

        with open(output_dir / f"{label}.json", "w") as fh:
            json.dump(result, fh, indent=2, sort_keys=True)

        status = "PASS" if result.get("passed") else "FAIL"
        n_bad = len(result.get("volumes_with_mismatches") or [])
        log.info(
            "%s: %s, %d/%d accessions mismatched, %d/%s volumes affected (%.0fs)",
            label, status, result.get("n_mismatched", 0), result.get("n_sampled", 0),
            n_bad, result.get("n_volumes", "?"), elapsed,
        )

    # Once everything's checked, build one combined report covering every
    # database we just ran, and both print it and save it to a file.
    report = build_report(all_results)
    report_path = output_dir / "report.md"
    report_path.write_text(report)
    print("\n" + report)
    print(f"\nReport written to {report_path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
