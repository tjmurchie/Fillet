"""Orchestration for obtaining Fillet's two big external reference assets:
the NT BLAST database and a KrakenUniq screening database built from it.

This module wraps existing, battle-tested tools rather than reimplementing
them: NCBI's own ``update_blastdb.pl`` handles the actual multi-volume NT
download/decompress/resume, and ``krakenuniq-build`` handles the actual
k-mer/sort/LCA build. What lives here is the sequencing, resource-aware
defaults, and integration with the rest of Fillet (accession index,
integrity checking, kingdom-aware tier filtering) that turns those two
external tools into one reliable, documented `fillet` command each.

Two commands: ``fillet download-nt`` (:func:`download_nt`) and
``fillet build-kraken-db`` (:func:`build_kraken_db`).
"""

from __future__ import annotations

import logging
import os
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

from .batch_display import LiveBatchDisplay, _fmt_elapsed, _tui_width
from .builddb import (
    ARTIFICIAL_SEQUENCES_ROOT_TAXID,
    _bfs_descendants,
    available_memory_gb,
    build_nt_accession_index,
    build_taxon_kingdom_map_from_nodes,
    check_blast_db_integrity,
    extract_sequences_tier_sorted,
    format_db_healthcheck_report,
    load_nt_accession_index,
    load_taxonomy_children,
)
from .manifest import (
    build_kraken_manifest,
    build_nt_manifest,
    generate_kraken_db_name,
    get_nt_snapshot_date,
    UnresolvableNtSnapshotDateError,
    _fingerprint_file,
)

log = logging.getLogger("fillet.dbfetch")

# Matches a directory basename that looks like a YYYY-MM-DD date, used only
# to decide whether an --outdir name is a plausible candidate for the
# real-vs-named snapshot date mismatch warning in _print_nt_snapshot_date_info
# below -- a non-date-shaped custom directory name (e.g. "my_nt_copy") is
# left alone rather than flagged, since there's nothing to compare it to.
_DATE_SHAPED_DIRNAME_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")


# ---------------------------------------------------------------------------
# Shared TUI helpers for the two DB-prep commands
#
# Both commands are long-running (minutes to multi-day), typically launched
# under a stays-open `screen` session per this project's own convention (see
# feedback_screen_nohup) with stdout tee'd to a log file for later review.
# LiveBatchDisplay already exists for exactly this shape of job (built for
# `fillet batch`/`metagenome`'s own DB-build phase) and already opens
# /dev/tty directly so its live footer renders even when stdout itself is
# piped through `tee` -- reused here as-is rather than building a second TUI
# implementation, matching this project's "unify samplers" preference.
# set_phase(..., n_samples=0) switches the footer into "DB Build" mode: a
# step counter + live substage label/percentage, instead of the multi-sample
# batch bars that mode doesn't apply to here.
# ---------------------------------------------------------------------------

def _print_db_tool_header(title: str, sections: "List[tuple[str, List[tuple[str, str]]]]") -> None:
    """Print a key-value settings header in the same visual convention as
    print_batch_header/print_tools_section (batch_display.py) -- section
    titles, a key column, no per-field ``default``-marking (these commands
    have no meaningful "non-default" concept the way pipeline settings do).
    """
    w = _tui_width()
    sep_d = "=" * (w - 1)
    sep_l = "-" * (w - 1)
    K = 22
    from . import __version__
    import time as _time
    print()
    print(sep_d)
    print(f"  {title}  --  Fillet v{__version__}")
    print(f"  {_time.strftime('%Y-%m-%d  %H:%M:%S')}")
    print(sep_d)
    for section_title, kv in sections:
        print()
        print(f"  {section_title}")
        print("  " + sep_l[2:])
        for k, v in kv:
            print(f"  {k:<{K}}  {v}")
    print()
    print(sep_d)
    print(flush=True)


def _system_resources_line() -> str:
    try:
        import psutil
        vm = psutil.virtual_memory()
        return (f"{psutil.cpu_count(logical=True)} logical CPUs  ·  "
                f"{vm.total / 1e9:.0f} GB RAM total  ·  "
                f"{vm.available / 1e9:.1f} GB available")
    except Exception:
        return "(psutil unavailable)"


# ---------------------------------------------------------------------------
# fillet update-taxonomy (also called internally by download_nt(), see below)
# ---------------------------------------------------------------------------

class TaxonomyExtractionError(RuntimeError):
    """Raised by :func:`download_taxonomy` when ``nodes.dmp``/``names.dmp``
    are not both actually present on disk after the tar-extraction loop --
    the loop previously never checked this and unconditionally printed
    "Done." and returned the expected paths regardless of whether extraction
    actually produced them (e.g. a corrupt/incomplete download, or NCBI
    changing the taxdump's internal member names). Fails loud instead of
    silently handing back paths to files that don't exist, which every
    downstream caller (``build_kraken_db``'s own taxonomy-tree loading among
    them) would otherwise only discover much later as a confusing
    file-not-found error far from the real cause."""


def download_taxonomy(
    outdir: str | Path,
    *,
    no_date_subdir: bool = False,
    keep_tarball: bool = False,
    verbose: bool = True,
    display: Optional["LiveBatchDisplay"] = None,
) -> Dict[str, Path]:
    """Download NCBI's taxonomy dump and extract ``nodes.dmp``/``names.dmp``/
    ``merged.dmp``/``delnodes.dmp`` -- the shared implementation behind both
    the standalone ``fillet update-taxonomy`` command and :func:`download_nt`'s
    own automatic taxonomy step (``build-kraken-db`` needs a taxonomy tree as
    well as NT sequence data, and there's no reason to force two separate
    download commands when one can reasonably do both).

    *no_date_subdir*: when False (default), extracts into ``outdir/YYYY-MM-DD/``
    rather than directly into *outdir*, so multiple taxonomy snapshots taken on
    different days can coexist without overwriting each other.
    *keep_tarball*: keep the downloaded ``taxdump.tar.gz`` after extraction
    (default: delete it once ``nodes.dmp``/``names.dmp`` are safely extracted).
    *display*: optional live TUI (:class:`fillet.batch_display.LiveBatchDisplay`),
    driven with a real download percentage from urllib's own byte-count
    reporthook -- same purely-additive pattern as the rest of this module.

    Returns a dict with keys ``outdir`` (the real, possibly-dated extraction
    directory), ``nodes_path``, ``names_path``.
    """
    import tarfile
    import urllib.request
    from datetime import date

    outdir = Path(outdir)
    if not no_date_subdir:
        outdir = outdir / date.today().isoformat()
    outdir.mkdir(parents=True, exist_ok=True)

    url = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
    tarball = outdir / "taxdump.tar.gz"

    if verbose:
        print(f"  Downloading {url}")
        print(f"  -> {tarball}")

    def _progress(count: int, block_size: int, total_size: int) -> None:
        if total_size <= 0:
            return
        pct = min(100, count * block_size * 100 // total_size)
        mb = count * block_size / 1_048_576
        total_mb = total_size / 1_048_576
        if verbose:
            sys.stdout.write(f"\r  {pct:3d}%  {mb:.0f} / {total_mb:.0f} MB")
            sys.stdout.flush()
        if display is not None:
            display.set_db_substage_progress(float(pct), f"{mb:.0f} / {total_mb:.0f} MB")

    urllib.request.urlretrieve(url, tarball, reporthook=_progress)
    if verbose:
        print()

    want = {"nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"}
    if verbose:
        print(f"  Extracting to {outdir} ...")
    with tarfile.open(tarball, "r:gz") as tf:
        for member in tf.getmembers():
            if member.name in want:
                tf.extract(member, path=outdir)
                if verbose:
                    print(f"    {member.name}  ({member.size / 1_048_576:.1f} MB)")

    nodes = outdir / "nodes.dmp"
    names = outdir / "names.dmp"
    missing = [p.name for p in (nodes, names) if not p.exists()]
    if missing:
        # Deliberately does NOT delete the tarball here, regardless of
        # keep_tarball -- it's the only evidence available for diagnosing
        # why extraction didn't produce the expected files.
        raise TaxonomyExtractionError(
            f"Taxonomy extraction from {tarball} did not produce the "
            f"expected file(s): {', '.join(missing)}. The downloaded tarball "
            f"has been left at {tarball} for inspection -- this may mean a "
            f"corrupt/incomplete download, or NCBI having changed the "
            f"taxdump's internal member layout."
        )

    if not keep_tarball:
        tarball.unlink()

    if verbose:
        print(f"\n  Done.  nodes: {nodes}\n         names: {names}")
    return {"outdir": outdir, "nodes_path": nodes, "names_path": names}


# ---------------------------------------------------------------------------
# fillet download-nt
# ---------------------------------------------------------------------------

def download_nt(
    outdir: str | Path,
    *,
    verbose: bool = True,
    skip_index: bool = False,
    skip_healthcheck: bool = False,
    skip_taxonomy: bool = False,
    taxonomy_outdir: Optional[str | Path] = None,
) -> Dict[str, object]:
    """Download/update the NT BLAST database and prepare it for Fillet use.

    Wraps NCBI's own ``update_blastdb.pl`` for the actual transfer --
    deliberately not reimplemented here. That tool already handles
    multi-volume download, decompression, and resuming a partial/interrupted
    download; redoing that logic badly would be a worse outcome than a thin
    wrapper around a tool NCBI maintains for exactly this purpose.

    After the download, automatically builds the accession index
    (:func:`build_nt_accession_index`), runs a per-volume integrity check
    (:func:`check_blast_db_integrity`), and downloads NCBI's taxonomy dump
    (:func:`download_taxonomy`) so a user gets everything ``fillet
    build-kraken-db`` needs from one command instead of juggling multiple
    manual/separate downloads and an unverified assumption that the NT
    download succeeded cleanly. Prints the real NT snapshot date resolved for
    this download (see :func:`fillet.manifest.get_nt_snapshot_date` -- never
    trusted from ``outdir``'s name or from today's calendar date), with a
    WARNING if ``outdir``'s own basename looks date-shaped but doesn't match
    it (see :func:`_print_nt_snapshot_date_info`), followed by a ready-to-run
    ``fillet build-kraken-db`` command with real paths filled in at the end
    (see ``taxonomy_outdir``/``skip_taxonomy`` below to control the taxonomy
    step).

    ``taxonomy_outdir`` (default: ``{outdir}/taxonomy``): where the taxonomy
    dump is extracted, via :func:`download_taxonomy` with ``no_date_subdir=True``
    (unlike the standalone ``fillet update-taxonomy`` command, which dates its
    own subdirectory by default) -- since *this* taxonomy fetch is scoped to
    one specific NT snapshot's own directory already, a further per-date split
    underneath it isn't useful the way it is for a taxonomy directory shared
    across multiple unrelated NT downloads over time.
    ``skip_taxonomy`` (default False): skip this step entirely, e.g. if you
    already maintain a separate, shared taxonomy directory across multiple NT
    snapshots and don't want a redundant copy per download.

    Drives one continuous :class:`fillet.batch_display.LiveBatchDisplay`
    footer across all four steps (numbered ``[n/total]``) plus the final
    manifest write, rather than disconnected progress indicators. The NT
    download step itself deliberately shows ``update_blastdb.pl``'s own
    native per-volume progress output verbatim instead of a second,
    duplicate Fillet-driven bar; the index-build, integrity-check, and
    taxonomy-download steps get real Fillet-driven percentages (see
    :func:`build_nt_accession_index`/:func:`fillet.builddb.check_blast_db_integrity`/
    :func:`download_taxonomy`).

    Returns a dict with keys ``outdir``, ``accession_index_path``,
    ``healthcheck`` (the :func:`check_blast_db_integrity` result dict, or
    None if skipped), ``taxonomy`` (the :func:`download_taxonomy` result dict,
    or None if skipped).
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    updater = shutil.which("update_blastdb.pl")
    if updater is None:
        raise RuntimeError(
            "update_blastdb.pl not found in PATH. It ships with NCBI BLAST+ "
            "(https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/) -- "
            "install BLAST+ and ensure its bin/ directory is on PATH before "
            "running 'fillet download-nt'."
        )

    total_steps = (
        2 + (0 if skip_index else 1) + (0 if skip_healthcheck else 1) + (0 if skip_taxonomy else 1)
    )  # download + manifest, always

    if verbose:
        _print_db_tool_header("fillet download-nt", [
            ("Target", [
                ("Output directory", str(outdir)),
                ("update_blastdb.pl", updater),
            ]),
            ("Steps", [
                ("Download NT (update_blastdb.pl)", "always"),
                ("Build accession index", "skipped" if skip_index else "yes"),
                ("Integrity healthcheck", "skipped" if skip_healthcheck else "yes"),
                ("Download taxonomy (nodes.dmp/names.dmp)", "skipped" if skip_taxonomy else "yes"),
                ("Write build manifest", "always"),
            ]),
            ("System", [("Resources", _system_resources_line())]),
        ])

    display = LiveBatchDisplay(n_samples=1, verbose=verbose)
    display.start()
    display.set_phase(1, 1, "fillet download-nt", n_samples=0)
    try:
        step_n = 1
        label = f"[{step_n}/{total_steps}] Downloading NT via update_blastdb.pl"
        display.set_db_substage(label, total=total_steps)
        if verbose:
            print(f"{label} -- this streams update_blastdb.pl's own per-volume "
                  f"progress directly; no separate progress bar duplicates it.")
        proc = subprocess.run(
            [updater, "--decompress", "nt"],
            cwd=str(outdir),
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"update_blastdb.pl exited with code {proc.returncode} -- NT "
                f"download did not complete successfully. Re-run 'fillet "
                f"download-nt' with the same --outdir to resume; "
                f"update_blastdb.pl skips volumes it has already verified."
            )

        accession_index_path: Optional[Path] = None
        if not skip_index:
            step_n += 1
            accession_index_path = outdir / "nt_accession_index.tsv.gz"
            label = f"[{step_n}/{total_steps}] Building NT accession index"
            display.set_db_substage(label, watch=[str(accession_index_path)])
            if verbose:
                print(label + " ...")
            build_nt_accession_index(
                outdir, output_path=accession_index_path, verbose=verbose, display=display,
            )

        healthcheck: Optional[Dict[str, object]] = None
        if not skip_healthcheck:
            step_n += 1
            label = f"[{step_n}/{total_steps}] Verifying BLAST DB integrity (per-volume sample)"
            display.set_db_substage(label)
            if verbose:
                print(label + " ...")
            healthcheck = check_blast_db_integrity(
                outdir,
                per_volume_samples=3,
                verbose=verbose,
                display=display,
            )
            if verbose:
                print(format_db_healthcheck_report(healthcheck))
            if not healthcheck.get("passed", True) and not healthcheck.get("error"):
                log.warning(
                    "NT download completed but the integrity check FAILED -- see "
                    "the report above. Do not build a KrakenUniq or LAST "
                    "reference DB from this snapshot until this is resolved."
                )

        taxonomy: Optional[Dict[str, Path]] = None
        if not skip_taxonomy:
            step_n += 1
            resolved_taxonomy_outdir = Path(taxonomy_outdir) if taxonomy_outdir else outdir / "taxonomy"
            label = f"[{step_n}/{total_steps}] Downloading taxonomy (nodes.dmp/names.dmp)"
            display.set_db_substage(label, total=total_steps)
            if verbose:
                print(label + " ...")
            taxonomy = download_taxonomy(
                resolved_taxonomy_outdir, no_date_subdir=True, verbose=verbose, display=display,
            )

        step_n += 1
        label = f"[{step_n}/{total_steps}] Writing build manifest"
        display.set_db_substage(label)
        manifest = build_nt_manifest(
            outdir, accession_index_path=accession_index_path, healthcheck=healthcheck,
        )
        manifest_path = manifest.write(outdir)
        if verbose:
            print(f"Build manifest: {manifest.build_id} -> {manifest_path}")
    finally:
        display.stop()

    if verbose:
        _print_nt_snapshot_date_info(outdir, manifest.source.get("nt_snapshot_date"))
        _print_download_nt_next_steps(
            outdir, accession_index_path=accession_index_path, taxonomy=taxonomy,
        )

    return {
        "outdir": outdir,
        "accession_index_path": accession_index_path,
        "healthcheck": healthcheck,
        "taxonomy": taxonomy,
        "manifest": manifest,
        "manifest_path": manifest_path,
    }


def _print_nt_snapshot_date_info(outdir: Path, nt_snapshot_date: Optional[str]) -> None:
    """Print the real NT snapshot date this download resolved (from the BLAST
    DB's own `blastdbcmd -info` metadata, via :func:`fillet.manifest.build_nt_manifest`
    / :func:`fillet.manifest.get_nt_snapshot_date` -- never trusted from
    --outdir's name or from today's calendar date), and warn if --outdir's own
    basename looks date-shaped but doesn't match it.

    This is the exact human-error pattern that produced a real production
    directory named `2026-07-27` whose snapshot was actually dated `Jul 20,
    2026` -- see FILLET_MANUAL.md's build-manifest section (`FILLET-KRAKEN-*`
    example) for the full incident. Print/warn only -- never renames or
    otherwise touches the directory; a multi-day, ~700GB download may already
    be referenced by other in-flight processes under its current path.
    """
    if nt_snapshot_date is None:
        print("Real NT snapshot date: unresolved (see the NOTE above) -- "
              "fillet_manifest.json's build_id uses the build date instead.")
        return

    print(f"Real NT snapshot date (from BLAST DB metadata): {nt_snapshot_date}")

    dir_name = Path(outdir).name
    if _DATE_SHAPED_DIRNAME_RE.match(dir_name) and dir_name != nt_snapshot_date:
        print(
            f"WARNING: this download's real NT snapshot date is "
            f"{nt_snapshot_date}, but the output directory is named "
            f"'{dir_name}' -- these differ. Future fillet commands that "
            f"reference this path by name won't be wrong (the data itself is "
            f"correct), but if you want the directory name to reflect the "
            f"real snapshot date for clarity, consider renaming it (e.g. "
            f"`mv {outdir} {Path(outdir).parent / nt_snapshot_date}`) -- the "
            f"actual Fillet database itself does not need to be at any "
            f"particular path, but a mismatched name is a common human "
            f"error, exactly like the FILLET-KRAKEN-* example already "
            f"documented in FILLET_MANUAL.md."
        )


def _print_download_nt_next_steps(
    outdir: Path,
    *,
    accession_index_path: Optional[Path],
    taxonomy: Optional[Dict[str, Path]],
) -> None:
    """Print a ready-to-run `fillet build-kraken-db` command with as many real
    paths filled in as this run actually produced -- --db-dir is the one
    genuine choice left to the user (there's no sensible default for where to
    build a new database), shown as a clearly-marked placeholder."""
    nodes_line = (
        str(taxonomy["nodes_path"]) if taxonomy is not None
        else "<path to nodes.dmp -- run `fillet update-taxonomy` first, or re-run without --skip-taxonomy>"
    )
    accession_line = (
        str(accession_index_path) if accession_index_path is not None
        else "<path to nt_accession_index.tsv.gz -- run `fillet build-nt-index` first, or re-run without --skip-index>"
    )
    print()
    print("=" * 70)
    print("Next step: build the KrakenUniq screening database")
    print("=" * 70)
    print()
    print("  fillet build-kraken-db \\")
    print("    --db-dir <path to build the screening DB into> \\")
    print(f"    --blast-db-dir {outdir} \\")
    print(f"    --nodes {nodes_line} \\")
    print(f"    --accession-index {accession_line} \\")
    print("    --auto-name-db-dir --build-tier server")
    print()


# ---------------------------------------------------------------------------
# fillet build-nt-index (standalone): same TUI lifecycle as download_nt/
# build_kraken_db, for the case a user already has NT downloaded and just
# wants to (re)build or refresh the accession index on its own -- the actual
# indexing work is build_nt_accession_index() (builddb.py), which download_nt()
# also calls internally with its own display already threaded through; this
# is the standalone entry point's equivalent header+display ownership.
# ---------------------------------------------------------------------------

def build_nt_index_standalone(
    blast_db_dir: str | Path,
    output_path: Optional[str | Path] = None,
    *,
    verbose: bool = True,
) -> Path:
    """Build the NT accession index with the same live TUI as
    ``fillet download-nt``/``fillet build-kraken-db`` -- the ``fillet
    build-nt-index`` CLI command's implementation."""
    blast_db_dir = Path(blast_db_dir)
    resolved_output = Path(output_path) if output_path else blast_db_dir / "nt_accession_index.tsv.gz"

    if verbose:
        _print_db_tool_header("fillet build-nt-index", [
            ("Target", [
                ("BLAST DB directory", str(blast_db_dir)),
                ("Output index", str(resolved_output)),
            ]),
            ("System", [("Resources", _system_resources_line())]),
        ])

    display = LiveBatchDisplay(n_samples=1, verbose=verbose)
    display.start()
    display.set_phase(1, 1, "fillet build-nt-index", n_samples=0)
    try:
        display.set_db_substage(
            "[1/1] Building NT accession index", watch=[str(resolved_output)], total=1,
        )
        if verbose:
            print("[1/1] Building NT accession index ...")
        out = build_nt_accession_index(
            blast_db_dir, output_path=resolved_output, verbose=verbose, display=display,
        )
    finally:
        display.stop()
    return out


# ---------------------------------------------------------------------------
# fillet build-kraken-db: resource tiers
# ---------------------------------------------------------------------------

@dataclass
class KrakenBuildTier:
    """One named resource tier for :func:`build_kraken_db`.

    ``max_db_size_gb``: passed straight through to krakenuniq-build's own
    ``--max-db-size`` (structured minimizer-based k-mer-set shrink, run
    BEFORE the sort/LCA steps -- reduces transient build scratch as well as
    final DB size, not just final size). 0 means no shrink (full build).

    ``est_disk_gb``/``est_time``: honest estimates for the preflight checks
    and CLI help text -- not hard guarantees.

    VALUES DERIVED FROM TWO REAL BUILDS. First, ``kraken_mediumscale_test_v2``
    (2026-09-05): 25,674,547,914 keys / 381,169 sequences / a 308GB unshrunk
    k-mer database, ~1/72nd of the ~22TB full-NT scale abandoned earlier as
    unbuildable. Its own wall-clock numbers were later WITHDRAWN (see below) --
    only its RAM/disk *ratios* are still trusted. Second, a real full-scale
    PRODUCTION build (2026-09-08/09, screen ``kraken_production_build``,
    ``work_on_disk=False``): the complete, correctly-mapped (post
    seqid2taxid.map fix) ``kraken-screening`` library, 3,273,146 sequences,
    run with NO ``--max-db-size`` shrink (i.e. the same ``max_db_size_gb=0``
    the ``hpc`` tier below uses) -- this is the first genuinely trustworthy
    timing AND disk-size data point at real scale, not an extrapolation.

    - Peak RSS during ``db_sort`` (step 3, the higher of the two OOM-risk steps):
      310.9GB at 1/72nd scale -- **~1.01x** the final k-mer database size.
      **Confirmed again at full production scale**: final k-mer database
      738.5GB (``database.kdb``, 729,792,125,596 bytes), peak RSS ~730GB during
      ``set_lcas`` -- **~0.99x**, right in line with the smaller-scale ratio.
    - Peak RSS during ``set_lcas`` (step 6): 293.1GB at 1/72nd scale -- ~0.95x
      the k-mer DB size (folded into the combined figure above at production
      scale, since both steps peaked in the same ~730GB neighborhood there).
    - **Peak on-disk footprint, real production build, AFTER ``--clean`` ran**:
      ~1.4TB (apparent size) for a 738.5GB final k-mer database -- **~1.9x**,
      not the hoped-for ~1.2x. Root cause confirmed directly (``stat``): ``--clean``
      does **not** actually remove ``database0.kdb`` (the pre-finalization
      intermediate copy, a genuinely separate 729.8GB file, not a hardlink) --
      it survives alongside the finalized ``database.kdb`` of the same size.
      This looks like a real, if minor, gap in ``--clean``'s own cleanup scope,
      not investigated further here. ``est_disk_gb`` below is sized off this
      real ~1.9x post-clean ratio (safer than the old, much-larger
      uncleaned-1/72nd-scale-derived ~3.2x multiplier, since it's now grounded
      in an actual full-scale completed+cleaned build rather than an
      unclean smaller one).
    - **Wall-clock time, real production build**: ``set_lcas`` alone took
      ~7h15m for 3,273,146 sequences with ``work_on_disk=False`` (RAM-resident).
      ``krakenuniq-build``'s own reported total (extraction through the
      self-check classify pass) was 19h41m30s; Fillet's wrapper (including
      library assembly and ``--clean``/manifest overhead) reported 23.31h
      total. Compare this to ``kraken_mediumscale_test_v2``'s WITHDRAWN
      ``set_lcas`` figure (55h58m for only 381,169 sequences, ``work_on_disk=
      True``) -- normalizing for sequence count, the production run's
      ``set_lcas`` step ran roughly **~66x faster per-sequence**. This is
      real evidence ``work_on_disk=False`` is dramatically faster than the
      current ``--work-on-disk`` default *when the resulting k-mer database
      comfortably fits in host RAM* (here: ~730GB peak on a ~2TB-RAM host) --
      see :func:`build_kraken_db`'s ``work_on_disk`` parameter for the
      still-open question of what happens when it doesn't fit.

    Tier boundaries below apply the RAM ratio (~1.01x, now confirmed twice)
    to each tier's stated RAM envelope with a safety margin, and
    ``est_disk_gb`` uses the real ~1.9x post-clean disk ratio above. The
    ``hpc`` tier's disk/RAM figures are no longer an extrapolation to
    full-unfiltered-NT scale (see that entry's own note below for why that
    was a real error in an earlier version of this table) -- they're the
    real, completed, production-scale build. ``workstation``/``server``
    (which DO apply a ``--max-db-size`` shrink) remain extrapolated from
    that same real data point, not independently measured at their own
    shrunk scale.
    """
    name: str
    max_db_size_gb: int
    description: str
    est_disk_gb: int
    est_time: str


_KRAKEN_BUILD_TIERS: Dict[str, KrakenBuildTier] = {
    "workstation": KrakenBuildTier(
        name="workstation",
        # 180GB target -> ~182GB peak RSS at the measured ~1.01x db_sort ratio,
        # leaving headroom under a ~256GB workstation RAM envelope.
        max_db_size_gb=180,
        description="Shrunk DB for a single workstation (a few hundred GB "
                     "RAM, ~400GB+ free disk). Loses the most k-mer "
                     "resolution of the three tiers.",
        # 180 * ~1.9x real post-clean disk ratio (production build), rounded up.
        est_disk_gb=400,
        est_time="A real, correctly-mapped, full-scale (unshrunk) production "
                  "build with work_on_disk=False finished its set_lcas step "
                  "in ~7h15m for 3,273,146 sequences (~66x faster per-sequence "
                  "than the withdrawn 1/72nd-scale reference, which used the "
                  "default work_on_disk=True). This tier's own 180GB-shrunk "
                  "scale has NOT been independently timed -- expect it to be "
                  "faster than the unshrunk figure above (smaller k-mer set), "
                  "but budget generously until a real timed build exists at "
                  "this specific tier.",
    ),
    "server": KrakenBuildTier(
        name="server",
        # 700GB target -> ~707GB peak RSS at ~1.01x, leaving headroom under
        # a ~1TB lab-server RAM envelope. NOTE: the real, unshrunk
        # kraken-screening library (2026-07-20 NT snapshot) came out to
        # 738.5GB -- i.e. this tier's 700GB target barely shrinks anything
        # relative to "hpc" (0/no shrink) anymore. That was a reasonable
        # target when "unshrunk" was assumed to be tens of TB; now that a
        # real build shows unshrunk is ~738GB, this tier and "hpc" are
        # nearly equivalent. Left as-is (not renumbered) pending a
        # deliberate decision on whether to recalibrate the tier
        # boundaries now that the real unshrunk scale is known.
        max_db_size_gb=700,
        description="Moderate shrink for a lab server (~1TB RAM, ~1.4TB+ "
                     "free disk). Reasonable default starting point -- "
                     "though see the note above: at the real unshrunk scale "
                     "measured 2026-09-09 (~738GB), this barely differs from "
                     "'hpc'.",
        # 700 * ~1.9x real post-clean disk ratio (production build), rounded up.
        est_disk_gb=1_400,
        est_time="Same real reference point as workstation: a full-scale, "
                  "unshrunk, correctly-mapped production build with "
                  "work_on_disk=False finished set_lcas in ~7h15m for "
                  "3,273,146 sequences. This tier's own 700GB-shrunk scale "
                  "is close enough to that real unshrunk scale (738GB) that "
                  "the unshrunk timing is a reasonable proxy, not a pure "
                  "extrapolation -- but not independently re-measured at "
                  "exactly this tier's own configuration.",
    ),
    "hpc": KrakenBuildTier(
        name="hpc",
        max_db_size_gb=0,         # 0 = no shrink, full build
        description="No k-mer-set shrink -- full-resolution DB. This does "
                     "NOT mean full-unfiltered-NT scale: build_kraken_db() "
                     "always builds the kraken-screening library (excludes "
                     "eukaryote nuclear genomes/predicted sequences/synthetic "
                     "constructs, see FILLET_MANUAL.md SS6.10) regardless of "
                     "tier -- 'no shrink' means no further --max-db-size cut "
                     "on top of that, not 'rebuild the abandoned ~22TB "
                     "unfiltered NT attempt'. Confirmed by a real completed "
                     "production build (2026-09-09): unshrunk kraken-screening "
                     "library = 738.5GB final k-mer database, ~730GB peak RAM, "
                     "~1.4TB peak disk. Only choose 'workstation'/'server' if "
                     "you specifically want a smaller/lower-resolution DB; "
                     "'hpc' is now the recommended default for any host with "
                     "~1TB+ RAM and ~1.5TB+ free disk, not a rare "
                     "special-infrastructure-only choice.",
        # Real, completed production build (2026-09-09): final k-mer DB
        # 738.5GB, post-clean directory size ~1.4TB apparent -- ~1.9x, not
        # the old ~3.2x-uncleaned-and-extrapolated-to-22TB guess. See the
        # class docstring above for the full real numbers and the
        # database0.kdb-survives---clean finding behind the 1.9x (not 1.2x).
        est_disk_gb=1_500,
        est_time="Real, completed production build (2026-09-09, screen "
                  "kraken_production_build): krakenuniq-build's own reported "
                  "total (extraction through its self-check classify pass) "
                  "was 19h41m30s for 3,273,146 sequences with "
                  "work_on_disk=False; Fillet's wrapper (incl. library "
                  "assembly + --clean/manifest) reported 23.31h total. This "
                  "supersedes the old 'no completed build exists at this "
                  "scale' caveat -- a real one now does. Not yet re-measured "
                  "with the default work_on_disk=True for a direct "
                  "apples-to-apples full-scale comparison; the RAM-resident "
                  "run above is real evidence --no-work-on-disk is much "
                  "faster when the DB fits comfortably in host RAM (see "
                  "class docstring), not a guarantee.",
    ),
}


def resolve_kraken_build_tier(
    tier: str,
    tier_override: Optional[KrakenBuildTier] = None,
) -> KrakenBuildTier:
    """Resolve a named tier to a :class:`KrakenBuildTier`, same
    ``.get()``/``None``-check/``ValueError`` idiom as
    :func:`fillet.builddb._REF_MODES` resolution."""
    if tier_override is not None:
        return tier_override
    config = _KRAKEN_BUILD_TIERS.get(tier)
    if config is None:
        raise ValueError(
            f"Unknown build tier {tier!r}. Choose from: {list(_KRAKEN_BUILD_TIERS)}"
        )
    return config


# ---------------------------------------------------------------------------
# fillet build-kraken-db: jellyfish hash-size auto-calc
# ---------------------------------------------------------------------------

# Empirically-derived bytes-per-slot ratio for jellyfish 1.x canonical
# counting at k=31 (see build_kraken_uniq_2026-07-27.sh's own derivation
# history -- the naive 4.9092 figure from an early crash only held at that
# specific, much larger, auto-estimated scale; 8.5147 is the re-derived,
# scale-correct ratio from a second real crash at production scale).
_JELLYFISH_BYTES_PER_SLOT = 8.5147
_JELLYFISH_RAM_BUDGET_FRACTION = 0.65  # leaves headroom for jellyfish's own overhead + other host load


def compute_jellyfish_hash_size(
    avail_ram_gb: Optional[float] = None,
    ram_budget_fraction: float = _JELLYFISH_RAM_BUDGET_FRACTION,
    bytes_per_slot: float = _JELLYFISH_BYTES_PER_SLOT,
) -> int:
    """Compute a jellyfish ``--jellyfish-hash-size`` value that actually fits
    in available RAM, instead of letting krakenuniq-build auto-estimate one
    from raw library bp (which has crashed in production by requesting
    hash sizes far beyond available RAM -- see build_kraken_uniq_2026-07-27.sh).
    """
    if avail_ram_gb is None:
        avail_ram_gb = available_memory_gb()
    budget_bytes = avail_ram_gb * (1024 ** 3) * ram_budget_fraction
    return int(budget_bytes / bytes_per_slot)


# ---------------------------------------------------------------------------
# fillet build-kraken-db: disk-space preflight
# ---------------------------------------------------------------------------

def check_disk_space(target_dir: str | Path, required_gb: int) -> Dict[str, object]:
    """Compare free space at *target_dir* against *required_gb*.

    Returns ``{"free_gb": float, "required_gb": int, "sufficient": bool}``.
    Never raises -- callers decide whether to abort, matching
    :func:`fillet.builddb.check_blast_db_integrity`'s never-raises convention
    (:func:`fillet.builddb.db_healthcheck_preflight` is the layer that turns
    a bad result into an exception, for callers that want that).
    """
    target_dir = Path(target_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    usage = shutil.disk_usage(target_dir)
    free_gb = usage.free / (1024 ** 3)
    return {
        "free_gb": free_gb,
        "required_gb": required_gb,
        "sufficient": free_gb >= required_gb,
    }


class InsufficientDiskSpaceError(RuntimeError):
    """Raised by :func:`build_kraken_db` when the target directory doesn't
    have enough free space for the requested tier -- fails fast before an
    expensive multi-day build, not hours/days into it."""


class ExistingBuildDirectoryError(RuntimeError):
    """Raised by :func:`build_kraken_db` when *db_dir* already contains real
    output from a previous build and ``force=True`` was not passed.

    With ``auto_name_db_dir=True`` and the default empty prefix/suffix,
    :func:`fillet.manifest.generate_kraken_db_name` is fully deterministic
    from the NT snapshot date alone -- re-running against the same snapshot
    would otherwise silently land in the exact same directory as a prior
    (possibly still ~20-24h-long) build: ``mkdir(exist_ok=True)`` would
    succeed silently, ``seqid2taxid.map`` would be reopened ``"w"`` (silently
    truncating it), and ``krakenuniq-build --build`` would re-run on top of
    whatever partial/complete state was already on disk. This is not
    specific to auto-naming, though -- an explicit ``--db-dir`` pointed at an
    old build directory hits the exact same risk. Fails loud instead of
    proceeding; pass ``force=True`` if you really do want to rebuild in this
    exact directory (e.g. resuming/redoing a known-bad build)."""


_KRAKEN_BUILD_ARTIFACT_NAMES = (
    "database.kdb",
    "database0.kdb",
    "database.jdb",
    "taxDB",
    "seqid2taxid.map",
    "fillet_manifest.json",
    "database.report.tsv",
    os.path.join("library", "added", "nt_screening.fna"),
)


def _find_existing_kraken_build_artifacts(db_dir: Path) -> List[str]:
    """Return the names of any real krakenuniq-build (or Fillet-written)
    output files already present under *db_dir* -- an empty or genuinely
    not-yet-built directory has none of these; a directory holding a prior
    build (complete or still in progress) will have at least one. Used by
    :func:`build_kraken_db` to guard against silently building into a
    directory that already has a previous build's output (see
    :class:`ExistingBuildDirectoryError`)."""
    return [name for name in _KRAKEN_BUILD_ARTIFACT_NAMES if (db_dir / name).exists()]


class KrakenBuildMappingFailedError(RuntimeError):
    """Raised when krakenuniq-build's own database.report.tsv shows most/all
    library sequences came out "unclassified" -- a real, confirmed failure
    mode (2026-09-07: a seqid2taxid.map bug left 100% of a 3.27M-sequence
    library unclassified, only caught by reading this exact report after a
    full 15h build). Fails loud instead of silently completing a
    non-functional database."""


# Above this fraction of library sequences reporting as "unclassified" in
# krakenuniq-build's own database.report.tsv, treat it as a build-time
# mapping failure rather than expected edge-case noise. A real full-NT-scope
# library has a tiny number of accessions blastdbcmd itself can't resolve a
# taxid for (confirmed: 5 of 3,273,146, ~0.00015%) -- 1% is generous headroom
# above that real baseline while still catching a gross, bug-scale failure
# (the actual incident this guards against was 100%).
_MAX_ACCEPTABLE_UNCLASSIFIED_FRACTION = 0.01


def _check_build_classified_sequences(db_dir: Path) -> None:
    """Read krakenuniq-build's own database.report.tsv and raise
    :class:`KrakenBuildMappingFailedError` if the "unclassified" row's
    fraction of total library sequences exceeds
    :data:`_MAX_ACCEPTABLE_UNCLASSIFIED_FRACTION`. Called after --build,
    before --clean removes intermediate files. Deliberately reads the report
    directly rather than capturing --build's own stdout, since the report
    file is krakenuniq's own authoritative self-accounting and doesn't
    require silencing --build's live progress output to capture.

    Sums column 3 (``taxReads``, reads assigned EXCLUSIVELY to that row's own
    taxon), not column 2 (``reads``, the clade-CUMULATIVE count that also
    includes every descendant taxon's reads). Every row's taxReads sums to
    the true total exactly once; summing the cumulative column instead
    massively overcounts (confirmed on a real production report: 19.8x too
    high, since most reads get counted again at every ancestor rank up to
    "root")."""
    report_path = db_dir / "database.report.tsv"
    if not report_path.exists():
        # Report generation failing/missing is itself worth knowing about,
        # but not grounds to fail a build that otherwise reported rc=0 --
        # older krakenuniq-build versions may not always produce this file.
        return
    total_reads = 0
    unclassified_reads = 0
    with open(report_path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("%\t"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            tax_reads = int(fields[2])
            tax_name = fields[8]
            total_reads += tax_reads
            if tax_name == "unclassified":
                unclassified_reads += tax_reads
    if total_reads == 0:
        return
    fraction = unclassified_reads / total_reads
    if fraction > _MAX_ACCEPTABLE_UNCLASSIFIED_FRACTION:
        raise KrakenBuildMappingFailedError(
            f"krakenuniq-build's own database.report.tsv shows "
            f"{unclassified_reads:,}/{total_reads:,} ({fraction:.1%}) library "
            f"sequences came out unclassified during the build itself -- this "
            f"almost certainly means seqid2taxid.map mapping failed (see "
            f"{report_path}), not that the database is usable. Fix the "
            f"mapping before trusting this build."
        )


# ---------------------------------------------------------------------------
# fillet build-kraken-db: live progress parsing for the krakenuniq-build
# subprocess itself
#
# krakenuniq-build (v1.0.4-4) runs a fixed jellyfish -> db_sort -> set_lcas ->
# self-check-classify -> report sequence internally, as ONE subprocess call --
# previously run via a plain blocking subprocess.run(cmd) that just inherited
# stdout, giving zero structured visibility into which of those internal
# steps was active or how far through it was (a real, repeatedly-hit gap this
# session -- see the project's own monitoring notes on `set_lcas` being
# opaque for many hours at a time). Its stdout DOES actually carry real,
# parseable progress signal for most of that -- jellyfish's own wget-style
# "NN%" meter, and critically a live "Processed N sequences" counter during
# set_lcas's own sequence-processing pass (confirmed against a real completed
# production build's log) -- it was just never captured/parsed, only ever
# eyeballed live via `screen -X hardcopy`/`tail -c`. This reads the
# subprocess's stdout live (bytes, not line-buffered -- krakenuniq mixes
# '\r'-rewritten progress meters with real '\n' lines) and both (a) forwards
# it to this process's own stdout unchanged, so an attached screen/tee'd log
# file sees the exact same output a plain subprocess.run(cmd) always would,
# and (b) parses recognized lines to drive the live TUI's step
# label/percentage. Two specific line shapes (the jellyfish meter and
# "Processed N sequences") repeat at very high frequency -- forwarding EVERY
# occurrence to stdout would flood the log; those two are throttled to at
# most one forwarded line per _FORWARD_THROTTLE_SEC while every other line is
# still forwarded immediately and unthrottled. The TUI itself is still
# updated on every single occurrence regardless of throttling -- only the
# plain-text passthrough is throttled.
# ---------------------------------------------------------------------------

_FORWARD_THROTTLE_SEC = 5.0

_KRAKEN_STAGE_PATTERNS = [
    (re.compile(r"Building taxonomy index"), "krakenuniq-build: building taxonomy index"),
    (re.compile(r"Creating k-mer set \(step \d+ of \d+\)"), "krakenuniq-build: jellyfish k-mer counting"),
    (re.compile(r"K-mer set created\."), "krakenuniq-build: jellyfish k-mer counting -- done"),
    (re.compile(r"Creating taxDB \(step \d+ of \d+\)"), "krakenuniq-build: creating taxonomy DB (taxDB)"),
    (re.compile(r"db_sort: Getting database into memory"), "krakenuniq-build: db_sort -- loading into memory"),
    (re.compile(r"db_sort: Sorting \.\.\."), "krakenuniq-build: db_sort -- sorting k-mers"),
    (re.compile(r"Sorting complete - writing database to disk"),
     "krakenuniq-build: db_sort -- writing sorted database to disk"),
    (re.compile(r"K-mer set sorted\."), "krakenuniq-build: db_sort -- done"),
    (re.compile(r"Building\s+KrakenUniq LCA database \(step \d+ of \d+\)"),
     "krakenuniq-build: set_lcas -- building LCA database"),
    (re.compile(r"LCA database created\."), "krakenuniq-build: set_lcas -- done"),
    (re.compile(r"Getting database\d*\.kdb into memory"),
     "krakenuniq-build: self-check -- loading database for classification"),
    (re.compile(r"Creating database summary report"),
     "krakenuniq-build: writing database.report.tsv"),
]

_KRAKEN_MAPPING_RE = re.compile(r"Reading sequence ID to taxonomy ID mapping.*?got (\d+) mappings")
_KRAKEN_PROCESSED_RE = re.compile(r"Processed (\d+) sequences")
_KRAKEN_CLASSIFIED_RE = re.compile(r"(\d+) sequences classified \(([\d.]+)%\)")
_KRAKEN_JELLYFISH_PCT_RE = re.compile(r"(\d+)%")
_KRAKEN_TOTAL_RE = re.compile(r"Database construction complete\.\s*\[Total:\s*(.+?)\]")


def _parse_kraken_build_chunk(
    text: str,
    state: Dict[str, object],
    display: "LiveBatchDisplay",
    n_expected_seqs: int,
) -> None:
    """Update *state*/*display* from one '\\r' or '\\n'-delimited chunk of
    krakenuniq-build's stdout. Mutates *state* in place (keys: "stage",
    "db_sort_entered" -- whether db_sort's own sorting phase, which has no
    internal progress signal, has been announced honestly to the display)."""
    for rx, label in _KRAKEN_STAGE_PATTERNS:
        if rx.search(text):
            state["stage"] = label
            display.set_db_substage_label(label)
            if "sorting k-mers" in label:
                # db_sort's actual sort pass has no percentage/count output at
                # all in krakenuniq-build's own stdout (confirmed against a
                # real completed build's log) -- clear any stale percentage
                # from the PRIOR substage rather than leaving it visually
                # stuck, and do not fabricate one here.
                display.set_db_substage_progress(None)
            return  # a stage-transition line is never also a progress line
    m = _KRAKEN_MAPPING_RE.search(text)
    if m:
        state["stage"] = f"krakenuniq-build: set_lcas -- taxonomy mapping loaded ({int(m.group(1)):,} mappings)"
        display.set_db_substage_label(state["stage"])
        return
    m = _KRAKEN_PROCESSED_RE.search(text)
    if m and n_expected_seqs > 0:
        n = int(m.group(1))
        pct = 100.0 * min(n, n_expected_seqs) / n_expected_seqs
        display.set_db_substage_progress(pct, f"{n:,} / {n_expected_seqs:,} sequences")
        return
    m = _KRAKEN_CLASSIFIED_RE.search(text)
    if m:
        n, pct = m.group(1), float(m.group(2))
        display.set_db_substage_label("krakenuniq-build: self-check -- classifying library against its own new DB")
        display.set_db_substage_progress(pct, f"{int(n):,} sequences")
        return
    if "jellyfish k-mer counting" in str(state.get("stage", "")):
        m = None
        for m in _KRAKEN_JELLYFISH_PCT_RE.finditer(text):
            pass  # take the LAST %-match on the line -- jellyfish's meter ends with its own running total %
        if m:
            display.set_db_substage_progress(float(m.group(1)))


def _run_krakenuniq_build_live(
    cmd: List[str],
    display: "LiveBatchDisplay",
    n_expected_seqs: int,
    verbose: bool = True,
) -> int:
    """Run krakenuniq-build, forwarding its stdout live (throttled for the
    two highest-frequency progress-line shapes, see module note above) and
    parsing it to drive *display*'s substage label/percentage. Returns the
    process's exit code -- callers still do their own returncode check, this
    never raises on a non-zero exit itself."""
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, bufsize=0)
    state: Dict[str, object] = {"stage": "krakenuniq-build: starting"}
    last_forward: Dict[str, float] = {"jellyfish": 0.0, "processed": 0.0}
    buf = b""
    assert proc.stdout is not None
    try:
        while True:
            chunk = proc.stdout.read(4096)
            if not chunk:
                break
            buf += chunk
            while True:
                # krakenuniq-build interleaves '\r'-rewritten meters with
                # ordinary '\n' lines -- split on whichever comes first.
                idx_n, idx_r = buf.find(b"\n"), buf.find(b"\r")
                candidates = [i for i in (idx_n, idx_r) if i != -1]
                if not candidates:
                    break
                cut = min(candidates)
                raw, buf = buf[:cut], buf[cut + 1:]
                text = raw.decode("utf-8", errors="replace")
                if not text.strip():
                    continue
                _parse_kraken_build_chunk(text, state, display, n_expected_seqs)
                is_jellyfish_meter = bool(_KRAKEN_JELLYFISH_PCT_RE.search(text)) and "%" in text and (
                    "......" in text)
                is_processed = bool(_KRAKEN_PROCESSED_RE.search(text))
                now = time.time()
                if is_jellyfish_meter:
                    if now - last_forward["jellyfish"] < _FORWARD_THROTTLE_SEC:
                        continue
                    last_forward["jellyfish"] = now
                elif is_processed:
                    if now - last_forward["processed"] < _FORWARD_THROTTLE_SEC:
                        continue
                    last_forward["processed"] = now
                if verbose:
                    print(text)
        if buf.strip():
            text = buf.decode("utf-8", errors="replace")
            _parse_kraken_build_chunk(text, state, display, n_expected_seqs)
            if verbose:
                print(text)
    finally:
        proc.stdout.close()
    return proc.wait()


# ---------------------------------------------------------------------------
# fillet build-kraken-db: orchestration
# ---------------------------------------------------------------------------

def build_kraken_db(
    db_dir: str | Path,
    blast_db_dir: str | Path,
    nodes_path: str | Path,
    accession_index_path: str | Path,
    *,
    tier: str = "server",
    tier_override: Optional[KrakenBuildTier] = None,
    threads: Optional[int] = None,
    work_on_disk: bool = True,
    auto_name_db_dir: bool = False,
    db_name_prefix: str = "",
    db_name_suffix: str = "",
    force: bool = False,
    verbose: bool = True,
) -> Dict[str, object]:
    """Build a KrakenUniq screening database from an existing NT BLAST DB
    snapshot, using the ``"kraken-screening"`` ref_mode (see
    :data:`fillet.builddb._REF_MODES`) so the screening library excludes
    predicted sequences and eukaryote nuclear genomes -- KrakenUniq here
    only narrows candidate species for RefKing to expand from afterward, so
    losing strain/subspecies resolution costs nothing.

    Steps: preflight disk-space check -> extract the screening library FASTA
    via :func:`fillet.builddb.extract_sequences_tier_sorted` -> auto-sized
    jellyfish hash -> ``krakenuniq-build [--work-on-disk] --max-db-size ...``
    -> ``krakenuniq-build --clean``.

    The ``krakenuniq-build`` step itself (by far the longest -- see the
    real timing evidence below) runs through :func:`_run_krakenuniq_build_live`
    instead of a plain blocking subprocess call, so its own stdout is parsed
    live and drives a :class:`fillet.batch_display.LiveBatchDisplay` footer
    with real completion percentages where krakenuniq-build's own output
    supports it (jellyfish's "NN%" hash-counting meter, a live "Processed N
    sequences" count during ``set_lcas``, the final self-check ``classify``
    pass) -- see :func:`_parse_kraken_build_chunk` for the exact stage
    patterns matched. Steps with no internal progress signal to parse (e.g.
    ``db_sort``'s own sort pass) fall back to an honest elapsed-time-only
    display rather than a fabricated percentage.

    ``work_on_disk`` (default True, matching the original behavior): when
    True, passes ``--work-on-disk`` to krakenuniq-build, which disables its
    default RAM-resident (``-M``) mode for EVERY build step, not just the one
    it was originally added to protect -- this was carried over unconditionally
    after a real OOM crash history at the abandoned ~22TB unshrunk full-NT
    scale (genuinely un-RAM-able), but was never validated at the much
    smaller, already-``--max-db-size``-capped tiers this tool actually ships
    (`workstation`=180GB, `server`=700GB), which comfortably fit in a
    typical ~1-2TB-RAM host.

    **Real production evidence (2026-09-09), not just a preliminary
    investigation anymore**: a full-scale, correctly-mapped (post
    seqid2taxid.map fix) production build run with ``work_on_disk=False``
    finished its ``set_lcas`` step in ~7h15m for 3,273,146 sequences --
    roughly **~66x faster per-sequence** than the earlier, withdrawn
    ``kraken_mediumscale_test_v2`` reference point (``work_on_disk=True``,
    55h58m for 381,169 sequences). This resolves the direction of the
    earlier "two independent analyses disagreed" finding -- RAM-resident
    mode really is dramatically faster for ``set_lcas``, not just possibly
    so. **What's still NOT resolved**: this is one data point at one scale,
    on one host, with the resulting k-mer database (~730GB) comfortably
    fitting in that host's RAM (~2TB) -- it says nothing about behavior when
    the database does NOT comfortably fit, which is exactly the scenario
    ``--work-on-disk`` exists to handle safely. The default has deliberately
    NOT been flipped based on this one favorable result; that's a separate
    decision, not made here. Set ``False`` to try RAM-resident mode -- only
    do this with real host RAM sized against the resulting k-mer database
    (see ``KrakenBuildTier``'s own docstring for the measured ~1.01x
    peak-RAM-to-k-mer-DB-size ratio, now confirmed twice), not blindly.

    ``auto_name_db_dir`` (default False, fully backward compatible): when
    True, *db_dir* is treated as a PARENT directory, and the actual build
    directory is auto-named ``{db_dir}/{db_name_prefix}_KrakenUniq-
    RefKingKeep_NT{snapshot_date}_{db_name_suffix}`` (see
    :func:`fillet.manifest.generate_kraken_db_name`) using the real NT
    snapshot date from :func:`fillet.manifest.get_nt_snapshot_date` --
    deliberately NOT *blast_db_dir*'s own directory name or today's date,
    since either can silently diverge from the data actually being used
    (real example, 2026-09-07: a directory named ``2026-07-27`` contained an
    NT snapshot whose own BLAST DB metadata reports ``Date: Jul 20, 2026``).
    Raises :class:`fillet.manifest.UnresolvableNtSnapshotDateError` if the
    real date can't be determined -- auto-naming without a trustworthy date
    would defeat its own purpose, so this fails loud rather than silently
    falling back to today's date. When False (default), *db_dir* is used
    exactly as given, unchanged from prior behavior.

    With ``auto_name_db_dir`` on and the default empty prefix/suffix, the
    resulting directory name is fully deterministic from the NT snapshot
    date alone -- a second run against the same snapshot would otherwise
    land in the exact same directory. Before doing any real work (extraction,
    ``seqid2taxid.map``, ``krakenuniq-build``), this function checks whether
    the resolved *db_dir* already contains output from a previous build
    (:func:`_find_existing_kraken_build_artifacts`) and raises
    :class:`ExistingBuildDirectoryError` if so, unless ``force=True`` --
    otherwise ``mkdir(exist_ok=True)`` would succeed silently,
    ``seqid2taxid.map`` would be reopened ``"w"`` (silently truncating a
    prior one), and ``krakenuniq-build --build`` would re-run on top of
    whatever partial/complete state (potentially a ~20-24h build) was
    already there. This check applies regardless of ``auto_name_db_dir``
    -- an explicit, reused ``--db-dir`` hits the same risk.

    ``force`` (default False): bypass the existing-build-directory check
    above and proceed anyway.
    """
    db_dir = Path(db_dir)
    resolved_tier = resolve_kraken_build_tier(tier, tier_override)

    # Best-effort, not required: improves the manifest's citable build_id to
    # use the real NT snapshot date instead of the build's own run date (see
    # generate_build_id's docstring for why that distinction matters). Never
    # blocks the build over this alone -- see auto_name_db_dir above for the
    # one case where an unresolvable date SHOULD stop the build.
    try:
        nt_snapshot_date = get_nt_snapshot_date(blast_db_dir)
    except UnresolvableNtSnapshotDateError as exc:
        if auto_name_db_dir:
            raise
        if verbose:
            print(f"NOTE: could not determine the real NT snapshot date ({exc}) -- "
                  f"the build manifest's build_id will use the build date instead.")
        nt_snapshot_date = None

    if auto_name_db_dir:
        db_dir = db_dir / generate_kraken_db_name(nt_snapshot_date, db_name_prefix, db_name_suffix)
        if verbose:
            print(f"Auto-named build directory: {db_dir}")

    # Fail loud before doing ANY real work (extraction, seqid2taxid.map,
    # krakenuniq-build) if db_dir already holds output from a previous
    # build -- see ExistingBuildDirectoryError's own docstring for why this
    # matters most with auto_name_db_dir (fully deterministic naming from
    # the snapshot date alone) but is checked unconditionally, since an
    # explicit reused --db-dir hits the identical silent-overwrite risk.
    existing_artifacts = _find_existing_kraken_build_artifacts(db_dir)
    if existing_artifacts and not force:
        raise ExistingBuildDirectoryError(
            f"{db_dir} already contains output from a previous build "
            f"({', '.join(existing_artifacts)}) -- refusing to proceed and "
            f"silently overwrite/re-run into it (a prior build here may "
            f"represent ~20-24h of work). Pass force=True (--force on the "
            f"CLI) if you really want to rebuild in this exact directory."
        )
    if existing_artifacts and force and verbose:
        print(f"WARNING: {db_dir} already contains output from a previous "
              f"build ({', '.join(existing_artifacts)}) -- proceeding anyway "
              f"because force=True was passed. This may overwrite/corrupt "
              f"that prior build.")

    space = check_disk_space(db_dir, resolved_tier.est_disk_gb)
    if not space["sufficient"]:
        raise InsufficientDiskSpaceError(
            f"Tier {resolved_tier.name!r} needs an estimated "
            f"{resolved_tier.est_disk_gb}GB free at {db_dir}, but only "
            f"{space['free_gb']:.0f}GB is available. Choose a smaller tier "
            f"or free up space before retrying."
        )

    db_dir.mkdir(parents=True, exist_ok=True)
    library_dir = db_dir / "library" / "added"
    library_dir.mkdir(parents=True, exist_ok=True)
    library_fasta = library_dir / "nt_screening.fna"

    # 80%-of-CPU default, matching cli.py's own _DEFAULT_THREADS convention
    # exactly (including its `or 4` fallback) -- os.cpu_count() can return
    # None on some containerized/restricted platforms, which would otherwise
    # crash this with "unsupported operand type(s) for *: 'NoneType' and 'float'".
    n_threads = threads or max(4, int((os.cpu_count() or 4) * 0.8))
    n_top_steps = 6  # extract, seqid2taxid.map, krakenuniq-build, functional check, clean, manifest

    if verbose:
        _print_db_tool_header("fillet build-kraken-db", [
            ("Target", [
                ("Build directory", str(db_dir)),
                ("BLAST DB source", str(blast_db_dir)),
                ("NT snapshot date", nt_snapshot_date or "(unresolved -- using build date)"),
                ("Taxonomy nodes", str(nodes_path)),
            ]),
            ("Build tier", [
                ("Tier", resolved_tier.name),
                ("max-db-size", f"{resolved_tier.max_db_size_gb}GB" if resolved_tier.max_db_size_gb
                    else "unlimited (no shrink)"),
                ("Estimated disk needed", f"{resolved_tier.est_disk_gb:,}GB"),
                ("work_on_disk", "yes (--work-on-disk, disk-backed)" if work_on_disk
                    else "no (RAM-resident -M mode)"),
                ("Threads", str(n_threads)),
            ]),
            ("System", [("Resources", _system_resources_line())]),
        ])

    display = LiveBatchDisplay(n_samples=1, verbose=verbose)
    display.start()
    display.set_phase(1, 1, "fillet build-kraken-db", n_samples=0)
    try:
        step_n = 1
        label = f"[{step_n}/{n_top_steps}] Extracting screening library (blastdbcmd)"
        display.set_db_substage(label, watch=[str(library_fasta)], total=n_top_steps)
        if verbose:
            print(f"{label} to {library_fasta} ...")
        # Load the accession index ONCE (a full pass takes ~15min at
        # production NT scale) and reuse it both to enumerate every taxid and
        # as extract_sequences_tier_sorted's preloaded_per_taxid -- passing
        # index_path instead would make the function reload the same
        # ~130M-row index a second time for no benefit, since the taxid set
        # IS the index's own full taxid set at this (whole-NT, not
        # per-project-subset) scale.
        per_taxid = load_nt_accession_index(accession_index_path)
        all_taxids = set(per_taxid.keys())

        # expand_taxids() (used for per-project LAST reference building)
        # excludes taxid 81077 "artificial sequences" (cloning vectors,
        # synthetic genes -- never a legitimate ancient-DNA reference) and
        # all its descendants. This whole-NT extraction doesn't go through
        # expand_taxids() at all (there's no BFS from a seed set -- every
        # taxid with a real NT record is already a "seed"), so that
        # exclusion has to be applied explicitly here too, or ~47K
        # synthetic-construct accessions silently leak into the screening DB.
        children = load_taxonomy_children(nodes_path)
        synthetic = _bfs_descendants([ARTIFICIAL_SEQUENCES_ROOT_TAXID], children)
        n_synthetic_excluded = len(all_taxids & synthetic)
        all_taxids -= synthetic
        if verbose and n_synthetic_excluded:
            print(f"Excluded {n_synthetic_excluded:,} synthetic-construct taxids "
                  f"(taxid {ARTIFICIAL_SEQUENCES_ROOT_TAXID} subtree).")

        taxon_kingdoms = build_taxon_kingdom_map_from_nodes(all_taxids, nodes_path)
        accession_taxid_map: Dict[str, str] = {}
        n_seqs, dark_taxids = extract_sequences_tier_sorted(
            taxids=all_taxids,
            blast_db_dir=blast_db_dir,
            output_fasta=library_fasta,
            ref_mode="kraken-screening",
            preloaded_per_taxid=per_taxid,
            taxon_kingdoms=taxon_kingdoms,
            verbose=verbose,
            accession_taxid_out=accession_taxid_map,
        )
        if verbose:
            print(f"Screening library: {n_seqs:,} sequences "
                  f"({len(dark_taxids):,} taxids had no qualifying sequence).")

        # krakenuniq-build cannot infer a seqid2taxid.map for a library it
        # didn't create itself via its own --add-to-library mechanism (that
        # mechanism is what normally writes the *.map sidecar files
        # build_db.sh auto-discovers via `find -name '*.map'`) -- without
        # this, set_lcas gets 0 real taxid mappings and silently completes
        # with every sequence "unclassified". Confirmed real, not
        # hypothetical: the 2026-09-07 end-to-end validation build hit
        # exactly this, discovered only because it self-reported
        # "3,273,146 sequences unclassified (100.00%)" in
        # database.report.tsv -- every KrakenUniq DB build_kraken_db() had
        # ever produced before this fix carries the same defect. The map's
        # key must exactly match the FASTA header token blastdbcmd wrote
        # (">%a|taxid:%T", i.e. "ACCESSION|taxid:N" with no separating
        # space), confirmed against krakenuniq's own error text ("Didn't
        # find taxonomy ID mapping for sequence ACCESSION|taxid:N").
        step_n += 1
        seqid2taxid_path = db_dir / "seqid2taxid.map"
        label = f"[{step_n}/{n_top_steps}] Writing seqid2taxid.map"
        display.set_db_substage(label, watch=[str(seqid2taxid_path)])
        if verbose:
            print(label + " ...")
        with open(seqid2taxid_path, "w") as fh:
            for accession, taxid in accession_taxid_map.items():
                fh.write(f"{accession}|taxid:{taxid}\t{taxid}\n")
        if verbose:
            print(f"Wrote {len(accession_taxid_map):,} accession->taxid mappings "
                  f"to {seqid2taxid_path}")

        krakenuniq_build = shutil.which("krakenuniq-build")
        if krakenuniq_build is None:
            raise RuntimeError(
                "krakenuniq-build not found in PATH. Install KrakenUniq "
                "(https://github.com/fbreitwieser/krakenuniq) before running "
                "'fillet build-kraken-db'."
            )

        # krakenuniq-build's own build_db.sh (v1.0.4-4) references
        # $JELLYFISH_BIN unguarded under `set -u` -- when --jellyfish-bin is
        # never passed at all, the variable is never declared, so the
        # script's own "default to plain 'jellyfish' if empty" fallback line
        # crashes with "unbound variable" instead of reaching it. This is
        # real, not hypothetical: this exact unbound-variable crash is what a
        # real end-to-end validation run hit 2026-09-07 (see
        # project_krakenuniq_screening_reduction_and_dbtools_2026-09-03
        # memory) -- build_kraken_db() had never actually been run for real
        # before that, only unit-tested with mocked subprocess calls, so this
        # bug went uncaught since the function was first written. Must be
        # resolved via shutil.which() the same way krakenuniq_build itself
        # is, not left to krakenuniq-build's own broken fallback.
        jellyfish_bin = shutil.which("jellyfish")
        if jellyfish_bin is None:
            raise RuntimeError(
                "jellyfish (Jellyfish 1, required by krakenuniq-build) not found "
                "in PATH. Install it before running 'fillet build-kraken-db'."
            )

        hash_size = compute_jellyfish_hash_size()

        step_n += 1
        label = f"[{step_n}/{n_top_steps}] Running krakenuniq-build"
        display.set_db_substage(label, watch=[
            str(db_dir / "database.jdb"), str(db_dir / "database0.kdb"), str(db_dir / "database.kdb"),
        ])
        if verbose:
            print(f"{label} (tier={resolved_tier.name}, "
                  f"max_db_size={resolved_tier.max_db_size_gb or 'unlimited'}GB, "
                  f"threads={n_threads}) -- internal stage/progress parsed live below "
                  f"(jellyfish/db_sort/set_lcas/self-check), each high-frequency progress "
                  f"line throttled to one forwarded print per {_FORWARD_THROTTLE_SEC:.0f}s; "
                  f"the live TUI footer updates on every occurrence regardless.")
        # Deliberately NOT passing --taxids-for-genomes/--taxids-for-sequences:
        # despite the names, these don't mean "read taxid from header" -- per
        # krakenuniq-build --help they assign brand-new synthetic per-genome/
        # per-sequence taxids (starting at 1 billion) LAYERED ON TOP of an
        # existing real seqid2taxid.map, for finer-than-species resolution. A
        # coarse screening DB (candidate narrowing only, RefKing does the real
        # reference selection afterward) has no use for that resolution, and
        # passing them compounded the empty-map bug above: with no real map to
        # build on, krakenuniq-build immediately hit "No ID mappings present!!"
        # for every sequence rather than falling back to the real per-taxid
        # mapping our seqid2taxid.map now provides directly.
        cmd = [
            krakenuniq_build, "--db", str(db_dir), "--build",
            "--threads", str(n_threads), "--kmer-len", "31",
            "--jellyfish-hash-size", str(hash_size),
            "--jellyfish-bin", jellyfish_bin,
        ]
        if work_on_disk:
            cmd.append("--work-on-disk")
        if resolved_tier.max_db_size_gb > 0:
            cmd += ["--max-db-size", str(resolved_tier.max_db_size_gb)]
        returncode = _run_krakenuniq_build_live(cmd, display, n_seqs, verbose=verbose)
        if returncode != 0:
            raise RuntimeError(f"krakenuniq-build exited with code {returncode}")

        # Real functional check, not just rc=0 (see
        # project_v1_roadmap_2026-08-12 memory -- this exact gap is what let
        # the empty-seqid2taxid.map bug ship unnoticed through a full 15h
        # build). krakenuniq-build's own database.report.tsv always includes
        # an "unclassified" row (taxID 0) -- a correctly-mapped library
        # should have this near 0%; a handful of accessions blastdbcmd itself
        # couldn't resolve a taxid for (confirmed real, ~0.0002% of a real
        # full-NT-scope library) is expected, so this only fails loud on a
        # gross, bug-scale failure, not a fussy 0% requirement.
        step_n += 1
        label = f"[{step_n}/{n_top_steps}] Verifying build classified successfully"
        display.set_db_substage(label)
        if verbose:
            print(label + " ...")
        _check_build_classified_sequences(db_dir)

        # krakenuniq-build --clean (below) deletes seqid2taxid.map -- capture
        # its fingerprint now, while it still exists, so build_kraken_manifest()
        # can record real evidence instead of an always-"exists: false" stub
        # (see build_kraken_manifest's own seqid2taxid_fingerprint docstring).
        seqid2taxid_fingerprint = _fingerprint_file(db_dir / "seqid2taxid.map")

        step_n += 1
        label = f"[{step_n}/{n_top_steps}] Cleaning build artifacts (--clean)"
        display.set_db_substage(label)
        if verbose:
            print(label + " ...")
        try:
            subprocess.run([krakenuniq_build, "--db", str(db_dir), "--clean"], check=True)
        except subprocess.CalledProcessError as exc:
            # Converted to a clean RuntimeError rather than letting
            # CalledProcessError propagate as a raw traceback -- matching
            # how the --build step's own failure is already handled above
            # (returncode != 0 -> RuntimeError), not this cleanup step's
            # own separate, uncaught exception type.
            raise RuntimeError(
                f"krakenuniq-build --clean exited with code {exc.returncode} "
                f"-- the build itself (--build step) already completed and "
                f"was verified classified successfully above, but cleanup of "
                f"intermediate build artifacts under {db_dir} failed. The "
                f"database (database.kdb) is likely still usable alongside "
                f"leftover intermediates; investigate before retrying."
            ) from exc

        # krakenuniq-build's own --clean does not remove database0.kdb (the
        # pre-finalization intermediate copy of database.kdb) -- confirmed
        # via a real production build where it survived as a byte-identical
        # but separate-inode ~730GB file, inflating post-clean disk footprint
        # to ~1.9x the final DB size instead of the intended ~1.2x. Remove it
        # ourselves; safe here since _check_build_classified_sequences()
        # above already confirmed database.kdb (the finalized file --clean
        # keeps) is real and correctly built.
        stale_db0 = db_dir / "database0.kdb"
        if stale_db0.exists():
            display.set_db_substage_label(label + "  ·  removing stale database0.kdb")
            if verbose:
                print(f"Removing stale build intermediate: {stale_db0}")
            stale_db0.unlink()

        step_n += 1
        label = f"[{step_n}/{n_top_steps}] Writing build manifest"
        display.set_db_substage(label)
        manifest = build_kraken_manifest(
            db_dir, tier=resolved_tier, nodes_path=nodes_path,
            n_library_sequences=n_seqs, n_dark_taxids=len(dark_taxids),
            n_synthetic_excluded=n_synthetic_excluded,
            hash_size=hash_size, threads=n_threads,
            work_on_disk=work_on_disk, nt_snapshot_date=nt_snapshot_date,
            seqid2taxid_fingerprint=seqid2taxid_fingerprint,
        )
        manifest_path = manifest.write(db_dir)
        if verbose:
            print(f"Build manifest: {manifest.build_id} -> {manifest_path}")
    finally:
        display.stop()

    return {
        "db_dir": db_dir,
        "tier": resolved_tier.name,
        "n_library_sequences": n_seqs,
        "n_dark_taxids": len(dark_taxids),
        "manifest": manifest,
        "manifest_path": manifest_path,
    }
