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
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional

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
)

log = logging.getLogger("fillet.dbfetch")


# ---------------------------------------------------------------------------
# fillet download-nt
# ---------------------------------------------------------------------------

def download_nt(
    outdir: str | Path,
    *,
    verbose: bool = True,
    skip_index: bool = False,
    skip_healthcheck: bool = False,
) -> Dict[str, object]:
    """Download/update the NT BLAST database and prepare it for Fillet use.

    Wraps NCBI's own ``update_blastdb.pl`` for the actual transfer --
    deliberately not reimplemented here. That tool already handles
    multi-volume download, decompression, and resuming a partial/interrupted
    download; redoing that logic badly would be a worse outcome than a thin
    wrapper around a tool NCBI maintains for exactly this purpose.

    After the download, automatically builds the accession index
    (:func:`build_nt_accession_index`) and runs a per-volume integrity check
    (:func:`check_blast_db_integrity`) so a user gets one verified,
    ready-to-use snapshot from one command instead of three manual steps
    plus an unverified assumption that the download succeeded cleanly.

    Returns a dict with keys ``outdir``, ``accession_index_path``,
    ``healthcheck`` (the :func:`check_blast_db_integrity` result dict, or
    None if skipped).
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

    if verbose:
        print(f"Downloading NT BLAST database to {outdir} via update_blastdb.pl ...")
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
        if verbose:
            print("Building NT accession index ...")
        accession_index_path = outdir / "nt_accession_index.tsv.gz"
        build_nt_accession_index(outdir, output_path=accession_index_path, verbose=verbose)

    healthcheck: Optional[Dict[str, object]] = None
    if not skip_healthcheck:
        if verbose:
            print("Verifying BLAST DB integrity (per-volume sample) ...")
        healthcheck = check_blast_db_integrity(
            outdir,
            per_volume_samples=3,
            verbose=verbose,
        )
        if verbose:
            print(format_db_healthcheck_report(healthcheck))
        if not healthcheck.get("passed", True) and not healthcheck.get("error"):
            log.warning(
                "NT download completed but the integrity check FAILED -- see "
                "the report above. Do not build a KrakenUniq or LAST "
                "reference DB from this snapshot until this is resolved."
            )

    manifest = build_nt_manifest(
        outdir, accession_index_path=accession_index_path, healthcheck=healthcheck,
    )
    manifest_path = manifest.write(outdir)
    if verbose:
        print(f"Build manifest: {manifest.build_id} -> {manifest_path}")

    return {
        "outdir": outdir,
        "accession_index_path": accession_index_path,
        "healthcheck": healthcheck,
        "manifest": manifest,
        "manifest_path": manifest_path,
    }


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

    VALUES DERIVED FROM ONE REAL BUILD (2026-09-05): ``kraken_mediumscale_test_v2``
    (25,674,547,914 keys / 381,169 sequences / a 308GB unshrunk k-mer database,
    ~1/72nd of the ~22TB full-NT scale abandoned earlier as unbuildable) measured:

    - Peak RSS during ``db_sort`` (step 3, the higher of the two OOM-risk steps):
      310.9GB -- **~1.01x** the final k-mer database size.
    - Peak RSS during ``set_lcas`` (step 6): 293.1GB -- ~0.95x the k-mer DB size.
    - Peak on-disk footprint with intermediates NOT cleaned up (this test did not
      pass ``--clean``): ``database.jdb`` (jellyfish output, 308GB) +
      ``database0.kdb`` (308GB) + the finalized ``database.kdb`` copy (308GB) +
      ``database.idx`` (8.6GB) + the extracted reference library (61GB) --
      **~3.2x** the k-mer database size. Real ``build_kraken_db()`` calls always
      pass ``--clean``, which should remove the jellyfish/intermediate ``.kdb``
      duplicates and bring steady-state disk down to roughly ~1.2x -- not
      independently verified here, since this specific test didn't exercise
      ``--clean``, so ``est_disk_gb`` below stays conservative (sized off the
      uncleaned ~3.2x peak, since a preflight check failing safe on disk space
      is far cheaper than running out of disk 50+ hours into a build).
    - Total wall-clock time was dominated overwhelmingly by ``set_lcas``
      (55h58m of a ~60h total build) and correlated more with erratic host/NFS
      I/O conditions (see project_kraken_build_performance_it_concern_2026-09-04
      memory) than cleanly with k-mer database size -- ``est_time`` below is
      intentionally left as a wide, hedged range rather than a false-precision
      number extrapolated from RAM/disk ratios.

    Tier boundaries below apply the RAM ratio (~1.01x) to each tier's stated
    RAM envelope with a safety margin, then derive ``est_disk_gb`` from the
    disk ratio (~3.2x). This is **one real data point at one scale**, not
    independently measured at each tier's own scale -- treat as a grounded
    starting recommendation pending broader validation, not a final answer.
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
                     "RAM, ~700GB+ free disk). Loses the most k-mer "
                     "resolution of the three tiers.",
        # 180 * ~3.2x measured (uncleaned) disk ratio, rounded up.
        est_disk_gb=700,
        est_time="Real measured total build time at 1/72nd this scale was "
                  "~60h (dominated by set_lcas, ~56h of it) on a host with "
                  "documented erratic NFS I/O -- treat as at least many "
                  "hours to multiple days, not a tight range; a quieter "
                  "host or smaller sequence count may be faster but this "
                  "isn't independently measured at this tier's scale.",
    ),
    "server": KrakenBuildTier(
        name="server",
        # 700GB target -> ~707GB peak RSS at ~1.01x, leaving headroom under
        # a ~1TB lab-server RAM envelope.
        max_db_size_gb=700,
        description="Moderate shrink for a lab server (~1TB RAM, ~2.5TB+ "
                     "free disk). Reasonable default starting point.",
        # 700 * ~3.2x measured (uncleaned) disk ratio, rounded up.
        est_disk_gb=2_500,
        est_time="Same caveat as workstation -- real measured total build "
                  "time at 1/72nd this scale was ~60h dominated by "
                  "set_lcas; expect at least many hours to multiple days, "
                  "not independently measured at this tier's scale.",
    ),
    "hpc": KrakenBuildTier(
        name="hpc",
        max_db_size_gb=0,         # 0 = no shrink, full build
        description="No k-mer-set shrink -- full-resolution DB. Peak RAM "
                     "needed is roughly equal to the final (unshrunk) "
                     "k-mer database size (measured ~1.01x ratio at "
                     "1/72nd scale) -- at full-NT scale (the ~22TB k-mer "
                     "set of the abandoned production rebuild) that's on "
                     "the order of tens of TB of RAM, which is exactly "
                     "why that build was abandoned as impractical. Only "
                     "use this tier if your infrastructure's RAM genuinely "
                     "matches your target --max-db-size.",
        # The abandoned full-NT attempt observed ~40TB of disk peak; the
        # measured ~3.2x disk ratio extrapolated to a ~22TB k-mer set
        # predicts more like ~70TB -- the two don't agree closely (the
        # abandoned build may never have reached its own final-copy/cp
        # phase before being abandoned, i.e. that 40TB may itself have been
        # a partial, not true, peak). Sized off the higher, ratio-based
        # estimate since under-provisioning disk mid-build is the costlier
        # failure mode.
        est_disk_gb=70_000,
        est_time="Real full-NT-scale attempts were abandoned before "
                  "completing (see project_krakenuniq memory) -- no real "
                  "completed-build time exists at this scale. Expect "
                  "multiple days at minimum, likely much longer given "
                  "set_lcas dominated even the much smaller 1/72nd-scale "
                  "test at ~56 hours.",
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
    require silencing --build's live progress output to capture."""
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
            reads = int(fields[1])
            tax_name = fields[8]
            total_reads += reads
            if tax_name == "unclassified":
                unclassified_reads += reads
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

    ``work_on_disk`` (default True, matching the original behavior): when
    True, passes ``--work-on-disk`` to krakenuniq-build, which disables its
    default RAM-resident (``-M``) mode for EVERY build step, not just the one
    it was originally added to protect -- this was carried over unconditionally
    after a real OOM crash history at the abandoned ~22TB unshrunk full-NT
    scale (genuinely un-RAM-able), but was never validated at the much
    smaller, already-``--max-db-size``-capped tiers this tool actually ships
    (`workstation`=180GB, `server`=700GB), which comfortably fit in a
    typical ~1-2TB-RAM host. Real investigation (2026-09-06, see
    project_krakenuniq_screening_reduction_and_dbtools_2026-09-03 memory)
    found evidence (not yet fully conclusive -- see that memory for the real,
    unresolved disagreement between two independent analyses) that
    RAM-resident mode may be dramatically faster for the ``set_lcas`` step
    specifically, since its per-k-mer random-access lookup/update pattern is
    a poor fit for network-filesystem-backed disk I/O. Set ``False`` to try
    RAM-resident mode -- only do this with real host RAM sized against the
    resulting k-mer database (see ``KrakenBuildTier``'s own docstring for the
    measured ~1.01x peak-RAM-to-k-mer-DB-size ratio), not blindly.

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

    if verbose:
        print(f"Extracting KrakenUniq screening library (ref_mode=kraken-screening) "
              f"to {library_fasta} ...")
    # Load the accession index ONCE (a full pass takes ~15min at production
    # NT scale) and reuse it both to enumerate every taxid and as
    # extract_sequences_tier_sorted's preloaded_per_taxid -- passing
    # index_path instead would make the function reload the same ~130M-row
    # index a second time for no benefit, since the taxid set IS the index's
    # own full taxid set at this (whole-NT, not per-project-subset) scale.
    per_taxid = load_nt_accession_index(accession_index_path)
    all_taxids = set(per_taxid.keys())

    # expand_taxids() (used for per-project LAST reference building) excludes
    # taxid 81077 "artificial sequences" (cloning vectors, synthetic genes --
    # never a legitimate ancient-DNA reference) and all its descendants. This
    # whole-NT extraction doesn't go through expand_taxids() at all (there's
    # no BFS from a seed set -- every taxid with a real NT record is already
    # a "seed"), so that exclusion has to be applied explicitly here too, or
    # ~47K synthetic-construct accessions silently leak into the screening DB.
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

    # krakenuniq-build cannot infer a seqid2taxid.map for a library it didn't
    # create itself via its own --add-to-library mechanism (that mechanism is
    # what normally writes the *.map sidecar files build_db.sh auto-discovers
    # via `find -name '*.map'`) -- without this, set_lcas gets 0 real taxid
    # mappings and silently completes with every sequence "unclassified".
    # Confirmed real, not hypothetical: the 2026-09-07 end-to-end validation
    # build hit exactly this, discovered only because it self-reported
    # "3,273,146 sequences unclassified (100.00%)" in database.report.tsv --
    # every KrakenUniq DB build_kraken_db() had ever produced before this fix
    # carries the same defect. The map's key must exactly match the FASTA
    # header token blastdbcmd wrote (">%a|taxid:%T", i.e. "ACCESSION|taxid:N"
    # with no separating space), confirmed against krakenuniq's own error
    # text ("Didn't find taxonomy ID mapping for sequence ACCESSION|taxid:N").
    seqid2taxid_path = db_dir / "seqid2taxid.map"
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

    # krakenuniq-build's own build_db.sh (v1.0.4-4) references $JELLYFISH_BIN
    # unguarded under `set -u` -- when --jellyfish-bin is never passed at all,
    # the variable is never declared, so the script's own "default to plain
    # 'jellyfish' if empty" fallback line crashes with "unbound variable"
    # instead of reaching it. This is real, not hypothetical: this exact
    # unbound-variable crash is what a real end-to-end validation run hit
    # 2026-09-07 (see project_krakenuniq_screening_reduction_and_dbtools_
    # 2026-09-03 memory) -- build_kraken_db() had never actually been run for
    # real before that, only unit-tested with mocked subprocess calls, so
    # this bug went uncaught since the function was first written. Must be
    # resolved via shutil.which() the same way krakenuniq_build itself is,
    # not left to krakenuniq-build's own broken fallback.
    jellyfish_bin = shutil.which("jellyfish")
    if jellyfish_bin is None:
        raise RuntimeError(
            "jellyfish (Jellyfish 1, required by krakenuniq-build) not found "
            "in PATH. Install it before running 'fillet build-kraken-db'."
        )

    hash_size = compute_jellyfish_hash_size()
    n_threads = threads or max(1, int(os.cpu_count() * 0.8))  # 80%-of-CPU default, matching Fillet convention elsewhere

    if verbose:
        print(f"Running krakenuniq-build (tier={resolved_tier.name}, "
              f"max_db_size={resolved_tier.max_db_size_gb or 'unlimited'}GB, "
              f"threads={n_threads}) ...")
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
    proc = subprocess.run(cmd)
    if proc.returncode != 0:
        raise RuntimeError(f"krakenuniq-build exited with code {proc.returncode}")

    # Real functional check, not just rc=0 (see project_v1_roadmap_2026-08-12
    # memory -- this exact gap is what let the empty-seqid2taxid.map bug ship
    # unnoticed through a full 15h build). krakenuniq-build's own
    # database.report.tsv always includes an "unclassified" row (taxID 0) --
    # a correctly-mapped library should have this near 0%; a handful of
    # accessions blastdbcmd itself couldn't resolve a taxid for (confirmed
    # real, ~0.0002% of a real full-NT-scope library) is expected, so this
    # only fails loud on a gross, bug-scale failure, not a fussy 0%
    # requirement.
    _check_build_classified_sequences(db_dir)

    if verbose:
        print("Cleaning build artifacts ...")
    subprocess.run([krakenuniq_build, "--db", str(db_dir), "--clean"], check=True)

    manifest = build_kraken_manifest(
        db_dir, tier=resolved_tier, nodes_path=nodes_path,
        n_library_sequences=n_seqs, n_dark_taxids=len(dark_taxids),
        n_synthetic_excluded=n_synthetic_excluded,
        hash_size=hash_size, threads=n_threads,
        work_on_disk=work_on_disk, nt_snapshot_date=nt_snapshot_date,
    )
    manifest_path = manifest.write(db_dir)
    if verbose:
        print(f"Build manifest: {manifest.build_id} -> {manifest_path}")

    return {
        "db_dir": db_dir,
        "tier": resolved_tier.name,
        "n_library_sequences": n_seqs,
        "n_dark_taxids": len(dark_taxids),
        "manifest": manifest,
        "manifest_path": manifest_path,
    }
