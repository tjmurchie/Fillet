"""Build manifests for Fillet's external reference database artifacts.

A manifest is a small JSON sidecar recording exactly how a database artifact
(NT BLAST DB snapshot, KrakenUniq screening DB, ...) was built: source/tool
versions, build parameters, exclusions applied, size, and a citable build ID
-- e.g. "Fillet v1.0.0, database build FILLET-KRAKEN-2026-09-03-a3f9c1e2".

This is Phase 1 of a two-phase reproducibility feature (build-time manifest
generation only). Phase 2 -- tying build IDs to samples and surfacing them in
the GUI -- is a separate, larger effort and not started.

Reuses :func:`fillet.versions.collect_versions` for tool/source versions
rather than re-detecting them here.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
from dataclasses import dataclass, field, asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional

from .versions import collect_versions

MANIFEST_FILENAME = "fillet_manifest.json"

# Files above this size get a size+mtime fingerprint only, not a full SHA-256
# -- hashing a multi-TB database.kdb/database.jdb would take hours for no
# real benefit here. 2 GiB comfortably covers metadata files (taxDB,
# database.idx, seqid2taxid.map, the accession index) while skipping the
# large data files.
_HASH_MAX_BYTES = 2 * 1024 ** 3


def _now_iso() -> str:
    return datetime.now(timezone.utc).isoformat()


def _sha256_file(path: Path) -> Optional[str]:
    try:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()
    except OSError:
        return None


def _fingerprint_file(path: Path) -> Dict[str, Any]:
    """{exists, size_bytes, mtime, sha256} for one file.

    sha256 is None for files larger than _HASH_MAX_BYTES -- see that
    constant's comment. Callers should treat a None sha256 as "use
    size_bytes + mtime as the practical fingerprint instead", the same
    tradeoff :func:`fillet.builddb._blast_db_dir_fingerprint` already makes
    for BLAST DB directories.
    """
    try:
        st = path.stat()
    except OSError:
        return {"exists": False}
    size = st.st_size
    return {
        "exists": True,
        "size_bytes": size,
        "mtime": datetime.fromtimestamp(st.st_mtime, tz=timezone.utc).isoformat(),
        "sha256": _sha256_file(path) if size <= _HASH_MAX_BYTES else None,
    }


class UnresolvableNtSnapshotDateError(RuntimeError):
    """Raised by :func:`get_nt_snapshot_date` when the real NT snapshot date
    can't be determined from the BLAST DB's own metadata or a safe
    directory-name fallback."""


_BLASTDBCMD_INFO_DATE_RE = re.compile(r"Date:\s+([A-Z][a-z]{2}\s+\d{1,2},\s+\d{4})")
_ISO_DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")


def get_nt_snapshot_date(blast_db_dir: str | Path, db_name: str = "nt") -> str:
    """Return the real NT BLAST DB snapshot date as an ISO ``YYYY-MM-DD`` string.

    Deliberately does NOT trust *blast_db_dir*'s own directory name, or
    "today" (the day a build happens to run), as the snapshot date -- both
    can silently diverge from the real underlying data. Concretely observed
    in production (2026-09-07): a directory named ``2026-07-27`` (the day
    someone ran the download) actually contains an NT snapshot whose own
    BLAST DB metadata reports ``Date: Jul 20, 2026`` -- a full week earlier.

    Primary source: ``blastdbcmd -db <db_name> -info``'s own ``Date:`` line,
    which real BLAST DB volumes carry as formatting metadata regardless of
    how the containing directory is named or when it happens to be
    inspected. This is the same real date whether Fillet downloaded this NT
    snapshot itself (``fillet download-nt``) or a user pointed
    ``--blast-db-dir`` at their own pre-existing copy -- both workflows get
    identical, correct behavior with no special-casing.

    Falls back to *blast_db_dir*'s own name if it's already a bare
    ``YYYY-MM-DD`` (lower confidence -- logged, not silent) when
    ``blastdbcmd`` isn't available or doesn't report a usable date, then
    raises :class:`UnresolvableNtSnapshotDateError` rather than guessing
    further (e.g. falling back to today's date, which is exactly the kind
    of silent inaccuracy this function exists to avoid).
    """
    blastdbcmd = shutil.which("blastdbcmd")
    if blastdbcmd is not None:
        env = os.environ.copy()
        env["BLASTDB"] = str(blast_db_dir)
        try:
            result = subprocess.run(
                [blastdbcmd, "-db", db_name, "-info"],
                env=env, capture_output=True, text=True, timeout=60,
            )
            # Deliberately does NOT gate on result.returncode == 0 here:
            # blastdbcmd has been observed to exit non-zero (e.g. version/
            # alias-resolution warnings on some BLAST+ builds) while still
            # emitting a fully valid, parseable -info block -- including a
            # real Date: line -- to stdout. Gating on returncode==0 silently
            # discarded that good data and fell through to the directory-name
            # fallback below, which is exactly the unreliable-guess failure
            # mode this function exists to avoid (confirmed: a real returncode
            # -1-with-valid-output case made this function report a date 7
            # days off from the truth, while versions.py's parallel
            # _parse_blastdb_info_date -- which never checked returncode --
            # got it right on the identical stdout). The regex match itself
            # already gates correctly: real error/garbage output from a
            # broken invocation won't match this specific "Date: Mon D, YYYY"
            # pattern, so no additional returncode check is needed for safety.
            m = _BLASTDBCMD_INFO_DATE_RE.search(result.stdout or result.stderr or "")
            if m:
                return datetime.strptime(m.group(1), "%b %d, %Y").strftime("%Y-%m-%d")
        except (subprocess.TimeoutExpired, OSError, ValueError, TypeError, AttributeError):
            # TypeError/AttributeError: defensive against a malformed or
            # unexpectedly-typed result.stdout (e.g. subprocess.run mocked
            # elsewhere in the same process for an unrelated reason) --
            # degrade to the directory-name fallback below rather than crash.
            pass

    dirname = Path(blast_db_dir).name
    if _ISO_DATE_RE.match(dirname):
        import logging
        logging.getLogger("fillet.manifest").warning(
            "get_nt_snapshot_date: could not read a real Date: from "
            "'blastdbcmd -db %s -info' for %s -- falling back to the "
            "directory's own name (%s). This is a lower-confidence guess, "
            "not the DB's own metadata.",
            db_name, blast_db_dir, dirname,
        )
        return dirname

    raise UnresolvableNtSnapshotDateError(
        f"Could not determine a real NT snapshot date for {blast_db_dir!r} -- "
        f"'blastdbcmd -db {db_name} -info' didn't report a usable Date: line "
        "(or blastdbcmd isn't installed), and the directory isn't named "
        "YYYY-MM-DD either. Pass an explicit date to resolve this rather "
        "than silently guessing today's date."
    )


def load_manifest(db_dir: str | Path) -> Optional[Dict[str, Any]]:
    """Read back a :func:`MANIFEST_FILENAME` sidecar from *db_dir*, if present.

    Returns the raw parsed JSON dict (not reconstructed as a
    :class:`BuildManifest` instance -- callers so far only need to read
    fields back out, e.g. for display or persistence elsewhere, not to
    reconstruct/re-serialize a manifest), or ``None`` if *db_dir* doesn't
    exist, has no manifest sidecar (e.g. an older DB built before Phase 1
    shipped, or one built by hand outside Fillet's own tooling), or the file
    is present but unparseable. Never raises -- a missing/corrupt manifest
    should mean "no provenance recorded", not a crash for the caller (e.g.
    classification should proceed identically whether or not this succeeds).
    """
    try:
        path = Path(db_dir) / MANIFEST_FILENAME
        if not path.is_file():
            return None
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def generate_kraken_db_name(nt_snapshot_date: str, prefix: str = "", suffix: str = "") -> str:
    """Human-facing, filesystem-safe name for a KrakenUniq screening DB build.

    Format: ``{prefix}_KrakenUniq-RefKingKeep_NT{date}_{suffix}`` -- prefix/
    suffix sections are omitted entirely when empty (no dangling
    underscores). The ``NT{date}`` section is never optional or
    user-overridable: pass the real value from :func:`get_nt_snapshot_date`,
    not a directory name or "today", so this name always tells you which
    real NT snapshot the DB was built from, not when the build happened to
    run or what a source directory happened to be named.

    "RefKingKeep" names the specific per-locus-barcode + targeted-bacteria-
    genome capping scheme this DB was built with (see the "kraken-screening"
    ref_mode's ``barcode_per_locus_cap``/``bacteria_nuclear_chrom_cap_override``
    fields in builddb.py) -- ties the screening DB conceptually to Fillet's
    RefKing reference-selection system: same underlying tiered, kingdom-aware
    selection logic, deliberately economized ("kept" lean) for what coarse
    candidate-narrowing screening actually needs, rather than a separate,
    unrelated mechanism.
    """
    sections = []
    if prefix:
        sections.append(prefix)
    sections.append("KrakenUniq-RefKingKeep")
    sections.append(f"NT{nt_snapshot_date}")
    if suffix:
        sections.append(suffix)
    return "_".join(sections)


def generate_build_id(
    artifact_type: str, created_at: str, content_for_hash: str = "",
    date_override: Optional[str] = None,
) -> str:
    """A stable, citable build ID like ``FILLET-KRAKEN-2026-09-03-a3f9c1e2``.

    The hash suffix is derived from *content_for_hash* (e.g. the target
    directory path) purely to disambiguate same-day builds -- it is not a
    security checksum.

    *date_override* (``YYYY-MM-DD``), when given, replaces the date derived
    from *created_at* -- use this for artifacts (like a KrakenUniq screening
    DB) where a real, more meaningful date exists (the NT snapshot's own
    date, from :func:`get_nt_snapshot_date`) that shouldn't be conflated with
    *created_at*'s "when was this build run" timestamp, which can diverge
    from it (a rebuild of the same NT snapshot weeks later shouldn't get a
    new date in its citable ID just because the build reran).
    """
    date_part = date_override if date_override else created_at[:10]
    digest = hashlib.sha256(f"{artifact_type}|{created_at}|{content_for_hash}".encode()).hexdigest()[:8]
    return f"FILLET-{artifact_type.upper()}-{date_part}-{digest}"


@dataclass
class BuildManifest:
    build_id: str
    artifact_type: str  # "nt_blastdb" | "krakenuniq_db"
    created_at: str
    fillet_version: str
    tool_versions: Dict[str, Any] = field(default_factory=dict)
    build_parameters: Dict[str, Any] = field(default_factory=dict)
    exclusions_applied: List[str] = field(default_factory=list)
    source: Dict[str, Any] = field(default_factory=dict)
    size_bytes: Optional[int] = None
    n_sequences: Optional[int] = None
    file_fingerprints: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)

    def to_json(self) -> str:
        return json.dumps(asdict(self), indent=2, sort_keys=False)

    def write(self, db_dir: str | Path) -> Path:
        out_path = Path(db_dir) / MANIFEST_FILENAME
        out_path.write_text(self.to_json() + "\n")
        return out_path


def build_nt_manifest(
    blast_db_dir: str | Path,
    *,
    accession_index_path: Optional[str | Path] = None,
    healthcheck: Optional[Dict[str, Any]] = None,
) -> BuildManifest:
    """Manifest for a freshly-downloaded/updated NT BLAST DB snapshot.

    The citable ``build_id`` and ``source.nt_snapshot_date`` use the real NT
    snapshot date from :func:`get_nt_snapshot_date` (``blast_db_dir``'s own
    BLAST DB metadata) rather than trusting ``collect_versions()``'s
    ``ncbi_nt`` entry, which is derived only from file mtime -- see
    :func:`get_nt_snapshot_date`'s docstring for why that's unreliable.
    """
    blast_db_dir = Path(blast_db_dir)
    created_at = _now_iso()
    versions = collect_versions(blast_db_dir=blast_db_dir)

    # Best-effort, not required: use the real NT snapshot date (from the
    # BLAST DB's own `blastdbcmd -info` metadata, via get_nt_snapshot_date)
    # for this manifest's citable build_id and recorded source date, instead
    # of collect_versions()'s ncbi_nt "version" -- that field is derived only
    # from nt.nal/nt.nia file mtime and has been confirmed 3 days wrong
    # against the real underlying snapshot on a real production DB (the same
    # directory-name/mtime unreliability get_nt_snapshot_date's own docstring
    # documents). Never blocks manifest generation over this alone -- same
    # fallback-to-None-and-continue build_kraken_db() already uses for the
    # identical reason.
    try:
        nt_snapshot_date = get_nt_snapshot_date(blast_db_dir)
    except UnresolvableNtSnapshotDateError:
        nt_snapshot_date = None

    fingerprints: Dict[str, Dict[str, Any]] = {}
    total_size = 0
    for p in sorted(blast_db_dir.glob("nt.*")):
        if p.is_file():
            fp = _fingerprint_file(p)
            if fp.get("exists"):
                total_size += fp["size_bytes"]
            fingerprints[p.name] = fp
    if accession_index_path is not None:
        idx_path = Path(accession_index_path)
        fingerprints[idx_path.name] = _fingerprint_file(idx_path)

    if healthcheck is None:
        notes = ["integrity healthcheck: skipped"]
    elif healthcheck.get("error"):
        notes = [f"integrity healthcheck: inconclusive ({healthcheck['error']})"]
    else:
        notes = [f"integrity healthcheck: {'PASSED' if healthcheck.get('passed') else 'FAILED'} "
                 f"({healthcheck.get('n_sampled', 0)} sampled, "
                 f"{healthcheck.get('n_mismatched', 0)} mismatched)"]

    return BuildManifest(
        build_id=generate_build_id("nt", created_at, str(blast_db_dir), date_override=nt_snapshot_date),
        artifact_type="nt_blastdb",
        created_at=created_at,
        fillet_version=versions["fillet"]["version"],
        tool_versions={k: v for k, v in versions.items()
                       if k in ("blastdbcmd", "blastn", "python")},
        build_parameters={"blast_db_dir": str(blast_db_dir)},
        source={
            "downloaded_via": "update_blastdb.pl --decompress nt",
            "ncbi_nt": versions.get("ncbi_nt", {}),
            "nt_snapshot_date": nt_snapshot_date,
        },
        size_bytes=total_size or None,
        file_fingerprints=fingerprints,
        notes=notes,
    )


def build_kraken_manifest(
    db_dir: str | Path,
    *,
    tier: Any,  # dbfetch.KrakenBuildTier; loosely typed to avoid a circular import
    nodes_path: Optional[str | Path] = None,
    n_library_sequences: Optional[int] = None,
    n_dark_taxids: Optional[int] = None,
    n_synthetic_excluded: Optional[int] = None,
    hash_size: Optional[int] = None,
    threads: Optional[int] = None,
    work_on_disk: bool = True,
    nt_snapshot_date: Optional[str] = None,
    seqid2taxid_fingerprint: Optional[Dict[str, Any]] = None,
) -> BuildManifest:
    """Manifest for a freshly-built KrakenUniq screening database.

    *nt_snapshot_date* (``YYYY-MM-DD``, ideally from :func:`get_nt_snapshot_date`),
    when given, is used as the citable ``build_id``'s date component instead
    of the build's own run date -- see :func:`generate_build_id`'s own
    docstring for why. ``None`` (e.g. the real date couldn't be determined)
    falls back to the previous behavior (build date) rather than failing the
    whole manifest over a missing nice-to-have.

    *seqid2taxid_fingerprint*: ``krakenuniq-build --clean`` deletes
    ``seqid2taxid.map`` from *db_dir* (confirmed on a real production build --
    it is simply absent afterward), and this function is always called
    *after* ``--clean`` has already run. Reading the file fresh here would
    therefore record ``exists: false`` identically for a healthy build and
    for the catastrophic all-unclassified build this fingerprint exists to
    help diagnose -- zero discriminating value for exactly the failure mode
    it's meant to catch. Callers that captured a fingerprint of the file
    *before* ``--clean`` ran should pass it here; ``None`` (e.g. an older
    caller, or a build that skipped ``--clean``) falls back to fingerprinting
    whatever is on disk right now, same as every other name in the loop below.
    """
    db_dir = Path(db_dir)
    created_at = _now_iso()
    versions = collect_versions(nodes_dmp_path=nodes_path, kraken_db=db_dir)

    fingerprints: Dict[str, Dict[str, Any]] = {}
    total_size = 0
    # These are the artifacts left after `krakenuniq-build --clean` --
    # EXCEPT seqid2taxid.map, which --clean itself deletes; see
    # seqid2taxid_fingerprint above. database.kdb can be very large even
    # after --max-db-size shrinking, so it (like the others) only gets a
    # full sha256 if it happens to be under _HASH_MAX_BYTES -- see
    # _fingerprint_file.
    for name in ("database.kdb", "database.idx", "taxDB", "seqid2taxid.map", "database.kdb.counts"):
        if name == "seqid2taxid.map" and seqid2taxid_fingerprint is not None:
            fp = seqid2taxid_fingerprint
        else:
            p = db_dir / name
            fp = _fingerprint_file(p)
        if fp.get("exists"):
            total_size += fp["size_bytes"]
        fingerprints[name] = fp

    return BuildManifest(
        build_id=generate_build_id("kraken", created_at, str(db_dir), date_override=nt_snapshot_date),
        artifact_type="krakenuniq_db",
        created_at=created_at,
        fillet_version=versions["fillet"]["version"],
        tool_versions={k: v for k, v in versions.items()
                       if k in ("krakenuniq", "python")},
        build_parameters={
            "ref_mode": "kraken-screening",
            "build_tier": getattr(tier, "name", str(tier)),
            "max_db_size_gb": getattr(tier, "max_db_size_gb", None),
            "jellyfish_hash_size": hash_size,
            "threads": threads,
            "work_on_disk": work_on_disk,
        },
        exclusions_applied=[
            "eukaryote_nuclear_genomes (animals/plants/fungi/protists; "
            "bacteria/archaea/viruses keep theirs)",
            "predicted_sequences (RefSeq XM_/XR_, all kingdoms)",
            "synthetic_constructs (taxid 81077 subtree, all kingdoms)",
        ],
        source={
            "ncbi_taxonomy": versions.get("ncbi_taxonomy", {}),
            "n_synthetic_excluded": n_synthetic_excluded,
            "nt_snapshot_date": nt_snapshot_date,
        },
        size_bytes=total_size or None,
        n_sequences=n_library_sequences,
        file_fingerprints=fingerprints,
        notes=[f"{n_dark_taxids:,} taxids had no qualifying sequence"] if n_dark_taxids else [],
    )


def build_locus_completeness_manifest(
    db_prefix: str | Path,
    report: Dict[str, Any],
    *,
    n_sequences: Optional[int] = None,
) -> BuildManifest:
    """Manifest carrying the RefKing locus-fix completeness report.

    Written as ``<db_prefix>.locus_completeness.json`` next to a shared LAST DB
    built with ``--refking-locus-fix``.  *report* is
    :meth:`fillet.builddb.LocusCompletenessReport.to_dict` (loci requested,
    candidates/kept/dropped per locus, loci with zero records); it is stored in
    ``source["locus_completeness"]`` and the option values in ``build_parameters``.
    """
    created_at = _now_iso()
    db_prefix = Path(db_prefix)
    versions = collect_versions()
    return BuildManifest(
        build_id=generate_build_id("lastdb-loci", created_at, str(db_prefix)),
        artifact_type="last_db_locus_report",
        created_at=created_at,
        fillet_version=versions["fillet"]["version"],
        tool_versions={k: v for k, v in versions.items() if k == "python"},
        build_parameters={
            "refking_locus_fix": bool(report.get("refking_locus_fix", True)),
            "refking_locus_cap": report.get("locus_cap"),
            "db_prefix": str(db_prefix),
        },
        exclusions_applied=[],
        source={"locus_completeness": report},
        n_sequences=n_sequences,
        notes=[
            "loci with zero NT records: " + (", ".join(report.get("loci_with_zero_records", [])) or "none"),
        ],
    )


def build_palaeo_manifest(
    output_path: str | Path,
    *,
    source_results: Dict[str, Dict[str, Any]],
    n_records_total: int,
    n_duplicates_removed: int = 0,
    work_dir: Optional[str | Path] = None,
) -> BuildManifest:
    """Manifest for a freshly-(re)built bundled offline palaeo database
    (``fillet build-palaeo-db`` -- see :func:`fillet.palaeo_dbfetch.build_palaeo_db`).

    *source_results*: ``{source_name: {"status": "ok"|"failed"|"skipped_cached",
    "n_records": int|None, "error": str|None}}`` -- one entry per of the 6 known
    sources. A failed/skipped-with-error source does NOT fail the whole build --
    :func:`fillet.palaeo_dbfetch.build_palaeo_db`'s combine step still runs over
    whatever sources succeeded, and this manifest records exactly which those
    were (and why any others didn't contribute) so a downstream consumer/
    operator can see the real provenance rather than silently getting a
    partial database with no record of what's missing. A real example of a
    genuine, confirmed-not-a-bug failure: ScienceBase's public item API
    (which the Packrat Midden DB source depends on) returns an HTTP 403
    Cloudflare bot-challenge page to automated requests -- confirmed directly
    2026-09-21, the same failure class as the already-documented AVOTREX/
    Sandom et al. 2014/NOW-database blocks in ``fillet.palaeo_sources``'s own
    module docstring, not something a retry loop or different code path fixes.

    *n_duplicates_removed*: exact-duplicate rows dropped during the combine
    step's UNION (see :func:`fillet.palaeo_dbfetch.combine_palaeo_sources`'s
    own docstring for why this is a plain UNION with only exact-row dedup,
    not cross-source fuzzy dedup).
    """
    created_at = _now_iso()
    output_path = Path(output_path)
    versions = collect_versions()

    notes: List[str] = []
    for name, result in sorted(source_results.items()):
        status = result.get("status")
        if status != "ok":
            detail = f" ({result['error']})" if result.get("error") else ""
            notes.append(f"{name}: {status}{detail}")
    if n_duplicates_removed:
        notes.append(f"{n_duplicates_removed:,} exact-duplicate rows removed during combine")

    return BuildManifest(
        build_id=generate_build_id("palaeo", created_at, str(output_path)),
        artifact_type="palaeo_db",
        created_at=created_at,
        fillet_version=versions["fillet"]["version"],
        tool_versions={k: v for k, v in versions.items() if k == "python"},
        build_parameters={
            "sources_requested": list(source_results.keys()),
            "work_dir": str(work_dir) if work_dir else None,
        },
        exclusions_applied=[],
        source={"sources": source_results, "dedup_removed": n_duplicates_removed},
        size_bytes=_fingerprint_file(output_path).get("size_bytes"),
        n_sequences=n_records_total,
        file_fingerprints={output_path.name: _fingerprint_file(output_path)},
        notes=notes,
    )
