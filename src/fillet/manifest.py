"""Build manifests for Fillet's external reference database artifacts.

A manifest is a small JSON sidecar recording exactly how a database artifact
(NT BLAST DB snapshot, KrakenUniq screening DB, ...) was built: source/tool
versions, build parameters, exclusions applied, size, and a citable build ID
-- e.g. "Fillet v0.10.5, database build FILLET-KRAKEN-2026-09-03-a3f9c1e2".

This is Phase 1 of a two-phase reproducibility feature (build-time manifest
generation only). Phase 2 -- tying build IDs to samples and surfacing them in
the GUI -- is a separate, larger effort and not started.

Reuses :func:`fillet.versions.collect_versions` for tool/source versions
rather than re-detecting them here.
"""

from __future__ import annotations

import hashlib
import json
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


def generate_build_id(artifact_type: str, created_at: str, content_for_hash: str = "") -> str:
    """A stable, citable build ID like ``FILLET-KRAKEN-2026-09-03-a3f9c1e2``.

    The hash suffix is derived from *content_for_hash* (e.g. the target
    directory path) purely to disambiguate same-day builds -- it is not a
    security checksum.
    """
    date_part = created_at[:10]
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
    """Manifest for a freshly-downloaded/updated NT BLAST DB snapshot."""
    blast_db_dir = Path(blast_db_dir)
    created_at = _now_iso()
    versions = collect_versions(blast_db_dir=blast_db_dir)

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
        build_id=generate_build_id("nt", created_at, str(blast_db_dir)),
        artifact_type="nt_blastdb",
        created_at=created_at,
        fillet_version=versions["fillet"]["version"],
        tool_versions={k: v for k, v in versions.items()
                       if k in ("blastdbcmd", "blastn", "python")},
        build_parameters={"blast_db_dir": str(blast_db_dir)},
        source={
            "downloaded_via": "update_blastdb.pl --decompress nt",
            "ncbi_nt": versions.get("ncbi_nt", {}),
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
) -> BuildManifest:
    """Manifest for a freshly-built KrakenUniq screening database."""
    db_dir = Path(db_dir)
    created_at = _now_iso()
    versions = collect_versions(nodes_dmp_path=nodes_path, kraken_db=db_dir)

    fingerprints: Dict[str, Dict[str, Any]] = {}
    total_size = 0
    # These are the artifacts left after `krakenuniq-build --clean`.
    # database.kdb can be very large even after --max-db-size shrinking, so
    # it (like the others) only gets a full sha256 if it happens to be under
    # _HASH_MAX_BYTES -- see _fingerprint_file.
    for name in ("database.kdb", "database.idx", "taxDB", "seqid2taxid.map", "database.kdb.counts"):
        p = db_dir / name
        fp = _fingerprint_file(p)
        if fp.get("exists"):
            total_size += fp["size_bytes"]
        fingerprints[name] = fp

    return BuildManifest(
        build_id=generate_build_id("kraken", created_at, str(db_dir)),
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
            "work_on_disk": True,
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
        },
        size_bytes=total_size or None,
        n_sequences=n_library_sequences,
        file_fingerprints=fingerprints,
        notes=[f"{n_dark_taxids:,} taxids had no qualifying sequence"] if n_dark_taxids else [],
    )
