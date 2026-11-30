"""Fake database trees for the registry tests (tiny files, nothing real is read)."""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Optional

FIXED_DUMP_EPOCH = 1781000000
FIXED_DUMP_DATE = "2026-06-09"


def make_nt(root: Path, date: str, manifest_date: Optional[str] = None) -> Path:
    d = root / "blastdb" / date
    d.mkdir(parents=True)
    for suffix in ("nhr", "nin", "nsq"):
        (d / ("nt.000." + suffix)).write_bytes(b"x" * 10)
    if manifest_date:
        manifest = {"build_id": "FILLET-NT-%s-abcd1234" % manifest_date, "artifact_type": "nt_blastdb",
                    "created_at": "2026-09-01T00:00:00+00:00", "size_bytes": 123,
                    "source": {"nt_snapshot_date": manifest_date}}
        (d / "fillet_manifest.json").write_text(json.dumps(manifest))
    return d


def make_taxonomy(root: Path, date: str, dump_date: Optional[str] = None) -> Path:
    """A taxonomy folder named *date*; nodes.dmp is dated 2026-06-09 (UTC) unless *dump_date* (YYYY-MM-DD, noon UTC) is given."""
    d = root / "taxdb" / date
    d.mkdir(parents=True)
    (d / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    (d / "names.dmp").write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
    epoch = FIXED_DUMP_EPOCH
    if dump_date:
        import calendar
        import time
        epoch = calendar.timegm(time.strptime(dump_date, "%Y-%m-%d")) + 12 * 3600
    os.utime(d / "nodes.dmp", (epoch, epoch))
    return d


def make_kraken(root: Path, name: str, nt_date: Optional[str], tax_dir: Optional[Path], tax_version: Optional[str] = None,
                manifest: bool = True) -> Path:
    d = root / "kraken" / name
    d.mkdir(parents=True)
    for fname in ("database.kdb", "database.idx", "taxDB"):
        (d / fname).write_bytes(b"k" * 5)
    if manifest:
        source = {"nt_snapshot_date": nt_date}
        if tax_dir is not None:
            source["ncbi_taxonomy"] = {"version": tax_version or "2026-06-12", "path": str(tax_dir)}
        data = {"build_id": "FILLET-KRAKEN-%s-6a33038d" % nt_date, "artifact_type": "krakenuniq_db",
                "created_at": "2026-09-09T16:42:52+00:00", "source": source, "size_bytes": 999}
        (d / "fillet_manifest.json").write_text(json.dumps(data))
    return d


def make_last(root: Path, prefix: str = "mydb") -> Path:
    d = root / "last"
    d.mkdir(parents=True)
    for ext in ("prj", "suf", "bck", "des"):
        (d / ("%s.%s" % (prefix, ext))).write_bytes(b"l" * 4)
    return d / prefix
