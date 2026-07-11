"""Fillet software version collection and methods-text generation."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def _run_version(cmd: List[str]) -> Optional[str]:
    """Run a command and return its first line of stdout/stderr, or None on failure."""
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=10)
        out = (r.stdout or r.stderr or "").strip()
        return out.splitlines()[0] if out else None
    except Exception:
        return None


def _parse_version_line(raw: Optional[str]) -> Optional[str]:
    """Extract a version number like 2.1.0 (or a bare build number like
    LAST's "1650" -- no decimal point) from a free-form version string."""
    if not raw:
        return None
    import re
    m = re.search(r"\b(\d+(?:\.\d+)*(?:[+~\-][\w\.]*)?)\b", raw)
    return m.group(1) if m else raw[:60]


def _looks_like_version(ver: Optional[str]) -> bool:
    """True if *ver* looks like an actual version string (starts with a
    digit), not a fallback truncation of unrelated output (e.g. a USAGE
    banner from a tool that doesn't understand the flag we tried)."""
    return bool(ver) and ver[0].isdigit()


def _tool_version(name: str, *extra_args: str) -> Tuple[str, str]:
    """Return (version_string, full_path) for an external tool.

    Tries --version, then -version (the flag BLAST+ tools require --
    blastdbcmd/blastn only understand the single-dash form; --version
    prints a USAGE banner instead of erroring, so a plain "did we get any
    output" check can't tell the difference), then -v. Accepts the first
    attempt whose output actually parses as a version number rather than
    the first non-empty output, so a USAGE dump doesn't get misreported.
    """
    import shutil
    path = shutil.which(name)
    if path is None:
        return "not found", ""
    fallback_raw = None
    for flag in ("--version", "-version", "-v"):
        raw = _run_version([name, flag] + list(extra_args))
        if fallback_raw is None:
            fallback_raw = raw
        ver = _parse_version_line(raw)
        if _looks_like_version(ver):
            return ver, path
    return (_parse_version_line(fallback_raw) or "unknown"), path


def _python_pkg_version(pkg: str) -> str:
    try:
        import importlib.metadata
        return importlib.metadata.version(pkg)
    except Exception:
        return "not installed"


def _file_mtime_iso(path: Optional[str | Path]) -> Optional[str]:
    if not path:
        return None
    try:
        t = os.path.getmtime(str(path))
        import time
        return time.strftime("%Y-%m-%d", time.gmtime(t))
    except Exception:
        return None


def collect_versions(
    nodes_dmp_path: Optional[str | Path] = None,
    blast_db_dir: Optional[str | Path] = None,
    kraken_db: Optional[str | Path] = None,
) -> Dict[str, Dict[str, str]]:
    """Return a nested dict of component → {version, path, notes}.

    Keys: ``fillet``, ``python``, ``last``, ``lastal``, ``krakenuniq``,
    ``kraken2``, ``fastp``, ``seqkit``, ``blastdbcmd``, ``blastn``,
    ``PyQt6``, ``openpyxl``, ``numpy``, ``scipy``,
    ``ncbi_taxonomy``, ``ncbi_nt``, ``krakenuniq_db``.
    """
    from . import __version__

    out: Dict[str, Dict[str, str]] = {}

    # ── Fillet & Python ──────────────────────────────────────────────────────
    out["fillet"] = {"version": __version__, "path": str(Path(__file__).parent)}
    out["python"] = {
        "version": f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}",
        "path": sys.executable,
    }

    # ── External bioinformatics tools ────────────────────────────────────────
    for tool in ("lastdb", "lastal", "lastdb-multi", "lastal-multi"):
        ver, path = _tool_version(tool)
        out[tool] = {"version": ver, "path": path}

    for tool in ("krakenuniq", "kraken2"):
        ver, path = _tool_version(tool)
        out[tool] = {"version": ver, "path": path}

    for tool in ("fastp", "seqkit", "blastdbcmd", "blastn"):
        ver, path = _tool_version(tool)
        out[tool] = {"version": ver, "path": path}

    # ── Python packages ──────────────────────────────────────────────────────
    for pkg in ("PyQt6", "qtpy", "openpyxl", "numpy", "scipy"):
        out[pkg] = {"version": _python_pkg_version(pkg), "path": ""}

    # ── Database timestamps ──────────────────────────────────────────────────
    if nodes_dmp_path:
        mtime = _file_mtime_iso(nodes_dmp_path)
        out["ncbi_taxonomy"] = {
            "version": mtime or "unknown",
            "path": str(Path(nodes_dmp_path).parent),
            "notes": f"nodes.dmp mtime {mtime}",
        }

    if blast_db_dir:
        nt_path = Path(blast_db_dir) / "nt"
        raw = _run_version(["blastdbcmd", "-db", str(nt_path), "-info"])
        mtime = _file_mtime_iso(str(nt_path) + ".nal") or _file_mtime_iso(str(nt_path) + ".nia")
        ver = mtime or "unknown"
        out["ncbi_nt"] = {
            "version": ver,
            "path": str(blast_db_dir),
            "notes": (raw or "")[:120],
        }

    if kraken_db:
        db_path = Path(kraken_db)
        # KrakenUniq stores db info in taxDB or database.kraken
        info_file = db_path / "database.kraken"
        mtime = _file_mtime_iso(info_file) or _file_mtime_iso(db_path / "taxDB")
        out["krakenuniq_db"] = {
            "version": mtime or "unknown",
            "path": str(kraken_db),
        }

    return out


def versions_as_rows(versions: Dict[str, Dict[str, str]]) -> List[Dict[str, str]]:
    """Flatten collect_versions() output to a list of {component, version, path, notes}."""
    rows = []
    for component, info in versions.items():
        rows.append({
            "component": component,
            "version": info.get("version", ""),
            "path": info.get("path", ""),
            "notes": info.get("notes", ""),
        })
    return rows


def versions_as_tsv(versions: Dict[str, Dict[str, str]]) -> str:
    """Return a TSV string with header: component\\tversion\\tpath\\tnotes."""
    rows = versions_as_rows(versions)
    lines = ["component\tversion\tpath\tnotes"]
    for r in rows:
        lines.append(f"{r['component']}\t{r['version']}\t{r['path']}\t{r['notes']}")
    return "\n".join(lines) + "\n"


def versions_methods_paragraph(versions: Dict[str, Dict[str, str]]) -> str:
    """Return a methods-section paragraph describing the software used."""
    fillet_v = versions.get("fillet", {}).get("version", "?")
    python_v = versions.get("python", {}).get("version", "?")
    fastp_v = versions.get("fastp", {}).get("version", "")
    last_v = versions.get("lastal", {}).get("version", "")
    ku_v = versions.get("krakenuniq", {}).get("version", "")
    blast_v = versions.get("blastdbcmd", {}).get("version", "")
    ncbi_tax = versions.get("ncbi_taxonomy", {}).get("version", "")
    ncbi_nt = versions.get("ncbi_nt", {}).get("version", "")

    parts = [
        f"Reads were processed using Fillet v{fillet_v} "
        f"(https://github.com/tjmurchie/fillet; TackleBox suite) "
        f"running on Python {python_v}.",
    ]
    if fastp_v and fastp_v != "not found":
        parts.append(f"Adapter trimming and quality filtering used fastp v{fastp_v}.")
    if ku_v and ku_v != "not found":
        parts.append(f"Initial taxonomic screening used KrakenUniq v{ku_v}.")
    if last_v and last_v != "not found":
        parts.append(f"Sequence alignment used LAST v{last_v}.")
    if blast_v and blast_v != "not found":
        parts.append(f"Reference database retrieval used BLAST+ (blastdbcmd v{blast_v}).")
    if ncbi_nt:
        parts.append(f"The NCBI NT database (downloaded {ncbi_nt}) was used as the reference.")
    if ncbi_tax:
        parts.append(f"NCBI taxonomy (nodes.dmp dated {ncbi_tax}) was used for LCA resolution.")
    parts.append(
        "Taxonomic assignment used the RELIC-LCA algorithm with EM-refined posteriors "
        "and authenticity-weighted classification."
    )
    return " ".join(parts)
