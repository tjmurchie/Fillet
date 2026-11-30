"""runinfo -- run-level README / INDEX / RUN_INFO / COMMAND / VERIFY writers.

Written at run START (status "RUNNING", so a crashed or killed run still has a
README) and again at run END (status "FINISHED"), and (re)generated for
finished or classify-only runs by ``fillet make-readme <run_dir>``.

Files, at the run root (<run>):
  00_README.txt    one screen, human text rendered from 00_RUN_INFO.json
  00_INDEX.tsv     key files: sample, kind, relative path, size, description
  00_RUN_INFO.json Fillet version/commit, command line, date, databases,
                   alignment mode, key settings, threads, input libraries
  COMMAND.txt      the command line (written only if absent)
  VERIFY.txt       post-run completeness check (see verify_run())
and per sample, in <run>/Analyses/<sample>/:
  <sample>.README.txt

Everything here is best-effort and read-only with respect to results: a
failure to describe a run must never fail the run, so the public writers
swallow OSError/ValueError/sqlite errors and return what they managed to write.
Only cheap stat()/small-file reads are done -- never the 14 GB read tables.
"""
from __future__ import annotations

import csv
import datetime as _dt
import json
import os
import platform
import shlex
import sqlite3
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

LAYOUT_VERSION = 2
README_NAME = "00_README.txt"
INDEX_NAME = "00_INDEX.tsv"
RUN_INFO_NAME = "00_RUN_INFO.json"
COMMAND_NAME = "COMMAND.txt"
VERIFY_NAME = "VERIFY.txt"
SAMPLE_README_SUFFIX = ".README.txt"

# (filename suffix, kind, description) -- first match wins.
_SAMPLE_FILE_KINDS: List[Tuple[str, str, str]] = [
    (".FINAL_read_classifications.tsv", "final_read_classifications",
     "One row per read: FINAL_TAXID/FINAL_NAME/FINAL_RANK (taxon-gated, rolled up) plus the raw call and filter reason. USE THIS for per-read results."),
    (".final_classifications.tsv", "legacy_final_classifications",
     "Legacy-named copy of the FINAL file (old lower-case final_* header); kept for one release, then removed."),
    (".taxon_summary.tsv", "taxon_summary", "One row per taxon: reads, damage, coverage, evidence tier, flags."),
    (".viewer.html", "viewer_html", "Standalone interactive browser viewer (no install needed)."),
    ("_damage_plots.pdf", "damage_plots_pdf", "Multi-page PDF: per-taxon damage + read-length + coverage panels and the spoke legend."),
    (".supplementary_report.xlsx", "supplementary_xlsx", "Publication-ready per-taxon table (Excel)."),
    (".supplementary_report.tsv", "supplementary_tsv", "Same table as the .xlsx, as TSV."),
    (".read2tax.tsv", "read2tax", "FINAL read -> taxon table (gated, rolled up; unassigned reads omitted)."),
    (".lineage_counts.tsv", "lineage_counts", "Posterior-weighted lineage counts of FINAL calls (Krona-style input)."),
    (".filter_removals.tsv", "filter_removals", "Taxa removed by a hard taxon filter, and which filter."),
    (".plausibility_audit.tsv", "plausibility_audit", "Ecological-plausibility adjustments per taxon."),
    (".plausibility_review.tsv", "plausibility_review", "Review sheet for ambiguous plausibility calls."),
    (".deconvolution.tsv", "deconvolution", "Per-clade deconvolution results."),
    (".read_ledger.manifest.json", "read_ledger_manifest", "Read-ledger provenance/manifest."),
    (".read_assignments.tsv", "raw_read_assignments", "RAW pre-gate per-read assignments (very large, ~50 columns; not for interpretation)."),
    (".viewer.json", "viewer_json", "Optional viewer payload (also embedded in the .viewer.html)."),
    ("_pageNN.png", "damage_plot_png", "Optional PNG copy of one damage-plot PDF page."),
    (".simulation_", "benchmark_simulation", "Benchmark-only simulation scoring output."),
    (".supplementary_report_simulation.tsv", "benchmark_simulation", "Benchmark-only simulation scoring output."),
]
# Kinds worth listing in the INDEX (everything else is counted but not listed).
_INDEX_SKIP = {"damage_plot_png"}

_ROOT_FILES: List[Tuple[str, str, str]] = [
    (README_NAME, "readme", "This run's one-screen README."),
    (INDEX_NAME, "index", "Key files with descriptions and sizes."),
    (RUN_INFO_NAME, "run_info", "Machine-readable run description (version, command, databases, settings)."),
    (COMMAND_NAME, "command", "Command line used for this run."),
    (VERIFY_NAME, "verify", "Post-run completeness check."),
    ("batch_stats.tsv", "batch_stats", "One row per library: reads in/out, % classified, runtime."),
    ("batch_progress.json", "batch_progress", "Per-library run status."),
    ("pipeline_runtime.json", "pipeline_runtime", "Stage timings and read counts."),
    ("read_fate_report.txt", "read_fate_report", "Where every input read ended up."),
    ("fillet_read2tax.tsv", "combined_read2tax", "Run-wide FINAL read -> taxon table (rebuilt from the per-sample files)."),
    ("fillet_lineage_counts.tsv", "combined_lineage_counts", "Run-wide lineage counts of FINAL calls."),
    ("fillet_metamerge_input.tsv", "combined_metamerge", "Run-wide MetaMerge per-taxon table."),
    ("fillet_megan_counts.tsv", "combined_megan", "Run-wide MEGAN-style taxon x sample count matrix."),
    ("fillet_damage.csv", "combined_damage", "Run-wide HOLI/metaDMG-compatible damage table."),
]


def _now() -> str:
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def _human(n: int) -> str:
    x = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if x < 1024 or unit == "TB":
            return f"{int(x)} {unit}" if unit == "B" else f"{x:.1f} {unit}"
        x /= 1024
    return f"{n} B"


def _classify_file(name: str) -> Optional[Tuple[str, str]]:
    for suffix, kind, desc in _SAMPLE_FILE_KINDS:
        if suffix == "_pageNN.png":
            if "_damage_plots_page" in name and name.endswith(".png"):
                return kind, desc
        elif suffix == ".simulation_":
            if ".simulation_" in name:
                return kind, desc
        elif name.endswith(suffix):
            return kind, desc
    return None


# ── data gathering ─────────────────────────────────────────────────────────

def fillet_version_commit() -> Tuple[str, str]:
    """(version, short commit or 'unknown'). Never raises."""
    version = "unknown"
    try:
        from . import __version__ as version  # type: ignore
    except Exception:
        try:
            from importlib.metadata import version as _v
            version = _v("fillet")
        except Exception:
            pass
    commit = os.environ.get("FILLET_COMMIT", "").strip()
    pkg_dir = Path(__file__).resolve().parent
    if not commit:
        commit = _commit_from_git_files(pkg_dir)
    if not commit and _checkout_roots(pkg_dir):
        try:
            out = subprocess.run(
                ["git", "-C", str(pkg_dir), "rev-parse", "--short=12", "HEAD"],
                capture_output=True, text=True, timeout=5,
            )
            if out.returncode == 0 and out.stdout.strip():
                commit = out.stdout.strip()
        except Exception:
            pass
    if not commit:
        commit = _commit_from_build_info(pkg_dir)
    if not commit:
        commit = f"release {version}"      # wheel / sdist install: no git checkout, no build info
    return str(version), commit


def _commit_from_build_info(pkg_dir: Path) -> str:
    """Short commit recorded at build time by tools/write_build_info.py
    (src/fillet/_build_info.json); '' when absent or unreadable."""
    try:
        data = json.loads((pkg_dir / "_build_info.json").read_text(encoding="utf-8"))
        sha = str(data.get("commit", "")).strip()
        if sha and sha.lower() not in ("unknown", "none"):
            return sha[:12]
    except (OSError, ValueError, AttributeError):
        pass
    return ""


def _checkout_roots(pkg_dir: Path) -> List[Path]:
    """The repo root only when the package sits in a source checkout (<root>/src/fillet with
    <root>/pyproject.toml) -- so an install under site-packages never reports an unrelated
    enclosing repository's commit."""
    root = pkg_dir.parent.parent
    if pkg_dir.parent.name == "src" and (root / "pyproject.toml").is_file():
        return [root]
    return []


def _commit_from_git_files(start: Path) -> str:
    """Short HEAD sha read straight from .git files (HEAD, loose ref, packed-refs) when
    *start* lies inside a git checkout; '' otherwise. Never raises, no subprocess."""
    try:
        for d in _checkout_roots(start):
            g = d / ".git"
            if g.is_file():                      # worktree / submodule: 'gitdir: <path>'
                txt = g.read_text(encoding="utf-8").strip()
                if txt.startswith("gitdir:"):
                    gd = Path(txt.split(":", 1)[1].strip())
                    g = gd if gd.is_absolute() else (d / gd)
            if not g.is_dir():
                continue
            head = (g / "HEAD").read_text(encoding="utf-8").strip()
            if head.startswith("ref:"):
                ref = head.split(":", 1)[1].strip()
                rp = g / ref
                if rp.is_file():
                    sha = rp.read_text(encoding="utf-8").strip()
                else:
                    sha = ""
                    common = g
                    cd = g / "commondir"
                    if cd.is_file():
                        common = (g / cd.read_text(encoding="utf-8").strip()).resolve()
                        if (common / ref).is_file():
                            sha = (common / ref).read_text(encoding="utf-8").strip()
                    if not sha and (common / "packed-refs").is_file():
                        for line in (common / "packed-refs").read_text(encoding="utf-8").splitlines():
                            parts = line.split()
                            if len(parts) == 2 and parts[1] == ref:
                                sha = parts[0]
                                break
            else:
                sha = head
            if len(sha) >= 12 and all(c in "0123456789abcdefABCDEF" for c in sha):
                return sha[:12].lower()
            return ""
    except (OSError, ValueError, IndexError):
        pass
    return ""


def _commit_label(commit: Any) -> str:
    c = str(commit or "?")
    return c if c.startswith("release ") or c in ("?", "unknown") else f"commit {c}"


def _read_json(path: Path) -> Dict[str, Any]:
    try:
        with path.open(encoding="utf-8") as fh:
            data = json.load(fh)
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def discover_samples(run_dir: Path) -> List[Tuple[str, Path]]:
    """[(sample prefix, analyses folder)] -- every Analyses/<x>/ folder holding
    a taxon_summary/FINAL file, plus a flat legacy layout (files directly in
    the run folder)."""
    out: List[Tuple[str, Path]] = []
    ana = run_dir / "Analyses"
    if ana.is_dir():
        for d in sorted(p for p in ana.iterdir() if p.is_dir()):
            names = [p.name for p in d.iterdir() if p.is_file()]
            prefixes = sorted({
                n[: -len(".taxon_summary.tsv")] for n in names if n.endswith(".taxon_summary.tsv")
            } | {
                n[: -len(".FINAL_read_classifications.tsv")] for n in names
                if n.endswith(".FINAL_read_classifications.tsv")
            })
            if prefixes:
                out.extend((p, d) for p in prefixes)
            elif names:
                out.append((d.name, d))
    if not out:
        flat = sorted(p.name[: -len(".taxon_summary.tsv")] for p in run_dir.glob("*.taxon_summary.tsv"))
        out.extend((p, run_dir) for p in flat)
    return out


def _sample_counts(analyses_dir: Path, prefix: str) -> Dict[str, Any]:
    """Cheap per-sample numbers from the small taxon_summary.tsv only."""
    path = analyses_dir / f"{prefix}.taxon_summary.tsv"
    info: Dict[str, Any] = {}
    if not path.is_file():
        return info
    try:
        n_taxa = 0
        tiers: Dict[str, int] = {}
        assigned = None
        with path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                tid = row.get("taxid")
                if tid == "1":
                    try:
                        assigned = int(float(row.get("cumulative_hard_reads", "0")))
                    except ValueError:
                        pass
                    continue
                if tid in (None, "", "0"):
                    continue
                n_taxa += 1
                t = row.get("authenticity_tier", "")
                if t:
                    tiers[t] = tiers.get(t, 0) + 1
        info["n_taxa"] = n_taxa
        info["tier_counts"] = tiers
        if assigned is not None:
            info["n_assigned"] = assigned
    except (OSError, csv.Error):
        pass
    return info


def _batch_stats(run_dir: Path) -> Dict[str, Dict[str, str]]:
    path = run_dir / "batch_stats.tsv"
    out: Dict[str, Dict[str, str]] = {}
    if not path.is_file():
        return out
    try:
        with path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                key = row.get("Library") or row.get("library_id") or row.get("sample_id") or next(iter(row.values()), "")
                if key:
                    out[key] = row
    except (OSError, csv.Error):
        pass
    return out


def _pipeline_runtime(run_dir: Path, samples: Sequence[Tuple[str, Path]]) -> Dict[str, Any]:
    d = _read_json(run_dir / "pipeline_runtime.json")
    if d:
        return d
    for prefix, _ana in samples:
        for cand in (run_dir / "RunData" / prefix / "pipeline_runtime.json",):
            d = _read_json(cand)
            if d:
                return d
    return {}


def _fillet_db_meta(run_dir: Path, samples: Sequence[Tuple[str, Path]]) -> Dict[str, Any]:
    """Best-effort read of the FIRST library's .fillet: versions_json,
    nt_db_manifest_json, kraken_db_manifest_json and pipeline_params. A tiny
    read-only query; failures are ignored."""
    out: Dict[str, Any] = {}
    lib_dir = run_dir / "Libraries"
    cands: List[Path] = []
    for prefix, _ in samples:
        p = lib_dir / f"{prefix}.fillet"
        if p.is_file():
            cands.append(p)
            break
    if not cands and lib_dir.is_dir():
        cands = sorted(lib_dir.glob("*.fillet"))[:1]
    for db in cands:
        try:
            con = sqlite3.connect(f"file:{db}?mode=ro", uri=True, timeout=5)
            try:
                for k in ("versions_json", "nt_db_manifest_json", "kraken_db_manifest_json"):
                    row = con.execute("SELECT value FROM meta WHERE key=?", (k,)).fetchone()
                    if row:
                        try:
                            out[k] = json.loads(row[0])
                        except ValueError:
                            pass
                try:
                    rows = con.execute("SELECT stage, param_key, param_value FROM pipeline_params").fetchall()
                    out["pipeline_params"] = {f"{s}.{k}": v for s, k, v in rows}
                except sqlite3.Error:
                    pass
            finally:
                con.close()
        except (sqlite3.Error, OSError):
            pass
    return out


def _antiquity_from_dbs(run_dir: Path, samples: Sequence[Tuple[str, Path]]) -> Dict[str, Dict[str, Any]]:
    """W77: per-library antiquity decision (which damage mode the classifier resolved, how, probe numbers) read
    from each Libraries/<sample>.fillet ``meta`` (key antiquity_json) -- falling back to its pipeline_params
    ``antiquity.<sample>.*`` rows. Read-only, failures ignored; {} for runs made before this was recorded."""
    from .antiquity_record import META_KEY, from_param_rows, loads
    out: Dict[str, Dict[str, Any]] = {}
    lib_dir = run_dir / "Libraries"
    for prefix, _ in samples:
        db = lib_dir / f"{prefix}.fillet"
        if not db.is_file():
            continue
        try:
            con = sqlite3.connect(f"file:{db}?mode=ro", uri=True, timeout=5)
            try:
                got: Dict[str, Dict[str, Any]] = {}
                try:
                    row = con.execute("SELECT value FROM meta WHERE key=?", (META_KEY,)).fetchone()
                    if row:
                        got = loads(row[0])
                except sqlite3.Error:
                    pass
                if not got:
                    try:
                        rows = con.execute(
                            "SELECT param_key, param_value FROM pipeline_params WHERE stage='classify' "
                            "AND param_key LIKE 'antiquity.%'").fetchall()
                        got = from_param_rows({k: v for k, v in rows})
                    except sqlite3.Error:
                        pass
            finally:
                con.close()
        except (sqlite3.Error, OSError):
            continue
        for sid, rec in got.items():
            out[sid] = rec
    return out


def antiquity_block(decisions: Dict[str, Dict[str, Any]]) -> Dict[str, Any]:
    """The 'antiquity' block of 00_RUN_INFO.json: one entry per sample (+ a one-line text) and tallies."""
    from .antiquity_record import control_warning, describe
    samples = {}
    warnings = []
    for sid in sorted(decisions):
        rec = dict(decisions[sid])
        rec["text"] = describe(sid, rec, with_sample=False)
        w = control_warning(sid, rec)
        if w:
            rec["control_resolved_ancient"] = True
            warnings.append(w)
        samples[sid] = rec
    out = {
        "note": ("Per-sample resolution of the classifier's damage-aware ('ancient') mode: how it was decided "
                 "(explicit setting, UDG-full library, or the data-driven probe) and the probe numbers. "
                 "Recorded only; classification results do not depend on this record."),
        "n_ancient": sum(1 for r in decisions.values() if r.get("mode") == "ancient"),
        "n_modern": sum(1 for r in decisions.values() if r.get("mode") == "modern"),
        "samples": samples,
    }
    if warnings:
        # W79 (warning only; changes no result): a blank / negative control resolved as ancient.
        out["control_resolved_ancient"] = True
        out["control_warnings"] = warnings
    return out


EFFECTIVE_CALIBRATION_KEYS = ("_effective_calibration", "_effective_combo_e")  # current key, then the older-build key


def effective_calibration_block(config_non_default: Any) -> Dict[str, Any]:
    """The effective-calibration block of a 00_RUN_INFO.json ``config_non_default`` dict, accepting the
    current key and the key written by earlier builds. {} if absent."""
    if isinstance(config_non_default, dict):
        for k in EFFECTIVE_CALIBRATION_KEYS:
            v = config_non_default.get(k)
            if isinstance(v, dict):
                return v
    return {}


def _config_diff(config_path: Optional[str]) -> Dict[str, Any]:
    """Scalar config leaves that differ from the packaged defaults (this is
    where e.g. a changed tier_scheme shows up), plus the effective
    [authenticity] section."""
    out: Dict[str, Any] = {}
    try:
        from .config import default_config, load_config
        base = default_config()
        eff = load_config(config_path) if config_path else base

        def walk(a: Any, b: Any, pre: str) -> None:
            if isinstance(b, dict):
                for k, v in b.items():
                    walk((a or {}).get(k) if isinstance(a, dict) else None, v, f"{pre}{k}.")
            elif a != b:
                out[pre[:-1]] = b
        walk(base, eff, "")
        auth = eff.get("authenticity") if isinstance(eff, dict) else None
        if isinstance(auth, dict):
            out["_effective_authenticity"] = {k: v for k, v in auth.items() if not isinstance(v, dict)}
        # The calibrated classification/gating settings are packaged defaults, so they do not show up as
        # "non-default" leaves: record the effective values explicitly so a run's parameters state them.
        # (Runs made with earlier builds stored this block under "_effective_combo_e"; readers of
        # 00_RUN_INFO.json should accept either key: see effective_calibration_block().)
        asg = (eff.get("assignment") or {}) if isinstance(eff, dict) else {}
        smm = (eff.get("summary") or {}) if isinstance(eff, dict) else {}
        out["_effective_calibration"] = {
            "assignment.outside_best_hit_floor_above_genus_min_score_margin":
                asg.get("outside_best_hit_floor_above_genus_min_score_margin"),
            "summary.min_composite_authenticity_v2_high_rank": smm.get("min_composite_authenticity_v2_high_rank"),
            "summary.composite_high_rank_min_lca_above_fraction": smm.get("composite_high_rank_min_lca_above_fraction"),
            "assignment.placeholder_lift": asg.get("placeholder_lift"),
        }
        dmg = (eff.get("damage") or {}) if isinstance(eff, dict) else {}
        if "damage_mode" in dmg:
            out["_effective_damage_mode"] = dmg["damage_mode"]
    except Exception:
        pass
    return out


_ARG_KEYS = (
    "mode", "ref_mode", "threads", "config", "last_whole_read", "em_iterations", "damage_weight",
    "regional_taxa", "plausible_taxa", "simulation", "read_ledger", "no_uniweight", "no_deconvolve",
    "no_supplementary_report", "no_damage_plots", "damage_plot_pages", "viewer_json", "no_viewer",
    "blast_db_dir", "kraken_db", "nodes", "names", "taxonomy_tsv", "last_db_prefix", "use_shared_db",
    "metadata", "udg_treatment", "damage_mode", "sample_sheet",
)


def collect_run_info(
    run_dir: str | Path, args: Any = None, argv: Optional[Sequence[str]] = None,
    status: str = "finished", started: Optional[str] = None,
) -> Dict[str, Any]:
    """Assemble the 00_RUN_INFO.json dict from whatever is available: the
    live argparse namespace (run start/end) and/or files already on disk
    (make-readme on a finished or classify-only run)."""
    run_dir = Path(run_dir)
    version, commit = fillet_version_commit()
    samples = discover_samples(run_dir)
    prev = _read_json(run_dir / RUN_INFO_NAME)
    runtime = _pipeline_runtime(run_dir, samples)
    rt_cfg = runtime.get("config", {}) if isinstance(runtime.get("config"), dict) else {}
    dbmeta = _fillet_db_meta(run_dir, samples)
    stats = _batch_stats(run_dir)

    def arg(name: str) -> Any:
        v = getattr(args, name, None) if args is not None else None
        return v if v not in (None, "") else None

    settings: Dict[str, Any] = {k: arg(k) for k in _ARG_KEYS if arg(k) is not None}
    cfg_path = arg("config")
    cfg_diff = _config_diff(str(cfg_path) if cfg_path else None)
    if not cfg_path and "pipeline_params" in dbmeta:
        settings["pipeline_params_from_fillet_db"] = dbmeta["pipeline_params"]

    whole = arg("last_whole_read")
    if whole is None:
        pp = dbmeta.get("pipeline_params", {}) or {}
        for k, v in pp.items():
            if k.endswith("last_whole_read") or k.endswith("alignment_mode"):
                whole = v
    align_mode = "unknown"
    if whole is not None:
        w = str(whole).strip().lower()
        align_mode = "-T 1 whole-read" if w in ("true", "1", "whole_read", "whole-read", "t1") else "local (-T 0)"
    elif prev.get("alignment", {}).get("mode"):
        align_mode = prev["alignment"]["mode"]

    nt_manifest = dbmeta.get("nt_db_manifest_json") or {}
    kr_manifest = dbmeta.get("kraken_db_manifest_json") or {}
    blast_dir = arg("blast_db_dir") or rt_cfg.get("blast_db_dir") or prev.get("databases", {}).get("blast_db_dir")
    kraken_dir = arg("kraken_db") or rt_cfg.get("kraken_db") or prev.get("databases", {}).get("kraken_db")
    last_prefix = arg("last_db_prefix") or rt_cfg.get("last_db_prefix") or prev.get("databases", {}).get("last_db_prefix")

    libs: List[Dict[str, Any]] = []
    for prefix, ana in samples:
        entry: Dict[str, Any] = {"sample": prefix, "analyses_dir": str(ana.relative_to(run_dir)) if ana != run_dir else "."}
        entry.update(_sample_counts(ana, prefix))
        row = stats.get(prefix)
        if row:
            for src, dst in (("Raw_Reads", "raw_reads"), ("After_Dedup", "after_dedup")):
                if row.get(src):
                    entry[dst] = row[src]
        libs.append(entry)

    cmd_argv = list(argv) if argv is not None else prev.get("command", {}).get("argv")
    config_recorded = bool(cfg_path) or bool(prev.get("config_recorded"))
    info: Dict[str, Any] = {
        "layout_version": LAYOUT_VERSION,
        "status": status,
        "run_name": run_dir.name,
        "run_dir": str(run_dir),
        "started": started or prev.get("started") or _now(),
        "generated": _now(),
        "fillet": {"version": version, "commit": commit},
        "command": {"argv": cmd_argv, "cwd": os.getcwd()},
        "host": {"node": platform.node(), "python": sys.version.split()[0]},
        "threads": arg("threads") or rt_cfg.get("threads") or prev.get("threads"),
        "databases": {
            "blast_db_dir": str(blast_dir) if blast_dir else None,
            "nt_snapshot": nt_manifest.get("nt_snapshot_date") or nt_manifest.get("snapshot_date"),
            "nt_build_id": nt_manifest.get("build_id"),
            "kraken_db": str(kraken_dir) if kraken_dir else None,
            "kraken_build_id": kr_manifest.get("build_id"),
            "taxonomy_nodes": str(arg("nodes")) if arg("nodes") else prev.get("databases", {}).get("taxonomy_nodes"),
            "last_db_prefix": str(last_prefix) if last_prefix else None,
            "regional_taxa": str(arg("regional_taxa")) if arg("regional_taxa") else None,
        },
        "alignment": {"aligner": "LAST", "mode": align_mode},
        "settings": settings,
        "config_recorded": config_recorded or args is not None,
        "config_non_default": cfg_diff,
        "libraries": libs,
        "n_samples": len(libs),
    }
    try:
        _aq = _antiquity_from_dbs(run_dir, samples)
        if _aq:
            info["antiquity"] = antiquity_block(_aq)
        elif isinstance(prev.get("antiquity"), dict):
            info["antiquity"] = prev["antiquity"]      # regenerated without the databases at hand
    except Exception:       # pragma: no cover - README/RUN_INFO must never fail over a descriptive block
        pass
    try:
        from .palaeo_db import builtin_db_status
        _ps = builtin_db_status()
        info["palaeo_db"] = {k: _ps[k] for k in ("available", "path", "size_bytes")}
        if not _ps["available"]:
            info["palaeo_db"]["warning"] = _ps["message"]
    except Exception:       # pragma: no cover - descriptive block only
        pass
    if runtime:
        info["runtime"] ={k: runtime[k] for k in ("status", "total_elapsed", "completed_at") if k in runtime}
    for key in ("versions_json",):
        if key in dbmeta:
            info["tool_versions"] = dbmeta[key]
    return info


# ── rendering ──────────────────────────────────────────────────────────────

def _relic_fullname() -> str:
    try:
        from .authenticity_spokes import RELIC_FULLNAME
        return RELIC_FULLNAME
    except Exception:  # pragma: no cover
        return "RELIC"  # single official expansion lives in authenticity_spokes.RELIC_FULLNAME (W24: no second literal)


def build_index(run_dir: Path) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []

    def add(sample: str, kind: str, path: Path, desc: str) -> None:
        try:
            size = path.stat().st_size
        except OSError:
            return
        try:
            rel = str(path.relative_to(run_dir))
        except ValueError:
            rel = str(path)
        rows.append({"sample": sample, "kind": kind, "relative_path": rel, "size_bytes": size,
                     "size": _human(size), "description": desc})

    for name, kind, desc in _ROOT_FILES:
        p = run_dir / name
        if p.is_file():
            add("", kind, p, desc)
    lib_dir = run_dir / "Libraries"
    if lib_dir.is_dir():
        for p in sorted(lib_dir.glob("*.fillet")):
            add(p.stem, "fillet_db", p, "Interactive per-library database (open with the Fillet GUI / `fillet gui`).")
        for p in sorted((lib_dir / "Batched-Compare").glob("*.fltcomp")) if (lib_dir / "Batched-Compare").is_dir() else []:
            add("", "comparison_db", p, "Multi-sample comparison database.")
    for prefix, ana in discover_samples(run_dir):
        for p in sorted(ana.iterdir()):
            if not p.is_file():
                continue
            if prefix and not p.name.startswith(prefix):
                continue
            hit = _classify_file(p.name)
            if hit and hit[0] not in _INDEX_SKIP:
                add(prefix, hit[0], p, hit[1])
    return rows


def render_readme(info: Dict[str, Any], index: List[Dict[str, Any]]) -> str:
    fil = info.get("fillet", {})
    dbs = info.get("databases", {})
    libs = info.get("libraries", [])
    status = str(info.get("status", "")).upper()
    cmd = info.get("command", {}).get("argv")
    cmd_line = shlex.join(cmd) if cmd else "not recorded (README regenerated after the run by `fillet make-readme`)"
    if len(cmd_line) > 160:
        cmd_line = cmd_line[:157] + "..."
    nt = " / ".join(str(x) for x in (dbs.get("nt_snapshot"), dbs.get("blast_db_dir")) if x) or "not recorded"
    nsamp = len(libs)
    lines: List[str] = [
        f"FILLET RESULTS -- {info.get('run_name', '')}   [{status}]",
        f"Generated {info.get('generated', '')} | Fillet {fil.get('version', '?')} ({_commit_label(fil.get('commit'))}) | {nsamp} sample(s)",
        f"RELIC = {_relic_fullname()}.",
        "",
        "HOW THIS RUN WAS MADE",
        f"  Command   : {cmd_line}",
        f"  NT/BLAST  : {nt}",
        f"  KrakenUniq: {dbs.get('kraken_db') or 'not recorded / not used'}",
        f"  Alignment : LAST, {info.get('alignment', {}).get('mode', 'unknown').replace('unknown', 'mode not recorded')}; "
        f"threads {info.get('threads') or 'not recorded'}",
    ]
    nd = info.get("config_non_default") or {}
    auth = nd.get("_effective_authenticity") or {}
    shown = [f"{k}={v}" for k, v in nd.items() if not k.startswith("_")][:6]
    ts = auth.get("tier_scheme")
    lines.append(f"  Settings  : tier_scheme={ts if ts is not None else 'default'}"
                 + (f"; non-default: {', '.join(shown)}" if shown
                    else ("; config = packaged defaults" if info.get("config_recorded")
                          else "; run config not recorded (packaged defaults shown)"))
                 + (f" (+{len([k for k in nd if not k.startswith('_')]) - 6} more in {RUN_INFO_NAME})"
                    if len([k for k in nd if not k.startswith('_')]) > 6 else ""))
    pdb = info.get("palaeo_db")
    if isinstance(pdb, dict) and pdb.get("available") is False:
        lines.append(f"  WARNING   : {pdb.get('warning') or 'built-in palaeo plausibility database is missing'}")
    aq = info.get("antiquity")
    if isinstance(aq, dict) and isinstance(aq.get("samples"), dict) and aq["samples"]:
        lines.append(f"  Damage mode: {aq.get('n_ancient', 0)} sample(s) ancient, {aq.get('n_modern', 0)} modern "
                     f"(per sample below / {RUN_INFO_NAME} 'antiquity')")
        for sid in sorted(aq["samples"])[:12]:
            lines.append(f"     {sid}: {aq['samples'][sid].get('text', '')}")
        if len(aq["samples"]) > 12:
            lines.append(f"     ... and {len(aq['samples']) - 12} more (see {RUN_INFO_NAME})")
        for _w in (aq.get("control_warnings") or []):          # W79: warning only
            lines.append(f"  WARNING   : {_w}")
    lines += [
        "",
        "START HERE (per sample <s>; Analyses/<s>/)",
        "  Libraries/<s>.fillet                 interactive database: open in the Fillet GUI (`fillet gui <file>`)",
        "  <s>.viewer.html                      standalone browser viewer (no install needed)",
        "  <s>.FINAL_read_classifications.tsv   per-read FINAL calls (FINAL_TAXID / FINAL_NAME / FINAL_RANK)",
        "  <s>.taxon_summary.tsv                per-taxon reads, damage, coverage, evidence tier",
        "  <s>.supplementary_report.xlsx        publication-ready per-taxon table",
        "  <s>_damage_plots.pdf                 per-taxon damage + coverage panels (last page = spoke legend)",
        "  <s>.read2tax.tsv / .lineage_counts.tsv  FINAL (gated, rolled-up) read->taxon and lineage counts",
        "  batch_stats.tsv, read_fate_report.txt, 00_INDEX.tsv, 00_RUN_INFO.json  (run root)",
        "",
        "READING THE RESULTS",
        "  Spider chart: 7 spokes (Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity); the",
        "     RELIC score colours the ring. Fuller = more authentic. Damage pages: C->T at 5' / G->A at 3' ends",
        "     rising above the flat background = authentic ancient-DNA damage; flat = modern or no damage evidence.",
        "  Read fate: input -> preprocessed -> aligned -> assigned -> FINAL (after taxon filters). 'excluded by",
        "     filter' = assigned to a taxon later removed (see filter_removals.tsv; the read rolls up to its",
        "     nearest surviving ancestor in FINAL_*); 'unclassified' = unresolved, not wrong.",
        "  FINAL vs RAW: use FINAL_* files. *.read_assignments.tsv is RAW (pre-gate); *.final_classifications.tsv",
        "     is a legacy-named copy of the FINAL file (removed after this release).",
        "",
        "SAMPLES",
    ]
    for e in libs[:12]:
        bits = []
        if e.get("raw_reads"):
            bits.append(f"{e['raw_reads']} raw reads")
        if e.get("n_assigned") is not None:
            bits.append(f"{e['n_assigned']} assigned")
        if e.get("n_taxa") is not None:
            bits.append(f"{e['n_taxa']} taxa")
        lines.append(f"  {e['sample']}: " + (", ".join(bits) or "see Analyses/"))
    if nsamp > 12:
        lines.append(f"  ... and {nsamp - 12} more (see {INDEX_NAME})")
    work = [n for n in ("RunData", "shared_last_db") if (Path(info.get("run_dir", "")) / n).is_dir()]
    lines += [
        "",
        "FOLDERS: Libraries/ result DBs | Analyses/ per-sample outputs | Benchmarks/, Metadata/ if present"
        + (f" | {' + '.join(w + '/' for w in work)} working files (safe to delete once the .fillet exists)" if work else ""),
        f"{len(index)} key files listed in {INDEX_NAME}.",
    ]
    return "\n".join(lines) + "\n"


def render_sample_readme(info: Dict[str, Any], entry: Dict[str, Any], files: Dict[str, Path]) -> str:
    fil = info.get("fillet", {})
    s = entry["sample"]
    head = f"{s} -- Fillet {fil.get('version', '?')} | {str(info.get('generated', ''))[:10]}"
    if entry.get("raw_reads"):
        head += f" | {entry['raw_reads']} raw reads"
    if entry.get("n_assigned") is not None:
        head += f" | {entry['n_assigned']} assigned"
    if entry.get("n_taxa") is not None:
        head += f" | {entry['n_taxa']} taxa"
    tiers = entry.get("tier_counts") or {}
    if tiers:
        # W41b (B12): the flagged tier (6 in c6 files, 0 in older schemes) is named so the strip is self-explanatory
        head += " | tiers " + ", ".join(f"{k}:{v}" + (" flagged" if str(k) in ("6", "0") else "")
                                         for k, v in sorted(tiers.items()))

    def have(kind: str, fallback: str) -> str:
        p = files.get(kind)
        return p.name if p else fallback + " (not written)"

    lines = [
        head,
        f"Open       : Libraries/{s}.fillet in the Fillet GUI, or {have('viewer_html', s + '.viewer.html')} in a browser",
        f"Per-read   : {have('final_read_classifications', s + '.FINAL_read_classifications.tsv')} -- use FINAL_TAXID/FINAL_NAME/FINAL_RANK;",
        "             was_filtered/filter_reason say why a read rolled up to an ancestor.",
        f"Per-taxon  : {have('taxon_summary', s + '.taxon_summary.tsv')} | {have('supplementary_xlsx', s + '.supplementary_report.xlsx')}",
        f"Damage     : {have('damage_plots_pdf', s + '_damage_plots.pdf')} -- one panel row per taxon: C->T (5') / G->A (3') damage",
        "             curves, read-length distribution, coverage, and the 7-spoke authenticity chart (legend on the last",
        f"             page). Spokes: Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity; RELIC = {_relic_fullname()}.",
        "Read fate  : read_fate_report.txt at the run root (input -> preprocessed -> aligned -> assigned -> FINAL).",
        f"FINAL tables: {have('read2tax', s + '.read2tax.tsv')}, {have('lineage_counts', s + '.lineage_counts.tsv')} (gated, rolled-up calls).",
        f"Audit      : {have('filter_removals', s + '.filter_removals.tsv')}, {have('plausibility_audit', s + '.plausibility_audit.tsv')}",
    ]
    raw = files.get("raw_read_assignments")
    if raw:
        lines.append(f"RAW (not for interpretation): {raw.name} ({_human(raw.stat().st_size)})")
    if any(k.startswith("benchmark") for k in files):
        lines.append("Benchmark-only: <sample>.simulation_* files (present because --simulation was used).")
    return "\n".join(lines) + "\n"


# ── VERIFY ─────────────────────────────────────────────────────────────────

def verify_run(run_dir: str | Path, libraries: Optional[Iterable[str]] = None,
               want_simulation: Optional[bool] = None) -> Tuple[bool, List[str], int]:
    """Post-run completeness check (port of the harness tools/verify_batch.py).

    Returns (passed, failure messages, n_libraries). Checks, per library:
    batch_progress.json status 'complete' (when that file exists), the
    Libraries/<lib>.fillet database, the FINAL classification file, and the
    taxon summary; simulation_summary only if *want_simulation* (None =
    auto: required only when any library has one)."""
    run_dir = Path(run_dir)
    libs = list(libraries) if libraries is not None else [p for p, _ in discover_samples(run_dir)]
    bad: List[str] = []
    prog = _read_json(run_dir / "batch_progress.json")
    ana_of = dict(discover_samples(run_dir))
    want_simulation = bool(want_simulation)
    for lib in libs:
        if prog:
            st = prog.get(lib, {}).get("status") if isinstance(prog.get(lib), dict) else None
            if st != "complete":
                bad.append(f"{lib}: batch_progress status={st!r}")
        ana = ana_of.get(lib, run_dir / "Analyses" / lib)
        from .io import final_classifications_path
        if not final_classifications_path(ana, lib).is_file():
            bad.append(f"{lib}: missing FINAL read classifications in {ana}")
        if not (ana / f"{lib}.taxon_summary.tsv").is_file():
            bad.append(f"{lib}: missing {lib}.taxon_summary.tsv")
        if not (run_dir / "Libraries" / f"{lib}.fillet").is_file():
            bad.append(f"{lib}: missing Libraries/{lib}.fillet")
        if want_simulation and not (ana / f"{lib}.simulation_summary.tsv").is_file():
            bad.append(f"{lib}: missing {lib}.simulation_summary.tsv")
    return (not bad), bad, len(libs)


def write_verify(run_dir: str | Path, **kw: Any) -> Path:
    ok, bad, n = verify_run(run_dir, **kw)
    path = Path(run_dir) / VERIFY_NAME
    try:
        from .palaeo_db import builtin_db_status
        _ps = builtin_db_status()
        _pal = ("WARN: " + _ps["message"] + "\n") if not _ps["available"] else (
            f"OK: built-in palaeo database present ({_ps['size_bytes']} bytes)\n")
    except Exception:       # pragma: no cover
        _pal = ""
    body = _pal + "".join(f"FAIL: {b}\n" for b in bad) + f"VERIFY_BATCH {'PASSED' if ok else 'FAILED'} ({n} libraries)\n"
    path.write_text(body, encoding="utf-8")
    return path


# ── public writers ─────────────────────────────────────────────────────────

def write_sample_readme(run_dir: str | Path, prefix: str, analyses_dir: str | Path,
                        info: Optional[Dict[str, Any]] = None) -> Optional[Path]:
    """Write <analyses_dir>/<prefix>.README.txt. Never raises."""
    try:
        run_dir, analyses_dir = Path(run_dir), Path(analyses_dir)
        info = info or collect_run_info(run_dir, status="finished")
        entry = next((e for e in info.get("libraries", []) if e["sample"] == prefix),
                     {"sample": prefix, **_sample_counts(analyses_dir, prefix)})
        files: Dict[str, Path] = {}
        for p in sorted(analyses_dir.iterdir()):
            if p.is_file() and p.name.startswith(prefix):
                hit = _classify_file(p.name)
                if hit and hit[0] not in files:
                    files[hit[0]] = p
        out = analyses_dir / f"{prefix}{SAMPLE_README_SUFFIX}"
        out.write_text(render_sample_readme(info, entry, files), encoding="utf-8")
        return out
    except (OSError, ValueError, KeyError):
        return None


def write_run_readme(
    run_dir: str | Path, args: Any = None, argv: Optional[Sequence[str]] = None,
    status: str = "finished", per_sample: bool = True, verify: bool = False,
) -> List[Path]:
    """Write 00_README.txt, 00_INDEX.tsv, 00_RUN_INFO.json (+ COMMAND.txt when
    absent, per-sample READMEs, optional VERIFY.txt). Call with
    status="running" at run start and "finished" at the end. Never raises."""
    written: List[Path] = []
    try:
        run_dir = Path(run_dir)
        run_dir.mkdir(parents=True, exist_ok=True)
        argv = list(argv) if argv is not None else (list(sys.argv) if args is not None else None)
        info = collect_run_info(run_dir, args=args, argv=argv, status=status)
        index = build_index(run_dir)
        (run_dir / RUN_INFO_NAME).write_text(json.dumps(info, indent=2, default=str) + "\n", encoding="utf-8")
        written.append(run_dir / RUN_INFO_NAME)
        (run_dir / README_NAME).write_text(render_readme(info, index), encoding="utf-8")
        written.append(run_dir / README_NAME)
        fields = ["sample", "kind", "relative_path", "size_bytes", "size", "description"]
        with (run_dir / INDEX_NAME).open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, delimiter="\t", fieldnames=fields)
            w.writeheader()
            w.writerows(index)
        written.append(run_dir / INDEX_NAME)
        cmd_path = run_dir / COMMAND_NAME
        if not cmd_path.exists() and info["command"]["argv"]:
            cmd_path.write_text(
                shlex.join(info["command"]["argv"]) + f"\n# cwd: {info['command']['cwd']}\n# date: {info['generated']}\n",
                encoding="utf-8")
            written.append(cmd_path)
        if per_sample:
            for prefix, ana in discover_samples(run_dir):
                p = write_sample_readme(run_dir, prefix, ana, info)
                if p:
                    written.append(p)
        if verify and status != "running":
            written.append(write_verify(run_dir))
    except (OSError, ValueError, sqlite3.Error):
        pass
    return written


def migrate_final_names(run_dir: str | Path) -> List[Path]:
    """For runs made before the rename: stream <s>.final_classifications.tsv
    into <s>.FINAL_read_classifications.tsv (ALL-CAPS FINAL_* header) where the
    new file is absent. The old file is left untouched."""
    out: List[Path] = []
    from .io import FINAL_CLASSIFICATION_FIELDS, FINAL_CLASSIFICATIONS_SUFFIX, LEGACY_FINAL_CLASSIFICATIONS_SUFFIX
    for prefix, ana in discover_samples(Path(run_dir)):
        old = ana / f"{prefix}{LEGACY_FINAL_CLASSIFICATIONS_SUFFIX}"
        new = ana / f"{prefix}{FINAL_CLASSIFICATIONS_SUFFIX}"
        if not old.is_file() or new.exists():
            continue
        tmp = new.with_suffix(".tsv.tmp")
        with old.open(encoding="utf-8", newline="") as src, tmp.open("w", encoding="utf-8", newline="") as dst:
            reader = csv.reader(src, delimiter="\t")
            header = next(reader, None) or []
            m = {"final_taxid": "FINAL_TAXID", "final_name": "FINAL_NAME", "final_rank": "FINAL_RANK"}
            w = csv.writer(dst, delimiter="\t")
            w.writerow([m.get(h, h) for h in header])
            w.writerows(reader)
        os.replace(tmp, new)
        out.append(new)
    return out
