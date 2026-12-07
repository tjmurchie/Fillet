"""viewer_sqlite — SQLite-backed Fillet viewer database schema and I/O.

Writes and reads the self-contained ``.fillet`` SQLite files that store all
classification results in a single portable database.  A ``.fillet`` file
contains five main tables: ``meta`` (key/value run metadata), ``taxon``
(taxonomy tree nodes), ``summary`` (per-taxon per-sample metrics),
``read_assignment`` (per-read LCA result), and ``pipeline_params`` (pipeline
provenance).  Optional tables: ``deconvolution``, ``dark_taxon``.

Key classes / functions:
  write_viewer_sqlite()    — create a new .fillet from taxonomy + assignments
  ViewerDB                 — read-only query interface for the GUI
  merge_viewer_dbs()       — merge multiple .fillet files into one .fltcomp
  write_pipeline_params()  — upsert pipeline provenance params
  diff_pipeline_params()   — find differing params across multiple .fillet files
  serve_viewer()           — local HTTP server for the web-based viewer

Called by: cli.py (cmd_classify, cmd_merge), metagenome.py, gui/main_window.py
Calls:     taxonomy.py (Taxonomy object), io.py (ReadAssignment, TaxonSummary)
"""
from __future__ import annotations

import csv
import datetime
import gzip
import json
import os
import sqlite3
import tempfile
import threading
import time
import urllib.parse
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Set, Tuple

from .authenticity_spokes import tier_rank
from .relic_lca import ReadAssignment, TaxonSummary, compute_damage_pattern
from .taxonomy import Taxonomy
from .viewer import _blank_metrics

# v5: simulation_summary gained the n_TP_conservative column. Written but not
# itself enforced as a hard gate on open -- see ViewerDB.schema_version()/the
# defensive column-read in simulation_summary() below, so opening an older
# .fillet file with code that expects a newer column degrades gracefully
# instead of failing.
# v6: simulation_summary gained n_FP_{moderate,severe}_{species,ancestral} (the
# fp_specificity() call-specificity axis, 2026-08-18) -- sub-splits of the
# existing n_FP_moderate/n_FP_severe totals, which are themselves untouched.
# simulation_truth gained a matching fp_specificity TEXT column. Same
# graceful-degradation contract as v5.
# v7: read_assignment gained a best_subject_id TEXT column (+ index), populated
# directly from the in-memory ReadAssignment at write time. Lets a reader that
# only needs this one field (e.g. assembly_readiness.py's
# _load_primary_accessions()) do a plain indexed column scan instead of
# json.loads()-ing every row's payload_json just to pull one key back out of
# it. A .fillet file written before v7 simply lacks the column -- readers must
# detect that (PRAGMA table_info / _table_columns()) and fall back to the old
# payload_json-parsing method for those files, same graceful-degradation
# contract as v5/v6.
# v8: simulation_summary gained n_input_reads/n_never_aligned/recall_of_input/
# mean_tas_of_input -- true-input-denominator columns computed from the
# original query FASTA (score_simulation_from_read_rows(query_fasta_path=...)),
# alongside (never replacing) the existing n_simulated/recall/mean_tas columns,
# which are silently scoped to reads that produced an assignment row (a read
# with zero LAST alignment blocks is invisible to them). Only populated when a
# query FASTA was supplied at scoring time; 0/0.0 otherwise, same
# graceful-degradation contract as v5/v6/v7.
SCHEMA_VERSION = 8


def _j(x: object) -> str:
    return json.dumps(x, ensure_ascii=False, separators=(",", ":"))


def _nan_to_none(v: object) -> Optional[float]:
    try:
        x = float(v)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
    return None if x != x else x


def _float_or_none(v: object) -> Optional[float]:
    try:
        return float(v)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _nodes_dmp_mtime_iso(nodes_dmp_path: Optional[str | Path]) -> Optional[str]:
    """Return ISO-8601 mtime of nodes.dmp, or None if unavailable."""
    if not nodes_dmp_path:
        return None
    try:
        mtime = Path(nodes_dmp_path).stat().st_mtime
        return datetime.datetime.fromtimestamp(mtime, tz=datetime.timezone.utc).strftime("%Y-%m-%d")
    except OSError:
        return None


def taxonomy_age_warning_for_date(nodes_date: Optional[str], warn_after_days: int = 180) -> Optional[str]:
    """Shared by ViewerDB.taxonomy_age_warning() (GUI, checks a stored .fillet
    meta date) and the CLI's own launch-time freshness check (checks a live
    nodes.dmp path via _nodes_dmp_mtime_iso) -- one wording/threshold so a
    build-time warning and the GUI's open-time warning never disagree."""
    if not nodes_date:
        return None
    try:
        dt = datetime.datetime.strptime(nodes_date, "%Y-%m-%d").date()
    except ValueError:
        return None
    age_days = (datetime.date.today() - dt).days
    if age_days >= warn_after_days:
        months = age_days // 30
        return (
            f"Taxonomy database is {months} months old (nodes.dmp from {nodes_date}). "
            "Consider running `fillet update-taxonomy` to download a fresh NCBI taxonomy."
        )
    return None


# ── zip-container helpers ─────────────────────────────────────────────────────
# A .fillet file may be either:
#   1. A raw SQLite file (legacy / default for v0.x)
#   2. A zip archive containing `database.db` + `metadata.json` (v1.0+)
# Magic-byte detection lets us handle both transparently.

_ZIP_MAGIC = b"PK\x03\x04"
_FILLET_DB_ENTRY = "database.db"


def _detect_fillet_fmt(path: str | Path) -> str:
    """Return 'zip' or 'sqlite' based on file magic bytes."""
    try:
        with open(path, "rb") as f:
            magic = f.read(4)
    except OSError:
        return "sqlite"
    return "zip" if magic[:4] == _ZIP_MAGIC else "sqlite"


def _extract_db_from_zip(zip_path: str | Path) -> tuple[str, Callable[[], None]]:
    """Extract the SQLite database from a zip .fillet to a named temp file.

    Returns (temp_path, cleanup_fn).  The caller is responsible for calling
    cleanup_fn() when the database is no longer needed.
    """
    tmp_fd, tmp_path = tempfile.mkstemp(suffix=".fillet_tmp.db")
    os.close(tmp_fd)
    try:
        with zipfile.ZipFile(str(zip_path), "r") as zf:
            names = zf.namelist()
            db_entries = [n for n in names if n != "metadata.json" and not n.endswith("/")]
            if not db_entries:
                raise ValueError(f"No database entry found inside {zip_path}")
            # Prefer the canonical entry name; fall back to whatever is present
            db_entry = _FILLET_DB_ENTRY if _FILLET_DB_ENTRY in db_entries else db_entries[0]
            with zf.open(db_entry) as src, open(tmp_path, "wb") as dst:
                import shutil
                shutil.copyfileobj(src, dst)
    except Exception:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass
        raise

    def _cleanup() -> None:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass

    return tmp_path, _cleanup


def _wrap_sqlite_in_zip(sqlite_path: str | Path, zip_path: str | Path, level: int = 9) -> None:
    """Pack a SQLite file into a zip .fillet container (database.db + metadata.json)."""
    from .compress import build_metadata as _build_meta
    meta = _build_meta(str(sqlite_path))
    _CHUNK = 1 << 20  # 1 MB
    src_size = os.path.getsize(str(sqlite_path))
    with zipfile.ZipFile(str(zip_path), "w", compression=zipfile.ZIP_DEFLATED,
                         compresslevel=level) as zf:
        zf.writestr("metadata.json", json.dumps(meta, indent=2, ensure_ascii=False))
        with open(str(sqlite_path), "rb") as f_in:
            with zf.open(_FILLET_DB_ENTRY, "w", force_zip64=True) as f_out:
                written = 0
                while written < src_size:
                    chunk = f_in.read(_CHUNK)
                    if not chunk:
                        break
                    f_out.write(chunk)
                    written += len(chunk)


# ─────────────────────────────────────────────────────────────────────────────

# Called-here tallies: simulated reads grouped by the taxon they were CALLED at
# (plus their true taxon and the categorize_call() grade), TN/unclassified
# excluded. Optional table -- older .fillet files lack it and ViewerDB falls
# back to deriving the same tallies from simulation_truth, or to the legacy
# truth-based node colouring when neither exists. The table is a cache of
# GROUP BY called_taxid, true_taxid, category over simulation_truth, so it can
# always be rebuilt (see backfill_simulation_called_summary()).
_SIM_CALLED_DDL = """
        CREATE TABLE IF NOT EXISTS simulation_called_summary(
            sample_id TEXT,
            called_taxid TEXT,
            true_taxid TEXT,
            category TEXT,
            n INTEGER DEFAULT 0,
            PRIMARY KEY(sample_id, called_taxid, true_taxid, category)
        );
"""


def _write_simulation_called_summary(
    cur: "sqlite3.Cursor", sample_id: str, read_rows: Optional[List[Dict]],
) -> None:
    """(Re)write this sample's called-here tallies from per-read score rows."""
    from .simulation import called_tally_rows
    cur.execute("DELETE FROM simulation_called_summary WHERE sample_id=?", (sample_id,))
    cur.executemany(
        "INSERT OR REPLACE INTO simulation_called_summary"
        "(sample_id, called_taxid, true_taxid, category, n) VALUES(?,?,?,?,?)",
        [
            (sample_id, t["called_taxid"], t["true_taxid"], t["category"], int(t["n"]))
            for t in called_tally_rows(read_rows or [])
        ],
    )


def backfill_simulation_called_summary(db_path: str | Path) -> int:
    """Upgrade an existing raw-SQLite .fillet that has ``simulation_truth`` but
    no ``simulation_called_summary`` (scored before called-here colouring
    existed) -- no re-classification or re-scoring needed, since the per-read
    (true, called, category) grading is already stored. Returns the number of
    tally rows written (0 if there was nothing to derive from).

    Only plain raw-SQLite files can be upgraded in place; a zip-container or
    otherwise compressed .fillet raises ``ValueError`` (unchanged on disk)."""
    try:
        with open(db_path, "rb") as _f:
            _magic = _f.read(16)
    except OSError as exc:
        raise ValueError(f"cannot read {db_path}: {exc}") from exc
    if _magic and not _magic.startswith(b"SQLite format 3\x00"):
        raise ValueError(
            f"{db_path} is not a raw-SQLite .fillet (zip/compressed container?); "
            "decompress it to a raw SQLite file first -- it was not modified"
        )
    con = sqlite3.connect(str(db_path))
    try:
        cur = con.cursor()
        has_truth = cur.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='simulation_truth'"
        ).fetchone()
        if not has_truth:
            return 0
        cur.executescript(_SIM_CALLED_DDL)
        cur.execute("DELETE FROM simulation_called_summary")
        cur.execute(
            """INSERT INTO simulation_called_summary(sample_id, called_taxid, true_taxid, category, n)
            SELECT sample_id, called_taxid, true_taxid, category, COUNT(*)
            FROM simulation_truth
            WHERE called_taxid IS NOT NULL AND called_taxid NOT IN ('', '0')
              AND category IN ('TP_exact','TP_conservative','pTP','near_TP','FP_moderate','FP_severe')
            GROUP BY sample_id, called_taxid, true_taxid, category"""
        )
        n = cur.execute("SELECT COUNT(*) FROM simulation_called_summary").fetchone()[0]
        con.commit()
        return int(n)
    finally:
        con.close()


def _write_simulation_tables(
    cur: "sqlite3.Cursor",
    sample_id: str,
    read_rows: Optional[List[Dict]],
    taxon_rows: Optional[List[Dict]],
) -> None:
    """Insert --simulation results (from simulation.py's read_scores_to_rows()/
    taxon_summaries_to_rows()) into the simulation_truth/simulation_summary
    tables. Shared by write_viewer_sqlite() (fresh DB) and
    write_simulation_results_to_db() (retrofitting an existing .fillet file).
    Assumes the two tables already exist (CREATE TABLE IF NOT EXISTS in both
    callers) -- a no-op if both row lists are empty/None.
    """
    if read_rows:
        # read_key: reuse r["source_key"] when the caller supplied one
        # (simulation.py's ReadScore.source_key, threaded through by
        # read_scores_to_rows()) -- this is the SAME read_key the matching
        # read_assignment row already has/will get, so a later JOIN on
        # read_key between simulation_truth and read_assignment for the same
        # physical read actually matches. FIXED 2026-09-16: this table used
        # to build read_key from its OWN independent positional index
        # (enumerate(read_rows)), which diverges from read_assignment's own
        # independent index whenever the two source lists differ in
        # length/order/filtering -- which they always do in practice,
        # because score_simulation_from_read_rows() drops any row with no
        # resolvable ground-truth accession, while read_assignment's writer
        # keeps every row. Confirmed on real data: only ~34% of a real
        # WEurope .fillet's simulation_truth rows matched read_assignment via
        # the old scheme. A `::{i}` positional-index fallback (still, not a
        # plain f"{sample_id}::{read_id}") is kept ONLY for rows with no
        # source_key at all (e.g. score_dedup_dropped_as_tn's PCR-duplicate
        # population, which never had a read_assignment row to match in the
        # first place -- see ReadScore.source_key's docstring) -- multiple
        # physical reads can still legitimately share a read_id there, and an
        # index-free key would silently collapse them via INSERT OR REPLACE,
        # reintroducing the exact undercount the row-preserving scoring path
        # exists to fix, just at the SQLite-persistence step instead of at
        # scoring time.
        _fallback_i = 0
        _rows_out = []
        for r in read_rows:
            _key = r.get("source_key")
            if not _key:
                _fallback_i += 1
                _key = f"{sample_id}::{r['read_id']}::nomatch::{_fallback_i}"
            _rows_out.append((
                _key, r["read_id"], sample_id,
                r["true_taxid"], r["called_taxid"], r["category"],
                float(r["lineage_recall"]), float(r["lineage_divergence"]), float(r["tas"]),
                r.get("fp_specificity") or None,
            ))
        cur.executemany(
            """INSERT OR REPLACE INTO simulation_truth
            (read_key, read_id, sample_id, true_taxid, called_taxid, category,
             lineage_recall, lineage_divergence, tas, fp_specificity)
            VALUES(?,?,?,?,?,?,?,?,?,?)""",
            _rows_out,
        )
        _write_simulation_called_summary(cur, sample_id, read_rows)
    if taxon_rows:
        cur.executemany(
            """INSERT OR REPLACE INTO simulation_summary
            (taxid, sample_id, name, n_simulated, n_TP_exact, n_TP_conservative, n_near_TP, n_pTP,
             n_FP_moderate, n_FP_severe, n_FP_moderate_species, n_FP_moderate_ancestral,
             n_FP_severe_species, n_FP_severe_ancestral, n_unclassified, n_TN, recall, divergence, mean_tas,
             n_input_reads, n_never_aligned, recall_of_input, mean_tas_of_input)
            VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
            [
                (
                    r["taxid"], sample_id, r["name"],
                    int(r["n_simulated"]), int(r["n_TP_exact"]), int(r.get("n_TP_conservative", 0)),
                    int(r["n_near_TP"]), int(r["n_pTP"]),
                    int(r["n_FP_moderate"]), int(r["n_FP_severe"]),
                    int(r.get("n_FP_moderate_species", 0)), int(r.get("n_FP_moderate_ancestral", 0)),
                    int(r.get("n_FP_severe_species", 0)), int(r.get("n_FP_severe_ancestral", 0)),
                    int(r["n_unclassified"]), int(r["n_TN"]),
                    float(r["recall"]), float(r["divergence"]), float(r["mean_tas"]),
                    int(r.get("n_input_reads", 0) or 0), int(r.get("n_never_aligned", 0) or 0),
                    float(r.get("recall_of_input", 0.0) or 0.0), float(r.get("mean_tas_of_input", 0.0) or 0.0),
                )
                for r in taxon_rows
            ],
        )


def write_simulation_results_to_db(
    db_path: str | Path,
    sample_id: str,
    read_rows: List[Dict],
    taxon_rows: List[Dict],
    taxonomy: Optional[Taxonomy] = None,
) -> None:
    """Retrofit --simulation results into an EXISTING .fillet database (raw
    SQLite only -- zip-container .fillet files aren't writable in place; the
    caller should decompress/recompress around this if needed). Used by
    `fillet score-simulation` when its INPUT was a .fillet file, so results
    persist for the GUI the same way a fresh --simulation run's do, not just
    as sidecar TSVs.

    Creates the two tables if they don't exist yet (an older .fillet file
    predating this feature) rather than assuming write_viewer_sqlite() already
    made them.

    *taxonomy*, if supplied, backfills the `taxon` table with the lineage of
    every TRUE/simulated taxid in *taxon_rows* that isn't already present --
    the same gap write_viewer_sqlite() closes for a fresh --simulation run.
    Without it, a true taxon whose reads were LCA-called at a higher-rank
    ancestor (never at the true taxid itself) has no lineage in the taxon
    table, so ViewerDB.payload() can't roll its simulation category up onto
    the displayed ancestor node -- it stays grey under "Simulation truth"
    colouring. Omit only for backward-compatible callers that can't supply one.
    """
    con = sqlite3.connect(str(db_path))
    try:
        cur = con.cursor()
        if taxonomy is not None:
            cur.execute("CREATE TABLE IF NOT EXISTS taxon("
                        "taxid TEXT PRIMARY KEY, parent_taxid TEXT, name TEXT, rank TEXT)")
            lineage_rows = []
            for row in taxon_rows:
                tid = str(row.get("taxid") or "")
                if tid and taxonomy.exists(tid):
                    for atid in taxonomy.ancestors(tid, include_self=True):
                        lineage_rows.append(
                            (atid, taxonomy.parent(atid), taxonomy.name(atid), taxonomy.rank(atid))
                        )
            if lineage_rows:
                cur.executemany("INSERT OR IGNORE INTO taxon VALUES(?,?,?,?)", lineage_rows)
        cur.executescript(
            """
            CREATE TABLE IF NOT EXISTS simulation_truth(
                read_key TEXT PRIMARY KEY,
                read_id TEXT,
                sample_id TEXT,
                true_taxid TEXT,
                called_taxid TEXT,
                category TEXT,
                lineage_recall REAL,
                lineage_divergence REAL,
                tas REAL,
                fp_specificity TEXT
            );
            CREATE INDEX IF NOT EXISTS idx_simtruth_sample ON simulation_truth(sample_id);
            CREATE INDEX IF NOT EXISTS idx_simtruth_true_taxid ON simulation_truth(true_taxid);
            CREATE INDEX IF NOT EXISTS idx_simtruth_category ON simulation_truth(category);
            CREATE TABLE IF NOT EXISTS simulation_summary(
                taxid TEXT,
                sample_id TEXT,
                name TEXT,
                n_simulated INTEGER DEFAULT 0,
                n_TP_exact INTEGER DEFAULT 0,
                n_TP_conservative INTEGER DEFAULT 0,
                n_near_TP INTEGER DEFAULT 0,
                n_pTP INTEGER DEFAULT 0,
                n_FP_moderate INTEGER DEFAULT 0,
                n_FP_severe INTEGER DEFAULT 0,
                n_FP_moderate_species INTEGER DEFAULT 0,
                n_FP_moderate_ancestral INTEGER DEFAULT 0,
                n_FP_severe_species INTEGER DEFAULT 0,
                n_FP_severe_ancestral INTEGER DEFAULT 0,
                n_unclassified INTEGER DEFAULT 0,
                n_TN INTEGER DEFAULT 0,
                recall REAL DEFAULT 0,
                divergence REAL DEFAULT 0,
                mean_tas REAL DEFAULT 0,
                n_input_reads INTEGER DEFAULT 0,
                n_never_aligned INTEGER DEFAULT 0,
                recall_of_input REAL DEFAULT 0,
                mean_tas_of_input REAL DEFAULT 0,
                PRIMARY KEY(taxid, sample_id)
            );
            CREATE INDEX IF NOT EXISTS idx_simsummary_sample ON simulation_summary(sample_id);
            """ + _SIM_CALLED_DDL
        )
        # Add new columns to older DBs that may lack them (idempotent) -- CREATE
        # TABLE IF NOT EXISTS above is a no-op against an existing table, so a
        # .fillet file predating a schema bump (e.g. n_TP_conservative, v4->v5,
        # commit 8a3a10b) would otherwise fail the INSERT below with "no column
        # named n_TP_conservative" -- same migration idiom already used for the
        # deconvolution table.
        for _col, _typedef in [
            ("n_TP_conservative", "INTEGER DEFAULT 0"),
            ("n_FP_moderate_species", "INTEGER DEFAULT 0"),
            ("n_FP_moderate_ancestral", "INTEGER DEFAULT 0"),
            ("n_FP_severe_species", "INTEGER DEFAULT 0"),
            ("n_FP_severe_ancestral", "INTEGER DEFAULT 0"),
            ("n_input_reads", "INTEGER DEFAULT 0"),
            ("n_never_aligned", "INTEGER DEFAULT 0"),
            ("recall_of_input", "REAL DEFAULT 0"),
            ("mean_tas_of_input", "REAL DEFAULT 0"),
        ]:
            try:
                cur.execute(f"ALTER TABLE simulation_summary ADD COLUMN {_col} {_typedef}")
            except Exception:
                pass  # column already exists
        try:
            cur.execute("ALTER TABLE simulation_truth ADD COLUMN fp_specificity TEXT")
        except Exception:
            pass  # column already exists
        _write_simulation_tables(cur, sample_id, read_rows, taxon_rows)
        con.commit()
    finally:
        con.close()


def write_simulation_metadata_to_db(db_path: str | Path, metadata: Dict[str, str]) -> None:
    """Retrofit simulation-variable metadata (damage/fragment-length
    params, age, free-form notes -- see simulation.py's
    SIMULATION_METADATA_FIELDS/parse_simulation_metadata_file()) into an
    EXISTING .fillet database's meta table, the same key (`simulation_metadata_json`)
    write_viewer_sqlite() writes for a fresh DB. Used by `fillet score-simulation`
    for the standalone post-hoc scoring path. No-op if *metadata* is empty --
    an empty dict must never overwrite metadata a prior run already wrote.
    """
    if not metadata:
        return
    con = sqlite3.connect(str(db_path))
    try:
        cur = con.cursor()
        cur.execute("CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        cur.execute(
            "INSERT OR REPLACE INTO meta(key, value) VALUES('simulation_metadata_json', ?)",
            (_j(metadata),),
        )
        con.commit()
    finally:
        con.close()


def write_viewer_sqlite(
    db_path: str | Path,
    taxonomy: Taxonomy,
    assignments: List[ReadAssignment],
    summaries: List[TaxonSummary],
    *,
    max_embed_reads: int = 0,
    nodes_dmp_path: Optional[str | Path] = None,
    deconvolution_rows: Optional[List[Dict]] = None,
    dark_taxids_tsv: Optional[Path] = None,
    run_config: Optional[Dict] = None,
    sample_metadata: Optional[Dict[str, Dict]] = None,
    zip_container: bool = False,
    simulation_sample_id: Optional[str] = None,
    simulation_read_rows: Optional[List[Dict]] = None,
    simulation_taxon_rows: Optional[List[Dict]] = None,
    simulation_metadata: Optional[Dict[str, str]] = None,
    nt_db_manifest: Optional[Dict] = None,
    kraken_db_manifest: Optional[Dict] = None,
    antiquity_decisions: Optional[Dict[str, Dict]] = None,
    gui_cache_assembly: bool = True,
    gui_cache_topn: bool = True,
    gui_cache_damage: bool = True,
    gui_cache_coverage: bool = True,
) -> None:
    """Write an SQLite-backed Fillet viewer database.

    gui_cache_damage / gui_cache_coverage (W63, config ``[export] gui_cache_damage`` / ``gui_cache_coverage``): also
    write ``gui_damage_taxon`` (per sample x taxon additive C->T / G->A counts at positions 1-25 + fragment-length
    histogram) and ``gui_cov_ref`` + ``gui_cov_taxon`` (per sample x taxon x reference depth bins and packed
    intervals), accumulated in the read loop below from the hits it already decodes (no second decode).

    gui_cache_assembly (W59, config ``[export] gui_cache_assembly``): also write the display-only
    ``assembly_candidates`` + ``gui_cache_meta`` tables (see gui_cache.py) from the in-memory hits,
    in the same transaction.  Output-only: no classification column, summary or gate is read from or
    changed by it; a failure to build it is reported and the export continues without it.
    gui_cache_topn (config ``[export] gui_cache_topn``): also write ``gui_topn_reads`` (per sample x taxon
    top-500 read rowids by posterior) so the Alignment tab fetches only 500 reads by rowid.

    The DB stores the full taxonomy skeleton required for supported nodes, per-sample
    taxon metrics, and all read/alignment evidence. The HTML viewer served by
    `fillet serve-viewer` loads the tree first and fetches supporting reads only
    when a node is selected.

    Args:
        zip_container: If True, write as a zip archive (.fillet zip-container format)
            containing ``database.db`` + ``metadata.json``.  The resulting file
            is readable by ViewerDB and ``fillet decompress``.  Defaults to False
            (raw SQLite) for backward compatibility; will default to True in v1.0.
    """
    db_path = Path(db_path)
    db_path.parent.mkdir(parents=True, exist_ok=True)
    if db_path.exists():
        db_path.unlink()
    con = sqlite3.connect(str(db_path))
    cur = con.cursor()
    cur.executescript(
        """
        PRAGMA journal_mode=DELETE;
        CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
        CREATE TABLE taxon(
            taxid TEXT PRIMARY KEY,
            parent_taxid TEXT,
            name TEXT,
            rank TEXT
        );
        CREATE INDEX idx_taxon_parent ON taxon(parent_taxid);
        CREATE TABLE summary(
            taxid TEXT,
            sample_id TEXT,
            metrics_json TEXT NOT NULL,
            flags TEXT DEFAULT '',
            PRIMARY KEY(taxid, sample_id)
        );
        CREATE INDEX idx_summary_taxid ON summary(taxid);
        CREATE INDEX idx_summary_sample ON summary(sample_id);
        CREATE TABLE read_assignment(
            read_key TEXT PRIMARY KEY,
            read_id TEXT,
            sample_id TEXT,
            assigned_taxid TEXT,
            assigned_name TEXT,
            assigned_rank TEXT,
            posterior REAL,
            entropy REAL,
            status TEXT,
            reason TEXT,
            read_len INTEGER,
            read_sequence TEXT,
            payload_json TEXT NOT NULL,
            best_subject_id TEXT
        );
        CREATE INDEX idx_read_taxid ON read_assignment(assigned_taxid);
        CREATE INDEX idx_read_sample ON read_assignment(sample_id);
        CREATE INDEX idx_read_id ON read_assignment(read_id);
        CREATE INDEX idx_read_taxid_post ON read_assignment(assigned_taxid, posterior DESC);
        CREATE INDEX idx_read_best_subject ON read_assignment(best_subject_id);
        CREATE TABLE deconvolution(
            clade_taxid TEXT,
            sample_id TEXT,
            species_taxid TEXT,
            species_name TEXT,
            proportion_mean REAL,
            proportion_ci_low REAL,
            proportion_ci_high REAL,
            bayes_factor REAL,
            supporting_reads INTEGER,
            prior_evidence TEXT,
            ref_bases_in_db INTEGER DEFAULT 0,
            sensitivity TEXT DEFAULT 'unknown',
            length_normalized INTEGER DEFAULT 0,
            PRIMARY KEY(clade_taxid, sample_id, species_taxid)
        );
        CREATE INDEX idx_deconv_clade ON deconvolution(clade_taxid);
        CREATE TABLE IF NOT EXISTS deconvolution_meta(
            clade_taxid TEXT,
            sample_id TEXT,
            sensitivity TEXT,
            length_normalized INTEGER DEFAULT 0,
            n_reads_total INTEGER DEFAULT 0,
            n_species_tested INTEGER DEFAULT 0,
            converged INTEGER DEFAULT 0,
            run_timestamp TEXT,
            PRIMARY KEY(clade_taxid, sample_id)
        );
        CREATE TABLE IF NOT EXISTS dark_taxon(
            taxid TEXT PRIMARY KEY,
            reason TEXT NOT NULL,
            chunk_id TEXT
        );
        CREATE TABLE IF NOT EXISTS pipeline_params(
            stage TEXT NOT NULL,
            param_key TEXT NOT NULL,
            param_value TEXT,
            PRIMARY KEY(stage, param_key)
        );
        CREATE TABLE IF NOT EXISTS read_fate_summary(
            sample_id TEXT NOT NULL,
            stage TEXT NOT NULL,
            fate TEXT NOT NULL,
            count INTEGER NOT NULL DEFAULT 0,
            PRIMARY KEY(sample_id, stage, fate)
        );
        CREATE INDEX IF NOT EXISTS idx_fate_sample ON read_fate_summary(sample_id);
        CREATE TABLE IF NOT EXISTS sample_meta(
            sample_id TEXT PRIMARY KEY,
            age_BP REAL,
            depth_cm REAL,
            site_name TEXT,
            latitude REAL,
            longitude REAL,
            extra_json TEXT
        );
        CREATE TABLE IF NOT EXISTS simulation_truth(
            read_key TEXT PRIMARY KEY,
            read_id TEXT,
            sample_id TEXT,
            true_taxid TEXT,
            called_taxid TEXT,
            category TEXT,
            lineage_recall REAL,
            lineage_divergence REAL,
            tas REAL,
            fp_specificity TEXT
        );
        CREATE INDEX IF NOT EXISTS idx_simtruth_sample ON simulation_truth(sample_id);
        CREATE INDEX IF NOT EXISTS idx_simtruth_true_taxid ON simulation_truth(true_taxid);
        CREATE INDEX IF NOT EXISTS idx_simtruth_category ON simulation_truth(category);
        CREATE TABLE IF NOT EXISTS simulation_summary(
            taxid TEXT,
            sample_id TEXT,
            name TEXT,
            n_simulated INTEGER DEFAULT 0,
            n_TP_exact INTEGER DEFAULT 0,
            n_TP_conservative INTEGER DEFAULT 0,
            n_near_TP INTEGER DEFAULT 0,
            n_pTP INTEGER DEFAULT 0,
            n_FP_moderate INTEGER DEFAULT 0,
            n_FP_severe INTEGER DEFAULT 0,
            n_FP_moderate_species INTEGER DEFAULT 0,
            n_FP_moderate_ancestral INTEGER DEFAULT 0,
            n_FP_severe_species INTEGER DEFAULT 0,
            n_FP_severe_ancestral INTEGER DEFAULT 0,
            n_unclassified INTEGER DEFAULT 0,
            n_TN INTEGER DEFAULT 0,
            recall REAL DEFAULT 0,
            divergence REAL DEFAULT 0,
            mean_tas REAL DEFAULT 0,
            n_input_reads INTEGER DEFAULT 0,
            n_never_aligned INTEGER DEFAULT 0,
            recall_of_input REAL DEFAULT 0,
            mean_tas_of_input REAL DEFAULT 0,
            PRIMARY KEY(taxid, sample_id)
        );
        CREATE INDEX IF NOT EXISTS idx_simsummary_sample ON simulation_summary(sample_id);
        """ + _SIM_CALLED_DDL
    )
    samples = sorted({a.sample_id for a in assignments} | {s.sample_id for s in summaries})
    meta_rows = [
        ("schema_version", str(SCHEMA_VERSION)),
        ("created_at", time.strftime("%Y-%m-%d %H:%M:%S")),
        ("root_taxid", taxonomy.root_taxid),
        ("samples", _j(samples)),
        ("viewer_note", "SQLite-backed Fillet viewer: reads are fetched on demand."),
    ]
    nodes_date = _nodes_dmp_mtime_iso(nodes_dmp_path)
    if nodes_date:
        meta_rows.append(("nodes_dmp_date", nodes_date))
    if run_config:
        meta_rows.append(("run_config", _j(run_config)))
    if simulation_metadata:
        meta_rows.append(("simulation_metadata_json", _j(simulation_metadata)))
    # Manifest Phase 2 (build-provenance GUI tie-in): if the caller resolved a
    # fillet_manifest.json (Phase 1, manifest.py) alongside the NT BLAST DB
    # and/or KrakenUniq screening DB actually used for this run, persist it
    # here so the GUI can show which DB build(s) produced these results.
    # Absent (older DB predating Phase 1, or one built outside Fillet's own
    # tooling) is a normal, silent no-op -- never required.
    if nt_db_manifest:
        meta_rows.append(("nt_db_manifest_json", _j(nt_db_manifest)))
    if kraken_db_manifest:
        meta_rows.append(("kraken_db_manifest_json", _j(kraken_db_manifest)))
    try:
        from .versions import collect_versions
        _vers = collect_versions(nodes_dmp_path=nodes_dmp_path)
        meta_rows.append(("versions_json", _j(_vers)))
    except Exception:
        pass
    # W77: per-sample antiquity decision (which damage mode the classifier resolved, how, and the probe
    # numbers). Descriptive only: stored as a meta JSON + pipeline_params('classify', 'antiquity.<sample>.<field>')
    # rows; nothing in classification or the summaries reads it.  (sample_meta is deliberately not used: the
    # community panel treats every extra_json key there as a sample-metadata variable.)
    if antiquity_decisions:
        try:
            from . import antiquity_record as _aq
            meta_rows.append((_aq.META_KEY, _aq.dumps(antiquity_decisions)))
        except Exception:
            antiquity_decisions = None
    cur.executemany("INSERT INTO meta(key,value) VALUES(?,?)", meta_rows)
    if antiquity_decisions:
        try:
            cur.executemany(
                "INSERT OR REPLACE INTO pipeline_params(stage, param_key, param_value) VALUES('classify',?,?)",
                list(_aq.to_param_rows(antiquity_decisions).items()),
            )
        except Exception:
            pass

    supported: Set[str] = set()
    for s in summaries:
        if s.cumulative_hard_reads > 0 or s.cumulative_weighted_reads > 0:
            supported.update(taxonomy.ancestors(s.taxid, include_self=True))
    if taxonomy.root_taxid in taxonomy.taxa:
        supported.add(taxonomy.root_taxid)
    for a in assignments:
        if a.assigned_taxid != "0":
            supported.update(taxonomy.ancestors(a.assigned_taxid, include_self=True))
    # Simulation ground-truth taxa can be TRUE/simulated species that LCA never
    # actually calls reads to directly (e.g. genus soft-cap pulls every read up
    # to a genus node) -- their own lineage must still be in the taxon table so
    # ViewerDB.payload() can roll each true taxon's simulation category up onto
    # whichever CALLED ancestor node is actually displayed in the tree.
    for row in (simulation_taxon_rows or []):
        tid = str(row.get("taxid") or "")
        if tid and taxonomy.exists(tid):
            supported.update(taxonomy.ancestors(tid, include_self=True))

    tax_rows = []
    for t in supported:
        if not taxonomy.exists(t):
            continue
        tax_rows.append((t, taxonomy.parent(t), taxonomy.name(t), taxonomy.rank(t)))
    cur.executemany("INSERT OR REPLACE INTO taxon VALUES(?,?,?,?)", tax_rows)

    for s in summaries:
        metrics = {
            "hard_reads": s.cumulative_hard_reads,
            "direct_hard_reads": s.direct_hard_reads,
            "weighted_reads": s.cumulative_weighted_reads,
            "mean_posterior": s.mean_posterior,
            "conflicted_reads": s.conflicted_reads,
            "negative_weighted_reads": s.negative_weighted_reads,
            "blank_fraction": s.blank_fraction,
            "blank_rate_ratio": getattr(s, "blank_rate_ratio", 0.0),
            "is_negative_control": bool(getattr(s, "is_negative_control", False)),
            "evidence_reads": s.evidence_reads,
            "unique_references": s.unique_references,
            "best_reference_breadth": s.best_reference_breadth,
            "mean_reference_breadth": s.mean_reference_breadth,
            "best_reference_span": s.best_reference_span,
            "max_stack_depth": s.max_stack_depth,
            "top_locus_fraction": s.top_locus_fraction,
            "stack_concentration": s.stack_concentration,
            "coverage_gini": getattr(s, "coverage_gini", 0.0),
            "stack_excess_score": getattr(s, "stack_excess_score", 0.0),
            "max_per_ref_ses": getattr(s, "max_per_ref_ses", 0.0),
            # Scale-free counterparts (Cluster 2c) -- reporting-only, see
            # composite_authenticity_v2 below.
            "windows_ratio": getattr(s, "windows_ratio", 0.0),
            "depth_ratio": getattr(s, "depth_ratio", 0.0),
            "gini_occupied": getattr(s, "gini_occupied", 0.0),
            "coverage_terms_available": bool(getattr(s, "coverage_terms_available", False)),
            "coarse_terms_available": bool(getattr(s, "coarse_terms_available", False)),
            "coarse_breadth_200": getattr(s, "coarse_breadth_200", 0.0),
            "coarse_expected_200": getattr(s, "coarse_expected_200", 0.0),
            "coarse_max_gap_200": getattr(s, "coarse_max_gap_200", 0.0),
            "coarse_n_reads": getattr(s, "coarse_n_reads", 0),
            # Exact primary-reference coverage fractions for the coverage class (display only;
            # -1 = not computed, i.e. older run or relic_lca without W12_relic_lca_patch)
            "coarse_cov_ge1": getattr(s, "coarse_cov_ge1", -1.0),
            "coarse_cov_ge3": getattr(s, "coarse_cov_ge3", -1.0),
            "coarse_ref_len": getattr(s, "coarse_ref_len", 0),
            "effective_ref_length": getattr(s, "effective_ref_length", 0),
            "non_stack_reads": getattr(s, "non_stack_reads", 0),
            "stack_excluded_breadth": getattr(s, "stack_excluded_breadth", 0.0),
            "best_ref_length": getattr(s, "best_ref_length", 0),
            "stacking_status": getattr(s, "stacking_status", "") or "",
            "confidence_tier": getattr(s, "confidence_tier", "") or "",
            "barcode_fraction": getattr(s, "barcode_fraction", 0.0),
            "mean_damage_score": s.mean_damage_score,
            "max_damage_score": s.max_damage_score,
            "terminus_ct_5p": getattr(s, "terminus_ct_5p", 0.0),
            "terminus_ga_3p": getattr(s, "terminus_ga_3p", 0.0),
            # Display-only fields for the RELIC spider (authenticity_spokes): terminal
            # observation counts, interior (background) rates, mean aligned length.
            "terminus_ct_n": getattr(s, "terminus_ct_n", 0),
            "terminus_ga_n": getattr(s, "terminus_ga_n", 0),
            "interior_ct_rate": getattr(s, "interior_ct_rate", 0.0),
            "interior_ga_rate": getattr(s, "interior_ga_rate", 0.0),
            "mean_aligned_len": getattr(s, "mean_aligned_len", 0.0),
            "mean_pident": getattr(s, "mean_pident", 0.0),
            "mean_qcov": getattr(s, "mean_qcov", 0.0),
            "mean_entropy": getattr(s, "mean_entropy", 0.0),
            # "no data" for this field means "no reason to distrust the hit",
            # not "worst case" -- 1.0 (fully unique), matching
            # TaxonSummary.mean_hit_uniqueness's own dataclass default, not the
            # generic 0.0 used for fields where higher=more-concerning.
            "mean_hit_uniqueness": getattr(s, "mean_hit_uniqueness", 1.0),
            "max_terminus_ct_5p": getattr(s, "max_terminus_ct_5p", 0.0),
            "max_terminus_ga_3p": getattr(s, "max_terminus_ga_3p", 0.0),
            "damage_breadth_d2": getattr(s, "damage_breadth_d2", 1.0),
            "damage_peak_source_taxid": getattr(s, "damage_peak_source_taxid", "") or "",
            "damage_peak_source_name": getattr(s, "damage_peak_source_name", "") or "",
            "direct_weighted_reads": s.direct_weighted_reads,
            "mean_windows_per_ref": getattr(s, "mean_windows_per_ref", 0.0),
            "n_covered_windows": getattr(s, "n_covered_windows", 0),
            "composite_authenticity": getattr(s, "composite_authenticity", 0.0),
            # v2 (Cluster 2c) -- reporting-only; see pipeline_params["composite_version"]
            # for which field is the official/gating one. Never infer "v2 is live" from
            # this key's mere presence.
            "composite_authenticity_v2": getattr(s, "composite_authenticity_v2", 0.0),
            "composite_partial": bool(getattr(s, "composite_partial", False)),
            "authenticity_tier": getattr(s, "authenticity_tier", None),
            "authenticity_badge": getattr(s, "authenticity_badge", None),
            "authenticity_tier_pch": getattr(s, "authenticity_tier_pch", 0),
            "reads_per_million": getattr(s, "reads_per_million", None),
            "weighted_per_million": getattr(s, "weighted_per_million", None),
            "relative_abundance": getattr(s, "relative_abundance", None),
            # Multi-proxy support flags (force bool — fields can be set/dict when
            # the upstream and-expression short-circuits on an empty collection)
            "direct_conflicted_fraction": float(getattr(s, "direct_conflicted_fraction", 0.0)),
            "eco_support": bool(getattr(s, "eco_support", False)),
            # Graduated plausibility-gate fields -- computed on every TaxonSummary row;
            # persisted here so the GUI's eco badge can show the graduated weight/flag
            # from either gate, not just binary eco_support.
            "eco_implausibility_weight": getattr(s, "eco_implausibility_weight", 1.0),
            "eco_implausibility_flag": bool(getattr(s, "eco_implausibility_flag", False)),
            "organelle_gap_weight": getattr(s, "organelle_gap_weight", 1.0),
            "organelle_gap_flag": bool(getattr(s, "organelle_gap_flag", False)),
            # Annotation only: raw regional-table category and researcher-review flag.
            "plausibility_category": str(getattr(s, "plausibility_category", "") or ""),
            "plausibility_review": str(getattr(s, "plausibility_review", "") or ""),
            "pal_support": bool(getattr(s, "pal_support", False)),
            "fos_support": bool(getattr(s, "fos_support", False)),
            "fos_evidence_text": str(getattr(s, "fos_evidence_text", "") or ""),
            "n_support_lines": int(getattr(s, "n_support_lines", 0) or 0),
            # Experimental Bayesian fields
            "proportion_posterior_mean": getattr(s, "proportion_posterior_mean", 0.0),
            "proportion_ci_low": getattr(s, "proportion_ci_low", 0.0),
            "proportion_ci_high": getattr(s, "proportion_ci_high", 0.0),
            "estimated_damage_rate": getattr(s, "estimated_damage_rate", 0.0),
            "windows_capped": bool(getattr(s, "windows_capped", False)),
            "median_frag_len": getattr(s, "median_frag_len", 0.0),
            "min_frag_len": getattr(s, "min_frag_len", 0),
            "max_frag_len": getattr(s, "max_frag_len", 0),
            "frac_reads_24_30bp": getattr(s, "frac_reads_24_30bp", 0.0),
            "short_fragment_only": bool(getattr(s, "short_fragment_only", False)),
            "length_cutoff_survival": getattr(s, "length_cutoff_survival", "{}"),
            "top_child_name": getattr(s, "top_child_name", "") or "",
            "top_child_fraction": getattr(s, "top_child_fraction", 0.0),
            # RELIC-LCA holistic-fix Cluster 4, GUI parity -- see
            # TaxonSummary.unranked_effective_rank's own docstring.
            "unranked_effective_rank": getattr(s, "unranked_effective_rank", "") or "",
            # RELIC C/A redesign (v4) display-only fields, LAST. NaN is stored as null
            # (= "not computed / N/A"); payload() never pools the display_* keys (the GUI
            # recomputes C/A from the pooled inputs).
            "eco_checked": bool(getattr(s, "eco_checked", False)),
            "display_relic_C": _nan_to_none(getattr(s, "display_relic_C", None)),
            "display_relic_A": _nan_to_none(getattr(s, "display_relic_A", None)),
            "display_relic_A_basis": str(getattr(s, "display_relic_A_basis", "") or ""),
            "display_relic_A_damage_state": str(getattr(s, "display_relic_A_damage_state", "") or ""),
            "display_relic_CA": _nan_to_none(getattr(s, "display_relic_CA", None)),
            "display_eco_context": str(getattr(s, "display_eco_context", "") or ""),
            # Evidence-tier scheme fields (W11, appended LAST; display only). Legacy files lack
            # them: payload() then falls back to the stored n_support_lines (see there).
            "tier_scheme": str(getattr(s, "tier_scheme", "") or ""),
            "tier_lines_met": int(getattr(s, "tier_lines_met", -1)),
            "tier_lines_assessable": int(getattr(s, "tier_lines_assessable", -1)),
            "tier_lines_detail": str(getattr(s, "tier_lines_detail", "") or ""),
            "authenticity_tier_legacy": int(getattr(s, "authenticity_tier_legacy", -1)),
            # W210: the T1-guard reason ('' when the guard did not fire); legacy files lack the key
            "tier_guard_reason": str(getattr(s, "tier_guard_reason", "") or ""),
        }
        cur.execute(
            "INSERT OR REPLACE INTO summary(taxid,sample_id,metrics_json,flags) VALUES(?,?,?,?)",
            (s.taxid, s.sample_id, _j(metrics), s.flags),
        )

    # W63: accumulators for the damage / coverage caches, fed from the hits this loop decodes anyway.  A failure only
    # drops that accumulator (reported below); it can never affect the rows written here.
    _gc_acc: Dict[str, object] = {}
    try:
        from .gui_cache import CoverageAccumulator, DamageAccumulator
        if gui_cache_damage:
            _gc_acc["damage"] = DamageAccumulator()
        if gui_cache_coverage:
            _gc_acc["coverage"] = CoverageAccumulator()
    except Exception:
        _gc_acc = {}

    for i, a in enumerate(assignments, start=1):
        try:
            hits = json.loads(a.alignment_evidence_json or "[]")
        except Exception:
            hits = []
        if _gc_acc and a.assigned_taxid and a.assigned_taxid != "0":
            try:
                if "damage" in _gc_acc:
                    _gc_acc["damage"].add(str(a.sample_id), str(a.assigned_taxid), hits, a.read_len, a.read_sequence)
                if "coverage" in _gc_acc:
                    _gc_acc["coverage"].add(str(a.sample_id), str(a.assigned_taxid), a.best_subject_id,
                                            a.best_hit_name, a.best_sstart, a.best_send, a.best_slen, a.posterior)
            except Exception as _exc:
                import sys as _sys
                print(f"[Fillet] WARNING: GUI cache accumulation failed ({type(_exc).__name__}: {_exc}); "
                      f"damage/coverage caches skipped.", file=_sys.stderr)
                _gc_acc = {}
        payload = {
            "read_id": a.read_id,
            "sample_id": a.sample_id,
            "assigned_taxid": a.assigned_taxid,
            "assigned_name": a.assigned_name,
            "assigned_rank": a.assigned_rank,
            "posterior": a.posterior,
            "entropy": a.entropy,
            "status": a.status,
            "reason": a.reason,
            "read_len": a.read_len,
            "read_sequence": a.read_sequence,
            "best_subject_id": a.best_subject_id,
            "best_hit_taxid": a.best_hit_taxid,
            "best_hit_name": a.best_hit_name,
            "best_bitscore": a.best_bitscore,
            "best_pident": a.best_pident,
            "best_evalue": a.best_evalue,
            "best_qcov": a.best_qcov,
            "best_sstart": a.best_sstart,
            "best_send": a.best_send,
            "best_slen": a.best_slen,
            "lca_name": a.lca_name,
            "lca_taxid": a.lca_taxid,
            "damage_ct_5p": a.damage_ct_5p,
            "damage_ga_3p": a.damage_ga_3p,
            "damage_score": a.damage_score,
            "em_refined": a.em_refined,
            "hits": hits,
        }
        key = f"{a.sample_id}::{a.read_id}::{i}"
        cur.execute(
            """INSERT INTO read_assignment
            (read_key,read_id,sample_id,assigned_taxid,assigned_name,assigned_rank,posterior,entropy,status,reason,read_len,read_sequence,payload_json,best_subject_id)
            VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
            (key, a.read_id, a.sample_id, a.assigned_taxid, a.assigned_name, a.assigned_rank,
             a.posterior, a.entropy, a.status, a.reason, a.read_len, a.read_sequence, _j(payload),
             a.best_subject_id),
        )
    if deconvolution_rows:
        import time as _time
        _ts = _time.strftime("%Y-%m-%d %H:%M:%S")
        cur.executemany(
            """INSERT OR REPLACE INTO deconvolution
            (clade_taxid, sample_id, species_taxid, species_name,
             proportion_mean, proportion_ci_low, proportion_ci_high,
             bayes_factor, supporting_reads, prior_evidence,
             ref_bases_in_db, sensitivity, length_normalized)
            VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)""",
            [
                (
                    r.get("clade_taxid", ""),
                    r.get("sample_id", ""),
                    r.get("species_taxid", ""),
                    r.get("species_name", ""),
                    float(r.get("proportion_mean", 0.0)),
                    float(r.get("proportion_ci_low", 0.0)),
                    float(r.get("proportion_ci_high", 0.0)),
                    float(r.get("bayes_factor", 1.0)),
                    int(r.get("supporting_reads", 0)),
                    str(r.get("prior_evidence", "")),
                    int(r.get("ref_bases_in_db", 0)),
                    str(r.get("sensitivity", "unknown")),
                    int(bool(r.get("length_normalized", False))),
                )
                for r in deconvolution_rows
            ],
        )
        # Write deconvolution_meta (one row per clade×sample)
        _meta_by_clade: Dict[Tuple[str, str], Dict] = {}
        for r in deconvolution_rows:
            key = (r.get("clade_taxid", ""), r.get("sample_id", ""))
            if key not in _meta_by_clade:
                _meta_by_clade[key] = {
                    "n_species_tested": 0,
                    "sensitivity": r.get("sensitivity", "unknown"),
                    "length_normalized": int(bool(r.get("length_normalized", False))),
                }
            _meta_by_clade[key]["n_species_tested"] += 1
        cur.executemany(
            """INSERT OR REPLACE INTO deconvolution_meta
            (clade_taxid, sample_id, sensitivity, length_normalized,
             n_reads_total, n_species_tested, converged, run_timestamp)
            VALUES(?,?,?,?,?,?,?,?)""",
            [
                (ct, sid, v["sensitivity"], v["length_normalized"], 0, v["n_species_tested"], 1, _ts)
                for (ct, sid), v in _meta_by_clade.items()
            ],
        )

    if dark_taxids_tsv is not None:
        _dark_path = Path(dark_taxids_tsv)
        if _dark_path.exists():
            import csv
            with open(_dark_path, encoding="utf-8", newline="") as _fh:
                _reader = csv.DictReader(_fh, delimiter="\t")
                _dark_rows = [
                    (row["taxid"], row["reason"], row.get("chunk_id", ""))
                    for row in _reader
                ]
            if _dark_rows:
                cur.executemany(
                    "INSERT OR REPLACE INTO dark_taxon(taxid, reason, chunk_id) VALUES(?,?,?)",
                    _dark_rows,
                )

    if simulation_sample_id and (simulation_read_rows or simulation_taxon_rows):
        _write_simulation_tables(cur, simulation_sample_id, simulation_read_rows, simulation_taxon_rows)

    if sample_metadata:
        _meta_rows = []
        for sid, meta in sample_metadata.items():
            _extra = {k: v for k, v in meta.items()
                      if k not in ("age_BP", "depth_cm", "site_name", "latitude", "longitude")}
            _meta_rows.append((
                sid,
                _float_or_none(meta.get("age_BP")),
                _float_or_none(meta.get("depth_cm")),
                meta.get("site_name"),
                _float_or_none(meta.get("latitude")),
                _float_or_none(meta.get("longitude")),
                _j(_extra) if _extra else None,
            ))
        cur.executemany(
            """INSERT OR REPLACE INTO sample_meta
            (sample_id, age_BP, depth_cm, site_name, latitude, longitude, extra_json)
            VALUES(?,?,?,?,?,?,?)""",
            _meta_rows,
        )

    # Cache virtual branch counts from Python (no SQL scan needed at load time).
    # Count from the assignments list we already have in memory.
    # Per-sample counts too, so the branch can be scoped to a sample subset
    # like any real taxon instead of always showing every sample's total.
    _vbc: Dict[str, object] = {k: 0 for k in _VBC_CATEGORIES}
    _vbc_by_sample: Dict[str, Dict[str, int]] = {}
    for _a in assignments:
        if _a.assigned_taxid != "0":
            continue
        _cat = _virtual_category_for_status(_a.status or "")
        if _cat is None:
            continue
        _vbc[_cat] += 1
        _per = _vbc_by_sample.setdefault(str(_a.sample_id), {k: 0 for k in _VBC_CATEGORIES})
        _per[_cat] += 1
    _vbc["by_sample"] = _vbc_by_sample
    cur.execute("INSERT OR REPLACE INTO meta(key,value) VALUES(?,?)",
                ("virtual_branch_counts", _j(_vbc)))

    _gc_which = [n for n, on in (("assembly", gui_cache_assembly), ("topn", gui_cache_topn),
                                 ("damage", gui_cache_damage), ("coverage", gui_cache_coverage)) if on]
    if _gc_which:
        # W59/W63: precomputed GUI caches (same transaction, one SAVEPOINT each; display only).
        try:
            from .gui_cache import build_gui_caches_from_assignments
            _gc_res = build_gui_caches_from_assignments(con, assignments, _gc_which, _gc_acc)
        except Exception as _exc:
            _gc_res = {n: f"{type(_exc).__name__}: {_exc}" for n in _gc_which}
        for _n, _r in _gc_res.items():
            if isinstance(_r, str):
                import sys as _sys
                print(f"[Fillet] WARNING: GUI cache '{_n}' not written ({_r}); the panel will compute lazily "
                      f"(or run `fillet add-gui-cache`).", file=_sys.stderr)

    con.commit()
    con.close()

    if zip_container:
        # Post-write: rename SQLite to temp, wrap in zip at the original path.
        tmp_sqlite = str(db_path) + ".pre_zip"
        os.rename(str(db_path), tmp_sqlite)
        try:
            _wrap_sqlite_in_zip(tmp_sqlite, db_path)
        finally:
            try:
                os.unlink(tmp_sqlite)
            except OSError:
                pass


def _dict_rows(cur: sqlite3.Cursor) -> List[Dict[str, object]]:
    cols = [d[0] for d in cur.description]
    return [dict(zip(cols, row)) for row in cur.fetchall()]


# ── Virtual branch (unclassified / excluded reads) ────────────────────────────

_VIRTUAL_TOOLTIPS: Dict[str, str] = {
    "no_hits": (
        "Reads that produced no database alignments. These reads were presented to the "
        "classifier but no BLAST/LAST hit was found against the reference database. "
        "Possible causes: (1) organism absent from the reference DB, (2) excessive "
        "sequence degradation beyond recognisable similarity, (3) non-biological sequence "
        "(adapters, PhiX spike-in), (4) novel or highly divergent organism. High counts "
        "here may indicate reference database gaps or library preparation issues."
    ),
    "em_demoted": (
        "Reads that initially had database hits but were removed by the EM coherence "
        "filter. The EM algorithm determined these reads were statistically inconsistent "
        "with the main assignment signal for their candidate taxon — likely stochastic "
        "cross-hits rather than genuine sequence similarity. This is the primary "
        "anti-contamination mechanism in RELIC-LCA. A high fraction of EM-demoted reads "
        "for a taxon suggests that taxon's signal is noise rather than genuine presence."
    ),
    "lca_broad": (
        "Reads whose EM-refined LCA (Lowest Common Ancestor) resolved to a taxonomic "
        "level too broad to be informative — for example 'root', 'cellular organisms', "
        "or a superkingdom. The assignment was suppressed to avoid artifactual inflation "
        "of high-level clades. Common causes: reads mapping to highly conserved genes "
        "shared across distant lineages (e.g. ribosomal RNA, core metabolic enzymes), "
        "or multi-kingdom cross-mapping from a mixed sample."
    ),
    "rank_capped": (
        "Reads whose best LCA was above the minimum reportable taxonomic rank. The "
        "classifier requires a minimum taxonomic resolution for an assignment to be "
        "reported. These reads had valid alignments, but the LCA resolved at a rank "
        "above the configured minimum (e.g., class or phylum level). Adjusting "
        "--lca-rank-cap or using a more targeted reference DB may recover these "
        "assignments at finer resolution."
    ),
    "contaminants": (
        "Taxa flagged as laboratory or environmental contaminants. These may have been "
        "identified by the classifier's internal contamination flags (user_contaminant), "
        "or manually marked via right-click in this viewer. Contaminant taxa remain "
        "visible in the main tree for traceability and are aggregated here for review.\n\n"
        "To mark a taxon as a contaminant: right-click it in the tree and choose "
        "Mark as → Contaminant."
    ),
    "root": (
        "A summary branch for reads that were not assigned to any specific taxon. "
        "Click each sub-category to browse the individual reads and their alignment "
        "details in the Inspector panel.\n\n"
        "• No alignments — no database hit found\n"
        "• EM demoted — coherence-filtered post-EM\n"
        "• LCA too broad — mapped to a non-informative clade\n"
        "• Rank-capped — LCA above minimum rank threshold\n"
        "• Contaminants — user-flagged or auto-detected contaminants"
    ),
}


_VBC_CATEGORIES = ("no_hits", "em_demoted", "lca_broad", "rank_capped")


def _virtual_category_for_status(status: str) -> Optional[str]:
    """Which unclassified sub-branch an assigned_taxid='0' read belongs to."""
    if status.startswith("unclassified:no_candidate_hits"):
        return "no_hits"
    if "em_coherence_lift:unclassified" in status and "lca_too_broad" not in status:
        return "em_demoted"
    if "lca_too_broad" in status:
        return "lca_broad"
    if "rank_cap:unclassified" in status:
        return "rank_capped"
    return None


def _build_virtual_branch(
    con: sqlite3.Connection,
    meta: Optional[Dict[str, str]] = None,
) -> Optional[Dict[str, object]]:
    """Build the synthetic __unclassified__ branch from the read_assignment table.

    Uses counts cached in ``meta`` when available (written at classification time).
    Falls back to SQL COUNT queries for old files, but skips entirely on large
    databases (>500 MB) where unindexed LIKE scans would hang over NFS.

    Returns None if the table is absent, the status column is missing (old schema),
    or there are no unclassified/contaminant reads at all.
    """
    # ── Fast path: use counts cached in meta at write time ────────────────────
    if meta:
        _cached_json = meta.get("virtual_branch_counts")
        if _cached_json:
            try:
                _c = json.loads(_cached_json)
                n_no_hits     = int(_c.get("no_hits",     0))
                n_em_demoted  = int(_c.get("em_demoted",  0))
                n_lca_broad   = int(_c.get("lca_broad",   0))
                n_rank_capped = int(_c.get("rank_capped", 0))
                # Contaminants are user-flagged at runtime; query is cheap (summary only)
                n_contaminants = 0
                contam_by_sample: Dict[str, int] = {}
                try:
                    for _sid, _n in con.execute(
                        "SELECT sample_id, COUNT(*) FROM summary "
                        "WHERE flags LIKE '%user_contaminant%' GROUP BY sample_id"
                    ).fetchall():
                        contam_by_sample[str(_sid)] = int(_n)
                    n_contaminants = sum(contam_by_sample.values())
                except Exception:
                    pass
                total_unclassified = n_no_hits + n_em_demoted + n_lca_broad + n_rank_capped
                if total_unclassified == 0 and n_contaminants == 0:
                    return None
                by_sample = None
                if isinstance(_c.get("by_sample"), dict):
                    by_sample = {
                        str(sid): {k: int((per or {}).get(k, 0)) for k in _VBC_CATEGORIES}
                        for sid, per in _c["by_sample"].items()
                    }
                    for sid, n in contam_by_sample.items():
                        by_sample.setdefault(sid, {k: 0 for k in _VBC_CATEGORIES})["contaminants"] = n
                # Skip building contaminant detail nodes — just use the total
                return _build_virtual_nodes(
                    n_no_hits, n_em_demoted, n_lca_broad, n_rank_capped, n_contaminants,
                    by_sample=by_sample,
                )
            except Exception:
                pass  # fall through to SQL path

    # ── Slow path: SQL COUNT queries (old files without cached counts) ─────────
    # Skip if the database is too large to scan quickly over NFS.
    try:
        _page_count = con.execute("PRAGMA page_count").fetchone()[0]
        _page_size  = con.execute("PRAGMA page_size").fetchone()[0]
        if _page_count * _page_size > 500 * 1024 * 1024:
            return None  # >500 MB — skip to avoid hanging on NFS
    except Exception:
        pass

    try:
        cols = {r[1] for r in con.execute("PRAGMA table_info(read_assignment)").fetchall()}
        if "status" not in cols:
            return None
    except Exception:
        return None

    by_sample: Dict[str, Dict[str, int]] = {}

    def _count(category: str, where: str) -> int:
        try:
            rows = con.execute(
                f"SELECT sample_id, COUNT(*) FROM read_assignment WHERE {where} GROUP BY sample_id"
            ).fetchall()
        except Exception:
            return 0
        total = 0
        for sid, n in rows:
            by_sample.setdefault(str(sid), {})[category] = int(n)
            total += int(n)
        return total

    n_no_hits     = _count("no_hits", "assigned_taxid='0' AND status LIKE 'unclassified:no_candidate_hits%'")
    n_em_demoted  = _count(
        "em_demoted",
        "assigned_taxid='0' AND status LIKE '%em_coherence_lift:unclassified'"
        " AND status NOT LIKE '%lca_too_broad%'",
    )
    n_lca_broad   = _count("lca_broad", "assigned_taxid='0' AND status LIKE '%lca_too_broad%'")
    n_rank_capped = _count("rank_capped", "assigned_taxid='0' AND status LIKE '%rank_cap:unclassified%'")

    # Contaminant taxa: user_contaminant flag in the summary flags column
    try:
        contam_rows = con.execute(
            "SELECT s.sample_id, COUNT(ra.read_key) as n "
            "FROM summary s "
            "LEFT JOIN read_assignment ra ON ra.assigned_taxid = s.taxid "
            "AND ra.sample_id = s.sample_id "
            "WHERE s.flags LIKE '%user_contaminant%' "
            "GROUP BY s.sample_id"
        ).fetchall()
        n_contaminants = 0
        for r in contam_rows:
            n = int(r[1] or 0)
            n_contaminants += n
            by_sample.setdefault(str(r[0]), {})["contaminants"] = n
    except Exception:
        n_contaminants = 0

    total_unclassified = n_no_hits + n_em_demoted + n_lca_broad + n_rank_capped
    if total_unclassified == 0 and n_contaminants == 0:
        return None

    return _build_virtual_nodes(
        n_no_hits, n_em_demoted, n_lca_broad, n_rank_capped, n_contaminants, by_sample=by_sample,
    )


def _build_virtual_nodes(
    n_no_hits: int,
    n_em_demoted: int,
    n_lca_broad: int,
    n_rank_capped: int,
    n_contaminants: int,
    by_sample: Optional[Dict[str, Dict[str, int]]] = None,
) -> Optional[Dict[str, object]]:
    """Assemble the virtual __unclassified__ tree node from pre-computed counts.

    *by_sample* ({sample_id: {category: count}}) adds a per-sample breakdown
    to every node's metrics, as real taxa have, so views scoped to a sample
    subset count only those samples. Older files without it get no
    breakdown and the views fall back to the totals.
    """
    total_unclassified = n_no_hits + n_em_demoted + n_lca_broad + n_rank_capped
    if total_unclassified == 0 and n_contaminants == 0:
        return None

    def _per_sample(categories) -> Optional[Dict[str, Dict[str, int]]]:
        if by_sample is None:
            return None
        out = {}
        for sid, per in by_sample.items():
            n = sum(int((per or {}).get(c, 0)) for c in categories)
            if n:
                out[sid] = {"hard_reads": n, "direct_hard_reads": n}
        return out

    def _vnode(taxid: str, name: str, category: str, hard_reads: int,
               children: Optional[List] = None, categories=None) -> Dict[str, object]:
        metrics: Dict[str, object] = {"hard_reads": hard_reads, "weighted_reads": 0.0,
                                      "direct_hard_reads": hard_reads}
        per = _per_sample(categories or (category,))
        if per is not None:
            metrics["by_sample"] = per
        return {
            "taxid": taxid,
            "name": name,
            "rank": "virtual",
            "is_virtual_node": True,
            "virtual_category": category,
            "virtual_tooltip": _VIRTUAL_TOOLTIPS.get(category, ""),
            "metrics": metrics,
            "flags": [],
            "children": children or [],
        }

    children: List[Dict[str, object]] = [
        _vnode("__no_hits__",      "No alignments", "no_hits",     n_no_hits),
        _vnode("__em_demoted__",   "EM demoted",    "em_demoted",  n_em_demoted),
        _vnode("__lca_broad__",    "LCA too broad", "lca_broad",   n_lca_broad),
        _vnode("__rank_capped__",  "Rank-capped",   "rank_capped", n_rank_capped),
        _vnode("__contaminants__", "Contaminants",  "contaminants", n_contaminants),
    ]
    return _vnode(
        "__unclassified__",
        "Unclassified & Excluded",
        "root",
        total_unclassified,
        children=children,
        categories=_VBC_CATEGORIES,
    )


class ViewerDB:
    def __init__(self, path: str | Path):
        self._zip_cleanup: Optional[Callable[[], None]] = None

        fmt = _detect_fillet_fmt(path)
        if fmt == "zip":
            # Extract the SQLite database to a temp file; clean up on close().
            tmp_path, self._zip_cleanup = _extract_db_from_zip(path)
            sqlite_path = tmp_path
        else:
            sqlite_path = str(path)

        self.path = str(path)  # always the original path the caller provided

        # Percent-encode before embedding in a sqlite3 URI: an unescaped "#" or "?"
        # is a URI fragment/query delimiter and gets silently truncated/misparsed by
        # SQLite's filename parser, opening the wrong file instead of raising -- see
        # read_plausibility_audit()'s fuller explanation of this same pattern.
        import urllib.parse as _up
        _uri = "file:" + _up.quote(sqlite_path, safe="/:@") + "?mode=ro"
        try:
            self.con = sqlite3.connect(_uri, uri=True, check_same_thread=False)
        except Exception:
            # Fallback: some SQLite builds / NFS mounts reject URI mode
            self.con = sqlite3.connect(sqlite_path, check_same_thread=False)
        self.con.row_factory = sqlite3.Row
        # Read-path tuning: large page cache + temp tables in memory
        try:
            self.con.execute("PRAGMA cache_size=-131072")   # 128 MB
            self.con.execute("PRAGMA temp_store=2")          # MEMORY
            self.con.execute("PRAGMA query_only=1")
        except Exception:
            pass
        self._children_cache: Dict[str, List[str]] | None = None
        self._lock = threading.Lock()  # serialise con.execute() across threads

    def close(self) -> None:
        """Close the database connection and remove any zip-extracted temp files."""
        try:
            self.con.close()
        except Exception:
            pass
        if self._zip_cleanup is not None:
            self._zip_cleanup()
            self._zip_cleanup = None

    def __del__(self) -> None:
        self.close()

    def meta(self) -> Dict[str, str]:
        rows = self.con.execute("SELECT key,value FROM meta").fetchall()
        return {r["key"]: r["value"] for r in rows}

    def schema_version(self) -> Optional[int]:
        """The SCHEMA_VERSION this .fillet file was written with, or None if
        unparseable/missing (a pre-versioning file, or a corrupt/foreign one --
        including one with no `meta` table at all, e.g. a non-Fillet SQLite
        file passed by mistake). Not enforced as a hard open-time gate --
        callers that care about a stale schema (e.g. a column added after this
        file was written) should use per-column defensive reads instead,
        matching this project's established "absence means degrade gracefully,
        don't crash" convention (see simulation_summary()'s own use of
        _table_columns() below)."""
        if not self._has_table("meta"):
            return None
        raw = self.meta().get("schema_version")
        try:
            return int(raw) if raw is not None else None
        except (TypeError, ValueError):
            return None

    def _has_table(self, name: str) -> bool:
        row = self.con.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (name,)
        ).fetchone()
        return row is not None

    def _table_columns(self, name: str) -> Set[str]:
        """Real column names a table has in THIS file -- lets a reader stay
        forward-compatible with an older .fillet file missing a column a newer
        Fillet version added (e.g. simulation_summary's n_TP_conservative,
        added in SCHEMA_VERSION 5) instead of raising a raw sqlite3
        IndexError/KeyError the moment that column is indexed."""
        return {r[1] for r in self.con.execute(f"PRAGMA table_info({name})")}

    def has_simulation_data(self) -> bool:
        """True if this .fillet was written by a --simulation run (or scored
        after the fact via `fillet score-simulation` against this file) --
        older .fillet files predating this feature have no such data.
        GUI code should gate the "Simulation" colour-by mode and any
        simulation-specific panels on this, not just table presence, since an
        empty simulation_summary table (tables exist, e.g. from a fresh
        write_viewer_sqlite() call on a non-simulation run) means "not run",
        not "no data.\""""
        if not self._has_table("simulation_summary"):
            return False
        row = self.con.execute("SELECT 1 FROM simulation_summary LIMIT 1").fetchone()
        return row is not None

    def simulation_sample_ids(self) -> List[str]:
        """Distinct sample_ids present in simulation_summary -- [] if this
        .fillet has no simulation data. Used to detect when an unscoped
        simulation_summary()/score aggregates across more than one sample."""
        if not self._has_table("simulation_summary"):
            return []
        return [r[0] for r in self.con.execute("SELECT DISTINCT sample_id FROM simulation_summary")]

    def simulation_metadata(self) -> Dict[str, str]:
        """Optional descriptive context for a simulated run (damage/
        fragment-length params, age, free-form notes -- see simulation.py's
        SIMULATION_METADATA_FIELDS/parse_simulation_metadata_file()). {} if
        no --simulation-metadata was ever supplied for this .fillet file.
        Never affects scoring -- purely descriptive.
        """
        raw = self.meta().get("simulation_metadata_json")
        if not raw:
            return {}
        try:
            parsed = json.loads(raw)
        except (ValueError, TypeError):
            return {}
        return parsed if isinstance(parsed, dict) else {}

    def antiquity_decisions(self) -> Dict[str, Dict]:
        """Per-sample antiquity decision recorded by the classifier (W77): ``{sample_id: {"mode": "ancient"|
        "modern", "method": ..., "probe_mean": ..., ...}}``; {} for a .fillet written before W77. Purely
        descriptive -- never affects classification."""
        from .antiquity_record import META_KEY, loads
        try:
            return loads(self.meta().get(META_KEY))
        except Exception:
            return {}

    def reference_db_manifests(self) -> Dict[str, Dict]:
        """Build-provenance manifests for the reference DB(s) used to produce
        this .fillet file's classifications (Manifest Phase 2), keyed
        ``"nt_db"``/``"kraken_db"`` -- either or both absent (an older DB
        predating Phase 1, or one built outside Fillet's own tooling) is
        normal, not an error; returns {} in that case. Purely descriptive,
        like :meth:`simulation_metadata` -- never affects classification.
        """
        out: Dict[str, Dict] = {}
        raw = self.meta()
        for key, out_key in (("nt_db_manifest_json", "nt_db"), ("kraken_db_manifest_json", "kraken_db")):
            val = raw.get(key)
            if not val:
                continue
            try:
                parsed = json.loads(val)
            except (ValueError, TypeError):
                continue
            if isinstance(parsed, dict):
                out[out_key] = parsed
        return out

    def simulation_summary(self, sample_id: Optional[str] = None) -> Dict[str, Dict[str, object]]:
        """Per-true-taxon simulation grading, aggregated across samples unless
        *sample_id* restricts to one. Returns {taxid: {name, n_simulated,
        n_TP_exact, ..., n_TN, recall, divergence, mean_tas}} -- {} if this
        .fillet has no simulation data (has_simulation_data() is False) or the
        table predates this feature (older .fillet files).
        """
        if not self._has_table("simulation_summary"):
            return {}
        count_cols = [
            "n_simulated", "n_TP_exact", "n_TP_conservative", "n_near_TP", "n_pTP",
            "n_FP_moderate", "n_FP_severe", "n_FP_moderate_species", "n_FP_moderate_ancestral",
            "n_FP_severe_species", "n_FP_severe_ancestral", "n_unclassified", "n_TN",
            "n_input_reads", "n_never_aligned",
        ]
        # Defensive against an older .fillet file whose simulation_summary
        # table predates a column this code now expects (e.g. n_TP_conservative,
        # added in SCHEMA_VERSION 5) -- read 0 for a genuinely-missing column
        # instead of letting sqlite3.Row raise IndexError on it.
        present = self._table_columns("simulation_summary")

        def _get(r: sqlite3.Row, c: str) -> int:
            return r[c] if c in present else 0

        def _get_f(r: sqlite3.Row, c: str) -> float:
            return float(r[c]) if c in present else 0.0

        if sample_id is not None:
            rows = self.con.execute(
                "SELECT * FROM simulation_summary WHERE sample_id=?", (sample_id,)
            ).fetchall()
            return {
                r["taxid"]: {
                    "name": r["name"],
                    **{c: _get(r, c) for c in count_cols},
                    "recall": r["recall"], "divergence": r["divergence"], "mean_tas": r["mean_tas"],
                    "recall_of_input": _get_f(r, "recall_of_input"),
                    "mean_tas_of_input": _get_f(r, "mean_tas_of_input"),
                }
                for r in rows
            }
        # No sample filter: sum counts across samples, recompute recall/divergence/mean_tas
        # from the summed counts rather than naively averaging per-sample rates.
        rows = self.con.execute("SELECT * FROM simulation_summary").fetchall()
        agg: Dict[str, Dict[str, object]] = {}
        tas_weighted: Dict[str, float] = {}
        div_weighted: Dict[str, float] = {}
        tas_of_input_weighted: Dict[str, float] = {}
        for r in rows:
            d = agg.setdefault(r["taxid"], {"name": r["name"], **{c: 0 for c in count_cols}})
            for c in count_cols:
                d[c] += _get(r, c)
            # Weight by this row's own ELIGIBLE count (n_simulated - n_TN), matching
            # how mean_tas/divergence are themselves scoped per-sample -- weighting
            # by the full n_simulated would reintroduce the TN-dilution this avoids.
            row_eligible = _get(r, "n_simulated") - _get(r, "n_TN")
            tas_weighted[r["taxid"]] = tas_weighted.get(r["taxid"], 0.0) + r["mean_tas"] * row_eligible
            div_weighted[r["taxid"]] = div_weighted.get(r["taxid"], 0.0) + r["divergence"] * row_eligible
            # mean_tas_of_input is already normalized over this row's own
            # n_input_reads (its own eligible-input population -- TN reads are
            # removed from a sample during dedup, before the query FASTA is ever
            # written, so they are never part of n_input_reads to begin with and
            # must not be subtracted from it; see apply_input_read_counts()'s own
            # docstring). This can differ row-to-row when only some samples had a
            # query FASTA supplied at scoring time -- reconstruct this row's own
            # tas-of-input SUM the same way apply_input_read_counts() does, then
            # re-weight by the AGGREGATE eligible-input population below, not this
            # row's own.
            row_eligible_input = _get(r, "n_input_reads")
            if row_eligible_input > 0:
                tas_of_input_weighted[r["taxid"]] = (
                    tas_of_input_weighted.get(r["taxid"], 0.0) + _get_f(r, "mean_tas_of_input") * row_eligible_input
                )
        for taxid, d in agg.items():
            n = d["n_simulated"]
            eligible = n - d["n_TN"]
            d["recall"] = (eligible - d["n_unclassified"]) / eligible if eligible > 0 else 0.0
            d["divergence"] = div_weighted[taxid] / eligible if eligible > 0 else 0.0
            d["mean_tas"] = tas_weighted[taxid] / eligible if eligible > 0 else 0.0
            eligible_input = d["n_input_reads"]
            if eligible_input > 0:
                d["recall_of_input"] = (
                    (eligible_input - d["n_unclassified"] - d["n_never_aligned"]) / eligible_input
                )
                d["mean_tas_of_input"] = tas_of_input_weighted.get(taxid, 0.0) / eligible_input
            else:
                d["recall_of_input"] = 0.0
                d["mean_tas_of_input"] = 0.0
        return agg

    def simulation_called_pairs(
        self, sample_id: Optional[str] = None, exclude_filtered: bool = False,
    ) -> Optional[List[Tuple[str, str, str, int]]]:
        """Called-here tallies as ``(called_taxid, true_taxid, category, n)``
        (TN/unclassified/no-call reads excluded), summed across samples unless
        *sample_id* is given. Read from the ``simulation_called_summary`` table
        when present; otherwise derived on the fly from ``simulation_truth``
        (older files: the per-read grading is already stored, so no re-scoring
        is needed). ``None`` when neither source exists -- the caller must then
        fall back to the legacy truth-based colouring.

        With *exclude_filtered*, reads whose called taxon was removed by a
        final taxon-level filter for that sample (``filter_removals``) are
        dropped: such a taxon is not in the displayed tree, so it must not
        colour a node (it would otherwise paint e.g. the root from removed
        reads while the node shows 0 reads)."""
        has_fr = exclude_filtered and self._has_table("filter_removals")
        fr_cache = (
            " AND NOT EXISTS (SELECT 1 FROM filter_removals f WHERE "
            "f.sample_id=simulation_called_summary.sample_id "
            "AND f.taxid=simulation_called_summary.called_taxid)" if has_fr else ""
        )
        fr_truth = (
            " AND NOT EXISTS (SELECT 1 FROM filter_removals f WHERE "
            "f.sample_id=simulation_truth.sample_id "
            "AND f.taxid=simulation_truth.called_taxid)" if has_fr else ""
        )
        where = " WHERE sample_id=?" if sample_id is not None else ""
        params: Tuple = (sample_id,) if sample_id is not None else ()
        merged: Dict[Tuple[str, str, str], int] = {}
        covered: set = set()
        if self._has_table("simulation_called_summary"):
            rows = self.con.execute(
                "SELECT called_taxid, true_taxid, category, SUM(n) FROM simulation_called_summary"
                + (where or " WHERE 1=1") + fr_cache
                + " GROUP BY called_taxid, true_taxid, category", params,
            ).fetchall()
            for r in rows:
                merged[(str(r[0]), str(r[1] or ""), str(r[2]))] = int(r[3])
            if self.con.execute(
                "SELECT 1 FROM simulation_called_summary" + where + " LIMIT 1", params
            ).fetchone():
                covered = {
                    str(r[0]) for r in self.con.execute(
                        "SELECT DISTINCT sample_id FROM simulation_called_summary" + where, params
                    )
                }
        if self._has_table("simulation_truth"):
            # Stale-cache guard: any sample that has per-read grading but no
            # cached tallies is derived from simulation_truth (GROUP BY) so it
            # is never silently shown as "no calls".
            if sample_id is not None:
                todo = [] if sample_id in covered else [sample_id]
            else:
                todo = [x for x in self._simulation_truth_samples() if x not in covered]
            cats = "('TP_exact','TP_conservative','pTP','near_TP','FP_moderate','FP_severe')"
            cond = (
                "called_taxid IS NOT NULL AND called_taxid NOT IN ('', '0') AND category IN " + cats
            )
            for sid in todo:
                sql = (
                    "SELECT called_taxid, true_taxid, category, COUNT(*) FROM simulation_truth WHERE "
                    + cond + " AND sample_id=?" + fr_truth
                    + " GROUP BY called_taxid, true_taxid, category"
                )
                for r in self.con.execute(sql, (sid,)).fetchall():
                    k = (str(r[0]), str(r[1] or ""), str(r[2]))
                    merged[k] = merged.get(k, 0) + int(r[3])
        if merged:
            return [(k[0], k[1], k[2], n) for k, n in merged.items()]
        if exclude_filtered and self.simulation_called_available():
            return []  # calls exist but every one sits on a filtered-out taxon
        return None

    def _simulation_truth_samples(self) -> List[str]:
        """Distinct sample ids in simulation_truth via an index loose scan
        (cheap even for tens of millions of rows)."""
        rows = self.con.execute(
            """WITH RECURSIVE s(x) AS (
                   SELECT MIN(sample_id) FROM simulation_truth
                   UNION ALL
                   SELECT (SELECT MIN(sample_id) FROM simulation_truth WHERE sample_id > s.x)
                   FROM s WHERE s.x IS NOT NULL)
               SELECT x FROM s WHERE x IS NOT NULL"""
        ).fetchall()
        return [str(r[0]) for r in rows]

    def simulation_called_available(self) -> bool:
        """True when called-here node colouring can be computed for this file
        (False => the GUI shows the legacy truth-based colouring + notice).
        Uses a LIMIT 1 probe -- never the full GROUP BY -- because the GUI
        calls this on its main thread at every refresh."""
        if not self.has_simulation_data():
            return False
        if self._has_table("simulation_called_summary"):
            if self.con.execute("SELECT 1 FROM simulation_called_summary LIMIT 1").fetchone():
                return True
        if self._has_table("simulation_truth"):
            row = self.con.execute(
                "SELECT 1 FROM simulation_truth WHERE called_taxid IS NOT NULL "
                "AND called_taxid NOT IN ('', '0') AND category IN "
                "('TP_exact','TP_conservative','pTP','near_TP','FP_moderate','FP_severe') LIMIT 1"
            ).fetchone()
            return row is not None
        return False

    def _simulation_reads_where(
        self, taxid: Optional[str], sample_id: Optional[str],
        called_taxid: Optional[str], category: Optional[str],
        categories: Optional[Iterable[str]] = None,
    ) -> Tuple[str, list]:
        """Column names are qualified with the `st.` alias -- simulation_reads()
        joins in `read_assignment`, which also has its own `sample_id` column,
        so an unqualified `sample_id=?` would be ambiguous once that join is
        present. `_simulation_reads_where` is shared by simulation_reads() and
        simulation_reads_count(), so both callers alias simulation_truth as
        `st` even where no join is needed, for one consistent clause."""
        where, params = [], []
        if taxid is not None:
            where.append("st.true_taxid=?")
            params.append(taxid)
        if called_taxid is not None:
            where.append("st.called_taxid=?")
            params.append(called_taxid)
        if sample_id is not None:
            where.append("st.sample_id=?")
            params.append(sample_id)
        if category is not None:
            where.append("st.category=?")
            params.append(category)
        elif categories is not None:
            cats = list(categories)
            if cats:
                where.append(f"st.category IN ({','.join('?' for _ in cats)})")
                params.extend(cats)
        clause = f"WHERE {' AND '.join(where)}" if where else ""
        return clause, params

    # payload_json fields (see write_viewer_sqlite()'s read_assignment payload
    # construction) surfaced as per-read alignment metrics in simulation_reads().
    # best_aln_len/best_qstart/best_qend exist on the ReadAssignment dataclass
    # but are NOT persisted into payload_json, so they are deliberately left
    # out here rather than always resolving to a misleading None.
    _SIMULATION_READ_METRIC_FIELDS = (
        "best_bitscore", "best_pident", "best_evalue", "best_qcov",
        "best_subject_id", "best_sstart", "best_send", "best_slen",
    )

    def simulation_reads(
        self, taxid: Optional[str] = None, sample_id: Optional[str] = None,
        called_taxid: Optional[str] = None, category: Optional[str] = None,
        categories: Optional[Iterable[str]] = None,
        limit: int = 10000, offset: int = 0,
    ) -> List[Dict[str, object]]:
        """Per-read simulation grading rows, optionally filtered to one true
        taxid, one called taxid, one category (or a set of *categories*,
        e.g. both FP_moderate and FP_severe together for the FP Explorer's
        read drill-down), and/or one sample. [] if this .fillet has no
        simulation data. *category* takes precedence over *categories* if
        both are given.

        *limit*/*offset* paginate through high-volume taxa (a single taxon's
        FP reads can exceed the old hardcoded limit=10000 -- Item 7 Stage B
        callers should page through with simulation_reads_count() to know
        the true total rather than silently truncating at 10000).

        Each row is enriched with the resolved `true_name`/`called_name`
        (LEFT JOIN taxon, same pattern as fp_confusion_summary()) and, when a
        matching `read_assignment` row exists for the same (sample_id,
        read_id), the per-read alignment metrics in
        `_SIMULATION_READ_METRIC_FIELDS` pulled out of its payload_json --
        the FP Explorer's read drill-down otherwise had no way to show WHY a
        read was mis-assigned (bitscore/identity/coverage of the hit that
        actually won), only which taxa were involved.
        """
        if not self._has_table("simulation_truth"):
            return []
        clause, params = self._simulation_reads_where(taxid, sample_id, called_taxid, category, categories)
        has_reads = self._has_table("read_assignment")
        read_assignment_join = (
            "LEFT JOIN read_assignment ra ON ra.sample_id = st.sample_id AND ra.read_id = st.read_id"
            if has_reads else ""
        )
        ra_select = ", ra.payload_json AS _ra_payload_json" if has_reads else ""
        rows = self.con.execute(
            f"""
            SELECT st.read_id, st.sample_id, st.true_taxid, st.called_taxid, st.category,
                   st.lineage_recall, st.lineage_divergence, st.tas,
                   t_true.name AS true_name, t_called.name AS called_name{ra_select}
            FROM simulation_truth st
            LEFT JOIN taxon t_true ON t_true.taxid = st.true_taxid
            LEFT JOIN taxon t_called ON t_called.taxid = st.called_taxid
            {read_assignment_join}
            {clause}
            LIMIT ? OFFSET ?
            """,
            (*params, limit, offset),
        ).fetchall()

        results = []
        for r in rows:
            d = dict(r)
            payload_json = d.pop("_ra_payload_json", None)
            for field in self._SIMULATION_READ_METRIC_FIELDS:
                d.setdefault(field, None)
            if payload_json:
                try:
                    payload = json.loads(payload_json)
                except (TypeError, ValueError):
                    payload = {}
                for field in self._SIMULATION_READ_METRIC_FIELDS:
                    d[field] = payload.get(field)
            results.append(d)
        return results

    def simulation_reads_count(
        self, taxid: Optional[str] = None, sample_id: Optional[str] = None,
        called_taxid: Optional[str] = None, category: Optional[str] = None,
        categories: Optional[Iterable[str]] = None,
    ) -> int:
        """Total matching row count for the same filters simulation_reads()
        accepts -- lets a paginated read-drill-down UI show "N of TOTAL"
        instead of guessing from a possibly-truncated page."""
        if not self._has_table("simulation_truth"):
            return 0
        clause, params = self._simulation_reads_where(taxid, sample_id, called_taxid, category, categories)
        row = self.con.execute(
            f"SELECT COUNT(*) FROM simulation_truth st {clause}", params
        ).fetchone()
        return int(row[0]) if row else 0

    def fp_confusion_summary(
        self, sample_id: Optional[str] = None,
        categories: Tuple[str, ...] = ("FP_moderate", "FP_severe"),
    ) -> List[Dict[str, object]]:
        """Confusion-matrix rows: for every (true_taxid, called_taxid, category)
        combination with at least one matching read, the read count plus
        both taxa's resolved names. GUI-side aggregation over the EXISTING
        simulation_truth table (Item 7 Stage B's FP Explorer) -- no new
        scoring, just a different grouping of already-categorized reads than
        simulation_summary()'s per-true-taxon rollup uses.
        """
        if not self._has_table("simulation_truth"):
            return []
        cat_placeholders = ",".join("?" for _ in categories)
        where = [f"st.category IN ({cat_placeholders})"]
        params: list = list(categories)
        if sample_id is not None:
            where.append("st.sample_id=?")
            params.append(sample_id)
        clause = "WHERE " + " AND ".join(where)
        rows = self.con.execute(
            f"""
            SELECT st.true_taxid, st.called_taxid, st.category, st.fp_specificity,
                   COUNT(*) as n, t_true.name as true_name, t_called.name as called_name
            FROM simulation_truth st
            LEFT JOIN taxon t_true ON t_true.taxid = st.true_taxid
            LEFT JOIN taxon t_called ON t_called.taxid = st.called_taxid
            {clause}
            GROUP BY st.true_taxid, st.called_taxid, st.category, st.fp_specificity
            """,
            params,
        ).fetchall()
        return [dict(r) for r in rows]

    # Fields pulled from TaxonSummary.metrics_json for the Origin-vs-Called
    # cross comparison (Item 7 Stage C) -- "identity" substitutes for
    # "bitscore" from the original spec: best_bitscore is a per-READ
    # ReadAssignment field, never rolled up into TaxonSummary/metrics_json,
    # whereas mean_pident IS a real per-taxon aggregate and is the practical
    # available proxy for "how good were this taxon's hits".
    # Reducer per field mirrors payload()'s own cross-sample aggregation
    # policy (same "worst case" convention: max for signals where higher is
    # more informative/concerning, min for identity/coverage where the
    # weakest sample is the more conservative summary) so these numbers
    # agree with what the Taxon Details panel shows elsewhere in the GUI.
    _TAXON_METRICS_FIELDS: Dict[str, str] = {
        # W23: mean_damage_score is a hard_reads-weighted mean (as payload() now pools it), not a max.
        "hard_reads": "sum", "best_reference_breadth": "max", "mean_damage_score": "weighted_mean",
        # terminus_ct_5p: "weighted_mean", NOT "max" (beacon-fix follow-up B-3).
        # terminus_ct_5p is itself already a pooled Sigma(count)/Sigma(denom) rate
        # WITHIN one sample (see relic_lca.py's DamageEvidence/cum_ct_count/
        # cum_ct_denom accumulation) -- taking a plain max ACROSS samples on top
        # of that reintroduces the exact small-N-inflation problem the pooled
        # estimator was built to avoid, biasing this panel toward whichever
        # sample happened to have the thinnest evidence. The true per-sample
        # Sigma(count)/Sigma(denom) denominator (damage_ct_denom) is never
        # persisted into metrics_json, so a byte-identical weighted reconstruction
        # isn't available at this reducer layer; "hard_reads" (== cumulative_hard_reads)
        # is used as the weight instead -- it comes from the SAME per-read
        # ancestor-propagation accumulation loop that produces cum_ct_denom (both
        # keyed on (sample_id, ancestor_taxid), incremented together per read),
        # so it is a real, monotonically-related, always-available proxy for
        # "how much evidence did this sample actually contribute", not an
        # arbitrary substitute.
        "terminus_ct_5p": "weighted_mean", "mean_pident": "min", "median_frag_len": "max",
        "mean_hit_uniqueness": "min", "barcode_fraction": "max", "stack_concentration": "max",
        "unique_references": "max", "composite_authenticity": "max",
    }
    # Weight field used by the "weighted_mean" reducer above, keyed by the field
    # being averaged (mirrors _TAXON_METRICS_EMPTY_DEFAULTS's per-field lookup
    # style). Falls back to an unweighted mean if every row's weight is 0/absent.
    _TAXON_METRICS_WEIGHT_FIELD: Dict[str, str] = {
        "terminus_ct_5p": "hard_reads",
        "mean_damage_score": "hard_reads",
    }
    # Per-field "no data at all" fallback -- defaults to 0.0 (the generic
    # "nothing observed" value) EXCEPT where a field's own "no data" meaning
    # is actually the best case, not the worst: mean_hit_uniqueness of 1.0
    # means "fully unique hit, no reason to distrust it" (matches
    # TaxonSummary.mean_hit_uniqueness's own dataclass default), so a taxon
    # with no data for it must not read as the worst-possible uniqueness score.
    _TAXON_METRICS_EMPTY_DEFAULTS: Dict[str, float] = {
        "mean_hit_uniqueness": 1.0,
    }

    def total_reads(self, sample_id: Optional[str] = None) -> int:
        """Total classified reads across this run (or one sample), summing
        `direct_hard_reads` over every `summary` row.

        Each read's "direct" attribution point in the tree is unique (its
        own LCA taxid), so this never double-counts the way summing the
        cumulative `hard_reads` field would (that field is rolled up the
        whole ancestor chain by design). Deliberately NOT read from the
        root taxid's own summary row/payload()["tree"]["metrics"] --
        whether the literal root taxid ever gets its own summary row is a
        writer-path detail (some writers emit a root rollup row, `fillet
        batch`'s current writer does not), so relying on it silently shows
        "0 reads" for files where it happens to be absent even though the
        run genuinely classified hundreds of thousands of reads.
        """
        rows = self.con.execute(
            "SELECT metrics_json FROM summary" + (" WHERE sample_id=?" if sample_id is not None else ""),
            (sample_id,) if sample_id is not None else (),
        ).fetchall()
        total = 0
        for r in rows:
            m = json.loads(r["metrics_json"])
            total += int(m.get("direct_hard_reads") or 0)
        return total

    def taxon_metrics(self, taxid: str, sample_id: Optional[str] = None) -> Optional[Dict[str, object]]:
        """Cross-sample aggregate metrics for ONE taxid (Item 7 Stage C's
        Origin-vs-Called comparison) -- a lean, targeted alternative to
        building the full payload() tree just to look up one taxon. None if
        this taxid never appears in `summary` (e.g. never had any reads).
        """
        rows = self.con.execute(
            "SELECT sample_id, metrics_json FROM summary WHERE taxid=?"
            + (" AND sample_id=?" if sample_id is not None else ""),
            (taxid, sample_id) if sample_id is not None else (taxid,),
        ).fetchall()
        if not rows:
            return None
        agg: Dict[str, object] = {"taxid": taxid}
        weight_field_by_target = self._TAXON_METRICS_WEIGHT_FIELD
        for field, reducer in self._TAXON_METRICS_FIELDS.items():
            values = []
            weights = []
            weight_field = weight_field_by_target.get(field)
            for r in rows:
                m = json.loads(r["metrics_json"])
                v = m.get(field)
                if v is not None:
                    values.append(float(v))
                    if weight_field is not None:
                        weights.append(float(m.get(weight_field) or 0.0))
            if not values:
                agg[field] = self._TAXON_METRICS_EMPTY_DEFAULTS.get(field, 0.0)
            elif reducer == "weighted_mean":
                total_w = sum(weights)
                if total_w > 0:
                    agg[field] = sum(v * w for v, w in zip(values, weights)) / total_w
                else:
                    # Every row's weight field was 0/absent (e.g. an
                    # ancestor-only row with no cumulative_hard_reads at
                    # all) -- fall back to a plain unweighted mean rather
                    # than raising a ZeroDivisionError or silently
                    # reporting 0.0 for a field that genuinely has data.
                    agg[field] = sum(values) / len(values)
            elif reducer == "sum":
                agg[field] = sum(values)
            elif reducer == "min":
                agg[field] = min(values)
            else:
                agg[field] = max(values)
        name_row = self.con.execute("SELECT name FROM taxon WHERE taxid=?", (taxid,)).fetchone()
        agg["name"] = name_row["name"] if name_row else taxid
        return agg

    def _taxon_parent_rank_map(self) -> Dict[str, Tuple[Optional[str], Optional[str]]]:
        """Lazily-built, cached taxid -> (parent_taxid, rank) map for the
        whole `taxon` table (loaded once per ViewerDB instance -- it's a
        static/read-only file within a GUI session). Backs
        lca_rank_between()/lca_ranks_bulk() so a lineage walk never issues a
        SQL round-trip per hop: a per-pair query was measured at ~14ms
        against a real production file over NAS storage, and the Severity
        Breakdown panel calls this once per confusion pair (thousands of
        pairs on real files, e.g. 7,341 for garg_varlen.fillet) -- run
        synchronously on the GUI thread that added up to 100+ seconds of a
        dead-looking freeze with no dialog ever appearing (set_db() ran to
        completion before the window's own show() call). The in-memory
        version does the same walk in microseconds regardless of pair count.
        """
        cache = getattr(self, "_taxon_pr_cache", None)
        if cache is None:
            cache = {
                str(r["taxid"]): (
                    str(r["parent_taxid"]) if r["parent_taxid"] is not None else None,
                    r["rank"],
                )
                for r in self.con.execute("SELECT taxid, parent_taxid, rank FROM taxon")
            }
            self._taxon_pr_cache = cache
        return cache

    def _lineage_chain(self, tid: str, parent_map: Dict[str, Tuple[Optional[str], Optional[str]]]) -> List[str]:
        chain, seen, cur = [], set(), tid
        while cur and cur not in seen:
            seen.add(cur)
            entry = parent_map.get(cur)
            if entry is None:
                break
            chain.append(cur)
            parent = entry[0]
            if not parent or parent == cur:
                break
            cur = parent
        return chain

    def lca_rank_between(self, taxid_a: str, taxid_b: str) -> Optional[str]:
        """Rank of the lowest common ancestor of two taxids, walking the
        `taxon` table's parent_taxid chain (already loaded for this .fillet
        file -- no separate nodes.dmp/live Taxonomy object needed). Used by
        Item 7 Stage C's severity breakdown to classify an FP call's
        taxonomic distance (family/order/class/phylum/no shared rank) without
        recomputing simulation.py's categorize_call() from scratch. None if
        either taxid is missing from the taxon table or they share no
        recorded ancestor.
        """
        parent_map = self._taxon_parent_rank_map()
        lin_a = self._lineage_chain(taxid_a, parent_map)
        if not lin_a:
            return None
        set_a = set(lin_a)
        lin_b = self._lineage_chain(taxid_b, parent_map)
        lca_taxid = next((t for t in lin_b if t in set_a), None)
        if lca_taxid is None:
            return None
        entry = parent_map.get(lca_taxid)
        return entry[1] if entry else None

    def lca_ranks_bulk(self, pairs: Iterable[Tuple[str, str]]) -> Dict[Tuple[str, str], Optional[str]]:
        """Batch form of lca_rank_between() -- computes the LCA rank for
        every (taxid_a, taxid_b) pair from ONE cached in-memory taxon map
        instead of one query per hop per pair. Preferred over calling
        lca_rank_between() in a loop when scoring hundreds/thousands of
        pairs at once (e.g. the Severity Breakdown panel's full confusion
        table), even though lca_rank_between() itself is also cache-backed
        now and would be nearly as fast called repeatedly.
        """
        parent_map = self._taxon_parent_rank_map()
        result: Dict[Tuple[str, str], Optional[str]] = {}
        for a, b in pairs:
            lin_a = self._lineage_chain(a, parent_map)
            if not lin_a:
                result[(a, b)] = None
                continue
            set_a = set(lin_a)
            lin_b = self._lineage_chain(b, parent_map)
            lca_taxid = next((t for t in lin_b if t in set_a), None)
            if lca_taxid is None:
                result[(a, b)] = None
                continue
            entry = parent_map.get(lca_taxid)
            result[(a, b)] = entry[1] if entry else None
        return result

    def taxonomy_age_warning(self, warn_after_days: int = 180) -> Optional[str]:
        """Return a warning string if the stored taxonomy is older than warn_after_days, else None."""
        nodes_date = self.meta().get("nodes_dmp_date")
        return taxonomy_age_warning_for_date(nodes_date, warn_after_days=warn_after_days)

    def children_map(self) -> Dict[str, List[str]]:
        if self._children_cache is not None:
            return self._children_cache
        with self._lock:
            if self._children_cache is None:   # double-check after acquiring
                m: Dict[str, List[str]] = {}
                rows = self.con.execute("SELECT taxid,parent_taxid FROM taxon").fetchall()
                for r in rows:
                    taxid = str(r["taxid"])
                    parent = str(r["parent_taxid"])
                    if parent == taxid:
                        continue
                    m.setdefault(parent, []).append(taxid)
                self._children_cache = m
        return self._children_cache

    def descendants(self, taxid: str, include_self: bool = True) -> Set[str]:
        out: Set[str] = set([taxid]) if include_self else set()
        stack = list(self.children_map().get(taxid, []))
        while stack:
            t = stack.pop()
            if t in out:
                continue
            out.add(t)
            stack.extend(self.children_map().get(t, []))
        return out

    def payload(self, progress_fn=None) -> Dict[str, object]:
        meta = self.meta()
        root = meta.get("root_taxid", "1")
        samples = json.loads(meta.get("samples", "[]"))
        taxa = {str(r["taxid"]): dict(r) for r in self.con.execute("SELECT * FROM taxon")}
        if progress_fn:
            progress_fn(40, 100)  # taxa fetched
        summaries = self.con.execute("SELECT * FROM summary").fetchall()
        if progress_fn:
            progress_fn(70, 100)  # summaries fetched
        by_tax = {tid: _blank_metrics() for tid in taxa}
        flags: Dict[str, Set[str]] = {tid: set() for tid in taxa}
        for r in summaries:
            tid = str(r["taxid"]); sid = str(r["sample_id"])
            metrics = json.loads(r["metrics_json"])
            m = by_tax.setdefault(tid, _blank_metrics())
            for k in ["hard_reads", "direct_hard_reads", "weighted_reads", "direct_weighted_reads",
                      "conflicted_reads", "negative_weighted_reads", "evidence_reads",
                      "non_stack_reads"]:
                m[k] = (m.get(k, 0) or 0) + metrics.get(k, 0)
            for k in ["unique_references", "max_stack_depth", "n_covered_windows", "best_reference_span",
                      "effective_ref_length", "best_ref_length", "max_frag_len"]:
                m[k] = max(m.get(k, 0) or 0, metrics.get(k, 0) or 0)
            # min_frag_len: smallest fragment length observed in ANY sample --
            # a min-reduction, not max, unlike the length-ceiling fields above.
            min_fl = metrics.get("min_frag_len")
            if min_fl:
                cur_min_fl = m.get("min_frag_len")
                m["min_frag_len"] = min_fl if not cur_min_fl else min(cur_min_fl, min_fl)
            # mean_pident: also a min-reduction (unlike the max()-based "most
            # concerning" fields below) -- the weakest identity across samples
            # is the more informative/conservative cross-sample summary for a
            # sequence-similarity metric, not the strongest.
            pident = metrics.get("mean_pident")
            if pident:
                cur_pident = m.get("mean_pident")
                m["mean_pident"] = pident if not cur_pident else min(cur_pident, pident)
            # mean_qcov: same min-reduction logic as mean_pident (both feed the
            # Identity spoke's coverage discount) -- the weakest per-sample
            # query coverage is the more conservative cross-sample summary.
            qcov = metrics.get("mean_qcov")
            if qcov:
                cur_qcov = m.get("mean_qcov")
                m["mean_qcov"] = qcov if not cur_qcov else min(cur_qcov, qcov)
            # mean_entropy: the OPPOSITE direction from the max()-based fields
            # below -- higher entropy means more ambiguity, so the max across
            # samples is the more cautious ("worst case ambiguity") summary,
            # not the min.
            ent = metrics.get("mean_entropy")
            if ent:
                m["mean_entropy"] = max(float(m.get("mean_entropy") or 0), ent)
            # damage_peak_source_taxid/_name: a linked pair (like top_child_fraction/
            # _name below) -- attribute to whichever SAMPLE contributes the NEW
            # cross-sample max combined terminus rate, mirroring relic_lca.py's own
            # bottom-up peak-selection pass (which also ranks candidates by the
            # (ct+ga)/2 combined rate), not an independent max of taxid/name against
            # unrelated samples' values. Compared against the PRE-update aggregate
            # (m's current max_terminus_ct_5p/ga_3p, before the max-reducer loop
            # below folds this sample in) so "did this sample just set the new max"
            # is answered correctly. Beacon-fix follow-up B-1: damage_breadth_d2 /
            # damage_peak_source_taxid / damage_peak_source_name were persisted into
            # metrics_json by write_viewer_sqlite from day one but never rolled up
            # here, so metrics_to_values always fell back to damage_breadth_d2's
            # neutral default (1.0) and the GUI Damage-spoke blend silently
            # degenerated to the raw (unguarded) peak on every tree node, and the
            # attribution tooltip had no source to show at all.
            _dmg_src_taxid = metrics.get("damage_peak_source_taxid")
            if _dmg_src_taxid:
                _incoming_combined = (
                    float(metrics.get("max_terminus_ct_5p") or 0)
                    + float(metrics.get("max_terminus_ga_3p") or 0)
                ) / 2.0
                _current_combined = (
                    float(m.get("max_terminus_ct_5p") or 0)
                    + float(m.get("max_terminus_ga_3p") or 0)
                ) / 2.0
                if _incoming_combined >= _current_combined:
                    m["damage_peak_source_taxid"] = _dmg_src_taxid
                    m["damage_peak_source_name"] = metrics.get("damage_peak_source_name") or ""
            # damage_breadth_d2's neutral/no-signal value is 1.0, NOT 0.0 (it is an
            # effective-breadth count that is always >= 1 when real; see the field's
            # own docstring in relic_lca.py) -- unlike the plain 0.0-floored fields
            # in the loop below, so it needs its own guarded max-reduce: only update
            # m when this sample's metrics actually carries the key (older files
            # predating the beacon fix never wrote it into metrics_json at all), and
            # seed the comparison at 1.0 rather than 0 so a single real sample's
            # value of e.g. 1.0 doesn't get silently reported as if it were absent.
            # If no sample ever carries the key, leave it OUT of m entirely so
            # authenticity_spokes.metrics_to_values's own `.get(..., 1.0)` fallback
            # applies -- writing a fabricated 0.0 here would make the Damage-spoke
            # blend divide by a value smaller than any real d2 can ever be.
            _d2 = metrics.get("damage_breadth_d2")
            if _d2 is not None:
                m["damage_breadth_d2"] = max(float(m.get("damage_breadth_d2") or 1.0), float(_d2))
            for k in ["mean_posterior", "blank_fraction", "best_reference_breadth",
                      "mean_reference_breadth", "top_locus_fraction",
                      "mean_damage_score", "max_damage_score", "stack_concentration",
                      "estimated_damage_rate", "mean_windows_per_ref", "composite_authenticity",
                      "composite_authenticity_v2",
                      "max_per_ref_ses", "barcode_fraction", "coverage_gini",
                      "stack_excess_score", "stack_excluded_breadth",
                      "frac_reads_24_30bp", "median_frag_len",
                      "proportion_posterior_mean", "proportion_ci_low", "proportion_ci_high",
                      "terminus_ct_5p", "terminus_ga_3p",
                      "max_terminus_ct_5p", "max_terminus_ga_3p"]:
                m[k] = max(float(m.get(k) or 0), float(metrics.get(k) or 0))
            # Display-side merge only (nothing stored changes): direct_conflicted_fraction is undefined for a sample in which
            # the node has no direct reads (windows_rank_promote zeroes direct_hard_reads but can leave a stale fraction), so
            # such a sample must not feed the max.  A sample that does not record direct_hard_reads (old file) still counts.
            if metrics.get("direct_hard_reads") is None or int(metrics.get("direct_hard_reads") or 0) > 0:
                m["direct_conflicted_fraction"] = max(float(m.get("direct_conflicted_fraction") or 0),
                                                      float(metrics.get("direct_conflicted_fraction") or 0))
            else:
                m.setdefault("direct_conflicted_fraction", 0.0)
            # Bool "supported/flagged if true in ANY sample" fields.
            for k in ["eco_support", "pal_support", "fos_support", "windows_capped",
                      "short_fragment_only", "eco_implausibility_flag", "organelle_gap_flag",
                      "eco_checked"]:
                if metrics.get(k):
                    m[k] = True
            # eco_checked is tri-state for display: True (checked in any sample), False (the
            # key is present but never True: plausibility did not check this taxon) and
            # ABSENT (legacy file; not recorded).
            if "eco_checked" in metrics:
                m["eco_checked"] = bool(m.get("eco_checked")) or bool(metrics.get("eco_checked"))
            for k in ("plausibility_category", "plausibility_review"):
                if metrics.get(k) and not m.get(k):
                    m[k] = metrics[k]
            # eco_implausibility_weight / organelle_gap_weight: persisted per-sample
            # in metrics_json (see write_viewer_sqlite() above) but never rolled up
            # onto the node here until now -- the Authentication panel's ecological
            # warning badge reads these two top-level keys directly (unlike
            # tree_graphics.py's LayoutNode, which works around the gap with its own
            # by_sample fallback), so without this the badge could never fire from
            # payload(). Min-reduction (lower = more severe) is safe unconditionally
            # here (not just across samples where the flag actually fired, unlike
            # the by_sample fallback's more careful version) because both weights are
            # defined to be exactly 1.0 (the neutral no-op value) in any sample
            # where their gate didn't fire -- see organelle_locus.py's
            # eco_implausibility_weight()/organelle_gap_weight() docstrings.
            eco_w = metrics.get("eco_implausibility_weight")
            if eco_w is not None:
                cur_eco_w = m.get("eco_implausibility_weight")
                m["eco_implausibility_weight"] = (
                    float(eco_w) if cur_eco_w is None else min(float(cur_eco_w), float(eco_w))
                )
            org_w = metrics.get("organelle_gap_weight")
            if org_w is not None:
                cur_org_w = m.get("organelle_gap_weight")
                m["organelle_gap_weight"] = (
                    float(org_w) if cur_org_w is None else min(float(cur_org_w), float(org_w))
                )
            # n_support_lines / tier_lines_*: the number of evidence lines met by a taxon is a
            # per-sample count (legacy scheme: 0-7; c5: met of the lines ASSESSABLE for the
            # taxon, tier_lines_assessable). It used to be re-derived here as the 0-3
            # eco/pal/fos count, which disagreed with the count relic_lca stores (all lines)
            # and with the tier. Merged-node rule (W11): the lines travel WITH the
            # worst-tier sample, exactly like authenticity_badge below, so "n/N lines" always
            # describes the same sample that sets the displayed tier (ties: the sample with
            # fewer lines met). They are set in the tier block below; default here.
            m.setdefault("n_support_lines", 0)
            # First non-empty fossil-evidence text wins (informational only).
            fos_ev = metrics.get("fos_evidence_text")
            if fos_ev and not m.get("fos_evidence_text"):
                m["fos_evidence_text"] = fos_ev
            # length_cutoff_survival: JSON dict {cutoff_bp: reads_surviving} --
            # each value is a per-sample read count, so sum per matching key
            # across samples, same convention as the additive read-count
            # fields above.
            lcs_raw = metrics.get("length_cutoff_survival")
            if lcs_raw and lcs_raw != "{}":
                try:
                    lcs = json.loads(lcs_raw)
                except (TypeError, ValueError):
                    lcs = None
                if lcs:
                    cur_lcs = json.loads(m.get("length_cutoff_survival") or "{}")
                    for ck, cv in lcs.items():
                        cur_lcs[ck] = cur_lcs.get(ck, 0) + cv
                    m["length_cutoff_survival"] = json.dumps(cur_lcs, separators=(",", ":"))
            # Worst authenticity tier across samples (same direction as
            # confidence_tier below), so a taxon flagged or weak in any sample
            # never shows the better tier of another. Ranked via tier_rank():
            # tier 0 (flagged/rejected) is the worst, not numerically the best.
            # Samples with no tier (e.g. blank controls) do not take part.
            # The badge travels with the winning sample's tier.
            tier = metrics.get("authenticity_tier")
            if tier is not None and not metrics.get("is_negative_control"):
                cur_tier = m.get("authenticity_tier")
                # lines met / assessable of THIS sample (older files: the stored legacy count of 7)
                _met = metrics.get("tier_lines_met")
                _ass = metrics.get("tier_lines_assessable")
                if _met is None or int(_met) < 0:
                    _met = int(metrics.get("n_support_lines", 0) or 0)
                    _ass = 7
                    _scheme = metrics.get("tier_scheme") or "legacy"
                else:
                    _ass = int(_ass if _ass is not None and int(_ass) >= 0 else 7)
                    _scheme = metrics.get("tier_scheme") or "legacy"
                _worse = (cur_tier is None or tier_rank(int(tier)) > tier_rank(int(cur_tier))
                          or (tier_rank(int(tier)) == tier_rank(int(cur_tier))
                              and int(_met) < int(m.get("tier_lines_met", 10 ** 6))))
                if _worse:
                    m["authenticity_tier"] = int(tier)
                    m["authenticity_badge"] = metrics.get("authenticity_badge") or ""
                    m["n_support_lines"] = int(_met)
                    m["tier_lines_met"] = int(_met)
                    m["tier_lines_assessable"] = int(_ass)
                    m["tier_scheme"] = str(_scheme)
                    m["tier_lines_detail"] = metrics.get("tier_lines_detail") or ""
                    m["authenticity_tier_legacy"] = int(metrics.get("authenticity_tier_legacy", -1))
                    m["tier_guard_reason"] = str(metrics.get("tier_guard_reason") or "")
                    m["tier_sample_id"] = str(sid)
            # Soft-call LCA annotation (top_child_name/top_child_fraction): a linked
            # pair like authenticity_tier/badge above -- take whichever SAMPLE shows
            # the single most dominant child (highest fraction), not an independent
            # max of the fraction and a separately-chosen name (which could pair a
            # fraction from one sample with an unrelated child's name from another).
            top_frac = metrics.get("top_child_fraction")
            if top_frac:
                if float(top_frac) > float(m.get("top_child_fraction") or 0):
                    m["top_child_fraction"] = float(top_frac)
                    m["top_child_name"] = metrics.get("top_child_name") or ""
                    # unranked_effective_rank (Cluster 4, GUI parity): travels with
                    # the same winning sample as top_child_name above -- both are
                    # derived from the identical top_child_taxid descent, so pairing
                    # them with independent per-field maxes could mix a resolved
                    # rank from one sample with a dominant-child name from another.
                    m["unranked_effective_rank"] = metrics.get("unranked_effective_rank") or ""
            # Worst (most concerning) confidence_tier across samples: LOW beats
            # MEDIUM beats HIGH, so a taxon that's only confidently called in
            # SOME samples doesn't silently hide behind a HIGH from another.
            conf_tier = metrics.get("confidence_tier")
            if conf_tier:
                _CONF_RANK = {"LOW": 0, "MEDIUM": 1, "HIGH": 2}
                cur_conf = m.get("confidence_tier")
                if cur_conf is None or _CONF_RANK.get(conf_tier, 1) < _CONF_RANK.get(cur_conf, 1):
                    m["confidence_tier"] = conf_tier
            # Worst (most concerning) stacking_status across samples:
            # stacking_fp beats stacking_present_but_supported beats
            # short_reference_unassessable beats "" (never assessed).
            stacking = metrics.get("stacking_status")
            if stacking:
                _STACK_RANK = {"": 0, "short_reference_unassessable": 1,
                               "stacking_present_but_supported": 2, "stacking_fp": 3}
                cur_stacking = m.get("stacking_status") or ""
                if _STACK_RANK.get(stacking, 0) > _STACK_RANK.get(cur_stacking, 0):
                    m["stacking_status"] = stacking
            # Normalised read counts — sum across samples
            for k in ("reads_per_million", "weighted_per_million", "relative_abundance"):
                v = metrics.get(k)
                if v is not None:
                    m[k] = (m.get(k) or 0) + float(v)
            m.setdefault("by_sample", {})[sid] = metrics
            for f in str(r["flags"] or "").split(";"):
                if f:
                    flags.setdefault(tid, set()).add(f)
        # Display-only spider inputs (RELIC chart; no gate reads them): pooled
        # across samples by the ONE shared helper, so the GUI node equals the PDF
        # row for a single-sample file and a count-weighted pool for a merged one
        # (terminal counts summed, rates n-weighted, coverage flags + geometry
        # from the primary sample -- NOT max-reduced, which mixed samples and
        # dropped coverage_terms_available/coarse_terms_available entirely).
        # W23: mean_damage_score is pooled by the same helper (hard_reads-weighted), overriding
        # the cross-sample max kept above for the other damage-family fields.
        from .authenticity_spokes import pool_sample_metrics as _pool_display
        for _tid, _m in by_tax.items():
            _bs = _m.get("by_sample")
            if _bs:
                _m.update(_pool_display(_bs))
                # The spoke code reads the taxon's rank from the metrics dict (the
                # Robustness entropy ceiling, the gate text); a TaxonSummary row
                # carries it, the payload node only had it one level up.
                _rk = (taxa.get(_tid) or {}).get("rank")
                if _rk and not _m.get("rank"):
                    _m["rank"] = _rk
        # Attach --simulation grading to each taxon's metrics dict, the
        # same way every other cross-sample aggregate field above already gets
        # attached -- tree_graphics.py's colour-by-simulation-truth mode and any
        # simulation panels read it straight off the node like everything else.
        # dominant_category = whichever of the 7 (8, with TN) categories has the
        # most reads for this taxon; ties broken by _SIM_CATEGORY_FIELDS' order
        # (best-to-worst), which only matters in the pathological all-zero case
        # (guarded against below -- a taxon with n_simulated=0 gets no category
        # at all, never a fabricated "TP_exact" from an empty tie).
        #
        # simulation_summary() is keyed by the TRUE/simulated taxid, but LCA
        # (genus soft-cap etc.) frequently assigns reads to a higher-rank CALLED
        # ancestor instead -- e.g. ground truth is species "Urocitellus parryii"
        # but every displayed tree node is genus "Urocitellus" or higher. Without
        # rolling the category up the lineage, the displayed node never receives
        # a category, `node.simulation_category` stays None, and "Simulation
        # truth" colouring renders it grey even though the run has valid
        # ground-truth data. Roll counts up each true taxon's
        # own ancestor chain and re-derive the dominant category / recall /
        # divergence / mean_tas at EVERY ancestor level, so whichever rank a
        # taxon actually gets displayed at, it carries a real category.
        if self.has_simulation_data():
            _SIM_CATEGORY_FIELDS = [
                ("TP_exact", "n_TP_exact"), ("TP_conservative", "n_TP_conservative"),
                ("pTP", "n_pTP"), ("near_TP", "n_near_TP"),
                ("TN", "n_TN"), ("FP_moderate", "n_FP_moderate"), ("FP_severe", "n_FP_severe"),
                ("unclassified", "n_unclassified"),
            ]
            _SIM_COUNT_FIELDS = [f for _, f in _SIM_CATEGORY_FIELDS]
            # fp_specificity() sub-split fields (item 18 #1) -- rolled up in
            # parallel with their parent FP_moderate/FP_severe count so a
            # displayed ancestor can show a dominant species-vs-ancestral
            # split, not just the base FP category. Dropped (not rolled
            # forward) at any ancestor level where the parent count itself
            # gets redirected to n_pTP below -- a resolved pTP read has no
            # "wrong species vs wrong ancestor" specificity to speak of.
            _SIM_SPECIFICITY_FIELDS = {
                "n_FP_moderate": ("n_FP_moderate_species", "n_FP_moderate_ancestral"),
                "n_FP_severe": ("n_FP_severe_species", "n_FP_severe_ancestral"),
            }

            def _lineage(tid: str) -> List[str]:
                chain = []
                seen = set()
                cur = tid
                while cur and cur not in seen and cur in taxa:
                    seen.add(cur)
                    chain.append(cur)
                    parent = taxa[cur].get("parent_taxid")
                    if not parent or parent == cur:
                        break
                    cur = parent
                return chain

            # near_TP/FP_moderate/FP_severe are graded relative to the TRUE
            # SPECIES (categorize_call() in simulation.py) -- e.g. near_TP
            # means the true-vs-called LCA lands at genus rank. Rolled up
            # verbatim onto a coarser displayed ancestor (e.g. collapsing
            # Bison priscus into its true ancestor Bovinae), that species-level
            # label is stale: if the ancestor's own rank is AT OR COARSER than
            # the rank the category's LCA implies, the ancestor genuinely
            # contains both the true species and whatever it was wrongly
            # called as, so the read resolves as a correct ancestral call
            # (pTP) from THAT node's point of view, not a miss. The true
            # species' own genus-rank ancestor IS the LCA(true, called) for a
            # near_TP read by construction (near_TP means true and called
            # share a genus), so we don't need the called taxon at all --
            # only where genus/family-order-class-tier ranks first occur in
            # the true taxon's own lineage chain -- letting a phylum-rank
            # ancestor like "Chordata" or a subfamily like "Bovinae" show as
            # near_TP/FP_moderate would be wrong, since every such read is
            # trivially resolved at that rank.
            from .simulation import _NEAR_TP_RANKS, _MODERATE_RANKS

            ancestor_totals: Dict[str, Dict[str, float]] = {}
            for tid, sd in self.simulation_summary().items():
                n_sim = sd.get("n_simulated", 0)
                if n_sim <= 0:
                    continue
                # _lineage(tid) already guarantees every element is `in taxa`
                # -- but its `or [tid]` fallback (when tid itself isn't in
                # taxa, e.g. a dangling true-taxid with no matching node in
                # this file's taxonomy skeleton) reintroduces an unknown
                # taxid, so index lookups below must not assume membership.
                lineage = _lineage(tid) or [tid]
                idx_genus = next(
                    (i for i, t in enumerate(lineage) if taxa.get(t, {}).get("rank") in _NEAR_TP_RANKS), None
                )
                idx_moderate = next(
                    (i for i, t in enumerate(lineage) if taxa.get(t, {}).get("rank") in _MODERATE_RANKS), None
                )
                for i, atid in enumerate(lineage):
                    at = ancestor_totals.setdefault(atid, {})
                    for f in _SIM_COUNT_FIELDS:
                        n = sd.get(f, 0)
                        if not n:
                            continue
                        resolved_f = f
                        if f == "n_near_TP" and idx_genus is not None and i >= idx_genus:
                            resolved_f = "n_pTP"
                        elif f == "n_FP_moderate" and idx_moderate is not None and i >= idx_moderate:
                            resolved_f = "n_pTP"
                        elif f == "n_FP_severe" and i == len(lineage) - 1:
                            # FP_severe has no single named rank tier the way
                            # near_TP/FP_moderate do (it's "everything coarser
                            # than family/order/class", which could resolve
                            # anywhere from the next unranked clade up to a
                            # different kingdom entirely) -- without the
                            # called taxon we can't pin down exactly which
                            # ancestor index actually contains it. Only the
                            # literal tree root is GUARANTEED to contain every
                            # taxon, so redirecting there is conservative
                            # (never a false "resolved" claim); anywhere else
                            # in between deliberately keeps the FP_severe
                            # label rather than risk showing pTP too early.
                            resolved_f = "n_pTP"
                        at[resolved_f] = at.get(resolved_f, 0) + n
                        # Roll the species/ancestral sub-split forward in lockstep
                        # with its parent -- but only while the parent itself still
                        # reads as FP_moderate/FP_severe at this ancestor (resolved_f
                        # unchanged from f); once the parent resolves to n_pTP the
                        # specificity split no longer applies to this ancestor.
                        if resolved_f == f and f in _SIM_SPECIFICITY_FIELDS:
                            species_f, ancestral_f = _SIM_SPECIFICITY_FIELDS[f]
                            at[species_f] = at.get(species_f, 0) + sd.get(species_f, 0)
                            at[ancestral_f] = at.get(ancestral_f, 0) + sd.get(ancestral_f, 0)
                    at["n_simulated"] = at.get("n_simulated", 0) + n_sim
                    # Weight by this true taxon's own ELIGIBLE count, not the full
                    # n_simulated -- mean_tas/divergence are themselves scoped to
                    # eligible reads (TN reads carry a hardcoded tas=0.0/divergence=0.0
                    # that would otherwise dilute the rollup toward 0 for any taxon
                    # with a nontrivial dedup-dropped-as-TN population).
                    row_eligible = n_sim - sd.get("n_TN", 0)
                    at["_tas_weighted"] = at.get("_tas_weighted", 0.0) + sd.get("mean_tas", 0.0) * row_eligible
                    at["_div_weighted"] = at.get("_div_weighted", 0.0) + sd.get("divergence", 0.0) * row_eligible

            for atid, at in ancestor_totals.items():
                m = by_tax.setdefault(atid, _blank_metrics())
                dominant_category, dominant_count = None, 0
                for cat, field in _SIM_CATEGORY_FIELDS:
                    n = at.get(field, 0)
                    if n > dominant_count:
                        dominant_category, dominant_count = cat, n
                n_sim = at.get("n_simulated", 0)
                eligible = n_sim - at.get("n_TN", 0)
                m["simulation_category"] = dominant_category
                # Dominant fp_specificity (item 18 #1) -- only meaningful when the
                # dominant category itself is FP_moderate/FP_severe; None otherwise
                # (mirrors dominant_category's own None-for-no-data convention, not
                # a fabricated default for categories that were never FP calls).
                m["simulation_fp_specificity"] = None
                spec_fields = _SIM_SPECIFICITY_FIELDS.get(f"n_{dominant_category}")
                if spec_fields:
                    species_f, ancestral_f = spec_fields
                    n_species = at.get(species_f, 0)
                    n_ancestral = at.get(ancestral_f, 0)
                    if n_species or n_ancestral:
                        m["simulation_fp_specificity"] = "species" if n_species >= n_ancestral else "ancestral"
                m["simulation_n_simulated"] = n_sim
                m["simulation_recall"] = (
                    (eligible - at.get("n_unclassified", 0)) / eligible if eligible > 0 else 0.0
                )
                m["simulation_divergence"] = at["_div_weighted"] / eligible if eligible > 0 else 0.0
                m["simulation_mean_tas"] = at["_tas_weighted"] / eligible if eligible > 0 else 0.0
                for cat, field in _SIM_CATEGORY_FIELDS:
                    m[f"simulation_{field}"] = at.get(field, 0)

            # ── Called-here node colouring ────────────────────────────────
            # Everything above rolls each TRUE taxon's read fates up its own
            # lineage (kept: it feeds the Details panel's "reads truly from
            # this taxon" block). The node COLOUR instead reflects the
            # simulated reads that were CALLED at that node -- direct calls
            # only, graded against each read's true taxon: an exact-species
            # node is green because the simulated reads called there are
            # exact hits, and a genus/family node reports the (correct-
            # ancestor or wrong) calls that landed exactly there. TN/
            # unclassified reads have no called node and never colour
            # anything. Reads whose called taxon was removed for that sample
            # by a final taxon filter (filter_removals) are NOT counted: that
            # taxon is not displayed, so removed reads must not colour a node
            # (this basis matches the post-filter tree, not the raw scorer).
            # Details-panel numbers stay truth-based and unfiltered.
            # When no called tallies exist (older file with neither
            # simulation_called_summary nor simulation_truth) the legacy
            # truth-plurality category above is kept and flagged
            # simulation_colour_basis="truth" so the GUI can say so.
            from .simulation import (
                CALLED_PURE_THRESHOLD, _ANCESTRAL_RANKS, called_here_category,
                dominant_called_category,
            )
            for _m in by_tax.values():
                if "simulation_category" in _m:
                    _m["simulation_truth_category"] = _m["simulation_category"]
            called_pairs = self.simulation_called_pairs(exclude_filtered=True)
            if called_pairs is None:
                for _m in by_tax.values():
                    if "simulation_category" in _m:
                        _m["simulation_colour_basis"] = "truth"
            else:
                for _m in by_tax.values():
                    if "simulation_category" in _m:
                        _m["simulation_category"] = None
                        _m["simulation_fp_specificity"] = None
                        _m["simulation_colour_basis"] = "called"
                _true_lineage_cache: Dict[str, Set[str]] = {}
                node_tallies: Dict[str, Dict[str, int]] = {}
                for called, true, cat, n in called_pairs:
                    if cat == "near_TP":
                        anc = _true_lineage_cache.get(true)
                        if anc is None:
                            anc = _true_lineage_cache[true] = set(_lineage(true))
                        cat = called_here_category(cat, called != true and called in anc)
                    t = node_tallies.setdefault(called, {})
                    t[cat] = t.get(cat, 0) + n
                for called, tally in node_tallies.items():
                    m = by_tax.setdefault(called, _blank_metrics())
                    dom, share = dominant_called_category(tally)
                    m["simulation_colour_basis"] = "called"
                    m["simulation_category"] = dom
                    m["simulation_called"] = dict(tally)
                    m["simulation_called_n"] = sum(tally.values())
                    m["simulation_mixed"] = share < CALLED_PURE_THRESHOLD
                    # FP species/ancestral split is a property of the CALLED
                    # taxon's rank, so it is the same for every FP read here.
                    m["simulation_fp_specificity"] = None
                    if tally.get("FP_moderate") or tally.get("FP_severe"):
                        m["simulation_fp_specificity"] = (
                            "ancestral" if taxa.get(called, {}).get("rank") in _ANCESTRAL_RANKS
                            else "species"
                        )

        # Fetch deconvolution sensitivity per clade taxid for badge rendering
        _deconv_sens: Dict[str, str] = {}
        try:
            for row in self.con.execute(
                "SELECT clade_taxid, sensitivity FROM deconvolution_meta ORDER BY run_timestamp DESC"
            ):
                ct = str(row[0])
                if ct not in _deconv_sens:
                    _deconv_sens[ct] = str(row[1] or "unknown")
        except Exception:
            pass  # table absent in old-schema DBs

        if progress_fn:
            progress_fn(85, 100)  # building tree
        children = self.children_map()
        def node(tid: str) -> Dict[str, object]:
            tr = taxa[tid]
            kids = [c for c in children.get(tid, []) if c in taxa]
            kids.sort(key=lambda c: float(by_tax.get(c, {}).get("weighted_reads", 0) or 0), reverse=True)
            d: Dict[str, object] = {
                "taxid": tid,
                "name": tr.get("name") or tid,
                "rank": tr.get("rank") or "no rank",
                "metrics": by_tax.get(tid, _blank_metrics()),
                "flags": sorted(flags.get(tid, set())),
                "children": [node(c) for c in kids],
            }
            if tid in _deconv_sens:
                d["deconvolution_sensitivity"] = _deconv_sens[tid]
            return d
        if root not in taxa:
            root = next(iter(taxa)) if taxa else "1"
        tree = node(root)
        virtual = _build_virtual_branch(self.con, meta=meta)
        if virtual is not None:
            tree["children"].append(virtual)
        return {"root_taxid": root, "samples": samples, "tree": tree, "reads": [], "viewer_note": meta.get("viewer_note", "")}

    def reads(
        self,
        taxids: Iterable[str],
        sample: "str | Iterable[str]" = "__ALL__",
        limit: Optional[int] = 250,
        descendants: bool = True,
        ordered: bool = True,
        max_desc: int = 0,
    ) -> List[Dict[str, object]]:
        """Fetch reads assigned under *taxids*.

        Parameters
        ----------
        sample    : "__ALL__" (no filter), a single sample_id, or an iterable
                    of sample_ids to scope the query to exactly those samples
                    (SQL `sample_id IN (...)`, not fetched-then-Python-filtered).
                    Passing a specific set of samples here rather than fetching
                    "__ALL__" and filtering afterward matters when *limit* is
                    set: filtering post-fetch can silently return zero rows for
                    a real, populated sample if the global limit was consumed
                    entirely by OTHER samples' rows before the query reached
                    this one (especially likely with ordered=False, which has
                    no deterministic priority order at all).
        ordered   : sort results by posterior DESC then read_len DESC.
                    Pass False for fast unordered retrieval (no full-scan sort).
                    When False, the in-memory final sort is also skipped.
        max_desc  : cap the number of descendant taxids consulted (0 = no cap).
                    Useful when the caller only needs a representative sample and
                    the selected node has thousands of descendants (avoids huge
                    multi-chunk queries that are slow to sort on large DBs).
        """
        samples = self._collapse_full_selection(self._normalize_sample_arg(sample))

        # Route virtual-branch taxids (prefixed with __) to their own SQL logic
        taxid_list = list(taxids)
        if any(str(t).startswith("__") for t in taxid_list):
            result: List[Dict[str, object]] = []
            for vtid in taxid_list:
                result.extend(self._reads_virtual(str(vtid), samples, limit))
            if ordered:
                result.sort(key=lambda r: (-(r.get("posterior") or 0), -(r.get("read_len") or 0)))
            return result[:limit]

        wanted: Set[str] = set()
        for t in taxid_list:
            if descendants:
                desc = self.descendants(str(t), include_self=True)
                if max_desc > 0 and len(desc) > max_desc:
                    desc = set(list(desc)[:max_desc])
                wanted.update(desc)
            else:
                wanted.add(str(t))
        if not wanted:
            return []
        wanted_list = list(wanted)
        # W59: precomputed per-taxon top-500 lists -> fetch only the winning reads by rowid.  Same rows as
        # the live query except at posterior ties (see gui_cache.TopnAccumulator); any problem -> live path.
        if ordered and limit is not None and 0 < int(limit) <= 500:
            cached = self._reads_from_topn(wanted_list, samples, int(limit))
            if cached is not None:
                return cached
        # SQLite SQLITE_LIMIT_VARIABLE_NUMBER defaults to 999; chunk IN clause to stay safe.
        _CHUNK = 990
        all_rows: list = []
        for i in range(0, len(wanted_list), _CHUNK):
            chunk = wanted_list[i : i + _CHUNK]
            ph = ",".join("?" for _ in chunk)
            params: List[object] = list(chunk)
            sql = f"SELECT payload_json FROM read_assignment WHERE assigned_taxid IN ({ph})"
            sql, params = self._append_sample_clause(sql, params, samples)
            if ordered:
                sql += " ORDER BY posterior DESC, read_len DESC"
            if limit is not None:
                sql += " LIMIT ?"
                params.append(int(limit))
            with self._lock:
                rows = self.con.execute(sql, params).fetchall()
            all_rows.extend(rows)
        result = [json.loads(r["payload_json"]) for r in all_rows]
        if ordered:
            result.sort(key=lambda r: (-(r.get("posterior") or 0), -(r.get("read_len") or 0)))
        return result[:limit] if limit is not None else result

    def gui_cache_handle(self):
        """Per-file view of the precomputed GUI caches (in-file tables or the ``<file>.guicache`` sidecar)."""
        h = getattr(self, "_gc_handle", None)
        if h is None:
            from .gui_cache import CacheHandle
            h = self._gc_handle = CacheHandle(self.con, self.path)
        return h

    def _reads_from_topn(self, taxids: List[str], samples: "str | List[str]", limit: int
                         ) -> Optional[List[Dict[str, object]]]:
        """reads(ordered=True, limit<=500) answered from the ``topn`` cache, or None (use the live query)."""
        try:
            from .gui_cache import topn_reads
            with self._lock:
                h = self.gui_cache_handle()
                if not h.has("topn"):
                    return None
                rids = topn_reads(self.con, h.schema("topn"), taxids, samples, limit)
                rows: list = []
                for i in range(0, len(rids), 500):
                    part = rids[i:i + 500]
                    ph = ",".join("?" for _ in part)
                    rows.extend(self.con.execute(
                        f"SELECT rowid, payload_json FROM read_assignment WHERE rowid IN ({ph})", part).fetchall())
            if len(rows) != len(rids):
                return None          # cache points at rowids that no longer exist: ignore it
            pos = {rid: i for i, rid in enumerate(rids)}
            rows.sort(key=lambda r: pos[r[0]])
            result = [json.loads(r[1]) for r in rows]
            result.sort(key=lambda r: (-(r.get("posterior") or 0), -(r.get("read_len") or 0)))
            return result[:limit]
        except Exception:
            return None

    def _node_taxids(self, taxids: Iterable[str]) -> Optional[List[str]]:
        """The union of ``taxids`` and all their descendants (None when a virtual-branch id is among them: the
        precomputed caches only know real taxa)."""
        wanted: Set[str] = set()
        for t in taxids:
            if str(t).startswith("__"):
                return None
            wanted.update(self.descendants(str(t), include_self=True))
        return sorted(wanted)

    def damage_cache_patterns(self, taxids: Iterable[str], samples: Optional[List[str]],
                              n_pos: int, fld_min: int, fld_max: int):
        """Damage-panel groups for a node from the precomputed ``damage`` cache (exact, all reads), or None (use the
        live path: no/stale/partial cache, virtual node, other parameters, any error).  W63."""
        try:
            wanted = self._node_taxids(taxids)
            if not wanted:
                return None
            from .gui_cache import damage_patterns
            with self._lock:
                h = self.gui_cache_handle()
                if not h.has("damage"):
                    return None
                return damage_patterns(self.con, h.schema("damage"), wanted, samples, n_pos, fld_min, fld_max)
        except Exception:
            return None

    def coverage_cache_view(self, taxids: Iterable[str], samples: Optional[List[str]]):
        """Coverage-tab default view for a node from the precomputed ``coverage`` cache (exact, all reads), or None
        (use the live path).  W63."""
        try:
            wanted = self._node_taxids(taxids)
            if not wanted:
                return None
            from .gui_cache import coverage_view
            with self._lock:
                h = self.gui_cache_handle()
                if not h.has("coverage"):
                    return None
                return coverage_view(self.con, h.schema("coverage"), wanted, samples)
        except Exception:
            return None

    def annotation_provider(self):
        """W65: gene annotations for this file: the precomputed ``annotations`` table (``gui_annotations``) first, the
        GenBank cache directory second (the manual 'Fetch annotations' path).  Never touches the network."""
        p = getattr(self, "_annot_provider", None)
        if p is None:
            from .annotations_fetch import layered_provider_for
            p = self._annot_provider = layered_provider_for(self)
        return p

    def count_reads(self, taxids: Iterable[str], descendants: bool = True) -> int:
        """Reads assigned under *taxids* (+ descendants), ALL samples: an index-only COUNT on the
        ``assigned_taxid`` index, so it is cheap even on a multi-GB file (W56: used to size "Load entire node").
        An upper bound when the panel is restricted to a subset of samples."""
        wanted: Set[str] = set()
        for t in taxids:
            if descendants:
                wanted.update(self.descendants(str(t), include_self=True))
            else:
                wanted.add(str(t))
        lst = [t for t in wanted if not str(t).startswith("__")]
        total = 0
        for i in range(0, len(lst), 990):
            part = lst[i:i + 990]
            ph = ",".join("?" for _ in part)
            with self._lock:
                total += int(self.con.execute(
                    f"SELECT count(*) FROM read_assignment WHERE assigned_taxid IN ({ph})", part).fetchone()[0])
        return total

    @staticmethod
    def _normalize_sample_arg(sample: "str | Iterable[str]") -> "str | List[str]":
        """"__ALL__"/a bare sample_id string pass through unchanged; any other
        iterable (list/set/tuple of sample_ids) becomes a plain list, ready for
        an IN (...) clause. A str is itself iterable, so it must be excluded
        from the "is this a collection" check -- otherwise a single sample_id
        string would be iterated character-by-character."""
        if isinstance(sample, str):
            return sample
        return list(sample)

    @staticmethod
    def _append_sample_clause(
        sql: str, params: List[object], sample: "str | List[str]"
    ) -> Tuple[str, List[object]]:
        """Append a sample_id filter to *sql*/*params* for either a single
        sample or a list of samples (IN clause) -- shared by reads()'s main
        query and _reads_virtual()."""
        # W59 (P0-0): the sample column is wrapped in a unary plus so SQLite can NOT pick
        # idx_read_sample for it.  With `assigned_taxid IN (...) AND sample_id IN (?)` the planner chose the
        # sample index, i.e. a full-table walk in rowid order testing the taxid on every row (a 10 GB file:
        # minutes, the bottom panels "never completed").  `+sample_id` keeps the filter but makes the taxid
        # index (idx_read_taxid / idx_read_taxid_post) the access path.  Same result set.
        if isinstance(sample, list):
            if not sample:
                return sql + " AND 0", params  # explicit empty selection -> no rows, ever
            ph = ",".join("?" for _ in sample)
            return sql + f" AND +sample_id IN ({ph})", params + list(sample)
        if sample and sample != "__ALL__":
            return sql + " AND +sample_id=?", params + [sample]
        return sql, params

    def _all_sample_ids(self) -> Optional[Set[str]]:
        """Every sample id of this file as recorded at export (meta 'samples'); None when not recorded."""
        cached = getattr(self, "_all_samples_cache", False)
        if cached is not False:
            return cached
        out: Optional[Set[str]] = None
        try:
            with self._lock:
                r = self.con.execute("SELECT value FROM meta WHERE key='samples'").fetchone()
            if r:
                val = json.loads(r[0])
                if isinstance(val, list):
                    out = {str(s) for s in val}
        except Exception:
            out = None
        self._all_samples_cache = out
        return out

    def _collapse_full_selection(self, samples: "str | List[str]") -> "str | List[str]":
        """When the selection names every sample of the file, drop the sample filter altogether ("__ALL__":
        identical result set, one less predicate; W59 P0-0)."""
        if isinstance(samples, list) and samples:
            allv = self._all_sample_ids()
            if allv and set(map(str, samples)) >= allv:
                return "__ALL__"
        return samples

    def _reads_virtual(
        self, vtid: str, sample: "str | List[str]", limit: int
    ) -> List[Dict[str, object]]:
        """Fetch reads for a virtual-branch category node (taxid starts with __)."""
        _STATUS_CONDS = {
            "__no_hits__":      "assigned_taxid='0' AND status LIKE 'unclassified:no_candidate_hits%'",
            "__em_demoted__":   "assigned_taxid='0' AND status LIKE '%em_coherence_lift:unclassified'"
                                " AND status NOT LIKE '%lca_too_broad%'",
            "__lca_broad__":    "assigned_taxid='0' AND status LIKE '%lca_too_broad%'",
            "__rank_capped__":  "assigned_taxid='0' AND status LIKE '%rank_cap:unclassified%'",
            "__unclassified__": "assigned_taxid='0'",
        }
        if vtid == "__contaminants__":
            try:
                ctids = [
                    str(r["taxid"])
                    for r in self.con.execute(
                        "SELECT DISTINCT taxid FROM summary WHERE flags LIKE '%user_contaminant%'"
                    ).fetchall()
                ]
            except Exception:
                return []
            if not ctids:
                return []
            ph = ",".join("?" for _ in ctids)
            sql = f"SELECT payload_json FROM read_assignment WHERE assigned_taxid IN ({ph})"
            params: List[object] = list(ctids)
            sql, params = self._append_sample_clause(sql, params, sample)
            sql += " ORDER BY posterior DESC LIMIT ?"
            params.append(limit)
            with self._lock:
                rows = self.con.execute(sql, params).fetchall()
            return [json.loads(r["payload_json"]) for r in rows]

        cond = _STATUS_CONDS.get(vtid)
        if not cond:
            return []
        params_plain: List[object] = []
        sql = f"SELECT payload_json FROM read_assignment WHERE {cond}"
        sql, params_plain = self._append_sample_clause(sql, params_plain, sample)
        sql += " ORDER BY posterior DESC LIMIT ?"
        params_plain.append(limit)
        with self._lock:
            try:
                rows = self.con.execute(sql, params_plain).fetchall()
            except Exception:
                return []
        return [json.loads(r["payload_json"]) for r in rows]

    def coverage(self, taxids: Iterable[str], sample: str = "__ALL__", limit: int = 10000) -> Dict[str, object]:
        """Return per-reference coverage intervals for reads assigned under taxids."""
        reads = self.reads(taxids, sample=sample, limit=limit, descendants=True)
        subjects: Dict[str, Dict[str, object]] = {}
        for r in reads:
            sid = r.get("best_subject_id") or ""
            if not sid or not r.get("best_sstart") or not r.get("best_send"):
                continue
            if sid not in subjects:
                subjects[sid] = {
                    "subject_id": sid,
                    "name": r.get("best_hit_name") or r.get("best_subject_name") or sid,
                    "slen": r.get("best_slen") or 0,
                    "intervals": [],
                }
            subjects[sid]["intervals"].append({
                "a": int(min(r["best_sstart"], r["best_send"])),
                "b": int(max(r["best_sstart"], r["best_send"])),
                "posterior": float(r.get("posterior") or 0),
                "read_id": r.get("read_id") or "",
            })
        # Sort by interval count descending. "subjects" is capped to the top 10
        # for track rendering; "all_subjects" keeps the full set so callers can
        # compute a coverage score that isn't skewed by dropping low-read-count
        # references the busiest 10 subjects don't represent.
        sorted_subs = sorted(subjects.values(), key=lambda x: len(x["intervals"]), reverse=True)
        return {"subjects": sorted_subs[:10], "all_subjects": sorted_subs, "total_reads": len(reads)}

    def damage_pattern(self, taxids: Iterable[str], sample: str = "__ALL__", n_pos: int = 15, limit: int = 10000) -> Dict[str, object]:
        """Compute per-position C→T (5') and G→A (3') damage rates across reads.

        Reads the qseq/sseq fields stored in each read's hits (alignment_evidence_json)
        and accumulates per-position substitution rates for mapDamage-style visualisation.
        Returns 0-rate arrays when no qseq/sseq data is available (e.g. cap40 BLAST).
        """
        reads = self.reads(taxids, sample=sample, limit=limit, descendants=True)
        alignments = []
        for r in reads:
            # Use damage_ct_5p/ga_3p from the top-level read fields first;
            # extract qseq/sseq from stored hits for per-position computation.
            # Prefer qseq_ext/sseq_ext (RELIC-LCA holistic-fix, Cluster 3 soft-clip
            # recovery) when present -- these are the recovered/extended alignment
            # columns and give an un-censored terminal-position damage curve; older
            # .fillet files (or any hit recovery didn't extend) simply lack the _ext
            # keys and fall back to the original aligned-only qseq/sseq unchanged.
            for hit in r.get("hits") or []:
                qseq = hit.get("qseq_ext") or hit.get("qseq") or ""
                sseq = hit.get("sseq_ext") or hit.get("sseq") or ""
                if qseq and sseq:
                    alignments.append((qseq, sseq))
                    break  # use best hit only (hits ordered by bitscore)
        pattern = compute_damage_pattern(alignments, n_pos=n_pos)
        pattern["total_reads"] = len(reads)
        return pattern

    def extract(self, taxids: Iterable[str], sample: str = "__ALL__", fmt: str = "fasta", limit: int = 100000) -> tuple[str, str]:
        reads = self.reads(taxids, sample=sample, limit=limit, descendants=True)
        if fmt == "tsv":
            lines = ["sample_id\tread_id\tassigned_taxid\tassigned_name\tposterior\tread_sequence"]
            for r in reads:
                seq = str(r.get("read_sequence") or "")
                lines.append("\t".join([str(r.get("sample_id","")), str(r.get("read_id","")), str(r.get("assigned_taxid","")), str(r.get("assigned_name","")), str(r.get("posterior",0)), seq]))
            return "text/tab-separated-values", "\n".join(lines) + "\n"
        lines = []
        for r in reads:
            seq = str(r.get("read_sequence") or "")
            if not seq:
                continue
            header = f">{r.get('sample_id','')}|{r.get('read_id','')}|taxid={r.get('assigned_taxid','')}|posterior={float(r.get('posterior') or 0):.4f}"
            lines.append(header)
            lines.append(seq)
        return "text/plain", "\n".join(lines) + ("\n" if lines else "")


def merge_viewer_dbs(
    input_paths: List[str | Path],
    output_path: str | Path,
    select_samples: List[str] = None,
    exclude_samples: List[str] = None,
    zip_container: bool = False,
) -> Dict[str, object]:
    """Merge two or more Fillet viewer SQLite databases into a single output database.

    Each source database contributes its own samples. If the same sample_id appears
    in more than one source the first occurrence wins (later ones are skipped and
    reported in the returned ``conflicts`` list).

    Args:
        zip_container: If True, write the merged output as a zip .fillet container.

    Raises ValueError, before anything is deleted, if *output_path* is one of
    the inputs (same file by path, symlink or hardlink).

    Returns a dict: ``{"samples": [...], "conflicts": [...], "n_sources": N}``
    """
    output_path = Path(output_path)
    # The existing output is unlinked before any input is read, so an output
    # that is also an input would be destroyed. Every caller (CLI, GUI save,
    # batch) relies on this check living here rather than in each of them.
    _out_resolved = output_path.resolve()
    for p in input_paths:
        p = Path(p)
        same = p.resolve() == _out_resolved
        if not same and output_path.exists() and p.exists():
            try:
                same = os.path.samefile(p, output_path)
            except OSError:
                same = False
        if same:
            raise ValueError(
                f"The merge output {output_path} is the same file as input {p}; writing it "
                f"would destroy that input. Choose a different output path."
            )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.exists():
        output_path.unlink()

    # Resolve any zip-format input paths to their underlying SQLite databases.
    _zip_cleanups: List[Callable[[], None]] = []
    resolved_input_paths: List[Path] = []
    for p in input_paths:
        if _detect_fillet_fmt(p) == "zip":
            tmp_path, cleanup = _extract_db_from_zip(p)
            resolved_input_paths.append(Path(tmp_path))
            _zip_cleanups.append(cleanup)
        else:
            resolved_input_paths.append(Path(p))
    input_paths = resolved_input_paths  # shadow with resolved list

    out_con = sqlite3.connect(str(output_path))
    out_cur = out_con.cursor()
    out_cur.executescript(
        """
        PRAGMA journal_mode=DELETE;
        CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
        CREATE TABLE taxon(
            taxid TEXT PRIMARY KEY,
            parent_taxid TEXT,
            name TEXT,
            rank TEXT
        );
        CREATE INDEX idx_taxon_parent ON taxon(parent_taxid);
        CREATE TABLE summary(
            taxid TEXT,
            sample_id TEXT,
            metrics_json TEXT NOT NULL,
            flags TEXT DEFAULT '',
            PRIMARY KEY(taxid, sample_id)
        );
        CREATE INDEX idx_summary_taxid ON summary(taxid);
        CREATE INDEX idx_summary_sample ON summary(sample_id);
        CREATE TABLE read_assignment(
            read_key TEXT PRIMARY KEY,
            read_id TEXT,
            sample_id TEXT,
            assigned_taxid TEXT,
            assigned_name TEXT,
            assigned_rank TEXT,
            posterior REAL,
            entropy REAL,
            status TEXT,
            reason TEXT,
            read_len INTEGER,
            read_sequence TEXT,
            payload_json TEXT NOT NULL,
            best_subject_id TEXT
        );
        CREATE INDEX idx_read_taxid ON read_assignment(assigned_taxid);
        CREATE INDEX idx_read_sample ON read_assignment(sample_id);
        CREATE INDEX idx_read_id ON read_assignment(read_id);
        CREATE INDEX idx_read_taxid_post ON read_assignment(assigned_taxid, posterior DESC);
        CREATE INDEX idx_read_best_subject ON read_assignment(best_subject_id);
        CREATE TABLE deconvolution(
            clade_taxid TEXT,
            sample_id TEXT,
            species_taxid TEXT,
            species_name TEXT,
            proportion_mean REAL,
            proportion_ci_low REAL,
            proportion_ci_high REAL,
            bayes_factor REAL,
            supporting_reads INTEGER,
            prior_evidence TEXT,
            ref_bases_in_db INTEGER DEFAULT 0,
            sensitivity TEXT DEFAULT 'unknown',
            length_normalized INTEGER DEFAULT 0,
            PRIMARY KEY(clade_taxid, sample_id, species_taxid)
        );
        CREATE INDEX idx_deconv_clade ON deconvolution(clade_taxid);
        CREATE TABLE deconvolution_meta(
            clade_taxid TEXT,
            sample_id TEXT,
            sensitivity TEXT,
            length_normalized INTEGER DEFAULT 0,
            n_reads_total INTEGER DEFAULT 0,
            n_species_tested INTEGER DEFAULT 0,
            converged INTEGER DEFAULT 0,
            run_timestamp TEXT,
            PRIMARY KEY(clade_taxid, sample_id)
        );
        CREATE TABLE dark_taxon(
            taxid TEXT PRIMARY KEY,
            reason TEXT NOT NULL,
            chunk_id TEXT
        );
        """
    )

    all_samples: List[str] = []
    seen_samples: Set[str] = set()
    conflicts: List[str] = []
    root_taxid = "1"

    # Cache virtual branch counts the same way write_viewer_sqlite() does, so
    # a merged .fltcomp doesn't always fall back to the slow SQL-COUNT path
    # (itself skipped entirely on databases >500MB, silently losing the
    # "Unclassified & Excluded" branch there). Only safe to sum a source's
    # own cached count when we're taking ALL of that source's samples with
    # no conflicts -- a partial select_samples/exclude_samples filter or a
    # duplicate sample_id (INSERT OR IGNORE silently drops its rows) would
    # make a naive sum wrong, so those cases just skip the cache instead
    # (falls back to today's SQL-scan behavior, never a wrong number).
    _vbc_keys = ("no_hits", "em_demoted", "lca_broad", "rank_capped")
    _merged_vbc: Dict[str, int] = {k: 0 for k in _vbc_keys}
    _merged_vbc_by_sample: Dict[str, Dict[str, int]] = {}
    _vbc_has_by_sample = True
    _vbc_safe = True

    for i, src_path in enumerate(input_paths):
        src_con = sqlite3.connect(str(Path(src_path)))
        meta = dict(src_con.execute("SELECT key, value FROM meta").fetchall())
        src_samples: List[str] = json.loads(meta.get("samples", "[]"))
        _src_samples_full = set(src_samples)

        if i == 0:
            root_taxid = meta.get("root_taxid", "1")

        # Apply sample filters before registering samples from this source
        if select_samples:
            src_samples = [s for s in src_samples if s in select_samples]
        if exclude_samples:
            src_samples = [s for s in src_samples if s not in exclude_samples]

        _registered_here: List[str] = []
        for sid in src_samples:
            if sid not in seen_samples:
                all_samples.append(sid)
                seen_samples.add(sid)
                _registered_here.append(sid)
            else:
                conflicts.append(sid)

        # The set of sample IDs that passed the filter for this source DB
        active_samples: Set[str] = set(src_samples)

        # A source with per-sample cached counts can be summed exactly for the
        # samples actually taken from it (filters and first-wins conflicts
        # included); an older source with totals only is safe to add just
        # when all of its samples are taken.
        try:
            _src_vbc = json.loads(meta.get("virtual_branch_counts") or "null")
        except Exception:
            _src_vbc = None
        _src_by_sample = _src_vbc.get("by_sample") if isinstance(_src_vbc, dict) else None
        if _vbc_safe and isinstance(_src_by_sample, dict):
            try:
                for sid in _registered_here:
                    _per = _src_by_sample.get(sid) or {}
                    _merged_vbc_by_sample[sid] = {k: int(_per.get(k, 0)) for k in _vbc_keys}
                    for k in _vbc_keys:
                        _merged_vbc[k] += _merged_vbc_by_sample[sid][k]
            except Exception:
                _vbc_safe = False
        else:
            _vbc_has_by_sample = False
            if active_samples != _src_samples_full or len(_registered_here) != len(src_samples):
                _vbc_safe = False  # partial filter -- source's cached total no longer applies
            if _vbc_safe:
                if isinstance(_src_vbc, dict):
                    try:
                        for k in _vbc_keys:
                            _merged_vbc[k] += int(_src_vbc.get(k, 0))
                    except Exception:
                        _vbc_safe = False
                else:
                    _vbc_safe = False  # older source file, no cache to sum

        # A sample already taken from an earlier source is skipped here
        # entirely (first occurrence wins, as documented), not just for the
        # summary/key-colliding rows -- otherwise its reads from both sources
        # would sit side by side in read_assignment while the summary and the
        # cached counts describe only the first.
        active_samples = set(_registered_here)

        # taxon — INSERT OR IGNORE so the first DB's taxonomy wins for conflicts
        out_cur.executemany(
            "INSERT OR IGNORE INTO taxon(taxid, parent_taxid, name, rank) VALUES(?,?,?,?)",
            src_con.execute("SELECT taxid, parent_taxid, name, rank FROM taxon").fetchall(),
        )

        # summary — keyed by (taxid, sample_id); only copy rows for active samples
        rows = [
            r for r in src_con.execute(
                "SELECT taxid, sample_id, metrics_json, flags FROM summary"
            ).fetchall()
            if r[1] in active_samples
        ]
        out_cur.executemany(
            "INSERT OR IGNORE INTO summary(taxid, sample_id, metrics_json, flags) VALUES(?,?,?,?)",
            rows,
        )

        # read_assignment — keyed by read_key = sample_id:read_id; only copy active samples.
        # best_subject_id (SCHEMA_VERSION 7+) may not exist in an older source DB's
        # read_assignment table -- same optional-column idiom used for the
        # deconvolution table below; a source predating it just contributes NULL,
        # which _load_primary_accessions() already treats as "no data for this row".
        _src_read_cols = {
            r[1] for r in src_con.execute("PRAGMA table_info(read_assignment)").fetchall()
        }
        _best_subj_sel = "best_subject_id" if "best_subject_id" in _src_read_cols else "NULL"
        rows = [
            r for r in src_con.execute(
                f"""SELECT read_key, read_id, sample_id, assigned_taxid, assigned_name,
                   assigned_rank, posterior, entropy, status, reason,
                   read_len, read_sequence, payload_json, {_best_subj_sel}
                   FROM read_assignment"""
            ).fetchall()
            if r[2] in active_samples  # r[2] = sample_id column
        ]
        out_cur.executemany(
            """INSERT OR IGNORE INTO read_assignment(
                read_key, read_id, sample_id, assigned_taxid, assigned_name,
                assigned_rank, posterior, entropy, status, reason,
                read_len, read_sequence, payload_json, best_subject_id
            ) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
            rows,
        )

        # deconvolution — only copy rows for active samples (if table exists in source)
        src_tables = {r[0] for r in src_con.execute(
            "SELECT name FROM sqlite_master WHERE type='table'"
        ).fetchall()}
        if "deconvolution" in src_tables:
            # Detect which optional columns exist in the source DB to handle old-schema DBs
            _src_deconv_cols = {
                r[1] for r in src_con.execute("PRAGMA table_info(deconvolution)").fetchall()
            }
            _ref_b_sel = "ref_bases_in_db" if "ref_bases_in_db" in _src_deconv_cols else "0"
            _sens_sel = "sensitivity" if "sensitivity" in _src_deconv_cols else "'unknown'"
            _lnorm_sel = "length_normalized" if "length_normalized" in _src_deconv_cols else "0"
            deconv_rows = [
                r for r in src_con.execute(
                    f"""SELECT clade_taxid, sample_id, species_taxid, species_name,
                       proportion_mean, proportion_ci_low, proportion_ci_high,
                       bayes_factor, supporting_reads, prior_evidence,
                       {_ref_b_sel}, {_sens_sel}, {_lnorm_sel}
                       FROM deconvolution"""
                ).fetchall()
                if r[1] in active_samples
            ]
            if deconv_rows:
                out_cur.executemany(
                    """INSERT OR IGNORE INTO deconvolution(
                        clade_taxid, sample_id, species_taxid, species_name,
                        proportion_mean, proportion_ci_low, proportion_ci_high,
                        bayes_factor, supporting_reads, prior_evidence,
                        ref_bases_in_db, sensitivity, length_normalized
                    ) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                    deconv_rows,
                )

        if "deconvolution_meta" in src_tables:
            meta_rows = [
                r for r in src_con.execute(
                    """SELECT clade_taxid, sample_id, sensitivity, length_normalized,
                       n_reads_total, n_species_tested, converged, run_timestamp
                       FROM deconvolution_meta"""
                ).fetchall()
                if r[1] in active_samples
            ]
            if meta_rows:
                out_cur.executemany(
                    """INSERT OR IGNORE INTO deconvolution_meta(
                        clade_taxid, sample_id, sensitivity, length_normalized,
                        n_reads_total, n_species_tested, converged, run_timestamp
                    ) VALUES(?,?,?,?,?,?,?,?)""",
                    meta_rows,
                )

        # dark_taxon — INSERT OR IGNORE (first source wins for duplicate taxids)
        if "dark_taxon" in src_tables:
            dark_rows = src_con.execute(
                "SELECT taxid, reason, chunk_id FROM dark_taxon"
            ).fetchall()
            if dark_rows:
                out_cur.executemany(
                    "INSERT OR IGNORE INTO dark_taxon(taxid, reason, chunk_id) VALUES(?,?,?)",
                    dark_rows,
                )

        src_con.close()

    _meta_inserts = [
        ("schema_version", str(SCHEMA_VERSION)),
        ("created_at", time.strftime("%Y-%m-%d %H:%M:%S")),
        ("root_taxid", root_taxid),
        ("samples", json.dumps(all_samples)),
        ("viewer_note", f"Merged from {len(input_paths)} databases."),
        ("merged_sources", json.dumps([str(p) for p in input_paths])),
    ]
    if _vbc_safe:
        _vbc_out: Dict[str, object] = dict(_merged_vbc)
        if _vbc_has_by_sample:
            _vbc_out["by_sample"] = _merged_vbc_by_sample
        _meta_inserts.append(("virtual_branch_counts", json.dumps(_vbc_out)))
    out_cur.executemany(
        "INSERT INTO meta(key, value) VALUES(?,?)",
        _meta_inserts,
    )
    out_con.commit()
    out_con.close()

    # Clean up any zip-extracted temp databases
    for _cleanup in _zip_cleanups:
        _cleanup()

    if zip_container:
        tmp_sqlite = str(output_path) + ".pre_zip"
        os.rename(str(output_path), tmp_sqlite)
        try:
            _wrap_sqlite_in_zip(tmp_sqlite, output_path)
        finally:
            try:
                os.unlink(tmp_sqlite)
            except OSError:
                pass

    return {"samples": all_samples, "conflicts": conflicts, "n_sources": len(input_paths)}


def update_deconvolution_in_sqlite(
    db_path: str | Path,
    deconvolution_rows: List[Dict],
) -> int:
    """Insert or replace deconvolution rows in an existing viewer SQLite database.

    Returns the number of rows written.
    """
    import sqlite3 as _sqlite3
    con = _sqlite3.connect(str(db_path))
    try:
        cur = con.cursor()
        # Ensure the table exists (older DBs may not have it)
        cur.execute(
            """CREATE TABLE IF NOT EXISTS deconvolution(
                clade_taxid TEXT,
                sample_id TEXT,
                species_taxid TEXT,
                species_name TEXT,
                proportion_mean REAL,
                proportion_ci_low REAL,
                proportion_ci_high REAL,
                bayes_factor REAL,
                supporting_reads INTEGER,
                prior_evidence TEXT,
                ref_bases_in_db INTEGER DEFAULT 0,
                sensitivity TEXT DEFAULT 'unknown',
                length_normalized INTEGER DEFAULT 0,
                PRIMARY KEY(clade_taxid, sample_id, species_taxid)
            )"""
        )
        # Add new columns to older DBs that may lack them (idempotent)
        for _col, _typedef in [
            ("ref_bases_in_db", "INTEGER DEFAULT 0"),
            ("sensitivity", "TEXT DEFAULT 'unknown'"),
            ("length_normalized", "INTEGER DEFAULT 0"),
        ]:
            try:
                cur.execute(f"ALTER TABLE deconvolution ADD COLUMN {_col} {_typedef}")
            except Exception:
                pass  # column already exists

        cur.execute(
            """CREATE TABLE IF NOT EXISTS deconvolution_meta(
                clade_taxid TEXT,
                sample_id TEXT,
                sensitivity TEXT,
                length_normalized INTEGER DEFAULT 0,
                n_reads_total INTEGER DEFAULT 0,
                n_species_tested INTEGER DEFAULT 0,
                converged INTEGER DEFAULT 0,
                run_timestamp TEXT,
                PRIMARY KEY(clade_taxid, sample_id)
            )"""
        )
        import time as _time
        _ts = _time.strftime("%Y-%m-%d %H:%M:%S")

        cur.executemany(
            """INSERT OR REPLACE INTO deconvolution
            (clade_taxid, sample_id, species_taxid, species_name,
             proportion_mean, proportion_ci_low, proportion_ci_high,
             bayes_factor, supporting_reads, prior_evidence,
             ref_bases_in_db, sensitivity, length_normalized)
            VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)""",
            [
                (
                    r.get("clade_taxid", ""),
                    r.get("sample_id", ""),
                    r.get("species_taxid", ""),
                    r.get("species_name", ""),
                    float(r.get("proportion_mean", 0.0)),
                    float(r.get("proportion_ci_low", 0.0)),
                    float(r.get("proportion_ci_high", 0.0)),
                    float(r.get("bayes_factor", 1.0)),
                    int(r.get("supporting_reads", 0)),
                    str(r.get("prior_evidence", "")),
                    int(r.get("ref_bases_in_db", 0)),
                    str(r.get("sensitivity", "unknown")),
                    int(bool(r.get("length_normalized", False))),
                )
                for r in deconvolution_rows
            ],
        )

        # Upsert per-clade metadata (one row per clade×sample, latest run wins)
        _meta_by_clade: Dict[Tuple[str, str], Dict] = {}
        for r in deconvolution_rows:
            key = (r.get("clade_taxid", ""), r.get("sample_id", ""))
            if key not in _meta_by_clade:
                _meta_by_clade[key] = {
                    "n_reads_total": 0,
                    "n_species_tested": 0,
                    "converged": 1,
                    "sensitivity": r.get("sensitivity", "unknown"),
                    "length_normalized": int(bool(r.get("length_normalized", False))),
                }
            _meta_by_clade[key]["n_species_tested"] += 1

        cur.executemany(
            """INSERT OR REPLACE INTO deconvolution_meta
            (clade_taxid, sample_id, sensitivity, length_normalized,
             n_reads_total, n_species_tested, converged, run_timestamp)
            VALUES(?,?,?,?,?,?,?,?)""",
            [
                (
                    ct, sid,
                    v["sensitivity"],
                    v["length_normalized"],
                    v["n_reads_total"],
                    v["n_species_tested"],
                    v["converged"],
                    _ts,
                )
                for (ct, sid), v in _meta_by_clade.items()
            ],
        )

        con.commit()
        return len(deconvolution_rows)
    finally:
        con.close()


def write_pipeline_params(
    db_path: str | Path,
    stage: str,
    params: Dict[str, object],
) -> None:
    """Upsert pipeline parameters for a given stage into the pipeline_params table.

    ``params`` should be a flat dict of param_key → any JSON-serialisable value.
    """
    con = sqlite3.connect(str(db_path))
    try:
        con.execute(
            "CREATE TABLE IF NOT EXISTS pipeline_params("
            "stage TEXT NOT NULL, param_key TEXT NOT NULL, param_value TEXT, "
            "PRIMARY KEY(stage, param_key))"
        )
        rows = [(stage, str(k), json.dumps(v) if not isinstance(v, str) else v)
                for k, v in params.items()]
        con.executemany(
            "INSERT OR REPLACE INTO pipeline_params(stage, param_key, param_value) VALUES(?,?,?)",
            rows,
        )
        con.commit()
    finally:
        con.close()


def write_read_fate_summary(
    db_path: str | Path,
    per_sample_counts: "Dict[str, Dict[str, int]]",
) -> None:
    """Upsert per-sample read fate counts into the read_fate_summary table.

    per_sample_counts: {sample_id: {fate_key: count}}
    Fate keys match fillet.read_fate.FATE_LABELS keys.
    """

    # Stage mapping: fate_key → stage name for grouping in the table
    _FATE_STAGE: Dict[str, str] = {
        "input": "preprocessing", "dropped_dedup": "preprocessing",
        "dropped_adapter": "preprocessing", "dropped_short": "preprocessing",
        "dropped_quality": "preprocessing", "passed_preprocessing": "preprocessing",
        "screen_taxa_found": "screening", "screen_no_hit_pct": "screening",
        "with_alignments": "alignment", "no_alignments": "alignment",
        "assigned": "classification", "unclassified_no_hits": "classification",
        "unclassified_em_demoted": "classification", "unclassified_lca_broad": "classification",
        "unclassified_rank_capped": "classification", "unclassified_other": "classification",
        "contamination_flagged": "classification",
    }

    rows = []
    for sid, fate_counts in per_sample_counts.items():
        for fate, count in fate_counts.items():
            stage = _FATE_STAGE.get(fate, "other")
            rows.append((sid, stage, fate, int(count)))

    if not rows:
        return

    con = sqlite3.connect(str(db_path))
    try:
        con.execute(
            "CREATE TABLE IF NOT EXISTS read_fate_summary("
            "sample_id TEXT NOT NULL, stage TEXT NOT NULL, fate TEXT NOT NULL, "
            "count INTEGER NOT NULL DEFAULT 0, PRIMARY KEY(sample_id, stage, fate))"
        )
        con.executemany(
            "INSERT OR REPLACE INTO read_fate_summary(sample_id, stage, fate, count) VALUES(?,?,?,?)",
            rows,
        )
        con.commit()
    finally:
        con.close()


def write_read_stage_reconciliation(
    db_path: str | Path,
    per_sample_reconciliation: "Dict[str, Dict[str, object]]",
) -> None:
    """Upsert the per-sample read-stage reconciliation invariant.

    per_sample_reconciliation: {sample_id: reconcile_counts()-shaped dict},
    i.e. n_raw/n_after_trim/n_after_adapter/n_after_dedup/n_in_maf/
    n_assignment_rows/n_unaligned/balances (see fillet.read_fate.reconcile_counts).
    ``balances`` is stored as 0/1; any of the integer fields may be NULL when
    the caller could not compute them (e.g. n_in_maf on a very large MAF).
    """
    rows = []
    for sid, rec in per_sample_reconciliation.items():
        balances = rec.get("balances")
        rows.append((
            sid,
            rec.get("n_raw"),
            rec.get("n_after_trim"),
            rec.get("n_after_adapter"),
            rec.get("n_after_dedup"),
            rec.get("n_in_maf"),
            rec.get("n_assignment_rows"),
            rec.get("n_unaligned"),
            None if balances is None else int(bool(balances)),
        ))

    if not rows:
        return

    con = sqlite3.connect(str(db_path))
    try:
        con.execute(
            "CREATE TABLE IF NOT EXISTS read_stage_reconciliation("
            "sample_id TEXT NOT NULL PRIMARY KEY, n_raw INTEGER, n_after_trim INTEGER, "
            "n_after_adapter INTEGER, n_after_dedup INTEGER, n_in_maf INTEGER, "
            "n_assignment_rows INTEGER, n_unaligned INTEGER, balances INTEGER)"
        )
        con.executemany(
            "INSERT OR REPLACE INTO read_stage_reconciliation(sample_id, n_raw, "
            "n_after_trim, n_after_adapter, n_after_dedup, n_in_maf, "
            "n_assignment_rows, n_unaligned, balances) VALUES(?,?,?,?,?,?,?,?,?)",
            rows,
        )
        con.commit()
    finally:
        con.close()


def write_read_ledger_manifest(
    db_path: str | Path,
    sample_id: str,
    manifest: "Dict[str, object]",
) -> None:
    """Store a per-sample read-fate ledger manifest (tier, row count,
    sha256, reconciliation) in the .fillet SQLite database -- read-fate
    ledger plan Phase 5. The full manifest is also kept as JSON for any
    field this table's own columns don't surface directly (e.g. the
    reconciliation sub-dict, or a future field added to ledger_manifest()
    without a matching schema migration here)."""
    con = sqlite3.connect(str(db_path))
    try:
        con.execute(
            "CREATE TABLE IF NOT EXISTS read_ledger_manifest("
            "sample_id TEXT NOT NULL PRIMARY KEY, ledger_path TEXT, tier TEXT, "
            "n_rows INTEGER, sha256 TEXT, manifest_json TEXT NOT NULL)"
        )
        con.execute(
            "INSERT OR REPLACE INTO read_ledger_manifest"
            "(sample_id, ledger_path, tier, n_rows, sha256, manifest_json) VALUES(?,?,?,?,?,?)",
            (
                sample_id,
                str(manifest.get("ledger_path", "")),
                str(manifest.get("tier", "")),
                int(manifest.get("n_rows", 0) or 0),
                str(manifest.get("sha256", "")),
                json.dumps(manifest, default=str),
            ),
        )
        con.commit()
    finally:
        con.close()


def write_read_ledger(
    db_path: str | Path,
    sample_id: str,
    ledger_path: str | Path,
    tier: str = "compact",
    batch_size: int = 10000,
) -> int:
    """Load an already-written ledger file back into a read_ledger table in
    the .fillet SQLite database (``--read-ledger-in-db``), for GUI random-
    access drill-down. Streams the file in batches rather than loading it
    all into memory -- reads the file the caller already wrote with
    read_ledger.write_ledger() rather than re-materializing
    build_ledger()'s generator a second time. Returns the row count
    inserted. Idempotent: replaces any existing rows for *sample_id*.
    """
    from .read_ledger import LEDGER_COMPACT_FIELDS, LEDGER_FULL_FIELDS

    ledger_path = Path(ledger_path)
    # LEDGER_COMPACT_FIELDS/LEDGER_FULL_FIELDS already include "sample_id"
    # (plan Part 2.4's Identity block) -- used directly as the table's own
    # sample_id column rather than adding a second, redundant one.
    field_list = list(LEDGER_FULL_FIELDS if tier == "full" else LEDGER_COMPACT_FIELDS)
    is_gz = ledger_path.suffix == ".gz"
    delimiter = "\t" if ".tsv" in ledger_path.suffixes else ","

    con = sqlite3.connect(str(db_path))
    n = 0
    try:
        cols_sql = ", ".join(f'"{c}" TEXT' for c in field_list)
        con.execute(f"CREATE TABLE IF NOT EXISTS read_ledger({cols_sql})")
        con.execute(
            "CREATE INDEX IF NOT EXISTS idx_read_ledger_sample ON read_ledger(sample_id)"
        )
        con.execute(
            "CREATE INDEX IF NOT EXISTS idx_read_ledger_read_id ON read_ledger(read_id)"
        )
        con.execute("DELETE FROM read_ledger WHERE sample_id=?", (sample_id,))
        col_list_sql = ", ".join(f'"{c}"' for c in field_list)
        placeholders = ", ".join("?" for _ in field_list)
        insert_sql = f"INSERT INTO read_ledger({col_list_sql}) VALUES({placeholders})"

        opener = gzip.open(ledger_path, "rt", encoding="utf-8", newline="") if is_gz \
            else open(ledger_path, "r", encoding="utf-8", newline="")
        batch: List[tuple] = []
        with opener as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            for row in reader:
                batch.append(tuple(row.get(c, "") for c in field_list))
                n += 1
                if len(batch) >= batch_size:
                    con.executemany(insert_sql, batch)
                    batch = []
            if batch:
                con.executemany(insert_sql, batch)
        con.commit()
    finally:
        con.close()
    return n


def write_filter_removals(
    db_path: str | Path,
    rows: "List[Dict[str, str]]",
) -> None:
    """Store which hard taxon-level filter removed each (sample_id, taxid) row.

    rows: list of {"sample_id": ..., "taxid": ..., "filter_name": ...}, as
    produced by relic_lca.summarize_assignments()'s filter_removal_log.

    Enables read_fate.lookup_read_fate() to explain why a read's assigned
    taxon no longer appears in taxon_summary/the viewer, instead of that
    read silently vanishing from any fate accounting (see feature_read_fate
    memory for the gap this closes).
    """
    if not rows:
        return
    con = sqlite3.connect(str(db_path))
    try:
        con.execute(
            "CREATE TABLE IF NOT EXISTS filter_removals("
            "sample_id TEXT NOT NULL, taxid TEXT NOT NULL, filter_name TEXT NOT NULL, "
            "PRIMARY KEY(sample_id, taxid))"
        )
        con.executemany(
            "INSERT OR REPLACE INTO filter_removals(sample_id, taxid, filter_name) VALUES(?,?,?)",
            [(r["sample_id"], r["taxid"], r["filter_name"]) for r in rows],
        )
        con.commit()
    finally:
        con.close()


def write_plausibility_audit(
    db_path: str | Path,
    rows: "List[Dict[str, Any]]",
) -> None:
    """Store the full ecological-plausibility audit trail: one row per taxon
    whose organelle_gap_flag/eco_implausibility_flag fired, as produced by
    relic_lca.summarize_assignments()'s plausibility_audit_log parameter --
    regardless of whether the corresponding enable_* gate actually multiplied
    composite_authenticity, and regardless of whether the taxon survives any
    later hard filter.

    rows: list of {"sample_id", "taxid", "name", "plausibility_category",
    "weight", "composite_before", "composite_after", "suppressed"}.

    Distinct from filter_removals (which only represents hard removals, one
    filter_name per taxon) -- a flagged-but-surviving, merely-downweighted
    taxon logs nothing there today. This table is the "full record of what
    was penalized" so a user can inspect it even when the taxon still
    appears in reported output.
    """
    if not rows:
        return
    con = sqlite3.connect(str(db_path))
    try:
        con.execute(
            "CREATE TABLE IF NOT EXISTS plausibility_audit("
            "sample_id TEXT NOT NULL, taxid TEXT NOT NULL, name TEXT, "
            "plausibility_category TEXT, weight REAL, "
            "composite_before REAL, composite_after REAL, suppressed INTEGER, "
            "PRIMARY KEY(sample_id, taxid))"
        )
        con.executemany(
            "INSERT OR REPLACE INTO plausibility_audit("
            "sample_id, taxid, name, plausibility_category, weight, "
            "composite_before, composite_after, suppressed) VALUES(?,?,?,?,?,?,?,?)",
            [
                (
                    r["sample_id"], r["taxid"], r.get("name", ""),
                    r.get("plausibility_category", ""), r.get("weight"),
                    r.get("composite_before"), r.get("composite_after"),
                    1 if r.get("suppressed") else 0,
                )
                for r in rows
            ],
        )
        con.commit()
    finally:
        con.close()


def read_plausibility_audit(
    db_path: str | Path,
    sample_id: Optional[str] = None,
) -> "List[Dict[str, Any]]":
    """Read the plausibility_audit table written by write_plausibility_audit().

    Returns a list of {"sample_id", "taxid", "name", "plausibility_category",
    "weight", "composite_before", "composite_after", "suppressed"} dicts
    (suppressed as a real bool, not the raw SQLite 0/1). Returns an empty list
    if the table doesn't exist (older .fillet files, or a run where neither
    gap-flag ever fired) -- not an error, matching read_fate_from_sqlite's
    graceful-degradation style for optional/newer tables.
    """
    db_path = Path(db_path)
    if not db_path.exists():
        raise FileNotFoundError(f"Database not found: {db_path}")
    # Percent-encode the path before embedding it in a sqlite3 URI (same pattern as
    # ViewerDB.__init__) -- a raw, unescaped path containing "#" or "?" is silently
    # truncated/misparsed by SQLite's URI filename parser (those are the URI
    # fragment/query delimiters), which can open the wrong file entirely instead of
    # raising a clear error.
    _uri = "file:" + urllib.parse.quote(str(db_path), safe="/:@") + "?mode=ro"
    con = sqlite3.connect(_uri, uri=True)
    con.row_factory = sqlite3.Row
    try:
        exists = con.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='plausibility_audit'"
        ).fetchone()
        if not exists:
            return []
        query = (
            "SELECT sample_id, taxid, name, plausibility_category, weight, "
            "composite_before, composite_after, suppressed FROM plausibility_audit"
        )
        params: tuple = ()
        if sample_id:
            query += " WHERE sample_id = ?"
            params = (sample_id,)
        query += " ORDER BY sample_id, composite_before ASC"
        rows = con.execute(query, params).fetchall()
        return [
            {
                "sample_id": r["sample_id"],
                "taxid": r["taxid"],
                "name": r["name"],
                "plausibility_category": r["plausibility_category"],
                "weight": r["weight"],
                "composite_before": r["composite_before"],
                "composite_after": r["composite_after"],
                "suppressed": bool(r["suppressed"]),
            }
            for r in rows
        ]
    finally:
        con.close()


def diff_pipeline_params(db_paths: List[str | Path]) -> Dict[str, Dict[str, str]]:
    """Compare pipeline_params across multiple .fillet databases.

    Returns a dict of ``{param_key: {sample_id: value}}`` for all params that
    differ across the input databases.  Identical params are excluded.
    """
    all_params: Dict[str, Dict[str, str]] = {}  # param_key → {sample_id: value}
    for db_path in db_paths:
        try:
            con = sqlite3.connect(str(db_path))
            # Derive sample_id from meta table
            meta = dict(con.execute("SELECT key,value FROM meta").fetchall())
            samples = json.loads(meta.get("samples", "[]"))
            sample_id = samples[0] if samples else str(Path(db_path).stem)
            rows = con.execute("SELECT stage, param_key, param_value FROM pipeline_params").fetchall()
            con.close()
            for stage, key, val in rows:
                combined_key = f"{stage}.{key}"
                all_params.setdefault(combined_key, {})[sample_id] = val or ""
        except Exception:
            pass

    # Keep only keys where values differ
    return {
        k: v for k, v in all_params.items()
        if len(set(v.values())) > 1
    }


def serve_viewer(db_path: str | Path, host: str = "127.0.0.1", port: int = 8765) -> None:
    from importlib import resources
    db = ViewerDB(db_path)
    template = resources.files("fillet.data").joinpath("viewer_template.html").read_text(encoding="utf-8")
    html = template.replace("__FILLET_DATA_PAYLOAD__", "null")
    html = html.replace("const DATA_EMBEDDED_MODE = true;", "const DATA_EMBEDDED_MODE = false;")

    class Handler(BaseHTTPRequestHandler):
        def _send(self, code: int, body: str | bytes, ctype: str = "application/json") -> None:
            if isinstance(body, str):
                body = body.encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", ctype + "; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, fmt: str, *args: object) -> None:
            print("[Fillet viewer] " + fmt % args)

        def do_GET(self) -> None:  # noqa: N802
            url = urllib.parse.urlparse(self.path)
            qs = urllib.parse.parse_qs(url.query)
            try:
                if url.path in {"/", "/viewer"}:
                    self._send(200, html, "text/html")
                elif url.path == "/api/payload":
                    self._send(200, _j(db.payload()))
                elif url.path == "/api/reads":
                    taxids = qs.get("taxid", []) + qs.get("taxids", [])
                    if len(taxids) == 1 and "," in taxids[0]:
                        taxids = [x for x in taxids[0].split(",") if x]
                    sample = qs.get("sample", ["__ALL__"])[0]
                    limit = int(qs.get("limit", ["250"])[0])
                    self._send(200, _j({"reads": db.reads(taxids, sample=sample, limit=limit)}))
                elif url.path == "/api/coverage":
                    taxids = qs.get("taxid", []) + qs.get("taxids", [])
                    if len(taxids) == 1 and "," in taxids[0]:
                        taxids = [x for x in taxids[0].split(",") if x]
                    sample = qs.get("sample", ["__ALL__"])[0]
                    limit = int(qs.get("limit", ["5000"])[0])
                    self._send(200, _j(db.coverage(taxids, sample=sample, limit=limit)))
                elif url.path == "/api/damage_pattern":
                    taxids = qs.get("taxid", []) + qs.get("taxids", [])
                    if len(taxids) == 1 and "," in taxids[0]:
                        taxids = [x for x in taxids[0].split(",") if x]
                    sample = qs.get("sample", ["__ALL__"])[0]
                    n_pos = int(qs.get("n_pos", ["15"])[0])
                    limit = int(qs.get("limit", ["10000"])[0])
                    self._send(200, _j(db.damage_pattern(taxids, sample=sample, n_pos=n_pos, limit=limit)))
                elif url.path == "/api/extract":
                    taxids = qs.get("taxid", []) + qs.get("taxids", [])
                    if len(taxids) == 1 and "," in taxids[0]:
                        taxids = [x for x in taxids[0].split(",") if x]
                    sample = qs.get("sample", ["__ALL__"])[0]
                    fmt = qs.get("format", ["fasta"])[0]
                    ctype, body = db.extract(taxids, sample=sample, fmt=fmt)
                    self._send(200, body, ctype)
                else:
                    self._send(404, _j({"error": "not found"}))
            except Exception as e:
                self._send(500, _j({"error": str(e)}))

    httpd = ThreadingHTTPServer((host, port), Handler)
    print(f"[Fillet viewer] Serving {db_path}")
    print(f"[Fillet viewer] Open http://{host}:{port}/")
    httpd.serve_forever()
