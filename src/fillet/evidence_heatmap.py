"""Evidence heatmap: taxa x samples, one number per cell, every cell marked with its evidence tier.

``fillet plot --type evidence-heatmap`` and the GUI (Analysis > Quick chart > Evidence heatmap) both call
:func:`make_evidence_heatmap`. It reads one or more ``.fillet`` files (or a folder that holds them), takes each sample
of each file as a column, and draws

* one cell per taxon x sample holding ONE number (the reads assigned directly to the taxon; or, with
  ``metric="cumulative"``, the reads of the taxon and its descendants), coloured in log-like read-count bins;
* the stored evidence tier of that taxon in that sample as a small symbol in the corner of the cell
  (:mod:`fillet.tier_symbols`, the same shapes and colours as the tree);
* a bacteria / archaea / viruses summary row computed from EXACT read counts (every assigned read of the sample whose
  taxon lies below the domain), not from the taxa that happen to be listed;
* a key of the evidence tiers, a key of the RELIC spokes and a read-count colour key.

Outputs (all from the same data): ``<prefix>.pdf`` (editable text, fonttype 42), ``<prefix>.svg`` (text kept as text),
``<prefix>.png`` and ``<prefix>.tsv`` (one row per cell, the numbers behind the figure). Nothing is ever written to
the inputs, and no tier or count is recomputed: tiers and counts are read from the files.
"""
from __future__ import annotations

import csv
import json
import os
import re
from collections import OrderedDict, defaultdict
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

from . import tier_symbols
from .user_tier import USER_TIER

# ------------------------------------------------------------------------------------------------ constants
DEFAULT_TOP_N = 30
OUTPUT_FORMATS = ("pdf", "svg", "png", "tsv")
SKIP_DIRS = ("Batched-Compare", "Merged-Replicates")

#: (low, high inclusive, label) read-count bins and their colours (light = few reads, dark = many).
BINS: List[Tuple[int, int, str]] = [
    (0, 0, "0"), (1, 4, "1-4"), (5, 9, "5-9"), (10, 49, "10-49"), (50, 99, "50-99"), (100, 499, "100-499"),
    (500, 999, "500-999"), (1000, 1999, "1,000-1,999"), (2000, 4999, "2,000-4,999"),
    (5000, 19999, "5,000-19,999"), (20000, 99999, "20,000-99,999"), (100000, 10 ** 15, "≥100,000")]
BIN_COLOURS = ["#f4edc9", "#dcebb0", "#b9e0a0", "#7fcdbb", "#41b6c4", "#2c9bc0", "#2c7fb8", "#2f5fa8", "#253494",
               "#4a1a7a", "#2b0f4f", "#0d0221"]

TIER_NAMES: Dict[int, str] = {1: "Very high confidence", 2: "High confidence", 3: "Supported", 4: "Tentative",
                              5: "Weak support", 6: "Blank-associated / flagged"}
TIER_KEY_DEFS: Dict[int, str] = {
    1: "all assessable spokes met (at least 5 assessable)",
    2: "at least 3 met; at most one unmet, a moderate Coverage shortfall",
    3: "at most two spokes unmet (at least two met)",
    4: "at least one spoke met",
    5: "no spoke met (present only)",
    6: "flagged: blank-enriched or listed contaminant"}
SPOKE_KEY: Dict[str, str] = {
    "Damage": "terminal C>T / G>A above the read interior",
    "Blank ctrl": "much rarer per read in the blank than in the sample",
    "Coverage": "reads spread over the reference, no pile-up",
    "Reads": "reads assigned to the taxon (log scale)",
    "Posterior": "reads confidently assigned to the taxon",
    "Robustness": "reads point clearly at this taxon",
    "Identity": "read-reference match, damage-corrected (species)"}

#: Row groups by NCBI taxid of an ancestor, first match wins (order = order on the figure).
GROUPS: List[Tuple[str, int]] = [("Mammals", 40674), ("Birds", 8782), ("Fish", 7898), ("Insects", 50557),
                                 ("Other animals", 33208), ("Plants", 33090), ("Fungi", 4751),
                                 ("Other eukaryotes", 2759), ("Bacteria", 2), ("Archaea", 2157), ("Viruses", 10239)]
GROUP_ORDER = [g for g, _ in GROUPS] + ["Other"]
DOMAIN_ROWS: List[Tuple[int, str]] = [(2, "Bacteria"), (2157, "Archaea"), (10239, "Viruses")]
ITALIC_RANKS = {"species", "subspecies", "genus", "subgenus", "strain", "varietas", "forma"}


# ------------------------------------------------------------------------------------------------ small helpers
def parse_tier_filter(text: Any) -> Optional[frozenset]:
    """``"1,2,3"``, ``"1-3"``, ``"T1,T2"``, ``[1, 2]`` -> frozenset({1, 2, 3}); None/''/'all' -> None (no filter).
    A tier 0 (flagged under old schemes) is read as 6. Raises ValueError for anything that is not a tier 0-6."""
    if text is None:
        return None
    if isinstance(text, (list, tuple, set, frozenset)):
        parts = [str(p) for p in text]
    else:
        t = str(text).strip()
        if t == "" or t.lower() == "all":
            return None
        parts = re.split(r"[,\s;]+", t)
    out: Set[int] = set()
    for p in parts:
        p = p.strip().upper().lstrip("T")
        if not p:
            continue
        m = re.fullmatch(r"(\d)-(\d)", p)
        if m:
            lo, hi = int(m.group(1)), int(m.group(2))
            if lo > hi:
                lo, hi = hi, lo
            rng = range(lo, hi + 1)
        elif p.isdigit():
            rng = [int(p)]
        else:
            raise ValueError("not a tier: %r (use numbers 1-6, e.g. 1,2,3 or 1-3)" % p)
        for v in rng:
            if v < 0 or v > 6:
                raise ValueError("tier out of range: %d (tiers are 1-6)" % v)
            out.add(6 if v == 0 else v)
    return frozenset(out) if out else None


def bin_index(n: int) -> int:
    for i, (lo, hi, _) in enumerate(BINS):
        if lo <= n <= hi:
            return i
    return len(BINS) - 1


def _norm_tier(t: Any) -> Optional[int]:
    if t is None:
        return None
    try:
        t = int(t)
    except (TypeError, ValueError):
        return None
    if t < 0:
        return None
    return 6 if t == 0 else t


def collect_inputs(paths: Sequence[str]) -> List[str]:
    """Expand ``.fillet`` files and folders into a sorted list of ``.fillet`` files.

    A folder is searched (three levels deep) for ``*.fillet``; the combined-library and merged-replicate folders
    (``Batched-Compare``, ``Merged-Replicates``) are skipped unless they are given explicitly. A ``.fillet`` file given
    on the command line is always used. Raises FileNotFoundError / ValueError for a missing path or a folder without files."""
    out: List[str] = []
    for p in paths:
        p = os.path.expanduser(str(p))
        if os.path.isdir(p):
            found: List[str] = []
            base_depth = p.rstrip(os.sep).count(os.sep)
            for root, dirs, files in os.walk(p):
                depth = root.rstrip(os.sep).count(os.sep) - base_depth
                dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS and depth < 3)
                for f in sorted(files):
                    if f.lower().endswith(".fillet"):
                        found.append(os.path.join(root, f))
            if not found:
                raise ValueError("no .fillet files found in %s" % p)
            out.extend(found)
        elif os.path.isfile(p):
            out.append(p)
        else:
            raise FileNotFoundError(p)
    seen: Set[str] = set()
    uniq = []
    for f in out:
        rp = os.path.realpath(f)
        if rp not in seen:
            seen.add(rp)
            uniq.append(f)
    return uniq


# ------------------------------------------------------------------------------------------------ data model
@dataclass
class TaxonCell:
    direct: int = 0
    cum: int = 0
    tier: Optional[int] = None            # the effective tier (the user's T6 mark when there is one)
    computed: Optional[int] = None        # the tier stored in the file; differs from ``tier`` only for a user-set taxon
    user_set: bool = False


@dataclass
class Column:
    label: str
    source: str
    sample_id: str
    cells: Dict[int, TaxonCell] = field(default_factory=dict)
    #: exact per-domain read counts {domain taxid: reads}; None when the file has no read table
    domain_reads: Optional[Dict[int, int]] = None
    n_assigned: Optional[int] = None
    is_control: bool = False


@dataclass
class Taxonomy:
    parent: Dict[int, int] = field(default_factory=dict)
    name: Dict[int, str] = field(default_factory=dict)
    rank: Dict[int, str] = field(default_factory=dict)
    _anc: Dict[int, Tuple[int, ...]] = field(default_factory=dict)

    def ancestors(self, t: int) -> Tuple[int, ...]:
        """(t, parent, ..., root) as far as the files know."""
        got = self._anc.get(t)
        if got is not None:
            return got
        chain = [t]
        seen = {t}
        cur = t
        while True:
            p = self.parent.get(cur)
            if p is None or p == cur or p in seen:
                break
            chain.append(p)
            seen.add(p)
            cur = p
        self._anc[t] = tuple(chain)
        return self._anc[t]

    def group(self, t: int) -> str:
        a = set(self.ancestors(t))
        for g, tid in GROUPS:
            if tid in a:
                return g
        return "Other"

    def path(self, t: int) -> Tuple[str, ...]:
        return tuple(self.name.get(u, str(u)) for u in reversed(self.ancestors(t)))


@dataclass
class Row:
    taxid: int
    name: str
    rank: str
    group: str
    kind: str                    # "taxon" | "summary" | "other"
    label: str
    values: Dict[str, Optional[int]] = field(default_factory=dict)       # column label -> number shown
    cum: Dict[str, Optional[int]] = field(default_factory=dict)
    direct: Dict[str, Optional[int]] = field(default_factory=dict)
    tiers: Dict[str, Optional[int]] = field(default_factory=dict)        # tier shown (after the tier filter)
    stored_tiers: Dict[str, Optional[int]] = field(default_factory=dict)  # tier as stored in the file
    path: Tuple[str, ...] = ()


@dataclass
class Table:
    columns: List[Column]
    rows: List[Row]
    metric: str
    tiers: Optional[frozenset]
    rank: Optional[str]
    top_n: int
    min_reads: int
    n_taxa_available: int = 0


# ------------------------------------------------------------------------------------------------ reading .fillet files
def load_file(path: str, taxonomy: Taxonomy, user_t6: Optional[Iterable[Any]] = None) -> List[Column]:
    """Columns (one per sample) of one ``.fillet`` file; merges the file's taxa into ``taxonomy``.

    ``user_t6``: taxids the user marked T6 in the browser (see :mod:`fillet.user_tier`); their cells take the effective
    tier 6, exactly as on screen, and keep the stored tier in ``TaxonCell.computed``."""
    from .viewer_sqlite import ViewerDB

    marked = {str(t) for t in (user_t6 or ())}
    db = ViewerDB(path)
    try:
        meta = db.meta()
        try:
            samples = [str(s) for s in json.loads(meta.get("samples", "[]"))]
        except ValueError:
            samples = []
        tax_rows = db.con.execute("SELECT taxid, parent_taxid, name, rank FROM taxon").fetchall()
        for r in tax_rows:
            try:
                tid = int(r[0])
            except (TypeError, ValueError):
                continue
            taxonomy.name.setdefault(tid, r[2] or str(tid))
            taxonomy.rank.setdefault(tid, r[3] or "no rank")
            try:
                if r[1] is not None and str(r[1]) != "":
                    taxonomy.parent.setdefault(tid, int(r[1]))
            except (TypeError, ValueError):
                pass
        taxonomy._anc.clear()
        by_sample: "OrderedDict[str, Column]" = OrderedDict()
        for sid in samples:
            by_sample[sid] = Column(label=sid, source=path, sample_id=sid)
        for r in db.con.execute("SELECT taxid, sample_id, metrics_json FROM summary"):
            try:
                tid = int(r[0])
                m = json.loads(r[2])
            except (TypeError, ValueError):
                continue
            sid = str(r[1])
            col = by_sample.get(sid)
            if col is None:
                col = by_sample[sid] = Column(label=sid, source=path, sample_id=sid)
            stored = _norm_tier(m.get("authenticity_tier"))
            user = str(tid) in marked
            col.cells[tid] = TaxonCell(int(m.get("direct_hard_reads") or 0), int(m.get("hard_reads") or 0),
                                       USER_TIER if user else stored, stored, user)
            if m.get("is_negative_control"):
                col.is_control = True
        # exact counts from the read table (assigned reads only), grouped in SQL so a large file stays cheap
        has_reads = db._has_table("read_assignment")
        if has_reads:
            counts: Dict[str, Dict[int, int]] = defaultdict(lambda: defaultdict(int))
            for r in db.con.execute("SELECT sample_id, assigned_taxid, COUNT(*) FROM read_assignment "
                                    "WHERE status LIKE 'assigned%' GROUP BY sample_id, assigned_taxid"):
                try:
                    counts[str(r[0])][int(r[1])] += int(r[2])
                except (TypeError, ValueError):
                    continue
            for sid, col in by_sample.items():
                per = counts.get(sid)
                if per is None:
                    continue
                col.n_assigned = sum(per.values())
                col.domain_reads = {d: sum(n for t, n in per.items() if d in taxonomy.ancestors(t))
                                    for d, _ in DOMAIN_ROWS}
        return list(by_sample.values())
    finally:
        db.close()


CONTROL_SUFFIX = " [blank]"


def load_columns(paths: Sequence[str], samples: Optional[Sequence[str]] = None,
                 user_t6: Optional[Iterable[Any]] = None, include_controls: bool = False) -> Tuple[List[Column], Taxonomy]:
    """All columns of all files (labels made unique), optionally restricted/ordered by ``samples`` (labels or ids).
    ``user_t6``: the user's T6 marks (taxids) applied to every file read (see :func:`load_file`).

    ``include_controls``: blank / negative-control columns (``Column.is_control``) are left out by default, because their
    reads would feed the top-N ranking and the summary rows; a control column named explicitly in ``samples`` is kept.
    With True every control column is kept and its label gets a ``" [blank]"`` suffix."""
    taxonomy = Taxonomy()
    cols: List[Column] = []
    for p in collect_inputs(paths):
        cols.extend(load_file(p, taxonomy, user_t6))
    ids = [c.sample_id for c in cols]
    for c in cols:                                   # same sample id in several files: prefix the file name
        if ids.count(c.sample_id) > 1:
            c.label = "%s:%s" % (os.path.splitext(os.path.basename(c.source))[0], c.sample_id)
    labels = [c.label for c in cols]
    for c in cols:                                   # still equal (same file name in different folders): add the folder
        if labels.count(c.label) > 1:
            parent = os.path.basename(os.path.dirname(os.path.abspath(c.source)))
            c.label = "%s/%s" % (parent, c.label) if parent else c.label
    labels = [c.label for c in cols]
    for i, c in enumerate(cols):                     # last resort: a running number, so no column can overwrite another
        if labels.count(c.label) > 1:
            c.label = "%s#%d" % (c.label, i + 1)
    if samples:
        pick: List[Column] = []
        for s in samples:
            hit = [c for c in cols if s in (c.label, c.sample_id)]
            if not hit:
                raise ValueError("sample %r not found (have: %s)" % (s, ", ".join(c.label for c in cols)))
            for c in hit:
                if c not in pick:
                    pick.append(c)
        cols = pick
    named = {str(s) for s in (samples or ())}
    if not include_controls:
        kept = [c for c in cols if not c.is_control or c.label in named or c.sample_id in named]
        if not kept and cols:
            raise ValueError("every sample is a blank / negative control (%s); keep them with include_controls=True "
                             "(--include-controls)" % ", ".join(c.label for c in cols))
        cols = kept
    for c in cols:
        if c.is_control and not c.label.endswith(CONTROL_SUFFIX):
            c.label += CONTROL_SUFFIX
    if not cols:
        raise ValueError("no samples found in the input")
    return cols, taxonomy


# ------------------------------------------------------------------------------------------------ table
def _row_label(name: str, rank: str) -> str:
    if rank in ITALIC_RANKS or rank in ("no rank", ""):
        return name
    return "%s (%s)" % (name, rank)


def build_table(columns: List[Column], taxonomy: Taxonomy, *, top_n: int = DEFAULT_TOP_N, rank: Optional[str] = None,
                min_reads: int = 1, tiers: Optional[Iterable[int]] = None, metric: str = "direct",
                taxa: Optional[Sequence[str]] = None, summary_rows: bool = True) -> Table:
    """Pick the rows and fill the cells.

    metric       "direct" (reads assigned directly to the taxon, default) or "cumulative" (taxon + descendants).
    rank         keep only taxa of this rank ("species", "genus", ...); None keeps every rank.
    min_reads    keep a taxon only when its reads summed over the shown samples reach this number.
    top_n        keep the N taxa with the most reads (summed over samples); ignored when ``taxa`` is given.
    tiers        tier filter: keep a taxon only when at least one of its cells has a tier in the set; cells whose tier
                 is outside the set get no symbol.
    taxa         explicit taxon names (case-insensitive) or taxids to show; overrides ``top_n``.
    """
    if metric not in ("direct", "cumulative"):
        raise ValueError("metric must be 'direct' or 'cumulative'")
    tierset = frozenset(tiers) if tiers is not None else None
    labels = [c.label for c in columns]
    taxids: Set[int] = set()
    for c in columns:
        taxids.update(c.cells)
    taxids.discard(1)
    if rank:
        taxids = {t for t in taxids if taxonomy.rank.get(t, "").lower() == rank.lower()}

    def val(c: Column, t: int) -> int:
        cell = c.cells.get(t)
        if cell is None:
            return 0
        return cell.direct if metric == "direct" else cell.cum

    def total(t: int) -> int:
        return sum(val(c, t) for c in columns)

    cand = [t for t in taxids if total(t) >= max(1, min_reads)]
    if tierset is not None:
        cand = [t for t in cand if any(val(c, t) > 0 and c.cells.get(t) and c.cells[t].tier in tierset for c in columns)]
    n_available = len(cand)
    if taxa:
        want = {str(x).strip().lower() for x in taxa}
        cand = [t for t in taxids if taxonomy.name.get(t, "").lower() in want or str(t) in want]
    else:
        cand = sorted(cand, key=lambda t: (-total(t), taxonomy.name.get(t, "")))[:max(0, int(top_n))]

    rows: List[Row] = []
    for t in cand:
        nm, rk = taxonomy.name.get(t, str(t)), taxonomy.rank.get(t, "no rank")
        r = Row(t, nm, rk, taxonomy.group(t), "taxon", _row_label(nm, rk), path=taxonomy.path(t))
        for c in columns:
            cell = c.cells.get(t)
            r.values[c.label] = val(c, t)
            r.direct[c.label] = cell.direct if cell else 0
            r.cum[c.label] = cell.cum if cell else 0
            st = cell.tier if cell else None
            r.stored_tiers[c.label] = (cell.computed if cell is not None else None)
            shown = st if (cell is not None and (cell.direct > 0 or cell.cum > 0)
                           and (tierset is None or st in tierset)) else None
            r.tiers[c.label] = shown
        rows.append(r)
    rows.sort(key=lambda r: (GROUP_ORDER.index(r.group), r.path))

    shown_ids = {r.taxid for r in rows}
    if summary_rows:
        for d, nm in DOMAIN_ROWS:
            if any(c.domain_reads is not None for c in columns):
                vals = {c.label: (c.domain_reads or {}).get(d, 0) if c.domain_reads is not None else None
                        for c in columns}
                src = "exact read count"
            else:                                      # no read table: the domain node's own cumulative reads
                vals = {c.label: (c.cells[d].cum if d in c.cells else None) for c in columns}
                src = "cumulative reads of the domain node"
            if not any(v for v in vals.values()):
                continue
            r = Row(d, nm, "domain", "Summary", "summary", "%s, all (%s)" % (nm, "reads" if src.startswith("exact") else "node reads"),
                    path=(nm,))
            for c in columns:
                r.values[c.label] = vals[c.label]
                r.cum[c.label] = vals[c.label]
                r.direct[c.label] = None
                r.tiers[c.label] = None
                r.stored_tiers[c.label] = None
            rows.append(r)
        # eukaryote taxa not shown: sum of their direct reads (so the column can be accounted for)
        others: Dict[str, int] = {}
        for c in columns:
            s = 0
            for t, cell in c.cells.items():
                if t in shown_ids or cell.direct <= 0:
                    continue
                if 2759 in taxonomy.ancestors(t):
                    s += cell.direct
            others[c.label] = s
        if any(others.values()):
            r = Row(0, "Eukaryota not shown", "various", "Summary", "other",
                    "Other eukaryote taxa not shown (direct reads)", path=("zzz",))
            for c in columns:
                r.values[c.label] = others[c.label]
                r.cum[c.label] = others[c.label]
                r.direct[c.label] = others[c.label]
                r.tiers[c.label] = None
                r.stored_tiers[c.label] = None
            rows.append(r)
    return Table(columns, rows, metric, tierset, rank, top_n, min_reads, n_available)


# ------------------------------------------------------------------------------------------------ TSV
TSV_COLUMNS = ["sample", "source_file", "taxid", "name", "rank", "row_kind", "group", "metric", "value_shown",
               "direct_hard_reads", "cumulative_hard_reads", "tier_stored", "tier_shown", "tier_shape"]


def write_tsv(table: Table, path: str) -> None:
    src = {c.label: c.source for c in table.columns}
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(TSV_COLUMNS)
        for r in table.rows:
            for c in table.columns:
                lab = c.label
                shown = r.tiers.get(lab)
                stored = r.stored_tiers.get(lab)
                w.writerow([lab, src[lab], r.taxid, r.name, r.rank, r.kind, r.group, table.metric,
                            "" if r.values.get(lab) is None else r.values[lab],
                            "" if r.direct.get(lab) is None else r.direct[lab],
                            "" if r.cum.get(lab) is None else r.cum[lab],
                            "" if stored is None else stored, "" if shown is None else shown,
                            tier_symbols.shape_name(shown) if shown is not None else ""])


# ------------------------------------------------------------------------------------------------ drawing
def _draw_symbol(ax, x: float, y: float, tier: int, size_pt: float, zorder: float = 6) -> None:
    """A tier symbol with a thin white halo so it reads on dark cells."""
    if tier_symbols.is_flag(tier):
        ax.scatter([x], [y], marker="x", s=(size_pt * 0.8 + 1.4) ** 2, c="white", linewidths=max(1.2, size_pt / 5.0) + 1.4,
                   zorder=zorder)
    else:
        ax.scatter([x], [y], marker=tier_symbols.mpl_marker(tier), s=(size_pt + 1.6) ** 2, c="white", linewidths=0,
                   zorder=zorder)
    tier_symbols.plot_tier_symbol(ax, x, y, tier, size=size_pt, zorder=zorder + 0.2)


def render(table: Table, out_prefix: str, *, width: Optional[float] = None, height: Optional[float] = None,
           dpi: int = 300, title: str = "", formats: Sequence[str] = ("pdf", "svg", "png")) -> Dict[str, str]:
    """Draw the figure and save it as ``<out_prefix>.<fmt>`` for each of ``formats``; returns {fmt: path}."""
    import matplotlib
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.patches import Rectangle

    rc = {"pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "font.family": "DejaVu Sans",
          "hatch.linewidth": 0.35}
    cols = table.columns
    rows = table.rows
    n, ncol = len(rows), len(cols)
    show_groups = len({r.group for r in rows if r.kind == "taxon"}) > 1
    fs = 5.6
    char_in = fs * 0.56 / 72.0
    longest = max([len(r.label) for r in rows] + [10])
    GW = 0.17 if show_groups else 0.0
    LEFTM, RIGHT = 0.05, 0.08
    LABW = max(1.2, min(3.6, longest * char_in + 0.12))
    cw = 0.56 if ncol <= 8 else max(0.36, min(0.56, 5.6 / ncol))
    lablen = max([len(c.label) for c in cols] + [4])
    head_fs = 5.0 if ncol <= 12 else 4.4
    HEAD = max(0.42, min(1.6, 0.16 + 0.707 * lablen * head_fs * 0.56 / 72.0 + (0.1 if title else 0.0))) + (0.18 if title else 0.0)
    x0 = LEFTM + GW + LABW + 0.04
    W = max(7.2, x0 + ncol * cw + RIGHT)
    if width:
        W = float(width)
        cw = max(0.2, (W - x0 - RIGHT) / ncol)
    NROW, LEG = 0.165, 1.30
    FOOT = 0.17
    fixed = HEAD + FOOT + 0.06 + LEG + 0.04
    if height:
        rh = max(0.08, min(0.2, (float(height) - fixed) / max(1, n)))
    else:
        rh = NROW
    H = fixed + rh * n if not height else float(height)
    fs_row = min(6.2, rh * 72 * 0.66)
    sym = max(3.6, min(7.5, rh * 72 * 0.56))

    with matplotlib.rc_context(rc):
        fig = Figure(figsize=(W, H), dpi=dpi, facecolor="white")
        FigureCanvasAgg(fig)
        ax = fig.add_axes([0, 0, 1, 1])
        ax.set_xlim(0, W)
        ax.set_ylim(H, 0)
        ax.axis("off")
        ytop = HEAD
        colx = {c.label: x0 + i * cw for i, c in enumerate(cols)}
        if title:
            ax.text(W / 2, 0.11, title, ha="center", va="center", fontsize=7.2, fontweight="bold")
        for c in cols:
            ax.text(colx[c.label] + cw * 0.42, ytop - 0.035, c.label, rotation=45, ha="left", va="bottom",
                    fontsize=head_fs, rotation_mode="anchor")
        prev_g, gstart = None, OrderedDict()
        for i, r in enumerate(rows):
            y = ytop + i * rh
            g = r.group
            if g != prev_g:
                gstart[g] = [y, y]
                prev_g = g
            gstart[g][1] = y + rh
            for c in cols:
                x = colx[c.label]
                v = r.values.get(c.label)
                v_int = int(v or 0)
                bi = bin_index(v_int)
                ax.add_patch(Rectangle((x, y), cw, rh, facecolor=BIN_COLOURS[bi], edgecolor="#9a9a9a", lw=0.25, zorder=1))
                if v is None:
                    txt, colr = "n/a", "#b8b196"
                else:
                    txt = "{:,}".format(v_int)
                    colr = "white" if bi >= 5 else ("#b8b196" if v_int == 0 else "#111111")
                room = (cw - (sym / 72.0 + 0.04)) if r.tiers.get(c.label) is not None else cw
                size = fs_row * (0.72 if v_int == 0 else 0.95)
                while size > 3.2 and len(txt) * size * 0.58 / 72.0 > room - 0.02:
                    size -= 0.2
                ax.text(x + room / 2, y + rh / 2, txt, ha="center", va="center", fontsize=size, color=colr, zorder=4)
                t = r.tiers.get(c.label)
                if t is not None:
                    _draw_symbol(ax, x + cw - sym / 72.0 * 0.62 - 0.012, y + rh * 0.34, t, sym)
            it = "italic" if (r.kind == "taxon" and r.rank in ITALIC_RANKS) else "normal"
            ax.text(x0 - 0.04, y + rh / 2, r.label, ha="right", va="center", fontsize=fs_row, fontstyle=it,
                    color="#111111")
        ybot = ytop + n * rh
        gend = x0 + ncol * cw
        for g, (a, b) in gstart.items():
            if a > ytop + 1e-6:
                ax.plot([LEFTM, gend], [a, a], color="black", lw=0.9, zorder=6)
            if show_groups and g != "Summary":
                lab = g if (b - a) >= 0.45 else g.replace(" ", "\n")
                ax.text(LEFTM + GW / 2, (a + b) / 2, lab, rotation=90, ha="center", va="center", fontsize=4.4,
                        fontweight="bold", color="#666666", zorder=6, linespacing=0.95)
        ax.add_patch(Rectangle((x0, ytop), gend - x0, ybot - ytop, facecolor="none", edgecolor="black", lw=0.9, zorder=7))
        for c in cols:
            ax.text(colx[c.label] + cw / 2, ybot + 0.085, "{:,}".format(c.n_assigned) if c.n_assigned is not None else "n/a",
                    ha="center", va="center", fontsize=4.4, color="#333333")
        ax.text(x0 - 0.04, ybot + 0.085, "reads assigned (n)", ha="right", va="center", fontsize=4.6, color="#333333")

        # ---- key panels: tiers | RELIC spokes | read-count colours
        ly = ybot + FOOT + 0.06
        lh = H - ly - 0.04
        rend = fig.canvas.get_renderer()
        tier_txts = []
        yy = ly + 0.25
        for t in range(1, 7):
            _draw_symbol(ax, 0.05 + 0.11, yy + 0.02, t, 7.0)
            tier_txts.append(ax.text(0.05 + 0.25, yy, "T%d  %s" % (t, TIER_NAMES[t]), ha="left", va="center",
                                     fontsize=4.9, fontweight="bold"))
            tier_txts.append(ax.text(0.05 + 0.25, yy + 0.065, TIER_KEY_DEFS[t], ha="left", va="center", fontsize=3.9,
                                     color="#333333"))
            yy += 0.165
        tw = max(tx.get_window_extent(rend).x1 for tx in tier_txts) / fig.dpi + 0.07 - 0.05
        colw_key = 1.85
        pw = [tw, W - 0.05 - 0.05 - tw - colw_key - 0.04, colw_key]
        if pw[1] < 1.9:                      # very narrow figure: shrink the colour key
            pw[2] = max(1.5, colw_key - (1.9 - pw[1]))
            pw[1] = W - 0.1 - tw - pw[2] - 0.04
        px = [0.05, 0.05 + tw + 0.02, 0.05 + tw + 0.02 + pw[1] + 0.02]
        heads = ["Fillet evidence tier", "RELIC spokes (what the tier counts)",
                 "Reads assigned directly" if table.metric == "direct" else "Reads incl. descendants"]
        for k in range(3):
            ax.add_patch(Rectangle((px[k], ly), pw[k], lh, facecolor="white", edgecolor="black", lw=0.8, zorder=1))
            ax.add_patch(Rectangle((px[k], ly), pw[k], 0.15, facecolor="#444444", edgecolor="black", lw=0.8, zorder=2))
            ax.text(px[k] + pw[k] / 2, ly + 0.075, heads[k], ha="center", va="center", color="white", fontsize=5.2,
                    fontweight="bold", zorder=3)
        from .authenticity_spokes import SPOKE_DISPLAY_ORDER
        yy = ly + 0.25
        for nm in SPOKE_DISPLAY_ORDER:
            ax.text(px[1] + 0.06, yy, nm, ha="left", va="center", fontsize=4.6, fontweight="bold")
            ax.text(px[1] + 0.06 + 0.52, yy, SPOKE_KEY.get(nm, ""), ha="left", va="center", fontsize=4.0, color="#222222")
            yy += 0.145
        ax.text(px[1] + 0.06, ly + lh - 0.05, "Tier = how many spokes are met; the symbol is the tier stored in the file.",
                ha="left", va="center", fontsize=3.6, color="#666666", fontstyle="italic")
        bx = px[2] + 0.07
        bw = (pw[2] - 0.14) / 6
        for i, (lo, hi, lab) in enumerate(BINS):
            r_, c_ = divmod(i, 6)
            yy0 = ly + 0.30 + r_ * 0.40
            ax.add_patch(Rectangle((bx + c_ * bw, yy0), bw, 0.17, facecolor=BIN_COLOURS[i], edgecolor="#9a9a9a", lw=0.3))
            ax.text(bx + c_ * bw + bw / 2, yy0 + 0.20, lab.replace("-", "-\n") if len(lab) > 7 else lab, ha="center",
                    va="top", fontsize=3.5, linespacing=1.05)
        paths: Dict[str, str] = {}
        for fmt in formats:
            if fmt == "tsv":
                continue
            p = "%s.%s" % (out_prefix, fmt)
            if fmt == "png":
                fig.savefig(p, dpi=dpi)
            else:
                fig.savefig(p, format=fmt)
            paths[fmt] = p
    return paths


# ------------------------------------------------------------------------------------------------ one call
def make_evidence_heatmap(inputs: Sequence[str], out_prefix: str, *, top_n: int = DEFAULT_TOP_N,
                          rank: Optional[str] = None, min_reads: int = 1, tiers: Any = None, metric: str = "direct",
                          taxa: Optional[Sequence[str]] = None, samples: Optional[Sequence[str]] = None,
                          title: str = "", width: Optional[float] = None, height: Optional[float] = None,
                          dpi: int = 300, formats: Sequence[str] = OUTPUT_FORMATS,
                          user_t6: Optional[Iterable[Any]] = None, include_controls: bool = False) -> Dict[str, str]:
    """Read ``inputs`` (.fillet files or folders), build the table and write PDF + SVG + PNG + TSV.

    ``include_controls``: blank / negative-control samples are excluded by default (they would feed the top-N ranking and
    the summary rows); True keeps them, labelled ``" [blank]"``. A control named in ``samples`` is always kept.

    ``user_t6``: taxids the user marked T6 in the browser; they are drawn (and filtered) as T6 like on screen, and the TSV
    ``tier_stored`` column keeps the tier computed in the file. Without it the tiers are the computed ones.

    ``out_prefix`` may carry a known extension (.pdf/.svg/.png/.tsv); it is removed. Returns {format: path}.
    Raises ValueError with a plain message when nothing can be drawn."""
    base, ext = os.path.splitext(str(out_prefix))
    if ext.lower().lstrip(".") in OUTPUT_FORMATS:
        out_prefix = base
    tierset = tiers if (tiers is None or isinstance(tiers, frozenset)) else parse_tier_filter(tiers)
    cols, tax = load_columns(inputs, samples, user_t6, include_controls=include_controls)
    table = build_table(cols, tax, top_n=top_n, rank=rank, min_reads=min_reads, tiers=tierset, metric=metric, taxa=taxa)
    if not any(r.kind == "taxon" for r in table.rows):
        raise ValueError("no taxa pass the filters (rank=%s, min reads=%d, tiers=%s)"
                         % (rank or "any", min_reads, ",".join(str(t) for t in sorted(tierset)) if tierset else "all"))
    out_dir = os.path.dirname(os.path.abspath(out_prefix))
    os.makedirs(out_dir, exist_ok=True)
    paths = render(table, out_prefix, width=width, height=height, dpi=dpi, title=title,
                   formats=[f for f in formats if f != "tsv"])
    if "tsv" in formats:
        write_tsv(table, out_prefix + ".tsv")
        paths["tsv"] = out_prefix + ".tsv"
    return paths
