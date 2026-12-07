"""Simulation Explorer — dedicated window for interrogating --simulation
ground-truth accuracy (Item 7, Fillet GUI tune-up 2026-07-23).

Stage A: a modeless top-level window with a run-level Scorecard
(recall/divergence, TAS category distribution, mean TAS per sample, recall
vs FP fraction, read-fate-as-percentage) plus the existing per-taxon
breakdown table, cross-linked to the main tree (clicking a taxon anywhere
here selects it in the main viewer).

Stage B: an "FP Explorer" tab -- the core false-positive forensics surface.
Every taxon that absorbed FP reads ("magnets"), sorted by FP volume and
annotated with which true taxa fed it; a confusion bar chart for whichever
magnet is selected; and a paginated read-level drill-down table (individual
read_id/true/called/category/recall/divergence/tas rows).

Stage C (this addition): an "Origin vs Called" metric comparison table next
to the confusion chart (why the classifier preferred the FP call over the
true origin -- reference completeness, damage, identity, etc.), and a
"Severity Breakdown" tab that segments all FP reads by the taxonomic
distance of the error (genus/family-order-class/phylum+/no-shared-rank),
reusing the exact rank buckets simulation.py's categorize_call() already
uses so the tiers mean the same thing here as in the per-read category.

Reuses the SAME data ViewerDB.simulation_summary()/fp_confusion_summary()/
simulation_reads()/taxon_metrics()/lca_rank_between()/has_simulation_data()
already expose -- no new scoring logic, purely GUI-side aggregation and
visualisation. Colour scheme matches the rest of the app
(main_window._SIM_CATEGORY_COLORS) so a taxon's category means the same
thing here, on the tree, and in the per-taxon table.

Stage D (stretch, this addition): a "Cross-Scenario" tab -- load other
.fillet files (e.g. the other regional simulation sets from the multi-
ecosystem panel) side by side with the currently-open one, comparing
run-level accuracy (recall, divergence, mean TAS, FP fraction) across
scenarios. Each added file is opened as its own read-only ViewerDB and
summarised via the SAME aggregate_simulation_summary() Stage A's Scorecard
uses -- no new scoring, no cross-linking to the main tree (a taxon from a
different project's taxonomy may not even exist in the currently-open tree).
"""
from __future__ import annotations

import json
import os
from typing import Dict, List, Optional

from qtpy.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QTabWidget, QLabel, QScrollArea,
    QGridLayout, QSizePolicy, QTableWidget, QTableWidgetItem, QHeaderView,
    QPushButton, QSplitter, QFileDialog,
)
from qtpy.QtCore import Qt, Signal

from .main_window import (
    _SIM_CATEGORY_COLORS, SIM_FP_MODERATE_SPECIES, SIM_FP_MODERATE_ANCESTRAL,
    SIM_FP_SEVERE_SPECIES, SIM_FP_SEVERE_ANCESTRAL,
)
from .explainer_widgets import ExplainerButton
from .simulation_panel import (SimulationBreakdownPanel, aggregate_simulation_summary, fit_header_widths,
                               lineage_recall_of)
from ..simulation import _NEAR_TP_RANKS, _MODERATE_RANKS

# Metrics shown in the Origin-vs-Called comparison table -- the closest
# available TaxonSummary fields to the plan's spec (bitscore/identity/
# breadth/damage/read-length/uniqueness/barcode_fraction/stack_concentration/
# reference count). Per-read bitscore isn't retained on TaxonSummary, so
# mean_pident (identity) is used as the practical proxy -- documented once
# here rather than at every call site.
_ORIGIN_VS_CALLED_FIELDS = [
    ("hard_reads", "Mapped reads", "{:,.0f}"),
    ("best_reference_breadth", "Best reference breadth", "{:.3f}"),
    ("mean_damage_score", "Mean damage score", "{:.3f}"),
    ("terminus_ct_5p", "5' terminal C→T rate", "{:.3f}"),
    ("mean_pident", "Mean %identity (bitscore proxy)", "{:.2f}"),
    ("median_frag_len", "Median fragment length (bp)", "{:.1f}"),
    ("mean_hit_uniqueness", "Mean hit uniqueness", "{:.3f}"),
    ("barcode_fraction", "Barcode-locus fraction", "{:.3f}"),
    ("stack_concentration", "Stack concentration", "{:.3f}"),
    ("unique_references", "Unique references", "{:,.0f}"),
    ("composite_authenticity", "Composite authenticity", "{:.3f}"),
]

# Severity tiers for the FP Explorer's Severity Breakdown -- reuses
# simulation.py's own rank sets (the same ones categorize_call() checks) so
# a "genus-level" FP here means exactly what it means in the per-read
# category, not a second competing taxonomic-distance scale.
_MAX_PAIR_ROWS = 100     # rows of the Severity Breakdown table (the chart and the totals count every pair)
_SEVERITY_TIER_ORDER = ["genus-level", "family/order/class", "phylum+ (severe)", "no shared rank"]
_SEVERITY_TIER_COLORS = {
    "genus-level": "#f5b942",
    "family/order/class": "#e08028",
    "phylum+ (severe)": "#e74c3c",
    "no shared rank": "#8c2d2d",
}


def _severity_tier(rank: Optional[str], category: Optional[str] = None) -> str:
    """Severity band of one FP pair, from its LCA rank with the rank sets categorize_call() uses. A rank outside both
    sets (an unranked "clade" / "no rank" LCA, which spans anything from a few orders to a whole kingdom) is decided by
    *category*, the stored grade of the pair's reads: categorize_call() grades such a call FP_moderate when its TAS is high
    enough, which the rank name alone cannot tell, so the band must not contradict it. Without *category* those read as
    severe (the old behaviour)."""
    if rank is None:
        return "no shared rank"
    if rank in _NEAR_TP_RANKS:
        return "genus-level"
    if rank in _MODERATE_RANKS:
        return "family/order/class"
    if category == "FP_moderate":
        return "family/order/class"
    return "phylum+ (severe)"

# Category display order, worst-to-best is used for stacking so the "good"
# categories sit at the base of the bar and FP/unclassified are readily
# visible at the top -- matches the intuition of "how much sits on top of
# the good stuff", not the canonical fig2/fig5b ordering exactly (those
# compare across external classifiers via a synthetic per-method detail
# reconstruction this single-file view doesn't need).
_CATEGORY_ORDER = [
    ("TN", "n_TN"),
    ("TP_exact", "n_TP_exact"),
    ("TP_conservative", "n_TP_conservative"),
    ("pTP", "n_pTP"),
    ("near_TP", "n_near_TP"),
    # FP_moderate/FP_severe are split by call specificity (fp_specificity(), 2026-08-18) --
    # ancestral (vague call, mild regardless of distance) vs species (a concrete organism
    # claim, the real ecological-interpretation-risk signal) -- rather than shown as flat
    # lumped totals, so the stacked bar doesn't make every wrong call "look equally bad".
    ("FP_moderate_ancestral", "n_FP_moderate_ancestral"),
    ("FP_severe_ancestral", "n_FP_severe_ancestral"),
    ("FP_moderate_species", "n_FP_moderate_species"),
    ("FP_severe_species", "n_FP_severe_species"),
    ("unclassified", "n_unclassified"),
]

_FP_BUCKET_COLORS = {
    "FP_moderate_ancestral": SIM_FP_MODERATE_ANCESTRAL,
    "FP_severe_ancestral": SIM_FP_SEVERE_ANCESTRAL,
    "FP_moderate_species": SIM_FP_MODERATE_SPECIES,
    "FP_severe_species": SIM_FP_SEVERE_SPECIES,
}

# Same colour-plus-pattern convention used in the offline comparison figures
# (taxonomic_accuracy_score.py, build_taxcomp_*.py -- Tyler, 2026-08-31): a second,
# non-colour-dependent channel for categories that are otherwise easy to mistake for
# a similarly-shaded neighbour (TP_conservative/near_TP/pTP all use close green
# shades in the validated SIM_* palette). FP categories are NOT hatched here -- their
# moderate/severe x ancestral/species split is already fully colour-coded (4 distinct
# SIM_FP_* colours), so a hatch would add a channel with nothing new to encode.
_CATEGORY_HATCH = {
    "TN": ".",
    "TP_conservative": "/",
    "pTP": "/",
    "near_TP": "/",
    "unclassified": "xx",
}

# Fixed width for the single-category stacked bars below -- matplotlib's
# default (0.8, centered on a single categorical x position) stretches to
# fill the whole plot area when there's only one bar, which looked oversized
# regardless of how many samples/categories were present (2026-07-24 finding).
_STACKED_BAR_WIDTH = 0.4


def _cat_color(cat: str) -> str:
    c = _FP_BUCKET_COLORS.get(cat) or _SIM_CATEGORY_COLORS.get(cat)
    return c.name() if c is not None else "#7890a0"


def scorecard_summary_text(agg: Dict[str, float]) -> str:
    """The Scorecard's one-line run summary. The denominators are spelled out: every figure covers ALIGNED, eligible
    reads (a read that never aligned has no assignment row; TN duplicates are excluded); SI2: when the file knows the
    input read counts, the never-aligned reads and the input-based recall / TAS follow."""
    text = (
        f"{agg['n_taxa']:,} simulated taxa · {agg['total_sim']:,} simulated reads "
        f"({agg.get('n_eligible', 0):,} aligned, eligible) · "
        f"classification rate {agg['overall_recall']:.3f} (of aligned, eligible reads) · "
        f"mean lineage recall {agg.get('mean_recall', 0.0):.3f} · mean divergence {agg['mean_div']:.3f} · "
        f"mean TAS {agg['mean_tas']:.3f}"
    )
    if agg.get("has_input"):
        n_in, n_never = int(agg["n_input"]), int(agg["n_never_aligned"])
        pct = 100.0 * n_never / n_in if n_in else 0.0
        text += (
            f" · NEVER ALIGNED {n_never:,} of {n_in:,} input reads ({pct:.1f}%), not in the figures above · "
            f"Classification rate of input {agg['recall_of_input']:.3f} · TAS of input {agg['mean_tas_of_input']:.3f}"
        )
    return text


def _with_help(label: QLabel, explainer_id: str) -> QWidget:
    """A section heading with its '?' button (opens the Fillet Manual page ``explainer_id``) on the right."""
    host = QWidget()
    lay = QHBoxLayout(host)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.setSpacing(4)
    lay.addWidget(label)
    lay.addStretch(1)
    lay.addWidget(ExplainerButton(explainer_id))
    return host


def _worst_evidence_tier(db, taxid: str, user_t6=None) -> Optional[int]:
    """Weakest evidence tier (T1 strongest, T6 flagged; tier 0 of older files counts as 6) of a taxon over its samples.
    A taxon the user marked T6 in the viewer (*user_t6*: taxids) is T6, as everywhere else in the app."""
    if user_t6 and str(taxid) in {str(t) for t in user_t6}:
        return 6
    try:
        rows = db.con.execute("SELECT metrics_json FROM summary WHERE taxid=?", (taxid,)).fetchall()
    except Exception:
        return None
    worst: Optional[int] = None
    for r in rows:
        try:
            t = json.loads(r["metrics_json"]).get("authenticity_tier")
        except Exception:
            continue
        if t is None:
            continue
        t = 6 if int(t) == 0 else int(t)
        worst = t if worst is None else max(worst, t)
    return worst


def _find_classifier_tas_summary(db_path: str) -> Optional[str]:
    """Best-effort discovery of a classifier_tas_summary.csv next to the
    loaded .fillet file, for the optional cross-method overlay on the
    recall/divergence figure. Silently returns None if nothing plausible is
    found -- this is a nice-to-have, never required."""
    if not db_path:
        return None
    base_dir = os.path.dirname(os.path.abspath(db_path))
    candidates = [
        os.path.join(base_dir, "classifier_tas_summary.csv"),
        # Canonical v0.9+ location: Benchmarks/ is a sibling of Libraries/ (where
        # the .fillet itself lives), reserved for benchmark + simulation/TAS
        # cross-classifier comparison output -- distinct from
        # Libraries/Batched-Compare/, which holds .fltcomp combined-library merges.
        os.path.join(base_dir, "..", "Benchmarks", "classifier_tas_summary.csv"),
        os.path.join(base_dir, "..", "Benchmarks", "figures", "classifier_tas_summary.csv"),
        # Pre-Benchmarks/ ad hoc convention (a manually-placed comparison/figures/
        # directory from an earlier benchmarking session) -- kept so runs that
        # already have this exact layout still auto-discover it.
        os.path.join(base_dir, "comparison", "figures", "classifier_tas_summary.csv"),
        os.path.join(base_dir, "..", "comparison", "figures", "classifier_tas_summary.csv"),
    ]
    for c in candidates:
        if os.path.isfile(c):
            return c
    return None


class ScorecardPanel(QWidget):
    """Run-level Scorecard: summary strip + 5 embedded matplotlib figures."""

    taxon_selected = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db = None
        self._db_path: str = ""
        self._figs = {}
        self._canvases = {}
        self._build_ui()

    def _build_ui(self) -> None:
        outer = QVBoxLayout(self)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(6)

        self._summary_lbl = QLabel("")
        self._summary_lbl.setStyleSheet("color: palette(window-text); font-size: 9pt; padding: 4px;")
        self._summary_lbl.setWordWrap(True)
        outer.addWidget(_with_help(self._summary_lbl, "sim.scorecard"))

        self._placeholder = QLabel(
            "No simulation data in this run.\nUse --simulation or fillet score-simulation."
        )
        self._placeholder.setAlignment(Qt.AlignCenter)
        self._placeholder.setStyleSheet("color: #666; font-size: 13px;")
        outer.addWidget(self._placeholder)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        outer.addWidget(scroll, 1)
        grid_host = QWidget()
        self._grid = QGridLayout(grid_host)
        self._grid.setSpacing(10)
        scroll.setWidget(grid_host)

        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas

        specs = [
            ("recall_divergence", "Recall vs Divergence",
             "One point per simulated taxon: mean lineage recall (x) vs divergence (y). Diagonals are TAS "
             "contours (TAS = recall − divergence). Green = recall ≥ 0.85, divergence ≤ 0.15. Aligned, eligible reads."),
            ("tas_category_counts", "Read fate by category (counts)",
             "Total simulated reads in this run, stacked by outcome category."),
            ("mean_tas_per_sample", "Mean TAS per sample",
             "Read-weighted mean Taxonomic Accuracy Score for each sample "
             "in this run."),
            ("recall_vs_fp", "Recall vs FP fraction",
             "One point per simulated taxon: classification rate (x) vs the fraction of its aligned, eligible "
             "reads that were FP_moderate/FP_severe (y)."),
            ("tas_category_pct", "Read fate by category (% of reads)",
             "Same breakdown as the counts figure, normalised to % of this "
             "run's total simulated reads."),
        ]
        for i, (key, title, tip) in enumerate(specs):
            box = QWidget()
            box_lay = QVBoxLayout(box)
            box_lay.setContentsMargins(2, 2, 2, 2)
            box_lay.setSpacing(2)
            lbl = QLabel(title)
            lbl.setStyleSheet("color: #90caf9; font-size: 8pt; font-weight: bold;")
            box_lay.addWidget(_with_help(lbl, "sim.scorecard"))
            fig = Figure(figsize=(5, 3.4), facecolor="#0d1220", layout="constrained")   # axis labels never clipped
            canvas = FigureCanvas(fig)
            canvas.setMinimumSize(380, 280)
            canvas.setToolTip(tip)
            canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
            box_lay.addWidget(canvas)
            self._figs[key] = fig
            self._canvases[key] = canvas
            self._grid.addWidget(box, i // 2, i % 2)

        self._placeholder.hide()

    # ── Public API ────────────────────────────────────────────────────────────

    def set_db(self, db, db_path: str = "") -> None:
        self._db = db
        self._db_path = db_path
        self.refresh()

    def refresh(self) -> None:
        if self._db is None or not self._db.has_simulation_data():
            self._summary_lbl.setText("")
            self._placeholder.show()
            for c in self._canvases.values():
                c.hide()
            return
        self._placeholder.hide()
        for c in self._canvases.values():
            c.show()

        summary = self._db.simulation_summary()
        agg = aggregate_simulation_summary(summary)
        self._summary_lbl.setText(scorecard_summary_text(agg))

        cross_method_csv = _find_classifier_tas_summary(self._db_path)
        self._render_recall_divergence(summary, cross_method_csv)
        self._render_tas_category_counts(summary)
        self._render_mean_tas_per_sample()
        self._render_recall_vs_fp(summary)
        self._render_tas_category_pct(summary)

    # ── Figures ───────────────────────────────────────────────────────────────

    def _style_ax(self, ax) -> None:
        ax.set_facecolor("#131a28")
        for sp in ax.spines.values():
            sp.set_color("#3a4a5e")
        ax.tick_params(colors="#c0d4e8", labelsize=7)
        ax.xaxis.label.set_color("#e6edf3")
        ax.yaxis.label.set_color("#e6edf3")
        ax.title.set_color("#e6edf3")
        ax.grid(True, alpha=0.12)

    def _render_recall_divergence(self, summary: Dict[str, Dict[str, object]],
                                   cross_method_csv: Optional[str]) -> None:
        fig = self._figs["recall_divergence"]
        fig.clear()
        ax = fig.add_subplot(111)
        self._style_ax(ax)

        from matplotlib.lines import Line2D
        legend_extra: list = []
        taxids = list(summary.keys())
        # SI1: x = mean LINEAGE recall (= mean TAS + divergence), the quantity the "TAS = recall - divergence" contours
        # assume; NOT the classification rate (summary["recall"]), which put a wrong-species point on the wrong contour.
        recalls = [lineage_recall_of(summary[t]) for t in taxids]
        never = [int(summary[t].get("n_never_aligned") or 0) > 0 for t in taxids]
        divs = [float(summary[t].get("divergence") or 0) for t in taxids]
        n_sim = [max(1, int(summary[t].get("n_simulated") or 1)) for t in taxids]
        max_n = max(n_sim) if n_sim else 1
        sizes = [20 + 180 * (n / max_n) ** 0.5 for n in n_sim]

        ax.fill_between([0.85, 1.02], -0.05, 0.15, color="#2ecc71", alpha=0.08, zorder=0)
        for tas_val in (0.9, 0.5, 0.0, -0.5):
            xs = [max(0.0, tas_val), 1.02]
            ys = [x - tas_val for x in xs]
            ax.plot(xs, ys, color="#3a4a5e", linewidth=0.7, linestyle="--", zorder=1)
            ax.annotate(f"TAS={tas_val:g}", (xs[-1], ys[-1]), fontsize=5.5,
                        color="#5a7090", xytext=(-32, 2), textcoords="offset points")

        ax.scatter(recalls, divs, s=sizes, c="#3498e0", alpha=0.75,
                   edgecolors="#0d1220", linewidths=0.5, zorder=3)
        if any(never):      # SI2: taxa that have reads which never aligned (not in the figures) get an orange ring
            ax.scatter([r for r, nv in zip(recalls, never) if nv], [d for d, nv in zip(divs, never) if nv],
                       s=[s_ + 40 for s_, nv in zip(sizes, never) if nv], facecolors="none", edgecolors="#f5b942",
                       linewidths=1.0, zorder=4, label="has never-aligned reads (not plotted)")
            legend_extra.append(Line2D([], [], marker="o", linestyle="none", markersize=5, markerfacecolor="none",
                                       markeredgecolor="#f5b942", label="has never-aligned reads (not plotted)"))
        ax.text(0.02, 0.98, "dot size ∝ simulated reads · over aligned, eligible reads", transform=ax.transAxes,
                fontsize=5.5, color="#7890a0", ha="left", va="top")

        if cross_method_csv:
            try:
                import csv as _csv
                with open(cross_method_csv, newline="", encoding="utf-8") as fh:
                    rows = list(_csv.DictReader(fh))
                other_x, other_y, other_lbl = [], [], []
                for r in rows:
                    if (r.get("method") or "").strip().lower() == "fillet":
                        continue
                    try:
                        other_x.append(float(r["recall_rightness"]))
                        other_y.append(float(r["fp_wrongness"]))
                        other_lbl.append(r.get("label") or r.get("method") or "")
                    except (KeyError, ValueError):
                        continue
                if other_x:
                    ax.scatter(other_x, other_y, s=30, c="#e08028", alpha=0.5,
                               marker="^", edgecolors="#0d1220", linewidths=0.4, zorder=2)
                    legend_extra.append(Line2D([], [], marker="^", linestyle="none", markersize=5,
                                               markerfacecolor="#e08028", markeredgecolor="#0d1220", alpha=0.7,
                                               label="other classifiers (context only)"))
            except Exception:
                pass  # cross-method overlay is best-effort only
        if legend_extra:
            # small fixed-size proxy markers (the scatter handles are drawn at data-point size) and theme-coloured text
            ax.legend(handles=legend_extra, fontsize=5.5, framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a",
                      labelcolor="#e6edf3", loc="upper right")

        ax.set_xlabel("Mean lineage recall")
        ax.set_ylabel("Divergence")
        ax.set_xlim(-0.05, 1.05)
        ax.set_ylim(-0.05, max(0.72, (max(divs) if divs else 0.1) * 1.15))
        self._canvases["recall_divergence"].draw()

    def _render_tas_category_counts(self, summary: Dict[str, Dict[str, object]]) -> None:
        fig = self._figs["tas_category_counts"]
        fig.clear()
        ax = fig.add_subplot(111)
        self._style_ax(ax)
        totals = {
            cat: sum(int(d.get(field) or 0) for d in summary.values())
            for cat, field in _CATEGORY_ORDER
        }
        bottom = 0.0
        for cat, _ in _CATEGORY_ORDER:
            v = totals[cat]
            if v <= 0:
                continue
            ax.bar([0], [v], bottom=bottom, width=_STACKED_BAR_WIDTH, color=_cat_color(cat),
                   label=cat, edgecolor="#0d1220", linewidth=0.4, hatch=_CATEGORY_HATCH.get(cat))
            bottom += v
        ax.set_xlim(-0.6, 0.6)
        ax.set_xticks([0])
        ax.set_xticklabels(["reads"])
        ax.set_ylabel("Reads")
        ax.legend(fontsize=5.5, framealpha=0.6, facecolor="#1c2536", labelcolor="#e6edf3",
                  edgecolor="#2c3a4a", loc="center left", bbox_to_anchor=(1.0, 0.5))
        self._canvases["tas_category_counts"].draw()

    def _render_mean_tas_per_sample(self) -> None:
        fig = self._figs["mean_tas_per_sample"]
        fig.clear()
        ax = fig.add_subplot(111)
        self._style_ax(ax)
        sample_ids = self._db.simulation_sample_ids()
        if not sample_ids:
            ax.text(0.5, 0.5, "No per-sample data", ha="center", va="center",
                    transform=ax.transAxes, color="#7890a0")
            ax.set_axis_off()
            self._canvases["mean_tas_per_sample"].draw()
            return
        values = []
        for sid in sample_ids:
            sd = self._db.simulation_summary(sample_id=sid)
            agg = aggregate_simulation_summary(sd)
            values.append(agg["mean_tas"])
        ax.bar(sample_ids, values, color="#3498e0", edgecolor="#0d1220", linewidth=0.4)
        ax.set_ylabel("Mean TAS")
        ax.set_xticks(range(len(sample_ids)))
        ax.set_xticklabels(sample_ids, rotation=30, ha="right", fontsize=6.5)
        ax.axhline(0.0, color="#7890a0", linewidth=0.6)
        self._canvases["mean_tas_per_sample"].draw()

    def _render_recall_vs_fp(self, summary: Dict[str, Dict[str, object]]) -> None:
        fig = self._figs["recall_vs_fp"]
        fig.clear()
        ax = fig.add_subplot(111)
        self._style_ax(ax)
        max_n_sim = max((int(d.get("n_simulated") or 1) for d in summary.values()), default=1)
        recalls, fp_fracs, sizes = [], [], []
        for d in summary.values():
            n_sim = max(1, int(d.get("n_simulated") or 1))
            # SI3: the FP fraction is over ELIGIBLE reads (n_simulated minus TN duplicates), like every other rate here
            n_elig = max(1, int(d.get("n_simulated") or 0) - int(d.get("n_TN") or 0))
            fp = int(d.get("n_FP_moderate") or 0) + int(d.get("n_FP_severe") or 0)
            recalls.append(float(d.get("recall") or 0))
            fp_fracs.append(fp / n_elig)
            sizes.append(20 + 180 * (n_sim / max(1, max_n_sim)) ** 0.5)
        ax.fill_between([0.7, 1.02], -0.02, 0.05, color="#2ecc71", alpha=0.08, zorder=0)
        ax.scatter(recalls, fp_fracs, s=sizes, c="#e74c3c", alpha=0.7,
                   edgecolors="#0d1220", linewidths=0.5, zorder=3)
        ax.text(0.02, 0.98, "dot size ∝ simulated reads", transform=ax.transAxes,
                fontsize=5.5, color="#7890a0", ha="left", va="top")
        ax.set_xlabel("Classification rate (aligned, eligible reads with any call)")
        ax.set_ylabel("FP fraction of aligned, eligible reads")
        ax.set_xlim(-0.05, 1.05)
        ax.set_ylim(-0.02, max(0.3, (max(fp_fracs) if fp_fracs else 0.1) * 1.15))
        self._canvases["recall_vs_fp"].draw()

    def _render_tas_category_pct(self, summary: Dict[str, Dict[str, object]]) -> None:
        fig = self._figs["tas_category_pct"]
        fig.clear()
        ax = fig.add_subplot(111)
        self._style_ax(ax)
        totals = {
            cat: sum(int(d.get(field) or 0) for d in summary.values())
            for cat, field in _CATEGORY_ORDER
        }
        grand_total = sum(totals.values()) or 1
        bottom = 0.0
        for cat, _ in _CATEGORY_ORDER:
            pct = 100.0 * totals[cat] / grand_total
            if pct <= 0:
                continue
            ax.bar([0], [pct], bottom=bottom, width=_STACKED_BAR_WIDTH, color=_cat_color(cat),
                   label=cat, edgecolor="#0d1220", linewidth=0.4, hatch=_CATEGORY_HATCH.get(cat))
            bottom += pct
        ax.set_xlim(-0.6, 0.6)
        ax.set_xticks([0])
        ax.set_xticklabels(["reads"])
        ax.set_ylabel("% of simulated reads")
        ax.set_ylim(0, 100)
        ax.legend(fontsize=5.5, framealpha=0.6, facecolor="#1c2536", labelcolor="#e6edf3",
                  edgecolor="#2c3a4a", loc="center left", bbox_to_anchor=(1.0, 0.5))
        self._canvases["tas_category_pct"].draw()


class FPExplorerPanel(QWidget):
    """FP Explorer (Item 7 Stage B): the core false-positive forensics view.

    Top: "magnets" table -- every CALLED taxon that absorbed FP reads,
    sorted by FP volume, each row annotated with which true (origin) taxa
    fed it. Middle: confusion bar chart for whichever magnet is selected --
    which origin taxa contributed its FP reads, and how many. Bottom: a
    paginated read-level table (individual read_id/true/called/category/
    recall/divergence/tas rows) for the selected magnet.
    """

    taxon_selected = Signal(str)

    _READ_PAGE_SIZE = 200

    # Display format for simulation_reads()'s per-read alignment metric
    # columns (None -- no matching read_assignment row -- is handled
    # separately in _load_read_page(), never reaches .format() as 0/0.0).
    _READ_METRIC_FMT = {
        "best_bitscore": "{:.1f}",
        "best_pident": "{:.2f}",
        "best_evalue": "{:.2e}",
        "best_qcov": "{:.3f}",
    }

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db = None
        self._db_path: str = ""
        self._magnets: List[dict] = []
        self._selected_called_taxid: Optional[str] = None
        self._read_offset = 0
        self._read_total = 0
        self._build_ui()

    def _build_ui(self) -> None:
        outer = QVBoxLayout(self)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(6)

        self._placeholder = QLabel(
            "No simulation data in this run.\nUse --simulation or fillet score-simulation."
        )
        self._placeholder.setAlignment(Qt.AlignCenter)
        self._placeholder.setStyleSheet("color: #666; font-size: 13px;")
        outer.addWidget(self._placeholder)

        splitter = QSplitter(Qt.Vertical)
        outer.addWidget(splitter, 1)

        # ── Magnets table ─────────────────────────────────────────────────────
        top = QWidget()
        top_lay = QVBoxLayout(top)
        top_lay.setContentsMargins(0, 0, 0, 0)
        top_lbl = QLabel("FP magnets — called taxa that absorbed false-positive reads")
        top_lbl.setStyleSheet("color: #90caf9; font-size: 8pt; font-weight: bold;")
        top_lay.addWidget(_with_help(top_lbl, "sim.fp_magnets"))
        self._magnets_table = QTableWidget()
        self._magnets_cols = [
            ("Called taxon", "FP calls this taxon absorbed -- click a row to see its confusion "
                              "breakdown and individual reads below."),
            ("FP severe", "Reads called here that are genuinely wrong -- different phylum/kingdom "
                          "from their true origin."),
            ("FP moderate", "Reads called here that are off-lineage but stay within the same "
                            "order/class as their true origin."),
            ("Total FP", "FP severe + FP moderate for this called taxon."),
            ("Specificity", "How many of this magnet's FP reads named a concrete wrong species "
                            "(\"species\") vs stopped at a vaguer wrong ancestor (\"ancestral\") -- "
                            "see fp_specificity() in simulation.py."),
            ("Origin taxa", "Which TRUE (simulated) taxa's reads ended up FP-called here, and how many."),
        ]
        self._magnets_table.setColumnCount(len(self._magnets_cols))
        self._magnets_table.setHorizontalHeaderLabels([c[0] for c in self._magnets_cols])
        for col, (_, tip) in enumerate(self._magnets_cols):
            item = self._magnets_table.horizontalHeaderItem(col)
            if item is not None:
                item.setToolTip(tip)
        self._magnets_table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self._magnets_table.horizontalHeader().setStretchLastSection(True)
        self._magnets_table.setSelectionBehavior(QTableWidget.SelectRows)
        self._magnets_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._magnets_table.setAlternatingRowColors(True)
        self._magnets_table.setSortingEnabled(True)
        self._magnets_table.setColumnWidth(0, 200)
        self._magnets_table.setColumnWidth(1, 80)
        self._magnets_table.setColumnWidth(2, 90)
        self._magnets_table.setColumnWidth(3, 80)
        self._magnets_table.setColumnWidth(4, 130)
        fit_header_widths(self._magnets_table)
        self._magnets_table.cellClicked.connect(self._on_magnet_clicked)
        top_lay.addWidget(self._magnets_table)
        splitter.addWidget(top)

        # ── Confusion chart + Origin-vs-Called comparison ────────────────────
        mid = QSplitter(Qt.Horizontal)

        mid_left = QWidget()
        mid_left_lay = QVBoxLayout(mid_left)
        mid_left_lay.setContentsMargins(0, 0, 0, 0)
        self._chart_lbl = QLabel("Confusion breakdown — select a magnet above")
        self._chart_lbl.setStyleSheet("color: #90caf9; font-size: 8pt; font-weight: bold;")
        mid_left_lay.addWidget(_with_help(self._chart_lbl, "sim.fp_confusion"))
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
        self._confusion_fig = Figure(figsize=(6, 2.6), facecolor="#0d1220")
        self._confusion_canvas = FigureCanvas(self._confusion_fig)
        self._confusion_canvas.setMinimumHeight(180)
        self._confusion_canvas.setToolTip(
            "For the selected called taxon, how many FP reads came from each true "
            "(simulated) origin taxon -- i.e. which real organisms this taxon is a "
            "false-positive magnet for."
        )
        mid_left_lay.addWidget(self._confusion_canvas)
        mid.addWidget(mid_left)

        mid_right = QWidget()
        mid_right_lay = QVBoxLayout(mid_right)
        mid_right_lay.setContentsMargins(0, 0, 0, 0)
        self._compare_lbl = QLabel("Origin vs Called — select a magnet above")
        self._compare_lbl.setStyleSheet("color: #90caf9; font-size: 8pt; font-weight: bold;")
        mid_right_lay.addWidget(_with_help(self._compare_lbl, "sim.fp_origin_called"))
        self._compare_table = QTableWidget()
        self._compare_table.setColumnCount(3)
        self._compare_table.setHorizontalHeaderLabels(["Metric", "Origin (true)", "Called (FP)"])
        self._compare_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self._compare_table.horizontalHeader().setMinimumSectionSize(64)   # "Metric" must not be cut in a narrow window
        self._compare_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self._compare_table.horizontalHeader().setSectionResizeMode(2, QHeaderView.ResizeToContents)
        self._compare_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._compare_table.setAlternatingRowColors(True)
        self._compare_table.setToolTip(
            "Side-by-side taxon metrics for the true (simulated) origin vs the taxon "
            "the reads were actually called as -- helps explain why the classifier "
            "preferred the wrong call (e.g. far more reference accessions, higher "
            "identity, or better breadth on the called taxon than the true origin)."
        )
        mid_right_lay.addWidget(self._compare_table)
        mid.addWidget(mid_right)
        mid.setStretchFactor(0, 3)
        mid.setStretchFactor(1, 2)
        splitter.addWidget(mid)

        # ── Read-level drill-down ─────────────────────────────────────────────
        bottom = QWidget()
        bottom_lay = QVBoxLayout(bottom)
        bottom_lay.setContentsMargins(0, 0, 0, 0)
        read_hdr = QHBoxLayout()
        self._reads_lbl = QLabel("Reads")
        self._reads_lbl.setStyleSheet("color: #90caf9; font-size: 8pt; font-weight: bold;")
        read_hdr.addWidget(self._reads_lbl)
        read_hdr.addWidget(ExplainerButton("sim.fp_reads"))
        read_hdr.addStretch()
        self._prev_btn = QPushButton("◀ Prev")
        self._prev_btn.setFixedHeight(20)
        self._prev_btn.setEnabled(False)
        self._prev_btn.clicked.connect(self._on_prev_page)
        read_hdr.addWidget(self._prev_btn)
        self._page_lbl = QLabel("")
        self._page_lbl.setStyleSheet("color: #7890a0; font-size: 8pt;")
        read_hdr.addWidget(self._page_lbl)
        self._next_btn = QPushButton("Next ▶")
        self._next_btn.setFixedHeight(20)
        self._next_btn.setEnabled(False)
        self._next_btn.clicked.connect(self._on_next_page)
        read_hdr.addWidget(self._next_btn)
        bottom_lay.addLayout(read_hdr)

        self._reads_table = QTableWidget()
        # "True species"/"Called species" resolve simulation_reads()'s joined
        # true_name/called_name -- raw taxids alone gave no way to tell what
        # was actually miscalled without a second lookup. best_* columns
        # surface the per-read alignment evidence (from the matching
        # read_assignment row's payload_json, when one exists) so a reviewer
        # can see WHY a read won a given call, not just which taxa were
        # involved.
        # "inspect" is a synthetic last column (no matching simulation_reads()
        # key) -- _load_read_page() special-cases it to place a per-row
        # button instead of a text item, see _on_inspect_read_clicked().
        self._read_cols = [
            "read_id", "sample_id", "true_name", "true_taxid", "called_name", "called_taxid",
            "category", "lineage_recall", "lineage_divergence", "tas",
            "best_bitscore", "best_pident", "best_evalue", "best_qcov", "best_subject_id",
            "inspect",
        ]
        self._reads_table.setColumnCount(len(self._read_cols))
        self._reads_table.setHorizontalHeaderLabels([
            "Read ID", "Sample", "True species", "True taxid", "Called species", "Called taxid",
            "Category", "Recall", "Divergence", "TAS",
            "Bitscore", "%Identity", "E-value", "Query cov", "Subject acc", "Alignment",
        ])
        self._reads_table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self._reads_table.horizontalHeader().setStretchLastSection(True)
        fit_header_widths(self._reads_table, {c: 90 for c in range(len(self._read_cols))})
        self._reads_table.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._reads_table.setSelectionBehavior(QTableWidget.SelectRows)
        self._reads_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._reads_table.setAlternatingRowColors(True)
        self._reads_table.cellClicked.connect(self._on_read_row_clicked)
        bottom_lay.addWidget(self._reads_table)

        # ── Alignment inspector (collapsible) ────────────────────────────────
        # A full read table + alignment display is too large to inline per
        # row -- clicking a row's "Inspect" button expands this single shared
        # panel (reused, not rebuilt, across clicks) and jumps straight to
        # that read, instead of embedding a widget per row.
        self._align_header_btn = QPushButton("▸ Alignment inspector (select a read to view)")
        self._align_header_btn.setCheckable(True)
        self._align_header_btn.setFlat(True)
        self._align_header_btn.setStyleSheet(
            "text-align: left; color: #90caf9; font-size: 8pt; font-weight: bold; "
            "border: none; padding: 2px 0;"
        )
        self._align_header_btn.toggled.connect(self._on_align_header_toggled)
        _ah = QHBoxLayout()
        _ah.addWidget(self._align_header_btn, 1)
        _ah.addWidget(ExplainerButton("alignment.window"))
        bottom_lay.addLayout(_ah)

        from .alignment_panel import AlignmentViewerPanel
        self._align_panel = AlignmentViewerPanel()
        self._align_panel.load_finished.connect(self._on_align_panel_loaded)
        self._align_panel.setMinimumHeight(260)
        self._align_panel.hide()
        bottom_lay.addWidget(self._align_panel)
        self._align_panel_loaded_taxid: Optional[str] = None
        self._align_pending_focus_read_id: Optional[str] = None

        splitter.addWidget(bottom)

        splitter.setStretchFactor(0, 2)
        splitter.setStretchFactor(1, 1)
        splitter.setStretchFactor(2, 2)

        self._placeholder.hide()

    # ── Public API ────────────────────────────────────────────────────────────

    def set_db(self, db, db_path: str = "") -> None:
        self._db = db
        self._db_path = db_path
        self.refresh()

    def refresh(self) -> None:
        # A stale alignment-inspector selection (from a previously open DB)
        # must not silently carry over -- a new DB's taxids are unrelated.
        self._align_panel_loaded_taxid = None
        self._align_pending_focus_read_id = None
        self._align_panel.clear()
        self._align_header_btn.setChecked(False)

        if self._db is None or not self._db.has_simulation_data():
            self._placeholder.show()
            self._magnets_table.setRowCount(0)
            self._confusion_fig.clear()
            self._confusion_canvas.draw()
            self._compare_table.setRowCount(0)
            self._reads_table.setRowCount(0)
            return
        self._placeholder.hide()
        self._populate_magnets_table()
        self._selected_called_taxid = None
        self._confusion_fig.clear()
        self._confusion_canvas.draw()
        self._compare_table.setRowCount(0)
        self._compare_lbl.setText("Origin vs Called — select a magnet above")
        self._reads_table.setRowCount(0)
        self._page_lbl.setText("")
        self._prev_btn.setEnabled(False)
        self._next_btn.setEnabled(False)

    # ── Magnets table ─────────────────────────────────────────────────────────

    def _populate_magnets_table(self) -> None:
        confusion_rows = self._db.fp_confusion_summary()
        magnets: Dict[str, dict] = {}
        for r in confusion_rows:
            ct = str(r["called_taxid"])
            m = magnets.setdefault(ct, {
                "called_taxid": ct, "called_name": r.get("called_name") or ct,
                "FP_severe": 0, "FP_moderate": 0, "n_species": 0, "n_ancestral": 0, "origins": {},
            })
            cat = r["category"]
            if cat in ("FP_severe", "FP_moderate"):
                m[cat] += int(r["n"])
            specificity = r.get("fp_specificity")
            if specificity == "species":
                m["n_species"] += int(r["n"])
            elif specificity == "ancestral":
                m["n_ancestral"] += int(r["n"])
            true_taxid = str(r["true_taxid"])
            origin = m["origins"].setdefault(
                true_taxid,
                {"true_taxid": true_taxid, "true_name": r.get("true_name") or true_taxid, "n": 0},
            )
            origin["n"] += int(r["n"])

        self._magnets = sorted(
            magnets.values(), key=lambda m: -(m["FP_severe"] + m["FP_moderate"])
        )

        self._magnets_table.setSortingEnabled(False)
        self._magnets_table.setRowCount(len(self._magnets))
        for row, m in enumerate(self._magnets):
            total = m["FP_severe"] + m["FP_moderate"]
            origins_sorted = sorted(m["origins"].values(), key=lambda o: -o["n"])
            origins_str = ", ".join(f"{o['true_name']} ({o['n']:,})" for o in origins_sorted)

            item_name = QTableWidgetItem(m["called_name"])
            item_name.setData(Qt.UserRole, m["called_taxid"])
            self._magnets_table.setItem(row, 0, item_name)

            item_severe = _NumericTableItem(m["FP_severe"])
            item_severe.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self._magnets_table.setItem(row, 1, item_severe)

            item_mod = _NumericTableItem(m["FP_moderate"])
            item_mod.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self._magnets_table.setItem(row, 2, item_mod)

            item_total = _NumericTableItem(total)
            item_total.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self._magnets_table.setItem(row, 3, item_total)

            n_spec_known = m["n_species"] + m["n_ancestral"]
            if n_spec_known:
                pct_species = 100 * m["n_species"] / n_spec_known
                spec_str = f"{m['n_species']:,} species / {m['n_ancestral']:,} ancestral ({pct_species:.0f}% species)"
            else:
                spec_str = "—"
            item_spec = QTableWidgetItem(spec_str)
            item_spec.setToolTip(spec_str)
            self._magnets_table.setItem(row, 4, item_spec)

            item_origins = QTableWidgetItem(origins_str)
            item_origins.setToolTip(origins_str)
            self._magnets_table.setItem(row, 5, item_origins)
        self._magnets_table.setSortingEnabled(True)

    def _on_magnet_clicked(self, row: int, _col: int) -> None:
        item = self._magnets_table.item(row, 0)
        if item is None:
            return
        called_taxid = item.data(Qt.UserRole)
        if not called_taxid:
            return
        self._selected_called_taxid = str(called_taxid)
        self.taxon_selected.emit(self._selected_called_taxid)
        self._render_confusion_chart()
        magnet = next(
            (m for m in self._magnets if m["called_taxid"] == self._selected_called_taxid), None
        )
        top_origin = None
        if magnet is not None and magnet["origins"]:
            top_origin = max(magnet["origins"].values(), key=lambda o: o["n"])
        self._render_origin_vs_called(
            top_origin["true_taxid"] if top_origin else None, top_origin["true_name"] if top_origin else None,
        )
        self._read_offset = 0
        self._load_read_page()

    # ── Confusion chart ───────────────────────────────────────────────────────

    def _render_confusion_chart(self) -> None:
        magnet = next(
            (m for m in self._magnets if m["called_taxid"] == self._selected_called_taxid), None
        )
        self._confusion_fig.clear()
        if magnet is None:
            self._confusion_canvas.draw()
            return
        ax = self._confusion_fig.add_subplot(111)
        ax.set_facecolor("#131a28")
        for sp in ax.spines.values():
            sp.set_color("#3a4a5e")
        ax.tick_params(colors="#c0d4e8", labelsize=7)
        ax.title.set_color("#e6edf3")

        origins_sorted = sorted(magnet["origins"].values(), key=lambda o: -o["n"])[:15]
        names = [o["true_name"][:28] for o in origins_sorted]
        counts = [o["n"] for o in origins_sorted]
        y = list(range(len(names)))
        ax.barh(y, counts, color="#e08028", edgecolor="#0d1220", linewidth=0.4)
        ax.set_yticks(y)
        ax.set_yticklabels(names, fontsize=6.5, color="#e6edf3")
        ax.invert_yaxis()
        ax.set_xlabel("FP reads", fontsize=7, color="#e6edf3")
        ax.set_title(f"{magnet['called_name']} — called-as-FP by origin taxon", fontsize=8)
        ax.grid(axis="x", alpha=0.15)
        self._confusion_fig.tight_layout()
        self._confusion_canvas.draw()
        self._chart_lbl.setText(f"Confusion breakdown — {magnet['called_name']}")

    # ── Origin vs Called comparison ──────────────────────────────────────────

    def _render_origin_vs_called(self, origin_taxid: Optional[str], origin_name: Optional[str]) -> None:
        self._compare_table.setRowCount(0)
        if self._selected_called_taxid is None or origin_taxid is None:
            self._compare_lbl.setText("Origin vs Called — select a magnet above")
            return
        called_metrics = self._db.taxon_metrics(self._selected_called_taxid)
        origin_metrics = self._db.taxon_metrics(origin_taxid)
        called_name = called_metrics["name"] if called_metrics else self._selected_called_taxid
        origin_name = origin_metrics["name"] if origin_metrics else (origin_name or origin_taxid)
        label_text = f"Origin vs Called — {origin_name} → {called_name}"
        missing = [n for n, m in ((origin_name, origin_metrics), (called_name, called_metrics)) if m is None]
        if missing:
            label_text += (
                f"  (no per-taxon summary for {' or '.join(missing)} -- too few reads to be "
                "reported as its own taxon; metrics below show —)"
            )
        self._compare_lbl.setText(label_text)

        self._compare_table.setRowCount(len(_ORIGIN_VS_CALLED_FIELDS))
        for row, (field, label, fmt) in enumerate(_ORIGIN_VS_CALLED_FIELDS):
            item_label = QTableWidgetItem(label)
            self._compare_table.setItem(row, 0, item_label)

            origin_val = origin_metrics.get(field) if origin_metrics else None
            called_val = called_metrics.get(field) if called_metrics else None
            item_origin = QTableWidgetItem(fmt.format(origin_val) if origin_val is not None else "—")
            item_origin.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self._compare_table.setItem(row, 1, item_origin)

            item_called = QTableWidgetItem(fmt.format(called_val) if called_val is not None else "—")
            item_called.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self._compare_table.setItem(row, 2, item_called)

        # Evidence tier (the same symbols as the tree badges): weakest tier over the taxon's samples.
        from .. import tier_symbols as _ts
        row = len(_ORIGIN_VS_CALLED_FIELDS)
        self._compare_table.setRowCount(row + 1)
        _lbl = QTableWidgetItem("Evidence tier (T1 strongest, T6 flagged)")
        _lbl.setToolTip("Weakest evidence tier over the taxon's samples; a tally of evidence lines, not an authenticity verdict.")
        self._compare_table.setItem(row, 0, _lbl)
        for col, tx in ((1, origin_taxid), (2, self._selected_called_taxid)):
            t = _worst_evidence_tier(self._db, str(tx), getattr(self, "_user_t6", None))
            it = QTableWidgetItem(f"T{t}" if t is not None else "—")
            it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            if t is not None and (t in (1, 2, 3, 4, 5, 6)):
                it.setIcon(_ts.tier_icon(t, 14))
            self._compare_table.setItem(row, col, it)

    # ── Read-level drill-down ────────────────────────────────────────────────

    def _load_read_page(self) -> None:
        if self._selected_called_taxid is None:
            return
        self._read_total = self._db.simulation_reads_count(
            called_taxid=self._selected_called_taxid, categories=("FP_moderate", "FP_severe"),
        )
        rows = self._db.simulation_reads(
            called_taxid=self._selected_called_taxid, categories=("FP_moderate", "FP_severe"),
            limit=self._READ_PAGE_SIZE, offset=self._read_offset,
        )
        self._reads_table.setRowCount(len(rows))
        for row, r in enumerate(rows):
            for col, key in enumerate(self._read_cols):
                if key == "inspect":
                    btn = QPushButton("Inspect")
                    btn.setFixedHeight(18)
                    btn.setToolTip(
                        "Open this read in the alignment inspector (query/subject "
                        "alignment, damage highlighting)."
                    )
                    btn.clicked.connect(lambda _checked=False, _r=r: self._on_inspect_read_clicked(_r))
                    self._reads_table.setCellWidget(row, col, btn)
                    continue
                val = r.get(key)
                if key in ("lineage_recall", "lineage_divergence", "tas"):
                    text = f"{float(val or 0):.3f}"
                elif key in self._READ_METRIC_FMT:
                    # None (no matching read_assignment row -- e.g. a read
                    # dropped after simulation grading) must read as "no
                    # data available", not a misleading 0/0.0.
                    text = "—" if val is None else self._READ_METRIC_FMT[key].format(val)
                else:
                    text = str(val or "")
                self._reads_table.setItem(row, col, QTableWidgetItem(text))

        start = self._read_offset + 1 if self._read_total else 0
        end = min(self._read_offset + len(rows), self._read_total)
        self._page_lbl.setText(f"{start}-{end} of {self._read_total:,}")
        self._prev_btn.setEnabled(self._read_offset > 0)
        self._next_btn.setEnabled(self._read_offset + len(rows) < self._read_total)

    def _on_prev_page(self) -> None:
        self._read_offset = max(0, self._read_offset - self._READ_PAGE_SIZE)
        self._load_read_page()

    def _on_next_page(self) -> None:
        self._read_offset += self._READ_PAGE_SIZE
        self._load_read_page()

    def _on_read_row_clicked(self, row: int, _col: int) -> None:
        true_col = self._read_cols.index("true_taxid")
        item = self._reads_table.item(row, true_col)
        if item is not None and item.text():
            self.taxon_selected.emit(item.text())
            self._render_origin_vs_called(item.text(), None)

    # ── Alignment inspector ──────────────────────────────────────────────────

    def _on_align_header_toggled(self, checked: bool) -> None:
        arrow = "▾" if checked else "▸"
        text = self._align_header_btn.text()
        self._align_header_btn.setText(arrow + text[1:])
        self._align_panel.setVisible(checked)

    def _show_alignment_inspector(self) -> None:
        if not self._align_header_btn.isChecked():
            self._align_header_btn.setChecked(True)  # triggers _on_align_header_toggled

    def _on_inspect_read_clicked(self, row_data: dict) -> None:
        """Expand the alignment-inspector panel and jump straight to this
        row's read -- reuses AlignmentViewerPanel (taxon-scoped, loads all
        reads for [called_taxid]) rather than a per-row embedded widget,
        since a full read table + alignment display is too large to inline.
        """
        called_taxid = row_data.get("called_taxid")
        read_id = row_data.get("read_id")
        if not called_taxid or not read_id:
            return
        called_taxid = str(called_taxid)
        read_id = str(read_id)
        self._show_alignment_inspector()
        if self._align_panel_loaded_taxid == called_taxid:
            # Already scoped to this taxon -- reads are loaded, jump directly.
            self._align_panel.find_by_id(read_id)
            return
        self._align_panel_loaded_taxid = called_taxid
        self._align_pending_focus_read_id = read_id
        called_name = row_data.get("called_name") or called_taxid
        self._align_panel.load_reads([called_taxid], called_name, self._db)

    def _on_align_panel_loaded(self) -> None:
        """load_reads() is asynchronous (QThread worker) -- jump to the
        requested read only once its reads have actually finished loading."""
        if self._align_pending_focus_read_id:
            self._align_panel.find_by_id(self._align_pending_focus_read_id)
            self._align_pending_focus_read_id = None


class _NumericTableItem(QTableWidgetItem):
    """QTableWidgetItem that sorts numerically instead of alphabetically."""

    def __init__(self, value: int):
        super().__init__(f"{value:,}")
        self._value = value

    def __lt__(self, other):
        if isinstance(other, _NumericTableItem):
            return self._value < other._value
        return super().__lt__(other)


class SeverityBreakdownPanel(QWidget):
    """Severity Breakdown (Item 7 Stage C): segments all FP reads by the
    taxonomic distance of the error -- genus-level, family/order/class,
    phylum+ (severe), or no shared rank at all -- using the SAME rank
    buckets simulation.py's categorize_call() checks, via
    ViewerDB.lca_rank_between(). A severity band here means exactly what it
    means in the per-read category, just aggregated across every
    FP-contributing true→called pair in this run. (Called "band", not "tier":
    tier is reserved for the evidence tiers T1 to T6 drawn on the tree.)
    """

    pair_selected = Signal(str, str)  # (true_taxid, called_taxid)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db = None
        self._build_ui()

    def _build_ui(self) -> None:
        outer = QVBoxLayout(self)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(6)

        self._placeholder = QLabel(
            "No simulation data in this run.\nUse --simulation or fillet score-simulation."
        )
        self._placeholder.setAlignment(Qt.AlignCenter)
        self._placeholder.setStyleSheet("color: #666; font-size: 13px;")
        outer.addWidget(self._placeholder)

        self._summary_lbl = QLabel("")
        self._summary_lbl.setStyleSheet("color: palette(window-text); font-size: 9pt; padding: 4px;")
        self._summary_lbl.setWordWrap(True)
        outer.addWidget(self._summary_lbl)

        splitter = QSplitter(Qt.Horizontal)
        outer.addWidget(splitter, 1)

        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
        self._fig = Figure(figsize=(5, 3.4), facecolor="#0d1220")
        self._canvas = FigureCanvas(self._fig)
        self._canvas.setMinimumSize(320, 260)
        self._canvas.setToolTip(
            "FP reads grouped by how taxonomically distant the error is: "
            "genus-level (sister species/genus), family/order/class "
            "(same broader clade), phylum+ (severe, essentially unrelated), "
            "or no shared rank found in the loaded taxonomy."
        )
        splitter.addWidget(self._canvas)

        table_host = QWidget()
        table_lay = QVBoxLayout(table_host)
        table_lay.setContentsMargins(0, 0, 0, 0)
        table_lbl = QLabel("Top true→called pairs per severity band")
        table_lbl.setStyleSheet("color: #90caf9; font-size: 8pt; font-weight: bold;")
        table_lay.addWidget(_with_help(table_lbl, "sim.severity"))
        self._pairs_table = QTableWidget()
        self._pairs_table.setColumnCount(4)
        self._pairs_table.setHorizontalHeaderLabels(["Severity band", "True (origin)", "Called (FP)", "Reads"])
        self._pairs_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Interactive)
        self._pairs_table.setColumnWidth(0, 130)
        self._pairs_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self._pairs_table.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch)
        self._pairs_table.horizontalHeader().setSectionResizeMode(3, QHeaderView.ResizeToContents)
        self._pairs_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._pairs_table.setAlternatingRowColors(True)
        self._pairs_table.setSelectionBehavior(QTableWidget.SelectRows)
        self._pairs_table.cellClicked.connect(self._on_pair_clicked)
        table_lay.addWidget(self._pairs_table)
        splitter.addWidget(table_host)
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 2)

        self._pairs: List[dict] = []
        self._placeholder.hide()

    # ── Public API ────────────────────────────────────────────────────────────

    def set_db(self, db, db_path: str = "") -> None:
        self._db = db
        self.refresh()

    def refresh(self) -> None:
        if self._db is None or not self._db.has_simulation_data():
            self._placeholder.show()
            self._summary_lbl.setText("")
            self._fig.clear()
            self._canvas.draw()
            self._pairs_table.setRowCount(0)
            return
        self._placeholder.hide()
        self._compute_and_render()

    # ── Computation + rendering ──────────────────────────────────────────────

    def _compute_and_render(self) -> None:
        confusion_rows = self._db.fp_confusion_summary()
        # Bulk-resolve every pair's LCA rank from ONE cached in-memory taxon
        # map instead of one lca_rank_between() call (and formerly one SQL
        # round-trip per lineage hop) per pair -- real production files can
        # have thousands of distinct confusion pairs (7,341 measured on
        # garg_varlen.fillet), and the old per-pair-query approach measured
        # ~14ms/pair there, over 100 seconds of a dead GUI freeze with no
        # window ever shown (see viewer_sqlite.ViewerDB.lca_ranks_bulk()).
        pair_ids = [(str(r["true_taxid"]), str(r["called_taxid"])) for r in confusion_rows]
        ranks = self._db.lca_ranks_bulk(pair_ids)

        tier_totals = {t: 0 for t in _SEVERITY_TIER_ORDER}
        pairs: List[dict] = []
        for r, (true_taxid, called_taxid) in zip(confusion_rows, pair_ids):
            n = int(r["n"])
            tier = _severity_tier(ranks.get((true_taxid, called_taxid)), r.get("category"))
            tier_totals[tier] += n
            pairs.append({
                "tier": tier, "true_taxid": true_taxid, "called_taxid": called_taxid,
                "true_name": r.get("true_name") or true_taxid,
                "called_name": r.get("called_name") or called_taxid, "n": n,
            })
        self._pairs = sorted(pairs, key=lambda p: -p["n"])

        grand_total = sum(tier_totals.values())
        self._summary_lbl.setText(
            f"{grand_total:,} FP reads across {len(pairs)} true→called pairs, by taxonomic "
            f"distance of the error."
        )

        self._fig.clear()
        ax = self._fig.add_subplot(111)
        ax.set_facecolor("#131a28")
        for sp in ax.spines.values():
            sp.set_color("#3a4a5e")
        ax.tick_params(colors="#c0d4e8", labelsize=7)
        tiers = [t for t in _SEVERITY_TIER_ORDER if tier_totals[t] > 0]
        counts = [tier_totals[t] for t in tiers]
        colors = [_SEVERITY_TIER_COLORS[t] for t in tiers]
        ax.bar(tiers, counts, color=colors, edgecolor="#0d1220", linewidth=0.4)
        ax.set_ylabel("FP reads", fontsize=7, color="#e6edf3")
        ax.set_xticks(range(len(tiers)))
        ax.set_xticklabels(tiers, rotation=15, ha="right", fontsize=6.5, color="#e6edf3")
        ax.grid(axis="y", alpha=0.15)
        self._fig.tight_layout()
        self._canvas.draw()

        self._pairs_table.setSortingEnabled(False)
        top_pairs = self._pairs[:_MAX_PAIR_ROWS]
        if len(self._pairs) > _MAX_PAIR_ROWS:
            self._summary_lbl.setText(
                self._summary_lbl.text()
                + f" The table lists the top {_MAX_PAIR_ROWS} of {len(self._pairs):,} pairs; the chart counts all of them.")
        self._pairs_table.setRowCount(len(top_pairs))
        for row, p in enumerate(top_pairs):
            item_tier = QTableWidgetItem(p["tier"])
            item_tier.setData(Qt.UserRole, p["true_taxid"])
            item_tier.setData(Qt.UserRole + 1, p["called_taxid"])
            self._pairs_table.setItem(row, 0, item_tier)
            self._pairs_table.setItem(row, 1, QTableWidgetItem(p["true_name"]))
            self._pairs_table.setItem(row, 2, QTableWidgetItem(p["called_name"]))
            item_n = _NumericTableItem(p["n"])
            item_n.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self._pairs_table.setItem(row, 3, item_n)
        self._pairs_table.setSortingEnabled(True)

    def _on_pair_clicked(self, row: int, _col: int) -> None:
        item = self._pairs_table.item(row, 0)
        if item is None:
            return
        true_taxid = item.data(Qt.UserRole)
        called_taxid = item.data(Qt.UserRole + 1)
        if true_taxid and called_taxid:
            self.pair_selected.emit(str(true_taxid), str(called_taxid))


class CrossScenarioPanel(QWidget):
    """Cross-Scenario comparison (Item 7 Stage D, stretch): load additional
    .fillet files and compare their run-level simulation accuracy against
    the currently-open one. No cross-linking to the main tree -- taxa from a
    different project's taxonomy may not exist in the currently-loaded one.
    """

    _METRIC_COLS = [
        ("n_taxa", "Taxa", "{:,.0f}"),
        ("total_sim", "Sim. reads", "{:,.0f}"),
        ("overall_recall", "Recall", "{:.3f}"),
        ("mean_div", "Mean divergence", "{:.3f}"),
        ("mean_tas", "Mean TAS", "{:.3f}"),
        ("fp_fraction", "FP fraction", "{:.3f}"),
    ]
    # SI3: the denominators, stated once (header tooltips): everything is over aligned, eligible reads
    _METRIC_TIPS = {
        "Recall": "Classification rate: share of aligned (eligible) reads that got any call. Not lineage recall.",
        "Mean TAS": "Read-weighted mean TAS over aligned (eligible) reads; never-aligned reads are not included.",
        "FP fraction": "FP_moderate + FP_severe reads as a share of aligned (eligible) reads (TN duplicates excluded).",
    }

    def __init__(self, parent=None):
        super().__init__(parent)
        self._current_db = None
        self._current_db_path: str = ""
        self._scenarios: List[dict] = []  # [{label, path, agg}]
        self._build_ui()

    def _build_ui(self) -> None:
        outer = QVBoxLayout(self)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(6)

        hdr = QHBoxLayout()
        hdr_lbl = QLabel("Cross-scenario comparison — add other .fillet files to compare accuracy")
        hdr_lbl.setStyleSheet("color: #90caf9; font-size: 8pt; font-weight: bold;")
        hdr.addWidget(hdr_lbl)
        hdr.addWidget(ExplainerButton("sim.cross_scenario"))
        hdr.addStretch()
        self._add_btn = QPushButton("Add .fillet file…")
        self._add_btn.clicked.connect(self._on_add_clicked)
        hdr.addWidget(self._add_btn)
        self._remove_btn = QPushButton("Remove selected")
        self._remove_btn.clicked.connect(self._on_remove_clicked)
        hdr.addWidget(self._remove_btn)
        outer.addLayout(hdr)

        splitter = QSplitter(Qt.Horizontal)
        outer.addWidget(splitter, 1)

        self._table = QTableWidget()
        cols = ["Scenario"] + [label for _, label, _ in self._METRIC_COLS]
        self._table.setColumnCount(len(cols))
        self._table.setHorizontalHeaderLabels(cols)
        for i, name in enumerate(cols):
            hi = self._table.horizontalHeaderItem(i)
            if hi is not None and name in self._METRIC_TIPS:
                hi.setToolTip(self._METRIC_TIPS[name])
        self._table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        for i in range(1, len(cols)):
            self._table.horizontalHeader().setSectionResizeMode(i, QHeaderView.ResizeToContents)
        self._table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.setSelectionBehavior(QTableWidget.SelectRows)
        self._table.setToolTip(
            "One row per loaded scenario -- the currently-open file plus any "
            "additional .fillet files added via 'Add .fillet file…', each "
            "summarised with the same run-level formula as the Scorecard tab."
        )
        splitter.addWidget(self._table)

        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
        self._fig = Figure(figsize=(5, 3.4), facecolor="#0d1220")
        self._canvas = FigureCanvas(self._fig)
        self._canvas.setMinimumSize(320, 260)
        self._canvas.setToolTip("Mean TAS per loaded scenario.")
        splitter.addWidget(self._canvas)
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 2)

    # ── Public API ────────────────────────────────────────────────────────────

    def set_db(self, db, db_path: str = "") -> None:
        # Drop the previous "current file" row (if any) and re-add the newly
        # opened one, so switching the main window's DB doesn't leave a
        # stale duplicate row behind; explicitly-added scenarios persist.
        self._scenarios = [s for s in self._scenarios if not s.get("is_current")]
        self._current_db = db
        self._current_db_path = db_path
        if db is not None and db.has_simulation_data():
            self._scenarios.insert(0, self._make_scenario_entry(db, db_path, is_current=True))
        self._render()

    def refresh(self) -> None:
        self._render()

    # ── Scenario management ───────────────────────────────────────────────────

    def _make_scenario_entry(self, db, path: str, is_current: bool = False) -> dict:
        summary = db.simulation_summary()
        agg = aggregate_simulation_summary(summary)
        # SI3: over ELIGIBLE reads (total simulated minus TN duplicates), the same denominator as the recall / TAS columns
        eligible = agg.get("n_eligible") or 0
        fp_fraction = (agg["total_fp"] / eligible) if eligible > 0 else 0.0
        label = os.path.basename(path) if path else "(unsaved)"
        if is_current:
            label += " (current)"
        return {"label": label, "path": path, "is_current": is_current,
                "agg": {**agg, "fp_fraction": fp_fraction}}

    def _on_add_clicked(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Add .fillet file for comparison", "",
                                               "Fillet database (*.fillet);;All files (*)")
        if path:
            self.add_scenario_from_path(path)

    def add_scenario_from_path(self, path: str) -> bool:
        """Open `path` as a read-only ViewerDB and add it as a comparison
        scenario. Returns False (and shows no row) if the file has no
        simulation data to compare. Split out from _on_add_clicked so tests
        can add scenarios without driving a real file dialog."""
        from ..viewer_sqlite import ViewerDB
        db = ViewerDB(path)
        if not db.has_simulation_data():
            return False
        self._scenarios.append(self._make_scenario_entry(db, path))
        self._render()
        return True

    def _on_remove_clicked(self) -> None:
        rows = sorted({idx.row() for idx in self._table.selectedIndexes()}, reverse=True)
        for row in rows:
            if 0 <= row < len(self._scenarios) and not self._scenarios[row].get("is_current"):
                del self._scenarios[row]
        self._render()

    # ── Rendering ─────────────────────────────────────────────────────────────

    def _render(self) -> None:
        self._table.setRowCount(len(self._scenarios))
        for row, s in enumerate(self._scenarios):
            self._table.setItem(row, 0, QTableWidgetItem(s["label"]))
            for col, (field, _, fmt) in enumerate(self._METRIC_COLS, start=1):
                val = s["agg"].get(field)
                item = QTableWidgetItem(fmt.format(val) if val is not None else "—")
                item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self._table.setItem(row, col, item)

        self._fig.clear()
        ax = self._fig.add_subplot(111)
        ax.set_facecolor("#131a28")
        for sp in ax.spines.values():
            sp.set_color("#3a4a5e")
        ax.tick_params(colors="#c0d4e8", labelsize=6.5)
        if self._scenarios:
            labels = [s["label"] for s in self._scenarios]
            values = [s["agg"].get("mean_tas") or 0.0 for s in self._scenarios]
            colors = ["#2ecc71" if s.get("is_current") else "#3498e0" for s in self._scenarios]
            ax.bar(range(len(labels)), values, color=colors, edgecolor="#0d1220", linewidth=0.4)
            ax.set_xticks(range(len(labels)))
            ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=6, color="#e6edf3")
            ax.set_ylabel("Mean TAS", fontsize=7, color="#e6edf3")
            # SI3: keep a NEGATIVE mean TAS visible (the axis used to start at 0 and cut it off)
            ax.set_ylim(min(0.0, min(values) * 1.1), 1.0)
            ax.axhline(0.0, color="#7890a0", linewidth=0.6)
        else:
            ax.text(0.5, 0.5, "No scenarios loaded", ha="center", va="center",
                    transform=ax.transAxes, color="#7890a0")
            ax.set_axis_off()
        self._fig.tight_layout()
        self._canvas.draw()


class SimulationExplorerWindow(QWidget):
    """Modeless top-level window (Item 7 Stage A-D) -- Scorecard, Per-Taxon,
    FP Explorer, Severity Breakdown, and Cross-Scenario tabs."""

    taxon_selected = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent, Qt.Window)
        self.setWindowTitle("Fillet — Simulation Explorer")
        self.setMinimumSize(720, 520)
        self.resize(1100, 750)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)

        self._tabs = QTabWidget()
        self._tabs.setCornerWidget(ExplainerButton("sim.explorer"), Qt.TopRightCorner)
        layout.addWidget(self._tabs)

        self._scorecard = ScorecardPanel()
        self._tabs.addTab(self._scorecard, "Scorecard")

        self._per_taxon = SimulationBreakdownPanel()
        self._per_taxon.taxon_selected.connect(self.taxon_selected)
        self._tabs.addTab(self._per_taxon, "Per-Taxon")

        self._fp_explorer = FPExplorerPanel()
        self._fp_explorer.taxon_selected.connect(self.taxon_selected)
        self._tabs.addTab(self._fp_explorer, "FP Explorer")

        self._severity = SeverityBreakdownPanel()
        self._severity.pair_selected.connect(lambda _true, called: self.taxon_selected.emit(called))
        self._tabs.addTab(self._severity, "Severity Breakdown")

        self._cross_scenario = CrossScenarioPanel()
        self._tabs.addTab(self._cross_scenario, "Cross-Scenario")

        self._db_path: str = ""
        self._db = None

    def set_user_t6(self, taxids) -> None:
        """The user's T6 marks of the open file (taxids): the FP Explorer's evidence-tier row shows them as T6."""
        self._fp_explorer._user_t6 = {str(t) for t in (taxids or ())}

    def set_db(self, db, db_path: str) -> None:
        self._db = db
        self._db_path = db_path
        self._scorecard.set_db(db, db_path)
        self._per_taxon.set_db_path(db_path)
        self._fp_explorer.set_db(db, db_path)
        self._severity.set_db(db, db_path)
        self._cross_scenario.set_db(db, db_path)

    def refresh(self) -> None:
        self._scorecard.refresh()
        self._fp_explorer.refresh()
        self._severity.refresh()
        self._cross_scenario.refresh()
