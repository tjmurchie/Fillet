"""damage_plots — automatic per-taxon mapDamage-style authentication plots.

Generates, for the top N most-supported taxa in a run, a 5-panel row:
  1. 5' C->T deamination (red)
  2. 3' G->A deamination (blue, x-axis reversed so both curves rise toward
     the outer edges -- the classic "smile" shape)
  3. fragment-length distribution (green)
  4. reference coverage depth profile (teal) -- validates breadth of
     coverage and visually flags read-stacking on a single locus
  5. authentication spoke chart -- the same 7-spoke authenticity scoring
     used by the GUI's spider chart (gui/spider_widget.py), so a taxon's
     overall evidence profile (damage, breadth, posterior, windows, reads,
     blank-control, composite) is visible alongside its smile/FLD plots
     without opening the GUI.

Panels 1-3 match the visual design of Murchie et al.'s
mapDamage_DamageFLD_Plots.R (Supplementary Code, A51 Bone Paper) but are
computed directly from a Fillet run's own alignment evidence rather than
external mapDamage result directories.

Unlike the GUI's on-demand damage/coverage/spider panels (Qt-based, load on
click), this module is standalone (matplotlib only, no Qt dependency) and
writes static PDF/PNG files as part of the normal pipeline run, so this
authentication view is available without opening the GUI at all.

Key functions:
  select_top_taxa()             -- top-N taxa by cumulative_hard_reads,
                                    restricted to authenticity_tier <= max_tier,
                                    plus any Tier A/B assembly candidates
  taxon_damage_and_fld()         -- per-taxon (sample_id, taxid) C->T/G->A
                                    position rates + fragment-length histogram,
                                    computed from ReadAssignment.alignment_evidence_json
  taxon_coverage_profile()       -- per-taxon binned read-depth profile across
                                    its primary reference accession, from
                                    ReadAssignment.best_sstart/best_send/best_slen
  render_damage_fld_page()       -- one matplotlib Figure, one row per taxon
  generate_damage_plots()        -- top-level orchestrator: selects taxa,
                                    paginates, writes PDF (+ PNG per page)

Called by: cli.py (cmd_classify, gated by --no-damage-plots)
Calls:     relic_lca.py (ReadAssignment, TaxonSummary, compute_damage_pattern),
           authenticity_spokes.py (metrics_to_values, zone_for)
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple
import dataclasses
import json

from .relic_lca import ReadAssignment, TaxonSummary, compute_damage_pattern
from .authenticity_spokes import SPOKE_SHORT, metrics_to_values, zone_for

COL_CT = "#C0392B"   # 5' C->T (red)
COL_GA = "#2980B9"   # 3' G->A (blue)
COL_FLD = "#5DC288"  # fragment length distribution (green)
COL_COV = "#17A2A2"  # reference coverage depth (teal)

# Authentication-spoke zone colors (matches gui/spider_widget.py's palette)
COL_ZONE = {"green": "#2ECC71", "amber": "#E0A028", "red": "#E03838"}

DEFAULT_TOP_N = 20
DEFAULT_MAX_TIER = 3       # only tiers 1-3 (highest/high/moderate authenticity)
DEFAULT_N_POS = 25         # positions from each terminus, matching the GUI's damage_panel.py
DEFAULT_ROWS_PER_PAGE = 4  # matches the R script's page layout
DEFAULT_FLD_MAX_BP = 90
DEFAULT_COV_BINS = 200     # bins across the primary reference for the coverage panel


def select_top_taxa(
    summaries: List[TaxonSummary],
    top_n: int = DEFAULT_TOP_N,
    max_tier: int = DEFAULT_MAX_TIER,
    taxonomy=None,
    ref_mode: str = "",
    assignments: Optional[Sequence[ReadAssignment]] = None,
    include_assembly_candidates: bool = True,
) -> List[TaxonSummary]:
    """Return the top-N taxa by cumulative_hard_reads (restricted to taxa whose
    authenticity_tier is between 1 and max_tier inclusive), plus -- when
    `taxonomy` is supplied -- any additional taxa with Tier A/B genome-assembly
    readiness (assembly_readiness.py), even if they fall outside the top-N/
    max_tier cut. A taxon with enough coverage to be assembly-viable is worth a
    damage/FLD authentication plot regardless of read-count rank, so it isn't
    silently dropped just because reads are concentrated on a smaller number
    of well-supported taxa above it.

    Tier 0 (flagged/contaminant) is still excluded from the top-N-by-reads
    pass, but NOT from the assembly-candidate top-up -- a high-coverage taxon
    flagged as a likely contaminant is exactly the case where a damage plot is
    most useful (little/no terminal deamination there corroborates the flag).
    Tier 0 is only ever excluded via the hard-coded `s.taxid != "0"` check
    below (the virtual unclassified bucket, not a real taxon).
    """
    candidates = [
        s for s in summaries
        if s.taxid != "0" and 1 <= getattr(s, "authenticity_tier", 5) <= max_tier
    ]
    candidates.sort(key=lambda s: s.cumulative_hard_reads, reverse=True)
    selected = candidates[:top_n]

    if taxonomy is not None and include_assembly_candidates:
        from .assembly_readiness import assess_candidates_from_summaries

        selected_taxids = {s.taxid for s in selected}
        assembly_cands = assess_candidates_from_summaries(
            summaries, taxonomy, ref_mode=ref_mode, assignments=assignments,
        )
        extra_taxids = {
            c.taxon_id for c in assembly_cands
            if c.tier in ("A", "B") and c.taxon_id not in selected_taxids
        }
        if extra_taxids:
            by_taxid = {s.taxid: s for s in summaries if s.taxid != "0"}
            extras = [by_taxid[t] for t in extra_taxids if t in by_taxid]
            extras.sort(key=lambda s: s.cumulative_hard_reads, reverse=True)
            selected = selected + extras

    return selected


def _best_hit_qseq_sseq(assignment: ReadAssignment) -> Tuple[str, str]:
    """Extract the best hit's (qseq, sseq) from a ReadAssignment's stored
    alignment_evidence_json, mirroring viewer_sqlite.py's ViewerDB.damage_pattern()
    (which does the same extraction from the persisted payload_json blob)."""
    try:
        hits = json.loads(assignment.alignment_evidence_json or "[]")
    except (json.JSONDecodeError, TypeError):
        return "", ""
    for hit in hits:
        qseq = hit.get("qseq") or ""
        sseq = hit.get("sseq") or ""
        if qseq and sseq:
            return qseq, sseq
    return "", ""


def taxon_damage_and_fld(
    assignments: Sequence[ReadAssignment],
    sample_id: str,
    taxid: str,
    n_pos: int = DEFAULT_N_POS,
) -> Dict[str, object]:
    """Compute per-position C->T/G->A rates and a fragment-length histogram for
    reads directly assigned to (sample_id, taxid)."""
    alignments: List[Tuple[str, str]] = []
    lengths: List[int] = []
    for a in assignments:
        if a.sample_id != sample_id or a.assigned_taxid != taxid:
            continue
        qseq, sseq = _best_hit_qseq_sseq(a)
        if qseq and sseq:
            alignments.append((qseq, sseq))
        if a.read_len:
            lengths.append(int(a.read_len))

    pattern = compute_damage_pattern(alignments, n_pos=n_pos)
    return {
        "ct_5p": pattern["ct_5p"],
        "ga_3p": pattern["ga_3p"],
        "n_reads_damage": pattern["n_reads"],
        "lengths": lengths,
    }


def taxon_coverage_profile(
    assignments: Sequence[ReadAssignment],
    sample_id: str,
    taxid: str,
    n_bins: int = DEFAULT_COV_BINS,
) -> Dict[str, object]:
    """Compute a binned read-depth profile across the taxon's primary (most-
    supported) reference accession, from ReadAssignment.best_sstart/
    best_send/best_slen -- the same per-read alignment coordinates the GUI's
    on-demand coverage track (gui/coverage_panel.py) bins per reference, used
    here to build a static depth profile for one accession instead of an
    interactive multi-reference QGraphicsScene.

    "Primary" reference = the accession with the most directly-assigned
    reads carrying usable coordinates, matching
    assembly_readiness._load_primary_accessions()'s definition of "primary".

    Returns {"accession": str, "slen": int, "depth": [int, ...] len n_bins,
    "n_reads": int, "breadth_pct": float}. accession is "" (empty depth,
    breadth_pct 0.0) when no read for this taxon has usable
    best_subject_id/best_sstart/best_send/best_slen coordinates.
    """
    from collections import Counter

    acc_counts: Counter = Counter()
    per_acc_intervals: Dict[str, List[Tuple[int, int]]] = {}
    per_acc_slen: Dict[str, int] = {}
    for a in assignments:
        if a.sample_id != sample_id or a.assigned_taxid != taxid:
            continue
        acc = a.best_subject_id
        if not acc or a.best_sstart is None or a.best_send is None or not a.best_slen:
            continue
        acc_counts[acc] += 1
        per_acc_intervals.setdefault(acc, []).append(
            (min(a.best_sstart, a.best_send), max(a.best_sstart, a.best_send))
        )
        per_acc_slen[acc] = a.best_slen

    if not acc_counts:
        return {"accession": "", "slen": 0, "depth": [], "n_reads": 0, "breadth_pct": 0.0}

    primary_acc = acc_counts.most_common(1)[0][0]
    slen = per_acc_slen[primary_acc]
    intervals = per_acc_intervals[primary_acc]

    bins = max(1, min(n_bins, slen))
    depth = [0] * bins
    for a_start, a_end in intervals:
        bi_a = max(0, min(bins - 1, int((a_start / slen) * bins)))
        bi_b = max(0, min(bins - 1, int((a_end / slen) * bins)))
        for bi in range(bi_a, bi_b + 1):
            depth[bi] += 1

    covered = sum(1 for d in depth if d > 0)
    return {
        "accession": primary_acc,
        "slen": slen,
        "depth": depth,
        "n_reads": len(intervals),
        "breadth_pct": 100.0 * covered / bins,
    }


def _render_coverage_panel(ax, cov: Dict[str, object]) -> None:
    """Panel 4: reference coverage depth profile -- validates breadth of
    coverage across the primary reference and visually flags stacking
    (a single tall spike vs. reads spread broadly)."""
    depth = cov.get("depth") or []
    if not depth:
        ax.text(0.5, 0.5, "No coordinate data available", ha="center", va="center",
                fontsize=7, color="grey", transform=ax.transAxes)
        ax.set_title("Reference Coverage", fontsize=8, loc="left")
        ax.set_xlabel("Position along reference", fontsize=7)
        ax.set_ylabel("Read depth", fontsize=7)
        ax.tick_params(labelsize=6)
        return

    positions = list(range(1, len(depth) + 1))
    mean_depth = sum(depth) / len(depth)
    peak_depth = max(depth)
    ax.fill_between(positions, depth, color=COL_COV, alpha=0.35, step="mid")
    ax.plot(positions, depth, color=COL_COV, linewidth=0.8, drawstyle="steps-mid")
    if mean_depth > 0:
        ax.axhline(mean_depth, color="#888888", linewidth=0.8, linestyle="--")
    acc = cov.get("accession", "")
    ax.set_title(
        f"Reference Coverage — {acc}\n"
        f"breadth {cov.get('breadth_pct', 0.0):.0f}%  peak {peak_depth}×  mean {mean_depth:.1f}×",
        fontsize=8, loc="left",
    )
    ax.set_xlabel("Position along reference (binned)", fontsize=7)
    ax.set_ylabel("Read depth", fontsize=7)
    ax.set_xlim(1, len(depth))
    ax.set_ylim(bottom=0)
    ax.tick_params(labelsize=6)


def _render_spoke_panel(ax, spoke_values: List[float]) -> None:
    """Panel 5: authentication spoke chart -- the same 7-spoke authenticity
    scoring as the GUI's spider chart (authenticity_spokes.metrics_to_values),
    rendered as a small filled radar/polar plot for direct visual/data
    consistency with the GUI's 4th (Authentication) panel."""
    import math

    n = len(spoke_values)
    angles = [2 * math.pi * i / n for i in range(n)] + [0.0]
    values = list(spoke_values) + [spoke_values[0]]
    tac = sum(spoke_values) / n if n else 0.0
    color = COL_ZONE[zone_for(tac)]

    ax.plot(angles, values, color=color, linewidth=1.2)
    ax.fill(angles, values, color=color, alpha=0.25)
    ax.set_ylim(0, 1)
    ax.set_theta_offset(math.pi / 2)
    ax.set_theta_direction(-1)
    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(SPOKE_SHORT, fontsize=6)
    ax.set_yticks([0.33, 0.67, 1.0])
    ax.set_yticklabels([])
    ax.set_title(f"Authentication  (TAC = {tac:.2f})", fontsize=8, loc="left")
    ax.tick_params(labelsize=6)


def render_damage_fld_page(
    rows_data: List[Tuple[TaxonSummary, Dict[str, object]]],
    page_title: str,
    fld_max_bp: int = DEFAULT_FLD_MAX_BP,
) -> "Any":
    """Render one page (one row per taxon) as a matplotlib Figure.

    Each row has 5 panels: 5' C->T, 3' G->A, fragment-length distribution,
    reference coverage depth, and an authentication spoke chart. The coverage
    and spoke panels are populated only when `data` carries the optional
    "coverage" / "spoke_values" keys (see generate_damage_plots()); otherwise
    they render an explanatory placeholder rather than a misleading blank
    panel, so this function stays usable with the older 3-key data shape.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec

    n_rows = len(rows_data)
    fig = plt.figure(figsize=(18, 2.4 * n_rows))
    gs = GridSpec(n_rows, 5, figure=fig, width_ratios=[1, 1, 1, 1, 0.8])
    fig.suptitle(page_title, fontsize=11, fontweight="bold", x=0.02, ha="left")

    for row_i, (summary, data) in enumerate(rows_data):
        ax_ct = fig.add_subplot(gs[row_i, 0])
        ax_ga = fig.add_subplot(gs[row_i, 1])
        ax_fld = fig.add_subplot(gs[row_i, 2])
        ax_cov = fig.add_subplot(gs[row_i, 3])
        ax_spoke = fig.add_subplot(gs[row_i, 4], projection="polar")

        ct = data["ct_5p"]
        ga = data["ga_3p"]
        lengths = data["lengths"]
        n_pos = len(ct)
        positions = list(range(1, n_pos + 1))

        # Panel 1: 5' C->T
        ax_ct.fill_between(positions, ct, color=COL_CT, alpha=0.18)
        ax_ct.plot(positions, ct, color=COL_CT, linewidth=1.2, marker="o", markersize=2)
        title = f"{summary.name}\nn = {summary.cumulative_hard_reads:,}"
        ax_ct.set_title(title, fontsize=8, loc="left", fontweight="bold")
        ax_ct.set_xlabel("Position from 5' end", fontsize=7)
        ax_ct.set_ylabel("C→T frequency", fontsize=7)
        ax_ct.set_xlim(1, n_pos)
        ax_ct.set_ylim(bottom=0)
        ax_ct.tick_params(labelsize=6)

        # Panel 2: 3' G->A, x-axis reversed so both panels rise toward outer edges
        ax_ga.fill_between(positions, ga, color=COL_GA, alpha=0.18)
        ax_ga.plot(positions, ga, color=COL_GA, linewidth=1.2, marker="o", markersize=2)
        ax_ga.set_title("3' G→A", fontsize=8, loc="left")
        ax_ga.set_xlabel("Position from 3' end", fontsize=7)
        ax_ga.set_ylabel("G→A frequency", fontsize=7)
        ax_ga.set_xlim(n_pos, 1)  # reversed
        ax_ga.set_ylim(bottom=0)
        ax_ga.tick_params(labelsize=6)

        # Panel 3: fragment length distribution
        if lengths:
            capped = [min(l, fld_max_bp) for l in lengths]
            bins = list(range(min(capped), fld_max_bp + 2))
            ax_fld.hist(capped, bins=bins, color=COL_FLD, edgecolor="none")
            mean_len = sum(lengths) / len(lengths)
            ax_fld.set_title(
                f"Fragment Length Distribution\nmean = {mean_len:.1f} bp  n = {len(lengths):,}",
                fontsize=8, loc="left",
            )
        else:
            ax_fld.text(0.5, 0.5, "No length data available", ha="center", va="center",
                        fontsize=7, color="grey", transform=ax_fld.transAxes)
            ax_fld.set_title("Fragment Length Distribution", fontsize=8, loc="left")
        ax_fld.set_xlabel("Fragment length (bp)", fontsize=7)
        ax_fld.set_ylabel("Read count", fontsize=7)
        ax_fld.tick_params(labelsize=6)

        # Panel 4: reference coverage depth profile
        _render_coverage_panel(ax_cov, data.get("coverage") or {})

        # Panel 5: authentication spoke chart
        spoke_values = data.get("spoke_values")
        if spoke_values is None:
            spoke_values = metrics_to_values(dataclasses.asdict(summary))
        _render_spoke_panel(ax_spoke, spoke_values)

    fig.tight_layout(rect=(0, 0, 1, 0.96))
    return fig


def generate_damage_plots(
    assignments: List[ReadAssignment],
    summaries: List[TaxonSummary],
    outdir: str | Path,
    prefix: str = "fillet",
    top_n: int = DEFAULT_TOP_N,
    max_tier: int = DEFAULT_MAX_TIER,
    n_pos: int = DEFAULT_N_POS,
    rows_per_page: int = DEFAULT_ROWS_PER_PAGE,
    write_png: bool = True,
    taxonomy=None,
    ref_mode: str = "",
    include_assembly_candidates: bool = True,
) -> Dict[str, List[str]]:
    """Select the top-N taxa (plus any Tier A/B assembly candidates, see
    select_top_taxa()), compute damage + FLD data for each, and write a
    multi-page PDF (always) plus one PNG per page (if write_png).

    `taxonomy` (a taxonomy.Taxonomy instance) is optional; when omitted, taxa
    are selected purely by top-N/max_tier, matching pre-existing behaviour.

    Returns {"pdf": [path], "png": [path, path, ...]}. Returns an empty dict
    (writes nothing) if no taxa meet the tier/read-count selection criteria --
    a run with no sufficiently-authenticated taxa produces no plots, silently,
    rather than an empty or placeholder file.
    """
    top_taxa = select_top_taxa(
        summaries, top_n=top_n, max_tier=max_tier,
        taxonomy=taxonomy, ref_mode=ref_mode, assignments=assignments,
        include_assembly_candidates=include_assembly_candidates,
    )
    if not top_taxa:
        return {}

    rows_data = []
    for s in top_taxa:
        row = taxon_damage_and_fld(assignments, s.sample_id, s.taxid, n_pos=n_pos)
        row["coverage"] = taxon_coverage_profile(assignments, s.sample_id, s.taxid)
        row["spoke_values"] = metrics_to_values(dataclasses.asdict(s))
        rows_data.append((s, row))

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    pdf_path = outdir / f"{prefix}_damage_plots.pdf"

    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.backends.backend_pdf import PdfPages

    n_pages = (len(rows_data) + rows_per_page - 1) // rows_per_page
    png_paths: List[str] = []
    with PdfPages(str(pdf_path)) as pdf:
        for pg in range(n_pages):
            page_rows = rows_data[pg * rows_per_page:(pg + 1) * rows_per_page]
            page_title = (
                f"{prefix} — top authenticated taxa ({pg + 1}/{n_pages})"
                if n_pages > 1 else f"{prefix} — top authenticated taxa"
            )
            fig = render_damage_fld_page(page_rows, page_title)
            pdf.savefig(fig)
            if write_png:
                png_path = outdir / f"{prefix}_damage_plots_page{pg + 1:02d}.png"
                fig.savefig(str(png_path), dpi=200)
                png_paths.append(str(png_path))
            import matplotlib.pyplot as plt
            plt.close(fig)

    return {"pdf": [str(pdf_path)], "png": png_paths}
