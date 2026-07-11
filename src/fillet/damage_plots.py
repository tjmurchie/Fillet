"""damage_plots — automatic per-taxon mapDamage-style authentication plots.

Generates, for the top N most-supported taxa in a run, a 3-panel row
(5' C->T deamination in red, 3' G->A deamination in blue with the x-axis
reversed so both curves rise toward the outer edges -- the classic "smile"
shape -- and a fragment-length distribution in green), matching the visual
design of Murchie et al.'s mapDamage_DamageFLD_Plots.R (Supplementary Code,
A51 Bone Paper) but computed directly from a Fillet run's own alignment
evidence rather than external mapDamage result directories.

Unlike the GUI's on-demand damage panel (gui/damage_panel.py, Qt-based,
loads on click), this module is standalone (matplotlib only, no Qt
dependency) and writes static PDF/PNG files as part of the normal pipeline
run, so a "smile plot" is available without opening the GUI at all.

Key functions:
  select_top_taxa()             -- top-N taxa by cumulative_hard_reads,
                                    restricted to authenticity_tier <= max_tier
  taxon_damage_and_fld()         -- per-taxon (sample_id, taxid) C->T/G->A
                                    position rates + fragment-length histogram,
                                    computed from ReadAssignment.alignment_evidence_json
  render_damage_fld_page()       -- one matplotlib Figure, one row per taxon
  generate_damage_plots()        -- top-level orchestrator: selects taxa,
                                    paginates, writes PDF (+ PNG per page)

Called by: cli.py (cmd_classify, gated by --no-damage-plots)
Calls:     relic_lca.py (ReadAssignment, TaxonSummary, compute_damage_pattern)
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple
import json

from .relic_lca import ReadAssignment, TaxonSummary, compute_damage_pattern

COL_CT = "#C0392B"   # 5' C->T (red)
COL_GA = "#2980B9"   # 3' G->A (blue)
COL_FLD = "#5DC288"  # fragment length distribution (green)

DEFAULT_TOP_N = 20
DEFAULT_MAX_TIER = 3       # only tiers 1-3 (highest/high/moderate authenticity)
DEFAULT_N_POS = 25         # positions from each terminus, matching the GUI's damage_panel.py
DEFAULT_ROWS_PER_PAGE = 4  # matches the R script's page layout
DEFAULT_FLD_MAX_BP = 90


def select_top_taxa(
    summaries: List[TaxonSummary],
    top_n: int = DEFAULT_TOP_N,
    max_tier: int = DEFAULT_MAX_TIER,
) -> List[TaxonSummary]:
    """Return the top-N taxa by cumulative_hard_reads, restricted to taxa whose
    authenticity_tier is between 1 and max_tier (inclusive). Tier 0 (flagged/
    contaminant) is always excluded; tiers above max_tier (marginal/minimal
    evidence) are excluded by default since a damage plot is most useful for
    taxa an analyst is already inclined to trust and wants to double-check,
    not for taxa already flagged as weakly supported.
    """
    candidates = [
        s for s in summaries
        if s.taxid != "0" and 1 <= getattr(s, "authenticity_tier", 5) <= max_tier
    ]
    candidates.sort(key=lambda s: s.cumulative_hard_reads, reverse=True)
    return candidates[:top_n]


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


def render_damage_fld_page(
    rows_data: List[Tuple[TaxonSummary, Dict[str, object]]],
    page_title: str,
    fld_max_bp: int = DEFAULT_FLD_MAX_BP,
) -> "Any":
    """Render one page (one row per taxon) as a matplotlib Figure."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n_rows = len(rows_data)
    fig, axes = plt.subplots(n_rows, 3, figsize=(11, 2.2 * n_rows), squeeze=False)
    fig.suptitle(page_title, fontsize=11, fontweight="bold", x=0.02, ha="left")

    for row_i, (summary, data) in enumerate(rows_data):
        ax_ct, ax_ga, ax_fld = axes[row_i]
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
) -> Dict[str, List[str]]:
    """Select the top-N taxa, compute damage + FLD data for each, and write a
    multi-page PDF (always) plus one PNG per page (if write_png).

    Returns {"pdf": [path], "png": [path, path, ...]}. Returns an empty dict
    (writes nothing) if no taxa meet the tier/read-count selection criteria --
    a run with no sufficiently-authenticated taxa produces no plots, silently,
    rather than an empty or placeholder file.
    """
    top_taxa = select_top_taxa(summaries, top_n=top_n, max_tier=max_tier)
    if not top_taxa:
        return {}

    rows_data = [
        (s, taxon_damage_and_fld(assignments, s.sample_id, s.taxid, n_pos=n_pos))
        for s in top_taxa
    ]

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
