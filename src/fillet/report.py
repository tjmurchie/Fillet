"""report — Interop output writers for Fillet classification results.

Writes third-party-compatible outputs consumed by MetaMerge/downstream tools:
MetaMerge-friendly rectangular tables, a MEGAN-style wide count matrix,
HOLI/metaDMG-compatible damage output, a per-read assignment TSV, and a
lineage-count TSV for Krona-style visualization.

Key functions:
  write_metamerge_tables() — MetaMerge-joinable per-taxon TSV
  write_megan_wide()       — MEGAN7-style wide count matrix (one column/sample)
  write_holi_compat()      — HOLI/metaDMG-compatible damage CSV
  write_read2tax()         — per-read assignment TSV (read_id → taxon + posterior)
  write_krona_like()       — lineage-count TSV (not real Krona XML)

Note: the primary *.taxon_summary.tsv/*.read_assignments.tsv outputs are NOT
written here — cmd_classify (cli.py) writes those directly via
relic_lca.summaries_to_rows()/assignments_to_rows() + io.write_tsv(). The
standalone HTML/JSON viewer (write_viewer_html()/write_viewer_json()) also
lives elsewhere, in viewer.py, not this module.

Called by: cli.py (cmd_classify)
Calls:     relic_lca.py (ReadAssignment, TaxonSummary types)
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional
import csv

from .relic_lca import ReadAssignment, TaxonSummary
from .taxonomy import Taxonomy


def write_metamerge_tables(outdir: str | Path, summaries: List[TaxonSummary]) -> None:
    """Write simple MetaMerge-friendly tables.

    These are intentionally rectangular TSVs that can be joined to Holi/metaDMG
    output by sample_id + taxid/scientific_name.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / "fillet_metamerge_input.tsv"
    fields = [
        "sample_id", "taxid", "name", "rank", "direct_hard_reads", "direct_weighted_reads",
        "cumulative_hard_reads", "cumulative_weighted_reads", "mean_posterior",
        "conflicted_reads", "negative_weighted_reads", "blank_fraction",
        "evidence_reads", "unique_references", "best_reference_breadth",
        "mean_reference_breadth", "max_stack_depth", "top_locus_fraction", "flags",
    ]
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for s in summaries:
            writer.writerow({k: getattr(s, k) for k in fields})


def write_megan_wide(outdir: str | Path, summaries: List[TaxonSummary]) -> None:
    """Write a MEGAN-compatible wide count matrix for MetaMerge.

    Format: one row per taxon, one column per sample, values are
    cumulative_hard_reads (integer counts, matching MEGAN7 export style).
    MetaMerge expects columns named: tax_id, tax_name, tax_rank, then
    one column per library using the exact library names from the linker.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Collect ordered unique samples and unique taxa
    sample_order: List[str] = []
    seen_samples: set = set()
    taxa_meta: Dict[str, tuple] = {}  # taxid -> (name, rank)
    counts: Dict[tuple, int] = {}  # (taxid, sample_id) -> cumulative_hard_reads

    for s in summaries:
        if s.taxid == "0":
            continue
        if s.sample_id not in seen_samples:
            seen_samples.add(s.sample_id)
            sample_order.append(s.sample_id)
        if s.taxid not in taxa_meta:
            taxa_meta[s.taxid] = (s.name, s.rank)
        counts[(s.taxid, s.sample_id)] = s.cumulative_hard_reads

    if not taxa_meta:
        return

    path = outdir / "fillet_megan_counts.tsv"
    fieldnames = ["tax_id", "tax_name", "tax_rank"] + sample_order
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        for taxid, (name, rank) in sorted(taxa_meta.items(), key=lambda kv: kv[0]):
            row: Dict[str, object] = {"tax_id": taxid, "tax_name": name, "tax_rank": rank}
            for sid in sample_order:
                row[sid] = counts.get((taxid, sid), 0)
            writer.writerow(row)


def write_holi_compat(
    outdir: str | Path,
    summaries: List[TaxonSummary],
    taxonomy: Optional[Taxonomy] = None,
) -> None:
    """Write a Holi/metaDMG-compatible damage CSV for MetaMerge.

    Columns match what MetaMerge reads from a metaDMG output:
      sample, tax_id, tax_name, tax_rank, tax_path, N_reads, N_alignments,
      damage, significance, rho_Ac, MAP_valid

    significance and rho_Ac are not computed by Fillet (those come from
    metaDMG's Bayesian C→T model); they are written as 0.0 here so the
    file is structurally valid.  MetaMerge will treat records with
    significance=0 as damage-unsupported unless damage itself is non-zero.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    path = outdir / "fillet_damage.csv"
    fieldnames = [
        "sample", "tax_id", "tax_name", "tax_rank", "tax_path",
        "N_reads", "N_alignments", "damage", "significance", "rho_Ac", "MAP_valid",
    ]
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for s in summaries:
            if s.taxid == "0":
                continue
            if taxonomy is not None:
                lin_ids = taxonomy.lineage(s.taxid)
                tax_path = ";".join(taxonomy.name(t) for t in lin_ids)
            else:
                tax_path = ""
            writer.writerow({
                "sample": s.sample_id,
                "tax_id": s.taxid,
                "tax_name": s.name,
                "tax_rank": s.rank,
                "tax_path": tax_path,
                "N_reads": s.cumulative_hard_reads,
                "N_alignments": s.evidence_reads,
                "damage": round(s.mean_damage_score, 6),
                "significance": 0.0,
                "rho_Ac": 0.0,
                "MAP_valid": s.mean_damage_score > 0,
            })


def write_read2tax(outdir: str | Path, assignments: List[ReadAssignment]) -> None:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / "fillet_read2tax.tsv"
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["read_id", "sample_id", "taxid", "scientific_name", "rank", "posterior", "status"])
        for a in assignments:
            if a.assigned_taxid != "0":
                writer.writerow([a.read_id, a.sample_id, a.assigned_taxid, a.assigned_name, a.assigned_rank, f"{a.posterior:.6g}", a.status])


def write_krona_like(outdir: str | Path, assignments: List[ReadAssignment], taxonomy: Taxonomy) -> None:
    """Write a simple lineage table that many visualization tools can consume.

    Not a real Krona XML writer; intentionally a minimal lineage TSV for downstream
    custom plotting or possible Krona import.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / "fillet_lineage_counts.tsv"
    counts: Dict[tuple, float] = {}
    for a in assignments:
        if a.assigned_taxid == "0":
            continue
        lineage = tuple(taxonomy.name(t) for t in taxonomy.lineage(a.assigned_taxid))
        counts[(a.sample_id, lineage)] = counts.get((a.sample_id, lineage), 0.0) + a.posterior
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["sample_id", "weighted_reads", "lineage"])
        for (sample, lin), w in sorted(counts.items(), key=lambda kv: (kv[0][0], -kv[1])):
            writer.writerow([sample, f"{w:.6g}", ";".join(lin)])
