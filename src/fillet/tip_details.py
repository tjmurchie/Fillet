"""Short tooltips and their long-form details (Qt-free).

A tooltip must stay one or two lines.  Whatever used to be spelled out in a long tooltip lives here instead: the GUI shows
``short`` on hover (plus "F1 for details") and the Fillet Manual page ``guide.controls`` prints ``detail`` under the anchor
``ctl-<key>``.  ``fillet.gui.explainer_widgets.set_short_tip`` wires a widget to one entry (hover text, F1 and the
click-through to the right place in the manual).

Entry = (title, short tooltip, detail paragraphs).  ``short`` is capped by ``SHORT_MAX`` (a test enforces it).
"""
from __future__ import annotations

from typing import Dict, List, Tuple

SHORT_MAX = 160
PAGE_ID = "guide.controls"

_COV_SUMMARY = (
    "The coverage summary strip and the per-reference tracks",
    "Read depth over the reference; stripe colour = read posterior (green high, red low).",
    ["The area chart shows the aggregated read depth across all references of the selected taxon. The coloured stripes at "
     "the base of each track show the posterior probability of the reads at each position:",
     "Green: high posterior (0.9 or more). Yellow: moderate (0.7 to 0.9). Orange: uncertain (0.5 to 0.7). Red: low "
     "(below 0.5).",
     "Scroll down to see the per-reference detail tracks. High green coverage across the full reference length is the "
     "strongest signal of a genuine detection."],
)

TIPS: Dict[str, Tuple[str, str, List[str]]] = {
    "aln_view": (
        "Alignment detail of the selected read",
        "LAST alignment blocks of the selected read: read, match line, reference, score and identity.",
        ["Each block shows the read sequence (top), the reference sequence (bottom), the match line (middle), the score, "
         "the E-value, the identity and the alignment length.",
         "Several blocks mean the read aligned to several different references."],
    ),
    "reads_mode": (
        "Reads: Clade or Direct",
        "How a taxon's reads are counted: Clade = taxon plus everything below it; Direct = assigned exactly here.",
        ["Clade: the taxon plus everything below it (selecting a genus or a family adds up its subtree).",
         "Direct: only the reads assigned exactly at the taxon. Direct counts never overlap, so they are what proportion, "
         "diversity and ordination charts need; those charts switch to Direct automatically when the selection holds a "
         "taxon together with one of its descendants (the figure says so)."],
    ),
    "x_metric": (
        "X axis of the damage plots",
        "Measure on the x axis of the damage plots; hover an entry for what it measures.",
        ["Breadth is the fraction of BASES covered (small for a big genome at modest read counts). The Coverage spoke is the "
         "evidence-based spread value that the spider chart shows. Hover an entry of the list for what each one measures."],
    ),
    "cov_summary": _COV_SUMMARY,
    "cov_panel": (
        "The genomic coverage panel",
        "How aligned reads spread over each reference sequence; bar colour = read posterior.",
        ["Each track is one reference sequence (for example a mitochondrion, a chloroplast or a chromosome). Bar colour "
         "indicates the read posterior probability: green is high confidence, red is low. The summary strip at the top "
         "aggregates all references."],
    ),
    "cov_posterior": (
        "Posterior colours in the coverage tracks",
        "Bar colour = RELIC-LCA read posterior: green strong, yellow/orange moderate, red weak.",
        ["Green (0.90 or more): strong, unambiguous assignments. Yellow and orange: moderate confidence; the reads had "
         "competing alignments to other taxa. Red (below 0.50): weak assignments; these reads were pulled to the LCA with "
         "low confidence.",
         "High green coverage across the full reference length is the strongest signal of genuine detection."],
    ),
    "cov_stack_metrics": (
        "Classification stacking metrics",
        "The classifier's own per-taxon stacking metrics; not the same as this panel's Cov. score.",
        ["These are the project's own authoritative per-taxon metrics, computed once during classification "
         "(relic_lca.py) and used by its stacking and authenticity filters. They are shown for comparison with this "
         "panel's own recomputed Cov. score badge, which is a different calculation (bin breadth times evenness) over "
         "only the reads loaded in this tab; it is not the RELIC Coverage spoke.",
         "stack_concentration: peak stack depth divided by the evidence reads. coverage_gini: Gini coefficient of the "
         "50 bp-bin depth. max_stack_depth: the deepest stack. top_locus_fraction: share of reads at the top locus. "
         "best_reference_breadth: breadth of the best reference. stacking_status: the resulting call."],
    ),
    "damage_panel": (
        "The ancient DNA damage panel",
        "C to T at the 5' end, G to A at the 3' end and the fragment length distribution, per sample.",
        ["Left plot: the C to T substitution rate at each read position from the 5' end. Centre plot: the G to A "
         "substitution rate from the 3' end. Right plot: the fragment length distribution (FLD), a bar chart of read "
         "lengths.",
         "Elevated rates at the termini (positions 1 to 5) indicate genuine aDNA deamination. Lines are individual "
         "samples; the shaded area is the ribbon below each line."],
    ),
    "damage_load_all": (
        "Load all reads for the damage plot",
        "Reload the damage plot from ALL reads of the node (slow on network disks).",
        ["Reloads the damage plot using all reads of the selected node, descendants included. The default quick-load uses "
         "at most 400 reads, which is enough for most display purposes; use the full load before exporting for "
         "publication.",
         "Warning: this can take several minutes on NFS-mounted databases. Nodes over 20,000 reads ask first, and at most "
         "200,000 reads are used."],
    ),
    "damage_all_reads_note": (
        "Damage counts from all reads",
        "Computed from ALL reads of this node (descendants included); precomputed counts are summed.",
        ["The per-taxon damage counts were precomputed when the file was written (or by 'fillet add-gui-cache') and are "
         "summed here. 'Recompute from reads' re-derives the same numbers live from the stored alignments."],
    ),
    "plaus_table_mode": (
        "Curated regional plausibility table",
        "Use the curated regional table: validated, offline once built; turns the per-sample check off.",
        ["What: switches the plausibility mode to the curated regional table. Why: it is the validated route and works "
         "offline once built. Impact: the per-sample check is switched off; choose the table below (until you do, the run "
         "has no plausibility check). Change it back with the radio buttons."],
    ),
    "flyguide": (
        "FlyGuide (modern GBIF records)",
        "Optional helper that fetches modern GBIF records for the plausibility tables (needs network).",
        ["FlyGuide fetches modern GBIF records for the per-sample plausibility table; it also needs network access when "
         "the run starts. It is optional: without it the tables use fossil and pollen records only.",
         "Set the FLYGUIDE_DIR environment variable to its folder (the one holding gbif_query.py) if it is not found."],
    ),
    "readfate_ledger": (
        "Per-read drill-down (read ledger)",
        "One line per read saying what happened to it; needs a read ledger built at run time.",
        ["Build one first with the --read-ledger option of the metagenome or batch command, or with "
         "`fillet read-fate --rebuild-ledger` for a run that has already finished."],
    ),
    "run_dedup": (
        "Remove duplicates before alignment",
        "Drops exact-sequence duplicates before alignment; recommended (CLI: --no-dedup disables).",
        ["Removes PCR and optical duplicates by exact sequence identity before alignment. Leaving this enabled is strongly "
         "recommended: it reduces alignment noise and prevents inflated read counts from duplicate library molecules. "
         "Pass --no-dedup on the CLI to disable."],
    ),
    "run_em": (
        "EM refinement passes",
        "EM refinement passes: 1 = default, 0 = off (very large files).",
        ["1 means one pass (the default, good for most). 0 disables the refinement; use it for very large files (over "
         "1 GB) to avoid memory issues.",
         "Damage-aware scoring is unaffected either way: it runs via a bounded pre-pass antiquity probe that is "
         "independent of this setting."],
    ),
    "run_damage_mode": (
        "Damage treatment when scoring",
        "Auto: correct for damage only if the sample looks damaged. Ancient: always. Modern: never.",
        ["Auto probes the first reads and applies the ancient-DNA damage correction only if the sample looks damaged "
         "(default). Ancient always applies it. Modern never corrects for deamination (use it for modern DNA or "
         "UDG-treated libraries)."],
    ),
}


def keys() -> List[str]:
    return list(TIPS)


def short(key: str) -> str:
    return TIPS[key][1]


def title(key: str) -> str:
    return TIPS[key][0]


def detail(key: str) -> List[str]:
    return list(TIPS[key][2])


def anchor(key: str) -> str:
    return f"ctl-{key}"
