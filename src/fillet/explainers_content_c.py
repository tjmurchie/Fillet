"""Explainer content, part C: the Simulation summary tab, the Simulation Explorer (one page per section) and the sample-sheet
Metadata tab.

Same rules as parts A and B: plain language, claims checked against the code cited in ``source`` (internal).  The simulation
pages describe what the GUI shows for a run made with ``--simulation`` (or scored afterwards with ``fillet score-simulation``):
reads whose true origin is known are graded against what the classifier called.  The outcome colours there are NOT the
evidence-tier symbols (T1 to T6); the pages say so.
"""
from __future__ import annotations

from .explainers import Explainer, register

_SIMX = "src/fillet/gui/simulation_explorer.py"
_SIMP = "src/fillet/gui/simulation_panel.py"
_SIMR = "src/fillet/simulation.py"
_MAIN = "src/fillet/gui/main_window.py"
_SHEET = "src/fillet/sample_sheet.py"

_NOT_TIER = ("The outcome colours (exact match, near miss, false positive ...) describe how a call compares with the known truth. "
             "They are a different thing from the evidence tiers T1 to T6, which are drawn as shapes and describe how much "
             "evidence a call has; see {{#tier.evidence|Evidence tier}}.")

# ── Simulation summary dock ──────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="sim.summary", area="simulation", level="medium",
    title="Simulation summary tab",
    tooltip="Run-level scores for a simulated library: how many reads were simulated and how well the calls matched the truth.",
    short=("This tab appears for libraries made with known (simulated) reads. It adds up every simulated organism in the run: how "
           "many reads, how many were wrongly called, and the classification rate, divergence and Taxonomic Accuracy Score (TAS)."),
    learn_more=(
        "## The rows",
        "- Simulated taxa and Simulated reads: how many true organisms and reads went into the simulation.",
        "- TN (dedup): PCR-duplicate reads that were correctly recognised as duplicates and left out. They are not counted against recall or TAS.",
        "- FP (moderate+severe): reads called as the wrong lineage. Moderate is off-lineage but in the same order or class; severe is a "
        "different phylum or kingdom.",
        "- Classification rate: the share of aligned, eligible reads (duplicates excluded; reads that never aligned are not in this "
        "denominator) that received any call at all. A call can be wrong and still count here, so the classification rate alone says nothing about correctness.",
        "- Mean divergence: the average taxonomic distance between the true organism and the call (0 is an exact match).",
        "- Mean TAS: the correctness score, the average of lineage recall minus lineage divergence per read, over aligned, eligible reads. "
        "A wrong call lowers it.",
        "- Never aligned, Classification rate of input and TAS of input (only when the file knows how many reads went in): reads that produced no "
        "alignment are not in the figures above, so these rows restate the classification rate and TAS over ALL input reads. Quote the input-based "
        "numbers when many reads never aligned.",
        "## Simulation parameters",
        "When the run recorded how the reads were simulated (read length, damage, mixture and so on) they are listed under the numbers.",
        "## On the tree",
        "Set Colour tree by to Simulation truth (pie per node) or Simulation truth (dominant outcome) (Colour tree by in the Legend tab, or Display, Color by) to colour nodes by these outcomes. "
        "The Legend then explains each colour. " + _NOT_TIER,
        "The Explorer button opens {{#sim.explorer|the Simulation Explorer}} for the detail behind these totals.",
    ),
    limits="Only as good as the simulation: the truth is whatever organisms and damage the simulator was told to use.",
    related=("sim.explorer", "sim.per_taxon", "tree.color_by", "tier.evidence"),
    source=(f"{_SIMP}:106-145", f"{_SIMP}:417-545", f"{_MAIN}:3374-3383"),
))

# ── Simulation Explorer ──────────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="sim.explorer", area="simulation", level="medium",
    title="The Simulation Explorer",
    tooltip="A separate window for checking a simulated run against its known truth: scorecard, per-taxon table, false positives.",
    short=("The Simulation Explorer compares what the classifier called with what each simulated read really was. It has five "
           "tabs: Scorecard, Per-Taxon, FP Explorer, Severity Breakdown and Cross-Scenario. Click a taxon in most tabs to select it "
           "in the main tree."),
    learn_more=(
        "It opens from the Explorer button of the Simulation tab or from the Analysis menu, and only for files that contain simulation "
        "ground truth (made with the simulation option of a run, or scored afterwards with the score-simulation command).",
        "- Scorecard: run-level figures. See {{#sim.scorecard|Scorecard}}.",
        "- Per-Taxon: one row per simulated organism. See {{#sim.per_taxon|Per-Taxon table}}.",
        "- FP Explorer: which taxa soaked up wrong calls, and from where. See {{#sim.fp_magnets|FP magnets}}.",
        "- Severity Breakdown: how far wrong the wrong calls are. See {{#sim.severity|Severity bands}}.",
        "- Cross-Scenario: compare several simulated files. See {{#sim.cross_scenario|Cross-scenario comparison}}.",
        "Every outcome uses the same colours as the tree's Simulation truth colouring (pie per node or dominant outcome). " + _NOT_TIER,
    ),
    related=("sim.summary", "sim.scorecard", "sim.per_taxon", "sim.fp_magnets", "sim.severity", "sim.cross_scenario"),
    source=(f"{_SIMX}:1380-1440", f"{_MAIN}:10300-10340"),
))

register(Explainer(
    id="sim.scorecard", area="simulation", level="medium",
    title="Scorecard",
    tooltip="Five figures that summarise how well the run recovered the simulated organisms.",
    short=("The Scorecard is the run-level report card. The line at the top gives the totals; the five figures show recall against "
           "divergence, the fate of every simulated read, the Taxonomic Accuracy Score (TAS) per sample, and recall against the "
           "false-positive share."),
    learn_more=(
        "- Recall vs Divergence: each point is one simulated organism. The horizontal axis is its mean lineage recall (how much of the true "
        "lineage the call shares, averaged over its reads; a wrong-species call scores below 1); divergence is how far the call landed "
        "from the truth. The diagonal lines are lines of equal TAS (TAS = recall minus divergence), so a point sits on its own TAS contour. "
        "The green zone is high recall with low divergence. An orange ring marks organisms with reads that never aligned. A cross-method "
        "overlay is drawn when a classifier TAS summary file sits next to the data file (context only: its recall axis is its own).",
        "- Read fate by category (counts and percent): every simulated read in one stacked bar, by outcome: duplicate (TN), exact match, "
        "correct but stopped at the parent species, correct coarser ancestor, near miss (right genus, wrong species), false positives (split "
        "into vague and species-level claims, moderate and severe) and unclassified. Good outcomes sit at the base.",
        "- Mean TAS per sample: the read-weighted TAS of each sample.",
        "- Recall vs FP fraction: each point is one organism; the horizontal axis is its classification rate (any call) and the vertical axis "
        "the share of its aligned, eligible reads that were false positives.",
        "- Every figure covers aligned, eligible reads: duplicates (TN) and reads that never aligned are not in the denominators.",
        "A high recall with a low TAS means many calls were made but they were wrong. " + _NOT_TIER,
    ),
    limits="Figures describe the simulated reads only; real libraries add things a simulation does not contain.",
    related=("sim.explorer", "sim.summary", "sim.per_taxon"),
    source=(f"{_SIMX}:186-330", f"{_SIMP}:106-145"),
))

register(Explainer(
    id="sim.per_taxon", area="simulation", level="medium",
    title="Per-Taxon table",
    tooltip="One row per simulated organism: how its reads were graded, with recall, divergence and TAS.",
    short=("Each row is a TRUE (simulated) organism, not necessarily what the classifier called. The columns count its reads by "
           "outcome and then give recall, divergence and TAS. Click a row to select the taxon in the tree."),
    learn_more=(
        "- Outcome columns: TP exact, TP conservative (correct but stopped at the parent species), pTP (correct but coarser), Near TP (a genus-level "
        "near miss: a sister species or subspecies, or a correct call that stopped at the genus), TN (duplicates), FP moderate and FP severe, Unclassified.",
        "- FP columns are split by how specific the wrong call is: a species-level wrong claim could be misread ecologically; a vague "
        "ancestor-level one is mild.",
        "- Recall counts any call, right or wrong. Divergence is the average distance to the truth. TAS (recall minus divergence) is the "
        "correctness measure.",
        "- The Sample box limits the table to one sample; Export TSV saves what you see.",
        _NOT_TIER,
    ),
    related=("sim.summary", "sim.explorer", "sim.scorecard"),
    source=(f"{_SIMP}:34-103", f"{_SIMP}:167-300"),
))

register(Explainer(
    id="sim.fp_magnets", area="simulation", level="medium",
    title="FP magnets",
    tooltip="Called taxa that soaked up false-positive reads, biggest first; select one for its confusion chart and reads.",
    short=("A magnet is a taxon that reads from other organisms were wrongly called as. The table lists them by how many wrong reads "
           "they absorbed and which true organisms fed them."),
    learn_more=(
        "- FP severe and FP moderate: wrong reads at each distance; Total FP is their sum.",
        "- Specificity: how many of the wrong calls named a concrete wrong species and how many stopped at a vaguer ancestor.",
        "- Origin taxa: the true organisms whose reads ended up here, with counts.",
        "Click a row to fill the confusion chart, the Origin vs Called table and the read list below it.",
    ),
    related=("sim.fp_confusion", "sim.fp_origin_called", "sim.fp_reads", "sim.explorer"),
    source=(f"{_SIMX}:469-560",),
))

register(Explainer(
    id="sim.fp_confusion", area="simulation", level="low",
    title="Confusion breakdown",
    tooltip="For the selected magnet, how many false-positive reads came from each true organism.",
    short=("A bar chart for the magnet you selected: one bar per true organism that fed it, showing how many reads were wrongly "
           "called as the magnet."),
    learn_more=("The bars are coloured by the outcome category of the reads. A magnet fed mostly by one close relative can point to a "
                "reference-database gap or a near-identical genome; one fed by many unrelated organisms can point to a conserved or "
                "contaminated reference.",),
    related=("sim.fp_magnets", "sim.fp_origin_called"),
    source=(f"{_SIMX}:823-855",),
))

register(Explainer(
    id="sim.fp_origin_called", area="simulation", level="low",
    title="Origin vs Called",
    tooltip="Side-by-side numbers for the true organism and the taxon its reads were called as, to explain the wrong call.",
    short=("Why did the classifier prefer the wrong answer? This table sets the metrics of the true origin next to those of the "
           "called taxon: reads, reference breadth, damage, identity, fragment length, uniqueness, number of references."),
    learn_more=(
        "- Select a magnet first; the table compares a true origin with that magnet.",
        "- Evidence tier (last row): the weakest tier of the taxon over its samples, shown with the same symbol as on the tree "
        "(T1 strongest, T6 flagged). A wrong call with a strong tier is the worrying case.",
        "- A dash means the taxon had too few reads to be reported on its own.",
    ),
    related=("sim.fp_magnets", "tier.legend", "tier.evidence"),
    source=(f"{_SIMX}:855-910",),
))

register(Explainer(
    id="sim.fp_reads", area="simulation", level="low",
    title="FP reads and the alignment inspector",
    tooltip="The individual reads behind the selected magnet, 200 per page, with their alignment scores.",
    short=("Every read for the selected magnet: its true and called organism, its outcome category, recall, divergence, TAS and the "
           "best alignment it had. Use the alignment button to open a read in the inspector below."),
    learn_more=(
        "- Bitscore, %identity, E-value and query coverage come from the read's best alignment; they show why it won the call.",
        "- Prev and Next page through the reads; Alignment opens the shared alignment inspector, described in "
        "{{#alignment.window|Alignment window}}.",
    ),
    related=("sim.fp_magnets", "alignment.window"),
    source=(f"{_SIMX}:890-990",),
))

register(Explainer(
    id="sim.severity", area="simulation", level="low",
    title="Severity bands",
    tooltip="Groups all false-positive reads by how taxonomically far the wrong call is from the truth.",
    short=("Not every wrong call is equally bad. This tab groups false positives into four severity bands: genus-level (a sister "
           "species), family/order/class, phylum or beyond (severe), and no shared rank."),
    learn_more=(
        "- The bar chart counts reads in each band; the table lists the biggest true-to-called pairs in each band. Click a pair to select the "
        "called taxon in the tree.",
        "- The bands follow the grade each read already has (FP moderate or FP severe), so a band here never contradicts the category of a "
        "single read; a call whose common ancestor is an unranked clade is graded by its score, not by its rank name.",
        "- The table shows at most the 100 biggest pairs (the chart and the total count all of them; the line above says so).",
        "- These are severity bands, not evidence tiers: the tier symbols T1 to T6 are a different scale; see {{#tier.evidence|Evidence tier}}.",
    ),
    related=("sim.fp_magnets", "sim.explorer", "tier.evidence"),
    source=(f"{_SIMX}:1001-1160", f"{_SIMR}:1-60"),
))

register(Explainer(
    id="sim.cross_scenario", area="simulation", level="low",
    title="Cross-scenario comparison",
    tooltip="Compare the run-level accuracy of several simulated files side by side.",
    short=("Add other simulated .fillet files and compare them with the open one: number of taxa, reads, recall, divergence, "
           "mean TAS and the false-positive fraction."),
    learn_more=(
        "- Each added file is opened read-only and summarised with the same formula as the Scorecard: aligned, eligible reads only "
        "(the FP fraction is over eligible reads too, duplicates excluded).",
        "- Clicking here does not change the main tree: another project's taxa may not exist in it.",
        "- Remove selected takes a scenario off the list; the open file's own row stays.",
    ),
    related=("sim.scorecard", "sim.explorer"),
    source=(f"{_SIMX}:1168-1330",),
))

# ── Launch wizard: the Simulation step ───────────────────────────────────────────────────────────────────────────────

_WIZ_SIM = "src/fillet/gui/launch_wizard/page_simulation.py"
_WIZ_TAB = "src/fillet/wizard/simtable.py"

register(Explainer(
    id="sim.setup", area="simulation", level="medium",
    title="Setting up a simulation run (launch wizard)",
    tooltip="The launch wizard's Simulation step records which organisms were simulated, so the run can be graded against them.",
    short=("The Simulation step of the launch wizard appears after Samples when you tick 'This is a simulated dataset with known "
           "ground truth'. It records a simulation you already made: it lists the simulated organisms and writes the files the run "
           "grades against. It does not make reads."),
    learn_more=(
        "- Make the simulation outside Fillet (gargammel or ART) and keep the read headers in the form "
        "accession:strand:start:end:fragment/mate. The accession in front of the first colon names the reference sequence the "
        "read came from.",
        "- On the step, each row is one simulated taxon with its reference accession or accessions. The step writes a "
        "ground-truth manifest (accession, species, taxid; one row per accession) and a design table that keeps every column of "
        "the record, and points the run at the manifest.",
        "- The table is saved in the run profile and in drafts, so a saved run can be opened and re-run later.",
        "- Grading is chosen on the same step: at the end of the run, or later (the run does not read or apply the truth, and the "
        "wizard writes the command that grades it later). This is not a blind benchmark: the output does not hide the truth, read names carry the "
        "accession they were cut from. Grading later is approximate and not comparable with grading at the end of the run (raw "
        "calls only, no final-gated tables, no duplicate-read accounting). The NT accession index, the minimum resolution fraction and strict mode are "
        "set there too. See {{#sim.truth_table|The truth table}} for the columns.",
        "- The Check the simulation button looks every accession up and can read the first 2,000 read names of a reads file, "
        "to confirm that their headers carry accessions that are in the table.",
        "- The last block describes how the reads were made (simulator, read length, fragment lengths, damage model and rates). It "
        "writes the metadata file that the run stores with its results; the file never changes a score. Paste the gargammel or "
        "ART command line to fill the form: only the flags Fillet is sure about are used, and the rest are listed as not used. "
        "The blind grade-later command carries the metadata file too.",
        "After the run, {{#sim.explorer|the Simulation Explorer}} shows how the calls compare with this truth.",
    ),
    limits="The page records a simulation. Only the Check the simulation button looks at the reads, and only their first names.",
    related=("sim.truth_table", "sim.explorer", "sim.summary"),
    source=(f"{_WIZ_SIM}:1-20", f"{_WIZ_TAB}:1-30", f"{_SIMR}:501-584"),
))

register(Explainer(
    id="sim.truth_table", area="simulation", level="medium",
    title="The simulation truth table",
    tooltip="One row per simulated taxon: name, taxid, the reference accessions its reads were cut from, and optional counts.",
    short=("The accession is what matters most: the reads of a simulation carry the accession of the reference sequence they came "
           "from, and Fillet looks it up to find the true taxon. The manifest is that lookup."),
    learn_more=(
        "- Scientific name and taxid: the true taxon. Both are written to the manifest; the taxid is what grading compares with. "
        "The offline taxonomy lookup fills one from the other.",
        "- Accessions: every reference accession the taxon was simulated from, separated by semicolons. Each becomes one manifest "
        "row. One accession cannot name two taxa.",
        "- Library, group, read pairs, percent of library, damage and notes are kept in the design table for the record. The "
        "engine takes the number of reads of each taxon from the reads themselves, so it does not need them.",
        "- The checks under the table list an unknown taxon, a repeated taxon, an accession given to two taxa, a malformed "
        "accession, and a library whose proportions do not add up to 100 percent (within 0.5).",
    ),
    related=("sim.setup",),
    source=(f"{_WIZ_TAB}:1-30", f"{_WIZ_TAB}:300-420"),
))

# ── Metadata tab ─────────────────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="samples.sheet_metadata", area="samples", level="medium",
    title="Metadata tab and the sample sheet",
    tooltip="Shows what you entered about each sample in the launch wizard (age, site, coordinates ...), plus your own notes.",
    short=("The upper table repeats the launch wizard's sample sheet for the samples in this file, read-only. The lower table is "
           "for your own notes, saved on this computer."),
    learn_more=(
        "- The sheet values come from the copy of the sheet that the run saved in its Metadata folder (next to the Libraries "
        "folder). Samples are matched by library ID.",
        "- A file that was moved away from its run folder, or made by an older version, has no sheet; the tab then says so and shows "
        "only your notes. Fillet does not look for the sheet anywhere else.",
        "- Columns that you added to the sheet show up too; file paths and pipeline switches are left out.",
        "- To change the sheet values, edit the sheet in the launch wizard and run again; edits here go to your own notes only.",
    ),
    related=("samples.types",),
    source=(f"{_SHEET}:1-40", f"{_MAIN}:3010-3040"),
))
