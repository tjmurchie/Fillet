"""Explainer content, part B: display options, presets and marks, samples, Top Taxa, damage / coverage /
alignment, assembly readiness, read fate, plausibility audit, export.

Same rules as part A: every claim checked against the code cited in ``source`` (internal); plain language; live constants
read at render time where the text quotes a threshold.  Damage and coverage pages describe the panels as currently drawn.
"""
from __future__ import annotations

from .explainers import Explainer, register
from .explainers_content_a import _g, _tier_short_rows  # noqa: F401  (shared helpers)

_TREE = "src/fillet/gui/tree_graphics.py"
_MAIN = "src/fillet/gui/main_window.py"
_ASM = "src/fillet/gui/assembly_panel.py"
_ASMR = "src/fillet/assembly_readiness.py"
_FATE = "src/fillet/gui/read_fate_panel.py"
_FATER = "src/fillet/read_fate.py"
_PLAUS = "src/fillet/gui/plausibility_audit_panel.py"
_DMG = "src/fillet/gui/damage_panel.py"
_COV = "src/fillet/gui/coverage_panel.py"
_ALN = "src/fillet/gui/alignment_panel.py"
_TOP = "src/fillet/gui/top_taxa_panel.py"


# ── display options ─────────────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="display.count_norm", area="display", level="medium",
    title="Count, Norm and Node scale",
    tooltip="Three choices decide which read count drives node size and labels, how it is normalised, and how it maps to radius.",
    short=("Count picks which read count to use (clade total or direct). Norm picks the unit (reads, reads per million, or share of "
           "the sample). Node scale picks how that number becomes a circle size (square root, linear or log)."),
    learn_more=(
        "## Count",
        "- Cumulative: reads at the node plus all its descendants. The default, so ancestors are big.",
        "- Direct: only reads assigned to this exact taxon; ancestors become the smallest nodes. See {{#details.reads|Direct, clade and weighted reads}}.",
        "- Both: the label reads direct / cumulative; size uses the cumulative count.",
        "## Norm",
        "- Reads: raw hard-read counts.",
        "- RPM: reads per million input reads, so samples of different depth are comparable. See {{rpm|RPM}}.",
        "- Rel. abund.: the fraction of all assigned reads.",
        "## Node scale",
        "- Sqrt (square root): balanced for typical ancient-DNA data.",
        "- Linear: emphasises the dominant taxa.",
        "- Log: evens out very large differences, so small taxa stay visible next to huge ones.",
        "## Node size key in the Legend",
        "The Legend has a Node size key: it shows four or five example nodes with their read counts at the real on-screen size, a Size "
        "slider (25 to 300 percent, 100 percent is the standard size) and a Scaling selector (Linear / Square root / Log). The Scaling "
        "selector and the Display panel's Node scale combo are the same setting. The defaults (100 percent, Square root) reproduce the "
        "previous node sizes exactly.",
    ),
    related=("tree.node", "details.reads", "display.labels"),
    source=(f"{_MAIN}:5234-5278",),
))

register(Explainer(
    id="display.labels", area="display", level="medium",
    title="Labels and the label filter",
    tooltip="Choose what text is printed next to each node, and which nodes get a label at all.",
    short="Labels can show the name with reads, damage or tier. The label filter keeps big trees readable by labelling fewer nodes.",
    learn_more=(
        "## Labels",
        "Name plus reads, name only, name plus damage, or name plus the evidence tier badge. See {{#tier.legend|the tier legend}}.",
        "## Label filter",
        "- Direct reads plus standard ranks: label taxa with direct reads, and also genus, family, order, class, phylum and domain nodes "
        "as landmarks.",
        "- Only nodes with direct reads: label only taxa that have reads assigned to them.",
        "- All nodes: label every visible node; dense on a large tree.",
        "Hiding a label never hides the node. You can force one node's label from its right-click menu.",
    ),
    related=("tree.node", "display.count_norm"),
    source=(f"{_MAIN}:5223-5232", f"{_MAIN}:5280-5292"),
))

register(Explainer(
    id="display.layout_shape", area="display", level="medium",
    title="Layout and node shape",
    tooltip="Cladogram or dendrogram for the tree layout; pie, coxcomb or spider web for what each node looks like.",
    short="Layout is the shape of the tree. Node shape is what each node draws inside its circle.",
    learn_more=(
        "- Cladogram: every branch is the same length, so only the branching pattern matters. Dendrogram: branch length follows depth.",
        "- Pie: node area follows reads and each sample is a sector. Coxcomb: a polar bar chart with one bar per sample. "
        "Spider web: a small copy of the seven-spoke chart, ringed by the C and A scores and coloured by evidence tier; see "
        "{{@Damage|the spider chart}}.",
        "- Rounded branches only changes how corners are drawn.",
    ),
    related=("tree.node", "tree.color_by"),
    source=(f"{_MAIN}:5171-5191", f"{_MAIN}:5260-5264"),
))

# ── presets, selection, marks, samples ──────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="selection.presets", area="selection", level="medium",
    title="Presets and selection shortcuts",
    tooltip="Presets set several filters at once; the Select menu highlights groups of taxa without hiding any.",
    short=("A preset changes filters (what is shown). A selection highlights taxa (which ones your next action applies to). "
           "Neither one is an authenticity verdict."),
    learn_more=(
        "## Presets menu",
        "- The tier presets follow the six evidence tiers: T1 very high confidence, T2 high confidence, T3 supported, T4 tentative, T5 weak support, T6 flagged (Blank-associated). "
        "They are named with the tier symbols: T1 only; T1 to T2; T1 to T3; T1 to T3 with at least 10 reads; any tier with at least 10 reads; any tier with at least 100 reads. "
        "They set the minimum evidence tier and the minimum number of direct reads of the {{#toolbar.evidence_filter|Evidence filter}} and clear the other filters. A taxon you marked T6 yourself counts as T6. They are filters on view, not authenticity verdicts.",
        "- Damaged only: mean damage at least 0.10, with the other filters cleared.",
        "- Flagged only: shows taxa that carry a quality flag.",
        "- Reset all filters: back to showing everything at family level.",
        "## Select menu",
        "- Select by evidence tier: the same six entries as the tier presets, but they highlight the matching taxa (using each taxon's effective tier) instead of hiding the others. See {{#tier.evidence|Evidence tier}}. "
        "It is a tally, not an authenticity verdict.",
        "- Select top N by reads, by rank, by read or posterior threshold, damaged taxa, or the subtree of a taxon; you can save a selection "
        "under a name and load it later.",
        "Selected taxa can be exported or extracted; see the right-click menu of a node.",
        "See also {{#toolbar.evidence_filter|Evidence filter}}, which presets set for you.",
    ),
    limits="The preset read counts (10, 100) and the damage figure (0.10) are conventional starting points chosen by hand, not calibrated on a benchmark; they filter on numbers and say nothing about authenticity by themselves.",
    related=("toolbar.evidence_filter", "tier.evidence", "review.marks"),
    source=(f"{_MAIN}:7044-7055", f"{_MAIN}:9618-9655", f"{_MAIN}:6577-6585", f"{_MAIN}:9950-9961"),
))

register(Explainer(
    id="review.marks", area="selection", level="medium",
    title="Review marks",
    tooltip="Your own labels on a taxon (reviewed, uncertain, rejected, contaminant); they never change any score.",
    short=("Right-click a node and choose Mark as to tag it: reviewed, uncertain, rejected or contaminant. The tag is a note to yourself, "
           "drawn as a small badge on the tree and shown in the table. It does not change the classification or the evidence tier."),
    learn_more=(
        "- The mark is drawn as a small rounded tag on the lower right rim of the node: a green check, a grey question mark, a red "
        "cross, or a violet open C. See {{#tree.badges|Node badges}}; the Legend lists them with the number of marks in the open file.",
        "- Marks are remembered on this computer for this file, and are included when you save a Fillet project file, so you can reopen "
        "the file later with your marks.",
        "- To remove one, right-click the node and choose Clear mark.",
        "- To change the tier itself, use Mark as T6 (user contaminant) in the same menu; see {{#tier.user_t6|Mark as T6}}.",
        "- A contaminant mark in the viewer does not feed back into the classifier. A contaminants file given when a run is made is a "
        "separate thing: it flags the listed taxa in all outputs, and they receive the flagged tier (tier 6).",
        "See {{review_mark|Review mark}}.",
    ),
    limits="Marks live in your local settings and the project file, not inside the results file itself, so they do not travel with it alone.",
    related=("tree.badges", "selection.presets", "tier.evidence"),
    source=(f"{_TREE}:1362-1373", f"{_TREE}:2792-2815", f"{_MAIN}:9659-9680", f"{_MAIN}:9058-9088"),
))

register(Explainer(
    id="tier.user_t6", area="selection", level="medium",
    title="Mark a taxon as T6 (user contaminant)",
    tooltip="Your own, reversible T6 for a taxon you judge to be contamination; the computed tier stays stored.",
    short=("Right-click a node and choose Mark as T6 (user contaminant) to set its evidence tier to T6 yourself, for that node or for "
           "that node and every taxon below it. The computed tier is never overwritten: Restore computed tier takes your mark away."),
    learn_more=(
        "- A taxon you set shows tier T6 (the flagged, Blank-associated symbol) with a small violet dot on the badge. Its hover card says "
        "'computed T2, user-set T6' (or whatever the computed tier was).",
        "- The tier filter, the badges and the Legend counts, the Top Taxa and Data views and the exports all use this effective tier. "
        "The Data view and the CSV export carry both the effective and the computed tier, so nothing is lost.",
        "- 'This node and all descendants' marks the taxa below the node as the tree is at that moment; taxa that appear later are not "
        "added. Restore computed tier (this node, or node and descendants) removes the mark again.",
        "- The mark is stored with your other marks on this computer, per file, and is saved in a Fillet project file. It never changes "
        "the classification, the reads or any score, and it is not written into the results file.",
        "- It is separate from the Contaminant review mark (the violet C), which is only a note; a T6 mark changes the tier shown.",
    ),
    limits="Your T6 mark is your judgement, not a computed result. It does not travel inside the .fillet file, so a colleague opening the file does not see it unless you share the project file.",
    related=("review.marks", "tier.evidence", "toolbar.evidence_filter"),
    source=(f"{_TREE}:3145-3180", f"{_MAIN}:9230-9290", "src/fillet/user_tier.py:1-40"),
))

register(Explainer(
    id="samples.types", area="samples", level="medium",
    title="Sample types and metadata",
    tooltip="A label for each sample (bone, tooth, sediment, negative control ...) shown as a badge and usable as a colour.",
    short=("Set a type for each sample so the legend, colours and your saved project know what it is. The type is a label; "
           "the blank control used by the scores is set when the run is made, not here."),
    learn_more=(
        "- Pick a type from the Samples dock (or right-click a sample). Types include bone, tooth, dental calculus, hair, coprolite, "
        "plant materials, sediment, soil, ice and water, and three control types: positive control (POS), negative control (NEG, an "
        "extraction or PCR blank) and environmental control (ENC, a field blank).",
        "- Each type shows as a short coloured badge on the sample and in the legend. The Colour control of the Samples dock can colour "
        "samples by type, site, stratum, depth or age.",
        "- A samplesheet (TSV or CSV with columns for sample, type, site, stratum, depth, age and group) can fill these in at once.",
        "- Types are saved in the Fillet project file.",
        "## Blank controls",
        "The {{@Blank ctrl|Blank ctrl spoke}} and the blank fraction need to know which samples are blanks when the classification is "
        "run. Marking a sample as a negative control here does not change those numbers. If the chart shows N/A for Blank ctrl, "
        "the run was made without a blank control, or the file is too old to record one. See {{blank|Blank control}}.",
    ),
    related=("details.coverage", "tier.evidence"),
    source=(f"{_MAIN}:2048-2083", f"{_MAIN}:2126-2161", f"{_MAIN}:2242-2259", "src/fillet/authenticity_spokes.py:511-548", f"{_MAIN}:9058-9083"),
))

register(Explainer(
    id="toptaxa.table", area="toptaxa", level="medium",
    title="Top Taxa tab",
    tooltip="The most abundant taxa grouped by kingdom; expand a row to drill down from family to genus to species.",
    short=("The Top Taxa tab lists the most read-rich taxa in each kingdom. Click a row to show it in the tree; expand it to go "
           "family, genus, species. The T column is the evidence tier badge."),
    learn_more=(
        "- Rank cutoff (the first box): the highest rank shown as a top-level row. The default is Family; Genus and Species are the others.",
        "- Each kingdom section (Bacteria, Animals, Plants, Fungi, Eukaryota (other eukaryotes such as protists), Archaea, Viruses, Other) shows its top 10 rows by reads; "
        "expanding a row shows up to 15 children.",
        "- Reads: the clade read count (the taxon and everything below it). See {{#details.reads|Direct, clade and weighted reads}}.",
        "- T: the {{#tier.legend|evidence tier badge}}. The sub-rows under a species show assembly readiness A to D instead, which is a "
        "different scale: see {{#assembly.readiness|Assembly readiness}}.",
        "- Search filters by name. This tab does not use the evidence-tier filter.",
        "- Columns button: shows one slider per column (Name, Rank, Reads, T) to set its width in the narrow dock, and Reset to go back to "
        "automatic widths. Dragging a header edge still works. The widths are remembered between sessions.",
    ),
    related=("tier.legend", "assembly.readiness", "details.reads"),
    source=(f"{_TOP}:33-74", f"{_TOP}:76-86", f"{_TOP}:338-365", f"{_TOP}:423-447"),
))

# ── damage / coverage / alignment ───────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="damage.plot", area="damage", level="medium",
    title="Reading the damage plot",
    tooltip="How often C is read as T at the start of reads and G as A at the end: the wear typical of ancient DNA.",
    short=("Very old DNA is worn at the ends of fragments, so C is often read as T near the start of a read (the 5' end) and G as A "
           "near the end (the 3' end). The plot shows those rates by position; ancient DNA makes the ends rise."),
    learn_more=(
        "## The three panels",
        "- Left: the C to T rate at each of the first 25 positions from the 5' end.",
        "- Centre: the G to A rate at each of the first 25 positions from the 3' end (drawn reversed).",
        "- Right: the fragment length distribution; see {{#damage.fragment_length|Fragment length}}.",
        "Each sample is a separate line, and the shaded area is the same line filled down to zero.",
        "## How to read it",
        "- A rise at the very ends that falls back to a flat, low level in the middle is the signature. A flat line at the same level "
        "everywhere is ordinary sequencing difference, not damage.",
        "- Few reads give a noisy line. When the file carries the precomputed damage counts (files written by a current Fillet, or "
        "after running add-gui-cache on an older one), the plot uses every read of the selected node at once, however large the node, "
        "and says 'all N reads (precomputed)'; the button then reads Recompute from reads and re-derives the same numbers from the "
        "stored alignments. Without them the plot uses up to 400 reads for a quick preview, and Load entire node uses every read of the "
        "selected node (slower on network drives; a node of more than 20,000 reads asks first, and at most 200,000 reads are used so "
        "memory stays bounded). Use Load entire node before you export a figure from such a file.",
        "- Libraries treated with UDG have most of the damage removed on purpose, so a flat plot is expected for them.",
        "See {{deamination|deamination}} and {{udg|UDG treatment}}. The numbers behind it are in the {{#details.damage|Damage rows}} and "
        "the {{@Damage|Damage spoke}}.",
    ),
    limits="The plot shows how worn the reads look; it does not prove a taxon is ancient or that the call is right.",
    related=("damage.fragment_length", "details.damage", "export.theme"),
    source=(f"{_DMG}:1-9", f"{_DMG}:42-50", f"{_DMG}:62", f"{_DMG}:1142-1175", f"{_DMG}:1179-1202"),
))

register(Explainer(
    id="damage.fragment_length", area="damage", level="medium",
    title="Fragment length",
    tooltip="How long the DNA fragments are; ancient DNA is short, and very short fragments are hard to place.",
    short=("A bar chart of read lengths. Ancient DNA breaks into short pieces, often 30 to 80 letters. Very short reads can fit many "
           "species, so they are the hardest to classify."),
    learn_more=(
        "## In the damage plot",
        "The right-hand panel of the Damage tab is the fragment length distribution, drawn for lengths 25 to 90. It uses the same reads "
        "as the rest of the plot (every read of the node when the precomputed counts are present, otherwise a 400-read preview, or every "
        "read of the node after Load entire node).",
        "The Alignment tab no longer has a separate fragment-length block; the Damage tab's plot is the place to look at read lengths.",
        "To keep short reads out of a real analysis, use the Min alignment length setting of the run: see "
        "{{#run.min_aln_len|Min alignment length}}.",
    ),
    related=("damage.plot", "alignment.window", "run.min_aln_len"),
    source=(f"{_DMG}:48-49",),
))

register(Explainer(
    id="coverage.plot", area="coverage", level="medium",
    title="Reading the coverage plot",
    tooltip="Where along each reference sequence the reads landed, and how even that spread is.",
    short=("Each track is one reference sequence with the reads drawn where they aligned. Real DNA is spread out; false hits "
           "pile up in a few spots. The 'Cov. score' badge summarises how much and how evenly the reads loaded in this tab cover the reference (it is not the RELIC Coverage spoke)."),
    learn_more=(
        "## What you see",
        "- One track per reference (for example a mitochondrion, chloroplast or chromosome). The summary strip at the top combines them.",
        "- A depth graph per track: read depth in each bin. The grey band is the range expected if the same reads were placed at random "
        "along the sequence (mean plus or minus two standard deviations); a dotted line marks 1x and a dashed one the mean depth. "
        "Real coverage sits inside or near the band; a tall spike far above it is a pile-up.",
        "- A thin coloured stripe under the summary chart shows the posterior of the reads at each position: green 0.9 or more, "
        "yellow 0.7, orange 0.5, red below. These stripes colour single READ posteriors. The taxon-level mean posterior, in contrast, "
        "uses the RELIC Posterior spoke's five zones (green above 0.96, yellow-green from 0.92, yellow above 0.88, orange above 0.84, red at 0.84 or below) on the "
        "Authentication tab and in the tree's Posterior colour mode, so it has the same colour as the spider chart's Posterior wedge.",
        "## The Cov. score badge (loaded reads)",
        "Cov. score = breadth times evenness over 1,000 bins of the reference, computed from the reads this tab has loaded. Breadth is the "
        "fraction of bins hit by at least one read; evenness is one minus the {{gini|Gini coefficient}} of the bin depths. Green is 0.70 or "
        "more; yellow 0.40 to 0.70; orange 0.20 to 0.40; red below 0.20.",
        "It depends on how many reads are loaded: with the 2,000-read cap it is lower than with every read of the node, and it rises with "
        "the read count even for a random source. It is NOT the RELIC Coverage spoke and NOT the C score: those come from the "
        "classification, use all reads and compare the spread with what random placement would give. When the stored metrics allow it, "
        "the badge shows the spoke beside it ('RELIC Coverage spoke 0.75'), and the 'Project metrics' line gives the stacking numbers. "
        "Compare taxa by the spoke. See {{@Coverage|the Coverage spoke}} and {{#details.coverage|Coverage and pile-up rows}}.",
        "When the file carries the precomputed coverage tables (files written by a current Fillet, or after running add-gui-cache on an "
        "older one), a freshly selected node is shown from every read of the node at once. The title says 'all reads (precomputed)'. "
        "The score and each track's depth graph use all of them, and the read bars are an evenly spaced sample of at most 2,000. "
        "Without the tables the panel uses the first 2,000 reads. Either way, the cap box in the header raises the number of reads "
        "loaded to 20,000 or 50,000 (read live from the file), and Load entire node loads every read of the "
        "node (a node of more than 20,000 reads asks first; at most 200,000 are held in memory; Cancel stops the load). Reselecting a "
        "taxon goes back to the default view. Use Load entire node before you judge breadth or export a figure from a file without the "
        "precomputed tables.",
        "Tip: Ctrl and scroll zooms horizontally, drag pans, and right-click a bar for read details.",
        "When the reference has stored gene annotations (see {{#alignment.window|Reading the read alignments}}), pointing at the "
        "reference's name label lists its genes with the reads overlapping each, the fraction of the gene covered by at least one read "
        "and the mean depth over it, from the same reads as the track. It shows which parts of a reference the reads support, for "
        "example which mitochondrial genes are covered; it is a guide and does not feed the classification.",
        "When a large alignment window is open, Show in coverage plot (and moving around in that window) draws an outlined box on the "
        "matching reference track, so you can see which stretch you are looking at. See {{#alignment.window|Reading the read alignments}}.",
    ),
    limits="Very short genomes and few reads make any coverage look uneven; compare with the random-placement band, not with a fixed ideal.",
    related=("details.coverage", "assembly.readiness", "alignment.window"),
    source=(f"{_COV}:911-1010", f"{_COV}:1079-1093", f"{_COV}:1205-1239", f"{_COV}:1326-1336", f"{_COV}:1347-1390", f"{_COV}:200"),
))

register(Explainer(
    id="alignment.window", area="alignment", level="medium",
    title="Reading the read alignments",
    tooltip="Shows how each read lines up against its reference, letter by letter; a small inspector tab and a large window.",
    short=("Pick a taxon and see its reads: the inspector's Alignment tab lists each read with its assignment and posterior and draws how "
           "it lines up with each reference it matched. The Large view alignment button opens a big, zoomable window for the same reads."),
    learn_more=(
        "## The large alignment window",
        "- Open it with the Large view alignment button in the inspector header (next to the tabs), or right-click a taxon in the tree or the list and choose Open "
        "large alignment window. You can keep several windows open at once.",
        "- Pick the reference sequence in the top box, and choose whether to show only reads assigned to this taxon or every hit on that "
        "reference. Zoom with the mouse wheel or the + and - buttons, drag to move, and use Fit to see the whole reference.",
        "- The view changes with zoom. Zoomed far out you see read depth as orange bars. Zoomed out a little, reads that touch in a row "
        "are merged into solid orange blocks, so dense stretches stand out and gaps stay visible. Zoomed in you see each read as its own "
        "box, with mismatches and insertions or deletions marked. Zoomed in further, you see letters: dots where the read matches, coloured letters where it differs.",
        "- The part of a read that lines up with the reference is orange (the reverse strand a lighter orange; grey while the strand is "
        "unknown). The grey bar beside a read is the soft-clipped part that did not align. Mismatch colours (red, purple, green, black or "
        "white) never use orange, so a difference stays visible on an orange read.",
        "- Colour the reads by strand, identity, posterior or damage. With Damage colours on, a C to T difference near the 5' end of a read and "
        "a G to A difference near the 3' end get their own colours, because that is where ancient damage shows up.",
        "- Click a read for its details: length, strand, where it lines up, identity, score, posterior, the taxon it was assigned to and "
        "its other hits. Long lines (such as the reason) wrap, the text can be selected, and the buttons copy the details, the reason, "
        "the alignment, the read ID or the read as FASTA, or jump to the read's ledger row. Pointing at a read outlines it and tints its "
        "row, and a small tooltip gives its ID, identity and strand.",
        "- Display (toolbar and View menu): dots for matches, every letter, or letters only where the read differs from the reference. "
        "Bases colours the letters (standard A green, C blue, G yellow, T red; a Clustal-like scheme; a colour-blind-safe scheme; or "
        "monochrome). Mismatch chooses how a difference is marked (highlighted cell, coloured letter, or outline box). Order stacks the "
        "reads by start, or groups them by identity, posterior, strand or damage. The View menu also sets row height, letter size, "
        "kb or bp on the ruler, shading by identity and a crosshair column with a position readout. The Tracks menu shows or hides the "
        "overview, coverage, reference, consensus (letters or sequence logo) and gene tracks. Your choices are remembered.",
        "- The scroll bar under the plot is the visible range of the reference: drag it, or click either side, to move along it.",
        "- Go to takes a position, a range, ACCESSION:start-end, or a read ID. Export saves the current view as a PNG or SVG picture on the "
        "export theme, in the style you chose. Show in coverage plot outlines the same stretch on the Coverage tab.",
        "- Letters need the strand of each read. New files store it. For older files the window looks it up in the reference database "
        "(the NT BLAST database): it uses the one you chose under Reference database..., else the one named by FILLET_NT_BLASTDB, else "
        "the one recorded in the file, and says which. It looks up only the reads on screen, in the "
        "background, once. If none is found the window says 'No reference DB configured: click to set'.",
        "- On a big file the window does not ask you to index the whole file. It indexes only the reads assigned to the taxon you opened "
        "(and its descendants), kept in a side file next to the .fillet, and draws them as soon as that is done (seconds, not minutes). A "
        "taxon with more than 100,000 reads asks first. The button 'Index whole file in background (streamlined, may take minutes)' "
        "completes the index while you keep working (it asks first above 1 GB); it merges with what is already indexed, can be cancelled "
        "and picks up where it stopped. Until the whole file is indexed, 'All hits on this reference' (reads assigned to other taxa) is "
        "not available. Small files are indexed completely at once.",
        "- The window stays responsive on a large reference. Opening the file, reading the reference list and indexing run in the "
        "background and the bottom bar names the step (Opening, Indexing taxon, Loading reads, Resolving strands, Decoding reads, "
        "Fetching reference letters) with a Cancel button. While you zoom or drag, the picture you were looking at stays on screen with a "
        "thin line and a note that it is updating, and the reads for the new view are loaded once you pause for a moment. Reads of "
        "windows you have already seen are kept, so going back is instant. A paint never reads a file or runs a lookup, and pointing at "
        "a read does not either.",
        "- Crowded views are sampled, not frozen. At most 3,000 read boxes are drawn at once; when more reads are in view the window "
        "draws an even subset and says so on the canvas, for example 'showing 3,000 of 17,623 reads at this zoom; zoom in'. A very big "
        "stretch is loaded as a one-in-k sample (the status line says how many of how many); zooming in loads every read. In the "
        "letter view, letters are decoded in the background for the 600 reads nearest the middle of the view, a few at a time; the rest "
        "stay plain boxes until you zoom in. When the file already holds a precomputed coverage cache, the best reference and its depth "
        "profile appear at once while the reads are still being indexed.",
        "- The gene track draws genes, CDS, rRNA and tRNA features with labels. Annotations are ready once they have been fetched for the file. "
        "When you run fetch-annotations on a finished file, or when a run finishes with the annotations prefetch setting switched on "
        "(it is off by default, so a run never contacts NCBI unless you ask), Fillet downloads the GenBank record of every reference the viewer shows. It stores a compact "
        "gene table next to the file, so the track appears at once and nothing is fetched while you browse. If a reference has no stored "
        "annotation the track says so. Fetch annotations (toolbar or Annotations menu) still downloads a single record from NCBI, only "
        "after you confirm: the dialog shows the exact address and a size estimate, and a failed download (for example no network) just "
        "reports the reason. FlyGuide's barcode-locus extractor can do the same download when it is installed. Very large references "
        "(nuclear or bacterial chromosomes over 2 million bases) are not downloaded automatically.",
        "## The inspector's Alignment tab",
        "- The table lists reads with sample, read ID, length, the taxon assigned, its taxid, the posterior, a damage score, the number of "
        "alignment hits, and a status (assigned, conflicted or unclassified). By default only the 500 reads with the highest posterior "
        "are loaded (the header says 'cap 500'). The cap box raises it to 5,000 or 50,000, and Load entire node loads every read of the "
        "node (a node of more than 20,000 reads asks first; at most 200,000 are held in memory; Cancel stops the load). The table draws at "
        "most 10,000 rows at a time, filling in slices so the window stays responsive; use the filters (read ID, minimum damage) to "
        "narrow it, or Find by ID to search the whole file.",
        "- Selecting a read shows its alignment blocks: the read on top, the reference below and a match line between them, with the score, "
        "E-value, identity and alignment length. Several blocks mean the read matched several references.",
        "- Copy FASTA copies the selected read's sequence. The detail view under the table wraps long lines (for example the "
        "reason a read was filtered), so there is no sideways scrolling; you can select its text, and Copy details copies all of it.",
        "- The tab loads by itself when you click it (the 500-read default); see {{#inspector.bottom_panel|The bottom inspector}}.",
        "- Look at the mismatches: differences clustered at the read ends (C to T at the start, G to A at the end) are typical of "
        "{{deamination|ancient damage}}; differences all along a read suggest a diverged relative.",
        "Read lengths are plotted on the Damage tab: see {{#damage.fragment_length|Fragment length}}.",
    ),
    limits=("Files made before the strand of each read was stored show letters only once the reference database could be found to look "
            "the strand up (until then the reads are plain boxes and a banner says what to do). The consensus row uses the reads "
            "already drawn in view. Reads seen here are those stored in the "
            "file; a very crowded view caps the number of reads and rows drawn and says how many are hidden or sampled. Reading the "
            "payload of a read (for the letters, the strand lookup and the popup) can be slow on a network drive, so letters fill in "
            "gradually."),
    related=("damage.fragment_length", "details.damage", "coverage.plot", "inspector.bottom_panel"),
    source=(f"{_ALN}:505-560", "src/fillet/gui/alignment_window.py:1-60", "src/fillet/gui/alignment_canvas.py:1-30"),
))

register(Explainer(
    id="inspector.bottom_panel", area="alignment", level="medium",
    title="The bottom inspector",
    tooltip="The strip along the bottom with the Alignment, Coverage, Damage and Authentication tabs for the selected taxon.",
    short=("Click a tab and it fills in for the taxon you selected: a quick, small set of reads at first (so it is fast), with a "
           "cap box to load more. The same single row holds the Large view alignment button, the taxon name and read count, and one "
           "arrow to collapse or expand the strip."),
    learn_more=(
        "## The header row",
        "- Left: the tabs. Click Alignment, Coverage or Damage and that tab loads right away for the selected taxon, using a small default "
        "set of reads. Authentication follows the selection by itself. Clicking a tab while the strip is collapsed opens it.",
        "- Next to the tabs: the Large view alignment button, which opens the big, zoomable alignment window for the same taxon.",
        "- Middle or right: the selected taxon's name and its number of reads. With several taxa selected, the strip shows how many.",
        "- Far right: the '...' menu (Reload this tab, Reload all tabs, Load entire node for this tab, make the strip taller or shorter), "
        "the ? button, and one arrow that collapses the strip to just this row or expands it again. Right-click the row for the same menu.",
        "## Loading",
        "- Progress shows in the bar at the bottom of the window (the 'Loading coverage for ...' text and percentage). The small x next "
        "to it, or the Esc key, cancels the load. Choosing another taxon while a tab is showing refreshes only that tab; the other tabs "
        "load when you first click them.",
        "- Each tab has a cap box: raise it to load more reads, or choose Load entire node. Very large nodes ask first.",
        "- The row above the tabs says whether the tab is loaded for the selected node. It holds a Load for this node button, a "
        "Stop / Start button for a load in progress, and the On node click setting.",
        "- Always (the default) loads the visible tab when you click a node. Ask shows a small bar asking first when a different "
        "node is clicked (Load, Not now, Always, Manual). Manual never loads on a click.",
        "- In Ask mode a node with more than 20,000 reads asks Load, Load capped or Cancel. The choice is remembered. "
        "Authentication follows the selection in every mode.",
        "## Several taxa at once",
        "Hold Ctrl and click several nodes. The Coverage and Damage tabs then draw one set of curves per taxon, each in its own colour, "
        "with a legend. The Damage tab's Style button changes the colours, line widths, fill, grid, fonts and legend of that plot, with "
        "presets (GUI dark, PDF style, Publication white); your choice is remembered and used when you export.",
        "See {{#damage.plot|Reading the damage plot}}, {{#coverage.plot|Reading the coverage plot}} and "
        "{{#alignment.window|Reading the read alignments}}.",
    ),
    related=("alignment.window", "coverage.plot", "damage.plot"),
    source=(f"{_MAIN}:5673-5900", f"{_MAIN}:7900-7990"),
))

# ── Authentication tab (W62) ────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="authtab.plots", area="authtab", level="high",
    title="The Authentication tab: a text column and two plots you choose",
    tooltip="The text column lists the numbers; two plots, each picked from a drop-down, sit beside it.",
    short=("The tab is three columns in one row: the numbers for the selected taxon on the left, then two plots. Each plot has its own "
           "drop-down in the header (Left plot, Right plot) with the plots grouped as Classification, Damage, Spokes and Profiles, so you "
           "can mix and match any two and export them. The defaults are Classification evidence (posterior against reads) and "
           "Authentication (terminal C to T against coverage). Colour, Show, the x-axis measure, dot size and Export sit in the same "
           "header row."),
    learn_more=(
        "## The two plots",
        "- Left plot and Right plot choose what each slot shows. Classification: posterior against reads. Damage: terminal C to T "
        "against coverage, Damage against Coverage, Blank control against Damage. Spokes: C against A, Posterior against Robustness, "
        "Reads against Identity, the spoke heat strip and the mini radar charts. Profiles: damage, posterior and C against A for every "
        "taxon, one panel per kingdom. The same plot can be shown in both slots.",
        "- Classification evidence: the mean posterior of the taxon's reads (up) against its read count (across, log scale). Dot colour "
        "is the RELIC Posterior spoke's zone (the spoke rescales 0.80 to 0 and 1.00 to 1; zone edges sit at a raw posterior of 0.84, 0.88, "
        "0.92 and 0.96), the dashed lines mark those edges, the dotted line marks the evidence tier's default 0.90 pass mark, and "
        "dot size is the breadth of the reference covered.",
        "- Authentication: the pooled terminal C to T rate over the first five aligned positions (up) against a coverage measure "
        "(across; see {{#authtab.coverage_measures|breadth and coverage}}). The four corner labels say where a point falls; they "
        "describe where a point sits and are not a verdict on whether the DNA is ancient. Dot size is the read count. A one-line note "
        "under the plot names the measure on the x axis. Dot colour is the zone of the taxon's RELIC Damage spoke, the same colour as its "
        "Damage wedge in the spider chart (grey when the Damage spoke is not judged or not available); the horizontal guide lines are "
        "raw terminal C to T rates (raw C to T 2%, 5% and 10%), not zones.",
        "- With one sample the sample name is not repeated beside the dot (it is in the title); with several samples each dot carries its "
        "sample name. A node with no per-sample table is drawn as one point from its own numbers.",
        "## Header",
        "Left to right: the species and tier text, Colour (the plot's own zone, the evidence tier or the kingdom), Left plot, Right plot, "
        "X axis (only while a damage plot is on screen), Show, More plots, the size buttons, A+ and A-, Dots and Export. On a narrow panel "
        "the labels shorten, the size buttons fold into a Size menu, and finally the controls move to a second row.",
        "## Dots",
        "Dots with the minus and plus buttons changes the dot size in every plot (2 to 40 points; the setting is remembered); Fixed gives "
        "every dot the same size, otherwise the size follows the read count (breadth on the posterior plot). Each plot's settings menu "
        "has its own Dot size and Size by choices. Exports use the same sizes.",
        "## Hover and click",
        "Hover a dot for its name, reads, damage, posterior, coverage numbers, C, A and tier. Over an empty part of the plot the "
        "plot's help text appears instead (also behind the question-mark icon in the plot's title bar). Click a dot, when many taxa "
        "are shown, to select that taxon in the tree.",
        "## Resizing and dividers",
        "The dividers between the text column and the plots, and between the two plots, can be dragged; their positions are remembered. "
        "H+ and H- make the plots taller or shorter, W+ and W- wider or narrower, and Fit returns to filling the space. Titles, axis "
        "labels and the legend are laid out automatically so they do not overlap or run off the edge at any size, in light and dark themes.",
        "## Many taxa at once",
        "The Show box switches the plots from one node to many taxa, one point per taxon. 'Top N by reads' takes N of 10, 25, 50, 100 or "
        "your own number; 'Top N in a clade' and 'Entire kingdom' take a group (Animals, Plants, Fungi, Bacteria, Archaea, Viruses, "
        "Protists, Other); 'Selected nodes' plots the nodes you Ctrl+clicked. A second row then offers Ranks (species and below, genus "
        "only, or all), Min reads, Labels (names the largest K taxa; the others show their details on hover) and Density (a hexbin or "
        "smoothed gradient under the dots, for thousands of taxa).",
        "## Export",
        "Each plot has its own export button (PNG, PDF or SVG; a white page unless the Export theme is dark; live text, no pictures). "
        "The header Export menu writes both plots at once, the authenticity overview PDF (see {{#export.auth_overview|the overview "
        "PDF}}), or every plot of the gallery to a folder. More plots opens a scrolling gallery of all plots for browsing. Every number "
        "comes from the same calculation as the spider chart and the evidence tier; nothing is recomputed. See {{@C|the C score}} and "
        "{{@A|the A score}} for what C and A mean.",
    ),
    related=("inspector.bottom_panel", "export.auth_overview", "authtab.coverage_measures"),
    source=("src/fillet/gui/auth_panel.py:150-330", "src/fillet/gui/auth_plot_cards.py:30-120",
            "src/fillet/auth_plots.py:1-60", "src/fillet/posterior_zones.py:12-57"),
))

register(Explainer(
    id="authtab.coverage_measures", area="authtab", level="high",
    title="Breadth, coverage evidence, bin evenness and depth: what each can and cannot show",
    tooltip="Base-level breadth is small for a big genome at modest read counts; the Coverage spoke asks whether reads are spread as random placement predicts.",
    short=("Breadth is the fraction of the reference's bases covered at least once. With N reads of length L on a reference of length R "
           "random placement gives about 1 - exp(-N x L / R): 5,470 reads of 51 bp on a 3.4 Mb genome cover only about 8 percent, however "
           "real the taxon is. The Coverage spoke on the spider chart is evidence-based instead: it asks whether the reads are spread as "
           "random placement predicts, without large gaps or stacking."),
    learn_more=(
        "## The measures on the x axis of the damage plots",
        "- Coverage spoke (the default): the spider chart's value. It compares the distinct 50 bp windows hit with what random placement "
        "would hit, takes breadth on a log scale, counts distinct loci, adds a coarse 200-bin spread and largest-gap check where the "
        "file has it, and is zeroed by stacking. It is the same number as the Coverage spoke of the spider chart.",
        "- Breadth (bases of at least 1x): the fraction of bases covered. It rises with reads x length / genome length, so a large "
        "genome at a modest read count has a small breadth even when the evidence is good. It does not say whether reads are spread or "
        "stacked.",
        "- Bin evenness (coarse): the share of about 200 equal bins that hold a read. Random placement fills nearly every bin once there "
        "are about five reads per bin (a 3.4 Mb genome has bins of about 17 kb), so a high value is expected and shows only that there "
        "are no big gaps. It needs a file written with the coarse coverage terms.",
        "- Observed / expected breadth: observed coverage divided by what random placement of the same reads would give (1 means as "
        "random placement predicts). It removes the genome-size effect; values near 1 mean the reads are spread like a genome-wide "
        "source, values well below 1 mean the reads pile up in few places.",
        "- Mean depth (log): reads x read length / reference length. It lets taxa with different genome sizes be compared on equal "
        "footing; no zone lines are drawn.",
        "## What tells genuine presence from stacking at a conserved locus",
        "Stacking puts many reads on a small part of the genome: a high top-locus fraction or stack concentration, a high Gini of the "
        "depth profile together with an observed / expected value well below 1, and a handful of bins or windows holding all the reads. "
        "A taxon that is really present gives observed / expected near 1, a Gini close to the value random placement produces for "
        "that many reads, and no dominant locus. Neither base-level breadth nor the share of coarse bins separates the two on its own.",
        "## Coverage tab Score",
        "The 'Cov. score (loaded reads)' badge in the Coverage tab is breadth x evenness of 1,000 bins of the reads that tab loaded (2,000 by default), so it "
        "rises with the number of reads loaded and is not the Coverage spoke. Compare taxa by the spoke or by observed / expected.",
    ),
    related=("authtab.plots", "coverage.plot"),
    source=("src/fillet/authenticity_spokes.py:949-990", "src/fillet/auth_plots.py:395-460",
            "src/fillet/gui/coverage_panel.py:104-155"),
))

register(Explainer(
    id="export.auth_overview", area="export", level="high",
    title="The authenticity overview PDF",
    tooltip="One editable PDF per library with every taxon on kingdom-organised scatter plots, coloured by evidence tier.",
    short=("Written at the end of every run next to the other PDFs (the config can switch it off in its export section), or for an "
           "existing file with the command 'fillet auth-overview' followed by the file name. It shows all taxa that received reads on "
           "posterior against reads, damage against breadth and C against A, coloured by evidence tier, with only the largest taxa of each "
           "kingdom named."),
    learn_more=(
        "## What is in it",
        "- Page 1: the three plots with all taxa together. Pages 2 to 4: one page per plot, with a combined panel and one panel per "
        "kingdom (Animals, Plants, Fungi, Bacteria, Archaea, Viruses, Protists, Other). Last page: a legend with the tier colours and a "
        "short guide to reading the plots.",
        "- Point colour is the evidence tier (a count of evidence lines, not a verdict). Point size is the read count. The largest "
        "taxa of each kingdom are labelled (6 per kingdom panel, 12 in the combined panels); labels that would collide are left out.",
        "- Every taxon the classifier assigned reads to directly is plotted, at any rank, pooled across samples exactly as in the viewer. "
        "A taxon with no measured value for a plot (for example no damage estimate) is absent from that plot only.",
        "## Editable",
        "White page by default (the Export theme can choose a dark page), live text in embedded TrueType (Type 42) fonts, and no pictures: "
        "every point, line and label can be edited in Illustrator or Inkscape.",
        "## Safe to run",
        "It only reads the finished .fillet file, the same way the viewer does. Classification results are identical with it on or off, "
        "and a problem drawing it never fails a run.",
    ),
    related=("authtab.plots",),
    source=("src/fillet/auth_plots.py:1000-1220", "src/fillet/cli.py:4420-4450"),
))

# ── assembly readiness ──────────────────────────────────────────────────────────────────────────────────────────────

def _readiness_table() -> str:
    from .assembly_readiness import TIER_DESCRIPTIONS as T
    return "\n".join([
        "| Grade | Meaning |", "| --- | --- |",
        f"| A | {T['A']} |", f"| B | {T['B']} |", f"| C | {T['C']} |", f"| D | {T['D']} |",
        f"| competing | {T['COMPETITIVE']} |", f"| ? | {T['?']} |",
    ])


register(Explainer(
    id="assembly.readiness", area="assembly", level="medium",
    title="Assembly readiness",
    tooltip="Grades A to D for whether a taxon's reads cover enough of a reference to try assembling a genome.",
    short=("Assembly readiness asks a practical question: are there enough reads, spread widely enough, to attempt a genome? "
           "It is graded A (best) to D, the coverage class that the coverage plots print as 'Coverage class A'. It is not the evidence tier: it does not say how strong the evidence for the call is."),
    learn_more=(
        "## Grades",
        _readiness_table,
        "Grades are judged from the exact base-level coverage of the main reference using all of the taxon's direct reads. Hover a Readiness "
        "cell to see the numbers that taxon got.",
        "## Columns",
        "- Genome type: mitochondrion, chloroplast, bacteria or nuclear; the type changes how big the reference is assumed to be.",
        "- Est. depth and Est. breadth: the estimated average depth and the percent of the reference covered at least once.",
        "- Windows: how many distinct stretches have reads, a proxy for evenness.",
        "- Stk conc. ({{stacking|stack concentration}}): the fraction of reads on the busiest position; high suggests a false positive.",
        "- Comp. auth.: a composite evidence score that combines breadth, damage, posterior and other signals. A guide, not a verdict on "
        "whether the DNA is ancient.",
        "- Notes: why this grade was given, including any caveats.",
        "## Competing species",
        "When two or more species of the same genus both reach grade A or B and their reads are often conflicted (an average conflicted "
        "fraction of 0.30 or more), they are marked as competing: map against all their references together instead of assembling each "
        "alone. See {{#details.conflicted|Conflicted reads}}.",
        "A is a candidate, B is partial coverage (often enough for an organelle), C is low coverage, and D is not a candidate; ? means "
        "fewer than 10 direct reads or no coordinates.",
        "## Loading speed: the precomputed cache",
        "Working out the grades needs every read's position on its reference, which on a multi-gigabyte file takes minutes. Files written "
        "by a recent Fillet store the result inside the file when the run is exported (on by default; the export section of the config can "
        "switch it off), and this tab then opens at once. For older files the tab shows a banner: 'No precomputed assembly cache for this "
        "file: computing...'. The table fills in while it works (every taxon appears straight away, then each one's reference and grade "
        "are filled in, largest first), Refresh restarts the load, and the button Build cache (sidecar) saves the result next to the file "
        "as <file>.guicache so the next open is instant. The same can be done from the command line with fillet add-gui-cache; the "
        "original file is never rewritten. The cache holds the same numbers the slow path computes; a cache that does not match the file "
        "(for example after the file changed) is ignored.",
    ),
    limits=("The thresholds are rules of thumb for ancient-DNA data, and the genome sizes used for depth and breadth are approximations "
            "when the exact reference length is not available. Assembling real ancient genomes is often possible only for the "
            "mitochondrion or chloroplast."),
    related=("details.conflicted", "toptaxa.table", "coverage.plot", "tier.evidence"),
    source=(f"{_ASM}:48-146", f"{_ASMR}:84-91", f"{_ASMR}:93-117", f"{_ASMR}:143-144", f"{_ASMR}:1027-1063"),
))

# ── read fate ───────────────────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="readfate.funnel", area="readfate", level="medium",
    title="Read fate",
    tooltip="Where every read went: dropped in preprocessing, not aligned, left unclassified, or assigned to a taxon.",
    short=("The Read Fate tab is a funnel. It starts with every read that entered the pipeline and shows how many were dropped at each "
           "stage, and what finally happened to the rest. It is the place to check where reads were lost."),
    learn_more=(
        "## The stages",
        "- Preprocessing: duplicates, adapter-contaminated, too short and low-quality reads are dropped. Input and Passed rows bracket it.",
        "- Screening: the KrakenUniq pass; shown for information only, reads are not dropped by it.",
        "- Classification: no alignments, assigned, the unclassified groups, and reads marked as contaminant. See {{#readfate.fates|What each fate means}}.",
        "## The columns",
        "- % of input: the row's reads as a share of ALL reads that entered the pipeline.",
        "- % of stage: the row's reads as a share of the reads that reached THIS stage, after upstream drops.",
        "## The summary strip",
        "- Input: all reads that entered, before preprocessing.",
        "- Assigned: reads classified to a taxon, including reads whose taxon was filtered out and which were rolled up to an ancestor "
        "(they are still classified, at a higher rank).",
        "- Novel: reads that aligned but could not be confidently classified. They are not the reads with no hits. See {{novel_reads|Novel reads}}.",
        "- Unclassified: no hits, no alignments, plus the novel reads.",
        "The Open Ledger button gives a per-read drill-down (one line for each read) when a ledger was built for the run.",
    ),
    related=("readfate.fates", "run.aligner_screening", "plausibility.audit"),
    glossary=("read_fate",),
    source=(f"{_FATE}:1-8", f"{_FATE}:56-78", f"{_FATE}:170-207", f"{_FATER}:1109-1139", f"{_FATER}:86-98"),
))

register(Explainer(
    id="readfate.fates", area="readfate", level="medium",
    title="What each read fate means",
    tooltip="Plain-language meaning of every fate row: assigned, no hits, demoted, too broad, above the rank cap, and so on.",
    short="The Fate column uses short names. This page says in words what happened to the reads in each row.",
    learn_more=(
        "| Fate row | What happened to these reads |",
        "| --- | --- |",
        "| Dropped: PCR duplicates | identical copies of the same fragment, counted once |",
        "| Dropped: adapter contamination | mostly sequencing adapter, not DNA of interest |",
        "| Dropped: too short | too short to align reliably |",
        "| Dropped: low quality / merge fail | poor base quality, or paired reads that could not be merged |",
        "| No LAST alignments | the read matched nothing in the reference database at all |",
        "| Classified (assigned taxon) | the read was assigned to a taxon |",
        "| Classified at higher rank | its taxon was filtered out, so it was moved up to the nearest surviving ancestor |",
        "| Unclassified: no candidate hits | it aligned, but nothing survived the hit filters |",
        "| Unclassified: EM demoted (low posterior) | after the refinement step the read was no longer confident enough for any taxon |",
        "| Unclassified: LCA too broad | the only safe call was so high in the tree that it was left unassigned |",
        "| Unclassified: above rank cap | the call would have been above the highest rank the run allows |",
        "| Unclassified: other / chimera | none of the above, for example a read mixing two sources |",
        "| Marked as contaminant | belongs to a taxon on the contaminant list |",
        "The reads in the last four unclassified rows are the novel reads: they aligned, but the evidence was not strong enough.",
    ),
    limits="A large novel share often means the true source is missing from the database or only distant relatives are in it.",
    related=("readfate.funnel",),
    source=(f"{_FATER}:80-114", f"{_FATER}:121-159", f"{_FATE}:30-54"),
))

# ── plausibility audit ──────────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="plausibility.audit", area="plausibility", level="medium",
    title="Plausibility audit",
    tooltip="A record of taxa the ecology checks doubted, whether or not they were removed.",
    short=("Two optional checks ask whether a taxon is ecologically believable. This tab lists every taxon either check doubted, "
           "so you can inspect them even when nothing was removed. Both checks are off by default."),
    learn_more=(
        "## The two checks (the Gate column)",
        "- Organelle gap: the taxon's reference sequences are thin, judged from several signals together.",
        "- Ecological implausibility: the taxon is far outside its known range, judged from {{gbif|GBIF}} and palaeo records. See "
        "{{plausibility|Ecological plausibility}}.",
        "## The other columns",
        "- Weight: the multiplier the check would apply to the composite evidence score (or did apply, when the check is switched on).",
        "- Composite before and after: the composite evidence score without and with that multiplier. They are identical when the check "
        "is off, which is the usual case.",
        "- Suppressed: whether the taxon was finally removed from the output by a later hard filter, for example a minimum composite "
        "evidence score.",
        "## Where else it shows",
        "A hollow orange ring with an exclamation mark on the rim of a tree node (lower left) points here: see {{#tree.badges|Node badges}}. "
        "A teal disc means regional or fossil support instead.",
        "The strip at the top gives the totals: Flagged, Suppressed and Surviving.",
    ),
    limits=("Both checks are experimental and off by default because they can wrongly doubt real taxa when the regional table is thin; "
            "a flag is a prompt to look, not a verdict."),
    related=("tree.badges", "details.support", "readfate.funnel"),
    source=(f"{_PLAUS}:1-10", f"{_PLAUS}:26-50", f"{_PLAUS}:158-171", "src/fillet/relic_lca.py:6728-6808"),
))

# ── export ──────────────────────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="export.theme", area="export", level="medium",
    title="Export theme",
    tooltip="Exported figures use a white page by default; you can switch every export to a dark background.",
    short=("Figures you export (tree, charts, coverage, damage, Krona and the HTML report) are drawn on white with dark ink by default, "
           "ready for papers. The choice is remembered and shared by all export buttons."),
    learn_more=(
        "- In the GUI, open Export and tick Export figures on a dark background to switch; untick for white. It is separate from the theme "
        "you use on screen.",
        "- On the command line, figure commands take an export theme option (light or dark), and the environment variable "
        "FILLET_EXPORT_THEME overrides the saved choice.",
        "- Colours that would be hard to read on white are darkened while keeping their hue.",
        "See also the damage figure on its own: {{#damage.plot|Reading the damage plot}}.",
    ),
    related=("damage.plot",),
    source=("src/fillet/export_theme.py:1-20", f"{_MAIN}:7057-7071", "src/fillet/export_theme.py:67-72"),
))


# ── evidence heatmap and tier overlay ───────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="tier.heatmap", area="tier", level="medium",
    title="Evidence heatmap",
    tooltip="Taxa by samples, one read count per cell, with each cell's evidence-tier symbol in the corner.",
    short=("The evidence heatmap shows which taxa were found in which samples and how many reads each has, with a small symbol in each "
           "cell for the taxon's evidence tier in that sample. Use it to see at a glance which detections are well supported."),
    learn_more=(
        "- In the GUI: Analysis > Quick chart > Evidence heatmap. Analysis > Export evidence heatmap files writes a PDF with editable "
        "text, an SVG, a PNG and a TSV of the numbers.",
        "- On the command line: the fillet plot command with the evidence-heatmap chart type, given the files or the folder that holds them. Options choose how "
        "many taxa, the rank, a minimum read count and which tiers to mark.",
        "- Blank (negative-control) samples are left out by default, so their reads cannot decide which taxa are shown or fill the "
        "summary rows. In the GUI the heatmap follows the ticked samples (blanks start unticked). On the command line the "
        "include-controls option of the plot command keeps them; they are then labelled [blank].",
        "- Each cell holds one number, the reads assigned directly to the taxon (or the reads including descendants if you choose "
        "cumulative). Colour bins run from few reads to many.",
        "- The symbols are the same shapes and colours as on the tree; see {{#tier.legend|The tier legend and badges}}. Tiers are read "
        "from the files and never recomputed.",
    ),
    limits="A symbol is a tally of evidence lines, not a probability; see the limits on the Evidence tier page.",
    related=("tier.legend", "tier.evidence"),
    source=("src/fillet/evidence_heatmap.py:1-60", "src/fillet/tier_symbols.py:1-30"),
))

register(Explainer(
    id="tier.overlay", area="tier", level="medium",
    title="Tier symbols on the charts",
    tooltip="An optional toggle that draws each taxon's evidence-tier symbol on the Analysis charts; off by default.",
    short=("The Tier symbols toggle above the chart options draws the evidence-tier symbol on the Heatmap, Bubble, Bar and Damage vs "
           "Reads / Breadth charts. It is off by default and only draws: no tier is changed."),
    learn_more=(
        "- Switch it on above the chart options. You can set the symbol size, the colour intensity, whether filled symbols get a "
        "black outline, and which tiers to show.",
        "- On the Heatmap and Bubble charts the symbol is drawn per taxon and sample; on the Bar chart at the end of each bar; on the "
        "Damage charts beside each point.",
        "- Exported charts (PNG, SVG, PDF and clipboard) carry the symbols. The choices are remembered between sessions.",
        "See {{#tier.legend|The tier legend and badges}} for what each symbol means.",
    ),
    related=("tier.legend", "tier.heatmap"),
    source=("src/fillet/tier_overlay.py:1-40", "src/fillet/tier_symbols.py:1-30"),
))
