"""Explainer content, part A (W37 B3): taxon details, evidence tier, toolbar filters, tree view, run dialog.

Every claim was checked against the code listed in each entry's ``source`` field (internal; file:line at the time of
writing, 2026-11-26).  Tier wording, glyphs, thresholds and shipped defaults are read from the live constants at render
time; do not type them here.  Plain language, no code identifiers, honest about limits.
"""
from __future__ import annotations

from typing import Dict, List

from .explainers import Explainer, register, support_levels, tier_colours

_TREE = "src/fillet/gui/tree_graphics.py"
_MAIN = "src/fillet/gui/main_window.py"
_BADGES = "src/fillet/badges.py"
_SPOKES = "src/fillet/authenticity_spokes.py"
_ETIER = "src/fillet/evidence_tier.py"
_RUN = "src/fillet/gui/run_dialog.py"
_CFG = "src/fillet/data/default_config.toml"

_COLOUR_WORD = {"#f5c400": "gold", "#d9dee4": "silver", "#56b4e9": "sky blue", "#cc79a7": "purple",
                "#8c8c8c": "grey", "#d62728": "red"}


def _g(x) -> str:
    """Compact number: 0.4 -> '0.4', 50.0 -> '50'."""
    return f"{float(x):g}"


# ── dynamic builders (live constants) ───────────────────────────────────────────────────────────────────────────────

def _shape_cell(t: int) -> str:
    """Plain shape name for the tier (MetaMerge set: hexagon, pentagon, square, diamond, triangle, X) -- names, not glyphs."""
    from .tier_symbols import SHAPE_NAMES
    return SHAPE_NAMES[t]


def _tier_rows() -> str:
    from . import authenticity_spokes as S
    cols = tier_colours()
    rows = ["| Tier | Badge | Colour | Meaning |"]
    for t in (1, 2, 3, 4, 5, 6):
        c = cols.get(t, "")
        rows.append(f"| {t} | {_shape_cell(t)} | {_COLOUR_WORD.get(c, c)} | {S.TIER_WORDING_C6[t]} |")
    return "\n".join(rows)


def _tier_short_rows() -> str:
    from . import authenticity_spokes as S
    cols = tier_colours()
    rows = ["| Badge | Colour | Evidence tier | In one phrase |"]
    for t in (1, 2, 3, 4, 5, 6):
        c = cols.get(t, "")
        rows.append(f"| {_shape_cell(t)} | {_COLOUR_WORD.get(c, c)} | {t} | {S.TIER_SHORT[t]} |")
    return "\n".join(rows)


def _tier_line_table() -> str:
    from . import evidence_tier as E
    st = {**E.C5_DEFAULTS, **E.C6_DEFAULTS}
    return "\n".join([
        "| Evidence line | Counted as met when (default settings) | Counted as unmet when |",
        "| --- | --- | --- |",
        "| Damage | the taxon's reads show the ancient-DNA end damage typical of its library | its damage is clearly below the library's own |",
        f"| Coverage | the {{{{@Coverage|Coverage spoke}}}} is at least {_g(st['c5_min_coverage'])} | the spoke is below that, or a stacking warning fired |",
        f"| Posterior | the mean posterior is at least {_g(st['c5_min_posterior'])} | it is lower |",
        f"| Reads | at least {_g(st['c5_min_direct_reads'])} direct reads | fewer |",
        f"| Blank control | (only when the run had a blank control) the blank fraction is at most {_g(st['c5_max_blank_fraction'])}, and the blank rule that can cap the Authenticity score has not fired (the taxon is not demonstrably at least as common per read in the blank) | the blank fraction is higher, or that blank rule fired |",
        f"| Robustness | the {{{{@Robustness|Robustness spoke}}}} is at least {_g(st['c6_min_robustness'])} | it is lower |",
        f"| Identity | (species level and below only) the {{{{@Identity|Identity spoke}}}} is at least {_g(st['c6_min_identity'])} | it is lower |",
        "| Ecological plausibility | the regional table, pollen or fossil records support the taxon | the plausibility check found it far outside its known range |",
    ])


def _tier_how_text() -> List[str]:
    from . import evidence_tier as E
    st = {**E.C5_DEFAULTS, **E.C6_DEFAULTS}
    n_lines = len(E.C6_LINE_NAMES)
    return [
        f"The tier counts up to {n_lines} yes/no evidence lines: one for each of the seven spokes of the chart "
        "(Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity) plus ecological plausibility. "
        "A line that cannot be assessed for a taxon is left out of the count (a missing blank control or regional table is "
        "never held against a taxon). The one exception is damage: when a taxon's damage cannot be judged, the tier is capped "
        "by the damage gate below, so a taxon in an undamaged or UDG-treated library cannot reach tier 1.",
        _tier_line_table(),
        f"A taxon reaches tier 1 only when every line that can be assessed is met and at least {int(st['c6_min_lines_for_t1'])} "
        "lines could be assessed. Tier 2 also tolerates one unmet Coverage line, but only a moderate shortfall "
        f"(Coverage spoke at least {_g(st['c6_t2_min_coverage'])}), and only when at least three lines are met. "
        "A stacking warning (stacked-locus or high-SES warning) also excludes tier 2 and puts the taxon in tier 3, so many true "
        "calls at a higher rank (genus, family, order) sit in tier 3: tier 3 is a conservative label for these. "
        "A taxon whose every assessable line is met but which has too few assessable lines for tier 1 is tier 2 (if at least three are met), not tier 1. "
        "The exact wording of each tier is in the table below; it is the same wording as the hover text and the legend.",
        _tier_rows(),
    ]


def _tier_gates_text() -> List[str]:
    from . import evidence_tier as E
    st = {**E.C5_DEFAULTS, **E.C6_DEFAULTS}
    t0 = E.T0_SUMMARY_DEFAULTS
    return [
        "## Two rules that can lower a tier",
        "- Damage gate: a tier can only be lowered, never raised. If a taxon's damage is clearly below its library's, the tier "
        f"is capped at {int(st['c5_cap_below_library'])}; if the damage is inconclusive or mixed, at "
        f"{int(st['c5_cap_inconclusive'])}. That includes every taxon of a file made by an older version that stored no "
        "per-position damage counts, whatever its library, unless the pooled rate it did store clearly shows damage in a "
        "damaged library. Where the damage was measured but there is nothing to compare it with, in an undamaged or "
        f"UDG-treated library (where damage is not expected), the cap is {int(st['c5_cap_undamaged_library'])}.",
        f"- Flag rule: a taxon is flagged as likely contamination (tier 6) in any of three cases. You marked it as a contaminant. "
        f"More than half of its weighted reads are in the blank ({_g(0.5)}). Or it is at least {_g(t0['blank_rate_ratio_reject'])} "
        f"times more common per read in the blank than in your sample, and the blank holds at least "
        f"{_g(t0['blank_rate_ratio_min_blank_reads'])} reads of it.",
    ]


def _tier_limits() -> str:
    from . import authenticity_spokes as S
    return (f"The tier thresholds are {S.TIER_C6_PROVISIONAL_NOTE}. In simulated libraries tier 1 held "
            f"{S.C6_T1_SHARE_PHRASE}. {S.C6_TIER_PRECISION_PHRASE} Tier 1 is therefore not a guarantee. Tiers describe called "
            "taxa after the classifier's gates; lower tiers (3 to 5) are not an FP-free guarantee. Always read the tier together with the spider chart, "
            "the coverage and damage plots, and your blanks.")


def _support_rule(v: dict) -> str:
    tier = "any evidence tier except flagged" if v["tier"] >= 5 else f"evidence tier 1 to {int(v['tier'])}"
    return (f"at least {int(v['reads'])} reads, and (mean damage at least {_g(v['damage'])} or mean posterior at least "
            f"{_g(v['posterior'])}), and {tier}")


def _support_table() -> str:
    L = support_levels()
    rows = ["| Level | What a taxon needs to stay visible |", "| --- | --- |",
            "| All | nothing: no taxon is hidden |"]
    rows.append(f"| 3 reads or more | at least {int(L['minimal']['reads'])} reads; nothing else |")
    rows.append(f"| 10 reads or more | at least {int(L['low']['reads'])} reads; nothing else |")
    for key, label in (("moderate", "Moderate"), ("confident", "Confident (default)"), ("high", "High")):
        rows.append(f"| {label} | {_support_rule(L[key])} |")
    rows.append("| Flagged | only taxa that carry a quality flag |")
    return "\n".join(rows)


def _support_short() -> str:
    L = support_levels()
    c = L["confident"]
    return ("This filter hides taxa that are weakly supported, and it is already on when a file first opens: the default, "
            f"Confident, keeps only taxa with at least {int(c['reads'])} reads and evidence tier 1 to {int(c['tier'])}, that also show some damage or a high posterior. "
            "Choose All to see everything.")


# ── details panel ───────────────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="details.table", area="details", level="high",
    title="Reading the Taxon details table",
    tooltip="The numbers for the selected taxon: how many reads, how spread out they are, and how worn they look.",
    short=("The table is a set of clues about one taxon call. Counts come first, then how the reads are spread over the "
           "reference genome, then how old the DNA looks. No single number decides anything: read them together, and next to "
           "the spider chart below the table."),
    learn_more=(
        "## How to read it",
        "The table has four main blocks. Each block has its own help page, and every row has a hover tip.",
        "- Classification: how many reads, and how sure the program is. See {{#details.reads|Direct, clade and weighted reads}}.",
        "- Coverage: where on the genome the reads landed. See {{#details.coverage|Coverage and pile-up rows}}.",
        "- Damage and evidence: the damage measures and the {{#tier.evidence|evidence tier}}. See {{#details.damage|Damage rows}}.",
        "- Abundance and support: reads per million, and regional, pollen and fossil support. See {{#details.support|Abundance and support rows}}.",
        "## Three quick patterns",
        "- Strong call: many direct reads, a high mean posterior, reads spread over many windows, and damage that matches the library.",
        "- Pile-up: few covered windows and a high stack concentration. The reads are probably from one conserved stretch of DNA "
        "that many species share, which is the classic false-positive shape.",
        "- Blank-contaminated: a high blank fraction. The taxon is probably reagent or laboratory DNA.",
        "Each row has a label on the left and its value beside it; a long label is cut short with an ellipsis and its full name and a "
        "hint appear when you hover over it. Narrow panels wrap values instead of scrolling sideways.",
        "Rows that are missing mean the file does not hold that measurement (for example, files made by older versions) or the "
        "value does not apply.",
    ),
    limits="The table shows measurements, not conclusions. None of its numbers is a probability that the call is correct.",
    related=("details.reads", "details.coverage", "details.damage", "details.support", "tier.evidence"),
    source=(f"{_MAIN}:784", f"{_MAIN}:1285", f"{_MAIN}:1323", f"{_MAIN}:1379"),
))

register(Explainer(
    id="details.reads", area="details", level="high",
    title="Direct, clade and weighted reads",
    tooltip="Direct reads stop at this taxon; clade reads include everything below it; weighted reads add each read's posterior instead of 1.",
    short=("Direct reads were assigned to exactly this taxon. Clade reads are the direct reads plus those of every taxon below it. "
           "Weighted reads are a clade total in which each read adds its posterior (0 to 1) instead of 1; no read is split between taxa."),
    learn_more=(
        "## The rows",
        "- {{direct_reads|Direct reads}}: reads whose final assignment stopped at this node. For example, a genus might show 380 "
        "direct reads: these could not be pinned to one of its species.",
        "- {{clade_reads|Clade reads}}: the direct reads plus the reads of all descendants, for example 412 for that genus. "
        "It is never smaller than the direct reads.",
        "- Weighted reads: a clade total like Clade reads, but every read adds its {{posterior|posterior}} instead of 1, so a read that is "
        "70 percent sure counts as 0.7 (at its own node and every ancestor). Reads are never split between taxa. "
        "This is usually the fairer size of a taxon.",
        "- Mean posterior: the plain average of the per-read posteriors over all clade reads (direct and descendants, whatever rank "
        "they stopped at). It is a score share among near-best hits, not the probability that the call is right, and nearly every "
        "taxon sits at 0.96 to 1.00. The Posterior spoke rescales it from 0.80 (empty) to 1.00 (full); the evidence tier's posterior "
        "line passes at 0.90. With several samples the highest value is shown.",
        "- Conflicted reads (whole clade, any conflict) and Conflicted fraction (this node's direct reads, cross-clade conflict only): "
        "see {{#details.conflicted|Conflicted reads}}.",
        "## Which count does the tree use?",
        "Node size uses the clade count by default and the Display option Count can switch it to direct reads; the evidence filter's read minimum "
        "has its own choice of direct or cumulative reads. "
        "See {{#display.count_norm|Count, norm and scale}} and {{#toolbar.evidence_filter|Evidence filter}}.",
    ),
    limits="Counts depend on the database: a missing species makes its reads fall back to a broader group.",
    related=("details.table", "details.conflicted", "display.count_norm"),
    source=(f"{_MAIN}:1304", f"{_MAIN}:784-807", f"{_TREE}:115-123"),
))

register(Explainer(
    id="details.conflicted", area="details", level="medium",
    title="Conflicted reads (amber wave badge)",
    tooltip="Reads whose candidate taxa sit in unrelated branches of the tree, so no single group fits comfortably.",
    short=("A conflicted read matches taxa in different, unrelated branches. When half or more of a taxon's direct reads are "
           "conflicted, the tree shows an amber wave badge: treat that call as tentative."),
    learn_more=(
        "A read is conflicted when the taxa it could belong to do not share a close home in the tree, for example one candidate "
        "is a marine mammal and another a terrestrial one. The program then assigns the read to a common ancestor and marks it. "
        "See {{em_conflict|Conflicted read}}.",
        "- Conflicted reads: how many reads of this taxon and everything below it carry any conflict mark (a clade count).",
        "- Conflicted fraction: the share of this node's own direct reads that carry the cross-clade conflict mark, a narrower "
        "definition. It appears when it is above zero (a dash means the node has no direct reads), "
        "and a [~] marker is added at 50 percent or more.",
        "- On the tree, the amber wave badge appears beside the node under the same 50 percent rule, only for taxa with direct reads. "
        "In Assembly readiness, species of one genus whose average conflicted fraction is 0.30 or more are flagged as competing. "
        "See {{#assembly.readiness|Assembly readiness}}.",
        "Higher ranks such as family and order collect conflicted reads naturally; the badge is most informative on species and genera.",
    ),
    limits="The 50 percent cut-off for the badge is a display choice, not a statistical test.",
    related=("details.reads", "tree.badges", "assembly.readiness"),
    source=(f"{_MAIN}:1312-1319", f"{_TREE}:1215-1236", "src/fillet/assembly_readiness.py:143", "src/fillet/assembly_readiness.py:1044-1049"),
))

register(Explainer(
    id="details.coverage", area="details", level="high",
    title="Coverage and pile-up rows",
    tooltip="Where on the reference genome the reads landed: real DNA is spread out, false hits pile up in a few spots.",
    short=("Real DNA from an organism lands all along its genome. A false positive built from one stretch of DNA that many species "
           "share lands in only a few places. These rows measure how spread out the reads are."),
    learn_more=(
        "## The rows",
        "- Blank fraction (now in its own Blank control section): the share of the taxon's weighted reads that are also found in the "
        "blanks (negative controls). More than 0.1 suggests laboratory contamination. The Blank ctrl spoke is built on the Blank rate "
        "ratio shown beside it, not on this share. See {{blank|Blank control}}.",
        "- Best breadth / Mean breadth: the {{breadth|fraction of a reference}} covered by at least one read, for the best reference "
        "and on average. High means spread out; near zero means a pile-up.",
        "- Max stack depth: the largest number of reads on any single base of any reference.",
        "- Stack concentration: the peak {{stacking|stack}} depth divided by the evidence reads. Near 1: almost all reads pile on one spot; "
        "near 0: spread evenly.",
        "- Unique refs: how many different reference sequences received at least one read.",
        "- Covered windows: how many distinct 50-base stretches (summed over references) got at least one read.",
        "- Win/ref (mean): covered windows divided by unique refs. Very low values together with a high stack score suggest one "
        "conserved locus instead of a genome.",
        "- Max per-ref SES: the {{stack_ses|stack excess score}} of the worst reference. About 1 is even; large is a pile-up.",
        "These feed the {{@Coverage|Coverage spoke}} of the chart. The Coverage tab shows the same reads as a picture: see "
        "{{#coverage.plot|Reading the coverage plot}}.",
    ),
    limits=("Very short genomes (mitochondria, chloroplasts) and taxa with few reads can look piled-up by chance; "
            "the spoke compares against what random placement would give."),
    related=("details.table", "coverage.plot"),
    source=(f"{_MAIN}:1331-1348", f"{_MAIN}:818-835", f"{_MAIN}:806-817"),
))

register(Explainer(
    id="details.damage", area="details", level="high",
    title="Damage rows",
    tooltip="Mean damage and the peak end-of-read change rates, in percent; compare them with the library, not with a fixed cut-off.",
    short=("Very old DNA is chemically worn at the ends of fragments. The damage rows say how much of that wear this taxon's reads "
           "show. Judge them against the library's own damage level: there is no universal number that means ancient."),
    learn_more=(
        "## The rows",
        "- Mean damage (%): for each read, the average of its C to T rate over the first 5 aligned positions and its G to A rate over the "
        "last 5, averaged over the taxon's reads. It is a diluted figure (it also counts ordinary sequencing differences), so it is "
        "lower than the peak rates. It is not the same quantity as the {{@Damage|Damage spoke}}, which tests the end excess above the "
        "middle-of-read background.",
        "- Peak C to T 5' and Peak G to A 3' (%): the pooled change rate over the first or last 5 positions. Shown only when it is "
        "clearly above the middle-of-read background; otherwise n/a. The 95% LB value is a cautious lower bound.",
        "- Peak measured on: the taxon that gave the peak, when it came from a descendant.",
        "- For a merged selection of samples, the mean damage is pooled over all the samples' reads (blank controls left out), and each "
        "peak is the highest of the samples' own significant peaks.",
        "- Older files that kept no per-position counts cannot be tested end by end. The Damage spoke then judges from the stored pooled "
        "rate, marks its label with a ~ to say it is approximate, makes allowance for ordinary divergence, and needs the library's own "
        "reference taxa to look damaged too. If that is not met it says inconclusive; it never says damaged on this weaker basis.",
        "- Evidence tier: see {{#tier.evidence|Evidence tier}}.",
        "- Est. damage rate: a per-taxon damage estimate from the refinement step, present only when that option was on.",
        "See {{deamination|deamination}} and {{udg|UDG treatment}}: a fully UDG-treated library cannot show damage.",
    ),
    limits=("In one benchmark, bacteria in a damaged library sat near 5 to 9 percent mean damage while a divergent modern taxon in "
            "an undamaged library reached about 3 percent. So compare with the library tick on the Damage spoke, not with a fixed cut-off. "
            "The Min damage filter of the Display panel, and the Damaged only preset, use this mean damage score as a fraction (0.05 is 5 percent)."),
    related=("details.table", "damage.plot", "tier.evidence"),
    source=(f"{_MAIN}:837-857", f"{_MAIN}:1388-1398", f"{_TREE}:136-140", f"{_MAIN}:5318-5327"),
))

register(Explainer(
    id="details.support", area="details", level="medium",
    title="Abundance and support rows",
    tooltip="Reads per million, relative abundance, and whether regional, pollen or fossil records support the taxon.",
    short=("These rows put the taxon in context: how big it is relative to the sequencing depth, and whether outside records say "
           "it could be there."),
    learn_more=(
        "- {{rpm|RPM}}: clade hard reads divided by the number of reads that entered classification (after preprocessing; or the reads in the assignment table when no depth was recorded), times one million, so libraries of different depth can be compared.",
        "- Rel. abundance: this taxon's weighted reads as a share of all assigned weighted reads in the sample.",
        "- Eco support: the taxon, or an ancestor, is in your regional reference table: ecologically plausible for the place and period.",
        "- Pal support: pollen or spore identifications from the same core support the taxon.",
        "- Fos support: a fossil record fits the sample's age and place.",
        "- Bayes proportion: a modelled share with a 95% credible interval, from an experimental extension that is off by default.",
        "Support rows add reassurance and never remove a call. The same information appears on the tree as small badges: see "
        "{{#tree.badges|Node badges}}.",
    ),
    limits="Support depends on how complete your regional and fossil tables are; a missing record is not evidence against a taxon.",
    related=("details.table", "tree.badges", "plausibility.audit"),
    source=(f"{_MAIN}:862-893", f"{_MAIN}:1495-1506"),
))

register(Explainer(
    id="details.deconvolution", area="details", level="low",
    title="Deconvolution and child distribution rows",
    tooltip="Which species inside a genus or family the reads probably came from, and in what proportions.",
    short=("When reads could only be placed at a broad group, these rows suggest which members of the group the reads most likely "
           "came from. They are hints, not new calls."),
    learn_more=(
        "- Child distribution: the share of this taxon's clade reads that fall in each direct child group. It appears only when most reads "
        "were assigned to a higher rank because they matched several sub-groups equally. A large share for one child suggests that group "
        "is the source, but the classifier kept the broader call on purpose.",
        "- Deconvolution: a within-group mixture estimate, with a Bayes factor against an even split. A node that went through it shows "
        "a teal D on the tree.",
    ),
    limits="These estimates rest on few reads and on the database's coverage of close relatives; use them to plan follow-up, not to rename a taxon.",
    related=("details.table", "tree.badges"),
    source=(f"{_MAIN}:883-893", f"{_MAIN}:1560-1576", f"{_TREE}:1199-1213"),
))

# ── evidence tier ──────────────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="tier.evidence", area="tier", level="high",
    title="Evidence tier",
    tooltip="A yes/no tally of the evidence lines that can be checked for this taxon; tier 1 is strongest. Not a verdict.",
    short=("The tier counts how many of the evidence lines pass for a taxon. Tier 1 is the strongest evidence and tier 5 the weakest; "
           "tier 6 means the taxon is flagged as likely contamination. It is a tally, not an authenticity verdict, and it is "
           "separate from the C and A scores of the chart."),
    learn_more=(
        "## What it counts",
        _tier_how_text,
        _tier_gates_text,
        "## Reading a tier",
        "- A strong tier is one line of evidence that raises confidence, and a weak tier is one line that lowers it; neither settles the call. "
        "A tier 1 taxon can still be wrong, for example when reads come from "
        "a damaged relative that is missing from the database; check the {{@A|A score}} and the {{@C|C score}} too.",
        "- A taxon in a library without damage (modern or UDG-treated) cannot reach tier 1, by design, because its damage cannot be "
        "checked.",
        "- Files made with older versions keep their own scheme: earlier schemes count differently and call the flagged group tier 0.",
        "See the key and glyphs on the tree in {{#tier.legend|The tier legend}}.",
    ),
    limits=_tier_limits,
    related=("tier.legend", "toolbar.evidence_filter", "tree.color_by", "selection.presets"),
    glossary=("evidence_tier",),
    source=(f"{_ETIER}:316-361", f"{_ETIER}:80-99", f"{_ETIER}:299-313", f"{_ETIER}:174-183", f"{_ETIER}:186-200",
            f"{_SPOKES}:1804-1844"),
))

register(Explainer(
    id="tier.legend", area="tier", level="high",
    title="The tier legend and badges",
    tooltip="Each evidence tier has a badge shape and a colour; the same pair is used on tree nodes, the legend and the tooltips.",
    short=("Every tier has one badge and one colour. The badge sits on the upper right rim of a tree node, and in the "
           "evidence-tier colour mode the node fill uses the same colour. The same shapes and colours "
           "appear in the legend, the hover text and the Top Taxa T column."),
    learn_more=(
        _tier_short_rows,
        "The shapes follow the MetaMerge heatmap legend: tier 1 is a gold hexagon, tier 2 a pentagon, tier 3 a square, tier 4 a "
        "diamond, tier 5 a triangle and tier 6 (flagged) a red X; every filled shape has a black outline. The badge is drawn on "
        "every node that has a tier, whatever the colour mode, and the node itself is filled with the tier colour when the colour mode is "
        "Evidence tier (one colour code for one variable). Older files that use tier 0 for flagged show the same X.",
        "For what each tier requires, see {{#tier.evidence|Evidence tier}}. The Top Taxa table shows the same badge in its T column: "
        "see {{#toptaxa.table|Top Taxa}}.",
    ),
    limits="The tier is a tally of evidence lines, not a probability; see the limits on the Evidence tier page.",
    related=("tier.evidence", "tree.badges", "toptaxa.table"),
    source=(f"{_SPOKES}:1817-1830", f"{_TREE}:596-604", f"{_MAIN}:3152-3158", f"{_BADGES}:1-60"),
))

# ── toolbar ────────────────────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="toolbar.evidence_filter", area="toolbar", level="high",
    title="Evidence tier and read filter",
    tooltip="Hides taxa below a minimum evidence tier (T1 to T6) and/or minimum read count. Default: everything shown.",
    short=("The tier symbols in the toolbar set a minimum evidence tier: click T3 and taxa of tier 4, 5 and 6 are hidden. "
           "The Filter button opens a small window where you also set a minimum number of direct reads. By default nothing "
           "is hidden. It only changes what you see; nothing is reclassified."),
    learn_more=(
        "## The two settings",
        "- Minimum evidence tier: T1 is the strongest tier and T6 the weakest (flagged, Blank-associated). Choosing Tn shows T1 to Tn and "
        "hides the rest; choosing T6 (the default) shows every tier. Files made by older versions call the flagged group tier 0; it is "
        "treated as T6. A taxon with no tier is never hidden by this rule.",
        "- Minimum read count: taxa with fewer reads are hidden. The window lets you count DIRECT reads (reads assigned to the taxon "
        "itself, the default) or CUMULATIVE reads (the taxon plus everything below it). 0 means no limit.",
        "- A taxon must pass both settings to be shown.",
        "## What is hidden where",
        "- Tree: a hidden taxon that still has a shown descendant stays as a connecting ancestor so the tree is not broken; the root and the "
        "Unclassified branch are never hidden.",
        "- Table (list) view: each row passes or fails on its own numbers; there is no ancestor rule.",
        "- Other tabs (Top Taxa, Data, Analyze, Krona) list every taxon; they do not use this filter. While the filter is active, the Top Taxa, "
        "Data and Analyze views show a 'Filter active' note to say so.",
        "- The tier used is each taxon's effective tier: a taxon you marked T6 yourself counts as T6 (see {{#tier.user_t6|Mark as T6}}).",
        "## Quick settings",
        "The Filter window and the Presets menu share one list of tier presets, named with the tier symbols: T1 only; T1 to T2; T1 to T3; "
        "T1 to T3 with at least 10 reads; any tier with at least 10 reads; any tier with at least 100 reads. See {{#selection.presets|Presets and selection}}.",
        "## Saved between sessions",
        "The settings are remembered with your other display options. Use Show everything in the window to reset them.",
    ),
    limits=("The tier is a tally of evidence lines, not a probability (see {{#tier.evidence|Evidence tier}}). A real, rare taxon with few "
            "reads or in an undamaged library can sit in a weak tier; look at everything before concluding something is absent."),
    related=("tier.evidence", "tier.legend", "selection.presets", "toolbar.rank_clade", "tree.color_by"),
    source=(f"{_MAIN}:7289-7310", f"{_TREE}:382-400", "src/fillet/gui/evidence_filter.py:1-60"),
))

register(Explainer(
    id="toolbar.rank_clade", area="toolbar", level="low",
    title="Rank and Clade filters",
    tooltip="Rank collapses the tree below a taxonomic level; Clade focuses the view on one major group.",
    short=("Rank decides how deep the tree is drawn (for example, collapse below family). Clade shows only one major group "
           "such as animals or bacteria. Neither deletes anything: they only change the view."),
    learn_more=(
        "- Rank: shows nodes at the chosen rank and above; 'all' shows every node, 'family' collapses below family level.",
        "- Clade: focuses on a group (Bacteria, Archaea, Eukaryota, Animals, Plants, Fungi, Viruses). Nodes outside it are collapsed. "
        "It works together with Rank and with {{#toolbar.evidence_filter|Evidence filter}}.",
    ),
    related=("toolbar.evidence_filter",),
    source=(f"{_MAIN}:6840-6876",),
))

# ── tree view ──────────────────────────────────────────────────────────────────────────────────────────────────────

register(Explainer(
    id="tree.node", area="tree", level="high",
    title="Reading a tree node",
    tooltip="Size shows reads, colour shows the metric you chose, and small badges around the node rim show extra evidence.",
    short=("Each node is a taxon. Its size follows the number of reads, its colour shows one metric at a time, and small badges "
           "around its rim show extra evidence or your own marks."),
    learn_more=(
        "## Size and shape",
        "- Size follows the read count, using your choices of {{#display.count_norm|Count, Norm and Node scale}}.",
        "- Shape: Pie (each sample is a sector), Coxcomb (one bar per sample) or Spider web (a small copy of the seven-spoke chart, "
        "ringed by the C and A scores and coloured by evidence tier).",
        "## Colour",
        "Colour shows one metric at a time: see {{#tree.color_by|Colour by}}. Hover a node for its numbers; click it for the details panel.",
        "## Badges and collapse triangle",
        "Small badges around the node rim add extra evidence or your own marks: see {{#tree.badges|Node badges}}. A triangle with a number "
        "on a collapsed node shows how many descendants are hidden.",
        "## What the tree hides",
        "Some taxa may be hidden by {{#toolbar.evidence_filter|Evidence filter}} and the Rank and Clade filters.",
    ),
    related=("tree.badges", "tree.color_by", "display.count_norm", "toolbar.evidence_filter", "details.table"),
    source=(f"{_TREE}:1106-1239", f"{_MAIN}:5181-5191", f"{_TREE}:2203"),
))

register(Explainer(
    id="tree.badges", area="tree", level="high",
    title="Node badges",
    tooltip="Small icons around a tree node's rim: evidence tier, your review mark, ecological context and read caveats.",
    short=("Small icons sit around the rim of each node, in four families, clockwise from the upper right: the evidence tier "
           "(upper right), your own review mark (lower right), ecological context (lower left) and read caveats (upper left). "
           "Each keeps one fixed pixel size at any zoom or node size, never covers the node centre, and shows "
           "regardless of the colour mode. On tiny nodes the badges are pushed outward so they still touch the rim, and labels "
           "and the +N collapsed count step aside so they never sit under a badge."),
    learn_more=(
        "| Family (slot) | Icon | Meaning |",
        "| --- | --- | --- |",
        "| 1 Evidence tier (upper right) | hexagon, pentagon, square, diamond, triangle (each with a black outline) or a red X | the {{#tier.legend|evidence tier}} of the taxon; shown on every node with reads |",
        "| 2 Your review (lower right) | rounded tag: green check, grey question mark, red cross, or violet open C | your own review mark (reviewed, uncertain, rejected, contaminant); see {{#review.marks|Review marks}} |",
        "| 3 Ecological context (lower left) | teal disc with a circle and grid lines | the taxon is on the regional species list (GBIF or your regional table) |",
        "| 3 Ecological context (lower left) | teal disc with a bone | a fossil or palaeo record supports the taxon (also drawn when the taxon is on the regional list as well) |",
        "| 3 Ecological context (lower left) | hollow orange ring with an exclamation mark | a plausibility check doubted the taxon; see {{#plausibility.audit|Plausibility audit}} |",
        "| 4 Read caveats (upper left) | amber disc with a wave | at least half of its direct reads are {{#details.conflicted|conflicted}}: treat as tentative |",
        "| 4 Read caveats (upper left) | amber disc, left half filled | the node went through {{#details.deconvolution|deconvolution}} |",
        "| 4 Read caveats (upper left) | split disc with a wave | both of the above |",
        "The flagged ring points you to the Plausibility Audit tab; it is not a verdict by itself, and it is never shown together with the regional-list icon. "
        "Every icon is drawn from vector shapes (no emoji, no special font), so it looks the same on every computer.",
        "## Controlling the badges",
        "In the Display panel (Node badges): tick or untick each family, set the badge size (9 to 20 pixels, default 12), choose the "
        "detail level and the colour intensity. The detail levels are:",
        "- Auto (the default): only the tier symbol and warnings while the tree is zoomed out; every badge when you zoom in, hover a node or select it.",
        "- Always all: everything at every zoom.",
        "- Warnings only: the tier symbol plus rejected or contaminant marks, flagged context and read caveats.",
        "- Hidden: no badges at all (a clean figure export).",
        "## In the Legend",
        "The Legend dock paints the very same icons, grouped by family, with the number of nodes in the open file. By default it lists only what "
        "occurs in the file; tick Show all entries to see the rest. Every Legend row has a tool-tip, and each section heading has a ? help button. In the tier colour mode the node fill is the same colour as the tier icon.",
    ),
    related=("tree.node", "tier.legend", "review.marks", "plausibility.audit", "details.conflicted"),
    source=(f"{_BADGES}:1-60", f"{_BADGES}:130-215", f"{_TREE}:757-840"),
))

register(Explainer(
    id="tree.color_by", area="tree", level="high",
    title="Colour by",
    tooltip="Chooses the one metric that colours tree nodes; the legend shows exactly what each colour means.",
    short=("Colour shows one metric at a time. Evidence tier is the default. Switch the mode in the Display panel; "
           "the Legend dock always shows the key for the mode you are in, and its Colour tree by box switches the mode too."),
    learn_more=(
        "## The modes",
        "- Evidence tier: the tier colour of the taxon (see {{#tier.legend|the tier legend}}).",
        "- Support: by read count and flags. Green: 100 reads or more with no conflict flags; gold: 10 to 99 reads; orange: fewer than 10 "
        "reads, or conflicted reads present, or the taxon's family is absent from the sample's dominant groups (incongruent); red: a low-read-support flag. This is the colour mode named Support; it is different from the "
        "Evidence tier and read filter, which hides taxa (see {{#toolbar.evidence_filter|Evidence filter}}).",
        "- Damage: the node's {{@Damage|Damage spoke}} itself, with the same number, thresholds and colours as the spider chart. "
        "The spoke is the lower 95% bound of the terminal C to T and G to A rate, minus the interior background (the excess), mapped to 0 to 1. "
        "The node takes the spoke's five zone colours. For whole-read alignment: green at an excess of about 5% or more, yellow-green from 3.5%, "
        "yellow from 2%, orange from 1%, red below 1%. "
        "Grey means damage cannot be assessed (fewer than 20 terminal observations, or a UDG-treated library). Grey is never drawn as red 'no damage'. "
        "With local alignment the same zones sit at lower values (green from about 1.5%); the Legend quotes the cut-offs for the open file.",
        "- Blank frac: green with no blank reads; gold for any; orange at 0.1 or more; red at 0.3 or more.",
        "- Posterior: the node's {{@Posterior|Posterior spoke}} zones, written as raw mean posteriors: green above 0.96, yellow-green from 0.92, yellow above 0.88, orange above 0.84, red at 0.84 or below (the spoke rescales 0.80 to 0 and 1.00 to 1). These are the same colours as the spider chart's Posterior wedge and the Authentication tab's posterior plot.",
        "- Sample (dominant): the colour of the sample that contributes the most reads.",
        "- Simulation truth (pie per node) and Simulation truth (dominant outcome): only meaningful for a run scored against simulated reads. Green is correct, "
        "orange and red are false positives; the pie version splits a node into its mixed outcomes, the dominant-outcome version shows one flat colour per node. Without simulation data, nodes are grey. The Legend swatches for these modes are circles, like the tree nodes.",
        "Grey means no reads or no data for that mode.",
    ),
    limits=("These cut-offs are display choices for quick scanning, chosen by hand; the Damage mode uses the Damage spoke's own calibrated "
            "scale. They are not statistical tests."),
    related=("tree.node", "tier.legend", "toolbar.evidence_filter", "details.damage"),
    source=(f"{_TREE}:659-724", f"{_MAIN}:3179-3204", f"{_MAIN}:5193-5221", f"{_TREE}:607-617"),
))

# ── run dialog ─────────────────────────────────────────────────────────────────────────────────────────────────────

def _cfg(section: str, key: str, fallback):
    try:
        from .config import default_config
        v = (default_config().get(section) or {}).get(key)
        return fallback if v is None else v
    except Exception:  # pragma: no cover
        return fallback


def _relic_expansion() -> str:
    from .authenticity_spokes import RELIC_FULLNAME
    return ("RELIC stands for “" + RELIC_FULLNAME + "”. LCA stands for last (or lowest) common ancestor: when a read fits "
            "several species equally well, it is assigned to the smallest group that contains them all. See {{lca|LCA}}.")


def _run_settings_table() -> str:
    return "\n".join([
        "| Setting | Default | What it does | Raising it |",
        "| --- | --- | --- | --- |",
        f"| {{{{#run.min_bitscore|Min bitscore}}}} | {_g(_cfg('hit_filters', 'min_bitscore', 40.0))} | drops weak alignments as junk | fewer false positives, may lose short ancient reads |",
        f"| {{{{#run.top_bitscore_fraction|Top bitscore fraction}}}} | {_g(_cfg('hit_filters', 'top_bitscore_fraction', 0.8))} | keeps hits near the read's best | stricter about which relatives compete |",
        f"| {{{{#run.min_aln_len|Min alignment length}}}} | {_g(_cfg('hit_filters', 'min_aln_len', 24))} bp | drops very short alignments | fewer chance matches, loses the shortest fragments |",
        f"| {{{{#run.min_pident|Min % identity}}}} | {_g(_cfg('hit_filters', 'min_pident', 80.0))} | floor for junk hits | favours close matches, leaves diverged taxa unassigned |",
        "| {{#run.em_iterations|EM iterations}} | 1 | refinement passes that share reads between taxa | slower, rarely needed |",
        f"| {{{{#run.damage_mode|Damage mode}}}} | {_cfg('damage', 'damage_mode', 'auto')} | whether ancient-DNA damage is accounted for | n/a |",
        f"| {{{{#run.min_node_posterior|Min node posterior}}}} | {_g(_cfg('assignment', 'min_node_posterior', 0.65))} | how sure a read must be to stay at a taxon | fewer, broader calls |",
    ])


register(Explainer(
    id="run.relic_lca", area="run", level="high",
    title="Classification settings (RELIC-LCA)",
    tooltip="These settings decide how strictly reads are assigned to taxa; the defaults suit most ancient-DNA runs.",
    short=("RELIC-LCA is the method that assigns each read to a taxon. These seven settings change how strict it is. "
           "Stricter settings give fewer false positives but can miss real, rare or diverged taxa; looser settings do the opposite."),
    learn_more=(
        _relic_expansion,
        "## The settings and their shipped defaults",
        _run_settings_table,
        "Click a setting name for its own page. All defaults are read from the program's shipped configuration, so they are the same as "
        "on the command line.",
        "## Which way to turn them",
        "- Fewer false positives (Type 1 errors): raise Min bitscore, Min alignment length, Min % identity or Min node posterior.",
        "- Fewer missed taxa (Type 2 errors): lower them, and expect more noise.",
        "## Good practice",
        "Changing the defaults makes your run not directly comparable with other runs, so write the settings down. Re-running is "
        "needed to apply a change: the viewer does not re-classify.",
    ),
    limits=("The defaults were tuned on simulated libraries and test data, then locked. They are a sensible start, not a "
            "guarantee for every sample type; check your own blanks and known taxa."),
    related=("run.min_bitscore", "run.top_bitscore_fraction", "run.min_aln_len", "run.min_pident", "run.em_iterations",
             "run.damage_mode", "run.min_node_posterior", "run.aligner_screening"),
    source=(f"{_RUN}:371-462", f"{_CFG}:8-21", f"{_CFG}:165-181", f"{_CFG}:716", f"{_SPOKES}:328"),
))


def _run_setting(id_, title, tooltip, short, paragraphs, source, limits=""):
    return register(Explainer(
        id=f"run.{id_}", area="run", level="medium", title=title, tooltip=tooltip, short=short,
        learn_more=tuple(paragraphs) + ("Back to the overview: {{#run.relic_lca|Classification settings}}.",),
        limits=limits, related=("run.relic_lca",), source=tuple(source)))


_run_setting(
    "min_bitscore", "Min bitscore",
    "Alignments scoring below this bitscore are thrown away as junk before any taxon is considered.",
    "A bitscore says how good an alignment is. Anything below this value is dropped at the very start.",
    ("Raising it removes weak, short or distant hits, which gives fewer false positives, but short ancient reads may be lost. "
     "Lowering it keeps more. See {{bitscore|Bitscore}}.",
     lambda: f"Default: {_g(_cfg('hit_filters', 'min_bitscore', 40.0))}."),
    (f"{_RUN}:386-393", f"{_CFG}:8"))

_run_setting(
    "top_bitscore_fraction", "Top bitscore fraction",
    "Hits scoring below this fraction of a read's best bitscore are dropped; the rest compete as candidates.",
    "For each read, only hits close to its best one stay in the running.",
    (lambda: (f"The default ({_g(_cfg('hit_filters', 'top_bitscore_fraction', 0.8))}) keeps hits within "
              f"{round(float(_cfg('hit_filters', 'top_bitscore_fraction', 0.8)) * 100)} percent of the best, a wider candidate set than "
              "the 0.90 often used by other tools. The later scoring, not this cut, decides between close relatives. Raise it to be "
              "stricter about which relatives compete."),),
    (f"{_RUN}:395-405", f"{_CFG}:21"))

_run_setting(
    "min_aln_len", "Min alignment length",
    "Alignments shorter than this many bases are discarded; very short ones match unrelated organisms by chance.",
    "A very short alignment can match many organisms by chance, so alignments below this length are dropped.",
    ("Raising it cuts false positives but loses the shortest ancient fragments, which are common in old DNA.",
     lambda: f"Default: {_g(_cfg('hit_filters', 'min_aln_len', 24))} bases."),
    (f"{_RUN}:407-414", f"{_CFG}:10"))

_run_setting(
    "min_pident", "Min % identity",
    "Alignments below this percent identity are discarded; a floor for junk hits only.",
    "A floor on how closely a read must match a reference to be considered at all.",
    ("It only removes junk: damage-corrected identity is used later for scoring. Raising it favours close matches, so fewer reads are "
     "misassigned but more reads from diverged taxa stay unassigned. See {{identity|Identity}}.",
     lambda: f"Default: {_g(_cfg('hit_filters', 'min_pident', 80.0))} percent."),
    (f"{_RUN}:416-423", f"{_CFG}:11"))

_run_setting(
    "em_iterations", "EM iterations",
    "How many refinement passes share reads between taxa; 1 is the default, 0 turns it off.",
    "An {{em|EM}} pass shares reads between taxa by how common each taxon seems. One pass suits most runs.",
    ("0 disables the refinement; use it for very large files (over about 1 GB) to avoid memory problems. Damage-aware scoring is "
     "independent of this setting.",),
    (f"{_RUN}:425-434",))

_run_setting(
    "damage_mode", "Damage mode",
    "Whether scoring accounts for ancient-DNA damage: Auto detects it from the data, Ancient forces it, Modern turns it off.",
    "Decides whether the classifier corrects for the wear typical of ancient DNA.",
    ("- Auto (default): the first reads are probed and the correction is applied only if the sample looks damaged.",
     "- Ancient: always apply it.",
     "- Modern: never correct for deamination; use for modern DNA or UDG-treated libraries (see {{udg|UDG treatment}}).",
     lambda: (f"How Auto decides: the first 50,000 reads of each library are scored, and the library is treated as ancient if their mean "
              f"damage score is above {_g(_cfg('damage', 'ancient_damage_threshold', 0.05))} (a whole-library check can also flip it). "
              f"Each library is decided on its own."),
     "Where it is recorded: for every library the result (ancient or modern), how it was decided (the probe, or a setting you made) and the "
     "probe numbers are saved in the .fillet file and shown in the Parameters tab, and are also written to 00_RUN_INFO.json and 00_README.txt.",
     "Setting it per library: in a batch, the metadata column named Damage mode (Auto, Ancient or Modern; see the manual) overrides the "
     "run-wide setting for that library only, for example Modern for a blank or a modern control. Left blank, the run-wide setting applies.",),
    (f"{_RUN}:436-447", f"{_CFG}:716"),
    limits="Forcing Ancient on a modern sample can make real modern DNA look slightly more similar to references than it is.")

_run_setting(
    "min_node_posterior", "Min node posterior",
    "How sure a read must be to stay at a taxon instead of backing up to a broader ancestor.",
    "The base confidence a read's assignment needs before it is kept at a taxon rather than moved up to a broader group.",
    (lambda: (f"It applies to ranks without their own threshold. Species, genus and family use stricter values from the configuration "
              f"(species {_g(_cfg('assignment', 'min_posterior_species', 0.78))}, genus {_g(_cfg('assignment', 'min_posterior_genus', 0.72))}, "
              f"family {_g(_cfg('assignment', 'min_posterior_family', 0.66))}). Raising it gives fewer, broader calls: fewer false "
              f"positives, more missed species. Default: {_g(_cfg('assignment', 'min_node_posterior', 0.65))}. See {{{{posterior|Posterior}}}}."),),
    (f"{_RUN}:449-460", f"{_CFG}:165-181"))

register(Explainer(
    id="run.aligner_screening", area="run", level="medium",
    title="Aligner and screening settings",
    tooltip="Which databases the run uses, how many candidate hits are kept, and the optional KrakenUniq first pass.",
    short=("The run always aligns reads with LAST. These settings choose the reference database, how many hits to keep per read, and "
           "whether to run a fast KrakenUniq scan first to find which taxa are present."),
    learn_more=(
        "- Aligner: the pipeline always uses {{last_aligner|LAST}}. The choice only switches which database box is active (LAST database "
        "prefix, or BLAST database for legacy use); BLAST is not used for alignment here.",
        "- Max target seqs and E-value cutoff: how many candidate hits per read to keep and how strict the first significance filter is. "
        "More targets finds more relatives and costs time.",
        "- FASTA chunk size and Resume: reads are processed in chunks; Resume continues from the chunks already finished.",
        "- Include aligned sequences: needed for the damage plots and the alignment viewer; leave it on.",
        "- {{krakenuniq|KrakenUniq}} pre-screening: a fast first pass over all reads that finds which taxa are probably present "
        "(by default at least 5 reads and 50 unique k-mers). The alignment step then considers references for those taxa, which "
        "reduces the work. It chooses references; it does not drop individual reads, and the Read fate tab lists it as informational.",
        "A new reference database can take many hours to build (12 to 48 hours or more); use a terminal session that survives a "
        "disconnection rather than the GUI.",
    ),
    limits="A taxon missing from the screening step may never be aligned against, so a very rare taxon can be missed.",
    related=("run.relic_lca", "readfate.funnel"),
    source=(f"{_RUN}:248-306", f"{_RUN}:329-337", "src/fillet/metagenome.py:496-500", "src/fillet/metagenome.py:792", "src/fillet/read_fate.py:86"),
))
