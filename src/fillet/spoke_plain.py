"""Plain-language popup content for the spider chart (W13, 2026-11-25). Qt-free, DISPLAY ONLY.

Builds, for each spider element (7 spokes, C, A, eco, tier), the seven reader-friendly sections shown in the click
popup. Every number is taken from the same shared objects as the chart and the PDF (spoke_panel() values/labels/details,
_best()/ctx); nothing here changes a formula. The expert text (formulas, thresholds, weights) stays in the "Technical
details" sections that authenticity_spokes.spoke_popup_content() appends after these.
"""
from __future__ import annotations

from typing import Any, Dict, List, Mapping, Optional, Tuple

from . import authenticity_spokes as S
from .authenticity_spokes import (
    SPOKE_NAMES, SPOKE_IN_SHORT, SpokeContext, is_na, _best, _flag, _pc, _v2, _fmt_count, _band_index,
    robustness_terms, identity_penalty_factor, evidence_lines, TIER_WORDING, tier_wording,
)

T_SHORT = "In short"
T_WHAT = "What is this?"
T_HOW = "How is it measured here?"
T_LEVELS = "What does a high / medium / low value mean for you?"
T_LEVELS_ALT = "What does this mean for you?"
T_LOW = "Common reasons for a low score"
T_LOW_ALT = "Common reasons for a weak or missing result"
T_NA = "Why might this show N/A or ~ (approximate)?"
TECH_PREFIX = "Technical details: "


def plain_section_titles(key: str) -> List[str]:
    """The seven plain-language section titles for ``key`` in display order."""
    if key in ("eco", "tier"):
        return [T_SHORT, T_WHAT, T_HOW, T_LEVELS_ALT, T_LOW_ALT, T_NA]
    return [T_SHORT, T_WHAT, T_HOW, T_LEVELS, T_LOW, T_NA]


_ZONE_WORD = {0: "high", 1: "medium", 2: "low"}


# ── static, reader-friendly text per element ─────────────────────────────────────────────────────────────────────

WHAT: Dict[str, List[str]] = {
    "Damage": [
        "Very old DNA is chemically worn. Over thousands of years, a C (cytosine) near the end of a DNA fragment tends "
        "to be read as a T, and a G near the other end as an A. This wear is called damage or deamination. Fresh, modern "
        "DNA mostly lacks it. Think of an old book with yellowed page edges: yellow edges suggest the book is old, but "
        "a book can look old for other reasons too.",
        "The Damage spoke asks whether this taxon's own reads are more worn at their ends than in their middles. It is one "
        "of the two ingredients of A (authenticity), together with Blank ctrl.",
    ],
    "Coverage": [
        "Picture rain falling on a long pavement. Real DNA from an organism lands fairly evenly along its whole genome, "
        "so even a few reads touch many different places. A false hit built from one short stretch of DNA that many "
        "species share piles all its reads onto the same small spot, like a puddle in one corner while the rest of the "
        "pavement stays dry.",
        "Coverage compares where this taxon's reads actually land on its best-matching reference genome with where the "
        "same number of reads would land by chance, and also looks for the largest empty gap. It is one of the four "
        "ingredients of C (classification quality) and the most useful false-positive check.",
    ],
    "Posterior": [
        "Many reads fit more than one taxon, because related species share much of their DNA. Fillet's classifier "
        "therefore does not just pick the best match: it estimates, for every read, how likely it is that the read truly "
        "comes from this taxon rather than from the alternatives. That estimate is the read's posterior probability. "
        "It is like asking several witnesses and then judging how sure you can be of one suspect given all the "
        "testimony.",
        "The Posterior spoke is the average of that estimate over this taxon's reads, stretched onto a 0 to 1 scale. It "
        "feeds C (with a weight of one half).",
    ],
    "Reads": [
        "A read is one piece of sequenced DNA. The more reads support a taxon, the more reliable every other number "
        "about it becomes: damage, coverage and blank-control comparisons are all shaky when based on a handful of reads. "
        "Think of a poll: ten people give a rough picture, a thousand give a firm one.",
        "The Reads spoke counts the reads assigned to this taxon and everything below it in the tree, on a logarithmic "
        "scale (each tenfold increase adds the same amount, so going from 10 to 100 reads matters as much as going from "
        "100 to 1,000). It is one of the four ingredients of C.",
    ],
    "Blank ctrl": [
        "A blank (negative control) is a sample prepared like the real ones but with no sample material. Whatever DNA it "
        "contains came from reagents, the laboratory or cross-contamination. If a taxon is found just as often in the "
        "blank as in your sample, it is probably a contaminant rather than something from your sample. Think of a smoke "
        "alarm test: if the alarm also rings in the empty room, the smoke is not coming from the thing you are testing.",
        "The Blank ctrl spoke compares how common the taxon is per read in the blank versus in your sample. High means "
        "'much rarer in the blank'. It is one of the two ingredients of A (together with Damage).",
    ],
    "Robustness": [
        "Some reads point clearly at one taxon; others fit many taxa about equally (high ambiguity), often because they come "
        "from DNA that many species share (conserved regions). Robustness asks how clear-cut this taxon's reads are.",
        "It is the average of two parts: one reflects low read-level ambiguity (entropy, a measure of how spread out a "
        "read's evidence is across taxa) and one reflects how unique the matched stretches of DNA are (UniqWeight). It "
        "feeds C with a weight of one half, and it is a weak discriminator on the benchmark.",
    ],
    "Identity": [
        "Identity is the percentage of letters that match between a read and the reference sequence it aligned to. A very "
        "high identity means the database holds this species or a very close relative. A noticeably lower identity "
        "suggests the true organism is missing from the database and the reads are matching a more distant relative, in "
        "which case the call may be right only at a higher rank (genus or family).",
        "Because ancient damage creates apparent mismatches at read ends, Fillet first discounts those mismatches "
        "(damage-corrected identity). Identity only ever lowers C, and only at species rank or below: it never raises it.",
    ],
    "C": [
        "C answers one question: how well does the evidence support this identification at this rank? It combines "
        "Coverage, Reads, Posterior and Robustness (and a small penalty from a low Identity at species rank). It is "
        "evidence strength, not a probability of being right.",
        "C uses a weighted geometric mean, a kind of average that multiplies the scores, so one weak spoke visibly drags "
        "C down. Think of a chain: its strength is mostly set by its weakest link.",
    ],
    "A": [
        "A answers a different question: does this taxon look ancient and endogenous (really from the sample) rather than "
        "like a modern contaminant? It combines Damage (is the DNA worn like ancient DNA?) and Blank ctrl (is the taxon "
        "rare in the blank?). A also uses a weighted geometric mean, so one weak ingredient lowers it.",
        "A cannot tell whether the identification is correct: reads from a damaged, genuinely ancient relative mis-assigned "
        "to this taxon are also damaged and also absent from the blank. That is what C is for.",
    ],
    "eco": [
        "The ecological badge shows whether the regional plausibility table supports this taxon being in the sampled place "
        "(and period). It draws on public occurrence records (GBIF, for living species) and fossil or palaeo records. It "
        "is context to help you judge a result: a polar bear in a tropical lake sample deserves a second look.",
        "The badge is neutral by design: it never changes C or A. Plausibility has already been used by the classifier as a "
        "regional prior, so it is not independent evidence.",
    ],
    "tier": [
        "The evidence tier is a simple yes/no tally, separate from C and A. Fillet checks one evidence line per chart spoke "
        "(damage, Coverage with its stacking check, posterior, reads, blank control, Robustness and, at species rank, "
        "Identity) plus ecological plausibility, counts how many are met out of those that can be assessed for this taxon, and "
        "turns the result into a tier: 1 means every assessable line is met (at least five were assessed), 5 means none is, and "
        "6 means the taxon was flagged. (Files made with the older c5 scheme use 0 for flagged and fewer lines.)",
        "It is shown as a small T-number with 'n/N' (lines met out of lines assessed) in the upper right corner of the chart. It is NOT an "
        "authenticity verdict and it is not the same as C or A. The default scheme (c6) is provisional until it is validated "
        "on real data; files made with the older seven-line scheme show 'n/7'.",
    ],
}

# (high, medium, low) advice: what it means, what to check next, what NOT to conclude.
LEVELS: Dict[str, Tuple[str, str, str]] = {
    "Damage": (
        "Clear end-of-read wear, as expected for ancient DNA. A good sign for A. Check next: Coverage and Posterior, which "
        "say whether the identification is right. Do not conclude that the species call is correct: reads from a damaged "
        "relative that were assigned here look just as worn.",
        "Weak or borderline wear, or too few observations to be sure. Read it as inconclusive, not as negative. Check next: "
        "how many reads there are (Reads) and whether the library as a whole is damaged (the small tick on the Damage wedge).",
        "No detectable wear. This is normal for modern DNA, for UDG-treated libraries and for unusually well-preserved "
        "material, so on its own it is not a reason to reject the taxon. It counts against A only when the library as a whole "
        "is clearly damaged and this taxon is confidently well below it ('below library damage'): then a modern component "
        "is possible. Check next: the A damage state in the popup.",
    ),
    "Coverage": (
        "The reads are spread about as widely as chance predicts, with no big unexplained gap: what real genome-wide "
        "DNA looks like. Even shallow coverage can score high if it is even. Check next: Posterior and the coverage plot "
        "in the Coverage panel. Do not conclude that it is authentic: a true relative's reads can also spread evenly.",
        "Patchy spread or a sizeable gap. This could be a real taxon with few reads, or partial stacking. Check next: the "
        "coverage plot and the read count.",
        "Reads pile up in a few places or leave most of the reference empty. This is the typical look of a false positive "
        "built from a conserved gene. Treat the species call as doubtful and consider trusting only the genus or family.",
    ),
    "Posterior": (
        "Reads are confidently assigned to this taxon rather than to relatives. Good, but weak evidence on its own: "
        "a high Posterior with a low Coverage is the classic single-locus stacking signature. Check next: Coverage.",
        "Support is shared with other, similar taxa. Check next: Robustness and the sibling taxa in the tree; the true "
        "taxon may be a relative or only identifiable at a higher rank.",
        "The reads fit other taxa nearly as well as this one. Do not rely on the species-level call; look at the genus or "
        "family level, and at which relatives share these reads.",
    ),
    "Reads": (
        "Enough reads (about 200 or more) for the other numbers to be informative. This says nothing about whether the "
        "reads are correctly assigned: a contaminant can have thousands of reads. Check next: Coverage and Blank ctrl.",
        "A thin set of reads (roughly 10 to 200). Damage, coverage and blank estimates are noisy: be cautious about "
        "judging them. Check next: whether the taxon appears consistently across samples or related taxa.",
        "Very few reads (fewer than about 10). Other spokes are unreliable here. A real but rare taxon looks like this, "
        "and so does a stray read from index hopping or contamination. Treat as tentative.",
    ),
    "Blank ctrl": (
        "The taxon is far rarer per read in the blank than in your sample: no sign of contamination. Do not conclude that it "
        "is therefore ancient: Blank ctrl does not look at age (see Damage).",
        "The taxon is notably present in the blank. It may be a contaminant, or a real taxon that also leaked a little into "
        "the blank. Check next: the number of blank reads and the lower-bound ratio in the technical details.",
        "The taxon is about as common per read in the blank as in your sample: a likely contaminant. With a clearly enriched "
        "ratio and 20 or more blank reads, A is capped at red. Be especially cautious about interpreting it as authentic.",
    ),
    "Robustness": (
        "The reads mostly point to this clade and to unique stretches of DNA. Good, but this is a weak discriminator on the "
        "benchmark, so do not over-read it. Check next: Coverage.",
        "Moderate ambiguity, or partly conserved regions. Higher ranks (genus, family) naturally carry more entropy, so "
        "this is common above species.",
        "Highly ambiguous reads or conserved loci: many taxa fit these reads. Consider the identification at a higher rank. "
        "Do not over-read it: it is a weak discriminator.",
    ),
    "Identity": (
        "The database holds this taxon or a close relative (damage-corrected identity about 97.7% or more); C is not "
        "penalised. This cannot expose a false positive made from a true relative's reads, which align at about 100%.",
        "Identity roughly 95.9% to 97.7%: only a more distant relative may be in the database. At species rank this lowers "
        "C. Check next: whether a genus-level call is more appropriate.",
        "Identity below about 95.9%: the species may be missing from the database, so the call may be right only at a "
        "higher rank. Look at the genus or family.",
    ),
    "C": (
        "Strong, balanced evidence that this is the right organism at this rank. A green C is one line of evidence, not the "
        "whole story: a false positive built from a true relative's reads can still score green or yellow-green. The "
        "strongest case comes from C, A, plausibility and the blanks agreeing. Check next: A, the eco badge, Posterior, "
        "Coverage and the tree context.",
        "At least one spoke is weak (see the weakest one in the details). Treat the call as tentative, and read Coverage "
        "and Posterior first.",
        "Weak evidence for the call at this rank. Possible causes: stacking, ambiguity, very few reads or a relative that "
        "is missing from the database. Prefer a higher rank, or do not report the taxon.",
    ),
    "A": (
        "The taxon looks ancient/endogenous and not blank-enriched. This does NOT show that the identification is right "
        "(read C).",
        "Partial or ambiguous authenticity evidence: modest damage, a few blank reads, or damage that is hard to compare "
        "with the library. Check next: the A damage state and the blank read count in the popup.",
        "No support for authenticity, damage below the library reference, or blank-enriched. In a modern or UDG-treated "
        "library damage cannot appear, so check the A damage state before reading a low A as 'contaminant'.",
    ),
}

LOW_REASONS: Dict[str, List[str]] = {
    "Damage": [
        "The sample or library really is modern or only lightly damaged.",
        "The library was treated with UDG, which removes most damage.",
        "Very few reads end in a position that can show the change (few terminal observations), so the cautious lower bound stays near zero.",
        "Reads from a modern source (for example contamination) are mixed into this taxon.",
        "Local alignment clips read ends and hides damage (Fillet uses lower thresholds for it, but weak signals are still harder to see).",
    ],
    "Coverage": [
        "All reads come from one short, conserved stretch (for example a ribosomal or mitochondrial gene) shared by many species.",
        "Very few reads, so most of the genome is empty by chance alone (the score is compared with the random expectation to limit this).",
        "A few unusually deep spots (stacking) outweigh otherwise thin coverage.",
        "The reads actually come from a related organism that matches only in a few shared stretches.",
    ],
    "Posterior": [
        "Close relatives or sister species in the database that fit the reads nearly as well.",
        "Reads from conserved regions that match several taxa.",
        "A missing reference: the true species is not in the database, so related taxa share the reads.",
    ],
    "Reads": [
        "A rare taxon that simply has little DNA in the sample.",
        "A stray taxon from index hopping or low-level contamination.",
        "Reads that fit several close relatives are shared between them (the count is weighted), so each relative ends up with fewer.",
    ],
    "Blank ctrl": [
        "A common laboratory or reagent contaminant.",
        "Cross-contamination between samples processed together.",
        "A real taxon that is very abundant in the samples and leaked slightly into the blank.",
        "Only a few blank reads: the value is shrunk toward a neutral ratio of 0.1 rather than dropping to zero, so a handful of blank reads lowers it mildly.",
    ],
    "Robustness": [
        "Reads from conserved DNA that many species share.",
        "A rank above species: higher ranks naturally carry more entropy.",
        "Close relatives in the database that all match the reads about equally well.",
    ],
    "Identity": [
        "The species is missing from the database and a more distant relative was used.",
        "Short or partial alignments (a low query coverage discount lowers the value).",
        "Read errors beyond ordinary ancient-DNA damage.",
    ],
    "C": [
        "Stacking: reads piled onto one spot (low Coverage).",
        "Reads shared with many relatives (low Posterior or Robustness).",
        "Very few reads (low Reads).",
        "At species rank, a relative missing from the database (low Identity penalty).",
    ],
    "A": [
        "A library with no damage (modern, UDG-treated, or exceptionally preserved): Damage is then 'not judged' and A rests on the blank only, or shows a dash.",
        "The taxon is below the library's damage level (possible modern component).",
        "The taxon is common in the blank control (contaminant), possibly capping A at red.",
    ],
    "eco": [
        "'implausible': the taxon is far outside its known range, or known only from a distant fossil range.",
        "'no record': the plausibility step did run but the regional table had no deciding record.",
        "'neutral': for example a domesticated species, a taxon with few records, or one known only from pollen.",
    ],
    "tier": [
        "No blank control in the run: the blank line cannot be assessed, so it is left out (it is never held against the taxon).",
        "No regional, pollen or fossil table was provided (or the plausibility step has no result for the taxon): the ecological plausibility line is simply not assessed.",
        "Identity is only judged at species rank (or below), so for genus, family and higher nodes that line is left out; a taxon needs at least five assessable lines to reach tier 1.",
        "Damage was inconclusive, or the library has no damage (or is UDG-treated): damage cannot be judged, and the tier is capped (it can only be lowered, never raised, by this gate).",
    ],
}

NA_TEXT: Dict[str, List[str]] = {
    "Damage": [
        "N/A (dashed ghost wedge): fewer than 20 terminal observations (too little data), a fully UDG-treated library, or no alignment strings in the file.",
        "'Not judged' (grey, hatched wedge): measured but not counted in A, because the library shows no damage to compare with, too few observations to tell the taxon from the library, merged libraries disagree, or the library is half-UDG-treated.",
        "~ approximate: the file is from an older version without stored terminal counts, so the number of observations is estimated from the read count and a default background is used. Re-run the classifier for exact values.",
    ],
    "Coverage": [
        "N/A: none of the reads stored alignment coordinates, so spread cannot be measured. Coverage is then left out of C and C is drawn dashed ('partial'), because Coverage is the main false-positive check.",
        "If the file lacks the coarse (200-part) coverage terms, the finer 50-letter window version is used instead; the value is still real.",
    ],
    "Posterior": [
        "Posterior is normally always drawn. A file that did not store posteriors would show a very low value rather than N/A, so a surprising 0.00 is worth checking against the classifier version.",
    ],
    "Reads": [
        "N/A: no reads are assigned to this taxon. It is left out of C.",
    ],
    "Blank ctrl": [
        "N/A: the run has no blank (negative control) recorded. A missing blank is NOT evidence of contamination, and it is not evidence that the taxon is clean either. A then rests on Damage alone ('damage only').",
        "~ approximate: an older file without the blank read count; the value is derived from the count-based blank fraction.",
    ],
    "Robustness": [
        "Robustness is normally always drawn. If mean hit uniqueness is exactly 1.0, UniqWeight may not have run (1.0 is the default), so half of this spoke may not be informative.",
    ],
    "Identity": [
        "N/A: no percent identity was recorded for this taxon. Identity is then not shown and applies no penalty to C.",
        "~ approximate: an older file without stored terminal counts; the damage correction uses a rough estimate.",
    ],
    "C": [
        "N/A: both Coverage and Reads are unmeasurable, so C cannot be computed.",
        "Dashed C ('partial'): Coverage is N/A, so C rests on Reads, Posterior and Robustness only. Never read it as a confident green.",
        "~ approximate: some inputs come from an older file with rough estimates.",
    ],
    "A": [
        "A dash: no damage evidence was judged and there is no blank control, so there is no evidence either way. A dash is never a perfect score.",
        "'damage only' or 'blank only' tells you which ingredient A rests on.",
        "~ approximate: damage or blank inputs come from an older file with rough estimates.",
    ],
    "eco": [
        "'eco: not checked': the plausibility step does not look at this taxon (bacteria, archaea, fungi and ranks above genus are outside its scope), or the file does not record it. This is NOT evidence against the taxon.",
        "'eco: no record': plausibility was run for this taxon and the regional table had no deciding record.",
        "'eco: not provided': the run had no regional table at all.",
    ],
    "tier": [
        "'no tier': the file did not record an evidence tier for this node.",
        "A merged node shows the worst tier among its samples, and its n/N comes from that same sample.",
        "Files made before the tier settings were recorded show the legacy seven-line count (n/7), recomputed from this node's numbers with the shipped default thresholds.",
    ],
}


# ── dynamic "how is it measured here" (with this taxon's numbers) ─────────────────────────────────────────────────

def _na_this(panel, key: str, reason: str) -> List[str]:
    return [f"Applies to this taxon: {key} is N/A here ({reason})."]


def _how_damage(panel, m, ctx: SpokeContext) -> List[str]:
    di = panel.details["Damage"]
    v = panel.values[0]
    if is_na(v):
        return ["Step 1. Fillet looks at the first and last positions of each read, where ancient damage concentrates.",
                f"This taxon: it could not be measured ({panel.na_reasons.get('Damage', 'not measurable')}; observations "
                f"{_fmt_count(di.get('n_obs', 0))}, at least {S.DMG_MIN_OBS} are needed), so Damage is left out of A."]
    ct, ga = _best(m, "terminus_ct_5p"), _best(m, "terminus_ga_3p")
    n_ct, n_ga = _best(m, "terminus_ct_n"), _best(m, "terminus_ga_n")
    knots = S.DMG_KNOTS[ctx.mode]
    out = []
    if n_ct + n_ga > 0:
        out.append(f"Step 1. Look at the ends of your reads. At the start (5' end), {_pc(ct)} of the positions where the "
                   f"reference has a C show a T instead ({_fmt_count(n_ct)} positions checked). At the end (3' end), {_pc(ga)} "
                   f"of the positions where the reference has a G show an A ({_fmt_count(n_ga)} checked).")
    else:
        out.append(f"Step 1. Look at the ends of your reads: C to T at the 5' end is {_pc(ct)} and G to A at the 3' end is "
                   f"{_pc(ga)}. (This older file did not store how many positions were checked, so that number is estimated.)")
    out.append(f"Step 2. Compare with the middle of the reads, where damage is rare. The same changes happen there at "
               f"{_pc(di['bg'])} (the background).")
    out.append(f"Step 3. Be cautious with small numbers. The average end rate is {_pc(di['rate'])}, but with "
               f"{_fmt_count(di['n_obs'])} observations we use a 95% lower bound of {_pc(di['lb'])} and subtract the "
               f"background. The remaining excess is {_pc(di['excess'])}.")
    out.append("Step 4. Turn the excess into a 0 to 1 score: " + ", ".join(
        f"{x * 100:g}% gives {y:g}" for x, y in knots) + f" ({ctx.mode.replace('_', '-')} alignment). "
               f"Your excess gives {v:.2f}.")
    e_ref = di.get("e_ref")
    if e_ref is None:
        e_ref = ctx.library_reference_excess
    if e_ref is not None:
        out.append(f"Step 5. Compare with the whole library. The library's damage reference is {_pc(e_ref)} excess, so the "
                   f"library counts as {'damaged' if e_ref >= S.LIB_DAMAGED_EXCESS[ctx.mode] else 'NOT damaged'}.")
    else:
        out.append("Step 5. The library-wide damage reference is not available for this file.")
    stt, stxt, _why = S._damage_state_short(panel)
    out.append(f"Result for this taxon: {stxt}.")
    return out


def _how_coverage(panel, m, ctx) -> List[str]:
    v = panel.values[1]
    reads = _best(m, "evidence_reads")
    if is_na(v):
        return ["Step 1. Fillet takes the reads that matched this taxon and notes where each one lands on the best-matching reference genome.",
                f"This taxon: only {reads:.0f} reads have alignment coordinates, so the spread cannot be measured (N/A)."]
    out = ["Step 1. Fillet takes this taxon's reads and notes where each lands on the best-matching reference genome."]
    cexp, cobs, cgap = _best(m, "coarse_expected_200"), _best(m, "coarse_breadth_200"), _best(m, "coarse_max_gap_200")
    if S._flag(m, "coarse_terms_available") and cexp > 0:
        out.append(f"Step 2. Cut the reference into 200 equal parts. Your reads touch {cobs * 200:.0f} of them ({_pc(cobs, 0)}). "
                   f"Randomly placed reads in this number would be expected to touch about {cexp * 200:.0f} ({_pc(cexp, 0)}).")
        out.append(f"Step 3. Look for the largest empty stretch: {cgap * 200:.0f} parts ({_pc(cgap, 0)} of the reference).")
    else:
        out.append("Step 2. (Coarse 200-part coverage is not stored in this file, so the finer 50-letter windows are used.)")
    br = _best(m, "best_reference_breadth")
    out.append(f"Step 4. Also check the fine detail: {_pc(br)} of the best reference has at least one read (breadth); "
               f"the reads sit on {_best(m, 'mean_windows_per_ref'):.1f} distinct 50-letter windows on average; "
               f"the share of reads on the single deepest spot is {_best(m, 'stack_concentration'):.2f}; "
               f"the evenness (Gini) is {_best(m, 'coverage_gini'):.2f} (0 = perfectly even).")
    span, efl, alen = _best(m, "best_reference_span"), _best(m, "effective_ref_length"), _best(m, "mean_aligned_len")
    if span:
        out.append(f"For orientation: the reads span {_fmt_count(span)} letters of the most-covered reference"
                   + (f"; the approximate mean depth is {reads * alen / efl:.3g}x." if efl and alen and reads else "."))
    out.append(f"Step 5. Combine these into one number, reduced when reads stack on one spot. Result: {v:.2f}.")
    return out


def _how_posterior(panel, m, ctx) -> List[str]:
    mp, v = _best(m, "mean_posterior"), panel.values[2]
    return ["Step 1. Every read that matched this taxon is also checked against the other taxa it could belong to. "
            "The classifier shares the read among them according to how well each is supported by all the reads together "
            "(an EM procedure).",
            f"Step 2. The share that goes to this taxon is the read's posterior. Averaged over your reads it is {mp:.3f} "
            "(1.000 would mean complete certainty for every read).",
            f"Step 3. Rescale so that {S.POST_FLOOR:g} counts as 0 and 1.00 counts as 1. Your {mp:.3f} becomes {v:.2f}.",
            f"For information: {_best(m, 'conflicted_reads'):.0f} reads were 'conflicted' (their candidates lie in different, "
            "unrelated branches of the tree)."]


def _how_reads(panel, m, ctx) -> List[str]:
    ri = panel.details["Reads"]
    v = panel.values[3]
    if is_na(v):
        return ["Step 1. Fillet counts the reads assigned to this taxon and everything below it.", "This taxon: no reads are assigned (N/A)."]
    out = [f"Step 1. Count the reads assigned to this taxon and all taxa below it: {ri['n']:.0f} "
           f"({_fmt_count(ri['n'])})" + (f"; {_fmt_count(ri['direct'])} of them are assigned directly here" if ri.get('direct') else "") + ".",
           f"Step 2. Place the count on a logarithmic scale: {S.READS_HALF:g} reads would be 0 and {S.READS_FULL:g} reads would be 1 "
           f"(each tenfold increase adds the same amount). Landmarks: 10 reads about 0.2, 200 about 0.6, 1,050 about 0.8, 5,000 or more 1. "
           f"Your count gives {v:.2f}."]
    if ri.get("rpm"):
        out.append(f"For information: {float(ri['rpm']):.1f} reads per million sequenced reads.")
    return out


def _how_blank(panel, m, ctx) -> List[str]:
    v = panel.values[4]
    bi = panel.details["Blank ctrl"]
    if is_na(v):
        return ["Step 1. Fillet compares how common this taxon is, per read, in the blank control and in your sample.",
                f"This taxon: {panel.na_reasons.get('Blank ctrl', 'no blank in the run')}, so there is nothing to compare against (N/A)."]
    b, ratio = bi.get("neg_reads", 0.0), bi.get("ratio", 0.0)
    out = [f"Step 1. Count this taxon's reads in the blank ({b:.1f}) and in your sample"
           + (f" ({_fmt_count(bi.get('s', 0))})" if bi.get("s") else "")
           + f". The per-read rate in the blank divided by the rate in the sample is {ratio:.3g}. 1 means equally common; "
           "0.01 means a hundred times rarer in the blank."]
    if bi.get("b") is not None:
        e = bi["evidence"]
        out.append(f"Step 2. Be cautious: with only {b:.0f} blank reads the ratio is uncertain, so we use a lower estimate ({bi['r_lo']:.3g}) "
                   f"and, when blank reads are few, lean toward a neutral ratio of 0.1 (evidence weight {e:.2f}; 1 means the "
                   "blank reads are numerous enough to trust fully).")
    else:
        out.append("Step 2. (This older file does not record the blank read count, so only the ratio is used.)")
    out.append(f"Step 3. Convert to 0 to 1: ratio 0.01 or lower gives 1, 0.1 gives 0.5, 1 or more gives 0. Your value is {v:.2f}.")
    if panel.ca.capped:
        cap = S.blank_veto_cap(bi, v)
        out.append(f"Because the taxon is at least as common per read in the blank and the blank read count is high, A is capped at {cap:.2f} (red).")
    return out


def _how_robust(panel, m, ctx) -> List[str]:
    t = robustness_terms(m)
    return ["Robustness is the average of two parts.",
            f"Part 1, ambiguity: the reads' mean entropy is {t['entropy']:.2f} bits (0 means each read points to one taxon). "
            f"At this rank the ceiling is {t['ceiling']:.2f}, so the part scores {t['v_entropy']:.2f} (1 minus entropy divided by ceiling).",
            f"Part 2, uniqueness: the mean hit uniqueness (UniqWeight) is {t['uniqueness']:.2f}, so the part scores {t['v_uniq']:.2f}.",
            f"Result: the average of the two parts, {t['value']:.2f}."]


def _how_identity(panel, m, ctx) -> List[str]:
    ii = panel.details["Identity"]
    v = panel.values[6]
    if is_na(v):
        return ["Step 1. Fillet takes the average percent identity of the reads against their best references.",
                "This taxon: no identity was recorded (N/A); no penalty is applied to C."]
    out = [f"Step 1. The reads match their references on average at {ii['pident']:.2f}% of letters.",
           f"Step 2. Remove the mismatches that ancient damage would explain: the damage-corrected identity is {ii['corrected']:.2f}%.",
           f"Step 3. Put it on a scale: {S.IDN_FLOOR_PCT:g}% gives 0 and {S.IDN_FLOOR_PCT + S.IDN_SPAN_PCT:g}% gives 1"
           + (f", reduced by a factor {ii['qf']:.2f} because the aligned part of the reads is short (query coverage {ii['qcov']:.2f})" if ii['qf'] < 1 else "")
           + f". Your value is {v:.2f}."]
    f = identity_penalty_factor(panel.values, m)
    rank = str(m.get("unranked_effective_rank") or m.get("rank") or "").strip().lower() or "unknown"
    if f is None:
        out.append(f"Step 4. This taxon's rank is {rank}, above species, so Identity is shown but does NOT change C.")
    elif f < 0.999:
        out.append(f"Step 4. At species rank or below ({rank}), an Identity below 0.6 (about 97.7%) lowers C. Here C is multiplied by {f:.3f}.")
    else:
        out.append(f"Step 4. At species rank or below ({rank}) a low Identity would lower C, but yours is high enough: C is not changed (factor {f:.3f}).")
    return out


def _how_c(panel, m, ctx) -> List[str]:
    d = dict(zip(SPOKE_NAMES, panel.values))
    tot = sum(S.C_WEIGHTS[k] for k in S.C_WEIGHTS if not is_na(d[k]))
    out = ["Step 1. Take the four spokes that describe the identification and give each a weight: Coverage and Reads count fully, Posterior and Robustness count half."]
    for k in ("Coverage", "Reads", "Posterior", "Robustness"):
        out.append(f"   {k}: " + ("N/A (left out)" if is_na(d[k]) else f"{d[k]:.2f} (weight {S.C_WEIGHTS[k]:g} of {tot:g})"))
    out.append("Step 2. Combine them with a weighted geometric mean (multiply, so one weak value pulls the result down).")
    f = identity_penalty_factor(panel.values, m)
    if is_na(d["Identity"]):
        out.append("Step 3. Identity is N/A, so no penalty.")
    elif f is None:
        out.append(f"Step 3. Identity ({d['Identity']:.2f}) is shown but this rank is above species, so there is no penalty.")
    else:
        out.append(f"Step 3. At species rank or below, apply the Identity penalty: factor {f:.3f} (1.000 means none).")
    out.append("Result for this taxon: C = " + _v2(panel.ca.C) + (" (partial: Coverage is N/A)" if panel.ca.c_partial else "") + ".")
    return out


def _how_a(panel, m, ctx) -> List[str]:
    ca = panel.ca
    stt, stxt, swhy = S._damage_state_short(panel)
    out = ["Step 1. Take the two authenticity ingredients: Damage (is the DNA worn like ancient DNA?) and Blank ctrl (is the taxon rare in the blank?), each with weight 1.",
           f"   Damage component: {_v2(ca.a_dmg)} ({stxt}). "
           + ("It counts in A." if not is_na(ca.a_dmg) else "It is left out of A."),
           f"   Blank component: {_v2(panel.values[4])}" + ("" if not is_na(panel.values[4]) else " (N/A: no blank in the run; left out)") + ".",
           "Step 2. Combine whichever ingredients can be judged with a geometric mean (one weak ingredient pulls A down)."]
    if ca.capped:
        cap = S.blank_veto_cap(panel.details["Blank ctrl"], panel.values[4])
        out.append(f"Step 3. Blank cap: the taxon is as common per read in the blank as in your sample, with many blank reads, so A is capped at {cap:.2f} (red).")
    out.append("Result for this taxon: A = " + (_v2(ca.A) if not is_na(ca.A) else "a dash (nothing could be judged)")
               + f" (rests on: {ca.basis}).")
    return out


def _how_eco(panel, m, ctx) -> List[str]:
    cat = m.get("plausibility_category") or "none"
    return ["Step 1. Fillet looks the taxon up in the regional plausibility table provided for this run (occurrence records for living "
            "species, fossil and palaeo records).",
            f"Step 2. This taxon's badge is '{panel.eco_text or 'n/a'}'. Plausibility category: {cat}; "
            f"regional support: {'yes' if _flag(m, 'eco_support') else 'no'}; fossil table support: {'yes' if _flag(m, 'fos_support') else 'no'}.",
            "Step 3. The badge is shown beside the chart as context. It is not added to C or A."]


def _how_tier(panel, m, ctx) -> List[str]:
    scheme = S.node_tier_scheme(m, ctx)
    lines = S.tier_lines(m, ctx)
    nmet, ntot = S.tier_counts(m, ctx)
    if scheme in S.ASSESSABLE_SCHEMES:
        out = [f"Step 1. Fillet checks the evidence lines that can be assessed for this taxon"
               + (" (one per RELIC spoke, plus ecological plausibility)" if scheme == "c6" else "")
               + f". For this taxon {nmet} of {ntot} are met:"]
    else:
        out = [f"Step 1. Fillet checks seven yes/no evidence lines (legacy scheme). For this taxon {nmet} of 7 are met:"]
    for lab, met, det in lines:
        out.append(("   [x] " if met else "   [ ] " if met is False else "   [-] ") + f"{lab}: {det}")
    tier = m.get("authenticity_tier")
    if tier is None:
        tier, _ = S.worst_sample_tier_and_badge(m.get("by_sample") or {})
    out.append("Step 2. The tier is: " + (S.node_tier_phrase(dict(m, authenticity_tier=tier), ctx) if tier is not None else "not recorded for this node") + "  ([x] met, [ ] not met, [-] cannot be assessed)")
    if scheme in S.ASSESSABLE_SCHEMES:
        out.append("Step 3. The damage gate can only lower the tier. This scheme is provisional until validated on real data.")
    return out


_HOW = {"Damage": _how_damage, "Coverage": _how_coverage, "Posterior": _how_posterior, "Reads": _how_reads,
        "Blank ctrl": _how_blank, "Robustness": _how_robust, "Identity": _how_identity, "C": _how_c, "A": _how_a,
        "eco": _how_eco, "tier": _how_tier}


def _levels(key: str, panel, val: float, tier: Optional[int] = None, scheme: Optional[str] = None,
            ctx: Optional[SpokeContext] = None) -> List[str]:
    if key in LEVELS:
        hi, mid, lo = LEVELS[key]
        act = _band_index(val)
        out = []
        if act is not None:
            out.append(f"Your value is {val:.2f}: {_ZONE_WORD[act]}.")
        labs = ("High (0.6 or more; green / yellow-green): ", "Medium (0.2 to just under 0.6; yellow / orange): ", "Low (under 0.2; red): ")
        for i, (lab, txt) in enumerate(zip(labs, (hi, mid, lo))):
            out.append(("> " if i == act else "") + lab + txt)
        out.append("Each measure is one line of evidence, and together they build a case for the call, so read them together "
                   "(C and A, plausibility, the blanks and the tree context). One green spoke is not the whole story, and a red "
                   "spoke is not automatically wrong: judge it case by case.")
        return out
    if key == "eco":
        st = getattr(panel, "eco_state", "") if panel is not None else ""
        rows = [("supported", "Supported (native, nearby, broad, fossil): the region's records back the taxon; native is strongest. A helpful line of evidence: read it together with C, A and the blanks."),
                ("neutral", "Neutral: no evidence either way (for example a domesticated species, few records, pollen only). Neither support nor concern."),
                ("implausible", "Implausible (amber outline): far outside the known range. Look closer, but introduced or extinct-elsewhere taxa can still be authentic."),
                ("no_record", "No record / not checked / not provided: the badge has nothing to say. Not evidence against the taxon.")]
        out = []
        for s, txt in rows:
            act = st == s or (s == "no_record" and st in ("no_record", "not_checked", "not_provided", "unknown"))
            out.append(("> " if act else "") + txt)
        out.append("A plausible taxon can still be a false positive: false hits built from a true relative's reads are usually plausible.")
        return out
    if key == "tier" and scheme not in ("c5", "legacy"):
        rows = [("Tier 1 (green): every assessable line is met, and at least five could be assessed. The strongest overall support, including the taxon's own damage where it can be judged; "
                 "still no verdict, and it does not override a low C or A.", (1,)),
                ("Tier 2 (blue): very likely present: at least three lines met and nothing unmet "
                 "except possibly a moderate Coverage shortfall (above species rank a stacking warning counts as one; at species rank and below it gives tier 3). "
                 "Any other unmet line or a deeper coverage shortfall gives tier 3. "
                 "Tier 2 is also the highest tier an undamaged or UDG-treated library can reach (damage cannot be judged).", (2,)),
                ("Tier 3 or 4: tier 3 (likely present) is at most two lines unmet and at least two met (also the highest tier when damage is inconclusive); tier 4 (potentially "
                 "present) is at least one line met. This is little evidence either way, not a verdict that the taxon is modern.", (3, 4)),
                ("Tier 5: possibly present, low support (no line met); interpret cautiously.", (5,)),
                ("Tier 6 (red): flagged as likely contamination / blank-associated (user-marked contaminant, blank fraction above 0.5, or a high blank rate ratio with enough blank reads; the exact numbers are in the thresholds line). Treat with suspicion.", (6, 0))]
        return [("> " if tier in rng else "") + t for t, rng in rows]
    if key == "tier":
        rows = [("Tier 1 or 2 (green/blue T): every assessable line, or all but one, is met. Encouraging, but in damaged libraries most taxa reach tier 1, and a good tier does not override a low C or A.", (1, 2)),
                ("Tier 3 or 4: two lines unmet, or only some lines met. This is little evidence either way, not a verdict that the taxon is modern.", (3, 4)),
                ("Tier 5: no line met (the taxon is merely present).", (5,)),
                ("Tier 0 (red): flagged (" + S.flag_rule_text(ctx) + "). Treat with suspicion.", (0,))]
        return [("> " if tier in rng else "") + t for t, rng in rows]
    return []


def _na_lines(key: str, panel, m, val: float) -> List[str]:
    out: List[str] = []
    if panel is not None:
        if key in SPOKE_NAMES and is_na(val):
            out.append(f"Applies to this taxon: {key} is N/A ({panel.na_reasons.get(key, 'not measurable')}).")
        elif key == "A" and is_na(val):
            out.append("Applies to this taxon: A is a dash (nothing could be judged).")
        elif key == "C" and is_na(val):
            out.append("Applies to this taxon: C is N/A (Coverage and Reads are both unmeasurable).")
        elif key == "C" and panel.ca.c_partial:
            out.append("Applies to this taxon: C is partial (Coverage is N/A) and is drawn dashed.")
        elif key == "Damage" and panel.damage_muted:
            out.append("Applies to this taxon: Damage was measured but is NOT judged (grey, hatched): it is left out of A.")
        if panel.approximate:
            out.append("Applies to this taxon: ~ approximate. This file is from an older version without stored terminal counts, "
                       "so damage and identity use rough estimates.")
    out += NA_TEXT.get(key, [])
    return out


def plain_sections(key: str, panel, m: Mapping[str, Any], ctx: SpokeContext, val: float,
                   tier: Optional[int] = None) -> List[Tuple[str, List[str]]]:
    """The six reader-friendly sections for ``key`` (panel None = averaged multi-selection or nothing loaded)."""
    titles = plain_section_titles(key)
    short = SPOKE_IN_SHORT.get(key, "")
    if panel is None:
        how = ["No single taxon is loaded (an averaged multi-selection, or nothing selected). Select one taxon to see the "
               "step-by-step numbers for it." + (f" The average value shown on the chart is {val:.2f}." if not is_na(val) else "")]
    else:
        how = _HOW[key](panel, dict(m), ctx)
    lev = _levels(key, panel, val, tier, S.node_tier_scheme(m, ctx) if key == "tier" else None, ctx)
    return [(titles[0], [short]), (titles[1], list(WHAT[key])), (titles[2], how), (titles[3], lev),
            (titles[4], list(LOW_REASONS[key])), (titles[5], _na_lines(key, panel, m, val))]
