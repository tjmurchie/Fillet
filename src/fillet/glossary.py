"""Plain-language glossary for the interactive spider-chart popups (W13, 2026-11-25).

Qt-free data: ``GLOSSARY`` maps a stable id to (display term, aliases, definition). Definitions are written for a
reader with no background in statistics or bioinformatics; every statement has been checked against the code
(authenticity_spokes.py, relic_lca.py). ``find_term`` resolves a word or phrase (case-insensitive, aliases) to an id.
The GUI (gui/spoke_popup.py, gui/glossary_dialog.py) turns the terms into clickable links; the manual reuses the text.
"""
from __future__ import annotations

import re
from typing import Dict, List, Optional, Tuple

from .authenticity_spokes import RELIC_FULLNAME as _RELIC_FULLNAME

# id -> (term, aliases, definition)
GLOSSARY: Dict[str, Tuple[str, Tuple[str, ...], str]] = {
    "read": (
        "Read", ("reads",),
        "One piece of DNA sequence produced by the sequencing machine. Ancient DNA reads are short (often 30 to 80 "
        "letters) because old DNA is broken into small fragments."),
    "taxon": (
        "Taxon", ("taxa",),
        "Any named group of organisms: a species, a genus, a family and so on. The tree in Fillet is a tree of taxa."),
    "rank": (
        "Rank", ("species rank", "genus", "taxonomic rank"),
        "The level of a taxon in the tree of life: for example species (most specific), genus, family, order. A call "
        "at a higher rank (such as genus) is less specific but safer than a species-level call."),
    "reference": (
        "Reference genome / sequence", ("references", "reference sequence", "accession"),
        "A known sequence from a database (such as NCBI NT) against which reads are compared. A read is assigned to a "
        "taxon when it matches that taxon's reference sequences well."),
    "alignment": (
        "Alignment", ("aligned", "align"),
        "Lining up a read against a reference sequence letter by letter to see where it fits and where it differs."),
    "lca": (
        "LCA (last common ancestor)", ("last common ancestor", "lowest common ancestor", "relic-lca"),
        "When a read matches several species about equally well, we cannot say which one it came from. The LCA method "
        "then assigns the read to the most specific group that contains all of those candidates (their last common "
        "ancestor in the tree of life, for example a genus or a family). RELIC-LCA is Fillet's version of this idea; "
        "it additionally weighs the evidence for each candidate."),
    "relic": (
        "RELIC", (),
        _RELIC_FULLNAME + ": Fillet's read-assignment method (see LCA). The spider chart shows the evidence it gathers "
        "for each taxon."),
    "tie": (
        "Tie", ("ties",),
        "Two or more reference sequences that match a read about equally well, so the read cannot be pinned on one of "
        "them."),
    "bitscore": (
        "Bitscore", ("bit score", "bitscores"),
        "A number from the alignment program (LAST here; BLAST uses the same scale) that says how good an alignment is; higher is better. Candidates whose "
        "bitscores are (almost) equal are treated as ties."),
    "identity": (
        "Identity (percent identity, pident)", ("pident", "percent identity"),
        "The share of letters that match between a read and the reference it aligned to, for example 99%. High "
        "identity means a close match, but a read from a close relative of the true species can also match very well."),
    "posterior": (
        "Posterior (posterior probability)", ("posterior probability", "em posterior"),
        "How sure the program is, after weighing all of the evidence, that a read belongs to this taxon rather than to "
        "a similar one. 1.00 means completely sure; lower values mean the read fits other taxa almost as well. The "
        "Posterior spoke shows the average over this taxon's reads. It is a strength-of-support score, not a promise "
        "that the call is correct."),
    "em": (
        "EM (expectation-maximisation)", ("expectation-maximisation", "expectation maximisation"),
        "A statistical method that repeats two steps until the answer stops changing: share each read between the taxa "
        "it could belong to, then update how common each taxon seems given those shares."),
    "entropy": (
        "Entropy", ("read entropy", "mean entropy"),
        "A measure of how mixed-up or uncertain something is. Here it is measured per read: 0 means the read's evidence "
        "points to a single taxon; larger values mean the evidence is spread over several taxa. It is measured in bits."),
    "uniqweight": (
        "UniqWeight (hit uniqueness)", ("hit uniqueness", "uniqueness"),
        "A step in Fillet's classifier that gives less weight to hits in stretches of DNA that many different organisms "
        "share (conserved regions) and more weight to hits in stretches unique to one taxon. Mean hit uniqueness runs "
        "from 0 to 1; 1 means the hits are in unique stretches (or that the step was not run, since 1 is the default)."),
    "conserved": (
        "Conserved region / locus", ("conserved locus", "conserved loci", "conserved gene", "locus", "loci"),
        "A stretch of DNA that is nearly identical across many species, such as some ribosomal or mitochondrial "
        "genes. Reads from such a stretch fit many species equally well and can create false positives."),
    "robustness": (
        "Robustness / ambiguity", ("ambiguity", "ambiguous"),
        "How clearly the reads point to this taxon alone. Low ambiguity (high robustness) means each read has few "
        "competing candidates; high ambiguity means many taxa fit the reads about equally."),
    "deamination": (
        "Deamination / ancient-DNA damage", ("damage", "damaged", "c->t", "g->a", "c to t", "terminal damage", "ancient dna damage"),
        "Very old DNA is chemically worn. Near the ends of a fragment, the letter C is often read as T (at the start of "
        "the read, the 5' end) and G as A (at the end, the 3' end). This pattern, called deamination or damage, is a "
        "hallmark of ancient DNA; fresh modern DNA mostly lacks it."),
    "udg": (
        "UDG treatment", ("udg", "uracil-dna glycosylase", "half udg", "full udg", "partial udg"),
        "A laboratory step (uracil-DNA glycosylase) that removes most ancient-DNA damage before sequencing. A fully "
        "UDG-treated library cannot show damage, so the Damage spoke is not meaningful for it. Half (partial) UDG "
        "leaves damage only in some positions, which is not comparable with untreated data."),
    "library": (
        "Library", ("libraries", "sequencing library"),
        "The prepared batch of DNA from one sample that goes into the sequencer."),
    "library_reference": (
        "Library damage reference", ("library reference", "library damage", "e_ref"),
        "How damaged the library looks as a whole. Fillet takes the larger of the damage excess of all reads together "
        "and of the second most damaged well-observed species (at least 500 observations). If this is above a small "
        "threshold the library counts as damaged, and individual taxa can be compared with it."),
    "background": (
        "Background rate", ("interior background", "background"),
        "How often the same letter change (C to T, G to A) happens in the middle of reads, where ancient damage is "
        "rare. It is subtracted so that ordinary sequencing or alignment errors are not mistaken for damage."),
    "excess": (
        "Excess damage", ("excess",),
        "The cautious end-of-read change rate minus the background rate. It is the part of the change rate that "
        "cannot be explained by ordinary errors."),
    "lower_bound": (
        "Lower bound (95%)", ("95% lower bound", "lower-bound", "wilson lower bound", "r_lo"),
        "A deliberately cautious estimate: with 95% confidence the true value is at least this high. With few reads "
        "it sits well below the raw average, so a handful of reads cannot produce an impressive score."),
    "coverage": (
        "Coverage", ("genome coverage",),
        "How the reads are spread over the reference genome: whether they land in many different places or only in a "
        "few. Real DNA from an organism is spread widely; false hits tend to pile up in a few spots."),
    "breadth": (
        "Breadth", ("breadth of coverage",),
        "The fraction of the reference genome that has at least one read on it (for example 12%)."),
    "depth": (
        "Depth", ("mean depth", "read depth"),
        "How many reads cover a typical position of the reference. 3x means each covered letter is read about three "
        "times on average. Ancient DNA projects often have very low depth."),
    "window": (
        "Window (50 bp bin)", ("windows", "bins", "bin"),
        "A short stretch of the reference (50 letters for the fine coverage terms; the whole reference cut into about "
        "200 equal parts for the coarse terms), used to count whether a stretch has reads."),
    "gap": (
        "Largest gap", ("gap", "max gap"),
        "The longest stretch of the reference with no reads at all, as a share of the reference."),
    "stacking": (
        "Stacking", ("stack", "stacked", "stack concentration", "pile-up", "pile up"),
        "Many reads landing on the same small spot of the reference. It is the typical signature of a false positive "
        "built from one conserved stretch of DNA."),
    "gini": (
        "Gini coefficient", ("coverage gini", "gini"),
        "A number from 0 to 1 describing how unequal something is. Here: 0 means reads are spread evenly over the "
        "reference; values near 1 mean almost all reads sit in a few places."),
    "poisson": (
        "Random expectation (Poisson)", ("poisson", "random placement", "random expectation", "expected under random"),
        "What you would see if the reads landed at random positions along the genome, like raindrops on a pavement. "
        "Fillet compares the real spread with this benchmark, so a taxon with few reads is not punished for a "
        "spread that is simply what chance gives."),
    "blank": (
        "Blank / negative control", ("negative control", "blank control", "extraction blank", "library blank", "blanks"),
        "A sample processed like the real ones but containing no sample material. DNA found in it came from reagents, "
        "the lab or cross-contamination. A taxon that is just as common per read in the blank as in your sample is "
        "probably a contaminant."),
    "contamination": (
        "Contamination", ("contaminant", "contaminants", "modern contamination"),
        "DNA that is not from the ancient source: it may come from reagents, the laboratory, other samples, or the "
        "people handling the material."),
    "rate_ratio": (
        "Blank/sample rate ratio", ("rate ratio", "ratio"),
        "How common the taxon is per read in the blank divided by how common it is per read in your sample. 1 means "
        "equally common; 0.01 means a hundred times rarer in the blank."),
    "index_hopping": (
        "Index hopping / cross-sample leakage", ("index hopping", "cross-sample"),
        "A small share of reads can be assigned to the wrong sample when several samples are sequenced together. It "
        "creates a trickle of reads from other samples' organisms."),
    "geometric_mean": (
        "Geometric mean", ("weighted geometric mean",),
        "A kind of average that multiplies the numbers instead of adding them. It punishes weak members: one low "
        "score pulls the result down far more than in an ordinary average. C and A use a weighted version (some "
        "members count more than others)."),
    "plausibility": (
        "Ecological plausibility", ("plausible", "implausible", "ecological context", "eco"),
        "A check of whether the taxon could reasonably live in the sampled region and period, using occurrence "
        "records (GBIF) and fossil records. It is context only; it never changes C or A."),
    "gbif": (
        "GBIF", ("global biodiversity information facility",),
        "The Global Biodiversity Information Facility: a public database of where living species have been observed. "
        "Fillet uses it to judge whether a species occurs near the sampling location."),
    "fossil_support": (
        "Fossil support", ("fossil record", "fossil", "palaeo", "palynology"),
        "Whether a fossil or palaeo-ecological record (including pollen) places the taxon in the region."),
    "evidence_tier": (
        "Evidence tier (T1 to T6)", ("evidence line", "evidence lines", "tier"),
        "A yes/no tally of the evidence lines that can be assessed for a taxon (one per spoke, plus ecological plausibility). "
        "Tier 1: every assessable line met, at least five assessed (strongly supported). 2: very likely present "
        "(strong evidence, or capped by the damage gate). 3: likely present (weaker evidence, or capped). 4: potentially present. 5: possibly "
        "present, low support; interpret cautiously. 6: flagged as likely contamination or blank-associated. Not an "
        "authenticity verdict; separate from C and A. Provisional until validated on real data; older files keep their own "
        "scheme (c5, where flagged was tier 0, or legacy)."),
    "na": (
        "N/A (not available)", ("n/a", "not assessable", "not judged"),
        "N/A means the value could not be measured for this taxon (for example, no blank control exists). It is "
        "different from a low score. 'Not judged' means a value was measured but is deliberately not counted."),
    "approximate": (
        "~ (approximate)", ("approximate", "~"),
        "A tilde marks a value computed from a rough estimate because the file was made by an older version that did "
        "not store the needed counts. Re-running the classifier gives exact values."),
    "em_conflict": (
        "Conflicted read", ("conflicted reads", "cross-clade"),
        "A read whose candidate taxa lie in different, unrelated branches of the tree, so no single group fits "
        "comfortably."),
    "last_aligner": (
        "LAST (alignment program)", ("last aligner", "lastal", "last alignment program"),
        "The program Fillet uses to compare each read with the reference database. For every read it reports each place "
        "where the read matches a reference sequence, with a score (bitscore), the percent identity and the positions."),
    "hit": (
        "Hit", ("hits", "alignment hit"),
        "One match between a read and a reference sequence, as reported by the alignment program, with its bitscore, "
        "percent identity and start and end positions. A read usually has several hits, on different references."),
    "regional_prior": (
        "Regional prior", ("regional prior", "regional plausibility prior"),
        "A gentle nudge to the scores in favour of taxa that your regional plausibility table supports for the sampled "
        "place and period. It only adjusts scores: it does not exclude any taxon, and a taxon marked implausible is never "
        "boosted."),
    "rollup": (
        "Roll-up", ("rolled-up", "rolled up", "roll up", "rolls up", "rollup"),
        "When a taxon is filtered out, its reads are not discarded: each is reassigned to the nearest ancestor that "
        "survives (for example from a species to its genus). The call becomes less specific instead of being lost."),
    "c_score": (
        "C (classification quality)", ("c score",),
        "A 0 to 1 summary of how well the evidence supports the identification at this rank (Coverage, Reads, "
        "Posterior, Robustness, with a penalty from low Identity). It is evidence strength, not a probability."),
    "a_score": (
        "A (authenticity)", ("a score",),
        "A 0 to 1 summary of whether the taxon looks ancient and not like a contaminant (Damage and Blank ctrl). It "
        "cannot detect a false positive built from a damaged relative's reads."),
}

from .explainers import GLOSSARY_ADDITIONS as _GLOSSARY_ADDITIONS   # W41a: terms used by the explainer pages (explainers.py
GLOSSARY.update({k: v for k, v in _GLOSSARY_ADDITIONS.items() if k not in GLOSSARY})   # imports this module only lazily: no cycle)

_ALIAS_INDEX: Dict[str, str] = {}
for _id, (_term, _aliases, _d) in GLOSSARY.items():
    _ALIAS_INDEX[_term.lower()] = _id
    _ALIAS_INDEX.setdefault(_id.replace("_", " "), _id)
    for _a in _aliases:
        _ALIAS_INDEX.setdefault(_a.lower(), _id)


def find_term(word: str) -> Optional[str]:
    """Resolve a word/phrase (case-insensitive; aliases accepted) to a glossary id, or None."""
    return _ALIAS_INDEX.get((word or "").strip().lower())


def definition(term_id: str) -> str:
    return GLOSSARY[term_id][2]


def display_term(term_id: str) -> str:
    return GLOSSARY[term_id][0]


def all_ids() -> List[str]:
    return sorted(GLOSSARY, key=lambda i: GLOSSARY[i][0].lower())


# Words/phrases that appear in the popups and must be defined (checked by tests). Longest first when linking.
JARGON_TERMS: List[str] = [
    "posterior", "entropy", "uniqweight", "lca", "last common ancestor", "deamination", "breadth", "stacking",
    "gini", "udg", "lower bound", "poisson", "bitscore", "geometric mean", "pident", "blank", "contamination",
    "plausibility", "gbif", "fossil", "evidence tier", "coverage", "depth", "robustness", "tie",
]

# Linkable words: alias text (lower) -> id, only words that are safe to link inside running text.
_LINK_WORDS: List[str] = sorted(
    {k for k in _ALIAS_INDEX if len(k) >= 3 and re.fullmatch(r"[a-z][a-z \-']*[a-z]", k) is not None},
    key=lambda s: (-len(s), s))
_LINK_RE = re.compile(r"(?<![A-Za-z])(" + "|".join(re.escape(w) for w in _LINK_WORDS) + r")(?![A-Za-z])", re.IGNORECASE)

# Too common/ambiguous in running text to auto-link on their own.
_NO_AUTOLINK = {"read", "reads", "tier", "ratio", "gap", "bin", "bins", "eco", "excess", "locus", "loci", "stack", "align",
                "aligned", "rank", "genus", "fossil", "library", "libraries", "depth", "window", "windows", "taxa", "taxon",
                "references", "alignment", "background", "damaged", "plausible", "implausible", "ambiguous", "uniqueness",
                "blanks", "contaminant", "contaminants", "hit", "hits", "a score", "c score"}


def linkify_html(escaped_html: str, seen: Optional[set] = None) -> str:
    """Wrap the FIRST occurrence (per ``seen``) of each glossary word in an <a href="gloss:ID"> link.
    ``escaped_html`` must already be HTML-escaped plain text (no tags)."""
    seen = seen if seen is not None else set()

    def _sub(mo: "re.Match[str]") -> str:
        w = mo.group(1)
        key = w.lower()
        if key in _NO_AUTOLINK:
            return w
        tid = _ALIAS_INDEX.get(key)
        if tid is None or tid in seen:
            return w
        seen.add(tid)
        return f'<a href="gloss:{tid}" style="color:#8cc4f0;">{w}</a>'

    return _LINK_RE.sub(_sub, escaped_html)
