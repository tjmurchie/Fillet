"""RELIC overview content (W14, 2026-11-25). Qt-free, DISPLAY ONLY.

The text of the window that opens when the word "RELIC" in the spider-chart header is clicked
(gui/relic_overview_window.py renders it). Written for a reader with no background in statistics or
bioinformatics, in the same plain style as the spoke popups, and linked to the same glossary
(``fillet.glossary``) and to the spoke popups.

Every statement describes what the code does with the SHIPPED DEFAULT settings (relic_lca.py,
data/default_config.toml, read_fate.py, authenticity_spokes.py); options that are off by default are only
mentioned as such. Nothing here computes a score.

Markup in the strings: ``{{id|text}}`` is an explicit glossary link (id in ``glossary.GLOSSARY``);
``{{@Key|text}}`` links to the popup of a spoke or element (Key = a spoke name, "C", "A", "eco" or "tier").
Other glossary words are linked automatically (first occurrence per section).

Tier text lives in ONE place, :func:`tier_explanation_text`, keyed by the tier scheme, so that the recalibrated
scheme can be swapped in (see the TODO there).
"""
from __future__ import annotations

import html
import re
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .authenticity_spokes import RELIC_FULLNAME, SPOKE_NAMES, TIER_DEFAULTS
from .evidence_tier import DEFAULT_TIER_SCHEME as _EVIDENCE_DEFAULT_SCHEME
from .glossary import GLOSSARY, find_term, linkify_html

# ── the acronym ──────────────────────────────────────────────────────────────────────────────────────────────────

#: What RELIC stands for. Single source: ``authenticity_spokes.RELIC_FULLNAME`` (the expansion the GUI and the PDF legend
#: already print). The owner chose this single official expansion (NEEDS_TYLER.md item 16, resolved 2026-11-26);
#: tests/test_relic_acronym_consistency.py fails if any other expansion appears anywhere in the repo.
RELIC_ACRONYM: str = RELIC_FULLNAME
LCA_EXPANSION: str = "lowest common ancestor"

#: Element keys that can be linked to a popup.
POPUP_KEYS: Tuple[str, ...] = tuple(SPOKE_NAMES) + ("C", "A", "eco", "tier")

# ── evidence-tier text (ONE place; swap per scheme) ───────────────────────────────────────────────────────────────

#: The scheme described when none is given: the shipped default (c6). "legacy" is kept only for files that record no scheme.
DEFAULT_TIER_SCHEME = _EVIDENCE_DEFAULT_SCHEME


def _legacy_tier_text() -> List[str]:
    """The tier definitions shipped today (relic_lca.summarize_assignments; thresholds = authenticity_spokes.TIER_DEFAULTS)."""
    d = TIER_DEFAULTS
    return [
        "Fillet also keeps an older, coarser summary of the evidence for each taxon, the {{evidence_tier|evidence tier}} "
        "(T0 to T5, shown as a small T-number chip in the upper right corner of the chart, with 'n/7' under it). It counts up to seven "
        "yes/no evidence lines:",
        f"1. A damage proxy: the taxon's average read-level damage score is at least {d['damage_tier2']:g}.",
        f"2. Breadth: reads cover at least {d['min_breadth'] * 100:g}% of the taxon's best reference genome.",
        f"3. Posterior: the average posterior is at least {d['min_posterior']:g}.",
        f"4. Blank fraction: at most {d['max_blank_fraction'] * 100:g}% of the taxon's weighted reads come from blank controls "
        "(this line can only be met when the run has a blank control).",
        "5. Ecological support from the regional plausibility table.",
        "6. Pollen (palynology) support.",
        "7. Fossil-record support.",
        "The number of lines met sets the tier. Tier 1: four or more lines, including a strong damage proxy (average "
        f"damage score at least {d['damage_tier1']:g}) and no stacking warning. Tier 2: three or more lines, including the "
        "damage proxy. Tier 3: two lines. Tier 4: one line. Tier 5: no line met (the taxon is merely present). Tier 0 is "
        "assigned first, whatever the count: the taxon is flagged because it was marked as a contaminant by the user, more "
        f"than half of its weighted reads come from blanks, or it is at least {d['blank_rate_ratio_reject']:g} times as common "
        f"per read in the blanks as in the sample (with at least {d['blank_rate_ratio_min_blank_reads']:g} blank reads).",
        "How the tier relates to C and A: it is a separate, simpler tally, not the same thing. Its damage-proxy and blank lines "
        "overlap with what {{@A|A}} measures, its breadth and posterior lines with what {{@C|C}} measures, and its "
        "ecological, pollen and fossil lines with the {{@eco|eco badge}}. But it only asks yes or no, and it ignores how many "
        "reads there are and how evenly they spread (Coverage), so a taxon can have a good tier and a weak C. Read C and A "
        "first and use the tier as a quick tally. A tier 1 or 2 does not override a low C or A, and a tier 3 or 4 is little "
        "evidence either way, not a verdict that the taxon is modern.",
    ]


# scheme -> list of paragraphs. TODO(tier recalibration, scheme 'c5'): when the recalibrated tier definitions ship, add
# their text here as TIER_TEXT["c5"] (a list of paragraphs in the same markup) or call register_tier_text("c5", [...]);
# nothing else in this module or in the window needs to change. Keep describing 'legacy' until that scheme is the default.
TIER_TEXT: Dict[str, List[str]] = {}

_LEGACY_BUILDERS = {"legacy": _legacy_tier_text}


def register_tier_text(scheme: str, paragraphs: Sequence[str]) -> None:
    """Install the explanation paragraphs for a tier scheme (e.g. the recalibrated 'c5')."""
    TIER_TEXT[str(scheme)] = [str(p) for p in paragraphs]


def _c5_tier_text(thresholds: Optional[dict] = None) -> List[str]:
    """The recalibrated evidence tier ('c5', the shipped default scheme since 2026-11-26; see evidence_tier.py).
    Thresholds default to the shipped [authenticity] values; pass a run's recorded thresholds
    (evidence_tier.thresholds_from_params) to quote that run's real numbers."""
    from .evidence_tier import C5_DEFAULTS
    d = dict(C5_DEFAULTS)
    d.update({k: v for k, v in (thresholds or {}).items() if k in d})
    d0 = TIER_DEFAULTS
    return [
        "Fillet also keeps a simpler summary of the evidence for each taxon, the {{evidence_tier|evidence tier}} "
        "(T0 to T5, shown as a small T-number chip in the upper right corner of the chart, with 'n/N' under it: n evidence lines met out of "
        "the N lines that could be assessed for this taxon). The tier is for display and for choosing which taxa get plots; "
        "it never changes which reads or taxa are called. It was calibrated on simulated benchmark data, so treat it as "
        "provisional until it has been checked on real data with blank controls, UDG-treated libraries and sediment.",
        "Which lines count. Only lines that can be assessed for the taxon are counted, so a missing blank control or a missing "
        "plausibility table is never held against it:",
        "1. Damage: the taxon shows ancient-DNA damage (the same per-taxon damage test as in {{@A|A}}). It is 'unmet' "
        "when the taxon is clearly less damaged than the rest of a damaged library, and 'not assessed' when the evidence is "
        "inconclusive, the library has no usable damage, or it was UDG-treated.",
        f"2. Coverage: the Coverage value is at least {d['c5_min_coverage']:g}.",
        f"3. Posterior: the average read posterior is at least {d['c5_min_posterior']:g}.",
        f"4. Reads: at least {int(d['c5_min_direct_reads'])} reads were assigned directly to the taxon.",
        f"5. Blank control (only when the run has one): at most {d['c5_max_blank_fraction'] * 100:g}% of the taxon's weighted "
        "reads come from blanks, and the taxon is not demonstrably more common per read in the blank (the same blank rule "
        "that can cap A).",
        "6. Support (a bonus): the taxon is supported by the regional plausibility table, pollen, or fossil records. Absence "
        "is not counted against it.",
        "A stacking warning (many reads piled on a short conserved stretch) counts as one extra unmet line.",
        f"What the tiers mean. T1: every assessable line is met (at least {int(d['c5_min_lines_for_t1'])} lines). "
        "T2: one line unmet. T3: two lines unmet. T4: at least one line met. T5: none met (the taxon is merely present). "
        "T0 is decided first, whatever the lines say: the taxon is flagged because the user marked it as a contaminant, "
        "more than half of its weighted reads come from blanks, or it is at least "
        f"{d0['blank_rate_ratio_reject']:g} times as common per read in the blanks as in the sample "
        f"(with at least {d0['blank_rate_ratio_min_blank_reads']:g} blank reads).",
        "The damage gate. Damage can only lower a tier, never raise it: a taxon clearly less damaged than its library is "
        f"limited to T{int(d['c5_cap_below_library'])}; inconclusive or unmeasurable damage in a damaged library is limited to "
        f"T{int(d['c5_cap_inconclusive'])}; in a library with no damage (or a UDG-treated one) damage cannot be judged, so "
        f"no taxon can be better than T{int(d['c5_cap_undamaged_library'])}. A T1 is therefore reachable in a damaged library "
        "even without a blank control or a plausibility table.",
        "How the tier relates to C and A: it is a separate, simpler tally. Its damage and blank lines overlap with what "
        "{{@A|A}} measures and its coverage and posterior lines with what {{@C|C}} measures, but it only asks yes or no. "
        "Read C and A first and use the tier as a quick tally; a good tier does not override a low C or A, and a T3 or T4 is "
        "little evidence either way, not a verdict that the taxon is modern. For a merged multi-sample node the tier shown is "
        "the worst across samples, and n/N comes from that same sample. The thresholds are the [authenticity] keys of the "
        "configuration (tier_scheme = 'c5'; 'legacy' restores the older seven-line tier).",
    ]


register_tier_text("c5", _c5_tier_text())


def _c6_tier_text(thresholds: Optional[dict] = None) -> List[str]:
    """The evidence tier 'c6' (the shipped default scheme since W24, 2026-11-26; see evidence_tier.py): T1 (strongest) to T5,
    T6 = flagged; one line per RELIC spoke plus ecological plausibility. Thresholds default to the shipped [authenticity]
    values; pass a run's recorded thresholds to quote that run's real numbers."""
    from .evidence_tier import C5_DEFAULTS, C6_DEFAULTS
    d = dict(C5_DEFAULTS)
    d.update(C6_DEFAULTS)
    d.update({k: v for k, v in (thresholds or {}).items() if k in d})
    d0 = TIER_DEFAULTS
    return [
        "Fillet also keeps a simpler summary of the evidence for each taxon, the {{evidence_tier|evidence tier}} "
        "(T1 to T6, shown as a small T-number chip in the upper right corner of the chart beside a shape: gold hexagon for T1, pentagon T2, "
        "square T3, diamond T4, triangle T5 and a red X for T6, with 'n/N' beside it: n evidence lines met out of "
        "the N lines that could be assessed for this taxon). T1 is the strongest overall support (every assessable line met, including the taxon's own damage where it can be judged) and T6 "
        "means flagged. The tier is for display and for choosing which taxa get plots; it never changes which reads or taxa "
        "are called. It was calibrated on simulated benchmark data, so treat it as provisional until it has been checked on "
        "real data with blank controls, UDG-treated libraries and sediment.",
        "Which lines count. The lines mirror the chart's spokes, plus ecology. Only lines that can be assessed for the taxon "
        "are counted, so a missing blank control or plausibility table is never held against it:",
        "1. Damage: the taxon shows ancient-DNA damage (the same per-taxon damage test as in {{@A|A}}). It is 'unmet' "
        "when the taxon is clearly less damaged than the rest of a damaged library, and 'not assessed' when the evidence is "
        "inconclusive, the library has no usable damage, or it was UDG-treated.",
        f"2. Coverage: the Coverage value is at least {d['c5_min_coverage']:g}. A stacking warning (many reads piled on a short "
        "conserved stretch) makes this line unmet and lowers the Coverage value shown, because stacking is part of the Coverage "
        "spoke; very uneven depth lowers the value a little for any taxon.",
        f"3. Posterior: the average read posterior is at least {d['c5_min_posterior']:g}.",
        f"4. Direct reads: at least {int(d['c5_min_direct_reads'])} reads were assigned directly to the taxon itself (not counting reads "
        "assigned to its descendants; the Reads spoke counts cumulative reads).",
        f"5. Blank ctrl (only when the run has a blank control): at most {d['c5_max_blank_fraction'] * 100:g}% of the taxon's "
        "weighted reads come from blanks, and the taxon is not demonstrably more common per read in the blank (the same blank "
        "rule that can cap A).",
        f"6. Robustness: the Robustness value is at least {d['c6_min_robustness']:g} (the reads point to this taxon rather than "
        "fitting many taxa about equally well).",
        f"7. Identity (species rank only): the Identity value is at least {d['c6_min_identity']:g} (the reads match the database "
        "closely after allowing for damage). Higher ranks leave this line out.",
        "8. Ecological plausibility: the regional plausibility table (or pollen or fossil records) supports the taxon. It is "
        "'unmet' only when the plausibility step judged the taxon implausible, and 'not assessed' when there is no plausibility "
        "result (neutral, no record, not checked, or no table).",
        f"What the tiers mean. T1: every assessable line is met, and at least {int(d['c6_min_lines_for_t1'])} lines could be "
"assessed (strongly supported). "
        f"T2: at least three lines met and none unmet, except that a moderate Coverage shortfall is tolerated "
        f"(the Coverage value is still at least {d['c6_t2_min_coverage']:g}): very likely present. "
        "A stacking warning is never T1; above species rank it counts as such a moderate shortfall (capped at T2), at species rank "
        "and below it gives T3. Any other unmet line or a deeper coverage shortfall gives T3. "
        "T3: at most two lines unmet and at least two met: likely present. "
        "T2 and T3 are also the highest tiers reachable when the damage gate caps a taxon (an undamaged or UDG-treated library caps at T2, "
        "inconclusive damage at T3); the reason for a given taxon is shown beside its tier. "
        "T4: at least one line met: potentially present. T5: none met: possibly present, low support, interpret cautiously. "
        "T6 (flagged as likely contamination or blank-associated) is decided first, whatever the lines say: the taxon is "
        "flagged because the user marked it as a contaminant, more than half of its weighted reads come from blanks, or it is "
        f"at least {d0['blank_rate_ratio_reject']:g} times as common per read in the blanks as in the sample "
        f"(with at least {d0['blank_rate_ratio_min_blank_reads']:g} blank reads).",
        "The damage gate. Damage can only lower a tier, never raise it: a taxon clearly less damaged than its library is "
        f"limited to T{int(d['c5_cap_below_library'])}; inconclusive or unmeasurable damage in a damaged library is limited to "
        f"T{int(d['c5_cap_inconclusive'])}; in a library with no damage (or a UDG-treated one) damage cannot be judged, so "
        f"no taxon can be better than T{int(d['c5_cap_undamaged_library'])}.",
        "How the tier relates to C and A: it is a separate, simpler tally over the same quantities. Read C and A first and use "
        "the tier as a quick tally; a good tier does not override a low C or A, and a T3 or T4 is little evidence either way, "
        "not a verdict that the taxon is modern. For a merged multi-sample node the tier shown is the worst across samples, and "
        "n/N comes from that same sample. The thresholds are the [authenticity] keys of the configuration (tier_scheme = 'c6'; "
        "'c5' and 'legacy' restore the older tiers, whose flagged tier is 0).",
    ]


register_tier_text("c6", _c6_tier_text())


def tier_explanation_text(tier_scheme: Optional[str] = None) -> List[str]:
    """The evidence-tier paragraphs for ``tier_scheme`` (None = the shipped default, c6; 'legacy' = the older seven-line
    tier, for files that record no scheme). A scheme with no
    registered text gets an honest placeholder instead of the legacy rules (which would describe it wrongly)."""
    scheme = (tier_scheme or DEFAULT_TIER_SCHEME).strip() or DEFAULT_TIER_SCHEME
    if scheme in TIER_TEXT:
        return list(TIER_TEXT[scheme])
    if scheme in _LEGACY_BUILDERS:
        return _LEGACY_BUILDERS[scheme]()
    return [f"This file uses the evidence-tier scheme '{scheme}', whose rules are not described in this window yet. "
            "See the manual (section 9.3) for the definitions. The tier is a separate tally from C and A: read C and A first."]


# ── the flow diagram ─────────────────────────────────────────────────────────────────────────────────────────────

#: (short title, one-line detail) for each stage, top to bottom.
FLOW_STEPS: List[Tuple[str, str]] = [
    ("1. Alignments from LAST", "every read's hits: reference, bitscore, identity, positions"),
    ("2. Drop poor hits", "too weak or too short to trust"),
    ("3. Keep best and near-best hits", "ties between close relatives are kept"),
    ("4. Score each hit", "quality, UniqWeight, regional prior (if supplied)"),
    ("5. Posterior and walk down the tree", "stop at the deepest group the evidence supports (LCA)"),
    ("6. Second look for shaky reads (EM)", "use what the rest of the sample supports"),
    ("7. Safety lifts", "raise over-specific calls; very broad calls become unclassified"),
    ("8. Count reads per taxon, measure evidence", "coverage, damage, posterior, blanks ..."),
    ("9. Taxon-level checks", "stacking, composite evidence gate, minimum reads"),
    ("10. Roll-up", "filtered taxa hand their reads to the nearest surviving ancestor"),
    ("11. Evidence tier and spider chart", "C, A, eco badge, tier for each remaining taxon"),
]


def flow_diagram_text() -> str:
    """Plain-text (Unicode box) version of the flow diagram, for docs, tests and copy-paste."""
    w = max(len(t) for t, _ in FLOW_STEPS)
    w = max(w, max(len(s) for _, s in FLOW_STEPS)) + 2
    out: List[str] = []
    for i, (t, s) in enumerate(FLOW_STEPS):
        out.append("┌" + "─" * w + "┐")
        out.append("│ " + t.ljust(w - 1) + "│")
        out.append("│ " + s.ljust(w - 1) + "│")
        out.append("└" + "─" * w + "┘")
        if i < len(FLOW_STEPS) - 1:
            out.append(" " * (w // 2) + "▼")
    return "\n".join(out)


# ── sections ─────────────────────────────────────────────────────────────────────────────────────────────────────
# A block is (kind, payload...): ("lead", text) shaded summary; ("p", text); ("li", [text, ...]); ("spoke", key, text);
# ("step", number, title, [text, ...]); ("flow",); ("tiers",); ("sub", text) small heading.

Block = Tuple
Section = Tuple[str, str, List[Block]]   # (anchor id, title, blocks)


def _intro() -> List[Block]:
    return [
        ("lead", "Fillet compares every DNA read with a large reference database, works out which organism (or group of "
                 "organisms) the read can safely be assigned to, and then checks each organism it found. The spider chart "
                 "is the report card for one organism. Each measure on it is one line of evidence; together they build a "
                 "case for the call, and they are meant to be read together."),
        ("p", f"RELIC stands for “{RELIC_ACRONYM}” and LCA stands for {LCA_EXPANSION} (also called last common "
              "ancestor). RELIC-LCA is the method Fillet uses to decide which organism each read came from."),
        ("li", ["Part 1 explains the spider chart: its seven spokes, the two summary scores C and A, the ring, the eco badge.",
                "Part 2 explains, step by step, how Fillet gets from alignments to calls.",
                "Part 3 explains the evidence tiers.",
                "Part 4 explains how to read all of this together."]),
    ]


def _chart() -> List[Block]:
    return [
        ("p", "The chart is drawn for one {{taxon|taxon}} at a time (a taxon is any named group of organisms: a species, a "
              "genus, a family and so on). Seven coloured wedges, called spokes, show seven separate measurements. Longer "
              "and greener means stronger evidence. A grey dashed wedge marked N/A means the measurement could not be made "
              "for this taxon, which is different from a low score. Colours: red below 0.2, orange 0.2 to 0.4, yellow 0.4 to "
              "0.6, yellow-green 0.6 to 0.8, green 0.8 or more. Click a spoke name below, or a spoke on the chart, for its "
              "own full explanation."),
        ("sub", "The seven spokes"),
        ("spoke", "Damage",
         "Does this taxon's DNA show the wear typical of ancient DNA? Fillet looks at the ends of the taxon's reads, where "
         "in old DNA a C is often read as a T (and a G as an A), and compares them with the middle of the reads. A cautious "
         "lower bound is used, so a few reads cannot fill the wedge. Damage feeds A. It counts in favour of A when the taxon "
         "is damaged; it counts against A only when the library as a whole is damaged and this taxon is clearly less damaged. "
         "For modern or UDG-treated libraries it is simply not judged."),
        ("spoke", "Coverage",
         "Are the taxon's reads spread along its reference genome the way real DNA is, or piled into a few spots? Fillet "
         "compares the real spread with what random placement of the same number of reads would give, and looks for the "
         "largest empty gap. A pile-up is the classic sign of a false positive built from one stretch of DNA shared by many "
         "species. Coverage feeds C."),
        ("spoke", "Posterior",
         "How sure the classifier is, on average, that this taxon's reads belong to it and not to a close relative. The "
         "average is rescaled so that 0.80 counts as 0 and 1.00 as 1. It feeds C with half weight."),
        ("spoke", "Reads",
         "How many reads support the taxon, counting those assigned to groups beneath it, on a logarithmic scale (about 10 "
         "reads give 0.2, 200 give 0.6, 5,000 or more give 1). More reads make every other number more reliable. It feeds C."),
        ("spoke", "Blank ctrl",
         "Is the taxon much rarer, per read, in your blank control than in your sample? If it is about as common in the "
         "blank, it may be a contaminant. A cautious estimate is used, so a handful of blank reads lowers the value only "
         "mildly. N/A when the run has no blank. It feeds A."),
        ("spoke", "Robustness",
         "How clear-cut the reads are: do they point to this taxon, or fit many taxa about equally well (ambiguity)? It also "
         "reflects how many of the hits lie in stretches of DNA shared by many species (UniqWeight). It feeds C with half "
         "weight and is a weak discriminator on its own."),
        ("spoke", "Identity",
         "How closely the reads match the reference after allowing for ancient damage. A low value at species rank suggests "
         "the true species is missing from the database, so the call may be right only at genus or family level. It can "
         "only lower C (below about 97.7%), never raise it."),
        ("sub", "The two summary scores, C and A"),
        ("spoke", "C",
         "Classification quality: is this the right organism, at this rank? It combines Coverage and Reads (full weight) with "
         "Posterior and Robustness (half weight) using a {{geometric_mean|weighted geometric mean}}, a kind of average in which "
         "one weak value visibly pulls the result down, and a low Identity at species rank lowers it a little. When Coverage "
         "is N/A, C is drawn dashed because it rests on fewer measures. C is strength of evidence, not a probability."),
        ("spoke", "A",
         "Authenticity: does the taxon look ancient and from the sample, rather than like a modern contaminant? It combines "
         "Damage and Blank ctrl in the same way. When neither can be judged, A is a dash, never a perfect score. A cannot tell "
         "whether the identification is right (damaged reads from a mis-assigned relative are damaged too), which is what C is "
         "for. The two scores answer different questions, so look at both."),
        ("sub", "The ring, the eco badge and the T badge"),
        ("p", "The ring: the ring around the chart is split into two arcs. The arc over Damage and Blank ctrl is coloured by A; "
              "the arc over the other five spokes is coloured by C. A dashed grey arc means not assessable. The same colours "
              "underline the C and A numbers in the header."),
        ("spoke", "eco",
         "The eco badge, for example 'eco: fossil, native': whether your regional {{plausibility|plausibility}} table (records "
         "of living species from {{gbif|GBIF}}, plus fossil and palaeo records) supports this taxon in the sampled place and "
         "period. It is context: it never changes C or A. 'Not checked' and 'no record' are not evidence against the taxon."),
        ("spoke", "tier",
         "The small T-number chip in the upper right corner of the chart is the evidence tier: a separate yes/no tally of the evidence lines "
         "(one per spoke plus ecological plausibility), explained in Part 3."),
    ]


def _step(n: int, title: str, paras: List[str]) -> Block:
    return ("step", n, title, paras)


def _pipeline() -> List[Block]:
    return [
        ("p", "Before any chart can be drawn, Fillet has to decide, read by read, which taxon each piece of DNA belongs to, "
              "and then check the taxa it ends up with. Here is the whole process in the order it happens, with the default "
              "settings. A few optional features that are switched off by default are not described."),
        ("flow",),
        _step(1, "Read the alignments", [
            "The alignment program {{last_aligner|LAST}} compares each read with the reference database and reports every "
            "place where the read matches: which reference sequence, a {{bitscore|bitscore}} (how good the match is), the "
            "percent identity, where the match starts and ends, and the aligned letters. Each match is called a "
            "{{hit|hit}}. By default LAST aligns the whole read, so damage at the read ends stays visible. Fillet groups "
            "the hits by read."]),
        _step(2, "Drop poor hits", [
            "A hit is ignored when it is too weak to trust: bitscore below 40, a chance-match statistic (e-value) above "
            "1e-5, aligned length under 24 letters, identity below 80%, a read shorter than 24 letters, or a reference "
            "sequence with no known taxon. A read left with no usable hit is recorded as unclassified, with the reason."]),
        _step(3, "Keep the best and near-best hits (ties)", [
            "Fillet keeps every hit whose score is within 80% of the read's best hit, so that close relatives that match "
            "almost equally well (a {{tie|tie}}) are not separated arbitrarily. First Fillet checks whether the sample looks "
            "damaged (average read damage above 0.05, judged on up to the first 50,000 reads, with a whole-sample check "
            "before the second look in step 6). If it does, the score used for this step gets a small bonus for each "
            "C-to-T or G-to-A mismatch at a read end, so the correct reference is not thrown out only because damage "
            "lowered its score."]),
        _step(4, "Score each remaining hit", [
            "Each kept hit gets a score that combines: how close its bitscore is to the read's best; how much of the read it "
            "covers; the percent identity (with damage mismatches forgiven when the sample looks ancient); the alignment "
            "and read lengths; and absolute quality bands that mark down low-identity or partial matches. A hit that lies "
            "in a distant branch of the tree from the leading candidate is marked down more the further away the branch is: "
            "not at all within a family, mildly within an order, steeply across classes, phyla or kingdoms.",
            ("UniqWeight.", "Some stretches of DNA (for example ribosomal or chloroplast genes) are shared by many different "
                            "organisms, so a hit there says little about where the read came from. When a uniqueness index is "
                            "available (it is found automatically next to the LAST database), each hit's score is multiplied by "
                            "the {{uniqweight|uniqueness}} of the stretch of the reference it touches: 1 for a unique stretch, "
                            "lower when many different groups of organisms share it. Without an index, UniqWeight is switched "
                            "off, with a warning."),
            ("Regional prior.", "Only if you supplied a regional plausibility table. A hit to a taxon that the table supports "
                                "gets a gentle upward nudge, scaled by the prior weight (0.5 by default); a taxon marked "
                                "implausible is never boosted. Matching stops at genus rank, so a record for a whole family does "
                                "not boost every species in it. The {{regional_prior|prior}} nudges scores; it does not forbid "
                                "or allow any taxon outright.")]),
        _step(5, "Posterior and the walk down the tree (the LCA step)", [
            "Fillet adds the scores of all kept hits up the tree, so each group's total includes everything beneath it. A "
            "group's {{posterior|posterior}} is its share of the read's total score. Starting at the top of the tree, Fillet "
            "steps down into the best-supported child group only if (1) that group holds enough of the evidence (about 0.78 "
            "for a species, 0.72 for a genus, 0.66 for a family, 0.85 for an order, 0.90 for a superorder, 0.65 for other "
            "ranks) and (2) it leads the runner-up by at least 0.10. If a read's candidates come from many distantly related "
            "groups, the bar is raised a little.",
            "When the evidence cannot separate close candidates, the walk stops above them: the read is assigned to the "
            "deepest group the evidence supports, which for a near-tie between sister species is their shared parent, their "
            "{{lca|lowest common ancestor}}. When candidates in unrelated branches tie, the call may not go below their common "
            "ancestor."]),
        _step(6, "Second look for shaky reads (EM)", [
            "The first pass treats each read on its own. Fillet then totals the first-pass answers over the whole sample (each "
            "read adds its posterior to its taxon and half of it to the groups above, up to genus rank). Reads whose first "
            "answer had a posterior below 0.80, or whose candidates lay in unrelated branches ('conflicted' reads), are scored "
            "again with a small bonus for taxa that other reads in the same sample already support; the bonus grows only "
            "slowly with the support. This is one round of {{em|EM}} (expectation-maximisation), the default. Reads that were "
            "confident the first time are not touched, and reads whose answer changes are marked 'em_refined'."]),
        _step(7, "Safety lifts for each read", [
            "Three checks can make a call less specific. (a) Entropy pull-up: when a read's evidence is spread over many "
            "sibling taxa ({{entropy|entropy}} above 1.8 bits at species rank, 2.2 at genus, 3.0 at family, 3.5 at order) the "
            "call is raised to the parent rank. (b) Outside-best-hit lift: if the best hit that lies outside the chosen group "
            "scores at least as well as the best hit inside it plus a small margin (5 bitscore points), the call is raised to "
            "the common ancestor of the two. (c) A call that would end at the very top of the tree (root or domain level) "
            "is reported as unclassified instead. A few further optional lifts (a sample-coherence lift, a placeholder-name "
            "lift, a containment guard and a short-read ceiling) exist but are off in the default settings."]),
        _step(8, "Count the reads per taxon and measure the evidence", [
            "Every read now has one final call. For each taxon Fillet counts the reads assigned directly to it and those "
            "assigned to groups beneath it, and measures the evidence behind them: where they land on the reference (breadth, "
            "evenness, stacking), their average posterior and entropy, damage at the read ends, identity, and the share "
            "found in blank controls."]),
        _step(9, "Taxon-level checks", [
            "The taxa are then checked as a whole. With the default settings:",
            ("Stacking check.", "A plant, animal, fungus or other eukaryote is removed when 93% or more of its reads sit on a "
                                "single spot and its reads cover fewer than 3 distinct 50-letter windows per reference (this "
                                "needs at least 3 reads). This is the fingerprint of a false positive built from one shared "
                                "gene. A milder rule demotes rather than deletes: a taxon whose reads cover on average fewer "
                                "than 1.2 windows per reference has its direct reads counted at its parent instead."),
            ("Composite evidence gate.", "Each taxon gets a composite evidence score from 0 to 1 built from the posterior, how "
                                         "evenly the reads spread, anti-stacking measures, breadth, damage and the read count. "
                                         "A taxon is removed when its score (the original version) is below 0.20 or, for "
                                         "groups above genus rank only, when a second version of the score is below 0.50 (0.35 "
                                         "when it is the last surviving taxon of its lineage). Species and genus are judged by "
                                         "the first score only. A removal that would leave reads with no surviving ancestor is "
                                         "cancelled."),
            ("Minimum reads.", "A taxon with only 1 to 4 reads assigned directly to it is not reported (at least 5 are "
                               "needed)."),
            ("Blank controls", "work differently from the checks above: by default they do not delete a taxon by themselves. "
                               "A taxon's share in the {{blank|blank}} feeds the Blank ctrl spoke and A, raises a warning flag, "
                               "and flags the taxon (evidence tier 6; tier 0 in files made with the older schemes) when more "
                               "than half of its weighted reads come from blanks (or it is at least 3 times as common per read "
                               "in the blanks, with at least 3 blank reads).")]),
        _step(10, "Roll-up", [
            "The reads of a removed taxon are not thrown away. Each is handed to the nearest ancestor that survived (a "
            "species' reads go to its genus, then its family, and so on), and ancestors left with no reads of their own and "
            "no surviving descendants are tidied away. Filtering therefore makes calls less specific rather than silently "
            "losing reads; the final per-read classification table uses these {{rollup|rolled-up}} calls."]),
        _step(11, "Evidence tier and spider chart", [
            "Finally each remaining taxon gets its evidence tier (Part 3) and its spider chart (Part 1). The scores C and A "
            "are calculated from the finished table for display. They do not decide what is kept or removed: no filter "
            "reads them."]),
    ]


def _together() -> List[Block]:
    return [
        ("lead", "Each measure is one line of evidence; together they build a case for the call. A single green spoke is one "
                 "line of evidence, not the whole story; the strongest case comes from C, A, plausibility and the blanks "
                 "agreeing."),
        ("sub", "The strongest case"),
        ("p", "If C is good (green or yellow-green, with Coverage measured), A is good (damage seen in a damaged library, and "
              "the taxon rare in the blanks), the taxon is ecologically or fossil plausible for the region and age, and it is "
              "not found in the blanks, that is strong evidence that the call is real. These lines fail in different ways: "
              "C catches pile-ups and ambiguous reads, A catches modern contaminants, the eco badge catches species that do "
              "not belong in the place or period, and the blank catches laboratory contamination. When all of them agree, "
              "it is very unlikely that all of them are wrong together."),
        ("sub", "When the pattern is broken"),
        ("p", "A deviation does not mean the call is wrong. It means the call deserves a closer look, case by case, before you "
              "rely on it:"),
        ("li", ["Low C: the identification at this rank is uncertain. Look at Coverage, Posterior and Reads to see which "
                "is weak, and consider trusting only the genus or family.",
                "No damage in a library that is damaged (the Damage tick or 'below library damage'): the taxon may include "
                "modern DNA. Check the read count first, because few reads make damage hard to see; and remember that "
                "modern or UDG-treated libraries show no damage at all, so a missing Damage value is then expected.",
                "The taxon also appears in the blanks (low Blank ctrl): it may be a laboratory contaminant. Compare the "
                "blank read count and the per-read ratio, and whether the same taxon shows up across blanks and samples.",
                "Implausible for the region or age (amber eco badge): look closer. Introduced or extinct-elsewhere taxa can "
                "still be authentic, and 'not checked' or 'no record' says nothing against a taxon.",
                "N/A is not a low score: it means the measurement could not be made, so that line of evidence is simply "
                "missing."]),
        ("sub", "Practical next steps"),
        ("li", ["Open the coverage plot (Coverage panel): genuine DNA is spread along the reference; a false positive is "
                "typically one sharp peak.",
                "Look at the alignment evidence: right-click the taxon and choose Inspect reads to see individual reads, "
                "their alignments and their other hits.",
                "Look at the other hits and the neighbours in the tree: sister species or a close relative that shares the "
                "reads often explains a weak Posterior; the call may only be safe at genus or family level.",
                "Check the read-fate ledger to see where reads ended up, and the Damage panel for the damage curve.",
                "Compare with other samples and blanks from the same run, and with what you know about the site."]),
    ]


def _more() -> List[Block]:
    return [
        ("p", "Click any spoke name above, or a spoke on the chart, for its own explanation with this taxon's numbers. The "
              "Glossary button explains every underlined word. The manual describes the algorithm in section 8 and the chart "
              "in section 11.3."),
    ]


def overview_sections(tier_scheme: Optional[str] = None) -> List[Section]:
    """All sections of the overview, in order. ``tier_scheme`` selects the wording of Part 3 (see tier_explanation_text)."""
    return [
        ("intro", "What RELIC means", _intro()),
        ("chart", "Part 1. The spider chart", _chart()),
        ("pipeline", "Part 2. How RELIC-LCA turns alignments into calls", _pipeline()),
        ("tiers", "Part 3. Evidence tiers", [("tiers",)]),
        ("together", "Part 4. Reading the evidence together", _together()),
        ("more", "Where to go next", _more()),
    ]


# ── rendering to HTML ────────────────────────────────────────────────────────────────────────────────────────────

_BG = "#131a28"
_FG = "#e6edf3"
_DIM = "#9bb0c2"
_TITLE = "#7fb4e0"
_MARK = re.compile(r"\{\{(@?[A-Za-z_ ]+)\|([^{}]+)\}\}")
_LINK_STYLE = 'style="color:#8cc4f0;"'


def markup_to_html(text: str, seen: Optional[set] = None, linkify: bool = True) -> str:
    """Escape ``text``, turn ``{{id|text}}`` / ``{{@Key|text}}`` into links and auto-link other glossary words (first
    occurrence per ``seen``)."""
    seen = seen if seen is not None else set()
    out: List[str] = []
    pos = 0
    for mo in _MARK.finditer(text):
        out.append(_plain_part(text[pos:mo.start()], seen, linkify))
        key, label = mo.group(1), html.escape(mo.group(2))
        if key.startswith("@"):
            out.append(f'<a href="spoke:{key[1:]}" {_LINK_STYLE}>{label}</a>')
        else:
            if key not in GLOSSARY:
                raise KeyError(f"unknown glossary id in overview markup: {key}")
            if key in seen:            # already linked earlier in this section: link each term once
                out.append(label)
            else:
                seen.add(key)
                out.append(f'<a href="gloss:{key}" {_LINK_STYLE}>{label}</a>')
        pos = mo.end()
    out.append(_plain_part(text[pos:], seen, linkify))
    return "".join(out)


def _plain_part(s: str, seen: set, linkify: bool) -> str:
    esc = html.escape(s)
    return linkify_html(esc, seen) if linkify else esc


def strip_markup(text: str) -> str:
    """The text with the link markup removed (plain, unescaped)."""
    return _MARK.sub(lambda m: m.group(2), text)


def _para_text(para) -> str:
    """A step paragraph is a string or a (bold lead-in, text) pair; the plain text of either."""
    return para if isinstance(para, str) else f"{para[0]} {para[1]}"


def _para_html(para, seen: set, linkify: bool) -> str:
    if isinstance(para, str):
        return markup_to_html(para, seen, linkify)
    return f"<b>{html.escape(para[0])}</b> " + markup_to_html(para[1], seen, linkify)


def _p(htm: str, size: float = 10.0, extra: str = "") -> str:
    return f'<p style="margin:5px 0; color:{_FG}; font-size:{size}pt; {extra}">{htm}</p>'


def _flow_html() -> str:
    rows: List[str] = []
    for i, (t, s) in enumerate(FLOW_STEPS):
        rows.append(f'<tr><td bgcolor="#1d3550" style="padding:6px 10px;"><span style="color:#ffffff; font-weight:bold; '
                    f'font-size:10pt;">{html.escape(t)}</span><br><span style="color:{_DIM}; font-size:9pt;">'
                    f'{html.escape(s)}</span></td></tr>')
        if i < len(FLOW_STEPS) - 1:
            rows.append(f'<tr><td align="center" style="color:{_TITLE}; font-size:11pt;">&#9660;</td></tr>')
    return ('<table width="92%" align="center" cellspacing="0" cellpadding="0" style="margin:8px 0;">' + "".join(rows)
            + "</table>")


def section_html(sec: Section, tier_scheme: Optional[str] = None, linkify: bool = True) -> str:
    anchor, title, blocks = sec
    seen: set = set()
    out: List[str] = [f'<a name="{anchor}"></a><h2 style="color:{_TITLE}; font-size:13pt; margin-top:20px; margin-bottom:4px;">'
                      f'{html.escape(title)}</h2>']
    for b in blocks:
        kind = b[0]
        if kind == "lead":
            out.append(f'<table width="100%" cellspacing="0" cellpadding="8" style="margin:6px 0;"><tr><td bgcolor="#183049" '
                       f'style="color:#ffffff; font-size:11pt; font-weight:bold;">{markup_to_html(b[1], seen, linkify)}</td></tr></table>')
        elif kind == "p":
            out.append(_p(markup_to_html(b[1], seen, linkify)))
        elif kind == "sub":
            out.append(f'<h3 style="color:#a9c9e4; font-size:11pt; margin-top:14px; margin-bottom:2px;">{html.escape(b[1])}</h3>')
        elif kind == "li":
            items = "".join(f'<li style="margin:3px 0;">{markup_to_html(x, seen, linkify)}</li>' for x in b[1])
            out.append(f'<ul style="color:{_FG}; font-size:10pt; margin-top:4px; margin-bottom:4px;">{items}</ul>')
        elif kind == "spoke":
            key, text = b[1], b[2]
            label = {"C": "C (classification quality)", "A": "A (authenticity)", "eco": "Eco badge", "tier": "Evidence tier"}.get(key, key)
            # the spoke's own name is already a link here: do not also auto-link it to its glossary entry in this paragraph
            own = find_term(key)
            before = set(seen)
            local = before | ({own} if own else set())
            htm = markup_to_html(text, local, linkify)
            seen |= local - ({own} if own and own not in before else set())
            out.append(_p(f'<a href="spoke:{key}" style="color:#8cc4f0; font-weight:bold;">{html.escape(label)}</a>. ' + htm))
        elif kind == "step":
            n, st, paras = b[1], b[2], b[3]
            body = "".join(_p(_para_html(x, seen, linkify), 10.0, "margin-left:4px;") for x in paras)
            out.append(f'<h3 style="color:#ffffff; font-size:11pt; margin-top:14px; margin-bottom:2px;">'
                       f'<span style="color:{_TITLE};">Step {n}.</span> {html.escape(st)}</h3>{body}')
        elif kind == "flow":
            out.append(_p("The whole process at a glance:", 10.0, f"color:{_DIM};") + _flow_html())
        elif kind == "tiers":
            for para in tier_explanation_text(tier_scheme):
                if re.match(r"^\d\. ", para):
                    out.append(_p(markup_to_html(para, seen, linkify), 10.0, "margin-left:16px;"))
                else:
                    out.append(_p(markup_to_html(para, seen, linkify)))
        else:  # pragma: no cover
            raise ValueError(f"unknown overview block kind: {kind}")
    return "".join(out)


def toc_html(sections: Iterable[Section]) -> str:
    links = " &nbsp;|&nbsp; ".join(f'<a href="#{a}" style="color:#8cc4f0;">{html.escape(t)}</a>' for a, t, _ in sections)
    return f'<p style="color:{_DIM}; font-size:9pt; margin:2px 0 6px 0;">Jump to: {links}</p>'


def overview_html(tier_scheme: Optional[str] = None, linkify: bool = True) -> str:
    """The whole overview as rich text (no <html> wrapper; the window sets the background)."""
    secs = overview_sections(tier_scheme)
    return toc_html(secs) + "".join(section_html(s, tier_scheme, linkify) for s in secs)


def overview_plain_text(tier_scheme: Optional[str] = None) -> str:
    """The whole overview as plain text (markup removed), for tests and for pasting into documents."""
    out: List[str] = []
    for anchor, title, blocks in overview_sections(tier_scheme):
        out += ["", title.upper(), ""]
        for b in blocks:
            k = b[0]
            if k in ("lead", "p"):
                out.append(strip_markup(b[1]))
            elif k == "sub":
                out.append(b[1] + ":")
            elif k == "li":
                out += ["  - " + strip_markup(x) for x in b[1]]
            elif k == "spoke":
                out.append(f"{b[1]}: " + strip_markup(b[2]))
            elif k == "step":
                out.append(f"Step {b[1]}. {b[2]}")
                out += ["  " + strip_markup(_para_text(x)) for x in b[3]]
            elif k == "flow":
                out.append(flow_diagram_text())
            elif k == "tiers":
                out += [strip_markup(x) for x in tier_explanation_text(tier_scheme)]
            out.append("")
    return "\n".join(out).strip() + "\n"


def used_glossary_ids(tier_scheme: Optional[str] = None) -> List[str]:
    """Glossary ids linked (explicitly or automatically) anywhere in the overview, for tests."""
    h = overview_html(tier_scheme)
    return sorted(set(re.findall(r'href="gloss:([a-z_]+)"', h)))


def used_popup_keys(tier_scheme: Optional[str] = None) -> List[str]:
    h = overview_html(tier_scheme)
    return sorted(set(re.findall(r'href="spoke:([A-Za-z ]+)"', h)))
