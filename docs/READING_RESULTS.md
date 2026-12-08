# Reading your results

This page is the one place that explains how to read a Fillet result: which files to open first, what the evidence
tier symbols mean, what the badges beside each taxon say, and how to read the spider chart. Other pages link here instead
of repeating it. The deep technical detail is in [FILLET_MANUAL.md section 9](../FILLET_MANUAL.md#9-stage-5--authenticity-assessment-and-tiering).

## 1. Files to open first

After a run, open `00_README.txt` in the output folder (one screen). Then:

- **Per taxon:** `Analyses/<sample>/<sample>.taxon_summary.tsv`
- **Per read:** `Analyses/<sample>/<sample>.FINAL_read_classifications.tsv`
- **To browse:** `fillet gui Libraries/<sample>.fillet`
- **One-page overview of every taxon:** `Analyses/<sample>/<sample>_auth_overview.pdf`

The full list is in [OUTPUT_STRUCTURE.md](OUTPUT_STRUCTURE.md).

## 2. The evidence tier (T1 to T6)

Every taxon gets a tier. A tier is a yes/no tally of independent lines of evidence, one for each spoke of the spider chart
(Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness and, at species rank and below, Identity) plus ecological
plausibility. A line that cannot be assessed for a taxon (for example, no blank control was run) is left out; it is never
held against the taxon. The tier is for display and for choosing what to look at first. Nothing in the classification reads it.

| Tier | Symbol | Plain meaning (GUI) | Heatmap and MetaMerge label | Rule (scheme `c6`) |
|---|---|---|---|---|
| T1 | gold hexagon | strongly supported | Very high confidence | Every assessable line met, with at least five assessable |
| T2 | silver pentagon | very likely present | High confidence | At least three lines met; nothing unmet except possibly a moderate Coverage shortfall. Also the ceiling for an undamaged or UDG-treated library |
| T3 | sky blue square | likely present | Supported | At most two lines unmet, at least two met. Also the ceiling when damage is inconclusive |
| T4 | purple diamond | potentially present | Tentative | At least one line met. Also the cap when damage is clearly below the library's |
| T5 | grey triangle | possibly present (interpret cautiously) | Weak support | No line met: detected, nothing else |
| T6 | red X | flagged | Blank-associated | Marked as a contaminant, blank fraction above 0.5, or a high blank rate ratio |

Every shape has a black outline. The GUI, PDF and SVG exports and the figures all draw the symbols from one module, so they
always match. Damage can lower a tier but never raise it. A stacking warning (reads piled on one spot of the reference)
never gives T1.

**What T1 does and does not mean.**

- T1 means every line of evidence that could be checked agrees. It is strong support, not a guarantee.
- A call to a near-identical sister species can meet every line, so a T1 taxon can still be the wrong species. Check the
  reference it matched and the ecological badge.
- In an undamaged or UDG-treated library no taxon reaches T1, because damage cannot be used as evidence; T2 is the ceiling.
- In the simulated benchmark, T1 held about a third of the taxa and half of the direct reads, with, before the T1 guard, 3 false positives in 463
  T1 taxa (0 of 459 with the guard). Lower tiers are not false-positive-free either.
- The thresholds were calibrated on simulated libraries and are provisional until validated on real data.
- The T1 guard (on by default) caps a species-level T1 at T2 ("capped at T2: ...") when the regional table has only genus-level
  evidence for it, or when a much more abundant same-family sister (20 times the reads) has clearly longer fragments (7 nt or more),
  the signature of a rare relative standing in for an abundant one. It changes the tier only, never the reads. It was chosen after the
  fact on the simulated benchmark. Turn it off with `--no-t1-guard`, `c6_t1_guard = false` or on the wizard's Advanced page.

Files made by older versions keep the scheme they were made with (`c5` or `legacy`); the GUI quotes each file's own scheme.
Benchmark precision tables and the older schemes are in the manual (section 9.3 and its appendices).

A separate three-level `confidence_tier` (HIGH, MEDIUM, LOW) summarises the raw read evidence (read count, stacking,
window breadth). It is independent of T1 to T6.

## 3. Badges around each node

The tree draws small badges around the rim of each node, never over its centre, at a fixed screen size. There are four
families, placed clockwise from the upper right (tier, review, context, caveat):

| Family | Badge | Meaning |
|---|---|---|
| 1 Evidence tier | symbols in section 2 | The taxon's tier |
| 2 Your review | green check, grey `?`, red cross, violet C | Your own right-click mark (reviewed, uncertain, rejected, contaminant). A viewer note only, except that a contaminant mark shows the taxon as T6 (your mark) in the viewer and its exports; the computed tier stays in the file and comes back when you remove the mark |
| 3 Ecological context | teal disc with grid lines | On the regional species list |
| 3 Ecological context | teal disc with a bone | A fossil or palaeo record supports the taxon |
| 3 Ecological context | hollow orange ring with `!` | Flagged by an implausibility gate or an organelle gap (see the Plausibility Audit tab) |
| 4 Read caveats | amber disc with a wave | Many direct reads are conflicted between clades (50% or more): cross-species risk |
| 4 Read caveats | amber half-filled disc | A deconvolved node |
| 4 Read caveats | split disc with a wave | Both conflicted and deconvolved |

Display > Node badges switches each family on or off and sets the badge size and the level of detail. The Legend dock lists
every badge with the number of nodes in the open file.

## 4. The spider chart

Each taxon has a seven-spoke chart. A spoke is a filled wedge, shaded red to green by its own value.

| Spoke | What it shows |
|---|---|
| Damage | Excess terminal C to T and G to A above the interior background. Green at 5% excess or more. Red means no detectable deamination, which is expected for modern or UDG-treated libraries and does not by itself make a call wrong |
| Coverage | How evenly reads cover the best reference compared with random placement, and the largest unexplained gap. Shallow but even coverage scores well |
| Posterior | Mean posterior after refinement, rescaled so 0.80 is 0 and 1.00 is 1 |
| Reads | Reads assigned to the taxon and its descendants, on a log scale |
| Blank ctrl | How strongly the taxon is depleted in blank controls relative to the sample. Not applicable without a blank |
| Robustness | Low read-level ambiguity and unique, non-conserved loci: could another taxon explain the same evidence? |
| Identity | Percent identity after discounting terminal deamination mismatches. Low values suggest an unsampled relative, so the call may be right only at a higher rank |

A grey, not-applicable spoke means "not measurable here", never "good" or "bad", and is left out of the scores.

The header carries two scores:

- **C (classification quality):** is this the right organism at this rank? A weighted geometric mean of Coverage, Reads,
  Posterior and Robustness. One weak spoke visibly lowers it.
- **A (authenticity):** does it look ancient and endogenous rather than a contaminant? Built from the taxon's own damage and,
  when the run has blanks, its depletion in the blanks. A dash means nothing could be judged.

C and A are evidence strengths, not probabilities. False positives made of reads from a close relative can still score
well, so read C and A together with the tier, the ecological badge and the blank result. A real ancient taxon typically
shows a "wing" shape: high Damage, Coverage and Identity, moderate Reads and Posterior. Click the word RELIC in the chart
header for a plain-language overview.

## 5. A worked example

Suppose the tree shows a bear species with a gold hexagon, a teal disc with grid lines and no amber badge. That tells you:
every evidence line that could be assessed was met (T1), the species is on your regional list, and its reads are not
split between clades. Open the Damage and Coverage panels to see the terminal C to T smile and reads spread along the
mitogenome. If instead you see a grey triangle with an amber wave, treat the call as a lead to check, not a finding.

## 6. Drawing the tiers on charts

- `fillet plot --type evidence-heatmap` and Analysis > Quick chart > Evidence heatmap draw taxa by samples with each cell's
  tier symbol (see [GETTING_STARTED.md](GETTING_STARTED.md), section 14).
- The Tier symbols toggle above the Analysis chart options overlays the symbols on the Heatmap, Bubble, Bar and Damage vs
  Reads / Breadth charts (off by default).
