# Benchmark results

> **Described in the [Fillet preprint (bioRxiv, 2026)](https://www.biorxiv.org/content/10.64898/2026.12.09.771494v1).** If a number here differs from the preprint, the preprint is right.

This page holds the fuller write-up behind the short summary in the [README](../README.md#how-well-does-it-work). It states
what was tested, what was found and, just as important, what has not been tested yet.

## Summary

| Question | Result |
|---|---|
| How many reads did Fillet classify? | 85.8% of unique reads (fourteen simulated libraries) |
| How many to genus rank or better? | 67.6% of unique reads |
| How many calls were on a wrong branch? | 0.19% of classified reads |
| Taxonomic accuracy over all unique reads | TAS-FN 0.783, pooled (TAS 0.913 over classified reads) |
| Evidence tiers | 1,242 taxon calls, 7 false positives, all sister-genus calls within the correct family |

Terms used here:

- **Lineage recall**: the share of a read's true lineage (root to true species) that the call recovered. A call at the
  correct genus recovers most of the lineage even though it stops short of the species.
- **Lineage divergence**: the share of the lineage named by the call that lies on a wrong branch.
- **TAS** (Taxonomic Accuracy Score): recall minus divergence for each read, averaged over the reads a method classified.
  **TAS-FN** is the same average over all unique input reads, so reads a method never classifies count as zero. Higher is
  better for both, up to 1.
- **Wrong-branch rate** (also called false discoveries): the percentage of classified reads whose call lies on a branch
  that splits from the true lineage at family rank or higher. A call to a wrong species within the correct genus is graded
  as near-correct and is not counted here.

## How the simulated libraries were built

Ground truth came from gargammel: one source taxon per read pair, fragment lengths log-normal (20 to 150 bp, mode about
40 bp), deamination added under the Briggs-Johnson model for double-stranded libraries, standard Illumina adapters and
2 x 75 bp reads. The fourteen libraries are Patagonia, Ontario, Western Europe, New Zealand, East Africa, Marine and
Australia, plus seven Yukon libraries (one ground-squirrel source with and without added bacteria, further eukaryotes and
damage, plus a variable-length library). Together they hold 15.4 million read pairs (12.7 million unique input reads)
from 543 library-taxon entries, with unsimulated control taxa added as negative controls. No single-stranded library
chemistry, UDG treatment or blank controls were simulated. Classifier defaults and evidence-tier thresholds were
calibrated on nine of the libraries. New Zealand and East Africa were scored after the defaults were fixed; Marine and
Australia were scored after the classifier and the tier rules were frozen.

Every method was scored against the true original input of each library with the same scorer, so no method can look better
by quietly discarding hard reads.

## Library sets behind each comparison

| Comparison | Libraries | Read pairs |
|---|---|---|
| Fillet alone | All fourteen simulated libraries | 15.4 million |
| Like-for-like with megablast and BLASTn | Patagonia, Yukon_up, Yukon_up_bac, Yukon_up_bac_damage | 4.55 million |
| Archived pipelines (Eager+Kraken2, MALT, aMeta, older BLASTn run) | Six Yukon libraries: Yukon_up, Yukon_up_damage, Yukon_up_bac, Yukon_up_bac_damage, Yukon_up_bac_euk, Yukon_up_bac_euk_damage | 6.9 million |
| Fillet against the BLASTn run of this study on Yukon | Four Yukon libraries: Yukon_up, Yukon_up_bac, Yukon_up_bac_damage, Yukon_up_bac_euk | 4.6 million |

BLASTn (nt 2026-06-11) was run on Patagonia, Yukon_up, Yukon_up_bac, Yukon_up_bac_damage and Yukon_up_bac_euk; megablast on
Patagonia, Yukon_up, Yukon_up_bac, Yukon_up_bac_damage and Yukon_varlen. The archived pipelines come from an earlier study
of coprolite data and exist for the Yukon libraries only. Fillet used nt 2026-07-20.

## Accuracy against the comparators

On the four like-for-like libraries (Patagonia plus three Yukon libraries):

| Method | TAS-FN | Wrong-branch rate | Genus or better (unique input) |
|---|---|---|---|
| **Fillet** | **0.825** | **0.025%** | **77.2%** |
| megablast + MEGAN | 0.707 | 0.270% | 64.4% |
| BLASTn + MEGAN | 0.094 | 0.310% | 1.5% |

On the six pooled Yukon libraries (archived pipelines, rescored with the same rules):

| Method | TAS-FN | Wrong-branch rate | Genus or better (unique input) |
|---|---|---|---|
| **Fillet** | **0.850** | **0.030%** | **76.7%** |
| aMeta with KrakenUniq | 0.634 | 31.9% | 41.9% |
| aMeta with MALT | 0.483 | 7.7% | 23.1% |
| MALT | 0.161 | 0.29% | 9.5% |
| Eager+Kraken2 | 0.155 | 8.2% | 11.7% |
| BLASTn + MEGAN (archived run, nt 2024-04-09) | 0.078 | 0.042% | 2.8% |

How to read these tables:

- On the Yukon libraries BLASTn is about as precise as Fillet (0.029% to 0.042% wrong-branch against Fillet's 0.010% to
  0.030%), but on the four like-for-like libraries its wrong-branch rate (0.310%) is higher than megablast's (0.270%) and
  about twelve times Fillet's. It recovers about a tenth as much of the true lineage, because it classifies few reads. Its pipeline maps reads to an organelle panel first, so bacteria are
  out of scope by construction, which accounts for much of the gap on libraries that contain bacteria (bacteria are 48% of
  the pooled Yukon input).
- The calls megablast did make were as accurate as Fillet's (TAS over classified reads 0.924 against 0.921); its deficit
  lies in the reads it left unclassified and in its wrong-branch rate.
- On non-bacterial reads alone, which every tool could classify, Fillet's lead is smaller (TAS-FN 0.776 against 0.718 for
  MALT and 0.707 for aMeta with KrakenUniq in the six-library set), and Eager+Kraken2 resolved more of those reads to genus
  or better (52.2% against Fillet's 41.2%). On two single-taxon, duplicate-dominated Yukon libraries Eager+Kraken2 scored
  higher than Fillet.
- These are raw read assignments. aMeta and HOLI are designed to be filtered by their own authentication scores, a step
  this scoring does not mimic, and the archived Kraken2 and MALT runs used organelle-only databases, so the numbers
  describe those configurations rather than each tool at its best.
- HOLI outputs existed only as per-taxon counts, so it is reported as a range, not a point, in the figure.

![Dot plot comparing Fillet with megablast plus MEGAN, BLASTn plus MEGAN and archived pipelines on three measures: accuracy over all reads (TAS-FN), wrong-branch calls as a percentage of classified reads, and percentage of reads classified to genus or better.](assets/benchmark/benchmark_comparators.png)

_Figure 1. Fillet compared with the other methods on the same simulated reads. Filled symbols are all reads, open symbols
are non-bacterial reads only, joined by a grey line. The blocks are Fillet over all fourteen libraries, the like-for-like set
(four libraries, 4.55 million read pairs), the pooled Yukon libraries (six libraries, 6.9 million read pairs, with a
four-library Fillet row matching the BLASTn run) and the archived pipelines on the six Yukon libraries. The megablast row for
the four Yukon libraries has not been run yet (marked pending in the figure)._

![Four panels of per-read accuracy by method: lineage recall against lineage divergence, share of unique reads classified, mean recall, and wrong taxa among taxa with at least a minimum number of reads.](assets/benchmark/benchmark_accuracy.png)

_Figure 2. Accuracy per unique input read. Fillet is pooled over all fourteen libraries; each other method is shown only
for the libraries it was run on (megablast four, BLASTn five, archived pipelines six). Panel d counts wrong taxa among
taxa supported by at least N reads, applying the same floor to every method; Fillet's shipped output floor is five reads
per taxon, and the comparators have no such floor, so a small floor shows how their raw output would look to a user who
filters it by hand._

## Evidence tiers

Every reported taxon carries an evidence tier from T1 (strongest) to T6 (flagged as likely contaminant); see
[READING_RESULTS.md](READING_RESULTS.md). Over the fourteen libraries, 1,242 taxon calls had scored reads (a taxon found in
several libraries counts once per library).

| Tier | Taxa, benchmark run | False positives | Taxa, with the T1 guard (v1.1.0) | False positives |
|---|---|---|---|---|
| T1 | 463 | 3 | 459 | 0 |
| T2 | 223 | 0 | 227 | 3 |
| T3 | 551 | 4 | 551 | 4 |
| T4 | 5 | 0 | 5 | 0 |
| T5, T6 | 0 | 0 | 0 | 0 |

- Seven of 1,242 taxa were false positives (four species-rank and three genus-rank). All seven are calls to a sister genus
  within the correct family, for example *Elephas* called for the African elephant (*Loxodonta*) or *Emeus* called for the
  little bush moa (*Anomalopteryx*). None is more distant than the true family.
- All seven fall in the five libraries not used to calibrate the tier rules: 7 of 548 taxa there, against 0 of 694 in the
  nine calibration libraries.
- **The T1 guard** (introduced in version 1.1.0) moves a species from T1 to T2 when its only regional support is at genus
  level, or when a same-family sister has at least 20 times its reads and a median fragment length at least 7 nt longer.
  Both are checks for the nearest relative standing in for the true source. The thresholds were **fitted after the
  benchmark, on the same libraries**, so the with-guard results show what the rule achieves on the data it was tuned on,
  not an out-of-sample result. The guard sorted the same calls more cleanly (T1 plus T2 is 686 taxa with 3 false positives
  either way) and discarded none.
- T1 means strongly supported, not proven: no evidence line within a read can separate a species from its abundant sister.

![Bar charts of taxa per evidence tier in three panels (nine calibration libraries, five other libraries, all fourteen), each tier shown before and after the T1 guard, with false-positive counts written beside each bar.](assets/benchmark/benchmark_tier_precision.png)

_Figure 3. Observed precision per evidence tier. Pale bars are the benchmark run before the T1 guard; solid bars are the
same data with the guard (Fillet 1.1.0). Panels: the nine calibration libraries, the five libraries outside that set, and
all fourteen libraries (1,242 taxa). A taxon is a false positive when more of its reads are wrong than correct._

## Cost

| Setting | Wall time | CPU time | Peak memory |
|---|---|---|---|
| Fillet, seven Yukon libraries sharing one database build | 10.6 h per library (74.2 h in total) | about 72 CPU-hours per library (507 in total) | about 0.5 TiB |
| Fillet, one library with its own build (Patagonia) | 51.5 h | about 491 CPU-hours | about 0.5 TiB |
| Fillet, single-library batches (other regions) | 46 to 57 h | about 440 to 490 CPU-hours | about 0.5 TiB |
| megablast + MEGAN, per library | 1.5 to 28.8 h (Yukon); 25.2 h (Patagonia) | 2.6 to 72.5 CPU-hours | 915 to 1,053 GiB |
| BLASTn + MEGAN, per library | 7.6 to 128.5 h (Yukon); 107.3 h (Patagonia) | 99.7 to 1,603 CPU-hours | 944 to 1,021 GiB |

Fillet builds its database once per batch and shares it, so cost per library falls as more libraries share a build. On
Patagonia (one library), Fillet's total cost, build included, is higher than megablast and lower than BLASTn. **No claim is made
that Fillet is cheaper than megablast, or faster than k-mer classifiers**: no timings exist for the archived pipelines.
Every method, Fillet and BLAST alike, was capped at 48 threads on the 128-core host (Fillet `--threads 48`, BLAST
`-num_threads 48`), so no method had more of the machine than another. Timings are indicative (one run each on a shared
host; memory is summed resident set size, an upper bound) and were
recorded with settings close to, but not identical with, the whole-read settings used for the accuracy results. See the
[Resources table](INSTALLATION.md#resources) for set-up sizes.

![Bar charts of wall time, CPU time and peak memory for Fillet batches, megablast and BLASTn on the same datasets, with the Fillet shared database build shown hatched.](assets/benchmark/benchmark_resources.png)

_Figure 4. Computational cost. Wall time (a), CPU time (b) and peak memory (c). Fillet bars are batch totals: solid for the
library runs, hatched for the single database build the batch shares. The seven-library Yukon batch costs 10.6 h and 72
CPU-hours per library, whereas a one-library batch carries the whole build. megablast and BLASTn bars are single finished
datasets (Patagonia and Yukon libraries). All methods were capped at 48 threads. The SEA-390 run is pending._

## An example result

![Heatmap of reads assigned directly to each simulated Yukon taxon across seven libraries as bacteria, eukaryotes and ancient-DNA damage are added, with the evidence tier of each cell drawn in its corner.](assets/benchmark/benchmark_example_heatmap.png)

_Figure 5. A simulated Yukon community recovered by Fillet as taxa are added. Columns run from the focal ground squirrel
alone to bacteria plus eukaryotes, with and without damage, plus a variable-length library (about 1.15 million read pairs
each). Each cell gives the number of reads assigned directly to the taxon; the corner symbol is its evidence tier (Fillet
1.1.0). Red rows were called but not simulated; some reflect unsettled taxonomy. The spider chart in the key is an
illustration with synthetic values, not a real taxon._

## What these results do not show

- They come from **simulated** ancient metagenomes with read-level truth, not from real samples.
- Nine of the fourteen libraries were used to calibrate the defaults and tier thresholds. The head-to-head comparisons use
  the libraries that were available when the BLAST pipelines were run, which are calibration libraries (all four of the
  like-for-like set and five of the six pooled Yukon libraries).
- Comparators were run on subsets (megablast and BLASTn on four to five libraries, the archived pipelines on six Yukon
  libraries only), each at one setting, and not all on the same database snapshot. There is no comparison yet on the
  out-of-sample libraries (New Zealand, East Africa, Marine, Australia).
- The T1 guard thresholds were fitted after the benchmark on the same libraries.
- There is no result yet on a blinded 390-species community (SEA390).
- Each configuration was run once, so no confidence intervals are given.

## Frozen snapshot of the code

The benchmark runs used a frozen snapshot of the code with the same classification defaults as the release. Version 1.1.0
is not byte-identical to that snapshot (it adds, among other things, the T1 guard); this was checked on one library.

## How to cite

Please cite the [Fillet preprint (bioRxiv, 2026)](https://www.biorxiv.org/content/10.64898/2026.12.09.771494v1) (doi: [10.64898/2026.12.09.771494](https://doi.org/10.64898/2026.12.09.771494)) and the software version you ran. The repository's
[CITATION.cff](../CITATION.cff) gives the software citation (GitHub shows a "Cite this repository" button).

## Data availability

The simulated libraries, truth tables and scored outputs will be deposited in a public archive (Zenodo). The record is
pending; there is no DOI yet.
