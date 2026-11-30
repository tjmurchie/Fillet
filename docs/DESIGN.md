# Fillet design notes

## Core idea

Fillet replaces brittle hard-threshold LCA with a weighted, auditable evidence model. It is not trying to make every read species-level. It is trying to find the deepest stable taxonomic node supported by the read's alignment landscape. Every classification decision is recorded in the output — bitscore fraction, posterior, entropy, LCA path, EM refinement flag, damage scores, and uniqueness weight — so the user can always understand why a call was made at a given rank.

---

## Why not just use MEGAN?

MEGAN's tree GUI is excellent, but its classifier is frustrating for ancient DNA metagenomics: hard parameters create cliff effects, and MEGAN assigns many reads to very broad nodes (Bacteria, root) that RELIC-LCA resolves to genus or family. In benchmarks on simulated ancient DNA (gargammel), Fillet's Taxonomic Accuracy Score (TAS) is 0.896 vs MEGAN's 0.697, with higher recall (0.907 vs 0.782) and lower divergence into wrong-branch calls (0.012 vs 0.085) — see README.md's benchmark table for the full cross-classifier comparison and current methodology (Fillet's row is its own Phase 14 final-gated rerun; the other classifiers' rows are computed by `V0.9-Phase13/Yukon/comparison/taxonomic_accuracy_score.py` — the two are not from the identical source file, see README.md's own footnote for the exact provenance of each).

Fillet keeps the useful interactive tree idea while making the classifier independent, scriptable, and transparent.

---

## Pipeline design principles

**Single-volume LAST databases from KrakenUniq pre-screening.** The full NT LAST database spans ~11.6 TB. A subset database extracted for KrakenUniq-identified taxa is a single volume that fits in RAM, so `lastal` genuinely parallelises across all cores (~30× speedup). The subset DB can be shared across multiple samples with the same KrakenUniq profile.

**MAF output for damage.** LAST's MAF format retains the aligned query sequence (`qseq`) and subject sequence (`sseq`), enabling C→T/G→A damage detection without a BAM/SAM parser. `maf-convert blasttab` discards these, so Fillet defaults to MAF.

**KrakenUniq preference.** KrakenUniq's unique k-mer counting gives far fewer false positives than k-mer presence alone (Kraken2) for ancient DNA. KrakenUniq is preferred; Kraken2 is the fallback.

**Platform-aware poly-G trimming.** 2-colour Illumina platforms (NextSeq, NovaSeq) produce poly-G artefacts in low-complexity regions. Fillet detects 2-colour platforms from the metadata `platform` column or `--platform` flag and automatically adds `--trim_poly_g` to fastp.

**Thread ceiling.** Default threads = 80% of CPU count (⌊nproc × 0.8⌋), leaving ≥20% for other users on shared HPC nodes. Override with `--threads`.

---

## RELIC-LCA classifier algorithm

For each read:

1. Parse all candidate alignment hits from MAF or BLAST tabular format.
2. Apply minimal quality filters: minimum bitscore, minimum identity, minimum query coverage.
3. Score each hit on continuous features:
   - bitscore relative to best hit in this read's landscape
   - genus soft-cap: both TP and sister-FP species within `genus_soft_cap_tbf_fraction` (default 0.80) of genus-best bitscore survive (prevents premature LCA escalation)
   - `max_hits_per_genus=1` (default): taken alone would collapse multi-species genera to the best hit, but at default settings the soft-cap rule above re-admits every other same-genus hit that already survived candidate filtering (a mathematical tautology at its default fraction -- see FILLET_MANUAL.md section 8.5), so no real collapse happens in practice
   - cross-clade graduated penalty (`cross_clade_graduated=True`): ≤family=1.0, ≤order=0.60, ≤class=0.25, ≤phylum=0.08, >phylum=0.02
   - query coverage, percent identity, alignment length (each raised to a default exponent: bitscore 1.0, query coverage 0.85, identity 0.65, alignment length 0.30, read length 0.20)
   - regional/ecological prior weight
   - reference-quality weight
   - uniqueness weight (UniqWeight): down-weights hits to low-complexity/highly-conserved reference windows
4. Estimate taxonomic coherence via Gini index on per-reference alignment stacking.
5. Aggregate hit scores to every ancestor in the NCBI taxonomy via BFS.
6. Descend from root: step into the best child only when it has sufficient posterior support AND sufficient margin over competing children.
7. Stop at the deepest stable node — this is the RELIC-LCA assignment.
8. EM refinement (one pass by default, `em_iterations = 1`): after classifying all reads in a sample, re-score ambiguous reads (posterior below 0.80) using the sample's own taxon support as a prior.

---

## EM refinement

The EM pass treats the sample as a mixture of taxa. After initial classification:
- Reads assigned to a taxon contribute their fractional weight to that taxon's relative abundance.
- In the E-step, each read's posterior across competing taxa is recomputed using the updated abundance estimates as priors.
- In the M-step, the abundance estimates are updated.
- Reads whose assignment changes are marked `em_refined` in the output.

`em_iterations=0` skips EM entirely and streams reads without materialising all in memory — use this for files >1 GB. Downstream per-taxon aggregation (`summarize_assignments()`) uses running-sum accumulators (`cum_post_sum`, `cum_dmg_sum`, `cum_dmg_cnt`, `cum_dmg_max` — O(unique_taxids) memory) rather than per-read lists.

---

## Damage detection

When alignment records contain `qseq` and `sseq` (from LAST MAF):

- `damage_ct_5p`: frequency of C→T at the 5′ terminus (first 3 positions)
- `damage_ga_3p`: frequency of G→A at the 3′ terminus (last 3 positions)
- `damage_score`: `(damage_ct_5p + damage_ga_3p) / 2`
- `terminus_ct`: C→T fraction across all terminal positions
- `terminus_ga`: G→A fraction across all terminal positions

Read-level values stored in `read_assignments.tsv`; aggregated to `mean_damage_score`, `terminus_ct`, `terminus_ga` in `taxon_summary.tsv`. The GUI `DamagePanel` shows a MapDamage-style R-style damage plot (proportion scale, publication-ready).

---

## Authenticity scoring

Each taxon receives a `composite_authenticity` score combining:
- damage evidence
- alignment breadth (Gini of stacking distribution; high Gini = broad real mapping)
- posterior probability
- reference coverage (windows covered vs expected)
- blank fraction (overlap with negative controls)

A `direct_conflicted_fraction` field records the fraction of direct reads with `conflicted_cross_clade` flag — near 1.0 at species/genus level signals cross-species artifact risk. GUI shows an amber `~` badge when ≥50%.

Evidence tiers (T1–T6, strongest evidence of being ancient first) are a yes/no tally of evidence lines and NOT an authenticity verdict (the authenticity read-out is the spider chart's A score); T6 = flagged (tier 0 in files made with the older schemes). The default scheme `c6` (`evidence_tier.py`, the `[authenticity]` configuration keys) renormalises over the lines that are ASSESSABLE for the taxon and mirrors the spokes: Damage, Coverage (a stacking warning makes it unmet), Posterior, Reads, Blank ctrl when the run has one, Robustness, Identity (species rank only) and ecological plausibility (the pollen/fossil/regional support bonus stays on this line; unmet only when judged implausible), using the spokes' own quantities (`authenticity_spokes`: `_coverage_value`, `_robustness_value`, `_identity_terms`, `eco_context`): T1 = every assessable line met and at least `c6_min_lines_for_t1` (5) assessable, T2 = at least three met and no unmet line except a moderate Coverage shortfall (displayed Coverage value >= `c6_t2_min_coverage` 0.25, `evidence_tier.t2_ok`; a stacking warning is never T1, excludes T2 at species rank and below, and is allowed in T2 above species rank (`c6_stack_above_species_t2`, `authenticity_spokes.is_above_species_rank`); any other unmet line or a deeper shortfall gives T3). The displayed Coverage value is `authenticity_spokes.coverage_display_value` = raw `_coverage_value` x a depth-evenness factor (`gini_occupied`, all taxa) x a graded stacking factor (only when the warning fires); display and tier only, configurable via the `c6_stack_*` / `c6_even_*` keys, T3 = at most two unmet and at least two met, T4 = at least one met, T5 = none; the c5 damage gate is unchanged and can only lower a tier (caps T4 below-library, T3 inconclusive in a damaged library, T2 undamaged or UDG-treated library). `c5` (T0–T5) and `legacy` stay selectable via `tier_scheme`; consumers label by the scheme the file recorded (`authenticity_spokes.FLAGGED_TIERS`, `tier_numbers`, `flagged_tier`; `tier_rank` keeps an old tier 0 as the worst). Thresholds for Robustness (0.70) and Identity (0.70) were chosen from the benchmark data; in the final gated outputs of the twelve benchmark libraries T1 holds about a third of the taxa (35.3%; 50.5% of direct reads; `authenticity_spokes.C6_T1_SHARE_PHRASE`), and 1 of 361 T1 taxa, 0 of 190 T2 taxa and 3 of 467 T3 taxa were false positives (`authenticity_spokes.C6_TIER_PRECISION_PHRASE`; the T1 case is East Africa Elephas maximus, a sister-species call with every assessable line met, which no tier can catch; the nine calibration libraries gave 0 of 235 / 0 of 147 / 1 of 308 in-sample, and New Zealand and East Africa, not used for tuning, gave T1 1 of 88; T3-T5 are not an FP-free guarantee). It is provisional until validated on real data, is display and output-selection only (no classification step reads it), and is stored per taxon with `tier_scheme`, `tier_lines_met`, `tier_lines_assessable`, `tier_lines_detail`; the run parameters carry the scheme and thresholds so the GUI quotes the file's own rules. The legacy seven-line scheme (computed in `relic_lca.summarize_assignments`, shown as n/7) remains for `tier_scheme = "legacy"` and older files; the assembly readiness grades A-D (`assembly_readiness.py`) are a different scale. The GUI `AuthenticationPanel` shows the breakdown. The spider chart is interactive: hovering a spoke, C, A, the eco badge or the centre T badge highlights it and shows a tooltip, and clicking opens a non-modal explanation window built by `authenticity_spokes.spoke_popup_content` (same numbers as the PDF panel). Clicking the word RELIC in the header opens a plain-language RELIC overview window (`relic_overview.py` for the Qt-free text, `gui/relic_overview_window.py` for the window): the spokes, C, A, the ring and the eco badge, then the whole RELIC-LCA pipeline step by step with a flow diagram (describing the shipped defaults), the evidence tiers (one function, `tier_explanation_text(scheme)`, passed the open file's scheme) and guidance for reading the evidence together: each measure is one line of evidence, and the strongest case comes from C, A, plausibility and the blanks agreeing. In the spider chart two display scores, **C** (classification quality) and **A** (authenticity), plus a neutral ecological-context badge, are computed by `authenticity_spokes.ca_scores` / `eco_context`, shown in the header with a split ring (A arc over Damage + Blank ctrl, C arc over the other five spokes) and stored only in the append-only `display_*` fields. Neither is `composite_authenticity` (the classifier's gate composite, which appears in the tooltip, legend and exports, no longer on the chart face) and no gate reads them.

**Calibrated weights** (AUROC 0.71 for TP/FP separation on a mixed bacteria + eukaryote + damage benchmark):
- Breadth 0.29, Gini 0.20, Reads 0.18, Damage 0.15×damage_weight, SES 0.06, per-ref SES 0.05, Posterior 0.04, Windows 0.03
- Posterior and Windows have low weight because FPs from single-locus stacking (conserved cp genes) have artificially high posterior scores — these metrics are inversely correlated with genuine TP signal in cp-genome-heavy mixed datasets.
- Breadth weight scales with freed damage weight: `breadth_w = 0.29 + 0.15*(1 - damage_w)`

Spider chart normalisations (display only; named constants in `authenticity_spokes.py`, v1 calibration from simulations): Reads is log-scale from the cumulative (incl. descendants) read count, 10 → 0.2, 1,000 → 0.8, 5,000+ → 1; Damage is the 95% lower bound of the pooled terminal rate minus the interior background (N/A below 20 terminal observations or for full UDG); Posterior is rescaled 0.80 → 0, 1.00 → 1; Identity is damage-corrected, 95% → 0, 99.5% → 1 (not scored). The gate composite's own scaling is unchanged.

---

## Reference-relative stacking metrics

`TaxonSummary` includes:
- `n_covered_windows`: number of reference windows with ≥1 read
- `mean_windows_per_ref`: average windows covered per reference sequence
- `max_per_ref_ses`: maximum stack entropy score across all reference sequences
- `stack_concentration`: fraction of reads on the single most-covered reference

For bacteria: `n_covered_windows` 10–1000 = genuine TP; 1–2 = stacking FP.
For mixed-kingdom datasets: stacking metrics are unreliable (large eukaryote genomes have low window counts even for genuine TPs). The SES+windows filter (`ses_combined_filter`) is safe only for bacteria-only datasets.

---

## UniqWeight (uniqueness weighting)

Each alignment hit is down-weighted by the uniqueness of its reference window (50 bp sliding windows, k-mer sharing fraction across all DB sequences). Hits to highly conserved windows (e.g., rbcL, matK, 16S rRNA) get low scores; hits to unique windows get weight 1.0.

A SQLite uniqueness index is built once with the standalone `tools/build_uniweight_index.py` script, then loaded at classification time with `--uniqueness-index PATH` and enabled with `--uniqweight` (default off). If a non-SQLite file is passed (e.g., a legacy `.tsv.gz` index), UniqWeight gracefully disables with a warning rather than crashing — classification proceeds with all weights at 1.0.

**Note on the original "no FP impact" benchmark result:** an earlier benchmark reported UniqWeight had no effect on garg_up_bac_euk_damage FPs and attributed this to biology (conserved cp gene positions shared equally by TP and FP taxa). That attribution was later found to be wrong — the benchmark had silently passed a plain `.tsv.gz` file rather than a proper SQLite index to `--uniqueness-index`, so the graceful-degradation path above was silently engaged and UniqWeight never actually ran. UniqWeight has since been redesigned around order-diversity weighting (per-window uniqueness weighted by how many distinct taxonomic orders share the window) and is numerically validated to work; it is part of the default recommended pipeline for mixed-kingdom benchmarks via `--uniqweight`.

---

## Ecological plausibility

`fillet plausibility --bbox --age-years --taxa` queries GBIF + palaeo sources to determine which taxa are regionally/temporally plausible. Results are a TSV with `eco_support=True` for confirmed plausible taxa. Pass via `--regional-taxa` + `--regional-prior-weight` to add a mild upward prior. Plausible taxa are marked with a badge in the GUI tree and `auth_panel`.

---

## Blank fraction

When negative control samples are defined in the sample sheet:

```
blank_fraction = negative_weighted_reads / (sample_weighted_reads + negative_weighted_reads)
```

Computed per taxon per sample; stored in `taxon_summary.tsv`. A taxon with `blank_fraction > 0` receives the `negative_control_overlap` flag.

---

## Output design

**Open formats only.** TSV, JSON, SQLite, compressed `.fillet` archives. No proprietary formats.

**`.fillet` extension.** SQLite databases with extension `.fillet` (SCHEMA_VERSION 7). The file contains all classification results, alignment evidence, taxonomy, and metadata in a single portable file. Can be compressed with `fillet compress` (zstd, LZ4, or gzip).

**SQLite schema (SCHEMA_VERSION 7).** Key tables (`viewer_sqlite.py`):
- `taxon` — taxonomy nodes (name, rank, parent_taxid)
- `summary` — per-taxon `TaxonSummary` metrics (`metrics_json`), one row per (sample, taxid)
- `read_assignment` — per-read classification results, including a `payload_json` blob that carries the alignment evidence (qseq/sseq, coordinates, bitscore/pident/evalue) — there is no separate alignments table
- `pipeline_params` — per-sample pipeline configuration (ref_mode, thresholds, etc.)
- `sample_meta` — spatial/temporal metadata (age_BP, depth_cm, site_name, latitude, longitude, extra_json)
- `deconvolution` / `deconvolution_meta` — within-clade source-library deconvolution results
- `dark_taxon`, `read_fate_summary`, `filter_removals` — supporting tables for the dark-taxa view, read-fate panel, and filter-removal audit trail

There is no stored `assembly_candidates` table — assembly readiness is computed on demand from the tables above by `assembly_readiness.get_assembly_candidates()` (`fillet assembly-candidates` CLI command).

**Virtual unclassified branch.** `__unclassified__` synthetic root with 5 children:
- `__no_hits__` — no alignments passing quality filters
- `__em_demoted__` — reassigned to unclassified by EM
- `__lca_broad__` — LCA too broad (resolved only to a domain or the root, or above `--max-assignment-rank-level` when that is set)
- `__rank_capped__` — capped at rank ceiling
- `__contaminants__` — user-marked contaminants

**Read fate tracking.** Every input read has a documented fate (`read_fate.py`'s `FATE_LABELS`), spanning preprocessing through classification: `input`, `dropped_dedup`, `dropped_adapter`, `dropped_short`, `dropped_quality`, `passed_preprocessing`, `screen_taxa_found`, `screen_no_hit_pct` (screening is informational only — reads are never filtered by it), `no_alignments`, `assigned`, `unclassified_no_hits`, `unclassified_em_demoted`, `unclassified_lca_broad`, `unclassified_rank_capped`, `unclassified_other`, `contamination_flagged`, `excluded_by_filter` (legacy key for reads whose taxon was removed by a hard taxon-level filter and **rolled up to the nearest surviving ancestor** — classified at a higher rank, not lost; also exposed as `assigned_rolled_up`). `totals["assigned"]` counts assigned plus rolled-up reads; `totals["novel"]` is strictly aligned-but-unclassified. The per-read ledger (`read_ledger.py`, on by default) carries both the raw and the final taxon. The distribution is shown in the GUI's `ReadFatePanel`.

**TSV outputs.** Also written alongside the `.fillet` file: `taxon_summary.tsv`, `read_assignments.tsv` (alignment evidence is embedded as a JSON column on each row, not a separate file).

---

## Batch pipeline

`fillet batch --metadata <tsv>` runs a full end-to-end pipeline across multiple samples:
1. **Preprocessing**: adapter trimming, quality filtering, deduplication (fastp + BBTools)
2. **Screening**: KrakenUniq or Kraken2 taxonomic pre-screening
3. **DB build**: extract subset LAST DB for KrakenUniq-identified taxids
4. **Alignment**: `lastal` with LAST aDNA substitution model (`nt_adna.train`)
5. **Classification**: RELIC-LCA with EM refinement
6. **Reports**: TSV + SQLite `.fillet` output

The subset LAST DB is shared across samples in the same batch by default; pass `--no-shared-db` to build a separate LAST database per library instead. The batch command logs progress to `batch_progress.json` and supports `--resume` to retry failed samples without re-aligning.

---

## Viewer and GUI design

**Qt desktop GUI** (`fillet gui`): built on `qtpy` (Qt-binding-agnostic), with PyQt6 as the bundled default backend. Key components:

- `TaxonGraphicsTree` — Reingold-Tilford layout; pie-chart nodes with per-sample colour slices; spider nodes for multi-metric overlay; `NoIndex` bulk draw for performance
- `CoveragePanel` — read coverage across reference sequence; supports multi-node overlay
- `DamagePanel` — R-style damage plot (C→T / G→A per position); supports multi-node overlay
- `AuthenticationPanel` — evidence tier breakdown; eco_support badges; multi-node overlay
- `SpiderGraphWidget` — 7-spoke radar chart per taxon: Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity, in display order (Damage and Blank ctrl adjacent) with the C and A scores as header numbers and a split ring rather than an 8th spoke, a neutral eco badge, N/A states for unmeasurable spokes, and a library damage tick on the Damage wedge (all numbers come from `authenticity_spokes.spoke_panel()`, which is Qt-free and shared with `damage_plots.py`'s static authentication panel, so the GUI and the PDF always agree)
- `TopTaxaPanel` — ranked taxon list with read counts and review marks
- `CommunityAnalysisPanel` — **DETACHED for v1** (tab hidden via `COMMUNITY_ANALYSIS_ENABLED` in `analysis_panel.py`; env `FILLET_ENABLE_COMMUNITY=1` re-enables; code retained pending verification) — 10 chart types: PCoA (Horn-Morisita distance by default in sedaDNA mode), NMDS, PCA, Alpha Diversity, Rarefaction, SIMPER, Stacked Bar, Heatmap, Bubble Plot, Stratigraphic (with climate overlays); PERMANOVA/ANOSIM/betadisper/envfit and biplot arrows are overlays/stats on top of these charts, not separate chart types
- `ReadFatePanel` — read fate distribution (pie + table)
- `AssemblyPanel` — assembly candidate reads and metrics
- `MergeWizardDialog` (aliased `MergeSamplesDialog`) — merge multiple `.fillet` files into a combined project
- `DeconvolveDialog` — deconvolution of community composition by source library

**Stratigraphic chart** requires `sample_meta.age_BP` or `sample_meta.depth_cm` to be populated (from the `.fillet` SQLite `sample_meta` table or imported via the Metadata button). Available climate overlays: LR04 benthic δ¹⁸O, MIS stage boundaries, GISP2 B-core accumulation, GISP2 D-core depth, GISP2 δ¹⁸O (Grootes & Stuiver 1997).

**Multi-node overlay.** Coverage, Damage, and Auth panels all support overlay mode — select multiple taxa in the tree to compare traces side-by-side in a single panel using `_OverlayStrip` chip UI.

**Reproducible code export.** File → Export → Reproducible Code generates a standalone Python script that reproduces the current GUI view programmatically (figure-level, no GUI dependency).

---

## Metagenome pipeline stages

`fillet metagenome` runs the full pipeline for a single sample:

```
(preprocess) → screen → build-db → align → classify
```

Preprocessing runs by default (stage 0) but is not itself a resumable `--from-stage` target; `--from-stage {screen,build-db,align,classify}` starts from a later stage using existing output. Report generation (TSV/SQLite/supplementary report/damage plots) happens as part of the classify stage's output writing, not as a separate stage. `--resume` retries failed/incomplete alignment chunks rather than skipping whole stages.

---

## TAS (Taxonomic Accuracy Score)

A single-number read-level accuracy metric that distinguishes:
- **recall-rightness**: fraction of classified reads assigned to the correct taxon or an ancestor
- **recall-wrongness**: fraction assigned to the wrong taxon

```
TAS = recall-rightness - recall-wrongness
```

On a mixed bacteria + eukaryote + ancient-damage benchmark scenario: Fillet mean TAS=0.896 (recall-rightness=0.907, recall-wrongness=0.012) vs MEGAN mean TAS=0.697 (recall-rightness=0.782, recall-wrongness=0.085) — see README.md's benchmark table for the full cross-classifier comparison. Plots generated by `Comparisons/alpha-comparisons/plot_comparison.py` (TAS computed by `Comparisons/alpha-comparisons/taxonomic_accuracy_score.py`).

---

## Known limitations

**Conserved locus FPs.** Plant chloroplast genes (rbcL, matK, intergenic tRNA) are shared by both TP taxa (e.g., Carex/Poales) and FP taxa (e.g., Triticum/Beckmannia). Metric-based post-filters (SES, Gini) struggle to remove these FPs without also removing the TP-ancestor nodes — they are metric twins under raw sequence-sharing counts. The order-diversity-weighted UniqWeight redesign targets exactly this case (see above). A per-kingdom reference DB that excludes plant nuclear chromosomes (cp/mt only) is also part of the mitigation (see RefKing / `--ref-mode`).

**SES+windows filter safety.** The `ses_combined_filter` is only safe for bacteria-only datasets. For mixed-kingdom datasets, TP-ancestors (Eukaryota, Metazoa, Boreoeutheria) also have SES>40K and few windows — the filter removes them. Use `--stack-concentration` > 0.10 for mixed-mode runs.

**UniqWeight — historical null result was a config bug.** The original "no effect on garg_up_bac_euk_damage" result was caused by a silent config bug (wrong file passed to `--uniqueness-index`, so the feature never engaged), not by biology. See "UniqWeight (uniqueness weighting)" above for the redesigned, validated version.
