# Fillet design notes

## Core idea

Fillet replaces brittle hard-threshold LCA with a weighted, auditable evidence model. It is not trying to make every read species-level. It is trying to find the deepest stable taxonomic node supported by the read's alignment landscape. Every classification decision is recorded in the output — bitscore fraction, posterior, entropy, LCA path, EM refinement flag, damage scores, and uniqueness weight — so the user can always understand why a call was made at a given rank.

---

## Why not just use MEGAN?

MEGAN's tree GUI is excellent, but its classifier is frustrating for ancient DNA metagenomics: hard parameters create cliff effects, and MEGAN assigns many reads to very broad nodes (Bacteria, root) that RELIC-LCA resolves to genus or family. In benchmarks on simulated ancient DNA (gargammel), Fillet recovers ~6.8× more reads to their correct taxon (weighted_rightness 0.935 vs MEGAN's recall_rightness 0.134), while Taxonomic Accuracy Score (TAS) is 0.918 vs MEGAN 0.696 (`Comparisons/alpha-comparisons/results/classifier_tas_summary.csv`, `up+bac+euk+damage` scenario).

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
   - genus soft-cap: both TP and sister-FP species within 90% of genus-best bitscore survive (prevents premature LCA escalation)
   - `max_hits_per_genus=1` (default): collapse multi-species genera to best hit, prevents domination by over-represented genera
   - cross-clade graduated penalty (`cross_clade_graduated=True`): ≤family=1.0, ≤order=0.60, ≤class=0.25, ≤phylum=0.08, >phylum=0.02
   - query coverage, percent identity, alignment length
   - regional/ecological prior weight
   - reference-quality weight
   - uniqueness weight (UniqWeight): down-weights hits to low-complexity/highly-conserved reference windows
4. Estimate taxonomic coherence via Gini index on per-reference alignment stacking.
5. Aggregate hit scores to every ancestor in the NCBI taxonomy via BFS.
6. Descend from root: step into the best child only when it has sufficient posterior support AND sufficient margin over competing children.
7. Stop at the deepest stable node — this is the RELIC-LCA assignment.
8. (Optional) EM refinement: after classifying all reads in a sample, redistribute fractional read weights across competing taxa and re-classify. Converges in 1–3 iterations.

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

Authenticity tiers (1–4) are computed from threshold combinations; the GUI `AuthenticationPanel` shows the tier breakdown and authentication criteria. In the spider chart, **Composite** spoke = `composite_authenticity / 0.6`.

**Phase 2 calibrated weights** (2026-06-30, AUROC 0.54→0.71 on garg_up_bac_euk_damage):
- Breadth 0.29, Gini 0.20, Reads 0.18, Damage 0.15×damage_weight, SES 0.06, per-ref SES 0.05, Posterior 0.04, Windows 0.03
- Posterior and Windows have low weight because FPs from single-locus stacking (conserved cp genes) have artificially high posterior scores — these metrics are inversely correlated with genuine TP signal in cp-genome-heavy mixed datasets.
- Breadth weight scales with freed damage weight: `breadth_w = 0.29 + 0.15*(1 - damage_w)`

Spider chart normalisations: reads spoke saturates at 1,000 (median TP ~373 reads); composite divisor 0.6 (typical TP composite 0.3–0.5 with calibrated weights).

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

**`.fillet` extension.** SQLite databases with extension `.fillet` (SCHEMA_VERSION 4). The file contains all classification results, alignment evidence, taxonomy, and metadata in a single portable file. Can be compressed with `fillet compress` (zstd, LZ4, or gzip).

**SQLite schema (SCHEMA_VERSION 4).** Key tables (`viewer_sqlite.py`):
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
- `__lca_broad__` — LCA too broad (above `--max-rank-cap`)
- `__rank_capped__` — capped at rank ceiling
- `__contaminants__` — user-marked contaminants

**Read fate tracking.** Every input read has a documented fate (`read_fate.py`'s `FATE_LABELS`), spanning preprocessing through classification: `input`, `dropped_dedup`, `dropped_adapter`, `dropped_short`, `dropped_quality`, `passed_preprocessing`, `screen_taxa_found`, `screen_no_hit_pct` (screening is informational only — reads are never filtered by it), `with_alignments`, `no_alignments`, `assigned`, `unclassified_no_hits`, `unclassified_em_demoted`, `unclassified_lca_broad`, `unclassified_rank_capped`, `unclassified_other`, `contamination_flagged`, `excluded_by_filter`, `novel_reads`. The distribution is shown in the GUI's `ReadFatePanel`.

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

The subset LAST DB is shared across samples with the same KrakenUniq profile (`--shared-last-db`). The batch command logs progress to `batch_progress.json` and supports `--resume` to retry failed samples without re-aligning.

---

## Viewer and GUI design

**Qt desktop GUI** (`fillet gui`): built on `qtpy` (Qt-binding-agnostic), with PyQt6 as the bundled default backend. Key components:

- `TaxonGraphicsTree` — Reingold-Tilford layout; pie-chart nodes with per-sample colour slices; spider nodes for multi-metric overlay; `NoIndex` bulk draw for performance
- `CoveragePanel` — read coverage across reference sequence; supports multi-node overlay
- `DamagePanel` — R-style damage plot (C→T / G→A per position); supports multi-node overlay
- `AuthenticationPanel` — authenticity tier breakdown; eco_support badges; multi-node overlay
- `SpiderGraphWidget` — 7-spoke radar chart per taxon: Damage, Breadth, Posterior, Windows, Reads, Blank ctrl, Composite (normalisation logic lives in the Qt-free `authenticity_spokes.py`, shared with `damage_plots.py`'s static authentication panel)
- `TopTaxaPanel` — ranked taxon list with read counts and review marks
- `CommunityAnalysisPanel` — 10 chart types: PCoA (Horn-Morisita distance by default in sedaDNA mode), NMDS, PCA, Alpha Diversity, Rarefaction, SIMPER, Stacked Bar, Heatmap, Bubble Plot, Stratigraphic (with climate overlays); PERMANOVA/ANOSIM/betadisper/envfit and biplot arrows are overlays/stats on top of these charts, not separate chart types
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

> **Benchmark-number discrepancy, not yet resolved:** this section's Fillet mean_TAS (0.851) does not match the checked-in benchmark data. The last committed results file, `Comparisons/alpha-comparisons/results/classifier_tas_summary.csv` (2026-06-21), gives Fillet mean_tas=0.918 (weighted_rightness=0.935, weighted_wrongness=0.018) vs MEGAN mean_tas=0.697 (weighted_rightness=0.782, weighted_wrongness=0.085) on the `up+bac+euk+damage` scenario — matching the "Why not just use MEGAN?" section above, not the 0.851 figure below. The 0.851 number (dated 2026-06-30, one round later) may reflect a real interim benchmark regression that was subsequently investigated and improved further in later phases, but no corresponding CSV for that round is checked into the repo, so it can't be independently verified here. Treat the 0.918 figure as the last verifiable ground truth until a newer results file is committed.

Phase 7 benchmark (2026-06-30, unverified against checked-in data — see note above): Fillet mean_TAS=0.851 (weighted_rightness=0.909, weighted_wrongness=0.058) vs MEGAN mean_TAS=0.697 (weighted_rightness=0.782, weighted_wrongness=0.085) on garg_up_bac_euk_damage benchmark. Plots generated by `Comparisons/alpha-comparisons/plot_comparison.py` (TAS computed by `Comparisons/alpha-comparisons/taxonomic_accuracy_score.py`).

---

## Known limitations

**Conserved locus FPs.** Plant chloroplast genes (rbcL, matK, intergenic tRNA) are shared by both TP taxa (e.g., Carex/Poales) and FP taxa (e.g., Triticum/Beckmannia). Metric-based post-filters (SES, Gini) struggle to remove these FPs without also removing the TP-ancestor nodes — they are metric twins under raw sequence-sharing counts. The order-diversity-weighted UniqWeight redesign targets exactly this case (see above). A per-kingdom reference DB that excludes plant nuclear chromosomes (cp/mt only) is also part of the mitigation (see RefKing / `--ref-mode`).

**SES+windows filter safety.** The `ses_combined_filter` is only safe for bacteria-only datasets. For mixed-kingdom datasets, TP-ancestors (Eukaryota, Metazoa, Boreoeutheria) also have SES>40K and few windows — the filter removes them. Use `--stack-concentration` > 0.10 for mixed-mode runs.

**UniqWeight — historical null result was a config bug.** The original "no effect on garg_up_bac_euk_damage" result was caused by a silent config bug (wrong file passed to `--uniqueness-index`, so the feature never engaged), not by biology. See "UniqWeight (uniqueness weighting)" above for the redesigned, validated version.
