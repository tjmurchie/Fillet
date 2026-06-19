# Fillet design notes

## Core idea

Fillet replaces brittle hard-threshold LCA with a weighted, auditable evidence model. It is not trying to make every read species-level. It is trying to find the deepest stable taxonomic node supported by the read's alignment landscape.

---

## Why not just use MEGAN?

MEGAN's tree GUI is excellent, but the classification behaviour can be frustrating for ancient metagenomics because hard parameters create cliff effects. A 99% query-coverage cutoff silently drops a biologically plausible regional taxon at 97% coverage while keeping an isolated nonsensical hit at 100%.

Fillet keeps the useful interactive tree idea while making the classifier independent, scriptable, and transparent. Every classification decision is reflected in the output TSV columns — bitscore fraction, posterior, entropy, LCA path, EM refinement flag, and damage scores.

---

## Pipeline design principles

**Single-volume LAST databases.** The full NT LAST database spans 106 volumes (~110 GB each, ~11.6 TB total). Even with `-P32`, `lastal` searches volumes sequentially — NFS I/O loading the suffix arrays dominates alignment time. A subset database extracted for KrakenUniq-identified taxa is a single volume that fits in RAM, so `lastal` genuinely parallelises across all cores. In practice this gives ~30× speedup on the same hardware.

**MAF output for damage.** LAST's MAF format retains the aligned query sequence (`qseq`) and subject sequence (`sseq`) — the workaround that allows C→T/G→A damage detection from tabular output without requiring a BAM/SAM parser. `maf-convert blasttab` discards these, so Fillet defaults to MAF output.

**KrakenUniq preference.** KrakenUniq's unique k-mer counting gives far fewer false positives than k-mer presence alone (Kraken2) for ancient DNA, which has many damaged reads and sparse reference genomes. KrakenUniq is preferred when available; Kraken2 is the fallback.

**Platform-aware poly-G trimming.** 2-colour Illumina platforms (NextSeq, NovaSeq) produce poly-G artefacts in low-complexity regions. Fillet detects 2-colour platforms from the metadata `platform` column or `--platform` flag and automatically adds `--trim_poly_g` to fastp.

---

## RELIC-LCA classifier algorithm

For each read:

1. Parse all candidate alignment hits.
2. Apply minimal quality filters (minimum bitscore, minimum identity, minimum query coverage).
3. Score each hit on continuous features:
   - bitscore relative to best hit in this read's landscape;
   - query coverage;
   - percent identity;
   - alignment length;
   - regional/ecological prior;
   - reference-quality weight.
4. Estimate taxonomic coherence: is this hit in a cluster of related hits, or isolated and discordant?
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

`em_iterations=0` skips EM entirely and streams reads without materialising all in memory — use this for files >1 GB.

---

## Damage detection

When alignment records contain `qseq` (query sequence) and `sseq` (subject sequence) — from LAST MAF or BLAST inspection-format output — Fillet computes:

- `damage_ct_5p`: frequency of C→T at the 5′ terminus (first 3 positions)
- `damage_ga_3p`: frequency of G→A at the 3′ terminus (last 3 positions)
- `damage_score`: `(damage_ct_5p + damage_ga_3p) / 2`

These are read-level values stored in `read_assignments.tsv` and aggregated to `mean_damage_score` in `taxon_summary.tsv`.

---

## Blank fraction

When negative control samples are defined in the sample sheet:

```
blank_fraction = negative_weighted_reads / (sample_weighted_reads + negative_weighted_reads)
```

This is computed per taxon per sample and stored in `taxon_summary.tsv`. A taxon with `blank_fraction > 0` also receives the `negative_control_overlap` flag.

---

## Control handling

Negative controls are read from a sample sheet. The current implementation:
- Computes blank fraction and flags taxa present in controls.
- Emits `negative_control_overlap` quality flag.

Planned: optional second-pass penalty using control abundances to down-weight taxa that could plausibly be lab contamination.

---

## Regional/ecological priors

Regional taxa lists (from FlyGuide/Spinner/Neotoma-style sources) can be supplied as soft priors. These should be mild. The classifier should not rule out extirpated, extinct, migratory, aquatic, or unexpected taxa solely because they are absent from a modern list.

---

## Output design

**Open formats only.** TSV, JSON, HTML, SQLite. No proprietary formats.

**RMA6.** MEGAN's internal binary format. Deferred until format specification and licensing are clear. MEGAN-compatible counts can be written via `fillet_megan_counts.tsv`.

**SQLite viewer.** Preferred for large projects. Loads the taxonomy tree on open; fetches reads and alignment details only when a node is selected. Schema:
- `taxa` — taxonomy nodes with counts and flags
- `reads` — read assignments
- `alignments` — per-read alignment evidence (JSON-encoded)
- `samples` — sample metadata

---

## Viewer and GUI design

**SQLite viewer server** (`fillet serve-viewer`): a minimal HTTP server that serves a JavaScript client from the bundled `viewer_template.html`. All data is fetched via JSON API from the SQLite database.

**Qt desktop GUI** (`fillet gui`): a PyQt6 application (or PyQt5/PySide2 via qtpy for compatibility). Components:
- `TaxonGraphicsTree` (Reingold-Tilford layout, pie-chart nodes, per-sample colours)
- `KronaPanel` (sunburst + breadcrumb navigation)
- `CoveragePanel` (read coverage per reference sequence)
- `AlignmentViewerPanel` (pairwise qseq/sseq alignment blocks)
- `TopTaxaTable` (ranked taxon list with read counts and review marks)

Review marks (reviewed/uncertain/rejected) are stored in `QSettings` keyed by database path + taxid.

**Standalone HTML viewer**: embeds JSON payload directly in the HTML file. Convenient for small demos and sharing; limited by `--max-viewer-reads`. Not suitable for large real datasets.
