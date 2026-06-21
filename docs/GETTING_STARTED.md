# Fillet v0.9 — Getting Started Guide

**For**: beta testers and new users  
**Goal**: get you from raw FASTQ to classified results and a working GUI session  
**Depth**: practical how-to, not theory — see [FILLET_MANUAL.md](../FILLET_MANUAL.md) for algorithm details  
**Version**: 0.9.0-beta

---

## Table of Contents

1. [Installation](#1-installation)
2. [Database setup](#2-database-setup)
3. [Running a single sample](#3-running-a-single-sample)
4. [Running a batch](#4-running-a-batch)
5. [Monitoring progress](#5-monitoring-progress)
6. [Output files](#6-output-files)
7. [The GUI — complete walkthrough](#7-the-gui)
8. [Ecological plausibility filtering](#8-ecological-plausibility)
9. [Deconvolution (species-level disambiguation)](#9-deconvolution)
10. [Assembly readiness assessment](#10-assembly-readiness)
11. [Read fate accounting](#11-read-fate)
12. [Exporting and sharing results](#12-exporting-and-sharing)
13. [Merging databases](#13-merging-databases)
14. [Stratigraphic and publication plots](#14-plots)
15. [Re-running, resuming, and partial re-runs](#15-re-running-and-resuming)
16. [Choosing key parameters](#16-choosing-key-parameters)
17. [Troubleshooting](#17-troubleshooting)

---

## 1. Installation

### Requirements

| Item | Minimum | Notes |
|------|---------|-------|
| Python | 3.10 | 3.11 recommended |
| RAM | 64 GB | KrakenUniq NT DB loads into memory; 128 GB+ comfortable |
| Disk | 500 GB free | For databases and working files |
| OS | Linux 64-bit | macOS works for GUI-only; pipeline requires Linux |
| conda / mamba | any | mamba is faster |

### Step 1 — Clone and create environment

```bash
git clone https://github.com/tjmurchie/fillet.git
cd fillet

# Create the full environment (recommended — pins external tool versions):
mamba env create -f environment.yml
conda activate fillet
```

If mamba is not installed:
```bash
conda env create -f environment.yml
conda activate fillet
```

### Step 2 — Install Fillet

```bash
# Core pipeline only (no GUI):
pip install -e .

# Core + Excel output support:
pip install -e ".[xlsx]"

# Core + Qt GUI (most users want this):
pip install -e ".[gui]"
```

> **GUI on Linux servers**: PyQt6 conflicts with system harfbuzz on RHEL/Rocky 9.
> Install via conda instead, which bundles compatible Qt5 libraries:
> ```bash
> conda install -n fillet pyqt    # installs PyQt5
> pip install -e ".[gui]"
> ```
> If you see `ImportError: libharfbuzz.so.0` when launching the GUI:
> ```bash
> export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:$LD_LIBRARY_PATH"
> fillet gui
> ```

### Step 3 — Install external tools

All of these must be in `$PATH`. The `environment.yml` installs them automatically. To verify:

```bash
fastp --version
lastdb -v 2>&1 | head -1
blastn -version
krakenuniq --version    # or: kraken2 --version
samtools --version
```

| Tool | Minimum version | Purpose |
|------|-----------------|---------|
| fastp | 0.23 | Adapter trimming, paired-end merging, quality filtering, dedup |
| LAST (lastal / lastdb) | 1454 | aDNA-aware alignment |
| BLAST+ (blastdbcmd) | 2.16 | NT sequence extraction for subset DB |
| KrakenUniq | 1.0 | Taxonomic pre-screening (preferred) |
| Kraken2 | 2.1+ | Screening alternative (less precise unique-kmer counts) |
| samtools | 1.18+ | BAM input handling |

> **Pin versions**: `last=1454` and `krakenuniq=1.0` are pinned in `environment.yml` because
> newer minor versions have introduced output format changes that break Fillet's parsers.

### Step 4 — Verify

```bash
conda activate fillet
fillet --version          # should print: Fillet 0.9.0-beta
fillet gui --help         # should not raise ImportError
```

---

## 2. Database Setup

Three databases are required for the full pipeline. See [INSTALLATION.md](INSTALLATION.md) for
download details. This section covers what each is used for and how to tell Fillet where to find it.

### NCBI NT BLAST database

Used by `blastdbcmd` to extract sequences for the per-sample subset reference database.

```bash
# Download (requires ~300 GB disk; use update_blastdb.pl from BLAST+):
mkdir -p /data/NCBI_NT && cd /data/NCBI_NT
update_blastdb.pl --decompress nt

# Point Fillet to it (one of two ways):
export BLASTDB=/data/NCBI_NT      # environment variable (persistent if added to .bashrc)
# OR pass per-run:
--blast-db-dir /data/NCBI_NT
```

The Fillet team maintains a dedicated aDNA-optimised NT build (`ncbi-nt-aDNA`) that excludes
adapter-contaminated sequences. If you have access to this, use it instead.

### NCBI Taxonomy

```bash
# Built-in downloader:
fillet update-taxonomy --outdir /data/taxonomy
# Creates /data/taxonomy/YYYY-MM-DD/nodes.dmp and names.dmp

# Pass per-run:
--nodes /data/taxonomy/2026-03-31/nodes.dmp \
--names /data/taxonomy/2026-03-31/names.dmp
```

### Screening database (KrakenUniq or Kraken2)

KrakenUniq NT is strongly preferred — its unique k-mer counts give a more reliable signal
of genuine presence vs. spurious hits from conserved sequences.

```bash
# KrakenUniq NT prebuilt (~2.6 TB):
# Available from SciLifeLab NBIS Figshare:
# https://figshare.scilifelab.se/articles/dataset/KrakenUniq_NT_database/

# Kraken2 standard (222 GB, less precise but more accessible):
kraken2-build --standard --db /data/kraken2-standard --threads 32

# Pass to Fillet:
--kraken-db /data/krakenuniq-nt/       # KrakenUniq
# OR
--kraken-db /data/kraken2-standard/    # Kraken2 (Fillet auto-detects)
```

> **NFS and Kraken2**: loading the 222 GB hash over NFS can take 15–60 minutes the first time.
> The process will appear hung (D-state) — this is normal. Do not kill it.

### Optional: NT accession uniqueness index

The uniqueness index enables UniWeight scoring, which down-weights alignment hits against
highly conserved references (e.g. ribosomal RNA in thousands of organisms). It is optional
but recommended for mixed-kingdom samples.

```bash
# Build once (~6 hours; index is ~1.8 GB compressed):
fillet build-nt-index \
    --blast-db-dir /data/NCBI_NT \
    --out /data/NCBI_NT/nt_accession_index.tsv.gz

# Pass per-run:
--nt-index /data/NCBI_NT/nt_accession_index.tsv.gz
# (or --uniqueness-index in fillet batch)
```

---

## 3. Running a Single Sample

### Basic paired-end run

```bash
fillet metagenome \
    --sample-id   MySample \
    --outdir      results/MySample \
    --fastq-r1    /data/MySample_R1.fastq.gz \
    --fastq-r2    /data/MySample_R2.fastq.gz \
    --nodes       /data/taxonomy/2026-03-31/nodes.dmp \
    --names       /data/taxonomy/2026-03-31/names.dmp \
    --kraken-db   /data/krakenuniq-nt/ \
    --blast-db-dir /data/NCBI_NT \
    --threads     32 \
    --yes
```

`--yes` skips the confirmation prompt. Remove it if you want to review parameters before committing.

### Input formats

| Situation | Flags to use |
|-----------|-------------|
| Paired-end FASTQ (raw from sequencer) | `--fastq-r1 R1.fastq.gz --fastq-r2 R2.fastq.gz` |
| Single-end FASTQ | `--fastq-r1 reads.fastq.gz` (omit `--fastq-r2`) |
| Already trimmed + merged FASTA | `--query merged.fasta` (skips Stage 0 preprocessing) |
| BAM file (e.g. from nf-core/eager) | `--bam sample.bam` |

### Platform flag

Tell Fillet which sequencer was used — it adjusts fastp poly-G trimming and other settings:

```bash
--platform NextSeq1000    # or NovaSeqX, HiSeq2500, MiSeq, etc.
```

Two-colour sequencers (NextSeq, NovaSeq) generate poly-G artefacts in low-complexity regions.
Fillet auto-enables `--poly-g-trim` for these platforms.

### Reference mode — the most important choice

`--ref-mode` controls what kind of reference sequences are used in the subset database:

| Mode | What goes in the DB | Use when |
|------|---------------------|----------|
| `organelles-nuclear` | Complete genomes for bacteria/archaea; organelle sequences (mitochondria, chloroplasts) for eukaryotes | Mixed community with bacteria + eukaryotes (**recommended for most sedaDNA/aDNA work**) |
| `organelles` | Organelle sequences only (all kingdoms) | Samples dominated by eukaryotes; faster DB build |
| `bacteria-genome` | Complete bacterial genomes only | Samples known to be bacteria-only |
| `nuclear` | Nuclear chromosome sequences | When you specifically need nuclear resolution |

```bash
--ref-mode organelles-nuclear    # default recommendation
```

### Classification mode

`--mode` adjusts RELIC-LCA parameters for the expected community composition:

| Mode | Use when |
|------|----------|
| `mixed` | Bacteria + eukaryotes (sedaDNA, soil, sediment — **most aDNA samples**) |
| `bacteria-genome` | Bacteria-dominated samples (activated sludge, pure cultures) |

```bash
--mode mixed    # default recommendation
```

### Damage mode

```bash
--damage-mode ancient    # Uses aDNA-trained LAST substitution matrix (default)
--damage-mode modern     # Use for recent environmental samples (< 100 years)
```

The ancient matrix explicitly rewards C→T and G→A terminal mismatches instead of penalising them.

### Key optional flags

```bash
# Minimum read length after trimming (aDNA is often short):
--min-length 30          # default: 24 bp; raise to 35+ for more stringent filtering

# EM iterations (expectation-maximisation read disambiguation):
--em-iterations 1        # default; sufficient for most samples
--em-iterations 0        # disable EM entirely (use for files > 1 GB — saves memory)

# Ecological/regional prior (see Section 8):
--regional-taxa  plausibility/site_taxa.tsv
--regional-prior-weight 1.0    # default weight

# Negative/blank controls (in the metadata sheet — see Section 4):
# blank_fraction and quality flags are computed automatically from the control_type column

# KrakenUniq sensitivity:
--min-kraken-reads 5           # minimum reads per taxon to include (default: 5)
--min-kraken-unique-kmers 50   # minimum unique k-mers (default: 50; raise for stricter pre-filter)

# LAST alignment:
--last-min-score 150           # minimum alignment score (default: 150 for aDNA)
--last-m 1000                  # max seed matches per position (default: 1000; fine for organelles)
                               # NEVER use --last-m > 1000 for large (full NT) databases

# Skip specific stages if already done:
--from-stage classify          # skip preprocessing + alignment; re-classify only
--from-stage build-db          # re-build DB from existing KrakenUniq report
--from-stage align             # skip preprocessing + DB build; re-align only

# Stack concentration filter (removes piled-up false positives):
--max-stack-concentration-filter 0.10    # bacteria-only samples: safe
                                          # mixed-kingdom: DO NOT use (harms TP eukaryotes)
--max-stack-concentration-filter-eukaryotes 0.10   # eukaryote-specific stacking filter
                                                     # safer for mixed samples

# Confident read fraction (removes taxa where most reads are ambiguously mapped):
--min-confident-read-fraction 0.15    # remove taxa where <15% of reads have clear clade identity
```

### Starting from an existing alignment

If you have already run LAST alignment and want to re-classify with different parameters:

```bash
fillet metagenome \
    --sample-id   MySample \
    --outdir      results/MySample \
    --query       results/MySample/RunData/MySample/preprocessing/MySample.dedup.fasta \
    --maf         results/MySample/RunData/MySample/alignment/MySample.last.maf \
    --from-stage  classify \
    --nodes /data/taxonomy/2026-03-31/nodes.dmp \
    --names /data/taxonomy/2026-03-31/names.dmp \
    --min-composite-authenticity 0.25 \
    --yes
```

Classification is fast (10–60 min depending on read count) — iterate freely.

---

## 4. Running a Batch

### Generate the metadata template

```bash
fillet batch --generate-template batch_metadata.xlsx
```

Open `batch_metadata.xlsx`. Required columns are marked in the header row.
Delete the example row and fill in your libraries.

**Key columns:**

| Column | Required | Notes |
|--------|----------|-------|
| `library_id` | Yes | Unique ID per sequencing library |
| `platform` | Yes | `NextSeq1000`, `HiSeq2500`, `MiSeq`, etc. |
| `r1_path` | Yes | Absolute path to R1 FASTQ.gz |
| `r2_path` | No | R2 path (omit for single-end) |
| `is_control` | No | `TRUE` if extraction/library blank |
| `control_type` | No | `lab_negative_extraction`, `field_negative`, `lab_positive`, etc. |
| `sample_id` | No | Biological replicate grouping (multiple libraries → one sample) |
| `group` | No | Analysis group label for merged outputs |
| `include` | No | `FALSE` to skip a library without deleting the row |
| `age_BP` | No | Age in years BP — used by `fillet plausibility` |
| `latitude` / `longitude` | No | Decimal degrees — used by `fillet plausibility` |

Negative controls are automatically detected from `is_control = TRUE` and `control_type`.
Fillet computes per-taxon `blank_fraction` (contamination fraction) across the batch.

### Run the batch

```bash
fillet batch \
    --metadata    batch_metadata.xlsx \
    --outdir      results/batch1 \
    --nodes       /data/taxonomy/2026-03-31/nodes.dmp \
    --names       /data/taxonomy/2026-03-31/names.dmp \
    --kraken-db   /data/krakenuniq-nt/ \
    --blast-db-dir /data/NCBI_NT \
    --threads     64 \
    --yes
```

### Shared database mode (recommended for batches)

By default, Fillet builds one LAST database shared across all libraries in the batch.
This is much faster than building per-library databases when samples have overlapping taxa.
It is the default; to disable:

```bash
--no-shared-db    # build a separate DB per library (slower; use if taxa differ drastically)
```

### Important batch flags

```bash
# Cap sequences per taxon in the shared DB (prevents RAM overflow on large batches):
--max-seqs-per-taxon 6          # default; auto-applied if FASTA would exceed available RAM

# Parallel chunk processing:
--parallel-chunks 4             # build/align 4 DB chunks simultaneously (default: 1)

# Threads per sample (during classification, which is per-sample):
--threads-per-sample 8          # default: all --threads divided equally

# Skip merging all SQLite outputs at the end:
--no-merge                      # skip if you want to merge manually later

# UniWeight (requires --uniqueness-index):
--uniqueness-index /data/NCBI_NT/nt_accession_index.tsv.gz
```

### Batch with regional priors

If you have a plausibility TSV (Section 8), pass it at the batch level:

```bash
fillet batch \
    --metadata batch_metadata.xlsx \
    --outdir   results/batch1 \
    --regional-taxa plausibility/site_taxa.tsv \
    --regional-prior-weight 1.0 \
    ... (other flags)
```

---

## 5. Monitoring Progress

```bash
# Live log tail:
tail -f results/MySample/RunData/MySample/pipeline.log

# For a batch — overall status table:
fillet batch-status \
    --metadata results/batch1/Metadata/batch_metadata.tsv \
    --outdir   results/batch1

# For long jobs — wrap in screen or nohup so the job survives terminal disconnect:
screen -S myjob
fillet batch ...
# Ctrl+A D to detach; screen -r myjob to reconnect
```

Stage timings (rough guidelines for 16M 60bp reads, 32 threads, NFS databases):

| Stage | Typical duration |
|-------|-----------------|
| Preprocessing (fastp) | 5–15 min |
| KrakenUniq screening | 30–90 min |
| blastdbcmd extraction | 30 min – 4 hr (depends on taxon count) |
| lastdb index build | 30 min – 8 hr (depends on DB size) |
| LAST alignment | 1–12 hr (depends on read count and DB size) |
| RELIC-LCA classification | 15 min – 2 hr |

The pipeline is fully resumable. If interrupted, re-run the same command — completed chunks
are detected and skipped automatically.

---

## 6. Output Files

### v0.9 directory layout

```
results/MySample/
├── Libraries/                            ← final deliverables
│   └── MySample.fillet                   ← SQLite database (GUI input)
├── RunData/
│   └── MySample/                         ← intermediate + working files
│       ├── MySample.taxon_summary.tsv    ← main classification table
│       ├── MySample.read_assignments.tsv ← per-read assignments
│       ├── MySample.last.maf             ← alignment output (large)
│       ├── pipeline_summary.json         ← read fate counts per stage
│       ├── pipeline_runtime.json         ← stage timing
│       ├── preprocessing/                ← fastp stats, trimmed FASTA
│       ├── screening/                    ← KrakenUniq report + taxid list
│       └── alignment/                    ← subset DB + chunk MAFs
├── Analyses/                             ← deconvolution outputs, plots
├── Comparisons/                          ← .fltcomp multi-sample files
└── Metadata/                             ← sample sheet, pipeline params
```

For a batch, `Libraries/` contains one `.fillet` per sample plus a combined `.fltcomp` file.

### The `.fillet` database

The `.fillet` file is a SQLite database — it is the input to the GUI and to most post-classification
commands. Open it directly:

```bash
fillet gui results/MySample/Libraries/MySample.fillet
```

Key tables inside (accessible via `sqlite3` if needed):

| Table | Contents |
|-------|---------|
| `taxon` | All taxa in the NCBI lineage |
| `taxon_summary` | Per-taxon classification statistics (one row per taxon × sample) |
| `read_assignment` | Per-read status, assigned taxon, posterior probability |
| `read_fate_summary` | Funnel counts: how many reads at each pipeline stage |
| `pipeline_params` | All RELIC-LCA parameters used in this run |
| `fillet_meta` | Version, run date, sample list |

### `taxon_summary.tsv` — key columns

| Column | Description |
|--------|-------------|
| `taxon_name` | NCBI name |
| `direct_reads` | Reads assigned directly here (not to a child) |
| `cumulative_reads` | All reads at this node + descendants |
| `direct_weighted_reads` | EM-refined count (may be fractional) |
| `mean_damage_score` | Mean terminal C→T + G→A fraction (aDNA signal) |
| `best_reference_breadth` | Fraction of best reference covered |
| `n_covered_windows` | Number of reference windows with ≥1 read |
| `stack_concentration` | Fraction of reads on the single most-hit window (0–1; near 1 = stacking artefact) |
| `composite_authenticity` | Combined evidence score 0–1 (see [Section 16](#16-choosing-key-parameters)) |
| `blank_fraction` | Reads also seen in negative controls / total reads |
| `direct_conflicted_fraction` | Fraction of direct reads with evidence for multiple clades (near 1 at species = cross-species artefact) |
| `eco_support` | TRUE if confirmed plausible by regional/palaeo database |
| `quality_flags` | Pipe-separated warning flags |

---

## 7. The GUI

### Opening a database

```bash
fillet gui results/MySample/Libraries/MySample.fillet

# Merged batch output:
fillet gui results/batch1/Libraries/batch1.fltcomp

# Drag and drop also works once the window is open
```

The GUI can also open old `.viewer.sqlite` files for backward compatibility.

### Layout overview

```
┌─────────────────────────────────────────────────────────────────────────┐
│  Toolbar: View selector | Sample filter | Rank | Support | Color by     │
├──────────────────┬──────────────────────────────────────────────────────┤
│  Taxonomy Tree   │  Detail panels (tabbed, right side):                 │
│  (main view)     │    Damage | Coverage | Authentication | Metadata     │
│                  │    Inspector (read-level)                             │
├──────────────────┤                                                       │
│  Top Taxa table  │  Spider chart (7-spoke authenticity radar)           │
│  (bottom left)   │                                                       │
├──────────────────┴──────────────────────────────────────────────────────┤
│  Analysis tab (separate view): Exploratory charts | Community Analysis  │
│                                 Assembly Candidates | Read Fate         │
└─────────────────────────────────────────────────────────────────────────┘
```

### Taxonomy tree

- **Node size**: proportional to read count. Toggle scale in toolbar: Linear / Sqrt / Log.
- **Node colour**: default = authenticity tier (gold = high, silver = medium, bronze = low).
  Change via toolbar **Color by** → Damage / Breadth / Reads / Kingdom / Tier.
- **Click**: selects a node; detail panels on the right update.
- **Right-click** a node for context menu:
  - **Inspect reads** → opens alignment inspector for that taxon
  - **Mark as Contaminant** → tags the taxon with a purple C badge
  - **Expand subtree / Collapse subtree**
- **Ctrl+click**: multi-select (for overlay damage/coverage panels).
- **Scroll wheel**: zoom in/out; middle-click drag to pan.
- **Ctrl++ / Ctrl+-**: expand/collapse all nodes.
- **Search bar** (Ctrl+F): jump to a taxon by name or taxid.

#### Tree badges

| Badge | Meaning |
|-------|---------|
| Gold star ★ | Tier 1 (HIGH) authentication |
| Silver star ✦ | Tier 2 (MEDIUM) authentication |
| Bronze circle ◎ | Tier 3 (LOW) authentication |
| Amber `~` | High direct_conflicted_fraction (≥50%) — cross-species artifact risk |
| Purple C | Manually marked as contaminant |
| Green leaf | Ecological plausibility confirmed (eco_support = TRUE) |

#### The virtual unclassified branch

At the root of the tree, a dashed `__unclassified__` node summarises reads that did not
reach classification:

| Branch | Meaning |
|--------|---------|
| `__no_hits__` | No alignment hit above threshold |
| `__em_demoted__` | Assigned by initial pass but demoted by EM — insufficient evidence |
| `__lca_broad__` | LCA resolved to root or a very high-level node (uninformative) |
| `__rank_capped__` | Assignment rank exceeded `--max-assignment-rank-level` |
| `__contaminants__` | User-marked contaminants |

Right-click `__no_hits__` → Inspect reads to export novel reads for downstream investigation.

### Damage panel

Shows C→T substitution frequency at each position from the 5′ end (blue) and G→A from the 3′
end (red). Classic aDNA "smile plot":

- **Authentic ancient signal**: C→T frequency at position 1 is > 5–10%, decaying over ~10 bp.
- **Modern contamination**: flat profile near sequencing error rate (~0.5–1%).
- **Number in title**: reads used for the damage calculation. Click a different taxon to refresh.

For multi-sample overlays: Ctrl+click multiple taxa to compare damage profiles side by side.

### Coverage panel

Shows where reads align across the best reference for the selected taxon:

- **Bar height** = number of reads at that reference position.
- **Flat, broad** coverage = typical genuine signal.
- **One or a few tall spikes** = stacking artefact (check `stack_concentration` in Top Taxa).

### Authentication panel

Per-authenticity-tier breakdown plus the composite score and its components.
Hover over any metric bar for a tooltip explaining what it measures.

### Spider chart (7 spokes)

A radar chart showing 7 independent lines of evidence for the selected taxon:

| Spoke | What it measures |
|-------|-----------------|
| Damage | Terminal C→T 5′ deamination fraction (0–1, where 1 = 100% deaminated) |
| Breadth | Fraction of best reference covered |
| Posterior | Mean RELIC-LCA posterior probability |
| Windows | Number of distinct reference windows covered |
| Reads | Weighted read count (log-scaled) |
| Blank ctrl | Inverse blank fraction (1 = not in controls; 0 = entirely in controls) |
| Composite | Combined authenticity score from all dimensions |

All spokes at maximum = strongest possible evidence. A lopsided chart with one low spoke
warrants scrutiny.

### Alignment inspector

Right-click any taxon → **Inspect reads**. Shows a sortable table of all reads assigned to
that taxon with: read ID, posterior, damage score, alignment score, reference accession.

Click a row to see the alignment sequence with mismatches highlighted. Filter by posterior
or damage. Export the read list as TSV or FASTA for downstream analysis.

### Analysis tab (View → Analyze, or shortcut **A**)

The Analysis tab has four sub-tabs:

#### Exploratory charts
17 chart types including heatmap, PCoA, alpha diversity, damage vs reads, rarefaction curves.
Select from the left panel; samples/taxa filters on the left; global options (log/linear scale,
font size, figure dimensions) at the bottom. Export as PNG, SVG, or CSV.

#### Community Analysis
Full community ecology suite (Horn-Morisita distance by default for aDNA):
- **PCoA / NMDS / PCA**: ordination with group ellipses and convex hulls
- **Alpha diversity**: Shannon H′, Simpson 1-D, Chao1, Pielou J′, Fisher α, Good's coverage
- **SIMPER**: taxa driving between-group differences
- **PERMANOVA / ANOSIM / betadisper**: significance tests
- **Envfit**: environmental vector overlays
Set scope (kingdom/rank/authenticity threshold) in the Scope wizard on the left.

#### Assembly Candidates
See [Section 10](#10-assembly-readiness).

#### Read Fate
See [Section 11](#11-read-fate).

### Sample filter

**View → Sample filter** (or the sample panel at the top): check/uncheck samples to include
or exclude from the tree and all panels. Useful for comparing sample subsets in merged databases.

### Colour palettes

**View → Colour palettes** (38 options) changes the taxon colour scheme in charts.
Per-taxon colour overrides: right-click a taxon in any chart → **Set colour**.

### Exporting from the GUI

**File → Export top taxa CSV**: all taxa in the current view as a CSV.

**File → Export BIOM v1.0**: taxa × samples count matrix for QIIME2 / phyloseq / R.

**File → Export HTML report**: standalone self-contained HTML summary report.

**File → Export compressed archive** (Ctrl+Shift+E): compress the current `.fillet` to a
`.fillet.zip` (~10× smaller) or `.fillet.zst` (faster, requires zstandard). Good for sharing.

**File → Open compressed database** (Ctrl+Shift+O): open a `.fillet.zip` or `.fillet.zst`
without manually decompressing.

**Analysis tab → Export**: PNG, SVG, or CSV from any chart.

### Reproducible code export

**Edit → Copy analysis code**: generates a Python snippet that reproduces the current chart
programmatically (useful for publication-ready figure refinement).

---

## 8. Ecological Plausibility

`fillet plausibility` queries GBIF (occurrence records) and palaeontological databases
(Neotoma, PBDB) to build a list of taxa known from your site's region and time period.
Taxa confirmed by this database get an `eco_support = TRUE` flag and a green leaf badge
in the GUI.

### Generate the plausibility TSV

```bash
fillet plausibility \
    --bbox    -130,48,-120,55 \          # WGS84: minLon,minLat,maxLon,maxLat
    --age-years 14000 \                  # sample age in years BP
    --taxa    animals plants mammals birds fungi \
    --out     plausibility/site_taxa.tsv
```

`--bbox` is in WGS84 decimal degrees. The search radius is automatically expanded based on
sample age (older samples use a larger geographic search area to account for past range shifts).

```bash
# Exclude GBIF (palaeo sources only):
--no-gbif

# Exclude palaeo (GBIF only — use for modern samples):
--no-palaeo

# Custom weight for confirmed taxa in the Bayesian prior:
--plausible-weight 2.0    # default: 1.0; raise to give more weight to confirmed taxa
```

### Use the TSV in classification

```bash
fillet metagenome ... \
    --regional-taxa      plausibility/site_taxa.tsv \
    --regional-prior-weight 1.0
```

In the GUI, confirmed plausible taxa show a green leaf badge in the tree.
Unconfirmed taxa are still shown but flagged as ecologically uncertain in the authentication panel.

---

## 9. Deconvolution

When Fillet assigns reads to a genus rather than a species (due to ambiguous alignment evidence),
deconvolution runs a targeted re-analysis using a larger, clade-specific reference database to
attempt species-level disambiguation. This is especially useful for bone samples with high
endogenous content, or any clade where species identity matters.

### Run deconvolution

Deconvolution runs automatically during `fillet metagenome` (unless `--no-deconvolve` is set).
To run it after the fact:

```bash
fillet deconvolve \
    --sample-dir results/MySample \
    --nodes /data/taxonomy/2026-03-31/nodes.dmp \
    --names /data/taxonomy/2026-03-31/names.dmp \
    --db /data/NCBI_NT \
    --threads 32
```

To target specific clades:

```bash
fillet deconvolve \
    --sample-dir results/MySample \
    --clades "Bison" "Ursus" \
    --sensitivity thorough \     # fast | balanced | thorough | exhaustive
    --nodes /data/taxonomy/2026-03-31/nodes.dmp \
    --names /data/taxonomy/2026-03-31/names.dmp \
    --db /data/NCBI_NT \
    --threads 32
```

Results update the `.fillet` database in place. The GUI shows deconvolution results
in the authentication panel (Bayes Factor for each species hypothesis).

### When to use deconvolution

- You have a genus-level hit (e.g. *Bison* sp.) and want to know if it is *B. priscus* or *B. bison*.
- A taxon is at 50% direct_conflicted_fraction — competing species in the same genus.
- Bone/tooth samples where species ID has archaeological significance.

### When not to use deconvolution

- Bacteria with very similar genomes (Lactobacillus, Clostridium) — the mini-DB may not have
  enough resolution; inspect reads manually instead.
- Very low read count (< 10 direct reads) — the deconvolution model will be underdetermined.

---

## 10. Assembly Readiness

`fillet assembly-candidates` identifies which classified organisms have sufficient read
depth and breadth to be worth pursuing for reference-mapped or de novo assembly with
external software (e.g. BWA, Bowtie2, SPAdes, Unicycler).

> **Important**: Fillet classifies a conservative subset of reads that would actually
> map in a direct alignment (conserved regions get LCA-elevated). Fillet estimates
> true mappable coverage using genome-type-specific correction factors:
> mito ×2.5, chloroplast ×3.0, bacteria ×4.0, nuclear ×7.0.
> These are preliminary estimates — calibrate with your own mapping data.

```bash
fillet assembly-candidates results/MySample/Libraries/MySample.fillet
```

Output columns include estimated depth, estimated breadth %, tier (A–D), and notes on
what genome types can/cannot be assessed given the database used.

### Tier meanings

| Tier | Criteria | Interpretation |
|------|----------|----------------|
| A | ≥50 direct reads (mito) or ≥200 (bacteria); ≥8 windows; stk ≤ 0.50 | Strong candidate for assembly |
| B | ≥15 reads (mito) or ≥50 (bacteria); ≥3 windows | Partial coverage — try assembly; may need enrichment |
| C | Below B thresholds | Low coverage — unlikely to assemble well |
| D | Very few reads | Detect-only; not suitable for assembly |
| COMPETITIVE | Two+ species in same genus, both Tier A/B, conflict_frac > 0.30 | Do not assemble independently — reads are ambiguous between species |

### Filter and export

```bash
# Only show bacteria, Tier A or B:
fillet assembly-candidates MySample.fillet \
    --kingdom bacteria \
    --min-tier B \
    --format tsv \
    --output assembly_candidates.tsv

# Adjust thresholds (use your own reference mapping data to calibrate):
fillet assembly-candidates MySample.fillet \
    --threshold mito_tier_a_reads=100 \
    --threshold mito_tier_a_windows=15
```

The same table is available in the GUI under **Analysis → Assembly Candidates**.

---

## 11. Read Fate

`fillet read-fate` shows where every read went through the pipeline — from input FASTQ
to final classification outcome. Useful for understanding pipeline efficiency and
diagnosing why reads were not classified.

```bash
fillet read-fate results/MySample/Libraries/MySample.fillet
```

Output shows a funnel table:

```
Stage          Fate                   Reads      % input   % stage
─────────────────────────────────────────────────────────────────
input          input             10,000,000     100.0%
preprocessing  dedup_removed      3,200,000      32.0%     32.0%
preprocessing  adapter_removed       45,000       0.5%      0.7%
preprocessing  length_filtered       12,000       0.1%      0.2%
alignment      no_hit             1,200,000      12.0%     17.6%
alignment      novel                150,000       1.5%      2.2%   ← aligned but unclassifiable
classification assigned           4,800,000      48.0%     70.4%
classification em_demoted           350,000       3.5%      5.1%
classification lca_broad            243,000       2.4%      3.6%
classification rank_capped           0
```

> **Note**: preprocessing drop counts (dedup/adapter/length) are available only for samples
> run with Fillet v0.9.0 or later (requires `pipeline_summary.json` in `RunData/<sample>/`).
> Older samples show classification-stage counts only.

The `novel` category — reads that aligned to the database but could not be classified —
are candidates for unknown organisms. Export them for BLAST or de novo analysis:

```bash
fillet export-unassigned MySample.fillet --status novel --output novel_reads.tsv
```

The same table is available in the GUI under **Analysis → Read Fate**.

---

## 12. Exporting and Sharing

### Compress for sharing

Fillet databases typically compress 8–12×:

```bash
# Create a .fillet.zip (universal — opens on any OS without extra tools):
fillet compress MySample.fillet

# Create a .fillet.zst (faster; requires zstandard Python package):
fillet compress MySample.fillet --format zst

# Compress multiple files at once:
fillet compress Libraries/*.fillet --outdir compressed/
```

### Decompress

```bash
fillet decompress MySample.fillet.zip
fillet decompress MySample.fillet.zst --outdir /tmp/
```

Or use **File → Open compressed database…** in the GUI — it decompresses transparently
and loads the database without any manual steps.

### Export unassigned reads

```bash
# Export all reads that were not assigned (for BLAST, de novo assembly, etc.):
fillet export-unassigned MySample.fillet --output unassigned.tsv

# Filter by specific status:
fillet export-unassigned MySample.fillet \
    --status no_hit lca_broad novel \
    --max-reads 50000 \
    --output novel_reads.tsv
```

### Software versions and methods text

```bash
# Print versions of all tools used:
fillet versions

# Generate a ready-to-paste methods paragraph:
fillet versions --methods \
    --nodes /data/taxonomy/2026-03-31/nodes.dmp \
    --blast-db-dir /data/NCBI_NT \
    --kraken-db /data/krakenuniq-nt

# Export versions table to TSV:
fillet versions --export versions.tsv
```

### Migrate old outputs

If you have outputs from a pre-v0.9 run (`.viewer.sqlite` files, flat directory layout):

```bash
fillet migrate-output results/old_batch/
# use --dry-run first to preview changes:
fillet migrate-output results/old_batch/ --dry-run
```

---

## 13. Merging Databases

Merge individual `.fillet` files into a combined multi-sample database:

```bash
fillet merge \
    --input Sample1.fillet Sample2.fillet Sample3.fillet \
    --output combined.fillet

# Exclude specific samples from the merge:
fillet merge --input *.fillet --output combined.fillet \
    --exclude-samples NegCtrl-1 NegCtrl-2
```

The merged database opens in the GUI just like a single-sample file — samples appear as
separate columns in the top taxa table and as separate pie segments in tree nodes.

> **Merge order matters**: the first database's taxonomy is authoritative. Put your highest-quality
> or most recent run first.

In the GUI, merge is also available via **File → Merge & Rerun RELIC-LCA** (Ctrl+M) — this
pools alignment evidence from all selected samples and runs a joint re-classification, which
produces better LCA disambiguation than merging independent runs.

---

## 14. Plots

Generate publication-quality figures from taxon summary TSV files:

```bash
# Stacked bar chart of top 20 taxa:
fillet plot \
    --input MySample.taxon_summary.tsv \
    --type stacked \
    --top-n 20 \
    --out figures/stacked_bar.png

# Stratigraphic plot (requires age column in TSVs):
fillet plot \
    --input Sample_D1.tsv Sample_D2.tsv Sample_D3.tsv \
    --type strat \
    --top-n 15 \
    --use-age \
    --out figures/strat.pdf

# Stratigraphic + palaeoclimate proxy (LR04 benthic stack or GISP2):
fillet plot \
    --input *.taxon_summary.tsv \
    --type strat-climate \
    --show-gisp2-b \
    --out figures/strat_climate.png

# Damage pattern (misincorporation) plot:
fillet plot \
    --input MySample.taxon_summary.tsv \
    --type damage \
    --taxa "Bison" "Mammuthus primigenius" "Equus ferus" \
    --out figures/damage.svg

# Heatmap (taxa × samples):
fillet plot \
    --input *.taxon_summary.tsv \
    --type heatmap \
    --top-n 30 \
    --normalize \
    --out figures/heatmap.png
```

All chart types also work interactively in the GUI under **View → Analyze** with live
controls and one-click export.

---

## 15. Re-running and Resuming

### Resume an interrupted run

Just re-run the same command. Completed stages are detected automatically:

```bash
fillet metagenome ...same flags as before...
```

Completed alignment chunks (`.maf` files) are reused. If the LAST DB was already built, it
is reused. If KrakenUniq screening was done, that report is reused.

### Jump to a specific stage

```bash
--from-stage classify      # skip preprocessing, DB build, and alignment
--from-stage align         # skip preprocessing and DB build; redo alignment
--from-stage build-db      # skip preprocessing and screening; rebuild DB and re-align
--from-stage screen        # skip preprocessing only
```

When jumping to `classify`, provide the MAF file explicitly if it is not in the default location:

```bash
fillet metagenome \
    --sample-id   MySample \
    --outdir      results/MySample \
    --query       preprocessing/MySample.dedup.fasta \
    --maf         alignment/MySample.last.maf \
    --from-stage  classify \
    --nodes /data/taxonomy/... --names /data/taxonomy/... \
    --min-composite-authenticity 0.30 \
    --yes
```

### Reclassify with different parameters (no re-alignment)

Classification parameters are fully independent of alignment — you can iterate on
`--min-composite-authenticity`, `--max-stack-concentration-filter`,
`--min-confident-read-fraction`, `--em-iterations`, `--regional-taxa`, and other
RELIC-LCA flags without re-aligning:

```bash
fillet metagenome \
    --sample-id MySample --outdir results/MySample \
    --query results/MySample/RunData/MySample/preprocessing/MySample.dedup.fasta \
    --from-stage classify \
    --nodes ... --names ... \
    --min-composite-authenticity 0.30 \
    --min-confident-read-fraction 0.15 \
    --max-stack-concentration-filter-eukaryotes 0.10 \
    --yes
```

---

## 16. Choosing Key Parameters

### Mode and reference mode

| Sample type | Recommended flags |
|-------------|-------------------|
| Sediment (Holocene–Pleistocene, mixed community) | `--ref-mode organelles-nuclear --mode mixed` |
| Bone or tooth (high endogenous, species ID needed) | `--ref-mode organelles-nuclear --mode mixed` + `fillet deconvolve` |
| Environmental water or modern soil | `--ref-mode bacteria-genome --mode bacteria-genome` |
| Organelle-only enriched library | `--ref-mode organelles --mode mixed` |

### Composite authenticity threshold

The composite authenticity score (0–1) combines damage, breadth, posterior, and blank fraction.
Rough guidance:

| Score | Interpretation |
|-------|----------------|
| > 0.6 | High confidence — multiple evidence lines consistent |
| 0.3–0.6 | Moderate — inspect spider chart and damage panel |
| 0.1–0.3 | Marginal — requires additional contextual support |
| < 0.1 | Low — likely stacking artefact or lab contaminant |

Apply a threshold at classification time:

```bash
--min-composite-authenticity 0.25    # removes ~50% of FPs in benchmark at zero TP cost
```

For environmental samples with little damage (modern DNA, very fresh sediment), set
`--composite-damage-weight-fungi 0` and consider omitting the damage component.

### Stack concentration filter

`stack_concentration` measures what fraction of reads pile onto a single reference window.
A value near 1.0 indicates stacking (false positive from conserved region).

```bash
--max-stack-concentration-filter 0.10             # bacteria-only datasets (safe)
--max-stack-concentration-filter-eukaryotes 0.10  # eukaryote-specific (safer for mixed)
```

> **Do not** apply `--max-stack-concentration-filter` to mixed-kingdom datasets — large
> eukaryote genomes (nuclear chromosomes) legitimately have `stack_concentration > 0.10`
> and will be incorrectly removed.

### EM iterations

```bash
--em-iterations 1    # default; one EM pass, usually sufficient
--em-iterations 3    # more passes for complex communities with many competing taxa
--em-iterations 0    # disable EM entirely — use for very large files (> 1 GB reads) to avoid memory pressure
```

### KrakenUniq thresholds

These control which taxa pass the screening step and enter the subset database:

```bash
--min-kraken-reads 5              # default; lower to 2 for rare taxa, raise to 10 for speed
--min-kraken-unique-kmers 50      # default; most important filter for avoiding false positives
                                   # raise to 100 for high-confidence-only screening
```

---

## 17. Troubleshooting

### Pipeline stalls during DB build

**Symptom**: `blastdbcmd` runs for hours with no output.

**Cause**: NFS I/O — `blastdbcmd` reads sequences from the NT BLAST database sequentially.
Over NFS, this can be very slow (30 min to several hours depending on taxon count and NFS throughput).

**Fix**: This is expected — let it run. After the first run for a batch, the subset database
is cached and subsequent re-classifications don't need to rebuild it.

If the DB build is truly stuck (no file size growth for 30+ min after the FASTA file was created):
```bash
# Check if the process is alive:
ps aux | grep blastdbcmd
# Check if disk is filling:
df -h /path/to/outdir
```

---

### Very large subset DB (> 30 GB)

**Symptom**: `blastdbcmd` extracts hundreds of thousands of sequences; lastdb runs out of RAM.

**Cause**: KrakenUniq screened too many taxa (often happens with highly contaminated samples
or very broad environmental communities).

**Fix**:
```bash
# Raise KrakenUniq thresholds (fewer taxa pass pre-screening):
--min-kraken-unique-kmers 100    # raise from 50 to 100
--min-kraken-reads 10            # raise from 5 to 10

# Cap sequences per taxon in the DB (auto-applies when RAM would be exceeded):
# Fillet auto-caps via --max-seqs-per-taxon in batch mode.
# For single-sample runs, set explicitly:
--max-seqs-per-taxon 6
```

---

### "No sequences extracted from BLAST DB"

**Cause**: KrakenUniq screened taxids that have no corresponding sequences in the NT BLAST
database (can happen if BLAST DB and taxonomy are from different dates).

**Fix**: Ensure `--blast-db-dir` and `--nodes`/`--names` are from the same NT release date.

---

### "No MAF file found after alignment"

**Cause**: LAST produced no alignments above `--last-min-score`.

**Fixes**:
- Lower score threshold: `--last-min-score 50` (default is 150)
- Check read length: very short reads (< 25 bp) may not align
- Check that the subset DB was built successfully (look for `.prj` file in `subset_last_db/`)

---

### GUI won't launch / ImportError: libharfbuzz.so.0

```bash
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:$LD_LIBRARY_PATH"
fillet gui
```

If this doesn't help, reinstall Qt via conda:
```bash
conda install -n fillet pyqt    # installs PyQt5 with bundled Qt libs
pip install -e ".[gui]"
fillet gui
```

---

### GUI opens but tree is blank

**Cause**: Database has no classified taxa (e.g. classification failed or all reads were
below the authenticity threshold).

**Check**:
```bash
sqlite3 MySample.fillet "SELECT COUNT(*) FROM taxon_summary WHERE cumulative_reads > 0;"
```

If this returns 0, the pipeline ran but produced no classifications. Common causes:
1. KrakenUniq found taxa but none survived RELIC-LCA filtering → try `--min-composite-authenticity 0`
2. `--from-stage classify` was used but the MAF file was not provided

---

### Kraken2 process stuck in D-state

Loading the 222 GB Kraken2 hash over NFS can take 15–60 minutes. The process will appear
hung. This is normal — wait. You can monitor progress with:

```bash
ls -lh /proc/$(pgrep kraken2)/fd/ 2>/dev/null | head
# The hash.k2d file size should show how much has been read
```

---

### Out of memory during classification

**Cause**: EM refinement materialises all posteriors in memory for large files.

**Fix**: Use `--em-iterations 0` to stream reads without EM. Classification quality is
slightly reduced but memory usage drops from O(reads × taxa) to O(taxa).

```bash
--em-iterations 0
```

---

### Database from different taxonomy version (merge errors)

When merging `.fillet` files built with different NCBI taxonomy releases, some taxids may
conflict. The first database's taxonomy wins (`INSERT OR IGNORE`). Always use the same
taxonomy `nodes.dmp` / `names.dmp` within a batch.

---

## Quick reference card

```
# Full pipeline (single sample):
fillet metagenome --sample-id S1 --outdir results/S1 \
    --fastq-r1 S1_R1.fastq.gz --fastq-r2 S1_R2.fastq.gz \
    --nodes nodes.dmp --names names.dmp \
    --kraken-db /data/krakenuniq-nt/ --blast-db-dir /data/NCBI_NT \
    --ref-mode organelles-nuclear --mode mixed \
    --threads 32 --yes

# Batch:
fillet batch --generate-template samples.xlsx    # fill in template
fillet batch --metadata samples.xlsx --outdir results/batch1 \
    --nodes nodes.dmp --names names.dmp \
    --kraken-db /data/krakenuniq-nt/ --blast-db-dir /data/NCBI_NT \
    --threads 64 --yes

# Monitor:
fillet batch-status --metadata results/batch1/Metadata/batch_metadata.tsv --outdir results/batch1

# GUI:
fillet gui results/MySample/Libraries/MySample.fillet

# Re-classify only (no re-alignment):
fillet metagenome --sample-id S1 --outdir results/S1 \
    --query results/S1/RunData/S1/preprocessing/S1.dedup.fasta \
    --from-stage classify \
    --nodes nodes.dmp --names names.dmp \
    --min-composite-authenticity 0.25 --yes

# Plausibility:
fillet plausibility --bbox -130,48,-120,55 --age-years 14000 \
    --taxa animals plants --out plausibility.tsv

# Assembly candidates:
fillet assembly-candidates MySample.fillet --min-tier B

# Read fate funnel:
fillet read-fate MySample.fillet

# Compress for sharing:
fillet compress MySample.fillet

# Software versions / methods text:
fillet versions --methods --nodes nodes.dmp --blast-db-dir /data/NCBI_NT
```

---

*See [FILLET_MANUAL.md](../FILLET_MANUAL.md) for algorithm details, [INSTALLATION.md](INSTALLATION.md)
for database download instructions, and `fillet <subcommand> --help` for the full parameter reference.*
