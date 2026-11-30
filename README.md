<p align="center">
  <img src="docs/assets/Fillet.png" alt="TackleBox: Fillet — aDNA Metagenomic Browser" width="900"/>
</p>

# TackleBox: Fillet

*(pronounced "fill-eh"🍁)*

**RELIC-LCA metagenomics pipeline and interactive browser for ancient environmental DNA**

[![License: AGPL-3.0](https://img.shields.io/badge/License-AGPL--3.0-blue.svg)](LICENSE)
[![Python ≥3.10](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](https://www.python.org)
[![Version](https://img.shields.io/badge/version-1.1.0-orange)](CHANGELOG.md)

Fillet is part of the [TackleBox](https://github.com/tjmurchie/TackleBox) suite of targeted
ancient DNA research tools developed at the [Hakai Institute](https://www.hakai.org/).

Fillet classifies ancient DNA metagenomes accurately — recovering reads that standard
LCA classifiers discard or misclassify because cytosine deamination (the hallmark of ancient
DNA) and reference-database biases reduce alignment scores below hard acceptance thresholds,
driving false-positive classifications. The RELIC-LCA algorithm
(**R**ead **E**vidence **L**ikelihoods for **I**nformed **C**lassifications — Lowest Common Ancestor)
treats alignment evidence as continuous rather than binary, retaining damaged authentic reads
while a multi-stage gating system prevents the false-positive inflation that a simple threshold
reduction would cause.

At Hakai's Ancient DNA Lab (Biodiversity Genomics division), we like to think of what we do as
fishing for DNA. We're trying to pull out the small fraction of target DNA we're interested in
from a sea of possible "DNA fish" (kind of like a fishing permit that only allows us to catch
specific species). TackleBox is the suite of tools we've developed to help with that targeted approach.

FlyGuide helps you understand and research your target "fish" through whole-ecosystem
species-list pulls of occurrence data (GBIF, Neotoma, and others), while also pulling all
available sequence data for your targets from NCBI for your genomic-scales of interest. Spinner
helps you filter those immense numbers of reference sequences to spin out noise, contamination,
and off-target sequences for bait capture or reference database builds. FlyForge filters further
and helps build the baits needed for massively complex RNA-bait hybridization capture of
metagenomes, built from the ground up for in-house RNA bait transcription. PalaeoSCOPE (Scalable
Custom Oligonucleotide Pools for Enrichment) ties all of that together into a manifest pipeline
for replicability and iterability.

But what do you do with your immense catch of "DNA fish" using the TackleBox toolset? That's where Fillet
(pronounced "fill-eh"🍁) comes in. Fillet is like a sashimi chef, carefully inspecting and
slicing your "DNA fish" into meaningful pieces of information, with built-in confidence
thresholds to tell you how much you can trust any call. Fillet takes care to ensure that DNA
damage, database completeness, and other forms of bias and error are considered at every step,
and that brittle LCA parameters don't force a classification when a sequence truly is best placed
at a higher taxonomic rank. That's all paired with a full GUI system to allow for data
exploration, exportation, sharing, and replicability. Fillet is built around a kind of
computational mekiki (目利き): knowing not just what you've caught, but what you can confidently
put on the plate.

**Benchmark results (most complex scenario — Yukon simulated bacteria + eukaryotes + ancient damage):**

| Classifier | TAS | TAS-FN | Recall | Divergence |
|---|---|---|---|---|
| **Fillet** | **0.896** | **0.721** | **0.907** | **0.012** |
| MEGAN | 0.697 | 0.119 | 0.782 | 0.085 |
| aMeta-MALT | 0.491 | 0.328 | 0.663 | 0.172 |
| HoLi | −0.140† | −0.352† | 0.361 | 0.500 |
| MALT | −0.275 | −0.234 | 0.268 | 0.543 |
| Kraken2 | −0.286 | −0.282 | 0.257 | 0.543 |

- **Recall** — how much of each read's true lineage was recovered (0 = no shared ancestry with the
  true taxon; 1 = exact species match). **Higher is better.**
- **Divergence** — how far a call reaches into the *wrong* branch beyond any real shared ancestry
  (0 = a correct call, or a conservative ancestor-level call that just stops short; 1 = a
  confident, fully wrong-branch call). **Lower is better.**
- **TAS** (Taxonomic Accuracy Score) = Recall − Divergence ∈ [−1, +1], normalized over each
  classifier's own classified reads only — a classifier that calls very few reads can still score
  high here, since reads it never touches at all don't enter this metric. **Higher is better.**
- **TAS-FN** — the same Recall/Divergence values, normalized over *all* simulated reads instead of
  just the classified ones, so reads a classifier never calls at all (false negatives) dilute the
  score too, the same way a wrong call already does. TAS-FN = TAS × (classified reads / total
  simulated reads) — same sign as TAS, scaled toward zero by the classified fraction, so it is
  **not** simply "always ≤ TAS": for a classifier with negative TAS, under-classifying moves
  TAS-FN *closer to zero* (i.e. higher), while over-classifying (e.g. HoLi, below) moves it
  further negative. **Higher is better.**

† HoLi over-classifies by 2.5× (see figure below) — its TAS is already negative here despite
scoring well on easier, lower-complexity scenarios.

![Fate of all simulated reads, up+bac+euk+damage scenario](docs/assets/simulated_read_fate_phase14.png)

_Benchmark note: Results from gargammel-simulated aDNA datasets. Simulation design and ground-truth taxa are derived from scenarios used in Murchie et al. (2026; Nature Communications, 17, 4868). These are Fillet-specific benchmarks conducted independently of that study. All 6 rows (table and figure) are computed by the same methodology (the Taxonomic Accuracy Score). Fillet's row is a final-gated rerun of the current code._

---

## Features

- **RELIC-LCA**: probabilistic, EM-refined Lowest Common Ancestor classifier — see [How RELIC-LCA works](#how-relic-lca-works) for the full multi-stage pipeline
- **RefKing reference database**: kingdom-partitioned NCBI NT subset (complete bacterial genomes; organelles for eukaryotes; chloroplasts for plants), built once per batch (or per sample in single-sample mode) — the DB build is the slowest step so batching multiple samples together saves days; filtered to remove adapter contamination, duplicate sequences, and reference-DB errors
- **Complete pipeline, one command**: paired FASTQ → preprocessing (fastp) → KrakenUniq screening → dynamically-built, per-sample-set RefKing LAST DB → LAST alignment → RELIC-LCA classification
- **Multi-proxy authenticity scoring**: DNA damage + reference breadth + LCA posterior + read count + stacking/Gini metrics → a classification-quality score (C) and an authenticity score (A) per taxon, a composite gate score, a separate blank-fraction (negative control) check, and a six-level evidence tier (T1-T6) that tallies the independent lines of evidence; UniqWeight and a GBIF/Neotoma-derived ecological plausibility prior act upstream, at alignment scoring and EM time respectively
- **Interactive Qt GUI**: MEGAN-like taxonomy tree, per-read alignment inspection, damage plots, 7-spoke LCA-assessment spider charts, virtual unclassified branch, plausibility badges (fossil support and ecological plausibility for region/age), full plot creation and export to publication figures or R code for further customization, community ecology workspace (ordination, diversity, PERMANOVA), assembly candidates, read fate funnel
- **Batch mode**: metadata spreadsheet → all samples processed → `.fltcomp` multi-sample SQLite viewer, replicate merging, blank-fraction contamination estimation
- **Ecological plausibility**: `fillet plausibility` queries GBIF + Neotoma/PBDB to build a regional taxa prior; plausible taxa flagged with `eco_support` in GUI
- **Deconvolution**: `fillet deconvolve` disambiguates genus-level hits to species (or subspecies/strains) using a targeted mini-DB extension that pulls in additional references to fully resolve cases such as *Bison priscus* vs *B. bison*
- **Assembly readiness**: `fillet assembly-candidates` tiers organisms by estimated assembly feasibility (Tier A–D + COMPETITIVE flag) with genome-type correction factors
- **Read fate accounting**: `fillet read-fate` produces a per-stage funnel from raw input → assigned/novel/unclassified, tracking where every read lands and why
- **Bait panel evaluation**: `fillet bait-eval` runs a FlyForge bare-bait FASTA through Fillet's real NT classifier to flag hybridization-capture baits at risk of losing capture competition to off-target kingdoms (bacteria, fungi, etc.), alongside taxonomic-distance-to-target scoring and a lineage-severity tier for off-target calls (bacteria/archaea worst, same-order near neighbours mildest)
- **Compression + portability**: `fillet compress/decompress` produces 8–12× smaller `.fillet.zip` / `.fillet.zst` archives for sharing; GUI opens compressed files transparently
- **Resumable**: every stage writes checkpoint markers; interrupted runs resume from the last complete chunk
- **Full provenance tracking**: `pipeline_params` table in every `.fillet` file; `fillet versions` generates methods-section text describing the software and run parameters used

---

## Quick Start

```bash
# Install
pip install -e ".[gui]"         # Qt GUI + core
# or
pip install -e "."              # core pipeline only (no GUI)

# Run full pipeline on paired-end FASTQ
fillet metagenome \
    --sample-id  MySample \
    --outdir     results/MySample \
    --fastq-r1   MySample_R1.fastq.gz \
    --fastq-r2   MySample_R2.fastq.gz \
    --nodes      /path/to/ncbi_taxonomy/nodes.dmp \
    --names      /path/to/ncbi_taxonomy/names.dmp \
    --kraken-db  /path/to/kraken_db/ \
    --blast-db-dir /path/to/ncbi_nt/ \
    --ref-mode   organelles-prokaryotes \
    --mode       mixed \
    --damage-mode ancient \
    --threads    16

# Open results in GUI
fillet gui results/MySample/Libraries/MySample.fillet
```

Prefer a guided setup? `fillet wizard` (or `fillet wizard --text` in a terminal) is the recommended way to start. It explains the three databases Fillet needs (NCBI nt, NCBI taxonomy, KrakenUniq screening database) and the ecological plausibility table, helps you set them up, loads your sample sheet, asks ten key decisions with recommended answers, checks everything (`fillet run --check` runs the same checks without a window), and saves a run profile (`.fillet_run.toml`), a launch script and a README, then optionally starts the run in `screen`/`nohup` so it survives logout. Follow a run later with `fillet wizard --monitor`. Settings you do not change keep Fillet's defaults. See [docs/WIZARD.md](docs/WIZARD.md) for the full walkthrough.

See [docs/GETTING_STARTED.md](docs/GETTING_STARTED.md) for a practical how-to guide (installation → single sample → batch → GUI → all post-classification tools), [FILLET_MANUAL.md](FILLET_MANUAL.md) for the full technical reference, and [docs/INSTALLATION.md](docs/INSTALLATION.md) for dependency setup.

---

## Installation

### Requirements

- Python ≥ 3.10
- [LAST](https://gitlab.com/mcfrith/last) (tested with v1454+) — `lastal`, `lastdb`, `last-train`
- [NCBI BLAST+](https://www.ncbi.nlm.nih.gov/books/NBK569861/) — `blastdbcmd`
- [KrakenUniq](https://github.com/fbreitwieser/krakenuniq) or [Kraken2](https://ccb.jhu.edu/software/kraken2/) (auto-detected)
- [fastp](https://github.com/OpenGene/fastp) or [AdapterRemoval2](https://github.com/MikkelSchubert/adapterremoval) for preprocessing

### Conda (recommended)

```bash
conda env create -f environment.yml
conda activate fillet
pip install -e ".[gui]"
```

### pip (pipeline only, no GUI)

```bash
pip install fillet
```

### From source

```bash
git clone https://github.com/tjmurchie/Fillet.git
cd Fillet
pip install -e ".[dev,gui]"
```

Full dependency details: [docs/INSTALLATION.md](docs/INSTALLATION.md)

---

## Databases required

| Database | Source | Notes |
|---|---|---|
| NCBI NT (BLAST format) | `fillet download-nt` (wraps NCBI's `update_blastdb.pl`) | Several hundred gigabytes (about 700 GB for a current snapshot); used by `blastdbcmd` to extract sequences |
| NCBI Taxonomy | `fillet update-taxonomy`, or automatically as part of `fillet download-nt` | `nodes.dmp` + `names.dmp`; a **separate** download from NT, not derived from it |
| KrakenUniq / Kraken2 NT DB | `fillet build-kraken-db` (wraps `krakenuniq-build`), or a prebuilt DB from SciLifeLab [1] | Used for fast first-pass screening |
| NT accession index | `fillet download-nt` (built automatically), or standalone via `fillet build-nt-index` | `nt_accession_index.tsv.gz`; enables RefKing per-kingdom filtering |

See ["Getting Fillet Ready"](#getting-fillet-ready) below for the full setup walkthrough, including
exactly which flags each command needs from the others.

[1] Mirabello & Oskolkov 2022 KrakenUniq NT database: https://doi.org/10.17044/scilifelab.20205504.v2

### Getting Fillet Ready

Before running `fillet metagenome` / `fillet batch`, you need an NT BLAST database and a
KrakenUniq screening database built from it. Fillet ships two commands that handle both,
wrapping NCBI's own `update_blastdb.pl` and KrakenUniq's own `krakenuniq-build` rather than
reimplementing either. Both commands (plus `build-nt-index` and `check-db`) show their progress as they run.

**Workflow A — fully Fillet-managed, one command for everything `build-kraken-db` needs.**

```bash
# Downloads/updates NT (wraps NCBI's own update_blastdb.pl -- resumable, safe to re-run if
# interrupted), then automatically builds nt_accession_index.tsv.gz, runs a per-volume
# integrity check, AND downloads NCBI's taxonomy tree (nodes.dmp/names.dmp) into
# --outdir/taxonomy/ -- everything build-kraken-db needs, from one command. Also writes a
# fillet_manifest.json, then prints a ready-to-run `fillet build-kraken-db` command with
# every path already filled in.
fillet download-nt --outdir /data/ncbi-nt
```

The folder name and the download date are not reliable; Fillet reads the snapshot date from the database itself and prints it. `download-nt` resolves the snapshot date from the BLAST DB's own metadata (never from `--outdir`'s name or from today's date) and prints it when it finishes, plus a WARNING if `--outdir`'s own basename looks date-shaped but does not match. Use the printed date if you want a self-documenting directory name.

Already maintain a separate, shared taxonomy directory reused across multiple NT downloads
instead of a fresh copy each time? Pass `--skip-taxonomy` (and run `fillet update-taxonomy`
yourself whenever you actually need a refresh) or `--taxonomy-outdir DIR` to redirect where this
step writes.

**Does `--nodes` / `--accession-index` get found automatically from `--blast-db-dir` when you
build the KrakenUniq DB? No — both are required, explicit paths, even though `download-nt` just
fetched both automatically.** This trips people up because `download-nt` *does* auto-generate
both the accession index and the taxonomy dump, writing them to predictable locations inside
`--outdir` (which is exactly why it now also prints the full `build-kraken-db` command for you at
the end — copy that instead of reconstructing the paths by hand) — but `build-kraken-db` itself
still won't go looking for either on its own; you always pass both paths explicitly. (Contrast
this with `fillet check-db`'s own `--accession-index` flag, which *does* default to
auto-discovering `<blast-db-dir>/nt_accession_index.tsv.gz` — that command doesn't also need a
taxonomy tree, so there was a sensible single default location to try.)

Paste the command `download-nt` printed above (filling in `--db-dir`, the one thing it can't
guess for you), or construct it yourself:

```bash
fillet build-kraken-db \
  --db-dir /data/kraken_dbs \
  --blast-db-dir /data/ncbi-nt \
  --nodes /data/ncbi-nt/taxonomy/nodes.dmp \
  --accession-index /data/ncbi-nt/nt_accession_index.tsv.gz \
  --auto-name-db-dir \
  --build-tier server
```

- **`--db-dir`** — where the KrakenUniq database gets built. Used exactly as given by default;
  see `--auto-name-db-dir` below for the alternative.
- **`--blast-db-dir`** — the NT BLAST DB directory from `download-nt` above (or your own
  pre-existing copy — see Workflow B below).
- **`--nodes`** — path to `nodes.dmp`, written automatically by `download-nt` above into
  `--outdir/taxonomy/` (or from a standalone `fillet update-taxonomy` run — see below). Required;
  not auto-discovered.
- **`--accession-index`** — path to `nt_accession_index.tsv.gz`, written automatically by
  `download-nt` directly inside its `--outdir` (or build it yourself with `fillet build-nt-index`
  — see below). Required; not auto-discovered.
- **`--build-tier`** — how aggressively to shrink the k-mer set: `workstation` (smallest, least
  RAM/disk), `server` (default, a typical lab server), or `hpc` (no shrink, needs the most
  RAM/disk). See [FILLET_MANUAL.md §6.10.1](FILLET_MANUAL.md#6101-resource-tiers-in-detail) for
  the full sizing table before picking one on an unfamiliar host.

**Workflow B — bring your own NT.** Already have an NT BLAST DB (your own download, a
lab-shared copy, a mirror)? Just point `--blast-db-dir` at it and skip step 1 — this is still
safe, because the NT snapshot date Fillet uses for naming/manifests is read from the BLAST DB's
own metadata (`blastdbcmd -db nt -info`), never trusted from your directory's name or from
today's date: the folder name and the download date are not reliable.

```bash
EXISTING_NT=/path/to/your/existing/nt   # already downloaded some other way -- no download-nt needed

# If your existing copy doesn't already have an accession index, build one first (several hours):
fillet build-nt-index --blast-db-dir "$EXISTING_NT"
# writes $EXISTING_NT/nt_accession_index.tsv.gz by default; pass --output to put it elsewhere

# Since download-nt (which auto-fetches taxonomy too) isn't being run here, get nodes.dmp
# separately if you haven't already:
fillet update-taxonomy --outdir /data/taxonomy/

fillet build-kraken-db \
  --db-dir /data/kraken_dbs \
  --blast-db-dir "$EXISTING_NT" \
  --nodes /data/taxonomy/YYYY-MM-DD/nodes.dmp \
  --accession-index "$EXISTING_NT/nt_accession_index.tsv.gz" \
  --auto-name-db-dir --build-tier server
```

**`--auto-name-db-dir` / `--db-name-prefix` / `--db-name-suffix`.** By default `--db-dir` is
used exactly as given. With `--auto-name-db-dir`, it's instead treated as a *parent* directory,
and the real build directory is auto-named
`{prefix}_KrakenUniq-RefKingKeep_NT{snapshot_date}_{suffix}` underneath it, using that same
real, verified NT snapshot date — e.g.
`--db-dir /data/kraken_dbs --db-name-prefix lab1 --auto-name-db-dir` on a 2026-09-05 snapshot
builds `/data/kraken_dbs/lab1_KrakenUniq-RefKingKeep_NT2026-09-05`. `prefix`/`suffix` are
optional and purely organizational; the `NT{date}` core always reflects the real snapshot, so
the directory name alone tells you (or a collaborator) exactly which NT snapshot a given
screening DB was built from — useful for citing a specific build, and for keeping multiple
KrakenUniq DBs straight over time. Every build also writes a `fillet_manifest.json` with a
citable build ID and the full parameter/version/exclusion record. See
[FILLET_MANUAL.md §6.11](FILLET_MANUAL.md#611-build-manifests-and-reproducibility) for the full
reproducibility system, and §6.11.3 specifically for the naming/date-resolution mechanics.

**KrakenUniq screening database — what's included, what isn't, and why.** By default, `fillet
build-kraken-db` builds a screening database covering complete bacterial/archaeal/viral genomes,
organelle genomes (mitochondrial/chloroplast) for eukaryotes, and taxonomic marker/barcode genes
(16S, ITS, CO1, rbcL, matK, etc.) — but **excludes eukaryote nuclear (chromosomal) genomes**,
predicted/computational sequences, and synthetic constructs. **If you need nuclear-genome-level
resolution for eukaryotes, Fillet's default screening database does not include eukaryote nuclear genomes** — eukaryote nuclear genomes make up ~76% of NCBI NT's total size, and including them
would require a database an order of magnitude larger (tens of TB at build time), worse
cross-species false-positive behavior at the screening stage, and impractical per-sample
screening time. See
[FILLET_MANUAL.md §6.10](FILLET_MANUAL.md#610-the-krakenuniq-screening-database-fillet-build-kraken-db)
for the full rationale and exactly what's included per kingdom.

**Verify your NT BLAST database before trusting it.** Some NCBI NT snapshot volumes have a
confirmed formatting defect where `blastdbcmd -entry <accession>` silently returns a completely
wrong, unrelated sequence (exit 0, no error) for a fraction of accessions — an external NCBI
download/formatting issue, not a Fillet bug, but one that can silently poison a reference database
built from an affected snapshot. Run `fillet check-db --blast-db-dir <dir>` any time you deploy a
new NT snapshot; `fillet batch`/`fillet metagenome` also run this automatically (cached, on by
default — a quick 3-accessions/volume sample; disable with `--skip-db-healthcheck`) before
building a reference database and refuse to proceed if it fails. A standalone, dependency-free
version of the same per-volume check — no Fillet install required — lives at
`tools/check_blastdb_integrity_standalone.py`, for handing to a collaborator, a database provider,
or running on a bare compute node; see
[FILLET_MANUAL.md §6.8](FILLET_MANUAL.md#68-reference-database-integrity-validation) for when to
reach for which, and the full background.

---

## CLI Reference

The full subcommand list (`fillet --help`), grouped by role — 38 subcommands total:

```
# Guided setup (launch wizard) and local database registry
fillet wizard                Open the launch wizard (window; --text for a terminal version; --monitor follows a run; --resume reopens)
fillet run                   Check (--check), print (--print-command), write (--emit) or run saved wizard profiles (.fillet_run.toml)
fillet db                    List, register, forget or scan the local database registry (NT, taxonomy, Kraken, LAST databases)

# Primary pipeline
fillet metagenome            Full pipeline: FASTQ → screen → build DB → align → classify
fillet batch                 Run the full pipeline on all samples from a metadata spreadsheet
fillet batch-metagenome      Run the metagenomics pipeline for multiple samples sharing one LAST DB per group
fillet workflow              Restartable BLAST/LAST alignment on FASTA, immediately classified (RELIC-LCA/viewer outputs)
fillet classify              Classification-only, from existing MAF/tabular alignments or an existing DB
fillet run-align             Restartable BLAST or LAST alignment wrapper with chunks, ETA, resume
fillet run-blast             Restartable BLASTn/megablast wrapper writing Fillet-friendly outfmt6
fillet build-db              Build a targeted LAST database for a set of taxids (subset of NCBI NT)
fillet init                  Create a runnable skeleton directory with config and sample sheets
fillet batch-status          Show progress of a running batch

# Viewing, reporting, and post-classification tools
fillet gui                   Open the interactive Qt desktop viewer
fillet view                  Build/rebuild the standalone HTML viewer from Fillet output TSVs
fillet serve-viewer          Serve a SQLite-backed viewer locally in your browser
fillet plot                  Generate stratigraphic or comparative plots from taxon_summary.tsv
fillet supplementary-report  Write a single, publication-ready per-taxon evidence table
fillet read-fate             Report what happened to every read through the pipeline
fillet assembly-candidates   Identify organisms with sufficient coverage for genome assembly
fillet deconvolve            Re-analyse specific ambiguous clades with a targeted mini reference DB for sharper resolution
fillet export-unassigned     Export unclassified reads as TSV from a .fillet file
fillet score-simulation      Grade an existing run's calls against known ART/gargammel simulation ground truth
fillet bait-eval             Evaluate a FlyForge bait panel's on/off-target hybridization-capture specificity
fillet bait-eval-rescore     Recompute bait-eval lineage severity for an existing bait_eval.tsv (no re-alignment)
fillet plausibility          Build an ecological plausibility TSV from GBIF and palaeo databases (FlyGuide integration)
fillet merge                 Merge multiple .fillet databases into a .fltcomp comparison file
fillet migrate-output        Migrate a flat output directory layout to the structured layout
fillet compress              Compress a .fillet or .fltcomp database for sharing or archiving
fillet decompress            Decompress a .fillet.zip or .fillet.zst archive back to a SQLite database
fillet versions              Print software versions for methods-section reproducibility

# Database and taxonomy setup tooling
fillet download-nt           Download/update the NCBI NT BLAST DB (also fetches taxonomy by default)
fillet update-taxonomy       Download NCBI's taxdump and extract nodes.dmp/names.dmp
fillet build-nt-index        Build nt_accession_index.tsv.gz for a BLAST DB directory
fillet check-db              Verify BLAST DB accession integrity (detects corrupted NT volumes)
fillet build-kraken-db       Build a KrakenUniq screening DB from an NT BLAST DB (see "Getting Fillet Ready" above)
fillet build-palaeo-db       (Re)build Fillet's bundled offline Quaternary palaeo-database used by plausibility
```

Every command documents its options with `fillet COMMAND -h`; `fillet -h` ends with a quick-start list.

### Key `fillet metagenome` / `fillet batch` options

`fillet batch` accepts the same reference-mode, alignment, and classification flags as
`fillet metagenome` (`--ref-mode`, `--last-m`, `--last-min-score`, `--mode`, and the full
"quick RELIC-LCA overrides" group) — they apply to the shared DB build and to every
sample's classification pass.

| Option | Default | Description |
|---|---|---|
| `--ref-mode` | `organelles-prokaryotes` | Reference preset. `organelles-prokaryotes` (default): organelle genomes and barcode markers for eukaryotes plus capped prokaryote whole-genome sequences (recommended for sedaDNA, and for mixed bacteria+eukaryote aDNA batches). The per-kingdom caps (manual section 6.3) apply to every taxon whose kingdom can be read from the taxonomy whichever preset is chosen, so `full`, `organelles-only` and `organelles-markers` differ from the default only for taxa of undetermined kingdom. `organelles-prokaryotes-no-plant-mito` exists but is **not recommended** — validated to increase plant-taxon false positives even in chloroplast-only samples (plant mito references act as an ambiguity dampener via cross-hitting related species' embedded chloroplast-derived sequence; see the manual's §"Key Parameter Decisions Explained"). Plant mitochondrial references are included by default everywhere else. |
| `--organelle-cap` / `--organelle-diversity-n` | unset (kingdom defaults, e.g. 15/8 for animals) | Override the diversity-selected organelle reference fetch-pool/keep-target caps (see the manual's §6.3.1 for the full per-kingdom cap table). `--organelle-cap 30 --organelle-diversity-n 10-15` is a reasonable increase to try if a species-of-interest is losing reference accessions to length-based tie-breaks — measured at only ~1.5–3.5 extra minutes of `lastdb` build time on a real production DB. Won't rescue every species (some, like moose/*Alces alces*, have reference depositions deep enough to need a much higher cap). |
| `--mode` | `auto` | Classification parameter set. `auto` (default): no profile, uses TOML config/explicit CLI flags only. `mixed` (recommended for most aDNA work): multi-kingdom noise-node suppression. Also: `bacteria-genome`, `animal-mito`, `plant-chloroplast`, `fungi-its`. |
| `--damage-mode` | `auto` | `ancient`: apply the bundled damage-aware substitution matrix. `modern`: standard matrix. `auto`: detect from damage statistics. |
| `--threads` | 80% of CPUs (min 4) | Total CPU thread budget. Default reserves ≥20% of CPUs for other users on shared servers. `fillet batch` runs samples one at a time, each with all N threads; `fillet batch-metagenome` splits its align + classify phase across parallel samples (see [Parallelisation](#parallelisation)). |
| `--kraken-db` | (required) | Path to KrakenUniq/Kraken2 database directory. |
| `--blast-db-dir` | (required) | Directory containing NCBI NT BLAST+ database files. |
| `--last-m` | **1000** (LAST's own default is 10) | Max seed matches per query position. LAST's low default was found to silently exclude a read's own correct-species candidate at conserved loci shared by many congeners — confirmed on real Phase13 benchmark data to cut region-wide false positives ~70–85% (see the manual's §7.9 for the full rationale). Pass `--last-m 10` to restore LAST's original behavior. |
| `--last-min-score` | LAST automatic | Minimum LAST alignment score. Recommended for ancient DNA: 150–180. |
| `--min-composite-authenticity` | **0.20** | Post-classification filter: remove taxa with composite authenticity < X. Applied by default on every CLI command (`classify`, `metagenome`, `batch`, `batch-metagenome`). This is the v1 side of the default composite gate (`composite_version = "hybrid_above_genus"`), which also removes taxa above genus rank whose `composite_authenticity_v2` is below 0.50 (`--min-composite-authenticity-v2`; 0.35 for the last surviving row of a lineage, `--min-composite-authenticity-v2-leaf`). `--min-composite-authenticity 0` switches off the v1 side only; add `--min-composite-authenticity-v2 0` (or `--composite-version 1`) to switch the gate off entirely. The assignment-stage and scoring defaults (`assignment_package_b` rules a/c on, `windows_capped_composite_gate` on, `outside_best_hit_floor` on with a 5.0 bitscore margin, `ref_taxid_mode = "max"`, `genus_evidence_alpha = 0.25` and `isolated_penalty_mode = "quality"` for animal taxa; together the validated benchmark configuration) and their opt-ins (`unconfigured_rank_entropy_ceiling`, `entropy_pullup_cap_at_lca`, ...) are config keys, not flags; the manual's section 15.6 table "Opt-in and non-default settings" lists each one with its measured effect (simulated data only). |
| `--from-stage` | (stage 0) | Resume from `screen`, `build-db`, `align`, or `classify`. |
| `--skip-db-healthcheck` | off | Skip the automatic `fillet check-db` pre-flight integrity check before building a reference database. Not recommended — only useful if the DB was already verified through other means. |
| `--em-iterations` | 1 | EM refinement iterations. Use 0 for streaming mode (files > 1 GB). |
| `--threads-per-sample` | 16 (`batch-metagenome`) | (`batch-metagenome` only) Minimum threads per sample; controls how many samples run in parallel. Has no effect on `fillet batch`, which always runs samples sequentially (a warning is printed if it is given there). See [Parallelisation](#parallelisation). |

Full option reference: `fillet metagenome --help` / `fillet batch --help`

---

## How RELIC-LCA works

Standard LCA classifiers (MEGAN, MALT) accept alignment hits above a hard bitscore fraction
of the best hit (e.g. 95%). Ancient DNA reads with C→T deamination have reduced alignment
scores to their true taxon — often landing just below this threshold while a spurious hit to
an unrelated taxon scores higher by chance. RELIC-LCA (**R**ead **E**vidence **L**ikelihoods
for **I**nformed **C**lassifications — Lowest Common Ancestor) addresses this with a
multi-stage pipeline that operates at both the per-read and per-taxon levels.

### Stage 1 — Hit filtering and per-kingdom identity/bitscore thresholds

Before any classification, raw LAST alignments are filtered by kingdom-specific minimum
percent identity and minimum bitscore thresholds:

- **Bacteria/Archaea**: minimum 90% identity, minimum bitscore 50
- **Eukaryotes (animals/fungi)**: minimum 95% identity (organelle alignments tolerate higher
  divergence, nuclear alignments require stricter filtering)
- **Plants**: minimum 85% identity for chloroplast loci (matK, rbcL are highly conserved
  across families)

Hits that pass these thresholds enter the RELIC weighting pipeline. Hits that fail are
dropped completely — they cannot participate in LCA computation or EM refinement.

### Stage 2 — Continuous bitscore weighting

Rather than a binary accept/reject threshold, RELIC assigns each hit a continuous weight:

```
weight(hit) = (bitscore / best_bitscore_for_this_read)²
```

The quadratic form sharpens discrimination: a hit at 98% of best scores 0.96, a hit at 80%
of best scores 0.64, and a hit at 50% of best scores 0.25. Weights are propagated up the
full NCBI taxonomy lineage to all ancestor nodes, so every ancestor of every hit taxon
accumulates evidence in proportion to how well-supported its descendants are.

### Stage 3 — Cross-clade graduated penalty

Hits to taxonomically distant organisms carry a graduated discount that reflects the
biological implausibility of the read truly belonging to that clade:

| Taxonomic distance of hit | Score multiplier |
|---|---|
| Same family or closer | 1.00 (no penalty) |
| Different family, same order | 0.60 |
| Different order, same class | 0.25 |
| Different class, same phylum | 0.08 |
| Different phylum | 0.02 |

This means a cross-phylum spurious hit (e.g., a mammal read matching a bacterial sequence)
contributes only 2% of its nominal weight. Cross-family hits within the same order are
still penalised to 60% — bacteria with conserved loci cannot easily masquerade as closely
related species in the same family.

### Stage 4 — Genus soft-cap and per-genus hit deduplication

Two mechanisms prevent over-representation of single over-sequenced genera:

**Genus soft-cap**: Both the true positive species *and* any sister-FP species within
`genus_soft_cap_tbf_fraction` (default 0.80, the same value as `top_bitscore_fraction`) of
the genus-best bitscore survive hit filtering. This ensures the LCA is pulled to the
genus level (the correct ancestor) rather than to a false-positive species whose hit happens
to edge out the true species by a small margin.

**`max_hits_per_genus=1`** (default): Taken alone, this rule's own selection step retains
only the single best-scoring hit per genus. In practice, at default settings, it does NOT
collapse a multi-species genus to one representative — the genus soft-cap above re-admits
every other same-genus hit that already survived candidate filtering, which is a
mathematical tautology at its default fraction (see `FILLET_MANUAL.md` section 8.5 for the
full derivation and a worked example).

### Stage 5 — Bayesian LCA descent with two-condition gate

The filtered, weighted hits are used to descend the taxonomy tree from the root. At each
node, descent to a child requires **both** conditions simultaneously:

1. **Evidence concentration**: the child holds ≥ 50% of the current node's accumulated weight
2. **Competitive margin**: the child's weight exceeds the second-best child by ≥ 15%

When either condition fails, the read is assigned to the current node — the most specific
taxon the evidence can support without overreaching. A read with genuine evidence for a
single species satisfies both conditions all the way down to species level. A read with
ambiguous hits to multiple genera fails the competitive margin at genus level and is
assigned to family or order — the true LCA.

### Stage 6 — EM refinement (Expectation-Maximization)

After an initial classification pass, an EM refinement pass (`--em-iterations`, default 1) re-weights
ambiguous read assignments (posterior below 0.80) using within-sample abundance estimates as priors:

- **E-step**: given current taxon abundance estimates, compute the posterior probability
  that each read belongs to each taxon it has hits to
- **M-step**: update taxon abundance estimates as the sum of posterior probabilities across
  all reads

The effect is substantial: a taxon with 200,000 reads exerts a strong prior for borderline
ambiguous reads — their hits are re-weighted toward the abundant taxon. A spurious 3-read
assignment to an unlikely taxon has its posterior driven to near-zero by the EM prior,
and is demoted to `__em_demoted__` in the virtual unclassified branch. This is the primary
mechanism by which Fillet suppresses low-count false positives that survive the LCA gate.

For files > 1 GB, use `--em-iterations 0` to run in streaming mode (no EM; reads processed
once without materialising the full hit set in memory). Damage-aware scoring under
`damage_mode = "auto"` is unaffected either way — it runs via a bounded pre-pass antiquity
probe independent of `em_iterations` (see `[damage] antiquity_probe_reads` in the manual).

### Stage 7 — DNA damage-aware alignment (aDNA substitution matrix)

LAST alignment uses a custom substitution matrix developed for Fillet (`nt_adna_deamination_aware.train`),
a hand-edited derivative of the bundled `nt_adna_aggressive.train` in which the C→T and G→A
penalties were manually reduced. This matrix:

- Assigns lower mismatch penalties to C→T substitutions at the 5′ end and G→A at the 3′ end
- Allows genuinely deaminated reads to align at competitive bitscores to their true taxon,
  rather than being outcompeted by a modern-like hit to an unrelated taxon

After classification, Fillet computes per-taxon damage statistics independently:

- **C→T 5′ rate**: frequency of C→T at each of positions 1–30 from the read 5′ end
- **G→A 3′ rate**: frequency of G→A at each of positions 1–30 from the read 3′ end
- **Mean damage score**: weighted average of the terminal substitution rates across all
  reads assigned to the taxon

These are displayed as the characteristic "smile plot" in the GUI's Damage panel.

**Optional: post-hoc soft-clip damage recovery.** LAST's local alignment structurally
cannot place a mismatch in a hit's first 1-3 aligned positions, so real terminal damage
there is often soft-clipped out before Fillet ever sees it. Setting
`[damage.recovery].blastdb_dir` to a real NCBI NT BLAST+ database (off by default)
reconstructs those clipped columns for damage *assessment* only, using the read's own
sequence plus a `blastdbcmd`-fetched true reference flank — the underlying alignment and
scoring mechanism itself is never re-run or modified. That is not the same as "zero
classification risk", though: when recovering previously-clipped damage signal correctly
flips a sample's `is_ancient` decision, the (untouched) antiquity-aware candidate-widening
logic activates for the first time on that sample and does reassign a real minority of
reads — an intended, correct consequence of fixing an under-reporting bug, not a
side-effect to avoid. See FILLET_MANUAL.md Section 8.15 for the safety mechanisms, known
limitations, and configuration keys.

### Stage 8 — UniqWeight: per-alignment uniqueness weighting

UniqWeight addresses a fundamental problem in metagenomic classification: many organisms
share highly conserved genomic regions (the rbcL gene in plants, the 16S rRNA in bacteria,
conserved mitochondrial loci across mammals). A read from *Carex* (sedge) aligning to a
conserved chloroplast region will produce equally good alignments to every grass, wheat,
and bamboo in the database — the bitscore carries no discriminatory information.

UniqWeight multiplies each alignment's bitscore by a **uniqueness weight** for the specific
reference window the read maps to:

```
uniqueness_weight(window) = 1 / (number of database sequences with a hit to this window)
```

Alignments to highly-conserved windows (hit by thousands of sequences) are downweighted
toward zero. Alignments to unique windows (hit by only one sequence) retain their full
bitscore. The effect: LCA classification is driven by the discriminatory alignments, not
by the noise of conserved-locus cross-hits.

UniqWeight operates at the per-position level — a 150 bp read may overlap both a conserved
stem loop and a unique flanking region, and the uniqueness weight reflects the average
across all overlapping windows.

### Stage 9 — Reference-relative stacking metrics

A common false-positive pattern in metagenomic alignment is **stacking**: reads pile
onto one short hotspot of a reference (often a conserved locus or repetitive element)
while the rest of the reference has zero coverage. Fillet tracks three reference-relative
coverage metrics per taxon:

**`n_covered_windows`**: The number of non-overlapping 500 bp windows across all
reference sequences for this taxon that have at least one read mapping. A genuine
taxon with reads spread across its genome will have dozens to thousands of covered
windows. A stacking artifact will have 1–3 windows no matter how many reads it has.

**`mean_windows_per_ref`**: The average covered windows across all reference sequences
for this taxon. Values of 1–2 are stacking signatures; values of 10–1000 indicate
genuine coverage breadth.

**`max_per_ref_ses` (Saturated Evidence Score)**: The SES of the single highest-covered
reference sequence. SES is the total aligned-position count across all reads mapping to
that reference — a proxy for sequencing depth × reference length. Very high SES with
very few windows (e.g., SES = 50,000, windows = 2) is the diagnostic signature of
reads stacking onto a short conserved locus within a large genome.

**`stack_concentration`**: The fraction of all reads mapping to the single most-covered
locus. Values > 0.10 (more than 10% of reads at one spot) are flagged as potential
stacking artifacts. Values > 0.93 for eukaryotes trigger automatic exclusion.

**`gini_coefficient`**: Measures the evenness of read distribution across all reference
positions using the Gini inequality index (0 = perfectly even, 1 = all reads at one
position). Genuine taxa with reads spread across a genome have Gini ≈ 0.6–0.9 (some
natural unevenness). Stacking artifacts have Gini ≈ 1.0. Used as a component of
composite authenticity scoring.

### Stage 10 — Blank/negative-control fraction

If negative control libraries are included in the batch metadata (`sample_type =
extraction_blank` or `library_blank`), Fillet computes for each taxon:

```
blank_fraction = neg_weighted_reads / (sample_weighted_reads + neg_weighted_reads)
```

A `blank_fraction` near 0 means the taxon is absent from negative controls — consistent
with genuine environmental signal. A `blank_fraction` near 1 means the taxon appears as
strongly in the blank as in the sample — almost certainly contamination. Values between
0.1 and 0.5 are flagged as "borderline" and carry reduced composite authenticity scores.
A second, depth-normalised rule (`blank_rate_ratio`, the taxon's per-library-read rate in the
pooled blanks over its rate in the sample) also flags a taxon (tier T6) at or above
`[summary] blank_rate_ratio_reject` (default 3.0, guarded by `blank_rate_ratio_min_blank_reads`);
both are uncalibrated heuristics and 0 disables them. Blank-control rows themselves are not graded.

The blank fraction is displayed as one of the seven spokes on the spider chart (inverted:
high spoke = low contamination risk) as **Blank ctrl**.

### Stage 11 — Ecological plausibility prior (optional)

`fillet plausibility` queries GBIF (modern occurrence records) and Neotoma/PBDB
(palaeontological range databases) — plus a bundled offline Quaternary database as an
automatic fallback when the network/FlyGuide isn't reachable — to assess whether each
detected taxon is ecologically plausible given the site's location, sediment age, and
taxonomic group. The common case is a single GPS coordinate with a precision setting:

```bash
# --point: WGS84 lat,lon. --precision: precise=15km / site=60km / local=200km / region=600km
# (deliberately generous, see manual). --bbox "minLon,minLat,maxLon,maxLat" also works directly
# instead of --point/--precision, if you already know the exact search extent.
fillet plausibility \
    --point     64.06,-139.43 \
    --precision site \
    --age-years 15000 \
    --taxa      mammals plants fungi \
    --out       plausibility.tsv
```

Rather than a flat yes/no, every taxon gets one of three graduated weights depending on how
far from the site it was actually confirmed — native (1.25), nearby-regional-buffer
(0.875), or continental-broad (0.55) — with unconfirmed taxa staying neutral (1.0), never
treated as "confirmed implausible." The output TSV is passed to `fillet classify
--regional-taxa` (same flag on `batch`/`metagenome`/`batch-metagenome`) to apply this as a
soft prior during RELIC-LCA scoring — it never removes a taxon from output on its own. In
the GUI, plausible taxa show a green leaf badge; taxa caught by the two experimental,
off-by-default implausibility gates show a red-globe badge with a full explanation in the
**Plausibility Audit** tab (nothing is ever silently dropped). See `FILLET_MANUAL.md`
§13.2 for the full walkthrough, including the coverage-density safeguard for chronically
undersampled taxonomic groups and how to build/use a hand-curated regional-taxa table.

**Batches spanning multiple regions**: `fillet batch`'s metadata sheet already has
`latitude`/`longitude`/`age_BP` columns per sample — fill those in (plus optional
`eco_precision`/`eco_radius_km`/`eco_taxa`) and each sample automatically gets its own
plausibility table built and cached from its own site, rather than one shared
`--regional-taxa` file forced across a batch that spans different regions. See
`FILLET_MANUAL.md` §13.2.8; disable with `--no-per-sample-plausibility`.

**Implausible verdicts** (`implausible_fossil_range`, weight `--implausible-weight`, default
0.50): a taxon with many independent fossil records far from the site and none near it is
down-weighted, but only when a GBIF layer was loaded, the taxon's group is sampled all
around the site, and the taxon is not exempt (`--never-implausible FILE` replaces the bundled
list of humans, domesticates, 19 crops, *Equus ferus* and commensals; `--no-never-implausible`
switches it off; listed taxa get no support from modern GBIF records alone unless you declare
them with `--plausible-taxa FILE` / `--plausible-taxon "Zea mays:1.5"`) or in
a no-verdict clade (marine and migratory taxa). Rows match by taxid first, so homonym genera
never share a weight; `[summary] eco_support_min_tier` sets which tiers give eco_support.
See `FILLET_MANUAL.md` §13.2.9.

### Stage 12 — Composite authenticity score and authentication tiers

All per-taxon metrics are combined into a single **composite authenticity score** ∈ [0, 1],
calibrated against a benchmark achieving an AUROC of 0.71 for true/false-positive separation:

```
composite = 0.04 × posterior_ok        (mean_posterior, clamped 0-1)
          + 0.03 × windows_ok          (mean_windows_per_ref, log-scaled, saturates ~100/ref)
          + 0.20 × gini_ok             (1 − coverage_gini)
          + 0.06 × ses_ok              (1 / stack_excess_score, clamped)
          + breadth_w × breadth_ok     (best_reference_breadth; breadth_w = 0.29 + 0.15×(1−damage_w))
          + 0.15 × damage_w × damage_ok  (mean_damage_score; damage_w down-weighted for
                                           short-reference kingdoms, e.g. fungal ITS)
          + 0.05 × per_ref_ses_ok      (1 / max_per_ref_ses, catches stacking diluted by clean refs)
          + 0.18 × reads_ok            (evidence_reads, log-scaled, saturates ~10,000)
```

The composite score gates which taxa are reported. It is distinct from the **evidence tier**
(`authenticity_tier`, T1-T6; default scheme `c6`), which is not a score threshold but a yes/no
tally of independent evidence lines, one per spoke of the spider chart below plus ecological
plausibility: Damage, Coverage, Posterior, direct Reads, Blank ctrl (only when the run has a
blank control), Robustness, Identity (species rank and below) and plausibility. Only lines that
can be assessed for the taxon count, so a missing blank control or regional table is never held
against it. A stacking warning never gives T1; at species rank and below it is also at best T3.
The tier is a display and output-selection number only: nothing in classification reads it.
The tier names follow the MetaMerge support levels:

| Tier | Badge | MetaMerge support level | Criteria (scheme c6) |
|------|-------|-------------------------|----------------------|
| T1 | ★ | Very high confidence | every assessable line met, at least five lines assessable |
| T2 | ● | High confidence | at least three lines met, nothing unmet except possibly a moderate Coverage shortfall; also the cap for an undamaged or UDG-treated library |
| T3 | ◆ | Supported | at most two lines unmet, at least two met |
| T4 | ▲ | Tentative | at least one line met (also the cap for damage clearly below the library's) |
| T5 | ○ | Weak support | no line met: detected, nothing else |
| T6 | ✕ | Blank-associated | flagged: marked as contaminant, blank fraction above 0.5, or a high blank rate ratio |

Damage can only lower a tier, never raise it. The thresholds were calibrated on simulated
benchmark libraries and are provisional until validated on real data; the previous schemes
(`c5`, `legacy`) stay selectable and each file records the scheme it was made with. See
`FILLET_MANUAL.md` §9.3. A T1 is "strongly supported", not a guarantee: a call to a
near-identical sister species can meet every line.

A separate 3-level `confidence_tier` (HIGH/MEDIUM/LOW) summarises raw evidence *quality*
(read count, stacking, window breadth) independently of the evidence tier above.

---

## The 7-spoke spider chart

Every taxon in the GUI (and every static per-taxon authentication panel from
`fillet supplementary-report`) has a chart summarising all RELIC evidence dimensions.
Each spoke is drawn as a filled coloured wedge (not a line), independently shaded by
its own value on a 5-colour scale (red → orange → yellow → yellow-green → green,
quintiles of the 0–1 range). The normalisation logic lives in `authenticity_spokes.py`
(no Qt dependency) and is shared identically between the GUI (`gui/spider_widget.py`)
and the static plots (`damage_plots.py`).

| Spoke | What it shows |
|---|---|
| **Damage** | Excess terminal C→T / G→A rate above the interior background (95% lower bound), so a handful of reads cannot fill the wedge; green at 5% excess or more (whole-read alignment). Red means no detectable deamination: expected for modern or UDG-treated libraries, and it does not by itself make a call wrong. N/A with fewer than 20 terminal observations or in a UDG-treated library |
| **Coverage** | How evenly the reads cover the best reference compared with random placement of the same number of reads, plus the largest unexplained gap; shallow but even coverage scores high. The displayed value is further lowered when a stacking warning fires (graded by the stack excess score) and, a little, when the read depth is very uneven (spiky depth within the covered region, at most to 0.80 of the value); both adjustments are display and tier only and are recorded with the run |
| **Posterior** | Mean EM posterior rescaled 0.80 → 0 and 1.00 → 1. High Posterior with low Coverage is the classic single-locus-stacking false-positive signature |
| **Reads** | Reads assigned to this taxon and its descendants on a log scale (10 → 0.2, 200 → 0.6, 1,000 → 0.8, 5,000 or more → 1) |
| **Blank ctrl** | How strongly the taxon is depleted in blank controls relative to the sample (per-read rates, evidence-weighted). N/A when the run has no blank |
| **Robustness** | Low read-level ambiguity (entropy against the rank's own ceiling) and unique, non-conserved loci: could another taxon explain the same evidence? |
| **Identity** | Percent identity after discounting terminal deamination mismatches (99.5% → 1, 95% → 0). Low values suggest an unsampled relative, so the call may be right only at a higher rank. **Not** the raw percent identity |

An N/A spoke (grey, drawn at mid-radius) means "not measurable here", never "good" or "bad",
and is left out of the scores. The chart carries two scores in its header:

- **C (classification quality)**: is this the right organism at this rank? A weighted geometric
  mean of Coverage, Reads, Posterior and Robustness (Identity can only lower it, at species
  rank). One weak spoke visibly lowers C. It is drawn dashed when Coverage is N/A.
- **A (authenticity)**: does it look ancient and endogenous rather than a contaminant? Built from
  the taxon's own damage and, when the run has blank controls, its depletion in the blanks. A
  shows a dash when nothing can be judged, never a perfect score.

The chart ring is split: the arc over Damage and Blank ctrl is coloured by A, the arc over the
other five spokes by C. The evidence tier (T1-T6, see Stage 12) is shown as a badge in the centre
with the number of lines met out of those assessed, and a neutral ecological-context badge sits
under the scores. C and A are evidence strengths, not probabilities, and false positives built
from reads of a close relative can still score well: read them together with the tier, the
ecological badge and the blank result. Real ancient DNA taxa typically show a distinctive "wing"
shape: high Damage, Coverage and Identity, with moderate Reads and Posterior (many reads are
LCA-assigned to ancestor nodes, and EM posteriors are naturally below 1 in complex communities).
See `FILLET_MANUAL.md` §11.3.

---

## RefKing reference database architecture

The RefKing database is Fillet's kingdom-partitioned reference strategy. Rather than aligning
against all of NCBI NT, Fillet dynamically builds a small, targeted LAST database containing
only the sequences relevant to the taxa screened by KrakenUniq. Kingdom-specific filtering
rules ensure each kingdom is represented by its most informative reference sequences:

- **Bacteria/Archaea**: complete or chromosome-level genomes preferred; ≤ 3 sequences per
  taxon; length cap: real genomes typically ≤ 10 Mb, hard ceiling enforced at 15 Mb (safety
  margin above typical genome size); short amplicons (≤ 1,500 bp) excluded. Complete genomes
  are preferred because they provide full-genome breadth evidence, enabling stacking detection.
- **Eukaryotes (animals)**: mitochondrial genomes (up to 15 fetched, the 8 most diverse kept) plus
  barcode markers; nuclear chromosomes are never included. Mitochondria provide the richest
  ancient DNA signal for animals.
- **Plants**: chloroplast genomes only (`nuclear_chrom_cap=0`). Plant nuclear chromosomes
  are excluded because conserved nuclear loci (rbcL, matK, intergenic tRNAs) are shared
  across entire plant families, making classification to species or genus impossible and
  generating large numbers of false-positive family-level or order-level LCA assignments.
- **Viruses**: all qualifying sequences passing the identity and length filters.

### Per-batch shared DB (recommended)

When running `fillet batch` or `fillet batch-metagenome`, the RefKing DB is built **once for
the entire batch** from the union of taxids screened across all samples. All samples then align
against this shared LAST DB. This is the recommended approach because:

- **DB build is the single slowest step** — it can take 30–90 minutes for a full bacterial +
  eukaryote DB. Building it once for 10 samples instead of 10 separate times saves hours.
- The shared DB automatically contains the union of all relevant taxa across the whole study,
  so cross-sample comparisons are on equal footing.
- Memory usage is reduced: the shared LAST DB is loaded into OS page cache once and reused
  by every sample's alignment (including the concurrent samples of `batch-metagenome`).

The shared DB is stored in `shared_last_db/` directly under the batch output directory and is
reused on `--resume` restarts.

### Per-sample DB (single-sample mode)

Running `fillet metagenome` on a single sample builds its own DB from that sample's screened
taxids. The resulting LAST DB typically contains 50,000–500,000 sequences, fits in RAM,
and aligns an entire aDNA library in minutes rather than hours.

### Custom local reference database

You can supply your own curated FASTA files as additional reference sequences:

```bash
fillet batch --metadata samples.tsv --custom-ref-fastas custom_refs.fasta ...
```

This is useful for:
- Including sequences not in NCBI NT (e.g. unpublished mitogenomes, lab reference sequences)
- Forcing inclusion of specific sequences for targeted species
- Replacing low-quality NT sequences with curated assemblies

Custom sequences are merged with the NT-derived sequences during the DB build step and receive
the same RELIC-LCA treatment as NT sequences. FASTA headers must include a valid NCBI taxid
in the format `kraken:taxid|TAXID` or `|taxid|TAXID|`.

This architecture reduces false-positive taxa by **47% in bacteria-only scenarios** and
**17–29% in mixed bacteria+eukaryote scenarios** compared to unrestricted NT alignment,
at zero false-negative cost in all validated benchmark scenarios.

---

## Output files

Output uses a structured folder layout under `{outdir}`:

| Path | Description |
|---|---|
| `Libraries/{prefix}.fillet` | Self-contained SQLite: taxa, reads, damage, coverage, pipeline provenance |
| `Libraries/{merged_group}.fltmerge` | Pre-LCA merged replicate database (MAF-merged across libraries) |
| `Libraries/Batched-Compare/batch.fltcomp` | Multi-sample comparison database (all samples merged) |
| `Libraries/Merged-Replicates/` | Merged-replicate working files (pre-LCA MAF merges) |
| `RunData/{prefix}/` | Per-sample working files: screening, alignment chunks, RefKing DB |
| `Analyses/{prefix}/` | Per-sample outputs: TSVs below, plus damage/FLD plots, deconvolution results |
| `Analyses/{prefix}/{prefix}.taxon_summary.tsv` | Per-taxon TSV: reads, damage, breadth, posterior, blank fraction, composite authenticity, RPM, quality flags |
| `Analyses/{prefix}/{prefix}.read_assignments.tsv` | Per-read TSV: assigned taxid, posterior, entropy, damage scores, EM refinement flag |
| `Analyses/{prefix}/{prefix}.viewer.html` | Standalone HTML viewer (embedded data, no server needed) |
| `Analyses/{prefix}/{prefix}.read_ledger.csv.gz` | Per-read fate ledger (`--read-ledger compact\|full`): one row per input read, preprocessing → screening → alignment → hit filtering → RELIC-LCA → post-classification, with the exact stage/decision/reason for its outcome. Can also be built after the fact for an already-completed run via `fillet read-fate --rebuild-ledger` — see `FILLET_MANUAL.md` §13.4.1 |
| `Analyses/{prefix}/fillet_*.tsv`, `fillet_damage.csv` | This sample's own copy of the five interop exports (MetaMerge input, MEGAN counts, damage CSV, read2tax, lineage counts) |
| `Analyses/{prefix}/fillet_exports.samples` | Which sample ID(s) that folder's exports cover (lets a re-run with zero rows clear the sample's old rows) |
| `fillet_metamerge_input.tsv`, `fillet_megan_counts.tsv`, `fillet_damage.csv`, `fillet_read2tax.tsv`, `fillet_lineage_counts.tsv` | Run-wide copies, rebuilt from every `Analyses/*/` folder that has a `fillet_exports.samples` file (once at the end of a batch) |
| `.fillet_exports.lock` | Lock file serialising updates of the run-wide exports across threads and processes; safe to ignore |
| `Metadata/` | Batch metadata spreadsheets and plausibility tables |
| `Benchmarks/` | Benchmark CSV/dashboard (`--benchmark`) + simulation/TAS cross-classifier comparison output |
| `pipeline_runtime.json` | Machine-readable stage timing and read counts |

The run-wide export files describe every sample that has a per-sample export
folder in that output directory, including samples from earlier runs into the
same folder and replicate-group pseudo-samples (whose rows sit alongside their
member libraries). A sample that is renamed or dropped keeps appearing until its
`Analyses/<sample>/` folder (or its `fillet_exports.samples` file) is removed. A
replicate-group merge that fails removes its own sidecar so it is not folded in.
Rows for samples without a per-sample folder are kept.
Sample IDs are used as folder names, so IDs that are empty, contain `/` or `\`,
start with `.`, or contain control characters are rejected up front.
A plain `fillet classify -o DIR` keeps writing the five files directly into
`DIR` (merging by sample ID).

---

## Interactive GUI

```bash
fillet gui path/to/Libraries/sample.fillet
fillet gui path/to/Libraries/Batched-Compare/batch.fltcomp   # multi-sample view
```

**Panels:**
- **Taxonomy tree**: Reingold-Tilford layout, pie-chart nodes, per-sample proportions, six-level evidence tier badges T1-T6 (★●◆▲○✕), sqrt/linear/log radius scaling, smart collapse for large trees
- **Spider chart**: 7-spoke filled-wedge chart (Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity) with the C (classification quality) and A (authenticity) scores in the header and a split ring coloured by C and A, and the T1-T6 evidence tier in the centre — an at-a-glance RELIC evidence summary per taxon
- **Top taxa table**: switchable normalisation (reads / RPM / relative abundance), quality flags, damage scores, review marks
- **Coverage panel**: per-reference read depth tracks for any selected taxon — visualise breadth vs stacking
- **Damage panel**: C→T 5′ / G→A 3′ frequency curves, fragment length distribution; loads a ≤ 400-read fast preview immediately — click "Load All Reads" for the full profile
- **Alignment inspector**: per-read query/subject alignment with damage highlighting, full SQLite-backed search
- **Virtual unclassified branch**: `__no_hits__` / `__em_demoted__` / `__lca_broad__` / `__rank_capped__` / `__contaminants__` — every unclassified read is visible and inspectable
- **Software versions panel**: exact versions of all tools used for this run, with methods-section export

---

## Batch processing

```bash
# Create a metadata spreadsheet (Excel or TSV) with columns:
#   library_id, r1_path, r2_path, platform, [sample_type], [merged_sample], ...
fillet batch \
    --metadata    samples.xlsx \
    --outdir      results/ \
    --nodes       /path/to/nodes.dmp \
    --names       /path/to/names.dmp \
    --kraken-db   /path/to/kraken_db/ \
    --blast-db-dir /path/to/ncbi_nt/ \
    --threads     16

# Monitor progress
fillet batch-status results/

# Open merged viewer for all samples
fillet gui results/Libraries/Batched-Compare/batch.fltcomp
```

---

## Parallelisation

`fillet batch` processes samples sequentially: every phase works on one sample at a time
using the full `--threads` budget, and `--threads-per-sample` has no effect there (a warning
is printed if it is given).

`fillet batch-metagenome` parallelises across samples during its alignment and
classification phase, using your total thread budget optimally. The rest of this section
describes `batch-metagenome`.

### How thread splitting works

The key option is `--threads-per-sample` (default: 16, minimum 4). Given a total thread budget of N:

```
parallel_samples = floor(N ÷ threads_per_sample)
threads_each     = floor(N ÷ parallel_samples)
```

So with `--threads 128 --threads-per-sample 16`:
- 128 ÷ 16 = **8 samples run simultaneously**
- Each sample gets 128 ÷ 8 = **16 threads for LAST alignment**

With `--threads 128 --threads-per-sample 32`:
- 128 ÷ 32 = **4 samples run simultaneously**
- Each sample gets 128 ÷ 4 = **32 threads**

The floor division means threads are always distributed evenly — no sample ever gets
a fractional thread. Leftover threads (when N is not cleanly divisible) are allocated
to each sample, so effective `threads_each` is always ≥ `threads_per_sample`.

### Phases and thread usage

| `batch-metagenome` phase | What runs | Thread usage |
|---|---|---|
| Phase 1 — preprocessing | fastp adapter trim + dedup (sequential per sample) | All N threads, one sample at a time |
| Phase 1 — screening | KrakenUniq / Kraken2 (sequential per sample) | All N threads, one sample at a time |
| Phase 2 — DB build | RefKing LAST DB via `lastdb` + `blastdbcmd` (one shared DB per `group_id`, one group at a time; the group's first sample is aligned and classified here) | All N threads |
| Phase 3 — align + classify | `lastal` + RELIC-LCA for the remaining samples (parallel across samples) | Split: `floor(N ÷ tps)` samples × `floor(N ÷ slots)` threads |

Phases 1 and 2 use all threads on one task at a time because `lastdb`, `blastdbcmd`,
and KrakenUniq each scale well to 100+ threads. Phase 3 splits the budget because LAST
alignment shows diminishing returns above ~32 threads per sample, so it is faster to
run multiple samples in parallel than to give one sample all threads.

### Tuning recommendations

| Server size | `--threads` | `--threads-per-sample` | Result |
|---|---|---|---|
| 4-core laptop | 4 | 4 | 1 sample at a time, 4t each |
| 16-core workstation | 16 | 8 | 2 samples × 8t |
| 32-core server | 32 | 16 | 2 samples × 16t |
| 64-core server | 64 | 16 | 4 samples × 16t |
| 128-core HPC node | 128 | 16 | 8 samples × 16t |
| 128-core HPC node (fewer, faster) | 128 | 32 | 4 samples × 32t |

**Rule of thumb**: `--threads-per-sample 16` is the sweet spot for most LAST databases.
Increase to 32 only if your RefKing DB is very large (> 2 GB) and you have fewer than
6 samples. The shared LAST DB is loaded into the OS page cache once and shared across
all parallel `lastal` processes — RAM is not multiplied by the number of parallel samples.

### Monitoring parallel progress

When multiple samples run in parallel, Fillet displays a live slot progress display:

```
[batch] Phase 3 — 6 sample(s) to align & classify
  Thread split: 128t total → 8 parallel × 16t each

  slot 0  garg_up_bac_euk_damage   align  [████████░░░░]  67%   ETA 4m
  slot 1  garg_up_bac_euk          align  [██████████░░]  82%   ETA 1m
  slot 2  garg_up_bac_damage       classify  done ✓ 3m12s
  ...
```

The live display includes a decorative animated ocean-wave footer during long-running phases. Set
`FILLET_NO_WAVE=1` to disable it and fall back to a plain footer — useful in terminal multiplexers
(e.g. older GNU screen versions) with buggy handling of the astral-plane emoji glyphs it uses.

From another terminal, `fillet batch-status` gives a summary of completed vs. pending samples.

---

## Tests

```bash
python -m pytest -x -q --ignore=tests/test_mini_db_scalability.py
```

Run from the repo root. `test_mini_db_scalability.py` is excluded because it hangs on a real
`lastdb` subprocess call rather than failing cleanly.

---

## Citation

If you use Fillet, please cite:

> Murchie TJ et al. (2026) Fillet: accurate ancient environmental DNA metagenomics
> classification using RELIC-LCA. *[journal TBD]*

---

## License

AGPL-3.0-or-later. See [LICENSE](LICENSE).

---

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Bug reports and feature requests:
[GitHub Issues](https://github.com/tjmurchie/Fillet/issues).
