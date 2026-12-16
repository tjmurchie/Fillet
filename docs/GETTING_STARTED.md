# Fillet: Getting Started Guide

**For**: new users  
**Goal**: get you from raw FASTQ to classified results and a working GUI session  
**Start here**: the launch wizard tutorial in section 1 (after the install steps); sections 2 to 5 give the same steps on the command line  
**Depth**: practical how-to, not theory — see [FILLET_MANUAL.md](../FILLET_MANUAL.md) for algorithm details  
**Version**: 1.1.2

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
| OS | Linux 64-bit | The pipeline requires Linux. The viewer is developed on Linux; native Windows and macOS viewers are planned |
| conda / mamba | any | mamba is faster |
| RAM and disk | see [Resources](INSTALLATION.md#resources) | The three databases need about 2.5 to 3 TB of free disk and a large-memory server; the GUI alone runs in 16 GB |

### Step 1 — Clone and create environment

```bash
git clone https://github.com/tjmurchie/Fillet.git
cd Fillet

# One time: strict channel priority. environment.yml uses only conda-forge and bioconda;
# do not add Anaconda's "defaults" channel (commercial licence terms for larger organisations).
conda config --set channel_priority strict

# Create the full environment (recommended — pins external tool versions):
mamba env create -f environment.yml
conda activate fillet
```

If mamba is not installed (or use micromamba):
```bash
conda env create -f environment.yml
conda activate fillet
```

No conda yet? Install [Miniforge](https://github.com/conda-forge/miniforge) first. The full list of programs, with
conda package names and which are optional, is in [INSTALLATION.md](INSTALLATION.md#external-programs).

### Step 2 — Install Fillet

```bash
# Core pipeline only (no GUI):
pip install -e .

# Core + Excel output support:
pip install -e ".[xlsx]"

# Core + Qt GUI (most users want this):
pip install -e ".[gui]"
```

> **GUI on RHEL / Rocky 9 (harfbuzz).** The PyQt6 wheel can clash with the conda environment's harfbuzz. If you see
> `ImportError: libharfbuzz.so.0: undefined symbol: FT_Get_Colorline_Stops` when launching the GUI, make the
> conda libraries come first (once per environment), then re-activate:
> ```bash
> conda env config vars set LD_LIBRARY_PATH="$CONDA_PREFIX/lib"
> conda deactivate && conda activate fillet
> fillet gui
> ```

> **Connecting over SSH?** The GUI needs a display to render to. Reconnect with X11 forwarding
> enabled (`ssh -X user@host`, or `-Y` for trusted forwarding) before running `fillet gui`.
> Without it, the GUI fails to launch with a Qt "could not connect to display" error. An
> already-open SSH session started without `-X` cannot be upgraded in place; reconnect with the
> flag set.

### Step 3 — Install external tools

All of these must be in `$PATH`. The `environment.yml` installs them automatically (except the optional Kraken2). To verify:

```bash
fillet versions         # lists every program and package Fillet uses, with versions and paths
fastp --version
lastdb --version
blastn -version
krakenuniq --version    # or, if you installed the optional Kraken2: kraken2 --version
jellyfish --version     # Jellyfish 1.x, used by krakenuniq-build
samtools --version
```

| Tool | Minimum version | Purpose |
|------|-----------------|---------|
| fastp | 0.23 | Adapter trimming, paired-end merging, quality filtering, dedup |
| LAST (lastal / lastdb) | 1650 | aDNA-aware alignment |
| BLAST+ (blastdbcmd) | 2.16 | NT sequence extraction for the RefKing database |
| KrakenUniq | 1.0 (1.0.4) | Taxonomic pre-screening (preferred) |
| Jellyfish | 1.1 (not 2.x) | k-mer counting inside `fillet build-kraken-db` |
| samtools | 1.18+ | BAM input handling |
| Kraken2 (optional) | 2.1+ | Screening alternative (less precise unique-kmer counts); `conda install kraken2` |

> **Pin versions**: `last=1650` and `krakenuniq=1.0` are pinned in `environment.yml` because
> newer minor versions have introduced output format changes that break Fillet's parsers.
> Benchmark runs used LAST 1650.

### Step 4 — Verify

```bash
conda activate fillet
fillet --version          # should print: Fillet 1.1.2
fillet versions           # every required program should show a version, not "not found"
python -c "import qtpy.QtWidgets"   # GUI install only; an ImportError about libharfbuzz: see the note above
```

### Try it first: your first ten minutes (no databases needed)

Before you download anything, run Fillet on the toy data that ships in `examples/synthetic/` (a handful of made-up reads,
a synthetic taxonomy and a blank control). It takes seconds and shows you what a result looks like. It is a toy: the
numbers mean nothing biologically.

```bash
fillet classify --input examples/synthetic/sample_A.outfmt6 examples/synthetic/blank_01.outfmt6 --sample-id sample_A blank_01 --query-fasta examples/synthetic/reads.fasta examples/synthetic/reads.fasta --taxonomy-tsv examples/synthetic/taxonomy.tsv --sample-sheet examples/synthetic/samplesheet.tsv --regional-taxa examples/synthetic/regional_taxa.tsv --no-uniqweight --min-direct-reads 1 --min-composite-authenticity 0 --min-composite-authenticity-v2 0 --outdir demo_out
fillet gui demo_out/fillet.fillet
```

The three relaxed filters are only there because the toy has a few reads; real runs use the defaults. In the GUI you will see
a small tree with evidence-tier symbols; click a node for its spider chart. Read [READING_RESULTS.md](READING_RESULTS.md) to
learn what the symbols mean, then set up the real databases (section 2).

### The recommended way: a first run with the launch wizard

The launch wizard is the easiest and safest way to set up a run. It asks for your samples, databases and the few settings
that matter, checks everything as you go, and saves a run profile and a launch script. It shows you the exact command before
anything starts, so you always know what will run. It never changes how Fillet classifies reads.

You need Fillet installed with the GUI packages (`pip install -e ".[gui]"`, step 2 above).

```bash
fillet wizard                        # opens the wizard window
fillet wizard my_run.fillet_run.toml # opens it on a saved profile
fillet wizard --text                 # terminal version; needs no GUI packages
```

From the main Fillet window, use **File > New analysis (launch wizard)...** (Ctrl+Shift+N) or the **Run...** button. If the GUI
packages are missing, `fillet wizard` says so in one line and points to `fillet wizard --text`.

![The Welcome page of the launch wizard: the step list on the left, what Fillet needs, and the tools found on this computer.](assets/wizard/wizard_01_welcome.png)

The steps are listed on the left. Click one to jump to it. A coloured mark beside each step tells you if it has an error or a
warning. The panel on the right explains the page; press F1 on any setting for its explanation, and Ctrl+K to search every
setting. **Back** keeps what you typed. The validation panel in the step list shows the errors and warnings for the whole run
and lets you jump straight to the setting that needs attention. The pages below are in the order you meet them.

**1. Pre-setup and Welcome.** Pre-setup explains the three databases Fillet needs (NCBI nt, NCBI taxonomy, a KrakenUniq
screening database) and the optional plausibility table, with rough sizes and times (see the
[Resources table](INSTALLATION.md#resources)). You can skip it. Welcome lists the tools found on this computer ("Detected on
this computer"; **Check tools again** looks again, **Show versions** asks each tool for its version). Missing tools do not stop
you preparing a run on one computer and running it on another. **Open an existing profile...** and the **Recent** links reopen
an earlier run.

**2. Mode.** Name the run and choose what to do: *Batch of libraries from a sheet (recommended)*, *Single sample*,
*Reclassify existing alignments*, *Set up databases*, or *Set up a site (plausibility table)*. Choose a batch when you have
more than one library: the reference database is built once and shared, which saves days.

**3. Set up databases (only if you chose it).** Tick what to download or build and where it goes. The wizard writes a script
that runs `fillet download-nt`, `fillet update-taxonomy` and `fillet build-kraken-db`, and registers the results. If you
already have the databases, skip this and go to Databases.

**4. Databases.** Give the folders of the three databases, or press **Use this set** on a matching set from the local registry
(the screening database together with the NT snapshot and taxonomy it was built from). The page shows snapshot dates and warns
when the screening database was not built from the NT snapshot and taxonomy you chose. For a batch, keep *One shared RefKing
database (recommended)*. Choose *Reuse an existing LAST database* only to resume an earlier batch.

![The Databases page: the status of the three databases, the Set up... buttons and the fields for each folder.](assets/wizard/wizard_03_databases.png)

**5. Samples.** For a batch, load the sample sheet (**Load metadata file...**, or start a new sheet or paste from Excel). The
sheet appears as a table you can edit. The *Libraries* tab holds the columns a run needs (`library_id`, `r1_path`, `r2_path`,
`platform`); *Full metadata* shows every column. For every library, fill in the platform, the UDG treatment and, if you ran
them, which libraries are blanks (negative controls). Fillet uses the blanks to flag contaminants, so add them whenever you
have them. For a single sample you point to the reads (FASTQ, BAM or FASTA) or to existing alignment files instead. If your
data are simulated reads with known ground truth, tick *This is a simulated dataset with known ground truth*. A **Simulation**
step then appears right after Samples, where you record what was simulated (the taxa and their reference accessions) and choose
to grade the run's calls against the truth at the end of the run, or to grade later with `fillet score-simulation`. Grading
later is not a blind benchmark. This is for benchmarks, not for real samples.

![The Samples page: the sample sheet loaded as an editable table, with the Libraries and Full metadata tabs.](assets/wizard/wizard_02_samples.png)

**6. Map (batch only).** Place the samples on the map and set the area the plausibility check covers. Be generous with the
area. The map works offline from bundled data; finer detail online is off unless you tick it.

**7. Fossil (optional).** List organisms you already know were at the site from the excavation. Taxa listed here are treated as
confirmed by the plausibility step.

**8. Plausibility.** Ecological plausibility weighs each taxon by how plausible it is for the site and age. It is on by
default. Choose *per-sample tables* (built from each sample's location and age; needs the FlyGuide tool and a network
connection for modern GBIF records), or *one curated regional table* for an offline or exactly repeatable run, or none. **Check
plausibility setup** tests what the per-sample mode needs without starting anything. If a check fails, the page offers three
safe alternatives.

**9. Key decisions.** Three cards (two for a single sample) with a recommended answer and the reason: the reference set, how to
use ancient-DNA damage (default *auto*, which applies damage weighting only to libraries detected as ancient) and, for a batch,
one shared database. Leaving every card alone keeps Fillet's defaults, which are the ones the benchmark used.

![The Key decisions page: one card per decision, each with a recommended answer and the reason for it.](assets/wizard/wizard_04_key_decisions.png)

**10. Advanced and Compute.** Advanced holds every other option, grouped as in the pipeline, with its default and what it does
(filter box on top). By default LAST aligns each read over its whole length (`lastal -T 1`), so terminal damage is measured
rather than clipped away. The evidence-tier settings are here too, including the T1 guard (on by default, with a switch to
turn it off). Compute sets the threads and the output folder.

**11. Review.** The summary, every setting that differs from the defaults and why, the readiness checks and previews of the
files that will be written. The checks are the same ones `fillet run --check` runs. **Run full check (slow)** also probes the
tool versions and the BLAST database. Errors block saving. Warnings need one confirmation.

**12. Save and launch.** Choose a folder. (The Save button at the bottom right of the window opens a Save as dialog instead:
type the profile's file name and place; the other files are named after it.) **Save** writes `<name>.fillet_run.toml` (the profile), `launch_<name>.sh` and a
README. **Save and check** (the default) saves, then runs every validation tier. **Show command** displays the exact `fillet`
command, with a Copy button. **Save and run** starts the run in the way you choose: a `screen` session (recommended; it
survives logout), in the background with nohup, in a terminal window, in the wizard window, or not at all. It is disabled
while errors remain.

**Drafts and profiles.** The wizard autosaves a draft of the run you are setting up. After a crash the next start offers
*Recover your work*. A saved profile can be reopened (`fillet wizard my_run.fillet_run.toml`), checked and run without a window
(`fillet run --profile my_run.fillet_run.toml --check`) and kept with your results as a record of what you ran. Every save also
writes a reproducibility manifest. See [WIZARD.md](WIZARD.md) for the profile format, monitoring (`fillet wizard --monitor`),
resuming and the database registry, and [OPTIONS_REFERENCE.md](OPTIONS_REFERENCE.md) for every option with its default and
reason.

When the run finishes, open the result with `fillet gui` (section 7): `Libraries/<sample>.fillet` for one sample, or
`Libraries/Batched-Compare/batch.fltcomp` for a batch.

### The same run from the command line

Everything the wizard does is a plain `fillet` command. This is what the wizard shows on its Review and Save and launch pages
for a batch and for one sample (paths are examples; the wizard turns `--threads` into a number when it starts the run):

```bash
fillet batch \
  --metadata samples.tsv \
  --blast-db-dir /data/ncbi-nt/nt \
  --kraken-db /data/kraken/nt_db \
  --names /data/taxonomy/names.dmp \
  --nodes /data/taxonomy/nodes.dmp \
  --threads 32 \
  --yes \
  --outdir results

fillet metagenome \
  --fastq-r1 MySample_R1.fastq.gz \
  --fastq-r2 MySample_R2.fastq.gz \
  --sample-id MySample \
  --blast-db-dir /data/ncbi-nt/nt \
  --kraken-db /data/kraken/nt_db \
  --names /data/taxonomy/names.dmp \
  --nodes /data/taxonomy/nodes.dmp \
  --threads 32 \
  --yes \
  --outdir results/MySample
```

Settings you did not change are left out, so they keep Fillet's defaults. To see the command for a saved profile without
running it, use `fillet run --profile my_run.fillet_run.toml --print-command`. The database set-up that the *Set up databases*
mode writes is the three commands in section 2 (`fillet download-nt`, `fillet update-taxonomy`, `fillet build-kraken-db`).
Sections 2 to 5 below describe each step on the command line in more detail.

---

## 2. Database Setup

Fillet needs the NCBI taxonomy, NCBI nt and a KrakenUniq (or Kraken2) screening database (the screening database can be skipped only if you supply your own taxid list with `--taxid-file`). Sizes and build times are in the [Resources table](INSTALLATION.md#resources). Fillet downloads and builds all of them with its own commands; the Set up databases step of the launch wizard runs them for you. This section covers what each is used for and how to tell Fillet where to find it.

### NCBI NT BLAST database

Used by `blastdbcmd` to extract the sequences RefKing puts into the reference database.

```bash
# Download (about 0.7 to 1.0 TB of disk; see the Resources table):
fillet download-nt --outdir /data/ncbi-nt

# Point Fillet to it by passing the folder on each run (there is no built-in default,
# and Fillet does not read the BLASTDB variable to find it):
--blast-db-dir /data/ncbi-nt
# The viewer's large alignment window (reference letters for older files) uses:
export FILLET_NT_BLASTDB=/data/ncbi-nt
```

### NCBI Taxonomy

`fillet download-nt` already fetches the taxonomy as one of its steps; run `fillet update-taxonomy`
only when you want a taxonomy folder of its own (for example one shared taxonomy directory reused
across several NT snapshots over time).

```bash
# Built-in downloader. --outdir is the only required flag; a dated subdirectory
# (YYYY-MM-DD) is created underneath it automatically -- pass --no-date-subdir to instead
# write nodes.dmp/names.dmp directly into --outdir with no dated subfolder.
fillet update-taxonomy --outdir /data/taxonomy
# Creates /data/taxonomy/YYYY-MM-DD/nodes.dmp and names.dmp

# Pass per-run (match the actual dated subfolder the download above created):
--nodes /data/taxonomy/YYYY-MM-DD/nodes.dmp \
--names /data/taxonomy/YYYY-MM-DD/names.dmp
```

### Screening database (KrakenUniq or Kraken2)

KrakenUniq NT is strongly preferred — its unique k-mer counts give a more reliable signal
of genuine presence vs. spurious hits from conserved sequences.

> **What's in Fillet's default KrakenUniq build, and what isn't.** KrakenUniq only does
> first-pass screening in Fillet (narrowing candidates before real reference-building and
> alignment), so `fillet build-kraken-db`'s default database includes complete
> bacterial/archaeal/viral genomes, eukaryote organelle genomes (mitochondrial/chloroplast), and
> marker/barcode genes (16S, ITS, CO1, rbcL, matK, etc.) but excludes eukaryote nuclear
> genomes, predicted sequences and synthetic constructs. Nuclear genomes make up about three
> quarters of nt; including them would make the database about ten times larger and add
> screening false positives. Fillet identifies organisms from organelle and marker DNA, so it
> does not need them. Full
> rationale: [FILLET_MANUAL.md §6.10](../FILLET_MANUAL.md#610-the-krakenuniq-screening-database-fillet-build-kraken-db).

Both commands show their progress as they run.

```bash
# Build with Fillet's own tools (recommended). download-nt handles NT AND taxonomy in one
# command: it writes nt_accession_index.tsv.gz automatically inside --outdir, and also
# downloads NCBI's taxonomy dump into --outdir/taxonomy/ (skip with --skip-taxonomy, or
# redirect it with --taxonomy-outdir DIR if you keep a separate shared taxonomy directory).
# It finishes by printing a ready-to-run `fillet build-kraken-db` command with every path
# already filled in -- copy that instead of retyping the paths below by hand.
# It also prints the NT snapshot date, resolved from the BLAST DB's own metadata. The folder
# name and the download date are not reliable; Fillet reads the snapshot date from the database
# itself and prints it.
fillet download-nt --outdir /data/ncbi-nt

# --db-dir: where to build the DB.  --blast-db-dir: from the download above.
# --nodes: written automatically by download-nt above, into /data/ncbi-nt/taxonomy/nodes.dmp
# -- still must be passed explicitly, build-kraken-db never looks for it on its own.
# --accession-index: also auto-written by download-nt, also still must be passed explicitly.
# --build-tier: workstation/server/hpc -- see FILLET_MANUAL.md §6.10.1 for sizing.
fillet build-kraken-db \
    --db-dir /data/krakenuniq-nt \
    --blast-db-dir /data/ncbi-nt \
    --nodes /data/ncbi-nt/taxonomy/nodes.dmp \
    --accession-index /data/ncbi-nt/nt_accession_index.tsv.gz \
    --build-tier server

# OR use a prebuilt, UNFILTERED (full-NT, ~2.6 TB) KrakenUniq NT database:
# https://figshare.scilifelab.se/articles/dataset/KrakenUniq_NT_database/

# Optional, advanced: Kraken2 standard (222 GB, less precise but more accessible;
# needs the optional kraken2 package, see INSTALLATION.md):
kraken2-build --standard --db /data/kraken2-standard --threads 32

# Pass to Fillet:
--kraken-db /data/krakenuniq-nt/       # KrakenUniq
# OR
--kraken-db /data/kraken2-standard/    # Kraken2 (Fillet auto-detects)
```

> **NFS and Kraken2**: loading the 222 GB hash over NFS can take 15–60 minutes the first time.
> The process will appear hung (D-state) — this is normal. Do not kill it.

### NT accession index

`fillet download-nt` also builds an index of NT accessions that RefKing and the screening-database build use; `fillet build-nt-index --blast-db-dir DIR` builds it for an NT copy you already have (several hours; about 2 GB).

```bash
# --blast-db-dir is the only required flag; --output defaults to
# {blast-db-dir}/nt_accession_index.tsv.gz if omitted (shown here explicitly for clarity).
fillet build-nt-index \
    --blast-db-dir /data/ncbi-nt \
    --output /data/ncbi-nt/nt_accession_index.tsv.gz

# Pass per-run:
--nt-index /data/ncbi-nt/nt_accession_index.tsv.gz
```

### The local database registry

Fillet keeps a small registry of the databases on your computer (default
`~/.config/fillet/databases.json`; set `FILLET_DB_REGISTRY` to use another file). It records each database's path
and snapshot dates so the launch wizard can offer consistent choices (a screening database together with the NT
snapshot and taxonomy it was built from) and warn about date differences. The registry never changes a database.

```bash
fillet db scan /data/ncbi-nt /data/kraken_dbs --register   # find existing databases and add them
fillet db list                                             # show what is registered, with dates
fillet db register /data/ncbi-nt/nt_current --kind nt_blast  # add one by hand
fillet db forget ID                                        # drop an entry (the files stay)
```

`fillet download-nt`, `fillet update-taxonomy`, `fillet build-kraken-db`, `fillet build-palaeo-db` and
`fillet build-db` register what they build automatically. See the "Local database registry" section of
[WIZARD.md](WIZARD.md) for how the wizard uses the registry and what date skew means.

---

## 3. Running a Single Sample

### Basic paired-end run

```bash
fillet metagenome \
    --sample-id   MySample \
    --outdir      results/MySample \
    --fastq-r1    /data/MySample_R1.fastq.gz \
    --fastq-r2    /data/MySample_R2.fastq.gz \
    --nodes       /data/taxonomy/YYYY-MM-DD/nodes.dmp \
    --names       /data/taxonomy/YYYY-MM-DD/names.dmp \
    --kraken-db   /data/krakenuniq-nt/ \
    --blast-db-dir /data/ncbi-nt \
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

### Alignment

LAST aligns each read over its whole length by default (`lastal -T 1`, the `--last-whole-read` setting), so terminal
deamination is measured rather than clipped away. Pass `--no-last-whole-read` to restore local alignment.

### Platform flag

Tell Fillet which sequencer was used — it adjusts fastp poly-G trimming and other settings:

```bash
--platform NextSeq1000    # or NovaSeqX, HiSeq2500, MiSeq, etc.
```

Two-colour sequencers (NextSeq, NovaSeq) generate poly-G artefacts in low-complexity regions.
Fillet auto-enables `--poly-g-trim` for these platforms.

### Reference mode — the most important choice

`--ref-mode` selects a reference preset for the RefKing database. In the shipped code, RefKing applies its
per-kingdom caps (see the manual, section 6.3) to every taxon whose kingdom it can read from the
taxonomy, whichever preset is chosen; the preset only changes the taxa whose kingdom cannot be
determined.

| Mode | What goes in the DB | Use when |
|------|---------------------|----------|
| `organelles-prokaryotes` | Organelle genomes and barcode markers for eukaryotes plus up to three complete genomes per bacterial, archaeal or viral taxon (no eukaryote nuclear chromosomes) | **Recommended for most sedaDNA/aDNA work; the default** |
| `organelles-only`, `organelles-markers`, `full` | The same per-kingdom selection for taxa of known kingdom; they differ only for taxa of undetermined kingdom | Rarely needed |

To add nuclear sequences, supply them as a custom reference.

```bash
--ref-mode organelles-prokaryotes    # recommended for most aDNA work (and the default)
```

### Classification mode

`--mode` adjusts RELIC-LCA parameters for the expected community composition:

| Mode | Use when |
|------|----------|
| `mixed` | Bacteria + eukaryotes (sedaDNA, soil, sediment — **most aDNA samples**) |
| `bacteria-genome` | Bacteria-dominated samples (activated sludge, pure cultures) |

```bash
--mode mixed    # same settings as the default `auto` in the current code (the literal default is `auto`, which applies
                # no profile at all — just your explicit CLI flags / TOML config)
```

### Damage mode

```bash
--damage-mode ancient    # Force damage-corrected scoring on for the whole sample
--damage-mode modern     # Force it off — use for recent environmental samples (< 100 years)
--damage-mode auto       # Default: auto-detects per-sample from mean observed damage score
                         # during the first classification pass, no manual flag needed
```

Damage-corrected scoring reduces the penalty for C→T and G→A terminal mismatches — trained on real ancient DNA data — rather than penalising them as fully unexpected substitutions. `auto` is the actual CLI default and works well for most runs; set `ancient`/`modern` explicitly only if you know antiquity in advance or auto-detection misfires on a specific sample.

### Key optional flags

```bash
# Minimum read length after trimming (aDNA is often short):
--min-length 30          # default: 24 bp; raise to 35+ for more stringent filtering

# EM iterations (expectation-maximisation read disambiguation):
--em-iterations 1        # default; sufficient for most samples
--em-iterations 0        # disable the ambiguous-read refinement pass (use for files > 1 GB —
                          # saves memory). Damage-aware scoring is unaffected either way.

# Ecological/regional prior (see Section 8):
--regional-taxa  plausibility/site_taxa.tsv
--regional-prior-weight 0.5    # default weight

# Negative/blank controls (in the metadata sheet — see Section 4):
# blank_fraction and quality flags are computed automatically from the control_type column

# KrakenUniq sensitivity:
--min-kraken-reads 5           # minimum reads per taxon to include (default: 5)
--min-kraken-unique-kmers 50   # minimum unique k-mers (default: 50; raise for stricter pre-filter)

# LAST alignment:
--last-min-score 150           # recommended for ancient DNA (default: LAST automatic — no Fillet default set)
--last-m 1000                  # Fillet's default (LAST's own default is 10) -- confirmed on real
                               # simulated benchmark data to cut region-wide false positives ~70-85% by
                               # avoiding missing a read's own self-hit at conserved positions
                               # shared by many congeners (12S/16S rRNA, CO1). Pass 10 to
                               # restore LAST's original behavior. Raise further (10000) for
                               # small reference DBs (organelles-only, marker-only) if needed.
                               # (default: LAST automatic = 10)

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
    --nodes /data/taxonomy/YYYY-MM-DD/nodes.dmp \
    --names /data/taxonomy/YYYY-MM-DD/names.dmp \
    --min-composite-authenticity 0.25 \
    --yes
```

Classification is fast (10–60 min depending on read count) — iterate freely.

---

## 4. Running a Batch

### Generate the metadata template

```bash
fillet batch --generate-template batch_metadata.xlsx    # Excel with colour-coded headers
fillet batch --generate-template batch_metadata.tsv     # plain TSV alternative
```

Open `batch_metadata.xlsx`. Required columns are highlighted in dark blue, recommended columns
in teal. Row 2 shows column descriptions; row 3 is an example data row — delete it before use.

A ready-to-use example is in `examples/batch_metadata.tsv` in the Fillet directory.

**All columns (in order):**

| Column | Required | Accepted values | Notes |
|--------|----------|----------------|-------|
| `library_id` | **Yes** | any unique string | One row per sequencing library |
| `sample_id` | Rec. | any string | Biological sample/individual — multiple libraries with the same `sample_id` are treated as technical replicates of one sample |
| `batch_id` | Rec. | any string | Sequencing batch — used for grouping only |
| `platform` | **Yes** | `NextSeq1000`, `NovaSeqX`, `HiSeq2500`, `MiSeq`, `iSeq100`, etc. | Two-colour platforms (NextSeq, NovaSeq) get auto poly-G trimming |
| `sequencing_type` | Rec. | `PE` / `SE` | Default: `PE` |
| `library_type` | Rec. | `shotgun` / `enriched` / `amplicon` | Default: `shotgun` |
| `r1_path` | **Yes** | absolute path | R1 FASTQ.gz (or single-end FASTQ) |
| `r2_path` | No | absolute path | R2 FASTQ.gz (omit for single-end) |
| `sample_age_type` | Rec. | `ancient` / `modern` | Selects LAST substitution matrix (ancient = aDNA-aware) |
| `material_type` | Rec. | `bone`, `tooth`, `sediment`, `water`, `ice`, `coprolite`, `hair`, `shell`, `other` | Used in QC reports |
| `material_category` | No | `discrete` / `mixed` / `environmental` | Auto-derived from `material_type` if blank |
| `is_control` | Rec. | `TRUE` / `FALSE` | Mark all negative/positive controls `TRUE` |
| `control_type` | Rec. if is_control | `field_negative`, `lab_negative_extraction`, `lab_negative_library`, `lab_positive` | Required when `is_control=TRUE`; Fillet calculates `blank_fraction` from these |
| `udg_treatment` | No | `none` / `full` / `partial` / `unknown` | UDG (uracil-DNA glycosylase) treatment of the library preparation (default `none`); `unknown` is scored like `none` |
| `sample_type` | No | `sample`, `extraction_blank`, `library_blank`, `field_blank`, `positive_ctrl`, or a specific material type (`coprolite`, `sediment`, `peat`, `dental_calculus`, `bone`, `permafrost` — treated as `sample`) | Auto-derived from `is_control`+`control_type` if blank |
| `merged_sample` | No | any string | If two libraries should be merged before classification, give both the same non-empty `merged_sample` value |
| `age_BP` | No | integer | Estimated age in years before present — used by `fillet plausibility` (`age_years_bp` is accepted as the same column) |
| `age_uncertainty` | No | integer | ± years uncertainty on `age_BP` |
| `site_name` | No | any string | Site or locality |
| `context` | No | any string | Stratigraphic / sampling context (e.g. `Layer 3A`) |
| `latitude` | No | decimal degrees | WGS84 — used by `fillet plausibility` |
| `longitude` | No | decimal degrees | WGS84 |
| `eco_precision` | No | `precise` / `site` / `local` / `region` | How well the coordinates are known; sets the plausibility search radius (default `site`) |
| `eco_radius_km` | No | number | An exact plausibility search radius in km; overrides `eco_precision` |
| `eco_taxa` | No | comma-separated groups | Organism groups to check for plausibility (default `animals,plants`) |
| `country` | No | any string | |
| `region` | No | any string | Province / state |
| `group` | No | any string | Analysis group label — used to group samples in merged outputs |
| `notes` | No | any string | Free-text |
| `include` | No | `TRUE` / `FALSE` | `FALSE` rows are skipped entirely (default `TRUE` if blank) |

### Common scenarios

**Multiple libraries from the same biological sample (technical replicates):**
Same `sample_id`; different `library_id`. If you want Fillet to merge the FASTQ reads
before classification, give both the same `merged_sample` name. Otherwise they are classified
independently and you can merge the `.fillet` databases afterwards.

```
library_id          sample_id   r1_path                           merged_sample
NHB-7-Lib1          NHB-7       /data/NHB-7-Lib1_R1.fastq.gz     NHB-7-merged
NHB-7-Lib2          NHB-7       /data/NHB-7-Lib2_R1.fastq.gz     NHB-7-merged
```

**Multiple biological samples from the same site (spatial replicates):**
Different `sample_id` and `library_id`; same `site_name`, `group`, `latitude`, `longitude`.

```
library_id          sample_id   age_BP  context      group
NHB-7-Shg-Lib1      NHB-7-Shg   14500   Stratum 4A   Pleistocene
NHB-7-Dig-Lib1      NHB-7-Dig   11200   Stratum 2B   Holocene
```

**Negative controls:**
```
library_id          is_control  control_type
NHB-ExBlank-01      TRUE        lab_negative_extraction
NHB-LibBlank-01     TRUE        lab_negative_library
NHB-FieldBlank-01   TRUE        field_negative
```

Every sample must be accompanied by at least one negative control in the same batch for
`blank_fraction` to be calculated. In a batch, the blanks are aligned first and their reads are pooled, as
evidence only, into every other library's final classification (blank fraction, the blank-associated flag and the
"Blank ctrl" line); the blank reads are not added to those libraries' results. Each blank is still classified and saved
as a library of its own. Add `--no-pool-blanks` to classify every library on its own, without the blanks.

**Skipping a library without deleting the row:**
```
library_id          include
NHB-7-LowDepth      FALSE
```

Negative controls are automatically detected from `is_control = TRUE` and `control_type`.
Fillet computes per-taxon `blank_fraction` (contamination fraction) across the batch. The log line
`[blank pooling] <library>: pooling blank(s) <blank>` shows which blanks went into which library.

### Run the batch

```bash
fillet batch \
    --metadata    batch_metadata.xlsx \
    --outdir      results/batch1 \
    --nodes       /data/taxonomy/YYYY-MM-DD/nodes.dmp \
    --names       /data/taxonomy/YYYY-MM-DD/names.dmp \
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

`fillet batch` accepts the same reference-mode, alignment, and quick RELIC-LCA override
flags as `fillet metagenome` — they apply to the shared DB build and to every sample's
classification pass. Run `fillet batch --help` for the full current list.

```bash
# Reference mode for the shared DB (recommended for mixed bacteria+eukaryote aDNA samples):
--ref-mode organelles-prokaryotes   # kingdom-aware tiered extraction: organelles + barcode markers
                                 # for animals/plants/fungi (no nuclear chromosomes), complete
                                 # genomes for bacteria/archaea. Also: full | organelles-markers
                                 # | organelles-only

# Classification mode profile:
--mode mixed                    # recommended (default: auto = no profile); also:
                                 # bacteria-genome | animal-mito | plant-chloroplast | fungi-its

# LAST alignment tuning:
--last-m 1000                   # default (LAST's own default is 10); confirmed on simulated benchmark
                                 # data to cut region-wide false positives ~70-85%. Pass 10 to
                                 # restore LAST's original behavior; raise further (10000) for
                                 # small organelle-only DBs if needed.
--last-min-score 150            # recommended for ancient DNA

# Cap sequences per taxon in the shared DB (prevents RAM overflow on large batches):
--max-seqs-per-taxon 6          # example; default is unset = auto (a cap is chosen from
                                 # available RAM when the FASTA would otherwise not fit)

# Parallel chunk processing:
--parallel-chunks 4             # build/align 4 DB chunks simultaneously (default: 1)

# fillet batch runs samples one at a time, each with the full --threads budget.
# --threads-per-sample has no effect here (a warning is printed if given); it only
# applies to fillet batch-metagenome, which runs samples concurrently (default: 16).

# Skip merging all SQLite outputs at the end:
--no-merge                      # skip if you want to merge manually later

# UniqWeight (enabled by default; the index auto-builds alongside the shared
# LAST DB at <last_db_prefix>.uniqueness.db, no flag needed):
--no-uniqweight                 # disable it for this run
# Only pass --uniqueness-index PATH directly if you built one separately
# with tools/build_uniweight_index.py.

# Quick RELIC-LCA overrides (same flags as `fillet metagenome`/`fillet classify`):
--min-composite-authenticity 0.20   # applied by default on every `fillet batch` run;
                                     # override with 0 to disable
--max-stack-concentration-filter 0.10   # bacteria-only batches only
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

> `--regional-prior-weight` scales the overall influence of the prior. `1.0` means the
> per-taxon weights in the TSV are used as-is. `0.5` halves all weights (weaker prior);
> `2.0` doubles them (stronger prior). Use `0.0` to completely disable the ecological prior
> without removing the `--regional-taxa` file (eco_support flags are still set).

---

## 5. Monitoring Progress

```bash
# Live log tail (runs started from the wizard write everything they print here):
tail -f results/MySample/fillet_launch_console.log
# Per-stage logs are in results/MySample/RunData/MySample/logs/

# For a batch — overall status table:
fillet batch-status --outdir results/batch1

# For long jobs — wrap in screen or nohup so the job survives terminal disconnect:
screen -S myjob
fillet batch ...
# Ctrl+A D to detach; screen -r myjob to reconnect
```

Stage timings (rough guidelines for 16M 60bp reads, 32 threads, databases on network storage):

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

### Output directory layout

```
results/MySample/
├── Libraries/                            ← final deliverables
│   └── MySample.fillet                   ← SQLite database (GUI input)
├── 00_README.txt                         ← START HERE: one-screen summary of the run
├── 00_INDEX.tsv, 00_RUN_INFO.json        ← key files; versions, databases and settings used
├── VERIFY.txt                            ← completeness check per library
├── Libraries/
│   └── MySample.fillet                   ← SQLite database (GUI input)
├── Analyses/
│   └── MySample/
│       ├── MySample.taxon_summary.tsv              ← per-taxon answer
│       ├── MySample.FINAL_read_classifications.tsv ← per-read answer after all gates
│       ├── MySample_auth_overview.pdf              ← one-page authenticity overview of every taxon
│       ├── MySample.supplementary_report.tsv       ← publication-ready per-taxon table (+ .xlsx if openpyxl installed)
│       └── MySample_damage_plots.pdf               ← mapDamage-style smile and fragment-length plots, top taxa
├── RunData/
│   └── MySample/                         ← working files (alignment, screening, RefKing database); needed to resume
└── Metadata/                             ← sample sheet, pipeline params
```

Open `00_README.txt` first. [OUTPUT_STRUCTURE.md](OUTPUT_STRUCTURE.md) describes every file and folder.

**New in this release, both written by default alongside `taxon_summary.tsv`:**

- **`{prefix}.supplementary_report.tsv`** (+ `.xlsx` if `openpyxl` is installed): one flat, publication-ready table combining every authenticity metric Fillet computes — read counts, fragment-length stats, damage, breadth/stacking/window metrics, composite authenticity, evidence tier, blank fraction, ecological/fossil support — with per-taxon read-level aggregates not summarized anywhere else (mean/min/max percent identity, mean bitscore, mean e-value). Designed to be attached directly as a manuscript supplementary data file. Disable with `--no-supplementary-report`; regenerate later from an existing `.fillet` file with `fillet supplementary-report MySample.fillet`.
- **`{prefix}_damage_plots.pdf`** (+ one PNG per page): mapDamage-style authentication plots (5′ C→T, 3′ G→A, fragment-length distribution) for the top authenticated taxa (default: top 20, `authenticity_tier` 1–3), one row per taxon. Disable with `--no-damage-plots`; adjust selection with `--damage-plots-top-n`/`--damage-plots-max-tier`.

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
| `summary` | Per-taxon classification statistics (one row per taxid × sample_id); the numeric fields live in a `metrics_json` blob column, not as individual SQL columns — use `json_extract(metrics_json, '$.direct_reads')` or just read `taxon_summary.tsv` instead |
| `read_assignment` | Per-read status, assigned taxon, posterior probability |
| `read_fate_summary` | Funnel counts: how many reads at each pipeline stage |
| `pipeline_params` | All RELIC-LCA parameters used in this run |
| `sample_meta` | Per-sample metadata (age_BP, site_name, lat/long) |
| `meta` | Key/value store: Fillet version, tool versions used |
| `deconvolution` / `deconvolution_meta` | Species-level disambiguation results (Section 9) |

### `taxon_summary.tsv` — key columns

Column headers are the literal `TaxonSummary` dataclass field names (`relic_lca.py`) — no renaming
happens on write, so these are exactly what you'll see in the file / need to reference in a script:

| Column | Description |
|--------|-------------|
| `name` | NCBI name |
| `direct_hard_reads` | Reads assigned directly here (not to a child) |
| `cumulative_hard_reads` | All reads at this node + descendants |
| `direct_weighted_reads` | EM-refined count (may be fractional) |
| `mean_damage_score` | Mean terminal C→T + G→A fraction (aDNA signal) |
| `best_reference_breadth` | Fraction of best reference covered |
| `n_covered_windows` | Number of reference windows with ≥1 read |
| `stack_concentration` | Fraction of reads on the single most-hit window (0–1; near 1 = stacking artefact) |
| `composite_authenticity` | Combined evidence score 0–1 (see [Section 16](#16-choosing-key-parameters)) |
| `blank_fraction` | Reads also seen in negative controls / total reads |
| `direct_conflicted_fraction` | Fraction of direct reads with evidence for multiple clades (near 1 at species = cross-species artefact) |
| `eco_support` | TRUE if confirmed plausible by regional/palaeo database |
| `flags` | Semicolon-separated warning flags (e.g. `stacked_locus_warning;low_read_support`) |

---

## 7. The GUI

Every table, filter and chart in the GUI has a small round `?` button (or a hover tip; press F1 on a combo box) that opens the
matching page of the **Fillet Manual**: one non-modal window with a table of contents, search, back and forward, that you can
also open at any time with Help > Fillet Manual or F1. It holds every explainer, the glossary, the evidence tiers, the C and A
scores and the seven spokes, the node badges (drawn as the real icons), the Legend, the display settings, the analysis charts,
the alignment, coverage, damage and authentication tabs, the launch wizard overview and the exports. Help > Explainer index
lists the pages by title. Long hover tips open in a wrapped popup that always stays on screen. The same pages are collected in
[EXPLAINERS_GENERATED.md](EXPLAINERS_GENERATED.md), generated from the program itself.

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
│  Analysis tab (separate view): Exploratory charts                      │
│                                 Assembly Candidates | Read Fate         │
└─────────────────────────────────────────────────────────────────────────┘
```

### Taxonomy tree

- **Node size**: proportional to read count. Toggle scale in toolbar: Linear / Sqrt / Log.
- **Node colour**: default = evidence tier, a 6-level scale in the same colours as the tier symbol (gold=highest →
  silver → sky blue → purple → grey=minimal evidence → red=flagged/unauthenticated). See Tree badges below.
  Change via toolbar **Color by** → Damage / Breadth / Reads / Kingdom / Tier.
- **Click**: selects a node; detail panels on the right update.
- **Right-click** a node for context menu:
  - **Inspect reads** → opens alignment inspector for that taxon
  - **Mark as Contaminant** → tags the taxon with a violet C review tag on the node's rim (lower right)
  - **Expand subtree / Collapse subtree**
- **Ctrl+click**: multi-select (for overlay damage/coverage panels).
- **Scroll wheel**: zoom in/out; middle-click drag to pan.
- **Ctrl++ / Ctrl+-**: expand/collapse all nodes.
- **Search bar** (Ctrl+F): jump to a taxon by name or taxid.

#### Tree badges

Each node carries small badges around its rim, in four families placed clockwise from the upper right: the evidence tier (a
T1 to T6 symbol), your own review mark, ecological context and read caveats. Badges keep one fixed pixel size at any zoom or
node size and never cover the node centre. The tier is a yes/no tally of independent lines of evidence (the spider-chart
spokes plus ecological plausibility); lines that cannot be assessed are never held against a taxon. T1 means
strongly supported, not a guarantee, and in an undamaged or UDG-treated library T2 is the ceiling. In the simulated
benchmark, before the T1 guard 3 of 463 T1 taxa were false positives (sister-species or sister-genus calls); with the guard (default) 0 of 459 (the guard was fitted on these same libraries). Display > Node badges
switches each family on or off, and the Legend dock lists every badge with the number of nodes in the open file. Hover any
Legend row for a short explanation; Samples, Node badges, the colour key and Node size are separate sections, each with its
own `?` button. The Node size key shows example nodes at their real size, with a Size slider (25 to 300 percent) and a
Linear / Square root / Log selector (the same setting as Display > Node scale).

The canonical tier table (symbols, colours, plain meanings, rules) and the badge table are in
[READING_RESULTS.md](READING_RESULTS.md); benchmark precision is in [FILLET_MANUAL.md section 9.3](../FILLET_MANUAL.md#93-the-evidence-tier-t1-t6).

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

Per-evidence-tier breakdown plus the composite score and its components.
Hover over any metric bar for a tooltip explaining what it measures.

### Spider chart (7 spokes)

A radar/wedge chart showing 7 independent lines of evidence for the selected taxon:

| Spoke | What it measures |
|-------|-----------------|
| Damage | Excess terminal C→T/G→A rate above the interior background (95% lower bound). Green ≥ 5% excess (whole-read alignment). Red = no detectable deamination (expected for modern or UDG-treated DNA; not by itself evidence of a false call). A tick marks this library's overall damage. N/A with < 20 terminal observations or full UDG. |
| Coverage | Evenness of reads along the primary reference versus random placement, plus the largest unexplained gap. For nodes above genus this reflects the single most-read genome. |
| Posterior | Mean EM posterior rescaled 0.80 → 0, 1.00 → 1. Weak on its own; high Posterior with low Coverage is the single-locus stacking signature. |
| Reads | Reads assigned to this taxon and its descendants, log scale: 10 → 0.2, 200 → 0.6, 1,000 → 0.8, 5,000+ → 1. |
| Blank ctrl | How strongly the taxon is depleted in blank controls relative to this sample (per-read rates). N/A when the run has no blank. |
| Robustness | Low read-level ambiguity (entropy vs. this rank's ceiling) and unique (non-conserved) loci. |
| Identity | Percent identity after discounting terminal deamination mismatches; 99.5% → 1, 95% → 0. Only a species-rank Identity below ~97.7% lowers C (penalty only). |

The chart carries **two scores**, **C** and **A**, in the header (bold numbers, each with an
underline in the zone colour of its arc), and a split ring: the **A arc** covers Damage and Blank ctrl
(adjacent at the top), the **C arc** covers the other five spokes; grey ticks mark the boundary and a
dashed grey arc / a dash ("A —") means *not assessable*. A neutral outlined **eco badge**
(e.g. "eco: fossil, native", "eco: not checked", "eco: not provided") sits under them; the classifier's gate
composite (`composite_authenticity`, never read from or written by this display) is in the GUI tooltip, the PDF
legend page and the `taxon_summary` export. Everything is display-only.

- **C (classification quality).** Classification quality: is this the right organism, at this rank? Weighted geometric mean of Coverage, Reads (weight 1) and Posterior, Robustness (weight 0.5); at species rank a low damage-corrected Identity (below ~97.7%) lowers it (possible unsampled relative: trust the call at a higher rank). One weak spoke visibly lowers C. When Coverage is N/A, C is computed from the other spokes only and is drawn DASHED (partial: Coverage is the main false-positive discriminator, so never read it as a confident green). Evidence strength, not a probability. A green C is one line of evidence, not the whole story: false positives built from reads of a true relative can still score green or yellow-green, so read C together with A, the eco badge and the blank result (the strongest case comes from these agreeing), and check the Posterior and Coverage wedges and the tree context.
- **A (authenticity).** Authenticity: does it look ancient/endogenous and not a contaminant? Built from this taxon's own terminal damage and, when the run has blank controls, its depletion in the blanks. Damage counts FOR A when this taxon is damaged; it counts AGAINST A only when the library has a damaged reference (at least two well-observed damaged species) and this taxon is confidently below half of it (possible modern component). Too few terminal observations, an undamaged library or UDG treatment make Damage not judged. The blank component is evidence-weighted: a handful of blank reads lowers A mildly; A is capped red only when the taxon is demonstrably at least as common per read in the blank (lower-bound ratio >= 1) with many blank reads (full cap at 20 or more). If nothing can be judged, A shows a dash (no evidence either way), never a perfect score; 'damage only' / 'blank only' says what A rests on. Damaged reads misassigned from a true relative are damaged too: A cannot detect those false positives (C can). The ring is split: the arc over Damage and Blank ctrl is coloured by A, the arc over the other five spokes by C. Dashed grey = not assessable. Each header number carries an underline in its arc's colour.
- **Ecological context.** A neutral badge (never a zone colour, never part of C or A): whether the run's regional plausibility table supports the taxon here ('eco: fossil, native', 'eco: GBIF, nearby'), is neutral about it, finds it implausible (amber outline), has no record (plausibility was run for the taxon and found none), was not checked (bacteria, archaea, fungi and ranks above genus are outside the plausibility step; also shown for files that do not record it) or was not provided. Plausibility already weights the classifier (regional prior) and the evidence tier; the badge is context only. Introduced or extinct-elsewhere taxa can be authentic, and false positives built from a true relative are usually plausible.
- **Table number.** Table number: geometric mean of C and A (C alone when A is a dash); for sorting only, never drawn on the chart.

Blank-control evidence weighting: Blank component (evidence-weighted): lower bound r_lo = ratio * exp(-1.28*sqrt(1/(b+.5)+1/(s+.5))) (b blank reads, s sample reads); weight e = b/(b+8); log10 r_eff = e*log10(r_lo) + (1-e)*(-1); Blank value = clamp(-log10(r_eff)/2). Veto cap on A (0.19, red): weight = (ramp in b from 5 -> 20) x (ramp in r_lo from 1 -> 2), cap = 0.19 + 0.81*(1 - weight), so there is no step in either variable. Examples with Damage 0.97 (sample reads s = 5000): b=3 ratio 3 -> Blank 0.34, A 0.57 (yellow); b=10 ratio 3 -> A 0.37 (orange); b=20 ratio 3 -> A 0.19 (red); b=200 ratio 30 -> A 0.19 (red); b=200 ratio 0.2 -> A 0.60. Fine-step check: A never rises with more blank evidence and moves by < 0.03 per 0.25 blank reads or 1.2% of ratio.

Grey "N/A" spokes are unmeasurable and left out. A chart whose measurable wedges are all green inside
green arcs is the best-supported case, and the case is strongest when C, A, ecological plausibility and
the blank control all agree: each measure is one line of evidence, and together they build a case for the
call. A lopsided chart with one low spoke warrants a closer look, case by case. Click the word **RELIC**
in the chart header for a plain-language overview of the chart and of how RELIC-LCA works. The same numbers appear in the damage-plot PDF (whose last pages print this
legend) — both come from one shared function.

### Alignment inspector

Right-click any taxon → **Inspect reads**. Shows a sortable table of all reads assigned to
that taxon with: read ID, posterior, damage score, alignment score, reference accession.

Click a row to see the alignment sequence with mismatches highlighted. Filter by posterior
or damage. Export the read list as TSV or FASTA for downstream analysis.

### Analysis tab (View → Analyze, or shortcut **A**)

The Analysis tab has three sub-tabs: Exploratory charts, Assembly Candidates and Read Fate.

#### Exploratory charts
Choose a chart (heatmap, bubble plot, bar chart, damage vs reads and more) from the left panel; samples/taxa filters on the left;
global options (log/linear scale, font size, figure dimensions and the Reads option) in the bar at the top. Export as PNG, SVG, or CSV.

- **Reads: Clade or Direct.** The charts include taxa at genus, family and higher ranks. Selecting a higher-rank node in the tree
  aggregates its whole subtree (Clade reads); Direct counts only reads assigned exactly at the taxon. Proportion, diversity and
  ordination charts switch to Direct automatically if a taxon and one of its descendants are both selected, and the figure says so.
- **Samples.** Charts, the CSV and the R export all use the ticked samples only, so the numbers on screen equal the export. Blank
  (negative-control) samples carry a "[blank]" badge and start unticked.
- **Exploratory charts.** Diversity, rarefaction, PCoA, PCA and sample-correlation charts are headed "(exploratory)": they use raw read
  counts (not rarefied, no library-size correction) and are not for statistical inference.
- **Damage charts** plot the mean per-read damage score (diluted), a different quantity from the pooled terminal C to T shown in the
  Authentication panel. No fixed value separates genuine from modern DNA, so the charts draw a dashed median line instead of cut-offs.
- Nothing is drawn, and nothing is written, when no taxon or sample is selected; the figure says "nothing to plot".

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

**Analysis tab → Export reproducible code as ZIP**: writes `data.csv`, a standalone `plot.R` (ggplot2) that redraws the
chart, and a README. Run `Rscript plot.R` in that folder to refine the figure for publication.

---

## 8. Ecological Plausibility

`fillet plausibility` queries GBIF (occurrence records) and palaeontological databases
(Neotoma/PBDB via **FlyGuide**) to build a weighted list of taxa that are known from your
site's geographic region and time period. Taxa confirmed by this database get an
`eco_support = TRUE` flag and a teal ecological-context badge (circle with grid lines) in the GUI.

The prior works by scaling each hit's score by a plausibility weight (native 1.25, nearby
0.875, broad 0.55, raised to the power 0.5), so RELIC-LCA mildly prefers plausible taxa over
implausible alternatives when evidence is ambiguous. It does **not** remove taxa from the
output — it is a soft nudge, not a hard filter.

> **FlyGuide dependency**: The palaeo queries (`--no-gbif` path) require FlyGuide, which is
> part of the TackleBox suite. FlyGuide is a directory of standalone scripts invoked via
> subprocess, not an importable Python package -- `import flyguide` will always fail even
> when it's correctly installed. If FlyGuide is not found, `fillet plausibility` will
> silently fall back to GBIF-only. Check with:
> ```bash
> ls "${FLYGUIDE_DIR:-$HOME/software/TackleBox/FlyGuide}/gbif_query.py"
> ```
> If FlyGuide is unavailable or you prefer to skip the automated query entirely, create
> the TSV manually (see "Manual TSV creation" below).

### Generate the plausibility TSV automatically

```bash
# --bbox: WGS84 minLon,minLat,maxLon,maxLat. --age-years: sample age in years BP -- search
# radius scales automatically with age (see below).
fillet plausibility \
    --bbox=-130,48,-120,55 \
    --age-years 14000 \
    --taxa      animals plants fungi \
    --out       plausibility/site_taxa.tsv
```

`--bbox` is a WGS84 bounding box. The search radius is automatically scaled with age
(a 15,000 BP sample uses a larger radius than a 500 BP sample to account for past range shifts).

**All plausibility flags:**

```bash
# Organism groups to query (space-separated):
--taxa animals plants mammals birds fungi bacteria
# Bacteria and archaea are skipped for palaeo queries but included in GBIF.

# Exclude sources:
--no-gbif      # palaeo only (requires FlyGuide)
--no-palaeo    # GBIF only (no FlyGuide required; good for modern samples)

# Weight assigned to confirmed taxa (default: 1.25):
--plausible-weight 1.50    # raise to strengthen the prior for confirmed taxa

# FlyGuide location (default: FLYGUIDE_DIR env var, then ~/software/TackleBox/FlyGuide):
--flyguide-dir /path/to/FlyGuide

# Cache directory (default: ~/.cache/fillet/plausibility):
--cache-dir /scratch/plausibility_cache    # use a fast disk for NFS setups

# Verbose output:
--verbose
```

**Geographic bbox examples:**
```bash
# Vancouver Island, BC:
--bbox=-130,48,-120,55

# Scotland:
--bbox=-8,54,0,61

# Scandinavia:
--bbox=3,55,32,72

# Tip: use https://boundingbox.klokantech.com/ to draw a box on a map and copy the CSV
```

### Plausibility TSV format

The TSV has 8 columns. An example is at `examples/plausibility_taxa.tsv`:

```
name                    weight  plausibility_source  plausibility_category  kingdom   phylum      region                   period
Bison priscus           1.25    palaeo               confirmed_fossil        Animalia  Chordata    Pacific Northwest Coast  Pleistocene
Rangifer tarandus       1.25    gbif,palaeo          extant_and_fossil       Animalia  Chordata    Pacific Northwest Coast  Holocene
Ursus arctos            1.25    gbif                 extant_occurrence       Animalia  Chordata    Pacific Northwest Coast  Holocene
Tursiops truncatus      0.75    manual               unlikely_inland         Animalia  Chordata    Pacific Northwest Coast  Holocene
```

| Column | Description |
|--------|-------------|
| `name` | Scientific name (must match NCBI taxonomy — genus or species) |
| `weight` | Prior weight for this taxon. `1.25` = mildly favoured; `0.75` = mildly discouraged; `1.0` = neutral |
| `plausibility_source` | Where the confirmation came from (`gbif`, `palaeo`, `manual`, `gbif,palaeo`) |
| `plausibility_category` | `confirmed_fossil`, `extant_occurrence`, `extant_and_fossil`, `unlikely_inland`, etc. |
| `kingdom` | Animalia / Plantae / Fungi / Bacteria (optional — informational only) |
| `phylum` | (optional — informational only) |
| `region` | Named region (optional — for record keeping) |
| `period` | Time period (optional — for record keeping) |

Only `name` and `weight` are required. The other columns are metadata for record-keeping.

### Manual TSV creation

You can create the TSV by hand if automated queries are unavailable or impractical.
Start from the example at `examples/plausibility_taxa.tsv`:

```bash
cp /path/to/fillet/examples/plausibility_taxa.tsv plausibility/mysite_taxa.tsv
# Edit with any text editor or spreadsheet
```

Add one row per taxon you expect at your site based on literature, regional databases
(e.g. Neotoma Explorer, Paleobiodb.org), or your own local knowledge. Assign:
- `weight = 1.25` for taxa with confirmed regional or fossil records
- `weight = 0.75` for taxa that are implausible (e.g. marine mammals at an inland site)
- `weight = 1.0` (or omit the row) for taxa with no prior expectation

Genus-level entries match all species within that genus.

### Use the TSV in classification

```bash
# Single-sample:
fillet metagenome ... \
    --regional-taxa     plausibility/site_taxa.tsv \
    --regional-prior-weight 1.0    # scale factor on top of per-taxon weights

# Batch:
fillet batch ... \
    --regional-taxa     plausibility/site_taxa.tsv \
    --regional-prior-weight 1.0
```

In the GUI: confirmed taxa show a teal ecological-context badge on the lower left rim of the node. The Authentication panel
shows `eco_support = TRUE/FALSE` for the selected taxon. Unconfirmed taxa are still fully
shown — the prior never hides them.

### When to skip plausibility

- Very degraded samples where taxonomic signal is inherently noisy (plausibility adds little)
- Modern environmental samples where all taxa are equally plausible
- When you do not have a GBIF/FlyGuide connection and cannot build the TSV

In all these cases, simply omit `--regional-taxa`. All functionality works without it.

---

## 9. Deconvolution

When Fillet assigns reads to a genus rather than a species (due to ambiguous alignment evidence),
deconvolution runs a targeted re-analysis using a larger, clade-specific reference database to
attempt species-level disambiguation. This is especially useful for bone samples with high
endogenous content, or any clade where species identity matters.

### Run deconvolution

A within-clade deconvolution step runs by default at the end of `fillet metagenome`, `fillet batch` and `fillet classify`
(skip it with `--no-deconvolve`). It is display only: it shows in the viewer but never changes which taxa are called or
their evidence tiers. To run the targeted re-analysis after the fact:

```bash
fillet deconvolve \
    --sample-dir results/MySample \
    --nodes /data/taxonomy/YYYY-MM-DD/nodes.dmp \
    --names /data/taxonomy/YYYY-MM-DD/names.dmp \
    --db /data/NCBI_NT \
    --threads 32
```

To target specific clades:

```bash
# --sensitivity: fast | balanced | thorough | exhaustive (more thorough = slower, considers
# more candidate alignments per clade).
fillet deconvolve \
    --sample-dir results/MySample \
    --clades "Bison" "Ursus" \
    --sensitivity thorough \
    --nodes /data/taxonomy/YYYY-MM-DD/nodes.dmp \
    --names /data/taxonomy/YYYY-MM-DD/names.dmp \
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
> mito ×2.0, chloroplast ×3.0, bacteria ×2.5, nuclear ×7.0.
> These are preliminary estimates — calibrate with your own mapping data.

```bash
fillet assembly-candidates results/MySample/Libraries/MySample.fillet
```

Output columns include the fraction of the primary reference covered at ≥1× and ≥3×
(`frac_ref_ge1x`, `frac_ref_ge3x`), the coverage class (A–D; stored in the `tier` column), the older estimated depth/breadth, and notes
on what genome types can/cannot be assessed given the database used.

### Coverage class meanings

The coverage class is computed from the **exact base-level depth** of the taxon's primary reference
(the accession most of its direct reads hit), using all of the taxon's directly assigned
reads. It is display/export only; classification never reads it. Coverage class A requires at least
80% of the reference sequence covered at ≥3× depth:

| Class | Criterion | Interpretation |
|------|-----------|----------------|
| A | ≥80% of the reference covered at ≥3× | Assembly candidate (reference-mapped assembly viable) |
| B | ≥80% at ≥1×, or ≥50% at ≥3× (not A) | Partial — try assembly; may need enrichment or more data |
| C | ≥50% at ≥1× (not A/B) | Low coverage — unlikely to assemble well |
| D | <50% of the reference covered at ≥1× | Not a candidate |
| ? | fewer than 10 direct reads, or no alignment coordinates | Coverage not evaluated |
| COMPETITIVE | Two+ species in same genus, both class A/B, conflict_frac > 0.30 | Do not assemble independently — reads are ambiguous between species |

The PDF coverage panel prints the coverage class on the last line of its header (for example
`Coverage class A (91% at ≥3×)` or `Assembly: not a candidate (3× coverage 0%)`) and its inset
bars show the fraction of bases at ≥1×, ≥3× and ≥10× (red tick = the 80% criterion on the ≥3× bar).
The GUI coverage panel computes the same line from the reads it loaded (at most 2000 per taxon);
the Assembly tab and the PDF use all reads. The earlier read-count/window/stack-concentration
estimate is kept as `legacy_tier` in the TSV for reference (`--threshold` only affects it).

### Filter and export

```bash
# Only show bacteria, coverage class A or B:
fillet assembly-candidates MySample.fillet \
    --kingdom bacteria \
    --min-tier B \
    --format tsv \
    --output assembly_candidates.tsv

# Adjust thresholds (use your own reference mapping data to calibrate).
# Format is genome_type.key=value (dot-separated, NOT underscore):
fillet assembly-candidates MySample.fillet \
    --threshold mito.tier_a_reads=100 \
    --threshold mito.tier_a_windows=15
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

Output shows a funnel table, grouped by pipeline stage. Stages are **preprocessing**
(dedup/adapter/length drops — count-only, individual read names are not tracked),
**screening** (informational only — KrakenUniq/Kraken2 pre-filter stats; reads are
NOT dropped at this stage, everything still gets aligned against the LAST DB), and
**classification** (RELIC-LCA's own per-read outcome — fully traceable by read name
via `fillet export-unassigned`):

```
Stage           Fate                                    Reads      % of input
────────────────────────────────────────────────────────────────────────────
preprocessing   Input reads                         10,000,000        100.0%
preprocessing   Dropped: PCR duplicates               3,200,000         32.0%
preprocessing   Dropped: adapter contamination           45,000          0.5%
preprocessing   Dropped: too short                       12,000          0.1%
preprocessing   Passed preprocessing                  6,743,000         67.4%
classification  Classified (assigned taxon)           4,800,000         48.0%
classification  Unclassified: no candidate hits       1,200,000         12.0%
classification  Unclassified: EM demoted                350,000          3.5%
classification  Unclassified: LCA too broad             243,000          2.4%
classification  Unclassified: above rank cap                  0          0.0%
────────────────────────────────────────────────────────────────────────────
FINAL ASSIGNED:                                       4,800,000         48.0%
NOVEL / UNKNOWN (aligned but unclassified):             793,000          7.9%
```

> **Note**: preprocessing drop counts (dedup/adapter/length) are available only for samples
> that have a `pipeline_summary.json` in `RunData/<sample>/`.
> Other samples show classification-stage counts only. The real CLI output is a boxed
> table (`fillet read-fate --format table`, the default); TSV/JSON are also available
> via `--format tsv`/`--format json`.

The `novel` category — reads that aligned to the database but could not be classified —
are candidates for unknown organisms. Export all unassigned reads (this includes the
novel/aligned-but-unclassified set) for BLAST or de novo analysis:

```bash
fillet export-unassigned MySample.fillet --output novel_reads.tsv
```

> `novel` itself is not a literal `--status` value you can filter on directly — it's a
> derived count (aligned reads minus assigned minus no-candidate-hits). Omitting
> `--status` exports every unassigned read; use `--status` only if you already know the
> exact status string stored for the reads you want (see `fillet export-unassigned --help`).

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

# Limit how many rows are written:
fillet export-unassigned MySample.fillet --max-reads 50000 --output unassigned.tsv
```

> `--status` does an exact match against the raw `read_assignment.status` column, which for
> most unclassified reads is the literal string `unclassified:no_candidate_hits` — other
> outcomes (EM-demoted, rank-capped, LCA-too-broad) get compound strings with the taxon name
> baked in (e.g. `assigned;rank_cap:unclassified(Bison priscus@species)`), so they're not
> practical to filter on directly. Omitting `--status` (as above) is the normal way to use
> this command; only pass it if you've inspected `read_assignment.status` yourself first.

### Software versions and methods text

```bash
# Print versions of all tools used:
fillet versions

# Generate a ready-to-paste methods paragraph:
fillet versions --methods \
    --nodes /data/taxonomy/YYYY-MM-DD/nodes.dmp \
    --blast-db-dir /data/NCBI_NT \
    --kraken-db /data/krakenuniq-nt

# Export versions table to TSV:
fillet versions --export versions.tsv
```

### Migrate old outputs

If you have outputs in the flat directory layout (`.viewer.sqlite` files):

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

> **Existing output files**: `fillet merge` refuses to replace an existing `--output` file unless
> you add `--overwrite` (so re-run scripts that reuse the same output path need it). It always
> refuses an `--output` that is also one of the `--input` files, even with `--overwrite`.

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

The evidence heatmap draws taxa by samples from `.fillet` files, with each cell's evidence-tier symbol:

```bash
# Evidence heatmap: read counts with each cell's evidence-tier symbol (reads .fillet files)
fillet plot --type evidence-heatmap -i results/Libraries/ -o figures/evidence_heatmap --tier-filter 1-3 --top-n 30
# writes evidence_heatmap.pdf (editable text), .svg, .png and .tsv (the numbers)
```

Blank (negative-control) samples are left out of the evidence heatmap by default, so their reads cannot decide which taxa
are shown; add `--include-controls` to keep them (their columns are then labelled `[blank]`).

All chart types also work interactively in the GUI under **View → Analyze** with live controls and one-click export. In the
GUI, the evidence heatmap is under Analysis > Quick chart > Evidence heatmap. The "Tier symbols" toggle above the chart options
draws the tier symbols on the Heatmap, Bubble, Bar and Damage vs Reads / Breadth charts (off by default). See
[READING_RESULTS.md](READING_RESULTS.md) for what the symbols mean.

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
| Sediment (Holocene–Pleistocene, mixed community) | `--ref-mode organelles-prokaryotes --mode mixed` |
| Bone or tooth (high endogenous, species ID needed) | `--ref-mode organelles-prokaryotes --mode mixed` + `fillet deconvolve` |
| Environmental water or modern soil | `--mode bacteria-genome` (leave the reference scope at its default) |
| Organelle-enriched library | `--mode mixed` (leave the reference scope at its default) |

### Composite authenticity threshold

The composite authenticity score (0–1) combines posterior, windows, coverage evenness (Gini),
stacking-excess (SES), reference breadth, damage, per-reference SES, and read count — it does
NOT include blank fraction, which is tracked as a separate contamination check (see the blank
fraction section above). See FILLET_MANUAL.md §9.2 for the exact per-term weights. Rough
guidance:

| Score | Interpretation |
|-------|----------------|
| > 0.6 | High confidence — multiple evidence lines consistent |
| 0.3–0.6 | Moderate — inspect spider chart and damage panel |
| 0.1–0.3 | Marginal — requires additional contextual support |
| < 0.1 | Low — likely stacking artefact or lab contaminant |

A default of `--min-composite-authenticity 0.20` is applied automatically on every CLI command
that classifies reads (`classify`, `metagenome`, `batch`, `batch-metagenome`) — you don't need
to pass it unless you want a different threshold. Override at classification time:

The default 0.20 (first score) plus the 0.50 / 0.35 second score for ranks above genus is the validated gate; raising the threshold removes more low-support taxa; 0 switches off only the first score.

```bash
--min-composite-authenticity 0.25    # stricter than the default
--min-composite-authenticity 0       # switches off the first score only
```

### Default scoring settings and opt-in switches

The shipped defaults (the assignment rule package of posterior ladder and single-genus rules on, windows-capped composite gate on,
cross-domain-tie demotion on) were derived on four simulated regions with ground truth;
see FILLET_MANUAL.md section 15.6 ("How the Default Scoring Settings Were Derived") and
its table "Opt-in and non-default settings" for what each opt-in does, what was measured
for it, and whether it is recommended. Do not enable the entropy-ceiling ladder or the
LCA cap without reading that table first. Validation was on simulated data only.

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
--em-iterations 0    # disable the ambiguous-read refinement pass — use for very large files
                       # (> 1 GB reads) to avoid memory pressure. Damage-aware scoring
                       # (damage_mode="auto") is unaffected: it runs via a bounded pre-pass
                       # antiquity probe independent of em_iterations, so an ancient sample
                       # still gets damage-corrected scoring even at --em-iterations 0.
```

### KrakenUniq thresholds

These control which taxa pass the screening step and enter the RefKing database:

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

### Very large RefKing database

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
- Lower score threshold: `--last-min-score 50` (if you set 150 explicitly, try lowering it; if unset, LAST uses its automatic threshold)
- Check read length: very short reads (< 25 bp) may not align
- Check that the RefKing database was built successfully (look for `.suf`/`.bck` files in
  `subset_last_db/` — not `.prj`, which LAST's `lastdb` writes at the *start* of indexing
  and does not indicate a completed build)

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
sqlite3 MySample.fillet "SELECT COUNT(*) FROM summary WHERE json_extract(metrics_json, '$.cumulative_hard_reads') > 0;"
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
    --ref-mode organelles-prokaryotes --mode mixed \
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
fillet plausibility --bbox=-130,48,-120,55 --age-years 14000 \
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
