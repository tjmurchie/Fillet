# Fillet Installation Guide

**Package**: `fillet` v0.9.0 (corrected 2026-07-11 — an earlier version of this doc said
`tacklebox-fillet v0.7.0-alpha`, which matches neither the real package name nor the
current version reported by `fillet --version`; see `pyproject.toml`)  
**Python**: 3.10+ (3.11 recommended)  
**Platforms**: 64-bit Linux, macOS (Linux strongly recommended for full tool support)

---

## Requirements

| Requirement | Minimum | Notes |
|---|---|---|
| Python | 3.10 | 3.11 tested and recommended |
| conda / mamba | any | mamba is significantly faster for env solving |
| RAM | 16 GB | 64 GB+ recommended if using Kraken2 standard (222 GB hash) |
| Disk | 500 GB+ | NT BLAST DB (~80 GB) + Kraken2 standard (~222 GB) + outputs |

External tools required at runtime (installable via conda — see below):

- **fastp** — adapter trimming and quality filtering
- **LAST** (`lastdb`, `lastal`) — aDNA-aware alignment
- **BLAST+** (`blastn`, `makeblastdb`, `update_blastdb.pl`) — nucleotide search
- **KrakenUniq** *or* **Kraken2** — k-mer pre-screening (only one is required; `--screener auto`, the default, prefers KrakenUniq when both are installed since its unique-k-mer counts give a more reliable presence signal — see [GETTING_STARTED.md](GETTING_STARTED.md))
- **samtools** — BAM/SAM handling

---

## Quick Install (conda recommended)

```bash
# 1. Clone the repository
git clone https://github.com/tjmurchie/Fillet.git
cd Fillet

# 2. Create the conda environment from the bundled spec
conda env create -f environment.yml
# or, faster:
mamba env create -f environment.yml

# 3. Activate
conda activate fillet

# 4. Install Fillet in editable mode
pip install -e .

# 5. Verify
fillet --version
```

> **GUI note**: The GUI extras are commented out in `environment.yml` by default because
> PyQt6 has a harfbuzz/freetype conflict on many Linux servers. See
> [GUI Dependencies](#gui-dependencies) below.

---

## Manual Install (step by step)

### 1. Create a clean conda environment

```bash
conda create -n fillet python=3.11
conda activate fillet
```

### 2. Add required channels

```bash
conda config --env --add channels bioconda
conda config --env --add channels conda-forge
```

### 3. Install external bioinformatics tools

```bash
conda install -n fillet \
    "last=1454" \
    "blast=2.16" \
    "fastp>=0.23" \
    "krakenuniq=1.0" \
    "kraken2>=2.1" \
    "samtools>=1.18"
```

> Pin `last=1454` and `krakenuniq=1.0` — newer minor versions have occasionally introduced
> output format changes that affect Fillet's parsers.

### 4. Install Fillet core

```bash
# Core only (no GUI)
pip install -e .

# With Excel report support (openpyxl)
pip install -e ".[xlsx]"

# With Qt GUI (requires a working display or Xvfb)
pip install -e ".[gui]"
```

### GUI Dependencies

The GUI requires `PyQt5` on most Linux servers. `PyQt6` conflicts with system harfbuzz/freetype
on RHEL/Rocky 9 and similar distributions.

```bash
# Install PyQt5 via conda (avoids the harfbuzz conflict)
conda install -n fillet pyqt
pip install -e ".[gui]"
```

If you see `ImportError: libharfbuzz.so.0` when launching the GUI, add the conda env lib
directory to `LD_LIBRARY_PATH`:

```bash
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:$LD_LIBRARY_PATH"
fillet gui
```

---

## Database Setup

### NCBI NT BLAST Database

Requires BLAST+ (`update_blastdb.pl` must be on PATH):

```bash
mkdir -p /data/blast/nt
cd /data/blast/nt
# Download and decompress all NT volumes (~80 GB, may take several hours)
update_blastdb.pl --decompress nt
```

Set the environment variable so Fillet can find the database:

```bash
export BLASTDB=/data/blast/nt
# Add to ~/.bashrc or your conda activation script for persistence
```

Alternatively, pass `--blast-db-dir /data/blast/nt` to `fillet metagenome` / `fillet classify`
on each run (overrides `BLASTDB`).

### NCBI Taxonomy

Fillet has a built-in downloader:

```bash
fillet update-taxonomy --outdir /data/taxonomy/
# Creates /data/taxonomy/YYYY-MM-DD/ with nodes.dmp, names.dmp, merged.dmp
```

Pass the dated directory to classify:

```bash
fillet classify --taxonomy /data/taxonomy/2026-03-31/ ...
```

### Kraken2 Standard Database

Build from scratch (~222 GB; requires ~500 GB temporary disk space during build):

```bash
kraken2-build --standard --db /data/kraken2-standard --threads 32
```

> **NFS note**: Loading the `hash.k2d` file over NFS can take 15–60 minutes the first time
> (the kraken2 process will appear in D-state while the OS pages in the 222 GB hash). This is
> normal — do not kill the process. Subsequent runs benefit from OS page cache if RAM allows.

### KrakenUniq NT Database

A prebuilt KrakenUniq NT database is available from the SciLifeLab National Bioinformatics
Infrastructure Sweden (NBIS) Figshare repository:

```
https://figshare.scilifelab.se/articles/dataset/KrakenUniq_NT_database/
```

Download and extract to a directory, then pass `--krakenuniq-db /data/krakenuniq-nt/` to
`fillet metagenome`.

---

## Verify Installation

After setup, confirm each tool is accessible:

```bash
fillet --version
fastp --version
lastdb --version
blastn -version
kraken2 --version
krakenuniq --version
samtools --version
```

If any tool prints "command not found", ensure the conda environment is activated:

```bash
conda activate fillet
which fastp  # should point into your conda env
```

---

## Troubleshooting

### `BLASTDB` not set

```
Error: No BLAST database found. Set BLASTDB or pass --blast-db-dir.
```

Set the environment variable or pass the flag explicitly:

```bash
export BLASTDB=/data/blast/nt
# or
fillet classify --blast-db-dir /data/blast/nt ...
```

### PyQt6 harfbuzz / freetype conflict

Symptom: GUI launches but crashes immediately or raises `ImportError: libharfbuzz.so.0`.

Fix: Use PyQt5 instead (installed via `conda install pyqt`, which bundles the correct Qt5 libs):

```bash
conda install -n fillet pyqt  # installs PyQt5
pip install pyqt5-sip          # if not pulled in automatically
```

`qtpy` (used by Fillet) automatically selects PyQt5 when PyQt6 is absent or broken.

### Kraken2 process stuck in D-state

This is expected when loading a large hash table from NFS. The kernel is paging in `hash.k2d`
(222 GB for the standard database). The process will be unresponsive until the file is fully
loaded into page cache. Let it run; it will eventually proceed. Estimated wait on NFS:
15 minutes to 2 hours depending on NFS throughput and available RAM.

### samtools not found

```bash
which samtools  # should be inside your conda env
conda activate fillet
```

If samtools is installed but not found at runtime (e.g., from a subprocess), ensure the conda
env `bin/` is first on `PATH`:

```bash
export PATH="$CONDA_PREFIX/bin:$PATH"
```

### `ModuleNotFoundError: No module named 'fillet'`

The package is not installed in the active environment. Activate the correct env and reinstall:

```bash
conda activate fillet
pip install -e .
```

---

## Running Your First Sample

`fillet metagenome` runs the full pipeline: preprocessing → screening → alignment → classification.

```bash
fillet metagenome \
    --fastq-r1 reads_R1.fastq.gz \
    --fastq-r2 reads_R2.fastq.gz \
    --outdir results/sample01/ \
    --sample-id sample01 \
    --screener kraken2 \
    --kraken-db /data/kraken2-standard \
    --blast-db-dir /data/blast/nt \
    --nodes /data/taxonomy/2026-03-31/nodes.dmp \
    --names /data/taxonomy/2026-03-31/names.dmp \
    --threads 16 \
    --min-length 35 \
    --em-iterations 10

# View results interactively (v0.9+ writes Libraries/{sample_id}.fillet, not a bare viewer.sqlite)
fillet gui results/sample01/Libraries/sample01.fillet
```

(Corrected 2026-07-11 — an earlier version of this example used `--query reads.fastq.gz` for raw FASTQ input, but `--query` actually expects an already-preprocessed FASTA and skips Stage 0 entirely; raw paired FASTQ needs `--fastq-r1`/`--fastq-r2`, shown above. It also used three flags that don't exist — `--screener-db`, and a single `--taxonomy` directory flag — and pointed the GUI at a bare `viewer.sqlite` path, the pre-v0.9 legacy layout, rather than the current `Libraries/{sample_id}.fillet` path.)

Key flags:

| Flag | Description |
|---|---|
| `--screener` | `auto` (default, prefers KrakenUniq if available), `krakenuniq`, or `kraken2` — there is no `none` choice |
| `--kraken-db` | Path to the KrakenUniq/Kraken2 database directory |
| `--blast-db-dir` | NT BLAST database directory (overrides `BLASTDB`) |
| `--nodes` / `--names` | NCBI `nodes.dmp` / `names.dmp` paths (alternative: `--taxonomy-tsv` for a single curated TSV) |
| `--em-iterations` | EM refinement iterations (default: 1; 0 = disable/streaming mode, use for files >1 GB) |
| `--min-length` | Minimum read length after trimming (default: 24 bp; 35 bp is a stricter example value, not the default) |
| `--contaminants-file` | TSV of known contaminant taxids to flag |
| `--depth-file` | CSV mapping sample IDs to sequencing depth for RPM normalization |

For batch processing of multiple samples, see `fillet batch --help` and the
[GETTING_STARTED.md](GETTING_STARTED.md) guide.
