# Fillet Installation Guide

**Package**: `fillet` v1.1.0 (see `pyproject.toml`)  
**Python**: 3.10+ (3.11 recommended)  
**Platforms**: 64-bit Linux, macOS (Linux strongly recommended for full tool support)

---

## Requirements

| Requirement | Minimum | Notes |
|---|---|---|
| Python | 3.10 | 3.11 tested and recommended |
| conda / mamba | any | mamba is significantly faster for env solving |
| RAM | 16 GB for the GUI alone | The pipeline needs the RAM in the Resources table below |
| Disk | see Resources | A first full setup needs about 2.5 to 3 TB plus your outputs |

## Resources

Fillet builds its own databases, so a first full setup needs a large server. This is the one table of sizes and times;
other pages link here. Times were measured once on a 128-core Linux server with 2 TB of RAM.

| Item | Disk | Time | RAM | Notes |
|---|---|---|---|---|
| NCBI nt (BLAST format) | about 0.7 to 1.0 TB, growing with each snapshot | about 13 h to download (often more than a day) | modest | One time per snapshot; `fillet download-nt` |
| NCBI taxonomy | a few GB at most | minutes | modest | `fillet update-taxonomy` |
| KrakenUniq screening database | about 680 to 740 GB when finished; 0.4 to 1.5 TB while building, depending on the build tier | about 20 to 23 h with about 100 threads | about the size of the finished database for the `hpc` tier (about 0.7 TB); the `workstation` and `server` tiers need less | One time; `fillet build-kraken-db` |
| Alignment (LAST) database | about 450 to 560 GB for a regional batch | about 40 to 48 h to build | peak about 0.5 TiB with a 467 GB database; smaller databases need proportionally less | Built once per batch by `fillet batch` and shared by every library in it |
| One library, after the databases exist | outputs only | roughly 4 to 10 h | as above | Alignment is fastest when the database stays in memory |
| Whole first run | about 2.5 to 3 TB free disk plus outputs | 46 to 57 h wall time, including the 40 to 48 h one-off alignment database build, which is shared by all libraries in the batch | | |

Minimums and typical hosts:

- **Minimum to browse results:** any computer that runs the GUI (16 GB RAM). You do not need the databases to open a `.fillet` file.
- **Minimum to run the pipeline:** enough RAM to hold the alignment database (a small regional or test database needs far
  less than the table above) and free disk for the three databases. Use `--build-tier workstation` for the screening database
  on a smaller machine; it loses some k-mer resolution (see [FILLET_MANUAL.md section 6.10.1](../FILLET_MANUAL.md#6101-resource-tiers-in-detail)).
- **Typical for a regional batch:** a 64 to 128-core server with 1 to 2 TB of RAM and 3 TB of free disk.

**Memory and storage for alignment.** `lastal` memory-maps the shared LAST alignment database, so alignment is fastest when
that database stays in memory (the operating system's page cache). There is no firm RAM floor beyond the measured peak in the
table above. Where several large databases compete for memory:

- The screening database is released from the page cache as soon as screening has finished (`--keep-kraken-cached`, or
  `[runtime] release_kraken_cache = false`, keeps it cached).
- `--prewarm-last-db auto` (or `[runtime] prewarm_last_db = "auto"`) reads the LAST database into memory in one sequential pass
  before alignment when it sits on network storage (nfs, nfs4, cifs, lustre, gpfs, beegfs) and is not already mostly resident;
  `on` always does it, `off` (the default) never does. Neither option changes any result; both are Linux only.
- `fillet run --check` and the wizard Review page note (information only, never a warning) when the alignment database is
  larger than the memory available for caching, or sits on network storage with a cold cache.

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

> **Connecting over SSH to a remote/headless server?** The GUI needs a display to render to.
> Reconnect with X11 forwarding enabled -- `ssh -X user@host` (or `-Y` for trusted forwarding) --
> before running `fillet gui`. Without it, the GUI fails to launch with a Qt "could not connect to
> display" error. An already-open SSH session started without `-X` can't be upgraded in place;
> reconnect with the flag set.

> **The repository includes a 65 MB database.** `src/fillet/data/palaeo_db/builtin_palaeo.sqlite`
> (with `fillet_manifest.json`) is the built-in Quaternary palaeo-occurrence database that
> Fillet's ecological plausibility check uses for samples older than 500 years (a taxon with
> fossil records near the site is plausible; one known only from distant regions is flagged).
> It is tracked in git and packaged in the wheel, so a normal clone or `pip install` has it. If
> it is missing, Fillet logs a WARNING, and the run README / `00_RUN_INFO.json` / `VERIFY.txt`
> say that palaeo plausibility is unavailable; re-clone or copy the file back into place (or
> set `FILLET_PALAEO_DB` to a copy).

### GUI Dependencies

The `[gui]` extra installs `qtpy` with `PyQt6`, plus `numpy`, `scipy`, `scikit-learn` and
`matplotlib` (numpy is also what builds the GUI cache tables written at export; a core install
without it simply skips them and the GUI computes the same views live). `qtpy` accepts any of
PyQt5, PyQt6 or PySide6. On RHEL/Rocky 9 and similar servers `PyQt6` can conflict with system
harfbuzz/freetype; if it does, use `PyQt5` as below.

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

### Network access

Classification runs never contact the network by default. The only optional online step after
a run is the reference-annotation pre-fetch (gene, CDS, rRNA and tRNA features of the reference
accessions, shown in the alignment window and the Coverage tab): it is off by default
(`[annotations] prefetch = "false"`). Set it to `"auto"` (only when NCBI answers a short probe)
or `"true"` to fetch automatically, or fetch on demand with `fillet fetch-annotations FILE` or
the Fetch annotations button. Only accession numbers are sent to NCBI (at most 3 requests per
second per process), and records are cached in `~/.cache/fillet/annotations` (override with
`FILLET_ANNOT_CACHE`; `FILLET_NO_ANNOT_PREFETCH=1` disables the automatic step regardless of the
setting). Download steps (`fillet download-nt`, `fillet update-taxonomy`) naturally need network
access.

---

## Database Setup

### NCBI NT BLAST Database

Requires BLAST+ (`update_blastdb.pl` must be on PATH):

```bash
mkdir -p /data/blast/nt
cd /data/blast/nt
# Download and decompress all NT volumes (several hundred gigabytes, many hours)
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
# --outdir is the only required flag. Pass --no-date-subdir to write directly into it
# instead of creating a dated subfolder; --keep-tarball to keep the downloaded taxdump.tar.gz.
fillet update-taxonomy --outdir /data/taxonomy/
# Creates /data/taxonomy/YYYY-MM-DD/ with nodes.dmp, names.dmp, merged.dmp
```

Pass the dated directory to classify:

```bash
fillet classify --taxonomy /data/taxonomy/YYYY-MM-DD/ ...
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

> **What's included, what isn't, and why — read this before building.**
>
> KrakenUniq's only role in Fillet is fast first-pass *screening* — narrowing candidate species
> before the real reference-building and alignment stages. By default, `fillet build-kraken-db`
> builds a screening database that includes:
>
> - **Bacteria / Archaea**: complete genomes, 16S/23S rRNA barcodes
> - **Viruses**: complete genomes, long GenBank sequences, marker genes
> - **Animals**: mitochondrial genomes, CO1/cytb/12S/18S/28S barcodes
> - **Plants**: mitochondrial + chloroplast genomes, rbcL/matK/trnH-psbA/ITS1/ITS2 barcodes
> - **Fungi**: mitochondrial genomes, ITS1/ITS2/5.8S/LSU barcodes
> - **Protists / other eukaryotes**: mitochondrial genomes, 18S/28S/ITS barcodes
>
> It **excludes**, for every kingdom: predicted/computational sequences (RefSeq `XM_`/`XR_`) and
> synthetic constructs (cloning vectors). For animals/plants/fungi/protists specifically, it also
> excludes **eukaryote nuclear (chromosomal) genomes** — bacteria, archaea, and viruses keep
> their nuclear/complete genomes, since that's their primary identifying sequence.
>
> **If you need eukaryote nuclear-genome-level resolution, Fillet's default screening database
> does not include eukaryote nuclear genomes.** This isn't an oversight — it's a deliberate tradeoff:
> eukaryote nuclear genomes are ~76% of NCBI NT's total size (measured by a full pass over the
> NT accession index), they carry long cross-species-conserved regions that produce
> real false positives at the screening stage, and every read of every sample gets screened
> against this database, so its size drives both build time and per-sample runtime directly.
> Including full nuclear genomes would need a database an order of magnitude larger — tens of TB
> at build time — impractical for most research computing environments. See
> [FILLET_MANUAL.md §6.10](../FILLET_MANUAL.md#610-the-krakenuniq-screening-database-fillet-build-kraken-db)
> for the full rationale.

**Option A (recommended): build with Fillet's own tools.** Each step below shows its progress as it runs.

```bash
# 1. Download NT (resumable; auto-verifies integrity + builds the accession index). This ALSO
#    downloads NCBI's taxonomy dump automatically (into /data/blast/nt/taxonomy/, unless
#    --skip-taxonomy or --taxonomy-outdir DIR says otherwise) -- step 2 below is only needed
#    if you deliberately skipped that or want a taxonomy refresh independent of this
#    particular NT download. Either way, build-kraken-db in step 3 still needs
#    --nodes/--accession-index passed explicitly; it never looks inside --blast-db-dir for
#    them on its own.
fillet download-nt --outdir /data/blast/nt
#    Finishes by printing a ready-to-run `fillet build-kraken-db` command with every path
#    already filled in -- copy that instead of retyping step 3's paths by hand. It also
#    prints the NT snapshot date, resolved from the BLAST DB's own metadata. The folder name
#    and the download date are not reliable; Fillet reads the snapshot date from the
#    database itself and prints it.

# 2. OPTIONAL -- only if you skipped taxonomy above, or want a separate/shared taxonomy
#    directory reused across multiple NT downloads instead of a fresh copy each time.
fillet update-taxonomy --outdir /data/taxonomy/
#    Creates /data/taxonomy/YYYY-MM-DD/nodes.dmp -- match that real dated subfolder in
#    --nodes below.

# 3. Build the KrakenUniq screening database. --db-dir/--blast-db-dir/--nodes/
#    --accession-index are all required; --build-tier controls how hard to shrink the
#    k-mer set (workstation/server/hpc -- see the note and FILLET_MANUAL.md §6.10.1 below).
fillet build-kraken-db \
  --db-dir /data/krakenuniq-nt \
  --blast-db-dir /data/blast/nt \
  --nodes /data/blast/nt/taxonomy/nodes.dmp \
  --accession-index /data/blast/nt/nt_accession_index.tsv.gz \
  --build-tier server
```

> **Note:** `--build-tier` size boundaries (`workstation`/`server`/`hpc`) are starting
> recommendations: peak RAM is about 1.0 times the final k-mer database size, and the disk
> estimates come from a full-scale build (see FILLET_MANUAL.md section 6.10.5). `server` is a
> reasonable starting point for a typical lab server; run `fillet build-kraken-db --help` for
> current definitions.
>
> **`--auto-name-db-dir` / `--db-name-prefix` / `--db-name-suffix`** (not shown above, all
> optional): with `--auto-name-db-dir`, `--db-dir` is instead treated as a *parent* directory and
> the real build directory is auto-named from the NT snapshot's own real date (read from the BLAST
> DB's metadata, never trusted from a directory name) -- see
> [FILLET_MANUAL.md §6.11.4](../FILLET_MANUAL.md#6114-the-krakenuniq-db-naming-convention---auto-name-db-dir)
> for the full naming mechanics and a worked example.

**Option B: use a prebuilt database.** A prebuilt, **unfiltered** (full-NT, including eukaryote
nuclear genomes) KrakenUniq NT database is available from the SciLifeLab National Bioinformatics
Infrastructure Sweden (NBIS) Figshare repository:

```
https://figshare.scilifelab.se/articles/dataset/KrakenUniq_NT_database/
```

Download and extract to a directory, then pass `--krakenuniq-db /data/krakenuniq-nt/` to
`fillet metagenome`. This database is correspondingly much larger (~2.6 TB) than Option A's
filtered default.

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
    --nodes /data/taxonomy/YYYY-MM-DD/nodes.dmp \
    --names /data/taxonomy/YYYY-MM-DD/names.dmp \
    --threads 16 \
    --min-length 35 \
    --em-iterations 10

# View results interactively (the library file is written to Libraries/{sample_id}.fillet)
fillet gui results/sample01/Libraries/sample01.fillet
```

Note: `--query` expects an already-preprocessed FASTA and skips preprocessing entirely — for raw paired FASTQ input, use `--fastq-r1`/`--fastq-r2` as shown above.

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
