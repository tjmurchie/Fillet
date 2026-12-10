# Fillet Installation Guide

**Package**: `fillet` v1.1.2 (see `pyproject.toml`)  
**Python**: 3.10+ (3.11 recommended)  
**Platforms**: 64-bit Linux (the pipeline and the viewer are developed and tested on Linux; native Windows and macOS viewers are planned)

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
| Cost per library when libraries share one build | outputs only | about 10.6 h wall time per library for a seven-library Yukon batch | peak about 0.5 TiB | About 72 CPU-hours per library in that batch; a single-library batch carries the whole build, about 440 to 490 CPU-hours. See [BENCHMARK.md](BENCHMARK.md#cost) |
| Whole first run | about 2.5 to 3 TB free disk plus outputs | 46 to 57 h wall time, including the 40 to 48 h one-off alignment database build, which is shared by all libraries in the batch | | |

Minimums and typical hosts:

- **Minimum to browse results:** any computer that runs the GUI (16 GB RAM). You do not need the databases to open a `.fillet` file.
- **Minimum to run the pipeline:** enough RAM to hold the alignment database (a small regional or test database needs far
  less than the table above) and free disk for the three databases. Use `--build-tier workstation` for the screening database
  on a smaller machine; it loses some k-mer resolution (see [FILLET_MANUAL.md section 6.10.1](../FILLET_MANUAL.md#6101-resource-tiers-in-detail)).
  Any number of cores works (a 24-core, 48-thread machine is enough): the parallel stages take proportionally longer, and the
  one-off database builds dominate the first run. The times in the table were measured on 128 cores.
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

### External programs

Everything below is installed by `environment.yml` (see Quick Install) except the optional Kraken2. All are Linux
command-line programs that must be on `PATH`; activating the conda environment does that. (The viewer is developed on Linux;
native Windows and macOS viewers are planned.)

| Program (commands) | conda package | Channel | Needed? | Used for |
|---|---|---|---|---|
| fastp | `fastp` (0.23 or newer) | bioconda | Required (or AdapterRemoval) | Stage 0 adapter trimming, merging, filtering |
| LAST (`lastdb`, `lastal`, `maf-convert`) | `last=1650` | bioconda | Required | aDNA-aware alignment; 1650 is the version the benchmarks and the bundled `nt_adna*.train` matrices used |
| gawk (`awk`) | `gawk` | conda-forge | Required | The `maf-convert` step after `lastal` |
| BLAST+ (`blastdbcmd`, `blastn`, `makeblastdb`, `update_blastdb.pl`) | `blast=2.16` | bioconda | Required to build reference databases and to download NT; not needed to only browse results | Extracting reference sequences from NT, downloading NT |
| KrakenUniq (`krakenuniq`, `krakenuniq-build`) | `krakenuniq=1.0` (1.0.4) | bioconda | Required (unless you use `--taxid-file` or only Kraken2) | Stage 1 screening; building the screening database |
| Jellyfish 1 (`jellyfish`) | `kmer-jellyfish>=1.1,<2` | bioconda | Required by `fillet build-kraken-db` | k-mer counting inside `krakenuniq-build`. Jellyfish 2.x does not work; plain `jellyfish` on conda-forge is an unrelated Python package |
| samtools | `samtools>=1.18` | bioconda | Required | BAM input handling |
| Kraken2 | `kraken2>=2.1` | bioconda | Optional | Only for the advanced `--screener kraken2`; not installed by `environment.yml` (`conda install -n fillet kraken2`) |
| AdapterRemoval | `adapterremoval` | bioconda | Optional | Alternative trimmer, used only when fastp is absent or `--preprocess-tool AdapterRemoval` |
| sourmash (Python package and command) | `sourmash>=4.8` | bioconda | Optional | Near-duplicate removal in `fillet build-db`; skipped with a warning when absent |
| seqkit | `seqkit` | bioconda | Optional | Only reported by `fillet versions` |
| screen (or nohup) | system package | | Optional | Lets a wizard-launched run survive logout |
| FlyGuide | part of [TackleBox](https://github.com/tjmurchie/TackleBox) | | Optional | Modern GBIF records for per-sample ecological plausibility (set `FLYGUIDE_DIR`); without it that step uses the bundled fossil and pollen database only |

Python packages (numpy, scipy, matplotlib, pandas, biopython, zstandard, psutil) are installed by `pip install` as part of
Fillet; the GUI extra adds PyQt6, qtpy and scikit-learn.

**KrakenUniq or Kraken2.** Only one is required; `--screener auto` (the default) prefers KrakenUniq when both are installed
since its unique-k-mer counts give a more reliable presence signal (see [GETTING_STARTED.md](GETTING_STARTED.md)).

---

## Quick Install (conda recommended)

Use only the **conda-forge** and **bioconda** channels, and do not use Anaconda's `defaults` channel: it carries commercial
licence terms for larger organisations, and bioconda itself recommends conda-forge plus bioconda with strict channel
priority. `environment.yml` already lists exactly those two channels. If you do not have conda yet, install
[Miniforge](https://github.com/conda-forge/miniforge) (conda-forge only by default) or micromamba.

```bash
# 0. One time: strict channel priority (the channels themselves come from environment.yml)
conda config --set channel_priority strict

# 1. Clone the repository
git clone https://github.com/tjmurchie/Fillet.git
cd Fillet

# 2. Create the conda environment from the bundled spec (mamba or micromamba are faster, same arguments)
conda env create -f environment.yml
# or: mamba env create -f environment.yml
# or: micromamba create -f environment.yml

# 3. Activate
conda activate fillet          # micromamba: micromamba activate fillet

# 4. Install Fillet with the GUI (use  pip install -e .  for the command-line pipeline only)
pip install -e ".[gui]"

# 5. Verify (should print: Fillet 1.1.2)
fillet --version
```

> **GUI note**: `[gui]` installs PyQt6 from PyPI. On RHEL/Rocky 9 and similar servers it can fail to import with
> `libharfbuzz.so.0: undefined symbol: FT_Get_Colorline_Stops`; the fix is one line, see
> [GUI Dependencies](#gui-dependencies) below.

---

## Manual Install (step by step)

### 1. Create a clean conda environment

```bash
conda create -n fillet python=3.11
conda activate fillet
```

### 2. Add required channels

Only conda-forge and bioconda, with conda-forge first and strict priority; never `defaults` (see Quick Install).
Skip this step if you used `environment.yml`.

```bash
conda config --env --add channels bioconda
conda config --env --add channels conda-forge      # added last = highest priority
conda config --env --set channel_priority strict
conda config --env --remove channels defaults      # only if "defaults" is listed (conda config --show channels)
```

### 3. Install external bioinformatics tools

```bash
conda install -n fillet -c conda-forge -c bioconda \
    "last=1650" \
    "blast=2.16" \
    "fastp>=0.23" \
    "krakenuniq=1.0" \
    "kmer-jellyfish>=1.1,<2" \
    "samtools>=1.18" \
    "gawk" \
    "sourmash>=4.8"

# Optional: Kraken2, only for the advanced --screener kraken2
conda install -n fillet -c conda-forge -c bioconda "kraken2>=2.1"
```

> `sourmash` is optional at runtime: it is used only for near-duplicate removal while building
> databases (`fillet build-db`). If it is not installed that step is skipped with a warning.

> Pin `last=1650` and `krakenuniq=1.0` — newer minor versions have occasionally introduced
> output format changes that affect Fillet's parsers. Benchmark runs used LAST 1650.
> `krakenuniq-build` also needs Jellyfish 1 (`jellyfish`; conda package `kmer-jellyfish>=1.1,<2`,
> Jellyfish 2.x is not compatible), which the `krakenuniq` conda package brings in; it is listed explicitly because
> `fillet build-kraken-db` stops when `jellyfish` is not on `PATH`. `maf-convert` ships with the `last` package.

### 4. Install Fillet

Run these from the `Fillet` folder you cloned, with the environment active. (`pip install -e` links to that folder, so keep
it; use `pip install .` for a normal copy.)

```bash
# Core only (no GUI)
pip install -e .

# With Excel report support (openpyxl)
pip install -e ".[xlsx]"

# With sourmash from PyPI (skip if you installed sourmash with conda, as above)
pip install -e ".[sourmash]"

# With Qt GUI (requires a working display or Xvfb); extras combine: pip install -e ".[gui,xlsx]"
pip install -e ".[gui]"
```

> The interactive terminal wizard (`fillet wizard --text`), `fillet run` and every command-line step need only the core
> install; only `fillet gui` and the wizard window need `[gui]`.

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
PyQt5, PyQt6 or PySide6.

On RHEL/Rocky 9 and similar servers the PyQt6 wheel can clash with the harfbuzz/freetype libraries that the conda
environment installs. This was reproduced with a fresh `environment.yml` environment on Rocky 9: `fillet gui` fails with
`ImportError: .../lib/libharfbuzz.so.0: undefined symbol: FT_Get_Colorline_Stops`. The fix (verified) is to put the
environment's library folder first, once, for this environment:

```bash
conda env config vars set LD_LIBRARY_PATH="$CONDA_PREFIX/lib"   # stored in the environment
conda deactivate
conda activate fillet                                            # re-activate so it takes effect
fillet gui
```

Or, for one shell only: `export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:$LD_LIBRARY_PATH"`. Fall back to PyQt5 only if that
does not help (not tested here):

```bash
conda install -n fillet pyqt
pip install -e ".[gui]"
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

Use Fillet's own downloader (resumable, verifies the volumes, builds the accession index and also fetches the
taxonomy; needs BLAST+ and network access):

```bash
fillet download-nt --outdir /data/blast/nt      # roughly 0.7 to 1.0 TB; many hours (see the Resources table)
```

Fillet does not read the `BLASTDB` environment variable to find the database. Pass the folder on each run with
`--blast-db-dir /data/blast/nt` (`fillet metagenome`, `fillet batch`, `fillet build-kraken-db`, ...; Fillet then sets
`BLASTDB` itself for the BLAST+ programs it starts), or choose it in the wizard. There is no built-in default database.
The viewer's large alignment window, which looks reference letters up in NT for older files, uses its own setting: the
**Reference database...** choice, then the `FILLET_NT_BLASTDB` environment variable (`export FILLET_NT_BLASTDB=/data/blast/nt`),
then the database recorded in the file. If you also want to run BLAST+ by hand, `export BLASTDB=/data/blast/nt` is the
usual BLAST+ convention.

### NCBI Taxonomy

Fillet has a built-in downloader:

```bash
# --outdir is the only required flag. Pass --no-date-subdir to write directly into it
# instead of creating a dated subfolder; --keep-tarball to keep the downloaded taxdump.tar.gz.
fillet update-taxonomy --outdir /data/taxonomy/
# Creates /data/taxonomy/YYYY-MM-DD/ with nodes.dmp, names.dmp, merged.dmp
```

Pass the dated directory's `nodes.dmp` and `names.dmp` to classify:

```bash
fillet classify --nodes /data/taxonomy/YYYY-MM-DD/nodes.dmp --names /data/taxonomy/YYYY-MM-DD/names.dmp ...
```

### Kraken2 Standard Database (optional, advanced)

Only if you choose `--screener kraken2` (install Kraken2 first, see the program table). The KrakenUniq database below is
the recommended screener. Build from scratch (~222 GB; requires ~500 GB temporary disk space during build):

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

Download and extract to a directory, then pass `--kraken-db /data/krakenuniq-nt/` to
`fillet metagenome` or `fillet batch`. This database is correspondingly much larger (~2.6 TB) than Option A's
filtered default.

---

## Verify Installation

After setup, confirm each tool is accessible:

```bash
fillet --version          # Fillet 1.1.2
fillet versions           # Fillet, Python, every program and Python package, with paths ("not found" for optional ones)
fastp --version
lastdb --version          # 1650
blastn -version           # 2.16.x
krakenuniq --version      # 1.0.4
jellyfish --version       # 1.1.x (needed by fillet build-kraken-db)
samtools --version
kraken2 --version         # only if you installed the optional Kraken2
```

To check the whole chain without any database, run the toy example in [`examples/synthetic/`](../examples/synthetic/README.md)
(commands in [GETTING_STARTED.md](GETTING_STARTED.md), "Your first ten minutes"), then `fillet gui demo_out/fillet.fillet`.

If any tool prints "command not found", ensure the conda environment is activated:

```bash
conda activate fillet
which fastp  # should point into your conda env
```

### Check your setup

Two checks look at the whole setup for you, so you do not have to run each tool by hand:

- **In the launch wizard**, the Welcome page lists every tool Fillet needs under "Detected on this computer" (found or not
  found, and what to do if it is missing). **Check tools again** looks again and **Show versions** asks each tool for its
  version. A missing tool does not stop you preparing a run on one computer and running it on another. The Review page
  repeats the checks for the run you are setting up.
- **On the command line**, `fillet run --profile my_run.fillet_run.toml --check` runs the same checks on a saved wizard
  profile without opening a window. It exits with 0 when there are no errors and 1 when there are. Add `--tiers
  cheap,medium,heavy` to choose which checks run (the heavy checks call `blastdbcmd` and probe tool versions). To see the
  versions of everything Fillet uses, run `fillet versions`.

---

## Troubleshooting

### The NT BLAST database is not found

A run that needs NT (building the reference database, `fillet build-kraken-db`) stops asking for `--blast-db-dir`.
Pass the folder that holds the NT BLAST volumes:

```bash
fillet metagenome --blast-db-dir /data/blast/nt ...
```

Setting `BLASTDB` alone does not tell Fillet where NT is.

### PyQt6 harfbuzz / freetype conflict

Symptom: `fillet gui` or `fillet wizard` fails with `ImportError: libharfbuzz.so.0: undefined symbol: FT_Get_Colorline_Stops`
(or another `libharfbuzz` / `libfreetype` message), common on RHEL/Rocky 9.

Fix (verified): make the environment's libraries come first, then re-activate:

```bash
conda env config vars set LD_LIBRARY_PATH="$CONDA_PREFIX/lib"
conda deactivate
conda activate fillet
```

Until you do, `fillet wizard --text` and every command-line step still work (they do not load Qt).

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
    --screener krakenuniq \
    --kraken-db /data/krakenuniq-nt \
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
| `--blast-db-dir` | NT BLAST database directory (required to build the reference database) |
| `--nodes` / `--names` | NCBI `nodes.dmp` / `names.dmp` paths (alternative: `--taxonomy-tsv` for a single curated TSV) |
| `--em-iterations` | EM refinement iterations (default: 1; 0 = disable/streaming mode, use for files >1 GB) |
| `--min-length` | Minimum read length after trimming (default: 24 bp; 35 bp is a stricter example value, not the default) |
| `--contaminants-file` | (`fillet classify`) TSV of known contaminant taxids to flag |
| `--depth-file` | (`fillet classify`) CSV mapping sample IDs to sequencing depth for RPM normalization |

For batch processing of multiple samples, see `fillet batch --help` and the
[GETTING_STARTED.md](GETTING_STARTED.md) guide.
