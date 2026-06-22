# Fillet Quickstart

> **Note (v0.9.0)**: This quickstart was written for v0.7.0-alpha and references the old
> `.viewer.sqlite` output format and version strings. For v0.9 users, please use
> [GETTING_STARTED.md](GETTING_STARTED.md) instead — it covers installation, batch runs,
> all new CLI subcommands, and the full GUI feature set for the current release.
> This file is retained for historical reference.

## Installation

### Option A — conda environment (recommended)

```bash
# Clone the repository
git clone https://github.com/hakai-institute/fillet.git
cd fillet

# Create and activate a dedicated environment (all tools included)
conda env create -f environment.yml
conda activate fillet

# Install Fillet itself in editable mode
pip install -e '.[xlsx]'

# Verify
fillet --version   # Fillet 0.7.0-alpha
pytest -q          # 84 passed
```

### Option B — pip into an existing environment

```bash
pip install -e '.[dev,xlsx]'
```

Then install external tools separately (required for full pipeline):
```bash
conda install -c bioconda last blast fastp krakenuniq kraken2 samtools
```

### External tools and their roles

| Tool | Version | Role |
|------|---------|------|
| `last` (lastal/lastdb) | ≥1454 | Alignment and DB indexing |
| `blast+` (blastdbcmd) | ≥2.16 | NT sequence extraction for subset DB |
| `fastp` | ≥0.23 | Paired-end merging, adapter trim, dedup |
| `krakenuniq` or `kraken2` | ≥1.0 / ≥2.1 | Fast taxonomic pre-screening |
| `samtools` | ≥1.18 | BAM → FASTA extraction |

All tools must be in `$PATH`. Verify with:
```bash
which lastal lastdb blastdbcmd fastp krakenuniq kraken2 samtools
```

### Databases

| Database | Size | Used for |
|----------|------|----------|
| NCBI NT (BLAST format) | ~300 GB | Subset LAST DB extraction |
| NCBI taxonomy (nodes.dmp + names.dmp) | ~200 MB | Classification |
| KrakenUniq NT DB | ~1.3 TB | Best screening; standard DB (222 GB) usable as alternative |
| Kraken2 standard DB | ~222 GB | Screening alternative |
| Kraken2 PlusPFP DB | ~150 GB | Screening with fungi/protozoa/plant |

Download NCBI taxonomy (or run `fillet update-taxonomy`):
```bash
fillet update-taxonomy --outdir /data/taxonomy
# Downloads to /data/taxonomy/2026-05-16/nodes.dmp and names.dmp
```

### Troubleshooting

- **`blastdbcmd: command not found`**: Add BLAST+ bin to PATH or set `$BLASTDB` to point to your NT database directory.
- **NFS I/O stalls (D-state processes)**: Large databases (kraken2-standard, NT) load slowly over NFS. This is normal — kraken2 may take 10–30 min to load the 222 GB hash table on first run.
- **`fastp: --out1 and --out2 must be different`**: Fixed in Fillet ≥0.6.0; ensure you're on a current version.
- **Qt GUI crashes (harfbuzz/freetype)**: On some Linux systems PyQt6 has harfbuzz conflicts. Install `PyQt5` instead and set `QT_API=pyqt5` in your environment.

---

## Prerequisites summary

- Fillet installed as above
- NCBI taxonomy `nodes.dmp` + `names.dmp` (see `fillet update-taxonomy`)

```bash
fillet --version   # should print: Fillet 0.7.0-alpha
pytest -q          # should show 84 passed
```

---

## 1. Full pipeline from raw FASTQ (recommended starting point)

The single command below handles everything: trim/merge PE reads, deduplicate, screen with KrakenUniq, build a targeted LAST database, align, and classify.

```bash
fillet metagenome \
  --fastq-r1 sample_R1.fastq.gz \
  --fastq-r2 sample_R2.fastq.gz \
  --platform NextSeq1000 \
  --sample-id NHB-7 \
  --outdir results/NHB-7 \
  --kraken-db /data/krakenuniq_nt \
  --blast-db-dir /data/NCBI_NT/nt \
  --nodes /data/taxonomy/nodes.dmp \
  --names /data/taxonomy/names.dmp \
  --threads 32
```

Omit `--kraken-db` / `--blast-db-dir` if you provide `--taxid-file` and `--last-db-prefix` (to skip screening and use an existing LAST database).

If alignment is interrupted, rerun the same command — completed chunks are reused automatically.

---

## 2. Batch from metadata Excel (entire sequencing batch)

```bash
# Generate a template metadata file:
fillet batch --generate-template batch_metadata.xlsx

# Edit batch_metadata.xlsx with your sample info, then run:
fillet batch \
  --metadata batch_metadata.xlsx \
  --outdir /results/batch1 \
  --kraken-db /data/krakenuniq_nt \
  --blast-db-dir /data/NCBI_NT/nt \
  --nodes /data/taxonomy/nodes.dmp \
  --names /data/taxonomy/names.dmp \
  --threads 32 \
  --resume
```

Output layout:
```
/results/batch1/
  batch_progress.json          # status: pending/running/complete/failed per library
  batch_stats.tsv              # live-updated stats for all samples
  batch_stats.xlsx             # same, Excel format
  01_NHB-7-Lib1/               # per-sample outputs
    NHB-7-Lib1.viewer.sqlite
    NHB-7-Lib1.read_assignments.tsv
    ...
  batch.merged.viewer.sqlite   # all samples combined
```

---

## 3. From a pre-processed FASTA (skip Stage 0)

If your reads are already trimmed and deduplicated:

```bash
fillet metagenome \
  --query reads.fasta \
  --sample-id NHB-7 \
  --kraken-db /data/krakenuniq_nt \
  --blast-db-dir /data/NCBI_NT/nt \
  --nodes /data/taxonomy/nodes.dmp \
  --names /data/taxonomy/names.dmp \
  --outdir results/NHB-7 \
  --threads 32
```

---

## 4. Classify from an existing alignment

If you already have a LAST MAF or BLAST tabular file:

```bash
fillet classify \
  --input sample.last.maf \
  --sample-id NHB-7 \
  --query-fasta reads.fasta \
  --nodes /data/taxonomy/nodes.dmp \
  --names /data/taxonomy/names.dmp \
  --em-iterations 1 \
  --outdir fillet_out \
  --prefix NHB-7
```

Fillet auto-detects MAF vs. BLAST format by extension (`.maf` or `.maf.gz`).

---

## 5. Open the viewer

### Qt desktop GUI

```bash
fillet gui sample.viewer.sqlite
fillet gui batch.merged.viewer.sqlite     # merged batch output
```

### Browser-based viewer

```bash
fillet serve-viewer --db sample.viewer.sqlite --port 8765
# Open http://localhost:8765 in a browser
```

The server streams reads on demand from SQLite — handles millions of reads without loading everything into memory.

### Standalone HTML (small datasets only)

```bash
firefox fillet_out/NHB-7.viewer.html
```

---

## 6. Merge viewer databases

```bash
fillet merge \
  sample1.viewer.sqlite sample2.viewer.sqlite \
  --out combined.viewer.sqlite
fillet gui combined.viewer.sqlite
```

---

## 7. Downloading required databases

### NCBI Taxonomy

```bash
mkdir -p /data/taxonomy && cd /data/taxonomy
wget https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip
unzip taxdmp.zip   # extracts nodes.dmp, names.dmp, etc.
```

### NCBI NT BLAST database (for subset DB build)

```bash
# With BLAST+ installed:
update_blastdb.pl --decompress nt
# Or download specific volumes manually; set BLASTDB env var to the directory.
```

### KrakenUniq database

A pre-built database covering full NCBI NT (built December 2020) is available from SciLifeLab:

```
https://doi.org/10.17044/scilifelab.20205504.v2
```

Size: ~2.6 TB. Kraken2 databases (PlusPF, PlusPFP) are available from:

```
https://benlangmead.github.io/aws-indexes/k2.html
```

---

## 8. Key classifier flags

| Flag | Default | Notes |
|---|---|---|
| `--em-iterations 0` | — | Disable EM (stream reads; needed for very large files) |
| `--em-iterations 1` | default | One EM pass (usually sufficient) |
| `--regional-taxa FILE` | — | TSV of taxids known from the region; adds Bayesian prior weight |
| `--sample-sheet FILE` | — | Assigns negative/positive control roles to samples |
| `--root-taxid TAXID` | `1` | Restrict to a taxonomy subtree (e.g. `2759` = Eukaryota) |

---

## 9. Understanding taxon quality flags

| Flag | Meaning |
|---|---|
| `low_read_support` | < 3 cumulative hard reads — likely noise |
| `incongruent_with_dominant` | Different clade from the dominant sample signal — likely false positive |
| `stacked_locus_warning` | > 80% of reads pile on a single reference locus (suspicious) |
| `negative_control_overlap` | Also detected in extraction or library blanks |
| `conflicted_reads_present` | Some reads had competing hits across multiple clades |

A reliable aDNA signal typically has: moderate-to-high read count, `incongruent_with_dominant` absent, low stack concentration (< 0.1), wide reference span, `negative_control_overlap` absent, and (if MAF output was used) damage > 5%.

---

## 10. Rebuild viewer without re-running alignment

If you update Fillet code and want to refresh the viewer from existing TSVs:

```bash
fillet view \
  --nodes nodes.dmp \
  --names names.dmp \
  --assignments PREFIX.read_assignments.tsv \
  --summary     PREFIX.taxon_summary.tsv \
  --out-html    PREFIX.viewer.html \
  --out-sqlite  PREFIX.viewer.sqlite
```
