# Fillet Tutorial: Ancient DNA Metagenomics from FASTQ to Interactive Browser

> **Note (v0.9.0)**: This tutorial was written for v0.7.0-alpha and references the old
> `.viewer.sqlite` output format and directory layout. For v0.9 users, please use
> [GETTING_STARTED.md](GETTING_STARTED.md) instead — it covers the full v0.9 feature set
> with current flag names, the `.fillet` file format, and all new post-classification tools.
> This file is retained for historical reference.

This tutorial walks through a complete Fillet run on paired-end aDNA FASTQ files.
You will classify an environmental sample, inspect the results in the GUI, and understand
the key output files.

**Prerequisites**: Fillet installed, NCBI NT BLAST+ DB and taxonomy, KrakenUniq DB available.
See [INSTALLATION.md](INSTALLATION.md) if you haven't set these up yet.

---

## 1. Input preparation

Fillet works with:
- Paired-end FASTQ (gzipped or plain): `--fastq-r1` + `--fastq-r2`
- Pre-merged/preprocessed FASTA: `--query`
- BAM: `--bam`

For this tutorial we use paired-end NextSeq reads from a sediment core:

```
/data/MySample_R1.fastq.gz
/data/MySample_R2.fastq.gz
```

---

## 2. Run the full pipeline

```bash
fillet metagenome \
    --sample-id   MySample \
    --outdir      results/MySample \
    --fastq-r1    /data/MySample_R1.fastq.gz \
    --fastq-r2    /data/MySample_R2.fastq.gz \
    --nodes       /path/to/ncbi_taxonomy/nodes.dmp \
    --names       /path/to/ncbi_taxonomy/names.dmp \
    --kraken-db   /path/to/kraken_db/ \
    --blast-db-dir /path/to/ncbi_nt/ \
    --nt-index    /path/to/ncbi_nt/nt_accession_index.tsv.gz \
    --ref-mode    organelles-nuclear \
    --mode        mixed \
    --damage-mode ancient \
    --last-m      1000 \
    --last-min-score 150 \
    --threads     16 \
    --yes
```

**Key choices explained:**

| Option | Value | Why |
|---|---|---|
| `--ref-mode organelles-nuclear` | Use complete genomes for bacteria; organelles for eukaryotes | Best accuracy for mixed ancient community |
| `--mode mixed` | Mixed bacteria + eukaryote parameter set | Most aDNA environmental samples contain both |
| `--damage-mode ancient` | aDNA-trained LAST substitution matrix | Ancient reads have C→T deamination |
| `--last-m 1000` | Max seed matches per position | Required for organelle-only DB scenarios; safe for full NT |
| `--last-min-score 150` | Minimum alignment score | Reduces spurious short matches in ancient samples |
| `--threads 16` | Parallelism | Use as many as available; DB build + LAST are both multi-threaded |

Expected runtime on a 16-thread server with NFS databases:
- Preprocessing: 2–10 min (depends on read count)
- KrakenUniq screening: 10–60 min (depends on DB size and read count)
- Subset DB build: 30 min – 3 hr (depends on number of taxa screened)
- LAST alignment: 30 min – 8 hr (depends on read count and DB size)
- RELIC-LCA classification: 10–60 min

The pipeline resumes from the last completed stage if interrupted. Re-run the same command.

---

## 3. Monitor progress

```bash
# Watch the pipeline log live
tail -f results/MySample/pipeline.log

# Check stage status
fillet batch-status results/
```

---

## 4. Key output files

After the run completes, the output directory contains:

```
results/MySample/
├── MySample.taxon_summary.tsv    ← main classification results
├── MySample.read_assignments.tsv ← per-read detail
├── MySample.viewer.sqlite        ← GUI database
├── MySample.viewer.html          ← standalone web viewer (small datasets)
├── pipeline.log                  ← full run log
├── pipeline_runtime.json         ← stage timing
├── preprocessing/                ← fastp stats, trimmed FASTA
├── screening/                    ← KrakenUniq report
└── subset_last_db/               ← built LAST DB (reusable within batch)
```

### Taxon summary (`MySample.taxon_summary.tsv`)

Key columns:

| Column | Description |
|---|---|
| `taxon_name` | NCBI taxonomy name |
| `taxid` | NCBI taxonomy ID |
| `rank` | Taxonomic rank |
| `direct_reads` | Reads assigned directly to this taxon |
| `cumulative_reads` | Reads at this taxon + all descendants |
| `weighted_reads` | EM-refined read count (fractional) |
| `mean_damage_score` | Mean C→T + G→A terminal damage fraction |
| `best_reference_breadth` | Fraction of best reference covered by reads |
| `mean_posterior` | Mean RELIC-LCA posterior probability |
| `blank_fraction` | Reads in negative controls / (sample + control reads) |
| `composite_authenticity` | Combined authenticity score (0–1) |
| `quality_flags` | Pipe-separated flags (e.g. `low_reads|stacking`) |
| `rpm` | Reads per million classified |

### Reviewing results

```bash
# Top 20 taxa by weighted reads
sort -t$'\t' -k9 -rn MySample.taxon_summary.tsv | head -21

# High-authenticity taxa
awk -F'\t' '$NF >= 0.5' MySample.taxon_summary.tsv | sort -t$'\t' -k9 -rn
```

---

## 5. Open the interactive GUI

```bash
fillet gui results/MySample/MySample.viewer.sqlite
```

**Navigation tips:**

1. **Tree panel** (left): click any node to select it. Radius = read count (toggle sqrt/linear/log in toolbar). Pie chart colours = samples in merged DB.
2. **Top taxa** (right): ranked by reads/RPM/abundance. Click a row to jump to that node in the tree.
3. **Spider chart** (bottom right): 7 spokes show the selected taxon's authenticity evidence. All spokes near maximum = strong evidence; a lopsided chart warrants scrutiny.
4. **Damage panel**: C→T 5′ and G→A 3′ frequency plots. An ancient signal should show elevated C→T at position 1–4 from the 5′ end.
5. **Alignment inspector**: right-click any node → "Inspect reads" to see per-read alignments.
6. **Unclassified branch**: expand `__unclassified__` at the bottom of the tree to see why reads were not classified (`__no_hits__` = nothing in DB matched; `__lca_broad__` = pulled up to root level due to ambiguous evidence; etc.)

---

## 6. Applying authenticity filters

After reviewing results, you can apply a composite authenticity threshold to remove
likely false positives:

```bash
# Re-run classification with filter (no re-alignment needed)
fillet metagenome \
    --sample-id   MySample \
    --outdir      results/MySample \
    --query       results/MySample/preprocessing/MySample.dedup.fasta \
    --from-stage  classify \
    --min-composite-authenticity 0.25 \
    --nodes /path/to/nodes.dmp --names /path/to/names.dmp \
    --yes
```

The threshold 0.25 removes ~537 FP taxa in the validation benchmark at zero true-positive cost.
Adjust based on your sample context: higher = more stringent, fewer FPs.

---

## 7. Batch processing multiple samples

Create a metadata spreadsheet (`samples.xlsx` or TSV) with these columns:

```
sample_id    r1                          r2                          platform  control_type
Sample-A     /data/A_R1.fastq.gz         /data/A_R2.fastq.gz         nextseq
Sample-B     /data/B_R1.fastq.gz         /data/B_R2.fastq.gz         nextseq
NegCtrl-1    /data/neg1_R1.fastq.gz      /data/neg1_R2.fastq.gz      nextseq   extraction_blank
```

Run the batch:

```bash
fillet batch \
    --sample-sheet samples.xlsx \
    --outdir       results/ \
    --nodes        /path/to/nodes.dmp \
    --names        /path/to/names.dmp \
    --kraken-db    /path/to/kraken_db/ \
    --blast-db-dir /path/to/ncbi_nt/ \
    --ref-mode     organelles-nuclear \
    --mode         mixed \
    --damage-mode  ancient \
    --threads      16

# Monitor
fillet batch-status results/

# Open merged viewer (all samples in one DB)
fillet gui results/batch.merged.viewer.sqlite
```

The merged viewer allows cross-sample comparison: taxon tree nodes show per-sample read counts,
and the top taxa table shows which samples contain which taxa.

---

## 8. Using negative controls

If your batch includes negative controls (extraction blanks, PCR blanks, etc.), Fillet
computes per-taxon blank fractions automatically from the `control_type` column in your
sample sheet. Taxa with `blank_fraction > 0.10` receive a `negative_control_overlap` flag
and score lower on the composite authenticity metric. The GUI highlights flagged taxa in
the tree and top taxa table.

---

## 9. Troubleshooting

**"No sequences extracted from BLAST DB"**: The KrakenUniq-screened taxids did not match
any NT sequences. Check that `--blast-db-dir` points to a valid NCBI NT directory with
`.nsi`/`.nsi`/`.nhr`/`.nin` files. Check the KrakenUniq report: if it is empty, increase
read count or lower `--min-kraken-reads`.

**"No MAF file found after alignment"**: LAST produced no output. Common causes: (1) the
LAST DB was too small and no reads aligned above `--last-min-score`; (2) the reads in the
FASTA are too short after trimming. Try lowering `--last-min-score 50`.

**Slow DB build**: `blastdbcmd` extracts sequences from NT sequentially. On NFS, this
dominates runtime. After the first run for a given sample, the subset DB is cached and
reused. For batches with overlapping taxa across samples, DB sharing reduces total cost.

**Very large subset DB (> 30 GB)**: Too many taxa screened by KrakenUniq. Lower
`--min-kraken-reads 10` and `--min-kraken-unique-kmers 50` to reduce the screened taxid set.

---

## 10. Understanding authenticity tiers

The composite authenticity score combines:
- `damage` (C→T 5′ fraction, expected > 0.05 for ancient reads)
- `breadth` (fraction of best reference covered, expected > 0.10 for genuine signal)
- `posterior` (mean RELIC-LCA posterior, expected ≥ 0.75 for confident assignment)
- `blank_term` (penalises blank_fraction > 0.10; requires negative controls in batch)

Score < 0.1: low confidence (stacking artefact or contaminant likely)
Score 0.1–0.3: marginal (worth inspecting read-level evidence)
Score 0.3–0.6: moderate (multiple evidence lines supporting; ecological context important)
Score > 0.6: high confidence (all evidence lines support authentic ancient signal)

These are empirical guidelines, not biological verdicts. Always inspect the spider chart
and damage panel for any taxon you plan to report.

---

## Next steps

- [INSTALLATION.md](INSTALLATION.md) — full dependency setup and environment
- [docs/DESIGN.md](DESIGN.md) — RELIC-LCA algorithm and design decisions in detail
- `fillet metagenome --help` — full option reference
- `fillet gui --help` — GUI options
