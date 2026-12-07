<p align="center">
  <img src="docs/assets/Fillet.png" alt="TackleBox: Fillet — aDNA Metagenomic Browser" width="900"/>
</p>

# TackleBox: Fillet

*(pronounced "fill-eh")*

**RELIC-LCA metagenomics pipeline and interactive browser for ancient environmental DNA**

[![License: AGPL-3.0](https://img.shields.io/badge/License-AGPL--3.0-blue.svg)](LICENSE)
[![Python ≥3.10](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](https://www.python.org)
[![Version](https://img.shields.io/badge/version-1.1.1-orange)](CHANGELOG.md)

Fillet is part of the [TackleBox](https://github.com/tjmurchie/TackleBox) suite of targeted
ancient DNA research tools developed at the [Hakai Institute](https://www.hakai.org/).

Fillet classifies ancient DNA metagenomes accurately. Standard LCA classifiers discard or misclassify reads whose alignment
scores have been lowered by cytosine deamination (the hallmark of ancient DNA) and by gaps in the reference database, and
simply lowering their thresholds floods the results with false positives. Fillet's RELIC-LCA algorithm
(**R**ead **E**vidence-weighted **L**ikelihoods for **I**nferred **C**lassification, combined with lowest-common-ancestor
placement) treats alignment evidence as continuous rather than binary. It keeps damaged authentic reads, and a multi-stage
gating system holds the false positives back. Every call arrives with its evidence: damage, coverage, posterior, blank
control and ecological plausibility, summarised as a tier from T1 (strongest) to T6 (flagged).

At the Hakai Ancient DNA Lab we think of this work as fishing for DNA: pulling a small catch of target DNA out of a sea of
possible "DNA fish". TackleBox is the toolset for that targeted approach, and Fillet is the sashimi chef that carefully
slices up the catch, with built-in confidence thresholds that tell you how much you can trust each call. A full GUI lets you
explore, export, share and reproduce the results.

**Benchmark results (most complex scenario: simulated Yukon bacteria + eukaryotes + ancient damage):**

| Classifier | TAS | TAS-FN | Recall | Divergence |
|---|---|---|---|---|
| **Fillet** | **0.896** | **0.721** | **0.907** | **0.012** |
| MEGAN | 0.697 | 0.119 | 0.782 | 0.085 |
| aMeta-MALT | 0.491 | 0.328 | 0.663 | 0.172 |
| HoLi | −0.140† | −0.352† | 0.361 | 0.500 |
| MALT | −0.275 | −0.234 | 0.268 | 0.543 |
| Kraken2 | −0.286 | −0.282 | 0.257 | 0.543 |

- **Recall**: how much of each read's true lineage was recovered (0 = no shared ancestry with the true taxon; 1 = exact
  species match). Higher is better.
- **Divergence**: how far a call reaches into the *wrong* branch beyond any real shared ancestry (0 = a correct call or a
  conservative ancestor-level call; 1 = a confident, fully wrong-branch call). Lower is better.
- **TAS** (Taxonomic Accuracy Score) = Recall − Divergence, between −1 and +1, over each classifier's own classified reads.
  **TAS-FN** is the same measure over *all* simulated reads, so reads a classifier never calls also count against it.
  Higher is better for both.

† HoLi over-classifies by 2.5× (see the figure below), so its TAS is negative here even though it scores well on easier scenarios.

![Fate of all simulated reads, up+bac+euk+damage scenario](docs/assets/simulated_read_fate_phase14.png)

_Benchmark note: results from gargammel-simulated aDNA datasets, with simulation design and ground-truth taxa derived from
scenarios used in Murchie et al. (2026; Nature Communications, 17, 4868). These are Fillet-specific benchmarks conducted
independently of that study. All six rows (table and figure) are scored the same way (the Taxonomic Accuracy Score). Fillet's
row is a final-gated rerun of the current code._

---

## Features

- **RELIC-LCA**: a probabilistic, EM-refined lowest-common-ancestor classifier that names each read at the deepest rank its
  evidence supports.
- **RefKing reference database**: a kingdom-partitioned subset of NCBI nt (organelles for eukaryotes, complete genomes for
  bacteria), built once per batch and shared by every library in it.
- **Complete pipeline**: paired FASTQ, preprocessing (fastp), KrakenUniq screening, a per-batch RefKing LAST database, whole-read
  LAST alignment and RELIC-LCA classification.
- **Multi-proxy evidence**: damage, reference breadth, posterior, read count, stacking, blank control and ecological
  plausibility feed a classification score (C), an authenticity score (A) and the evidence tier T1 to T6.
- **Interactive Qt GUI**: a MEGAN-like taxonomy tree with badges around each node's rim (evidence tier, your review mark,
  ecological context, read caveats), seven-spoke spider charts, per-read alignment inspection, damage and coverage plots, the
  evidence heatmap with tier symbols, assembly candidates, the read-fate funnel, and export to publication figures or to R
  code for further customisation.
- **Launch wizard**: `fillet wizard` prepares, checks and starts a run step by step with recommended answers.
- **Batch mode**: a metadata sheet in, all samples processed, a `.fltcomp` multi-sample file out, with replicate merging and
  blank-based contamination estimation.
- **Ecological plausibility**: `fillet plausibility` builds a regional taxa prior from GBIF and palaeo databases.
- **Deconvolution, assembly readiness, read fate, bait-panel evaluation**: `fillet deconvolve`, `assembly-candidates`,
  `read-fate` and `bait-eval`.
- **Portable and resumable**: `fillet compress` makes 8 to 12 times smaller archives; interrupted runs resume from the last
  complete chunk; every `.fillet` file records its parameters, and `fillet versions` writes methods-section text.

---

## What you need

Fillet builds its own databases, so a first full setup needs a large Linux server. Browsing results needs only a computer
that runs the GUI.

| Database | How you get it | Size |
|---|---|---|
| NCBI nt (BLAST format) | `fillet download-nt` | about 0.7 to 1.0 TB |
| NCBI taxonomy | `fillet update-taxonomy` (also fetched by `download-nt`) | a few GB at most |
| KrakenUniq screening database | `fillet build-kraken-db` | about 680 to 740 GB |
| RefKing LAST alignment database | built per batch by `fillet batch` | about 450 to 560 GB |

The one table of sizes, RAM and times (about 2.5 to 3 TB of free disk and a 46 to 57 h first run, mostly the one-off database
build) is the [Resources table](docs/INSTALLATION.md#resources).

## Install

```bash
git clone https://github.com/tjmurchie/Fillet.git
cd Fillet
conda config --set channel_priority strict   # one time; environment.yml uses only conda-forge + bioconda
conda env create -f environment.yml      # LAST, BLAST+, fastp, KrakenUniq, Jellyfish, samtools
conda activate fillet
pip install -e ".[gui]"                  # Qt GUI + core (use pip install -e . for the pipeline only)
fillet --version                         # Fillet 1.1.1
```

Requires Python 3.10 or newer (the environment installs 3.11) and a conda-style installer such as
[Miniforge](https://github.com/conda-forge/miniforge) or micromamba. Do not use Anaconda's `defaults` channel. Full details,
the list of programs and which are optional, and the GUI fix for RHEL/Rocky 9 are in [docs/INSTALLATION.md](docs/INSTALLATION.md).

**New in 1.1.1:** the viewer cache is now built by default at export (`[export] gui_cache`, display only; classification is
unchanged), the viewer offers to build it for older files, bottom panels follow a node-click loading policy, the Coverage tab
is redesigned, and an opt-in RefKing locus fix is available (`--refking-locus-fix`, off by default). See
[CHANGELOG.md](CHANGELOG.md).

## Your first ten minutes

Before you download any database, run Fillet on the toy data in [`examples/synthetic/`](examples/synthetic/README.md). It takes
seconds, needs no databases and shows what a result looks like. It is a toy, so the numbers mean nothing biologically.

```bash
fillet classify --input examples/synthetic/sample_A.outfmt6 examples/synthetic/blank_01.outfmt6 --sample-id sample_A blank_01 --query-fasta examples/synthetic/reads.fasta examples/synthetic/reads.fasta --taxonomy-tsv examples/synthetic/taxonomy.tsv --sample-sheet examples/synthetic/samplesheet.tsv --regional-taxa examples/synthetic/regional_taxa.tsv --no-uniqweight --min-direct-reads 1 --min-composite-authenticity 0 --min-composite-authenticity-v2 0 --outdir demo_out
fillet gui demo_out/fillet.fillet
```

The tree shows evidence-tier symbols on the node rims; click one for its spider chart. Then read
[docs/READING_RESULTS.md](docs/READING_RESULTS.md).

## Quick start on real data

Prefer a guided setup. `fillet wizard` (or `fillet wizard --text` in a terminal) explains the databases Fillet needs, helps you
set them up, loads your sample sheet, asks the few decisions that change results most (reference set, damage handling and,
for a batch, one shared database), each with a recommended answer, checks everything (`fillet run --check` runs the same
checks without a window), saves a run profile and a launch script, and can start the run so it survives logout. Follow a run
later with `fillet wizard --monitor`. See [docs/WIZARD.md](docs/WIZARD.md).

Or on the command line, for one sample:

```bash
fillet metagenome \
    --sample-id  MySample \
    --outdir     results/MySample \
    --fastq-r1   MySample_R1.fastq.gz \
    --fastq-r2   MySample_R2.fastq.gz \
    --nodes      /path/to/ncbi_taxonomy/nodes.dmp \
    --names      /path/to/ncbi_taxonomy/names.dmp \
    --kraken-db  /path/to/kraken_db/ \
    --blast-db-dir /path/to/ncbi_nt/ \
    --threads    16

fillet gui results/MySample/Libraries/MySample.fillet
```

And for a batch (the alignment database is built once and shared, which saves days):

```bash
fillet batch \
    --metadata    samples.xlsx \
    --outdir      results/ \
    --nodes       /path/to/nodes.dmp \
    --names       /path/to/names.dmp \
    --kraken-db   /path/to/kraken_db/ \
    --blast-db-dir /path/to/ncbi_nt/ \
    --threads     16

fillet batch-status --outdir results/
fillet gui results/Libraries/Batched-Compare/batch.fltcomp
```

The metadata sheet has the columns `library_id`, `r1_path`, `r2_path`, `platform` and optionally `sample_type` and
`merged_sample`. To add curated reference sequences, pass `--custom-ref-fasta custom_refs.fasta`; each header needs a valid
NCBI taxid in the form `kraken:taxid|TAXID` or `|taxid|TAXID|`.

`--kraken-db` is required unless you supply your own taxid list with `--taxid-file`. Setting up the databases step by step is
in [docs/GETTING_STARTED.md](docs/GETTING_STARTED.md), section 2.

## Reading your results

1. Open `00_README.txt` in the output folder (one screen).
2. The per-taxon answer is `Analyses/<sample>/<sample>.taxon_summary.tsv`; the per-read answer is
   `Analyses/<sample>/<sample>.FINAL_read_classifications.tsv`.
3. Browse with `fillet gui Libraries/<sample>.fillet`.
4. Each taxon carries an evidence tier, T1 (strongly supported) to T6 (flagged), drawn as a symbol. T1 is strong support, not
   a guarantee. A default-on "T1 guard" caps a T1 species at T2 when only genus-level regional evidence exists or a much more
   abundant same-family sister has longer fragments (reason shown as "capped at T2"; tiers only, never the reads; switch it off
   with `c6_t1_guard = false` or the wizard's Advanced page).
5. The badges around each node's rim have four families: evidence tier, your review mark, ecological context and read caveats.
6. [docs/READING_RESULTS.md](docs/READING_RESULTS.md) is the one place that explains the symbols, badges and spider chart;
   [docs/OUTPUT_STRUCTURE.md](docs/OUTPUT_STRUCTURE.md) explains every output file.

## How it works, in brief

1. **Preprocessing** (fastp): adapter trimming, paired-end merging, quality filtering and deduplication.
2. **Screening** (KrakenUniq): nominates the taxa present.
3. **RefKing**: builds a compact, kingdom-aware LAST database from nt for those taxa, filtered for adapter contamination,
   duplicates and reference errors.
4. **Alignment** (LAST): reads are aligned with Fillet's bundled aDNA scoring matrix (`nt_adna.train`, a `last-train` fit on
   ancient reads) over their whole length (`lastal -T 1`; `--no-last-whole-read` restores local alignment), so terminal C-to-T
   damage is measured rather than clipped away. Two alternative matrices ship for experiments (`nt_adna_aggressive.train` and
   `nt_adna_deamination_aware.train`); pass one with `--last-train-file`. With local alignment, a mismatch in the first
   one to three aligned positions cannot be placed, so terminal damage there is often soft-clipped away; under the default
   whole-read alignment this recovery is rarely needed.
5. **RELIC-LCA**: continuous bitscore weighting, a graduated cross-clade penalty, genus-level hit handling, Bayesian descent
   from the root that stops at the deepest supported node, and EM refinement across the sample. `--damage-mode ancient` always
   applies the taxon damage-likelihood weighting, `auto` applies it only to libraries detected as ancient, and `modern`
   disables it; the LAST scoring matrix does not change with this setting.
6. **Authenticity and tiers**: damage, coverage, posterior, reads, blank control, robustness, identity and ecological
   plausibility are combined into C, A, a composite gate and the evidence tier.

The full method, with every parameter and a worked example for each stage, is in [FILLET_MANUAL.md](FILLET_MANUAL.md) sections 4
to 9.

---

## Command-line reference

`fillet --help` lists every subcommand; `fillet COMMAND -h` documents the options of one. By role:

```
# Guided setup and local database registry
fillet wizard                Open the launch wizard (window; --text for a terminal version; --monitor follows a run; --resume reopens)
fillet run                   Check (--check), print (--print-command), write (--emit) or run saved wizard profiles (.fillet_run.toml)
fillet db                    List, register, forget or scan the local database registry

# Primary pipeline
fillet metagenome            Full pipeline for one sample: FASTQ, screen, build DB, align, classify
fillet batch                 The full pipeline for every sample in a metadata spreadsheet, with one shared database
fillet batch-metagenome      The pipeline for several samples, parallel across samples
fillet batch-status          Show progress of a running or finished batch
fillet workflow              Restartable BLAST/LAST alignment on FASTA, immediately classified
fillet classify              Classify existing MAF or tabular alignments
fillet run-align             Restartable BLAST or LAST alignment wrapper with chunks, ETA and resume
fillet run-blast             Restartable BLASTn/megablast wrapper writing Fillet-friendly outfmt6
fillet build-db              Build a targeted LAST database for a set of taxids
fillet init                  Create a runnable skeleton directory with config and sample sheets

# Viewing, reporting and post-classification tools
fillet gui                   Open the interactive Qt desktop viewer
fillet view                  Build the standalone HTML viewer from Fillet output TSVs
fillet serve-viewer          Serve a .fillet viewer locally in your browser
fillet plot                  Stratigraphic and comparative plots; --type evidence-heatmap draws taxa x samples with tier symbols
fillet supplementary-report  Write a publication-ready per-taxon evidence table
fillet auth-overview         Write the authenticity overview PDF for an existing .fillet file
fillet add-gui-cache         Precompute GUI caches into a <file>.guicache sidecar
fillet fetch-annotations     Pre-fetch GenBank gene annotations for the references a .fillet shows
fillet make-readme           (Re)generate 00_README.txt and the run index files
fillet read-fate             Report what happened to every read through the pipeline
fillet assembly-candidates   Identify organisms with enough coverage for genome assembly
fillet deconvolve            Re-analyse ambiguous clades with a targeted mini reference database
fillet export-unassigned     Export unclassified reads as TSV from a .fillet file
fillet score-simulation      Grade a run's calls against simulation ground truth
fillet bait-eval             Evaluate a FlyForge bait panel's on/off-target specificity
fillet bait-eval-rescore     Recompute bait-eval lineage severity without re-alignment
fillet plausibility          Build an ecological plausibility table from GBIF and palaeo databases
fillet merge                 Merge .fillet databases into a .fltcomp comparison file
fillet migrate-output        Migrate an output folder from Fillet 0.8 or earlier to the current layout
fillet compress              Compress a .fillet or .fltcomp file for sharing
fillet decompress            Decompress a .fillet.zip or .fillet.zst archive
fillet versions              Print software versions for methods sections

# Database and taxonomy setup
fillet download-nt           Download or update the NCBI nt BLAST database (also fetches taxonomy)
fillet update-taxonomy       Download NCBI's taxdump and extract nodes.dmp and names.dmp
fillet build-nt-index        Build nt_accession_index.tsv.gz for a BLAST database directory
fillet check-db              Verify BLAST database accession integrity (detects corrupted nt volumes)
fillet build-kraken-db       Build a KrakenUniq screening database from an nt BLAST database
fillet build-palaeo-db       (Re)build Fillet's bundled offline Quaternary palaeo-database
```

Every option, with its default and the reason for it, is in [docs/OPTIONS_REFERENCE.md](docs/OPTIONS_REFERENCE.md).

---

## Documentation map

| Read this | For |
|---|---|
| [docs/INSTALLATION.md](docs/INSTALLATION.md) | Install paths, external tools, GUI on servers, the Resources table |
| [docs/GETTING_STARTED.md](docs/GETTING_STARTED.md) | Databases, a single sample, a batch, monitoring, the GUI, plots |
| [docs/WIZARD.md](docs/WIZARD.md) | The launch wizard page by page, run profiles, monitoring |
| [docs/READING_RESULTS.md](docs/READING_RESULTS.md) | Tier symbols, badges, the spider chart, what T1 does and does not mean |
| [docs/OUTPUT_STRUCTURE.md](docs/OUTPUT_STRUCTURE.md) | What is in the output folder |
| [FILLET_MANUAL.md](FILLET_MANUAL.md) | The full technical reference |
| [docs/OPTIONS_REFERENCE.md](docs/OPTIONS_REFERENCE.md) | Every option, generated from the program |
| [CHANGELOG.md](CHANGELOG.md) | Release history |
| [CONTRIBUTING.md](CONTRIBUTING.md) and [docs/DESIGN.md](docs/DESIGN.md) | For developers |

## Citation

If you use Fillet, please cite the software while the paper is in preparation:

> Murchie TJ et al. Fillet v1.1.1. https://github.com/tjmurchie/Fillet

## License

AGPL-3.0-or-later. See [LICENSE](LICENSE).

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Bug reports and feature requests are welcome as GitHub issues.
