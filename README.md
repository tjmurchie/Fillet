<p align="center">
  <img src="docs/assets/Fillet.png" alt="TackleBox: Fillet — aDNA Metagenomic Browser" width="900"/>
</p>

# TackleBox: Fillet

*(pronounced "fill-eh")* 🍁

**RELIC-LCA metagenomics pipeline and interactive browser for ancient environmental DNA**

[![License: AGPL-3.0](https://img.shields.io/badge/License-AGPL--3.0-blue.svg)](LICENSE)
[![Python ≥3.10](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](https://www.python.org)
[![Version](https://img.shields.io/badge/version-1.1.3-orange)](CHANGELOG.md)
[![tests](https://github.com/tjmurchie/Fillet/actions/workflows/tests.yml/badge.svg)](https://github.com/tjmurchie/Fillet/actions/workflows/tests.yml)

Fillet is part of the [TackleBox](https://github.com/tjmurchie/TackleBox) suite of targeted
ancient DNA research tools developed at the [Hakai Institute](https://www.hakai.org/).

Fillet's goal is to classify ancient DNA metagenomes accurately. Standard LCA classifiers discard or misclassify reads whose alignment
scores have been lowered by cytosine deamination (the hallmark of ancient DNA), fragmentation, and by gaps in the reference database. 
Lowering those thresholds floods the results with false positives, but keeping them overly strict drops real calls. Fillet's RELIC-LCA algorithm
(**R**ead **E**vidence-weighted **L**ikelihoods for **I**nferred **C**lassification, combined with lowest-common-ancestor
placement) treats alignment evidence as continuous rather than binary. It keeps damaged authentic reads, and a multi-stage
gating system holds the false positives back. Every call arrives with its evidence: damage, coverage, posterior, blank
control and ecological plausibility, summarised as a tier from T1 (strongest) to T6 (flagged).

At the Hakai Ancient DNA Lab we think of targeted ancient DNA research a bit like fishing: pulling a small catch of target DNA out of a sea of
possible "DNA fish". TackleBox is the toolset for that targeted approach, and Fillet is the sashimi chef that carefully
slices up the catch that you got, with built-in confidence thresholds that tell you how much you can trust each call. A full GUI lets you
explore, export, share and reproduce the results.

<p align="center">
  <img src="docs/assets/Fig1_overview.png" alt="Figure 1. Fillet overview: (a) the pipeline from launch wizard and databases through preprocessing, screening, references, alignment, RELIC-LCA classification and evidence to the Fillet browser; (b) RELIC-LCA classifying one read on a schematic taxonomy; (c) a worked example from the New Zealand simulation" width="720"/>
</p>

*Figure 1. Overview of Fillet. **(a)** The pipeline: set-up with the launch wizard and the built-in database tools, then per-batch preprocessing, screening, references, alignment, RELIC-LCA classification and evidence, with the results explored in the Fillet browser. **(b)** RELIC-LCA classifying one read on a schematic taxonomy (illustrative). **(c)** A worked example from the New Zealand simulation.*

## How well does it work?

> **The benchmark is described in the [Fillet preprint (bioRxiv, 2026)](https://www.biorxiv.org/content/10.64898/2026.12.09.771494v1).** The numbers below are the ones in the preprint. If a
> number here ever differs from the preprint, the preprint is right. The full write-up, with tables and every figure, is in
> [docs/BENCHMARK.md](docs/BENCHMARK.md).


Fillet was tested on fourteen simulated ancient metagenomes in which the true source of every read is known (made with
gargammel, with realistic fragment lengths and deamination damage).

- **Most reads get a name, and almost none are on the wrong branch.** Over the fourteen libraries, Fillet classified 85.8% of
  unique reads, 67.6% of them to genus or better, and only 0.19% of its calls sat on a wrong branch of the tree.
- **More of the true lineage is recovered than by the alignment workflows tested.** On the same four libraries, Fillet
  scored a taxonomic accuracy score over all reads (TAS-FN, 0 to 1, higher is better) of 0.825, against 0.707 for megablast
  plus MEGAN and 0.094 for BLASTn plus MEGAN, with a wrong-branch rate of 0.025% against 0.270% for megablast. On six Yukon
  libraries it scored 0.850, against 0.634 for aMeta with KrakenUniq, 0.483 for aMeta with MALT and 0.161 or lower for
  MALT, Eager+Kraken2 and an archived BLASTn run.
- **Sharing one database build keeps the cost down.** In a seven-library Yukon batch Fillet needed about 72 CPU-hours per
  library, against 100 to 1,603 CPU-hours per dataset for BLASTn. A single library that builds its own reference database costs more than
  megablast, so the saving comes from sharing the build.
- **Top-tier calls held up.** Of 1,242 taxon calls, seven were false positives, all sister-genus calls within the correct
  family. In version 1.1.0 none of the 459 taxa in the top evidence tier (T1) is one of them, though the rule that
  achieves this was fitted after the fact on the same libraries.

![Dot plot comparing Fillet with megablast plus MEGAN, BLASTn plus MEGAN and archived pipelines on three measures: accuracy over all reads (TAS-FN), wrong-branch calls as a percentage of classified reads, and percentage of reads classified to genus or better. Fillet sits furthest toward the ideal on the first and third measures and among the lowest on the second.](docs/assets/benchmark/benchmark_comparators.png)

_Fillet compared with the other methods on the same simulated reads. Filled symbols are all reads, open symbols are
non-bacterial reads only. Blocks show the like-for-like set (Patagonia plus three Yukon libraries, 4.55 million read pairs),
the six pooled Yukon libraries (6.9 million read pairs) and Fillet over all fourteen libraries (15.4 million read pairs). The
archived pipelines were run for the Yukon libraries only._

![Four panels of per-read accuracy by method: lineage recall against lineage divergence, share of unique reads classified, mean recall, and wrong taxa among taxa with at least a minimum number of reads. Fillet classifies the largest share of reads; panel d compares the number of wrong taxa at several minimum-read floors.](docs/assets/benchmark/benchmark_accuracy.png)

_Accuracy per unique input read. Fillet is pooled over all fourteen simulated libraries; every other method is shown only
for the libraries on which it was run (four to six). Reads a method leaves unclassified count as zero recall, so a method
cannot look good by discarding hard reads._

![Bar charts of wall time, CPU time and peak memory for Fillet batches, megablast and BLASTn on the same datasets, with the Fillet shared database build shown hatched.](docs/assets/benchmark/benchmark_resources.png)

_Computational cost. Wall time, CPU time and peak memory. Fillet bars are batch totals: solid for the library runs, hatched
for the single database build that the batch shares. The seven-library Yukon batch costs about 10.6 h and 72 CPU-hours per
library, whereas a one-library batch carries the whole build. megablast and BLASTn bars are single finished datasets. Every
method, Fillet and BLAST alike, was capped at 48 threads, so the differences are not due to Fillet using more of the
machine. All times were measured on one shared 128-core server, so they are indicative only._

**Limits of these results.** All numbers come from simulated ancient metagenomes, not real samples, so real data may be
harder. Nine of the fourteen libraries were
used to calibrate the defaults and the evidence-tier thresholds; the head-to-head comparisons use mostly those
calibration libraries, and no comparison on the out-of-sample libraries has been run yet. The comparators were run on
subsets (megablast and BLASTn on four to five libraries, the archived pipelines on six Yukon libraries only), each at one
setting, and the archived pipelines used their own, older or smaller (organelle-only) databases. On the Yukon libraries BLASTn is about as precise as Fillet, but on the four like-for-like libraries its wrong-branch rate (0.310%) is about twelve times Fillet's, and it recovers about a tenth
as much of the true lineage. The T1 guard in version 1.1.0 was fitted after the benchmark, on the same libraries. A blinded
390-species community has not been run yet. Cost is covered in [docs/BENCHMARK.md](docs/BENCHMARK.md#cost): Fillet is not
claimed to be cheaper than megablast or faster than k-mer classifiers.

[Read the full benchmark write-up.](docs/BENCHMARK.md)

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

Fillet builds its own databases, so a first full setup needs a Linux server with a lot of memory and disk. Browsing results
needs only a computer that runs the GUI (about 16 GB of RAM); you do not need the databases to open a `.fillet` file.

| Database | How you get it | Size |
|---|---|---|
| NCBI nt (BLAST format) | `fillet download-nt` | about 0.7 to 1.0 TB |
| NCBI taxonomy | `fillet update-taxonomy` (also fetched by `download-nt`) | a few GB at most |
| KrakenUniq screening database | `fillet build-kraken-db` | about 680 to 740 GB |
| RefKing LAST alignment database | built per batch by `fillet batch` | about 450 to 560 GB |

The one table of sizes, RAM and times (about 2.5 to 3 TB of free disk and a 46 to 57 h first run, mostly the one-off database
build) is the [Resources table](docs/INSTALLATION.md#resources). Our times were measured on one shared 128-core Linux
server with 2 TB of RAM, with every method (Fillet, megablast and BLASTn) capped at 48 threads; they are a guide, not a
requirement.

- **Minimum for the pipeline:** Linux, enough RAM to hold the alignment database (about 0.5 TiB for a regional batch, less for
  a small reference set), about 3 TB of free disk and any number of cores. A 24-core (48-thread) machine works: the parallel
  stages (screening, alignment, classification) take proportionally longer, and the one-off database builds dominate the
  first run.
- **Comfortable:** 64 to 128 cores, 1 to 2 TB of RAM and about 3 TB of fast local disk. Building and reading the databases on
  network storage is much slower.
- **Viewer:** developed on Linux. Native Windows and macOS viewers are planned.

## Quick start: use the launch wizard

The launch wizard is the recommended way to set up a run. It asks for your samples, databases and the few settings that matter,
checks everything, saves a run profile and shows you the exact command before anything starts.

**1. Install** (Python 3.10 or newer; details in [docs/INSTALLATION.md](docs/INSTALLATION.md)):

```bash
git clone https://github.com/tjmurchie/Fillet.git
cd Fillet
conda config --set channel_priority strict   # one time; environment.yml uses only conda-forge + bioconda
conda env create -f environment.yml      # LAST, BLAST+, fastp, KrakenUniq, Jellyfish, samtools
conda activate fillet
pip install -e ".[gui]"                  # core + Qt GUI and wizard (use pip install -e . for the pipeline only)
fillet --version                         # Fillet 1.1.3
```

Requires Python 3.10 or newer (the environment installs 3.11) and a conda-style installer such as
[Miniforge](https://github.com/conda-forge/miniforge) or micromamba. Do not use Anaconda's `defaults` channel. Full details,
the list of programs and which are optional, and the GUI fix for RHEL/Rocky 9 are in [docs/INSTALLATION.md](docs/INSTALLATION.md).

**2. Open the wizard.**

```bash
fillet wizard                            # a window; add --text for a terminal version that needs no GUI packages
```

The steps are listed on the left. You choose what to do (a batch, one sample, reclassify alignments, set up databases or set
up a site), pick your databases (or let the wizard download and build them), load your sample sheet, say how ecological
plausibility is checked, and confirm the few key decisions, each with a recommended answer. The **Review** page lists every
check and every setting that differs from the defaults. **Save and launch** writes a run profile (`<name>.fillet_run.toml`), a
launch script and a README, and shows the exact `fillet` command. Errors block saving. Warnings you can acknowledge.

**3. Run it.** Start the run from the wizard (in a `screen` session, which survives logout, is the recommended choice), or later
from a terminal:

```bash
fillet run --profile my_run.fillet_run.toml --check     # validate the profile without a window
fillet run --profile my_run.fillet_run.toml             # run it
fillet wizard --monitor                                 # follow a run that is going
```

**4. Open the result** in the viewer (a batch writes `Libraries/Batched-Compare/batch.fltcomp`; one sample writes
`Libraries/<sample>.fillet`):

```bash
fillet gui results/Libraries/Batched-Compare/batch.fltcomp
```

The step-by-step tutorial, with what to choose on each wizard page and why, is
[docs/GETTING_STARTED.md](docs/GETTING_STARTED.md). The wizard's own guide is [docs/WIZARD.md](docs/WIZARD.md).

**New in 1.1.2:** the launch wizard has a Simulation step, with ready-made templates, for recording a simulated dataset (taxa,
reference accessions, how it was simulated) and grading it, `--simulation-strict` now also applies when each library is
scored, and the wizard says plainly that its "grade later" option is not a blind benchmark. The Top Taxa table has per-column
width sliders, the Alignment window draws reads in orange with solid blocks when zoomed out and taller reads, the wizard
"Fill this monitor (F11)" button makes it fill just one monitor, and the README and benchmark documentation are refreshed with the preprint's numbers.
Classification output is unchanged. See
[CHANGELOG.md](CHANGELOG.md).

**New in 1.1.1:** the viewer cache is now built by default at export (`[export] gui_cache`, display only; classification is
unchanged), the viewer offers to build it for older files, bottom panels follow a node-click loading policy, the Coverage tab
is redesigned, and an opt-in RefKing locus fix is available (`--refking-locus-fix`, off by default). See
[CHANGELOG.md](CHANGELOG.md).

## Your first ten minutes (no databases needed)

Before you download any database, run Fillet on the toy data in [`examples/synthetic/`](examples/synthetic/README.md). It takes
seconds, needs no databases and shows what a result looks like. It is a toy, so the numbers mean nothing biologically.

```bash
fillet classify --input examples/synthetic/sample_A.outfmt6 examples/synthetic/blank_01.outfmt6 --sample-id sample_A blank_01 --query-fasta examples/synthetic/reads.fasta examples/synthetic/reads.fasta --taxonomy-tsv examples/synthetic/taxonomy.tsv --sample-sheet examples/synthetic/samplesheet.tsv --regional-taxa examples/synthetic/regional_taxa.tsv --no-uniqweight --min-direct-reads 1 --min-composite-authenticity 0 --min-composite-authenticity-v2 0 --outdir demo_out
fillet gui demo_out/fillet.fillet
```

The tree shows evidence-tier symbols on the node rims; click one for its spider chart. Then read
[docs/READING_RESULTS.md](docs/READING_RESULTS.md).

## The same run from the command line

The wizard builds one of these commands for you and shows it on the Review and Save and launch pages. If you prefer to type
it yourself, this is the shape. For one sample:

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
    --threads     16 \
    --yes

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
   with `--no-t1-guard`, `c6_t1_guard = false` or the wizard's Advanced page). A taxon you mark as a contaminant in the viewer
   shows as T6 (your mark; the computed tier is kept).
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
| [docs/GETTING_STARTED.md](docs/GETTING_STARTED.md) | The wizard tutorial first, then the same run on the command line: databases, a sample, a batch, monitoring, the GUI, plots |
| [docs/WIZARD.md](docs/WIZARD.md) | The launch wizard page by page, run profiles, monitoring |
| [docs/READING_RESULTS.md](docs/READING_RESULTS.md) | Tier symbols, badges, the spider chart, what T1 does and does not mean |
| [docs/OUTPUT_STRUCTURE.md](docs/OUTPUT_STRUCTURE.md) | What is in the output folder |
| [FILLET_MANUAL.md](FILLET_MANUAL.md) | The full technical reference |
| [docs/OPTIONS_REFERENCE.md](docs/OPTIONS_REFERENCE.md) | Every option, generated from the program |
| [CHANGELOG.md](CHANGELOG.md) | Release history |
| [CONTRIBUTING.md](CONTRIBUTING.md) and [docs/DESIGN.md](docs/DESIGN.md) | For developers |

## Roadmap

Fillet is under active development. The items below are under evaluation or planned; they have no dates and may change. Release notes are in [CHANGELOG.md](CHANGELOG.md).

**Under evaluation**

- **Optional false-positive rules (off by default):** report exact sister-species ties at the parent rank, roll up weakly supported species calls that sit beside a much better-supported sister, and check for single-locus pile-ups. Early tests on simulated libraries cut false positives substantially at a small cost to true positives; they still need independent validation before they could become defaults.
- **Short-read sensitivity:** re-tuning LAST's alignment-score floor and database masking for very short ancient fragments.
- **Deconvolution-aware calls:** use the read split between sister species, and geographic range, to temper calls (today deconvolution is display-only).
- **RefKing locus fix** (opt-in since 1.1.1): validation on more regions before it could become the default.

**Planned**

- **Multi-sample community analysis** (currently hidden): per-sample evidence rules, tables at a chosen rank, small-sample-aware statistics and an R/vegan export.
- **Faster loading of large results:** shared reads across tabs and accurate progress bars; a choice of where the LAST database is built, with a drive-speed check and optional cleanup.
- **Native Windows and macOS viewers** for browsing `.fillet` results without a Linux connection.
- **A blinded, 390-species benchmark** and more comparison methods.

## Citation

If you use Fillet, please cite the [Fillet preprint (bioRxiv, 2026)](https://www.biorxiv.org/content/10.64898/2026.12.09.771494v1) (doi: [10.64898/2026.12.09.771494](https://doi.org/10.64898/2026.12.09.771494)) and the software version you ran:

> Murchie TJ et al. Fillet v1.1.3. https://github.com/tjmurchie/Fillet

## License

AGPL-3.0-or-later. See [LICENSE](LICENSE).

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Bug reports and feature requests are welcome as GitHub issues.
