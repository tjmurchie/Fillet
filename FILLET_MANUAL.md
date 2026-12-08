# Fillet: A Comprehensive Manual

## RELIC-LCA–Based Classification of Ancient Environmental DNA

**Version:** 1.1.2  
**Authors:** Tyler Murchie et al., Hakai Institute  
**Repository:** https://github.com/tjmurchie/Fillet

---

> *This document is both a learning resource and a technical reference. It is written for a scientifically literate reader — an archaeologist, paleontologist, or environmental scientist — who wants to understand not just how to run Fillet, but why every step exists, what each algorithm is actually doing, and what the output numbers mean. No prior bioinformatics expertise is assumed; all jargon is defined on first use.*

---

## Table of Contents

1. [Introduction: Why Ancient Environmental DNA Is Hard](#1-introduction)
   - 1.1 The Biology of DNA Preservation
   - 1.2 What Makes aDNA Metagenomics Uniquely Difficult
   - 1.3 The Software Landscape Before Fillet
   - 1.4 What Fillet Does Differently
   - 1.5 Design Philosophy

2. [Installation and Quick Start](#2-installation)
   - 2.1 Starting a Run with the Launch Wizard
   - 2.2 Setting Up a Simulation Run

3. [Pipeline Overview](#3-pipeline-overview)

4. [Stage 0 — Read Preprocessing](#4-stage-0--read-preprocessing)
   - 4.1 Adapter Trimming with fastp
   - 4.2 Paired-End Merging
   - 4.3 Quality Filtering
   - 4.4 Deduplication
   - 4.5 Key Parameters

5. [Stage 1 — Taxonomic Screening with KrakenUniq](#5-stage-1--taxonomic-screening-with-krakenuniq)
   - 5.1 What Is a K-mer?
   - 5.2 How KrakenUniq Works
   - 5.3 Why K-mer Screening Is Fast but Imprecise
   - 5.4 Why We Use KrakenUniq as a Pre-filter Only
   - 5.5 Unique K-mer Counts as a Quality Gate
   - 5.6 Key Parameters

6. [Stage 2 — RefKing: Building the Reference Database](#6-stage-2--refking-building-the-reference-database)
   - 6.1 Why Not Align to All of NCBI NT?
   - 6.2 How RefKing Builds the Database
   - 6.3 Per-Kingdom Reference Filtering and Tiering
   - 6.4 The Adapter Contamination Problem (The Carp Example)
   - 6.5 The NUMTs Problem: Nuclear Mitochondrial Pseudogenes
   - 6.6 Chunked Database Architecture
   - 6.7 UniqWeight: The Uniqueness Index
   - 6.8 Reference Database Integrity Validation
   - 6.9 Key Parameters
   - 6.10 The KrakenUniq Screening Database (`fillet build-kraken-db`)
   - 6.11 Build Manifests and Reproducibility
   - 6.12 The Local Database Registry

7. [Stage 3 — Alignment with LAST](#7-stage-3--alignment-with-last)
   - 7.1 What LAST Is and How It Works
   - 7.2 Local vs. Global Alignment: Why Local?
   - 7.3 Bitscore: What It Is and How It Is Calculated
   - 7.4 The Standard Substitution Matrix and Its Flaw for aDNA
   - 7.5 Alternative Scoring Matrices (Not the Default)
   - 7.6 How Deamination Affects a Real Alignment (Worked Example)
   - 7.7 Why We Chose LAST Over BLAST for aDNA Work
   - 7.8 The Chunked Alignment Strategy
   - 7.9 Key Parameters

8. [Stage 4 — RELIC-LCA Classification](#8-stage-4--relic-lca-classification)
   - 8.1 The Problem RELIC Solves
   - 8.2 Step 1: Initial Hit Filtering
   - 8.3 Step 2: The Damage-Adjusted Bitscore
   - 8.4 Step 3: The Graduated Cross-Clade Penalty
   - 8.5 Step 4: Per-Genus Filtering (Genus Soft Cap and Max Hits Per Genus)
   - 8.6 Step 5: Per-Hit Scoring (_base_score)
   - 8.7 Step 6: Bayesian Posterior Probability Calculation
   - 8.8 What Is a Posterior? A Plain-Language Explanation
   - 8.9 Step 7: Expectation-Maximization (EM) Refinement
   - 8.10 Step 8: Lowest Common Ancestor (LCA) Resolution
   - 8.11 Step 9: Coverage and Stacking Metrics
   - 8.12 Step 10: UniqWeight in the Classification Step
   - 8.13 Step 11: Blank/Negative Control Integration
   - 8.14 The Giraffe Example: LCA Pulling at Different Levels
   - 8.15 Post-hoc Soft-Clip Damage Recovery (opt-in)
   - 8.16 Calibrated Defaults for Whole-Read Alignment

9. [Stage 5 — Authenticity Assessment and Tiering](#9-stage-5--authenticity-assessment-and-tiering)
   - 9.1 Why Authenticity Matters Beyond FP/FN Rates
   - 9.2 The Composite Authenticity Score
   - 9.3 The Evidence Tier (T1-T6)
   - 9.4 Fossil Occurrence Support
   - 9.5 Ecological and Palynological Support
   - 9.6 Confidence Tiers (HIGH / MEDIUM / LOW)
   - 9.7 Damage Detection: The "Smile Plot" and What It Measures
   - 9.8 The Estimated Damage Rate

10. [Output Files and Their Interpretation](#10-output-files-and-their-interpretation)
    - 10.1 `taxon_summary.tsv`
    - 10.2 `read_assignments.tsv`
    - 10.3 `fillet_damage.csv`
    - 10.4 The `.fillet` database
    - 10.5 Dark Taxa (`dark_taxids.tsv`)
    - 10.6 Output Directory Layout
    - 10.7 Replicate Merging (`.fltmerge`)
    - 10.8 Multi-Sample Comparison (`.fltcomp`)
    - 10.9 Converting other output layouts

11. [The Fillet Viewer: GUI Reference](#11-the-fillet-viewer-gui-reference)
    - 11.1 Overview and Design Philosophy
    - 11.2 The Taxonomy Tree Panel
    - 11.3 The RELIC Spider Chart
    - 11.4 The Damage Panel
    - 11.5 The Coverage Panel
    - 11.6 The Authentication Panel and Tier Badges
    - 11.7 The Sample Filter and Comparison Mode
    - 11.8 The Inspector: Read-Level Investigation
    - 11.9 The Virtual Unclassified Branch
    - 11.10 Exporting Results
    - 11.11 The Activity Log
 
12. [Multi-Sample and Batch Analysis](#12-multi-sample-and-batch-analysis)
    - 12.1 `fillet merge`
    - 12.2 `fillet batch-metagenome`
    - 12.3 `fillet versions`
    - 12.4 `fillet export-unassigned`
    - 12.5 `fillet migrate-output`
    - 12.6 Shared Database Mode
    - 12.7 Parallel Sample Processing (`--threads-per-sample`)

13. [Post-Classification Tools](#13-post-classification-tools)
    - 13.1 `fillet deconvolve` — Species disambiguation
    - 13.2 `fillet plausibility` — Ecological prior generation
    - 13.3 `fillet assembly-candidates` — Assembly readiness assessment
    - 13.4 `fillet read-fate` — Read fate funnel
        - 13.4.1 Read-fate ledger
    - 13.5 `fillet compress` / `fillet decompress` — Portable archives
    - 13.6 `fillet bait-eval` — Hybridization-capture bait panel evaluation

14. [Complete CLI Parameter Reference](#14-complete-cli-parameter-reference)

15. [Known Limitations and Edge Cases](#15-known-limitations-and-edge-cases)

16. [Glossary](#16-glossary)

17. [References](#17-references)

Appendices: A. Benchmark calibration of the evidence tiers; B. Older tier schemes; C. Benchmark scenarios

---

## 1. Introduction

> **Key terms in one page** (see the [Glossary](#16-glossary) for more).
> **aDNA**: ancient DNA, short and chemically damaged. **Deamination (C-to-T)**: the damage that makes a C read as a T near read ends. **LCA**: lowest common ancestor, the smallest taxonomic group containing all candidate taxa. **RELIC-LCA**: Fillet's evidence-weighted LCA classifier. **Posterior**: the probability that a read belongs to a taxon given its alignments. **Entropy ceiling**: how ambiguous a read's candidates may be at a given rank. **SES / stacking**: reads piled on one spot of a reference instead of spread along it. **Gini**: an evenness measure of read coverage. **RPM**: reads per million. **MAF**: LAST's alignment format. **TAS**: Taxonomic Accuracy Score, a benchmark metric. **C and A**: Fillet's classification-quality and authenticity scores. **Evidence tier (T1 to T6)**: a tally of independent evidence lines.


### 1.1 The Biology of DNA Preservation

When an organism dies, the cellular machinery that normally repairs DNA shuts down, and enzymatic and chemical degradation begins immediately. In most environments DNA is destroyed within days to weeks. In exceptional circumstances — permafrost, cave sediments, waterlogged deposits, cold arid conditions — DNA can persist for thousands to hundreds of thousands of years, becoming what we call **ancient DNA (aDNA)**.

This long-preserved DNA carries two characteristic signatures that distinguish it from modern contamination and from the DNA of organisms that died recently:

**1. Cytosine deamination ("damage").** Over time, cytosine (C) bases in single-stranded overhangs at the ends of DNA fragments spontaneously lose an amino group, converting to uracil (U). When the fragment is copied during library preparation, this uracil is read as thymine (T). The result is a systematic pattern of **C→T substitutions at the 5′ end** of sequencing reads, and (by symmetry on the complementary strand) **G→A substitutions at the 3′ end**. This pattern is not random noise; it is a predictable biochemical signal. The older and more degraded the sample, the stronger this signal. When you plot the C→T rate at each position from the read terminus inward, you get a curve that rises sharply at position 1 and decays toward the background. Because both ends show this pattern and the curve looks like a U-shape or a smile, it is colloquially called the **"smile plot."**

**2. Short fragment lengths.** Ancient DNA is highly fragmented. Most genuine ancient molecules are under 150 base pairs (bp) in length; a typical aDNA library has fragments averaging 50–80 bp. Modern contamination (from living organisms in the lab or environment) tends to have much longer fragment lengths.

These two signatures — deamination damage and short length — are the primary lines of evidence that a sequence is genuinely ancient rather than modern contamination.

### 1.2 What Makes aDNA Metagenomics Uniquely Difficult

Most ancient environmental DNA (aeDNA or **sedaDNA** — sedimentary ancient DNA) studies extract and sequence DNA from sediment, soil, cave drip, or similar bulk environmental samples rather than from the tissue of a single organism. The resulting data are a complex mixture of:

- DNA from hundreds or thousands of organisms (target and non-target)
- Highly degraded, short fragments (avg. 40–80 bp)
- Environmental DNA from modern organisms that colonised the sediment or sampling equipment
- Contamination from the laboratory and reagents (modern)
- Vast quantities of uncharacterised microbial DNA
- Repetitive sequences shared across many lineages (e.g., ribosomal RNA genes, conserved protein-coding regions)
- Sequences from organisms not yet represented in any reference database

The challenge for software is to:

1. Correctly identify which reads came from which organism.
2. Distinguish genuine ancient signal from modern contamination.
3. Handle reads that are too short or damaged to be definitively assigned.
4. Avoid false positives from highly conserved sequences shared by many taxa.
5. Provide meaningful uncertainty estimates rather than a single hard classification.

### 1.3 The Software Landscape Before Fillet

Several tools exist for DNA-based taxonomic classification, each with serious limitations for ancient environmental DNA:

**KRAKEN2 / KrakenUniq** — Fast k-mer–based classifiers. Excellent for microbiome research but were designed for modern, undamaged reads of known length. They cannot accommodate deamination damage, do not provide posterior probabilities, and are prone to false positives from conserved sequences in aDNA contexts.

**MEGAN (MEtaGenome ANalyzer)** — A widely used tool that imports BLAST (or DIAMOND) output and applies a Lowest Common Ancestor (LCA) algorithm to assign reads. MEGAN was a conceptual inspiration for Fillet. Its limitations include: BLAST's standard substitution matrix penalises deamination damage as mismatches, reducing scores for correctly assigned ancient reads; MEGAN's LCA implementation does not use probabilistic posteriors; and it has limited authenticity filtering. In Fillet benchmarks on gargammel-simulated ancient DNA datasets, over four libraries (Patagonia and three Yukon libraries) the BLAST-plus-MEGAN pipelines recovered less of the true lineage than Fillet: the Taxonomic Accuracy Score over all reads (TAS-FN, see the Glossary in Section 16) was 0.825 for Fillet, 0.707 for megablast plus MEGAN and 0.094 for BLASTn plus MEGAN, and the wrong-branch rate was 0.025%, 0.270% and 0.310% of classified reads. These are simulated data and the comparison has limits (subsets of libraries, one setting per comparator, mostly calibration libraries); see `docs/BENCHMARK.md` in the repository for the full results (described in the Fillet preprint, bioRxiv 2026; if a number differs, the preprint is right).

**Heuristic damage-filtering approaches** — Some labs apply simple post-hoc filters (e.g., discard all taxa without a certain damage score). These approaches are coarse and lose genuine signal along with noise.

**MALT (MEGAN Alignment Tool)** — MALT (Herbig et al., 2016) is an ultrafast alignment engine that maps reads directly against large reference databases — including all of NCBI NT — using reduced-alphabet seed hashing for speed, and produces output in MEGAN's native rma6 format for downstream LCA-based taxonomic assignment. It was widely adopted in ancient pathogen studies because it allows a one-step alignment to the full NT database without a pre-filtering stage. The central limitation is memory: loading the entire NT index into RAM for alignment requires well over 1 TB, making full-NT MALT alignment impractical on most research computing infrastructures. For aDNA specifically, MALT applies no damage-aware scoring; deamination mismatches at read termini are penalised identically to any other substitution, suppressing scores for genuine ancient hits in exactly the way described in Section 7.4.

**aMeta** — aMeta (Pochon et al., 2023) addresses MALT's memory problem with a two-stage strategy that was a direct inspiration for Fillet's pipeline architecture: a fast KrakenUniq screening step first identifies candidate taxa, then only those taxa's reference sequences are loaded for MALT alignment. This reduces the working database from >1 TB to a manageable subset. Implemented as a Snakemake workflow, aMeta made high-sensitivity ancient metagenomic profiling practical on standard HPC (High-Performance Computing) nodes. Its current limitations include dependency on MALT's scoring model (no per-alignment damage correction), assignment by LCA vote without Bayesian posterior probabilities or EM refinement, and no interactive GUI for results exploration. It also does not incorporate multi-proxy evidence tiering or blank-control integration.

**Holi** — Holi (Pedersen et al., 2016) is a reference-mapping pipeline explicitly designed for ancient metagenomics shotgun data. It uses Bowtie2 (Langmead & Salzberg, 2012) to competitively align reads against a curated subset of NCBI NT sequences — "competitive" meaning multiple candidate references compete simultaneously, with the read assigned to the best-scoring target. Holi includes post-hoc authenticity assessment based on damage profiles and was one of the earlier tools to formalise the subset-reference approach for aDNA. Its limitations include the absence of probabilistic posteriors and EM refinement, no damage-aware scoring in the alignment step itself (damage is assessed post-hoc but does not influence alignment scores), and substantial RAM requirements for large reference sets.

**metaJAM** — metaJAM (Johnson, Jin, Guinet, Alumbaugh & Martin; Centre for Palaeogenetics, Stockholm University; https://github.com/NathanACO/metaJAM/tree/metaJAM-nf) is a Nextflow-based aDNA metagenomic pipeline developed concurrently with Fillet by a neighbouring group within the ancient DNA community. Like aMeta, it uses a two-stage design: fast Kraken2 k-mer screening (against a GTDB-derived database) narrows the candidate taxon space, then reads are mapped competitively via Bowtie2 against up to ten simultaneous user-specified reference databases. Taxonomic assignment uses ngsLCA (Wang et al., 2022). A distinctive strength of metaJAM is its multi-layer authentication stack: damage is assessed per-taxon by bamdam (de Sanctis et al., 2025), which combines the ngsLCA assignments with terminal damage patterns; an independent MMseqs2 protein-similarity search is then run as a cross-validation step, comparing the nucleotide-based taxon calls against translated-read similarity — a form of orthogonal evidence not available in most other aDNA pipelines; and GENEX (Oskolkov et al., 2025) provides a further aDNA-specific authentication check. Results are summarised in site-organised R plots colour-coded by damage confidence and Krona interactive taxonomy browsers. The pipeline can be re-entered at any intermediate stage, which makes iterative re-analysis straightforward in an HPC Nextflow environment. metaJAM is currently focused on bacterial and archaeal metagenomics via GTDB, with broader microbial coverage planned. The two pipelines make different design tradeoffs: metaJAM's Bowtie2 alignment uses a standard substitution model with damage assessed post-hoc, whereas Fillet integrates damage-aware scoring during the alignment and classification steps; metaJAM assigns reads by LCA vote while Fillet uses Bayesian posterior probabilities and EM refinement; and metaJAM's current scope is primarily prokaryotic while Fillet targets bacteria and eukaryotes in a unified run. Each approach has strengths — metaJAM's protein cross-validation layer in particular provides a type of orthogonal evidence that can increase confidence in taxonomic calls independently of the nucleotide alignment. Running both pipelines on key samples and comparing their outputs is a reasonable validation strategy for publication.

**EUKA** — EUKA (Vogel et al., 2023) takes a fundamentally different approach: instead of aligning reads to a set of linear reference sequences, it builds **pangenome variation graphs** from 5,847 mitochondrial reference genomes spanning 336 tetrapod and arthropod taxonomic groups, then assigns reads by aligning to these graphs using the vg toolkit. The pangenome graph explicitly encodes the sequence variation between closely related species, which means EUKA naturally accommodates polymorphisms and the C→T substitutions of aDNA without a separate scoring matrix. Abundance estimation uses a damage-aware maximum likelihood framework with Markov Chain Monte Carlo (MCMC) sampling, and the tool can confidently assign taxa from as few as 50 aligned reads — exceptionally useful for sparse ancient signal. EUKA's current scope is limited to tetrapod and arthropod mitochondrial DNA; bacteria, fungi, plants, and nuclear DNA are outside its remit. For projects requiring broad taxonomic coverage, EUKA must be run alongside complementary tools.

**Amplicon-based tools (Apscale, OBITools)** — Tools designed for PCR-amplified gene targets (e.g., 12S rDNA, rbcL, COI metabarcoding) require amplicon-specific library preparation and are not applicable to whole-shotgun metagenomics.

**Motus / Metaphlan** — Designed for gut microbiome work with modern, high-quality reads; no aDNA damage handling.

**Key gap:** At the time of Fillet's design, no single tool combined: (1) damage-aware alignment scoring applied in the alignment step itself, not just post-hoc; (2) Bayesian probabilistic read assignment (each read is assigned a probability distribution over candidate taxa rather than a single hard call, explicitly quantifying uncertainty) with Expectation-Maximization (EM) refinement (an iterative algorithm that uses high-confidence assignments to guide ambiguous ones); (3) broad taxonomic scope covering bacteria and eukaryotes in one unified run; (4) multi-proxy evidence tiering that incorporates fossil occurrence records and ecological priors; and (5) an interactive visual browser accessible to non-bioinformaticians. Recent tools like metaJAM make genuine advances on (4) through protein-level cross-validation, and the field is converging toward richer authenticity frameworks. Fillet was designed to address all five of these aspects simultaneously in a single workflow.

### 1.4 What Fillet Does Differently

Fillet is built for ancient environmental DNA: short, damaged reads from mixtures of hundreds of
organisms, against reference databases that are patchy and uneven, where the costliest mistake is
a confident identification that is wrong. Most of its design follows from that.

- **RefKing reference selection.** Instead of aligning against all of NCBI nt, Fillet first screens
  each sample to find the organisms that could be present, then builds a small reference database
  for them, choosing sequences kingdom by kingdom: complete genomes for bacteria, archaea and
  viruses; mitochondrial and chloroplast genomes plus barcode markers for animals, plants, fungi
  and other eukaryotes; never eukaryote nuclear chromosomes. Every candidate sequence is graded by
  quality, capped per taxon and screened for adapter residue, unresolved bases, low complexity and implausible lengths.
- **Damage-aware alignment with LAST.** Reads are aligned with LAST rather than BLAST or a
  short-read mapper, using a scoring matrix in which the C-to-T and G-to-A changes typical of
  ancient DNA cost less than other mismatches, and the aligned sequences are kept so that damage
  can be measured on every read.
- **RELIC-LCA classification.** Fillet's own classifier,
  Read Evidence-weighted Likelihoods for Inferred Classification, turns each read's alignments into posterior probabilities, down-weights hits
  that cross taxonomic clades, climbs the taxonomy only as far as the evidence requires, and
  refines ambiguous reads with an expectation-maximisation pass that uses the sample's confident
  reads as a prior.
- **UniqWeight.** Each alignment is weighted by how unique the matched stretch of reference is, so
  conserved loci shared by many organisms cannot carry an identification on their own.
- **Plausibility priors.** When the coordinates and age of a sample are known, modern occurrence
  records and a bundled fossil and pollen database give each taxon a soft weight for that place and
  time. A taxon is never removed on this evidence alone.
- **Evidence tiers.** Every reported taxon is scored on independent lines of evidence: DNA
  damage, coverage breadth, posterior strength, negative controls, and ecological, pollen and
  fossil support. It receives a tier from 1 (strongly supported) to 5 (present only), and likely
  contaminants get tier 6 (flagged) and are shown with a red X.
- **Defaults that prefer missing a weak signal to reporting a false one.** The shipped scoring
  settings were chosen on simulated libraries with known ground truth, and runs on simulated reads
  can be graded read by read inside Fillet.
- **An interactive viewer** that shows the evidence behind every taxon without any scripting.

Fillet is part of the TackleBox bioinformatics suite: a modular set of tools designed for targeted
ancient environmental DNA research. Fishing is what you do in the lab, baiting and capturing the
fish you are interested in. What you do once you have them is where Fillet comes in, separating
signal from noise to help you make the most of your catch.

### 1.5 Design Philosophy

Fillet has two intended audiences who must both be served:

**Power users and bioinformaticians** need full configurability: custom scoring matrices, per-kingdom filter thresholds, batch automation, scriptable output formats, and integration into Snakemake or other workflow managers.

**Non-bioinformatician collaborators** — archaeologists, palaeontologists, ecologists — need to open a results file and immediately understand whether *Mammuthus primigenius* was really present in a sediment layer, without needing to understand MAF files or bitscore thresholds.

Fillet satisfies both by maintaining a command-line interface (CLI) with sensible defaults and an interactive graphical user interface (GUI) that exposes the same underlying data through an explorable taxonomy tree, visual authenticity summaries, and read-level inspection — the philosophy of Adobe software: deep customisation with great defaults.

Fillet's default thresholds — cross-clade penalty factors, composite authenticity weights, per-kingdom sequence caps, stacking filters, posterior thresholds, EM refinement logic — are empirically grounded rather than theoretically derived: each was calibrated against gargammel-simulated ancient DNA datasets with known ground truth. Users can override any default via the CLI, but should do so with an understanding that departing from the defaults involves trade-offs that may not be immediately obvious; the rationale for each is documented alongside the relevant parameter throughout this manual.

---

## 2. Installation

```bash
# Clone the repository
git clone https://github.com/tjmurchie/Fillet.git
cd Fillet

# One time: strict channel priority; the environment uses only conda-forge and bioconda
# (never Anaconda's "defaults" channel, which has commercial licence terms for larger organisations)
conda config --set channel_priority strict

# Create the environment with every external program, then install Fillet with the GUI
conda env create -f environment.yml
conda activate fillet
pip install -e ".[gui]"

# Verify
fillet --version      # Fillet 1.1.2
fillet versions       # programs found, with versions
```

Python 3.10 or newer is required (3.11 is what `environment.yml` installs). `docs/INSTALLATION.md` has the full guide,
including the GUI fix for RHEL/Rocky 9 and the sizes and times of the databases.

**External tool dependencies** (installed by `environment.yml`; must be on `$PATH`):

| Tool | conda package (channel) | Purpose | Version |
|---|---|---|---|
| `fastp` | `fastp` (bioconda) | Adapter trimming and read merging | ≥ 0.23 |
| `krakenuniq`, `krakenuniq-build` | `krakenuniq` (bioconda) | K-mer screening and screening-database build | 1.0 (1.0.4) |
| `jellyfish` | `kmer-jellyfish` (bioconda) | k-mer counting for `krakenuniq-build` | 1.1.x (not 2.x) |
| `lastdb` / `lastal` / `maf-convert` | `last` (bioconda) | Sequence alignment | 1650 (pinned: benchmarks and bundled matrices) |
| `awk` | `gawk` (conda-forge) | MAF to tab conversion after `lastal` | any |
| `blastdbcmd`, `blastn`, `makeblastdb`, `update_blastdb.pl` | `blast` (bioconda) | NT download and sequence extraction | 2.16 |
| `samtools` | `samtools` (bioconda) | BAM input | ≥ 1.18 |

Optional: `kraken2` (bioconda; only for `--screener kraken2`), `adapterremoval` (alternative trimmer), `sourmash`
(near-duplicate removal in `fillet build-db`), `seqkit` (version report only) and FlyGuide (part of TackleBox; modern GBIF
records for per-sample plausibility).

**Required databases** (each has a dedicated Fillet command that wraps the underlying NCBI/
KrakenUniq tool; section 6.10 and `docs/GETTING_STARTED.md` section 2 describe the full walkthrough):
- NCBI NT BLAST database: `fillet download-nt`
- NCBI taxonomy dump (`nodes.dmp`, `names.dmp`): fetched by `fillet download-nt`, or on its own with `fillet update-taxonomy`
- Fillet NT accession index: built by `fillet download-nt`, or with `fillet build-nt-index --blast-db-dir <dir>`
- KrakenUniq screening database (optional but strongly recommended): `fillet build-kraken-db`, which takes the NT BLAST database, the taxonomy dump and the accession index as explicit inputs

### 2.1 Starting a run with the launch wizard

The launch wizard is a guided alternative to typing a long command. It asks for the samples, the databases and a
few key decisions, checks them, and saves a run profile (`<name>.fillet_run.toml`), a launch script and a short
README. The profile lists only the settings that differ from Fillet's defaults, so it also documents the run.

```bash
fillet wizard                          # window (needs the GUI packages: pip install -e ".[gui]")
fillet wizard my_run.fillet_run.toml   # open a saved profile
fillet wizard --text                   # terminal version, no extra packages
fillet run --profile my_run.fillet_run.toml --check   # validate a profile without the window
fillet wizard --monitor                # follow a run that is already going (progress window; --text for a report)
fillet wizard --resume PATH            # reopen after a handed-off plausibility build, a draft or a profile
```

The pages, in order, are Pre-setup, Welcome, Mode, Databases, Samples, Simulation (only when the samples are marked as a simulated dataset), Map (batch only), Fossil, Plausibility, Key decisions, Advanced,
Compute, Review and Save and launch (the database and site workflows swap in Set up databases or Site). The Key decisions
page asks ten questions (reference scope, screening strictness, damage use, second authenticity score for broad groups,
geography and age, blank controls, library preparation, shared reference database, community type, computer share), each
with a recommended answer; leaving them alone keeps the v1 defaults. The Review page lists every setting that differs
from the defaults and why, and runs readiness checks (missing programs, screening database larger than memory, free
disk). Work is autosaved as drafts and offered for recovery after a crash, and every save also writes a reproducibility
manifest (`<name>.fillet_run.manifest.json`) with versions, database identities and dates, and input file sizes.

In the viewer, **File > New analysis (launch wizard)...** (Ctrl+Shift+N) and the toolbar **Run...** button open the
same wizard; the single-sample run dialog is also still available under **Analysis > Legacy run dialog...**. If the GUI packages are not
installed, `fillet wizard` prints one line that says so and names `fillet wizard --text`. The wizard changes no
classification behaviour: it builds and checks the same `fillet batch`, `fillet metagenome`, `fillet classify`
and database-preparation commands described in this manual. See `docs/WIZARD.md` for the pages, the profile format,
launch methods, monitoring, stopping and resuming, and troubleshooting.

### 2.2 Setting up a simulation run

Fillet can grade a run against a simulation whose true content is known. The launch wizard's Simulation step records such a
simulation so that other people can set up the same kind of run; it does not make reads.

**What to prepare.** (a) Reads whose headers carry the accession of the reference sequence they were cut from. (b) The NT
accession index (`nt_accession_index.tsv.gz`, built in the wizard's Set up databases mode, step 3, or with
`fillet build-nt-index`), unless every taxon has an accession in the table. (c) For each simulated taxon, the reference accession
or accessions it came from.

1. **Make the simulation outside Fillet**, with gargammel (fragSim, deamSim, adptSim and art_illumina) or ART. Keep the read
   headers in the form `<accession>:<strand>:<start>:<end>:<frag>/<mate>`, for example `NC_059785.1:-:10590:10641:51e-2/1`. The
   text before the first colon is the accession of the reference sequence the read was cut from; Fillet takes the true taxon
   of the read from it. Headers of another form carry no truth.
2. **Mark the data as simulated.** On the Samples step tick "This is a simulated dataset with known ground truth" (the box is at
   the top of the page, above the sample sheet, in every workflow). The Simulation step then appears right after Samples; for
   every other run it stays hidden. Ticking the box also shows two optional file boxes, the ground-truth manifest and the
   simulation metadata, each with a Create template button that writes a ready-to-edit file with example rows (the manifest
   template also writes a README), and a Format help button.
   - The **manifest** is a CSV or TSV with a header row and no comment lines: an `accession` column (required) and a `taxid`
     column and/or a species-name column (`spp`; at least one of the two is required). Header names are matched ignoring case;
     `acc`, `seqid`, `species`, `scientific_name`, `ncbi_taxid` and the other aliases of the engine are accepted.
   - The **simulation metadata** is a TSV of `key<TAB>value` lines; `#` comment lines and blank lines are ignored and every key
     is optional. The template lists every key Fillet labels in its report.
   - The Simulation step can build both files from scratch (its table, then Write files), and its template buttons also write
     the design table.
3. **List what was simulated.** On the Simulation step each row is one simulated taxon: its scientific name and NCBI taxid, the
   reference accession or accessions its reads were simulated from (several are separated by a semicolon), and optionally its
   library, group, read pairs, share of the library, whether damage was added, and notes. Type a name to add a taxon with the
   offline taxonomy lookup, paste rows from a spreadsheet, or load a design table or a ground-truth manifest you already have.
   The table is checked as you edit: an unknown taxon, an accession given to two taxa, or proportions that do not add up to
   100 percent are listed under it.
4. **Write the files.** The step writes the ground-truth manifest (`accession,spp,taxid`, one row per accession, exactly what
   `--simulation-ground-truth-manifest` reads) and a design table (every column of the record, tab-separated) into a folder
   you choose, and points the run at the manifest. The table is also kept in the run profile (`[simulation]`) and in drafts.
   With a folder chosen and no errors in the table, going to the next step, or saving the run, writes the files without asking;
   with no folder, the wizard asks. A taxon with no accession stays in the design table but is not in the manifest, so its reads
   can be graded only through the NT accession index.
5. **Choose how to grade** (block 3 of the step). *Grade at the end of the run* is the usual choice: the run grades its calls
   itself. *Grade later (the run is not given the truth)* makes the run WITHOUT any grading option: the run does not read or apply the truth, and the
   truth manifest is not an input of the run. This is not a blind benchmark: it does not hide the truth from someone who looks at the output, because the read
   names carry the accession the read was cut from (`<accession>:<strand>:...`), and they are stored in the run's tables and
   `.fillet` files. The wizard
   then writes the exact `fillet score-simulation` command into a small file next to the manifest (`<run>_grade_later.txt`),
   shows it on the step and on the Review page, and does not run it. After the run, run that command once per library on its
   `.fillet` file; with `--sample` (the command has it) the grades are written into that `.fillet` file. **Grading later is
   approximate and is not comparable with inline grading:** `fillet score-simulation` grades only the raw calls (before the
   final filters), writes no final-gated tables, and cannot use the list of reads dropped as duplicates (the run only writes it
   when it is made with `--simulation`), so recall and TAS differ from the numbers of a run graded at its end and from the
   paper. When reads files are named in block 4, the command also carries `--query-fasta QUERY_FASTA`: replace it, per library,
   with that library's post-dedup file (`<sample>.dedup.fasta`, the reads the run aligned), never with the raw simulator output.
   The step also holds the NT accession index (`--simulation-nt-index`; its status line says whether the file is
   found, with a button to the Databases step), the minimum resolution fraction (`--simulation-min-resolution-fraction`, default
   0.5) and Strict (`--simulation-strict`). Strict stops the run before it starts if the truth manifest has an accession that
   cannot be resolved; when scoring, every output is still written first, the unresolved truth is listed in
   `simulation_unresolved_truth.tsv`, and the run exits with an error at the end. Strict also fails a run whose resolved
   fraction is below the minimum resolution fraction (for example a real library in a simulation batch). The failure is
   kept in the run state, so resuming the run reports it again and exits with an error until the library is scored again. A
   blind run does not receive `--simulation-strict`; Strict then only adds `--strict` to the grade-later command. When a simulation metadata file is set
   (step 7), the grade-later command carries `--simulation-metadata` with it, so the metadata is stored with the grades. A blind
   run with no manifest and no NT index has nothing to grade with later, and the Validation list warns about it.
6. **Check before you run** (block 4). *Check the simulation* resolves every accession, with the same function the run uses
   (the table's own taxids and names, then the NT accession index), and reports the resolved fraction per library and the
   unresolved accessions. It names the NT accession index it used, and only an index the run will use is consulted (an index
   found next to the NT folder but not set for grading is reported, not used). Choose a reads file for a library (FASTQ or FASTA,
   gzip is fine) and it also reads the first 2,000 read names and reports how many carry an accession that is in the table. It
   runs in the background and changes nothing. Result lines start with `OK`, `!` (a warning) or `x` (an error), so they do not
   depend on colour. The page has jump buttons to its five blocks, and block 5 starts closed.
7. **Describe how it was simulated** (block 5, optional). A small form records the simulator (gargammel, ART or another),
   paired or single reads, the read length, the fragment length distribution, the damage model and its rates, the simulated age,
   the coverage or read totals, any bacterial background and notes. Leave a field empty when you do not know it. The step writes
   the form to `<run>_simulation_metadata.tsv` (two columns, key and value; exactly what `--simulation-metadata` reads) next to
   the manifest, with a JSON record of the form and of any pasted command, and points the run at the file. The run stores it
   with its results and shows it in the report; it is a description and never changes a score. The Samples step keeps its own
   file picker; if it already names a file, the file this step writes replaces it, and the step says so. The metadata is for
   the whole run: damage that differs between libraries belongs in the design table of block 1.
   To save typing, paste the `gargammel` or `art_illumina` command that made the reads into the box at the top of the block and
   press *Read the command*. Fillet fills only the fields it is sure about: for gargammel `-n`, `-c`, `-l`, `--minsize`, `--maxsize`,
   `--loc`, `--scale`, `-damage` (four numbers: nick rate, overhang decay, double-strand and single-strand deamination), `-rl`,
   `-ss`, `--seed`, `-se` and `--comp` (kept exactly as given; gargammel takes one or two dashes alike, so `-comp` and `--comp`
   are the same); for art_illumina `-ss`, `-l`, `-f`, `-c`, `-m`, `-s`, `-rs` and `-p`, and their long forms (`--seqSys`,
   `--len`, `--fcov`, `--rcount`, `--mflen`, `--sdev`, `--rndSeed`, `--paired`). ART's `-c` is stored as reads or read pairs
   per reference sequence (not a total), with `-amp` its `-f` is reads per amplicon (not coverage), and the read layout is
   left alone when a fragment size is given without `-p`. The page lists what it
   filled and every flag it did not use, with the reason; it never guesses a value, and a command from another program fills
   nothing. Fields the command does not mention stay as they are.
8. **Open the results.** Errors in the table appear in the wizard's Validation list and stop Save and run like any other
   error. The list also says when the taxon names have not been checked yet (open the Simulation step so the taxonomy loads) and
   when a filled form has not been written to a file. After the run, open a graded library's `.fillet` file in the Fillet viewer, choose the Simulation Summary tab and press
   Explorer to open the Simulation Explorer. A run graded later with `fillet score-simulation` writes
   `<prefix>.simulation_reads.tsv` and `<prefix>.simulation_summary.tsv`; with `--sample` (the command the wizard writes has it)
   it also stores the grades in a plain `.fillet` file, which is what the Explorer reads. A `.fillet` in the zip container only
   gets the tables.

Common errors: a read header with no accession before the first colon (the check reports 0 percent); an accession given to two
taxa (the table stops you); an accession missing from the NT accession index and the manifest (listed as unresolved, and the run
refuses to grade if fewer than the minimum fraction resolve); an index from a different NT snapshot than the one the simulation
was built from (the check reports taxids that disagree).

**A worked example (a New Zealand-like case).** A small moa-era simulation: the focal bird is the little bush moa, plus a kiwi,
a parrot and a conifer, all damaged to look about 600 years old. On the Simulation step the table has four rows. *Anomalopteryx
didiformis*, taxid 8811, accession NC_002779.1, 230000 read pairs, damage on. *Apteryx australis*, taxid 8822, accession
MN356385.1, 4200 read pairs, damage on. *Strigops habroptilus*, taxid 2489341, accession NC_005931.1, 4200 read pairs, damage on.
*Podocarpus totara*, taxid 56901, accession NC_020361.1, 13800 read pairs, damage on. Each accession is the sequence the reads of
that taxon were cut from, so it is also the text before the first colon in their read headers. Press *Check the simulation*:
every accession should resolve. In block 5 paste a command with the settings that were used, for example
`gargammel --loc 3.807 --scale 0.35 --minsize 20 --maxsize 150 -rl 75 -ss HS25 -damage 0.03,0.25,0.01,0.30 -o nz_sim data/`, and press *Read
the command*. The page fills the log-normal location and scale, the shortest and longest fragment (and sets the distribution to
log-normal), the read length, the error profile and the four damage numbers (with the model set to Briggs-Johnson), and lists
`-o nz_sim` as not used. Then add what a command cannot say: simulated age 600, and a note about the bacterial background. Choose
a folder and press *Write files*. The folder now holds `<run>_ground_truth_manifest.csv`, `<run>_simulation_design.tsv` and
`<run>_simulation_metadata.tsv` (with a small `.json` record next to it), and the run is pointed at the manifest and the metadata.
In the report, the metadata appears next to the grades, so a reader can see how the reads were made.

---

## 3. Pipeline Overview

A Fillet run has six stages, numbered 0 to 5. Each writes files that the next stage reads, so a
run can be stopped and resumed, and the later stages can be re-run on their own.

- **Stage 0, Clean up:** adapters are trimmed, read pairs merged, short and low-quality reads
  dropped, exact duplicates collapsed.
- **Stage 1, Screen:** every read is matched by k-mers against a screening database (KrakenUniq)
  to list the taxa that may be present. This list decides what goes into the reference database;
  it is deliberately generous.
- **Stage 2, RefKing:** for those taxa and their close relatives, the most informative sequences
  are selected from NCBI nt, kingdom by kingdom, filtered, and indexed as a small LAST database.
- **Stage 3, Align:** every read is aligned to that database with LAST and a damage-aware scoring
  matrix.
- **Stage 4, Classify:** RELIC-LCA turns each read's alignments into a taxon call with a
  probability, then refines the ambiguous reads.
- **Stage 5, Authenticity:** every called taxon is scored on damage, coverage, stacking, controls
  and plausibility, given an evidence tier, and written to the reports and the viewer file.

For a batch of multiple samples sharing a reference database, the stages and the files each produces are:

```
Stage 0: Preprocessing        (preprocessing.py)
         ↓ trimmed, merged, deduplicated reads
Stage 1: KrakenUniq Screening (krakenutils.py, metagenome.py)
         ↓ list of candidate taxids (~hundreds to thousands)
Stage 2: RefKing Database Build (builddb.py)
         ↓ a LAST-indexed subset of NCBI NT (~tens of GB)
Stage 3: LAST Alignment        (metagenome.py → lastal)
         ↓ MAF alignment file per read
Stage 4: RELIC-LCA Classification (relic_lca.py)
         ↓ taxon summaries, read assignments, damage profiles
Stage 5: Authenticity Tiering  (relic_lca.py: summarize_assignments)
         ↓ Libraries/{prefix}.fillet (GUI-ready SQLite), taxon_summary.tsv
```

Each stage can be run individually from the checkpoint system using `--from-stage`:

```bash
fillet metagenome --from-stage classify ...
```

The `fillet batch-metagenome` command automates all five stages for multiple samples, with optional shared database mode (all samples aligned to one common DB built from the union of all screening hits).

**Pipeline Architecture: Stage → Script Mapping**

| Stage | CLI trigger | Primary script | Key functions |
|-------|------------|----------------|---------------|
| Batch orchestration | `fillet batch` | `batch.py` | `run_batch_pipeline()`, `_build_shared_db()` |
| Single-sample pipeline | `fillet metagenome` | `metagenome.py` | `run_metagenome_pipeline()`, `run_classification_pipeline()` |
| Preprocessing / dedup | internal Stage 0 | `preprocessing.py` | `preprocess_reads()`, `run_fastp()`, `dedup_fasta()` |
| KrakenUniq screening | internal Stage 1 | `krakenutils.py` | `run_krakenuniq()`, `parse_kreport()`, `taxids_from_kreport()` |
| DB construction | `fillet build-db` | `builddb.py` | `build_last_db()`, `expand_taxids_via_taxonomy()` |
| LAST alignment | internal Stage 3 | `align.py` | `run_chunked_alignment()`, `merge_mafs()` |
| RELIC-LCA classification | internal Stage 4 | `relic_lca.py` | `RelicLCA.classify_reads()`, `_walk_tree()`, `_gini_sparse()` |
| Output writing | internal | `report.py`, `viewer_sqlite.py` | `write_summaries()`, `write_viewer_sqlite()` |
| MAF merging (replicates) | auto at batch end | `align.py` | `merge_mafs()` |
| Comparison file | auto at batch end | `viewer_sqlite.py` | `merge_viewer_dbs()` |
| CLI entry points | all commands | `cli.py` | `main()`, `build_parser()`, `cmd_*()` |
| GUI | `fillet gui` | `gui/main_window.py`, `gui/app.py` | `MainWindow`, `main()` |
| Plausibility | `fillet plausibility` | `plausibility.py` | `generate_plausibility()` |
| Deconvolution | `fillet deconvolve` | `deconvolution.py` | `run_deconvolution()` |
| Version tracking | `fillet versions` | `versions.py` | `collect_versions()`, `versions_methods_paragraph()` |

---

## 4. Stage 0 — Read Preprocessing

**Source file:** `src/fillet/preprocessing.py`  
**Key functions:** `preprocess_reads()`, `run_fastp()`, `dedup_fasta()`

Before any classification can happen, the raw sequencing reads must be cleaned: adapters removed, paired ends merged where possible, low-quality reads filtered, and exact duplicates collapsed.

### 4.1 Adapter Trimming with fastp

Illumina sequencing requires small DNA adapters (short synthetic oligonucleotides, ~33–67 bp) to be ligated to both ends of each library fragment before sequencing. These adapters are necessary for the sequencer to capture and amplify the fragment, but they are not part of the original biological DNA. If reads are short enough that the sequencer reads past the end of the DNA fragment into the adapter, the adapter sequence contaminates the read.

For ancient DNA, where genuine fragments are often only 40–80 bp, adapter contamination is extremely common. A read of 150 bp from a genuine 50 bp ancient fragment will contain 100 bp of pure adapter sequence.

Fillet calls **fastp** (Chen et al., 2018) to detect and remove these adapter sequences. fastp also applies:
- **Minimum length filtering** (default: 24 bp; reads shorter than this after trimming are discarded)
- **Quality score filtering** (low-quality bases trimmed from ends)
- **HTML/JSON QC reports** (saved per sample)

For paired-end libraries, fastp is run in **merge mode**: when the two reads of a pair overlap (which happens for short fragments), the overlapping region is used to error-correct both reads and produce a single merged read. This is highly beneficial for aDNA because most genuine ancient fragments are short enough that paired reads do overlap.

**Fillet-specific default:** `--disable_quality_filtering` is set because downstream LAST alignment handles base quality implicitly through bitscore, and aggressive quality trimming of already-short aDNA fragments is counterproductive.

### 4.2 Paired-End Merging

After fastp, the output contains:
- `{sample}.merged.fastq.gz` — pairs that successfully merged (most aDNA reads)
- `{sample}.unmerged_r1.fastq.gz` — R1 reads that did not merge (longer fragments)
- `{sample}.unmerged_r2.fastq.gz` — paired R2s

Fillet concatenates all three into a single FASTA for downstream processing. The merged reads represent the highest-quality ancient signal.

### 4.3 Quality Filtering and FASTA Conversion

The merged FASTQ is converted to FASTA format (no quality scores needed for LAST alignment with a training file), and reads below the minimum length are dropped. Reads containing only N bases are also removed.

### 4.4 Deduplication

PCR amplification during library preparation introduces duplicate reads — exact copies of the same original molecule. These duplicates can inflate read counts, making a taxon appear to have more evidence than it does. Deduplication collapses all reads with identical sequences to a single copy.

**Why deduplication is critical for aDNA:** Because ancient DNA libraries are often prepared from very little input material, PCR duplication rates can be extremely high (50–95% of reads are duplicates). Without deduplication, a highly amplified modern contaminant that slipped in during extraction could appear to have thousands of supporting reads.

Fillet's deduplication (`dedup_fasta()` in `preprocessing.py`) is sequence-exact: identical sequences, regardless of quality scores, are collapsed to one representative. The duplication rate is reported in the preprocessing log.

**After dedup**, the resulting file (`{sample}.dedup.fasta`) is the input to all downstream stages.

### 4.5 Key Parameters for Stage 0

| Parameter | Default | Explanation |
|---|---|---|
| `--min-length` | 24 | Minimum read length after trimming. Short reads provide little taxonomic information and inflate false positive rates. 24 bp is the practical minimum for LAST alignment. |
| `--platform` | none | Sequencing platform (e.g. NextSeq1000, HiSeq2500). 2-colour Illumina platforms (NextSeq/NovaSeq) automatically enable poly-G tail trimming; fastp/AdapterRemoval auto-detect adapters from read overlap. |
| `--preprocess-tool` | `auto` (prefers fastp) | Trimming/merging tool: `auto`, `fastp`, or `AdapterRemoval`. |
| `--threads` | 80% of CPUs (min 4) | Number of CPU threads for fastp. |
| `--query` | none | Provide an already-preprocessed FASTA to skip Stage 0 entirely. |

**Non-standard adapters:** Fillet does not expose a manual adapter-sequence flag — fastp/AdapterRemoval detect adapters from paired-read overlap rather than a fixed sequence. If a non-standard enrichment kit leaves residual adapter contamination that the auto-detection misses, this will reduce alignment scores and introduce reference-independent false positives; the practical workaround is to pre-trim with your own fastp/AdapterRemoval invocation and pass the result via `--query`.

---

## 5. Stage 1 — Taxonomic Screening with KrakenUniq

**Source file:** `src/fillet/krakenutils.py`  
**Key functions:** `run_krakenuniq()`, `parse_krakenuniq_report()`, `filter_krakenuniq_hits()`

### 5.1 What Is a K-mer?

A **k-mer** is simply a substring of length k from a DNA sequence. For example, the sequence `ATGCATGC` contains the following 4-mers (k=4): `ATGC`, `TGCA`, `GCAT`, `CATG`, `ATGC`. K-mers are the fundamental unit of nearly all fast sequence classification tools.

The reason k-mers are so useful computationally is that they can be stored in hash tables — data structures that allow near-instant lookup of whether a specific k-mer has been seen before. You can index an entire genome database as a collection of k-mers in a few hours, then classify a new read in microseconds by hashing its k-mers and looking them up.

The tradeoff: k-mers carry far less information than full sequence alignments. A 31-mer that appears in a whale genome also appears in many other mammalian genomes. K-mer classifiers are excellent at detecting whether a read *might* belong to a broad group; they are much weaker at distinguishing between closely related species.

### 5.2 How KrakenUniq Works

KrakenUniq (Breitwieser et al., 2018) extends the original Kraken classifier (Wood & Salzberg, 2014) with an important additional metric: **unique k-mer counts per taxon.**

The classification process:

1. **Database indexing**: Every k-mer in the database is assigned to the **Lowest Common Ancestor (LCA)** of all reference sequences containing that k-mer. If ATGCATGC appears only in salmon genomes, it maps to *Salmo*. If it appears in both salmon and trout, it maps to their common ancestor *Salmonidae*. If it appears in hundreds of organisms, it maps to root.

2. **Read classification**: For each read, KrakenUniq hashes all k-mers, looks them up in the database, and collects the set of LCA taxids they map to. The taxid with the highest weighted vote wins.

3. **Unique k-mer counting (the KrakenUniq addition)**: KrakenUniq tracks how many *distinct* k-mers map to each taxon across all reads classified to it. A taxon with 50 reads but only 3 unique k-mers is suspicious — those reads all share the same tiny conserved region and likely represent a false positive from a shared sequence element (e.g., a conserved ribosomal RNA). A taxon with 50 reads covering 200 unique k-mers has much stronger evidence.

### 5.3 Why K-mer Screening Is Fast but Imprecise

KrakenUniq can process millions of reads per second on a standard computer. The full NT KrakenUniq database (all of NCBI nucleotide, ~600 GB) can classify 8 million reads in 4–12 hours.

The precision cost: K-mers are short enough that many are shared between distantly related organisms. A 31-mer in the *rbcL* gene (a conserved plant plastid gene) appears in thousands of plant genomes. A read from grass might be assigned to wheat by k-mer voting simply because wheat is better represented in the database. Furthermore, ancient DNA damage (C→T transitions) corrupts k-mers at read termini, causing missed matches and incorrect assignments.

**KrakenUniq should not be used as a final classifier for aDNA.** It is a fast pre-filter: we use it to reduce the search space from all of NCBI NT (~100 million sequences) to a manageable candidate set (~1,000–10,000 taxids) before the far more expensive but precise LAST alignment stage.

### 5.4 Why We Use KrakenUniq as a Pre-filter Only

The key question Fillet asks of the KrakenUniq output is: *which organisms should be in our reference database for LAST alignment?* Not: *which organisms are present in the sample?*

This distinction is critical. We intentionally err on the side of inclusion at this stage. Fillet's default unique k-mer threshold (`--min-kraken-unique-kmers`, 50 unique k-mers) is low enough to capture genuine low-abundance taxa while filtering pure noise. The RELIC-LCA classification step will then scrutinise every alignment and use far more stringent criteria to make final calls.

Missing a genuine taxon at the screening step means it will never enter the database and can never be reported — a **false negative (FN)** that cannot be recovered. In tests on simulated ancient samples, the default screening threshold missed no true taxa.

### 5.5 Unique K-mer Counts as a Quality Gate

The default `--min-kraken-unique-kmers 50` means a taxon must have at least 50 unique k-mers assigned to it across all reads to be included in the RefKing database. This is a soft filter: a genuine organism with genuine signal will almost always exceed 50 unique k-mers. A false positive from background noise — e.g., a few reads that happen to share a common repetitive element with an unrelated organism — will typically have fewer.

In practice, genuine ancient human reads produce more than 10,000 unique k-mers for *Homo sapiens*; genuine bacterial taxa average 200–2,000 unique k-mers; and KrakenUniq noise entries typically appear with <10 unique k-mers.

**`--max-kraken-dup-rate`**: An additional filter that discards taxa where the fraction of duplicate k-mer assignments is too high. A real taxon has reads spread across its genome; a false positive tends to have many reads all carrying the same few k-mers. This filter catches the latter.

### 5.6 Key Parameters for Stage 1

| Parameter | Default | Explanation |
|---|---|---|
| `--min-kraken-unique-kmers` | 50 | Minimum unique k-mers per taxon to include in screening. Lower values capture more borderline taxa but increase DB build time. Increase to 100–200 for clean modern samples; keep at 50 for heavily damaged aDNA where damage reduces k-mer matching. |
| `--min-kraken-reads` | 5 | Minimum total reads for a taxon to be included in screening. |
| `--max-kraken-dup-rate` | no limit (unset) | Maximum k-mer duplication rate (KrakenUniq only). Rejects taxa whose k-mers are highly repetitive — e.g. a value of 20 means each unique k-mer was seen 20+ times on average. |
| `--kraken-db` | (required unless `--taxid-file` given) | Path to the KrakenUniq or Kraken2 database directory. Threads for the screening step come from the shared `--threads` budget. |
| `--screener` | `auto` (prefers KrakenUniq) | Screening tool: `auto`, `krakenuniq`, or `kraken2`. |
| `--taxid-file` | none | Pre-computed taxid list (one per line); skips Kraken screening entirely. |

---

## 6. Stage 2 — RefKing: Building the Reference Database

**Source file:** `src/fillet/builddb.py`  
**Key functions:** `build_subset_db()`, `build_chunked_db()`, `filter_reference_sequences()`, `build_uniqueness_index()`

### 6.1 Why Not Align to All of NCBI NT?

NCBI nt holds well over a hundred million sequences and several terabytes of DNA. Aligning a
sample against all of it is slow (a LAST index of the whole collection runs to more than ten
terabytes in many volumes and takes weeks per dataset), but speed is not the main reason Fillet
does not do it.

nt is a repository, not a curated reference set. It contains records with sequencing adapters still
attached, mislabelled and chimeric sequences, nuclear copies of mitochondrial genes (NUMTs),
unverified and scaffold-level assemblies, and wildly uneven representation: one bacterium can have
more than fifty thousand genomes while a rare fungus has two. Aligned against all of that, short
damaged reads produce confident identifications that are wrong.

The gaps are the other half of the problem, and for nuclear DNA they are huge. Most species have
no nuclear genome in nt at all, and the nuclear genomes that do exist are dominated by long
stretches that are conserved across families and orders. A short read from an unsequenced species
therefore lands, with a good score, on whichever relative happens to have a genome, and the
classifier has no way to know that the true source is missing.

RefKing is Fillet's answer: pare nt down to a usable subset, built per run for the organisms that
screening found, and designed to maximise correct classification rather than raw sensitivity. The
result is typically 5 to 50 GB, fits in memory, and aligns in hours.

The two-step idea, a fast k-mer screen followed by alignment to a small reference set, comes from aMeta (Pochon et al., 2023) and, before it, Holi (Pedersen et al., 2016). Fillet adds damage-aware alignment, per-kingdom reference selection, adapter screening of references, and probabilistic read assignment.

### 6.2 How RefKing Builds the Database

1. **Drop hits that are too broad.** A screening hit above the family rank (an order, class or
   phylum) would pull in a whole branch of the tree, so it is set aside.
2. **Expand to relatives.** Each remaining hit is expanded to every taxon beneath it, so a hit to a
   genus brings in all of that genus's species, and a hit to a family all of its genera.
3. **Grade every available sequence.** For each remaining taxon, every nt accession is sorted into a
   quality tier from its title, accession type and length: complete or near-complete organelle
   genomes first; complete chromosomes and genomes; curated transcripts; barcode markers (COI, 16S,
   18S, 28S, rbcL, matK, ITS, cytochrome b, 12S and others); long anonymous GenBank entries;
   predicted sequences; short entries; and, last, scaffolds, unplaced contigs and unverified records,
   which are never used.
4. **Apply the kingdom's caps.** The taxon's kingdom (bacteria, archaea, animals, plants, fungi,
   other eukaryotes, viruses) is read from the taxonomy, and each kingdom has its own limit per tier
   (section 6.3).
5. **Filter and index.** The selected sequences are extracted from the local nt copy, screened for
   adapter residue, low complexity, unresolved bases and implausible lengths, trimmed to what the
   computer's memory can index, and built into a LAST database. In a batch, one database serves
   every library.

(Developer note: `expand_taxids()`, `filter_seeds_by_rank()`, `extract_sequences_blastdbcmd()`,
`classify_sequence_tier()`, `select_accessions_by_tier()`, `build_last_db()` in `builddb.py`.)

### 6.3 Per-Kingdom Reference Filtering and Tiering

Kingdoms differ in what nt holds for them, so one global rule would be too strict for bacteria and
too loose for fungi. RefKing therefore applies the quality tiers of section 6.2 with caps that are
set per kingdom:

| Kingdom | What is kept per taxon | What is never kept |
|---|---|---|
| Bacteria and archaea | up to 3 complete genomes (each at most 15 Mb), 10 rRNA barcodes, 5 long entries | organelles (none exist) |
| Animals | mitochondrial genomes: 15 fetched, the 8 most different kept (each at most 20 kb); 5 barcodes | nuclear chromosomes; uncategorised long entries |
| Plants | 2 mitochondrial (at most 2 Mb) and 3 chloroplast genomes (at most 200 kb); 5 barcodes | nuclear chromosomes; uncategorised long entries |
| Fungi | 2 mitochondrial genomes (at most 200 kb); 10 barcodes (ITS, LSU); 3 long entries | nuclear chromosomes |
| Other eukaryotes (protists) | 2 organelle genomes; 8 barcodes (18S, 28S, ITS); 3 long entries | nuclear chromosomes |
| Viruses | 3 complete genomes; 5 barcodes; 5 long entries | organelles |

**Why organelles and markers rather than nuclear DNA.** Organelles exist in hundreds to thousands
of copies per cell, so most of the ancient molecules that survive come from them. Their genomes and
the standard barcode genes have been sequenced for a very large share of species, so a sample's
organisms, or their close relatives, are usually represented. Their sequences change fast enough to
tell species apart within a 30 to 60 base read. Nuclear genomes have none of these properties for
this purpose: few species have one, the ones that exist share long conserved stretches across
whole families and orders, and they contain nuclear copies of organelle genes and transposed
plastid genes that create exactly the stacked, single-locus false positives Fillet's authenticity
checks exist to catch. In tests on simulated samples, adding plant nuclear chromosomes found no
additional true taxa and added hundreds of false family-level calls.

**What this means for you.** Fillet identifies organisms; it does not characterise their nuclear
genomes. For a taxon whose organelle references are missing from nt, add your own sequences through
the custom reference option on the Databases page (`--custom-ref-fasta`, section 6.9).

**Reference scope (the `--ref-mode` choice).** The per-kingdom table above is applied to every taxon
whose kingdom Fillet can determine from the taxonomy, whichever reference scope is chosen. The scope
setting only changes what is taken for the rare taxa whose kingdom cannot be determined (those use
the caps of the chosen scope itself), and the options that act on a single kingdom: for example,
`organelles-prokaryotes-no-plant-mito` leaves plant mitochondrial references out. To add nuclear
sequences, supply them as a custom reference.

The subsections below give the exact filtering and tiering rules. They matter if you are working with taxa that are poorly represented in NT, or if you want to include reference sequences that Fillet would normally exclude (e.g., long bacterial contigs).

**Source file:** `src/fillet/builddb.py` — `filter_reference_sequences()`, `get_kingdom_ref_config()`, `_classify_accession_tier()`

#### Sequence Tier Classification

Every extracted NT accession is assigned to one of eight priority tiers (nine counting the two Tier-1 sub-variants below) based on its accession prefix, title keywords, and length. Higher-numbered tiers are lower quality. Fillet prefers to include as many sequences as possible from tier 1 (organelle genomes) and tier 2 (complete chromosomes and genomes) before falling back to lower tiers.

| Tier | Name | Criteria | Min length |
|---|---|---|---|
| 1 | `mito` / `plastid` | Title contains an organelle keyword ("mitochondrion", "chloroplast", "plastid", "plastome") **AND** either the accession is RefSeq (NC\_\*), **or** the title also says the organelle *itself* is complete: "complete genome" anywhere in the title, or the organelle keyword directly adjacent to "complete sequence" (e.g. "mitochondrion, complete sequence", "mitochondrial DNA, complete sequence"). The adjacency requirement matters: a bare "complete sequence" substring also matches a single *gene's* complete sequence within the organelle (e.g. "...mitochondrial gene for tRNA-Cys, complete sequence, clone: X", or "...5S ribosomal RNA gene, complete sequence; chloroplast") — a bare substring match would promote a very large number of gene-level records to this cap-scarce top tier. An organelle keyword alone on a non-NC\_ accession is NOT enough otherwise: a narrower "complete" check is required here than Tier 2's, since "chromosome"/"genomic dna" alone on a non-RefSeq organelle mention are too generic and would promote NUMTs/partial fragments into this tier. | none |
| 1 | `mito_partial` / `plastid_partial` | A non-RefSeq organelle sequence that fails the exact "complete genome"/"complete sequence" check above — usually because the submitter titled it "partial genome" even though it's functionally complete or near-complete (a common, benign GenBank convention: one ambiguous base, or an unresolved control-region repeat count, is enough for a submitter to say "partial"). Promoted to Tier 1 anyway if it clears a length floor calibrated at 80% of the real median length of genuinely "complete genome"-titled sequences of the same organelle type — **≥13,254 bp for mitochondrial, ≥124,409 bp for chloroplast/plastid** — **and** its title does not contain "insertion" or "numt" (excludes NUMT/chimera sequences describing a nuclear chromosome that merely *contains* an organelle-derived insertion; "chromosome" alone is deliberately NOT an exclusion keyword here, since plant mitochondrial genomes are routinely multipartite — several real "chromosomes"/molecules per genome — and excluding on that word would wrongly lose legitimate multipartite mitogenome pieces). Shares Tier 1's organelle/plastid cap budget with the plain `mito`/`plastid` subtype (never a separate, additional budget), but always sorts *after* a true "complete"/RefSeq entry when both exist for the same taxon — a real complete genome is always preferred when one is available. This titling convention affects thousands of mitochondrial and plastid records: a species can have many near-complete mitochondrial genomes in NT that are all titled "partial genome" despite being functionally complete. **Plants get a separate, higher mitochondrial floor (≥290,472 bp)** applied at selection time rather than at this classification step — see the per-kingdom cap table's note below for why. | see thresholds above |
| 2 | `nuclear` | Complete chromosome or complete bacterial/archaeal genome: accession is RefSeq (NC\_\*), RefSeq NZ_CP\_\*, RefSeq-adjacent AC\_\*, plain GenBank CP\_\*/AE\_\* (plain-GenBank complete bacterial genomes), or a modern ENA/EBI/DDBJ chromosome-assembly prefix (OY/OZ/OX/OW/LR/AP/OU/HG/LS/OV/LT), **AND** title contains "chromosome", "complete genome", "complete sequence", or "genomic dna". RefSeqGene excerpts (NG\_\*) also qualify unconditionally by NCBI convention — these and large-insert genomic clones (BAC/PAC/cosmid, typically 80–200 kb+) are real nuclear-locus excerpts, not whole chromosomes, so a taxon relying only on these for Tier 2 is not "complete-genome" quality the way a true chromosome-scale entry is. | none |
| 3 | `mrna` | RefSeq mRNA or non-coding RNA transcript (NM\_*, NR\_*) | none |
| 4 | `barcode` | Any accession with a barcode marker in the title: COI/CO1 (including "cytochrome c oxidase subunit I/1" phrasing and hyphenated "CO-I"/"COX1" forms), 16S rRNA, 18S rRNA, 28S rRNA, rbcL, matK, ITS/ITS1/ITS2 (including hyphenated short forms), cytb, 12S rRNA, ND2, trnL, D-loop, control region | none |
| 5 | `gbl` | Long GenBank accession (AY\*, KF\*, MH\*, etc.) without specific keywords | ≥ 1,000 bp |
| 6 | `pred` | Predicted/model RefSeq sequences (XM\_*, XR\_*) | none |
| 7 | `gbs` | Short GenBank accession | ≥ 300 bp (barcode-tier accessions use a separate, configurable floor — 200 bp by default — applied during post-extraction curation, not at this classification step) |
| 8 | `skip` | **Always excluded**: WGS scaffolds, unlocalized/unplaced scaffolds, "whole genome shotgun sequence", "WGS contig", "unverified" in title | — |

**Scaffold exclusion (tier 8)** is unconditional: these sequences almost always represent assembly artefacts or short contigs that generate spurious alignments, and they are never included regardless of kingdom or mode. This filtering catches keywords including `"unplaced genomic scaffold"`, `"unlocalized scaffold"`, `"whole genome shotgun sequence"`, `"wgs contig"`, and `"unverified"`.

**Why the `mito_partial`/`plastid_partial` tier matters:** Tier 5 ("gbl") is completely closed (`genbank_long_cap = 0`) for animals and plants (see the per-kingdom cap table below), since that tier has no content/gene-identity discriminant at all and would otherwise let junk (BAC-clone inserts, RefSeqGene excerpts) leak in. Without the `mito_partial`/`plastid_partial` tier, a near-complete organelle genome that fails the exact "complete genome" keyword check would fall through to Tier 5 by default and, with Tier 5 closed, have no fallback channel into the database at all — a real, high-quality mitochondrial genome silently and completely excluded purely because of how its submitter worded the title. The `mito_partial`/`plastid_partial` tier exists specifically to close this gap.

#### Per-Kingdom Sequence Caps

After tier classification, Fillet applies **per-taxon, per-tier caps** — the maximum number of accessions from each tier that any single taxon can contribute to the database. These caps exist because database representation is highly unequal: *Escherichia coli* has >50,000 deposited genomes; a rare fungal species may have 2. Without caps, abundant taxa dominate alignment statistics.

The caps are specific to each kingdom and are controlled by a `RefModeConfig` object returned by `get_kingdom_ref_config()` in `builddb.py`. The defaults below reflect the **mixed-metagenomics mode** (`--mode mixed`, `--ref-mode organelles-prokaryotes`):

| Kingdom | Tier 1 organelle cap | Tier 1 plastid cap (plants) | Tier 2 nuclear chrom cap | Tier 4 barcode cap | Tier 5 GenBank long cap | Notes |
|---|---|---|---|---|---|---|
| **Bacteria / Archaea** | 0 (no organelles) | — | 3 | 10 | 5 | Nuclear cap = complete bacterial genomes; `nuclear_chrom_max_length` = 15 Mb (admits bacteria, rejects eukaryote chromosomes) |
| **Animals** | 15 fetched / 8 kept, diversity-selected (`mito`/`mito_partial` share this budget) | — | 0 | 5 | **0** | Animal nuclear chromosomes **excluded** (conserved loci → FPs). `organelle_max_length` = 20,000 bp (rejects NUMTs and chimeras). The GenBank-long cap is closed to 0: Tier 5 has no content/gene-identity discriminant at all and would otherwise let non-organelle junk (RefSeqGene excerpts, BAC-clone inserts) leak into animal builds; a `genbank_long_max_length` = 5 Mb ceiling remains as defense-in-depth even with the cap closed |
| **Plants** | 2 (mt genomes, `mito`/`mito_partial` share this budget) | 3 (cp genomes, `plastid`/`plastid_partial` share this budget) | 0 | 5 | **0** | Plant nuclear chromosomes **excluded**. `organelle_max_length` = 2,000,000 bp; `plastid_max_length` = 200,000 bp (rejects cp chimeras). The GenBank-long cap is closed to 0, for the same reason as animals above. **`mito_partial` gets a plant-specific length floor (≥290,472 bp, `RefModeConfig.mito_partial_min_length`), re-checked at selection time on top of the generic Tier-1 classification floor above** — real plant mitogenomes run 200 kb–2 Mb, 10–100x larger than the ~16.5 kb animal mitochondrion the generic 13,254 bp floor is calibrated from, so without this override a plant fragment representing well under 10% of a real plant mitogenome could pass as "near-complete" purely because it clears the much smaller animal-derived floor. Calibrated the same way as the other three thresholds: 80% of the real median length (363,091 bp, n=2,563) of genuinely genome-level "mitochondrion, complete genome"-titled Viridiplantae NT records (gene/clone-level "complete sequence" titles, e.g. a single tRNA gene, are excluded from that calibration sample) |
| **Fungi** | 2 | — | 0 | 10 | 3 | Primarily ITS/LSU barcode sequences. `organelle_max_length` = 200,000 bp |
| **Protists / Other Eukaryotes** | 2 | — | 0 | 8 | 3 | Primarily 18S/28S rRNA barcodes |
| **Viruses** | 0 | — | 3 | 5 | 5 | Nuclear cap = complete viral genomes |

**Diversity-selected organelle caps (`organelle_diversity_n`):** For animals, the Tier 1 organelle cap is a two-stage process rather than a flat top-N. `organelle_cap=15` sets how many candidate accessions are *fetched* per taxon (sorted by the usual `(tier, is_partial, -priority, -length)` order), but only `organelle_diversity_n=8` of those are actually *kept* in the built database — chosen by `diversify_organelles_per_taxon()`'s greedy MinHash-based selection, which picks the 8 sequences that are most mutually dissimilar rather than simply the 8 longest. Plain top-N-by-length selection discards true-positive accessions when a taxon has many near-identical-length organelle depositions with only minor sequence differences between them: a species with twenty near-identical mitogenome depositions can otherwise lose its best-matching one to a length tie-break. Diversity selection instead maximizes the chance that whichever accessions are kept collectively span the real sequence variation for that taxon, including rarer variants. It is enabled for animals; plants, fungi, and Protists/Other Eukaryotes use flat top-N selection (`organelle_diversity_n=0`, inactive).

**Overriding `organelle_cap`/`organelle_diversity_n` (`--organelle-cap`/`--organelle-diversity-n`):** these two CLI flags let you raise (or lower) the animals fetch-pool/keep-target pair above without editing code, on both `fillet metagenome` and `fillet batch`. The default is `None` for both — leave them unset and every kingdom's caps are exactly the values in the table above (15/8 for animals), no behavior change. The override only ever *raises or lowers an already-active* diversity-selected cap — it does not switch diversity selection on for a kingdom that doesn't already have it (bacteria/archaea/viruses always have `organelle_cap=0`; plants/fungi/Protists use flat top-N by default, so setting these flags has no effect on them unless you've also separately opted into the plant/fungi diversity-test preset). `--organelle-diversity-n` is silently clamped to `--organelle-cap` if you set it larger, mirroring `organelle_diversity_n`'s own existing clamp behavior.

**`--organelle-cap 30 --organelle-diversity-n 10` to `15` is a reasonable increase to try** if you suspect a species of interest is losing reference accessions to length-based tie-breaks (see above); the extra build time is small. It will not help every species, though: some heavily-sequenced species have far more near-identical reference depositions than even a raised cap can span — *Alces alces* (moose), for example, has GenBank mitogenome coverage deep enough that its own true accession can rank 186th of 288 by length, so would need a cap well beyond 30 to reliably survive selection. Raising the cap is a cheap lever for moderately-oversampled species, not a substitute for reference-completeness limits at that scale.

**Note on the Tier-5 closure and the near-complete tier:** since Tier 5 is fully closed for animals/plants, a real organelle genome that gets misclassified out of Tier 1 (e.g. a near-complete mitogenome titled "partial genome") would otherwise have **no fallback channel into the database at all** — this is exactly the gap the `mito_partial`/`plastid_partial` tier above closes. If you're working with a taxon that still seems to be missing an organelle reference you know exists in NT, check its title wording and length against the thresholds in the tier table above before assuming the sequence simply isn't retrievable.

**Why animal nuclear chromosomes are excluded:** Animal nuclear genomes contain thousands of conserved multi-copy regions (pseudogenes, satellite repeats, segmental duplications) that generate stacking false positives identical to NUMTs. Excluding nuclear chromosomes loses almost no true-positive signal because the target loci (mtDNA) are already covered by organellar sequences, and it prevents cascading cross-species false positives.

**Why plant nuclear chromosomes are excluded:** Conserved plastid gene sequences (particularly *rbcL*, *matK*, and intergenic tRNA regions) are embedded in many plant nuclear genomes as transposed copies. Because Fillet's benchmark scenarios confirmed that including plant nuclear chromosomes does not help recover true-positive plant detections but generates hundreds of false-positive plant-family assignments, the cap is set to 0 unconditionally for plants.

**To include nuclear sequences:** the nuclear-chromosome cap is not a command-line option. Use the custom reference FASTA option (`--custom-ref-fasta`) to add specific nuclear sequences you need. Be aware that this will increase both the database size and the false-positive rate substantially.

#### Universal Quality Filters

These filters are applied to all sequences regardless of kingdom, before tier classification:

| Filter | Default value | What it removes |
|---|---|---|
| Max N-content (after terminal-N trim) | 5% (`max_n_fraction = 0.05`) | Sequences with large unresolved regions |
| Adapter terminal screening | Enabled (`check_adapters = True`), 100 bp window, k-mer ≥ 15 bp | References with sequencing adapter residue in first/last 100 bp |
| Max low-complexity fraction | 60% (`max_low_complexity = 0.60`) | Sequences dominated by repeat/homopolymer runs, assessed in 64 bp windows with 4-mer complexity |
| Barcode min length | 200 bp | Sub-gene barcode fragments that cannot provide meaningful alignment context |
| GenBank long min length | 1,000 bp (tier 5) | Short anonymous submissions |
| GenBank short min length | 300 bp (tier 7) | Very short anonymous submissions |
| Animal organelle max length | 20,000 bp | NUMT insertions and chimeric sequences (vertebrate mtDNA is 15–20 kb) |
| Plant mt max length | 2,000,000 bp | Chimeric plant mt assemblies |
| Plant cp max length | 200,000 bp | Chloroplast chimeras (genuine cpDNA is 100–160 kb) |
| Fungal organelle max length | 200,000 bp | Chimeric fungal mt assemblies |
| Bacterial/nuclear max length | 15,000,000 bp | Eukaryote chromosomes erroneously deposited as bacterial sequences |

The low-complexity filter uses a DUST-like algorithm: the sequence is scanned in 64 bp windows with 50% overlap; any window where the 4-mer entropy falls below 0.25 bits is flagged as low-complexity. A sequence where more than 60% of windows are flagged is removed. This catches poly-A tails, microsatellite repeats, and homopolymer-rich regions that generate spurious alignments across many distantly related taxa.

#### RAM-Aware Per-Taxon Global Cap

In addition to the per-kingdom, per-tier caps above, Fillet applies a **global per-taxon sequence cap** (`suggest_max_seqs_per_taxon()` in `builddb.py`) that scales with the available RAM on the system. The goal is to ensure the resulting FASTA file is small enough for `lastdb` to index within the machine's memory budget:

```
Target FASTA size = 40% of available RAM ÷ 9
                    (the factor of 9 accounts for lastdb peak memory during suffix array construction)
Global cap per taxon ≈ target_FASTA_bytes ÷ (avg_seq_len × n_taxids)
```

| Available RAM | Conservative (432,000 BFS-expanded taxids) | Realistic (100,000 taxids with actual NT sequences) |
|---|---|---|
| 128 GB | 9 sequences | 40 sequences |
| 256 GB | 18 sequences | 81 sequences |
| 512 GB | 37 sequences | 162 sequences |
| 1 TB | 75 sequences | 325 sequences |
| 1.5 TB | 113 sequences | 488 sequences |
| 2 TB | 150 sequences | 651 sequences |

The "conservative" column is what `suggest_max_seqs_per_taxon()` actually returns when called before extraction (it only knows the raw BFS-expanded taxid count, most of which turn out to have zero NT sequences); the "realistic" column shows what the cap would be against just the taxids that actually have sequences, typically 20-30% of the expanded count. This cap is applied on top of the per-kingdom, per-tier caps: whichever is lower takes precedence. On a 128 GB node with a 10,000-taxid database, the per-taxon cap may be much more generous than the kingdom default caps above.

**Note that this cap never raises the per-kingdom tier caps** (e.g. `organelle_cap=15` for animals, or the `organelle_diversity_n=8` post-selection keep-count described above) — it can only ever lower them further if it computes to something smaller. At every RAM tier in the table above, the cap is already well over any single kingdom-tier default, so it does not bind for those in practice.

### 6.4 The Adapter Contamination Problem (The Carp Example)

This is one of the more surprising problems in aDNA metagenomics, and Fillet is one of the few tools that explicitly addresses it.

**What happens with carp:** Several *Cyprinus carpio* (common carp) sequences in NCBI NT have Illumina adapter sequences embedded within them — the submitting lab deposited sequences without fully adapter-trimming their reads, and some submissions made it through GenBank curation with residual adapter sequence still present.

When Fillet aligns reads from any library (carp-free or not) against an uncurated reference set, the terminal adapter sequence on some reads matches the adapter-contaminated terminal bases of these carp reference sequences, producing artifactual high-scoring alignments. Left unaddressed, this produces phantom carp detections — moderate read support and high stack concentrations for *Cyprinus carpio* — in samples with zero carp-related biology, even from archaeological sites with no aquatic component at all.

**The mitigation:** `builddb.py`'s `_has_adapter_contamination()` function scans the first and last 100 bp of every reference sequence for k-mers matching a curated list of Illumina adapter sequences (TruSeq, Nextera, and their reverse complements). Any reference with adapter k-mer hits in its terminal region is excluded from the database before indexing.

```python
# builddb.py, ~line 583
def _has_adapter_contamination(seq: str, terminal_bp: int = 100) -> bool:
    """Return True if seq has adapter k-mer hits in the first/last terminal_bp bases."""
    terminal = seq[:terminal_bp].upper() + seq[-terminal_bp:].upper()
    for i in range(len(terminal) - _ADAPTER_KMER_MIN + 1):
        kmer = terminal[i:i + _ADAPTER_KMER_MIN]
        if kmer in _ADAPTER_KMERS:
            return True
    return False
```

This filter removes adapter-contaminated references silently during the build step. The removed sequences are counted in the build log.

**Why 100 bp terminal windows?** Adapter contamination in NT submissions is almost always at read ends — the submitter failed to trim the adapters from their sequencing reads before depositing. It does not appear in the middle of sequences. Scanning only the terminals is faster and more specific.

### 6.5 The NUMTs Problem: Nuclear Mitochondrial Pseudogenes

**What are NUMTs?** Nuclear Mitochondrial DNA segments (NUMTs, pronounced "new-mts") are fragments of mitochondrial DNA that have been copied from the mitochondrion into the nuclear genome during evolution. This is an ongoing and common process: virtually all eukaryotic nuclear genomes contain NUMTs, which can range from a few hundred base pairs to near-complete copies of the entire mitochondrial genome.

**Why NUMTs cause problems in aDNA metagenomics:** When you align an aDNA read to a reference database, the program cannot distinguish between:
(a) A genuine mitochondrial read aligning to a mitochondrial reference
(b) A genuine nuclear read (a NUMT) aligning to the same mitochondrial reference

Both produce identical-looking alignments. However, from a biological interpretation standpoint, they represent very different things.

More dangerously: in a mixed-species sample (say, human sediment DNA plus reindeer DNA), a human NUMT that resembles a reindeer mitochondrial sequence can cause a human-sourced nuclear read to align confidently to a reindeer reference. Without NUMT awareness, this looks like a reindeer detection.

**A concrete sequence-level example:** Consider a 60 bp ancient read from a sediment sample:

```
Query read:     ACTGATCGATCGATCGATCG-TGATCGATCGATCGATCGAT   (ancient, damaged)
Human NUMT:     ACTGATCGATCGATCGATCG-TGATCGATCGATCGATCGAT   (nuclear DNA)
Reindeer mtDNA: ACTGATCGATCGATCGATCG-TGATCGATCGATCGATCGAT   (mitochondrial)
```

In this case the NUMT and the reindeer mitogenome share a conserved block. The read aligns equally well to both. Without additional context — specifically, that reindeer is implausible given the archaeology of the site — this looks like a reindeer detection with high posterior.

**Fillet's mitigation:**

1. **Organelle references only for eukaryotes.** Eukaryote references are organelle genomes and barcode markers. Nuclear NUMTs are typically not in the organellar reference set unless someone deposited them as organellar by mistake.

2. **Nuclear chromosomes are left out of the selection.** The per-kingdom selection excludes animal and plant nuclear chromosomes; the NUMT risk that remains comes from organelle-titled records that are really nuclear insertions, which the length ceilings (20 kb for animal mitochondria) and the title filters reject, and from genuine mitochondrial reads of a related species. A NUMT-derived cross-species hit shows a characteristic signature (Gini coefficient near 0, Stack Excess Score near 0, typically mapping to a single short region). The `mean_windows_per_ref` metric is particularly diagnostic: a genuine mitochondrial alignment covers many distinct 50 bp windows across the reference; a NUMT alignment stacks in one location.

3. **The blank control integration**: Genuine NUMTs from the host organism will appear in negative control libraries (which contain host DNA but not environmental target organisms). Their blank fraction will be high.

4. **Fossil/ecological support filters**: A NUMT cross-species hit to reindeer will not have any ecological or fossil support for reindeer in a temperate urban sediment context, lowering its evidence tier.

### 6.6 Chunked Database Architecture

For samples with large numbers of candidate taxa (thousands of taxids from KrakenUniq), building a single LAST database may exceed available RAM or take too long. Fillet uses a **chunked database architecture** (`build_chunked_db()` in `builddb.py`):

The candidate taxids are divided into **superkingdom chunks** (e.g., one database for Bacteria, one for Eukaryota, one for root-level sequences). Each chunk is built as a separate LAST database, aligned to sequentially, and the resulting MAF (Multiple Alignment Format) files are merged at the end.

Benefits:
- Each per-kingdom database fits comfortably in RAM.
- Alignments against different kingdoms can be queued in parallel on multi-node systems.
- Kingdom-specific parameters (e.g., scoring matrix, minimum score threshold) can be applied per chunk.

The chunk plan is saved to `chunk_plan.json` in the output directory, which allows resumption of interrupted runs without rebuilding the database.

### 6.7 UniqWeight: The Uniqueness Index

Some stretches of reference sequence are unique to one organism; others, such as ribosomal genes,
are nearly identical across many. An alignment to a shared stretch says little about which organism
a read came from. UniqWeight measures, for every 50-base window of every reference in the database,
how many different taxonomic orders share that stretch, and gives each alignment a weight from 1
(found in one order only) down towards 0 (shared across many orders). The weight multiplies the
alignment's score during classification, so a read whose only good matches are conserved loci
cannot drive a confident identification.

The index is built automatically next to the reference database and used automatically; UniqWeight
is on by default and can be switched off on the Advanced page.

A stretch shared by many species of one genus keeps its full weight; the same stretch shared across sixty orders keeps about one sixtieth.

**How UniqWeight is used in classification:** Before scoring, each alignment hit is assigned a `uniqueness_weight` by looking up the reference window covered by the alignment in the uniqueness index. The hit's effective score in the posterior calculation is then multiplied by this weight:

```python
bits_factor = clamp((h.bitscore * h.uniqueness_weight) / max(max_bits, 1.0))
```

#### 6.7.1 Reference: index files and flags

(`_apply_uniqueness_weights()` in `relic_lca.py`; `build_uniqueness_index()` in `builddb.py`.) UniqWeight is enabled by default across `classify`/`metagenome`/`batch`/`batch-metagenome`; pass `--no-uniqweight` to disable it.

`fillet metagenome`/`fillet batch` auto-build the index alongside the LAST DB
at `<last_db_prefix>.uniqueness.db` during the build stage and auto-discover it at classification
time — no flag needed:
```bash
fillet metagenome ...   # UniqWeight builds and engages automatically
```
`fillet classify` never builds a DB itself, so if no index can be resolved (via
`--uniqueness-index` or auto-discovery from `--blast-db-dir`/`--last-db-prefix`), it degrades
gracefully to disabled and prints a note, rather than failing the run. To build or rebuild the
index by hand (it is a standalone script, not part of the CLI), use `tools/build_uniweight_index.py`:
```bash
python tools/build_uniweight_index.py --fasta subset_db.fasta --output uniqueness.db
fillet classify ... --uniqueness-index uniqueness.db
```
The `--uniqueness-index` flag takes this file, not `nt_accession_index.tsv.gz` (built by `fillet build-nt-index`), which is an accession-to-genome-size lookup; Fillet's option validation reports the mistake. Passing `--uniqweight` explicitly with no resolvable index raises a hard error instead of silently degrading.

The index is a compressed lookup table keyed by accession and start position, built by hashing every 50 bp window of every reference sequence.

### 6.8 Reference Database Integrity Validation

#### Why the nt copy is checked

Some distributed nt snapshots contain volumes that return the wrong sequence for a small share of
accessions, with no error. A reference built from such a volume would report the wrong species
with normal-looking alignments, and a multi-hour build and alignment run could finish cleanly on
mislabelled sequences. Fillet therefore checks a sample of accessions in every volume after
download and before each reference build, and stops if any come back wrong. It is also worth
running the check yourself on any newly downloaded or unfamiliar nt snapshot.

#### What Fillet does about it

1. **Per-call accession validation during database construction.** `_fetch_sequences_by_accession()`
   and `build_barcode_index()` (both in `builddb.py`) check that every sequence `blastdbcmd`
   returns actually belongs to one of the accessions that was requested in that batch, rather than
   trusting the result unconditionally. A mismatched or unexpectedly-missing record is logged and
   excluded from the reference database instead of being silently written in as valid reference
   content, and a summary count of any such mismatches is reported at the end of the build.
2. **A standalone diagnostic command, `fillet check-db`.** Two sampling modes:
   - **Flat mode** (default): samples a batch of accessions from the database's own accession
     index, looks each one up, and reports what fraction come back as a genuine mismatch. Requires
     `nt_accession_index.tsv.gz` to already exist alongside the BLAST DB (build it once with
     `fillet build-nt-index --blast-db-dir /path/to/blastdb`, ~2-4 hours on a full NT-sized
     database) — without it, `check-db` reports the check as inconclusive rather than failing,
     since there is nothing to sample accessions from. Tune with `--sample-size` (default 200),
     `--mismatch-threshold` (default 2%), and `--seed` for a reproducible sample.
   - **Per-volume (stratified) mode** (`--per-volume-samples N`): samples N accessions from
     **every** physical volume of the BLAST DB individually, rather than one flat sample across
     the whole database. This is the mode most likely to catch this class of corruption: the defect
     is typically confined to whole volumes rather than spread evenly across every accession, and
     small volumes are easy for a flat sample to miss entirely by chance (flat sampling is
     implicitly accession-count-weighted). Does **not** require `nt_accession_index.tsv.gz`. Costs
     more wall-clock time (roughly proportional to volume count, parallelized across
     `--volume-workers`) — recommend 5-10 samples/volume for a thorough one-off audit of a newly
     deployed snapshot. When `--per-volume-samples` is set, `--sample-size` is ignored.
   ```bash
   # Flat mode (default): --blast-db-dir is the only required flag. Needs
   # nt_accession_index.tsv.gz to already exist alongside it (build one with
   # `fillet build-nt-index` first if it doesn't).
   fillet check-db --blast-db-dir /path/to/blastdb

   # Per-volume (stratified) mode: add --per-volume-samples N to sample N accessions from
   # EVERY volume individually instead of one flat sample. Does NOT need nt_accession_index.tsv.gz.
   # Costs more wall-clock time (roughly proportional to volume count); 5-10/volume is recommended
   # for a thorough one-off audit. When set, --sample-size is ignored.
   fillet check-db --blast-db-dir /path/to/blastdb --per-volume-samples 10
   ```

   Other flags: `--sample-size N` (flat-mode sample size, default 200),
   `--mismatch-threshold X` (flat mode only: fail above this fraction, default 0.02 = 2%;
   per-volume mode is zero-tolerance by design and ignores this flag -- any single mismatch in
   any one sampled volume fails, regardless of the aggregate rate), `--seed N`
   (reproducible sampling), `--accession-index FILE` (override the auto-discovered
   `<blast-db-dir>/nt_accession_index.tsv.gz`, flat mode only), `--volume-workers N`
   (parallelism for per-volume mode, default 80% of CPU count capped at the volume count).
   Use either any time a new database snapshot is deployed, or if classification results look
   suspicious in a way that doesn't fit a known biological explanation.
3. **An automatic pre-flight check** at the start of `fillet batch`/`fillet metagenome`, so a
   corrupted database is caught in seconds — before an expensive, multi-hour reference-build and
   alignment run silently proceeds against it. **On by default** — no flag needed to enable it —
   and runs the same stratified per-volume mode as `check-db --per-volume-samples` above, but with
   a quick default of 3 accessions/volume (a full thorough audit is not needed on every pipeline
   run, only when standing up or replacing a database), shown in the run's console output as a
   live-updating "Verifying reference DB integrity" progress readout (real `N / total volumes`
   count as each volume finishes, not just a static line). The result is cached per database
   directory (a
   `.fillet_db_healthcheck.json` marker, invalidated after 7 days or if the directory's contents
   change) so it is not re-run on every single invocation. If the database directory itself isn't
   writable by the user running Fillet — a common real-world layout for shared reference databases
   owned by a service account — the cache transparently falls back to a location under the user's
   own home directory (`~/.cache/fillet/db_healthcheck/`) rather than silently failing to cache at
   all. Every `blastdbcmd` call this feature makes is timeout-guarded, so a stuck or
   lock-contended lookup degrades to "no record returned" rather than hanging the pre-flight check
   (and therefore the whole pipeline invocation) indefinitely.
4. **A standalone, dependency-free script**, `tools/check_blastdb_integrity_standalone.py`. Same
   stratified per-volume algorithm as `fillet check-db --per-volume-samples`, but a single
   self-contained file (stdlib only, no Fillet import, no install required) — copy it anywhere a
   full Fillet install isn't available or wanted: a bare compute node, a collaborator's machine, or
   as an attachment when reporting a suspected corruption to a database provider. Produces the
   same per-volume markdown report plus raw JSON results:
   ```bash
   # Same --per-volume-samples meaning as `fillet check-db` above -- N accessions sampled from
   # every volume. stdlib-only: no Fillet install or Python packages needed, just Python 3 itself.
   python3 tools/check_blastdb_integrity_standalone.py /path/to/blastdb --per-volume-samples 100
   ```
   Prefer `fillet check-db` when Fillet is already installed (it integrates with the pipeline's
   result cache); reach for the standalone script specifically when you need a copy-anywhere,
   zero-dependency tool.

#### What to do if the check fails

If `fillet check-db` (or the automatic pre-flight check) reports mismatches above the threshold,
treat it as a signal that one or more specific volumes of your local NT snapshot are corrupted, not
as a Fillet problem to work around. `--skip-db-healthcheck` exists to bypass the pre-flight check,
but it should be treated as a last resort — for example, when a database has already been verified
clean through other means and you want to avoid redundant checking — and never as a routine way to
get past a failing check. The real fix is to identify which specific volume(s) the mismatches are
concentrated in (the stratified per-volume report shows this directly) and re-download just those
volumes, or, if the corruption is widespread, to re-download the snapshot entirely or switch to a
verified-clean one. Re-running `fillet check-db` after any re-download confirms the fix before you
commit to a full reference-database build on top of it.

#### How to tell this apart from a genuine database gap (Section 15.3)

A genuine gap (a taxon that truly has no adequate reference anywhere in NCBI NT) and this kind of
corruption can look identical from the classification output alone — both present as a taxon's
reads landing on the "wrong" (but plausible-looking) relative. The distinguishing check is whether
the accession(s) you'd expect to see for the true taxon actually exist in the database's own
accession index — if they do exist in the index but the taxon is still missing from the built
reference set or the calls still look wrong, run `fillet check-db` before concluding it's an
unfixable biological gap.

### 6.9 Key Parameters for Stage 2

| Parameter | Default | Explanation |
|---|---|---|
| `--ref-mode` | `organelles-prokaryotes` | Reference set to build. Choices: `organelles-prokaryotes` (organelle genomes and barcode markers for eukaryotes plus up to three complete genomes per bacterial, archaeal or viral taxon; no eukaryote nuclear chromosomes; recommended for mixed bacteria+eukaryote aDNA, the default), `full`, `organelles-only`, `organelles-markers`. The per-kingdom caps of section 6.3 apply to every taxon whose kingdom can be read from the taxonomy whichever choice is made, so the choices differ only for taxa of undetermined kingdom. |
| `--organelle-cap` | unset (`None`) | Override the organelle fetch-pool size for animal taxa (default 15). 30 is a reasonable increase when a species of interest has many near-identical organelle depositions; the extra build time is small. See 6.3. |
| `--organelle-diversity-n` | unset (`None`) | Override the paired diversity-select keep target (default 8 for animals; clamped to `--organelle-cap` if larger). `10`–`15` is a reasonable pairing with `--organelle-cap 30`. |
| `--mode` | `auto` (no profile applied) | Classification parameter profile. Choices: `auto`, `bacteria-genome`, `animal-mito`, `plant-chloroplast`, `fungi-its`, `mixed`. `mixed` currently gives exactly the same settings as `auto` (the literal default, and the configuration used for the validation runs), so there is no need to set it. |
| `--max-seqs-per-taxon` | auto | Maximum sequences per taxon in the database. Auto-calculated from available RAM. Override if your server has unusual memory; 0 disables the cap. |
| `--dedup-similarity` | 0.90 | Sourmash Jaccard similarity threshold for removing near-duplicate reference sequences within each taxid (only active with `--ref-mode`). |
| `--custom-ref-fasta` | none | One or more FASTA files to merge into the LAST DB alongside NT sequences. Useful for taxa not in NT (e.g., your own assemblies, unpublished genomes). |
| `--blast-db-dir` | required unless `--skip-build-db` and a pre-built DB exists | Path to local NCBI NT BLAST database directory. |
| `--nt-index` | none (optional) | Path to a pre-built NT accession metadata index (`nt_accession_index.tsv.gz`, from `fillet build-nt-index`) — speeds up repeated DB builds against the same NT version, but is not required. |

### 6.10 The KrakenUniq Screening Database (`fillet build-kraken-db`)

**Source file:** `src/fillet/dbfetch.py` — `download_nt()`, `build_kraken_db()`
**Key functions:** `extract_sequences_tier_sorted(ref_mode="kraken-screening")`, `get_kingdom_ref_config()`

KrakenUniq's role in Fillet is purely **fast first-pass screening** — narrowing the candidate
species list before RefKing builds the reference database and the reads are aligned. Screening never needs strain- or subspecies-level resolution; it only
needs to correctly identify which species-level (or higher) candidates are plausibly present, so
RefKing can build the right reference panel afterward. Losing strain resolution at this stage
costs nothing the rest of the pipeline was going to use anyway.

`fillet build-kraken-db` builds this database using a `"kraken-screening"` `RefModeConfig` (in
`builddb.py`, alongside the Stage-2 ref-modes documented in §6.3) combined with the *same*
per-kingdom `get_kingdom_ref_config()` logic already described above — this is not new,
separately-validated filtering logic, it's the identical, already-shipped per-kingdom behavior
Stage 2 already relies on in every normal run, applied one layer earlier. Concretely, the
default screening database **includes**:

| Kingdom | Included |
|---|---|
| Bacteria / Archaea | Complete genomes, 16S/23S rRNA barcodes |
| Viruses | Complete genomes, long GenBank sequences, marker genes |
| Animals | Mitochondrial genomes, CO1/cytb/12S/18S/28S barcodes |
| Plants | Mitochondrial + chloroplast genomes, rbcL/matK/trnH-psbA/ITS1/ITS2 barcodes |
| Fungi | Mitochondrial genomes, ITS1/ITS2/5.8S/LSU barcodes |
| Protists / Other Eukaryotes | Mitochondrial genomes, 18S/28S/ITS barcodes |

...and **excludes**, for every kingdom:

- **Eukaryote nuclear (chromosomal) genomes** — animals, plants, fungi, protists. Bacteria,
  archaea, and viruses keep their nuclear/complete genomes: it's their primary identifying
  sequence, and prokaryote genomes don't carry the cross-family conservation problem described
  in point 2 below.
- **Predicted/computationally-derived sequences** (RefSeq `XM_`/`XR_`).
- **Synthetic constructs** (cloning vectors, lab constructs — taxid 81077 and its full
  descendant subtree, same exclusion §6.2's `expand_taxids()` already applies; never a
  legitimate ancient-DNA signal).

**If your work requires eukaryote nuclear-genome-level resolution, Fillet's default screening
database does not include eukaryote nuclear genomes.** This is a deliberate tradeoff, for the same
underlying reason Stage 2's animal/plant nuclear-chromosome exclusion exists (§6.3), supported by a
full pass over the NT accession index (141.6 million records):

1. **Size.** Eukaryote nuclear genomes account for ~76% of NCBI NT's total sequence volume by
   base pairs (animals ~59%, plants ~16%); predicted sequences add another ~6%. Including them
   would require a KrakenUniq database at least an order of magnitude larger than the filtered
   default, with peak build-time storage requirements in the tens of terabytes — not something
   most research computing environments can provide. An unfiltered full-nt KrakenUniq build needs
   tens of terabytes of scratch space and is not practical on most hosts.
2. **Accuracy.** Nuclear genomes carry long stretches of sequence conserved across genus/family/
   order boundaries, producing cross-species false positives at the screening
   stage — the same mechanism documented for Stage 2 in §6.3 (for example, wheat reads
   attributed to a sedge, or ground-squirrel reads attributed to a human nuclear
   chromosome). Mitochondrial, chloroplast, and barcode markers evolve faster and discriminate
   species far more reliably per base pair — exactly the property a screening step needs.
3. **Time.** Every read of every sample passes through this database. Its size drives both
   build time (multi-day even after this reduction) and per-sample screening time
   directly — an order-of-magnitude larger database would make routine analysis impractical on
   typical available hardware.

Resource tiers (`--build-tier {workstation,server,hpc}`) control `krakenuniq-build`'s own
`--max-db-size` k-mer-set shrink on top of the exclusions above, for further scaling down to
whatever a given host can handle.

#### 6.10.1 Resource tiers in detail

`--build-tier` picks a named build tier, each carrying a target `--max-db-size` (0 = no shrink), an estimated peak
disk footprint used by a preflight disk-space check (the build aborts *before* it starts if the target directory does
not have enough free space), and a wall-clock estimate.

| Tier | `--max-db-size` | Est. peak disk | Notes |
|---|---|---|---|
| `workstation` | 180 GB | ~400 GB | Shrunk for a single machine (a few hundred GB RAM, ~400 GB+ free disk). Loses the most k-mer resolution of the three tiers. |
| `server` (default) | 700 GB | ~1,400 GB | Moderate shrink for a lab server (~1 TB RAM, ~1.4 TB+ free disk). Loses a little resolution. |
| `hpc` | 0 (unlimited, full resolution) | ~1,500 GB | No k-mer-set shrink: the full screening library (database about 740 GB). Peak RAM needed is roughly the final (unshrunk) k-mer database size, about 730 GB. A practical choice for any host with ~1 TB+ RAM and ~1.5 TB+ free disk. |

`hpc` does not mean building a full, unfiltered nt database: every tier builds the reduced screening library
(excluding eukaryote nuclear genomes, predicted sequences and synthetic constructs, see §6.10 above), and `hpc` means
no further `--max-db-size` cut on top of it.

#### 6.10.2 `--work-on-disk` / `--no-work-on-disk`: RAM versus wall-clock

`fillet build-kraken-db` passes `krakenuniq-build --work-on-disk` by default, which disables
`krakenuniq-build`'s own RAM-resident (`-M`) mode for every build step. This is the safe choice
when the k-mer database does not fit in memory. When the resulting k-mer database does fit comfortably in host RAM,
the RAM-resident mode is dramatically faster for the `set_lcas` step, whose per-k-mer random-access pattern is a poor
fit for network-filesystem-backed disk I/O (see 6.10.5 for the measurement). `--no-work-on-disk` selects RAM-resident
mode; size the host RAM against the expected k-mer database (peak RAM is about 1.0 times the final database size)
before using it. The default stays disk-backed.

#### 6.10.3 Capping knobs specific to `kraken-screening`: per-locus barcode cap and bacteria genome cap

Two additional, opt-in `RefModeConfig` fields are set on the `"kraken-screening"` preset only —
every other `--ref-mode` (the real, already-validated LAST-reference-building pipeline Stage 2
uses for actual alignment) is completely unaffected:

- **`barcode_per_locus_cap`** (`kraken-screening`: 1). Normally, `barcode_cap` (Tier 4) is one
  flat total applied across *every* barcode/marker locus combined for a taxon — COI, 16S, 18S,
  ITS, etc. all draw from the same shared budget, selected purely by RefSeq-priority then length
  with no gene-identity awareness. A real full-NT accession-index analysis found this silently
  collapses roughly 1-in-5 multi-locus animal taxa (e.g. a taxon with COI **and** 16S **and** 18S
  deposited in NT) down to a single retained locus — a real aDNA sensitivity risk, since a
  damaged read overlapping the *dropped* locus shares no k-mers with anything retained for that
  taxon and may never get flagged as a screening candidate at all. `barcode_per_locus_cap`, when
  set > 0, instead caps candidates **per distinct locus type** (via the existing
  `_classify_barcode_locus()` classifier) — each locus gets its own small budget instead of
  competing for one shared pool. Measured against the current shipped flat default
  (`barcode_cap=5`): a per-locus cap of 1 *improves* mean distinct loci preserved per animal taxon
  (1.365 vs. 1.256) while using ~32% fewer sequences and ~34% less bp — a genuine Pareto
  improvement for screening purposes (more diversity *and* smaller), not a size-vs-sensitivity
  trade-off.
- **`bacteria_nuclear_chrom_cap_override`** (`kraken-screening`: 1). A real pass over the full NT
  accession index found bacteria/archaea are only ~14% of the screening library's sequence
  *count* but ~85% of its total *bp* — the normal `nuclear_chrom_cap=3` (up to 3 near-complete
  genomes per taxon, each potentially several Mb under the shared 15Mb length ceiling) is the
  single largest bp contributor in the whole screening library. Since KrakenUniq screening only
  needs to narrow candidates to roughly the right part of the tree (RefKing resolves strain-level
  identity downstream, never KrakenUniq), a single representative genome per bacterial/archaeal
  taxon costs essentially nothing for screening purposes while capturing most of the achievable
  bp reduction. Set >0 to override; every other `--ref-mode` ignores this field (defaults to 0,
  falsy, so `get_kingdom_ref_config()`'s bacteria/archaea branch falls back to its normal 3).

Both knobs are read by `get_kingdom_ref_config()`/`select_accessions_by_tier()` in `builddb.py`
and threaded through every kingdom branch automatically when set on the base config passed to
`extract_sequences_tier_sorted()` — `fillet build-kraken-db` sets both on its internal
`"kraken-screening"` config; there is no separate CLI flag for either (they are not intended to
be independently tunable outside this one preset).

#### 6.10.4 Functional verification: `seqid2taxid.map` and the classified-sequences check

`krakenuniq-build` normally auto-populates its own `seqid2taxid.map` by concatenating `.map`
sidecar files it finds under the library directory, a convention only its own
`--add-to-library` mechanism produces. Because `build_kraken_db()` writes its own custom
screening FASTA directly (via `extract_sequences_tier_sorted()`), it also writes the mapping itself,
and verifies the result after the build:

- **A real `seqid2taxid.map` is written directly.** `extract_sequences_tier_sorted()` accumulates
  `{accession: taxid}` for every sequence selected (`accession_taxid_out`), and `build_kraken_db()`
  writes a two-column TSV keyed on the exact FASTA header token `blastdbcmd` writes
  (`ACCESSION|taxid:N`, no separating space) without a second pass over the library file. The
  `krakenuniq-build --taxids-for-genomes`/`--taxids-for-sequences` flags are deliberately **not**
  passed: they assign new synthetic per-genome/per-sequence taxids layered on top of an existing
  real map (for finer-than-species resolution a coarse screening database has no use for).
- **A post-build sanity check.** `_check_build_classified_sequences()` reads
  `krakenuniq-build`'s own `database.report.tsv` after `--build` completes (before `--clean`
  removes it) and raises `KrakenBuildMappingFailedError` if the "unclassified" row accounts for
  more than 1% of total library sequences (`_MAX_ACCEPTABLE_UNCLASSIFIED_FRACTION`). A full-nt-scope
  library has a tiny, expected number of accessions `blastdbcmd` itself cannot resolve a taxid
  for (5 of 3,273,146, ~0.00015%); the 1% threshold is generous headroom above that baseline
  while still catching a gross mapping failure.

On the full-scale screening library the post-build self-check classified 99.99% of sequences
(3,272,875 of 3,273,146; 271 unclassified, 0.01%).

#### 6.10.5 Measurements

Measured on the full reduced screening library (3,273,146 sequences, built with no `--max-db-size` shrink and
`--no-work-on-disk` on a host with about 2 TB of RAM):

- The final k-mer database (`database.kdb`) is 738.5 GB.
- Peak RSS during `set_lcas` is about 730 GB, about 0.99 times the final database size. An earlier, smaller build
  (25.7 billion k-mer keys, 381,169 sequences, 308 GB) showed peaks of 310.9 GB during `db_sort` (about 1.01x) and
  293.1 GB during `set_lcas` (about 0.95x), consistent with that ratio.
- Peak on-disk footprint after `--clean` is about 1.4 TB (apparent size), about 1.9 times the final database,
  because `--clean` leaves the pre-finalization copy `database0.kdb` (729.8 GB, a separate file) next to the finalized
  `database.kdb`. The disk estimates in 6.10.1 are sized from this ratio.
- `set_lcas` took about 7 h 15 min; `krakenuniq-build`'s own total, through its self-check classify pass, was
  19 h 41 min 30 s, and the whole `fillet build-kraken-db` run was 23.3 h.
- Normalised per sequence, RAM-resident `set_lcas` ran roughly 66 times faster than a disk-backed run
  (55 h 58 min for 381,169 sequences). This is one measurement on one host where the database comfortably fit in
  RAM; it says nothing about hosts where it does not, which is why the default remains disk-backed.

### 6.11 Build Manifests and Reproducibility

**Source file:** `src/fillet/manifest.py`
**Key functions/classes:** `BuildManifest`, `generate_build_id()`, `get_nt_snapshot_date()`,
`generate_kraken_db_name()`, `build_nt_manifest()`, `build_kraken_manifest()`

Both `fillet download-nt` and `fillet build-kraken-db` end by writing a `fillet_manifest.json`
sidecar into the database directory. It is a small record beside the database of the nt snapshot, the
build settings and what was excluded, so any result can be traced to the exact database it used.

#### 6.11.1 What a manifest contains

`BuildManifest` (a dataclass, serialized as-is to JSON) records:

| Field | Contents |
|---|---|
| `build_id` | Citable ID, e.g. `FILLET-KRAKEN-2026-09-03-a3f9c1e2` — see §6.11.2. |
| `artifact_type` | `"nt_blastdb"` or `"krakenuniq_db"`. |
| `created_at` | ISO-8601 UTC timestamp of when the build actually ran. |
| `fillet_version` | Fillet's own version at build time (via `versions.collect_versions()`). |
| `tool_versions` | External tool versions actually used (`blastdbcmd`/`blastn`/`python` for an NT manifest; `krakenuniq`/`python` for a KrakenUniq manifest) — reuses the same version-detection machinery as `fillet versions`, not re-implemented here. |
| `build_parameters` | The actual parameters used: for a KrakenUniq build, `ref_mode`, `build_tier`, `max_db_size_gb`, `jellyfish_hash_size`, `threads`, `work_on_disk`. |
| `exclusions_applied` | Plain-language list of what was excluded and why, e.g. `"eukaryote_nuclear_genomes (animals/plants/fungi/protists; bacteria/archaea/viruses keep theirs)"`, `"predicted_sequences (RefSeq XM_/XR_, all kingdoms)"`, `"synthetic_constructs (taxid 81077 subtree, all kingdoms)"`. |
| `source` | Provenance: for an NT manifest, how it was downloaded (`update_blastdb.pl --decompress nt`) and NCBI's own reported NT version; for a KrakenUniq manifest, the real `nt_snapshot_date` it was built from and how many synthetic-construct taxids were excluded. |
| `size_bytes` / `n_sequences` | Total size and sequence count of the built artifact. |
| `file_fingerprints` | Per-file `{exists, size_bytes, mtime, sha256}` for the artifact's key files (e.g. `database.kdb`, `database.idx`, `taxDB`, `seqid2taxid.map` for a KrakenUniq DB; the `nt.*` volume files and the accession index for an NT DB). Files larger than 2 GiB get a size+mtime fingerprint only, not a full SHA-256 — hashing a multi-hundred-GB-to-multi-TB `database.kdb` would take hours for no real benefit; that 2 GiB threshold comfortably covers metadata files (taxDB, database.idx, seqid2taxid.map, the accession index) while skipping the large data files. |
| `notes` | Free-text notes, e.g. the integrity healthcheck's pass/fail summary, or a count of taxids with no qualifying sequence. |

#### 6.11.2 Build IDs

`generate_build_id(artifact_type, created_at, content_for_hash, date_override=None)` produces a
stable, citable ID of the form `FILLET-{TYPE}-{date}-{8-char hex digest}`, e.g.
`FILLET-KRAKEN-2026-09-03-a3f9c1e2`. The digest suffix is derived from a hash of the artifact
type, creation timestamp, and *content_for_hash* (the target directory path) purely to
disambiguate same-day builds — it is **not** a security checksum. The date component normally
comes from *created_at* (the build's own run date), but `build_kraken_manifest()` passes
*date_override* = the real NT snapshot date (§6.11.3) instead when it's known, specifically so
that **re-running a build against the same NT snapshot weeks later doesn't get a new date in its
citable ID just because the build reran** — the ID identifies the data, not the moment the build
job happened to execute.

#### 6.11.3 Why the NT snapshot date is read from `blastdbcmd -info`, not a directory name

`get_nt_snapshot_date(blast_db_dir, db_name="nt")` exists because a BLAST DB directory's own name
and "today" (the day a build happens to run) are both unreliable proxies for which NT data
actually went into a build: a directory named for the day of the download can hold a snapshot
whose own embedded metadata reports an earlier date. The folder name and the download date are not reliable;
Fillet reads the snapshot date from the database itself and prints it, so every downstream artifact is labelled
with the real snapshot.

The resolution order is:

1. Run `blastdbcmd -db <db_name> -info` (with `BLASTDB` pointed at *blast_db_dir*) and parse its
   own `Date:` metadata line — the same real formatting metadata every BLAST DB volume carries,
   regardless of how the containing directory is named or when it's inspected. This is the
   primary, trusted source, and works identically whether the NT snapshot was fetched by `fillet
   download-nt` itself or is a user's own pre-existing copy pointed at via `--blast-db-dir` —
   neither workflow is special-cased.
2. If `blastdbcmd` isn't available, times out, or doesn't report a usable `Date:` line, fall back
   to *blast_db_dir*'s own directory name — **only** if that name is already a bare `YYYY-MM-DD`
   string, and only with a logged warning marking it as a lower-confidence guess, not silent.
3. If neither works, raise `UnresolvableNtSnapshotDateError` rather than guess further (e.g.
   silently falling back to today's date, which is exactly the kind of inaccuracy this function
   exists to avoid).

`build_kraken_db()` calls this best-effort: an unresolvable date never blocks a build by itself
(the manifest's build ID just falls back to using the build's own run date instead, with a
printed note) — **except** when `--auto-name-db-dir` is set, where an unresolvable date fails the
build outright, since auto-naming a directory specifically to track its NT snapshot would defeat
its own purpose if it silently fell back to a meaningless date.

#### 6.11.4 The KrakenUniq DB naming convention (`--auto-name-db-dir`)

By default, `--db-dir` is used exactly as given — this whole feature is opt-in and backward
compatible. Passing `--auto-name-db-dir` instead treats `--db-dir` as a **parent** directory, and
`generate_kraken_db_name(nt_snapshot_date, prefix, suffix)` builds the real build directory name
underneath it:

```
{prefix}_KrakenUniq-RefKingKeep_NT{snapshot_date}_{suffix}
```

`prefix` and `suffix` sections are omitted entirely when empty (no dangling underscores) — so
with neither set, the name is simply `KrakenUniq-RefKingKeep_NT{snapshot_date}`. "RefKingKeep"
names the specific per-locus-barcode-cap + targeted-bacteria-genome-cap scheme this DB was built
with (§6.10.3) — it deliberately ties the screening DB's name back to Fillet's RefKing
reference-selection system conceptually (same underlying tiered, kingdom-aware selection logic,
economized/"kept" lean for what coarse screening needs), not to a separate, unrelated naming
scheme. The `NT{date}` section is never optional or independently user-overridable — it is always
the real value from `get_nt_snapshot_date()` (§6.11.3), specifically so the directory name can be
trusted at a glance, rather than a directory name a user could accidentally get wrong.

**Worked example.** Given an NT BLAST DB at `/data/ncbi-nt/2026-07-27` whose embedded
snapshot date is 2026-07-20:

```bash
# --nodes/--accession-index are both required, explicit paths here -- neither is derived from
# --blast-db-dir automatically. Both are auto-fetched by `fillet download-nt` itself (into
# <outdir>/taxonomy/ and <outdir>/nt_accession_index.tsv.gz respectively, which also then
# prints a ready-to-run build-kraken-db command with real paths filled in), or --nodes can
# come from a standalone `fillet update-taxonomy` run instead. See README.md's "Getting
# Fillet Ready" section for the full multi-step walkthrough this snippet is a shorthand for.
fillet build-kraken-db \
  --db-dir /data/kraken_dbs \
  --blast-db-dir /data/ncbi-nt/2026-07-27 \
  --nodes /data/taxonomy/nodes.dmp \
  --accession-index /data/ncbi-nt/2026-07-27/nt_accession_index.tsv.gz \
  --auto-name-db-dir --db-name-prefix lab1 --build-tier server
```

builds into `/data/kraken_dbs/lab1_KrakenUniq-RefKingKeep_NT2026-07-20` — the *real* snapshot
date, not `2026-07-27` — with a `fillet_manifest.json` inside it whose `build_id` also uses
`2026-07-20` as its date component (§6.11.2), and whose `source.nt_snapshot_date` field records
the same value explicitly.

### 6.12 The Local Database Registry

Fillet keeps a small, user-level registry of the databases on a computer: the NT BLAST snapshots, taxonomy dumps,
screening databases, LAST databases and a few supporting tables, each with its path and snapshot dates. It lets the
launch wizard offer consistent choices and report date differences, and it records which databases a run used.

* **File.** `~/.config/fillet/databases.json` (`$XDG_CONFIG_HOME/fillet/databases.json` when that variable is set);
  `FILLET_DB_REGISTRY` overrides the location. The file is versioned and written atomically; a missing or damaged
  file reads as empty with a warning.
* **Commands.** `fillet db list [--kind K] [--json]`, `fillet db register PATH [--kind K] [--id ID]` (dates come from
  the build manifest or folder name; `--nt-snapshot-date`, `--taxonomy-date`, `--kraken-build-date`, `--notes`,
  `--skew-note`, `--link-nt` and `--link-taxonomy` refine the entry), `fillet db forget ID` and
  `fillet db scan ROOT... [--register] [--max-depth N]`. Nothing here modifies a database; `forget` removes only the
  registry entry.
* **Automatic entries.** `fillet download-nt`, `fillet update-taxonomy`, `fillet build-kraken-db`,
  `fillet build-palaeo-db` and `fillet build-db` register what they produce when they finish (§6.11 describes the
  manifests the dates are read from). A registry problem never fails those commands.
* **In the wizard.** The Databases page lists registered databases with their dates, proposes sets that belong
  together (a screening database with the NT snapshot and taxonomy it was built from), lets you scan or forget, and
  stores the chosen ids and dates in the profile, the script header and the README.
* **Date skew.** NT and the taxonomy are separate downloads and often carry different dates. A difference is reported
  as information when the screening database's manifest (or a `--skew-note`) records that pair, and as a warning when
  it is not recorded or when the screening database was built from a different NT or taxonomy than the one chosen.
  Any difference is reported; there is no day-count cutoff, and a warning never stops a run.

---

## 7. Stage 3 — Alignment with LAST

**Source file:** `src/fillet/metagenome.py` (orchestration), system `lastal` binary  
**Key reference:** `src/fillet/data/nt_adna.train` (the default scoring matrix)

### 7.1 What LAST Is and How It Works

LAST (Large-scale Sequence comparison Tool; Kiełbasa et al., 2011; Frith & Kawaguchi, 2015) is an alignment tool designed for comparing DNA sequences, with a focus on speed and flexibility in scoring. Like BLAST (Altschul et al., 1990), LAST uses a **seed-and-extend** approach:

1. **Seed**: Find short, exact matches between the query read and the reference database. These are called **initial matches** or seeds.

2. **Extend**: Expand each seed into a full gapped alignment, scoring matches and mismatches according to a **substitution matrix** and applying gap open/extend penalties.

3. **Report**: Output all alignments above a minimum score threshold.

LAST outputs alignments in **MAF (Multiple Alignment Format)**, which includes both the query sequence and the reference subsequence for each alignment — crucial for Fillet's damage detection and damage-correction steps.

### 7.2 Local vs. Global Alignment: Why Local?

**Global alignment** (e.g., Needleman-Wunsch) tries to align two sequences end-to-end. This is appropriate when you know both sequences are homologous along their entire lengths.

**Local alignment** (e.g., Smith-Waterman, which LAST and BLAST use) finds the best-scoring substring within each sequence. This is appropriate for aDNA because:

- Our reads are short fragments of long reference genomes.
- We do not know which part of the reference genome the read came from.
- Adapters or low-complexity regions at read ends should not penalise the alignment of the internal sequence.

LAST's default local alignment mode finds the single best-scoring sub-region of the read against the best-matching sub-region of the reference. For a 60 bp ancient read from a 5 kb mitochondrial gene, LAST aligns the read to the correct 60 bp window of the gene and reports the score for just that window. **Fillet does not use LAST's default local mode for reads**: it forces whole-read alignment (`lastal -T 1`), described next.

### 7.2a Whole-Read Alignment (`lastal -T 1`, default) and Damage-Aware Scoring

Fillet's LAST configuration scores the WHOLE read (`lastal -T 1`). This is not how local alignment runs by default. LAST's own default is local alignment (`-T 0`), which trims the ends of a read wherever trimming raises the alignment score. A deaminated terminal base is a mismatch, so local alignment tends to clip exactly the positions where C>T damage occurs: aligned C>T at read positions 0-1 was 0%, and everything downstream that reads damage from the alignment (the per-read damage score, terminal C>T/G>A profiles, the damage spoke, damage-aware candidate widening) under-measured damage. The clipping path can also occasionally produce false positives; the effect is minor (on the damaged test subset best-hit moderate FP fell from 354 to 318 and severe FP from 35 to 19 under whole-read alignment, while classification-level FP was flat on the full Yukon library).

Fillet uses LAST for two reasons together: the custom damage-tolerant scoring matrix (`nt_adna.train`) and forced full-read alignment, rather than letting the termini drop out to improve the score. With `-T 1` every read is aligned over its whole length (100% of reads fully aligned in the damage test set), so terminal damage is visible: measured 5' C>T at positions 0-4 of 19.5/12.7/9.2/5.9/4.3% against 18.3/11.4/7.2/4.6/3.2% simulated truth, a blank control stayed flat at 0.2-0.3%, and false positives were not inflated. The bundled `nt_adna.train` matrix is kept; no alternative matrix beat it under `-T 1`.

Use `--no-last-whole-read` (on `metagenome`, `batch-metagenome`, `batch`, `workflow`, `run-align`) to restore local alignment, for example to reproduce an earlier run. Each run prints the alignment mode and records it as the `last_whole_read` setting. Runs made with Fillet 1.0 used local alignment; their terminal damage was under-measured, so their damage statistics are not comparable with runs made in the default mode. The mode is part of the stage-merge settings, so merging stages produced in different modes is refused unless mixed settings are explicitly allowed.

Whole-read alignment also changes the scale of `mean_damage_score`, which `damage_mode = "auto"` compares with `ancient_damage_threshold` (0.05). In a full-library Yukon test the mean damage score rose from 1.36% to 6.65%, which flips `auto` from modern to ancient for that library and so activates damage-aware candidate widening and damage-corrected identity. The threshold is unchanged.

### 7.3 Bitscore: What It Is and How It Is Calculated

The **bitscore** (or bit score) is the standardised score of an alignment, measured in bits. It is derived from the raw alignment score by normalising it against the statistical properties of the scoring matrix and gap penalties used.

Conceptually: the bitscore answers the question *"How many bits of information does this alignment convey above what you would expect by chance?"* A bitscore of 50 means the alignment is 2⁵⁰ ≈ 10¹⁵ times more likely to have occurred by a real biological match than by random chance.

**Formula:** `Bitscore = (λ × raw_score − ln(K)) / ln(2)`

where λ and K are statistical parameters derived from the substitution matrix. In practice, higher scores and longer alignments produce higher bitscores.

**What affects bitscore:**
- The number of matches (higher → higher bitscore)
- The number of mismatches and gaps (higher → lower bitscore, according to the substitution matrix penalties)
- Alignment length (longer alignments accumulate more total score)

For a perfect 60 bp alignment with no mismatches, a typical LAST bitscore is around 100–120 bits. For an alignment with several mismatches, the bitscore drops proportionally.

### 7.4 The Standard Substitution Matrix and Its Flaw for aDNA

The standard substitution matrices used in most alignment software (BLOSUM for proteins, HOXD for DNA) assign a **penalty** for every mismatch. A C→T mismatch (cytosine in the reference, thymine in the read) receives the same penalty as any other substitution.

For ancient DNA, this is wrong. A C→T mismatch at the 5′ terminus of a read is not an error and is not evidence of a poor alignment — it is direct evidence that the read is genuinely ancient. Penalising it as a regular mismatch means that:

1. The correct-taxon alignment score is artificially lowered by the deamination mismatches.
2. The alignment may fall below the minimum score threshold and be discarded entirely.
3. A competing taxon that happens to have a T instead of a C at those positions (i.e., it naturally matches the damaged read) scores higher — potentially causing a false positive assignment.

### 7.5 Alternative Scoring Matrices (Not the Default)

Fillet's default matrix is `nt_adna.train`, a `last-train` fit on alignments of ancient reads; Section 7.2a explains why it is kept under whole-read alignment. Two further LAST training files ship in `src/fillet/data/` for experiments. Pass one with `--last-train-file` (the default is used when the option is absent).

- **`nt_adna_aggressive.train`**: a second `last-train` fit with a harsher treatment of mismatches.
- **`nt_adna_deamination_aware.train`**: a hand-edited derivative of `nt_adna_aggressive.train` in which the C→T and G→A substitution scores were lowered from -5 to -1 (the value trained from the data was -13, reflecting about 1.6% observed damage). A score of -1 corresponds to roughly a 24% effective damage rate. Gap costs and lambda are unchanged from `nt_adna_aggressive.train`.

The idea behind the deamination-aware file is that deamination turns a C into a T at the 5′ end and a G into an A at the 3′ end, so those two substitutions are common in genuine ancient alignments and should not be penalised like other mismatches. The matrix is position-independent, so the reduced penalty applies wherever such a mismatch occurs. `last-train` fits the other substitution scores from a sample of alignments; the C→T/G→A entries of this file are a manual setting, not a trained estimate. Under whole-read alignment (`-T 1`) no alternative matrix beat the default, so none is recommended.

### 7.6 How Deamination Affects a Real Alignment (Worked Example)

*This worked example is illustrative. Its scores use the deamination-aware matrix of Section 7.5 to show the idea; the default matrix (`nt_adna.train`) gives different numbers.*

Consider a 55 bp read from a genuine ancient *Bison bison* (American bison) mitochondrial sequence, recovered from permafrost sediment. The original sequence was:

```
Reference (Bison mtDNA): 5′-ACGATCCGATCGATCGACCGATCGATCGATCGATCGATCGATCGATCGAT-3′
True read (undeaminated): ACGATCCGATCGATCGACCGATCGATCGATCGATCGATCGATCGATCGAT
```

After ~10,000 years in permafrost, the first three cytosines at the 5′ end have deaminated to uracil (read back as thymine during sequencing):

```
Observed ancient read: ATGATTTGATCGATCGACCGATCGATCGATCGATCGATCGATCGATCGAT
                       ↑↑↑
                       C→T at positions 2, 6, 7
```

**Standard matrix scoring:**
```
Bison reference: ACGATCCGATCGATCGACC...
Ancient read:    ATGATTTGATCGATCGACC...
                  |||  |||||||||||||
Mismatches at pos 2, 6, 7 each receive penalty ≈ −10
Raw score penalty from damage: ~−30 points
Bitscore may drop below threshold (e.g., from 90 to 60) → alignment discarded
```

**aDNA damage-aware matrix scoring:**
```
Bison reference: ACGATCCGATCGATCGACC...
Ancient read:    ATGATTTGATCGATCGACC...
C→T mismatches at termini receive penalty ≈ −2 (vs −10)
Raw score penalty from damage: ~−6 points
Bitscore: 90 − 4 = 86 → alignment retained
```

Now consider a competing *Bison bonasus* (European bison) sequence that naturally has T at those positions:

```
European bison reference: ATGATTTGATCGATCGACC...
Ancient read:             ATGATTTGATCGATCGACC...
Perfect match → bitscore 90
```

**With standard scoring**, the European bison reference scores higher (90 vs. 60 for American bison) due to a coincidental match at the deaminated positions. If the sample contains American bison aDNA, this produces a false positive for European bison.

**With the aDNA scoring matrix**, American bison now scores 86 (close to 90), and the classifier can make an informed comparison. RELIC's posterior calculation (see Section 8) will further adjust for the fact that damaged C→T mismatches are expected and should not penalise assignment confidence.

### 7.7 Why We Chose LAST Over BLAST for aDNA Work

| Feature | BLAST | LAST |
|---|---|---|
| Scoring matrix | Fixed (HOXD/BLOSUM) | Trainable from data |
| Alignment output format | XML, tabular | MAF (includes aligned sequences) |
| Speed on subset DB | Comparable | ~2× faster for large queries |
| Memory footprint | Low | Low (single-volume DB fits in RAM) |
| Damage-aware scoring | Not supported | Via `-p train_file` |
| Aligned sequences in output | Tab-blast-fmt 6 lacks qseq/sseq | MAF includes both strands |

The key advantages for aDNA: the trainable scoring matrix (Section 7.5) and the MAF output format. The MAF output includes the actual aligned query and reference subsequences for every hit, which is essential for Fillet's per-read damage detection (Section 8) and for the damage-adjusted bitscore correction.

BLAST's scoring matrices cannot be trained on your own alignments; LAST's can.

### 7.8 The Chunked Alignment Strategy

For large databases, Fillet splits the query reads into chunks of ~4 million bp and aligns each chunk in parallel (`-P{threads}` flag to `lastal`). Because the subset database is a single volume, all threads work on the same database simultaneously — unlike the full NT BLAST database where each volume must be searched sequentially.

The per-chunk MAF files are merged after all chunks complete (`merge_chunked_mafs()` in `metagenome.py`). Read IDs are tracked across chunk boundaries during the merge, so reads that appear in more than one chunk are not double-counted in the merged MAF.

### 7.9 Key Parameters for Stage 3

| Parameter | Default | Explanation |
|---|---|---|
| `--last-train-file` | `nt_adna.train` (bundled) | The LAST training file. Override if you have a custom matrix fitted to your specific library type or target organism; two alternative bundled matrices are described in Section 7.5. |
| `--last-min-score` | LAST automatic | Minimum LAST alignment score (the `-e` parameter). If not set, LAST uses its own automatic threshold. **Recommended for ancient DNA: 150–180** — this corresponds to approximately 50–60 bits, suitable for 30–50 bp reads. Increase for longer modern reads (try 200); omit to let LAST decide automatically. |
| `--last-m` | **1000** (Fillet default; LAST's own default is 10) | Maximum initial seed matches per query position (`-m` in `lastal`). LAST's low default of 10 was found to silently exclude a read's own correct-species candidate at conserved loci shared by many congeners (e.g. mitochondrial rRNA regions), before it ever reaches classification — confirmed on simulated benchmark data to cut region-wide false-positive burden by roughly 70–85%, with no TAS/recall cost in the clearer case (Western Europe) and a real FP reduction with a small TAS cost in the more equivocal case (a single-species Yukon sample). Pass `--last-m 10` to restore LAST's original behavior. Raising further (10000+) may help small organelle-only/marker-only databases further; not validated at full-NT scale beyond 1000. |
| `--last-whole-read` / `--no-last-whole-read` | **on** (`lastal -T 1`) | Align each read over its whole length instead of LAST's local alignment (`-T 0`), so terminal C>T/G>A damage is measured (Section 7.2a). `--no-last-whole-read` restores local alignment. The mode is logged and recorded as `last_whole_read`. |
| `--threads` | 80% of CPUs (min 4) | Threads for `lastal`. With a subset DB that fits in RAM, linear speedup up to ~32 threads is typical. |

---

## 8. Stage 4 — RELIC-LCA Classification

**Source file:** `src/fillet/relic_lca.py`  
**Key class:** `RelicLCAClassifier`  
**Key functions:** `classify_read()`, `classify_groups_with_em()`, `summarize_assignments()`

RELIC stands for **Read Evidence-weighted Likelihoods for Inferred Classification**; the full method, RELIC-LCA, couples it with lowest-common-ancestor (LCA) placement on the taxonomy. It is the core algorithmic contribution of Fillet. This section walks through every layer of the algorithm with mathematical intuition and worked examples.

### 8.1 The Problem RELIC Solves

After LAST alignment, each read has a list of hits: alignments to various reference sequences, each with a bitscore, percent identity, and alignment length. The naive approach — assign the read to whichever taxon had the highest-scoring hit — is called **best-hit assignment** (the strategy used by simple BLAST pipelines).

Best-hit assignment has well-known failures in metagenomics:

1. **Shared conserved sequences**: A read from *Staphylococcus* can align slightly better to *E. coli* by chance, because both share a conserved ribosomal RNA region; best-hit then reports *E. coli*.

2. **Database bias**: Organisms with many sequences in NT will receive more random spurious alignments than poorly represented organisms. Best-hit assignment is biased toward organisms with large database representation.

3. **No uncertainty quantification**: Best-hit gives no indication of how confident the assignment is. A read with two alignments at bitscores 300 and 295 is assigned the same confidence as a read with alignments at 300 and 50.

4. **Conserved multi-phylum loci**: A read from a conserved locus shared across plants, fungi, and animals aligns well to all three kingdoms simultaneously. Best-hit picks one arbitrarily.

RELIC addresses all of these through a pipeline of progressively more stringent filters, probabilistic scoring, and iterative refinement.

### 8.2 Step 1: Initial Hit Filtering

Before scoring, hits that clearly cannot represent genuine biological signal are removed:

- **Minimum bitscore** (`--min-bitscore`, default: 40.0): Hits below the threshold are discarded. This is separate from `--last-min-score`, which is LAST's own alignment-score cutoff applied during alignment.
- **Minimum percent identity** (`--min-pident`, default: 80%): Alignments with less than 80% identical bases are too divergent to represent real organisms in most databases.
- **Minimum alignment length** (`--min-aln-len`, default: 24 bp): Sub-24 bp alignments are too short to carry taxonomic information.
- **Maximum e-value** (`--max-evalue`, default: 1e-5) and **minimum read length** (`--min-read-len`, default: 24 bp): hits with a larger e-value, and reads shorter than 24 bp, are not classified.
- **Candidate set** (`--top-bitscore-fraction`, default 0.80): among the hits that pass, only those whose (damage-adjusted, see Section 8.3) bitscore is at least 80% of the read's best bitscore compete in the scoring below. This only decides which hits compete; it does not decide the call.

The first three filters are implemented in `_hit_passes()` in `relic_lca.py`:

```python
def _hit_passes(self, h: Hit) -> bool:
    if h.bitscore < self._min_bitscore:
        return False
    if h.pident is not None and h.pident < self._min_pident:
        return False
    if h.aln_len is not None and h.aln_len < self._min_aln_len:
        return False
    return True
```

### 8.3 Step 2: The Damage-Adjusted Bitscore

Even with the damage-aware LAST scoring matrix, some additional correction is beneficial: terminal damage mismatches are not counted against a hit. `_damage_adjusted_bitscore()` in `relic_lca.py` reads the aligned query and subject sequences from the MAF output and counts the C→T and G→A terminal mismatches:

```python
# For each aligned position in the first n_term bases:
for qi, si in pairs[:n_term]:
    if si == 'C' and qi == 'T':   # C→T damage mismatch
        n_damage += 1
# Same for last n_term bases (G→A)
return h.bitscore + n_damage * self._damage_bitscore_correction
```

Each terminal damage mismatch adds 8 bits (`bitscore_correction_per_mismatch`), counted over the first and last 5 aligned positions (`n_terminal_bases`). The correction applies to samples judged ancient (`damage_mode = "auto"` decides from a probe of the first 50,000 reads); other samples use the raw bitscore.

The corrected bitscore is used in candidate selection (`_candidate_hits()`). This ensures that alignments that narrowly missed the candidate set due to damage-induced bitscore suppression are reconsidered.

### 8.4 Step 3: The Graduated Cross-Clade Penalty

This is one of the most important innovations in RELIC. It addresses the following problem:

In any given metagenome, most reads with alignments across multiple families and orders are noise reads — they hit conserved regions and cannot be meaningfully assigned. However, not all cross-clade hits are equal. A read that aligns to three genera within the same family is much more informative than a read that aligns to organisms from five different phyla.

RELIC applies a **graduated downweighting factor** to hits that cross taxonomic ranks, using the LCA (Lowest Common Ancestor) of the hit taxid and the top-scoring taxid for the read:

```
LCA at or within family  → weight factor 1.00 (no penalty)
LCA at order level       → weight factor 0.60
LCA at class level       → weight factor 0.25
LCA at phylum level      → weight factor 0.08
LCA above phylum         → weight factor 0.02
```

These defaults are encoded in `relic_lca.py`:

```python
# Graduated cross-clade factors (relic_lca.py)
(16, 0.60),   # LCA at order: different families of one order (dolphin vs bovid)
(20, 0.25),   # LCA at class: different orders of one class (bat vs squirrel)
```

**Effect on a practical example:** A read from a genuine mammal (*Rangifer tarandus*, reindeer) also aligns to frogs (class Amphibia) and to bony fish (class Actinopterygii). The fish alignment and the frog alignment are each multiplied by 0.08, because reindeer shares only its phylum (Chordata) with them. The reindeer alignment and those of other deer keep their full weight; alignments to other artiodactyls are multiplied by 0.60. The result: the ungulate-level signal dominates, and the classifier confidently assigns the read to Artiodactyla or better.

Without this penalty, the fish and frog hits would pull the LCA upward to Vertebrata or higher, destroying the signal.

Three further per-hit adjustments act at the same stage. The reference taxon for the cross-clade comparison is the taxon with the single highest-scoring hit on the read (`ref_taxid_mode = "max"`); if several taxa from different clades tie exactly, none suppresses the others and the call is capped at their LCA. A hit that agrees with the clade holding most of the read's evidence keeps its weight (the coherence factor), while an "isolated" hit, with nothing comparably good elsewhere in its parent clade, is down-weighted (`isolated_hit_penalty`). For animals only, redundant sister-species hits within one genus are compressed (`genus_evidence_alpha = 0.25`, with a 3% tie band), so a genus with many near-identical congener references cannot out-vote a single better-matching species.

### 8.5 Step 4: Per-Genus Filtering (Genus Soft Cap and Max Hits Per Genus)

Two related parameters prevent a single over-represented genus from dominating the classifier:

**`max_hits_per_genus = 1` (default):** keeps the best hit per genus.

**`genus_soft_cap_tbf = True` (default):** the "soft cap with top-bitscore fraction" rule. `genus_soft_cap_tbf` then re-admits every same-genus hit within `genus_soft_cap_tbf_fraction` (default 0.80, the same as `top_bitscore_fraction`) of the genus's best hit. This prevents the cap from discarding true positives when two closely related species of one genus both have genuine signal.

At the defaults the second rule re-admits everything the first removed that had already passed the top-bitscore filter of Section 8.2, so together they only drop hits that the candidate filter would have dropped anyway: the genus cap is effectively inactive at default settings (`max_hits_per_taxon` is also off, 0); the fraction is a separate key so it can be made stricter (the family-level counterpart, `family_soft_cap_tbf_fraction`, uses an independent, stricter 0.95 default).

Worked example: a read aligns to *Bison bison* (bitscore 120), *Bison bonasus* (bitscore 115), and *Bison priscus* (bitscore 60), with `top_bitscore_fraction = 0.80` (default). *B. priscus* (60/120 = 50%) fails the top-level filter of Section 8.2 (`>= 96`) and never reaches genus-level comparison. *B. bison* and *B. bonasus* both pass it (120 and 115 are both `>= 96`), so both are already candidates when the genus soft cap runs, and the cap has no further effect on either of them.

**Consistent bitscore basis:** For ancient reads, the genus soft-cap comparison above (`genus_soft_cap_tbf_fraction`, default 0.80) is computed on the *same* bitscore basis as Step 1's top-level candidate filter (Section 8.2) — the damage-adjusted bitscore for ancient reads (Section 8.3), raw bitscore otherwise. Both comparisons use one `rank_score` computed once per read; downstream per-hit scoring (Section 8.6) still uses raw bitscore regardless. Keeping the two comparisons on a consistent basis matters specifically for ancient reads: a true-source species whose raw bitscore is suppressed by real terminal damage needs to be compared against competing species on the same damage-adjusted basis it was admitted to the candidate set on. Comparing it against an undamaged sister species on raw bitscore instead would produce a confidently wrong species call to the sister species, rather than the correct genus-level LCA pull.

### 8.6 Step 5: Per-Hit Scoring (_base_score)

Each hit that survives filtering receives a positive score that expresses how strong a candidate its taxon is for the read. Scores are only compared within one read (they are normalised into posteriors in the next step). The score combines several evidence dimensions, listed below.

```python
# relic_lca.py, _base_score():
bits_factor = clamp((h.bitscore * h.uniqueness_weight) / max(max_bits, 1.0))
id_factor   = clamp(damage_corrected_pident / 100.0)
len_factor  = clamp(sqrt(max(h.aln_len, 0) / 80.0))
score = bits_factor^w_bitscore × id_factor^w_identity × len_factor^w_aln_len × ...
```

Each dimension is raised to a configurable exponent (the `[weights]` section of `default_config.toml`), and the factors are multiplied together. The dimensions and their default exponents are:
- **Normalised bitscore** (relative to the best bitscore for this read; exponent 1.0)
- **UniqWeight** (multiplied into the bitscore — see Section 6.7)
- **Query coverage** (fraction of the read that aligns; exponent 0.85)
- **Percent identity** (damage-corrected; exponent 0.65)
- **Alignment length** (saturates at ~80 bp; exponent 0.30)
- **Query read length** (longer reads carry more information; exponent 0.20; the factor is the same for every hit of a read, so it does not change the read's posteriors)
- **Absolute quality factor** (a graduated discount for poor absolute identity, query coverage or bitscore; no exponent)
- **Regional prior** (exponent 0.5: scales the score by the taxon's ecological plausibility weight when a regional-taxa table is supplied; neutral otherwise)
- **EM support** (exponent 0.30; second EM pass only, see Section 8.9)
- **Database prior** (exponent 0.40; needs a per-reference metadata table that the standard pipeline does not supply, so it has no effect in normal runs)

**Absolute quality factor** (`_absolute_quality_factor()`, default on; disable via the TOML config key `weights.absolute_quality_enabled = false`): all of the factors above are *relative* — bitscore relative to the best hit on the same read, identity/coverage as raw fractions but with no absolute quality floor. A hit can score 1.0 on every relative term while still being a poor-quality alignment in absolute terms, e.g. a single 92%-identity cross-species hit that happens to be the only hit a short read produced. `_absolute_quality_factor()` multiplies in an additional graduated band on the hit's *absolute* identity, query coverage, and bitscore: identity ≥98% keeps full weight, ≥95% is discounted to 0.85×, ≥90% to 0.55×, and below 90% to 0.20×; query coverage has an analogous three-band discount, and bitscore below a fixed floor is discounted to 0.35×. The three band factors are multiplied together. Bands are graduated rather than a hard cutoff, so a single damaged or short-alignment true-positive read is never zeroed out — it is only mildly discounted.

### 8.7 Step 6: Bayesian Posterior Probability Calculation

### 8.8 What Is a Posterior? A Plain-Language Explanation

The word "posterior" comes from Bayesian statistics. It refers to the **probability of a hypothesis given the observed data**.

In plain language: given that we observed this particular read (with its sequence, damage pattern, length, and all the alignments it produced), what is the probability that it truly came from organism X?

The formula (Bayes' theorem):

```
P(organism X | read) ∝ P(read | organism X) × P(organism X)
```

- **P(read | organism X)** — the "likelihood" — is proportional to the alignment score. A read that aligns better to X is more likely to have come from X.
- **P(organism X)** — the "prior" — represents what we believed about X's presence before seeing this read. In RELIC, the prior is flat by default (all organisms equally plausible), but the Expectation-Maximization (EM) step updates it using the accumulated evidence from other reads.

The **posterior** for each candidate taxon is:

```
score(taxon_i)
posterior(taxon_i) = ───────────────────────────────
                     Σ score(taxon_j) for all j
```

This is a simple normalisation: divide each taxon's score by the sum of all candidate scores. Each posterior is between 0 and 1, and all posteriors for a given read sum to 1. 

**Why this matters:** A read with one hit at bitscore 150 and another at bitscore 148 has roughly equal posteriors for both taxa (≈0.51 and 0.49) — it is genuinely ambiguous. A read whose other hits are far weaker (below 80% of the best bitscore, so not candidates at all) leaves a single candidate with posterior 1.0 and is confidently assigned. This uncertainty propagation is impossible with best-hit methods.

**Example:** A read aligns to three organisms:
```
Cervus elaphus (red deer):      bitscore 148, score 0.72
Cervus nippon (sika deer):      bitscore 145, score 0.69
Capreolus capreolus (roe deer): bitscore 120, score 0.40

Sum = 0.72 + 0.69 + 0.40 = 1.81
Posterior(red deer)  = 0.72/1.81 = 0.40
Posterior(sika deer) = 0.69/1.81 = 0.38
Posterior(roe deer)  = 0.40/1.81 = 0.22
```

Neither deer species reaches the species threshold (0.78), and the margin between them (0.46 vs 0.44) is far below the required 0.10. The LCA of red deer and sika deer is *Cervus* genus. RELIC walks down the taxonomy from the root, entering each node only while it clears its rank's threshold and margin; *Cervus* carries a combined posterior of 0.90 (above the genus threshold 0.72) so the walk enters it, but neither species passes, so it stops there and assigns the read to *Cervus*.

### 8.9 Step 7: Expectation-Maximization (EM) Refinement

**What is Expectation-Maximization (EM)?** EM is an iterative algorithm for estimating parameters in statistical models where some information is missing or uncertain. It alternates between two steps:

- **E-step (Expectation):** Given the current estimates, compute the expected value of the "complete data" (i.e., compute probabilities under the current model).
- **M-step (Maximization):** Update the model parameters to maximise the likelihood of the data given the expectations from the E-step.

In Fillet's context, the "missing information" is which taxon each ambiguous read truly came from. Fillet's EM refinement works in two passes:

**Pass 1 (E-step equivalent):** All reads are classified using flat priors. High-confidence reads (posterior ≥ 0.80) are assigned confidently. Ambiguous reads (posterior < 0.80) are noted.

**Build EM support map (M-step equivalent):** All first-pass assignments that received a taxon (`_build_em_support()` skips only unclassified reads; every read counts, not just the confident ones) are aggregated into an `em_support` dictionary keyed by (sample, taxon): each read adds its full posterior to the taxon it was assigned to, plus half of its posterior (0.5 × posterior) to each ancestor of that taxon. By default the ancestor contribution stops at genus (`[assignment] em_lineage_prior_rank_ceiling = "genus"`), so no support accumulates above genus; with the ceiling disabled it runs up to the root. This is the updated prior: taxa (and genera) with many first-pass reads have high EM support.

**Pass 2 (E-step with updated priors):** Reads flagged as ambiguous (posterior below `em_reclass_posterior_threshold`, default 0.80, or status `conflicted_cross_clade`) are re-classified with the EM support as an extra factor in each candidate hit's `_base_score()`. For a candidate hit on taxon T, `lineage_support` is the largest `em_support` value found along T's own chain of ancestors (T itself, then upward, bounded at genus by default), and `EM_factor = (1 + 0.25 × ln(1 + lineage_support)) ^ w_em`, where `w_em` is the `[weights] em_support` setting (default 0.30). The hit's score is multiplied by this factor, so the boost grows only logarithmically with support (to damp runaway feedback onto an already dominant taxon) and is further softened by the 0.30 exponent. A taxon that received strong support from the first pass therefore gets a boost in the second pass — helping break ties among ambiguous reads in a self-consistent way. (Earlier versions of this manual gave the formula as `base_score × (1 + em_support_weight × em_support[taxon])`; the code does not use that form.) Reads whose own, prior-free evidence is a cross-clade plurality tie keep their tie floor through EM, so the prior cannot break such a tie toward the sample-dense side.

**Why EM matters:** Consider a sediment sample with 1000 reads from *Mammuthus primigenius* (woolly mammoth) and 50 reads that are ambiguous between mammoths and *Elephas maximus* (Asian elephant). In the first pass, the 1000 high-confidence mammoth reads accumulate enormous EM support. In the second pass, the 50 ambiguous reads — which genuinely came from mammoths but happen to be short or fall in a conserved region — are guided to mammoth by the accumulated evidence from their brethren.

Without EM, those 50 ambiguous reads might be split between mammoth and elephant, reducing mammoth's apparent read count and potentially mis-assigning reads. With EM (`em_iterations = 1`, the default), they are correctly recovered.

**`em_iterations = 0`:** Setting EM iterations to zero disables the EM refinement step entirely and processes reads in a single streaming pass without materialising them in memory. This is appropriate for very large files (> 1 GB of reads) where memory is a constraint. What you lose is only the EM refinement itself -- ambiguous reads no longer get a second look informed by the sample's dominant taxa, so a handful of genuinely tied/ambiguous reads may resolve less confidently than with `em_iterations = 1`. Damage-aware scoring does not depend on EM: under `damage_mode = "auto"` a bounded probe of the first reads (`antiquity_probe_reads`, default 50,000) decides whether the sample is ancient and damage-aware scoring is then applied to every read, with or without EM.

### 8.10 Step 8: Lowest Common Ancestor (LCA) Resolution

After scoring and EM, each read has a probability distribution over its candidate taxa. The final assignment follows a **walk-tree** approach inspired by MEGAN's LCA algorithm, extended with posterior thresholds.

`_walk_tree()` in `relic_lca.py` first builds the cumulative support of every node (`_node_support()`: each candidate hit's score is added to its own taxon and to every ancestor up to the root, and `total` is the sum of all candidate scores, so a node's posterior is `node_support / total`). It then walks **downward from the root**, one step at a time, and stops as soon as the next step is not justified:

```
cur = root
loop:
    children = children of cur that carry any support
    if none: stop
    best, second = the two best-supported children
    best_post = support(best) / total
    margin    = best_post - second_post       (second_post = 0 when there is only one child)
    thresh    = threshold for the rank of `best` (+ diversity boost for that rank tier)
    if best_post >= thresh and margin >= min_posterior_margin (default 0.10):
        cur = best          # descend
    else:
        stop                # the call stays at cur
assign the read to cur
```

(An earlier version of this manual described the walk as starting at the leaves and moving upward; the code walks root to leaf and keeps the deepest node that passes every test, which is the same idea seen from the other end but is decided one level at a time, so a failed test at a high rank prevents any deeper call.) The node the walk ends on is the read's call; its posterior is `support(cur) / total`.

The per-rank threshold applies to the child being entered. `min_node_posterior` (0.65 default) is the fallback used for named ranks with no rank-specific value; species, genus and family have their own values (see below). A child must hold at least that share of the read's total probability mass before the walk enters it. If even the first step from the root fails (hits scattered across many distantly related lineages) the walk stays at the root and the read carries no usable taxonomic call; the later safeguards (e.g. the lca_too_broad routes) then report such reads as unclassified rather than assigning them to a named taxon. A read whose own evidence is a cross-clade plurality tie is additionally capped at the LCA of all its candidate taxa (the walk may stop above, never below or beside it).

**Rank-specific thresholds:** Deeper taxonomic levels (species, genus) require higher confidence than higher levels (family, order). With the shipped defaults the thresholds are species 0.78, genus 0.72, family 0.66, order 0.85 and superorder 0.90 (the last two are built into the classifier), and 0.65 for any other named rank (`min_node_posterior`); some named ranks between species and order (e.g. tribe, subfamily, suborder) take the nearest finer rank's value, and unranked nodes resolve theirs as described below. They are configurable per rank in `[assignment]` (`min_posterior_<rank>`). This prevents over-specific assignments at fine taxonomic scales where database gaps and conserved sequences create ambiguity.

**Rank-specific thresholds:** Each rank has its own floor: species 0.78, genus 0.72, family 0.66, order 0.85, superorder 0.90; other ranks use 0.65 (configurable per rank with `--min-posterior-<rank>`). Order and superorder are strict because high-rank calls are where database gaps cause the most false positives, and species is strict because fine-scale calls are where conserved sequences create ambiguity.

**Unranked nodes.** NCBI's taxonomy has nodes with no rank (Boreoeutheria, Eutheria, the rosids). With `unranked_threshold_lookdown_enabled = true` (default) such a node takes the posterior floor of the nearest ranked node below it on the best-supported path, so a broad unranked clade is never easier to accept than the ranked node beneath it; the same look-down applies to the entropy pull-up ceiling. The Robustness spoke of the spider chart resolves unranked calls the same way.

**Cumulative budget for unranked ancestors.** The pull-up walk resolves at most `unranked_threshold_lookdown_max_pullup_rescues` (default 2) unranked nodes per read, counted cumulatively along the walk; a longer run of unranked ancestors (Boreoeutheria, Eutheria, Theria has three) stops at the budget. The cap bounds the entropy pull-up only, not the posterior descent.

**Margin requirement:** An additional `min_posterior_margin` (default 0.10) requires that the winning node's posterior exceeds the second-best competing assignment by at least 10 percentage points. This prevents assignments where two competing taxa have nearly identical support (e.g., 0.38 vs. 0.35 — both below threshold, and assigning either would be misleading).

**Diversity boost:** When a read's own candidate hits come from many distantly related lineages (e.g., mammals, fish, insects all in the same read's hit list), Fillet raises the posterior thresholds used by the walk, which makes a specific call harder and pushes such reads toward a broad ancestor (conserved-locus noise). The boost is computed per tier (`_compute_diversity_boosts()`): `alpha × max(0, n_distinct − min_count)`, where n_distinct is the number of distinct genera, families, orders or classes among the candidate hits and the boost is added to the threshold of nodes at that tier. Shipped defaults: class, family and order alpha = 0.10, genus alpha = 0.0 (off). (An earlier version of this manual said such reads are labelled `__lca_broad__`; that label does not appear in `relic_lca.py`: reads that end up too broad are reported as unclassified through the `lca_too_broad` routes instead.)

### 8.11 Step 9: Coverage and Stacking Metrics

After classification, RELIC measures how evenly the reads of each taxon cover its reference, because genuine DNA spreads across a genome while a false positive piles up in one place.

These reference-relative coverage statistics use the aligned positions reported in the MAF file and are collected in `_interval_stats()` in `relic_lca.py`.

**Key metrics:**

**Stacking metrics — the most important filters for false positive detection:**

- **Stack Excess Score (SES, `stack_excess_score`):** The ratio of the maximum observed stack depth to what would be expected if the reads were uniformly distributed across the reference at the observed coverage. Formally: SES = peak_50bp_window_depth / expected_depth_given_read_count_and_ref_length. A genuine detection where reads distribute across the full genome has SES ≈ 1–3. A stacking false positive — where all reads pile up on one conserved region — has SES >> 10, often in the thousands.

- **Stack Concentration (`stack_concentration`):** Peak stack depth divided by total evidence reads. More intuitive: what fraction of all reads maps to a single 50 bp window? A genuine human mtDNA detection with 1000 reads might have 5 reads on any given 50 bp window (concentration = 0.005). A stacking false positive with 500 reads all on one conserved rRNA position has concentration 0.99.

- **Coverage Gini coefficient (`coverage_gini`):** The Gini coefficient measures inequality of distribution. Applied to coverage: a Gini of 0 means perfectly uniform coverage across all 50 bp windows; a Gini of 1 means all reads stack on a single window. Genuine detections of organisms with complete genomes typically have Gini 0.3–0.7 (some natural variation in coverage depth across genomic regions). Stacking false positives have Gini → 1.

- **`n_covered_windows` and `mean_windows_per_ref`:** How many distinct 50 bp windows are covered at least once, averaged per reference accession. A genuine species-level detection of a 5 kb mitochondrial genome with 200 reads will cover 60–80 of the 100 possible 50 bp windows (mean_windows ≈ 70). A stacking false positive with all reads on one locus has mean_windows ≈ 1–2.

- **`max_per_ref_ses`:** The SES calculated per individual reference accession (not globally across all accessions for the taxon). A species with 50 clean accessions and 1 adapter-contaminated accession may have a low global SES (the 50 clean accessions dilute the stacking signal), but a high `max_per_ref_ses`. This catches stacking in individual references that would be missed by global statistics.

These metrics are used in:
1. The `composite_authenticity` score (see Section 9.2)
2. Optional hard filters (`--ses-combined-filter`, `--ses-combined-max-windows`)
3. The GUI spider chart for visual interpretation

### 8.12 Step 10: UniqWeight in the Classification Step

As described in Section 6.7, each alignment hit is pre-weighted by the uniqueness of the reference region it aligns to. In the `_base_score()` function, the bitscore is multiplied by `h.uniqueness_weight` before normalisation:

```python
bits_factor = clamp((h.bitscore * h.uniqueness_weight) / max(max_bits, 1.0))
```

A hit to a stretch shared across many taxonomic orders receives a weight near 0; a stretch found in one order only keeps a weight of 1. This downweights alignments to conserved loci and upweights alignments to taxon-specific regions.

Per-window uniqueness is weighted by how many distinct taxonomic orders share the window, rather than by raw sequence-sharing count (Section 6.7). UniqWeight is on by default and its index is built automatically during the build stage of a run. It can be switched off (Section 6.7.1); it adds moderate overhead (an index lookup per hit).

### 8.13 Step 11: Blank/Negative Control Integration

If negative control (blank extraction) samples are included in the batch run, Fillet computes a **blank fraction** for each taxon:

```
blank_fraction = (negative_sample_weighted_reads) / (sample_weighted_reads + negative_weighted_reads)
```

`blank_fraction` is count-based: it does not correct for library size. A taxon with blank_fraction > 0.5 is suspected to be a reagent contaminant: it is more abundant in the blank controls than in the sample itself. Such taxa receive a `user_contaminant` flag and are flagged as evidence tier 6 (red X; tier 0 in files made with the c5 or legacy scheme).

A second, depth-normalised rule catches a shallow blank that is heavily enriched per library read but whose raw count stays below the sample's. Each `TaxonSummary` carries `blank_rate_ratio`, the taxon's rate per library read in the pooled blanks divided by its rate in the sample (0.0 when there are no blanks or the taxon is absent from them; capped at 1e9). A taxon is also flagged (tier 6; tier 0 under c5/legacy) when `blank_rate_ratio >= [summary] blank_rate_ratio_reject` (default 3.0) and its pooled blank weighted reads are at least `[summary] blank_rate_ratio_min_blank_reads` (default 3.0; this guard stops chance single-read enrichment in a tiny blank from rejecting a taxon). Set either key to 0 to disable it (0 for the ratio disables the rule; 0 for the guard disables only the minimum). Both are conservative heuristics and are not calibrated on real data, because no validation run has blanks. The blank-control samples themselves are shown as tier 5 (triangle on screen; legacy badge column ○, pch 1, in every scheme), and the GUI's multi-sample tier roll-up skips negative-control samples (`TaxonSummary.is_negative_control`).

This metric requires that blank/negative control samples be labelled in the batch metadata sheet's `is_control`/`control_type` columns (`is_control=TRUE`, with `control_type` one of `field_negative`/`lab_negative_extraction`/`lab_negative_library`/`lab_positive`) — there is no separate `--negative-samples` CLI flag. It is one of the strongest signals of contamination available.

### 8.14 The Giraffe Example: LCA Pulling at Different Levels

The "giraffe problem" is a classic illustration of why LCA resolution is necessary and why threshold-setting matters.

**Scenario:** An ancient sediment sample from sub-Saharan Africa contains DNA from *Giraffa camelopardalis* (northern giraffe). A read is extracted and aligned to the reference database. It produces the following hits:

```
Giraffa camelopardalis (northern giraffe):   bitscore 145
Giraffa tippelskirchi (Masai giraffe):       bitscore 142
Okapia johnstoni (okapi):                    bitscore 89 -- removed, below 80% of the best hit (116)
```

The okapi alignment is dropped by the 80-percent-of-best-hit filter before any scoring, so only the two giraffes remain. Their posteriors are almost equal (about 0.51 and 0.49), and each is below the species floor (0.78). Neither can be confidently assigned at the species level.

The LCA of *G. camelopardalis* and *G. tippelskirchi* is the *Giraffa* genus, which holds both posteriors (0.51 + 0.49 = 1.00). Walking down from the root, the walk reaches the genus node with posterior 1.00 ≥ 0.72 (the genus floor); the next step fails, because the best species (0.51) is below the species floor and the margin between the two species is only 0.02 → **assign to *Giraffa* genus.**

**Result:** The read is assigned to genus *Giraffa* with posterior 1.00. This is the right answer: we cannot distinguish the two giraffe species without longer reads or more sequence data, but we can confidently say the genus is correct.

**What would best-hit do?** Assign to *G. camelopardalis* with no uncertainty expressed, even though *G. tippelskirchi* was nearly as good. This would give a misleadingly precise but potentially wrong species-level call.

**What would naive LCA do (without posteriors)?** MEGAN's default LCA assigns to the LCA of *all* hits above a bitscore threshold. If okapi had passed a plain bitscore threshold, a naive LCA would have pulled the read to the family Giraffidae, which is too conservative. Fillet's posterior-weighted LCA filters weak hits first and then climbs only as high as needed to clear the floor, preserving genus-level resolution.

### 8.15 Post-hoc Soft-Clip Damage Recovery (opt-in)

**Source file:** `src/fillet/damage_recovery.py`, wired into `relic_lca.py`'s
`_best_hit_damage`/`_hit_details`/streaming loops.

**When it applies.** The problem described below is a property of LOCAL alignment
(`lastal -T 0`). Fillet's default alignment is whole-read (`lastal -T 1`, Section 7.2a),
which does not clip read termini, so under the default there is little or nothing for this
feature to recover. It remains opt-in (off by default) and is relevant only for runs made
with `--no-last-whole-read`. The magnitudes quoted in this section (1.3x to 5x score
increases, 1.5-3% reassigned reads, threshold crossings) were measured on local
alignments and do not describe default-mode runs.

**The problem it fixes (local alignment only).** LAST's local alignment, combined with Fillet's damage-aware
scoring matrix, makes it structurally near-impossible for the first 1–3 aligned positions
of a hit to contain a mismatch — a property of Smith-Waterman local alignment itself, not
a bug. In practice this means a read's real terminal deamination damage (the C→T/G→A
substitutions Section 7.5's damage-aware matrix is built to reward) is very often
soft-clipped *out* of the alignment before Fillet ever sees it, so every damage-reporting
consumer under-reports terminal damage for reads with a clipped terminus.

**The fix.** When enabled, Fillet reconstructs the clipped columns after alignment,
strictly for damage *assessment* — never for classification. It uses two things already
available at classification time:

- the read's own original (untrimmed) sequence, and
- the true flanking reference bases, fetched via `blastdbcmd -entry_batch` against a real
  NCBI NT BLAST+ database (**not** the Fillet-built LAST subset database used for
  alignment — a separate, full NT BLAST+ copy must be available on disk).

The recovered (extended) query/subject strings are fed into the damage-scoring functions
(`compute_read_damage`, `compute_damage_pattern`, the interior-window background estimate)
in place of the aligned-only strings. **Production alignment itself (`lastal -T 1` by default) — `lastal`, the aDNA
scoring matrix, and the classification/candidate-selection code paths — is never touched
or re-run.** The GUI's Damage panel, damage plots, and the SQLite viewer all pick up the
recovered values automatically (stored as `qseq_ext`/`sseq_ext` alongside the original
`qseq`/`sseq` in `alignment_evidence_json`, falling back to the original values when
recovery didn't apply to a given hit).

**Two safety mechanisms** guard against manufacturing false damage signal from clips that
aren't really deamination:

1. **Length cap** (`max_clip_recover`, default = `n_terminal_bases`, i.e. 5). A clip is
   recovered in full if its length is within the cap, or not recovered at all if it
   exceeds it — a binary per-side decision, not a partial window. Real-data measurement
   found 1–3bp clips are 2–4x damage-enriched, while ≥6bp clips are not more enriched than
   background. The cap's real effect on real production data: measured ≥6bp clips still
   have a *low* non-damage mismatch rate against their true reference flank (0.00–0.036,
   not the ~0.5 a genuine adapter/chimeric tail would show) — so on this data, long clips
   mostly carry real homology/damage signal, not junk. The cap is kept anyway as the
   conservative choice: it trades away some real signal in exchange for protection against
   the cases (e.g. residual library adapter) where a long clip is *not* real homology.
2. **Identity sanity check** (`max_other_mismatches`, default 1). A recovered flank is
   only trusted if it has no more than this many non-damage-explained mismatches (anything
   other than ref-C/query-T at the 5′ end, ref-G/query-A at the 3′ end) against the true
   reference flank; otherwise it's dropped and that side falls back to aligned-only.

**Known limitation — short adapter remnants.** Neither mechanism reliably catches a 1–3bp
adapter/library remnant that survived upstream trimming: the identity check is *provably*
vacuous at a 1bp recovered clip (a single base can have at most one mismatch, so the check
can never fire), and 1bp is also the single most common recovered clip length (~30% of
recovered sides on real data). This is not unique to Fillet — it matches known practice
for other post-hoc aDNA damage tools — but it means upstream adapter trimming (`fastp` or
equivalent, see Section 4.1) is load-bearing for this feature's accuracy on **real**
(non-simulated) data. Simulated validation data generated without adapters at all (e.g.
gargammel output) cannot exercise or reveal this failure mode.

**Completeness.** Not every flank request resolves — roughly 6–7% do not on real
production data, almost entirely because the requested accession resolves to an
unrelated/wrong record (or fails to resolve at all), a real, separate NT BLAST+ database
integrity issue that Fillet's own defline/range/strand/length checks correctly detect and
reject (see below) rather than silently accepting. NCBI NT's own deduplication of
byte-identical sequences under one shared record (several accessions merged onto one OID)
is *not* a meaningful contributor to this residual rate: Fillet parses the actual returned
range and strand directly off the record's primary defline token and matches it exactly
against every pending secondary-accession request's own requested range/strand, which
resolves this class essentially completely — measured 100% of the merged-identical-class
requests still unresolved on two independent real production slices (66/66 total,
individually verified against independent whole-sequence ground truth). Pass `--verbose`
to a classify run with recovery enabled to see the per-sample resolution rate
(`damage-recovery flank resolution N/M requests (P%)`) — a DB-path misconfiguration or an
NT-snapshot mismatch that silently drops this rate to near-zero would otherwise look
identical to "recovery is on and working."

**A real, but correctly rejected, database risk.** `blastdbcmd` can occasionally resolve a
requested accession to a completely unrelated record (a real, observed behavior of the
underlying NT BLAST+ database — not something Fillet can fix from this side). Fillet's own
defensive checks (defline must exactly match the requested accession *and* range, and the
returned sequence length must exactly match the requested range length) correctly detect
and reject this class of mis-resolution before it can ever be spliced into a damage
estimate; no case of it has been observed to slip past this fix.

**What this changes for a real, ancient/damaged sample.** This feature is scoped to damage
*assessment*, but that does not make its effect "reporting-only" in every sense:

- Recovering previously-clipped-out damage signal can correctly move a sample's whole-
  sample `mean_damage_score` across the `ancient_damage_threshold` (default 0.05), flipping
  `is_ancient` from `False` to `True`. When that happens, the pre-existing (unmodified by
  this feature) antiquity-aware candidate-widening and damage-corrected-pident logic
  activates for the first time on that sample, which measurably reassigns a real minority
  of reads — roughly 1.5–3% across several independently-tested real slices of real
  damaged production data (Yukon garg_up_damage, 3 different regions of the same file).
- Independently of `is_ancient`, a taxon's `composite_authenticity` score can cross the
  `min_composite_authenticity` output floor once its damage evidence is correctly
  recovered — causing a previously-filtered/invisible taxon to newly appear in a run's
  final output, even with candidate-widening switched off entirely.

Both of these are intended, correct consequences of fixing an under-reporting bug — not
defects — but they mean this feature is not purely cosmetic on a genuinely ancient sample.

**How large is the real-world effect?** It varies — knife-edge-close cases are common, not
the exception. Independent real-data testing (multiple slices of the same production
Yukon dataset) found mean-damage-score increases ranging from roughly 1.3x to 5x depending
on which reads were sampled, with the post-recovery value landing anywhere from just below
to a few percent above the antiquity threshold. One region of the same file flipped
`is_ancient` when tested at one sample size and did *not* flip when tested at a smaller
sub-sample of the same region. **There is no fixed multiplier and no guaranteed direction
for a given sample** — recovery reliably restores lost damage signal, but whether that
signal crosses a given downstream threshold (antiquity, composite-authenticity floor, or
an evidence-tier evidence-line boundary — see Section 9.3) depends entirely on how
close that specific sample already was to it and exactly which reads / how much of the
file were sampled.

Deliberately not documented here: an exact multiplier or crossing-margin tied to one
specific named slice/byte-offset/sample-size combination, as if it were a fixed,
reproducible property of that slice. Near a knife-edge threshold this is fragile enough
that two independent, careful attempts to re-measure what was intended to be the exact
same slice against the exact same code have, in practice, reached opposite `is_ancient`
conclusions (most consistent with a transient measurement/environment artifact, not a real
code or configuration difference — see `damage_recovery.py`'s module docstring for the
investigation). That disagreement is itself informative: treat this feature's real-world
effect as genuinely sample-composition-dependent, not as a citable fixed number for any one
region of any one file.

**Evidence-tier movement mechanism.** When a taxon's evidence tier moves after
enabling recovery (e.g. tier 4 → 3, or tier 3 → 2), this is driven by `mean_damage_score`
crossing the tier-2 evidence-line threshold (`authenticity.damage_tier2`, default 0.02),
which adds one line to that taxon's `n_support_lines` count — which then crosses the
`n_support_lines` count boundary for tiers 3/2 (see Section 9.3). It is generally **not**
the tier-1 gate's own `damage_tier1=0.05` threshold, which additionally requires
`n_support_lines >= 4` and is reached far less often.

**Configuration** (`[damage.recovery]` in a config TOML; all keys optional):

```toml
[damage.recovery]
# blastdb_dir = "/data/ncbi-nt/nt"  # unset = feature disabled
db_name = "nt"                # BLAST+ database name (matches builddb.py's default)
max_clip_recover = 5          # defaults to n_terminal_bases when unset
max_other_mismatches = 1
batch_size = 20000
blastdbcmd_timeout_sec = 180.0
```

Unset `blastdb_dir` (the shipped default) leaves this feature fully off — a structural,
not just empirically-observed, no-op: every streaming call site keeps its original,
untouched per-read code path when no recoverer is configured.

### 8.16 Calibrated Defaults for Whole-Read Alignment

Fillet aligns whole reads by default (`lastal -T 1`, Section 7.2a), so every read is scored over its full length and
terminal damage stays visible. With whole-read scores a read can tie, or nearly tie, with hundreds of references in
another lineage. Two settings handle this, and both are ordinary Fillet defaults calibrated for whole-read LAST.

**Above-genus outside-best-hit floor margin** (`[assignment] outside_best_hit_floor_above_genus_min_score_margin`,
default `0.0`). The outside-best-hit floor (Section 8.10) raises a call to the LCA of the call and the best alignment
that lies outside the called lineage when that alignment scores at least as well as the best alignment inside it, plus
a margin (`outside_best_hit_floor_min_score_margin`, 5.0 bitscore). This separate margin applies only to calls above
genus rank (family, order, class, clade and higher). At `0.0` a high-level call that excludes an equally good (tied)
alignment is raised to the LCA of the call and all tied outside hits, so a read that the weighted walk placed in a clade
only because many references of that clade tied with the true source is no longer reported there. Species and genus
calls keep the 5.0 margin, so exact-species calls are not affected. `-1` uses the shared 5.0 margin for every rank.

**High-rank composite gate** (`[summary] min_composite_authenticity_v2_high_rank`, default `0.60`, with
`composite_high_rank_min_lca_above_fraction`, default `0.25`). The composite gate (Section 9.2) judges internal rows
above genus rank by `composite_authenticity_v2` against 0.50 (0.35 for the last surviving row of a lineage). Rows that
mostly collect plurality calls, meaning that at least 25% of their direct reads have a candidate LCA strictly above the
row, and that sit above order rank (superorder, class, subclass, clade, phylum and higher), must pass 0.60 instead.
Rows below the bar are removed and their reads roll up to the nearest surviving ancestor. `0.0` switches this clause
off.

**How they interact.** The floor works on reads: a read whose tied best hit lies outside the called lineage is raised
before the row statistics are computed. The gate works on rows: a high-rank row that still collects mostly
plurality calls must carry stronger evidence to be reported. Under whole-read alignment, saturated damage terms let such
rows pass the 0.50 bar, which is why the stricter bar exists; the two settings are calibrated together and the
`plurality_collector_*` clause (default off) is redundant when the floor is on.

**Calibration.** On the four simulated validation regions the combination reduced false-positive reads (Patagonia
FP_moderate 2,986 to 347, Western Europe 888 to 355, Ontario 348 to 206) while the number of exact-species calls was
unchanged and the number of correct-or-near reads rose (+2,595 / +487 / +109 / +59). Mean TAS-FN moved by at most 0.008,
because some correct high-level rows (for example Glires carrying ground-squirrel reads) are also held to the stricter
bar and their reads move up one rank. The effective values are recorded in `00_RUN_INFO.json`
(`config_non_default._effective_calibration`). A `--config` file can change any of them (Section 15.6 lists the
rationale for each default).

---

## 9. Stage 5 — Authenticity Assessment and Tiering

**Source file:** `src/fillet/relic_lca.py`  
**Key function:** `summarize_assignments()`

After classification, every assigned taxon receives a suite of quality metrics and an overall **evidence tier** — a multi-proxy assessment of how likely the detection is to represent a genuine biological signal rather than contamination, a false positive, or a database artefact.

### 9.1 Why Authenticity Matters Beyond FP/FN Rates

A classification system that minimises false positives at the expense of false negatives is not useful for archaeology or palaeontology. Conversely, a classifier that reports every possible organism with low confidence is also useless — researchers need to know which detections to trust enough to build a species-presence/absence interpretation on.

The evidence tier system provides a structured, multi-line-of-evidence assessment that integrates:
- Statistical evidence from the alignments themselves (posterior, coverage)
- Physical evidence of genuine antiquity (DNA damage)
- External contextual knowledge (fossil records, ecology, palynology)

This approach is analogous to how a archaeozoologist would evaluate a bone identification: the primary evidence (morphological characteristics) is weighted alongside contextual evidence (site stratigraphy, associated fauna, zooarchaeological expectations).

### 9.2 The Composite Authenticity Score

The composite authenticity score is a single number between 0 and 1 (higher means more likely genuine) that combines eight signals. Coverage breadth carries the most weight, followed by how evenly the reads cover the reference and how many reads there are; damage, posterior and stacking carry little, because single-locus false positives often have a high posterior too.

Technically, `composite_authenticity` is a weighted combination of those eight signals (`_composite_authenticity()` in `relic_lca.py`). These weights were calibrated to maximise separation between true and false positive taxa: the composite score achieves an AUROC of 0.71 for TP/FP separation, compared to 0.54 for an unweighted, equal-contribution combination of the same signals:

```python
composite = (
    0.04 × posterior           # How well does the LCA fit?
    + 0.03 × windows           # mean_windows_per_ref (log scale)
    + 0.20 × gini_uniformity   # 1 - Gini coefficient (uniform coverage)
    + 0.06 × ses_uniformity    # 1 / stack_excess_score (low stacking)
    + breadth_w × breadth      # best_reference_breadth; breadth_w = 0.29 + 0.15×(1 - damage_w)
    + 0.15 × damage_w × damage # mean_damage_score, scaled by damage_w
    + 0.05 × per_ref_ses       # 1 / max_per_ref_ses (per-accession stacking)
    + 0.18 × reads_log         # log10(evidence_reads)-based statistical support
)
```

Each of the eight components is clamped to [0, 1] before weighting. The weights reflect empirically observed importance: **breadth is the strongest discriminator** between true and false positives (breadth_w alone is 0.29–0.44 depending on damage_w, making it the single largest term), followed by coverage evenness (0.20) and read count (0.18). Damage adds a small, nearly constant amount to most taxa, so it separates little on its own. Posterior and stacking-based SES carry small weights (0.04 and 0.06) despite being the more "intuitive" quality signals, because single-locus false positives often have a high posterior too.

**How the score gates the output (defaults).** A taxon whose composite score is below 0.20 is removed from the results. Above genus rank, a second, length-aware variant of the score is also checked: the taxon is removed if that variant is below 0.50, or below 0.35 when the taxon is the last surviving one of its lineage. Species and genus taxa are judged by the main score only. A removal that would leave reads without any surviving ancestor is cancelled, and the reads of a removed taxon roll up to the nearest surviving ancestor.

In configuration terms: the thresholds are `min_composite_authenticity` (CLI default 0.20), `min_composite_authenticity_v2` (0.50) and `min_composite_authenticity_v2_leaf` (0.35); the length-aware variant is always reported as `composite_authenticity_v2`, and `composite_version = "1"` restores the main-score-only gate (Section 15.6).

**Damage weight scaling:** For short-reference kingdoms (fungi ITS, protist 18S), reference sequences are only ~500–1500 bp. It is difficult to accumulate meaningful damage signal on such short references. The damage weight (`damage_w` above) is scaled down for these kingdoms (`composite_damage_weight_fungi` config parameter), and the freed weight (`0.15 × (1 - damage_w)`) shifts to the breadth term rather than being dropped.

### 9.3 The Evidence Tier (T1-T6)

The evidence tier assigns each taxon to one of six categories, **T1 (strongest overall support: every assessable line met, including the taxon's own damage where it can be judged) to T5 (weakest), with T6 = flagged**, from a yes/no tally of **evidence lines**. It is shown as a small "T#" badge with an "n/N" label (lines met out of lines assessed) in the upper right corner of the spider chart, as a badge on the tree, and in the `authenticity_tier` column of the taxon summary. It is **not** an authenticity verdict: the authenticity read-out is the spider chart's A score, and classification quality is C. The tier is a display and output-selection number only; nothing in classification or gating reads it, so changing the scheme never changes which reads or taxa are called.

**Provisional.** The default scheme, `c6` (set by `[authenticity] tier_scheme` in the configuration), was calibrated on simulated benchmark data. Treat it as provisional until it has been validated on real data (blank controls, UDG-treated libraries, sediment). The previous scheme `c5` (T0-T5, flagged = T0) and the seven-line `legacy` scheme stay selectable. Each file records its scheme and thresholds in the run parameters, and the GUI quotes the file's own scheme: in a file made with `c5` or `legacy` the flagged category is still **tier 0**: the spider chart's tier chip reads T0 and its tier text uses the file's own `c5` / `legacy` wording; the tree badge and the Analysis-tab charts draw it with the same red cross and colour as T6 (the Analysis charts label it T6). In a `c6` file it is tier 6.

**Scheme c6: lines that mirror the spokes.** One evidence line per RELIC spoke, plus ecological plausibility. Only the lines that *can be assessed* for the taxon count, so a missing blank control or a missing regional table is never held against it. Each line asks of the spoke's own quantity whether it passes a threshold:

1. **Damage** - met when the taxon shows damage above the background (the per-taxon damage test of the A score); unmet when it is clearly less damaged than the rest of a damaged library; not assessed when the evidence is inconclusive, mixed, unmeasurable, or the library is undamaged or UDG-treated.
2. **Coverage** - the displayed Coverage spoke value (see "Coverage display value" below) is at least `c5_min_coverage` (0.40). A stacking warning (`stacked_locus_warning`, `high_ses_warning`) makes this line **unmet** (stacking is part of the Coverage spoke, so there is no separate stacking line); not assessed when the file has no coordinate evidence for the taxon.
3. **Posterior** - mean posterior at least `c5_min_posterior` (0.90).
4. **Direct reads** - at least `c5_min_direct_reads` (50) reads assigned directly to the taxon itself (not the cumulative reads of its descendants that the Reads *spoke* uses).
5. **Blank ctrl** - only when the run has a blank control: blank fraction at most `c5_max_blank_fraction` (0.10) and no blank veto on A.
6. **Robustness** - the Robustness spoke value is at least `c6_min_robustness` (0.70; it was 0.60 in the first version of this scheme).
7. **Identity** - the (damage-corrected) Identity spoke value is at least `c6_min_identity` (0.70); judged **only at species rank (and below)**, so genus and higher nodes leave this line out.
8. **Ecological plausibility** - met when the regional table (extant, fossil or curated) supports the taxon, or the pollen or fossil support table does (the support bonus stays on this line); unmet when the plausibility step judged the taxon implausible; every other state (neutral, no record, not checked, no table) is not assessed.

With *m* lines met and *u* unmet among the *n* assessable ones: **T1** u = 0 and n >= `c6_min_lines_for_t1` (5); **T2** m >= 3 and either u = 0 (for example fewer than five lines assessable) or u = 1 where the unmet line is **Coverage with a moderate shortfall**: the Coverage spoke value is still at least `c6_t2_min_coverage` (0.25; the Coverage line itself needs 0.40); a stacking warning (a stacked-locus or high-SES warning) never gives T1, and it is treated as such a moderate shortfall **only for a taxon ranked above species** (`c6_stack_above_species_t2` = 1): a genus, family, order, class, clade or pooled unranked node whose only unmet line is the stacking warning, with a displayed Coverage still at least 0.25, is **T2**; a taxon at species rank or below (species and every NCBI rank below it: subspecies, strain, isolate, varietas, forma, forma specialis, serotype, serogroup, biotype, pathogroup, pathovar, genotype, morph, subvariety; an unranked node resolved to species counts as species; `species group`, `species subgroup` and `subgenus` count as above species) stays strict and is **T3** at best. **Any other unmet line (Posterior, Reads, Robustness, Identity, Blank, ecology) or a deeper coverage shortfall gives T3**; **T3** u <= 2 and m >= 2; **T4** m >= 1; **T5** none met. (T3 is stated as "at most two unmet" so that a taxon with fewer lines is never ranked below one with more unmet lines.) In plain words, and as intended by the design: **T1 strongly supported; T2 very likely present; T3 likely present; T4 potentially present; T5 possibly present, interpret cautiously; T6 flagged as likely contamination / blank-associated.** The T2 and T3 labels are deliberately **reason-neutral**, because the tier can also be set by the damage gate (an undamaged or UDG-treated library caps at T2, inconclusive or mixed damage at T3) rather than by the lines: the GUI shows the actual reason beside the label (for example "capped at T2: undamaged library" or "unmet: Coverage 0.31 < 0.4"), and blank-control rows read "blank control (not graded)". **T6** is decided first and is unchanged from the old T0: user-marked contaminant, blank fraction above 0.5, or a blank rate ratio at or above `blank_rate_ratio_reject` with at least `blank_rate_ratio_min_blank_reads` blank reads. The Robustness and Identity thresholds, and the T2 rule, were chosen from the benchmark data; they are provisional until validated on real data.

**Coverage display value (stacking penalty and depth evenness).** The Coverage value shown on the spoke, used by the Coverage line, by the T2 floor and by C, is the raw spoke value (spread, gap and breadth of the reads on the reference) multiplied by two factors, both display-and-tier only (no read assignment, posterior or call reads them; switch each off in `[authenticity]` to get the unadjusted value):
- **Stacking penalty (only when a stacking warning fires).** displayed = raw x (0.70 - 0.40 x severity) (`c6_stack_cov_penalty`, `c6_stack_cov_factor_max` 0.70, `c6_stack_cov_factor_min` 0.30). Severity (0 to 1) = log10(SES / 2000) / log10(50), clamped (`c6_stack_sev_ses_lo`, `c6_stack_sev_ses_span`), from the stack excess score; it is 1 when fewer than 3 distinct windows per reference are covered (`c6_stack_sev_low_windows`). Example: New Zealand *Lactiplantibacillus* (genus), SES 2,065 (just over the warning bar) and a raw Coverage 0.94, is shown with Coverage 0.65 and C 0.86 (was 0.97). Taxa without a warning are not touched by this factor.
- **Depth-evenness term (all taxa).** displayed x (1 - 0.20 x s), where s = clamp((G - 0.45) / (0.85 - 0.45)) and G = `gini_occupied`, the Gini coefficient of the 50 bp-bin read depth over the bins that have reads (`c6_even_penalty`, `c6_even_gini_lo` 0.45, `c6_even_gini_hi` 0.85, `c6_even_factor_min` 0.80). G at or below 0.45 leaves Coverage unchanged, so an evenly covered taxon is never lowered; the lowest multiplier is 0.80. Example: New Zealand *Anomalopteryx didiformis* (G 0.67, not warned) goes from 0.92 to 0.82: its depth is spiky, which lowers the Coverage score a little without invalidating the taxon. In the benchmark this changed the tier of no taxon (it moved 71 unwarned taxa's Coverage value, 35 of them by more than 0.05).
The optional `c6_stack_ses_above_species` (default 0 = off) would apply a higher SES bar to the stacking warning for taxa above species rank; the in-sample SES distributions by rank are in the `default_config.toml` comment. These settings are recorded with the run; a file written before they existed is shown without them.

**The damage gate (c6 and c5).** Damage can only lower a tier, never raise it: a taxon clearly less damaged than its library is capped at T`c5_cap_below_library` (4); inconclusive or unmeasurable damage is capped at T`c5_cap_inconclusive` (3; the displayed line says "in a damaged library" only when the library really is damaged, and files without stored counts are always "inconclusive"); in a library with no damage, or a UDG-treated one, damage cannot be judged and no taxon can be better than T`c5_cap_undamaged_library` (2). A T1 is reachable in a damaged library without a blank control or a regional table, provided at least five lines can be assessed.

**What T1 does and does not mean.** T1 means every evidence line that could be assessed is met: strong support, not a guarantee. A call to a near-identical sister species can meet every line, so a T1 taxon can still be the wrong species; check the reference it matched and the ecological badge. No taxon reaches T1 in an undamaged or UDG-treated library (T2 is the ceiling). In the simulated benchmark T1 held about a third of the taxa and half of the direct reads, with, before the T1 guard, 3 false positives among 463 T1 taxa (0 of 459 with the guard, which was fitted on the same libraries). The thresholds are provisional until validated on real data. Benchmark precision per tier is in Appendix A; the older c5 and legacy schemes are in Appendix B; the plain-language version of this section, with the symbol tables, is [docs/READING_RESULTS.md](docs/READING_RESULTS.md).

**The T1 guard (`c6_t1_guard`, default on; wizard: Advanced page, "Tier 1 guard").** A species-level row (species, subspecies or strain) that would be T1 is capped at **T2** when either (a) its ecological-plausibility category is exactly `genus_only_neutral` (the regional or fossil table has the genus but no species-level record), or (b) a same-family sister species or genus of the same sample has at least `c6_t1_guard_sister_ratio` (20) times its direct reads and its median fragment is at least `c6_t1_guard_frag_diff_nt` (7) nt shorter than the sister's (a rare relative's short reads standing in for an abundant sister). The rule changes only the tier shown and exported: no read assignment, call or count changes. The reason is stored per taxon in the `tier_guard_reason` column (empty when the guard did not fire) and shown as "capped at T2: ..." in the node details, tooltip and explainer. It never fires without a regional table or when plausibility was not run (part a needs the category to be present), when a median fragment length is not recorded, or above species rank; part (b) needs the taxonomy and the other taxa of the same sample. Set `c6_t1_guard = false` (wizard toggle off) to reproduce unguarded tiers: with the guard off the tiers and the read assignments are identical to the previous build (the output files are not byte-identical, because they gain the `tier_guard_reason` column, empty with the guard off, and record the four `c6_t1_guard*` keys among the run parameters). The rule was chosen after the fact on the simulated benchmark rows (in-sample): over the 14 final libraries it capped 4 of 463 T1 taxa, all three T1 false positives (Albizia odoratissima, Elephas maximus, Lasiorhinus krefftii) and one true positive (Carex gibba, which stays in T2). Benchmark tables in this manual are given without the guard unless stated; see `docs/READING_RESULTS.md`.

**Crosswalk to MetaMerge support levels.** MetaMerge reports six support levels in the same order; the bases differ (MetaMerge uses metaDMG damage, lineage support and blank overlap across libraries, whereas Fillet counts per-taxon evidence lines within one run), so the correspondence is of order and meaning, not of numeric agreement:

| Fillet evidence tier | Meaning | MetaMerge support level |
|---|---|---|
| T1 | strongly supported | Very high confidence |
| T2 | very likely present | High confidence |
| T3 | likely present | Supported |
| T4 | potentially present | Tentative |
| T5 | possibly present, low support; interpret cautiously | Weak support |
| T6 | flagged as likely contamination / blank-associated | Blank-associated |

| Tier | Badge | Meaning (scheme c6) |
|---|---|---|
| 1 | hexagon | every assessable line met, and at least 5 lines assessable |
| 2 | pentagon | at least three met and nothing unmet except possibly a moderate Coverage shortfall; also the cap for an undamaged or UDG-treated library |
| 3 | square | at most two lines unmet, at least two met |
| 4 | diamond | at least one line met (also the cap for damage clearly below the library's) |
| 5 | triangle | no line met: detected, nothing else |
| 6 | X | flagged (blank fraction above 0.5, high blank rate ratio, or marked as contaminant) |

**An important nuance:** The tiers are display and selection aids, not a detection call. A taxon with a poor tier is not necessarily absent — it may be genuinely present but poorly represented in the database, too fragmented to accumulate damage signal, or modern. The tiers are tools for selecting which detections to highlight in a publication, not a binary present/absent call.

### 9.4 Fossil Occurrence Support

The fossil support feature cross-references each detected taxon against a user-supplied table of known fossil occurrences. This represents the integration of palaeontological prior knowledge directly into the classification workflow.

**How it works:** The user provides a TSV file with taxon names or taxids and associated evidence strings (e.g., `"Mammuthus primigenius; fossil tooth; 35,000 BP; NWT, Canada"`). Fillet's `summarize_assignments()` function checks each detected taxon — and all its taxonomic ancestors — against this table. A match adds the fossil support evidence line (line 7 of 7) to the tier count and records the evidence text in `fos_evidence_text`.

**Per-sample fossil support:** For batch runs with multiple sites, users can supply per-sample fossil tables (keyed by sample ID), allowing site-specific palaeontological priors. A taxon with a local fossil occurrence 2 km away receives different weight than one only known from 500 km away.

**In the GUI:** The `fos_evidence_text` field is displayed in the taxon detail panel and can be used to inform filtering decisions.

### 9.5 Ecological and Palynological Support

Two analogous evidence lines integrate ecological and palynological knowledge:

- **Ecological support** (`eco_support`): The regional-taxa (plausibility) table maps taxa to how well supported they are in the site's region (native, nearby, broad; Section 13.2.3). A taxon whose own row, or the row of an ancestor up to genus, is at "nearby" tier or better is flagged as ecologically supported; the minimum tier is configurable (`eco_support_min_tier`). A family-or-higher row cannot confer it.
- **Palynological support** (`pal_support`): The user provides a set of taxon names/ids found in the associated pollen record from the same sediment core or adjacent profile. Taxa matching pollen records receive palynological support.

These are supplied via CLI flags or the batch configuration file and are particularly powerful for ancient lake sediment studies where pollen records often exist for the same core.

### 9.6 Confidence Tiers (HIGH / MEDIUM / LOW)

Separate from the evidence tier, Fillet assigns a **confidence tier** that summarises evidence quality in a way end-users can immediately apply as a filter:

| Tier | Requirements |
|---|---|
| HIGH | at least 10 reads, under 5% of them in any one 50-base window, reads spread over at least 5 regions per reference, no warnings |
| MEDIUM | at least 3 reads, under 15% of them in any one 50-base window, reads spread over at least 2 regions per reference |
| LOW | Anything else |

The confidence tier is designed for the GUI's default display: by default, Fillet shows all taxa but visually highlights HIGH confidence detections.

### 9.7 Damage Detection: The "Smile Plot" and What It Measures

The **damage panel** in the Fillet GUI displays the classic aDNA damage pattern: the fraction of reads showing C→T substitutions at each position from the 5′ terminus (and G→A from the 3′ end).

`compute_damage_pattern()` in `relic_lca.py` computes this by iterating over all aligned read pairs for a taxon and counting the fraction of reads where position i (counting from the 5′ end) shows a T in the query versus a C in the reference.

For a genuinely ancient detection, the expected pattern:
- Position 1 (terminus): 15–50% C→T rate
- Position 2: 10–30%
- Position 3: 5–15%
- Positions 5+: background rate (typically 1–3%)
- Mirror pattern at 3′ end (G→A)

This creates the characteristic "smile" shape — high rates at both ends, falling to background in the interior.

### 9.8 The Estimated Damage Rate

The `estimated_damage_rate` field in `TaxonSummary` is a separate, EM/Bayesian-derived deamination-rate estimate, populated only via the experimental Bayesian classifier path (`relic_lca_bayes.py`, part of the dormant Bayesian-classifier feature) — it stays at its default `0.0` in a standard run. The field actually used by the evidence-tier logic is `mean_damage_score` (see §10.1).

**Important distinction:** `mean_damage_score` is not a single-position rate. Each read's own contribution is already a *combined* score — the average of that read's 5′ C→T rate and 3′ G→A rate, each computed across a 5-position terminal window (`compute_read_damage()`, not a single 0.0/1.0 value keyed off position 1 alone). `mean_damage_score` is then the mean of that per-read combined score across all reads assigned to the taxon.

**Scale depends on the alignment mode, and so does `damage_mode = "auto"`.** The per-read score is computed from the alignment's terminal window. Under the default whole-read alignment (`lastal -T 1`) that window contains the deaminated terminal mismatches (aligned C>T at read positions 0-4 in a simulated test: 19.5/12.7/9.2/5.9/4.3% against true 18.3/11.4/7.2/4.6/3.2%); under local alignment (`-T 0`) the terminal positions were clipped (0% at positions 0-1) and the score read low. `damage_mode = "auto"` takes the mean `damage_score` of assigned reads with a computable score (first `antiquity_probe_reads` = 50,000 reads, then re-checked after the first pass) and treats the sample as ancient if it exceeds `ancient_damage_threshold` (0.05, unchanged). A damaged full Yukon library measured 0.0136 under local alignment (auto: modern) and 0.0665 under whole-read alignment (auto: ancient). Damage-aware candidate widening, damage-corrected identity and the damage-adjusted quality factor are therefore active for damaged libraries in default runs, and damage values from earlier local-alignment runs are not comparable.

**The `auto` margin is thin for bacteria-heavy damaged libraries.** Measured under whole-read alignment, the per-read mean of bacterial taxa in a damaged library is about 0.07 (pooled terminal rate 0.09-0.10) against the 0.05 threshold, eukaryotes about 0.12, and a weakly damaged library with a pooled rate of 0.07 has a mean of about 0.05. Such a library can therefore flip to "modern" under `auto`; set `damage_mode = "ancient"` explicitly if you know the library is damaged. The threshold itself is unchanged.

**The ancient/modern decision is made per library, and is recorded.** The classifier's damage-aware ("ancient") mode is a per-library state, not a property of the whole run. It is decided in one of these ways, and the way is stored with the result:

| Recorded method | Meaning |
|---|---|
| `forced:ancient`, `forced:modern` | `damage_mode` was set explicitly (run-wide with `--damage-mode`, or for one library with the batch-metadata column `damage_mode`). |
| `udg:full` | `damage_mode = "auto"` and the library is marked fully UDG-treated, which is always scored as ancient. |
| `probe` | `auto`: the mean `damage_score` of the first `antiquity_probe_reads` (50,000) reads was above `ancient_damage_threshold`; the probed reads were then re-scored in ancient mode. |
| `whole-sample` | `auto`: the probe did not cross the threshold but the mean over the whole first pass did. |
| `first-pass` | `auto` with the probe disabled (`antiquity_probe_reads = 0`): decided from the whole first pass. |
| `probe:below-threshold`, `first-pass:below-threshold`, `probe:no-computable-reads` | `auto` resolved to modern: the measured mean was at or below the threshold, or no read had a computable score (the stored mean is then empty, not zero). |

For each library the record holds the resolved mode, the method, the setting in force and where it came from (run-wide or per library), the threshold, the probe mean with the number of computable reads and the number of reads scanned, and the whole-first-pass mean when that check ran. It is written to the `.fillet` (`meta.antiquity_json`, and `pipeline_params` rows `classify` / `antiquity.<sample>.<field>`; `ViewerDB.antiquity_decisions()`), to `00_RUN_INFO.json` (block `antiquity`), to `00_README.txt`, to the verbose log (`[Fillet] NZ: damage mode = ancient (probe mean 0.0911 over 49,987 computable reads > 0.05)`), and it is shown in the Parameters tab under "Damage mode decision". The record is output only: classification results do not depend on it, and runs made before it existed simply have none. The probe sees only the first reads; the whole-first-pass check is the safety net when they are unrepresentative. For a library whose mean is close to the threshold (a damaged bacteria-heavy library, or a weakly damaged one) read the recorded mean and set the mode explicitly if it is not what you know the library to be.

**Control resolved as ancient: warning only.** Blanks and negative controls stay on `damage_mode = auto`. If such a library (sample-sheet or batch-metadata role in the vocabulary the Blank ctrl spoke uses: negative, neg, blank, control_negative, extraction_blank, library_blank, field_blank) nevertheless resolves to `ancient`, Fillet reports "Control library <name> resolved as ANCIENT (probe mean X over N reads): possible carry-over / cross-contamination from ancient libraries" in the verbose log, in `00_RUN_INFO.json` (`antiquity.control_resolved_ancient: true`, `control_warnings`), in `00_README.txt` and in the Parameters tab. It changes no classification result.

**Setting the mode per library.** In a batch the optional column `damage_mode` (`auto`, `ancient` or `modern`, case-insensitive) of the batch metadata sets the mode for that library only, overriding the run-wide `--damage-mode`. Use `modern` for a blank or a modern control that is not damaged, `ancient` for a library you know is damaged (for example a bacteria-heavy one near the threshold), and `auto` to let the classifier decide. Left blank, the run-wide setting applies, so existing sheets behave exactly as before; any other value is rejected with a clear error. Libraries are classified independently, so a designation never changes the result of a library left on `auto`. `sample_age_type` is descriptive only and does not change classification.

**The measures shown in the interface.** All are percentages in the details pane, popups and plots. *Mean damage (%)* is the mean per-read score (diluted: 0.6-0.85x the pooled terminal rate, about 0.4x the position-1 rate; there is no fixed value that means "genuine aDNA": bacteria in a damaged library sit at 5-9%, divergent modern taxa in an undamaged library can reach 3%). *Peak C→T 5′ / G→A 3′ (%)* are the pooled rates over the first/last 5 aligned positions, shown only when significantly above the interior background (exact binomial, Sidak-corrected; otherwise n/a), with a 95% Wilson lower bound when measured on the taxon itself; they replace the former "Max damage" row, which was the largest single-read score among the roughly 1% of reads with three or more reference C and G at the ends and rose with depth rather than with damage. The Damage spoke and the Authentication scatter use the same pooled 5-position rate (never position 1, which is 0 under `-T 0` and about 1.5x the pooled rate under `-T 1`); the plot header "C→T (pooled pos. 1-5)" is the stored pooled rate too. For merged multi-sample nodes the mean score and the terminal rates are hard-read-weighted pools, not maxima. A `.fillet` file that records no `last_whole_read` is read as local alignment (`-T 0`); a file without stored terminal counts reports the Damage state as inconclusive instead of "damaged".

**Legacy damage tier thresholds.** `[authenticity] damage_tier1` (0.05) and `damage_tier2` (0.02) compare the diluted mean score, were tuned for `-T 0`, and are met by every taxon of a damaged `-T 1` library and by divergent taxa of undamaged ones; they apply only to `tier_scheme = "legacy"` and are kept unchanged for reproducibility. The c5/c6 damage line (excess over the interior background, 0.02 whole-read) is the supported measure.

---

## 10. Output Files and Their Interpretation

**Source files:** `src/fillet/report.py`, `src/fillet/viewer_sqlite.py`

### 10.1 `taxon_summary.tsv`

The primary result file. Each row is one detected taxon. Key columns:

| Column | Description |
|---|---|
| `taxid` | NCBI taxonomy ID |
| `name` | Scientific name |
| `rank` | Taxonomic rank (species, genus, family...) |
| `direct_hard_reads` / `cumulative_hard_reads` | Raw read count assigned directly to this node / this node plus all descendants (ignoring posteriors) — there is no single unqualified `hard_reads` column |
| `direct_weighted_reads` / `cumulative_weighted_reads` | Posterior-weighted read count, direct vs. cumulative (same distinction as above) — there is no single unqualified `weighted_reads` column |
| `mean_posterior` | Average posterior probability across assigned reads |
| `best_reference_breadth` | Fraction of the best-covered reference sequence covered by alignments |
| `mean_damage_score` | Mean per-read combined damage score across all assigned reads — each read's score averages its own `terminus_ct_5p`/`terminus_ga_3p` (C→T and G→A rates over a 5-position terminal window, not a single position) |
| `max_damage_score` | Maximum per-read combined damage score (same C→T/G→A, 5-position-window average as `mean_damage_score`) observed among assigned reads — the single most-damaged read, not a single sequence position |
| `terminus_ct_5p` | Mean C→T substitution rate across the first 5 aligned positions of the read's 5′ terminus, averaged across all assigned reads |
| `terminus_ga_3p` | Mean G→A substitution rate across the last 5 aligned positions of the read's 3′ terminus, averaged across all assigned reads; together with `terminus_ct_5p` forms the classic double-stranded aDNA damage signature |
| `estimated_damage_rate` | EM-estimated deamination rate (proportion of cytosines deaminated); derived from the damage model fit |
| `stack_concentration` | Fraction of reads in the single most-covered 50 bp window |
| `coverage_gini` | Gini coefficient of coverage distribution |
| `n_covered_windows` | Number of distinct 50 bp windows covered by at least one read across all references |
| `mean_windows_per_ref` | Mean windows covered per reference accession; low values (1–2) indicate stacking FP |
| `stack_excess_score` | SES: excess alignments per window vs. the expectation under uniform coverage; >40,000 is extreme stacking |
| `composite_authenticity` | Weighted composite score (0–1) combining damage, coverage breadth, Gini, and SES |
| `authenticity_tier` | Evidence tier 1–6 (a yes/no tally of the evidence lines assessable for the taxon, scheme `c6`, provisional; not an authenticity verdict), where 1 = every assessable line met (strongest) and 5 = none, and **6 = flagged** (manually marked contaminant, or high blank-fraction); files made with scheme `c5` or `legacy` use 0 for flagged instead (see `tier_scheme`). Companion columns: `tier_scheme`, `tier_lines_met`, `tier_lines_assessable`, `tier_lines_detail`, `authenticity_tier_legacy`, `tier_guard_reason` (non-empty when the T1 guard capped a T1 species-level row at T2; says why) |
| `authenticity_badge` | legacy badge characters ★ ● ◆ ▲ ○ ✕ (kept unchanged so result tables stay byte-identical; the GUI and figures draw the tier by number as hexagon, pentagon, square, diamond, triangle, X) |
| `confidence_tier` | HIGH / MEDIUM / LOW |
| `mean_hit_uniqueness` | Mean per-alignment uniqueness score (0–1); low values indicate alignments to conserved/repeated regions; requires `--uniqueness-index` |
| `proportion_posterior_mean` | EM-estimated fractional abundance of this taxon in the sample |
| `proportion_ci_low` / `proportion_ci_high` | 95% credible interval on the EM abundance estimate |
| `fos_support` | Boolean: fossil occurrence match from palaeontological databases |
| `pal_support` | Boolean: palynological evidence match |
| `eco_support` | Boolean: taxon confirmed ecologically plausible for the region/age via `fillet plausibility` |
| `fos_evidence_text` | Description of fossil evidence |
| `blank_fraction` | Fraction of reads in blank controls relative to sample reads (count-based; see §8.13 for the depth-normalised `blank_rate_ratio` rule) |
| `direct_conflicted_fraction` | Fraction of direct reads with `conflicted_cross_clade` assignment flag; near 1.0 at species/genus level indicates cross-species artifact risk |
| `top_child_taxid` / `top_child_name` | Taxid and name of the most-abundant child taxon |
| `top_child_fraction` | Fraction of cumulative reads from the top child |
| `child_distribution` | JSON dict of child taxid → fraction (top 5 children) |
| `flags` | Pipe-separated warning flags (see below) |

**`flags` values** (`;`-separated in the `flags` column; see `summarize_assignments()` in `relic_lca.py`, `row.flags = ";".join(flags)`). The full set of possible values:
- `negative_control_overlap` — this taxon (from a non-control sample) has reads also seen in a negative control.
- `conflicted_reads_present` — some reads have cross-clade conflict; check `direct_conflicted_fraction`.
- `low_read_support` — `cumulative_hard_reads` is below `min_cumulative_reads_for_confident_call`.
- `no_reference_length_for_breadth` — evidence reads exist but reference length metadata was unavailable, so breadth could not be computed.
- `low_reference_breadth` — `best_reference_breadth` is below `min_best_reference_breadth_for_confident_call` despite sufficient read count.
- `stacked_locus_warning` — most reads pile onto a single locus (`stack_concentration` at or above the configured threshold).
- `high_ses_warning` — `stack_excess_score` exceeds 2000 (empirically the fingerprint of conserved-locus cross-clade false positives; genuine detections rarely exceed ~1250), or `mean_windows_per_ref` is below 3 (fewer than 3 distinct genomic regions covered).
- `single_reference_species` — the taxon is at species rank and all direct reads align to a single reference accession; corroboration from multiple accessions is absent. Informational only unless `--min-unique-references-for-species` is set.
- `incongruent_with_dominant` — the taxon's family/order is absent from the sample's dominant clades (a possible sign of an unexpected or spurious detection given the rest of the sample's composition).
- `user_contaminant` — manually marked as a contaminant (taxid or name matches a supplied contaminants list); this also forces `authenticity_tier` to 0.
- `stacking_present_but_supported` — stacking is present but sufficient independent evidence still supports the call.
- `short_reference_unassessable` — the reference is too short to meaningfully assess stacking.
- `windows_rank_promoted` — the call was rank-adjusted based on window-coverage evidence (`windows_rank_promote_threshold`).
- `short_fragment_only` — informational fragment-length caveat only; does not affect `confidence_tier` or which taxa/read counts appear in the output.

### 10.2 `read_assignments.tsv`

Per-read classification results. Each row is one read. Columns include the read ID, assigned taxid, posterior probability, assignment status, and the best hit details. The `status` column's values are `assigned` (the base case), `unclassified:no_candidate_hits` (no hit passed filtering), and semicolon-appended compound suffixes layered onto either of those by later pipeline stages — e.g. `assigned;conflicted_cross_clade` (cross-clade conflict flag), `assigned;em_coherence_lift:unclassified` or `...;em_coherence_lift:unclassified(lca_too_broad:...)` (demoted by EM-coherence-lift), and `assigned;rank_cap:unclassified(NAME@rank)` (demoted by the rank cap).

This file is large for real datasets (gigabytes for millions of reads) but is essential for any re-analysis, sensitivity studies, or integration with other tools.

### 10.3 `fillet_damage.csv`

`fillet_damage.csv` is NOT a per-position damage matrix; it is a single-scalar-per-taxon summary in a **metaDMG-compatible format**, written specifically so that MetaMerge (TackleBox) can ingest Fillet results the same way it ingests real metaDMG output. Its actual columns (`report.py`) are: `sample`, `tax_id`, `tax_name`, `tax_rank`, `tax_path`, `N_reads`, `N_alignments`, `damage`, `significance`, `rho_Ac`, `MAP_valid`. The columns are kept for MetaMerge / metaDMG-style readers, but their meaning is now stated honestly (they are not metaDMG quantities): `damage` is the **mean per-read damage score** as a fraction 0-1 (diluted: about 0.6-0.85x the pooled terminal rate, and it is not an amplitude); `significance` is Fillet's own one-sided Z-like score of the terminal C→T / G→A excess over the interior background (normal approximation, Stouffer-combined, clipped at 0) and is **empty** when the file stores no terminal counts; `rho_Ac` is not computed and is **empty**; `MAP_valid` is `True` only when the significance-gated terminal damage peak (exact binomial, Sidak-corrected) is non-zero, i.e. damage was detected, and `False` otherwise (in earlier versions it was `damage > 0`, true for every row, and `significance` / `rho_Ac` were constant `0.0`). Readers that parse `significance` / `rho_Ac` as numbers must accept empty values.

The actual **per-position** "smile plot" data (C→T rate at each position from the 5′ end, G→A from the 3′ end) that the GUI's damage panel displays is computed live, on demand, from the `.fillet` database's `read_assignment` payloads via `compute_damage_pattern()` — it is not pre-computed into a static file at all. The live viewer's HTTP API (`viewer_sqlite.py`, `damage_pattern`) defaults to 15 positions (`n_pos=15`); the desktop GUI's damage panel requests and displays 25 positions from each terminus (`_N_POS = 25` in `damage_panel.py`).

### 10.4 The `.fillet` database

The primary output database. The file is named `{prefix}.fillet` and lives in `Libraries/`.  The format is self-contained SQLite — every fact Fillet knows about a run is inside the file, including:

- `taxon` — all taxa with their summary metrics
- `summary` — per-taxon JSON metrics blobs (for the spider chart)
- `dark_taxon` — taxa detected at low confidence or excluded
- `read_assignment` — per-read assignments with status codes and payload JSON; the coverage panel's alignment coordinates are read from this table's `payload_json` blob (`best_sstart`/`best_send`), not from a separate table
- `deconvolution` / `deconvolution_meta` — species-level disambiguation results (Section 9's within-clade deconvolution)
- `read_fate_summary` — per-sample, per-stage, per-fate read counts (the funnel behind `fillet read-fate`)
- `read_ledger_manifest` — tier/row-count/sha256/reconciliation metadata for the read-fate ledger (§13.4.1), if one has been built for this sample. `read_ledger` (the full per-read table itself) is only present when `--read-ledger-in-db` was passed.
- `sample_meta` — per-sample metadata (age_BP, depth_cm, site_name, latitude, longitude)
- `pipeline_params` — parameters used at each pipeline stage (stage, key, value)
- `meta` — key/value store: Fillet version and tool-versions JSON

The `pipeline_params` table captures the exact settings (e-value, DB paths, Fillet version, etc.) so results are reproducible and comparable across samples via `fillet export-unassigned` and `diff_pipeline_params()`.

Converting other output layouts is described in section 10.9.

### 10.5 Dark Taxa (`dark_taxids.tsv`)

Taxa that passed screening but have no usable reference sequence in NT (no sequence at all, or none that qualifies under the selection rules of section 6.3) are written to `dark_taxids.tsv` when the reference database is built. They are not errors: reads from these organisms are assigned to the nearest ancestor that does have a reference.

Reviewing the dark taxa list can be informative: if an expected organism appears there (e.g., a target species from a known site), check whether the taxon is adequately represented in NT, or add your own sequences for it as a custom reference.

### 10.6 Output Directory Layout

`fillet metagenome` and `fillet batch` place outputs in this folder hierarchy under `{outdir}`:

```
{outdir}/
├── README.txt                  # an index of this folder, written at the end
├── batch_progress.json         # per-library status (batch runs; read by fillet batch-status)
├── batch_stats.tsv / .xlsx     # per-library read counts and timings (batch runs)
├── pipeline_runtime.json       # stage timings, read counts and settings of the run
├── fillet_launch_console.log   # everything the run printed (when started from the wizard)
├── Metadata/                   # the sample sheet the run used, plausibility tables
├── shared_last_db/             # the RefKing database shared by every library (batch runs)
├── Libraries/                  # everything library-scoped lives here
│   ├── SAMPLE_A.fillet         # self-contained per-library SQLite database
│   ├── SAMPLE_B.fillet
│   ├── SAMPLE_AB.fltmerge      # a merged-replicate database, if the sheet asked for merging
│   ├── Batched-Compare/        # .fltcomp multi-sample comparison files (combined libraries)
│   │   └── batch.fltcomp
│   └── Merged-Replicates/      # pre-LCA replicate-merge working files
├── RunData/                    # per-library working files
│   ├── SAMPLE_A/
│   │   ├── preprocessing/      # trimmed, merged and de-duplicated reads, fastp reports
│   │   ├── screening/          # KrakenUniq report and the list of screened taxa
│   │   ├── alignment/          # merged MAF + chunk outputs
│   │   │   └── subset_last_db/ # the RefKing LAST database (when not shared)
│   │   └── logs/               # one log per stage
│   └── SAMPLE_B/
├── Analyses/                   # per-library result tables
│   ├── SAMPLE_A/               # taxon_summary, read_assignments, filter_removals,
│   │   └── ...                 # plausibility files, viewer html/json, damage plots,
│   │                           # supplementary report, simulation and deconvolution TSVs
│   └── SAMPLE_B/
├── Benchmarks/                 # benchmark summaries and dashboard (--benchmark) -- NOT library merges
└── fillet_damage.csv, fillet_read2tax.tsv, fillet_megan_counts.tsv,
    fillet_metamerge_input.tsv, fillet_lineage_counts.tsv   # run-wide copies of the exports
```

A single-sample run has the same folders without the batch files. The five exchange files are written once per library into `Analyses/<library>/`; the copies at the top of the output folder cover every library in it.

`Libraries/Batched-Compare/` and `Benchmarks/` are easy to conflate by name but hold
different things: `Batched-Compare/` is combined-library data (`.fltcomp` files,
produced by `fillet batch`/`fillet merge`); `Benchmarks/` is performance/accuracy
comparison output (resource benchmarking, simulation/TAS scoring across classifier
methods) — never a library merge itself.

#### Exchange files: advanced reference

**Interop exports (per-sample and run-wide).** Each sample also writes its own
copy of the five interop exports — `fillet_metamerge_input.tsv`,
`fillet_megan_counts.tsv`, `fillet_damage.csv`, `fillet_read2tax.tsv`,
`fillet_lineage_counts.tsv` — into `Analyses/<sample>/`, together with
`fillet_exports.samples` (the sample ID(s) that folder covers). The same five
names at the top of `{outdir}` are run-wide copies rebuilt from every
`Analyses/` folder that has a `fillet_exports.samples` file: once at the end of
`fillet batch`/`fillet batch-metagenome`, or after the sample for a single
`fillet metagenome` run. Updates are serialised by `{outdir}/.fillet_exports.lock`
(threads and processes), streamed, and swapped in atomically, so concurrent
samples cannot lose or corrupt rows; left-over `.fillet_*.tmp` files from a
killed writer are cleaned up on the next write.

The run-wide files accumulate: they cover every sample with a per-sample export
folder in that output directory, including earlier runs into the same folder and
replicate-group pseudo-samples. A re-run that now yields no rows for a sample
removes that sample's old rows; a renamed or dropped sample stays until its
`Analyses/<sample>/` folder (or just its `fillet_exports.samples`) is removed; a
failed replicate-group merge removes its own sidecar and partial `.fillet`. Rows
in a run-wide file for samples with no per-sample folder are kept. Sample and replicate-group IDs are folder names, so IDs that
are empty, contain `/` or `\`, start with `.`, or contain control characters are
rejected before a run starts. A plain `fillet classify -o DIR` still writes the
five files straight into `DIR`, merging by sample ID. If writing the exports
fails (disk full, no lock support, permissions), a warning names the file and the
sample's classification and `.fillet` are still written.

Output in a flat layout can be converted into this one; section 10.9 describes how.

### 10.7 Replicate Merging (`.fltmerge`)

When a batch metadata spreadsheet includes a `merged_sample` column, `fillet batch` groups libraries by that column and creates one merged-replicate run per group.  The process:

1. MAF files from each library in the group are concatenated, with query read IDs prefixed by `<library_id>:` to prevent collisions (`align.merge_mafs()`).
2. RELIC-LCA is run on the merged MAF (`from_stage=classify`) — a single classification over all libraries combined.
3. The output `.fillet` file is renamed to `Libraries/{merged_sample}.fltmerge` and tagged with provenance in the `meta` table.

The `.fltmerge` file is a standard `.fillet` SQLite and can be opened in the GUI directly.  It effectively treats all libraries in the group as one larger library, increasing sensitivity for low-abundance taxa.

### 10.8 Multi-Sample Comparison (`.fltcomp`)

`fillet batch` and `fillet merge` produce `.fltcomp` (Fillet comparison) files.  These are SQLite databases created by merging two or more `.fillet` files:

```bash
fillet merge sample_a.fillet sample_b.fillet -o comparison.fltcomp
```

Inside the GUI, opening a `.fltcomp` shows all samples in the tree simultaneously. The tree uses pie-chart nodes to split read proportions by sample, and the Top Taxa table can switch between per-sample and combined views.

Provenance columns (`file_type`, `comparison_type`) in the `meta` table record how the file was created.

### 10.9 Converting other output layouts

Some output folders have a flat layout (all files directly under `{outdir}/{sample_id}/`), and files named `*.viewer.sqlite`, which the viewer and the command line still accept. Others have `Comparisons/` and `Merged-Replicates/` at the top level and per-sample TSV/HTML/JSON/benchmark files sitting flat at the root instead of under `Libraries/` and `Analyses/<sample>/`. Use `fillet migrate-output {outdir}` to restructure either into the layout above in place. `--dry-run` shows what would move without doing it.

---

## 11. The Fillet Viewer: GUI Reference

**Source files:** `src/fillet/gui/` (multiple modules)  
**Key files:** `main_window.py`, `tree_graphics.py`, `analysis_panel.py`, `coverage_panel.py`, `damage_panel.py`, `spider_widget.py`, `top_taxa_panel.py`

A Community Analysis workspace is in development and hidden in this release.

### 11.1 Overview and Design Philosophy

The Fillet Viewer is a full Qt-based desktop application (`gui/app.py`) that loads a `.fillet` database and provides an interactive exploration environment. The design philosophy — inspired by the Adobe model of deep customisation with great defaults — means that opening a file immediately gives a usable, colour-coded tree, while power users can access per-read inspection, custom colour schemes, metadata filtering, and publication-quality exports.

Launch the GUI with:
```bash
fillet gui
fillet gui path/to/Libraries/sample.fillet
fillet gui path/to/comparison.fltcomp   # multi-sample view
```

**Running over SSH on a remote/headless server**: the GUI needs a display to render to. If Fillet
is installed on a remote server (the common case for a shared analysis machine) and you're
connecting from a terminal, reconnect with X11 forwarding enabled — `ssh -X user@host` (or `-Y` for
trusted forwarding) — before running `fillet gui`. Without `-X`/`-Y`, the GUI will fail to launch
with a Qt "could not connect to display" error, since there's no local display to attach to. An
already-open terminal session started without `-X` cannot be upgraded in place; reconnect with the
flag set. (Alternatively, run headless via Xvfb — see Installation — but that has no visible window,
useful mainly for automated screenshot/export workflows, not interactive use.)

### 11.2 The Taxonomy Tree Panel

The central panel displays detected taxa as a Reingold-Tilford (RT) phylogenetic tree. Each node represents a taxon at the rank where RELIC made its final LCA assignment. Node properties:

- **Size** scales with weighted read count (more reads = larger circle).
- **Colour** reflects the selected colour-by mode (default: evidence tier). In tier mode the node fill is the same colour as the tier symbol: Tier 1 gold, Tier 2 silver, Tier 3 sky blue, Tier 4 purple, Tier 5 grey, Tier 6 (flagged; tier 0 in c5/legacy files) red (`_AUTH_TIER_COLORS` in `tree_graphics.py` is built from `fillet.tier_symbols`, as are the Legend, the spider chart's tier chip, the Analysis charts and the R export; an older Colours dialog could have saved the pre-1.1 tier colours, and those saved copies are dropped on load). In **Damage** mode the node takes the Damage spoke's own value (the lower 95% bound of the terminal C to T / G to A excess over the interior background, mapped to 0 to 1 for the run's alignment mode) and the spoke's five zone colours: for whole-read alignment green from an excess of about 5%, yellow-green from 3.5%, yellow from 2%, orange from 1%, red below 1% (local alignment: green from about 1.5%, red below 0.25%); **grey means damage cannot be assessed** (fewer than 20 terminal observations, a UDG-treated library, no alignment strings) and is never drawn as red 'no damage'. The Legend quotes the cut-offs for the open file. The number printed on the spoke ('3% exc.') is that excess, not the raw C to T rate; a leading '~' marks an estimate from an older file that stored no terminal counts.
- **Badge strip**: a short row of small icons beside the node (never on top of it), at a fixed screen size (default 12 px) at every zoom. Four families, in this order: the **evidence tier** symbol (a shape with a black outline: gold hexagon T1, pentagon T2, square T3, diamond T4, triangle T5, red X T6, the same shape set as the MetaMerge heatmap legend, `fillet.tier_symbols`); **your review mark** (a rounded tag: green check, grey question mark, red cross, violet open C); **ecological context** (teal disc with a circle and grid lines = on the regional list, teal disc with a bone = fossil record, hollow orange ring with an exclamation mark = flagged as implausible here or an organelle gap; see the Plausibility Audit tab); **read caveats** (amber disc with a wave = at least half of the direct reads conflicted, amber half-filled disc = deconvolved node, both together = split disc with a wave). Display > Node badges turns each family on or off, sets the size (9 to 20 px), the detail level (Auto shows only the tier symbol and warnings while zoomed out and the full strip when zoomed in, hovered or selected; Always all; Warnings only; Hidden) and the colour intensity. The Legend dock paints the very same icons with the number of nodes in the open file and lists only what is present unless Show all entries is ticked.
- **Spider lines** radiate from nodes when "show spider" is enabled — miniature radar charts at each node showing the 7-spoke authenticity profile.

**Simulation ground-truth manifest and unresolved taxa.** Simulation scoring needs each simulated read's true taxid. It is looked up from the read's source accession in the NT accession index (`--simulation-nt-index` / `--nt-index`) and, for accessions the index does not cover, in a ground-truth manifest CSV/TSV (`--simulation-ground-truth-manifest` / `--manifest`). Put an explicit `taxid` column in the manifest (`accession,spp,taxid`): it is used in preference to the species name, which can fail to resolve when a name is a synonym or has been renamed. Accessions match regardless of version suffix and of the RefSeq `NZ_` prefix (`NZ_CP060822.1` matches an index entry `CP060822.1`). A species name that is not a current scientific name is resolved through NCBI synonyms (with a warning naming the current name); a merged taxid is replaced by its current taxid, and a deleted taxid falls back to the species name. Any manifest accession or species that still cannot be resolved is never dropped silently: a preflight check at run start prints a warning (or stops the run with `--simulation-strict` / `fillet score-simulation --strict`), the scoring step prints how many read rows were excluded, and `{prefix}.simulation_unresolved_truth.tsv` lists each unresolved accession with its reason and its excluded read counts (the file is written header-only when everything resolved). Simulation summaries produced by earlier versions silently excluded the reads of unresolved taxa, so per-taxon and overall figures from those runs omit those taxa. The manifest is keyed by accession (not read name): an accession listed more than once with conflicting truth (different taxids) prints a warning naming each pair of lines (the later row is used) and, with `--simulation-strict`, stops the run at the preflight. `--simulation-strict` is fatal only up front, before any alignment or classification; at scoring time it never discards finished work: every sample's outputs and `.fillet` file are still written, the unresolved truth is listed in `simulation_unresolved_truth.tsv` and recorded in `pipeline_summary.json` and the `.fillet` provenance, and `fillet batch` / `fillet metagenome` exit non-zero once all samples have finished. (The standalone `fillet score-simulation --strict` still stops before writing, as it has no other work to protect.)

**Simulation-truth colouring.** For a run scored against simulated ground truth (`--simulation` or `fillet score-simulation`), the colour-by entries "Simulation truth (pie per node)" and "Simulation truth (dominant outcome)" colour each node by the outcome of the simulated reads that were *called at that node* (direct calls only; clade totals still set the node size). Each read is graded against the taxon it was truly simulated from: a node where every called read is an exact species hit is the "exact species match" colour; a genus or family node shows the reads called exactly there as "correct ancestor" (when the node lies on the true lineage) or as a wrong call (when it does not). Duplicate reads dropped before classification (true negatives) and unclassified reads have no called node and never colour a node; they appear only in the Details panel and the simulation summary.

- A node is drawn as a flat colour when one outcome holds at least 95% of its called simulated reads, and as a **pie** of the outcome proportions otherwise (for example a node called "white-tailed deer" whose reads are half truly deer and half truly caribou). Slices under 2% of the node are omitted from the pie but listed in the tooltip. "Simulation truth (dominant outcome)" always paints the single dominant outcome, with no pies; "Simulation truth (pie per node)" is the version with pies (internally `simulation` and `simulation_flat`).
- The Details panel's "Simulation Ground Truth" section has two labelled blocks: **Reads called here by outcome** (the counts behind the colour) and **Simulated reads … truly from this taxon, by fate** (where reads of that organism ended up, wherever they were called, plus recall, divergence and mean TAS).
- A `near_TP` read called at an ancestor of its true taxon (for example the true genus) is shown as "correct ancestor" at that ancestor; a `near_TP` read called as a sister species stays "right genus, wrong species" at the sister species.
- Called-here tallies are stored in the optional `simulation_called_summary` table of the `.fillet` file (called taxid, true taxid, category, count). Files without it are computed on the fly (the file is not modified) from the stored per-read grading (`simulation_truth`); `backfill_simulation_called_summary(path)` in `fillet.viewer_sqlite` writes the table into such a file so later opens skip the extra query. A file with only per-taxon summaries (no per-read grading) is coloured by truth instead, and the legend and tooltips say so ("legacy truth-based colouring; re-score to enable called-here colouring"). `backfill_simulation_called_summary` only upgrades plain raw-SQLite files and raises an error (leaving the file untouched) for zip/compressed `.fillet` containers; it is a function, not a GUI or CLI command. If the cache table exists but lacks a simulated sample, that sample is derived from `simulation_truth` rather than shown as empty.
- **Filtered taxa.** The colour describes the tree as displayed. Reads whose called taxon was removed for that sample by a final taxon-level filter (the `filter_removals` table) are not counted, so a filtered taxon cannot colour a node. The Details panel's truth-by-fate numbers are not filtered.
- **Sample filter.** The colour aggregates all simulated samples in the file and does not change with the sample filter.
- **Collapsed nodes.** An expanded node shows only reads called exactly at it, so internal nodes with no direct calls are grey. A collapsed node (manual collapse, "collapse to rank", auto-collapse of deep trees) instead shows its own calls plus those of all hidden descendants (flat colour or pie; the tooltip says "incl. collapsed descendants"). Categories are not re-graded for the collapsed view, so a wrong call below a collapsed node stays a wrong call. This also holds for collapsed clades that lie off every true lineage (for example a genus holding only sister-species calls). The Details panel always lists the node's OWN called reads (exactly at that taxon), even when the node is collapsed; only the colour, pie and tooltip show the roll-up.

**Navigation:**
- Mouse wheel or trackpad: zoom
- Click and drag: pan
- Click a node: select (loads details in the right panel)
- `Ctrl++`: expand all collapsed branches
- `Ctrl+-`: collapse all
- `Ctrl+F`: focus on the selected node (fit to screen)

**Smart collapse:** For large datasets (> 200 taxa), the tree initially shows a "smart collapsed" view — branches with few reads or below a depth threshold are collapsed to reduce visual clutter. Ctrl++ expands everything.

**Source:** `tree_graphics.py` implements the RT layout algorithm (`_Reingold_Tilford_layout()`), all graphics items (`_NodeItem`, `_EdgeItem`), and the scene management.

### 11.3 The RELIC Spider Chart

The **spider chart** is a 7-spoke chart displaying the key authenticity dimensions for the
selected taxon. Each spoke is a filled coloured wedge (not a line), independently shaded on a
5-colour scale (red < 0.2 ≤ orange < 0.4 ≤ yellow < 0.6 ≤ yellow-green < 0.8 ≤ green). Every
number comes from ONE shared function, `authenticity_spokes.spoke_panel()` (no Qt dependency),
called identically by the GUI (`spider_widget.py`, the tree's mini glyphs) and by the static
authentication panel in the damage-plot PDF (`damage_plots.py`), so the GUI and the PDF always
show the same values. The text below is the single-source `SPOKE_DOCS` dictionary; the GUI
tooltip and the PDF legend page print it verbatim.

An **N/A** spoke (grey, drawn at mid-radius, labelled "N/A" with its reason) means "not
measurable here", never "good" or "bad", and it is left out of A or C. Damage is N/A
with fewer than 20 terminal observations or in a fully UDG-treated library; Blank ctrl is N/A
when the run contains no blank control.

| Spoke | Meaning |
|---|---|
| **Damage** | Excess terminal C→T/G→A rate above the interior background (95% lower bound), so a handful of reads cannot fill the wedge. Green ≥ 5% excess (whole-read alignment). Red means no detectable deamination: expected for modern DNA or UDG-treated libraries; it does not by itself mean the call is wrong, and damaged reads misassigned from a true relative are damaged too. Tick = this library's overall damage. |
| **Coverage** | Evenness of reads along the primary reference versus random placement of the same number of reads, plus the largest unexplained gap. Shallow but even coverage scores high. For nodes above genus this reflects the single most-read genome. |
| **Posterior** | Mean EM posterior rescaled 0.80 → 0, 1.00 → 1. Weak on its own; high Posterior with low Coverage is the single-locus stacking signature. |
| **Reads** | Reads assigned to this taxon and its descendants, log scale: 10 → 0.2, 200 → 0.6, 1,000 → 0.8, 5,000+ → 1. |
| **Blank ctrl** | How strongly the taxon is depleted in blank controls relative to this sample (per-read rates). N/A when the run has no blank. |
| **Robustness** | Low read-level ambiguity (entropy vs this rank's ceiling) and unique (non-conserved) loci. Weak discriminator on the benchmark; higher ranks naturally carry more entropy. |
| **Identity** | Percent identity after discounting terminal deamination mismatches; 99.5% → 1, 95% → 0. Low values suggest an unsampled relative (the call may be right only at a higher rank). Only a species-rank Identity below ~97.7% lowers C (penalty only). |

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

Blank-control evidence weighting: Blank component (evidence-weighted): lower bound r_lo = ratio * exp(-1.28*sqrt(1/(b+.5)+1/(s+.5))) (b blank reads, s sample reads); weight e = b/(b+8); log10 r_eff = e*log10(r_lo) + (1-e)*(-1); Blank value = clamp(-log10(r_eff)/2). Veto cap on A (0.19, red): weight = (ramp in b from 5 -> 20) x (ramp in r_lo from 1 -> 2), cap = 0.19 + 0.81*(1 - weight), so there is no step in either variable. Examples with Damage 0.97 (sample reads s = 5000): b=3 ratio 3 -> Blank 0.34, A 0.57 (yellow); b=10 ratio 3 -> A 0.37 (orange); b=20 ratio 3 -> A 0.19 (red); b=200 ratio 30 -> A 0.19 (red); b=200 ratio 0.2 -> A 0.60. Fine-step check: A never rises with more blank evidence and moves by < 0.03 per 0.25 blank reads or 1.2% of ratio. The same text is printed on the PDF legend page.

For a damaged library a thin tick on the Damage wedge marks the library's own damage level; a
taxon well below it may include modern DNA. If Damage is not judged (undamaged or UDG library, or too few terminal observations)
the wedge says so and A shows a dash when nothing else is assessable. Files classified before this version lack the stored terminal counts and
background rates; for those the chart falls back to documented approximations (marked "~") and
assumes whole-read alignment unless the file records otherwise.

A stacking false positive typically shows full "Reads" and a high "Posterior" but low
"Coverage" — visually distinctive from a genuine TP. The best-supported case is a chart whose
measurable wedges are all green inside a green ring, for a taxon that is also ecologically or
fossil plausible and absent from the blanks: each measure is one line of evidence, and together
they build a case for the call (see 11.3.1).

**Source:** `authenticity_spokes.py` (shared computation + `SPOKE_DOCS`), `spider_widget.py` (GUI rendering), `damage_plots.py` (PDF rendering)

#### 11.3.1 The RELIC overview window and how to read the evidence together

The word **RELIC** in the chart header is a link (a faint dotted underline; hovering it shows a pointing hand and a tooltip with the full name). Clicking it opens the **RELIC overview** window, a plain-language, scrollable explanation for readers with no background, in the same style and with the same glossary links as the spoke popups (`relic_overview.py` holds the text, `gui/relic_overview_window.py` the window; it needs no taxon to be selected). It has six parts:

1. **What RELIC means.** RELIC stands for the expansion in `authenticity_spokes.RELIC_FULLNAME` (the one text the GUI and the PDF legend print) and LCA for lowest common ancestor.
2. **Part 1, the spider chart.** The seven spokes first, one short paragraph each (every spoke name opens that spoke's popup), then the two summary scores C and A, the split ring, the eco badge and the T badge.
3. **Part 2, how RELIC-LCA turns alignments into calls**, with a flow diagram and eleven steps, all describing the shipped default settings: (1) the LAST alignments; (2) dropping poor hits; (3) keeping best and near-best hits (ties), with the damage-adjusted score for ancient-looking samples; (4) scoring each hit, including UniqWeight and the regional prior; (5) posterior and the walk down the tree (the LCA step); (6) the EM second look for shaky reads; (7) safety lifts (entropy pull-up, outside-best-hit lift, too-broad calls become unclassified); (8) counting reads and measuring evidence per taxon; (9) taxon-level checks (eukaryote stacking filter and windows demotion, the composite evidence gate, the minimum of 5 direct reads; blank controls inform A and the flagged tier (6) but do not delete taxa by default); (10) roll-up of filtered taxa to the nearest surviving ancestor (`read_fate.resolve_final_taxid`); (11) the evidence tier and the spider chart. Features that are off by default (sample-coherence lift, placeholder lift, containment guard, short-read ceiling) are only named.
4. **Part 3, evidence tiers.** The text comes from the single function `relic_overview.tier_explanation_text(tier_scheme)`; it describes the rules of the scheme recorded in the open file (T1 to T6 under the default scheme `c6`, T0 to T5 under `c5`, quoting the file's own thresholds; the legacy seven-line rules for older files) and how the tier relates to C and A. A further scheme is registered with `register_tier_text("<scheme>", [...])` and nothing else changes.
5. **Part 4, reading the evidence together.** Each measure is one line of evidence, and together they build a case for the call. If C is good, A is good, the taxon is ecologically or fossil plausible and it is not found in the blanks, that is strong evidence that the call is real. Deviations (low C; no damage in a damaged library; presence in the blanks; implausibility for the region or age) deserve a closer look, case by case, using the coverage plot, the alignment evidence (Inspect reads), the other hits and sibling taxa, the read-fate ledger and the Damage panel. A single green spoke does not by itself establish that a taxon is present or ancient; the strongest case comes from C, A, plausibility and the blanks agreeing.
6. **Where to go next.**

**Source:** `relic_overview.py`, `gui/relic_overview_window.py`, `gui/spider_widget.py` (the clickable label), `glossary.py`

### 11.4 The Damage Panel

Displays the full smile plot: C→T rates at positions 1–25 from the 5′ end (red line) and G→A rates from the 3′ end (blue line), in the style of mapDamage2 (Jónsson et al., 2013). For multi-sample merged files, multiple coloured lines are overlaid. Click any taxon in the tree to update the damage panel.

**Fast preview mode:** When a taxon is selected, the damage panel loads immediately using a ≤ 400-read preview for speed — no confirmation dialog is shown. An amber indicator labelled "≤400-read preview" appears in the panel header when preview mode is active. To compute the damage profile from the full read set, click the **Load All Reads** button in the panel header. The tooltip explains: *"Damage is computed from a ≤400-read preview for speed. Click 'Load All Reads' to reload using the full read set."* For most taxa the preview and full-read profiles are visually identical; the full-read button is most useful for taxa with thousands of reads where the damage curve is noisy at 400 reads.

The panel uses data from `fillet_damage.csv` embedded in the SQLite database. Reads are loaded via SQL queries on demand.

**Source:** `damage_panel.py`

### 11.5 The Coverage Panel

Displays the reference coverage map: for the highest-covered reference accession, shows the depth at each 50 bp window across the reference length. Genuine detections show broad, relatively uniform coverage; stacking false positives show a single sharp peak.

The panel loads alignment coordinates from `read_assignment`'s per-read `payload_json` field (`best_sstart`/`best_send`) and renders them as a histogram. For very long references (e.g., full bacterial chromosomes of 5 Mb), windows are binned for display.

**Source:** `coverage_panel.py`

### 11.6 The Authentication Panel and Tier Badges

The **authentication panel** provides a structured summary of the tier evidence, showing which of the (up to 8) evidence lines are met and the values of key metrics. Badges (hexagon, pentagon, square, diamond, triangle, X) are displayed prominently; the separate `confidence_tier` label (HIGH/MEDIUM/LOW) is shown alongside them.

**Interactive spider chart.** Hover a spoke, the C or A header number (or the ring arc over its group), the eco badge or the tier chip (upper right): the element is highlighted (the rest is dimmed), the cursor becomes a pointing hand and a short tooltip gives its value, state (scored / not scored / N/A) and one-line meaning. Click opens a small non-modal window (Esc closes it) with four sections: *What it measures*, *This taxon* (the actual inputs behind the value), *Why the score is what it is* (inputs relative to thresholds, and how it enters C or A) and *How to interpret it* (green/yellow/red bands, caveats), plus a colour band bar showing where the value sits. C and A open summaries of their spokes and weights; the eco badge explains the plausibility categories and 'not checked' vs 'no record'; the tier chip lists the evidence lines met and the tier rules. The popup uses the same shared code (`authenticity_spokes.spoke_popup_content`) as the PDF panel, so numbers never differ; a '~' marks approximate values from files that predate stored terminal counts.

**Plain-language popups, glossary, zoom.** Each popup is written for a reader with no statistics background and has the same layout: *In short*; *What is this?* (from scratch, with an everyday analogy); *How is it measured here?* (step by step, with this taxon's numbers); *What does a high / medium / low value mean for you?* (what to check next, what not to conclude); *Common reasons for a low score*; *Why might this show N/A or ~ (approximate)?*; and a collapsed *Technical details* block (formulas, thresholds, weights) for experts. Underlined words (posterior, entropy, UniqWeight, LCA, deamination, UDG, breadth, Gini, ...) are clickable: a definition appears under the text, and the **Glossary** button opens a searchable glossary window (`fillet.glossary`). The 'In short' lines (shared constant `authenticity_spokes.SPOKE_IN_SHORT`, reusable by the PDF legend):

| Element | In short |
|---|---|
| **Damage** | Does this taxon's DNA show the end-of-fragment wear typical of ancient DNA? High supports 'ancient'; low alone proves nothing. |
| **Coverage** | Are the reads spread along the genome like real DNA, or piled into a few spots? Pile-ups are a classic false-positive sign. |
| **Posterior** | How sure the classifier is that these reads belong to this taxon and not to a close relative. |
| **Reads** | How many reads support this taxon. The more reads, the more reliable every other number is. |
| **Blank ctrl** | Is this taxon much rarer in the blank control than in your sample? If not, it may be a contaminant. |
| **Robustness** | How clear-cut the reads are: do they point to this taxon alone, or fit many taxa about equally well? |
| **Identity** | How closely the reads match the database after allowing for ancient damage. Low suggests the true species is missing. |
| **C** | Classification quality: how well the evidence supports this identification at this rank. One line of evidence (not a probability): read it with A, plausibility and the blanks. |
| **A** | Authenticity: does this taxon look ancient and not like a contaminant? It cannot tell whether the identification is right. |
| **eco** | Does the region's occurrence and fossil record make this taxon plausible here? Context only: it never changes C or A. |
| **tier** | A yes/no tally of the evidence lines that can be assessed for the taxon (n of N met; provisional scheme c6; c5 files show the same n/N, legacy files n/7). Not an authenticity verdict and separate from C and A. |

The chart grows with the Taxon-details dock: a vertical splitter between the details table and the chart (position remembered between sessions) gives the chart about half of the dock by default. Zoom with the +/- buttons or Ctrl+scroll, reset with the square 'fit' button or a double-click, and open a larger separate window with the pop-out button.

This panel is designed to be the first stop for a non-bioinformatician collaborator — they can read off whether damage was detected, whether the blank control is clean, and what the fossil record says, without understanding the underlying numbers.

**Source:** Integrated in `main_window.py` → `_detail_panel`

**The bottom-panel Authentication tab.** The tab is one row of three columns: the text metrics of the selected taxon, then two plots. A drop-down above each plot (*Left plot*, *Right plot*) chooses what it shows, from one list grouped as *Classification* (posterior against clade reads), *Damage* (terminal C->T against coverage, Damage against Coverage, Blank control against Damage), *Spokes* (C against A, Posterior against Robustness, Reads against Identity, the spoke heat strip, mini radars) and *Profiles* (damage, posterior and C-vs-A for all taxa, one panel per kingdom). The defaults are *Classification evidence* (mean posterior against clade reads, dots coloured by the shared posterior bands High >= 0.90 / Moderate >= 0.70 / Low >= 0.50 / Weak, size = breadth) and *Authentication* (the pooled terminal C->T over the first five aligned positions against a coverage measure, size = reads; the corner labels describe where a point falls and are not a verdict). The choices, the dividers between the columns, the size buttons (*H+ / H- / W+ / W- / Fit*), the A+/A- font scale, the dot size and the view settings are remembered (QSettings `auth/*`). The header row holds, left to right: the species and tier text, *Colour*, *Left plot*, *Right plot*, *X axis*, *Show*, *More plots*, the size buttons, *A+ A-*, *Dots - +* and *Export*; it shortens its labels, folds the size buttons into a menu and finally wraps to a second row on a narrow panel.

*X axis* (shown while a damage plot is on screen) selects the coverage measure on the x axis of the terminal-C->T plots: *Coverage spoke* (default; the value on the spider chart's Coverage spoke), *Breadth* (fraction of bases covered at least once), *Bin evenness* (share of about 200 coarse bins holding a read; coverage-v2 files), *Observed / expected breadth* (observed coverage divided by what random placement of the same reads gives) or *Mean depth* (log). Base-level breadth is bounded by reads x length / genome length: 5,470 reads of 51 bp on a 3.4 Mb genome can cover only about 8 percent (1 - exp(-0.08)), however real the taxon is, and nearly every coarse bin is hit by random reads, so neither is by itself evidence of presence or absence; the Coverage spoke and observed / expected ask instead whether the reads are spread as random placement predicts and are not stacked. The corner captions name the plotted measure, and a note under the plot states it. The Coverage tab's *Score* badge is a different quantity (breadth x evenness of 1,000 bins of the reads that tab loaded, 2,000 by default) and rises with the number of reads loaded. Spoke formulas and tiers are not changed by any of this.

*Show* switches the plots from one node to many taxa, one point per taxon: *Top N by reads* (N = 10 / 25 / 50 / 100 or any number), *Top N in a clade* and *Entire kingdom* (Animals, Plants, Fungi, Bacteria, Archaea, Viruses, Protists, Other), or *Selected nodes* (Ctrl+click). A second row then offers *Ranks* (species and below / genus / all), *Min reads*, *Labels* (the K largest taxa are named without overlaps; the rest show a tooltip with C, A and tier on hover) and *Density* (hexbin or smoothed gradient); *Colour* (zone / evidence tier / kingdom) is always in the header. Hovering a dot shows that taxon's numbers; the plot-level help appears only over empty parts of the plot or behind the `?` icon of the plot's title bar. Clicking a point (many-taxa modes) emits `taxonSelected(taxid)` and selects that taxon in the tree. *Dots - +* change the dot size of every plot (2 to 40 pt), *Fixed* gives every dot the same size; each plot's settings menu has its own *Dot size* and *Size by*.

Each plot has a settings menu and PNG/PDF/SVG export (white page by default per the export theme; live text, no raster); the header *Export* menu writes both plots. *More plots...* opens a scrolling gallery of every plot. All values come from the same helpers as the spider chart (`authenticity_spokes.metrics_to_values` and `ca_scores`), the posterior bands from `posterior_zones`, and the tier from the node; nothing is recomputed. The code is in `auth_plots.py` (computation and drawing, no Qt), `gui/auth_plot_cards.py` and `gui/auth_panel.py`.

**Authenticity overview PDF.** At the end of every run `<prefix>_auth_overview.pdf` is written next to the damage-plots PDF (config `[export] auth_overview_pdf = true`; set it to false to skip): an editable vector PDF (live text in embedded Type 42 fonts, no images, white page) with every taxon the classifier assigned reads to on posterior-vs-reads, damage-vs-breadth and C-vs-A scatter plots, coloured by evidence tier and sized by reads. Page 1 is the combined overview; pages 2-4 give one page per plot with a combined panel and one panel per kingdom; the last page is the legend. Only the largest taxa of each kingdom are labelled (6 per kingdom panel, 12 in the combined panels) and labels that would collide are dropped. It only reads the finished `.fillet` file (as the viewer does) and never touches a classification result. For existing files: `fillet auth-overview FILE.fillet [--out X.pdf] [--export-theme dark]`; in the GUI, Export → *Export authenticity overview PDF*.

### 11.7 The Sample Filter and Comparison Mode

For merged multi-sample files, the **sample filter panel** (left dock) lists all samples with checkboxes, colour assignments, and type labels (sample / negative / control). Checking/unchecking samples immediately refreshes the tree to show only the selected samples' data.

**Comparison mode** (`Compare` button in toolbar): Overlays two samples side-by-side in the tree, with each node rendered as a split circle (sample A on the left, sample B on the right). This mode is designed for stratigraphic comparisons (e.g., early Holocene vs. late Pleistocene) or replicate comparisons.

### 11.8 The Inspector: Read-Level Investigation

Right-clicking any node and selecting **Inspect reads** opens the read inspector: a sortable table of all reads assigned to that taxon, with their posterior, alignment details, damage indicator, and assignment status. Suspicious reads (e.g., very short reads, very high posterior from a single hit) can be investigated individually.

The inspector is particularly useful for adjudicating borderline taxa — if all the reads for a suspicious taxon are 25 bp and show no damage, that is far less convincing than 60–80 bp reads with strong terminal damage.

**The large alignment window ("Large view alignment").** The button in the inspector header opens a resizable, zoomable alignment window for the selected taxon (several can be open). Zoomed far out it shows read depth as orange bars, a little closer the reads of each row that touch are merged into solid orange blocks, zoomed in it shows each read as an orange box, and at 8 px per base it shows letters. The aligned part of a read is orange (lighter for the reverse strand, grey while the strand is unknown), distinct from the mismatch, damage and insertion colours. Reading the letters needs each read's strand; files written by current versions store it, and for older files the window looks it up in the reference with `blastdbcmd`, for the reads on screen only, in the background. The NT BLAST database is located in this order: the choice remembered from **Reference database...** (QSettings key `alignment/blastdb`), the environment variable `FILLET_NT_BLASTDB`, the database recorded in the file (`pipeline_params`, `classify/blast_db_dir`); there is no built-in default, so if none of these is set the window says no reference database is configured (set `FILLET_NT_BLASTDB` or use **Reference database...**). The status bar says which database is used and whether lookups are running or failed. The gene track reads GenBank records cached under `~/.cache/fillet/annotations` (or `$FILLET_ANNOT_CACHE`); **Fetch annotations** downloads one record from NCBI efetch only after you confirm the dialog, which shows the address and a size estimate. The **View** and **Tracks** menus set the display mode (dots for matches, letters, letters only at differences), base colour scheme (standard, Clustal-like, colour-blind-safe, monochrome), mismatch highlight, read order (start, identity, posterior, strand, damage), row height, letter size, kb or bp ruler, background shading by identity, a crosshair column, and which tracks (overview, coverage, reference, consensus or sequence logo, genes) are shown; the choices are remembered and used by the PNG/SVG export. A horizontal scroll bar tracks the visible range; pointing at a read outlines it and shows its ID, identity and strand; clicking opens the read popup (wrapped, selectable text with copy buttons). On a large reference the window stays responsive: opening, reading the reference list, indexing, loading reads, strand lookups, letter decoding, reference-letter fetches and the gene track all run in the background (the bottom bar names the step and has a Cancel button), a paint draws at most 3,000 read boxes (an even subset with the note "showing N of M reads at this zoom; zoom in"), the picture stays in place with an "updating" line while the reads of a new view load, and windows already seen are kept so panning back is immediate.

### 11.9 The Virtual Unclassified Branch

Fillet's GUI includes a synthetic "unclassified" branch at the root of the tree, with five children representing the main reasons reads were not classified to a known taxon:

| Node | Meaning |
|---|---|
| `__no_hits__` | Reads with no alignment hits above the minimum score threshold |
| `__em_demoted__` | Reads initially classified but pushed below threshold during EM refinement |
| `__lca_broad__` | Reads with hits spanning many distantly related taxa (conserved-locus noise) |
| `__rank_capped__` | Reads assigned above the rank cap (e.g., to "Mammalia" when class-level assignments are suppressed) |
| `__contaminants__` | Reads from taxa marked as contaminants by the user |

These nodes are rendered as hollow dashed circles in the tree. Their read counts can be inspected normally through the inspector. They provide accountability — knowing how many reads were discarded at each step, and why, is important for quality control.

### 11.10 Exporting Results

Multiple export formats are available:

- **Publication figure** (`File → Export → Tree image`): Vector SVG or rasterised PNG of the current tree view.
- **Reproducible code** (`File → Export → R code`): Generates R/ggplot2 code to reproduce the tree figure with the current colour settings and filters, suitable for publication.
- **Taxon summary table** (`File → Export → Taxon summary`): CSV with current filters applied.
- **Editable vector figures (PDF/SVG).** Every matplotlib-based figure Fillet writes as PDF or SVG (damage-plot PDF, `fillet plot` figures, benchmark dashboard, analysis-panel charts, damage-panel SVG) is fully vector with live text: PDFs embed the font as Type 42 (TrueType; no Type 3 fonts, no bitmaps; heatmaps and colour bars are drawn as vector cells), so text stays editable in Illustrator/Inkscape. SVG text is live `<text>` with `font-family: 'DejaVu Sans', 'Arial', 'Helvetica', sans-serif`; the SVG carries no font data, so install DejaVu Sans if you want identical text widths (and to avoid a missing-font prompt when editing PDF text). The multi-page damage-plot PDF should be opened in Illustrator one page at a time (choose the page in the import dialog).
- **Evidence heatmap** (`fillet plot --type evidence-heatmap`; GUI: `Analysis → Quick chart → Evidence heatmap` and `Analysis → Export evidence heatmap files…`). Taxa x samples, ONE number per cell (reads assigned directly to the taxon; `--cells cumulative` for reads including descendants), coloured in read-count bins, with the evidence tier stored for that taxon in that sample drawn as a symbol in the cell corner (hexagon T1 ... X flagged, from `tier_symbols`). Rows are grouped (mammals, birds, fish, insects, other animals, plants, fungi, other eukaryotes, bacteria, ...) and ordered by lineage; a bacteria / archaea / viruses summary row is computed from the exact number of assigned reads below each domain (not from the listed taxa), and a last row sums the direct reads of eukaryote taxa not shown, so each column can be accounted for. The footer shows the reads assigned per sample; a key explains the tiers, the RELIC spokes and the colours. Input: `-i` takes `.fillet` files and/or a folder (searched three levels deep; `Batched-Compare` and `Merged-Replicates` are skipped unless given explicitly); every sample of every file becomes a column (a sample id used in two files is prefixed with the file name). Options: `--top-n N` (taxa with the most reads, default 20), `--rank species|genus|...`, `--min-reads N`, `--tier-filter 1,2,3` (or `1-3`: keep taxa that reach one of those tiers in at least one sample and show symbols only for those tiers; numbers stay), `--taxa`, `--samples`, `--title`, `--width/--height` (inches), `--dpi` (at least 300 is used when left at the default). `-o PREFIX` (an extension is dropped) writes `PREFIX.pdf` (Type 42 fonts, editable text), `PREFIX.svg` (live text), `PREFIX.png` and `PREFIX.tsv` (one row per cell: sample, taxon, value shown, direct and cumulative reads, stored and shown tier, symbol shape). Tiers and counts are read from the files, never recomputed, and the inputs are never modified.
- **Tier-symbol overlay on the Analyze charts.** The bar above the chart options has an on/off toggle (default OFF) that draws the evidence-tier symbol on the Heatmap and Bubble Plot (per taxon and sample cell, using that sample's tier), the Bar Chart (right edge of each bar) and Damage vs Reads / Damage vs Breadth (beside each point), with **Size** (5-24 pt), **Intensity** (20-100 % opacity), **Outline** (black outline on the filled symbols; the flagged X has none) and a per-tier **Tiers** filter. The choices are stored in the GUI settings as `analysis/tier_overlay/enabled`, `size`, `intensity`, `outline` and `tiers` (a missing key means the default). Exported charts (PNG, SVG, PDF, clipboard) include the overlay. It only draws; no tier is changed.
- **Bug report** (`Help → Report a Bug`): Saves a `fillet_bugreport_*.txt` file with system info, a 150-line session log tail, and a crash report (if any). The dialog also has an **Open Full Log…** button to open the complete session log file directly.

### 11.11 The Activity Log

The **Activity Log** window displays events from the current GUI session. Open it with the **Terminal Log** entry in the `View` menu (the window itself is titled "Activity Log") or the keyboard shortcut **Ctrl+Shift+L**.

**INFO / DEBUG level toggle:** Click the toggle in the Activity Log toolbar to switch between:
- **INFO** (default): shows user-facing events only — file opens, panel loads, merge operations, errors.
- **DEBUG** (beta testing): shows all internal worker messages including SQL queries, thread events, and detailed timing. A green **"DEBUG MODE"** badge appears in the log header when this level is active.

**"Open Log Folder" button:** Opens `~/.fillet/logs/` in the system file manager. Each GUI session writes a timestamped log file there, which persists after the window is closed and is included automatically when you submit a bug report.

**Loading indicator:** All loading operations — opening a `.fillet` database, switching panels, running a merge — display a spinning **BusyCursor** (the system's "busy" pointer) while in progress. This appears in addition to the status-bar progress indicator and provides immediate visual feedback on slower machines or NFS-mounted databases.

### Export theme (white by default)

Every exported figure (analysis charts, damage panel, tree, coverage, Krona, benchmark dashboard,
damage-plots PDF, HTML report) is written on a **white page with dark ink**; tier-coloured labels keep their hue but are
darkened for legibility. A dark (navy) export is an explicit option: the "Export: Light / Dark" combo in the chart
export bar, the checkbox in the main Export menu, the "Export theme" row of Pub Export (all share the saved
setting `export/theme`), or `--export-theme dark` on `fillet plot` and `fillet classify`. The on-screen theme is not
affected, and the GUI stays legible under the Light themes.

---

## 12. Multi-Sample and Batch Analysis

**Source files:** `src/fillet/metagenome.py`, `src/fillet/cli.py`

### 12.1 `fillet merge`

Merges two or more `.fillet` files into a single `.fltcomp` comparison database. After merging, all samples appear in the GUI simultaneously and can be compared in the tree view.

```bash
fillet merge --input sample_a.fillet sample_b.fillet --output comparison.fltcomp
# .viewer.sqlite database files are accepted as well
fillet merge --input sample_a.viewer.sqlite sample_b.viewer.sqlite --output merged.fltcomp
```

`--input`/`-i` and `--output`/`-o` are both required flags — the input files are not accepted as bare positional arguments.

`fillet merge` refuses to replace an existing `--output` file unless `--overwrite` is passed, so a re-run script that writes to the same output path needs `--overwrite`. It always refuses an `--output` that is one of the `--input` files (including the same file reached through a symlink or hardlink), even with `--overwrite`, because the merge would otherwise delete that input before reading it.

`--stage alignment` and `--stage screening` reclassify the pooled evidence of the inputs instead of concatenating them (see `fillet merge --help`). For these stages `--output` is written as a new single-sample `.fillet` whose sample ID is the `--output` file name (it must differ from every input sample ID), the pipeline's working files go in a new `<name>_merge_work` folder beside it, and no source run is modified.

**Settings inheritance in stage merges.** Each source sample's recorded settings (LAST `-m`/`-e`, `--ref-mode`, training file, reference and Kraken databases, screener, config path and sha256, classification thresholds and others, read from the sample's `pipeline_params`) are resolved per parameter in this order: an explicitly passed value, then the value all sources agree on, then the CLI default. A blank recorded value counts as unrecorded, which includes every run made before the classify stage recorded these settings. If the sources record conflicting values, the merge refuses and names the parameter and each source's value. Two flags change this:

| Flag | Effect |
|---|---|
| `--allow-mixed-settings` | Proceed despite conflicting recorded settings. The disagreeing parameters come from `--settings-from`, or from the CLI defaults if that is not given. |
| `--settings-from SAMPLE` | Take the disagreeing settings from this source sample ID. It is an error without `--allow-mixed-settings`. |

A LAST database prefix mismatch between sources can never be overridden, and a config sha256 that differs between sources is refused. For the screening stage `--kraken-db`, `--blast-db-dir` and `--screener` are optional and are inherited from the sources. The merged output records the outcome in its `pipeline_params` (`merge_inherited`, `merge_provenance`, `merge`). The GUI merge dialog runs the same compatibility check (database prefix first, then the setting conflicts, each listed) and shows a confirm dialog; accepting it runs the merge as if `--allow-mixed-settings` had been passed.

`fillet merge` uses `INSERT OR IGNORE` semantics: the first database's taxonomy wins for any conflicting taxid. This means the database loaded first defines the canonical taxonomic tree for the merged file. The order of input files matters for consistency across multiple merge operations.

### 12.2 `fillet batch-metagenome`

Automates the full pipeline for a set of samples described in a **samples TSV** file:

```
sample_id  outdir        group_id     query       fastq_r1    fastq_r2
LBL-1c     /data/LBL-1c  project_A    (optional)  r1.fq.gz    r2.fq.gz
LBL-1p     /data/LBL-1p  project_A               r1.fq.gz    r2.fq.gz
```

Key columns:
- `sample_id`: Unique identifier for this sample.
- `outdir`: Directory where this sample's outputs will be written.
- `group_id`: Samples with the same `group_id` share a reference database (see shared DB mode).
- `query`: Optional pre-existing deduplicated FASTA. If provided, stages 0–1 are skipped and this file is aligned directly. Useful for resuming after preprocessing is complete.
- `fastq_r1`, `fastq_r2`: Raw paired-end FASTQ paths. If blank, the sample is assumed to be single-ended.

The `--mode` classification profile (`auto`, `bacteria-genome`, `animal-mito`, `plant-chloroplast`, `fungi-its`, `mixed`) is passed on to every sample's pipeline. (Earlier versions dropped it between `batch-metagenome` and the per-sample run.) `fillet workflow` likewise passes `--mode`, the LCA toggles (`suppress_unclassified_nodes`, `cross_clade_graduated_off`) and the LAST database prefix to its classify step, and auto-discovers the same sidecar files as `fillet classify` (`uniqueness.db`, `barcode_index.tsv`, the gene-loci table and the organelle reference).

### 12.3 `fillet versions`

Prints a table of all software components and their detected versions. Useful for methods-section writing and for verifying that dependencies are installed.

```bash
fillet versions                              # print to terminal
fillet versions --export versions.tsv        # save as TSV
fillet versions --methods                    # print methods-section paragraph
fillet versions --nodes /path/to/nodes.dmp   # include NCBI taxonomy date
fillet versions --blast-db-dir /path/to/nt   # include NT database date
fillet versions --kraken-db /path/to/kraken  # include KrakenUniq DB date
```

The `--methods` output is a ready-to-paste paragraph for the Methods section of a paper, listing all tool versions in the order they are called by the pipeline.

### 12.4 `fillet export-unassigned`

Exports all unclassified reads (assigned taxid `0`) from a `.fillet` database as a TSV file. Reads that were classified but carry extra annotation tags in their status (e.g. `assigned;conflicted_cross_clade`) are not exported.

```bash
fillet export-unassigned sample.fillet                        # all unassigned reads → stdout
fillet export-unassigned sample.fillet -o unassigned.tsv      # write to file
fillet export-unassigned sample.fillet --max-reads 10000      # cap output size
```

Output columns: `read_id`, `sample_id`, `status`, `reason`, `read_len`, `top_hit_accession`, `top_hit_bitscore`, `top_hit_identity`, `top_hit_taxid`, `top_hit_taxname`, `read_sequence`.

**`--status` filtering**: `--status` does an exact match against the raw `read_assignment.status` column, applied on top of the assigned-taxid-`0` filter. The simple values an exported read can have are `unclassified:no_alignment` (the read had no alignment at all) and `unclassified:no_candidate_hits` (it aligned, but no hit passed filtering). The other unclassified outcomes are semicolon-appended compound strings with dynamic content baked in — e.g. `assigned;em_coherence_lift:unclassified(lca_too_broad:TAXON_NAME)`, `assigned;rank_cap:unclassified(TAXON_NAME@rank)` — which makes `--status` impractical to use directly for most outcomes besides those two. In practice, omit `--status` (as in the examples above) and inspect the `status` column in the output instead.

### 12.5 `fillet migrate-output`

Migrates an output directory from an older layout to the folder structure of section 10.6.

```bash
fillet migrate-output /path/to/outdir           # migrate in place
fillet migrate-output /path/to/outdir --dry-run # show what would move
```

Actions performed:
1. Renames `*.viewer.sqlite` → `Libraries/*.fillet`
2. Moves per-sample subdirectories into `RunData/`, merging away any vestigial
   numbered `RunData/01_sample/` directories into the real `RunData/sample/`
3. Moves flat per-sample TSV/HTML/JSON outputs into `Analyses/<sample>/`
4. Moves flat benchmark files (and any ad hoc `comparison/` figures) into `Benchmarks/`
5. Moves a top-level `Comparisons/` or `Merged-Replicates/` into their current home
   under `Libraries/` (renamed `Libraries/Batched-Compare/` and
   `Libraries/Merged-Replicates/` respectively)
6. Creates empty `Analyses/`, `Metadata/`, `Libraries/Batched-Compare/`,
   `Libraries/Merged-Replicates/`, `Benchmarks/` folders if absent

### 12.6 Shared Database Mode

When multiple samples share a `group_id` and `--shared-db-dir` is specified, Fillet:

1. Runs KrakenUniq screening for all samples in the group.
2. Takes the **union** of all screening hits across all samples as the candidate taxid set.
3. Builds a **single shared reference database** from this union, using the same kingdom-aware tiered extraction as single-sample mode (Section 6.3): per-kingdom reference selection via `get_kingdom_ref_config()` — animals/plants/fungi/other-eukaryotes get organelle genomes + barcode markers only (zero nuclear chromosomes), bacteria/archaea get complete genomes — followed by adapter-contamination and low-complexity reference filtering (`filter_reference_sequences()`) before the LAST index is built. `--ref-mode` is passed on exactly as for `fillet metagenome` (see section 6.3 for what it does and does not change).
4. Aligns each sample independently against the shared database.
5. Classifies each sample independently.

This dramatically reduces database build time for multi-sample projects where all samples likely contain overlapping sets of taxa. A 5-sample site study that would require 5 independent database builds (5 × 12 hours) instead requires 1 shared build (~14 hours, slightly larger due to the union taxid set).

The tradeoff: the shared database may be larger than any individual database, and it will include references for taxa not actually present in some samples — this is harmless for classification (reads from sample A simply produce no hits to sample B's taxa) but wastes some disk space and build time.

**Opt-in: the RefKing locus fix (`--refking-locus-fix`, `--refking-locus-cap N`).** Off by default in 1.1.x, so a default
build is byte-for-byte the v1.1.0 selection. Why it exists: the false-positive review of the benchmark libraries found
that the default Tier-4 barcode keyword set does not recognise several plant plastid marker loci. A record such as
`Allocasuarina thalassoscopica trnH-psbA intergenic spacer` (444 bp) falls to Tier 7 (short GenBank), whose cap is 0, so the
locus never enters the reference. Reads from that locus then resolve to a relative, which accounted for about 5,875
"locus-lost" false-positive reads in the Australia and Patagonia libraries (4,696 for Allocasuarina alone, surfacing as a
Casuarina false positive). With the option on, the shared-DB build:

- recognises the plastid loci `psbA-trnH` (also written `trnH-psbA`, `trnH(GUG)-psbA`, `psbA/trnH`, with any dash), `trnS-trnG`,
  `rpl32-trnL`, `atpF-atpH`, `trnS-psbZ`, `ycf6-psbM`, and the gene loci `ndhF`, `rps16`, `rpl16`, `rpoB`, `rpoC1`, `rpoC2`,
  `ycf1`, `accD` (gene-name loci only when the title also says chloroplast, plastid or plastome, because the same gene names occur
  in bacteria and nuclear genomes), and treats them as Tier-4 barcodes;
- keeps at most `--refking-locus-cap` records per locus per taxon (default 2; the named constant is
  `REFKING_LOCUS_CAP_DEFAULT`). The notes behind the fix recommend 1 or 2: psbA-trnH alone is about 176,000 plant records in the NT
  snapshot used, so an uncapped fix would grow the database sharply, while 1-2 per locus still gives every taxon a record for each locus.
  Records are ordered RefSeq first, then longest, then by accession, so reselection is reproducible;
- writes `<shared-db-prefix>.locus_completeness.json` (a build manifest, `artifact_type: last_db_locus_report`, with the full report in
  `source.locus_completeness`) and `.locus_completeness.tsv`: the loci requested, and for each locus the candidate records found, kept,
  dropped by the cap and dropped by other filters, the taxa with candidates and those that kept none, plus the loci with no
  records at all.

It changes which references enter the database and therefore the classification results, so use it only for a deliberate comparison until
the validation rerun has been approved. It applies to the shared LAST database only (not to `--no-shared-db`, not to `fillet
metagenome`, and not to the KrakenUniq screening database).

### 12.7 Parallel Sample Processing (`--threads-per-sample`)

`fillet batch` processes samples sequentially: each sample runs on its own with the full `--threads` budget, and `--threads-per-sample` has no effect there (a warning is printed if it is given). Concurrent samples are a `fillet batch-metagenome` feature, described in the rest of this section.

`fillet batch-metagenome` parallelises across samples during Phase 3 (alignment + classification) using a thread budget model. The key option is `--threads-per-sample` (default: 16, minimum 4):

```
parallel_samples = floor(--threads ÷ --threads-per-sample)
threads_each     = floor(--threads ÷ parallel_samples)
```

**Example:** `--threads 128 --threads-per-sample 16` → 8 samples run simultaneously, each receiving 16 threads for `lastal`.

**Phase breakdown:**

| Phase | Thread behaviour |
|-------|-----------------|
| Phase 1 — preprocessing (fastp, dedup) | All threads, sequential per sample |
| Phase 1 — screening (KrakenUniq/Kraken2) | All threads, sequential per sample |
| Phase 2 — RefKing DB build (`lastdb`, `blastdbcmd`) | All threads (one shared DB per `group_id`, one group at a time; the group's first sample is aligned and classified here) |
| Phase 3 — alignment + classification of the remaining samples | Split: `floor(N ÷ tps)` parallel samples × `floor(N ÷ slots)` threads each |

**Why this split?** `lastdb` and `blastdbcmd` scale linearly to 100+ threads. `lastal` shows diminishing returns above ~32 threads per sample because alignment is memory-bandwidth bound. It is therefore faster to run N/32 samples in parallel than to give one sample all threads.

**Practical recommendations:**

| Server | `--threads` | `--threads-per-sample` | Result |
|--------|-------------|----------------------|--------|
| Laptop (4 core) | 4 | 4 | 1 sample × 4t |
| Workstation (16 core) | 16 | 8 | 2 samples × 8t |
| Server (64 core) | 64 | 16 | 4 samples × 16t |
| HPC node (128 core) | 128 | 16 | 8 samples × 16t |

The shared LAST DB is loaded into the OS page cache once and shared read-only across all parallel `lastal` processes — RAM is not multiplied by the number of parallel samples.

When multiple samples run in parallel, Fillet shows a live per-slot progress display with alignment percentage, ETA, and elapsed time per sample. Use `fillet batch-status` from another terminal for a summary view.

---

## 13. Post-Classification Tools

These tools operate on a completed `.fillet` database — they do not require re-alignment or re-classification. All can be run independently after the main pipeline completes, or re-run as many times as needed.

### 13.1 `fillet deconvolve` — Species disambiguation

When RELIC-LCA resolves a read set to genus level (because alignments to two or more congeners are equally good), `fillet deconvolve` attempts species-level disambiguation using a targeted mini-DB. It extracts reads assigned to the ambiguous genus, builds a clade-specific reference database, re-aligns, and runs a Bayes Factor comparison between competing species hypotheses.

**When to use**: Bone/tooth samples where species identity matters (e.g. *Bison priscus* vs *B. bison*), or any genus with `direct_conflicted_fraction` ≥ 0.50.

**When not to use**: Genera with fewer than 10 direct reads (underdetermined model), or highly conserved genera (e.g. *Bacillus*) where even genus-specific mini-DB will produce ambiguous alignments.

```bash
# --sensitivity: fast | balanced | thorough | exhaustive (more thorough = slower, considers
# more candidate alignments per clade).
fillet deconvolve \
    --sample-dir results/MySample \
    --clades "Bison" "Ursus" \
    --sensitivity balanced \
    --nodes /data/taxonomy/nodes.dmp \
    --names /data/taxonomy/names.dmp \
    --db /data/NCBI_NT \
    --threads 32
```

Results update the `.fillet` database in place. The GUI shows per-species Bayes Factors in the authentication panel.

---

### 13.2 `fillet plausibility` — Ecological prior generation

Builds a weighted list of taxa plausible for a site's geographic region and time period, from two data sources: GBIF (global modern human- and machine-observation records, queried live via a sibling tool called FlyGuide when it's available and the network is reachable) and Fillet's own **bundled offline Quaternary palaeo database** (~2.6 million years ago to present; PBDB, Neotoma, PHYLACINE, MEGA14C and others, judged point by point, §13.2.9), which works with no network access at all. The TSV output is then passed to `fillet classify`/`fillet batch`/`fillet metagenome --regional-taxa` to apply a soft ecological/regional prior during RELIC-LCA classification.

**What this is for**: real reference databases have real biases — a species with excellent, complete reference genomes can out-score a true, less-well-referenced relative purely on alignment quality, not biology, and a database can be much better sampled in one part of the world than another. Ecological plausibility scoring gives Fillet an independent line of evidence — "has this organism actually ever been recorded near this site, at roughly this age?" — to catch exactly this kind of case (the canonical examples: an Irish elk called in Mexico when the true source is a different, local cervid; a *Bos* call that's really *Bison*). **It is a soft nudge, never a hard filter** — no taxon is ever removed from output because of this scoring alone, and a genuinely novel finding (a real range extension, or a species turning up somewhere it's never been recorded before) can still win if the rest of the evidence (damage pattern, reference breadth, read support) is strong enough. Taxa on the regional list (or with a fossil record) get a teal ecological-context badge in the strip beside the node in the GUI; taxa caught by the (experimental, off-by-default) implausibility gates get a hollow orange warning ring there and a full record in the **Plausibility Audit** tab (§13.2.5) explaining exactly why.

#### 13.2.1 Step 1 — Tell Fillet where the sample came from

You have two ways to specify a sample's origin. **Use `--point` unless you have a specific reason not to** — it's the common case (one GPS coordinate from the field), and it's what makes this practical for routine use rather than something only worth doing for a handful of flagship samples.

**Option A — `--point` (recommended): a single coordinate, with a precision setting**

```bash
# --point: WGS84 lat,lon (Dawson City, Yukon, in this example). --precision: how well is this
# point actually known -- see table below. --age-years: sample age in years BP.
fillet plausibility \
    --point     64.06,-139.43 \
    --precision site \
    --age-years 14000 \
    --taxa      animals plants fungi \
    --out       plausibility/site_taxa.tsv
```

`--precision` sets how large a search area Fillet builds around your point — this is exactly the "different scales of precision" question that comes up in practice: some samples have an exact GPS-logged excavation coordinate, others are only known to belong to a general site, valley, or region.

| `--precision` | Radius | Use when... |
|---|---|---|
| `precise` | 15 km | You have an exact GPS-logged sample/excavation point (e.g. from a handheld GPS unit or a site datum). |
| `site` (default) | 60 km | You know the general locality — the cave, outcrop, or site area, but not the exact meter-level coordinate. |
| `local` | 200 km | You roughly know the valley, drainage, or local landscape the sample came from, not a specific site. |
| `region` | 600 km | You only know the general area (e.g. "somewhere in the Klondike goldfields region"). |

These are deliberately generous, even at the `precise` end — an exact excavation point still only tells you where the *sample* was found, not the true extent of the species' actual range at the time, and palaeo/occurrence databases have their own real sampling-density bias (an underrepresented area isn't the same as a genuinely absent species). A tight radius risks reading "no GBIF/palaeo records from the next valley over" as "not present," when it may just reflect where past fieldwork happened to concentrate — see §13.2.6's coverage-density safeguard for the complementary check on the *absence* side of this same concern. Still graduated, so the 3-tier system (§13.2.3) keeps discriminating "found right around here" from "found continents away."

If none of the presets fit, use `--radius-km` for exact control (e.g. `--radius-km 40`) — it overrides `--precision` when both are given.

**Option B — `--bbox` (advanced): an exact bounding box**

For reproducing a specific published study area, or any case where you already know the exact search extent you want, `--bbox` is the alternative to `--point` if you would rather specify the search extent directly:

```bash
fillet plausibility --bbox=-130,48,-120,55 --age-years 14000 --out plausibility/site_taxa.tsv
    # WGS84: minLon,minLat,maxLon,maxLat
```

`--point` and `--bbox` are mutually exclusive — pick one. Whichever you use becomes the **native tier** (Tier 1, §13.2.3) search area; everything downstream (age-based scaling, the 3-tier system) works identically either way. `--point`/`--precision` is purely a convenience layer that computes a bounding box for you, so you never have to hand-compute `minLon,minLat,maxLon,maxLat` yourself.

#### 13.2.2 Step 2 — Sample age and geographic scaling

`--age-years` (years before present) does two things: it selects which palaeo time period to query (Holocene / late Pleistocene / Pleistocene / Pliocene / etc.), and it automatically widens the search area proportionally — a 15,000-year-old sample searches a broader area than a 500-year-old one, since a species' range at depth in time is less precisely constrained by modern occurrence data. `--age-years 0` (the default) treats the sample as modern.

#### 13.2.3 The three geographic tiers

Rather than a single yes/no per taxon, every confirmed species gets one of three weights depending on how far from your site it was actually confirmed:

| Tier | What it means | Default weight |
|---|---|---|
| **Native** (Tier 1) | Confirmed within your `--point`/`--precision` or `--bbox` area itself | 1.25 (`--plausible-weight`) |
| **Nearby** (Tier 2) | Not confirmed natively, but found in a wider regional buffer around it | 0.875 (`--tier2-weight`) |
| **Broad** (Tier 3) | Only confirmed at a continental scale | 0.55 (`--tier3-weight`) |
| *(not found in any tier)* | No confirmation at any scale — stays neutral (weight 1.0), NOT treated as "confirmed implausible" | — |

The defaults above are what `fillet plausibility` and the per-sample tables of `fillet batch` use. `tools/apply_tier_weight_variant.py` can rewrite the tier weights of a finished table and records what it changed.

A taxon found in more than one tier always keeps its best (native-tier) weight. This is why "found just over the border" and "found on the other side of the world" read differently — a real distinction that a flat yes/no table can't make. **Known limitation**: this is a coarse, bbox-based approximation, not true point-distance decay — a taxon found 5 km outside the native tier gets the same nearby-tier weight as one found near the nearby tier's own far edge, hundreds of km away. See §13.2.6 for the coverage-density safeguard that helps with the closely related "was this species actually looked for here" question.

#### 13.2.4 Applying the result

```bash
fillet classify ... \
    --regional-taxa plausibility/site_taxa.tsv \
    --regional-prior-weight 1.0
    # (same flag on `fillet batch` / `fillet metagenome` / `fillet batch-metagenome`)
```

`--regional-prior-weight` is the exponent applied to each hit's tier weight during scoring (`score *= weight ** regional_prior_weight`) — higher values make the geographic prior count for more, `0` disables it entirely without needing to drop `--regional-taxa`. The packaged default (`regional_prior = 0.5` in Fillet's bundled config) already applies this at a validated strength even if you don't pass `--regional-prior-weight` explicitly.

#### 13.2.5 The offline fallback, and what happens with no network access

If FlyGuide can't be found, or the network is unreachable, the bundled palaeo database is always part of the evidence, so a table is produced even without network access (it is built from PBDB, PHYLACINE, and other openly-licensed palaeo-occurrence sources). The two sources are merged per taxon (§13.2.9): the best supportive tier across GBIF and the palaeo layer wins, and a tie goes to the fossil row (GBIF can also upgrade a fossil tier, and conflicts between a fossil verdict and modern observations follow the rules of §13.2.9). Neotoma and PBDB are not queried live: their records reach the bundled database or the frozen-table tool as cached raw responses. No coverage guarantee: the built-in database is necessarily less current and less complete than a live query, and some real, well-documented taxa may only be covered by one source and not the other — for example, some individual extinct species turn up in PBDB's occurrence records but not in PHYLACINE's range-map dataset, or vice versa, since each source has different taxonomic scope. Use `--no-builtin-db` to leave the palaeo layer out and `--builtin-db-path` to point at a specific database file if you're not using the packaged default.

Every taxon in the output TSV records which source(s) confirmed it (`plausibility_source` column) — `gbif`, `palaeo_geo` (fossil / pollen evidence) or `gbif+palaeo_conflict` (a broad-tier GBIF softening of a fossil verdict) — so you can always tell whether a given row came from modern observations or the palaeo layer.

**Locating the database**: `_default_builtin_db_path()` looks for the bundled database at `<fillet install dir>/data/palaeo_db/builtin_palaeo.sqlite`. If your installation does not contain that file, point Fillet at a copy built with `tools/build_palaeo_db.py` (see that script's own `--help` for the supported sources: PHYLACINE, PBDB, FosSahul, Neotoma, USGS Packrat Midden, MEGA14C) via either the `FILLET_PALAEO_DB` environment variable or `--builtin-db-path` on the command line. With no database at either place the palaeo layer is empty and the table rests on GBIF alone.

**A subtlety worth knowing**: for a focal taxon with a weak or absent reference genome, regional-prior weighting can shift a share of its reads onto whichever living relative currently scores best in alignment, and that isn't always the geographically-closest one. Ancestor-based matching in the built-in database is capped at genus rank specifically to limit this effect: a family/order-rank fossil identification (e.g. a specimen identified only to "Cervidae") generalizes its weight only to genus-level descendants native to your region, not to every living descendant globally. The more effective fix for a focal taxon whose reads are landing on the wrong close relative is usually to check whether its own reference genome is being excluded from the database unnecessarily — see §6.3's near-complete organelle tiering, which closes exactly this kind of reference-availability gap for taxa whose GenBank submitters titled a near-complete organelle genome "partial genome." **If a call still looks like it's landing on the wrong close relative after checking §6.3's tiering**, a hand-curated `--regional-taxa` table built at species level remains the safest option, since it can't accidentally over-generalize the way a coarse-rank automated entry can.

**Descendant-name matching**: a species-rank call is checked against `--regional-taxa` using its own name and every ancestor's name, but ALSO every descendant subspecies' name (species/subspecies rank only, to keep this cheap) — so a table that only lists a specific subspecies (e.g. a curator only had confidence down to `Alnus alnobetula subsp. maximowiczii`, not the bare species) still correctly confirms the parent species-rank call. Without this, a species-rank call sitting one level above the only listed subspecies would wrongly read as unconfirmed.

#### 13.2.6 Advanced: the coverage-density safeguard and the audit trail

Two further pieces work together with the tiering above, both worth knowing about if you're using this as a routine, default step (see §13.2.7):

- **Coverage-density safeguard**: absence from every tier is treated as "no evidence either way," not as "confirmed implausible" — but a chronically undersampled taxonomic group (e.g. marine invertebrates, insects in a given region) makes even a genuinely present species look absent by chance. Fillet computes a per-group sampling-density signal from the same query data (reusing occurrence counts it already fetched) so a too-thin group behaves like "not enough information," not "implausible," even before this reaches the (separate, off-by-default) implausibility gates.
- **Plausibility Audit** (GUI Analysis tab, and `<prefix>.plausibility_audit.tsv`): a full record of every taxon that tripped one of the two experimental implausibility gates (`organelle_gap_flag`, `eco_implausibility_flag` — both off by default, enable with `enable_organelle_gap_filter`/`enable_eco_implausibility_filter` in your config), including cases where the gate fired but the taxon still survived to reported output. This is the place to look if a call seems ecologically odd and you want to see exactly why — or to spot a genuinely interesting, ecologically/temporally unusual finding worth a second look (a real range extension or a genuinely novel discovery reads as "flagged, but not suppressed," never silently dropped).

#### 13.2.7 Should you run this by default?

**Recommended: yes, for any site where you know at least an approximate origin.** Since `--point`/`--precision` removes the need to hand-compute a bounding box, and the built-in offline database means it works even with no network access, there's little practical cost to running `fillet plausibility` as a routine first step before classification, rather than reserving it for flagship samples only. It never removes a taxon from your output on its own — worst case, a run with no useful data for your site/region just leaves every taxon at neutral weight, identical to not running it at all. The main exception: if you deliberately want a "blind" classification uninfluenced by external ecological priors (e.g. for a specific novel-discovery-focused analysis, or for a deliberately blind classification), skip `--regional-taxa` entirely — nothing else in the pipeline requires it.

**Manual TSV creation**: If you'd rather not run any query at all, the TSV can be created by hand. Required columns are `name` (NCBI scientific name) and `weight` (for example 1.25 for a confirmed taxon, 1.0 for neutral, below 1.0 to down-weight). See `examples/plausibility_taxa.tsv` for a template.

#### 13.2.8 Batches spanning multiple regions: per-sample plausibility

Everything above describes running `fillet plausibility` once, for one site, and passing the result to a whole batch with `--regional-taxa`. If your batch mixes samples from genuinely different sites — different excavations, different countries, even different continents — forcing one shared table onto every sample is wrong for all but one of them. `fillet batch` handles this automatically once you fill in a few columns in your existing metadata sheet — no separate tool or workflow needed.

The batch metadata sheet already has `latitude`/`longitude`/`age_BP` columns (used elsewhere for site display). Whenever a row has **both** latitude and longitude filled in, `fillet batch` builds that sample's own plausibility table from its own coordinates automatically, before classification — you never have to run `fillet plausibility` by hand per site. Three more optional columns tune it per row, mirroring `fillet plausibility`'s own flags:

| Column | Mirrors | Default if blank |
|---|---|---|
| `eco_precision` | `--precision` (`precise`/`site`/`local`/`region`) | `site` |
| `eco_radius_km` | `--radius-km` (overrides `eco_precision` when both given) | — |
| `eco_taxa` | `--taxa`, comma-separated (e.g. `animals,plants`) | `animals,plants` |

```
library_id  ...  latitude  longitude  age_BP  eco_precision  eco_radius_km  eco_taxa
LIB001      ...  64.06     -139.43    14000   site                          animals,plants
LIB002      ...  -41.5     -72.3      13000   local                        animals,plants,fungi
LIB003      ...                                                             (no lat/lon -- falls back to --regional-taxa, if any)
```

**Caching**: generating a plausibility table is a real, network-querying operation, so Fillet caches each one under `~/.cache/fillet/plausibility/per_sample/` (override with `--eco-cache-dir`), keyed by a rounded (lat, lon, age, radius, taxa) tuple — two samples from the same excavation (even with slightly different GPS decimal precision, e.g. `64.060001` vs `64.06`) share one cached table rather than querying twice, both within one batch run and across separate runs later.

**Setting the area yourself (region, realm, GBIF record types).** By default each sample is searched around its own point and radius. The launch wizard's Map step lets you place the samples on an offline map and set one plausibility region instead: a box or a drawn polygon, starting from a generous estimate around your samples. It is saved with the run and written next to the launch script as `<name>.plausibility_region.json`, which `fillet batch --plausibility-region FILE` reads. The region replaces every sample's point and radius, so all samples with coordinates share one table per sample age. The *realm* limits the region to land and fresh water (`terrestrial`), to the sea (`marine`) or leaves it whole (`both`), using the Natural Earth land outline that ships with Fillet plus a coastal buffer (default 10 km) so shore and estuary sites keep their coast. The native tier of the GBIF query is sent as a polygon (GBIF's `geometry` filter; the drawn polygon, or the region cut by the realm, simplified to GBIF's length limit); the wider tiers remain bounding boxes. The polygon, realm mask and buffer are part of the cache key. A regions file with a realm but no mask (not written by the wizard) is queried over its bounding box and a warning says so. `--gbif-basis` chooses which GBIF record types count (default `HUMAN_OBSERVATION,MACHINE_OBSERVATION`); specimen types (museum, herbarium, zoo records) can have imprecise places and make a taxon look plausible where it was only collected, so Fillet warns when one is allowed. When a region is in use the wizard can add a first step to the launch script that builds the tables before the run (`<name>.plausibility_prestep.json`); it never stops the run and can be switched off on the Map step.

**The Map step's map and shapes.** The map shows land, political boundaries, states and provinces, ecoregions, elevation and bathymetry, major roads and cities, each with a check box in its Layers panel, and every layer gets finer as you zoom (Natural Earth 1:110m, then 1:50m, then 1:10m; relief from the bundled 0.25 degree grid to finer tiles). The finer data are optional downloads for the visible area only, and they are opt-in: the setting is OFF by default and nothing is requested until you tick *Enable finer map detail* (Layers panel, or the *Finer detail (sends tile locations)* box above the map; an explicit choice, on or off, is remembered, and until you have made one the Map page shows a short note about what ticking it sends). With it ticked they load in the background and are cached under `$XDG_CACHE_HOME/fillet/map`, capped at 400 MB; unticked or offline, the bundled detail is used and nothing errors. Ticking it sends network requests, and this is exactly what is sent: for each elevation tile its zoom level and tile numbers (z/x/y) on the fixed global tile grid go to Amazon S3, at no finer than the granularity of the *Finest online detail (tile size on the ground)* setting in the Layers panel (10, 20 or 50 km; default 20 km; remembered), plus your computer's IP address as for any web request; the client name is the generic `Fillet-map/1.1` (no e-mail address, user name or host name) and nothing else is sent, so a request can only ever say "somewhere inside this 20 km cell", which keeps an unpublished or sensitive site vague. Past the limit the map still zooms freely but draws the finest cached or bundled data, enlarged, makes no new request, and says "Online detail limited to ~20 km tiles to protect site locations". The whole-world Natural Earth outline packs are downloaded from GitHub; they are the same files for every user, chosen by the zoom level and the layers that are on, not by where you look; unticked, nothing is requested. The *Site marker size* setting (Layers panel: Exact point, 5, 10, 20 or 50 km; default 20 km; remembered) draws every sample as a translucent disc of that true ground radius instead of an exact point, so that screenshots and presentations of the map do not show exact locations; it changes the map display only, not the coordinates in the sample table or the GBIF region. Every request has a time limit, is abandoned when the map is closed and may only use https. The compute nodes of a cluster usually have no internet anyway and do not need it: the map runs where you use the wizard, and map detail never changes the analysis. A note above the map says whether finer detail is off, online or offline, and the corner of the map says *Detail: bundled*, *Detail: online tiles cached* or *Detail: offline*. The search area is labelled on the map and on the Region tab as the *Ecological plausibility search area (GBIF query region) - be generous*. It starts as a rectangle; *Start shape* offers an ellipse, triangle or hexagon made around your samples (grown until every sample is inside), or a free polygon: click to add points, double-click to finish. A finished polygon has corner handles in *Edit region* mode (drag a corner, double-click an edge to add one, right-click a corner to delete it). Every shape reaches GBIF through the same path as a hand-drawn polygon, with the same realm mask, coastal buffer and cache key. Sources and licences of the map data are in `src/fillet/data/map/README.md` and `NOTICE`.

**Saved map data.** The Map step's data are the `latitude` / `longitude` columns of the sample sheet, the region file described above (`kind`, `bbox` or `rings`, `realm`, `coastal_buffer_km`, `mask`, `source`) and a versioned site snapshot, `{"version": 1, "samples": [{"name", "lat", "lon", "age_years"}], "regions": [...with "signature"]}`, which a later release stores in the `meta` table of the `.fillet` file (key `site_geo_json`) so the browser can draw the samples and the search area. `fillet.wizard.mapdata.load_site_geo()` reads a snapshot, a regions file or a `.fillet` file today; the browser map window itself is a later phase.

**Rows with no latitude/longitude** use the batch-wide regional table, if one was given, or stay at neutral weight if not. A row with a malformed latitude/longitude, or a per-sample query that fails (network hiccup, FlyGuide unavailable), degrades the same way — a warning is printed and that one sample falls back to the batch's global `--regional-taxa`, rather than aborting the whole batch.

**Disabling it entirely**: pass `--no-per-sample-plausibility` and `--regional-taxa` applies the regional table uniformly to the whole batch, with the latitude/longitude columns kept for display only — useful for a deliberately blind or uniform classification, or if you would rather build and review each site's table by hand first.

**Rules applied to every per-sample table.** Built-in range boxes whose longitude span is 90 degrees or more, or whose latitude span is 60 degrees or more, are skipped and leave the taxon at neutral weight, since a continent-scale box confirms nothing about one site. The bundled palaeo database is consulted only when `include_palaeo` is on and the sample age exceeds 500 years; a sample with no `age_BP` therefore skips it, and `fillet batch` prints one warning for this. A synthetic genus row (a genus weight derived from its congeners) is neutral and never confirms a taxon, and `genus_only_neutral` rows are not counted as confirmed (`eco_support` stays false). When a merged GBIF table exists, `_merged_gbif.csv` is the file used. In the classifier, a missing genus row never passes its weight to the family or order.

`fillet batch-metagenome`'s own metadata sheet is a different, leaner format without `latitude`/`longitude` columns — per-sample plausibility is a `fillet batch` feature; `fillet batch-metagenome` sheets have no coordinate columns.

#### 13.2.9 Point-level palaeo layer and implausible verdicts

The palaeo layer judges every dated, geolocated fossil record of the bundled database by great-circle distance from the site, coarse landmass (Americas, Afro-Eurasia, Sahul, New Zealand, ...) and age window: records within the native radius give `fossil_native` (1.25), same-landmass records within the nearby / broad radii give `fossil_nearby` (0.875) / `fossil_broad` (0.55). A taxon with many independent fossil records far from the site and none near it can receive an active `implausible_fossil_range` (species) or `implausible_fossil_range_genus` row, weight `--implausible-weight` (default 0.50). Such a row lowers the taxon's per-hit score through the regional prior; it never removes it.

Pollen and spores are graded, not excluded. They are a regional, wind-dispersed signal (most taxa have source areas of tens to a few hundred km, wind-pollinated trees more, and long-distance grains turn up far outside the range), yet they can still carry DNA. Each fossil record is classed as pollen/spore or local: Neotoma `pollen` / `pollen surface sample` datasets are pollen; plant macrofossil, vertebrate fauna, insect, macroinvertebrate, chironomid, ostracode, cladocera, diatom and testate-amoeba datasets are local; any other or unknown Neotoma dataset type is treated as pollen (conservative); PBDB body fossils and bundled-database records are local.

- When support tiers are assigned, a pollen record's distance is multiplied by `--pollen-distance-factor` (default 2.5). For example, pollen 400 km from a site gives broad rather than nearby support.
- A taxon whose only qualifying fossil evidence is pollen gets at most `--pollen-max-tier` (default `nearby`). Any local record within the tier window keeps the normal tier.
- Pollen near the site still blocks an implausible verdict, and far pollen counts as far evidence at its true distance, so verdicts are unchanged.
- The table's informational `evidence_basis` column (`local`, `pollen` or `mixed`) records which kind of evidence gave a fossil support row. The provenance sidecar counts rows downgraded or capped by these rules.
- `--pollen-distance-factor 1 --pollen-max-tier native` switches the rules off and switches the rules off, so the table is built without them and without the column.

A verdict is only issued when **all** of the following hold (otherwise the taxon stays neutral):

- an NCBI taxonomy is given (`--nodes`/`--names`);
- a GBIF layer was loaded for the site (every requested group's native-tier GBIF query succeeded). Fossil absence cannot separate "never present" from "present but unsampled" for living taxa, and the fossil pool cannot reliably tell extinct from living taxa, so without GBIF no verdict is written;
- the taxon's eco-group (mammals, birds, fish, amphibians, insects, reptiles, plants, fungi) is sampled around the site: at least 25 distinct 0.5-degree cells within the exclusion radius on the site's landmass, **spread around the site like the whole evidence pool** (8 bearing sectors plus the inner core; sectors holding at least 75% of the pool's cells must each have at least a quarter of the group's expected share). A group dense on one side only — e.g. a query that silently returned only one side of a region — gets no verdicts. A balanced group with at least 13 local cells may use a doubled radius, except plants (clustered pollen sites, strong floristic turnover across such distances);
- ectotherm groups (amphibians, reptiles, fish, insects) failing that test only get verdicts from a documented same-continent range edge (enough far records on the site's own landmass, none within twice the exclusion radius); records on other continents never count for them;
- enough independent far cells: 8 (mammals and others), 15 for birds and plants (pollen types are coarse, plant genera often span continents, pollen travels far);
- no record of the taxon (or of its subspecies, for a species) near the site, the taxon is not on the never-implausible list (`--never-implausible FILE` replaces it, `--no-never-implausible` switches it off; the bundled list holds Homo sapiens, the domesticates, 19 crops, human commensals and Equus ferus) and not in a no-verdict clade (`src/fillet/data/plausibility/no_verdict_clades.tsv`: marine mammals, fish, sea turtles, sea kraits and true sea snakes, the marine iguana, green and charophyte algae, pelagic and strongly migratory bird families);
- for a genus verdict, additionally no species of the genus has palaeo support and GBIF lists no species of the genus.

GBIF observation records (basis `HUMAN_OBSERVATION` + `MACHINE_OBSERVATION`, FlyGuide `--basis human_machine`) meet the palaeo layer as follows:

- A GBIF species gives native or nearby support only with at least `--gbif-min-observations` (default 3) observations in that tier's window; otherwise the next wider qualifying tier is used, or the taxon gets a `neutral_gbif_few_observations` row (weight 1.0). One or two records of a stray, an escape or a zoo animal are not presence. Across the regions used to calibrate these defaults the number of species with 1, 2 and 3 observations roughly halves at each step, the signature of a tail of one-off records.
- `--gbif-min-observations-groups GROUP=N,...` (default `algae=1,fungi=1,microbes=1,protists=1`; `none` applies the global minimum to every taxon) lowers that minimum for fungi, algae, protists and microbes, assigned from the GBIF kingdom and phylum. These organisms are recorded by few specialists, so a single record is informative: in the calibration data 33% of fungal and 35% of chromist taxa have a single record, against 23% of animals and 17% of plants, and strays, escapes and zoo animals are an animal and garden-plant problem.
- When a taxon meets every implausible criterion (or would, but is a non-flying member of a no-verdict clade, such as a zoo penguin; flying migrants and vagrants keep their GBIF rows) and GBIF has at least the effective minimum number of observations (`--gbif-min-observations` or its group override) in the native or nearby windows, `--gbif-palaeo-conflict neutral` (default) writes a `neutral_gbif_palaeo_conflict` row: weight 1.0, no eco_support. Modern records at a site whose fossil record says the taxon was absent are mostly introductions (grey squirrel and raccoon in Europe, red deer and stoat in New Zealand), escapes or captive animals; a true native with a sparse fossil record only loses its boost. `--gbif-palaeo-conflict support` lets at least 3 observations replace the verdict with a support row. With fewer native/nearby observations than the minimum the verdict stands (one zoo giraffe does not cancel the fossil evidence). At least 3 broad-tier observations soften a verdict to 0.55 under both settings.
- `fillet plausibility` and `fillet batch` (for its per-sample tables) both accept `--gbif-palaeo-conflict`, `--gbif-min-observations`, `--gbif-min-observations-groups`, `--pollen-distance-factor` and `--pollen-max-tier`; all five are part of the per-sample cache key.
- When fossil and GBIF support reach the same tier, the fossil label (`fossil_native`, ...) is kept.

**Domesticates, crops and introduced species.** Modern GBIF records of a cow, cat, pig, maize plant or garden tree are farm, feral, garden and zoo records: they say nothing about the taxon's presence at the site in the sample's period. So, by default, a taxon on the never-implausible list (or descending from a listed taxon; ancestors such as wild *Canis lupus* are not included) never gets support from GBIF alone: its GBIF-only row is written as `neutral_never_implausible` (weight 1.0, no eco_support). Fossil and archaeological rows are treated according to the taxon's `class` in `never_implausible.tsv` (an editable column: `domesticate`, `crop`, `introduced` or `wild_or_human`; when blank it is derived from `reason`). For `domesticate`, `crop` and `introduced` taxa, a fossil-derived row (`fossil_native`, `fossil_nearby`, `fossil_broad`) is also capped to neutral: weight 1.0, no eco_support, category `neutral_capped_<fossil category>` (for example `neutral_capped_fossil_native`), source `palaeo_geo`, with the `palaeo_*` and `evidence_basis` columns still showing the evidence that was seen. Coarse PBDB age bins and misdated records of cattle, cats, pigs and crops would otherwise give them support in sample periods that predate their arrival. Only the three `wild_or_human` entries keep their fossil support rows (the wild horse *Equus ferus*, whose Pleistocene record, e.g. Yukon MEGA14C dates, is genuine; *Equus caballus*, which is a separate NCBI species taxid from *E. ferus* and is where many Pleistocene caballine horse reads land, so it is classed `wild_or_human` by default; and *Homo sapiens*); to treat *E. caballus* as a domesticate (capped fossil rows) set its `class` to `domesticate` in a copy of the list passed with `--never-implausible FILE`. Modern GBIF records cannot upgrade a fossil row for any listed taxon. Wild ancestors of a listed taxon (*Canis lupus*) are unaffected. *Sus scrofa* shares its taxid with the domestic pig and is therefore classed `domesticate` and neutral: wild boar in the Pleistocene gets no boost either (accepted cost). To re-enable support for such a taxon, declare it plausible (below), e.g. `--plausible-taxon "Sus scrofa"`, or reclassify it by editing its `class` cell in a copy of the list passed with `--never-implausible FILE`. The class map is part of the per-sample cache key and of each table's provenance (`never_implausible_classes`, `gbif_merge.never_listed_fossil_capped`). Support resting on pollen alone does not count for these taxa (maize or cereal pollen cannot separate cultivation at the sample's age from later farming or contamination); such a taxon is neutral unless a macrofossil / archaeological record supports it. Taxa that are not on the list but meet the fossil-verdict criteria are already handled by the conflict rule above (neutral 1.0, no penalty), so an introduced species such as the red fox in Australia is neutral, not boosted (and not penalised when modern observations are present). The GBIF layer cannot tell zoo or garden records from wild ones: FlyGuide's `gbif_query.py` filters on `basisOfRecord` only and facets observation counts per species, so `establishmentMeans` / captive / cultivated flags are not used (a possible future FlyGuide change); the minimum-observation rule above and the captive/cultivated-prone list (next paragraph) are the protections against zoo and garden records.

**Captive- and cultivated-prone clades.** A short bundled, researcher-editable list (`src/fillet/data/plausibility/captive_prone.tsv`; columns `taxon`, `rank`, `reason`, `note`; every entry carries a reason) names zoo and aviary animals (Humboldt, African, Adelie, chinstrap, emperor and macaroni penguins, macaws, two Moluccan cockatoos, the American flamingo, the Indian peafowl, giant and red pandas, ring-tailed lemur) and widely planted ornamental or forestry plants (*Wollemia*, *Ginkgo*, *Metasequoia*, *Sequoiadendron*, coast redwood, *Cryptomeria*, deodar cedar, windmill palm, *Buddleja davidii*, two *Hydrangea*, three *Pyracantha* and nine *Cotoneaster* species, garden privet) whose modern observation records mostly come from collections and gardens. For a listed taxon (itself or a descendant, never an ancestor) support that would come from modern GBIF observations, or from pollen alone, is capped neutral: category `neutral_captive_prone`, weight 1.0, no eco_support. A real local fossil or archaeological record is not capped (unlike a domesticate's coarse-binned record, it evidences a real past population) and GBIF cannot upgrade it; implausible verdicts, conflict-neutral rows and other categories are unchanged. Entries are at genus level only for clades with no wild population in the regions used to calibrate these defaults, and at species level where the genus has wild natives there (so a wild Magellanic penguin, Australian cockatoo, Vietnamese *Hydrangea*, European *Cotoneaster integerrimus* or southern-European *Pyracantha coccinea* keeps its support; *Phoenicopterus roseus* and *P. chilensis* are wild and not listed, *P. ruber* is native only to the Caribbean region and is). The list is deliberately short and incomplete. `--captive-prone FILE` replaces it, `--no-captive-prone` switches it off, and a taxon declared with `--plausible-taxa` / `--plausible-taxon` bypasses it; these work on `fillet plausibility`, `fillet batch` and `tools/build_frozen_plausibility.py`, and the list hash is in the cache key and each table's provenance (`captive_prone`, `captive_prone_unmatched`, `gbif_merge.captive_prone_capped`).

**Plausibility review sheet.** Fillet never re-ranks a taxon on ambiguous plausibility evidence, but it tells you which calls rest on such treatment. `taxon_summary.tsv` and the viewer metrics gain two annotation-only columns, `plausibility_category` (the raw category of the regional-table row that decides the taxon's eco_support) and `plausibility_review` (`domesticate_neutral`, `gbif_palaeo_conflict`, `few_observations`, `pollen_capped`, `captive_prone_neutral`, `implausible`, or blank), plus a `plaus_review:<value>` token in the `flags` column; no weight, tier, eco_support or call depends on them. When any taxon is flagged, `fillet classify` / `fillet batch` also write `<prefix>.plausibility_review.tsv` (and, when `openpyxl` is installed, a `.xlsx` twin with a decision dropdown; openpyxl stays an optional extra) listing only the flagged taxa present in that run: `taxon`, `taxid`, `category`, `why_flagged` (domesticate rows also carry `age_dependent` when the sample age is known, since their treatment depends on the age), `evidence` (region, GBIF count, palaeo distance and far cells, evidence basis; neutral-by-design rows omit the native-tier GBIF count, which is not what they rest on), `sample_age_years` (years), `reads`, `tier`, and three blank columns for you: `researcher_decision`, `plausible_from_ka_BP`, `note`. Set `researcher_decision` to `support` (optionally with `plausible_from_ka_BP`) for the taxa you know were present, save as TSV or XLSX, and pass the file back with `--plausible-taxa` on `fillet plausibility` / `fillet batch`; rows are matched by `taxid`, else by name, and blank or `neutral` rows are ignored. A decision takes effect through a table rebuild (the neutral rows no longer carry their original GBIF tier, so they cannot be re-weighted after the fact); the sheet content is part of the cache key. `researcher_decision=penalise` is recognised but rejected with an error: ambiguous taxa are never down-ranked on request.

*Researcher a-priori knowledge.* If you know a taxon was present, declare it plausible: `--plausible-taxa FILE` (TSV with columns `name`, optional `plausible_from_ka_BP`, `notes`; the bundled `src/fillet/data/plausibility/plausible_taxa.tsv` is empty) and/or the repeatable `--plausible-taxon "NAME[:KA]"`, on `fillet plausibility`, `fillet batch` and `tools/build_frozen_plausibility.py`. A declared taxon and its descendants get full GBIF support, no palaeo verdict and no fossil cap (its fossil rows keep their usual weights). `plausible_from_ka_BP` makes the declaration time-aware: a sample whose `--age-years` is no older than that many thousand years is covered, an older one is not (`Zea mays:1.5` is plausible at 500 or 1500 years, and stays neutral at 7000; maize reached southern Ontario about 1.5 ka BP, so use the arrival age of the taxon at your site, not its domestication age elsewhere). `NAME:KA` needs a finite number >= 0 (`nan`, `inf` and negative values, and an empty tail as in `Zea mays:`, are errors); `taxid:4577` (prefix in any case) addresses a taxon by taxid. A name may itself contain a colon (`E. coli O157:H7`): the text is split at its last `:` only when what follows is a number, otherwise the whole string is the name (so a misspelt age such as `Zea mays:abc` is read as a name, matches nothing and is reported as unmatched). Input files may be UTF-8 with a BOM, must be tab-separated (a comma-separated file is an error, not an empty list), and a review sheet with conflicting rows for one taxon (support and neutral, or two different ages; also when one row is keyed by taxid and another by the same taxon name) is an error. Conflicts between two different spellings or synonyms of one taxon are not detected. `fillet batch` and `fillet plausibility` check all of these inputs up front (they are still re-read for each table build), so a bad or unreadable file (including a corrupt or mis-named `.xlsx`) or `--plausible-taxon` spec stops the command at once with an `Error:` message instead of surfacing mid-run. Declared names or taxids that match nothing in the taxonomy are logged as a warning and listed in the provenance. A declared taxon whose only evidence would have been an implausible verdict gets an explicit neutral row (`neutral_declared_plausible`, weight 1.0), so the verdict of its genus cannot penalise it; the `palaeo_*` and `evidence_basis` columns of that row still show the verdict evidence that was overridden. When lists are nested (a species inside a listed genus) the nearest listed taxon decides. Caveat: neutral rows carry no eco_support, so with `enable_eco_implausibility_filter` switched on (default off) `eco_implausibility_flag` can still fire for species-rank neutral taxa and its 0.5 weight is then applied to them; with the default off it only shows in the audit and GUI badge. The declarations and the file content are part of the per-sample cache key and of each table's provenance (`plausible_taxa`, `plausible_taxa_unmatched`); the default (empty) list reproduces the neutral baseline.

Genus verdicts are only issued when every named NCBI species of the genus has its own species verdict at the site (a genus row would otherwise reach congeners without fossil records through the regional prior). Bats are treated like birds (15 far cells, doubled blocking distances). When one name matches several NCBI nodes, the resolver takes the genus over its own nominotypical subgenus, and a single genus or species over subgenus/section/series-rank homonyms; other homonyms stay ambiguous and are dropped.

Names are resolved against NCBI (scientific name, names.dmp synonym, the curated `data/palaeo_db/name_aliases.tsv`, unique spelling variant, genus). A record that only resolves through a synonym and lies on a continent where the taxon has no record under its accepted name (an old name re-used for a different regional species) is kept as an uncertain identification: it still blocks a verdict but gives at most broad support. Unresolved names are listed in the table's `.unresolved_names.tsv` companion.

**Classifier side.** Rows are matched by taxid first. A row found by name is only used when it can describe the hit's taxon — the same taxid, or, for rows without a taxid, a kingdom (else phylum) that appears in the hit's lineage — so homonym genera (the plant and bird *Morus*, the grass and nematode *Setaria*) never share a weight or eco_support. eco_support looks up the taxon, then (species only) its subspecies, then its ancestors down to genus; the first matching level decides. Which tiers confer eco_support is set in the config:

```toml
[summary]
eco_support_min_tier = "nearby"   # "native", "nearby" (default) or "broad"
```

**Frozen tables.** `tools/build_frozen_plausibility.py` builds the same tables for many sites fully offline from cached raw PBDB/Neotoma responses. `--gbif-cache-dir DIR` replays an observation-only `gbif_query.py` response cache through Fillet's own per-sample GBIF code path with networking disabled (a cache miss stops the build with exit code 2); without it, a per-site table's GBIF rows are reused but can never override a verdict.

---

### 13.3 `fillet assembly-candidates` — Assembly readiness assessment

Analyses the current classification results and assigns each organism a coverage class (A-D) for suitability for reference-mapped or de novo genome assembly. Fillet classifies a conservative subset of mappable reads (conserved regions get LCA-elevated away from species level), so raw read counts are corrected by genome-type factors before estimating coverage:

| Genome type | Correction factor | Rationale |
|-------------|------------------|-----------|
| Mitochondrial | 2.0× | Empirical median observed across a small sample of gargammel-simulated animal mitochondrial genomes |
| Chloroplast | 3.0× | Limited data; kept conservative |
| Bacterial genome | 2.5× | Empirical median ~1.3×; 2.5× includes a preprocessing buffer |
| Nuclear (eukaryote) | 7.0× | Rough estimate; highly variable (20–1000× range observed in testing) |

**Coverage classes (A-D)**: the class is computed from the exact base-level depth of the taxon's primary reference, using all of the taxon's directly assigned reads. It is display/export only (classification never reads it) and is a different scale from the T1-T6 evidence tiers. The class order (A-D) is also what `--min-tier` filters on (A is best; D is not a candidate).

| Class | Criterion | Interpretation |
|-------|-----------|----------------|
| A | ≥80% of the reference covered at ≥3× | Assembly candidate (reference-mapped assembly viable) |
| B | ≥80% at ≥1×, or ≥50% at ≥3× (not A) | Partial coverage; worth attempting |
| C | ≥50% at ≥1× (not A/B) | Low coverage; unlikely to assemble well |
| D | <50% of the reference covered at ≥1× | Not a candidate |
| ? | fewer than 10 direct reads, or no alignment coordinates | Coverage not evaluated |
| COMPETITIVE | Two or more species in the same genus are both class A/B and have `direct_conflicted_fraction` > 0.30 | Do not assemble independently; reads are ambiguous between species |

```bash
fillet assembly-candidates results/MySample/Libraries/MySample.fillet

# Filter to coverage class A/B bacteria only:
fillet assembly-candidates MySample.fillet \
    --kingdom bacteria --min-tier B --format tsv --output candidates.tsv
```

> **Important caveat**: Correction factors are preliminary estimates based on theoretical considerations. They have not yet been empirically calibrated against systematic mapping experiments. Treat tier assignments as a screening tool, not an absolute guarantee. Always validate with a direct mapping step (BWA, Bowtie2) using the classified read names.

The assembly candidates view is also available in the GUI under **Analysis → Assembly Candidates**.

#### Precomputed GUI caches (`gui_cache_assembly`, `gui_cache_topn`, `gui_cache_damage`, `gui_cache_coverage`, `fillet add-gui-cache`)

The Assembly tab needs each read's position on its reference, the Alignment tab the best reads of a node, and the Damage and Coverage tabs the alignments of every read of a node. On a multi-gigabyte `.fillet` that is a scan of the whole `read_assignment` table (minutes), so small, derived, display-only caches are stored with the file:

| Cache | Table(s) | Used by | Content |
|-------|----------|---------|---------|
| `assembly` | `assembly_candidates` | Assembly tab | per sample × taxon × reference accession: `n_reads`, `n_direct`, `ref_len`, `bases_ge1x`, `bases_ge3x`, `breadth_1x`, `breadth_3x`, `mean_depth`, `longest_gap`, readiness `grade` (A–D or `?`, same rules as the tab), `competitive` flag + `genus_taxid`; at most 10 accessions per taxon (the primary is `is_primary=1`: most reads, ties → smallest accession) |
| `topn` | `gui_topn_reads` | Alignment tab (`ViewerDB.reads`, ordered, limit ≤ 500) | per sample × taxon the rowids of the 500 best reads by posterior (ties in file order) |
| `damage` | `gui_damage_taxon` | Damage tab (curves, fragment-length plot, pooled terminal rates) | per sample × taxon (reads assigned directly to the taxon): `n_reads`, `n_aln`, and as little-endian int64 arrays the C→T hit counts and reference-C observation counts at 5′ positions 1–25 and the G→A hit counts and reference-G counts at 3′ positions 1–25 (positions 11–25 are the interior baseline), plus a read-length histogram for 25–90 bp |
| `coverage` | `gui_cov_ref`, `gui_cov_taxon` | Coverage tab (default view of a freshly selected node) | per sample × taxon × reference accession: name, reference length, `n_reads`, `n_iv` (reads with both coordinates), `n_valid` (start < end), the 1,000-bin depth array used by the coverage score (`depth_z`, zlib int32) and every valid read interval packed with its posterior (`iv_z`); per sample × taxon the read total |

Damage and coverage are additive over reads, so a node (leaf, internal, merged multi-node) is a **sum over its own and all descendant taxa**: the tabs show exact all-read numbers without decoding reads. The caption reads "all N reads (precomputed)" instead of "≤400-read preview"; the Damage tab's button then becomes *Recompute from reads* (the live path, for verification), and a cap chosen in the Coverage tab's bar or *Load entire node* always reads the reads live. The coverage score is bit-identical to the live computation over the same reads; the per-reference depth profile uses every read; the read bars are an evenly spaced sample of at most 2,000 (read ids are not cached). The fragment-length mode of a tie is the shortest length (the live path takes the first read seen).

Both are listed in `gui_cache_meta` (`schema_version`, `builder_version`, `tables`, and one `cache:<name>` JSON row each with `complete`, `format`, `rows`, `params` and a `source` fingerprint = max read rowid, number of summary rows, `created_at`).

* **New files:** `fillet classify` / `fillet batch` write the tables inside the `.fillet`, in the same transaction, from the reads already in memory (the damage and coverage numbers are accumulated in the export loop from hits it decodes anyway, no second decode). Switch them off with `[export] gui_cache_assembly = false` / `gui_cache_topn = false` / `gui_cache_damage = false` / `gui_cache_coverage = false`. Classification columns, summaries and gates are identical with the caches on or off (tested); a failure to build a cache only prints a warning.
* **Existing files:** `fillet add-gui-cache FILE.fillet [--only assembly|topn|damage|coverage] [--force] [--sample S] [--threads N] [--nice N] [--limit-reads N] [--dry-run] [--inplace] [--out PATH] [--check]` writes a **sidecar** `FILE.fillet.guicache` and never rewrites the original (a 10 GB file stays byte-identical). The GUI and `fillet assembly-candidates` ATTACH the sidecar automatically. `assembly`, `damage` and `coverage` come out of ONE sequential, rowid-ordered pass over the payloads (each payload is decoded once; about 300 s CPU per million read rows, I/O bound on a network drive: expect roughly 6–15 minutes per 10 GB; use `nice -n 19 ionice -c3` on a shared host); only the missing caches are built, and a valid in-file cache is not rebuilt; `topn` is index-only (about a minute). The build writes a temp file and installs it into the sidecar in one transaction, so a cancelled or failed build leaves nothing behind; it refuses to run while another process is writing the file (`-journal`/`-wal` present) or another builder holds `<sidecar>.lock`. `--inplace` copies the tables into a raw-SQLite `.fillet` instead (never for zip-container files). `--limit-reads N` is for benchmarking only: such a sidecar is marked `complete=0` and is never used by readers. `--check` compares the cache with an independent live computation on a sample of taxa.
* **Staleness and fallback:** a cache is used only if it is complete, its `format` is understood and its fingerprint matches the file; otherwise the panels fall back to the live path (slower, same numbers; the Assembly tab shows a banner with a *Build cache (sidecar)* button). `fillet merge` does not copy caches; run `add-gui-cache` on the merged file.
* **Query-plan fix (all files):** `ViewerDB.reads()` filters samples with `+sample_id` (and omits the filter when every sample is selected) so SQLite walks the taxon index instead of the whole table; this makes the Alignment/Coverage/Damage bottom panels answer in seconds on files that previously never finished.

#### Reference annotations: pre-fetch and the `annotations` cache (`[annotations]`, `fillet fetch-annotations`)

The alignment window's gene track and the Coverage tab's per-gene table need the GenBank record (FEATURES table) of each reference accession. Fillet can make those ready before you open the file (opt-in: automatic fetching is off by default):

* **What is fetched.** The accessions the viewer shows: for every taxon with at least 10 direct reads, its busiest `per_taxon` (default 3) reference accessions, taken from the `assembly` (else `coverage`) cache, else from bounded indexed queries of the file (no payload scan; at most 200 rows per taxon). Taxa are ordered by direct reads, so a `max_records` limit (default 300) drops the least important first. References longer than `max_record_bp` (default 2 Mb, i.e. nuclear chromosomes and most bacterial genomes) are not fetched automatically; raise it if you want them (a 4 Mb bacterial record is about 8-10 MB of text). Only accession numbers go to NCBI.
* **Where it comes from.** In order: the annotation cache `~/.cache/fillet/annotations` (`<accession.version>.gb`; override with `FILLET_ANNOT_CACHE`), the `[annotations] local_dirs` / `--local-dir` sources (directories of `<accession>.gb|.gbk|.gbff[.gz]` files, or multi-record GBFF files, e.g. a RefSeq mirror or FlyGuide's `gb_cache`), then NCBI `efetch` (`db=nuccore`, `rettype=gbwithparts`) in batches of 10, at most 3 requests per second (10 per second when the environment variable named by `api_key_env`, default `NCBI_API_KEY`, holds an NCBI API key; the key is never logged or stored), with retry and back-off on HTTP 429/5xx and timeouts, atomic writes and an integrity check (a truncated or non-GenBank reply is discarded). It is resumable (cached records are never fetched again; accessions NCBI does not know are remembered for 30 days) and never raises: offline, firewalled or failing network ends in a one-line summary. HTTP(S) proxy environment variables are honoured.
* **At run time.** `[annotations] prefetch = "false" | "auto" | "true"` (default `false`: a run never contacts NCBI; set `auto` or `true` to opt in, or use `fillet fetch-annotations` afterwards; the environment variable `FILLET_NO_ANNOT_PREFETCH=1` disables the automatic step regardless of the setting). With `auto` or `true`, after the `.fillet` is written (and after the authenticity overview), `fillet classify`/`fillet batch` run a post step that probes NCBI (never longer than 5 s; `auto` skips everything when the probe fails), fetches the records within `max_seconds` (default 900) and builds the `annotations` cache. It only adds the cache directory and the `FILE.fillet.guicache` sidecar; the `.fillet` itself is not touched and no classification result can change (tested byte for byte). A one-line summary is printed (`[Fillet] annotations: ...`) and stored in the cache's `gui_cache_meta` row. A failure never fails the run; `prefetch = "false"` never touches the network.
* **For existing files.** `fillet fetch-annotations FILE.fillet [--taxa top:N|all-shown|FILE.txt] [--cache DIR] [--local-dir PATH ...] [--offline] [--max-records N] [--dry-run] [--api-key-env VAR] [--no-table] [--workers 1|2]`. `--dry-run` lists the counts and an estimated download size without writing anything; `--taxa FILE.txt` takes taxids and/or accessions. Frozen builds written before the hook existed get their annotations this way (run `fillet add-gui-cache FILE` first if the file has no assembly cache: the accession list is then instant).
* **The `annotations` cache** (`fillet add-gui-cache FILE --only annotations`, or the last step of `fetch-annotations`; sidecar, never rewrites the original): tables `gui_annotations` (`accession, version, feature_type, start, end, strand, name, product, gene, locus_tag, note, segments`; feature types gene, CDS, rRNA, tRNA, misc_RNA, D-loop, misc_feature; coordinates 1-based inclusive; `segments` holds the pieces of a spliced or origin-spanning feature) and `gui_annotation_records` (`accession, version, organism, length_bp, topology, status, n_features`), parsed from the cached GenBank files with the same dependency-free parser the alignment window always used (`parser="biopython"` is available and tested for parity; `auto` is not used by default so the table is identical on every machine). The alignment window and the Coverage tab use the table automatically; accessions that are not in it fall back to the GenBank cache directory, so the manual **Fetch annotations** button (with its confirmation) keeps working. `--check` verifies the table against a fresh parse. A table is ignored when the file it was built from has changed.
* **Gene-level coverage (reference-mapping aid).** When annotations exist for a shown reference, the tooltip of its name label in the Coverage tab lists, per gene/CDS/rRNA/tRNA/D-loop: reads overlapping it, breadth (fraction of its bases covered at 1x or more) and mean depth, from the same read intervals as the coverage track (all reads of the node when the precomputed coverage cache is used, else the loaded reads; a `gene` feature duplicating a CDS/RNA span is listed once). Intervals are the stored best-hit start/end on the reference, treated as 1-based inclusive. It is a quick guide to which parts of a reference the reads support, not a statistic used by any classification step.

---

### 13.4 `fillet read-fate` — Read fate funnel

Produces a per-stage funnel table showing where every read went from raw input to final classification outcome. Useful for understanding pipeline efficiency, diagnosing low classification rates, and providing methods-section read-count statistics.

```bash
fillet read-fate results/MySample/Libraries/MySample.fillet
```

**Output stages** (there are two stages, preprocessing and classification):

| Stage | Fate categories |
|-------|----------------|
| preprocessing | `input`, `dropped_dedup`, `dropped_adapter`, `dropped_short`, `dropped_quality`, `passed_preprocessing` |
| classification | `assigned`, `unclassified_no_hits`, `unclassified_em_demoted`, `unclassified_lca_broad`, `unclassified_rank_capped`, `unclassified_other`, `contamination_flagged` |

`novel` is not a per-read fate at all — it is a derived totals-only value (`classify_total − assigned − unclassified_no_hits`), shown only in the funnel's summary row.

> **Note**: preprocessing drop counts (dedup/adapter/length) are available only for samples whose run wrote a `pipeline_summary.json` file. Other samples show classification-stage counts only.

The `novel` figure — reads that aligned to the database but could not be classified — represents candidates for unknown organisms. Export unclassified reads for BLAST or de novo analysis (there is no `--status novel` value to filter on; omit `--status` to export everything unassigned):

```bash
fillet export-unassigned MySample.fillet --output novel_reads.tsv
```

The read fate view is also available in the GUI under **Analysis → Read Fate**.

#### 13.4.1 Read-fate ledger

The funnel above answers "how many reads had each fate." The ledger answers "what happened to *this specific read*" — one row per input read, spanning preprocessing → screening → alignment → hit filtering → RELIC-LCA → post-classification taxon filters, with a single `final_fate`/`fate_stage`/`decision_maker`/`decision_detail` naming exactly what happened and why. It's built by streaming the assignments file plus the dropped-read populations rather than holding anything in memory, so it scales to full real-sample read counts.

**The ledger is ON by default** (`compact` tier) for `fillet metagenome`/`fillet batch`/`fillet batch-metagenome`; opt out with `--read-ledger off`:

```bash
fillet metagenome ...                       # compact ledger written automatically
fillet metagenome ... --read-ledger full    # adds tree-walk trace + per-hit evidence JSON
fillet metagenome ... --read-ledger off     # explicit opt-out
```

- `--read-ledger {off,compact,full}` (default `compact`) — `compact` (72 columns, no raw alignment evidence; measured 47 s to ~2.5 min and under 300 MB RAM per ~1.1M reads) or `full` (adds the verbose tree-walk trace and per-hit evidence JSON — measured ~7x larger gzipped). Leaving it on also enables the reads-that-never-aligned population and the preprocessing per-read tracking that population needs (real adapter/dedup drop TSVs, `read_origin.tsv`, fastp/AdapterRemoval discard files), automatically — no separate flags to remember. Library-level callers of `run_metagenome_pipeline()`/`run_batch_metagenome_pipeline()` keep the old `off` default (only the CLI flips it), so classify-only/variant drivers are unaffected unless they ask for it.
- **Raw vs final taxon.** `assigned_*` columns are the raw RELIC-LCA output. `final_taxid`/`final_name`/`final_rank`/`was_filtered`/`filter_reason` are what `final_classifications.tsv` and the GUI show: a taxon removed by a hard taxon-level filter (composite authenticity, stacking) is rolled up to its nearest surviving ancestor. Such reads have `final_fate=assigned_rolled_up` — they are *classified at a higher rank*, not lost. `final_fate=excluded_by_filter` is reserved for the vanishingly rare case where no ancestor survives; `assigned_filtered_unresolved` means the filter fired but neither `final_classifications.tsv` nor a taxonomy was available to resolve the ancestor.
- In `read_fate_report.txt`/`fillet read-fate`, `FINAL ASSIGNED` = assigned + rolled-up reads, `NOVEL / UNKNOWN` = only aligned-but-unclassified reads (EM-demoted, LCA too broad, rank-capped, other), and reads with no hits/no alignment and contaminant-flagged reads are reported on their own lines. (The persisted/DB key for the rolled-up bucket is still `excluded_by_filter`, now labelled "Classified at higher rank (taxon filtered; rolled up to ancestor)".) For classify-only reruns with no raw read count the percentages are relative to trimmed/merged reads, and a warning says so.
- Without a screening directory (e.g. classify-only reruns of an old run) the `kraken_*` columns are blank by design; reads discarded by fastp/AdapterRemoval before `trimmed.fasta` exist (`preprocess_trim`) appear only if the run had per-read tracking on (otherwise they are not recoverable).
- `--read-ledger-format {csv.gz,tsv.gz,csv,tsv}` (default `csv.gz`) controls compression/delimiter independently of tier.
- `--read-ledger-in-db` also loads the full ledger into a `read_ledger` table inside the `.fillet` database for GUI random-access drill-down. Off by default — `.fillet` is the shareable/compressible artifact; a multi-GB ledger inside it by default would work against `fillet compress` and collaborators.

The ledger is written to `Analyses/<sample>/{sample}.read_ledger.csv.gz`, alongside a `{sample}.read_ledger.manifest.json` recording the tier, row count, sha256, and a reconciliation block confirming every input read appears exactly once. The manifest is always mirrored into the `.fillet` database's `read_ledger_manifest` table (§10.4), independent of `--read-ledger-in-db`.

**Building a ledger for a run that's already finished**, without re-running the pipeline:

```bash
fillet read-fate results/MySample --rebuild-ledger
fillet read-fate results/MySample --sample MySample --rebuild-ledger --ledger-tier full
```

`PATH` here must be the batch/metagenome output directory (not a `.fillet` file), since a rebuild reads preprocessing/screening intermediates from `RunData/` in addition to `Analyses/`. Omit `--sample` to rebuild every sample found under `Libraries/*.fillet`; a per-sample failure is reported individually rather than aborting the rest of the batch.

`--rebuild-ledger` works even for runs made *before* `--read-ledger` existed:

- Adapter-remnant and dedup drops are recovered via `reconstruct_preprocess_drops()` from `trimmed.fasta` and `dedup.fasta` in `RunData/<sample>/preprocessing/`: the dropped set is `trimmed minus dedup`, and each drop is classified by *sequence* — a drop whose sequence also survives in `dedup.fasta` is a dedup drop, otherwise it is an adapter-remnant drop (confirmed by re-running the adapter predicate, which also recovers pattern/offset/mismatches). `adapter-checked.fasta` and its `.done` file are deliberately not trusted (older runs regenerated them after dedup, which made every drop look like an adapter remnant); any drop that cannot be explained is counted and reported in the manifest `warnings`. `duplicate_of` is not derivable after the fact.
- The zero-alignment population always closes regardless of tracking history — it's computed as "present in `dedup.fasta`, not accounted for by a `read_assignments.tsv` row", matching by read ID **and** sequence (read IDs are heavily non-unique in real libraries), so every `dedup.fasta` record appears exactly once. No dependency on the MAF file.
- If a run already has the real per-read tracking files (`track_read_fate` was on, but a ledger simply wasn't built at the time), those are used directly in preference to reconstruction — reconstruction only fills in whichever category, if any, still lacks a real file. This is why there's no separate "rebuild from scratch" vs. "export from an already-tracked run" flag: `--rebuild-ledger` is the same code path either way.
- `origin_tsv_path`/kraken per-read files have no retroactive-recovery path at all (no raw per-read screening/preprocessing-origin file was ever written for a pre-tracking run) — those columns degrade to blank, same as any other missing input.

`--ledger-tier {compact,full}` / `--ledger-format {csv.gz,tsv.gz,csv,tsv}` on `--rebuild-ledger` mirror the live `--read-ledger`/`--read-ledger-format` flags above.

**Reading the ledger**: `final_fate` is the single column to filter or group by for "what happened to my reads." `fate_stage` (one of `preprocess_trim`, `preprocess_adapter_remnant`, `preprocess_dedup`, `alignment`, `hit_filter`, `relic_lca`, `post_filter`, `passed`) and `decision_maker` (the specific function/predicate responsible — e.g. `RelicLCAClassifier._hit_passes:min_bitscore`, `em_coherence_lift`, `_apply_rank_cap`) narrow down *where* and *why*. `ledger_key` is a per-row-unique identifier (`read_id` plus an occurrence counter, since a read ID can legitimately repeat across combined populations) — this is the drill-down key the GUI uses (below).

The ledger view is also available in the GUI under **Analysis → Read Fate → Open ledger…**, once one has been built for the sample (live `--read-ledger` or `--rebuild-ledger`).

---

### 13.5 `fillet compress` / `fillet decompress` — Portable archives

Fillet databases typically compress 8–12× due to the largely textual and tabular content of the SQLite format. Two archive formats are supported:

| Format | Extension | Requires | Typical ratio | Use when |
|--------|-----------|----------|--------------|---------|
| ZIP | `.fillet.zip` | stdlib only | 8–10× | Sharing with non-technical users; maximum compatibility |
| Zstandard | `.fillet.zst` | `zstandard` Python package | 10–12× | Fast compression on the same machine; internal archiving |

```bash
# Compress:
fillet compress MySample.fillet                       # → MySample.fillet.zip
fillet compress MySample.fillet --format zst          # → MySample.fillet.zst
fillet compress Libraries/*.fillet --outdir compressed/

# Decompress:
fillet decompress MySample.fillet.zip
fillet decompress MySample.fillet.zst --outdir /tmp/

# GUI: File → Open compressed database… (Ctrl+Shift+O)
# GUI: File → Export compressed archive… (Ctrl+Shift+E)
```

The GUI's "Open compressed database" menu item decompresses to a temporary directory and loads the result transparently — no manual step required. The temporary file is cleaned up when the GUI session ends.

---

### 13.6 `fillet bait-eval` — Hybridization-capture bait panel evaluation

Evaluates a FlyForge-designed bare-bait FASTA (the tiled probe sequences themselves, without T7/amplification-primer sites) for on/off-target hybridization-capture competition, by running every bait through the same three-stage shape every real `fillet batch`/`fillet metagenome` sample goes through — Kraken[Uniq] screening → subset LAST database → `lastal` alignment → RELIC-LCA — pointed at the full NT database rather than a curated small reference.

Two things are deliberately tuned differently from real-sample classification, both because a bait is a designed probe, not a physical ancient DNA fragment:

- **No damage-aware scoring matrix** (`last_train_file` unset) and `damage_mode=modern` — a synthetic bait was never deaminated, so training LAST's substitution matrix on C→T/G→A patterns would apply a leniency that doesn't belong here.
- **Looser identity/candidate-inclusion floors** (`min_pident` 80→65, `top_bitscore_fraction` 0.80→0.60, `min_bitscore` 40→20 — see `fillet.baiteval.bait_eval_config()`) — Fillet's packaged defaults are calibrated to call a real ancient read's species identity with forensic confidence; a bait's question is different ("would this probe plausibly hybridize to species X's DNA"), and hybridization tolerates substantially more sequence divergence than that. The rest of RELIC-LCA's logic (cross-clade penalty, genus caps, posterior thresholds) is left untouched — those model concerns (database-representation bias, evidence coherence) that apply just as validly to a bait as to a real read.
- Kraken's own screening thresholds are also loosened by default (`--min-kraken-reads 1`, `--min-kraken-unique-kmers 20` vs. real-sample defaults of 5/50): each bait is its own tiny one-read "sample," so requiring several reads' worth of k-mer support before a candidate taxon even enters the subset database would silently exclude the rare-but-real off-target competitors this tool exists to surface.
- **Screened taxa are always rank-filtered before the subset DB is built** (`--max-seed-rank`, default `family`, same as real-sample classification), independent of `--min-kraken-reads`. KrakenUniq/Kraken2 report rows are clade-cumulative (a species' reads also count toward every ancestor up to root), so a low `--min-kraken-reads` alone cannot stop an overly-broad ancestor (root, a kingdom) from passing the threshold — expanding such a seed to its full descendant clade means extracting a large fraction of NCBI taxonomy from NT. The resolved target panel's own taxa always bypass this filter.

Real hybridization capture is a **competition** for finite bait binding capacity, not an absolute specificity threshold: a bait whose raw identity against its target looks fine in isolation can still be outcompeted in practice by the vastly more abundant bacterial/fungal environmental DNA present in a real sedaDNA extract. `bait-eval` reports two independent things per bait, never collapsed into one score:

1. **Taxonomic distance to target** (`sim_category`/`tas`) — reuses `fillet.simulation.categorize_call()` directly: does the bait's own classification call land on its intended source taxon, a near-target relative, or something taxonomically distant?
2. **Capture-competition margin** (`competition_margin_fraction`/`recommendation`) — among the bait's raw, unfiltered LAST hits (never passed through RELIC-LCA's own hit filters), does any kingdom **outside** the resolved target panel (bacteria, archaea, fungi, plants, animals, other eukaryotes, viruses — whichever the target panel does not itself occupy) score close to or better than the bait's best hit within the target panel?

Baits broadly conserved *across* the target panel's own species (e.g. a conserved locus shared by two related target-panel organisms) are never penalized — still useful for whole-genome assembly — only competition from kingdoms outside the panel counts against a bait.

**Target-panel provenance**: each bait's source reference is parsed from its own ID (FlyForge's `{ref}|b{idx}|pos{start}-{end}` tiling convention, with fallbacks for older schemes), then resolved to a taxid either automatically via `--nt-index` (the same NT accession index UniqWeight/Simulation Mode use) or explicitly via `--target-taxa` (a `ref_hint`/`taxid` TSV, for references not yet in NT). The resolved target-panel taxa are always seeded into the subset LAST database directly, even if Kraken's own screening under-calls them, so a target's own competition check is never silently empty.

**Recommendation tiers** (from `competition_margin_fraction = (best_target_score − best_offtarget_score) / best_target_score`, default `--margin-threshold 0.10`):

| Tier | Meaning |
|------|---------|
| `target_specific` | Target clearly wins (margin ≥ threshold, or no off-target hit at all) — keep |
| `borderline` | Target still wins, but narrowly — review |
| `off_target_risk` | An off-target kingdom edges out the target narrowly |
| `off_target_dominant` | An off-target kingdom clearly beats the target — drop |
| `target_unresolved` | The bait had no NT hit within the target panel at all (reference gap or unresolved ID) |

```bash
fillet bait-eval MyBaits_final_baits.fa \
    --kraken-db /path/to/kraken_dbs/kraken-uniq_nt_db \
    --blast-db-dir /path/to/blastdb \
    --nodes /path/to/taxdb/nodes.dmp --names /path/to/taxdb/names.dmp \
    --nt-index /path/to/blastdb/nt_accession_index.tsv.gz \
    --outdir bait_eval_out/
```

`--nodes`/`--names` must be a real NCBI taxdump (not `--taxonomy-tsv`) — the subset LAST DB build expands seed taxids to their full descendant clade directly from `nodes.dmp`.

Writes `{prefix}.bait_eval.tsv` (per-bait: both dimensions above plus raw hit counts/scores), `{prefix}.bait_eval_summary.tsv` (tier/category counts), and `{prefix}.keep_baits.fa` — a round-trip bare-bait FASTA (same header/sequence format as the input) containing only the kept tiers (`--keep-tiers`, default `target_specific borderline`), ready to feed directly into FlyForgeAudit's `opool` mode to build the final synthesizable oligo pool from the filtered panel.

**Lineage severity (third dimension).** The competition margin is kingdom-level, so an off-target call *inside* the panel's own kingdom (a tapeworm, human or fish sequence on an animal panel) can never move `recommendation`. Every bait's classification call is therefore also graded by where it sits: `call_status` is `target` (the bait's own reference taxon or below), `ancestor` (above it: a low-resolution call, not an off-target one), `outside` or `unclassified`. Each `outside` call gets a `severity_tier`/`off_target_severity`, relative to the closest panel target:

| Tier | Name | Call is ... |
|------|------|-------------|
| 1 | `bacteria_archaea` | a bacterium or archaeon (panel targets neither) — worst: prokaryotic DNA directly competes for capture in a eukaryote extract |
| 2 | `virus` | a virus (panel targets no viruses) |
| 3 | `non_metazoan_eukaryote` | a eukaryote in a kingdom the panel does not target (fungi, plants, protists on an animal panel; animals on a plant panel) |
| 4 | `other_phylum` | the same kingdom as a panel target, different phylum |
| 5 | `other_class_or_order` | the same phylum, different class or order |
| 6 | `near_neighbour` | the same order as a panel target (including other panel members) |
| — | `unclassified` | no call, or a taxon outside every kingdom; severity genuinely unknown |

These columns (`call_status`, `severity_tier`, `off_target_severity`, `severity_escalated`, `competition_recommendation`) are appended after the original columns, and the summary gains per-tier bait counts (`severity.<tier>_<name>`) and distinct source-reference counts (`severity_refs.<tier>_<name>`). By default they are report-only: `recommendation` is exactly the competition-margin tier. `--severity-escalate-max-tier N` (default 0 = off) moves a `target_specific`/`borderline` bait whose call is tier 1..N to `off_target_risk` (so it leaves the keep-tier FASTA); `competition_recommendation` keeps the margin-only value. `3` is the recommended setting for eukaryote panels: prokaryote, virus and other-kingdom calls are clear wet-lab risks, while tiers 4-6 usually point to a mislabelled reference or a close relative and are better reviewed by hand.

`fillet bait-eval-rescore BAIT_EVAL_TSV --nodes ... --names ... --outdir DIR [--bait-fasta FASTA] [--severity-escalate-max-tier N]` recomputes these columns for an existing `*.bait_eval.tsv` (from any Fillet version) using its own `assigned_taxid`/`target_taxid` columns, without re-running screening or alignment, and writes a new TSV/summary (plus a keep-tier FASTA when `--bait-fasta` is given). The input files are never modified.

---

## 14. Complete CLI Parameter Reference

A generated reference that lists every option the launch wizard offers, with its flag or configuration key,
effective default and the source of that default, status, a short description and the reason for the default, is in
`docs/OPTIONS_REFERENCE.md`. It is rebuilt from the same option catalogue the wizard uses
(`python tools/wizard/build_options_reference.py`), so it does not drift from the code.

### `fillet metagenome` (single sample)

The following reflects the actual `fillet metagenome --help` output rather than a hand-maintained
summary:

```
fillet metagenome
  --sample-id NAME          Sample identifier (used in output filenames)
  --outdir DIR              Output directory
  --fastq-r1 FILE           R1 paired-end FASTQ (or single-end FASTQ)
  --fastq-r2 FILE           R2 paired-end FASTQ (optional)
  --query FILE              Pre-existing deduplicated FASTA (skip preprocessing/screening)
  --nodes FILE              NCBI nodes.dmp
  --names FILE              NCBI names.dmp
  --blast-db-dir DIR        Local NCBI NT BLAST database directory
  --nt-index FILE           Pre-built NT accession index (nt_accession_index.tsv.gz); speeds up
                             repeated DB builds against the same NT version. Optional.
  --kraken-db DIR           KrakenUniq or Kraken2 database directory
  --last-train-file FILE    LAST training file (default: bundled aDNA file)
  --last-min-score INT      LAST minimum alignment score (-e). Default: LAST automatic (not a
                             fixed number). Recommended for ancient DNA: 150-180.
  --last-m INT              LAST max seed matches per query position (-m). Default: 1000
                             (Fillet default; LAST's own default is 10 -- pass --last-m 10 to
                             restore it). See section 7.9 for the full rationale. Raising
                             further (10000+) may help small organelle-only/marker-only DBs.
  --ref-mode {full,organelles-markers,organelles-only,organelles-prokaryotes}
                             Reference selection strategy (default: organelles-prokaryotes).
                             organelles-prokaryotes is recommended for mixed bacteria+eukaryote
                             aDNA/sedaDNA.
  --mode {auto,bacteria-genome,animal-mito,plant-chloroplast,fungi-its,mixed}
                             Classification parameter profile (default: auto = no profile, use
                             TOML config/explicit CLI flags only). `mixed` is recommended for
                             most aDNA work but is NOT the literal default.
  --min-kraken-unique-kmers N  KrakenUniq min unique k-mers per taxon (default: 50)
  --min-pident FLOAT        Quick RELIC-LCA override: min % identity for LAST hits. CLI default
                             is unset (None = no override); the effective default is 80.0 from
                             default_config.toml, which every run loads (the classifier's own
                             code fallback, 0, applies only if that key is removed).
  --min-aln-len INT         Quick RELIC-LCA override: min alignment length in bp. CLI default is
                             unset; the effective default is 24 from default_config.toml.
  --top-bitscore-fraction FLOAT  Quick RELIC-LCA override: fraction of top bitscore retained in
                             the candidate set. CLI default is unset; underlying base config
                             default is 0.80.
  --em-iterations INT       EM iterations (default: 1; 0 to disable/stream-mode)
  --max-stack-concentration-filter FLOAT  Hard filter: exclude taxa with stack_concentration > X
                             (bacteria-only datasets only -- unsafe for mixed-kingdom samples,
                             see --max-stack-concentration-filter-eukaryotes below)
  --max-stack-concentration-filter-eukaryotes FLOAT  Hard filter for extreme eukaryote stacking
                             (default: 0.93; disable with 0.0)
  --max-eukaryote-stacking-windows FLOAT  Max mean_windows_per_ref for euk stacking filter
  --min-unique-references-for-species INT  Min distinct reference accessions for species calls
                             (default: off)
  --ses-combined-filter INT  SES-based filter for bacteria-only datasets (default: off)
  --ses-combined-max-windows INT  Windows threshold for SES filter (default: off)
  --no-deconvolve           Disable read deconvolution (faster; use for simple samples)
  --threads INT             CPU threads (default: max(4, int(cpu_count() × 0.8)) — 80% of available CPUs, keeping ≥20% free for other users)
  --from-stage {screen,build-db,align,classify}
                             Resume from this stage (there is no separate "preprocess" choice --
                             "screen" already implies preprocessing is complete)
  --yes                     Non-interactive: accept all auto-configuration prompts
  --custom-ref-fasta FASTA [FASTA ...]  Additional reference FASTA file(s) to merge into the
                             LAST DB alongside NT sequences
  --track-dropped-reads     Write the names of reads dropped at each preprocessing step to disk.
                             Produces {outdir}/{sample}.dedup_dropped.txt (duplicate read names)
                             and {outdir}/{sample}.ku_screened_out.tsv (reads removed by KrakenUniq,
                             with a reason column). Disabled by default; add this flag when you
                             need to audit what was removed before classification.
```

**`fillet batch` accepts the same reference/alignment/classification flags.** `--ref-mode`, `--last-m`, `--last-min-score`, `--mode`, and the full "quick RELIC-LCA overrides" group (`--min-composite-authenticity`, `--max-stack-concentration-filter`, `--min-bitscore`, `--min-pident`, `--min-qcov`, and the rest of the flags listed above from `--min-pident` through `--ses-combined-max-windows`) are all available on `fillet batch` as well — they apply to the shared DB build and to every sample's classification pass. Run `fillet batch --help` for the exact current flag list. For mixed bacteria+eukaryote aDNA samples, `--ref-mode organelles-prokaryotes` is the recommended setting for batch runs, same as for single-sample `fillet metagenome`.

### Key Parameter Decisions Explained

**`--ref-mode`: what the choice changes**

Use `organelles-prokaryotes` when you need nuclear-level detection (e.g., detecting plant nuclear diversity, characterising bacterial pangenomes) or when the target organisms have poorly represented organellar genomes in NT. This mode produces more false positives from NUMTs and conserved nuclear loci; the stack concentration filter and evidence tier system help manage these.

**`--ref-mode organelles-prokaryotes-no-plant-mito`: NOT recommended, even for chloroplast-only samples**

This preset (identical to `organelles-prokaryotes` except plant mitochondrial references are dropped from the reference DB; plant chloroplast/plastid selection is unaffected) exists as an opt-in option but is **not recommended and is not the default** — plant mitochondrial references stay included by default in every other ref-mode.

A controlled comparison on one simulated library (identical inputs, only this setting changed) found that excluding plant-mito **increases** total false positives by 22.6%, with 99.6% of that increase concentrated in plant taxa — even though the test sample's plant ground truth was **100% chloroplast-derived, with zero true plant-mitochondrial reads present**. This is not intuitive (why would removing an unused reference category hurt anything?), and the mechanism was confirmed directly at the read level, not just inferred:

Plant mitochondrial genomes routinely contain "promiscuous DNA" — chloroplast-derived sequence fragments horizontally/intracellularly transferred into the mitochondrial genome, a well-documented feature of plant genome evolution. A read that is genuinely chloroplast-derived can therefore still align to a *mitochondrial* reference from a related species, purely because of this embedded chloroplast-derived content. In the reference DB that includes plant-mito, this extra competing hit is exactly what keeps Fillet's LCA resolution at a safe, higher taxonomic rank (e.g. family/order) for an ambiguous read — a correct-but-vague call. Remove the plant-mito references, and that competing hit disappears: the same read now aligns confidently to a single remaining reference (often a different, closely related species' plastid or nuclear locus) and gets committed to a specific — and often wrong — species call instead.

In short: plant-mito references act as an unintended ambiguity dampener for chloroplast reads, not just as coverage for mitochondrial reads. Only exclude plant-mito references if you have evidence for your specific dataset that contradicts this finding; do not assume that "we don't have plant mitochondrial targets in this sample" protects you from the false-positive cost.

**`--mode bacteria-genome` vs `mixed`**

Use `bacteria-genome` for soil microbiome, sedaDNA bacterial community profiling, or any dataset where eukaryote detection is not desired. This mode applies more aggressive stacking filters that are safe for bacterial genomes (large genomes → many covered windows even for genuine detections) but would incorrectly flag genuine animal detections (small organellar references → few covered windows by design).

Use `mixed` for typical ancient sedaDNA studies that expect both bacteria and macroorganisms.

**`--last-m`: defaults to 1000**

The `-m` parameter in `lastal` controls how many initial seed matches per query position are
extended into full alignments. LAST's own default is 10. On reference databases of this size a cap
of 10 discards genuine alignments of conserved reads: it silently **excludes a read's own
correct-species reference** from ever reaching the classifier at conserved loci shared by many
congeners (e.g. cervid mitochondrial rRNA) — a candidate-generation problem, not a scoring problem.
In a controlled test on simulated libraries (identical run, identical reference database, only
`--last-m` changed), raising it to 1000 cut the false-positive burden of a densely congeneric
region by about 85%, with TAS and recall both improving too; a single-species sample tested the same
way showed a smaller but real reduction (about 72%) at a small TAS cost, so the effect is real but its size
depends on how densely congeneric the sample's true community is.

`--last-m` defaults to **1000** for `fillet metagenome`/`fillet batch`/`fillet batch-metagenome`
(and for `fillet bait-eval`, for the separate reason of broad recall of off-target bait competitors).
Pass `--last-m 10` to use LAST's own default. The wall-clock cost of this setting at full
production scale has not been cleanly isolated; if alignment time becomes a concern on a very large
database, that is the first thing to check. Raising further (10000+) may help small,
organelle-only/marker-only databases even more; not validated for full-NT-scale databases
beyond 1000.

**`--em-iterations 0`**

Disables the EM step and switches to single-pass streaming mode. Use for files > 1 GB of reads where holding all read assignments in memory for the EM step would exceed available RAM. Classification quality is modestly lower for ambiguous reads but read counts are unaffected for high-confidence detections.

**`--max-stack-concentration-filter 0.10`**

A hard filter that excludes any taxon where more than 10% of its reads map to a single 50 bp window. This directly removes stacking false positives where a shared conserved locus (e.g., an rRNA gene) concentrates reads.

**Use with caution in mixed-kingdom datasets:** For bacteria, even genuine detections have broad coverage and concentrations << 0.10. But for small organellar references (small mtDNA at 16 kb), a genuine detection with 10 reads can have concentrations of 0.06–0.15 by chance. The recommended setting is 0.10 **only for organelle-only bacteria** datasets. For mixed-kingdom, use 0.15–0.20, or omit the filter and rely on the tier system.

**`--max-stack-concentration-filter-eukaryotes 0.93` (default on)**

A kingdom-specific stacking filter that applies only to plants, animals, fungi, and other eukaryotes. Unlike `--max-stack-concentration`, which is too aggressive for organellar references, this filter requires *both* extreme stacking (stk ≥ 0.93) *and* very low coverage breadth (mean_windows_per_ref < 3.0, controlled by `--max-eukaryote-stacking-windows`). This joint requirement means only taxa where virtually all reads pile on a single 50 bp window across nearly every reference accession are removed — a signature exclusive to cross-genus conserved-locus false positives (e.g., reads from *Galium* matching *Tresanthera condamineoides* solely on two conserved cp gene accessions).

Genuine TP plants and animals always distribute reads across multiple distinct windows even on the most conserved cp/mt genes. Validated on real sedaDNA data: 220+ conserved-locus false positives removed with zero genuine TP losses (grizzly bear, ivy, heather, blueberry, pine, elderberry all unchanged). **Disable with `--max-stack-concentration-filter-eukaryotes 0.0`.**

> **Note:** Unlike the SES + windows filter (`--ses-combined-filter`), which is unsafe for mixed-kingdom datasets because true-positive ancestor nodes (e.g. Boreoeutheria, Metazoa) show high SES with low windows, this filter uses stacking concentration (not SES) with a stricter joint threshold, giving it a different risk profile that is safe to leave on by default for mixed-kingdom data.

**`--min-unique-references-for-species INT` (default: off)**

Requires a species-level call to be supported by at least N distinct reference accessions (by position data). A species call backed by a single accession has no cross-accession corroboration and can arise from a conserved sequence shared between the target organism and a single accession in NT. Disabled by default; a value of 2 is a reasonable starting point for datasets where single-accession calls are suspected. When disabled, the `single_reference_species` warning flag still appears in the output for any species with `unique_references == 1`, allowing manual review without hard filtering.

---

## 15. Known Limitations and Edge Cases

### 15.1 Conserved-Locus False Positives in Plant-Rich Environments

The most persistent source of false positives in the Fillet Nuclear pipeline is plant chloroplast genes with extensive cross-species conservation: *rbcL*, *matK*, and intergenic tRNA regions. These sequences are so conserved that a read from *Carex* grass (genuine TP) and from *Triticum* wheat (FP) may be essentially identical for a 50 bp read. No amount of per-alignment weighting (UniqWeight), stacking filters, or posterior thresholds can separate them because there is no statistical difference between the alignments.

**Mitigation:** Plant nuclear chromosomes are already excluded from the reference database (the nuclear-chromosome cap for plants is 0), so the references are organellar sequences, which have more taxon-specific variation than nuclear conserved loci. The remaining FPs come from conserved cp/mt positions; these require deeper upstream filtering at the database curation stage.

### 15.2 NUMTs and Cross-Species Mitochondrial Hits

As described in Section 6.5, NUMTs can produce cross-species false positives. The signature: a taxon appears with Gini ≈ 0, SES ≈ 0 (all hits to the same small region), windows ≈ 1–2, and typically no damage signal. The tier system will assign tier 4 or 5 to such detections, flagging them appropriately.

### 15.3 Database Gaps

Organisms not represented in NCBI NT cannot be detected by Fillet. For ancient samples containing DNA from extinct taxa (e.g., mammoths), the detection depends on how well-represented close living relatives are. A woolly mammoth read will align to Asian elephant (*Elephas maximus*) and African elephant (*Loxodonta africana*) references and be assigned to genus *Mammuthus* if mammoth sequences are present in NT, or to *Elephantidae* family if only living elephant relatives are available.

**Do not assume every "surprising ancestor call" is a gap like this.** What looks like a genuine reference gap can sometimes instead be the local NT BLAST database silently returning the wrong sequence for a fraction of accession lookups, even though adequate references for the taxon actually exist in NT (see Section 6.8). A genuine gap and this kind of corruption look identical from the classification output alone; the only way to tell them apart is to check whether the expected accessions exist in the database's own index and, if so, run `fillet check-db` before concluding the reference simply isn't there.

### 15.4 Very Short Reads (< 30 bp)

LAST alignment and RELIC posterior calculation both become unreliable for reads shorter than ~30 bp. These reads are too short to carry sufficient taxonomic information, and the posterior probability space becomes nearly uniform (everything scores similarly). By default, reads below 24 bp are discarded in preprocessing. Users who need to recover sub-30 bp reads should be aware that posterior values for these reads are not meaningful.

### 15.5 The `--mode bacteria-genome` SES Filter Safety

The combined SES + windows filter (`--ses-combined-filter 40000 --ses-combined-max-windows 15`) is calibrated for bacterial genome data only. **Do not use it for mixed-kingdom datasets.** In mixed datasets, genuine TP eukaryote ancestor nodes (Eukaryota, Metazoa, Boreoeutheria) have SES > 40,000 and windows < 15 because they are high-level taxonomic nodes that receive many reads spread across many references. The filter would remove these legitimate high-level assignments.

For bacteria-only datasets, this filter is safe and removes a significant fraction of stacking false positives (approximately 47% fewer false positives in testing).

### 15.6 How the Default Scoring Settings Were Derived

The classification defaults were set by iterative end-to-end testing on simulated data with known ground truth, not by tuning a single metric.

**Validation protocol.** Four simulated regions (Patagonia, Ontario, Yukon, Western Europe) with gargammel/ART-simulated reads were run through the real `fillet classify` command with identical inputs and the same configuration for every experiment. Each experiment ("arm") was one frozen code snapshot plus one configuration, and arms were compared read by read. Every read was assigned to one category: exact true positive, near true positive, correct ancestor, moderate false positive, severe false positive, or unclassified. A false positive (FP) is a moderate or severe one. The primary figure is FP reads as a percentage of all simulated reads; the secondary figures are mean TAS, recall, mean lineage divergence, and the number of reads that moved from correct to FP (and the reverse).

**Settings changed to defaults.** Three sets of changes were adopted.

1. `assignment_package_b = true` switches on three assignment rules: (a) a posterior-threshold ladder, so a named rank between species and order that has no configured floor takes the floor of the nearest finer configured rank instead of the flat `min_node_posterior`; (c) skipping the entropy pull-up when every candidate taxon shares one genus, because the spread is then within-genus rather than real ambiguity; and (c') restricting that skip to calls that stopped on a named rank. Single-rule runs on Patagonia showed that (a) alone removes 534 FP reads (7,196 to 6,662) with 12 correct reads becoming FP, while (c) carries nearly all of the TAS gain (47k reads move from correct ancestor to near true positive).
2. `windows_capped_composite_gate = true` makes rows whose direct reads were zeroed by the windows rank-promotion cap eligible for the composite-authenticity gate when they are unranked clades or hold under 0.1% of the sample's classified reads.
3. `outside_best_hit_floor = true` with `outside_best_hit_floor_min_score_margin = 5.0` (the outside-best-hit floor, C16) raises a call to the order-independent LCA of the called node and the best outside hits when the read's best raw alignment lies outside the called lineage and beats the best inside alignment by at least the margin. It was derived and validated after the first two sets, against the defaults that already contained them (see "Outside-best-hit floor" below).

**Rules left as explicit opt-ins.** Rule (b), the entropy-ceiling ladder (`unconfigured_rank_entropy_ceiling`, with `entropy_ceiling_ladder_cap_at_order`), is region-dependent. In Western Europe it was the strongest single FP reducer (1,461 fewer FP reads, 28 correct reads becoming FP) but lowered mean TAS by about 0.02. In Patagonia it removed 529 FP reads but turned 1,744 correct reads into FP: reads from thin-reference plant taxa (for example *Drimys*, *Festuca*, *Chusquea*, *Araucaria*) were raw-assigned to thin-reference eudicot nodes, removed by the composite gate, and re-attached to a broad surviving ancestor that the rule had populated, instead of to the correct coarse ancestor. It is therefore not recommended. Rule (d), `entropy_pullup_cap_at_lca`, buys rank depth only and added FP reads in every test (+30 / +5 / +75 / +73 on 1/8 read slices), so it is also left off.

**Windows-gate safeguard search.** Judging every windows-capped row by the composite gate cut FP reads but also deleted correct family and order rows (for example Poaceae, Asteraceae, Carnivora). Several safeguards were tried: a rank floor, protection of rows with live descendants, a read-count floor, a borderline-composite band, requiring both composite components to be low, and a conflicted-read fraction. Only the rule "judge a capped row if it is an unranked clade or holds under 0.1% of the sample's classified reads" kept about two thirds of the FP reduction while losing no correct named-rank rows; it removes 13 correct unranked clades (for example asterids, rosids, Spermatophyta), leaving about 7.9k correct reads one rank shallower. The windows cap itself is incidental on broad nodes (windows per reference is about 1.0 by construction); what removes those rows is the v1 composite on internal nodes.

**Effect of the shipped assignment defaults (simulated regions: Patagonia / Ontario / Yukon / Western Europe).** "Default scoring settings" means the values shipped in `default_config.toml` and the code defaults. The measurements below were made with the "benchmark configuration", which is now exactly the default scoring settings: it includes `composite_version = "hybrid_above_genus"` (thresholds 0.50 internal / 0.35 leaf), `ref_taxid_mode = "max"` and `genus_evidence_alpha = 0.25`, which became defaults after these measurements (see "Benchmark configuration adopted as the default" below). Both the before and after arms used the benchmark configuration; only the package B and windows-gate defaults differ between them. The outside-best-hit floor, which is also a default, was measured afterwards in the same benchmark configuration against these defaults (next subsection), so the default scoring settings now include the floor, while the table below isolates the first two sets of changes.

| Measure | Patagonia | Ontario | Yukon | Western Europe |
|---|---|---|---|---|
| FP % of all reads, before | 0.878 | 0.116 | 0.498 | 0.356 |
| FP % of all reads, after | 0.776 | 0.083 | 0.388 | 0.280 |
| FP vs audit-fixed baseline | -11.6% | -16.5% | -17.0% | -21.4% |
| Mean TAS change | +0.0066 | +0.0288 | +0.0207 | +0.0198 |
| Recall change | +0.0065 | +0.0285 | +0.0206 | +0.0197 |
| Correct reads becoming FP | 20 | 5 | 19 | 24 |
| Exact true positives lost | 5 | 6 | 8 | 16 |

Mean lineage divergence was slightly lower in all four regions (0.01063 to 0.01052, 0.00974 to 0.00939, 0.00915 to 0.00905, 0.00864 to 0.00856). To switch these rules off, set `assignment_package_b = false` under `[assignment]`, `windows_capped_composite_gate = false` under `[summary]`, and `cross_clade_tie_broad_unclassified = false` under `[assignment]` (the latter was also flipped to true in the same release), and additionally `outside_best_hit_floor = false` under `[assignment]` to switch off the floor described next.

**Outside-best-hit floor (default on, margin 5.0).** A confident call can rest on the summed weight of several slightly weaker hits while the single strongest raw alignment points to a different lineage; when the floor is off about one in six confident FPs have this shape. The floor raises such a call to the order-independent LCA of the called node and every tied best outside hit (a root- or domain-level LCA becomes unclassified, `lca_too_broad`). It was first screened on 1/8-read slices (margin 0: FP reads 3525 to 2484 Patagonia, 449 to 304 Ontario, 1513 to 897 Yukon, 1375 to 788 Western Europe, no correct read becoming FP, but 85 / 197 / 491 / 456 exact species calls lost; margin 5.0 kept about 40-60% of that gain with about no TP_exact loss). It was then run end to end on all four regions through the real `fillet classify` command, in the benchmark configuration, with three arms differing only in the floor setting: floor off (the previous defaults, "Vfinal"), floor on with margin 0.0 ("C16a") and floor on with margin 5.0 ("C16b", the shipped default). Margin 5.0 was chosen over margin 0.0 because it avoids the large TP_exact loss of margin 0 while keeping a substantial share of the FP cut; only these two margins were run end to end.

| Measure (floor off, margin 5.0, margin 0.0) | Patagonia | Ontario | Yukon | Western Europe |
|---|---|---|---|---|
| FP % of all reads, floor off | 0.776 | 0.083 | 0.388 | 0.280 |
| FP % of all reads, margin 5.0 (default) | 0.539 | 0.075 | 0.335 | 0.151 |
| FP change vs floor off, margin 5.0 | -31% | -10% | -14% | -46% |
| Exact true positives lost, margin 5.0 | 73 | 74 | 91 | 59 |
| Mean TAS, off to margin 5.0 | 0.9192 to 0.9176 | 0.9087 to 0.9088 | 0.8871 to 0.8871 | 0.8817 to 0.8809 |
| Recall, off to margin 5.0 | 0.9297 to 0.9279 | 0.9181 to 0.9181 | 0.8961 to 0.8959 | 0.8902 to 0.8892 |
| Mean lineage divergence, off to margin 5.0 | 0.01052 to 0.01030 | 0.00939 to 0.00922 | 0.00905 to 0.00872 | 0.00856 to 0.00828 |
| Correct reads becoming FP, margin 5.0 | 1 | 1 | 3 | 23 |
| Opt-in alternative: FP change, margin 0.0 | -50% | -21% | -34% | -53% |
| Opt-in alternative: exact true positives lost, margin 0.0 | 1,249 | 1,629 | 4,173 | 4,461 |

Margin 0.0 cut more FP reads but deleted 17 to 76 times as many exact species calls, so it is documented as an opt-in (`outside_best_hit_floor_min_score_margin = 0.0`) for users who value fewer false positives over exact calls. To disable the floor, set `outside_best_hit_floor = false` under `[assignment]`. All numbers are from simulated data.

**Shipped default configuration.** The shipped `default_config.toml` is the configuration every figure in this section was measured with, and the classifier's code fallbacks use the same values, so a run without a configuration file, or with an empty one, uses exactly these settings. The keys below have alternative values that reproduce the older gate:

| Key | Section | Shipped value | Alternative |
|---|---|---|---|
| `composite_version` | `[summary]` | `"hybrid_above_genus"` | `"1"` (v1 gate only) |
| `min_composite_authenticity_v2` | `[summary]` | 0.50 | 0.0 (v2 side off) |
| `min_composite_authenticity_v2_leaf` | `[summary]` | 0.35 (a config that omits it gets the lower of 0.35 and the v2 threshold) | unset (same as `min_composite_authenticity_v2`) |
| `genus_evidence_alpha` | `[weights]` | 0.25 | 1.0 (no compression) |
| `isolated_penalty_mode` | `[weights]` | `"quality"` | `"volume"` |
| `ref_taxid_mode` | `[weights]` | `"max"` | `"sum"` |
| `em_lineage_prior_rank_ceiling` (code fallback only) | `[assignment]` | `"genus"` | `""` |

`genus_evidence_tie_fraction` (0.03), `genus_evidence_kingdoms` (`["animals"]`), `isolated_penalty_quality_fraction` (0.90) and `barcode_locus_weight` (0.05) are also listed in the shipped file; `min_composite_authenticity` is the CLI default of 0.20. To use the alternative values, add to a configuration file:

```toml
[summary]
composite_version = "1"
[weights]
genus_evidence_alpha = 1.0
isolated_penalty_mode = "volume"
ref_taxid_mode = "sum"
```

What the shipped defaults do: the composite gate still judges every row by the v1 score (0.20), and additionally removes rows above genus rank whose `composite_authenticity_v2` is below 0.50, or below 0.35 if the row is the last surviving row of its lineage; species and genus rows are never judged by v2, and a removal that would leave reads without a surviving ancestor row is cancelled. `--min-composite-authenticity 0` therefore does not switch the gate off on its own; add `--min-composite-authenticity-v2 0` or `--composite-version 1`. On the read-scoring side, `ref_taxid_mode = "max"` picks the cross-clade reference by the single best hit instead of the summed hit score, for every kingdom; `genus_evidence_alpha = 0.25` and `isolated_penalty_mode = "quality"` act only on animal taxa (`genus_evidence_kingdoms = ["animals"]`), so plant, fungal, bacterial and other taxa are scored as before by those two rules. The four validation regions contain animal, plant, fungal and bacterial taxa, and the kingdom scope above is the one that was validated; extending the two animal-only rules to other kingdoms has not been tested.

Evidence (simulated data only): every end-to-end figure in this section, including the current FP rates of 0.539 / 0.075 / 0.335 / 0.151% of all reads (Patagonia / Ontario / Yukon / Western Europe), was measured with these settings. Re-gating the same simulated runs offline (an earlier code version, all other settings equal), the v1-only gate at 0.20 left 18,671 / 1,354 / 4,873 / 4,282 FP reads, against 7,202 / 1,004 / 4,815 / 3,276 with the `hybrid_above_genus` gate at 0.50 / 0.35; exact species calls are unaffected by construction. The three read-scoring keys were adopted together with the gate as one validated configuration and were not re-measured one by one against their previous values on the current code. As a check, the real `fillet classify` command run with an empty configuration file reproduced the benchmark-configuration run read for read on Patagonia (0 of 820,123 reads changed); on Ontario the only differences against the earlier reference run came from the outside-best-hit floor's tie-order fix made after that run (1 of 866,029 graded reads changed its call; FP reads, exact true positives and mean TAS identical).

**Settings examined and left unchanged (local optima).** In each case the tested alternatives gave no net improvement on the four regions, so the shipped value stands:

- The v1 composite damage term realises only about 2-3% of its 0.15 nominal weight, adding a near-constant +0.004 to +0.007 to the score; rescaling it admitted 3 to 12 times more FP than TP (species FP 21 rising to 80-263 across regions).
- `ancient_damage_threshold` (0.05) sits above the measured range of simulated damaged libraries (0.015-0.045); switching the damage-aware branches on gave 5 additional wrong calls on 513k reads. The data-supported alternative is 0.005.
- Flattening the coverage band increased wrong calls; raising the bitscore correction from 8 to 19 was harmless (+5 wrong calls).
- Loosening `max_entropy_for_species` changed FP by at most 6 reads per region and cost true positives.
- Domain/realm grouping for the genus cap had no effect in the four regions.
- Tightening the ladder for subspecies cost exact calls (for example *Panthera leo atrox* to *leo*) without removing extra FP reads.
- Splitting a floored read's EM support across tied taxa was much worse; computing entropy within the candidate subtree behaved like switching the pull-up off (3-45% more FP).

**Where improvement remains.** The floor at the candidates' LCA when the best outside-lineage hit is at least as good as the best inside hit (about one in six confident FPs before the exact-tie fix) is now handled by the default-on `outside_best_hit_floor` (see "Outside-best-hit floor" above), which removed 10-46% of FP reads end to end. Parameter inheritance in the stage merge (§12.1) and the depth-normalised blank rule (§8.13) are implemented. A mechanism trace for thin-reference taxa and rule (b) remains a candidate direction for later versions, as does a fuller treatment of per-sample ecological plausibility with rectangular ranges (the continent-scale boxes are now skipped, §13.2.8).

**Why each default was chosen.** All evidence below is from the simulated-data protocol above unless stated.

| Default | Reason and evidence |
|---|---|
| `assignment_package_b = true` (rules a, c, c') | Rules (a) and (c) removed FP reads in all four regions with TP_exact essentially unchanged (5 to 16 exact calls lost per region); (c') keeps most of (c)'s TAS gain (about 84% on a Patagonia slice) while keeping mean lineage divergence at or slightly below the baseline. |
| `windows_capped_composite_gate = true` (`_unranked = true`, `_min_support_fraction = 0.001`) | The only safeguard variant that kept about two thirds of the FP cut without losing correct named-rank rows (see "Windows-gate safeguard search" above); 13 correct unranked clades are not reported and about 7.9k correct reads move one rank shallower. |
| `cross_clade_tie_symmetric = true` | The single-winner rule manufactures a confident call (posterior 0.93-0.98) on whichever side of an exact cross-clade tie sorted higher as a string; the symmetric rule resolves such reads to the candidates' LCA. |
| `cross_clade_tie_broad_unclassified = true` | A root/domain call at posterior 1.0 is not informative; exact cross-domain ties are reported as unclassified instead. |
| `outside_best_hit_floor = true`, `outside_best_hit_floor_min_score_margin = 5.0` | End to end on four regions it cut FP reads by 31% / 10% / 14% / 46% at a cost of 59-91 exact species calls per region, with mean lineage divergence lower in all four and mean TAS within 0.002; margin 0.0 cut FP further but lost 1,249-4,461 exact calls per region, so 5.0 is the default (see "Outside-best-hit floor" above). |
| `outside_best_hit_floor_above_genus_min_score_margin = 0.0` (`[assignment]`), `min_composite_authenticity_v2_high_rank = 0.60` with `composite_high_rank_min_lca_above_fraction = 0.25` (`[summary]`) (calibrated for whole-read LAST, Section 8.16) | A call above genus that excludes an equally good hit is raised to the LCA of the call and the tied hits (species and genus calls keep the 5.0 margin), and an internal row above order rank that mostly collects plurality calls must pass a 0.60 v2 bar. On the four validation regions this cut false-positive reads (Patagonia FP_moderate 2,986 to 347) without losing exact calls and raised the number of correct-or-near reads (+2,595 / +487 / +109 / +59); mean TAS-FN moved by at most 0.008 because some correct high-level rows are held to the stricter bar and their reads move up one rank. Setting the margin to -1.0 and the bar to 0.0 in a `--config` file switches both off. `placeholder_lift` is "off". |
| `composite_version = "hybrid_above_genus"`, `min_composite_authenticity_v2 = 0.50`, `min_composite_authenticity_v2_leaf = 0.35` | The v1 gate alone lets many low-authenticity broad internal rows through; re-gating the same simulated runs, v1 alone at 0.20 left 18,671 / 1,354 / 4,873 / 4,282 FP reads against 7,202 / 1,004 / 4,815 / 3,276 with this gate. Species and genus rows are judged by v1 only, so exact species calls cannot be lost to it; the separate leaf threshold keeps the last surviving row of a real clade reportable. |
| `ref_taxid_mode = "max"`, `genus_evidence_alpha = 0.25`, `isolated_penalty_mode = "quality"` | Part of the configuration with which every figure in this section was measured: summed hit scores let reference-rich taxa out-vote the strongest single alignment, and the volume-based isolated-hit test penalised true-lineage hits for being outnumbered. The last two act on animal taxa only. Not re-measured one by one against the previous values on the current code. |
| `walk_posterior_tolerance = 0.0` | A 1e-12 tolerance made about 66 correct calls deeper per 454k reads but added 3 FP reads, so it is left off under the fewer-false-positives priority. |
| Per-sample export layout | Concurrent samples could lose or corrupt rows in shared run-wide files; per-sample folders with atomic rebuilds remove that failure mode. This is a correctness change, not a scoring one. |
| Worst-wins cross-sample evidence tier | A taxon flagged in any sample should not display another sample's better tier; the displayed tier now follows the worst sample, like `confidence_tier`. Correctness/safety choice, not a measured scoring effect. |

**Opt-in and non-default settings.** All numbers are from simulated data (Patagonia / Ontario / Yukon / Western Europe) unless stated; none has been validated on real, non-simulated libraries.

| Setting | Default | What it does | Tested effect | Recommendation | Risk |
|---|---|---|---|---|---|
| `unconfigured_rank_entropy_ceiling` (rule b) | false | Unconfigured named ranks at or below order take the nearest coarser entropy ceiling, so the pull-up can climb from them. | Western Europe: FP 3278 to about 1817 (-1,461; 28 correct reads become FP) but mean TAS about -0.02. Patagonia: FP 7196 to 6667 (-529) but 1,744 correct reads become FP (thin-reference plant reads landing on Gunneridae instead of Euphyllophyta via the composite gate). | Not recommended. | Region-dependent; thin-reference regression. |
| `entropy_ceiling_ladder_cap_at_order` | false | Restricts (b): pull-ups it starts stop at order. | Keeps about 91-92% of (b)'s FP cut on slices but did not remove the Patagonia end-to-end regression. | Not recommended as a fix for (b). | Same as (b). |
| `entropy_pullup_cap_at_lca` (rule d) | false | Never lets the pull-up climb above the candidates' own LCA. | Adds FP reads: +30 / +5 / +75 / +73 on 1/8 read slices (+1% / +1% / +6% / +8%), all correct reads becoming FP; keeps about 1.7k / 3.7k / 16k / 29k correct reads at deeper ranks per slice. | Only if rank depth matters more than FP rate. | Adds FPs when the true taxon is absent from the references. |
| `entropy_pullup_skip_single_genus_named_only = false` | true (with the package) | Applies the single-genus skip to unranked-clade calls too. | More TAS and recall (the restriction keeps about 84% of the TAS gain on a Patagonia slice) but +1% to +9% mean lineage divergence (Patagonia 0.01155 without the restriction vs 0.01052 with it), mostly reads left on unranked clades. | Leave on. | Higher divergence. |
| `walk_posterior_tolerance = 1e-12` | 0.0 | Treats a posterior within rounding of a threshold as meeting it. | About 66 correct calls one or more ranks deeper per 454k reads, plus 3 FP (bird reads previously stuck at Eukaryota descending to Mammalia). | Leave off unless depth matters more than FP. | Small FP increase. |
| `cross_clade_tie_symmetric = false`, `cross_clade_tie_broad_unclassified = false` | true | Use single-winner tie handling / keep root and domain calls as assigned. | Single-winner tie handling produces confident calls (posterior 0.93-0.98) from string ordering. | Only to compare with a single-winner rule. | Confident FPs on tie reads. |
| `windows_capped_composite_gate = false` | true | Capped rows are exempt from the composite gate again. | Gate alone cut FP % of all reads from .877 / .100 / .467 / .356 to .870 / .099 / .412 / .335; on top of rules a+c: FP reads 6417 / 731 / 4312 / 3054 to 6363 / 724 / 3781 / 2611. | Leave on. | Off restores correct unranked clades at the price of those FPs. |
| `windows_capped_composite_unranked`, `windows_capped_composite_min_support_fraction` | true, 0.001 | Select which capped rows are judged (unranked clades; rows under 0.1% of classified reads). | Shipped values were the only tested combination with no correct named-rank row lost; not swept further. | Leave. | Larger fractions judge more rows and lose more correct internal rows. |
| `composite_damage_weight_fungi` | 1.0 | Weight of the damage term for the fungi/eukaryota bucket (includes protists). | Lowering it raises the v1 composite by about 0.105 x (breadth - damage), so such taxa pass the 0.20 gate more easily (+0.002 to +0.081 on a realistic fungal row). | Leave at 1.0; earlier advice to use 0.3 was inverted. | FP-permissive; not validated. |
| `ancient_damage_threshold` | 0.05 | Mean damage score above which `damage_mode = "auto"` treats a sample as ancient. | Under the default whole-read alignment (`lastal -T 1`) a damaged full Yukon library measured a mean of 0.0665, above 0.05, so `auto` selects ancient; undamaged/control libraries stay far below it. Under local alignment (`--no-last-whole-read`) the same library measured 0.0136 and aligned-only simulated libraries 0.0015-0.0018 undamaged and 0.015-0.045 damaged, so 0.05 never selected ancient there; 0.005 was the data-supported cut for that mode, and switching the damage-aware branches on was FP-neutral (about 5 extra wrong calls on 513k reads). | Keep 0.05 for default whole-read runs. Consider 0.005 only with `--no-last-whole-read`; re-derive if damage recovery is on. | Damage-aware scoring changes calls slightly. |
| `outside_best_hit_floor = false` | true | Disables the outside-best-hit floor: the call is no longer raised to the LCA with the best raw hit's taxon when that hit lies outside the called lineage. | Restores the previous defaults: FP % of all reads rises from .539 / .075 / .335 / .151 to .776 / .083 / .388 / .280 (Patagonia / Ontario / Yukon / Western Europe); 73 / 74 / 91 / 59 exact species calls are kept. | Leave on. | Off keeps those confident FPs. |
| `outside_best_hit_floor_min_score_margin = 0.0` | 5.0 | Margin 0 raises the call whenever the outside hit ties or beats the best inside hit. | FP change vs floor off -50% / -21% / -34% / -53% (FP % of all reads .388 / .066 / .257 / .133) but TP_exact lost 1,249 / 1,629 / 4,173 / 4,461; correct reads becoming FP 1 / 25 / 1 / 26; mean TAS .9171 / .9083 / .8830 / .8795. | Only if fewer false positives matter more than exact species calls. | Loses many exact species calls where the true best hit sits just outside the called lineage; values between 0 and 5 and above 5 were not swept. |
| `blank_rate_ratio_reject` | 3.0 (active only with negative controls) | Flagging (tier 6; tier 0 under c5/legacy) when the taxon's per-library-read rate in the pooled blanks is at least this multiple of its rate in the sample; 0 disables. | Not calibrated: no validation run has blanks. On a Patagonia probe with 5% of reads relabelled as blanks and observed depths, 30 rows were flagged by ratio (none by count); with supplied depths of 20M vs 200k reads (a 5x per-read enrichment), 568 rows were rejected (both counts before the minimum-blank-reads guard). | Leave at 3.0 when blanks are supplied; treat as a heuristic and review rejected rows. | Can reject real taxa that are genuinely enriched in a shallow blank by chance. |
| `blank_rate_ratio_min_blank_reads` | 3.0 | The ratio rule applies only when the taxon's pooled blank weighted reads are at least this; 0 disables the guard. | Raising the guard from nothing to 3.0 cut the observed-depth probe from 30 to 5 rejected rows, and the supplied-depth probe from 568 to 379. | Leave at 3.0. | Same as above; not calibrated. |
| `composite_version = "1"` | `"hybrid_above_genus"` | v1 gate only; `composite_authenticity_v2` is still reported but does not gate. | Re-gating the same simulated runs: 18,671 / 1,354 / 4,873 / 4,282 FP reads with v1 alone at 0.20, against 7,202 / 1,004 / 4,815 / 3,276 with the default gate. | Only to reproduce earlier output. | Many more FP rows above genus. |
| `ref_taxid_mode = "sum"`, `genus_evidence_alpha = 1.0`, `isolated_penalty_mode = "volume"` | `"max"`, 0.25, `"quality"` | The previous read-scoring defaults. | Not re-measured one by one on the current code; all validation figures use the new values. | Only to reproduce earlier output. | Unvalidated in combination with the other current defaults. |
| v1 composite damage weight (rescaled) | unchanged | Giving the damage term real weight in the v1 composite. | Species FP 21 rising to 80-263 across regions (3-12 times more FP than TP admitted). | Do not change. | Large FP increase. |
| `--no-cross-clade-graduated` | off | Removes graduated cross-clade suppression. | Removes nearly all suppression below kingdom (mammal-vs-bird x0.08 to x1.0). | Do not use in production. | Large FP increase. |

### 15.7 Further Known Limitations

The following are documented behaviours that were reviewed and deliberately kept.

- **Simulated-data validation only.** The default scoring settings were derived and tested on simulated reads with ground truth. No real, non-simulated ancient libraries with known composition were available for the same protocol, so absolute FP rates on real data may differ.
- **Rule (b) is not recommended.** `unconfigured_rank_entropy_ceiling` is region-dependent and was measured to create a thin-reference regression (Section 15.6); it is never implied by `assignment_package_b`.
- **FP, TAS and divergence trade-offs.** Rules that lower FP can raise mean lineage divergence or coarsen calls (for example the single-genus skip keeps deeper, sometimes wrong, genus calls where a pull-up would have given a coarser one, and the windows gate moves reads of removed unranked clades one rank shallower). The defaults were chosen to prioritise fewer false positives, accepting a small loss of exact calls (5 to 16 exact true positives per region for the first two sets of defaults, and a further 59 to 91 for the outside-best-hit floor).
- **Damage scoring with LAST alignments.** Under the default whole-read alignment (`lastal -T 1`) terminal deamination stays in the alignment and damaged libraries cross `damage_mode = "auto"`'s threshold of 0.05 (a full Yukon library: 0.0665). Only with local alignment (`--no-last-whole-read`) and damage recovery off is terminal deamination largely clipped out of the alignment, so damaged libraries score only about 0.015-0.045 and `auto` treats essentially every library as modern; damage-aware scoring is then inactive. Runs made before whole-read became the default used local alignment.
- **`mean_damage_score` is biased low.** It averages per-read rates and counts termini without a reference C/G as zero, so it reads about 0.7 times the pooled terminal rate and is GC-dependent (14-44% low between GC 0.65 and 0.30; these figures were measured on local alignments and not re-measured under whole-read alignment); compare damage between taxa using `terminus_ct_5p` and `terminus_ga_3p`.
- **Single-stranded libraries.** The damage model assumes double-stranded library preparation (C to T at 5', G to A at 3'); for single-stranded libraries the 3' C to T signal is not counted, so damage scores, the Damage spoke and damage-based tiers understate authenticity.
- **Tier 1 is selective in damaged libraries, and unreachable in undamaged ones.** Under the default scheme (`c6`) evidence tier 1 needs every assessable line met and at least five lines assessable; in a library with no damage (or a UDG-treated one) damage cannot be judged and no taxon is better than Tier 2. In the simulated benchmark (14 libraries) Tier 1 held 37.0% of the taxa and 53.9% of the direct reads; before the Tier 1 guard 3 of 463 Tier 1 taxa were false positives (sister-species or sister-genus calls with every assessable line met; 0 of 459 with the guard, which was fitted on the same libraries), so Tier 1 is strongly supported, not a guarantee (Tier 2 tolerates only a moderate Coverage shortfall, which above species rank can be a stacking warning; any other unmet line, or a stacking warning at species rank or below, gives Tier 3; a stacking warning never gives Tier 1). The scheme is provisional until validated on real data (c5: Tier 1 needed at least three lines, flagged was tier 0; legacy: four lines plus a mean damage score of at least 0.05). The Robustness threshold (0.70) rests on a weak signal in the benchmark.
- **The default gate acts mainly as a read-count threshold.** The v1 side of the default composite gate (0.20; the only side that judges species and genus rows) behaves mainly as a read-count threshold: on genome-scale references a taxon needs roughly 300-1,000 evidence reads to pass regardless of damage or coverage shape, so genuine low-abundance taxa are often removed or rolled up to an ancestor (27-40% of correct species in default-mode simulations). Any real damage weight was measured to admit 3 to 12 times more FP than TP, so this was left as is.
- **Gate scales differ.** The GUI Damage spoke (pooled terminal rate scaled by 0.10) and the default gate (raw `mean_damage_score`, which under local alignment contributed a near-constant 0.004 to 0.007 of the score, about 2-3% of its 0.15 nominal weight; whole-read alignment raises the raw score, so the contribution is larger but was not re-measured) use different scales, so a strong Damage spoke does not mean damage helped a taxon pass the gate.
- **Internal rows can be removed by the gate.** The composite gate judges internal nodes on their own direct reads, so correct genus, family or order rows can be removed and their reads re-attached to a higher surviving ancestor; this coarsens the taxon summary and MEGAN tables but does not add false positives.
- **The benchmark configuration is the default, and was chosen in-sample.** The configuration validated on the four benchmark regions (`hybrid_above_genus` with v2 thresholds 0.50 internal / 0.35 leaf, `ref_taxid_mode = "max"`, `genus_evidence_alpha = 0.25`, `isolated_penalty_mode = "quality"`) is the shipped default (Section 15.6 lists the previous values and how to restore them). It was chosen on the same four simulated regions, so its benefit is in-sample. The genus-evidence and quality isolated-hit rules act on animal taxa only; extending them to other kingdoms has not been validated.
- **Reads unresolved below a broad node.** Reads that cannot be resolved below root or a domain are reported as assigned to root, cellular organisms, Eukaryota or Bacteria at posterior 1.0, except exact cross-domain ties, which go to Unclassified; treat such rows as unclassified.
- **Reference-dense clades.** When many references from one clade outnumber a single equally good or better reference from another clade, RELIC-LCA can make a confident call (posterior at least 0.9) on the reference-dense side; the exact-tie fix covers only exact ties. In simulations this affected about 0.6% of confident calls and accounted for about one in six confident false positives.
- **BLAST-tabular input.** Absolute-quality constants (`min_bitscore` 40, bitscore floor 50, the damage bitscore correction) are on a BLAST bit-score scale and are inert on LAST raw scores (minimum about 165), so results from BLAST-tabular input are not directly comparable with LAST runs; on BLAST input UniqWeight also ignores minus-strand hits.
- **Stack metrics.** `stack_concentration` and `stack_excess_score` are diluted by the number and length of reference accessions, so a stack spread across many accessions can slip under the stacking filter. `high_ses_warning` is dominated by accession count times genome size and fires on about 44% of correct higher-rank rows (never on exact species calls); treat it as a weak hint. `depth_ratio` uses an extreme-value approximation that falls below 1 for sparse coverage, so thinly but evenly covered taxa can look stacked.
- **EM prior and depth.** The EM lineage prior uses absolute read support, so its pull on ambiguous reads weakens slightly as sequencing depth grows; resequencing the same sample deeper can shift a small number of borderline calls.
- **RPM.** `reads_per_million` is per million reads with at least one alignment, not per million input reads, unless a depth file is supplied, so it is not comparable between libraries with different alignment rates.
- **`max_damage_score`.** It uses only reads with at least 3 reference C at the 5' end and 3 reference G at the 3' end (about 0.1-1.7% of reads), so 0.0 on a low-read taxon means "not measurable", not "undamaged".
- **Ecological plausibility coverage.** Implausibility flags cannot fire for fish or reptiles (their GBIF density queries return no data), and in sparsely sampled regions mammals and birds often fall below the 30-species/1,500-occurrence coverage bar and are left unchecked.
- **`--no-cross-clade-graduated`** removes nearly all cross-clade suppression below kingdom level (for example mammal-versus-bird x0.08 to x1.0) and should not be used for production runs.
- **Blank controls.** Blank-control comparisons are based on raw read counts, not per-read rates, so a blank sequenced much more shallowly than its sample can look clean even when relatively enriched for a taxon; compare `reads_per_million` between blank and sample manually.
- **GUI.** Wait for a database to finish loading before opening or merging another one; rapid successive opens can leave the window showing the previously requested file. The records-stage merge re-classifies pooled reads with 3 EM iterations and without UniqWeight, barcode down-weighting or blank-control wiring, so its results can differ from a CLI pipeline run on the same samples.

---

## 16. Glossary

**aDNA** — Ancient DNA; DNA recovered from specimens that died more than approximately 100 years ago. Characterised by deamination damage and short fragment lengths.

**Evidence tier** (column `authenticity_tier`) — Fillet's yes/no tally of evidence lines (Tier 1 (hexagon) strongest to Tier 5 (triangle), Tier 6 (X) flagged; "n/N evidence lines", provisional scheme c6; Tier 0 = flagged in c5/legacy files) indicating how many of the assessable support lines a detected taxon meets. It is not an authenticity verdict: see the spider chart's A (authenticity) and C (classification quality).

**Bitscore** — A normalised alignment score in bits; each extra bit halves the chance that a match this good arises at random. Higher means a stronger alignment.

**Blank fraction** — The fraction of posterior-weighted reads for a taxon that come from negative control (blank extraction) samples. High blank fraction indicates reagent contamination.

**Composite authenticity** — A single score from 0 to 1 combining coverage breadth, coverage evenness, read count, damage, posterior and stacking measures. Higher means more likely genuine.

**Coverage Gini** — Inequality of coverage distribution across reference windows. 0 = perfectly uniform; 1 = all reads on one position.

**Dark taxon** — A taxon that passed screening but has no usable reference sequence in nt, so its reads can only be placed at a represented ancestor.

**Deamination** — Chemical conversion of cytosine (C) to uracil (U, read as thymine T) in single-stranded ancient DNA overhangs. Produces the characteristic C→T/G→A damage pattern.

**EM (Expectation-Maximization)** — An iterative algorithm that alternates between estimating the expected assignment of ambiguous reads (E-step) and updating model parameters to maximise consistency with those estimates (M-step). Fillet uses EM to guide ambiguous reads toward taxa already supported by high-confidence reads.

**false negative (FN)** — A taxon that was genuinely present in the sample but was not detected by the pipeline.

**false positive (FP)** — A taxon that was reported as detected but was not genuinely present.

**Gini coefficient** — See Coverage Gini.

**k-mer** — A substring of length k from a DNA sequence. The basis of fast sequence classification tools like KrakenUniq.

**LAST** — Large-scale Sequence comparison Tool; the alignment engine used by Fillet. Supports trainable scoring matrices for handling aDNA damage.

**LCA (Lowest Common Ancestor)** — The most specific taxonomic node that encompasses all candidate taxa for a read. E.g., the LCA of *Canis lupus* (wolf) and *Canis familiaris* (dog) is *Canis* genus.

**MAF** — Multiple Alignment Format; the output format of LAST, which includes both aligned query and reference sequences for damage analysis.

**MEGAN** — MEtaGenome ANalyzer; an earlier GUI-based metagenomic classification tool used as partial inspiration for Fillet's design.

**NUMT** — Nuclear Mitochondrial DNA segment; a fragment of mitochondrial DNA incorporated into the nuclear genome during evolution. Can cause false cross-species mitochondrial alignments.

**Posterior probability** — In Bayesian statistics, the probability of a hypothesis given observed data. In Fillet: P(taxon X | this read's alignments).

**RELIC** — Read Evidence-weighted Likelihoods for Inferred Classification; Fillet's core classification algorithm.

**SES (Stack Excess Score)** — Ratio of observed peak coverage depth to expected depth under uniform coverage. High SES indicates reads are concentrated on a small genomic region (stacking).

**sedaDNA** — Sedimentary ancient DNA; DNA extracted from environmental sediment samples (lake cores, soil profiles, cave deposits).

**TAS (Taxonomic Accuracy Score)** — a per-read, phylogenetic-distance-aware benchmark metric: `TAS = Lineage Recall − Lineage Divergence` (range −1 to +1). Lineage depth is the number of nodes on the lineage from the root to the taxon, root included. Lineage Recall is the fraction of the true taxon's lineage depth correctly recovered by a call (1.0 = exact species match; 0.0 = entirely wrong branch). Lineage Divergence is the fraction of the call's own lineage depth that diverges from the truth (0.0 = the call is an ancestor of the truth; 1.0 = no shared lineage at all beyond the root).

**UniqWeight** — Fillet's per-alignment uniqueness weighting: each hit's bitscore is multiplied by how unique the aligned reference window is, weighted by how many taxonomic orders share it; on by default; it can be switched off on the Advanced page.

**viewer.sqlite** — An older file name for the `.fillet` database, still accepted by the viewer.

**`.fillet`** — The self-contained SQLite database Fillet writes for each library, placed in `Libraries/` within the output directory. Contains all taxonomic summaries, read assignments, damage patterns, coverage data, pipeline provenance (`pipeline_params` table), and software version snapshot.

**`.fltcomp`** — Multi-sample comparison database produced by `fillet merge` or `fillet batch`. Contains merged data from two or more `.fillet` files for side-by-side GUI comparison.

**`.fltmerge`** — Merged-replicate database produced when a `merged_sample` column is specified in batch metadata. Created from MAF-merged libraries before RELIC classification; treated as a single larger library in the GUI.

---

## 17. References

**Tools used in Fillet's pipeline:**

- Altschul, S.F., Gish, W., Miller, W., Myers, E.W. & Lipman, D.J. (1990). Basic local alignment search tool. *Journal of Molecular Biology*, 215(3), 403–410.

- Breitwieser, F.P., Baker, D.N. & Salzberg, S.L. (2018). KrakenUniq: confident and fast metagenomics classification using unique k-mer counts. *Genome Biology*, 19, 198.

- Chen, S., Zhou, Y., Chen, Y. & Gu, J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*, 34(17), i884–i890.

- Wood, D.E. & Salzberg, S.L. (2014). Kraken: ultrafast metagenomic sequence classification using exact alignments. *Genome Biology*, 15, R46.

- Frith, M.C. & Kawaguchi, R. (2015). Split-alignment of genomes finds orthologies more accurately. *Genome Biology*, 16, 106.

- Kiełbasa, S.M., Wan, R., Sato, K., Horton, P. & Frith, M.C. (2011). Adaptive seeds tame genomic sequence comparison. *Genome Research*, 21(3), 487–493.

- Wood, D.E., Lu, J. & Langmead, B. (2019). Improved metagenomic analysis with Kraken 2. *Genome Biology*, 20, 257.

**Tools and approaches that inspired Fillet:**

- Herbig, A., Maixner, F., Bos, K.I., Zink, A., Krause, J. & Huson, D.H. (2016). MALT: Fast alignment and analysis of metagenomic DNA sequence data applied to the Tyrolean Iceman. *bioRxiv* 050559. https://doi.org/10.1101/050559

- Huson, D.H., Auch, A.F., Qi, J. & Schuster, S.C. (2007). MEGAN analysis of metagenomic data. *Genome Research*, 17(3), 377–386.

- Jónsson, H., Ginolhac, A., Schubert, M., Johnson, P.L. & Orlando, L. (2013). mapDamage2.0: fast approximate Bayesian estimates of ancient DNA damage parameters. *Bioinformatics*, 29(13), 1682–1684.

- Langmead, B. & Salzberg, S.L. (2012). Fast gapped-read alignment with Bowtie 2. *Nature Methods*, 9(4), 357–359.

- Pochon, Z., Bergfeldt, N., Kırdök, E., Vicente, M., Naidoo, T., van der Valk, T., Altınışık, N.E., Krzewińska, M., Dalén, L., Götherström, A., Mirabello, C., Unneberg, P. & Oskolkov, N. (2023). aMeta: an accurate and memory-efficient ancient metagenomic profiling workflow. *Genome Biology*, 24, 242.

- De Sanctis, B., Mirchandani, C., Dong, H., Macleod, R., Corbett-Detig, R. & Wang, Y. (2025). Bamdam: a post-mapping authentication toolkit for ancient metagenomics. *Genome Biology*, 26, 413.

- Johnson, E., Jin, C., Guinet, B., Alumbaugh, J. & Martin, N.L. (2026). metaJAM: a Nextflow integrated metagenomic workflow for sedimentary ancient DNA. *bioRxiv* preprint.

- Oskolkov, N., Jin, C., López Clinton, S., Guinet, B., Wijnands, F., Johnson, E., Kutschera, V.E., Kinsella, C.M., Heintzman, P.D. & van der Valk, T. (2025). Improving taxonomic inference from ancient environmental metagenomes by masking microbial-like regions in reference genomes. *GigaScience*, 14, giaf108.

- Pedersen, M.W., Ruter, A., Schweger, C., et al., Willerslev, E. (2016). Postglacial viability and colonization in North America's ice-free corridor. *Nature*, 537(7618), 45–49.

- Wang, Y., Korneliussen, T.S., Holman, L.E., Manica, A. & Pedersen, M.W. (2022). ngsLCA — A toolkit for fast and flexible lowest common ancestor inference and taxonomic profiling of metagenomic data. *Methods in Ecology and Evolution*, 13(12), 2699–2708.

- Vogel, N.A., Rubin, J.D., Swartz, M., Vlieghe, J., Sackett, P.W., Pedersen, A.G., Pedersen, M.W. & Renaud, G. (2023). euka: Robust tetrapodic and arthropodic taxa detection from modern and ancient environmental DNA using pangenomic reference graphs. *Methods in Ecology and Evolution*, 14(11), 2717–2727.

**Benchmarking and simulation tools:**

- Murchie, T.J., Seeber, S., Heintzman, P.D., et al. (2026). Ground squirrel coprolites preserve complex archives of ancient environmental DNA over 700,000 years. *Nature Communications*, 17, 4868. *(Source of gargammel simulation design and ground-truth taxa used in Fillet benchmarks.)*

- Renaud, G., Hanghøj, K., Willerslev, E. & Orlando, L. (2017). gargammel: a sequence simulator for ancient DNA. *Bioinformatics*, 33(4), 577–579.

**Statistical background:**

- Dempster, A.P., Laird, N.M. & Rubin, D.B. (1977). Maximum likelihood from incomplete data via the EM algorithm. *Journal of the Royal Statistical Society, Series B*, 39(1), 1–38.

- Saitou, N. & Nei, M. (1987). The neighbor-joining method: a new method for reconstructing phylogenetic trees. *Molecular Biology and Evolution*, 4(4), 406–425.

**Ancient DNA methodology:**

- Dabney, J. & Meyer, M. (2019). Making the most of poor quality ancient DNA: methods for the ancient DNA practitioner. *Quaternary International*, 505, 1–8.

- Warinner, C., Herbig, A., Mann, A., et al. (2017). A robust framework for microbial archaeology. *Annual Review of Genomics and Human Genetics*, 18, 321–356.

- Eske Willerslev et al. (2014). Fifty thousand years of Arctic vegetation and megafaunal diet. *Nature*, 506, 47–51. *(Key early application of shotgun metagenomics to ancient sedaDNA.)*

---

*This manual documents Fillet v1.1.2. The algorithmic descriptions in Sections 7–9 describe the core classification logic, which is stable across versions.*

*For the latest changes, see `CHANGELOG.md` in the repository. For questions and bug reports, open an issue at the Fillet GitHub repository (https://github.com/tjmurchie/Fillet/issues) or use `Help → Report a Bug` in the GUI.*

---

## Appendix A. Benchmark Calibration of the Evidence Tiers

The benchmark libraries are defined in Appendix C. All numbers are from simulated data.

**What to expect (c6, measured on the simulated benchmark libraries).** In the final gated outputs of the 14 final simulated libraries (1,242 reported taxon calls; v1.1.0, T1 guard on), **T1 holds 459 taxa (37.0%) and 53.9% of the direct reads**, T2 holds 227 taxa (18.3%; 15.4% of the direct reads), T3 holds 551 (44.4%; 30.7%) and T4 holds 5; T1 and T2 together are 686 taxa (55.2%) and 69.3% of the direct reads. The nine calibration libraries (694 taxa) hold T1 234 (33.7%), T2 148 (21.3%), T3 308 (44.4%) and T4 4 (0.6%); the five other libraries (Yukon_up_bac_euk_damage, New Zealand, East Africa, Marine and Australia; 548 taxa) hold T1 225 (41.1%), T2 79 (14.4%), T3 243 (44.3%) and T4 1 (0.2%). The shares depend on the data and the thresholds; they are not a fixed property. None reach T1 in undamaged libraries (they are capped at T2 by design). Of the 410 exact-species true positives in these libraries, 313 (76.3%) are in T1, 59 (14.4%) in T2 and 36 (8.8%) in T3 (two more in T4). The true positives that sit lower are mostly nodes above species or species named from a close relative (no Identity line, or low Identity, and often Coverage or Robustness unmet), and exact-species taxa with a weak Coverage or Posterior line. **A stacking warning (a stacked-locus or high-SES warning) never gives T1. At species rank and below it also excludes T2 (T3 at best); above species rank (genus, family, order, class, nodes without a resolved rank) it is allowed in T2 when it is the taxon's only shortfall** (in the benchmark this moved true higher-rank taxa, all near-correct calls, from T3 to T2 and changed no T1 taxon; counts are in the preprint; other warned higher-rank taxa stay in T3 because their displayed Coverage after the stacking penalty is below 0.25). Use C, A, plausibility and the blanks to rank taxa; use the tier as a quick tally and to spot the taxa with weak support. For a merged multi-sample node the tier shown is the worst across samples and n/N comes from that same sample.

**Observed precision per tier (simulated benchmark, default thresholds, final gated outputs, v1.1.0 with the T1 guard).** Tiers describe called taxa after the classifier's gates; lower tiers (T3-T5) are not an FP-free guarantee. Taxa are classed by the composition of their scored reads (false positive = false-positive reads outnumber true and near-true reads); only taxa with direct reads and scored reads are counted. The first table gives the nine calibration libraries (694 taxa): Yukon (six libraries), Patagonia, Ontario and Western Europe. The second gives all 14 final libraries (1,242 taxa; the nine plus Yukon_up_bac_euk_damage, New Zealand, East Africa, Marine and Australia). T1 and T2 are in-sample, because the T1 guard was fitted on these libraries. The per-tier share of false-positive reads is given in the preprint.

Nine calibration libraries (694 taxa; in-sample):

| Tier | Taxa (share) | Exact-species / near true positives | False-positive taxa |
|---|---|---|---|
| T1 | 234 (33.7%) | 160 / 74 | 0 |
| T2 | 148 (21.3%) | 55 / 93 | 0 |
| T3 | 308 (44.4%) | 26 / 282 | 0 |
| T4 | 4 (0.6%) | 1 / 3 | 0 |
| T5, T6 | 0 | | |

All 14 final libraries (1,242 taxa):

| Tier | Taxa (share) | Share of direct reads | Exact-species / near true positives | False-positive taxa |
|---|---|---|---|---|
| T1 | 459 (37.0%) | 53.9% | 313 / 146 | 0 |
| T2 | 227 (18.3%) | 15.4% | 59 / 165 | 3 |
| T3 | 551 (44.4%) | 30.7% | 36 / 511 | 4 |
| T4 | 5 (0.4%) | 0.0% | 2 / 3 | 0 |
| T5, T6 | 0 | | | |

Precision (taxa that are not false positives) is 100% in T1 (459 of 459), 98.7% in T2 (224 of 227), 99.3% in T3 (547 of 551) and 100% in T4 (5 of 5). Before the T1 guard (the benchmark run), T1 held 463 taxa with 3 false positives (precision 99.4%); the guard demoted those three and 1 true T1 call.

The seven false-positive taxa all fall in the five non-calibration libraries (7 of 548 taxa, against 0 of 694 in the nine calibration libraries), and all are sister-genus calls within the correct family (four species-rank, three genus-rank). With the guard, three are in T2 (East Africa, Elephas maximus, called from reads of the true species Loxodonta africana, a sister species, every assessable evidence line met; Australia, Albizia odoratissima, whose true plastome is absent from the database; Australia, Lasiorhinus krefftii, called from reads of the far more abundant Vombatus ursinus) and four are in T3 (New Zealand, Emeus and Emeus crassus, called from reads of Anomalopteryx didiformis; Marine, Gephyrocapsa; Australia, Casuarina). The Patagonian Camelidae sp. PDM-2021 node is counted as a true positive (correct at family level). The sources are tabulated in the preprint (Supplementary Table S19).

Across the 14 final libraries 3 of 463 T1 taxa were false positives before the T1 guard and 0 of 459 with it (the guard also demoted 1 true T1 call; with the guard 3 of 227 in T2 and 4 of 551 in T3; the guard was fitted post hoc on the same libraries). **A tier cannot catch a call to a near-identical sister species:** reads of one species can be explained about equally well by a close relative in the reference, and then every evidence line (damage, coverage, reads, posterior, robustness, identity) can be met for the wrong species, as for Elephas maximus. T1 therefore means "strongly supported", not a guarantee. In-sample: the nine calibration libraries had no false-positive taxon in any tier, and all seven false-positive taxa were in the five other libraries (7 of 548 taxa). Those five are not an independent test of the tier calibration either: the T1 guard was fitted on all 14 libraries, and Australia supplies two of the three T1 false positives the guard was designed around. The plain wording (T1 "strongly supported", T2 "very likely", T3 "likely", T4 "potentially", T5 "possibly, interpret cautiously") follows the observed ordering; T3-T5 are not an FP-free guarantee either. T6 was empty in these libraries (no blank control, no contaminant list).

## Appendix B. Older Tier Schemes (Files From Earlier Versions)

Files made by earlier versions record the scheme they used, and the GUI quotes it.

#### Scheme c5 (previous default; T0-T5)

The c5 scheme uses the lines below (a separate "stacking" line instead of folding it into Coverage, a combined "support" bonus line, no Robustness or Identity lines) and a T1 of at least `c5_min_lines_for_t1` (3) lines. Only the lines that *can be assessed* for the taxon count:

1. **Damage** - met when the taxon shows damage above the background (the per-taxon damage test of the A score); unmet when it is clearly less damaged than the rest of a damaged library; not assessed when the evidence is inconclusive, mixed, unmeasurable, or the library is undamaged or UDG-treated.
2. **Coverage** - the Coverage spoke value is at least `c5_min_coverage` (0.40); not assessed when the file has no coordinate evidence for the taxon.
3. **Posterior** - mean posterior at least `c5_min_posterior` (0.90).
4. **Direct reads** - at least `c5_min_direct_reads` (50) reads assigned directly to the taxon itself (not the cumulative reads of its descendants that the Reads *spoke* uses).
5. **Blank control** - only when the run has a blank control: blank fraction at most `c5_max_blank_fraction` (0.10) and no blank veto on A.
6. **Support** - bonus line: met when the regional, pollen or fossil table supports the taxon; otherwise not assessed.
7. **Stacking** - present only when a stacking warning fired, as one extra unmet line.

With *m* lines met and *u* unmet among the assessable ones: **T1** u = 0 and at least `c5_min_lines_for_t1` (3) lines; **T2** u = 1 and m >= 2; **T3** u = 2 and m >= 1; **T4** m >= 1; **T5** none met. **T0** is decided first and is unchanged: user-marked contaminant, blank fraction above 0.5, or a blank rate ratio at or above `blank_rate_ratio_reject` with at least `blank_rate_ratio_min_blank_reads` blank reads.

Scheme c5 meanings (older files; flagged is tier 0): T1 every assessable line met (at least 3 lines); T2 one line unmet and at least two met; T3 two lines unmet and at least one met; T4 at least one met; T5 none met; **T0** flagged.

**Legacy scheme (`tier_scheme = "legacy"`, and files from older versions).** The older tier counts up to seven yes/no lines, is blind to Coverage and read counts, and shows "n/7":

**The seven evidence lines of the legacy scheme:**

1. **Damage** — a mean terminal damage score (C-to-T at the 5′ end and G-to-A at the 3′ end, see Section 9.8) of at least 0.02 (the threshold is configurable). An elevated rate is consistent with ancient DNA.
2. **Breadth** — at least 5% of the reference covered; reads are not all stacked on one locus.
3. **Posterior** — the taxon's reads average a posterior of at least 0.75. Confident assignments for the reads of this taxon.
4. **Blank control** — at most 10% of its reads in the extraction blanks (only when blanks are in the batch). Not predominantly found in extraction blanks.
5. **Ecological support** — taxon is expected in the geographic region of the sample according to the regional-taxa (plausibility) table, at "nearby" tier or better (Section 13.2.3). Only a row for the taxon itself or an ancestor up to genus counts.
6. **Palynological support** — taxon matches pollen records from the same stratigraphic context.
7. **Fossil support** — taxon has known fossil occurrences compatible with the sample's age and location (see Section 9.4).

**Tier assignment logic** (in `summarize_assignments()`):

```python
# n = number of evidence lines satisfied
# has_stacking_warning = a stacked_locus_warning or high_ses_warning flag is present
# (single-locus / conserved-region stacking signature) -- reused from the flags
# already computed earlier in the same function, not recomputed here.
if flagged:                                                             t = 0  # X Flagged/contaminant
elif n >= 4 and damage >= damage_tier1(0.05) and not has_stacking_warning: t = 1  # hexagon Tier 1 — highly supported
elif n >= 3 and damage >= damage_tier2(0.02):                           t = 2  # pentagon Tier 2 — well supported
elif n >= 2:                                                            t = 3  # square Tier 3 — moderate support
elif n == 1:                                                            t = 4  # diamond Tier 4 — weak support
else:                                                                   t = 5  # triangle Tier 5 — present only
```

Tier 1 also requires that the taxon's reads are not piled up on a single locus (no stacking warning); a stacked taxon can reach Tier 2 at most.

| Tier | Badge | Meaning | Typical interpretation |
|---|---|---|---|
| 1 | hexagon | ≥ 4 evidence lines + tier1 damage proxy (mean per-read damage score ≥ 0.05) + no stacking-locus warning | Most lines met; check C and A before treating it as ancient |
| 2 | pentagon | ≥ 3 evidence lines + tier2 damage proxy (≥ 0.02) | Well supported by the line count; check C and A |
| 3 | square | ≥ 2 evidence lines | Some support; treat cautiously |
| 4 | diamond | one evidence line only | Little support (this does not mean the taxon is modern) |
| 5 | triangle | 0 evidence lines | Detected but no line met |
| 0 | X | Flagged (blank fraction >50%, blank rate ratio at or above `blank_rate_ratio_reject` with at least `blank_rate_ratio_min_blank_reads` blank reads, or marked as contaminant) | Likely reagent contaminant |

## Appendix C. Benchmark Scenarios

The benchmark scenarios are fourteen gargammel-simulated ancient metagenomes modelled on eight regions: Yukon (seven libraries, including `Yukon_up_bac_euk_damage`, the most complex, with bacteria, eukaryotes and ancient damage), Patagonia, Ontario, Western Europe, New Zealand, East Africa, Marine and Australia. Nine of them (Yukon, Patagonia, Ontario and Western Europe) were used for calibration; four (New Zealand, East Africa, Marine and Australia) were held out and never used for tuning the classifier defaults, and `Yukon_up_bac_euk_damage` was in the development set but not the calibration set. The tables in Appendix A were produced before Marine and Australia were added and cover up to twelve libraries; the fourteen-library results are in `docs/BENCHMARK.md`. Every simulated read has known source taxa, so calls can be scored exactly. Tables in this manual that name a region refer to these libraries.
