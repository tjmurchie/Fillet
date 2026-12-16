# Changelog

All notable changes to Fillet are documented here.

## [Unreleased]

## [1.1.3] - 2026-12-16

### Fixed

- **`fillet batch` now uses the batch's blank (negative-control) libraries when classifying every other library.** Each
  library used to be classified in its own call, so a library never saw the blank: `blank_fraction` stayed 0, the T6
  blank flag and the cap on A could not fire, and the "Blank control" evidence line was met vacuously. Blanks (from
  `is_control` / `control_type` / `sample_type`, or `--sample-sheet`) are now aligned first and their alignments are
  classified alongside each other library as evidence only: the blank rows and reads are not added to that library's
  results, and each blank is still classified and saved as its own library. A log line `[blank pooling] <library>: pooling
  blank(s) <blank>` names what was pooled where, and the `.fillet` parameters record `pooled_blanks`. New option
  `--no-pool-blanks` restores the old behaviour. A batch with no blanks is byte-identical to before. The merged-replicate
  (`.fltmerge`) reclassification is unchanged (it never used the sample sheet).

## [1.1.2] - 2026-12-08

Classification and evidence-tier output are identical to 1.1.1 at default settings. No classifier or tiering code was changed
(`relic_lca`, `evidence_tier`, `tier_overlay`, `io` and `report` are untouched). The engine changes below affect only the
simulation-scoring path (`--simulation` and `--simulation-strict`), which is off by default. The main addition is a launch wizard
step for recording a simulated dataset and grading it.

### Added

- **Top Taxa: a Columns button with one width slider per column (Name, Rank, Reads, T) and a Reset button**, so the table is readable in the narrow right dock. Dragging header edges still works; Name still stretches with the dock; widths are remembered between sessions.
- **Launch wizard: a Simulation step for recording a simulated community (new page id 15).** It appears right after Samples
  only when "This is a simulated dataset with known ground truth" is ticked, in the batch, single-sample and reclassify
  workflows. It records an existing simulation (it does not make reads): a table of the simulated taxa (scientific name and
  NCBI taxid with the offline taxonomy lookup, group, the reference accession(s) the reads were simulated from, optional
  library, read pairs, proportion, damage on/off and notes), with Add taxon, Paste rows, Load file (design table or any
  ground-truth manifest layout the engine reads), Add row, Remove rows, Clear and Look up taxa. Problems are shown inline: an
  unknown taxon, a repeated taxon, an accession given to two taxa, a malformed accession, proportions that do not add up to
  100 percent per library, with a visible total. The page writes the ground-truth manifest (`accession,spp,taxid`, one row per
  accession, read back by `load_ground_truth_manifest`) and a design table (TSV) with the full record into a chosen folder, and
  sets `--simulation-ground-truth-manifest`. The table is kept in the profile as an optional `[simulation]` table and therefore
  in drafts. New modules `wizard/simtable.py`, `wizard/simgrade.py`, `wizard/simmeta.py`, `gui/launch_wizard/page_simulation.py`;
  new help page `simulation` and manual section 2.2 ("Setting up a simulation run"). No command-line option was added or removed.
- **Simulation step: grade at the end of the run, or grade later.** "Grade later" makes the run without any grading option and
  writes the exact `fillet score-simulation` command (and a small file next to the manifest) that grades it afterwards. This is
  NOT a blind benchmark, and the page, help and manual say so: read names carry the source accession and are stored in the run's
  tables and `.fillet` files, and a later grade is approximate and not comparable with grading at the end of the run (raw calls
  only, no final-gated tables, no duplicate-read accounting). The radio button is labelled "Grade later (the run is not given the
  truth)". The grading options of such a run are kept only under `[simulation.blind_options]` in the saved profile, so an older
  Fillet or `fillet run --profile` cannot emit them and grade the run itself; an unknown `[simulation] grading` value is reported
  instead of silently meaning "at the end of the run".
- **Simulation step: "Describe how it was simulated" and a checker.** A small form records the simulator, read layout and length,
  fragment-length distribution, damage model and rates, coverage and notes, and writes the two-column file that
  `--simulation-metadata` reads. A "Paste a command" box reads a `gargammel` or `art_illumina` command line, fills only the fields
  it is sure about (art_illumina long forms such as `--paired` included; gargammel `--minsize`/`--maxsize`) and lists every flag it
  did not use. "Check the simulation" resolves every accession (NT accession index, then the table's own taxids and names) and
  previews read names; it runs in the background, is linear in the table size, and reports lines as `OK`, `!` (warning) or
  `x` (error).

### Fixed

- **Launch wizard: Save (bottom right) now opens a real Save as dialog and says what it wrote.** It used to ask only for a
  folder, so there was no way to type a file name and no sign afterwards of what had been saved. The dialog is titled "Save the
  run profile as", starts at `<run name>.fillet_run.toml`, and the name you type becomes the run name, so the launch script,
  README and manifest are named to match and are written next to it. Replacing another run's files still asks first. A list of
  every file written (with Open folder and Copy path) is shown afterwards, and the Launch page status line names the profile.
- **Launch wizard: the template and simulation-manifest saves also ask for a file name (Save as).** "Write a template file..."
  and the simulation page's folder question were folder choosers; they now start with the default file name, the design table
  is written beside a manifest under the same stem, and the full paths written are listed. Single-file saves (fossil table,
  plausibility region, commands, metadata export) keep their status line and now carry the full path in its tooltip.
- **`--simulation-strict` now reaches the scoring step of `fillet batch`, `fillet metagenome` and `fillet batch-metagenome`.** It
  used to be forwarded only to the run-start check; during per-library scoring strict was silently off.
- **Strict never discards finished work at scoring time.** Strict stays fatal at preflight. When scoring finds unresolved truth,
  or cannot grade a library at all (for example a real library in a simulation batch, resolved fraction below the minimum), the
  normal outputs, `simulation_unresolved_truth.tsv` and the `.fillet` file are still written, the failure is recorded in
  `pipeline_summary.json` and the `.fillet` provenance, the remaining libraries run, and the command exits with status 1 at the end.
  The failure survives a resume: a rerun that skips a completed library reads it back from `batch_progress.json` and still exits
  non-zero. Behaviour with strict off is unchanged.
- **Wrong help text for the simulation truth manifest.** The manifest maps the accessions of the simulated source sequences (not
  read names) to taxa, and is tried after the NT accession index; the minimum resolution fraction counts distinct accessions.
  Corrected in the wizard catalogue, options reference, schema descriptions, command-line help and manual.
- **Wizard: the simulated-dataset tick box was hidden under the sample table, and Full screen (F11) did nothing on some displays.**
  The box now sits at the top of the Samples step in every workflow, with a note that it adds the Simulation step, and shows the
  manifest and metadata file boxes there. The button is now "Fill this monitor (F11)": it makes the wizard fill the ONE real monitor
  it is on (asked of the X server, so two monitors that a remote display shows as one wide screen are not spanned), keeping the
  title bar. The wizard is a plain top-level window (not a dialog-type one), a second press restores the exact earlier size, position
  and maximised state, both buttons and the menu entry stay in step, it works from every page, and it says so on screen when the
  window manager does not let the window fill the monitor.
- **Wizard: templates and format help for the two simulation files.** Create template buttons (Samples and Simulation steps) write
  a ready-to-edit ground-truth manifest (with a README), simulation metadata and design table that load through the engine's own readers;
  a picked file that lacks required columns is reported by name; Format help lists the columns.
- **Duplicate manifest rows no longer overwrite silently.** An accession listed more than once with conflicting truth prints a
  warning listing both rows and is an error at the preflight under `--simulation-strict`. The later row is still the one used.

### Changed

- **Alignment window: orange reads, taller rows, solid blocks when zoomed out.** The aligned part of each read is now drawn
  orange (the old default was blue for the forward strand; the reverse strand is a lighter orange, unresolved reads stay grey),
  distinct from the mismatch, damage (C to T red, G to A purple) and insertion (green) colours, in the light and dark themes.
  Default row heights are larger (Compact 8, Normal 12, Expanded 17 px per read; the View menu row height still chooses). Between
  0.22 and 0.6 pixels per base, reads that touch within 1.5 px in a lane are merged into one block, so dense stretches read as
  solid blocks (every read in view counts, none is sampled away); the depth view below 0.22 px/bp is also orange. Zoomed in, each
  read is still its own box. No data loading or classification change.
- **Simulation grading settings live in one place in the launch wizard** (the Simulation step; Strict also stays on Advanced).
  The duplicate "Simulation grading" section on the Compute page is removed. Saved profiles and drafts that carry any
  `simulation-*` key load, round-trip and launch as before.
- **Packaging.** `pyproject.toml` declares the licence as the SPDX expression `AGPL-3.0-or-later` (requires setuptools 77 or newer
  to build).

### Documentation

- **Benchmark section rebased onto the preprint.** The README "How well does it work?" section (replacing the old
  TAS / TAS-FN / Recall / Divergence table), the new docs/BENCHMARK.md (comparison tables, evidence-tier precision, cost, limits;
  five figures under docs/assets/benchmark/), docs/DESIGN.md, FILLET_MANUAL.md and docs/INSTALLATION.md now carry the preprint's
  fourteen-library numbers, and say where the benchmark has limits.
- **Wizard-first tutorial.** The README quick start and docs/GETTING_STARTED.md lead with the launch wizard (page-by-page
  tutorial with four screenshots, then the same run on the command line); docs/WIZARD.md names the Welcome page controls;
  docs/READING_RESULTS.md mentions `--no-t1-guard` and the user-set T6 mark.

### Not changed (documented limit)

- Grading later cannot match grading at the end of the run, because the run only writes the list of duplicate-dropped reads and
  the final-gated scoring tables when it is made with `--simulation`. Making `fillet score-simulation` equivalent would be an
  engine change and is not part of this release.

## [1.1.1] - 2026-12-07

Classification and evidence-tier output are identical to 1.1.0 at default settings (verified on the Yukon and Ontario
libraries). No classifier or tiering code was changed. The only classifier-side addition, the RefKing locus fix, is opt-in and
OFF by default; a validation rebuild of the Australia library with the fix on reduced false-positive reads by 66% (6,771 to
2,294; Casuarina 4,595 to 275) and raised TAS-FN by 0.004, with no T1 false positives and one new tribe-level T3 false positive
(Ingeae). Everything else is GUI display, R export, help text and community-analysis (hidden) work.

### Added

- **GUI cache built by default, with a hint when it is missing** (display only; classification output is unchanged, the cache
  is additive). New master switch `[export] gui_cache` (default true; `false` skips all four caches, the existing
  `gui_cache_assembly/topn/damage/coverage` keys still switch off one at a time). The Assembly, Alignment, Damage and Coverage
  caches are built as the last step of writing the `.fillet`; if the in-transaction build fails, a second attempt is made from the
  finished file (`gui_cache.ensure_gui_cache`), and a failure only warns, it never fails the run. In the viewer, a file with no
  cache (older files, or `gui_cache = false`) shows a small dismissible status-bar hint that node loads can be slow, with a
  "Build GUI cache" button that runs the same builder as `fillet add-gui-cache` on a background thread (a sidecar next to the
  file; hint plus exact command only when the folder is read-only). Without the cache the Coverage and Damage tabs read about
  2,000 reads' payloads from disk per node (40 to 75 s on a 15 GB file on a network drive). Code: `gui_cache.py`
  (`export_cache_names`, `missing_caches`, `has_gui_cache`, `ensure_gui_cache`), `gui/gui_cache_hint.py`, `cli.py`,
  `gui/main_window.py`; wizard catalogue, schema and `docs/OPTIONS_REFERENCE.md` regenerated.
- **Node-click loading policy for the bottom panels** (display only). New "On node click" setting (Always default / Ask / Manual,
  remembered): Ask shows a small inline bar (Load, Not now, Always, Manual) when a different node is clicked, Manual never loads on a
  click; the row above the tabs shows "not loaded for <node>", a "Load for this node" button and a visible Stop / Start button
  (Esc and the status-bar x do the same). Nodes above 20,000 reads ask Load / Load capped / Cancel in Ask mode (existing Cap kept in
  Always mode), and a large Top Taxa species row (e.g. ~73K reads) no longer freezes the GUI on expand: it runs on a worker thread
  (Always/Manual) or waits for a click on its row (Ask), and can be stopped.
- **Opt-in RefKing locus fix** (`fillet batch --refking-locus-fix`, `--refking-locus-cap N`; `RefModeConfig.refking_locus_fix`,
  `refking_locus_cap`). OFF by default, so default behaviour and the frozen benchmark are unchanged from 1.1.0. When on, the
  shared-DB reference selection (1) recognises plastid spacer and gene marker loci the default keyword set misses (psbA-trnH and its
  aliases such as trnH-psbA, trnS-trnG, rpl32-trnL, atpF-atpH, trnS-psbZ, ycf6-psbM, ndhF, rps16, rpl16, rpoB, rpoC1, rpoC2,
  ycf1, accD), which were previously dropped as short GenBank records; (2) keeps at most N records per locus per taxon (default
  `REFKING_LOCUS_CAP_DEFAULT` = 2) with a deterministic accession tie-break; and (3) writes a locus completeness report
  (`<prefix>.locus_completeness.json/.tsv`: loci requested, records kept and dropped per locus, loci with zero records). Motivation:
  about 5,875 locus-lost false-positive reads (Allocasuarina psbA-trnH, surfacing as a Casuarina false positive) in the Australia and
  Patagonia libraries. Status: validated on Australia (see above); a Patagonia validation is in progress. The option is active
  only when `refking_locus_fix` is set, and the default will be switched on only after further validation.
- **Core-barcode exemption (part of the opt-in locus fix; no effect when it is off).** A record whose title also names a core barcode gene (rbcL, matK, ITS or COI, e.g. "accD-rbcL intergenic spacer") is not
  relabelled as a locus record: it stays in the ordinary barcode budget, so such taxa do not lose their core barcode class to the
  per-locus cap. Whole-word matching is used, and isolate or clone names such as "CO1.1" are not treated as the COI gene.

### Changed

- T1 precision statistic in the tier explainer now matches the preprint (3 of 463 before the guard, 0 of 459 with it).
- T1 share statement (`C6_T1_SHARE_PHRASE`, explainer page, manual Appendix A tier tables, DESIGN) updated from the 12-library numbers to the preprint's 14-library numbers (T1 37.0% of taxa and 53.9% of direct reads; per-tier counts and false-positive taxa from the preprint); wording only.
- **Coverage tab redesigned as three columns (display only).** LEFT: the details of every reference (name and length, `cov=`
  score, the read count (moved here from the right edge of the plot), mean depth, bases at >=1x/>=3x, bins, longest gap, the
  coverage class) under a summary box with the score, the RELIC Coverage spoke and the project stacking metrics, each with a
  hoverable `?` and a one-line plain-language reading (stacking flagged or not; the score and the spoke are different
  quantities). MIDDLE: the axis, summary track and, per reference, the depth graph with the read track; the read bars now fill
  their track and the rows fill the dock (auto row height, or a Rows: choice; many references scroll). RIGHT: a dedicated
  fixed-width column of per-reference depth charts (bases covered at >=1x/>=3x/>=10x) aligned with the rows. The columns have
  draggable splitter handles and scroll bars (vertical scrolling is shared), their widths and the row choice are remembered,
  and a Summary button hides the summary box and legend. A compact always-visible legend explains every drawn element (read
  posterior colours, depth bars, expected band, mean and 1x lines, gaps, reference lane, scale bar, summary area and stripe,
  the depth charts, the alignment-window box), every plot part has a hover tooltip, and the PNG/SVG export now contains all
  three columns, the legend and the summary lines. Ctrl+scroll zoom, Cap, Load entire node and A+/A- are unchanged.
  Follow-up tweaks (display only): the summary band above the plots is compact (score and spoke on one line, the
  plain-language line moved into the tooltips and the export) so the plots start right under the legend; each reference row
  gives the depth graph about four fifths of the plot height and a slim read track, like the Summary chart; the left column
  is a little wider by default.
- **Fixed: the Coverage tab "Cov. score" no longer collapses to a red 0.00 while the rows show real coverage.** The score
  averaged the references weighted by reference length, so a node whose reads sit on one mitogenome (1,679 of 1,716 reads)
  plus many same-length references with 1-12 stray reads each was diluted to ~0.00 (the row said `cov=0.45`). References are
  now weighted by their reads (one reference scores as before); with no read to score the badge reads `n/a` in a neutral
  colour. Display only; no classification or tier changed.
- **Coverage/assembly classes renamed from "Tier A-D" to "Coverage class A-D".** The A-D grade that says how much of a
  reference is covered (A: at least 80% of the reference at 3x or more) was written "Tier A" to "Tier D", which collided
  with the T1 to T6 evidence tiers. Display text only: the coverage header now reads `Coverage class A (99% at >=3x)`,
  `Coverage class B, partial (...)`, `Coverage class C, low (...)` and `Coverage class n/a (no coverage data)` (the
  not-a-candidate line is unchanged: `Assembly: not a candidate (...)`); the criterion tooltips read `Coverage class A: ...`;
  the `assembly-candidates` text table says `Class A: n | Class B: n | Class D: n` and its column header `Class`; the
  command help, the Fillet Manual, `docs/GETTING_STARTED.md` and the help/explainer text were updated to match.
- Unchanged for output compatibility: the stored `tier` and `legacy_tier` columns and JSON keys of the
  assembly-candidates TSV/JSON and the GUI cache (the values are still the letters A, B, C, D, `?`), and the
  `--min-tier` option of `fillet assembly-candidates` (still A, B, C or D).

### Fixed

- **Analysis, Stacked Bar (AN1).** It now keeps the taxa with the MOST reads (not the first N in list order), pools the rest into an "Other" band, and Proportional normalises over all selected taxa, so the bars add up to 100% of the real reads; the R export does the same.
- **Analysis, PCA and PCoA (AN2).** PCA plots the principal-component scores (U x S), not the unit-norm U, in the viewer and in the R export; the PCoA percentages use the positive-eigenvalue convention in both.
- **Analysis exports (AN3).** The reproducible-code README (and a `.provenance.txt` next to a CSV) records the toolbar tier / read filter, the user-T6 marks, the ticked and unticked samples and how blanks were handled; data.csv gains a `user_t6` column; Export evidence heatmap files always uses the file currently open.
- **Evidence heatmap (AN4).** Blank / negative-control columns are left out by default (they fed the top-N ranking and the summary rows); the GUI export follows the ticked samples; new `fillet plot --include-controls` keeps them, labelled `[blank]`.
- **Analysis small fixes (AN5).** Bar Chart "colour by reads" no longer fails when every bar has one read or fewer; an undefined sample correlation (a constant column) is shown blank / n/a instead of 0; diversity, ordination and correlation charts say they are computed over the selected taxa only.
- **Analysis, Stacked Bar and Bar Chart export colours.** The `taxon_color` column of the reproducible-code `data.csv` is the colour the viewer draws, not the colour of the list position: for the Stacked Bar the palette position is the rank by reads; for the Bar Chart (sorted "By reads" or "Alphabetical", with a palette active) it is the position after the sort.
- **Analysis, PCA convention.** The viewer now standardises with the sample standard deviation (n-1), exactly like `sd()` in the exported R script, so the PC scores in R equal the viewer's up to the sign of an axis (they differed by sqrt((n-1)/n); the variance percentages were already identical); the export README states the convention.
- **Analysis, number formatting.** Alpha Diversity (Shannon of a one-taxon sample) and the Sample Correlation heatmap no longer print "-0.00", in the viewer and in the R scripts; the R correlation heatmap prints "n/a" (not "NA") for an undefined r, as the viewer does.
- **Analysis R templates, caption.** The long "Exploratory: raw read counts ..." caption is wrapped (it was clipped at the default 8 x 5 in) in the PCA, PCoA, Alpha Diversity, Rarefaction and Correlation scripts.
- **Analysis, marking a taxon T6.** The refresh no longer resets the samples ticked in the Analysis panel (a ticked blank stays ticked).
- **Analysis and Simulation panels, layout.** The Analysis global / chart option bars wrap instead of truncating ("Labe", "Redra") or overlapping, and the Scale, Reads, W and H boxes are wide enough for their text; the Coverage title elides with "..." (the full title, with the help tip, shows on hover) instead of being cut under the "?" button; Simulation tables and buttons ("Export TSV", "Open Explorer") fit their text and the FP Explorer "Metric" column is no longer cut; the Scorecard figures use constrained layout (no clipped axis labels), light legend text and small legend markers.
- **Simulation Explorer, Recall vs Divergence (SI1).** The horizontal axis is now the mean lineage recall (mean TAS + divergence), so every point sits on its own TAS contour; it used the classification rate.
- **Simulation Explorer, never-aligned reads (SI2).** The Scorecard line, the dock and the Recall-vs-Divergence figure show reads that never aligned, with the input-based classification rate and TAS, when the file knows the input read counts.
- **Simulation wording.** The share of aligned, eligible reads that received any call is called "Classification rate" everywhere (the Scorecard strip and the Analysis Simulation dock, which said "Overall recall"; it is the same number), and the input-based version "Classification rate of input" / "TAS of input". It is not lineage recall, which is what the TAS contours use.
- **Simulation Explorer, severity and wording (SI3).** Severity bands follow the stored FP grade for unranked clade / no-rank LCAs; the Near TP tooltip also covers correct calls that stopped at the genus; FP fractions use aligned, eligible reads; the cross-scenario axis shows a negative mean TAS; the 100-pair cap is stated; the FP Explorer's evidence tier honours user-T6 marks, also while it is open; denominators read "aligned (eligible) reads".
- **One posterior scale in every display (Fig 9).** The Authentication tab's "posterior vs reads" plot coloured a taxon green at a mean posterior of 0.90 while the RELIC spider's Posterior wedge (0.80 = 0, 1.00 = 1) drew the same taxon yellow. The plot, its dashed zone lines and legend, the tree's Posterior colour mode and its legend now all take their colours and zone edges from the Posterior spoke's shared zone functions in `authenticity_spokes` (raw posterior 0.84 / 0.88 / 0.92 / 0.96 for the zone edges; the y axis stays the raw mean posterior; legend titled "Posterior (RELIC scale: 0.80 = 0, 1.00 = 1)"; because of floating point, a mean posterior of exactly 0.84, 0.88 or 0.96 sits in the zone below, so the labels read "Green > 0.96", "Yellow-green ≥ 0.92", "Yellow > 0.88", "Orange > 0.84", "Red ≤ 0.84"); the evidence tier's default 0.90 pass mark is a separate dotted line labelled "tier pass mark (default 0.90)" (the plot is not given a run's custom `c5_min_posterior`). Single-read posterior colours (coverage stripes, alignment viewer) keep their own read-level cut-offs and are labelled "read posterior".
- **Posterior colour, NaN.** `posterior_spoke_value` now returns NaN for None, Python NaN and numpy float32 / float64 NaN alike (a float32 NaN used to come back as 1.0, so the tree's Posterior colour mode could paint a missing posterior green); it agrees with `posterior_zone` / `posterior_hex`, which already treated all of these as unknown (grey).
- **Authentication tab, damage vs breadth dot colour.** The selected taxon's dot on the terminal C to T plot was coloured by raw bands (2 / 5 / 10 % C to T and breadth bands), so a taxon such as Panthera looked green while its Damage wedge in the RELIC chart was another zone. The dot now takes the colour of the same Damage spoke zone as the wedge (grey, and a legend entry "Damage spoke not judged / N/A (grey)", when the Damage spoke is not available); the legend lists the five Damage spoke zones; the 2 / 5 / 10 % guide lines stay but are drawn in neutral ink and labelled "raw C to T 2% / 5% / 10%" so they are not mistaken for zones; the plot help, the explainer and the overview-PDF key say so.
- **Legend tab, Node size block.** A draggable splitter now separates the Legend entries from the Node size block, which has its own scroll bar so it can be shrunk; the position is remembered (default unchanged).
- **Combo boxes, popups.** Every combo popup (for example "Tier (evidence)..." next to Apply / Set Color) now widens to its widest item, up to the width of its monitor, without changing the closed box.
- **Analysis, option bar dividers and chart scroll bars.** The option-bar dividers are 1 px theme-coloured lines (never white bars on the edge of a combo box), a divider that would start a row, end a row (the next item wraps), trail the bar or follow another divider is parked, the chart's scroll bars are slim and themed, and a fixed-size chart is centred instead of sitting in the corner with its scroll bar far to the right.
- **Tooltips on a two-monitor single screen.** On a display where Qt sees one screen spanning several monitors (Xinerama / RandR), tooltips placed by Fillet's tooltip manager are clamped completely inside the monitor holding the pointer when more than one monitor is detected, so they no longer straddle or hop to the other monitor. The tree hover, the Authentication panel's instant tips and the Authentication plot hover tips go through the same manager and are clamped too; the few tips that a widget still draws itself with Qt's own tooltip (alignment window, spider chart, legend) are not clamped.
- **Tree node tooltips, bounded width.** The node tooltip used a no-wrap table and was shown through Qt's own tooltip, so a long Evidence tier line (header, reason and "n lines met" on one line) made it very wide and it could spill onto the other monitor. It is now wrapped at about 64 characters with explicit line breaks: a short "Evidence tier N, short wording" header, then "Reason: ..." and the "n/N lines met, scheme" detail on their own wrapped lines; flags and the legacy simulation notice wrap too. No information is removed. These tips go through Fillet's tooltip manager (`tooltip_manager.show_text`), which bounds the width (520 px).
- **Authentication tab, posterior vs reads y axis.** The y axis ran 0 to 1 although nearly every taxon has a posterior of 0.80 to 1.00, so all dots sat at the top. It now starts at 0.78 (the zone edges 0.84 to 0.96 and the 0.90 pass mark stay in view) and is extended downwards, in steps of 0.05 and never below 0, when a taxon scores lower, so no taxon is clipped. When zoomed, the axis label says so ("y axis starts at 0.78"). Other plots are unchanged.
- **Authentication tab, posterior vs reads: optional log-error view.** The plot's settings menu has a new "Posterior axis" choice: "Linear zoom" (the default, unchanged) or "Log error (1 − posterior)", which plots 1 − posterior on an inverted log axis so the 0.99 to 1.00 band, where most taxa sit, is spread out (top = most certain). The RELIC zone edges and the 0.90 pass mark are drawn at their converted positions (error 0.16 / 0.12 / 0.08 / 0.04 and 0.10); a posterior of exactly 1.0 (error 0) is drawn at an error of 1e-4 and the plot says how many taxa are on that floor. The choice is remembered per plot slot. The density layer is linear-axis only and is skipped in this view.
- **Profile: posterior vs reads, by kingdom.** It used a fixed 0 to 1.08 y axis; it now uses the same adaptive zoomed axis as the scatter (starting at 0.78, extended down for a low taxon), and the axis label says "(from 0.78)".
- **Taxon details, evidence tier reason and user-set T6.** The reason a node is not tier 1 (the cap, the unmet evidence lines or the T1-guard reason) is now a visible "Why" row under the Evidence tier row instead of only a tooltip. A taxon you marked T6 reads "tier 6 (user-set; computed T2)", as in the Data tab, and its Why row gives the reason for the computed tier.
- **Taxon details, numeric spoke strip and more measures.** A "Spoke values" strip above the table shows the seven RELIC spoke values (Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity) as numbers in the chart's own zone colours, computed by the shared `authenticity_spokes` functions (N/A shown as N/A). New rows, shown only when the stored metrics carry them and grouped in fold-away sections (state remembered): Reads and alignment (mean identity, mean query cover, median fragment length, mean entropy, hit uniqueness), Coverage evenness (stacking status, coverage Gini), Damage background (interior C to T and G to A rates, the baseline for the Peak rows), a Blank control section (the blank fraction, moved out of Coverage, plus the blank rate ratio that the Blank ctrl spoke is built on when the run has a blank) and Plausibility (category, review note, gate weight, organelle gap). Eco support now reads "yes", "checked: no" or "not checked" when the file records `eco_checked`; Pal and Fos support stay yes-only because no checked flag is stored for them.
- **Taxon details, tooltips and wording corrected.** "Weighted reads" is a clade total in which each read adds its whole posterior (reads are never split between taxa); the "Hard reads" tip no longer says weighted reads split a read; "Mean posterior" is the unweighted mean of the per-read posteriors over the clade (not a probability; the Posterior spoke rescales it 0.80 to 1.00, the tier line passes at 0.90, a multi-sample view shows the highest value); "Conflicted reads" (whole clade, any conflict) and "Conflicted fraction" (direct reads, cross-clade conflict only) now state their different definitions. The Details explainers, the Blank fraction wording and `docs/EXPLAINERS_GENERATED.md` match.
- **Conflicted fraction on nodes with no direct reads.** The engine can leave a stale `direct_conflicted_fraction` of 1.0 on a row whose direct reads were zeroed by the windows rank promotion (`relic_lca.py`, `windows_rank_promote_threshold`; four such rows in a simulated Australia file: root, Bacteria, Pseudomonadati, Streptophytina). The Taxon details panel now shows "-" for such a node, and the tree's conflicted fraction ignores it (the amber badge already required direct reads). In a multi-sample (merged) view the highest conflicted fraction is taken only over the samples in which the node has direct reads, so a stale value from a sample without them no longer carries into the merged node (display-side merge in `viewer_sqlite.py`). The stored per-sample values are unchanged (display only).
- **Default window layout.** The left (Samples / Legend / Metadata) and right (Taxon details / Top Taxa / ...) docks now start at the same width, about 19.5% of the window each (300 to 420 px; 372 px on a 1910 px window), so the tree is clearly the dominant part. The dock layout version is bumped to 4, so a layout saved by an earlier version (for example a wide right dock) is replaced by this default once; after that your own dock sizes are saved and honoured. View > Reset side-dock widths restores the default at any time.

### Community analysis (hidden in the GUI; blocker tickets C1 to C8 of the 2026-12-01 audit)

- C1: the count matrix is built from DIRECT reads only (a disjoint partition of the classified reads): no read is counted
  twice through an intermediate rank (subfamily, subgenus, clade, no rank, ...), the reads of excluded children never leak
  into a kept parent, and an explicit out-of-scope tally is reported in the status line and the matrix export (optional
  roll-up to the nearest included ancestor; T6 reads never roll up).
- C2: the kingdom filters work on the current NCBI ranks (Bacteria, Archaea and Eukaryota are "domain", Viruses an
  "acellular root"); Vertebrates is the Vertebrata clade and Protists is Eukaryota minus animals, plants and fungi.
- C3: the scope uses the 1.1.0 evidence filter and the effective tier, so T6 and your T6 marks are never re-admitted by
  Composite, Damage, Plausible or All assigned; the minimum-reads filter counts direct reads over the analysed samples only
  (never blanks); the panel follows the toolbar filter and re-renders when the filter or a T6 mark changes.
- C4: blanks (negative controls) are shown with a [blank] badge but excluded from the matrix, diversity, ordinations and
  PERMANOVA groups unless "Include blanks" is ticked; unticking every sample shows a "no samples" state instead of analysing
  all of them; samples with no reads in scope are left out with a notice; the matrix export records the blanks.
- C5: statistics checked against R/vegan (golden files in `tests/fixtures/community`): betadisper is now an ANOVA on the
  distances to the centroids with negative eigenvalues subtracted (it was Levene's test); PERMANOVA reports F = infinity,
  R2 = 1 for perfectly separated groups; ANOSIM ranks ties by their average rank; the compact letter display no longer gives
  one letter to significantly different groups; empty samples have no diversity (NaN, not the maximum) and no NaN distances.
- C6: slot 0 can leave an ordination chart without a "QComboBox deleted" error; the sedaDNA checkbox switches the default
  distance metric; the dead per-slot Sync box is removed; Export All Plots offers PNG, SVG or PDF; the ellipse tooltip no
  longer calls a data ellipse a confidence interval of the centroid; SIMPER has a pair selector (and an all-pairs view);
  Stacked Bar has an Other band and a legend.
- C7: NMDS runs for real (non-metric SMACOF from scikit-learn, a PCoA start plus 20 seeded random starts, fixed seed) and
  reports Kruskal stress-1 with its bands; without scikit-learn the slot says it shows PCoA axes.
- C8: rarefaction is vectorised (60 samples x 10 000 taxa: 4.6 s to about 0.05 s) and distances, rarefaction curves and NMDS
  results are cached, so a redraw of an unchanged matrix is free.
- Tests changed on purpose: `_passes_auth` no longer lets tier 0 / T6 through "All assigned"; the empty-sample Shannon is NaN;
  the parent-with-children row label names its rank ("unresolved below genus").

### Packaging and release housekeeping

- Packaging and release housekeeping (no classifier change): NOTICE now credits the bundled palaeo-occurrence database, GISP2 and LR04 reference series and artwork; core dependencies and `environment.yml` list what core modules import (numpy, scipy, matplotlib, pandas, biopython, zstandard, gawk, jellyfish); LAST pin documented as 1650 (the version the benchmark runs used); lab paths removed from the bundled palaeo manifest; SECURITY.md and CODE_OF_CONDUCT.md added.
- **Terminal wizard crash fixed.** `fillet wizard --text` no longer crashes on Python 3.10 and 3.11.
- **Alignment window, no lab-specific default NT database.** The large alignment window no longer falls back to a lab-specific NT BLAST database path. The database comes from the `alignment/blastdb` setting, then `$FILLET_NT_BLASTDB`, then the database recorded in the file, or you choose one with "Reference database...".
- **Dependencies and environment.** sourmash is declared as an optional extra (`pip install fillet[sourmash]`; the near-duplicate reference step is skipped with a warning without it); the jellyfish requirement is corrected to `kmer-jellyfish>=1.1,<2` (Jellyfish 1.x, as `krakenuniq-build` needs); `environment.yml` uses conda-forge and bioconda only (no Anaconda `defaults` channel); kraken2 is optional (only for `--screener kraken2`); LAST is pinned to 1650; numpy, scipy, matplotlib, pandas, biopython and zstandard are declared as core dependencies.
- **Default output change: evidence heatmap excludes blank/control columns.** `fillet plot --type evidence-heatmap` now leaves blank / negative-control columns out of the figure by default when the file contains blanks (they no longer feed the top-N ranking or the summary rows); pass `--include-controls` to keep them (labelled `[blank]`). See AN4 above.
- **Coverage-class rename also reaches the CLI help.** The "Tier A-D" to "Coverage class A-D" rename (see Changed) also applies to the command-line help text (for example `fillet assembly-candidates --help`), not only the GUI.

## [1.1.0] - 2026-12-01

### Highlights

- **Map privacy.** Finer online map detail is now opt-in: it is OFF by default and nothing is requested until you tick
  *Enable finer map detail* (Layers panel, or the Map page toolbar); a first-use note on the Map page explains what ticking
  it sends until you have made a choice, and the choice is remembered. Compute nodes have no internet anyway. Online map requests only ever reveal a vague area. A new Layers-panel setting, *Finest online detail (tile
  size on the ground)* (10, 20 or 50 km; default 20 km; remembered), caps the zoom of the online elevation tiles by latitude;
  past it the map keeps zooming on cached or bundled data, enlarged, makes no new request, and says so. Only the tile
  z/x/y and your IP address are sent, with the generic client string `Fillet-map/1.1`. *Site marker size* (Exact point, 5, 10,
  20 km default, 50 km; remembered) draws each sample as a translucent disc of that true ground radius, so screenshots and talks
  do not show exact locations (display only).
- **Evidence tiers T1 to T6 with new symbols.** Every taxon carries a six-level evidence tier (T1 strongest, T6 flagged
  as likely contaminant), drawn as a distinct shape and colour (gold hexagon, silver pentagon, sky blue square, purple
  diamond, grey triangle, red X) in the GUI, PDF, SVG and figures. A tier is a tally of independent lines of evidence,
  not a probability; see `docs/READING_RESULTS.md`.
- **Badge families and a Legend.** The taxonomy tree draws badges around the rim of each node in four families: evidence tier,
  your review mark, ecological context and read caveats. A Legend explains every badge.
- **One Fillet Manual.** The pop-up help windows are now a single non-modal Fillet Manual (Help > Fillet Manual, or F1) with a
  contents list, search, back and forward and links between pages. Every `?` button opens its page; the node badges, tier
  symbols and simulation-truth colours are shown as the real icons. Help windows always open fully on a visible screen, and
  long hover tips use a wrapped popup that stays inside the window and the screen.
- **Redesigned launch wizard.** `fillet wizard` (and File > New analysis) prepares a run step by step, with recommended
  answers for the few decisions that matter most, a clearer Review page, a draft list with Delete draft, and readiness checks
  that match `fillet run --check`.
- **Evidence heatmap.** `fillet plot --type evidence-heatmap` and Analysis > Quick chart > Evidence heatmap draw taxa by samples
  with each cell's tier symbol (PDF with editable text, SVG, PNG and a TSV of the numbers).
- **Tier-symbol overlay (off by default).** A toggle above the Analysis chart options draws the tier symbols on the Heatmap,
  Bubble, Bar and Damage vs Reads / Breadth charts and in their exports.
- **Whole-read LAST alignment by default** (`lastal -T 1`), so terminal damage is measured rather than clipped away;
  `--no-last-whole-read` restores local alignment. The bundled scoring matrix is `nt_adna.train`.
- **Memory and storage tweaks.** `--prewarm-last-db` reads the alignment database into the page cache while alignment starts;
  the screening database is released from the cache once screening has finished.
- **Community Analysis is hidden in this release** while it is being verified. Everything else in the Analysis tab is
  unchanged, and there is no community command.
- **Run records.** Every run writes `00_README.txt`, `00_INDEX.tsv`, `00_RUN_INFO.json` and `VERIFY.txt`, and the per-read
  result is `<sample>.FINAL_read_classifications.tsv`; see `docs/OUTPUT_STRUCTURE.md`.
- **T1 guard (default on).** A species-level taxon that would be tier 1 is capped at tier 2 when its only regional evidence is at
  genus level (`genus_only_neutral`) or when a same-family sister has at least 20 times its direct reads and a median fragment at
  least 7 nt longer. Tier only: no read assignment or classification output changes. The reason is stored in the new
  `tier_guard_reason` column (and in the `.fillet`) and shown as "capped at T2: ..." in the GUI. Keys `c6_t1_guard`,
  `c6_t1_guard_r02`, `c6_t1_guard_sister_ratio`, `c6_t1_guard_frag_diff_nt` in `[authenticity]`; wizard: Advanced page, "Tier 1 guard"; command line: `--no-t1-guard`.
  Chosen after the fact on the simulated benchmark (in-sample); on the 14 final libraries it capped 4 of 463 T1 taxa (3 false
  positives, 1 true positive). Files recorded before this release read as guard off.
  With the guard off (`--no-t1-guard`) the tiers and the read assignments are identical to the previous build. The output files are
  not byte-identical: the summary TSV and the `.fillet` gain the `tier_guard_reason` column (empty with the guard off) and the
  run parameters record the four `c6_t1_guard*` keys.

### Details

- **Fixed: one tier colour everywhere.** Tree nodes in Evidence tier mode could still be painted with the pre-1.1 tier colours
  (blue T2, amber T3 ...) when an earlier Colours dialog "OK" had saved them, so a node did not match its tier symbol. Saved
  copies of the old defaults are now dropped on load (deliberately customised colours are kept). The Analysis charts and the R
  export script, the exported Authentication plots, the Authentication tab, the Selection summary and the spider chart all take
  the same T1 to T6 colours as the symbols (`tier_symbols.py`); a test fails if another tier palette appears.
- **Changed: the spider chart's tier chip moved to the upper right.** The tier symbol, T number and n/N no longer sit in the
  middle of the chart over the spokes; they are a small chip in the upper right corner of the header, opposite the C and A numbers
  (hidden when the widget is too narrow for it). Hover and click behave as before.
- **Fixed: Colour by Damage is now the Damage spoke.** The tree used absolute pooled C to T rates (10% / 5% / 2%, red when nothing
  was measured), so a node could be orange while its spoke was full green, or red while its spoke read N/A. Nodes now take the
  spoke's own value (lower 95% bound of the terminal C to T / G to A excess over the interior background) and its five zone
  colours; damage that cannot be assessed (fewer than 20 terminal observations, UDG-treated library, no alignment strings) is
  neutral grey, and red is only an assessed excess below the lowest band. The Legend quotes the cut-offs for the open file's
  alignment mode (whole-read: green from about 5% excess, red below about 1%; local alignment: green from about 1.5%). The
  spoke label is the excess, not the raw rate (a leading `~` marks an estimate from an older file without stored counts).
- **Changed: simulation-truth colour modes are named for what they do.** Display, Color by and the Legend's Colour tree by now
  read "Simulation truth (pie per node)" and "Simulation truth (dominant outcome)" (internal keys and saved settings unchanged),
  each with a tooltip.
- **Fixed: path fields no longer select all or copy.** The Open dialog's path lines, the wizard path fields and the Settings
  paths do not select their text on keyboard focus, nothing copies on click or right-click, and Ctrl+V / Shift+Insert paste the
  clipboard (never the X selection) at the cursor, replacing only a selection you made. Context-menu Copy / Paste and Ctrl+A stay.

- **Changed: the filter presets follow the six evidence tiers.** The old "Well-supported" preset (and the Select menu's "well-supported (tiers 1-2)")
  is gone. The toolbar Presets menu, the Selection menu ("Select by evidence tier"), the Filter window ("Quick settings") and the manual share one list:
  T1 only; T1 to T2; T1 to T3; T1 to T3 with at least 10 reads; any tier with at least 10 reads; any tier with at least 100 reads (minimum direct reads).
  While the tier / read filter is active, the Top Taxa tab, the Data view and the Analyze view show a "Filter active" note (they still list every taxon; Krona is unchanged).

- **New: Mark a taxon as T6 (user contaminant), reversible.** Right-click a node: Mark as T6 (user contaminant) for the node, or for the node and the taxa
  below it as the tree is at that moment; Restore computed tier undoes it. The mark is a separate user layer kept with the other marks (per file, saved in project
  files); the computed tier is never overwritten. The tier shown becomes T6 with a violet dot and a hover line "computed T2, user-set T6"; the tier filter, badges,
  legend counts, Data view and exports use this effective tier, and the Data view, the Top-taxa CSV and the HTML report also carry the computed tier.

- **Fixed: the splash screens are dead centre on the primary monitor, found by asking the X server for the real monitors; the first windows are centred on the monitor being loaded onto.** Remote-desktop and Xinerama set-ups can show several physical monitors to Qt as ONE wide screen (for example 5760x1080 with an unused strip between two 1920x1080 panels), so every "centre on the screen" landed in the gap. The new `fillet.gui.monitors` reads the real monitors (RandR monitors, then Xinerama; Qt's own list when it already has several screens) and all window placement now uses it. The splash is sized once (38% of the primary monitor), placed once dead-centre, never resized after show, and stays up 4.5 s (`SPLASH_MS`). The terminal-log window opens in the lower-left corner of the primary monitor, clear of the splash. The GUI and
  wizard splash use the primary monitor (`FILLET_SPLASH_SCREEN=primary|cursor|largest` picks another); the
  first show of the main and wizard windows is centred on the screen the application loads onto, i.e. the screen under
  the cursor at launch (primary screen when there is no cursor or it is off every screen); a window restored from saved
  geometry moves only when it is entirely off all screens. A dialog or tool window the user moved to another monitor stays there when it is shown again;
  only a window that is entirely off every screen is pulled back.

- **Fixed (review of this release): the Map step, the launch pre-step and exports.**
  A Ctrl+C or `kill -INT -- -PGID` during the plausibility pre-step of a launch script now stops the whole run (it used to be swallowed and
  start the full pipeline). A polygon region wider than 180 degrees of longitude, or across the 180 degree line, is refused with a message (draw it in
  pieces); the region's box always covers the polygon. The shape sent to GBIF is checked against the sample sites: if simplifying it to GBIF's length
  limit would lose a site, or cannot fit, the bounding box is used for the native tier instead and the wizard says so (old FlyGuide copies without
  `--geometry` also fall back to the box, with a warning). The per-site "in the realm" check uses the same coastal buffer as the mask.
  The Analysis > Export evidence heatmap files figure and TSV use the same effective tier as the screen, including your T6 marks (the TSV keeps the computed tier in
  `tier_stored`). T6 marks are now saved under the file's content identity (file name plus the build's `created_at` stamp), so a rerun that rewrites the same path starts
  clean and the same file opened through another path keeps its marks; marks saved before are copied across once. Importing a session replaces the T6 set.
  The sample sheet next to a `.fillet` is accepted only when its library IDs match the open file. The map's online requests have a wall-clock limit (tile 20 s,
  pack 120 s), are abandoned when the map is hidden or closed, refuse redirects to http, back off per server (a missing tile is not "offline"), and a pack in use is
  not evicted from the cache. Hover tips of the Map step (dot, place, ecoregion) and of the evidence-tier strip (one tip per symbol) are no longer replaced by their long static text.

- **Changed: the Analysis charts include higher-rank taxa and use the ticked samples.** Charts now include taxa assigned at genus,
  family and higher ranks (previously leaves only, which dropped about 40% of the classified reads on one test file and gave an empty
  chart when a genus or family was selected in the tree). Selecting a higher-rank node aggregates its subtree ("Clade" reads); the new
  "Reads" option in the chart option bar switches to "Direct" (only reads assigned exactly at the taxon). Proportion, diversity and
  ordination charts switch to Direct automatically if a taxon and one of its descendants are both selected, and the figure says so.
  Charts, the CSV and the R export all use the ticked samples only, so on-screen numbers equal the export. Negative-control samples carry
  a "[blank]" badge and start unticked.
- **Fixed: Analysis metrics and exports.** The "posterior" metric (Scatter axis, CSV and R column, taxa-list label) was always 0; it is now
  `mean_posterior` (a mean over reads, not the probability that the call is correct), and the CSV also gains `brd_<sample>` columns. The
  five "Unclassified & Excluded" read-fate rows are no longer listed as taxa in the Analysis charts (use the Read Fate tab). "Export all
  charts" and the PNG, SVG, clipboard and publication exports wrote blank images and reported success when nothing was selected; they now
  write nothing and say "nothing to plot". Box and Violin charts of damage or breadth drew the same distribution in every sample; Simpson and
  Shannon of a sample with no reads are now undefined ("no reads") instead of 1.0; rarefaction curves are the analytic expected richness
  (deterministic and instant) instead of one random draw; Pie and Stacked Bar use distinct colours by default; Sample Damage keeps taxa with a
  damage score of 0.
- **Changed: damage charts and exploratory labels.** The damage y axis is "Mean per-read damage score (diluted)"; the fixed 0.05 and 0.15
  lines were removed (no fixed value separates genuine from modern DNA) and a dashed median line replaces them. Chao1 was removed from the
  alpha-diversity options (it is singleton-based and meaningless on gated read counts). Diversity, rarefaction, PCoA, PCA and
  sample-correlation charts are headed "(exploratory)" and carry "raw read counts (not rarefied, no library-size correction); not for
  statistical inference" on the figure and in the R script.

- **Added: built-in evidence heatmap.** `fillet plot --type evidence-heatmap -i RUN_OR_FILES -o PREFIX` draws a
  taxa x samples heatmap from `.fillet` files (or a folder holding them; every sample is a column): one number per cell
  (reads assigned directly to the taxon, or with `--cells cumulative` the reads including descendants), coloured in
  read-count bins, with the stored evidence tier of that taxon in that sample as a symbol in the cell corner
  (`tier_symbols`, the same shapes and colours as the tree), a bacteria / archaea / viruses summary row computed from the
  exact count of assigned reads, and a key of the tiers, the RELIC spokes and the colours. Options: `--top-n`, `--rank`,
  `--min-reads`, `--tier-filter 1,2,3` (taxa reaching those tiers; symbols only for them), `--taxa`, `--samples`,
  `--title`, `--width`, `--height`, `--dpi`. It writes `PREFIX.pdf` (editable text, Type 42), `PREFIX.svg` (live text),
  `PREFIX.png` and `PREFIX.tsv` (the numbers behind the figure). In the GUI: Analysis > Quick chart > Evidence heatmap
  (the Heatmap chart with numbers and tier symbols on) and Analysis > Export evidence heatmap files. New module
  `fillet.evidence_heatmap`; the new options `--tier-filter` and `--cells` are the only parser change (baselines regenerated).
- **Added: tier-symbol overlay on the Analyze charts.** A toggle bar above the chart options (default OFF) draws
  the evidence-tier symbol on the Heatmap and Bubble Plot (per taxon and sample), the Bar Chart and Damage vs Reads / Breadth
  (per taxon), with options for symbol size, colour intensity (opacity), outline and which tiers to show. Settings are kept
  under `analysis/tier_overlay/{enabled,size,intensity,outline,tiers}`; a missing key means the default, so older settings
  files behave as before. Exports (PNG/SVG/PDF/clipboard) carry the overlay. New module `fillet.tier_overlay`.
- **Changed: the Coverage tab text** no longer says breadth is "covered at 50 bp resolution": breadth is the fraction of the
  primary reference's bases covered by at least one read (base level); 50 bp is only the window used for the windows
  metrics.
- **Changed: the alignment-database memory / network notes (`LAST_DB_MEMORY`, `LAST_DB_NETWORK_COLD`) are now information,
  not warnings,** so `fillet run --check --strict` is unaffected by them.

- **Changed: launch wizard fixes after two independent reviews.** "Discard draft" is now "Delete draft": it deletes the
  draft folder for good (after a confirmation that says it cannot be undone; never a draft an open window uses). The
  Welcome tool list says what happens when each tool is missing and looks where the pipeline looks (and no longer blocks
  the window); disabled buttons are visibly dimmed; the step list and validation list scroll instead of being squashed;
  "Fillet <version> - Launch wizard" appears under the logo and on the splash; the minimum window size is 960x640.

- **Added: memory and storage tweaks for the alignment database (no result changes).** (1) The Kraken screening database is
  released from the page cache (`posix_fadvise(..., POSIX_FADV_DONTNEED)` on `database.kdb`, `database.idx`, `database.kdb.counts`,
  `taxDB`, or the Kraken2 `hash.k2d` / `opts.k2d` / `taxo.k2d`) once screening has finished: after the last library of a
  `fillet batch` (all libraries are screened first) and after the screening stage of a single-sample `fillet metagenome`. One log
  line reports the resident size before and after when `fincore` is installed. It is a no-op without error on other systems or
  file systems and never fails a run. Opt out with `--keep-kraken-cached` or `[runtime] release_kraken_cache = false`.
  (2) Added `--prewarm-last-db {auto,on,off}` (config `[runtime] prewarm_last_db`, default `off`) to `batch` and `metagenome`: a
  background thread reads the LAST database sequentially in 64 MiB reads while alignment starts, logging progress every minute;
  `auto` runs only when the database folder is on a network file system (nfs, nfs4, cifs, lustre, gpfs, beegfs; from
  `/proc/mounts`) and less than about 90% of it is resident. It never raises and is stopped when alignment ends.
  (3) `fillet run --check` and the wizard Review page note (information only; never a warning or an error) when an existing alignment database is larger than the
  memory available for caching (MemAvailable minus a safety margin) or sits on network storage with a cold cache (new codes
  `LAST_DB_MEMORY`, `LAST_DB_NETWORK_COLD`). (4) The preprocessing summary line now reads "unmerged mates kept (2 per pair)":
  the number always counted mates (two records per pair), not pairs.
  The only command-line parser changes are the four new options (`--keep-kraken-cached` and `--prewarm-last-db` on `batch` and
  `metagenome`); the wizard option catalogue, schema, `docs/OPTIONS_REFERENCE.md` and the parser and guard baselines were
  regenerated for them. The new `[runtime]` section changes the shipped `default_config.toml` fingerprint, so a profile saved
  earlier shows the one-time "installed default settings differ" warning.


- **Release: version 1.1.0; the built-in palaeo plausibility database ships with the repository and wheel.**
  `src/fillet/data/palaeo_db/builtin_palaeo.sqlite` (about 65 MB, 147,796 records) is now tracked in git and packaged, together
  with `fillet_manifest.json` (`data/palaeo_db/*.json` added to the package data). A missing file is no longer silent: a WARNING
  is logged once per run, and `00_README.txt`, `00_RUN_INFO.json` ("palaeo_db") and `VERIFY.txt` state that palaeo plausibility
  is unavailable for samples older than 500 years and how to obtain the file.
- **Run records name the exact code.** `00_RUN_INFO.json` / `00_README.txt` record the git commit (read from `.git` or
  `git rev-parse`) when running from a checkout; an install without git records `release 1.1.0`, or the commit in
  `src/fillet/_build_info.json` when the release procedure wrote it with `python tools/write_build_info.py`.

- **Changed: stacking warning and the Coverage display value; display / tier only.** (1) A stacking warning
  (`stacked_locus_warning` / `high_ses_warning`) still makes the Coverage line unmet (never T1), but for a taxon ranked ABOVE
  species (genus .. domain, clade, tribe, a pooled unranked node with no resolved rank) it no longer excludes T2: such a taxon can be
  T2 when that is its only unmet line and its displayed Coverage is still >= `c6_t2_min_coverage` (0.25). Species rank and below
  (species, subspecies, strain, isolate, varietas, forma; an unranked node resolved to species) stay strict: T3 at best.
  (2) When the warning fires the displayed Coverage value is multiplied by 0.70 - 0.40 x severity (severity from the stack excess
  score, 1 with fewer than 3 windows per reference); C follows. New Zealand Lactiplantibacillus: Coverage 0.94 -> 0.65, C 0.97 -> 0.86.
  (3) A depth-evenness term lowers the displayed Coverage of any taxon with uneven depth over its covered bins
  (`gini_occupied` above 0.45, down to x0.80 at 0.85; evenly covered taxa are not touched). New Zealand Anomalopteryx didiformis:
  0.92 -> 0.82. (4) New optional `c6_stack_ses_above_species` (default 0 = off): a higher SES bar for the warning above species rank.
  New `[authenticity]` keys: `c6_stack_cov_penalty`, `c6_stack_cov_factor_max`, `c6_stack_cov_factor_min`, `c6_stack_sev_ses_lo`,
  `c6_stack_sev_ses_span`, `c6_stack_sev_low_windows`, `c6_stack_above_species_t2`, `c6_stack_ses_above_species`, `c6_even_penalty`,
  `c6_even_gini_lo`, `c6_even_gini_hi`, `c6_even_factor_min` (the three `*_penalty` / `*_t2` switches turn each part off; all
  recorded with the run, and a file recorded before they existed is shown without them). (5) Taxa ranked below species in NCBI
  (serotype, serogroup, biotype, pathogroup, pathovar, genotype, morph, forma specialis, subvariety) count as species level for
  this rule; `species group`, `species subgroup` and `subgenus` count as above species. Over the 12 final simulated libraries
  (1,023 taxa): T1 361, T2 190, T3 467, T4 5; 117 warned, above-species, near-correct taxa are in T2 rather than T3, no unwarned
  taxon is affected, and no false positive is in T2 (0 of 190; T3 3 of 467). Classification (assignments, posteriors, calls,
  flags) is byte-identical; the flag rule in `relic_lca` is unchanged. Updated: tier reason / legend / explainers / manual,
  `C6_TIER_PRECISION_PHRASE`, tests (including a golden fixture of the previous tier behaviour).
- **Fixed: the Coverage tab follows the opened file's recorded authenticity settings.** Its "Coverage spoke" value used the code
  defaults, so for a file written before the stacking / evenness adjustments existed it could disagree with the spider chart.
  It now uses the same per-file context as the spider chart and the Authentication tab.
- **Changed: the annotation pre-fetch is off by default.** `[annotations] prefetch` now defaults to `"false"`, so a run never
  contacts NCBI unless you opt in (`"auto"` or `"true"`); `fillet fetch-annotations` and the Fetch annotations button still
  work, and `FILLET_NO_ANNOT_PREFETCH=1` disables the automatic step regardless of the setting. In batch runs the `<file>.guicache`
  sidecar now moves into `Libraries/` together with its `.fillet` file (it used to be left behind in the run directory).

- **Added: warning when a blank / negative control resolves as ancient.** If a library that is a blank / negative
  control (sample-sheet or batch-metadata role in the same vocabulary the Blank ctrl spoke uses) has its damage-mode
  decision resolve to `ancient` (by the probe or otherwise), Fillet now says: "Control library <name> resolved as ANCIENT
  (probe mean X over N reads): possible carry-over / cross-contamination from ancient libraries". Shown in the verbose log,
  `00_RUN_INFO.json` (`antiquity.control_resolved_ancient: true` plus `control_warnings`), `00_README.txt` and the Parameters
  tab "Damage mode decision" section. Warning only: controls stay on `damage_mode = auto` and no classification result changes
  (tested byte for byte). The antiquity record gains an `is_control` field.
- **Added: the per-library ancient/modern decision is recorded, and a library's damage mode can be set in the batch
  metadata.** (1) For every library the classifier now stores the damage mode it resolved (`ancient` or `modern`), how it was
  decided (`forced:ancient`, `forced:modern`, `udg:full`, `probe`, `whole-sample`, `first-pass`, or a below-threshold result),
  the probe mean with the number of computable reads and reads scanned, and the threshold. It is written to the `.fillet`
  (`meta.antiquity_json` and `pipeline_params` rows `antiquity.<sample>.<field>`), `00_RUN_INFO.json` (block `antiquity`),
  `00_README.txt` and the verbose log, and shown in the Parameters tab. When no read has a computable damage score the stored
  mean is empty. This is output only: classification results are unchanged (checked byte for byte against the previous
  classifier). New module `antiquity_record.py`; new `ViewerDB.antiquity_decisions()`. (2) New optional batch-metadata column
  `damage_mode` (`auto`, `ancient` or `modern`): it sets the mode for that library only, overriding the run-wide
  `--damage-mode`; blank keeps the run-wide setting, so existing sheets behave as before, and an unknown value is an error.
  `sample_age_type` remains descriptive only. Updated: manual 9.8, the `run.damage_mode` explainer, the metadata template.

- **Changed (docs/wording only): observed tier precision restated from the final gated outputs of twelve simulated
  libraries; "no false positive in T1/T2" retracted.** Twelve libraries (1,023 taxa): T1 361 taxa (35.3% of taxa, 50.5% of direct
  reads; 1 false positive), T2 190 (0), T3 467 (3 false positives), T4 5 (0). The nine earlier libraries, used to calibrate the
  tier thresholds (in-sample): T1 235 (0 false positives), T2 147 (0), T3 308 (1), T4 4. New Zealand and East Africa were not used
  for any tuning (out-of-sample): T1 1 of 88 false positive. The T1 false positive is East Africa Elephas maximus (reads of
  Loxodonta africana, a sister species; 121 of 143 direct reads false; every assessable line met), which no tier can catch; the T3
  ones are NZ Emeus and Emeus crassus (reads of the little bush moa) and Patagonia Camelidae sp. PDM-2021. Earlier figures that
  came from an offline proxy ignoring the stacking warning were withdrawn. `authenticity_spokes.C6_T1_SHARE_PHRASE` reads "about a
  third of the taxa (35.3%; 50.5% of direct reads) across the twelve simulated libraries"; `C6_TIER_PRECISION_PHRASE` (counts only)
  feeds the tier explainer limits. Updated: manual, getting started, design, default_config comment, the "Select well-supported"
  tooltip. T1 stays "strongly supported", not a guarantee; T3-T5 are not an FP-free guarantee either.

- **Changed: the Authentication tab is three columns with two plot choosers; the damage plot's x axis is a selectable coverage
  measure.** (1) The tab is one row: the text metrics on the left and two plots; the lower strip of profile plots and the
  split between a top and a bottom half are gone. A drop-down above each plot (Left plot, Right plot) picks any plot, grouped as
  Classification, Damage, Spokes and Profiles (posterior vs reads, terminal C to T vs coverage, C vs A, Damage vs Coverage,
  Posterior vs Robustness, Reads vs Identity, Blank vs Damage, the spoke heat strip, mini radars and the three kingdom profiles);
  the choice is remembered. Each plot has its own `?` help, settings and PNG/PDF/SVG export, and the header Export menu writes both.
  "More plots..." opens the old scrolling gallery. The Colour control moved into the header row; the view row appears only for the
  many-taxa modes; the header compacts (shorter labels, a Size menu) and wraps at narrow widths. The dividers (text column, between
  the plots) are visible 7 px bars with grip dots and are remembered. (2) The x axis of the terminal-C-to-T plots follows a new
  X axis choice: Coverage spoke (default, the value the spider chart shows), Breadth (bases at least 1x), Bin evenness (coarse),
  Observed / expected breadth, or Mean depth (log). Corner captions name the plotted measure ("weak coverage", "low breadth", ...)
  instead of asserting poor coverage, and a one-line note under the plot states the measure. When a file lacks the chosen measure
  the plot falls back to breadth and says so. Tooltips and the new explainer `authtab.coverage_measures` describe what each measure
  can and cannot show (a large genome at a modest read count has a small breadth by arithmetic). Spoke formulas and tiers are
  unchanged. (3) One tooltip owner per plot: hovering a dot shows that taxon's numbers and the plot-level help appears only over empty
  areas or behind the `?` icon (before, the plot-wide tooltip replaced the dot tooltip). (4) Dot size: header `Dots - +` and a Fixed
  toggle, plus Dot size and Size by in each plot's menu (2 to 40 pt, remembered, applied to exports). (5) A node without a per-sample
  table is drawn as one point instead of an empty area; gallery cards follow the strip height; the matplotlib "non-positive xlim on a
  log-scaled axis" warning on each refresh no longer occurs. Tests added.

- **Changed: the large alignment window no longer blocks on big references.** On a 3.4 Mb bacterial reference opened from
  a network drive the window took long to open and then stopped responding when zoomed in. Profiling showed that the slow work
  (a `blastdbcmd` reference lookup, payload point queries into the multi-GB file, the gene-track query, the window query and
  lane packing) ran on the GUI thread inside the paint and view-change handlers. Now: (1) every such step runs in a worker
  (`gui/alignment_workers.JobWorker`) stamped with a generation token; results of superseded jobs are dropped and the jobs
  poll a `cancelled()` predicate; (2) a zoom or drag only updates the view; the reads of the new view are loaded once it has been
  quiet for 80 ms, packed once per window bucket and kept in a small cache (panning back is instant), and the previous frame
  stays on screen with a thin "updating" line; (3) a paint draws at most 3,000 read boxes (an even subset, with the on-canvas
  note "showing N of M reads at this zoom; zoom in"), a very big window is loaded as a one-in-k sample instead of being cut off,
  and a paint or a hover never decodes a read, fetches reference letters or queries the file; letters are decoded in the
  background for the 600 reads nearest the centre; failed reference fetches are remembered for 30 s (they were retried on every
  paint before); (4) the opening probe, the reference list and the provider itself are built off the GUI thread, the bottom bar
  names the step (Opening, Indexing taxon, Loading reads, Resolving strands, Decoding reads, Fetching reference letters) with a
  Cancel button, and when the file has a precomputed coverage cache the best reference and its depth profile are shown while
  the reads are still being indexed. Tests cover the asynchronous path.

- **Added: reference annotations are pre-fetched for the viewer; new `annotations` cache and `fillet fetch-annotations`.**
  (1) New library `annotations_fetch.py`: derives the reference accessions the viewer shows (taxa with at least 10 direct reads;
  Assembly/Coverage cache or bounded indexed queries), then looks up the annotation cache (`~/.cache/fillet/annotations`,
  `<accession.version>.gb`), configured local GenBank directories/GBFF files, and finally NCBI `efetch` (`gbwithparts`) in
  batches with at most 3 requests per second (10 with an API key from the environment), retry/back-off, atomic resumable
  writes, integrity checks and soft failure (offline or failing network gives a summary, never an error); references longer
  than `[annotations] max_record_bp` (2 Mb) are skipped. (2) New cache `annotations` in the GUI-cache registry (tables
  `gui_annotations`, `gui_annotation_records`) with compact gene/CDS/rRNA/tRNA/misc_RNA/D-loop/misc_feature rows parsed from
  the cached records; the alignment window's gene track uses it automatically and falls back to the GenBank cache and the
  manual *Fetch annotations* button. (3) `[annotations] prefetch = auto|true|false` (default `auto`, `max_records`, `per_taxon`,
  `max_seconds`, `local_dirs`): a post step after the `.fillet` is written, guarded so it never fails a run and never changes
  a result (only the cache directory and the `.guicache` sidecar are written); `fillet fetch-annotations FILE [--taxa
  top:N|all-shown|FILE.txt] [--cache DIR] [--offline] [--max-records N] [--dry-run] [--api-key-env VAR]` does the same for
  existing files. (4) The Coverage tab lists per-gene reads, breadth and mean depth in the reference label's tooltip when
  annotations exist. Code: `annotations_fetch.py`, `gui_cache.py`, `viewer_sqlite.py`, `alnview/provider.py`,
  `gui/coverage_panel.py`, `cli.py`. Tests added.

- **Added: precomputed Damage and Coverage caches, one shared pass in `fillet add-gui-cache`.** (1) New display-only
  tables written inside the `.fillet` at export (`[export] gui_cache_damage`, `gui_cache_coverage`, both default true, from
  the hits the export already decodes): `gui_damage_taxon` (per sample x taxon: C->T and G->A counts and reference-C/G
  observation counts at 5'/3' positions 1-25, read totals, a fragment-length histogram for 25-90 bp) and `gui_cov_ref` +
  `gui_cov_taxon` (per sample x taxon x reference: read counts, reference length, the 1,000-bin depth array the coverage score
  uses, and every read interval packed). Counts are additive over reads, so the Damage tab sums them over a node's descendants
  (leaf, internal, merged multi-node) and shows the exact all-read curves, fragment-length plot and pooled terminal rates
  without decoding reads; the caption reads "all N reads (precomputed)" instead of "<=400-read preview", and the button
  becomes *Recompute from reads* (live recomputation for verification). The Coverage tab's default view of a freshly selected
  node uses all reads: the coverage score is bit-identical to the live computation over the same reads, the per-reference
  depth profile is computed over every read, and the read bars are an evenly spaced sample of at most 2,000; choosing a cap or
  *Load entire node* in the bar still reads the reads live. (2) `fillet add-gui-cache FILE [--only assembly|topn|damage|coverage]`
  now produces every missing payload-fed cache (assembly, damage, coverage) in ONE sequential rowid-ordered pass that decodes
  each payload once (topn stays index-only); a valid in-file cache is not rebuilt; `--check` compares damage/coverage rows with
  an independent live recomputation. Missing, stale, partial, newer-format or corrupt caches, virtual nodes and other
  parameters silently use the live path. Classification columns, summaries and gates are identical with the hooks on or off
  (tested). Measured cost: about 300 s CPU per million read rows (slice benchmark), I/O bound on NFS (about 5 to 12 minutes
  for a 10 GB file), about 1 to 2 MB per 10,000 reads. Code: `gui_cache.py`, `viewer_sqlite.py`, `gui/damage_panel.py`,
  `gui/coverage_panel.py`. Tests added.

- **Added: Authentication tab touch-ups, multi-taxon view, profile plots and the authenticity overview PDF.**
  (1) The two bottom plots are resizable (H+/H-/W+/W-/Fit, remembered in QSettings `auth/*`; they scroll when larger than
  the panel), drawn on a constrained-layout figure with the legend outside the axes and fitted titles/labels, in the app
  theme (Solarized Dark, Light Classic, ...): no overlapping or clipped text at any size (`auth_plots.find_overlaps` is the
  test). A single sample no longer repeats its name beside the dot. (2) New *Show* selector: Selected node | Top N by reads
  (10/25/50/100/custom) | Top N in a clade | Entire kingdom | Selected nodes, with rank filter, min reads, colour (zone / tier /
  kingdom), labels for the K largest taxa only (collision-free; the rest on hover with C, A and tier), optional hexbin / smoothed
  density, and `taxonSelected(taxid)` on click (selects the taxon in the tree). (3) A scrolling strip of profile plot cards:
  per-kingdom profile plots, C vs A, Damage vs Coverage, Posterior vs Robustness, Reads vs Identity, Blank vs Damage, a spoke
  heat strip and mini radars; per-card settings and PNG/PDF/SVG export (white by default). All numbers come from
  `authenticity_spokes.metrics_to_values` / `ca_scores` and `posterior_zones` (nothing recomputed). (4) `<prefix>_auth_overview.pdf`
  is written at the end of every run (config `[export] auth_overview_pdf = true`): all taxa on kingdom-organised posterior /
  damage / C-A scatter plots coloured by tier, a subset labelled, a legend page; editable vector (Type 42, no raster, white).
  Post hoc: `fillet auth-overview FILE.fillet [--out X.pdf]`; GUI: Export menu of the tab. Output only: it reads the finished
  `.fillet` file and classification outputs are unchanged. New explainers `authtab.plots` and `export.auth_overview`. Code:
  `auth_plots.py`, `gui/auth_plot_cards.py`, `gui/auth_panel.py`. Tests added.

- **Added: large alignment window, round 2 : strands and letters out of the box, annotations, Geneious-style options,
  scroll bar and hover.** (1) Old files do not store `query_strand`, so the window looks each read's strand up in the real
  reference with `blastdbcmd`. The NT BLAST database is now found automatically (new `alnview/refdb.py`): the remembered
  `alignment/blastdb` QSettings choice, then `$FILLET_NT_BLASTDB`, then the database recorded in the file's `pipeline_params`
  (`classify/blast_db_dir`), then the standard snapshot location. A *Reference database...* button and Annotations-menu entry
  choose another one; the status bar/banner says "Resolving strands via <db> ..." or "No reference DB configured: click to
  set" (or the exact `blastdbcmd` failure) instead of a bare "strand unresolved". Lookups run in a worker for the visible reads
  only, are clustered into <=30 kb ranges (one `blastdbcmd -entry ACC -range a-b` call each, <=8 per pass, 20 s timeout), are
  written to the sidecar once, and are throttled for 30 s after a failure. Files that store the strand need no lookup.
  (2) *Fetch annotations* downloads the GenBank record via NCBI efetch (or FlyGuide `extract_barcode_loci.py`) only after a click
  that shows the URL and a size estimate; cached under `~/.cache/fillet/annotations`; never automatic; failures are reported.
  (3) View options: display mode (dots / letters / differences only), base colour schemes (standard, Clustal-like,
  colour-blind-safe, monochrome), mismatch highlight styles, shading by identity, read order (start / identity / posterior /
  strand / damage), row height, font size, kb/bp ruler, show/hide tracks, consensus letters or sequence-logo row; all remembered
  in QSettings (`alignment/*`) and applied to PNG/SVG exports. (4) A horizontal scroll bar bound to the view range; the read
  under the cursor is outlined with its row tinted and a tooltip (id, identity, strand); optional crosshair column.
  (5) The read popup wraps long lines (word wrap, width cap), selectable text, and Copy reason / alignment buttons.
  `alignment_window.LARGE_VIEW_LABEL = "Large view alignment"` is the label for the bottom-panel button. Tests added.

- **Added: precomputed GUI caches + `fillet add-gui-cache`; fixed the bottom-panel query plan.** (1) `ViewerDB.reads()`
  (Alignment, Coverage, Damage) passed the selected samples as `sample_id IN (...)`, which made SQLite walk the whole
  `read_assignment` table on a one-sample file (a 10 GB file: the panels never finished). The sample column is now
  `+sample_id` (and the clause is dropped when every sample is selected), so the taxon index is used; same result set.
  (2) New display-only tables stored inside the `.fillet` at export (`[export] gui_cache_assembly`, `gui_cache_topn`, both
  default true): `assembly_candidates` (per sample x taxon x reference: reads, reference length, bases at >=1x/>=3x, breadth,
  mean depth, longest gap, readiness grade, competing flag) and `gui_topn_reads` (top-500 read rowids per sample x taxon),
  registered in `gui_cache_meta`. Built from the in-memory hits in the same transaction; classification columns, summaries and
  gates are identical with the hooks on or off (tested). (3) `fillet add-gui-cache FILE [--only assembly|topn] [--force]
  [--sample] [--threads] [--nice] [--limit-reads] [--dry-run] [--inplace] [--out] [--check]` builds the same tables for existing
  files into a `<file>.guicache` sidecar (the original is never rewritten; atomic install; refuses while another writer has the
  file open) which the GUI and `fillet assembly-candidates` ATTACH read-only; stale, partial or newer-format caches are ignored.
  (4) The Assembly tab uses the cache when present (instant); otherwise it streams rows (all taxa at once, then each taxon's
  reference and grade, largest first), shows progress, supports Refresh/cancel, and shows a banner with a *Build cache (sidecar)*
  button. The reference accession tie rule is now deterministic (most reads, ties to the smallest accession). Tests added.

- **Calibrated defaults for whole-read LAST alignment: above-genus outside-best-hit floor margin 0.0 and the high-rank composite
  authenticity gate 0.60 (with lca-above fraction 0.25); see manual section 8.16.** `[assignment]
  outside_best_hit_floor_above_genus_min_score_margin = 0.0` raises a call above genus to the LCA with every tied-or-better best
  hit that lies outside it (species and genus calls keep the 5.0 margin; -1 uses the shared margin for every rank), and
  `[summary] min_composite_authenticity_v2_high_rank = 0.60` with `composite_high_rank_min_lca_above_fraction = 0.25` holds
  internal rows above order rank that mostly collect plurality calls to a 0.60 v2 bar (0.0 = off). Measured on the four simulated
  validation regions: FP_moderate Patagonia 2,986 -> 347, WEurope 888 -> 355, exact-species calls unchanged, correct-or-near
  reads +2,595 / +487 / +109 / +59, mean TAS-FN within 0.008 (some correct high-level rows, e.g. Glires, are held to the stricter
  bar and their reads move up one rank). `placeholder_lift` is "off". `00_RUN_INFO.json` records the effective values under
  `config_non_default._effective_calibration` (`runinfo.effective_calibration_block()` also reads the key of earlier builds).
  Tests: `tests/test_calibrated_defaults.py`, `test_targeted_gate_clauses`, `test_outside_floor_above_genus_margin`.

- **Added: in-app explainers and the large alignment window are wired into the GUI.** Round `?` buttons / labels / F1 tips
  on the toolbar filters, Taxon details, legend, display options, run dialog, Top Taxa, Assembly, Read fate, Plausibility audit,
  Damage, Coverage and Alignment panels open plain-language pages (`explainers.py`, `explainers_content_*.py`); Help > Explainer
  index lists them. `docs/EXPLAINERS_GENERATED.md` is generated from the registry: regenerate it with
  `python -m fillet.explainers --write docs/EXPLAINERS_GENERATED.md` whenever tier wording or page text changes (a test fails
  when it is stale; add this to the release checklist). The inspector header has a Large view button and the tree / list
  context menus an "Open large alignment window" action (several windows allowed; files over ~1 GB ask before building the
  alignment index; "Show in coverage plot" outlines the view on the Coverage tab; "Jump to ledger row" opens the read ledger).
  Fixed: the Min. support filter now applies the same levels in the list view as in the tree (Moderate, 3 reads and 10 reads
  used to show everything there); the tree's floating toolbar, details section labels and the alignment table's green/blue
  read text are legible on light themes.

- **Changed: Community Analysis tab detached for v1.** The tab is hidden (module flag `COMMUNITY_ANALYSIS_ENABLED = False`
  in `gui/analysis_panel.py`; developers can set env `FILLET_ENABLE_COMMUNITY=1`) because an audit found the taxon-table
  builder and default filters give wrong results on real data. No code was removed (`community_engine.py`,
  `community_panel.py` and their tests are intact); it will be verified and re-enabled in a later release. There is no
  community CLI subcommand. Hiding it also removes the eager per-load recomputation. Tests added.

- **Changed: every exported figure now defaults to a WHITE page with dark text, lines, ticks and legends;
  a dark (navy) export stays available as an explicit option.** New `fillet.export_theme` module: setting `export/theme`
  (`light` default | `dark`; GUI "Export: Light/Dark" combo in the chart and community export bars, a checkbox in the
  main Export menu, an "Export theme" row in Pub Export) and CLI flag `--export-theme {light,dark}` on `fillet plot` and
  `fillet classify` (damage-plots PDF). Covered: analysis-panel PNG/SVG/clipboard/export-all/Pub Export, community plots,
  damage panel PNG/SVG, tree/coverage/Krona PNG and SVG (SVGs now carry a background rectangle), benchmark dashboard,
  damage-plots PDF/PNG, HTML report. Tier-coloured labels keep their hue but are darkened to WCAG 4.5:1 on white.
  Also: the analysis canvas no longer writes the dark style into the global matplotlib rcParams (it leaked into later PDFs),
  heatmap/correlation in-cell values pick black or white from the cell colour, the heatmap tier strip is no longer
  upside down relative to the rows, and the GUI (chart canvas, spider widget, label colours) follows Light themes.

- **Fixed: damage measures reported accurately under `-T 1` everywhere (display, summary and export labelling; no
  threshold, gate or classification change).** (1) A `.fillet` that does not record `last_whole_read` is read as local alignment
  (`-T 0`) by the spoke context (it was assumed whole-read, which judged damaged `-T 0` libraries "not damaged" and dropped
  Damage from A). (2) A file without stored terminal counts / interior background no longer labels divergent taxa "damaged"
  from the default background: the damage state is "inconclusive" (regenerate to supply counts). (3) The details pane's "Max
  damage" row (largest single-read score among ~1% of reads, noise growing with depth, wrong tooltip) is replaced by
  significance-gated pooled "Peak C→T 5' (%)" / "Peak G→A 3' (%)" with a 95% lower bound. (4) "Mean damage" and Authentication
  tooltips corrected (the ">0.1 = genuine aDNA" rule was false for bacteria in damaged libraries; it is the diluted per-read score,
  not the Damage spoke) and percent units are used in the pane, selection summary, status bar, auth panel and plots. (5)
  Merged nodes: the mean damage score is a hard-read-weighted pool like the terminal rates (it was a maximum). (6) Position 1 is
  no longer used for the Authentication scatter (live override), the tree damage colour, the Damage-panel `terminus_ready` value
  (now the pooled 5-position rate, skipped below 20 observations) or the damage-plot header (now "C→T (pooled pos. 1-5)"); under
  `-T 0` position 1 is 0 and under `-T 1` it is ~1.5x the pooled rate. `compute_damage_pattern` additionally returns
  `ct_5p_n` / `ga_3p_n`. (7) `fillet_damage.csv` (11 columns kept): `damage` documented as the diluted mean per-read score;
  `significance` is now a Z-like score of the terminal excess over the interior background (empty without stored counts),
  `rho_Ac` is empty (not computed), `MAP_valid` is true only when the significance-gated damage peak is non-zero (it was true
  for every row). Readers must accept empty `significance` / `rho_Ac`. (8) `damage_tier1/2` marked legacy; manual notes that the
  `auto` damage-mode margin is thin for bacteria-heavy damaged libraries. Tests updated and added.
- **Changed: evidence tier scheme `c6` is the new default (display and output selection only).** Tiers now run T1
  (strongest evidence of being ancient) to T5, and **flagged (user contaminant, blank fraction > 0.5, high blank rate ratio) is
  tier 6 instead of tier 0**. The evidence lines mirror the RELIC spokes: Damage, Coverage (a stacking warning now makes the
  Coverage line unmet; the separate stacking line is gone), Posterior, Reads, Blank ctrl (only with a blank control),
  Robustness (new), Identity (new; species rank only) and Ecological plausibility (new; assessable only when a plausibility
  result exists; the pollen/fossil/regional support bonus stays on this line), using the spokes' own quantities. T1 is much
  stricter: every assessable line met and at least 5 assessable (`c6_min_lines_for_t1`); T2 at most one unmet and at least
  three met **and the only tolerated unmet line is a moderate Coverage shortfall** (Coverage value >= `c6_t2_min_coverage`
  = 0.25, no stacking warning); any other unmet line or a deeper coverage shortfall gives T3 ("T2: very likely present, some lack
  of coverage"); T3 at most two unmet and at least two met; T4 at least one met; T5 none. The c5
  damage caps are unchanged. New `[authenticity]` keys `c6_min_lines_for_t1 = 5`, `c6_min_robustness = 0.70` (was 0.60
  in the first cut), `c6_min_identity = 0.70` (chosen from the simulated benchmark outputs; the c5 thresholds are shared).
  Measured on the simulated benchmark: T1 holds a minority to about half of the taxa in damaged libraries (the old text claimed
  60-70%), none in undamaged/UDG libraries; no false-positive taxon reached T1 or T2 even before the composite gate
  (92 true positives in T1 of 760 pre-gate taxa; the shipped tier text no longer quotes a percentage). `tier_scheme
  = "c5"` (T0-T5) and `"legacy"` stay selectable; files record their scheme and old files keep tier 0 for flagged (the charts
  draw it as T6, `tier_rank` still ranks it worst). Updated: spoke popups/hover, glossary, RELIC overview text, tree/auth
  panel/analysis charts/legend/colours dialog, Min. support and selection tooltips, damage-plot selection (tier 6 never
  plotted), plausibility review, manual 9.3, getting started, design.
- **Changed: GUI/text wording for the c5 evidence tier and a wording sweep.** The evidence-tier surfaces (spider T badge
  "n/N" and tooltip, spoke popup, glossary, tree hover and legend, Authentication panel, Details row, Top Taxa "T" column,
  analysis charts, manual 9.3, getting started, design) now describe the file's own scheme: `c5` (provisional; counts the
  lines assessable for the taxon, with the damage gate) or `legacy` (seven lines, "n/7"), quoting the thresholds recorded in
  the run parameters (code defaults for older files). Retired wording removed ("Authentication tier", "T1 Excellent ...",
  "Authentic"/"Modern/contaminant?" zone labels). One glyph per tier everywhere. The RELIC overview window gets the file's
  scheme. The assembly grades A-D are now called "Assembly readiness" (they are not the evidence tier). Min. support tooltip
  says plainly that the default (Confident) hides lower-confidence taxa and lists the levels from the live thresholds. The
  "Well-supported" menu entries describe what they really do. Run dialog: RELIC-LCA defaults read from the shipped config,
  tooltips for every setting, "Aligner && Screening" tab label fixed. Taxon-details tooltips completed. Raw code identifiers
  removed from Plausibility Audit and Read Fate tooltips.
- **Added: `query_strand` in the per-hit payload.** `RelicLCAClassifier._hit_details` now also writes the read's own
  alignment strand (`"+"`, `"-"`, or `""` for non-LAST hits) beside `sstrand` (needed by the alignment viewer). Additive key;
  no classification output changes.

- **Changed: output structure (see `docs/OUTPUT_STRUCTURE.md`).** (1) The per-read result file is now
  `<sample>.FINAL_read_classifications.tsv` with ALL-CAPS `FINAL_TAXID/FINAL_NAME/FINAL_RANK` (raw columns unchanged); the
  old `<sample>.final_classifications.tsv` is kept for one release as a real copy with the OLD lower-case header
  (`--no-legacy-final-classifications` skips it); `io.final_classifications_path()` resolves new-then-old; the read ledger
  uses it. (2) `<sample>.read2tax.tsv` / `<sample>.lineage_counts.tsv` (and the batch-root `fillet_read2tax.tsv` /
  `fillet_lineage_counts.tsv`) now hold the FINAL gated, rolled-up calls, not the raw assignment (same columns). MetaMerge
  tables are byte-identical to before. (3) `00_README.txt`, `00_INDEX.tsv`, `00_RUN_INFO.json`, `COMMAND.txt`,
  `VERIFY.txt` written at run start and end, a per-sample `<sample>.README.txt`, and `fillet make-readme <run_dir>` for
  finished/classify-only runs. (4) Damage-plot PNG pages and `<sample>.viewer.json` are now opt-in
  (`--damage-plot-pages`, `--viewer-json`); `--benchmark-subfolder` is reserved (no-op). `RunData/`, `shared_last_db/` and
  `simulation_*` locations unchanged.
- **Added: RELIC overview window; reworded evidence framing.** Clicking the word RELIC in the spider-chart header
  (faint dotted underline, pointing hand and tooltip on hover) opens a plain-language overview window for readers with no
  background (`relic_overview.py`, `gui/relic_overview_window.py`): the seven spokes (each linking to its popup), C and A, the
  ring and the eco badge; the whole RELIC-LCA pipeline step by step with a flow diagram, describing the shipped defaults;
  the evidence tiers (single function `tier_explanation_text(scheme)`, swappable for a recalibrated scheme); and guidance on
  reading the evidence together. Four glossary entries added (LAST, hit, regional prior, roll-up). The earlier negative
  wording about green scores is replaced everywhere by the positive framing "each measure is one line of evidence; together they
  build a case for the call; read them together", still stating that a single spoke or score does not by itself establish that
  a taxon is present or ancient. Display only; no formula, gate or default changed.

- **Fixed/changed: read-fate ledger (`read_ledger.py`, `read_fate.py`).** (1) Retroactive rebuild no
  longer labels every dropped read `adapter_remnant`: the adapter-vs-dedup split is derived from the
  sequences (`trimmed minus dedup`; a drop whose sequence survives in `dedup.fasta` is a dedup drop,
  otherwise an adapter drop, confirmed by re-running the adapter predicate), never from a stale
  `adapter-checked.fasta`/`.done`; unexplained drops are counted and warned about. The query-side
  adapter check of a pre-deduplicated `--query` now writes `*.query-adapter-checked.*` instead of
  overwriting the preprocessing intermediate that caused the stale file. (2) A no-alignment read is
  no longer dropped from the ledger when another record shares its read ID: dedup.fasta records are
  matched to assignment rows by read ID + sequence (multiset), so every record appears exactly once.
  (3) The ledger now carries the RAW taxon (`assigned_*`) and the FINAL taxon (`final_taxid/name/rank`,
  `was_filtered`, `filter_reason`); reads whose taxon was removed by a composite-authenticity/stacking
  filter are `assigned_rolled_up` (classified at the nearest surviving ancestor), no longer "lost".
  `read_fate_report.txt` totals: `FINAL ASSIGNED` includes rolled-up reads, `NOVEL / UNKNOWN` is only
  aligned-but-unclassified, no-alignment reads are reported. (4) Report percentages work for
  classification-only reruns (input-read fallback to trimmed reads), the 70-column box no longer clips
  lines, preprocessing-discard files (fastp `--failed_out`, AdapterRemoval `.discarded.gz`) are emitted as
  `preprocess_trim` rows when present. (5) `--read-ledger` now defaults to `compact` for
  `metagenome`/`batch`/`batch-metagenome` (`--read-ledger off` opts out).

- **Changed: whole-read LAST alignment (`lastal -T 1`) is now the default.** Fillet's LAST
  configuration scores the WHOLE read. This is not how local alignment runs by default: LAST's own
  `-T 0` clips read termini wherever that raises the alignment score. That clipping hid terminal
  damage (aligned C>T at read positions 0-1 was 0%, so damage-aware scoring was blind at the read
  ends) and can occasionally produce false positives (a minor effect: on the damaged subset
  best-hit moderate FP fell 354 -> 318 and severe FP 35 -> 19, while classification-level FP was
  flat on full Yukon). Fillet uses LAST for two reasons together: the custom damage-tolerant
  scoring matrix (`nt_adna.train`, kept; no alternative beat it under `-T 1`) and forced
  full-read alignment rather than letting termini drop to improve the score. Whole-read alignment
  aligns 100% of each read: 5' C>T at positions 0-4 measured 19.5/12.7/9.2/5.9/4.3% against
  18.3/11.4/7.2/4.6/3.2% true, a blank control stayed flat at 0.2-0.3%, and on a full-library
  Yukon test TAS-FN rose from 0.7128 to 0.7253. New option
  `--last-whole-read/--no-last-whole-read` (default on) on `run-align`, `workflow`, `metagenome`,
  `batch-metagenome` and `batch`; `--no-last-whole-read` restores local alignment. The mode is
  printed in the run log and recorded in the run settings (`last_whole_read`, also inherited and
  compared when stages are merged). Cached alignment chunks made in the other mode are not
  reused. `bait-eval` keeps local alignment (synthetic baits are not damaged reads).
  **Earlier v1 runs used local alignment and under-measured terminal damage**; their damage
  columns, `mean_damage_score` and any `damage_mode = "auto"` decision are not comparable with
  runs made under this default (see the manual, Section 7.2a).

- **Fixed: simulation scoring no longer silently drops reads whose true taxon cannot be resolved.**
  Reads whose source accession/species did not resolve to a taxid were skipped without notice, so
  their taxa were absent from the simulation summaries (about 2% of read pairs in one Patagonia
  panel and about 2.9% in one Ontario panel, from three species). Now: `NZ_`/version variants of an
  accession match the NT index; species names resolve via NCBI synonyms, merged taxids resolve to
  the current taxid and deleted taxids fall back to the name; an explicit `taxid` manifest column is
  preferred; a run-start preflight checks every manifest accession; unresolved accessions raise a
  stderr WARNING and are written to `{prefix}.simulation_unresolved_truth.tsv`; and the new
  `--simulation-strict` / `fillet score-simulation --strict` flag fails instead of warning. Earlier
  simulation summaries silently excluded unresolved taxa.

- **Changed: plausibility researcher inputs are validated up front.** `fillet batch` and
  `fillet plausibility` read `--plausible-taxa`, `--plausible-taxon`, `--captive-prone` and
  `--never-implausible` up front (and still re-read them for each table build); a bad or
  unreadable input (including a corrupt or mis-named `.xlsx`) ends the command with an `Error:`
  message (no traceback, no silent per-sample fallback). A non-numeric tail after a colon in
  `--plausible-taxon` logs a notice that the text is treated as a name. `--plausible-taxon` accepts a
  case-insensitive `taxid:` prefix and names containing `:` (only a numeric tail after the last
  colon is an age). A review sheet with one row keyed by taxid and another by the same taxon
  name and different decisions or ages is a conflict. `neutral_declared_plausible` rows now
  carry the `palaeo_*` / `evidence_basis` columns. `tools/apply_tier_weight_variant.py` hashes
  every file of each batch in its MANIFEST and matches weights numerically.

- **Changed: GUI "Simulation truth" colouring now reflects the reads called at each node.**
  Previously a node was coloured by the plurality category of the reads *truly from* that
  taxon, so a species whose exact calls were all correct (for example *Rangifer tarandus*,
  1,619 direct exact reads) could be painted "correct ancestor" because most of its truth
  reads had been called higher up. Each node is now coloured by the simulation category of
  the simulated reads called at it; a node with mixed outcomes (no category at 95% of its
  called reads) is drawn as a pie of the proportions, and a new "Simulation truth (flat)"
  colour-by entry keeps single dominant-colour nodes. Duplicate (TN) and unclassified reads
  never colour a node. The Details panel shows both "Reads called here by outcome" and
  "Reads truly from this taxon, by fate"; legend and tooltips say which. New optional table
  `simulation_called_summary` in the `.fillet` file (older files are computed on the fly, file unmodified, from
  `simulation_truth`; files with only per-taxon summaries keep the legacy colouring with a
  notice; `backfill_simulation_called_summary()` upgrades a file in place). Reads called at
  a taxon removed by a final filter (`filter_removals`) no longer colour a node; collapsed
  nodes roll their hidden descendants' called reads into their colour/pie. The
  called-available check is now a LIMIT 1 probe (no full GROUP BY on the GUI thread). No
  change to classification or to any score-simulation output.
- **Added: point-level palaeo plausibility layer (`src/fillet/palaeo_geo.py`).** Replaces
  the named-region / continent palaeo tables. Every dated, geolocated fossil record of the
  bundled database (plus raw PBDB / Neotoma caches in `tools/build_frozen_plausibility.py`)
  is judged by great-circle distance from the site, coarse landmass and age window:
  `fossil_native` / `fossil_nearby` / `fossil_broad` support, and
  `implausible_fossil_range(_genus)` verdicts under the criteria of FILLET_MANUAL.md 13.2.9.
  New data files in `src/fillet/data/plausibility/` (`never_implausible.tsv`,
  `no_verdict_clades.tsv`, `plausible_taxa.tsv`) and `data/palaeo_db/name_aliases.tsv`.
  GBIF evidence now uses human and machine observations only (museum specimens excluded)
  for every per-sample / `fillet plausibility` table. Tables gain `plausibility_source`
  values `gbif`, `palaeo_geo`, `gbif+palaeo_conflict` and the columns `palaeo_min_km`,
  `palaeo_min_same_landmass_km`, `palaeo_far_cells`, `palaeo_sources`, `palaeo_window_ka`
  (plus `evidence_basis`), a `.provenance.json` and `.unresolved_names.tsv` companion. The
  per-sample cache key moves to "v3", which retires all older cached tables.
- **Changed: domesticates, crops and humans get no support from modern GBIF records.**
  Taxa on the never-implausible list (and their descendants) used to take full GBIF
  support (1.25 and eco_support from farm, feral, garden and zoo observations) because the
  exemption skipped the conflict rule. Their GBIF-only rows are now
  `neutral_never_implausible` (weight 1.0, no eco_support). Fossil-derived rows of
  domesticates, crops and introduced species are capped to neutral too (weight 1.0, no
  eco_support, category `neutral_capped_fossil_native|nearby|broad`, palaeo_* provenance
  columns kept): the editable `class` column of `never_implausible.tsv` (domesticate, crop,
  introduced, wild_or_human; blank = derived from `reason`) decides, and only `Equus ferus`
  and `Homo sapiens` (wild_or_human) keep fossil support. `Sus scrofa` shares a taxid with
  domestic pig and is capped (re-enable with `--plausible-taxon "Sus scrofa"`). The class
  map is in the cache key and provenance. Researchers with prior knowledge can declare
  taxa plausible (full GBIF support, no verdict) with `--plausible-taxa FILE` /
  `--plausible-taxon NAME[:KA]` (optional `plausible_from_ka_BP`: plausible only in samples
  no older than that) on `fillet plausibility`, `fillet batch` and
  `tools/build_frozen_plausibility.py`; the declarations are part of the cache key and the
  provenance, and the default empty list gives the neutral baseline. The bundled list covers
  19 crops and `Equus ferus` as well as the domesticates; `Equus caballus` (a separate NCBI
  species from `E. ferus`, where many Pleistocene caballine reads land) is class
  `wild_or_human` by default, so its fossil rows stand (set its `class` to `domesticate` in
  a copy of the list to cap them). `tools/build_frozen_plausibility.py` also gained
  `--nearby-weight` / `--broad-weight` (they set the tier weights of the table being built;
  the 0.875 / 0.55 defaults are unchanged). The v1 frozen tables were NOT built with
  `--nearby-weight 1 --broad-weight 1`: they were built at the default weights (native 1.25,
  nearby 0.875, broad 0.55, implausible 0.50) and then passed through a post-hoc weight
  transform (variant "A2m", `tools/apply_tier_weight_variant.py`): nearby / broad rows that
  are not implausible get weight 1.0, except `gbif+palaeo_conflict` rows (modern observations
  against a far-fossil verdict), which keep their 0.55 / 0.875. Only the `weight` column
  differs; each staged `regional_taxa.provenance.json` still records the build weights
  0.875 / 0.55, and the transform's `MANIFEST.md` records the script and table sha256s.
- **Changed: ambiguous plausibility inputs fail loudly.** The plausibility data and
  plausible-taxa loaders accept a UTF-8 BOM, and a comma- or semicolon-separated file (or a
  header without the expected column) raises an error instead of reading as empty.
  `--plausible-taxon NAME:KA` and the sheet's `plausible_from_ka_BP` must be a finite number
  >= 0 (non-numeric, `nan`, negative: error); a sheet with conflicting rows for one taxon
  (support and neutral, or two different ages) is an error; declared names or taxids that
  match no taxon in the taxonomy are logged as a warning as well as recorded in the
  provenance (`plausible_taxa_unmatched`). A declared-plausible taxon whose only evidence is
  an implausible verdict now gets an explicit `neutral_declared_plausible` row (weight 1.0)
  so the verdict of its genus cannot penalise it. With nested user lists the nearest listed
  taxon decides (a listed species overrides its listed genus). The review sheet's
  `sample_age` column is now `sample_age_years`, `pollen_capped` is no longer shown for
  `genus_only_neutral` rows, and neutral rows no longer print native-tier GBIF counts as
  evidence. The GUI "flagged" support filter also matches nodes whose only flag is the
  new `plaus_review:<value>` token. Note: with `[summary] enable_eco_implausibility_filter`
  on (default off), `eco_implausibility_flag` can still fire for species-rank neutral taxa
  (no eco_support), and its 0.5 weight is then applied to them.
- **Fixed: `fillet bait-eval` per-taxon cap no longer drops the baits' own source
  sequences.** `bait-eval` builds a subset LAST database with a per-taxon cap
  (`max_seqs_per_taxon`, 20); the streaming cap kept the first N records per taxid in
  blastdbcmd order, so a bait's own NT source accession (e.g. a newer mitogenome the panel
  was designed from) could be cut for a heavily sequenced taxon while older congener records
  survived, and the bait then read as `target_unresolved`.
  The baits' source accessions (parsed version-insensitively from the FlyForge ref hints)
  are now exempt from the cap (they count toward their taxon's quota but are never refused;
  output is byte-identical when the source is already within the first N), a stderr warning
  lists source accessions that could not be found, and `fillet bait-eval --custom-ref-fasta`
  adds local reference FASTAs to the subset database. Tests added.
- **Added: captive/cultivated-prone list and researcher plausibility review sheet.** A
  bundled editable list (`data/plausibility/captive_prone.tsv`: zoo and aviary animals,
  widely planted ornamental/forestry plants; species level where the genus has wild natives
  in the v1 regions) caps support that rests on modern GBIF observations or pollen alone to
  `neutral_captive_prone` (weight 1.0, no eco_support); real local fossil support and
  verdicts are unchanged. `--captive-prone FILE` / `--no-captive-prone` on `fillet
  plausibility`, `fillet batch` and `tools/build_frozen_plausibility.py`; plausible-taxa
  declarations bypass it; list hash in cache key and provenance. `taxon_summary.tsv` and the
  viewer gain annotation-only `plausibility_category` / `plausibility_review` columns (and a
  `plaus_review:<value>` flag token), and `<prefix>.plausibility_review.tsv` (+ optional
  `.xlsx`) lists flagged taxa with blank `researcher_decision`, `plausible_from_ka_BP`,
  `note` columns; `--plausible-taxa` accepts that sheet (TSV or XLSX; `support` rows only,
  `penalise` rejected). Decisions apply on a table rebuild.
- **Changed: pollen and spore records give graded, not full, fossil support.** Pollen/spore
  evidence (Neotoma pollen datasets, and any Neotoma dataset type that is not a macrofossil
  or body-fossil type) counts at 2.5 times its true distance when native/nearby/broad tiers
  are assigned (`--pollen-distance-factor`). Pollen alone gives at most nearby support
  (`--pollen-max-tier`). Local records (macrofossils, bones, insects, PBDB and bundled-DB
  records) are unaffected. Blocking and far evidence for verdicts use true distances, as
  before. Tables gain an informational `evidence_basis` column (local/pollen/mixed), and
  provenance counts the downgraded and capped rows. Both flags work on `fillet
  plausibility` and `fillet batch` and are part of the cache key. `1` / `native` switch
  the rules off.
- **Changed: modern GBIF observations no longer turn a fossil-range verdict into support.**
  When a taxon meets the far-fossil implausible criteria and GBIF has at least the
  minimum-observation count (below) in the native/nearby windows, the plausibility table now gets a `neutral_gbif_palaeo_conflict`
  row (weight 1.0) instead of a support row (`--gbif-palaeo-conflict neutral`, default;
  `support` restores the old behaviour); this also covers non-flying no-verdict-clade taxa
  such as zoo penguins. GBIF native/nearby support now needs at least `--gbif-min-observations` (default
  3) observations in that tier's window (else the next qualifying tier or a
  `neutral_gbif_few_observations` row). Fungi, algae, protists and microbes use a per-group
  override, `--gbif-min-observations-groups` (default `algae=1,fungi=1,microbes=1,protists=1`;
  `none` disables it): in the cached GBIF data 33% of fungal and 35% of chromist taxa are
  single-record, versus 23% of animals and 17% of plants, and the stray/escape/zoo records
  the global minimum guards against are an animal and garden-plant problem. These settings are part of the per-sample cache key,
  are accepted by both `fillet plausibility` and `fillet batch`, and are recorded, with per-rule counts, in the provenance sidecar. Genus verdicts now
  need a species verdict for every named species of the genus; bats get the bird rules;
  fossil labels win ties with GBIF; a genus no longer loses to its own homonymous subgenus
  in name resolution (e.g. Chironomus).
- **Fixed: GBIF plausibility rows depended on gbif_query.py's row order.** gbif_query.py
  lists some names several times (several GBIF keys) in an order that changes between
  runs; rows sharing a name are now merged (counts summed) and genus rows come from the
  genus's highest-count species, so identical inputs give identical tables.
- **Changed: implausible palaeo verdicts need balanced coverage and a GBIF layer.** The
  point-level palaeo layer (`fillet plausibility`, per-sample plausibility in `fillet batch`,
  `tools/build_frozen_plausibility.py`) now issues `implausible_fossil_range(_genus)` rows only
  when (a) a GBIF layer was loaded for the site (no verdicts at all otherwise), (b) the
  taxon's eco-group is sampled all around the site, not only on one side (8 bearing sectors
  plus core, compared with the whole evidence pool; a truncated region query that returned
  one side of Europe no longer condemns Alpine and Scandinavian plants), (c) the doubled
  coverage radius is only used by a balanced group with at least 13 local cells and never by
  plants, (d) ectotherm
  groups (amphibians, reptiles, fish, insects) with thin local coverage only get verdicts from
  a same-continent range edge, and (e) plants need 15 independent far cells (was 10). Sea
  turtles, sea kraits, true sea snakes, the marine iguana and the green / charophyte algae
  (near-cosmopolitan, counted in pollen slides only at the analyst's discretion) joined the
  no-verdict clades.
  "Spermophilus undulatus" records outside Afro-Eurasia are read as *Urocitellus parryii*,
  and a record that resolves only through a synonym onto a continent where the taxon has no
  accepted-name record is treated as an uncertain identification. A genus verdict is also
  dropped when an unresolved GBIF name of that genus (same kingdom) exists. Landmass-
  conditional name aliases now apply only to records with coordinates.
- **Fixed: homonym genera no longer share regional_taxa rows.** `_regional_prior` and
  eco_support matched rows by name without checking the row's taxid, so e.g. a plant-genus
  *Morus* verdict weighted gannet (*Morus*) hits. Rows now match by taxid first; a name match
  needs the same taxid or, for rows without one, a consistent kingdom (else phylum).
- **Added:** `tools/build_frozen_plausibility.py --gbif-cache-dir DIR [--flyguide-dir DIR]`
  replays an observation-only (`--basis human_machine`) `gbif_query.py` response cache with
  networking disabled (a miss is an error) and records the cache and basis in the provenance
  sidecar; `fillet.plausibility.collect_gbif_layer()` is the shared GBIF collection step.
  `_run_palaeo_query` forwards `--cache-dir` when one is given. The `[summary]
  eco_support_min_tier` key ("native" / "nearby" (default) / "broad") is now documented in
  `default_config.toml` (commented out; the built-in default applies).

- **Changed: the validated benchmark configuration is now the default.** The settings the
  benchmark configuration used to add on top of the defaults are now shipped in
  `default_config.toml` and are also the classifier's code fallbacks, so a run with no
  `--config`, or with an empty config file, uses exactly the configuration with which every
  validation figure in the manual (section 15.6) was measured. Previous -> new default:
  `[summary] composite_version` "1" -> "hybrid_above_genus"; `min_composite_authenticity_v2`
  0.0 -> 0.50; `min_composite_authenticity_v2_leaf` unset (same as the v2 threshold) -> 0.35
  (a config that omits it gets the lower of 0.35 and the v2 threshold); `[weights]
  genus_evidence_alpha` 1.0 -> 0.25; `isolated_penalty_mode` "volume" -> "quality";
  `ref_taxid_mode` "sum" -> "max"; and the code fallback of `[assignment]
  em_lineage_prior_rank_ceiling` "" -> "genus" (the shipped file already set "genus", so CLI
  runs are unaffected by that one). `genus_evidence_tie_fraction` (0.03),
  `genus_evidence_kingdoms` (["animals"]), `isolated_penalty_quality_fraction` (0.90) and
  `barcode_locus_weight` (0.05) keep their values and are now listed in the shipped file.
  What changes for users: the composite filter now also removes taxa above genus rank whose
  `composite_authenticity_v2` is below 0.50 (0.35 for the last surviving row of a lineage);
  their reads roll up to the nearest surviving ancestor, and a removal that would leave reads
  with no surviving ancestor is cancelled. Species- and genus-rank taxa are still judged by the
  v1 score alone (`--min-composite-authenticity`, CLI default 0.20, unchanged). Passing
  `--min-composite-authenticity 0` alone no longer switches the composite gate off; also pass
  `--min-composite-authenticity-v2 0` or `--composite-version 1`. Read scoring changes:
  within-genus evidence compression and the quality-based isolated-hit test act on animal taxa
  only (plant, fungal, bacterial and other taxa are scored as before), while the cross-clade
  reference is now the candidate with the single best hit for every kingdom. Evidence
  (simulated data only): all validation figures of the current defaults (FP reads .539 / .075
  / .335 / .151 % of all reads, Patagonia / Ontario / Yukon / WEurope) were measured with
  these settings; re-gating the same simulated runs offline (earlier code version, all other
  settings equal), the v1-only gate at 0.20 left 18,671 / 1,354 / 4,873 / 4,282 FP reads
  against 7,202 / 1,004 / 4,815 / 3,276 with the new gate. The three scoring keys were adopted
  together with the gate and were not re-measured one by one against their previous values on
  the current code. Check: an end-to-end `fillet classify` run with an empty config file
  reproduced the benchmark-configuration run read for read on Patagonia (0 of 820,123 reads
  changed) and on Ontario differed only where the earlier reference run predates the
  outside-best-hit floor's tie-order fix (1 of 866,029 graded reads changed call; FP, TP_exact
  and mean TAS identical). The `.fillet` provenance (`pipeline_params`) now records the
  `composite_version` actually used instead of a hard-coded "1" when the flag is not given,
  so a later stage merge inherits the right value. To restore the previous defaults, add to a
  config file:

  ```toml
  [summary]
  composite_version = "1"
  [weights]
  genus_evidence_alpha = 1.0
  isolated_penalty_mode = "volume"
  ref_taxid_mode = "sum"
  ```
- **Fixed: `--mode` now reaches the per-sample pipelines of `fillet batch-metagenome` and
  `fillet workflow`.** Previously the classification parameter profile was dropped on the way
  to each sample. `fillet workflow` also now passes the LCA toggles
  (`suppress_unclassified_nodes`, `cross_clade_graduated_off`) and `last_db_prefix` to its
  classify step and auto-discovers the same sidecar files as `fillet classify` (`uniqueness.db`,
  `barcode_index.tsv`, gene-loci table, organelle reference).
- **Changed: negative controls (blanks) are judged by a count rule plus a depth-normalised rate
  rule.** `blank_fraction` stays count-based. Two new `TaxonSummary` fields, `blank_rate_ratio`
  (per-library-read rate in the pooled blanks divided by the rate in the sample; 0.0 without
  blanks) and `is_negative_control`, are added. A taxon is Tier 0 when `blank_fraction > 0.5`, or
  when the pooled blank weighted reads reach `[summary] blank_rate_ratio_min_blank_reads` (3.0)
  and `blank_rate_ratio >= [summary] blank_rate_ratio_reject` (3.0). Both thresholds are
  uncalibrated heuristics (no validation run has blanks); 0 disables either. Blank-control rows
  themselves are now tier 5 (badge ○, pch 1), and the GUI multi-sample tier roll-up skips
  negative-control samples.
- **Fixed: per-sample ecological plausibility.** Built-in range boxes spanning 90 degrees of
  longitude or more, or 60 degrees of latitude or more, are skipped (neutral weight; 174 of
  33,298 extents). The bundled palaeo database is used only when `include_palaeo` is on and the
  sample age exceeds 500 years (a sample with no `age_BP` skips it; `fillet batch` warns once).
  Synthetic genus rows are neutral and never confirm a taxon, the merged GBIF table
  (`_merged_gbif.csv`) is the one selected, the regional prior no longer leaks to family/order
  when no genus ancestor exists, and `genus_only_neutral` rows are not counted as confirmed.
- **Added: stage-merge settings inheritance (`fillet merge --stage alignment|screening` and the
  GUI merge dialog).** Each source sample's recorded settings are resolved as explicit value >
  all sources agree > CLI default. If the sources disagree on a recorded value the merge refuses
  and names the parameter and each source's value; `--allow-mixed-settings` overrides this and
  `--settings-from SAMPLE` picks which source supplies the disagreeing values (an error without
  `--allow-mixed-settings`). A LAST database prefix mismatch can never be overridden, and a
  changed config sha256 is refused. The provenance is recorded in the merged `pipeline_params`
  (`merge_inherited`, `merge_provenance`, `merge`). Kraken DB, BLAST DB dir and screener are now
  optional for the screening stage (inherited). The classify stage now actually records
  `last_m`, `last_min_score`, `last_train_file`, `ref_mode` and more in `pipeline_params`
  (these were blank before; runs made earlier count as unrecorded).
- **Changed: the outside-best-hit floor is on by default (`[assignment] outside_best_hit_floor =
  true`, `outside_best_hit_floor_min_score_margin = 5.0`).** What changes for users: a read whose
  best raw alignment lies outside the called lineage and beats the best alignment inside it by at
  least 5.0 bitscore is now raised to the order-independent LCA of the called node and all tied
  best outside hits, so such reads get more conservative (coarser) calls; a root- or
  domain-level result becomes unclassified (`lca_too_broad`). Calls whose best hit is inside the
  called lineage, or only barely outside it, are unchanged. To disable it set
  `outside_best_hit_floor = false` under `[assignment]`. Measured end to end on the 4 simulated
  regions with ground truth (benchmark configuration, vs the previous defaults), FP reads as a
  percentage of all reads, Patagonia / Ontario / Yukon / WEurope: .776 / .083 / .388 / .280 to
  .539 / .075 / .335 / .151 (-31% / -10% / -14% / -46%). Exact species calls (TP_exact) lost
  on 73 / 74 / 91 / 59 reads; mean TAS .9192 to .9176, .9087 to .9088, .8871 to .8871, .8817 to
  .8809; recall .9297 to .9279, .9181 to .9181, .8961 to .8959, .8902 to .8892; mean lineage
  divergence lower in all four (.01052 to .01030, .00939 to .00922, .00905 to .00872, .00856 to
  .00828); correct reads becoming FP 1 / 1 / 3 / 23. Margin 0 (`outside_best_hit_floor_min_score_margin
  = 0.0`) cut FP further (-50% / -21% / -34% / -53%) but lost 1,249 / 1,629 / 4,173 / 4,461
  exact species calls, so it is only a documented opt-in.
- **Changed: Package B assignment rules are on by default (`assignment_package_b = true`).**
  The switch now enables exactly three rules: the posterior-threshold ladder for unconfigured
  ranks (`unconfigured_rank_threshold_ladder`), skipping the entropy pull-up when every candidate
  shares one genus (`entropy_pullup_skip_single_genus`), and its named-rank restriction
  (`entropy_pullup_skip_single_genus_named_only`). The entropy-ceiling ladder
  (`unconfigured_rank_entropy_ceiling`, with `entropy_ceiling_ladder_cap_at_order`) and
  `entropy_pullup_cap_at_lca` are no longer implied by the switch and remain explicit opt-ins:
  the ceiling ladder was measured to cut FPs in some regions but to cause a thin-reference
  regression in others (not recommended), and the LCA cap only adds FPs. Previously the switch
  defaulted to false and implied the ceiling ladder.
- **Changed: windows-capped rows are judged by the composite gate by default
  (`windows_capped_composite_gate = true`).** A row whose direct reads were zeroed by
  `windows_rank_promote_threshold` is now judged by `min_composite_authenticity` if it is an
  unranked clade (not the root) or holds under 0.1% of the sample's classified reads; capped
  rows with a named rank and real support are unchanged. Set `windows_capped_composite_gate =
  false`, `assignment_package_b = false`, `cross_clade_tie_broad_unclassified = false`
  (flipped to true in the same release, see below) and `outside_best_hit_floor = false` (now
  on by default, see above) to restore the previous output exactly.
- **Measured effect of the two default changes (4 simulated regions with ground truth, end to
  end, vs the previous defaults).** Both arms ran the benchmark configuration, which included
  `composite_version = "hybrid_above_genus"` (0.50 / 0.35), `ref_taxid_mode = "max"` and
  `genus_evidence_alpha = 0.25` (defaults since the entry at the top of this section). FP reads as a percentage of all reads, Patagonia / Ontario /
  Yukon / WEurope: .878 / .116 / .498 / .356 to .776 / .083 / .388 / .280 (-11.6% / -16.5% /
  -17.0% / -21.4% vs the audit-fixed baseline). Mean TAS +.0066 / +.0288 / +.0207 / +.0198;
  recall +.0065 / +.0285 / +.0206 / +.0197; mean lineage divergence slightly lower in all four
  regions. 20 / 5 / 19 / 24 correct reads become FP and exact species-level calls (TP_exact)
  are lost on 5 / 6 / 8 / 16 reads. See "How the default scoring settings were derived" in
  FILLET_MANUAL.md.
- **Fixed: `composite_damage_weight_fungi` documentation was inverted.** Lowering the weight
  raises the v1 composite (by about 0.105 x (breadth - damage)) and so makes fungal/protist taxa
  pass the gate more easily; the earlier advice to use 0.3 is withdrawn. The weight applies to
  the whole fungi/eukaryota bucket. The manual now has an "Opt-in and non-default settings"
  table (section 15.6) with tested effects and recommendations for each opt-in, and a reason
  for each default. All validation is on simulated data only.
- **Changed: exact cross-domain evidence ties are reported as unclassified.** A read whose
  evidence is a cross-clade plurality tie and whose call would land at root, a top-level
  container or a domain is reported as unclassified (`lca_too_broad`) instead
  (`cross_clade_tie_broad_unclassified`, default true).

- **Changed: batch interop exports are per-sample, with run-wide copies rebuilt safely.**
  Pipeline runs (`fillet metagenome`, `batch`, `batch-metagenome`) now write each sample's
  `fillet_metamerge_input.tsv`, `fillet_megan_counts.tsv`, `fillet_damage.csv`,
  `fillet_read2tax.tsv` and `fillet_lineage_counts.tsv` into `Analyses/<sample>/`, plus a
  `fillet_exports.samples` file naming the sample(s) covered. The top-level files of the same
  names are rebuilt from those folders (once at the end of a batch) under
  `<outdir>/.fillet_exports.lock`, streamed and swapped in atomically, so concurrent samples
  (`batch-metagenome`'s thread pool, or separate runs into one folder) can no longer lose or
  corrupt rows. A re-run that yields no rows for a sample now removes its old rows. The
  run-wide files accumulate every sample with a per-sample folder in that directory (earlier
  runs and replicate-group pseudo-samples included); remove a sample's
  `fillet_exports.samples` to drop it. A plain `fillet classify -o DIR` keeps its flat layout.
  An export write failure is now a warning that names the file; the sample's `.fillet` is
  still written.
- **Changed: cross-sample authenticity tier shows the WORST sample (was the best).** The tree,
  detail panel, spider chart and multi-sample payload now roll a taxon's `authenticity_tier`
  up worst-wins, like `confidence_tier`, with flagged tier 0 the worst and the badge taken from
  that sample. A taxon flagged in any sample no longer displays another sample's better tier,
  and tier-based support filters become correspondingly stricter.
- **Changed: the "Unclassified & Excluded" branch respects the sample selection.** Its counts
  are now stored per sample, so the tree and Krona views show only the selected samples'
  unclassified reads (none when no sample is selected). Files written before this change
  still show all-sample totals.
- **Fixed: replicate-group merges.** A missing member MAF now fails the group (no `.fltmerge`
  with fewer replicates than it names); failures are listed in the final batch summary and
  `batch_run_log.txt`, `fillet batch` exits non-zero, and a group that fails part-way leaves
  no partial `.fillet` or export sidecar behind.
- **Fixed: sample IDs are validated as folder names.** Empty IDs, IDs with `/` or `\`, IDs
  starting with `.`, and IDs with control characters are rejected before a run starts.
- **Fixed: `merge_viewer_dbs` with a duplicate sample ID** now takes that sample's reads only
  from the first source, matching its summary rows ("first occurrence wins").
- **New: lineage-severity dimension for `fillet bait-eval` (always reported; escalation opt-in).**
  The capture-competition check (Dimension B) is kingdom-level only: it compares the target
  panel against every kingdom the panel does not occupy, so an off-target call inside the
  panel's own kingdom (a tapeworm, human or fish sequence on an animal panel) could never
  raise a risk tier. Each bait's RELIC-LCA call is now also graded against its own reference
  lineage and the panel's targets: `call_status` (`target` / `ancestor` / `outside` /
  `unclassified`) and, for `outside` calls, `severity_tier` + `off_target_severity` (1
  `bacteria_archaea`, 2 `virus`, 3 `non_metazoan_eukaryote` [another eukaryote kingdom], 4
  `other_phylum`, 5 `other_class_or_order`, 6 `near_neighbour` [same order as a panel
  target]; `unclassified` reported as its own category). Tiers are relative to the closest
  panel target, using the taxdump bait-eval already loads (merged.dmp-aware, cached per
  call). New TSV columns are appended after the original 19 (`call_status`,
  `severity_tier`, `off_target_severity`, `severity_escalated`,
  `competition_recommendation`); the summary TSV gains `call_status.*`,
  `severity.<tier>_<name>` (baits), `severity_refs.<tier>_<name>` (distinct source
  references) and `n_severity_escalated` after the existing metrics.
  **Default behaviour is unchanged**: `--severity-escalate-max-tier` defaults to 0, so
  `recommendation` and the keep-tier FASTA are identical to before (verified on two real
  panels, 12,520 baits: 0 recommendation changes, keep FASTAs byte-identical). Setting it to
  N moves `target_specific`/`borderline` baits whose call is tier 1..N to `off_target_risk`
  (`competition_recommendation` keeps the kingdom-only value); 3 is the recommended value for
  eukaryote panels and is what PalaeoSCOPE passes. New `fillet bait-eval-rescore` recomputes
  these columns for an existing `*.bait_eval.tsv` from its assigned taxids without re-running
  screening or alignment (writes new files; never modifies the input).
- **New (opt-in): post-hoc soft-clip damage recovery (RELIC-LCA holistic-fix Cluster 3).**
  LAST's local alignment structurally cannot place a mismatch in the first 1-3 aligned
  positions of a hit, so real terminal deamination damage at those positions is very often
  soft-clipped out of the alignment before Fillet ever sees it, under-reporting terminal
  damage for reads with a clipped terminus. When `[damage.recovery].blastdb_dir` is set to
  a real NCBI NT BLAST+ database, Fillet now reconstructs the clipped columns after
  alignment (original read sequence + `blastdbcmd`-fetched true reference flank) and feeds
  them into damage-*assessment* only (`compute_read_damage`/`compute_damage_pattern`/the
  GUI Damage panel/damage plots/SQLite viewer) -- alignment and classification/candidate-
  selection code paths are never touched. Guarded by a length cap (`max_clip_recover`,
  default 5bp, binary per-side) and an identity sanity check (`max_other_mismatches`,
  default 1) against manufacturing false damage signal from non-damage clips (adapter/
  chimeric tails, reference mis-resolution). Off by default (structural no-op when
  `blastdb_dir` is unset); pass `--verbose` to see the per-sample flank-resolution rate.
  See FILLET_MANUAL.md Section 8.15 for full detail, known limitations (short 1-3bp adapter
  remnants are not reliably caught by either safety mechanism -- upstream adapter trimming
  is load-bearing for this feature's accuracy on real, non-simulated data), and the
  corrected real-world effect characterization (recovery reliably restores lost damage
  signal; whether that crosses a given downstream threshold -- antiquity detection,
  composite-authenticity floor, authenticity-tier evidence lines -- depends on how close a
  specific sample already was to it, with no fixed multiplier or guaranteed direction).
- **Damage-aware scoring now reaches pass-1 reads (RELIC-LCA holistic-fix Cluster 3).**
  `em_iterations` defaults to 1 (not 0) at every CLI entry point, so EM refinement itself was
  already live -- but under `damage_mode = "auto"`, antiquity used to be decided only AFTER an
  entire first pass had already scored every read non-damage-aware, and EM's ambiguous-read
  reclassification never revisits confident reads -- so a sample's non-ambiguous, high-confidence
  reads never got damage-corrected identity, candidate widening, or the quality-factor term below,
  even in a genuinely ancient sample. Fixed with a bounded pre-pass antiquity probe: the first
  `[damage] antiquity_probe_reads` reads (default 50,000) are classified and used to decide the
  sample's antiquity; if it flips ancient, those same reads are reclassified a second time with
  damage-aware scoring active, then the remainder of the sample streams through already
  damage-aware from the start. Memory/CPU cost stays bounded by this read count regardless of
  total sample size. Wired into both `classify_groups` and `classify_groups_with_em`, so
  `--em-iterations 0` (pure streaming, previously not damage-aware at all under `"auto"`) is now
  damage-aware too -- it only loses the ambiguous-read EM refinement pass, not damage awareness.
  Set `antiquity_probe_reads = 0` to fully restore the pre-fix legacy behavior (decide only after
  the whole first pass).
- **Fixed a bias against damage-rescued reads in the absolute-quality-factor term.** When a
  sample is ancient, `_absolute_quality_factor`'s bitscore-quality-band lookup now uses the same
  damage-adjusted bitscore already used to widen the ancient candidate set, instead of the raw
  pre-adjustment bitscore -- previously, a damage-rescued read (e.g. raw bitscore 40, damage
  -adjusted 56) still ate the steep low-bitscore quality penalty as if its identity evidence were
  still being judged pre-correction, while an undamaged competitor naturally scoring 52 raw (no
  adjustment applies) did not. New `[damage] damage_adjusted_quality_factor` key, default `true`
  (only ever affects reads in a sample the antiquity probe above has flagged ancient).
- **Settled the beacon fix's (see 2026-09 damage-spoke work below) interior-window start position**
  at real aligned position 11, not the previous default of 6 (immediately after the 5-base terminal
  window) nor the alternative of 16 -- measured directly against real gargammel `*_damage` MAF
  alignment data: position 6 was still 20-25x the true background substitution rate measured on an
  undamaged control, position 11 reduces that to ~10-11x (most of the available gain), and position
  16's marginal further reduction (~7-8x) comes at the cost of the interior window overlapping the
  opposite terminal window for reads at this project's real 24bp minimum-alignment-length floor.
  New `_DAMAGE_INTERIOR_START = 11` constant in `relic_lca.py`.
- Corrected CLI help/manual text for `--em-iterations 0` that previously described it as
  "classification quality is slightly lower" -- before this fix, it meant no damage-aware scoring
  at all for `damage_mode = "auto"` samples; now it means only that the ambiguous-read EM
  refinement pass is skipped.

- **New (on by default, in both the shipped default_config.toml and the code fallback): unranked-node descent-threshold look-down (RELIC-LCA holistic-fix
  Cluster 4).** An unranked taxonomy node (NCBI `"no rank"`/`"clade"` nodes such as
  Boreoeutheria, Eutheria, Glires -- real, common clades, not edge cases) had no entry in the
  per-rank posterior thresholds, so it silently fell back to `min_node_posterior` (0.65) --
  looser than the superorder/order-ranked node directly beneath it (0.85-0.90). That made
  descending INTO a broad unranked ancestor easier than descending into the specific ranked
  node below it, a real, previously-unidentified contributor to the documented Boreoeutheria
  false-positive class. The same problem affected the entropy-pullup ceiling lookup
  (`max_entropy_for_species/genus/family/order`): it returned `None` for an unranked rank, and
  the pullup loop broke unconditionally on `None` -- so a call that landed on, or got pulled up
  into, an unranked node could never be pulled up any further. New
  `[assignment] unranked_threshold_lookdown_enabled` key (`true` in the shipped `default_config.toml`, which the CLI loads, and also the code fallback when the key is absent): when set, resolves
  an unranked node's effective posterior threshold AND entropy-pullup ceiling by walking DOWN
  the max-support child chain (the same selection `_walk_tree` itself uses to choose a read's
  next descent step) until reaching a rank with a real configured threshold, instead of the
  loose default / a dead stop. Deliberately looks DOWN, not UP to the nearest ranked ancestor --
  walking up from Boreoeutheria reaches Mammalia (class), which also has no configured
  threshold, and falls back to the exact same loose default this fix removes. Scoped precisely
  to genuinely unranked nodes (`"no rank"`/`"clade"`) -- a real, named rank that simply has no
  configured threshold (class/phylum/tribe/subgenus/suborder/etc) is a pre-existing, deliberate
  scope boundary elsewhere in this module and is untouched by this fix. The GUI's Robustness
  spoke entropy-ceiling constant (`authenticity_spokes.py`) resolves the same way via a new
  `unranked_effective_rank` field on `TaxonSummary` (populated by `summarize_assignments` from
  the per-taxon dominant-descendant chain), so the classifier and the GUI agree on what an
  unranked call is being graded against. **(Caveat added 2026-10-05, post-review: this parity
  claim holds for THIS lookdown mechanism as shipped here, but the consecutive-rescue cap added
  below only bounds the classifier's own `_apply_entropy_pullup` walk -- `summarize_assignments`
  still resolves the GUI's Robustness-spoke ceiling uncapped. When the cap feature is enabled with
  a finite rescue budget, the classifier and GUI can disagree on what an unranked call is graded
  against for reads where the cap actually bites; flagged here so it isn't silently assumed
  fixed.)** The look-down flag ships `true` in `default_config.toml` (and is the code fallback for a
  config that omits the key) -- a real behavior change to a currently-live, tuned
  mechanism. Real-data validation (Yukon/
  Ontario/WEurope) showed the fix reduces the count of reads whose final call lands on an
  unranked node substantially (e.g. 70% on one real scenario), redistributing cleanly to the
  real ranked ancestors above/below.

  **Post-review refinement (2026-10-05): cumulative-rescue cap for the entropy-pullup
  look-down.** Adversarial review found that on real WEurope data, plant lineages with long
  consecutive runs of unranked ancestors and no ranked stop before class (e.g.
  Mesangiospermae -> eudicots -> Gunneridae -> Pentapetalae -> rosids -> fabids, 6 steps) could
  have the entropy-pullup walk cascade all the way to class rank, at a real TAS cost
  concentrated on those specific taxa (up to -0.26 mean TAS on individual broadleaf-tree taxa).
  New `[assignment] unranked_threshold_lookdown_max_pullup_rescues` key (default `2`, no effect
  when the flag above is off) bounds how many unranked-rank rescues the pullup walk will resolve
  a substitute ceiling for, per walk, before reverting to the pre-fix "stop here" behavior --
  does not touch the posterior-descent gate (`_threshold_for_rank`, responsible for this
  cluster's Boreoeutheria-class benefit), only the entropy-pullup walk.

  **Correction (2026-10-05, post independent dual-model adversarial review -- see below):** two
  claims in the original version of this entry were wrong and are corrected here rather than
  silently edited away. (1) The counter the cap enforces (`unranked_rescues_used`) is
  **cumulative per walk, not "consecutive"** -- it never resets when the walk passes a ranked
  node, so a lineage with unranked ranks interleaved with ranked ones can exhaust the budget
  differently than a true consecutive-run counter would. (2) **The real mammal lineage is NOT
  "essentially unaffected" by the default cap of 2.** In the production NCBI taxdump,
  Boreoeutheria -> Eutheria -> Theria -> Mammalia is 3 consecutive unranked steps -- one more
  than the default budget. The cap truncates this real chain at Theria (vs. reaching Mammalia
  uncapped). Read-level re-derivation found 96.7% of Yukon's real reads whose final call changed
  under this refinement are exactly this Mammalia -> Theria truncation on mammal taxa, not a
  plant-specific effect as the original framing implied -- i.e. the refinement's dominant
  measured real-data effect on Yukon is on mammals, and the originally-reported "smaller recovery
  on Urocitellus parryii" **is** this truncation, not a separate, additional mammal-targeted
  benefit. Scope is also rank-agnostic, not mammal/plant-specific: a real Ontario bacterial read
  (true *Pseudomonas* sp.) was found where the cap cuts off a pullup entered from family rank,
  reverting a correct pTP call to FP_moderate -- one read, but a genuine counterexample to any
  "supra-ordinal/plant-only" framing. None of this changes the validated numeric results below
  (TP_exact/FP counts, TAS recovery) -- those were independently re-derived from raw data and
  confirmed accurate by both reviewers; only the mechanism narrative was wrong. See the
  engagement's memory file for the full adversarial-review writeup and the follow-up cap-sweep
  (0/1/2/3) run on WEurope to determine whether `2` remains the best default.

  Re-validated on the same 3 real datasets: zero TP_exact change and zero/near-zero FP count
  change anywhere vs. the uncapped mechanism (including on every taxon individually checked),
  while recovering roughly half to two-thirds of the TAS cost on the documented affected
  WEurope taxa (e.g. Quercus robur -0.2548 -> -0.0950, Calluna vulgaris -0.0737 -> -0.0259). The
  unranked-node-call-count reduction is correspondingly less dramatic than the uncapped version
  (both reviewers had already flagged this specific metric as "structurally guaranteed to
  improve" regardless of real accuracy, so a smaller reduction here is not itself a regression).
  Implemented and self-validated on real data; independent dual-model adversarial review (Opus +
  Fable, the standard bar every other cluster in this engagement has gone through) landed
  **CONFIRMED WITH CAVEATS** -- code is mechanically correct, strictly better than the uncapped
  version on every metric; the caveats above are about
  the mechanism characterization, not the code's correctness.

- **Renamed the `"organelles-nuclear"` `--ref-mode` preset (and its 2 derived variants,
  `"organelles-nuclear-no-plant-mito"` and `"organelles-nuclear-plant-fungi-diversity-test"`) to
  `"organelles-prokaryotes"` / `"organelles-prokaryotes-no-plant-mito"` /
  `"organelles-prokaryotes-plant-fungi-diversity-test"`.** The old name was misleading: "nuclear"
  referred to prokaryote (bacteria/archaea) whole-genome inclusion via `nuclear_chrom_cap=1`, not
  eukaryotic nuclear DNA — no preset ever includes animal/plant/fungi nuclear DNA, since
  `get_kingdom_ref_config()` hard-overrides `nuclear_chrom_cap=0` for every eukaryote kingdom
  regardless of the base preset. Also made `"organelles-prokaryotes"` the new default `--ref-mode`
  across all subcommands that expose it (`metagenome`, `batch-metagenome`, `batch`), replacing
  `full`. This is confirmed behaviorally safe — `full` and the renamed preset are byte-identical
  for every taxon with a resolvable kingdom, since all 7 real kingdom branches hard-override every
  capacity field regardless of base preset; they only differ for the rare "unknown"-kingdom
  fallback — and consistent with this project's own real-world usage (17 of 18 historical scripts
  that ever set `--ref-mode` explicitly chose this preset; none ever chose `full`). Updated ~100
  references across `builddb.py`, `cli.py`, `mode_profiles.py`, and 8 test files (~110 test
  assertions/fixtures total).

- **Promoted `windows_rank_promote_threshold`'s default from `0.0` (disabled) to `1.2`.** This
  soft rank-promotion setting (`[summary]` config; zeroes the direct reads of taxa whose
  mean-windows-per-reference coverage is below the threshold so those reads float up to the
  nearest surviving ancestor instead of being hard-removed) has been used at `1.2` via an
  explicit `--config`/`config.toml` override in every benchmark and production run, continuously through every benchmark and production run. The evidence
  for `1.2` was already documented in `relic_lca.py`'s own code comment: ~60-66% of affected reads
  land at a true-positive ancestor (e.g. Eukaryota) rather than vanishing or landing on an FP
  ancestor, and no ground-truth taxa are affected at threshold ≤ 1.5 (it sits safely below where
  genuine broad-LCA taxa such as Rodentia naturally fall, ~1.4-1.5). A full custom `--config`
  override is no longer required to get this validated behavior — it is now the library default.
  Pass `--windows-rank-promote-threshold 0` (or set `windows_rank_promote_threshold = 0.0` in a
  `--config` TOML's `[summary]` section) to fully restore the old disabled behavior.

- **`fillet merge` no longer overwrites files silently (behaviour change for re-run scripts).**
  `fillet merge -o` used to delete an existing `--output` before reading the inputs, so
  `-o` naming one of the `--input` files destroyed that input and still reported success. It now
  refuses an existing `--output` unless the new `--overwrite` flag is passed, and always refuses an
  `--output` that is one of the inputs (same path, symlink or hardlink), even with `--overwrite`.
  The same input/output check now lives in `merge_viewer_dbs()` itself, so the GUI's "Save
  combined database" can no longer overwrite a source file either.
- **`fillet merge --stage alignment|screening` writes to the path you asked for.** The merged
  `.fillet` used to end up in `Libraries/<name>.fillet` under the output folder while the command
  (and the GUI merge wizard) reported success for `--output`; a merge into a source run's folder
  could also modify that run's own `.fillet` and `pipeline_runtime.json`. The pipeline now runs in
  its own `<name>_merge_work` folder beside `--output`, the result is moved to `--output`, and no
  source run is modified. The merge also stops with an error when a source MAF or query FASTA is
  missing (previously that sample was silently left out), when two inputs share a sample ID, or when
  the merged name equals a source sample ID. The GUI merge wizard no longer offers the Alignment
  stage for samples aligned against different LAST databases (it always failed for them).
- **`fillet export-unassigned` exports only genuinely unclassified reads.** It selected reads whose
  status was not exactly `assigned`, but classified reads carry appended annotation tags (e.g.
  `assigned;em_refined`), so on real data about 99% of the exported rows were classified reads. It
  now exports reads with assigned taxid `0`.
- **`fillet decompress --outdir` with a new folder no longer collapses a batch onto one file.**
  The folder is now created first, so each archive is restored under its own name. For both
  `fillet compress` and `fillet decompress`, an `--outdir` that names an existing file is now a
  clear error instead of a traceback.
- **`fillet batch --no-shared-db` refuses `--anchor-pull`, `--organelle-cap`,
  `--organelle-diversity-n` and `--barcode-per-locus-cap`.** Those only act on the shared-DB build,
  so with `--no-shared-db` they were silently ignored. `fillet metagenome --help` now says the same
  three overrides are unsupported there (they were already a hard error).
- **CLI help corrections.** `fillet batch --threads-per-sample` has no effect (`fillet batch` runs
  samples sequentially with the full `--threads`); it now defaults to unset and warns only when
  given. Help defaults for `--min-bitscore`, `--max-evalue`, `--min-aln-len`, `--min-pident`,
  `--min-read-len`, `--regional-prior-weight` and `--min-posterior-species/genus/family` now state
  the effective `default_config.toml` values. `--evalue` and `--max-target-seqs` on `metagenome`,
  `batch` and `batch-metagenome` now say what they actually do there (the pipeline always aligns
  with LAST and keeps MAF output: `--evalue` has no effect, and `--max-target-seqs` only caps
  alignments per read when chunked-DB MAFs are merged). Flags that had no help text on `batch`,
  `metagenome`, `batch-metagenome`, `workflow`, `run-align` and `run-blast` now have it, and the
  reference-selection flags of `fillet metagenome` are listed under the Stage 2 heading. The README,
  manual and Getting Started guide no longer describe per-sample concurrency for `fillet batch`.
- **GUI fixes.** The `__unclassified__` virtual branch, which has no per-sample breakdown, is now
  left out of every per-sample matrix chart (stacked bar, bubble, PCA, alpha diversity, rarefaction,
  sample correlation, box/violin, alongside the heatmap and PCoA) and of the Analysis CSV/R export,
  where it showed as all-zero rows; Bar, Pie and Rank-abundance still show it. The selection
  panel's quick-select actions no longer pick the virtual nodes. The taxon detail panel ranks
  per-sample authenticity tiers the same way as the tree (tier 0 "Rejected" no longer wins over a
  real tier), and the tree and detail panel show the badge of the sample holding the winning tier.
  Coverage and Damage PNG exports now report a failed save instead of failing silently.

## [1.0.0] — 2026-09-21

**This release is the end point of Fillet's classifier-tuning/optimization arc, not just the
three opt-in features listed below.** Every major RELIC-LCA mechanism has, by this point, been
built, production-validated against real and simulated data, and settled at a decided value
rather than left provisional: UniWeight, TAS scoring, length-weighted entropy pullup
(`length_pullup_alpha=0.2`), organelle-cap/diversity-n reference selection, family/subfamily-tier
hit-diversity dampening, composite-authenticity scoring, ecological plausibility via GBIF/palaeo
cross-referencing, the read-fate ledger, and the plant-mitochondrial-inclusion default. The three
new bundles below (UDG-treatment scoring, dataset on-ramps, barcode-per-locus-cap) are the last
items in that same validation stream — including a real negative result (barcode-per-locus-cap,
rejected after a production-scale test showed it regresses plant false positives), which is as
much a part of "settled" as the mechanisms that were kept. From v1.0.0 forward, further work
shifts from tuning the core algorithm to running and validating it against real, held-out
datasets at production scale.

### Added

- **`fillet download-nt` now auto-fetches NCBI's taxonomy dump too, and prints a ready-to-run
  `fillet build-kraken-db` command.** Previously `--nodes`/`--names` (`nodes.dmp`/`names.dmp`)
  required a separate, manually-run `fillet update-taxonomy` before `build-kraken-db` could be
  run — every user had to juggle three commands and reconstruct four file paths by hand.
  `download_taxonomy()` (`dbfetch.py`) is now the shared implementation behind both the
  standalone `fillet update-taxonomy` command and a new automatic step inside `download_nt()`
  (skippable with `--skip-taxonomy`; redirectable with `--taxonomy-outdir DIR`, default
  `<outdir>/taxonomy/`). `download_nt()` finishes by printing a copy-pasteable
  `fillet build-kraken-db` command with `--blast-db-dir`/`--nodes`/`--accession-index` already
  filled in from the run that just completed (`--db-dir` left as the one placeholder nothing can
  guess). `--nodes`/`--accession-index` are still always required, explicit inputs to
  `build-kraken-db` itself — neither is auto-discovered from `--blast-db-dir` — this change only
  removes the need to run a separate download command and hand-copy paths beforehand. New tests
  in `test_dbfetch.py` (`TestDownloadTaxonomy`, `TestPrintDownloadNtNextSteps`, plus
  `download_nt()` coverage for the new skip/outdir params) and `test_cli.py`
  (`TestDownloadNtCommand`, `TestUpdateTaxonomyCommand`); full suite 4,424 passed, 0 failed.
  Documented in `README.md`'s "Getting Fillet Ready" section, `FILLET_MANUAL.md` §6.11.4, and
  `docs/GETTING_STARTED.md`/`docs/INSTALLATION.md`.

- **Live TUI progress for all 4 DB-build/setup CLI tools** (`download-nt`, `build-nt-index`,
  `build-kraken-db`, `check-db`). Extends the existing `LiveBatchDisplay` (the same sticky-footer
  TUI `fillet batch`/`fillet metagenome` already use) to cover every previously-silent,
  multi-hour step in this tooling:
  - `build_kraken_db()`'s `krakenuniq-build --build` call moved from a blocking `subprocess.run()`
    to a `Popen`-based live parser (`_run_krakenuniq_build_live()`/`_parse_kraken_build_chunk()`,
    `dbfetch.py`) reading krakenuniq-build's own stdout — real percentages for jellyfish counting,
    `set_lcas`'s "Processed N sequences" pass, and the self-check `classify` pass; an honest
    elapsed-time-only display for `db_sort`, which has no internal progress signal to parse.
  - `download_nt()`/`build_nt_index_standalone()` drive a real percentage off `blastdbcmd -info`'s
    reported total-sequence count as `build_nt_accession_index()`'s accession-index rows stream
    in — previously just a log line every 10 million rows. `download_nt()` threads one continuous
    TUI across download → index build → integrity healthcheck → manifest write, rather than three
    disconnected tools.
  - `check_blast_db_integrity()`'s per-volume sampling mode (`_sample_accessions_per_volume()`)
    reports live `N / total volumes` progress, now wired into the standalone `fillet check-db` CLI
    command as well as `download_nt()`'s internal healthcheck call.
  59 new/updated tests across `test_dbfetch.py` and the new
  `test_batch_display_db_substage_progress.py`; full suite 4,414 passed, 0 failed. Documented in
  `FILLET_MANUAL.md` §6.8/§6.10, `README.md`'s "Getting Fillet Ready" section, and
  `docs/GETTING_STARTED.md`/`docs/INSTALLATION.md`.

- **KrakenUniq screening-DB build tooling: per-locus/bacteria capping knobs, `--no-work-on-disk`,
  a real crash fix, and NT-snapshot-date-driven manifests/naming.** Four follow-on additions to
  `fillet download-nt`/`fillet build-kraken-db` (see the "Rank-dropped-seed anchor-pull..." entry
  below for the tools' original introduction):
  - **Per-locus barcode cap + targeted bacteria genome cap.** Two independent adversarial-agent
    investigations into why the screening-DB build was projected to take weeks converged on the
    same real gap: the flat per-taxon `barcode_cap` lumps every marker gene (COI/16S/18S/ITS/
    etc.) into one undifferentiated bucket with zero gene-identity awareness, silently collapsing
    ~1-in-5 multi-locus animal taxa to a single retained locus — a real aDNA sensitivity risk (a
    damaged read overlapping the dropped locus shares no k-mers with anything retained for that
    taxon). New opt-in `RefModeConfig` fields, both set on the `"kraken-screening"` preset only:
    `barcode_per_locus_cap` (caps barcode candidates per distinct locus, via the existing
    `_classify_barcode_locus()` classifier, instead of one flat total) — a per-locus cap of 1
    measurably *beats* the current shipped flat `barcode_cap=5` default on locus-diversity
    preserved (1.365 vs. 1.256 mean distinct loci kept per animal taxon) while using ~32% fewer
    sequences and ~34% less bp, a genuine Pareto improvement, not a size-vs-sensitivity trade-off;
    and `bacteria_nuclear_chrom_cap_override` (a lower nuclear-genome cap specifically for
    bacteria/archaea, which are only ~14% of the screening library's sequence count but ~85% of
    its total bp under the normal `nuclear_chrom_cap=3`). **Follow-on fix (2026-09-11):**
    `_BARCODE_PATTERNS` only recognized 18 patterns while `_BARCODE_KW`'s broader
    eligibility keyword set already accepted several more real loci (ND2, D-loop/control region,
    and spelled-out synonym forms — rDNA, "ribulose", "maturase K", "tRNA-Leu", "internal
    transcribed spacer") — these fell through `_cap_key()` into one shared unrecognized-locus
    bucket, defeating `barcode_per_locus_cap`'s whole point (distinct loci silently competing for
    one slot again). Now recognized as their own distinct locus keys.
  - **`--no-work-on-disk`.** `build_kraken_db()` had hardcoded `krakenuniq-build --work-on-disk`
    unconditionally, carried over from an OOM crash history at the abandoned ~22TB unshrunk
    full-NT scale but never validated at the much smaller `--max-db-size`-capped tiers this tool
    actually ships. New `work_on_disk: bool = True` (`dbfetch.py`) / `--no-work-on-disk`
    (`cli.py`), defaulting to the exact prior behavior so nothing changes unless explicitly
    opted out. **Resolved 2026-09-09** with real production evidence (see the entry below): RAM-
    resident mode's `set_lcas` step ran ~66x faster per-sequence than the disk-backed default,
    when the resulting k-mer database comfortably fit host RAM — genuinely faster, not just
    possibly so, though the default is deliberately not flipped since this doesn't cover the
    case where the database doesn't fit.
  - **Real crash fix: `--jellyfish-bin` now passed explicitly.** The first-ever real end-to-end
    run of `build_kraken_db()` crashed immediately (`JELLYFISH_BIN: unbound variable`) —
    `krakenuniq-build`'s own `build_db.sh` (v1.0.4-4) references `$JELLYFISH_BIN` unguarded under
    `set -u`, and its own "default to plain `jellyfish`" fallback never fires when the flag is
    never passed at all. Present since `build_kraken_db()` was first written; every prior test
    only mocked the subprocess call, so this went uncaught until a real validation run hit it.
    Now resolved via `shutil.which("jellyfish")`, the same way `krakenuniq-build`'s own path is
    resolved, and passed explicitly.
  - **Real NT snapshot date derivation + auto-naming.** New `get_nt_snapshot_date()`
    (`manifest.py`) reads the real NT snapshot date from `blastdbcmd -db nt -info`'s own `Date:`
    metadata line rather than trusting a BLAST DB directory's name or today's date — both can
    silently diverge from the real underlying data (concrete example found during development: a
    directory named `2026-07-27` actually contained a snapshot dated `Jul 20, 2026` internally,
    a full week off). Falls back to a bare `YYYY-MM-DD` directory name only with a logged warning,
    otherwise raises `UnresolvableNtSnapshotDateError` rather than guessing. New
    `generate_kraken_db_name()` builds a `{prefix}_KrakenUniq-RefKingKeep_NT{date}_{suffix}`
    directory name from that real date; `build_kraken_db()` gains three new opt-in parameters
    (`auto_name_db_dir`, `db_name_prefix`, `db_name_suffix`; `--auto-name-db-dir`/
    `--db-name-prefix`/`--db-name-suffix` on the CLI), default off with zero behavior change
    unless explicitly opted into. The real snapshot date is now also used (best-effort, never
    blocks a build) as the build manifest's citable `build_id` date component instead of the
    build's own run date, so re-running against the same NT snapshot weeks later doesn't get a
    new ID date just because the build reran. Also fixes a real bug from the immediately
    preceding `work_on_disk` change: `build_kraken_manifest()`'s
    `build_parameters["work_on_disk"]` was hardcoded `True` regardless of the actual value used.
    **Second fix, found via a follow-on audit of this same manifest tooling:**
    `build_kraken_manifest()` is only ever called after `krakenuniq-build --clean` has already
    deleted `seqid2taxid.map`, so fingerprinting that file at manifest-write time always recorded
    `exists: false` — identically for a healthy build and for the catastrophic all-unclassified
    build this fingerprint exists to help diagnose. `build_kraken_db()` now captures the
    fingerprint before `--clean` runs and passes it through (`seqid2taxid_fingerprint` param).
  Each of the four additions above landed with its own new/updated tests across
  `builddb.py`/`dbfetch.py`/`manifest.py`/`cli.py`; full suite green throughout. Documented in
  full in `FILLET_MANUAL.md` §6.10–§6.11 and `README.md`'s "Getting Fillet Ready" section.

- **First real, full-scale production KrakenUniq screening database built and functionally
  validated (2026-09-09), resolving two previously-open questions above with real numbers
  instead of estimates.** A complete, correctly-mapped `kraken-screening` library (3,273,146
  sequences, no `--max-db-size` shrink, `work_on_disk=False`) built and confirmed **99.99%
  classified** (3,272,875/3,273,146) on its own self-check pass — the seqid2taxid.map fix above
  working end-to-end at real production scale, not just the earlier 3-sequence test. Final k-mer
  database: 738.5GB (not the "tens of TB" the `hpc` tier's docs previously estimated — that
  figure had wrongly conflated "no `--max-db-size` shrink" with "full-unfiltered-NT scale,"
  when `build_kraken_db()` always builds the already-reduced `kraken-screening` library
  regardless of tier). `set_lcas` finished in ~7h15m; peak RAM ~730GB (~0.99x the final DB
  size, confirming the ~1.01x ratio measured earlier at 1/72nd scale); peak post-`--clean` disk
  ~1.4TB (~1.9x, not the hoped ~1.2x — `--clean` doesn't actually remove the pre-finalization
  `database0.kdb` intermediate copy, a real if minor gap flagged but not fixed here).
  `KrakenBuildTier`'s `est_disk_gb`/`est_time` values for all three tiers, and the
  `--build-tier`/`--no-work-on-disk` CLI help text, are corrected accordingly. Database:
  `<kraken_db_dir>/KrakenUniq-RefKingKeep_NT2026-07-20/`. Documented
  in `FILLET_MANUAL.md` §6.10.1, §6.10.2, and §6.10.4.

- **Rank-dropped-seed anchor-pull, KrakenUniq screening-DB size reduction, and native DB build
  tooling.** Three related additions from a KrakenUniq-screening-gap investigation:
  `get_dropped_seed_taxids()`/`pull_anchor_seeds_for_dropped()` (`builddb.py`) generalize the
  validated Option 3A fix — when `filter_seeds_by_rank()` drops a coarse-rank KrakenUniq
  screening seed, pull back a small, bounded anchor reference set instead of leaving that taxon
  with zero representation (caps total anchors per dropped seed, not per descendant taxon, after
  an earlier per-taxon-cap design was caught via real-data validation pulling 35,000+ sequences
  for a single dropped seed). Now wired into opt-in (off by default) `--anchor-pull`/
  `--anchor-pull-max-per-seed`/`--anchor-pull-max-descendants` flags on `fillet batch` only —
  it requires the shared/group reference-database build that only `fillet batch` performs, and is
  not supported by the single-sample `fillet metagenome` path or by `batch-metagenome` (a hard
  error if passed to either). Defaults (`max_anchors_per_seed=8`,
  `max_descendants=100_000`) are grounded in one real production-scale spot check
  (Ontario/Crawford, 2026-09-04): 54.1% correct-clade recovery of previously-orphaned reads,
  12.1% cross-clade contamination — a real but narrow-scope data point, not yet broadly
  validated across all datasets/taxa. A new `"kraken-screening"` `--ref-mode` plus
  `fillet download-nt`/
  `fillet build-kraken-db` (new `dbfetch.py` module) let KrakenUniq's screening database exclude
  eukaryote nuclear genomes and predicted sequences — confirmed via a full pass over the NT
  accession index that these are ~76%/~6% of NT's total bp respectively, and unnecessary since
  KrakenUniq only does upstream species-level candidate narrowing in Fillet, never strain
  resolution — reusing the existing, already-shipped per-kingdom `RefModeConfig` branches rather
  than new filtering logic. Both new commands auto-generate a `fillet_manifest.json` build
  manifest (new `manifest.py`) recording build parameters,
  exclusions applied, tool/source versions, and file fingerprints. Resource-tier `--max-db-size`/
  `est_disk_gb` values are now derived from one real completed build (`kraken_mediumscale_test_v2`,
  ~1/72nd of full-NT scale: peak RAM ~1.01x and peak disk ~3.2x the final k-mer database size) --
  a grounded starting recommendation, not yet independently validated at each tier's own scale.
  Documented prominently (not buried) in
  `FILLET_MANUAL.md` §6.10, `README.md`, and both install docs: **Fillet (as of v1) does not
  support nuclear-genome-level resolution for eukaryotes** via the default screening database.
- **Kingdom-scoped `max_hits_per_family` cap** (`relic_lca.py`), an opt-in hit-filter cap
  analogous to the existing `max_hits_per_genus`, for the case genus capping can't reach — many
  *different* genera in one family each contributing a hit (e.g. *Calluna vulgaris*, a monotypic
  genus, sitting next to Rhodoreae's ~570 distinct genera). Has its own decoupled tie-break
  threshold (`family_soft_cap_tbf_fraction`, default 0.95) since the shared 0.80 threshold
  readmitted noise-level "ties" that weren't real ambiguity. A hard, ungated version of this cap
  measurably helped the Calluna case but caused a large regression elsewhere (*Megaloceros
  giganteus* FP +1,195% in one real test) by also suppressing genuinely informative sister-genus
  evidence within animal families — a structurally different mechanism (redundant same-study
  accessions vs. real biological ambiguity). Scoped via `family_cap_kingdoms` (default: plants
  only) so the cap can't touch kingdoms where it hasn't been validated.
- **Opt-in `"organelles-prokaryotes-no-plant-mito"` `--ref-mode` preset** to exclude plant
  mitochondrial references (`RefModeConfig.include_plant_mito`, default `True`, read only by the
  plants branch of `get_kingdom_ref_config()`; renamed 2026-09-11 from `exclude_plant_mito`
  default `False` — same behavior, inclusion-framed name/default to match the decision it encodes).
  Prompted by a real-sample check on LBL-1p-Shg-current: plant signal overall is tiny (0.18% of
  reads), but mitochondrial hits are the single largest category within that small pool (38.25%,
  ahead of chloroplast at 27.73%) — not obviously safe to assume negligible. Left included by
  default (re-confirmed on simulated data): a simulated panel
  (the Ontario algae/lichen component) depends on a real plant-mitochondrial reference, and
  nobody has yet turned the exclusion on for a real production run.
- Hatch-pattern channel (dots for TN, diagonal for conservative/near_TP/pTP, cross-hatch for
  unclassified) on `ScorecardPanel`'s stacked category bars (`simulation_explorer.py`), matching
  the convention already used in the offline comparison figures — a second, non-colour-dependent
  channel for categories otherwise easy to mistake for a similarly-shaded neighbour.

- **UDG-treatment-aware authenticity scoring.** New `udg_treatment` batch-metadata column
  (`none`/`full`/`partial`/`unknown`, default `unknown`, a true no-op for every existing dataset
  that doesn't set it) lets a library declare its uracil-DNA-glycosylase library-prep treatment so
  damage-based authenticity scoring can account for it correctly. `full`-UDG libraries (damage
  repaired at read termini) bypass `damage_mode` auto-detection and report the Damage spoke as
  `NaN` rather than a misleadingly-low score (GUI spoke-rendering for the NaN case deliberately
  deferred, not yet wired up); `partial`-UDG libraries prefer whichever damage-peak field remains
  informative after partial repair, and the composite-authenticity score's weights are
  redistributed accordingly for both `full` and `partial`. 10 new tests in `test_relic_lca.py`.

- **Dataset on-ramps: per-library skip flags for adapter-trim/merge/dedup.** Three independent
  tri-state batch-metadata flags — `skip_adapter_trim`, `skip_merge`, `skip_dedup` — let a batch
  row start further along the preprocessing pipeline for data that's already been
  trimmed/merged/deduplicated upstream (e.g. published datasets distributed post-processing),
  instead of requiring a workaround. All three default to `False` (existing behavior unchanged
  unless explicitly opted in). When both `skip_adapter_trim` and `skip_merge` are set,
  preprocessing short-circuits straight to the merged-read step rather than invoking
  fastp/AdapterRemoval2 needlessly. A guardrail warns when a BAM input is combined with an
  explicit `False` skip flag, since BAM inputs are typically already processed. 33 new tests
  across `test_batch.py`, `test_metagenome.py`, `test_preprocessing.py`.

- **`--barcode-per-locus-cap` CLI override for plant/fungi reference-DB building**, mirroring the
  existing `--organelle-cap`/`--organelle-diversity-n` pattern (`builddb.py`, `cli.py`). Opt-in
  only — defaults to unset/off for both the base `barcode_per_locus_cap` setting and its CLI
  override, with no code path that enables it implicitly. Built to test whether capping reference
  redundancy per DNA barcode/locus (matK, rbcL, trnL, ITS, etc.) would reduce plant false-positive
  rates; a real production-scale WEurope validation run subsequently showed enabling it at
  `cap=1` causes a net +10.86% region-wide plant false-positive regression despite helping one
  flagship taxon in isolation — **left off by default on the strength of that result**, the flag
  itself kept as opt-in infrastructure in case a gentler cap value is validated later. 30 new
  tests across `test_builddb.py`/`test_cli.py` (`TestBarcodePerLocusCapOverride*`,
  `TestSelectAccessionsByTierPerLocusBarcode`, `TestKrakenScreeningRefMode`).

### Changed

- **Sim-mode tree color palette re-derived from scratch** (via OKLab/CVD/contrast validation
  against the app's real dark tree-canvas surface, not hand-picked hex) after finding a real,
  undocumented collision: `FP_moderate_ancestral` (#ffe066) and `FP_severe_ancestral` (#e8c547)
  were both yellow, sitting next to `near_TP`'s yellow-green (#a8c93a). New palette: one green hue
  ordinal light→dark for TP_exact/TP_conservative/pTP, `near_TP` its own yellow-green hue,
  FP_moderate/FP_severe each split ordinal light→dark into species (concrete wrong-organism
  claim) vs ancestral (vague call), and TN moved to blue-violet, deliberately outside the
  green-to-red correctness spectrum. `near_TP` can't clear full separation from both its green and
  orange neighbours simultaneously — a real geometric constraint, not an oversight — mitigated by
  the existing legend/tooltip/label secondary encoding. Also wires the `fp_specificity()`
  species/ancestral axis into the 2 GUI pieces the original FP-categorization work stopped short
  of: the FP Explorer's magnets table now shows a Specificity column, and "colour by simulation"
  tree-node mode looks up a per-node dominant specificity before falling back to the base category
  color.

### Fixed

- **`fillet build-kraken-db` produced a non-functional database every time it ran, silently,
  until now.** `krakenuniq-build` normally auto-populates its own `seqid2taxid.map` from `.map`
  sidecar files its own `--add-to-library` mechanism writes — a convention `build_kraken_db()`
  never triggers, since it writes its own custom screening FASTA directly. The map came out as a
  literal empty file, so `set_lcas` got zero real taxid mappings for every sequence. Confirmed
  real via a full overnight end-to-end validation build (2026-09-07): completed with exit code 0
  in 15 hours and only surfaced the defect because `krakenuniq-build`'s own
  `database.report.tsv` self-reported "3,273,146 sequences unclassified (100.00%)" — every
  KrakenUniq screening database `build_kraken_db()` had ever produced before this fix carried
  the same defect, since builds were only ever checked via exit code and resource usage, never a
  real functional check. Fix: `extract_sequences_tier_sorted()` gains an `accession_taxid_out`
  parameter (mirrors the existing `subtype_out` pattern) so `build_kraken_db()` can write a real
  `seqid2taxid.map` itself, keyed on the exact FASTA header token `blastdbcmd` writes
  (`ACCESSION|taxid:N`); also drops `--taxids-for-genomes`/`--taxids-for-sequences` from the
  `krakenuniq-build` invocation (these assign new synthetic taxids layered on an existing real
  map — useless for a coarse screening DB, and they compounded the failure into an immediate "No
  ID mappings present!!" error when the map was empty). Adds a post-build sanity check
  (`_check_build_classified_sequences()`, new `KrakenBuildMappingFailedError`) reading
  `krakenuniq-build`'s own `database.report.tsv` and failing loud if more than 1% of the library
  comes out "unclassified" — the real functional-check gap that let this ship unnoticed in the
  first place. Validated against real `krakenuniq-build`/`classify` binaries (not just mocked
  subprocess calls): a tiny 3-sequence library now reports "0 sequences unclassified (0.00%)" at
  build time, and a real classification of a read correctly resolves to its source taxid. 29
  new/updated tests, full suite 4,396 passed. See `FILLET_MANUAL.md` §6.10.4. **Follow-on fix,
  found via a later audit of this same guardrail:** `_check_build_classified_sequences()` summed
  `database.report.tsv`'s clade-cumulative `reads` column (col. 2) instead of the exclusive
  `taxReads` column (col. 3) — most reads get counted again at every ancestor rank up to "root",
  inflating `total_reads` ~19.8x on a real production report, so the 1%-unclassified guardrail
  above only actually tripped above ~17% real failure. Now sums `taxReads`.
- **`fillet build-kraken-db`'s `--clean` step left a ~730GB stale intermediate on disk.**
  `krakenuniq-build --clean` does not remove `database0.kdb` (the pre-finalization copy of
  `database.kdb`) — confirmed via `stat` on a real production build that it survives as a
  byte-identical but separate-inode file, inflating post-clean disk footprint to ~1.9x the final
  DB size instead of the intended ~1.2x. `build_kraken_db()` now removes it itself immediately
  after `--clean` runs, once the post-build classification sanity check has already confirmed
  `database.kdb` (the file `--clean` is supposed to keep) is real and correctly built. 2 new
  tests.
- **`--nodes` taxonomy staleness now warns at launch time, not just at GUI-open time.** Several
  completed benchmark regions silently used a ~1-year-old NCBI taxonomy dump
  because a launch script pointed `--nodes` at a stale path — the mismatch was only ever surfaced
  later, via `ViewerDB.taxonomy_age_warning()`. `_load_tax()` now runs the same age check at
  launch time (shared via a new `taxonomy_age_warning_for_date()` helper) so a stale path is
  visible immediately in the run's own console output instead of silently propagating through a
  multi-day batch.
- **TN-weighted rollup bug in simulation and damage-curve GUI aggregation.**
  `aggregate_simulation_summary()` (`simulation_panel.py`) was weighting/dividing per-taxon
  `mean_tas`/divergence by raw `n_simulated` when rolling up across taxa, instead of each taxon's
  own eligible count (`n_simulated - n_TN`) the way `simulation.py`'s own per-taxon summary
  already does — found 2026-08-30 via a taxon (*Urocitellus parryii*, "up" scenario) with an
  unusually high 92.5% TN rate vs. 14-19% elsewhere, which distorted the aggregate. The same class
  of bug existed in `damage_panel.py`'s overlay-group averaging: merging per-sample damage
  patterns divided by the raw number of samples in a group, giving a 10-read sample and a
  50,000-read sample equal weight — a small, noisy sample's near-arbitrary rate estimates could
  visibly distort the merged curve. Both now weight by each contributing sample/taxon's own read
  count, with a plain-average fallback when no sample in a group has a usable count. Regression
  tests with hand-computed expected values confirm both fixes.
- Misattributed citation for the LAST substitution matrix
  (`nt_adna_deamination_aware.train`) removed from `README.md`, `CITATION.cff` and the
  manuscript drafts — it was incorrectly tied to an unrelated KrakenUniq database paper. The
  matrix is a custom substitution matrix developed for Fillet, a hand-edited derivative of
  `nt_adna_aggressive.train` with the C→T/G→A penalties manually reduced, and is no longer
  described as trained on ancient DNA. No functional change.

### Removed

- **`consensus_damage_dampening` (experimental, was off by default) removed after real-data
  A/B validation showed no benefit.** Introduced in `ac6ee0b` (2026-08-24) to address a
  theorized "Fork 1" mechanism: damage-adjusted bitscore credits every terminal C→T(5')/
  G→A(3') mismatch uniformly, so on a crowded congener reference panel a real deamination
  event at a position the whole genus shares can manufacture bitscore ties across several
  sister references at once. The fix only credited a terminal mismatch when it was
  discriminating (≥1 other candidate hit for the same read covered that exact position with
  a different reference base). Validated 2026-09-01 via a controlled classify-only rerun of
  all 7 Yukon Fork1 libraries (dampening on vs. the main batch's own dampening-off results,
  identical inputs/alignments) — recall was unchanged in every library, and FP_moderate+
  FP_severe was flat in 3/7 and modestly worse in the other 4 (up to +485 reads), never
  better, in any library. Divergence showed the same flat-or-slightly-worse pattern.
  Conclusion: the theorized mechanism doesn't translate into a measurable real-world benefit
  as implemented, so the config flag, its two supporting methods
  (`_consensus_qpos_refbase_map`, `_consensus_damage_adjusted_bitscore`), and their dedicated
  regression tests were removed rather than left as disabled dead code. **Not recommended**
  if anyone considers resurrecting this from git history without new evidence.

### Docs

- **README's flagship benchmark table reworked and re-sourced.** Fillet's own row was stale,
  from an earlier version (TAS 0.918, recall 0.935, 870,520 classified reads); replaced with the real
  `garg_up_bac_euk_damage` final-gated result (TAS 0.896, TAS-FN 0.721, recall 0.907, divergence
  0.012). All 6 rows (Fillet, MEGAN, aMeta-MALT, HoLi, MALT, Kraken2) are now sourced consistently
  from `taxonomic_accuracy_score.py`'s own `classifier_tas_summary.csv` — previously only Fillet's
  row used this, and the other classifiers' rows had drifted from it (HoLi's TAS in particular was
  stale at +0.305 vs. the real −0.140 for this scenario). Table columns switched to
  TAS/TAS-FN/Recall/Divergence with a direction (higher/lower is better) explained for each, and a
  simplified version of `fig5_simulated_read_fate.png` (external classifiers unchanged, only the
  current Fillet variant kept) added below the table (figure in
  `docs/assets/`).

- **Documented why plant-mitochondrial references stay included by default**
  (`include_plant_mito=True`, unchanged) in `builddb.py`, `cli.py`, `FILLET_MANUAL.md`, and
  `README.md`. Real read-level investigation confirmed the mechanism: a competing plant-mito LCA
  hit keeps ambiguous chloroplast-origin reads pinned at a safe, higher taxonomic rank; excluding
  plant-mito removes that competing hit and measurably increases plant false positives. Not a
  behavior change — this codifies and explains a default that was already correct.

## [0.10.5] — 2026-08-19

### Changed

- **Animal organelle reference selection now diversity-selects instead of taking a flat
  top-N-by-length.** `get_kingdom_ref_config()`'s animals branch raises `organelle_cap`
  3→15 (candidates fetched per taxon) and sets `organelle_diversity_n=8` (candidates
  actually kept, chosen by `diversify_organelles_per_taxon()`'s greedy MinHash selection
  for mutual dissimilarity rather than by length). Root cause: plain top-N-by-length
  selection systematically discards true-positive accessions when a taxon has many
  near-identical-length organelle depositions — the length tie-break becomes essentially
  arbitrary. Traced during the WEurope FP investigation to a real *Megaloceros giganteus*
  false negative, where the one simulated-true accession lost every length tie-break
  against 19 other near-identical-length congener depositions and never made it into the
  database. Scoped to animals only (validated against real data); plants (mito-exclusion
  is a separate, still-pending decision), fungi, and Protists/Other Eukaryotes are
  unchanged (`organelle_diversity_n=0`, inactive). The diversity-selection mechanism
  itself already existed (`diversify_organelles_per_taxon()`, previously wired only into
  the mini-DB build path) — this change is what activates it for real production builds
  (both `builddb.py`'s chunked path and `batch.py`'s `_build_shared_db()`), plus a new
  `_KINGDOM_REF_CONFIG_VERSION` fingerprint so `--resume` correctly detects this class of
  config change and rebuilds rather than silently reusing FASTA output extracted under
  the old caps.
- **`--last-m` (LAST's max seed matches per query position) now defaults to `1000` for
  `fillet metagenome`/`fillet batch`/`fillet batch-metagenome`** — LAST's own default of 10
  was found to silently exclude a read's own correct-species candidate at conserved loci
  shared by many congeners (e.g. cervid mitochondrial rRNA), before it ever reaches
  classification. A controlled test on simulated benchmark data (WEurope: identical run, identical
  reference DB, only `--last-m` changed) confirmed raising it to 1000 cuts region-wide
  false-positive burden by ~85%, with TAS and recall both improving; a single-species Yukon
  sample tested the same way showed a smaller FP reduction (~72%) at a small TAS cost rather
  than a gain, so the benefit scales with how densely congeneric the sample's community is.
  Pass `--last-m 10` to restore LAST's original behavior. Unchanged for `fillet bait-eval`,
  which already defaulted to 1000 for its own, separate reason.

### Fixed

- **Minus-strand LAST hits stored `qseq`/`sseq` in the wrong orientation relative to the
  already-correctly-mirrored `qstart`/`qend`.** `iter_last_maf_hits()` parsed the MAF
  block's raw query/subject text without reverse-complementing either string for
  minus-strand alignments, even though `_maf_coords_to_blast()` already correctly mirrors
  the coordinates to BLAST convention — the sequence strings and coordinates disagreed on
  orientation. This flips which end of a minus-strand read the damage-detection functions
  (`_terminal_ct_counts()`/`compute_read_damage()`/`_best_hit_damage()`) treat as the 5'/3'
  terminus, since they read `qseq[:n_term]`/`qseq[-n_term:]` directly. Fixed by
  reverse-complementing both `q_text` and `s_text` together (never one alone — that would
  break valid base-pairing between them) whenever `q_strand == "-"`. Investigated whether
  Fillet's damage-mode calibration had silently absorbed this bug's effect: low risk in
  current production, since the one gating decision that consumes per-read damage output
  is mathematically insensitive to which physical end is scored wrong (a symmetric
  terminal-window check). 2 new regression tests confirm correct orientation and correct
  5' C→T detection post-fix.
- **`read_assignments.tsv`'s `read_sequence` field could show the wrong physical read's
  sequence** whenever ART/gargammel simulated reads legitimately shared one coordinate-derived
  read ID (independently-resampled PCR-duplicate reads) — every group sharing that ID
  silently got whichever sequence `read_fasta_records()`'s plain dict happened to retain last,
  not its own. Fixed via a new collision-safe `read_fasta_records_multi()` plus FIFO-consuming
  sequence resolution in `classify_groups`/`classify_groups_with_em`. Does not affect
  classification correctness (each physical read's alignment/scoring was always independently
  correct) — only the displayed/re-exported sequence for affected reads.

### Added

- **Simulation scoring now grades a wrong call's specificity, not just its taxonomic
  distance.** New `fp_specificity()` in `simulation.py` classifies every `FP_moderate`/
  `FP_severe` read as `"species"` (the called taxid is genus-rank-or-more-specific — a
  concrete, actionable organism claim someone could misread ecologically) or `"ancestral"`
  (family-rank-or-broader/unranked/clade — too vague to carry any specific claim, mild
  regardless of how taxonomically distant it is). Orthogonal to and fully additive on top
  of the existing distance-based severity ladder: `categorize_call()`'s own
  category/recall/divergence/tas outputs are unchanged. Threaded through the full stack —
  `ReadScore.fp_specificity`, `TaxonSimSummary`'s new `n_FP_{moderate,severe}_
  {species,ancestral}` sub-split fields (always summing to the existing
  `n_FP_moderate`/`n_FP_severe` totals), TSV output (`read_assignments`/simulation-summary
  writers in `cli.py`), the `.fillet` SQLite schema (bumped to `SCHEMA_VERSION = 6`, with
  backward-compatible `ALTER TABLE`/column-add migration for older files), and the GUI
  (Simulation Explorer's stacked-bar scorecard now shows 4 FP buckets instead of 2;
  `SimulationBreakdownPanel` gained 4 matching columns).
- **Final-gated per-read classification output** (`{sample}.final_classifications.tsv`,
  written alongside the existing `read_assignments.tsv`): resolves what a read's raw
  classification collapses to after `summarize_assignments()`'s taxon-level authenticity/
  stacking filters run — i.e. what the GUI/taxon_summary actually shows for that read, not
  the raw pre-filter algorithm output. `--simulation` mode now also writes a second,
  final-gated TAS/recall/FP scoring pass (`{prefix}.simulation_reads_final.tsv`/
  `{prefix}.simulation_summary_final.tsv`) alongside the existing raw one, so pre- vs.
  post-filter comparisons stay possible (useful for judging whether taxon-level filters
  themselves are well-calibrated).

## [0.10.4] — 2026-08-12

### Fixed

- **`run_pipeline()`'s merged-replicate (`.fltmerge`) output path used a name it never
  imported.** `_DIR_LIBRARIES` is a real constant (`metagenome.py`), correctly imported in
  `cli.py`, but `run_pipeline()`'s own local `from .metagenome import (...)` never listed it
  alongside `_DIR_MERGED`/`_DIR_COMPS` — would raise `NameError` the first time that code path
  actually ran (requires 2+ successfully-completed samples in the same `merged_sample`
  metadata group, a real but uncommonly-exercised combination). Caught by a newly-added ruff
  config (`F821`, undefined-name). Fixed with a one-line import addition; added an AST-based
  regression test (verified it actually catches the bug — fails on the pre-fix code with the
  right message, passes after).

Also suppressed one confirmed ruff false positive in `builddb.py` (`kmer_groups`, `UniqWeight`
build path) with an explanatory `noqa` — pyflakes gets confused by a `del` later in the same
loop; confirmed via a minimal repro that the real pattern runs correctly. No behavior change.

## [0.10.3] — 2026-08-12

### Fixed

- **`psutil` was used but never declared as a dependency.** `benchmarking.py` imports it
  unconditionally at module level, and `batch.py` has an unconditional, module-level import
  from `benchmarking.py` — so `fillet batch` (one of the most commonly used commands) would
  crash on any genuinely fresh install lacking `psutil`, not only when `--benchmark` is passed.
  Went unnoticed because the development environment already had it present as an undeclared
  transitive dependency of something else. Added `psutil>=5.9` to `dependencies`.

## [0.10.2] — 2026-08-12

### Changed

- **`entropy_pullup_enabled` now defaults to `True`.** Species-pooled entropy already fixes
  the failure mode raw per-taxon entropy had: it couldn't distinguish "genuinely ambiguous
  background noise" from "a real organism with many well-sequenced close relatives in NT" —
  e.g. *Canis lupus* has higher entropy than target false-positive genera like *Spermophilus*/
  *Marmota* purely from reference density, not ambiguity. With pooling on, pullup reduces
  FP_moderate/FP_severe and never increases per-read divergence in any tested scenario (9
  scenarios A/B tested) — pulling a call up to a true ancestor of the correct taxon is
  divergence=0 by construction. The only residual cost is a small mean_TAS dip (~0.006–0.01),
  confined to bacteria-heavy/multi-organism scenarios.

### Fixed

- **Reference-building `blastdbcmd` calls could misreport benign duplicate-sequence
  submissions as database corruption.** `_fetch_sequences_by_accession`, `build_barcode_index`,
  `write_organelle_ref_index`, and the accession-integrity checker's own low-level helpers all
  queried without `-target_only` — when an accession's sequence is byte-identical to other
  GenBank submissions (a common, benign occurrence, e.g. duplicate deposits from the same
  study), blastdbcmd returns every accession sharing that record, not just the one requested.
  Existing set-membership validation (correctly guarding against genuine corruption) then
  flagged those extra, legitimate siblings as "corrupted BLAST database volume" and excluded
  them — a false positive, not a real defect. Confirmed via direct testing against a real NT
  snapshot: two independent real-production accession samples reproduced this at 100%, and a
  fresh, checksum-verified redownload from NCBI reproduced the identical behavior, ruling out
  local corruption. All five call sites now pass `-target_only`.
- **Gene-level "complete sequence" titles could be wrongly promoted to Tier 1.**
  `classify_sequence_tier()`'s organelle-keyword + "complete sequence" check matched a bare
  substring, promoting a single gene's complete sequence (not the whole organelle's) to the
  cap-scarce top reference tier — e.g. a tRNA-Cys clone fragment, or a single "5S ribosomal RNA
  gene, complete sequence; chloroplast" record. Affects ~517,000 NT records database-wide (only
  ~2% of matches were genuinely whole-molecule titles). Fixed with a structural check requiring
  the organelle keyword directly adjacent to "complete sequence"
  (`_ORGANELLE_WHOLE_COMPLETE_SEQ_RE`); "complete genome" needed no fix (already clean).
  Existing calibration constants re-verified unaffected.

### Docs

- `FILLET_MANUAL.md` §6.3's RAM-scaling table corrected with re-verified conservative/realistic
  per-taxon-cap numbers; Tier-1 row updated to describe the adjacency fix above.

## [0.10.1] — 2026-08-08

### Fixed

- **Simulation scoring silently dropped reads with colliding read IDs.** Gargammel/ART generates identical read-ID strings for multiple physically distinct reads whenever simulated depth is high relative to reference diversity (e.g. one Yukon `garg_up` read ID covered 9 genuinely different sequences) — `score_reads()`'s ground-truth and called-taxid loaders both built plain `{read_id: value}` dicts, silently collapsing colliding reads to a single last-write-wins survivor. Measured up to 92.6% of a scenario's true simulated population never scored as anything, worst for low-diversity/high-depth scenarios; `read_assignments.tsv` itself was never at fault. Fixed by scoring every row of `read_assignments.tsv` independently (new `score_simulation_from_read_rows()`/`score_dedup_dropped_as_tn()`/`resolve_accession_set()` in `simulation.py`), resolving each row's own true taxon from that row's own read ID rather than through a collapsing dict — colliding IDs always share the same embedded accession by construction, so no cross-file read-order assumption is needed (confirmed unsafe: 41.6% adjacent-position inversion between `dedup.fasta` and `read_assignments.tsv`, since LAST's parallel chunking reorders reads). Wired into both `fillet score-simulation` and the inline `--simulation` pipeline hook. Also fixes a related SQLite-persistence bug where `simulation_truth.read_key` had no per-row index and would have re-collapsed the now-row-preserved data on write.
- **GUI: Simulation-truth legend swatch frozen to a hardcoded color.** `ColorLegendPanel` hardcoded its "not a simulated taxon"/"no reads" swatch as a literal hex string instead of reading the live `C_BORDER` color object that `_metric_color()` actually paints those nodes with — under a non-default theme or custom border color, the tree recolored correctly while this one legend swatch stayed pinned to the old default. Invisible under the default theme, which is why it went unnoticed. The core simulation-mode coloring/ancestor-rollup logic itself was independently re-verified correct against all 7 real Yukon `.fillet` files.

## [0.10.0] — 2026-08-08

Two months of work since the 0.9.0 beta: the read-fate ledger (per-read pipeline
history, closing a previously-invisible zero-alignment population measured at
10-22% of preprocessed reads on real data), graduated + per-sample ecological
plausibility with a bundled offline palaeo-occurrence database, `fillet bait-eval`
for hybridization-capture panel design, several real reference-database
construction fixes (RefKing tiering leaks, organelle "partial genome"
exclusion), the v0.9 output-layout reorganization, and a large round of GUI
fixes (Simulation/FP Explorer, Community Analysis tab, damage/coverage panels).
See below for the full itemized list.

### Added

**Read-fate ledger: `fillet metagenome/batch/batch-metagenome --read-ledger`, `fillet read-fate --rebuild-ledger` (2026-08-07)**
- New `--read-ledger {off,compact,full}` flag: writes `{sample}.read_ledger.csv.gz` to `Analyses/<sample>/` — one row per input read, spanning preprocessing → screening → alignment → hit filtering → RELIC-LCA → post-classification taxon filters, with a single `final_fate`/`fate_stage`/`decision_maker`/`decision_detail` naming exactly what happened and why. `compact` tier (default when enabled) omits raw alignment evidence; `full` adds the verbose tree-walk trace and per-hit evidence JSON (measured ~7x larger gzipped). Off by default.
- Turning the ledger on automatically enables closing the invisible zero-alignment population (see above) and the preprocessing/screening per-read capture  it's built from — no separate flags to remember.
- A manifest (`{sample}.read_ledger.manifest.json`, also mirrored into the `.fillet` SQLite database's new `read_ledger_manifest` table) records the tier, row count, sha256, and the same reconciliation block the funnel already computes, so the ledger can be sanity-checked without re-deriving anything.
- `--read-ledger-format {csv.gz,tsv.gz,csv,tsv}` controls compression/delimiter independently of tier. `--read-ledger-in-db` additionally loads the full ledger into a `read_ledger` table in the `.fillet` database for GUI random-access drill-down (off by default — `.fillet` is the shareable/compressible artifact; a multi-GB ledger inside it by default would work against `fillet compress` and collaborators).
- Degrades gracefully throughout: any per-stage tracking file that doesn't exist for a given run (e.g. `track_read_fate` was off, or an older run predates this feature) simply yields blanker rows for that population rather than failing the whole build.
- `fillet batch`'s end-of-run summary now reports how many samples got a ledger, alongside `read_fate_report.txt`.
- New per-sample read-stage reconciliation accounting (`n_raw`/`n_after_trim`/`n_after_adapter`/`n_after_dedup`/`n_in_maf`/`n_assignment_rows`/`n_unaligned`/`balances`), written to both `pipeline_summary.json` and a new `read_stage_reconciliation` table in the `.fillet` SQLite database. `fillet batch`'s end-of-run summary now prints a loud `RECONCILIATION MISMATCH: N reads unaccounted` line whenever any sample's invariant fails, instead of the mismatch being silently buried in a file nobody opens.
- That invariant makes a real, previously-invisible gap measurable: reads that pass preprocessing but never produce a single LAST alignment block have never had a row anywhere in Fillet's output — measured on real Yukon samples at 10-22% of all preprocessed reads, roughly 20x the size of the `unclassified:no_candidate_hits` population that *is* reported. `fillet classify --emit-unaligned-reads` (off by default, requires `--query-fasta`) closes this: those reads now get a real `read_assignments.tsv` row with a new, distinct status (`unclassified:no_alignment`) instead of vanishing. This is deliberately kept separate from the pre-existing `unclassified:no_candidate_hits` status (a read that *did* align but failed hit filtering) — conflating the two previously made "why did this read have no taxon" undiagnosable for a large, silent slice of every run.
- `--emit-unaligned-reads` changes `reads_unassigned`/`pct_assigned` when enabled (previously-invisible reads are now counted), so it defaults off to keep those numbers comparable to prior runs; not yet exposed on `fillet metagenome`/`fillet batch` (only the lower-level `fillet classify`) pending the full read-fate ledger export landing in a later phase.
- `read_assignments.tsv` gains two columns, `hit_filter_reason`/`hit_filter_breakdown`, giving the *exact* reason a read's hits were all rejected (`min_bitscore`/`max_evalue`/`min_aln_len`/`min_pident`/`min_qcov`/`min_read_len`/`max_read_len`/`unknown_taxid`) instead of `fillet batch`'s prior best-effort approximation from the best hit's fields alone (which couldn't see e-value or unresolved-taxid rejections at all). `fillet batch`'s summary now uses the exact column automatically once every sample has it, dropping the "(approximate)" label.
- New internal `preprocess_reads(..., track_read_fate=True)` (not yet CLI-exposed; wired through `run_metagenome_pipeline`/`AlignClassifyConfig` ready for a later phase) captures, per preprocessing run: fastp's own internal drops (`--failed_out`, previously sent to `/dev/null`) with their raw sequence and exact reason; the specific adapter pattern/offset/mismatch count for every adapter-remnant drop (previously discarded with no detail at all); which duplicate a dedup-dropped read matches plus its sequence (previously just a bare read name); and a per-read origin manifest recording which source file (merged/R1/R2/AdapterRemoval2 singleton) each read in the final FASTA came from. A retroactive-recovery helper (`fillet.read_ledger.reconstruct_preprocess_drops()`) recovers adapter-remnant and dedup drops (read ID + sequence) for runs made *before* this tracking existed, from files `preprocess_reads()` already leaves on disk — no re-run required.
- `dedup_fasta()`'s internal duplicate-detection set switched to a blake2b-digest key (from holding every unique sequence in full) — this reduces memory at scale in addition to enabling the new duplicate-tracking above; verified byte-identical dedup output against the prior implementation on a randomized corpus.
- **Fix, independent of the tracking above**: AdapterRemoval2's "singleton" output (one mate discarded, the other mate survived intact) was never read by Fillet at all — those reads were silently lost from every downstream output. Found while auditing AdapterRemoval2's own output files for the ledger; now always appended to the trimmed FASTA regardless of whether read-fate tracking is enabled, since this is a correctness fix for real read loss, not new tracking.
- Screening (KrakenUniq/Kraken2) per-read output is also now retained when read-fate tracking is on — previously discarded entirely for Kraken2 (hardcoded `/dev/null`, zero per-read support at all) and thrown away after being distilled into a dropped-only summary for KrakenUniq. Both tools' internal reference of which reads Kraken called which taxid, and at what confidence, is preserved gzipped for later use — reminder: screening is still informational-only and never gates which reads reach classification.
- New `fillet read-fate --rebuild-ledger` builds a ledger for a run that's already finished, from whatever's already on disk — no re-run required. Works even for runs made before `--read-ledger` existed at all: recovers adapter-remnant/dedup drops via `reconstruct_preprocess_drops()` (read ID + sequence only — pattern/offset/mismatches and duplicate-of detail aren't derivable after the fact), and always closes the zero-alignment population from `dedup.fasta` vs. `read_assignments.tsv` alone (no MAF join needed — that population was never MAF-derived in the first place). Automatically prefers a run's real per-read tracking files over retroactive reconstruction whenever they exist (e.g. `track_read_fate` was on but a ledger was never built) — reconstruction only fills in whichever category, if any, lacks a real file. `--ledger-tier {compact,full}`/`--ledger-format {csv.gz,tsv.gz,csv,tsv}` match the live `--read-ledger`/`--read-ledger-format` flags. Discovers every sample under `Libraries/*.fillet` when `--sample` isn't given, and keeps going past a per-sample failure (reported individually) rather than aborting the whole batch. Subsumes what would otherwise have been a separate `--export-ledger` flag — a live run and a retroactive rebuild converge on the same manifest shape either way.
- GUI: **Analysis → Read Fate → Open Ledger…** opens a per-read drill-down into the selected sample's ledger, searchable by `read_id`/`ledger_key`. Reads straight from the `.fillet` database's `read_ledger` table when `--read-ledger-in-db` was used (now indexed on `read_id` for this), else streams the ledger file on disk directly — never loads a full multi-GB ledger into memory either way.
- Documented in `FILLET_MANUAL.md` §13.4.1 (new), §10.4/§10.6 output listings, and `README.md`'s output-artifacts table.

**v0.9 output layout: close the flat-per-sample-file gap + new `Benchmarks/` folder + Libraries/-nested Batched-Compare/Merged-Replicates (2026-08-07)**
- `fillet batch`/`fillet metagenome` now route `read_assignments.tsv`, `taxon_summary.tsv`, `filter_removals.tsv`, `plausibility_audit.tsv`, `viewer.html`, and `viewer.json` into `Analyses/<sample>/` (they previously stayed flat at the batch root, unlike every other per-sample output — only the `.fillet` database itself got moved into `Libraries/`). A bare `fillet classify` call (no batch/metagenome orchestrator) is unaffected and keeps the old flat behavior.
- New `Benchmarks/` folder holds `--benchmark`'s CSV/summary/context/dashboard plot and any simulation/TAS cross-classifier comparison output, replacing an ad hoc `comparison/` (singular) convention from a manual benchmarking session — kept as a fallback lookup for existing runs. Distinct from `Libraries/Batched-Compare/` (see next item), which stays reserved for `.fltcomp` combined-library merges.
- `Comparisons/` renamed `Batched-Compare/` and, along with `Merged-Replicates/`, moved to nest under `Libraries/` instead of sitting at the top level — both are library-family artifacts (combined-library merges, pre-LCA replicate-merge working files), not independent top-level concerns.
- `RunData/`'s vestigial numbered-directory scheme (`RunData/01_sample/`, holding only a `screen_taxids.txt` resume-cache file, alongside the real non-numbered `RunData/sample/` every batch run also created) removed at the source — `batch.py` now reuses the same non-numbered path directly, so every future run only ever creates one directory per sample.
- `fillet migrate-output` extended to apply all of the above to already-completed pre-this-fix runs (`--dry-run` supported, same copy-then-unlink-only-on-success pattern as its existing `.viewer.sqlite`→`.fillet` migration; never overwrites a file that already exists at its destination).
- See `FILLET_MANUAL.md` §10.6/§12.5.

**`fillet bait-eval` — hybridization-capture bait panel evaluation (2026-08-06)**
- New command: imports a FlyForge bare-bait FASTA (no T7/amplification-primer sites) and runs every bait through the real fillet pipeline shape — Kraken[Uniq] screening → subset LAST database → `lastal` alignment → RELIC-LCA — pointed at the full NT database rather than a curated small reference, to evaluate on/off-target hybridization-capture specificity.
- Uses a bait-tuned classification profile (`fillet.baiteval.bait_eval_config()`), deliberately different from real-sample defaults: no damage-aware scoring matrix (a synthetic bait is not aDNA), and looser identity/candidate-inclusion floors (`min_pident` 80→65, `top_bitscore_fraction` 0.80→0.60, `min_bitscore` 40→20) reflecting that hybridization capture tolerates real sequence divergence a forensic-confidence species call should not. Kraken's own screening thresholds are similarly loosened (`--min-kraken-reads 1`, `--min-kraken-unique-kmers 20`) since each bait is its own one-read "sample."
- Two independent dimensions reported per bait, never collapsed into one score: (1) taxonomic distance to its own intended target via `fillet.simulation.categorize_call()` (TP_exact/near_TP/.../FP_severe), and (2) a capture-competition margin — does any kingdom outside the resolved target panel (bacteria, archaea, fungi, plants, animals, other eukaryotes, viruses) score close to or better than the bait's best hit within the target panel, computed directly from each bait's raw unfiltered hit list, since real environmental bacterial/fungal DNA routinely outnumbers an ancient target by orders of magnitude in a real sedaDNA extract.
- Baits broadly conserved across the target panel's own species are never penalized (still useful for whole-genome assembly) — only competition from kingdoms outside the panel counts against a bait.
- Target-panel provenance resolved automatically from each bait's own FlyForge-tiled ID via the NT accession index, or explicitly via `--target-taxa` for references not yet in NT; resolved target taxa are always seeded into the subset LAST database directly so a target's own competition check is never silently empty.
- 5-tier recommendation (`target_specific`/`borderline`/`off_target_risk`/`off_target_dominant`/`target_unresolved`) from a default 10% relative margin buffer (`--margin-threshold`), plus a round-trip `{prefix}.keep_baits.fa` in the exact bare-bait format FlyForgeAudit's `opool` mode accepts.
- **Fix (same day, before first real validation completed)**: screened taxa are now always rank-filtered (`--max-seed-rank`, default `family`) before the subset LAST DB is built, regardless of `--min-kraken-reads`. KrakenUniq/Kraken2 report rows are clade-cumulative, so a low `--min-kraken-reads` alone let an overly-broad ancestor (root/superkingdom-level) pass screening and get BFS-expanded to its full descendant clade — confirmed live against the real bear-mitogenome validation panel, where an unfiltered "root" seed drove a 2.8-million-taxid extraction that ran 12+ hours with zero output before being caught and killed.
- See `FILLET_MANUAL.md` §13.7.

**Per-sample ecological plausibility for `fillet batch` (2026-08-03)**
- `fillet batch`'s metadata sheet's existing `latitude`/`longitude`/`age_BP` columns (previously display-only) now automatically drive per-sample ecological plausibility: any row with both latitude and longitude gets its own plausibility table built and cached from its own coordinates, rather than one `--regional-taxa` file forced across a batch that spans different regions.
- Three new optional metadata columns tune this per row: `eco_precision` (mirrors `--precision`, default `site`), `eco_radius_km` (mirrors `--radius-km`, overrides `eco_precision`), `eco_taxa` (comma-separated, default `animals,plants`).
- New `plausibility.build_sample_plausibility()`: generates (or reuses a cached copy of) a table keyed by a rounded (lat, lon, age, radius, taxa) tuple under `~/.cache/fillet/plausibility/per_sample/` (override with `--eco-cache-dir`) — samples sharing a site/age only pay the GBIF/palaeo query cost once.
- A row with no latitude/longitude falls back to the batch's global `--regional-taxa` (if any), exactly as before this feature; a malformed coordinate or a failed per-sample query degrades the same way (warning + fallback) rather than aborting the batch.
- `--no-per-sample-plausibility` restores the old whole-batch-shared behavior.
- Currently `fillet batch` only — `fillet batch-metagenome`'s leaner metadata sheet has no latitude/longitude columns, a separate follow-on.
- See `FILLET_MANUAL.md` Section 13.2.8.

**Graduated ecological plausibility + built-in offline palaeo database + point/precision input (2026-08-03)**
- `fillet plausibility` now accepts `--point lat,lon --precision {precise,site,local,region}` (or `--radius-km` for exact control) as the primary way to specify a sample's origin, converting to a search bounding box automatically — no more hand-computing `minLon,minLat,maxLon,maxLat`. `--bbox` still works directly for reproducing a specific published study area. `--precision` radii are deliberately generous (`precise`=15km, `site`=60km, `local`=200km, `region`=600km) to account for palaeo/occurrence databases' own real sampling-density bias — an underrepresented area isn't the same as a genuinely absent species.
- Plausibility scoring is now graduated across three concentric geographic tiers (native / regional-buffer / continental-broad, default weights 1.25 / 0.875 / 0.55) instead of a flat yes/no — a taxon found just outside the tight native window no longer reads identically to one found on the other side of the world. A taxon confirmed in multiple tiers keeps its best.
- Species/subspecies-rank calls are now also matched against descendant taxon names in a curated `--regional-taxa` table (e.g. a table listing only a specific subspecies still confirms the parent species-rank call).
- A new bundled offline Quaternary (~2.6 Ma-present) palaeo-occurrence database (6 sources — PHYLACINE, PBDB, FosSahul, Neotoma, USGS Packrat Midden, MEGA14C, ~200k records) now serves as an automatic fallback whenever live GBIF/FlyGuide queries are unavailable, and supplements live results the rest of the time (a live query always wins over the built-in database for the same taxon; `--no-builtin-db` disables it, `--builtin-db-path`/`FILLET_PALAEO_DB` point at a specific copy). Not yet bundled inside the pip-installed package itself — see `FILLET_MANUAL.md` §13.2.5 for current packaging status and how to build your own copy with `tools/build_palaeo_db.py`.
- New taxonomic-group coverage-density safeguard: a chronically undersampled group in a given region (e.g. fish/reptiles at high latitude) now reads as "not enough information," not "confirmed absent," before either of the two experimental implausibility gates can act on it.
- New Plausibility Audit GUI tab + `<prefix>.plausibility_audit.tsv` export: a full record of every taxon flagged by `enable_organelle_gap_filter`/`enable_eco_implausibility_filter` (both off by default), including cases where the taxon was flagged but still survived to reported output — nothing is ever silently dropped.
- The packaged default `regional_prior` scoring exponent was raised from 0.35 to 0.5 after live validation showed a consistent, real improvement across multiple independent test regions.
- See `FILLET_MANUAL.md` §13.2 for the full walkthrough and `README.md`'s Stage 11 summary.

**DB integrity check: standalone script + visible pipeline stage (2026-07-28)**
- Added `tools/check_blastdb_integrity_standalone.py`: a dependency-free (stdlib-only, no Fillet
  import) copy of the stratified per-volume BLAST DB integrity checker — the exact script sent to
  NCBI as part of the accession-corruption bug report. Use when a full Fillet install isn't
  available or wanted (a bare compute node, a collaborator's machine, or handing it to a database
  provider). `fillet check-db --per-volume-samples N` remains the preferred option when Fillet is
  already installed. See `FILLET_MANUAL.md` §6.8 and `README.md`'s integrity-check callout.
- `fillet batch`/`fillet metagenome`'s automatic pre-flight DB integrity check now prints its own
  visible "Verifying reference DB integrity" line (with a pass/skip summary) instead of being
  folded silently into the "Building shared LAST database" banner.

**BLAST database integrity validation (2026-07-18)**
- New `fillet check-db --blast-db-dir <dir>` command: samples accessions from a BLAST DB's own `nt_accession_index.tsv.gz` and confirms `blastdbcmd -entry` returns the SAME accession/record it was asked for. Detects a confirmed real-world defect where some NCBI NT snapshot volumes silently return a completely wrong, unrelated sequence for a fraction of accession lookups (exit 0, no error) — an external NCBI download/formatting issue, not a Fillet bug, but one that can silently poison a reference database built from an affected snapshot. Found and confirmed in two independent local NT snapshots (2026-06-11: 143/324 volumes affected; 2026-03-31: 72/305), both following an identical "fast catch-up download session after a multi-day pause" signature.
- `fillet batch`/`fillet metagenome` now run this check automatically (cached per DB directory, keyed on a directory fingerprint + check parameters, default 7-day freshness window) before committing to an expensive reference-database build, and abort with `BlastDbIntegrityError` if it fails. Disable with `--skip-db-healthcheck`. The cache falls back to a Fillet-owned location under the user's home directory when the DB directory itself isn't writable (a common real-world layout for shared reference databases owned by a service account) — confirmed live against production infrastructure that the in-directory cache silently never persists without this fallback.
- `_fetch_sequences_by_accession()` and `build_barcode_index()` (both in `builddb.py`) now validate every sequence/title `blastdbcmd` returns against the accessions actually requested in that batch (by set membership, since `-entry_batch`'s output order isn't guaranteed) — a mismatched or unrequested record is excluded and logged rather than silently written into the reference database or barcode index.
- All `blastdbcmd` subprocess calls in this feature are timeout-guarded (a stuck/hanging lookup is treated as "no record returned," not a hard failure or an indefinite hang) — relevant since the related `blastdbcheck` diagnostic tool is known to hang indefinitely without explicit sampling flags.
- See `FILLET_MANUAL.md` §6.8 for the full background and `README.md`'s CLI reference / Databases-required section.

**Damage plots: coverage panel + authentication spoke chart (2026-07-11)**
- `fillet classify`/`metagenome`/`batch`/`batch-metagenome`'s auto-generated per-taxon damage plot (see below) gained two panels: a reference-coverage depth profile (`taxon_coverage_profile()`, binned read depth across the taxon's primary reference accession, from `ReadAssignment.best_sstart`/`best_send`/`best_slen`) that makes read-stacking visually obvious and validates breadth of coverage, and an authentication spoke chart reusing the GUI spider chart's exact 7-spoke authenticity formulas (Damage, Breadth, Posterior, Windows, Reads, Blank ctrl, Composite) as a small polar plot.
- The spoke-scoring logic (previously only in `gui/spider_widget.py`, which imports `qtpy` at module level) was extracted into a new dependency-free `authenticity_spokes.py` so `damage_plots.py` (explicitly designed to have no Qt dependency) can reuse it without pulling in a GUI toolkit; `spider_widget.py` now imports from there instead of duplicating the formulas.
- `select_top_taxa()`/`generate_damage_plots()` now also include any taxon with Tier A/B genome-assembly readiness (see `assembly_readiness.py` fixes below), even outside the top-N-by-reads/max-tier cut — a taxon with enough coverage to be assembly-viable is worth a damage/coverage plot regardless of read-count rank. New `assess_candidates_from_summaries()` in `assembly_readiness.py` computes this in-process, directly off a run's live `TaxonSummary` objects, since the `.fillet` SQLite file the DB-path assembly-readiness function normally reads from doesn't exist yet at the point damage plots are generated in the same run.

### Fixed

**RefKing Tier-1 silently excludes near-complete organelle genomes titled "partial genome" (2026-08-02)**
- `classify_sequence_tier()` only promoted a non-RefSeq organelle sequence to Tier 1 if its title contained the exact phrase "complete genome"/"complete sequence" — a genuinely near-complete mitochondrial or plastid genome titled "partial genome" (a common, benign GenBank submission convention: one ambiguous base, or an unresolved control-region repeat count, is enough for a submitter to say "partial") fell through to Tier 5, which is completely closed for animals/plants (`genbank_long_cap = 0`, a separate, earlier, still-correct fix), so it was silently excluded from the reference database entirely with no fallback channel. Confirmed database-wide via the real NT accession index, not a one-off: ~14,668 mitochondrial and ~1,536 plastid records affected.
- Fixed with two new Tier-1 subtypes, `mito_partial`/`plastid_partial` (see `FILLET_MANUAL.md` §6.3 for the updated tiering table and the new length thresholds) — sharing cap budget with, but always losing selection priority to, a true "complete"-titled/RefSeq entry for the same taxon when one exists.
- Live validation against a real simulated dataset (a taxon with no true "complete genome"-titled reference in NT, only near-complete "partial genome"-titled ones): the correct exact-species call rate rose from 1.8% to 14.6% (8x), and the wrong-species call rate dropped from 5.0% to 0.2% (25x reduction).

**`_regional_prior()` ancestor-matching capped at genus rank (2026-08-02)**
- A family/order-rank `--regional-taxa` entry (e.g. a fossil identified only to family level, common in palaeontological databases) could generalize its scoring weight to every living descendant genus/species globally during classification, not just the ones actually native to the sample's region. Ancestor-based matching for the continuous per-hit `regional_prior` scoring multiplier is now capped at genus rank; a taxon's own name/taxid still matches at any rank (an exact self-match is never over-generalization).

**Assembly-readiness panel: 5 bugs causing "nothing useful populating, rankings don't make sense" (2026-07-11)**
- `_assess_taxon()`'s estimated breadth% used a 1 kb window-size constant, but `n_covered_windows` (`relic_lca.py`) counts distinct **50 bp** bins — a ~20× overestimation that could misclassify near-empty coverage as a high assembly tier.
- `primary_accession` was always `None`: the code read `metrics.get("top_accession")`/`metrics.get("best_subject_id")` from `TaxonSummary`'s `metrics_json`, but that blob never carried either key (only per-read `read_assignment.payload_json` does). Added `_load_primary_accessions()` to tally the most-common reference accession per taxon directly from `read_assignment`.
- GUI (`gui/assembly_panel.py`) kingdom-filter dropdown offered `Eukaryota`/`Viridiplantae`/`Metazoa`, which never matched the real backend kingdom strings (`fungi`/`plants`/`animals`/`eukaryotes`) — filtering silently did nothing. Genome-type filter had the same bug (`cp` vs. the real `chloroplast`).
- The summary panel's "COMPETITIVE" tier counter always showed 0: it checked `candidate.tier == "COMPETITIVE"`, but competitive candidates keep their `A`/`B` tier and only set a separate `competitive_flag`.

**`fillet supplementary-report` — publication-ready per-taxon table (2026-07-11)**
- New standalone CLI command and default-on output (`{prefix}.supplementary_report.tsv`/`.xlsx`) alongside every `classify`/`metagenome`/`batch`/`batch-metagenome` run, combining ~35 existing per-taxon metrics (damage, breadth, stacking/window metrics, composite authenticity, authenticity tier, blank fraction, eco/pal/fos support, fragment-length stats) with 3 new per-taxon read-level aggregates: mean/min/max percent identity, mean bitscore, mean e-value. Disable with `--no-supplementary-report`.
- `ReadAssignment.best_evalue` added as a flat field (previously only nested in the per-read `alignment_evidence_json` blob).

**Auto-generated mapDamage-style damage + fragment-length-distribution plots (2026-07-11)**
- New default-on output `{prefix}_damage_plots.pdf`/`.png`: for the top-N most-supported taxa (default 20, restricted to authenticity tiers 1–3), a per-taxon row reproducing `mapDamage_DamageFLD_Plots.R`'s visual design (5′ C→T deamination, 3′ G→A reversed, fragment-length histogram), computed directly from a run's own alignment evidence. Disable with `--no-damage-plots`; tune with `--damage-plots-top-n`/`--damage-plots-max-tier`.

**`fillet batch`: quick RELIC-LCA overrides (including the 0.20 composite-authenticity default) were silently inert (2026-07-08)**
- `fillet batch` now correctly applies `_QUICK_LCA_CLI_DEFAULTS` (`min_composite_authenticity = 0.20`) and the rest of the "quick RELIC-LCA overrides" group. Previously these CLI defaults were only wired up for `classify`/`metagenome`/`batch-metagenome`; every `fillet batch` run classified with `min_composite_authenticity=0.0` (and other override defaults inert) regardless of what the CLI help implied.
- `fillet batch` also gained the full set of flags this fix now makes meaningful: `--ref-mode {full,organelles-markers,organelles-only,organelles-prokaryotes}`, `--last-m`, `--last-min-score`, `--mode {auto,bacteria-genome,animal-mito,plant-chloroplast,fungi-its,mixed}`, and the complete "quick RELIC-LCA overrides" argument group (previously only available on `fillet metagenome`/`fillet batch-metagenome`).

**`fillet batch`: shared-DB build never used kingdom-aware tiered reference extraction**
- `_build_shared_db()` (`batch.py`) now calls `extract_sequences_tier_sorted()` with a per-kingdom override (`get_kingdom_ref_config()`) — animals/plants/fungi/other-eukaryotes get organelle genomes + barcode markers only (zero nuclear chromosomes), bacteria/archaea still get complete genomes — instead of pulling flat, untiered, kingdom-agnostic full-genome references for every candidate taxon. `--ref-mode` now controls the shared-DB build the same way it controls single-sample `fillet metagenome` builds.
- The shared-DB build also now runs adapter-contamination and low-complexity reference filtering (`filter_reference_sequences()`) before indexing, matching the curation `fillet metagenome` already applied per-sample. Previously only dedup/length/predicted-ncRNA curation ran for the batch shared DB.

### Added

**RELIC-LCA: graduated absolute identity/coverage/bitscore quality factor**
- `RelicLCAClassifier._absolute_quality_factor(pident, qcov, bitscore)` is now multiplied into every hit's `_base_score()`, in addition to the existing bitscore/identity/coverage terms that are computed *relative* to the best hit on the same read. The new factor bands each hit's *absolute* identity, query coverage, and bitscore (e.g. identity ≥98% full weight, ≥95% ×0.85, ≥90% ×0.55, below ×0.20; analogous coverage bands; a bitscore floor discount) so that a hit which looks perfect relative to a read's other (also poor) hits is still discounted if it's a poor alignment in absolute terms. Bands are graduated, not hard cutoffs, so single damaged/short-alignment true-positive reads are never zeroed out.
- Default on. Configurable via the new TOML config key `weights.absolute_quality_enabled` (boolean, default `true`).

**CLI: `FILLET_NO_WAVE` environment variable**
- Setting `FILLET_NO_WAVE=1` disables the decorative animated ocean-wave footer in the TUI batch-display and falls back to a plain footer. Added because some terminal multiplexers (GNU screen, especially older versions) have buggy handling of the astral-plane emoji glyphs the animation uses, which can garble the footer.

**GUI: Community Analysis tab (2026-06-21)**
- New "Community Analysis" tab in the Analysis panel providing a complete community ecology workspace for multi-sample comparisons.
- **Multi-plot canvas** (1×1 / 1×2 / 2×1 / 2×2 layouts): each slot is independently configurable with its own chart type and options.
- **9 chart types**: PCoA, NMDS, PCA (Hellinger), Alpha Diversity, Rarefaction Curves, SIMPER, Stacked Bar, Heatmap, Bubble Plot.
- **sedaDNA-optimised defaults**: Horn-Morisita distance selected by default in sedaDNA mode, based on 2025 ISME Communications benchmark showing Horn-Morisita outperforms Bray-Curtis for degraded DNA.
- **Scope wizard**: filter by kingdom/clade (11 options), taxonomic rank (All → Species), authentication tier (All assigned → Tier 1 only), minimum reads, and sedaDNA mode. Leaf-priority suppresses parent taxa when child taxa are present (avoids double-counting).
- **6 scope presets**: Default, Soil bacteria, Megafauna, Vascular plants, Eukaryotes, Strictest.
- **Sample grouping**: group samples by metadata field (site_name, batch_id, library_type, age_BP_bin, etc.), by manual groups, or no grouping. Per-group colors and markers.
- **Metadata import wizard**: load a CSV/TSV with sample metadata, or generate a pre-filled template from current sample names.
- **PERMANOVA / ANOSIM / betadisper stats bar**: computed in a background thread (999 permutations by default). betadisper ⚠ warning displayed when homogeneity assumption may be violated.
- **Group confidence ellipses** (95% bivariate normal) or convex hulls per group on ordination plots.
- **Biplot arrows**: top-N taxa correlated with ordination axes, colored by kingdom (Bacteria=blue, Animals=red, Plants=teal, Fungi=yellow).
- **envfit**: continuous metadata variables (age_BP, depth_cm, latitude) fitted as vectors onto ordination.
- **Alpha diversity significance**: Kruskal-Wallis + Dunn's post-hoc with Benjamini-Hochberg correction; compact letter display (a, b, ab) on boxplots.
- **Rarefaction plateau detection**: slope-based; samples not at plateau flagged with ⚠.
- **SIMPER cumulative %** overlay on contribution bar chart.
- **Rich tooltips**: every metric, method, and statistical test has an in-UI explanation via (?) help buttons. Explanations cover aDNA-specific caveats (Chao1 ⚠, betadisper interpretation, Bray-Curtis vs Horn-Morisita).
- **Export**: PNG/SVG/PDF per slot or all slots; filtered count matrix TSV; statistics TSV.
- `scikit-learn`, `scipy`, `numpy`, `matplotlib` added to `gui` optional dependency group.
- 83 new unit tests for `community_engine.py` covering all statistics, distance metrics, alpha diversity, ordination, and group filtering.

**CLI: `fillet compress` / `fillet decompress`**
- `fillet compress <file> [files…]` compresses Fillet databases (`.fillet`, `.fltcomp`, `.viewer.sqlite`) to compact archives for sharing.
- Default format: **zip** (deflate-9) — universally readable on Windows/macOS/Linux with no extra software. Embeds `metadata.json` sidecar (fillet version, sample list, taxon count, total reads, pipeline params).
- Optional format: **zst** (zstandard) — faster and slightly smaller; uses all available CPU cores; requires `pip install zstandard`.
- Typical compression ratio: ~10× (SQLite page structure + alignment data compress extremely well).
- `fillet decompress <archive>` restores the original database; auto-detects format from magic bytes.
- `--info` flag: prints metadata from an existing zip archive without decompressing the database.
- Batch mode: `fillet compress *.fillet --outdir /share/` compresses all matching files.
- `--overwrite` flag (default: skip existing outputs).
- Progress display: per-file MB/ratio/time shown for all files.
- `fillet.compress` module: `compress()`, `decompress()`, `build_metadata()`, `read_metadata()`, `detect_format()` public API.
- 37 new unit tests in `tests/test_compress.py`.

### Added (continued)

**GUI: Activity Log (formerly Terminal Log)**
- Renamed from "Terminal Log" to "Activity Log" (window title: "Fillet – Activity Log"). Accessible via `View → Terminal Log` (Ctrl+Shift+L).
- INFO / DEBUG level toggle: INFO (default) shows user-facing events only; DEBUG shows all internal worker messages for troubleshooting. A green "DEBUG MODE" badge is displayed when DEBUG level is active.
- "Open Log Folder" button opens `~/.fillet/logs/` in the system file manager.

**GUI: loading cursor**
- All loading operations (DB open, panel loads, merge dialog) now display a spinning `BusyCursor` while in progress, in addition to the status-bar progress bar.

### Changed

**GUI: damage panel — no confirmation popup**
- Removed the "this will take a while" confirmation dialog that previously appeared when loading the damage panel for a taxon with many reads. Damage always loads immediately using a fast ≤ 400-read preview.
- Preview indicator now shows "≤400-read preview" (amber) instead of "(preview)".
- "Load All Reads" button (was "Load All") in the damage panel header loads the full read set on demand. Tooltip: "Damage is computed from a ≤400-read preview for speed. Click 'Load All Reads' to reload using the full read set."

**GUI: Bug Report dialog**
- Log tail in the auto-populated bug report increased from 60 → 150 lines.
- Added "Open Full Log…" button to open the current session log file directly.
- Minimum dialog height increased to 560 px.

**CLI: `--threads` default changed to 80 % of available CPUs**
- All `fillet` CLI commands now default `--threads` to `max(4, int(os.cpu_count() * 0.8))` instead of the previous hardcoded value of 16. This ensures at least 20 % of CPU capacity remains available for other users on shared servers. The computed default is shown in the `--help` output for `fillet batch`.

### Added

**RELIC-LCA: eukaryote-specific stacking filter, default on (2026-06-19)**
- `max_stack_concentration_filter_eukaryotes` (default 0.93): hard filter for extreme stacking in plants, animals, fungi, and other eukaryotes. Fires only when stk ≥ threshold AND mean_windows_per_ref < `max_eukaryote_stacking_windows` (default 3.0). This joint condition identifies cross-genus conserved-locus false positives (e.g., rbcL/matK reads from *Galium* matching *Tresanthera condamineoides*) while preserving all genuine TP organellar signals (validated on real ancient sedaDNA: 220+ FPs removed, zero TP losses). Disable with `--max-stack-concentration-filter-eukaryotes 0.0`. CLI flags: `--max-stack-concentration-filter-eukaryotes`, `--max-eukaryote-stacking-windows`.
- Distinct from the bacteria/archaea `_STACKING_FILTER_KINGDOMS` path — eukaryotes are intentionally excluded from that filter because TP organellar signals on small references can superficially resemble stacking at low coverage.
- **Note:** calibrated on real sedaDNA; gargammel benchmark validation is pending.

**RELIC-LCA: cascade ghost-node cleanup**
- After any hard filter removes taxa with direct reads, a cascade pass removes all passthrough ancestor nodes (dir=0) whose entire subtree of direct-read descendants has been cleared. Eliminates genus/family nodes that appear as ghost entries in the output with cumulative reads but no real direct-read support below them. Only fires when at least one hard filter is active (euk stk, SES+windows, min_unique_refs, min_confident_frac, stack_excl, global SES, composite).

**RELIC-LCA: single-reference species flag**
- `single_reference_species` flag added to `TaxonSummary.flags`: set for any species-rank taxon where all direct reads align to a single reference accession (`unique_references == 1`). Informational warning indicating absence of cross-accession corroboration.
- `--min-unique-references-for-species INT` (default: off): optional hard filter requiring ≥N distinct accessions for a species call; relies on the same `unique_references` field that drives the flag.

### Changed

- `max_stack_concentration_filter_eukaryotes` default changed from 0.0 (off) to 0.93 (on). Existing users who relied on eukaryote stacking FPs being absent from their output should set `--max-stack-concentration-filter-eukaryotes 0.0` to reproduce prior behaviour.

## [0.9.0] — 2026-06-10

### First collaborative beta release

Fillet v0.9.0 is the first release opened for external collaborator contributions. All
core pipeline stages are validated against a 6-scenario Gargammel benchmark
(TAS = 0.918 on the primary scenario — best of all 8 classifiers tested), 1,595 unit
tests pass, and the Qt GUI is feature-complete. This release moves the code to its own
private repository (`tjmurchie/fillet`) while remaining conceptually part of the
[TackleBox](https://github.com/tjmurchie/TackleBox) suite.

**Key v0.9.0 features:**
- RELIC-LCA classifier with the algorithmic improvements listed below (see below)
- RefKing-RELIC kingdom-partitioned reference DB (organelles-prokaryotes mode validated)
- Complete 5-stage metagenomics pipeline (FASTQ → screen → subset DB → align → classify)
- Multi-proxy composite authenticity scoring
- Full Qt desktop GUI with 8 panels and virtual unclassified branch
- Batch mode with metadata spreadsheet, merged SQLite viewer, and resumable progress
- UniWeight per-alignment uniqueness weighting (implemented, null result on primary benchmark; beneficial for other DB configurations)
- 1,595 passing unit tests; coverage relic_lca.py 97%, metagenome.py 91%, builddb.py 85%

## [0.7.0-alpha] — 2026-06-08

### Added

**RELIC-LCA classifier: algorithmic improvements**
- Genus soft-cap filter (`genus_soft_cap_tbf=True`, default): retains both TP and sister-FP species within 90% of the genus-best bitscore so LCA pulls to genus (TP-ancestor) rather than the FP species — eliminates spurious species-level calls when a sister taxon floods the hit pool
- `max_hits_per_genus=1` (default): collapses multi-species genera to their best-scoring representative before LCA; prevents single dominant genera (e.g. Epinephelus) from monopolising score mass
- `cross_clade_graduated=True` (default): graduated cross-clade identity penalty — ≤family 1.0×, ≤order 0.60×, ≤class 0.25×, ≤phylum 0.08×, >phylum 0.02×; suppresses distantly-related off-target alignments without hard identity cutoffs
- SES+windows composite filter (`--ses-combined-filter`, `--ses-combined-max-windows`): removes stacking-pattern FPs where a taxon has very high total entropy score but very few covered reference windows; validated safe for bacteria-only datasets; **unsafe for mixed-kingdom** (large-genome eukaryote TP-ancestors also trigger the filter)
- Reference-relative stacking metrics added to `TaxonSummary`: `n_covered_windows` (distinct non-overlapping reference windows covered), `mean_windows_per_ref`, `max_per_ref_ses` (per-reference SES maximum); windows=1–2 → stacking FP signature; windows=10–1000 → genuine breadth signal for bacteria
- `stack_concentration` field in `TaxonSummary`: fraction of total weighted reads attributable to the single highest-read reference; `--max-stack-concentration-filter 0.10` removes column-stacking FPs in organelles-only runs
- Per-kingdom LCA settings in `relic_lca.py`: separate bitscore/identity/deamination thresholds for bacteria, animals, plants, fungi

**RELIC-LCA classifier: performance and memory fixes**
- `_gini_sparse()`: sparse accumulation of Gini coefficient — stores only (index, value) pairs for non-zero counts, avoiding zero-padded list of full reference-DB size; 357× speedup on large bacteria reference sets
- `cum_posts`/`cum_dmg` running-sum fix: replaced per-read List accumulation with running scalar sums — O(unique_taxids) memory instead of O(reads × ancestors); critical for samples with >1M reads against large NT databases
- `em_iterations=0` streaming mode: skips materialisation of the full read-assignment matrix in memory; reads processed in one pass; use for FASTA inputs >1 GB

**DB builder: per-kingdom reference filtering (`builddb.py`)**
- `RefModeConfig` dataclass: per-type reference caps (`organelle_cap`, `nuclear_chrom_cap`, `barcode_cap`), sequence count limits, and taxonomy nodes path
- `get_kingdom_ref_config()`: returns kingdom-specific `RefModeConfig` overrides — animals and plants receive `nuclear_chrom_cap=0` (hard nuclear chromosome exclusion) in `organelles-prokaryotes` mode; prevents NUMT/conserved-nuclear hits from entering the reference DB
- `select_accessions_by_tier()`: applies per-kingdom config when `nodes_path` is supplied; calls `build_taxon_kingdom_map_from_nodes()` to resolve kingdom per expanded taxid
- Upper-length ceilings: `organelle_max_length`, `plastid_max_length`, `barcode_max_length` fields in `RefModeConfig`; animals mt ≤20 kb (blocks NUMTs), plants cp ≤200 kb, plants mt ≤2 Mb, fungi mt ≤200 kb; `_max_len()` helper selects the applicable ceiling per sequence type

**DB builder: sequence quality filtering (`builddb.py`)**
- `filter_fasta_sequences()`: streaming single-pass FASTA rewrite applying (1) minimum/maximum length cutoffs, (2) terminal-N trimming and total N-fraction filter, (3) adapter contamination screen (k-mer match in terminal regions), (4) low-complexity window filter (Shannon entropy); safe for bacteria chunks >50 GB
- `_dedup_fasta_by_similarity()`: sourmash MinHash similarity deduplication per taxid group; default threshold 0.90; removes near-identical references that inflate hit counts without adding discriminative power; 357× speedup (via sparse Gini) for large groups

**DB builder: chunked database builds (`builddb.py`)**
- `--chunked-db-rank superkingdom`: splits the reference FASTA into per-superkingdom chunks (root/Bacteria/Eukaryota) before `lastdb`; each chunk indexed independently; `lastal` queries all chunks and results merged; enables reference sets >500 GB that would exceed single-index memory limits
- `chunk_plan.json` persists chunk boundaries; existing plans reused when `--skip-build-if-exists` is set and `--from-stage` is earlier than `build-db`; plans always regenerated when `--from-stage build-db`

**UniWeight: per-alignment uniqueness weighting (`builddb.py`, `relic_lca.py`, `io.py`, `cli.py`)**
- `build_uniqueness_index()`: two-pass k-mer algorithm over a reference FASTA — pass 1 builds a `kmer → set(taxids)` dict; pass 2 computes per-50-bp-window mean uniqueness score (= mean 1/n_taxids_sharing_kmer); stores only windows scoring below 0.99 in a SQLite database; handles duplicate accessions by keeping the minimum (most-conserved) score per window
- `load_uniqueness_index()` / `lookup_uniqueness()`: open the uniqueness SQLite in read-only mode; look up the mean score for a given accession + alignment span; default 1.0 when the accession or window is absent (fully unique)
- `Hit.uniqueness_weight: float = 1.0` field in `io.py`: per-alignment uniqueness weight; default 1.0 is transparent for all existing code paths
- `LcaScorer._apply_uniqueness_weights()`: called at the start of `classify_read()`; queries the index for each hit's `sstart`/`send` span; multiplies `hit.uniqueness_weight` by the looked-up score
- Effective bitscore (bitscore × uniqueness_weight) used in both `max_bits` normalisation and `bits_factor` in `_score_hits()` / `_base_score()`, so conserved-locus hits are down-weighted in the scoring without being discarded
- `ReadAssignment.mean_hit_uniqueness` / `TaxonSummary.mean_hit_uniqueness`: posterior-weighted mean uniqueness propagated from read level to taxon summary; included in TSV output; aids post-hoc filtering
- `--uniqueness-index PATH` flag added to `fillet classify` and `fillet metagenome`; path loaded with `load_uniqueness_index()` and passed to `RelicLCAClassifier(..., uniqueness_index=con)` at classification time
- Target effect: chloroplast-gene reads shared across plant families (rbcL, matK) score ≈1/1440 effective bitscore instead of full bitscore → Triticodae/Fagaceae FP read mass drops; taxa with truly discriminative alignments unaffected

**Stack exclusion (`relic_lca.py`)**
- `stack_exclusion_refs` parameter in `summarize_assignments()`: set of reference accessions to exclude from stacking metric calculations; robustness check to verify that removing specific high-stack references does not flip a TP classification
- `TaxonSummary.stack_exclusion_applied: bool` field records whether any exclusion was active for that taxon; visible in TSV output

**Benchmarking framework (test_realdata/gargammel_benchmark/)**
- `validate_all_taxa.py`: validates Fillet `taxon_summary.tsv` output against a ground-truth CSV of simulated taxa; classifies each output taxon as TP-exact, TP-ancestor, TP-child, FP, or FN; supports `--all` mode to sweep all run directories under a base dir; `--gt-csv` replaces legacy `--taxid-list` for ground-truth input
- Benchmark: 10 scenarios across KU and Nuclear pipelines; all FN=0 except Nuclear bac FN=1; the improvements reduce KU bac-only FPs by 47%

**GUI enhancements (sessions 7–9)**
- Spider graph (`spider_widget.py`): per-taxon radar chart displaying composite authenticity dimensions (damage score, reference breadth, blank fraction, SES, Gini, stack concentration); interactive selection updates the spider on click
- R-style damage plots in `damage_panel.py`
- Auth panel legend and tier breakdown (`auth_panel.py`)
- Selection menu with keyboard shortcut bindings
- Threaded merge dialog (`merge_dialog.py`): runs `fillet merge` in a background QThread; progress bar updates live
- Debounce on filter spinboxes to avoid re-rendering the tree on every keystroke
- Deferred tree selection: selection applied after full tree render completes
- 38 colour palettes in `colours_dialog.py`

### Changed

- `fillet metagenome`: `--from-stage build-db` now auto-discovers an existing KrakenUniq report in `{outdir}/screening/` rather than re-running screening; `skip_screening` logic updated accordingly
- `krakenutils.py`: `min_unique_kmers` default raised to 50; `max_dup_rate` parameter added to filter high-duplication libraries
- `relic_lca.py` renamed internally from `smartlca.py`; backward-compatibility import shims retained in `__init__.py`

### Fixed

- `cum_posts`/`cum_dmg` O(reads×ancestors) memory growth — replaced with running sums (2026-06-01)
- `_gini_sparse()` replacing zero-padded Gini — 357× speedup for large bacteria reference pools

### Infrastructure

- Test suite: **1532 tests** (up from 84 at 0.7.0-alpha); new suites `test_builddb.py` (85% builddb.py coverage) and `test_metagenome.py` (91% metagenome.py coverage); `relic_lca.py` at 97% coverage; UniWeight tests in `TestUniquenessIndex` (16 tests) and `TestUniquenessIndexCLI` (8 tests); StackExcl tests (13 tests)
- `nt_adna_deamination_aware.train` bundled in `src/fillet/data/`: aDNA-aware LAST substitution model encoding C→T 5′ and G→A 3′ deamination rates; used by `fillet metagenome --last-train-file` for benchmarks

---

## [0.7.0-alpha] — 2026-05-16

### Added

**Multi-proxy authenticity scoring (Item 3)**
- `TaxonSummary` gains `eco_support`, `pal_support`, `fos_support`, `n_support_lines`, `authenticity_tier`, `authenticity_badge` fields
- `summarize_assignments()` accepts `regional_taxa`, `palynology_taxa`, `fossil_taxa` parameters
- Tier 1–5 scoring: ⬡ (4+ evidence + >5% damage) … ▲ (no support), ✕ (contaminant)
- Evidence lines: damage, reference breadth, LCA posterior, blank fraction (when negatives present), Eco/Pal/Fos tables
- Thresholds configurable via `[authenticity]` block in TOML config
- CLI: `--palynology-table` and `--fossil-table` added to `fillet classify`

**Known contaminants (Item 9)**
- `read_contaminants()` in `io.py`: reads plain-text or TSV/CSV/XLSX taxid/name lists
- `summarize_assignments()` accepts `contaminants` set; matching taxa get `user_contaminant` flag
- `--contaminants-file` added to `fillet classify`

**Manual taxon re-routing (Item 12)**
- `--reroute-taxid SRC[:DST]` in `fillet classify` (repeatable): reassigns reads at SRC taxid to DST (or parent if DST omitted)

**Normalization (Item 17)**
- `TaxonSummary` gains `reads_per_million`, `weighted_per_million`, `relative_abundance`
- Always computed; `--depth-file` allows user-supplied per-sample depths for RPM
- `summarize_assignments()` accepts `sample_depths` dict

**Publication-quality plots (`fillet plot`, Items 5, 6)**
- New `plot.py` module with `bar_chart`, `stacked_bar_chart`, `bubble_plot`, `heatmap`, `stratigraphic_plot`, `damage_distribution`
- `fillet plot --input *.taxon_summary.tsv --type [bar|stacked|bubble|heatmap|strat|damage] --out results.png`
- PNG and SVG output (auto-detected from file extension)
- Stratigraphic mode (`--type strat`): horizontal bars ordered by depth_cm or age_BP from sample metadata

**`fillet update-taxonomy` (Item 2)**
- Downloads fresh NCBI `taxdump.tar.gz` and extracts `nodes.dmp`, `names.dmp`, `merged.dmp` to a dated output directory

**`fillet batch-status` command**
- Reads `batch_progress.json` and displays per-library status table with start/end times and error summaries without re-running

**Pipeline runtime tracking (Item 11)**
- `PipelineDisplay` writes `pipeline_runtime.json` in output directory: per-stage start/end/elapsed and status
- Accumulates elapsed time across resumed runs for correct total wall-clock reporting
- `stage_failed()` records crash details before exception propagates

### Changed

- Version bumped to 0.7.0-alpha
- License changed from MIT to **AGPL-3.0** (Item 15)
- `pyproject.toml`: updated license classifier
- `environment.yml` added for conda-based installation

### Infrastructure

- 84 tests passing (up from 67; 17 new tests for Items 3, 9, 12, 17)

---

## [0.6.0-alpha] — 2026-05-16

### Added

**Full metagenomics pipeline (`fillet metagenome`)**
- End-to-end pipeline: FASTQ/BAM → KrakenUniq screen → subset LAST DB build → LAST MAF alignment → RELIC-LCA classify
- FASTQ paired-end, single-end, and BAM input modes
- Platform-aware poly-G trimming: `--platform NextSeq1000` (or any 2-colour Illumina platform) auto-enables `--trim_poly_g` in fastp
- `--poly-g-trim` flag for explicit override without specifying a platform
- Bundled `nt_adna.train` substitution model — used automatically when `--last-train-file` is not given; encodes C→T/G→A aDNA deamination rates
- Custom reference FASTA support: `--custom-ref-fasta` appends FlyGuide/Spinner sequences to the NT extraction before `lastdb`
- MAF output from LAST by default (preserves `qseq`/`sseq` for damage detection)
- Stage 4 classify stats parsed back from `read_assignments.tsv`: reads_assigned, reads_unassigned, pct_assigned, taxa_with_reads, reads_with_damage, mean_damage_score

**Batch pipeline (`fillet batch`)**
- Metadata-driven batch runner: Excel/CSV/TSV → numbered output directories (`01_LibraryID/`, `02_LibraryID/`, …)
- JSON progress file (`batch_progress.json`): per-library state machine (pending→running→complete/failed), fully resumable
- Live-updating stats spreadsheet (`batch_stats.tsv`/`.xlsx`/`.json`) written after every sample
- Stats columns mirror `nf-core/eager` `eager_read_summary.py` for easy cross-tool comparison
- Auto-detects 2-colour platforms from `platform` metadata column for per-library poly-G trimming
- `--generate-template` creates a filled-in example metadata Excel file
- Merges all sample SQLite viewer databases at end via `merge_viewer_dbs`
- `--stop-on-error` flag; default is to log failures and continue

**Preprocessing module (`preprocessing.py`)**
- fastp wrapper with PE merging, poly-G trim, length filter, dedup
- AdapterRemoval wrapper (alternative to fastp)
- BAM → FASTA via samtools (mapped/unmapped/all modes)
- Exact-sequence deduplication (hash set, first occurrence kept)
- Hamming-1 adapter remnant filter (`AGATCGGAA`/`TTCCGATCT` signatures)
- `preprocess_reads()` unified entry point used by both `metagenome` and `batch`

**KrakenUniq / Kraken2 screening module (`krakenutils.py`)**
- Auto-detects KrakenUniq (preferred) or Kraken2 from `$PATH`
- Parses KrakenUniq reports: unique k-mer filtering (`--min-kraken-unique-kmers`)
- `screen_reads()` unified entry point
- `--taxid-file` bypass: skip screening and supply taxids directly

**Database builder (`builddb.py`, `fillet build-db`)**
- `expand_taxids()`: BFS taxonomy expansion of seed taxids using `nodes.dmp`
- `extract_sequences_blastdbcmd()`: extracts NT sequences for expanded taxid set using `blastdbcmd`
- `build_last_db()`: runs `lastdb -P{threads} -Q 0`
- `find_default_train_file()`: locates bundled `nt_adna.train` via `importlib.resources`
- `fillet build-db` subcommand

**Batch metadata (`batchmeta.py`)**
- `load_batch_metadata()`: loads Excel/CSV/TSV, skips `include=FALSE` rows, normalises column names
- `validate_batch_metadata()`: reports duplicate library IDs, missing paths, invalid platform names
- `is_two_color_platform()`: normalised matching for NextSeq/NovaSeq 2-colour platforms
- `write_metadata_template()`: generates example template with all supported columns

**Batch stats (`batchstats.py`)**
- `BatchStats` class with per-library, per-stage stat accumulation
- `write_tsv()`, `write_excel()`, `write_json()`, `load_from_json()` for resumability
- `print_summary()` compact console table

**Progress display (`progress.py`)**
- `PipelineDisplay`: stage banners, spinner (background thread), inline progress bars with ETA
- `hms()` human-readable elapsed time

**`fillet metagenome` and `fillet batch` CLI subcommands** — full argument parser coverage for all pipeline stages

**LAST output format**
- `--last-output-format {tab,maf}` added to `fillet run-align` and `fillet workflow`
- `fillet classify` auto-detects MAF vs BLAST format by `.maf` / `.maf.gz` extension
- MAF hits parsed by `iter_last_maf_hits` (retains qseq/sseq for damage)

### Changed

- Version bumped from 0.5.1 to 0.6.0
- `pyproject.toml`: proper author, classifiers, project URLs, `[tool.pytest.ini_options]`
- `README.md`: complete rewrite covering all pipeline stages, batch mode, GUI, databases
- `ROADMAP.md`: updated to reflect v0.6 completion and v0.7/0.8 plans

### Infrastructure

- `nt_adna.train` bundled in `src/fillet/data/` and included in `package-data`
- `LICENSE` file added (MIT)
- `.gitignore` added
- `CHANGELOG.md` added
- `CONTRIBUTING.md` added

---

## [0.5.1-alpha] — 2026-04-xx

### Added
- Qt desktop GUI (`fillet gui`): taxonomy tree, Krona navigator, coverage panel, alignment viewer
- Multi-sample comparison in GUI
- Review marks (reviewed/uncertain/rejected) per taxon, persisted in QSettings
- `fillet merge` subcommand and `merge_viewer_dbs()` for combining SQLite viewer databases
- Node scaling modes: sqrt (default), linear, log
- Min-reads and min-damage filters in toolbar
- Tree PNG and Krona PNG export
- Keyboard shortcuts dialog

---

## [0.4–0.5] — 2025-xx-xx

### Added
- SQLite-backed viewer (`viewer_sqlite.py`, `fillet serve-viewer`)
- `fillet workflow`: single-command FASTA → alignment → classify
- Restartable chunked alignment (`align.py`, `fillet run-align`)
- EM refinement pass (`RelicLCAClassifier.classify_groups_with_em`)
- Blank fraction scoring using negative control sample roles
- Damage detection from `qseq`/`sseq` columns (C→T 5', G→A 3')
- MetaMerge, MEGAN-wide, Holi-compat, read2tax output formats

---

## [0.1–0.3] — 2024-xx-xx

### Added
- Core RELIC-LCA classifier (`relic_lca.py`)
- BLAST tabular parser, NCBI taxonomy loader
- Standalone HTML viewer
- `ReadAssignment` and `TaxonSummary` dataclasses
- Initial test suite
