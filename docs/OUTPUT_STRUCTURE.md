# What is in my output folder

After a run, start with `00_README.txt` (one screen) in the output folder. The per-read answer is
`Analyses/<sample>/<sample>.FINAL_read_classifications.tsv`; the per-taxon answer is
`Analyses/<sample>/<sample>.taxon_summary.tsv`; open `Libraries/<sample>.fillet` with `fillet gui` to browse.

## Files to open first

| File | What it is |
|---|---|
| `00_README.txt` | One-screen summary of the run |
| `00_INDEX.tsv` | The key files with sizes and one-line descriptions |
| `00_RUN_INFO.json` | Fillet version, command, date, databases, alignment mode and key settings (including the evidence-tier scheme and any non-default values) |
| `COMMAND.txt` | The command that produced the run |
| `VERIFY.txt` | Completeness check for each library (status, `.fillet` file, FINAL file, taxon summary) |
| `Libraries/<sample>.fillet` | The portable result database the GUI opens |
| `Analyses/<sample>/<sample>.taxon_summary.tsv` | One row per taxon: reads, damage, coverage, posterior, blank fraction, authenticity, evidence tier |
| `Analyses/<sample>/<sample>.FINAL_read_classifications.tsv` | One row per read after all gates |
| `Analyses/<sample>/<sample>_auth_overview.pdf` | One-page authenticity overview of every taxon |

`00_README.txt`, `00_INDEX.tsv` and `00_RUN_INFO.json` are written when a run starts (status RUNNING, so a run
that stops early still has them) and again when it finishes. If a folder has none (for example one made by
classify-only tooling), create them with:

    fillet make-readme <run_dir> [--migrate-final-names] [--verify] [--no-sample-readmes]

## The per-read file

`<sample>.FINAL_read_classifications.tsv` has one row per read. It reflects the taxon-level gates: a read whose taxon was
removed by a filter is reported at its nearest surviving ancestor. Columns:

`read_id, sample_id, raw_assigned_taxid, raw_assigned_name, raw_assigned_rank, FINAL_TAXID, FINAL_NAME,
FINAL_RANK, was_filtered, filter_reason, posterior, entropy, damage_score`

Use the three `FINAL_` columns for results. The `raw_` columns show the call before the gates.
`<sample>.read_assignments.tsv` is the raw, pre-gate table (about 50 columns, very large); it is for debugging, not
for interpretation.

An older copy named `<sample>.final_classifications.tsv` (lower-case header, `final_taxid`, ...) is still written for
this release so that existing scripts keep working; skip it with `--no-legacy-final-classifications`.

## read2tax and lineage counts

Per sample, `Analyses/<sample>/<sample>.read2tax.tsv` and `<sample>.lineage_counts.tsv` are built from the same gated
calls as the FINAL file (unassigned and fully filtered reads are left out). The run-level files
`fillet_read2tax.tsv` and `fillet_lineage_counts.tsv` are rebuilt from the per-sample files.
The MetaMerge and MEGAN exchange files (`fillet_metamerge_input.tsv`, `fillet_megan_counts.tsv`,
`fillet_damage.csv`) are also written at run level.

## Folder map

| Folder | Contents |
|---|---|
| `Libraries/` | One `.fillet` database per sample; `Batched-Compare/batch.fltcomp` for the multi-sample view |
| `Analyses/<sample>/` | Per-sample tables, damage plots, authenticity overview, read ledger |
| `RunData/<sample>/` | Working files (screening, alignment chunks); needed to resume a run |
| `shared_last_db/` | The batch alignment database; needed to resume a run |
| `Metadata/` | Sample sheets and plausibility tables |

## Optional outputs

| Item | Default | Switch |
|---|---|---|
| Damage plot PNG pages | off (the multi-page PDF is always written) | `--damage-plot-pages` |
| `<sample>.viewer.json` | off (the data are embedded in `<sample>.viewer.html`) | `--viewer-json` |
| Per-read fate ledger | off | `--read-ledger compact` or `full` |
