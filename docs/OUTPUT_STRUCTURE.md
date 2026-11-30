# Output structure (layout_version 2)

Owner of this file: output-structure work (w16). Rationale and inventory: `OUTPUT_STRUCTURE_REVIEW_2026-11-25.md`.

## FINAL vs RAW

`<sample>.FINAL_read_classifications.tsv` is THE per-read result file. One row per read, produced by
`read_fate.final_classification_rows` (the taxon-level gates applied; a read whose taxon was removed
by a filter rolls up to its nearest surviving ancestor). Columns:

`read_id, sample_id, raw_assigned_taxid, raw_assigned_name, raw_assigned_rank, FINAL_TAXID, FINAL_NAME,
FINAL_RANK, was_filtered, filter_reason, posterior, entropy, damage_score`

Only the three FINAL columns are ALL-CAPS; the raw columns keep their lower-case names.
`<sample>.read_assignments.tsv` stays RAW (pre-gate, ~50 columns, very large) and is not for interpretation.

`<sample>.final_classifications.tsv` (old name) is kept for ONE release as a REAL COPY with the OLD
lower-case header (`final_taxid`, ...), not a symlink: existing scripts index `row["final_taxid"]`, and symlinks are
fragile on NAS/NFS. Skip it with `--no-legacy-final-classifications`. In code use
`io.final_classifications_path(analyses_dir, prefix)` (new name, falls back to old) and
`io.final_row_get(row, "final_taxid")` (either header case).

## read2tax / lineage counts are FINAL calls

- Per sample: `Analyses/<s>/<s>.read2tax.tsv` and `<s>.lineage_counts.tsv`, built from the same gated, rolled-up
  resolution as the FINAL file (unassigned and fully-filtered reads are omitted).
- Batch root `fillet_read2tax.tsv` / `fillet_lineage_counts.tsv`: same schema as before, rebuilt from the per-sample files.
- Schema unchanged: read2tax `read_id, sample_id, taxid, scientific_name, rank, posterior, status`;
  lineage `sample_id, weighted_reads, lineage`. `taxid/scientific_name/rank` are now FINAL (previously raw).
- MetaMerge inputs (`fillet_metamerge_input.tsv`, `fillet_megan_counts.tsv`, `fillet_damage.csv`) are unchanged
  byte for byte (they were already built from the gated taxon summaries; regression test `test_output_structure_w16.py`).

## Defaults

| Item | Default | Re-enable |
|---|---|---|
| Damage plot PNG pages | off (the multi-page PDF is always written) | `--damage-plot-pages` |
| `<s>.viewer.json` | off (embedded in `<s>.viewer.html`; nothing in Fillet reads it) | `--viewer-json` |
| Legacy `<s>.final_classifications.tsv` | on (one release) | disable: `--no-legacy-final-classifications` |
| `simulation_*` in a `benchmark/` subfolder | NOT implemented (post-v1); `--benchmark-subfolder` is a reserved no-op | scoring harness reads flat names |

`--damage-plot-pages` / `--viewer-json` also set `FILLET_DAMAGE_PLOT_PAGES` / `FILLET_VIEWER_JSON` so they reach
`cmd_classify` from `classify`, `metagenome`, `batch` and `batch-metagenome` without extra plumbing.
`RunData/` and `shared_last_db/` are NOT renamed or moved (resume and the scoring harness depend on them).

## README / INDEX / RUN_INFO

Written at run START (status RUNNING, so a crashed run still has them) and again at the END
(FINISHED, with per-sample READMEs and `VERIFY.txt`): `00_README.txt` (one screen), `00_INDEX.tsv`
(key files with sizes and descriptions), `00_RUN_INFO.json` (Fillet version/commit, command, date,
databases, alignment mode, key settings incl. `tier_scheme` and non-default config values, threads,
libraries), `COMMAND.txt`, `Analyses/<s>/<s>.README.txt`. Classify-only folders made by a driver that never
called the writer have none: use

    fillet make-readme <run_dir> [--migrate-final-names] [--verify] [--no-sample-readmes]

`--migrate-final-names` creates the FINAL file from an old `final_classifications.tsv` (old file kept).
`VERIFY.txt` is the in-Fillet port of the harness `tools/verify_batch.py` (library status complete,
`.fillet`, FINAL file, taxon summary present); the harness check additionally requires the benchmark files.
RELIC is always spelled out as `authenticity_spokes.RELIC_FULLNAME`.
