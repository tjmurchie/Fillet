# Synthetic example (a toy, for your first ten minutes)

This folder holds a tiny made-up data set: a handful of reads, hit tables for one sample and one blank control, and a
small synthetic taxonomy with invented taxon IDs. It needs no databases and runs in seconds. It exists only to show you
what Fillet writes and how the GUI looks. The numbers mean nothing biologically.

| File | What it is |
|---|---|
| `reads.fasta` | The query reads |
| `sample_A.outfmt6`, `blank_01.outfmt6` | BLAST-style hit tables for a sample and a blank control |
| `taxonomy.tsv` | A synthetic taxonomy (`taxid`, `parent_taxid`, `rank`, `name`) |
| `samplesheet.tsv` | Which library is the sample and which is the blank |
| `regional_taxa.tsv` | A toy regional species list (used for the ecological badge) |

## Run it

From the Fillet source folder:

```bash
fillet classify --input examples/synthetic/sample_A.outfmt6 examples/synthetic/blank_01.outfmt6 --sample-id sample_A blank_01 --query-fasta examples/synthetic/reads.fasta examples/synthetic/reads.fasta --taxonomy-tsv examples/synthetic/taxonomy.tsv --sample-sheet examples/synthetic/samplesheet.tsv --regional-taxa examples/synthetic/regional_taxa.tsv --no-uniqweight --min-direct-reads 1 --min-composite-authenticity 0 --min-composite-authenticity-v2 0 --outdir demo_out
```

The last three filters are relaxed because the toy has only a few reads; real runs use the defaults.

Then look at what was written and open it in the GUI:

```bash
fillet gui demo_out/fillet.fillet
```

You will see a small taxonomy tree with evidence-tier symbols beside the nodes. Click a node to see its spider chart. The
other files in `demo_out/` (`fillet.taxon_summary.tsv`, `fillet.FINAL_read_classifications.tsv`, ...) are the same
tables a real run writes; `docs/OUTPUT_STRUCTURE.md` describes them, and `docs/READING_RESULTS.md` explains the symbols.

To draw the evidence heatmap from the same file:

```bash
fillet plot --type evidence-heatmap -i demo_out/fillet.fillet -o demo_out/evidence_heatmap
```
