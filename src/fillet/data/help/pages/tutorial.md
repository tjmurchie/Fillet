Fillet needs three databases: the NCBI nt snapshot (the reference sequences that RefKing and LAST work from), the NCBI taxonomy, and a KrakenUniq screening database. You set them up once and reuse them for every run.

Fillet gives its best results when biogeography and sample age are also taken into account. That needs an ecological plausibility table, which you build for each site after your sample metadata is loaded.

## What you need to do

1. **Once per computer:** get the three databases (below). The Databases step of a run points Fillet at them, and the wizard can download and build them for you (Set up databases).
2. **For every run:** load your sample metadata (including each site's latitude, longitude and age), then, if you want a regional plausibility table, build or choose it (Plausibility step, or Set up a site); otherwise per-sample plausibility is used automatically.
3. Choose your settings and launch. This page changes nothing in the run; you can skip it and return from the Welcome page.

## 1. The three databases

**NCBI nt.** The nucleotide collection in BLAST format. RefKing takes every reference sequence from this local copy, so it must be complete. It is very large (about 1.0 TB on disk); a download took about 13 hours, and often takes more than a day; it is resumable, so an interruption only pauses it. `fillet download-nt` downloads it, builds an index of its accessions (required by the screening-database build, and it speeds up RefKing), checks a sample of records from every volume to catch a damaged download, and writes a manifest with the snapshot date read from the database itself.

**NCBI taxonomy.** The tree of life as NCBI names it (nodes.dmp and names.dmp). Every taxon Fillet reports is a node of this tree. A small download, about 4.5 GB once extracted, that takes minutes. `fillet download-nt` fetches it together with nt; `fillet update-taxonomy` fetches it on its own.

**KrakenUniq screening database.** Built from the same nt snapshot, holding complete bacterial, archaeal and viral genomes, organelle genomes and barcode markers, but no eukaryote nuclear genomes. Stage 1 matches every read against it to decide which taxa RefKing should build references for. `fillet build-kraken-db` builds it from the nt copy, the taxonomy and the accession index. Choose the size that fits the computer that will run the build:

| Build size | Memory needed | Disk needed during the build | What you give up |
|---|---|---|---|
| workstation | a few hundred GB | about 400 GB | the most k-mer resolution |
| server (default) | about 1 TB | about 1.4 TB | a little resolution |
| hpc | at least 1 TB | about 1.5 TB | nothing: the full screening library (about 740 GB) |

Server and hpc give nearly the same database; if the computer has about 1 TB of memory and 1.5 TB of free disk, choose hpc.

**Measured on a 128-core, 2 TB RAM Linux server.** The full screening database took about 20 hours to build with about 100 threads and holds about 680 to 740 GB. Later, each regional batch builds its own alignment database: 40 to 48 hours and 450 to 560 GB. Single measurements, not guarantees.

**Snapshots and provenance.** nt changes every week. The nt snapshot date comes from the manifest beside the database; with no manifest the folder name is used and marked "from folder name". It is recorded in the registry and every run's profile. The wizard reports whether nt and the taxonomy are "paired" with the screening database, or "NOT paired", and says when it cannot check. A successful build from a wizard-written script saves its folder as your path and the wizard tells you at its next start. Keep one dated folder per snapshot and never mix files from two.

**Order and time budget.** Taxonomy (minutes) -> nt (hours to days) -> accession index (several hours) -> integrity check (optional if the nt download already ran it) -> screening database (about a day). Run them in the order shown; the wizard's Set up databases step writes one script that does so, skips steps whose results already exist, and resumes where it stopped. Plan for about 2.5 TB of free disk for a full set.

## 2. The plausibility table (optional)

Fillet can weight each taxon by how plausible it is at your site and for the age of your sample, using modern occurrence records from GBIF and a bundled database of fossil, pollen and archaeological records. A taxon recorded within the site area counts for more; one recorded only on another continent, with many fossils far away and none nearby, can be marked implausible. The weighting is soft: no taxon is ever removed on this evidence alone, and a taxon with no records at all stays neutral.

You describe a site as a point with a precision (precise 15 km, site 60 km, local 200 km, region 600 km) or as a bounding box, plus the sample age in years before present; the search area widens with age. Fillet queries GBIF for the organism groups you choose (animals and plants by default), judges the fossil records by distance, landmass and age, and writes a table of taxa and weights with a provenance file beside it. GBIF and the online fossil queries (Neotoma and PBDB) need a network connection and the FlyGuide tool from TackleBox; without either, only the bundled database is used. The fossil layer applies only to samples older than 500 years.
By default Fillet builds a plausibility table for each sample when the run starts, from the latitude, longitude and age in your sheet (it needs FlyGuide and a network connection then): nothing to build. For offline or repeatable runs, build a curated regional table: the validated route. Set up a site lets you draw the site on a map, build and review the table, and register it for the run profile.