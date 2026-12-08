# The Fillet launch wizard

The launch wizard is a guided way to set up a Fillet run. It collects the inputs, databases and settings you want,
checks them, and writes three things: a run profile (`<name>.fillet_run.toml`) that records every choice, a launch
script (`launch_<name>.sh`) that starts the run safely, and a short `README.md` that says what was saved. It never
changes how Fillet classifies reads: it only builds the command you would otherwise type, shows you the command, and
(if you ask) starts it.

The wizard covers five kinds of work:

| Workflow | What it sets up | Command it builds |
|---|---|---|
| Batch | Many libraries listed in a sample sheet | `fillet batch` |
| Single sample | One library from reads, a FASTA file or an existing alignment | `fillet metagenome` |
| Reclassify | Alignment files you already have | `fillet classify` |
| Set up databases | Download NT and the taxonomy, build the screening database | `fillet download-nt`, `fillet update-taxonomy`, `fillet build-kraken-db` |
| Set up a site | One site's plausibility table | `fillet plausibility` |

Settings you do not change keep Fillet's defaults, and a profile only lists settings that differ from the defaults.

New here? [GETTING_STARTED.md](GETTING_STARTED.md) walks through the wizard page by page, with what to choose and why, and
then shows the same run on the command line.

## Starting the wizard

Once Fillet is installed with the GUI packages (`pip install -e ".[gui]"` from the source folder), start the wizard from a terminal:

```bash
fillet wizard                      # open the wizard
fillet wizard my_run.fillet_run.toml   # open it on a saved profile
fillet wizard --text               # the terminal version, no window needed
fillet wizard --text --skip-presetup   # terminal version without the Pre-setup introduction
fillet wizard --monitor [PATH]     # follow a run that is already going (see Monitoring below)
fillet wizard --resume PATH        # reopen after a handed-off plausibility build, a draft or a profile
```

From the main Fillet window use **File > New analysis (launch wizard)...** (Ctrl+Shift+N), the **Run...** button on
the toolbar, or **File > Open run profile...** to open a saved profile. The wizard opens in its own window next to the
main window; opening it again raises the window that is already open. The single-sample run dialog is also still
available as **Analysis > Legacy run dialog...**.

From a source checkout that is not installed (for example a feature branch), run it in place; nothing needs to be
installed or packaged beyond the existing `fillet` console script:

```bash
PYTHONPATH=/path/to/checkout/src python -m fillet.cli wizard
```

If the GUI packages are not installed, `fillet wizard` prints one message that says so and names the terminal version,
and exits without a window. `fillet wizard --text` and `fillet run` need nothing beyond the core install.

## The pages

The steps are listed on the left; click one to jump to it (Alt+1 to Alt+9 jump to the first nine steps; Alt+0, Ctrl+Alt+1 and Ctrl+Alt+2 jump to steps 10, 11 and 12). Each page has a Help panel (hide it with "Hide help >"); press F1 on a setting for its explanation. Ctrl+K opens the settings search box at the top of the sidebar: type a word or flag and choosing a result jumps to the page, raises the Advanced level and opens the section. Pages that do not apply to the chosen workflow are not shown.

| Page | What you do there |
|---|---|
| Pre-setup | A skippable explanation of the three databases Fillet needs (NCBI nt, NCBI taxonomy, KrakenUniq screening database) and of the plausibility table, with buttons to set them up. Sizes and times quoted there were measured on a 128-core, 2 TB RAM Linux server: nt about 1.0 TB (about 13 h to download), full-size KrakenUniq database about 740 GB (about 20 h with about 100 threads), and each regional batch later builds an alignment database of 450-560 GB in 40-48 h. They are single measurements, not guarantees; the one table of sizes and times is the [Resources table](INSTALLATION.md#resources) |
| Welcome | Read what Fillet needs and see the tools found on this computer under "Detected on this computer" (**Check tools again** looks again, **Show versions** asks each tool for its version; the FlyGuide folder, needed for modern GBIF records in per-sample plausibility, is listed too and is optional). **Open an existing profile...**, **Import a config TOML...** and the Recent links reopen earlier work |
| Mode | Name the run and choose what you want to do |
| Set up databases | Only for the database workflow: choose what to download or build and where it goes |
| Site | Only for the site workflow: mark a place on the map, give the age, build a plausibility table (see below) |
| Databases | One-time choice of the three databases (see the local database registry below) |
| Samples | Point to the sample sheet (batch) or the reads or alignments (single sample, reclassify); the sheet is shown as a table that you can edit. Two tabs: Libraries (the columns a run needs) and Full metadata (every column of the sheet); either can be popped out into its own window |
| Simulation | Only when the Samples page says the data are a simulated dataset (the tick box is at the top of the Samples page in every workflow; ticking it also shows the manifest and metadata file boxes with Create template and Format help buttons, and the Simulation step has template buttons for the manifest, the metadata and the design table): record what was simulated (a table of taxa with their reference accessions, read counts, proportions and damage, with a taxon type-ahead, paste and load). It writes the ground-truth manifest the run grades against and a design table with the full record, and keeps the table in the profile. It also holds the grading choice (at the end of the run, or "grade later": the run does not read or apply the truth, and the wizard writes the `fillet score-simulation` command that grades it afterwards). Grade later is NOT a blind benchmark: read names still carry the reference accession, the later grade is raw-only (no final-gated tables, no dedup-dropped true negatives), so it is approximate and not comparable with grading at the end of the run. The page also holds the NT accession index, the minimum resolution fraction and Strict, and a Check the simulation button (resolves the accessions, previews read names). A last block, Describe how it was simulated, is a small form (simulator, read length, fragment lengths, damage model and rates, coverage, notes) that writes the file `--simulation-metadata` reads; a Paste a command box fills it from a `gargammel` or `art_illumina` command line (only the flags it is sure about; the rest are listed as not used). Its table errors appear in the Validation list and stop Save and run. See `FILLET_MANUAL.md` section 2.2 |
| Map | Batch only: place the samples on a world map and set the area (search region) the plausibility check covers; see "Map detail: offline and online" below |
| Fossil | Optional: list the organisms already known from the excavation (a table with a taxon type-ahead, at site or sample level). Taxa listed here are treated as confirmed by the plausibility step |
| Plausibility | Highly recommended, done after the sample metadata is loaded: say how ecological plausibility is checked (none, one regional table, or per sample) |
| Key decisions | The few choices that change results the most, each with a recommended value and the reason |
| Advanced | Every other option, grouped as in the pipeline, with its default and what it does (filter box on top). In the alignment group, LAST aligns each read over its whole length by default (`lastal -T 1`), so terminal damage is measured rather than clipped away; `--no-last-whole-read` restores local alignment |
| Compute | Threads and the output folder |
| Review | The summary, the settings that differ from the defaults and why, the checks, and previews of the files that will be written |
| Save and launch | Choose a folder, save, and optionally start the run |

The **Save** button at the bottom right (Ctrl+S) opens a Save as dialog: type the file name for the run profile
(`<name>.fillet_run.toml`) and choose where it goes. The name becomes the run name, and the launch script, README and
manifest are written next to it under the same name. A list of every file written is shown afterwards.

Checks run while you work. Errors (for example a missing file) block saving; warnings can be acknowledged. The
checks are the ones `fillet run --check` runs, so the wizard window and the command line always agree.

A complete list of every option, its flag, default, status and reason is in [OPTIONS_REFERENCE.md](OPTIONS_REFERENCE.md).

### Key decisions

The Key decisions page shows three choices worth a conscious decision (K1, K3, K8; two for a single sample, which has no shared database). Each card is one question with one
badge (`Recommended: X`, or `Changed (recommended: X)` when you moved it), a one-line reason, the setting itself with a `?`
right after its name, and a collapsed "More detail" (when to change it, risk, measured effect). "Decided on other pages"
lists K5, K6, K7 and K10 with their live state (a `!` when there are no blank controls or a library lacks its UDG
treatment) and a link. "More key decisions (advanced)" holds K2, K4 and K9; it opens by itself when something inside is changed
or has an error. The options that moved to Advanced stay reachable ("Related fine-tuning (N settings, M changed) is on
Advanced ->"), and "Reset all to recommended" still puts them back. Answering nothing keeps the defaults.

| Card | Question | Where set |
|---|---|---|
| K1 | Which reference sequences should the database contain? (`--ref-mode`; default `organelles-prokaryotes`; the choices `organelles-only`, `organelles-markers` and `full` are not offered because per-kingdom caps override them for every taxon of known kingdom, so they would change nothing; they stay valid on the command line and a loaded profile that holds one still shows it) | on the card |
| K2 | How strict should the first screening be? (`--min-kraken-unique-kmers`, `--min-kraken-reads`; the screener is on Advanced and Databases) | in "More key decisions" |
| K3 | How should ancient-DNA damage be used? (`--damage-mode`; the damage threshold is on Advanced) | on the card |
| K4 | Should broad groups above genus also be judged by the second authenticity score? (first cut-off, composite version, minimum direct reads; the v2 cut-offs and the outside-best-hit options are on Advanced) | in "More key decisions"; recommendation: keep every default |
| K5 | Should geography and age inform the result? | checklist; Plausibility page |
| K6 | Do you have negative controls (blanks)? | checklist; Samples page |
| K7 | How were the libraries built? (platform, UDG treatment) | checklist; Samples page |
| K8 | One shared reference database for the batch? (`--shared-db`; `--max-seqs-per-taxon` is on Advanced) | on the card; reuse of an existing LAST database on Databases |
| K9 | Is the community of a special kind? (`--mode`; the profile `mixed` equals `auto` today) | in "More key decisions" |
| K10 | How much of the computer should the run use? | checklist; Compute page |

Every setting carries a four-part tooltip (what it is, why that default, what it changes, when to change it) and a status
(validated, provisional, opt-in, experimental, deprecated) so that settings outside the validated v1 defaults are marked.

### Plausibility choices

Ecological plausibility (see GETTING_STARTED.md, section 8) can be set to: none; one curated regional table used for every
sample (listed first and marked Recommended when one is available or registered); or per-sample tables built from each
sample's location and age (the command-line default; needs FlyGuide and a network connection for modern records). The
page can view and edit a table (saving writes an `_edited` copy), warns about very large tables, and can build one
in the window with a progress screen or hand the build to the terminal (`fillet wizard --resume <completion.json>`
reopens the wizard afterwards on the finished table). A regional table with none set raises a warning. Bounding box,
margin and age are saved in the profile.

A new run opens on per-sample plausibility (the command-line default), so plausibility is on for every new run; the top of
the Plausibility page says so in one line ("Plausibility is ON for this run ..." or, in the other modes, what is missing). For
offline or exactly repeatable runs, choose one curated regional table.

#### Checking the plausibility setup, and what to do when it fails

The per-sample mode needs FlyGuide, network access to GBIF and (for samples older than 500 years) the palaeo database that ships
with Fillet (`src/fillet/data/palaeo_db/builtin_palaeo.sqlite`). Recommendation: use per-sample when the network and FlyGuide are
there; build the curated regional table once when they are not, or to repeat a run without the network.

* **Check plausibility setup** (button on the Plausibility page) runs the checks without starting anything: FlyGuide found; GBIF
  reachable (one short request with a 4 s time limit; it never hangs); the bundled palaeo database present (a loud message
  with how to get it when it is missing); free space for the cache (1 GB); and the time to expect (a few minutes per distinct site).
  The same checks appear on the Review page, in the terminal wizard (`fillet wizard --text`) and in the output of
  `fillet run --profile P --check` (there it is printed on stderr, and only when a check fails, so stdout stays the window's
  report). The GBIF request is therefore sent automatically, without a button press, whenever the per-sample mode is chosen and the
  Review page, the Save and launch readiness check, the terminal wizard or `fillet run --profile P --check` is opened or run. It is one
  GET to `https://api.gbif.org/v1/` and sends no data from your samples. Set the environment variable `FILLET_WIZARD_NO_NETWORK_PROBE=1`
  before starting Fillet (for example `FILLET_WIZARD_NO_NETWORK_PROBE=1 fillet wizard`) to skip it; the check then reports
  "network probe switched off" and does not count as a failure. The run itself still needs GBIF in the per-sample mode.
* **When a check fails** the page offers three safe alternatives, each with its consequence in plain words:
  1. *Use a curated regional table* (build it from the box of your sites, or choose an existing file): works offline once built.
  2. *Continue with the bundled palaeo database only*: builds a regional table from the fossil and pollen records that ship with
     Fillet (no modern records, no network). Lost: modern organisms of the place; samples younger than about 500 years get nothing from it.
  3. *Skip plausibility for this run*: asks first. The results then have no ecological line.
  The choice is written to the profile (`[wizard.plausibility_fallback]`, ignored by `fillet run`) and to the run manifest
  (`"plausibility": {"mode": ..., "fallback": {...}}`). Changing the mode by hand afterwards makes the record stale and it is no longer reported.
* **Common failures** each carry a "What to do" line: no network, GBIF timeout, GBIF rate limit, an empty result for the box,
  FlyGuide missing, disk full, palaeo database missing. A build that stopped can be continued with `fillet wizard --resume`;
  records already fetched stay in the cache.

### Map data licences

The site map bundles Natural Earth (public domain), NOAA ETOPO1 (public domain) and RESOLVE Ecoregions 2017 (Dinerstein et al.
2017, CC BY 4.0, a modified copy). Full notices are in the `NOTICE` file and `src/fillet/data/map/README.md`.

### Map detail: offline and online

The map always works offline from the bundled data, and **finer map detail is opt-in: it is OFF by default and nothing leaves
your machine until you tick it** (the *Enable finer map detail* box in the Layers panel, or the *Finer detail (sends tile
locations)* box above the map; an explicit choice, on or off, is remembered between sessions, and until you have made one the
Map page carries a short note explaining what ticking it sends). With it ticked the map also loads finer elevation and bathymetry tiles, coastlines, borders, states and
provinces, major roads and more cities for the visible area as you zoom, in the background, and caches them under
`$XDG_CACHE_HOME/fillet/map` (capped at 400 MB). Ticking it sends network requests, and this is exactly what is sent: for each
elevation tile, its zoom level and tile numbers (z/x/y) on the fixed global tile grid go to Amazon S3, at no finer than the
granularity set by **Finest online detail (tile size on the ground)** in the Layers panel (10, 20 or 50 km; default 20 km;
remembered between sessions), plus your computer's IP address, as for any web request; the client name is the generic
`Fillet-map/1.1` (no e-mail address, user name or host name), and nothing else is sent (no coordinates, no sample names).
Past that limit the map still zooms freely but draws the finest cached or bundled data, enlarged, and makes no new request;
the corner says "Online detail limited to ~20 km tiles to protect site locations". The whole-world Natural Earth outline packs
are downloaded from GitHub; they are the same files for every user and which one is fetched depends on the zoom level and
the layers that are on, not on where you look. Untick it to keep the map fully offline; nothing is requested while it is
unticked.

**Site marker size** (Layers panel: Exact point, 5, 10, 20 or 50 km; default 20 km; remembered) draws every sample on the map as
a translucent disc whose radius is that true ground distance (with a few pixels as a minimum so it stays visible zoomed out),
so that screenshots and presentations do not show exact locations. It affects only what the map widget displays: the
coordinates in the sample table and the GBIF search region are unchanged. Every request has a time limit, is abandoned when the map is closed, and may only use https.
Compute nodes usually have no internet anyway; the map runs on the machine where you use the wizard, and finer map
detail never changes the analysis. A note above the map says "Finer detail is off - enable it to load sharper terrain online",
"Online: finer detail loads as you zoom and is cached" or "Offline: bundled map detail only (no connection...)", and a line in the corner of the map says "Detail: bundled", "Detail: online tiles cached" or
"Detail: offline". Sources and licences are in `src/fillet/data/map/README.md`.

### Legend, scale bar and north arrow

The map draws four overlays itself, so they appear in any screenshot of the map and never block panning or placing dots:

* **Legend** (bottom left, fold it with its header): swatches for the *Ecological plausibility search area*, *Sites / samples*
  and the *Selected sample*. Click a swatch to choose that colour in a colour dialog; it applies at once and is remembered
  between sessions. *Reset colours* restores the defaults, which differ from each other and from the map in the light and the
  dark theme. The region outline, fill and handles, the sample dots and the site discs all use these colours.
* **Scale bar** (bottom left, under the legend): a 1, 2 or 5 x 10^n km bar about 80 to 160 px wide that follows the zoom and the
  latitude of the view centre. The map is a plate carree projection, so the bar is exact along that parallel and distances
  stretch towards the poles. Click it to switch between kilometres and miles (remembered).
* **North arrow** (bottom right): the map is always north-up.
* **Search-area note**: the words "Ecological plausibility search area (GBIF query region) - be generous" are drawn on the map in
  a small plate, word-wrapped over as many lines as needed (never shortened), inside the area when it fits, otherwise above or
  beside it, and always fully in view; it reflows as you zoom or resize. The same words wrap in the Region box beside the map.

### Saved map data (for the browser map window)

The Map step's data are stored as: the `latitude` / `longitude` (and `age_years`) columns of the sample sheet; the search area as
a region in `<run name>.plausibility_region.json` / any `regions.json` (`{"version": 1, "regions": [...]}`: `kind` `bbox` or `polygon`,
`bbox` or `rings` as `[lon, lat]`, `realm`, `coastal_buffer_km`, `mask`, `source`); and the versioned site snapshot
`{"version": 1, "samples": [{"name", "lat", "lon", "age_years"}], "regions": [region + "signature"]}` that a later phase stores
in the `meta` table of the `.fillet` file under the key `site_geo_json`. `fillet.wizard.mapdata.load_site_geo(path)` reads a
snapshot, a regions file or a `.fillet` file (it returns `None` for a `.fillet` file written before the snapshot existed);
`mapdata.combine(sheet, regions)` builds the same object from a sample sheet and a regions file. The browser map window and the
write into the `.fillet` file are not part of this release.

### Setting up a site

Choose "Set up a site (plausibility table)" on the Mode page, or press "Set up a site..." on the Pre-setup or Plausibility page.
The Site page shows a world map: click to place a point, or draw a bounding box (a box may cross the 180 degree line; the
search then covers both sides of it). The coordinate boxes and the map follow each other. Give the age of the samples (the
era it falls in is shown), the organism groups, and whether to use modern GBIF records, fossil and pollen records, or both.
Modern records need a network connection and the FlyGuide tool; without FlyGuide the table uses fossil and pollen records
only, and the page says so. Fossil and pollen records are used for samples older than 500 years.

"Build site table" saves the files and starts the build on the Save and launch page, where the console and Stop button are.
Besides the optional map tile and pack fetching described under "Map detail: offline and online" (off unless you tick the
finer-map-detail checkbox), this is the only step that uses the network. A finished table is registered as a `regional_table` in the database registry,
and "Use this site table in a new run" starts a batch run that uses it. On the Plausibility page of a run, the one-regional-table
mode lists the registered site tables, and the per-sample mode has "Pre-build the tables for this sheet now", which fetches the
records for every distinct site in the sheet so the run finds them in the cache. The cache folder must be the same one the run
uses (the `eco-cache-dir` option), also when the run happens on another computer. The same table can be built without the window:
`fillet run --profile site.fillet_run.toml --emit` writes the script for a saved site profile, or run `fillet plausibility` directly.

## The run profile

A profile is a TOML file that lists only the settings that differ from the defaults, grouped in tables:

```toml
[profile]
spec_version = "1.0"
name = "sampleA"
workflow = "metagenome"

[inputs]
fastq-r1 = "/data/reads/sampleA_R1.fastq.gz"
fastq-r2 = "/data/reads/sampleA_R2.fastq.gz"
sample-id = "sampleA"

[databases]
blast-db-dir = "/data/ncbi-nt/nt"
kraken-db = "/data/kraken/nt_db"
nodes = "/data/taxonomy/nodes.dmp"
names = "/data/taxonomy/names.dmp"

[outputs]
outdir = "/data/results/sampleA"

[compute]
threads = "60%"

[options]
min-kraken-unique-kmers = 75

[config.weights]
habitat_prior = 0.2

[launch]
method = "nohup"
```

Keys are the names the wizard shows; the `[config.*]` tables hold scoring settings that exist only in the
configuration file. A JSON schema for editors is in `src/fillet/data/wizard/fillet_run.schema.json`. Comments added to
a profile by hand are not kept when the wizard saves it again; use the `description` field for notes.

## Running a profile without the window

```bash
fillet run --profile my_run.fillet_run.toml --check          # validate only; exit 1 on errors
fillet run --profile my_run.fillet_run.toml --print-command  # show the exact command
fillet run --profile my_run.fillet_run.toml --emit           # write the launch script and README
fillet run --profile my_run.fillet_run.toml                  # run it in this process
```

`--profile` can be repeated to run several profiles in order; the sequence stops at the first failure. `--strict`
treats warnings as failures, and `--tiers cheap,medium,heavy` chooses which checks run (the heavy checks call
`blastdbcmd` and probe tool versions). `--yes` (`-y`) is passed through to the workflow to skip its confirmation prompt, and
`--folder DIR` sets where `--emit` writes the generated files (default: next to the profile).

## Starting a run

The Save and launch page saves the files and then starts the run in the way you choose:

| Method | What happens |
|---|---|
| Screen session | The run goes into a detached `screen` session named after the run; it survives logout. Recommended for long runs. A session with the same name is never replaced. |
| Background (nohup) | The run is detached with `setsid` and `nohup`; use it when `screen` is not installed. |
| New terminal window | The launch script opens in a terminal emulator that is found on this computer. |
| In this window | The run starts as a child of the wizard and its output appears in a console; closing the window stops it. |
| Do not start | Only the files are written. |

Before and after you press Save, the page lists the files with their full paths (a "Files" card: before Save it is titled
"Files that Save writes", after Save "Saved N files into <folder>" with the paths that were written) and a "Commands" card
with every command that starts and follows the run, each with a Copy button. "Copy all commands" puts them on the
clipboard; "Save commands to file..." writes them to a text file you choose (default `<folder>/<name>.commands.txt`) and
then says "Commands saved" with the full path. The commands file is written only by that button, never by Save.

You can also start a saved run later: `bash launch_<name>.sh` (background), `bash launch_<name>.sh --print` (show the
command and start nothing) or `bash launch_<name>.sh --foreground` (run in the terminal).

### Checks and reminders before launch

* **Already have the databases?** The top of the Pre-setup page has a card where you enter the folder of each database you
  already have (NCBI nt BLAST, NCBI taxonomy, KrakenUniq). Each folder is checked as you type; "Find them in a folder..."
  looks for all three; "Save and register" registers the good ones in the database registry (`registered_manually`) and
  stores them in the per-user paths file (`~/.config/fillet/user_paths.toml`, or the file named by `FILLET_USER_PATHS`), and
  the confirmation names both files. Every new run is filled from that file when it reaches the Databases step. The card
  is open while a database is missing and collapses once all three are valid.
* **Database status.** The Pre-setup and Databases pages show, for each of the three databases, a green check when it is
  set up, its snapshot date and build information (read from manifests and file dates only; the screening database
  itself is never opened). If one is already set up the page says so and offers a secondary "Create new". A pairing
  check says whether the screening database was built from the chosen NT snapshot and taxonomy (paired / NOT paired /
  unknown). After a detached build finishes, the wizard offers "A newer database was built: use it?" and never switches
  silently.
* **Readiness checks (Review page).** Blockers: a needed program is missing (for example `blastdbcmd`). Warnings:
  FlyGuide not found, the screening database is larger than 80% of this computer's memory, little free disk space in the
  output folder, `screen` or `nohup` not available. Notes: steps that need the network.
* **Reminder dialog.** Before a long task (a run, a database set-up, a plausibility build) the wizard shows how long it
  usually takes and, when it is handed to the terminal, the exact command, how to reattach, and that it continues after
  the window closes. "Do not show again" is remembered per kind of task.

### Drafts, templates and reproducibility

* **Autosave and recovery.** The wizard keeps an autosaved draft of the run you are setting up (profile, edited sample
  sheet, fossil table) with a short history of snapshots. After a crash or an accidental close the next start offers
  "Recover your work": Recover draft, Open draft (read only), Keep for later, Delete draft, Decide later. Delete draft asks
  first, then deletes the draft's folder for good (it cannot be undone); a draft that an open wizard window is using is
  never deleted, and only folders directly inside the drafts folder can be deleted. The folder is `~/.config/fillet/wizard_drafts`
  (`$FILLET_DRAFTS_DIR` overrides it).
* **Templates.** A templates bar offers empty tables with the real column names (metadata sheet in Essential, Ecology and
  Full variants, fossil table, plausible-taxa, never-implausible and captive-prone lists, regional table) with an
  explanatory columns file. Fill one in with a spreadsheet program, save it as tab-separated text and load it with "Load a
  filled template"; the wizard says in plain words whether a run can read it. A file is never overwritten.
* **Column cues.** The coloured band under a column name in the sample tables has three meanings: blue, *Essential* (needed
  for the run; these are the columns of the Essential column set), green, *Enables a feature* (optional, but filling it
  switches something on, for example age_BP gives age-scaled plots; hover the header to see which), and dashed grey, a
  column that is not in your sheet yet and is added when you type in it. There is no separate "required" category: a column
  is either Essential or not, and the others are optional.
* **Per-user paths.** Database folders you choose are remembered in `~/.config/fillet/user_paths.toml` (`$FILLET_USER_PATHS`
  overrides it) and pre-fill later runs.
* **Reproducibility manifest.** Every save also writes `<name>.fillet_run.manifest.json`: time, Fillet version, tool
  versions, database identities and dates, input file sizes and times (a checksum only for small files), the profile's
  checksum and the non-default settings. It never makes a save fail.

## Monitoring, stopping and resuming

* **Follow a run from anywhere.** `fillet wizard --monitor` opens a progress window (elapsed time, estimate, percent, live
  log, Stop) for a run that is going or finished; give the run's `<name>.launch_state` folder, its launch script or its
  output folder, or give nothing to pick from the runs started from the wizard on this computer. With `--text` it prints
  one status report in the terminal instead. Closing the monitor never stops the run.
* **Closing the wizard window** does not stop a run that was handed to screen, nohup or a terminal; a run started "in
  this window" stops with the window.
* **Reopen where you left off.** `fillet wizard --resume PATH` accepts a plausibility build's `completion.json` or state
  folder, a draft folder, or a run profile, restores the settings and shows the result. It never starts a run.

* Watch a screen run with `screen -r <session>` (leave with Ctrl+A then D) or follow the log with
  `tail -f <outdir>/fillet_launch_console.log`.
* For a batch, `fillet batch-status --outdir <outdir>` prints a progress table.
* In the in-window console, the stage list and progress bar update as the pipeline reports; **Stop** asks the run to
  stop at once (finished stages are kept) and offers a firmer stop if the run does not end within a short time.
* To stop a background run from a shell, `kill -INT -- -$(cat <name>.launch_state/pid)` (the minus sign signals the
  whole run). A run the wizard did not start is never stopped from the wizard.
* The launch script records `started`, `pid`, `starttime` and `exit_code` in `<name>.launch_state/`. The exit code is
  the word `running` while the run goes and is written when it ends, including after Ctrl+C or a termination signal;
  it is not written after `kill -9`, an out-of-memory kill or a reboot.
* To resume, run the same script again; finished stages are reused.

## Local database registry

The wizard and several commands share a small registry of the databases on this computer, so that you pick a database
once and every later run uses the same, dated choice.

* **Location.** `~/.config/fillet/databases.json` (or `$XDG_CONFIG_HOME/fillet/databases.json`). Set
  `FILLET_DB_REGISTRY` to use a different file, for example one shared by a lab. The file is a small versioned JSON
  document; it is written atomically, and a missing or damaged file simply reads as empty with a warning.
* **What it stores.** For each database: an id, its kind (NT BLAST, taxonomy, screening database, LAST database,
  uniqueness index, regional table, fossil table, custom references, palaeo database), its path, the snapshot dates it
  carries (NT snapshot, taxonomy, screening build) and where each date came from, how it was registered (built by
  Fillet, registered by hand, or discovered), and links from a screening database to the NT and taxonomy it was built
  from.
* **It never changes a database.** `forget` removes the registry entry only; the files are never touched.

### Commands

```bash
fillet db list [--kind KIND] [--json]            # the registered databases and their dates
fillet db register PATH [--kind KIND] [--id ID]  # add one (dates are read from its manifest or folder name)
fillet db forget ID                              # remove the entry (not the files)
fillet db scan ROOT [ROOT ...] [--register]      # look below folders for databases; add them with --register
```

`register` also accepts `--nt-snapshot-date`, `--taxonomy-date` and `--kraken-build-date` to override a detected date,
`--notes`, `--skew-note` (record that a date difference is intended), and `--link-nt` / `--link-taxonomy` to tie a
screening database to the registry ids it was built from. `scan` reads only, unless `--register` is given, and
descends four folder levels by default (`--max-depth`).

### Automatic registration

The commands that build or download databases register what they produced when they finish: `fillet download-nt` (the
NT snapshot and the taxonomy), `fillet update-taxonomy`, `fillet build-kraken-db`, `fillet build-palaeo-db` and
`fillet build-db` (a LAST subset database). A registry problem never makes one of those commands fail. The scripts
the wizard writes for the prepare workflow also run a `fillet db scan --register` step after a successful build.

### How the wizard uses it

The Databases page lists the registered databases with their dates and offers sets that fit together: a screening
database with the NT snapshot and taxonomy it was built from, then one set for each remaining NT snapshot with the
nearest earlier taxonomy. Sets without a date difference come first, then newer before older. **Use this set** fills the
paths on the page; typing a path by hand clears the registry choice. **Scan folder...** looks for databases below a
folder, and **Forget** removes an entry. The chosen ids and dates are recorded in the profile (`[provenance]`), the
script header and the README, so the databases of a finished run can be reported in the methods.

### Date skew

The NT snapshot and the taxonomy dump are separate downloads and often carry different dates. The wizard reports
differences instead of hiding them:

* Warning: the screening database was built from a different NT snapshot or taxonomy than the one you chose.
* Warning: the NT and taxonomy dates differ and nothing records that this was intended ("unrecorded date skew").
* Information: the dates differ but the screening database's build manifest (or a `--skew-note`) records that very
  pair; the difference is shown with its number of days.
* Information: a date is unknown.

Any difference is reported; there is no day-count cutoff. A warning needs one confirmation before saving and does not
stop the run.

## Files the wizard writes

| File | Purpose |
|---|---|
| `<name>.fillet_run.toml` | the run profile |
| `launch_<name>.sh` | the launch script (setup runs: `prepare_databases_<name>.sh` or `prepare_site_<name>.sh`) |
| `<name>.README.md` | what the run is, the databases and dates, the settings that differ, and the start, watch, stop and resume commands |
| `<name>.config.toml` | only when scoring settings were changed; passed to the run with `--config` |

The previews on the Review page show exactly what Save writes.

Saving never silently replaces the files of another run. Re-saving a run over its own files (the profile you opened or saved
earlier) is a normal update. When a different run with the same name already has files in the chosen folder, the window asks
before replacing them (the default answer is No, which returns to the page so that you can change the run name or folder), and
`fillet wizard --text` asks "Overwrite them?" (the default answer is No, which saves this run under a numbered name such as
`my_run_2` instead). `fillet run --profile P --emit`, which cannot ask, also writes under a numbered name when the name is taken
by another run. File names and script comments are made from the run name with every character other than letters, digits, `.`,
`_` and `-` replaced, and control characters (such as a line break) are replaced by spaces.

When a batch reuses an existing LAST database (Databases page, `--skip-build-db`), the folder you give (`--last-db-prefix-base`)
is the folder that holds the batch database files `batch_shared.*` (an earlier batch's `shared_last_db` folder). It is not a
per-library folder. Only with `--no-shared-db` does it hold one sub-folder per library (`<folder>/<library>/<library>.*`).

## Troubleshooting

* **"The launch wizard window needs the optional GUI packages".** Install them with `pip install -e ".[gui]"` from the source folder, or use
  `fillet wizard --text`.
* **The window does not appear over SSH.** Use `fillet wizard --text`, or run `fillet wizard` where a display is
  available and move the saved profile to the server; `fillet run --profile` works without a display.
* **Save is disabled.** The Review page lists the errors; click one to jump to the setting.
* **The screen session already exists.** The wizard does not replace sessions it did not start; change the session
  name on the Save and launch page.
* **The sample sheet is slow to load.** Large sheets load in the background; the table fills in when it is ready.
* **Where are the logs?** The wizard writes its own session log (`fillet-wizard_<time>.log`) in the Fillet log folder;
  the Help menu has **Open log folder** and **Copy diagnostics** (a short report to paste into a message).
* **The registry looks wrong.** Check the file named by `fillet db list --json`, or set `FILLET_DB_REGISTRY` to a new
  path to start empty; `fillet db scan ROOT --register` rebuilds entries from the folders on disk.
