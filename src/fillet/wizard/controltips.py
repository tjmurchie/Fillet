"""Tooltip text of the wizard controls that are not catalogue options (no Qt).

Keys are ``"<page key>/<caption>"`` or ``"*/<caption>"`` in lower case, where the caption is the text of the control
(``&`` and a leading disclosure arrow removed) or, for an edit box or a combo box, its accessible name. A key may contain
``*`` as a wildcard. Each value is ``(what, why, effect, when)`` (a part may be empty) or ``("rec", "<option id>")`` to use
a catalogue option's tooltip, optionally with a replacement "what" as a third item. The text is built with
:func:`fillet.wizard.tooltips.tooltip_from_parts`.
"""
from __future__ import annotations

import re
from fnmatch import fnmatchcase
from typing import Dict, Tuple, Union

from .tooltips import tooltip_from_parts

Entry = Union[Tuple[str, ...]]

_GO = ("Opens the page where this setting is made. Everything entered so far is kept.", "", "",
       "When you want to change this decision.")

TIPS: Dict[str, Entry] = {
    # ---- mode page
    "mode/batch of libraries from a sheet (recommended)": (
        "Analyses many libraries in one run from a batch sheet, with one shared reference database and a merged report.",
        "Libraries that are classified against the same references can be compared directly.",
        "Needs a batch sheet with one row per library.",
        "Use it for a study with several libraries, controls and metadata."),
    "mode/single sample": (
        "Analyses one sample from FASTQ, BAM or pre-trimmed reads without a sheet.",
        "",
        "Without a sheet there is no per-library metadata and no merged report across libraries.",
        "Use it for a quick look at one library."),
    "mode/reclassify existing alignments": (
        "Skips cleaning, screening and alignment and runs only the classification and authenticity steps again.",
        "",
        "The alignments must already exist; nothing upstream of classification is repeated.",
        "Use it to try other classification settings on finished alignments."),
    "mode/set up databases": (
        "Downloads the NCBI taxonomy and the NT BLAST database and builds the screening database.",
        "",
        "Needs a network connection and a large amount of disk space and time.",
        "Use it for a first-time set-up or a database refresh."),
    "mode/set up a site (plausibility table)": (
        "Builds a table of the organisms that could plausibly live at a place and age, from modern and fossil records.",
        "A run uses the table to judge whether a detected taxon fits the site.",
        "The modern records need a network connection.",
        "Use it to prepare the plausibility table for a site before a run."),
    "*/run name": (
        "A short name for this run. It names the saved run files, such as the profile, the launch script and the notes file.",
        "", "A new name saves the files under the new name and leaves the old ones in place.",
        "When you want the files to carry a recognisable name."),
    "mode/description": (
        "Free notes about the run. They are saved in the run profile and do not change the analysis.",
        "", "", "When you want to remember why or how the run was set up."),
    "*/site name": (
        "A short name for this site. It names the saved table and run files.",
        "", "", "When you want to tell several site tables apart."),

    # ---- databases page
    "databases/build a refking database for this sample": (
        "Builds a RefKing reference database for this sample before alignment, from the taxa the screening step found.",
        "A database built for the sample keeps the alignment references matched to what the sample contains.",
        "Adds the build time to the start of the run. Choosing 'Reuse an existing LAST database' skips the build.",
        "Keep it for a first run. Reuse a database only when one built for the same sample already exists."),

    # ---- set-up-databases page
    "prepare_dbs/step 5: build the screening database": (
        "Builds the KrakenUniq screening database that the first screening step of a run reads.",
        "KrakenUniq reports unique k-mer counts, which Fillet uses to remove conserved-sequence false positives.",
        "A large build: about a day on a large server; a smaller build size is faster and holds fewer k-mers.",
        "Skip it when a screening database already exists and you only want to refresh the other databases."),

    # ---- samples page
    "samples/input type": (
        "Chooses the kind of input this sample starts from: paired FASTQ, single FASTQ, a BAM file or pre-trimmed FASTA.",
        "Paired FASTQ is the usual raw-read input; Fillet trims and merges the pairs itself.",
        "Starting from a BAM or pre-trimmed FASTA skips the trimming and merging that FASTQ input gets.",
        "Choose the kind that matches the files you have."),

    # ---- site page
    "site/a point": ("rec", "site.point"),
    "site/a bounding box": ("rec", "site.bbox"),
    "site/latitude": ("rec", "site.point", "The latitude of the site in decimal degrees; south is negative."),
    "site/longitude": ("rec", "site.point", "The longitude of the site in decimal degrees; west is negative."),
    "site/west edge": ("rec", "site.bbox", "The western edge of the search box in decimal degrees; west is negative."),
    "site/south edge": ("rec", "site.bbox", "The southern edge of the search box in decimal degrees; south is negative."),
    "site/east edge": ("rec", "site.bbox", "The eastern edge of the search box in decimal degrees."),
    "site/north edge": ("rec", "site.bbox", "The northern edge of the search box in decimal degrees."),
    "site/radius in kilometres": ("rec", "site.radius-km"),
    "site/precision": ("rec", "site.precision"),
    "site/use modern records (gbif)": ("rec", "site.gbif"),
    "site/use fossil and pollen records": ("rec", "site.palaeo"),
    "site/animals": ("rec", "site.taxa", "Includes animals in the table."),
    "site/plants": ("rec", "site.taxa", "Includes plants in the table."),
    "site/fungi": ("rec", "site.taxa", "Includes fungi in the table."),
    "site/birds": ("rec", "site.taxa", "Includes birds in the table."),
    "site/mammals": ("rec", "site.taxa", "Includes mammals in the table."),
    "site/reptiles": ("rec", "site.taxa", "Includes reptiles in the table."),
    "site/fish": ("rec", "site.taxa", "Includes fish in the table."),
    "site/amphibians": ("rec", "site.taxa", "Includes amphibians in the table."),
    "site/insects": ("rec", "site.taxa", "Includes insects in the table."),
    "site/vertebrates": ("rec", "site.taxa", "Includes vertebrates in the table."),

    # ---- fossil page
    "fossil/load fossil file...": (
        "Opens an existing fossil table (TSV, CSV or XLSX, or a plain list with one taxon per line) in the table below and uses it for this run.",
        "A table you already keep for the site does not have to be typed in again.",
        "The file is only changed when you save a table over it.",
        "Use it when the excavation records are already in a file."),
    "fossil/save fossil table as...": (
        "Writes the table below to a TSV, CSV or XLSX file and makes that file the fossil table of this run.",
        "The run reads a file, so records typed here only count once they are saved to one.",
        "After the first save, later changes are written to the same file as you make them.",
        "Use it after adding records by hand."),
    # ---- template bar (metadata, fossil table and the plausibility override files)
    "*/write a template file...": (
        "Writes an empty table with the real column names (and one example row if ticked) that you can fill in with a spreadsheet program or give to a colleague.",
        "A table made outside the wizard can be filled in on any computer and loaded back later.",
        "The file goes to the folder of the run's profile, or to a folder you choose once. An existing file is never overwritten: a new name with _1, _2 ... is used. The file is not used by this run until you load it.",
        "Use it to start the table outside the wizard."),
    "*/template columns": (
        "Chooses which columns the template has: Essential (what nearly every run needs), Ecology (adds age, site and coordinates) or Full (every column Fillet reads).",
        "", "Only the template file changes.", "Choose Ecology or Full when the plausibility check should use the site of each sample."),
    "*/include an example row": (
        "Adds one example row below the column names so the format is clear.", "",
        "The row is marked as an example; delete it before you load the file, or a run would use it.", ""),
    "*/also write a column guide": (
        "Also writes a short text file next to the template that explains every column and how to fill it in.", "",
        "The text file is only for you; a run does not read it.", "Tick it when someone else will fill in the table."),
    "*/template file path": (
        "The full path of the template file that was written. You can select it and copy it.", "", "", ""),
    "*/copy path": ("Copies the path of the template file to the clipboard.", "", "", ""),
    "*/open folder": ("Opens the folder of the template file in your file manager.", "", "", ""),
    "*/load a filled template...": (
        "Checks a filled-in table against the columns and rules a run uses, then uses it for this run.",
        "A mistake is easier to fix now than after the run has started.",
        "A file with problems is listed and is not used. A file that is only large gets a size note.",
        "Use it after you have filled in a template and saved it as a tab-separated file."),
    "fossil/undo": ("Undoes the last change to the table (Ctrl+Z).", "", "", ""),
    "fossil/redo": ("Redoes the change you undid (Ctrl+Y).", "", "", ""),
    "fossil/copy": ("Copies the selected cells as tab-separated text that a spreadsheet program can paste (Ctrl+C).", "", "", ""),
    "fossil/paste": ("Pastes copied cells with their top-left cell at the selected cell; rows are added when the block runs past the last row (Ctrl+V).",
                     "", "", ""),
    "fossil/insert row": ("Inserts an empty row above the selected row, or at the end when no row is selected.", "", "", ""),
    "fossil/delete rows": ("Removes the selected rows from the table (Undo brings them back).", "",
                           "The file on disk changes only when the table is saved.", ""),
    "fossil/fill": ("Fills the selected cells from the first row or column of the selection: down, right or as a series.", "", "", ""),
    "fossil/taxon to add": (
        "The organism to add: start typing a scientific name, a common name such as bison, or an NCBI taxid, and pick a match from the list.",
        "Picking a match fills in the taxid and the rank, so the run matches it exactly. A family or genus supports every taxon below it.",
        "Without a taxonomy on the Databases page the text is saved exactly as typed; use the scientific name or the taxid then.",
        "Name the taxon at the rank the excavation allows, for example Bovidae when only the family was identified."),
    "fossil/applies to": (
        "Chooses whether the record is for a whole site (or the whole run) or for chosen samples.",
        "Records from a site report usually apply to every sample at the site; a find in one layer applies to its own samples.",
        "The run matches by site name and age, so a record for chosen samples is written as the sample's site and age.",
        "Choose chosen samples only when the record is true for some libraries of a site and not others."),
    "fossil/site": (
        "The site the record applies to, taken from the sample sheet. Leave it as every site for a record that holds for the whole run.",
        "The run compares this name with the site name of each library.",
        "A name that no sample has matches nothing.",
        "Pick the site where the organism was found."),
    "fossil/samples": ("The libraries of the chosen site. Tick the ones the record is for.", "", "", ""),
    "fossil/select all": ("Ticks every library in the list.", "", "", ""),
    "fossil/clear selection": ("Unticks every library in the list.", "", "", ""),
    "fossil/older bound (years before present)": (
        "The oldest age, in years before present, at which the record applies. Empty: no limit.",
        "A record dated to a period should not support libraries from a very different age.",
        "A library with an age outside the two bounds is not matched; a library without an age ignores them.",
        "Fill it when the find is dated."),
    "fossil/younger bound (years before present)": (
        "The youngest age, in years before present, at which the record applies. Empty: no limit.",
        "See the older bound.",
        "A library with an age outside the two bounds is not matched; a library without an age ignores them.",
        "Fill it when the find is dated."),
    "fossil/evidence type": (
        "What kind of record this is: bone, macrofossil, pollen and so on. Choose one or type your own.",
        "It is kept with the record and shown in the results as the evidence text.",
        "It does not change how the record is used.",
        "Fill it for a clear record of where the support comes from."),
    "fossil/source of the record": (
        "Where the record comes from: a report, a paper or an excavation season.", "It is kept with the record.",
        "It does not change how the record is used.", ""),
    "fossil/notes for the record": ("Free notes kept with the record.", "", "It does not change how the record is used.", ""),
    "fossil/add to table": (
        "Adds the typed taxon to the table with the chosen scope, ages, evidence and source.",
        "", "A record for chosen samples adds one row per ticked sample.", "Press it once for each taxon."),

    # ---- simulation page
    "simulation/taxon to add": (
        "A simulated organism to add: start typing a scientific name or an NCBI taxid and pick a match from the list.",
        "Picking a match fills in the scientific name and the taxid, so the truth is written exactly.",
        "Without a taxonomy on the Databases page the text is added as typed and cannot be checked.",
        "Use it to list the organisms one by one; paste rows instead when they are already in a spreadsheet."),
    "simulation/add taxon": (
        "Adds the typed organism as a new row of the table, with its name and taxid filled in from the lookup.", "",
        "The accessions, read counts and damage are filled in the table afterwards.", "Press it once for each organism."),
    "simulation/load file...": (
        "Reads a design table or a ground-truth manifest (TSV, CSV or XLSX) into the table.",
        "A manifest or table you already have does not have to be typed in again.",
        "The table is replaced after a question. A manifest with one accession per row becomes one row per taxon. The file is not changed.",
        "Use it when the simulation was already documented in a file."),
    "simulation/load samples manifest": (
        "Reads the ground-truth manifest that the Samples page names into the table.", "",
        "The table is filled from the file; the file is not changed.", "Use it when you picked a manifest on the Samples page first."),
    "simulation/paste rows": (
        "Adds the rows copied from a spreadsheet (tab-separated) or a CSV in the clipboard to the end of the table. A header line "
        "matches the columns by name.", "",
        "Without a header line the cells are taken in the order name, taxid, group, accessions, read pairs, percent, damage, notes.",
        "Use it for a list that already exists in a spreadsheet."),
    "simulation/add row": ("Adds an empty row at the end of the table.", "", "", ""),
    "simulation/remove rows": ("Removes the selected rows from the table (Undo brings them back).", "",
                               "The files change only when they are written.", ""),
    "simulation/clear table": ("Removes every row from the table after a question (Undo brings them back).", "", "", ""),
    "simulation/look up taxa": (
        "Fills a missing taxid from a name that matches one taxon, and a missing name from a taxid, using the NCBI taxonomy of this run.",
        "A taxid is what grading compares with.", "A name that matches no taxon, or several, is left as it is and listed as a problem.",
        "Use it after pasting names without taxids."),
    "simulation/undo": ("Undoes the last change to the table (Ctrl+Z).", "", "", ""),
    "simulation/redo": ("Redoes the change you undid (Ctrl+Y).", "", "", ""),
    "simulation/write files": (
        "Writes the ground-truth manifest and the design table into the folder and points the run at the manifest.",
        "The run reads files, so the table only counts once it is written.",
        "After the first write, later changes to the table are written to the same files as you make them.",
        "Use it once the table is complete."),

    "simulation/1 taxa": ("Scrolls to block 1, the table of simulated taxa.", "", "Nothing is changed.", "Use it on this long page."),
    "simulation/2 files": ("Scrolls to block 2, where the manifest and design table are written.", "", "Nothing is changed.",
                           "Use it on this long page."),
    "simulation/3 grading": ("Scrolls to block 3, the grading choice and its settings.", "", "Nothing is changed.", "Use it on this long page."),
    "simulation/4 check": ("Scrolls to block 4, the check of the simulation.", "", "Nothing is changed.", "Use it on this long page."),
    "simulation/5 describe": ("Scrolls to block 5, the form that describes how the reads were made, and opens it.", "",
                              "Nothing is changed.", "Use it on this long page."),
    "simulation/grade at the end of the run": (
        "The run grades its own calls against the truth when it finishes.",
        "It gives the grades without a second step.", "The run sees the grading options, so it is not blind.",
        "Use it for ordinary simulation runs."),
    "simulation/grade later (the run is not given the truth)": (
        "Makes the run without any grading option, and writes the command that grades it afterwards.",
        "The run does not read or apply the truth; the manifest is not an input of the run.",
        "Read names still carry the accession, and a later grade is approximate: raw calls only, not comparable with grading at the end.",
        "Use it when you want the run itself made without the truth (this is not a blind benchmark: see the note on the page)."),
    "simulation/grade later command": (
        "The exact fillet score-simulation command that grades this run later.",
        "It is also written to a small file next to the manifest.", "It is only shown here; the wizard never runs it.",
        "Copy it and run it once per library after the run."),
    "simulation/copy": ("Copies the grade-later command to the clipboard.", "",
                        "Nothing is run by copying it.", "Paste it in a terminal after the run has finished."),
    "simulation/go to the databases step": (
        "Opens the Databases step, where the NT folder is chosen.",
        "The simulation NT index is looked for next to the NT folder.",
        "The index itself is built in the Set up databases mode (step 3), not on the Databases step.",
        "Use it when the status line says the index is not built or not found."),
    "simulation/use the index found": (
        "Names the index found next to the NT folder as the simulation NT index.",
        "Grading uses the index only when it is named.", "", "Use it when the status line reports an index that is not yet named."),
    "simulation/check the simulation": (
        "Looks every accession of the table up and, when reads files are chosen, reads their first 2,000 names.",
        "It shows before the run whether the truth can be resolved and whether the read headers match the table.",
        "It runs in the background and changes nothing.",
        "Use it before a long run."),
    "simulation/simulator command": (
        "The gargammel or art_illumina command line that made the reads. Paste it here.",
        "It saves typing the settings again.", "Nothing is run. The text is kept in the profile and in the record file.",
        "Use it together with the Read the command button."),
    "simulation/read the command": (
        "Fills the metadata form from the pasted command, using only the flags it is sure about.",
        "It lists what it filled and each flag it did not use, with the reason, and never guesses a value.",
        "Fields the command does not mention stay as they are; a command from another program fills nothing.",
        "Use it after pasting the command, then check the values."),
    "simulation/clear the form": (
        "Empties every field of the metadata form and the pasted command.", "",
        "The file written earlier stays on disk, but the run no longer uses it.", "Use it to start the description again."),
    "simulation/write the metadata file": (
        "Writes the metadata form to its file in the folder of block 2 and points the run at it.",
        "The run reads a file, so the form only counts once it is written.",
        "After the first write, later changes are written to the same file as you make them.", "Use it once the form is filled in."),

    # ---- table viewer window and the buttons that open it
    "*/view / edit table...": (
        "Opens the table in a window where you can scroll through every row, filter, sort and edit cells.",
        "A run reads these tables, so a hand correction here changes how a taxon is judged.",
        "Your edits go to a new file whose name ends in _edited; the original is replaced only if you confirm it.",
        "Use it to check or correct a plausibility table before a run."),
    "*/filter column": ("Limits the filter text to one column. 'All columns' tests every column.", "", "", ""),
    "*/filter rows": (
        "Shows only the rows that match. Plain text matches any column; 'column:text' matches inside one column; "
        "'weight>=0.5' compares numbers; 'column:' finds empty cells; join terms with &&.", "", "", ""),
    "*/frozen columns": ("How many first columns stay in view while the others scroll sideways.", "", "", ""),
    "*/columns": ("Shows or hides columns. Hiding a column does not remove it from the file.", "", "", ""),
    "*/stop": ("Stops the filter or sort that is running.", "", "", ""),
    "*/insert row": ("Adds an empty row below the selected row.", "", "", ""),
    "*/delete rows": ("Removes the selected rows from the saved file (Undo brings them back).", "", "", ""),
    "*/check values": ("Checks every weight, taxid and age cell against what a run accepts.", "", "", ""),
    "*/reload": ("Reads the file again from disk. Unsaved edits are lost after you confirm.", "", "", ""),
    "*/export view...": ("Writes the rows you see now (filtered and sorted, with edits) to a new file.", "", "", ""),
    "*/save as...": ("Writes the table with your edits to a new file; the suggested name ends in _edited.", "", "", ""),

    # ---- plausibility build screen and the buttons that open it
    "build/start building": (
        "Starts the build and begins to use the network for the modern records listed above.", "",
        "Answers already in the local cache are reused.", "Press it when the list above is what you want."),
    "build/cancel": ("Closes this window without building anything.", "", "", ""),
    "build/close": ("Closes this window. A build that is still going keeps going in the background.", "", "", ""),
    "build/stop": (
        "Asks the build to stop.", "",
        "Records already fetched stay in the cache and nothing is registered; building again continues from the cache.",
        "Use it when the build is no longer wanted."),
    "build/force stop": ("Ends the build at once without waiting for it to stop cleanly.", "",
                         "Work in the current query is lost; the cache stays usable.", "Use it when Stop has not worked."),
    "build/run in background": (
        "Closes this window and lets the build go on. The table is registered when it finishes.", "",
        "Closing the wizard does not stop it; fillet wizard --monitor lists it.", "Use it to carry on with other steps."),
    "build/show the log": ("Shows the build's own messages as they arrive.", "", "", ""),
    "build/hide the log": ("Hides the build's own messages.", "", "", ""),
    "build/use this table in my run": (
        "Sets this table as the regional table of the run you are setting up.", "",
        "The run then reads it to judge whether a detected taxon fits the site.", "Press it once the table looks right."),
    "build/table in use": ("This table is already the regional table of the run.", "", "", ""),
    "build/retry": ("Starts the build again from the beginning.", "", "Records already in the cache are reused.",
                    "Use it after a stop or a failure."),
    "plausibility/build the table now": (
        "Builds one regional table for the sites in the sample sheet, using their box and age, and shows the progress.",
        "A run reads this table to judge whether a detected taxon fits the site.",
        "Modern records need a network connection; nothing is fetched until you confirm.",
        "Use it before the run so the table is ready."),
    "plausibility/pre-build per-sample tables now": (
        "Builds the table of every distinct site in the sheet now and shows the progress for each site.", "",
        "Tables are stored in the cache folder, so the run finds them and does not fetch them again.",
        "Use it to avoid a wait while the run starts."),
    "site/build here with progress": (
        "Builds the site table in this window with a progress screen showing the records being pulled.",
        "", "Nothing is fetched until you confirm; the finished table is registered for use in a run.",
        "Use it to watch the build instead of running a script."),

    # ---- plausibility page
    "plausibility/check plausibility setup": (
        "Checks FlyGuide, whether GBIF answers (one short request with a time limit), the palaeo database that comes with Fillet, "
        "free disk space and the time to expect.",
        "It finds a problem now instead of when the run starts.",
        "Nothing is built, started or changed; the GBIF request is the only network use.",
        "Use it when the page says plausibility needs something, or before you start a run."),
    "plausibility/use a curated regional table": (
        "Switches this run to one curated regional table and records the switch in the profile and the run manifest.",
        "The table works offline once it is built, so a missing network or FlyGuide no longer matters.",
        "The per-sample check is switched off; until you build or choose a table the run has no plausibility check.",
        "Use it when the network or FlyGuide check failed and you have, or can build, a table for the region."),
    "plausibility/continue with the bundled palaeo database only": (
        "Switches to a regional table made from the fossil and pollen records that come with Fillet, with no modern records.",
        "It needs no network and no FlyGuide, and the choice is recorded in the profile and the run manifest.",
        "What is lost: modern organisms of the place, so samples younger than about 500 years get nothing from it.",
        "Use it for old samples when the network or FlyGuide check failed."),
    "plausibility/skip plausibility for this run": (
        "Turns plausibility off for this run and records the choice in the profile and the run manifest.",
        "It lets a run start when nothing else works.",
        "The results then have no ecological line: taxa that could not have lived at the site are not down-weighted.",
        "Use it only as a last resort; you can switch it back on with the mode buttons."),
    "plausibility/site tables you built": (
        "Lists the site tables that were built with the wizard.",
        "",
        "The chosen table becomes the one regional table of this run when you press 'Use this site table'.",
        "Use it when a table for this place and age already exists."),

    # ---- key decisions page
    "key-decisions/*->": _GO,
    "*/section header": (
        "Shows or hides this section. Hiding it does not change any setting.", "", "", ""),

    # ---- advanced page
    "advanced/changed only": (
        "Lists only the settings whose value differs from the default.",
        "Off: every setting of the chosen level is listed.",
        "Only the list changes; no value is altered.",
        "Turn it on to review what you have changed."),
    "advanced/preset": (
        "A named group of settings that can be applied in one step with the Apply button.",
        "'Validated defaults' is the recommended choice and clears every change.",
        "Applying a preset replaces the values it covers.",
        "Use 'Validated defaults' to start again from the shipped values."),
    "compute/*->": _GO,

    # ---- review page
    "review/changed from default": (
        "Shows or hides the list of settings that differ from the default.", "", "", ""),

    # ---- launch page
    "launch/background screen session (recommended)": (
        "Starts the run in a detached screen session that keeps going when this window or the terminal is closed.",
        "Fillet runs take hours to days, so a detached session is the safest way to keep one alive.",
        "Without screen installed, the run starts with nohup instead.",
        "Choose another method only when screen is not available or you want to watch the run in a terminal."),
    "launch/background with nohup": (
        "Starts the run in the background with nohup; it keeps going when the terminal is closed.",
        "",
        "There is no session to re-attach to; follow the run in its log or the progress window.",
        "Use it when screen is not installed."),
    "launch/new terminal window": (
        "Opens a terminal window and runs the launch script in it.",
        "",
        "Closing that terminal stops the run.",
        "Use it to watch the run output live."),
    "launch/inside this window": (
        "Runs the job inside this window and shows its live progress.",
        "Short jobs, such as a site table, finish in minutes.",
        "The job is tied to this window, so this method is not suited to runs that take hours or days.",
        "Use it for short jobs only."),
    "launch/do not run, just save": (
        "Saves the run files without starting anything.",
        "",
        "The run can be started later from the saved launch script.",
        "Use it to check the files first or to start the run on another day."),
    "launch/screen session name": (
        "The name of the screen session the run starts in.",
        "The name is made from the run name so that it is easy to recognise.",
        "A session with the same name that is already running blocks a new start.",
        "Change it when you want to tell several runs apart, or to avoid a name that is already in use."),
    "launch/open log folder": (
        "Opens the folder that holds the run log in the file manager.", "", "", ""),
    "launch/open results in fillet": (
        "Opens the finished run's results in the Fillet viewer.", "", "", "When the run has finished."),

    # ---- drafts (recovery and history dialogs, status line)
    "drafts/recover draft": (
        "Loads the chosen draft into the wizard: the settings, the edited sample sheet and fossil table, and the step it was on.",
        "", "The draft stays in the drafts folder until the run files are saved.",
        "When you want to carry on from where that window stopped."),
    "drafts/open draft (read only)": (
        "Shows the path and the text of the chosen draft profile without loading it.", "",
        "Nothing is changed.", "When you want to check what a draft holds before recovering it."),
    "drafts/keep for later": (
        "Sets the chosen drafts aside. They are not offered at start-up again but stay in the list under Recover a draft.",
        "", "Kept drafts are never pruned.", "When you are not ready to recover a draft but do not want to lose it."),
    "drafts/delete draft": (
        "Deletes the chosen drafts and their history for good.",
        "", "This cannot be undone. A draft that an open window is using is never deleted.", "When you no longer need a draft."),
    "drafts/decide later": (
        "Closes this list without changing any draft. The list is offered again the next time the wizard starts.", "", "", ""),
    "drafts/restore this version": (
        "Replaces the current settings with the chosen earlier version of this draft. The current state is kept in the history first.",
        "", "The earlier version loads as unsaved changes.", "When a recent change should be undone."),
    "drafts/draft saved": (
        "Shows when the wizard last saved a draft of this run. A draft is saved on every step change, a few seconds after each "
        "edit, on Save and when the window closes.",
        "", "A draft is not the run profile; Save writes the run files.", ""),
}


def _norm(caption: str) -> str:
    text = " ".join((caption or "").replace("&", "").split())
    text = re.sub(r"^[▸▾▶▼>v]\s+(?=\S)", "", text) if text[:1] in "▸▾▶▼" else text
    text = re.sub(r",\s*(?:open|closed)$", "", text)
    return text.lower()


def _find(page_key: str, cap: str):
    entry = TIPS.get("%s/%s" % (page_key, cap)) or TIPS.get("*/%s" % cap)
    if entry is not None:
        return entry
    for key, value in TIPS.items():
        if "*" in key and key.count("/") == 1:
            page, pattern = key.split("/", 1)
            if page in ("*", page_key) and fnmatchcase(cap, pattern):
                return value
    return None


def tooltip_for(page_key: str, caption: str) -> str:
    """The tooltip for the control *caption* on page *page_key*, or ``""`` when no text is registered."""
    cap = _norm(caption)
    entry = _find(page_key, cap)
    if entry is None:
        return ""
    if entry[0] == "rec":
        from .catalogue import load_catalogue
        from .tooltips import parts_of, render
        rec = load_catalogue().find(entry[1])
        if rec is None:
            return ""
        parts = parts_of(rec)
        if len(entry) > 2 and entry[2]:
            parts = type(parts)(title=" ".join((caption or cap).replace("&", "").split()), flag=parts.flag, what=entry[2],
                                why=parts.why, effect=parts.effect, when=parts.when, optimised=parts.optimised)
        return render(parts)
    what, why, effect, when = entry
    return tooltip_from_parts(" ".join((caption or cap).replace("&", "").split()), what, why, effect, when)
