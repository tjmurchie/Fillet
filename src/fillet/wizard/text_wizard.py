"""``fillet wizard --text``: the terminal twin of the launch wizard.

Questions and answers only (``input`` and ``print``, no curses), so it works over SSH and can be driven
from a script by piping answers on standard input. It builds the same :class:`WizardState`, validates it
with :func:`fillet.wizard.validate.validate`, writes the same files with
:func:`fillet.wizard.launch.write_artifacts` and prints the same command as the window does.

Pressing Enter at any question keeps the value shown in brackets, which is the recommended one. When
the input ends the remaining questions take their recommended answers.
"""
from __future__ import annotations

import os
import re
import shutil
import sys
from typing import Any, Dict, Optional, Sequence, TextIO, Tuple

from .catalogue import PREPARE_WORKFLOW, SITE_WORKFLOW, Record
from .emit import EmitError, artifact_folder, safe_name, shell_command_text, build_invocation
from .issues import DEFAULT_TIERS
from .launch import existing_artifacts, unique_run_name, write_artifacts
from .profile import ProfileError, load_profile
from .state import WizardState, parse_threads
from .validate import validate

WORKFLOW_MENU: Tuple[Tuple[str, str, str], ...] = (
    ("batch", "Batch of libraries from a metadata sheet", "recommended for more than one library"),
    ("metagenome", "Single sample", "one library, quick runs"),
    ("classify", "Reclassify existing alignments", "tabular LAST or BLAST files"),
    (PREPARE_WORKFLOW, "Set up databases", "download and build the reference data in order; no classification"),
    (SITE_WORKFLOW, "Set up a site", "build the plausibility table for one site; no classification"),
)
LAUNCH_MENU = ("screen", "nohup", "terminal", "foreground", "none")
_SLUG = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
_YES = ("y", "yes", "true", "1", "on")
_NO = ("n", "no", "false", "0", "off")

# The ten key decisions: (title, framing question, option ids). An id that does not apply to the
# chosen workflow is skipped; a decision with no applicable id is not shown.
KEY_DECISIONS: Tuple[Tuple[str, str, Tuple[str, ...]], ...] = (
    ("K1", "Which reference sequences should the database contain?", ("ref-mode",)),
    ("K2", "How strict should the first screening be?", ("min-kraken-unique-kmers", "min-kraken-reads")),
    ("K3", "How should ancient-DNA damage be used?", ("damage-mode",)),
    ("K4", "How cautious should Fillet be about false identifications?",
     ("min-composite-authenticity", "composite-version", "min-direct-reads")),
    ("K5", "Should geography and age inform the result?", ()),
    ("K6", "Do you have negative controls (blanks)?", ()),
    ("K7", "How were the libraries built?", ()),
    ("K8", "One shared reference database for the batch?", ("shared-db",)),
    ("K9", "Is the community of a special kind?", ("mode",)),
    ("K10", "How much of the computer should the run use?", ()),
)


class Prompter:
    """Reads answers from a stream (scripts, tests) or from ``input``; prints to *out*."""

    def __init__(self, stdin: Optional[TextIO], out: TextIO) -> None:
        self.stdin = stdin
        self.out = out
        self.exhausted = False

    def say(self, text: str = "") -> None:
        print(text, file=self.out)

    def ask(self, prompt: str, default: str = "") -> str:
        shown = "%s [%s]: " % (prompt, default) if default != "" else "%s: " % prompt
        self.out.write(shown)
        self.out.flush()
        line: Optional[str]
        if self.stdin is not None:
            line = self.stdin.readline()
            line = None if line == "" else line.rstrip("\r\n")
        else:
            try:
                line = input()
            except EOFError:
                line = None
        if line is None:
            self.exhausted = True
            self.out.write("%s\n" % default)
            return default
        text = line.strip()
        if self.stdin is not None:
            self.out.write("%s\n" % text)      # echo scripted answers so the transcript reads naturally
        return text if text else default


# ------------------------------------------------------------------------------------ values

def _first_sentence(text: str, limit: int = 220) -> str:
    text = " ".join((text or "").split())
    cut = re.split(r"(?<=[.!?])\s", text, maxsplit=1)[0]
    return cut if len(cut) <= limit else cut[: limit - 3].rstrip() + "..."


# Yes/no options whose command-line flag is the negation of the question: the argparse help describes the
# flag, not the question, so these two carry their own wording until the catalogue text covers them.
POSITIVE_WORDING: Dict[str, Tuple[str, str]] = {
    "shared-db": ("Build one shared reference database for the whole batch",
                  "One LAST database is built from the taxa found in all libraries together; the alternative builds one per library."),
    "per-sample-plausibility": ("Use per-sample plausibility",
                                "Check each library's organisms against its own coordinates and age."),
}


def describe(rec: Record) -> str:
    """Catalogue summary when written, else the argparse help (first sentence)."""
    if rec.summary:
        return rec.summary
    if rec.id in POSITIVE_WORDING:
        return POSITIVE_WORDING[rec.id][1]
    return _first_sentence(rec.help) or rec.id


def flag_text(rec: Record, workflow: str) -> str:
    if rec.cli:
        per = rec.cli.get("per_command", {}).get(workflow)
        flags = per["flags"] if per else rec.cli["flags"]
        return " / ".join(flags)
    return "--%s" % rec.id


def show_value(value: Any) -> str:
    if value is None or value == "":
        return "automatic"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, (list, tuple)):
        return ", ".join(str(v) for v in value)
    return str(value)


def parse_answer(rec: Record, text: str) -> Tuple[bool, Any]:
    """Convert typed *text* to a value of *rec*. Returns (ok, value or message)."""
    text = text.strip()
    kind = rec.type
    if kind == "bool":
        if text.lower() in _YES:
            return True, True
        if text.lower() in _NO:
            return True, False
        return False, "answer yes or no"
    if kind == "int":
        try:
            return True, int(text)
        except ValueError:
            return False, "enter a whole number"
    if kind == "float":
        try:
            return True, float(text)
        except ValueError:
            return False, "enter a number"
    if kind == "choice":
        choices = [str(c) for c in (rec.choices or [])]
        if text in choices:
            return True, text
        if text.isdigit() and 1 <= int(text) <= len(choices):
            return True, choices[int(text) - 1]
        return False, "choose one of: %s" % ", ".join(choices)
    if kind == "threads":
        try:
            return True, parse_threads(text)
        except ValueError as exc:
            return False, str(exc)
    if kind in ("path_list", "str_list"):
        items = [t for t in re.split(r"[,\s]+", text) if t]
        return (True, [os.path.expanduser(i) if kind == "path_list" else i for i in items]) if items else (False, "enter at least one value")
    if kind == "path":
        return True, os.path.expanduser(text)
    return True, text


def _default_text(state: WizardState, rec: Record) -> str:
    """Text shown in brackets and accepted by Enter: the stored value or the effective default."""
    if rec.id in state.options:
        return show_value(state.options[rec.id]) if rec.type != "bool" else ("yes" if state.options[rec.id] else "no")
    default = state.defaults().get(rec.id)
    if default is None:
        return ""
    if default.source in ("auto", "runtime") or default.value is None:
        return "auto" if rec.type == "threads" else ""
    if rec.type == "bool":
        return "yes" if default.value else "no"
    return show_value(default.value)


def ask_option(p: Prompter, state: WizardState, option_id: str, *, question: Optional[str] = None, required: bool = False,
               explain: bool = True) -> bool:
    """Ask for one catalogue option and store the answer. Returns True when a value is now set."""
    rec = state.catalogue.find(option_id)
    if rec is None or not rec.applies_to(state.workflow):
        return False
    wording = POSITIVE_WORDING.get(rec.id)
    if question is None and wording is not None:
        question = wording[0]
    if explain:
        p.say("  %s (%s): %s" % (rec.label or option_id, flag_text(rec, state.workflow), describe(rec)))
        default = state.defaults().get(rec.id)
        if default is not None and rec.id not in state.options:
            note = default.note or ("default from %s" % default.source)
            p.say("  Recommended and default: %s (%s)" % (show_value(default.value) if default.source not in ("auto", "runtime") else "automatic", note))
        if rec.choices:
            p.say("  Choices: %s" % ", ".join(str(c) for c in rec.choices))
    shown = _default_text(state, rec)
    for _attempt in range(5):
        label = question or rec.label or option_id
        answer = p.ask("  %s%s" % (label, " (yes/no)" if rec.type == "bool" else ""), shown)
        if answer == "" and not required:
            return rec.id in state.options
        if answer == "":
            break
        if rec.type != "bool" and answer.lower() in ("none", "-") and rec.id in state.options:
            state.reset_option(rec.id)
            return False
        ok, value = parse_answer(rec, answer)
        if ok:
            if answer == shown and rec.id not in state.options and rec.type != "path":
                state.options.pop(rec.id, None)
                return False
            state.set_option(rec.id, value)
            return rec.id in state.options
        p.say("    %s" % value)
        if p.exhausted:
            break
    return rec.id in state.options


def ask_yes_no(p: Prompter, question: str, default: bool) -> bool:
    for _attempt in range(5):
        answer = p.ask(question + " (yes/no)", "yes" if default else "no").lower()
        if answer in _YES:
            return True
        if answer in _NO:
            return False
        p.say("    answer yes or no")
        if p.exhausted:
            break
    return default


def ask_menu(p: Prompter, title: str, items: Sequence[Tuple[str, str]], default_index: int = 0) -> str:
    """Numbered menu; returns the chosen key (number or key accepted)."""
    p.say(title)
    for i, (key, text) in enumerate(items, start=1):
        p.say("  %d) %s" % (i, text))
    keys = [k for k, _t in items]
    for _attempt in range(5):
        answer = p.ask("Choose", str(default_index + 1))
        if answer in keys:
            return answer
        if answer.isdigit() and 1 <= int(answer) <= len(items):
            return keys[int(answer) - 1]
        p.say("    enter a number from 1 to %d" % len(items))
        if p.exhausted:
            break
    return keys[default_index]


def ask_name(p: Prompter, default: str) -> str:
    for _attempt in range(5):
        answer = p.ask("Run name (letters, digits, '_', '-', '.'; used for file and screen-session names)", default)
        if _SLUG.match(answer):
            return answer
        p.say("    use letters, digits, '_', '-' or '.' and start with a letter or digit")
        if p.exhausted:
            break
    return safe_name(default)


# ---------------------------------------------------------------------------------- sections

def _tool_summary(p: Prompter) -> None:
    from . import helpcore                      # the same list and wording as the window's Welcome page
    statuses = helpcore.detect_tools()
    found = [s.name for s in statuses if s.found]
    p.say("Programs found on this computer: %s" % (", ".join(found) or "none"))
    for s in statuses:
        if not s.found and s.name not in ("screen", "AdapterRemoval", "kraken2"):
            p.say("Not found: %s (%s)" % (s.name, s.level_text))
    p.say()


def tutorial_text() -> str:
    """The Pre-setup page as plain text for the terminal (headings kept, bold markers dropped)."""
    from . import helpcore
    text = helpcore.page_markdown("tutorial") or ""
    return text.replace("**", "").rstrip()


def _tutorial(p: Prompter) -> None:
    p.say("== Pre-setup (skip it with --skip-presetup) ==")
    p.say()
    p.say(tutorial_text())
    p.say()


def _section(p: Prompter, title: str) -> None:
    p.say()
    p.say("== %s ==" % title)


def _inputs(p: Prompter, state: WizardState) -> None:
    _section(p, "Samples")
    wf = state.workflow
    if wf == "batch":
        p.say("Fillet reads the libraries from a batch metadata sheet (TSV, CSV or Excel). Use `fillet batch --generate-template FILE` to get an empty one.")
        ask_option(p, state, "metadata", question="Batch sheet path", required=True, explain=False)
        if ask_yes_no(p, "Is this a simulated dataset with known ground truth?", "simulation" in state.options):
            state.set_option("simulation", True)
            ask_option(p, state, "simulation-nt-index", explain=False)
            ask_option(p, state, "simulation-ground-truth-manifest", explain=False)
        else:
            state.reset_option("simulation")
    elif wf == "metagenome":
        ask_option(p, state, "sample-id", question="Sample id", required=True, explain=False)
        kind = ask_menu(p, "What are the reads?", (
            ("fastq", "Paired FASTQ files (R1 and R2)"), ("single", "A single FASTQ file"), ("bam", "A BAM file"),
            ("query", "Pre-trimmed reads as FASTA")), 0)
        for rid in ("fastq-r1", "fastq-r2", "bam", "query"):
            state.reset_option(rid)
        if kind in ("fastq", "single"):
            ask_option(p, state, "fastq-r1", question="R1 FASTQ path", required=True, explain=False)
            if kind == "fastq":
                ask_option(p, state, "fastq-r2", question="R2 FASTQ path", explain=False)
        elif kind == "bam":
            ask_option(p, state, "bam", question="BAM path", required=True, explain=False)
        else:
            ask_option(p, state, "query", question="FASTA path", required=True, explain=False)
        ask_option(p, state, "platform", question="Sequencing platform (blank if unknown)", explain=False)
    elif wf == "classify":
        ask_option(p, state, "input", question="Alignment file(s), separated by spaces or commas", required=True, explain=False)
        ask_option(p, state, "sample-id", question="Sample id(s), blank to infer from file names", explain=False)


def _prefill_saved_databases(p: Prompter, state: WizardState) -> None:
    """Offer the database folders saved on this computer (the paths file, else the registry) as the answers.

    Only options the profile has not set are filled, and a folder that no longer exists is left out."""
    try:
        from . import dbstatus
        saved = dbstatus.configured_paths()
    except Exception:                                   # noqa: BLE001 - the questions work without it
        return
    taxonomy, nt, kraken = saved.get("taxonomy", ""), saved.get("nt", ""), saved.get("kraken", "")
    used = []
    if taxonomy and os.path.isfile(os.path.join(taxonomy, "nodes.dmp")) and "nodes" not in state.options:
        state.set_option("nodes", os.path.join(taxonomy, "nodes.dmp"))
        if os.path.isfile(os.path.join(taxonomy, "names.dmp")) and "names" not in state.options:
            state.set_option("names", os.path.join(taxonomy, "names.dmp"))
        used.append("taxonomy %s" % taxonomy)
    if state.workflow in ("batch", "metagenome"):
        if nt and os.path.isdir(nt) and "blast-db-dir" not in state.options:
            state.set_option("blast-db-dir", nt)
            used.append("NT %s" % nt)
        if kraken and os.path.isdir(kraken) and "kraken-db" not in state.options:
            state.set_option("kraken-db", kraken)
            used.append("screening database %s" % kraken)
    if used:
        p.say("Database folders saved on this computer are offered as the answers (press Enter to keep them): %s." % "; ".join(used))


def _databases(p: Prompter, state: WizardState) -> None:
    _section(p, "Databases")
    p.say("Reference data. Press Enter to leave an optional one out.")
    _prefill_saved_databases(p, state)
    ask_option(p, state, "nodes", question="NCBI taxonomy nodes.dmp", required=True, explain=False)
    nodes = state.options.get("nodes")
    if nodes and "names" not in state.options:
        sibling = os.path.join(os.path.dirname(str(nodes)), "names.dmp")
        if os.path.exists(sibling):
            state.set_option("names", sibling)
            p.say("  names.dmp found next to nodes.dmp: %s" % sibling)
    if "names" not in state.options:
        ask_option(p, state, "names", question="NCBI taxonomy names.dmp", explain=False)
    if state.workflow in ("batch", "metagenome"):
        ask_option(p, state, "blast-db-dir", question="NT BLAST database folder", explain=False)
        ask_option(p, state, "kraken-db", question="KrakenUniq screening database folder", explain=False)


def _plausibility_trouble(p: Prompter, state: WizardState) -> None:
    """W96: per-sample was kept. Run the same checks as the window; when one fails, offer the safe alternatives."""
    from . import plauscheck
    try:
        checks = plauscheck.checks_for(state, probe=plauscheck.default_network_probe)
    except Exception as exc:                            # noqa: BLE001 - a probe problem never stops the questions
        p.say("Plausibility setup could not be checked (%s: %s)." % (type(exc).__name__, exc))
        return
    p.say(plauscheck.report_text(checks))
    if not plauscheck.trouble(checks):
        return
    choice = ask_menu(p, "Something the per-sample plausibility needs is not available. What would you like to do?", (
        ("keep", "Keep per-sample anyway (the run needs FlyGuide and the network when it starts)"),
        ("regional", "%s: %s" % (plauscheck.FALLBACK_TITLES[plauscheck.FB_REGIONAL], plauscheck.FALLBACK_CONSEQUENCES[plauscheck.FB_REGIONAL])),
        ("palaeo", "%s: %s" % (plauscheck.FALLBACK_TITLES[plauscheck.FB_PALAEO], plauscheck.FALLBACK_CONSEQUENCES[plauscheck.FB_PALAEO])),
        ("skip", "%s: %s" % (plauscheck.FALLBACK_TITLES[plauscheck.FB_SKIP], plauscheck.FALLBACK_CONSEQUENCES[plauscheck.FB_SKIP]))), 0)
    reason = "chosen in the terminal wizard after a failed setup check"
    if choice == "regional":
        plauscheck.apply_fallback(state, plauscheck.FB_REGIONAL, reason=reason)
        ask_option(p, state, "regional-taxa", question="Regional taxa table path", required=True, explain=False)
    elif choice == "palaeo":
        plauscheck.apply_fallback(state, plauscheck.FB_PALAEO, reason=reason)
        p.say("Build the table from the palaeo database only with the Site step of the wizard (turn the modern GBIF records off), then give its path.")
        ask_option(p, state, "regional-taxa", question="Regional taxa table path", required=True, explain=False)
    elif choice == "skip":
        plauscheck.apply_fallback(state, plauscheck.FB_SKIP, reason=reason)
        p.say("WARNING: plausibility is skipped for this run. The results will have no ecological line.")


def _plausibility(p: Prompter, state: WizardState) -> None:
    _section(p, "Ecological plausibility")
    p.say("Fillet can down-weight organisms that are unexpected for the place and age of a sample. Without it, classification ignores geography.")
    from . import plauscheck
    p.say("It is on by default. " + plauscheck.TWO_MODES_TEXT)
    if state.workflow == "batch":
        mode = ask_menu(p, "How should plausibility be used?", (
            ("per-sample", "Per sample, from the coordinates and ages in the sheet (the default)"),
            ("regional", "One curated regional taxa table for the whole batch (recommended when you have one)"),
            ("none", "Not at all (blind classification)")), 0)
        state.reset_option("per-sample-plausibility")
        state.reset_option("regional-taxa")
        if mode == "regional":
            state.set_option("per-sample-plausibility", False)
            ask_option(p, state, "regional-taxa", question="Regional taxa table path", required=True, explain=False)
        elif mode == "none":
            state.set_option("per-sample-plausibility", False)
        else:
            _plausibility_trouble(p, state)
    else:
        mode = ask_menu(p, "How should plausibility be used?", (
            ("regional", "A regional taxa table"), ("none", "Not at all (blind classification)")), 1)
        if mode == "regional":
            ask_option(p, state, "regional-taxa", question="Regional taxa table path", required=True, explain=False)


def _fossil(p: Prompter, state: WizardState) -> None:
    rec = state.catalogue.find("fossil-table")
    if rec is None or not rec.applies_to(state.workflow):
        return
    _section(p, "Fossil table")
    p.say("If you know from the excavation which taxa were present (bones, macrofossils, pollen or published records), give a table "
          "of them (TSV, CSV or Excel). Every taxon that matches a record, or lies below it, is flagged as having fossil support "
          "in the results. Press Enter to leave it out.")
    ask_option(p, state, "fossil-table", question="Fossil table path (blank for none)", explain=False)


def _sheet_facts(state: WizardState) -> Dict[str, int]:
    """Counts shown with K6/K7 (best effort; a sheet that cannot be read just gives no facts)."""
    path = state.options.get("metadata")
    if state.workflow != "batch" or not path:
        return {}
    try:
        from fillet.batchmeta import load_batch_metadata
        rows = load_batch_metadata(str(path))
    except Exception:
        return {}
    return {"libraries": len(rows), "controls": sum(1 for r in rows if r.get("is_control")),
            "udg_blank": sum(1 for r in rows if not r.get("udg_treatment") or r.get("udg_treatment") == "none")}


def _key_decisions(p: Prompter, state: WizardState) -> None:
    _section(p, "Key decisions")
    p.say("These choices change the science or the cost of the run. Press Enter to take the recommended answer. For the damage,")
    p.say("filtering and community-profile choices that is the configuration Fillet was validated with (on simulated data);")
    p.say("the other recommendations are Fillet's defaults and were not part of that validation.")
    facts = _sheet_facts(state)
    for key, question, ids in KEY_DECISIONS:
        number = key[1:]
        p.say()
        p.say("[%s of 10] %s" % (number, question))
        if key == "K5":
            p.say("  Answered in the plausibility section above.")
        elif key == "K6":
            if facts:
                p.say("  The sheet has %d control row(s) among %d libraries. Negative controls let Fillet flag contaminants." % (facts["controls"], facts["libraries"]))
            else:
                p.say("  Mark blank controls in the sheet (is_control, control_type); this is checked later.")
        elif key == "K7":
            if facts:
                p.say("  %d of %d libraries %s no UDG treatment recorded; record it per library in the sheet." % (
                    facts["udg_blank"], facts["libraries"], "has" if facts["udg_blank"] == 1 else "have"))
            else:
                p.say("  Record platform and UDG treatment per library in the sheet; this is checked later.")
        elif key == "K10":
            p.say("  Asked below, under 'Compute'.")
        else:
            for rid in ids:
                ask_option(p, state, rid)


def _compute(p: Prompter, state: WizardState) -> None:
    _section(p, "Output and compute")
    ask_option(p, state, "outdir", question="Output folder", required=True, explain=False)
    cpus = os.cpu_count() or 1
    if state.workflow in ("batch", "metagenome"):
        p.say("Threads: 'auto' lets Fillet use about 80%% of the CPUs of the computer that runs the job (this one has %d); "
              "a percentage such as 60%% is worked out when the job starts; a number is used as given." % cpus)
        ask_option(p, state, "threads", question="Threads", explain=False)


def _launch(p: Prompter, state: WizardState) -> None:
    _section(p, "Launch")
    current = str(state.launch.get("method") or "")
    default = current if current in LAUNCH_MENU else ("screen" if shutil.which("screen") else "nohup")
    p.say("This wizard only writes the files; it never starts the run. The choice below decides which command it prints for you to run.")
    method = ask_menu(p, "How will you start the run?", (
        ("screen", "Detached in a screen session (recommended; survives a closed terminal)"),
        ("nohup", "Detached with nohup"),
        ("terminal", "In a new terminal window"),
        ("foreground", "Right here, in this terminal"),
        ("none", "I will start it myself later")), LAUNCH_MENU.index(default))
    state.launch["method"] = method


_START_FLAG = {"screen": "--screen", "nohup": "--nohup", "terminal": "--foreground", "foreground": "--foreground", "none": ""}


def start_command(script: str, method: str) -> str:
    """The exact command that starts the saved launch script the way *method* says."""
    import shlex
    flag = _START_FLAG.get(method, "")
    return "bash %s%s" % (shlex.quote(script), (" " + flag) if flag else "")


def _prepare(p: Prompter, state: WizardState) -> None:
    _section(p, "Set up databases")
    p.say("This writes one script that downloads and builds the databases in order. Steps whose results already exist are "
          "skipped; if the chain stops, start it again and it resumes.")
    p.say("Each step is optional: leave a folder blank to skip it. Downloads need network access. All figures are estimates:")
    p.say("  taxonomy: minutes (about 4.5 GB); NT: about 1.0 TB, about 13 h to download on our link, often a day or more elsewhere;")
    p.say("  accession index: several hours; screening database: about 740 GB, about 20 h to build")
    p.say("  (measured on our host: 128 cores, 2 TB RAM). A full set needs about 2.5 TB of free disk.")
    p.say("  Later, each batch also builds an alignment database: 40 to 48 h and 450 to 560 GB per regional batch on our host.")
    ask_option(p, state, "prepare.taxonomy-outdir", question="Taxonomy folder", explain=False)
    ask_option(p, state, "prepare.outdir", question="NT BLAST database folder", explain=False)
    ask_option(p, state, "prepare.db-dir", question="KrakenUniq database folder", explain=False)
    ask_option(p, state, "prepare.build-tier", question="Kraken build size (workstation, server or hpc)", explain=False)
    ask_option(p, state, "prepare.threads", question="Threads", explain=False)


def _ask_number(p: Prompter, question: str, default: str) -> float:
    """A number; asks again on anything else (the default when the input has ended)."""
    while True:
        text = p.ask(question, default).strip()
        try:
            return float(text)
        except ValueError:
            if p.exhausted:
                return float(default or 0)
            p.say("  Please enter a number.")


def _site(p: Prompter, state: WizardState) -> None:
    from . import sitegeo
    _section(p, "Set up a site")
    p.say("This builds the plausibility table for one site, so later runs can ask whether an organism has been recorded near")
    p.say("the site at about the sample's age. The modern records need a network connection; building usually takes a few minutes.")
    spec = sitegeo.spec_from_table(state.site) if state.site else sitegeo.SiteSpec(name=state.name)
    mode = ask_menu(p, "How do you describe the site?", (
        ("point", "A point (latitude and longitude) with a precision"),
        ("bbox", "A bounding box (west, south, east, north); it may cross the 180 degree line")),
        0 if spec.mode == "point" else 1)
    changes: Dict[str, Any] = {"mode": mode, "name": state.name}
    if mode == "point":
        changes["lat"] = _ask_number(p, "Latitude (-90 to 90)", _num_text(spec.lat))
        changes["lon"] = _ask_number(p, "Longitude (-180 to 180)", _num_text(spec.lon))
        precision = ask_menu(p, "How well is the point known?", (
            ("precise", "precise: an exact logged point (15 km)"), ("site", "site: the general locality (60 km)"),
            ("local", "local: the valley or local landscape (200 km)"), ("region", "region: only the general area (600 km)")),
            sitegeo.PRECISIONS.index(spec.precision) if spec.precision in sitegeo.PRECISIONS else 1)
        changes["precision"] = precision
        changes["radius_km"] = None
    else:
        west = _ask_number(p, "West edge (longitude)", "")
        south = _ask_number(p, "South edge (latitude)", "")
        east = _ask_number(p, "East edge (longitude)", "")
        north = _ask_number(p, "North edge (latitude)", "")
        changes["bbox"] = (west, south, east, north)
    changes["age_years"] = _ask_number(p, "Sample age in years before present (0 for a modern sample)", _num_text(spec.age_years) or "0")
    groups = p.ask("Organism groups, separated by spaces", " ".join(spec.taxa_groups or sitegeo.DEFAULT_TAXA))
    changes["taxa_groups"] = tuple(groups.split()) or sitegeo.DEFAULT_TAXA
    spec = spec.replace(**changes)
    state.site.clear()
    state.site.update(sitegeo.table_from_spec(spec))
    for issue_ in sitegeo.validate(spec):
        if issue_.severity in ("error", "warning"):
            p.say("  note: %s" % issue_.message)


def _num_text(value: Any) -> str:
    if value is None:
        return ""
    number = float(value)
    return str(int(number)) if number.is_integer() else repr(number)


# ------------------------------------------------------------------------------------- driver

def _print_messages(p: Prompter, state: WizardState) -> None:
    for msg in state.messages:
        if msg.severity != "info":
            p.say("  note: %s" % msg.message)


def run_text_wizard(
    profile_path: Optional[str] = None,
    *,
    stdin: Optional[TextIO] = None,
    out: Optional[TextIO] = None,
    folder: Optional[str] = None,
    tiers: Sequence[str] = DEFAULT_TIERS,
    now: Any = None,
    skip_tutorial: bool = False,
) -> int:
    """Run the questions, validate, write the files and print the command. Returns a process exit code."""
    out = out or sys.stdout
    p = Prompter(stdin, out)
    p.say("Fillet launch wizard (text version)")
    p.say("Press Enter to accept the answer in [brackets].")
    p.say()
    if not skip_tutorial:
        _tutorial(p)
    _tool_summary(p)
    if profile_path:
        try:
            state = load_profile(profile_path)
        except ProfileError as exc:
            p.say("Error: %s" % exc)
            return 1
        p.say("Opened %s (%s)" % (profile_path, state.workflow))
        _print_messages(p, state)
    else:
        choice = ask_menu(p, "What do you want to do?", [(k, "%s (%s)" % (t, n)) for k, t, n in WORKFLOW_MENU], 0)
        state = WizardState(workflow=choice)
    state.name = ask_name(p, state.name or "my_run")
    state.description = p.ask("Short description (optional)", state.description)

    if state.workflow == PREPARE_WORKFLOW:
        _prepare(p, state)
    elif state.workflow == SITE_WORKFLOW:
        _site(p, state)
    else:
        _inputs(p, state)
        _databases(p, state)
        _plausibility(p, state)
        _fossil(p, state)
        _key_decisions(p, state)
        _compute(p, state)
    _launch(p, state)

    default_folder = folder or artifact_folder(state)
    target = p.ask("Folder for the profile and launch script", default_folder)
    if p.exhausted:
        p.say()
        p.say("The input ended before the questions were finished (Ctrl-D?). Nothing was written.")
        return 1
    report = validate(state, tiers=tiers, folder=target)
    _section(p, "Checks")
    p.say(report.format())
    mode = "error"
    try:
        clash = existing_artifacts(state, target)
    except (EmitError, ProfileError, OSError):
        clash = []                       # the write below reports the real problem
    if clash:
        p.say()
        p.say("These files already exist in %s and belong to another run:" % target)
        for path in clash:
            p.say("  %s" % os.path.basename(path))
        suggestion = unique_run_name(state, target)
        if ask_yes_no(p, "Overwrite them? (No saves this run as %s instead)" % suggestion, False):
            mode = "overwrite"
        else:
            mode = "rename"
    try:
        written = write_artifacts(state, target, now=now, write_manifest=True, on_collision=mode)
    except (EmitError, ProfileError, OSError) as exc:
        p.say("Could not write the files: %s" % exc)
        return 1
    if mode == "rename":
        p.say("Saved under the run name %s so that the existing files were kept." % state.name)
    _section(p, "Written")
    for path in written:
        p.say("  %s" % path)
    try:
        inv = build_invocation(state, folder=target)
        p.say()
        p.say("The command:")
        p.say(shell_command_text(inv))
    except EmitError as exc:
        p.say("The command cannot be built yet: %s" % exc)
    p.say()
    if report.errors:
        p.say("Saved, but %d error(s) must be fixed before the run: edit the profile or run `fillet wizard %s` again." % (
            len(report.errors), [w for w in written if str(w).endswith(".fillet_run.toml")][0]))
        return 1
    scripts = [str(w) for w in written if str(w).endswith(".sh")]
    _section(p, "Start the run")
    if scripts:
        p.say("Nothing has been started. To start the run, copy and run this command:")
        p.say("  %s" % start_command(scripts[0], str(state.launch.get("method") or "")))
        p.say("(add --print to the script to see the command it would run without starting anything)")
    else:
        p.say("Nothing has been started; no launch script was written.")
    p.say()
    p.say("Check again at any time with: fillet run --profile %s --check" % [w for w in written if str(w).endswith(".fillet_run.toml")][0])
    p.say("Once the run has been started, follow it with: fillet wizard --monitor (window) or fillet wizard --monitor --text (one report).")
    return 0
