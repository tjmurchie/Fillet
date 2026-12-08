"""Simulation metadata for the wizard (no Qt): the form that says HOW a simulation was made, the file it writes and the command parser.

The engine's ``--simulation-metadata`` option reads a two-column text file, one ``key<TAB>value`` pair per line (blank lines and lines
starting with ``#`` are ignored; :func:`fillet.simulation.parse_simulation_metadata_file`). It is descriptive only: it is carried into the
``.fillet`` file and the report next to the grades and never changes a score. Thirteen keys have a friendly label in the report
(:data:`fillet.simulation.SIMULATION_METADATA_FIELDS`); any other key is stored and shown as typed. This module keeps the form behind
that file:

* :data:`FIELDS` lists every field of the form, in file order: the thirteen engine keys plus free-form keys of our own (read layout,
  error profile, random seed, coverage and so on). Nothing is stored under a name the engine would misread.
* :func:`metadata_text` writes the file in exactly the engine's format; :func:`write_files` also writes a companion JSON record (the form,
  the pasted command and what the parser filled or left out) next to it.
* :func:`parse_command` reads a pasted ``gargammel`` or ``art_illumina`` command line and fills the fields it is SURE about. It never
  guesses: a flag that is not one of the listed ones is reported as not used, and a command whose program is not recognised fills nothing.
"""
from __future__ import annotations

import json
import os
import re
import shlex
from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from . import simtable as st

METADATA_SUFFIX = "_simulation_metadata.tsv"
RECORD_SUFFIX = "_simulation_record.json"
DESIGN_KEY = "design"                       # the profile sub-table [simulation.design]
COMMAND_KEY = "command"                     # the pasted command, kept for the record: [simulation] command
METADATA_FILE_KEY = "metadata_file"         # the file this module wrote: [simulation] metadata_file
RECORD_FILE_KEY = "record_file"
METADATA_OPTION = "simulation-metadata"

TOOL_CHOICES: Tuple[str, ...] = ("gargammel", "ART", "other")
LAYOUT_CHOICES: Tuple[str, ...] = ("paired", "single")
DIST_CHOICES: Tuple[str, ...] = ("fixed", "lognormal", "normal", "other")
DAMAGE_MODEL_CHOICES: Tuple[str, ...] = ("none", "Briggs-Johnson", "Briggs-Johnson, double-stranded library",
                                         "Briggs-Johnson, single-stranded library", "UDG or USER treated", "other")


@dataclass(frozen=True)
class Field:
    key: str                                # the key written to the file
    label: str
    group: str
    kind: str = "text"                      # text | choice (a choice may also be typed)
    choices: Tuple[str, ...] = ()
    numeric: str = ""                       # "" | "int" | "float"
    lo: Optional[float] = None
    hi: Optional[float] = None
    hint: str = ""
    help: str = ""


GROUPS: Tuple[Tuple[str, str], ...] = (
    ("tool", "Tool and reads"), ("fragments", "Fragment lengths"), ("damage", "Damage"), ("amount", "How much"), ("other", "Other"))

FIELDS: Tuple[Field, ...] = (
    Field("sim_tool", "Simulator", "tool", "choice", TOOL_CHOICES, hint="gargammel, ART or the name of another tool",
          help="The program that made the reads."),
    Field("read_layout", "Paired or single", "tool", "choice", LAYOUT_CHOICES, help="Whether the reads are paired-end or single-end."),
    Field("read_length", "Read length (bp)", "tool", numeric="int", lo=1, hint="e.g. 75",
          help="The length of the simulated sequencing reads, in base pairs."),
    Field("error_profile", "Sequencing error profile", "tool", hint="e.g. HS25 (an ART built-in profile) or none",
          help="The sequencing-error model: the name of the ART built-in profile (HS25, MSv3 ...), or none."),
    Field("random_seed", "Random seed", "tool", numeric="int", hint="if the simulator was given one",
          help="The random seed, so the simulation can be made again."),
    Field("frag_length_dist", "Fragment length distribution", "fragments", "choice", DIST_CHOICES,
          help="How the lengths of the DNA fragments were drawn: all the same (fixed), log-normal, normal or another way."),
    Field("frag_length_fixed", "Fixed length (bp)", "fragments", numeric="int", lo=1, help="The fragment length when all were the same."),
    Field("frag_length_min", "Shortest (bp)", "fragments", numeric="int", lo=1, help="The shortest fragment allowed."),
    Field("frag_length_max", "Longest (bp)", "fragments", numeric="int", lo=1, help="The longest fragment allowed."),
    Field("frag_length_loc", "Log-normal location", "fragments", numeric="float", help="The location parameter of a log-normal length distribution."),
    Field("frag_length_scale", "Log-normal scale", "fragments", numeric="float", help="The scale parameter of a log-normal length distribution."),
    Field("frag_length_mean", "Mean (bp)", "fragments", numeric="float", lo=1, help="The mean fragment length (a normal distribution, or the one a log-normal gives)."),
    Field("frag_length_sd", "Standard deviation (bp)", "fragments", numeric="float", lo=0, help="The standard deviation of the fragment lengths."),
    Field("damage_model", "Damage model", "damage", "choice", DAMAGE_MODEL_CHOICES,
          help="How ancient-DNA damage was added: none, the Briggs-Johnson model (double- or single-stranded library), UDG or USER treatment, or another way."),
    Field("damage_nick", "Nick rate", "damage", numeric="float", lo=0, hi=1, hint="0 to 1",
          help="The first number of gargammel's -damage option: the nicking frequency."),
    Field("damage_lambda", "Overhang decay (lambda)", "damage", numeric="float", lo=0, hi=1, hint="0 to 1",
          help="The second number of -damage: the geometric parameter of the overhang length."),
    Field("damage_dsdeam", "Double-strand deamination rate", "damage", numeric="float", lo=0, hi=1, hint="0 to 1",
          help="The third number of -damage: the deamination rate in double-stranded regions."),
    Field("damage_ssdeam", "Single-strand deamination rate", "damage", numeric="float", lo=0, hi=1, hint="0 to 1",
          help="The fourth number of -damage: the deamination rate in single-stranded overhangs."),
    Field("terminal_deamination", "Terminal deamination", "damage", hint="e.g. C to T 0.30 at the 5' end",
          help="The rate of C-to-T change at the read ends, when you know it (free text)."),
    Field("sim_age_bp", "Simulated age (years BP)", "damage", numeric="float", lo=0, help="The age the damage was meant to imitate."),
    Field("coverage", "Coverage (fold)", "amount", hint="e.g. 20", help="The fold coverage asked of the simulator, as given."),
    Field("total_reads", "Reads, fragments or read pairs", "amount", hint="e.g. 1000000 read pairs",
          help="The total number of reads, fragments or read pairs asked of the simulator, as given."),
    Field("composition", "Composition as given", "amount", hint="e.g. --comp 0.2,0,0.8",
          help="The composition option of the command, exactly as it was given (it is not interpreted)."),
    Field("bacterial_background", "Bacterial background", "amount", hint="e.g. 20% soil bacteria from 5 genomes",
          help="Whether a bacterial background was added and how much (free text)."),
    Field("notes", "Notes", "other", help="Anything else worth keeping with the simulation (free text)."),
)
FIELD_BY_KEY: Dict[str, Field] = {f.key: f for f in FIELDS}
FIELD_KEYS: Tuple[str, ...] = tuple(f.key for f in FIELDS)


def engine_keys() -> Tuple[str, ...]:
    """The keys the engine labels (``fillet.simulation.SIMULATION_METADATA_FIELDS``)."""
    from fillet.simulation import SIMULATION_METADATA_FIELDS
    return tuple(SIMULATION_METADATA_FIELDS)


# ------------------------------------------------------------------------------------------------ the form

def clean_value(value: Any) -> str:
    """One line, trimmed: a tab or a line break would break the two-column file."""
    return " ".join(str(value if value is not None else "").replace("\t", " ").split())


def clean_form(form: Mapping[str, Any]) -> Dict[str, str]:
    """The non-empty values of the known fields, in file order (unknown keys are left out)."""
    out: Dict[str, str] = {}
    for key in FIELD_KEYS:
        text = clean_value(form.get(key, ""))
        if text:
            out[key] = text
    return out


def is_empty(form: Mapping[str, Any]) -> bool:
    return not clean_form(form)


def form_from_state(table: Mapping[str, Any]) -> Dict[str, str]:
    design = table.get(DESIGN_KEY) if isinstance(table, Mapping) else None
    return clean_form(design) if isinstance(design, Mapping) else {}


def command_from_state(table: Mapping[str, Any]) -> str:
    return str(table.get(COMMAND_KEY) or "") if isinstance(table, Mapping) else ""


def add_to_state(table: Dict[str, Any], form: Mapping[str, Any], *, command: str = "", metadata_file: str = "",
                 record_file: str = "") -> Dict[str, Any]:
    """Put the form (and what was written) into the ``[simulation]`` table dict; returns it."""
    cleaned = clean_form(form)
    for key in (DESIGN_KEY, COMMAND_KEY, METADATA_FILE_KEY, RECORD_FILE_KEY):
        table.pop(key, None)
    if cleaned:
        table[DESIGN_KEY] = cleaned
    if command.strip():
        table[COMMAND_KEY] = command.strip()
    if metadata_file:
        table[METADATA_FILE_KEY] = metadata_file
    if record_file:
        table[RECORD_FILE_KEY] = record_file
    return table


# ------------------------------------------------------------------------------------------------ checks

@dataclass
class FormProblem:
    key: str
    severity: str                           # "warning" (the engine reads any text, so nothing here is an error)
    text: str


_NUM = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")


def _number(text: str) -> Optional[float]:
    return float(text) if _NUM.match(text.strip()) else None


def problems(form: Mapping[str, Any]) -> List[FormProblem]:
    """Soft checks of the form: a number that is not a number, a rate outside 0 to 1, a shortest fragment longer than the longest ..."""
    out: List[FormProblem] = []
    values = clean_form(form)
    for f in FIELDS:
        text = values.get(f.key)
        if not text or not f.numeric:
            continue
        num = _number(text)
        if num is None:
            out.append(FormProblem(f.key, "warning", "%s is not a number: %r" % (f.label, text)))
        elif f.numeric == "int" and num != int(num):
            out.append(FormProblem(f.key, "warning", "%s should be a whole number: %r" % (f.label, text)))
        elif (f.lo is not None and num < f.lo) or (f.hi is not None and num > f.hi):
            span = "between %g and %g" % (f.lo, f.hi) if f.lo is not None and f.hi is not None else (
                "at least %g" % f.lo if f.lo is not None else "at most %g" % f.hi)
            out.append(FormProblem(f.key, "warning", "%s is usually %s: %r" % (f.label, span, text)))
    lo, hi = _number(values.get("frag_length_min", "")), _number(values.get("frag_length_max", ""))
    if lo is not None and hi is not None and lo > hi:
        out.append(FormProblem("frag_length_max", "warning", "the shortest fragment (%g) is longer than the longest (%g)" % (lo, hi)))
    model = values.get("damage_model", "").lower()
    if model == "none" and any(k in values for k in ("damage_nick", "damage_lambda", "damage_dsdeam", "damage_ssdeam")):
        out.append(FormProblem("damage_model", "warning", "the damage model is none, but damage rates are given"))
    dist = values.get("frag_length_dist", "").lower()
    if dist == "fixed" and not values.get("frag_length_fixed") and (values.get("frag_length_loc") or values.get("frag_length_scale")):
        out.append(FormProblem("frag_length_dist", "warning", "fixed lengths are chosen, but a log-normal location or scale is given"))
    return out


# ------------------------------------------------------------------------------------------------ the file

def metadata_rows(form: Mapping[str, Any]) -> List[Tuple[str, str]]:
    return list(clean_form(form).items())


def metadata_text(form: Mapping[str, Any]) -> str:
    """The text of the file ``--simulation-metadata`` reads: ``key<TAB>value`` lines in the order of :data:`FIELDS`, under a comment."""
    lines = ["# Simulation metadata written by the Fillet launch wizard. Descriptive only: it never changes a score.",
             "# Format: key<TAB>value. The keys sim_tool, damage_*, frag_length_*, read_length and sim_age_bp have labels in the report;",
             "# the other keys are kept and shown as typed."]
    lines += ["%s\t%s" % (k, v) for k, v in metadata_rows(form)]
    return "\n".join(lines) + "\n"


def default_paths(folder: str, run_name: str = "") -> Tuple[str, str]:
    """``(metadata path, record path)`` for a run in *folder*."""
    base = st.safe_base(run_name)
    folder = os.path.expanduser(folder)
    return os.path.join(folder, base + METADATA_SUFFIX), os.path.join(folder, base + RECORD_SUFFIX)


def record_text(form: Mapping[str, Any], command: str = "", report: Optional["ParseResult"] = None) -> str:
    """The companion JSON: the form, the pasted command and what the parser did with it (the engine does not read it)."""
    data: Dict[str, Any] = {"form": clean_form(form), "labels": {k: FIELD_BY_KEY[k].label for k in clean_form(form)}}
    if command.strip():
        data["pasted_command"] = command.strip()
    if report is not None:
        data["parser"] = report.as_dict()
    return json.dumps(data, indent=2, ensure_ascii=False) + "\n"


def write_files(form: Mapping[str, Any], folder: str, run_name: str = "", *, command: str = "",
                report: Optional["ParseResult"] = None) -> Dict[str, str]:
    """Write the metadata file and its JSON record into *folder*. An empty form writes nothing (both paths ``""``).
    Raises :class:`~fillet.wizard.simtable.SimTableError` for an unwritable folder."""
    if is_empty(form):
        return {"metadata": "", "record": ""}
    mpath, rpath = default_paths(folder, run_name)
    written = {"metadata": st._atomic_write(mpath, metadata_text(form)), "record": ""}
    written["record"] = st._atomic_write(rpath, record_text(form, command, report))
    return written


# ------------------------------------------------------------------------------------------------ the command parser

@dataclass
class ParseResult:
    tool: str = ""                                                      # "gargammel" | "ART" | ""
    filled: Dict[str, str] = field(default_factory=dict)               # field key -> value
    sources: Dict[str, str] = field(default_factory=dict)              # field key -> the flag text it came from
    ignored: List[Tuple[str, str]] = field(default_factory=list)       # (flag text, why it was not used)
    messages: List[str] = field(default_factory=list)

    def as_dict(self) -> Dict[str, Any]:
        return {"tool": self.tool, "filled": dict(self.filled), "sources": dict(self.sources),
                "ignored": [{"text": t, "reason": r} for t, r in self.ignored], "messages": list(self.messages)}

    def report_lines(self, before: Optional[Mapping[str, str]] = None) -> List[str]:
        """What was filled and what was ignored, for the page (*before*: the form's values before the fill, to say what was replaced)."""
        before = before or {}
        lines: List[str] = []
        if self.tool:
            lines.append("Read as a %s command." % ("gargammel" if self.tool == "gargammel" else "art_illumina"))
        lines += self.messages
        if self.filled:
            lines.append("Filled:")
            for key, value in self.filled.items():
                was = before.get(key, "")
                extra = (" (was %r)" % was) if was and was != value else ""
                lines.append("  %s = %s   [from %s]%s" % (FIELD_BY_KEY[key].label, value, self.sources.get(key, ""), extra))
        elif self.tool:
            lines.append("Nothing in this command could be filled.")
        if self.ignored:
            lines.append("Not used:")
            lines += ["  %s: %s" % (t, r) for t, r in self.ignored]
        if self.filled:
            lines.append("Fields the command does not mention are unchanged. Check the values, and add what a command cannot say "
                         "(for example the damage model of the library).")
        return lines


_PUNCT = set(";&|")
_REDIRECT = re.compile(r"^\d*[<>]+&?\d*$")
_ENV = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*=")
_TOOL_SCAN = 8                                                          # a wrapper (nice -n 10 perl ...) may come before the program


def _split_commands(text: str) -> List[List[str]]:
    """Tokenise shell text: line continuations joined, comment lines dropped, split at ``;`` ``&&`` ``|``; redirections removed."""
    text = text.replace("\\\r\n", " ").replace("\\\n", " ")
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    text = " ; ".join(lines)
    lex = shlex.shlex(text, posix=True, punctuation_chars=";&|<>")
    lex.whitespace_split = True
    lex.commenters = ""
    tokens = list(lex)
    commands: List[List[str]] = [[]]
    skip = False
    for tok in tokens:
        if skip:
            skip = False
            continue
        if set(tok) <= _PUNCT:
            if commands[-1]:
                commands.append([])
            continue
        if _REDIRECT.match(tok):
            skip = True                                                 # the file name (or fd) after the redirection
            continue
        commands[-1].append(tok)
    return [c for c in commands if c]


def _find_tool(cmd: Sequence[str]) -> Tuple[str, int]:
    for i, tok in enumerate(cmd[:_TOOL_SCAN]):
        base = os.path.basename(tok).lower()
        if base in ("gargammel", "gargammel.pl"):
            return "gargammel", i
        if base == "art_illumina":
            return "ART", i
    return "", -1


# gargammel.pl reads its options with Getopt::Long, which takes -x and --x alike (-comp and --comp are the same option), so the
# names here carry no dashes and a flag is matched with its dashes stripped. -m and -M are fragSim's own flags, not gargammel.pl's:
# the wrapper's options are --minsize and --maxsize. Abbreviations are not accepted (never guess).
_GARGAMMEL: Dict[str, str] = {"n": "n", "c": "c", "comp": "comp", "l": "l", "minsize": "minsize", "maxsize": "maxsize", "loc": "loc",
                              "scale": "scale", "damage": "damage", "rl": "rl", "ss": "ss", "seed": "seed", "se": "se"}
_GARGAMMEL_KNOWN_OTHER = {"o": "an output name, not a design value", "s": "a file of fragment lengths, whose content is not read",
                          "f": "a file of fragment size frequencies, whose content is not read",
                          "gz": "output compression, not a design value", "gzl": "output compression, not a design value",
                          "noindel": "disables sequencing indels; not a field of this form", "methyl": "methylation, not a field of this form",
                          "damagelegacy": "the pre-1.1.5 damage behaviour; not a field of this form"}
_GARGAMMEL_NO_VALUE = {"-se", "--se", "-gz", "--gz", "-noindel", "--noindel", "-methyl", "--methyl", "-damagelegacy", "--damagelegacy"}
_ART: Dict[str, str] = {"-l": "l", "-f": "f", "-c": "c", "-m": "m", "-s": "s", "-ss": "ss", "-rs": "rs"}
# the documented long forms of art_illumina's options (ART README): each is the same option as its short form
_ART_LONG: Dict[str, str] = {"--len": "-l", "--fcov": "-f", "--rcount": "-c", "--mflen": "-m", "--sdev": "-s", "--seqSys": "-ss",
                             "--rndSeed": "-rs", "--paired": "-p", "--matepair": "-mp", "--amplicon": "-amp", "--in": "-i", "--out": "-o",
                             "--id": "-d", "--qprof1": "-1", "--qprof2": "-2", "--sepProf": "-sp", "--noALN": "-na", "--samout": "-sam",
                             "--cigarM": "-M", "--errfree": "-ef", "--quiet": "-q"}
_ART_FLAGS_NO_VALUE = {"-p", "-mp", "-na", "-sam", "-M", "-amp", "-sp", "-ef", "-q"} | {k for k, v in _ART_LONG.items() if v in
                       {"-p", "-mp", "-na", "-sam", "-M", "-amp", "-sp", "-ef", "-q"}}
_ART_KNOWN_OTHER = {"-i": "the input file, not a design value", "-o": "an output name, not a design value",
                    "-1": "a custom quality profile file, whose content is not read", "-2": "a custom quality profile file, whose content is not read",
                    "-d": "an identifier prefix, not a design value", "-sp": "a technical option, not a design value",
                    "-na": "do not write alignments, not a design value", "-sam": "alignment output, not a design value",
                    "-M": "alignment output, not a design value"}


def _is_flag(tok: str) -> bool:
    return len(tok) > 1 and tok.startswith("-") and (tok in ("-1", "-2") or not _NUM.match(tok))


def _read_flags(args: Sequence[str], no_value: set) -> Tuple[List[Tuple[str, Optional[str]]], List[str]]:
    """``[(flag, value or None)]`` and the positional words. A flag takes the next word as its value unless that is a flag too
    (``--flag=value`` is also read); the flags in *no_value* take none."""
    flags: List[Tuple[str, Optional[str]]] = []
    positional: List[str] = []
    i = 0
    while i < len(args):
        tok = args[i]
        if _is_flag(tok):
            if tok.startswith("--") and "=" in tok:
                name, value = tok.split("=", 1)
                flags.append((name, value))
            elif tok in no_value:
                flags.append((tok, None))
            elif i + 1 < len(args) and not _is_flag(args[i + 1]):
                flags.append((tok, args[i + 1]))
                i += 1
            else:
                flags.append((tok, None))
        else:
            positional.append(tok)
        i += 1
    return flags, positional


def _fill(res: ParseResult, key: str, value: str, flag: str, raw: str) -> None:
    res.filled[key] = value
    res.sources[key] = ("%s %s" % (flag, raw)).strip()


def _numeric(res: ParseResult, flag: str, raw: Optional[str], kind: str = "float") -> Optional[str]:
    """The cleaned number of a flag value, or None (with the reason recorded)."""
    text = "%s %s" % (flag, raw if raw is not None else "")
    if raw is None:
        res.ignored.append((text.strip(), "no value was given"))
        return None
    num = _number(raw)
    if num is None:
        res.ignored.append((text.strip(), "the value is not a number"))
        return None
    if kind == "int":
        if num != int(num):
            res.ignored.append((text.strip(), "the value should be a whole number"))
            return None
        return str(int(num))
    return raw.strip()


def parse_command(text: str) -> ParseResult:
    """Read a pasted ``gargammel`` or ``art_illumina`` command and fill the form fields it states clearly.

    Only the flags listed in this module are read; every other flag is reported under ``ignored`` and nothing is inferred from it.
    A command whose program is neither gargammel nor art_illumina fills nothing (flags mean different things in different programs,
    ``-l`` is the fragment length in gargammel and the read length in ART). Never raises."""
    res = ParseResult()
    if not text or not text.strip():
        res.messages.append("Paste a gargammel or art_illumina command first.")
        return res
    try:
        commands = _split_commands(text)
    except ValueError as exc:
        res.messages.append("The command could not be read (%s). Check the quotes." % exc)
        return res
    found = [(tool, cmd, idx) for cmd in commands for tool, idx in [_find_tool(cmd)] if tool]
    if not found:
        res.messages.append("The program is not gargammel or art_illumina, so nothing was filled: flags mean different things in "
                            "different programs. Start the command with gargammel or art_illumina, or fill the form by hand.")
        return res
    tool, cmd, idx = found[0]
    res.tool = tool
    if len(found) > 1:
        res.messages.append("The text holds %d simulator commands; only the first was read." % len(found))
    if os.path.basename(cmd[idx]).lower().startswith("art_") and tool == "ART" and os.path.basename(cmd[idx]).lower() != "art_illumina":
        res.messages.append("Only art_illumina is read.")
    flags, _positional = _read_flags(cmd[idx + 1:], _ART_FLAGS_NO_VALUE if tool == "ART" else _GARGAMMEL_NO_VALUE)
    _fill(res, "sim_tool", tool, "program", cmd[idx])
    (_apply_gargammel if tool == "gargammel" else _apply_art)(res, flags)
    return res


def _apply_gargammel(res: ParseResult, flags: Sequence[Tuple[str, Optional[str]]]) -> None:
    got: Dict[str, Tuple[str, str]] = {}                                # flag -> (value, raw)
    for flag, raw in flags:                                            # flag is as typed; it is what is shown as a value's source
        canon = flag.lstrip("-")                                       # -comp and --comp are the same option (Getopt::Long)
        what = _GARGAMMEL.get(canon)
        shown = ("%s %s" % (flag, raw if raw is not None else "")).strip()
        if what is None:
            res.ignored.append((shown, _GARGAMMEL_KNOWN_OTHER.get(canon, "not a flag this form reads")))
            continue
        if canon in got:
            res.ignored.append((shown, "%s was given twice; the first value is used" % flag))
            continue
        if what == "se":
            _fill(res, "read_layout", "single", flag, "")              # gargammel's documented switch for single-end output
        elif what == "seed":
            value = _numeric(res, flag, raw, "int")
            if value is not None:
                _fill(res, "random_seed", value, flag, value)
        elif what == "n":
            value = _numeric(res, flag, raw, "int")
            if value is not None:
                _fill(res, "total_reads", "%s fragments (-n)" % value, flag, value)
        elif what == "c":
            value = _numeric(res, flag, raw)
            if value is not None:
                _fill(res, "coverage", value, flag, value)
        elif what == "comp":
            if raw is None or not re.match(r"^[\d.eE+-]+(,[\d.eE+-]+)*$", raw):
                res.ignored.append((shown, "the value is not a list of numbers"))
            else:
                _fill(res, "composition", "--comp %s" % raw, flag, raw)
        elif what in ("l", "minsize", "maxsize", "rl"):
            value = _numeric(res, flag, raw, "int")
            if value is not None:
                key = {"l": "frag_length_fixed", "minsize": "frag_length_min", "maxsize": "frag_length_max", "rl": "read_length"}[what]
                _fill(res, key, value, flag, value)
        elif what in ("loc", "scale"):
            value = _numeric(res, flag, raw)
            if value is not None:
                _fill(res, "frag_length_" + what, value, flag, value)
        elif what == "damage":
            parts = [p.strip() for p in (raw or "").split(",")]
            if len(parts) != 4 or any(_number(p) is None for p in parts):
                res.ignored.append((shown, "expected four numbers separated by commas (nick, lambda, double-strand, single-strand)"))
            else:
                for key, p in zip(("damage_nick", "damage_lambda", "damage_dsdeam", "damage_ssdeam"), parts):
                    _fill(res, key, p, flag, raw or "")
                _fill(res, "damage_model", "Briggs-Johnson", flag, raw or "")
        elif what == "ss":
            if raw:
                _fill(res, "error_profile", raw, flag, raw)
            else:
                res.ignored.append((shown, "no value was given"))
        got[canon] = (raw or "", shown)
    fixed, loc, scale = "frag_length_fixed" in res.filled, "frag_length_loc" in res.filled, "frag_length_scale" in res.filled
    if fixed and not (loc or scale):
        _fill(res, "frag_length_dist", "fixed", "-l", res.filled["frag_length_fixed"])
    elif (loc or scale) and not fixed:
        _fill(res, "frag_length_dist", "lognormal", "--loc/--scale", "")
        res.sources["frag_length_dist"] = "--loc/--scale"
    elif fixed and (loc or scale):
        res.messages.append("Both -l and --loc/--scale are given, so the fragment length distribution was left for you to choose.")


def _apply_art(res: ParseResult, flags: Sequence[Tuple[str, Optional[str]]]) -> None:
    # the documented long forms (--paired, --len, --fcov ...) are the same options as the short ones; `typed` keeps what was written
    flags = [(_ART_LONG.get(f, f), v, f) for f, v in flags]
    seen = {f for f, _v, _t in flags}
    amplicon = "-amp" in seen
    for flag, raw, typed in flags:
        what = _ART.get(flag)
        shown = ("%s %s" % (typed, raw if raw is not None else "")).strip()
        if flag in ("-p", "-mp"):
            continue
        if flag == "-amp":
            res.ignored.append((shown, "amplicon mode: -f then means reads per amplicon (it is stored as such, not as coverage)"))
            continue
        if what is None:
            res.ignored.append((shown, _ART_KNOWN_OTHER.get(flag, "not a flag this form reads")))
            continue
        flag = typed                                                    # the source text of a filled value is what was typed
        if what == "l":
            value = _numeric(res, flag, raw, "int")
            if value is not None:
                _fill(res, "read_length", value, flag, value)
        elif what == "f":
            value = _numeric(res, flag, raw)
            if value is not None:
                if amplicon:                                            # ART README: with -amp, -f is reads or read pairs per amplicon
                    _fill(res, "total_reads", "%s reads or read pairs per amplicon (%s with -amp)" % (value, flag), flag, value)
                else:
                    _fill(res, "coverage", value, flag, value)
        elif what == "c":
            value = _numeric(res, flag, raw, "int")
            if value is not None:
                if amplicon:
                    res.ignored.append((shown, "with -amp the README does not say what -c means, so it was not stored"))
                else:                                                   # ART README: -c is reads or read pairs PER SEQUENCE, not a total
                    _fill(res, "total_reads", "%s reads or read pairs per reference sequence (%s)" % (value, flag), flag, value)
        elif what == "m":
            value = _numeric(res, flag, raw)
            if value is not None:
                _fill(res, "frag_length_mean", value, flag, value)
        elif what == "s":
            value = _numeric(res, flag, raw)
            if value is not None:
                _fill(res, "frag_length_sd", value, flag, value)
        elif what == "ss":
            if raw:
                _fill(res, "error_profile", raw, flag, raw)
            else:
                res.ignored.append((shown, "no value was given"))
        elif what == "rs":
            value = _numeric(res, flag, raw, "int")
            if value is not None:
                _fill(res, "random_seed", value, flag, value)
    typed_of = {f: t for f, _v, t in flags}
    if "-mp" in seen:
        res.ignored.append((typed_of["-mp"], "a mate-pair library: the layout was left for you to choose"))
    elif "-p" in seen:
        _fill(res, "read_layout", "paired", typed_of["-p"], "")
    elif "-m" in seen or "-s" in seen:
        res.messages.append("No -p/--paired, but a fragment size was given: the layout was left for you to choose (ART needs -p for paired-end "
                            "and treats a mean fragment size of 2000 or more as a mate-pair library).")
    else:
        # the README's single-end usage is the one without -p; that is the documented default, and nothing contradicts it here
        _fill(res, "read_layout", "single", "no -p/--paired (ART's single-end usage)", "")
    if "-p" in seen and "frag_length_mean" in res.filled and "frag_length_sd" in res.filled:
        _fill(res, "frag_length_dist", "normal", "-m/-s", "")
        res.sources["frag_length_dist"] = "-m and -s (ART draws paired-end fragment sizes from a normal distribution)"


def apply_to_form(form: Mapping[str, Any], res: ParseResult) -> Dict[str, str]:
    """The form with the parsed values put in (fields the command did not state are unchanged)."""
    out = clean_form(form)
    out.update(res.filled)
    return clean_form(out)
