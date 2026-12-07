"""Qt-free logic of the embedded help: topics, manual excerpts, glossary linking, option cards, pipeline stages,
tool detection and the places the full manual can be opened from.

Link schemes used in help text (all routed by the help panel):

* ``fillet-help:<topic>``        a help topic (a page intro, a manual excerpt such as ``stage3``)
* ``fillet-option:<option id>``  the card of one catalogue option
* ``fillet-glossary:<term key>`` the definition of a glossary term (see :func:`term_key`)

Everything here works without a Qt binding so the logic can be tested on its own.
"""
from __future__ import annotations

import re
import shutil
import subprocess
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from . import _toml

HELP_DIR = Path(__file__).resolve().parents[1] / "data" / "help"
PAGES_DIR = HELP_DIR / "pages"
MANUAL_DIR = HELP_DIR / "manual"
GLOSSARY_FILE = HELP_DIR / "glossary.toml"

SCHEME_HELP = "fillet-help"
SCHEME_OPTION = "fillet-option"
SCHEME_GLOSSARY = "fillet-glossary"
SCHEMES = (SCHEME_HELP, SCHEME_OPTION, SCHEME_GLOSSARY)
FALLBACK_REPOSITORY = "https://github.com/tjmurchie/Fillet"

_HTML_COMMENT = re.compile(r"<!--.*?-->\s*", re.S)


# ------------------------------------------------------------------------------------------------ topics

def normalise_topic(topic: str) -> str:
    """Topic ids use underscores (``key_decisions``); hyphens are accepted."""
    return str(topic).strip().replace("-", "_")


def page_file(topic: str) -> Path:
    return PAGES_DIR / ("%s.md" % normalise_topic(topic))


def excerpt_file(topic: str) -> Path:
    return MANUAL_DIR / ("%s.md" % normalise_topic(topic))


@lru_cache(maxsize=None)
def _read(path: Path) -> Optional[str]:
    try:
        return path.read_text(encoding="utf-8")
    except OSError:
        return None


def strip_comments(markdown: str) -> str:
    """Remove the generated-file header comments (they are not meant to be shown)."""
    return _HTML_COMMENT.sub("", markdown).lstrip("\n")


def page_markdown(topic: str) -> Optional[str]:
    """Hand-written page intro of *topic*, or None."""
    text = _read(page_file(topic))
    return strip_comments(text) if text is not None else None


def excerpt_markdown(topic: str) -> Optional[str]:
    """Generated manual excerpt of *topic*, or None."""
    text = _read(excerpt_file(topic))
    return strip_comments(text) if text is not None else None


def page_topics() -> List[str]:
    return sorted(p.stem for p in PAGES_DIR.glob("*.md"))


def excerpt_topics() -> List[str]:
    return sorted(p.stem for p in MANUAL_DIR.glob("*.md"))


def known_topics() -> List[str]:
    return sorted(set(page_topics()) | set(excerpt_topics()) | {"glossary"})


def has_topic(topic: str) -> bool:
    key = normalise_topic(topic)
    return key == "glossary" or page_file(key).is_file() or excerpt_file(key).is_file()


def excerpt_topic_of(rec: Any) -> str:
    """Manual topic a catalogue record points to (``""`` when it has none)."""
    manual = getattr(rec, "manual", None) or {}
    return normalise_topic(manual.get("topic") or "") if manual.get("topic") else ""


# ------------------------------------------------------------------------------------------------ links

def parse_link(url: str) -> Tuple[str, str]:
    """``(scheme, target)`` of a help link; the scheme is ``""`` for an unknown or external link.

    The older ``topic:`` and ``option:`` forms are still understood and map to the new schemes.
    """
    text = str(url).strip()
    legacy = {"topic": SCHEME_HELP, "option": SCHEME_OPTION}
    for scheme in SCHEMES + tuple(legacy):
        prefix = scheme + ":"
        if text.startswith(prefix):
            target = text[len(prefix):].lstrip("/")
            target = _unquote(target)
            return legacy.get(scheme, scheme), target
    return "", text


def _unquote(text: str) -> str:
    from urllib.parse import unquote
    return unquote(text)


def help_link(topic: str, label: str) -> str:
    return "[%s](%s:%s)" % (label, SCHEME_HELP, normalise_topic(topic))


def option_link(option_id: str, label: str) -> str:
    return "[%s](%s:%s)" % (label, SCHEME_OPTION, option_id)


# ------------------------------------------------------------------------------------------------ glossary

def term_key(term: str) -> str:
    """Stable key of a glossary term for links: lower case, words joined by hyphens."""
    return re.sub(r"[^a-z0-9]+", "-", str(term).lower()).strip("-")


@dataclass(frozen=True)
class Term:
    term: str
    definition: str

    @property
    def key(self) -> str:
        return term_key(self.term)

    def aliases(self) -> List[str]:
        """Surface forms that link to this term: the term itself, and the parts of ``Name (expansion)``."""
        forms = [self.term]
        m = re.match(r"^(.*?)\s*\((.+)\)\s*$", self.term)
        if m:
            forms += [m.group(1), m.group(2)]
        return [f for f in dict.fromkeys(forms) if len(f) >= 3]


@lru_cache(maxsize=None)
def load_glossary() -> Tuple[Term, ...]:
    """Glossary terms (manual glossary plus the wizard's additions), sorted by term."""
    try:
        with open(GLOSSARY_FILE, "rb") as fh:
            tree = _toml.load(fh)
    except OSError:
        return ()
    return tuple(Term(item["term"], item["definition"]) for item in tree.get("term", []))


def find_term(key_or_term: str) -> Optional[Term]:
    """Term by link key, by its name, or by one of its aliases (``LCA`` finds ``LCA (Lowest Common Ancestor)``)."""
    key = term_key(key_or_term)
    for term in load_glossary():
        if term.key == key:
            return term
    for term in load_glossary():
        if key in {term_key(a) for a in term.aliases()}:
            return term
    return None


def term_markdown(term: Term) -> str:
    return "## %s\n\n%s\n" % (term.term, term.definition)


def glossary_markdown() -> str:
    """The whole glossary as one document (the Help menu entry)."""
    parts = ["## Glossary"]
    for term in load_glossary():
        parts.append("**%s.** %s" % (term.term, term.definition))
    return "\n\n".join(parts) + "\n"


def _pattern_for(forms: Sequence[Tuple[str, str]]) -> "re.Pattern[str]":
    """One alternation of every surface form, longest first; each alternative is a named group."""
    alts = [re.escape(form) for form, _key in sorted(forms, key=lambda f: (-len(f[0]), f[0]))]
    return re.compile(r"(?<![\w`/.-])(?:%s)(?![\w`/-])" % "|".join(alts))


def link_glossary(markdown: str, terms: Optional[Sequence[Term]] = None, *, skip: Sequence[str] = ()) -> str:
    """Link the first occurrence of each glossary term in *markdown* to ``fillet-glossary:<key>``.

    Headings, fenced code, inline code, existing links, table rows and the terms in *skip* are left alone.
    Multi-word terms match without regard to case; one-word terms must match the term's own capitalisation.
    """
    terms = load_glossary() if terms is None else terms
    skip_keys = {term_key(s) for s in skip}
    forms: List[Tuple[str, str]] = []
    for term in terms:
        if term.key in skip_keys:
            continue
        for form in term.aliases():
            forms.append((form, term.key))
    if not forms:
        return markdown
    by_fold = {f.lower(): (f, k) for f, k in forms}
    pattern = re.compile(_pattern_for(forms).pattern, re.I)
    done: set = set()
    out: List[str] = []
    fence = None

    def replace_in(text: str) -> str:
        def sub(m: "re.Match[str]") -> str:
            hit = m.group(0)
            form, key = by_fold[hit.lower()]
            if key in done or (" " not in form and hit != form):      # one-word terms match their own capitalisation
                return hit
            done.add(key)
            return "[%s](%s:%s)" % (hit, SCHEME_GLOSSARY, key)
        return pattern.sub(sub, text)

    for line in markdown.split("\n"):
        m = re.match(r"^\s*(```|~~~)", line)
        if m:
            fence = None if fence == m.group(1) else (fence or m.group(1))
            out.append(line)
            continue
        if fence or line.lstrip().startswith(("#", "|")):
            out.append(line)
            continue
        out.append(_apply_outside_code_and_links(line, replace_in))
    return "\n".join(out)


_SKIP_SPANS = re.compile(r"(`[^`]*`|\[[^\]]*\]\([^)]*\)|<[^>]+>|\*\*[^*]+\*\*)")


def _apply_outside_code_and_links(line: str, fn: Callable[[str], str]) -> str:
    """Apply *fn* to the parts of *line* outside inline code, links, html and bold spans."""
    parts = _SKIP_SPANS.split(line)
    for i in range(0, len(parts), 2):
        parts[i] = fn(parts[i])
    return "".join(parts)


# ------------------------------------------------------------------------------------------------ option cards

STATUS_WORDS = {
    "validated-default": "validated default",
    "opt-in": "opt-in",
    "experimental": "experimental",
    "provisional": "provisional",
    "unwired": "not wired (no effect)",
    "deprecated": "deprecated",
}


def _field(rec: Any, name: str) -> str:
    value = getattr(rec, name, None)
    return " ".join(str(value).split()) if value else ""


def cli_flag(rec: Any) -> str:
    cli = getattr(rec, "cli", None)
    if not cli:
        return ""
    return " ".join(str(f) for f in (cli.get("flags") or []))


def option_card_markdown(rec: Any, *, default_text: str = "", recommended: str = "") -> str:
    """Markdown card of one catalogue option: label, summary, default and its source, status, recommendation, why,
    when to change it, risk, effects and a link to the manual topic. Maintainer-only fields are never shown."""
    title = _field(rec, "label") or _field(rec, "id")
    parts: List[str] = ["## %s" % title]
    flag = cli_flag(rec)
    if flag:
        parts.append("`%s`" % flag)
    summary = _field(rec, "summary") or _field(rec, "help")
    if summary:
        parts.append(summary)
    if default_text:
        parts.append("**Default.** %s" % re.sub(r"^default:\s*", "", default_text))
    status = _field(rec, "status")
    note = _field(rec, "user_status_note")
    if status == "validated-default":
        parts.append("**Status:** validated default")
    elif status:
        parts.append("**Status:** %s%s" % (STATUS_WORDS.get(status, status), (". " + note) if note else ""))
    if recommended:
        parts.append("**Recommended.** %s" % recommended)
    for heading, name in (
        ("Why this default", "why_default"), ("When to change it", "when_to_change"),
        ("Risk", "risk"), ("What it affects", "effects"),
    ):
        text = _field(rec, name)
        if text:
            parts.append("**%s.** %s" % (heading, text))
    topic = excerpt_topic_of(rec)
    if topic and excerpt_markdown(topic) is not None:
        parts.append(help_link(topic, "Read the manual section about this"))
    return "\n\n".join(parts) + "\n"


# ------------------------------------------------------------------------------------------------ pipeline stages

@dataclass(frozen=True)
class Stage:
    key: str          # "reads", "stage0" ... "stage5", "outputs"
    number: Optional[int]
    title: str
    subtitle: str
    sentence: str     # one sentence for the tooltip

    @property
    def topic(self) -> str:
        return {"reads": "overview", "outputs": "reports"}.get(self.key, self.key)


STAGES: Tuple[Stage, ...] = (
    Stage("reads", None, "Reads", "FASTQ, BAM or FASTA",
          "Your sequencing reads: FASTQ, BAM or FASTA files, one or more libraries."),
    Stage("stage0", 0, "Clean up", "trim, merge, filter",
          "Stage 0 trims adapters, merges read pairs, filters by quality and length, and removes duplicate reads."),
    Stage("stage1", 1, "Screen", "KrakenUniq",
          "Stage 1 matches k-mers against a screening database to find which taxa may be present."),
    Stage("stage2", 2, "RefKing", "reference selection",
          "Stage 2 (RefKing) chooses, kingdom by kingdom, which NT sequences the screened taxa should be represented by, "
          "filters them, and indexes them as a small alignment database."),
    Stage("stage3", 3, "Align", "LAST",
          "Stage 3 aligns every read to the RefKing database with a scoring matrix that allows for ancient-DNA damage."),
    Stage("stage4", 4, "Classify", "RELIC-LCA",
          "Stage 4 assigns each read to a taxon from its alignments and refines ambiguous reads with an expectation-maximisation step."),
    Stage("stage5", 5, "Authenticity", "tiers and reports",
          "Stage 5 scores each taxon on damage, coverage, stacking, controls and plausibility and writes the reports and the database for the viewer."),
    Stage("outputs", None, "Reports", "tables and viewer",
          "The results: taxon tables, read assignments, damage profiles and a database that opens in the Fillet viewer."),
)
STAGE_KEYS = tuple(s.key for s in STAGES)
PIPELINE_STAGES = tuple(s for s in STAGES if s.number is not None)

_FROM_STAGE_FIRST = {"screen": 1, "build-db": 2, "align": 3, "classify": 4}


def stage_by_key(key: str) -> Optional[Stage]:
    for stage in STAGES:
        if stage.key == key:
            return stage
    return None


def stage_by_number(number: Optional[int]) -> Optional[Stage]:
    for stage in STAGES:
        if stage.number == number and number is not None:
            return stage
    return None


def first_active_stage(workflow: str, options: Optional[Mapping[str, Any]] = None) -> int:
    """Number of the first pipeline stage a run of *workflow* performs (0 when it starts at the beginning)."""
    if workflow == "classify":
        return 4
    first = _FROM_STAGE_FIRST.get(str((options or {}).get("from-stage") or ""), 0)
    return first


def active_stage_keys(workflow: str, options: Optional[Mapping[str, Any]] = None) -> List[str]:
    """Keys of the diagram boxes that a run of *workflow* uses; the others are drawn dimmed.

    Preparing databases runs no pipeline stage, so nothing is active.
    """
    if workflow == "prepare-databases":
        return []
    first = first_active_stage(workflow, options)
    keys = ["reads"] if first == 0 else []
    keys += [s.key for s in PIPELINE_STAGES if s.number is not None and s.number >= first]
    keys.append("outputs")
    return keys


# ------------------------------------------------------------------------------------------------ tools

@dataclass(frozen=True)
class ToolSpec:
    name: str
    required: bool
    purpose: str
    version_args: Tuple[str, ...] = ("--version",)
    when_needed: str = ""       # for a program that is not always required: which runs need it


TOOLS: Tuple[ToolSpec, ...] = (
    ToolSpec("fastp", True, "trims adapters and filters reads (Stage 0); AdapterRemoval is used when fastp is absent",
             when_needed="needed for every run that starts at Stage 0 (fastp or AdapterRemoval)"),
    ToolSpec("lastdb", False, "builds the alignment database (Stage 2)", ("--version",),
             when_needed="needed unless an existing LAST database is reused"),
    ToolSpec("lastal", True, "aligns reads (Stage 3)", ("--version",)),
    ToolSpec("krakenuniq", False, "screens reads against the screening database (Stage 1)",
             when_needed="needed when a screening database is set"),
    ToolSpec("kraken2", False, "only for the advanced Kraken2 option; not needed otherwise", ("--version",)),
    ToolSpec("blastdbcmd", False, "extracts the reference sequences from the NT BLAST database (Stage 2)", ("-version",),
             when_needed="needed to build the reference database unless an existing LAST database is reused"),
    ToolSpec("AdapterRemoval", False, "alternative adapter trimming tool"),
    ToolSpec("screen", False, "lets a run continue after you log out"),
)

_PIPELINE_WORKFLOWS = ("batch", "metagenome")


def tool_needed(name: str, workflow: str, option: Callable[[str], Any]) -> str:
    """Why a run of *workflow* needs the program *name* (empty when it does not).

    *option* returns the value of a wizard option id. This is the one rule behind the Welcome tool list and the
    readiness checks, so the two cannot disagree."""
    if workflow not in _PIPELINE_WORKFLOWS:
        return ""
    reuse = bool(option("last-db-prefix") or option("last-db-prefix-base"))
    skip_build = str(option("skip-build-db") or "").strip().lower() in ("1", "true", "yes", "on")
    builds_db = not reuse and not skip_build
    first = first_active_stage(workflow, {"from-stage": option("from-stage")})
    trimmer = str(option("preprocess-tool") or "auto")
    if name == "fastp":
        return "trims adapters and filters reads" if first == 0 and trimmer != "AdapterRemoval" else ""
    if name == "AdapterRemoval":
        return "trims adapters (chosen as the preprocessing tool)" if first == 0 and trimmer == "AdapterRemoval" else ""
    if name == "lastal":
        return "aligns the reads" if first <= 3 else ""
    if name == "lastdb":
        return "builds the alignment database" if builds_db and first <= 2 else ""
    if name == "blastdbcmd":
        return "extracts the reference sequences from the NT BLAST database" if (
            builds_db and option("blast-db-dir") and first <= 2) else ""
    return ""


@dataclass
class ToolStatus:
    name: str
    required: bool
    purpose: str
    path: Optional[str]
    version: str = ""
    when_needed: str = ""

    @property
    def found(self) -> bool:
        return bool(self.path)

    @property
    def level_text(self) -> str:
        """How the Welcome list describes this tool when it is missing: 'needed', its conditions, or 'optional'."""
        return "needed" if self.required else (self.when_needed or "optional")


_TRIMMERS = ("fastp", "AdapterRemoval")


def extra_bin_dirs() -> List[Path]:
    """Folders the pipeline also searches for the trimming tools (``preprocessing.find_preprocessor``)."""
    try:
        from fillet.preprocessing import extra_bin_dirs as dirs
        return [Path(d) for d in dirs()]
    except Exception:       # noqa: BLE001 - detection must never raise
        return []


def _default_lookup(name: str) -> Optional[str]:
    """PATH first, then (for the trimming tools only) the same extra folders the pipeline looks in."""
    found = shutil.which(name)
    if found or name not in _TRIMMERS:
        return found
    for base in extra_bin_dirs():
        try:
            candidate = base / name
            if candidate.is_file():
                return str(candidate)
        except OSError:
            continue
    return None


def detect_tools(which: Optional[Callable[[str], Optional[str]]] = None,
                 specs: Sequence[ToolSpec] = TOOLS) -> List[ToolStatus]:
    """Look each tool up (no process is started). *which* defaults to PATH plus the pipeline's own search folders for
    the trimmers. Call it from a worker thread: a slow network mount on PATH would otherwise freeze the GUI."""
    lookup = which if which is not None else _default_lookup
    return [ToolStatus(s.name, s.required, s.purpose, lookup(s.name), when_needed=s.when_needed) for s in specs]


def fallback_text(name: str, statuses: Sequence["ToolStatus"]) -> str:
    """What happens when the tool *name* is not found (Qt-free). *statuses* is the result of :func:`detect_tools`;
    the text depends on whether the tool that can stand in for it was found."""
    found = {s.name for s in statuses if s.found}
    if name == "fastp":
        if "AdapterRemoval" in found:
            return "AdapterRemoval will trim the reads instead (Stage 0)"
        return "needed to clean the reads (Stage 0), and AdapterRemoval is missing too: install fastp"
    if name == "AdapterRemoval":
        if "fastp" in found:
            return "not needed: fastp trims the reads (AdapterRemoval is used only when fastp is missing or you choose it)"
        return "install fastp or AdapterRemoval: one of them is needed to trim the reads (Stage 0)"
    if name == "lastal":
        return "needed to align reads (Stage 3); a run cannot start without it, install LAST"
    if name == "lastdb":
        return "needed to build the alignment database; not needed when you reuse an existing LAST database (install LAST to build)"
    if name == "krakenuniq":
        return "needed to screen reads (Stage 1) against your KrakenUniq database; without it that step cannot run"
    if name == "kraken2":
        return "not needed: only used when you choose Kraken2 as the screening tool"
    if name == "blastdbcmd":
        return "needed to pull reference sequences from the NCBI nt BLAST database; not needed when you reuse a LAST database"
    if name == "screen":
        return "the launch script uses nohup instead: the run still survives logging out, but you cannot reattach to watch it"
    if name == "FlyGuide":
        return ("needed by per-sample plausibility (the default); without it the per-sample tables use fossil and pollen "
                "records only. Or choose a curated regional table")
    return "not found"


def _first_line(text: str) -> str:
    for line in (text or "").splitlines():
        line = line.strip()
        if line:
            return line[:80]
    return ""


def tool_versions(statuses: Sequence[ToolStatus], runner: Optional[Callable[..., Any]] = None,
                  timeout: float = 8.0) -> Dict[str, str]:
    """Ask each found tool for its version (a process per tool: call from a worker, not the GUI thread)."""
    run = runner or subprocess.run
    specs = {s.name: s for s in TOOLS}
    out: Dict[str, str] = {}
    for st in statuses:
        if not st.path:
            continue
        args = specs[st.name].version_args if st.name in specs else ("--version",)
        try:
            proc = run([st.path, *args], capture_output=True, text=True, timeout=timeout)
            out[st.name] = _first_line((proc.stdout or "") + "\n" + (proc.stderr or "")) or "version unknown"
        except (OSError, subprocess.SubprocessError):
            out[st.name] = "version unknown"
    return out


def missing_required(statuses: Sequence[ToolStatus]) -> List[str]:
    return [s.name for s in statuses if s.required and not s.found]


# ------------------------------------------------------------------------------------------------ the full manual

def repository_root() -> Optional[Path]:
    """Folder that holds ``FILLET_MANUAL.md`` when Fillet runs from a source checkout; None for an installed wheel."""
    root = Path(__file__).resolve().parents[3]
    return root if (root / "FILLET_MANUAL.md").is_file() else None


def manual_path() -> Optional[Path]:
    root = repository_root()
    return (root / "FILLET_MANUAL.md") if root is not None else None


def repository_url() -> str:
    """Repository address from the installed package metadata (a fixed fallback when it is not installed)."""
    try:
        from importlib import metadata
        meta = metadata.metadata("fillet")
        for entry in meta.get_all("Project-URL") or []:
            label, _, url = entry.partition(",")
            if label.strip().lower() == "repository" and url.strip():
                return url.strip()
        home = meta.get("Home-page")
        if home:
            return home
    except Exception:       # noqa: BLE001 - metadata is optional
        pass
    return FALLBACK_REPOSITORY


def full_manual_target() -> str:
    """What "Open the full manual" opens: the local manual file when present, else the repository address."""
    path = manual_path()
    return str(path) if path is not None else repository_url()
