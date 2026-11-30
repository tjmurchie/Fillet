"""Build the embedded manual excerpts and the glossary of the launch wizard from the repository documents.

Reads ``src/fillet/data/help/help_map.toml`` (topic -> sections of FILLET_MANUAL.md, docs/GETTING_STARTED.md or
README.md), slices the markdown by heading text, removes development-history paragraphs, rewrites links and writes

* ``src/fillet/data/help/manual/<topic>.md``  one excerpt per topic, with a generated header (source, section, sha256)
* ``src/fillet/data/help/glossary.toml``      the manual's glossary (section 16) plus ``glossary_additions.toml``

The output is deterministic. The manual itself is not part of the wheel; the excerpts are.

Usage (from the repository root, with PYTHONPATH=src):
    python tools/wizard/build_help.py            # (re)write the excerpts and the glossary
    python tools/wizard/build_help.py --check    # exit 1 if a generated file is stale, missing or unexpected
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

try:                                    # Python 3.11+
    import tomllib as _toml
except ModuleNotFoundError:             # pragma: no cover - Python 3.10
    import tomli as _toml               # type: ignore[no-redef]

REPO_ROOT = Path(__file__).resolve().parents[2]
HELP_DIR = REPO_ROOT / "src" / "fillet" / "data" / "help"
MAP_PATH = HELP_DIR / "help_map.toml"
MANUAL_DIR = HELP_DIR / "manual"
GLOSSARY_PATH = HELP_DIR / "glossary.toml"
ADDITIONS_PATH = HELP_DIR / "glossary_additions.toml"

# Paragraphs (or list items, table rows, code blocks) matching one of these are development history, not user help.
DEFAULT_EXCLUDE = (
    r"\b(?:19|20)\d\d-\d\d-\d\d\b",              # a date
    r"\bPhase\s*\d",
    r"\bCluster\s*\d",
    r"(?i:(?<![_.])\baudit(?![_.]))",       # the word, but not a file-name part such as plausibility_audit.tsv
    r"\b(?=[0-9a-f]*\d)(?=[0-9a-f]*[a-f])[0-9a-f]{7,40}\b",     # a commit hash
    r"~line\s*\d+",
    r"(?i:\b(?:tyler|murchie|claude|anthropic)\b)",
    r"(?i:\bcommit(?:s|ted)?\b)",
)

FENCE = re.compile(r"^\s*(```|~~~)")
HEADING = re.compile(r"^(#{1,6})\s+(.*?)\s*#*\s*$")
LIST_ITEM = re.compile(r"^\s*(?:[-*+]|\d+[.)])\s+")
TABLE_ROW = re.compile(r"^\s*\|")
LINK = re.compile(r"(!?)\[([^\]]*)\]\(([^)\s]+)(?:\s+\"[^\"]*\")?\)")
RULE = re.compile(r"^(?:-{3,}|\*{3,}|_{3,})$")
HTML_COMMENT = re.compile(r"<!--.*?-->", re.S)
NUMBER_PREFIX = re.compile(r"^\d+(?:\.\d+)*\.?\s+")


class BuildError(Exception):
    """A mapped heading or document cannot be found."""


# ------------------------------------------------------------------------------------------------ reading

def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_lines(path: Path) -> List[str]:
    return path.read_text(encoding="utf-8").splitlines()


def parse_headings(lines: Sequence[str]) -> List[Tuple[int, int, str]]:
    """``(line index, level, text)`` of every markdown heading outside fenced code."""
    out: List[Tuple[int, int, str]] = []
    fence: Optional[str] = None
    for i, line in enumerate(lines):
        m = FENCE.match(line)
        if m:
            fence = None if fence == m.group(1) else (fence or m.group(1))
            continue
        if fence:
            continue
        h = HEADING.match(line)
        if h:
            out.append((i, len(h.group(1)), h.group(2).strip()))
    return out


def slice_section(lines: Sequence[str], heading: str, include_subsections: bool = False) -> List[str]:
    """Body lines under the heading whose text equals *heading* (the heading line itself is not included).

    The body ends at the next heading of any level, or, with *include_subsections*, at the next heading of the same
    or a higher level.
    """
    heads = parse_headings(lines)
    for n, (idx, level, text) in enumerate(heads):
        if text == heading:
            end = len(lines)
            for idx2, level2, _ in heads[n + 1:]:
                if include_subsections and level2 > level:
                    continue
                end = idx2
                break
            return list(lines[idx + 1:end])
    raise BuildError("heading not found: %r" % heading)


def slugify(text: str) -> str:
    """GitHub-style anchor slug of a heading."""
    text = re.sub(r"[`*_]", "", text.lower())
    text = re.sub(r"[^\w\s-]", "", text)
    return re.sub(r"\s+", "-", text.strip())


# ------------------------------------------------------------------------------------------------ blocks

Block = Tuple[str, List[str]]


def split_blocks(body: Sequence[str]) -> List[Block]:
    """Split body lines into ``("code"|"table"|"item"|"para"|"heading", lines)`` blocks (lists become one block per item)."""
    blocks: List[Block] = []
    cur: List[str] = []
    cur_kind = ""

    def flush() -> None:
        nonlocal cur, cur_kind
        if cur:
            blocks.append((cur_kind, cur))
        cur, cur_kind = [], ""

    i = 0
    while i < len(body):
        line = body[i]
        if FENCE.match(line):
            flush()
            marker = FENCE.match(line).group(1)       # type: ignore[union-attr]
            code = [line]
            i += 1
            while i < len(body):
                code.append(body[i])
                if body[i].strip().startswith(marker):
                    break
                i += 1
            blocks.append(("code", code))
            i += 1
            continue
        if not line.strip():
            flush()
        elif HEADING.match(line):
            flush()
            blocks.append(("heading", [line]))
        elif TABLE_ROW.match(line):
            if cur_kind != "table":
                flush()
                cur_kind = "table"
            cur.append(line)
        elif LIST_ITEM.match(line):
            flush()
            cur_kind = "item"
            cur.append(line)
        else:
            if not cur_kind:
                cur_kind = "para"
            cur.append(line)
        i += 1
    flush()
    return blocks


def compile_patterns(extra: Sequence[str] = ()) -> List["re.Pattern[str]"]:
    return [re.compile(p) for p in tuple(DEFAULT_EXCLUDE) + tuple(extra)]


def matches_any(text: str, patterns: Sequence["re.Pattern[str]"]) -> bool:
    return any(p.search(text) for p in patterns)


def strip_history(blocks: Sequence[Block], patterns: Sequence["re.Pattern[str]"]) -> List[Block]:
    """Drop the blocks (table rows individually) that match a development-history pattern."""
    out: List[Block] = []
    dropped_last = False
    for kind, lines in blocks:
        text = "\n".join(lines)
        if kind == "para" and RULE.match(text.strip()):
            continue                                            # a horizontal rule
        keep: Optional[Block] = (kind, lines)
        if kind == "table":
            header, kept = lines[:2], [r for r in lines[2:] if not matches_any(r, patterns)]
            keep = None if matches_any("\n".join(header), patterns) or not kept else (kind, header + kept)
        elif matches_any(text, patterns):
            keep = None
        if keep is None:
            # "... as follows:" with nothing after it any more is dropped as well
            if out and out[-1][0] == "para" and out[-1][1][-1].rstrip().endswith(":") and not dropped_last:
                out.pop()
            dropped_last = True
            continue
        dropped_last = False
        out.append(keep)
    return out


# References to numbered sections of the manual mean nothing inside an excerpt, where the numbers are not shown.
SECTION_REF_RULES = (
    (re.compile(r"\s*\((?:see\s+)?(?:FILLET_MANUAL\.md\s+)?[Ss]ections?\s+\d[\d.]*\)"), ""),        # "(section 6.3)"
    (re.compile(r"\s*[\u2014-]\s*see\s+[Ss]ections?\s+\d[\d.]*(?=\))"), ""),                           # "(... - see Section 6.7)"
    (re.compile(r",\s*[Ss]ections?\s+\d[\d.]*(?=\))"), ""),                                            # "(`--flag`, section 6.9)"
    (re.compile(r"\s+of\s+[Ss]ections?\s+\d[\d.]*"), ""),                                              # "the caps of section 6.3 apply"
    (re.compile(r"\s*\b[Ss]ee\s+(?:FILLET_MANUAL\.md\s+)?[Ss]ection\s+\d[\d.]*\s+for\s+[^.]*\."), ""),   # "See section 9.2 for the weights."
    (re.compile(r"\s*\b[Ss]ee\s+(?:FILLET_MANUAL\.md\s+)?(?:[Ss]ection\s+)?\d+(?:\.\d+)+\.?"), ""),     # "See 6.3."
)


def drop_section_refs(text: str) -> str:
    for pattern, repl in SECTION_REF_RULES:
        text = pattern.sub(repl, text)
    return text


def _clean_inline(text: str, link_index: Dict[str, str]) -> str:
    text = re.sub(r"(?i:\bsections?\s+)?§\s*", "section ", HTML_COMMENT.sub("", text))
    text = drop_section_refs(text)

    def repl(m: "re.Match[str]") -> str:
        bang, label, target = m.group(1), m.group(2), m.group(3)
        if bang:
            return ""
        if re.match(r"^(?:https?|mailto):", target):
            return m.group(0)
        slug = target.split("#", 1)[1] if "#" in target else ""
        topic = link_index.get(slug)
        if topic:
            return "[%s](fillet-help:%s)" % (label, topic)
        return label
    return LINK.sub(repl, text)


def render_blocks(blocks: Sequence[Block], link_index: Dict[str, str], max_paragraphs: Optional[int] = None) -> str:
    """Join blocks with blank lines (consecutive list items stay together). *max_paragraphs* counts prose blocks."""
    parts: List[str] = []
    prose = 0
    prev_kind = ""
    for kind, lines in blocks:
        if kind == "heading":
            parts.append("\n".join(lines))
            prev_kind = kind
            continue
        if max_paragraphs is not None and kind in ("para", "item") and prose >= max_paragraphs:
            break
        if kind in ("para", "item"):
            prose += 1
        text = "\n".join(lines) if kind == "code" else _clean_inline("\n".join(lines), link_index)
        if kind == "item" and prev_kind == "item" and parts:
            parts[-1] = parts[-1] + "\n" + text
        else:
            parts.append(text)
        prev_kind = kind
    return "\n\n".join(parts).strip()


# ------------------------------------------------------------------------------------------------ the map

def load_map(path: Path = MAP_PATH) -> Dict[str, Any]:
    with open(path, "rb") as fh:
        return _toml.load(fh)


def link_index(mapping: Dict[str, Any]) -> Dict[str, str]:
    """Anchor slug -> topic for every mapped heading (used to rewrite internal links)."""
    out: Dict[str, str] = {}
    for topic, spec in mapping.get("topics", {}).items():
        for sec in spec.get("sections", []):
            out.setdefault(slugify(sec["heading"]), topic)
    return out


class Docs:
    """Cache of the source documents (lines and sha256)."""

    def __init__(self, root: Path = REPO_ROOT) -> None:
        self.root = root
        self._lines: Dict[str, List[str]] = {}
        self._sha: Dict[str, str] = {}

    def lines(self, doc: str) -> List[str]:
        if doc not in self._lines:
            path = self.root / doc
            if not path.is_file():
                raise BuildError("source document not found: %s" % doc)
            self._lines[doc] = read_lines(path)
            self._sha[doc] = sha256_of(path)
        return self._lines[doc]

    def sha(self, doc: str) -> str:
        self.lines(doc)
        return self._sha[doc]


def build_topic(topic: str, spec: Dict[str, Any], docs: Docs, mapping: Dict[str, Any]) -> str:
    """The generated excerpt of one topic."""
    index = link_index(mapping)
    global_exclude = list(mapping.get("exclude_patterns", []))
    out: List[str] = []
    header: List[str] = []
    for sec in spec.get("sections", []):
        doc, heading = sec["doc"], sec["heading"]
        lines = docs.lines(doc)
        body = slice_section(lines, heading, bool(sec.get("include_subsections", False)))
        pairs = list(mapping.get("replace", [])) + list(sec.get("replace", []))
        if pairs:                                   # exact text replacements, applied before the text is split into blocks
            joined = "\n".join(body)
            for old, new in pairs:
                joined = joined.replace(old, new)
            body = joined.split("\n")
        patterns = compile_patterns(global_exclude + list(sec.get("exclude_patterns", [])))
        blocks = strip_history(split_blocks(body), patterns)
        if not sec.get("include_subsections", False):
            blocks = [b for b in blocks if b[0] != "heading"]
        text = render_blocks(blocks, index, sec.get("max_paragraphs"))
        header.append('<!-- source: %s sha256=%s section "%s" -->' % (doc, docs.sha(doc), heading))
        title = str(sec.get("title") or "").strip() or NUMBER_PREFIX.sub("", heading)
        if text:                                    # a heading with nothing under it is not worth showing
            out.append("## %s\n\n%s" % (title, text))
    intro = str(spec.get("intro", "")).strip()
    body = "\n\n".join(out)
    if intro:
        body = intro + "\n\n" + body
    first = "<!-- generated by tools/wizard/build_help.py; do not edit -->\n"
    return first + ("\n".join(header) + "\n" if header else "") + "\n" + body + "\n"


# ------------------------------------------------------------------------------------------------ glossary

GLOSSARY_ENTRY = re.compile(r"^\*\*(.+?)\*\*\s+[\u2014-]\s+(.*)$", re.S)


def parse_manual_glossary(lines: Sequence[str]) -> List[Tuple[str, str]]:
    entries: List[Tuple[str, str]] = []
    for kind, block in split_blocks(lines):
        if kind != "para":
            continue
        m = GLOSSARY_ENTRY.match(" ".join(s.strip() for s in block))
        if m:
            term = re.sub(r"[`*]", "", m.group(1)).strip()
            entries.append((term, m.group(2).strip()))
    return entries


def _toml_str(value: str) -> str:
    return json.dumps(value, ensure_ascii=False)


def build_glossary(docs: Docs, mapping: Dict[str, Any]) -> str:
    spec = mapping.get("glossary", {})
    doc, heading = spec.get("doc", "FILLET_MANUAL.md"), spec.get("heading", "16. Glossary")
    excluded = {t.lower() for t in spec.get("exclude_terms", [])}
    patterns = compile_patterns(list(mapping.get("exclude_patterns", [])))
    index = link_index(mapping)
    terms: Dict[str, Tuple[str, str]] = {}
    for term, definition in parse_manual_glossary(slice_section(docs.lines(doc), heading, False)):
        if term.lower() in excluded or matches_any(term + " " + definition, patterns):
            continue
        terms[term.lower()] = (term, _clean_inline(definition, index))
    if ADDITIONS_PATH.is_file():
        with open(ADDITIONS_PATH, "rb") as fh:
            for item in _toml.load(fh).get("term", []):
                terms[item["term"].lower()] = (item["term"], item["definition"].strip())
    lines = ["# Generated by tools/wizard/build_help.py from the manual glossary (sha256=%s) and "
             "glossary_additions.toml; do not edit." % docs.sha(doc), ""]
    for key in sorted(terms):
        term, definition = terms[key]
        lines += ["[[term]]", "term = %s" % _toml_str(term), "definition = %s" % _toml_str(definition), ""]
    return "\n".join(lines)


# ------------------------------------------------------------------------------------------------ driver

def expected_outputs(root: Path = REPO_ROOT) -> Dict[Path, str]:
    """Every generated file and its content."""
    mapping = load_map()
    docs = Docs(root)
    out: Dict[Path, str] = {}
    for topic, spec in sorted(mapping.get("topics", {}).items()):
        out[MANUAL_DIR / ("%s.md" % topic)] = build_topic(topic, spec, docs, mapping)
    out[GLOSSARY_PATH] = build_glossary(docs, mapping)
    return out


def check(root: Path = REPO_ROOT) -> List[str]:
    """Problems found: stale, missing or unexpected generated files (empty when everything is in sync)."""
    expected = expected_outputs(root)
    problems: List[str] = []
    for path, text in expected.items():
        if not path.is_file():
            problems.append("missing: %s" % _rel(path))
        elif path.read_text(encoding="utf-8") != text:
            problems.append("stale: %s" % _rel(path))
    if MANUAL_DIR.is_dir():
        for path in sorted(MANUAL_DIR.glob("*.md")):
            if path not in expected:
                problems.append("unexpected: %s" % _rel(path))
    return problems


def _rel(path: Path) -> Path:
    try:
        return path.relative_to(REPO_ROOT)
    except ValueError:
        return path


def write(root: Path = REPO_ROOT) -> List[Path]:
    expected = expected_outputs(root)
    MANUAL_DIR.mkdir(parents=True, exist_ok=True)
    for path, text in expected.items():
        path.write_text(text, encoding="utf-8")
    return list(expected)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--check", action="store_true", help="exit 1 when a generated file is out of date")
    args = parser.parse_args(argv)
    try:
        if args.check:
            problems = check()
            for p in problems:
                print(p)
            print("help excerpts are in sync" if not problems else "run tools/wizard/build_help.py to refresh")
            return 1 if problems else 0
        for path in write():
            print("wrote %s" % path.relative_to(REPO_ROOT))
    except BuildError as exc:
        print("error: %s" % exc, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
