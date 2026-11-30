"""Style rules for every user-facing wizard text: catalogue prose, help pages, glossary additions and presets.

The rules keep the text neutral and plain: no dates, no people's names, no development history, no emojis,
short summary sentences, and every measured figure from simulations labelled as simulated.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from fillet.wizard import _toml

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA = REPO_ROOT / "src" / "fillet" / "data"
TEXT = DATA / "wizard" / "catalogue_text.toml"
PRESETS = DATA / "wizard" / "presets.toml"
GLOSSARY = DATA / "help" / "glossary_additions.toml"
PAGES = DATA / "help" / "pages"

# Fields that hold user-facing prose. `source` and `draft` are maintainer metadata and are not scanned.
PROSE_FIELDS = ("label", "question", "summary", "recommended", "why_default", "when_to_change", "risk",
                "effects", "default_note", "status_note")
PEOPLE = ("tyler", "murchie", "tjmurchie", "lib" "by", "opus", "fable", "sonnet", "haiku", "claude", "anthropic")
FORBIDDEN = [
    (re.compile(r"\b(?:19|20)\d\d-\d\d"), "a date"),
    (re.compile(r"\b(?:January|February|March|April|June|July|August|September|October|November|December)\s+(?:19|20)\d\d\b"),
     "a month and year"),
    (re.compile(r"\breal\b", re.I), "the word 'real'"),
    (re.compile(r"\bconfirmed\b", re.I), "the word 'confirmed'"),
    (re.compile(r"\bwe found\b", re.I), "'we found'"),
    (re.compile(r"\bCluster\s*\d", re.I), "a cluster number"),
    (re.compile(r"\bPhase\s*\d", re.I), "a phase number"),
    (re.compile(r"\baudit", re.I), "the word 'audit'"),
    (re.compile(r"\bTODO\b"), "a TODO marker"),
    (re.compile(r"\b(?:previous|older|earlier) (?:behaviour|behavior|results|defaults|output)\b", re.I),
     "a reference to earlier behaviour"),
    (re.compile(r"\bbefore (?:the|this) (?:feature|floor|fix|change)\b", re.I), "a reference to a time before a change"),
    (re.compile(r"\blegacy\b", re.I), "the word 'legacy'"),
    (re.compile(r"\bregression\b", re.I), "the word 'regression'"),
    (re.compile(r"\b(?:as of|since) v\d", re.I), "a version reference"),
    (re.compile(r"\bFillet v\d", re.I), "a version reference"),
    (re.compile(r"\b(?:the |these )?v1\b", re.I), "a version reference"),
    (re.compile("[\\U0001F000-\\U0001FAFF\\u2190-\\u21FF\\u2300-\\u27BF\\u2B00-\\u2BFF\\uFE0F]"), "an emoji or symbol"),
]
# A measured effect: a percentage, or a count of false positives / exact calls / correct reads.
EFFECT = re.compile(
    r"\d\s*percent|\d%|\d[\d,]*\s+(?:exact species calls|correct reads|false[- ]positive reads|false positives|"
    r"additional wrong calls|fewer reads)|mean TAS|\bTAS\b", re.I)
SENTENCE_MAX_WORDS = 40
# A share of the computer's processors is a default, not a measured effect.
RESOURCE_TEXT = re.compile(r"processor|\bthreads?\b", re.I)


def _load(path: Path):
    with open(path, "rb") as fh:
        return _toml.load(fh)


def _catalogue_strings():
    out = []
    for rid, entry in _load(TEXT)["option"].items():
        for name in PROSE_FIELDS:
            value = entry.get(name)
            if isinstance(value, str):
                out.append(("%s.%s" % (rid, name), value))
        for key, value in (entry.get("choice_notes") or {}).items():
            out.append(("%s.choice_notes.%s" % (rid, key), value))
    return out


def _page_strings():
    return [("page:" + p.stem, p.read_text(encoding="utf-8")) for p in sorted(PAGES.glob("*.md"))]


def _glossary_strings():
    out = []
    for item in _load(GLOSSARY)["term"]:
        out.append(("glossary:%s.term" % item["term"], item["term"]))
        out.append(("glossary:%s" % item["term"], item["definition"]))
    return out


def _preset_strings():
    out = []
    for item in _load(PRESETS)["preset"]:
        for name in ("label", "summary", "evidence"):
            out.append(("preset:%s.%s" % (item["id"], name), item[name]))
    return out


def _all_strings():
    return _catalogue_strings() + _page_strings() + _glossary_strings() + _preset_strings()


def test_the_text_sources_exist_and_are_not_trivial():
    strings = _all_strings()
    assert len(strings) > 800
    assert len(list(PAGES.glob("*.md"))) == 15


@pytest.mark.parametrize("pattern,what", FORBIDDEN, ids=[w for _p, w in FORBIDDEN])
def test_forbidden_patterns_absent(pattern, what):
    bad = [(where, m.group(0)) for where, text in _all_strings() for m in [pattern.search(text)] if m]
    assert not bad, "%s found in: %s" % (what, bad[:8])


def test_no_people_names():
    bad = []
    for where, text in _all_strings():
        low = text.lower()
        for name in PEOPLE:
            if re.search(r"\b%s\b" % re.escape(name), low):
                bad.append((where, name))
    assert not bad, bad[:8]


def test_no_people_names_anywhere_in_the_shipped_wizard_and_help_data():
    """Whole files, every field (including the hidden maintainer-metadata fields), not only the prose fields."""
    files = [p for root in (DATA / "wizard", DATA / "help") for p in sorted(root.rglob("*"))
             if p.is_file() and p.suffix in (".toml", ".md", ".json", ".txt", ".html", ".tsv")]
    assert TEXT in files and len(files) > 15
    bad = []
    for path in files:
        low = path.read_text(encoding="utf-8").lower()
        for name in PEOPLE:
            if re.search(r"\b%s\b" % re.escape(name), low):
                bad.append((str(path.relative_to(DATA)), name))
    assert not bad, bad[:8]


def test_draft_markers_are_neutral():
    drafts = {entry["draft"] for entry in _load(TEXT)["option"].values() if "draft" in entry}
    assert drafts == {"DRAFT: awaiting maintainer sign-off"}


def test_summaries_are_short_sentences():
    long_ones = []
    for rid, entry in _load(TEXT)["option"].items():
        summary = entry.get("summary")
        if not summary:
            continue
        for sentence in re.split(r"(?<=[.!?])\s+", summary.strip()):
            if len(sentence.split()) > SENTENCE_MAX_WORDS:
                long_ones.append((rid, len(sentence.split())))
    assert not long_ones, long_ones


def test_measured_figures_are_labelled_simulated():
    unlabelled = []
    for where, text in _catalogue_strings() + _preset_strings():
        if RESOURCE_TEXT.search(text):
            continue
        if EFFECT.search(text) and "simulated" not in text.lower():
            unlabelled.append(where)
    assert not unlabelled, unlabelled


def test_no_claim_of_validation_on_field_samples():
    pattern = re.compile(r"\b(?:validated|calibrated|tested)\b[^.]{0,60}\b(?:field|environmental|non-simulated|ancient) (?:samples|libraries|data)\b",
                         re.I)
    hits = [where for where, text in _all_strings() if pattern.search(text)]
    assert not hits, hits


def test_page_intros_are_short_and_second_person():
    for path in sorted(PAGES.glob("*.md")):
        text = path.read_text(encoding="utf-8")
        words = len(text.split())
        limit = 1000 if path.stem == "tutorial" else 120        # the tutorial is a full page of text, not an intro
        assert 40 <= words <= limit, (path.name, words)
        assert re.search(r"\byou(?:r)?\b", text, re.I), path.name


def test_glossary_additions_are_new_terms_with_short_definitions():
    terms = _load(GLOSSARY)["term"]
    assert len(terms) >= 40
    names = [t["term"].lower() for t in terms]
    assert len(names) == len(set(names))
    manual = (REPO_ROOT / "FILLET_MANUAL.md").read_text(encoding="utf-8")
    section = manual.split("## 16. Glossary", 1)[1].split("## 17.", 1)[0]
    manual_terms = {m.group(1).strip("`").lower() for m in re.finditer(r"^\*\*(.+?)\*\* — ", section, re.M)}
    assert manual_terms, "manual glossary not found"
    assert not set(names) & manual_terms
    for t in terms:
        assert 1 <= len(re.findall(r"[.!?](?:\s|$)", t["definition"])) <= 3, t["term"]
        assert len(t["definition"].split()) <= 50, t["term"]


def test_presets_are_complete_and_refer_to_real_options():
    from fillet.wizard.catalogue import load_catalogue
    cat = load_catalogue()
    presets = _load(PRESETS)["preset"]
    assert [p["id"] for p in presets] == ["v1-validated-defaults", "benchmark-run-simulation"]
    for p in presets:
        assert p["summary"].strip() and p["evidence"].strip() and p["label"].strip()
        for rid in p["options"]:
            assert rid in cat, rid
    assert presets[0]["reset_all"] is True and presets[0]["options"] == {}
    assert "simulated" in presets[0]["evidence"]


def test_text_is_plain_ascii_except_listed_punctuation():
    allowed = set()
    bad = []
    for where, text in _all_strings():
        extra = sorted({ch for ch in text if ord(ch) > 127 and ch not in allowed})
        if extra:
            bad.append((where, extra))
    assert not bad, bad[:8]
