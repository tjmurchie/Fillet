"""Repo-wide guard (W15, 2026-11-26): RELIC has exactly ONE official expansion,
``authenticity_spokes.RELIC_FULLNAME`` = 'Read Evidence-weighted Likelihoods for Inferred Classification'.

Fails if any other expansion of the acronym (or a partial/variant spelling) appears anywhere in the repository
text files. Whitelisted: ``*_before_*`` backups, ``*.diff``, ``tests/*.py.txt``, the ``_before_stale_docs`` snapshot,
scratch files starting with ``_`` at the repo root, build/cache dirs, and this file.
"""
from __future__ import annotations

import re
from pathlib import Path

from fillet.authenticity_spokes import RELIC_FULLNAME

ROOT = Path(__file__).resolve().parents[1]
OFFICIAL = "Read Evidence-weighted Likelihoods for Inferred Classification"

SKIP_DIRS = {".git", "__pycache__", "_before_stale_docs", "node_modules", ".pytest_cache", "build", "dist",
             ".venv", "venv"}
TEXT_SUFFIXES = {".py", ".md", ".txt", ".toml", ".cfg", ".ini", ".rst", ".html", ".json", ".yml", ".yaml", ".tsv",
                 ".csv", ".ipynb", ".sh", ".tex", ".qss", ".ui"}

# Variant / partial expansions that must not survive once the official wording has been removed from a text.
# (Written with character classes so this file does not contain the phrases itself.)
_FORBIDDEN = [
    r"read[- ]evidence[- ](weighted[- ])?likelihood",      # 'Read Evidence Likelihoods ...' / '... Likelihood ...'
    r"ranked[- ]evidence",                                  # 'Ranked Evidence Likelihood ...'
    r"evidence[- ]likelihood",
    r"informed[- ]classification",
    r"integrated[- ]classification",
    r"inferred[- ]classification",                          # only legal inside the official string
    r"likelihoods?[- ]for[- ]\w+[- ]classification",
]
_FORBIDDEN_RE = [re.compile(p, re.IGNORECASE) for p in _FORBIDDEN]


def _is_whitelisted(p: Path) -> bool:
    rel = p.relative_to(ROOT)
    name = p.name
    if any(part in SKIP_DIRS or part.endswith(".egg-info") for part in rel.parts):
        return True
    if "_before_" in name or name.endswith(".diff") or name.endswith(".patch"):
        return True
    if rel.parts[0] == "tests" and name.endswith(".py.txt"):
        return True
    if len(rel.parts) == 1 and name.startswith("_"):
        return True
    if p.resolve() == Path(__file__).resolve():
        return True
    return False


def _repo_text_files():
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file() or p.suffix.lower() not in TEXT_SUFFIXES or _is_whitelisted(p):
            continue
        try:
            if p.stat().st_size > 5_000_000:
                continue
            yield p, p.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue


def test_constant_is_the_chosen_wording():
    assert RELIC_FULLNAME == OFFICIAL


def test_no_other_relic_expansion_anywhere_in_the_repo():
    bad = []
    n_files = 0
    for p, text in _repo_text_files():
        n_files += 1
        stripped = text.replace(OFFICIAL, "").replace(OFFICIAL.lower(), "")
        for rx in _FORBIDDEN_RE:
            for m in rx.finditer(stripped):
                line = stripped.count("\n", 0, m.start()) + 1
                bad.append(f"{p.relative_to(ROOT)}:~{line}: {m.group(0)!r}")
    assert n_files > 50, "the scan found suspiciously few files"
    assert not bad, "a different RELIC expansion appears:\n" + "\n".join(bad[:40])


def test_official_literal_is_defined_once_in_code():
    """Code must import RELIC_FULLNAME rather than retype the words (docstrings excepted)."""
    allowed = {"src/fillet/authenticity_spokes.py", "src/fillet/gui/spider_widget.py", "src/fillet/relic_lca.py"}
    hits = set()
    for p, text in _repo_text_files():
        if p.suffix == ".py" and OFFICIAL in text:
            hits.add(str(p.relative_to(ROOT)))
    assert hits - allowed == set(), sorted(hits - allowed)


def test_gui_pdf_and_overview_import_the_single_constant():
    for rel in ("src/fillet/damage_plots.py", "src/fillet/gui/spider_widget.py", "src/fillet/relic_overview.py"):
        text = (ROOT / rel).read_text(encoding="utf-8")
        assert "RELIC_FULLNAME" in text, rel
        if not rel.endswith("spider_widget.py"):        # (its module docstring spells the words out)
            assert OFFICIAL not in text, rel


def test_docs_use_the_official_expansion():
    for rel in ("FILLET_MANUAL.md", "docs/PAPER_DRAFT.md"):
        if not (ROOT / rel).exists():  # docs/PAPER_*.md are gitignored (internal): absent in a fresh clone
            continue
        assert OFFICIAL in (ROOT / rel).read_text(encoding="utf-8"), rel
