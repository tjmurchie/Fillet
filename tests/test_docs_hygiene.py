"""Shipped documentation must not carry personal, internal or unfinished material.

Pure file reads: no network, no Qt. If a pattern fires on a legitimate line
(an author or citation line), extend ALLOW rather than weakening FORBIDDEN.
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

SHIPPED = [
    ROOT / "README.md",
    ROOT / "FILLET_MANUAL.md",
    ROOT / "CHANGELOG.md",
    ROOT / "CONTRIBUTING.md",
    *sorted((ROOT / "docs").glob("*.md")),
    *sorted((ROOT / "examples").rglob("*.md")),
    *sorted((ROOT / "src/fillet/data/help").rglob("*.md")),
    *sorted((ROOT / "src/fillet/data/help").rglob("*.toml")),
    ROOT / "src/fillet/data/wizard/catalogue_text.toml",
]

FORBIDDEN = [
    (r"/mnt/", "lab server path"),
    (r"/home/[a-z]", "home directory path"),
    (r"\b(?:tyler|lib{2}y|evan)\b", "personal first name"),
    (r"tyler\.murchie|lib{2}y\.nat[o]la", "username"),
    (r"FinalV1|FINAL_V1_RUN", "internal run name"),
    (r"\bW\d{2,3}[a-z]?\b|(?<![A-Za-z0-9])w\d{2,3}_[a-z]", "internal work-item code"),
    (r"\bPhase ?1[0-9](?:\.5)?\b", "internal project phase"),
    (r"\b(?:TODO|FIXME|XXX)\b", "unfinished marker"),
    (r"\bDRAFT\b", "draft marker"),
    (r"\bour (?:host|server|download|lab)\b", "first-person host reference"),
    (r"project docs /|_comparison\.md|_REVIEW_\d{4}", "unshipped internal document"),
    (r"[\U0001F300-\U0001FAFF]", "emoji"),
]

ALLOW = [  # (file name, regex for an allowed line)
    ("README.md", r"Murchie TJ|Murchie et al|tjmurchie/|fill-eh"),
    ("FILLET_MANUAL.md", r"Murchie|tjmurchie/"),
    ("CONTRIBUTING.md", r"tjmurchie/"),
    ("CHANGELOG.md", r"tjmurchie/"),
    # maintainer-only review marker in the option catalogue source; never rendered in any user-facing text
    ("catalogue_text.toml", r'^draft = "DRAFT: awaiting maintainer sign-off"$'),
]


def _allowed(path, line):
    return any(path.name == name and re.search(rx, line) for name, rx in ALLOW)


def test_shipped_docs_have_no_personal_or_internal_strings():
    problems = []
    for p in SHIPPED:
        if not p.exists():
            continue
        for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
            for rx, why in FORBIDDEN:
                flags = 0 if why == "emoji" else re.IGNORECASE
                if why in ("draft marker",):
                    flags = 0
                if re.search(rx, line, flags=flags) and not _allowed(p, line):
                    problems.append(f"{p.relative_to(ROOT)}:{i}: {why}: {line.strip()[:120]}")
    assert not problems, "\n".join(problems)


def test_no_internal_comparison_folder_shipped():
    assert not (ROOT / "Comparisons" / "alpha-comparisons").exists()
