"""Generate ``docs/OPTIONS_REFERENCE.md``: every option the launch wizard offers, grouped as in the wizard.

For each option: the label, the command-line flag (or the TOML key), the effective default and where it comes from,
the status (validated default, opt-in, provisional, ...), what it does, and why the default is what it is. The
defaults are resolved by the same code the wizard uses (``fillet.wizard.defaults``), so the table cannot drift from
what a run does.

Usage (from the repository root, with PYTHONPATH=src):
    python tools/wizard/build_options_reference.py            # (re)write docs/OPTIONS_REFERENCE.md
    python tools/wizard/build_options_reference.py --check    # exit 1 if the file is stale
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Any, List, Optional

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT_PATH = REPO_ROOT / "docs" / "OPTIONS_REFERENCE.md"

SOURCE_TEXT = {
    "argparse": "command-line default",
    "toml": "default_config.toml",
    "cli_only": "command-line only",
    "code_fallback": "built-in fallback",
    "auto": "chosen at run time",
    "runtime": "this computer",
}
STATUS_TEXT = {
    "validated-default": "validated default",
    "opt-in": "opt-in",
    "provisional": "provisional",
    "experimental": "experimental",
    "unwired": "not wired",
    "deprecated": "deprecated",
}
HEADER = """# Options reference

This file is generated from the launch wizard's option catalogue; do not edit it by hand. Regenerate it with
`python tools/wizard/build_options_reference.py` (and verify it with `--check`).

Every option the wizard can set appears here, in the same groups as the wizard's Advanced page. Defaults are the
values a run uses when the option is not set, and the source says where the value comes from:

| Source | Meaning |
|---|---|
| command-line default | the default of the command-line flag |
| default_config.toml | the value in Fillet's shipped scoring configuration |
| command-line only | a command-line override with no configuration-file twin |
| built-in fallback | a value the classifier uses when nothing else sets it |
| chosen at run time | no fixed value; the pipeline decides |
| this computer | depends on the computer that runs the job (threads) |

Status: *validated default* means the default was checked in Fillet's simulation benchmarks; *opt-in* is a switch that is
off unless you turn it on; *provisional* is a default that has not been validated; *experimental* and *not wired* options
are listed so that profiles that mention them are understood (a not-wired option has no effect on results).
"""


def _cell(text: Any) -> str:
    return " ".join(str(text or "").split()).replace("|", "\\|")


def _value_text(value: Any) -> str:
    if value is None:
        return "none"
    if isinstance(value, bool):
        return "on" if value else "off"
    if isinstance(value, (list, tuple)):
        return ", ".join(_value_text(v) for v in value) if value else "none"
    if isinstance(value, dict):
        return ", ".join("%s=%s" % (k, _value_text(v)) for k, v in value.items()) if value else "none"
    if value == "":
        return "empty"
    return str(value)


def _workflow_of(rec: Any) -> str:
    from fillet.wizard.catalogue import PREPARE_WORKFLOW, RUN_WORKFLOWS, SITE_WORKFLOW

    if rec.scope == "prepare":
        return PREPARE_WORKFLOW
    if rec.scope == "site":
        return SITE_WORKFLOW
    for workflow in RUN_WORKFLOWS:
        if workflow in rec.commands:
            return workflow
    return RUN_WORKFLOWS[0]


def _flag_text(rec: Any) -> str:
    from fillet.wizard.catalogue import RUN_WORKFLOWS

    if rec.scope == "sample":
        column = (rec.sheet or {}).get("column") or rec.id
        return "sheet column `%s`" % column
    if rec.cli:
        command = rec.commands[0] if rec.commands else None
        per = rec.cli.get("per_command", {}).get(command) or {}
        flags = per.get("flags") or rec.cli.get("flags") or []
        text = " ".join("`%s`" % f for f in flags) or "`%s`" % rec.id
        if rec.scope == "run" and set(rec.commands) != set(RUN_WORKFLOWS):
            text += " (%s only)" % ", ".join(rec.commands)
        return text
    if rec.config:
        return "`[%s] %s` in the scoring configuration" % (rec.config["section"], rec.config["key"])
    return "`%s`" % rec.id


def _default_text(rec: Any, defaults: Any) -> str:
    if rec.scope == "sample":
        return "blank" if not (rec.sheet or {}).get("mandatory") else "required"
    d = defaults.get(rec.id)
    if d is None:
        return "-"
    if d.source == "runtime":
        return "automatic (%s)" % SOURCE_TEXT["runtime"]
    if d.source == "auto":
        out = "not set"
    else:
        out = "`%s` (%s)" % (_value_text(d.value), SOURCE_TEXT.get(d.source, d.source))
    if d.note and not _HISTORY.search(d.note) and d.note != rec.why_default:
        out += ": %s" % d.note
    return out


def _status_text(rec: Any) -> str:
    out = STATUS_TEXT.get(rec.status, rec.status)
    note = rec.user_status_note
    return "%s: %s" % (out, note) if note else out


_HISTORY = re.compile(r"\b20\d\d-\d\d-\d\d\b|\.md\b|\bCluster \d|\baudit\b|\bTyler\b|\bfeature_\w+", re.IGNORECASE)


def _first_sentence(text: str, limit: int = 220) -> str:
    text = " ".join(str(text or "").split())
    cut = len(text)
    for token in (". ", " -- ", " — ", "; "):
        at = text.find(token)
        if at != -1:
            cut = min(cut, at + (1 if token == ". " else 0))
    text = text[:cut].strip()
    if len(text) > limit:
        text = text[: limit - 3].rstrip() + "..."
    return text


def _summary(rec: Any) -> str:
    if rec.summary:
        return rec.summary
    text = _first_sentence(rec.help)
    if not text or _HISTORY.search(text):
        return "See the setting's help text in the wizard."
    return text


def render() -> str:
    from fillet.wizard.catalogue import load_catalogue
    from fillet.wizard.defaults import effective_defaults
    from fillet.wizard.catalogue import PREPARE_WORKFLOWS, RUN_WORKFLOWS

    cat = load_catalogue()
    defaults = {w: effective_defaults(w) for w in RUN_WORKFLOWS + PREPARE_WORKFLOWS}
    lines: List[str] = [HEADER.rstrip(), ""]
    total = 0
    for group, records in cat.by_group(cat.records):
        lines.append("## %s" % group["title"])
        lines.append("")
        lines.append("| Option | Flag or key | Default | Status | What it does | Why this default |")
        lines.append("|---|---|---|---|---|---|")
        for rec in records:
            total += 1
            label = rec.label or rec.id
            lines.append("| %s | %s | %s | %s | %s | %s |" % (
                _cell(label), _cell(_flag_text(rec)), _cell(_default_text(rec, defaults[_workflow_of(rec)])),
                _cell(_status_text(rec)), _cell(_summary(rec)), _cell(rec.why_default)))
        lines.append("")
    lines.append("%d options in total." % total)
    return "\n".join(lines) + "\n"


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true", help="exit 1 if the generated file is stale")
    ap.add_argument("--out", default=str(OUT_PATH), help="output path")
    ns = ap.parse_args(argv)
    import fillet

    if not Path(fillet.__file__).resolve().is_relative_to(REPO_ROOT / "src"):
        print("fillet is imported from %s, not this clone: set PYTHONPATH=src" % fillet.__file__, file=sys.stderr)
        return 2
    text = render()
    out = Path(ns.out)
    if ns.check:
        if not out.exists() or out.read_text(encoding="utf-8") != text:
            print("%s is missing or stale: run tools/wizard/build_options_reference.py" % out.name, file=sys.stderr)
            return 1
        print("%s is up to date" % out.name)
        return 0
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    print("wrote %s" % out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
