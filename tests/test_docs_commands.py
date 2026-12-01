"""Documented ``fillet ...`` commands must parse with the real argparse parser (never executed)."""

import contextlib
import io
import re
import shlex
from pathlib import Path

import pytest

from fillet import cli

ROOT = Path(__file__).resolve().parents[1]
DOCS = [ROOT / "README.md", ROOT / "docs" / "GETTING_STARTED.md", ROOT / "docs" / "WIZARD.md",
        ROOT / "docs" / "INSTALLATION.md", ROOT / "docs" / "READING_RESULTS.md", ROOT / "examples" / "synthetic" / "README.md"]

FENCE = re.compile(r"```(?:bash|sh|shell)\n(.*?)```", re.S)


def _commands(text):
    """Yield (line number, command string) for each ``fillet`` command in fenced code blocks."""
    for block in FENCE.finditer(text):
        start = text[:block.start(1)].count("\n") + 1
        lines = block.group(1).split("\n")
        i = 0
        while i < len(lines):
            line = lines[i].strip()
            if line.startswith("fillet "):
                n = start + i
                cmd = line
                while cmd.endswith("\\") and i + 1 < len(lines):
                    i += 1
                    cmd = cmd[:-1].rstrip() + " " + lines[i].strip()
                # strip a trailing comment
                cmd = re.sub(r"\s+#.*$", "", cmd)
                yield n, cmd
            i += 1


def _collect():
    out = []
    for path in DOCS:
        if not path.exists():
            continue
        for n, cmd in _commands(path.read_text(encoding="utf-8")):
            # placeholders and optional syntax cannot be parsed literally
            if "..." in cmd or "<" in cmd or "[" in cmd or "|" in cmd or "*" in cmd or "&&" in cmd:
                continue
            out.append(pytest.param(cmd, id=f"{path.name}:{n}"))
    return out


CASES = _collect()


def test_documented_commands_were_found():
    assert len(CASES) >= 20


@pytest.mark.parametrize("cmd", CASES)
def test_documented_command_parses(cmd):
    try:
        argv = shlex.split(cmd)
    except ValueError as exc:  # pragma: no cover
        pytest.fail(f"cannot tokenise: {cmd}: {exc}")
    assert argv[0] == "fillet"
    parser = cli.build_parser()
    err = io.StringIO()
    try:
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
            parser.parse_args(argv[1:])
    except SystemExit as exc:
        # --help / --version exit 0; anything else is a parse failure
        if exc.code not in (0, None):
            pytest.fail(f"does not parse: {cmd}\n{err.getvalue().strip().splitlines()[-1] if err.getvalue() else ''}")
