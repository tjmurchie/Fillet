#!/usr/bin/env python3
"""Write src/fillet/_build_info.json (commit sha + build time) before building a wheel/sdist.

Release procedure: run this from a git checkout just before `python -m build`, so installs
without a .git directory still record which commit they were built from:

    python tools/write_build_info.py

fillet.runinfo reads the file if present (see fillet_version_commit()). The file is
generated, not source: do not commit it. Never fails the build: without git it writes
commit "unknown".
"""
from __future__ import annotations

import datetime as dt
import json
import subprocess
import sys
from pathlib import Path


def _git(root: Path, *args: str) -> str:
    try:
        out = subprocess.run(["git", "-C", str(root), *args], capture_output=True,
                             text=True, timeout=10)
        return out.stdout.strip() if out.returncode == 0 else ""
    except Exception:
        return ""


def main(argv: list) -> int:
    root = Path(argv[1]).resolve() if len(argv) > 1 else Path(__file__).resolve().parent.parent
    sha = _git(root, "rev-parse", "HEAD")
    dirty = bool(_git(root, "status", "--porcelain")) if sha else False
    data = {
        "commit": sha[:12] if sha else "unknown",
        "commit_full": sha or "unknown",
        "dirty": dirty,
        "built": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
    }
    out = root / "src" / "fillet" / "_build_info.json"
    out.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {out}: {data['commit']}{' (dirty tree)' if dirty else ''}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
