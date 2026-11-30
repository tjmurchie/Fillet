#!/usr/bin/env python3
"""List (default) or fix (--apply) files in the wizard clone that carry an execute bit but should be mode 100644.

The wizard clone lives on a NAS whose ACLs show every file as rwx, so git records hundreds of files as mode 100755.
Production has only about 23 executables. Rule used here: a file keeps its exec bit only when it is a script that
starts with a shebang line AND is in KEEP_DIRS (tools/) or ends in .sh; everything else is listed for 100644.

Usage:
    python3 -B -I normalise_modes.py [--root DIR]            # dry run: list what would change, change nothing
    python3 -B -I normalise_modes.py [--root DIR] --apply    # chmod the listed files to 0644

Notes:
- Nothing is changed without --apply. .git, caches and *_before_* backup files are skipped.
- On this NAS chmod 0644 also drops group write; if teammates need to edit, prefer leaving the working tree alone and
  recording 100644 in git instead: `git update-index --chmod=-x <file>` (or `git add --chmod=-x`) for each listed file
  (use --git-commands to print those lines).
"""
import argparse
import os
import stat
import sys

DEFAULT_ROOT = os.getcwd()   # the folder to scan; pass --root DIR to scan another one
SKIP_DIRS = {".git", "__pycache__", ".pytest_cache", "node_modules", ".mypy_cache", ".ruff_cache"}
KEEP_DIRS = ("tools",)


def has_shebang(path):
    try:
        with open(path, "rb") as fh:
            return fh.read(2) == b"#!"
    except OSError:
        return False


def keeps_exec(root, path):
    rel = os.path.relpath(path, root)
    top = rel.split(os.sep, 1)[0]
    return has_shebang(path) and (top in KEEP_DIRS or rel.endswith(".sh"))


def collect(root):
    change, keep = [], []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS]
        for name in filenames:
            if "_before_" in name:
                continue
            path = os.path.join(dirpath, name)
            try:
                st = os.lstat(path)
            except OSError:
                continue
            if not stat.S_ISREG(st.st_mode) or not (st.st_mode & 0o111):
                continue
            (keep if keeps_exec(root, path) else change).append(path)
    return sorted(change), sorted(keep)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=DEFAULT_ROOT)
    ap.add_argument("--apply", action="store_true", help="really chmod the listed files to 0644 (default: list only)")
    ap.add_argument("--git-commands", action="store_true", help="print git update-index --chmod=-x lines instead of a list")
    args = ap.parse_args(argv)
    change, keep = collect(args.root)
    for path in change:
        rel = os.path.relpath(path, args.root)
        print(("git update-index --chmod=-x %s" % rel) if args.git_commands else rel)
    print("# %d file(s) to set to 100644; %d script(s) keep the exec bit" % (len(change), len(keep)), file=sys.stderr)
    if not args.apply:
        print("# dry run: nothing changed (use --apply)", file=sys.stderr)
        return 0
    done = 0
    for path in change:
        os.chmod(path, 0o644)
        done += 1
    print("# applied to %d file(s)" % done, file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
