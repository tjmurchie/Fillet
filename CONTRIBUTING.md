# Contributing to Fillet

Thank you for your interest in contributing. Fillet is research software in active development — contributions, bug reports, and feature suggestions are welcome.

## Getting started

```bash
git clone https://github.com/tjmurchie/Fillet.git
cd Fillet
conda config --set channel_priority strict    # environment.yml uses only conda-forge + bioconda (not "defaults")
conda env create -f environment.yml           # Python 3.11 and the external programs (see docs/INSTALLATION.md)
conda activate fillet
pip install -e '.[dev,gui]'
pytest -q --ignore=tests/test_mini_db_scalability.py
```

## Running the tests

```bash
pytest -q --ignore=tests/test_mini_db_scalability.py   # all tests (that file starts a real lastdb run and can hang)
pytest tests/test_damage_and_em.py  # specific file
pytest -k "em"                      # keyword filter
```

Tests run on GitHub for every push to `main` and every pull request (`.github/workflows/tests.yml`: Python 3.10-3.12, headless Qt). That workflow runs a curated, lab-data-free subset; the files left out, and why, are listed in a comment at the top of the workflow. It does not replace the full local run above.

Tests use only Python stdlib + pytest — no external tools required. Small fixtures live in `tests/fixtures/` and `examples/synthetic/`. `tests/conftest.py` exists but is deliberately thin: it forces the headless Qt platform for GUI tests and isolates one autouse per-test lock directory — it holds no shared object-construction fixtures. Do not mock the taxonomy or classifier internals; build minimal `ReadAssignment`/`TaxonSummary`/`Taxonomy` objects directly in the test module (see the `_ra()`/`_summary()`-style helpers at the top of most `test_*.py` files for the established pattern).

## Code style

- Python 3.10+ — use `|` union types, `match`, dataclasses
- No type: ignore comments unless absolutely unavoidable
- No comments explaining what the code does; only comments explaining non-obvious WHY (constraints, workarounds, hidden invariants)
- No premature abstractions — three similar lines is better than a helper that's only called twice
- No error handling for scenarios that cannot happen; trust framework guarantees

## Submitting changes

1. Open an issue first for anything beyond a small bug fix, so the design can be discussed before code is written.
2. Write tests for new behaviour. The test suite must pass (`pytest -q`) before submitting.
3. Keep PRs focused — one feature or fix per PR.
4. Commit messages: concise imperative summary in the first line, blank line, then context if needed.

## Adding a new CLI subcommand

1. Add the subparser in `cli.py` using `subparsers.add_parser()` with a clear `help=` string.
2. Add a `cmd_xxx(args)` function that validates args and calls the relevant module.
3. Add the dispatch case in `main()`.
4. Add at least one integration test that constructs an `argparse.Namespace` and calls `cmd_xxx`.

## Adding a new pipeline stage

Pipeline stages live in dedicated modules (`preprocessing.py`, `krakenutils.py`, `builddb.py`, `metagenome.py`). Keep each module importable without side effects. The `metagenome.py` orchestrator calls stage functions by import.

## Documentation

User-facing documentation (README, `docs/`, the manual, the in-app help text and the changelog) is checked by
`tests/test_docs_hygiene.py` (no personal or internal strings) and `tests/test_docs_commands.py` (every documented `fillet`
command must parse). Generated pages are rebuilt with the tools in `tools/wizard/` and `python -m fillet.explainers --write
docs/EXPLAINERS_GENERATED.md`; their tests fail when a generated file is stale.

`docs/DESIGN.md` holds developer-facing design notes. The wizard's default plausibility mode is the constant
`NEW_RUN_DEFAULT_MODE` in `src/fillet/wizard/plausmodel.py`; it is a maintainer decision.

## Reporting bugs

Open an issue with:
- Fillet version (`fillet --version`)
- Operating system and Python version
- The exact command that failed
- The full traceback (or the relevant portion of the `error.log` from a batch run)
- A minimal reproducible example if possible (synthetic FASTA + taxonomy snippet)

## Feature requests

Open an issue describing:
- The scientific use case
- What the expected input and output look like
- Whether you are willing to help implement it

---

## Versioning

Fillet uses **semantic versioning**: `MAJOR.MINOR.PATCH`.

| Increment | When |
|-----------|------|
| PATCH (`0.9.0 → 0.9.1`) | Bug fixes, documentation improvements, test additions — no API changes |
| MINOR (`0.9.x → 0.10.0`) | New features, new CLI flags, new output columns — backward-compatible |
| MAJOR (`0.x → 1.0.0`) | Breaking changes to CLI interface, output format, or SQLite schema |

### Single source of truth

The version lives in **one place only**: `src/fillet/__init__.py`:

```python
__version__ = "1.1.2"
```

`pyproject.toml` must be kept in sync manually. Everything else (`cli.py`, `gui/app.py`,
`progress.py`) imports `__version__` at runtime — never hardcode a version string elsewhere.

### Release process

1. Update `__version__` in `src/fillet/__init__.py`.
2. Update `version` in `pyproject.toml` to match.
3. Move `[Unreleased]` items in `CHANGELOG.md` to a new `[X.Y.Z] - YYYY-MM-DD` section, with a short user-facing Highlights list first.
4. Commit: `"Release vX.Y.Z"`.
5. Tag: `git tag -a vX.Y.Z -m "Release vX.Y.Z"` then `git push origin vX.Y.Z`.

### Pre-release labels

Use `0.9.0b1`, `0.9.0rc1` for beta / release-candidate cycles before a minor bump.

### Branch strategy

- `main` is always releasable — never merge a broken branch.
- Feature work on `feature/<short-description>` branches.
- PRs to `main` require all tests passing (`pytest -q --ignore=tests/test_mini_db_scalability.py`).
- One feature or fix per PR; keep diffs reviewable.

### CHANGELOG contribution

Every PR should add a bullet to the `[Unreleased]` section of `CHANGELOG.md` describing
what changed and why. The maintainer consolidates bullets into a new version section on release.
