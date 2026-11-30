"""Record (or re-run) the argument-guard matrix of `fillet batch`, `metagenome` and `classify`.

Every case runs `fillet.cli.main(argv)` in this process with the pipeline entry points replaced by
stand-ins, so nothing runs past the guards. For each case the script stores the argv, the return
code (a SystemExit from argparse counts as its code), whether a pipeline stand-in was reached, and
the captured stdout and stderr.

The baseline file was recorded against the unmodified command line, before the guards moved into
`fillet.preflight_guards`; `tests/test_preflight_guards.py` re-runs the same matrix and requires an
exact match.

Usage:
    PYTHONPATH=<repo>/src python tools/wizard/record_guard_baseline.py --out tests/fixtures/wizard/guard_baseline.json
    PYTHONPATH=<repo>/src python tools/wizard/record_guard_baseline.py --check tests/fixtures/wizard/guard_baseline.json
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import os
import sys
from typing import Any, Dict, List, Optional, Tuple
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
FIXTURE_DIR = os.path.join(REPO, "tests", "fixtures", "wizard", "guard")
FIX_TOKEN = "@FIX@"

# Fake paths: nothing here is ever created or read, because the pipeline stand-ins return at once.
_B = ["--metadata", "/nonexistent_guard/meta.tsv", "--outdir", "/nonexistent_guard/out", "--nodes", "/nonexistent_guard/nodes.dmp"]
_M = ["--sample-id", "s1", "--outdir", "/nonexistent_guard/out", "--nodes", "/nonexistent_guard/nodes.dmp"]

# (case name, argv; `@FIX@` stands for the guard fixture folder, `answer` = reply to the prompt, if any)
MATRIX: List[Tuple[str, List[str], Optional[str]]] = [
    # ---- batch: required arguments, one at a time
    ("batch_no_args", ["batch"], None),
    ("batch_missing_outdir", ["batch", "--metadata", "/nonexistent_guard/meta.tsv"], None),
    ("batch_missing_nodes", ["batch", "--metadata", "/nonexistent_guard/meta.tsv", "--outdir", "/nonexistent_guard/out"], None),
    ("batch_ok_yes", ["batch"] + _B + ["--yes"], None),
    ("batch_prompt_declined", ["batch"] + _B + ["--threads", "8"], "n"),
    ("batch_prompt_accepted", ["batch"] + _B + ["--threads", "8"], "y"),
    # ---- batch: plausibility inputs
    ("batch_plausible_taxa_missing_file", ["batch"] + _B + ["--yes", "--plausible-taxa", "/nonexistent_guard/plausible.tsv"], None),
    ("batch_plausible_taxa_no_tab", ["batch"] + _B + ["--yes", "--plausible-taxa", FIX_TOKEN + "/bad_plausible.csv"], None),
    ("batch_plausible_taxon_bad_spec", ["batch"] + _B + ["--yes", "--plausible-taxon", "Zea mays:-3"], None),
    ("batch_plausible_taxon_ok", ["batch"] + _B + ["--yes", "--plausible-taxon", "Zea mays:1.5"], None),
    ("batch_never_implausible_missing_file", ["batch"] + _B + ["--yes", "--never-implausible", "/nonexistent_guard/never.tsv"], None),
    ("batch_never_implausible_file_ignored_when_off",
     ["batch"] + _B + ["--yes", "--no-never-implausible", "--never-implausible", "/nonexistent_guard/never.tsv"], None),
    ("batch_captive_prone_missing_file", ["batch"] + _B + ["--yes", "--captive-prone", "/nonexistent_guard/captive.tsv"], None),
    ("batch_captive_prone_file_ignored_when_off",
     ["batch"] + _B + ["--yes", "--no-captive-prone", "--captive-prone", "/nonexistent_guard/captive.tsv"], None),
    # ---- batch: shared-DB-only flags under --no-shared-db
    ("batch_no_shared_db_alone", ["batch"] + _B + ["--yes", "--no-shared-db"], None),
    ("batch_no_shared_db_anchor_pull", ["batch"] + _B + ["--yes", "--no-shared-db", "--anchor-pull"], None),
    ("batch_no_shared_db_organelle_cap", ["batch"] + _B + ["--yes", "--no-shared-db", "--organelle-cap", "5"], None),
    ("batch_no_shared_db_two_flags",
     ["batch"] + _B + ["--yes", "--no-shared-db", "--anchor-pull", "--organelle-diversity-n", "3"], None),
    ("batch_no_shared_db_three_flags",
     ["batch"] + _B + ["--yes", "--no-shared-db", "--anchor-pull", "--organelle-cap", "5", "--barcode-per-locus-cap", "2"], None),
    ("batch_shared_db_anchor_pull_ok", ["batch"] + _B + ["--yes", "--anchor-pull"], None),
    # ---- batch: --threads-per-sample warning
    ("batch_threads_per_sample_warns", ["batch"] + _B + ["--yes", "--threads", "32", "--threads-per-sample", "8"], None),
    ("batch_threads_per_sample_equal_no_warn", ["batch"] + _B + ["--yes", "--threads", "8", "--threads-per-sample", "8"], None),
    ("batch_threads_per_sample_larger_no_warn", ["batch"] + _B + ["--yes", "--threads", "8", "--threads-per-sample", "16"], None),
    ("batch_threads_per_sample_zero_no_warn", ["batch"] + _B + ["--yes", "--threads", "8", "--threads-per-sample", "0"], None),
    ("batch_threads_per_sample_with_error",
     ["batch", "--metadata", "/nonexistent_guard/meta.tsv", "--threads", "32", "--threads-per-sample", "8"], None),
    # ---- batch: argparse refuses before any guard
    ("batch_bad_int", ["batch"] + _B + ["--threads", "many"], None),
    # ---- metagenome
    ("metagenome_no_args", ["metagenome"], None),
    ("metagenome_bad_sample_id", ["metagenome", "--sample-id", "a/b", "--outdir", "/nonexistent_guard/out",
                                  "--nodes", "/nonexistent_guard/nodes.dmp", "--query", "/nonexistent_guard/q.fa"], None),
    ("metagenome_hidden_sample_id", ["metagenome", "--sample-id", ".hidden", "--outdir", "/nonexistent_guard/out",
                                     "--nodes", "/nonexistent_guard/nodes.dmp", "--query", "/nonexistent_guard/q.fa"], None),
    ("metagenome_space_sample_id_ok", ["metagenome", "--sample-id", "a b", "--outdir", "/nonexistent_guard/out",
                                       "--nodes", "/nonexistent_guard/nodes.dmp", "--query", "/nonexistent_guard/q.fa", "--yes"], None),
    ("metagenome_no_input", ["metagenome"] + _M, None),
    ("metagenome_query_and_fastq", ["metagenome"] + _M + ["--query", "/nonexistent_guard/q.fa", "--fastq-r1", "/nonexistent_guard/r1.fq.gz"], None),
    ("metagenome_fastq_and_bam", ["metagenome"] + _M + ["--fastq-r1", "/nonexistent_guard/r1.fq.gz", "--bam", "/nonexistent_guard/a.bam"], None),
    ("metagenome_all_three", ["metagenome"] + _M + ["--query", "q", "--fastq-r1", "r", "--bam", "b"], None),
    ("metagenome_from_stage_no_input", ["metagenome"] + _M + ["--from-stage", "classify", "--yes"], None),
    ("metagenome_anchor_pull", ["metagenome"] + _M + ["--query", "/nonexistent_guard/q.fa", "--anchor-pull", "--yes"], None),
    ("metagenome_organelle_cap", ["metagenome"] + _M + ["--query", "/nonexistent_guard/q.fa", "--organelle-cap", "5", "--yes"], None),
    ("metagenome_two_shared_flags",
     ["metagenome"] + _M + ["--query", "/nonexistent_guard/q.fa", "--organelle-cap", "5", "--barcode-per-locus-cap", "2", "--yes"], None),
    ("metagenome_anchor_and_organelle",
     ["metagenome"] + _M + ["--query", "/nonexistent_guard/q.fa", "--anchor-pull", "--organelle-diversity-n", "3", "--yes"], None),
    ("metagenome_ok_yes", ["metagenome"] + _M + ["--query", "/nonexistent_guard/q.fa", "--yes"], None),
    ("metagenome_ok_fastq_platform_prompt_declined",
     ["metagenome"] + _M + ["--fastq-r1", "/nonexistent_guard/r1.fq.gz", "--fastq-r2", "/nonexistent_guard/r2.fq.gz", "--platform", "NovaSeq", "--threads", "8"], "n"),
    ("metagenome_ok_bam_prompt_accepted", ["metagenome"] + _M + ["--bam", "/nonexistent_guard/a.bam", "--threads", "8"], "y"),
    # ---- classify (no argument-only guard of its own: argparse does the checking)
    ("classify_no_args", ["classify"], None),
    ("classify_missing_outdir", ["classify", "--input", "/nonexistent_guard/a.tsv"], None),
]


def _fixture_dir() -> str:
    return FIXTURE_DIR


def _expand(argv: List[str]) -> List[str]:
    return [tok.replace(FIX_TOKEN, _fixture_dir()) for tok in argv]


def _normalise(text: str) -> str:
    return text.replace(_fixture_dir(), FIX_TOKEN)


def run_case(argv: List[str], answer: Optional[str] = None) -> Dict[str, Any]:
    """Run one argv through ``fillet.cli.main`` with the pipelines replaced; never raises."""
    import fillet.batch
    import fillet.cli
    import fillet.metagenome

    reached: List[str] = []

    def _stand_in(name: str, result: Any):
        def fake(*args: Any, **kwargs: Any) -> Any:
            reached.append(name)
            return result
        return fake

    def fake_input(prompt: str = "") -> str:
        if answer is None:
            raise AssertionError("unexpected prompt: %r" % prompt)
        return answer

    out, err = io.StringIO(), io.StringIO()
    rc: Any
    with contextlib.ExitStack() as stack:
        stack.enter_context(mock.patch.object(fillet.batch, "run_batch_pipeline", _stand_in("run_batch_pipeline", {})))
        stack.enter_context(mock.patch.object(fillet.batch, "run_pipeline", _stand_in("run_pipeline", {})))
        stack.enter_context(mock.patch.object(fillet.metagenome, "write_output_readme", _stand_in("write_output_readme", None)))
        stack.enter_context(mock.patch("builtins.input", fake_input))
        stack.enter_context(contextlib.redirect_stdout(out))
        stack.enter_context(contextlib.redirect_stderr(err))
        try:
            rc = fillet.cli.main(_expand(argv))
        except SystemExit as exc:
            rc = exc.code if isinstance(exc.code, int) else (0 if exc.code is None else str(exc.code))
    return {
        "argv": argv,
        "answer": answer,
        "rc": rc,
        "pipeline": [name for name in reached if name != "write_output_readme"],
        "stderr": _normalise(err.getvalue()),
        "stdout": _normalise(out.getvalue()),
    }


def run_matrix() -> List[Dict[str, Any]]:
    cases = []
    for name, argv, answer in MATRIX:
        row = run_case(argv, answer)
        row["case"] = name
        cases.append(row)
    return cases


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", help="write the baseline JSON to this file")
    ap.add_argument("--check", help="compare a fresh run with this baseline file")
    ns = ap.parse_args(argv)
    cases = run_matrix()
    text = json.dumps(cases, indent=1, sort_keys=True, ensure_ascii=False) + "\n"
    if ns.out:
        with open(ns.out, "w", encoding="utf-8") as fh:
            fh.write(text)
        print("recorded %d cases to %s" % (len(cases), ns.out))
    if ns.check:
        with open(ns.check, encoding="utf-8") as fh:
            expected = fh.read()
        if expected != text:
            print("guard matrix differs from %s" % ns.check, file=sys.stderr)
            return 1
        print("guard matrix matches %s" % ns.check)
    if not ns.out and not ns.check:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
