"""Blank (negative-control) pooling into the per-library classifications of `fillet batch`.

`fillet batch` classifies every library in its own cmd_classify call, so a blank used to be invisible to the
sample libraries (blank_fraction 0, 'Blank control' line vacuously met). The batch now aligns blanks first and
hands their alignments to each other library's classify call (``__pooled_blanks__``); the blank reads are
evidence only (never reported rows). These tests drive cmd_classify directly plus run_pipeline's plumbing."""
from __future__ import annotations

import csv
import os
from pathlib import Path
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import fillet.batch as batch_mod  # noqa: E402
import fillet.cli as cli_mod  # noqa: E402


def _toy(tmp_path: Path, sheet_roles=(("S1", "sample"), ("B1", "negative"), ("B2", "negative"))):
    (tmp_path / "nodes.dmp").write_text(
        "1\t|\t1\t|\tno rank\t|\n100\t|\t1\t|\tgenus\t|\n9606\t|\t100\t|\tspecies\t|\n"
        "9607\t|\t100\t|\tspecies\t|\n9608\t|\t100\t|\tspecies\t|\n")
    (tmp_path / "names.dmp").write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n100\t|\tGenus x\t|\t\t|\tscientific name\t|\n"
        "9606\t|\tShared sp\t|\t\t|\tscientific name\t|\n9607\t|\tSample only\t|\t\t|\tscientific name\t|\n"
        "9608\t|\tBlank only\t|\t\t|\tscientific name\t|\n")
    (tmp_path / "acc2taxid.tsv").write_text("ACC1\t9606\nACC2\t9607\nACC3\t9608\n")
    (tmp_path / "sheet.tsv").write_text(
        "sample_id\trole\n" + "".join(f"{s}\t{r}\n" for s, r in sheet_roles))


def _hits(tmp_path: Path, name: str, spec) -> str:
    """spec: {acc: n_reads}"""
    lines = []
    for acc, n in spec.items():
        for i in range(n):
            lines.append("%s_%s_%d\t%s\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n" % (name, acc, i, acc))
    p = tmp_path / f"{name}.hits.tsv"
    p.write_text("".join(lines))
    return str(p)


def _classify(tmp_path: Path, label: str, inputs, ids, pooled=None, depth_file=None, extra=()):
    out = tmp_path / label
    argv = ["classify", "--input", *inputs, "--sample-id", *ids, "--outdir", str(out),
            "--nodes", str(tmp_path / "nodes.dmp"), "--names", str(tmp_path / "names.dmp"),
            "--acc2taxid", str(tmp_path / "acc2taxid.tsv"), "--sample-sheet", str(tmp_path / "sheet.tsv"),
            "--no-viewer", "--no-deconvolve", "--em-iterations", "0", "--no-uniqweight",
            "--min-composite-authenticity", "0", "--min-direct-reads", "1",
            "--windows-rank-promote-threshold", "0", *extra]
    args = cli_mod.build_parser().parse_args(argv)
    if pooled is not None:
        setattr(args, "__pooled_blanks__", pooled)
    if depth_file is not None:
        setattr(args, "__sample_depths_override__", depth_file)
    assert cli_mod.cmd_classify(args) == 0
    return out


def _rows(out: Path, suffix="taxon_summary.tsv"):
    path = next(out.rglob(f"*.{suffix}"))
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _row(out, taxid, sample="S1"):
    return next(r for r in _rows(out) if r["sample_id"] == sample and r["taxid"] == taxid)


def _blank(tmp_path, name, spec, depth=None):
    return {"sample_id": name, "maf": _hits(tmp_path, name, spec), "query": None, "depth": depth}


SAMPLE = {"ACC1": 20, "ACC2": 20}


def test_batch_style_single_library_has_no_blank_evidence_baseline(tmp_path):
    _toy(tmp_path)
    out = _classify(tmp_path, "base", [_hits(tmp_path, "S1", SAMPLE)], ["S1"])
    assert float(_row(out, "9606")["blank_fraction"]) == 0.0


def test_pooled_blank_gives_shared_taxon_blank_fraction_and_t6_flag(tmp_path):
    _toy(tmp_path)
    s1 = _hits(tmp_path, "S1", SAMPLE)
    base = _classify(tmp_path, "base", [s1], ["S1"])
    out = _classify(tmp_path, "pooled", [s1], ["S1"], pooled=[_blank(tmp_path, "B1", {"ACC1": 6})])
    shared = _row(out, "9606")
    assert abs(float(shared["blank_fraction"]) - 6 / 26) < 1e-9
    assert float(shared["negative_weighted_reads"]) == 6.0
    assert float(shared["blank_rate_ratio"]) > 0
    assert "negative_control_overlap" in shared["flags"]
    # the blank lowers (never raises) the tier of the contaminated taxon; the clean taxon is untouched
    assert int(shared["authenticity_tier"]) >= int(_row(base, "9606")["authenticity_tier"])
    assert int(shared["authenticity_tier"]) > int(_row(base, "9606")["authenticity_tier"])
    clean, clean_base = _row(out, "9607"), _row(base, "9607")
    assert float(clean["blank_fraction"]) == 0.0
    assert {k: v for k, v in clean.items()} == {k: v for k, v in clean_base.items()}


def test_blank_rows_and_reads_are_not_reported(tmp_path):
    _toy(tmp_path)
    out = _classify(tmp_path, "pooled", [_hits(tmp_path, "S1", SAMPLE)], ["S1"],
                    pooled=[_blank(tmp_path, "B1", {"ACC1": 6, "ACC3": 9})])
    assert {r["sample_id"] for r in _rows(out)} == {"S1"}
    assert {r["sample_id"] for r in _rows(out, "read_assignments.tsv")} == {"S1"}
    # a blank-only taxon never becomes a row of the sample library
    assert not [r for r in _rows(out) if r["taxid"] == "9608"]


def test_no_blanks_is_byte_identical(tmp_path):
    _toy(tmp_path)
    s1 = _hits(tmp_path, "S1", SAMPLE)
    a = _classify(tmp_path, "a", [s1], ["S1"])
    b = _classify(tmp_path, "b", [s1], ["S1"], pooled=[])
    for suffix in ("taxon_summary.tsv", "read_assignments.tsv"):
        assert next(a.rglob(f"*.{suffix}")).read_bytes() == next(b.rglob(f"*.{suffix}")).read_bytes()


def test_blank_with_no_shared_taxon_changes_nothing(tmp_path):
    _toy(tmp_path)
    s1 = _hits(tmp_path, "S1", SAMPLE)
    a = _classify(tmp_path, "a", [s1], ["S1"])
    b = _classify(tmp_path, "b", [s1], ["S1"], pooled=[_blank(tmp_path, "B1", {"ACC3": 5})])
    # species rows are untouched (the shared genus/root rows legitimately see the blank's roll-up reads,
    # exactly as in a single multi-input classify call)
    sp = lambda o: [r for r in _rows(o) if r["rank"] == "species"]  # noqa: E731
    assert sp(a) == sp(b) and sp(a)
    assert not [r for r in _rows(b) if r["taxid"] == "9608"]


def test_multiple_blanks_are_summed(tmp_path):
    _toy(tmp_path)
    s1 = _hits(tmp_path, "S1", SAMPLE)
    out = _classify(tmp_path, "pooled", [s1], ["S1"],
                    pooled=[_blank(tmp_path, "B1", {"ACC1": 6}), _blank(tmp_path, "B2", {"ACC1": 4})])
    r = _row(out, "9606")
    assert float(r["negative_weighted_reads"]) == 10.0
    assert abs(float(r["blank_fraction"]) - 10 / 30) < 1e-9


def test_blank_order_does_not_matter(tmp_path):
    _toy(tmp_path)
    s1 = _hits(tmp_path, "S1", SAMPLE)
    b1, b2 = _blank(tmp_path, "B1", {"ACC1": 6}), _blank(tmp_path, "B2", {"ACC1": 4})
    x = _classify(tmp_path, "x", [s1], ["S1"], pooled=[b1, b2])
    y = _classify(tmp_path, "y", [s1], ["S1"], pooled=[b2, b1])
    assert next(x.rglob("*.taxon_summary.tsv")).read_bytes() == next(y.rglob("*.taxon_summary.tsv")).read_bytes()


def test_blank_rate_ratio_uses_each_libraries_own_depth(tmp_path):
    _toy(tmp_path)
    s1 = _hits(tmp_path, "S1", SAMPLE)
    out = _classify(tmp_path, "pooled", [s1], ["S1"], pooled=[_blank(tmp_path, "B1", {"ACC1": 6}, depth=100)],
                    depth_file={"S1": 1000})
    # (6 / 100) / (20 / 1000) = 3.0
    assert abs(float(_row(out, "9606")["blank_rate_ratio"]) - 3.0) < 1e-9


def test_blank_depth_ignored_when_the_sample_has_no_depth(tmp_path):
    _toy(tmp_path)
    s1 = _hits(tmp_path, "S1", SAMPLE)
    out = _classify(tmp_path, "pooled", [s1], ["S1"], pooled=[_blank(tmp_path, "B1", {"ACC1": 6}, depth=100000)])
    # count-based fallback on both sides: (6 / 6) / (20 / 40) = 2.0, not a depth-mismatched ratio
    assert abs(float(_row(out, "9606")["blank_rate_ratio"]) - 2.0) < 1e-9


def test_missing_blank_alignment_warns_and_is_skipped(tmp_path, capsys):
    _toy(tmp_path)
    s1 = _hits(tmp_path, "S1", SAMPLE)
    out = _classify(tmp_path, "pooled", [s1], ["S1"],
                    pooled=[{"sample_id": "B1", "maf": str(tmp_path / "nope.maf"), "query": None, "depth": None}])
    assert "not found" in capsys.readouterr().err
    assert float(_row(out, "9606")["blank_fraction"]) == 0.0


def test_pooled_id_that_is_not_a_blank_role_is_not_pooled(tmp_path, capsys):
    _toy(tmp_path, sheet_roles=(("S1", "sample"), ("B1", "sample")))
    s1 = _hits(tmp_path, "S1", SAMPLE)
    out = _classify(tmp_path, "pooled", [s1], ["S1"], pooled=[_blank(tmp_path, "B1", {"ACC1": 6})])
    assert "not a negative-control role" in capsys.readouterr().err
    assert float(_row(out, "9606")["blank_fraction"]) == 0.0


def test_log_line_names_blank_and_sample(tmp_path, capsys):
    _toy(tmp_path)
    _classify(tmp_path, "pooled", [_hits(tmp_path, "S1", SAMPLE)], ["S1"], pooled=[_blank(tmp_path, "B1", {"ACC1": 6})])
    assert "Pooled blank control(s) B1 into S1" in capsys.readouterr().err


# ── batch plumbing (run_pipeline with the per-library align+classify replaced by a recorder) ──────────────

def _run_batch(tmp_path, samples, **kw):
    calls = []

    def _fake(sample, cfg, **k):
        lib = k["sample_id"]
        maf = tmp_path / "mafs" / f"{lib}.last.maf"
        maf.parent.mkdir(exist_ok=True)
        maf.write_text("a score=1\n\n")
        calls.append((lib, k.get("pooled_blanks")))
        return {"maf_path": str(maf), "reads_assigned": 1, "taxa_with_reads": 1,
                "preprocess_stats": {"after_dedup": 1000 + len(calls)}}

    with patch.object(batch_mod, "run_sample_align_classify", side_effect=_fake):
        batch_mod.run_pipeline(samples, outdir=str(tmp_path / "out"), nodes_path=str(tmp_path / "nodes.dmp"),
                               use_shared_db=False, yes=True, verbose=False, merge_at_end=False, **kw)
    return calls


def _lib_samples(order):
    spec = {"S1": False, "S2": False, "B1": True}
    return [{"library_id": k, "r1_path": f"{k}.fastq.gz", "is_control": spec[k]} for k in order]


def test_batch_aligns_blanks_first_and_pools_them_into_samples(tmp_path):
    calls = _run_batch(tmp_path, _lib_samples(["S1", "B1", "S2"]))
    assert [c[0] for c in calls] == ["B1", "S1", "S2"]            # blank first, others keep their order
    by = dict(calls)
    assert by["B1"] is None                                       # a blank is never pooled into itself
    for s in ("S1", "S2"):
        assert [e["sample_id"] for e in by[s]] == ["B1"]
        assert Path(by[s][0]["maf"]).name == "B1.last.maf" and by[s][0]["depth"] == 1001


def test_batch_blank_last_in_the_sheet_still_pooled(tmp_path):
    calls = _run_batch(tmp_path, _lib_samples(["S1", "S2", "B1"]))
    assert [c[0] for c in calls] == ["B1", "S1", "S2"]
    assert all(e and e[0]["sample_id"] == "B1" for lib, e in calls if lib != "B1")


def test_batch_opt_out_restores_old_behaviour(tmp_path):
    calls = _run_batch(tmp_path, _lib_samples(["S1", "B1", "S2"]), pool_blanks=False)
    assert [c[0] for c in calls] == ["S1", "B1", "S2"]
    assert all(e is None for _, e in calls)


def test_batch_without_blanks_is_unchanged(tmp_path):
    samples = [{"library_id": k, "r1_path": f"{k}.fastq.gz", "is_control": False} for k in ("S2", "S1")]
    calls = _run_batch(tmp_path, samples)
    assert [c[0] for c in calls] == ["S2", "S1"]
    assert all(e is None for _, e in calls)


def test_batch_logs_which_blank_goes_into_which_sample(tmp_path, capsys):
    _run_batch(tmp_path, _lib_samples(["S1", "B1"]))
    out = capsys.readouterr().out
    assert "[blank pooling] S1: pooling blank(s) B1" in out


def test_cli_flag_defaults_on_and_no_pool_blanks_turns_it_off(tmp_path):
    base = ["batch", "--metadata", "m.xlsx", "--outdir", str(tmp_path / "out"), "--nodes", "n.dmp", "--yes"]
    assert cli_mod.build_parser().parse_args(base).pool_blanks is True
    assert cli_mod.build_parser().parse_args(base + ["--no-pool-blanks"]).pool_blanks is False
    with patch("fillet.batch.run_batch_pipeline", return_value={"merged_group_errors": {}}) as rb:
        cli_mod.cmd_batch(cli_mod.build_parser().parse_args(base + ["--no-pool-blanks"]))
    assert rb.call_args.kwargs["pool_blanks"] is False
