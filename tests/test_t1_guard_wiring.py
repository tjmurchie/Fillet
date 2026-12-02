"""End-to-end wiring of the T1 guard switch: wizard state -> generated --config file / argv -> cmd_classify ->
evidence_tier.apply_t1_guard -> tier_guard_reason column in taxon_summary.tsv.

Fails if the toggle (config key or --no-t1-guard) stops reaching the classifier, or the guard stops running by default.
A guard reason is forced (t1_guard_reason patched) so the run has a T1 species row to cap; the point is the plumbing."""
from __future__ import annotations

import csv
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

import fillet.cli as cli_mod  # noqa: E402
import fillet.evidence_tier as E  # noqa: E402
from fillet.wizard.emit import build_invocation  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

REASON = "wiring test: forced guard reason"


def _args(tmp_path, *extra):
    nodes = tmp_path / "nodes.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n9606\t|\t1\t|\tspecies\t|\n")
    names = tmp_path / "names.dmp"
    names.write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n")
    acc = tmp_path / "acc2taxid.tsv"
    acc.write_text("ACC1\t9606\n")
    hits = tmp_path / "hits.tsv"
    hits.write_text("".join("read%d\tACC1\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n" % i for i in range(3)))
    out = tmp_path / "out"
    return cli_mod.build_parser().parse_args([
        "classify", "--input", str(hits), "--outdir", str(out), "--nodes", str(nodes), "--names", str(names),
        "--acc2taxid", str(acc), "--no-viewer", "--no-deconvolve", "--em-iterations", "0",
        "--min-composite-authenticity", "0", "--min-direct-reads", "1",
        "--windows-rank-promote-threshold", "0", *extra]), out


@pytest.fixture
def spy(monkeypatch):
    """Record the config every apply_t1_guard call receives; force every species row to T1 with a guard reason."""
    seen = []
    real = E.apply_t1_guard

    def wrapper(rows, config, taxonomy=None, skip_samples=None):
        seen.append(E.t1_guard_settings(config)["c6_t1_guard"])
        for r in rows:
            if str(getattr(r, "rank", "")).lower() == "species":
                r.authenticity_tier = 1
        return real(rows, config, taxonomy, skip_samples)

    monkeypatch.setattr(E, "apply_t1_guard", wrapper)
    monkeypatch.setattr(E, "t1_guard_reason", lambda m, sister, settings: REASON if settings.get("c6_t1_guard", True) else "")
    return seen


def _species_rows(out):
    path = next(out.rglob("*.taxon_summary.tsv"))
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert rows and "tier_guard_reason" in rows[0]
    return [r for r in rows if r["rank"] == "species"]


def test_default_run_applies_the_guard_and_writes_the_column(tmp_path, spy):
    args, out = _args(tmp_path)
    assert cli_mod.cmd_classify(args) == 0
    assert spy and all(spy)                       # the guard ran, switched on, in every annotate call
    sp = _species_rows(out)
    assert sp and all(r["tier_guard_reason"] == REASON and r["authenticity_tier"] == "2" for r in sp)


def test_no_t1_guard_flag_reaches_the_classifier(tmp_path, spy):
    args, out = _args(tmp_path, "--no-t1-guard")
    assert cli_mod.cmd_classify(args) == 0
    assert spy and not any(spy)
    sp = _species_rows(out)
    assert sp and all(r["tier_guard_reason"] == "" and r["authenticity_tier"] == "1" for r in sp)


def test_wizard_toggle_goes_through_the_generated_config_to_the_classifier(tmp_path, spy):
    state = WizardState(workflow="batch")
    default_inv = build_invocation(state, folder=str(tmp_path))
    assert default_inv.config_toml is None and "--no-t1-guard" not in default_inv.argv    # default on: nothing emitted
    state.set_config("authenticity", "c6_t1_guard", False)
    inv = build_invocation(state, folder=str(tmp_path))
    assert inv.config_toml and "c6_t1_guard = false" in inv.config_toml
    assert "--config" in inv.argv and inv.argv[inv.argv.index("--config") + 1] == inv.config_path
    with open(inv.config_path, "w") as fh:        # what the launcher writes next to the script
        fh.write(inv.config_toml)
    args, out = _args(tmp_path, "--config", inv.config_path)
    assert cli_mod.cmd_classify(args) == 0
    assert spy and not any(spy)
    sp = _species_rows(out)
    assert sp and all(r["tier_guard_reason"] == "" and r["authenticity_tier"] == "1" for r in sp)
