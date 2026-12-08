"""Wizard-simulation Stage 0 (1.1.2): strict-truth forwarding and semantics, corrected help text,
duplicate-manifest-row reporting, and the simulation settings living once in the wizard.

Each test here fails on the 1.1.1 code it replaces.
"""
from __future__ import annotations

import argparse
import ast
import gzip
import inspect
from pathlib import Path
from unittest.mock import patch

import pytest


def _sim():
    """fillet.simulation, imported lazily (keeps this module's collection free of import side effects)."""
    import fillet.simulation as sim
    return sim


# ======================================================================= a. strict forwarding

def _call_sites(module, names):
    tree = ast.parse(inspect.getsource(module))
    return [n for n in ast.walk(tree)
            if isinstance(n, ast.Call) and isinstance(n.func, (ast.Name, ast.Attribute))
            and (n.func.id if isinstance(n.func, ast.Name) else n.func.attr) in names]


def test_sim_strict_is_a_parameter_of_every_pipeline_entry_point():
    import fillet.batch as batch
    import fillet.metagenome as meta
    for fn in (batch.run_pipeline, batch.run_batch_pipeline, meta.run_metagenome_pipeline,
               meta.run_batch_metagenome_pipeline):
        assert "sim_strict" in inspect.signature(fn).parameters, fn.__name__
    assert "sim_strict" in {f.name for f in __import__("dataclasses").fields(meta.AlignClassifyConfig)}


def test_cli_forwards_sim_strict_to_each_pipeline_entry_point():
    import fillet.cli as cli
    sites = _call_sites(cli, {"run_batch_pipeline", "run_pipeline", "run_batch_metagenome_pipeline"})
    assert len(sites) >= 3
    for call in sites:
        assert "sim_strict" in {kw.arg for kw in call.keywords}, call.lineno


def test_batch_forwards_sim_strict_to_the_shared_config_and_the_merged_group_classify():
    import fillet.batch as batch
    for call in _call_sites(batch, {"AlignClassifyConfig", "run_metagenome_pipeline", "run_pipeline"}):
        assert "sim_strict" in {kw.arg for kw in call.keywords}, call.lineno
    # run_batch_pipeline hands it on to run_pipeline
    wrapper = [c for c in _call_sites(batch, {"run_pipeline"})]
    assert wrapper and all("sim_strict" in {kw.arg for kw in c.keywords} for c in wrapper)


def test_per_sample_classify_namespace_carries_sim_strict():
    """metagenome.py builds the per-sample classify Namespace; cmd_classify reads args.sim_strict."""
    import fillet.metagenome as meta
    tree = ast.parse(inspect.getsource(meta.run_metagenome_pipeline))
    spaces = [n for n in ast.walk(tree)
              if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "Namespace"]
    assert spaces
    assert any("sim_strict" in {kw.arg for kw in n.keywords} for n in spaces)


def _metagenome_args(tmp_path, *extra):
    from fillet.cli import build_parser
    query = tmp_path / "reads.fasta"
    query.write_text(">read1\nACGT\n")
    nodes = tmp_path / "nodes.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
    idx = tmp_path / "idx.tsv.gz"
    with gzip.open(idx, "wt") as fh:
        fh.write("NC_1.1\t1\t10\ttitle\n")
    return build_parser().parse_args([
        "metagenome", "--query", str(query), "--sample-id", "s1", "--outdir", str(tmp_path / "out"),
        "--nodes", str(nodes), "--yes", "--simulation", "--simulation-nt-index", str(idx), *extra])


def test_metagenome_reaches_the_per_sample_pipeline_with_strict_and_exits_nonzero_at_the_end(tmp_path):
    import fillet.cli as cli
    import fillet.metagenome as meta
    seen = {}

    def fake_pipeline(**kwargs):
        seen.update(kwargs)
        return {"library_id": kwargs.get("sample_id"), "simulation_strict_failure": "1 unresolved"}

    args = _metagenome_args(tmp_path, "--simulation-strict")
    with patch.object(meta, "run_metagenome_pipeline", fake_pipeline):
        rc = cli.cmd_metagenome(args)
    assert seen["sim_strict"] is True          # was never forwarded: strict was silently off while scoring
    assert rc == 1                              # failure reported at the END, after the sample finished


def test_metagenome_without_strict_is_unchanged(tmp_path):
    import fillet.cli as cli
    import fillet.metagenome as meta
    seen = {}

    def fake_pipeline(**kwargs):
        seen.update(kwargs)
        return {"library_id": kwargs.get("sample_id")}

    with patch.object(meta, "run_metagenome_pipeline", fake_pipeline):
        rc = cli.cmd_metagenome(_metagenome_args(tmp_path))
    assert seen["sim_strict"] is False
    assert rc == 0


def test_batch_exit_code_reflects_scoring_time_strict_failures(tmp_path):
    import fillet.cli as cli
    from fillet.cli import build_parser
    meta = tmp_path / "m.tsv"
    meta.write_text("library_id\n")
    args = build_parser().parse_args([
        "batch", "--metadata", str(meta), "--outdir", str(tmp_path / "o"), "--nodes", str(tmp_path / "n"),
        "--yes", "--blast-db-dir", str(tmp_path), "--kraken-db", str(tmp_path),
        "--simulation", "--simulation-nt-index", str(tmp_path / "i"), "--simulation-strict"])
    seen = {}

    def fake_batch(**kwargs):
        seen.update(kwargs)
        return {"simulation_strict_failures": {"libA": "unresolved"}, "merged_group_errors": {}}

    with patch("fillet.batch.run_batch_pipeline", fake_batch):
        rc = cli.cmd_batch(args)
    assert seen.get("sim_strict") is True
    assert rc == 1


class TestStrictScoringNeverLosesOutputs:
    """The inline hook runs BEFORE the .fillet is written, so strict must not abort there."""

    def _assignments(self):
        from fillet.relic_lca import ReadAssignment
        common = dict(sample_id="S1", assigned_name="", assigned_rank="", posterior=0.0, entropy=0.0, reason="",
                      n_hits_raw=1, n_hits_used=1, best_hit_taxid="", best_hit_name="", best_bitscore=100.0,
                      best_pident=95.0, best_evalue=1e-30, best_qcov=0.9)
        return [
            ReadAssignment(read_id="NC_1.1:+:1:50:a/1", assigned_taxid="9606", status="assigned", **common),
            ReadAssignment(read_id="NC_2.1:+:1:50:b/1", assigned_taxid="0", status="unclassified_no_hits", **common),
        ]

    def _taxonomy(self):
        from fillet.taxonomy import Taxon, Taxonomy
        return Taxonomy({"1": Taxon("1", "1", "no rank", "root"), "10": Taxon("10", "1", "genus", "Genus G"),
                         "9606": Taxon("9606", "10", "species", "Homo sapiens")})

    def _index(self, tmp_path, lines="NC_1.1\t9606\t1000\ttitle\n"):
        p = tmp_path / "idx.tsv.gz"
        with gzip.open(p, "wt") as fh:
            fh.write(lines)
        return str(p)

    def _args(self, tmp_path, strict, **kw):
        return argparse.Namespace(simulation=True, sim_nt_index=self._index(tmp_path), sim_strict=strict,
                                  sim_min_resolution_fraction=0.5, prefix="S1", **kw)

    def test_unresolved_truth_with_strict_writes_everything_then_records_the_failure(self, tmp_path, capsys):
        from fillet.cli import _run_inline_simulation_scoring
        args = self._args(tmp_path, True)
        result = _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert result is not None                                   # no SystemExit; scoring rows returned for the .fillet
        for name in ("S1.simulation_reads.tsv", "S1.simulation_summary.tsv", "S1.simulation_unresolved_truth.tsv",
                     "S1.simulation_reads_final.tsv", "S1.simulation_summary_final.tsv"):
            assert (tmp_path / name).exists(), name
        assert "NC_2.1" in (tmp_path / "S1.simulation_unresolved_truth.tsv").read_text()
        assert getattr(args, "__sim_strict_failure__", "")           # recorded for pipeline_summary/.fillet/exit code
        err = capsys.readouterr().err
        assert "Error: --simulation-strict" in err and "exit non-zero" in err

    def test_same_run_without_strict_is_unchanged(self, tmp_path, capsys):
        from fillet.cli import _run_inline_simulation_scoring
        args = self._args(tmp_path, False)
        result = _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert result is not None
        assert (tmp_path / "S1.simulation_unresolved_truth.tsv").exists()
        assert not getattr(args, "__sim_strict_failure__", None)
        assert "Error: --simulation-strict" not in capsys.readouterr().err

    def test_fully_resolved_truth_with_strict_is_not_a_failure(self, tmp_path):
        from fillet.cli import _run_inline_simulation_scoring
        args = self._args(tmp_path, True)
        args.sim_nt_index = self._index(tmp_path, "NC_1.1\t9606\t1000\ta\nNC_2.1\t9606\t1000\tb\n")
        result = _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert result is not None and not getattr(args, "__sim_strict_failure__", None)

    def test_a_real_library_in_a_strict_run_is_reported_not_fatal(self, tmp_path):
        """Nothing resolves (real Illumina read names): scoring is skipped, outputs elsewhere stay valid,
        and strict turns the skip into a recorded failure instead of a silent warning."""
        from fillet.cli import _run_inline_simulation_scoring
        args = self._args(tmp_path, True)
        args.sim_nt_index = self._index(tmp_path, "NC_UNRELATED.1\t1\t10\ttitle\n")
        result = _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert result is None
        assert getattr(args, "__sim_strict_failure__", "")

    def test_cmd_classify_writes_the_fillet_and_returns_nonzero(self, tmp_path):
        """End to end through the real cmd_classify: the .fillet exists even though strict failed."""
        import fillet.cli as cli
        from fillet.cli import build_parser
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n9606\t|\t1\t|\tspecies\t|\n")
        names = tmp_path / "names.dmp"
        names.write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n")
        acc2taxid = tmp_path / "acc2taxid.tsv"
        acc2taxid.write_text("ACC1\t9606\n")
        hits = tmp_path / "hits.tsv"
        hits.write_text("NC_1.1:+:1:50:a/1\tACC1\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n"
                        "NC_2.1:+:1:50:b/1\tACC1\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n")
        idx = self._index(tmp_path)

        def run(out, strict):
            argv = ["classify", "--input", str(hits), "--outdir", str(out), "--nodes", str(nodes),
                    "--names", str(names), "--acc2taxid", str(acc2taxid), "--no-viewer", "--no-deconvolve",
                    "--no-supplementary-report", "--no-damage-plots", "--em-iterations", "0",
                    "--simulation", "--simulation-nt-index", idx]
            return cli.cmd_classify(build_parser().parse_args(argv + (["--simulation-strict"] if strict else [])))

        assert run(tmp_path / "plain", False) == 0
        assert run(tmp_path / "strict", True) == 1
        assert list((tmp_path / "strict").rglob("*.fillet")), "strict must not lose the .fillet"
        assert list((tmp_path / "strict").rglob("*.simulation_unresolved_truth.tsv"))


# ======================================================================= d. duplicate manifest rows

def _manifest(tmp_path, text, name="m.csv"):
    p = tmp_path / name
    p.write_text(text)
    return p


def test_conflicting_duplicate_manifest_rows_are_listed_and_warned(tmp_path, capsys):
    p = _manifest(tmp_path, "accession,spp,taxid\nAB1.1,Ursus arctos,9644\nAB2.1,Canis lupus,9612\nAB1.1,Ursus maritimus,29073\n")
    man = _sim().load_ground_truth_manifest(p)
    assert len(man.conflicts) == 1
    assert "AB1.1" in man.conflicts[0] and "9644" in man.conflicts[0] and "29073" in man.conflicts[0]
    assert "line 2" in man.conflicts[0] and "line 4" in man.conflicts[0]
    assert man.entries["AB1.1"][0] == "29073"      # historic behaviour (later row wins) kept, but no longer silent
    err = capsys.readouterr().err
    assert "WARNING" in err and "AB1.1" in err and "CONFLICTING" in err


def test_warning_is_printed_once_per_manifest_file(tmp_path, capsys):
    p = _manifest(tmp_path, "accession,taxid\nA1,1\nA1,2\n")
    _sim().load_ground_truth_manifest(p)
    _sim().load_ground_truth_manifest(p)
    assert capsys.readouterr().err.count("CONFLICTING") == 1


def test_identical_repeats_and_case_only_species_differences_are_not_conflicts(tmp_path, capsys):
    p = _manifest(tmp_path, "accession,taxid\nA1,5\nA1,5\n", "a.csv")
    q = _manifest(tmp_path, "accession,spp\nA1,Ursus arctos\nA1,ursus ARCTOS\n", "b.csv")
    assert _sim().load_ground_truth_manifest(p).conflicts == []
    assert _sim().load_ground_truth_manifest(q).conflicts == []
    assert "CONFLICTING" not in capsys.readouterr().err


def test_species_only_conflict_is_detected(tmp_path):
    p = _manifest(tmp_path, "accession,spp\nA1,Ursus arctos\nA1,Canis lupus\n")
    assert len(_sim().load_ground_truth_manifest(p).conflicts) == 1


def test_strict_preflight_errors_on_conflicting_rows_but_plain_preflight_only_warns(tmp_path):
    p = _manifest(tmp_path, "accession,spp,taxid\nA1,x,9644\nA1,y,29073\n")
    with pytest.raises(_sim().UnresolvedTruthError, match="more than once"):
        _sim().preflight_ground_truth(p, None, None, strict=True)
    assert _sim().preflight_ground_truth(p, None, None, strict=False) == {}   # unchanged: still resolves


def test_cli_preflight_stops_a_strict_run_before_any_compute(tmp_path, capsys):
    import fillet.cli as cli
    p = _manifest(tmp_path, "accession,spp,taxid\nA1,x,9644\nA1,y,29073\n")
    args = argparse.Namespace(simulation=True, sim_manifest=str(p), sim_nt_index=None, sim_strict=True,
                              nodes=None, names=None, taxonomy_tsv=None)
    with patch.object(cli, "_load_tax", return_value=None):
        assert cli._simulation_preflight(args) == 1
    assert "more than once" in capsys.readouterr().err


# ======================================================================= b. help text

def _record(oid):
    from fillet.wizard.state import WizardState
    return WizardState().catalogue.get(oid)


def test_manifest_help_says_accessions_and_tried_after_the_index():
    rec = _record("simulation-ground-truth-manifest")
    text = (rec.summary or "")
    assert "accession" in text.lower() and "instead of the NT" not in text
    assert "first" in text.lower() or "after" in text.lower()
    assert "read names to taxa" not in text


def test_resolution_fraction_help_counts_distinct_accessions():
    assert "accession" in (_record("simulation-min-resolution-fraction").summary or "").lower()


def test_strict_help_describes_the_scoring_time_behaviour_truthfully():
    text = _record("simulation-strict").risk or ""
    assert "exits with an error" in text and "still written" in text


def test_cli_help_for_strict_matches_the_catalogue():
    import io
    from contextlib import redirect_stdout
    from fillet.cli import build_parser
    buf = io.StringIO()
    with redirect_stdout(buf), pytest.raises(SystemExit):
        build_parser().parse_args(["classify", "--help"])
    flat = " ".join(buf.getvalue().split())
    assert "exits non-zero once every sample has finished" in flat
    assert "also for an accession listed twice" in flat


def test_conflicting_manifest_rows_are_warned_at_scoring_time_and_never_discard_finished_work(tmp_path, capsys):
    """Behaviour behind the manual's promise (conflicting duplicate rows are reported; finished work is never discarded): strict stops a
    run on such a manifest at PREFLIGHT (test_cli_preflight_stops_a_strict_run_before_any_compute); if scoring is reached anyway, the
    conflict is warned about and every table is still written."""
    from fillet.cli import _run_inline_simulation_scoring
    helper = TestStrictScoringNeverLosesOutputs()
    manifest = _manifest(tmp_path, "accession,spp,taxid\nNC_1.1,Homo sapiens,9606\nNC_2.1,Homo sapiens,9606\nNC_1.1,Genus G,10\n")
    args = argparse.Namespace(simulation=True, sim_nt_index=None, sim_manifest=str(manifest), sim_strict=True,
                              sim_min_resolution_fraction=0.5, prefix="S1")
    try:
        result = _run_inline_simulation_scoring(args, helper._assignments(), helper._taxonomy(), tmp_path)
    except SystemExit:                                          # pragma: no cover - the behaviour under test is "no SystemExit"
        pytest.fail("strict scoring must not abort before the outputs are written")
    assert result is not None
    for name in ("S1.simulation_reads.tsv", "S1.simulation_summary.tsv", "S1.simulation_reads_final.tsv"):
        assert (tmp_path / name).exists(), name
    err = capsys.readouterr().err
    assert "CONFLICTING" in err and "NC_1.1" in err


# ======================================================================= c. one home for the settings

SIM_IDS = ("simulation", "simulation-nt-index", "simulation-ground-truth-manifest", "simulation-metadata",
           "simulation-min-resolution-fraction")


def test_settings_search_routes_the_grading_options_to_the_samples_and_simulation_pages():
    """The catalogue page stays "compute" (it fixes the emitted command-line order, which is golden-tested);
    the search reports where the rows really are (Stage 1b: the NT index, the resolution fraction and strict are on the
    Simulation page)."""
    from fillet.wizard import settingsearch
    pages = ["samples", "simulation", "compute", "advanced"]
    hits = {h.id: h.page for q in ("simulation", "ground truth manifest", "resolution", "NT accession index", "strict")
            for h in settingsearch.search(q, "batch", pages=pages, limit=50)}
    for oid in ("simulation", "simulation-ground-truth-manifest", "simulation-metadata"):
        assert hits.get(oid) == "samples", (oid, hits.get(oid))
    for oid in ("simulation-nt-index", "simulation-min-resolution-fraction", "simulation-strict"):
        assert hits.get(oid) == "simulation", (oid, hits.get(oid))
    on_compute = {h.id for h in settingsearch.search("simulation", "batch", pages=["compute"], limit=50)}
    assert not (on_compute & set(SIM_IDS))                                          # nothing is claimed for Compute
    assert _record("simulation-strict").page == "advanced"                          # the catalogue page is unchanged


def test_compute_page_no_longer_offers_the_simulation_rows():
    """Behavioural (a built page, offscreen): see test_the_compute_page_has_no_simulation_section_for_a_simulated_run in
    test_gui_launch_wizard_simgrade.py for the widget-level check; here the module-level data it used to hold is gone."""
    import fillet.gui.launch_wizard.page_compute as pc
    assert not hasattr(pc, "SIMULATION_ROWS")


def test_profiles_and_drafts_carrying_the_simulation_keys_still_load_and_round_trip(tmp_path):
    from fillet.wizard import profile
    text = """\
[profile]
spec_version = "1.0"
name = "Sim"
workflow = "batch"

[inputs]
metadata = "/data/m.tsv"
simulation = true
simulation-nt-index = "/db/nt_accession_index.tsv.gz"
simulation-ground-truth-manifest = "/data/truth.csv"
simulation-metadata = "/data/sim_meta.tsv"
simulation-min-resolution-fraction = 0.8
simulation-strict = true
"""
    path = tmp_path / "p.fillet_run.toml"
    path.write_text(text, encoding="utf-8")
    state = profile.load_profile(str(path))
    for oid, want in (("simulation", True), ("simulation-nt-index", "/db/nt_accession_index.tsv.gz"),
                      ("simulation-ground-truth-manifest", "/data/truth.csv"),
                      ("simulation-metadata", "/data/sim_meta.tsv"),
                      ("simulation-min-resolution-fraction", 0.8), ("simulation-strict", True)):
        assert state.get_option(oid) == want, oid
    emitted = profile.to_profile_dict(state)
    assert emitted["inputs"]["simulation-strict"] is True
    assert emitted["inputs"]["simulation-ground-truth-manifest"] == "/data/truth.csv"
