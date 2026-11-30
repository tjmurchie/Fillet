"""w16 output-structure improvements: FINAL file naming/ALL-CAPS columns, resolver
fallback, FINAL read2tax/lineage, MetaMerge byte-compat, README/INDEX/RUN_INFO,
make-readme, and the new opt-in default flags."""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path

import pytest

from fillet.io import (
    FINAL_CLASSIFICATION_FIELDS, LEGACY_FINAL_CLASSIFICATION_FIELDS, final_classifications_path,
    final_row_get, write_final_classification_files,
)
from fillet.read_fate import final_classification_rows
from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxon, Taxonomy


def _tax() -> Taxonomy:
    taxa = {
        "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
        "561": Taxon(taxid="561", parent="1", rank="genus", name="Escherichia"),
        "562": Taxon(taxid="562", parent="561", rank="species", name="Escherichia coli"),
        "9606": Taxon(taxid="9606", parent="1", rank="species", name="Homo sapiens"),
    }
    return Taxonomy(taxa, root_taxid="1")


def _asg(rid: str, sid: str, taxid: str, name: str = "x", rank: str = "species") -> ReadAssignment:
    return ReadAssignment(
        read_id=rid, sample_id=sid, assigned_taxid=taxid, assigned_name=name, assigned_rank=rank,
        posterior=0.9, entropy=0.1, status="assigned" if taxid != "0" else "unassigned", reason="",
        n_hits_raw=1, n_hits_used=1, best_hit_taxid=taxid, best_hit_name=name,
        best_bitscore=80.0, best_pident=98.0, best_qcov=1.0,
    )


def _read(path: Path):
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.reader(fh, delimiter="\t"))


ASSIGNMENTS = [
    _asg("r1", "S1", "562", "Escherichia coli"),   # filtered -> rolls up to genus 561
    _asg("r2", "S1", "9606", "Homo sapiens"),      # survives
    _asg("r3", "S1", "0", "unassigned", "no rank"),  # unassigned: never listed
]
FLOG = {("S1", "562"): "min_direct_reads_for_output"}


# ── naming + ALL-CAPS columns ──────────────────────────────────────────────

def test_final_files_names_and_headers(tmp_path):
    rows = final_classification_rows(ASSIGNMENTS, FLOG, _tax())
    new, old = write_final_classification_files(tmp_path, "S1", rows)
    assert new.name == "S1.FINAL_read_classifications.tsv"
    assert old is not None and old.name == "S1.final_classifications.tsv"
    assert not old.is_symlink()
    nrows, orows = _read(new), _read(old)
    assert nrows[0] == FINAL_CLASSIFICATION_FIELDS
    assert nrows[0][5:8] == ["FINAL_TAXID", "FINAL_NAME", "FINAL_RANK"]
    assert orows[0] == LEGACY_FINAL_CLASSIFICATION_FIELDS  # scripts indexing row["final_taxid"] keep working
    assert nrows[1:] == orows[1:]                          # same data, same code path
    r1 = dict(zip(nrows[0], nrows[1]))
    assert (r1["FINAL_TAXID"], r1["FINAL_NAME"], r1["FINAL_RANK"]) == ("561", "Escherichia", "genus")
    assert r1["raw_assigned_taxid"] == "562" and r1["was_filtered"] == "True"
    assert r1["filter_reason"] == "min_direct_reads_for_output"


def test_no_legacy_copy_option(tmp_path):
    rows = final_classification_rows(ASSIGNMENTS, FLOG, _tax())
    _new, old = write_final_classification_files(tmp_path, "S1", rows, legacy_copy=False)
    assert old is None and not (tmp_path / "S1.final_classifications.tsv").exists()


def test_export_final_classifications_all_caps(tmp_path):
    # SQLite retroactive path shares the writer's naming via all_caps=True
    import sqlite3
    from fillet.read_fate import export_final_classifications
    db = tmp_path / "x.fillet"
    con = sqlite3.connect(db)
    con.execute("CREATE TABLE read_assignment(read_id, sample_id, assigned_taxid, assigned_name, assigned_rank, posterior, entropy)")
    con.execute("INSERT INTO read_assignment VALUES('r1','S1','562','Escherichia coli','species',0.9,0.1)")
    con.commit()
    con.close()
    out = tmp_path / "o.tsv"
    assert export_final_classifications(db, out, _tax(), all_caps=True) == 1
    assert _read(out)[0][5] == "FINAL_TAXID"
    out2 = tmp_path / "o2.tsv"
    export_final_classifications(db, out2, _tax())
    assert _read(out2)[0][5] == "final_taxid"


# ── resolver ───────────────────────────────────────────────────────────────

def test_resolver_prefers_new_then_falls_back_to_old(tmp_path):
    new = tmp_path / "S1.FINAL_read_classifications.tsv"
    old = tmp_path / "S1.final_classifications.tsv"
    assert final_classifications_path(tmp_path, "S1") == new       # neither: where it would be written
    old.write_text("x")
    assert final_classifications_path(tmp_path, "S1") == old       # legacy-only run
    new.write_text("x")
    assert final_classifications_path(tmp_path, "S1") == new       # both: new wins


def test_final_row_get_accepts_both_cases():
    assert final_row_get({"final_taxid": "5"}, "final_taxid") == "5"
    assert final_row_get({"FINAL_TAXID": "6"}, "final_taxid") == "6"
    assert final_row_get({}, "final_name", "z") == "z"


def test_ledger_reads_all_caps_final_file(tmp_path):
    """The ledger builder uses the resolver and tolerates the ALL-CAPS header."""
    from fillet.read_ledger import build_ledger
    a = tmp_path / "a.tsv"
    a.write_text(
        "read_id\tread_sequence\tassigned_taxid\tassigned_name\tassigned_rank\tstatus\treason\thit_filter_reason\n"
        "r1\tAAAA\t12\tGen sp\tspecies\tassigned\t\t\n", encoding="utf-8")
    f = tmp_path / "f.tsv"
    f.write_text("sample_id\ttaxid\tfilter_name\ns1\t12\tmin_composite_authenticity_hybrid\n", encoding="utf-8")
    fc = tmp_path / "S.FINAL_read_classifications.tsv"
    fc.write_text(
        "read_id\tsample_id\traw_assigned_taxid\traw_assigned_name\traw_assigned_rank\t"
        "FINAL_TAXID\tFINAL_NAME\tFINAL_RANK\twas_filtered\tfilter_reason\n"
        "r1\ts1\t12\tGen sp\tspecies\t11\tGen\tgenus\tTrue\tmin_composite_authenticity_hybrid\n", encoding="utf-8")
    rows = list(build_ledger("s1", assignments_tsv_path=a, filter_removals_path=f,
                             final_classifications_path=fc))
    assert rows[0].final_fate == "assigned_rolled_up" and rows[0].final_taxid == "11"


# ── FINAL read2tax / lineage ───────────────────────────────────────────────

def test_read2tax_and_lineage_use_final_rolled_up_calls(tmp_path):
    from fillet.report import _lineage_rows, _read2tax_rows, write_krona_like, write_read2tax
    tax = _tax()
    final = _read2tax_rows(ASSIGNMENTS, FLOG, tax)
    by_read = {r[0]: r for r in final}
    assert set(by_read) == {"r1", "r2"}                 # unassigned r3 stays out
    assert by_read["r1"][2:5] == ["561", "Escherichia", "genus"]   # rolled up, NOT raw 562
    assert by_read["r2"][2] == "9606"
    raw = {r[0]: r for r in _read2tax_rows(ASSIGNMENTS)}           # legacy call style = raw
    assert raw["r1"][2] == "562"
    lin = {r[2] for r in _lineage_rows(ASSIGNMENTS, tax, FLOG)}
    assert "root;Escherichia" in lin and "root;Escherichia;Escherichia coli" not in lin
    write_read2tax(tmp_path, ASSIGNMENTS, filter_removal_log=FLOG, taxonomy=tax)
    write_krona_like(tmp_path, ASSIGNMENTS, tax, filter_removal_log=FLOG)
    assert _read(tmp_path / "fillet_read2tax.tsv")[0] == [
        "read_id", "sample_id", "taxid", "scientific_name", "rank", "posterior", "status"]


def test_read_with_every_ancestor_filtered_is_left_out():
    from fillet.report import _read2tax_rows
    log = {("S1", "562"): "a", ("S1", "561"): "b", ("S1", "1"): "c"}
    assert _read2tax_rows([_asg("r1", "S1", "562")], log, _tax()) == []


def test_per_sample_names_and_combined_rebuild(tmp_path):
    from fillet.report import rebuild_combined_exports, write_sample_exports
    tax = _tax()
    for sid in ("S1", "S2"):
        asg = [_asg(f"{sid}r1", sid, "562"), _asg(f"{sid}r2", sid, "9606")]
        write_sample_exports(tmp_path / "Analyses" / sid, [sid], [], asg, tax, lock_dir=tmp_path,
                             filter_removal_log={(sid, "562"): "f"}, prefix=sid)
    rebuild_combined_exports(tmp_path)
    for sid in ("S1", "S2"):
        d = tmp_path / "Analyses" / sid
        assert (d / f"{sid}.read2tax.tsv").exists() and (d / f"{sid}.lineage_counts.tsv").exists()
        assert not (d / "fillet_read2tax.tsv").exists()
    combined = _read(tmp_path / "fillet_read2tax.tsv")
    assert combined[0][:3] == ["read_id", "sample_id", "taxid"]
    assert sorted((r[1], r[2]) for r in combined[1:]) == [
        ("S1", "561"), ("S1", "9606"), ("S2", "561"), ("S2", "9606")]


def test_rebuild_reads_legacy_per_sample_name(tmp_path):
    from fillet.report import _READ2TAX_FIELDS, rebuild_combined_exports
    d = tmp_path / "Analyses" / "S1"
    d.mkdir(parents=True)
    (d / "fillet_exports.samples").write_text("S1\n")
    (d / "fillet_read2tax.tsv").write_text(
        "\t".join(_READ2TAX_FIELDS) + "\nr1\tS1\t562\tEscherichia coli\tspecies\t0.9\tassigned\n")
    rebuild_combined_exports(tmp_path)
    assert len(_read(tmp_path / "fillet_read2tax.tsv")) == 2


# ── MetaMerge byte-compat (golden bytes produced by the pre-w16 writers) ───

GOLD_METAMERGE = (
    'sample_id\ttaxid\tname\trank\tdirect_hard_reads\tdirect_weighted_reads\tcumulative_hard_reads\tcumulative_weighted_reads\tmean_posterior\tconflicted_reads\tnegative_weighted_reads\tblank_fraction\tevidence_reads\tunique_references\tbest_reference_breadth\tmean_reference_breadth\tmax_stack_depth\ttop_locus_fraction\tflags\n'
    'S1\t562\tEscherichia coli\tspecies\t5\t0.0\t7\t0.0\t0.0\t0\t0.0\t0.0\t0\t0\t0.0\t0.0\t0\t0.0\t\n'
    'S1\t561\tEscherichia\tgenus\t0\t0.0\t9\t0.0\t0.0\t0\t0.0\t0.0\t0\t0\t0.0\t0.0\t0\t0.0\t\n'
    'S2\t562\tEscherichia coli\tspecies\t0\t0.0\t3\t0.0\t0.0\t0\t0.0\t0.0\t0\t0\t0.0\t0.0\t0\t0.0\t\n'
)
GOLD_MEGAN = 'tax_id\ttax_name\ttax_rank\tS1\tS2\n561\tEscherichia\tgenus\t9\t0\n562\tEscherichia coli\tspecies\t7\t3\n'
GOLD_HOLI = (
    'sample,tax_id,tax_name,tax_rank,tax_path,N_reads,N_alignments,damage,significance,rho_Ac,MAP_valid\n'
    # W23: significance / rho_Ac are empty (not measurable / not computed) and MAP_valid = gated peak
    # non-zero (these summaries carry no terminal counts or peak), not the old constant 0.0 / (damage > 0).
    'S1,562,Escherichia coli,species,root;Escherichia;Escherichia coli,7,0,0.25,,,False\n'
    'S1,561,Escherichia,genus,root;Escherichia,9,0,0.0,,,False\n'
    'S2,562,Escherichia coli,species,root;Escherichia;Escherichia coli,3,0,0.0,,,False\n'
)


def _sums():
    return [
        TaxonSummary(taxid="562", name="Escherichia coli", rank="species", sample_id="S1",
                     cumulative_hard_reads=7, direct_hard_reads=5, mean_damage_score=0.25),
        TaxonSummary(taxid="561", name="Escherichia", rank="genus", sample_id="S1", cumulative_hard_reads=9),
        TaxonSummary(taxid="562", name="Escherichia coli", rank="species", sample_id="S2", cumulative_hard_reads=3),
    ]


def test_metamerge_tables_byte_identical_to_pre_w16(tmp_path):
    from fillet.report import write_holi_compat, write_megan_wide, write_metamerge_tables
    write_metamerge_tables(tmp_path, _sums())
    write_megan_wide(tmp_path, _sums())
    write_holi_compat(tmp_path, _sums(), taxonomy=_tax())
    assert (tmp_path / "fillet_metamerge_input.tsv").read_text() == GOLD_METAMERGE
    assert (tmp_path / "fillet_megan_counts.tsv").read_text() == GOLD_MEGAN
    assert (tmp_path / "fillet_damage.csv").read_text() == GOLD_HOLI


def test_pipeline_style_combined_metamerge_files_byte_identical(tmp_path):
    from fillet.report import rebuild_combined_exports, write_sample_exports
    tax, sums = _tax(), _sums()
    for sid in ("S1", "S2"):
        write_sample_exports(tmp_path / "Analyses" / sid, [sid], [s for s in sums if s.sample_id == sid], [],
                             tax, lock_dir=tmp_path, prefix=sid)
    rebuild_combined_exports(tmp_path)
    assert (tmp_path / "fillet_metamerge_input.tsv").read_text() == GOLD_METAMERGE
    assert (tmp_path / "fillet_megan_counts.tsv").read_text() == GOLD_MEGAN
    assert (tmp_path / "fillet_damage.csv").read_text() == GOLD_HOLI


# ── README / INDEX / RUN_INFO ──────────────────────────────────────────────

def _classify_only_run(root: Path, sid: str = "L1") -> Path:
    """Folder shaped like the T1 rerun library dirs: Analyses/<sid>/ only,
    no Libraries/, no batch files, no README (classify_one.py never wrote one)."""
    ana = root / "Analyses" / sid
    ana.mkdir(parents=True)
    (ana / f"{sid}.taxon_summary.tsv").write_text(
        "taxid\tname\trank\tsample_id\tcumulative_hard_reads\tauthenticity_tier\n"
        f"1\troot\tno rank\t{sid}\t50\t4\n9606\tHomo sapiens\tspecies\t{sid}\t40\t2\n562\tE. coli\tspecies\t{sid}\t10\t3\n")
    (ana / f"{sid}.final_classifications.tsv").write_text(
        "read_id\tsample_id\traw_assigned_taxid\traw_assigned_name\traw_assigned_rank\tfinal_taxid\tfinal_name\t"
        "final_rank\twas_filtered\tfilter_reason\tposterior\tentropy\tdamage_score\n"
        f"r1\t{sid}\t562\tE. coli\tspecies\t561\tEscherichia\tgenus\tTrue\tf\t0.9\t0.1\t0.0\n")
    (ana / f"{sid}.read_assignments.tsv").write_text("read_id\n")
    (ana / f"{sid}.viewer.html").write_text("<html/>")
    (ana / f"{sid}_damage_plots.pdf").write_bytes(b"%PDF")
    (ana / f"{sid}_damage_plots_page01.png").write_bytes(b"\x89PNG")
    (ana / "fillet_exports.samples").write_text(f"{sid}\n")
    return root


def test_write_run_readme_start_then_finish(tmp_path):
    from fillet import runinfo
    from fillet.authenticity_spokes import RELIC_FULLNAME
    run = _classify_only_run(tmp_path / "run")
    runinfo.write_run_readme(run, argv=["fillet", "classify", "-o", "x"], status="running", per_sample=False)
    info = json.loads((run / "00_RUN_INFO.json").read_text())
    assert info["status"] == "running" and info["layout_version"] == 2
    assert "RUNNING" in (run / "00_README.txt").read_text()
    assert not (run / "Analyses" / "L1" / "L1.README.txt").exists()
    runinfo.write_run_readme(run, argv=["fillet", "classify", "-o", "x"], status="finished")
    info = json.loads((run / "00_RUN_INFO.json").read_text())
    assert info["status"] == "finished"
    assert info["fillet"]["version"] and "commit" in info["fillet"]
    assert info["command"]["argv"][:2] == ["fillet", "classify"]
    assert info["alignment"]["aligner"] == "LAST" and "databases" in info and "settings" in info
    assert info["libraries"][0]["sample"] == "L1" and info["libraries"][0]["n_taxa"] == 2
    readme = (run / "00_README.txt").read_text()
    assert "FINISHED" in readme and RELIC_FULLNAME in readme
    assert len(readme.splitlines()) <= 60                          # one screen-ish
    assert (run / "COMMAND.txt").read_text().startswith("fillet classify")
    sr = (run / "Analyses" / "L1" / "L1.README.txt").read_text()
    assert "FINAL_TAXID" in sr and "L1_damage_plots.pdf" in sr and RELIC_FULLNAME in sr


def test_index_lists_key_files_with_sizes(tmp_path):
    from fillet import runinfo
    run = _classify_only_run(tmp_path / "run")
    runinfo.write_run_readme(run, argv=["fillet"], status="finished")
    rows = _read(run / "00_INDEX.tsv")
    assert rows[0] == ["sample", "kind", "relative_path", "size_bytes", "size", "description"]
    kinds = {r[1]: r for r in rows[1:]}
    assert "legacy_final_classifications" in kinds and "raw_read_assignments" in kinds
    assert kinds["damage_plots_pdf"][3] == "4"
    assert "damage_plot_png" not in kinds                      # PNG pages not indexed
    assert kinds["taxon_summary"][2] == "Analyses/L1/L1.taxon_summary.tsv"


def test_verify_checks_final_file_and_taxon_summary(tmp_path):
    from fillet import runinfo
    run = _classify_only_run(tmp_path / "run")
    ok, bad, n = runinfo.verify_run(run)
    assert not ok and n == 1 and any("Libraries/L1.fillet" in b for b in bad)
    (run / "Libraries").mkdir()
    (run / "Libraries" / "L1.fillet").write_bytes(b"x")
    ok, bad, _ = runinfo.verify_run(run)
    assert ok and bad == []
    assert "VERIFY_BATCH PASSED (1 libraries)" in runinfo.write_verify(run).read_text()


def test_make_readme_command_on_classify_only_run(tmp_path, capsys):
    from fillet.cli import main
    run = _classify_only_run(tmp_path / "run")
    assert main(["make-readme", str(run), "--migrate-final-names"]) == 0
    assert (run / "00_README.txt").exists() and (run / "00_INDEX.tsv").exists()
    assert (run / "00_RUN_INFO.json").exists() and (run / "Analyses" / "L1" / "L1.README.txt").exists()
    new = run / "Analyses" / "L1" / "L1.FINAL_read_classifications.tsv"
    assert _read(new)[0][5:8] == ["FINAL_TAXID", "FINAL_NAME", "FINAL_RANK"]
    assert (run / "Analyses" / "L1" / "L1.final_classifications.tsv").exists()   # old kept
    assert "Wrote:" in capsys.readouterr().out
    assert main(["make-readme", str(tmp_path / "nope")]) == 1


# ── defaults ───────────────────────────────────────────────────────────────

def test_default_flags_off_and_opt_in(monkeypatch):
    from fillet.cli import build_parser
    monkeypatch.delenv("FILLET_DAMAGE_PLOT_PAGES", raising=False)
    monkeypatch.delenv("FILLET_VIEWER_JSON", raising=False)
    monkeypatch.delenv("FILLET_BENCHMARK_SUBFOLDER", raising=False)
    p = build_parser()
    base = ["classify", "--input", "x.maf", "--sample-id", "S", "--nodes", "n", "--names", "m", "--outdir", "o"]
    a = p.parse_args(base)
    assert a.damage_plot_pages is False and a.viewer_json is False and a.benchmark_subfolder is False
    assert a.no_legacy_final_classifications is False
    assert "FILLET_DAMAGE_PLOT_PAGES" not in os.environ
    b = p.parse_args(base + ["--damage-plot-pages", "--viewer-json"])
    assert b.damage_plot_pages is True and b.viewer_json is True
    assert os.environ["FILLET_DAMAGE_PLOT_PAGES"] == "1" and os.environ["FILLET_VIEWER_JSON"] == "1"
    monkeypatch.delenv("FILLET_DAMAGE_PLOT_PAGES")
    monkeypatch.delenv("FILLET_VIEWER_JSON")


def test_classify_default_has_no_viewer_json_but_new_final_file(tmp_path, monkeypatch):
    from test_merge_stage_e2e import SEQ, _write_taxdump
    from test_export_layout_e2e import _inputs
    from fillet.cli import main
    for k in ("FILLET_DAMAGE_PLOT_PAGES", "FILLET_VIEWER_JSON"):
        monkeypatch.delenv(k, raising=False)
    nodes = _write_taxdump(tmp_path)
    maf, _ = _inputs(tmp_path / "inputs", "S1", ["a1", "a2"])
    out = tmp_path / "o"
    assert main(["classify", "--input", str(maf), "--sample-id", "S1", "--nodes", nodes,
                 "--names", str(Path(nodes).parent / "names.dmp"), "--outdir", str(out), "--prefix", "S1"]) == 0
    assert (out / "S1.viewer.html").exists() and not (out / "S1.viewer.json").exists()
    assert (out / "S1.FINAL_read_classifications.tsv").exists()
    assert not list(out.glob("*_damage_plots_page*.png"))
    out2 = tmp_path / "o2"
    assert main(["classify", "--input", str(maf), "--sample-id", "S1", "--nodes", nodes,
                 "--names", str(Path(nodes).parent / "names.dmp"), "--outdir", str(out2), "--prefix", "S1",
                 "--viewer-json", "--no-legacy-final-classifications"]) == 0
    monkeypatch.delenv("FILLET_VIEWER_JSON", raising=False)
    assert (out2 / "S1.viewer.json").exists()
    assert not (out2 / "S1.final_classifications.tsv").exists()
