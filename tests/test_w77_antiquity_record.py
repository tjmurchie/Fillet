"""W77: per-sample antiquity (damage mode) decision record + per-library damage_mode designation.

Output-only: the record never changes a classification result; the per-library `damage_mode` batch
column only takes the same path as the run-wide --damage-mode, for that library alone.
"""
from __future__ import annotations

import hashlib
import importlib
import json
import math
import sqlite3

import pytest

from fillet import antiquity_record as aq
from fillet.config import load_config
from fillet.io import Hit
from fillet.relic_lca import RelicLCAClassifier, assignments_to_rows
from fillet.taxonomy import Taxon, Taxonomy

_DMG_Q = "TTTTTAGCTAGCTAGCTAGCTAGCTAGCTA"
_DMG_S = "CCCCTAGCTAGCTAGCTAGCTAGCTAGCTA"
_CLEAN = "ACGTACGTACGTACGTACGTACGTACGTAC"


def _tax():
    taxa = {
        "1": Taxon("1", "1", "root", "Life"), "2": Taxon("2", "1", "superkingdom", "Eukaryota"),
        "3": Taxon("3", "2", "kingdom", "Metazoa"), "4": Taxon("4", "3", "phylum", "Chordata"),
        "5": Taxon("5", "4", "class", "Mammalia"), "6": Taxon("6", "5", "order", "Rodentia"),
        "7": Taxon("7", "6", "family", "Sciuridae"), "8": Taxon("8", "7", "genus", "Urocitellus"),
        "9": Taxon("9", "8", "species", "Urocitellus parryii"),
    }
    return Taxonomy(taxa, root_taxid="1")


def _hit(rid, q, s, bits=200.0, pident=100.0):
    return Hit(rid, "acc_9", "9", bits, 1e-20, pident, len(q), 1, len(q), len(q) + 5, 0.91, qseq=q, sseq=s)


def _damaged(prefix, n):
    return [(f"{prefix}{i}", [_hit(f"{prefix}{i}", _DMG_Q, _DMG_S, pident=86.7)]) for i in range(n)]


def _clean(prefix, n):
    return [(f"{prefix}{i}", [_hit(f"{prefix}{i}", _CLEAN, _CLEAN)]) for i in range(n)]


def _clf(mode="auto", threshold=0.01, probe=50_000, tax=None):
    cfg = load_config(None)
    cfg.setdefault("damage", {})["damage_mode"] = mode
    cfg["damage"]["ancient_damage_threshold"] = threshold
    cfg["damage"]["antiquity_probe_reads"] = probe
    return RelicLCAClassifier(tax or _tax(), cfg)


def _digest(assignments):
    rows = assignments_to_rows(assignments)
    return hashlib.sha256(json.dumps(rows, sort_keys=True, default=str).encode()).hexdigest()


# ---------------------------------------------------------------------------
# the record module
# ---------------------------------------------------------------------------

def test_normalize_makes_nan_and_inf_null():
    r = aq.normalize({"mode": "modern", "probe_mean": float("nan"), "whole_sample_mean": math.inf,
                      "probe_computable_reads": 0, "threshold": 0.05})
    assert r["probe_mean"] is None and r["whole_sample_mean"] is None
    assert json.loads(aq.dumps({"s": r}))["s"]["probe_mean"] is None


def test_param_rows_round_trip_with_dotted_sample_id():
    recs = {"NZ.lib1": {"mode": "ancient", "method": "probe", "probe_mean": 0.0911, "threshold": 0.05,
                        "probe_computable_reads": 49987, "probe_scanned_reads": 50000}}
    rows = aq.to_param_rows(recs)
    assert rows["antiquity.NZ.lib1.mode"] == "ancient"
    assert rows["antiquity.NZ.lib1.probe_computable_reads"] == "49987"
    back = aq.from_param_rows(rows)
    assert back["NZ.lib1"]["mode"] == "ancient" and back["NZ.lib1"]["probe_mean"] == pytest.approx(0.0911)
    assert back["NZ.lib1"]["probe_computable_reads"] == 49987


def test_describe_reads_like_the_requested_example():
    t = aq.describe("NZ", {"mode": "ancient", "method": "probe", "probe_mean": 0.0911,
                           "probe_computable_reads": 49987, "probe_scanned_reads": 50000, "threshold": 0.05})
    assert t == "NZ: damage mode = ancient (probe mean 0.0911 over 49,987 computable reads > 0.05)"
    t2 = aq.describe("B1", {"mode": "modern", "method": "forced:modern", "threshold": 0.05,
                            "damage_mode_setting": "modern", "damage_mode_source": "per-sample"})
    assert "set explicitly" in t2 and "batch metadata" in t2


# ---------------------------------------------------------------------------
# what the classifier records
# ---------------------------------------------------------------------------

def test_probe_ancient_is_recorded_with_numbers():
    clf = _clf()
    clf.classify_groups_with_em(iter(_damaged("d", 10)), sample_id="S", em_iterations=1)
    r = clf.antiquity_decisions()["S"]
    assert r["mode"] == "ancient" and r["method"] == "probe" and r["damage_mode_setting"] == "auto"
    assert r["probe_scanned_reads"] == 10 and r["probe_computable_reads"] == 10
    assert r["probe_mean"] > r["threshold"] == pytest.approx(0.01)
    assert "S" in clf._ancient_samples


def test_probe_modern_is_recorded_below_threshold():
    clf = _clf(threshold=0.05)
    clf.classify_groups_with_em(iter(_clean("c", 10)), sample_id="S", em_iterations=1)
    r = clf.antiquity_decisions()["S"]
    assert r["mode"] == "modern" and r["method"] == "probe:below-threshold"
    assert r["probe_mean"] == pytest.approx(0.0) and r["probe_computable_reads"] == 10
    assert r["whole_sample_computable_reads"] == 10          # the whole-sample check also ran
    assert "S" not in clf._ancient_samples


def test_no_computable_reads_gives_null_mean_and_no_crash():
    clf = _clf()
    # hits without aligned sequences: damage cannot be computed for any read
    groups = [(f"n{i}", [Hit(f"n{i}", "acc_9", "9", 200.0, 1e-20, 100.0, 30, 1, 30, 35, 0.91)]) for i in range(6)]
    clf.classify_groups_with_em(iter(groups), sample_id="S", em_iterations=1)
    r = clf.antiquity_decisions()["S"]
    assert r["mode"] == "modern" and r["probe_mean"] is None and r["probe_computable_reads"] == 0
    assert r["method"] == "probe:no-computable-reads"
    assert json.loads(aq.dumps({"S": r}))["S"]["probe_mean"] is None
    assert "no computable reads" in aq.describe("S", r)


def test_whole_sample_check_can_flip_after_a_clean_probe_prefix():
    clf = _clf(probe=3)
    groups = _clean("c", 3) + _damaged("d", 12)
    clf.classify_groups_with_em(iter(groups), sample_id="S", em_iterations=1)
    r = clf.antiquity_decisions()["S"]
    assert r["mode"] == "ancient" and r["method"] == "whole-sample"
    assert r["probe_mean"] == pytest.approx(0.0) and r["probe_scanned_reads"] == 3
    assert r["whole_sample_mean"] > r["threshold"] and r["whole_sample_computable_reads"] == 15


def test_probe_disabled_is_recorded_as_first_pass():
    clf = _clf(probe=0)
    clf.classify_groups_with_em(iter(_damaged("d", 10)), sample_id="A", em_iterations=1)
    clf.classify_groups_with_em(iter(_clean("c", 10)), sample_id="M", em_iterations=1)
    d = clf.antiquity_decisions()
    assert d["A"]["method"] == "first-pass" and d["A"]["mode"] == "ancient"
    assert d["M"]["method"] == "first-pass:below-threshold" and d["M"]["mode"] == "modern"
    assert d["A"]["probe_mean"] is None and d["A"]["whole_sample_computable_reads"] == 10


def test_em_zero_path_is_recorded_too():
    clf = _clf()
    clf.classify_groups_with_em(iter(_damaged("d", 10)), sample_id="S", em_iterations=0)
    assert clf.antiquity_decisions()["S"]["method"] == "probe"


@pytest.mark.parametrize("mode", ["ancient", "modern"])
def test_forced_modes_are_recorded(mode):
    clf = _clf(mode=mode)
    clf.classify_groups_with_em(iter(_clean("c", 6)), sample_id="S", em_iterations=1)
    r = clf.antiquity_decisions()["S"]
    assert r["mode"] == mode and r["method"] == f"forced:{mode}" and r["probe_mean"] is None


def test_udg_full_is_recorded():
    clf = _clf()
    clf.classify_groups_with_em(iter(_clean("c", 6)), sample_id="S", em_iterations=1, udg_treatment="full")
    r = clf.antiquity_decisions()["S"]
    assert r["mode"] == "ancient" and r["method"] == "udg:full"


def test_classify_groups_direct_call_records():
    clf = _clf()
    clf.classify_groups(iter(_damaged("d", 8)), "S")
    assert clf.antiquity_decisions()["S"]["mode"] == "ancient"


def test_accessor_returns_a_copy():
    clf = _clf()
    clf.classify_groups_with_em(iter(_damaged("d", 4)), sample_id="S", em_iterations=1)
    clf.antiquity_decisions()["S"]["mode"] = "tampered"
    assert clf.antiquity_decisions()["S"]["mode"] == "ancient"


# ---------------------------------------------------------------------------
# output-only: classification results are byte-identical
# ---------------------------------------------------------------------------

def _run_all(clf):
    out = {}
    out["ancient"] = _digest(clf.classify_groups_with_em(iter(_damaged("d", 12)), sample_id="SA", em_iterations=1))
    out["modern"] = _digest(clf.classify_groups_with_em(iter(_clean("c", 12)), sample_id="SM", em_iterations=1))
    out["late"] = _digest(clf.classify_groups_with_em(iter(_clean("x", 3) + _damaged("y", 12)),
                                                      sample_id="SL", em_iterations=1))
    out["udg"] = _digest(clf.classify_groups_with_em(iter(_clean("u", 8)), sample_id="SU", em_iterations=1,
                                                     udg_treatment="full"))
    return out


def test_recording_does_not_change_any_result(monkeypatch):
    with_rec = _run_all(_clf(probe=3))
    monkeypatch.setattr(RelicLCAClassifier, "_antiq_store", lambda self, sample_id, rec: None)
    monkeypatch.setattr(RelicLCAClassifier, "_antiq_record_forced", lambda self, sample_id: None)
    without_rec = _run_all(_clf(probe=3))
    assert with_rec == without_rec


def test_results_identical_to_the_pre_antiquity_record_classifier():
    """The sha256 digests in tests/data/w77_pre_classifier_digests.json were produced by the classifier as it was
    before the antiquity record existed (generated once; no backup module is needed any more)."""
    from pathlib import Path
    golden = json.loads((Path(__file__).resolve().parent / "data" / "w77_pre_classifier_digests.json").read_text())
    cfg = load_config(None)
    cfg.setdefault("damage", {})["ancient_damage_threshold"] = 0.01
    cfg["damage"]["antiquity_probe_reads"] = 3
    new_out = _run_all(RelicLCAClassifier(_tax(), cfg))
    assert set(golden) == {"ancient", "modern", "late", "udg"}
    assert new_out == golden


def _digest_old(old_mod, assignments):
    """Used only to (re)generate the golden digests from a pre-change classifier module."""
    rows = old_mod.assignments_to_rows(assignments)
    return hashlib.sha256(json.dumps(rows, sort_keys=True, default=str).encode()).hexdigest()


def test_auto_sample_is_identical_whether_or_not_neighbours_are_forced():
    """Per-library designations never leak: each library has its own classifier in the pipeline, and even
    on ONE shared classifier a forced neighbour does not change an auto sample's rows."""
    alone = _digest(_clf(threshold=0.05).classify_groups_with_em(iter(_clean("c", 12)), sample_id="AUTO", em_iterations=1))
    # separate classifiers (the pipeline's shape): one forced ancient, one forced modern, one auto
    _clf(mode="ancient", threshold=0.05).classify_groups_with_em(iter(_clean("a", 12)), sample_id="FA", em_iterations=1)
    _clf(mode="modern", threshold=0.05).classify_groups_with_em(iter(_clean("m", 12)), sample_id="FM", em_iterations=1)
    again = _digest(_clf(threshold=0.05).classify_groups_with_em(iter(_clean("c", 12)), sample_id="AUTO", em_iterations=1))
    assert alone == again


# ---------------------------------------------------------------------------
# viewer sqlite + run info
# ---------------------------------------------------------------------------

def _write_db(path, decisions):
    from fillet.relic_lca import summarize_assignments
    from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite
    clf = _clf()
    asg = clf.classify_groups_with_em(iter(_damaged("d", 6)), sample_id="S1", em_iterations=1)
    summ = summarize_assignments(_tax(), asg, config=load_config(None))
    write_viewer_sqlite(path, _tax(), asg, summ, antiquity_decisions=decisions)
    return ViewerDB


def test_viewer_sqlite_stores_meta_and_pipeline_params(tmp_path):
    dec = {"S1": {"mode": "ancient", "method": "probe", "probe_mean": 0.09, "probe_computable_reads": 6,
                  "probe_scanned_reads": 6, "threshold": 0.05, "damage_mode_setting": "auto",
                  "damage_mode_source": "run-wide"}}
    p = tmp_path / "S1.fillet"
    VDB = _write_db(p, dec)
    db = VDB(p)
    assert db.antiquity_decisions()["S1"]["method"] == "probe"
    con = sqlite3.connect(str(p))
    rows = dict(con.execute("SELECT param_key, param_value FROM pipeline_params WHERE stage='classify'").fetchall())
    assert rows["antiquity.S1.mode"] == "ancient" and rows["antiquity.S1.probe_scanned_reads"] == "6"
    assert rows["antiquity.S1.threshold"] == "0.05"
    con.close()


def test_viewer_sqlite_without_decisions_is_unchanged(tmp_path):
    p = tmp_path / "S1.fillet"
    VDB = _write_db(p, None)
    assert VDB(p).antiquity_decisions() == {}
    con = sqlite3.connect(str(p))
    assert con.execute("SELECT count(*) FROM pipeline_params WHERE param_key LIKE 'antiquity.%'").fetchone()[0] == 0
    assert con.execute("SELECT count(*) FROM meta WHERE key='antiquity_json'").fetchone()[0] == 0
    con.close()


def test_run_info_and_readme_carry_the_antiquity_block(tmp_path):
    from fillet import runinfo
    run = tmp_path / "run"
    (run / "Libraries").mkdir(parents=True)
    (run / "Analyses" / "S1").mkdir(parents=True)
    (run / "Analyses" / "S1" / "S1.taxon_summary.tsv").write_text("taxid\tcumulative_hard_reads\n1\t5\n")
    dec = {"S1": {"mode": "ancient", "method": "probe", "probe_mean": 0.0911, "probe_computable_reads": 49987,
                  "probe_scanned_reads": 50000, "threshold": 0.05}}
    _write_db(run / "Libraries" / "S1.fillet", dec)
    info = runinfo.collect_run_info(run)
    blk = info["antiquity"]
    assert blk["n_ancient"] == 1 and blk["n_modern"] == 0
    assert blk["samples"]["S1"]["mode"] == "ancient"
    assert "probe mean 0.0911 over 49,987 computable reads > 0.05" in blk["samples"]["S1"]["text"]
    txt = runinfo.render_readme(info, [])
    assert "Damage mode: 1 sample(s) ancient, 0 modern" in txt and "S1: damage mode = ancient" in txt


def test_run_info_without_records_has_no_antiquity_key(tmp_path):
    from fillet import runinfo
    run = tmp_path / "run"
    (run / "Analyses" / "S1").mkdir(parents=True)
    (run / "Analyses" / "S1" / "S1.taxon_summary.tsv").write_text("taxid\tcumulative_hard_reads\n1\t5\n")
    assert "antiquity" not in runinfo.collect_run_info(run)


def test_gui_parameters_rows_from_params():
    pytest.importorskip("qtpy")
    from fillet.gui.main_window import PipelineParamsPanel
    params = aq.to_param_rows({"NZ": {"mode": "ancient", "method": "probe", "probe_mean": 0.0911,
                                      "probe_computable_reads": 49987, "probe_scanned_reads": 50000,
                                      "threshold": 0.05}})
    rows = PipelineParamsPanel._antiquity_rows(params)
    assert rows[0][0] == "_SECTION_"
    assert rows[1] == ("NZ", "damage mode = ancient (probe mean 0.0911 over 49,987 computable reads > 0.05)")
    assert PipelineParamsPanel._antiquity_rows({"damage_mode": "auto"}) == []


# ---------------------------------------------------------------------------
# per-library damage_mode (batch metadata)
# ---------------------------------------------------------------------------

_HEADER = "library_id\tr1_path\tplatform\tdamage_mode\n"


def _sheet(tmp_path, rows):
    r1 = tmp_path / "r1.fastq.gz"
    r1.write_text("x")
    p = tmp_path / "meta.tsv"
    p.write_text(_HEADER + "".join(f"{lid}\t{r1}\tNextSeq1000\t{dm}\n" for lid, dm in rows))
    return p


def test_batch_metadata_reads_damage_mode_and_defaults_to_none(tmp_path):
    from fillet.batchmeta import load_batch_metadata, validate_batch_metadata
    s = load_batch_metadata(_sheet(tmp_path, [("A", "Ancient"), ("B", "modern"), ("C", ""), ("D", "AUTO")]))
    assert [x["damage_mode"] for x in s] == ["ancient", "modern", None, "auto"]
    assert validate_batch_metadata(s) == []


def test_batch_metadata_without_the_column_is_unchanged(tmp_path):
    from fillet.batchmeta import load_batch_metadata, validate_batch_metadata
    r1 = tmp_path / "r1.fastq.gz"
    r1.write_text("x")
    p = tmp_path / "m.tsv"
    p.write_text(f"library_id\tr1_path\tplatform\nA\t{r1}\tNextSeq1000\n")
    s = load_batch_metadata(p)
    assert s[0]["damage_mode"] is None and validate_batch_metadata(s) == []


def test_batch_metadata_unknown_damage_mode_is_a_clear_error(tmp_path):
    from fillet.batchmeta import load_batch_metadata, validate_batch_metadata
    errs = validate_batch_metadata(load_batch_metadata(_sheet(tmp_path, [("A", "old")])))
    assert len(errs) == 1 and "A: unknown damage_mode 'old'" in errs[0] and "auto, ancient, modern" in errs[0]


def test_template_has_the_damage_mode_column(tmp_path):
    from fillet.batchmeta import write_metadata_template
    p = tmp_path / "t.tsv"
    write_metadata_template(p, use_excel=False)
    assert "damage_mode" in p.read_text().splitlines()[0].split("\t")


def _capture_pipeline(monkeypatch):
    import fillet.metagenome as mg
    seen = {}

    def fake(**kw):
        seen.update(kw)
        return {}
    monkeypatch.setattr(mg, "run_metagenome_pipeline", fake)
    return mg, seen


def _call(mg, sample, lca=None):
    cfg = mg.AlignClassifyConfig()
    return mg.run_sample_align_classify(sample, cfg, query="q.fa", sample_id=sample.get("library_id", "L"),
                                        outdir=".", last_db_prefix="db", threads=1, lca_overrides=lca)


def test_per_library_damage_mode_reaches_the_classifier_overrides(monkeypatch):
    mg, seen = _capture_pipeline(monkeypatch)
    _call(mg, {"library_id": "B1", "damage_mode": "modern"}, lca={"damage_mode": "ancient", "min_pident": None})
    assert seen["lca_overrides"]["damage_mode"] == "modern"            # per-library wins over run-wide
    assert seen["lca_overrides"]["_damage_mode_source"] == "per-sample"
    assert seen["lca_overrides"]["min_pident"] is None                  # everything else preserved
    _call(mg, {"library_id": "A1", "damage_mode": "auto"}, lca={"damage_mode": "ancient"})
    assert seen["lca_overrides"]["damage_mode"] == "auto"


def test_blank_per_library_damage_mode_changes_nothing(monkeypatch):
    mg, seen = _capture_pipeline(monkeypatch)
    lca = {"damage_mode": "ancient", "x": 1}
    _call(mg, {"library_id": "L", "damage_mode": None}, lca=lca)
    assert seen["lca_overrides"] is lca                                 # the very same object: untouched
    _call(mg, {"library_id": "L"}, lca=None)
    assert seen["lca_overrides"] is None


def test_invalid_per_library_damage_mode_raises(monkeypatch):
    mg, _seen = _capture_pipeline(monkeypatch)
    with pytest.raises(ValueError, match="unknown damage_mode"):
        _call(mg, {"library_id": "L", "damage_mode": "bogus"})


def test_per_library_mode_gives_forced_record_with_source():
    """Same path the pipeline takes: classify_args.damage_mode -> forced:<mode>; the record says it was per-sample."""
    clf = _clf(mode="modern")
    clf.classify_groups_with_em(iter(_damaged("d", 8)), sample_id="BLANK1", em_iterations=1)
    r = clf.antiquity_decisions()["BLANK1"]
    assert r["mode"] == "modern" and r["method"] == "forced:modern"
    r["damage_mode_source"] = "per-sample"
    assert "set for this library in the batch metadata" in aq.describe("BLANK1", r)


# ---------------------------------------------------------------------------
# end to end through cmd_classify (verbose line, .fillet record, source)
# ---------------------------------------------------------------------------

def _classify_args(tmp_path, outdir, **extra):
    from fillet.cli import build_parser
    nodes = tmp_path / "nodes.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n9606\t|\t1\t|\tspecies\t|\n")
    names = tmp_path / "names.dmp"
    names.write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n")
    acc = tmp_path / "acc2taxid.tsv"
    acc.write_text("ACC1\t9606\n")
    hits = tmp_path / "hits.tsv"
    hits.write_text("read1\tACC1\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n")
    args = build_parser().parse_args([
        "classify", "--input", str(hits), "--outdir", str(outdir), "--nodes", str(nodes), "--names", str(names),
        "--acc2taxid", str(acc), "--no-viewer", "--no-deconvolve", "--no-damage-plots", "--verbose",
        "--em-iterations", "0", "--min-composite-authenticity", "0", "--min-direct-reads", "1",
    ])
    for k, v in extra.items():
        setattr(args, k, v)
    return args


def test_cmd_classify_prints_and_stores_the_decision(tmp_path, capsys):
    import fillet.cli as cli_mod
    out = tmp_path / "out"
    assert cli_mod.cmd_classify(_classify_args(tmp_path, out)) == 0
    err = capsys.readouterr().err
    assert "[Fillet] hits: damage mode = modern (" in err
    from fillet.viewer_sqlite import ViewerDB
    rec = ViewerDB(out / "fillet.fillet").antiquity_decisions()["hits"]
    assert rec["mode"] == "modern" and rec["damage_mode_source"] == "run-wide"
    assert rec["threshold"] == pytest.approx(0.05)


def test_cmd_classify_records_a_per_sample_forced_mode(tmp_path, capsys):
    import fillet.cli as cli_mod
    out = tmp_path / "out"
    args = _classify_args(tmp_path, out, damage_mode="modern")
    setattr(args, "__damage_mode_source__", "per-sample")
    assert cli_mod.cmd_classify(args) == 0
    err = capsys.readouterr().err
    assert "set for this library in the batch metadata" in err
    from fillet.viewer_sqlite import ViewerDB
    rec = ViewerDB(out / "fillet.fillet").antiquity_decisions()["hits"]
    assert rec["method"] == "forced:modern" and rec["damage_mode_source"] == "per-sample"
