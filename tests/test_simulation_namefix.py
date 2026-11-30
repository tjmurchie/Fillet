"""Tests for the 'never silently drop unresolved ground-truth taxa' fix:
NZ_/version accession normalisation, synonym / merged / deleted taxid name
resolution, manifest taxid preference, unresolved_truth reporting, strict
mode and the run-start preflight."""
from __future__ import annotations

import gzip

import pytest

from fillet.simulation import (
    UnresolvedTruthError,
    load_ground_truth_manifest,
    preflight_ground_truth,
    resolve_accession_set,
    resolve_accessions_to_taxid,
    resolve_accessions_via_manifest,
    score_dedup_dropped_as_tn,
    score_simulation_from_read_rows,
)
from fillet.taxonomy import Taxonomy


def _dmp(tmp_path):
    """Tiny NCBI taxdump: species 100 (current name 'Janthinobacterium svalbardensis'
    with synonym 'Janthinobacterium old-name'), species 200 ('Youhaiella tibetensis'),
    merged 999 -> 200, deleted 888."""
    d = tmp_path / "taxdump"
    d.mkdir()
    (d / "nodes.dmp").write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "50\t|\t1\t|\tgenus\t|\n"
        "100\t|\t50\t|\tspecies\t|\n"
        "200\t|\t50\t|\tspecies\t|\n"
    )
    (d / "names.dmp").write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "50\t|\tGenus G\t|\t\t|\tscientific name\t|\n"
        "100\t|\tJanthinobacterium svalbardensis\t|\t\t|\tscientific name\t|\n"
        "100\t|\tJanthinobacterium old-name\t|\t\t|\tsynonym\t|\n"
        "200\t|\tYouhaiella tibetensis\t|\t\t|\tscientific name\t|\n"
    )
    (d / "merged.dmp").write_text("999\t|\t200\t|\n")
    (d / "delnodes.dmp").write_text("888\t|\n")
    return d


@pytest.fixture
def tax(tmp_path) -> Taxonomy:
    d = _dmp(tmp_path)
    return Taxonomy.from_ncbi(d / "nodes.dmp", d / "names.dmp")  # NO synonyms preloaded


def _manifest(tmp_path, rows, header="accession,spp,taxid"):
    p = tmp_path / "gt.csv"
    p.write_text(header + "\n" + "\n".join(rows) + "\n")
    return p


def _index(tmp_path, rows):
    p = tmp_path / "idx.tsv.gz"
    with gzip.open(p, "wt") as fh:
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return p


# ── NZ_ prefix / version normalisation ──────────────────────────────────────

class TestNzPrefix:
    def test_wanted_nz_index_bare(self, tmp_path):
        idx = _index(tmp_path, [("CP060822.1", "100", "5", "x")])
        assert resolve_accessions_to_taxid({"NZ_CP060822.1"}, idx) == {"NZ_CP060822.1": "100"}

    def test_wanted_bare_index_nz(self, tmp_path):
        idx = _index(tmp_path, [("NZ_CP060823.1", "200", "5", "x")])
        assert resolve_accessions_to_taxid({"CP060823.1"}, idx) == {"CP060823.1": "200"}

    def test_version_and_prefix_together(self, tmp_path):
        idx = _index(tmp_path, [("CP060822.2", "100", "5", "x")])
        assert resolve_accessions_to_taxid({"NZ_CP060822.1"}, idx) == {"NZ_CP060822.1": "100"}

    def test_manifest_lookup_tolerates_nz(self, tmp_path):
        m = load_ground_truth_manifest(_manifest(tmp_path, ["CP060822.1,x,100"]))
        assert resolve_accessions_via_manifest({"NZ_CP060822.1"}, m) == {"NZ_CP060822.1": "100"}


# ── name resolution: synonyms, merged, deleted ──────────────────────────────

class TestNameResolution:
    def test_synonym_resolves_and_warns_with_current_name(self, tmp_path, tax, capsys):
        m = load_ground_truth_manifest(
            _manifest(tmp_path, ["A1.1,Janthinobacterium old-name,"]))
        assert not tax._synonym_index  # loaded without synonyms
        assert resolve_accessions_via_manifest({"A1.1"}, m, tax) == {"A1.1": "100"}
        err = capsys.readouterr().err
        assert "WARNING" in err and "Janthinobacterium svalbardensis" in err

    def test_current_scientific_name_no_warning(self, tmp_path, tax, capsys):
        m = load_ground_truth_manifest(_manifest(tmp_path, ["A1.1,Youhaiella tibetensis,"]))
        assert resolve_accessions_via_manifest({"A1.1"}, m, tax) == {"A1.1": "200"}
        assert capsys.readouterr().err == ""

    def test_merged_taxid_resolved_to_current(self, tmp_path, tax, capsys):
        m = load_ground_truth_manifest(_manifest(tmp_path, ["A1.1,whatever,999"]))
        assert resolve_accessions_via_manifest({"A1.1"}, m, tax) == {"A1.1": "200"}
        assert "merged into 200" in capsys.readouterr().err

    def test_deleted_taxid_falls_back_to_name(self, tmp_path, tax, capsys):
        m = load_ground_truth_manifest(_manifest(tmp_path, ["A1.1,Youhaiella tibetensis,888"]))
        assert resolve_accessions_via_manifest({"A1.1"}, m, tax) == {"A1.1": "200"}
        assert "deleted" in capsys.readouterr().err

    def test_taxid_column_preferred_over_unresolvable_name(self, tmp_path, tax):
        m = load_ground_truth_manifest(_manifest(tmp_path, ["A1.1,Totally unknown name,100"]))
        assert resolve_accessions_via_manifest({"A1.1"}, m, tax) == {"A1.1": "100"}

    def test_unknown_name_unresolved(self, tmp_path, tax):
        m = load_ground_truth_manifest(_manifest(tmp_path, ["A1.1,Nonexistent species,"]))
        assert resolve_accessions_via_manifest({"A1.1"}, m, tax) == {}


# ── WGS contig absent from the index ────────────────────────────────────────

def test_wgs_contig_absent_from_index_resolved_by_manifest(tmp_path, tax):
    idx = _index(tmp_path, [("NC_1.1", "100", "5", "x")])
    man = _manifest(tmp_path, ["BMFM01000001.1,Youhaiella tibetensis,"])
    out = resolve_accession_set(
        {"NC_1.1", "BMFM01000001.1"}, idx, 0.5, "t", manifest_path=man, taxonomy=tax,
    )
    assert out == {"NC_1.1": "100", "BMFM01000001.1": "200"}


# ── unresolved reporting / strict ───────────────────────────────────────────

def _pairs(rows):
    return lambda: iter(rows)


class TestUnresolvedReporting:
    def _setup(self, tmp_path):
        idx = _index(tmp_path, [("NC_1.1", "100", "5", "x")])
        rows = [
            ("NC_1.1:+:1:50:a/1", "100"),
            ("NC_1.1:+:2:50:b/1", None),
            ("GONE.1:+:1:50:c/1", "100"),
            ("GONE.1:+:2:50:d/1", None),
            ("GONE.1:+:3:50:e/1", None),
            ("plainreadid", None),
        ]
        return idx, rows

    def test_counts_and_table(self, tmp_path, tax, capsys):
        idx, rows = self._setup(tmp_path)
        res = score_simulation_from_read_rows(
            _pairs(rows), tax, idx, min_resolution_fraction=0.4, source_desc="unit",
        )
        assert res.n_scored_reads == 2
        assert res.n_unresolved_rows == 3
        assert res.n_rows_no_accession == 1
        assert len(res.unresolved_truth) == 1
        row = res.unresolved_truth[0]
        assert row["accession"] == "GONE.1" and row["n_rows"] == 3
        assert "not in NT index" in row["reason"]
        err = capsys.readouterr().err
        assert "WARNING" in err and "EXCLUDED" in err and "GONE.1" in err

    def test_query_fasta_counts_input_reads(self, tmp_path, tax):
        idx, rows = self._setup(tmp_path)
        q = tmp_path / "q.fasta"
        q.write_text(">NC_1.1:+:1:50:a/1\nACGT\n>GONE.1:+:9:50:z/1\nACGT\n>GONE.1:+:8:50:y/1\nACGT\n")
        res = score_simulation_from_read_rows(
            _pairs(rows), tax, idx, min_resolution_fraction=0.4, query_fasta_path=q,
        )
        assert res.unresolved_truth[0]["n_input_reads"] == 2

    def test_all_resolved_gives_empty_table_no_warning(self, tmp_path, tax, capsys):
        idx = _index(tmp_path, [("NC_1.1", "100", "5", "x")])
        res = score_simulation_from_read_rows(_pairs([("NC_1.1:+:1:50:a/1", "100")]), tax, idx)
        assert res.unresolved_truth == [] and res.n_unresolved_rows == 0
        assert "WARNING" not in capsys.readouterr().err

    def test_strict_raises(self, tmp_path, tax):
        idx, rows = self._setup(tmp_path)
        with pytest.raises(UnresolvedTruthError, match="GONE.1"):
            score_simulation_from_read_rows(
                _pairs(rows), tax, idx, min_resolution_fraction=0.4, strict=True,
            )

    def test_strict_ok_when_all_resolved(self, tmp_path, tax):
        idx = _index(tmp_path, [("NC_1.1", "100", "5", "x")])
        res = score_simulation_from_read_rows(
            _pairs([("NC_1.1:+:1:50:a/1", "100")]), tax, idx, strict=True,
        )
        assert res.n_scored_reads == 1

    def test_dedup_dropped_unresolved_counted(self, tmp_path, tax):
        idx = _index(tmp_path, [("NC_1.1", "100", "5", "x")])
        counts = {}
        scores, n_rows, _ = score_dedup_dropped_as_tn(
            lambda: iter(["NC_1.1:+:1:50:a/1", "GONE.1:+:1:50:b/1", "GONE.1:+:2:50:c/1"]),
            tax, idx, min_resolution_fraction=0.4, unresolved_counts=counts,
        )
        assert len(scores) == 1 and counts == {"GONE.1": 2}
        res = score_simulation_from_read_rows(
            _pairs([("NC_1.1:+:1:50:a/1", "100")]), tax, idx, dedup_unresolved_counts=counts,
        )
        assert res.unresolved_truth == [{
            "accession": "GONE.1", "reason": "unresolved",
            "n_rows": 0, "n_input_reads": 0, "n_dedup_dropped": 2,
        }]


# ── preflight ───────────────────────────────────────────────────────────────

class TestPreflight:
    def test_clean_manifest(self, tmp_path, tax, capsys):
        man = _manifest(tmp_path, ["A.1,Youhaiella tibetensis,200", "B.1,x,100"])
        assert preflight_ground_truth(man, None, tax) == {}
        assert "WARNING" not in capsys.readouterr().err

    def test_unresolved_warns_and_returns_reasons(self, tmp_path, tax, capsys):
        man = _manifest(tmp_path, ["A.1,Youhaiella tibetensis,200", "B.1,Nope species,"])
        out = preflight_ground_truth(man, None, tax)
        assert list(out) == ["B.1"] and "Nope species" in out["B.1"]
        assert "PREFLIGHT" in capsys.readouterr().err

    def test_strict_raises(self, tmp_path, tax):
        man = _manifest(tmp_path, ["B.1,Nope species,"])
        with pytest.raises(UnresolvedTruthError):
            preflight_ground_truth(man, None, tax, strict=True)

    def test_index_rescues_manifest_row(self, tmp_path, tax):
        man = _manifest(tmp_path, ["NZ_CP1.1,Nope species,"])
        idx = _index(tmp_path, [("CP1.1", "100", "5", "x")])
        assert preflight_ground_truth(man, idx, tax) == {}


# ── CLI wiring ──────────────────────────────────────────────────────────────

def test_cli_flags_parse():
    from fillet.cli import build_parser
    p = build_parser()
    ns = p.parse_args(["score-simulation", "in.tsv", "--manifest", "m.csv",
                       "--taxonomy-tsv", "t.tsv", "--strict"])
    assert ns.sim_strict is True
    ns2 = p.parse_args(["score-simulation", "in.tsv", "--manifest", "m.csv",
                        "--taxonomy-tsv", "t.tsv"])
    assert ns2.sim_strict is False
