"""Tests for tools/build_frozen_plausibility.py (offline raw-cache reader + table build)."""
from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

import pytest

TOOL = Path(__file__).resolve().parents[1] / "tools" / "build_frozen_plausibility.py"


@pytest.fixture(scope="module")
def tool():
    spec = importlib.util.spec_from_file_location("build_frozen_plausibility", TOOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


NODES = [
    ("1", "1", "no rank"), ("10", "1", "kingdom"), ("11", "10", "phylum"), ("13", "11", "class"),
    ("40", "13", "family"), ("41", "40", "genus"), ("42", "41", "species"),
    ("60", "13", "family"), ("61", "60", "genus"), ("62", "61", "species"),
    ("70", "13", "family"), ("71", "70", "genus"), ("72", "71", "species"),
    ("20", "1", "kingdom"), ("21", "20", "genus"), ("22", "21", "species"),
]
NAMES = [
    ("1", "root"), ("10", "Metazoa"), ("11", "Chordata"), ("13", "Mammalia"),
    ("40", "Camelidae"), ("41", "Camelops"), ("42", "Camelops hesternus"),
    ("60", "Cervidae"), ("61", "Rangifer"), ("62", "Rangifer tarandus"),
    ("70", "Rhinocerotidae"), ("71", "Coelodonta"), ("72", "Coelodonta antiquitatis"),
    ("20", "Viridiplantae"), ("21", "Picea"), ("22", "Picea glauca"),
]


def _taxdump(tmp_path):
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\n" for t, p, r in NODES))
    lines = [f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in NAMES]
    lines.append("62\t|\tRangifer arcticus\t|\t\t|\tsynonym\t|\n")
    names.write_text("".join(lines))
    return nodes, names


def _pbdb_rec(no, name, lat, lon, identified=None, basis="stated in text", cls="Mammalia"):
    return {"occurrence_no": str(no), "accepted_name": name, "identified_name": identified or name,
            "lat": str(lat), "lng": str(lon), "min_ma": 0.0117, "max_ma": 0.126,
            "latlng_basis": basis, "class": cls, "phylum": "Chordata"}


def _write_caches(tmp_path, pbdb_records, neotoma_records):
    pdir = tmp_path / "cache" / ".pbdb_cache"
    ndir = tmp_path / "cache" / ".neotoma_cache"
    pdir.mkdir(parents=True)
    ndir.mkdir(parents=True)
    (pdir / "occs_list.json_a.json").write_text(json.dumps({"records": pbdb_records}))
    (ndir / "data_occurrences_a.json").write_text(json.dumps({"status": "success", "data": neotoma_records}))
    (ndir / "data_dbtables_x.json").write_text(json.dumps({"data": [{"x": 1}]}))
    return pdir, ndir


def _neo(occid, name, location, age=15000, database="FAUNMAP", dtype="vertebrate fauna"):
    return {"occid": occid, "sample": {"taxonname": name},
            "age": {"age": age, "ageolder": None, "ageyounger": None},
            "site": {"siteid": occid, "location": json.dumps(location), "database": database,
                     "datasettype": dtype}}


def _sites(tmp_path, legacy=""):
    p = tmp_path / "sites.tsv"
    p.write_text("batch\tlatitude\tlongitude\tage_years\tprecision\tradius_km\ttaxa\tgbif_legacy_table\n"
                 f"Yukon\t64.06\t-139.43\t20000\tlocal\t\tmammals,plants\t{legacy}\n")
    return p


def _rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return {r["name"]: r for r in csv.DictReader(fh, delimiter="\t")}


def _filler_pbdb(start=100):
    """30 distinct-cell Rangifer records near Dawson (mammal coverage)."""
    return [_pbdb_rec(start + i, "Rangifer tarandus", 60.25 + 0.5 * (i % 10), -150.25 + 2.0 * (i // 10))
            for i in range(30)]


def _base_args(tmp_path, nodes, names, pdir, ndir, out="out"):
    return ["--sites", str(_sites(tmp_path)), "--out-dir", str(tmp_path / out),
            "--nodes", str(nodes), "--names", str(names), "--no-builtin-db",
            "--pbdb-cache", str(pdir), "--neotoma-cache", str(ndir)]


class TestReaders:
    def test_pbdb_reader_dedups_and_reads_qualifiers_and_coarse_coordinates(self, tool, tmp_path):
        recs = [_pbdb_rec(1, "Camelops hesternus", 63.0, -140.0, identified="Camelops cf. hesternus"),
                _pbdb_rec(1, "Camelops hesternus", 63.0, -140.0),
                _pbdb_rec(2, "Rangifer tarandus", 63.0, -140.0, basis="based on political unit")]
        p = tmp_path / "occs_list.json_x.json"
        p.write_text(json.dumps({"records": recs}))
        stats = {k: 0 for k in ("pbdb_files", "pbdb_records", "pbdb_duplicates")}
        out = list(tool.read_pbdb_files([p], True, 100.0, stats))
        assert stats["pbdb_duplicates"] == 1 and len(out) == 2
        assert out[0].name == "cf. Camelops hesternus"
        assert out[0].age_min == pytest.approx(11700.0) and out[0].age_max == pytest.approx(126000.0)
        assert out[1].unc_km == 100.0 and out[1].hint == "Mammalia"

    def test_neotoma_reader_point_and_polygon(self, tool, tmp_path):
        recs = [_neo(1, "Rangifer tarandus", {"type": "Point", "coordinates": [-139.0, 64.0]}),
                _neo(1, "Rangifer tarandus", {"type": "Point", "coordinates": [-139.0, 64.0]}),
                _neo(2, "Picea glauca", {"type": "Polygon", "coordinates": [[[-140, 63], [-138, 63], [-138, 65],
                                                                               [-140, 65], [-140, 63]]]},
                     database="NAPD", dtype="pollen")]
        p = tmp_path / "data_occurrences_x.json"
        p.write_text(json.dumps({"data": recs}))
        stats = {k: 0 for k in ("neotoma_files", "neotoma_records", "neotoma_duplicates")}
        out = list(tool.read_neotoma_files([p], True, stats))
        assert stats["neotoma_duplicates"] == 1 and len(out) == 2
        assert (out[0].lat, out[0].lon, out[0].unc_km) == (64.0, -139.0, 0.0)
        assert out[0].source == "Neotoma-raw:FAUNMAP" and out[0].age_min == 15000
        assert out[1].lat == pytest.approx(64.0) and out[1].lon == pytest.approx(-139.0)
        assert out[1].unc_km > 100 and out[1].hint == "Viridiplantae"
        assert out[1].evidence_basis == "pollen" and stats["neotoma_pollen_records"] == 1
        assert out[0].evidence_basis == "local"


def _legacy_gbif(tmp_path, body="Picea glauca\t0.55\tgbif\textant_broad_region\tPlantae\tStreptophyta\tx\tx\n"):
    legacy = tmp_path / "legacy.tsv"
    legacy.write_text("name\tweight\tplausibility_source\tplausibility_category\tkingdom\tphylum\tregion\tperiod\n"
                      + body)
    return legacy


class TestBuild:
    def test_builds_table_with_support_verdicts_and_provenance(self, tool, tmp_path):
        nodes, names = _taxdump(tmp_path)
        pbdb = _filler_pbdb() + [_pbdb_rec(500 + i, "Coelodonta antiquitatis", 50.25 + i, 40.25)
                                 for i in range(10)]
        pbdb.append(_pbdb_rec(600, "Rangifer arcticus", 64.0, -139.5))  # names.dmp synonym
        neo = [_neo(1, "Camelops hesternus", {"type": "Point", "coordinates": [-139.5, 63.5]})]
        pdir, ndir = _write_caches(tmp_path, pbdb, neo)
        args = _base_args(tmp_path, nodes, names, pdir, ndir) + ["--palaeo-offline"]
        args[1] = str(_sites(tmp_path, legacy=str(_legacy_gbif(tmp_path))))  # GBIF layer loaded
        assert tool.main(args) == 0
        rows = _rows(tmp_path / "out" / "Yukon" / "regional_taxa.tsv")
        assert rows["Camelops hesternus"]["plausibility_category"] == "fossil_native"
        assert rows["Rangifer tarandus"]["taxid"] == "62"
        assert rows["Coelodonta antiquitatis"]["plausibility_category"] == "implausible_fossil_range"
        assert "Mammalia" not in rows and "Cervidae" not in rows
        prov = json.loads((tmp_path / "out" / "Yukon" / "regional_taxa.provenance.json").read_text())
        assert prov["radii_km"] == [300.0, 750.0, 2100.0]
        assert prov["coverage"]["mammals"]["gated_sources"]["Neotoma-raw"]["ok"] is False
        manifest = (tmp_path / "out" / "raw_inputs_manifest.tsv").read_text()
        assert "occs_list.json_a.json" in manifest and "data_occurrences_a.json" in manifest

    def test_no_gbif_layer_means_no_verdicts(self, tool, tmp_path):
        nodes, names = _taxdump(tmp_path)
        pbdb = _filler_pbdb() + [_pbdb_rec(500 + i, "Coelodonta antiquitatis", 50.25 + i, 40.25)
                                 for i in range(10)]
        pdir, ndir = _write_caches(tmp_path, pbdb, [])
        assert tool.main(_base_args(tmp_path, nodes, names, pdir, ndir)) == 0
        rows = _rows(tmp_path / "out" / "Yukon" / "regional_taxa.tsv")
        assert "Coelodonta antiquitatis" not in rows
        assert rows["Rangifer tarandus"]["plausibility_category"].startswith("fossil_")  # support kept
        prov = json.loads((tmp_path / "out" / "Yukon" / "regional_taxa.provenance.json").read_text())
        assert prov["gbif_layer"]["layer_loaded"] is False
        assert prov["blocked_verdicts"]["no_gbif_layer"] >= 1

    def test_two_builds_are_byte_identical(self, tool, tmp_path):
        nodes, names = _taxdump(tmp_path)
        pdir, ndir = _write_caches(tmp_path, _filler_pbdb(), [])
        assert tool.main(_base_args(tmp_path, nodes, names, pdir, ndir, out="a")) == 0
        assert tool.main(_base_args(tmp_path, nodes, names, pdir, ndir, out="b")) == 0
        for rel in ("Yukon/regional_taxa.tsv", "Yukon/regional_taxa.provenance.json", "unresolved_names.tsv"):
            a = (tmp_path / "a" / rel).read_bytes()
            b = (tmp_path / "b" / rel).read_bytes()
            if rel.endswith(".json"):
                a = a.replace(b"/a/", b"/x/")
                b = b.replace(b"/b/", b"/x/")
            assert a == b, rel

    def test_refuses_to_overwrite(self, tool, tmp_path):
        nodes, names = _taxdump(tmp_path)
        pdir, ndir = _write_caches(tmp_path, _filler_pbdb(), [])
        args = _base_args(tmp_path, nodes, names, pdir, ndir)
        assert tool.main(args) == 0
        before = (tmp_path / "out" / "Yukon" / "regional_taxa.tsv").read_bytes()
        assert tool.main(args) == 3
        assert (tmp_path / "out" / "Yukon" / "regional_taxa.tsv").read_bytes() == before

    def test_legacy_gbif_rows_kept_but_cannot_override(self, tool, tmp_path):
        nodes, names = _taxdump(tmp_path)
        pbdb = _filler_pbdb() + [_pbdb_rec(500 + i, "Coelodonta antiquitatis", 50.25 + i, 40.25)
                                 for i in range(10)]
        pdir, ndir = _write_caches(tmp_path, pbdb, [])
        legacy = tmp_path / "legacy.tsv"
        legacy.write_text(
            "name\tweight\tplausibility_source\tplausibility_category\tkingdom\tphylum\tregion\tperiod\n"
            "Coelodonta antiquitatis\t1.25\tgbif\textant_in_region\tAnimalia\tChordata\tx\tx\n"
            "Picea glauca\t0.55\tgbif\textant_broad_region\tPlantae\tStreptophyta\tx\tx\n"
            "Camelops hesternus\t1.25\tpalaeo\tfossil_pleistocene\tAnimalia\tChordata\tx\tx\n")
        args = _base_args(tmp_path, nodes, names, pdir, ndir)
        args[1] = str(_sites(tmp_path, legacy=str(legacy)))
        assert tool.main(args) == 0
        rows = _rows(tmp_path / "out" / "Yukon" / "regional_taxa.tsv")
        assert "Coelodonta antiquitatis" not in rows  # conflict -> neutral
        assert rows["Picea glauca"]["plausibility_category"] == "extant_broad_region"
        assert "Camelops hesternus" not in rows  # legacy palaeo rows are replaced, not reused


FAKE_GBIF_QUERY = '''"""Stand-in for FlyGuide gbif_query.py: answers from <cache-dir>/responses.json
(taxon -> rows); an unknown taxon is a cache miss and goes to the network."""
import argparse, csv, json, os, socket, sys
ap = argparse.ArgumentParser()
ap.add_argument("--taxon"); ap.add_argument("--bbox"); ap.add_argument("--basis")
ap.add_argument("--out"); ap.add_argument("--cache-dir")
a = ap.parse_args()
if a.basis != "human_machine":
    sys.exit(3)
with open(os.path.join(a.cache_dir, "calls.log"), "a") as fh:
    fh.write(f"{a.taxon}|{a.bbox}|{a.basis}\\n")
resp = json.load(open(os.path.join(a.cache_dir, "responses.json")))
if a.taxon not in resp:
    socket.getaddrinfo("api.gbif.org.invalid", 443)  # cache miss: would query GBIF
    sys.exit(1)
with open(a.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["species", "genus", "kingdom", "phylum", "gbif_occurrence_count"])
    w.writeheader()
    for r in resp[a.taxon]:
        w.writerow(r)
'''


def _fake_flyguide(tmp_path, responses):
    fg = tmp_path / "FlyGuide"
    fg.mkdir()
    (fg / "gbif_query.py").write_text(FAKE_GBIF_QUERY)
    cache = tmp_path / "gbif_cache"
    cache.mkdir()
    (cache / "responses.json").write_text(json.dumps(responses))
    return fg, cache


def _gbif_row(species, n, kingdom="Animalia"):
    return {"species": species, "genus": species.split(" ")[0], "kingdom": kingdom,
            "phylum": "Chordata" if kingdom == "Animalia" else "Tracheophyta", "gbif_occurrence_count": n}


class TestGbifCache:
    def _setup(self, tmp_path, responses):
        nodes, names = _taxdump(tmp_path)
        pbdb = _filler_pbdb() + [_pbdb_rec(500 + i, "Coelodonta antiquitatis", 50.25 + i, 40.25)
                                 for i in range(10)]
        pdir, ndir = _write_caches(tmp_path, pbdb, [])
        fg, cache = _fake_flyguide(tmp_path, responses)
        legacy = _legacy_gbif(tmp_path, "Camelops hesternus\t1.25\tgbif\textant_in_region\tAnimalia\tChordata\tx\tx\n")
        args = _base_args(tmp_path, nodes, names, pdir, ndir) + [
            "--gbif-cache-dir", str(cache), "--flyguide-dir", str(fg), "--palaeo-offline"]
        args[1] = str(_sites(tmp_path, legacy=str(legacy)))
        return args, cache

    def test_cache_replay_builds_observation_gbif_layer(self, tool, tmp_path):
        args, cache = self._setup(tmp_path, {
            "mammalia": [_gbif_row("Rangifer tarandus", 40), _gbif_row("Coelodonta antiquitatis", 5)],
            "plantae": [_gbif_row("Picea glauca", 12, "Plantae")],
        })
        assert tool.main(args) == 0
        rows = _rows(tmp_path / "out" / "Yukon" / "regional_taxa.tsv")
        # Modern observations against a far-fossil verdict: neutral, no support (default).
        assert rows["Coelodonta antiquitatis"]["plausibility_category"] == "neutral_gbif_palaeo_conflict"
        assert rows["Coelodonta antiquitatis"]["weight"] == "1.0"
        args_s = list(args) + ["--gbif-palaeo-conflict", "support"]
        args_s[args_s.index("--out-dir") + 1] = str(tmp_path / "out_support")
        assert tool.main(args_s) == 0
        rows_s = _rows(tmp_path / "out_support" / "Yukon" / "regional_taxa.tsv")
        assert rows_s["Coelodonta antiquitatis"]["plausibility_category"] == "extant_in_region"
        assert rows["Picea glauca"]["gbif_occurrences"] == "12"
        assert "Camelops hesternus" not in rows  # the legacy table is never read
        prov = json.loads((tmp_path / "out" / "Yukon" / "regional_taxa.provenance.json").read_text())
        assert prov["gbif_layer"]["cache_dir"] == str(cache)
        assert prov["gbif_layer"]["basis"] == "human_machine"
        assert prov["gbif_layer"]["override_allowed"] is True and prov["gbif_layer"]["layer_loaded"] is True
        assert prov["gbif_merge"]["conflict_neutral"] == 1
        assert prov["gbif_merge"]["conflict_below_minimum"] == 0
        assert len(prov["gbif_layer"]["gbif_query_sha256"]) == 64
        assert prov["gbif_merge"]["conflict_neutral_names"] == ["Coelodonta antiquitatis"]
        dens = (tmp_path / "out" / "Yukon" / "regional_taxa.coverage_density.tsv").read_text()
        assert "mammals\t" in dens and "palaeo_mammals\t" in dens
        calls = (cache / "calls.log").read_text().splitlines()
        assert calls and all(c.endswith("|human_machine") for c in calls)

    def test_cache_miss_fails_without_network(self, tool, tmp_path, capsys):
        args, _cache = self._setup(tmp_path, {"mammalia": [_gbif_row("Rangifer tarandus", 40)]})
        assert tool.main(args) == 2
        assert "not cached" in capsys.readouterr().err
        assert not (tmp_path / "out" / "Yukon" / "regional_taxa.tsv").exists()

    def test_cache_replay_is_deterministic(self, tool, tmp_path):
        args, _cache = self._setup(tmp_path, {
            "mammalia": [_gbif_row("Rangifer tarandus", 40), _gbif_row("Coelodonta antiquitatis", 2)],
            "plantae": [_gbif_row("Picea glauca", 12, "Plantae")],
        })
        args = list(args) + ["--gbif-palaeo-conflict", "support"]
        assert tool.main(args) == 0
        args_b = list(args)
        args_b[args_b.index("--out-dir") + 1] = str(tmp_path / "out_b")
        assert tool.main(args_b) == 0
        assert (tmp_path / "out" / "Yukon" / "regional_taxa.tsv").read_bytes() == \
            (tmp_path / "out_b" / "Yukon" / "regional_taxa.tsv").read_bytes()
        rows = _rows(tmp_path / "out" / "Yukon" / "regional_taxa.tsv")
        # Under the support policy two observations are not enough to override the verdict.
        assert rows["Coelodonta antiquitatis"]["plausibility_category"] == "implausible_fossil_range"
        prov = json.loads((tmp_path / "out" / "Yukon" / "regional_taxa.provenance.json").read_text())
        assert prov["params"]["gbif_conflict_policy"] == "support"
        assert "gbif_merge" in prov


class TestOfflineFailOnMiss:
    def test_missing_cache_dir_fails(self, tool, tmp_path):
        nodes, names = _taxdump(tmp_path)
        pdir, ndir = _write_caches(tmp_path, _filler_pbdb(), [])
        args = _base_args(tmp_path, nodes, names, tmp_path / "nope", ndir) + ["--palaeo-offline"]
        assert tool.main(args) == 2
        assert not (tmp_path / "out" / "Yukon" / "regional_taxa.tsv").exists()

    def test_corrupt_file_fails_offline_and_is_skipped_otherwise(self, tool, tmp_path):
        nodes, names = _taxdump(tmp_path)
        pdir, ndir = _write_caches(tmp_path, _filler_pbdb(), [])
        (pdir / "occs_list.json_broken.json").write_text('{"records": [')
        assert tool.main(_base_args(tmp_path, nodes, names, pdir, ndir) + ["--palaeo-offline"]) == 2
        assert tool.main(_base_args(tmp_path, nodes, names, pdir, ndir, out="lenient")) == 0

    def test_manifest_changed_or_missing_file_fails(self, tool, tmp_path):
        nodes, names = _taxdump(tmp_path)
        pdir, ndir = _write_caches(tmp_path, _filler_pbdb(), [])
        assert tool.main(_base_args(tmp_path, nodes, names, pdir, ndir, out="first")) == 0
        manifest = tmp_path / "first" / "raw_inputs_manifest.tsv"
        again = _base_args(tmp_path, nodes, names, pdir, ndir, out="again") + [
            "--raw-manifest", str(manifest), "--palaeo-offline"]
        assert tool.main(again) == 0
        assert (tmp_path / "first" / "Yukon" / "regional_taxa.tsv").read_bytes() == \
            (tmp_path / "again" / "Yukon" / "regional_taxa.tsv").read_bytes()
        (pdir / "occs_list.json_a.json").write_text(json.dumps({"records": _filler_pbdb()[:5]}))
        changed = _base_args(tmp_path, nodes, names, pdir, ndir, out="changed") + [
            "--raw-manifest", str(manifest), "--palaeo-offline"]
        assert tool.main(changed) == 2

    def test_missing_legacy_table_fails_offline(self, tool, tmp_path):
        nodes, names = _taxdump(tmp_path)
        pdir, ndir = _write_caches(tmp_path, _filler_pbdb(), [])
        args = _base_args(tmp_path, nodes, names, pdir, ndir) + ["--palaeo-offline"]
        args[1] = str(_sites(tmp_path, legacy=str(tmp_path / "missing.tsv")))
        assert tool.main(args) == 2
