import subprocess

from alnview_helpers import make_hit, payload_for, random_genome
from fillet.alnview.alignment import decode_hit
from fillet.alnview.annot import (GenBankCacheProvider, flyguide_fetch_command, origin_spanning_pieces,
                                  parse_genbank_text)
from fillet.alnview.readinfo import build_read_info, pick_hit_index
from fillet.alnview.refseq import RefSeqProvider

GB = """LOCUS       NC_TEST1                1000 bp    DNA     circular MAM 01-JAN-2020
DEFINITION  Testus mitochondrion, complete genome.
VERSION     NC_TEST1.1
  ORGANISM  Testus exemplum
FEATURES             Location/Qualifiers
     source          1..1000
                     /organism="Testus exemplum"
     gene            100..300
                     /gene="COX1"
     CDS             100..300
                     /gene="COX1"
                     /product="cytochrome c oxidase
                     subunit I"
     tRNA            complement(400..470)
                     /product="tRNA-Phe"
     gene            join(950..1000,1..40)
                     /gene="ND5"
     gene            600..700
                     /gene="CYTB"
ORIGIN
        1 acgtacgtac
//
"""


def test_parse_genbank_snippet():
    rec = parse_genbank_text(GB)
    assert rec.status == "OK" and rec.accession == "NC_TEST1.1" and rec.length_bp == 1000
    assert rec.topology == "circular" and rec.organism == "Testus exemplum"
    types = [(f.feature_type, f.gene_name, f.start, f.end, f.strand) for f in rec.features]
    assert ("gene", "COX1", 100, 300, 1) in types
    assert ("tRNA", "tRNA-Phe", 400, 470, -1) in types
    cds = next(f for f in rec.features if f.feature_type == "CDS")
    assert cds.gene_name == "COX1"
    nd5 = next(f for f in rec.features if f.gene_name == "ND5")
    assert nd5.wraps and sorted(nd5.pieces()) == [(1, 40), (950, 1000)]
    assert origin_spanning_pieces("950..1000;1..40", "circular", 1000) == [(1, 40), (950, 1000)]
    assert any(f.feature_type == "intergenic" and f.gene_name == "COX1..CYTB" for f in rec.features)
    assert all(f.feature_type != "source" for f in rec.features)


def test_parse_failures():
    assert parse_genbank_text("garbage").status == "PARSE_FAILED"
    empty = "LOCUS       X 10 bp DNA linear\nVERSION     X.1\nFEATURES             Location/Qualifiers\n     source          1..10\nORIGIN\n//\n"
    assert parse_genbank_text(empty).status == "NO_FEATURES"


def test_cache_provider(tmp_path):
    prov = GenBankCacheProvider(tmp_path)
    assert prov.record("NC_TEST1.1").status == "NOT_CACHED"
    assert prov.missing(["NC_TEST1.1", "X"]) == ["NC_TEST1.1", "X"]
    (tmp_path / "NC_TEST1.1.gb").write_text(GB)
    prov = GenBankCacheProvider(tmp_path)
    assert prov.record("NC_TEST1.1|taxid:9").status == "OK"
    names = [f.gene_name for f in prov.features("NC_TEST1.1", 350, 450)]
    assert names == ["COX1..CYTB", "tRNA-Phe"] and prov.missing(["NC_TEST1.1"]) == []
    # window wholly inside the origin-spanning gene, only its first piece
    assert any(f.gene_name == "ND5" for f in prov.features("NC_TEST1.1", 0, 10))
    assert any(f.gene_name == "ND5" for f in prov.features("NC_TEST1.1", 960, 970))
    assert not any(f.gene_name == "ND5" for f in prov.features("NC_TEST1.1", 500, 560))
    # versionless file name also resolves
    (tmp_path / "ABC123.gb").write_text(GB)
    assert prov.is_cached("ABC123.2")


def test_flyguide_command_only_builds(tmp_path):
    cmd = flyguide_fetch_command(["NC_1.1|taxid:2"], tmp_path / "c", tmp_path / "o", "/fg", email="a@b.c")
    assert cmd[1].endswith("/fg/extract_barcode_loci.py")
    assert cmd[cmd.index("--accessions") + 1] == "NC_1.1"
    assert "--cache-dir" in cmd and "--email" in cmd


def test_refseq_blastdbcmd_command_timeout_and_validation():
    calls = []

    def runner(cmd, **kw):
        calls.append((cmd, kw))
        class R:
            returncode = 0
            stdout = "ACGTA\n"
        return R()

    rs = RefSeqProvider("/db/nt", runner=runner)
    assert rs.fetch("REF.1|taxid:5", 10, 15) == "ACGTA"
    cmd, kw = calls[0]
    assert cmd[:5] == ["nice", "-n", "19", "ionice", "-c3"] and "blastdbcmd" in cmd
    assert cmd[cmd.index("-range") + 1] == "11-15" and cmd[cmd.index("-entry") + 1] == "REF.1"
    assert kw["timeout"] == 5.0
    rs.fetch("REF.1", 10, 15)
    assert len(calls) == 1                                   # cached
    assert rs.fetch("REF.1", 10, 16) is None                  # wrong length returned
    assert RefSeqProvider(None).fetch("REF.1", 0, 5) is None  # no DB configured
    assert rs.fetch("REF.1", 0, 10 ** 6) is None             # too large


def test_refseq_timeout_returns_none():
    def runner(cmd, **kw):
        raise subprocess.TimeoutExpired(cmd, 5)
    assert RefSeqProvider("/db/nt", runner=runner).fetch("A", 0, 10) is None


def test_refseq_window_prefers_fetch_then_pins():
    g = random_genome(200, 2)
    rs = RefSeqProvider(None)
    rs.pin("A.1", decode_hit(make_hit(g, 50, 30, 1, acc="A.1"), 1))
    w = rs.window("A.1", 40, 90)
    assert w == "?" * 9 + g[49:79] + "?" * 11     # 1-based 41..90; read covers 50..79
    assert rs.pinned_count("A.1") == 30


def test_read_info_content():
    g = random_genome(300, 4)
    # C>T at read 5' end on a minus-strand read
    gl = list(g)
    seg_rs = list(g[99:139])
    # make read-sense ref idx0 = 'C' for a minus read: forward base at end must be 'G'
    gl[138] = "G"
    g = "".join(gl)
    h = make_hit(g, 100, 40, -1, subs={0: "T"})
    h.update(damage_ct_5p=0.4, damage_ga_3p=0.0, damage_score=0.3, hit_posterior=0.8)
    other = make_hit(g, 100, 40, 1, acc="OTH.1", taxid="300", bitscore=70.0)
    pl = payload_for("read7", [h, other])
    ar = decode_hit(h, -1)
    ledger = {"final_taxid": "100", "final_name": "Taxon100", "filter_reason": "kept"}
    info = build_read_info(pl, 0, aligned=ar, ledger=ledger, source_rowid=42)
    assert info["read_id"] == "read7" and info["strand"] == "-" and info["strand_resolved"]
    assert (info["ref_start"], info["ref_end"]) == (100, 139)
    assert info["damage_ct_5p_positions"] == [139] and info["damage_ga_3p_positions"] == []
    assert info["events"][0]["damage_end"] == "5p"
    assert info["final_name"] == "Taxon100" and info["filter_reason"] == "kept"
    assert info["assigned_name"] == "Taxon100" and info["posterior"] == 0.95
    assert [o["accession"] for o in info["other_hits"]] == ["OTH.1"]
    assert info["other_hits"][0]["taxid"] == "300"
    assert info["ledger_link"]["read_id"] == "read7" and info["source_rowid"] == 42
    assert info["alignment"]["ref"] == g[99:139]


def test_read_info_unknown_strand_and_pick_hit():
    g = random_genome(300, 5)
    h1 = make_hit(g, 10, 30, 1, acc="A.1")
    h2 = make_hit(g, 200, 30, 1, acc="A.1")
    h3 = make_hit(g, 50, 30, 1, acc="B.1")
    pl = payload_for("x", [h1, h2, h3])
    assert pick_hit_index(pl, "A.1", near=205) == 1
    assert pick_hit_index(pl, "B.1") == 2
    assert pick_hit_index(pl, "Z.1") == 0
    info = build_read_info(pl, 2)
    assert info["strand"] == "?" and not info["strand_resolved"] and info["ref_start"] == 50
    assert info["final_taxid"] is None and info["ledger"] is None
