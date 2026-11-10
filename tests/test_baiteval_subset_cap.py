"""bait-eval subset DB: the baits' own source accessions must survive the
per-taxon cap.

``_stream_cap_by_taxon`` keeps the first N records per taxid in blastdbcmd
order. Without an exemption, a bait panel tiled from a newer record of a
heavily sequenced taxon loses that record to older ones, and every bait from
it reads as ``target_unresolved`` even though the taxon itself is present.
"""

import io
import logging
import random
import shutil
import subprocess

import pytest

from fillet import builddb
from fillet.baiteval import run_bait_eval
from fillet.builddb import _stream_cap_by_taxon, base_accession, build_subset_db
from fillet.config import load_config
from fillet.taxonomy import Taxon, Taxonomy


def _stream(entries):
    """blastdbcmd-style FASTA text stream from [(accession, taxid, seq)]."""
    return io.StringIO("".join(f">{acc}|taxid:{tid}\n{seq}\n" for acc, tid, seq in entries))


def _names(path):
    return [line[1:].split("|", 1)[0] for line in path.read_text().splitlines() if line.startswith(">")]


def _heavy_taxon_entries(source_acc="OZ374167.1", source_pos=25, n=30):
    """n records for taxid 100 (source at 1-based *source_pos*) plus n for taxid 200."""
    entries = []
    for i in range(1, n + 1):
        acc = source_acc if i == source_pos else f"AB{i:06d}.1"
        entries.append((acc, "100", "ACGT" * 5))
    entries += [(f"CD{i:06d}.1", "200", "TTGCA" * 4) for i in range(1, n + 1)]
    return entries


# ---------------------------------------------------------------------------
# base_accession
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name,expected", [
    ("NC_020324.1", "NC_020324"),
    ("NC_020324", "NC_020324"),
    (">NC_020324.1|taxid:123", "NC_020324"),
    ("OZ374167.1", "OZ374167"),
    ("AY036084.1_[0:585]_RC", "AY036084"),
    ("JAAXYZ010000001.1", "JAAXYZ010000001"),
    ("TARGET_REF", None),
    ("Pholcus_mito", None),
    ("", None),
])
def test_base_accession(name, expected):
    assert base_accession(name) == expected


# ---------------------------------------------------------------------------
# _stream_cap_by_taxon priority exemption
# ---------------------------------------------------------------------------

def test_source_accession_beyond_cap_survives(tmp_path):
    entries = _heavy_taxon_entries()
    capped_only = tmp_path / "capped.fa"
    _stream_cap_by_taxon(_stream(entries), capped_only, 20, verbose=False)
    assert "OZ374167.1" not in _names(capped_only)

    out = tmp_path / "out.fa"
    found = set()
    n = _stream_cap_by_taxon(_stream(entries), out, 20, verbose=False,
                             priority_accessions={"OZ374167"}, priority_found=found)
    names = _names(out)
    assert "OZ374167.1" in names
    assert found == {"OZ374167"}
    assert n == 41
    # Every non-priority record is kept or dropped exactly as without the exemption.
    assert [x for x in names if x != "OZ374167.1"] == _names(capped_only)


def test_source_accession_within_cap_gives_identical_output(tmp_path):
    entries = _heavy_taxon_entries(source_pos=3)
    plain = tmp_path / "plain.fa"
    prio = tmp_path / "prio.fa"
    _stream_cap_by_taxon(_stream(entries), plain, 20, verbose=False)
    _stream_cap_by_taxon(_stream(entries), prio, 20, verbose=False, priority_accessions={"OZ374167"})
    assert prio.read_bytes() == plain.read_bytes()


def test_priority_matching_is_version_insensitive(tmp_path):
    entries = _heavy_taxon_entries(source_acc="NC_020324.1")
    hint_base = base_accession("NC_020324")
    out = tmp_path / "out.fa"
    _stream_cap_by_taxon(_stream(entries), out, 20, verbose=False, priority_accessions={hint_base})
    assert "NC_020324.1" in _names(out)

    newer = [(("NC_020324.2" if acc == "NC_020324.1" else acc), tid, seq) for acc, tid, seq in entries]
    out2 = tmp_path / "out2.fa"
    _stream_cap_by_taxon(_stream(newer), out2, 20, verbose=False,
                         priority_accessions={base_accession("NC_020324.1")})
    assert "NC_020324.2" in _names(out2)


def test_priority_record_bypasses_min_length(tmp_path):
    entries = [("AB000001.1", "100", "A" * 50), ("OZ374167.1", "100", "A" * 10)]
    out = tmp_path / "out.fa"
    _stream_cap_by_taxon(_stream(entries), out, 5, verbose=False, min_length=20,
                         priority_accessions={"OZ374167"})
    assert _names(out) == ["AB000001.1", "OZ374167.1"]


@pytest.mark.parametrize("kwargs", [{}, {"priority_accessions": None}, {"priority_accessions": set()}])
def test_default_call_is_byte_identical(tmp_path, kwargs):
    entries = _heavy_taxon_entries()
    raw = ">mystery_no_taxid\nACGT\n" + _stream(entries).getvalue()
    baseline = tmp_path / "baseline.fa"
    _stream_cap_by_taxon(io.StringIO(raw), baseline, 20, verbose=False, min_length=3)
    out = tmp_path / "out.fa"
    _stream_cap_by_taxon(io.StringIO(raw), out, 20, verbose=False, min_length=3, **kwargs)
    assert out.read_bytes() == baseline.read_bytes()


# ---------------------------------------------------------------------------
# build_subset_db plumbing (blastdbcmd and lastdb mocked)
# ---------------------------------------------------------------------------

def _patch_extraction(monkeypatch, entries, calls):
    def _fake_extract(*, taxids, blast_db_dir, output_fasta, verbose, max_seqs_per_taxon, **kwargs):
        calls.append(dict(kwargs, max_seqs_per_taxon=max_seqs_per_taxon))
        return _stream_cap_by_taxon(_stream(entries), output_fasta, max_seqs_per_taxon, verbose, **kwargs)

    monkeypatch.setattr(builddb, "extract_sequences_blastdbcmd", _fake_extract)
    monkeypatch.setattr(builddb, "build_last_db", lambda **kwargs: None)


def test_build_subset_db_keeps_priority_and_reports_missing(tmp_path, monkeypatch, caplog):
    calls = []
    _patch_extraction(monkeypatch, _heavy_taxon_entries(source_acc="NC_020324.1"), calls)
    with caplog.at_level(logging.WARNING, logger="fillet.builddb"):
        result = build_subset_db(
            taxids=["100", "200"], nodes_path="unused", blast_db_dir="unused",
            output_prefix=tmp_path / "subset", expand_descendants=False, verbose=False,
            max_seqs_per_taxon=20, priority_accessions=["NC_020324", "NC_999999.1", "TARGET_REF"],
        )
    names = _names(tmp_path / "subset.extracted.fa")
    assert "NC_020324.1" in names
    assert result["n_sequences"] == 41
    assert result["priority_missing"] == ["NC_999999"]
    assert "NC_999999" in caplog.text


def test_build_subset_db_default_call_unchanged(tmp_path, monkeypatch):
    calls = []
    _patch_extraction(monkeypatch, _heavy_taxon_entries(), calls)
    result = build_subset_db(
        taxids=["100", "200"], nodes_path="unused", blast_db_dir="unused",
        output_prefix=tmp_path / "subset", expand_descendants=False, verbose=False,
        max_seqs_per_taxon=20,
    )
    assert calls == [{"max_seqs_per_taxon": 20}]
    assert set(result) == {"n_taxids", "n_sequences", "output_prefix", "fasta"}
    assert "OZ374167.1" not in _names(tmp_path / "subset.extracted.fa")


def test_build_subset_db_uncapped_ignores_priority(tmp_path, monkeypatch):
    calls = []

    def _fake_extract(*, output_fasta, **kwargs):
        calls.append(kwargs)
        output_fasta.write_text(">AB000001.1|taxid:100\nACGT\n")
        return 1

    monkeypatch.setattr(builddb, "extract_sequences_blastdbcmd", _fake_extract)
    monkeypatch.setattr(builddb, "build_last_db", lambda **kwargs: None)
    result = build_subset_db(
        taxids=["100"], nodes_path="unused", blast_db_dir="unused",
        output_prefix=tmp_path / "subset", expand_descendants=False, verbose=False,
        max_seqs_per_taxon=None, priority_accessions=["NC_999999.1"],
    )
    assert "priority_accessions" not in calls[0]
    assert result["priority_missing"] == []


def test_build_subset_db_appends_custom_refs(tmp_path, monkeypatch, caplog):
    calls = []
    _patch_extraction(monkeypatch, _heavy_taxon_entries(), calls)
    custom = tmp_path / "panel_refs.fa"
    custom.write_text(
        ">AY036084.1_[0:585]_RC|taxid:100 sub-region\nACGT\nACGT\n"
        ">AB000001.1|taxid:100 already extracted\nGGGG\n"
        ">NO_TAXID_REF description only\nCCCC\n"
        ">PANEL_ONLY taxid=200\nTTTT\n",
        encoding="utf-8",
    )
    with caplog.at_level(logging.WARNING, logger="fillet.builddb"):
        result = build_subset_db(
            taxids=["100", "200"], nodes_path="unused", blast_db_dir="unused",
            output_prefix=tmp_path / "subset", expand_descendants=False, verbose=False,
            max_seqs_per_taxon=20, priority_accessions=["AY036084.1_[0:585]_RC"],
            custom_ref_fastas=[custom],
        )
    text = (tmp_path / "subset.extracted.fa").read_text()
    assert ">AY036084.1_[0:585]_RC|taxid:100\nACGTACGT\n" in text
    assert ">PANEL_ONLY|taxid:200\nTTTT\n" in text
    assert text.count(">AB000001.1|") == 1
    assert "NO_TAXID_REF" not in text
    assert result["n_custom_sequences"] == 2
    # The custom record satisfies its own source hint: not reported missing.
    assert result["priority_missing"] == []
    assert "without a taxid" in caplog.text


# ---------------------------------------------------------------------------
# run_bait_eval wiring
# ---------------------------------------------------------------------------

def _make_taxonomy():
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "2": Taxon("2", "1", "superkingdom", "Bacteria"),
        "20": Taxon("20", "2", "genus", "Escherichia"),
        "2000": Taxon("2000", "20", "species", "Escherichia coli"),
        "2759": Taxon("2759", "1", "superkingdom", "Eukaryota"),
        "33208": Taxon("33208", "2759", "kingdom", "Metazoa"),
        "9000": Taxon("9000", "33208", "family", "Ursidae"),
        "9999": Taxon("9999", "9000", "species", "Target bear"),
        "9998": Taxon("9998", "9000", "species", "Sister bear"),
    }
    return Taxonomy(taxa)


def _write_nodes_dmp(path, taxonomy):
    lines = [f"{tid}\t|\t{t.parent}\t|\t{t.rank}\t|\t{tid}\t|\n" for tid, t in taxonomy.taxa.items()]
    path.write_text("".join(lines), encoding="utf-8")


def test_run_bait_eval_passes_source_accessions_and_warns_when_missing(tmp_path, monkeypatch, capsys):
    tax = _make_taxonomy()
    nodes_dmp = tmp_path / "nodes.dmp"
    _write_nodes_dmp(nodes_dmp, tax)
    bait_fasta = tmp_path / "baits.fa"
    bait_fasta.write_text(">NC_020324.1|b1|pos1-80\n" + "A" * 80 + "\n"
                          ">OX122912.1_pos1-80\n" + "C" * 80 + "\n", encoding="utf-8")
    targets = tmp_path / "targets.tsv"
    targets.write_text("ref_hint\ttaxid\nNC_020324.1\t9999\nOX122912.1\t9999\n", encoding="utf-8")
    custom = tmp_path / "panel.fa"
    custom.write_text(">NC_020324.1|taxid:9999\nACGT\n", encoding="utf-8")
    captured = {}

    def _fake_build_subset_db(*, output_prefix, **kwargs):
        captured.update(kwargs)
        return {"n_taxids": 1, "n_sequences": 0, "output_prefix": str(output_prefix),
                "fasta": "unused", "priority_missing": ["OX122912"], "n_custom_sequences": 1}

    def _fake_align(*, output, **kwargs):
        output.write_text("")

    monkeypatch.setattr("fillet.krakenutils.screen_reads",
                        lambda **kw: ({"9999"}, tmp_path / "r.txt", "krakenuniq", None))
    monkeypatch.setattr("fillet.builddb.build_subset_db", _fake_build_subset_db)
    monkeypatch.setattr("fillet.baiteval.run_chunked_alignment", _fake_align)

    rows = run_bait_eval(
        bait_fasta, taxonomy=tax, config=load_config(None), workdir=tmp_path / "wd",
        kraken_db="unused", blast_db_dir="unused", nodes_path=str(nodes_dmp),
        target_taxa_file=targets, verbose=False, custom_ref_fastas=[custom],
    )
    assert sorted(captured["priority_accessions"]) == ["NC_020324.1", "OX122912.1"]
    assert captured["max_seqs_per_taxon"] == 20
    assert captured["custom_ref_fastas"] == [custom]
    assert len(rows) == 2
    err = capsys.readouterr().err
    assert "WARNING" in err and "OX122912" in err


def test_cli_bait_eval_custom_ref_fasta_flag():
    from fillet.cli import build_parser

    base = ["bait-eval", "baits.fa", "--kraken-db", "k", "--blast-db-dir", "b",
            "--nodes", "n", "--names", "m", "--outdir", "o"]
    args = build_parser().parse_args(base)
    assert args.custom_ref_fasta is None
    args = build_parser().parse_args(base + ["--custom-ref-fasta", "a.fa", "b.fa"])
    assert args.custom_ref_fasta == ["a.fa", "b.fa"]


# ---------------------------------------------------------------------------
# End-to-end with real makeblastdb/blastdbcmd/lastdb/lastal on a tiny DB:
# the source record is #25 of its taxid, behind 24 unrelated same-taxid decoys.
# ---------------------------------------------------------------------------

_HAVE_TOOLS = all(shutil.which(t) for t in ("makeblastdb", "blastdbcmd", "lastdb", "lastal", "maf-convert"))


@pytest.mark.skipif(not _HAVE_TOOLS, reason="BLAST+/LAST tools not on PATH")
def test_run_bait_eval_source_record_beyond_cap_end_to_end(tmp_path, monkeypatch):
    rng = random.Random(7)

    def rnd(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    source = rnd(240)
    records = [(f"AB{i:06d}.1", rnd(240)) for i in range(1, 25)] + [("OZ374167.1", source)]
    refs_fa = tmp_path / "refs.fa"
    refs_fa.write_text("".join(f">{acc}\n{seq}\n" for acc, seq in records), encoding="utf-8")
    taxid_map = tmp_path / "taxid_map.txt"
    taxid_map.write_text("".join(f"{acc} 9999\n" for acc, _ in records), encoding="utf-8")
    blast_db_dir = tmp_path / "blastdb_dir"
    blast_db_dir.mkdir()
    subprocess.run(
        ["makeblastdb", "-in", str(refs_fa), "-dbtype", "nucl", "-parse_seqids",
         "-taxid_map", str(taxid_map), "-out", str(blast_db_dir / "nt")],
        check=True, capture_output=True,
    )
    bait_fasta = tmp_path / "baits.fa"
    bait_fasta.write_text(f">OZ374167.1|b1|pos1-80\n{source[:80]}\n", encoding="utf-8")
    targets = tmp_path / "targets.tsv"
    targets.write_text("ref_hint\ttaxid\nOZ374167.1\t9999\n", encoding="utf-8")
    tax = _make_taxonomy()
    nodes_dmp = tmp_path / "nodes.dmp"
    _write_nodes_dmp(nodes_dmp, tax)
    monkeypatch.setattr("fillet.krakenutils.screen_reads",
                        lambda **kw: ({"9999"}, tmp_path / "r.txt", "krakenuniq", None))

    rows = run_bait_eval(
        bait_fasta, taxonomy=tax, config=load_config(None), workdir=tmp_path / "wd",
        kraken_db="unused", blast_db_dir=str(blast_db_dir), nodes_path=str(nodes_dmp),
        target_taxa_file=targets, threads=2, chunk_size=10, verbose=False,
        max_seqs_per_taxon=20,
    )
    extracted = _names(tmp_path / "wd" / "subset_last_db" / "bait_eval.extracted.fa")
    assert "OZ374167.1" in extracted
    assert len(extracted) == 21
    assert rows[0].best_target_score > 0
    assert rows[0].recommendation != "target_unresolved"
