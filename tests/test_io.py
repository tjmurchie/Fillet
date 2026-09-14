"""Tests for fillet.io — currently just iter_maf_query_ids().

(fillet.io's other functions -- Hit, iter_last_maf_hits, iter_blast_hits,
read_fasta_records, group_hits_by_read, write_tsv -- are already exercised
indirectly through tests/test_deconvolution.py, tests/test_align.py, and
tests/test_relic_lca.py; this file is for io.py functions that don't yet
have a natural home elsewhere.)
"""
from __future__ import annotations

from pathlib import Path

from fillet.io import iter_maf_query_ids


def _write_maf(tmp_path: Path, content: str) -> Path:
    p = tmp_path / "test.maf"
    p.write_text(content, encoding="utf-8")
    return p


def test_iter_maf_query_ids_basic(tmp_path):
    content = (
        "# LAST version mock\n"
        "a score=200\n"
        "s ref1|taxid:9606 0 10 + 100 ACGTACGTAC\n"
        "s r1 0 10 + 12 ACGTACGTAC\n"
        "\n"
        "a score=150\n"
        "s ref2|taxid:9615 0 10 + 100 TTTTGGGGCC\n"
        "s r2 0 10 + 12 TTTTGGGGCC\n"
        "\n"
    )
    p = _write_maf(tmp_path, content)
    assert list(iter_maf_query_ids(p)) == ["r1", "r2"]


def test_iter_maf_query_ids_no_trailing_blank_line(tmp_path):
    # File does not end with a blank line -- the final block must still flush.
    content = (
        "a score=200\n"
        "s ref1|taxid:9606 0 10 + 100 ACGTACGTAC\n"
        "s r1 0 10 + 12 ACGTACGTAC\n"
    )
    p = _write_maf(tmp_path, content)
    assert list(iter_maf_query_ids(p)) == ["r1"]


def test_iter_maf_query_ids_multiple_blocks_same_read(tmp_path):
    # A read with >1 alignment block yields its id once per block -- dedup
    # (e.g. via set()) is the caller's job, matching how reconcile_counts
    # uses this to count DISTINCT reads, not distinct blocks.
    content = (
        "a score=200\n"
        "s ref1|taxid:9606 0 10 + 100 ACGTACGTAC\n"
        "s r1 0 10 + 12 ACGTACGTAC\n"
        "\n"
        "a score=100\n"
        "s ref2|taxid:9615 0 10 + 100 TTTTGGGGCC\n"
        "s r1 5 5 + 12 GGGCC\n"
        "\n"
    )
    p = _write_maf(tmp_path, content)
    assert list(iter_maf_query_ids(p)) == ["r1", "r1"]
    assert len(set(iter_maf_query_ids(p))) == 1


def test_iter_maf_query_ids_counts_taxid_unresolvable_blocks():
    # This is the whole point of the function existing separately from
    # iter_last_maf_hits: a block whose subject has no resolvable taxid is
    # silently skipped by iter_last_maf_hits (see io.py's docstring), but it
    # DID get an alignment attempt and must still count toward n_in_maf for
    # the reconciliation invariant to correctly distinguish "never aligned"
    # from "aligned but taxid-unresolved" (plan Part 1.2(f)).
    import tempfile
    content = (
        "a score=200\n"
        "s some_subject_with_no_taxid_token 0 10 + 100 ACGTACGTAC\n"
        "s r1 0 10 + 12 ACGTACGTAC\n"
        "\n"
    )
    with tempfile.NamedTemporaryFile("w", suffix=".maf", delete=False) as f:
        f.write(content)
        path = f.name
    try:
        from fillet.io import iter_last_maf_hits
        assert list(iter_last_maf_hits(path)) == []  # confirms the premise
        assert list(iter_maf_query_ids(path)) == ["r1"]
    finally:
        Path(path).unlink()


def test_iter_maf_query_ids_ignores_incomplete_block(tmp_path):
    # A block with only one 's' line (e.g. an unmapped query LAST still logs)
    # has no query line to extract and must not raise or yield.
    content = (
        "a score=0\n"
        "s ref1|taxid:9606 0 10 + 100 ACGTACGTAC\n"
        "\n"
        "a score=200\n"
        "s ref2|taxid:9606 0 10 + 100 ACGTACGTAC\n"
        "s r1 0 10 + 12 ACGTACGTAC\n"
        "\n"
    )
    p = _write_maf(tmp_path, content)
    assert list(iter_maf_query_ids(p)) == ["r1"]


def test_iter_maf_query_ids_empty_file(tmp_path):
    p = _write_maf(tmp_path, "")
    assert list(iter_maf_query_ids(p)) == []


def test_iter_last_maf_hits_skips_mismatched_alignment_length_block(tmp_path):
    """A truncated/corrupted MAF file (e.g. lastal killed mid-write) can leave
    a block whose two 's' lines both still parse as valid 7-field MAF lines
    but whose trailing alignment-text fields differ in length. This used to
    crash the whole generator with an uncaught AssertionError from
    _pident_from_alignment(); it must instead be skipped like any other
    malformed block, and later well-formed blocks in the same file must still
    be yielded."""
    from fillet.io import iter_last_maf_hits

    content = (
        "a score=100\n"
        "s ref1|taxid:9606 100 20 + 1000 ACGTACGTACGTACGTACGT\n"
        "s r1 0 15 + 20 ACGTACGTACGTACG\n"
        "\n"
        "a score=200\n"
        "s ref2|taxid:9615 0 10 + 100 ACGTACGTAC\n"
        "s r2 0 10 + 12 ACGTACGTAC\n"
        "\n"
    )
    p = _write_maf(tmp_path, content)
    hits = list(iter_last_maf_hits(p))
    assert [h.read_id for h in hits] == ["r2"]
