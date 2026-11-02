"""Tests for fillet.damage_recovery -- post-hoc soft-clip recovery for aDNA damage
assessment (RELIC-LCA holistic-fix, Cluster 3).

Coordinate math and the two required safety mechanisms are covered here with fast,
deterministic, mocked-subprocess tests (no real BLAST DB required, matching this
codebase's existing blastdbcmd-test convention -- see TestExtractSequencesBlastdbcmd in
test_builddb.py). A SEPARATE real-DB end-to-end verification (plus strand, minus strand,
both safety mechanisms, all checked against independently-computed ground truth) was run
against the real production NT BLAST DB and is logged in
/tmp/cluster3_damage_recovery_implementation_log.md -- reproduced here as an optional
skip-if-unavailable integration test (TestRealBlastDB) so the real-data guarantee stays
checked by CI on any host that has the DB, without making it a hard requirement.
"""
from __future__ import annotations

import os
import shutil
import subprocess
from unittest.mock import MagicMock, patch

import pytest

from fillet.damage_recovery import (
    FlankRequest,
    FlankRecoverer,
    RecoveryResult,
    compute_flank_requests,
    fetch_flanks,
    recover_columns,
    _other_mismatches,
    _parse_fasta_records,
)
from fillet.io import Hit


def _hit(**kwargs) -> Hit:
    base = dict(
        read_id="r1", subject_id="ACC1.1|taxid:999", taxid="999",
        bitscore=100.0, evalue=1e-20, pident=99.0, aln_len=30,
        qstart=6, qend=35, qlen=40,
        sstart=101, send=130, slen=1000,
        qseq="A" * 30, sseq="A" * 30,
        query_strand="+",
    )
    base.update(kwargs)
    return Hit(**base)


class TestComputeFlankRequests:
    def test_plus_strand_both_clips(self):
        h = _hit(qstart=6, qend=35, qlen=40, sstart=101, send=130, query_strand="+")
        req5, req3 = compute_flank_requests(h, max_clip=5)
        assert req5 == FlankRequest("ACC1.1", 96, 100, "plus")   # left=5, sstart-5..sstart-1
        assert req3 == FlankRequest("ACC1.1", 131, 135, "plus")  # right=5, send+1..send+5

    def test_minus_strand_both_clips(self):
        h = _hit(qstart=6, qend=35, qlen=40, sstart=101, send=130, query_strand="-")
        req5, req3 = compute_flank_requests(h, max_clip=5)
        # left=5 -> (send+1)-(send+left) minus; right=5 -> (sstart-right)-(sstart-1) minus
        assert req5 == FlankRequest("ACC1.1", 131, 135, "minus")
        assert req3 == FlankRequest("ACC1.1", 96, 100, "minus")

    def test_no_clip_returns_none(self):
        h = _hit(qstart=1, qend=40, qlen=40)
        req5, req3 = compute_flank_requests(h, max_clip=5)
        assert req5 is None and req3 is None

    def test_clip_exceeding_cap_returns_none_for_that_side(self):
        h = _hit(qstart=9, qend=35, qlen=40)  # left=8 > cap
        req5, req3 = compute_flank_requests(h, max_clip=5)
        assert req5 is None
        assert req3 is not None

    def test_non_last_hit_no_query_strand_returns_none(self):
        h = _hit(qstart=6, qend=35, qlen=40, query_strand=None)
        req5, req3 = compute_flank_requests(h, max_clip=5)
        assert req5 is None and req3 is None

    def test_out_of_bounds_range_rejected(self):
        # 5' clip would need reference position < 1
        h = _hit(qstart=4, qend=35, qlen=40, sstart=2, send=32, query_strand="+")
        req5, req3 = compute_flank_requests(h, max_clip=5)
        assert req5 is None  # sstart-left = 2-3 = -1, invalid
        h2 = _hit(qstart=6, qend=39, qlen=40, sstart=990, send=1019, slen=1000, query_strand="+")
        req5b, req3b = compute_flank_requests(h2, max_clip=5)
        assert req3b is None  # send+right = 1019+1 = 1020 > slen=1000

    def test_missing_coordinate_fields_returns_none(self):
        h = _hit(qstart=None)
        req5, req3 = compute_flank_requests(h, max_clip=5)
        assert req5 is None and req3 is None


class TestExpectedHeaderToken:
    def test_plus(self):
        r = FlankRequest("ACC1.1", 96, 100, "plus")
        assert r.expected_header_token() == "ACC1.1:96-100"

    def test_minus(self):
        r = FlankRequest("ACC1.1", 96, 100, "minus")
        assert r.expected_header_token() == "ACC1.1:c100-96"

    def test_entry_batch_line(self):
        r = FlankRequest("ACC1.1", 96, 100, "minus")
        assert r.entry_batch_line() == "ACC1.1 96-100 minus"


class TestParseFastaRecords:
    def test_single_record(self):
        text = ">ACC1.1:96-100 some description\nACGTA\n"
        recs = list(_parse_fasta_records(text))
        assert recs == [("ACC1.1:96-100 some description", "ACGTA")]

    def test_multi_line_sequence(self):
        text = ">ACC1.1:96-100 x\nACG\nTA\n"
        recs = list(_parse_fasta_records(text))
        assert recs == [("ACC1.1:96-100 x", "ACGTA")]

    def test_multiple_records(self):
        text = ">A:1-2 x\nAC\n>B:c5-3 y\nGGG\n"
        recs = list(_parse_fasta_records(text))
        assert recs == [("A:1-2 x", "AC"), ("B:c5-3 y", "GGG")]


class TestFetchFlanks:
    def test_empty_requests_returns_empty(self):
        assert fetch_flanks("blastdbcmd", "nt", [], {}) == {}

    def test_successful_batch(self, tmp_path):
        req1 = FlankRequest("ACC1.1", 96, 100, "plus")
        req2 = FlankRequest("ACC1.1", 96, 100, "minus")
        stdout = (
            ">ACC1.1:96-100 desc one\nACGTA\n"
            ">ACC1.1:c100-96 desc one\nTACGT\n"
        )
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result) as m:
            out = fetch_flanks("blastdbcmd", "nt", [req1, req2], {"BLASTDB": "/x"})
        assert out == {req1.key: "ACGTA", req2.key: "TACGT"}
        # confirm the entry_batch file was passed with the right db/binary
        args = m.call_args[0][0]
        assert args[0] == "blastdbcmd"
        assert "-entry_batch" in args
        assert "-db" in args and "nt" in args

    def test_deduplicates_identical_requests(self):
        req1 = FlankRequest("ACC1.1", 96, 100, "plus")
        stdout = ">ACC1.1:96-100 desc\nACGTA\n"
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result) as m:
            fetch_flanks("blastdbcmd", "nt", [req1, req1, req1], {})
        # entry_batch file should only have been written once (one unique request)
        # -- checked indirectly: subprocess.run called exactly once.
        assert m.call_count == 1

    def test_out_of_range_fallback_record_is_rejected(self):
        """blastdbcmd's dangerous out-of-range behavior: returns the WHOLE sequence
        under a bare (no-range) defline. Must be dropped, not mistaken for a flank."""
        req1 = FlankRequest("ACC1.1", 999999, 999999, "plus")
        stdout = ">ACC1.1 full sequence description\n" + "A" * 500 + "\n"
        mock_result = MagicMock(stdout=stdout, stderr="Error", returncode=1)
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            out = fetch_flanks("blastdbcmd", "nt", [req1], {})
        assert out == {}

    def test_length_mismatch_record_is_rejected(self):
        req1 = FlankRequest("ACC1.1", 96, 100, "plus")  # expects 5bp
        stdout = ">ACC1.1:96-100 desc\nACG\n"  # only 3bp returned -- inconsistent
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            out = fetch_flanks("blastdbcmd", "nt", [req1], {})
        assert out == {}

    def test_timeout_returns_empty_not_raises(self):
        req1 = FlankRequest("ACC1.1", 96, 100, "plus")
        with patch(
            "fillet.damage_recovery.subprocess.run",
            side_effect=subprocess.TimeoutExpired(cmd="blastdbcmd", timeout=1.0),
        ):
            out = fetch_flanks("blastdbcmd", "nt", [req1], {}, timeout=1.0)
        assert out == {}

    def test_missing_binary_returns_empty_not_raises(self):
        req1 = FlankRequest("ACC1.1", 96, 100, "plus")
        with patch("fillet.damage_recovery.subprocess.run", side_effect=OSError("not found")):
            out = fetch_flanks("blastdbcmd_missing", "nt", [req1], {})
        assert out == {}

    def test_wrong_accession_correct_range_record_is_rejected(self):
        """Regression test for the accession-identity guard (fix-round item 2, Opus
        caveat C) -- this is the ONLY thing that catches the "wrong record resolved"
        failure class both adversarial reviews found LIVE in the real production NT
        BLAST DB (e.g. ``blastdbcmd -entry OR863395.1`` returning an unrelated fish
        mRNA record for an accession not even in the DB; ``NC_042243.1`` resolving to
        a bird mRNA). Before this test, the guard had ZERO regression protection --
        Opus proved this by weakening it to match on the range suffix alone (ignoring
        the accession) and finding every existing test still passed.

        Here: a request for ``ACC1.1:96-100`` gets back a record that is CORRECTLY
        ranged and CORRECT length for its own range, but under a DIFFERENT accession
        (``OTHERACC.1``) -- i.e. the length check alone does NOT catch this shape (the
        wrong record genuinely has the right length for the range IT reports), only
        the accession/token identity match does. Must be rejected (empty result for
        that request), never silently spliced in as if it were ACC1.1's own flank.
        """
        req1 = FlankRequest("ACC1.1", 96, 100, "plus")
        stdout = ">OTHERACC.1:96-100 desc\nACGTA\n"
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            out = fetch_flanks("blastdbcmd", "nt", [req1], {})
        assert out == {}

    def test_secondary_defline_merged_identical_sequence_is_recovered(self):
        """Completeness fix (fix-round item 4 / polish-round item 1): NCBI's NT
        database deduplicates identical sequences under one OID with multiple
        deflines -- only the PRIMARY accession's sub-defline carries the requested
        range token, so a request for a SECONDARY accession previously came back with
        no primary-token match and was silently dropped, even though the returned
        bases genuinely are that accession's own flank too (real, confirmed shape,
        see module docstring / _split_multi_defline -- real accession KX278580.1
        stored under the same OID as JF314428.1/JF314429.1/JF314430.1). The matcher
        parses the ACTUAL (accession, start, stop, strand) off the PRIMARY token
        (``JF314428.1:10-15`` here) and accepts the secondary KX278580.1 request only
        because its own requested range/strand EXACTLY equals that.
        """
        req1 = FlankRequest("KX278580.1", 10, 15, "plus")
        stdout = (
            ">JF314428.1:10-15 Spermophilus parryii voucher ... cytochrome b gene "
            ">JF314429.1 Spermophilus parryii voucher ... cytochrome b gene "
            ">JF314430.1 Spermophilus parryii voucher ... cytochrome b gene "
            ">KX278580.1 Urocitellus parryii leucostictus isolate ... cytochrome b gene\n"
            "ATCCGC\n"
        )
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            out = fetch_flanks("blastdbcmd", "nt", [req1], {})
        assert out == {req1.key: "ATCCGC"}

    def test_secondary_defline_disambiguated_by_range_not_by_uniqueness(self):
        """Polish-round item 1 (Fable's superior fix, replacing the old fix-round's
        "exactly one same-length candidate" guard): two PENDING requests for the same
        secondary accession share the same expected LENGTH but have DIFFERENT ranges.
        The old length-only guard could not tell them apart and dropped BOTH
        (needlessly conservative -- both reviewers measured this as the dominant
        real-data cause of ~90%+ of the merged-identical completeness gap staying
        unresolved). The new matcher parses the ACTUAL range straight off the primary
        token and requires EXACT equality, so it correctly resolves the ONE request
        whose own range genuinely matches what's being returned, and correctly
        rejects the other (its bases are NOT what's on this record) -- disambiguated
        by range, never guessed by length alone."""
        req_true = FlankRequest("KX278580.1", 10, 15, "plus")     # length 6, matches primary's 10-15
        req_wrong = FlankRequest("KX278580.1", 100, 105, "plus")  # also length 6, but NOT this record's range
        stdout = (
            ">JF314428.1:10-15 desc >KX278580.1 desc\n"
            "ATCCGC\n"
        )
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            out = fetch_flanks("blastdbcmd", "nt", [req_true, req_wrong], {})
        assert out == {req_true.key: "ATCCGC"}

    def test_secondary_defline_same_range_opposite_strand_disambiguated(self):
        """Same accession, same LENGTH, same forward-strand range, but requested on
        OPPOSITE strands -- length-only matching could never tell these apart (real
        limitation both reviews measured on real data: "lengths 1..5 on both strands
        -> all dropped"). Range+strand equality correctly resolves only the strand
        that's actually being returned (plus, per the primary token's un-prefixed
        ``JF314428.1:10-15``) and rejects the other."""
        req_plus = FlankRequest("KX278580.1", 10, 15, "plus")
        req_minus = FlankRequest("KX278580.1", 10, 15, "minus")
        stdout = (
            ">JF314428.1:10-15 desc >KX278580.1 desc\n"
            "ATCCGC\n"
        )
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            out = fetch_flanks("blastdbcmd", "nt", [req_plus, req_minus], {})
        assert out == {req_plus.key: "ATCCGC"}

    def test_secondary_defline_cross_request_wrong_range_hole_closed(self):
        """Fable's dormant cross-request hole (polish-round item 1's secondary
        purpose, mocked -- not exploitable on the real production DB today since all
        9 known real wrong-OID targets have zero secondaries, but a real gap in the
        OLD guard's reasoning): a request X mis-resolves to a wrong record (X's own
        accession absent from the returned defline blob at all -- a separate, known
        NT-database integrity issue), and that wrongly-returned record happens to be
        a merged record whose secondary Y is ALSO pending with a MATCHING LENGTH but
        a DIFFERENT range than what the record actually contains. The OLD "exactly
        one same-length candidate" guard would have accepted Y (sole same-length
        candidate). The new range+strand-equality matcher correctly rejects it: Y's
        own requested range (500-502) does not equal the primary token's actual
        range (100-102), so nothing is spliced in for Y -- X itself is also never
        matched (its own accession isn't on this record at all)."""
        x = FlankRequest("MG450794.1", 100, 102, "plus")   # mis-resolves elsewhere; length 3
        y = FlankRequest("ACCY.1", 500, 502, "plus")        # pending, ALSO length 3
        stdout = ">XM_023930244.1:100-102 PREDICTED: unrelated mRNA >ACCY.1 some merged secondary\nACG\n"
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            out = fetch_flanks("blastdbcmd", "nt", [x, y], {})
        assert out == {}

    def test_secondary_defline_two_accessions_matching_same_range_both_resolve(self):
        """Two DIFFERENT secondary accessions of the same merged OID, each with a
        pending request for the EXACT range/strand actually being returned -- not
        ambiguous (NT's merge guarantees byte-identical sequence for every accession
        sharing the OID, so both are correctly the record's own flank too); both must
        resolve to the same bases. Demonstrates genuine ambiguity cannot arise under
        range+strand-equality matching: a request's (accession, start, stop, strand)
        key is already unique per pending request, so at most one candidate per
        accession can ever equal a given actual range/strand -- multiple ACCESSIONS
        matching the same range is a legitimate multi-way merge hit, not ambiguity."""
        a = FlankRequest("JF314429.1", 10, 15, "plus")
        b = FlankRequest("KX278580.1", 10, 15, "plus")
        stdout = (
            ">JF314428.1:10-15 desc >JF314429.1 desc >KX278580.1 desc\n"
            "ATCCGC\n"
        )
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            out = fetch_flanks("blastdbcmd", "nt", [a, b], {})
        assert out == {a.key: "ATCCGC", b.key: "ATCCGC"}

    def test_partial_batch_failure_still_returns_good_records(self):
        """One bad accession in the batch (nonzero exit) must not lose the OTHER
        records that DID come back on stdout."""
        req1 = FlankRequest("ACC1.1", 96, 100, "plus")
        stdout = ">ACC1.1:96-100 desc\nACGTA\n"
        mock_result = MagicMock(
            stdout=stdout, stderr="Error: [blastdbcmd] Skipped BADACC", returncode=1,
        )
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            out = fetch_flanks("blastdbcmd", "nt", [req1], {})
        assert out == {req1.key: "ACGTA"}


class TestOtherMismatches:
    def test_all_matches_zero(self):
        assert _other_mismatches("ACG", "ACG", "5p") == 0

    def test_damage_permitted_5p_not_counted(self):
        # ref C, query T at 5' end is damage-permitted
        assert _other_mismatches("T", "C", "5p") == 0

    def test_damage_permitted_3p_not_counted(self):
        assert _other_mismatches("A", "G", "3p") == 0

    def test_same_substitution_not_exempt_on_wrong_terminus(self):
        # ref C -> query T is only exempt for the 5' terminus, not 3'
        assert _other_mismatches("T", "C", "3p") == 1

    def test_other_substitution_counted(self):
        assert _other_mismatches("G", "A", "5p") == 1

    def test_ambiguous_base_skipped(self):
        assert _other_mismatches("N", "C", "5p") == 0
        assert _other_mismatches("T", "N", "5p") == 0


class TestRecoverColumns:
    def test_no_qseq_returns_unchanged(self):
        h = _hit(qseq="", sseq="")
        r = recover_columns(h, "A" * 40, {}, max_clip=5)
        assert r.qseq_ext == "" and r.sseq_ext == "" and not r.changed

    def test_full_recovery_plus_strand(self):
        h = _hit(qstart=4, qend=33, qlen=35, sstart=101, send=130, query_strand="+",
                  qseq="A" * 30, sseq="A" * 30)
        read = "CCC" + "A" * 30 + "GG"   # left=3, right=2
        req5, req3 = compute_flank_requests(h, max_clip=5)
        cache = {req5.key: "CCC", req3.key: "GG"}
        r = recover_columns(h, read, cache, max_clip=5, max_other_mismatches=1)
        assert r.qseq_ext == "CCC" + "A" * 30 + "GG"
        assert r.sseq_ext == "CCC" + "A" * 30 + "GG"
        assert r.recovered_left == 3 and r.recovered_right == 2
        assert r.changed

    def test_missing_cache_entry_falls_back(self):
        h = _hit(qstart=4, qend=33, qlen=35, sstart=101, send=130, query_strand="+",
                  qseq="A" * 30, sseq="A" * 30)
        read = "CCC" + "A" * 30 + "GG"
        r = recover_columns(h, read, {}, max_clip=5, max_other_mismatches=1)
        assert r.qseq_ext == h.qseq and r.sseq_ext == h.sseq
        assert not r.changed

    def test_identity_check_rejects_implausible_flank(self):
        h = _hit(qstart=4, qend=33, qlen=35, sstart=101, send=130, query_strand="+",
                  qseq="A" * 30, sseq="A" * 30)
        read = "CCC" + "A" * 30 + "GG"
        req5, req3 = compute_flank_requests(h, max_clip=5)
        # Cache holds an implausible 5' flank: read has "CCC" but ref flank is "TTT"
        # (3 mismatches, none damage-permitted for the 5' terminus -> reject)
        cache = {req5.key: "TTT", req3.key: "GG"}
        r = recover_columns(h, read, cache, max_clip=5, max_other_mismatches=1)
        assert r.recovered_left == 0   # rejected
        assert r.recovered_right == 2  # 3' side still fine (no mismatch)
        assert r.qseq_ext == "A" * 30 + "GG"
        assert r.sseq_ext == "A" * 30 + "GG"

    def test_damage_consistent_mismatch_is_tolerated(self):
        h = _hit(qstart=2, qend=31, qlen=31, sstart=101, send=130, query_strand="+",
                  qseq="A" * 30, sseq="A" * 30)
        read = "T" + "A" * 30  # left=1; true ref base is C, read shows T (C->T, damage)
        req5, req3 = compute_flank_requests(h, max_clip=5)
        cache = {req5.key: "C"}
        r = recover_columns(h, read, cache, max_clip=5, max_other_mismatches=0)
        assert r.recovered_left == 1
        assert r.qseq_ext == "T" + "A" * 30
        assert r.sseq_ext == "C" + "A" * 30

    def test_length_cap_excludes_long_clip_from_splicing(self):
        h = _hit(qstart=9, qend=38, qlen=40, sstart=101, send=130, query_strand="+",
                  qseq="A" * 30, sseq="A" * 30)  # left=8
        read = "C" * 8 + "A" * 30 + "GG"
        r = recover_columns(h, read, {}, max_clip=5, max_other_mismatches=1)
        assert r.recovered_left == 0
        assert r.qseq_ext == h.qseq


class TestFlankRecovererBatching:
    def test_prefetch_then_recover_end_to_end(self):
        h1 = _hit(read_id="r1", qstart=4, qend=33, qlen=35, sstart=101, send=130,
                   query_strand="+", qseq="A" * 30, sseq="A" * 30, bitscore=50.0)
        h2 = _hit(read_id="r2", qstart=4, qend=33, qlen=35, sstart=101, send=130,
                   query_strand="+", qseq="A" * 30, sseq="A" * 30, bitscore=10.0)
        seq1 = "CCC" + "A" * 30 + "GG"
        seq2 = "TTT" + "A" * 30 + "GG"
        stdout = (
            ">ACC1.1:98-100 d\nCCC\n"
            ">ACC1.1:131-132 d\nGG\n"
        )
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        rec = FlankRecoverer(
            blastdbcmd_bin="blastdbcmd", db_name="nt", blast_db_dir="/x", max_clip=5,
        )
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            rec.prefetch_batch([("r1", [h1], seq1), ("r2", [h2], seq2)])
        r1 = rec.recover(h1, seq1)
        assert r1.recovered_left == 3 and r1.recovered_right == 2
        assert r1.qseq_ext == seq1

    def test_prefetch_batch_dense_tiling_denominator_is_deduped(self):
        """Polish-round item 2 (Opus's exact fix): 3 reads densely tiling the IDENTICAL
        reference locus (same accession/range/strand flank requests on both sides) with
        100% real resolution. Before this fix, ``n_requests`` counted raw pre-dedup
        request EVENTS (3 reads x 2 sides = 6) while ``n_resolved`` counted post-dedup
        UNIQUE keys (2) -- printing a --verbose resolution rate of 2/6 = 33.3% for a
        batch that is genuinely 100% resolved (Opus's own constructed minimal case).
        Deduping ``n_requests`` by request key before incrementing fixes this: both
        counters must now report the same 2 unique keys."""
        h1 = _hit(read_id="r1")
        h2 = _hit(read_id="r2")
        h3 = _hit(read_id="r3")
        seq = "CCCCC" + "A" * 30 + "GGGGG"
        stdout = (
            ">ACC1.1:96-100 d\nCCCCC\n"
            ">ACC1.1:131-135 d\nGGGGG\n"
        )
        mock_result = MagicMock(stdout=stdout, stderr="", returncode=0)
        rec = FlankRecoverer(
            blastdbcmd_bin="blastdbcmd", db_name="nt", blast_db_dir="/x", max_clip=5,
        )
        with patch("fillet.damage_recovery.subprocess.run", return_value=mock_result):
            rec.prefetch_batch([("r1", [h1], seq), ("r2", [h2], seq), ("r3", [h3], seq)])
        assert rec.n_resolved == 2
        assert rec.n_requests == 2  # NOT 6 (3 reads x 2 sides, pre-dedup event count)
        assert rec.n_resolved / rec.n_requests == 1.0

    def test_recover_without_prefetch_is_safe_noop(self):
        h1 = _hit(qstart=4, qend=33, qlen=35, sstart=101, send=130, query_strand="+",
                   qseq="A" * 30, sseq="A" * 30)
        seq1 = "CCC" + "A" * 30 + "GG"
        rec = FlankRecoverer(blastdbcmd_bin="blastdbcmd", db_name="nt", blast_db_dir="/x")
        r = rec.recover(h1, seq1)
        assert not r.changed
        assert r.qseq_ext == h1.qseq

    def test_best_bitscore_hit_picks_highest(self):
        h1 = _hit(read_id="r1", bitscore=10.0)
        h2 = _hit(read_id="r1", bitscore=99.0)
        rec = FlankRecoverer(blastdbcmd_bin="blastdbcmd", db_name="nt", blast_db_dir="/x")
        assert rec.best_bitscore_hit([h1, h2]) is h2

    def test_best_bitscore_hit_skips_hits_without_qseq(self):
        h1 = _hit(read_id="r1", bitscore=99.0, qseq="", sseq="")
        h2 = _hit(read_id="r1", bitscore=10.0)
        rec = FlankRecoverer(blastdbcmd_bin="blastdbcmd", db_name="nt", blast_db_dir="/x")
        assert rec.best_bitscore_hit([h1, h2]) is h2


@pytest.mark.skipif(
    not (shutil.which("blastdbcmd") and os.path.isdir(
        "/path/to/data/Working/databases/ncbi-nt-aDNA/blastdb/2026-06-11"
    )),
    reason="blastdbcmd binary or the real production NT BLAST DB is not available on this host",
)
class TestRealBlastDB:
    """Real-DB integration check -- reproduces the manual verification logged in
    /tmp/cluster3_damage_recovery_implementation_log.md. Ground truth for both plus and
    minus strand is built independently (a separate blastdbcmd -entry call + a from-
    scratch rc(), not reusing the module's own code) so this cannot pass by construction.
    """

    ACC = "X17276.1"
    DB_DIR = "/path/to/data/Working/databases/ncbi-nt-aDNA/blastdb/2026-06-11"
    COMP = str.maketrans("ACGTacgt", "TGCAtgca")

    @classmethod
    def _rc(cls, s):
        return s.translate(cls.COMP)[::-1]

    @classmethod
    def _env(cls):
        env = os.environ.copy()
        env["BLASTDB"] = cls.DB_DIR
        return env

    @classmethod
    def _full_sequence(cls):
        out = subprocess.run(
            ["blastdbcmd", "-db", "nt", "-entry", cls.ACC, "-outfmt", "%s"],
            capture_output=True, text=True, env=cls._env(), check=True,
        )
        return out.stdout.strip()

    def test_plus_and_minus_strand_against_independent_ground_truth(self):
        full = self._full_sequence()
        assert len(full) == 556

        # plus strand
        sstart, send, left, right = 101, 130, 3, 2
        qstart, qend = left + 1, left + 30
        qlen = qstart - 1 + 30 + right
        true_5 = full[sstart - 1 - left: sstart - 1]
        true_3 = full[send: send + right]
        h = _hit(
            subject_id=f"{self.ACC}|taxid:1", qstart=qstart, qend=qend, qlen=qlen,
            sstart=sstart, send=send, slen=len(full), query_strand="+",
            qseq=full[sstart - 1: send], sseq=full[sstart - 1: send],
        )
        read = true_5 + full[sstart - 1: send] + true_3
        req5, req3 = compute_flank_requests(h, max_clip=5)
        cache = fetch_flanks("blastdbcmd", "nt", [req5, req3], self._env())
        r = recover_columns(h, read, cache, max_clip=5, max_other_mismatches=1)
        assert r.sseq_ext == true_5 + h.sseq + true_3
        assert r.recovered_left == left and r.recovered_right == right

        # minus strand
        # NOTE (fix-round item 2, Opus caveat B): the ORIGINAL coordinates here
        # (sstart=201, send=240, left=4, right=3) produced a 5' flank of full[240:244]
        # == "CGCG" -- a reverse-complement PALINDROME (rc("CGCG") == "CGCG"). A
        # mutation that dropped minus-strand handling on the 5' side entirely (i.e.
        # requested the "+" strand instead of "-") would still return the SAME string
        # from blastdbcmd for that side, so this assertion could not, by itself,
        # distinguish correct minus-strand handling from broken (plus-strand) handling
        # on the 5' side -- only the 3' side (odd length, "GTG"/"CAC", not a palindrome)
        # was really being exercised. Moved to a nearby window (sstart=176, send=215)
        # whose 5' flank is NOT a palindrome, and added a runtime self-check so this
        # blind spot cannot be silently reintroduced by a future coordinate change.
        sstart, send, left, right = 176, 215, 4, 3
        qstart, qend = left + 1, left + 40
        qlen = qstart - 1 + 40 + right
        aligned_fwd = full[sstart - 1: send]
        true_5m = self._rc(full[send: send + left])
        true_3m = self._rc(full[sstart - 1 - right: sstart - 1])
        assert true_5m != self._rc(true_5m), (
            "5' minus-strand flank must NOT be a reverse-complement palindrome, else "
            "this test cannot distinguish correct minus-strand handling from broken "
            "(plus-strand) handling on the 5' side -- pick different coordinates"
        )
        assert true_3m != self._rc(true_3m), (
            "3' minus-strand flank must NOT be a reverse-complement palindrome either, "
            "for the same reason"
        )
        qseq_aligned = self._rc(aligned_fwd)
        read = true_5m + qseq_aligned + true_3m
        h2 = _hit(
            subject_id=f"{self.ACC}|taxid:1", qstart=qstart, qend=qend, qlen=qlen,
            sstart=sstart, send=send, slen=len(full), query_strand="-",
            qseq=qseq_aligned, sseq=qseq_aligned,
        )
        req5b, req3b = compute_flank_requests(h2, max_clip=5)
        cache2 = fetch_flanks("blastdbcmd", "nt", [req5b, req3b], self._env())
        r2 = recover_columns(h2, read, cache2, max_clip=5, max_other_mismatches=1)
        assert r2.sseq_ext == true_5m + qseq_aligned + true_3m
        assert r2.recovered_left == left and r2.recovered_right == right
