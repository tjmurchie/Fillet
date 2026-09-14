"""Tests for krakenutils report-parsing functions."""
from __future__ import annotations

import textwrap
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from fillet.krakenutils import (
    parse_krakenuniq_report,
    parse_kraken2_report,
    parse_krakenuniq_per_read,
    get_unclassified_fraction,
    find_screener,
    run_krakenuniq,
    run_kraken2,
    screen_reads,
)


# Minimal KrakenUniq ≥1.0 report snippet — columns are:
#   % reads  taxReads  kmers  dup  cov  taxID  rank  name
REPORT_HEADER = "%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\tname\n"

# Ground-truth squirrel rows (should always be included)
SCIURIDAE_ROW = "35.99\t20582\t1986\t7477\t30.8\t4.687e-05\t55153\tfamily\tSciuridae\n"
UROCITELLUS_ROW = "11.12\t6358\t3607\t1644\t36.9\t4.275e-04\t1141645\tgenus\tUrocitellus\n"
UROCITELLUS_PARRYII_ROW = "4.705\t2691\t2306\t586\t41.3\t1.535e-04\t9999\tspecies\tUrocitellus parryii\n"

# False-positive rows (conserved k-mers, should be filtered at default thresholds)
SILURUS_ROW = "0.2063\t118\t118\t9\t68.4\t9.399e-04\t30991\tspecies\tSilurus asotus\n"
SILURIDAE_ROW = "0.2063\t118\t0\t9\t68.4\t1.010e-04\t30989\tfamily\tSiluridae\n"
MESOPLODON_ROW = "0.003497\t2\t2\t23\t1.0\t1.413e-03\t48708\tspecies\tMesoplodon densirostris\n"
OCHOTONA_ROW = "0.008742\t5\t5\t25\t1.0\t4.484e-03\t130831\tspecies\tOchotona forresti\n"
SILUROIDEI_ROW = "0.2186\t125\t4\t27\t23.9\t3.024e-07\t1489793\tsuborder\tSiluroidei\n"


def _write_report(tmp_path: Path, *rows: str) -> Path:
    p = tmp_path / "test.krakenuniq.report.txt"
    p.write_text(REPORT_HEADER + "".join(rows), encoding="utf-8")
    return p


def test_default_filters_silurus(tmp_path):
    """Silurus asotus (9 unique k-mers, dup=68.4) must be excluded by default."""
    report = _write_report(tmp_path, SCIURIDAE_ROW, SILURUS_ROW)
    taxids = parse_krakenuniq_report(report)
    assert "30991" not in taxids   # Silurus asotus
    assert "55153" in taxids       # Sciuridae


def test_default_filters_siluridae_family(tmp_path):
    """Siluridae family row (same 9 k-mers) must also be excluded."""
    report = _write_report(tmp_path, SCIURIDAE_ROW, SILURIDAE_ROW)
    taxids = parse_krakenuniq_report(report)
    assert "30989" not in taxids   # Siluridae
    assert "55153" in taxids


def test_default_filters_ochotona_low_kmers(tmp_path):
    """Ochotona with 25 unique k-mers (below default 50) must be excluded."""
    report = _write_report(tmp_path, SCIURIDAE_ROW, OCHOTONA_ROW)
    taxids = parse_krakenuniq_report(report)
    assert "130831" not in taxids  # Ochotona forresti
    assert "55153" in taxids


def test_default_keeps_high_kmer_taxa(tmp_path):
    """Sciuridae, Urocitellus, and Urocitellus parryii must always pass."""
    report = _write_report(tmp_path, SCIURIDAE_ROW, UROCITELLUS_ROW, UROCITELLUS_PARRYII_ROW,
                           SILURUS_ROW, SILURIDAE_ROW, MESOPLODON_ROW)
    taxids = parse_krakenuniq_report(report)
    assert "55153" in taxids        # Sciuridae (7477 k-mers)
    assert "1141645" in taxids      # Urocitellus (1644 k-mers)
    assert "9999" in taxids         # U. parryii (586 k-mers)
    assert "30991" not in taxids    # Silurus (9 k-mers)
    assert "48708" not in taxids    # Mesoplodon (23 k-mers)


def test_min_unique_kmers_zero_includes_all(tmp_path):
    """min_unique_kmers=0 (legacy behaviour) keeps all taxa passing read threshold."""
    report = _write_report(tmp_path, SCIURIDAE_ROW, SILURUS_ROW, SILURIDAE_ROW,
                           MESOPLODON_ROW, OCHOTONA_ROW)
    taxids = parse_krakenuniq_report(report, min_unique_kmers=0)
    assert "30991" in taxids   # Silurus included when filter disabled
    assert "30989" in taxids   # Siluridae
    assert "55153" in taxids   # Sciuridae


def test_min_reads_still_applied(tmp_path):
    """Mesoplodon has only 2 reads — excluded by min_reads=5 even with min_unique_kmers=0."""
    report = _write_report(tmp_path, MESOPLODON_ROW)
    taxids = parse_krakenuniq_report(report, min_reads=5, min_unique_kmers=0)
    assert "48708" not in taxids


def test_max_dup_rate_filters_high_dup(tmp_path):
    """max_dup_rate=50 filters Silurus (dup=68.4) but keeps Sciuridae (dup=30.8)."""
    report = _write_report(tmp_path, SCIURIDAE_ROW, SILURUS_ROW)
    # min_unique_kmers=0 so Silurus passes the k-mer filter; max_dup_rate=50 catches it
    taxids = parse_krakenuniq_report(report, min_unique_kmers=0, max_dup_rate=50.0)
    assert "30991" not in taxids   # Silurus dup=68.4 > 50 — filtered
    assert "55153" in taxids       # Sciuridae dup=30.8 < 50 — kept


def test_max_dup_rate_strict_filters_squirrel(tmp_path):
    """max_dup_rate=20 also filters Sciuridae (dup=30.8 > 20): demonstrates threshold sensitivity."""
    report = _write_report(tmp_path, SCIURIDAE_ROW, SILURUS_ROW)
    taxids = parse_krakenuniq_report(report, min_unique_kmers=0, max_dup_rate=20.0)
    # Sciuridae has dup=30.8 which is > 20; Silurus dup=68.4 also > 20
    assert "55153" not in taxids   # Sciuridae filtered by strict dup threshold
    assert "30991" not in taxids   # Silurus also filtered


def test_max_dup_rate_none_no_limit(tmp_path):
    """max_dup_rate=None (default) imposes no dup-rate constraint."""
    report = _write_report(tmp_path, SCIURIDAE_ROW, UROCITELLUS_ROW)
    taxids = parse_krakenuniq_report(report, max_dup_rate=None)
    assert "55153" in taxids
    assert "1141645" in taxids


def test_header_row_skipped(tmp_path):
    """The % column-header row must not produce a taxid."""
    report = _write_report(tmp_path, SCIURIDAE_ROW)
    taxids = parse_krakenuniq_report(report)
    assert "%" not in taxids
    assert "reads" not in taxids


def test_taxid_zero_excluded(tmp_path):
    """Taxid 0 (unclassified root) must never appear in output."""
    unclassified_row = "48.11\t27523\t27523\t0\t0\t0.0\t0\tno rank\tunclassified\n"
    report = _write_report(tmp_path, unclassified_row, SCIURIDAE_ROW)
    taxids = parse_krakenuniq_report(report)
    assert "0" not in taxids
    assert "55153" in taxids


def test_combined_min_kmers_and_max_dup(tmp_path):
    """Both filters apply independently — a taxon must pass both to be included."""
    # Siluroidei: 27 k-mers (fails min_unique_kmers=50) AND dup=23.9 (fails max_dup=20)
    # Urocitellus: 1644 k-mers (passes) and dup=36.9 (fails max_dup_rate=35)
    report = _write_report(tmp_path, SILUROIDEI_ROW, UROCITELLUS_ROW, SCIURIDAE_ROW)
    taxids = parse_krakenuniq_report(report, min_unique_kmers=50, max_dup_rate=35.0)
    assert "1489793" not in taxids  # Siluroidei: fails both
    assert "1141645" not in taxids  # Urocitellus: dup=36.9 > 35 fails max_dup
    assert "55153" in taxids        # Sciuridae: 7477 k-mers, dup=30.8 < 35 — passes


# ---------------------------------------------------------------------------
# parse_kraken2_report
# ---------------------------------------------------------------------------

# Kraken2 report columns: %reads  cum_reads  direct_reads  rank_code  taxID  name
K2_HEADER = "% clade\treads\tdirect\trank\ttaxID\tname\n"
K2_UNCLASSIFIED = " 35.00\t20000\t20000\tU\t0\tunclassified\n"
K2_BISON_ROW = " 20.00\t11000\t8000\tS\t9180\tBison bison\n"
K2_BOV_ROW = "  5.00\t2800\t2000\tS\t9903\tBos taurus\n"
K2_LOW_ROW = "  0.01\t4\t4\tS\t9999\tRare taxon\n"


def _write_k2_report(tmp_path: Path, *rows: str) -> Path:
    p = tmp_path / "test.kraken2.report.txt"
    p.write_text(K2_HEADER + "".join(rows), encoding="utf-8")
    return p


def test_kraken2_basic_parse(tmp_path):
    report = _write_k2_report(tmp_path, K2_BISON_ROW, K2_BOV_ROW)
    taxids = parse_kraken2_report(report)
    assert "9180" in taxids
    assert "9903" in taxids


def test_kraken2_excludes_taxid_zero(tmp_path):
    report = _write_k2_report(tmp_path, K2_UNCLASSIFIED, K2_BISON_ROW)
    taxids = parse_kraken2_report(report)
    assert "0" not in taxids
    assert "9180" in taxids


def test_kraken2_min_reads_filter(tmp_path):
    report = _write_k2_report(tmp_path, K2_BISON_ROW, K2_LOW_ROW)
    taxids = parse_kraken2_report(report, min_reads=5)
    assert "9180" in taxids
    assert "9999" not in taxids  # 4 reads < 5


def test_kraken2_min_reads_zero_includes_low(tmp_path):
    report = _write_k2_report(tmp_path, K2_LOW_ROW)
    taxids = parse_kraken2_report(report, min_reads=0)
    assert "9999" in taxids


def test_kraken2_comment_lines_skipped(tmp_path):
    p = tmp_path / "k2.txt"
    p.write_text("# comment\n" + K2_BISON_ROW, encoding="utf-8")
    taxids = parse_kraken2_report(p)
    assert "9180" in taxids
    assert "#" not in taxids


# ---------------------------------------------------------------------------
# get_unclassified_fraction
# ---------------------------------------------------------------------------

def test_get_unclassified_fraction_krakenuniq(tmp_path):
    # KrakenUniq: taxid at col 6 == "0" → unclassified row
    ku_report = (
        "%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\tname\n"
        "36.50\t20880\t20880\t0\t0\t0.0\t0\tno rank\tunclassified\n"
        + SCIURIDAE_ROW
    )
    p = tmp_path / "ku.txt"
    p.write_text(ku_report, encoding="utf-8")
    frac = get_unclassified_fraction(p)
    assert frac == pytest.approx(0.365)


def test_get_unclassified_fraction_kraken2(tmp_path):
    p = tmp_path / "k2.txt"
    p.write_text(K2_HEADER + K2_UNCLASSIFIED + K2_BISON_ROW, encoding="utf-8")
    frac = get_unclassified_fraction(p)
    assert frac == pytest.approx(0.35)


def test_get_unclassified_fraction_missing_file():
    frac = get_unclassified_fraction("/nonexistent/path/report.txt")
    assert frac == 0.0


def test_get_unclassified_fraction_no_unclassified_row(tmp_path):
    report = _write_report(tmp_path, SCIURIDAE_ROW, UROCITELLUS_ROW)
    frac = get_unclassified_fraction(report)
    assert frac == 0.0


def test_get_unclassified_fraction_blank_and_comment_skipped(tmp_path):
    """Line 205: blank and comment lines are skipped inside the reader loop."""
    p = tmp_path / "ku_comment.txt"
    p.write_text(
        "# comment line\n"
        "\n"
        "36.50\t20880\t20880\t0\t0\t0.0\t0\tno rank\tunclassified\n",
        encoding="utf-8",
    )
    frac = get_unclassified_fraction(p)
    assert frac == pytest.approx(0.365)


def test_get_unclassified_fraction_ku_bad_percent_returns_zero(tmp_path):
    """Lines 214-215: KrakenUniq row with non-numeric percentage returns 0.0."""
    p = tmp_path / "ku_bad.txt"
    p.write_text("bad_pct\t20880\t20880\t0\t0\t0.0\t0\tno rank\tunclassified\n", encoding="utf-8")
    frac = get_unclassified_fraction(p)
    assert frac == 0.0


def test_get_unclassified_fraction_k2_bad_percent_returns_zero(tmp_path):
    """Lines 220-221: Kraken2 unclassified row with non-numeric percentage returns 0.0."""
    p = tmp_path / "k2_bad.txt"
    # 5 columns with taxid=0 but un-parseable percentage
    p.write_text("bad\t20000\t20000\tU\t0\tunclassified\n", encoding="utf-8")
    frac = get_unclassified_fraction(p)
    assert frac == 0.0


# ---------------------------------------------------------------------------
# parse_krakenuniq_report — short-line and ValueError branches
# ---------------------------------------------------------------------------

def test_krakenuniq_short_line_skipped(tmp_path):
    """Line 71: a line with fewer than 7 tab-separated fields is skipped."""
    p = tmp_path / "short.txt"
    p.write_text("0.5\t100\t50\n" + SCIURIDAE_ROW, encoding="utf-8")
    taxids = parse_krakenuniq_report(p)
    assert "55153" in taxids  # the good row is still parsed


def test_krakenuniq_value_error_skipped(tmp_path):
    """Lines 81-82: non-numeric cum_reads causes ValueError, line is skipped."""
    p = tmp_path / "bad.txt"
    # 7 fields but first numeric field is not an int
    p.write_text("0.5\tNOT_A_NUM\t10\t500\t25.0\t0.01\t12345\tspecies\tFoo\n" + SCIURIDAE_ROW,
                 encoding="utf-8")
    taxids = parse_krakenuniq_report(p, min_unique_kmers=0)
    assert "12345" not in taxids
    assert "55153" in taxids


# ---------------------------------------------------------------------------
# parse_kraken2_report — short-line branch
# ---------------------------------------------------------------------------

def test_kraken2_short_line_skipped(tmp_path):
    """Line 112: a line with fewer than 5 fields is skipped."""
    p = tmp_path / "short.txt"
    p.write_text("0.5\t100\n" + K2_BISON_ROW, encoding="utf-8")
    taxids = parse_kraken2_report(p)
    assert "9180" in taxids  # the good row survives


# ---------------------------------------------------------------------------
# find_screener
# ---------------------------------------------------------------------------

def test_find_screener_found_in_path():
    """Lines 16-25: shutil.which succeeds → returns (path, name)."""
    with patch("fillet.krakenutils.shutil.which", return_value="/usr/bin/krakenuniq"):
        path, name = find_screener()
    assert path == "/usr/bin/krakenuniq"
    assert name == "krakenuniq"


def test_find_screener_specific_preference():
    """Line 16: preference != 'auto' uses only that tool."""
    with patch("fillet.krakenutils.shutil.which", return_value="/usr/bin/kraken2"):
        path, name = find_screener(preference="kraken2")
    assert name == "kraken2"


def test_find_screener_fallback_to_common_base(tmp_path):
    """Lines 26-29: shutil.which fails, finds binary in a common_base directory."""
    fake_bin = tmp_path / "krakenuniq"
    fake_bin.touch()
    with patch("fillet.krakenutils.shutil.which", return_value=None):
        with patch("fillet.krakenutils.Path.home", return_value=tmp_path.parent):
            # Rebuild the common_bases list by making miniforge3/bin/krakenuniq exist
            miniforge = tmp_path / "miniforge3" / "bin"
            miniforge.mkdir(parents=True)
            ku_bin = miniforge / "krakenuniq"
            ku_bin.touch()
            with patch("fillet.krakenutils.Path.home", return_value=tmp_path):
                path, name = find_screener()
    assert name == "krakenuniq"
    assert "krakenuniq" in path


def test_find_screener_not_found_raises():
    """Lines 30-31: nothing found → RuntimeError."""
    with patch("fillet.krakenutils.shutil.which", return_value=None):
        with patch("pathlib.Path.exists", return_value=False):
            with pytest.raises(RuntimeError, match="krakenuniq"):
                find_screener()


# ---------------------------------------------------------------------------
# run_krakenuniq / run_kraken2
# ---------------------------------------------------------------------------

def test_run_krakenuniq_without_log(tmp_path):
    """Lines 138-155: run_krakenuniq calls subprocess.check_call with correct args."""
    with patch("fillet.krakenutils.subprocess.check_call") as mock_cc:
        run_krakenuniq(
            query=tmp_path / "reads.fa",
            db=tmp_path / "db",
            report_path=tmp_path / "report.txt",
        )
    mock_cc.assert_called_once()
    cmd = mock_cc.call_args[0][0]
    assert "krakenuniq" in cmd[0]
    assert "--report-file" in cmd


def test_run_krakenuniq_with_log(tmp_path):
    """Lines 149-153: run_krakenuniq writes log entry and calls subprocess."""
    log = tmp_path / "run.log"
    with patch("fillet.krakenutils.subprocess.check_call"):
        run_krakenuniq(
            query=tmp_path / "reads.fa",
            db=tmp_path / "db",
            report_path=tmp_path / "report.txt",
            log_path=log,
        )
    assert log.exists()
    assert "krakenuniq" in log.read_text()


def test_run_krakenuniq_with_classified_out(tmp_path):
    """Line 146: classified_out adds --classified-out to command."""
    with patch("fillet.krakenutils.subprocess.check_call") as mock_cc:
        run_krakenuniq(
            query=tmp_path / "reads.fa",
            db=tmp_path / "db",
            report_path=tmp_path / "report.txt",
            classified_out=tmp_path / "classified.fa",
        )
    cmd = mock_cc.call_args[0][0]
    assert "--classified-out" in cmd


def test_run_kraken2_without_log(tmp_path):
    """Lines 171-190: run_kraken2 calls subprocess.check_call."""
    with patch("fillet.krakenutils.subprocess.check_call") as mock_cc:
        run_kraken2(
            query=tmp_path / "reads.fa",
            db=tmp_path / "db",
            report_path=tmp_path / "report.txt",
        )
    mock_cc.assert_called_once()
    cmd = mock_cc.call_args[0][0]
    assert "kraken2" in cmd[0]
    assert "--report" in cmd


def test_run_kraken2_with_log(tmp_path):
    """Lines 184-188: run_kraken2 writes log entry."""
    log = tmp_path / "run.log"
    with patch("fillet.krakenutils.subprocess.check_call"):
        run_kraken2(
            query=tmp_path / "reads.fa",
            db=tmp_path / "db",
            report_path=tmp_path / "report.txt",
            log_path=log,
        )
    assert log.exists()
    assert "kraken2" in log.read_text()


def test_run_kraken2_with_classified_out(tmp_path):
    """Line 181: classified_out adds --classified-out to kraken2 command."""
    with patch("fillet.krakenutils.subprocess.check_call") as mock_cc:
        run_kraken2(
            query=tmp_path / "reads.fa",
            db=tmp_path / "db",
            report_path=tmp_path / "report.txt",
            classified_out=tmp_path / "classified.fa",
        )
    cmd = mock_cc.call_args[0][0]
    assert "--classified-out" in cmd


def test_run_kraken2_default_output_is_dev_null(tmp_path):
    """Non-regression: Kraken2 had zero per-read support at all before
    read-fate ledger plan Phase 4 -- omitting output_path must reproduce
    the exact prior hardcoded /dev/null behavior."""
    with patch("fillet.krakenutils.subprocess.check_call") as mock_cc:
        run_kraken2(query=tmp_path / "reads.fa", db=tmp_path / "db", report_path=tmp_path / "report.txt")
    cmd = mock_cc.call_args[0][0]
    assert cmd[cmd.index("--output") + 1] == "/dev/null"


def test_run_kraken2_with_output_path_uses_real_path(tmp_path):
    """read-fate ledger plan Part 3/4, Gap D: a real output_path replaces
    the /dev/null default, recovering Kraken2's per-read assignments."""
    out = tmp_path / "s.kraken2_output.tsv"
    with patch("fillet.krakenutils.subprocess.check_call") as mock_cc:
        run_kraken2(
            query=tmp_path / "reads.fa", db=tmp_path / "db",
            report_path=tmp_path / "report.txt", output_path=out,
        )
    cmd = mock_cc.call_args[0][0]
    assert cmd[cmd.index("--output") + 1] == str(out)


# ---------------------------------------------------------------------------
# parse_krakenuniq_per_read
# ---------------------------------------------------------------------------

class TestParseKrakenuniqPerRead:
    def test_krakenuniq_format_labels_fifth_column_hit_groups(self, tmp_path):
        p = tmp_path / "ku.out"
        p.write_text("C\tread1\t9606\t100\t9606:5\nU\tread2\t0\t80\t0:0\n")
        rows = list(parse_krakenuniq_per_read(p, fmt="krakenuniq"))
        assert rows == [
            {"status": "C", "read_id": "read1", "taxid": "9606", "length": "100", "hit_groups": "9606:5"},
            {"status": "U", "read_id": "read2", "taxid": "0", "length": "80", "hit_groups": "0:0"},
        ]

    def test_kraken2_format_labels_fifth_column_lca_map(self, tmp_path):
        p = tmp_path / "k2.out"
        p.write_text("C\tread1\t9606\t100\t9606:20 0:5\n")
        rows = list(parse_krakenuniq_per_read(p, fmt="kraken2"))
        assert rows[0]["lca_map"] == "9606:20 0:5"
        assert "hit_groups" not in rows[0]

    def test_all_reads_yielded_not_just_screened_out(self, tmp_path):
        """Distinct from _write_screened_out_reads -- yields every read,
        including ones that passed screening."""
        p = tmp_path / "ku.out"
        p.write_text("C\tread1\t9606\t100\t9606:5\nC\tread2\t9606\t100\t9606:3\n")
        rows = list(parse_krakenuniq_per_read(p))
        assert len(rows) == 2

    def test_gzip_input_handled_transparently(self, tmp_path):
        import gzip
        p = tmp_path / "ku.out.tsv.gz"
        with gzip.open(p, "wt", encoding="utf-8") as fh:
            fh.write("C\tread1\t9606\t100\t9606:5\n")
        rows = list(parse_krakenuniq_per_read(p))
        assert rows == [{"status": "C", "read_id": "read1", "taxid": "9606", "length": "100", "hit_groups": "9606:5"}]

    def test_short_lines_skipped(self, tmp_path):
        p = tmp_path / "ku.out"
        p.write_text("C\tread1\t9606\n")  # only 3 columns
        assert list(parse_krakenuniq_per_read(p)) == []

    def test_empty_lines_skipped(self, tmp_path):
        p = tmp_path / "ku.out"
        p.write_text("C\tread1\t9606\t100\t9606:5\n\n")
        assert len(list(parse_krakenuniq_per_read(p))) == 1


# ---------------------------------------------------------------------------
# screen_reads
# ---------------------------------------------------------------------------

def test_screen_reads_krakenuniq(tmp_path):
    """Lines 247-260: screen_reads with krakenuniq tool."""
    outdir = tmp_path / "out"
    outdir.mkdir()

    def _write_ku_report(**kwargs):
        kwargs["report_path"].write_text(REPORT_HEADER + SCIURIDAE_ROW, encoding="utf-8")

    with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "krakenuniq"), "krakenuniq")):
        with patch("fillet.krakenutils.run_krakenuniq", side_effect=_write_ku_report) as mock_ku:
            taxids, rpath, tool, _ = screen_reads(
                query=tmp_path / "reads.fa",
                db=tmp_path / "db",
                outdir=outdir,
                sample_id="s1",
            )
    mock_ku.assert_called_once()
    assert tool == "krakenuniq"
    assert "55153" in taxids


def test_screen_reads_kraken2(tmp_path):
    """Lines 261-266: screen_reads with kraken2 tool."""
    outdir = tmp_path / "out"
    outdir.mkdir()

    def _write_k2_report(**kwargs):
        kwargs["report_path"].write_text(K2_HEADER + K2_BISON_ROW, encoding="utf-8")

    with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "kraken2"), "kraken2")):
        with patch("fillet.krakenutils.run_kraken2", side_effect=_write_k2_report) as mock_k2:
            taxids, rpath, tool, _ = screen_reads(
                query=tmp_path / "reads.fa",
                db=tmp_path / "db",
                outdir=outdir,
                sample_id="s1",
            )
    mock_k2.assert_called_once()
    assert tool == "kraken2"
    assert "9180" in taxids


class TestScreenReadsTrackReadFate:
    """read-fate ledger plan Phase 4: screen_reads(track_read_fate=True)
    retains the FULL per-read output (gzipped), distinct from
    track_dropped_reads' screened-out-only TSV -- both may be requested
    together."""

    def test_krakenuniq_retains_full_per_read_file_gzipped(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()

        def _write_ku(**kwargs):
            kwargs["report_path"].write_text(REPORT_HEADER + SCIURIDAE_ROW, encoding="utf-8")
            if kwargs.get("output_path"):
                Path(kwargs["output_path"]).write_text(
                    "C\tread1\t55153\t100\t55153:5\nU\tread2\t0\t80\t0:0\n"
                )

        with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "krakenuniq"), "krakenuniq")):
            with patch("fillet.krakenutils.run_krakenuniq", side_effect=_write_ku):
                screen_reads(
                    query=tmp_path / "reads.fa", db=tmp_path / "db",
                    outdir=outdir, sample_id="s1", track_read_fate=True,
                )
        per_read = outdir / "s1.krakenuniq.per_read.tsv.gz"
        assert per_read.exists()
        import gzip
        content = gzip.open(per_read, "rt", encoding="utf-8").read()
        assert "read1" in content and "read2" in content
        # temp file cleaned up
        assert not list(outdir.glob("*.ku_output.tsv"))

    def test_krakenuniq_default_off_creates_no_per_read_file(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()

        def _write_ku(**kwargs):
            kwargs["report_path"].write_text(REPORT_HEADER + SCIURIDAE_ROW, encoding="utf-8")

        with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "krakenuniq"), "krakenuniq")):
            with patch("fillet.krakenutils.run_krakenuniq", side_effect=_write_ku):
                screen_reads(
                    query=tmp_path / "reads.fa", db=tmp_path / "db",
                    outdir=outdir, sample_id="s1",
                )
        assert not (outdir / "s1.krakenuniq.per_read.tsv.gz").exists()

    def test_krakenuniq_both_flags_together_produce_both_outputs(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()

        def _write_ku(**kwargs):
            kwargs["report_path"].write_text(REPORT_HEADER + SCIURIDAE_ROW, encoding="utf-8")
            if kwargs.get("output_path"):
                Path(kwargs["output_path"]).write_text(
                    "C\tread1\t55153\t100\t55153:5\nU\tread2\t0\t80\t0:0\n"
                )

        with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "krakenuniq"), "krakenuniq")):
            with patch("fillet.krakenutils.run_krakenuniq", side_effect=_write_ku):
                taxids, rpath, tool, dropped_path = screen_reads(
                    query=tmp_path / "reads.fa", db=tmp_path / "db",
                    outdir=outdir, sample_id="s1",
                    track_dropped_reads=True, track_read_fate=True,
                )
        assert dropped_path is not None and dropped_path.exists()
        assert dropped_path.read_text().splitlines()[0] == "read_id\treason\ttaxid"
        assert (outdir / "s1.krakenuniq.per_read.tsv.gz").exists()

    def test_kraken2_retains_full_per_read_file_gzipped(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()

        def _write_k2(**kwargs):
            kwargs["report_path"].write_text(K2_HEADER + K2_BISON_ROW, encoding="utf-8")
            if kwargs.get("output_path"):
                Path(kwargs["output_path"]).write_text("C\tread1\t9180\t100\t9180:20\n")

        with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "kraken2"), "kraken2")):
            with patch("fillet.krakenutils.run_kraken2", side_effect=_write_k2):
                screen_reads(
                    query=tmp_path / "reads.fa", db=tmp_path / "db",
                    outdir=outdir, sample_id="s1", track_read_fate=True,
                )
        per_read = outdir / "s1.kraken2.per_read.tsv.gz"
        assert per_read.exists()
        import gzip
        assert "read1" in gzip.open(per_read, "rt", encoding="utf-8").read()
        assert not list(outdir.glob("*.kraken2_output.tsv"))

    def test_kraken2_default_off_creates_no_per_read_file(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()

        def _write_k2(**kwargs):
            kwargs["report_path"].write_text(K2_HEADER + K2_BISON_ROW, encoding="utf-8")

        with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "kraken2"), "kraken2")):
            with patch("fillet.krakenutils.run_kraken2", side_effect=_write_k2):
                screen_reads(
                    query=tmp_path / "reads.fa", db=tmp_path / "db",
                    outdir=outdir, sample_id="s1",
                )
        assert not (outdir / "s1.kraken2.per_read.tsv.gz").exists()

    def test_krakenuniq_temp_file_cleaned_up_on_screener_failure(self, tmp_path):
        """A crashed/incompatible screener binary must not leak the raw
        per-read *.ku_output.tsv temp file into outdir -- it previously did,
        since cleanup only ran after a successful run_krakenuniq() call."""
        outdir = tmp_path / "out"
        outdir.mkdir()

        with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "krakenuniq"), "krakenuniq")):
            with patch("fillet.krakenutils.run_krakenuniq", side_effect=RuntimeError("boom")):
                with pytest.raises(RuntimeError):
                    screen_reads(
                        query=tmp_path / "reads.fa", db=tmp_path / "db",
                        outdir=outdir, sample_id="s1", track_read_fate=True,
                    )
        assert not list(outdir.glob("*.ku_output.tsv"))

    def test_kraken2_temp_file_cleaned_up_on_screener_failure(self, tmp_path):
        """Same leak-on-failure fix as the krakenuniq test above, kraken2 branch."""
        outdir = tmp_path / "out"
        outdir.mkdir()

        with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "kraken2"), "kraken2")):
            with patch("fillet.krakenutils.run_kraken2", side_effect=RuntimeError("boom")):
                with pytest.raises(RuntimeError):
                    screen_reads(
                        query=tmp_path / "reads.fa", db=tmp_path / "db",
                        outdir=outdir, sample_id="s1", track_read_fate=True,
                    )
        assert not list(outdir.glob("*.kraken2_output.tsv"))

    def test_krakenuniq_temp_file_cleaned_up_when_report_parsing_fails(self, tmp_path):
        """The try/finally must cover report parsing too, not just the run_krakenuniq()
        call -- run_krakenuniq() succeeds (and writes the raw per-read temp file) here,
        and parse_krakenuniq_report() is what raises, to prove cleanup isn't tied to
        where in the try body the failure happens to occur."""
        outdir = tmp_path / "out"
        outdir.mkdir()

        def _write_ku(**kwargs):
            kwargs["report_path"].write_text(REPORT_HEADER + SCIURIDAE_ROW, encoding="utf-8")
            if kwargs.get("output_path"):
                Path(kwargs["output_path"]).write_text(
                    "C\tread1\t55153\t100\t55153:5\nU\tread2\t0\t80\t0:0\n"
                )

        with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "krakenuniq"), "krakenuniq")):
            with patch("fillet.krakenutils.run_krakenuniq", side_effect=_write_ku):
                with patch("fillet.krakenutils.parse_krakenuniq_report", side_effect=RuntimeError("boom")):
                    with pytest.raises(RuntimeError):
                        screen_reads(
                            query=tmp_path / "reads.fa", db=tmp_path / "db",
                            outdir=outdir, sample_id="s1", track_read_fate=True,
                        )
        assert not list(outdir.glob("*.ku_output.tsv"))

    def test_kraken2_temp_file_cleaned_up_when_report_parsing_fails(self, tmp_path):
        """Same as the krakenuniq report-parsing test above, kraken2 branch."""
        outdir = tmp_path / "out"
        outdir.mkdir()

        def _write_k2(**kwargs):
            kwargs["report_path"].write_text(K2_HEADER + K2_BISON_ROW, encoding="utf-8")
            if kwargs.get("output_path"):
                Path(kwargs["output_path"]).write_text("C\tread1\t9180\t100\t9180:20\n")

        with patch("fillet.krakenutils.find_screener", return_value=(str(tmp_path / "kraken2"), "kraken2")):
            with patch("fillet.krakenutils.run_kraken2", side_effect=_write_k2):
                with patch("fillet.krakenutils.parse_kraken2_report", side_effect=RuntimeError("boom")):
                    with pytest.raises(RuntimeError):
                        screen_reads(
                            query=tmp_path / "reads.fa", db=tmp_path / "db",
                            outdir=outdir, sample_id="s1", track_read_fate=True,
                        )
        assert not list(outdir.glob("*.kraken2_output.tsv"))


# ── _write_screened_out_reads ─────────────────────────────────────────────────

from fillet.krakenutils import _write_screened_out_reads


class TestWriteScreenedOutReads:
    """Tests for the per-read screened-out TSV writer."""

    def _make_ku_output(self, path: Path, rows: list[tuple]) -> None:
        """Write a KrakenUniq per-read output file."""
        with path.open("w") as fh:
            for row in rows:
                fh.write("\t".join(str(x) for x in row) + "\n")

    def test_unclassified_reads_written(self, tmp_path):
        ku_out = tmp_path / "ku.out"
        dropped = tmp_path / "dropped.tsv"
        self._make_ku_output(ku_out, [
            ("U", "read1", "0", "100", "0:0"),
            ("C", "read2", "9606", "100", "9606:3"),
        ])
        n = _write_screened_out_reads(ku_out, {"9606"}, dropped)
        assert n == 1
        lines = dropped.read_text().splitlines()
        assert lines[0] == "read_id\treason\ttaxid"
        assert lines[1] == "read1\tunclassified\t0"

    def test_taxid_filtered_reads_written(self, tmp_path):
        ku_out = tmp_path / "ku.out"
        dropped = tmp_path / "dropped.tsv"
        self._make_ku_output(ku_out, [
            ("C", "read1", "9606", "100", "9606:3"),   # human — not in passing
            ("C", "read2", "9180", "100", "9180:5"),   # bison — in passing
        ])
        n = _write_screened_out_reads(ku_out, {"9180"}, dropped)
        assert n == 1
        lines = dropped.read_text().splitlines()
        assert any("read1" in l and "taxid_filtered" in l for l in lines)
        assert not any("read2" in l for l in lines)

    def test_all_passing_writes_header_only(self, tmp_path):
        ku_out = tmp_path / "ku.out"
        dropped = tmp_path / "dropped.tsv"
        self._make_ku_output(ku_out, [
            ("C", "r1", "9180", "100", "9180:5"),
        ])
        n = _write_screened_out_reads(ku_out, {"9180"}, dropped)
        assert n == 0
        lines = dropped.read_text().splitlines()
        assert lines == ["read_id\treason\ttaxid"]

    def test_empty_ku_output(self, tmp_path):
        ku_out = tmp_path / "ku.out"
        dropped = tmp_path / "dropped.tsv"
        ku_out.write_text("")
        n = _write_screened_out_reads(ku_out, {"9606"}, dropped)
        assert n == 0

    def test_track_dropped_reads_tmp_path_exists_before_screener_runs(self, tmp_path):
        """The KU per-read tmp path must already exist on disk (created, not just
        named) by the time run_krakenuniq is invoked — tempfile.mktemp() only
        reserves a name without creating the file, leaving a TOCTOU race."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        seen_exists = {}

        def _check_and_write(**kwargs):
            out_path = kwargs.get("output_path")
            seen_exists["value"] = out_path is not None and Path(out_path).exists()
            kwargs["report_path"].write_text(REPORT_HEADER + SCIURIDAE_ROW, encoding="utf-8")
            if out_path is not None:
                Path(out_path).write_text("U\tread1\t0\t100\t0:0\n")

        with patch("fillet.krakenutils.find_screener",
                   return_value=(str(tmp_path / "krakenuniq"), "krakenuniq")):
            with patch("fillet.krakenutils.run_krakenuniq", side_effect=_check_and_write):
                screen_reads(
                    query=tmp_path / "reads.fa",
                    db=tmp_path / "db",
                    outdir=outdir,
                    sample_id="s1",
                    track_dropped_reads=True,
                )
        assert seen_exists["value"] is True

    def test_screen_reads_track_dropped_creates_file(self, tmp_path):
        """screen_reads with track_dropped_reads=True returns a dropped_path."""
        outdir = tmp_path / "out"
        outdir.mkdir()

        # Write a minimal KU per-read output file
        ku_out_content = "U\tread1\t0\t100\t0:0\nC\tread2\t9180\t100\t9180:5\n"

        def _write_ku_report(**kwargs):
            kwargs["report_path"].write_text(REPORT_HEADER + SCIURIDAE_ROW, encoding="utf-8")
            # Write per-read output to the path screen_reads created via tempfile
            if "output_path" in kwargs and kwargs["output_path"] is not None:
                Path(kwargs["output_path"]).write_text(ku_out_content)

        with patch("fillet.krakenutils.find_screener",
                   return_value=(str(tmp_path / "krakenuniq"), "krakenuniq")):
            with patch("fillet.krakenutils.run_krakenuniq",
                       side_effect=_write_ku_report):
                taxids, rpath, tool, dropped_path = screen_reads(
                    query=tmp_path / "reads.fa",
                    db=tmp_path / "db",
                    outdir=outdir,
                    sample_id="s1",
                    track_dropped_reads=True,
                )
        assert dropped_path is not None
        assert dropped_path.exists()
        # read1 is unclassified so should be in dropped
        content = dropped_path.read_text()
        assert "read1" in content
