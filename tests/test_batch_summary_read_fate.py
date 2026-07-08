"""Tests for the read-fate/rank-distribution section wired into
print_batch_summary() -- per-sample tables for "how many reads were kicked
out at each step, and how far did the rest resolve"."""

import csv

from fillet.batch_display import print_batch_summary

COLUMNS = ["status", "assigned_rank", "n_hits_raw", "best_bitscore",
           "best_aln_len", "best_pident", "best_qcov", "read_len"]


def _write_assignments(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLUMNS})


def test_rank_and_reason_tables_print_from_tsv_alone(tmp_path, capsys):
    # No .fillet SQLite at all -- only read_assignments.tsv, which is all the
    # rank/reason tables need (the fate-count table needs a .fillet and is
    # simply omitted in that case, checked separately below).
    _write_assignments(tmp_path / "a.read_assignments.tsv", [
        {"status": "assigned", "assigned_rank": "species", "n_hits_raw": 5},
        {"status": "assigned", "assigned_rank": "genus", "n_hits_raw": 5},
        {"status": "unclassified:no_candidate_hits", "n_hits_raw": 0},
        {"status": "unclassified:no_candidate_hits", "n_hits_raw": 3,
         "best_bitscore": 10, "best_aln_len": 100, "best_pident": 99, "read_len": 100},
    ])
    samples = [{"library_id": "a"}]

    print_batch_summary(
        outdir=tmp_path, samples=samples, elapsed_sec=60.0, n_ok=1, n_failed=0,
    )
    out = capsys.readouterr().out

    lines = out.splitlines()

    assert "Rank depth of assigned reads" in out
    rank_hdr = next(i for i, l in enumerate(lines) if "Rank depth of assigned reads" in l)
    rank_line = next(l for l in lines[rank_hdr:] if l.strip().startswith("a "))
    rank_cols = rank_line.strip().split()
    # Header: Library Subsp/Strn Species Genus Family Order+ NotAssgn NotAlign
    assert rank_cols[2] == "1"   # species
    assert rank_cols[3] == "1"   # genus

    assert "Why no-valid-hit reads were excluded" in out
    reason_hdr = next(i for i, l in enumerate(lines) if "Why no-valid-hit reads" in l)
    reason_line = next(l for l in lines[reason_hdr:] if l.strip().startswith("a "))
    reason_cols = reason_line.strip().split()
    # Header: Library NotAlign LowBitscr ShortAln LowIdent LowQcov ReadLen Other
    assert reason_cols[1] == "1"   # not_aligned (the n_hits_raw=0 row)
    assert reason_cols[2] == "1"   # low_bitscore (best_bitscore=10 < default 40.0)

    # No .fillet found -> the fate-count table (Assigned/EM-demot/...) must be
    # cleanly skipped, not crash or print a misleading empty table.
    assert "EM-demot" not in out


def test_no_data_at_all_prints_a_clean_message(tmp_path, capsys):
    samples = [{"library_id": "nonexistent"}]
    print_batch_summary(
        outdir=tmp_path, samples=samples, elapsed_sec=1.0, n_ok=0, n_failed=1,
    )
    out = capsys.readouterr().out
    assert "no read_assignments.tsv" in out


def test_custom_config_thresholds_used_for_reason_breakdown(tmp_path, capsys):
    _write_assignments(tmp_path / "a.read_assignments.tsv", [
        {"status": "unclassified:no_candidate_hits", "n_hits_raw": 3,
         "best_bitscore": 35, "best_aln_len": 100, "best_pident": 99, "read_len": 100},
    ])
    config_path = tmp_path / "config.toml"
    config_path.write_text("[hit_filters]\nmin_bitscore = 30.0\n", encoding="utf-8")
    samples = [{"library_id": "a"}]

    print_batch_summary(
        outdir=tmp_path, samples=samples, elapsed_sec=1.0, n_ok=1, n_failed=0,
        config_path=config_path,
    )
    out = capsys.readouterr().out
    # Pull the "Why no-valid-hit reads..." table specifically -- both it and the
    # rank-distribution table above it have a row starting with "a ", so grab
    # the one that actually follows that table's header, not just the first match.
    lines = out.splitlines()
    header_idx = next(i for i, l in enumerate(lines) if "Why no-valid-hit reads" in l)
    reason_line = next(l for l in lines[header_idx:] if l.strip().startswith("a "))
    cols = reason_line.strip().split()
    # Header order: Library NotAlign LowBitscr ShortAln LowIdent LowQcov ReadLen Other
    not_align, low_bitscore, other = cols[1], cols[2], cols[-1]
    # With the loosened threshold (30.0 < 35 bitscore), this read should NOT be
    # flagged low_bitscore -- it should land in "other" instead. This proves
    # the run's actual --config values reached the breakdown, not just the
    # bundled default_config.toml value (40.0, which WOULD have flagged it).
    assert not_align == "0"
    assert low_bitscore == "0"
    assert other == "1"
