"""Regression test: the end-of-run summary's TOTAL row must not naively sum
per-sample distinct-taxa counts across samples (they overlap -- a bacterium
detected in 5 of 6 scenarios would be counted 5x), the same way it already
correctly omits a sum for the non-additive "into_last" column."""

from fillet.batch_display import print_batch_summary


def _write_batch_stats(path, rows):
    header = ["Library_ID", "Raw_Reads", "After_Dedup", "Reads_With_Hits",
              "Reads_Assigned", "Taxa_With_Reads", "Mean_Damage_Score", "Status"]
    lines = ["\t".join(header)]
    for r in rows:
        lines.append("\t".join(str(r[h]) for h in header))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_total_row_does_not_sum_taxa_counts(tmp_path, capsys):
    stats_path = tmp_path / "batch_stats.tsv"
    _write_batch_stats(stats_path, [
        {"Library_ID": "a", "Raw_Reads": 1000, "After_Dedup": 900,
         "Reads_With_Hits": 800, "Reads_Assigned": 700, "Taxa_With_Reads": 100,
         "Mean_Damage_Score": 0.1, "Status": "complete"},
        {"Library_ID": "b", "Raw_Reads": 2000, "After_Dedup": 1800,
         "Reads_With_Hits": 1600, "Reads_Assigned": 1400, "Taxa_With_Reads": 150,
         "Mean_Damage_Score": 0.2, "Status": "complete"},
    ])
    samples = [{"library_id": "a"}, {"library_id": "b"}]

    print_batch_summary(
        outdir=tmp_path, samples=samples, elapsed_sec=120.0,
        n_ok=2, n_failed=0, batch_stats_path=stats_path,
    )
    out = capsys.readouterr().out
    total_line = next(l for l in out.splitlines() if l.strip().startswith("TOTAL"))

    assert "250" not in total_line   # the misleading naive sum (100 + 150)
    assert "—" in total_line         # omitted, same treatment as the into_last column

    # Genuinely additive columns (reads) must still sum correctly.
    assert "3,000" in total_line     # 1000 + 2000 raw reads
    assert "2,100" in total_line     # 700 + 1400 assigned reads
