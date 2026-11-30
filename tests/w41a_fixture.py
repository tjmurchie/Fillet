"""Synthetic .fillet for the W41a integration tests/renders: a small tree (Ursus species, two samples) in which
taxon 12 (Ursus arctos) also carries real LAST-style alignment payloads (so the large alignment window opens from the
main window), built with the project's own viewer-sqlite writer."""
from __future__ import annotations

import json
import sqlite3
import tempfile
from pathlib import Path

from alnview_window_helpers import window_payloads
from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxonomy
from fillet.viewer_sqlite import write_viewer_sqlite

SPECIES = [(12, "Ursus arctos"), (13, "Ursus americanus"), (14, "Ursus maritimus"), (15, "Ursus thibetanus")]


def _summ(sample, taxid, name, rank, reads, ct, ga, breadth, **kw):
    base = dict(taxid=str(taxid), name=name, rank=rank, sample_id=sample, direct_hard_reads=reads,
                direct_weighted_reads=reads, cumulative_hard_reads=reads, cumulative_weighted_reads=reads,
                mean_posterior=0.97, evidence_reads=reads, best_reference_breadth=breadth, mean_windows_per_ref=500,
                coverage_gini=0.9, stack_concentration=0.01, coverage_terms_available=True, windows_ratio=0.95,
                coarse_terms_available=True, coarse_breadth_200=1.0, coarse_expected_200=1.0,
                coarse_max_gap_200=0.01, coarse_n_reads=reads, terminus_ct_5p=ct, terminus_ga_3p=ga,
                terminus_ct_n=reads * 2, terminus_ga_n=reads * 2, interior_ct_rate=0.01, interior_ga_rate=0.01,
                mean_aligned_len=47, mean_pident=98.1, mean_qcov=1.0, composite_authenticity=0.3,
                composite_authenticity_v2=0.6, mean_entropy=1.1, mean_hit_uniqueness=0.8,
                blank_rate_ratio=0.05, negative_weighted_reads=1)
    base.update(kw)
    return TaxonSummary(**base)


def build_fixture(out: Path, n_aln_reads: int = 300) -> Path:
    out = Path(out)
    tmp = Path(tempfile.mkdtemp())
    nodes = ["1\t|\t1\t|\tno rank\t|", "2\t|\t1\t|\tsuperkingdom\t|", "10\t|\t2\t|\tfamily\t|", "11\t|\t10\t|\tgenus\t|"]
    names = ["1\t|\troot\t|\t\t|\tscientific name\t|", "2\t|\tEukaryota\t|\t\t|\tscientific name\t|",
             "10\t|\tUrsidae\t|\t\t|\tscientific name\t|", "11\t|\tUrsus\t|\t\t|\tscientific name\t|"]
    for tid, nm in SPECIES:
        nodes.append(f"{tid}\t|\t11\t|\tspecies\t|")
        names.append(f"{tid}\t|\t{nm}\t|\t\t|\tscientific name\t|")
    (tmp / "nodes.dmp").write_text("\n".join(nodes) + "\n")
    (tmp / "names.dmp").write_text("\n".join(names) + "\n")
    tax = Taxonomy.from_paths(nodes=str(tmp / "nodes.dmp"), names=str(tmp / "names.dmp"))
    sums = []
    for sample in ("S1", "S2"):
        sums.append(_summ(sample, 1, "root", "no rank", 90000, 0.14, 0.14, 0.2))
        sums.append(_summ(sample, 2, "Eukaryota", "superkingdom", 90000, 0.14, 0.14, 0.2))
        sums.append(_summ(sample, 10, "Ursidae", "family", 80000, 0.15, 0.15, 0.2))
        sums.append(_summ(sample, 11, "Ursus", "genus", 70000, 0.16, 0.15, 0.2))
    sums.append(_summ("S1", 12, "Ursus arctos", "species", 6000, 0.19, 0.18, 0.07))
    sums.append(_summ("S2", 12, "Ursus arctos", "species", 3000, 0.17, 0.16, 0.05))
    sums.append(_summ("S1", 13, "Ursus americanus", "species", 900, 0.04, 0.03, 0.01, mean_posterior=0.8,
                      blank_rate_ratio=0.6))
    sums.append(_summ("S1", 14, "Ursus maritimus", "species", 120, 0.0, 0.0, 0.002, mean_posterior=0.6,
                      windows_ratio=0.3, coverage_gini=0.99))
    sums.append(_summ("S1", 15, "Ursus thibetanus", "species", 40, 0.02, 0.01, 0.001, mean_posterior=0.5,
                      coverage_terms_available=False))

    def asg(rid, taxid, sid="S1"):
        return ReadAssignment(read_id=rid, sample_id=sid, assigned_taxid=str(taxid), assigned_name="",
                              assigned_rank="", posterior=0.95, entropy=0.1, status="assigned", reason="",
                              n_hits_raw=1, n_hits_used=1, best_hit_taxid=str(taxid), best_hit_name="",
                              best_bitscore=300.0, best_pident=97.0, best_qcov=0.95, best_evalue=1e-40,
                              best_subject_id="acc1", lca_taxid=str(taxid), lca_name="")

    asgs = [asg(f"{t}_{i}", t) for t, _ in SPECIES if t != 12 for i in range(5)]
    write_viewer_sqlite(out, tax, asgs, sums)
    _, pls = window_payloads(n_aln_reads)
    con = sqlite3.connect(str(out))
    rows = []
    for i, p in enumerate(pls):
        p["assigned_taxid"] = "12"
        p["assigned_name"] = "Ursus arctos"
        p["sample_id"] = "S1"
        for h in p["hits"]:
            h["taxid"] = "12"
            h["taxon_name"] = "Ursus arctos"
            h["subject_id"] = "REF1.1|taxid:12"
        rows.append((f"aln{i}", p["read_id"], "S1", "12", "Ursus arctos", "species", p["posterior"], p["entropy"],
                     p["status"], p["reason"], p["read_len"], "", json.dumps(p), "REF1.1"))
    con.executemany("INSERT INTO read_assignment VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
    con.commit()
    con.close()
    return out
