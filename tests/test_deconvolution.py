"""Tests for within-clade Bayesian deconvolution (deconvolution.py).

Taxonomy used (examples/synthetic/taxonomy.tsv):
  7=Bovidae(family), 8=Bison(genus), 9=Bison bison(species), 10=Bos taurus(species)
  13=Tursiops truncatus(species, Delphinidae=12)
  16=Vulpes(genus), 17=Vulpes vulpes(species, Canidae=15)
"""

import dataclasses
import json
import math
from pathlib import Path
from unittest.mock import MagicMock, patch
import pytest

from fillet.deconvolution import (
    DeconvolutionResult,
    SpeciesEstimate,
    _build_prior_alpha,
    _emission_likelihoods,
    _infer_clade_ref_mode,
    _parse_alignment_evidence,
    deconvolution_to_rows,
    deconvolve_clade,
    detect_ambiguous_clades,
    enrich_alignment_evidence,
    run_deconvolution,
)
from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxonomy

BASE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"


def _tax() -> Taxonomy:
    return Taxonomy.from_tsv(BASE / "taxonomy.tsv")


# ── helpers ───────────────────────────────────────────────────────────────────

def _assignment(
    taxid: str,
    posterior: float = 0.95,
    sample_id: str = "s1",
    read_id: str = "r1",
    alignment_json: str = "[]",
) -> ReadAssignment:
    return ReadAssignment(
        read_id=read_id,
        sample_id=sample_id,
        assigned_taxid=taxid,
        assigned_name="X",
        assigned_rank="species",
        posterior=posterior,
        entropy=0.1,
        status="assigned",
        reason="",
        n_hits_raw=1,
        n_hits_used=1,
        best_hit_taxid=taxid,
        best_hit_name="X",
        best_bitscore=100.0,
        best_pident=95.0,
        best_qcov=1.0,
        alignment_evidence_json=alignment_json,
    )


def _make_hit_json(taxid: str, bitscore: float) -> str:
    return json.dumps([{"taxid": taxid, "bitscore": bitscore}])


def _summary(
    taxid: str,
    name: str,
    rank: str,
    sample_id: str = "s1",
    hard_reads: int = 50,
    eco: bool = False,
    pal: bool = False,
    fos: bool = False,
    flags: str = "",
    blank_fraction: float = 0.0,
    mean_damage: float = 0.0,
    breadth: float = 0.5,
) -> TaxonSummary:
    return TaxonSummary(
        taxid=taxid,
        name=name,
        rank=rank,
        sample_id=sample_id,
        cumulative_hard_reads=hard_reads,
        cumulative_weighted_reads=float(hard_reads),
        eco_support=eco,
        pal_support=pal,
        fos_support=fos,
        flags=flags,
        blank_fraction=blank_fraction,
        mean_damage_score=mean_damage,
        best_reference_breadth=breadth,
    )


# ── 1. _parse_alignment_evidence ──────────────────────────────────────────────

def test_parse_empty_json():
    assert _parse_alignment_evidence("[]") == {}
    assert _parse_alignment_evidence("") == {}


def test_parse_single_hit():
    j = _make_hit_json("9", 200.0)
    result = _parse_alignment_evidence(j)
    assert result == {"9": 200.0}


def test_parse_keeps_max_bitscore():
    j = json.dumps([
        {"taxid": "9", "bitscore": 150.0},
        {"taxid": "9", "bitscore": 220.0},
        {"taxid": "10", "bitscore": 180.0},
    ])
    result = _parse_alignment_evidence(j)
    assert result["9"] == pytest.approx(220.0)
    assert result["10"] == pytest.approx(180.0)


def test_parse_invalid_json_returns_empty():
    assert _parse_alignment_evidence("{invalid}") == {}


# ── 2. _emission_likelihoods ─────────────────────────────────────────────────

def test_emission_uniform_when_no_evidence():
    tax = _tax()
    a = _assignment("9", alignment_json="[]")
    probs = _emission_likelihoods(a, ["9", "10"], tax)
    assert probs["9"] == pytest.approx(0.5)
    assert probs["10"] == pytest.approx(0.5)


def test_emission_higher_for_better_hit():
    tax = _tax()
    # Strong bitscore toward Bison bison (9), weak toward Bos taurus (10).
    j = json.dumps([
        {"taxid": "9", "bitscore": 250.0},
        {"taxid": "10", "bitscore": 100.0},
    ])
    a = _assignment("9", alignment_json=j)
    probs = _emission_likelihoods(a, ["9", "10"], tax, temperature=50.0)
    assert probs["9"] > probs["10"], "Higher bitscore should give higher emission prob"


def test_emission_probs_sum_to_one():
    tax = _tax()
    j = json.dumps([
        {"taxid": "9", "bitscore": 200.0},
        {"taxid": "10", "bitscore": 180.0},
    ])
    a = _assignment("9", alignment_json=j)
    probs = _emission_likelihoods(a, ["9", "10"], tax)
    assert sum(probs.values()) == pytest.approx(1.0)


def test_emission_ancestor_hit_maps_to_descendant():
    """A hit to genus Bison (8) should contribute to species Bison bison (9)."""
    tax = _tax()
    j = json.dumps([{"taxid": "8", "bitscore": 200.0}])
    a = _assignment("9", alignment_json=j)
    probs = _emission_likelihoods(a, ["9", "10"], tax)
    # taxid 8 (Bison genus) is an ancestor of 9 but NOT 10, so 9 should be higher.
    assert probs["9"] > probs["10"]


# ── 3. _build_prior_alpha ─────────────────────────────────────────────────────

def test_prior_baseline_one_with_no_evidence():
    ts = _summary("9", "Bison bison", "species")
    alphas, evidence = _build_prior_alpha(["9"], "s1", {("s1", "9"): ts}, base_alpha=1.0)
    assert alphas["9"] == pytest.approx(1.0)
    assert evidence["9"] == "uniform"


def test_prior_eco_multiplies():
    ts = _summary("9", "Bison bison", "species", eco=True)
    alphas, evidence = _build_prior_alpha(["9"], "s1", {("s1", "9"): ts}, base_alpha=1.0)
    assert alphas["9"] == pytest.approx(5.0)
    assert "eco" in evidence["9"]


def test_prior_contaminant_suppresses():
    ts = _summary("9", "Bison bison", "species", flags="user_contaminant")
    alphas, evidence = _build_prior_alpha(["9"], "s1", {("s1", "9"): ts}, base_alpha=1.0)
    assert alphas["9"] < 1.0
    assert "contaminant" in evidence["9"]


def test_prior_combined_eco_pal():
    ts = _summary("9", "Bison bison", "species", eco=True, pal=True)
    alphas, _ = _build_prior_alpha(["9"], "s1", {("s1", "9"): ts}, base_alpha=1.0)
    assert alphas["9"] == pytest.approx(5.0 * 3.0)


# ── 4. detect_ambiguous_clades ────────────────────────────────────────────────

def test_detect_finds_bovidae():
    """Bovidae (7) contains Bison bison (9) and Bos taurus (10)."""
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=30),
        _summary("10", "Bos taurus", "species", hard_reads=20),
    ]
    assignments = (
        [_assignment("9", read_id=f"r{i}") for i in range(30)]
        + [_assignment("10", read_id=f"s{i}") for i in range(20)]
    )
    clades = detect_ambiguous_clades(
        tax, summaries, assignments,
        min_species=2, min_reads_per_species=10, min_reads_clade=20,
    )
    clade_taxids = {c for c, _ in clades}
    assert "7" in clade_taxids, "Bovidae should be detected as an ambiguous clade"


def test_detect_skips_single_species():
    """Only Bison bison present — no ambiguity within genus Bison."""
    tax = _tax()
    summaries = [_summary("9", "Bison bison", "species", hard_reads=50)]
    assignments = [_assignment("9", read_id=f"r{i}") for i in range(50)]
    clades = detect_ambiguous_clades(tax, summaries, assignments, min_reads_per_species=10)
    clade_taxids = {c for c, _ in clades}
    # Bison genus (8) has only one qualifying species — should not be flagged.
    assert "8" not in clade_taxids


def test_detect_below_min_reads_skipped():
    """Species with fewer than min_reads_per_species are excluded."""
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=50),
        _summary("10", "Bos taurus", "species", hard_reads=3),  # below threshold
    ]
    assignments = (
        [_assignment("9", read_id=f"r{i}") for i in range(50)]
        + [_assignment("10", read_id=f"s{i}") for i in range(3)]
    )
    clades = detect_ambiguous_clades(
        tax, summaries, assignments, min_reads_per_species=10
    )
    clade_taxids = {c for c, _ in clades}
    assert "7" not in clade_taxids


def test_detect_restrict_to_ancestors_filters_outside_clades():
    """restrict_to_ancestors={"7"} (Bovidae) keeps Bison(8)/Bovidae(7) but not Canidae(15)."""
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=30),   # under Bovidae
        _summary("10", "Bos taurus", "species", hard_reads=20),   # under Bovidae
        _summary("17", "Vulpes vulpes", "species", hard_reads=30), # under Canidae - NOT Bovidae
    ]
    assignments = (
        [_assignment("9", read_id=f"r{i}") for i in range(30)]
        + [_assignment("10", read_id=f"s{i}") for i in range(20)]
        + [_assignment("17", read_id=f"v{i}") for i in range(30)]
    )
    clades = detect_ambiguous_clades(
        tax, summaries, assignments,
        min_species=2, min_reads_per_species=10, min_reads_clade=20,
        restrict_to_ancestors={"7"},  # Bovidae only
    )
    clade_taxids = {c for c, _ in clades}
    assert "7" in clade_taxids or "8" in clade_taxids, "Bovidae/Bison should be detected"
    assert "15" not in clade_taxids, "Canidae should be filtered out by restrict_to_ancestors"
    assert "16" not in clade_taxids, "Vulpes genus should be filtered out"


def test_detect_restrict_to_ancestors_none_finds_all():
    """Without restrict_to_ancestors, all qualifying clades are found."""
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=30),
        _summary("10", "Bos taurus", "species", hard_reads=20),
        _summary("17", "Vulpes vulpes", "species", hard_reads=30),
    ]
    assignments = (
        [_assignment("9", read_id=f"r{i}") for i in range(30)]
        + [_assignment("10", read_id=f"s{i}") for i in range(20)]
        + [_assignment("17", read_id=f"v{i}") for i in range(30)]
    )
    clades_unrestricted = detect_ambiguous_clades(
        tax, summaries, assignments,
        min_species=2, min_reads_per_species=10, min_reads_clade=20,
    )
    clade_taxids = {c for c, _ in clades_unrestricted}
    assert "7" in clade_taxids or "8" in clade_taxids
    # Only 1 Vulpes vulpes, so Canidae won't be detected (single species)


def test_run_deconvolution_restrict_to_ancestors_limits_results():
    """run_deconvolution respects restrict_to_ancestors by not finding outside clades."""
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=30),
        _summary("10", "Bos taurus", "species", hard_reads=20),
    ]
    reads = (
        [_assignment("9", read_id=f"r{i}",
                     alignment_json=_make_hit_json("9", 200.0)) for i in range(30)]
        + [_assignment("10", read_id=f"s{i}",
                       alignment_json=_make_hit_json("10", 180.0)) for i in range(20)]
    )
    results_restricted = run_deconvolution(
        tax, summaries, reads,
        min_reads_per_species=10, min_reads_clade=20,
        restrict_to_ancestors={"7"},  # Bovidae
        use_mini_db=False,
    )
    results_unrestricted = run_deconvolution(
        tax, summaries, reads,
        min_reads_per_species=10, min_reads_clade=20,
        use_mini_db=False,
    )
    # Both should find Bovidae/Bison
    assert len(results_restricted) >= 1
    assert len(results_unrestricted) >= 1
    # Restricted results should be a subset
    restricted_tids = {r.clade_taxid for r in results_restricted}
    unrestricted_tids = {r.clade_taxid for r in results_unrestricted}
    assert restricted_tids <= unrestricted_tids, "Restricted results should be subset"


# ── 5. deconvolve_clade ───────────────────────────────────────────────────────

def _make_clade_reads(taxid_a: str, n_a: int, bitscore_a: float,
                      taxid_b: str, n_b: int, bitscore_b: float,
                      sample_id: str = "s1") -> list:
    reads = []
    for i in range(n_a):
        reads.append(_assignment(
            taxid_a, read_id=f"a{i}", sample_id=sample_id,
            alignment_json=_make_hit_json(taxid_a, bitscore_a),
        ))
    for i in range(n_b):
        reads.append(_assignment(
            taxid_b, read_id=f"b{i}", sample_id=sample_id,
            alignment_json=_make_hit_json(taxid_b, bitscore_b),
        ))
    return reads


def test_deconvolve_dominant_species_gets_high_proportion():
    """80 reads to Bison bison vs 20 reads to Bos taurus."""
    tax = _tax()
    reads = _make_clade_reads("9", 80, 200.0, "10", 20, 100.0)
    alphas = {"9": 1.0, "10": 1.0}
    evidence = {"9": "uniform", "10": "uniform"}

    result = deconvolve_clade(
        clade_taxid="7",
        sample_id="s1",
        clade_assignments=reads,
        taxonomy=tax,
        species_taxids=["9", "10"],
        prior_alphas=alphas,
        prior_evidence=evidence,
    )
    assert result.converged
    # Bison bison should have the highest proportion
    bison = next(sp for sp in result.species if sp.taxid == "9")
    bos = next(sp for sp in result.species if sp.taxid == "10")
    assert bison.proportion_mean > bos.proportion_mean
    assert bison.proportion_mean > 0.7


def test_deconvolve_ci_contains_mean():
    tax = _tax()
    reads = _make_clade_reads("9", 50, 200.0, "10", 50, 200.0)
    result = deconvolve_clade(
        "7", "s1", reads, tax, ["9", "10"],
        {"9": 1.0, "10": 1.0}, {"9": "uniform", "10": "uniform"},
    )
    for sp in result.species:
        assert sp.proportion_ci_low <= sp.proportion_mean <= sp.proportion_ci_high


def test_deconvolve_proportions_sum_to_one():
    tax = _tax()
    reads = _make_clade_reads("9", 60, 180.0, "10", 40, 160.0)
    result = deconvolve_clade(
        "7", "s1", reads, tax, ["9", "10"],
        {"9": 1.0, "10": 1.0}, {"9": "uniform", "10": "uniform"},
    )
    total = sum(sp.proportion_mean for sp in result.species)
    assert total == pytest.approx(1.0, abs=1e-5)


def test_deconvolve_eco_prior_boosts_proportion():
    """Eco support on species A raises its proportion even when reads are even."""
    tax = _tax()
    reads = _make_clade_reads("9", 50, 150.0, "10", 50, 150.0)
    # Give Bison bison (9) strong eco prior.
    alphas_eco = {"9": 5.0, "10": 1.0}
    alphas_flat = {"9": 1.0, "10": 1.0}
    evidence = {"9": "eco", "10": "uniform"}

    result_eco = deconvolve_clade("7", "s1", reads, tax, ["9", "10"], alphas_eco, evidence)
    result_flat = deconvolve_clade("7", "s1", reads, tax, ["9", "10"], alphas_flat, evidence)

    bison_eco = next(sp for sp in result_eco.species if sp.taxid == "9").proportion_mean
    bison_flat = next(sp for sp in result_flat.species if sp.taxid == "9").proportion_mean
    assert bison_eco > bison_flat, "Eco prior should inflate Bison bison proportion"


# ── 6. run_deconvolution ──────────────────────────────────────────────────────

def test_run_deconvolution_returns_result():
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=60),
        _summary("10", "Bos taurus", "species", hard_reads=40),
    ]
    reads = _make_clade_reads("9", 60, 200.0, "10", 40, 100.0)
    results = run_deconvolution(
        tax, summaries, reads,
        min_reads_per_species=10, min_reads_clade=20,
    )
    assert len(results) >= 1
    # Bovidae (7) should appear in results
    clade_taxids = {r.clade_taxid for r in results}
    assert "7" in clade_taxids


def test_run_deconvolution_empty_when_no_ambiguous_clades():
    tax = _tax()
    summaries = [_summary("9", "Bison bison", "species", hard_reads=100)]
    reads = [_assignment("9", read_id=f"r{i}") for i in range(100)]
    results = run_deconvolution(tax, summaries, reads)
    assert results == []


# ── 7. deconvolution_to_rows ─────────────────────────────────────────────────

def test_deconvolution_to_rows_structure():
    sp = SpeciesEstimate(
        taxid="9", name="Bison bison",
        proportion_mean=0.75, proportion_ci_low=0.65, proportion_ci_high=0.85,
        bayes_factor=3.0, supporting_reads=60, prior_alpha=1.0, prior_evidence="eco",
    )
    result = DeconvolutionResult(
        clade_taxid="7", clade_name="Bovidae", clade_rank="family",
        sample_id="s1", n_reads_total=80, n_species_tested=2,
        species=[sp], converged=True, n_em_iterations=12,
    )
    rows = deconvolution_to_rows([result])
    assert len(rows) == 1
    row = rows[0]
    assert row["clade_taxid"] == "7"
    assert row["species_taxid"] == "9"
    assert row["proportion_mean"] == pytest.approx(0.75)
    assert row["bayes_factor"] == pytest.approx(3.0)
    assert row["converged"] is True


# ── 8. Mini-DB enrichment tests ───────────────────────────────────────────────

def test_mini_db_enrichment_improves_discrimination(tmp_path):
    """build_clade_mini_db + enrich_alignment_evidence improve species A proportion."""
    tax = _tax()

    # Baseline: 50/50 read split, same bitscores → uniform deconvolution
    reads_base = _make_clade_reads("9", 50, 150.0, "10", 50, 150.0)

    # Enriched: mock enrich_alignment_evidence to raise species 9 bitscore to 300
    def _mock_enrich(clade_reads, mini_db_prefix, query_fasta, threads, workdir, verbose=False):
        enriched = []
        for r in clade_reads:
            if r.assigned_taxid == "9":
                new_json = json.dumps([{"taxid": "9", "bitscore": 300.0}])
                enriched.append(dataclasses.replace(r, alignment_evidence_json=new_json))
            else:
                enriched.append(r)
        return enriched

    dummy_prefix = Path("/tmp/dummy_mini_db_prefix")

    with patch("fillet.builddb.build_clade_mini_db", return_value=dummy_prefix) as mock_build, \
         patch("fillet.deconvolution.enrich_alignment_evidence", side_effect=_mock_enrich) as mock_enrich:

        summaries = [
            _summary("9", "Bison bison", "species", hard_reads=50),
            _summary("10", "Bos taurus", "species", hard_reads=50),
        ]
        results_enriched = run_deconvolution(
            tax, summaries, reads_base,
            min_reads_per_species=10, min_reads_clade=20,
            nodes_path=str(tmp_path / "nodes.dmp"),
            blast_db_dir=str(tmp_path / "blast_db"),
            query_fasta=tmp_path / "query.fa",
            use_mini_db=True,
        )

        assert mock_build.called, "build_clade_mini_db should have been called"
        assert mock_enrich.called, "enrich_alignment_evidence should have been called"

    results_base = run_deconvolution(
        tax, summaries, reads_base,
        min_reads_per_species=10, min_reads_clade=20,
        use_mini_db=False,
    )

    # Both should return results
    assert len(results_enriched) >= 1
    assert len(results_base) >= 1

    # Find Bovidae (7) result in both
    enr_bovidae = next((r for r in results_enriched if r.clade_taxid == "7"), None)
    base_bovidae = next((r for r in results_base if r.clade_taxid == "7"), None)
    assert enr_bovidae is not None
    assert base_bovidae is not None

    enr_bison = next(sp for sp in enr_bovidae.species if sp.taxid == "9")
    base_bison = next(sp for sp in base_bovidae.species if sp.taxid == "9")

    assert enr_bison.proportion_mean > base_bison.proportion_mean, (
        "Enriched alignment evidence should give Bison bison higher proportion"
    )


def test_run_deconvolution_no_mini_db_when_no_blast_dir():
    """run_deconvolution with blast_db_dir=None completes without error."""
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=60),
        _summary("10", "Bos taurus", "species", hard_reads=40),
    ]
    reads = _make_clade_reads("9", 60, 200.0, "10", 40, 100.0)

    # Should not raise even though blast_db_dir=None disables mini-DB
    results = run_deconvolution(
        tax, summaries, reads,
        min_reads_per_species=10, min_reads_clade=20,
        blast_db_dir=None,
        nodes_path=None,
        use_mini_db=True,   # use_mini_db=True but no blast_db_dir → no-op
    )
    assert isinstance(results, list)
    assert len(results) >= 1  # deconvolution still runs using main-DB evidence


def test_enrich_alignment_evidence_merges_correctly(tmp_path):
    """enrich_alignment_evidence merges mini-DB hits correctly."""
    tax = _tax()

    # Two reads with existing evidence for taxid 9606 at bitscore 100
    existing_json = json.dumps([{"taxid": "9606", "bitscore": 100.0}])
    read_a = ReadAssignment(
        read_id="r1",
        sample_id="s1",
        assigned_taxid="9606",
        assigned_name="Homo sapiens",
        assigned_rank="species",
        posterior=0.9,
        entropy=0.1,
        status="assigned",
        reason="",
        n_hits_raw=1,
        n_hits_used=1,
        best_hit_taxid="9606",
        best_hit_name="Homo sapiens",
        best_bitscore=100.0,
        best_pident=95.0,
        best_qcov=1.0,
        alignment_evidence_json=existing_json,
        read_sequence="ACGTACGTACGT",
    )
    read_b = dataclasses.replace(read_a, read_id="r2", read_sequence="TTTTGGGGCCCC")

    mini_db_prefix = tmp_path / "mini_db"

    # Mock lastal: emit one MAF block for taxid 9606 at bs=200 and taxid 9615 at bs=150
    mock_maf_content = (
        "# LAST version mock\n"
        "a score=200\n"
        "s ref1|taxid:9606 0 10 + 100 ACGTACGTAC\n"
        "s r1 0 10 + 12 ACGTACGTAC\n"
        "\n"
        "a score=150\n"
        "s ref2|taxid:9615 0 10 + 100 TTTTGGGGCC\n"
        "s r1 0 10 + 12 TTTTGGGGCC\n"
        "\n"
    )

    # Mock run_chunked_alignment to write fake MAF and mock iter_last_maf_hits
    from fillet.io import Hit

    mock_hits = [
        Hit(read_id="r1", subject_id="ref1|taxid:9606", taxid="9606",
            bitscore=200.0, evalue=1e-10, pident=95.0, aln_len=10),
        Hit(read_id="r1", subject_id="ref2|taxid:9615", taxid="9615",
            bitscore=150.0, evalue=1e-8, pident=90.0, aln_len=10),
    ]

    with patch("fillet.align.run_chunked_alignment") as mock_align, \
         patch("fillet.io.iter_last_maf_hits", return_value=iter(mock_hits)) as mock_parse:

        # Make the alignment write a dummy MAF file so the existence check passes
        def _write_dummy_maf(*args, **kwargs):
            output = kwargs.get("output")
            if output:
                Path(output).parent.mkdir(parents=True, exist_ok=True)
                Path(output).write_text("# mock maf\n", encoding="utf-8")

        mock_align.side_effect = _write_dummy_maf

        workdir = tmp_path / "work"
        result = enrich_alignment_evidence(
            clade_reads=[read_a, read_b],
            mini_db_prefix=mini_db_prefix,
            query_fasta=tmp_path / "query.fa",
            threads=2,
            workdir=workdir,
            verbose=False,
        )

    assert len(result) == 2

    # read_a should have enriched evidence
    r1_out = next(r for r in result if r.read_id == "r1")
    evidence = _parse_alignment_evidence(r1_out.alignment_evidence_json)

    # taxid 9606: max(100, 200) = 200
    assert evidence.get("9606") == pytest.approx(200.0), \
        f"taxid 9606 bitscore should be 200 (max kept), got {evidence.get('9606')}"

    # taxid 9615: new hit at 150
    assert evidence.get("9615") == pytest.approx(150.0), \
        f"taxid 9615 bitscore should be 150 (new), got {evidence.get('9615')}"

    # read_b: no mini hits (mock only returns hits for r1) → unchanged evidence
    r2_out = next(r for r in result if r.read_id == "r2")
    ev_b = _parse_alignment_evidence(r2_out.alignment_evidence_json)
    assert ev_b.get("9606") == pytest.approx(100.0), \
        "read_b evidence for 9606 should remain 100 (no mini hit for r2)"


def test_enrich_alignment_evidence_last_m_defaults_to_1000_and_is_threaded(tmp_path):
    """enrich_alignment_evidence() had no last_m parameter at all -- its
    run_chunked_alignment() call silently used LAST's own -m 10 default for
    every mini-DB re-alignment, the same silent sensitivity-gap bug fixed
    elsewhere for metagenome/batch/batch-metagenome/run-align/workflow.
    A mini-DB is, if anything, the case MOST deserving of a high -m (it's
    explicitly small). Fixed by adding a last_m=1000 default parameter,
    threaded through to run_chunked_alignment()."""
    tax = _tax()
    read_a = ReadAssignment(
        read_id="r1", sample_id="s1", assigned_taxid="9606",
        assigned_name="Homo sapiens", assigned_rank="species",
        posterior=0.9, entropy=0.1, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1, best_hit_taxid="9606",
        best_hit_name="Homo sapiens", best_bitscore=100.0, best_pident=95.0,
        best_qcov=1.0, alignment_evidence_json="[]", read_sequence="ACGTACGTACGT",
    )

    def _write_dummy_maf(*args, **kwargs):
        output = kwargs.get("output")
        if output:
            Path(output).parent.mkdir(parents=True, exist_ok=True)
            Path(output).write_text("# mock maf\n", encoding="utf-8")

    with patch("fillet.align.run_chunked_alignment") as mock_align, \
         patch("fillet.io.iter_last_maf_hits", return_value=iter([])):
        mock_align.side_effect = _write_dummy_maf
        enrich_alignment_evidence(
            clade_reads=[read_a],
            mini_db_prefix=tmp_path / "mini_db",
            query_fasta=tmp_path / "query.fa",
            threads=2,
            workdir=tmp_path / "work_default",
            verbose=False,
        )
        assert mock_align.call_args.kwargs["last_m"] == 1000

    with patch("fillet.align.run_chunked_alignment") as mock_align, \
         patch("fillet.io.iter_last_maf_hits", return_value=iter([])):
        mock_align.side_effect = _write_dummy_maf
        enrich_alignment_evidence(
            clade_reads=[read_a],
            mini_db_prefix=tmp_path / "mini_db",
            query_fasta=tmp_path / "query.fa",
            threads=2,
            workdir=tmp_path / "work_override",
            verbose=False,
            last_m=10,
        )
        assert mock_align.call_args.kwargs["last_m"] == 10


# ── Phase 2: alignment-informed mini-DB tier selection ───────────────────────

def _mock_taxonomy(is_descendant_map: dict) -> MagicMock:
    """Build a mock Taxonomy where is_descendant returns values from the map.

    Map keys are (child, parent) tuples; any absent pair returns False.
    """
    tax = MagicMock(spec=Taxonomy)
    tax.is_descendant.side_effect = lambda child, parent: \
        is_descendant_map.get((child, parent), False)
    return tax


def test_infer_clade_ref_mode_eukaryote():
    """Clades under Eukaryota (2759) → 'mini-db' (organelle-first)."""
    tax = _mock_taxonomy({("9606", "2759"): True})
    assert _infer_clade_ref_mode("9606", tax) == "mini-db"


def test_infer_clade_ref_mode_eukaryote_taxid_is_root():
    """Clade taxid == Eukaryota root itself → 'mini-db'."""
    tax = _mock_taxonomy({})  # no is_descendant calls needed; tid == root check
    assert _infer_clade_ref_mode("2759", tax) == "mini-db"


def test_infer_clade_ref_mode_bacteria():
    """Clades under Bacteria (2) → 'mini-db-prok' (no organelle slots)."""
    tax = _mock_taxonomy({("1234", "2"): True})
    assert _infer_clade_ref_mode("1234", tax) == "mini-db-prok"


def test_infer_clade_ref_mode_archaea():
    """Clades under Archaea (2157) → 'mini-db-prok'."""
    tax = _mock_taxonomy({("5678", "2157"): True})
    assert _infer_clade_ref_mode("5678", tax) == "mini-db-prok"


def test_infer_clade_ref_mode_virus():
    """Clades under Viruses (10239) → 'mini-db-prok'."""
    tax = _mock_taxonomy({("9999", "10239"): True})
    assert _infer_clade_ref_mode("9999", tax) == "mini-db-prok"


def test_infer_clade_ref_mode_mammal_uses_sedadna():
    """Clades under Mammalia (40674) → 'mini-db-euk-sedadna' (organelle+barcode only)."""
    tax = _mock_taxonomy({
        ("33554", "2759"): True,   # Carnivora under Eukaryota
        ("33554", "40674"): True,  # Carnivora under Mammalia
    })
    assert _infer_clade_ref_mode("33554", tax) == "mini-db-euk-sedadna"


def test_infer_clade_ref_mode_aves_uses_sedadna():
    """Clades under Aves (8782) → 'mini-db-euk-sedadna'."""
    tax = _mock_taxonomy({
        ("8825", "2759"): True,  # Passeriformes under Eukaryota
        ("8825", "8782"): True,  # Passeriformes under Aves
    })
    assert _infer_clade_ref_mode("8825", tax) == "mini-db-euk-sedadna"


def test_infer_clade_ref_mode_non_mammal_euk_uses_mini_db():
    """Eukaryote clade NOT under Mammalia or Aves → 'mini-db' (generic)."""
    tax = _mock_taxonomy({
        ("9606_plant", "2759"): True,  # plant clade under Eukaryota
        # NOT under 40674 (Mammalia) or 8782 (Aves)
    })
    assert _infer_clade_ref_mode("9606_plant", tax) == "mini-db"


def test_infer_clade_ref_mode_mammalia_root_itself():
    """Clade taxid == Mammalia root itself → 'mini-db-euk-sedadna'."""
    tax = _mock_taxonomy({})  # no descendant lookups needed; tid == root check
    assert _infer_clade_ref_mode("40674", tax) == "mini-db-euk-sedadna"


def test_infer_clade_ref_mode_mixed():
    """Clade not clearly in any domain → 'mini-db-mixed'."""
    tax = _mock_taxonomy({})  # all is_descendant calls return False
    assert _infer_clade_ref_mode("99999", tax) == "mini-db-mixed"


def test_infer_clade_ref_mode_prok_taxid_is_root():
    """Clade taxid == Bacteria root itself → 'mini-db-prok'."""
    tax = _mock_taxonomy({})
    assert _infer_clade_ref_mode("2", tax) == "mini-db-prok"


def test_run_deconvolution_auto_does_not_pass_auto_to_build_clade_mini_db(tmp_path):
    """run_deconvolution with mini_db_ref_mode='auto' resolves to a specific
    mode before calling build_clade_mini_db — never passes the literal 'auto'.
    """
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=60),
        _summary("10", "Bos taurus", "species", hard_reads=40),
    ]
    reads = _make_clade_reads("9", 60, 200.0, "10", 40, 100.0)

    captured_modes = []

    def _fake_build(clade_taxid, nodes_path, blast_db_dir, output_dir,
                    ref_mode="mini-db", **kwargs):
        captured_modes.append(ref_mode)
        return None  # signal "build failed / skip"

    with patch("fillet.builddb.build_clade_mini_db", side_effect=_fake_build):
        run_deconvolution(
            tax, summaries, reads,
            min_reads_per_species=10, min_reads_clade=20,
            blast_db_dir=tmp_path / "blastdb",
            nodes_path=tmp_path / "nodes.dmp",
            mini_db_ref_mode="auto",
            use_mini_db=True,
        )

    assert captured_modes, "build_clade_mini_db should have been called"
    for mode in captured_modes:
        assert mode != "auto", f"'auto' should be resolved before calling build_clade_mini_db, got: {mode!r}"
        assert mode in ("mini-db", "mini-db-prok", "mini-db-mixed"), \
            f"Unexpected ref_mode: {mode!r}"


def test_run_deconvolution_explicit_ref_mode_bypasses_inference(tmp_path):
    """An explicit mini_db_ref_mode string is passed through unchanged."""
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=60),
        _summary("10", "Bos taurus", "species", hard_reads=40),
    ]
    reads = _make_clade_reads("9", 60, 200.0, "10", 40, 100.0)

    captured_modes = []

    def _fake_build(clade_taxid, nodes_path, blast_db_dir, output_dir,
                    ref_mode="mini-db", **kwargs):
        captured_modes.append(ref_mode)
        return None

    with patch("fillet.builddb.build_clade_mini_db", side_effect=_fake_build):
        run_deconvolution(
            tax, summaries, reads,
            min_reads_per_species=10, min_reads_clade=20,
            blast_db_dir=tmp_path / "blastdb",
            nodes_path=tmp_path / "nodes.dmp",
            mini_db_ref_mode="mini-db-prok",  # explicit override
            use_mini_db=True,
        )

    assert captured_modes, "build_clade_mini_db should have been called"
    assert all(m == "mini-db-prok" for m in captured_modes), \
        f"Explicit mode should be passed unchanged, got: {captured_modes}"


# ---------------------------------------------------------------------------
# _beta_ci
# ---------------------------------------------------------------------------

def test_beta_ci_bounds_in_unit_interval():
    from fillet.deconvolution import _beta_ci
    lo, hi = _beta_ci(5.0, 5.0)
    assert 0.0 <= lo <= hi <= 1.0


def test_beta_ci_lo_less_than_hi():
    from fillet.deconvolution import _beta_ci
    lo, hi = _beta_ci(2.0, 8.0)
    assert lo < hi


def test_beta_ci_symmetric_for_equal_params():
    from fillet.deconvolution import _beta_ci
    lo, hi = _beta_ci(5.0, 5.0)
    # Symmetric beta → CI centered near 0.5
    assert abs((lo + hi) / 2 - 0.5) < 0.1


def test_beta_ci_low_count_wider_than_high_count():
    from fillet.deconvolution import _beta_ci
    lo_narrow, hi_narrow = _beta_ci(50.0, 50.0)
    lo_wide, hi_wide = _beta_ci(2.0, 2.0)
    assert (hi_narrow - lo_narrow) < (hi_wide - lo_wide), \
        "High-count Beta should produce narrower CI than low-count"


# ---------------------------------------------------------------------------
# deconvolution.py coverage gaps
# ---------------------------------------------------------------------------

def test_prior_fos_multiplies():
    """Lines 205-206: fos_support = True multiplies alpha by _FOS_MULT (2.0)."""
    ts = _summary("9", "Bison bison", "species", fos=True)
    alphas, evidence = _build_prior_alpha(["9"], "s1", {("s1", "9"): ts}, base_alpha=1.0)
    from fillet.deconvolution import _FOS_MULT
    assert alphas["9"] == pytest.approx(_FOS_MULT)
    assert "fos" in evidence["9"]


def test_prior_high_blank_suppresses():
    """Lines 211-212: blank_fraction > _HIGH_BLANK_THRESHOLD multiplies alpha by _HIGH_BLANK_MULT."""
    from fillet.deconvolution import _HIGH_BLANK_THRESHOLD, _HIGH_BLANK_MULT
    ts = _summary("9", "Bison bison", "species", blank_fraction=_HIGH_BLANK_THRESHOLD + 0.1)
    alphas, evidence = _build_prior_alpha(["9"], "s1", {("s1", "9"): ts}, base_alpha=1.0)
    assert alphas["9"] == pytest.approx(_HIGH_BLANK_MULT)
    assert "high_blank" in evidence["9"]


def test_prior_high_damage_boosts():
    """Lines 214-215: mean_damage_score >= _HIGH_DAMAGE_THRESHOLD multiplies alpha by _HIGH_DAMAGE_MULT."""
    from fillet.deconvolution import _HIGH_DAMAGE_THRESHOLD, _HIGH_DAMAGE_MULT
    ts = _summary("9", "Bison bison", "species", mean_damage=_HIGH_DAMAGE_THRESHOLD)
    alphas, evidence = _build_prior_alpha(["9"], "s1", {("s1", "9"): ts}, base_alpha=1.0)
    assert alphas["9"] == pytest.approx(_HIGH_DAMAGE_MULT)
    assert "damage" in evidence["9"]


def test_prior_low_breadth_suppresses():
    """Lines 220-221: breadth 0 < x < _LOW_BREADTH_THRESHOLD multiplies alpha by _LOW_BREADTH_MULT."""
    from fillet.deconvolution import _LOW_BREADTH_THRESHOLD, _LOW_BREADTH_MULT
    ts = _summary("9", "Bison bison", "species", breadth=_LOW_BREADTH_THRESHOLD - 0.01)
    alphas, evidence = _build_prior_alpha(["9"], "s1", {("s1", "9"): ts}, base_alpha=1.0)
    assert alphas["9"] == pytest.approx(_LOW_BREADTH_MULT)
    assert "low_breadth" in evidence["9"]


def test_beta_ci_fallback_without_scipy(monkeypatch):
    """Lines 236-241: normal approximation when scipy.stats import fails."""
    from fillet.deconvolution import _beta_ci
    import builtins
    real_import = builtins.__import__
    def _block_scipy(name, *args, **kwargs):
        if name == "scipy.stats":
            raise ImportError("scipy not available")
        return real_import(name, *args, **kwargs)
    monkeypatch.setattr(builtins, "__import__", _block_scipy)
    lo, hi = _beta_ci(5.0, 5.0)
    assert 0.0 <= lo <= hi <= 1.0


def test_deconvolve_zero_emission_read_gets_uniform():
    """Line 289: when total emissions sum to 0, use uniform responsibilities."""
    tax = _tax()
    # Use alignment_json with no entries → all emissions = 0 → uniform fallback
    reads = [
        _assignment("9", read_id="r1", alignment_json="[]"),
        _assignment("10", read_id="r2", alignment_json="[]"),
    ]
    alphas = {"9": 1.0, "10": 1.0}
    evidence = {"9": "uniform", "10": "uniform"}
    result = deconvolve_clade(
        clade_taxid="7",
        sample_id="s1",
        clade_assignments=reads,
        taxonomy=tax,
        species_taxids=["9", "10"],
        prior_alphas=alphas,
        prior_evidence=evidence,
    )
    # Both species should get roughly equal proportions
    props = {sp.taxid: sp.proportion_mean for sp in result.species}
    assert abs(props["9"] - props["10"]) < 0.2


def test_detect_no_ranked_ancestor_continues():
    """Line 539: taxa with no ranked ancestor at target rank are skipped.

    In the synthetic taxonomy, Bos taurus (10) has no genus ancestor (parent is
    Bovidae/family directly).  With target_ranks=("genus",), ranked_ancestor("10",
    ["genus"]) returns None → line 539 continue fires.
    """
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=50),
        _summary("10", "Bos taurus", "species", hard_reads=50),
    ]
    assignments = (
        [_assignment("9", read_id=f"r{i}") for i in range(50)]
        + [_assignment("10", read_id=f"s{i}") for i in range(50)]
    )
    # With target_ranks=("genus",):
    # - Bison bison (9) → genus Bison (8) → key ("8", "s1")
    # - Bos taurus (10) → no genus → None → continue (line 539)
    # Bison (8) has only one qualifying species → no ambiguity
    clades = detect_ambiguous_clades(
        tax, summaries, assignments, min_reads_per_species=10, target_ranks=("genus",)
    )
    clade_taxids = {c for c, _ in clades}
    # Bison genus (8) has only one qualifying species → NOT flagged
    assert "8" not in clade_taxids


def test_detect_non_species_rank_skipped():
    """Line 539: summaries with non-species/subspecies rank are skipped."""
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=50),
        _summary("10", "Bos taurus", "species", hard_reads=50),
        _summary("7", "Bovidae", "family", hard_reads=100),  # non-species → continue at 539
    ]
    assignments = (
        [_assignment("9", read_id=f"r{i}") for i in range(50)]
        + [_assignment("10", read_id=f"s{i}") for i in range(50)]
    )
    clades = detect_ambiguous_clades(
        tax, summaries, assignments, min_reads_per_species=10, target_ranks=("family",)
    )
    # Both species qualify → Bovidae (7) flagged (the genus summary does not affect detection)
    clade_taxids = {c for c, _ in clades}
    assert "7" in clade_taxids


def test_detect_below_min_reads_clade_skipped():
    """Line 558: clades where total qualifying reads < min_reads_clade are skipped."""
    tax = _tax()
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=5),
        _summary("10", "Bos taurus", "species", hard_reads=5),
    ]
    assignments = (
        [_assignment("9", read_id=f"r{i}") for i in range(5)]
        + [_assignment("10", read_id=f"s{i}") for i in range(5)]
    )
    clades = detect_ambiguous_clades(
        tax, summaries, assignments,
        min_reads_per_species=2,
        min_reads_clade=100,  # total=10 < 100 → skip
    )
    assert clades == []


def test_enrich_no_reads_with_sequence_returns_unchanged(tmp_path):
    """Lines 395-397: enrich_alignment_evidence returns input when no reads have read_sequence."""
    reads = [
        dataclasses.replace(_assignment("9", read_id="r1"), read_sequence=None),
        dataclasses.replace(_assignment("10", read_id="r2"), read_sequence=None),
    ]
    result = enrich_alignment_evidence(
        clade_reads=reads,
        mini_db_prefix=tmp_path / "db",
        query_fasta=None,
        threads=1,
        workdir=tmp_path / "work",
        verbose=True,
    )
    assert result is reads  # exactly the same list returned


def test_enrich_lastal_failure_returns_original(tmp_path):
    """Lines 429-432: lastal exception → return original reads unchanged."""
    reads = [
        dataclasses.replace(_assignment("9", read_id="r1"), read_sequence="ACGT"),
    ]
    with patch("fillet.align.run_chunked_alignment", side_effect=RuntimeError("lastal failed")):
        result = enrich_alignment_evidence(
            clade_reads=reads,
            mini_db_prefix=tmp_path / "db",
            query_fasta=None,
            threads=1,
            workdir=tmp_path / "work",
            verbose=True,
        )
    assert result is reads


def test_enrich_empty_maf_returns_original(tmp_path):
    """Line 435: empty MAF file after lastal → return original reads unchanged."""
    reads = [
        dataclasses.replace(_assignment("9", read_id="r1"), read_sequence="ACGT"),
    ]
    # Patch run_chunked_alignment to succeed but not create the MAF file
    with patch("fillet.align.run_chunked_alignment", return_value=None):
        result = enrich_alignment_evidence(
            clade_reads=reads,
            mini_db_prefix=tmp_path / "db",
            query_fasta=None,
            threads=1,
            workdir=tmp_path / "work",
        )
    assert result is reads


def test_enrich_no_hits_in_maf_returns_original(tmp_path):
    """Line 453: MAF produces no valid taxid hits → mini_hits empty → return original."""
    reads = [
        dataclasses.replace(_assignment("9", read_id="r1"), read_sequence="ACGTTACGTTACGT"),
    ]
    # Create a real MAF with no |taxid: in subject names and no acc2taxid
    workdir = tmp_path / "work"
    workdir.mkdir(parents=True)

    def _write_empty_maf(aligner, query, output, **kwargs):
        # Write a MAF with a block that has no taxid in subject name
        output.write_text(
            "a score=200.0\n"
            "s NoTaxidRef\t0\t10\t+\t100\tACGTTACGTTAC\n"
            "s r1\t0\t10\t+\t14\tACGTTACGTTAC\n\n",
            encoding="utf-8",
        )

    with patch("fillet.align.run_chunked_alignment", side_effect=_write_empty_maf):
        result = enrich_alignment_evidence(
            clade_reads=reads,
            mini_db_prefix=tmp_path / "db",
            query_fasta=None,
            threads=1,
            workdir=workdir,
        )
    assert result is reads


def test_enrich_maf_parse_exception_returns_original(tmp_path):
    """Lines 447-450: exception during MAF parsing → return original reads unchanged."""
    reads = [
        dataclasses.replace(_assignment("9", read_id="r1"), read_sequence="ACGT"),
    ]
    workdir = tmp_path / "work"
    workdir.mkdir(parents=True)

    def _write_valid_maf_then_fail(aligner, query, output, **kwargs):
        output.write_text(
            "a score=200.0\n"
            "s ref|taxid:9999\t0\t4\t+\t100\tACGT\n"
            "s r1\t0\t4\t+\t4\tACGT\n\n",
            encoding="utf-8",
        )

    with patch("fillet.align.run_chunked_alignment", side_effect=_write_valid_maf_then_fail):
        with patch("fillet.io.iter_last_maf_hits", side_effect=RuntimeError("parse failed")):
            result = enrich_alignment_evidence(
                clade_reads=reads,
                mini_db_prefix=tmp_path / "db",
                query_fasta=None,
                threads=1,
                workdir=workdir,
                verbose=True,
            )
    assert result is reads


def _make_run_deconv_data():
    """Build minimal taxonomy, summaries, and assignments for run_deconvolution tests."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=30),
        _summary("10", "Bos taurus", "species", hard_reads=30),
        _summary("8", "Bison", "genus", hard_reads=60),  # non-species → line 643 continue
    ]
    assignments = (
        [_assignment("9", read_id=f"r{i}") for i in range(30)]
        + [_assignment("10", read_id=f"s{i}") for i in range(30)]
    )
    return tax, summaries, assignments


def test_run_deconvolution_non_species_summary_skipped_in_phase2():
    """Line 643: non-species/subspecies summaries skipped in run_deconvolution species loop."""
    tax, summaries, assignments = _make_run_deconv_data()
    results = run_deconvolution(
        taxonomy=tax,
        summaries=summaries,
        assignments=assignments,
        min_reads_per_species=10,
        min_reads_clade=20,
        use_mini_db=False,
    )
    # Should still detect Bovidae (7) ambiguity and produce a result
    assert any(r.clade_taxid == "7" for r in results)


def test_run_deconvolution_skips_clade_with_fewer_than_min_species(tmp_path):
    """Line 724: clade where species_taxids < min_species is skipped in Phase 2."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Only one species with enough reads → clade has 1 species → skipped at 724
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=50),
        _summary("10", "Bos taurus", "species", hard_reads=3),  # below min_reads_per_species
    ]
    assignments = (
        [_assignment("9", read_id=f"r{i}") for i in range(50)]
        + [_assignment("10", read_id=f"s{i}") for i in range(3)]
    )
    # detect_ambiguous_clades would not flag Bovidae since only 1 qualifying species
    results = run_deconvolution(
        taxonomy=tax,
        summaries=summaries,
        assignments=assignments,
        min_reads_per_species=10,
        min_reads_clade=5,
        use_mini_db=False,
    )
    assert results == []


def test_run_deconvolution_enrichment_exception_falls_back(tmp_path):
    """Lines 748-749: enrichment exception during Phase 2 is caught and falls back."""
    tax, summaries, assignments = _make_run_deconv_data()
    with patch("fillet.align.run_chunked_alignment", return_value=None):
        results = run_deconvolution(
            taxonomy=tax,
            summaries=summaries[:2],  # only species summaries
            assignments=assignments,
            min_reads_per_species=10,
            min_reads_clade=20,
            use_mini_db=False,
        )
    assert isinstance(results, list)


def test_run_deconvolution_clade_reads_below_min_skipped():
    """Line 733: clade where actual assignments < min_reads_clade is skipped in Phase 2.

    Summaries say 50 reads each (so detect_ambiguous_clades flags the clade),
    but only 3 reads are in assignments → len(clade_reads)=3 < min_reads_clade=20.
    """
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # High cumulative_hard_reads in summaries to pass detect
    summaries = [
        _summary("9", "Bison bison", "species", hard_reads=50),
        _summary("10", "Bos taurus", "species", hard_reads=50),
    ]
    # But only 3 actual assignments — fewer than min_reads_clade=20
    assignments = [_assignment("9", read_id=f"r{i}") for i in range(3)]
    results = run_deconvolution(
        taxonomy=tax,
        summaries=summaries,
        assignments=assignments,
        min_reads_per_species=10,
        min_reads_clade=20,  # 3 < 20 → skip
        use_mini_db=False,
    )
    assert results == []


def test_run_deconvolution_parallel_mini_db(tmp_path):
    """Lines 713-718: max_parallel_mini_dbs > 1 uses ThreadPoolExecutor path."""
    from fillet.builddb import LastDbTimeoutError
    tax, summaries, assignments = _make_run_deconv_data()
    summaries_only = summaries[:2]  # only species summaries

    # Mock build_clade_mini_db to raise LastDbTimeoutError → timeout handler (lines 694-699)
    with patch("fillet.builddb.build_clade_mini_db", side_effect=LastDbTimeoutError("timeout")):
        results = run_deconvolution(
            taxonomy=tax,
            summaries=summaries_only,
            assignments=assignments,
            min_reads_per_species=10,
            min_reads_clade=20,
            use_mini_db=True,
            blast_db_dir=tmp_path / "blast",
            nodes_path=tmp_path / "nodes.dmp",
            deconv_db_dir=tmp_path / "deconv",
            max_parallel_mini_dbs=2,  # triggers parallel path (lines 713-718)
        )
    # Even with timeout, EM still runs on main-DB evidence
    assert isinstance(results, list)


def test_run_deconvolution_mini_db_build_exception_handler(tmp_path):
    """Lines 700-705: generic exception in mini-DB build is caught, prefix set to None."""
    tax, summaries, assignments = _make_run_deconv_data()
    summaries_only = summaries[:2]

    with patch("fillet.builddb.build_clade_mini_db", side_effect=RuntimeError("unexpected")):
        results = run_deconvolution(
            taxonomy=tax,
            summaries=summaries_only,
            assignments=assignments,
            min_reads_per_species=10,
            min_reads_clade=20,
            use_mini_db=True,
            blast_db_dir=tmp_path / "blast",
            nodes_path=tmp_path / "nodes.dmp",
            deconv_db_dir=tmp_path / "deconv",
            max_parallel_mini_dbs=1,
        )
    assert isinstance(results, list)
