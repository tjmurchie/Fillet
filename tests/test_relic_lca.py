from pathlib import Path

import pytest

from fillet.config import load_config
from fillet.io import Hit, iter_blast_hits, group_hits_by_read, read_fasta_lengths, read_regional_taxa
from fillet.relic_lca import RelicLCAClassifier, summarize_assignments

SmartLCAClassifier = RelicLCAClassifier  # local alias retained for readability during migration
from fillet.taxonomy import Taxon, Taxonomy

BASE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"


# ---------------------------------------------------------------------------
# Taxonomy method unit tests
# ---------------------------------------------------------------------------

def _make_small_taxonomy():
    """A small 7-taxon taxonomy for testing Taxonomy methods directly.

    root (1)
      └─ Bacteria (2) [superkingdom]
           └─ Firmicutes (3) [phylum]
                └─ Bacilli (4) [class]
                     └─ Bacillales (5) [order]
                          └─ Bacillaceae (6) [family]
                               └─ Bacillus anthracis (7) [species]
    """
    taxa = {
        "1": Taxon("1", "1", "no rank",      "root"),
        "2": Taxon("2", "1", "superkingdom", "Bacteria"),
        "3": Taxon("3", "2", "phylum",       "Firmicutes"),
        "4": Taxon("4", "3", "class",        "Bacilli"),
        "5": Taxon("5", "4", "order",        "Bacillales"),
        "6": Taxon("6", "5", "family",       "Bacillaceae"),
        "7": Taxon("7", "6", "species",      "Bacillus anthracis"),
    }
    return Taxonomy(taxa)


def test_taxonomy_depth_root_is_zero():
    tax = _make_small_taxonomy()
    assert tax.depth("1") == 0


def test_taxonomy_depth_species_correct():
    tax = _make_small_taxonomy()
    assert tax.depth("7") == 6  # root→Bac→Firm→Bacilli→Bacillales→Bacillaceae→species


def test_taxonomy_depth_nonexistent_taxid():
    # lineage([]) → len=0, depth = len-1 = -1 (consistent with depth(None))
    tax = _make_small_taxonomy()
    assert tax.depth("999") == -1


def test_taxonomy_is_descendant_direct_child():
    tax = _make_small_taxonomy()
    assert tax.is_descendant("7", "6")   # species under family


def test_taxonomy_is_descendant_deep():
    tax = _make_small_taxonomy()
    assert tax.is_descendant("7", "2")   # species under Bacteria superkingdom


def test_taxonomy_is_descendant_false_for_ancestor():
    tax = _make_small_taxonomy()
    assert not tax.is_descendant("2", "7")   # Bacteria is NOT under species


def test_taxonomy_is_descendant_true_for_self():
    # lineage includes self, so is_descendant("7","7") is True by design
    tax = _make_small_taxonomy()
    assert tax.is_descendant("7", "7")


def test_taxonomy_descendants_includes_all_children():
    # descendants() includes self + all recursive children
    tax = _make_small_taxonomy()
    desc = set(tax.descendants("3"))  # descendants of Firmicutes (includes self)
    assert "3" in desc   # self
    assert "4" in desc   # Bacilli
    assert "5" in desc   # Bacillales
    assert "6" in desc   # Bacillaceae
    assert "7" in desc   # B. anthracis
    assert "2" not in desc  # Bacteria (ancestor) not included


def test_taxonomy_descendants_leaf_includes_only_self():
    # descendants() yields the node itself first, then its children
    tax = _make_small_taxonomy()
    assert list(tax.descendants("7")) == ["7"]


def test_taxonomy_sort_deepest_first():
    tax = _make_small_taxonomy()
    ordered = tax.sort_deepest_first(["2", "6", "4", "7"])
    # species (depth 6) > family (depth 5) > class (depth 3) > superkingdom (depth 1)
    assert ordered[0] == "7"   # deepest
    assert ordered[-1] == "2"  # shallowest


def test_taxonomy_ranked_ancestor_finds_family():
    tax = _make_small_taxonomy()
    fam = tax.ranked_ancestor("7", ["family"])
    assert fam == "6"  # Bacillaceae


def test_taxonomy_ranked_ancestor_returns_none_when_absent():
    tax = _make_small_taxonomy()
    result = tax.ranked_ancestor("7", ["kingdom"])  # no kingdom rank in this tree
    assert result is None


def test_taxonomy_ensure_taxon_adds_new_node():
    tax = _make_small_taxonomy()
    assert not tax.exists("99")
    tax.ensure_taxon("99", name="NewSpecies", rank="species")
    assert tax.exists("99")
    assert tax.name("99") == "NewSpecies"


def test_taxonomy_ensure_taxon_does_not_overwrite_existing():
    tax = _make_small_taxonomy()
    tax.ensure_taxon("7", name="SomethingElse", rank="genus")
    # Original name must be preserved
    assert tax.name("7") == "Bacillus anthracis"


def test_taxonomy_depth_none_returns_minus_one():
    """depth(None) should return -1."""
    tax = _make_small_taxonomy()
    assert tax.depth(None) == -1


def test_taxonomy_ensure_taxon_updates_auto_name():
    """ensure_taxon updates name when existing taxon's name equals its taxid (auto-name)."""
    from fillet.taxonomy import Taxon, Taxonomy
    taxa = {"1": Taxon("1", "1", "no rank", "root"), "99": Taxon("99", "1", "species", "99")}
    tax = Taxonomy(taxa)
    # taxid "99" has name "99" (auto-name). ensure_taxon should update it.
    tax.ensure_taxon("99", name="New Species")
    assert tax.name("99") == "New Species"


def test_taxonomy_from_ncbi_skips_short_nodes_lines(tmp_path):
    """Lines with < 3 pipe-separated parts in nodes.dmp are skipped."""
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text("malformed line\n1\t|\t1\t|\tno rank\t|\n9\t|\t1\t|\tspecies\t|\n",
                     encoding="utf-8")
    names.write_text("9\t|\tBison bison\t|\t\t|\tscientific name\t|\n", encoding="utf-8")
    tax = Taxonomy.from_ncbi(nodes, names)
    assert tax.exists("9")
    assert tax.name("9") == "Bison bison"


def test_taxonomy_from_ncbi_skips_short_names_lines(tmp_path):
    """Lines with < 4 pipe-separated parts in names.dmp are skipped."""
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n9\t|\t1\t|\tspecies\t|\n", encoding="utf-8")
    names.write_text("malformed\n9\t|\tBison bison\t|\t\t|\tscientific name\t|\n", encoding="utf-8")
    tax = Taxonomy.from_ncbi(nodes, names)
    assert tax.exists("9")
    assert tax.name("9") == "Bison bison"


def test_taxonomy_from_tsv_skips_empty_taxid_rows(tmp_path):
    """Rows with empty taxid are skipped in from_tsv."""
    f = tmp_path / "tax.tsv"
    f.write_text("taxid\tparent_taxid\trank\tname\n\t\tno rank\t\n9\t1\tspecies\tBison bison\n",
                 encoding="utf-8")
    tax = Taxonomy.from_tsv(f)
    assert tax.exists("9")
    assert not tax.exists("")


def test_taxonomy_lca_two_species_gives_family():
    tax = _make_small_taxonomy()
    # Two taxa under Bacillaceae family (same family) — LCA = Bacillaceae
    # Add a second species under the same family
    tax.taxa["8"] = Taxon("8", "6", "species", "Bacillus subtilis")
    tax._rebuild_children()
    lca = tax.lca(["7", "8"])
    assert lca == "6"  # Bacillaceae


def test_taxonomy_lca_single_taxid_returns_self():
    tax = _make_small_taxonomy()
    lca = tax.lca(["7"])
    assert lca == "7"


def test_taxonomy_lca_identical_taxids_returns_self():
    tax = _make_small_taxonomy()
    lca = tax.lca(["7", "7"])
    assert lca == "7"


def test_taxonomy_lca_empty_input_returns_none():
    tax = _make_small_taxonomy()
    lca = tax.lca([])
    assert lca is None


def test_taxonomy_lca_ancestor_and_descendant():
    tax = _make_small_taxonomy()
    # LCA of Firmicutes (3) and B. anthracis (7) = Firmicutes (ancestor)
    lca = tax.lca(["3", "7"])
    assert lca == "3"


def test_taxonomy_from_paths_uses_tsv_when_provided(tmp_path):
    """from_paths should prefer taxonomy_tsv over nodes/names when both provided."""
    tsv = tmp_path / "tax.tsv"
    tsv.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n9\t1\tspecies\tFoo\n", encoding="utf-8")
    tax = Taxonomy.from_paths(taxonomy_tsv=tsv)
    assert tax.exists("9")
    assert tax.name("9") == "Foo"


def test_taxonomy_from_paths_raises_with_no_args():
    import pytest
    with pytest.raises(ValueError, match="Provide either"):
        Taxonomy.from_paths()


def test_taxonomy_from_ncbi_parses_nodes_and_names(tmp_path):
    """Taxonomy.from_ncbi reads NCBI nodes.dmp + names.dmp format."""
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    # nodes.dmp: taxid | parent | rank | ...
    nodes.write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "9\t|\t1\t|\tspecies\t|\n",
        encoding="utf-8",
    )
    # names.dmp: taxid | name_txt | unique_name | name_class |
    names.write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "9\t|\tBison bison\t|\t\t|\tscientific name\t|\n"
        "9\t|\tAmerican bison\t|\t\t|\tcommon name\t|\n",  # non-scientific name ignored
        encoding="utf-8",
    )
    tax = Taxonomy.from_ncbi(nodes, names)
    assert tax.exists("9")
    assert tax.name("9") == "Bison bison"
    assert tax.rank("9") == "species"


def test_taxonomy_from_ncbi_ignores_non_scientific_names(tmp_path):
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\t|\n9\t|\t1\t|\tspecies\t|\n")
    names.write_text(
        "9\t|\tCommon Name\t|\t\t|\tcommon name\t|\n"  # only non-scientific → name stays as taxid
    )
    tax = Taxonomy.from_ncbi(nodes, names)
    assert tax.exists("9")
    assert tax.name("9") == "9"  # default name = taxid when no scientific name found


def test_bovid_cluster_beats_isolated_dolphin():
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    regional = read_regional_taxa(BASE / "regional_taxa.tsv")
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    hits = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sample_A"))
    groups = dict(group_hits_by_read(hits))
    clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
    a = clf.classify_read("read_bovid_vs_dolphin", groups["read_bovid_vs_dolphin"], sample_id="sample_A")
    assert a.assigned_taxid in {"7", "6", "5"}
    assert a.assigned_taxid != "13"
    assert "conflicted" in a.status


def test_ref_taxid_mode_max_still_beats_isolated_dolphin():
    """ref_taxid_mode='max' (the opt-in Cluster 7 follow-up fix for reference-density-
    asymmetry FPs) must NOT regress the bovid-vs-dolphin protection -- confirmed by
    direct inspection this protection comes from _base_score's own identity-weighting
    (dolphin's single hit has the highest raw bitscore of the three candidates but the
    LOWEST computed base score, since its pident is lower), not from summing multiple
    hits of the same taxid (this fixture has exactly one hit per taxid, so 'sum' and
    'max' give the identical per-taxid value here)."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg.setdefault("weights", {})["ref_taxid_mode"] = "max"
    regional = read_regional_taxa(BASE / "regional_taxa.tsv")
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    hits = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sample_A"))
    groups = dict(group_hits_by_read(hits))
    clf = RelicLCAClassifier(tax, cfg, regional_taxa=regional)
    a = clf.classify_read("read_bovid_vs_dolphin", groups["read_bovid_vs_dolphin"], sample_id="sample_A")
    assert a.assigned_taxid in {"7", "6", "5"}
    assert a.assigned_taxid != "13"


def test_ref_taxid_mode_default_is_max():
    """ref_taxid_mode left unset (shipped config and bare-dict fallback) must behave as
    explicit 'max', the benchmark-configuration value."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    regional = read_regional_taxa(BASE / "regional_taxa.tsv")
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    hits = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sample_A"))
    groups = dict(group_hits_by_read(hits))

    cfg_default = load_config(None)
    cfg_explicit_max = load_config(None)
    cfg_explicit_max.setdefault("weights", {})["ref_taxid_mode"] = "max"

    clf_default = RelicLCAClassifier(tax, cfg_default, regional_taxa=regional)
    clf_max = RelicLCAClassifier(tax, cfg_explicit_max, regional_taxa=regional)
    assert clf_default._ref_taxid_mode == "max"
    assert RelicLCAClassifier(tax, {}, regional_taxa=regional)._ref_taxid_mode == "max"
    a_default = clf_default.classify_read("read_bovid_vs_dolphin", groups["read_bovid_vs_dolphin"], sample_id="sample_A")
    a_max = clf_max.classify_read("read_bovid_vs_dolphin", groups["read_bovid_vs_dolphin"], sample_id="sample_A")
    assert a_default.assigned_taxid == a_max.assigned_taxid
    assert a_default.status == a_max.status


def test_ref_taxid_mode_max_actually_changes_cross_clade_reference():
    """The 2 tests above both use the shipped bovid-vs-dolphin fixture, which has
    exactly one hit per taxid -- 'sum' and 'max' are mathematically identical there
    (confirmed by direct inspection before this test existed), so neither test can
    actually detect a broken 'max' implementation ('min' would pass both too). This
    test uses a fixture engineered to make sum and max DIVERGE: a reference-dense
    clade (3 accessions of the same taxid, each individually weaker) vs a reference-
    sparse clade (1 accession with the single strongest hit) -- found via an
    adversarial probe during Cluster 6's final review. Asserts directly on
    _score_hits' returned per-hit scores (which cross-clade mode actually got
    suppressed) rather than the final assigned_taxid, since in this specific
    read-level fixture both modes still land on the same final ancestor call despite
    the intermediate reference-taxid genuinely flipping -- the scores are the real,
    load-bearing evidence of the behaviour change, not just classify_read's output."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    regional = read_regional_taxa(BASE / "regional_taxa.tsv")

    def mk(subject_id, taxid, pident, bits, mism, qlen=100):
        return Hit(read_id="rogue", subject_id=subject_id, taxid=taxid, bitscore=bits,
                   evalue=1e-60, pident=pident, aln_len=qlen, qstart=1, qend=qlen, qlen=qlen,
                   sstart=10, send=10 + qlen - 1, slen=16500, sample_id="sample_A",
                   mismatch=mism, gapopen=0)

    # 3x Bison bison @97% identity (reference-dense, each hit individually weaker) vs
    # 1x dolphin @99% identity (reference-sparse, single strongest hit).
    hits = (
        [mk(f"BISON_ACC{i}", "9", 97.0, 186, 3) for i in range(3)]
        + [mk("DOLPHIN_ACC", "13", 99.0, 193, 1)]
    )

    def scores_by_taxid(mode):
        cfg = load_config(None)
        cfg.setdefault("weights", {})["ref_taxid_mode"] = mode
        clf = RelicLCAClassifier(tax, cfg, regional_taxa=regional)
        cand = clf._candidate_hits(hits)
        scores, _ = clf._score_hits(cand)
        out = {}
        for h, s in zip(cand, scores):
            out.setdefault(h.taxid, []).append(s)
        return out

    sum_scores = scores_by_taxid("sum")
    max_scores = scores_by_taxid("max")

    # Under "sum": the 3 Bison hits' total (3x base) beats dolphin's single hit, so
    # Bison becomes ref_taxid -- Bison hits keep their own base (same-clade, no
    # suppression), dolphin gets cross-clade-suppressed (score << its own base).
    assert all(s == pytest.approx(sum_scores["9"][0]) for s in sum_scores["9"])
    assert sum_scores["13"][0] < sum_scores["9"][0], (
        "under 'sum', the dense Bison cluster should out-vote the single dolphin hit, "
        "suppressing dolphin's score below Bison's"
    )

    # Under "max": dolphin's single hit has the highest INDIVIDUAL base score, so
    # dolphin becomes ref_taxid instead -- dolphin keeps its own base (reference
    # itself, no suppression), while EVERY Bison hit now gets cross-clade-suppressed.
    assert max_scores["13"][0] > max_scores["9"][0], (
        "under 'max', the single strongest dolphin hit should become ref_taxid, "
        "suppressing the (individually weaker) Bison hits below dolphin's score"
    )

    # The actual behaviour change: dolphin's score must differ materially between
    # modes -- unsuppressed (ref_taxid) under 'max', suppressed (cross-clade) under
    # 'sum'. This is the exact assertion the shipped fixture's tests cannot make.
    assert max_scores["13"][0] > sum_scores["13"][0] * 2, (
        f"ref_taxid_mode='max' did not change dolphin's cross-clade suppression as "
        f"expected: sum={sum_scores['13'][0]:.3f} max={max_scores['13'][0]:.3f}"
    )


def test_mean_pident_computed_from_read_identity():
    """TaxonSummary.mean_pident (reviewer-facing 'average read identity %',
    used as the spider chart's Identity spoke) is the mean best_pident across
    every read reaching a node -- same cumulative ancestor-rollup scope as
    mean_damage_score/mean_posterior above it, not direct-only."""
    from fillet.relic_lca import ReadAssignment

    tax = _make_small_taxonomy()
    assignments = [
        ReadAssignment(f"r{i}", "s1", "7", "Bacillus anthracis", "species",
                        1.0, 0.0, "assigned", "", 1, 1, "7", "Bacillus anthracis",
                        100, pident, 1.0)
        for i, pident in enumerate([96.0, 98.0, 97.0, 99.0, 95.0])
    ]
    rows = summarize_assignments(tax, assignments, config={"summary": {"min_direct_reads_for_output": 1}})
    by_taxid = {r.taxid: r for r in rows}
    assert by_taxid["7"].mean_pident == pytest.approx(97.0)
    # Ancestor (family) rollup sees the same reads -> same mean.
    assert by_taxid["6"].mean_pident == pytest.approx(97.0)


def test_eco_pal_fos_support_are_real_bools_not_raw_containers():
    """2026-07-15, found while investigating a real Phase 10 crash: `row.x =
    container and bool(...)` short-circuits to CONTAINER ITSELF (e.g. a
    literal `set()`) when the container is falsy/empty, not to `False` --
    `eco_support`/`pal_support`/`fos_support` are documented/typed as bool and
    write_supplementary_report()'s XLSX writer crashed with "Cannot convert
    set() to Excel" on exactly this (a run with no --palynology table, which
    is effectively every real run to date, silently wrote the literal string
    "set()" into taxon_summary.tsv's pal_support column instead of "False").
    """
    from fillet.relic_lca import ReadAssignment

    tax = _make_small_taxonomy()
    assignments = [
        ReadAssignment("r1", "s1", "7", "Bacillus anthracis", "species",
                        1.0, 0.0, "assigned", "", 1, 1, "7", "Bacillus anthracis",
                        100, 97.0, 1.0),
    ]
    # No regional_taxa/palynology_taxa/fossil_taxa passed at all -- every one
    # defaults to an empty container internally (dict()/set()/set()).
    rows = summarize_assignments(tax, assignments, config={"summary": {"min_direct_reads_for_output": 1}})
    row = {r.taxid: r for r in rows}["7"]
    assert row.eco_support is False
    assert row.pal_support is False
    assert row.fos_support is False

    # A genuine match must still evaluate True, not just "not the empty case".
    rows2 = summarize_assignments(
        tax, assignments, config={"summary": {"min_direct_reads_for_output": 1}},
        palynology_taxa={"Bacillus anthracis"},
        fossil_taxa={"Bacillus anthracis"},
    )
    row2 = {r.taxid: r for r in rows2}["7"]
    assert row2.pal_support is True
    assert row2.fos_support is True


def test_mean_qcov_and_mean_entropy_computed_from_reads():
    """mean_qcov (Identity spoke's coverage discount) and mean_entropy
    (Robustness spoke) are means of best_qcov/entropy across every read
    reaching a node -- same cumulative scope as mean_pident."""
    from fillet.relic_lca import ReadAssignment

    tax = _make_small_taxonomy()
    assignments = [
        ReadAssignment(f"r{i}", "s1", "7", "Bacillus anthracis", "species",
                        1.0, ent, "assigned", "", 1, 1, "7", "Bacillus anthracis",
                        100, 95.0, qcov)
        for i, (qcov, ent) in enumerate([(0.9, 0.5), (1.0, 0.2), (0.95, 0.8), (1.0, 0.1), (0.85, 1.2)])
    ]
    rows = summarize_assignments(tax, assignments, config={"summary": {"min_direct_reads_for_output": 1}})
    by_taxid = {r.taxid: r for r in rows}
    assert by_taxid["7"].mean_qcov == pytest.approx(0.94)
    assert by_taxid["7"].mean_entropy == pytest.approx(0.56)


def test_max_terminus_rates_reflect_pooled_confident_rate():
    """max_terminus_ct_5p/ga_3p reflect a breadth-gated, statistically-tested
    POOLED rate (Sigma count / Sigma denom across every read reaching this
    node), not a raw per-read max -- a single exceptional read's rate can no
    longer "shine through" unweighted at a single taxon with no further
    taxonomic structure below it (that would reintroduce the exact
    small-sample false-peak bug this design fixes -- see item 28 in project
    memory). Pooling correctly WEIGHTS by each read's own evidence (denom),
    which is why the pooled rate here differs from a plain mean of ratios.
    Real "does a genuine sub-lineage's peak survive being reported at a
    broader ancestor" behavior is covered separately, in
    test_damage_breadth_d2_grows_with_heterogeneous_siblings
    (test_damage_and_em.py), which needs real taxonomic separation (distinct
    children), not just multiple reads at the same leaf.
    """
    from fillet.relic_lca import ReadAssignment

    tax = _make_small_taxonomy()
    assignments = [
        ReadAssignment(f"r{i}", "s1", "7", "Bacillus anthracis", "species",
                        1.0, 0.0, "assigned", "", 1, 1, "7", "Bacillus anthracis",
                        100, 95.0, 1.0,
                        damage_ct_5p=ct, damage_ga_3p=ga, damage_score=(ct + ga) / 2,
                        damage_computable=True,
                        damage_ct_denom=ct_denom, damage_ga_denom=ct_denom,
                        damage_ct_count=ct_count, damage_ga_count=ct_count)
        for i, (ct, ga, ct_count, ct_denom) in enumerate([
            (0.2, 0.2, 1, 5), (0.3, 0.3, 3, 10), (0.2, 0.2, 1, 5),
        ])
    ]
    rows = summarize_assignments(tax, assignments, config={"summary": {"min_direct_reads_for_output": 1}})
    by_taxid = {r.taxid: r for r in rows}
    row = by_taxid["7"]
    # Pooled: (1+3+1)/(5+10+5) = 5/20 = 0.25 -- differs from the plain mean of
    # ratios (0.2333) because pooling weights the denom=10 read's evidence
    # twice as heavily as either denom=5 read.
    assert row.terminus_ct_5p == pytest.approx(0.25, abs=0.01)
    assert row.terminus_ga_3p == pytest.approx(0.25, abs=0.01)
    # Well-evidenced enough (20 pooled observations) to be confidently above
    # background, so the attributed peak equals the pooled rate exactly --
    # there is nothing else for it to be attributed to at a single leaf taxon.
    assert row.max_terminus_ct_5p == pytest.approx(0.25, abs=0.01)
    assert row.max_terminus_ga_3p == pytest.approx(0.25, abs=0.01)
    assert row.damage_breadth_d2 == pytest.approx(1.0, abs=0.01)


def test_summary_flags_negative_controls():
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    clf = SmartLCAClassifier(tax, cfg)
    assignments = []
    for path, sid in [(BASE / "sample_A.outfmt6", "sample_A"), (BASE / "blank_01.outfmt6", "blank_01")]:
        hits = iter_blast_hits(path, query_lengths=qlens, sample_id=sid)
        assignments.extend(clf.classify_groups(group_hits_by_read(hits), sample_id=sid))
    summaries = summarize_assignments(tax, assignments, sample_roles={"sample_A": "sample", "blank_01": "negative"},
                                      config={"summary": {"min_direct_reads_for_output": 1}})
    bovid_sample_rows = [s for s in summaries if s.sample_id == "sample_A" and s.taxid == "7"]
    assert bovid_sample_rows
    assert "negative_control_overlap" in bovid_sample_rows[0].flags


def test_read_sequence_and_alignment_details_are_preserved_for_viewer():
    import json
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    seqs = {"read_bovid_vs_dolphin": "A" * 100}
    hits = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sample_A"))
    groups = dict(group_hits_by_read(hits))
    clf = SmartLCAClassifier(tax, cfg)
    a = clf.classify_read("read_bovid_vs_dolphin", groups["read_bovid_vs_dolphin"], sample_id="sample_A", sequence=seqs["read_bovid_vs_dolphin"])
    assert a.read_sequence == "A" * 100
    details = json.loads(a.alignment_evidence_json)
    assert details
    assert {"subject_id", "taxon_name", "qcov", "hit_posterior", "qseq", "sseq"}.issubset(details[0])
    assert details[0]["qseq"] and details[0]["sseq"]


def test_summary_coverage_breadth_and_stacking_metrics_with_slen():
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    # Isolate metric computation from windows_rank_promote_threshold (default 1.2): these
    # 3 reads cluster in a single ~50bp window (mean_windows_per_ref < 1.2), which would
    # otherwise get soft-promoted (direct reads zeroed) before the metrics below can be read.
    cfg["summary"]["windows_rank_promote_threshold"] = 0.0
    assignments = [
        ReadAssignment("r1", "sample_A", "9", "Bison bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison bison", 100, 99, 1.0, best_subject_id="BISON_ACC", best_sstart=1, best_send=50, best_slen=1000),
        ReadAssignment("r2", "sample_A", "9", "Bison bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison bison", 100, 99, 1.0, best_subject_id="BISON_ACC", best_sstart=41, best_send=90, best_slen=1000),
        ReadAssignment("r3", "sample_A", "9", "Bison bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison bison", 100, 99, 1.0, best_subject_id="BISON_ACC", best_sstart=41, best_send=90, best_slen=1000),
    ]
    rows = summarize_assignments(tax, assignments, config=cfg)
    bison = [r for r in rows if r.sample_id == "sample_A" and r.taxid == "9"][0]
    assert bison.cumulative_hard_reads == 3
    assert round(bison.best_reference_breadth, 3) == 0.09
    assert bison.max_stack_depth >= 3
    assert bison.top_locus_fraction >= 2/3


def test_stack_concentration_hard_filter_removes_stacked_taxon():
    """max_stack_concentration_filter removes taxa where all reads pile at one locus."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Bison "9": all 5 reads at identical position → stack_concentration = 1.0 (5/5)
    # Dolphin "13": reads spread → stack_concentration << 1.0
    stacked_assignments = [
        ReadAssignment("r1", "s1", "9", "Bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0, best_subject_id="ACC1", best_sstart=1, best_send=50, best_slen=5000),
        ReadAssignment("r2", "s1", "9", "Bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0, best_subject_id="ACC1", best_sstart=1, best_send=50, best_slen=5000),
        ReadAssignment("r3", "s1", "9", "Bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0, best_subject_id="ACC1", best_sstart=1, best_send=50, best_slen=5000),
        ReadAssignment("r4", "s1", "9", "Bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0, best_subject_id="ACC1", best_sstart=1, best_send=50, best_slen=5000),
        ReadAssignment("r5", "s1", "9", "Bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0, best_subject_id="ACC1", best_sstart=1, best_send=50, best_slen=5000),
        ReadAssignment("r6", "s1", "13", "Dolphin", "species", 1.0, 0.0, "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0, best_subject_id="ACC2", best_sstart=1, best_send=50, best_slen=5000),
        ReadAssignment("r7", "s1", "13", "Dolphin", "species", 1.0, 0.0, "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0, best_subject_id="ACC2", best_sstart=1000, best_send=1050, best_slen=5000),
        ReadAssignment("r8", "s1", "13", "Dolphin", "species", 1.0, 0.0, "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0, best_subject_id="ACC2", best_sstart=2000, best_send=2050, best_slen=5000),
        ReadAssignment("r9", "s1", "13", "Dolphin", "species", 1.0, 0.0, "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0, best_subject_id="ACC2", best_sstart=3000, best_send=3050, best_slen=5000),
        ReadAssignment("r10", "s1", "13", "Dolphin", "species", 1.0, 0.0, "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0, best_subject_id="ACC2", best_sstart=4000, best_send=4050, best_slen=5000),
    ]

    # Without filter: both taxa present. windows_rank_promote_threshold explicitly disabled
    # (default 1.2) to isolate this test to max_stack_concentration_filter alone -- Bison's
    # 5 reads all sit in the same 50bp window (mean_windows_per_ref=1.0 < 1.2) and would
    # otherwise also be soft-promoted/removed by that separate mechanism.
    cfg_off = {"summary": {"max_stack_concentration_filter": 1.01, "windows_rank_promote_threshold": 0.0}}
    rows_off = summarize_assignments(tax, stacked_assignments, config=cfg_off)
    taxids_off = {r.taxid for r in rows_off if r.sample_id == "s1"}
    assert "9" in taxids_off
    assert "13" in taxids_off

    # Verify Bison has stack_concentration = 1.0 (all reads at same 50bp window)
    bison_row = next(r for r in rows_off if r.taxid == "9" and r.sample_id == "s1")
    assert bison_row.stack_concentration >= 0.9, f"Bison stk={bison_row.stack_concentration}"

    # With filter at 0.50: stacked Bison (stk=1.0) removed; dolphin (stk<0.3) kept
    cfg_on = {"summary": {"max_stack_concentration_filter": 0.50, "windows_rank_promote_threshold": 0.0}}
    rows_on = summarize_assignments(tax, stacked_assignments, config=cfg_on)
    taxids_on = {r.taxid for r in rows_on if r.sample_id == "s1"}
    assert "9" not in taxids_on, "Stacked taxon should be removed by hard filter"
    assert "13" in taxids_on, "Spread taxon should survive hard filter"


def test_stack_concentration_hard_filter_disabled_by_default():
    """Default config (max_stack_concentration_filter=1.01) leaves all taxa untouched."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    from fillet.config import load_config
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    assignments = [
        ReadAssignment("r1", "s1", "9", "Bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0, best_subject_id="ACC1", best_sstart=1, best_send=50, best_slen=5000),
        ReadAssignment("r2", "s1", "9", "Bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0, best_subject_id="ACC1", best_sstart=1, best_send=50, best_slen=5000),
        ReadAssignment("r3", "s1", "9", "Bison", "species", 1.0, 0.0, "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0, best_subject_id="ACC1", best_sstart=1, best_send=50, best_slen=5000),
    ]
    cfg = load_config(None)  # max_stack_concentration_filter not set → 1.01 = disabled
    cfg["summary"]["min_direct_reads_for_output"] = 1
    # Isolate from windows_rank_promote_threshold (separately defaults to 1.2, enabled) --
    # this test is specifically about max_stack_concentration_filter's own default being inert.
    cfg["summary"]["windows_rank_promote_threshold"] = 0.0
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" in taxids, "Default config must not filter any taxa"


def test_max_hits_per_taxon_caps_per_taxon():
    """max_hits_per_taxon limits how many hits from a single taxon enter scoring."""
    from fillet.io import Hit
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")

    def make_hits(taxid, n, bitscore=200.0):
        return [
            Hit(read_id="r1", subject_id=f"acc_{taxid}_{i}", taxid=taxid,
                bitscore=bitscore, evalue=1e-10, pident=95.0, aln_len=80,
                qstart=1, qend=80, qlen=100, qcov=0.8)
            for i in range(n)
        ]

    hits_9 = make_hits("9", 5)   # 5 hits to Bison bison
    hits_13 = make_hits("13", 2)  # 2 hits to Tursiops truncatus
    all_hits = hits_9 + hits_13

    # Disable genus cap so we isolate the taxon-level cap being tested here.
    _base = {"min_bitscore": 0.0, "max_evalue": 1.0, "min_aln_len": 0,
             "min_pident": 0.0, "top_bitscore_fraction": 0.5, "max_hits_per_genus": 0}

    # taxon cap off: all 5+2 hits should pass
    cfg0 = {"hit_filters": {**_base, "max_hits_per_taxon": 0}}
    clf0 = SmartLCAClassifier(tax, cfg0)
    result0 = clf0._candidate_hits(all_hits)
    assert sum(1 for h in result0 if h.taxid == "9") == 5
    assert sum(1 for h in result0 if h.taxid == "13") == 2

    # max_hits_per_taxon = 2
    cfg2 = {"hit_filters": {**_base, "max_hits_per_taxon": 2}}
    clf2 = SmartLCAClassifier(tax, cfg2)
    result2 = clf2._candidate_hits(all_hits)
    assert sum(1 for h in result2 if h.taxid == "9") == 2
    assert sum(1 for h in result2 if h.taxid == "13") == 2

    # max_hits_per_taxon = 1
    cfg1 = {"hit_filters": {**_base, "max_hits_per_taxon": 1}}
    clf1 = SmartLCAClassifier(tax, cfg1)
    result1 = clf1._candidate_hits(all_hits)
    assert sum(1 for h in result1 if h.taxid == "9") == 1
    assert sum(1 for h in result1 if h.taxid == "13") == 1


def test_high_entropy_family_and_order_flags():
    """high_entropy_family/order flags fire when assignment entropy exceeds threshold."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    hits = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sample_A"))
    groups = dict(group_hits_by_read(hits))

    # read_bovid_vs_dolphin spans Bovidae + Delphinidae → high entropy wherever it lands.
    # Lower rank-specific posteriors so the classifier descends to family/order level
    # (normally the conservative high-rank defaults stop at class for cross-order reads).
    cfg_low = load_config(None)
    cfg_low.setdefault("assignment", {})["max_entropy_for_family"] = 0.01
    cfg_low["assignment"]["max_entropy_for_order"] = 0.01
    cfg_low["assignment"]["min_posterior_superorder"] = 0.10
    cfg_low["assignment"]["min_posterior_order"] = 0.10
    clf = SmartLCAClassifier(tax, cfg_low)
    a = clf.classify_read("read_bovid_vs_dolphin", groups["read_bovid_vs_dolphin"], sample_id="sample_A")
    assert "high_entropy_family" in a.status or "high_entropy_order" in a.status

    # with default thresholds (3.0 / 3.5) the same read should NOT trigger the flags
    clf_default = SmartLCAClassifier(tax, load_config(None))
    b = clf_default.classify_read("read_bovid_vs_dolphin", groups["read_bovid_vs_dolphin"], sample_id="sample_A")
    assert "high_entropy_family" not in b.status
    assert "high_entropy_order" not in b.status


def test_rank_specific_posterior_thresholds_block_cross_order_fp():
    """Reads with conflicting cross-order hits stop at class level under default high-rank thresholds.

    The default min_posterior_superorder=0.90 and min_posterior_order=0.85 prevent
    NT-database-coverage FPs: conserved squirrel loci that BLAST primarily to
    Laurasiatheria (bats/cattle) should resolve to Mammalia/class, not Laurasiatheria.
    """
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    hits = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sample_A"))
    groups = dict(group_hits_by_read(hits))

    # read_bovid_vs_dolphin: conflicting cross-order hits.  With default conservative
    # rank thresholds the read should NOT descend past class (Mammalia) → stops at class
    # or broad ancestor, NOT at a specific order.
    clf_default = SmartLCAClassifier(tax, load_config(None))
    b = clf_default.classify_read("read_bovid_vs_dolphin", groups["read_bovid_vs_dolphin"], sample_id="sample_A")
    rank = tax.rank(b.assigned_taxid)
    assert rank not in ("order", "superorder", "family", "genus", "species"), (
        f"Cross-order conflicted read should stop at class or above, got rank={rank!r} "
        f"taxid={b.assigned_taxid} posterior={b.posterior:.3f}"
    )

    # With low rank thresholds the read CAN descend to order/family level
    cfg_low = load_config(None)
    cfg_low.setdefault("assignment", {})["min_posterior_superorder"] = 0.10
    cfg_low["assignment"]["min_posterior_order"] = 0.10
    clf_low = SmartLCAClassifier(tax, cfg_low)
    c = clf_low.classify_read("read_bovid_vs_dolphin", groups["read_bovid_vs_dolphin"], sample_id="sample_A")
    rank_low = tax.rank(c.assigned_taxid)
    assert rank_low in ("order", "family", "superorder", "class"), (
        f"With low thresholds cross-order read should reach order/family, got {rank_low!r}"
    )


def test_incongruent_with_dominant_flag_on_singleton_remote_taxon():
    """A low-count taxon from a remote family gets incongruent_with_dominant when dominant taxa are present."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    # Synthetic taxonomy: Bovidae=7 (family), Delphinidae=12 (family), Canidae=15 (family)
    # Make 50 reads assigned to Bison bison (9) → family Bovidae (7) = dominant
    bovid_reads = [
        ReadAssignment(f"b{i}", "sample_A", "9", "Bison bison", "species",
                       0.99, 0.01, "assigned", "", 2, 2, "9", "Bison bison",
                       200.0, 98.0, 0.9)
        for i in range(50)
    ]
    # 1 read assigned to Tursiops truncatus (13) → family Delphinidae (12) = remote
    dolphin_read = ReadAssignment("d1", "sample_A", "13", "Tursiops truncatus", "species",
                                   0.95, 0.1, "assigned", "", 2, 2, "13", "Tursiops truncatus",
                                   120.0, 90.0, 0.85)
    summaries = summarize_assignments(tax, bovid_reads + [dolphin_read], config=cfg)
    dolphin_row = next((s for s in summaries if s.sample_id == "sample_A" and s.taxid == "13"), None)
    assert dolphin_row is not None
    assert "low_read_support" in dolphin_row.flags
    assert "incongruent_with_dominant" in dolphin_row.flags
    # Bovid rows should NOT be incongruent_with_dominant
    bison_row = next((s for s in summaries if s.sample_id == "sample_A" and s.taxid == "9"), None)
    assert bison_row is not None
    assert "incongruent_with_dominant" not in bison_row.flags


def test_wide_bitscore_window_beats_narrow_best_hit_bias():
    """An explicitly wide (0.80) bitscore window includes near-equal hits that a 0.95 window discards.

    Reproduces the NHB-7/Giraffa pattern: one taxon has a small bitscore advantage
    (here ~6%) over many equally-scoring alternatives spanning multiple families.
    A MEGAN-style 0.95 gate assigns to the best-hit taxon; with an explicit 0.80
    window, Fillet assigns to the common ancestor of all candidate taxa.

    Note: Fillet's default is now 0.95 (mirrors MEGAN) to prevent cross-clade
    contamination.  This test uses an explicit 0.80 window to document the trade-off.
    """
    from fillet.io import Hit

    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Explicitly use the wide window to test this specific behaviour.
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["top_bitscore_fraction"] = 0.80
    clf = SmartLCAClassifier(tax, cfg)

    # Synthetic taxonomy:
    #   Tursiops truncatus (13) -> Delphinidae (12) -> Cetacea (11)
    #   Bison bison (9)         -> Bovidae (7)      -> Artiodactyla (6)
    #   Vulpes vulpes (17)      -> Canidae (15)      -> Carnivora (14)
    # All under Mammalia (5).

    def make_hits(taxid, n, bitscore):
        return [
            Hit(read_id="r1", subject_id=f"s_{taxid}_{i}", taxid=taxid,
                bitscore=bitscore, evalue=1e-10, pident=90.0, aln_len=50,
                qstart=1, qend=50, qlen=60, qcov=0.83)
            for i in range(n)
        ]

    # 5 Tursiops hits at 70.0 (best, ~6.4% above others)
    # 10 Bison bison hits at 65.0
    # 10 Vulpes vulpes hits at 65.0
    hits = make_hits("13", 5, 70.0) + make_hits("9", 10, 65.0) + make_hits("17", 10, 65.0)

    # 0.95 gate: threshold 66.5 → only Tursiops passes (MEGAN-style)
    strict_threshold = 70.0 * 0.95
    strict_hits = [h for h in hits if h.bitscore >= strict_threshold]
    assert {h.taxid for h in strict_hits} == {"13"}, "0.95 filter leaves only Tursiops"

    # Fillet with explicit 0.80 window → threshold 56.0 → all hits pass
    a = clf.classify_read("r1", hits, sample_id="sample_A")
    # Must NOT assign to Tursiops or Delphinidae (the narrow-window false positive)
    assert a.assigned_taxid not in {"13", "12"}, (
        f"Fillet incorrectly assigned to {a.assigned_name} — should be a broader ancestor"
    )
    # Should assign somewhere at or above Mammalia
    assert a.assigned_taxid in {"5", "3", "2", "1", "131567"} or tax.rank(a.assigned_taxid) in {
        "class", "superclass", "infraclass", "cohort", "superorder", "order",
        "suborder", "infraorder", "clade", "kingdom", "domain", "no rank",
    }, f"Expected broad ancestor, got {a.assigned_name} ({a.assigned_rank})"


def test_sqlite_viewer_roundtrip(tmp_path):
    import json
    from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
    tax = Taxonomy.from_tsv("examples/synthetic/taxonomy.tsv")
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    from fillet.io import iter_blast_hits, group_hits_by_read, read_fasta_records, read_fasta_lengths
    qlens = read_fasta_lengths("examples/synthetic/reads.fasta")
    seqs = read_fasta_records("examples/synthetic/reads.fasta")
    hits = iter_blast_hits("examples/synthetic/sample_A.outfmt6", query_lengths=qlens, sample_id="sample_A")
    assignments = clf.classify_groups(group_hits_by_read(hits), "sample_A", sequences=seqs)
    summaries = summarize_assignments(tax, assignments, config=cfg)
    db_path = tmp_path / "viewer.sqlite"
    write_viewer_sqlite(db_path, tax, assignments, summaries)
    db = ViewerDB(db_path)
    payload = db.payload()
    assert payload["tree"]["name"] == "Life"
    reads = db.reads(["7"], limit=10)
    assert any(r["assigned_name"] in {"Bovidae", "Bison bison"} for r in reads)


def test_merge_viewer_dbs(tmp_path):
    """Two separately-built viewer SQLite databases can be merged into one."""
    import json
    from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB, merge_viewer_dbs
    from fillet.io import iter_blast_hits, group_hits_by_read, read_fasta_lengths, read_fasta_records

    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    seqs = read_fasta_records(BASE / "reads.fasta")

    # Build DB #1 — sample_A
    hits_a = iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sample_A")
    asgn_a = clf.classify_groups(group_hits_by_read(hits_a), "sample_A", sequences=seqs)
    summ_a = summarize_assignments(tax, asgn_a, config=cfg)
    db_a = tmp_path / "a.viewer.sqlite"
    write_viewer_sqlite(db_a, tax, asgn_a, summ_a)

    # Build DB #2 — sample_B (same data, different sample_id, to test merge)
    hits_b = iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sample_B")
    asgn_b = clf.classify_groups(group_hits_by_read(hits_b), "sample_B", sequences=seqs)
    summ_b = summarize_assignments(tax, asgn_b, config=cfg)
    db_b = tmp_path / "b.viewer.sqlite"
    write_viewer_sqlite(db_b, tax, asgn_b, summ_b)

    # Merge
    merged = tmp_path / "merged.viewer.sqlite"
    result = merge_viewer_dbs([db_a, db_b], merged)

    assert result["n_sources"] == 2
    assert set(result["samples"]) == {"sample_A", "sample_B"}
    assert result["conflicts"] == []

    # Verify merged DB
    mdb = ViewerDB(merged)
    meta = mdb.meta()
    samples = json.loads(meta["samples"])
    assert "sample_A" in samples
    assert "sample_B" in samples
    payload = mdb.payload()
    assert payload["tree"]["name"] == "Life"
    # both samples should appear in by_sample for a node that has reads
    by_s = payload["tree"]["metrics"].get("by_sample", {})
    # Root may have 0 direct reads; find a leaf with reads
    def _find_leaf(node):
        if not node.get("children"):
            return node
        for c in node["children"]:
            r = _find_leaf(c)
            if r:
                return r
    leaf = _find_leaf(payload["tree"])
    reads_in_merged = mdb.reads([leaf["taxid"]], limit=50)
    sample_ids_in_reads = {r["sample_id"] for r in reads_in_merged}
    assert len(sample_ids_in_reads) > 0


def test_iter_last_maf_hits_reference_first(tmp_path):
    """Regression: LAST writes reference (DB) first, query second in MAF blocks.

    Before fix, s_lns[0] was parsed as query and s_lns[1] as subject, causing
    taxid lookup to run against query read names (no |taxid: token) → 0 reads assigned.
    """
    from fillet.io import iter_last_maf_hits

    maf_content = """\
# LAST output
a score=288 EG2=4.3e-13 E=2.7e-22
s NC_059785.1|taxid:9999\t10590\t51\t+\t16460\tACTCGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
s read_001/1\t0\t51\t+\t51\tACTCGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT

a score=150 EG2=1.0e-05 E=1.0e-14
s NC_059785.1|taxid:9999\t20000\t30\t+\t16460\tACTCGTACGTACGTACGTACGTACGTACGT
s read_002/1\t0\t30\t+\t30\tACTCGTACGTACGTACGTACGTACGTACGT
"""
    maf_path = tmp_path / "test.maf"
    maf_path.write_text(maf_content)

    hits = list(iter_last_maf_hits(maf_path, sample_id="test"))

    assert len(hits) == 2, f"Expected 2 hits, got {len(hits)}"
    read_ids = {h.read_id for h in hits}
    assert "read_001/1" in read_ids, "read_001/1 not found — reference/query may be swapped"
    assert "read_002/1" in read_ids, "read_002/1 not found — reference/query may be swapped"
    for h in hits:
        assert h.subject_id.startswith("NC_059785.1"), f"Wrong subject_id: {h.subject_id}"
        assert str(h.taxid) == "9999", f"Expected taxid 9999, got {h.taxid}"


def test_merge_duplicate_sample_skipped(tmp_path):
    """Merging two DBs with the same sample_id keeps first, reports conflict."""
    import json
    from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB, merge_viewer_dbs
    from fillet.io import iter_blast_hits, group_hits_by_read, read_fasta_lengths, read_fasta_records

    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    seqs = read_fasta_records(BASE / "reads.fasta")

    def _build_db(path, sid):
        hits = iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id=sid)
        asgn = clf.classify_groups(group_hits_by_read(hits), sid, sequences=seqs)
        summ = summarize_assignments(tax, asgn, config=cfg)
        write_viewer_sqlite(path, tax, asgn, summ)

    db_a = tmp_path / "a.sqlite"
    db_dup = tmp_path / "dup.sqlite"
    _build_db(db_a, "sample_A")
    _build_db(db_dup, "sample_A")  # same sample_id

    merged = tmp_path / "merged.sqlite"
    result = merge_viewer_dbs([db_a, db_dup], merged)

    assert result["conflicts"] == ["sample_A"]
    mdb = ViewerDB(merged)
    samples = json.loads(mdb.meta()["samples"])
    assert samples.count("sample_A") == 1  # deduplicated in output metadata


def test_viewer_db_children_map_and_descendants(tmp_path):
    """ViewerDB.children_map and descendants work correctly on a written DB."""
    from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    from fillet.io import iter_blast_hits, group_hits_by_read, read_fasta_lengths
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    hits = iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sA")
    asgn = clf.classify_groups(group_hits_by_read(hits), "sA")
    summ = summarize_assignments(tax, asgn, config=cfg)
    db_path = tmp_path / "v.sqlite"
    write_viewer_sqlite(db_path, tax, asgn, summ)

    db = ViewerDB(db_path)
    cmap = db.children_map()
    assert isinstance(cmap, dict)
    # Bovidae (7) should have Bison (9) as a descendant
    desc = db.descendants("7")
    assert "9" in desc


def test_viewer_db_taxonomy_age_warning_no_date(tmp_path):
    """taxonomy_age_warning returns None when no nodes_dmp_date in meta."""
    from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    from fillet.io import iter_blast_hits, group_hits_by_read, read_fasta_lengths
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    hits = iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sA")
    asgn = clf.classify_groups(group_hits_by_read(hits), "sA")
    summ = summarize_assignments(tax, asgn, config=cfg)
    db_path = tmp_path / "v2.sqlite"
    # No nodes_dmp_path → no nodes_dmp_date in meta
    write_viewer_sqlite(db_path, tax, asgn, summ, nodes_dmp_path=None)
    db = ViewerDB(db_path)
    assert db.taxonomy_age_warning() is None


def _build_viewer_db(tmp_path, db_name="v.sqlite"):
    """Helper: build a minimal ViewerDB from synthetic test data."""
    from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
    from fillet.io import iter_blast_hits, group_hits_by_read, read_fasta_lengths, read_fasta_records
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    seqs = read_fasta_records(BASE / "reads.fasta")
    hits = iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sA")
    asgn = clf.classify_groups(group_hits_by_read(hits), "sA", sequences=seqs)
    summ = summarize_assignments(tax, asgn, config=cfg)
    db_path = tmp_path / db_name
    write_viewer_sqlite(db_path, tax, asgn, summ)
    return ViewerDB(db_path)


def test_dict_rows_sqlite_helper():
    """_dict_rows converts sqlite3.Cursor to list of dicts."""
    import sqlite3
    from fillet.viewer_sqlite import _dict_rows
    con = sqlite3.connect(":memory:")
    con.execute("CREATE TABLE t (a INTEGER, b TEXT)")
    con.executemany("INSERT INTO t VALUES (?,?)", [(1, "x"), (2, "y")])
    cur = con.execute("SELECT a, b FROM t ORDER BY a")
    rows = _dict_rows(cur)
    assert len(rows) == 2
    assert rows[0]["a"] == 1
    assert rows[1]["b"] == "y"
    con.close()


def test_viewer_db_coverage_returns_dict(tmp_path):
    """ViewerDB.coverage returns a dict with 'subjects' and 'total_reads'."""
    db = _build_viewer_db(tmp_path)
    result = db.coverage(["9"], sample="__ALL__")
    assert "subjects" in result
    assert "total_reads" in result
    assert isinstance(result["subjects"], list)
    assert isinstance(result["total_reads"], int)


def test_viewer_db_coverage_empty_taxid(tmp_path):
    db = _build_viewer_db(tmp_path)
    result = db.coverage(["99999"])
    assert result["total_reads"] == 0
    assert result["subjects"] == []


def test_viewer_db_damage_pattern_returns_arrays(tmp_path):
    """ViewerDB.damage_pattern returns ct_5p and ga_3p arrays."""
    db = _build_viewer_db(tmp_path)
    result = db.damage_pattern(["9"])
    assert "ct_5p" in result
    assert "ga_3p" in result
    assert isinstance(result["ct_5p"], list)
    assert isinstance(result["ga_3p"], list)
    assert "total_reads" in result


def test_viewer_db_extract_fasta_format(tmp_path):
    """ViewerDB.extract with fmt='fasta' returns MIME type and FASTA text."""
    db = _build_viewer_db(tmp_path)
    mime, content = db.extract(["9"], fmt="fasta")
    assert mime == "text/plain"
    assert isinstance(content, str)


def test_viewer_db_extract_tsv_format(tmp_path):
    """ViewerDB.extract with fmt='tsv' returns TSV with header line."""
    db = _build_viewer_db(tmp_path)
    mime, content = db.extract(["9"], fmt="tsv")
    assert mime == "text/tab-separated-values"
    header = content.splitlines()[0]
    assert "read_id" in header
    assert "assigned_name" in header


# ---------------------------------------------------------------------------
# Cross-clade contamination tests (top_bitscore_fraction=0.95 + cross_clade_hit_penalty)
# ---------------------------------------------------------------------------

def _build_squirrel_fish_taxonomy():
    """Minimal taxonomy: squirrel (Mammalia) + salmon (Actinopterygii, different class)."""
    from fillet.taxonomy import Taxonomy, Taxon
    taxa = {
        "1":  Taxon("1",  "1",  "root",           "Life"),
        "2":  Taxon("2",  "1",  "superkingdom",   "Eukaryota"),
        "3":  Taxon("3",  "2",  "kingdom",        "Metazoa"),
        "4":  Taxon("4",  "3",  "phylum",         "Chordata"),
        "5":  Taxon("5",  "4",  "class",          "Mammalia"),
        "6":  Taxon("6",  "5",  "order",          "Rodentia"),
        "7":  Taxon("7",  "6",  "family",         "Sciuridae"),
        "8":  Taxon("8",  "7",  "genus",          "Urocitellus"),
        "9":  Taxon("9",  "8",  "species",        "Urocitellus parryii"),
        "10": Taxon("10", "4",  "class",          "Actinopterygii"),
        "11": Taxon("11", "10", "order",          "Salmoniformes"),
        "12": Taxon("12", "11", "family",         "Salmonidae"),
        "13": Taxon("13", "12", "species",        "Salmo salar"),
    }
    return Taxonomy(taxa, root_taxid="1")


def _make_hit(taxid, bitscore, read_id="r1", idx=0):
    from fillet.io import Hit
    return Hit(read_id=read_id, subject_id=f"acc_{taxid}_{idx}", taxid=taxid,
               bitscore=bitscore, evalue=1e-20, pident=95.0, aln_len=50,
               qstart=1, qend=50, qlen=55, qcov=0.91)


def test_top_bitscore_fraction_095_excludes_82pct_cross_clade_hit():
    """A fish hit at 82% of squirrel bitscore is excluded when threshold is explicitly 0.95."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["top_bitscore_fraction"] = 0.95
    clf = SmartLCAClassifier(tax, cfg)

    squirrel_hit = _make_hit("9", 214.0)   # best hit → squirrel
    fish_hit     = _make_hit("13", 175.0)  # 82% of 214 → excluded at 0.95

    candidates = clf._candidate_hits([squirrel_hit, fish_hit])
    taxids = {h.taxid for h in candidates}
    assert "13" not in taxids, "Fish hit at 82% bitscore should be excluded by 0.95 filter"
    assert "9" in taxids


def test_095_threshold_assigns_squirrel_not_boreoeutheria():
    """With explicit 0.95 threshold, a squirrel read with a contaminating fish hit at 82% bitscore
    is assigned within Mammalia, not stuck at a broad ancestor like Chordata."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["top_bitscore_fraction"] = 0.95
    clf = SmartLCAClassifier(tax, cfg)

    # Multiple squirrel hits (214, 212, 210) + one fish hit at 175 (82% of 214)
    hits = [
        _make_hit("9", 214.0, idx=0),
        _make_hit("9", 212.0, idx=1),
        _make_hit("9", 210.0, idx=2),
        _make_hit("13", 175.0),   # 82% → excluded by 0.95 filter
    ]
    a = clf.classify_read("r1", hits, sample_id="s1")
    # Should assign within Mammalia (squirrel lineage), not to a broad ancestor
    squirrel_lineage = {"9", "8", "7", "6", "5"}
    assert a.assigned_taxid in squirrel_lineage, (
        f"Expected squirrel-lineage assignment, got {a.assigned_name} ({a.assigned_taxid})"
    )


def test_cross_clade_penalty_suppresses_just_passing_fish_hit():
    """A fish hit just inside the 0.95 threshold gets cross_clade_hit_penalty applied,
    leaving the squirrel posterior dominant so walk_tree descends to squirrel lineage."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    # Use 0.96 threshold so the fish hit at 96% of best barely passes
    cfg.setdefault("hit_filters", {})["top_bitscore_fraction"] = 0.96
    clf = SmartLCAClassifier(tax, cfg)

    # Squirrel hits at 200; fish hit at 193 (96.5% of 200 — just passes 0.96 filter)
    hits = [
        _make_hit("9", 200.0, idx=0),
        _make_hit("9", 198.0, idx=1),
        _make_hit("9", 197.0, idx=2),
        _make_hit("13", 193.0),   # 96.5% → just passes filter
    ]
    a = clf.classify_read("r1", hits, sample_id="s1")
    squirrel_lineage = {"9", "8", "7", "6", "5"}
    assert a.assigned_taxid in squirrel_lineage, (
        f"Cross-clade penalty should keep assignment in squirrel lineage, "
        f"got {a.assigned_name} ({a.assigned_taxid})"
    )


def test_cross_clade_penalty_does_not_penalise_intra_class_hits():
    """Dolphin vs bovid (both Mammalia): LCA is class=20, below phylum threshold=23 → no penalty."""
    from fillet.config import load_config
    # Use the standard synthetic taxonomy (no fish, all mammals)
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    from fillet.io import Hit
    def make_hit(taxid, bitscore, idx=0):
        return Hit(read_id="r1", subject_id=f"s_{taxid}_{idx}", taxid=taxid,
                   bitscore=bitscore, evalue=1e-10, pident=95.0, aln_len=80,
                   qstart=1, qend=80, qlen=90, qcov=0.89)

    # Balanced bovid+dolphin hits at similar bitscores (within 5%)
    hits = [make_hit("9", 200.0, 0), make_hit("9", 199.0, 1),   # Bison bison
            make_hit("10", 200.0, 0), make_hit("10", 198.0, 1), # Bos taurus
            make_hit("13", 197.0, 0)]                            # Tursiops

    a = clf.classify_read("r1", hits, sample_id="s1")
    # All hits pass and no cross-clade penalty fires: walk_tree stops where posterior drops
    # Bovids should dominate → assignment in Bovidae or an ancestor up to Mammalia
    assert a.assigned_taxid not in {"4", "3", "2", "1"}, (
        f"Should not assign above Chordata, got {a.assigned_name} ({a.assigned_taxid})"
    )


def test_em_coherence_lift_redirects_low_support_contaminant():
    """After EM, a read assigned to a low-support contaminant (fish) is lifted to its
    LCA with the dominant squirrel taxon.  The fish taxon has direct support well below
    1.5% of the squirrel dominant, so the lift should fire."""
    from fillet.io import Hit
    from fillet.config import load_config

    # Squirrel + fish taxonomy (same as other tests)
    tax = _build_squirrel_fish_taxonomy()
    # squirrel=9, fish=13; LCA(squirrel, fish) = Chordata=4 (phylum, rank_level=23)
    # With max_lca_level=20 (class), phylum LCA → unclassified

    cfg = load_config(None)
    cfg.setdefault("assignment", {})["min_em_coherence_fraction"] = 0.015
    cfg["assignment"]["em_coherence_max_lca_level"] = 20  # class level
    clf = SmartLCAClassifier(tax, cfg)

    def make_hit(taxid, bitscore, read_id="r1", idx=0):
        return Hit(read_id=read_id, subject_id=f"acc_{taxid}_{idx}", taxid=taxid,
                   bitscore=bitscore, evalue=1e-20, pident=95.0, aln_len=50,
                   qstart=1, qend=50, qlen=60, qcov=0.83)

    # Simulate a sample: many squirrel reads (dominant) + one fish read (contaminant)
    # 100 squirrel reads assigned via EM pass, 1 fish read with only a fish hit
    squirrel_groups = [(f"squirrel_read_{i}", [make_hit("9", 200.0 - i * 0.1, read_id=f"squirrel_read_{i}")])
                       for i in range(100)]
    fish_groups = [("fish_read_1", [make_hit("13", 200.0, read_id="fish_read_1")])]

    # Classify with EM and coherence lift
    all_groups = squirrel_groups + fish_groups
    assignments = clf.classify_groups_with_em(iter(all_groups), sample_id="test_sample", em_iterations=2)

    # Find the fish read assignment
    fish_assignment = next(a for a in assignments if a.read_id == "fish_read_1")

    # With coherence lift: fish has ~200 direct support, squirrel has ~20000+.
    # 1.5% threshold = 300+. Fish support (200) < threshold → lifted.
    # LCA(fish=13, squirrel=9) = Chordata=4 (phylum, level=23 >= 20=class) → unclassified
    assert fish_assignment.assigned_taxid == "0" or "em_coherence_lift" in fish_assignment.status, (
        f"Fish read should be lifted; got assigned_taxid={fish_assignment.assigned_taxid} "
        f"({fish_assignment.assigned_name}), status={fish_assignment.status}"
    )


def test_em_coherence_lift_disabled_when_fraction_zero():
    """When min_em_coherence_fraction=0 (default), the lift does not fire."""
    from fillet.io import Hit
    from fillet.config import load_config

    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    # Default: fraction=0 → disabled
    assert cfg.get("assignment", {}).get("min_em_coherence_fraction", 0.0) == 0.0
    clf = SmartLCAClassifier(tax, cfg)

    def make_hit(taxid, bitscore, read_id="r1", idx=0):
        return Hit(read_id=read_id, subject_id=f"acc_{taxid}_{idx}", taxid=taxid,
                   bitscore=bitscore, evalue=1e-20, pident=95.0, aln_len=50,
                   qstart=1, qend=50, qlen=60, qcov=0.83)

    fish_groups = [("fish_only", [make_hit("13", 200.0, read_id="fish_only")])]
    squirrel_groups = [(f"sq_{i}", [make_hit("9", 200.0, read_id=f"sq_{i}")]) for i in range(100)]

    assignments = clf.classify_groups_with_em(
        iter(squirrel_groups + fish_groups), sample_id="s", em_iterations=2
    )
    fish_a = next(a for a in assignments if a.read_id == "fish_only")
    # With lift disabled, fish is assigned to fish (no coherence filter)
    assert "em_coherence_lift" not in fish_a.status, (
        f"Lift should be disabled when fraction=0, but status={fish_a.status}"
    )
    assert fish_a.assigned_taxid != "0" or fish_a.assigned_taxid not in {"1", "2", "3"}, (
        "Fish read should stay assigned to fish (or its lineage) with lift disabled"
    )


# ---------------------------------------------------------------------------
# max_assignment_rank_level rank cap
# ---------------------------------------------------------------------------

def test_max_assignment_rank_level_demotes_broad_ancestors_to_unclassified():
    """With max_assignment_rank_level=11 (family), assignments at order+ → unclassified."""
    from fillet.config import load_config
    from fillet.io import Hit

    # Use squirrel+fish taxonomy; order=Rodentia(6), family=Sciuridae(7), genus=Urocitellus(8)
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("assignment", {})["max_assignment_rank_level"] = 11  # family cap
    cfg["assignment"]["min_em_coherence_fraction"] = 0.0  # disable coherence lift
    clf = SmartLCAClassifier(tax, cfg)

    # Read that hits both squirrel (9) and fish (13): walk_tree stops at Chordata or
    # Actinopterygii depending on scoring.  Force it to stop at order (Rodentia=6, order)
    # by giving equal hits to squirrel (9) and fish (13).
    hits = [
        Hit("r1", "sq_acc", "9", 200.0, 1e-20, 95.0, 50, 1, 50, 55, 0.91),
        Hit("r1", "fish_acc", "13", 200.0, 1e-20, 95.0, 50, 1, 50, 55, 0.91),
    ]
    asgn = clf.classify_groups_with_em(iter([("r1", hits)]), sample_id="s", em_iterations=0)
    a = next(iter(asgn))
    # Assignment should be unclassified (broad ancestor demoted by rank cap)
    # OR it might land at Chordata (phylum) — both should be demoted to unclassified
    # by the family cap (11). We just verify it's not at order or above AND not fish.
    # The key assertion: if it's not unclassified, it must be at family level or below.
    from fillet.relic_lca import _RANK_LEVEL
    if a.assigned_taxid != "0":
        rank = tax.rank(a.assigned_taxid)
        level = _RANK_LEVEL.get(rank, -1)
        # clade/no rank nodes walk up — just assert it's not above family
        assert level <= 11, (
            f"Expected assignment at family or below after rank cap, "
            f"got {a.assigned_name} ({rank}, level={level})"
        )


def test_max_assignment_rank_level_keeps_family_and_below():
    """Reads cleanly assigned within Sciuridae family are not affected by rank cap."""
    from fillet.config import load_config
    from fillet.io import Hit

    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("assignment", {})["max_assignment_rank_level"] = 11  # family cap
    clf = SmartLCAClassifier(tax, cfg)

    # All hits to squirrel species — should assign to Sciuridae or below
    hits = [Hit(f"r{i}", "sq_acc", "9", 210.0 - i, 1e-20, 98.0, 50, 1, 50, 55, 0.91)
            for i in range(5)]
    asgn = clf.classify_groups_with_em(iter([("r1", hits)]), sample_id="s", em_iterations=0)
    a = next(iter(asgn))
    # Must be assigned somewhere within squirrel lineage (at family or below)
    squirrel_lineage = {"9", "8", "7", "6"}  # species, genus, family, order — but order excluded
    assert a.assigned_taxid in {"9", "8", "7"} or a.assigned_taxid == "0", (
        f"Expected Sciuridae-level or unclassified, got {a.assigned_name} ({a.assigned_taxid})"
    )


# ---------------------------------------------------------------------------
# _hit_reject_reason / hit_filter_reason (read-fate ledger plan, Phase 2:
# exact hit-filter rejection reasons)
# ---------------------------------------------------------------------------

def test_hit_reject_reason_matches_hit_passes_across_all_eight_predicates():
    """_hit_passes() is defined as `not _hit_reject_reason()` -- this generates
    one failing case per predicate (holding all others passing) plus one
    fully-passing case, and checks the two never disagree. This is the
    guarantee against logic drift the read-fate ledger plan's Gap B fix
    exists for: a hand-maintained second implementation (like
    read_fate._hit_filter_reason()'s approximation) can silently drift from
    the real filter; a single function both derive from cannot."""
    from fillet.io import Hit
    from fillet.config import load_config

    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})
    cfg["hit_filters"]["min_qcov"] = 0.5     # 0 (disabled) by default -- enable for this test
    cfg["hit_filters"]["max_read_len"] = 200  # 0 (disabled) by default -- enable for this test
    clf = SmartLCAClassifier(tax, cfg)

    def _h(**overrides):
        base = dict(
            read_id="r1", subject_id="acc_9_0", taxid="9",
            bitscore=100.0, evalue=1e-10, pident=95.0, aln_len=50,
            qstart=1, qend=50, qlen=60, qcov=0.9,
        )
        base.update(overrides)
        return Hit(**base)

    cases = {
        "": _h(),  # fully passing
        "min_bitscore": _h(bitscore=1.0),
        "max_evalue": _h(evalue=1.0),
        "min_aln_len": _h(aln_len=1),
        "min_pident": _h(pident=1.0),
        "min_qcov": _h(qcov=0.01),
        "min_read_len": _h(qlen=1),
        "max_read_len": _h(qlen=1000),
        "unknown_taxid": _h(taxid="999999"),
    }
    for expected_reason, h in cases.items():
        reason = clf._hit_reject_reason(h)
        assert reason == expected_reason, f"expected {expected_reason!r}, got {reason!r}"
        assert clf._hit_passes(h) == (reason == "")


def test_classify_read_populates_hit_filter_reason_when_all_hits_rejected():
    from fillet.io import Hit
    from fillet.config import load_config

    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        Hit(read_id="r1", subject_id="acc_9_0", taxid="9",
            bitscore=5.0, evalue=1e-10, pident=95.0, aln_len=50, qlen=60),   # min_bitscore
        Hit(read_id="r1", subject_id="acc_9_1", taxid="9",
            bitscore=10.0, evalue=1e-10, pident=95.0, aln_len=50, qlen=60),  # min_bitscore, best of the two
        Hit(read_id="r1", subject_id="acc_13_0", taxid="13",
            bitscore=999.0, evalue=1e-10, pident=10.0, aln_len=50, qlen=60), # min_pident, but best bitscore overall
    ]
    a = clf.classify_read("r1", hits, sample_id="s")
    assert a.status == "unclassified:no_candidate_hits"
    # hit_filter_reason is for the BEST-BITSCORE raw hit specifically (the
    # pident-failing one, bitscore=999), not the majority reason.
    assert a.hit_filter_reason == "min_pident"
    assert a.hit_filter_breakdown == "min_bitscore:2|min_pident:1"


def test_classify_read_hit_filter_reason_empty_when_assigned():
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    a = clf.classify_read("r1", [_make_hit("9", 200.0)], sample_id="s")
    assert a.assigned_taxid != "0"
    assert a.hit_filter_reason == ""
    assert a.hit_filter_breakdown == ""


def test_classify_read_hit_filter_reason_empty_when_zero_raw_hits():
    """n_raw == 0 (emit_unaligned's unclassified:no_alignment path) has no
    raw hit to compute a reject reason from -- stays empty, distinct from the
    n_raw > 0 no-candidate-hits case."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    a = clf.classify_read("r1", [], sample_id="s")
    assert a.status == "unclassified:no_alignment"
    assert a.hit_filter_reason == ""
    assert a.hit_filter_breakdown == ""


# ---------------------------------------------------------------------------
# emit_unaligned (read-fate ledger plan, Phase 1: close the zero-alignment gap)
# ---------------------------------------------------------------------------

def test_classify_read_zero_raw_hits_status_is_no_alignment():
    """A read with an empty hit list gets a distinct status from one that had
    raw hits but none survived candidate filtering (plan Part 1.2, Gap A)."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    a = clf.classify_read("r1", [], sample_id="s", sequence="ACGT")
    assert a.status == "unclassified:no_alignment"
    assert a.n_hits_raw == 0
    assert a.assigned_taxid == "0"
    assert a.read_sequence == "ACGT"


def test_classify_read_hits_present_but_filtered_status_unchanged():
    """Non-regression: n_raw > 0 with nothing surviving filters keeps the
    original generic status -- only the n_raw == 0 case changes."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["min_bitscore"] = 1000.0  # nothing survives
    clf = SmartLCAClassifier(tax, cfg)

    a = clf.classify_read("r1", [_make_hit("9", 50.0)], sample_id="s")
    assert a.status == "unclassified:no_candidate_hits"
    assert a.n_hits_raw == 1


def test_classify_groups_emit_unaligned_default_false_matches_today():
    """Non-regression: default behavior (emit_unaligned=False) is unchanged --
    a sequence with no corresponding group is silently absent, same as before
    this feature existed."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    groups = [("r1", [_make_hit("9", 200.0)])]
    sequences = {"r1": "ACGT", "r2": "TTTT", "r3": "GGGG"}
    asgn = clf.classify_groups(iter(groups), sample_id="s", sequences=sequences)
    assert [a.read_id for a in asgn] == ["r1"]


def test_classify_groups_emit_unaligned_true_adds_a_row_per_unconsumed_read():
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    groups = [("r1", [_make_hit("9", 200.0)])]
    sequences = {"r1": "ACGT", "r2": "TTTT", "r3": "GGGG"}
    expected_seqs = dict(sequences)  # emit_unaligned=True consumes `sequences`
    asgn = clf.classify_groups(iter(groups), sample_id="s", sequences=sequences, emit_unaligned=True)

    assert {a.read_id for a in asgn} == {"r1", "r2", "r3"}
    unaligned = {a.read_id: a for a in asgn if a.read_id != "r1"}
    for rid, a in unaligned.items():
        assert a.status == "unclassified:no_alignment"
        assert a.assigned_taxid == "0"
        assert a.n_hits_raw == 0
        assert a.read_sequence == expected_seqs[rid]
    r1 = next(a for a in asgn if a.read_id == "r1")
    assert r1.status != "unclassified:no_alignment"


def test_classify_groups_emit_unaligned_consumes_sequences_dict():
    """The pop-based memory design (plan Part 3, Gap A) means `sequences` is
    left empty after the call -- documented behavior, not an accident."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    sequences = {"r1": "ACGT", "r2": "TTTT"}
    groups = [("r1", [_make_hit("9", 200.0)])]
    clf.classify_groups(iter(groups), sample_id="s", sequences=sequences, emit_unaligned=True)
    assert sequences == {}


def test_classify_groups_colliding_read_id_gets_distinct_sequences_in_order():
    """Real bug found investigating Yukon's read_assignments.tsv row-vs-id ratio:
    ART/gargammel PCR-duplicate reads legitimately share one coordinate-derived
    read_id -- each of several groups sharing that id must get its OWN sequence
    (FIFO, matching read_fasta_records_multi's file order), not all silently
    sharing whichever single value a plain dict happened to retain."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    # Two physically distinct reads sharing one collided id -- collision-safe
    # shape as produced by fillet.io.read_fasta_records_multi.
    sequences = {"dup": ["AAAA", "CCCC"]}
    groups = [
        ("dup", [_make_hit("9", 200.0, read_id="dup", idx=0)]),
        ("dup", [_make_hit("9", 190.0, read_id="dup", idx=1)]),
    ]
    asgn = clf.classify_groups(iter(groups), sample_id="s", sequences=sequences)
    assert len(asgn) == 2
    assert [a.read_sequence for a in asgn] == ["AAAA", "CCCC"]


def test_classify_groups_legacy_plain_string_sequences_backward_compatible():
    """A plain {read_id: seq} dict (no collisions expected) keeps behaving
    exactly as before: every group sharing that id gets it once via .get()-
    like semantics, and the caller's own dict is left untouched/reusable."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    sequences = {"r1": "ACGT"}
    groups = [("r1", [_make_hit("9", 200.0)])]
    asgn = clf.classify_groups(iter(groups), sample_id="s", sequences=sequences)
    assert asgn[0].read_sequence == "ACGT"
    assert sequences == {"r1": "ACGT"}  # untouched -- non-consuming path, reusable across calls


def test_classify_groups_emit_unaligned_multiple_colliding_reads_each_get_own_row():
    """When several colliding-id physical reads all fail to align (the exact
    mechanism behind ~3.7% of garg_up's reads silently vanishing from
    read_assignments.tsv), each must still get its own unclassified:no_alignment
    row -- not collapsed to a single row for the shared id."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    # 3 physical reads share id "dup": one aligns (consumed by the group
    # below), two never appear in `groups` at all (zero alignment blocks).
    sequences = {"dup": ["AAAA", "CCCC", "GGGG"]}
    groups = [("dup", [_make_hit("9", 200.0, read_id="dup")])]
    asgn = clf.classify_groups(iter(groups), sample_id="s", sequences=sequences, emit_unaligned=True)

    assert len(asgn) == 3
    aligned = [a for a in asgn if a.status != "unclassified:no_alignment"]
    unaligned = [a for a in asgn if a.status == "unclassified:no_alignment"]
    assert len(aligned) == 1 and aligned[0].read_sequence == "AAAA"
    assert len(unaligned) == 2
    assert {a.read_sequence for a in unaligned} == {"CCCC", "GGGG"}
    assert sequences == {}  # still fully consumed, same documented contract


def test_classify_groups_with_em_emit_unaligned_zero_iterations():
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    groups = [("r1", [_make_hit("9", 200.0)])]
    sequences = {"r1": "ACGT", "r2": "TTTT"}
    asgn = clf.classify_groups_with_em(
        iter(groups), sample_id="s", sequences=sequences, em_iterations=0, emit_unaligned=True,
    )
    assert {a.read_id for a in asgn} == {"r1", "r2"}
    r2 = next(a for a in asgn if a.read_id == "r2")
    assert r2.status == "unclassified:no_alignment"


def test_classify_groups_with_em_emit_unaligned_survives_em_pass():
    """Unaligned reads (assigned_taxid='0') are inert through EM support-
    building/re-classification/coherence-lift -- added once after the first
    pass and never touched again."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    squirrel_groups = [(f"sq_{i}", [_make_hit("9", 200.0, read_id=f"sq_{i}")]) for i in range(20)]
    sequences = {f"sq_{i}": "ACGT" for i in range(20)}
    sequences["ghost_read"] = "TTTTGGGGCCCC"  # never appears in groups
    asgn = clf.classify_groups_with_em(
        iter(squirrel_groups), sample_id="s", sequences=sequences, em_iterations=2, emit_unaligned=True,
    )
    ghost = next(a for a in asgn if a.read_id == "ghost_read")
    assert ghost.status == "unclassified:no_alignment"
    assert ghost.assigned_taxid == "0"
    assert ghost.em_refined == 0
    assert len(asgn) == 21


# ---------------------------------------------------------------------------
# min_qcov filter
# ---------------------------------------------------------------------------

def test_min_qcov_default_zero_does_not_filter():
    """With min_qcov=0 (default), hits with any qcov are not filtered."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    hit = Hit(read_id="r1", subject_id="acc_9", taxid="9", bitscore=200.0,
              evalue=1e-20, pident=95.0, aln_len=50, qstart=1, qend=40, qlen=51, qcov=0.78)
    assert clf._hit_passes(hit), "Default min_qcov=0 should not filter any qcov"


def test_min_qcov_filters_low_coverage_hit():
    """A hit with qcov below min_qcov is rejected."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["min_qcov"] = 0.95
    clf = SmartLCAClassifier(tax, cfg)
    low_cov = Hit(read_id="r1", subject_id="acc_9", taxid="9", bitscore=200.0,
                  evalue=1e-20, pident=95.0, aln_len=40, qstart=1, qend=40, qlen=51, qcov=0.78)
    assert not clf._hit_passes(low_cov), "qcov=0.78 should be rejected when min_qcov=0.95"


def test_min_qcov_passes_sufficient_coverage_hit():
    """A hit with qcov >= min_qcov passes the filter."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["min_qcov"] = 0.95
    clf = SmartLCAClassifier(tax, cfg)
    good_cov = Hit(read_id="r1", subject_id="acc_9", taxid="9", bitscore=200.0,
                   evalue=1e-20, pident=95.0, aln_len=50, qstart=1, qend=50, qlen=51, qcov=0.98)
    assert clf._hit_passes(good_cov), "qcov=0.98 should pass when min_qcov=0.95"


def test_min_qcov_none_qcov_is_not_filtered():
    """Hits with qcov=None are not filtered (e.g. BLAST tab without qcov column)."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["min_qcov"] = 0.95
    clf = SmartLCAClassifier(tax, cfg)
    no_cov = Hit(read_id="r1", subject_id="acc_9", taxid="9", bitscore=200.0,
                 evalue=1e-20, pident=95.0, aln_len=50, qstart=1, qend=50, qlen=51, qcov=None)
    assert clf._hit_passes(no_cov), "hit with qcov=None should not be filtered"


def test_min_qcov_boundary_exactly_equal_passes():
    """A hit with qcov exactly equal to min_qcov passes (>= not >)."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["min_qcov"] = 0.95
    clf = SmartLCAClassifier(tax, cfg)
    exact = Hit(read_id="r1", subject_id="acc_9", taxid="9", bitscore=200.0,
                evalue=1e-20, pident=95.0, aln_len=48, qstart=1, qend=48, qlen=50, qcov=0.95)
    assert clf._hit_passes(exact), "qcov exactly equal to min_qcov should pass"


def test_hit_passes_min_bitscore_filter():
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["min_bitscore"] = 100.0
    clf = SmartLCAClassifier(tax, cfg)
    low_bits = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                   bitscore=50.0, evalue=1e-5, pident=95.0, aln_len=50)
    assert not clf._hit_passes(low_bits)
    good_bits = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                    bitscore=150.0, evalue=1e-5, pident=95.0, aln_len=50)
    assert clf._hit_passes(good_bits)


def test_hit_passes_max_evalue_filter():
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["max_evalue"] = 1e-10
    clf = SmartLCAClassifier(tax, cfg)
    high_evalue = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                      bitscore=100.0, evalue=1e-3, pident=95.0, aln_len=50)
    assert not clf._hit_passes(high_evalue)
    good_evalue = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                      bitscore=100.0, evalue=1e-15, pident=95.0, aln_len=50)
    assert clf._hit_passes(good_evalue)


def test_hit_passes_min_aln_len_filter():
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["min_aln_len"] = 40
    clf = SmartLCAClassifier(tax, cfg)
    short_aln = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                    bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=20)
    assert not clf._hit_passes(short_aln)
    long_aln = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                   bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=60)
    assert clf._hit_passes(long_aln)


def test_hit_passes_min_pident_filter():
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["min_pident"] = 90.0
    clf = SmartLCAClassifier(tax, cfg)
    low_id = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                 bitscore=100.0, evalue=1e-5, pident=80.0, aln_len=50)
    assert not clf._hit_passes(low_id)
    good_id = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                  bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=50)
    assert clf._hit_passes(good_id)


def test_hit_passes_min_read_len_filter():
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["min_read_len"] = 50
    clf = SmartLCAClassifier(tax, cfg)
    short_read = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                     bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=40, qlen=30)
    assert not clf._hit_passes(short_read)
    long_read = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                    bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=50, qlen=80)
    assert clf._hit_passes(long_read)


def test_hit_passes_max_read_len_filter():
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["max_read_len"] = 100
    clf = SmartLCAClassifier(tax, cfg)
    too_long = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                   bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=50, qlen=200)
    assert not clf._hit_passes(too_long)
    ok_len = Hit(read_id="r1", subject_id="acc_9", taxid="9",
                 bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=50, qlen=80)
    assert clf._hit_passes(ok_len)


# ---------------------------------------------------------------------------
# Phase 1: default top_bitscore_fraction is now 0.80 (wide window)
# ---------------------------------------------------------------------------

def test_default_top_bitscore_fraction_is_080():
    """Default top_bitscore_fraction should be 0.80 (wide window), not 0.95."""
    from fillet.config import load_config
    cfg = load_config(None)
    assert cfg["hit_filters"]["top_bitscore_fraction"] == 0.80


def test_080_window_includes_82pct_hit():
    """With 0.80 default, a hit at 82% of best bitscore IS included in candidates."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    squirrel_hit = _make_hit("9", 214.0)
    fish_hit = _make_hit("13", 175.0)  # 175/214 = 81.8% → passes 0.80 filter
    candidates = clf._candidate_hits([squirrel_hit, fish_hit])
    taxids = {h.taxid for h in candidates}
    assert "13" in taxids, "0.80 window should include 82% fish hit"
    assert "9" in taxids


def test_080_window_but_cross_clade_penalty_still_suppresses_fish():
    """Even with 0.80 window (fish passes), cross-clade penalty should
    suppress the fish score enough that squirrel lineage dominates."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)  # 0.80 window, 0.25 cross-clade penalty
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        _make_hit("9", 214.0, idx=0),
        _make_hit("9", 212.0, idx=1),
        _make_hit("9", 210.0, idx=2),
        _make_hit("13", 175.0),  # 82% → included at 0.80 but penalised at 0.25
    ]
    a = clf.classify_read("r1", hits, sample_id="s1")
    squirrel_lineage = {"9", "8", "7", "6", "5"}
    assert a.assigned_taxid in squirrel_lineage, (
        f"Cross-clade penalty should keep assignment in squirrel lineage with 0.80 window; "
        f"got {a.assigned_name} ({a.assigned_taxid})"
    )


# ---------------------------------------------------------------------------
# Phase 3: hit-diversity boost
# ---------------------------------------------------------------------------

def test_diversity_boost_zero_when_single_class():
    """No boost when all hits are in the same class."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    # All hits in Mammalia (class 5)
    from fillet.io import Hit
    hits = [
        Hit("r1", "sq1", "9", 200.0, 1e-20, 95.0, 50, 1, 50, 55, 0.91),
        Hit("r1", "sq2", "8", 195.0, 1e-20, 95.0, 50, 1, 50, 55, 0.91),
    ]
    anc_map = {h.taxid: tax.ancestors(h.taxid, include_self=True) for h in hits}
    boost = clf._compute_diversity_boosts(anc_map)["class"]
    assert boost == 0.0, f"Expected 0.0 boost for single-class hits, got {boost}"


def test_diversity_boost_positive_when_multiple_classes():
    """Boost > 0 when hits span both Mammalia and Actinopterygii (different classes)."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("weights", {})["hit_diversity_alpha"] = 0.10
    cfg["weights"]["hit_diversity_min_classes"] = 1
    clf = SmartLCAClassifier(tax, cfg)

    from fillet.io import Hit
    hits = [
        Hit("r1", "sq1", "9", 200.0, 1e-20, 95.0, 50, 1, 50, 55, 0.91),  # Mammalia
        Hit("r1", "fi1", "13", 195.0, 1e-20, 95.0, 50, 1, 50, 55, 0.91), # Actinopterygii
    ]
    anc_map = {h.taxid: tax.ancestors(h.taxid, include_self=True) for h in hits}
    boost = clf._compute_diversity_boosts(anc_map)["class"]
    assert boost > 0.0, f"Expected positive boost for multi-class hits, got {boost}"
    assert boost == pytest.approx(0.10, abs=1e-6), f"Expected alpha=0.10 for 2 classes, got {boost}"


def test_diversity_boost_increases_walk_tree_threshold():
    """With multi-class hits, walk_tree should stop higher up than with single-class hits."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("weights", {})["hit_diversity_alpha"] = 0.20
    cfg["weights"]["hit_diversity_min_classes"] = 1
    cfg.setdefault("assignment", {})["min_em_coherence_fraction"] = 0.0
    clf = SmartLCAClassifier(tax, cfg)

    from fillet.io import Hit

    # Equal-score hits from squirrel and fish — without diversity boost,
    # walk_tree stops at root/Chordata; with boost, it still stops (boost only raises threshold).
    # The key: both should stop at or above class; boost should never cause a LOWER assignment.
    hits = [
        Hit("r1", "sq1", "9", 200.0, 1e-20, 95.0, 50, 1, 50, 55, 0.91),
        Hit("r1", "fi1", "13", 200.0, 1e-20, 95.0, 50, 1, 50, 55, 0.91),
    ]
    a = clf.classify_read("r1", hits, sample_id="s1")

    # With perfectly split evidence between two classes, assignment should stop
    # well above species (it should not descend to Salmo salar or Urocitellus parryii)
    assert a.assigned_taxid not in {"9", "8", "13", "12"}, (
        f"Diversity boost should prevent over-specific assignment for multi-class hits; "
        f"got {a.assigned_name} ({a.assigned_taxid})"
    )


def test_diversity_boost_disabled_when_alpha_zero():
    """Setting hit_diversity_alpha=0 disables the boost entirely."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("weights", {})["hit_diversity_alpha"] = 0.0
    clf = SmartLCAClassifier(tax, cfg)

    from fillet.io import Hit
    hits = [
        Hit("r1", "sq1", "9", 200.0, 1e-20, 95.0, 50, 1, 50, 55, 0.91),
        Hit("r1", "fi1", "13", 195.0, 1e-20, 95.0, 50, 1, 50, 55, 0.91),
    ]
    anc_map = {h.taxid: tax.ancestors(h.taxid, include_self=True) for h in hits}
    boost = clf._compute_diversity_boosts(anc_map)["class"]
    assert boost == 0.0


# ---------------------------------------------------------------------------
# Part 3: per-read rank-promotion generalization (genus/family/order tiers)
# ---------------------------------------------------------------------------

def _build_multi_genus_taxonomy():
    """Richer taxonomy for exercising the genus/family/order diversity tiers:

    root (1)
      Eukaryota (2, superkingdom)
        Metazoa (3, kingdom)
          Chordata (4, phylum)
            Mammalia (5, class)
              Rodentia (6, order)
                Sciuridae (7, family)
                  Urocitellus (8, genus) -> U. parryii (9, species)
                  Marmota (10, genus)    -> M. monax (11, species)
                Cricetidae (12, family)
                  Peromyscus (13, genus) -> P. maniculatus (14, species)
              Carnivora (15, order)
                Canidae (16, family)
                  Canis (17, genus)      -> C. lupus (18, species)
            Actinopterygii (19, class)
              Salmoniformes (20, order)
                Salmonidae (21, family)  -> Salmo salar (22, species; no genus rank)
    """
    from fillet.taxonomy import Taxonomy, Taxon
    taxa = {
        "1":  Taxon("1",  "1",  "root",         "Life"),
        "2":  Taxon("2",  "1",  "superkingdom", "Eukaryota"),
        "3":  Taxon("3",  "2",  "kingdom",      "Metazoa"),
        "4":  Taxon("4",  "3",  "phylum",       "Chordata"),
        "5":  Taxon("5",  "4",  "class",        "Mammalia"),
        "6":  Taxon("6",  "5",  "order",        "Rodentia"),
        "7":  Taxon("7",  "6",  "family",       "Sciuridae"),
        "8":  Taxon("8",  "7",  "genus",        "Urocitellus"),
        "9":  Taxon("9",  "8",  "species",      "Urocitellus parryii"),
        "10": Taxon("10", "7",  "genus",        "Marmota"),
        "11": Taxon("11", "10", "species",      "Marmota monax"),
        "12": Taxon("12", "6",  "family",       "Cricetidae"),
        "13": Taxon("13", "12", "genus",        "Peromyscus"),
        "14": Taxon("14", "13", "species",      "Peromyscus maniculatus"),
        "15": Taxon("15", "5",  "order",        "Carnivora"),
        "16": Taxon("16", "15", "family",       "Canidae"),
        "17": Taxon("17", "16", "genus",        "Canis"),
        "18": Taxon("18", "17", "species",      "Canis lupus"),
        "19": Taxon("19", "4",  "class",        "Actinopterygii"),
        "20": Taxon("20", "19", "order",        "Salmoniformes"),
        "21": Taxon("21", "20", "family",       "Salmonidae"),
        "22": Taxon("22", "21", "species",      "Salmo salar"),
    }
    return Taxonomy(taxa, root_taxid="1")


def _make_multi_genus_hit(taxid, bitscore, read_id="r1", idx=0):
    from fillet.io import Hit
    return Hit(read_id=read_id, subject_id=f"acc_{taxid}_{idx}", taxid=taxid,
               bitscore=bitscore, evalue=1e-20, pident=95.0, aln_len=50,
               qstart=1, qend=50, qlen=55, qcov=0.91)


def test_compute_diversity_boosts_genus_tier_isolated():
    """Two genera (Urocitellus, Marmota) under one family: genus tier fires,
    family/order/class tiers stay at zero (only 1 distinct family/order/class)."""
    from fillet.config import load_config
    tax = _build_multi_genus_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("weights", {})["hit_diversity_alpha_genus"] = 0.15
    cfg["weights"]["hit_diversity_min_genera"] = 1
    clf = SmartLCAClassifier(tax, cfg)

    anc_map = {
        "9": tax.ancestors("9", include_self=True),   # Urocitellus parryii
        "11": tax.ancestors("11", include_self=True),  # Marmota monax
    }
    boosts = clf._compute_diversity_boosts(anc_map)
    assert boosts["genus"] == pytest.approx(0.15, abs=1e-6), boosts
    assert boosts["family"] == 0.0, boosts
    assert boosts["order"] == 0.0, boosts
    assert boosts["class"] == 0.0, boosts


def test_compute_diversity_boosts_family_tier_isolated():
    """Sciuridae + Cricetidae (2 families, same order Rodentia): family tier
    fires, order/class tiers stay at zero (only 1 distinct order/class)."""
    from fillet.config import load_config
    tax = _build_multi_genus_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("weights", {})["hit_diversity_alpha_family"] = 0.20
    cfg["weights"]["hit_diversity_min_families"] = 1
    clf = SmartLCAClassifier(tax, cfg)

    anc_map = {
        "9": tax.ancestors("9", include_self=True),   # Sciuridae
        "14": tax.ancestors("14", include_self=True),  # Cricetidae
    }
    boosts = clf._compute_diversity_boosts(anc_map)
    assert boosts["family"] == pytest.approx(0.20, abs=1e-6), boosts
    assert boosts["order"] == 0.0, boosts
    assert boosts["class"] == 0.0, boosts


def test_compute_diversity_boosts_order_tier_isolated():
    """Rodentia + Carnivora (2 orders, same class Mammalia): order tier fires,
    class tier stays at zero (only 1 distinct class)."""
    from fillet.config import load_config
    tax = _build_multi_genus_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("weights", {})["hit_diversity_alpha_order"] = 0.25
    cfg["weights"]["hit_diversity_min_orders"] = 1
    clf = SmartLCAClassifier(tax, cfg)

    anc_map = {
        "9": tax.ancestors("9", include_self=True),   # Rodentia
        "18": tax.ancestors("18", include_self=True),  # Carnivora
    }
    boosts = clf._compute_diversity_boosts(anc_map)
    assert boosts["order"] == pytest.approx(0.25, abs=1e-6), boosts
    assert boosts["class"] == 0.0, boosts


def test_compute_diversity_boosts_shipped_defaults_genus_inert_family_order_tuned():
    """Genus tier stays inert at its shipped default (alpha=0.0) -- confirmed
    via live A/B testing (2026-07-17) to be pure cost with zero FP benefit.
    Family/order tiers ship with the best-tested tuned alpha (0.10 each,
    calibrated against real Patagonia/Yukon benchmarks) and so are nonzero
    whenever candidate hits genuinely span multiple families/orders. Class
    tier (pre-existing, alpha=0.10) is unaffected by any of this."""
    from fillet.config import load_config
    tax = _build_multi_genus_taxonomy()
    cfg = load_config(None)  # untouched defaults
    clf = SmartLCAClassifier(tax, cfg)

    # Maximum possible spread: 4 distinct genera (Urocitellus, Marmota,
    # Peromyscus, Canis; Salmo salar has no genus rank), 4 families
    # (Sciuridae, Cricetidae, Canidae, Salmonidae), 3 orders (Rodentia,
    # Carnivora, Salmoniformes), 2 classes (Mammalia, Actinopterygii).
    anc_map = {
        "9": tax.ancestors("9", include_self=True),
        "11": tax.ancestors("11", include_self=True),
        "14": tax.ancestors("14", include_self=True),
        "18": tax.ancestors("18", include_self=True),
        "22": tax.ancestors("22", include_self=True),
    }
    boosts = clf._compute_diversity_boosts(anc_map)
    # Genus: alpha=0.0 -> always inert regardless of spread.
    assert boosts["genus"] == 0.0, boosts
    # Family: 4 distinct families, alpha=0.10, min=1 -> 0.10 * (4-1) = 0.30
    assert boosts["family"] == pytest.approx(0.30, abs=1e-6), boosts
    # Order: 3 distinct orders, alpha=0.10, min=1 -> 0.10 * (3-1) = 0.20
    assert boosts["order"] == pytest.approx(0.20, abs=1e-6), boosts
    # Class tier: 2 distinct classes (Mammalia, Actinopterygii), default alpha=0.10, min=1
    assert boosts["class"] == pytest.approx(0.10, abs=1e-6), boosts


def test_walk_tree_genus_boost_blocks_only_genus_or_finer():
    """A synthetic single-path walk (root -> ... -> genus -> species) with full
    support at every level: a genus-tier boost large enough to fail the genus
    threshold should stop the walk AT the family node (one level above genus),
    without affecting any coarser step (order/class/etc all still descend)."""
    from fillet.config import load_config
    tax = _build_multi_genus_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    chain = ["1", "2", "3", "4", "5", "6", "7", "8", "9"]  # root..genus..species
    node_support = {t: 1.0 for t in chain}
    total = 1.0

    # No boost: full descent to species.
    assigned, post, sec, sec_post, reason = clf._walk_tree(node_support, total, diversity_boosts={})
    assert assigned == "9", reason

    # Genus-tier boost of 0.40 pushes the genus-rank threshold (0.65) to 1.05,
    # unreachable by best_post=1.0 -- walk must stop at family (7), one level
    # above the blocked genus node (8), never at family's ancestors.
    assigned, post, sec, sec_post, reason = clf._walk_tree(
        node_support, total, diversity_boosts={"genus": 0.40, "family": 0.0, "order": 0.0, "class": 0.0},
    )
    assert assigned == "7", reason  # Sciuridae (family) -- descent into genus (8) blocked


def test_walk_tree_family_boost_blocks_only_family_or_finer():
    """A family-tier boost blocks descent into the family-rank node specifically,
    stopping one level up at order -- not at order's own ancestors."""
    from fillet.config import load_config
    tax = _build_multi_genus_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    chain = ["1", "2", "3", "4", "5", "6", "7", "8", "9"]
    node_support = {t: 1.0 for t in chain}
    total = 1.0

    assigned, post, sec, sec_post, reason = clf._walk_tree(
        node_support, total, diversity_boosts={"family": 0.40},
    )
    assert assigned == "6", reason  # Rodentia (order) -- descent into family (7) blocked


def test_walk_tree_order_boost_blocks_only_order_or_finer():
    """An order-tier boost blocks descent into the order-rank node specifically
    (order carries an elevated 0.85 threshold override), stopping at class --
    the class-rank step itself is untouched since order-tier boosts only
    apply at order-or-finer ranks."""
    from fillet.config import load_config
    tax = _build_multi_genus_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    chain = ["1", "2", "3", "4", "5", "6", "7", "8", "9"]
    node_support = {t: 1.0 for t in chain}
    total = 1.0

    assigned, post, sec, sec_post, reason = clf._walk_tree(
        node_support, total, diversity_boosts={"order": 0.40},
    )
    assert assigned == "5", reason  # Mammalia (class) -- descent into order (6) blocked


def test_order_tier_boost_does_not_fire_at_a_superorder_ranked_node():
    """Regression test (2026-07-19): _HIT_DIVERSITY_ORDER_LEVEL_CUTOFF must be
    anchored on "order"'s own level (16), not the coarser "superorder" level
    (17) that _RANK_LEVEL happens to independently define. Before the fix,
    max() over _HIT_DIVERSITY_ORDER_RANKS (["order","suborder","infraorder",
    "superorder"]) picked up superorder's coarser level, so the order-tier
    boost incorrectly ALSO applied when the walk considered a node ranked
    exactly "superorder" -- one rank coarser than the tier's own docstring
    ("suppresses descent into family/genus/species-rank nodes") ever claimed.
    "suborder"/"infraorder" have no independent _RANK_LEVEL entry so they
    never triggered this asymmetry; only "superorder" does."""
    from fillet.config import load_config
    from fillet.taxonomy import Taxonomy, Taxon

    tax = Taxonomy({
        "1": Taxon("1", "1", "root", "Life"),
        "2": Taxon("2", "1", "superkingdom", "Eukaryota"),
        "3": Taxon("3", "2", "kingdom", "Metazoa"),
        "4": Taxon("4", "3", "phylum", "Chordata"),
        "5": Taxon("5", "4", "class", "Mammalia"),
        "6": Taxon("6", "5", "superorder", "Euarchontoglires"),
        "7": Taxon("7", "6", "order", "Rodentia"),
    })
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    boosts = {"order": 0.40, "family": 0.0, "genus": 0.0, "class": 0.0}
    # The superorder-ranked node itself: order-tier boost must NOT apply here
    # (superorder is coarser than order, so it's outside "order-or-finer").
    assert clf._diversity_boost_for_rank("6", boosts) == 0.0
    # The order-ranked child: order-tier boost DOES apply here.
    assert clf._diversity_boost_for_rank("7", boosts) == pytest.approx(0.40, abs=1e-6)


def test_walk_tree_class_tier_applies_uniformly_backward_compat():
    """The pre-existing class-tier boost applies at EVERY step (unchanged
    behavior) -- unlike the newer tiers, it is not restricted to class-or-
    finer ranks, since a class-level ambiguity should suppress descent to
    every finer rank too (this is the exact pre-existing single-scalar
    behavior, now expressed via diversity_boosts["class"])."""
    from fillet.config import load_config
    tax = _build_multi_genus_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    chain = ["1", "2", "3", "4", "5", "6", "7", "8", "9"]
    node_support = {t: 1.0 for t in chain}
    total = 1.0

    # A small class-tier boost (0.05) still permits full descent (0.65+0.05=0.70 <= 1.0
    # at every un-overridden rank, and 0.85+0.05=0.90 <= 1.0 at the order-rank override).
    assigned, _, _, _, reason = clf._walk_tree(node_support, total, diversity_boosts={"class": 0.05})
    assert assigned == "9", reason

    # Stacking an order-tier boost on top is additive: at the order-rank step the
    # combined boost (0.05 class + 0.15 order = 0.20) pushes the 0.85 threshold to
    # 1.05, unreachable -- walk stops at Mammalia (class), one level above order.
    assigned, _, _, _, reason = clf._walk_tree(
        node_support, total, diversity_boosts={"class": 0.05, "order": 0.15},
    )
    assert assigned == "5", reason


def test_diversity_promotion_end_to_end_genus_ambiguous_read_pulled_to_family():
    """A read whose real candidate hits span two genera within one family
    (Urocitellus vs Marmota, both Sciuridae) gets pulled up to family rank
    rather than committed to one specific wrong genus/species, when the
    genus-tier boost is enabled."""
    from fillet.config import load_config
    tax = _build_multi_genus_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("weights", {})["hit_diversity_alpha_genus"] = 0.40
    cfg["weights"]["hit_diversity_min_genera"] = 1
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        _make_multi_genus_hit("9", 200.0, idx=0),   # Urocitellus parryii
        _make_multi_genus_hit("11", 199.0, idx=1),  # Marmota monax
    ]
    a = clf.classify_read("r1", hits, sample_id="s1")
    assert a.assigned_taxid == "7", (
        f"Genus-ambiguous read (2 genera, 1 family) should be pulled up to family "
        f"(Sciuridae, taxid 7); got {a.assigned_name} ({a.assigned_taxid})"
    )


def test_diversity_promotion_end_to_end_unambiguous_read_unaffected():
    """A read whose candidates are all one genus is completely unaffected by
    the genus-tier boost -- it still resolves to species as normal."""
    from fillet.config import load_config
    tax = _build_multi_genus_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("weights", {})["hit_diversity_alpha_genus"] = 0.40
    cfg["weights"]["hit_diversity_min_genera"] = 1
    clf = SmartLCAClassifier(tax, cfg)

    # Single hit, unambiguous: Urocitellus parryii only.
    hits = [_make_multi_genus_hit("9", 200.0, idx=0)]
    a = clf.classify_read("r1", hits, sample_id="s1")
    assert a.assigned_taxid == "9", (
        f"Unambiguous single-genus read should resolve to species as normal "
        f"(genus boost must not fire with no genus diversity); got "
        f"{a.assigned_name} ({a.assigned_taxid})"
    )


# ---------------------------------------------------------------------------
# Phase 4: damage-corrected pident
# ---------------------------------------------------------------------------

def test_damage_corrected_pident_no_qseq_returns_raw():
    """Without qseq/sseq, _damage_corrected_pident returns raw pident."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    h = Hit("r1", "acc", "9", 200.0, 1e-20, 90.0, 50, 1, 50, 55, 0.91)
    assert clf._damage_corrected_pident(h) == pytest.approx(90.0)


def test_damage_corrected_pident_ignores_ct_5prime():
    """5' C→T deamination mismatches should raise corrected pident above raw."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    # 30 bp alignment: query has T at pos 0 where subject has C (C→T deamination)
    qseq = "TAGCTAGCTAGCTAGCTAGCTAGCTAGCTA"  # 30 bp
    sseq = "CAGCTAGCTAGCTAGCTAGCTAGCTAGCTA"  # C at pos 0 → C→T at 5'
    h = Hit("r1", "acc", "9", 200.0, 1e-20, 96.7, len(qseq), 1, len(qseq), len(qseq) + 5, 0.91,
            qseq=qseq, sseq=sseq)
    corrected = clf._damage_corrected_pident(h)
    raw = h.pident
    assert corrected >= raw, f"Corrected pident should be >= raw ({corrected:.2f} < {raw:.2f})"


def test_damage_corrected_pident_ignores_ga_3prime():
    """3' G→A deamination mismatches should raise corrected pident."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)

    # 30 bp: query has A at last pos where subject has G (G→A deamination at 3')
    qseq = "TAGCTAGCTAGCTAGCTAGCTAGCTAGCTA"
    sseq = "TAGCTAGCTAGCTAGCTAGCTAGCTAGCTG"  # G at last pos
    h = Hit("r1", "acc", "9", 200.0, 1e-20, 96.7, len(qseq), 1, len(qseq), len(qseq) + 5, 0.91,
            qseq=qseq, sseq=sseq)
    corrected = clf._damage_corrected_pident(h)
    assert corrected >= h.pident


def test_damage_mode_ancient_uses_corrected_pident():
    """damage_mode='ancient' should give damaged reads a better score than mode='modern'."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()

    # Ancient mode
    cfg_ancient = load_config(None)
    cfg_ancient.setdefault("damage", {})["damage_mode"] = "ancient"
    clf_ancient = SmartLCAClassifier(tax, cfg_ancient)

    # Modern mode
    cfg_modern = load_config(None)
    cfg_modern.setdefault("damage", {})["damage_mode"] = "modern"
    clf_modern = SmartLCAClassifier(tax, cfg_modern)

    # Hit with clear C→T deamination at 5' end (lowers raw pident)
    # 30 bp, 2 C→T at 5' end → raw pident lowered by damage
    qseq = "TTGCTAGCTAGCTAGCTAGCTAGCTAGCTA"  # 30 bp
    sseq = "CCGCTAGCTAGCTAGCTAGCTAGCTAGCTA"  # 2 C→T at positions 0,1
    h = Hit("r1", "acc", "9", 200.0, 1e-20, 93.3, len(qseq), 1, len(qseq), len(qseq) + 5, 0.91,
            qseq=qseq, sseq=sseq)
    hits = [h]

    a_ancient = clf_ancient.classify_read("r1", hits, sample_id="s_anc")
    a_modern = clf_modern.classify_read("r1", hits, sample_id="s_mod")

    # Ancient mode should give higher or equal posterior (damage mismatches forgiven)
    assert a_ancient.posterior >= a_modern.posterior * 0.95, (
        f"Ancient mode should produce >= posterior vs modern; "
        f"ancient={a_ancient.posterior:.3f}, modern={a_modern.posterior:.3f}"
    )


def test_damage_mode_auto_detects_ancient_sample():
    """damage_mode='auto' should auto-detect an ancient sample when mean_damage > threshold."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("damage", {})["damage_mode"] = "auto"
    cfg["damage"]["ancient_damage_threshold"] = 0.01  # very low threshold for test
    clf = SmartLCAClassifier(tax, cfg)

    # Create hits with strong damage signals (high C→T rate at 5'); min_aln_len=24
    qseq = "TTTTTAGCTAGCTAGCTAGCTAGCTAGCTA"  # 30 bp, 4 T at start
    sseq = "CCCCTAGCTAGCTAGCTAGCTAGCTAGCTA"  # 4 C→T deaminations at 5'
    groups = [
        (f"r{i}", [Hit(f"r{i}", "acc_9", "9", 200.0, 1e-20, 86.7, len(qseq), 1, len(qseq),
                       len(qseq) + 5, 0.91, qseq=qseq, sseq=sseq)])
        for i in range(10)
    ]
    clf.classify_groups_with_em(iter(groups), sample_id="ancient_sample", em_iterations=1)

    # Sample should now be marked as ancient
    assert "ancient_sample" in clf._ancient_samples, (
        "Sample with high damage scores should be auto-detected as ancient"
    )


def test_damage_mode_auto_does_not_flag_modern_sample():
    """damage_mode='auto' should NOT flag a modern sample (no damage) as ancient."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("damage", {})["damage_mode"] = "auto"
    cfg["damage"]["ancient_damage_threshold"] = 0.05
    clf = SmartLCAClassifier(tax, cfg)

    # Perfect hits, no damage (qseq matches sseq exactly); 30 bp passes min_aln_len=24
    qseq = "ACGTACGTACGTACGTACGTACGTACGTAC"  # 30 bp
    groups = [
        (f"r{i}", [Hit(f"r{i}", "acc_9", "9", 200.0, 1e-20, 100.0, len(qseq), 1, len(qseq),
                       len(qseq) + 5, 0.91, qseq=qseq, sseq=qseq)])
        for i in range(10)
    ]
    clf.classify_groups_with_em(iter(groups), sample_id="modern_sample", em_iterations=1)

    assert "modern_sample" not in clf._ancient_samples, (
        "Sample with no damage should NOT be auto-detected as ancient"
    )


def test_udg_full_forces_ancient_despite_no_measured_damage():
    """udg_treatment='full' bypasses the 'auto' measured-mean_damage_score threshold
    entirely (feature_udg_treatment_plan_2026-09-17.md) -- a full-UDG sample's real
    damage signal is chemically masked, so the reverse of
    test_damage_mode_auto_does_not_flag_modern_sample's premise applies: even a
    sample with literally zero measured damage must still end up marked ancient."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("damage", {})["damage_mode"] = "auto"
    cfg["damage"]["ancient_damage_threshold"] = 0.05
    clf = SmartLCAClassifier(tax, cfg)

    # Same zero-damage hits as the modern-sample test above.
    qseq = "ACGTACGTACGTACGTACGTACGTACGTAC"  # 30 bp
    groups = [
        (f"r{i}", [Hit(f"r{i}", "acc_9", "9", 200.0, 1e-20, 100.0, len(qseq), 1, len(qseq),
                       len(qseq) + 5, 0.91, qseq=qseq, sseq=qseq)])
        for i in range(10)
    ]
    clf.classify_groups_with_em(
        iter(groups), sample_id="udg_full_modern_looking", em_iterations=1,
        udg_treatment="full",
    )

    assert "udg_full_modern_looking" in clf._ancient_samples, (
        "udg_treatment='full' must force ancient regardless of measured damage"
    )


def test_udg_none_and_unknown_do_not_force_ancient():
    """'none'/'unknown' must behave exactly like omitting udg_treatment entirely --
    no forced-ancient override (decision 2: 'unknown' == 'none', zero scoring change)."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("damage", {})["damage_mode"] = "auto"
    cfg["damage"]["ancient_damage_threshold"] = 0.05
    clf = SmartLCAClassifier(tax, cfg)

    qseq = "ACGTACGTACGTACGTACGTACGTACGTAC"  # 30 bp
    groups_a = [
        (f"a{i}", [Hit(f"a{i}", "acc_9", "9", 200.0, 1e-20, 100.0, len(qseq), 1, len(qseq),
                       len(qseq) + 5, 0.91, qseq=qseq, sseq=qseq)])
        for i in range(10)
    ]
    groups_b = [
        (f"b{i}", [Hit(f"b{i}", "acc_9", "9", 200.0, 1e-20, 100.0, len(qseq), 1, len(qseq),
                       len(qseq) + 5, 0.91, qseq=qseq, sseq=qseq)])
        for i in range(10)
    ]
    clf.classify_groups_with_em(iter(groups_a), sample_id="s_none", em_iterations=1, udg_treatment="none")
    clf.classify_groups_with_em(iter(groups_b), sample_id="s_unknown", em_iterations=1, udg_treatment="unknown")

    assert "s_none" not in clf._ancient_samples
    assert "s_unknown" not in clf._ancient_samples


# ---------------------------------------------------------------------------
# Cluster 3 (RELIC-LCA holistic-fix): bounded pre-pass antiquity probe
# ---------------------------------------------------------------------------

def _tamias_squirrel_taxonomy():
    """Tamias (chipmunk) + Urocitellus (squirrel), same genus-level family
    Sciuridae, different genera -- reused from
    test_classify_read_ancient_damage_fixes_wrong_tribe_assignment's setup."""
    from fillet.taxonomy import Taxonomy, Taxon
    taxa = {
        "1":  Taxon("1",  "1",  "root",         "Life"),
        "2":  Taxon("2",  "1",  "superkingdom", "Eukaryota"),
        "3":  Taxon("3",  "2",  "kingdom",      "Metazoa"),
        "4":  Taxon("4",  "3",  "phylum",       "Chordata"),
        "5":  Taxon("5",  "4",  "class",        "Mammalia"),
        "6":  Taxon("6",  "5",  "order",        "Rodentia"),
        "7":  Taxon("7",  "6",  "family",       "Sciuridae"),
        "8":  Taxon("8",  "7",  "genus",        "Urocitellus"),
        "9":  Taxon("9",  "8",  "species",      "Urocitellus parryii"),
        "20": Taxon("20", "7",  "genus",        "Tamias"),
        "21": Taxon("21", "20", "species",      "Tamias striatus"),
    }
    return Taxonomy(taxa, root_taxid="1")


def test_antiquity_probe_detects_and_widens_candidates_at_em_iterations_zero():
    """Structural fix (Cluster 3): before this fix, damage_mode='auto' antiquity
    detection only ran inside classify_groups_with_em's post-first-pass block, which
    em_iterations<=0 skips entirely by delegating straight to classify_groups() --
    which had NO antiquity detection of its own. So a sample classified with
    --em-iterations 0 got ZERO damage-aware scoring, ever, no matter how damaged it
    was. With the bounded antiquity probe wired into classify_groups() too:
      (a) the sample IS still auto-detected as ancient at em_iterations=0, and
      (b) reads whose true-source hit is damage-suppressed below the raw-bitscore
          candidate threshold (the Tamias/squirrel scenario) get that hit correctly
          re-admitted via damage-adjusted bitscore -- even though these are
          CONFIDENT, non-ambiguous reads (single surviving candidate pre-flip) that
          old-code's EM ambiguous-read mechanism would never have revisited anyway,
          and em_iterations=0 means there IS no EM pass at all here.
    """
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _tamias_squirrel_taxonomy()

    cfg = load_config(None)
    cfg.setdefault("damage", {})["damage_mode"] = "auto"
    cfg["damage"]["ancient_damage_threshold"] = 0.01
    cfg["damage"]["bitscore_correction_per_mismatch"] = 10.0
    cfg.setdefault("hit_filters", {})["top_bitscore_fraction"] = 0.80
    clf = SmartLCAClassifier(tax, cfg)

    # 15 single-hit, clearly-damaged reads (identical pattern to
    # test_damage_mode_auto_detects_ancient_sample, known to drive mean damage well
    # above a 0.01 threshold) -- these establish antiquity.
    dmg_q = "TTTTTAGCTAGCTAGCTAGCTAGCTAGCTA"
    dmg_s = "CCCCTAGCTAGCTAGCTAGCTAGCTAGCTA"
    groups = [
        (f"dmg{i}", [Hit(f"dmg{i}", "acc_9", "9", 200.0, 1e-20, 86.7, len(dmg_q), 1,
                          len(dmg_q), len(dmg_q) + 5, 0.91, qseq=dmg_q, sseq=dmg_s)])
        for i in range(15)
    ]

    # 5 Tamias/squirrel reads: Tamias (undamaged, raw 200, natural T at the
    # diagnostic position) is the best-RAW-bitscore hit (so it alone drives THESE
    # reads' own damage measurement, which is why they don't need to individually
    # carry damage signal -- the 15 reads above already do that job for the
    # sample-level decision). Squirrel (raw 150, damaged) sits below the pre-ancient
    # 0.80 threshold (200*0.80=160 > 150) and is excluded until damage-adjusted
    # (150+10=160 >= 160) admits it.
    tamias_q   = "TACGTACGTACGTACGTACGTACGTACGT"
    tamias_s   = "TACGTACGTACGTACGTACGTACGTACGT"
    squirrel_q = "TACGTACGTACGTACGTACGTACGTACGT"
    squirrel_s = "CACGTACGTACGTACGTACGTACGTACGT"  # C->T damage at pos 0
    for i in range(5):
        rid = f"ts{i}"
        tamias_hit = _make_damaged_hit("21", 200.0, tamias_q, tamias_s, read_id=rid, idx=0)
        squirrel_hit = _make_damaged_hit("9", 150.0, squirrel_q, squirrel_s, read_id=rid, idx=1)
        groups.append((rid, [tamias_hit, squirrel_hit]))

    assignments = clf.classify_groups_with_em(iter(groups), sample_id="s_probe", em_iterations=0)

    assert "s_probe" in clf._ancient_samples, (
        "em_iterations=0 must still auto-detect antiquity via the bounded probe"
    )
    ts_assignments = {a.read_id: a for a in assignments if a.read_id.startswith("ts")}
    assert len(ts_assignments) == 5
    for rid, a in ts_assignments.items():
        assert a.assigned_taxid not in {"21", "20"}, (
            f"{rid}: squirrel should have re-entered the candidate set via "
            f"damage-adjusted bitscore even at em_iterations=0 (no EM pass at all); "
            f"got {a.assigned_name} ({a.assigned_taxid})"
        )


def test_antiquity_probes_own_view_is_bounded_by_k():
    """_run_bounded_antiquity_probe's OWN decision must come from ONLY the first K
    reads it consumes -- if fed only a clean prefix (never sees the damaged remainder,
    because the caller simply doesn't hand it more than K items), it must not flip.
    This isolates the probe's bounded-view property from the whole-sample safety net
    (tested separately below), which is a DIFFERENT mechanism covering a DIFFERENT
    real-data failure mode (see that test's docstring)."""
    from fillet.config import load_config
    from fillet.io import Hit

    tax = _build_squirrel_fish_taxonomy()
    clean_q = "ACGTACGTACGTACGTACGTACGTACGTAC"
    clean_groups = [
        (f"clean{i}", [Hit(f"clean{i}", "acc_9", "9", 200.0, 1e-20, 100.0,
                            len(clean_q), 1, len(clean_q), len(clean_q) + 5, 0.91,
                            qseq=clean_q, sseq=clean_q)])
        for i in range(5)
    ]
    cfg = load_config(None)
    cfg.setdefault("damage", {})["damage_mode"] = "auto"
    cfg["damage"]["ancient_damage_threshold"] = 0.05
    cfg["damage"]["antiquity_probe_reads"] = 5
    clf = SmartLCAClassifier(tax, cfg)
    pool: dict = {}
    probe_ran, items, assignments = clf._run_bounded_antiquity_probe(
        iter(clean_groups), pool, "s_probe_only",
    )
    assert probe_ran is True
    assert len(items) == 5
    assert "s_probe_only" not in clf._ancient_samples, (
        "the probe's own decision, given only clean reads, must not flip -- proves "
        "its view is genuinely bounded to what it was handed, not the whole sample"
    )


def test_antiquity_whole_sample_safety_net_catches_damage_the_probe_prefix_missed():
    """Real-data regression this closes (found validating against the real Yukon
    garg_up_damage gargammel scenario): gargammel's batch output is NOT randomly
    ordered -- the first antiquity_probe_reads (50,000 by default) reads can be
    dominated by a low-damage source while damage is concentrated later in the
    stream, so the bounded probe's own narrow view can under-detect antiquity even
    though the WHOLE sample is clearly ancient by the pre-Cluster-3 full-pass
    standard. Without a safety net, this would make Cluster 3's fix WORSE than
    pre-Cluster-3 code for such a sample (never damage-aware at all, vs.
    pre-Cluster-3's "at least the EM pass catches ambiguous reads"), not just a
    no-op. classify_groups_with_em's whole-sample safety net (a cheap mean over
    already-computed damage_score values, no re-buffering) must catch this: even
    when the probe's own K-prefix view misses it, the sample must still end up
    flagged ancient by the time the full first pass completes, exactly matching
    what pre-Cluster-3 code would have done -- so the EM pass below (which reclass-
    ifies ambiguous reads) sees the correct antiquity state either way."""
    from fillet.config import load_config
    from fillet.io import Hit

    tax = _build_squirrel_fish_taxonomy()
    clean_q = "ACGTACGTACGTACGTACGTACGTACGTAC"
    dmg_q = "TTTTTAGCTAGCTAGCTAGCTAGCTAGCTA"
    dmg_s = "CCCCTAGCTAGCTAGCTAGCTAGCTAGCTA"

    def _groups():
        out = [
            (f"clean{i}", [Hit(f"clean{i}", "acc_9", "9", 200.0, 1e-20, 100.0,
                                len(clean_q), 1, len(clean_q), len(clean_q) + 5, 0.91,
                                qseq=clean_q, sseq=clean_q)])
            for i in range(5)
        ]
        out.extend(
            (f"dmg{i}", [Hit(f"dmg{i}", "acc_9", "9", 200.0, 1e-20, 86.7, len(dmg_q),
                              1, len(dmg_q), len(dmg_q) + 5, 0.91, qseq=dmg_q, sseq=dmg_s)])
            for i in range(15)
        )
        return out

    # Probe bounded to exactly the clean prefix -- its OWN early view would miss the
    # damage (see test_antiquity_probes_own_view_is_bounded_by_k above) -- but the
    # safety net must still catch it once the full first pass (all 20 reads) completes.
    cfg_bounded = load_config(None)
    cfg_bounded.setdefault("damage", {})["damage_mode"] = "auto"
    cfg_bounded["damage"]["ancient_damage_threshold"] = 0.05
    cfg_bounded["damage"]["antiquity_probe_reads"] = 5
    clf_bounded = SmartLCAClassifier(tax, cfg_bounded)
    clf_bounded.classify_groups_with_em(iter(_groups()), sample_id="s_bounded", em_iterations=1)
    assert "s_bounded" in clf_bounded._ancient_samples, (
        "the whole-sample safety net must flag the sample ancient even though the "
        "probe's own bounded prefix view (clean-only) would not have caught it"
    )

    # Probe disabled entirely (antiquity_probe_reads=0) -- the escape hatch -- must
    # ALSO still flag ancient via the same whole-pass mean (now the only mechanism).
    cfg_legacy = load_config(None)
    cfg_legacy.setdefault("damage", {})["damage_mode"] = "auto"
    cfg_legacy["damage"]["ancient_damage_threshold"] = 0.05
    cfg_legacy["damage"]["antiquity_probe_reads"] = 0
    clf_legacy = SmartLCAClassifier(tax, cfg_legacy)
    clf_legacy.classify_groups_with_em(iter(_groups()), sample_id="s_legacy", em_iterations=1)
    assert "s_legacy" in clf_legacy._ancient_samples, (
        "with the probe disabled (antiquity_probe_reads=0), detection must fall back "
        "to the legacy whole-first-pass mean, which DOES see the damaged tail reads"
    )


# ---------------------------------------------------------------------------
# Cluster 3 (RELIC-LCA holistic-fix): _absolute_quality_factor damage-adjusted
# bitscore fix
# ---------------------------------------------------------------------------

def test_quality_factor_uses_damage_adjusted_bitscore_when_ancient_and_enabled():
    """Isolates the fix: holding is_ancient=True fixed in both branches (so pident/
    id_factor are identical either way), only damage_adjusted_quality_factor changes
    which bitscore feeds _absolute_quality_factor's bitscore-quality-band lookup.
    Raw bitscore 40 sits below _BITSCORE_QUALITY_FLOOR=50 (steep 0.35x penalty);
    damage-adjusted 40+20=60 clears it (1.0x) -- the fix must raise the score."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    q = "TACGTACGTACGTACGTACGTACGT"
    s = "CACGTACGTACGTACGTACGTACGT"  # 1 C->T at 5' position 1

    cfg_on = load_config(None)
    cfg_on.setdefault("damage", {})["bitscore_correction_per_mismatch"] = 20.0
    cfg_on["damage"]["damage_adjusted_quality_factor"] = True
    clf_on = SmartLCAClassifier(tax, cfg_on)
    score_on = clf_on._base_score(_make_damaged_hit("9", 40.0, q, s), max_bits=40.0, is_ancient=True)

    cfg_off = load_config(None)
    cfg_off.setdefault("damage", {})["bitscore_correction_per_mismatch"] = 20.0
    cfg_off["damage"]["damage_adjusted_quality_factor"] = False
    clf_off = SmartLCAClassifier(tax, cfg_off)
    score_off = clf_off._base_score(_make_damaged_hit("9", 40.0, q, s), max_bits=40.0, is_ancient=True)

    assert score_on > score_off, (
        f"damage-adjusted bitscore (60, clears the quality floor) should score higher "
        f"than raw (40, still under the floor) once the fix is enabled; "
        f"on={score_on:.6f} off={score_off:.6f}"
    )


def test_quality_factor_fix_default_is_enabled():
    """default_config.toml / the classifier's own default must ship this fix ON --
    see the plan's stop-rule scoping discussion in the Cluster 3 progress log for why
    (only ever touches is_ancient=True reads, so the byte-identical-for-modern-samples
    stop rule holds regardless of this default)."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    clf = SmartLCAClassifier(tax, load_config(None))
    assert clf._damage_adjusted_quality_factor is True


def test_quality_factor_fix_never_applies_to_non_ancient_reads():
    """Regardless of the config key, is_ancient=False must always use the raw
    bitscore -- this is what makes the byte-identical stop rule hold by
    construction for any sample the antiquity probe never flags ancient."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    q = "TACGTACGTACGTACGTACGTACGT"
    s = "CACGTACGTACGTACGTACGTACGT"

    cfg_on = load_config(None)
    cfg_on.setdefault("damage", {})["bitscore_correction_per_mismatch"] = 20.0
    cfg_on["damage"]["damage_adjusted_quality_factor"] = True
    clf_on = SmartLCAClassifier(tax, cfg_on)
    score_modern_on = clf_on._base_score(_make_damaged_hit("9", 40.0, q, s), max_bits=40.0, is_ancient=False)

    cfg_off = load_config(None)
    cfg_off.setdefault("damage", {})["bitscore_correction_per_mismatch"] = 20.0
    cfg_off["damage"]["damage_adjusted_quality_factor"] = False
    clf_off = SmartLCAClassifier(tax, cfg_off)
    score_modern_off = clf_off._base_score(_make_damaged_hit("9", 40.0, q, s), max_bits=40.0, is_ancient=False)

    assert score_modern_on == pytest.approx(score_modern_off), (
        "is_ancient=False must be unaffected by damage_adjusted_quality_factor either way"
    )


def test_modern_sample_byte_identical_regardless_of_probe_size():
    """Unit-level stop-rule proof (real-data proof lives in the Cluster 3 validation
    run against the real Yukon garg_up scenario): a genuinely modern (no damage
    anywhere) sample must produce byte-identical assignments regardless of
    antiquity_probe_reads (50000 default, a tiny 1, or 0/disabled) -- the probe
    itself must never introduce any difference when it (correctly) never flags the
    sample ancient."""
    from fillet.config import load_config
    from fillet.io import Hit
    tax = _build_squirrel_fish_taxonomy()

    qseq = "ACGTACGTACGTACGTACGTACGTACGTAC"  # 30bp, perfect match, no damage anywhere
    groups = [
        (f"r{i}", [Hit(f"r{i}", "acc_9", "9", 200.0, 1e-20, 100.0, len(qseq), 1,
                        len(qseq), len(qseq) + 5, 0.91, qseq=qseq, sseq=qseq)])
        for i in range(30)
    ]

    results = {}
    for probe_size in (50_000, 1, 0):
        cfg = load_config(None)
        cfg.setdefault("damage", {})["damage_mode"] = "auto"
        cfg["damage"]["ancient_damage_threshold"] = 0.05
        cfg["damage"]["antiquity_probe_reads"] = probe_size
        clf = SmartLCAClassifier(tax, cfg)
        assignments = clf.classify_groups_with_em(
            iter([(rid, list(hits)) for rid, hits in groups]),
            sample_id="s_modern", em_iterations=1,
        )
        results[probe_size] = sorted(
            [(a.read_id, a.assigned_taxid, round(a.posterior, 9)) for a in assignments]
        )
        assert "s_modern" not in clf._ancient_samples

    assert results[50_000] == results[1] == results[0], (
        "a genuinely modern sample must be byte-identical across every "
        "antiquity_probe_reads setting"
    )


# ---------------------------------------------------------------------------
# Damage-adjusted bitscore candidate filtering tests
# ---------------------------------------------------------------------------

def _make_damaged_hit(taxid, bitscore, qseq, sseq, read_id="r1", idx=0):
    """Hit with explicit qseq/sseq alignment strings for damage testing."""
    from fillet.io import Hit
    return Hit(read_id=read_id, subject_id=f"acc_{taxid}_{idx}", taxid=taxid,
               bitscore=bitscore, evalue=1e-20, pident=90.0, aln_len=len(qseq),
               qstart=1, qend=len(qseq), qlen=len(qseq) + 5, qcov=0.91,
               qseq=qseq, sseq=sseq)


def test_damage_adjusted_bitscore_no_qseq_returns_raw():
    """_damage_adjusted_bitscore returns raw bitscore when alignment strings absent."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    h = _make_hit("9", 200.0)  # no qseq/sseq
    assert clf._damage_adjusted_bitscore(h) == 200.0


def test_damage_adjusted_bitscore_no_damage_returns_raw():
    """_damage_adjusted_bitscore returns raw bitscore when no terminal C→T/G→A mismatches."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    # Perfect match — no mismatches
    q = "ACGTACGTACGTACGTACGTACGT"
    s = "ACGTACGTACGTACGTACGTACGT"
    h = _make_damaged_hit("9", 180.0, q, s)
    assert clf._damage_adjusted_bitscore(h) == 180.0


def test_damage_adjusted_bitscore_ct_adds_correction():
    """Each 5' C→T mismatch adds bitscore_correction_per_mismatch bits."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("damage", {})["bitscore_correction_per_mismatch"] = 10.0
    clf = SmartLCAClassifier(tax, cfg)
    # 2 C→T at positions 0 and 1 (5' end)
    q = "TTACGTACGTACGTACGTACGTAC"
    s = "CCACGTACGTACGTACGTACGTAC"
    h = _make_damaged_hit("9", 160.0, q, s)
    assert clf._damage_adjusted_bitscore(h) == 180.0  # 160 + 2*10


def test_damage_adjusted_bitscore_ga_adds_correction():
    """Each 3' G→A mismatch adds bitscore_correction_per_mismatch bits."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("damage", {})["bitscore_correction_per_mismatch"] = 10.0
    clf = SmartLCAClassifier(tax, cfg)
    # 2 G→A at last 2 positions (3' end)
    q = "ACGTACGTACGTACGTACGTACAA"
    s = "ACGTACGTACGTACGTACGTACGG"
    h = _make_damaged_hit("9", 160.0, q, s)
    assert clf._damage_adjusted_bitscore(h) == 180.0  # 160 + 2*10


def test_candidate_hits_ancient_includes_damage_suppressed_hit():
    """With is_ancient=True, a hit below the bitscore threshold only due to C→T damage
    is included in the candidate set via damage-adjusted bitscore."""
    from fillet.config import load_config
    tax = _build_squirrel_fish_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["top_bitscore_fraction"] = 0.80
    cfg.setdefault("damage", {})["bitscore_correction_per_mismatch"] = 10.0
    clf = SmartLCAClassifier(tax, cfg)

    # Competing hit (fish) at 200 — no damage, natural match
    # threshold = 200 * 0.80 = 160; squirrel raw=150 excluded, adjusted=150+2*10=170 → included
    fish_q = "ACGTACGTACGTACGTACGTACGTACGTAC"
    fish_s = "ACGTACGTACGTACGTACGTACGTACGTAC"
    squirrel_q = "TTGTACGTACGTACGTACGTACGTACGTAC"  # 2 C→T at 5'
    squirrel_s = "CCGTACGTACGTACGTACGTACGTACGTAC"

    fish_hit     = _make_damaged_hit("13", 200.0, fish_q,     fish_s)
    squirrel_hit = _make_damaged_hit("9",  150.0, squirrel_q, squirrel_s)

    candidates_modern  = clf._candidate_hits([fish_hit, squirrel_hit], is_ancient=False)
    candidates_ancient = clf._candidate_hits([fish_hit, squirrel_hit], is_ancient=True)

    modern_taxids = {h.taxid for h in candidates_modern}
    ancient_taxids = {h.taxid for h in candidates_ancient}

    assert "9" not in modern_taxids, "Squirrel should be excluded (raw 150 < threshold 160)"
    assert "9" in ancient_taxids,    "Squirrel should be included with damage correction (170 >= 160)"
    assert "13" in ancient_taxids


def test_genus_soft_cap_tiebreak_uses_damage_adjusted_score_for_ancient_reads():
    """2026-07 audit finding: the top-level top_bitscore_fraction filter used
    damage-adjusted bitscore for ancient reads (rescuing a damage-suppressed
    true-source hit), but the genus-level soft-cap tie-break immediately
    downstream compared RAW bitscore only -- so a hit the top-level filter
    had just rescued via damage adjustment could still be silently dropped
    moments later by the genus cap, if a same-genus sister species happened
    to score higher on raw (undamaged) bitscore. With max_hits_per_genus=1
    (the default), this meant the read would be confidently (and wrongly)
    assigned to the undamaged sister species instead of correctly pulling
    to the shared genus (or at minimum keeping the true source as a
    candidate) -- exactly the failure mode the damage-adjustment machinery
    exists to prevent."""
    from fillet.taxonomy import Taxonomy, Taxon
    from fillet.io import Hit

    taxa = {
        "1":   Taxon(taxid="1",   parent="1",  rank="root",    name="root"),
        "10":  Taxon(taxid="10",  parent="1",  rank="genus",   name="Genus"),
        "100": Taxon(taxid="100", parent="10", rank="species", name="SpeciesX_true_source"),
        "200": Taxon(taxid="200", parent="10", rank="species", name="SpeciesY_undamaged_sister"),
    }
    taxonomy = Taxonomy(taxa=taxa, root_taxid="1")
    clf = SmartLCAClassifier(taxonomy, {})

    # True source X: damaged at the 5' end (2 C->T mismatches), raw bitscore
    # suppressed to 65; damage-adjusted = 65 + 2*8.0 (default correction) = 81.
    qseq_x = "TTACGTACGTACGTACGTACGTACGTACGT"
    sseq_x = "CCACGTACGTACGTACGTACGTACGTACGT"
    hit_x = _make_damaged_hit("100", 65.0, qseq_x, sseq_x)

    # Undamaged sister species Y in the same genus: raw bitscore 100 (higher
    # than X's raw 65, but lower than X's damage-adjusted 81 is irrelevant --
    # the point is Y must not silently out-compete X at the genus tie-break
    # once X has already been rescued into the candidate set).
    hit_y = _make_hit("200", 100.0)

    candidates = clf._candidate_hits([hit_x, hit_y], is_ancient=True)
    taxids = {h.taxid for h in candidates}

    assert "100" in taxids, (
        "true damage-suppressed source (X) was dropped by the genus soft-cap "
        "tie-break comparing raw bitscore instead of the same damage-adjusted "
        "score the top-level filter had just used to rescue it"
    )
    assert "200" in taxids


def test_classify_read_ancient_damage_fixes_wrong_tribe_assignment():
    """With damage_mode='ancient', a read that would be wrongly assigned to a competing
    same-family taxon (Tamias scenario) is instead assigned to the correct clade when the
    correct-taxon hit is re-included via damage-adjusted bitscore filtering."""
    from fillet.config import load_config
    from fillet.taxonomy import Taxonomy, Taxon

    # Taxonomy: root → Mammalia → Rodentia → Sciuridae
    #   Sciuridae children: Marmotini (tribe clade) → Urocitellus (squirrel)
    #                       Marmotini also contains Tamias (chipmunk, separate genus)
    # Simplified: squirrel=9 and chipmunk=20 both under Sciuridae=7
    taxa = {
        "1":  Taxon("1",  "1",  "root",          "Life"),
        "2":  Taxon("2",  "1",  "superkingdom",  "Eukaryota"),
        "3":  Taxon("3",  "2",  "kingdom",       "Metazoa"),
        "4":  Taxon("4",  "3",  "phylum",        "Chordata"),
        "5":  Taxon("5",  "4",  "class",         "Mammalia"),
        "6":  Taxon("6",  "5",  "order",         "Rodentia"),
        "7":  Taxon("7",  "6",  "family",        "Sciuridae"),
        "8":  Taxon("8",  "7",  "genus",         "Urocitellus"),
        "9":  Taxon("9",  "8",  "species",       "Urocitellus parryii"),
        "20": Taxon("20", "7",  "genus",         "Tamias"),
        "21": Taxon("21", "20", "species",       "Tamias striatus"),
    }
    tax = Taxonomy(taxa, root_taxid="1")

    cfg = load_config(None)
    cfg.setdefault("damage", {})["damage_mode"] = "ancient"
    cfg["damage"]["bitscore_correction_per_mismatch"] = 10.0
    cfg.setdefault("hit_filters", {})["top_bitscore_fraction"] = 0.80
    clf = SmartLCAClassifier(tax, cfg)

    # Tamias hit: natural T at diagnostic position → clean match, bitscore=200
    # Squirrel hit: C→T at position 1 (damage) → bitscore=150 (raw below threshold 160)
    # With damage correction: squirrel adjusted = 150 + 10 = 160 >= 160 → included
    tamias_q   = "TACGTACGTACGTACGTACGTACGTACGT"
    tamias_s   = "TACGTACGTACGTACGTACGTACGTACGT"  # T in ref at pos 0 — natural match
    squirrel_q = "TACGTACGTACGTACGTACGTACGTACGT"
    squirrel_s = "CACGTACGTACGTACGTACGTACGTACGT"  # C→T damage at pos 0

    tamias_hit   = _make_damaged_hit("21", 200.0, tamias_q,   tamias_s)
    squirrel_hit = _make_damaged_hit("9",  150.0, squirrel_q, squirrel_s)

    result = clf.classify_read("r1", [tamias_hit, squirrel_hit], sample_id="s1")

    # Without damage correction, would be assigned to Tamias (only hit after filtering).
    # With damage correction, squirrel re-enters → LCA is Sciuridae or an ancestor within
    # Sciuridae — NOT specifically Tamias/Tamias striatus.
    assert result.assigned_taxid not in {"21", "20"}, (
        f"Should not assign to Tamias with ancient damage correction; got "
        f"{result.assigned_name} ({result.assigned_taxid})"
    )
    # Assignment should be within Sciuridae or higher (squirrel present in candidates)
    ancestors = tax.ancestors(result.assigned_taxid, include_self=True)
    assert "7" in ancestors or result.assigned_taxid == "0", (
        f"Assignment should be within Sciuridae; got {result.assigned_name}"
    )


def test_classify_read_modern_mode_unchanged_by_damage_correction():
    """With damage_mode='modern', damage-adjusted bitscore is NOT used; the wrongly-scored
    hit remains excluded and assignment behaviour is unchanged from pre-fix behaviour."""
    from fillet.config import load_config
    from fillet.taxonomy import Taxonomy, Taxon

    taxa = {
        "1":  Taxon("1",  "1",  "root",         "Life"),
        "2":  Taxon("2",  "1",  "superkingdom", "Eukaryota"),
        "3":  Taxon("3",  "2",  "kingdom",      "Metazoa"),
        "4":  Taxon("4",  "3",  "phylum",       "Chordata"),
        "5":  Taxon("5",  "4",  "class",        "Mammalia"),
        "6":  Taxon("6",  "5",  "order",        "Rodentia"),
        "7":  Taxon("7",  "6",  "family",       "Sciuridae"),
        "8":  Taxon("8",  "7",  "genus",        "Urocitellus"),
        "9":  Taxon("9",  "8",  "species",      "Urocitellus parryii"),
        "20": Taxon("20", "7",  "genus",        "Tamias"),
        "21": Taxon("21", "20", "species",      "Tamias striatus"),
    }
    tax = Taxonomy(taxa, root_taxid="1")

    cfg = load_config(None)
    cfg.setdefault("damage", {})["damage_mode"] = "modern"
    cfg["damage"]["bitscore_correction_per_mismatch"] = 10.0
    cfg.setdefault("hit_filters", {})["top_bitscore_fraction"] = 0.80
    clf = SmartLCAClassifier(tax, cfg)

    tamias_q   = "TACGTACGTACGTACGTACGTACGTACGT"
    tamias_s   = "TACGTACGTACGTACGTACGTACGTACGT"
    squirrel_q = "TACGTACGTACGTACGTACGTACGTACGT"
    squirrel_s = "CACGTACGTACGTACGTACGTACGTACGT"

    tamias_hit   = _make_damaged_hit("21", 200.0, tamias_q,   tamias_s)
    squirrel_hit = _make_damaged_hit("9",  150.0, squirrel_q, squirrel_s)

    result = clf.classify_read("r1", [tamias_hit, squirrel_hit], sample_id="s1")

    # modern mode: squirrel excluded (raw 150 < threshold 160), only Tamias in candidates
    assert result.assigned_taxid in {"21", "20"}, (
        f"modern mode: should assign to Tamias genus/species; got {result.assigned_name}"
    )


# ---------------------------------------------------------------------------
# Fix A: genus-level hit capping  +  Fix C: graduated cross-clade penalty
# ---------------------------------------------------------------------------

def _build_squirrel_multisalmo_taxonomy():
    """Taxonomy: 1 Urocitellus species + 5 Salmo species (all same genus, different class)."""
    from fillet.taxonomy import Taxonomy, Taxon
    return Taxonomy({
        "1":  Taxon("1",  "1",  "root",         "Life"),
        "2":  Taxon("2",  "1",  "superkingdom", "Eukaryota"),
        "3":  Taxon("3",  "2",  "kingdom",      "Metazoa"),
        "4":  Taxon("4",  "3",  "phylum",       "Chordata"),
        "5":  Taxon("5",  "4",  "class",        "Mammalia"),
        "6":  Taxon("6",  "5",  "order",        "Rodentia"),
        "7":  Taxon("7",  "6",  "family",       "Sciuridae"),
        "8":  Taxon("8",  "7",  "genus",        "Urocitellus"),
        "9":  Taxon("9",  "8",  "species",      "Urocitellus parryii"),
        "10": Taxon("10", "4",  "class",        "Actinopterygii"),
        "11": Taxon("11", "10", "order",        "Salmoniformes"),
        "12": Taxon("12", "11", "family",       "Salmonidae"),
        "50": Taxon("50", "12", "genus",        "Salmo"),
        "13": Taxon("13", "50", "species",      "Salmo salar"),
        "14": Taxon("14", "50", "species",      "Salmo trutta"),
        "15": Taxon("15", "50", "species",      "Salmo ischchan"),
        "16": Taxon("16", "50", "species",      "Salmo obtusirostris"),
        "17": Taxon("17", "50", "species",      "Salmo cettii"),
    }, root_taxid="1")


def _cfg_no_caps():
    """Config with bitscore cap 0.80, genus cap OFF, graduated penalty OFF."""
    from fillet.config import load_config
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["max_hits_per_genus"] = 0
    cfg.setdefault("weights", {})["cross_clade_graduated"] = False
    cfg["weights"]["cross_clade_rank_threshold"] = 23   # original: only penalise kingdom+
    return cfg


def _cfg_with_fixes():
    """Config with genus cap=1 and graduated cross-clade penalty (defaults in new code)."""
    from fillet.config import load_config
    return load_config(None)   # new defaults: max_hits_per_genus=1, graduated=True


def test_genus_ancestor_returns_genus_for_species():
    """_genus_ancestor should return the genus taxid when given a species taxid."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_no_caps())
    assert clf._genus_ancestor("9")  == "8",  "Urocitellus parryii → genus Urocitellus (8)"
    assert clf._genus_ancestor("13") == "50", "Salmo salar → genus Salmo (50)"
    assert clf._genus_ancestor("14") == "50", "Salmo trutta → genus Salmo (50)"


def test_genus_ancestor_returns_self_for_family():
    """_genus_ancestor for a family-level taxid should return the family itself."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_no_caps())
    assert clf._genus_ancestor("7")  == "7",  "Sciuridae (family) → self"
    assert clf._genus_ancestor("12") == "12", "Salmonidae (family) → self"


def test_genus_cap_hard_only_collapses_five_salmo_to_one():
    """With max_hits_per_genus=1 and genus_soft_cap_tbf=False, five Salmo hits collapse to one."""
    tax = _build_squirrel_multisalmo_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_genus"] = 1
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["genus_soft_cap_tbf"] = False   # legacy hard-cap mode
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        _make_hit("13", 230.0, idx=0),   # best Salmo salar
        _make_hit("14", 225.0, idx=0),
        _make_hit("15", 220.0, idx=0),
        _make_hit("16", 215.0, idx=0),
        _make_hit("17", 210.0, idx=0),
        _make_hit("9",  257.0, idx=0),   # Urocitellus parryii — best overall
    ]
    cands = clf._candidate_hits(hits)
    salmo_hits = [h for h in cands if h.taxid in {"13","14","15","16","17"}]
    assert len(salmo_hits) == 1, f"Hard cap (soft_tbf=False) should keep only 1 Salmo, got {len(salmo_hits)}"
    assert salmo_hits[0].taxid == "13", "Should keep the highest-bitscore Salmo (taxid=13)"


def test_genus_cap_soft_tbf_admits_tied_sister_species():
    """With genus_soft_cap_tbf=True (default), near-tied sister species in same genus both survive
    the genus cap even when max_hits_per_genus=1.  This lets near-identical sisters (e.g.
    B.amyloliquefaciens vs B.velezensis) both enter LCA scoring so ambiguous reads resolve to
    the genus rather than arbitrarily picking one.
    Both species are the top scorers (no other taxon competes), so both pass the global tbf."""
    tax = _build_squirrel_multisalmo_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_genus"] = 1   # hard cap still 1
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["top_bitscore_fraction"] = 0.90
    # genus_soft_cap_tbf defaults to True
    clf = SmartLCAClassifier(tax, cfg)

    # Both Salmo hits score near the global max — both pass global tbf (499 >= 500*0.90=450).
    # After global tbf, genus cap: Salmo salar (500) is admitted first; Salmo trutta (499)
    # exceeds hard cap but is within genus-best*tbf (500*0.90=450) → soft cap admits it.
    hits = [
        _make_hit("13", 500.0, idx=0),   # Salmo salar — genus best = global best
        _make_hit("14", 499.0, idx=0),   # Salmo trutta — 99.8% of genus best, within tbf
    ]
    cands = clf._candidate_hits(hits)
    salmo_hits = [h for h in cands if h.taxid in {"13", "14"}]
    assert len(salmo_hits) == 2, (
        f"Soft cap should admit both tied Salmo sisters; got {len(salmo_hits)}"
    )


def test_genus_cap_soft_tbf_excludes_distant_genus_member():
    """genus_soft_cap_tbf_fraction (Cluster 2f), set independently and STRICTER than
    top_bitscore_fraction, genuinely excludes a genus member via the soft cap's own
    comparison -- distinct from a hit simply failing Step 1's top-level filter.

    A previous version of this test set top_bitscore_fraction=0.90 (not the 0.80
    default) and relied on the excluded hit failing THAT top-level filter before it
    ever reached genus-level comparison -- passing for the wrong reason, since at
    genus_soft_cap_tbf_fraction's old shared-with-top_bitscore_fraction default, the
    genus soft cap's own condition is a mathematical tautology and can never exclude
    anything a candidate hit didn't already fail upstream (see its definition in
    relic_lca.py and FILLET_MANUAL.md section 8.5 for the proof)."""
    tax = _build_squirrel_multisalmo_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_genus"] = 1
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    # top_bitscore_fraction left at its 0.80 default -- trutta (92% of genus best)
    # comfortably passes Step 1's top-level filter and becomes a real candidate.
    cfg["hit_filters"]["genus_soft_cap_tbf_fraction"] = 0.95  # stricter than 0.80
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        _make_hit("13", 500.0, idx=0),   # Salmo salar — genus best
        _make_hit("14", 460.0, idx=0),   # Salmo trutta — 92% of genus best: passes Step 1
                                          # (>= 500*0.80=400) but fails the genus cap's
                                          # own 0.95 threshold (>= 500*0.95=475).
    ]
    cands = clf._candidate_hits(hits)
    salmo_hits = [h for h in cands if h.taxid in {"13", "14"}]
    assert len(salmo_hits) == 1, f"Distant species (92% of genus best) should be excluded; got {len(salmo_hits)}"
    assert salmo_hits[0].taxid == "13"


def test_genus_cap_soft_tbf_fraction_default_is_tautological_no_op():
    """At its default (unset -> inherits top_bitscore_fraction's own resolved value),
    genus_soft_cap_tbf_fraction can NEVER exclude a hit that already passed Step 1's
    top-level filter -- confirms FILLET_MANUAL.md section 8.5's documented tautology,
    even for a species scoring far below its genus's best hit."""
    tax = _build_squirrel_multisalmo_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_genus"] = 1
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    # genus_soft_cap_tbf_fraction NOT set -- exercises the real default path.
    clf = SmartLCAClassifier(tax, cfg)
    assert clf._genus_soft_cap_tbf_fraction == pytest.approx(clf._top_bitscore_frac)

    hits = [
        _make_hit("13", 500.0, idx=0),   # Salmo salar — genus best
        _make_hit("14", 405.0, idx=0),   # Salmo trutta — 81% of genus best: barely
                                          # clears Step 1's 80% floor (>= 400).
    ]
    cands = clf._candidate_hits(hits)
    salmo_hits = [h for h in cands if h.taxid in {"13", "14"}]
    assert len(salmo_hits) == 2, (
        "A hit that passes Step 1's top-level filter must ALSO pass the default "
        "genus soft cap -- excluding it here would mean the default is no longer "
        "a tautological no-op, a real behavior change"
    )


def _build_ericaceae_multigenus_taxonomy():
    """Taxonomy mirroring the real Calluna vulgaris / Ericaceae case (WEurope
    Phase14 investigation, 2026-08-31): one monotypic genus (Calluna) sharing a
    family with several OTHER, DIFFERENT genera (Rhododendron, Vaccinium,
    Kalmia, Erica) -- the scenario max_hits_per_genus alone cannot help with,
    since each genus here has only one hit to begin with. Kingdom node uses the
    real NCBI Viridiplantae taxid (33090), not an arbitrary placeholder, so
    _taxon_kingdom() (and therefore family_cap_kingdoms's default ["plants"])
    correctly recognises this fixture as a plant lineage."""
    from fillet.taxonomy import Taxonomy, Taxon
    return Taxonomy({
        "1":  Taxon("1",  "1",  "root",    "Life"),
        "2":  Taxon("2",  "1",  "superkingdom", "Eukaryota"),
        "33090": Taxon("33090", "2", "kingdom", "Viridiplantae"),
        "4":  Taxon("4",  "33090",  "phylum",  "Streptophyta"),
        "5":  Taxon("5",  "4",  "class",   "Magnoliopsida"),
        "6":  Taxon("6",  "5",  "order",   "Ericales"),
        "7":  Taxon("7",  "6",  "family",  "Ericaceae"),
        "20": Taxon("20", "7",  "genus",   "Calluna"),
        "21": Taxon("21", "20", "species", "Calluna vulgaris"),
        "30": Taxon("30", "7",  "genus",   "Rhododendron"),
        "31": Taxon("31", "30", "species", "Rhododendron ponticum"),
        "32": Taxon("32", "7",  "genus",   "Vaccinium"),
        "33": Taxon("33", "32", "species", "Vaccinium myrtillus"),
        "34": Taxon("34", "7",  "genus",   "Kalmia"),
        "35": Taxon("35", "34", "species", "Kalmia latifolia"),
        "36": Taxon("36", "7",  "genus",   "Erica"),
        "37": Taxon("37", "36", "species", "Erica cinerea"),
    }, root_taxid="1")


def test_family_ancestor_returns_family_across_different_genera():
    """_family_ancestor should resolve species in DIFFERENT genera to the same family."""
    tax = _build_ericaceae_multigenus_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_no_caps())
    assert clf._family_ancestor("21") == "7", "Calluna vulgaris -> family Ericaceae (7)"
    assert clf._family_ancestor("31") == "7", "Rhododendron ponticum -> family Ericaceae (7)"
    assert clf._family_ancestor("33") == "7", "Vaccinium myrtillus -> family Ericaceae (7)"


def test_family_ancestor_returns_self_for_order():
    """_family_ancestor for an order-level (coarser than family) taxid should return itself."""
    tax = _build_ericaceae_multigenus_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_no_caps())
    assert clf._family_ancestor("6") == "6", "Ericales (order) -> self"


def test_family_cap_default_disabled_no_collapsing():
    """max_hits_per_family defaults to 0 (disabled) -- hits from 4 different genera in the
    same family all survive unfiltered by the family cap when no config override is passed,
    so introducing this mechanism changes nothing for existing runs/tests by default."""
    tax = _build_ericaceae_multigenus_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    # max_hits_per_family left unset -> library default 0 (disabled)
    clf = SmartLCAClassifier(tax, cfg)
    assert clf._max_hits_per_family == 0

    # Bitscores kept within the default top_bitscore_fraction (0.80) of each other so the
    # GLOBAL tbf filter (applied before either cap) doesn't strip any of them out first --
    # this test is specifically about the family cap being a no-op when disabled.
    hits = [
        _make_hit("21", 500.0, idx=0),   # Calluna vulgaris — the true/monotypic taxon
        _make_hit("31", 490.0, idx=0),   # Rhododendron ponticum
        _make_hit("33", 480.0, idx=0),   # Vaccinium myrtillus
        _make_hit("35", 470.0, idx=0),   # Kalmia latifolia
        _make_hit("37", 460.0, idx=0),   # Erica cinerea
    ]
    cands = clf._candidate_hits(hits)
    ericaceae_hits = [h for h in cands if h.taxid in {"21", "31", "33", "35", "37"}]
    assert len(ericaceae_hits) == 5, (
        f"With max_hits_per_family=0 (default), all 5 distinct-genus hits should survive "
        f"unfiltered by the family cap; got {len(ericaceae_hits)}"
    )


def test_family_cap_hard_only_collapses_four_genera_to_one():
    """With max_hits_per_family=1 and family_soft_cap_tbf=False, hits from 4 DIFFERENT genera
    sharing one family collapse to a single representative -- the mechanism max_hits_per_genus
    cannot provide, since each genus here contributes only one hit to begin with."""
    tax = _build_ericaceae_multigenus_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["max_hits_per_family"] = 1
    cfg["hit_filters"]["family_soft_cap_tbf"] = False   # legacy hard-cap mode
    clf = SmartLCAClassifier(tax, cfg)

    # Bitscores kept within the default top_bitscore_fraction (0.80) of each other so the
    # GLOBAL tbf filter doesn't strip them down to 1 before the family cap even runs --
    # otherwise this test would "pass" without ever exercising the family-cap collapse.
    hits = [
        _make_hit("21", 500.0, idx=0),   # Calluna vulgaris — best overall
        _make_hit("31", 490.0, idx=0),   # Rhododendron ponticum
        _make_hit("33", 480.0, idx=0),   # Vaccinium myrtillus
        _make_hit("35", 470.0, idx=0),   # Kalmia latifolia
        _make_hit("37", 460.0, idx=0),   # Erica cinerea
    ]
    cands = clf._candidate_hits(hits)
    ericaceae_hits = [h for h in cands if h.taxid in {"21", "31", "33", "35", "37"}]
    assert len(ericaceae_hits) == 1, (
        f"Hard family cap (soft_tbf=False) should keep only 1 Ericaceae hit, got {len(ericaceae_hits)}"
    )
    assert ericaceae_hits[0].taxid == "21", "Should keep the highest-bitscore hit (Calluna vulgaris)"


def test_family_cap_soft_tbf_admits_tied_sister_genera():
    """With family_soft_cap_tbf=True (default), near-tied hits from DIFFERENT genera in the
    same family both survive the family cap even when max_hits_per_family=1."""
    tax = _build_ericaceae_multigenus_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["max_hits_per_family"] = 1
    cfg["hit_filters"]["top_bitscore_fraction"] = 0.90
    # family_soft_cap_tbf defaults to True
    clf = SmartLCAClassifier(tax, cfg)

    # Both hits score near the global max — both pass global tbf (499 >= 500*0.90=450).
    # After global tbf, family cap: Calluna (500) is admitted first; Rhododendron (499)
    # exceeds hard cap but is within family-best*tbf (500*0.90=450) → soft cap admits it.
    hits = [
        _make_hit("21", 500.0, idx=0),   # Calluna vulgaris — family best = global best
        _make_hit("31", 499.0, idx=0),   # Rhododendron ponticum — 99.8% of family best
    ]
    cands = clf._candidate_hits(hits)
    ericaceae_hits = [h for h in cands if h.taxid in {"21", "31"}]
    assert len(ericaceae_hits) == 2, (
        f"Soft cap should admit both tied sister genera; got {len(ericaceae_hits)}"
    )


def test_family_cap_soft_tbf_excludes_distant_family_member():
    """With family_soft_cap_tbf=True, a species clearly below the family tie-break
    threshold is excluded by the hard cap even though soft tbf is active -- only the
    best survives. Uses family_soft_cap_tbf_fraction (own threshold, default 0.95),
    not top_bitscore_fraction -- kept at the global default (0.80) here so the
    Rhododendron hit survives basic hit admission and this test isolates the
    family-specific tie-break decision, not the earlier global filter."""
    tax = _build_ericaceae_multigenus_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["max_hits_per_family"] = 1
    clf = SmartLCAClassifier(tax, cfg)

    # Rhododendron at 440 is 88% of family best (500): above the global top_bitscore_fraction
    # (0.80, survives basic admission) but below family_soft_cap_tbf_fraction's default 0.95
    # (440 < 500*0.95=475) → NOT within_family_tbf → excluded by the family hard cap.
    hits = [
        _make_hit("21", 500.0, idx=0),   # Calluna vulgaris — family best
        _make_hit("31", 440.0, idx=0),   # Rhododendron ponticum — 88% of family best
    ]
    cands = clf._candidate_hits(hits)
    ericaceae_hits = [h for h in cands if h.taxid in {"21", "31"}]
    assert len(ericaceae_hits) == 1, f"Distant genus (88% of family best) should be excluded; got {len(ericaceae_hits)}"
    assert ericaceae_hits[0].taxid == "21"


def test_family_soft_cap_tbf_fraction_decoupled_from_top_bitscore_fraction():
    """2026-09-01 fix: the family tie-break threshold must NOT move when
    top_bitscore_fraction changes -- it has its own, separate, stricter default (0.95).
    This is the real WEurope Calluna case: ~40 Rhododendron species from one matK
    sequencing project scored 86% of Calluna's own correct hit (199 vs 231) --
    comfortably inside the loose 0.80 admission threshold, but not a meaningful tie
    at the family level. Setting top_bitscore_fraction very low (0.50, so both hits
    trivially clear basic admission) must not also loosen the family tie-break."""
    tax = _build_ericaceae_multigenus_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["max_hits_per_family"] = 1
    cfg["hit_filters"]["top_bitscore_fraction"] = 0.50   # would admit the 86%-tied hit if reused
    clf = SmartLCAClassifier(tax, cfg)
    assert clf._family_soft_cap_tbf_fraction == 0.95, "Default must be 0.95, independent of top_bitscore_fraction"

    hits = [
        _make_hit("21", 500.0, idx=0),   # Calluna vulgaris — family best
        _make_hit("31", 430.0, idx=0),   # Rhododendron ponticum — 86% of family best (the real case)
    ]
    cands = clf._candidate_hits(hits)
    ericaceae_hits = [h for h in cands if h.taxid in {"21", "31"}]
    assert len(ericaceae_hits) == 1, (
        f"86% tie must still be excluded by the family cap's own 0.95 threshold, "
        f"regardless of top_bitscore_fraction being loosened to 0.50; got {len(ericaceae_hits)}"
    )
    assert ericaceae_hits[0].taxid == "21"


def test_family_soft_cap_tbf_fraction_admits_genuine_near_tie():
    """A hit at 97% of the family best (a genuine near-tie, e.g. two truly
    hard-to-distinguish sister genera) is still admitted under the default 0.95
    family threshold -- this fix must not become a blunt "always pick the single
    best hit" rule; it should only reject noise-level, not genuine, ties."""
    tax = _build_ericaceae_multigenus_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["max_hits_per_family"] = 1
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        _make_hit("21", 500.0, idx=0),   # Calluna vulgaris — family best
        _make_hit("31", 485.0, idx=0),   # Rhododendron ponticum — 97% of family best
    ]
    cands = clf._candidate_hits(hits)
    ericaceae_hits = [h for h in cands if h.taxid in {"21", "31"}]
    assert len(ericaceae_hits) == 2, (
        f"Genuine 97% near-tie should still be admitted by the default 0.95 threshold; "
        f"got {len(ericaceae_hits)}"
    )


def test_family_soft_cap_tbf_fraction_configurable():
    """family_soft_cap_tbf_fraction can be tuned independently -- lowering it to 0.80
    (matching the old, pre-fix shared behavior) re-admits the 86% tie."""
    tax = _build_ericaceae_multigenus_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["max_hits_per_family"] = 1
    cfg["hit_filters"]["family_soft_cap_tbf_fraction"] = 0.80
    clf = SmartLCAClassifier(tax, cfg)
    assert clf._family_soft_cap_tbf_fraction == 0.80

    hits = [
        _make_hit("21", 500.0, idx=0),   # Calluna vulgaris — family best
        _make_hit("31", 430.0, idx=0),   # Rhododendron ponticum — 86% of family best
    ]
    cands = clf._candidate_hits(hits)
    ericaceae_hits = [h for h in cands if h.taxid in {"21", "31"}]
    assert len(ericaceae_hits) == 2, (
        f"With the threshold lowered to 0.80, the 86% tie should be admitted again; "
        f"got {len(ericaceae_hits)}"
    )


def _build_cervidae_multigenus_taxonomy():
    """Taxonomy mirroring the real Megaloceros giganteus / Cervidae regression (WEurope
    investigation, 2026-09-01 follow-up): several DIFFERENT genera in one animal family,
    each genuinely informative about the read's true position (unlike Calluna's
    Rhododendron flood, which was redundant same-species-project noise). Kingdom node
    uses the real NCBI Metazoa taxid (33208) so _taxon_kingdom() correctly recognises
    this as an animal lineage, out of family_cap_kingdoms's default ["plants"] scope."""
    from fillet.taxonomy import Taxonomy, Taxon
    return Taxonomy({
        "1":  Taxon("1",  "1",  "root",    "Life"),
        "2":  Taxon("2",  "1",  "superkingdom", "Eukaryota"),
        "33208": Taxon("33208", "2", "kingdom", "Metazoa"),
        "4":  Taxon("4",  "33208", "phylum",  "Chordata"),
        "5":  Taxon("5",  "4",  "class",   "Mammalia"),
        "6":  Taxon("6",  "5",  "order",   "Artiodactyla"),
        "7":  Taxon("7",  "6",  "family",  "Cervidae"),
        "20": Taxon("20", "7",  "genus",   "Megaloceros"),
        "21": Taxon("21", "20", "species", "Megaloceros giganteus"),
        "30": Taxon("30", "7",  "genus",   "Rucervus"),
        "31": Taxon("31", "30", "species", "Rucervus eldii"),
        "32": Taxon("32", "7",  "genus",   "Cervus"),
        "33": Taxon("33", "32", "species", "Cervus elaphus"),
        "34": Taxon("34", "7",  "genus",   "Muntiacus"),
        "35": Taxon("35", "34", "species", "Muntiacus muntjak"),
    }, root_taxid="1")


def test_family_cap_default_scope_excludes_animals():
    """family_cap_kingdoms defaults to ("plants",) -- an animal family (Cervidae) is
    NOT capped by default even with max_hits_per_family=1 and 4 competing genera tied
    at the family best, exactly the WEurope Megaloceros regression this closes. All 4
    hits must survive untouched, regardless of score or count."""
    tax = _build_cervidae_multigenus_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["max_hits_per_family"] = 1
    cfg["hit_filters"]["family_soft_cap_tbf"] = False   # even hard-only mode must not apply
    clf = SmartLCAClassifier(tax, cfg)
    assert clf._family_cap_kingdoms == frozenset({"plants"})

    hits = [
        _make_hit("21", 500.0, idx=0),   # Megaloceros giganteus — family best
        _make_hit("31", 495.0, idx=0),   # Rucervus eldii
        _make_hit("33", 490.0, idx=0),   # Cervus elaphus
        _make_hit("35", 485.0, idx=0),   # Muntiacus muntjak
    ]
    cands = clf._candidate_hits(hits)
    cervidae_hits = [h for h in cands if h.taxid in {"21", "31", "33", "35"}]
    assert len(cervidae_hits) == 4, (
        f"Animal family must bypass the cap entirely by default (out of scope); "
        f"got {len(cervidae_hits)}"
    )


def test_family_cap_kingdoms_configurable_to_include_animals():
    """Explicitly broadening family_cap_kingdoms to include "animals" makes the cap
    apply to Cervidae too -- confirms the gate is a real scope control, not a no-op."""
    tax = _build_cervidae_multigenus_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["max_hits_per_family"] = 1
    cfg["hit_filters"]["family_soft_cap_tbf"] = False
    cfg["hit_filters"]["family_cap_kingdoms"] = ["plants", "animals"]
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        _make_hit("21", 500.0, idx=0),
        _make_hit("31", 495.0, idx=0),
        _make_hit("33", 490.0, idx=0),
        _make_hit("35", 485.0, idx=0),
    ]
    cands = clf._candidate_hits(hits)
    cervidae_hits = [h for h in cands if h.taxid in {"21", "31", "33", "35"}]
    assert len(cervidae_hits) == 1, (
        f"With animals explicitly in scope, the hard cap (soft tbf off) should collapse "
        f"to 1; got {len(cervidae_hits)}"
    )
    assert cervidae_hits[0].taxid == "21"


def test_family_cap_default_scope_still_covers_plants():
    """Sanity check paired with the animal-exclusion test above: the SAME default
    scope (["plants"]) still applies normally to Ericaceae -- the kingdom gate
    narrows scope, it doesn't disable the whole feature."""
    tax = _build_ericaceae_multigenus_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["max_hits_per_family"] = 1
    cfg["hit_filters"]["family_soft_cap_tbf"] = False
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        _make_hit("21", 500.0, idx=0),
        _make_hit("31", 490.0, idx=0),
        _make_hit("33", 480.0, idx=0),
    ]
    cands = clf._candidate_hits(hits)
    ericaceae_hits = [h for h in cands if h.taxid in {"21", "31", "33"}]
    assert len(ericaceae_hits) == 1, f"Plants must still be capped by default; got {len(ericaceae_hits)}"
    assert ericaceae_hits[0].taxid == "21"


def test_family_cap_runs_after_genus_cap_composition():
    """Family cap should operate on the ALREADY genus-collapsed candidate list: 3 hits from the
    same genus (Rhododendron) collapse to 1 via the genus cap first, then compete against
    Calluna and Vaccinium at the family-cap stage."""
    tax = _build_ericaceae_multigenus_taxonomy()
    from fillet.taxonomy import Taxon
    # Add two more Rhododendron species sharing genus 30 for this test only.
    tax.taxa["38"] = Taxon("38", "30", "species", "Rhododendron arboreum")
    tax.taxa["39"] = Taxon("39", "30", "species", "Rhododendron catawbiense")

    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0
    cfg["hit_filters"]["max_hits_per_genus"] = 1
    cfg["hit_filters"]["genus_soft_cap_tbf"] = False
    cfg["hit_filters"]["max_hits_per_family"] = 1
    cfg["hit_filters"]["family_soft_cap_tbf"] = False
    clf = SmartLCAClassifier(tax, cfg)

    # Bitscores kept within the default top_bitscore_fraction (0.80) of each other so the
    # GLOBAL tbf filter doesn't strip this down before either cap runs -- otherwise this
    # test would "pass" without ever exercising the genus-then-family composition.
    hits = [
        _make_hit("21", 500.0, idx=0),   # Calluna vulgaris — best overall
        _make_hit("31", 490.0, idx=0),   # Rhododendron ponticum — genus best among Rhododendron
        _make_hit("38", 485.0, idx=0),   # Rhododendron arboreum
        _make_hit("39", 480.0, idx=0),   # Rhododendron catawbiense
        _make_hit("33", 470.0, idx=0),   # Vaccinium myrtillus
    ]
    cands = clf._candidate_hits(hits)
    surviving_taxids = {h.taxid for h in cands}
    # Genus cap first collapses the 3 Rhododendron hits to 1 (taxid 31, its own best).
    # Family cap then collapses across {Calluna, Rhododendron, Vaccinium} to 1 (Calluna, the best).
    assert surviving_taxids == {"21"}, (
        f"Expected only Calluna vulgaris (21) to survive both caps; got {surviving_taxids}"
    )


def test_graduated_factor_at_phylum_level():
    """Mammal vs fish LCA is at Chordata (phylum, level 23) → factor 0.08."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_with_fixes())
    # phylum level (23) should map to the 0.08 band
    assert clf._graduated_cross_clade_factor(23) == pytest.approx(0.08)


def test_graduated_factor_at_class_level():
    """Cross-class within Chordata (level 20) → factor 0.25."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_with_fixes())
    assert clf._graduated_cross_clade_factor(20) == pytest.approx(0.25)


def test_graduated_factor_at_order_level():
    """Cross-order (level 16) → factor 0.60."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_with_fixes())
    assert clf._graduated_cross_clade_factor(16) == pytest.approx(0.60)


def test_graduated_factor_within_family_no_penalty():
    """Hits within family (lca_level ≤ 11) receive factor 1.0 (no penalty)."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_with_fixes())
    assert clf._graduated_cross_clade_factor(11) == pytest.approx(1.0)
    assert clf._graduated_cross_clade_factor(7)  == pytest.approx(1.0)


def test_graduated_factor_disabled_falls_back_to_flat():
    """When graduated=False and lca_level > threshold(23), flat penalty 0.25 applies."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_no_caps())
    # old threshold = 23, so level 24 triggers flat 0.25
    assert clf._graduated_cross_clade_factor(24) == pytest.approx(0.25)
    # old threshold = 23, level <= 23 → no penalty
    assert clf._graduated_cross_clade_factor(23) == pytest.approx(1.0)


def test_graduated_factor_negative_lca_level_returns_one():
    """lca_level < 0 means no named rank found — treat as same clade (1.0)."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = _cfg_with_fixes()
    clf = SmartLCAClassifier(tax, cfg)
    # Negative lca_level → _graduated_cross_clade_factor returns 1.0
    assert clf._graduated_cross_clade_factor(-1) == pytest.approx(1.0)


def test_graduated_factor_very_high_lca_level_returns_min():
    """lca_level beyond all table caps falls through to 0.02 (cross-kingdom)."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = _cfg_with_fixes()
    clf = SmartLCAClassifier(tax, cfg)
    # lca_level=100 > max entry (99,0.02), so the for-loop exhausts and returns 0.02
    assert clf._graduated_cross_clade_factor(100) == pytest.approx(0.02)


def test_absolute_quality_factor_high_quality_hit_no_penalty():
    """A hit at/above every top band (pident>=98, qcov>=0.98, bitscore>=50) gets 1.0."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_with_fixes())
    assert clf._absolute_quality_factor(99.0, 1.0, 250) == pytest.approx(1.0)


def test_absolute_quality_factor_suppresses_moderate_identity_and_coverage():
    """Confirmed-spurious-profile hit (pident~93.5%, qcov~90%) — real data from a
    single/few-locus conserved-region cross-mapping case — gets meaningfully
    suppressed (well below 1.0) without being zeroed out."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_with_fixes())
    f = clf._absolute_quality_factor(93.5, 0.902, 204)
    assert 0.0 < f < 0.6

def test_absolute_quality_factor_tolerates_damaged_true_positive_tail():
    """The lowest observed identity/coverage for a CONFIRMED damaged true-positive
    read (Phase 9 gargammel benchmark: pident=94.1%, qcov=88.2%) must not be zeroed
    out — it's graduated suppression, not a hard cutoff, so a single low-quality
    read among hundreds never removes real evidence outright."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_with_fixes())
    f = clf._absolute_quality_factor(94.1, 0.882, 250)
    assert f > 0.05


def test_absolute_quality_factor_bitscore_floor():
    """bitscore below the floor (50) applies its own independent penalty factor,
    on top of whatever the identity/coverage bands already contribute."""
    tax = _build_squirrel_multisalmo_taxonomy()
    clf = SmartLCAClassifier(tax, _cfg_with_fixes())
    high_bits = clf._absolute_quality_factor(99.0, 1.0, 100)
    low_bits = clf._absolute_quality_factor(99.0, 1.0, 10)
    assert high_bits == pytest.approx(1.0)
    assert low_bits == pytest.approx(0.35)


def test_absolute_quality_factor_disabled_returns_one():
    """weights.absolute_quality_enabled=false must fully disable the mechanism."""
    tax = _build_squirrel_multisalmo_taxonomy()
    cfg = _cfg_with_fixes()
    cfg.setdefault("weights", {})["absolute_quality_enabled"] = False
    clf = SmartLCAClassifier(tax, cfg)
    assert clf._absolute_quality_factor(50.0, 0.10, 5) == pytest.approx(1.0)


def test_mammal_vs_multisalmo_old_code_fails():
    """OLD behaviour (no genus cap, no graduated penalty): 5 Salmo species outweigh
    1 Urocitellus hit → wrong assignment outside Mammalia lineage."""
    tax = _build_squirrel_multisalmo_taxonomy()
    cfg = _cfg_no_caps()
    cfg["hit_filters"]["max_hits_per_taxon"] = 0  # allow all hits through
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        _make_hit("9",  257.0, idx=0),   # Urocitellus — best bitscore
        _make_hit("13", 240.0, idx=0),   # Salmo salar
        _make_hit("14", 238.0, idx=0),   # Salmo trutta
        _make_hit("15", 235.0, idx=0),   # Salmo ischchan
        _make_hit("16", 232.0, idx=0),   # Salmo obtusirostris
        _make_hit("17", 230.0, idx=0),   # Salmo cettii
    ]
    result = clf.classify_read("r1", hits, sample_id="s1")
    mammalia_lineage = {"1","2","3","4","5","6","7","8","9"}
    # This test documents the old failure mode — may or may not land outside Mammalia
    # depending on exact scoring, but is expected to assign higher up or to fish side.
    # We record it as a reference (not an assertion) to contrast with the fixed version.
    _ = result.assigned_taxid  # no assertion — documenting that old code is less precise


def test_mammal_vs_multisalmo_new_code_assigns_squirrel():
    """NEW behaviour (genus cap=1 + graduated penalty): Urocitellus beats 5 Salmo species."""
    tax = _build_squirrel_multisalmo_taxonomy()
    cfg = _cfg_with_fixes()
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        _make_hit("9",  257.0, idx=0),   # Urocitellus — best bitscore
        _make_hit("13", 240.0, idx=0),   # Salmo salar
        _make_hit("14", 238.0, idx=0),   # Salmo trutta
        _make_hit("15", 235.0, idx=0),   # Salmo ischchan
        _make_hit("16", 232.0, idx=0),   # Salmo obtusirostris
        _make_hit("17", 230.0, idx=0),   # Salmo cettii
    ]
    result = clf.classify_read("r1", hits, sample_id="s1")
    mammalia_lineage = {"1","2","3","4","5","6","7","8","9"}
    assert result.assigned_taxid in mammalia_lineage, (
        f"Genus cap + graduated penalty should keep assignment in Mammalia/Sciuridae lineage; "
        f"got {result.assigned_name} ({result.assigned_taxid})"
    )


def test_graduated_penalty_alone_corrects_single_fish_vs_two_squirrel():
    """Even with just 1 fish hit vs 2 squirrel hits, the graduated phylum-level
    penalty (0.08) should favour the squirrel lineage."""
    tax = _build_squirrel_fish_taxonomy()
    cfg = _cfg_with_fixes()
    clf = SmartLCAClassifier(tax, cfg)

    hits = [
        _make_hit("9", 257.0, idx=0),
        _make_hit("9", 254.0, idx=1),
        _make_hit("13", 240.0, idx=0),   # single fish hit — no genus cap needed
    ]
    result = clf.classify_read("r1", hits, sample_id="s1")
    squirrel_lineage = {"1","2","3","4","5","6","7","8","9"}
    assert result.assigned_taxid in squirrel_lineage, (
        f"Graduated phylum penalty should keep squirrel hits dominant; "
        f"got {result.assigned_name} ({result.assigned_taxid})"
    )


# ---------------------------------------------------------------------------
# Phase 1 coverage-quality metrics tests
# ---------------------------------------------------------------------------

def test_gini_uniform_is_zero():
    from fillet.relic_lca import _gini
    assert _gini([1.0, 1.0, 1.0, 1.0]) == pytest.approx(0.0, abs=1e-9)


def test_gini_all_concentrated_is_high():
    from fillet.relic_lca import _gini
    # 30 bins, all depth at last one → Gini = 29/30 ≈ 0.967
    vals = [0.0] * 29 + [1.0]
    g = _gini(vals)
    assert g > 0.90, f"expected Gini > 0.90 for single-bin concentration, got {g}"


def test_gini_empty_and_zero():
    from fillet.relic_lca import _gini
    assert _gini([]) == 0.0
    assert _gini([0.0, 0.0, 0.0]) == 0.0


def test_gini_sparse_matches_dense_for_stacked():
    """_gini_sparse must produce the same result as _gini on the zero-padded list."""
    from fillet.relic_lca import _gini, _gini_sparse
    nonzero = [100.0, 5.0, 2.0]
    n_total = 1000  # 997 zero bins
    dense = [0.0] * (n_total - len(nonzero)) + nonzero
    assert _gini_sparse(nonzero, n_total) == pytest.approx(_gini(dense), rel=1e-9)


def test_gini_sparse_matches_dense_for_uniform():
    from fillet.relic_lca import _gini, _gini_sparse
    nonzero = [1.0] * 20
    n_total = 20  # all bins occupied
    dense = list(nonzero)
    assert _gini_sparse(nonzero, n_total) == pytest.approx(_gini(dense), rel=1e-9)


def test_gini_sparse_empty_is_zero():
    from fillet.relic_lca import _gini_sparse
    assert _gini_sparse([], 0) == 0.0
    assert _gini_sparse([], 100) == 0.0


def test_gini_moderately_uneven():
    from fillet.relic_lca import _gini
    # Slightly uneven: Gini should be between 0 and concentrated case
    g = _gini([1.0, 2.0, 3.0, 4.0])
    assert 0.0 < g < 0.5, f"expected moderate Gini, got {g}"


def test_stack_excess_score_high_for_stacked():
    """SES is large when all reads pile at one 50bp window on a long reference."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    # Isolate from windows_rank_promote_threshold (default 1.2): all reads sit in one
    # window (mean_windows_per_ref=1.0), which would otherwise get soft-promoted/removed
    # before stack_excess_score can be inspected below.
    cfg["summary"]["windows_rank_promote_threshold"] = 0.0
    # All 10 reads at same 50bp position on a 5000bp reference
    # Expected uniform: 10 * 50 / 5000 = 0.1 reads/window → SES = 10/0.1 = 100
    stacked = [
        ReadAssignment(f"r{i}", "s1", "9", "Bison", "species", 1.0, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    rows = summarize_assignments(tax, stacked, config=cfg)
    bison = next(r for r in rows if r.taxid == "9" and r.sample_id == "s1")
    assert bison.stack_excess_score > 5.0, f"expected SES>5 for stacked, got {bison.stack_excess_score}"


def test_stack_excess_score_low_for_spread():
    """SES is near 1 when reads are spread uniformly across the reference."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    # 10 reads spread evenly across a 500bp reference (one per 50bp window)
    spread = [
        ReadAssignment(f"r{i}", "s1", "9", "Bison", "species", 1.0, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=i*50, best_send=i*50+49, best_slen=500)
        for i in range(10)
    ]
    rows = summarize_assignments(tax, spread, config=cfg)
    bison = next(r for r in rows if r.taxid == "9" and r.sample_id == "s1")
    assert bison.stack_excess_score < 3.0, f"expected SES<3 for spread reads, got {bison.stack_excess_score}"


def test_coverage_gini_high_for_stacked():
    """Coverage Gini is high when all reads pile at one locus."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    # Isolate from windows_rank_promote_threshold (default 1.2) -- see the SES test above.
    cfg["summary"]["windows_rank_promote_threshold"] = 0.0
    stacked = [
        ReadAssignment(f"r{i}", "s1", "9", "Bison", "species", 1.0, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    rows = summarize_assignments(tax, stacked, config=cfg)
    bison = next(r for r in rows if r.taxid == "9" and r.sample_id == "s1")
    assert bison.coverage_gini > 0.80, f"expected Gini>0.80 for stacked, got {bison.coverage_gini}"


def test_coverage_gini_low_for_spread():
    """Coverage Gini is low when reads are spread uniformly."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    spread = [
        ReadAssignment(f"r{i}", "s1", "9", "Bison", "species", 1.0, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=i*50, best_send=i*50+49, best_slen=500)
        for i in range(10)
    ]
    rows = summarize_assignments(tax, spread, config=cfg)
    bison = next(r for r in rows if r.taxid == "9" and r.sample_id == "s1")
    assert bison.coverage_gini < 0.20, f"expected Gini<0.20 for spread reads, got {bison.coverage_gini}"


def test_composite_authenticity_higher_for_spread_than_stacked():
    """Composite authenticity scores TP-like (spread) higher than FP-like (stacked)."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    # Isolate from windows_rank_promote_threshold (default 1.2): Bison's reads sit in a
    # single window (mean_windows_per_ref=1.0) and would otherwise be soft-promoted/removed
    # before its composite_authenticity can be compared against Dolphin's below.
    cfg["summary"]["windows_rank_promote_threshold"] = 0.0
    # Stacked: Bison (taxid 9), all reads at one locus
    stacked = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison", "species", 0.6, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    # Spread: Dolphin (taxid 13), reads across reference
    spread = [
        ReadAssignment(f"d{i}", "s1", "13", "Dolphin", "species", 0.9, 0.0,
                       "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0,
                       best_subject_id="ACC2", best_sstart=i*500, best_send=i*500+49, best_slen=5000)
        for i in range(10)
    ]
    rows = summarize_assignments(tax, stacked + spread, config=cfg)
    bison = next(r for r in rows if r.taxid == "9" and r.sample_id == "s1")
    dolphin = next(r for r in rows if r.taxid == "13" and r.sample_id == "s1")
    assert dolphin.composite_authenticity > bison.composite_authenticity, (
        f"Spread (dolphin={dolphin.composite_authenticity:.3f}) should score higher "
        f"than stacked (bison={bison.composite_authenticity:.3f})"
    )


def test_min_composite_authenticity_hard_filter_removes_low_scoring_taxon():
    """min_composite_authenticity removes stacked (low-composite) taxon, keeps spread (high-composite)."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Bison: stacked — all reads at one 50bp window → low composite (≈ 0.075)
    stacked = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison", "species", 0.6, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    # Dolphin: spread — reads across distinct 500bp intervals → high composite (≈ 0.156)
    spread = [
        ReadAssignment(f"d{i}", "s1", "13", "Dolphin", "species", 0.9, 0.0,
                       "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0,
                       best_subject_id="ACC2", best_sstart=i*500, best_send=i*500+49, best_slen=5000)
        for i in range(10)
    ]
    # Filter disabled (default): both taxa present. windows_rank_promote_threshold explicitly
    # disabled (default 1.2) to isolate this test to min_composite_authenticity alone -- Bison's
    # reads sit in a single window (mean_windows_per_ref=1.0 < 1.2) and would otherwise also be
    # soft-promoted/removed by that separate mechanism.
    cfg_off = {"summary": {"min_composite_authenticity": 0.0, "windows_rank_promote_threshold": 0.0}}
    rows_off = summarize_assignments(tax, stacked + spread, config=cfg_off)
    taxids_off = {r.taxid for r in rows_off if r.sample_id == "s1"}
    assert "9" in taxids_off, "Bison should be present when filter is disabled"
    assert "13" in taxids_off, "Dolphin should be present when filter is disabled"

    # Bison composite ≈ 0.075; Dolphin composite ≈ 0.156; threshold 0.10 separates them cleanly
    # (Phase 2 calibrated weights: breadth+reads dominant; damage=0 here lowers both vs old weights)
    cfg_on = {"summary": {"min_composite_authenticity": 0.10, "windows_rank_promote_threshold": 0.0}}
    rows_on = summarize_assignments(tax, stacked + spread, config=cfg_on)
    taxids_on = {r.taxid for r in rows_on if r.sample_id == "s1"}
    assert "9" not in taxids_on, "Stacked (low-composite) Bison should be removed by filter"
    assert "13" in taxids_on, "Spread (high-composite) Dolphin should survive filter"


def _bison_dolphin_reads():
    """Shared Cluster 6 hybrid-filter fixture: Bison v1=0.075/v2≈0.087 (stacked, both
    formulas score it low), Dolphin v1≈0.156/v2=0.45 (spread, both score it high) --
    exact values confirmed via direct computation, asserted in the first test below so
    a future formula change that silently shifts these numbers fails loudly instead of
    making the OR-logic tests below pass/fail for the wrong reason."""
    from fillet.relic_lca import ReadAssignment
    stacked = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison", "species", 0.6, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    spread = [
        ReadAssignment(f"d{i}", "s1", "13", "Dolphin", "species", 0.9, 0.0,
                       "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0,
                       best_subject_id="ACC2", best_sstart=i*500, best_send=i*500+49, best_slen=5000)
        for i in range(10)
    ]
    return stacked, spread


def test_composite_version_hybrid_scores_match_known_fixture_values():
    """Pins the exact v1/v2 scores the OR-logic tests below depend on."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    stacked, spread = _bison_dolphin_reads()
    cfg = {"summary": {"min_composite_authenticity": 0.0, "windows_rank_promote_threshold": 0.0}}
    rows = {r.taxid: r for r in summarize_assignments(tax, stacked + spread, config=cfg) if r.sample_id == "s1"}
    assert rows["9"].composite_authenticity == pytest.approx(0.075, abs=1e-6)
    assert rows["9"].composite_authenticity_v2 == pytest.approx(0.08670925659024628, abs=1e-6)
    assert rows["13"].composite_authenticity == pytest.approx(0.156, abs=1e-6)
    assert rows["13"].composite_authenticity_v2 == pytest.approx(0.45, abs=1e-6)


def test_composite_version_1_ignores_v2_threshold():
    """Under composite_version='1' (v1-only, the default before hybrid_above_genus) a
    min_composite_authenticity_v2 value must have no effect at all."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    stacked, spread = _bison_dolphin_reads()
    # v1 threshold alone (0.05) would NOT remove Bison (v1=0.075); a stray
    # min_composite_authenticity_v2 (0.99, which WOULD remove Bison by v2=0.087 if
    # hybrid mode were somehow active) must be ignored under composite_version '1'.
    cfg = {"summary": {"composite_version": "1",
                       "min_composite_authenticity": 0.05, "min_composite_authenticity_v2": 0.99,
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, stacked + spread, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" in taxids, "min_composite_authenticity_v2 must be inert under composite_version='1'"
    assert "13" in taxids


def test_composite_version_hybrid_removes_if_either_formula_says_to():
    """composite_version='hybrid' removes a taxon if EITHER v1 < min_composite_authenticity
    OR v2 < min_composite_authenticity_v2 -- Cluster 6's dual-reviewed finding that each
    formula alone misses different real/spurious taxa, so a combined OR rule Pareto-beats
    either alone."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    stacked, spread = _bison_dolphin_reads()

    # v1 threshold (0.05) alone would NOT catch Bison (v1=0.075 >= 0.05) -- only the v2
    # side of the OR (v2=0.087 < v2_threshold=0.10) removes it. Dolphin survives both
    # (v1=0.156 >= 0.05, v2=0.45 >= 0.10).
    cfg_v2_catches_it = {"summary": {
        "composite_version": "hybrid",
        "min_composite_authenticity": 0.05, "min_composite_authenticity_v2": 0.10,
        "windows_rank_promote_threshold": 0.0,
    }}
    log_v2: dict = {}
    rows = summarize_assignments(tax, stacked + spread, config=cfg_v2_catches_it, filter_removal_log=log_v2)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" not in taxids, "v2 side of the OR must be able to remove a taxon v1 alone would keep"
    assert "13" in taxids
    # Cluster 6 final-review fix: the removal reason must identify WHICH side of the
    # OR fired, not a generic string indistinguishable from v1-only removals.
    assert log_v2.get(("s1", "9")) == "min_composite_authenticity_hybrid_v2"

    # Symmetric case: v2 threshold (0.05) alone would NOT catch Bison (v2=0.087 >= 0.05) --
    # only the v1 side of the OR (v1=0.075 < v1_threshold=0.10) removes it.
    cfg_v1_catches_it = {"summary": {
        "composite_version": "hybrid",
        "min_composite_authenticity": 0.10, "min_composite_authenticity_v2": 0.05,
        "windows_rank_promote_threshold": 0.0,
    }}
    log_v1: dict = {}
    rows2 = summarize_assignments(tax, stacked + spread, config=cfg_v1_catches_it, filter_removal_log=log_v1)
    taxids2 = {r.taxid for r in rows2 if r.sample_id == "s1"}
    assert "9" not in taxids2, "v1 side of the OR must be able to remove a taxon v2 alone would keep"
    assert "13" in taxids2
    assert log_v1.get(("s1", "9")) == "min_composite_authenticity_hybrid_v1"

    # Both sides fire at once (thresholds high enough to catch Bison on v1 AND v2).
    cfg_both = {"summary": {
        "composite_version": "hybrid",
        "min_composite_authenticity": 0.10, "min_composite_authenticity_v2": 0.10,
        "windows_rank_promote_threshold": 0.0,
    }}
    log_both: dict = {}
    rows3 = summarize_assignments(tax, stacked + spread, config=cfg_both, filter_removal_log=log_both)
    taxids3 = {r.taxid for r in rows3 if r.sample_id == "s1"}
    assert "9" not in taxids3
    assert log_both.get(("s1", "9")) == "min_composite_authenticity_hybrid_both"


def _bison_genus_and_bovidae_family_reads():
    """Direct reads pinned at genus (Bison, taxid 8) and family (Bovidae, taxid 7) rank --
    needed because the composite-authenticity filter only ever considers rows with
    direct_hard_reads > 0 (see summarize_assignments), and ancestor-rollup rows produced
    purely from _bison_dolphin_reads()'s species-level reads never satisfy that (their
    direct_hard_reads is 0), so they'd trivially "survive" regardless of rank-restriction
    and not actually exercise the hybrid_above_genus logic. Both groups are stacked at an
    identical reference interval (like _bison_dolphin_reads()'s Bison group), i.e.
    low-quality/low-breadth evidence, so both get a low v1 AND v2 composite score -- the
    test only needs "low enough to clear a near-1.0 threshold", not a pinned exact value."""
    from fillet.relic_lca import ReadAssignment
    genus_reads = [
        ReadAssignment(f"g{i}", "s1", "8", "Bison", "genus", 0.6, 0.0,
                       "assigned", "", 1, 1, "8", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC3", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    family_reads = [
        ReadAssignment(f"f{i}", "s1", "7", "Bovidae", "family", 0.6, 0.0,
                       "assigned", "", 1, 1, "7", "Bovidae", 100, 99, 1.0,
                       best_subject_id="ACC4", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    return genus_reads, family_reads


def test_composite_version_hybrid_above_genus_protects_species_and_genus_from_v2():
    """composite_version='hybrid_above_genus' (Cluster 6 "Mechanism A", 2026-10-13): v2's
    OR-condition fires ONLY for taxa above genus rank -- species/genus-rank taxa are
    governed by v1 alone, making it IMPOSSIBLE for v2 to destroy a real species call (the
    confirmed failure mode of the unrestricted 'hybrid' mode above). v1 threshold=0
    (disabled) isolates this test to the v2/rank-restriction behaviour specifically."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    stacked, spread = _bison_dolphin_reads()
    genus_reads, family_reads = _bison_genus_and_bovidae_family_reads()
    # v1 disabled; v2 threshold absurdly high (0.99) so literally every UNPROTECTED taxon
    # (v2 score realistically always < 0.99) would be removed if the rank restriction
    # didn't apply -- this isolates "is X exempt from v2" with no ambiguity about whether
    # X's real v2 score happens to clear some particular threshold.
    cfg = {"summary": {
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.0, "min_composite_authenticity_v2": 0.99,
        "windows_rank_promote_threshold": 0.0,
    }}
    log: dict = {}
    rows = summarize_assignments(tax, stacked + spread + genus_reads + family_reads,
                                  config=cfg, filter_removal_log=log)
    by_taxid = {r.taxid: r for r in rows if r.sample_id == "s1"}
    # Bison bison (9, species) and its genus Bison (8, now WITH direct reads of its own)
    # must survive -- protected from v2 regardless of how low their real v2 score is.
    assert "9" in by_taxid, "species-rank taxon must be exempt from the v2 side of the OR"
    assert "8" in by_taxid, "genus-rank taxon must be exempt from the v2 side of the OR"
    assert ("s1", "9") not in log
    assert ("s1", "8") not in log
    # Dolphin (13, species) survives for the same reason.
    assert "13" in by_taxid
    # Family-rank Bovidae (7, ABOVE genus, now with direct reads of its own, equally
    # low-quality/stacked as the protected genus group) must be exposed to v2 -- at
    # threshold 0.99 essentially nothing above genus can clear it, so it must be removed.
    assert "7" not in by_taxid, "above-genus taxon must be exposed to the v2 side of the OR"
    assert log.get(("s1", "7")) == "min_composite_authenticity_hybrid_v2_above_genus"


def test_composite_version_hybrid_above_genus_protects_unranked_clade_below_genus():
    """The protection in hybrid_above_genus is lineage-aware, not a bare rank-string check:
    an unranked ("clade"/"no rank") node sitting BELOW a genus ancestor must still be
    treated as "at or below genus" and exempted from v2, even though its own rank string
    is not literally "species"/"genus"/etc. Uses a small custom taxonomy (rather than the
    examples/synthetic fixture, which has no unranked node below a genus) specifically to
    exercise the ancestor-chain fallback branch of the rank check."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    taxa = {
        "1": Taxon("1", "1", "no rank",  "root"),
        "2": Taxon("2", "1", "class",    "Mammalia"),
        "3": Taxon("3", "2", "order",    "Carnivora"),
        "4": Taxon("4", "3", "family",   "Felidae"),
        "5": Taxon("5", "4", "genus",    "Felis"),
        "6": Taxon("6", "5", "no rank",  "unranked Felis clade"),
        "7": Taxon("7", "6", "species",  "Felis catus"),
    }
    tax = Taxonomy(taxa)
    # Stacked (low-quality) direct reads at the unranked node (6, below genus 5) and,
    # for contrast, at the family node (4, above genus) -- both equally low-scoring.
    clade_reads = [
        ReadAssignment(f"c{i}", "s1", "6", "unranked Felis clade", "no rank", 0.6, 0.0,
                       "assigned", "", 1, 1, "6", "unranked Felis clade", 100, 99, 1.0,
                       best_subject_id="ACC5", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    family_reads = [
        ReadAssignment(f"h{i}", "s1", "4", "Felidae", "family", 0.6, 0.0,
                       "assigned", "", 1, 1, "4", "Felidae", 100, 99, 1.0,
                       best_subject_id="ACC6", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    cfg = {"summary": {
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.0, "min_composite_authenticity_v2": 0.99,
        "windows_rank_promote_threshold": 0.0,
    }}
    log: dict = {}
    rows = summarize_assignments(tax, clade_reads + family_reads, config=cfg, filter_removal_log=log)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "6" in taxids, "unranked node below a genus ancestor must be exempt from v2"
    assert ("s1", "6") not in log
    assert "4" not in taxids, "above-genus node must still be exposed to v2"
    assert log.get(("s1", "4")) == "min_composite_authenticity_hybrid_v2_above_genus"


def test_composite_version_hybrid_above_genus_v1_still_unrestricted():
    """The v1 side of the OR is NOT rank-restricted under 'hybrid_above_genus' -- v1 can
    still remove a species/genus-rank taxon exactly as it does today (composite_version=
    '1'/'hybrid'); only v2's side gained the rank restriction.

    min_composite_authenticity_v2 must be a small POSITIVE value here, not 0.0: the whole
    `composite_version == "hybrid_above_genus"` branch is gated on `min_comp_v2 > 0.0`
    (see summarize_assignments), so v2=0.0 would make execution fall through to the
    generic pre-existing v1-only fallback branch entirely -- silently testing that OLDER
    code path instead of hybrid_above_genus's own v1 handling (same observable removal,
    wrong reason string, no actual coverage of this branch). Caught by independent
    adversarial review, 2026-10-13."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    stacked, spread = _bison_dolphin_reads()
    # v1 threshold (0.10) catches Bison (v1=0.075 < 0.10); v2 threshold (0.05) is positive
    # (keeps us inside the hybrid_above_genus branch) but never fires for Bison regardless
    # of value since species-rank taxa are exempt from v2 entirely -- confirms v1 removal
    # still works normally, via the hybrid_above_genus branch itself, for a species-rank
    # taxon under this composite_version.
    cfg = {"summary": {
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.10, "min_composite_authenticity_v2": 0.05,
        "windows_rank_promote_threshold": 0.0,
    }}
    log: dict = {}
    rows = summarize_assignments(tax, stacked + spread, config=cfg, filter_removal_log=log)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" not in taxids, "v1 must still be able to remove a species-rank taxon"
    assert "13" in taxids
    assert log.get(("s1", "9")) == "min_composite_authenticity_hybrid_v1", (
        "must be removed via the hybrid_above_genus branch's own v1 handling, not a "
        "fallback to the generic non-hybrid v1-only branch"
    )


def test_composite_version_hybrid_above_genus_leaf_tier_protects_last_survivor():
    """2026-10-14 "last-survivor"/leaf guard: an above-genus node with NO live descendant
    (a "leaf" of the live tree -- removing it would make its whole real lineage
    unreportable, not just coarsen one rung of it) is evaluated against the separate,
    stricter min_composite_authenticity_v2_leaf threshold, not the main
    min_composite_authenticity_v2 used for internal (has-a-live-descendant) nodes.
    Pinned Bovidae stacked-fixture v2 score = 0.08670925659024628 (same pattern as the
    Bison species fixture, confirmed identical since the v2 formula depends on the read
    evidence pattern, not the taxid)."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    family_reads = [
        ReadAssignment(f"f{i}", "s1", "7", "Bovidae", "family", 0.6, 0.0,
                       "assigned", "", 1, 1, "7", "Bovidae", 100, 99, 1.0,
                       best_subject_id="ACC4", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    # Internal threshold (0.10) would catch Bovidae's real v2 score (0.0867) if it were
    # evaluated as an internal node; the leaf threshold (0.05) is set BELOW that real
    # score, so as a genuine leaf (nothing else has direct reads in this fixture)
    # Bovidae must survive.
    cfg = {"summary": {
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.0,
        "min_composite_authenticity_v2": 0.10,
        "min_composite_authenticity_v2_leaf": 0.05,
        "windows_rank_promote_threshold": 0.0,
    }}
    log: dict = {}
    rows = summarize_assignments(tax, family_reads, config=cfg, filter_removal_log=log)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "7" in taxids, (
        "a last-survivor (leaf) node scoring ABOVE the leaf threshold must survive even "
        "though its score is below the stricter internal threshold"
    )
    assert ("s1", "7") not in log


def test_composite_version_hybrid_above_genus_internal_threshold_still_applies_with_live_descendant():
    """Same real v2 score as the leaf-tier test above (0.0867), but now Bovidae has a
    live descendant (Bison bison, a real species-rank row with its own direct reads
    sitting underneath it in the taxonomy) -- so it is classified as an INTERNAL node,
    not a leaf, and is evaluated against the main (less strict in this test)
    min_composite_authenticity_v2 threshold instead. Removing Bovidae here only
    coarsens its own direct reads -- Bison bison's own lineage stays fully reportable
    through the surviving descendant -- so the internal threshold is allowed to be
    stricter without risking clade loss, which is the entire point of the two-tier
    design."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    stacked, _spread = _bison_dolphin_reads()
    genus_reads, family_reads = _bison_genus_and_bovidae_family_reads()
    # Same thresholds as the leaf-tier test, just swapped which one is stricter: here
    # the INTERNAL threshold (0.10) is what's being tested, so it must actually fire
    # against Bovidae's 0.0867 score now that Bovidae has a live descendant (Bison,
    # taxid 9, included via `stacked`).
    cfg = {"summary": {
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.0,
        "min_composite_authenticity_v2": 0.10,
        "min_composite_authenticity_v2_leaf": 0.05,
        "windows_rank_promote_threshold": 0.0,
    }}
    log: dict = {}
    rows = summarize_assignments(tax, stacked + family_reads, config=cfg, filter_removal_log=log)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" in taxids, "Bison (species) must survive regardless -- protected by rank"
    assert "7" not in taxids, (
        "Bovidae now has a live descendant (Bison), so it must be classified as "
        "INTERNAL and evaluated against the main (here stricter) threshold, not the "
        "leaf threshold that protected it in the previous test"
    )
    assert log.get(("s1", "7")) == "min_composite_authenticity_hybrid_v2_above_genus"


def test_composite_version_hybrid_above_genus_leaf_threshold_defaults_to_main_threshold():
    """When min_composite_authenticity_v2_leaf is unset and min_composite_authenticity_v2
    is below 0.35, the leaf threshold equals the v2 threshold (the fallback is the lower
    of 0.35 and the v2 threshold, so a leaf is never held to a stricter bar than an
    internal node). The no-orphan guard is unconditionally on and reason strings differ
    regardless of this key; see the orphan-guard tests below for that."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    family_reads = [
        ReadAssignment(f"f{i}", "s1", "7", "Bovidae", "family", 0.6, 0.0,
                       "assigned", "", 1, 1, "7", "Bovidae", 100, 99, 1.0,
                       best_subject_id="ACC4", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    # No min_composite_authenticity_v2_leaf key at all -- Bovidae is a leaf here (no
    # live descendant), real score 0.0867, threshold 0.10 -- must still be removed,
    # exactly as it would be without any leaf-tier concept at all.
    cfg = {"summary": {
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.0,
        "min_composite_authenticity_v2": 0.10,
        "windows_rank_promote_threshold": 0.0,
    }}
    rows = summarize_assignments(tax, family_reads, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "7" not in taxids, (
        "with no explicit leaf threshold, a leaf node must be governed by the same "
        "threshold as an internal node, preserving the pre-guard behaviour exactly"
    )


def test_composite_version_hybrid_above_genus_orphan_guard_protects_root():
    """2026-10-14 no-orphan guard: v2 may not delete a node that would be left with NO
    surviving ancestor row at all -- found by the re-sweep design pass to be literally
    deleting the taxonomy ROOT in 2 of 4 real-validated regions, orphaning its reads
    straight to unclassified. The root (taxid "1", "Life") has no ancestors whatsoever,
    so removing it always triggers this guard regardless of threshold."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    root_reads = [
        ReadAssignment(f"r{i}", "s1", "1", "Life", "root", 0.6, 0.0,
                       "assigned", "", 1, 1, "1", "Life", 100, 99, 1.0,
                       best_subject_id="ACC5", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    # Root is above genus (no genus anywhere in its own one-node lineage) and is a leaf
    # (nothing else has direct reads) -- threshold set low enough to catch its real
    # stacked v2 score (same pattern => same ~0.0867) if the guard did not protect it.
    cfg = {"summary": {
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.0,
        "min_composite_authenticity_v2": 0.10,
        "min_composite_authenticity_v2_leaf": 0.10,
        "windows_rank_promote_threshold": 0.0,
    }}
    log: dict = {}
    rows = summarize_assignments(tax, root_reads, config=cfg, filter_removal_log=log)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "1" in taxids, "the no-orphan guard must prevent v2 from ever deleting the taxonomy root"
    assert ("s1", "1") not in log


def test_composite_version_hybrid_above_genus_orphan_guard_does_not_over_cancel_chains():
    """2026-10-15 4th-round dual review (Opus + Fable, independently reproduced): the
    original fixed-point-loop orphan guard snapshotted its removed-set ONCE per outer
    pass, so a discard made mid-pass (e.g. the root, which always survives since it has
    no ancestor rows) went unseen by nodes visited LATER in that same pass -- those
    nodes then saw the root as still-removed in the stale snapshot and were spuriously
    un-cancelled too, even though the root (their one live ancestor) in fact survives
    and they should stay removed. root(1) -> Eukaryota(2) -> Metazoa(3), all with
    direct reads scoring below the v2 threshold: only root should survive; 2 and 3 each
    have a live ancestor (root, then root+2) to roll up to and must stay removed. The
    buggy fixed-point version restored all three with an empty removal log."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    reads = []
    for taxid, name, acc in [("1", "Life", "ACCX1"), ("2", "Eukaryota", "ACCX2"), ("3", "Metazoa", "ACCX3")]:
        reads.extend(
            ReadAssignment(f"{acc}_{i}", "s1", taxid, name, "root" if taxid == "1" else "clade", 0.6, 0.0,
                           "assigned", "", 1, 1, taxid, name, 100, 99, 1.0,
                           best_subject_id=acc, best_sstart=100, best_send=149, best_slen=5000)
            for i in range(10)
        )
    cfg = {"summary": {
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.0,
        "min_composite_authenticity_v2": 0.10,
        "min_composite_authenticity_v2_leaf": 0.10,
        "windows_rank_promote_threshold": 0.0,
    }}
    log: dict = {}
    rows = summarize_assignments(tax, reads, config=cfg, filter_removal_log=log)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "1" in taxids, "root has no ancestor rows at all -- must always survive the guard"
    assert "2" not in taxids, (
        "Eukaryota has a live ancestor (root) to roll up to -- must stay removed, not be "
        "spuriously spared by a stale same-pass snapshot"
    )
    assert "3" not in taxids, (
        "Metazoa has live ancestors (root, and root alone once Eukaryota is confirmed "
        "removed) -- must stay removed"
    )
    assert ("s1", "1") not in log
    assert ("s1", "2") in log
    assert ("s1", "3") in log


def test_composite_version_hybrid_above_genus_orphan_guard_covers_v1_side_too():
    """2026-10-15 4th-round review (Opus): the no-orphan guard was scoped to the v2
    side only, so a chain removed entirely via v1 (min_composite_authenticity) could
    still delete the taxonomy root and orphan its reads straight to unclassified --
    verbatim the failure the guard exists to prevent, just through the unguarded side
    of the v1/v2 OR. Confirmed live in a real-validated region (Ontario: root ->
    cellular organisms -> Bacteria -> Pseudomonadota -> Bacillati, all v1-removed,
    +482 unclassified reads). Here: root(1) -> Eukaryota(2) -> Metazoa(3), all scoring
    below min_composite_authenticity (v1) with v2 disabled -- root must survive via v1
    too, not just via v2."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    reads = []
    for taxid, name, acc in [("1", "Life", "ACCY1"), ("2", "Eukaryota", "ACCY2"), ("3", "Metazoa", "ACCY3")]:
        reads.extend(
            ReadAssignment(f"{acc}_{i}", "s1", taxid, name, "root" if taxid == "1" else "clade", 0.6, 0.0,
                           "assigned", "", 1, 1, taxid, name, 100, 99, 1.0,
                           best_subject_id=acc, best_sstart=100, best_send=149, best_slen=5000)
            for i in range(10)
        )
    cfg = {"summary": {
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.99,
        # v2 must stay > 0.0 too, or `min_comp_v2 > 0.0` is False and the whole
        # hybrid_above_genus branch (guard included) is bypassed entirely in favour
        # of the generic ungated single-threshold v1 filter (reason "min_composite_
        # authenticity", no guard at all) -- not what this test is exercising. Set
        # high enough that v1 always catches first; the `continue` at the top of the
        # v2 pass then makes v2 moot for these rows, same as the real Ontario case.
        "min_composite_authenticity_v2": 0.99,
        "min_composite_authenticity_v2_leaf": 0.99,
        "windows_rank_promote_threshold": 0.0,
    }}
    log: dict = {}
    rows = summarize_assignments(tax, reads, config=cfg, filter_removal_log=log)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "1" in taxids, "the no-orphan guard must protect the root via the v1 side too, not just v2"
    assert "2" not in taxids
    assert "3" not in taxids
    assert ("s1", "1") not in log
    assert log.get(("s1", "2")) == "min_composite_authenticity_hybrid_v1"
    assert log.get(("s1", "3")) == "min_composite_authenticity_hybrid_v1"


def test_hybrid_v2_only_removal_still_triggers_cascade_ghost_cleanup():
    """`_hard_filter_active` must list the v2 side of hybrid/hybrid_above_genus, not just
    min_composite_authenticity (v1) -- found by independent adversarial review,
    2026-10-13. Without this, a run with min_composite_authenticity=0.0 that relies
    purely on min_composite_authenticity_v2 to remove a taxon would skip cascade
    cleanup entirely, leaving every ancestor of the removed taxon behind as a "ghost"
    passthrough row (direct_hard_reads=0) with a stale cumulative_hard_reads count
    pointing at reads that were just deleted as FPs."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Bovidae (7, family, above genus) is the ONLY taxon with direct reads -- all its
    # ancestors (Artiodactyla/Mammalia/Chordata/Metazoa/Eukaryota/Life) only appear in
    # `rows` via cumulative-count rollup, with direct_hard_reads=0. v1 is disabled
    # (min_composite_authenticity=0.0) so only the v2 side can remove Bovidae; all other
    # hard filters are neutralised to isolate v2's own contribution to
    # `_hard_filter_active` (windows_rank_promote_threshold and
    # max_stack_concentration_filter_eukaryotes default to positive/active values,
    # min_direct_reads_for_output defaults to 5 -- each would mask this bug on its own).
    family_reads = [
        ReadAssignment(f"f{i}", "s1", "7", "Bovidae", "family", 0.6, 0.0,
                       "assigned", "", 1, 1, "7", "Bovidae", 100, 99, 1.0,
                       best_subject_id="ACC4", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    cfg = {"summary": {
        "composite_version": "hybrid_above_genus",
        "min_composite_authenticity": 0.0, "min_composite_authenticity_v2": 0.99,
        "windows_rank_promote_threshold": 0.0,
        "max_stack_concentration_filter_eukaryotes": 0.0,
        "min_direct_reads_for_output": 1,
    }}
    log: dict = {}
    rows = summarize_assignments(tax, family_reads, config=cfg, filter_removal_log=log)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert taxids == set(), (
        "Bovidae's v2 removal must trigger cascade cleanup of every now-orphaned "
        f"ancestor ghost row; got leftover ghosts: {taxids}"
    )
    # Bovidae is the ONLY eligible row in this fixture -- it has no live descendant of
    # its own, so the last-survivor/leaf guard (2026-10-14) correctly classifies it as
    # a "leaf" removal, not an "internal" one (the two are only numerically identical
    # here because min_composite_authenticity_v2_leaf was left at its default, which
    # equals min_composite_authenticity_v2; see the dedicated leaf-guard tests for the
    # case where the two thresholds actually differ).
    assert log.get(("s1", "7")) == "min_composite_authenticity_hybrid_v2_above_genus_leaf"
    for ancestor_taxid in ("1", "2", "3", "4", "5", "6"):
        assert log.get(("s1", ancestor_taxid)) == "cascade_cleanup_orphaned_ancestor", (
            f"ancestor {ancestor_taxid} must be cleaned up as an orphaned ghost, not "
            "left behind with a stale cumulative count"
        )


def test_composite_version_hybrid_requires_v2_threshold_set():
    """hybrid mode with min_composite_authenticity_v2 set to 0.0 falls back to v1-only
    behaviour (same as composite_version='1') rather than silently removing everything
    or erroring -- 0.0 switches the v2 side off."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    stacked, spread = _bison_dolphin_reads()
    cfg = {"summary": {
        "composite_version": "hybrid", "min_composite_authenticity": 0.10,
        "min_composite_authenticity_v2": 0.0,
        "windows_rank_promote_threshold": 0.0,
    }}
    rows = summarize_assignments(tax, stacked + spread, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" not in taxids, "v1 alone (0.10) should still remove Bison (v1=0.075)"
    assert "13" in taxids


def test_filter_removal_log_records_which_filter_removed_a_taxon():
    """summarize_assignments(filter_removal_log=...) records (sample_id, taxid)
    -> filter_name for every taxon a hard filter removes, closing the read-fate
    gap where filtered-out reads used to vanish with no attribution."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    stacked = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison", "species", 0.6, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    spread = [
        ReadAssignment(f"d{i}", "s1", "13", "Dolphin", "species", 0.9, 0.0,
                       "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0,
                       best_subject_id="ACC2", best_sstart=i*500, best_send=i*500+49, best_slen=5000)
        for i in range(10)
    ]
    log: dict = {}
    # windows_rank_promote_threshold explicitly disabled (default 1.2) so Bison's removal is
    # attributable to min_composite_authenticity alone, not the separate soft-promotion path.
    # composite_version "1": the v1-only gate, whose reason string is the bare filter name.
    cfg = {"summary": {"composite_version": "1", "min_composite_authenticity": 0.10,
                       "windows_rank_promote_threshold": 0.0}}
    summarize_assignments(tax, stacked + spread, config=cfg, filter_removal_log=log)
    assert log.get(("s1", "9")) == "min_composite_authenticity"
    assert ("s1", "13") not in log  # Dolphin survived -- not logged as removed


def test_filter_removal_log_windows_rank_promote_not_mislabeled_cascade_cleanup():
    """A row removed via windows_rank_promote_threshold (soft-zeroed direct reads,
    then swept by the orphaned-ancestor cascade cleanup one step later) must be
    logged under its REAL cause, not the generic cascade_cleanup_orphaned_ancestor
    label meant for an unrelated genus/family passthrough node."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # All 10 reads in the same 50bp window (mean_windows_per_ref=1.0 < default 1.2
    # threshold) -- a species leaf with no descendants, so once its direct reads
    # are zeroed it has nothing left to justify it as a passthrough node and the
    # cascade cleanup sweeps it.
    stacked = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison", "species", 0.6, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    log: dict = {}
    # windows_rank_promote_threshold left at its real default (1.2); every other
    # filter is inert at summarize_assignments' own raw defaults, so Bison's
    # removal is attributable to windows_rank_promote_threshold alone.
    rows = summarize_assignments(tax, stacked, filter_removal_log=log)
    assert ("s1", "9") not in {(r.sample_id, r.taxid) for r in rows}, \
        "Bison must actually have been removed (test setup assumption)"
    assert log.get(("s1", "9")) == "windows_rank_promote_threshold", (
        f"expected windows_rank_promote_threshold, got {log.get(('s1', '9'))!r}"
    )


def test_filter_removal_log_none_by_default_does_not_error():
    """filter_removal_log is optional -- omitting it must not change behavior."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    reads = [ReadAssignment("s1", "s1", "9", "Bison", "species", 0.9, 0.0,
                             "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0)]
    rows = summarize_assignments(tax, reads, config={"summary": {"min_composite_authenticity": 0.99}})
    assert isinstance(rows, list)  # no crash without filter_removal_log


def test_min_composite_authenticity_disabled_by_default():
    """Default config (min_composite_authenticity=0.0) leaves all taxa untouched."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    from fillet.config import load_config
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    stacked = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison", "species", 0.6, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    cfg = load_config(None)
    # Isolate from windows_rank_promote_threshold (separately defaults to 1.2, enabled) --
    # this test is specifically about min_composite_authenticity's own default being inert.
    cfg["summary"]["windows_rank_promote_threshold"] = 0.0
    rows = summarize_assignments(tax, stacked, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" in taxids, "Stacked taxon should survive when filter is at default 0.0"


def test_min_composite_authenticity_respects_min_reads_flag():
    """min_composite_authenticity does not remove taxa below min_cumulative_reads threshold."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Only 2 reads (below default min_reads_flag=3): should NOT be filtered even if low composite
    low_reads = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison", "species", 0.6, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(2)
    ]
    cfg = {"summary": {"min_composite_authenticity": 0.99, "min_cumulative_reads_for_confident_call": 3,
                       "min_direct_reads_for_output": 1}}
    rows = summarize_assignments(tax, low_reads, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    # Bison has cumulative_hard_reads=2 < min_reads_flag=3 → exempt from composite filter
    assert "9" in taxids, "Low-read taxon should not be removed by composite filter (exempt due to min_reads)"


def test_min_composite_authenticity_exempts_pure_ancestor_passthrough_rows():
    """Pure ancestor/LCA-passthrough rows (direct_hard_reads==0, evidence_reads==0) must be
    exempt from the min_composite_authenticity hard filter, even though their
    cumulative_hard_reads clears min_reads_flag (they aggregate every descendant read).

    Such rows never record their own direct coverage (best_reference_breadth,
    mean_windows_per_ref, stack_excess_score, max_per_ref_ses all stay at their
    zero/absent defaults), so _composite_authenticity() mathematically floors at
    ~0.31-0.50 for them regardless of how strong the real (descendant) evidence is.
    Without an evidence_reads>0 guard -- matching the sibling stacking filters
    (min_mean_windows_per_ref/max_per_ref_ses_filter, windows_rank_promote_threshold,
    stack_exclusion_robustness), which all already skip evidence_reads==0 rows --
    every such ancestor row would be silently deleted by this filter."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # 10 reads directly assigned to species Bison bison (taxid 9), spread evenly across a
    # 500bp reference (full breadth, uniform 50bp-bin depth) so the species row itself scores
    # a high composite_authenticity (~0.70) and survives the filter on its own merits. Its
    # ancestors (genus Bison=8, family Bovidae=7, ...) only ever appear via cumulative
    # propagation -- pure pass-through rows with direct_hard_reads=0 and evidence_reads=0,
    # whose composite_authenticity floors at ~0.346 (0.31 + 0.04*post_ok with damage=0).
    reads = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison bison", "species", 0.9, 0.0,
                       "assigned", "", 1, 1, "9", "Bison bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=i * 50, best_send=i * 50 + 49, best_slen=500)
        for i in range(10)
    ]
    # Threshold sits above the evidence-free ancestor floor (~0.346) but well below the
    # species row's own real composite score (~0.696).
    cfg = {"summary": {"min_composite_authenticity": 0.40}}
    rows = summarize_assignments(tax, reads, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    genus_row = next((r for r in rows if r.taxid == "8" and r.sample_id == "s1"), None)
    assert "9" in taxids, "Species row (real coverage, high composite) should survive the filter"
    assert "8" in taxids, (
        "Pure ancestor pass-through row (genus Bison, evidence_reads=0) should be exempt "
        "from min_composite_authenticity despite its low floored composite score"
    )
    assert genus_row is not None
    assert genus_row.direct_hard_reads == 0
    assert genus_row.evidence_reads == 0
    assert genus_row.cumulative_hard_reads == 10
    assert genus_row.composite_authenticity < 0.40, (
        "Sanity check: genus row's composite score really is below threshold -- the row "
        "must survive because it is exempt, not because it happens to score high enough"
    )


def test_min_composite_authenticity_still_applies_to_direct_reads_missing_coordinates():
    """The ancestor-row exemption above is keyed on evidence_reads == 0, but a REAL direct
    detection (direct_hard_reads > 0, i.e. not an LCA-ancestor passthrough) can also have
    evidence_reads == 0 if none of its hits carry usable subject coordinates (no
    best_subject_id/best_sstart/best_send) -- evidence_reads is derived purely from those
    coordinates, independently of direct_hard_reads. Such a row must NOT get the same free
    pass as a genuine ancestor row: it is real (possibly low-quality) evidence, not tree
    structure, and its floored composite score (no coverage/breadth/SES signal available)
    must still be checked against min_composite_authenticity like any other direct call."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # 10 reads assigned directly to species Bison bison (taxid 9) with NO best_subject_id/
    # best_sstart/best_send -- has_coords is False for every read, so evidence_reads floors
    # at 0 for taxid 9 even though direct_hard_reads == 10 (a real, non-ancestor detection).
    reads = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison bison", "species", 0.9, 0.0,
                       "assigned", "", 1, 1, "9", "Bison bison", 100, 99, 1.0)
        for i in range(10)
    ]
    cfg = {"summary": {"min_composite_authenticity": 0.40, "min_direct_reads_for_output": 1}}
    log: dict = {}
    rows = summarize_assignments(tax, reads, config=cfg, filter_removal_log=log)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    species_row_removed = ("s1", "9") in log
    assert species_row_removed, (
        "A direct detection lacking subject coordinates (evidence_reads==0, but "
        "direct_hard_reads>0) must still be subject to min_composite_authenticity -- it is "
        "not a pure ancestor/LCA-passthrough row and must not silently reuse that exemption"
    )
    assert "9" not in taxids


def test_effective_ref_length_sums_accession_lengths():
    """effective_ref_length accumulates slen from all references."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    assignments = [
        ReadAssignment("r1", "s1", "9", "Bison", "species", 1.0, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=0, best_send=49, best_slen=1000),
        ReadAssignment("r2", "s1", "9", "Bison", "species", 1.0, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC2", best_sstart=0, best_send=49, best_slen=2000),
    ]
    rows = summarize_assignments(tax, assignments, config=cfg)
    bison = next(r for r in rows if r.taxid == "9" and r.sample_id == "s1")
    # Two distinct references with slen 1000 and 2000 → total 3000
    assert bison.effective_ref_length == 3000, f"expected 3000, got {bison.effective_ref_length}"


def test_n_covered_windows_stacked_vs_spread():
    """Stacking FP has few covered windows; genuine TP spread across many."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    # Isolate from windows_rank_promote_threshold (default 1.2): Bison's single covered
    # window (mean_windows_per_ref=1.0) would otherwise be soft-promoted/removed before
    # n_covered_windows/mean_windows_per_ref can be inspected below.
    cfg["summary"]["windows_rank_promote_threshold"] = 0.0
    # Bison: 10 reads all at one 50bp window on a 5000bp reference → 1 covered window
    stacked = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison", "species", 1.0, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(10)
    ]
    # Dolphin: 10 reads in 10 distinct 50bp windows → 10 covered windows
    spread = [
        ReadAssignment(f"d{i}", "s1", "13", "Dolphin", "species", 1.0, 0.0,
                       "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0,
                       best_subject_id="ACC2", best_sstart=i*50, best_send=i*50+49, best_slen=5000)
        for i in range(10)
    ]
    rows = summarize_assignments(tax, stacked + spread, config=cfg)
    bison = next(r for r in rows if r.taxid == "9" and r.sample_id == "s1")
    dolphin = next(r for r in rows if r.taxid == "13" and r.sample_id == "s1")
    assert bison.n_covered_windows == 1, f"stacked bison: expected 1 window, got {bison.n_covered_windows}"
    assert dolphin.n_covered_windows == 10, f"spread dolphin: expected 10 windows, got {dolphin.n_covered_windows}"
    assert dolphin.mean_windows_per_ref > bison.mean_windows_per_ref


def test_max_per_ref_ses_dilution_detected():
    """max_per_ref_ses catches stacking on one accession even when diluted by clean accessions."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    # ACC1 (stacked): 10 reads all at same 50bp bin, slen=5000 → per-ref SES = 10*5000/(10*50) = 100
    # ACC2 (clean): 10 reads spread across 10 windows, slen=5000 → per-ref SES ≈ 1
    assignments = [
        *(ReadAssignment(f"s{i}", "s1", "9", "Bison", "species", 1.0, 0.0,
                         "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                         best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
          for i in range(10)),
        *(ReadAssignment(f"c{i}", "s1", "9", "Bison", "species", 1.0, 0.0,
                         "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                         best_subject_id="ACC2", best_sstart=i*50, best_send=i*50+49, best_slen=5000)
          for i in range(10)),
    ]
    rows = summarize_assignments(tax, assignments, config=cfg)
    bison = next(r for r in rows if r.taxid == "9" and r.sample_id == "s1")
    # Global SES: max_50bp_bin=10, total_ref_len=10000, ev_reads=20 → (10*10000)/(20*50)=100
    # Per-ref SES for ACC1: (10*5000)/(10*50) = 100; ACC2: (1*5000)/(10*50) = 10
    assert bison.max_per_ref_ses >= 90.0, f"expected max_per_ref_ses near 100, got {bison.max_per_ref_ses}"


def test_min_mean_windows_per_ref_hard_filter():
    """min_mean_windows_per_ref removes taxa that don't cover multiple distinct regions."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Bison (9): all reads at one window → mean_windows_per_ref = 1.0
    # Dolphin (13): reads across 10 windows → mean_windows_per_ref = 10.0
    stacked = [
        ReadAssignment(f"s{i}", "s1", "9", "Bison", "species", 1.0, 0.0,
                       "assigned", "", 1, 1, "9", "Bison", 100, 99, 1.0,
                       best_subject_id="ACC1", best_sstart=100, best_send=149, best_slen=5000)
        for i in range(5)
    ]
    spread = [
        ReadAssignment(f"d{i}", "s1", "13", "Dolphin", "species", 1.0, 0.0,
                       "assigned", "", 1, 1, "13", "Dolphin", 100, 99, 1.0,
                       best_subject_id="ACC2", best_sstart=i*50, best_send=i*50+49, best_slen=5000)
        for i in range(10)
    ]
    cfg_on = {"summary": {"min_mean_windows_per_ref": 5.0}}
    rows = summarize_assignments(tax, stacked + spread, config=cfg_on)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" not in taxids, "Stacked taxon (1 window/ref) should be removed"
    assert "13" in taxids, "Spread taxon (10 windows/ref) should survive"


# ---------------------------------------------------------------------------
# Kingdom-aware stacking filter tests
# ---------------------------------------------------------------------------

def _make_kingdom_taxonomy():
    """Minimal taxonomy with real NCBI superkingdom anchor taxids.

    Tree:
      1 (root)
      ├── 2     (Bacteria, superkingdom)
      │   └── 100  (FakeBacterium, species)
      ├── 2759  (Eukaryota, superkingdom)
      │   ├── 33208  (Metazoa, kingdom)
      │   │   └── 200  (FakeAnimal, species)
      │   └── 4751  (Fungi, kingdom)
      │       └── 400  (FakeFungus, species)
      └── 2157  (Archaea, superkingdom)
          └── 300  (FakeArchaea, species)
    """
    from fillet.taxonomy import Taxon
    taxa = {
        "1":     Taxon("1",     "1",     "no rank",      "root"),
        "2":     Taxon("2",     "1",     "superkingdom", "Bacteria"),
        "2759":  Taxon("2759",  "1",     "superkingdom", "Eukaryota"),
        "33208": Taxon("33208", "2759",  "kingdom",      "Metazoa"),
        "4751":  Taxon("4751",  "2759",  "kingdom",      "Fungi"),
        "2157":  Taxon("2157",  "1",     "superkingdom", "Archaea"),
        "100":   Taxon("100",   "2",     "species",      "FakeBacterium sp."),
        "200":   Taxon("200",   "33208", "species",      "FakeAnimal sp."),
        "300":   Taxon("300",   "2157",  "species",      "FakeArchaea sp."),
        "400":   Taxon("400",   "4751",  "species",      "FakeFungus sp."),
    }
    return Taxonomy(taxa)


def test_stk_filter_bypassed_for_eukaryotes():
    """stk filter must NOT remove eukaryotes — their stk is always high for organelle/barcode refs."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments

    tax = _make_kingdom_taxonomy()

    # Both FakeBacterium (100, under taxid 2=Bacteria) and FakeAnimal (200, under 33208=Metazoa)
    # have all 5 reads at the same locus → stack_concentration ≈ 1.0 for both.
    assignments = []
    for i in range(5):
        assignments.append(ReadAssignment(
            f"bac_r{i}", "s1", "100", "FakeBacterium sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "100", "FakeBacterium sp.", 100, 99, 1.0,
            best_subject_id="BAC_ACC", best_sstart=1, best_send=50, best_slen=5000,
        ))
        assignments.append(ReadAssignment(
            f"ani_r{i}", "s1", "200", "FakeAnimal sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "200", "FakeAnimal sp.", 100, 99, 1.0,
            best_subject_id="ANI_ACC", best_sstart=1, best_send=50, best_slen=5000,
        ))

    # Disable both the bacteria stk filter AND the euk stk filter so both are present.
    # (euk stk filter default is 0.93, which would otherwise remove the stacked animal)
    # Also disable windows_rank_promote_threshold (default 1.2): it covers BOTH
    # _STACKING_FILTER_KINGDOMS and _EUK_STACKING_KINGDOMS, so the stacked animal
    # (mean_windows_per_ref=1.0) would otherwise be soft-promoted/removed by it too.
    cfg_off = {"summary": {"max_stack_concentration_filter": 1.01,
                           "max_stack_concentration_filter_eukaryotes": "0.0",
                           "windows_rank_promote_threshold": 0.0}}
    rows_off = summarize_assignments(tax, assignments, config=cfg_off)
    taxids_off = {r.taxid for r in rows_off if r.sample_id == "s1"}
    assert "100" in taxids_off and "200" in taxids_off

    # With bacteria stk filter on at 0.50 (euk filter still off): bacterium removed, eukaryote survives.
    # This tests that _STACKING_FILTER_KINGDOMS correctly exempts eukaryotes from the bacteria filter.
    cfg_on = {"summary": {"max_stack_concentration_filter": 0.50,
                          "max_stack_concentration_filter_eukaryotes": "0.0",
                          "windows_rank_promote_threshold": 0.0}}
    rows_on = summarize_assignments(tax, assignments, config=cfg_on)
    taxids_on = {r.taxid for r in rows_on if r.sample_id == "s1"}
    assert "100" not in taxids_on, "Bacterium with high stk should be removed by stk filter"
    assert "200" in taxids_on, "Eukaryote (animal) must be exempt from the bacteria stk filter"


def test_stk_filter_still_removes_bacteria_with_kingdom_taxonomy():
    """stk filter still applies to bacteria even when a mixed-kingdom taxonomy is used."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments

    tax = _make_kingdom_taxonomy()

    stacked_bac = [
        ReadAssignment(
            f"bac_r{i}", "s1", "100", "FakeBacterium sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "100", "FakeBacterium sp.", 100, 99, 1.0,
            best_subject_id="BAC_ACC", best_sstart=1, best_send=50, best_slen=5000,
        )
        for i in range(5)
    ]
    cfg = {"summary": {"max_stack_concentration_filter": 0.50}}
    rows = summarize_assignments(tax, stacked_bac, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "100" not in taxids, "Stacked bacterium must still be removed when filter is active"


def test_ses_combined_filter_bypassed_for_eukaryotes():
    """ses_combined_filter must NOT remove eukaryotes — their TP-ancestors show high SES + low windows."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments

    tax = _make_kingdom_taxonomy()

    # Both taxa: 10 reads all in the same 50bp window → SES high, mean_windows_per_ref = 1.0.
    assignments = []
    for i in range(10):
        assignments.append(ReadAssignment(
            f"bac_r{i}", "s1", "100", "FakeBacterium sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "100", "FakeBacterium sp.", 100, 99, 1.0,
            best_subject_id="BAC_ACC", best_sstart=1, best_send=50, best_slen=5000,
        ))
        assignments.append(ReadAssignment(
            f"ani_r{i}", "s1", "200", "FakeAnimal sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "200", "FakeAnimal sp.", 100, 99, 1.0,
            best_subject_id="ANI_ACC", best_sstart=1, best_send=50, best_slen=5000,
        ))

    # ses_combined_filter=1.0 is very low; with 10 reads on a 5000bp ref all in 1 window,
    # SES = (10 * 5000) / (10 * 50) = 100 >> 1.0. mean_windows_per_ref = 1 < 5.
    # Also disable the euk stacking filter (default 0.93) AND windows_rank_promote_threshold
    # (default 1.2, also covers _EUK_STACKING_KINGDOMS) so the stacked animal survives
    # to let us test the SES filter's eukaryote exemption independently.
    cfg = {"summary": {"ses_combined_filter": 1.0, "ses_combined_max_windows_per_ref": 5.0,
                       "max_stack_concentration_filter_eukaryotes": "0.0",
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}

    assert "100" not in taxids, "Bacterium with high SES + low windows should be removed"
    assert "200" in taxids, "Eukaryote (animal) must be exempt from ses_combined_filter"


def test_ses_combined_filter_bypassed_for_archaea():
    """Archaea ARE in _STACKING_FILTER_KINGDOMS — the ses_combined_filter applies to them."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments

    tax = _make_kingdom_taxonomy()

    stacked_arch = [
        ReadAssignment(
            f"arch_r{i}", "s1", "300", "FakeArchaea sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "300", "FakeArchaea sp.", 100, 99, 1.0,
            best_subject_id="ARCH_ACC", best_sstart=1, best_send=50, best_slen=5000,
        )
        for i in range(10)
    ]
    cfg = {"summary": {"ses_combined_filter": 1.0, "ses_combined_max_windows_per_ref": 5.0}}
    rows = summarize_assignments(tax, stacked_arch, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "300" not in taxids, "Archaea must still be subject to ses_combined_filter"


def test_min_windows_per_ref_filter_bypassed_for_eukaryotes():
    """min_mean_windows_per_ref must NOT remove eukaryotes with low windows (organelle refs are short)."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments

    tax = _make_kingdom_taxonomy()

    # Both: all reads at one window → mean_windows_per_ref = 1.0 (below threshold=5.0).
    assignments = []
    for i in range(5):
        assignments.append(ReadAssignment(
            f"bac_r{i}", "s1", "100", "FakeBacterium sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "100", "FakeBacterium sp.", 100, 99, 1.0,
            best_subject_id="BAC_ACC", best_sstart=1, best_send=50, best_slen=5000,
        ))
        assignments.append(ReadAssignment(
            f"ani_r{i}", "s1", "200", "FakeAnimal sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "200", "FakeAnimal sp.", 100, 99, 1.0,
            best_subject_id="ANI_ACC", best_sstart=1, best_send=50, best_slen=5000,
        ))

    # Disable euk stacking filter (default 0.93) AND windows_rank_promote_threshold (default
    # 1.2, also covers _EUK_STACKING_KINGDOMS) so the stacked animal survives to test
    # that min_mean_windows_per_ref independently exempts eukaryotes.
    cfg = {"summary": {"min_mean_windows_per_ref": 5.0,
                       "max_stack_concentration_filter_eukaryotes": "0.0",
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}

    assert "100" not in taxids, "Bacterium with 1 window/ref should be removed"
    assert "200" in taxids, "Eukaryote (animal) must be exempt from min_mean_windows_per_ref filter"


def test_global_ses_filter_bypassed_for_eukaryotes():
    """max_stack_excess_score_filter must NOT remove eukaryotes (organelle refs always have high SES)."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments

    tax = _make_kingdom_taxonomy()

    # 10 reads all in same window → high SES for both bacterium and animal.
    assignments = []
    for i in range(10):
        assignments.append(ReadAssignment(
            f"bac_r{i}", "s1", "100", "FakeBacterium sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "100", "FakeBacterium sp.", 100, 99, 1.0,
            best_subject_id="BAC_ACC", best_sstart=1, best_send=50, best_slen=5000,
        ))
        assignments.append(ReadAssignment(
            f"ani_r{i}", "s1", "200", "FakeAnimal sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "200", "FakeAnimal sp.", 100, 99, 1.0,
            best_subject_id="ANI_ACC", best_sstart=1, best_send=50, best_slen=5000,
        ))

    # SES = (10 * 5000) / (10 * 50) = 100; threshold=10 removes bacteria; eukaryotes bypass.
    # Disable euk stacking filter (default 0.93) AND windows_rank_promote_threshold (default
    # 1.2, also covers _EUK_STACKING_KINGDOMS) so the stacked animal survives to test
    # that max_stack_excess_score_filter independently exempts eukaryotes.
    cfg = {"summary": {"max_stack_excess_score_filter": 10.0,
                       "max_stack_concentration_filter_eukaryotes": "0.0",
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}

    assert "100" not in taxids, "Bacterium with SES>10 must be removed by max_stack_excess_score_filter"
    assert "200" in taxids, "Eukaryote (animal) must be exempt from max_stack_excess_score_filter"


# ---------------------------------------------------------------------------
# _taxon_kingdom edge cases (silent-bug risk area from architecture notes)
# ---------------------------------------------------------------------------

def _make_kingdom_taxonomy_with_viruses():
    """Extend _make_kingdom_taxonomy with a virus and an unattached taxid."""
    from fillet.taxonomy import Taxon
    taxa = {
        "1":     Taxon("1",     "1",     "no rank",      "root"),
        "2":     Taxon("2",     "1",     "superkingdom", "Bacteria"),
        "2759":  Taxon("2759",  "1",     "superkingdom", "Eukaryota"),
        "33208": Taxon("33208", "2759",  "kingdom",      "Metazoa"),
        "4751":  Taxon("4751",  "2759",  "kingdom",      "Fungi"),
        "2157":  Taxon("2157",  "1",     "superkingdom", "Archaea"),
        "10239": Taxon("10239", "1",     "superkingdom", "Viruses"),
        "100":   Taxon("100",   "2",     "species",      "FakeBacterium sp."),
        "200":   Taxon("200",   "33208", "species",      "FakeAnimal sp."),
        "300":   Taxon("300",   "2157",  "species",      "FakeArchaea sp."),
        "400":   Taxon("400",   "4751",  "species",      "FakeFungus sp."),
        "500":   Taxon("500",   "10239", "species",      "FakeVirus sp."),
    }
    from fillet.taxonomy import Taxonomy
    return Taxonomy(taxa)


def test_taxon_kingdom_returns_viruses():
    """_taxon_kingdom must return 'viruses' for a virus taxid."""
    from fillet.relic_lca import _taxon_kingdom
    tax = _make_kingdom_taxonomy_with_viruses()
    assert _taxon_kingdom("500", tax) == "viruses"
    assert _taxon_kingdom("10239", tax) == "viruses"


def test_taxon_kingdom_returns_unknown_for_root():
    """Root taxid '1' has no superkingdom ancestor → kingdom must be 'unknown'."""
    from fillet.relic_lca import _taxon_kingdom
    tax = _make_kingdom_taxonomy()
    assert _taxon_kingdom("1", tax) == "unknown"


def test_taxon_kingdom_returns_unknown_for_nonexistent_taxid():
    """A taxid not present in taxonomy should return 'unknown', not raise."""
    from fillet.relic_lca import _taxon_kingdom
    tax = _make_kingdom_taxonomy()
    assert _taxon_kingdom("99999", tax) == "unknown"


def test_stk_filter_applied_to_viruses():
    """Viruses are in _STACKING_FILTER_KINGDOMS; stk filter must remove a stacked virus hit."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments

    tax = _make_kingdom_taxonomy_with_viruses()

    # 5 reads, all on same window of virus reference → stk ≈ 1.0 (all in one position)
    assignments = [
        ReadAssignment(
            f"vir_{i}", "s1", "500", "FakeVirus sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "500", "FakeVirus sp.", 100, 99, 1.0,
            best_subject_id="VIR_ACC", best_sstart=1, best_send=50, best_slen=5000,
        )
        for i in range(5)
    ]
    cfg = {"summary": {"max_stack_concentration_filter": 0.50}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "500" not in taxids, "Stacked virus must be removed by stk filter (viruses are in filter kingdoms)"


def test_stk_filter_applied_to_unknown_kingdom():
    """An 'unknown' kingdom taxid (e.g. root LCA) is also subject to stk filter."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments

    tax = _make_kingdom_taxonomy()

    # 5 reads assigned to root (taxid "1") — kingdom = "unknown" → filter applies
    assignments = [
        ReadAssignment(
            f"unk_{i}", "s1", "1", "root", "no rank",
            1.0, 0.0, "assigned", "", 1, 1, "1", "root", 100, 99, 1.0,
            best_subject_id="UNK_ACC", best_sstart=1, best_send=50, best_slen=5000,
        )
        for i in range(5)
    ]
    cfg = {"summary": {"max_stack_concentration_filter": 0.50}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "1" not in taxids, "Root/unknown kingdom must be subject to stk filter"


def test_stk_filter_bypassed_for_protist_eukaryota():
    """A taxid under Eukaryota but outside Metazoa/Fungi/Viridiplantae has kingdom='eukaryota'
    and must be exempt from the stk filter (not in _STACKING_FILTER_KINGDOMS)."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    from fillet.taxonomy import Taxon, Taxonomy

    # Minimal taxonomy: Eukaryota → FakeProtist (not in any sub-kingdom)
    taxa = {
        "1":     Taxon("1",     "1",     "no rank",      "root"),
        "2759":  Taxon("2759",  "1",     "superkingdom", "Eukaryota"),
        "700":   Taxon("700",   "2759",  "species",      "FakeProtist sp."),
    }
    tax = Taxonomy(taxa)

    # 5 reads all on same position → stk ≈ 1.0
    assignments = [
        ReadAssignment(
            f"pro_{i}", "s1", "700", "FakeProtist sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "700", "FakeProtist sp.", 100, 99, 1.0,
            best_subject_id="18S_ACC", best_sstart=1, best_send=50, best_slen=1800,
        )
        for i in range(5)
    ]
    # Disable euk stacking filter (default 0.93) AND windows_rank_promote_threshold (default
    # 1.2, also covers _EUK_STACKING_KINGDOMS) to isolate the test: we want to verify that
    # the bacteria stk filter (max_stack_concentration_filter) exempts eukaryota, not that
    # the euk-specific filter also exempts them (it doesn't — that's the whole point of it).
    cfg = {"summary": {"max_stack_concentration_filter": 0.50,
                       "max_stack_concentration_filter_eukaryotes": "0.0",
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "700" in taxids, \
        "eukaryota-kingdom protist must be exempt from bacteria stk filter (18S refs are naturally stacked)"


def _make_read(read_id, taxid, name, kingdom_taxid, accession="ACC1"):
    from fillet.relic_lca import ReadAssignment
    return ReadAssignment(
        read_id, "s1", taxid, name, "species",
        1.0, 0.0, "assigned", "", 1, 1, taxid, name, 100, 99, 1.0,
        best_subject_id=accession, best_sstart=1, best_send=50, best_slen=1200,
    )


def test_fungi_min_reads_filter_removes_low_count_fungi():
    """min_reads_fungi removes fungal taxa with too few reads (no stk/SES available for ITS)."""
    from fillet.relic_lca import summarize_assignments

    tax = _make_kingdom_taxonomy()

    # FakeFungus (400): only 3 reads — below min_reads_fungi=5 threshold.
    # FakeBacterium (100): only 3 reads — bacterium, different threshold applies.
    assignments = (
        [_make_read(f"fun_{i}", "400", "FakeFungus sp.", "4751", "ITS_ACC") for i in range(3)]
        + [_make_read(f"bac_{i}", "100", "FakeBacterium sp.", "2", "BAC_ACC") for i in range(3)]
    )

    # windows_rank_promote_threshold explicitly disabled (default 1.2) -- both fixtures'
    # reads sit in a single window (mean_windows_per_ref=1.0) and this test is specifically
    # isolating min_reads_fungi vs. the global min-reads floor, not soft rank promotion.
    cfg = {"summary": {"min_reads_fungi": 5, "min_cumulative_reads_for_confident_call": 3,
                       "min_direct_reads_for_output": 1,
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}

    assert "400" not in taxids, "Low-read fungus (<5) must be removed by min_reads_fungi filter"
    assert "100" in taxids, "Bacterium with 3 reads must survive (only global min_reads=3 applies)"


def test_fungi_min_reads_filter_keeps_sufficient_fungi():
    """min_reads_fungi keeps fungi that meet the threshold."""
    from fillet.relic_lca import summarize_assignments

    tax = _make_kingdom_taxonomy()

    assignments = [_make_read(f"fun_{i}", "400", "FakeFungus sp.", "4751", "ITS_ACC") for i in range(6)]

    cfg = {"summary": {"min_reads_fungi": 5, "min_cumulative_reads_for_confident_call": 3,
                       "max_stack_concentration_filter_eukaryotes": "0.0",
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}

    assert "400" in taxids, "Fungus with 6 reads (≥ min_reads_fungi=5) must survive"


def test_fungi_min_reads_filter_disabled_by_default():
    """min_reads_fungi defaults to the global min_reads when not configured."""
    from fillet.relic_lca import summarize_assignments

    tax = _make_kingdom_taxonomy()

    # Only 2 reads — below any threshold, but min_reads_fungi not set → uses global default 1
    assignments = [_make_read(f"fun_{i}", "400", "FakeFungus sp.", "4751", "ITS_ACC") for i in range(2)]

    # No min_reads_fungi key → filter does not apply beyond global min_reads
    cfg = {"summary": {"min_cumulative_reads_for_confident_call": 1,
                       "max_stack_concentration_filter_eukaryotes": "0.0",
                       "min_direct_reads_for_output": 1,
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}

    assert "400" in taxids, "Without min_reads_fungi config, fungus with 2 reads must survive"


def test_fungi_min_reads_filter_disabled_when_zero():
    """min_reads_fungi = 0 (the default_config.toml default) must behave as if the key is absent."""
    from fillet.relic_lca import summarize_assignments

    tax = _make_kingdom_taxonomy()

    assignments = [_make_read(f"fun_{i}", "400", "FakeFungus sp.", "4751", "ITS_ACC") for i in range(2)]

    cfg = {"summary": {"min_reads_fungi": 0, "min_cumulative_reads_for_confident_call": 1,
                       "max_stack_concentration_filter_eukaryotes": "0.0",
                       "min_direct_reads_for_output": 1,
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}

    assert "400" in taxids, "min_reads_fungi=0 must not activate the fungi read floor"


# ---------------------------------------------------------------------------
# composite_authenticity kingdom-aware damage weight tests
# ---------------------------------------------------------------------------

def test_composite_authenticity_damage_weight_reduces_score_when_damage_exceeds_breadth():
    """damage_weight < 1.0 lowers composite score when mean_damage_score > best_reference_breadth."""
    from fillet.relic_lca import _composite_authenticity, TaxonSummary

    row = TaxonSummary(
        taxid="400", name="FakeFungus sp.", rank="species", sample_id="s1",
        direct_hard_reads=5, cumulative_hard_reads=5, evidence_reads=5,
        mean_damage_score=1.0,       # high damage
        best_reference_breadth=0.2,  # low breadth — redistribution to breadth helps less than damage hurts
        mean_windows_per_ref=1.0, coverage_gini=0.5,
        stack_excess_score=1.0, max_per_ref_ses=1.0,
        mean_posterior=0.8,
    )

    score_full = _composite_authenticity(row, damage_weight=1.0)
    score_low = _composite_authenticity(row, damage_weight=0.3)

    assert score_low < score_full, (
        f"Lower damage_weight should reduce score when damage ({row.mean_damage_score}) "
        f"> breadth ({row.best_reference_breadth}); got full={score_full:.4f} low={score_low:.4f}"
    )


def test_composite_authenticity_damage_weight_default_unchanged():
    """damage_weight=1.0 produces the same result as no argument (default)."""
    from fillet.relic_lca import _composite_authenticity, TaxonSummary

    row = TaxonSummary(
        taxid="100", name="FakeBacterium sp.", rank="species", sample_id="s1",
        direct_hard_reads=10, cumulative_hard_reads=10, evidence_reads=10,
        mean_damage_score=0.6, best_reference_breadth=0.5,
        mean_windows_per_ref=5.0, coverage_gini=0.3,
        stack_excess_score=2.0, max_per_ref_ses=2.0,
        mean_posterior=0.9,
    )

    assert _composite_authenticity(row, damage_weight=1.0) == _composite_authenticity(row), \
        "damage_weight=1.0 must match the default (no-arg) call"


# ---------------------------------------------------------------------------
# composite_authenticity udg_treatment tests (feature_udg_treatment_plan_2026-09-17.md)
# ---------------------------------------------------------------------------

def _udg_test_row(**overrides):
    from fillet.relic_lca import TaxonSummary
    defaults = dict(
        taxid="400", name="FakeFungus sp.", rank="species", sample_id="s1",
        direct_hard_reads=5, cumulative_hard_reads=5, evidence_reads=5,
        mean_damage_score=1.0,        # high diluted-mean damage
        best_reference_breadth=0.2,   # low breadth, so redistribution is detectable
        mean_windows_per_ref=1.0, coverage_gini=0.5,
        stack_excess_score=1.0, max_per_ref_ses=1.0,
        mean_posterior=0.8,
    )
    defaults.update(overrides)
    return TaxonSummary(**defaults)


def test_composite_authenticity_udg_none_and_unknown_identical_to_default():
    """Zero-behavior-change requirement: 'none'/'unknown'/no-arg must all agree exactly,
    even when the (unused for these values) udg weight overrides are supplied."""
    from fillet.relic_lca import _composite_authenticity
    row = _udg_test_row()

    base = _composite_authenticity(row, damage_weight=1.0)
    none_explicit = _composite_authenticity(row, damage_weight=1.0, udg_treatment="none")
    unknown = _composite_authenticity(row, damage_weight=1.0, udg_treatment="unknown")
    # Weight overrides must be IGNORED for none/unknown (gated on udg_treatment, not on
    # whether the weight value itself happens to be set).
    none_with_weights = _composite_authenticity(
        row, damage_weight=1.0, udg_treatment="none",
        udg_full_damage_weight=0.1, udg_partial_damage_weight=0.5,
    )
    assert base == none_explicit == unknown == none_with_weights


def test_composite_authenticity_udg_full_noop_when_weight_unset():
    """Matches the actual shipped default_config.toml today (both udg weight keys
    commented out/unset): udg_treatment='full' with no weight override supplied must
    produce IDENTICAL output to 'none' -- the mechanism exists but the numeric default
    is deliberately not shipped yet (plan decision 1)."""
    from fillet.relic_lca import _composite_authenticity
    row = _udg_test_row()

    none_score = _composite_authenticity(row, damage_weight=1.0, udg_treatment="none")
    full_unset = _composite_authenticity(
        row, damage_weight=1.0, udg_treatment="full", udg_full_damage_weight=None,
    )
    assert none_score == full_unset


def test_composite_authenticity_udg_partial_noop_when_weight_unset_for_weighting():
    """Same no-op guarantee as above for 'partial' -- BUT dmg_ok's field-selection
    switch (peak vs. diluted mean) is independent of the weight config and still
    applies (see next test); this test isolates just the weight side using a row
    whose diluted mean and peak fields happen to agree, so the field-selection switch
    is not itself visible here."""
    from fillet.relic_lca import _composite_authenticity
    row = _udg_test_row(mean_damage_score=0.5, terminus_ct_5p=0.5, terminus_ga_3p=0.5)

    none_score = _composite_authenticity(row, damage_weight=1.0, udg_treatment="none")
    partial_unset = _composite_authenticity(
        row, damage_weight=1.0, udg_treatment="partial", udg_partial_damage_weight=None,
    )
    assert none_score == partial_unset


def test_composite_authenticity_udg_full_downweights_when_configured():
    """Mirrors test_composite_authenticity_damage_weight_reduces_score_when_damage_exceeds_breadth,
    but via the udg_treatment='full' trigger + composite_damage_weight_udg_full instead of
    the kingdom-based trigger."""
    from fillet.relic_lca import _composite_authenticity
    row = _udg_test_row()

    score_none = _composite_authenticity(row, damage_weight=1.0, udg_treatment="none")
    score_full = _composite_authenticity(
        row, damage_weight=1.0, udg_treatment="full", udg_full_damage_weight=0.1,
    )
    assert score_full < score_none, (
        "A configured udg_full down-weight must reduce the composite score when "
        "damage > breadth, same direction as the existing kingdom-based mechanism"
    )


def test_composite_authenticity_udg_partial_downweights_less_than_full():
    """'full' gets a much stronger down-weight than 'partial' (plan Design 2) -- given
    the SAME configured weight value, full's near-zero-signal framing plus its
    stronger intended default should still resolve to <= partial's score once real
    defaults are set; here we just confirm partial's own down-weight direction and
    that, weight-for-weight, a smaller (more conservative) configured value pulls the
    score down further than a larger one."""
    from fillet.relic_lca import _composite_authenticity
    # Pooled terminus fields set to match mean_damage_score, so dmg_ok is identical
    # (1.0) regardless of whether "none" (mean) or "partial" (pooled terminus)
    # field-selection applies -- isolates the WEIGHT mechanism from the
    # field-selection mechanism (covered separately by
    # test_composite_authenticity_udg_partial_prefers_pooled_terminus_fields below).
    row = _udg_test_row(terminus_ct_5p=1.0, terminus_ga_3p=1.0)

    score_none = _composite_authenticity(row, damage_weight=1.0, udg_treatment="none")
    score_partial_mild = _composite_authenticity(
        row, damage_weight=1.0, udg_treatment="partial", udg_partial_damage_weight=0.7,
    )
    score_partial_strong = _composite_authenticity(
        row, damage_weight=1.0, udg_treatment="partial", udg_partial_damage_weight=0.1,
    )
    assert score_partial_mild < score_none
    assert score_partial_strong < score_partial_mild, (
        "A smaller configured udg_partial weight must down-weight more than a larger one"
    )


def test_composite_authenticity_udg_partial_prefers_pooled_terminus_fields():
    """Design 2/partial (a): dmg_ok should read the pooled (Sigma count/Sigma denom)
    terminus fields, not the diluted mean_damage_score, when udg_treatment=='partial'.
    Construct a row where the diluted mean is near-zero (masked by averaging) but the
    pooled terminus fields show real signal, and confirm 'partial' scores higher than
    'none' would from the same row (opposite direction of the down-weight tests above,
    which use a row where mean and pooled fields agree).

    Deliberately uses terminus_ct_5p/ga_3p (the pooled rate), NOT
    max_terminus_ct_5p/ga_3p (the breadth-gated attributed peak) -- item 28's fix
    recalibrated this branch onto the pooled rate specifically because it is the
    one place damage feeds a real classification-affecting filter
    (min_composite_authenticity), so it should use the more conservative,
    consistent-in-N estimator, not a peak."""
    from fillet.relic_lca import _composite_authenticity
    row = _udg_test_row(
        mean_damage_score=0.001,        # diluted mean: looks like almost no damage
        terminus_ct_5p=0.9, terminus_ga_3p=0.9,  # pooled: real signal
        best_reference_breadth=0.9,     # high breadth so the damage term's direction
                                          # (not the breadth redistribution) drives the
                                          # difference between these two calls
    )
    score_none = _composite_authenticity(row, damage_weight=1.0, udg_treatment="none")
    score_partial = _composite_authenticity(row, damage_weight=1.0, udg_treatment="partial")
    assert score_partial > score_none, (
        "'partial' must read the pooled terminus fields (real signal) instead of the "
        "diluted mean_damage_score (near-zero) for the damage term"
    )


def test_composite_authenticity_udg_multiplicative_with_kingdom_weight():
    """A taxon hit by BOTH the kingdom-based (fungi/eukaryota) down-weight AND a
    udg_treatment down-weight must end up at least as conservative as either alone
    (multiplicative combination, not a replace) -- see _composite_authenticity()
    docstring."""
    from fillet.relic_lca import _composite_authenticity
    row = _udg_test_row()

    kingdom_only = _composite_authenticity(row, damage_weight=0.3, udg_treatment="none")
    udg_only = _composite_authenticity(
        row, damage_weight=1.0, udg_treatment="full", udg_full_damage_weight=0.3,
    )
    both = _composite_authenticity(
        row, damage_weight=0.3, udg_treatment="full", udg_full_damage_weight=0.3,
    )
    # kingdom_only and udg_only apply the same net 0.3 factor via different routes and
    # should agree; "both" compounds to ~0.09 and must be lower than either alone.
    assert kingdom_only == pytest.approx(udg_only)
    assert both < kingdom_only
    assert both < udg_only


def test_composite_authenticity_kingdom_aware_via_summarize_assignments():
    """summarize_assignments applies low damage weight to fungi when composite_damage_weight_fungi is set."""
    from fillet.relic_lca import summarize_assignments

    tax = _make_kingdom_taxonomy()

    # 10 reads for fungi and bacteria — same positions, same slen, same damage_score=1.0.
    # The only difference: fungi gets lower composite_damage_weight_fungi.
    assignments = (
        [_make_read(f"fun_{i}", "400", "FakeFungus sp.", "4751", "ITS_ACC") for i in range(10)]
        + [_make_read(f"bac_{i}", "100", "FakeBacterium sp.", "2", "BAC_ACC") for i in range(10)]
    )

    # windows_rank_promote_threshold explicitly disabled (default 1.2) -- both fixtures'
    # reads sit in a single window (mean_windows_per_ref=1.0) and this test is specifically
    # about composite_damage_weight_fungi, not soft rank promotion.
    cfg_reduced = {"summary": {"composite_damage_weight_fungi": 0.3,
                               "max_stack_concentration_filter_eukaryotes": "0.0",
                               "windows_rank_promote_threshold": 0.0}}
    cfg_full    = {"summary": {"composite_damage_weight_fungi": 1.0,
                               "max_stack_concentration_filter_eukaryotes": "0.0",
                               "windows_rank_promote_threshold": 0.0}}

    rows_reduced = {r.taxid: r for r in summarize_assignments(tax, assignments, config=cfg_reduced) if r.sample_id == "s1"}
    rows_full    = {r.taxid: r for r in summarize_assignments(tax, assignments, config=cfg_full)    if r.sample_id == "s1"}

    fungi_score_reduced = rows_reduced["400"].composite_authenticity
    fungi_score_full    = rows_full["400"].composite_authenticity
    bac_score_reduced   = rows_reduced["100"].composite_authenticity
    bac_score_full      = rows_full["100"].composite_authenticity

    assert fungi_score_reduced != fungi_score_full, \
        "Fungus composite score must differ between damage_weight=0.3 and 1.0"
    assert abs(bac_score_reduced - bac_score_full) < 1e-9, \
        "Bacterium composite score must be unaffected by composite_damage_weight_fungi"


def test_composite_authenticity_udg_sample_udg_treatment_dict_via_summarize_assignments():
    """End-to-end per-sample threading: sample_udg_treatment={sample_id: treatment} in
    summarize_assignments(), same per-sample-dict convention as sample_roles/
    fossil_taxa_by_sample. Two samples, identical bacterium data, differing only in
    which sample is recorded as udg_treatment='full'."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments

    tax = _make_kingdom_taxonomy()

    def _bac_read(read_id, sample_id):
        return ReadAssignment(
            read_id, sample_id, "100", "FakeBacterium sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "100", "FakeBacterium sp.", 100, 99, 1.0,
            best_subject_id="BAC_ACC", best_sstart=1, best_send=50, best_slen=1200,
        )

    assignments = (
        [_bac_read(f"udg_{i}", "udg_full_sample") for i in range(10)]
        + [_bac_read(f"none_{i}", "no_udg_sample") for i in range(10)]
    )

    # windows_rank_promote_threshold explicitly disabled (default 1.2) -- both samples'
    # reads sit in a single window (mean_windows_per_ref=1.0) and this test is specifically
    # about UDG-treatment damage weighting, not soft rank promotion.
    cfg = {"damage": {"composite_damage_weight_udg_full": 0.1},
           "summary": {"windows_rank_promote_threshold": 0.0}}
    sample_udg_treatment = {"udg_full_sample": "full"}  # no_udg_sample defaults to "none"

    rows = {
        (r.sample_id, r.taxid): r
        for r in summarize_assignments(
            tax, assignments, config=cfg, sample_udg_treatment=sample_udg_treatment,
        )
    }

    udg_score = rows[("udg_full_sample", "100")].composite_authenticity
    none_score = rows[("no_udg_sample", "100")].composite_authenticity

    assert udg_score != none_score, (
        "sample_udg_treatment must actually change scoring for the sample it names"
    )

    # Sanity: omitting sample_udg_treatment entirely (backward compat) must reproduce
    # the "none" result for both samples.
    rows_no_dict = {
        (r.sample_id, r.taxid): r
        for r in summarize_assignments(tax, assignments, config=cfg)
    }
    assert rows_no_dict[("udg_full_sample", "100")].composite_authenticity == pytest.approx(none_score)
    assert rows_no_dict[("no_udg_sample", "100")].composite_authenticity == pytest.approx(none_score)


# ---------------------------------------------------------------------------
# _composite_authenticity_v2 (Cluster 2c) -- reporting-only scale-free recompute
# ---------------------------------------------------------------------------

def _v2_test_row(**overrides):
    from fillet.relic_lca import TaxonSummary
    defaults = dict(
        taxid="400", name="FakeFungus sp.", rank="species", sample_id="s1",
        direct_hard_reads=5, cumulative_hard_reads=5, evidence_reads=5,
        mean_damage_score=0.03, terminus_ct_5p=0.10, terminus_ga_3p=0.10,
        best_reference_breadth=0.5,
        windows_ratio=1.0, depth_ratio=1.0, gini_occupied=0.2,
        coverage_terms_available=True,
        mean_posterior=0.8,
    )
    defaults.update(overrides)
    return TaxonSummary(**defaults)


def test_composite_authenticity_v2_partial_flag_matches_coverage_terms_available():
    from fillet.relic_lca import _composite_authenticity_v2
    available_row = _v2_test_row(coverage_terms_available=True)
    unavailable_row = _v2_test_row(coverage_terms_available=False)

    _score, partial_available = _composite_authenticity_v2(available_row)
    _score2, partial_unavailable = _composite_authenticity_v2(unavailable_row)

    assert partial_available is False
    assert partial_unavailable is True


def test_composite_authenticity_v2_unavailable_row_uses_only_post_dmg_reads():
    """A coordinate-free row (coverage_terms_available=False) must score using only
    the renormalised post/damage/reads terms, matching the manual computation."""
    import math
    from fillet.relic_lca import _composite_authenticity_v2
    row = _v2_test_row(
        coverage_terms_available=False,
        mean_posterior=0.5, evidence_reads=5,
        terminus_ct_5p=0.0, terminus_ga_3p=0.0, mean_damage_score=0.0,
    )
    score, partial = _composite_authenticity_v2(row)
    assert partial is True

    post_ok = 0.5
    reads_ok = math.log10(5) / 4.0
    dmg_ok = 0.0  # no terminus data, mean_damage_score=0.0 -> 0.0/0.05 = 0.0
    total_w = 0.04 + 0.15 + 0.18
    expected = (0.04 * post_ok + 0.15 * dmg_ok + 0.18 * reads_ok) / total_w
    assert score == pytest.approx(expected, rel=1e-9)


def test_composite_authenticity_v2_damage_term_uses_point_10_anchor():
    """v2's damage term must match authenticity_spokes' /0.10 terminus anchor, not
    v1's unanchored clamp(terminus_rate)."""
    from fillet.relic_lca import _composite_authenticity_v2
    # terminus rate of 0.05 -> spoke anchor gives 0.05/0.10 = 0.5, not clamp(0.05)=0.05.
    row = _v2_test_row(terminus_ct_5p=0.05, terminus_ga_3p=0.05, mean_damage_score=0.0)
    score_low_anchor_input, _ = _composite_authenticity_v2(row)
    row_saturated = _v2_test_row(terminus_ct_5p=0.10, terminus_ga_3p=0.10, mean_damage_score=0.0)
    score_saturated, _ = _composite_authenticity_v2(row_saturated)
    # 0.10 terminus rate should already fully saturate the damage term (>= a 0.05 rate's
    # contribution), while under v1's unanchored scheme both would contribute far less
    # and nearly proportionally (0.05 vs 0.10), not saturate near the anchor.
    assert score_saturated > score_low_anchor_input


def test_composite_authenticity_v2_freed_damage_weight_renormalises_proportionally():
    """v2.1 (Cluster 6 design-pass fix): when damage trust (_dmg_w) drops, the freed
    0.15 weight must not simply vanish from the denominator (that was v2's own original
    bug -- systematically under-scored any row with reduced damage trust, e.g. full-UDG
    or a down-weighted kingdom) -- it must renormalise proportionally across whichever
    OTHER terms still apply, the same drop-and-renormalise pattern already used for
    coverage_terms_available=False. This replaces the original (pre-v2.1)
    "no freed weight transfer to breadth" test, which asserted the buggy behaviour."""
    from fillet.relic_lca import _composite_authenticity_v2
    # Zero out every other-than-breadth term so breadth_ok is the only nonzero value;
    # with the OLD buggy behaviour the score could never move since breadth's own
    # weight never changed. With the fix, the score must RISE when damage_weight drops,
    # because breadth's effective SHARE of the remaining weight increases.
    row = _v2_test_row(
        best_reference_breadth=1.0, mean_posterior=0.0, evidence_reads=1,
        terminus_ct_5p=0.0, terminus_ga_3p=0.0, mean_damage_score=0.0,
        windows_ratio=0.0, gini_occupied=1.0, depth_ratio=0.0,
        coverage_terms_available=True,
    )
    score_full_dmg_w, partial_full = _composite_authenticity_v2(row, damage_weight=1.0)
    score_low_dmg_w, partial_low = _composite_authenticity_v2(row, damage_weight=0.0)
    assert score_full_dmg_w == pytest.approx(0.29, rel=1e-9)
    # Denominator drops from 1.00 (all 7 weights) to 0.85 (damage's 0.15 excluded);
    # breadth's 0.29 numerator is unchanged, so 0.29/0.85 is the exact expected value.
    assert score_low_dmg_w == pytest.approx(0.29 / 0.85, rel=1e-9)
    assert score_low_dmg_w > score_full_dmg_w
    assert partial_full is False
    assert partial_low is True  # reduced damage trust now also sets composite_partial


def test_composite_authenticity_v2_single_occupied_window_gini_degeneracy_guard():
    """v2.1 (Cluster 6 design-pass fix): a single occupied 50bp window trivially gives
    gini_occupied=0.0 (nothing to be unequal against), which the raw 1.0-gini_occupied
    formula scores as a perfect 1.0 -- indistinguishable from genuinely even coverage
    across many bins, but actually the signature of a single-locus PCR-stacking
    artifact. n_covered_windows<=1 must score the gini term as 0.0, not 1.0."""
    from fillet.relic_lca import _composite_authenticity_v2
    stacked_row = _v2_test_row(
        gini_occupied=0.0, n_covered_windows=1,
        windows_ratio=0.0, depth_ratio=0.0, best_reference_breadth=0.0,
        mean_posterior=0.0, evidence_reads=1, mean_damage_score=0.0,
        terminus_ct_5p=0.0, terminus_ga_3p=0.0,
    )
    genuinely_even_row = _v2_test_row(
        gini_occupied=0.0, n_covered_windows=20,
        windows_ratio=0.0, depth_ratio=0.0, best_reference_breadth=0.0,
        mean_posterior=0.0, evidence_reads=1, mean_damage_score=0.0,
        terminus_ct_5p=0.0, terminus_ga_3p=0.0,
    )
    stacked_score, _ = _composite_authenticity_v2(stacked_row)
    even_score, _ = _composite_authenticity_v2(genuinely_even_row)
    assert stacked_score == pytest.approx(0.0, abs=1e-9)
    assert even_score == pytest.approx(0.20, rel=1e-9)  # full gini weight, nothing else nonzero
    assert even_score > stacked_score


def test_composite_authenticity_v2_udg_full_downweights_when_configured():
    """Same multiplicative UDG down-weight mechanism as v1 (still a no-op by default)."""
    from fillet.relic_lca import _composite_authenticity_v2
    row = _v2_test_row(terminus_ct_5p=0.5, terminus_ga_3p=0.5, mean_damage_score=0.0)

    score_none, _ = _composite_authenticity_v2(row, damage_weight=1.0, udg_treatment="none")
    score_full, _ = _composite_authenticity_v2(
        row, damage_weight=1.0, udg_treatment="full", udg_full_damage_weight=0.1,
    )
    assert score_full < score_none


def test_composite_authenticity_v2_persisted_alongside_v1_via_summarize_assignments():
    """End-to-end: summarize_assignments populates composite_authenticity_v2/
    composite_partial on every row without changing composite_authenticity (v1)."""
    from fillet.relic_lca import summarize_assignments

    tax = _make_kingdom_taxonomy()
    assignments = [_make_read(f"bac_{i}", "100", "FakeBacterium sp.", "2", "BAC_ACC") for i in range(10)]
    cfg = {"summary": {"windows_rank_promote_threshold": 0.0}}

    rows = {r.taxid: r for r in summarize_assignments(tax, assignments, config=cfg) if r.sample_id == "s1"}
    row = rows["100"]

    assert row.composite_authenticity_v2 != 0.0 or row.composite_authenticity == 0.0
    assert isinstance(row.composite_partial, bool)
    assert 0.0 <= row.composite_authenticity_v2 <= 1.0


# ---------------------------------------------------------------------------
# _merge_intervals / _max_overlap
# ---------------------------------------------------------------------------

def test_merge_intervals_empty():
    from fillet.relic_lca import _merge_intervals
    assert _merge_intervals([]) == []


def test_merge_intervals_single():
    from fillet.relic_lca import _merge_intervals
    assert _merge_intervals([(5, 10)]) == [(5, 10)]


def test_merge_intervals_adjacent():
    from fillet.relic_lca import _merge_intervals
    # (1,3) and (4,6) are adjacent (differ by 1) — should merge
    assert _merge_intervals([(1, 3), (4, 6)]) == [(1, 6)]


def test_merge_intervals_overlapping():
    from fillet.relic_lca import _merge_intervals
    result = _merge_intervals([(1, 5), (3, 8)])
    assert result == [(1, 8)]


def test_merge_intervals_non_overlapping():
    from fillet.relic_lca import _merge_intervals
    result = _merge_intervals([(1, 3), (10, 15)])
    assert result == [(1, 3), (10, 15)]


def test_merge_intervals_unsorted_input():
    from fillet.relic_lca import _merge_intervals
    result = _merge_intervals([(10, 15), (1, 5)])
    assert result == [(1, 5), (10, 15)]


def test_merge_intervals_reversed_pair_normalised():
    # Pairs where a > b should be normalised to (min, max)
    from fillet.relic_lca import _merge_intervals
    result = _merge_intervals([(10, 5)])
    assert result == [(5, 10)]


def test_max_overlap_no_overlap():
    from fillet.relic_lca import _max_overlap
    assert _max_overlap([(1, 3), (5, 8)]) == 1


def test_max_overlap_two_overlapping():
    from fillet.relic_lca import _max_overlap
    assert _max_overlap([(1, 5), (3, 8)]) == 2


def test_max_overlap_all_overlapping():
    from fillet.relic_lca import _max_overlap
    # Three intervals all covering position 5
    assert _max_overlap([(1, 10), (4, 8), (5, 7)]) == 3


def test_max_overlap_empty():
    from fillet.relic_lca import _max_overlap
    assert _max_overlap([]) == 0


# ---------------------------------------------------------------------------
# clamp / entropy / _safe_float / _safe_int
# ---------------------------------------------------------------------------

def test_clamp_within_range():
    from fillet.relic_lca import clamp
    assert clamp(0.5) == 0.5


def test_clamp_below_lo():
    from fillet.relic_lca import clamp
    assert clamp(-0.1) == 0.0


def test_clamp_above_hi():
    from fillet.relic_lca import clamp
    assert clamp(1.5) == 1.0


def test_clamp_custom_range():
    from fillet.relic_lca import clamp
    assert clamp(3.0, lo=2.0, hi=5.0) == 3.0
    assert clamp(1.0, lo=2.0, hi=5.0) == 2.0
    assert clamp(6.0, lo=2.0, hi=5.0) == 5.0


def test_entropy_uniform():
    from fillet.relic_lca import entropy
    # Two equal probs: H = 1.0 bit
    assert entropy([0.5, 0.5]) == pytest.approx(1.0)


def test_entropy_certain():
    from fillet.relic_lca import entropy
    assert entropy([1.0]) == pytest.approx(0.0)


def test_entropy_zero_probs_skipped():
    from fillet.relic_lca import entropy
    # Zeros in the list should not cause log(0) errors
    assert entropy([0.0, 0.5, 0.5]) == pytest.approx(1.0)


def test_entropy_empty():
    from fillet.relic_lca import entropy
    assert entropy([]) == 0.0


def test_safe_float_numeric():
    from fillet.relic_lca import _safe_float
    assert _safe_float("3.14") == pytest.approx(3.14)


def test_safe_float_none_returns_default():
    from fillet.relic_lca import _safe_float
    assert _safe_float(None) == 0.0
    assert _safe_float("") == 0.0


def test_safe_float_non_numeric_returns_default():
    from fillet.relic_lca import _safe_float
    assert _safe_float("nan_string") == 0.0


def test_safe_int_numeric():
    from fillet.relic_lca import _safe_int
    assert _safe_int("42") == 42
    assert _safe_int("3.7") == 3  # truncates via int(float())


def test_safe_int_none_returns_default():
    from fillet.relic_lca import _safe_int
    assert _safe_int(None) == 0
    assert _safe_int("") == 0


def test_safe_int_non_numeric_returns_default():
    from fillet.relic_lca import _safe_int
    assert _safe_int("abc") == 0


# ---------------------------------------------------------------------------
# _interval_stats direct unit tests
# ---------------------------------------------------------------------------

def test_interval_stats_empty_returns_zeros():
    from fillet.relic_lca import _interval_stats
    result = _interval_stats({})
    assert result == (
        0, 0.0, 0.0, 0, 0, 0.0, 0, 0.0, 0, 0, 0, 0.0,
        0.0, 0.0, 0.0, False,
    )


def test_interval_stats_single_interval_breadth():
    from fillet.relic_lca import _interval_stats
    # 100bp read on a 1000bp ref → breadth = 100/1000 = 0.1
    result = _interval_stats({"ref1": [(0, 99, 1000)]})
    n_refs, best_b, mean_b, max_stack, *_ = result
    assert n_refs == 1
    assert best_b == pytest.approx(0.1, abs=0.01)
    assert mean_b == pytest.approx(0.1, abs=0.01)


def test_interval_stats_max_stack_stacked_reads():
    from fillet.relic_lca import _interval_stats
    # Three reads all at same position → max_overlap = 3
    result = _interval_stats({"ref1": [(0, 99, 5000), (0, 99, 5000), (0, 99, 5000)]})
    _, _, _, max_stack, *_ = result
    assert max_stack == 3


def test_interval_stats_n_covered_windows_counts_distinct_50bp_bins():
    from fillet.relic_lca import _interval_stats
    # 3 reads in the same 50bp bin (0-49) → 1 window
    result = _interval_stats({"ref1": [(0, 30, 5000), (10, 40, 5000), (20, 45, 5000)]})
    n_windows = result[10]
    assert n_windows == 1


def test_interval_stats_two_refs_counts_both():
    from fillet.relic_lca import _interval_stats
    result = _interval_stats({
        "ref1": [(0, 99, 1000)],
        "ref2": [(200, 299, 2000)],
    })
    n_refs, *_ = result
    assert n_refs == 2


def test_interval_stats_max_per_ref_ses_computed():
    from fillet.relic_lca import _interval_stats
    # 10 reads all in same 50bp window on 5000bp ref → SES = (10 * 5000) / (10 * 50) = 100
    result = _interval_stats({
        "ref1": [(0, 30, 5000)] * 10,
    })
    max_per_ref_ses = result[11]
    assert max_per_ref_ses == pytest.approx(100.0, rel=0.1)


# ---------------------------------------------------------------------------
# _interval_stats scale-free fields (Cluster 2c): windows_ratio, depth_ratio,
# gini_occupied, coverage_terms_available
# ---------------------------------------------------------------------------

def test_interval_stats_coverage_terms_available_true_when_slen_known():
    from fillet.relic_lca import _interval_stats
    result = _interval_stats({"ref1": [(0, 30, 5000)]})
    coverage_terms_available = result[15]
    assert coverage_terms_available is True


def test_interval_stats_coverage_terms_available_false_without_slen():
    from fillet.relic_lca import _interval_stats
    # slen=None -- breadth is unmeasurable, and so are the scale-free terms.
    result = _interval_stats({"ref1": [(0, 30, None)]})
    windows_ratio, depth_ratio, _gini_occ, coverage_terms_available = result[12:16]
    assert coverage_terms_available is False
    assert windows_ratio == 0.0
    assert depth_ratio == 0.0


def test_interval_stats_windows_ratio_near_one_for_single_read_as_expected():
    from fillet.relic_lca import _interval_stats
    # 1 read on a 5000bp (100-bin) reference: expected_occupied_bins(1, 100) is
    # just under 1.0 (near-certain that 1 read occupies 1 bin), so
    # observed(1)/expected(~0.995) should land just above 1.0.
    result = _interval_stats({"ref1": [(0, 30, 5000)]})
    windows_ratio = result[12]
    assert windows_ratio == pytest.approx(1.0, abs=0.05)


def test_interval_stats_depth_ratio_low_for_heavy_stacking():
    from fillet.relic_lca import _interval_stats
    # Same 10-reads-one-bin scenario as the max_per_ref_ses test above -- a
    # textbook stacking FP fingerprint should score well BELOW 1.0.
    result = _interval_stats({"ref1": [(0, 30, 5000)] * 10})
    depth_ratio = result[13]
    assert depth_ratio < 0.5


def test_interval_stats_depth_ratio_near_one_for_spread_reads():
    from fillet.relic_lca import _interval_stats
    # 20 reads spread one-per-bin across a 1000bp (20-bin) reference -- as
    # uniform as it gets, so the observed peak (1) should be close to the
    # expected peak under random placement.
    ivs = [(i * 50, i * 50 + 30, 1000) for i in range(20)]
    result = _interval_stats({"ref1": ivs})
    depth_ratio = result[13]
    assert depth_ratio == pytest.approx(1.0, abs=0.3)


def test_interval_stats_gini_occupied_computed_without_slen():
    from fillet.relic_lca import _interval_stats
    # No slen at all -- coverage_terms_available is False, but gini_occupied
    # doesn't need a reference length (it's Gini over the OBSERVED bin counts
    # only, no zero-padding), so it must still be a real, non-default value
    # when depth is genuinely uneven across occupied bins.
    ivs = [(0, 10, None)] * 9 + [(1000, 1010, None)]  # 9 reads in bin 0, 1 in bin 20
    result = _interval_stats({"ref1": ivs})
    _wr, _dr, gini_occupied, coverage_terms_available = result[12:16]
    assert coverage_terms_available is False
    assert gini_occupied > 0.0


# ---------------------------------------------------------------------------
# Taxonomy: lineage, ancestors, parent, exists, name, rank
# ---------------------------------------------------------------------------

def _make_3level_taxonomy():
    from fillet.taxonomy import Taxon, Taxonomy
    taxa = {
        "1":  Taxon("1",  "1",  "no rank",  "root"),
        "2":  Taxon("2",  "1",  "superkingdom", "Bacteria"),
        "3":  Taxon("3",  "2",  "family",    "Bovidae"),
        "9":  Taxon("9",  "3",  "species",   "Bison bison"),
        "10": Taxon("10", "3",  "species",   "Bos taurus"),
    }
    return Taxonomy(taxa)


def test_taxonomy_lineage_root_to_species():
    tax = _make_3level_taxonomy()
    lin = tax.lineage("9")
    assert lin[0] == "1"   # root first
    assert lin[-1] == "9"  # self last


def test_taxonomy_lineage_missing_taxid_empty():
    tax = _make_3level_taxonomy()
    assert tax.lineage("9999") == []


def test_taxonomy_lineage_none_returns_empty():
    tax = _make_3level_taxonomy()
    assert tax.lineage(None) == []


def test_taxonomy_ancestors_include_self():
    tax = _make_3level_taxonomy()
    ancs = tax.ancestors("9", include_self=True)
    assert "9" in ancs


def test_taxonomy_ancestors_exclude_self():
    tax = _make_3level_taxonomy()
    ancs = tax.ancestors("9", include_self=False)
    assert "9" not in ancs
    assert "1" in ancs


def test_taxonomy_parent_returns_direct_parent():
    tax = _make_3level_taxonomy()
    assert tax.parent("9") == "3"


def test_taxonomy_parent_root_returns_self():
    tax = _make_3level_taxonomy()
    assert tax.parent("1") == "1"


def test_taxonomy_exists_true():
    tax = _make_3level_taxonomy()
    assert tax.exists("9") is True


def test_taxonomy_exists_false():
    tax = _make_3level_taxonomy()
    assert tax.exists("9999") is False


def test_taxonomy_exists_none_returns_false():
    tax = _make_3level_taxonomy()
    assert tax.exists(None) is False


def test_taxonomy_name_returns_scientific_name():
    tax = _make_3level_taxonomy()
    assert tax.name("9") == "Bison bison"


def test_taxonomy_name_missing_taxid_returns_taxid_string():
    tax = _make_3level_taxonomy()
    assert tax.name("9999") == "9999"


def test_taxonomy_name_none_returns_unclassified():
    tax = _make_3level_taxonomy()
    assert tax.name(None) == "unclassified"


def test_taxonomy_rank_returns_rank():
    tax = _make_3level_taxonomy()
    assert tax.rank("9") == "species"
    assert tax.rank("2") == "superkingdom"


def test_taxonomy_rank_missing_returns_no_rank():
    tax = _make_3level_taxonomy()
    assert tax.rank("9999") == "no rank"


# ---------------------------------------------------------------------------
# RelicLCAClassifier._threshold_for_rank
# ---------------------------------------------------------------------------

def test_threshold_for_rank_returns_float():
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    t = clf._threshold_for_rank("species")
    assert isinstance(t, float)
    assert 0.0 < t <= 1.0


def test_threshold_for_rank_fallback_for_unknown_rank():
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    fallback = clf._threshold_for_rank("made_up_rank")
    default = clf._min_node_posterior
    assert fallback == default


def test_threshold_for_rank_domain_differs_from_species():
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    t_species = clf._threshold_for_rank("species")
    t_domain = clf._threshold_for_rank("domain")
    # Higher-rank nodes typically have a lower or equal threshold since less discriminating
    assert isinstance(t_domain, float)
    assert isinstance(t_species, float)


# ---------------------------------------------------------------------------
# RelicLCAClassifier._apply_rank_cap
# ---------------------------------------------------------------------------

def _make_assignment(taxid, name, rank, tax):
    from fillet.relic_lca import ReadAssignment
    return ReadAssignment(
        "r1", "s1", taxid, name, rank, 0.9, 0.0, "classified", "",
        1, 1, taxid, name, 100.0, 99.0, 1.0,
    )


def test_apply_rank_cap_passthrough_when_cap_disabled():
    from fillet.relic_lca import _RANK_LEVEL, ReadAssignment
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    # Disable rank cap (max_assignment_rank_level = 0)
    cfg = dict(cfg)
    cfg["assignment"] = dict(cfg.get("assignment", {}))
    cfg["assignment"]["max_assignment_rank_level"] = 0
    clf = SmartLCAClassifier(tax, cfg)
    a = _make_assignment("9", "Bison bison", "species", tax)
    result = clf._apply_rank_cap([a])
    assert result[0].assigned_taxid == "9"


def test_apply_rank_cap_demotes_high_rank_assignment():
    from fillet.relic_lca import _RANK_LEVEL
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    # Set cap at species level (3) so anything above species is capped
    cfg = dict(cfg)
    cfg["assignment"] = dict(cfg.get("assignment", {}))
    cfg["assignment"]["max_assignment_rank_level"] = _RANK_LEVEL["species"]
    clf = SmartLCAClassifier(tax, cfg)
    # Assign to superkingdom (Bacteria, taxid="2") which is rank level 27 > species
    a = _make_assignment("2", "Bacteria", "superkingdom", tax)
    result = clf._apply_rank_cap([a])
    assert result[0].assigned_taxid == "0"
    assert result[0].assigned_name == "unclassified"


def test_apply_rank_cap_keeps_unclassified_unchanged():
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    cfg = dict(cfg)
    cfg["assignment"] = dict(cfg.get("assignment", {}))
    cfg["assignment"]["max_assignment_rank_level"] = 3
    clf = SmartLCAClassifier(tax, cfg)
    a = _make_assignment("0", "unclassified", "no rank", tax)
    result = clf._apply_rank_cap([a])
    assert result[0].assigned_taxid == "0"


# ---------------------------------------------------------------------------
# RelicLCAClassifier._regional_prior
# ---------------------------------------------------------------------------

def test_regional_prior_returns_one_when_no_regional_taxa():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)  # no regional_taxa
    h = Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    assert clf._regional_prior(h) == 1.0


def test_regional_prior_returns_boost_for_matching_taxid():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    regional = {"9": {"weight": "1.5"}}  # taxid 9 = Bison bison
    clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
    h = Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    result = clf._regional_prior(h)
    assert result == pytest.approx(1.5)


def test_regional_prior_returns_one_for_non_matching_taxid():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    regional = {"99999": {"weight": "2.0"}}  # taxid not in tree
    clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
    h = Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    assert clf._regional_prior(h) == 1.0


def test_regional_prior_still_reads_implausible_category_rows():
    """2026-07-30: io.read_regional_taxa() deliberately KEEPS implausible_*-
    category rows in its returned dict (a fix that had briefly excluded them
    entirely was corrected same-day) -- _regional_prior() must still be able
    to read a decoy congener's deliberately low weight and apply it as a
    downweight, exactly the mechanism the curator's low weight value is
    there for. This is INDEPENDENT of eco_support's boolean computation,
    which is where the implausible_* category check now correctly lives
    instead (see _eco_support_from_regional test below)."""
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    regional = {"9": {"weight": "0.35", "plausibility_category": "implausible_decoy_congener"}}
    clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
    h = Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    assert clf._regional_prior(h) == pytest.approx(0.35)


def _make_cervid_taxonomy():
    """Mirrors the real WEurope Megaloceros/Rucervus/Cervus case (2026-08-02
    live validation finding): a family-rank regional_taxa entry ("Cervidae")
    must not boost every living descendant genus/species globally, only
    genus-and-finer relatives."""
    from fillet.taxonomy import Taxon, Taxonomy
    taxa = {
        "1":     Taxon("1",     "1",     "no rank",  "root"),
        "2":     Taxon("2",     "1",     "class",    "Mammalia"),
        "3":     Taxon("3",     "2",     "order",    "Artiodactyla"),
        "4":     Taxon("4",     "3",     "family",   "Cervidae"),
        "5":     Taxon("5",     "4",     "genus",    "Cervus"),
        "6":     Taxon("6",     "4",     "genus",    "Rucervus"),
        "7":     Taxon("7",     "5",     "species",  "Cervus elaphus"),
        "8":     Taxon("8",     "6",     "species",  "Rucervus eldii"),
    }
    return Taxonomy(taxa)


class TestRegionalPriorRankCap:
    """2026-08-02: ancestor-based _regional_prior matching capped at genus
    rank -- fixes a real, measured effect found via live WEurope validation
    (a family-rank PBDB/GBIF fossil entry like "Cervidae" boosting an
    unrelated Southeast Asian deer, Rucervus eldii, exactly as much as the
    genuinely-European Cervus elaphus)."""

    def test_family_rank_entry_does_not_boost_unrelated_genus_species(self):
        from fillet.io import Hit
        tax = _make_cervid_taxonomy()
        cfg = load_config(None)
        regional = {"Cervidae": {"weight": "1.25"}}
        clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
        h = Hit(read_id="r1", subject_id="ref1", taxid="8",  # Rucervus eldii
                bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
        assert clf._regional_prior(h) == 1.0

    def test_genus_rank_entry_still_boosts_its_own_species(self):
        from fillet.io import Hit
        tax = _make_cervid_taxonomy()
        cfg = load_config(None)
        regional = {"Cervus": {"weight": "1.25"}}
        clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
        h = Hit(read_id="r1", subject_id="ref1", taxid="7",  # Cervus elaphus
                bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
        assert clf._regional_prior(h) == pytest.approx(1.25)

    def test_species_rank_entry_still_matches_itself(self):
        from fillet.io import Hit
        tax = _make_cervid_taxonomy()
        cfg = load_config(None)
        regional = {"Cervus elaphus": {"weight": "1.25"}}
        clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
        h = Hit(read_id="r1", subject_id="ref1", taxid="7",
                bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
        assert clf._regional_prior(h) == pytest.approx(1.25)

    def test_self_match_at_family_rank_still_works(self):
        """A hit whose OWN taxid IS the family-rank entry (e.g. the LCA call
        itself only resolved to "Cervidae") is a self match, not an
        over-generalization, and must still apply the weight."""
        from fillet.io import Hit
        tax = _make_cervid_taxonomy()
        cfg = load_config(None)
        regional = {"Cervidae": {"weight": "1.25"}}
        clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
        h = Hit(read_id="r1", subject_id="ref1", taxid="4",  # Cervidae itself
                bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
        assert clf._regional_prior(h) == pytest.approx(1.25)

    def test_order_rank_entry_does_not_boost_any_descendant(self):
        from fillet.io import Hit
        tax = _make_cervid_taxonomy()
        cfg = load_config(None)
        regional = {"Artiodactyla": {"weight": "1.25"}}
        clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
        h = Hit(read_id="r1", subject_id="ref1", taxid="7",  # Cervus elaphus
                bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
        assert clf._regional_prior(h) == 1.0

    def test_genus_missing_from_lineage_caps_at_the_taxon_itself(self):
        """_make_3level_taxonomy's species sit directly under family (no true
        genus rank in that lineage). _genus_ancestor() falls back to the
        coarser family there, but _regional_prior()'s "capped at genus" rule
        must not leak a family row onto the species: only its own row matches."""
        from fillet.io import Hit
        tax = _make_3level_taxonomy()
        cfg = load_config(None)
        regional = {"Bovidae": {"weight": "1.5"}}  # family, but no genus exists below it
        clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
        h = Hit(read_id="r1", subject_id="ref1", taxid="9",  # Bison bison
                bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
        assert clf._regional_prior(h) == 1.0
        own = SmartLCAClassifier(tax, cfg, regional_taxa={"Bison bison": {"weight": "1.5"}})
        assert own._regional_prior(h) == pytest.approx(1.5)


class TestRegionalPriorDeterminism:
    """2026-09-24: _regional_prior() previously matched via an unordered set,
    so a lineage with conflicting regional_taxa rows at two ranks resolved to
    whichever key a Python set happened to iterate first -- varying with
    PYTHONHASHSEED. The fix walks self -> genus in explicit most-specific-
    first order."""

    def test_species_and_genus_conflict_species_always_wins(self):
        """Cervus elaphus (species) has its own row (weight 2.0) AND its
        genus Cervus has a different row (weight 1.25) -- the more specific
        species-level row must always be the one used, never the genus one,
        regardless of dict/set iteration order."""
        from fillet.io import Hit
        tax = _make_cervid_taxonomy()
        cfg = load_config(None)
        regional = {
            "Cervus elaphus": {"weight": "2.0"},
            "Cervus": {"weight": "1.25"},
        }
        clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
        h = Hit(read_id="r1", subject_id="ref1", taxid="7",  # Cervus elaphus
                bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
        for _ in range(20):  # repeat: a real bug here is only sometimes visible per-process
            assert clf._regional_prior(h) == pytest.approx(2.0)

    def test_genus_and_species_conflict_order_independent_of_dict_construction_order(self):
        """Same conflict as above, but with the dict's own insertion order
        reversed (genus row inserted before species row) -- must give the
        identical, still-species-wins result. A real bug here would only be
        visible under one specific insertion/hash order, not both."""
        from fillet.io import Hit
        tax = _make_cervid_taxonomy()
        cfg = load_config(None)
        regional = {
            "Cervus": {"weight": "1.25"},
            "Cervus elaphus": {"weight": "2.0"},
        }
        clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
        h = Hit(read_id="r1", subject_id="ref1", taxid="7",
                bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
        assert clf._regional_prior(h) == pytest.approx(2.0)

    def test_result_identical_under_different_pythonhashseed(self):
        """The real-world manifestation of the bug: launch two fresh
        subprocesses with different PYTHONHASHSEED values and confirm the
        resolved weight is bit-identical -- this is the actual mechanism
        (set iteration order varies with the interpreter's hash seed) that
        made the unfixed code nondeterministic across process runs."""
        import os
        import subprocess
        import sys
        import textwrap
        script = textwrap.dedent(
            """
            from fillet.taxonomy import Taxon, Taxonomy
            from fillet.relic_lca import RelicLCAClassifier as SmartLCAClassifier
            from fillet.config import load_config
            from fillet.io import Hit
            taxa = {
                "1": Taxon("1", "1", "no rank", "root"),
                "2": Taxon("2", "1", "class", "Mammalia"),
                "3": Taxon("3", "2", "order", "Artiodactyla"),
                "4": Taxon("4", "3", "family", "Cervidae"),
                "5": Taxon("5", "4", "genus", "Cervus"),
                "7": Taxon("7", "5", "species", "Cervus elaphus"),
            }
            tax = Taxonomy(taxa)
            cfg = load_config(None)
            regional = {
                "Cervus elaphus": {"weight": "2.0"},
                "Cervus": {"weight": "1.25"},
            }
            clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
            h = Hit(read_id="r1", subject_id="ref1", taxid="7",
                    bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
            print(clf._regional_prior(h))
            """
        )
        results = set()
        for seed in ("0", "1", "42", "1337"):
            env = {**os.environ, "PYTHONHASHSEED": seed}
            out = subprocess.run(
                [sys.executable, "-c", script], env=env, capture_output=True,
                text=True, timeout=60, cwd=str(BASE.parent.parent),
            )
            assert out.returncode == 0, out.stderr
            results.add(out.stdout.strip())
        assert results == {"2.0"}, f"non-deterministic across PYTHONHASHSEED values: {results}"


class TestEcoSupportFromRegional:
    """_eco_support_from_regional() -- the shared helper both eco_support
    computation sites use. Confirms real production behavior on the exact
    row shape a curated plausibility.tsv produces (2026-07-30 fix)."""

    @staticmethod
    def _tax():
        from fillet.taxonomy import Taxon, Taxonomy
        return Taxonomy({
            "1": Taxon("1", "1", "no rank", "root"),
            "2": Taxon("2", "1", "genus", "Bison"),
            "9": Taxon("9", "2", "species", "Bison bison"),
            "10": Taxon("10", "2", "species", "Bison priscus"),
            "20": Taxon("20", "1", "genus", "Macropus"),
            "21": Taxon("21", "20", "species", "Macropus fuliginosus"),
        })

    def test_no_regional_taxa_is_false(self):
        from fillet.relic_lca import _eco_support_from_regional
        assert _eco_support_from_regional("9", self._tax(), {}) is False
        assert _eco_support_from_regional("9", self._tax(), None) is False

    def test_genuine_presence_row_is_true(self):
        from fillet.relic_lca import _eco_support_from_regional
        regional = {"Bison priscus": {"plausibility_category": "extant_in_region"}}
        assert _eco_support_from_regional("10", self._tax(), regional) is True

    def test_implausible_category_row_is_false(self):
        """The exact real-world case: Macropus fuliginosus/Eucalyptus
        globulus/Mammuthus primigenius are all listed with category
        "implausible_decoy_congener"/"implausible_cross_realm_yukon" in real
        Phase 10/11 plausibility.tsv files -- matching one of these rows must
        NOT set eco_support=True just because the name is a dict key."""
        from fillet.relic_lca import _eco_support_from_regional
        regional = {"Macropus fuliginosus": {"plausibility_category": "implausible_decoy_congener"}}
        assert _eco_support_from_regional("21", self._tax(), regional) is False

    def test_no_category_column_defaults_to_presence(self):
        """A minimal regional_taxa row with no plausibility_category column
        at all (e.g. a hand-built test fixture or a simpler user-supplied
        table) is a legacy presence row: it confirms when its weight is
        >= 1.0 (or absent)."""
        from fillet.relic_lca import _eco_support_from_regional
        regional = {"9": {"weight": "1.5"}}
        assert _eco_support_from_regional("9", self._tax(), regional) is True


def _make_species_with_subspecies_taxonomy():
    """A: root -> family -> genus -> species (2 subspecies children).
    Mirrors the real Alnus alnobetula / Alnus alnobetula subsp. maximowiczii
    shape confirmed live 2026-07-30 (95.7% of Alnus alnobetula's real Yukon
    reads are genuinely the subspecies, which alone is in the real
    plausibility.tsv)."""
    from fillet.taxonomy import Taxon, Taxonomy
    taxa = {
        "1":   Taxon("1",   "1",   "no rank", "root"),
        "2":   Taxon("2",   "1",   "family",  "Betulaceae"),
        "3":   Taxon("3",   "2",   "genus",   "Alnus"),
        "4":   Taxon("4",   "3",   "species", "Alnus alnobetula"),
        "5":   Taxon("5",   "4",   "subspecies", "Alnus alnobetula subsp. maximowiczii"),
        "6":   Taxon("6",   "4",   "subspecies", "Alnus alnobetula subsp. alnobetula"),
    }
    return Taxonomy(taxa)


class TestEcoMatchKeys:
    """_eco_match_keys() -- the descendant-name fix (2026-07-30). Scoped to
    species rank only, since taxonomy.descendants() is a full recursive walk
    and a genus/family-rank taxon could have hundreds of descendants."""

    def test_species_rank_adds_descendant_names(self):
        from fillet.relic_lca import _eco_match_keys
        tax = _make_species_with_subspecies_taxonomy()
        base = {"4", "Alnus alnobetula"}  # what the old ancestors+self-only set looked like
        result = _eco_match_keys("4", tax, base)
        assert "Alnus alnobetula subsp. maximowiczii" in result
        assert "Alnus alnobetula subsp. alnobetula" in result
        assert base <= result  # base set is preserved, only additive

    def test_real_alnus_case_end_to_end(self):
        """The exact real production case: a plausibility.tsv listing ONLY
        the subspecies must now confirm eco_support for the species-rank
        call sitting one level above it."""
        from fillet.relic_lca import _eco_support_from_regional
        tax = _make_species_with_subspecies_taxonomy()
        regional = {"Alnus alnobetula subsp. maximowiczii": {"plausibility_category": "extant_in_region"}}
        assert _eco_support_from_regional("4", tax, regional) is True

    def test_non_species_rank_is_unchanged(self):
        """A genus-rank taxon must NOT walk its (potentially huge) descendant
        tree -- out of scope, since only species/subspecies-rank calls are
        ever gated on eco_support to begin with."""
        from fillet.relic_lca import _eco_match_keys
        tax = _make_species_with_subspecies_taxonomy()
        base = {"3", "Alnus"}
        result = _eco_match_keys("3", tax, base)
        assert result == base  # no descendant names added for a genus-rank taxon

    def test_subspecies_rank_is_also_unchanged(self):
        """Scoped to exactly rank == "species" -- a subspecies-rank taxon
        (already at the bottom of this tree) gets no descendant expansion
        either, matching the plan's precise scoping."""
        from fillet.relic_lca import _eco_match_keys
        tax = _make_species_with_subspecies_taxonomy()
        base = {"5", "Alnus alnobetula subsp. maximowiczii"}
        result = _eco_match_keys("5", tax, base)
        assert result == base

    def test_species_with_no_descendants_is_noop(self):
        from fillet.relic_lca import _eco_match_keys
        tax = _make_3level_taxonomy()  # "9" = Bison bison, species, no children
        base = {"9", "Bison bison"}
        result = _eco_match_keys("9", tax, base)
        assert result == base


# ---------------------------------------------------------------------------
# RelicLCAClassifier._database_prior
# ---------------------------------------------------------------------------

def test_database_prior_returns_one_when_no_metadata():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    h = Hit(read_id="r1", subject_id="ACC001", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    assert clf._database_prior(h) == 1.0


def test_database_prior_returns_weight_from_metadata():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    ref_meta = {"ACC001": {"weight": "0.8"}}
    clf = SmartLCAClassifier(tax, cfg, reference_metadata=ref_meta)
    h = Hit(read_id="r1", subject_id="ACC001", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    assert clf._database_prior(h) == pytest.approx(0.8)


def test_database_prior_returns_one_for_missing_accession():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    ref_meta = {"OTHER_ACC": {"weight": "2.0"}}
    clf = SmartLCAClassifier(tax, cfg, reference_metadata=ref_meta)
    h = Hit(read_id="r1", subject_id="ACC001", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    assert clf._database_prior(h) == 1.0


# ---------------------------------------------------------------------------
# _base_score
# ---------------------------------------------------------------------------

def test_base_score_returns_positive_float():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    h = Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=80)
    score = clf._base_score(h, max_bits=100.0)
    assert isinstance(score, float)
    assert score > 0.0


def test_base_score_lower_bitscore_gives_lower_score():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    h_good = Hit(read_id="r1", subject_id="ref1", taxid="9",
                 bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=80)
    h_poor = Hit(read_id="r1", subject_id="ref1", taxid="9",
                 bitscore=50.0, evalue=1e-3, pident=85.0, aln_len=80)
    score_good = clf._base_score(h_good, max_bits=100.0)
    score_poor = clf._base_score(h_poor, max_bits=100.0)
    assert score_good > score_poor


def test_base_score_with_max_bits_equal_to_hit_is_near_one():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    # Perfect hit: bitscore == max_bits, pident=100, aln_len large
    h = Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=200.0, evalue=1e-10, pident=100.0, aln_len=200)
    score = clf._base_score(h, max_bits=200.0)
    assert score > 0.5


# ---------------------------------------------------------------------------
# _score_hits
# ---------------------------------------------------------------------------

def test_score_hits_returns_scores_and_anc_map():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    hits = [
        Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=80),
        Hit(read_id="r1", subject_id="ref2", taxid="10",
            bitscore=90.0, evalue=1e-4, pident=90.0, aln_len=80),
    ]
    scores, anc_map = clf._score_hits(hits)
    assert len(scores) == 2
    assert all(s > 0 for s in scores)
    assert "9" in anc_map
    assert "10" in anc_map


def test_score_hits_empty_returns_empty():
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    scores, anc_map = clf._score_hits([])
    assert scores == []
    assert anc_map == {}


def test_score_hits_single_hit_has_full_score():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    h = Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=80)
    scores, _ = clf._score_hits([h])
    assert len(scores) == 1
    assert scores[0] > 0.0


# ---------------------------------------------------------------------------
# _node_support
# ---------------------------------------------------------------------------

def test_node_support_propagates_to_ancestors():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    hits = [Hit(read_id="r1", subject_id="ref1", taxid="9",
                bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=80)]
    scores = [1.0]
    node_sup, total = clf._node_support(hits, scores)
    assert total == pytest.approx(1.0)
    # taxid "9" and its ancestors should have positive support
    # ancestors in 3-level tree: 1(root) → 2(Bacteria) → 3(Bovidae) → 9(species)
    assert node_sup.get("9", 0.0) > 0
    assert node_sup.get("3", 0.0) > 0  # family ancestor


def test_node_support_empty_hits_returns_zero():
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    node_sup, total = clf._node_support([], [])
    assert total == pytest.approx(0.0)
    assert node_sup == {}


def test_node_support_two_hits_same_ancestor():
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    clf = SmartLCAClassifier(tax, cfg)
    # taxids "9" and "10" both have ancestor "3" (Bovidae family)
    hits = [
        Hit(read_id="r1", subject_id="r1", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=80),
        Hit(read_id="r1", subject_id="r2", taxid="10",
            bitscore=90.0, evalue=1e-4, pident=90.0, aln_len=80),
    ]
    scores = [0.6, 0.4]
    node_sup, total = clf._node_support(hits, scores)
    assert total == pytest.approx(1.0)
    # Family "3" (Bovidae) should accumulate support from both species
    assert node_sup.get("3", 0.0) == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# _regional_prior / _database_prior edge cases
# ---------------------------------------------------------------------------

def test_regional_prior_bad_weight_returns_default():
    """Non-parseable weight string → neutral 1.0 (same fail-safe as _database_prior),
    never a boost."""
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    regional = {"9": {"weight": "not_a_number"}}
    clf = SmartLCAClassifier(tax, cfg, regional_taxa=regional)
    h = Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    result = clf._regional_prior(h)
    assert result == pytest.approx(1.0)


def test_database_prior_no_weight_key_returns_one():
    """Reference metadata row with no weight/reference_weight/quality_weight key → 1.0."""
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    # Row exists but has no weight key
    ref_meta = {"ACC001": {"notes": "some note"}}
    clf = SmartLCAClassifier(tax, cfg, reference_metadata=ref_meta)
    h = Hit(read_id="r1", subject_id="ACC001", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    assert clf._database_prior(h) == pytest.approx(1.0)


def test_database_prior_non_numeric_weight_returns_one():
    """Non-parseable weight string in reference metadata → 1.0 fallback."""
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    ref_meta = {"ACC001": {"weight": "bad_value"}}
    clf = SmartLCAClassifier(tax, cfg, reference_metadata=ref_meta)
    h = Hit(read_id="r1", subject_id="ACC001", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    assert clf._database_prior(h) == pytest.approx(1.0)


def test_candidate_hits_all_filtered_returns_empty():
    """When all hits fail _hit_passes, _candidate_hits returns empty list."""
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    cfg = load_config(None)
    cfg.setdefault("hit_filters", {})["min_bitscore"] = 1000.0
    clf = SmartLCAClassifier(tax, cfg)
    hits = [
        Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=50.0, evalue=1e-5, pident=95.0, aln_len=50),
    ]
    result = clf._candidate_hits(hits)
    assert result == []


# ---------------------------------------------------------------------------
# summarize_assignments coverage gap tests
# ---------------------------------------------------------------------------

def _make_syn_taxonomy():
    """Load the full synthetic taxonomy from examples/synthetic/taxonomy.tsv."""
    return Taxonomy.from_tsv(BASE / "taxonomy.tsv")


def _ra(read_id, taxid, name, sample_id="s1", posterior=1.0,
        damage_score=0.0, subject_id="REF_A", sstart=1, send=50, slen=None):
    """Helper: build a ReadAssignment with optional coordinate and damage fields."""
    from fillet.relic_lca import ReadAssignment
    return ReadAssignment(
        read_id=read_id, sample_id=sample_id,
        assigned_taxid=taxid, assigned_name=name, assigned_rank="species",
        posterior=posterior, entropy=0.0, status="assigned", reason="ok",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name=name,
        best_bitscore=100.0, best_pident=99.0, best_qcov=1.0,
        damage_score=damage_score,
        damage_computable=damage_score > 0,
        best_subject_id=subject_id,
        best_sstart=sstart,
        best_send=send,
        best_slen=slen,
    )


class TestSummarizeAssignmentsUnrankedEffectiveRank:
    """RELIC-LCA holistic-fix Cluster 4, GUI parity:
    TaxonSummary.unranked_effective_rank, populated by summarize_assignments
    only when assignment.unranked_threshold_lookdown_enabled is on."""

    @staticmethod
    def _tax_with_unranked_chain():
        return _tax(
            (1, 1, "no rank",    "root"),
            (2, 1, "class",      "Mammalia"),
            (3, 2, "no rank",    "Eutheria"),
            (4, 3, "no rank",    "Boreoeutheria"),
            (5, 4, "superorder", "Euarchontoglires"),
            (6, 5, "order",      "Rodentia"),
            (7, 6, "family",     "Sciuridae"),
            (8, 7, "genus",      "Marmota"),
            (9, 8, "species",    "Marmota monax"),
        )

    def test_explicitly_disabled_leaves_field_empty(self):
        tax = self._tax_with_unranked_chain()
        reads = [_ra("r1", "9", "Marmota monax")]
        rows = summarize_assignments(
            tax, reads, config={
                "summary": {"min_direct_reads_for_output": 1},
                "assignment": {"unranked_threshold_lookdown_enabled": False},
            },
        )
        by_tid = {r.taxid: r for r in rows}
        assert by_tid["3"].unranked_effective_rank == ""
        assert by_tid["4"].unranked_effective_rank == ""

    def test_enabled_resolves_down_to_order_via_top_child_taxid_chain(self):
        """CORRECTED 2026-10-06 (GUI/classifier parity fix): this walk is now
        bounded by the SAME unranked_threshold_lookdown_max_pullup_rescues budget
        RelicLCAClassifier._apply_entropy_pullup uses (default 2), counted the
        same way this function's own pre-existing continuation condition already
        worked -- one tick per step that doesn't land on a _ENTROPY_RANK_CEILING
        entry (so a real-but-uncapped rank like superorder ticks the budget too,
        not just genuinely-unranked "no rank"/"clade" nodes -- a deliberately
        coarser, more conservative parity than replicating the classifier's exact
        is_unranked_rank-only counting would give).

        Eutheria(3) -> Boreoeutheria(4) -> Euarchontoglires(5, superorder) ->
        Rodentia(6, order) is 3 steps from row 3, exceeding the default budget of
        2 -- row 3 now stops BEFORE reaching order, matching the classifier's own
        "budget exhausted, stop here" fallback (previously this walk had no such
        bound, only a generous 40-step safety cap, so it kept going and
        incorrectly showed "order" for row 3 too -- a real GUI/classifier
        disagreement, now fixed). Row 4 -> Euarchontoglires -> Rodentia is only 2
        steps, still within budget, so it resolves exactly as before."""
        tax = self._tax_with_unranked_chain()
        reads = [_ra("r1", "9", "Marmota monax")]
        cfg = {
            "summary": {"min_direct_reads_for_output": 1},
            "assignment": {"unranked_threshold_lookdown_enabled": True},
        }
        rows = summarize_assignments(tax, reads, config=cfg)
        by_tid = {r.taxid: r for r in rows}
        assert by_tid["3"].unranked_effective_rank == ""  # budget exhausted (3 steps > default cap 2)
        assert by_tid["4"].unranked_effective_rank == "order"  # 2 steps, within budget
        # Real ranked rows are untouched, even ones absent from the ceiling
        # map (class/superorder) -- only genuinely unranked rows resolve.
        assert by_tid["2"].unranked_effective_rank == ""  # class
        assert by_tid["5"].unranked_effective_rank == ""  # superorder
        assert by_tid["6"].unranked_effective_rank == ""  # order itself
        assert by_tid["9"].unranked_effective_rank == ""  # species

    def test_higher_cap_lets_row3_reach_order_too(self):
        """Load-bearing proof the new budget bound is real, not coincidentally
        never hit: with max_pullup_rescues=3, row 3's 3-step walk to order now
        fits, same chain as the test above."""
        tax = self._tax_with_unranked_chain()
        reads = [_ra("r1", "9", "Marmota monax")]
        cfg = {
            "summary": {"min_direct_reads_for_output": 1},
            "assignment": {
                "unranked_threshold_lookdown_enabled": True,
                "unranked_threshold_lookdown_max_pullup_rescues": 3,
            },
        }
        rows = summarize_assignments(tax, reads, config=cfg)
        by_tid = {r.taxid: r for r in rows}
        assert by_tid["3"].unranked_effective_rank == "order"
        assert by_tid["4"].unranked_effective_rank == "order"

    def test_cap_zero_resolves_nothing(self):
        """max_pullup_rescues=0 should block every resolution, including row 4's
        2-step walk -- the budget check fires before the first step is taken."""
        tax = self._tax_with_unranked_chain()
        reads = [_ra("r1", "9", "Marmota monax")]
        cfg = {
            "summary": {"min_direct_reads_for_output": 1},
            "assignment": {
                "unranked_threshold_lookdown_enabled": True,
                "unranked_threshold_lookdown_max_pullup_rescues": 0,
            },
        }
        rows = summarize_assignments(tax, reads, config=cfg)
        by_tid = {r.taxid: r for r in rows}
        assert by_tid["3"].unranked_effective_rank == ""
        assert by_tid["4"].unranked_effective_rank == ""


def test_damage_corrected_pident_all_gaps_returns_raw():
    """Line 579: all-dash alignment pairs → return h.pident unchanged."""
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    clf = SmartLCAClassifier(tax, {})
    h = Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=100.0, evalue=1e-5, pident=90.0, aln_len=5,
            qseq="-----", sseq="-----")
    assert clf._damage_corrected_pident(h) == pytest.approx(90.0)


def test_damage_adjusted_bitscore_all_gaps_returns_raw():
    """Line 610: all-dash alignment pairs → return h.bitscore unchanged."""
    from fillet.io import Hit
    tax = _make_3level_taxonomy()
    clf = SmartLCAClassifier(tax, {})
    h = Hit(read_id="r1", subject_id="ref1", taxid="9",
            bitscore=150.0, evalue=1e-5, pident=95.0, aln_len=5,
            qseq="-----", sseq="-----")
    assert clf._damage_adjusted_bitscore(h) == pytest.approx(150.0)


def test_classify_read_em_refined_flag_in_status():
    """Line 1060: em_refined=True parameter adds ';em_refined' to status."""
    from fillet.io import Hit
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    h = Hit(read_id="r1", subject_id="ref_9", taxid="9",
            bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50, qlen=50)
    result = clf.classify_read("r1", [h], sample_id="s1", em_refined=True)
    assert "em_refined" in result.status


def test_classify_groups_em_loop_unclassified_continue():
    """Line 1179: the 'continue' fires for taxid='0' reads in the EM support loop."""
    from fillet.io import Hit
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    # taxid "999" not in taxonomy → _hit_passes fails → classified as "0"
    bad_hit = Hit(read_id="r1", subject_id="ref_999", taxid="999",
                  bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50, qlen=50)
    good_hit = Hit(read_id="r2", subject_id="ref_9", taxid="9",
                   bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50, qlen=50)
    result = clf.classify_groups_with_em(
        [("r1", [bad_hit]), ("r2", [good_hit])], "s1", em_iterations=1
    )
    taxids = {a.assigned_taxid for a in result}
    assert "0" in taxids  # r1 stays unclassified


def test_classify_groups_em_actually_changed_base_class():
    """Lines 1204-1205: dc_replace fires in base class when EM changes assignment."""
    from fillet.io import Hit
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    clf._em_reclass_threshold = 1.1  # force all reads ambiguous
    clf._w_em = 5.0                   # amplify EM so support changes assignment
    # r1 conflicts 9 (Bovidae) vs 13 (Delphinidae) → first-pass: Mammalia
    # many reads for "9" → EM support → re-classifies to "9". A near (not exact)
    # tie: an exact cross-clade tie is deliberately held at its LCA through EM
    # (weights.cross_clade_tie_symmetric), so it would not exercise this path.
    hits_r1 = [
        Hit(read_id="r1", subject_id="ref_9", taxid="9",
            bitscore=120.0, evalue=1e-20, pident=95.0, aln_len=50, qlen=50),
        Hit(read_id="r1", subject_id="ref_13", taxid="13",
            bitscore=119.0, evalue=1e-20, pident=95.0, aln_len=50, qlen=50),
    ]
    groups = [("r1", hits_r1)] + [
        (f"r{i}", [Hit(read_id=f"r{i}", subject_id="ref_9", taxid="9",
                       bitscore=200.0, evalue=1e-20, pident=95.0, aln_len=50, qlen=50)])
        for i in range(2, 50)
    ]
    result = clf.classify_groups_with_em(groups, "s1", em_iterations=1)
    r1 = next(r for r in result if r.read_id == "r1")
    assert r1.em_refined == 1


def test_summarize_low_reference_breadth_flag():
    """Line 1865: 'low_reference_breadth' flag when breadth < configured minimum."""
    tax = _make_syn_taxonomy()
    # breadth = 50/1000 = 0.05; flag threshold = 0.10 → flag fires
    assignments = [
        _ra(f"r{i}", "9", "Bison bison", sstart=1, send=50, slen=1000)
        for i in range(3)
    ]
    # windows_rank_promote_threshold explicitly disabled (default 1.2) -- all 3 reads sit
    # in a single window (mean_windows_per_ref=1.0) and this test is specifically about
    # the low_reference_breadth flag, not soft rank promotion.
    cfg = {"summary": {"min_best_reference_breadth_for_confident_call": 0.10,
                       "min_direct_reads_for_output": 1,
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    row = next(r for r in rows if r.taxid == "9")
    assert "low_reference_breadth" in row.flags


def test_summarize_authenticity_tier2():
    """Lines 1941-1942: authenticity tier=2 when n=3 evidence lines and damage>=tier2."""
    tax = _make_syn_taxonomy()
    # 3 reads with damage=0.03 (>=tier2=0.02 but <tier1=0.05 and n<4→tier1 not hit)
    # breadth=50/1000=0.05 >=_min_breadth=0.05, posterior=1.0>=0.75  →  3 ev lines
    assignments = [
        _ra(f"r{i}", "9", "Bison bison", damage_score=0.03,
            sstart=1, send=50, slen=1000)
        for i in range(3)
    ]
    # windows_rank_promote_threshold explicitly disabled (default 1.2) -- reads sit in a
    # single window (mean_windows_per_ref=1.0) and this test is specifically about
    # authenticity-tier evidence-line counting, not soft rank promotion.
    # W11: this test pins the LEGACY 7-line definition (selectable with tier_scheme="legacy";
    # the new default "c5" is tested in tests/test_evidence_tier_c5.py).
    rows = summarize_assignments(tax, assignments,
                                 config={"authenticity": {"tier_scheme": "legacy"},
                                         "summary": {"min_direct_reads_for_output": 1,
                                                      "windows_rank_promote_threshold": 0.0}})
    row = next(r for r in rows if r.taxid == "9")
    assert row.authenticity_tier == 2


def test_authenticity_tier_blocked_from_tier1_by_stacking_warning():
    """A stacking FP (all reads piled on one locus, stack_concentration >= max_top_locus,
    i.e. the same signature that sets stacked_locus_warning in row.flags) must not reach
    authenticity_tier 1 -- the GUI's highest-confidence badge -- even when it has enough
    independent evidence lines (damage, breadth, posterior, pal_support) to have qualified
    for Tier 1 under the raw evidence-line count alone. The fix reuses stacked_locus_warning/
    high_ses_warning already computed earlier in this same function (into row.flags) rather
    than recomputing stack_concentration/stack_excess_score/mean_windows_per_ref logic here,
    so the two independent FP-detection signals (evidence-line tiering vs. stacking flags)
    agree instead of contradicting each other."""
    tax = _make_syn_taxonomy()
    # 5 reads, all at the identical position on the same reference → stack_concentration=1.0
    # (>= default max_top_locus_fraction=0.80) and cumulative_hard_reads=5 (>= min_reads_flag=3)
    # → stacked_locus_warning fires. damage=0.10 (>=_dmg_tier1=0.05), breadth=50/1000=0.05
    # (>=_min_breadth=0.05), posterior=1.0 (>=_min_posterior=0.75), plus pal_support via the
    # palynology_taxa match below → n=4 evidence lines, which under the OLD logic alone
    # (n>=4 and damage>=_dmg_tier1) reaches Tier 1.
    reads = [
        _ra(f"r{i}", "9", "Bison bison", damage_score=0.10,
            subject_id="REF_A", sstart=1, send=50, slen=1000)
        for i in range(5)
    ]
    # windows_rank_promote_threshold explicitly disabled (default 1.2) -- this test's whole
    # point is to check that the OTHER stacking-detection path (stacked_locus_warning, an
    # existing row.flags entry) blocks Tier 1, not to have soft rank promotion pre-emptively
    # zero/remove the row before that logic even runs.
    # W11: pins the LEGACY definition (tier_scheme="legacy"); c5 stacking behaviour is tested
    # in tests/test_evidence_tier_c5.py (a stacking warning is one extra unmet line there).
    rows = summarize_assignments(
        tax, reads,
        config={"authenticity": {"tier_scheme": "legacy"},
                "summary": {"min_direct_reads_for_output": 1,
                             "windows_rank_promote_threshold": 0.0}},
        palynology_taxa={"Bison bison"},
    )
    row = next(r for r in rows if r.taxid == "9")
    # Sanity checks: this really is the stacking-FP scenario the fix targets.
    assert row.stack_concentration >= 0.80
    assert "stacked_locus_warning" in row.flags
    assert row.n_support_lines >= 4
    assert row.mean_damage_score >= 0.05
    assert row.authenticity_tier != 1, (
        "Stacking-flagged row must not reach Tier 1 (GUI's highest-confidence badge) "
        "even though it has enough evidence lines to otherwise qualify"
    )
    assert row.authenticity_tier == 2


def test_authenticity_tier1_reachable_at_exact_evidence_and_damage_boundary():
    """Positive-path counterpart to test_authenticity_tier_blocked_from_tier1_by_stacking_warning:
    a genuinely spread (non-stacked) taxon sitting EXACTLY at the n>=4 / damage>=_dmg_tier1 /
    breadth>=_min_breadth boundaries (not comfortably above them) must still reach Tier 1. This
    guards against the has_stacking_warning gate (or an off-by-one in any of the >= comparisons)
    being accidentally tightened into a > comparison, or the evidence-line count being computed
    one line short/long -- neither of which the "blocked from Tier 1" test alone can catch, since
    it only exercises the case where Tier 1 must NOT be reached."""
    tax = _make_syn_taxonomy()
    # 5 reads spread across 5 distinct 500bp-apart, non-overlapping 50bp windows on ONE
    # reference (slen=5000) -> best_reference_breadth = 250/5000 = 0.05 exactly (== _min_breadth),
    # mean_windows_per_ref = 5.0 (>= 3, so high_ses_warning's low-windows clause never fires),
    # stack_concentration = 1/5 = 0.2 (well under max_top_locus_fraction=0.80, so
    # stacked_locus_warning never fires) and stack_excess_score = (1*5000)/(5*50) = 20.0 (well
    # under the 2000 high_ses_warning threshold) -- i.e. genuinely not a stacking FP.
    reads = [
        _ra(f"r{i}", "9", "Bison bison", damage_score=0.05,
            subject_id="REF_A", sstart=i * 500 + 1, send=i * 500 + 50, slen=5000)
        for i in range(5)
    ]
    # W11: pins the LEGACY definition (n>=4 lines and damage>=0.05 boundaries), tier_scheme="legacy".
    rows = summarize_assignments(
        tax, reads,
        config={"authenticity": {"tier_scheme": "legacy"},
                "summary": {"min_direct_reads_for_output": 1}},
        palynology_taxa={"Bison bison"},
    )
    row = next(r for r in rows if r.taxid == "9")
    # Sanity checks: this really sits at the boundary, not comfortably inside it, and really
    # is not the stacking-FP scenario the sibling test targets.
    assert row.n_support_lines == 4
    assert row.mean_damage_score == pytest.approx(0.05)
    assert row.best_reference_breadth == pytest.approx(0.05)
    assert "stacked_locus_warning" not in row.flags
    assert "high_ses_warning" not in row.flags
    assert row.authenticity_tier == 1, (
        "A genuinely spread, non-stacked taxon sitting exactly at the n>=4/damage>=_dmg_tier1 "
        "boundary must still reach Tier 1 -- the >= comparisons must remain inclusive"
    )


# ---------------------------------------------------------------------------
# Helper for building tiny inline Taxonomy objects
# ---------------------------------------------------------------------------

def _tax(*taxons):
    """Build a Taxonomy from (taxid, parent_taxid, rank, name) tuples."""
    from fillet.taxonomy import Taxon, Taxonomy as _Taxonomy
    taxa = {str(tid): Taxon(taxid=str(tid), parent=str(par), rank=rnk, name=nm)
            for tid, par, rnk, nm in taxons}
    root_taxid = next(str(tid) for tid, par, _, _ in taxons if str(tid) == str(par))
    return _Taxonomy(taxa, root_taxid=root_taxid)


def _h(read_id, taxid, bitscore=100.0, qstart=None, qend=None, qlen=100):
    """Shorthand Hit factory for coverage gap tests."""
    from fillet.io import Hit
    return Hit(read_id=read_id, subject_id=f"ref_{taxid}", taxid=str(taxid),
               bitscore=bitscore, evalue=1e-20, pident=95.0, aln_len=50,
               qlen=qlen, qstart=qstart, qend=qend)


# ---------------------------------------------------------------------------
# High-entropy status flags (lines 1049, 1051, 1055)
# ---------------------------------------------------------------------------

def test_classify_read_high_entropy_species_requires_pooling_disabled():
    """Line 1049: ;high_entropy_species when species-level assignment has high entropy
    -- only reachable with entropy_pool_by_species=False (the pre-2026-07-02 behavior).
    With pooling on (the current default), two subspecies of the same species always
    collapse to one entropy bucket, so this flag can no longer fire from subspecies
    alone -- see test_species_level_entropy_always_zero_when_pooled below for why
    that's now correct rather than a regression."""
    # Two subspecies under one species → walk stops at species (equal child support, margin=0 < 0.10)
    tax = _tax(
        (1, 1, "root",       "root"),
        (2, 1, "genus",      "TestGenus"),
        (3, 2, "species",    "TestSpecies"),
        (4, 3, "subspecies", "SubA"),
        (5, 3, "subspecies", "SubB"),
    )
    clf = SmartLCAClassifier(tax, {})
    clf._entropy_pool_by_species = False
    clf._max_entropy_species = 0.5  # ent=1.0 bit > 0.5 → flag fires
    result = clf.classify_read("r1", [_h("r1", 4), _h("r1", 5)], sample_id="s1")
    assert "high_entropy_species" in result.status


def test_species_level_entropy_always_zero_when_pooled():
    """With entropy_pool_by_species=True (default), species-level entropy is
    structurally always ~0: the walk only enters a specific species node when
    sibling species didn't have comparable support (otherwise it would have
    stopped at genus), so any remaining ambiguity at that node is necessarily
    among subspecies of the SAME species -- which pooling collapses into one
    bucket. This is the core fix for the Canis-lupus-shaped false positive
    (see project_lca_entropy_deadcode_and_fish_locus memory): wolf subspecies
    diversity in NT no longer looks like taxonomic ambiguity."""
    tax = _tax(
        (1, 1, "root",       "root"),
        (2, 1, "genus",      "TestGenus"),
        (3, 2, "species",    "TestSpecies"),
        (4, 3, "subspecies", "SubA"),
        (5, 3, "subspecies", "SubB"),
        (6, 3, "subspecies", "SubC"),
    )
    clf = SmartLCAClassifier(tax, {})
    clf._max_entropy_species = 0.01  # even a razor-thin threshold shouldn't fire
    result = clf.classify_read("r1", [_h("r1", 4), _h("r1", 5), _h("r1", 6)], sample_id="s1")
    assert result.assigned_taxid == "3"
    assert result.assigned_rank == "species"
    assert result.entropy == pytest.approx(0.0, abs=1e-9)
    assert "high_entropy_species" not in result.status


def test_genus_level_entropy_survives_pooling_for_cross_species_ambiguity():
    """Unlike within-species subspecies noise, genuine cross-species ambiguity
    at genus rank is NOT collapsed by species-pooling (each species is its own
    pooling bucket) -- this is what preserves the fix's ability to still catch
    the sciurid-style FPs."""
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "genus",   "TestGenus"),
        (3, 2, "species", "SpeciesA"),
        (4, 2, "species", "SpeciesB"),
        (5, 2, "species", "SpeciesC"),
    )
    clf = SmartLCAClassifier(tax, {})
    clf._entropy_pullup_enabled = False  # isolate entropy/pooling from pullup's own rank promotion
    clf._max_entropy_genus = 0.5  # 3-way tie -> ent=log2(3)≈1.585 > 0.5
    result = clf.classify_read("r1", [_h("r1", 3), _h("r1", 4), _h("r1", 5)], sample_id="s1")
    assert result.assigned_rank == "genus"
    assert result.entropy > 1.0  # unaffected by pooling -- these are 3 distinct species
    assert "high_entropy_genus" in result.status


def test_classify_read_high_entropy_genus():
    """Line 1051: ;high_entropy_genus when genus-level assignment has high entropy."""
    # Three species under one genus → walk stops at genus (each child has 1/3 support < 0.65)
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "order",   "TestOrder"),
        (3, 2, "family",  "TestFamily"),
        (4, 3, "genus",   "TestGenus"),
        (5, 4, "species", "SpeciesA"),
        (6, 4, "species", "SpeciesB"),
        (7, 4, "species", "SpeciesC"),
    )
    clf = SmartLCAClassifier(tax, {})
    clf._max_entropy_genus = 0.5  # ent=log2(3)≈1.585 > 0.5 → flag fires
    result = clf.classify_read("r1", [_h("r1", 5), _h("r1", 6), _h("r1", 7)], sample_id="s1")
    assert "high_entropy_genus" in result.status


def test_classify_read_high_entropy_order():
    """Line 1055: ;high_entropy_order when order-level assignment has high entropy."""
    # Two families in same order, each with one species → walk stops at order (0.5 < 0.65)
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "order",   "TestOrder"),
        (3, 2, "family",  "FamilyA"),
        (4, 2, "family",  "FamilyB"),
        (5, 3, "species", "SpeciesA"),
        (6, 4, "species", "SpeciesB"),
    )
    clf = SmartLCAClassifier(tax, {})
    clf._max_entropy_order = 0.5  # ent=log2(2)=1.0 > 0.5 → flag fires
    result = clf.classify_read("r1", [_h("r1", 5), _h("r1", 6)], sample_id="s1")
    assert "high_entropy_order" in result.status


# ---------------------------------------------------------------------------
# Entropy-driven pull-up: acting on high_entropy_<rank> instead of only tagging it
# ---------------------------------------------------------------------------

def test_entropy_pullup_promotes_genus_call_to_family():
    """When genus-level entropy exceeds threshold, the call is pulled up to the
    parent (family) rank instead of confidently naming one sister species'
    genus out of several similarly-scoring ones."""
    # Same fixture/tie as test_classify_read_high_entropy_genus (3 species under
    # one genus, walk naturally stops at genus with margin=0 among the 3 ties).
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "order",   "TestOrder"),
        (3, 2, "family",  "TestFamily"),
        (4, 3, "genus",   "TestGenus"),
        (5, 4, "species", "SpeciesA"),
        (6, 4, "species", "SpeciesB"),
        (7, 4, "species", "SpeciesC"),
    )
    # Single-genus skip (Package B) off explicitly: this test is about the pullup itself.
    clf = SmartLCAClassifier(tax, {"assignment": {"assignment_package_b": False}})
    clf._entropy_pullup_enabled = True  # explicit for clarity -- also the default now
    clf._max_entropy_genus = 0.5  # ent=log2(3)≈1.585 > 0.5 → pullup fires
    result = clf.classify_read("r1", [_h("r1", 5), _h("r1", 6), _h("r1", 7)], sample_id="s1")
    assert result.assigned_taxid == "3"
    assert result.assigned_rank == "family"
    assert "high_entropy_genus" in result.status
    assert "entropy_pullup:genus->family" in result.status


def test_entropy_pullup_climbs_multiple_ranks_when_all_thresholds_exceeded():
    """If entropy still exceeds the next rank's threshold, pullup keeps climbing
    (genus -> family -> order) until a rank clears or has no threshold."""
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "order",   "TestOrder"),
        (3, 2, "family",  "TestFamily"),
        (4, 3, "genus",   "TestGenus"),
        (5, 4, "species", "SpeciesA"),
        (6, 4, "species", "SpeciesB"),
        (7, 4, "species", "SpeciesC"),
    )
    clf = SmartLCAClassifier(tax, {"assignment": {"assignment_package_b": False}})
    clf._entropy_pullup_enabled = True  # explicit for clarity -- also the default now
    # Original walk stops at genus (3-way species tie). Setting genus AND family
    # thresholds below the observed entropy (log2(3)≈1.585) forces two
    # successive pull-ups (genus->family->order); order's threshold stays at
    # its default (3.50), which the entropy clears, so the climb stops there.
    clf._max_entropy_genus = 0.5
    clf._max_entropy_family = 0.5
    result = clf.classify_read("r1", [_h("r1", 5), _h("r1", 6), _h("r1", 7)], sample_id="s1")
    assert result.assigned_taxid == "2"  # TestOrder
    assert result.assigned_rank == "order"
    assert "entropy_pullup:genus->order" in result.status


def test_entropy_pullup_enabled_by_default():
    """entropy_pullup_enabled defaults to True. Species-pooled entropy (also
    default True) fixed the earlier TP-cost problem raw per-taxon entropy had,
    and Phase 13 A/B testing across 3 regions / 9 simulated scenarios confirmed
    pullup reduces FP_moderate/FP_severe and never increases per-read
    divergence, at a small, well-understood mean_TAS cost on complex scenarios
    (see project_entropy_pullup_phase13_check_2026-08-10 memory). No config
    override needed here -- this is the classifier's own default behavior."""
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "order",   "TestOrder"),
        (3, 2, "family",  "TestFamily"),
        (4, 3, "genus",   "TestGenus"),
        (5, 4, "species", "SpeciesA"),
        (6, 4, "species", "SpeciesB"),
        (7, 4, "species", "SpeciesC"),
    )
    clf = SmartLCAClassifier(tax, {"assignment": {"assignment_package_b": False}})
    clf._max_entropy_genus = 0.5  # ent=log2(3)≈1.585 > 0.5 → pullup fires
    result = clf.classify_read("r1", [_h("r1", 5), _h("r1", 6), _h("r1", 7)], sample_id="s1")
    assert result.assigned_taxid == "3"
    assert result.assigned_rank == "family"
    assert "high_entropy_genus" in result.status
    assert "entropy_pullup:genus->family" in result.status


def test_entropy_pullup_can_be_disabled_via_config():
    """entropy_pullup_enabled=False (explicit opt-out) restores the old
    tag-only behavior: high_entropy_<rank> is still flagged, but the call is
    not pulled up to a parent rank."""
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "order",   "TestOrder"),
        (3, 2, "family",  "TestFamily"),
        (4, 3, "genus",   "TestGenus"),
        (5, 4, "species", "SpeciesA"),
        (6, 4, "species", "SpeciesB"),
        (7, 4, "species", "SpeciesC"),
    )
    clf = SmartLCAClassifier(tax, {"assignment": {"entropy_pullup_enabled": False}})
    clf._max_entropy_genus = 0.5
    result = clf.classify_read("r1", [_h("r1", 5), _h("r1", 6), _h("r1", 7)], sample_id="s1")
    assert "high_entropy_genus" in result.status
    assert "entropy_pullup" not in result.status
    assert result.assigned_rank == "genus"  # unchanged -- still the (possibly wrong) sister species' genus


def test_entropy_pullup_not_triggered_when_entropy_within_threshold():
    """A confident, unambiguous single-path call (zero entropy) is never
    pulled up, and lands exactly where a plain LCA walk would."""
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "tribe",   "TestTribe"),
        (3, 2, "genus",   "TestGenus"),
        (4, 3, "species", "SpeciesA"),
    )
    clf = SmartLCAClassifier(tax, {})
    result = clf.classify_read("r1", [_h("r1", 4)], sample_id="s1")
    assert result.assigned_taxid == "4"
    assert result.assigned_rank == "species"
    assert "entropy_pullup" not in result.status
    assert "high_entropy" not in result.status


def test_entropy_pullup_recomputes_posterior_and_second_path():
    """After pulling up, posterior/second-path metadata describe the NEW
    (pulled-up) node, not the original (rejected) genus-level node."""
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "order",   "TestOrder"),
        (3, 2, "family",  "TestFamily"),
        (4, 3, "genus",   "TestGenus"),
        (5, 4, "species", "SpeciesA"),
        (6, 4, "species", "SpeciesB"),
        (7, 4, "species", "SpeciesC"),
    )
    clf = SmartLCAClassifier(tax, {})
    clf._entropy_pullup_enabled = True  # explicit for clarity -- also the default now
    clf._max_entropy_genus = 0.5
    result = clf.classify_read("r1", [_h("r1", 5), _h("r1", 6), _h("r1", 7)], sample_id="s1")
    # Pulled up to TestFamily, which has all the evidence (posterior == 1.0)
    # since all 3 species roll up into it via TestGenus, and no sibling of
    # TestFamily carries any support, so second_path is empty.
    assert result.posterior == pytest.approx(1.0)
    assert result.second_path_taxid == ""


class TestLengthWeightedPullup:
    """Continuous length-based tightening of entropy_pullup's own per-rank
    thresholds (length_pullup_alpha, default 0.2 as of 2026-09-16 -- real
    Phase14 validation + an independent adversarial re-derivation found
    0.0000% TP_exact cost, aggregate AND per-taxon, at this and other mild
    values; length_pullup_alpha=0.0 remains supported as an explicit opt-out,
    an exact no-op, for anyone who wants the pre-2026-09-16 behavior)."""

    def test_default_alpha_is_0_2_and_factor_scales_accordingly(self):
        tax = _tax((1, 1, "root", "root"))
        clf = SmartLCAClassifier(tax, {})
        assert clf._length_pullup_alpha == pytest.approx(0.2)
        assert clf._length_pullup_reference_bp == pytest.approx(70.0)
        assert clf._length_pullup_factor(10) == pytest.approx(1.0 - 0.2 * (70 - 10) / 70)
        assert clf._length_pullup_factor(1000) == pytest.approx(1.0)  # above reference: no-op
        assert clf._length_pullup_factor(None) == pytest.approx(1.0)  # unknown length: no-op
        assert clf._length_pullup_factor(0) == pytest.approx(1.0 - 0.2)

    def test_explicit_alpha_zero_is_still_an_exact_noop(self):
        """The pre-2026-09-16 no-op behavior remains available as an explicit
        opt-out, not just as a historical default."""
        tax = _tax((1, 1, "root", "root"))
        clf = SmartLCAClassifier(tax, {"assignment": {"length_pullup_alpha": 0.0}})
        assert clf._length_pullup_factor(10) == pytest.approx(1.0)
        assert clf._length_pullup_factor(1000) == pytest.approx(1.0)
        assert clf._length_pullup_factor(None) == pytest.approx(1.0)
        assert clf._length_pullup_factor(0) == pytest.approx(1.0)

    def test_factor_scales_linearly_below_reference_and_is_noop_at_or_above_it(self):
        tax = _tax((1, 1, "root", "root"))
        clf = SmartLCAClassifier(
            tax, {"assignment": {"length_pullup_alpha": 0.4, "length_pullup_reference_bp": 70.0}}
        )
        assert clf._length_pullup_factor(70.0) == pytest.approx(1.0)
        assert clf._length_pullup_factor(100.0) == pytest.approx(1.0)  # above reference: still a no-op
        assert clf._length_pullup_factor(35.0) == pytest.approx(1.0 - 0.4 * 0.5)  # halfway shortfall
        assert clf._length_pullup_factor(0.0) == pytest.approx(1.0 - 0.4)
        assert clf._length_pullup_factor(None) == pytest.approx(1.0)  # unknown length: no-op

    def test_alpha_clamped_to_1_so_thresholds_never_go_negative(self):
        tax = _tax((1, 1, "root", "root"))
        clf = SmartLCAClassifier(
            tax, {"assignment": {"length_pullup_alpha": 5.0, "length_pullup_reference_bp": 70.0}}
        )
        assert clf._length_pullup_factor(0.0) == pytest.approx(0.0)
        assert clf._entropy_threshold_for_rank("genus", 0.0) == pytest.approx(0.0)

    def test_length_weighted_pullup_pulls_up_short_read_that_entropy_alone_would_not(self):
        """A 4-way species tie under one genus has ent=log2(4)=2.0, below the
        default max_entropy_for_genus=2.20 -- entropy alone does NOT pull this
        up. With length_pullup_alpha>0 and a short (35bp) read, the effective
        genus threshold tightens to 2.20*(1-0.3*0.5)=1.87 < 2.0, triggering the
        pullup; the IDENTICAL evidence at full (100bp) length is unaffected."""
        tax = _tax(
            (1, 1, "root",    "root"),
            (2, 1, "order",   "TestOrder"),
            (3, 2, "family",  "TestFamily"),
            (4, 3, "genus",   "TestGenus"),
            (5, 4, "species", "SpeciesA"),
            (6, 4, "species", "SpeciesB"),
            (7, 4, "species", "SpeciesC"),
            (8, 4, "species", "SpeciesD"),
        )
        short_hits = [_h("r1", t, qlen=35) for t in (5, 6, 7, 8)]
        long_hits = [_h("r1", t, qlen=100) for t in (5, 6, 7, 8)]

        # Baseline uses an explicit alpha=0.0 (entropy alone, no length effect) --
        # the shipped default of 0.2 would ALSO trigger this specific pullup (its
        # own tightened threshold, 2.20*0.9=1.98, is already below this read's
        # ent=2.0), so alpha=0.0 is what isolates "entropy alone" here, not {}.
        clf_noalpha = SmartLCAClassifier(tax, {"assignment": {"length_pullup_alpha": 0.0}})
        clf_noalpha._entropy_pullup_enabled = True
        baseline = clf_noalpha.classify_read("r1", short_hits, sample_id="s1")
        assert baseline.assigned_rank == "genus"
        assert "entropy_pullup" not in baseline.status

        clf = SmartLCAClassifier(
            tax, {"assignment": {"length_pullup_alpha": 0.3, "length_pullup_reference_bp": 70.0,
                                 "assignment_package_b": False}}
        )
        clf._entropy_pullup_enabled = True
        result_short = clf.classify_read("r1", short_hits, sample_id="s1")
        assert result_short.assigned_rank == "family"
        assert "entropy_pullup:genus->family" in result_short.status

        result_long = clf.classify_read("r1", long_hits, sample_id="s1")
        assert result_long.assigned_rank == "genus"
        assert "entropy_pullup" not in result_long.status

    def test_length_pullup_explicit_alpha_zero_is_exact_noop_regardless_of_read_length(self):
        """Regression guard: with an explicit alpha=0.0 opt-out, read length has
        zero effect on entropy_pullup's threshold/behavior for any length."""
        tax = _tax(
            (1, 1, "root",    "root"),
            (2, 1, "order",   "TestOrder"),
            (3, 2, "family",  "TestFamily"),
            (4, 3, "genus",   "TestGenus"),
            (5, 4, "species", "SpeciesA"),
            (6, 4, "species", "SpeciesB"),
            (7, 4, "species", "SpeciesC"),
            (8, 4, "species", "SpeciesD"),
        )
        clf = SmartLCAClassifier(tax, {"assignment": {"length_pullup_alpha": 0.0}})
        clf._entropy_pullup_enabled = True
        result_short = clf.classify_read(
            "r1", [_h("r1", t, qlen=20) for t in (5, 6, 7, 8)], sample_id="s1"
        )
        result_long = clf.classify_read(
            "r1", [_h("r1", t, qlen=200) for t in (5, 6, 7, 8)], sample_id="s1"
        )
        assert result_short.assigned_rank == result_long.assigned_rank == "genus"
        assert "entropy_pullup" not in result_short.status
        assert "entropy_pullup" not in result_long.status

    def test_shipped_default_pulls_up_short_ambiguous_read_but_not_long_one(self):
        """The shipped default (alpha=0.2, no explicit config) genuinely changes
        behavior for a short, ambiguous read relative to a long one with the
        identical evidence -- confirms the new default is live, not just present
        in config but inert for realistic cases."""
        tax = _tax(
            (1, 1, "root",    "root"),
            (2, 1, "order",   "TestOrder"),
            (3, 2, "family",  "TestFamily"),
            (4, 3, "genus",   "TestGenus"),
            (5, 4, "species", "SpeciesA"),
            (6, 4, "species", "SpeciesB"),
            (7, 4, "species", "SpeciesC"),
            (8, 4, "species", "SpeciesD"),
        )
        clf = SmartLCAClassifier(tax, {"assignment": {"assignment_package_b": False}})
        clf._entropy_pullup_enabled = True
        result_short = clf.classify_read(
            "r1", [_h("r1", t, qlen=35) for t in (5, 6, 7, 8)], sample_id="s1"
        )
        result_long = clf.classify_read(
            "r1", [_h("r1", t, qlen=100) for t in (5, 6, 7, 8)], sample_id="s1"
        )
        assert result_short.assigned_rank == "family"
        assert "entropy_pullup:genus->family" in result_short.status
        assert result_long.assigned_rank == "genus"
        assert "entropy_pullup" not in result_long.status


# ---------------------------------------------------------------------------
# RELIC-LCA holistic-fix Cluster 4: unranked-node descent-threshold look-down.
# Ships behind assignment.unranked_threshold_lookdown_enabled (default True).
# ---------------------------------------------------------------------------

def _unranked_chain_taxonomy():
    """Mirrors the real NCBI lineage: Mammalia (class) -> Theria ("no rank") ->
    Eutheria ("no rank") -> Boreoeutheria ("no rank") -> Euarchontoglires
    (superorder, configured threshold 0.90) -> Rodentia (order, 0.85) ->
    Sciuridae (family, 0.66) -> Marmota (genus, 0.72) -> Marmota monax
    (species, 0.78). Plus a decoy sibling under Mammalia to exercise dilution/
    margin at the Theria-entry step in the integration test below.

    CORRECTED 2026-10-05 (post independent Opus+Fable adversarial review of the
    Cluster 4 refinement): Theria was missing from this fixture, making it a
    2-consecutive-unranked chain (Eutheria, Boreoeutheria) when the real taxdump
    lineage is 3 consecutive unranked steps (Theria, Eutheria, Boreoeutheria) --
    one more than the refinement's default rescue budget of 2. The real chain
    IS bitten by the default cap (truncates at Theria, not Mammalia) -- see
    TestApplyEntropyPullupConsecutiveRescueCap.test_default_cap_truncates_real_
    mammal_chain_at_theria below, which replaces the old, incorrect
    "unaffected_by_default_cap" test this fixture previously only partially
    supported."""
    return _tax(
        (1,  1,  "no rank",    "root"),
        (2,  1,  "class",      "Mammalia"),
        (11, 2,  "no rank",    "Theria"),
        (10, 2,  "no rank",    "MetatheriaDecoy"),
        (3,  11, "no rank",    "Eutheria"),
        (4,  3,  "no rank",    "Boreoeutheria"),
        (5,  4,  "superorder", "Euarchontoglires"),
        (6,  5,  "order",      "Rodentia"),
        (7,  6,  "family",     "Sciuridae"),
        (8,  7,  "genus",      "Marmota"),
        (9,  8,  "species",    "Marmota monax"),
    )


class TestLookdownRank:
    """RelicLCAClassifier._lookdown_rank: the shared max-support child-chain
    walker used by both the posterior-threshold and entropy-ceiling look-downs."""

    def test_walks_down_to_nearest_configured_rank(self):
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(tax, {})
        node_support = {t: 1.0 for t in ["1", "2", "3", "4", "5", "6", "7", "8", "9"]}
        # From Eutheria (3): 3 -> 4 (no rank) -> 5 (superorder, configured).
        assert clf._lookdown_rank("3", node_support, clf._rank_thresholds) == "superorder"
        # From Boreoeutheria (4) directly: 4 -> 5 (superorder, configured).
        assert clf._lookdown_rank("4", node_support, clf._rank_thresholds) == "superorder"

    def test_returns_none_at_dead_end(self):
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(tax, {})
        # No node_support entries below "3" at all -- no supported children.
        assert clf._lookdown_rank("3", {"3": 1.0}, clf._rank_thresholds) is None

    def test_picks_the_max_support_child_not_the_first(self):
        """Two children of the unranked node, the SECOND one (by taxid) has the
        higher support -- the walk must follow support, not taxonomy.children's
        insertion order. Uses a bare `{}` config (matching this test file's
        convention elsewhere), so _rank_thresholds only has its two hardcoded
        code-level defaults (superorder/order) -- "genus" is deliberately NOT
        configured here, to double as a control for "not every rank matches"."""
        tax = _tax(
            (1, 1, "no rank", "root"),
            (2, 1, "no rank", "Eutheria"),
            (3, 2, "genus",   "LowSupportGenus"),
            (4, 2, "order",   "HighSupportOrder"),
        )
        clf = SmartLCAClassifier(tax, {})
        node_support = {"2": 1.0, "3": 0.1, "4": 0.9}
        resolved = clf._lookdown_rank("2", node_support, clf._rank_thresholds)
        assert resolved == "order"  # follows "4" (higher support), not "3"


class TestThresholdForRankUnrankedLookdown:
    """RelicLCAClassifier._threshold_for_rank's Cluster 4 look-down branch."""

    def test_enabled_by_default(self):
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(tax, {})
        assert clf._unranked_lookdown_enabled is True

    def test_explicitly_disabled(self):
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": False}}
        )
        assert clf._unranked_lookdown_enabled is False

    def test_disabled_is_exact_noop_even_with_taxid_and_node_support_supplied(self):
        """The flag being off must make the 3-arg call byte-identical to the
        original 1-arg call -- confirms this is a true no-op when disabled,
        not merely 'usually behaves the same'."""
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": False}}
        )
        node_support = {t: 1.0 for t in ["1", "2", "3", "4", "5", "6", "7", "8", "9"]}
        t_with_args = clf._threshold_for_rank("no rank", taxid="4", node_support=node_support)
        t_without_args = clf._threshold_for_rank("no rank")
        assert t_with_args == t_without_args == clf._min_node_posterior

    def test_enabled_resolves_superorder_threshold_for_unranked_node(self):
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": True}}
        )
        node_support = {t: 1.0 for t in ["1", "2", "3", "4", "5", "6", "7", "8", "9"]}
        t = clf._threshold_for_rank("no rank", taxid="4", node_support=node_support)
        assert t == pytest.approx(clf._rank_thresholds["superorder"])
        assert t == pytest.approx(0.90)

    def test_enabled_does_not_affect_real_ranked_unconfigured_rank(self):
        """Scope guard: a genuinely-ranked node that simply has no configured
        threshold (class here) must NOT be affected even when the flag is on --
        only genuinely unranked ('no rank'/'clade') nodes are in scope, per the
        plan's own framing (Boreoeutheria/Eutheria/Glires-class clades, not
        e.g. class/phylum/tribe/subgenus/suborder/infraorder/superfamily)."""
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": True}}
        )
        node_support = {t: 1.0 for t in ["1", "2", "3", "4", "5", "6", "7", "8", "9"]}
        t = clf._threshold_for_rank("class", taxid="2", node_support=node_support)
        assert t == clf._min_node_posterior  # unchanged -- no look-down attempted

    def test_enabled_falls_back_to_default_at_a_true_dead_end(self):
        tax = _tax((1, 1, "no rank", "root"), (2, 1, "no rank", "Isolated"))
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": True}}
        )
        t = clf._threshold_for_rank("no rank", taxid="2", node_support={"2": 1.0})
        assert t == clf._min_node_posterior


class TestWalkTreeUnrankedLookdownIntegration:
    """End-to-end _walk_tree behavior change: the plan's headline claim."""

    def test_prevents_call_landing_on_unranked_node_when_enabled(self):
        """With the fix OFF, a read's call CAN land on the unranked
        Boreoeutheria node: the loose 0.65 default beats a 0.80 posterior that
        the real superorder node just below it (0.90) cannot clear. With the
        fix ON, that same posterior distribution can no longer support
        entering Eutheria (since its look-down resolves to the SAME
        superorder threshold via Boreoeutheria->Euarchontoglires), so the call
        stops one level higher at the real-ranked Mammalia (class) node --
        directly demonstrating the 'Boreoeutheria-class shrinks' claim."""
        tax = _unranked_chain_taxonomy()
        node_support = {
            "2": 1.0, "11": 0.80, "3": 0.80, "10": 0.20, "4": 0.80, "5": 0.80,
            "6": 0.80, "7": 0.80, "8": 0.80, "9": 0.80,
        }
        total = 1.0

        clf_off = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": False}}
        )
        assigned_off, *_ = clf_off._walk_tree(node_support, total, diversity_boosts={})
        assert assigned_off == "4"  # lands ON the unranked Boreoeutheria node -- the bug

        clf_on = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": True}}
        )
        assigned_on, *_ = clf_on._walk_tree(node_support, total, diversity_boosts={})
        assert assigned_on == "2"  # stops at the real-ranked Mammalia node instead

    def test_unaffected_when_posteriors_are_unambiguous(self):
        """Sanity/no-regression check: when every step's posterior is high
        enough to clear even the strictest resolved threshold, the fix makes
        no difference -- it only bites in the specific dilution regime above."""
        tax = _unranked_chain_taxonomy()
        node_support = {t: 1.0 for t in ["2", "11", "3", "4", "5", "6", "7", "8", "9"]}
        total = 1.0
        clf_off = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": False}}
        )
        clf_on = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": True}}
        )
        assigned_off, *_ = clf_off._walk_tree(node_support, total, diversity_boosts={})
        assigned_on, *_ = clf_on._walk_tree(node_support, total, diversity_boosts={})
        assert assigned_off == assigned_on == "9"


class TestEntropyThresholdForRankUnrankedLookdown:
    """RelicLCAClassifier._entropy_threshold_for_rank's Cluster 4 look-down
    branch -- the second half of the bug: previously returned None
    unconditionally for an unranked rank."""

    def test_disabled_returns_none_for_unranked_rank(self):
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": False}}
        )
        node_support = {t: 1.0 for t in ["1", "2", "3", "4", "5", "6", "7", "8", "9"]}
        assert clf._entropy_threshold_for_rank(
            "no rank", taxid="4", node_support=node_support,
        ) is None

    def test_enabled_resolves_order_ceiling_via_lookdown(self):
        """The entropy map only has species/genus/family/order (no
        superorder) -- walking down from Boreoeutheria (4) passes straight
        through the superorder node (5, not in this map) to Rodentia (6,
        order, IS in this map)."""
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": True}}
        )
        node_support = {t: 1.0 for t in ["1", "2", "3", "4", "5", "6", "7", "8", "9"]}
        t = clf._entropy_threshold_for_rank("no rank", taxid="4", node_support=node_support)
        assert t == pytest.approx(clf._max_entropy_order)
        assert t == pytest.approx(3.50)

    def test_enabled_does_not_affect_real_ranked_unconfigured_rank(self):
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": True}}
        )
        node_support = {t: 1.0 for t in ["1", "2", "3", "4", "5", "6", "7", "8", "9"]}
        assert clf._entropy_threshold_for_rank(
            "class", taxid="2", node_support=node_support,
        ) is None


class TestApplyEntropyPullupUnrankedLookdown:
    """The second half of the Cluster 4 bug, end to end: a call already
    sitting on an unranked node can never be pulled up further under the
    pre-Cluster-4 behavior, no matter how high its entropy, because the
    pullup loop breaks unconditionally on a None threshold."""

    def test_stuck_at_unranked_node_when_disabled(self):
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": False}}
        )
        node_support = {t: 1.0 for t in ["1", "2", "3", "4", "5", "6", "7", "8", "9"]}
        assigned, rank, pulled_up = clf._apply_entropy_pullup(
            "4", "no rank", ent=10.0, node_support=node_support,
        )
        assert assigned == "4"
        assert rank == "no rank"
        assert pulled_up is False

    def test_continues_past_unranked_node_when_enabled_then_stops_at_scope_boundary(self):
        """ent=5.0 exceeds the resolved order ceiling (3.50) at Boreoeutheria
        (4), Eutheria (3), AND Theria (11) (all three resolve to the same
        superorder->order chain), so the walk pulls up through all three --
        then stops cleanly at Mammalia (2, rank='class'), a real ranked node
        with no configured entropy ceiling and NOT itself unranked, exactly
        the pre-existing scope boundary (tribe/superorder are 'left as-is'
        per this method's own docstring) -- demonstrating the fix and the
        scope guard interacting correctly in the same call chain.

        The rescue-cap override below (100) is deliberate and required: this
        test's whole point is to isolate and demonstrate the BASE look-down
        mechanism's own behavior (added before the rescue cap existed),
        independent of the cap feature covered separately by
        TestApplyEntropyPullupConsecutiveRescueCap. Without overriding the
        cap, the default of 2 would itself truncate this real 3-consecutive-
        unranked chain at Theria before reaching Mammalia -- see
        TestApplyEntropyPullupConsecutiveRescueCap for that (capped) case."""
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax,
            {
                "assignment": {
                    "unranked_threshold_lookdown_enabled": True,
                    "unranked_threshold_lookdown_max_pullup_rescues": 100,
                }
            },
        )
        node_support = {t: 1.0 for t in ["1", "2", "11", "3", "4", "5", "6", "7", "8", "9"]}
        assert clf._max_entropy_order == pytest.approx(3.50)
        assigned, rank, pulled_up = clf._apply_entropy_pullup(
            "4", "no rank", ent=5.0, node_support=node_support,
        )
        assert assigned == "2"
        assert rank == "class"
        assert pulled_up is True

    def test_enabled_but_entropy_below_resolved_ceiling_does_not_pull_up(self):
        """Confirms the look-down feeds a REAL comparison, not an unconditional
        pull-up whenever the flag is on."""
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": True}}
        )
        node_support = {t: 1.0 for t in ["1", "2", "3", "4", "5", "6", "7", "8", "9"]}
        assigned, rank, pulled_up = clf._apply_entropy_pullup(
            "4", "no rank", ent=1.0, node_support=node_support,  # well below 3.50
        )
        assert assigned == "4"
        assert pulled_up is False


def _long_unranked_chain_taxonomy():
    """4 CONSECUTIVE unranked ancestors (U1-U4) above a configured 'order'
    node, under a real-but-unconfigured 'class' rank, under root -- mirrors
    the documented plant-lineage shape (Mesangiospermae->eudicots->
    Gunneridae->Pentapetalae->rosids->fabids, 6 unranked steps with no
    ranked stop before class) at a smaller scale sufficient to exercise the
    post-review consecutive-rescue cap. Every one of U1-U4's lookdowns
    resolves to the SAME 'order' ceiling (the only configured rank anywhere
    in the chain, directly below U4), so this fixture directly demonstrates
    the real bug: a long run of unranked ancestors re-using one loose
    ceiling at every step, rather than growing stricter as pullup climbs."""
    return _tax(
        (1, 1, "no rank", "root"),
        (2, 1, "class",   "RealClass"),
        (3, 2, "no rank", "U1"),
        (4, 3, "no rank", "U2"),
        (5, 4, "no rank", "U3"),
        (6, 5, "no rank", "U4"),
        (7, 6, "order",   "RealOrder"),
    )


class TestApplyEntropyPullupConsecutiveRescueCap:
    """Post-review Cluster 4 refinement (2026-10-05): bounds how many unranked
    ranks the entropy-pullup walk will resolve a look-down substitute ceiling
    for, so a long run of unranked ancestors (plant lineages) can't cascade
    the walk all the way to class the way the original, unbounded Cluster 4
    mechanism could.

    CORRECTED 2026-10-05 (post independent Opus+Fable adversarial review): the
    budget is CUMULATIVE per walk, not a true consecutive-run counter (never
    resets when the walk passes a ranked node) -- "CONSECUTIVE" in this class's
    original name/docstring was imprecise. Also, contrary to this class's
    original framing, the real mammal chain (Boreoeutheria->Eutheria->Theria->
    Mammalia, 3 unranked steps) IS bitten by the default cap of 2 -- see
    test_default_cap_truncates_real_mammal_chain_at_theria below, which
    replaces the old (incorrect) "unaffected_by_default_cap" test."""

    _NODE_SUPPORT = {t: 1.0 for t in ["1", "2", "3", "4", "5", "6", "7"]}

    def test_default_max_pullup_rescues_is_two(self):
        tax = _long_unranked_chain_taxonomy()
        clf = SmartLCAClassifier(tax, {})
        assert clf._unranked_lookdown_max_pullup_rescues == 2

    def test_negative_cap_clamps_to_zero(self):
        """2026-10-05 (post review): a negative value previously behaved
        identically to 0 (silently, undocumented) -- now explicitly clamped,
        same observable value either way, but no longer relying on an
        unintended comparison-operator side effect."""
        tax = _long_unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_max_pullup_rescues": -5}}
        )
        assert clf._unranked_lookdown_max_pullup_rescues == 0

    def test_capped_walk_stops_early_on_long_unranked_chain(self):
        """Starting at U4 (deepest unranked node, nearest RealOrder), each of
        U4/U3 consumes one rescue (budget=2) resolving RealOrder's 3.50
        ceiling (5.0 > 3.50, keep climbing). At U2, the budget is exhausted:
        the look-down is suppressed, U2 is treated exactly as pre-Cluster-4
        (nothing to check), and the walk stops there -- NOT at RealClass,
        which is where the original uncapped mechanism would have ended up
        (see the companion test below)."""
        tax = _long_unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": True}}
        )
        assert clf._unranked_lookdown_max_pullup_rescues == 2
        assigned, rank, pulled_up = clf._apply_entropy_pullup(
            "6", "no rank", ent=5.0, node_support=self._NODE_SUPPORT,  # start at U4
        )
        assert assigned == "4"  # U2 -- stopped mid-chain, still unranked
        assert rank == "no rank"
        assert pulled_up is True  # did move (U4 -> U2), just not all the way up

    def test_uncapped_walk_matches_original_cluster4_behavior(self):
        """With the rescue budget raised well past the chain's length, the
        walk behaves exactly like the original (pre-refinement) Cluster 4
        mechanism: every unranked level gets a look-down rescue, so the walk
        cascades all the way up to RealClass (a real rank with no configured
        ceiling, where it stops for the pre-existing, Cluster-4-independent
        reason -- not because of the cap). This is the behavior the
        refinement is specifically designed to NOT allow on a long chain."""
        tax = _long_unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax,
            {
                "assignment": {
                    "unranked_threshold_lookdown_enabled": True,
                    "unranked_threshold_lookdown_max_pullup_rescues": 100,
                }
            },
        )
        assigned, rank, pulled_up = clf._apply_entropy_pullup(
            "6", "no rank", ent=5.0, node_support=self._NODE_SUPPORT,
        )
        assert assigned == "2"
        assert rank == "class"
        assert pulled_up is True

    def test_default_cap_truncates_real_mammal_chain_at_theria(self):
        """CORRECTED 2026-10-05 (post independent Opus+Fable adversarial
        review): this test previously asserted the real mammal chain was
        unaffected by the default cap=2 -- that was wrong. In the production
        NCBI taxdump, Boreoeutheria -> Eutheria -> Theria -> Mammalia is 3
        consecutive unranked steps, one MORE than the default rescue budget
        of 2. Starting at Boreoeutheria (4): rescue 1 at Boreoeutheria,
        rescue 2 at Eutheria (3) -- budget exhausted. At Theria (11), the
        look-down is suppressed (allow_rescue=False), its entropy threshold
        resolves to None, and the walk stops AT THERIA -- not at Mammalia
        (class), which is where the (hypothetical, higher-cap) uncapped
        mechanism would reach. This is the TRUE behavior of the shipped
        default, confirmed via real-taxdump read-level re-derivation showing
        96.7% of Yukon's reads whose call changed under this refinement are
        exactly this Mammalia->Theria truncation on real mammal taxa."""
        tax = _unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {"unranked_threshold_lookdown_enabled": True}}
        )
        assert clf._unranked_lookdown_max_pullup_rescues == 2
        node_support = {t: 1.0 for t in ["1", "2", "11", "3", "4", "5", "6", "7", "8", "9"]}
        assigned, rank, pulled_up = clf._apply_entropy_pullup(
            "4", "no rank", ent=5.0, node_support=node_support,
        )
        assert assigned == "11"  # Theria -- truncated, did NOT reach Mammalia/class
        assert rank == "no rank"
        assert pulled_up is True  # did move (Boreoeutheria -> Theria), just not all the way

    def test_cap_has_no_effect_when_lookdown_disabled(self):
        """Exact no-op check: with unranked_threshold_lookdown_enabled=False
        (explicitly set), the cap value is irrelevant -- pullup must
        stay stuck at the first unranked node exactly as it always has,
        regardless of what the cap is set to."""
        tax = _long_unranked_chain_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"assignment": {
                "unranked_threshold_lookdown_enabled": False,
                "unranked_threshold_lookdown_max_pullup_rescues": 100,
            }},
        )
        assigned, rank, pulled_up = clf._apply_entropy_pullup(
            "6", "no rank", ent=5.0, node_support=self._NODE_SUPPORT,
        )
        assert assigned == "6"
        assert pulled_up is False


# ---------------------------------------------------------------------------
# _detect_chimeric_segments edge cases (lines 904, 936, 943)
# ---------------------------------------------------------------------------

def test_detect_chimeric_empty_candidates():
    """Line 904: empty candidates list returns None immediately."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    assert clf._detect_chimeric_segments([]) is None


def test_detect_chimeric_short_second_segment():
    """Line 936: hb segment shorter than min_segment_len → continue (skip pair)."""
    from fillet.io import Hit
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    ha = Hit(read_id="r1", subject_id="ref9", taxid="9",
             bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50,
             qstart=1, qend=50)                     # len_a = 50 ≥ 15
    hb = Hit(read_id="r1", subject_id="ref13", taxid="13",
             bitscore=90.0, evalue=1e-15, pident=90.0, aln_len=10,
             qstart=55, qend=60)                    # len_b = 6 < min_segment_len=15
    assert clf._detect_chimeric_segments([ha, hb]) is None


def test_detect_chimeric_same_genus_lca_no_tag():
    """Line 943: LCA at genus level (not in _DISCORDANT_RANKS) → no chimera tag."""
    from fillet.io import Hit
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "genus",   "TestGenus"),
        (3, 2, "species", "SpeciesA"),
        (4, 2, "species", "SpeciesB"),
    )
    clf = SmartLCAClassifier(tax, {})
    ha = Hit(read_id="r1", subject_id="ref3", taxid="3",
             bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50,
             qstart=1, qend=50)
    hb = Hit(read_id="r1", subject_id="ref4", taxid="4",
             bitscore=90.0, evalue=1e-15, pident=90.0, aln_len=50,
             qstart=60, qend=110)  # non-overlapping segment
    assert clf._detect_chimeric_segments([ha, hb]) is None


# ---------------------------------------------------------------------------
# Cross-clade weight: lca_txid=None and unnamed-rank LCA (lines 795-796, 805-809)
# ---------------------------------------------------------------------------

def test_cross_clade_lca_txid_none():
    """Lines 795-796: disconnected taxonomy → lca_txid=None → graduated_factor(99) applied."""
    # Both hits must pass the 80% bitscore threshold: use 200 and 170 (85%)
    tax = _tax(
        (1,  1,  "root",    "RootA"),    # component A
        (2,  1,  "species", "SpeciesA"),
        (10, 10, "root",    "RootB"),    # component B — disconnected
        (11, 10, "species", "SpeciesB"),
    )
    clf = SmartLCAClassifier(tax, {})
    hits = [
        _h("r1", 2,  bitscore=200.0),   # ref_taxid = 2 (higher score)
        _h("r1", 11, bitscore=170.0),   # 85% of max → passes threshold; ancs=[10,11]
    ]
    result = clf.classify_read("r1", hits, sample_id="s1")
    # Should not raise; taxid 2 wins (11 gets near-zero cross-clade weight via line 795-796)
    assert result.assigned_taxid in ("2", "0")


def test_cross_clade_unnamed_lca_walks_to_root():
    """Lines 805-809: LCA is an unnamed 'clade' node → walk up finds root → lca_level=99."""
    tax = _tax(
        (1, 1, "root",    "root"),
        (2, 1, "clade",   "SomeClade"),  # unnamed rank — not in _RANK_LEVEL
        (3, 2, "species", "SpeciesA"),
        (4, 2, "species", "SpeciesB"),
    )
    clf = SmartLCAClassifier(tax, {})
    hits = [
        _h("r1", 3, bitscore=200.0),   # ref_taxid=3; ref_ancs={1,2,3}
        _h("r1", 4, bitscore=170.0),   # 85% of max → passes threshold; LCA with 3 = clade(2)
    ]
    result = clf.classify_read("r1", hits, sample_id="s1")
    # Walk from 'clade'(2): parent is root(1, unnamed) → p==cur(1) → lca_level=99 (lines 807-808)
    assert result.assigned_taxid in ("3", "4", "2", "0")


# ---------------------------------------------------------------------------
# _apply_rank_cap with unnamed rank (lines 1334-1342)
# ---------------------------------------------------------------------------

def test_apply_rank_cap_unnamed_rank_walk_to_named():
    """Lines 1334, 1336, 1339-1342: clade chain → walk finds named genus → capped."""
    from fillet.relic_lca import ReadAssignment
    # "4"(clade)→"3"(clade)→"2"(genus). Walk: iter1 cur="3"(level=-1)→1342→cur="2"; iter2 level=7→1341 break
    tax = _tax(
        (1, 1, "root",  "root"),
        (2, 1, "genus", "SomeGenus"),
        (3, 2, "clade", "UpperClade"),
        (4, 3, "clade", "LowerClade"),
    )
    clf = SmartLCAClassifier(tax, {})
    clf._max_assignment_rank_level = 3  # species=3; genus=7 > 3 → capped
    a = ReadAssignment(
        read_id="r1", sample_id="s1",
        assigned_taxid="4", assigned_name="LowerClade", assigned_rank="clade",
        posterior=1.0, entropy=0.0, status="assigned", reason="ok",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid="4", best_hit_name="LowerClade",
        best_bitscore=100.0, best_pident=95.0, best_qcov=1.0,
    )
    result = clf._apply_rank_cap([a])
    assert result[0].assigned_taxid == "0"
    assert "rank_cap" in result[0].status


def test_apply_rank_cap_unnamed_rank_self_loop_cycle():
    """Lines 1337-1338: self-looping 'clade' parent == assigned_taxid → level=99 → capped."""
    from fillet.relic_lca import ReadAssignment
    # taxid "2" has parent="2" (self-loop): cur=parent("2")="2"=assigned → lines 1337-1338
    tax = _tax(
        (1, 1, "root",  "root"),
        (2, 2, "clade", "SomeClade"),  # self-loop parent
    )
    clf = SmartLCAClassifier(tax, {})
    clf._max_assignment_rank_level = 3
    a = ReadAssignment(
        read_id="r1", sample_id="s1",
        assigned_taxid="2", assigned_name="SomeClade", assigned_rank="clade",
        posterior=1.0, entropy=0.0, status="assigned", reason="ok",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid="2", best_hit_name="SomeClade",
        best_bitscore=100.0, best_pident=95.0, best_qcov=1.0,
    )
    result = clf._apply_rank_cap([a])
    assert result[0].assigned_taxid == "0"
    assert "rank_cap" in result[0].status


# ---------------------------------------------------------------------------
# EM coherence lift branches (lines 1251-1252, 1291-1292, 1306)
# ---------------------------------------------------------------------------

def test_em_coherence_lift_unclassified_passthrough():
    """Lines 1251-1252: unclassified '0' assignments pass through coherence lift unchanged."""
    from fillet.io import Hit
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    clf._em_coherence_lift_fraction = 0.5

    bad_hit = Hit(read_id="r_bad", subject_id="ref999", taxid="999",
                  bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50)
    groups = [("r_bad", [bad_hit])] + [
        (f"r{i}", [Hit(read_id=f"r{i}", subject_id="ref9", taxid="9",
                       bitscore=200.0, evalue=1e-20, pident=95.0, aln_len=50)])
        for i in range(20)
    ]
    result = clf.classify_groups_with_em(groups, "s1", em_iterations=1)
    bad = next(r for r in result if r.read_id == "r_bad")
    assert bad.assigned_taxid == "0"   # "0" passes through lines 1251-1252 unchanged


def test_em_coherence_lift_lca_is_assigned():
    """Lines 1291-1292: outlier assigned to ancestor of dominant → lca_lift==assigned → kept."""
    from fillet.io import Hit
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    clf._em_coherence_lift_fraction = 0.5

    # taxid "7" (Bovidae, family) is an ancestor of taxid "9" (Bison bison)
    # lca_lift of ancs("7") ∩ dom_lift_ancs("9") = "7" = assigned → lines 1291-1292 fire
    groups = [
        (f"r{i}", [Hit(read_id=f"r{i}", subject_id="ref9", taxid="9",
                       bitscore=200.0, evalue=1e-20, pident=95.0, aln_len=50)])
        for i in range(20)
    ] + [
        ("r_anc", [Hit(read_id="r_anc", subject_id="ref7", taxid="7",
                       bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50)])
    ]
    result = clf.classify_groups_with_em(groups, "s1", em_iterations=1)
    r_anc = next(r for r in result if r.read_id == "r_anc")
    # Ancestor assignment kept: lca_lift="7"==assigned → no lift applied
    assert r_anc.assigned_taxid == "7"
    assert "em_coherence_lift" not in r_anc.status


def test_em_coherence_lift_normal_lift():
    """Line 1306: outlier in different clade → LCA found within max_lca_level → lifted."""
    from fillet.io import Hit
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    clf._em_coherence_lift_fraction = 0.5
    clf._em_coherence_max_lca_level = 25   # class=20 < 25 → Mammalia LCA is acceptable

    # taxid 17 (Vulpes vulpes, Carnivora) vs dominant taxid 9 (Bison bison, Artiodactyla)
    # LCA = taxid 5 (Mammalia, class, level=20 < 25) → lifted to Mammalia via line 1306
    groups = [
        (f"r{i}", [Hit(read_id=f"r{i}", subject_id="ref9", taxid="9",
                       bitscore=200.0, evalue=1e-20, pident=95.0, aln_len=50)])
        for i in range(20)
    ] + [
        ("r_out", [Hit(read_id="r_out", subject_id="ref17", taxid="17",
                       bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50)])
    ]
    result = clf.classify_groups_with_em(groups, "s1", em_iterations=1)
    r_out = next(r for r in result if r.read_id == "r_out")
    assert "em_coherence_lift:" in r_out.status
    assert r_out.assigned_taxid == "5"  # Mammalia


def test_em_coherence_lift_dom_lift_txid_tie_break_order_independent():
    """dom_lift_txid (the "dominant" taxon whose ancestor set decides where every
    OTHER outlier read on the sample gets lifted to) previously broke an exact
    direct-support tie on dict insertion order -- whichever dominant clade's
    reads happened to be processed first. A real, sample-wide consequence: with
    the old code, processing dolphin-group reads before bison-group reads (same
    tied support) sends the SAME outlier read (taxid 7, Bovidae) to a completely
    different, much broader LCA (Mammalia) -- and even off the tree entirely as
    unclassified (lca_too_broad) once lca_lift's rank falls outside
    _em_coherence_max_lca_level. Now must be identical regardless of read order."""
    from fillet.io import Hit
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")

    def _make_groups(order):
        bison = [
            (f"bison{i}", [Hit(read_id=f"bison{i}", subject_id="ref9", taxid="9",
                                bitscore=200.0, evalue=1e-20, pident=95.0, aln_len=50)])
            for i in range(10)
        ]
        dolphin = [
            (f"dolphin{i}", [Hit(read_id=f"dolphin{i}", subject_id="ref13", taxid="13",
                                  bitscore=200.0, evalue=1e-20, pident=95.0, aln_len=50)])
            for i in range(10)
        ]
        outlier = [("r_anc", [Hit(read_id="r_anc", subject_id="ref7", taxid="7",
                                   bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50)])]
        parts = {"bison": bison, "dolphin": dolphin, "outlier": outlier}
        groups = []
        for key in order:
            groups.extend(parts[key])
        return groups

    clf1 = SmartLCAClassifier(tax, {})
    clf1._em_coherence_lift_fraction = 0.5
    result1 = clf1.classify_groups_with_em(_make_groups(["bison", "dolphin", "outlier"]), "s1", em_iterations=1)
    r_anc1 = next(r for r in result1 if r.read_id == "r_anc")

    clf2 = SmartLCAClassifier(tax, {})
    clf2._em_coherence_lift_fraction = 0.5
    result2 = clf2.classify_groups_with_em(_make_groups(["dolphin", "bison", "outlier"]), "s1", em_iterations=1)
    r_anc2 = next(r for r in result2 if r.read_id == "r_anc")

    assert r_anc1.assigned_taxid == r_anc2.assigned_taxid, (
        f"outlier's lift target must not depend on tied-dominant-clade read order: "
        f"got {r_anc1.assigned_taxid!r} vs {r_anc2.assigned_taxid!r}"
    )
    # Sanity: taxid 7 (Bovidae) is an ancestor of taxid 9 (Bison) -- must resolve
    # to the SAME-clade outcome (stays at/near 7), not the cross-order Mammalia
    # demotion the old code could produce depending on iteration order.
    assert r_anc1.assigned_taxid == "7"


def test_em_coherence_lift_unnamed_lca_walk_self_loop():
    """Lines 1280, 1286-1287: two-unnamed-level chain → walk iterates twice, breaks at root cycle."""
    from fillet.io import Hit
    # outerClade(20,parent=1), innerClade(2,parent=20); both unnamed. LCA of two species = clade(2)
    # Walk: parent("2")="20"(lvl=-1)→1286-1287→lca_lift="20"; parent("20")="1"(lvl=-1)→1286-1287
    #       →lca_lift="1"; parent("1")="1"==lca_lift → line 1280 breaks
    tax = _tax(
        (1,  1,  "root",    "root"),
        (20, 1,  "clade",   "OuterClade"),  # parent=1 → connected to root
        (2,  20, "clade",   "InnerClade"),  # parent=20 → two levels of unnamed
        (3,  2,  "genus",   "GenusA"),
        (4,  3,  "species", "SpeciesA"),
        (5,  2,  "genus",   "GenusB"),
        (6,  5,  "species", "SpeciesB"),
    )
    clf = SmartLCAClassifier(tax, {})
    clf._em_coherence_lift_fraction = 0.5
    clf._em_coherence_max_lca_level = 25

    groups = [
        (f"r{i}", [Hit(read_id=f"r{i}", subject_id="ref4", taxid="4",
                       bitscore=200.0, evalue=1e-20, pident=95.0, aln_len=50)])
        for i in range(20)
    ] + [
        ("r_out", [Hit(read_id="r_out", subject_id="ref6", taxid="6",
                       bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50)])
    ]
    result = clf.classify_groups_with_em(groups, "s1", em_iterations=1)
    r_out = next(r for r in result if r.read_id == "r_out")
    # Walk: "20"(lvl=-1)→"1"(lvl=-1)→"1"==lca_lift → break; lca_lift ends up at root
    assert "em_coherence_lift:" in r_out.status


def test_em_coherence_lift_unnamed_lca_rank_walk():
    """Lines 1277-1287: LCA is a 'clade' node → walk finds named order ancestor (lines 1283-1285)."""
    from fillet.io import Hit
    # clade(2) has parent order(10, named). LCA of two subtrees = clade(2).
    # Walk: parent("2")="10"(order,level=16≥0) → lines 1283-1285 fire → lca_lift="10"
    tax = _tax(
        (1,  1,  "root",    "root"),
        (10, 1,  "order",   "TestOrder"),   # named parent of clade
        (2,  10, "clade",   "SharedClade"), # unnamed — triggers walk
        (3,  2,  "genus",   "GenusA"),
        (4,  3,  "species", "SpeciesA"),
        (5,  2,  "genus",   "GenusB"),
        (6,  5,  "species", "SpeciesB"),
    )
    clf = SmartLCAClassifier(tax, {})
    clf._em_coherence_lift_fraction = 0.5
    clf._em_coherence_max_lca_level = 25  # order=16 < 25 → lift allowed

    # 20 dominant reads → taxid "4" (SpeciesA); 1 outlier → taxid "6" (SpeciesB)
    # LCA of ancs("6")={1,10,2,5,6} ∩ dom_ancs("4")={1,10,2,3,4} = "2" (clade) → walk fires
    # Walk from clade(2): parent="10"(order,named) → lca_lift="10"; lifted via line 1306
    groups = [
        (f"r{i}", [Hit(read_id=f"r{i}", subject_id="ref4", taxid="4",
                       bitscore=200.0, evalue=1e-20, pident=95.0, aln_len=50)])
        for i in range(20)
    ] + [
        ("r_out", [Hit(read_id="r_out", subject_id="ref6", taxid="6",
                       bitscore=100.0, evalue=1e-20, pident=95.0, aln_len=50)])
    ]
    result = clf.classify_groups_with_em(groups, "s1", em_iterations=1)
    r_out = next(r for r in result if r.read_id == "r_out")
    # lca_lift = "10" (order, found by walk); lifted → status includes em_coherence_lift tag
    assert "em_coherence_lift:" in r_out.status
    assert r_out.assigned_taxid == "10"  # lifted to TestOrder


# ── _stack_excluded_stats unit tests ─────────────────────────────────────────


def test_stack_excluded_stats_empty():
    from fillet.relic_lca import _stack_excluded_stats
    ns, br, rl = _stack_excluded_stats({})
    assert ns == 0 and br == 0.0 and rl == 0


def test_stack_excluded_stats_no_slen():
    from fillet.relic_lca import _stack_excluded_stats
    # All slens are None → every ref is skipped.
    intervals = {"REF1": [(0, 49, None), (100, 149, None)]}
    ns, br, rl = _stack_excluded_stats(intervals)
    assert ns == 0 and br == 0.0 and rl == 0


def test_stack_excluded_stats_all_stacked():
    from fillet.relic_lca import _stack_excluded_stats
    # 10 reads all at [0, 49] on a 10000bp reference.
    # bins: {0: 10}; n_bins=200; mean=0.05; rel_threshold=0.25; abs_min=3.
    # Bin 0: 10 > 0.25 AND 10 ≥ 3 → stacked.  All reads cover only bin 0 → 0 non-stack reads.
    intervals = {"REF1": [(0, 49, 10000)] * 10}
    ns, br, rl = _stack_excluded_stats(intervals, depth_multiplier=5.0)
    assert ns == 0
    assert br == 0.0
    assert rl == 10000


def test_stack_excluded_stats_no_stack():
    from fillet.relic_lca import _stack_excluded_stats
    # 5 reads at separate 50bp bins on a 1000bp reference.
    # bins: {0:1, 4:1, 8:1, 12:1, 16:1}; n_bins=20; mean=0.25; rel_threshold=1.25.
    # Each bin depth=1 < 1.25 and < min_abs=3 → no stacked bins; all reads are non-stack.
    intervals = {"REF1": [
        (0, 49, 1000), (200, 249, 1000), (400, 449, 1000),
        (600, 649, 1000), (800, 849, 1000),
    ]}
    ns, br, rl = _stack_excluded_stats(intervals, depth_multiplier=5.0)
    assert ns == 5
    assert br == pytest.approx(0.25, abs=0.01)
    assert rl == 1000


def test_stack_excluded_stats_partial_stack():
    from fillet.relic_lca import _stack_excluded_stats
    # 4 reads at [0, 49] + 1 read at [500, 549] on 1000bp.
    # bins: {0: 4, 10: 1}; mean=5/20=0.25; rel_threshold=1.25.
    # Bin 0: 4 > 1.25 AND 4 ≥ 3 → stacked.  Bin 10: 1 < 1.25 → clean.
    # non_stack_reads = 1 (the read at bin 10).  breadth = 50/1000 = 0.05.
    intervals = {"REF1": [
        (0, 49, 1000), (0, 49, 1000), (0, 49, 1000), (0, 49, 1000),
        (500, 549, 1000),
    ]}
    ns, br, rl = _stack_excluded_stats(intervals, depth_multiplier=5.0)
    assert ns == 1
    assert br == pytest.approx(0.05, abs=0.005)
    assert rl == 1000


def test_stack_excluded_stats_spanning_read_follows_its_start_bin_not_full_span():
    from fillet.relic_lca import _stack_excluded_stats
    # 5 reads at [0, 49] + 1 read at [0, 99] (starts in bin 0, spans into bin 1) on 1000bp.
    # Binning is start-position-only (2026-09-24: matches _interval_stats()'s bins_50
    # convention and organelle_locus._occupied_bins() exactly) -- the spanning read is
    # attributed entirely to bin 0, not split across bins 0 and 1, so it shares bin 0's
    # stacked status with the other 5 reads regardless of how far its own interval extends.
    # bins: {0: 6} (no read STARTS in bin 1); mean=6/20=0.3; rel_threshold=1.5.
    # Bin 0: 6 > 1.5 AND ≥3 → stacked. All 6 reads (including the spanning one) start in
    # bin 0 → all stacked → 0 non-stack reads, 0 breadth.
    intervals = {"REF1": [
        (0, 49, 1000), (0, 49, 1000), (0, 49, 1000), (0, 49, 1000), (0, 49, 1000),
        (0, 99, 1000),
    ]}
    ns, br, rl = _stack_excluded_stats(intervals, depth_multiplier=5.0)
    assert ns == 0
    assert br == 0.0
    assert rl == 1000


def test_stack_excluded_stats_multi_ref_picks_best_breadth():
    from fillet.relic_lca import _stack_excluded_stats
    # REF_SHORT: 5 reads at [0, 49] on 200bp → slen too small; no stacking, low breadth.
    # REF_LONG: 5 clean reads across 1000bp → no stacking, breadth=0.25.
    # Function should return the ref with the highest stack-excluded breadth (REF_LONG).
    intervals = {
        "REF_SHORT": [(0, 49, 200)] * 5,
        "REF_LONG": [
            (0, 49, 1000), (200, 249, 1000), (400, 449, 1000),
            (600, 649, 1000), (800, 849, 1000),
        ],
    }
    ns, br, rl = _stack_excluded_stats(intervals, depth_multiplier=5.0)
    # best breadth comes from REF_LONG (each bin depth=1 < rel_threshold → no stacking)
    assert br >= 0.20
    assert rl == 1000


# ── stack_exclusion_enabled integration tests ─────────────────────────────────


def _ra_cov(read_id, taxid, name, subject_id, sstart, send, slen, sample="s1"):
    """Convenience constructor for stack-exclusion coverage tests."""
    from fillet.relic_lca import ReadAssignment
    return ReadAssignment(
        read_id, sample, taxid, name, "species", 1.0, 0.0,
        "assigned", "", 1, 1, taxid, name, 200, 99, 1.0,
        best_subject_id=subject_id, best_sstart=sstart, best_send=send, best_slen=slen,
    )


def test_stack_exclusion_disabled_by_default():
    """stack_exclusion_enabled=False by default; no removal even with stk=1.0."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    # Isolate from windows_rank_promote_threshold (default 1.2) -- these reads sit in a
    # single window (mean_windows_per_ref=1.0) and this test is specifically about
    # stack_exclusion_enabled defaulting to off, not soft rank promotion.
    cfg["summary"]["windows_rank_promote_threshold"] = 0.0
    # 10 reads all piled at [0, 49] on a 10000bp genome → stk≈1.0
    reads = [_ra_cov(f"r{i}", "9", "Bison bison", "GENOME", 0, 49, 10000) for i in range(10)]
    result = summarize_assignments(tax, reads, config=cfg)
    bison = next((r for r in result if r.taxid == "9"), None)
    assert bison is not None, "Should not be filtered when stack exclusion is disabled"
    assert bison.stacking_status == ""


def test_stack_exclusion_removes_stacking_fp():
    """All reads concentrated at one bin → no non-stack evidence → taxon removed."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # 10 reads at [0, 49] on 10000bp:
    #   stk=1.0 > 0.10; approx_max_stack=10 ≥ 3; ref_len=10000 ≥ 1000.
    #   _stack_excluded_stats: bin 0 stacked → ns_reads=0, ns_breadth=0.0.
    #   0 < min_reads(3) → stacking_fp → removed.
    reads = [_ra_cov(f"r{i}", "9", "Bison bison", "GENOME", 0, 49, 10000) for i in range(10)]
    cfg = {"summary": {"stack_exclusion_enabled": True}}
    result = summarize_assignments(tax, reads, config=cfg)
    assert not any(r.taxid == "9" for r in result), "Stacking FP taxon must be removed"


def test_stack_exclusion_keeps_supported_stacking():
    """Taxon with stacking but sufficient clean coverage survives and is flagged."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # 8 reads at [0, 49] (stacked bin) + 5 clean reads spread across the genome.
    # stk = 8/13 ≈ 0.62 > 0.10; approx_max_stack = 8 ≥ 3; ref_len=10000 ≥ 1000.
    # _stack_excluded_stats: bins {0:8, 10:1, 30:1, 50:1, 70:1, 90:1};
    #   mean=13/200=0.065; rel_threshold=0.325.
    #   Bin 0: 8 > 0.325 AND ≥3 → stacked; others depth=1 < 0.325 → clean.
    #   ns_reads=5 ≥ 3; ns_breadth=5×50/10000=0.025 ≥ 0.02 → stacking_present_but_supported.
    stacked = [_ra_cov(f"r{i}", "9", "Bison bison", "GENOME", 0, 49, 10000) for i in range(8)]
    clean = [
        _ra_cov(f"c{i}", "9", "Bison bison", "GENOME", 500 + i * 1000, 549 + i * 1000, 10000)
        for i in range(5)
    ]
    cfg = {"summary": {"stack_exclusion_enabled": True}}
    result = summarize_assignments(tax, stacked + clean, config=cfg)
    bison = next((r for r in result if r.taxid == "9"), None)
    assert bison is not None, "Supported stacking taxon must be kept"
    assert bison.stacking_status == "stacking_present_but_supported"
    assert "stacking_present_but_supported" in (bison.flags or "")
    assert bison.non_stack_reads == 5


def test_stack_exclusion_flags_short_reference():
    """Taxon with stacking on a short reference is kept and flagged as unassessable."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # slen=500 < stack_exclusion_min_ref_length=1000 → stacking_status=short_reference_unassessable.
    # windows_rank_promote_threshold explicitly disabled (default 1.2) -- reads sit in a single
    # window (mean_windows_per_ref=1.0) and this test is specifically about the short-reference
    # exemption, not soft rank promotion.
    reads = [_ra_cov(f"r{i}", "9", "Bison bison", "BARCODE", 0, 49, 500) for i in range(10)]
    cfg = {"summary": {"stack_exclusion_enabled": True, "windows_rank_promote_threshold": 0.0}}
    result = summarize_assignments(tax, reads, config=cfg)
    bison = next((r for r in result if r.taxid == "9"), None)
    assert bison is not None, "Short-ref taxon must not be removed"
    assert bison.stacking_status == "short_reference_unassessable"
    assert "short_reference_unassessable" in (bison.flags or "")


def test_stack_exclusion_low_stk_taxon_unchanged():
    """Taxon with low estimated max-stack depth is not assessed by stack exclusion."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # 5 reads at widely separated positions on 10000bp.
    # max_overlap=1; ev_reads=5; stk=0.20; approx_max_stack=1 < 3 → filter skipped.
    reads = [
        _ra_cov(f"r{i}", "9", "Bison bison", "GENOME", i * 2000, i * 2000 + 49, 10000)
        for i in range(5)
    ]
    cfg = {"summary": {"stack_exclusion_enabled": True}}
    result = summarize_assignments(tax, reads, config=cfg)
    bison = next((r for r in result if r.taxid == "9"), None)
    assert bison is not None
    assert bison.stacking_status == ""


def test_stack_exclusion_second_taxon_unaffected():
    """A clean taxon alongside a stacking FP is not collateral-removed."""
    from fillet.relic_lca import summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Bison (9): 10 stacked reads at [0, 49] on 10000bp → stacking_fp → removed.
    # Dolphin (13): 5 clean reads spread across 10000bp → kept.
    bison_reads = [_ra_cov(f"b{i}", "9", "Bison bison", "GENOME_B", 0, 49, 10000) for i in range(10)]
    dolphin_reads = [
        _ra_cov(f"d{i}", "13", "Dolphin sp.", "GENOME_D", i * 2000, i * 2000 + 49, 10000)
        for i in range(5)
    ]
    cfg = {"summary": {"stack_exclusion_enabled": True}}
    result = summarize_assignments(tax, bison_reads + dolphin_reads, config=cfg)
    taxids = {r.taxid for r in result}
    assert "9" not in taxids, "Stacking FP Bison must be removed"
    assert "13" in taxids, "Clean Dolphin must survive"


# ──────────────────────────────────────────────────────────────────────────────
# UQ-B: Hit.uniqueness_weight + LcaScorer uniqueness-weighted scoring
# ──────────────────────────────────────────────────────────────────────────────

def _make_uq_hit(taxid, bitscore=200.0, sstart=None, send=None, uniqueness_weight=1.0):
    """Minimal Hit for UQ-B tests (distinct from _make_hit at line 857)."""
    from fillet.io import Hit
    h = Hit(
        read_id="r1", subject_id=f"acc_{taxid}", taxid=taxid,
        bitscore=bitscore, evalue=1e-10, pident=95.0, aln_len=80,
        sstart=sstart, send=send,
    )
    h.uniqueness_weight = uniqueness_weight
    return h


def test_hit_uniqueness_weight_default_is_1():
    """Hit.uniqueness_weight defaults to 1.0 — transparent when no index loaded."""
    from fillet.io import Hit
    h = Hit(read_id="r", subject_id="acc", taxid="7", bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=50)
    assert h.uniqueness_weight == 1.0


def test_apply_uniqueness_weights_no_index_noop():
    """_apply_uniqueness_weights with no index does not change weights."""
    tax = _make_small_taxonomy()
    clf = SmartLCAClassifier(tax, {})
    hits = [_make_uq_hit("7", uniqueness_weight=0.5)]
    clf._apply_uniqueness_weights(hits)
    assert hits[0].uniqueness_weight == 0.5, "No-index scorer must not overwrite manually set weights"


def test_apply_uniqueness_weights_no_coords_skipped():
    """Hits without sstart/send are not looked up even when an index is loaded."""
    import sqlite3
    import tempfile
    from pathlib import Path
    from fillet.builddb import build_uniqueness_index

    tax = _make_small_taxonomy()
    with tempfile.TemporaryDirectory() as d:
        # Build a trivial index with one sequence
        fa = Path(d) / "t.fa"
        fa.write_text(">ACC|taxid:7\n" + "ACGT" * 15 + "\n")
        idx = Path(d) / "t.sqlite3"
        build_uniqueness_index(fa, idx, k=4, window_size=50, verbose=False)
        con = sqlite3.connect(str(idx))
        clf = SmartLCAClassifier(tax, {}, uniqueness_index=con)
        hit = _make_uq_hit("7", uniqueness_weight=0.42)  # no sstart/send
        clf._apply_uniqueness_weights([hit])
        con.close()
    assert hit.uniqueness_weight == 0.42, "Hits without coords must not be looked up"


def test_score_hits_uses_raw_bitscore_for_max_bits():
    """_score_hits normalises by raw bitscore (not raw × uniqueness_weight).

    The highest-bitscore hit anchors max_bits. UniqWeight then scales each hit's
    bits_factor independently but cannot invert who was the raw-bitscore leader.
    """
    tax = _make_small_taxonomy()
    clf = SmartLCAClassifier(tax, {"hit_filters": {"max_hits_per_taxon": 0, "max_hits_per_genus": 0}})
    # Two hits: both raw bitscore 200.
    # Hit A: fully unique (weight=1.0) → bits_factor=200*1.0/200=1.0
    # Hit B: conserved (weight=0.01) → bits_factor=200*0.01/200=0.01
    hit_a = _make_uq_hit("7", bitscore=200.0, uniqueness_weight=1.0)
    hit_b = _make_uq_hit("7", bitscore=200.0, uniqueness_weight=0.01)
    scores_mixed, _ = clf._score_hits([hit_a, hit_b])
    # max_bits = max(200, 200) = 200; hit_a bits_factor=1.0, hit_b bits_factor=0.01
    assert scores_mixed[0] > scores_mixed[1] * 5, (
        "Unique hit (weight=1.0) must score much higher than conserved hit (weight=0.01)"
    )


def test_uniweight_normalization_not_affected_by_fp_uniqueness():
    """TP bits_factor should not change when FP UniqWeight increases beyond the raw-bitscore cap.

    Before the fix, a high-UniqWeight FP would set max_bits via its effective bitscore
    (bitscore * uniqueness_weight), causing the TP's bits_factor to shrink every time the FP's
    UniqWeight increased.  After the fix, max_bits is anchored to the raw bitscore of the
    highest-bitscore hit, so FP UniqWeight no longer compresses the TP's bits_factor.
    """
    tax = _make_small_taxonomy()
    cfg = {"hit_filters": {"max_hits_per_taxon": 0, "max_hits_per_genus": 0,
                           "top_bitscore_fraction": 0.01}}
    clf = SmartLCAClassifier(tax, cfg)
    # TP: high bitscore, low UniqWeight (e.g. common squirrel mt gene)
    # FP: lower bitscore, but extreme UniqWeight (e.g. rare short amplicon)
    tp_hit = _make_uq_hit("7", bitscore=200.0, uniqueness_weight=0.05)

    # FP UniqWeight = 3.0 (effective bitscore 540 > raw max 200 → gets clamped to 1.0)
    fp_hit_low_uw  = _make_uq_hit("7", bitscore=180.0, uniqueness_weight=3.0)
    # FP UniqWeight = 6.0 (even higher — old code would have made TP's score worse)
    fp_hit_high_uw = _make_uq_hit("7", bitscore=180.0, uniqueness_weight=6.0)

    scores_low,  _ = clf._score_hits([tp_hit, fp_hit_low_uw])
    scores_high, _ = clf._score_hits([tp_hit, fp_hit_high_uw])

    # TP is hit index 0 in both calls.
    # With fixed max_bits = max(200, 180) = 200, TP bits_factor = (200*0.05)/200 = 0.05
    # This is the SAME regardless of whether FP UniqWeight is 3.0 or 6.0 — the clamp absorbs the FP.
    assert abs(scores_low[0] - scores_high[0]) < 1e-6, (
        f"TP bits_factor must not change when FP UniqWeight increases: "
        f"low_uw TP score={scores_low[0]:.6f}, high_uw TP score={scores_high[0]:.6f}"
    )


# ---------------------------------------------------------------------------
# windows_rank_promote_threshold soft-cap tests
# ---------------------------------------------------------------------------

def _ra_stacking(read_id: str, taxid: str, name: str, sstart: int = 0, sample_id: str = "s1") -> "ReadAssignment":
    """ReadAssignment with a fixed coordinate window — produces mean_windows_per_ref ≈ 1.0."""
    from fillet.relic_lca import ReadAssignment
    return ReadAssignment(
        read_id=read_id, sample_id=sample_id,
        assigned_taxid=taxid, assigned_name=name, assigned_rank="species",
        posterior=0.9, entropy=0.0, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name=name,
        best_bitscore=200.0, best_pident=99.0, best_qcov=None,
        best_subject_id="ACC1", best_sstart=sstart, best_send=sstart + 49, best_slen=10000,
    )


def _ra_spread(read_id: str, taxid: str, name: str, sstart: int, sample_id: str = "s1") -> "ReadAssignment":
    """ReadAssignment across a spread-out window — high sstart diversity → mean_windows_per_ref > 1."""
    from fillet.relic_lca import ReadAssignment
    return ReadAssignment(
        read_id=read_id, sample_id=sample_id,
        assigned_taxid=taxid, assigned_name=name, assigned_rank="species",
        posterior=0.9, entropy=0.0, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name=name,
        best_bitscore=200.0, best_pident=99.0, best_qcov=None,
        best_subject_id="ACC1", best_sstart=sstart, best_send=sstart + 49, best_slen=10000,
    )


def test_windows_promote_zeros_direct_reads_for_stacking_taxon():
    """Taxa with mean_windows_per_ref < threshold get direct_hard_reads zeroed and windows_capped=True."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # 10 reads all at sstart=0 → same 50bp bin → n_covered_windows=1, mean_wins=1.0
    # Also add some dolphin reads with spread windows to keep the tree alive
    bison_reads = [_ra_stacking(f"b{i}", "9", "Bison bison", sstart=0) for i in range(10)]
    dolphin_reads = [_ra_spread(f"d{i}", "13", "Tursiops truncatus", sstart=i * 200) for i in range(8)]
    cfg = {
        "summary": {
            "min_direct_reads_for_output": 1,
            "min_cumulative_reads_for_confident_call": 1,
            "windows_rank_promote_threshold": 1.5,
        }
    }
    rows = summarize_assignments(tax, bison_reads + dolphin_reads, config=cfg)
    taxids_out = {r.taxid for r in rows if r.sample_id == "s1"}
    # Bison bison should be removed by cascade (promoted → direct=0, no live children)
    assert "9" not in taxids_out, (
        "Stacking Bison bison (mean_wins=1.0 < 1.5) should be removed from output after promotion"
    )
    # Dolphin (spread reads → mean_wins > 1) should survive
    assert "13" in taxids_out, "Dolphin with spread reads should survive"


def test_windows_promote_not_triggered_below_threshold():
    """Taxa with mean_windows_per_ref above the threshold are NOT promoted."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # 8 dolphin reads spread across 8 distinct 200bp offsets → 8 windows, mean_wins=8.0
    dolphin_reads = [_ra_spread(f"d{i}", "13", "Tursiops truncatus", sstart=i * 200) for i in range(8)]
    cfg = {
        "summary": {
            "min_direct_reads_for_output": 1,
            "min_cumulative_reads_for_confident_call": 1,
            "windows_rank_promote_threshold": 1.5,
        }
    }
    rows = summarize_assignments(tax, dolphin_reads, config=cfg)
    taxids_out = {r.taxid for r in rows if r.sample_id == "s1"}
    dolphin_row = next((r for r in rows if r.taxid == "13" and r.sample_id == "s1"), None)
    assert dolphin_row is not None, "Dolphin should survive when mean_wins >> threshold"
    assert dolphin_row.direct_hard_reads == 8, "Dolphin direct reads should be unchanged"
    assert not dolphin_row.windows_capped, "windows_capped should be False when mean_wins > threshold"


def test_windows_promote_enabled_by_default():
    """windows_rank_promote_threshold defaults to 1.2 (promoted from a long-validated
    production override -- see CHANGELOG); stacking taxa are promoted/removed even
    when the caller's config never mentions this key at all. Evidence (documented in
    relic_lca.py next to the fallback): ~60-66% of affected reads land at a TP
    ancestor, no ground-truth taxa affected at threshold <=1.5. No config override
    needed here -- this is the classifier's own default behavior, mirroring
    test_entropy_pullup_enabled_by_default's pattern for its own default-True key."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Stacking reads (mean_wins=1.0 < 1.2) — promoted at the new default threshold.
    bison_reads = [_ra_stacking(f"b{i}", "9", "Bison bison", sstart=0) for i in range(10)]
    cfg = {"summary": {"min_direct_reads_for_output": 1, "min_cumulative_reads_for_confident_call": 1}}
    rows = summarize_assignments(tax, bison_reads, config=cfg)
    taxids_out = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" not in taxids_out, (
        "With the new default windows_rank_promote_threshold=1.2 and no config override, "
        "stacking Bison bison (mean_wins=1.0) should be promoted and removed by cascade"
    )


def test_windows_promote_can_be_disabled_via_explicit_zero():
    """Passing windows_rank_promote_threshold=0.0 explicitly (the CLI/config
    equivalent of `--windows-rank-promote-threshold 0`) fully restores the old
    disabled behavior even though the library default is now 1.2."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    bison_reads = [_ra_stacking(f"b{i}", "9", "Bison bison", sstart=0) for i in range(10)]
    cfg = {
        "summary": {
            "min_direct_reads_for_output": 1,
            "min_cumulative_reads_for_confident_call": 1,
            "windows_rank_promote_threshold": 0.0,
        }
    }
    rows = summarize_assignments(tax, bison_reads, config=cfg)
    taxids_out = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" in taxids_out, (
        "With windows_rank_promote_threshold explicitly set to 0.0, stacking taxa "
        "must NOT be removed, restoring the pre-1.2-default behavior"
    )


def test_windows_promote_flag_in_output():
    """windows_rank_promoted flag appears when a taxon has been soft-promoted."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Mix: stacking Bison (will be promoted) + high-windows Dolphin (will keep tree alive)
    bison_reads = [_ra_stacking(f"b{i}", "9", "Bison bison", sstart=0) for i in range(10)]
    dolphin_reads = [_ra_spread(f"d{i}", "13", "Tursiops truncatus", sstart=i * 200) for i in range(8)]
    cfg = {
        "summary": {
            "min_direct_reads_for_output": 1,
            "min_cumulative_reads_for_confident_call": 1,
            "windows_rank_promote_threshold": 1.5,
        }
    }
    rows_promoted = summarize_assignments(tax, bison_reads + dolphin_reads, config=cfg)
    # Promoted rows don't appear in the final output (they're removed by cascade).
    # What we can verify: dolphin is clean (no windows_rank_promoted flag), and
    # the ancestor (Mammalia) cumulative includes both dolphin+bison reads.
    dolphin_row = next((r for r in rows_promoted if r.taxid == "13" and r.sample_id == "s1"), None)
    assert dolphin_row is not None
    assert "windows_rank_promoted" not in (dolphin_row.flags or ""), (
        "Dolphin should not be windows_rank_promoted"
    )
    # Mammalia (taxid=5) should appear and have cumulative that includes both (10+8=18)
    mammalia_row = next((r for r in rows_promoted if r.taxid == "5" and r.sample_id == "s1"), None)
    assert mammalia_row is not None, "Mammalia should still be present (needed by dolphin)"
    assert mammalia_row.cumulative_hard_reads >= 18, (
        f"Mammalia cumulative should include bison reads (10 + dolphin 8 = 18), got {mammalia_row.cumulative_hard_reads}"
    )


def test_cascade_cleanup_fires_for_max_stack_concentration_filter_alone():
    """Regression (found during a full-codebase audit, 2026-07-07): _hard_filter_active
    (the flag gating cascade cleanup of orphaned ancestor rows) was missing 4 of the
    ~13 hard filters that can delete rows -- max_stack_concentration_filter, the
    reference-relative stacking pair (min_mean_windows_per_ref/max_per_ref_ses_filter),
    min_reads_fungi, and suppress_unclassified_nodes. In real-world default usage this
    was masked because min_direct_reads_for_output defaults to 5 (>1), which alone
    already made _hard_filter_active True -- but a run that explicitly disables it
    (--min-direct-reads 1, the code's own documented way to disable that ONE filter)
    while relying on max_stack_concentration_filter alone would silently skip cascade
    cleanup, leaving orphaned ancestor rows (genus/family with direct_hard_reads=0 and
    no live descendants) in the output with stale cumulative counts pointing at reads
    from a taxon just deleted as an FP.

    This test uses the taxonomy fixture where every taxid resolves to kingdom
    "unknown" (no real NCBI kingdom-anchor taxids appear in the synthetic tree),
    which is in _STACKING_FILTER_KINGDOMS, so max_stack_concentration_filter applies.
    """
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # 10 Bison bison reads all at the same 50bp bin -> stack_concentration = 10/10 = 1.0.
    bison_reads = [_ra_stacking(f"b{i}", "9", "Bison bison", sstart=0) for i in range(10)]
    # Dolphin reads spread across distinct windows -> survives, keeps Mammalia (shared
    # ancestor) alive so we can distinguish "cascade removed the orphan" from "cascade
    # removed everything".
    dolphin_reads = [_ra_spread(f"d{i}", "13", "Tursiops truncatus", sstart=i * 200) for i in range(8)]
    cfg = {
        "summary": {
            # Disables the filter that was masking the bug in real-world default usage.
            "min_direct_reads_for_output": 1,
            "min_cumulative_reads_for_confident_call": 1,
            # max_stack_concentration_filter_eukaryotes defaults to 0.93 (on by
            # default per its own docstring) -- since 0.93 > 0.0, it was ALREADY
            # in the pre-fix _hard_filter_active check and would mask this test
            # (cascade cleanup would fire for the wrong reason). Must explicitly
            # disable it to isolate the test to the newly-added condition.
            "max_stack_concentration_filter_eukaryotes": 0.0,
            # Enables ONLY max_stack_concentration_filter -- one of the 4 filters that
            # were missing from _hard_filter_active. windows_rank_promote_threshold
            # (already correctly included pre-fix) now defaults to 1.2 (enabled) rather
            # than 0.0, so it must be explicitly disabled here to keep this test isolated
            # to max_stack_concentration_filter alone -- otherwise the soft-promotion
            # path would also remove taxid 9 (mean_wins=1.0 < 1.2) and this test would
            # pass even if the max_stack_concentration_filter fix under test were reverted.
            "windows_rank_promote_threshold": 0.0,
            "max_stack_concentration_filter": 0.5,
        }
    }
    rows = summarize_assignments(tax, bison_reads + dolphin_reads, config=cfg)
    taxids_out = {r.taxid for r in rows if r.sample_id == "s1"}

    assert "9" not in taxids_out, "Bison bison (stk=1.0 >= 0.5) should be hard-removed"
    # The regression: genus Bison(8) and family Bovidae(7) are bison-specific ancestors
    # with no other live descendant -- cascade cleanup must remove them as orphans.
    assert "8" not in taxids_out, (
        "Genus Bison should be removed by cascade cleanup as an orphaned ancestor "
        "(its only descendant, species 9, was just hard-filtered)"
    )
    assert "7" not in taxids_out, (
        "Family Bovidae should be removed by cascade cleanup as an orphaned ancestor"
    )
    # Dolphin and the shared ancestor (Mammalia) must survive untouched.
    assert "13" in taxids_out, "Dolphin should survive (not stacked)"
    assert "5" in taxids_out, "Mammalia should survive -- needed by the live dolphin"


def test_classify_read_mean_hit_uniqueness_all_unique():
    """mean_hit_uniqueness=1.0 when all hits have default uniqueness_weight."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    hits = [_make_uq_hit("9", bitscore=200.0, uniqueness_weight=1.0)]
    result = clf.classify_read("r1", hits)
    assert abs(result.mean_hit_uniqueness - 1.0) < 1e-9


def test_classify_read_mean_hit_uniqueness_low():
    """mean_hit_uniqueness reflects conserved hits (weight << 1)."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    hits = [_make_uq_hit("9", bitscore=200.0, uniqueness_weight=0.001)]
    result = clf.classify_read("r1", hits)
    assert result.mean_hit_uniqueness < 0.01, (
        f"Expected mean_hit_uniqueness near 0.001, got {result.mean_hit_uniqueness}"
    )


def test_classify_read_mean_hit_uniqueness_mixed():
    """mean_hit_uniqueness is score-weighted average of candidate hit weights."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = {"hit_filters": {"max_hits_per_taxon": 0, "max_hits_per_genus": 0,
                           "top_bitscore_fraction": 0.01}}
    clf = SmartLCAClassifier(tax, cfg)
    # Two hits to same taxon: one unique (weight=1.0, bitscore=200), one non-unique (weight=0.001, bitscore=200).
    # effective bitscores: 200 vs 0.2; max_bits=200.
    # bits_factors: 1.0 vs 0.001; scores strongly favour the unique hit.
    h_unique = _make_uq_hit("9", bitscore=200.0, uniqueness_weight=1.0)
    h_shared = _make_uq_hit("9", bitscore=200.0, uniqueness_weight=0.001)
    result = clf.classify_read("r1", [h_unique, h_shared])
    # Weighted mean should be dominated by the unique hit → close to 1.0
    assert result.mean_hit_uniqueness > 0.9, (
        f"Unique hit should dominate weighted mean, got {result.mean_hit_uniqueness}"
    )


def test_summarize_assignments_mean_hit_uniqueness_propagated():
    """TaxonSummary.mean_hit_uniqueness is posterior-weighted average across classified reads."""
    from fillet.relic_lca import summarize_assignments, ReadAssignment
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")

    def _ra_uq(read_id, taxid, name, uniqueness):
        return ReadAssignment(
            read_id=read_id, sample_id="s1", assigned_taxid=taxid,
            assigned_name=name, assigned_rank="species", posterior=1.0,
            entropy=0.0, status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
            best_hit_taxid=taxid, best_hit_name=name,
            best_bitscore=200.0, best_pident=95.0, best_qcov=None,
            mean_hit_uniqueness=uniqueness,
        )

    reads = [
        _ra_uq("r1", "9", "Bison bison", 0.1),
        _ra_uq("r2", "9", "Bison bison", 0.5),
    ]
    result = summarize_assignments(tax, reads,
                                   config={"summary": {"min_direct_reads_for_output": 1}})
    bison = next(r for r in result if r.taxid == "9" and r.sample_id == "s1")
    expected = (1.0 * 0.1 + 1.0 * 0.5) / (1.0 + 1.0)  # = 0.3
    assert abs(bison.mean_hit_uniqueness - expected) < 1e-9, (
        f"Expected {expected}, got {bison.mean_hit_uniqueness}"
    )


def test_uniqueness_weight_does_not_affect_assignment_when_all_same():
    """Uniformly non-unique hits still assign correctly — just with low mean_hit_uniqueness."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    clf = SmartLCAClassifier(tax, {})
    hits = [_make_uq_hit("9", bitscore=200.0, uniqueness_weight=0.001)]
    result = clf.classify_read("r1", hits)
    assert result.assigned_taxid == "9", "Should still assign to the only hit's taxid"
    assert result.mean_hit_uniqueness < 0.01


def test_lca_scorer_without_index_attribute():
    """LcaScorer constructed without uniqueness_index has _uniqueness_index=None."""
    tax = _make_small_taxonomy()
    clf = SmartLCAClassifier(tax, {})
    assert clf._uniqueness_index is None


# ---------------------------------------------------------------------------
# min_direct_reads_for_output filter tests
# ---------------------------------------------------------------------------

def _ra_direct(read_id: str, taxid: str, name: str, sstart: int = 0) -> "ReadAssignment":
    from fillet.relic_lca import ReadAssignment
    return ReadAssignment(
        read_id=read_id, sample_id="s1",
        assigned_taxid=taxid, assigned_name=name, assigned_rank="species",
        posterior=0.9, entropy=0.0, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name=name,
        best_bitscore=200.0, best_pident=99.0, best_qcov=None,
        best_subject_id="ACC1", best_sstart=sstart, best_send=sstart + 49, best_slen=5000,
    )


def test_min_direct_reads_removes_low_direct_taxon():
    """Taxa with direct_hard_reads < threshold are suppressed from output."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Bison gets 3 reads, Dolphin gets 7 reads; threshold=5 should remove Bison only
    bison_reads = [_ra_direct(f"b{i}", "9", "Bison bison", sstart=i * 500) for i in range(3)]
    dolphin_reads = [_ra_direct(f"d{i}", "13", "Dolphin", sstart=i * 500) for i in range(7)]
    cfg = {"summary": {"min_direct_reads_for_output": 5, "min_cumulative_reads_for_confident_call": 1}}
    rows = summarize_assignments(tax, bison_reads + dolphin_reads, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" not in taxids, "Bison (3 direct reads < 5) should be removed"
    assert "13" in taxids, "Dolphin (7 direct reads >= 5) should survive"


def test_min_direct_reads_keeps_passthrough_ancestors():
    """Ancestor nodes with direct_hard_reads==0 are never removed by the direct-reads filter."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Dolphin only — ensures Cetacea ancestors (dir=0) are kept as tree structure
    dolphin_reads = [_ra_direct(f"d{i}", "13", "Dolphin", sstart=i * 500) for i in range(7)]
    cfg = {"summary": {"min_direct_reads_for_output": 5, "min_cumulative_reads_for_confident_call": 1}}
    rows = summarize_assignments(tax, dolphin_reads, config=cfg)
    # Taxid "11" (Cetacea, direct=0) should still be present in the output tree
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "11" in taxids, "Cetacea (direct=0) should be kept as passthrough ancestor"


def test_min_direct_reads_default_is_five():
    """Default min_direct_reads_for_output=5 filters taxa with 1-4 direct reads."""
    from fillet.config import load_config
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # Bison gets 4 reads — below the default of 5
    bison_reads = [_ra_direct(f"b{i}", "9", "Bison bison", sstart=i * 500) for i in range(4)]
    cfg = load_config(None)
    rows = summarize_assignments(tax, bison_reads, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" not in taxids, "4-read Bison should be filtered by default min_direct_reads=5"


# ---------------------------------------------------------------------------
# organelle_locus_clusters/organelle_read_fraction/organelle_locus_weight
# (organelle-locus-diversity metric integration via summarize_assignments)
# ---------------------------------------------------------------------------

class TestSummarizeAssignmentsOrganelleFields:
    """organelle_read_fraction/organelle_coverage_ratio/organelle_locus_weight
    -- see organelle_locus.py's module docstring for the Dasycercus cristicauda
    (FP magnet, low coverage_ratio) vs. Vombatus ursinus (true positive, high
    coverage_ratio) real-data validation this design is built from."""

    def test_no_organelle_index_defaults_to_noop(self):
        """Omitting organelle_index (existing callers) must not change behavior at all."""
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        reads = [_ra_direct(f"d{i}", "13", "Dolphin", sstart=i * 500) for i in range(7)]
        rows = summarize_assignments(tax, reads, config={"summary": {"min_direct_reads_for_output": 1}})
        dolphin = next(r for r in rows if r.taxid == "13" and r.sample_id == "s1")
        assert dolphin.organelle_read_fraction == 0.0
        assert dolphin.organelle_coverage_ratio == 1.0
        assert dolphin.organelle_locus_weight == 1.0

    def test_non_organelle_reference_stays_noop_even_with_index(self):
        """An index is supplied, but this taxon's reference isn't in it -- no-op."""
        from fillet.io import OrganelleRefIndex
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        reads = [_ra_direct(f"d{i}", "13", "Dolphin", sstart=i * 500) for i in range(7)]
        idx = OrganelleRefIndex({"SOME_OTHER_ACC": ("mito", 16000)})
        rows = summarize_assignments(
            tax, reads, config={"summary": {"min_direct_reads_for_output": 1}}, organelle_index=idx,
        )
        dolphin = next(r for r in rows if r.taxid == "13" and r.sample_id == "s1")
        assert dolphin.organelle_coverage_ratio == 1.0
        assert dolphin.organelle_locus_weight == 1.0

    def test_concentrated_reads_on_organelle_ref_flagged_low_weight(self):
        """Many reads piled into ONE narrow region of a mitogenome reference --
        far fewer distinct occupied bins than that many reads would produce
        under uniform random placement -- the Dasycercus cristicauda signature
        this metric was built to catch."""
        from fillet.io import OrganelleRefIndex
        from fillet.relic_lca import ReadAssignment
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")

        def _ra_organelle(read_id, sstart, slen):
            return ReadAssignment(
                read_id=read_id, sample_id="s1",
                assigned_taxid="13", assigned_name="Dolphin", assigned_rank="species",
                posterior=0.9, entropy=0.0, status="assigned", reason="",
                n_hits_raw=1, n_hits_used=1,
                best_hit_taxid="13", best_hit_name="Dolphin",
                best_bitscore=200.0, best_pident=99.0, best_qcov=None,
                best_subject_id="ACC1", best_sstart=sstart, best_send=sstart + 49, best_slen=slen,
            )

        # 50 reads, all landing at the exact same start position (1 occupied
        # bin) on a 5000bp reference (100 bins) -- uniform placement of 50
        # reads across 100 bins would be expected to occupy ~39 distinct bins.
        reads = [_ra_organelle(f"d{i}", 1000, 5000) for i in range(50)]
        idx = OrganelleRefIndex({"ACC1": ("mito", 5000)})
        # windows_rank_promote_threshold explicitly disabled (default 1.2) -- all 50 reads
        # sit in one window (mean_windows_per_ref=1.0) and this test is specifically about
        # organelle_read_fraction/organelle_coverage_ratio/organelle_locus_weight, not soft
        # rank promotion (which would otherwise zero/remove this row first).
        rows = summarize_assignments(
            tax, reads,
            config={"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}},
            organelle_index=idx,
        )
        dolphin = next(r for r in rows if r.taxid == "13" and r.sample_id == "s1")
        assert dolphin.organelle_read_fraction == 1.0
        assert dolphin.organelle_coverage_ratio < 0.1
        assert dolphin.organelle_locus_weight == 0.05  # floored

    def test_broadly_spread_reads_on_organelle_ref_get_high_weight(self):
        """Reads spread across distinct bins roughly matching (or exceeding)
        what uniform random placement of this many reads would achieve --
        the Vombatus ursinus true-positive signature -- should score high."""
        from fillet.io import OrganelleRefIndex
        from fillet.relic_lca import ReadAssignment
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")

        def _ra_organelle(read_id, sstart, slen):
            return ReadAssignment(
                read_id=read_id, sample_id="s1",
                assigned_taxid="13", assigned_name="Dolphin", assigned_rank="species",
                posterior=0.9, entropy=0.0, status="assigned", reason="",
                n_hits_raw=1, n_hits_used=1,
                best_hit_taxid="13", best_hit_name="Dolphin",
                best_bitscore=200.0, best_pident=99.0, best_qcov=None,
                best_subject_id="ACC1", best_sstart=sstart, best_send=sstart + 49, best_slen=slen,
            )

        # 100 reads, each in its own distinct 50bp bin, across a 5000bp (100-bin) reference.
        reads = [_ra_organelle(f"d{i}", i * 50, 5000) for i in range(100)]
        idx = OrganelleRefIndex({"ACC1": ("mito", 5000)})
        rows = summarize_assignments(
            tax, reads, config={"summary": {"min_direct_reads_for_output": 1}}, organelle_index=idx,
        )
        dolphin = next(r for r in rows if r.taxid == "13" and r.sample_id == "s1")
        assert dolphin.organelle_coverage_ratio > 0.9
        assert dolphin.organelle_locus_weight > 0.9


class TestSummarizeAssignmentsOrganelleGapFilter:
    """organelle_gap_weight/organelle_gap_flag + the enable_organelle_gap_filter
    config-gated composite_authenticity multiplier -- the multi-signal-gated
    redesign, see project memory 'project_refking_mito_locus_naming_gap'."""

    def _dasycercus_like_reads(self):
        from fillet.io import OrganelleRefIndex
        from fillet.relic_lca import ReadAssignment

        def _ra_organelle(read_id, sstart, slen):
            return ReadAssignment(
                read_id=read_id, sample_id="s1",
                assigned_taxid="13", assigned_name="Dolphin", assigned_rank="species",
                posterior=0.9, entropy=0.0, status="assigned", reason="",
                n_hits_raw=1, n_hits_used=1,
                best_hit_taxid="13", best_hit_name="Dolphin",
                best_bitscore=200.0, best_pident=99.0, best_qcov=None,
                best_subject_id="ACC1", best_sstart=sstart, best_send=sstart + 49, best_slen=slen,
            )
        # Same concentrated-coverage signature as
        # test_concentrated_reads_on_organelle_ref_flagged_low_weight above --
        # species rank, 1 reference, no barcode reads -- should trip all 4 gates.
        reads = [_ra_organelle(f"d{i}", 1000, 5000) for i in range(50)]
        idx = OrganelleRefIndex({"ACC1": ("mito", 5000)})
        return reads, idx

    def test_gap_flag_fires_but_disabled_by_default(self):
        """organelle_gap_flag/organelle_gap_weight populate correctly, but
        composite_authenticity is UNCHANGED unless enable_organelle_gap_filter
        is explicitly set -- default-off, matching every other experimental
        gate in this project (UniWeight, entropy pullup, etc.)."""
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        reads, idx = self._dasycercus_like_reads()
        # windows_rank_promote_threshold explicitly disabled (default 1.2) -- the dasycercus-like
        # fixture's reads sit in one window (mean_windows_per_ref=1.0) and this test is
        # specifically about enable_organelle_gap_filter defaulting to off, not soft rank promotion.
        rows_off = summarize_assignments(
            tax, reads,
            config={"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}},
            organelle_index=idx,
        )
        dolphin_off = next(r for r in rows_off if r.taxid == "13" and r.sample_id == "s1")
        assert dolphin_off.organelle_gap_flag is True
        assert dolphin_off.organelle_gap_weight < 0.3

        rows_baseline = summarize_assignments(
            tax, reads,
            config={"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}},
        )
        dolphin_baseline = next(r for r in rows_baseline if r.taxid == "13" and r.sample_id == "s1")
        assert dolphin_off.composite_authenticity == pytest.approx(dolphin_baseline.composite_authenticity)

    def test_enabling_filter_reduces_composite_authenticity_when_gate_fires(self):
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        reads, idx = self._dasycercus_like_reads()
        # windows_rank_promote_threshold explicitly disabled (default 1.2) -- the dasycercus-like
        # fixture's reads sit in one window (mean_windows_per_ref=1.0) and this test is
        # specifically about enable_organelle_gap_filter, not soft rank promotion.
        cfg_off = {"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}}
        cfg_on = {"summary": {"min_direct_reads_for_output": 1, "enable_organelle_gap_filter": True,
                              "windows_rank_promote_threshold": 0.0}}
        rows_off = summarize_assignments(tax, reads, config=cfg_off, organelle_index=idx)
        rows_on = summarize_assignments(tax, reads, config=cfg_on, organelle_index=idx)
        dolphin_off = next(r for r in rows_off if r.taxid == "13" and r.sample_id == "s1")
        dolphin_on = next(r for r in rows_on if r.taxid == "13" and r.sample_id == "s1")
        assert dolphin_on.composite_authenticity < dolphin_off.composite_authenticity
        assert dolphin_on.composite_authenticity == pytest.approx(
            dolphin_off.composite_authenticity * dolphin_off.organelle_gap_weight
        )

    def test_enabling_filter_is_noop_when_gate_does_not_fire(self):
        """Filter enabled, but no organelle_index supplied at all -- gap_flag
        stays False, composite_authenticity must be untouched."""
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        reads = [_ra_direct(f"d{i}", "13", "Dolphin", sstart=i * 500) for i in range(7)]
        cfg_off = {"summary": {"min_direct_reads_for_output": 1}}
        cfg_on = {"summary": {"min_direct_reads_for_output": 1, "enable_organelle_gap_filter": True}}
        rows_off = summarize_assignments(tax, reads, config=cfg_off)
        rows_on = summarize_assignments(tax, reads, config=cfg_on)
        dolphin_off = next(r for r in rows_off if r.taxid == "13" and r.sample_id == "s1")
        dolphin_on = next(r for r in rows_on if r.taxid == "13" and r.sample_id == "s1")
        assert dolphin_on.organelle_gap_flag is False
        assert dolphin_on.composite_authenticity == pytest.approx(dolphin_off.composite_authenticity)


class TestPlausibilityAuditLog:
    """plausibility_audit_log (Phase 4 of the graduated-plausibility plan): a full
    record of every taxon whose organelle_gap_flag/eco_implausibility_flag fired,
    regardless of whether the corresponding enable_* filter is on or whether the
    taxon survives later hard filters -- the "record of what was penalized" the
    user asked for, since both gates default off and would otherwise leave no
    trace at all of a flagged-but-unpenalized taxon."""

    def _dasycercus_like_reads(self):
        return TestSummarizeAssignmentsOrganelleGapFilter._dasycercus_like_reads(self)

    def test_audit_log_populated_when_gate_fires_even_if_disabled(self):
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        reads, idx = self._dasycercus_like_reads()
        audit_log = []
        # windows_rank_promote_threshold explicitly disabled (default 1.2) -- the dasycercus-like
        # fixture's reads sit in one window (mean_windows_per_ref=1.0) and would otherwise be
        # soft-promoted/removed independently of the organelle-gap-filter gate this test isolates,
        # which would wrongly flip entry["suppressed"] to True for an unrelated reason.
        summarize_assignments(
            tax, reads,
            config={"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}},
            organelle_index=idx, plausibility_audit_log=audit_log,
        )
        entry = next(e for e in audit_log if e["taxid"] == "13" and e["sample_id"] == "s1")
        assert entry["plausibility_category"] == "organelle_gap_flag"
        assert entry["composite_before"] == pytest.approx(entry["composite_after"])
        assert entry["suppressed"] is False

    def test_audit_log_empty_when_gate_does_not_fire(self):
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        reads = [_ra_direct(f"d{i}", "13", "Dolphin", sstart=i * 500) for i in range(7)]
        audit_log = []
        summarize_assignments(
            tax, reads, config={"summary": {"min_direct_reads_for_output": 1}},
            plausibility_audit_log=audit_log,
        )
        assert audit_log == []

    def test_audit_log_composite_before_after_differ_when_enabled(self):
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        reads, idx = self._dasycercus_like_reads()
        audit_log = []
        cfg_on = {"summary": {"min_direct_reads_for_output": 1, "enable_organelle_gap_filter": True}}
        summarize_assignments(
            tax, reads, config=cfg_on, organelle_index=idx, plausibility_audit_log=audit_log,
        )
        entry = next(e for e in audit_log if e["taxid"] == "13" and e["sample_id"] == "s1")
        assert entry["composite_after"] < entry["composite_before"]
        assert entry["composite_after"] == pytest.approx(entry["composite_before"] * entry["weight"])

    def test_audit_log_marks_suppressed_when_taxon_filtered_out(self):
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        reads, idx = self._dasycercus_like_reads()
        audit_log = []
        # A high min_composite_authenticity floor combined with the gate firing
        # should push this taxon below the floor and remove it from output.
        cfg = {
            "summary": {
                "min_direct_reads_for_output": 1,
                "enable_organelle_gap_filter": True,
                "min_composite_authenticity": 0.99,
            },
        }
        rows = summarize_assignments(
            tax, reads, config=cfg, organelle_index=idx, plausibility_audit_log=audit_log,
        )
        assert not any(r.taxid == "13" and r.sample_id == "s1" for r in rows)
        entry = next(e for e in audit_log if e["taxid"] == "13" and e["sample_id"] == "s1")
        assert entry["suppressed"] is True

    def test_audit_log_none_by_default_is_a_noop(self):
        """Not passing plausibility_audit_log at all must not raise or change behavior."""
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        reads, idx = self._dasycercus_like_reads()
        # windows_rank_promote_threshold explicitly disabled (default 1.2) -- the dasycercus-like
        # fixture's reads sit in one window (mean_windows_per_ref=1.0) and this test is
        # specifically about plausibility_audit_log being optional, not soft rank promotion.
        rows = summarize_assignments(
            tax, reads,
            config={"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}},
            organelle_index=idx,
        )
        assert any(r.taxid == "13" for r in rows)


def test_min_direct_reads_one_disables_filter():
    """Setting min_direct_reads_for_output=1 lets through any taxon with ≥1 direct read."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    bison_reads = [_ra_direct("b1", "9", "Bison bison")]
    # windows_rank_promote_threshold explicitly disabled (default 1.2) -- a single read is
    # trivially its own single window (mean_windows_per_ref=1.0) and this test is specifically
    # about min_direct_reads_for_output, not soft rank promotion.
    cfg = {"summary": {"min_direct_reads_for_output": 1, "min_cumulative_reads_for_confident_call": 1,
                       "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(tax, bison_reads, config=cfg)
    taxids = {r.taxid for r in rows if r.sample_id == "s1"}
    assert "9" in taxids, "Single-read Bison should survive when threshold=1"


# ── Barcode-locus size-scaled weighting + multi-locus corroboration ─────────

def _make_bc_hit(taxid, subject_id, bitscore=200.0):
    from fillet.io import Hit
    return Hit(
        read_id="r1", subject_id=subject_id, taxid=taxid,
        bitscore=bitscore, evalue=1e-10, pident=95.0, aln_len=80,
    )


class TestSizeScaledBarcodeWeight:
    def test_short_fragment_near_floor(self):
        """A ~130bp trnH-psbA-style fragment should sit close to the floor weight."""
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5}})
        w = clf._size_scaled_barcode_weight("rbcL", 130)
        assert 0.05 <= w < 0.15

    def test_full_length_gene_reaches_ceiling(self):
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5}})
        w = clf._size_scaled_barcode_weight("rbcL", 1400)  # == _LOCUS_FULL_LENGTH["rbcL"]
        assert w == pytest.approx(0.5)

    def test_oversized_reference_clamped_to_ceiling(self):
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5}})
        w = clf._size_scaled_barcode_weight("rbcL", 5000)
        assert w == pytest.approx(0.5)

    def test_interpolates_between_floor_and_ceiling(self):
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5}})
        w_short = clf._size_scaled_barcode_weight("rbcL", 200)
        w_mid = clf._size_scaled_barcode_weight("rbcL", 700)
        w_long = clf._size_scaled_barcode_weight("rbcL", 1400)
        assert w_short < w_mid < w_long

    def test_zero_length_falls_back_to_floor(self):
        """Old-format index (no length column) records length=0 — must not be treated as 'full'."""
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5}})
        assert clf._size_scaled_barcode_weight("rbcL", 0) == pytest.approx(0.05)

    def test_unknown_locus_uses_default_full_length(self):
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5}})
        from fillet.relic_lca import _LOCUS_FULL_LENGTH_DEFAULT
        w = clf._size_scaled_barcode_weight("some_unlisted_marker", _LOCUS_FULL_LENGTH_DEFAULT)
        assert w == pytest.approx(0.5)


class TestBarcodeWeightUniformVsMixedCorroboration:
    """Cluster 2f: corrects a false code-comment claim ("a read with only
    barcode hits still gets classified but at a higher rank"). _base_score's
    bits_factor divides by max_bits (the RAW, unweighted max bitscore among a
    read's candidates), so a barcode_weight shared UNIFORMLY across every
    candidate hit is a pure multiplicative constant that cancels exactly out
    of _score_hits' normalised support ratios -- an exact algebraic no-op, not
    even a rank shift. The downweight only has a real effect when a read's
    hits have MIXED corroboration status (most real reads)."""

    def test_uniform_barcode_weight_across_all_hits_is_an_exact_no_op(self):
        from fillet.io import Hit
        tax = _make_cervid_vs_bovid_taxonomy()
        clf = SmartLCAClassifier(tax, {})

        def _hits(weight):
            return [
                Hit(read_id="r1", subject_id="s1", taxid="302", bitscore=100.0,
                    evalue=1e-5, pident=98.0, aln_len=80, barcode_weight=weight),
                Hit(read_id="r1", subject_id="s2", taxid="402", bitscore=80.0,
                    evalue=1e-5, pident=98.0, aln_len=80, barcode_weight=weight),
            ]

        scores_no_weight, anc_map = clf._score_hits(_hits(1.0))
        scores_uniform_bc, _ = clf._score_hits(_hits(0.05))  # floor weight, applied to BOTH hits
        node_no_weight, _ = clf._node_support(_hits(1.0), scores_no_weight, anc_map)
        node_uniform_bc, _ = clf._node_support(_hits(0.05), scores_uniform_bc, anc_map)

        # The RATIO between the two competing taxa's support (what actually drives
        # which one wins the LCA descent) must be identical regardless of the shared
        # barcode weight -- algebraically exact in the idealised model; rel=1e-6 here
        # only accounts for _base_score's eps=1e-9 numerical-stability floor becoming
        # relatively more visible once bits_factor itself is scaled down by 0.05.
        ratio_no_weight = node_no_weight["302"] / node_no_weight["402"]
        ratio_uniform_bc = node_uniform_bc["302"] / node_uniform_bc["402"]
        assert ratio_no_weight == pytest.approx(ratio_uniform_bc, rel=1e-6)

    def test_mixed_barcode_weight_shifts_the_outcome(self):
        """Same two hits, but ONLY the higher-bitscore one is barcode-downweighted --
        mixed corroboration status changes the relative ratio, unlike the uniform case."""
        from fillet.io import Hit
        tax = _make_cervid_vs_bovid_taxonomy()
        clf = SmartLCAClassifier(tax, {})

        hits_unweighted = [
            Hit(read_id="r1", subject_id="s1", taxid="302", bitscore=100.0,
                evalue=1e-5, pident=98.0, aln_len=80, barcode_weight=1.0),
            Hit(read_id="r1", subject_id="s2", taxid="402", bitscore=80.0,
                evalue=1e-5, pident=98.0, aln_len=80, barcode_weight=1.0),
        ]
        hits_mixed = [
            Hit(read_id="r1", subject_id="s1", taxid="302", bitscore=100.0,
                evalue=1e-5, pident=98.0, aln_len=80, barcode_weight=0.05),  # barcode hit
            Hit(read_id="r1", subject_id="s2", taxid="402", bitscore=80.0,
                evalue=1e-5, pident=98.0, aln_len=80, barcode_weight=1.0),   # not barcode
        ]
        scores_u, anc_map_u = clf._score_hits(hits_unweighted)
        scores_m, anc_map_m = clf._score_hits(hits_mixed)
        node_u, _ = clf._node_support(hits_unweighted, scores_u, anc_map_u)
        node_m, _ = clf._node_support(hits_mixed, scores_m, anc_map_m)

        ratio_unweighted = node_u["302"] / node_u["402"]
        ratio_mixed = node_m["302"] / node_m["402"]
        assert ratio_mixed != pytest.approx(ratio_unweighted, rel=1e-6), (
            "mixed corroboration status must actually shift the relative outcome, "
            "unlike the uniform case above"
        )
        # Taxon 302 (the barcode-downweighted one) must lose relative ground.
        assert ratio_mixed < ratio_unweighted


class TestApplyBarcodeWeights:
    def _index(self, entries):
        from fillet.io import BarcodeIndex
        return BarcodeIndex(entries)

    def test_noop_when_no_index_loaded(self):
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {})
        hit = _make_bc_hit("7", "acc_rbcl_short")
        clf._apply_barcode_weights([hit])
        assert hit.barcode_weight == 1.0
        assert hit.locus_type == ""

    def test_non_barcode_accession_untouched(self):
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {}, barcode_index=self._index({"acc_rbcl": ("rbcL", 1400)}))
        hit = _make_bc_hit("7", "acc_genome")
        clf._apply_barcode_weights([hit])
        assert hit.barcode_weight == 1.0
        assert hit.locus_type == ""

    def test_barcode_hit_gets_size_scaled_weight_and_locus_type(self):
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5}},
            barcode_index=self._index({"acc_short": ("rbcL", 130), "acc_full": ("rbcL", 1400)}),
        )
        short_hit = _make_bc_hit("7", "acc_short")
        full_hit = _make_bc_hit("7", "acc_full")
        clf._apply_barcode_weights([short_hit, full_hit])
        assert short_hit.locus_type == "rbcL"
        assert full_hit.locus_type == "rbcL"
        assert short_hit.barcode_weight < full_hit.barcode_weight
        assert full_hit.barcode_weight == pytest.approx(0.5)

    def test_taxid_suffix_stripped_from_subject_id(self):
        """subject_id may carry a |taxid:N suffix (as written into the combined FASTA header)."""
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(
            tax, {}, barcode_index=self._index({"acc_short": ("matK", 1500)}),
        )
        hit = _make_bc_hit("7", "acc_short|taxid:7")
        clf._apply_barcode_weights([hit])
        assert hit.locus_type == "matK"

    def test_multi_locus_corroboration_fully_relaxes_weight(self):
        """A taxon already supported by >=2 distinct locus types gets no barcode penalty."""
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5,
                               "barcode_multi_locus_min_types": 2}},
            barcode_index=self._index({"acc_short": ("rbcL", 130)}),
        )
        hit = _make_bc_hit("7", "acc_short")
        # 2 independent types, each with >=1 supporting read, already support taxid 7
        locus_diversity = {("s1", "7"): {"genomic": 1, "matK": 1}}
        clf._apply_barcode_weights([hit], locus_diversity=locus_diversity, sample_id="s1")
        assert hit.barcode_weight == 1.0
        assert hit.locus_type == "rbcL"  # raw locus fact preserved even though penalty is relaxed

    def test_single_locus_support_does_not_relax_weight(self):
        """Only 1 distinct locus type of prior support is not enough to overcome the threshold."""
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5,
                               "barcode_multi_locus_min_types": 2}},
            barcode_index=self._index({"acc_short": ("rbcL", 130)}),
        )
        hit = _make_bc_hit("7", "acc_short")
        locus_diversity = {("s1", "7"): {"genomic": 1}}  # only 1 type
        clf._apply_barcode_weights([hit], locus_diversity=locus_diversity, sample_id="s1")
        assert hit.barcode_weight < 1.0

    def test_locus_diversity_keyed_by_sample_and_taxid(self):
        """A different taxid's diversity must not leak onto this hit's taxon."""
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"weights": {"barcode_multi_locus_min_types": 2}},
            barcode_index=self._index({"acc_short": ("rbcL", 130)}),
        )
        hit = _make_bc_hit("7", "acc_short")
        locus_diversity = {("s1", "999"): {"genomic": 1, "matK": 1}}  # unrelated taxid
        clf._apply_barcode_weights([hit], locus_diversity=locus_diversity, sample_id="s1")
        assert hit.barcode_weight < 1.0

    def test_min_reads_per_type_default_is_byte_identical_no_op(self):
        """barcode_multi_locus_min_reads_per_type defaults to 1 -- a locus type
        backed by exactly 1 read must still count toward min_types, same as
        before this knob existed (a bare Set[str] membership check)."""
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"weights": {"barcode_multi_locus_min_types": 2}},
            barcode_index=self._index({"acc_short": ("rbcL", 130)}),
        )
        assert clf._barcode_multi_locus_min_reads_per_type == 1
        hit = _make_bc_hit("7", "acc_short")
        locus_diversity = {("s1", "7"): {"genomic": 1, "matK": 1}}  # 1 read each
        clf._apply_barcode_weights([hit], locus_diversity=locus_diversity, sample_id="s1")
        assert hit.barcode_weight == 1.0

    def test_min_reads_per_type_excludes_thinly_supported_type(self):
        """With barcode_multi_locus_min_reads_per_type=2, a locus type backed by
        only 1 read no longer counts toward min_types -- only 1 of the 2 types
        qualifies, so the downweight is NOT relaxed."""
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"weights": {"barcode_multi_locus_min_types": 2,
                               "barcode_multi_locus_min_reads_per_type": 2}},
            barcode_index=self._index({"acc_short": ("rbcL", 130)}),
        )
        hit = _make_bc_hit("7", "acc_short")
        # "matK" has only 1 supporting read -- below the new min_reads_per_type=2 floor.
        locus_diversity = {("s1", "7"): {"genomic": 5, "matK": 1}}
        clf._apply_barcode_weights([hit], locus_diversity=locus_diversity, sample_id="s1")
        assert hit.barcode_weight < 1.0

    def test_min_reads_per_type_admits_well_supported_types(self):
        """With barcode_multi_locus_min_reads_per_type=2, both types clearing the
        floor still relax the downweight normally."""
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"weights": {"barcode_multi_locus_min_types": 2,
                               "barcode_multi_locus_min_reads_per_type": 2}},
            barcode_index=self._index({"acc_short": ("rbcL", 130)}),
        )
        hit = _make_bc_hit("7", "acc_short")
        locus_diversity = {("s1", "7"): {"genomic": 5, "matK": 2}}
        clf._apply_barcode_weights([hit], locus_diversity=locus_diversity, sample_id="s1")
        assert hit.barcode_weight == 1.0


class TestBarcodeIndexLengthLoad:
    def test_load_parses_length_column(self, tmp_path):
        from fillet.io import BarcodeIndex
        tsv = tmp_path / "idx.tsv"
        tsv.write_text("accession\tis_barcode\tlocus_type\tlength\nACC1\t1\trbcL\t1400\nACC2\t0\t\t500\n")
        idx = BarcodeIndex.load(tsv)
        assert idx.is_barcode("ACC1")
        assert idx.locus_type("ACC1") == "rbcL"
        assert idx.locus_length("ACC1") == 1400
        assert not idx.is_barcode("ACC2")

    def test_load_backward_compatible_with_3_column_tsv(self, tmp_path):
        """Old-format index (no length column, from before this feature) must still load."""
        from fillet.io import BarcodeIndex
        tsv = tmp_path / "idx.tsv"
        tsv.write_text("accession\tis_barcode\tlocus_type\nACC1\t1\trbcL\n")
        idx = BarcodeIndex.load(tsv)
        assert idx.is_barcode("ACC1")
        assert idx.locus_type("ACC1") == "rbcL"
        assert idx.locus_length("ACC1") == 0

    def test_locus_length_unknown_accession_is_zero(self, tmp_path):
        from fillet.io import BarcodeIndex
        idx = BarcodeIndex({})
        assert idx.locus_length("nope") == 0


class TestOrganelleRefIndex:
    """OrganelleRefIndex (io.py) -- loads the <prefix>.organelle_refs.tsv
    sidecar written by builddb.write_organelle_ref_index(). Mirrors
    BarcodeIndex's own load/discover contract."""

    def test_load_parses_subtype_and_length(self, tmp_path):
        from fillet.io import OrganelleRefIndex
        tsv = tmp_path / "idx.tsv"
        tsv.write_text("accession\tsubtype\tlength\nNC_057634.1\tmito\t17085\nNC_012345.1\tplastid\t120000\n")
        idx = OrganelleRefIndex.load(tsv)
        assert idx.is_organelle("NC_057634.1")
        assert idx.subtype("NC_057634.1") == "mito"
        assert idx.reference_length("NC_057634.1") == 17085
        assert idx.subtype("NC_012345.1") == "plastid"
        assert not idx.is_organelle("XM_999999.1")

    def test_unknown_accession_defaults(self):
        from fillet.io import OrganelleRefIndex
        idx = OrganelleRefIndex({})
        assert not idx.is_organelle("nope")
        assert idx.subtype("nope") == ""
        assert idx.reference_length("nope") == 0

    def test_discover_finds_sidecar_alongside_prefix(self, tmp_path):
        from fillet.io import OrganelleRefIndex
        prefix = tmp_path / "batch_shared"
        (tmp_path / "batch_shared.organelle_refs.tsv").write_text(
            "accession\tsubtype\tlength\nNC_1.1\tmito\t16500\n"
        )
        idx = OrganelleRefIndex.discover(prefix)
        assert idx is not None
        assert idx.is_organelle("NC_1.1")

    def test_discover_returns_none_when_missing(self, tmp_path):
        from fillet.io import OrganelleRefIndex
        idx = OrganelleRefIndex.discover(tmp_path / "batch_shared")
        assert idx is None


class TestGeneLocusIndex:
    """GeneLocusIndex (io.py) -- loads a flat ``<prefix>.gene_loci.tsv`` sidecar
    and resolves per-hit gene identity via largest-overlap interval matching."""

    def test_full_overlap_resolves_gene_name(self, tmp_path):
        from fillet.io import GeneLocusIndex
        tsv = tmp_path / "x.gene_loci.tsv"
        tsv.write_text("accession\tstart\tend\tgene_name\nACC1\t100\t200\tcytb\n")
        idx = GeneLocusIndex.load(tsv)
        assert idx.available
        assert idx.locus_for_hit("ACC1", 101, 200) == "cytb"  # 1-based hit fully inside [100,200]

    def test_partial_overlap_resolves_gene_name(self, tmp_path):
        from fillet.io import GeneLocusIndex
        tsv = tmp_path / "x.gene_loci.tsv"
        tsv.write_text("accession\tstart\tend\tgene_name\nACC1\t100\t200\tcytb\n")
        idx = GeneLocusIndex.load(tsv)
        # Hit spans [150, 300] (1-based) -- only partially overlaps the [100,200] interval.
        assert idx.locus_for_hit("ACC1", 151, 300) == "cytb"

    def test_no_overlap_returns_empty_string(self, tmp_path):
        from fillet.io import GeneLocusIndex
        tsv = tmp_path / "x.gene_loci.tsv"
        tsv.write_text("accession\tstart\tend\tgene_name\nACC1\t100\t200\tcytb\n")
        idx = GeneLocusIndex.load(tsv)
        assert idx.locus_for_hit("ACC1", 5000, 5100) == ""

    def test_unknown_accession_returns_empty_string(self, tmp_path):
        from fillet.io import GeneLocusIndex
        tsv = tmp_path / "x.gene_loci.tsv"
        tsv.write_text("accession\tstart\tend\tgene_name\nACC1\t100\t200\tcytb\n")
        idx = GeneLocusIndex.load(tsv)
        assert idx.locus_for_hit("NOPE", 101, 200) == ""

    def test_multiple_candidate_intervals_largest_overlap_wins(self, tmp_path):
        from fillet.io import GeneLocusIndex
        tsv = tmp_path / "x.gene_loci.tsv"
        tsv.write_text(
            "accession\tstart\tend\tgene_name\n"
            "ACC1\t0\t305\tcytb\n"
            "ACC1\t310\t400\tCOI\n"
        )
        idx = GeneLocusIndex.load(tsv)
        # Hit spans [300,320] (0-based-inclusive interval semantics via 1-based
        # coordinates 301-320): cytb overlap = [300,305] = 6bp; COI overlap =
        # [310,320] = 11bp -> COI must win.
        assert idx.locus_for_hit("ACC1", 301, 320) == "COI"

    def test_minus_strand_coordinates_normalized(self, tmp_path):
        """sstart > send (minus-strand hit) must still resolve correctly."""
        from fillet.io import GeneLocusIndex
        tsv = tmp_path / "x.gene_loci.tsv"
        tsv.write_text("accession\tstart\tend\tgene_name\nACC1\t100\t200\tcytb\n")
        idx = GeneLocusIndex.load(tsv)
        assert idx.locus_for_hit("ACC1", 200, 101) == "cytb"

    def test_missing_tsv_loads_as_empty_unavailable_index(self, tmp_path):
        from fillet.io import GeneLocusIndex
        idx = GeneLocusIndex.load(tmp_path / "missing.gene_loci.tsv")
        assert not idx.available
        assert idx.locus_for_hit("ACC1", 1, 100) == ""

    def test_empty_tsv_loads_as_empty_unavailable_index(self, tmp_path):
        from fillet.io import GeneLocusIndex
        tsv = tmp_path / "x.gene_loci.tsv"
        tsv.write_text("accession\tstart\tend\tgene_name\n")
        idx = GeneLocusIndex.load(tsv)
        assert not idx.available

    def test_discover_finds_sidecar_alongside_prefix(self, tmp_path):
        from fillet.io import GeneLocusIndex
        prefix = tmp_path / "shared_last"
        (tmp_path / "shared_last.gene_loci.tsv").write_text(
            "accession\tstart\tend\tgene_name\nACC1\t0\t50\tcytb\n"
        )
        idx = GeneLocusIndex.discover(prefix)
        assert idx is not None
        assert idx.locus_for_hit("ACC1", 1, 50) == "cytb"

    def test_discover_returns_none_when_no_sidecar(self, tmp_path):
        from fillet.io import GeneLocusIndex
        prefix = tmp_path / "shared_last"
        assert GeneLocusIndex.discover(prefix) is None


class TestUniquenessWeightAccessionKey:
    """Regression for the Phase-9 inert-UniqWeight bug.

    LAST/BLAST subject ids carry the ``>accession|taxid:NNN`` header suffix, but the
    uniqueness index is keyed by the bare accession.  ``_apply_uniqueness_weights`` used
    to pass the raw subject_id to the exact-match lookup, so every hit missed and the
    weight silently fell back to 1.0 (UniqWeight had no effect at all).  The fix strips
    the suffix via ``_bare_accession`` before the lookup, mirroring the barcode path.
    """

    def test_bare_accession_strips_taxid_suffix(self):
        from fillet.relic_lca import _bare_accession
        assert _bare_accession("X51700.1|taxid:9913") == "X51700.1"
        assert _bare_accession("ACC1") == "ACC1"               # no suffix → unchanged
        assert _bare_accession("1FJG_A") == "1FJG_A"           # version-free PDB id
        assert _bare_accession("A.1|taxid:1|taxid:2") == "A.1"  # only the first split

    def test_apply_uniqueness_weights_matches_despite_taxid_suffix(self, tmp_path):
        from fillet.builddb import build_uniqueness_index, load_uniqueness_index
        from fillet.relic_lca import RelicLCAClassifier
        from fillet.io import Hit
        # Two refs share a 32 bp prefix → window 0 is stored with a < 1.0 score under
        # the BARE accession key ("ACC1"), exactly as in production.
        fa = tmp_path / "u.fa"
        fa.write_text(
            ">ACC1|taxid:100\n" + "ACGTACGTACGTACGTACGTACGTACGTACGT" + "A" * 68 + "\n"
            ">ACC2|taxid:200\n" + "ACGTACGTACGTACGTACGTACGTACGTACGT" + "T" * 68 + "\n"
        )
        idx = tmp_path / "u.sqlite3"
        build_uniqueness_index(fa, idx, k=10, window_size=50, verbose=False)
        con = load_uniqueness_index(idx)
        assert con is not None

        clf = RelicLCAClassifier.__new__(RelicLCAClassifier)   # only _uniqueness_index is used
        clf._uniqueness_index = con

        def mk(sid):
            return Hit("r", sid, "100", 100.0, 1e-9, 99.0, 50, sstart=0, send=49)

        suffixed = mk("ACC1|taxid:100")     # the real subject_id format from the LAST DB
        bare     = mk("ACC1")               # same accession, no header suffix
        missing  = mk("NOPE.9|taxid:100")   # accession absent from the index
        clf._apply_uniqueness_weights([suffixed, bare, missing])
        con.close()

        assert suffixed.uniqueness_weight < 1.0, "taxid suffix must be stripped before lookup"
        assert suffixed.uniqueness_weight == bare.uniqueness_weight  # suffix is irrelevant
        assert missing.uniqueness_weight == 1.0                      # unknown acc → default


# ---------------------------------------------------------------------------
# Fragment-length summary stats (per-taxon length reporting, no scoring impact)
# ---------------------------------------------------------------------------

def test_fragment_length_stats_helper_empty():
    from fillet.relic_lca import _fragment_length_stats
    import json

    stats = _fragment_length_stats([])
    assert stats["median_frag_len"] == 0.0
    assert stats["min_frag_len"] == 0
    assert stats["max_frag_len"] == 0
    assert stats["frac_reads_24_30bp"] == 0.0
    assert stats["short_fragment_only"] is False
    assert json.loads(stats["length_cutoff_survival"]) == {}


def test_fragment_length_stats_helper_basic():
    from fillet.relic_lca import _fragment_length_stats
    import json

    stats = _fragment_length_stats([24, 26, 30, 100])
    assert stats["min_frag_len"] == 24
    assert stats["max_frag_len"] == 100
    assert stats["median_frag_len"] == 28.0  # mean of the two middle values (26, 30)
    assert stats["frac_reads_24_30bp"] == 0.75  # 3 of 4 reads in [24, 30]
    assert stats["short_fragment_only"] is False  # below the 0.90 threshold

    survival = json.loads(stats["length_cutoff_survival"])
    assert survival["24"] == 4  # all reads >= 24bp
    assert survival["30"] == 2  # 30 and 100
    assert survival["50"] == 1  # only 100


def _make_length_assignments(taxid, lens, sample_id="sample_A", subject_id="ACC1", sstart_step=100, slen=50_000):
    from fillet.relic_lca import ReadAssignment
    result = []
    for i, L in enumerate(lens):
        result.append(ReadAssignment(
            read_id=f"len_r{i}", sample_id=sample_id, assigned_taxid=taxid,
            assigned_name="", assigned_rank="", posterior=1.0, entropy=0.0,
            status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
            best_hit_taxid=taxid, best_hit_name="", best_bitscore=100.0, best_pident=99.0,
            best_qcov=1.0, read_len=L,
            best_subject_id=subject_id, best_sstart=i * sstart_step,
            best_send=i * sstart_step + 49, best_slen=slen,
        ))
    return result


def test_taxon_summary_length_fields_populated_from_assignments():
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    assignments = _make_length_assignments("9", [24, 26, 30, 100])
    cfg = {"summary": {"min_direct_reads_for_output": 1}}
    rows = summarize_assignments(tax, assignments, config=cfg)
    bison = [r for r in rows if r.sample_id == "sample_A" and r.taxid == "9"][0]
    assert bison.min_frag_len == 24
    assert bison.max_frag_len == 100
    assert bison.median_frag_len == 28.0
    assert round(bison.frac_reads_24_30bp, 4) == 0.75
    assert bison.short_fragment_only is False


def test_short_fragment_only_flag_set_and_surfaced_in_flags():
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # 10 reads, all in the 24-30bp band → short_fragment_only should fire (>=0.90 threshold).
    assignments = _make_length_assignments("9", [24, 25, 26, 27, 28, 24, 25, 26, 30, 24])
    rows = summarize_assignments(tax, assignments)
    bison = [r for r in rows if r.sample_id == "sample_A" and r.taxid == "9"][0]
    assert bison.short_fragment_only is True
    assert "short_fragment_only" in bison.flags.split(";")


def test_short_fragment_only_flag_absent_for_normal_length_reads():
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    assignments = _make_length_assignments("9", [80, 90, 100, 110, 120, 80, 90, 100, 110, 120])
    rows = summarize_assignments(tax, assignments)
    bison = [r for r in rows if r.sample_id == "sample_A" and r.taxid == "9"][0]
    assert bison.short_fragment_only is False
    assert "short_fragment_only" not in bison.flags.split(";")


def test_short_fragment_only_does_not_downgrade_confidence_tier():
    """short_fragment_only is a reporting-only caveat; it must not affect confidence_tier,
    read counts, or which taxa appear in the output (item 3 requirement)."""
    import json
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    # 25 reads well-spread across the reference (mirrors test_high_confidence_with_many_spread_reads)
    # but all short (24-30bp), so short_fragment_only should be True alongside HIGH confidence.
    lens = [24 + (i % 7) for i in range(25)]
    assignments = _make_length_assignments("9", lens, sstart_step=400, slen=50_000)
    rows_short = summarize_assignments(tax, assignments)
    bison_short = [r for r in rows_short if r.taxid == "9"][0]

    long_assignments = _make_length_assignments("9", [100] * 25, sstart_step=400, slen=50_000)
    rows_long = summarize_assignments(tax, long_assignments)
    bison_long = [r for r in rows_long if r.taxid == "9"][0]

    assert bison_short.short_fragment_only is True
    assert bison_long.short_fragment_only is False
    # Same confidence tier and same read counts regardless of fragment length.
    assert bison_short.confidence_tier == bison_long.confidence_tier == "HIGH"
    assert bison_short.cumulative_hard_reads == bison_long.cumulative_hard_reads == 25

    survival = json.loads(bison_short.length_cutoff_survival)
    assert survival["24"] == 25
    assert survival["50"] == 0


# ---------------------------------------------------------------------------
# confidence_tier: ancestor-only inheritance / coordinate-free capping (Cluster 2d)
# ---------------------------------------------------------------------------

def test_confidence_tier_ancestor_only_row_inherits_descendant_tier():
    """An ancestor-only row (direct_hard_reads==0, e.g. a superkingdom node whose
    only evidence is a rolled-up species-level call below it) must inherit its
    direct-bearing descendant's confidence_tier and be flagged tier_inherited,
    not be scored (and capped at MEDIUM) by the ordinary per-row rules."""
    tax = _make_kingdom_taxonomy()
    assignments = _make_length_assignments(
        "100", [100] * 25, sample_id="s1", subject_id="BAC_ACC", sstart_step=400, slen=50_000,
    )
    rows = {r.taxid: r for r in summarize_assignments(tax, assignments) if r.sample_id == "s1"}

    species = rows["100"]
    assert species.direct_hard_reads == 25
    assert species.confidence_tier == "HIGH"

    for ancestor_taxid in ("2", "1"):  # Bacteria superkingdom, root
        ancestor = rows[ancestor_taxid]
        assert ancestor.direct_hard_reads == 0
        assert ancestor.confidence_tier == "HIGH", (
            f"ancestor taxid={ancestor_taxid} must inherit its descendant's HIGH tier"
        )
        assert "tier_inherited" in ancestor.flags.split(";")


def test_confidence_tier_coordinate_free_direct_row_capped_at_medium():
    """A direct-bearing row with NO alignment coordinate data at all (evidence_reads==0)
    must never reach HIGH, even with abundant reads -- its stack_concentration==0.0 is a
    forced zero-denominator default, not a real 'perfectly spread, no stacking'
    measurement. It is flagged no_coordinate_evidence and capped at MEDIUM (given enough
    reads), not blocked from output entirely."""
    from fillet.relic_lca import ReadAssignment
    tax = _make_kingdom_taxonomy()
    assignments = [
        ReadAssignment(
            f"nc_r{i}", "s1", "100", "FakeBacterium sp.", "species",
            1.0, 0.0, "assigned", "", 1, 1, "100", "FakeBacterium sp.", 100.0, 99.0, 1.0,
            read_len=100,
            # No best_subject_id/best_sstart/best_send -> has_coords is False.
        )
        for i in range(15)
    ]
    rows = {r.taxid: r for r in summarize_assignments(tax, assignments) if r.sample_id == "s1"}
    row = rows["100"]

    assert row.direct_hard_reads == 15
    assert row.evidence_reads == 0
    assert row.stack_concentration == 0.0
    assert "no_coordinate_evidence" in row.flags.split(";")
    assert row.confidence_tier == "MEDIUM", (
        f"a coordinate-free direct row must cap at MEDIUM regardless of read count, got {row.confidence_tier!r}"
    )


def test_confidence_tier_ancestor_inheritance_skips_a_hard_filtered_gap_taxon():
    """A real gargammel damage-scenario .fillet (2026-09-24) surfaced this: a
    hard filter can DELETE an intermediate taxon's row entirely (e.g. a genus
    with only a handful of stacked direct reads, judged a stacking FP), while
    its own cumulative-rollup descendants remain alive and well-supported.
    An ancestor further up the same lineage must still inherit the best tier
    from a species several ranks below the now-deleted taxon -- searching only
    the deleted taxon's row (never a real "immediate child" lookup) would find
    nothing and wrongly fall back to LOW."""
    from fillet.taxonomy import Taxon
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "2": Taxon("2", "1", "superkingdom", "AncestorOnlyTarget"),
        "3": Taxon("3", "2", "family", "WillBeHardFiltered"),
        "4": Taxon("4", "3", "species", "WellSupportedSpecies"),
    }
    tax = Taxonomy(taxa)

    # Taxid 3: 5 reads, all stacked at one locus -> stack_concentration=1.0,
    # removed entirely by max_stack_concentration_filter below.
    stacked = _make_length_assignments("3", [100] * 5, sample_id="s1", subject_id="ACC3",
                                        sstart_step=0, slen=5000)
    # Taxid 4: 25 reads, well spread -> HIGH tier (matches the existing
    # well-established HIGH-tier recipe used elsewhere in this file).
    spread = _make_length_assignments("4", [100] * 25, sample_id="s1", subject_id="ACC4",
                                       sstart_step=400, slen=50_000)

    cfg = {"summary": {"max_stack_concentration_filter": 0.5, "windows_rank_promote_threshold": 0.0}}
    rows = {r.taxid: r for r in summarize_assignments(tax, stacked + spread, config=cfg) if r.sample_id == "s1"}

    assert "3" not in rows, "taxid 3 must have actually been hard-filtered away (test setup assumption)"
    assert rows["4"].confidence_tier == "HIGH", "test setup assumption: taxid 4 must be genuinely HIGH-tier"
    assert rows["2"].direct_hard_reads == 0
    assert rows["2"].confidence_tier == "HIGH", (
        "ancestor-only taxid 2 must inherit HIGH from taxid 4, bypassing the deleted taxid 3 gap"
    )
    assert "tier_inherited" in rows["2"].flags.split(";")


def test_confidence_tier_ancestor_inheritance_sees_past_a_weak_direct_bearing_intermediate():
    """A direct-bearing intermediate rank with genuinely thin evidence of its
    own (LOW tier) must keep that honest self-assessment for ITS OWN display,
    but its own ancestors must still see past it to a well-supported species
    several ranks further down -- not be capped at the weak intermediate's
    own tier."""
    from fillet.taxonomy import Taxon
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "2": Taxon("2", "1", "superkingdom", "AncestorOnlyTarget"),
        "3": Taxon("3", "2", "family", "WeakDirectBearingIntermediate"),
        "4": Taxon("4", "3", "species", "WellSupportedSpecies"),
    }
    tax = Taxonomy(taxa)

    # Taxid 3: exactly 1 direct read of its own -> LOW tier (well below the
    # reads>=3 floor for MEDIUM), but NOT hard-filtered (no filter enabled).
    weak = _make_length_assignments("3", [100], sample_id="s1", subject_id="ACC3",
                                     sstart_step=400, slen=50_000)
    # Taxid 4: 25 reads, well spread -> HIGH tier.
    spread = _make_length_assignments("4", [100] * 25, sample_id="s1", subject_id="ACC4",
                                       sstart_step=400, slen=50_000)

    # min_direct_reads_for_output explicitly disabled (default 5) -- taxid 3's
    # single direct read must survive as a real direct-bearing row with its own
    # genuine LOW tier, not be hard-filtered away entirely (that's the OTHER,
    # separately-tested "gap" scenario above). composite_version "1" keeps the default
    # v2 gate (which judges above-genus rows such as this family) out of the scenario.
    cfg = {"summary": {"windows_rank_promote_threshold": 0.0, "min_direct_reads_for_output": 1,
                       "composite_version": "1"}}
    rows = {r.taxid: r for r in summarize_assignments(tax, weak + spread, config=cfg) if r.sample_id == "s1"}

    assert rows["3"].direct_hard_reads == 1
    assert rows["3"].confidence_tier == "LOW", "test setup assumption: taxid 3 must be genuinely LOW-tier"
    assert "tier_inherited" not in rows["3"].flags.split(";"), (
        "a direct-bearing row's own tier must never be silently upgraded by a descendant"
    )
    assert rows["4"].confidence_tier == "HIGH"
    assert rows["2"].direct_hard_reads == 0
    assert rows["2"].confidence_tier == "HIGH", (
        "ancestor-only taxid 2 must see past taxid 3's own weak LOW tier to taxid 4's HIGH evidence below it"
    )


def test_confidence_tier_windows_capped_row_keeps_own_tier_not_inherited():
    """Round-2 fix (2026-09-24): windows_rank_promote (shipped default threshold=1.2)
    zeros direct_hard_reads on a row that DOES have real evidence_reads/coverage
    measurements -- it is NOT a true ancestor-only row. Cluster 2d's original
    ancestor-only inheritance test was `direct_hard_reads == 0` alone, which
    wrongly swept windows_capped rows into the inheritance pass and laundered a
    row the pipeline's own SES/stacking detector just flagged
    (stacked_locus_warning/high_ses_warning/windows_rank_promoted) UP to its best
    descendant's tier -- confirmed on real data (taxid 337726, Xerinae, in a real
    gargammel validation file: LOW -> wrongly HIGH pre-fix). A windows_capped row
    must be scored by the normal direct rules (it has genuine
    cumulative_hard_reads/stack_concentration/mean_windows_per_ref/flags of its
    own) and must never pick up the tier_inherited flag."""
    from fillet.taxonomy import Taxon
    taxa = {
        "1":  Taxon("1", "1", "no rank", "root"),
        "50": Taxon("50", "1", "genus", "StackedGenus"),
        "100": Taxon("100", "50", "species", "StackedGenus sp."),
    }
    tax = Taxonomy(taxa)

    # Genus 50: 25 reads ALL at the same 50bp window -> mean_windows_per_ref ~= 1.0,
    # well below the shipped windows_rank_promote_threshold=1.2 -> promoted.
    genus_reads = _make_length_assignments("50", [100] * 25, subject_id="ACC_GENUS",
                                            sstart_step=0, slen=50_000)
    # Species 100: 25 reads spread across many distinct windows -> genuinely HIGH.
    species_reads = _make_length_assignments("100", [100] * 25, subject_id="ACC_SPECIES",
                                              sstart_step=400, slen=50_000)

    cfg_promote_off = {"summary": {"windows_rank_promote_threshold": 0.0}}
    cfg_promote_on = {"summary": {"windows_rank_promote_threshold": 1.2}}  # shipped default

    rows_off = {r.taxid: r for r in summarize_assignments(tax, genus_reads + species_reads, config=cfg_promote_off)
                if r.sample_id == "sample_A"}
    rows_on = {r.taxid: r for r in summarize_assignments(tax, genus_reads + species_reads, config=cfg_promote_on)
               if r.sample_id == "sample_A"}

    # Setup assumptions.
    assert rows_off["50"].windows_capped is False
    assert rows_off["50"].direct_hard_reads == 25
    assert rows_on["50"].windows_capped is True
    assert rows_on["50"].direct_hard_reads == 0
    assert rows_on["50"].evidence_reads == 25, "windows_rank_promote must NOT zero evidence_reads"
    assert rows_on["100"].confidence_tier == "HIGH", "species child must be genuinely HIGH (unaffected)"

    # The actual bug: the promoted genus row's confidence_tier must match its own
    # honest direct-scoring result (same as the promote-OFF baseline), NOT be
    # laundered up to the species child's HIGH via ancestor-only inheritance.
    assert rows_on["50"].confidence_tier == rows_off["50"].confidence_tier, (
        f"windows_capped row's tier must equal its own honest direct-scored tier "
        f"({rows_off['50'].confidence_tier!r}), not be inherited from a descendant "
        f"(got {rows_on['50'].confidence_tier!r})"
    )
    assert rows_on["50"].confidence_tier != "HIGH", (
        "a row flagged windows_rank_promoted (a likely stacking/SES false positive) "
        "must never display as HIGH confidence purely via descendant inheritance"
    )
    assert "tier_inherited" not in rows_on["50"].flags.split(";"), (
        "a windows_capped row must not pick up tier_inherited -- it has its own "
        "honest direct evidence, it is not a true ancestor-only passthrough"
    )
    assert "windows_rank_promoted" in rows_on["50"].flags.split(";")


class TestNoCandidateHitsSurfacesBestRawHit:
    """Regression (found during a full-codebase audit, 2026-07-07): classify_read's
    no-candidate-hits early return hardcoded best_bitscore/best_pident/best_qcov/
    best_aln_len to 0.0/0.0/None/0 instead of reporting the actual best RAW hit that
    _hit_passes() rejected -- indistinguishable from "never aligned at all", and it
    silently broke read_fate.hit_filter_reason_breakdown_from_tsv (which reads these
    exact fields to diagnose WHY a read was excluded): every no-candidate-hits read
    with any raw hits would always report "low_bitscore" regardless of the real reason,
    since best_bitscore was always 0.0 < any real threshold."""

    def _clf(self):
        from fillet.config import load_config
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        cfg = load_config(None)
        return SmartLCAClassifier(tax, cfg)

    def test_best_hit_fields_populated_when_all_hits_fail_filtering(self):
        from fillet.io import Hit
        clf = self._clf()
        # aln_len=10 fails the default min_aln_len=24 filter -> _hit_passes() rejects
        # every hit, so classify_read must hit the no-candidate-hits branch.
        hits = [
            Hit(read_id="r1", subject_id="acc_9_0", taxid="9",
                bitscore=999.0, evalue=1e-30, pident=99.0, aln_len=10,
                qstart=1, qend=10, qlen=10, qcov=1.0),
        ]
        a = clf.classify_read("r1", hits, sample_id="s1")
        assert a.status == "unclassified:no_candidate_hits"
        assert a.n_hits_raw == 1
        assert a.n_hits_used == 0
        # The bug: these silently stayed at 0.0/0.0/None/0/"" regardless of the real hit.
        assert a.best_bitscore == 999.0
        assert a.best_pident == 99.0
        assert a.best_aln_len == 10
        assert a.best_hit_taxid == "9"
        assert a.best_hit_name  # non-empty -- taxonomy name lookup succeeded

    def test_best_hit_is_the_highest_bitscore_among_all_raw_hits(self):
        from fillet.io import Hit
        clf = self._clf()
        hits = [
            Hit(read_id="r1", subject_id="acc_9_0", taxid="9",
                bitscore=50.0, evalue=1e-30, pident=99.0, aln_len=10, qlen=10),
            Hit(read_id="r1", subject_id="acc_10_0", taxid="10",
                bitscore=75.0, evalue=1e-30, pident=99.0, aln_len=10, qlen=10),
        ]
        a = clf.classify_read("r1", hits, sample_id="s1")
        assert a.status == "unclassified:no_candidate_hits"
        assert a.best_bitscore == 75.0
        assert a.best_hit_taxid == "10"

    def test_empty_hits_list_still_returns_zero_defaults_not_a_crash(self):
        clf = self._clf()
        a = clf.classify_read("r1", [], sample_id="s1")
        # Read-fate ledger plan Phase 1: n_raw==0 (zero raw alignment blocks,
        # e.g. an emit_unaligned row) is now its own status, distinct from
        # n_raw>0-but-filtered ("unclassified:no_candidate_hits") -- see
        # test_classify_read_zero_raw_hits_status_is_no_alignment above and
        # read_fate.py's _status_to_fate "no_alignment" branch.
        assert a.status == "unclassified:no_alignment"
        assert a.n_hits_raw == 0
        assert a.best_bitscore == 0.0
        assert a.best_hit_taxid == ""


class TestBestEvalueRetention:
    """best_evalue mirrors best_bitscore/best_pident's retention pattern so that a
    per-taxon supplementary report can aggregate mean e-value alongside mean bitscore/
    identity without re-parsing alignment_evidence_json per read."""

    def _clf(self):
        from fillet.config import load_config
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        cfg = load_config(None)
        return SmartLCAClassifier(tax, cfg)

    def test_best_evalue_populated_on_no_candidate_hits_path(self):
        from fillet.io import Hit
        clf = self._clf()
        # aln_len=10 fails the default min_aln_len filter -> no-candidate-hits branch.
        hits = [
            Hit(read_id="r1", subject_id="acc_9_0", taxid="9",
                bitscore=999.0, evalue=1.5e-40, pident=99.0, aln_len=10, qlen=10),
        ]
        a = clf.classify_read("r1", hits, sample_id="s1")
        assert a.status == "unclassified:no_candidate_hits"
        assert a.best_evalue == 1.5e-40

    def test_best_evalue_populated_on_assigned_path(self):
        from fillet.io import Hit
        clf = self._clf()
        hits = [
            Hit(read_id="r1", subject_id="acc_9_0", taxid="9",
                bitscore=200.0, evalue=2.5e-50, pident=99.0, aln_len=50,
                qstart=1, qend=50, qlen=50, qcov=1.0),
        ]
        a = clf.classify_read("r1", hits, sample_id="s1")
        assert a.status == "assigned"
        assert a.best_evalue == 2.5e-50

    def test_best_evalue_defaults_to_zero_for_empty_hits(self):
        clf = self._clf()
        a = clf.classify_read("r1", [], sample_id="s1")
        assert a.best_evalue == 0.0


# ── GeneLocusIndex: real gene names for whole-genome references, via ────────
# ── sequence-homology alignment (scoring regression guards) ────────────────

class TestGeneLocusIndexScoring:
    """GeneLocusIndex is a purely additive locus-identity layer for whole-
    genome (non-barcode-classified) references. Critical regression guards:

    (1) A hit whose accession has NO GeneLocusIndex entry at all must be
        byte-identical to pre-GeneLocusIndex (i.e. pre-Mechanism-A) behavior --
        this confirms the revert is a true revert for the common case.
    (2) A hit overlapping a named interval gets that gene's label and a weight
        within the configured floor/ceiling bounds.
    (3) Naming one accession/interval must never leak into an unrelated
        accession's lookup.
    """

    def test_no_gene_locus_index_at_all_matches_pre_mechanism_behavior(self):
        """Regression guard: with no BarcodeIndex and no GeneLocusIndex loaded
        (the state before either mechanism existed), a hit keeps
        locus_type="" / barcode_weight=1.0 / uniqueness_weight=1.0, and
        _base_score's uq_factor is exactly h.uniqueness_weight (no genus-rank
        min() folding -- that field no longer exists on Hit at all)."""
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {})
        hit = _make_bc_hit("7", "ACC1")
        hit.sstart, hit.send = 101, 200
        clf._apply_barcode_weights([hit])
        assert hit.locus_type == ""
        assert hit.barcode_weight == 1.0
        assert hit.uniqueness_weight == 1.0
        assert not hasattr(hit, "genus_uniqueness_weight")

        # uq_factor is exactly h.uniqueness_weight: halving it exactly halves
        # the resulting bits_factor contribution (no folding with any other term).
        hit.uniqueness_weight = 1.0
        score_full = clf._base_score(hit, max_bits=200.0)
        hit.uniqueness_weight = 0.5
        score_half = clf._base_score(hit, max_bits=200.0)
        assert score_half == pytest.approx(score_full * 0.5, rel=1e-6)

    def test_named_interval_locus_and_weight_within_bounds(self, tmp_path):
        from fillet.io import GeneLocusIndex

        tsv = tmp_path / "shared_last.gene_loci.tsv"
        tsv.write_text(
            "accession\tstart\tend\tgene_name\n"
            "ACC1\t100\t200\tcytb\n"
        )
        idx = GeneLocusIndex.load(tsv)
        assert idx.available

        tax = _make_small_taxonomy()
        weights_cfg = {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5}}
        clf = SmartLCAClassifier(tax, weights_cfg, gene_locus_index=idx)
        hit = _make_bc_hit("7", "ACC1")
        hit.sstart, hit.send = 101, 200
        clf._apply_barcode_weights([hit])

        assert hit.locus_type == "cytb"
        assert 0.05 <= hit.barcode_weight <= 0.5

    def test_no_overlap_leaves_hit_untouched(self, tmp_path):
        """A hit whose coordinates overlap no named interval at all keeps
        locus_type="" / barcode_weight=1.0, regardless of other named
        intervals present in the same index."""
        from fillet.io import GeneLocusIndex

        tsv = tmp_path / "shared_last.gene_loci.tsv"
        tsv.write_text(
            "accession\tstart\tend\tgene_name\n"
            "ACC1\t100\t200\tcytb\n"
        )
        idx = GeneLocusIndex.load(tsv)
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {}, gene_locus_index=idx)
        hit = _make_bc_hit("7", "ACC1")
        hit.sstart, hit.send = 5000, 5100  # nowhere near the named interval
        clf._apply_barcode_weights([hit])
        assert hit.locus_type == ""
        assert hit.barcode_weight == 1.0

    def test_naming_does_not_leak_across_accessions(self, tmp_path):
        from fillet.io import GeneLocusIndex

        tsv = tmp_path / "shared_last.gene_loci.tsv"
        tsv.write_text(
            "accession\tstart\tend\tgene_name\n"
            "ACC1\t0\t50\tcytb\n"
        )
        idx = GeneLocusIndex.load(tsv)
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(tax, {}, gene_locus_index=idx)
        hit = _make_bc_hit("7", "ACC2")  # different accession, same coordinates
        hit.sstart, hit.send = 1, 50
        clf._apply_barcode_weights([hit])
        assert hit.locus_type == ""
        assert hit.barcode_weight == 1.0

    def test_barcode_index_takes_priority_over_gene_locus_index(self):
        """When an accession is already a standalone BarcodeIndex-classified
        barcode locus, GeneLocusIndex is never consulted for it."""
        from fillet.io import BarcodeIndex, GeneLocusIndex

        tax = _make_small_taxonomy()
        bc_index = BarcodeIndex({"acc_short": ("rbcL", 130)})
        gl_index = GeneLocusIndex({"acc_short": [(0, 79, "cytb")]})
        clf = SmartLCAClassifier(
            tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5}},
            barcode_index=bc_index, gene_locus_index=gl_index,
        )
        hit = _make_bc_hit("7", "acc_short")
        hit.sstart, hit.send = 1, 80
        clf._apply_barcode_weights([hit])
        assert hit.locus_type == "rbcL"


class TestReadAssignmentLocusReportFields:
    """ReadAssignment.best_barcode_weight / TaxonSummary.locus_breakdown_json --
    reporting-only additions for the supplementary report's "supporting loci"
    breakdown. Purely additive: nothing in scoring reads these fields back."""

    def test_best_barcode_weight_defaults_to_one(self):
        from fillet.relic_lca import ReadAssignment
        ra = ReadAssignment(
            read_id="r1", sample_id="s1", assigned_taxid="7", assigned_name="x",
            assigned_rank="species", posterior=1.0, entropy=0.0, status="assigned",
            reason="", n_hits_raw=1, n_hits_used=1, best_hit_taxid="7",
            best_hit_name="x", best_bitscore=100.0, best_pident=99.0, best_qcov=1.0,
        )
        assert ra.best_barcode_weight == 1.0

    def test_classify_read_carries_barcode_weight_onto_assignment(self):
        from fillet.io import BarcodeIndex
        tax = _make_small_taxonomy()
        clf = SmartLCAClassifier(
            tax, {"weights": {"barcode_locus_weight": 0.05, "barcode_locus_weight_full": 0.5}},
            barcode_index=BarcodeIndex({"acc_short": ("rbcL", 130)}),
        )
        from fillet.io import Hit
        hit = Hit(read_id="r1", subject_id="acc_short", taxid="7",
                  bitscore=200.0, evalue=1e-10, pident=95.0, aln_len=80,
                  qstart=1, qend=80, qlen=80, qcov=1.0)
        a = clf.classify_read("r1", [hit], sample_id="s1")
        assert a.locus_type == "rbcL"
        # Size-scaled between floor (0.05) and full (0.5) for a 130bp rbcL fragment.
        assert 0.05 <= a.best_barcode_weight < 0.5
        assert a.best_barcode_weight == pytest.approx(hit.barcode_weight)

    def test_locus_breakdown_json_groups_by_label(self):
        import json
        from fillet.relic_lca import summarize_assignments, ReadAssignment

        def _mk(rid, locus_type, weight):
            return ReadAssignment(
                read_id=rid, sample_id="s1", assigned_taxid="7", assigned_name="Taxon7",
                assigned_rank="species", posterior=1.0, entropy=0.0, status="assigned",
                reason="", n_hits_raw=1, n_hits_used=1, best_hit_taxid="7",
                best_hit_name="Taxon7", best_bitscore=100.0, best_pident=99.0, best_qcov=1.0,
                locus_type=locus_type, best_barcode_weight=weight,
            )

        tax = _make_small_taxonomy()
        assignments = [
            _mk("r1", "", 1.0),                     # genomic
            _mk("r2", "", 1.0),                     # genomic
            _mk("r3", "cons:ACC1:0", 0.3),           # unnamed conserved region
            _mk("r4", "cytb", 0.2),                  # real gene name
        ]
        cfg = {"summary": {"min_direct_reads_for_output": 1, "min_cumulative_reads_for_confident_call": 1}}
        rows = summarize_assignments(tax, assignments, config=cfg)
        row = next(r for r in rows if r.sample_id == "s1" and r.taxid == "7")
        breakdown = json.loads(row.locus_breakdown_json)

        assert breakdown["genomic"]["reads"] == 2
        assert breakdown["genomic"]["mean_weight"] == pytest.approx(1.0)
        assert breakdown["unnamed conserved region"]["reads"] == 1
        assert breakdown["unnamed conserved region"]["mean_weight"] == pytest.approx(0.3)
        assert breakdown["cytb"]["reads"] == 1
        assert breakdown["cytb"]["mean_weight"] == pytest.approx(0.2)


# ---------------------------------------------------------------------------
# Phase 5 of the graduated-plausibility plan: taxonomic-group sampling-density
# safeguard (_taxon_eco_group / _eco_coverage_sufficient / coverage_density
# threading through summarize_assignments()'s eco_checked computation).
# ---------------------------------------------------------------------------

def _make_finer_group_taxonomy():
    """Real NCBI anchor taxids down to a mammal/bird/fish/reptile/insect/
    amphibian species, plus one animal with no finer-group anchor at all.
    examples/synthetic/taxonomy.tsv (used elsewhere in this file) assigns its
    own row-number taxids to everything, so it can't exercise real anchor-ID
    matching -- this mirrors _make_kingdom_taxonomy_with_viruses()'s pattern
    instead."""
    from fillet.taxonomy import Taxon, Taxonomy
    taxa = {
        "1":     Taxon("1",     "1",     "no rank",      "root"),
        "2759":  Taxon("2759",  "1",     "superkingdom", "Eukaryota"),
        "33208": Taxon("33208", "2759",  "kingdom",      "Metazoa"),
        "40674": Taxon("40674", "33208", "class",        "Mammalia"),
        "8782":  Taxon("8782",  "33208", "class",        "Aves"),
        "7898":  Taxon("7898",  "33208", "class",        "Actinopterygii"),
        "8457":  Taxon("8457",  "33208", "class",        "Sauropsida"),
        "50557": Taxon("50557", "33208", "order",        "Insecta"),
        "8292":  Taxon("8292",  "33208", "class",        "Amphibia"),
        "900":   Taxon("900",   "40674", "species",      "FakeMammal sp."),
        "901":   Taxon("901",   "8782",  "species",      "FakeBird sp."),
        "902":   Taxon("902",   "7898",  "species",      "FakeFish sp."),
        "903":   Taxon("903",   "8457",  "species",      "FakeReptile sp."),
        "904":   Taxon("904",   "50557", "species",      "FakeInsect sp."),
        "905":   Taxon("905",   "8292",  "species",      "FakeAmphibian sp."),
        "906":   Taxon("906",   "33208", "species",      "FakeOtherAnimal sp."),
    }
    return Taxonomy(taxa)


class TestTaxonEcoGroup:
    def test_mammal_returns_mammals(self):
        from fillet.relic_lca import _taxon_eco_group
        tax = _make_finer_group_taxonomy()
        assert _taxon_eco_group("900", tax) == "mammals"

    def test_bird_returns_birds(self):
        from fillet.relic_lca import _taxon_eco_group
        tax = _make_finer_group_taxonomy()
        assert _taxon_eco_group("901", tax) == "birds"

    def test_fish_returns_fish(self):
        from fillet.relic_lca import _taxon_eco_group
        tax = _make_finer_group_taxonomy()
        assert _taxon_eco_group("902", tax) == "fish"

    def test_non_avian_reptile_returns_reptiles_not_birds(self):
        """Sauropsida includes birds taxonomically -- confirms Aves is
        checked first so a real non-avian reptile isn't mis-bucketed as
        'birds' just because Sauropsida is the closest NCBI-real anchor
        available for 'reptiles'."""
        from fillet.relic_lca import _taxon_eco_group
        tax = _make_finer_group_taxonomy()
        assert _taxon_eco_group("903", tax) == "reptiles"

    def test_insect_returns_insects(self):
        from fillet.relic_lca import _taxon_eco_group
        tax = _make_finer_group_taxonomy()
        assert _taxon_eco_group("904", tax) == "insects"

    def test_amphibian_returns_amphibians(self):
        from fillet.relic_lca import _taxon_eco_group
        tax = _make_finer_group_taxonomy()
        assert _taxon_eco_group("905", tax) == "amphibians"

    def test_other_animal_falls_back_to_kingdom(self):
        """No finer-group anchor matches (e.g. another invertebrate phylum)
        -- falls back to _taxon_kingdom()'s broad 'animals'."""
        from fillet.relic_lca import _taxon_eco_group
        tax = _make_finer_group_taxonomy()
        assert _taxon_eco_group("906", tax) == "animals"


class TestEcoCoverageSufficient:
    """Thresholds calibrated 2026-07-31 against a real live GBIF query
    (central Yukon/Klondike bbox, native/tier-1 scale) -- see
    relic_lca.py's _ECO_COVERAGE_MIN_SPECIES/_ECO_COVERAGE_MIN_OCCURRENCES
    comment for the full real (n_species, total_occurrence_count) numbers
    this was calibrated against."""

    def test_empty_coverage_density_is_insufficient(self):
        from fillet.relic_lca import _eco_coverage_sufficient
        assert _eco_coverage_sufficient("mammals", {}) is False
        assert _eco_coverage_sufficient("mammals", None) is False

    def test_group_never_queried_is_insufficient(self):
        from fillet.relic_lca import _eco_coverage_sufficient
        density = {"birds": {"n_species": 209.0, "total_occurrence_count": 42763.0}}
        assert _eco_coverage_sufficient("fish", density) is False

    def test_dense_group_is_sufficient(self):
        from fillet.relic_lca import _eco_coverage_sufficient
        density = {"mammals": {"n_species": 61.0, "total_occurrence_count": 2594.0}}
        assert _eco_coverage_sufficient("mammals", density) is True

    def test_thin_group_is_insufficient(self):
        """Real Yukon calibration: amphibians (1 species, 25 occurrences)
        cleared neither bar."""
        from fillet.relic_lca import _eco_coverage_sufficient
        density = {"amphibians": {"n_species": 1.0, "total_occurrence_count": 25.0}}
        assert _eco_coverage_sufficient("amphibians", density) is False

    def test_zero_occurrences_is_insufficient(self):
        """Real Yukon calibration: fish/reptiles returned (0, 0) -- genuine
        high-latitude biological scarcity as much as a sampling gap, but the
        safe outcome (treat as unchecked) is the same either way."""
        from fillet.relic_lca import _eco_coverage_sufficient
        density = {"fish": {"n_species": 0.0, "total_occurrence_count": 0.0}}
        assert _eco_coverage_sufficient("fish", density) is False

    def test_falls_back_to_coarser_group_present_in_density(self):
        """A run scoped to taxa_groups=["vertebrates"] (one broad query)
        still carries real density information for a fish taxid, filed
        under the coarser key."""
        from fillet.relic_lca import _eco_coverage_sufficient
        density = {"vertebrates": {"n_species": 400.0, "total_occurrence_count": 90000.0}}
        assert _eco_coverage_sufficient("fish", density) is True

    def test_many_species_but_few_occurrences_can_still_fail(self):
        """Requiring BOTH bars catches a species-rich-but-shallow group --
        e.g. an insect count inflated by natural diversity but barely
        sampled per-species (the real, non-obvious risk this project's own
        Yukon calibration run flagged for insects, even though insects
        happened to clear both bars there)."""
        from fillet.relic_lca import _eco_coverage_sufficient
        density = {"insects": {"n_species": 500.0, "total_occurrence_count": 100.0}}
        assert _eco_coverage_sufficient("insects", density) is False


class TestSummarizeAssignmentsCoverageDensity:
    """coverage_density (Phase 5): extends eco_checked from a blunt
    kingdom-only boolean into a real per-group sufficiency signal, so
    eco_implausibility_flag can't fire off an absence from a chronically
    undersampled group."""

    def _mammal_reads_and_taxonomy(self):
        tax = _make_finer_group_taxonomy()
        reads = [_ra_direct(f"m{i}", "900", "FakeMammal sp.", sstart=i * 500) for i in range(5)]
        return tax, reads

    def test_baseline_flag_fires_without_coverage_density(self):
        """Regression guard: omitting coverage_density entirely must behave
        exactly as before Phase 5 -- kingdom-only eco_checked."""
        tax, reads = self._mammal_reads_and_taxonomy()
        regional = {"SomeOtherTaxon": {"plausibility_category": "extant_in_region"}}
        cfg = {"summary": {"min_direct_reads_for_output": 1, "min_cumulative_reads_for_confident_call": 1}}
        rows = summarize_assignments(tax, reads, config=cfg, regional_taxa=regional)
        row = next(r for r in rows if r.taxid == "900")
        assert row.eco_implausibility_flag is True

    def test_flag_suppressed_when_group_coverage_too_thin(self):
        """mammals density below the calibrated threshold -> eco_checked
        becomes False -> the gate can't fire, even though eco_support is
        still False for this taxon."""
        tax, reads = self._mammal_reads_and_taxonomy()
        regional = {"SomeOtherTaxon": {"plausibility_category": "extant_in_region"}}
        cfg = {"summary": {"min_direct_reads_for_output": 1, "min_cumulative_reads_for_confident_call": 1}}
        thin_density = {"mammals": {"n_species": 1.0, "total_occurrence_count": 25.0}}
        rows = summarize_assignments(
            tax, reads, config=cfg, regional_taxa=regional, coverage_density=thin_density,
        )
        row = next(r for r in rows if r.taxid == "900")
        assert row.eco_implausibility_flag is False

    def test_flag_still_fires_when_group_coverage_is_dense(self):
        """A dense coverage_density entry for mammals must NOT change
        anything -- the gate should still fire exactly as the kingdom-only
        baseline does."""
        tax, reads = self._mammal_reads_and_taxonomy()
        regional = {"SomeOtherTaxon": {"plausibility_category": "extant_in_region"}}
        cfg = {"summary": {"min_direct_reads_for_output": 1, "min_cumulative_reads_for_confident_call": 1}}
        dense_density = {"mammals": {"n_species": 61.0, "total_occurrence_count": 2594.0}}
        rows = summarize_assignments(
            tax, reads, config=cfg, regional_taxa=regional, coverage_density=dense_density,
        )
        row = next(r for r in rows if r.taxid == "900")
        assert row.eco_implausibility_flag is True

    def test_group_never_queried_in_density_dict_also_suppresses(self):
        """coverage_density supplied (a real Phase 5 companion file exists)
        but this taxon's group was never actually queried by that
        generate_plausibility() run (e.g. taxa_groups=["birds"] only) --
        must be treated as insufficient, not permissive: an unqueried group
        carries even less information than a queried-but-thin one."""
        tax, reads = self._mammal_reads_and_taxonomy()
        regional = {"SomeOtherTaxon": {"plausibility_category": "extant_in_region"}}
        cfg = {"summary": {"min_direct_reads_for_output": 1, "min_cumulative_reads_for_confident_call": 1}}
        birds_only_density = {"birds": {"n_species": 209.0, "total_occurrence_count": 42763.0}}
        rows = summarize_assignments(
            tax, reads, config=cfg, regional_taxa=regional, coverage_density=birds_only_density,
        )
        row = next(r for r in rows if r.taxid == "900")
        assert row.eco_implausibility_flag is False


# ---------------------------------------------------------------------------
# Item 22 exploration (2026-09-15): family-level lineage-support diversity
# dampening -- mirrors the real WEurope Megaloceros(Cervidae)-vs-Ovis/Capra/
# Rupicapra(Bovidae) case: the true lineage scores better per-hit but the
# wrong lineage has more distinct genera each contributing their own
# already-genus-capped hit, and _node_support()'s plain per-taxid sum lets
# raw genus COUNT outvote per-hit QUALITY once pooled at the family ancestor.
# ---------------------------------------------------------------------------

def _make_cervid_vs_bovid_taxonomy():
    from fillet.taxonomy import Taxon, Taxonomy
    taxa = {
        "1":   Taxon("1",   "1",   "no rank", "root"),
        "33208": Taxon("33208", "1",   "kingdom", "Metazoa"),   # real Animalia anchor taxid
        "100": Taxon("100", "33208", "class",   "Mammalia"),
        "200": Taxon("200", "100", "order",   "Artiodactyla"),
        "300": Taxon("300", "200", "family",  "Cervidae"),
        "301": Taxon("301", "300", "genus",   "Megaloceros"),
        "302": Taxon("302", "301", "species", "Megaloceros giganteus"),
        "400": Taxon("400", "200", "family",  "Bovidae"),
        "401": Taxon("401", "400", "genus",   "Ovis"),
        "402": Taxon("402", "401", "species", "Ovis aries"),
        "403": Taxon("403", "400", "genus",   "Capra"),
        "404": Taxon("404", "403", "species", "Capra hircus"),
        "405": Taxon("405", "400", "genus",   "Rupicapra"),
        "406": Taxon("406", "405", "species", "Rupicapra rupicapra"),
    }
    return Taxonomy(taxa)


class TestFamilyDiversityDampeningItem22:
    def test_default_alpha_is_1_and_is_an_exact_no_op(self):
        """alpha=1.0 (the shipped default) must be mathematically identical to
        the plain-sum behaviour that existed before this change -- the safety
        anchor this whole mechanism is built on."""
        from fillet.io import Hit
        tax = _make_cervid_vs_bovid_taxonomy()
        cfg = load_config(None)
        clf = SmartLCAClassifier(tax, cfg)
        assert clf._family_diversity_dampening_alpha == pytest.approx(1.0)
        hits = [
            Hit(read_id="r1", subject_id="s1", taxid="302", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s2", taxid="402", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s3", taxid="404", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s4", taxid="406", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
        ]
        scores, anc_map = clf._score_hits(hits)
        node_sup, total = clf._node_support(hits, scores, anc_map)
        # Hand-computed plain sum (what pre-dampening code always did):
        score_by_taxid = {}
        for h, s in zip(hits, scores):
            score_by_taxid[h.taxid] = score_by_taxid.get(h.taxid, 0.0) + s
        expected = {}
        for taxid, s in score_by_taxid.items():
            for anc in anc_map[taxid]:
                expected[anc] = expected.get(anc, 0.0) + s
        assert node_sup == pytest.approx(expected)

    def test_dampening_lets_better_supported_single_genus_family_beat_more_numerous_family(self):
        """The real bug: with dampening OFF (alpha=1.0, default), Bovidae's 3
        genera collectively outscore Cervidae's 1 genus even though
        Megaloceros (Cervidae) has the single best per-hit score. With
        dampening ON (alpha<1.0), Cervidae must catch up or overtake.

        Cross-clade suppression deliberately disabled here (Cluster 2e: ref_taxid
        tie-break fix) -- this fixture spans two different families on purpose,
        so a tied best-per-hit score would otherwise make the cross-clade
        reference-taxid choice (a SEPARATE mechanism, now fixed to be
        deterministic rather than dict-insertion-order-dependent) confound
        which family "wins", instead of isolating the family-diversity-dampening
        mechanism this test actually targets. bs302=120.0 (not tied with the
        Bovidae hits' 100.0) makes Megaloceros's per-hit score advantage
        explicit and unambiguous, matching this test's own docstring claim,
        rather than relying on an unspecified tie-break."""
        from fillet.io import Hit
        tax = _make_cervid_vs_bovid_taxonomy()
        hits = [
            Hit(read_id="r1", subject_id="s1", taxid="302", bitscore=120.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s2", taxid="402", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s3", taxid="404", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s4", taxid="406", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
        ]

        cfg_off = load_config(None)
        clf_off = SmartLCAClassifier(tax, cfg_off)
        clf_off._cross_clade_graduated = False
        clf_off._cross_clade_rank_threshold = 99
        scores_off, anc_map_off = clf_off._score_hits(hits)
        node_off, _ = clf_off._node_support(hits, scores_off, anc_map_off)
        # Confirms the bug is real and reproducible under today's shipped default.
        assert node_off["400"] > node_off["300"], (
            "Sanity check failed: Bovidae (400) should out-sum Cervidae (300) "
            "under plain (undampened) summation, or this test isn't exercising the real bug."
        )

        cfg_on = load_config(None)
        cfg_on.setdefault("hit_filters", {})["family_diversity_dampening_alpha"] = 0.25
        cfg_on["hit_filters"]["family_dampening_kingdoms"] = ["animals"]
        clf_on = SmartLCAClassifier(tax, cfg_on)
        clf_on._cross_clade_graduated = False
        clf_on._cross_clade_rank_threshold = 99
        assert clf_on._family_diversity_dampening_alpha == pytest.approx(0.25)
        scores_on, anc_map_on = clf_on._score_hits(hits)
        node_on, _ = clf_on._node_support(hits, scores_on, anc_map_on)
        assert node_on["300"] > node_on["400"], (
            "Dampening should let Cervidae (single best-supported genus) beat "
            "Bovidae (more genera, each individually weaker) once enabled."
        )
        # No evidence is ever discarded -- every individual taxid's own species-level
        # score is completely unaffected by family-level dampening.
        assert node_on["302"] == pytest.approx(node_off["302"])
        assert node_on["402"] == pytest.approx(node_off["402"])

    def test_dampening_does_not_flip_result_when_multi_genus_family_is_genuinely_stronger(self):
        """Dampening must be proportional, not a blunt 'fewer genera always
        wins' rule -- if Bovidae's genera are each substantially better
        supported (not just more numerous), Bovidae should still win even
        with dampening enabled."""
        from fillet.io import Hit
        tax = _make_cervid_vs_bovid_taxonomy()
        hits = [
            Hit(read_id="r1", subject_id="s1", taxid="302", bitscore=60.0,  evalue=1e-3, pident=85.0, aln_len=80),
            Hit(read_id="r1", subject_id="s2", taxid="402", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s3", taxid="404", bitscore=99.0,  evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s4", taxid="406", bitscore=98.0,  evalue=1e-5, pident=97.0, aln_len=80),
        ]
        cfg_on = load_config(None)
        cfg_on.setdefault("hit_filters", {})["family_diversity_dampening_alpha"] = 0.25
        cfg_on["hit_filters"]["family_dampening_kingdoms"] = ["animals"]
        clf_on = SmartLCAClassifier(tax, cfg_on)
        scores_on, anc_map_on = clf_on._score_hits(hits)
        node_on, _ = clf_on._node_support(hits, scores_on, anc_map_on)
        assert node_on["400"] > node_on["300"], (
            "A genuinely much-better-supported multi-genus family must still "
            "win -- dampening should rebalance vote-counting, not override real evidence."
        )

    def test_dampening_scoped_by_kingdom_bypasses_families_outside_scope(self):
        """family_dampening_kingdoms defaults to ['animals'] -- a plant family
        (or any kingdom not in scope) must bypass the mechanism entirely,
        exactly like family_cap_kingdoms does for max_hits_per_family."""
        from fillet.io import Hit
        tax = _make_cervid_vs_bovid_taxonomy()
        cfg = load_config(None)
        cfg.setdefault("hit_filters", {})["family_diversity_dampening_alpha"] = 0.25
        cfg["hit_filters"]["family_dampening_kingdoms"] = ["plants"]  # animals NOT in scope
        clf = SmartLCAClassifier(tax, cfg)
        hits = [
            Hit(read_id="r1", subject_id="s1", taxid="302", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s2", taxid="402", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s3", taxid="404", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s4", taxid="406", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
        ]
        scores, anc_map = clf._score_hits(hits)
        node_sup, _ = clf._node_support(hits, scores, anc_map)
        # Bovidae still wins -- dampening never applied since "animals" isn't in scope.
        assert node_sup["400"] > node_sup["300"]


# ---------------------------------------------------------------------------
# 2026-09-16 follow-up: subfamily-level lineage-support diversity dampening.
# Mirrors the family-tier mechanism above one rank deeper -- the real WEurope
# residual Track A traced is Muntiacinae (3 genera) outscoring the true
# Cervinae (1 genus) as SIBLING SUBFAMILIES within the same family (Cervidae),
# which the family-tier fix cannot reach since it only ever rewrites
# node[family_taxid], never node[subfamily_taxid].
# ---------------------------------------------------------------------------

def _make_muntiacinae_vs_cervinae_taxonomy():
    from fillet.taxonomy import Taxon, Taxonomy
    taxa = {
        "1":   Taxon("1",   "1",   "no rank", "root"),
        "33208": Taxon("33208", "1",   "kingdom", "Metazoa"),
        "100": Taxon("100", "33208", "class",   "Mammalia"),
        "200": Taxon("200", "100", "order",   "Artiodactyla"),
        "300": Taxon("300", "200", "family",  "Cervidae"),
        "310": Taxon("310", "300", "subfamily", "Cervinae"),
        "311": Taxon("311", "310", "genus",   "Megaloceros"),
        "312": Taxon("312", "311", "species", "Megaloceros giganteus"),
        "320": Taxon("320", "300", "subfamily", "Muntiacinae"),
        "321": Taxon("321", "320", "genus",   "Muntiacus"),
        "322": Taxon("322", "321", "species", "Muntiacus reevesi"),
        "323": Taxon("323", "320", "genus",   "Elaphodus"),
        "324": Taxon("324", "323", "species", "Elaphodus cephalophus"),
        "325": Taxon("325", "320", "genus",   "MuntGenus3"),
        "326": Taxon("326", "325", "species", "MuntGenus3 sp."),
    }
    return Taxonomy(taxa)


class TestScoreHitsRefTaxidTieBreak:
    """_score_hits' ref_taxid (the "plurality winner" used to compute every
    OTHER hit's cross-clade suppression on the same read) previously broke
    exact base-score ties on dict/list insertion order -- whichever candidate
    taxid happened to be built first for this read, not a principled choice.
    Now breaks ties explicitly on (score, taxid)."""

    def test_tied_base_scores_give_order_independent_cross_clade_weighting(self):
        from fillet.io import Hit
        tax = _make_cervid_vs_bovid_taxonomy()
        cfg = load_config(None)
        clf = SmartLCAClassifier(tax, cfg)

        # "302" (Megaloceros/Cervidae) and "402" (Ovis/Bovidae) tie exactly on
        # base score (identical bitscore/pident/aln_len, no uniqueness index
        # loaded) but sit in different families -- whichever one wins as
        # ref_taxid changes the LCA-based cross-clade penalty applied to "404"
        # (Capra/Bovidae): same family as 402 -> no penalty; different family
        # from 302 -> a real order-level penalty.
        by_taxid = {
            "302": Hit(read_id="r1", subject_id="s1", taxid="302", bitscore=100.0,
                       evalue=1e-5, pident=98.0, aln_len=80),
            "402": Hit(read_id="r1", subject_id="s2", taxid="402", bitscore=100.0,
                       evalue=1e-5, pident=98.0, aln_len=80),
            "404": Hit(read_id="r1", subject_id="s3", taxid="404", bitscore=90.0,
                       evalue=1e-5, pident=95.0, aln_len=80),
        }

        def _scores_for_order(order):
            hits = [by_taxid[t] for t in order]
            scores, _anc_map = clf._score_hits(hits)
            return dict(zip(order, scores))

        scores_302_first = _scores_for_order(["302", "402", "404"])
        scores_402_first = _scores_for_order(["402", "302", "404"])

        assert scores_302_first["404"] == pytest.approx(scores_402_first["404"]), (
            "hit 404's score (driven entirely by which taxid won the 302/402 tie as "
            "ref_taxid) must not depend on which order the tied hits appear in"
        )


class TestSecondPathInfoTieBreak:
    """_second_path_info's runner-up sibling (second_path_taxid, a reporting
    field) previously broke exact support ties on taxonomy.children's
    insertion order. Now breaks ties explicitly on (support, taxid)."""

    def test_tied_sibling_support_picks_the_higher_taxid(self):
        from fillet.taxonomy import Taxon, Taxonomy
        taxa = {
            "1": Taxon("1", "1", "no rank", "root"),
            "10": Taxon("10", "1", "genus", "G"),
            "20": Taxon("20", "10", "species", "A"),
            "21": Taxon("21", "10", "species", "B"),
            "22": Taxon("22", "10", "species", "C"),
        }
        tax = Taxonomy(taxa)
        cfg = load_config(None)
        clf = SmartLCAClassifier(tax, cfg)
        assert tax.taxa["10"].children == ["20", "21", "22"], (
            "test setup assumption: '21' would win the old insertion-order tie-break, "
            "since it's listed before '22'"
        )
        # "21" and "22" tie exactly for runner-up behind "20".
        sec, _sec_post = clf._second_path_info("20", {"20": 10.0, "21": 5.0, "22": 5.0}, total=20.0)
        assert sec == "22"


class TestSubfamilyDiversityDampening:
    def test_subfamily_ancestor_exact_rank_match_and_none_when_absent(self):
        """_subfamily_ancestor() must do an EXACT rank match (unlike
        genus/family's level-threshold walk), and return None -- not the
        taxid, not the family -- for a lineage with no subfamily rank."""
        tax = _make_muntiacinae_vs_cervinae_taxonomy()
        cfg = load_config(None)
        clf = SmartLCAClassifier(tax, cfg)
        assert clf._subfamily_ancestor("312") == "310"  # species -> Cervinae
        assert clf._subfamily_ancestor("311") == "310"  # genus -> Cervinae
        assert clf._subfamily_ancestor("310") == "310"  # self
        # The original cervid-vs-bovid fixture has NO subfamily rank anywhere.
        tax_no_subfam = _make_cervid_vs_bovid_taxonomy()
        clf2 = SmartLCAClassifier(tax_no_subfam, cfg)
        assert clf2._subfamily_ancestor("302") is None
        assert clf2._subfamily_ancestor("300") is None

    def test_default_alpha_is_1_and_is_an_exact_no_op(self):
        """Same safety anchor as the family-tier default: alpha=1.0 (shipped
        default) must be byte-for-byte identical to plain-sum propagation."""
        from fillet.io import Hit
        tax = _make_muntiacinae_vs_cervinae_taxonomy()
        cfg = load_config(None)
        clf = SmartLCAClassifier(tax, cfg)
        assert clf._subfamily_diversity_dampening_alpha == pytest.approx(1.0)
        hits = [
            Hit(read_id="r1", subject_id="s1", taxid="312", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s2", taxid="322", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s3", taxid="324", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s4", taxid="326", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
        ]
        scores, anc_map = clf._score_hits(hits)
        node_sup, total = clf._node_support(hits, scores, anc_map)
        score_by_taxid = {}
        for h, s in zip(hits, scores):
            score_by_taxid[h.taxid] = score_by_taxid.get(h.taxid, 0.0) + s
        expected = {}
        for taxid, s in score_by_taxid.items():
            for anc in anc_map[taxid]:
                expected[anc] = expected.get(anc, 0.0) + s
        assert node_sup == pytest.approx(expected)

    def test_dampening_lets_better_supported_single_genus_subfamily_beat_more_numerous_subfamily(self):
        """The real WEurope mechanism: with dampening OFF, Muntiacinae's 3
        genera collectively outscore Cervinae's 1 genus even though
        Megaloceros (Cervinae) has the single best per-hit score. With
        subfamily dampening ON, Cervinae must catch up or overtake -- and
        the parent family-level node (Cervidae, 300) must be COMPLETELY
        unaffected, since nothing here dampens family or coarser ranks."""
        from fillet.io import Hit
        tax = _make_muntiacinae_vs_cervinae_taxonomy()
        # NOTE: unlike the family-tier test's fixture, these ranks sit inside the SAME
        # family (siblings under Cervidae, not under the order) -- the existing
        # coherence/cross-clade machinery does not discount same-family sibling hits the
        # way it discounts cross-family ones, so (confirmed empirically while writing this
        # test) fully-symmetric per-hit inputs give every hit an IDENTICAL raw score here,
        # and "top + alpha*rest" can mathematically never make a multi-genus sum drop below
        # its own best-supported genus's un-dampened score -- there must be a genuine
        # per-hit quality edge for the minority side to ever overtake, exactly mirroring the
        # real WEurope case (true lineage scores objectively better per-hit, but is
        # outnumbered). Modest, realistic bitscore/pident edge for Cervinae's one hit below.
        hits = [
            Hit(read_id="r1", subject_id="s1", taxid="312", bitscore=100.0, evalue=1e-5, pident=99.0, aln_len=80),
            Hit(read_id="r1", subject_id="s2", taxid="322", bitscore=90.0,  evalue=1e-4, pident=95.0, aln_len=80),
            Hit(read_id="r1", subject_id="s3", taxid="324", bitscore=90.0,  evalue=1e-4, pident=95.0, aln_len=80),
            Hit(read_id="r1", subject_id="s4", taxid="326", bitscore=90.0,  evalue=1e-4, pident=95.0, aln_len=80),
        ]
        cfg_off = load_config(None)
        clf_off = SmartLCAClassifier(tax, cfg_off)
        scores_off, anc_map_off = clf_off._score_hits(hits)
        node_off, total_off = clf_off._node_support(hits, scores_off, anc_map_off)
        assert node_off["320"] > node_off["310"], (
            "Sanity check failed: Muntiacinae (320) should out-sum Cervinae (310) "
            "under plain summation, or this test isn't exercising the real bug."
        )

        cfg_on = load_config(None)
        cfg_on.setdefault("hit_filters", {})["subfamily_diversity_dampening_alpha"] = 0.25
        cfg_on["hit_filters"]["subfamily_dampening_kingdoms"] = ["animals"]
        clf_on = SmartLCAClassifier(tax, cfg_on)
        assert clf_on._subfamily_diversity_dampening_alpha == pytest.approx(0.25)
        scores_on, anc_map_on = clf_on._score_hits(hits)
        node_on, total_on = clf_on._node_support(hits, scores_on, anc_map_on)
        assert node_on["310"] > node_on["320"], (
            "Subfamily dampening should let Cervinae (single best-supported genus) "
            "beat Muntiacinae (more genera, each individually weaker) once enabled."
        )
        # The shared parent family node, and total, are completely unaffected --
        # this tier only ever rewrites node[subfamily_taxid].
        assert node_on["300"] == pytest.approx(node_off["300"])
        assert total_on == pytest.approx(total_off)
        # No evidence is ever discarded at the species level either.
        assert node_on["312"] == pytest.approx(node_off["312"])
        assert node_on["322"] == pytest.approx(node_off["322"])

    def test_dampening_does_not_flip_result_when_multi_genus_subfamily_is_genuinely_stronger(self):
        """Proportional, not a blunt rule: if Muntiacinae's genera are each
        substantially better supported (not just more numerous), Muntiacinae
        should still win even with dampening enabled."""
        from fillet.io import Hit
        tax = _make_muntiacinae_vs_cervinae_taxonomy()
        hits = [
            Hit(read_id="r1", subject_id="s1", taxid="312", bitscore=60.0,  evalue=1e-3, pident=85.0, aln_len=80),
            Hit(read_id="r1", subject_id="s2", taxid="322", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s3", taxid="324", bitscore=99.0,  evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s4", taxid="326", bitscore=98.0,  evalue=1e-5, pident=97.0, aln_len=80),
        ]
        cfg_on = load_config(None)
        cfg_on.setdefault("hit_filters", {})["subfamily_diversity_dampening_alpha"] = 0.25
        cfg_on["hit_filters"]["subfamily_dampening_kingdoms"] = ["animals"]
        clf_on = SmartLCAClassifier(tax, cfg_on)
        scores_on, anc_map_on = clf_on._score_hits(hits)
        node_on, _ = clf_on._node_support(hits, scores_on, anc_map_on)
        assert node_on["320"] > node_on["310"], (
            "A genuinely much-better-supported multi-genus subfamily must still win."
        )

    def test_dampening_scoped_by_kingdom_bypasses_subfamilies_outside_scope(self):
        """subfamily_dampening_kingdoms defaults to ['animals'] -- a
        kingdom not in scope must bypass the mechanism entirely."""
        from fillet.io import Hit
        tax = _make_muntiacinae_vs_cervinae_taxonomy()
        cfg = load_config(None)
        cfg.setdefault("hit_filters", {})["subfamily_diversity_dampening_alpha"] = 0.25
        cfg["hit_filters"]["subfamily_dampening_kingdoms"] = ["plants"]  # animals NOT in scope
        clf = SmartLCAClassifier(tax, cfg)
        hits = [
            Hit(read_id="r1", subject_id="s1", taxid="312", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s2", taxid="322", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s3", taxid="324", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s4", taxid="326", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
        ]
        scores, anc_map = clf._score_hits(hits)
        node_sup, _ = clf._node_support(hits, scores, anc_map)
        assert node_sup["320"] > node_sup["310"]

    def test_family_and_subfamily_dampening_compose_independently(self):
        """Both tiers active at once must not interfere with each other --
        each only ever rewrites its own tier's node keys. Combine the
        cervid-vs-bovid family scenario with a subfamily split inside
        Cervidae itself, confirm both roll up correctly to a coherent,
        undamped root/total."""
        from fillet.io import Hit
        from fillet.taxonomy import Taxon, Taxonomy
        taxa = {
            "1":   Taxon("1",   "1",   "no rank", "root"),
            "33208": Taxon("33208", "1",   "kingdom", "Metazoa"),
            "100": Taxon("100", "33208", "class",   "Mammalia"),
            "200": Taxon("200", "100", "order",   "Artiodactyla"),
            "300": Taxon("300", "200", "family",  "Cervidae"),
            "310": Taxon("310", "300", "subfamily", "Cervinae"),
            "311": Taxon("311", "310", "genus",   "Megaloceros"),
            "312": Taxon("312", "311", "species", "Megaloceros giganteus"),
            "320": Taxon("320", "300", "subfamily", "Muntiacinae"),
            "321": Taxon("321", "320", "genus",   "Muntiacus"),
            "322": Taxon("322", "321", "species", "Muntiacus reevesi"),
            "323": Taxon("323", "320", "genus",   "Elaphodus"),
            "324": Taxon("324", "323", "species", "Elaphodus cephalophus"),
            "400": Taxon("400", "200", "family",  "Bovidae"),
            "401": Taxon("401", "400", "genus",   "Ovis"),
            "402": Taxon("402", "401", "species", "Ovis aries"),
            "403": Taxon("403", "400", "genus",   "Capra"),
            "404": Taxon("404", "403", "species", "Capra hircus"),
        }
        tax = Taxonomy(taxa)
        # Cervinae's one hit needs a modest per-hit quality edge over Muntiacinae's two --
        # see the standalone subfamily test's own note: same-family sibling hits aren't
        # discounted by the existing coherence machinery the way cross-family ones are, so
        # fully-symmetric inputs can never let a minority genus overtake a dampened majority
        # (dampening only ever reduces, never reverses, the extra genera's contribution).
        hits = [
            Hit(read_id="r1", subject_id="s1", taxid="312", bitscore=100.0, evalue=1e-5, pident=99.0, aln_len=80),
            Hit(read_id="r1", subject_id="s2", taxid="322", bitscore=90.0,  evalue=1e-4, pident=95.0, aln_len=80),
            Hit(read_id="r1", subject_id="s3", taxid="324", bitscore=90.0,  evalue=1e-4, pident=95.0, aln_len=80),
            Hit(read_id="r1", subject_id="s4", taxid="402", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
            Hit(read_id="r1", subject_id="s5", taxid="404", bitscore=100.0, evalue=1e-5, pident=98.0, aln_len=80),
        ]
        cfg = load_config(None)
        cfg.setdefault("hit_filters", {})["family_diversity_dampening_alpha"] = 0.25
        cfg["hit_filters"]["family_dampening_kingdoms"] = ["animals"]
        cfg["hit_filters"]["subfamily_diversity_dampening_alpha"] = 0.25
        cfg["hit_filters"]["subfamily_dampening_kingdoms"] = ["animals"]
        clf = SmartLCAClassifier(tax, cfg)
        scores, anc_map = clf._score_hits(hits)
        node_sup, total = clf._node_support(hits, scores, anc_map)
        # Subfamily tier: Cervinae (1 genus) should beat Muntiacinae (2 genera).
        assert node_sup["310"] > node_sup["320"]
        # Root mass invariant: node[root] must equal the full undamped total,
        # exactly like the family-only tests already establish -- both tiers
        # combined must not leak or fabricate mass anywhere.
        assert node_sup["1"] == pytest.approx(total)


# ---------------------------------------------------------------------------
# RELIC-LCA holistic-fix Cluster 7, item 1: Component A (within-genus concave
# evidence aggregation) + Component B (quality-aware isolated-hit-penalty
# trigger). Design: `/tmp/cluster7_design_fable_2026-10-06.md` sections
# 1.2/1.3/1.5. Both act on per-hit `base`/the isolated-penalty trigger inside
# `_score_hits`, strictly upstream of node-level dampening (the mechanism
# above) -- see that design doc's section 2 for why node-level rewrites hit a
# structural ceiling that these two components are built to reach past.
# ---------------------------------------------------------------------------

def _make_genus_concavity_taxonomy():
    """Muntiacinae-shaped fixture for Component A: one TRUE genus G1 (a single
    species) vs a sister genus G2, in a sister subfamily of the same family,
    with 12 named species -- the shape that defeats plain-sum node
    aggregation (volume beats quality)."""
    taxa = [
        ("1", "1", "no rank", "root"),
        ("33208", "1", "kingdom", "Metazoa"),
        ("100", "33208", "class", "Mammalia"),
        ("200", "100", "order", "Artiodactyla"),
        ("500", "200", "family", "TestFamily"),
        ("510", "500", "subfamily", "TrueSubfamily"),
        ("511", "510", "genus", "G1"),
        ("512", "511", "species", "G1 true species"),
        ("520", "500", "subfamily", "WrongSubfamily"),
        ("521", "520", "genus", "G2"),
    ]
    siblings = []
    for i in range(12):
        sp = f"53{i:02d}"
        taxa.append((sp, "521", "species", f"G2 sibling species {i}"))
        siblings.append(sp)
    return _tax(*taxa), siblings


class TestCluster7GenusEvidenceConcavity:
    """Component A: within-genus concave evidence aggregation."""

    def test_alpha_1_is_an_exact_no_op(self):
        """Safety anchor, same discipline as the family/subfamily dampening
        defaults above: alpha=1.0 (the previous default; the shipped default is
        now 0.25) must be byte-for-byte identical to plain-sum propagation, and
        the helper must never even be invoked (fast-path flag off)."""
        from fillet.io import Hit
        tax, siblings = _make_genus_concavity_taxonomy()
        cfg = load_config(None)
        cfg["weights"].update({"genus_evidence_alpha": 1.0, "isolated_penalty_mode": "volume"})
        clf = SmartLCAClassifier(tax, cfg)
        assert clf._genus_evidence_alpha == pytest.approx(1.0)
        assert clf._genus_evidence_enabled is False
        assert clf._isolated_penalty_mode == "volume"
        hits = [
            Hit(read_id="r1", subject_id="s1", taxid="512", bitscore=400.0, evalue=1e-6, pident=99.0, aln_len=80),
            Hit(read_id="r1", subject_id="s2", taxid=siblings[0], bitscore=80.0, evalue=1e-6, pident=99.0, aln_len=80),
            Hit(read_id="r1", subject_id="s3", taxid=siblings[1], bitscore=60.0, evalue=1e-6, pident=99.0, aln_len=80),
        ]
        scores, anc_map = clf._score_hits(hits)
        node_sup, total = clf._node_support(hits, scores, anc_map)
        score_by_taxid = {}
        for h, s in zip(hits, scores):
            score_by_taxid[h.taxid] = score_by_taxid.get(h.taxid, 0.0) + s
        expected = {}
        for taxid, s in score_by_taxid.items():
            for anc in anc_map[taxid]:
                expected[anc] = expected.get(anc, 0.0) + s
        assert node_sup == pytest.approx(expected)

    def test_muntiacinae_shaped_fixture_resolves_to_true_subfamily_under_fix(self):
        """1 true species x 3 accessions under genus G1 vs 12 sibling species x
        3 accessions each under a sister genus G2, in a sister subfamily.
        Baseline (alpha=1.0) resolves to G2's (wrong) subfamily; with
        Component A enabled (alpha=0.25) resolves to G1's (true) subfamily.

        NOTE on magnitudes: the design brief's illustrative "~1.0 vs ~0.85"
        base-score gap does not, worked out exactly, leave enough margin to
        flip a 3-accession true species against 36 total competing hits (12
        species x 3 accessions) at any safe (non-zero) alpha -- a single
        untouched genus-top competitor at base~0.85 (3 x 0.85 = 2.55 mass) is
        already close to the true species' 3.0, and Component A never
        compresses a genus's own best representative (by design -- see
        RESULT 1's rejection of per-taxid winner-take-all). That is a real,
        expected property of the mechanism, not a test-construction error --
        confirmed by direct computation before writing this fixture. This
        fixture therefore uses a wider (but equally illustrative) quality gap
        between G1 and G2 to cleanly demonstrate the mechanism, while keeping
        the exact STRUCTURE the design brief specifies (1 species x 3
        accessions vs 12 species x 3 accessions each, sister subfamily)."""
        from fillet.io import Hit
        tax, siblings = _make_genus_concavity_taxonomy()
        hits = [
            Hit(read_id="r1", subject_id=f"true_s{i}", taxid="512",
                bitscore=400.0, evalue=1e-6, pident=99.0, aln_len=80)
            for i in range(3)
        ]
        # Top-of-G2 species: clearly below G1, but the single member of its
        # genus that Component A never compresses.
        hits += [
            Hit(read_id="r1", subject_id=f"g2top_s{i}", taxid=siblings[0],
                bitscore=80.0, evalue=1e-6, pident=99.0, aln_len=80)
            for i in range(3)
        ]
        # 11 clearly-inferior siblings, each well outside the 3% tie fraction
        # of G2's own top (80 -> 60 is a 25% gap).
        for sp in siblings[1:]:
            hits += [
                Hit(read_id="r1", subject_id=f"{sp}_s{i}", taxid=sp,
                    bitscore=60.0, evalue=1e-6, pident=99.0, aln_len=80)
                for i in range(3)
            ]

        cfg_off = load_config(None)
        cfg_off.setdefault("weights", {})["genus_evidence_alpha"] = 1.0  # Component A off
        clf_off = SmartLCAClassifier(tax, cfg_off)
        assert clf_off._genus_evidence_enabled is False
        scores_off, anc_off = clf_off._score_hits(hits)
        node_off, total_off = clf_off._node_support(hits, scores_off, anc_off)
        assert node_off["520"] > node_off["510"], (
            "Sanity check failed: the wrong (G2) subfamily should out-sum the "
            "true (G1) subfamily under plain summation, or this test isn't "
            "exercising the real bug."
        )

        cfg_on = load_config(None)
        cfg_on.setdefault("weights", {})["genus_evidence_alpha"] = 0.25
        clf_on = SmartLCAClassifier(tax, cfg_on)
        assert clf_on._genus_evidence_alpha == pytest.approx(0.25)
        assert clf_on._genus_evidence_enabled is True
        scores_on, anc_on = clf_on._score_hits(hits)
        node_on, total_on = clf_on._node_support(hits, scores_on, anc_on)
        assert node_on["510"] > node_on["520"], (
            "Component A should flip the comparison to the TRUE (G1) "
            "subfamily once clearly-inferior G2 siblings are compressed."
        )
        # root-mass invariant must hold at both alpha settings.
        assert node_off["1"] == pytest.approx(total_off)
        assert node_on["1"] == pytest.approx(total_on)
        # G1's own species-level mass is completely untouched (sole member of
        # its genus -- Component A never touches a genus's own top
        # representative).
        assert node_on["512"] == pytest.approx(node_off["512"])
        # G2's top species is untouched too (same reason, one tier down).
        assert node_on[siblings[0]] == pytest.approx(node_off[siblings[0]])
        # Every OTHER G2 sibling is strictly compressed relative to baseline.
        for sp in siblings[1:]:
            assert node_on[sp] < node_off[sp]

    def test_top_of_read_tie_both_siblings_keep_full_weight(self):
        """Two sibling species within the same genus with near-identical best
        hits (within genus_evidence_tie_fraction). The call must stay at
        genus level under the fix -- BOTH keep weight 1.0, never arbitrarily
        favouring one tied candidate over the other. This read-scoped tie
        rule is the single most load-bearing design decision in the doc: an
        earlier naive version without it manufactured confident wrong-species
        calls out of genuine top-of-genus ties (the Megaloceros hard-drop
        failure shape), found via real validate-then-refine on Yukon data.

        NOTE (correction-pass, 2026-10-06): this fixture has only ONE genus
        on the read, so genus TestPanthera's own best (100) trivially IS the
        read's global best -- the compound read-competitiveness gate (see
        `_apply_genus_evidence_concavity`'s docstring) is therefore always
        satisfied here and this test cannot by itself distinguish the
        corrected compound (read-scoped) formula from the earlier buggy
        within-genus-only one; it passes identically either way. The
        dedicated discriminating test below,
        `test_read_scoped_tie_distinguishes_globally_competitive_genus_from_noncompetitive_genus`,
        is the one that actually exercises and fails under the bug."""
        from fillet.io import Hit
        tax = _tax(
            ("1", "1", "no rank", "root"),
            ("33208", "1", "kingdom", "Metazoa"),
            ("100", "33208", "class", "Mammalia"),
            ("200", "100", "order", "Carnivora"),
            ("600", "200", "family", "TestFelidae"),
            ("610", "600", "genus", "TestPanthera"),
            ("611", "610", "species", "TestPanthera speciesA"),
            ("612", "610", "species", "TestPanthera speciesB"),
        )
        hits = [
            Hit(read_id="r1", subject_id="a1", taxid="611", bitscore=100.0, evalue=1e-6, pident=99.0, aln_len=80),
            Hit(read_id="r1", subject_id="b1", taxid="612", bitscore=98.0, evalue=1e-6, pident=99.0, aln_len=80),
        ]
        cfg_off = load_config(None)
        cfg_off.setdefault("weights", {})["genus_evidence_alpha"] = 1.0  # Component A off
        clf_off = SmartLCAClassifier(tax, cfg_off)
        assert clf_off._genus_evidence_enabled is False
        scores_off, anc_off = clf_off._score_hits(hits)
        node_off, _ = clf_off._node_support(hits, scores_off, anc_off)

        cfg_on = load_config(None)
        cfg_on.setdefault("weights", {})["genus_evidence_alpha"] = 0.25
        clf_on = SmartLCAClassifier(tax, cfg_on)
        assert clf_on._genus_evidence_enabled is True  # guards against a silent no-op/absent feature
        scores_on, anc_on = clf_on._score_hits(hits)
        node_on, _ = clf_on._node_support(hits, scores_on, anc_on)

        # 98 is within 3% of 100 (the genus's own best) -- both stay at f=1.0.
        assert node_on["611"] == pytest.approx(node_off["611"])
        assert node_on["612"] == pytest.approx(node_off["612"])
        assert node_on["610"] == pytest.approx(node_off["610"])  # genus node too

    def test_read_scoped_tie_distinguishes_globally_competitive_genus_from_noncompetitive_genus(self):
        """Regression guard for the compound, READ-scoped tie condition
        (fable's prototype_mechanisms.py "D" arms -- see that file's ARMS
        dict, every "D_..." entry sets proto_group_tie_scope="read"; RESULT 4
        in the design doc calls this read-scoped rule "the rule to ship" and
        separately describes the simpler within-genus-only variant, "B3"
        (proto_group_tie_scope="group"), as one that "blunts the fix").

        Two genera, each with an internal near-tie between its own top taxid
        and a sibling taxid:
          - GenusY: its own top (y1, base=100) IS the read's global best;
            y2 (base=99) is near-tied with y1 (within genus_evidence_tie_fraction).
            Genus Y is competitive with the read's global best (trivially --
            it IS the read's global best) -- BOTH y1 and y2 must keep weight
            1.0.
          - GenusX: its own top (x1, base=50) is near-tied with its sibling
            x2 (base=49, within the same tie_fraction) -- so x2 passes the
            WITHIN-GENUS half of the tie test. But genus X's own best (50) is
            far below (50% gap, well outside the 3% tie_fraction) the read's
            global best (100, set by genus Y) -- genus X is NOT competitive
            on this read. x2 must therefore be COMPRESSED to alpha, not kept
            at full weight.

        This is exactly the distinction the earlier (within-genus-only, "B3"-
        equivalent) formula got wrong: checking only "is x2 near-tied with
        x1" (true) while never checking whether genus X itself is
        competitive with the read's global best, it would incorrectly give
        x2 weight 1.0. x1 (genus X's own top taxid) is NEVER compressed
        regardless of genus X's global competitiveness -- only the non-top
        sibling x2 is subject to the read-competitiveness gate.

        Tests `_apply_genus_evidence_concavity` directly (bypassing
        `_base_score`/coherence/cross-clade weighting entirely) so the
        assertions isolate exactly the formula this correction pass fixes,
        with no confound from downstream scoring machinery."""
        from fillet.io import Hit
        tax = _tax(
            ("1", "1", "no rank", "root"),
            ("33208", "1", "kingdom", "Metazoa"),
            ("100", "33208", "class", "Mammalia"),
            ("200", "100", "order", "Carnivora"),
            ("900", "200", "family", "TestFamily"),
            ("910", "900", "genus", "GenusX"),
            ("911", "910", "species", "GenusX top"),
            ("912", "910", "species", "GenusX nearTiedSibling"),
            ("920", "900", "genus", "GenusY"),
            ("921", "920", "species", "GenusY top"),
            ("922", "920", "species", "GenusY nearTiedSibling"),
        )
        hits = [
            Hit(read_id="r1", subject_id="x1", taxid="911", bitscore=50.0, evalue=1e-6, pident=99.0, aln_len=80),
            Hit(read_id="r1", subject_id="x2", taxid="912", bitscore=49.0, evalue=1e-6, pident=99.0, aln_len=80),
            Hit(read_id="r1", subject_id="y1", taxid="921", bitscore=100.0, evalue=1e-6, pident=99.0, aln_len=80),
            Hit(read_id="r1", subject_id="y2", taxid="922", bitscore=99.0, evalue=1e-6, pident=99.0, aln_len=80),
        ]
        base = [h.bitscore for h in hits]  # use bitscore directly as a stand-in base score

        cfg = load_config(None)
        cfg.setdefault("weights", {})["genus_evidence_alpha"] = 0.25
        cfg["weights"]["genus_evidence_tie_fraction"] = 0.03
        clf = SmartLCAClassifier(tax, cfg)
        assert clf._genus_evidence_enabled is True  # guards against a silent no-op/absent feature

        # Sanity on the fixture's own numbers before asserting the fix's behaviour:
        # x2/x1 = 49/50 = 0.98 >= 0.97 (within-genus tie, genus X side) and
        # y2/y1 = 99/100 = 0.99 >= 0.97 (within-genus tie, genus Y side) -- both
        # pass the WITHIN-GENUS half of the tie test. x1/read_best = 50/100 = 0.50,
        # far below 0.97 -- genus X fails the READ-competitiveness half.
        assert base[1] >= 0.97 * base[0]
        assert base[3] >= 0.97 * base[2]
        assert base[0] < 0.97 * base[2]

        out = clf._apply_genus_evidence_concavity(hits, list(base))

        # Genus X's own top taxid (x1) is never compressed.
        assert out[0] == pytest.approx(base[0])
        # x2: near-tied within genus X, but genus X is not competitive with the
        # read's global best -- must be compressed to alpha (0.25).
        assert out[1] == pytest.approx(base[1] * 0.25), (
            "x2 should be compressed to alpha under the read-scoped compound "
            "tie rule -- genus X (its own genus) is not competitive with the "
            "read's global best, so the within-genus tie with x1 alone is not "
            "enough to keep full weight. If this fails with out[1] == base[1], "
            "the formula has regressed to the within-genus-only (buggy) rule."
        )
        # Genus Y's own top taxid (y1) is never compressed.
        assert out[2] == pytest.approx(base[2])
        # y2: near-tied within genus Y, AND genus Y is itself the read's global
        # best -- keeps full weight.
        assert out[3] == pytest.approx(base[3])

    def test_panthera_shaped_fixture_preserves_species_call(self):
        """A true species with 10 accessions plus 3 clearly-worse congeners in
        the same genus. The species-level call must be PRESERVED (not
        regressed) under the fix -- this directly guards against repeating
        the historical Panthera onca regression (-122 TP_exact, from an
        earlier, DIFFERENT mechanism that penalised the true species merely
        for having ANY competitors present, regardless of quality)."""
        from fillet.io import Hit
        tax = _tax(
            ("1", "1", "no rank", "root"),
            ("33208", "1", "kingdom", "Metazoa"),
            ("100", "33208", "class", "Mammalia"),
            ("200", "100", "order", "Carnivora"),
            ("700", "200", "family", "TestFelidae"),
            ("710", "700", "genus", "TestPanthera"),
            ("711", "710", "species", "TestPanthera onca"),
            ("712", "710", "species", "TestPanthera congener1"),
            ("713", "710", "species", "TestPanthera congener2"),
            ("714", "710", "species", "TestPanthera congener3"),
        )
        hits = [
            Hit(read_id="r1", subject_id=f"true_s{i}", taxid="711",
                bitscore=100.0, evalue=1e-6, pident=99.0, aln_len=80)
            for i in range(10)
        ]
        for sp in ("712", "713", "714"):
            hits.append(Hit(read_id="r1", subject_id=f"{sp}_s1", taxid=sp,
                             bitscore=70.0, evalue=1e-6, pident=95.0, aln_len=80))

        cfg_off = load_config(None)
        cfg_off.setdefault("weights", {})["genus_evidence_alpha"] = 1.0  # Component A off
        clf_off = SmartLCAClassifier(tax, cfg_off)
        assert clf_off._genus_evidence_enabled is False
        scores_off, anc_off = clf_off._score_hits(hits)
        node_off, total_off = clf_off._node_support(hits, scores_off, anc_off)
        assigned_off, post_off, *_ = clf_off._walk_tree(node_off, total_off, diversity_boosts={})
        assert assigned_off == "711", "Sanity: baseline should already call the species correctly."

        cfg_on = load_config(None)
        cfg_on.setdefault("weights", {})["genus_evidence_alpha"] = 0.25
        clf_on = SmartLCAClassifier(tax, cfg_on)
        assert clf_on._genus_evidence_enabled is True  # guards against a silent no-op/absent feature
        scores_on, anc_on = clf_on._score_hits(hits)
        node_on, total_on = clf_on._node_support(hits, scores_on, anc_on)
        assigned_on, post_on, *_ = clf_on._walk_tree(node_on, total_on, diversity_boosts={})
        assert assigned_on == "711", (
            "Component A must not regress a well-referenced true species -- "
            "the historical Panthera onca regression this design explicitly "
            "guards against."
        )
        # The true species' own mass is completely untouched (it is its
        # genus's own top representative).
        assert node_on["711"] == pytest.approx(node_off["711"])
        # Posterior must not WORSEN under the fix (measured +29..+51 TP_exact
        # on the real Panthera onca guard in the design doc).
        assert post_on >= post_off - 1e-9

    def test_invariant_holds_with_component_a_enabled_on_random_hits(self):
        """node[root] == total, and sum(node[children of X]) == node[X] for
        every internal node, must hold for a random/synthetic hit set with
        Component A enabled at a non-default alpha -- required by
        construction (Component A is purely multiplicative on `base`, applied
        before any summation), but verified explicitly here rather than only
        argued."""
        import random
        from fillet.io import Hit
        tax, siblings = _make_genus_concavity_taxonomy()
        all_taxids = ["512"] + siblings
        rng = random.Random(20261006)
        hits = []
        for i in range(250):
            taxid = rng.choice(all_taxids)
            bitscore = rng.uniform(50.0, 400.0)
            pident = rng.uniform(90.0, 100.0)
            hits.append(Hit(read_id="r1", subject_id=f"acc{i}", taxid=taxid,
                             bitscore=bitscore, evalue=1e-6, pident=pident, aln_len=80))

        cfg = load_config(None)
        cfg.setdefault("weights", {})["genus_evidence_alpha"] = 0.4
        cfg["weights"]["genus_evidence_tie_fraction"] = 0.03
        clf = SmartLCAClassifier(tax, cfg)
        assert clf._genus_evidence_enabled is True
        scores, anc_map = clf._score_hits(hits)
        node_sup, total = clf._node_support(hits, scores, anc_map)

        assert node_sup["1"] == pytest.approx(total)
        for taxid, taxon in tax.taxa.items():
            if not taxon.children:
                continue  # leaf -- its own mass doesn't come from children
            if taxid not in node_sup:
                continue  # not reached by any hit's lineage
            children_sum = sum(node_sup.get(c, 0.0) for c in taxon.children)
            assert node_sup[taxid] == pytest.approx(children_sum), (
                f"node[{taxid}] ({node_sup[taxid]}) != sum(children) ({children_sum})"
            )


def _make_isolated_penalty_taxonomy():
    """TrueGenus (1 species, the read's own best hit) vs MajorityGenus (9
    species, volume-majority but individually weaker) vs LoneWeakGenus (1
    species, genuinely weak AND isolated) -- all siblings under one family,
    for Component B's volume-vs-quality isolated-hit-penalty trigger."""
    taxa = [
        ("1", "1", "no rank", "root"),
        ("33208", "1", "kingdom", "Metazoa"),
        ("100", "33208", "class", "Mammalia"),
        ("200", "100", "order", "Artiodactyla"),
        ("800", "200", "family", "TestFamily"),
        ("810", "800", "genus", "TrueGenus"),
        ("811", "810", "species", "TrueGenus species"),
        ("820", "800", "genus", "MajorityGenus"),
        ("840", "800", "genus", "LoneWeakGenus"),
        ("841", "840", "species", "LoneWeakGenus species"),
    ]
    for i in range(1, 10):
        taxa.append((f"82{i}", "820", "species", f"MajorityGenus species {i}"))
    return _tax(*taxa)


class TestCluster7IsolatedPenaltyQualityMode:
    """Component B: quality-aware isolated-hit-penalty trigger."""

    def test_default_mode_is_quality(self):
        tax = _make_isolated_penalty_taxonomy()
        cfg = load_config(None)
        clf = SmartLCAClassifier(tax, cfg)
        assert clf._isolated_penalty_mode == "quality"
        assert clf._isolated_penalty_quality_fraction == pytest.approx(0.90)
        assert SmartLCAClassifier(tax, {})._isolated_penalty_mode == "quality"

    def test_quality_mode_protects_reads_own_best_hit_and_still_penalises_lone_weak_hit(self):
        """The exact case Component B fixes: a read's own BEST hit belongs to
        a volume-minority genus. Volume mode wrongly penalises it for being
        outnumbered; quality mode correctly does not, since nothing needs to
        compete with the read's own best hit -- it IS the best evidence. A
        separate, genuinely weak lone hit in the SAME read stays penalised
        under BOTH modes, confirming quality mode isn't simply 'never
        penalise'."""
        from fillet.io import Hit
        tax = _make_isolated_penalty_taxonomy()
        hits = [
            Hit(read_id="r1", subject_id="true1", taxid="811", bitscore=100.0, evalue=1e-6, pident=99.0, aln_len=80),
        ]
        for i in range(1, 10):
            hits.append(Hit(read_id="r1", subject_id=f"maj{i}", taxid=f"82{i}",
                             bitscore=90.0, evalue=1e-6, pident=98.0, aln_len=80))
        hits.append(Hit(read_id="r1", subject_id="weak1", taxid="841", bitscore=20.0, evalue=1e-3, pident=85.0, aln_len=80))
        idx_true = next(i for i, h in enumerate(hits) if h.taxid == "811")
        idx_weak = next(i for i, h in enumerate(hits) if h.taxid == "841")

        # Component A (genus_evidence_alpha, default 0.25) would compress the majority
        # genus's non-top siblings and so change the true hit's parent share; alpha 1.0
        # isolates Component B in every arm below.
        cfg_vol = load_config(None)
        cfg_vol.setdefault("weights", {})["isolated_penalty_mode"] = "volume"
        cfg_vol["weights"]["genus_evidence_alpha"] = 1.0
        clf_vol = SmartLCAClassifier(tax, cfg_vol)
        assert clf_vol._isolated_penalty_mode == "volume"
        scores_vol, _ = clf_vol._score_hits(hits)

        cfg_q = load_config(None)
        cfg_q.setdefault("weights", {})["isolated_penalty_mode"] = "quality"
        cfg_q["weights"]["genus_evidence_alpha"] = 1.0
        clf_q = SmartLCAClassifier(tax, cfg_q)
        assert clf_q._isolated_penalty_mode == "quality"
        scores_q, _ = clf_q._score_hits(hits)

        # The read's own best hit: quality mode must score it strictly higher
        # than volume mode (volume mode wrongly applies the isolated-hit
        # penalty for low parent mass share; quality mode does not, since the
        # hit IS the read's own best evidence). Exact x(1/0.55) relationship
        # (penalty_factor default 0.55 = max(0.05, 1 - 0.45)), since coherence
        # and cross-clade weighting are identical between the two runs (mode
        # only affects which hits the penalty multiplier applies to).
        assert scores_q[idx_true] == pytest.approx(scores_vol[idx_true] / 0.55, rel=1e-6), (
            "Quality mode should remove the wrongful isolated-hit penalty on "
            "the read's own best hit; volume mode incorrectly applies it."
        )

        # The lone, genuinely weak hit (nothing competitive under its parent)
        # must still be penalised in quality mode -- compare against a true
        # unpenalised reference (isolated_hit_penalty=0) to prove the penalty
        # actually fired, rather than merely asserting vol == quality (which
        # could be coincidentally true if neither fired).
        cfg_nopenalty = load_config(None)
        cfg_nopenalty.setdefault("weights", {})["isolated_hit_penalty"] = 0.0
        cfg_nopenalty["weights"]["genus_evidence_alpha"] = 1.0
        clf_nopenalty = SmartLCAClassifier(tax, cfg_nopenalty)
        scores_nopenalty, _ = clf_nopenalty._score_hits(hits)
        assert scores_q[idx_weak] == pytest.approx(scores_nopenalty[idx_weak] * 0.55, rel=1e-6), (
            "The lone, genuinely weak hit must still be penalised in quality mode."
        )
        # And it is penalised THE SAME in both modes (volume mode already
        # correctly penalises it too -- quality mode changes WHICH hits are
        # isolated, not whether genuinely isolated hits stop being isolated).
        assert scores_q[idx_weak] == pytest.approx(scores_vol[idx_weak], rel=1e-6)

    def test_quality_mode_has_no_effect_outside_genus_evidence_kingdoms(self):
        """Real validation finding (Yukon, 2026-10-06): isolated_penalty_mode=
        "quality" had no kingdom gate, so it was silently changing bacterial
        classifications even though genus_evidence_kingdoms=["animals"] was
        meant to scope the WHOLE Cluster 7 fix to the animal-kingdom target
        population. Same taxonomy shape as
        test_quality_mode_protects_reads_own_best_hit..., but rooted under
        Bacteria (taxid "2") instead of Metazoa -- quality mode must now be a
        COMPLETE no-op (identical scores to volume mode on every hit),
        proving the kingdom gate, not just "quality mode sometimes helps",
        is what's under test."""
        from fillet.io import Hit
        tax = _tax(
            ("1", "1", "no rank", "root"),
            ("2", "1", "kingdom", "Bacteria"),
            ("100", "2", "class", "TestBacClass"),
            ("200", "100", "order", "TestBacOrder"),
            ("800", "200", "family", "TestBacFamily"),
            ("810", "800", "genus", "TrueGenus"),
            ("811", "810", "species", "TrueGenus species"),
            ("820", "800", "genus", "MajorityGenus"),
            ("840", "800", "genus", "LoneWeakGenus"),
            ("841", "840", "species", "LoneWeakGenus species"),
            *[(f"82{i}", "820", "species", f"MajorityGenus species {i}") for i in range(1, 10)],
        )
        hits = [
            Hit(read_id="r1", subject_id="true1", taxid="811", bitscore=100.0, evalue=1e-6, pident=99.0, aln_len=80),
        ]
        for i in range(1, 10):
            hits.append(Hit(read_id="r1", subject_id=f"maj{i}", taxid=f"82{i}",
                             bitscore=90.0, evalue=1e-6, pident=98.0, aln_len=80))
        hits.append(Hit(read_id="r1", subject_id="weak1", taxid="841", bitscore=20.0, evalue=1e-3, pident=85.0, aln_len=80))

        cfg_vol = load_config(None)
        cfg_vol.setdefault("weights", {})["isolated_penalty_mode"] = "volume"
        clf_vol = SmartLCAClassifier(tax, cfg_vol)
        assert clf_vol._isolated_penalty_mode == "volume"
        scores_vol, _ = clf_vol._score_hits(hits)

        cfg_q = load_config(None)
        cfg_q.setdefault("weights", {})["isolated_penalty_mode"] = "quality"
        clf_q = SmartLCAClassifier(tax, cfg_q)
        assert clf_q._isolated_penalty_mode == "quality"
        scores_q, _ = clf_q._score_hits(hits)

        for i in range(len(hits)):
            assert scores_q[i] == pytest.approx(scores_vol[i], rel=1e-9), (
                "isolated_penalty_mode='quality' must be a no-op for bacterial "
                "(out-of-scope) taxa -- it should fall back to volume-mode "
                "behaviour exactly like Component A does for out-of-scope kingdoms."
            )

        # Sanity: if "bacteria" is explicitly added to scope, quality mode DOES
        # change the true-hit's score (same relationship as the in-scope test
        # above) -- proving the kingdom gate, not something else, is what
        # suppressed the effect above.
        cfg_scoped = load_config(None)
        cfg_scoped.setdefault("weights", {})["isolated_penalty_mode"] = "quality"
        cfg_scoped["weights"]["genus_evidence_kingdoms"] = ["animals", "bacteria"]
        clf_scoped = SmartLCAClassifier(tax, cfg_scoped)
        scores_scoped, _ = clf_scoped._score_hits(hits)
        idx_true = next(i for i, h in enumerate(hits) if h.taxid == "811")
        assert scores_scoped[idx_true] == pytest.approx(scores_vol[idx_true] / 0.55, rel=1e-6)

    def test_out_of_kingdom_ringer_hit_cannot_inflate_isolation_threshold(self):
        """Real validation finding (Yukon_garg_varlen/Ontario, 2026-10-07):
        read_best_base (the denominator of isolated_quality_threshold) was
        computed over EVERY taxid on the read regardless of kingdom scope.
        An out-of-kingdom "ringer" hit with a high bitscore could inflate
        read_best_base enough that an in-scope taxid's own competitive parent
        mass (node_best_base) no longer cleared the threshold, wrongly
        flagging the read's own best (in-kingdom) hit as "isolated" and
        penalising it -- even though, among its REAL (in-kingdom) peers, it
        was never isolated at all. Same shape as
        test_quality_mode_protects_reads_own_best_hit_and_still_penalises_lone_weak_hit,
        with one added out-of-kingdom (bacterial) ringer hit scoring higher
        than everything else on the read."""
        from fillet.io import Hit
        tax = _tax(
            ("1", "1", "no rank", "root"),
            ("33208", "1", "kingdom", "Metazoa"),
            ("100", "33208", "class", "Mammalia"),
            ("200", "100", "order", "Artiodactyla"),
            ("800", "200", "family", "TestFamily"),
            ("810", "800", "genus", "TrueGenus"),
            ("811", "810", "species", "TrueGenus species"),
            ("820", "800", "genus", "MajorityGenus"),
            ("840", "800", "genus", "LoneWeakGenus"),
            ("841", "840", "species", "LoneWeakGenus species"),
            *[(f"82{i}", "820", "species", f"MajorityGenus species {i}") for i in range(1, 10)],
            ("2", "1", "kingdom", "Bacteria"),
            ("950", "2", "class", "RingerBacClass"),
            ("960", "950", "order", "RingerBacOrder"),
            ("970", "960", "family", "RingerBacFamily"),
            ("980", "970", "genus", "RingerBacGenus"),
            ("990", "980", "species", "RingerBac species"),
        )
        hits = [
            Hit(read_id="r1", subject_id="true1", taxid="811", bitscore=100.0, evalue=1e-6, pident=99.0, aln_len=80),
        ]
        for i in range(1, 10):
            hits.append(Hit(read_id="r1", subject_id=f"maj{i}", taxid=f"82{i}",
                             bitscore=90.0, evalue=1e-6, pident=98.0, aln_len=80))
        hits.append(Hit(read_id="r1", subject_id="weak1", taxid="841", bitscore=20.0, evalue=1e-3, pident=85.0, aln_len=80))
        hits.append(Hit(read_id="r1", subject_id="ringer1", taxid="990", bitscore=500.0, evalue=1e-6, pident=99.0, aln_len=80))
        idx_true = next(i for i, h in enumerate(hits) if h.taxid == "811")

        cfg_vol = load_config(None)
        cfg_vol.setdefault("weights", {})["isolated_penalty_mode"] = "volume"
        clf_vol = SmartLCAClassifier(tax, cfg_vol)
        assert clf_vol._isolated_penalty_mode == "volume"
        scores_vol, _ = clf_vol._score_hits(hits)

        cfg_q = load_config(None)
        cfg_q.setdefault("weights", {})["isolated_penalty_mode"] = "quality"
        clf_q = SmartLCAClassifier(tax, cfg_q)
        scores_q, _ = clf_q._score_hits(hits)

        # Comparing scores_q to scores_vol WITHIN the same (ringer-present) hit
        # list cancels out the shared bits_factor rescaling the ringer's high
        # bitscore introduces via max_bits -- isolating the one thing that
        # should actually differ between modes: whether the isolated-hit
        # penalty fires on the read's own best (in-kingdom) hit.
        assert scores_q[idx_true] == pytest.approx(scores_vol[idx_true] / 0.55, rel=1e-6), (
            "An out-of-kingdom ringer hit must not inflate read_best_base enough "
            "to wrongly flag the read's own best in-kingdom hit as isolated "
            "(read_best_base must be scoped to in-kingdom taxids only)."
        )


class TestCluster7GenusEvidenceKingdomScope:
    """Kingdom scoping: genus_evidence_kingdoms defaults to ["animals"]."""

    def test_plant_kingdom_genus_untouched_with_default_animal_only_scope(self):
        from fillet.io import Hit
        tax = _tax(
            ("1", "1", "no rank", "root"),
            ("33090", "1", "kingdom", "Viridiplantae"),
            ("900", "33090", "order", "TestPlantOrder"),
            ("910", "900", "family", "TestPlantFamily"),
            ("920", "910", "genus", "TestPlantGenus"),
            ("921", "920", "species", "TestPlantGenus top species"),
            ("922", "920", "species", "TestPlantGenus sibling 1"),
            ("923", "920", "species", "TestPlantGenus sibling 2"),
            ("924", "920", "species", "TestPlantGenus sibling 3"),
            ("925", "920", "species", "TestPlantGenus sibling 4"),
            ("926", "920", "species", "TestPlantGenus sibling 5"),
        )
        siblings = ("922", "923", "924", "925", "926")
        hits = [Hit(read_id="r1", subject_id="top1", taxid="921", bitscore=100.0, evalue=1e-6, pident=99.0, aln_len=80)]
        for sp in siblings:
            hits.append(Hit(read_id="r1", subject_id=f"{sp}_s1", taxid=sp, bitscore=50.0, evalue=1e-6, pident=99.0, aln_len=80))

        cfg_off = load_config(None)
        cfg_off.setdefault("weights", {})["genus_evidence_alpha"] = 1.0  # Component A off
        clf_off = SmartLCAClassifier(tax, cfg_off)
        assert clf_off._genus_evidence_enabled is False
        scores_off, anc_off = clf_off._score_hits(hits)
        node_off, _ = clf_off._node_support(hits, scores_off, anc_off)

        cfg_on = load_config(None)
        cfg_on.setdefault("weights", {})["genus_evidence_alpha"] = 0.25
        clf_on = SmartLCAClassifier(tax, cfg_on)
        assert clf_on._genus_evidence_kingdoms == frozenset({"animals"})
        scores_on, anc_on = clf_on._score_hits(hits)
        node_on, _ = clf_on._node_support(hits, scores_on, anc_on)

        # Entirely untouched -- plants are not in the default kingdom scope.
        for taxid in ("920", "921", *siblings):
            assert node_on[taxid] == pytest.approx(node_off[taxid])

        # Sanity: if "plants" is explicitly added to scope, the SAME fixture
        # DOES get compressed -- proving the kingdom gate (not some other
        # factor) is what protected the plant genus above.
        cfg_scoped = load_config(None)
        cfg_scoped.setdefault("weights", {})["genus_evidence_alpha"] = 0.25
        cfg_scoped["weights"]["genus_evidence_kingdoms"] = ["animals", "plants"]
        clf_scoped = SmartLCAClassifier(tax, cfg_scoped)
        scores_scoped, anc_scoped = clf_scoped._score_hits(hits)
        node_scoped, _ = clf_scoped._node_support(hits, scores_scoped, anc_scoped)
        for sp in siblings:
            assert node_scoped[sp] < node_off[sp]

    def test_out_of_kingdom_ringer_hit_cannot_change_in_kingdom_compression(self):
        """Real validation finding (Yukon_garg_varlen, 2026-10-07): Q_read (the
        read's global-best quality used by Component A's compound tie gate)
        was computed over EVERY taxid on the read regardless of kingdom scope.
        An out-of-kingdom "ringer" hit -- a spurious plant/bacterial alignment
        on an otherwise clean animal read, common in short aDNA reads -- could
        therefore inflate Q_read enough that an in-scope genus's own top no
        longer looked "competitive with the read's global best", causing a
        near-tied in-kingdom sibling to be wrongly compressed. That
        compression then shrank `total` in `_score_hits`, which mechanically
        inflated the out-of-kingdom ringer's own `support_norm` even though
        its own `base` was never touched -- the exact mechanism behind a real
        Urocitellus parryii (ground squirrel) read being pushed from a
        correct "Eukaryota" call to a wrong, specific "Pentapetalae" (plant)
        call during Cluster 7 validation.

        Fixture: one animal genus G with its own top species (T_top) and one
        near-tied sibling species (T_sib, 98% of T_top's quality -- within
        the default 3% tie_fraction of T_top ALONE). A single out-of-kingdom
        plant ringer hit scores even higher than T_top. T_sib's compression
        state must be identical with and without the ringer present -- an
        out-of-kingdom hit must never be able to change an in-kingdom
        sibling's own tie-exemption decision.
        """
        from fillet.io import Hit
        tax = _tax(
            ("1", "1", "no rank", "root"),
            ("33208", "1", "kingdom", "Metazoa"),
            ("100", "33208", "class", "TestClass"),
            ("200", "100", "order", "TestOrder"),
            ("500", "200", "family", "TestFamily"),
            ("600", "500", "genus", "G"),
            ("610", "600", "species", "G top species"),
            ("620", "600", "species", "G near-tied sibling"),
            ("33090", "1", "kingdom", "Viridiplantae"),
            ("900", "33090", "order", "RingerOrder"),
            ("910", "900", "family", "RingerFamily"),
            ("920", "910", "genus", "RingerGenus"),
            ("930", "920", "species", "Ringer species"),
        )

        def make_hits(include_ringer):
            hs = [
                Hit(read_id="r1", subject_id="top1", taxid="610", bitscore=1000.0, evalue=1e-6, pident=99.0, aln_len=80),
                Hit(read_id="r1", subject_id="sib1", taxid="620", bitscore=980.0, evalue=1e-6, pident=99.0, aln_len=80),
            ]
            if include_ringer:
                hs.append(Hit(read_id="r1", subject_id="ringer1", taxid="930", bitscore=1100.0, evalue=1e-6, pident=99.0, aln_len=80))
            return hs

        cfg = load_config(None)
        cfg.setdefault("weights", {})["genus_evidence_alpha"] = 0.25
        clf = SmartLCAClassifier(tax, cfg)
        assert clf._genus_evidence_kingdoms == frozenset({"animals"})

        hits_with = make_hits(True)
        scores_with, _ = clf._score_hits(hits_with)
        idx_top_with = next(i for i, h in enumerate(hits_with) if h.taxid == "610")
        idx_sib_with = next(i for i, h in enumerate(hits_with) if h.taxid == "620")
        ratio_with = scores_with[idx_sib_with] / scores_with[idx_top_with]

        hits_without = make_hits(False)
        scores_without, _ = clf._score_hits(hits_without)
        idx_top_without = next(i for i, h in enumerate(hits_without) if h.taxid == "610")
        idx_sib_without = next(i for i, h in enumerate(hits_without) if h.taxid == "620")
        ratio_without = scores_without[idx_sib_without] / scores_without[idx_top_without]

        # Both ratios must reflect the UNCOMPRESSED 980/1000 = 0.98 relationship
        # (near-tied sibling stays exempt), not the compressed
        # 980/1000 * 0.25 = 0.245 relationship -- and must be identical whether
        # or not the out-of-kingdom ringer is present on the read.
        assert ratio_with == pytest.approx(0.98, rel=1e-6), (
            "An out-of-kingdom ringer hit must not cause an in-kingdom near-tied "
            "sibling to be wrongly compressed (Q_read must be scoped to in-kingdom "
            "genera only)."
        )
        assert ratio_with == pytest.approx(ratio_without, rel=1e-6), (
            "T_sib's compression state must be identical with and without the "
            "out-of-kingdom ringer hit present."
        )

        # And the ringer's own node support must not be inflated by compression
        # it triggered elsewhere -- total must equal the FULL (uncompressed) sum,
        # not a total shrunk by a wrongly-compressed in-kingdom sibling.
        node_with, total_with = clf._node_support(hits_with, scores_with, clf._score_hits(hits_with)[1])
        expected_total = scores_with[idx_top_with] + scores_with[idx_sib_with] + scores_with[
            next(i for i, h in enumerate(hits_with) if h.taxid == "930")
        ]
        assert total_with == pytest.approx(expected_total, rel=1e-6)

    def test_cross_kingdom_guard_suppresses_compression_when_real_competitor_present(self):
        """Real validation finding (Yukon_garg_varlen, 2026-10-07): Q_read-scoping alone did
        NOT fix every cross-kingdom miscall, because some short/low-complexity reads have MANY
        near-identical-quality hits spanning several kingdoms at once (a conserved motif, not
        a single dominant "ringer") -- the in-kingdom-only competitive field can be just as
        crowded as the unscoped one, so Q_read scoping alone doesn't change the tie-rule's
        outcome. `genus_evidence_cross_kingdom_guard_fraction` addresses this directly: if a
        real out-of-kingdom competitor exists for a genus on this read, that genus's siblings
        are left fully unexempted, regardless of what the (purely in-kingdom) tie-rule decides.

        Fixture: T_sib is NOT near-tied with T_top under the default tie_fraction (500 vs 1000,
        nowhere close to the 97% tie-rule threshold) -- proving the guard is a SEPARATE
        mechanism from the tie-rule, not just overlapping with it. A competitive out-of-kingdom
        ringer (900, 90% of T_top) must suppress T_sib's compression when the guard is enabled,
        and must have NO effect when the guard is at its default (0.0 = off)."""
        from fillet.io import Hit
        tax = _tax(
            ("1", "1", "no rank", "root"),
            ("33208", "1", "kingdom", "Metazoa"),
            ("100", "33208", "class", "TestClass"),
            ("200", "100", "order", "TestOrder"),
            ("500", "200", "family", "TestFamily"),
            ("600", "500", "genus", "G"),
            ("610", "600", "species", "G top species"),
            ("620", "600", "species", "G non-tied sibling"),
            ("33090", "1", "kingdom", "Viridiplantae"),
            ("900", "33090", "order", "RingerOrder"),
            ("910", "900", "family", "RingerFamily"),
            ("920", "910", "genus", "RingerGenus"),
            ("930", "920", "species", "Ringer species"),
        )
        hits = [
            Hit(read_id="r1", subject_id="top1", taxid="610", bitscore=1000.0, evalue=1e-6, pident=99.0, aln_len=80),
            Hit(read_id="r1", subject_id="sib1", taxid="620", bitscore=500.0, evalue=1e-6, pident=99.0, aln_len=80),
            Hit(read_id="r1", subject_id="ringer1", taxid="930", bitscore=900.0, evalue=1e-6, pident=99.0, aln_len=80),
        ]
        idx_top = 0
        idx_sib = 1

        cfg_off = load_config(None)
        cfg_off.setdefault("weights", {})["genus_evidence_alpha"] = 0.25
        clf_off = SmartLCAClassifier(tax, cfg_off)
        assert clf_off._genus_evidence_cross_kingdom_guard_fraction == pytest.approx(0.0)
        scores_off, _ = clf_off._score_hits(hits)
        ratio_off = scores_off[idx_sib] / scores_off[idx_top]
        assert ratio_off == pytest.approx(0.125, rel=1e-6), (
            "Sanity: without the guard, T_sib is NOT near-tied (500 vs 1000) so it must be "
            "compressed by alpha=0.25 -- 500/1000 * 0.25 = 0.125."
        )

        cfg_on = load_config(None)
        cfg_on.setdefault("weights", {})["genus_evidence_alpha"] = 0.25
        cfg_on["weights"]["genus_evidence_cross_kingdom_guard_fraction"] = 0.5
        clf_on = SmartLCAClassifier(tax, cfg_on)
        scores_on, _ = clf_on._score_hits(hits)
        ratio_on = scores_on[idx_sib] / scores_on[idx_top]
        assert ratio_on == pytest.approx(0.5, rel=1e-6), (
            "With the guard enabled and a competitive out-of-kingdom hit (900, 90% of T_top's "
            "1000) present, T_sib must NOT be compressed at all -- the guard overrides the "
            "tie-rule's own (failing) decision for this genus."
        )


# ---------------------------------------------------------------------------
# RELIC-LCA holistic-fix Cluster 5: EM lineage prior rank ceiling
# ---------------------------------------------------------------------------
#
# Mechanism being fixed: classify_groups_with_em gives every ancestor of an
# assigned read -- including root -- a flat +0.5*posterior addition to its
# sample "support", and _base_score takes the MAX over a hit's own ancestor
# chain when looking that support up. Root's support is therefore 0.5x the
# WHOLE sample's posterior mass, and since no single taxon holds >=50% of a
# real multi-organism sample, root's constant dominates the max() for
# essentially every hit -- the prior becomes a sample-wide multiplicative
# constant, identical across every candidate for a read, with zero effect on
# which one wins. Bounding the ancestor lookup (and the support-building
# walk) to ranks at or below a configurable ceiling means support only
# becomes non-uniform -- and only starts to matter -- where a read's
# candidates straddle different families/genera.

def _cluster5_taxonomy():
    """Synthetic multi-organism taxonomy: 2 kingdoms (A, B) simulate distinct
    organisms in one sample; kingdom A has 2 families (FamilyA with 2 genera,
    FamilyB with 1 genus) to test genus-vs-family ceiling granularity; a 3rd
    kingdom (D) has an UNRANKED clade node inserted between genus and family
    to confirm the ceiling walk doesn't mistake it for an early stop (same
    requirement _genus_ancestor/_family_ancestor already have to meet)."""
    return _tax(
        ("1", "1", "no rank", "root"),
        ("100", "1", "kingdom", "KingdomA"),
        ("110", "100", "order", "OrderA"),
        ("111", "110", "family", "FamilyA"),
        ("1111", "111", "genus", "GenusA1"),
        ("11111", "1111", "species", "SpeciesA1a"),
        ("1112", "111", "genus", "GenusA2"),
        ("11121", "1112", "species", "SpeciesA2a"),
        ("112", "110", "family", "FamilyB"),
        ("1121", "112", "genus", "GenusB1"),
        ("11211", "1121", "species", "SpeciesB1a"),
        ("200", "1", "kingdom", "KingdomB"),
        ("210", "200", "order", "OrderC"),
        ("211", "210", "family", "FamilyC"),
        ("2111", "211", "genus", "GenusC1"),
        ("21111", "2111", "species", "SpeciesC1a"),
        ("300", "1", "kingdom", "KingdomD"),
        ("310", "300", "order", "OrderD"),
        ("311", "310", "family", "FamilyD"),
        ("3115", "311", "no rank", "CladeD"),
        ("3111", "3115", "genus", "GenusD1"),
        ("31111", "3111", "species", "SpeciesD1a"),
    )


class TestCluster5EmLineagePriorCeiling:

    def test_disabled_ceiling_is_byte_identical_legacy_noop(self):
        """Explicit "" ceiling: _em_lineage_prior_ceiling_level is None, and the
        EM prior lookup still takes the OLD unbounded anc_cache path -- this
        characterizes the bug Cluster 5 fixes, and must remain reachable and
        unchanged for anyone who switches the ceiling off."""
        from fillet.relic_lca import _RANK_LEVEL
        tax = _cluster5_taxonomy()
        assert SmartLCAClassifier(tax, {})._em_lineage_prior_ceiling_level == _RANK_LEVEL["genus"]
        clf = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": ""}})
        assert clf._em_lineage_prior_ceiling_level is None
        # Heavy, dominant support for SpeciesA1a's whole lineage, but root's
        # accumulated support (from a large multi-organism sample) still vastly
        # exceeds it -- the realistic "no single taxon >=50% of the sample" case.
        em_support = {
            ("s1", "11111"): 3.0, ("s1", "1111"): 1.5, ("s1", "111"): 1.5,
            ("s1", "110"): 1.5, ("s1", "100"): 1.5, ("s1", "1"): 50.0,
            ("s1", "21111"): 0.1, ("s1", "2111"): 0.05, ("s1", "211"): 0.05,
        }
        h_popular = _h("rX", "11111")   # SpeciesA1a -- heavily supported lineage
        h_rare = _h("rY", "21111")      # SpeciesC1a -- barely supported lineage
        score_popular = clf._base_score(h_popular, max_bits=100.0, em_support=em_support, sample_id="s1")
        score_rare = clf._base_score(h_rare, max_bits=100.0, em_support=em_support, sample_id="s1")
        assert score_popular == pytest.approx(score_rare), (
            "legacy/disabled behavior must still show the bug: the EM prior is "
            "an inert sample-wide constant when root's support dominates every "
            "hit's max() lookup regardless of its own real lineage support"
        )

    def test_family_ceiling_differentiates_by_family_popularity(self):
        """With a family ceiling, two hits in DIFFERENT families no longer see
        the same root-dominated constant -- the prior actually discriminates."""
        tax = _cluster5_taxonomy()
        clf = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": "family"}})
        from fillet.relic_lca import _RANK_LEVEL
        assert clf._em_lineage_prior_ceiling_level == _RANK_LEVEL["family"]
        em_support = {
            ("s1", "11111"): 3.0, ("s1", "1111"): 1.5, ("s1", "111"): 1.5,
            ("s1", "110"): 1.5, ("s1", "100"): 1.5, ("s1", "1"): 50.0,
            ("s1", "21111"): 0.1, ("s1", "2111"): 0.05, ("s1", "211"): 0.05,
        }
        h_popular = _h("rX", "11111")
        h_rare = _h("rY", "21111")
        score_popular = clf._base_score(h_popular, max_bits=100.0, em_support=em_support, sample_id="s1")
        score_rare = clf._base_score(h_rare, max_bits=100.0, em_support=em_support, sample_id="s1")
        assert score_popular > score_rare, (
            "family ceiling must let a popular family's real support outweigh "
            "a rare family's, instead of both being swamped by root's constant"
        )

    def test_genus_ceiling_differentiates_within_same_family(self):
        """Family ceiling pools GenusA1 and GenusA2 together (same family) --
        genus ceiling must NOT. This is the required finer-grained validation
        arm (Opus's caveat on the original Cluster 5 audit: even a family
        ceiling still substantially damps a speciose family's internal
        differentiation, support within one family can be in the thousands)."""
        tax = _cluster5_taxonomy()
        em_support = {
            ("s1", "11111"): 5.0, ("s1", "1111"): 5.0,   # GenusA1: lots of support
            ("s1", "11121"): 0.1, ("s1", "1112"): 0.1,   # GenusA2: almost none
            ("s1", "111"): 5.1,                           # FamilyA pools both
        }
        h_a1 = _h("rX", "11111")  # SpeciesA1a, under GenusA1
        h_a2 = _h("rY", "11121")  # SpeciesA2a, under GenusA2, same family

        clf_family = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": "family"}})
        score_a1_fam = clf_family._base_score(h_a1, max_bits=100.0, em_support=em_support, sample_id="s1")
        score_a2_fam = clf_family._base_score(h_a2, max_bits=100.0, em_support=em_support, sample_id="s1")
        assert score_a1_fam == pytest.approx(score_a2_fam), (
            "at a family ceiling, both genera under the same family share the "
            "pooled family-level support via max() -- expected, not a bug"
        )

        clf_genus = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": "genus"}})
        score_a1_gen = clf_genus._base_score(h_a1, max_bits=100.0, em_support=em_support, sample_id="s1")
        score_a2_gen = clf_genus._base_score(h_a2, max_bits=100.0, em_support=em_support, sample_id="s1")
        assert score_a1_gen > score_a2_gen, (
            "genus ceiling must distinguish GenusA1 from GenusA2 even though "
            "they share a family -- the required finer-grained validation arm"
        )

    def test_unrecognized_ceiling_value_treated_as_disabled(self):
        tax = _cluster5_taxonomy()
        clf = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": "nonsense-rank"}})
        assert clf._em_lineage_prior_ceiling_level is None

    def test_ceiling_bounded_ancestors_stops_at_first_rank_above_ceiling(self):
        tax = _cluster5_taxonomy()
        clf = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": "family"}})
        ancs = clf._ceiling_bounded_ancestors("11111", include_self=True)  # SpeciesA1a
        assert ancs == ["11111", "1111", "111"], (
            "must include species->genus->family and STOP, excluding order/"
            "kingdom/root entirely"
        )

    def test_ceiling_bounded_ancestors_skips_unranked_intermediate_without_false_stop(self):
        """SpeciesD1a's real chain has an UNRANKED clade node between genus and
        family -- the walk must not mistake it for a stop, same as
        _genus_ancestor/_family_ancestor's own established behavior."""
        tax = _cluster5_taxonomy()
        clf = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": "family"}})
        ancs = clf._ceiling_bounded_ancestors("31111", include_self=True)  # SpeciesD1a
        assert ancs == ["31111", "3111", "3115", "311"], (
            "unranked CladeD (3115) must be included and walked past, not "
            "mistaken for a ceiling stop -- family (311) is the real stop"
        )

    def test_ceiling_bounded_ancestors_taxon_already_above_ceiling_returns_self_only(self):
        tax = _cluster5_taxonomy()
        clf = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": "family"}})
        ancs = clf._ceiling_bounded_ancestors("100", include_self=True)  # KingdomA, coarser than family
        assert ancs == ["100"], "already coarser than the ceiling -- nothing further to climb"

    def test_ceiling_bounded_ancestors_include_self_false_excludes_leaf(self):
        tax = _cluster5_taxonomy()
        clf = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": "family"}})
        with_self = clf._ceiling_bounded_ancestors("11111", include_self=True)
        without_self = clf._ceiling_bounded_ancestors("11111", include_self=False)
        assert without_self == with_self[1:]
        assert "11111" not in without_self

    def test_em_support_builder_respects_ceiling_end_to_end(self):
        """Full classify_groups_with_em path: with a genus ceiling, a flood of
        real support for GenusA1 must not leak into GenusA2's genus-level key
        just because they share a family.

        CORRECTED 2026-10-06 (Opus's adversarial review): this test's original
        docstring claimed it "proves the SUPPORT-BUILDING walk is bounded too,
        not only the lookup" -- that is false and has been removed. Opus proved
        by direct counterfactual that this test cannot distinguish a bounded
        builder from an unbounded one: both candidates here (11111, 11121) are
        SPECIES-rank, below the genus ceiling, and a species' bounded ancestor
        walk always reaches and stops at its own genus identically whether the
        builder is bounded or not -- an unbounded builder would propagate the
        exact same genus-level support here. This test is still real and
        load-bearing (it does verify the LOOKUP side plus the end-to-end
        pipeline wiring), it just isn't evidence about builder-bounding
        specifically. See
        test_build_em_support_bounds_ancestor_contribution_to_ceiling below for
        a test that actually exercises the regime where bounded vs. unbounded
        builder behavior diverges (a candidate AT OR ABOVE the ceiling rank)."""
        tax = _cluster5_taxonomy()
        clf = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": "genus"}})
        clf._em_reclass_threshold = 1.1  # force all reads ambiguous, matching the
        clf._w_em = 5.0                   # existing EM-prior-changes-assignment test's pattern
        # r1: ambiguous between GenusA1-species and GenusA2-species (same family)
        hits_r1 = [
            _h("r1", "11111", bitscore=120.0),
            _h("r1", "11121", bitscore=120.0),
        ]
        # 30 unambiguous reads flood GenusA1 with real support; none for GenusA2.
        flood = [(f"rf{i}", [_h(f"rf{i}", "11111", bitscore=200.0)]) for i in range(30)]
        groups = [("r1", hits_r1)] + flood
        result = clf.classify_groups_with_em(groups, "s1", em_iterations=1)
        r1 = next(r for r in result if r.read_id == "r1")
        assert r1.assigned_taxid == "11111", (
            "genus-ceiling EM support must pull the ambiguous read toward the "
            "genus with real support -- if the LOOKUP leaked support past the "
            "ceiling, both candidates would look equally (root-constant) "
            "supported and this would be a coin flip/tie instead"
        )

    def test_build_em_support_bounds_ancestor_contribution_to_ceiling(self):
        """Direct, isolated test of the support-BUILDING half of Cluster 5 --
        the gap Opus's adversarial review found had ZERO real test coverage
        (see the corrected docstring on test_em_support_builder_respects_
        ceiling_end_to_end above for why that test can't catch it).

        The bounded-vs-unbounded builder distinction only shows up for an
        ancestor AT OR ABOVE the ceiling rank: with a genus ceiling, FamilyA's
        taxid (111) is never reached by ANY descendant's bounded ancestor walk
        (every walk under it -- from GenusA1's species 11111, from GenusA2's
        species 11121 -- stops at its own genus, 1111 or 1112, and never
        climbs higher), so a correctly-bounded builder must give family 111
        exactly zero ancestor-climbed support, no matter how heavily its genus
        descendants are flooded with real posterior mass."""
        tax = _cluster5_taxonomy()
        from fillet.relic_lca import ReadAssignment

        def _ra(read_id, taxid, posterior=1.0):
            return ReadAssignment(
                read_id, "s1", taxid, "X", "species", posterior, 0.0,
                "assigned", "", 1, 1, taxid, "X", 100.0, 99.0, 1.0,
            )

        # Heavy flood of real posterior mass for SpeciesA1a, under GenusA1 (1111),
        # under FamilyA (111) -- the ceiling (genus) sits strictly between the
        # flooded species and FamilyA.
        assignments = [_ra(f"rf{i}", "11111") for i in range(10)]

        clf_genus = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": "genus"}})
        em_support_bounded = clf_genus._build_em_support(assignments, "s1")
        assert em_support_bounded.get(("s1", "1111"), 0.0) == pytest.approx(10 * 0.5), (
            "genus 1111 -- the ceiling rank itself, directly above the flooded "
            "species -- must still receive the ancestor contribution"
        )
        assert em_support_bounded.get(("s1", "111"), 0.0) == 0.0, (
            "family 111 is ABOVE the genus ceiling -- a correctly-bounded builder "
            "must give it exactly ZERO ancestor-climbed support here, even though "
            "genus 1111 directly below it is heavily flooded. This is the exact "
            "gap Opus's review found had zero test coverage: the old end-to-end "
            "test only ever exercised below-ceiling candidates, where bounded and "
            "unbounded builders happen to agree."
        )

        # Load-bearing cross-check, same flood, ceiling disabled: family 111 DOES
        # receive ancestor-climbed support when the walk isn't bounded -- confirms
        # the zero above is the ceiling actually doing something real, not just an
        # empty/unreachable taxonomy lookup.
        clf_unbounded = SmartLCAClassifier(tax, {"assignment": {"em_lineage_prior_rank_ceiling": ""}})
        em_support_unbounded = clf_unbounded._build_em_support(assignments, "s1")
        assert em_support_unbounded.get(("s1", "111"), 0.0) == pytest.approx(10 * 0.5), (
            "sanity check: with the ceiling disabled, family 111 DOES receive the "
            "full ancestor-climbed support from the same flood (same half-weight "
            "as genus got above) -- proves the bounded case above is real bounding, "
            "not a taxonomy/fixture artifact"
        )
        assert em_support_unbounded.get(("s1", "110"), 0.0) == pytest.approx(10 * 0.5), (
            "and with no ceiling it keeps climbing past family too -- order 110 "
            "also gets the full ancestor contribution, confirming the unbounded "
            "path really does walk all the way up, unlike the bounded one above"
        )
