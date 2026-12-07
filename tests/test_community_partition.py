"""Community matrix builder (1.1.1, tickets C1 / C2 / C3): a DIRECT-read disjoint partition, current NCBI rank names,
the evidence-tier filter with the effective tier (T6 never re-admitted), and the blank-aware read-count basis.

The tree fixtures follow the 2026-12-01 community audit (a1_matrix.py / a6_kingdom_filter.py).
"""
from __future__ import annotations

import numpy as np
import pytest

from fillet import user_tier
from fillet.gui import community_engine as ce
from fillet.gui.community_engine import (
    AUTH_FILTER_LABELS, KINGDOM_FILTER_LABELS, SCOPE_PRESETS, CommunityScope, build_kingdom_map,
    build_scoped_matrix, build_scoped_matrix_ex, combine_with_evidence_filter, find_blank_samples,
)

RANK_SCOPES = list(ce.RANK_FILTER_LABELS)


# ── tiny tree builder (rolls cumulative reads up from direct reads exactly as the classifier does) ────────────────

def node(taxid, name, rank, direct=None, tier=1, children=None, **extra):
    return {"taxid": str(taxid), "name": name, "rank": rank, "_direct": dict(direct or {}), "_tier": tier,
            "children": list(children or []), "_extra": extra}


def finalize(root, samples, blanks=(), with_direct=True):
    def rec(n):
        cum = {s: int(n["_direct"].get(s, 0)) for s in samples}
        for c in n["children"]:
            cc = rec(c)
            for s in samples:
                cum[s] += cc[s]
        by_sample = {}
        for s in samples:
            sm = {"hard_reads": cum[s], "is_negative_control": s in blanks}
            if with_direct:
                sm["direct_hard_reads"] = int(n["_direct"].get(s, 0))
            if n["_tier"] is not None and s not in blanks:
                sm["authenticity_tier"] = n["_tier"]
            by_sample[s] = sm
        m = {"hard_reads": sum(cum.values()), "authenticity_tier": n["_tier"], "by_sample": by_sample}
        if with_direct:
            m["direct_hard_reads"] = sum(int(n["_direct"].get(s, 0)) for s in samples)
        m.update(n["_extra"])
        n["metrics"] = m
        return cum
    rec(root)
    return root


def total_direct(root, sample):
    tot, stack = 0, [root]
    while stack:
        n = stack.pop()
        tot += int(((n.get("metrics") or {}).get("by_sample") or {}).get(sample, {}).get("direct_hard_reads", 0))
        stack.extend(n.get("children") or [])
    return tot


S = ["S1", "S2", "BLANK"]


def a1_tree():
    bos_taurus = node(9913, "Bos taurus", "species", {"S1": 100, "S2": 50}, tier=1)
    bos = node(9903, "Bos", "genus", {"S1": 3}, tier=1, children=[bos_taurus])
    bovinae = node(27592, "Bovinae", "subfamily", {}, tier=1, children=[bos])
    bovidae = node(9895, "Bovidae", "family", {"S1": 5}, tier=1, children=[bovinae])
    aedes_aeg = node(7159, "Aedes aegypti", "species", {"S1": 40, "S2": 10}, tier=2)
    stego = node(53541, "Stegomyia", "subgenus", {}, tier=2, children=[aedes_aeg])
    aedes = node(7158, "Aedes", "genus", {}, tier=2, children=[stego])
    culicidae = node(7157, "Culicidae", "family", {}, tier=2, children=[aedes])
    u_arctos = node(9644, "Ursus arctos", "species", {"S1": 200, "S2": 0, "BLANK": 300}, tier=6,
                    composite_authenticity=0.7, mean_damage_score=0.2, eco_support=True)
    ursus = node(9639, "Ursus", "genus", {"S1": 2}, tier=2, children=[u_arctos])
    ursidae = node(9632, "Ursidae", "family", {}, tier=2, children=[ursus])
    metazoa = node(33208, "Metazoa", "kingdom", {}, tier=3, children=[bovidae, culicidae, ursidae])
    euk = node(2759, "Eukaryota", "superkingdom", {}, tier=3, children=[metazoa])
    root = node(1, "root", "no rank", {}, tier=None, children=[euk])
    return finalize(root, S, blanks=("BLANK",))


def _row(labels, mat, text, col=0):
    return {l: int(mat[i, col]) for i, l in enumerate(labels)}


def _check_partition(sm, root):
    for j, sid in enumerate(sm.samples):
        assert int(sm.matrix[:, j].sum()) + int(sm.out_of_scope[j]) == total_direct(root, sid) == int(sm.total_direct[j])
        assert sm.matrix[:, j].sum() <= total_direct(root, sid)


# ── C1: partition ─────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rank", RANK_SCOPES)
@pytest.mark.parametrize("auth", AUTH_FILTER_LABELS)
def test_partition_invariant_on_audit_fixture_for_every_scope(rank, auth):
    root = a1_tree()
    sm = build_scoped_matrix_ex(root, S, CommunityScope(rank_filter=rank, auth_filter=auth))
    _check_partition(sm, root)
    assert (sm.matrix >= 0).all()


def test_family_below_no_longer_double_counts_through_the_subfamily_and_subgenus():
    """Old: S1 summed to 493 against 350 true reads (Bovidae 108 held Bos taurus' 100 and Bos' 3 again)."""
    root = a1_tree()
    sm = build_scoped_matrix_ex(root, S, CommunityScope(rank_filter="family_below"))
    rows = _row(sm.labels, sm.matrix, "", col=0)
    assert rows["Bos taurus"] == 100
    assert rows["Bos (unresolved below genus)"] == 3 and rows["Bovidae (unresolved below family)"] == 5
    assert rows["Aedes aegypti"] == 40
    assert not any(l.startswith("Aedes (") or l == "Aedes" for l in rows)    # no own reads, only the subgenus below it
    assert int(sm.matrix[:, 0].sum()) == 150         # 100 + 3 + 5 + 40 + Ursus 2; the 200 reads of T6 Ursus arctos are out
    assert total_direct(root, "S1") == 350
    assert int(sm.out_of_scope[0]) == 200 and int(sm.flagged[0]) == 200


def test_default_scope_matches_direct_reads():
    root = a1_tree()
    sm = build_scoped_matrix_ex(root, S, CommunityScope())
    rows = _row(sm.labels, sm.matrix, "")
    assert rows["Bos taurus"] == 100 and rows["Aedes aegypti"] == 40
    assert int(sm.matrix[:, 0].sum()) == 100 + 3 + 40 + 2          # genus-and-below: Bovidae (family) is out of scope
    assert int(sm.out_of_scope[0]) == 5 + 200                       # Bovidae's own 5 reads + the T6 species


def test_everything_in_scope_gives_equality_when_there_are_no_flagged_reads():
    root = a1_tree()
    # drop the T6 species: every classified read is then admissible under rank "all" / "All assigned"
    ursus = root["children"][0]["children"][0]["children"][2]["children"][0]
    ursus["children"] = []
    finalize(root, S, blanks=("BLANK",))
    sm = build_scoped_matrix_ex(root, S, CommunityScope(rank_filter="all", auth_filter="All assigned"))
    for j, sid in enumerate(S):
        reads_not_in_root_or_virtual = total_direct(root, sid)
        assert int(sm.matrix[:, j].sum()) == reads_not_in_root_or_virtual
        assert int(sm.out_of_scope[j]) == 0


INTERMEDIATE_RANKS = ["subfamily", "tribe", "subtribe", "suborder", "infraorder", "superfamily", "subgenus",
                      "species group", "species subgroup", "clade", "no rank", "section", "series", "parvorder",
                      "superorder", "subclass", "infraclass", "cohort", "subphylum", "varietas", "forma specialis"]


@pytest.mark.parametrize("mid", INTERMEDIATE_RANKS)
@pytest.mark.parametrize("rank", RANK_SCOPES)
def test_no_read_counted_twice_across_an_intermediate_rank(mid, rank):
    sp = node(30, "Sp x", "species", {"A": 7}, tier=1)
    inner = node(21, "Inner", mid, {"A": 2}, tier=1, children=[sp])
    gen = node(20, "Gen", "genus", {"A": 3}, tier=1, children=[inner])
    inner_fam = node(12, "Mid2", mid, {"A": 1}, tier=1, children=[gen])
    fam = node(10, "Fam", "family", {"A": 5}, tier=1, children=[inner_fam])
    root = finalize(node(1, "root", "no rank", {}, tier=None, children=[fam]), ["A"])
    scope = CommunityScope(rank_filter=rank, auth_filter="All assigned")
    sm = build_scoped_matrix_ex(root, ["A"], scope)
    _check_partition(sm, root)
    assert int(sm.matrix.sum()) + int(sm.out_of_scope.sum()) == 5 + 1 + 3 + 2 + 7
    assert sm.matrix.max() <= 7                       # no row holds a descendant's reads
    # rolled-up mode keeps the invariant too
    sm2 = build_scoped_matrix_ex(root, ["A"], CommunityScope(rank_filter=rank, auth_filter="All assigned",
                                                             assign_to_ancestor=True))
    _check_partition(sm2, root)


def _random_tree(rng, samples):
    ranks = ["superkingdom", "kingdom", "phylum", "class", "order", "suborder", "family", "subfamily", "genus",
             "subgenus", "species", "subspecies", "clade", "no rank"]
    counter = [100]

    def mk(depth):
        counter[0] += 1
        kids = [mk(depth + 1) for _ in range(rng.integers(0, 4))] if depth < 5 else []
        return node(counter[0], f"t{counter[0]}", str(rng.choice(ranks)),
                    {s: int(rng.integers(0, 6)) for s in samples if rng.random() < 0.7},
                    tier=int(rng.integers(1, 7)) if rng.random() < 0.9 else None, children=kids)
    return finalize(node(1, "root", "no rank", {s: int(rng.integers(0, 3)) for s in samples}, tier=None,
                         children=[mk(0) for _ in range(3)]), samples)


@pytest.mark.parametrize("seed", range(12))
def test_partition_invariant_on_random_trees(seed):
    rng = np.random.default_rng(seed)
    samples = ["A", "B", "C"]
    root = _random_tree(rng, samples)
    for rank in RANK_SCOPES:
        for auth in ("All assigned", "Supported (Tier 1–3)", "Strictest (Tier 1 only)"):
            for roll in (False, True):
                scope = CommunityScope(rank_filter=rank, auth_filter=auth, assign_to_ancestor=roll,
                                       min_reads=int(rng.integers(1, 4)))
                sm = build_scoped_matrix_ex(root, samples, scope)
                _check_partition(sm, root)
                # nothing flagged T6 is ever in a row
                for lab, nd in zip(sm.labels, sm.nodes):
                    assert ce._node_auth_tier(nd) not in (0, 6)


def test_out_of_scope_tally_and_flagged_are_reported():
    root = a1_tree()
    sm = build_scoped_matrix_ex(root, S, CommunityScope())
    j = S.index("BLANK")
    assert int(sm.total_direct[j]) == 300 and int(sm.flagged[j]) == 300 and int(sm.out_of_scope[j]) == 300
    assert sm.in_scope_reads() + sm.out_of_scope_reads() == sm.total_reads()


def test_reads_of_excluded_children_never_leak_into_a_kept_parent():
    """Old: the 'Ursus' row was [202, 0, 300] -- 200 + 300 of those reads belong to the T6 species below."""
    root = a1_tree()
    labels, mat, _ = build_scoped_matrix(root, S, CommunityScope())
    rows = {l: mat[i].tolist() for i, l in enumerate(labels)}
    ursus = [v for l, v in rows.items() if l.startswith("Ursus")]
    assert ursus == [[2, 0, 0]]


@pytest.mark.parametrize("roll", [False, True])
def test_t4_t5_children_do_not_leak_into_parent_by_default_and_t6_never_rolls(roll):
    t4 = node(31, "Sp t4", "species", {"A": 10}, tier=4)
    t6 = node(32, "Sp t6", "species", {"A": 20}, tier=6)
    gen = node(30, "Gen", "genus", {"A": 1}, tier=2, children=[t4, t6])
    root = finalize(node(1, "root", "no rank", {}, tier=None, children=[gen]), ["A"])
    scope = CommunityScope(auth_filter="Supported (Tier 1–3)", assign_to_ancestor=roll)
    sm = build_scoped_matrix_ex(root, ["A"], scope)
    _check_partition(sm, root)
    gen_reads = int(sm.matrix[0, 0])
    assert gen_reads == (11 if roll else 1)           # roll-up moves the T4 reads to Gen, never the T6 reads
    assert int(sm.flagged[0]) == 20
    assert int(sm.out_of_scope[0]) == (20 if roll else 30)
    assert int(sm.rolled[0]) == (10 if roll else 0)


def test_user_t6_mark_removes_the_taxon_and_its_reads_from_every_row():
    root = a1_tree()
    before = build_scoped_matrix_ex(root, S, CommunityScope())
    assert int(before.matrix[:, 0].sum()) == 145
    user_tier.apply_overrides(root, {"9913"})         # mark Bos taurus (species) as user T6
    sm = build_scoped_matrix_ex(root, S, CommunityScope())
    _check_partition(sm, root)
    assert all(l != "Bos taurus" for l in sm.labels)
    assert int(sm.matrix[:, 0].sum()) == 45           # 145 - 100: nothing of Bos taurus left in Bos or Bovidae
    assert int(sm.flagged[0]) == 200 + 100
    user_tier.apply_overrides(root, set())            # restore
    again = build_scoped_matrix_ex(root, S, CommunityScope())
    assert int(again.matrix[:, 0].sum()) == 145


def test_files_without_direct_hard_reads_fall_back_to_cumulative_minus_children():
    sp = node(30, "Sp", "species", {"A": 20}, tier=1)
    gen = node(20, "Gen", "genus", {"A": 30}, tier=1, children=[sp])
    root = finalize(node(1, "root", "no rank", {}, tier=None, children=[gen]), ["A"], with_direct=False)
    labels, mat, _ = build_scoped_matrix(root, ["A"], CommunityScope(auth_filter="All assigned"))
    d = {l: int(mat[i, 0]) for i, l in enumerate(labels)}
    assert d == {"Gen (unresolved below genus)": 30, "Sp": 20}


def test_virtual_unclassified_branch_and_root_reads_are_not_rows():
    virt = node(-5, "Unclassified", "virtual", {"A": 99}, tier=None)
    sp = node(30, "Sp", "species", {"A": 4}, tier=1)
    root = finalize(node(1, "root", "no rank", {"A": 6}, tier=None, children=[sp, virt]), ["A"])
    sm = build_scoped_matrix_ex(root, ["A"], CommunityScope(auth_filter="All assigned"))
    assert sm.labels == ["Sp"]
    assert int(sm.out_of_scope[0]) == 6               # the root's own reads are classified reads out of scope
    assert int(sm.total_direct[0]) == 10


# ── C2: kingdom filters on the current NCBI rank names ────────────────────────────────────────────────────────────

def _lineage_tree(top_rank="domain", virus_rank="acellular root", vertebrata_rank="clade", with_protist=True):
    taurus = node(9913, "Bos taurus", "species", {"S1": 10, "S2": 5}, 1)
    bos = node(9903, "Bos", "genus", {}, 1, [taurus])
    vert = node(7742, "Vertebrata", vertebrata_rank, {}, 1, [bos])
    chordata = node(7711, "Chordata", "phylum", {}, 1, [vert])
    sea_squirt = node(7713, "Ciona", "genus", {"S1": 4, "S2": 4}, 1)
    tunic = node(7712, "Tunicata", "subphylum", {}, 1, [sea_squirt])
    chordata["children"].append(tunic)
    metazoa = node(33208, "Metazoa", "kingdom", {}, 1, [chordata])
    zea = node(4577, "Zea", "genus", {}, 1, [node(4577001, "Zea mays", "species", {"S1": 6, "S2": 2}, 1)])
    plants = node(33090, "Viridiplantae", "kingdom", {}, 1, [zea])
    fungi = node(4751, "Fungi", "kingdom", {}, 1, [node(5, "Aspergillus", "genus", {"S1": 8, "S2": 1}, 1)])
    kids = [metazoa, plants, fungi]
    if with_protist:
        kids.append(node(33630, "Alveolata", "clade", {}, 1, [node(5800, "Plasmodium", "genus", {"S1": 3, "S2": 2}, 1)]))
    euk = node(2759, "Eukaryota", top_rank, {}, 1, kids)
    ecoli = node(561, "Escherichia", "genus", {}, 1, [node(562, "Escherichia coli", "species", {"S1": 7, "S2": 9}, 1)])
    bac = node(2, "Bacteria", top_rank, {}, 1, [ecoli])
    arch = node(2157, "Archaea", top_rank, {}, 1, [node(2158, "Methanococcus", "genus", {"S1": 2, "S2": 3}, 1)])
    phage = node(10662, "Tequatrovirus", "genus", {}, 1, [node(10665, "Escherichia virus T4", "species", {"S1": 3, "S2": 3}, 1)])
    rib = node(2559587, "Riboviria", "realm", {}, 1, [node(11, "Sars", "genus", {"S1": 1, "S2": 1}, 1)])
    vir = node(10239, "Viruses", virus_rank, {}, 1, [phage, rib])
    cell = node(131567, "cellular organisms", "cellular root", {}, None, [euk, bac, arch])
    root = node(1, "root", "no rank", {}, None, [cell, vir])
    return finalize(root, ["S1", "S2"])


EXPECTED_KINGDOM = {      # only taxa that own reads become rows (Bos, Zea, Escherichia, ... have none of their own)
    "All organisms": {"Bos taurus", "Ciona", "Zea mays", "Aspergillus", "Plasmodium", "Escherichia coli",
                      "Methanococcus", "Escherichia virus T4", "Sars"},
    "Bacteria": {"Escherichia coli"},
    "Archaea": {"Methanococcus"},
    "Prokaryotes": {"Escherichia coli", "Methanococcus"},
    "Eukaryotes": {"Bos taurus", "Ciona", "Zea mays", "Aspergillus", "Plasmodium"},
    "Animals (Metazoa)": {"Bos taurus", "Ciona"},
    "Vertebrates": {"Bos taurus"},
    "Plants (Viridiplantae)": {"Zea mays"},
    "Fungi": {"Aspergillus"},
    "Protists": {"Plasmodium"},
    "Viruses": {"Escherichia virus T4", "Sars"},
}


@pytest.mark.parametrize("variant", [
    dict(top_rank="domain", virus_rank="acellular root", vertebrata_rank="clade"),          # 2026-06-11 NCBI dump
    dict(top_rank="superkingdom", virus_rank="superkingdom", vertebrata_rank="subphylum"),   # older dumps / fixtures
])
@pytest.mark.parametrize("label", KINGDOM_FILTER_LABELS)
def test_every_kingdom_filter_returns_its_taxa_under_both_rank_vocabularies(label, variant):
    root = _lineage_tree(**variant)
    labels, mat, _ = build_scoped_matrix(
        root, ["S1", "S2"], CommunityScope(kingdom_filter=label, rank_filter="all", auth_filter="All assigned"))
    assert set(labels) == EXPECTED_KINGDOM[label], label


def test_kingdom_map_names_the_top_level_for_domain_and_acellular_root():
    root = _lineage_tree()
    k = build_kingdom_map(root)
    assert k["9913"]["superkingdom"] == "Eukaryota" and k["9913"]["kingdom"] == "Metazoa"
    assert k["562"]["superkingdom"] == "Bacteria"
    assert k["10665"]["superkingdom"] == "Viruses"
    assert k["11"]["superkingdom"] == "Viruses"         # Riboviria (realm) below Viruses does not replace the top level
    assert "Vertebrata" in k["9913"]["clades"] and "Vertebrata" not in k["7713"]["clades"]
    assert k["5800"]["clades"] == frozenset({"Eukaryota"})


def test_vertebrates_fall_back_to_chordata_when_the_vertebrata_node_is_missing():
    """A pruned tree may lack the Vertebrata clade node; chordates that are not tunicates / lancelets still count."""
    bos = node(9903, "Bos", "genus", {"S1": 3}, 1)
    ciona = node(7713, "Ciona", "genus", {"S1": 4}, 1)
    chordata = node(7711, "Chordata", "phylum", {}, 1, [bos, node(7712, "Tunicata", "subphylum", {}, 1, [ciona])])
    root = finalize(node(1, "root", "no rank", {}, None,
                         [node(2759, "Eukaryota", "domain", {}, 1, [node(33208, "Metazoa", "kingdom", {}, 1, [chordata])])]),
                    ["S1"])
    labels, _, _ = build_scoped_matrix(root, ["S1"], CommunityScope(kingdom_filter="Vertebrates"))
    assert labels == ["Bos"]


def test_clade_name_match_is_limited_to_top_level_ranks():
    """A genus that happens to be called 'Fungi' must not be taken for the kingdom (names count only for clade ranks)."""
    g = node(999999, "Fungi", "genus", {"S1": 5}, 1, [node(1000000, "Fungi sp", "species", {"S1": 2}, 1)])
    root = finalize(node(1, "root", "no rank", {}, None, [node(2759, "Eukaryota", "domain", {}, 1, [g])]), ["S1"])
    labels, _, _ = build_scoped_matrix(root, ["S1"], CommunityScope(kingdom_filter="Fungi", auth_filter="All assigned"))
    assert labels == []


def test_default_presets_are_not_empty_on_a_realistic_fixture():
    root = _lineage_tree()
    # give the species the metrics the presets need
    stack = [root]
    while stack:
        n = stack.pop()
        n["metrics"]["composite_authenticity"] = 0.8
        stack.extend(n["children"])
    for p in SCOPE_PRESETS:
        scope = CommunityScope(**{k: v for k, v in p.items() if k != "name"})
        scope.min_reads = 1
        labels, mat, _ = build_scoped_matrix(root, ["S1", "S2"], scope)
        assert len(labels) > 0, p["name"]


# ── C3: evidence tiers, effective tier, read-count basis ───────────────────────────────────────────────────────────

@pytest.mark.parametrize("auth", AUTH_FILTER_LABELS)
def test_t6_taxon_is_never_admitted_by_any_auth_scope(auth):
    """Old: Composite / Damage / Plausible each returned exactly one row, the T6 blank contaminant Ursus arctos."""
    root = a1_tree()
    labels, mat, _ = build_scoped_matrix(root, S, CommunityScope(auth_filter=auth, rank_filter="all"))
    assert "Ursus arctos" not in labels


def test_composite_damage_plausible_are_extra_conditions_on_top_of_the_tier_rule():
    # a T2 species that also passes composite / damage / eco is admitted; one that does not pass them is not
    ok = node(50, "Ok sp", "species", {"S1": 5}, tier=2, composite_authenticity=0.9, mean_damage_score=0.3, eco_support=True)
    bad = node(51, "Bad sp", "species", {"S1": 5}, tier=2, composite_authenticity=0.1, mean_damage_score=0.0, eco_support=False)
    root2 = finalize(node(1, "root", "no rank", {}, None, [ok, bad]), S)
    for auth in ("Composite ≥ 0.4", "Damage confirmed (≥0.05)", "Plausible (eco_support)"):
        labels, _, _ = build_scoped_matrix(root2, S, CommunityScope(auth_filter=auth))
        assert labels == ["Ok sp"], auth


def test_user_marked_t6_is_excluded_under_composite_damage_and_plausible_too():
    ok = node(50, "Ok sp", "species", {"S1": 5}, tier=2, composite_authenticity=0.9, mean_damage_score=0.3, eco_support=True)
    root = finalize(node(1, "root", "no rank", {}, None, [ok]), S)
    user_tier.apply_overrides(root, {"50"})
    for auth in ("All assigned", "Composite ≥ 0.4", "Damage confirmed (≥0.05)", "Plausible (eco_support)"):
        labels, _, _ = build_scoped_matrix(root, S, CommunityScope(auth_filter=auth))
        assert labels == [], auth


def test_max_tier_filter_uses_the_effective_tier():
    t2 = node(50, "T2 sp", "species", {"S1": 5}, tier=2)
    t3 = node(51, "T3 sp", "species", {"S1": 5}, tier=3)
    t5 = node(52, "T5 sp", "species", {"S1": 5}, tier=5)
    root = finalize(node(1, "root", "no rank", {}, None, [t2, t3, t5]), S)
    for mt, want in ((1, []), (2, ["T2 sp"]), (3, ["T2 sp", "T3 sp"]), (5, ["T2 sp", "T3 sp", "T5 sp"]), (6, ["T2 sp", "T3 sp", "T5 sp"])):
        labels, _, _ = build_scoped_matrix(root, S, CommunityScope(auth_filter="All assigned", max_tier=mt))
        assert labels == want, mt


def test_taxon_without_a_tier_is_not_hidden_by_the_tier_limit_like_the_toolbar_filter():
    old = node(50, "Untiered", "species", {"S1": 5}, tier=None)
    root = finalize(node(1, "root", "no rank", {}, None, [old]), S)
    labels, _, _ = build_scoped_matrix(root, S, CommunityScope())
    assert labels == ["Untiered"]


def test_min_reads_counts_direct_reads_by_default_not_cumulative():
    """Old: a genus with 1 direct read and 40 reads below it passed min_reads = 5 (the cumulative count) although the
    tooltip said 'direct reads'."""
    sp = node(30, "Sp", "species", {"S1": 40}, tier=1)
    gen = node(20, "Gen", "genus", {"S1": 1}, tier=1, children=[sp])
    root = finalize(node(1, "root", "no rank", {}, None, [gen]), ["S1"])
    labels, _, _ = build_scoped_matrix(root, ["S1"], CommunityScope(min_reads=5))
    assert labels == ["Sp"]
    labels, _, _ = build_scoped_matrix(root, ["S1"], CommunityScope(min_reads=5, min_reads_basis="cumulative"))
    assert labels == ["Gen (unresolved below genus)", "Sp"]


def test_min_reads_ignores_blanks_and_unticked_samples():
    """The count is over the samples handed in (ticked, non-blank): the 300 blank reads cannot lift a taxon over the bar."""
    sp = node(60, "Contam", "species", {"S1": 2, "BLANK": 300, "S2": 1}, tier=3)
    root2 = finalize(node(1, "root", "no rank", {}, None, [sp]), S, blanks=("BLANK",))
    labels, _, _ = build_scoped_matrix(root2, ["S1", "S2"], CommunityScope(min_reads=5))
    assert labels == []
    labels, _, _ = build_scoped_matrix(root2, ["S1", "S2", "BLANK"], CommunityScope(min_reads=5))
    assert labels == ["Contam"]
    # an unticked sample does not count either
    labels, _, _ = build_scoped_matrix(root2, ["S1"], CommunityScope(min_reads=3))
    assert labels == []


def test_combine_with_evidence_filter():
    base = CommunityScope(auth_filter="Supported (Tier 1–3)", min_reads=2)
    assert combine_with_evidence_filter(base, None) is base
    s = combine_with_evidence_filter(base, (2, 0, "direct"))
    assert s.effective_max_tier == 2 and s.min_reads == 2 and s.min_reads_basis == "direct"
    s = combine_with_evidence_filter(base, (6, 0, "direct"))
    assert s.effective_max_tier == 3                         # the panel's own tier limit still applies
    s = combine_with_evidence_filter(base, (6, 10, "cumulative"))
    assert s.min_reads == 10 and s.min_reads_basis == "cumulative"
    assert base.min_reads == 2 and base.max_tier is None     # the input is not modified


def test_find_blank_samples_flags_negative_controls_only():
    root = a1_tree()
    nodes = []
    ce._walk_tree_all(root, nodes)
    assert find_blank_samples(nodes, S) == {"BLANK"}
    assert find_blank_samples(nodes, ["S1", "S2"]) == set()
