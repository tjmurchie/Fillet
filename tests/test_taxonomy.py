"""Tests for fillet.taxonomy -- specifically the name_to_taxid() reverse
lookup + optional synonym loading added to support ground-truth resolution
that doesn't depend on a possibly-stale external accession index (see
simulation.py's ground-truth manifest mechanism)."""
from __future__ import annotations

import pytest

from fillet.taxonomy import AmbiguousNameError, Taxon, Taxonomy


def _write_dumps(tmp_path, nodes_lines, names_lines):
    nodes = tmp_path / "nodes.dmp"
    names = tmp_path / "names.dmp"
    nodes.write_text(nodes_lines, encoding="utf-8")
    names.write_text(names_lines, encoding="utf-8")
    return nodes, names


def _write_merged(tmp_path, merged_lines):
    """merged.dmp must sit alongside nodes.dmp/names.dmp -- Taxonomy.from_ncbi()
    derives its path as Path(nodes).parent / "merged.dmp"."""
    merged = tmp_path / "merged.dmp"
    merged.write_text(merged_lines, encoding="utf-8")
    return merged


class TestNameToTaxidScientificName:
    def test_matches_case_insensitively(self, tmp_path):
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n9999\t|\t1\t|\tspecies\t|\n",
            "9999\t|\tUrocitellus parryii\t|\t\t|\tscientific name\t|\n",
        )
        tax = Taxonomy.from_ncbi(nodes, names)
        assert tax.name_to_taxid("Urocitellus parryii") == "9999"
        assert tax.name_to_taxid("urocitellus PARRYII") == "9999"

    def test_no_match_returns_none(self, tmp_path):
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n9999\t|\t1\t|\tspecies\t|\n",
            "9999\t|\tUrocitellus parryii\t|\t\t|\tscientific name\t|\n",
        )
        tax = Taxonomy.from_ncbi(nodes, names)
        assert tax.name_to_taxid("Canis lupus") is None

    def test_taxa_with_no_real_name_never_match_their_own_taxid_string(self, tmp_path):
        """A taxon with no names.dmp scientific-name row defaults to
        name==taxid (from_ncbi's own placeholder) -- name_to_taxid must not
        treat that as a real name match."""
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n42\t|\t1\t|\tspecies\t|\n",
            "",
        )
        tax = Taxonomy.from_ncbi(nodes, names)
        assert tax.name("42") == "42"
        assert tax.name_to_taxid("42") is None

    def test_ambiguous_scientific_name_raises(self, tmp_path):
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n100\t|\t1\t|\tspecies\t|\n200\t|\t1\t|\tspecies\t|\n",
            "100\t|\tSame name\t|\t\t|\tscientific name\t|\n"
            "200\t|\tSame name\t|\t\t|\tscientific name\t|\n",
        )
        tax = Taxonomy.from_ncbi(nodes, names)
        with pytest.raises(AmbiguousNameError) as exc_info:
            tax.name_to_taxid("Same name")
        assert set(exc_info.value.candidate_taxids) == {"100", "200"}

    def test_works_on_a_plain_taxonomy_not_just_from_ncbi(self):
        """The scientific-name index is lazily built from self.taxa, so it
        works for any Taxonomy regardless of construction path (from_tsv,
        manual dict, etc.), not just from_ncbi."""
        taxa = {"1": Taxon("1", "1", "no rank", "root"), "9": Taxon("9", "1", "species", "Bison bison")}
        tax = Taxonomy(taxa)
        assert tax.name_to_taxid("Bison bison") == "9"

    def test_ensure_taxon_added_after_first_lookup_is_still_findable(self):
        """The scientific-name reverse index is lazily built and cached on
        first name_to_taxid() call. If ensure_taxon() adds a brand-new taxon
        AFTER that first call, the cache must not silently go stale -- the
        new taxon's name has to be resolvable on the next call, not lost for
        the rest of this Taxonomy's lifetime (exists()/name() would report it
        fine, which would make the gap easy to miss)."""
        taxa = {"1": Taxon("1", "1", "no rank", "root"), "9": Taxon("9", "1", "species", "Bison bison")}
        tax = Taxonomy(taxa)
        # Trigger the lazy cache build before the new taxon exists.
        assert tax.name_to_taxid("Bison bison") == "9"
        assert tax.name_to_taxid("Ovis canadensis") is None
        tax.ensure_taxon("99", name="Ovis canadensis", rank="species")
        assert tax.exists("99") is True
        assert tax.name_to_taxid("Ovis canadensis") == "99"

    def test_ensure_taxon_renaming_auto_named_taxon_after_first_lookup_is_findable(self):
        """Same staleness risk via the other ensure_taxon() write path: giving
        a real name to a taxon that previously had only its auto-name
        (name == taxid) must also be reflected in a name_to_taxid() call made
        after the cache was already built."""
        taxa = {
            "1": Taxon("1", "1", "no rank", "root"),
            "50": Taxon("50", "1", "species", "50"),  # auto-named placeholder
        }
        tax = Taxonomy(taxa)
        assert tax.name_to_taxid("Canis lupus") is None  # builds the cache
        tax.ensure_taxon("50", name="Canis lupus")
        assert tax.name_to_taxid("Canis lupus") == "50"


class TestNameToTaxidSynonyms:
    def test_synonyms_not_loaded_by_default(self, tmp_path):
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n9999\t|\t1\t|\tspecies\t|\n",
            "9999\t|\tUrocitellus parryii\t|\t\t|\tscientific name\t|\n"
            "9999\t|\tArctic ground squirrel\t|\t\t|\tcommon name\t|\n",
        )
        tax = Taxonomy.from_ncbi(nodes, names)  # load_synonyms defaults False
        assert tax.name_to_taxid("Urocitellus parryii") == "9999"
        assert tax.name_to_taxid("Arctic ground squirrel") is None

    def test_load_synonyms_true_enables_common_name_and_synonym_match(self, tmp_path):
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n9999\t|\t1\t|\tspecies\t|\n",
            "9999\t|\tUrocitellus parryii\t|\t\t|\tscientific name\t|\n"
            "9999\t|\tArctic ground squirrel\t|\t\t|\tcommon name\t|\n"
            "9999\t|\tSpermophilus parryii\t|\t\t|\tsynonym\t|\n"
            "9999\t|\tOld GenBank name\t|\t\t|\tgenbank synonym\t|\n",
        )
        tax = Taxonomy.from_ncbi(nodes, names, load_synonyms=True)
        assert tax.name_to_taxid("Arctic ground squirrel") == "9999"
        assert tax.name_to_taxid("Spermophilus parryii") == "9999"
        assert tax.name_to_taxid("Old GenBank name") == "9999"

    def test_scientific_name_preferred_over_synonym(self, tmp_path):
        """If a string happens to match a scientific name for one taxid AND
        a synonym for a different taxid, the scientific-name match wins --
        never silently averaged or treated as ambiguous across tiers."""
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n10\t|\t1\t|\tspecies\t|\n20\t|\t1\t|\tspecies\t|\n",
            "10\t|\tShared string\t|\t\t|\tscientific name\t|\n"
            "20\t|\tShared string\t|\t\t|\tsynonym\t|\n",
        )
        tax = Taxonomy.from_ncbi(nodes, names, load_synonyms=True)
        assert tax.name_to_taxid("Shared string") == "10"

    def test_ambiguous_synonym_raises(self, tmp_path):
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n100\t|\t1\t|\tspecies\t|\n200\t|\t1\t|\tspecies\t|\n",
            "100\t|\tName A\t|\t\t|\tscientific name\t|\n"
            "200\t|\tName B\t|\t\t|\tscientific name\t|\n"
            "100\t|\tShared synonym\t|\t\t|\tsynonym\t|\n"
            "200\t|\tShared synonym\t|\t\t|\tsynonym\t|\n",
        )
        tax = Taxonomy.from_ncbi(nodes, names, load_synonyms=True)
        with pytest.raises(AmbiguousNameError):
            tax.name_to_taxid("Shared synonym")

    def test_load_synonyms_does_not_change_forward_name_lookup(self, tmp_path):
        """name(taxid) must stay scientific-name-only regardless of
        load_synonyms -- synonyms only ever populate the separate reverse
        index, never Taxon.name."""
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n9999\t|\t1\t|\tspecies\t|\n",
            "9999\t|\tUrocitellus parryii\t|\t\t|\tscientific name\t|\n"
            "9999\t|\tArctic ground squirrel\t|\t\t|\tcommon name\t|\n",
        )
        tax = Taxonomy.from_ncbi(nodes, names, load_synonyms=True)
        assert tax.name("9999") == "Urocitellus parryii"


class TestMergedDmpFallback:
    """M13: NCBI periodically merges an old taxid into a new one. A reference
    DB's frozen accession->taxid mapping can still point at the old taxid
    after a taxonomy refresh -- merged.dmp (downloaded/extracted right
    alongside nodes.dmp/names.dmp by dbfetch.download_taxonomy(), see its
    docstring) has the exact old->new remap needed, but from_ncbi() used to
    never load it, so every lookup for that stale taxid silently behaved as
    if it were simply unknown (e.g. relic_lca.py's _hit_reject_reason()
    reporting "unknown_taxid" for a perfectly good, just-renumbered, hit)."""

    def _tax(self, tmp_path, merged_lines):
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n"
            "50\t|\t1\t|\tfamily\t|\n"
            "9999\t|\t50\t|\tspecies\t|\n",
            "9999\t|\tUrocitellus parryii\t|\t\t|\tscientific name\t|\n"
            "50\t|\tSciuridae\t|\t\t|\tscientific name\t|\n",
        )
        _write_merged(tmp_path, merged_lines)
        return Taxonomy.from_ncbi(nodes, names)

    def test_exists_resolves_merged_old_taxid(self, tmp_path):
        tax = self._tax(tmp_path, "8888\t|\t9999\t|\n")
        assert tax.exists("9999") is True
        assert tax.exists("8888") is True  # old taxid, merged into 9999
        assert tax.exists("7777") is False  # never a node, never merged

    def test_name_rank_parent_resolve_through_merge(self, tmp_path):
        tax = self._tax(tmp_path, "8888\t|\t9999\t|\n")
        assert tax.name("8888") == tax.name("9999") == "Urocitellus parryii"
        assert tax.rank("8888") == tax.rank("9999") == "species"
        assert tax.parent("8888") == tax.parent("9999") == "50"

    def test_lineage_resolves_through_merge(self, tmp_path):
        tax = self._tax(tmp_path, "8888\t|\t9999\t|\n")
        assert tax.lineage("8888") == tax.lineage("9999") == ["1", "50", "9999"]

    def test_is_descendant_resolves_merged_ancestor_argument(self, tmp_path):
        tax = self._tax(tmp_path, "8888\t|\t9999\t|\n")
        # "50" (Sciuridae) is an ancestor of "9999"; "8888" merged into "9999"
        # should be recognized as a descendant of "50" too.
        assert tax.is_descendant("8888", "50") is True

    def test_descendants_resolves_merged_start_taxid(self, tmp_path):
        tax = self._tax(tmp_path, "8888\t|\t9999\t|\n")
        assert list(tax.descendants("8888")) == ["9999"]

    def test_chained_merges_resolve_transitively(self, tmp_path):
        """Multiple successive merges (old1 -> old2 -> current) must still
        resolve all the way through to the live taxid."""
        tax = self._tax(tmp_path, "7000\t|\t8888\t|\n8888\t|\t9999\t|\n")
        assert tax.exists("7000") is True
        assert tax.lineage("7000") == ["1", "50", "9999"]

    def test_cyclic_merge_chain_does_not_hang(self, tmp_path):
        """A corrupt/cyclic merge chain (neither end a real taxon) must not
        infinite-loop -- _resolve() should bail out safely."""
        tax = self._tax(tmp_path, "5\t|\t6\t|\n6\t|\t5\t|\n")
        assert tax.exists("5") is False
        assert tax.exists("6") is False

    def test_no_merged_dmp_file_is_a_pure_noop(self, tmp_path):
        """When merged.dmp isn't present alongside nodes.dmp/names.dmp (e.g.
        curated/partial taxonomy directories), from_ncbi() must not error,
        and taxids that would only resolve via a merge stay unknown."""
        nodes, names = _write_dumps(
            tmp_path,
            "1\t|\t1\t|\tno rank\t|\n9999\t|\t1\t|\tspecies\t|\n",
            "9999\t|\tUrocitellus parryii\t|\t\t|\tscientific name\t|\n",
        )
        tax = Taxonomy.from_ncbi(nodes, names)
        assert tax.exists("9999") is True
        assert tax.exists("8888") is False
