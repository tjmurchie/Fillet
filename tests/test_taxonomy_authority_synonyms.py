"""Authority-stripped synonym lookup in Taxonomy.name_to_taxid()."""
from __future__ import annotations

import logging

from fillet.taxonomy import Taxonomy, _strip_authority


def _tax(tmp_path, extra_names=""):
    d = tmp_path / "tx"
    d.mkdir()
    (d / "nodes.dmp").write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "50\t|\t1\t|\tgenus\t|\n"
        "200\t|\t50\t|\tspecies\t|\n"
        "300\t|\t50\t|\tspecies\t|\n"
        "400\t|\t50\t|\tspecies\t|\n"
    )
    (d / "names.dmp").write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "50\t|\tGenus G\t|\t\t|\tscientific name\t|\n"
        "200\t|\tParadevosia tibetensis\t|\t\t|\tscientific name\t|\n"
        "200\t|\tYouhaiella tibetensis Wang et al. 2015\t|\t\t|\tsynonym\t|\n"
        "300\t|\tFoo bar\t|\t\t|\tscientific name\t|\n"
        "300\t|\tOld name (Smith, 1900)\t|\t\t|\tsynonym\t|\n"
        "400\t|\tBaz qux\t|\t\t|\tscientific name\t|\n"
        "400\t|\tOld name Jones 1950\t|\t\t|\tsynonym\t|\n"
        "400\t|\tBaz qux subspecies\t|\t\t|\tsynonym\t|\n" + extra_names
    )
    return Taxonomy.from_ncbi(d / "nodes.dmp", d / "names.dmp", load_synonyms=True)


def test_strip_authority_helper():
    assert _strip_authority("Youhaiella tibetensis Wang et al. 2015") == "youhaiella tibetensis"
    assert _strip_authority("Bos taurus (Linnaeus, 1758)") == "bos taurus"
    assert _strip_authority("Bos taurus taurus") is None  # trinomial, no authority
    assert _strip_authority("Bos taurus") is None


def test_authority_stripped_synonym_resolves(tmp_path):
    tax = _tax(tmp_path)
    assert tax.name_to_taxid("Youhaiella tibetensis") == "200"
    assert tax.name_to_taxid("youhaiella TIBETENSIS") == "200"


def test_ambiguous_authority_stripped_not_resolved_and_logged(tmp_path, caplog):
    tax = _tax(tmp_path)
    with caplog.at_level(logging.WARNING, logger="fillet.taxonomy"):
        assert tax.name_to_taxid("Old name") is None
    assert "Old name" in caplog.text


def test_exact_names_unchanged(tmp_path):
    tax = _tax(tmp_path)
    assert tax.name_to_taxid("Paradevosia tibetensis") == "200"
    # exact full synonym (with authority) still resolves
    assert tax.name_to_taxid("Youhaiella tibetensis Wang et al. 2015") == "200"
    assert tax.name_to_taxid("Baz qux subspecies") == "400"
    assert tax.name_to_taxid("Nonexistent species") is None


def test_exact_sciname_beats_authority_synonym(tmp_path):
    extra = "50\t|\tZed one\t|\t\t|\tsynonym\t|\n"
    tax = _tax(tmp_path, extra)
    # sci name 'Foo bar' must still map to 300 regardless of any stripped index
    assert tax.name_to_taxid("Foo bar") == "300"
