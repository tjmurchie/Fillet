"""The Qt-free settings search: ranking, flags, synonyms and workflow limits."""
from __future__ import annotations

from fillet.wizard import settingsearch as S
from fillet.wizard.catalogue import load_catalogue


def ids(query, workflow="batch", **kw):
    return [h.id for h in S.search(query, workflow, **kw)]


def test_empty_and_unknown_queries_return_nothing():
    assert S.search("", "batch") == [] and S.search("   ", "batch") == []
    assert S.search("xyzzyplugh", "batch") == []


def test_a_flag_finds_exactly_its_setting_first():
    hits = S.search("--min-length", "batch")
    assert hits and hits[0].id == "min-length" and hits[0].why == "flag"
    assert ids("min-length")[0] == "min-length"                       # without the dashes


def test_name_words_find_the_setting_and_all_words_are_required():
    assert "min-length" in ids("min length")
    assert ids("minimum zzzzzz") == []
    assert ids("fossil table")[0] == "fossil-table"


def test_ranking_prefers_name_over_description_text():
    hits = S.search("threads", "batch")
    assert hits[0].id == "threads"
    scores = [h.score for h in hits]
    assert scores == sorted(scores, reverse=True)


def test_synonyms_find_settings_by_everyday_words():
    assert "threads" in ids("cpu")
    assert "kraken-db" in ids("screening database")
    assert ids("cpu")[0] == "threads"
    assert "nt" in S.SYNONYMS and "cpu" in S.SYNONYMS


def test_word_matching_starts_at_word_boundaries():
    assert S._word_in("ram", "ram usage") and S._word_in("ram", "peak ram")
    assert not S._word_in("ram", "program") and not S._word_in("ram", "diagram size")


def test_workflow_and_page_limits_apply():
    cat = load_catalogue()
    assert "site.bbox" in ids("bounding box", "prepare-site")
    assert "site.bbox" not in ids("bounding box", "batch")
    only = S.search("kraken", "batch", pages=["databases"])
    assert only and all(h.page == "databases" for h in only)
    assert S.search("kraken", "batch", limit=3).__len__() == 3
    assert all(cat.find(h.id).applies_to("batch") for h in S.search("kraken", "batch"))


def test_hits_carry_what_the_window_needs():
    hit = S.search("--min-length", "batch")[0]
    assert hit.page == "advanced" and hit.label and hit.flag == "--min-length" and hit.caption.endswith("--min-length")
    assert hit.snippet and len(hit.snippet) <= 110


def test_unwired_settings_are_not_offered():
    from fillet.wizard import optionrows
    unwired = {r.id for r in optionrows.unwired_records("batch")}
    assert unwired
    for rid in list(unwired)[:5]:
        assert rid not in ids((load_catalogue().get(rid).label or rid))
