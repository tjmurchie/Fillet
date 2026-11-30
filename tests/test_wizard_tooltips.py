"""Tooltip builder (no Qt): four parts, evidence-based 'Optimised default.', escaping, coverage numbers."""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from fillet.wizard import controltips, tooltips
from fillet.wizard.catalogue import load_catalogue


@pytest.fixture(scope="module")
def cat():
    return load_catalogue()


def _rec(**kw):
    base = dict(id="x", label="Example", status="validated-default", summary="", help="", why_default="", when_to_change="",
                risk="", effects="", status_note=None, user_status_note=None, cli=None, config=None)
    base.update(kw)
    return SimpleNamespace(**base)


def test_four_parts_in_fixed_order():
    rec = _rec(summary="Does a thing.", why_default="Because 5 is enough.", risk="More noise.", when_to_change="Rarely.")
    text = tooltips.plain_text(tooltips.tooltip_html(rec))
    order = [text.index(h) for h in ("What it does.", "Why this default.", "Effect of changing it.", "When to change it.")]
    assert order == sorted(order)
    assert text.startswith("Example")


def test_missing_parts_are_omitted_not_invented():
    rec = _rec(summary="Does a thing.", risk="", when_to_change="")
    text = tooltips.plain_text(tooltips.tooltip_html(rec))
    assert "Effect of changing it" not in text and "When to change it" not in text
    assert "Why this default. Standard default." in text


def test_optimised_is_marked_only_by_the_explicit_flag():
    plain = _rec(summary="s", why_default="Short reads carry little information.")
    assert not tooltips.is_optimised(plain)
    assert "Optimised default." not in tooltips.tooltip_html(plain)
    # Evidence-sounding words alone never mark a record.
    wordy = _rec(summary="s", why_default="Validated on simulated data across three regions.")
    assert not tooltips.is_optimised(wordy) and "Optimised default." not in tooltips.tooltip_html(wordy)
    flagged = _rec(summary="s", why_default="Short reads carry little information.", optimised=True)
    assert tooltips.is_optimised(flagged) and "Optimised default." in tooltips.tooltip_html(flagged)
    opt_in = _rec(summary="s", why_default="Validated.", status="opt-in", optimised=True)
    assert not tooltips.is_optimised(opt_in)                      # only a validated default can be optimised


EXPECTED_OPTIMISED = {
    "last-m", "damage-mode", "composite-version", "min-composite-authenticity", "uniqweight",
    "config.assignment.entropy_pullup_skip_single_genus_named_only", "config.assignment.outside_best_hit_floor",
    "config.assignment.outside_best_hit_floor_min_score_margin", "config.damage.ancient_damage_threshold",
    "config.summary.windows_capped_composite_gate", "config.summary.windows_capped_composite_min_support_fraction",
    "config.summary.windows_capped_composite_unranked",
    "min-composite-authenticity-v2", "min-composite-authenticity-v2-leaf",
    "config.assignment.assignment_package_b", "config.assignment.em_lineage_prior_rank_ceiling",
    "config.assignment.entropy_pullup_enabled", "config.assignment.unranked_threshold_lookdown_enabled",
    "config.assignment.unranked_threshold_lookdown_max_pullup_rescues", "windows-rank-promote-threshold",
}


def test_optimised_catalogue_records_are_exactly_the_verified_set(cat):
    assert {r.id for r in cat.records if tooltips.is_optimised(r)} == EXPECTED_OPTIMISED
    for wrong in ("simulation", "simulation-ground-truth-manifest", "simulation-metadata", "simulation-nt-index",
                  "config", "min-direct-reads", "mode"):
        assert not tooltips.is_optimised(cat.find(wrong)), wrong


def test_status_lines_explain_non_validated_settings():
    rec = _rec(summary="s", status="experimental")
    assert "Experimental" in tooltips.plain_text(tooltips.tooltip_html(rec))
    rec = _rec(summary="s", status="provisional", why_default="Fillet's default.")
    assert "Fillet's default" in tooltips.plain_text(tooltips.tooltip_html(rec))


def test_html_is_escaped_and_width_limited():
    rec = _rec(summary="<script>alert(1)</script> & more", label="A <b>")
    html_text = tooltips.tooltip_html(rec)
    assert "<script" not in html_text and "&lt;script&gt;" in html_text
    assert "max-width: %dpx" % tooltips.MAX_WIDTH_PX in html_text


def test_config_only_record_without_text_gets_a_what_part():
    rec = _rec(label="Weight: bitscore", config={"section": "weights", "key": "bitscore", "comment": ""})
    text = tooltips.plain_text(tooltips.tooltip_html(rec))
    assert "What it does." in text and "[weights]" in text


def test_tooltip_from_parts_requires_what_and_has_no_standard_default():
    with pytest.raises(ValueError):
        tooltips.tooltip_from_parts("T", "")
    text = tooltips.plain_text(tooltips.tooltip_from_parts("Button", "Does it."))
    assert "Why this default" not in text
    full = tooltips.plain_text(tooltips.tooltip_from_parts("Button", "Does it.", "Why.", "Effect.", "When."))
    assert full.count(".") >= 8 and "When to change it. When." in full


def test_with_note_appends_a_paragraph():
    html_text = tooltips.tooltip_from_parts("T", "What.")
    noted = tooltips.with_note(html_text, "Allowed values", "1 to 5")
    assert noted.endswith("</div>") and "Allowed values." in tooltips.plain_text(noted)
    assert tooltips.with_note(html_text, "X", "") == html_text


def test_every_catalogue_record_has_a_what_part(cat):
    missing = [r.id for r in cat.records if not tooltips.parts_of(r).what]
    assert not missing


def test_every_record_renders_with_the_max_width_wrapper(cat):
    for rec in cat.records:
        html_text = tooltips.tooltip_html(rec)
        assert html_text.startswith("<div style='max-width:") and tooltips.has_what(html_text), rec.id


def test_coverage_counts_add_up(cat):
    cov = tooltips.coverage(cat.records)
    assert cov["all_four"] + cov["some"] + cov["none"] == len(cat.records)
    assert cov["none"] == 0
    assert cov["all_four"] >= 100
    assert all(rid and missing for rid, missing in cov["gaps"])


def test_gap_table_lists_each_gap_record_once(cat):
    table = tooltips.gap_table(cat.records)
    rows = [line for line in table.splitlines()[2:]]
    assert len(rows) == len(tooltips.coverage(cat.records)["gaps"])
    assert table.splitlines()[0].startswith("| option | label")


def test_known_optimised_examples(cat):
    assert tooltips.is_optimised(cat.find("config.damage.ancient_damage_threshold"))
    assert not tooltips.is_optimised(cat.find("min-kraken-unique-kmers"))     # provisional


def test_control_texts_have_what_and_wildcards_match():
    assert tooltips.has_what(controltips.tooltip_for("key-decisions", "Set on Samples ->"))
    assert tooltips.has_what(controltips.tooltip_for("mode", "Single sample"))
    assert controltips.tooltip_for("mode", "Nothing registered under this caption") == ""
    assert tooltips.has_what(controltips.tooltip_for("review", "section header"))
    site = tooltips.plain_text(controltips.tooltip_for("site", "Latitude"))
    assert "latitude of the site" in site and "Why this default." in site
