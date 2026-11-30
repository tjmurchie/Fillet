"""Qt-free display helpers behind the registry panel: set labels, skew lines, the recorded-choice text, scan splitting."""
from __future__ import annotations

import pytest

from fillet import dbregistry as R
from fillet.wizard import dbchoice
from fillet.wizard.state import WizardState

from dbregistry_support import make_kraken, make_nt, make_taxonomy


@pytest.fixture
def registry(tmp_path, monkeypatch):
    monkeypatch.setenv(R.ENV_VAR, str(tmp_path / "cfg" / "databases.json"))
    root = tmp_path / "dbs"
    tax = make_taxonomy(root, "2026-06-11", dump_date="2026-06-12")
    make_nt(root, "2026-06-11")
    make_nt(root, "2026-07-20", manifest_date="2026-07-20")
    make_kraken(root, "KrakenUniq-RefKingKeep_NT2026-07-20", "2026-07-20", tax)
    R.register_scan(R.scan([str(root)]))
    return R.load()


def test_skew_text_levels_are_never_errors():
    assert dbchoice.skew_text(None) == ("none", "The dates of this set agree.")
    assert dbchoice.skew_text(R.Skew())[0] == "none"
    level, text = dbchoice.skew_text(R.Skew(level="info", messages=["date skew, recorded in the Kraken build manifest: x"]))
    assert level == "info" and text.startswith("Note: date skew")
    level, text = dbchoice.skew_text(R.Skew(level="warning", messages=["unrecorded date skew: x"]))
    assert level == "warning" and text.startswith("Check the dates: unrecorded date skew")
    assert dbchoice.skew_text(R.Skew(level="info"))[1] == "Note: the dates differ"


def test_combination_labels_carry_a_skew_mark(registry):
    combos = dbchoice.propose(registry)
    v1 = next(c for c in combos if c.kraken)
    assert v1.skew.level == "info"
    assert dbchoice.combination_label(v1) == v1.label + " (date skew noted)"
    plain = next(c for c in combos if not c.kraken and c.skew.level == "none")
    assert dbchoice.combination_label(plain) == plain.label
    assert dbchoice.combination_label(R.Combination()) == "empty set"
    warn = R.Combination(skew=R.Skew(level="warning"))
    assert dbchoice.combination_label(warn).endswith("(check the dates)")


def test_describe_choice_reads_the_provenance_block(registry):
    sel = dbchoice.select(registry, nt="nt-2026-07-20", taxonomy="tax-2026-06-11", kraken="kraken-NT2026-07-20")
    text = dbchoice.describe_choice(sel.provenance)
    assert text.startswith("Chosen from the registry: NT nt-2026-07-20 (snapshot 2026-07-20), taxonomy tax-2026-06-11 (2026-06-12)")
    assert "screening database kraken-NT2026-07-20" in text and text.endswith("[date skew recorded]")
    assert dbchoice.describe_choice(None) == "" and dbchoice.describe_choice({}) == ""
    assert dbchoice.describe_choice({"skew_level": "warning"}) == ""
    assert "dates need a check" in dbchoice.describe_choice({"nt_id": "a", "skew_level": "warning"})


def test_apply_and_clear_choice_round_trip_the_description(registry):
    state = WizardState(workflow="batch", name="b")
    sel = dbchoice.select(registry, nt="nt-2026-07-20", taxonomy="tax-2026-06-11")
    assert dbchoice.apply_selection(state, sel) == []
    assert dbchoice.describe_choice(state.provenance.get("db_choice")).startswith("Chosen from the registry")
    dbchoice.clear_choice(state)
    assert dbchoice.describe_choice(state.provenance.get("db_choice")) == ""


def test_split_found_separates_new_from_registered_without_writing(tmp_path, registry):
    root = tmp_path / "more"
    make_nt(root, "2026-08-30", manifest_date="2026-08-30")
    found = R.scan([str(tmp_path / "dbs"), str(root)])
    before = R.load()
    new, known = dbchoice.split_found(found, before)
    assert [e.kind for e in new] == ["nt_blast"] and new[0].path.endswith("2026-08-30")
    assert len(known) == len(before.entries)
    assert R.load().entries == before.entries              # splitting never registers anything


def test_empty_or_unreadable_registry_gives_empty_views(tmp_path, monkeypatch):
    monkeypatch.setenv(R.ENV_VAR, str(tmp_path / "cfg" / "databases.json"))
    assert dbchoice.registry_view(R.load()) == [] and dbchoice.propose(R.load()) == []
    bad = tmp_path / "bad.json"
    bad.write_text("{not json", encoding="utf-8")
    reg = R.load(str(bad))
    assert reg.corrupt and dbchoice.registry_view(reg) == [] and dbchoice.propose(reg) == []
