"""Audit (no Qt): every option's initial wizard value is the Fillet default, and 'Reset' puts it back.

The effective default is read from the live parser and the shipped configuration (``fillet.wizard.defaults``). This test
re-reads those sources independently and compares them with what a fresh wizard row would show.
"""
from __future__ import annotations

import pytest

from fillet.wizard import defaults as D
from fillet.wizard import optionrows as rows
from fillet.wizard import sitegeo
from fillet.wizard.catalogue import PREPARE_WORKFLOWS, RUN_WORKFLOWS, SITE_WORKFLOW, load_catalogue
from fillet.wizard.state import WizardState, values_equal

WORKFLOWS = ("batch", "metagenome", "classify", "prepare-databases", "prepare-site")


@pytest.fixture(scope="module")
def cat():
    return load_catalogue()


def _mismatches(workflow: str, cat):
    table = D.effective_defaults(workflow)
    state = WizardState(workflow=workflow, name="audit")
    out = []
    checked = 0
    for rec in cat.records:
        if rec.scope == "sample" or not rec.applies_to(workflow):
            continue
        checked += 1
        default = table.get(rec.id)
        if default is None:
            out.append((rec.id, "no effective default"))
            continue
        info = rows.row_info(state, rec, table)
        if info.changed:
            out.append((rec.id, "a fresh row reads as changed"))
        if default.source not in ("auto", "runtime") and not values_equal(info.value, default.value):
            out.append((rec.id, "row value %r differs from default %r" % (info.value, default.value)))
        command = workflow if workflow in RUN_WORKFLOWS else (rec.commands[0] if rec.commands else "")
        if rec.cli and not rec.is_bool and default.source in ("argparse", "cli_only") and command:
            dest = rec.dest_for(command)
            live = D.parser_defaults(command)
            if dest and hasattr(live, dest) and getattr(live, dest) != default.value:
                out.append((rec.id, "parser default %r differs from %r" % (getattr(live, dest), default.value)))
            snapshot = rec.argparse_default_for(command)
            if snapshot is not None and snapshot != default.value:
                out.append((rec.id, "catalogue snapshot %r differs from %r" % (snapshot, default.value)))
        toml_default = (rec.config or {}).get("toml_default")
        if toml_default is not None and default.source in ("toml", "argparse", "cli_only") \
                and not values_equal(toml_default, default.value):
            out.append((rec.id, "shipped configuration %r differs from %r" % (toml_default, default.value)))
    return checked, out


@pytest.mark.parametrize("workflow", WORKFLOWS)
def test_every_option_starts_at_its_default(workflow, cat):
    checked, bad = _mismatches(workflow, cat)
    assert checked > 20
    assert not bad, "\n".join("%s: %s" % b for b in bad)


def test_every_applicable_option_has_an_effective_default(cat):
    for workflow in WORKFLOWS:
        table = D.effective_defaults(workflow)
        for rec in cat.records:
            if rec.scope != "sample" and rec.applies_to(workflow):
                assert rec.id in table, (workflow, rec.id)


def _alternative(rec, default):
    """A legal value different from the default (None when the option has no simple alternative)."""
    kind = rows.editor_kind(rec)
    if kind == "bool":
        return not bool(default.value)
    if kind == "choice":
        others = [c for c in rows.effective_choices(rec) or [] if str(c) != str(default.value)]
        return others[0] if others else None
    if kind in ("int", "float"):
        base = default.value if isinstance(default.value, (int, float)) and not isinstance(default.value, bool) else 1
        for candidate in (base + 1, base + 1.0, base * 2 + 1, 1, 2):
            value = int(candidate) if kind == "int" else float(candidate)
            if not values_equal(value, default.value) and rows.validate_value(rec, value) is None:
                return value
    return None


def test_reset_puts_the_default_back_for_every_editable_option(cat):
    table = D.effective_defaults("batch")
    tested = 0
    for rec in cat.records_for("batch", "expert", scope="run"):
        if rec.status == "unwired" or rows.blocked_reason(WizardState(workflow="batch", name="r"), rec):
            continue
        default = table[rec.id]
        alt = _alternative(rec, default)
        if alt is None:
            continue
        state = WizardState(workflow="batch", name="r")
        try:
            assert rows.set_value(state, rec, alt), rec.id
        except (KeyError, ValueError):
            continue
        assert rows.is_changed(state, rec), rec.id
        rows.reset_value(state, rec)
        assert not rows.is_changed(state, rec), rec.id
        assert values_equal(rows.get_value(state, rec), default.value) or default.source in ("auto", "runtime"), rec.id
        # writing the default itself never leaves an override behind
        if default.value is not None and default.source not in ("auto", "runtime"):
            rows.set_value(state, rec, default.value)
            assert not rows.is_changed(state, rec), rec.id
        tested += 1
    assert tested >= 100, tested


def test_site_page_defaults_are_the_catalogue_defaults():
    table = D.effective_defaults(SITE_WORKFLOW)
    assert tuple(table["site.taxa"].value) == tuple(sitegeo.DEFAULT_TAXA)
    assert table["site.precision"].value == "site"
    assert table["site.gbif"].value is True and table["site.palaeo"].value is True


def test_prepare_defaults_cover_every_prepare_record(cat):
    table = D.effective_defaults("prepare-databases")
    for rec in cat.records:
        if rec.scope == "prepare":
            assert rec.id in table
    assert PREPARE_WORKFLOWS
