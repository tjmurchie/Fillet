"""WizardState: default-dropping option storage and thread intent."""
from __future__ import annotations

import pytest

from fillet.wizard import state as st
from fillet.wizard.state import WizardState


def test_set_option_drops_values_equal_to_default():
    s = WizardState(workflow="batch")
    assert s.set_option("ref-mode", "full") is True
    assert s.options == {"ref-mode": "full"}
    assert s.set_option("ref-mode", "organelles-prokaryotes") is False      # back to the default
    assert s.options == {}
    assert s.set_option("min-bitscore", 40) is False                         # int equals float default 40.0
    assert s.set_option("min-bitscore", 41.5) is True and s.is_changed("min-bitscore")


def test_bool_equality_is_strict():
    s = WizardState(workflow="batch")
    assert s.set_option("viewer", True) is False
    assert s.set_option("viewer", False) is True
    assert s.set_option("viewer", 1) is True            # 1 is not the boolean concept True
    assert s.get_option("viewer") == 1


def test_none_removes_and_unknown_id_raises():
    s = WizardState(workflow="batch")
    s.set_option("ref-mode", "full")
    assert s.set_option("ref-mode", None) is False and s.options == {}
    with pytest.raises(KeyError):
        s.set_option("no-such-option", 1)
    with pytest.raises(KeyError):
        s.set_option("sheet.sample_id", "x")


def test_get_option_and_reset():
    s = WizardState(workflow="batch")
    assert s.get_option("ref-mode") == "organelles-prokaryotes"
    s.set_option("ref-mode", "full")
    assert s.get_option("ref-mode") == "full"
    s.reset_option("ref-mode")
    assert s.get_option("ref-mode") == "organelles-prokaryotes" and not s.is_changed("ref-mode")


def test_auto_default_options_keep_any_value():
    s = WizardState(workflow="batch")
    assert s.default_of("kraken-db").source == "auto"
    assert s.set_option("kraken-db", "/db/kraken") is True
    assert s.get_option("kraken-db") == "/db/kraken"


def test_changed_options_in_catalogue_order():
    s = WizardState(workflow="batch")
    s.set_option("min-bitscore", 50.0)
    s.set_option("ref-mode", "full")
    s.set_option("kraken-db", "/k")
    cat = s.catalogue
    order = [cat.get(k).id for k in s.changed_options()]
    assert order == sorted(order, key=lambda k: [r.id for r in cat.records].index(k))
    assert set(order) == {"min-bitscore", "ref-mode", "kraken-db"}


def test_pinned_values_equal_to_default_are_kept():
    s = WizardState(workflow="batch", launch={"pin": ["ref-mode"]})
    assert s.set_option("ref-mode", "organelles-prokaryotes") is True
    assert s.options == {"ref-mode": "organelles-prokaryotes"}


def test_mode_change_and_normalize():
    s = WizardState(workflow="classify")
    s.set_option("min-bitscore", 41.0)
    s.options["min-bitscore"] = 40.0        # simulate a stale stored value
    assert s.normalize() == 1 and s.options == {}


def test_set_config_drops_defaults_and_routes_flagged_keys():
    s = WizardState(workflow="batch")
    default = s.get_config("assignment", "outside_best_hit_floor_min_score_margin")
    assert s.set_config("assignment", "outside_best_hit_floor_min_score_margin", default) is False
    assert s.config_overrides == {}
    assert s.set_config("assignment", "outside_best_hit_floor_min_score_margin", default + 1) is True
    assert s.config_overrides == {"assignment": {"outside_best_hit_floor_min_score_margin": default + 1}}
    assert s.set_config("assignment", "outside_best_hit_floor_min_score_margin", default) is False
    assert s.config_overrides == {}
    # hit_filters.min_bitscore has a flag, so it becomes an option and never a config override
    assert s.set_config("hit_filters", "min_bitscore", 55.0) is True
    assert s.options == {"min-bitscore": 55.0} and s.config_overrides == {}
    assert s.get_config("hit_filters", "min_bitscore") == 55.0
    with pytest.raises(KeyError):
        s.set_config("summary", "no_such_key", 1)


def test_reset_all():
    s = WizardState(workflow="batch")
    s.set_option("ref-mode", "full")
    s.set_config("assignment", "outside_best_hit_floor_min_score_margin", 99.0)
    s.reset_all()
    assert s.options == {} and s.config_overrides == {}


# ------------------------------------------------------------------ thread intent

@pytest.mark.parametrize("raw,expected", [
    (None, "auto"), ("auto", "auto"), (" AUTO ", "auto"), ("", "auto"),
    ("60%", "60%"), (" 60 % ", "60%"), ("100%", "100%"), ("1%", "1%"),
    (8, 8), ("8", 8), (8.0, 8), (48, 48),
])
def test_parse_threads_valid(raw, expected):
    assert st.parse_threads(raw) == expected


@pytest.mark.parametrize("raw", [0, -1, "0", "0%", "101%", "abc", "6.5", 2.5, True, "-3", "%"])
def test_parse_threads_invalid(raw):
    with pytest.raises(ValueError):
        st.parse_threads(raw)


def test_resolve_threads():
    assert st.resolve_threads("auto", 128) is None
    assert st.resolve_threads("60%", 100) == 60
    assert st.resolve_threads("1%", 10) == 1             # never zero
    assert st.resolve_threads(12, 100) == 12


def test_thread_warnings():
    assert st.thread_warnings(8, cpu_count=100) == []
    assert st.thread_warnings("80%", cpu_count=100) == []
    assert "more than 80%" in st.thread_warnings(90, cpu_count=100)[0]
    assert st.thread_warnings("auto", cpu_count=4) == []


def test_threads_option_stores_intent_not_default():
    s = WizardState(workflow="batch")
    assert s.set_option("threads", "auto") is False and s.options == {}
    assert s.set_option("threads", "60%") is True and s.options["threads"] == "60%"
    assert s.set_option("threads", "48") is True and s.options["threads"] == 48
    with pytest.raises(ValueError):
        s.set_option("threads", "many")
    assert s.options["threads"] == 48                    # failed set leaves the old value
    assert s.set_option("threads", None) is False and "threads" not in s.options


def test_values_equal():
    assert st.values_equal(5, 5.0)
    assert not st.values_equal(True, 1)
    assert st.values_equal([1, 2], (1, 2))
    assert not st.values_equal([1, 2], [1, 3])
