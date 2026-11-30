"""Property and unit tests for the wizard TOML writer."""
from __future__ import annotations

import datetime as dt
import math
import random
import string
import tomllib
from pathlib import Path

import pytest

from fillet.wizard import tomlw

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = REPO_ROOT / "src" / "fillet" / "data" / "default_config.toml"


def _same(a, b):
    """Equality that treats nan as equal to nan, recursively."""
    if isinstance(a, float) and isinstance(b, float):
        return (math.isnan(a) and math.isnan(b)) or a == b
    if isinstance(a, dict) and isinstance(b, dict):
        return set(a) == set(b) and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    return type(a) is type(b) and a == b


def _roundtrip(data, **kw):
    text = tomlw.dumps(data, **kw)
    back = tomllib.loads(text)
    assert _same(back, data), text
    return text


def test_scalars():
    data = {
        "s": "plain",
        "i": -42,
        "big": 2 ** 40,
        "f": 0.25,
        "tiny": 1e-05,
        "huge": 1e22,
        "whole": 3.0,
        "t": True,
        "f2": False,
        "inf": math.inf,
        "ninf": -math.inf,
        "nan": math.nan,
    }
    text = _roundtrip(data)
    assert "inf = inf" in text and "nan = nan" in text and "ninf = -inf" in text


def test_string_escaping():
    nasty = 'quote " backslash \\ tab \t newline \n cr \r bell \x07 del \x7f unicode \u00e9\u4e2d end'
    _roundtrip({"k": nasty, "path": "C:\\dir\\file", "empty": ""})


def test_key_quoting():
    data = {"plain-key_1": 1, "needs quote": 2, "dot.key": 3, "": 4, "u\u00e9": 5, 'q"': 6}
    _roundtrip(data)
    assert tomlw.format_key("a-b") == "a-b"
    assert tomlw.format_key("a b") == '"a b"'


def test_datetimes():
    data = {
        "dt": dt.datetime(2026, 11, 11, 16, 40, 0),
        "dt_us": dt.datetime(2026, 11, 11, 16, 40, 0, 123456),
        "dt_tz": dt.datetime(2026, 11, 11, 16, 40, 0, tzinfo=dt.timezone.utc),
        "d": dt.date(2026, 11, 11),
        "t": dt.time(1, 2, 3),
    }
    _roundtrip(data)


def test_lists_and_nested_lists():
    data = {"a": [], "b": [1, 2, 3], "c": ["x", "y"], "d": [[1, 2], [3]], "e": [1, "two", 3.0], "f": [{"k": 1}, {}]}
    _roundtrip(data)


def test_tables_nested_and_ordering():
    data = {
        "top": 1,
        "a": {"x": 1, "sub": {"y": 2}, "z": 3},
        "b": {},
        "c": {"d": {"e": {"f": 1}}},
    }
    text = _roundtrip(data)
    # plain values of a table are written before its sub-table, whatever the insertion order
    assert text.index("z = 3") < text.index("[a.sub]")
    assert text.index("top = 1") < text.index("[a]")


def test_key_order_is_insertion_order():
    data = {"zeta": 1, "alpha": 2, "mid": {"b": 1, "a": 2}}
    text = tomlw.dumps(data)
    assert text.index("zeta") < text.index("alpha")
    assert "\nb = 1\na = 2\n" in text
    assert list(tomllib.loads(text)["mid"]) == ["b", "a"]


def test_inline_paths_and_empty_inline():
    data = {"launch": {"env": {}, "n": 1}, "provenance": {"db_dates": {"a": "x", "b": "y"}}}
    text = _roundtrip(data, inline=[("launch", "env"), ("provenance", "db_dates")])
    assert "env = {}" in text
    assert 'db_dates = { a = "x", b = "y" }' in text
    assert "[launch.env]" not in text


def test_header_and_comments():
    data = {"a": {"x": 1}, "b": 2}
    text = tomlw.dumps(data, header="line one\nline two", comments={("a",): "about a", ("b",): "about b"})
    assert text.startswith("# line one\n# line two\n")
    assert "# about a\n[a]" in text and "# about b\nb = 2" in text or "# about b" in text
    assert tomllib.loads(text) == data


def test_rejects_none_and_non_string_keys():
    with pytest.raises(TypeError):
        tomlw.dumps({"a": None})
    with pytest.raises(TypeError):
        tomlw.dumps({1: "x"})
    with pytest.raises(TypeError):
        tomlw.dumps({"a": object()})


def test_ends_with_single_newline():
    assert tomlw.dumps({"a": 1}).endswith("a = 1\n")
    assert not tomlw.dumps({"a": 1}).endswith("\n\n")


def _rand_key(rng):
    alphabet = string.ascii_letters + string.digits + "_- ."
    return "".join(rng.choice(alphabet) for _ in range(rng.randint(1, 8)))


def _rand_scalar(rng):
    kind = rng.randrange(6)
    if kind == 0:
        return rng.randint(-10 ** 9, 10 ** 9)
    if kind == 1:
        return rng.choice([0.0, 1.5, -2.25, 1e-9, 12345.678, 1e300])
    if kind == 2:
        return rng.random() < 0.5
    if kind == 3:
        return "".join(rng.choice(string.printable + "\u00e9\u4e2d") for _ in range(rng.randint(0, 12)))
    if kind == 4:
        return dt.date(2000 + rng.randint(0, 50), rng.randint(1, 12), rng.randint(1, 28))
    return dt.datetime(2020, 1, 1, rng.randint(0, 23), rng.randint(0, 59), rng.randint(0, 59))


def _rand_value(rng, depth):
    kind = rng.randrange(4 if depth < 3 else 1)
    if kind == 0:
        return _rand_scalar(rng)
    if kind == 1:
        return [_rand_scalar(rng) for _ in range(rng.randint(0, 4))]
    return {_rand_key(rng): _rand_value(rng, depth + 1) for _ in range(rng.randint(0, 4))}


@pytest.mark.parametrize("seed", range(40))
def test_random_structures_roundtrip(seed):
    rng = random.Random(seed)
    data = {_rand_key(rng): _rand_value(rng, 0) for _ in range(rng.randint(1, 6))}
    text = tomlw.dumps(data)
    back = tomllib.loads(text)
    assert _same(_normalise(back), _normalise(data)), text


def _normalise(value):
    """Sort-insensitive comparison helper: tables may reorder plain keys before sub-tables."""
    if isinstance(value, dict):
        return {k: _normalise(v) for k, v in sorted(value.items())}
    if isinstance(value, list):
        return [_normalise(v) for v in value]
    return value


def test_default_config_roundtrip():
    with open(DEFAULT_CONFIG, "rb") as fh:
        loaded = tomllib.load(fh)
    text = tomlw.dumps(loaded)
    assert _same(_normalise(tomllib.loads(text)), _normalise(loaded))
    # idempotent: dumping what we loaded from our own output is stable
    assert tomlw.dumps(tomllib.loads(text)) == text
