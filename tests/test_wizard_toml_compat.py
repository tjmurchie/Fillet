"""The wizard TOML compatibility layer loads the shipped defaults and the fixtures."""
from __future__ import annotations

import hashlib
import io
from pathlib import Path

import pytest

from fillet.wizard import _toml

DEFAULT_CONFIG = Path(__file__).resolve().parents[1] / "src" / "fillet" / "data" / "default_config.toml"
FIXTURES = Path(__file__).resolve().parent / "fixtures" / "wizard"


def test_load_default_config():
    with open(DEFAULT_CONFIG, "rb") as fh:
        cfg = _toml.load(fh)
    for section in ("hit_filters", "weights", "assignment", "summary", "damage", "viewer"):
        assert section in cfg
    assert cfg["hit_filters"]["min_bitscore"] == 40.0
    assert "recovery" in cfg["damage"]


def test_loads_matches_load():
    data = DEFAULT_CONFIG.read_bytes()
    with open(DEFAULT_CONFIG, "rb") as fh:
        via_load = _toml.load(fh)
    assert _toml.loads(data.decode("utf-8")) == via_load
    assert _toml.load(io.BytesIO(data)) == via_load


def test_load_leafguard_fixture():
    with open(FIXTURES / "leafguard.toml", "rb") as fh:
        cfg = _toml.load(fh)
    assert isinstance(cfg, dict) and cfg


def test_decode_error_is_exposed():
    with pytest.raises(_toml.TOMLDecodeError):
        _toml.loads("this is = = not toml")


def test_default_config_hash_matches_baseline():
    expected = (FIXTURES / "default_config_sha256.txt").read_text(encoding="utf-8").strip()
    assert hashlib.sha256(DEFAULT_CONFIG.read_bytes()).hexdigest() == expected
