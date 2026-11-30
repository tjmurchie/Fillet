from __future__ import annotations

from importlib import resources
from pathlib import Path
from typing import Any, Dict

try:
    import tomllib
except ModuleNotFoundError:     # Python 3.10
    import tomli as tomllib


def _load_toml(path: str | Path) -> Dict[str, Any]:
    with open(path, "rb") as fh:
        return tomllib.load(fh)


def _merge(a: Dict[str, Any], b: Dict[str, Any]) -> Dict[str, Any]:
    out = dict(a)
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


def default_config() -> Dict[str, Any]:
    with resources.files("fillet.data").joinpath("default_config.toml").open("rb") as fh:
        return tomllib.load(fh)


def load_config(path: str | Path | None = None) -> Dict[str, Any]:
    cfg = default_config()
    if path:
        cfg = _merge(cfg, _load_toml(path))
    return cfg
