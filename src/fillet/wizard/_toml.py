"""TOML reading compatibility layer: tomllib on Python 3.11+, tomli on 3.10."""
from __future__ import annotations

from typing import Any, BinaryIO, Dict

try:  # Python 3.11+
    import tomllib as _impl
except ModuleNotFoundError:  # pragma: no cover - exercised only on Python 3.10
    try:
        import tomli as _impl  # type: ignore[no-redef]
    except ModuleNotFoundError as exc:
        raise ImportError(
            "Reading TOML needs Python 3.11 or newer, or the 'tomli' package "
            "on Python 3.10. Install it with: pip install tomli"
        ) from exc

TOMLDecodeError = _impl.TOMLDecodeError


def loads(text: str) -> Dict[str, Any]:
    """Parse a TOML document given as a string."""
    return _impl.loads(text)


def load(fp: BinaryIO) -> Dict[str, Any]:
    """Parse a TOML document from a file object opened in binary mode."""
    return _impl.load(fp)
