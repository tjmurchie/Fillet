"""Minimal TOML 1.0 writer for the value types the wizard emits.

Supported values: str, int, float (including inf and nan), bool, datetime, date, time, lists
(of scalars, lists or tables) and nested mappings. Mappings become ``[table]`` sections unless
their path is listed in ``inline``, in which case they are written as inline tables. Inside
lists, mappings are always inline tables. ``None`` is rejected because TOML has no null.

Key order follows insertion order, except that plain values are written before sub-tables of
the same table, as the TOML grammar requires.
"""
from __future__ import annotations

import datetime as _dt
import math
import re
from typing import Any, Collection, Iterable, List, Mapping, Optional, Sequence, Tuple

Path = Tuple[str, ...]

_BARE_KEY = re.compile(r"^[A-Za-z0-9_-]+$")
_ESCAPES = {
    "\\": "\\\\",
    '"': '\\"',
    "\b": "\\b",
    "\t": "\\t",
    "\n": "\\n",
    "\f": "\\f",
    "\r": "\\r",
}


def quote_string(value: str) -> str:
    """Return *value* as a TOML basic string literal."""
    out: List[str] = []
    for ch in value:
        if ch in _ESCAPES:
            out.append(_ESCAPES[ch])
        elif ord(ch) < 0x20 or ord(ch) == 0x7F:
            out.append("\\u%04X" % ord(ch))
        else:
            out.append(ch)
    return '"' + "".join(out) + '"'


def format_key(key: str) -> str:
    """Return *key* as a bare key when legal, otherwise as a quoted key."""
    if not isinstance(key, str):
        raise TypeError("TOML keys must be strings, got %r" % (key,))
    if _BARE_KEY.match(key):
        return key
    return quote_string(key)


def _format_float(value: float) -> str:
    if math.isnan(value):
        return "nan"
    if math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return repr(value)


def format_value(value: Any) -> str:
    """Format a single non-table value (or a list / inline table) on one line."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return _format_float(value)
    if isinstance(value, str):
        return quote_string(value)
    if isinstance(value, (_dt.datetime, _dt.date, _dt.time)):
        return value.isoformat()
    if isinstance(value, Mapping):
        return _format_inline_table(value)
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(format_value(v) for v in value) + "]"
    raise TypeError("cannot write %s to TOML: %r" % (type(value).__name__, value))


def _format_inline_table(mapping: Mapping[str, Any]) -> str:
    if not mapping:
        return "{}"
    parts = ["%s = %s" % (format_key(k), format_value(v)) for k, v in mapping.items()]
    return "{ " + ", ".join(parts) + " }"


def _comment_lines(text: str) -> List[str]:
    return [("# " + line).rstrip() for line in text.splitlines()] or ["#"]


def _dotted(path: Sequence[str]) -> str:
    return ".".join(format_key(p) for p in path)


def _is_table(value: Any, path: Path, inline: Collection[Path]) -> bool:
    return isinstance(value, Mapping) and path not in inline


def _emit_table(
    out: List[str],
    mapping: Mapping[str, Any],
    path: Path,
    inline: Collection[Path],
    comments: Mapping[Path, str],
) -> None:
    plain = [(k, v) for k, v in mapping.items() if not _is_table(v, path + (k,), inline)]
    tables = [(k, v) for k, v in mapping.items() if _is_table(v, path + (k,), inline)]
    if path and (plain or not tables):
        if out:
            out.append("")
        if path in comments:
            out.extend(_comment_lines(comments[path]))
        out.append("[%s]" % _dotted(path))
    for key, value in plain:
        sub = path + (key,)
        if sub in comments:
            out.extend(_comment_lines(comments[sub]))
        out.append("%s = %s" % (format_key(key), format_value(value)))
    for key, value in tables:
        _emit_table(out, value, path + (key,), inline, comments)


def dumps(
    mapping: Mapping[str, Any],
    *,
    header: Optional[str] = None,
    inline: Iterable[Path] = (),
    comments: Optional[Mapping[Path, str]] = None,
) -> str:
    """Serialise *mapping* as a TOML 1.0 document.

    ``header`` is written as comment lines at the top. ``inline`` is a collection of key paths
    (tuples) whose mappings are written as inline tables. ``comments`` maps a key or table path
    to a comment written on the line(s) above it.
    """
    if not isinstance(mapping, Mapping):
        raise TypeError("dumps() needs a mapping at the top level")
    out: List[str] = []
    if header:
        out.extend(_comment_lines(header))
    _emit_table(out, mapping, (), frozenset(tuple(p) for p in inline), comments or {})
    return "\n".join(out).rstrip("\n") + "\n"
