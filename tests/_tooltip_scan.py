"""Static scan of tooltip string literals passed to ``setToolTip`` / ``setTabToolTip`` / ``setItemToolTip`` ...
(helper for test_tooltip_length_cap and for ad-hoc audits).  f-string placeholders count as 12 characters."""
from __future__ import annotations

import ast
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

SRC = Path(__file__).resolve().parents[1] / "src" / "fillet"
NAMES = ("setToolTip", "setTabToolTip", "setItemToolTip", "setStatusTip")


def _text(node: ast.AST, consts: Dict[str, str]) -> Optional[str]:
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.JoinedStr):
        out = []
        for v in node.values:
            if isinstance(v, ast.Constant):
                out.append(str(v.value))
            else:
                out.append("x" * 12)
        return "".join(out)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        a, b = _text(node.left, consts), _text(node.right, consts)
        if a is not None and b is not None:
            return a + b
        return None
    if isinstance(node, ast.Name) and node.id in consts:
        return consts[node.id]
    return None


def visible_len(s: str) -> int:
    """Length of the text a reader sees (HTML tags removed)."""
    import re
    return len(re.sub(r"<[^>]+>", "", s).replace("&nbsp;", " "))


def scan(root: Path = SRC) -> Iterator[Tuple[str, int, str]]:
    for path in sorted(root.rglob("*.py")):
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError):
            continue
        consts: Dict[str, str] = {}
        for n in ast.walk(tree):
            if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                t = _text(n.value, consts)
                if t is not None:
                    consts[n.targets[0].id] = t
        for n in ast.walk(tree):
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr in NAMES and n.args:
                t = _text(n.args[-1], consts)
                if t is not None:
                    yield str(path.relative_to(root)), n.lineno, t


def long_ones(cap: int, root: Path = SRC) -> List[Tuple[str, int, int]]:
    return [(f, ln, visible_len(t)) for f, ln, t in scan(root) if visible_len(t) > cap]
