"""Reading the batch sheet for page summaries (no Qt): the table (columns and rows as text) of the sheet a run will use.

The Plausibility and Key decisions pages show counts taken from the sheet (libraries with coordinates, controls, missing
UDG treatment). The sheet may be an edited in-memory table or a file on disk; reading the file touches the disk, so call
:func:`table_for` from a worker.
"""
from __future__ import annotations

import os
from typing import List, Optional, Tuple

Table = Tuple[List[str], List[List[str]]]


def snapshot(sheet: Optional[object]) -> Optional[Table]:
    """Copy of an in-memory ``Sheet`` (columns, rows) so a worker can read it while the GUI keeps editing; None for no sheet."""
    if sheet is None:
        return None
    columns = list(getattr(sheet, "columns", []) or [])
    rows = [list(r) for r in getattr(sheet, "rows", []) or []]
    return columns, rows


def table_for(path: Optional[str], edited: Optional[Table] = None) -> Optional[Table]:
    """The sheet table to summarise: the edited copy when there is one, else the file at *path* (None when unreadable)."""
    if edited is not None:
        return edited
    if not path:
        return None
    real = os.path.expanduser(str(path))
    if not os.path.isfile(real):
        return None
    try:
        from .emit import read_sheet
        sheet = read_sheet(real)
    except Exception:                                   # noqa: BLE001 - a bad sheet is reported by the validator, not here
        return None
    return list(sheet.columns), [list(r) for r in sheet.rows]


def facts_for(table: Optional[Table]) -> Optional[dict]:
    """Everything the two pages need from a sheet table, or None when there is no table."""
    if table is None:
        return None
    from . import keydecisions, plausmodel
    columns, rows = table
    out = dict(keydecisions.sheet_facts(columns, rows))
    cov = plausmodel.coverage(columns, rows)
    out["with_coordinates"] = cov.with_coordinates
    out["with_age"] = cov.with_age
    return out
