"""Researcher review sheet for ambiguous ecological-plausibility treatment.

Fillet never re-ranks taxa on ambiguous plausibility evidence (domesticates, taxa with
modern-only GBIF records that conflict with the fossil record, taxa with very few records,
pollen-only support, captive/cultivated-prone clades, implausible verdicts). Those cases are
annotated on every :class:`~fillet.relic_lca.TaxonSummary` (``plausibility_category`` /
``plausibility_review``) and listed in ``<prefix>.plausibility_review.tsv`` (plus a
best-effort ``.xlsx`` twin when openpyxl is importable) so a researcher can review them.

The sheet is also an input: fill ``researcher_decision`` (``support`` or blank/``neutral``) and
optionally ``plausible_from_ka_BP``, then pass the file back with ``--plausible-taxa``
(:func:`fillet.palaeo_geo.load_plausible_taxa` reads this layout, TSV or XLSX). Decisions take
effect when the plausibility table is rebuilt (neutral rows lost their GBIF tier at build
time). ``researcher_decision=penalise`` is recognised but rejected in this version.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence

REVIEW_COLUMNS: List[str] = [
    "taxon", "taxid", "category", "why_flagged", "evidence", "sample_age_years", "reads", "tier",
    "researcher_decision", "plausible_from_ka_BP", "note",
]
DECISIONS_OFFERED = ("neutral", "support")

_WHY_TEXT = {
    "domesticate_neutral": "domesticate/crop/introduced: neutral by design (not boosted, not penalised)",
    "gbif_palaeo_conflict": "modern records conflict with fossil absence: probably introduced; neutral",
    "few_observations": "fewer modern GBIF records than the minimum; neutral",
    "pollen_capped": "support rests on pollen only; tier capped",
    "captive_prone_neutral": "zoo/aviary/garden-prone clade: modern GBIF/pollen support capped neutral",
    "implausible": "fossil record places the taxon far away; down-weighted (implausible)",
}


def site_age_years(regional_taxa_path: Optional[str | Path]) -> Optional[float]:
    """Sample age recorded in the table's ``.provenance.json`` companion, if present."""
    if not regional_taxa_path:
        return None
    p = Path(regional_taxa_path)
    prov = p.with_name(p.stem + ".provenance.json")
    try:
        with open(prov, encoding="utf-8") as fh:
            return float(json.load(fh)["site"]["age_years"])
    except (OSError, ValueError, KeyError, TypeError):
        return None


def _is_neutral_category(cat: str) -> bool:
    return (cat in ("neutral_never_implausible", "neutral_captive_prone")
            or cat.startswith("neutral_capped_"))


def _evidence(row: Dict[str, str]) -> str:
    """Evidence text. Neutral-by-design rows (never-listed, captive-prone, capped fossil)
    carry GBIF counts / a region of the native tier, which is not what the row rests on, so
    those are left out; a capped fossil row keeps its palaeo evidence."""
    cat = str(row.get("plausibility_category") or "").strip().lower()
    neutral = _is_neutral_category(cat)
    gbif_sourced = str(row.get("plausibility_source") or "").strip().lower().startswith("gbif")
    parts = []
    for label, key in (("region", "region"), ("gbif", "gbif_occurrences"),
                       ("palaeo_min_km", "palaeo_min_km"), ("palaeo_far_cells", "palaeo_far_cells"),
                       ("evidence_basis", "evidence_basis")):
        if neutral and (key == "gbif_occurrences" or (key == "region" and gbif_sourced)):
            continue
        val = str(row.get(key) or "").strip()
        if val:
            parts.append(f"{label}={val}")
    if neutral and gbif_sourced and not parts:
        parts.append("modern GBIF observations only")
    return "; ".join(parts)


def build_review_rows(
    summaries: Iterable[Any],
    regional_taxa: Optional[Dict[str, Dict[str, str]]],
    taxonomy: Any,
    sample_age_years: Optional[float] = None,
    min_tier: Optional[str] = None,
) -> List[Dict[str, str]]:
    """One row per flagged taxon present in the run (aggregated over samples). *min_tier* is
    the configured ``[summary] eco_support_min_tier`` (the default tier when omitted), so the
    category and evidence shown agree with the taxon summary."""
    from .relic_lca import _normalise_eco_min_tier, _regional_deciding_row

    tier = _normalise_eco_min_tier(min_tier)

    agg: Dict[str, Dict[str, Any]] = {}
    for s in summaries:
        flag = getattr(s, "plausibility_review", "")
        if not flag:
            continue
        a = agg.setdefault(str(s.taxid), {"name": s.name, "flag": flag, "reads": 0, "tiers": []})
        a["reads"] += int(getattr(s, "cumulative_hard_reads", 0) or 0)
        a["tiers"].append(int(getattr(s, "authenticity_tier", 0) or 0))
    age_years = None if not sample_age_years else float(sample_age_years)
    rows: List[Dict[str, str]] = []
    for taxid in sorted(agg, key=lambda t: (agg[t]["name"].lower(), t)):
        a = agg[taxid]
        reg = _regional_deciding_row(taxid, taxonomy, regional_taxa, tier) or {}
        why = a["flag"]
        if why == "domesticate_neutral" and age_years:
            why += ";age_dependent"
        # best (smallest) real evidence tier 1..5; flagged is 0 (c5/legacy files) or 6 (c6) and is only reported when nothing better exists
        nonzero = [t for t in a["tiers"] if 0 < t < 6] or [t for t in a["tiers"] if t > 0]
        rows.append({
            "taxon": a["name"], "taxid": taxid,
            "category": str(reg.get("plausibility_category") or ""),
            "why_flagged": why, "evidence": _evidence(reg),
            "sample_age_years": "" if age_years is None else f"{age_years:g}",
            "reads": str(a["reads"]),
            "tier": str(min(nonzero) if nonzero else 0),
            "researcher_decision": "", "plausible_from_ka_BP": "", "note": "",
        })
    return rows


def _write_xlsx(path: Path, rows: Sequence[Dict[str, str]]) -> Optional[Path]:
    try:
        from openpyxl import Workbook
        from openpyxl.worksheet.datavalidation import DataValidation
    except Exception:
        return None
    wb = Workbook()
    ws = wb.active
    ws.title = "review"
    ws.append(REVIEW_COLUMNS)
    for r in rows:
        ws.append([r.get(c, "") for c in REVIEW_COLUMNS])
    ws.freeze_panes = "A2"
    if rows:
        col = REVIEW_COLUMNS.index("researcher_decision") + 1
        letter = ws.cell(row=1, column=col).column_letter
        dv = DataValidation(type="list", formula1='"' + ",".join(DECISIONS_OFFERED) + '"',
                            allow_blank=True)
        ws.add_data_validation(dv)
        dv.add(f"{letter}2:{letter}{len(rows) + 1}")
    readme = wb.create_sheet("README")
    for line in (
        "Plausibility review sheet. Fill researcher_decision: support (declare the taxon plausible "
        "here) or leave blank/neutral (keep the neutral treatment).",
        "Optional plausible_from_ka_BP: support only for samples no older than that many ka BP.",
        "researcher_decision=penalise is not supported in this version and is rejected on load.",
        "Pass the file back with --plausible-taxa FILE; decisions take effect when the plausibility "
        "table is rebuilt.",
    ):
        readme.append([line])
    wb.save(path)
    return path


def write_review_sheet(tsv_path: str | Path, rows: Sequence[Dict[str, str]]) -> List[Path]:
    """Write the review TSV (and a best-effort XLSX twin). Returns the paths written;
    nothing is written when *rows* is empty."""
    if not rows:
        return []
    p = Path(tsv_path)
    with open(p, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(REVIEW_COLUMNS)
        for r in rows:
            w.writerow([r.get(c, "") for c in REVIEW_COLUMNS])
    out = [p]
    try:
        x = _write_xlsx(p.with_suffix(".xlsx"), rows)
    except Exception:  # best effort: the TSV is canonical
        x = None
    if x is not None:
        out.append(x)
    return out
