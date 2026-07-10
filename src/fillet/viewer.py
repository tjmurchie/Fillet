from __future__ import annotations

from importlib import resources
from pathlib import Path
from typing import Dict, List, Optional, Set
import json

from .relic_lca import ReadAssignment, TaxonSummary
from .taxonomy import Taxonomy


def _blank_metrics() -> Dict[str, object]:
    return {
        "hard_reads": 0,
        "weighted_reads": 0.0,
        "mean_posterior": 0.0,
        "conflicted_reads": 0,
        "negative_weighted_reads": 0.0,
        "blank_fraction": 0.0,
        "evidence_reads": 0,
        "unique_references": 0,
        "best_reference_breadth": 0.0,
        "mean_reference_breadth": 0.0,
        "max_stack_depth": 0,
        "top_locus_fraction": 0.0,
        "stack_concentration": 0.0,
        "best_reference_span": 0,
        "mean_damage_score": 0.0,
        "max_damage_score": 0.0,
        "by_sample": {},
    }


def build_viewer_payload(
    taxonomy: Taxonomy,
    assignments: List[ReadAssignment],
    summaries: List[TaxonSummary],
    max_reads: int = 5000,
) -> Dict[str, object]:
    supported: Set[str] = set()
    for s in summaries:
        if s.cumulative_weighted_reads > 0 or s.cumulative_hard_reads > 0:
            supported.update(taxonomy.ancestors(s.taxid, include_self=True))
    if taxonomy.root_taxid in taxonomy.taxa:
        supported.add(taxonomy.root_taxid)
    elif supported:
        supported.add(next(iter(supported)))

    by_tax: Dict[str, Dict[str, object]] = {taxid: _blank_metrics() for taxid in supported}
    flags_by_tax: Dict[str, Set[str]] = {t: set() for t in supported}

    metric_fields = [
        "hard_reads", "weighted_reads", "mean_posterior", "conflicted_reads",
        "negative_weighted_reads", "blank_fraction", "evidence_reads", "unique_references",
        "best_reference_breadth", "mean_reference_breadth", "max_stack_depth", "top_locus_fraction",
        "stack_concentration", "best_reference_span", "mean_damage_score", "max_damage_score",
    ]
    sample_metric_getters = {
        "hard_reads": lambda s: s.cumulative_hard_reads,
        "weighted_reads": lambda s: s.cumulative_weighted_reads,
        "mean_posterior": lambda s: s.mean_posterior,
        "conflicted_reads": lambda s: s.conflicted_reads,
        "negative_weighted_reads": lambda s: s.negative_weighted_reads,
        "blank_fraction": lambda s: s.blank_fraction,
        "evidence_reads": lambda s: s.evidence_reads,
        "unique_references": lambda s: s.unique_references,
        "best_reference_breadth": lambda s: s.best_reference_breadth,
        "mean_reference_breadth": lambda s: s.mean_reference_breadth,
        "max_stack_depth": lambda s: s.max_stack_depth,
        "top_locus_fraction": lambda s: s.top_locus_fraction,
        "stack_concentration": lambda s: s.stack_concentration,
        "best_reference_span": lambda s: s.best_reference_span,
        "mean_damage_score": lambda s: s.mean_damage_score,
        "max_damage_score": lambda s: s.max_damage_score,
    }
    for s in summaries:
        if s.taxid not in by_tax:
            by_tax[s.taxid] = _blank_metrics()
        m = by_tax[s.taxid]
        # Global values are summed where sensible; ratio-like values keep the maximum/most concerning value.
        m["hard_reads"] = int(m.get("hard_reads", 0)) + s.cumulative_hard_reads
        m["weighted_reads"] = float(m.get("weighted_reads", 0.0)) + s.cumulative_weighted_reads
        m["conflicted_reads"] = int(m.get("conflicted_reads", 0)) + s.conflicted_reads
        m["negative_weighted_reads"] = float(m.get("negative_weighted_reads", 0.0)) + s.negative_weighted_reads
        m["evidence_reads"] = int(m.get("evidence_reads", 0)) + s.evidence_reads
        m["unique_references"] = max(int(m.get("unique_references", 0)), s.unique_references)
        for k in ["mean_posterior", "blank_fraction", "best_reference_breadth", "mean_reference_breadth",
                  "top_locus_fraction", "stack_concentration", "mean_damage_score", "max_damage_score"]:
            if getattr(s, k) > float(m.get(k, 0.0)):
                m[k] = getattr(s, k)
        m["max_stack_depth"] = max(int(m.get("max_stack_depth", 0)), s.max_stack_depth)
        m["best_reference_span"] = max(int(m.get("best_reference_span", 0)), s.best_reference_span)
        by_sample = m.setdefault("by_sample", {})
        by_sample[s.sample_id] = {k: sample_metric_getters[k](s) for k in metric_fields}
        if s.flags:
            for flag in s.flags.split(";"):
                if flag:
                    flags_by_tax.setdefault(s.taxid, set()).add(flag)

    def node(taxid: str) -> Dict[str, object]:
        children = [c for c in taxonomy.taxa.get(taxid).children if c in supported] if taxid in taxonomy.taxa else []
        children.sort(key=lambda c: float(by_tax.get(c, {}).get("weighted_reads", 0.0)), reverse=True)
        return {
            "taxid": taxid,
            "name": taxonomy.name(taxid),
            "rank": taxonomy.rank(taxid),
            "metrics": by_tax.get(taxid, _blank_metrics()),
            "flags": sorted(flags_by_tax.get(taxid, [])),
            "children": [node(c) for c in children],
        }

    root = taxonomy.root_taxid if taxonomy.root_taxid in supported else (taxonomy.lca(supported) or next(iter(supported)))
    samples = sorted({a.sample_id for a in assignments})
    read_rows = []
    kept = 0
    for a in assignments:
        if a.assigned_taxid == "0":
            continue
        if kept >= max_reads:
            break
        try:
            hits = json.loads(a.alignment_evidence_json or "[]")
        except Exception:
            hits = []
        read_rows.append({
            "read_id": a.read_id,
            "sample_id": a.sample_id,
            "assigned_taxid": a.assigned_taxid,
            "assigned_name": a.assigned_name,
            "assigned_rank": a.assigned_rank,
            "posterior": a.posterior,
            "entropy": a.entropy,
            "status": a.status,
            "reason": a.reason,
            "read_len": a.read_len,
            "read_sequence": a.read_sequence,
            "best_subject_id": a.best_subject_id,
            "best_hit_taxid": a.best_hit_taxid,
            "best_hit_name": a.best_hit_name,
            "best_bitscore": a.best_bitscore,
            "best_pident": a.best_pident,
            "best_qcov": a.best_qcov,
            "best_sstart": a.best_sstart,
            "best_send": a.best_send,
            "best_slen": a.best_slen,
            "lca_name": a.lca_name,
            "lca_taxid": a.lca_taxid,
            "damage_ct_5p": a.damage_ct_5p,
            "damage_ga_3p": a.damage_ga_3p,
            "damage_score": a.damage_score,
            "em_refined": a.em_refined,
            "hits": hits,
        })
        kept += 1
    tree = node(root)
    virtual = _build_virtual_branch_from_assignments(assignments)
    if virtual is not None:
        tree["children"].append(virtual)
    return {"root_taxid": root, "samples": samples, "tree": tree, "reads": read_rows, "viewer_note": f"Embedded {kept} read records; increase --max-viewer-reads for more."}


def _build_virtual_branch_from_assignments(
    assignments: List[ReadAssignment],
) -> Optional[Dict[str, object]]:
    """Build the synthetic unclassified branch from an in-memory assignment list."""
    n_no_hits = n_em_demoted = n_lca_broad = n_rank_capped = 0
    for a in assignments:
        if a.assigned_taxid != "0":
            continue
        status = a.status or ""
        if status.startswith("unclassified:no_candidate_hits"):
            n_no_hits += 1
        elif "lca_too_broad" in status:
            n_lca_broad += 1
        elif "em_coherence_lift:unclassified" in status:
            n_em_demoted += 1
        elif "rank_cap:unclassified" in status:
            n_rank_capped += 1

    total = n_no_hits + n_em_demoted + n_lca_broad + n_rank_capped
    if total == 0:
        return None

    _tooltips: Dict[str, str] = {
        "no_hits": (
            "Reads with no database alignments (no BLAST/LAST hit found)."
        ),
        "em_demoted": (
            "Reads removed by the EM coherence filter post-alignment."
        ),
        "lca_broad": (
            "Reads whose LCA resolved to a clade too broad to be informative."
        ),
        "rank_capped": (
            "Reads whose LCA was above the minimum reportable taxonomic rank."
        ),
        "contaminants": (
            "Taxa flagged as contaminants (user_contaminant flag or manual mark)."
        ),
        "root": (
            "Reads not assigned to any specific taxon. Sub-categories: "
            "No alignments, EM demoted, LCA too broad, Rank-capped, Contaminants."
        ),
    }

    def _vnode(taxid: str, name: str, category: str, hard_reads: int,
               children: Optional[List] = None) -> Dict[str, object]:
        return {
            "taxid": taxid,
            "name": name,
            "rank": "virtual",
            "is_virtual_node": True,
            "virtual_category": category,
            "virtual_tooltip": _tooltips.get(category, ""),
            "metrics": {"hard_reads": hard_reads, "weighted_reads": 0.0,
                        "direct_hard_reads": hard_reads},
            "flags": [],
            "children": children or [],
        }

    children = [
        _vnode("__no_hits__",     "No alignments", "no_hits",     n_no_hits),
        _vnode("__em_demoted__",  "EM demoted",    "em_demoted",  n_em_demoted),
        _vnode("__lca_broad__",   "LCA too broad", "lca_broad",   n_lca_broad),
        _vnode("__rank_capped__", "Rank-capped",   "rank_capped", n_rank_capped),
        _vnode("__contaminants__","Contaminants",  "contaminants", 0),
    ]
    return _vnode("__unclassified__", "Unclassified & Excluded", "root", total, children=children)


def write_viewer_html(payload: Dict[str, object], out_html: str | Path) -> None:
    with resources.files("fillet.data").joinpath("viewer_template.html").open("r", encoding="utf-8") as fh:
        template = fh.read()
    js = json.dumps(payload, ensure_ascii=False).replace("</", "<\\/")
    html = template.replace("__FILLET_DATA_PAYLOAD__", js)
    Path(out_html).write_text(html, encoding="utf-8")


def write_viewer_json(payload: Dict[str, object], out_json: str | Path) -> None:
    Path(out_json).write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
