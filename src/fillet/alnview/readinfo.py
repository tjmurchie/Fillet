"""Content for the per-read popup (plain dict, no Qt)."""
from __future__ import annotations

from typing import Optional

from .alignment import (AlignedRead, MM_CODE_NAMES, MM_CT, MM_GA, MM_INS, MM_DEL, decode_hit)

_LEDGER_FINAL_TAXID_KEYS = ("final_taxid", "final_assigned_taxid", "ledger_final_taxid")
_LEDGER_FINAL_NAME_KEYS = ("final_name", "final_taxon", "final_assigned_name", "ledger_final_name")
_LEDGER_REASON_KEYS = ("filter_reason", "final_reason", "reason", "removal_reason", "fate_reason")


def _first(d: Optional[dict], keys) -> Optional[object]:
    if not d:
        return None
    for k in keys:
        v = d.get(k)
        if v not in (None, ""):
            return v
    return None


def pick_hit_index(payload: dict, accession: Optional[str] = None, near: Optional[int] = None) -> int:
    """Index of the hit to show: first hit on *accession* (closest to position *near*), else 0."""
    hits = payload.get("hits") or []
    if accession:
        cand = [i for i, h in enumerate(hits)
                if str(h.get("subject_id", "")).split("|")[0] == accession]
        if cand:
            if near is not None:
                cand.sort(key=lambda i: abs(((int(hits[i]["sstart"]) + int(hits[i]["send"])) // 2) - near))
            return cand[0]
    return 0


def build_read_info(payload: dict, hit_index: int = 0, *, aligned: Optional[AlignedRead] = None,
                    ledger: Optional[dict] = None, source_rowid: Optional[int] = None) -> dict:
    hits = payload.get("hits") or []
    hit = hits[hit_index] if 0 <= hit_index < len(hits) else {}
    if aligned is None and hit:
        aligned = decode_hit(hit)
    strand_char = "?" if aligned is None or aligned.strand == 0 else ("+" if aligned.strand > 0 else "-")

    events = []
    ct_pos, ga_pos = [], []
    if aligned is not None:
        for e in aligned.events:
            events.append({
                "pos": e.pos, "type": MM_CODE_NAMES.get(e.code, "?"), "code": e.code,
                "ref": e.ref_base, "read": e.read_base, "read_idx_from_5p": e.read_idx,
                "damage_end": e.near_end,
            })
            if e.code == MM_CT:
                ct_pos.append(e.pos)
            elif e.code == MM_GA:
                ga_pos.append(e.pos)

    other = []
    for i, h in enumerate(hits):
        if i == hit_index:
            continue
        other.append({
            "index": i, "taxid": h.get("taxid"), "taxon": h.get("taxon_name"),
            "accession": str(h.get("subject_id", "")).split("|")[0],
            "bitscore": h.get("bitscore"), "pident": h.get("pident"),
            "hit_posterior": h.get("hit_posterior"),
            "sstart": h.get("sstart"), "send": h.get("send"),
        })
    other.sort(key=lambda r: -(r["bitscore"] or 0))

    final_taxid = _first(ledger, _LEDGER_FINAL_TAXID_KEYS)
    final_name = _first(ledger, _LEDGER_FINAL_NAME_KEYS)
    info = {
        "read_id": payload.get("read_id"),
        "read_len": payload.get("read_len") or (hit.get("qlen") if hit else None),
        "strand": strand_char,
        "strand_resolved": aligned is not None and aligned.strand != 0,
        "accession": str(hit.get("subject_id", "")).split("|")[0] if hit else None,
        "hit_taxid": hit.get("taxid") if hit else None,
        "hit_taxon": hit.get("taxon_name") if hit else None,
        "ref_start": aligned.start if aligned else None,
        "ref_end": aligned.end if aligned else None,
        "read_start": hit.get("qstart") if hit else None,
        "read_end": hit.get("qend") if hit else None,
        "aln_len": hit.get("aln_len") if hit else None,
        "pident": hit.get("pident") if hit else None,
        "n_mismatch": aligned.n_mismatch if aligned else hit.get("mismatch"),
        "n_gap": aligned.n_gap if aligned else None,
        "events": events,
        "damage_ct_5p_positions": ct_pos,
        "damage_ga_3p_positions": ga_pos,
        "damage_ct_5p": hit.get("damage_ct_5p") if hit else None,
        "damage_ga_3p": hit.get("damage_ga_3p") if hit else None,
        "damage_score": hit.get("damage_score") if hit else payload.get("damage_score"),
        "bitscore": hit.get("bitscore") if hit else None,
        "evalue": hit.get("evalue") if hit else None,
        "hit_posterior": hit.get("hit_posterior") if hit else None,
        "posterior": payload.get("posterior"),
        "entropy": payload.get("entropy"),
        "assigned_taxid": payload.get("assigned_taxid"),
        "assigned_name": payload.get("assigned_name"),
        "assigned_rank": payload.get("assigned_rank"),
        "lca_taxid": payload.get("lca_taxid"),
        "status": payload.get("status"),
        "reason": payload.get("reason"),
        "final_taxid": final_taxid,
        "final_name": final_name,
        "filter_reason": _first(ledger, _LEDGER_REASON_KEYS),
        "ledger": ({"read_id": payload.get("read_id"), "row": dict(ledger)} if ledger else None),
        "ledger_link": {"read_id": payload.get("read_id"), "sample_id": payload.get("sample_id")},
        "other_hits": other,
        "alignment": ({"ref": aligned.ref, "read": aligned.read, "start": aligned.start}
                      if aligned else None),
        "source_rowid": source_rowid,
        "hit_index": hit_index,
    }
    return info
