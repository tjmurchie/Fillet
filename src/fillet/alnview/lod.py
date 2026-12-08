"""Level-of-detail rules for the alignment viewer (pure functions of px/bp).

Thresholds follow the PalaeoSCOPE genome track (viewer_template.html):
below ~0.22 px/bp the reads collapse to flat depth bars, from 0.22 px/bp each
read is a box in a packed lane, and from 8 px/bp aligned bases are drawn as
letters.  Mismatch ticks are drawn once a base is >= 2 px wide.
"""
from __future__ import annotations

from dataclasses import dataclass

LOD_DEPTH = "depth"
LOD_READS = "reads"
LOD_LETTERS = "letters"

DEPTH_BELOW_PX_PER_BP = 0.22
LETTERS_FROM_PX_PER_BP = 8.0
MISMATCH_TICKS_FROM_PX_PER_BP = 2.0
BLOCKS_BELOW_PX_PER_BP = 0.6          # below this (and above the depth view) reads are merged into coarse per-lane blocks
BLOCK_GAP_PX = 1.5                    # neighbouring reads closer than this are one block
MIN_VIEW_BP = 20
MAX_LANES_READS = 60
MAX_LANES_LETTERS = 14


@dataclass(frozen=True)
class LodInfo:
    mode: str
    mismatch_ticks: bool
    reference_letters: bool
    max_lanes: int


def px_per_bp(width_px: float, span_bp: float) -> float:
    """Horizontal scale for a view of *span_bp* base pairs in *width_px* pixels."""
    if span_bp <= 0:
        raise ValueError("span_bp must be positive")
    return float(width_px) / float(span_bp)


def lod_mode(ppb: float) -> str:
    if ppb < DEPTH_BELOW_PX_PER_BP:
        return LOD_DEPTH
    if ppb >= LETTERS_FROM_PX_PER_BP:
        return LOD_LETTERS
    return LOD_READS


def lod_info(ppb: float) -> LodInfo:
    mode = lod_mode(ppb)
    return LodInfo(
        mode=mode,
        mismatch_ticks=ppb >= MISMATCH_TICKS_FROM_PX_PER_BP,
        reference_letters=mode == LOD_LETTERS,
        max_lanes={LOD_DEPTH: 0, LOD_READS: MAX_LANES_READS, LOD_LETTERS: MAX_LANES_LETTERS}[mode],
    )


def clamp_span(span_bp: float, ref_len: int | None = None) -> float:
    """Clamp a requested view span to [MIN_VIEW_BP, ref_len]."""
    s = max(float(MIN_VIEW_BP), float(span_bp))
    if ref_len:
        s = min(s, float(ref_len))
    return s


def depth_bin_count(width_px: float, target_px_per_bin: float = 4.0) -> int:
    """Number of depth bins for a plot *width_px* wide."""
    return max(1, int(width_px // max(1.0, target_px_per_bin)))
