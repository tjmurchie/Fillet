"""Headless data layer for the per-species alignment viewer (no Qt).

See ALIGN_VIEWER_PLAN_2026-11-25.md and ALIGN_VIEWER_P0_SPEC_2026-11-26.md.
"""
from .alignment import AlignedRead, decode_hit, hit_strand, resolve_strand, revcomp  # noqa: F401
from .cache import LRU, WindowCache  # noqa: F401
from .lod import lod_info, lod_mode, px_per_bp  # noqa: F401
from .packing import PackResult, deterministic_subsample, pack_lanes  # noqa: F401
from .provider import AlignmentProvider, ReadRow, RefInfo  # noqa: F401
