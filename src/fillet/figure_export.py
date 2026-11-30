"""Central helpers that keep every Fillet figure export (PDF / SVG / EPS) fully editable in Illustrator.

* pdf.fonttype / ps.fonttype = 42   -> TrueType (CID) fonts embedded as real text instead of Type 3 glyph
                                      procedures (Illustrator cannot edit Type 3 text).
* svg.fonttype   = "none"           -> SVG keeps <text> elements instead of outlining every glyph.
* No rasterisation: Fillet never sets rasterized=True; use assert_no_raster() in tests.

Only PDF/PS/SVG output is affected; PNG output and the on-screen Qt canvas are unchanged.
"""
from __future__ import annotations

from typing import Any, Dict

VECTOR_RC: Dict[str, Any] = {
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    # With svg.fonttype=none matplotlib writes the whole font.sans-serif fallback list into every <text>
    # font-family (Bitstream Vera Sans, Computer Modern Sans Serif, Geneva, Lucid, Avant Garde, ...), and
    # Illustrator reports "unknown problem" for names it cannot resolve.  Keep a short list of fonts that
    # exist on Windows/macOS/Linux; the generic 'sans-serif' is appended by matplotlib.
    "font.family": ["sans-serif"],
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
}


def apply_vector_defaults() -> None:
    """Set the global matplotlib rcParams (idempotent, cheap)."""
    import matplotlib
    matplotlib.rcParams.update(VECTOR_RC)
    # Colorbars with >= n_rasterize colours (default 50, i.e. every continuous cmap) are embedded as a
    # bitmap.  Disable that so the colour scale stays vector (256 thin rectangles).
    try:
        import matplotlib.colorbar as _cb
        _cb.Colorbar.n_rasterize = 10 ** 9
    except Exception:  # pragma: no cover - older/newer matplotlib without the attribute
        pass


def vector_rc():
    """Context manager variant: ``with vector_rc(): fig.savefig('x.pdf')``."""
    import matplotlib
    return matplotlib.rc_context(VECTOR_RC)


def vector_matrix(ax, data, cmap=None, vmin=None, vmax=None, **_ignored):
    """Drop-in replacement for ``ax.imshow(data, aspect='auto', ...)`` that draws a VECTOR grid of cells
    (pcolormesh) instead of an embedded bitmap, so heatmaps stay editable in Illustrator (each cell is a
    path; no raster).  Same orientation/extent as imshow (row 0 at the top, cell centres on integers).
    Returns the QuadMesh (valid for ``fig.colorbar``)."""
    import numpy as np
    apply_vector_defaults()  # must run BEFORE fig.colorbar() so the colour scale is not rasterised either
    arr = np.ma.masked_invalid(np.asarray(data, dtype=float))
    m, n = arr.shape
    mesh = ax.pcolormesh(np.arange(n + 1) - 0.5, np.arange(m + 1) - 0.5, arr, cmap=cmap, vmin=vmin, vmax=vmax,
                         shading="flat", edgecolors="face", linewidth=0.3, antialiased=False, rasterized=False)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(m - 0.5, -0.5)
    ax.set_aspect("auto")
    return mesh


def heatmap_label(name: Any, limit: int = 32) -> str:
    """Row/column label of a heatmap: shortened with an ellipsis so it cannot run under a tier strip, into the
    colour bar or off the figure (W34)."""
    name = str(name)
    return name if len(name) <= limit else name[: limit - 1].rstrip() + "…"


def add_text_halo(text, linewidth: float, color: str = "white") -> Any:
    """Give an existing Text artist a halo while keeping the label itself a REAL, editable text object.

    ``Text.set_path_effects([withStroke(...)])`` makes matplotlib draw the label as outlined glyph PATHS
    (not text) in every vector backend.  Here the visible label stays an ordinary text (editable) and the
    halo is a separate, lower-z clone drawn as a white stroked outline (a plain vector shape, gid
    'text-halo') that can be hidden/deleted in Illustrator without touching the label.
    Returns the halo artist (or None when the text has no axes/figure parent)."""
    import copy
    from matplotlib import patheffects
    parent = text.axes if text.axes is not None else text.figure
    if parent is None:
        return None
    halo = copy.copy(text)
    halo.set_path_effects([patheffects.Stroke(linewidth=linewidth, foreground=color)])
    halo.set_zorder(text.get_zorder() - 0.01)
    halo.set_gid("text-halo")
    if hasattr(parent, "add_artist"):
        parent.add_artist(halo)
    text.set_gid(text.get_gid() or "text")
    return halo
