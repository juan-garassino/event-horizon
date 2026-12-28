"""Paper-safe plates: turn world polylines into pen strokes that will not damage the paper.

The plain exporter (``plotter_export.py``) writes every curve as computed. A plate goes further:
it fits the drawing to the page, clips at the margin, hides what the direct image covers, and lifts
the pen where a line would run along ink that is already there (crossings are kept).
"""

from pathlib import Path
from typing import List, Optional, Sequence, Tuple

import numpy as np

Stroke = np.ndarray
Layer = Tuple[str, str, List[Stroke]]

STEP_MM = 0.25


def _runs(mask: np.ndarray) -> List[Tuple[int, int]]:
    edges = np.flatnonzero(np.diff(np.r_[0, mask.astype(int), 0]))
    return list(zip(edges[::2], edges[1::2]))


def _densify(points: np.ndarray, step: float = STEP_MM) -> np.ndarray:
    along = np.r_[0.0, np.cumsum(np.hypot(*np.diff(points, axis=0).T))]
    if along[-1] <= step:
        return points
    t = np.r_[np.arange(0.0, along[-1], step), along[-1]]
    return np.column_stack([np.interp(t, along, points[:, 0]), np.interp(t, along, points[:, 1])])


def fit_to_page(
    polylines: Sequence[np.ndarray],
    page: Tuple[float, float] = (297.0, 210.0),
    margin: float = 15.0,
    bounds: Optional[Tuple[float, float, float, float]] = None,
) -> List[np.ndarray]:
    """Scale world polylines uniformly into the page's drawable area (mm, y down), centred."""
    pts = np.vstack(polylines)
    lo, hi = (pts.min(0), pts.max(0)) if bounds is None else (np.array(bounds[:2]), np.array(bounds[2:]))
    scale = min((page[0] - 2 * margin) / (hi[0] - lo[0]), (page[1] - 2 * margin) / (hi[1] - lo[1]))
    cx, cy = (lo + hi) / 2
    return [np.column_stack([page[0] / 2 + scale * (p[:, 0] - cx), page[1] / 2 - scale * (p[:, 1] - cy)])
            for p in polylines]


def clear_lines(
    layers: Sequence[Layer],
    spacing: float = 0.7,
    retrace: float = 3.0,
    min_length: float = 2.0,
    page: Tuple[float, float] = (297.0, 210.0),
    margin: float = 15.0,
) -> List[Layer]:
    """Clip page-space strokes (mm) to the margin and keep ``spacing`` mm between passes.

    Strokes are taken in order. A stretch longer than ``retrace`` mm that lies within ``spacing`` of ink
    already laid down by an earlier stroke is skipped (the pen lifts); a shorter one is a crossing and is
    drawn. Leftovers shorter than ``min_length`` are dropped.
    """
    from scipy.spatial import cKDTree

    inked: List[np.ndarray] = []
    out: List[Layer] = []
    for label, colour, strokes in layers:
        kept: List[Stroke] = []
        for stroke in strokes:
            p = _densify(np.asarray(stroke, dtype=float))
            keep = ((p[:, 0] >= margin) & (p[:, 0] <= page[0] - margin)
                    & (p[:, 1] >= margin) & (p[:, 1] <= page[1] - margin))
            if spacing > 0 and inked:
                near = cKDTree(np.vstack(inked)).query(p, distance_upper_bound=spacing)[0] < spacing
                for a, b in _runs(near):
                    if (b - a) * STEP_MM > retrace:
                        keep[a:b] = False
            for a, b in _runs(keep):
                if (b - a) * STEP_MM >= min_length:
                    run = p[a:b]
                    kept.append(np.vstack([run[:-1:2], run[-1:]]))
            if keep.any():
                inked.append(p[keep])
        out.append((label, colour, kept))
    return out


def isoradial_plate(
    polylines: Sequence[Sequence[Tuple[float, float]]],
    kinds: Optional[Sequence[str]] = None,
    spacing: float = 0.7,
    page: Tuple[float, float] = (297.0, 210.0),
    margin: float = 15.0,
) -> List[Layer]:
    """Two pen layers from isoradial curves: the direct image in black, the visible ghost in red.

    ``kinds`` marks each polyline 'direct' or 'ghost' (all direct when omitted). Curves are closed, the
    drawing is fitted to the page, the part of the ghost behind the direct image of the disk is hidden,
    and ghost arcs are drawn outermost first so the thin ring over the shadow is inked once.
    """
    from matplotlib.path import Path as MplPath

    curves = [np.asarray(p, dtype=float) for p in polylines]
    kinds = list(kinds) if kinds is not None else ["direct"] * len(curves)
    closed = [np.vstack([c, c[:1]]) for c in curves]
    fitted = fit_to_page(closed, page, margin)
    direct = [f for f, k in zip(fitted, kinds) if k == "direct"]
    ghost = [f for f, k in zip(fitted, kinds) if k == "ghost"]

    visible: List[np.ndarray] = []
    if direct and ghost:
        reach = [np.hypot(*(d - d.mean(0)).T).max() for d in direct]
        inner, outer = MplPath(direct[int(np.argmin(reach))]), MplPath(direct[int(np.argmax(reach))])
        for g in sorted(ghost, key=lambda q: -np.hypot(*(q - q.mean(0)).T).max()):
            g = _densify(g)
            covered = outer.contains_points(g) & ~inner.contains_points(g)
            visible += [g[a:b] for a, b in _runs(~covered) if b - a > 1]
    else:
        visible = ghost
    return clear_lines([("direct", "#000000", direct), ("ghost", "#c8102e", visible)],
                       spacing=spacing, page=page, margin=margin)


def write_svg(layers: Sequence[Layer], path: str, page: Tuple[float, float] = (297.0, 210.0),
              stroke_width: float = 0.3) -> str:
    """Paper-true SVG in mm: no background, one Inkscape layer per pen."""
    w, h = page
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" '
           f'width="{w}mm" height="{h}mm" viewBox="0 0 {w} {h}">']
    for n, (label, colour, strokes) in enumerate(layers, 1):
        out.append(f'<g inkscape:groupmode="layer" inkscape:label="{n} {label}" fill="none" stroke="{colour}" '
                   f'stroke-width="{stroke_width}" stroke-linecap="round" stroke-linejoin="round">')
        out += ['<polyline points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in s) + '"/>' for s in strokes]
        out.append("</g>")
    out.append("</svg>")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(out) + "\n")
    return path


def write_gcode(layers: Sequence[Layer], path: str, feed_rate: float = 3000.0, travel_rate: float = 5000.0,
                pen_down_cmd: str = "M3 S1000", pen_up_cmd: str = "M5") -> str:
    """G-code in the same coordinates and pen commands as ``polylines_to_gcode``, one block per pen."""
    lines = ["; evenHorizon paper-safe plate", "G21 ; mm", "G90 ; absolute positioning", "G28 ; home", pen_up_cmd]
    for label, colour, strokes in layers:
        if not strokes:
            continue
        lines.append(f"; pen: {label} ({colour})")
        for s in strokes:
            lines.append(f"G0 X{s[0][0]:.3f} Y{s[0][1]:.3f} F{travel_rate}")
            lines.append(pen_down_cmd)
            lines += [f"G1 X{x:.3f} Y{y:.3f} F{feed_rate}" for x, y in s[1:]]
            lines.append(pen_up_cmd)
    lines += ["G0 X0 Y0 ; return home", "M5 ; pen up", "M2 ; end"]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(lines) + "\n")
    return path
