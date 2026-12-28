"""The line that passes on both sides. One family of sky circles, 2.2 degrees apart, seen past a black hole from 10 M,
with the grid axis almost square to the line of sight: the second sky opens into two facing nests of crescents.
Every stroke is Sky.image of a full sky circle; nothing is masked. Open strokes end on the page frame only."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

RO, TILT, PAGE = 10, 87.1, 166                    # observer radius; grid pole 87.1 deg from the point behind the hole
RADIUS_MM, CX, CY = 57, 189.6, 97                # shadow on the sheet
LAT = np.arange(0.2, 180, 2.2)                  # uniform on the sky
SECOND = LAT[4::15]                             # 9, 42, 75, 108, 141, 174: every fifteenth line of the same grid
TRACED = LAT[34]                                # 75 deg: left of the hole in the first sky, right of it in the second


def seam(q, mm):
    """Same closed curve, started where finish()'s 0.5 mm vertices fall best on the sharp crescent tips.
    Only the pen-down point moves; the curve does not change."""
    c = q[:-1]; L = np.hypot(*np.diff(q, axis=0).T); best = (np.inf, q)
    for k in np.searchsorted(np.r_[0, np.cumsum(L)] * mm, np.arange(0, 6, 0.05)):
        r = np.roll(c, -k, 0); r = np.vstack([r, r[:1]]); d = np.r_[0, np.cumsum(np.hypot(*np.diff(r, axis=0).T))] * mm
        t = np.r_[np.arange(0, d[-1], 0.5), d[-1]]
        e = np.hypot(*[np.interp(d, t, np.interp(t, d, r[:, i])) - r[:, i] for i in (0, 1)]).max()
        if e < best[0]: best = (e, r)
    return best[1]


def to_frame(q, box, eps=1e-5):
    """End an open stroke exactly on the page frame (finish() alone stops up to 0.25 mm short of it)."""
    lo, hi = np.array(box[:2]) + eps, np.array(box[2:]) - eps
    if np.allclose(q[0], q[-1]): return q
    inside = np.flatnonzero(((q >= lo) & (q <= hi)).all(1)); a, b = inside[0], inside[-1]
    def cross(p, o):                                # point where the segment inside p -> outside o meets the frame
        d = o - p; t = np.where(d > 0, (hi - p) / np.where(d == 0, 1, d), np.where(d < 0, (lo - p) / np.where(d == 0, 1, d), np.inf))
        return p + d * min(1, t.min())
    head = [cross(q[a], q[a - 1])] if a > 0 else []; tail = [cross(q[b], q[b + 1])] if b < len(q) - 1 else []
    return np.vstack([*head, q[a:b + 1], *tail])


def piece():
    assert TRACED in SECOND
    sky = Sky(RO); ax = axis(TILT, PAGE); box = frame(sky, RADIUS_MM, CX, CY)
    img = lambda d, order: stereo(*sky.image(circle(ax, d), order))
    mm = 267 / (box[2] - box[0]); second = lambda d: seam(img(d, 1), mm)
    layers = [("shadow edge", BLACK, [shadow_edge(sky)]),
              ("first sky", BLACK, [img(d, 0) for d in LAT if d != TRACED]),
              ("second sky", RED, [second(d) for d in SECOND if d != TRACED]),
              ("one line, both skies", BLUE, [img(TRACED, 0), second(TRACED)])]
    return {"layers": [(l, c, [to_frame(k, box) for k in on_page(q, box, 0.002)]) for l, c, q in layers], "bounds": box}
