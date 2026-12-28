"""The eye in the current. The sky ruled every 0.75 degrees, seen past a black hole from 16 M: a dark engraved field that
parts round one blank disc (the Einstein ring), with the second sky as red crescents inside it.
Every stroke is Sky.image of a full sky circle; nothing is masked. Open strokes end on the page frame only."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

RO, TILT, PAGE = 16, 78.45, 130                  # observer radius (M); grid pole: angle from the point behind the hole, page direction
RADIUS_MM, CX, CY = 40, 188, 104                 # shadow on the sheet
STEP = 0.75                                      # degrees between sky lines, everywhere
LAT = np.round(np.arange(STEP, 180, STEP), 6)
SECOND = np.arange(18, 180, 30)                  # 18, 48, 78, 108, 138, 168: every fortieth line of the same grid
TRACED = 78                                      # the line that borders the void in the first sky; largest crescent of its nest in the second


def seam(q, mm):
    """Same closed curve, started where finish()'s 0.5 mm vertices fall best on the sharp crescent tips (r04/r05 opus)."""
    c = q[:-1]; L = np.hypot(*np.diff(q, axis=0).T); best = (np.inf, q)
    for k in np.searchsorted(np.r_[0, np.cumsum(L)] * mm, np.arange(0, 6, 0.05)):
        r = np.roll(c, -k, 0); r = np.vstack([r, r[:1]]); d = np.r_[0, np.cumsum(np.hypot(*np.diff(r, axis=0).T))] * mm
        t = np.r_[np.arange(0, d[-1], 0.5), d[-1]]
        e = np.hypot(*[np.interp(d, t, np.interp(t, d, r[:, i])) - r[:, i] for i in (0, 1)]).max()
        if e < best[0]: best = (e, r)
    return best[1]


def to_frame(q, box, eps=1e-5):
    """End an open stroke exactly on the page frame (r05 opus)."""
    lo, hi = np.array(box[:2]) + eps, np.array(box[2:]) - eps
    if np.allclose(q[0], q[-1]): return q
    ok = np.flatnonzero(((q >= lo) & (q <= hi)).all(1))
    if not len(ok): return None                   # only grazes the overshoot outside the frame
    a, b = ok[0], ok[-1]
    def cross(p, o):
        d = o - p; t = np.where(d > 0, (hi - p) / np.where(d == 0, 1, d), np.where(d < 0, (lo - p) / np.where(d == 0, 1, d), np.inf))
        return p + d * min(1, t.min())
    head = [cross(q[a], q[a - 1])] if a > 0 else []; tail = [cross(q[b], q[b + 1])] if b < len(q) - 1 else []
    return np.vstack([*head, q[a:b + 1], *tail])


def snake(strokes):
    """Alternate the drawing direction of neighbouring open lines: less pen travel, same ink."""
    return [q if i % 2 else q[::-1] for i, q in enumerate(strokes)]


def piece():
    assert TRACED in SECOND and set(SECOND) <= set(LAT)
    sky = Sky(RO); ax = axis(TILT, PAGE); box = frame(sky, RADIUS_MM, CX, CY); mm = 267 / (box[2] - box[0])
    img = lambda d, order: stereo(*sky.image(circle(ax, d), order))
    second = lambda d: seam(img(d, 1), mm)
    layers = [("shadow edge", BLACK, [shadow_edge(sky)]),
              ("first sky", BLACK, [img(d, 0) for d in LAT if d != TRACED]),
              ("second sky", RED, [second(d) for d in SECOND if d != TRACED]),
              ("one line, both skies", BLUE, [img(TRACED, 0), second(TRACED)])]
    out = []
    for l, c, q in layers:
        s = [to_frame(k, box) for k in on_page(q, box, 0.002)]; out.append((l, c, snake([k for k in s if k is not None])))
    return {"layers": out, "bounds": box}
