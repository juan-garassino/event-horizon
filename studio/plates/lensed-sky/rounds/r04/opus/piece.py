"""The eye of the sky, twice. One family of sky circles, 3 degrees apart, seen past a black hole from 10 M.
Every stroke is Sky.image of a sky circle; nothing is masked. Open strokes end on the page frame only."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

RO, TILT, PAGE = 10, 57, 203.2                  # observer radius; grid pole 57 deg from the point behind the hole, to the lower left
RADIUS_MM, CX, CY = 41.3, 201.4, 88.1           # shadow on the sheet
LAT = np.arange(1.5, 180, 3)                    # uniform on the sky
SECOND = LAT[6::8]                              # 19.5, 43.5, ... 163.5: every eighth line of the same grid
TRACED = LAT[6]                                 # 19.5 deg: closed on the page in both skies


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


def piece():
    sky = Sky(RO); ax = axis(TILT, PAGE); box = frame(sky, RADIUS_MM, CX, CY)
    img = lambda d, order: stereo(*sky.image(circle(ax, d), order))
    mm = 267 / (box[2] - box[0]); second = lambda d: seam(img(d, 1), mm)
    layers = [("shadow edge", BLACK, [shadow_edge(sky)]),
              ("first sky", BLACK, [img(d, 0) for d in LAT if d != TRACED]),
              ("second sky", RED, [second(d) for d in SECOND if d != TRACED]),
              ("one line, both skies", BLUE, [img(TRACED, 0), second(TRACED)])]
    return {"layers": [(l, c, on_page(q, box, 0.002))   # tight pad: a loop that dips off the sheet restarts there, not in view
                       for l, c, q in layers], "bounds": box}
