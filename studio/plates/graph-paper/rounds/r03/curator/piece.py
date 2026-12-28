"""Curator's round 3 candidate, kept as history and as a working example of the kit."""
import numpy as np
from lens import *

WIN = (-36.0, -21.5, 36.0, 27.04)                 # world window that maps exactly onto the A4 drawing area
ANG = np.linspace(0, 2 * np.pi, 2881) + np.pi / 2  # closed curves start on the right, not at bottom centre


def ghost_gap(L, radii):
    """Ghost arcs that are really visible: in the gap between the shadow and the disk's inner edge."""
    res = []
    for r in sorted(radii, reverse=True):
        g = L.image(1, ANG, np.full_like(ANG, r))
        res += split(g, ~L.covered(g))
    return res


def piece():
    L = Lens(80, wide=True); rin, rout = L.r[0] + 1e-6, L.r[-1] - 1e-6
    lines = []
    for c in np.arange(-157.5, 158, 5):            # a square grid lying in the disk plane, 5M cells
        u = np.linspace(-160, 160, 9000)
        for X, Y in ((np.full_like(u, c), u), (u, np.full_like(u, c))):
            r = np.hypot(X, Y); a = np.mod(np.arctan2(Y, X) + np.pi / 2, 2 * np.pi)
            lines += split(L.image(0, a, r), (r > rin) & (r < rout))
    inner = [L.image(0, ANG, np.full_like(ANG, rin))]
    return {"layers": [("inner edge", BLACK, inner), ("grid", BLACK, lines),
                       ("ghost", RED, ghost_gap(L, np.geomspace(6.5, 150, 9)), 0.6)], "bounds": WIN}
