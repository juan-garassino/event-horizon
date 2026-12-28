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
    t = np.linspace(0, 1, 140000); turns = 30; k = np.log(158 / 6.2)
    r = 6.2 * np.exp(k * t); a = 2 * np.pi * turns * t + np.pi / 2
    xy = L.image(0, a, r); F, _ = L.flux(0, a, r); tone = (F / np.nanmax(F)) ** 0.5
    gap = np.hypot(*(L.image(0, a, np.clip(r * np.exp(k / turns), rin, rout)) - xy).T)   # distance to the next turn
    amp = np.minimum(0.5 * tone, 0.34 * np.nan_to_num(gap, nan=0.0))                    # wobble = brightness, capped by the gap
    d = np.gradient(xy, axis=0); nrm = np.column_stack([-d[:, 1], d[:, 0]]) / (np.hypot(*d.T)[:, None] + 1e-12)
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]
    wob = xy + nrm * (amp * np.sin(2 * np.pi * s / 0.5))[:, None]
    return {"layers": [("spiral", BLACK, split(wob)), ("ghost", RED, ghost_gap(L, np.geomspace(6.5, 150, 9)), 0.6)], "bounds": WIN}
