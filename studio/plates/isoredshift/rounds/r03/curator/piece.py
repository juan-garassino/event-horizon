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

from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter
import matplotlib.pyplot as plt


def contour(X, Y, Z, levels):
    fig, ax = plt.subplots(); cs = ax.contour(X, Y, Z, levels=levels); plt.close(fig)
    return [np.asarray(s) for lev in cs.allsegs for s in lev if len(s) > 6]


def piece():
    L = Lens(80, wide=True); rin = L.r[0] + 1e-6
    aa, rr = np.meshgrid(np.linspace(0, 2 * np.pi, 1100), np.geomspace(6.001, 159.9, 420))
    a, r = aa.ravel(), rr.ravel(); P0 = L.image(0, a, r); _, Z0 = L.flux(0, a, r)       # Z0 = 1 + z, Luminet eq. 19
    gx, gy = np.meshgrid(np.linspace(WIN[0] - 1, WIN[2] + 1, 1300), np.linspace(WIN[1] - 1, WIN[3] + 1, 880))
    G = np.column_stack([gx.ravel(), gy.ravel()]); inside = L.covered(G).reshape(gx.shape); ok = np.isfinite(P0).all(1)
    zd = griddata(P0[ok], Z0[ok], G, method="linear").reshape(gx.shape)
    rd = griddata(P0[ok], r[ok], G, method="linear").reshape(gx.shape)
    Z = gaussian_filter(np.where(np.isfinite(zd), zd, 1.0), 1.2); Z = np.where(inside & (rd > 6.4), Z, np.nan)
    blue = contour(gx, gy, Z, np.arange(0.70, 0.999, 0.02)); red = contour(gx, gy, Z, np.arange(1.02, 1.62, 0.02))
    zero = contour(gx, gy, Z, [1.0])
    inner = [L.image(0, ANG, np.full_like(ANG, rin))]
    return {"layers": [("inner edge + no shift", BLACK, inner + zero), ("approaching", BLUE, blue), ("receding", RED, red)], "bounds": WIN}
