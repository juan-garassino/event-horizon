"""Curator's round 3 candidate, kept as history and as a working example of the kit."""
import numpy as np
from scipy.integrate import quad
import matplotlib.pyplot as plt
from lens import *

WS = (-30.0, -20.2, 30.0, 20.25); D = 55.0        # window in M; D = observer distance used for the sky angle
ANG = np.linspace(0, 2 * np.pi, 2881)


def deflection_table():
    """Exact Schwarzschild deflection angle of a photon with impact parameter b > b_c (by quadrature)."""
    bs = BC + np.geomspace(0.01, 600, 700); res = []
    for b in bs:
        up = np.roots([2, -1, 0, 1 / b ** 2]).real; up = np.sort(up[up > 0])[0]          # u = 1/r at periastron
        f = lambda w: 2 * w / np.sqrt(max(1 / b ** 2 - (up - w * w) ** 2 + 2 * (up - w * w) ** 3, 1e-300))
        res.append(2 * quad(f, 0, np.sqrt(up), limit=200)[0] - np.pi)
    return bs, np.array(res)


def contour(X, Y, Z, levels):
    fig, ax = plt.subplots(); cs = ax.contour(X, Y, Z, levels=levels); plt.close(fig)
    return [np.asarray(s) for lev in cs.allsegs for s in lev if len(s) > 6]


def piece():
    bs, de = deflection_table()
    gx, gy = np.meshgrid(np.linspace(WS[0], WS[2], 1800), np.linspace(WS[1], WS[3], 1214)); b = np.hypot(gx, gy); psi = np.arctan2(gy, gx)
    th = np.where(b > BC + 0.42, b / D - np.interp(b, bs, de), np.nan)   # where on the sky this ray came from (0 = straight behind)
    v = np.stack([np.sin(th) * np.cos(psi), np.sin(th) * np.sin(psi), np.cos(th)])
    ax_ = np.array([0.35, 0.9, 0.25]); ax_ /= np.linalg.norm(ax_)       # pole of the sky grid, tilted
    e1 = np.cross(ax_, [0, 0, 1.0]); e1 /= np.linalg.norm(e1); e2 = np.cross(ax_, e1)
    lat = np.degrees(np.arcsin(np.clip(np.tensordot(ax_, v, 1), -1, 1))); lon = np.arctan2(np.tensordot(e2, v, 1), np.tensordot(e1, v, 1))
    par = contour(gx, gy, lat, np.arange(-80, 81, 8)); mer = contour(gx, gy, np.sin(18 * lon), [0.0])
    shadow = [np.column_stack([BC * np.cos(ANG), BC * np.sin(ANG)])]
    return {"layers": [("shadow", BLACK, shadow), ("parallels", BLACK, par), ("meridians", RED, mer)], "bounds": WS}
