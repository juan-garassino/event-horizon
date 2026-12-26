"""The nest of light shells as a field: which launch angle psi reached each place first, outside and inside the hole.

Each launch angle, turned about the line hole-lamp, sweeps one shell. The front half (y < 0) is cut away. A sight line enters at the
cut plane y = 0 and stops at the first shell it meets, so hiding is a level test on psi(phi, R). The same test runs through r = 2.
"""
import os
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

HERE = Path(__file__).resolve().parent
CACHE = Path(os.environ.get("FT_CACHE", HERE / "drafts"))      # the table is rebuilt when it is not there
sys.path[:0] = [str(HERE), str(HERE.parents[2] / "data"), str(HERE.parents[5] / "studio" / "kit")]
from through import ray, x_of_r, r_of_x, XS, RS      # noqa: E402
from physics import R0, escape_angle, impact          # noqa: E402
from forms import Camera                              # noqa: E402

S, CX, CY = 117.0, 118.0, 176.0                       # the anchor's view: mm per unit of R, page position of the hole's centre
ELEV, ROLL = -28.0, np.radians(-28.0)
CAM = Camera(-90, ELEV)
_c, _s = np.cos(ROLL), np.sin(ROLL)
RIGHT, UP = _c * CAM.right - _s * CAM.up, _s * CAM.right + _c * CAM.up     # rolled page axes in space
FWD = CAM.fwd
NPHI, NY = 1441, 3201
YMAX = 2 + 2 * np.pi


def y_of_x(x):  return np.where(x >= 0, 2 * np.exp(-np.maximum(x, 0)), 2 - 2 * np.minimum(x, 0))      # smooth, monotone, far = 0, r = 0 last
def y_of_R(R):  return np.where(R >= 0.5, 1 / np.maximum(R, 0.5), 2 - 2 * np.log(2 * np.maximum(R, 1e-6)))


def page(X):
    """(N,3) -> page mm."""
    X = np.asarray(X, float); return np.column_stack([CX + S * (X @ RIGHT), CY - S * (X @ UP)])


def on_cut(p):
    """page mm -> the point of the cut plane y = 0 seen there."""
    a, b = (p[..., 0] - CX) / S, (CY - p[..., 1]) / S
    X = a[..., None] * RIGHT + b[..., None] * UP
    return X - (X[..., 1] / FWD[1])[..., None] * FWD


class Nest:
    def __init__(self, n=900):
        f = CACHE / "nest.npz"
        if f.exists():
            self.T = np.load(f)["T"]; return
        c = escape_angle(); g = np.geomspace(1e-9, 0.15, n // 4)
        psi = np.unique(np.r_[np.linspace(1e-3, np.pi - 1e-3, n), c - g, c + g, np.pi - np.geomspace(1e-5, 2e-3, 12)])
        ph = np.linspace(0, np.pi, NPHI); Y = np.empty((len(psi), NPHI))
        for i, p in enumerate(psi):
            F, X = ray(p); Y[i] = np.interp(ph, F, y_of_x(X), right=YMAX + 1 if p > c else 0.0)
        self.T = np.empty((NPHI, NY)); y = np.linspace(0, YMAX, NY)
        for j in range(NPHI):
            v = Y[:, j]; ok = np.r_[True, np.diff(np.maximum.accumulate(v)) > 1e-12]; self.T[j] = np.interp(y, v[ok], psi[ok])
        self.mono = max(float(np.maximum(0, -np.diff(Y, axis=0)).max()), 0)
        np.savez_compressed(f, T=self.T.astype(np.float32))

    def psi(self, X):
        R = np.linalg.norm(X, axis=-1); th = np.arccos(np.clip(X[..., 2] / np.maximum(R, 1e-9), -1, 1))
        return map_coordinates(self.T, [(th / np.pi * (NPHI - 1)).ravel(), (np.clip(y_of_R(R), 0, YMAX) / YMAX * (NY - 1)).ravel()], order=1).reshape(R.shape)
