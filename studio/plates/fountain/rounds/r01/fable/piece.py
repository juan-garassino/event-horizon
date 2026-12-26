"""FOUNTAIN, round 1, line fable. Direction B pushed: "The bell".
One flash from a lamp held still at r = 2.1 M, drawn as its wavefronts at EQUAL steps of far-away time,
lying on the Flamm surface (bell, sign = -1). Black = light that falls back, red = light that escapes.
"""
import os
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter1d

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from lens import *          # noqa: F401,F403  (BLACK, RED, runs)
from forms import Camera
from physics import Light, dense_fan, escape_angle, flamm, visible, R0
from draw import frame, resample, page_runs

E = lambda k, v: float(os.environ.get("FT_" + k, v))      # experiment overrides; the defaults are the plate
S = E("S", 54.0)            # mm per M
SIGN = -1                   # bell
ELEV = E("ELEV", 28.0)
LAMP = np.radians(E("LAMP", -76.0))
DT = E("DT", 0.085)           # equal steps of Schwarzschild time, M
T_MAX = E("T", 24.0)
CX, CY = E("CX", 200.0), E("CY", 30.0)
GAP = E("GAP", 0.47)        # mm: the pen's resolution
WIDEN = 1.5                 # mm: a thinning level is held this far along the front, so no stub is shorter than 3 mm
MINLEN = 3.0


def octave(Q):
    """Q: (n fronts, N samples, 2) page mm. Level m per sample: front k is drawn there only if k % 2^m == 0.
    m is the smallest level at which the drawn neighbours lie at least GAP apart, measured across the front on the PAGE
    (so it holds at the horizon, where fronts pile up in time, and at the limb, where the surface turns edge-on)."""
    T = np.gradient(Q, axis=1); T /= np.maximum(np.linalg.norm(T, axis=2, keepdims=True), 1e-12)
    d = np.diff(Q, axis=0); g = np.abs(T[:-1, :, 0] * d[:, :, 1] - T[:-1, :, 1] * d[:, :, 0])
    g = np.vstack([g, g[-1:]]); g[1:] = np.minimum(g[1:], g[:-1])
    m = np.ceil(np.log2(np.maximum(GAP / np.maximum(g, 1e-9), 1))).astype(int)
    m = np.minimum(m, 30)
    for j in range(len(m)):                                  # hold each level over WIDEN mm of page, so no stubs are left
        a = np.r_[0, np.cumsum(np.linalg.norm(np.diff(Q[j], axis=0), axis=1))]
        u = np.arange(0, a[-1] + 0.25, 0.25); i = np.clip(np.searchsorted(a, u), 0, len(a) - 1)
        mu = np.zeros(len(u), int); np.maximum.at(mu, np.clip((a / 0.25).astype(int), 0, len(u) - 1), m[j])
        mu = maximum_filter1d(mu, int(2 * WIDEN / 0.25) + 1)
        m[j] = mu[np.clip((a / 0.25).astype(int), 0, len(u) - 1)]
    return m


def piece():
    cam = Camera(-90, ELEV); B = frame(CX, CY, S)
    L = Light(dense_fan(2400), t_max=T_MAX + 1)
    esc = np.abs(L.psi) < escape_angle()
    n = int(round(T_MAX / DT)); ks = np.arange(1, n + 1)
    P = np.stack([flamm(*L.front(k * DT), SIGN, LAMP) for k in ks])
    Q = np.stack([cam.project(p)[0] for p in P]) * S
    keep = (ks[:, None] % (2 ** octave(Q))) == 0
    black, red = [], []
    step = lambda q: min(0.02, max(0.002, np.linalg.norm(np.diff(q, axis=0), axis=1).sum() / 80))
    for j in range(n):
        long = lambda q: [p for p in q if j < 12 or np.linalg.norm(np.diff(p, axis=0), axis=1).sum() * S >= MINLEN]
        for a0, b0 in runs(keep[j]):
            e = esc[a0:b0]; X = P[j, a0:b0]
            for i0, i1 in runs(e):                       # red, one sample over at both ends so the pens meet
                x = X[max(i0 - 1, 0):min(i1 + 1, len(X))]
                red += long(page_runs(resample(x, step(x)), cam, B, visible, SIGN))
            for i0, i1 in runs(~e):
                if i1 - i0 > 1:
                    x = X[i0:i1]; black += long(page_runs(resample(x, step(x)), cam, B, visible, SIGN))
    oval = page_runs(flamm(np.full(1500, 2.0), np.linspace(0, 2 * np.pi, 1500), SIGN), cam, B, visible, SIGN)
    return {"layers": [("horizon", BLACK, oval), ("falls back", BLACK, black), ("escapes", RED, red)], "bounds": B}
