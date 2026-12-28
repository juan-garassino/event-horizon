"""FOUNTAIN, round 6, line opus-b: "The drop". One flash of a lamp at r = 2.1, drawn on the true shape of space, seen from BELOW.

The surface does not stop at the horizon: r = 2 + z|z|/8 runs from Flamm's flare (z > 0) smoothly through r = 2 and closes in a
point at r = 0 (spike.py). N rays in equal steps of launch angle, never topped up: tone is how the light itself spreads or crowds.
"""
import os
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from lens import *          # noqa: F401,F403
from forms import *         # noqa: F401,F403
from through import trace, r_of, escape_angle
from spike import Eye, Z

E = lambda k, v: float(os.environ.get("FT_" + k, v))             # experiment overrides; the defaults are the plate
N = int(E("N", 1280))
ELEV, DIST, S, CX, CY, ROLL, LAMP = E("ELEV", 52), E("DIST", 8), E("S", 31), E("CX", 208), E("CY", 111), E("ROLL", 17), E("LAMP", -152)
GAP, GAPR = E("GAP", 0.51), E("GAPR", 0.75)                        # room (mm) a ray needs from its neighbours: falling, escaping
DS, MINLEN = 0.25, E("MINLEN", 7)
X0P, X1P, Y0P, Y1P = 15.0, 282.0, 15.0, 195.0


def on_page(q): return np.isfinite(q).all(1) & (q[:, 0] > X0P) & (q[:, 0] < X1P) & (q[:, 1] > Y0P) & (q[:, 1] < Y1P)


class Ray:
    def __init__(self, eye, psi, f, x):
        s = np.sign(psi); self.red = abs(psi) < escape_angle()
        
        if f[-1] > np.pi and not (self.red and E('WHOLE', 1)):                                          # first light: a ray is followed until it meets its mirror twin behind the hole
            m = int(np.argmax(f > np.pi)); w = (np.pi - f[m - 1]) / (f[m] - f[m - 1]); f, x = np.r_[f[:m], np.pi], np.r_[x[:m], x[m - 1] + w * (x[m] - x[m - 1])]
        k = np.linspace(0, len(f) - 1, 4 * len(f)); f, x = np.interp(k, np.arange(len(f)), f), np.interp(k, np.arange(len(x)), x)
        q = eye.page(self.space(f, x, s)); good = np.isfinite(q).all(1) & (np.abs(q) < 900).all(1)
        if not good.all(): m = int(np.argmin(good)); f, x, q = f[:m], x[:m], q[:m]
        d = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; t = np.linspace(0, d[-1], int(d[-1] / DS) + 2)
        self.f, self.x = np.interp(t, d, f), np.interp(t, d, x); self.P = self.space(self.f, self.x, s); self.q = eye.page(self.P)
        self.show = on_page(self.q)
        i = np.flatnonzero(self.show); self.show[i] = eye.visible(self.P[i]); T = np.gradient(self.q, axis=0); self.T = T / np.maximum(np.hypot(*T.T), 1e-9)[:, None]
        self.tree = cKDTree(self.P)

    @staticmethod
    def space(f, x, s):
        r = r_of(x); a = np.radians(LAMP) + s * f; return np.column_stack([r * np.cos(a), r * np.sin(a), Z(r)])

    def room(self, o):
        """page distance to the neighbour ray o, across this ray, matched on the surface (3D)."""
        D = o.q[o.tree.query(self.P)[1]] - self.q; return np.abs(self.T[:, 0] * D[:, 1] - self.T[:, 1] * D[:, 0])


def clean(ok, short, least):
    ok = ok.copy()
    for a, b in runs(~ok):
        if 0 < a and b < len(ok) and b - a <= short: ok[a:b] = True
    for a, b in runs(ok):
        if b - a < least: ok[a:b] = False
    return ok


def tour(qs):
    A = np.array([[q[0], q[-1]] for q in qs]); left = np.ones(len(qs), bool); out, at = [], np.array([X0P, Y0P])
    for _ in qs:
        d = np.hypot(*(A - at).transpose(2, 0, 1)); d[~left] = 1e9; i, e = np.unravel_index(d.argmin(), d.shape); left[i] = False
        out.append(qs[i][::-1] if e else qs[i]); at = out[-1][-1]
    return out


def to_frame(q, a, b):
    """samples a..b, ended exactly on the frame where the ray leaves the page"""
    out = q[a:b]
    for o, at in ((a - 1, 0), (b, -1)):
        if 0 <= o < len(q) and not on_page(q[o:o + 1])[0]:
            i = a if at == 0 else b - 1; d = q[o] - q[i]; lo, hi = np.array([X0P, Y0P]) + .004, np.array([X1P, Y1P]) - .004
            with np.errstate(divide="ignore", invalid="ignore"): t = np.nanmin(np.where(d > 0, (hi - q[i]) / d, np.where(d < 0, (lo - q[i]) / d, np.nan)))
            p = (q[i] + np.clip(t, 0, 1) * d)[None]; out = np.vstack([p, out] if at == 0 else [out, p])
    return out


def rays(eye):
    psi = (np.arange(N // 2) + .5) * 2 * np.pi / N; T = trace(psi, h=.006, xmax=8.0, phimax=2.6 * np.pi)
    return [Ray(eye, p, *t) for p, t in zip(np.r_[psi, -psi[::-1]], T + T[::-1])]


def outline(eye):
    """The edge-on rim of the surface, one page curve per visible piece: (page curve, z)."""
    out = []
    for P in eye.rim(np.linspace(-3.9995, 12, 30000)):
        q = eye.page(P); i = np.flatnonzero(on_page(q)); e = eye.E - P; n = np.column_stack([P[:, :2] / np.hypot(P[:, 0], P[:, 1])[:, None], -np.abs(P[:, 2]) / 4])
        ok = np.zeros(len(P), bool); ok[i] = eye.visible(P[i] + 0.004 * n[i])
        for a, b in runs(clean(ok, 150, 30)):
            if b - a > 3: out.append((q[a:b], P[a:b, 2]))
    return out


def piece():
    eye = Eye(ELEV, DIST, S, CX, CY, ROLL); R = rays(eye); lay = {k: [] for k in ("out", "fall", "in")}; edge = outline(eye)
    for q, z in edge:
        for m, k in ((z < 0, "in"), (z >= 0, "fall")): lay[k] += [q[a:b][::8] for a, b in runs(m) if b - a > 40]
    rim = cKDTree(np.vstack([densify(q, .1) for q, _ in edge]))
    for j, a in enumerate(R):
        if a.red and a.f[-1] > E('LAP', 1.4) * np.pi: continue            # light on a second lap is left out whole
        step = (j & -j) or 2 ** 9; step = min(step, 64); ok = a.show.copy(); need = np.where(a.x < 0, E("GAPIN", GAP), GAPR if a.red else GAP)
        if step < 64 :
            for o in (R[(j - step) % N], R[(j + step) % N]): ok &= (a.room(o) >= need) | (a.red & (a.f > 1.2))         # escaping light far from the lamp has room; crossings behind the hole stay whole
        ok &= rim.query(a.q)[0] >= (E('RIM', .45) if not a.red else .3)
        ok = clean(ok, int(5 / DS), int(MINLEN / DS)) & a.show; ins = a.x < 0
        for m, k in ((ok & ~ins, "out" if a.red else "fall"), (ok & ins, "in")):
            for u, v in runs(m):
                if v - u < 5: continue
                if k == "fall" and v < len(ins) and ins[v] and ok[v]: v += 1        # the two pens meet on r = 2
                lay[k].append(to_frame(a.q, u, v))
    w = lambda qs: [np.column_stack([q[:, 0], -q[:, 1]]) for q in tour(qs)]
    return {"layers": [("light that falls in", BLACK, w(lay["fall"])), ("the same light inside r = 2", BLUE if E("BLUE", 1) else BLACK, w(lay["in"])),
                       ("light that escapes", RED, w(lay["out"]))], "bounds": (X0P, -Y1P, X1P, -Y0P)}
