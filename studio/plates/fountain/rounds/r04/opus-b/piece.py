"""FOUNTAIN, round 4, line opus-b: "Down the throat". r03/fable, finished: the same nest of light, tipped so that we look down into the hole.

The flash of a lamp at r = 2.1 leaves in cones of launch angle psi, equal steps. Each cone sweeps a SHEET round the axis lamp-hole; the front
half of all sheets is cut away. Every line is one light ray. Red sheets leave; black sheets close over the hole, pass r = 2 and run
on to r = 0. Map: x = ln(2 rho), rho isotropic outside, its continuation x -> i x inside (through.py): angles are true on both sides.
"""
import os
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from lens import *          # noqa: F401,F403
from forms import *         # noqa: F401,F403
from draw import frame
from through import First, trace, escape_angle, X0
from view import Nest

E = lambda k, v: float(os.environ.get("FT_" + k, v))             # experiment overrides; the defaults are the plate
S, CX, CY, ELEV, ROLL, M = E("S", 117), E("CX", 118), E("CY", 176), E("ELEV", 26), E("ROLL", -28), int(E("M", 6))
G_OUT, G_IN, G_RED = E("GOUT", 0.70), E("GIN", 0.45), E("GRED", 1.10)   # mean gap (mm) a ray must keep to its neighbours: outside r = 2, inside, red
TIGHT, TIGHTR = E("TIGHT", 0.46), E("TIGHTR", 0.72); TIGHTIN = E("TIGHTIN", 0.43)              # a ray is drawn from where the pen can first tell it from its neighbours: black, red
EDGE, EDGER, MINLEN, SHORT, BIT, DS = E("EDGE", 0.42), E("EDGER", 0.62), E("MINLEN", 9.0), E("SHORT", 5.0), E("BIT", 2.2), 0.25
X0P, X1P, Y0P, Y1P = 15.0, 282.0, 15.0, 195.0


def plen(q): return float(np.hypot(*np.diff(q, axis=0).T).sum()) if len(q) > 1 else 0.0


class Sheet:
    """One cone of launch angle psi, swept round the axis; rays are lines of constant chi."""

    def __init__(self, V, k):
        self.V, self.k = V, k; f, x = trace([(k + .5) * V.step], phimax=np.pi)[0]
        if f[-1] > np.pi: j = int(np.argmax(f > np.pi)); w = (np.pi - f[j - 1]) / (f[j] - f[j - 1]); f, x = np.r_[f[:j], np.pi], np.r_[x[:j], x[j - 1] + w * (x[j] - x[j - 1])]
        rho = np.exp(x) / 2; a, z = rho * np.sin(f), rho * np.cos(f); s = np.r_[0, np.cumsum(np.hypot(np.diff(a), np.diff(z)))]
        t = np.linspace(0, s[-1], int(s[-1] * V.S / DS) + 2); self.a, self.z, self.x = np.interp(t, s, a), np.interp(t, s, z), np.interp(t, s, x)
        self.da, self.dz = np.gradient(self.a, t), np.gradient(self.z, t); self.whole = f[-1]

    def ray(self, chi):
        """page curve (mm), 3D curve, and signed page distance per radian of chi between neighbouring rays (0 where the sheet is edge-on)."""
        V, c, s = self.V, np.cos(chi), np.sin(chi); P = np.column_stack([self.a * c, self.a * s, self.z])
        fl = lambda D: np.column_stack([D @ V.cam.right, D @ V.cam.up]) @ V.R * [V.S, -V.S]
        T = fl(np.column_stack([self.da * c, self.da * s, self.dz])); C = fl(np.column_stack([-self.a * s, self.a * c, 0 * self.a]))
        return V.page(P), P, (T[:, 0] * C[:, 1] - T[:, 1] * C[:, 0]) / np.maximum(np.hypot(*T.T), 1e-6)

    def folds(self, n=1600):
        """Where the sheet turns edge-on to the eye: all its rays touch this curve. [(page curve, side of the sheet as a unit normal)]"""
        prev, chains = [], []
        for c in np.linspace(0, np.pi, n + 2)[1:-1]:
            q, P, w = self.ray(c); r = np.flatnonzero(w[:-1] * w[1:] < 0); now = []
            for i in r:
                t = w[i] / (w[i] - w[i + 1]); pt = (q[i] + t * (q[i + 1] - q[i]), P[i] + t * (P[i + 1] - P[i]), q[max(i - 8, 0)] / 2 + q[min(i + 9, len(q) - 1)] / 2, i)
                best = min(prev, key=lambda ch: abs(ch[-1][3] - i) + 4 * np.hypot(*(ch[-1][0] - pt[0])), default=None)
                if best is not None and np.hypot(*(best[-1][0] - pt[0])) < 6 and all(best is not o for o in now): best.append(pt); now.append(best)
                else: ch = [pt]; chains.append(ch); now.append(ch)
            prev = now
        out = []
        for ch in chains:
            if len(ch) < 6: continue
            q, P, m = (np.array([p[j] for p in ch]) for j in range(3)); keep = np.r_[True, np.hypot(*np.diff(q, axis=0).T) > 1e-3]; q, P, m = q[keep], P[keep], m[keep]
            if plen(q) < 25 and np.hypot(*(q[0] - q[-1])) < 3: continue          # the little cone where a sheet closes on the axis
            s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; t = np.linspace(0, s[-1], int(s[-1] / DS) + 2); f = lambda A: np.column_stack([np.interp(t, s, A[:, j]) for j in range(A.shape[1])])
            q, P, m = f(q), f(P), f(m); d = np.gradient(q, axis=0); nrm = np.column_stack([-d[:, 1], d[:, 0]]) / np.maximum(np.hypot(*d.T), 1e-9)[:, None]
            out.append((q, P, nrm * np.sign(((m - q) * nrm).sum(1))[:, None]))
        return out


def on_page(q, pad=0.0): return (q[:, 0] > X0P - pad) & (q[:, 0] < X1P + pad) & (q[:, 1] > Y0P - pad) & (q[:, 1] < Y1P + pad)


def cutout(q, a, b):
    """Samples a..b of a page curve; where the curve goes on past the frame, end it exactly on the frame."""
    out = [q[a:b]]
    for i, o, at in ((a, a - 1, 0), (b - 1, b, 1)):
        if not (0 <= o < len(q)) or on_page(q[o:o + 1])[0]: continue
        t = 1.0
        for ax, lo, hi in ((0, X0P, X1P), (1, Y0P, Y1P)):
            for lim in (lo + .004, hi - .004):
                d = q[o, ax] - q[i, ax]
                if d and 0 <= (lim - q[i, ax]) / d < t and (q[o, ax] < lo or q[o, ax] > hi): t = (lim - q[i, ax]) / d
        p = (q[i] + t * (q[o] - q[i]))[None]; out = [p] + out if at == 0 else out + [p]
    return np.vstack(out)


def seen(V, k, q, P, mask, rel=0.03):
    """True where the first sheet met behind the cut plane at page point q is sheet k, at the point P itself."""
    i = np.flatnonzero(mask); out = np.zeros(len(q), bool)
    for part in np.array_split(i, max(1, len(i) // 40000)):
        if not len(part): continue
        _, K, X = V.look(q[part]); tol = 0.004 + rel * np.linalg.norm(P[part], axis=1); out[part] = (K == k) & (np.linalg.norm(X - P[part], axis=1) < tol)
    return out


def bridge(ok, short):
    ok = ok.copy()
    for a, b in runs(~ok):
        if 0 < a and b < len(ok) and b - a <= short: ok[a:b] = True
    return ok


def tour(qs):
    """Greedy nearest-end order, to save pen travel."""
    if len(qs) < 3: return qs
    A = np.array([[q[0], q[-1]] for q in qs]); left = np.ones(len(qs), bool); out, at = [], np.array([X0P, Y0P])
    for _ in qs:
        d = np.hypot(*(A - at).transpose(2, 0, 1)); d[~left] = 1e9; i, e = np.unravel_index(d.argmin(), d.shape); left[i] = False
        out.append(qs[i][::-1] if e else qs[i]); at = out[-1][-1]
    return out


def edges(V, sheets):
    """The cut edges: rays lying in the plane of the cut. Where they crowd (at the lamp, at r = 0) every second one waits, then every fourth."""
    out = {}
    for side, chi in (("a", 0.0), ("b", np.pi)):
        C = {k: s.ray(chi)[0] for k, s in sheets.items()}; ks = sorted(C); lev = {k: (0 if k == M else (k - M) & -(k - M)) or 64 for k in ks}
        for k in ks:
            q = C[k]; step = lev[k]; ok = np.ones(len(q), bool)
            for n in (k - step, k + step):
                if n in C: ok &= cKDTree(C[n]).query(q, distance_upper_bound=2.0)[0] >= (TIGHT if k >= M else TIGHTR)
            ok &= on_page(q); r = [(a, b) for a, b in runs(bridge(ok, int(4 / DS))) if (b - a) * DS > 8]
            out[k, side] = [cutout(q, a, b) for a, b in r]
    return out


def piece():
    V = Nest(S, CX, CY, ELEV, ROLL, M, First()); B = frame(CX, CY, S); ks = range(int(np.pi / V.step + .5)); lamp = V.page(np.array([[0, 0, np.exp(X0) / 2]]))[0]
    sheets = {k: Sheet(V, k) for k in ks if (k + .5) * V.step < np.pi - 0.02}; lay = {BLACK: [], RED: []}; pen = lambda k: RED if k < M else BLACK
    cut = edges(V, sheets)
    for (k, _), qs in cut.items(): lay[pen(k)] += qs
    tree = cKDTree(np.vstack([q for qs in cut.values() for q in qs])); near = lambda q: tree.query(q, distance_upper_bound=2.0)[0]
    for k, sh in sheets.items() if E("FOLDS", 1) else []:                                # where a sheet turns edge-on
        for q, P, nrm in sh.folds():
            ok = on_page(q); ok = ok & seen(V, k, q + 0.10 * nrm, P, ok, 0.12) & (near(q) >= EDGE); new = [cutout(q, a, b) for a, b in runs(bridge(ok, 12)) if (b - a) * DS >= MINLEN]
            if new: lay[pen(k)] += new; tree = cKDTree(np.vstack([tree.data] + new))
    for k, sh in sheets.items():
        black = k >= M; ins = sh.x < 0; tight = np.where(ins, TIGHTIN, TIGHT) if black else TIGHTR; jobs = []; n = len(sh.x)
        for L in range(1, 11):
            d = np.pi / 2 ** L
            for j in range(1, 2 ** L, 2):
                q, P, w = sh.ray(j * d); g = np.abs(w) * d; ok = on_page(q) & (g >= tight)
                if ok.sum() * DS > BIT and g[ok].max() >= (G_IN if black else G_RED): jobs.append((q, P, ok, g))
        if not jobs: continue
        see = seen(V, k, np.vstack([j[0] for j in jobs]), np.vstack([j[1] for j in jobs]), np.concatenate([j[2] for j in jobs])).reshape(-1, n)
        for (q, P, ok, g), v in zip(jobs, see):
            v = bridge(v & (near(q) >= (EDGE if black else EDGER)), 4)
            for a, b in runs(v):
                held = lambda i: i < 0 or i >= n or ok[i] or not on_page(q[i:i + 1])[0]        # this end is a true one: frame, r = 0 or an edge in front
                rim = on_page(q[max(a - 1, 0):a]).all() != on_page(q[b:b + 1]).all();      # leaves the sheet at one end only
                close = np.hypot(*(q[a] - lamp)) < 30
                tiny = max(BIT if black else 1.4 * BIT, 8.0 * (rim and not black), 5.0 * close) if held(a - 1) and held(b) else MINLEN
                want = G_OUT if black else G_RED; deep = ins[a:b].all()                # deep: this whole stretch lies inside r = 2
                if deep and g[a:b].mean() >= G_IN and plen(q[a:b]) >= SHORT: lay[pen(k)].append(cutout(q, a, b)); continue
                if not deep and plen(q[a:b]) >= tiny and g[a:b][~ins[a:b]].mean() >= want: lay[pen(k)].append(cutout(q, a, b)); continue
                c = a + int(np.argmax(ins[a:b]))                                      # too close outside: this ray is first shown where it passes r = 2
                if ins[a:b].any() and plen(q[c:b]) >= SHORT and g[c:b].mean() >= G_IN: lay[pen(k)].append(cutout(q, c, b))
    w = lambda qs: [np.column_stack([(q[:, 0] - CX) / S, (CY - q[:, 1]) / S]) for q in tour(qs)]
    return {"layers": [("light that falls in", BLACK, w(lay[BLACK])), ("light that escapes", RED, w(lay[RED]))], "bounds": B}
