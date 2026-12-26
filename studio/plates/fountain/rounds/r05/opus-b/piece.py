"""FOUNTAIN, round 5, line opus-b: "Down the throat", finished. Light from a lamp at r = 2.1M, drawn from the lamp to the frame or to r = 0.

Chart (through.py): x = ln(2 rho); r = 1 + cosh x outside the horizon, r = 1 + cos x inside; page radius ~ e^x. Every line is one light ray.
Face: rays in the plane of the cut through lamp and hole; equal steps of launch angle, halved again and again as the pen finds room.
Walls: nine sheets (cones of light swept round the lamp-hole axis) seen through hollows left in that plane.
weld.py: how a line begins where the pen first has room for it."""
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
from view import Nest, HMIN
from weld import Ink, plen, ease, finish_end

E = lambda k, v: float(os.environ.get("FT_" + k, v))             # experiment overrides; the defaults are the plate
S, CX, CY, ELEV, ROLL, M = E("S", 117), E("CX", 118), E("CY", 176), E("ELEV", 26), E("ROLL", -28), int(E("M", 6))
T_RED, T_OUT, T_BACK, T_RIM, T_END = E("TRED", .62), E("TOUT", .78), E("TBACK", .62), E("TRIM", .455), E("TEND", .45)
ESC = escape_angle(); SPREAD_IN, SPREAD_BACK, SPREAD_RED = E("SPREADIN", 0), E("SPREADBACK", .4), E("SPREADRED", .25)
CLOSE = E("CLOSE", 8.5)                     # mm on the page
SPREAD, FRONT, DS, MINL = E("SPREAD", .6), ESC * (3 + 5 / 16) / 3, 0.25, E("MINL", 16); TIP, REDL = E("TIP", 1.3), E("REDL", 44)     # mm: least length of a ray that reaches r = 0, of a red ray
OPEN = {+1: (int(E("R0", 8)), int(E("R1", 14))), -1: (int(E("L0", 7)), int(E("L1", 15)))}        # cells first..last-1 that are hollow, right (+1) and left (-1)
X0P, X1P, Y0P, Y1P, GOLD = 15.0, 282.0, 15.0, 195.0, 0.618034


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


def bridge(ok, short):
    ok = ok.copy()
    for a, b in runs(~ok):
        if 0 < a and b < len(ok) and b - a <= short: ok[a:b] = True
    return ok


def long_runs(bad, n):
    """True only inside runs of more than n samples."""
    out = np.zeros(len(bad), bool)
    for a, b in runs(bad): out[a:b] = b - a > n
    return out


def law(x, black, back=False):
    """Least distance (mm) between two rays. Outside r = 2 it is constant; inside it shrinks with x, the proper time left before r = 0."""
    t = np.where(x > 0, T_BACK if back else T_OUT, T_RIM + (T_END - T_RIM) * np.minimum(-x / np.pi, 1)) if black else np.full(len(x), T_RED)
    return t


def order(i, m, x, black, dl=99.0, back=False):
    """Factor 1..2 by which ray i of the m rays of a level waits: the rays of one level do not all start at one distance, so tone has no steps."""
    return 2.0 ** ((min(i, m - 1 - i) if back else i) * GOLD % 1 * np.where((x > 0) | (not black), (SPREAD_BACK if back else SPREAD) if black else SPREAD_RED, SPREAD_IN) * (dl >= 7))


class Face:
    """The rays that lie in the plane of the cut."""

    def __init__(self, V): self.V, self.c = V, {}

    def load(self, psis):
        todo = [p for p in psis if p not in self.c]
        for part in [todo[i:i + 200] for i in range(0, len(todo), 200)]:
            for p, (f, x) in zip(part, trace(part, xmax=2.2, phimax=2 * np.pi)):
                r = np.exp(x) / 2; s = np.r_[0, np.cumsum(np.hypot(np.diff(r), r[1:] * np.diff(f)))]; t = np.linspace(0, s[-1], int(s[-1] * S / DS) + 2)
                self.c[p] = np.interp(t, s, f), np.interp(t, s, x)

    def get(self, p, side):
        if p <= 0 or p > np.pi - 1e-9:
            x = np.linspace(X0, 2.2, 1200) if p <= 0 else np.linspace(X0, -np.pi, 700); f = np.zeros(len(x)); r = np.exp(x) / 2
        else: f, x = self.c[p]; r = np.exp(x) / 2
        return self.V.page(np.column_stack([side * r * np.sin(f), 0 * r, r * np.cos(f)])), f, x


class Plate:
    def __init__(self):
        self.V = V = Nest(S, CX, CY, ELEV, ROLL, M, First()); self.st = V.step; self.face = Face(V); self.lamp = V.page(np.array([[0, 0, np.exp(X0) / 2]]))[0]
        self.face.load([FRONT]); f, x = self.face.c[FRONT]; self.lap = lambda ph: np.interp(ph, f, np.exp(x) / 2, right=0.0)   # outer edge of the layer in front
        self.lay = {BLACK: [], RED: []}

    def under(self, P):
        """P on the cut plane: True where the right-hand light, gone round behind the hole, lies in front."""
        ph = np.mod(np.arctan2(P[:, 0], P[:, 2]), 2 * np.pi); return (ph > np.pi - .03) & (np.hypot(P[:, 0], P[:, 2]) < self.lap(ph))

    def fan(self, side):
        """The rays of one side of the cut plane: (launch angle, distance to its coarser neighbours or None, level, number in its level, rays in
        that level, True if it lies in a hollow). Every stretch between two sheets is halved again and again: equal steps."""
        st = self.st; lo, hi = OPEN[side]; p0 = (hi + .5) * st; out = [((k + .5) * st, None, 0, k, 1, False) for k in range(hi + 1)]
        def halve(a, w, levels, first, shut=False, last=99):
            return [(a + i * w / 2 ** L, w / 2 ** L, first(L), i // 2, 2 ** (L - 1), shut) for L in levels for i in range(1, 2 ** L, 2) if 2 ** L - i < 2 ** 7 or L < last]
        out += [(0.0, st / 2, 1, 0, 1, False)] * (side > 0) + halve(0.0, st / 2, range(1, 7), lambda L: L + 1)               # beside the ray that goes straight out
        for k in range(hi): out += halve((k + .5) * st, st, range(1, 11 if k == M - 1 else 7), lambda L: L, lo <= k < hi)
        out += [(np.pi, None, 0, 8, 1, False)] * (side > 0) + halve(p0, np.pi - p0, range(1, int(E("LMAX", 14))), lambda L: L / 4 if L < 4 else L - 3, False, 8)   # down to straight in
        return [o for o in out if abs(o[0] - ESC) > 1e-6]                                          # but not the ray that would circle at r = 3 for ever

    def plane(self):
        """All rays of the cut plane: the lips of the hollows first, then halves, quarters ... of the step in the solid parts."""
        out = []; st = self.st; inner = lambda p: 0 < p < np.pi - 1e-9
        for side in (1, -1):
            jobs = self.fan(side); self.face.load([p for p, *_ in jobs if inner(p)] + [p + s * d for p, d, *_ in jobs for s in (-1, 1) if inner(p + s * (d or st)) for d in (d or st,)])
            for p, d, L, i, m, shut in jobs:
                q, f, x = self.face.get(p, side); black = p > ESC; ok = on_page(q)
                if side > 0 and p < FRONT or side < 0: ok &= f < np.pi
                if side < 0: ok &= ~self.under(np.column_stack([-np.sin(f), 0 * f, np.cos(f)]) * (np.exp(x) / 2)[:, None])
                if shut: ok &= np.exp(x) / 2 * S < CLOSE if side > 0 else False                          # near r = 0 the hollows are too narrow to look into
                if not ok.any(): continue
                dl = np.hypot(*(q - self.lamp).T); g = np.full(len(q), np.nan); g[ok] = 99.0; lap = side > 0 and abs(p - FRONT) < 1e-9
                for v in (p - (d or st), p + (d or st)): g[ok] = np.minimum(g[ok], cKDTree(self.face.get(min(abs(v), np.pi), side if v >= 0 else -side)[0]).query(q[ok], distance_upper_bound=20)[0])
                if d: k = ok & (np.nan_to_num(g) >= law(x, black) * (1 if lap else order(i, m, x, black, dl)))
                else: low = (i & -i) if i else 8; k = ok & ((dl > 9) | (dl * st * min(low, 8) > .5)) & ((x > 0) | (side < 0) | (not inner(p)) | (np.nan_to_num(g) * min(low, 8) >= T_END))     # at the lamp and at r = 0 the lips crowd: every second one waits
                for a, b in runs(bridge(k, 16)):
                    corner = 0 < a and b < len(q) and not on_page(q[a - 1:a])[0] and not on_page(q[b:b + 1])[0]          # from frame to frame, across a corner
                    if (b - a) * DS >= ((3 if corner else TIP if x[b - 1] < -3.1 else MINL if black else REDL) if d else 3): out.append((q, a, b, black, .1 if lap else L, "lap" if lap else "face", g))
        return out


class Sheet:
    """One cone of launch angle psi, swept round the axis; rays are lines of constant chi."""

    def __init__(self, V, k):
        self.V, self.k = V, k; f, x = trace([(k + .5) * V.step], phimax=np.pi)[0]
        if f[-1] > np.pi: j = int(np.argmax(f > np.pi)); w = (np.pi - f[j - 1]) / (f[j] - f[j - 1]); f, x = np.r_[f[:j], np.pi], np.r_[x[:j], x[j - 1] + w * (x[j] - x[j - 1])]
        rho = np.exp(x) / 2; a, z = rho * np.sin(f), rho * np.cos(f); s = np.r_[0, np.cumsum(np.hypot(np.diff(a), np.diff(z)))]
        t = np.linspace(0, s[-1], int(s[-1] * V.S / DS) + 2); self.a, self.z, self.x = np.interp(t, s, a), np.interp(t, s, z), np.interp(t, s, x)
        self.da, self.dz = np.gradient(self.a, t), np.gradient(self.z, t)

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


def walls(self):
    """The sheets seen through the hollows."""
    V = self.V; out = []; ks = sorted({k for lo, hi in OPEN.values() for k in range(lo, hi + 1)}); sheets = {k: Sheet(V, k) for k in ks}

    def seen(k, q, P, mask, rel=0.03):
        i = np.flatnonzero(mask); res = np.zeros(len(q), bool)
        if not len(i): return res
        C = V.cut(q[i]); ph = np.arctan2(np.abs(C[:, 0]), C[:, 2]); k0 = np.floor(V.level(C)); right = C[:, 0] > 0
        hollow = np.where(right, (k0 >= OPEN[1][0]) & (k0 < OPEN[1][1]) & (np.linalg.norm(C, axis=1) * S > CLOSE), (k0 >= OPEN[-1][0]) & (k0 < OPEN[-1][1])) & ((k0 == k) | (k0 == k - 1)) & ~self.under(C); i = i[hollow]
        for part in np.array_split(i, max(1, len(i) // 40000)):
            if not len(part): continue
            _, K, X = V.look(q[part]); res[part] = (K == k) & (np.linalg.norm(X - P[part], axis=1) < 0.004 + rel * np.linalg.norm(P[part], axis=1))
        return res

    for k, sh in sheets.items():
        for q, P, nrm in sh.folds():
            ok = on_page(q); ok = seen(k, q + .1 * nrm, P, ok, .12)
            out += [(q, a, b, True, 0, "fold", None) for a, b in runs(bridge(ok, 12)) if (b - a) * DS >= 6]
        jobs = []; n = len(sh.x)
        for L in range(1, 11):
            d = np.pi / 2 ** L
            for j in range(1, 2 ** L, 2):
                q, P, w = sh.ray(j * d); ok = on_page(q) & (np.abs(w) * d >= law(sh.x, True, True) * order(j // 2, 2 ** (L - 1), sh.x, True, 99., True))
                if ok.sum() * DS > 3: jobs.append((q, P, ok, L, np.abs(w) * d))
        see = seen(k, np.vstack([j[0] for j in jobs]), np.vstack([j[1] for j in jobs]), np.concatenate([j[2] for j in jobs])).reshape(-1, n)
        for (q, P, ok, L, g), v in zip(jobs, see): out += [(q, a, b, True, L, "wall", g) for a, b in runs(bridge(v, 6)) if (b - a) * DS >= 3]
    return out


def join(self, items):
    """Give every line its true ends, coarse rays first."""
    ink, stats, kinds, out = Ink(), [], {}, []; rank = dict(lap=0, face=1, fold=2, wall=3)
    for L in sorted({it[4] for it in items}):
        new = []
        todo = sorted((it for it in items if it[4] == L), key=lambda it: rank[it[5]])[::-1]
        while todo:
            q, a, b, black, _, kd, g = todo.pop(); n = len(q)
            if kd in ("wall", "fold"):                                             # a line that hugs an edge is that edge: keep only what stands clear of it
                clear = ~ink.hugs(q[a:b]); far = [(a + i, a + j) for i, j in runs(clear | ~long_runs(~clear, 10)) if j - i > (24 if kd == "fold" else 12)]
                if far != [(a, b)]: todo += [(q, i, j, black, L, kd, g) for i, j in far if (i, j) != (a, b)]; continue
            if kd == "wall" and (b - a) * DS < 8 and np.hypot(*(q[a] - [CX, CY])) < 13 and q[a, 0] > CX - 4: continue     # no scraps under r = 0
            true = lambda i: not 0 <= i < n or not on_page(q[i:i + 1])[0]; c = cutout(q, a, b); ends = [("true",), ("true",)]
            if L > 0 or kd == "fold":
                g = None if g is None else np.where(np.hypot(*(q - self.lamp).T) < 14, np.nan, g)
                ends = [finish_end(q, a, g, ink, true(a - 1)), finish_end(q[::-1], n - b, None if g is None else g[::-1], ink, true(b))]
                if kd == "face" and (b - a) * DS < MINL and np.hypot(*(q[b - 1] - [CX, CY])) > 3 and any(e[0] in ("ease", "open") for e in ends): continue
                if kd == "wall" and any(e[0] in ("ease", "open", "own") for e in ends) and (b - a) * DS < 14: continue
                c = cutout(q, a - (len(ends[0][1]) if ends[0][0] == "own" else 0), b + (len(ends[1][1]) if ends[1][0] == "own" else 0))
                for turn in (0, 1):
                    if ends[turn][0] == "edge": c = np.vstack([ends[turn][1], c])
                    if ends[turn][0] == "ease": c = ease(c, ends[turn][1], stats)
                    c = c[::-1]
            for e in ends: kinds[kd, e[0]] = kinds.get((kd, e[0]), 0) + 1
            if kd in ("fold", "lap") or L == 0: ink.add([c], True)
            else: new.append(c)
            out.append((c, black))
        ink.add(new)
    self.stats, self.kinds = stats, kinds; return out


def tour(qs):
    """Greedy nearest-end order, to save pen travel."""
    if len(qs) < 3: return qs
    A = np.array([[q[0], q[-1]] for q in qs]); left = np.ones(len(qs), bool); out, at = [], np.array([X0P, Y0P])
    for _ in qs:
        d = np.hypot(*(A - at).transpose(2, 0, 1)); d[~left] = 1e9; i, e = np.unravel_index(d.argmin(), d.shape); left[i] = False
        out.append(qs[i][::-1] if e else qs[i]); at = out[-1][-1]
    return out


def piece():
    A = Plate(); lines = join(A, A.plane() + walls(A)); s = np.array(A.stats); w = lambda qs: [np.column_stack([(q[:, 0] - CX) / S, (CY - q[:, 1]) / S]) for q in tour(qs)]
    print("line ends", A.kinds, "| led out of a neighbour:", len(s), "ends, off their path by mean / 95% / max mm", *np.round([s[:, 0].mean(), np.percentile(s[:, 0], 95), s[:, 0].max()], 2))
    return {"layers": [("light that falls in", BLACK, w([q for q, b in lines if b])), ("light that escapes", RED, w([q for q, b in lines if not b]))], "bounds": frame(CX, CY, S)}


def quick(strokes, path, dpi=150):
    fig, ax = plt.subplots(figsize=(W / 25.4, H / 25.4))
    for q, c in strokes: ax.plot(q[:, 0], q[:, 1], color=c, lw=.75, solid_capstyle="round")
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_aspect("equal"); ax.axis("off"); fig.subplots_adjust(0, 0, 1, 1); fig.savefig(path, dpi=dpi); plt.close(fig)
