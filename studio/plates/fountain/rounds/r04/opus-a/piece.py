"""FOUNTAIN r04, line opus-a: "Poured". The anchor r03/fable (the nest of light shells, cut open), carried through the horizon to r = 0.

Same view, scale and nest as the anchor. New: one chart for outside and inside (through.py), so every captured ray crosses r = 2 head on
and runs on towards the singularity. No ball, no outline: at r = 2 the pen changes and the pen spacing tightens, nothing else.
Every stroke is a piece of one light ray. Order of drawing: cut edges of the shells, the escaping fan, the stream of light launched
downward, then the rays on the shells behind the cut.   FT_INSIDE=black gives the two-pen version.
"""
import os
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nest import *          # noqa: F401,F403
from lens import BLACK, RED, BLUE, runs
from draw import frame, resample

E = lambda k, v: float(os.environ.get("FT_" + k, v))
M = int(E("M", 6))                             # shells inside the escape cone, per side: equal steps of launch angle
NCHI = int(E("NCHI", 512))                     # rays on half a shell, equal steps round the axis (a power of 2)
DOWN = np.radians(E("DOWN", 62))               # light launched downward: a solid stream in the plane of the cut
NFINE = int(E("NFINE", 256))                   # rays on each side of the stream (a power of 2)
WIDE, NEAR = E("WIDE", 0.79), E("NEAR", 0.47)    # mm a new line needs on both sides: far from the hole, deep inside it
RWIDE = E("RWIDE", 0.55)                       # the same for the red light
TOUCH = E("TOUCH", 0.38)                       # mm: a line squeezed below this has run into its neighbour and stops
FREE, HALF, WHOLE = E("FREE", 9), E("HALF", 11), E("WHOLE", 2)   # mm: least length of a line with a free start, with one, with none
BUTT = E("BUTT", 2.0)                          # mm: a line this close to the edge it meets runs up to it
FLOAT = E("FLOAT", 18)                         # mm: least length of a line with both ends in open paper
LONGRED = E("LONGRED", 35)                     # mm: least length of a red line
TOL = E("TOL", 0.2)
DEEP = E("DEEP", 6)                            # units of R behind the cut: light farther than this is too thin to draw
LEVELS = [16, 8, 4, 2, 1]                       # the escaping fan: 16 rays per shell step, drawn coarse to fine
INSIDE = {"black": BLACK, "blue": BLUE}[os.environ.get("FT_INSIDE", "blue")]
MM = 0.2                                       # mm between samples
PX = 0.2                                       # mm per pixel of the visibility map
STEP = escape_angle() / M
PSI = (np.arange(int(np.pi / STEP)) + 0.5) * STEP


def shell_map(nest):
    """For each spot of the page: the shell seen there and how far behind the cut plane it lies."""
    f = HERE / "drafts" / f"map{M}.npz"
    if f.exists():
        z = np.load(f); return z["K"], z["D"]
    gx, gy = np.meshgrid(np.arange(14, 283, PX) + PX / 2, np.arange(14, 196, PX) + PX / 2); X0 = on_cut(np.stack([gx, gy], -1)).reshape(-1, 3)
    cell = lambda X: np.floor(nest.psi(X) / STEP - 0.5).astype(int)
    c0 = cell(X0); K = np.full(len(X0), -99); D = np.full(len(X0), np.inf); live = np.arange(len(X0)); s = np.r_[0, np.geomspace(1.5e-3, 400, 300)]
    for a, b in zip(s[:-1], s[1:]):
        c = cell(X0[live] + b * FWD); h = c != c0[live]; i = live[h]
        if len(i):
            lo, hi = np.full(len(i), a), np.full(len(i), b)
            for _ in range(10):
                m = (lo + hi) / 2; same = cell(X0[i] + m[:, None] * FWD) == c0[i]; lo, hi = np.where(same, m, lo), np.where(same, hi, m)
            K[i] = np.maximum(c0[i], cell(X0[i] + hi[:, None] * FWD)); D[i] = hi
        live = live[~h]
    K, D = K.reshape(gx.shape).astype(np.int16), D.reshape(gx.shape).astype(np.float32); np.savez_compressed(f, K=K, D=D); return K, D


STOPS = []                                     # rays that end on the horizon: must stay empty


class Ink:
    """Distance to the ink already on the sheet, known up to 1 mm."""
    PXI, FAR = 0.08, 1.0

    def __init__(self):
        n = int(np.ceil(self.FAR / self.PXI)); g = np.arange(-n, n + 1); x, y = np.meshgrid(g, g); d = np.hypot(x, y) * self.PXI; k = d < self.FAR
        self.dx, self.dy, self.d = x[k], y[k], d[k].astype(np.float32); self.a = np.full((int(212 / self.PXI) + 60, int(299 / self.PXI) + 60), self.FAR, np.float32)

    def ij(self, q): return (np.clip(q[:, 1] / self.PXI, 20, self.a.shape[0] - 20).astype(int), np.clip(q[:, 0] / self.PXI, 20, self.a.shape[1] - 20).astype(int))
    def gap(self, q): return self.a[self.ij(q)]

    def add(self, q):
        i, j = self.ij(q); ii, jj = (i[:, None] + self.dy).ravel(), (j[:, None] + self.dx).ravel()
        ok = (ii >= 0) & (jj >= 0) & (ii < self.a.shape[0]) & (jj < self.a.shape[1]); np.minimum.at(self.a, (ii[ok], jj[ok]), np.broadcast_to(self.d, (len(i), len(self.d))).ravel()[ok])


def bridge(ok, n):
    ok = ok.copy()
    for a, b in runs(~ok):
        if b - a <= n and a > 0 and b < len(ok): ok[a:b] = True
    return ok


def plen(q):
    return np.hypot(*np.diff(q, axis=0).T).sum() if len(q) > 1 else 0.0


def first_light(psi):
    """(phi, R) of a ray up to the axis behind the hole, where it meets its mirror twin: the light that gets there first."""
    F, X = ray(psi); k = np.searchsorted(F, np.pi)
    if k < len(F): X = np.r_[X[:k], np.interp(np.pi, F, X)]; F = np.r_[F[:k], np.pi]
    R = np.exp(X) / 2; far = np.flatnonzero(R > 60); k = far[0] if len(far) else len(R); return F[:k], R[:k]


def space(F, R, chi):
    P = np.column_stack([R * np.sin(F) * np.cos(chi), R * np.sin(F) * np.sin(chi), R * np.cos(F)]); return resample(P, MM / S)


def on_sheet(q, pad=0.1):
    return (q[:, 0] > 15 - pad) & (q[:, 0] < 282 + pad) & (q[:, 1] > 15 - pad) & (q[:, 1] < 195 + pad)


def at_frame(p):
    return p[0] < 15.3 or p[0] > 281.7 or p[1] < 15.3 or p[1] > 194.7


def piece():
    nest = Nest(); K, D = shell_map(nest); B = frame(CX, CY, S); esc = escape_angle(); red = PSI < esc
    line = [first_light(p) for p in PSI]; ink = Ink(); lay = {"out": [], "in": [], "red": []}; tips = {"a": [], "z": []}
    lamp = page([[0, 0, np.exp(x_of_r(R0)) / 2]])[0]

    def shell_ray(k, chi):
        """Visible pieces of the ray at azimuth chi on shell k: (page polyline, R along it)."""
        P = space(*line[k], chi); q = page(P); on = on_sheet(q)
        if on.any():
            i, j = ((q[on, 1] - 14) / PX).astype(int), ((q[on, 0] - 14) / PX).astype(int); d = P[on, 1] / FWD[1]; see = np.zeros(on.sum(), bool)
            for di, dj in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):         # one pixel of tolerance
                a, b = np.clip(i + di, 0, K.shape[0] - 1), np.clip(j + dj, 0, K.shape[1] - 1)
                see |= (K[a, b] == k) & (np.abs(D[a, b] - d) < 0.03 + TOL * d) & (d < DEEP)
            on[on] = see; on = bridge(on, 8)
        rr = np.linalg.norm(P, axis=1); return [(q[a:b], rr[a:b], b > len(q) - 9) for a, b in runs(on) if b - a > 5]

    def draw(q, R, escapes):
        if escapes: lay["red"].append(q)
        else:
            i = R < 0.5
            for name, side in (("in", i), ("out", ~i)):                                   # the pen changes on r = 2 and nowhere else
                for a, b in runs(side):
                    if plen(q[a:b]) > 1.2: lay[name].append(q[max(a - 1, 0):b + 1] if name == "in" else q[a:b])
        ink.add(q)

    def put(q, R, escapes, need, touch, short=None, focus=False, strict=True):
        """Draw the longest stretch of q that keeps clear of the ink on the sheet. A piece that starts in open paper must be long;
        one that runs from edge to edge may be short."""
        g = ink.gap(q); best = None; n0 = len(q); near = int(BUTT / MM)
        for a, z in runs(g >= touch):
            ok = np.flatnonzero(g[a:z] >= need[a:z])
            if not len(ok): continue
            a += ok[0]; join, meet = a <= near, n0 - z <= near and not (focus and z < n0)
            if join: a = int(np.argmin(g[:a + 1])) if g[:a + 1].min() < 0.3 else 0        # starts ON the edge it comes out from
            if meet: z = z + int(np.argmin(g[z:])) + 1 if z < n0 and g[z:].min() < 0.3 else n0   # ends ON the edge it goes behind
            if escapes and not (meet and at_frame(q[-1])): continue                        # escaping light reaches the frame, or is not drawn
            n = plen(q[a:z]); least = short or (LONGRED if escapes else (WHOLE if meet else HALF) if join else FREE if meet else FLOAT)
            e = min(z, n0) - 1; past = R[a:z] < 0.5
            if not escapes and (g[a:z] < 0.62 * need[a:z]).mean() > (0.25 if strict else 0.45): continue             # no long run squeezed against a neighbour
            if strict and not meet and not escapes and R[a] > 0.5 and past.any() and plen(q[a:z][past]) < 8: continue     # no ray stops just inside r = 2
            if strict and not meet and not escapes and R[a] > 0.5 and 0.5 <= R[e] < 0.53: continue                         # nor on it
            if n < 14 and np.hypot(*(q[a] - lamp)) < 30: continue                                         # no stubs at the lamp
            if strict and not join and tips["z"] and np.hypot(*(np.array(tips["z"]) - q[a]).T).min() < 1.4: continue     # two rays never look like one broken line
            if strict and not meet and tips["a"] and np.hypot(*(np.array(tips["a"]) - q[e]).T).min() < 1.4: continue
            if not strict and not escapes:                                                             # second pass: mend instead of refusing
                if not join and tips["z"] and np.hypot(*(np.array(tips["z"]) - q[a]).T).min() < 1.4: a = min(a + 15, e)
                if not meet and tips["a"] and np.hypot(*(np.array(tips["a"]) - q[e]).T).min() < 1.4: z = max(z - 15, a + 2)
                if not meet and R[a] > 0.5 and R[z - 1] < 0.53:                                           # carried through r = 2 until it runs into its neighbour
                    while z < n0 - 1 and g[z] > 0.24 and (R[z] >= 0.5 or plen(q[a:z][R[a:z] < 0.5]) < 5): z += 1
                    if R[z - 1] >= 0.5: continue
                n = plen(q[a:z])
            if n >= least and (best is None or n > best[0]): best = (n, a, z, join, meet)
        if best is None: return False
        _, a, z, join, meet = best
        if not join: tips["a"].append(q[a])
        if not meet: tips["z"].append(q[z - 1])
        if not escapes and not meet and R[a] > 0.5 and 0.5 <= R[z - 1] < 0.515: STOPS.append(tuple(np.round(q[z - 1], 1)))
        draw(q[a:z], R[a:z], escapes); return True

    def law(R, escapes):
        return np.full(len(R), RWIDE) if escapes else np.where(R < 0.5, NEAR, WIDE)      # one step, at the horizon

    def in_cut(psi):
        """The two rays of one shell in the plane of the cut. Where they meet behind the hole they are one unbroken line."""
        F, R = first_light(psi); a, b = space(F, R, 0.0), space(F, R, np.pi)
        whole = [np.vstack([a, b[::-1]])] if F[-1] >= np.pi else [a, b]
        for P in whole:
            q = page(P); rr = np.linalg.norm(P, axis=1)
            for u, v in runs(on_sheet(q)):
                if v - u < 6: continue
                back = psi < esc and at_frame(q[u]) and not at_frame(q[v - 1]); w = slice(u, v)       # light runs from the lamp to the frame
                yield (q[w][::-1], rr[w][::-1]) if back else (q[w], rr[w])

    up = [k for k in range(len(PSI)) if PSI[k] < DOWN]
    for k in sorted(up, key=lambda k: -((k + 1) & -(k + 1))):                            # the cut edges of the shells
        for q, R in in_cut(PSI[k]): put(q, R, red[k], np.full(len(q), 0.45), 0.34, 3)
    for i in [0] + [i for m in LEVELS for i in range(m, (2 * M + 1) * LEVELS[0] // 2, m if m == LEVELS[0] else 2 * m)]:       # the light that escapes: one fan, equal steps, in the cut
        psi = i * STEP / LEVELS[0]
        if i == 0: R = np.exp(np.linspace(x_of_r(R0), 3, 900)) / 2; P = resample(np.column_stack([0 * R, 0 * R, R]), MM / S); todo = [(page(P), np.linalg.norm(P, axis=1))]
        else: todo = list(in_cut(psi))
        for q, R in todo:
            ok = on_sheet(q)
            for u, v in runs(ok): put(q[u:v], R[u:v], psi < esc, law(R[u:v], psi < esc), TOUCH, None if psi < esc else 20)
    n0 = int(np.ceil(DOWN / STEP - 0.5)); half = np.pi - (n0 + 0.5) * STEP                      # the stream: light launched downward, equal steps
    def stream(i):                                                                      # i = 0 straight in, i = -N, N the first shells
        if i == 0:
            R = np.exp(np.linspace(x_of_r(R0), XS, 900)) / 2; P = resample(np.column_stack([0 * R, 0 * R, R]), MM / S); return page(P), np.linalg.norm(P, axis=1)
        F, R = first_light(np.pi - abs(i) * half / NFINE); P = space(F, R, 0.0 if i > 0 else np.pi); return page(P), np.linalg.norm(P, axis=1)
    steps = [0, NFINE, -NFINE] + [t * i for m in 2 ** np.arange(int(np.log2(NFINE)) - 1, -1, -1) for i in range(m, NFINE, 2 * m) for t in (1, -1)]
    steps += [t * i / 2 ** n for n in (1, 2, 3, 4) for i in range(1, 6, 2) for t in (1, -1)]      # halved again beside the ray that goes straight in
    # Two passes: first the rays that run clean from end to end, then, only where paper is still free, the others.
    drawn, ready = set(), {}
    for strict in (True, False):
        for i in steps:
            if i not in ready: q, R = stream(i); ready[i] = [(q[u:v], R[u:v]) for u, v in runs(on_sheet(q))]
            for n, (q, R) in enumerate(ready[i]):
                if (i, n) not in drawn and put(q, R, False, law(R, False), TOUCH, 0.1 if abs(i) in (0, NFINE) else 6 if abs(i) < 6 else FREE, strict=strict): drawn.add((i, n))
    order = [(k, j) for m in 2 ** np.arange(int(np.log2(NCHI)) - 1, -1, -1) for k in up + [n0, n0 + 1] if not red[k] for j in range(m, NCHI, 2 * m)]
    drawn, ready = set(), {}
    for strict in (True, False):                                                        # the shells behind the cut
        for k, j in order:
            if (k, j) not in ready: ready[k, j] = shell_ray(k, np.pi * j / NCHI)
            for n, (q, R, end) in enumerate(ready[k, j]):
                if (k, j, n) not in drawn and put(q, R, red[k], law(R, red[k]), TOUCH, 5.5 if end else None, focus=end, strict=strict): drawn.add((k, j, n))
    def tangent(q): d = np.gradient(q, axis=0); return d / np.maximum(np.hypot(*d.T), 1e-9)[:, None]
    every = lay["out"] + lay["in"] + lay["red"]; own = np.concatenate([np.full(len(q[::4]), i) for i, q in enumerate(every)])
    tree, dirs = cKDTree(np.vstack([q[::4] for q in every])), np.vstack([tangent(q)[::4] for q in every])
    for name, first in (("out", 0), ("in", len(lay["out"]))):                          # no lone hair in a white window
        keep = []
        for i, q in enumerate(lay[name], first):
            c = len(q) // 2; near = [n for n in tree.query_ball_point(q[c], 1.8) if own[n] != i and abs(dirs[n] @ tangent(q)[c]) > 0.94]
            if plen(q) >= 14 or len(set(own[near])) >= (2 if plen(q) > 3 else 3): keep.append(q)
        lay[name] = keep
    if os.environ.get("FT_REPORT"):
        Rq = lambda p: np.linalg.norm(on_cut(np.asarray(p, float)))
        starts = np.array([q[0] for q in lay["in"]] + [q[-1] for q in lay["in"]]); short = [plen(q) for n in lay for q in lay[n]]
        print("black strokes", len(lay["out"]), "| blue strokes that carry on a black one", sum(np.hypot(*(np.array([q[-1] for q in lay["out"]] + [q[0] for q in lay["out"]]) - q[0]).T).min() < 0.45 for q in lay["in"]), "of", len(lay["in"]),
              "| red ends off the frame", sum(not at_frame(q[-1]) for q in lay["red"]), "| strokes under 5 mm", sum(x < 5 for x in short), "under 3 mm", sum(x < 3 for x in short), "| rays stopped ON r = 2:", STOPS)
    w = lambda qs: [np.column_stack([(q[:, 0] - CX) / S, (CY - q[:, 1]) / S]) for q in qs]
    return {"layers": [("light that falls in, still outside", BLACK, w(lay["out"])), ("the same light inside the horizon", INSIDE, w(lay["in"])),
                       ("light that escapes", RED, w(lay["red"]))], "bounds": B}
