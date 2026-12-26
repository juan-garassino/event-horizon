"""A cubic lattice of space, a moment after it was straight: every point of it has been falling freely into a Schwarzschild
hole (M = 1). Exact in Gullstrand-Painleve coordinates, whose slices of constant time are flat Euclidean space outside and
inside the horizon, so a plain perspective drawing is a true drawing. Rods are followed through the horizon (the pen turns
red at r = 2) to the singularity. The hole is shown cut open through its centre; rings are shells of equal time left."""
import numpy as np
from scipy.spatial import cKDTree
from lens import BLACK, RED, densify, length, runs

T_FALL = 5.0                                    # M; time on the falling clocks since the lattice was cubic
CELL, ROD = 4.0, 0.21                           # M; spacing and rod radius when cubic
LO, HI = np.array([-1.5, -8.5, -5.5]), np.array([0.5, 7.5, 5.5]) # block, in cells, seen from the hole
SPLIT = -1                                      # cells; layers of the block behind this one are drawn as single lines
AZIM, ELEV, DIST = 22.0, 17.0, 24.0             # camera, degrees and M
SCALE, HX, HY = 17.0, 180.0, 98.0              # mm per M at the hole's distance; page place of the hole, mm from top left
SHELLS = 38                                     # rings inside the horizon: equal steps of the time left before r = 0
FINE = 0.24                                     # mm; a rod thinner than twice this is one line; it tapers to that from four times this
STUB = 3.0                                      # mm; a visible scrap shorter than this is dropped
FRAME = (15.0, 15.0, 282.0, 195.0); PX = 0.1    # mm; raster step of the depth buffer
C = 1.5 * np.sqrt(2) * T_FALL                   # dr/dT = -sqrt(2/r)  =>  r^1.5 = r0^1.5 - 1.5 sqrt(2) T
R0S = C ** (2 / 3)                              # what started here is now at the singularity, r = 0
R0H = (2 ** 1.5 + C) ** (2 / 3)                 # and this is now crossing the horizon, r = 2
a, e = np.radians(AZIM), np.radians(ELEV)
BACK = np.array([np.cos(a) * np.cos(e), np.sin(a) * np.cos(e), np.sin(e)])
RIGHT = np.array([-np.sin(a), np.cos(a), 0.0]); UP = np.cross(BACK, RIGHT)


def fall(P):
    """Where the points of the straight lattice are now, and how much they were squeezed sideways (r / r0)."""
    r0 = np.linalg.norm(P, axis=-1); k = np.maximum(r0 ** 1.5 - C, 0) ** (2 / 3) / r0
    return P * k[..., None], k


def view(P):
    """Points -> page mm (y up), distance from the camera plane, mm per M there."""
    d = DIST - P @ BACK; m = SCALE * DIST / np.maximum(d, 1e-3)
    return np.column_stack([HX + m * (P @ RIGHT), 210 - HY + m * (P @ UP)]), d, m


class Depth:
    def __init__(self):
        self.nx, self.ny = int(297 / PX), int(210 / PX); self.z = np.full(self.nx * self.ny, np.inf)

    def ball(self, s, d, w, m):
        """Balls strung along a rod: page centre, distance, radius in mm, mm per M."""
        n = int(np.ceil(w.max() / PX)) + 1; g = np.arange(-n, n + 1); gx, gy = np.meshgrid(g, g); gx, gy = gx.ravel(), gy.ravel()
        ij = np.rint(s / PX).astype(int)
        for k in range(0, len(s), 200):
            c = slice(k, k + 200); ix, iy = ij[c, :1] + gx, ij[c, 1:] + gy
            q = w[c, None] ** 2 - (ix * PX - s[c, :1]) ** 2 - (iy * PX - s[c, 1:]) ** 2
            ok = (q > 0) & (ix >= 0) & (ix < self.nx) & (iy >= 0) & (iy < self.ny)
            np.minimum.at(self.z, (iy * self.nx + ix)[ok], (d[c, None] - np.sqrt(np.maximum(q, 0)) / m[c, None])[ok])

    def shows(self, s, d, eps):
        ix, iy = np.rint(s / PX).astype(int).T; ok = (ix >= 0) & (ix < self.nx) & (iy >= 0) & (iy < self.ny)
        return ok & (self.z[np.where(ok, iy * self.nx + ix, 0)] > d - eps)


def even(P0, step=.08):
    """Resample a curve given in the straight lattice so that its fallen image has even page steps."""
    s = view(fall(P0)[0])[0]; t = np.r_[0, np.cumsum(np.minimum(np.hypot(*np.diff(s, axis=0).T), 1.0))]          # beside the lens the page runs off: no use following it
    u = np.linspace(0, t[-1], max(int(t[-1] / step), 8)); return np.column_stack([np.interp(u, t, P0[:, i]) for i in range(3)])


def rods():
    """Every rod of the block, cut where it meets the horizon. Yields (points of the straight lattice, ends on horizon?)."""
    for ax in range(3):
        A, B = (ax + 1) % 3, (ax + 2) % 3
        for p in np.arange(LO[A], HI[A] + .1):
            for q in np.arange(LO[B], HI[B] + .1):
                h2 = R0S ** 2 - CELL ** 2 * (p * p + q * q); lo, hi = LO[ax] * CELL, HI[ax] * CELL
                h = np.sqrt(h2) if h2 > 0 else 0
                parts = [(lo, -h, 0, 1), (h, hi, 1, 0)] if h else [(lo, hi, 0, 0)]; cut = np.arange(LO[0], HI[0] + .1); cut = cut[cut > SPLIT][0] * CELL
                if ax == 0: parts = [z for x0, x1, e0, e1 in parts for z in ([(x0, cut, e0, 0), (cut, x1, 0, e1)] if x0 < cut < x1 else [(x0, x1, e0, e1)])]
                for x0, x1, e0, e1 in parts:
                    if x1 - x0 < 1e-6: continue
                    v = np.linspace(0, 1, 9000); v = 3 * v ** 2 - 2 * v ** 3; P = np.zeros((9000, 3)); P[:, ax] = x0 + (x1 - x0) * v; P[:, A], P[:, B] = p * CELL, q * CELL
                    yield even(P), e0, e1, (x0 + x1) / 2 < cut if ax == 0 else (p if A == 0 else q) < SPLIT


def land(S, more, reach=5.0):
    """Close the corners. At a joint an outline stops where the round surfaces meet, a little past or a little short of the
    outline it belongs with. Cut it back to the crossing, or run it on along its own direction to the next line: one end at
    a time, the smallest repair first."""
    S = [densify(q, .1) for q in S]
    edge = lambda p: min(p[0] - FRAME[0], FRAME[2] - p[0], p[1] - FRAME[1], FRAME[3] - p[1]) < .15
    while True:
        own = np.r_[np.repeat(np.arange(len(S)), [len(q) for q in S]), np.full(sum(map(len, more)), -1)]; T = cKDTree(np.vstack(S + more)); todo, left = [], []
        for k, q0 in enumerate(S):
            for q in (q0, q0[::-1]):
                p = q[-1]; meets = lambda z, tol: [j for j in T.query_ball_point(z, tol) if own[j] != k]
                if edge(p) or len(q) < 12 or np.hypot(*(q[0] - p)) < .3 or meets(p, .13): continue
                fix = [(9e9, 0, None)]
                if not meets(p, .3):
                    back = next((m for m in range(2, min(len(q) // 2, 30)) if meets(q[-m], .1)), None)
                    if back: fix.append((back * .1, k, q[:len(q) - back + 1]))
                t = p - q[-9]; t /= np.hypot(*t) + 1e-9
                for x in np.arange(.05, reach, .05):
                    j = meets(p + x * t, .12)
                    if j or edge(p + x * t): fix.append((x, k, np.vstack([q, p + x * t] + ([T.data[j[0]]] if j else [])))); break
                near = meets(p, 3.5) if len(fix) == 1 else []
                if near: j = min(near, key=lambda j: np.hypot(*(T.data[j] - p))); fix.append((10 + np.hypot(*(T.data[j] - p)), k, np.vstack([q, T.data[j]])))
                best = min(fix, key=lambda f: f[0])
                if best[2] is None: left.append((round(float(p[0])), round(210 - float(p[1]))))
                else: todo.append(best)
        if not todo: break
        _, k, q = min(todo, key=lambda f: f[0]); S[k] = densify(q, .1)
    print("ends still open", left); return S


def piece():
    Z = Depth(); R = []
    rim = lambda r: SCALE * DIST * np.tan(np.arcsin(r / DIST))        # mm; outline of the shell of radius r
    for P0, e0, e1, thin in rods():
        P, k = fall(P0); s, d, m = view(P); w = ROD * k * m
        w = np.where(w < 2 * FINE, np.maximum(2 * (w - FINE), 0), w)     # near r = 0 the two outlines close to a point, then one line goes on
        r = np.linalg.norm(P, axis=1); over = np.hypot(s[:, 0] - HX, s[:, 1] - 210 + HY) < rim(2) + w
        if e0 or e1:                             # a rod that reaches r = 0 does so on one side of the section only: all in front of it or all behind
            z = d[2] if e0 else d[-3]; d = np.where(over, np.maximum(d, DIST + 1) if z > DIST else np.minimum(d, DIST - .1), d)
        near = (s[:, 0] > -10) & (s[:, 0] < 307) & (s[:, 1] > -10) & (s[:, 1] < 220) & (d > 6)      # nothing nearer than that is on the page
        for i, j in runs(near):
            if j - i > 4: R.append((r[i:j], s[i:j], d[i:j], m[i:j], w[i:j], thin))
    for _, s, d, m, w, thin in R:
        if not thin: Z.ball(s, d, w, m)
    g = [np.arange(LO[i], HI[i] + .1) for i in range(3)]; nodes = np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3) * CELL
    nodes = nodes[(np.linalg.norm(nodes, axis=1) > R0S) & (nodes[:, 0] > SPLIT * CELL)]; N, k = fall(nodes); ns, nd, nm = view(N)
    ok = (nd > 6) & (ns[:, 0] > -10) & (ns[:, 0] < 307) & (ns[:, 1] > -10) & (ns[:, 1] < 220); ns, nd, nm, nw = ns[ok], nd[ok], nm[ok], (ROD * k * nm)[ok]
    Z.ball(ns, nd, nw, nm)
    # the hole is cut open: a section through its centre, facing us, hides what lies behind it
    X, Y = np.meshgrid(np.arange(Z.nx) * PX, np.arange(Z.ny) * PX); disc = np.hypot(X - HX, Y - 210 + HY).ravel() < rim(2)
    Z.z = np.where(disc, np.minimum(Z.z, DIST), Z.z)
    black, red = [], []
    def keep(q, show, r):
        for i, j in runs(~show):                 # a one-cell flicker of the raster is not a hiding place
            if i and j < len(show) and j - i < 5: show[i:j] = True
        for i, j in runs(show):
            if j - i < 2 or length([q[i:j]]) < STUB: continue
            for out, side in ((black, r[i:j] >= 2), (red, r[i:j] < 2)):       # the pen changes exactly at the horizon
                for a, b in runs(side): out.append(q[i:j][a:min(b + 1, j - i)])
    for r, s, d, m, w, thin in R:
        if thin: keep(s, Z.shows(s, d, .02), r); continue
        ds = np.gradient(s, axis=0); L = np.hypot(*ds.T) + 1e-9; t = ds / L[:, None]; n = np.column_stack([-t[:, 1], t[:, 0]])
        dw = np.clip(np.gradient(w) / L, -1, 1); fat = w > .04
        for i, j in runs(~fat): keep(s[i:j], Z.shows(s[i:j], d[i:j], .05), r[i:j])
        for sg in (-1, 1):
            o = -dw[:, None] * t + sg * np.sqrt(1 - dw ** 2)[:, None] * n
            for i, j in runs(fat): keep((s + w[:, None] * o)[i:j], Z.shows(s + (w + .12)[:, None] * o, d, .25 * w / m)[i:j], r[i:j])
    f = np.linspace(0, 2 * np.pi, 60)
    for c, d, m, w in zip(ns, nd, nm, nw):
        o = np.column_stack([np.cos(f), np.sin(f)]); show = Z.shows(c + (w + .12) * o, np.full(60, d), .25 * w / m)
        for i, j in runs(show):
            if j - i > 1: black.append((c + w * o)[i:j])
    f = np.linspace(0, 2 * np.pi, 1500); rings = []
    for n in range(1, SHELLS + 1):               # r^1.5 is proportional to the time left on the falling clock
        q = np.array([HX, 210 - HY]) + rim(2 * (n / SHELLS) ** (2 / 3)) * np.column_stack([np.cos(f), np.sin(f)])
        show = Z.shows(q, np.full(1500, DIST), .02); k = int(np.argmin(show))     # start the ring under a rod, where there is one
        if k: q, show = np.vstack([q[k:-1], q[:k + 1]]), np.r_[show[k:-1], show[:k + 1]]
        for i, j in runs(show):
            if j - i > 1: rings.append(q[i:j])
    clip = lambda q: [q[i:j] for i, j in runs((q[:, 0] >= FRAME[0]) & (q[:, 0] <= FRAME[2]) & (q[:, 1] >= FRAME[1]) & (q[:, 1] <= FRAME[3])) if j - i > 1]
    black = [c for q in black for c in clip(densify(q, .1)) if length([c]) > 1.0]; red = [q for q in red if length([q]) > .5] + rings
    inner = lambda q: np.ptp(q[:, 0]) > .8 and np.ptp(q[:, 1]) > .8 or min(abs(q[:, 0] - x).max() for x in FRAME[::2]) > 1 and min(abs(q[:, 1] - y).max() for y in FRAME[1::2]) > 1
    black = land([q for q in black if inner(q)], red)      # an outline that only grazes the frame is off the page
    print(len(black), len(red), "started", R0S, R0H)
    return {"layers": [("horizon", RED, red), ("lattice", BLACK, black)], "bounds": FRAME}
