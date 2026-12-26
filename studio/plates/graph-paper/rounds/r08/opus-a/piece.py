"""A cubic lattice of space, a moment after it was straight: every point of it has been falling freely into a Schwarzschild
hole (M = 1). Exact in Gullstrand-Painleve coordinates, whose slices of constant time are flat Euclidean space, so a plain
perspective drawing of the slice is a true drawing. Rods show two outlines each and nothing else; hiding gives the depth."""
import numpy as np
from scipy.spatial import cKDTree
from lens import BLACK, RED, densify, length, runs

T_FALL = 19.0                                   # M; time on the falling clocks since the lattice was cubic
CELL, ROD = 7.0, 0.32                           # M; spacing and rod radius when cubic
LO, HI = np.array([-1.5, -9.5, -6.5]), np.array([0.5, 6.5, 6.5]) # block, in cells, seen from the hole
SPLIT = -9                                      # cells; layers of the block behind this one are drawn as single lines
HALO = 0.45                                     # mm; half width of the white a single line keeps clear of what is behind it
AZIM, ELEV, DIST = 33.0, 26.0, 40.0             # camera, degrees and M
SCALE, HX, HY = 16.0, 184.0, 97.0               # mm per M at the hole's distance; page place of the hole, mm from top left
RIM = 0.30                                      # mm; a parallel this close to the rim of the horizon has joined it
RULE = (0.70, 1.00)                             # mm; page spacing of the red parallels at the foot and at the top of the horizon
FRAME = (15.0, 15.0, 282.0, 195.0); PX = 0.1    # mm; raster step of the depth buffer
C = 1.5 * np.sqrt(2) * T_FALL                   # dr/dT = -sqrt(2/r)  =>  r^1.5 = r0^1.5 - 1.5 sqrt(2) T
R0H = (2 ** 1.5 + C) ** (2 / 3)                 # what now crosses the horizon started here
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
                h2 = R0H ** 2 - CELL ** 2 * (p * p + q * q); lo, hi = LO[ax] * CELL, HI[ax] * CELL
                h = np.sqrt(h2) if h2 > 0 else 0
                parts = [(lo, -h, 0, 1), (h, hi, 1, 0)] if h else [(lo, hi, 0, 0)]; cut = np.arange(LO[0], HI[0] + .1); cut = cut[cut > SPLIT][0] * CELL
                if ax == 0: parts = [z for x0, x1, e0, e1 in parts for z in ([(x0, cut, e0, 0), (cut, x1, 0, e1)] if x0 < cut < x1 else [(x0, x1, e0, e1)])]
                for x0, x1, e0, e1 in parts:
                    if x1 - x0 < 1e-6: continue
                    P = np.zeros((6000, 3)); P[:, ax] = np.linspace(x0, x1, 6000); P[:, A], P[:, B] = p * CELL, q * CELL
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
    for P0, e0, e1, thin in rods():
        P, k = fall(P0); s, d, m = view(P); w = np.full(len(P), HALO) if thin else ROD * k * m
        near = (s[:, 0] > -10) & (s[:, 0] < 307) & (s[:, 1] > -10) & (s[:, 1] < 220) & (d > 9)      # nothing nearer than that is on the page
        for i, j in runs(near):
            if j - i > 4: R.append((P[i:j], s[i:j], d[i:j], m[i:j], w[i:j], e0 and i == 0, e1 and j == len(P), thin))
    for P, s, d, m, w, *_ in R: Z.ball(s, d, w, m)
    nodes = np.array([[x, y, z] for x in np.arange(LO[0], HI[0] + .1) for y in np.arange(LO[1], HI[1] + .1) for z in np.arange(LO[2], HI[2] + .1)]) * CELL
    nodes = nodes[(np.linalg.norm(nodes, axis=1) > R0H) & (nodes[:, 0] > SPLIT * CELL)]; N, k = fall(nodes); ns, nd, nm = view(N)
    ok = (nd > 9) & (ns[:, 0] > -10) & (ns[:, 0] < 307) & (ns[:, 1] > -10) & (ns[:, 1] < 220); ns, nd, nm, nw = ns[ok], nd[ok], nm[ok], (ROD * k * nm)[ok]
    Z.ball(ns, nd, nw, nm)
    # the horizon, r = 2: put into the depth buffer point by point
    X, Y = np.meshgrid(np.arange(Z.nx) * PX, np.arange(Z.ny) * PX); v = ((X - HX) / SCALE / DIST)[..., None] * RIGHT + ((Y - 210 + HY) / SCALE / DIST)[..., None] * UP - BACK
    qa, qb, qc = (v ** 2).sum(-1), DIST * (v @ BACK), DIST ** 2 - 4; D = qb ** 2 - qa * qc
    ball = np.where(D > 0, (-qb - np.sqrt(np.maximum(D, 0))) / qa, np.inf).ravel(); free = Z.z.copy(); Z.z = np.minimum(Z.z, ball)
    black, red = [], []
    def keep(out, q, show):
        for i, j in runs(~show):                 # a one-cell flicker of the raster is not a hiding place
            if i and j < len(show) and j - i < 5: show[i:j] = True
        for i, j in runs(show):
            if j - i > 1: out.append(q[i:j])
    for P, s, d, m, w, e0, e1, thin in R:
        if thin: keep(black, s, Z.shows(s, d, 1.6 * w / m)); continue
        ds = np.gradient(s, axis=0); L = np.hypot(*ds.T) + 1e-9; t = ds / L[:, None]; n = np.column_stack([-t[:, 1], t[:, 0]])
        dw = np.clip(np.gradient(w) / L, -1, 1)
        for sg in (-1, 1):
            o = -dw[:, None] * t + sg * np.sqrt(1 - dw ** 2)[:, None] * n
            keep(black, s + w[:, None] * o, Z.shows(s + (w + .12)[:, None] * o, d, .25 * w / m))
        for end, i in ((e0, 0), (e1, -1)):       # the round mouth where the rod goes through the horizon
            if not end: continue
            c = P[i]; u = c / 2; g = np.cross(u, UP); g /= np.linalg.norm(g); f = np.linspace(0, 2 * np.pi, 80)[:, None]; r = w[i] / m[i]
            M = c + r * (np.cos(f) * g + np.sin(f) * np.cross(u, g)); M *= 2.004 / np.linalg.norm(M, axis=1)[:, None]
            q, dd, mm = view(M); o = q - s[i]; o /= np.hypot(*o.T)[:, None] + 1e-9
            keep(black, q, Z.shows(q + .12 * o, dd, .05))
    f = np.linspace(0, 2 * np.pi, 60)
    for c, d, m, w in zip(ns, nd, nm, nw):
        o = np.column_stack([np.cos(f), np.sin(f)]); keep(black, c + w * o, Z.shows(c + (w + .12) * o, np.full(60, d), .25 * w / m))
    f = np.linspace(0, 2 * np.pi, 1500); rim = SCALE * DIST * np.tan(np.arcsin(2 / DIST))      # mm; the parallels run out into the rim
    lat = np.linspace(e - np.arccos(2 / DIST) + .001, np.pi / 2, 4000)       # up the middle of the visible face, foot to pole
    y = view(2 * np.column_stack([np.cos(lat) * np.cos(a), np.cos(lat) * np.sin(a), np.sin(lat)]))[0][:, 1]; y -= y[0]; at = [RULE[0]]
    while at[-1] < y[-1]: at.append(at[-1] + RULE[0] + (RULE[1] - RULE[0]) * at[-1] / y[-1])
    for z in 2 * np.sin(np.interp(at[:-1], y, lat)):
        h = np.sqrt(4 - z * z); M = np.column_stack([h * np.cos(f), h * np.sin(f), np.full_like(f, z)]); q, d, _ = view(M)
        keep(red, q, Z.shows(q, d, .06) & (M @ BACK > 4 / DIST) & (np.hypot(q[:, 0] - HX, q[:, 1] - 210 + HY) < rim - RIM))
    t = np.sqrt(4 - (4 / DIST) ** 2); M = 4 / DIST * BACK + t * (np.cos(f)[:, None] * RIGHT + np.sin(f)[:, None] * UP); q, d, _ = view(M)
    o = q - q.mean(0); o /= np.hypot(*o.T)[:, None]; Z.z = free; keep(red, q, Z.shows(q + .1 * o, d, .02))
    clip = lambda q: [q[i:j] for i, j in runs((q[:, 0] >= FRAME[0]) & (q[:, 0] <= FRAME[2]) & (q[:, 1] >= FRAME[1]) & (q[:, 1] <= FRAME[3])) if j - i > 1]
    black = [c for q in black for c in clip(densify(q, .1)) if length([c]) > 1.0]; red = [q for q in red if length([q]) > 1.0]
    inner = lambda q: np.ptp(q[:, 0]) > .8 and np.ptp(q[:, 1]) > .8 or min(abs(q[:, 0] - x).max() for x in FRAME[::2]) > 1 and min(abs(q[:, 1] - y).max() for y in FRAME[1::2]) > 1
    black = land([q for q in black if inner(q)], red)      # an outline that only grazes the frame is off the page
    print(len(black), len(red), "started", R0H)
    return {"layers": [("horizon", RED, red), ("lattice", BLACK, black)], "bounds": FRAME}
