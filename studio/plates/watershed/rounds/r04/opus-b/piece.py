"""LIGHT STANDS STILL, round 4 (opus-b): "The Narrow Way Out". Two flashes, a hair outside and a hair inside the horizon, drawn in
three dimensions: the page plane is space, height is time. Black: every ray of the outer flash that escapes. Red: the inner
flash, whole, from birth to its end at r = 0. The white between them is where no escaping light can be. See NOTES.md."""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from cone import cone, rays
from physics import G_out

W, H = 267.0, 180.0
P = dict(rb=2.12, rr=1.93,                        # where the two flashes go off (M)
         elev=63.0, azim=20.0, kT=0.35,           # view; height of T = 1 M in units of r = 1 M
         k=30.0, ox=122.0, oy=34.0,               # mm per M; page place of r = 0, T = 0
         T1=45.0, Te=12.5, d=0.70, nth=4, Ti=8.0, nin=3,   # between collars (wavefronts Ti, Te) every nth ray, inside Ti every nth*nin-th
         join=0.47,                               # rays: length T1, evenly spaced (d mm) at time Te; a ray is drawn back until it is this close (mm) to a drawn one
         sr=2.0, pr=0.2, jr=0.42)                 # red: page step between ticks on the outward side, its law, and the closest a front comes to a drawn one


def escape_angle(r0):
    """Widest direction (lamp frame, from straight out) that still escapes: impact parameter L/E = 3 sqrt(3)."""
    return brentq(lambda a: r0 * np.sin(a) / (1 - np.sqrt(2 / r0) * np.cos(a)) - 27 ** 0.5, 1e-6, np.arccos(np.sqrt(2 / r0)))


def inside(ring, x, px=0.08):
    """Which points x lie inside a closed page curve (raster test, 0.08 mm; much faster than exact for a million points)."""
    from PIL import Image, ImageDraw
    n, m = int(W / px) + 1, int(H / px) + 1; im = Image.new("1", (n, m)); ImageDraw.Draw(im).polygon([tuple(t) for t in ring / px], fill=1)
    i = np.rint(x / px).astype(int); ok = (i >= 0).all(1) & (i[:, 0] < n) & (i[:, 1] < m); out = np.zeros(len(x), bool)
    out[ok] = np.asarray(im)[i[ok, 1], i[ok, 0]]; return out


def ticks(r0, c):
    e = np.radians(c["elev"]); r = 2 - np.geomspace(2 - r0, 2 - 1e-4, 6000); T = G_out(r) - G_out(r0)
    v = np.hypot(np.gradient(r, T) * np.sin(e), c["kT"] * np.cos(e)) * c["k"]
    n = np.r_[0, np.cumsum(np.diff(T) * v[1:] / (c["sr"] * (v[1:] / v[0]) ** c["pr"]))]
    return np.r_[np.interp(np.arange(1, n[-1]), n, T), T[-1] - 0.05]


def smooth(q, h):
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; m = np.r_[True, np.diff(d) > 1e-9]
    return PchipInterpolator(d[m], q[m])(np.linspace(0, d[-1], max(int(d[-1] / h), 12) + 1))


def runs_of(v):
    f = np.flatnonzero(np.diff(np.r_[0, v.astype(int), 0])); return list(zip(f[::2], f[1::2]))


def scattered(n):
    """0..n-1 in golden-ratio order: neighbours come at well spread moments, so joins never line up in bands."""
    return np.argsort((np.arange(n) * 0.6180339887) % 1.0, kind="stable")


def piece(**kw):
    c = dict(P, **kw); a, e, k = np.radians(c["azim"]), np.radians(c["elev"]), c["k"]
    def page(x, y, T):
        x, y = np.atleast_1d(x, y)
        return np.column_stack([(x * np.cos(a) - y * np.sin(a)) * k + c["ox"],
                                ((x * np.sin(a) + y * np.cos(a)) * np.sin(e) + T * c["kT"] * np.cos(e)) * k + c["oy"]])
    def rings(r0, Ts, h=0.4):
        out = []
        for T, q in zip(Ts, cone(r0, Ts, 0.035)):
            if len(q) > 3:
                q = smooth(np.vstack([q[::-1], q[1:] * [1, -1]]), h / k); q[-1] = q[0]; out.append((T, page(q[:, 0], q[:, 1], T)))
        return out
    R = rings(c["rr"], ticks(c["rr"], c)); B = rings(c["rb"], np.arange(0.4, 40, 0.4), 1.0)

    # black: the rays that escape
    (h, al), = cone(c["rb"], [c["Te"]], 0.01, angles=True); d = np.r_[0, np.cumsum(np.hypot(*np.diff(h, axis=0).T))] * k
    top = np.interp(escape_angle(c["rb"]), al, d); N = c["nth"] * c["nin"]
    n = int(top / c["d"]) // N * N + N // 2 + 1; step = top / (n - 0.5)       # the last ray is the critical one, L/E = 3 sqrt 3
    L = []
    for i, w in enumerate(rays(c["rb"], np.interp((np.arange(n) + 0.5) * step, d, al), c["T1"])):
        w = smooth(w, 0.3 / k)
        for s in (1, -1):
            q, T = page(w[:, 0], s * w[:, 1], w[:, 2]), w[:, 2]
            on = (q[:, 0] > 0) & (q[:, 0] < W) & (q[:, 1] > 0) & (q[:, 1] < H); v = on.copy()
            if (n - 1 - i) % c["nth"]: v &= T >= c["Te"]         # born on the collar; every nth runs down into the throat
            if (n - 1 - i) % N: v &= T >= c["Ti"]
            L.append((i if s > 0 else -i - 1, q, v, T))
    # the collar: the wavefront of time Te, as far as its light escapes
    for t in (c["Te"], c["Ti"]):
        (m, am), = cone(c["rb"], [t], 0.01, angles=True); m = smooth(m[am <= escape_angle(c["rb"])], 0.3 / k)
        for s in (1, -1): q = page(m[:, 0], s * m[:, 1], t); L.append((s * (1e6 + t), q, np.ones(len(q), bool), np.full(len(q), t)))
    L.sort(key=lambda t: t[0]); Q, V, T = (np.concatenate([l[m] for l in L]) for m in (1, 2, 3))
    for T2, p in B:                                                   # seen from above, inside every later ring = not behind the wall
        j = V & (T < T2 - 0.12); V[j] = inside(p, Q[j])
    for T2, p in R: j = V & (T < T2); V[j] = ~inside(p, Q[j])
    cuts = np.cumsum([0] + [len(l[1]) for l in L]); L = [(l[0], l[1], V[s:t]) for l, s, t in zip(L, cuts, cuts[1:])]
    black, drawn = [], []                 # neighbours on the fan are neighbours in the list
    order = sorted(scattered(len(L)), key=lambda i: L[i][0] not in (n - 1, -n))       # the two critical rays first, so they stay whole
    for i in order:                                          # follow each ray back from its far end; stop where it joins another
        name, q, v = L[i]; j = np.flatnonzero(v)
        if not len(j): continue
        collar = abs(name) > 1e5
        if drawn and not collar:
            near = cKDTree(np.vstack(drawn)).query(q[j], distance_upper_bound=c["join"])[0] < c["join"]
            end = np.flatnonzero(j < len(q) - 10 if len(q) - 1 in j else j >= 0)     # the crease, where it meets its twin, is not a join
            near = np.isin(np.arange(len(j)), end) & near
            if near.any(): v[: j[np.flatnonzero(near)[-1]] + 1] = False
        got = [q[s:t] for s, t in runs_of(v) if t - s > 7]
        black += got; drawn += [] if collar else got

    # red: whole wavefronts of the caught flash, a solid; hidden only by itself and by the drawn black sheet in front
    ink = cKDTree(np.vstack(black)); drawn = []
    Q = np.vstack([q for _, q in R]); T = np.concatenate([np.full(len(q), t) for t, q in R]); V = np.ones(len(Q), bool); F = V.copy()
    for T2, p in R: j = V & (T < T2); V[j] = ~inside(p, Q[j])
    for T2, p in B: j = F & (T < T2); F[j] = inside(p, Q[j])
    V &= F | (ink.query(Q)[0] > 0.7); cuts = np.cumsum([0] + [len(q) for _, q in R])
    # the outline of the red solid (from ticks four times finer): the line its wavefronts end on
    from contourpy import contour_generator
    from PIL import Image, ImageDraw
    px = 0.05; im = Image.new("L", (int(W / px), int(H / px)))
    t = ticks(c["rr"], c); t = np.interp(np.arange(0, len(t) - 0.99, 0.25), np.arange(len(t)), t)
    for _, q in rings(c["rr"], t): ImageDraw.Draw(im).polygon([tuple(t) for t in q / px], fill=1)
    from scipy.ndimage import gaussian_filter
    edge = max(contour_generator(z=gaussian_filter(np.asarray(im, float), 3)).lines(0.5), key=len) * px
    edge = edge[::4]
    def front(q):                                                    # drop what lies behind the black lip (its page points lie in the ink)
        keep = ink.query(q)[0] > 0.7; lip = edge[ink.query(edge)[0] <= 0.7]
        return keep & (q[:, 1] > (lip[:, 1].min() if len(lip) else -1))
    g = front(edge)
    if not g.all(): m = np.flatnonzero(~g)[0]; edge = np.vstack([edge[m:], edge[:m]]); g = np.r_[g[m:], g[:m]]
    red = [edge[s:t] for s, t in runs_of(g) if t - s > 20]; drawn = [r for r in red]
    for i in range(len(R))[::-1]:
        T_, q, v = R[i][0], R[i][1], V[cuts[i]:cuts[i + 1]]
        if not v.all(): j = np.flatnonzero(~v)[0]; q = np.vstack([q[j:-1], q[:j + 1]]); v = np.r_[v[j:-1], v[:j + 1]]
        for s, t in runs_of(v):
            p = q[s:t]
            if drawn:
                ok = cKDTree(np.vstack(drawn)).query(p)[0] > c["jr"]; ok |= np.hypot(*(p - page(0.0, 0.0, T_)[0]).T) < 1.0; j = np.flatnonzero(ok)
                if not len(j): continue
                p = p[j[0]:j[-1] + 1]
            if len(p) > 6: red.append(p); drawn = drawn + [p]
    return {"layers": [("light that leaves", BLACK, black), ("light that does not", RED, red)], "bounds": (0, 0, W, H)}
