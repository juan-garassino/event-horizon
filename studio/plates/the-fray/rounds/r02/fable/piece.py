"""The Fray, r02, line fable: THE TEAR. One wide ribbon of worldlines, cut by |L - 4M| into two fates.

Schwarzschild, M = 1. Every curve is an integrated worldline (data/physics.py), whole from page frame to page
frame (escape) or from page frame to the axis r = 0 (plunge); the rings are the horizon r = 2 at single moments
of rain time T. The strip between neighbouring worldlines is their real worldsheet: where it is closed it is opaque.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree
from physics import strand, ladder, hair
from forms import Camera
from lens import BLACK, RED

W, H = 267.0, 180.0
P = dict(S=13.0, pm=0.95, elev=20.0, roll=33.0, az=202.0, cx=112.0, T0=268.0, pairs=31, lo=5.1e-3, hi=7.3e-3,
         gap=0.70, sp=0.42, feather=0.0, ring=0.8, r0=60.0, closed=4.0, hair=True, axis=True)
RES, STEP = 0.12, 0.15


def runs(m):
    i = np.flatnonzero(np.diff(np.r_[0, m.astype(int), 0]))
    return list(zip(i[::2], i[1::2]))


def tidy(m, hole, piece):
    m = m.copy()
    for a, b in runs(~m):
        if a > 0 and b < len(m) and (b - a) * STEP < hole: m[a:b] = True
    for a, b in runs(m):
        if (b - a) * STEP < piece: m[a:b] = False
    return m


class Buffer:
    """Depth buffer in page mm, filled with ruled strips."""
    PAD = 3.0

    def __init__(self):
        self.nx, self.ny = int((W + 2 * self.PAD) / RES), int((H + 2 * self.PAD) / RES)
        self.z = np.full(self.nx * self.ny, np.inf)

    def ij(self, s):
        i = np.floor((s[:, 0] + self.PAD) / RES).astype(int); j = np.floor((s[:, 1] + self.PAD) / RES).astype(int)
        return i, j, (i >= 0) & (i < self.nx) & (j >= 0) & (j < self.ny)

    def strip(self, sa, da, sb, db, widest=np.inf):
        ok = np.hypot(*(sb - sa).T) < widest
        for a, b in runs(ok):
            if b - a > 1: self._strip(sa[a:b], da[a:b], sb[a:b], db[a:b])

    def _strip(self, sa, da, sb, db):
        inn = lambda s: (s[:, 0] > -20) & (s[:, 0] < W + 20) & (s[:, 1] > -20) & (s[:, 1] < H + 20)
        ok = inn(sa) | inn(sb)
        for a, b in runs(ok):
            if b - a < 2: continue
            A, B, p, q = sa[a:b], sb[a:b], da[a:b], db[a:b]
            st = np.r_[0, np.cumsum(np.maximum(np.hypot(*np.diff(A, axis=0).T), np.hypot(*np.diff(B, axis=0).T)))]
            u = np.interp(np.arange(0, st[-1], 0.7 * RES), st, np.arange(len(A)))
            f = lambda v: np.interp(u, np.arange(len(v)), v)
            A, B = np.column_stack([f(A[:, 0]), f(A[:, 1])]), np.column_stack([f(B[:, 0]), f(B[:, 1])]); p, q = f(p), f(q)
            n = 2 ** np.ceil(np.log2(np.hypot(*(B - A).T) / (0.7 * RES) + 2)).astype(int)
            for k in np.unique(n):
                m = n == k; g = np.linspace(0, 1, k)[None, :]
                s = (A[m][:, None] * (1 - g[..., None]) + B[m][:, None] * g[..., None]).reshape(-1, 2)
                d = (p[m][:, None] * (1 - g) + q[m][:, None] * g).ravel()
                i, j, o = self.ij(s); np.minimum.at(self.z, j[o] * self.nx + i[o], d[o])

    def freeze(self):
        z = np.where(np.isinf(self.z), 1e9, self.z).reshape(self.ny, self.nx)
        self.soft = maximum_filter(z, 3).ravel()

    def shows(self, s, d, eps):
        i, j, o = self.ij(s); m = np.ones(len(s), bool)
        m[o] = d[o] <= self.soft[j[o] * self.nx + i[o]] + eps
        return m


def even(s, d):
    a = np.r_[0, np.cumsum(np.hypot(*np.diff(s, axis=0).T))]; t = np.r_[np.arange(0, a[-1], STEP), a[-1]]
    return np.column_stack([np.interp(t, a, s[:, 0]), np.interp(t, a, s[:, 1])]), np.interp(t, a, d)


def build(**kw):
    p = {**P, **kw}; S, e, w = p["S"], np.radians(p["elev"]), np.radians(p["roll"])
    cam = Camera(azim=0.0, elev=p["elev"]); kz = p["pm"] / np.cos(e); a0 = np.radians(p["az"])
    R = np.array([[np.cos(w), np.sin(w)], [-np.sin(w), np.cos(w)]])       # roll: the time axis leans to the right

    def page(r, a, T):
        s, d = cam.project(np.column_stack([S * r * np.cos(a), S * r * np.sin(a), kz * (T - p["T0"])]))
        return s @ R.T + [p["cx"], H / 2], d

    n = p["pairs"]; lad = ladder(n, p["lo"], p["hi"]); dT = p["gap"] / p["pm"]
    dLs = np.r_[lad, -lad[::-1]]; slot = np.r_[np.arange(n), n + 1 + np.arange(n)] - n
    st = [strand(x, r0=p["r0"], r_out=p["r0"], step=0.03) for x in dLs]
    C = [page(s.r, s.phi + a0, s.T + k * dT) for s, k in zip(st, slot)]

    def at(i, x):
        s, d = C[i]; g = np.arange(len(d))
        return np.column_stack([np.interp(x, g, s[:, 0]), np.interp(x, g, s[:, 1])]), np.interp(x, g, d)

    rr = 4 + np.geomspace(p["r0"] - 4, 1e-3, 700); ph, Th = hair(rr, r0=p["r0"])
    pc = ph[-1] + np.arange(0.01, 40, 0.01)
    hs, hd = page(np.r_[rr, np.full_like(pc, 4.0)], np.r_[ph, pc] + a0, np.r_[Th, Th[-1] + 8 * (pc - ph[-1])])

    buf = Buffer(); u = np.linspace(0, 1, 3000)
    for i in range(2 * n - 1):
        a, b = st[i], st[i + 1]
        if a.fate == b.fate:
            if a.fate == "plunge": xa, xb = u * (len(a.r) - 1), u * (len(b.r) - 1)
            else:
                qa, qb = np.argmin(a.r), np.argmin(b.r)
                xa = np.r_[u * qa, qa + u[1:] * (len(a.r) - 1 - qa)]; xb = np.r_[u * qb, qb + u[1:] * (len(b.r) - 1 - qb)]
        else:                                                              # the tear: one ribbon until the fates part
            t = np.arange(0, min(a.tau[-1], b.tau[-1]), 0.05)
            xa, xb = [np.interp(t, q.tau, np.arange(len(q.r))) for q in (a, b)]
            far = np.hypot(*(at(i, xa)[0] - at(i + 1, xb)[0]).T) > 3.0
            k = np.argmax(far) if far.any() else len(t); xa, xb = xa[:k], xb[:k]
        buf.strip(*at(i, xa), *at(i + 1, xb), widest=p["closed"])
    sheet = buf.z.copy()
    # horizon, far half
    b = np.linspace(-np.pi / 2, np.pi / 2, 300); Ts = p["T0"] + np.linspace(-190, 190, 700) / p["pm"]
    wall = lambda q, T: page(np.full_like(T, 2.0), np.full_like(T, np.pi + q), T)
    for q0, q1 in zip(b[:-1], b[1:]): buf.strip(*wall(q0, Ts), *wall(q1, Ts))
    buf.freeze()

    inked = []
    def lay(s, keep, sp, piece=6.0):
        if inked and sp:
            near = cKDTree(np.vstack(inked)).query(s, distance_upper_bound=sp)[0] < sp
            for a, e_ in runs(near):
                if (e_ - a) * STEP > 2.2: keep[a:e_] = False
        keep = tidy(keep, 2.5, piece)
        if keep.any(): inked.append(s[keep])
        return [s[a:b_] for a, b_ in runs(keep) if b_ - a > 1]
    on = lambda s: (s[:, 0] >= 0) & (s[:, 0] <= W) & (s[:, 1] >= 0) & (s[:, 1] <= H)
    blk, red, seq = [], [], [0, 2 * n - 1, n - 1, n]
    for k in (8, 4, 2, 1): seq += [i for i in range(0, 2 * n, k) if i not in seq]
    hairs = []
    if p["hair"]:
        s, d = even(hs, hd); hairs = lay(s, on(s) & buf.shows(s, d, 2.0), 0)
    for i in seq:
        s, d = even(*C[i])
        (blk if st[i].fate == "escape" else red).extend(
            lay(s, on(s) & buf.shows(s, d, 2.0), p["sp"] + (p["feather"] * ((i * 0.618034) % 1) if i % 2 else 0)))
    col = []
    # a ring ends at the limb, where the wall is seen edge on and rings would close up under 0.46 mm
    lim = np.arctan(np.sqrt((p["ring"] / 0.46) ** 2 - 1) / np.sin(e)); q = np.linspace(-lim, lim, 200)
    ink = cKDTree(np.vstack(inked[len(hairs) > 0:]))                    # rings run on under the lone hair
    for k, y in enumerate(np.arange(-190, 190, p["ring"])):
        s, d = even(*page(np.full_like(q, 2.0), np.pi + q, np.full_like(q, p["T0"] + y / p["pm"])))
        m = on(s) & buf.shows(s, d, 1.0)
        near = ink.query(s, distance_upper_bound=0.33)[0] < 0.33
        for a, b_ in runs(near):
            if (b_ - a) * STEP > 4.0: m[a:b_] = False
        m = tidy(m, 0.9, 3.5)
        col += [s[a:b_][::(-1 if k % 2 else 1)] for a, b_ in runs(m)]
    if p["axis"]:                                                          # r = 0: an end in time, so a line
        ends = [q.T[-1] + k * dT for q, k in zip(st, slot) if q.fate == "plunge"]      # between these the ends draw it
        for t0, t1 in ((p["T0"] - 200, min(ends)), (max(ends), p["T0"] + 200)):
            T = np.linspace(t0, t1, 900)
            s, d = even(*page(np.zeros_like(T), np.zeros_like(T), T))
            m = tidy(on(s) & buf.shows(s, d, 0.6), 0.9, 4.0); red += [s[a:b_] for a, b_ in runs(m)]
    return dict(col=col, blk=blk + hairs, red=red)


def piece(**kw):
    g = build(**kw)
    return {"layers": [("horizon", BLACK, g["col"]), ("escape", BLACK, g["blk"]), ("singularity", RED, g["red"])],
            "bounds": (0.0, 0.0, W, H)}
