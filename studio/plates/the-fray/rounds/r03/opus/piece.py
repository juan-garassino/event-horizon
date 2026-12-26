"""The Fray, opus r03: THE EYE. The same rope of worldlines, seen from the future.

A perspective camera stands ahead in time, beside the horizon column and inside the whirl r = 4, and looks back
down the time axis. Late events are near and large, early events far and small. Every curve is an integrated
worldline (data/physics.py), whole from frame to frame or from frame to r = 0, a ring T = const of r = 2, one of the two
light rays that hover on r = 2 at its limbs, the axis r = 0, or the fold edge of the sheet the worldlines make.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from functools import lru_cache
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import maximum_filter
from physics import strand, ladder
from lens import BLACK, RED

W, H = 267.0, 180.0
P = dict(C=(2.4, 0.0, 16.0), look=(2.4, 0.01, 0.0), roll=-20.0, f=450.0, shift=(130.0, 72.0), k=0.25, T0=378.0, az=140.0,
         n=41, lo=4e-3, hi=1.5e-2, span=100.0, ring=2.0, ring_min=0.5, sp=0.47, least=4.0, closed=9.0, axis=True, edge=True, tip=0.12, whole=1.2, glass_from=2.0, Tring=(60, 438))
RES, STEP = 0.15, 0.15
get = lru_cache(None)(lambda x: strand(x, r0=60.0, r_out=60.0, step=0.04))


def runs(m):
    i = np.flatnonzero(np.diff(np.r_[0, np.asarray(m).astype(int), 0]))
    return list(zip(i[::2], i[1::2]))


def tidy(m, hole, piece):
    m = m.copy()
    for a, b in runs(~m):
        if a > 0 and b < len(m) and (b - a) * STEP < hole: m[a:b] = True
    for a, b in runs(m):
        if (b - a) * STEP < piece: m[a:b] = False
    return m


def camera(p):
    C = np.array(p["C"], float); w = np.array(p["look"], float) - C; w /= np.linalg.norm(w)
    u = np.cross(w, [0, 0, 1.0]); u /= np.linalg.norm(u); v = np.cross(u, w); r = np.radians(p["roll"])
    u, v = np.cos(r) * u + np.sin(r) * v, -np.sin(r) * u + np.cos(r) * v

    def page(r, a, T):
        q = np.column_stack([r * np.cos(a), r * np.sin(a), p["k"] * (np.asarray(T) - p["T0"])]) - C
        d = q @ w; d = np.where(d > 0.8, d, np.nan)                      # nothing behind the eye
        return np.column_stack([p["f"] * (q @ u) / d + p["shift"][0], p["f"] * (q @ v) / d + p["shift"][1]]), d
    return page


class Buffer:
    """Depth buffer in page mm, filled with the ruled strips between neighbouring lines."""
    PAD = 3.0

    def __init__(self):
        self.nx, self.ny = int((W + 2 * self.PAD) / RES), int((H + 2 * self.PAD) / RES)
        self.z = np.full(self.nx * self.ny, np.inf)

    def ij(self, s):
        i = np.floor((s[:, 0] + self.PAD) / RES).astype(int); j = np.floor((s[:, 1] + self.PAD) / RES).astype(int)
        return i, j, (i >= 0) & (i < self.nx) & (j >= 0) & (j < self.ny)

    def strip(self, sa, da, sb, db, widest=np.inf):
        inn = lambda s: (s[:, 0] > -25) & (s[:, 0] < W + 25) & (s[:, 1] > -25) & (s[:, 1] < H + 25)
        with np.errstate(invalid="ignore"):
            ok = np.isfinite(da) & np.isfinite(db) & (np.hypot(*(sb - sa).T) < widest) & (inn(sa) | inn(sb))
        for a, b in runs(ok):
            if b - a < 2: continue
            A, B, p, q = sa[a:b], sb[a:b], da[a:b], db[a:b]
            st = np.r_[0, np.cumsum(np.maximum(np.hypot(*np.diff(A, axis=0).T), np.hypot(*np.diff(B, axis=0).T)))]
            u = np.interp(np.arange(0, st[-1], 0.7 * RES), st, np.arange(len(A)))
            g = lambda v: np.interp(u, np.arange(len(v)), v)
            A, B = np.column_stack([g(A[:, 0]), g(A[:, 1])]), np.column_stack([g(B[:, 0]), g(B[:, 1])]); p, q = g(p), g(q)
            n = 2 ** np.ceil(np.log2(np.hypot(*(B - A).T) / (0.7 * RES) + 2)).astype(int)
            for k in np.unique(n):
                m = n == k; t = np.linspace(0, 1, k)[None, :]
                s = (A[m][:, None] * (1 - t[..., None]) + B[m][:, None] * t[..., None]).reshape(-1, 2)
                d = (p[m][:, None] * (1 - t) + q[m][:, None] * t).ravel()
                i, j, o = self.ij(s); np.minimum.at(self.z, j[o] * self.nx + i[o], d[o])

    def freeze(self):
        z = np.where(np.isinf(self.z), 1e9, self.z).reshape(self.ny, self.nx)
        self.soft = maximum_filter(z, 3).ravel()

    def shows(self, s, d, eps):
        i, j, o = self.ij(s); m = np.zeros(len(s), bool)
        m[o] = d[o] <= self.soft[j[o] * self.nx + i[o]] + eps
        return m & (s[:, 0] >= 0) & (s[:, 0] <= W) & (s[:, 1] >= 0) & (s[:, 1] <= H)


def even(s, d, extra=None):
    """Resample to STEP mm on the page; only the finite, near-page part."""
    with np.errstate(invalid="ignore"):
        ok = np.isfinite(d) & (np.abs(s[:, 0] - W / 2) < 400) & (np.abs(s[:, 1] - H / 2) < 400)
    out = []
    for a, b in runs(ok):
        if b - a < 3: continue
        q = np.r_[0, np.cumsum(np.hypot(*np.diff(s[a:b], axis=0).T))]; t = np.r_[np.arange(0, q[-1], STEP), q[-1]]
        g = lambda v: np.interp(t, q, v[a:b])
        out.append((np.column_stack([g(s[:, 0]), g(s[:, 1])]), g(d), None if extra is None else g(extra)))
    return out


def at(c, x):
    s, d = c; g = np.arange(len(d))
    return np.column_stack([np.interp(x, g, s[:, 0]), np.interp(x, g, s[:, 1])]), np.interp(x, g, d)


def match(a, b, Ca, Cb):
    if a.fate == b.fate:
        u = np.linspace(0, 1, 5000)
        if a.fate == "plunge": return u * (len(a.r) - 1), u * (len(b.r) - 1)
        qa, qb = np.argmin(a.r), np.argmin(b.r); na, nb = len(a.r) - 1, len(b.r) - 1
        return np.r_[u * qa, qa + u[1:] * (na - qa)], np.r_[u * qb, qb + u[1:] * (nb - qb)]
    ph = np.arange(0, min(a.phi[-1], b.phi[-1]), 0.004)                   # the tear: one sheet until the fates part
    ia, ib = [np.interp(ph, q.phi, np.arange(len(q.r))) for q in (a, b)]
    ra, rb = np.interp(ph, a.phi, a.r), np.interp(ph, b.phi, b.r)
    far = (np.abs(ra - rb) > 0.25) & (ph > 3); k = int(np.argmax(far)) if far.any() else len(ph)
    return ia[:k], ib[:k]


def side_gap(ca, cb, ma, mb):
    """Page distance from the line of a to the line of b, sampled on a's own index."""
    sa, sb = at(ca, ma)[0], at(cb, mb)[0]
    t = np.gradient(sa, axis=0); w = sb - sa
    with np.errstate(invalid="ignore", divide="ignore"):
        g = np.abs(t[:, 0] * w[:, 1] - t[:, 1] * w[:, 0]) / np.hypot(*t.T)
    ok = np.isfinite(g); n = np.arange(len(ca[1]))
    return np.interp(n, ma[ok], g[ok], right=np.nan) if ok.any() else np.full(len(n), np.nan)


def folds(C, M, st, page_ok=90.0):
    """The edges of the sheet on the page: where neighbouring strands cross over each other, followed from pair to pair."""
    pts = []
    for i, (ia, ib) in enumerate(M):
        if st[i].fate != st[i + 1].fate: continue
        (sa, da), (sb, _) = at(C[i], ia), at(C[i + 1], ib); t = np.gradient(sa, axis=0); w = sb - sa
        with np.errstate(invalid="ignore"): x = t[:, 0] * w[:, 1] - t[:, 1] * w[:, 0]
        k = np.flatnonzero(np.isfinite(x[1:]) & np.isfinite(x[:-1]) & (np.sign(x[1:]) != np.sign(x[:-1])))
        near = np.interp(ia[k], np.arange(len(st[i].r)), st[i].r); k = k[near > 0.3]
        pts.append([(i, *sa[q], da[q], st[i].fate) for q in k])
    chains = []
    for row in pts:
        for q in row:
            best = min((c for c in chains if c[-1][0] == q[0] - 1 and c[-1][4] == q[4]), key=lambda c: np.hypot(c[-1][1] - q[1], c[-1][2] - q[2]), default=None)
            if best and np.hypot(best[-1][1] - q[1], best[-1][2] - q[2]) < page_ok: best.append(q)
            else: chains.append([q])
    out = []
    for c in chains:
        if len(c) < 5: continue
        q = np.array([x[1:4] for x in c]); u = np.r_[0, np.cumsum(np.hypot(*np.diff(q[:, :2], axis=0).T) + 1e-6)]
        g = PchipInterpolator(u, q)(np.linspace(0, u[-1], max(int(u[-1] / 0.1), 10))); out.append((g[:, :2], g[:, 2], c[0][4]))
    return out


def levels(m, edge=()):
    """How many times two divides the index: which lines survive when only every 2nd, 4th, 8th has room."""
    l = np.array([5 if i == 0 else min(5, (i & -i).bit_length() - 1) for i in range(m)])
    for e in edge: l[e] = 5
    return l


def build(**kw):
    p = {**P, **kw}; page = camera(p); n = p["n"]; a0 = np.radians(p["az"]); N = 2 * n
    lad = ladder(n, p["lo"], p["hi"]); dLs = np.r_[lad, -lad[::-1]]; off = np.arange(N) * p["span"] / N
    st = [get(x) for x in dLs]
    C = [page(s.r, s.phi + a0, s.T + o) for s, o in zip(st, off)]
    for i, x in enumerate(st):                                           # the horizon never hides a plunging strand
        if x.fate == "plunge":
            m = x.phi + a0 > p["glass_from"] * 2 * np.pi; C[i] = (C[i][0], np.where(m, C[i][1] * 0.6, C[i][1]))
    M = [match(st[i], st[i + 1], C[i], C[i + 1]) for i in range(N - 1)]
    buf = Buffer()
    for i, (ia, ib) in enumerate(M): buf.strip(*at(C[i], ia), *at(C[i + 1], ib), widest=60.0 if st[i].fate == st[i + 1].fate == "plunge" else p["closed"])
    # the horizon r = 2: the part of the wall whose inside faces the eye (an open half pipe)
    ca = np.arctan2(p["C"][1], p["C"][0]); lim = np.arccos(min(2 / np.hypot(*p["C"][:2]), 1.0))
    th = np.linspace(ca + lim, ca + 2 * np.pi - lim, 721); Tz = np.linspace(p["Tring"][0], p["Tring"][1], 1600)
    for t0, t1 in zip(th[:-3:3], th[3::3]): buf.strip(*page(0 * Tz + 2, 0 * Tz + t0, Tz), *page(0 * Tz + 2, 0 * Tz + t1, Tz))
    buf.freeze()
    out = dict(escape=[], plunge=[]); lv = levels(N, (N - 1,)); lv[N - 2] = 0; own = np.tile(levels(n, (n - 1,)), 2)   # apart, each half keeps both its edges
    for i, c in enumerate(C):
        g = []
        if i < N - 1: g.append(side_gap(C[i], C[i + 1], *M[i]))
        if i > 0: g.append(side_gap(C[i], C[i - 1], *M[i - 1][::-1]))
        g = np.array(g); some = np.isfinite(g).any(0)
        gap = np.full(g.shape[1], 99.0); gap[some] = np.nanmin(g[:, some], axis=0)
        gap[st[i].r < p["tip"]] = 99.0                                        # the last stretch always reaches r = 0
        rope = np.interp(st[i].phi, [0, p["whole"] * 2 * np.pi, p["whole"] * 2 * np.pi + 1e-6], [1, 1, 0])
        for (s, d, q), (_, _, w) in zip(even(*c, gap), even(*c, rope)):
            seen = tidy(buf.shows(s, d, 0.12), 2.0, 3.0)
            for a, b in runs(seen & (w > 0.5)): q[a:b] = max(np.percentile(q[a:b], 4), 0.13)      # in the rope a strand shows whole or not at all
            keep = seen & tidy(q * 2.0 ** np.where(w > 0.5, lv[i], own[i]) > p["sp"], 5.0, 6.0)
            keep = tidy(keep, 1.0, p["least"]); out[st[i].fate] += [s[a:b] for a, b in runs(keep)]
    for s, d, fate in folds(C, M, st) if p["edge"] else ():
        for s, d, _ in even(s, d):
            keep = tidy(buf.shows(s, d, 0.3), 3.0, 4.0); out[fate] += [s[a:b] for a, b in runs(keep)]
    rings = []; Ts = np.arange(p["Tring"][0], p["Tring"][1], p["ring"]); lr = levels(len(Ts))
    R = [page(np.full_like(th, 2.0), th, np.full_like(th, T)) for T in Ts]
    for j, c in enumerate(R):
        if j + 1 >= len(R) or not np.isfinite(R[j + 1][1]).all(): continue
        ix = np.arange(len(th), dtype=float); gap = side_gap(c, R[j + 1], ix, ix)
        for s, d, q in even(*c, gap):
            keep = tidy(buf.shows(s, d, 0.06), 1.0, 1.0) & (q * 2.0 ** lr[j] > p["ring_min"])
            keep = tidy(keep, 1.0, p["least"]); rings += [s[a:b] for a, b in runs(keep)]
    for a in (th[0], th[-1]):                                            # the two edges: light rays that hover on r = 2
        for s, d, _ in even(*page(0 * Tz + 2, 0 * Tz + a, Tz)):
            keep = tidy(buf.shows(s, d, 0.05), 2.0, 5.0); rings += [s[a:b] for a, b in runs(keep)]
    red = out["plunge"]
    if p["axis"]:
        ends = [s.T[-1] + o for s, o in zip(st, off) if s.fate == "plunge"]
        for T0, T1 in ((p["Tring"][0], p["Tring"][1]),):
            T = np.linspace(T0, T1, 9000); s, d = page(0 * T, 0 * T, T)
            for s, d, _ in even(s, np.where((T > min(ends)) & (T < max(ends)), 0.6 * d, d)):
                keep = tidy(buf.shows(s, d, 0.06), 1.0, 3.0); red += [s[a:b] for a, b in runs(keep)]
    return rings, out["escape"], red


def piece(**kw):
    rings, black, red = build(**kw)
    return {"layers": [("horizon", BLACK, rings), ("escape", BLACK, black), ("singularity", RED, red)], "bounds": (0.0, 0.0, W, H)}
