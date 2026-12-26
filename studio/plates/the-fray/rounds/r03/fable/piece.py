"""The Fray, r03, line fable: DOWN THE WELL OF TIME.

Schwarzschild, M = 1. The camera hangs in the future, inside the coil, and looks back down the time axis in true
perspective. The page is a central projection of (x, y, k T), T = rain time. Every coloured curve is one integrated
worldline (data/physics.py), whole from the frame to the frame (escape) or to the axis r = 0 (plunge). The dark well is
the horizon r = 2, one closed ring per moment, back to the infinite past (the vanishing point).
Five undecided worldlines (dL = 0) run between the two fates and stay on r = 4: the cord that coils on alone.
Because the vanishing point of time lies inside the coil, no turn of the ribbon is ever seen edge on: it has no limbs.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import numpy as np
from functools import lru_cache
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree
from physics import strand, ladder, hair
from lens import BLACK, RED

W, H = 267.0, 180.0
P = dict(F=300.0, Tc=374.0, k=0.24, c=(-0.598, 0.345), vp=(97.0, 80.0), tilt=-25.0, roll=0.0, az=-10.0, n=36, lo=4e-3,
         hi=1.5e-2, dT=0.6, ring=0.55, tear=3.0, sp=0.42, halo=0.5, free=0.9, hand=270.0, m=5, axis=True, r0=60.0)
RES, STEP, PAD = 0.12, 0.15, 3.0
get = lru_cache(None)(lambda x, r0: strand(x, r0=r0, r_out=r0, step=0.03))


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


def even(s, d):
    """Resample evenly on the page; one array per part in front of the camera and near the sheet."""
    ok = np.isfinite(d) & (np.abs(s - [W / 2, H / 2]) < [W, H]).all(1); out = []
    for a, b in runs(ok):
        if b - a < 3: continue
        q, z = s[a:b], d[a:b]; l = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
        t = np.arange(0, l[-1], STEP); t = np.r_[t, l[-1]]
        out.append((np.column_stack([np.interp(t, l, q[:, 0]), np.interp(t, l, q[:, 1])]), np.interp(t, l, z)))
    return out


class Buffer:
    """Depth buffer in page mm, filled with the ruled strips between neighbouring curves."""
    def __init__(self):
        self.nx, self.ny = int((W + 2 * PAD) / RES), int((H + 2 * PAD) / RES)
        self.z = np.full(self.nx * self.ny, np.inf)

    def ij(self, s):
        i = np.floor((s[:, 0] + PAD) / RES).astype(int); j = np.floor((s[:, 1] + PAD) / RES).astype(int)
        return i, j, (i >= 0) & (i < self.nx) & (j >= 0) & (j < self.ny)

    def strip(self, A, p, B, q, widest=np.inf):
        inn = lambda s: (s[:, 0] > -25) & (s[:, 0] < W + 25) & (s[:, 1] > -25) & (s[:, 1] < H + 25)
        ok = np.isfinite(p) & np.isfinite(q)
        ok[ok] = (inn(A[ok]) | inn(B[ok])) & (np.hypot(*(B[ok] - A[ok]).T) < widest)
        for a, b in runs(ok):
            if b - a > 1: self._strip(A[a:b], p[a:b], B[a:b], q[a:b])

    def _strip(self, A, p, B, q):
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
        self.soft = maximum_filter(z, 3).ravel(); return self

    def shows(self, s, d, eps):
        i, j, o = self.ij(s); out = np.ones(len(s), bool)
        out[o] = d[o] <= self.soft[j[o] * self.nx + i[o]] + eps
        return out


def F_MM(p, c):
    """Page millimetres per M at the end of a plunge."""
    return p["F"] / c["d"][-1]


def build(**kw):
    p = {**P, **kw}; t, w, a0 = np.radians(p["tilt"]), np.radians(p["roll"]), np.radians(p["az"]); F, cx, cy = p["F"], *p["c"]

    def page(r, a, T):
        X, Y, Z = r * np.cos(a) - cx, r * np.sin(a) - cy, p["k"] * (p["Tc"] - T)
        y, z = Y * np.cos(t) + Z * np.sin(t), Z * np.cos(t) - Y * np.sin(t)
        z = np.where(z > 1.0, z, np.nan); u, v = F * X / z, F * (y / z - np.tan(t))
        return np.column_stack([u * np.cos(w) - v * np.sin(w) + p["vp"][0], u * np.sin(w) + v * np.cos(w) + p["vp"][1]]), z

    # the stream, in order of release: plungers (largest |dL| first), the undecided one, escapers (largest last)
    n, m0, lad = p["n"], p["m"], ladder(p["n"], p["lo"], p["hi"])
    C = []
    for slot, x in enumerate(np.r_[-lad, np.zeros(m0), lad[::-1]]):
        if x: s = get(float(x), p["r0"]); r, a, T, fate = s.r, s.phi, s.T, s.fate
        else:
            rr = 4 + np.geomspace(p["r0"] - 4, 1e-3, 1500); ph, Th = hair(rr, r0=p["r0"]); pc = ph[-1] + np.arange(0.004, 40, 0.004)
            r, a, T = np.r_[rr, np.full_like(pc, 4.0)], np.r_[ph, pc], np.r_[Th, Th[-1] + 8 * (pc - ph[-1])]; fate = "hair"
        T = T + (slot - n - m0 // 2) * p["dT"]; s2, d = page(r, a + a0, T)
        C.append(dict(s=s2, d=d, r=r, a=a, T=T, q=int(np.argmin(r)), fate=fate))
    at = lambda c, x: (np.column_stack([np.interp(x, np.arange(len(c["d"])), c["s"][:, j]) for j in (0, 1)]),
                       np.interp(x, np.arange(len(c["d"])), c["d"]))
    buf = Buffer(); u = np.linspace(0, 1, 5000)
    for A, B in zip(C[:-1], C[1:]):
        if A["fate"] == B["fate"] != "escape":
            xa, xb = u * (len(A["r"]) - 1), u * (len(B["r"]) - 1)
        elif A["fate"] == B["fate"]:
            xa, xb = [np.r_[u * c["q"], c["q"] + u[1:] * (len(c["r"]) - 1 - c["q"])] for c in (A, B)]
        else:                                                    # the tear: one ribbon until the fates part
            ph = np.arange(0, min(A["a"][-1], B["a"][-1]), 0.004)
            xa, xb = [np.interp(ph, c["a"], np.arange(len(c["a"]))) for c in (A, B)]
            far = np.hypot(*(at(A, xa)[0] - at(B, xb)[0]).T) > p["tear"]; far &= ph > 3.0
            k = int(np.argmax(far)) if far.any() else len(ph); xa, xb = xa[:k], xb[:k]
        buf.strip(*at(A, xa), *at(B, xb))
    # the horizon, from the moment the first strand crosses it back to the far past: whole rings, the time step
    # chosen so that two rings never come closer than `ring` mm
    q = np.linspace(0, 2 * np.pi, 721); first = C[0]; T1 = first["T"][np.argmin(np.abs(first["r"] - 2.0))]
    ring = lambda T: page(np.full_like(q, 2.0), q, np.full_like(q, T))
    R, Z = [], []; T = T1 - 3.0
    while True:
        s, d = ring(T); R.append(s); Z.append(d)
        if np.ptp(s[:, 0]) < 3.0: break
        tan = np.gradient(s, axis=0); tan /= np.hypot(*tan.T)[:, None]
        def gap(dt):
            v = ring(T - dt)[0] - s; return np.abs(v[:, 0] * tan[:, 1] - v[:, 1] * tan[:, 0]).min()
        lo, hi = 0.0, 1.0
        while gap(hi) < p["ring"] and hi < 1e5: hi *= 1.5
        if hi >= 1e5: break
        for _ in range(30):
            m = (lo + hi) / 2; lo, hi = (lo, m) if gap(m) > p["ring"] else (m, hi)
        T -= hi
    for a, b in zip(range(len(R) - 1), range(1, len(R))): buf.strip(R[a], Z[a], R[b], Z[b])
    buf.freeze(); on = lambda s: (s[:, 0] >= 0) & (s[:, 0] <= W) & (s[:, 1] >= 0) & (s[:, 1] <= H)
    out = dict(well=[], escape=[], hair=[], plunge=[])
    for s, d in zip(R, Z):
        for s, d in even(s, d):
            m = tidy(on(s) & buf.shows(s, d, 0.3), 0.8, 2.5); out["well"] += [s[a:b] for a, b in runs(m)]
    # Every curve below is a whole worldline. Coming in and on its first turn the rope is so narrow that only every
    # second strand has room; the others are drawn from the place where the rope passes under the later turn or below
    # the bottom frame (page azimuth `hand`), so no line starts in the open. `loose` counts exceptions.
    inked, depth, build.loose = [], [], 0
    N, h = 2 * n + m0, n + m0 // 2                            # h: the middle undecided line
    order = [n, n + m0 - 1, h, 0, N - 1] + [i for k in (8, 4, 2) for i in range(0, N, k) if (i - h) % 2 == 0] + list(range(N))
    for i in dict.fromkeys(order):
        c = C[i]; second = (i - h) % 2 != 0
        az = np.degrees(c["a"]) + p["az"]; late = az > (p["hand"] if az[0] < p["hand"] else p["hand"] + 360)
        for s, d in even(c["s"], np.where(late | (not second), c["d"], np.nan)):
            m = on(s) & buf.shows(s, d, 0.35)
            end = c["fate"] == "plunge" and np.isclose(d[-1], c["d"][-1]) and np.allclose(s[-1], c["s"][-1])
            last = np.hypot(*(s - c["s"][-1]).T) if end else np.full(len(s), 1e9)
            # the last stretch, down to r = 0: every second strand always runs on; the ones between run closer than
            # elsewhere and stop where the pen would close the paper
            close = np.where((last < 2.5 * F_MM(p, c)) & (i % 2 != 0), 0.88, 1.0)
            last = (last < p["free"] * F_MM(p, c)) & (i % 2 == 0)
            if second and m[0] and d[0] < np.nanmax(c["d"]): build.loose += 1
            if inked:
                far, j = cKDTree(np.vstack(inked)).query(s, distance_upper_bound=p["halo"])
                zi = np.r_[np.concatenate(depth), np.inf][j]
                near = (far < p["sp"] * close) & (zi <= d + 0.5) & ~last      # only to ink level or in front
                for a, b in runs(near):                              # a fold of the sheet: lines go under their neighbour
                    if (b - a) * STEP > 2.6: m[a:b] = False
                m[(far < p["halo"] * close) & (zi < d - 1.5) & ~last] = False      # clear paper round whatever passes in front
            m = tidy(m, 1.2, 3.0)
            if m.any(): (inked.append(s[m]), depth.append(d[m]))
            out[c["fate"]] += [s[a:b] for a, b in runs(m) if b - a > 1]
    print("strands that start in the open:", build.loose)
    # r = 0 from the far past to the first strand that ends on it
    T0 = min(c["T"][-1] for c in C if c["fate"] == "plunge"); T = T0 - np.geomspace(1e-3, 1e5, 3000)
    if p["axis"]:
        for s, d in even(*page(0 * T, 0 * T, T)): out["plunge"].append(s)
    return out


def piece(**kw):
    g = build(**kw)
    return {"layers": [("horizon", BLACK, g["well"]), ("escape", BLACK, g["escape"] + g["hair"]), ("singularity", RED, g["plunge"])],
            "bounds": (0.0, 0.0, W, H)}
