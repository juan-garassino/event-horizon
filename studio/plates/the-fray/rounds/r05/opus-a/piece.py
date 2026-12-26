"""The Fray, r05, line opus-a: DOWN THE WELL OF TIME, finished. Anchor: r04/opus-a, itself built on r03/fable.

Schwarzschild, M = 1. The camera hangs in the future, inside the coil, and looks back down the time axis in true
perspective: the page is a central projection of (x, y, k T), T = rain time. Every coloured curve is one integrated
worldline (data/physics.py), drawn once and whole: from the frame to the frame (escape, black) or from the frame to the
axis r = 0 (plunge, red). A line is interrupted only where a nearer turn of the ribbon passes in front, and every such
end is placed by measuring the distance to the covering strand itself: SEAM mm where red slips under red (the line
closes onto the edge), EDGE mm at every other edge (an even white gap).
Inside the hole: the horizon r = 2 as one ring per moment, spaced tighter and tighter back to the infinite past; the red
strands crossing it without a mark; the singularity r = 0, a line drawn by the ends of the strands that die on it.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import numpy as np
from functools import lru_cache
from scipy.ndimage import grey_erosion
from scipy.spatial import cKDTree
from physics import strand, ladder
from lens import BLACK, RED

W, H = 267.0, 180.0
P = dict(F=319.0, Tc=390.5, k=0.24, vp=(83.5, 66.5), tilt=-20.5, roll=-26.5, az=30.7,
         cam=1.33, axis=46.0,                # camera at r = cam, on the side that makes r = 0 run in page direction `axis`
         n=36, lo=6.5e-3, hi=1.7e-2,         # |dL| per sign, uniform in log
         width=60.0, tight=0.46, seam=1.1,   # release: rope length in T (first guess), page gap in the rope, at the seam
         fan=0.42,                           # least page gap between two plungers from r = 4 to their ends on r = 0
         ring=0.40, mouth=0.56,              # page gap of the horizon rings: at the far past, at the rim
         r0=60.0)
RES, STEP, PAD = 0.12, 0.06, 3.0
SEAM, EDGE = 0.22, 0.50                      # mm from a line end to the strand that hides it: red under red, everything else


@lru_cache(None)
def get(x, r0):
    """One worldline, integrated from r = 100 so that it starts off the sheet (escapers are followed out to r = 60); phi and T count from r = r0 inbound."""
    s = strand(x, r0=100.0, r_out=60.0, step=0.03); k = int(np.argmin(s.r)); u = np.interp(-r0, -s.r[:k], np.arange(k))
    s.phi, s.T = [v - np.interp(u, np.arange(len(v)), v) for v in (s.phi, s.T)]
    return s



def runs(m):
    i = np.flatnonzero(np.diff(np.r_[0, np.asarray(m).astype(int), 0]))
    return list(zip(i[::2], i[1::2]))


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
    """Depth buffer in page mm, filled with the ruled strips between neighbouring curves (from r03/fable)."""
    def __init__(self):
        self.nx, self.ny = int((W + 2 * PAD) / RES), int((H + 2 * PAD) / RES)
        self.z = np.full(self.nx * self.ny, np.inf)

    def ij(self, s):
        i = np.floor((s[:, 0] + PAD) / RES).astype(int); j = np.floor((s[:, 1] + PAD) / RES).astype(int)
        return i, j, (i >= 0) & (i < self.nx) & (j >= 0) & (j < self.ny)

    def strip(self, A, p, B, q):
        inn = lambda s: (s[:, 0] > -25) & (s[:, 0] < W + 25) & (s[:, 1] > -25) & (s[:, 1] < H + 25)
        ok = np.isfinite(p) & np.isfinite(q)
        ok[ok] = inn(A[ok]) | inn(B[ok])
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

    def freeze(self, reach):
        """near = the nearest surface within `reach` mm of each pixel."""
        h = int(np.ceil(reach / RES)); y, x = np.mgrid[-h:h + 1, -h:h + 1]
        z = np.where(np.isinf(self.z), 1e9, self.z).reshape(self.ny, self.nx)
        self.near = grey_erosion(z, footprint=np.hypot(x, y) * RES <= reach, mode="nearest").ravel(); return self

    def clear(self, s, d, eps):
        i, j, o = self.ij(s); out = np.ones(len(s), bool)
        out[o] = d[o] <= self.near[j[o] * self.nx + i[o]] + eps
        return out


def camera(p):
    """page(r, azimuth, T) -> page mm, depth. The offset of the camera from r = 0 is set by `cam` and `axis`."""
    t, w, F = np.radians(p["tilt"]), np.radians(p["roll"]), p["F"]; a = np.radians(p["axis"]) - w
    cx, cy = -p["cam"] * np.cos(a), -p["cam"] * np.sin(a) * np.cos(t)

    def page(r, a, T):
        X, Y, Z = r * np.cos(a) - cx, r * np.sin(a) - cy, p["k"] * (p["Tc"] - T)
        y, z = Y * np.cos(t) + Z * np.sin(t), Z * np.cos(t) - Y * np.sin(t)
        z = np.where(z > 1.0, z, np.nan); u, v = F * X / z, F * (y / z - np.tan(t))
        return np.column_stack([u * np.cos(w) - v * np.sin(w) + p["vp"][0], u * np.sin(w) + v * np.cos(w) + p["vp"][1]]), z
    return page


def release(S, p, page):
    """Release times. Any shift in T is an exact symmetry, so they are free: chosen so that on its first turn the rope is
    evenly spaced on the page. Returns one offset per strand and the page gaps that result."""
    a0, turn = np.radians(p["az"]), np.radians(p["az"] + p["roll"])
    az = np.radians(np.arange(-6, 262, 2.0)); N = len(S)
    A = [np.interp(az - turn, s.phi, np.arange(len(s.phi))) for s in S]
    pick = lambda s, x: tuple(np.interp(x, np.arange(len(s.r)), v) for v in (s.r, s.phi, s.T))
    G = [pick(s, x) for s, x in zip(S, A)]; dT = np.full(N - 1, p["width"] / (N - 1))

    def gaps(dT):
        o = np.r_[0, np.cumsum(dT)]; o -= o[-1] / 2
        Q = np.array([page(r, a + a0, T + x)[0] for (r, a, T), x in zip(G, o)])
        t = np.gradient(Q, axis=1); t /= np.linalg.norm(t, axis=2, keepdims=True); d = np.diff(Q, axis=0)
        g = d[..., 0] * t[:-1, :, 1] - d[..., 1] * t[:-1, :, 0]
        on = (Q[:-1, :, 0] > -4) & (Q[:-1, :, 0] < W + 4) & (Q[:-1, :, 1] > -4) & (Q[:-1, :, 1] < H + 4)
        return o, np.where(on, np.abs(g), np.nan)
    first, deg = az < np.radians(230), np.degrees(az)
    for _ in range(6):
        o, g = gaps(dT); lowest = np.nanmin(np.where(first, g, np.nan), axis=1)
        new = dT * p["tight"] / lowest
        new[p["n"] - 1] = dT[p["n"] - 1] * p["seam"] * p["tight"] / np.nanmean(np.where((deg > 70) & (deg < 120), g, np.nan)[p["n"] - 1])
        dT = new
    # the same freedom opens the fan: where two plungers would close up to less than `fan` mm on their way to r = 0, or their
    # ends on r = 0 would, the later one waits longer
    # (measured down to r = 0.25; closer in they all run along r = 0 and only the distance between the ends counts)
    m, rope = p["n"], dT.copy(); Te = np.array([s.T[-1] for s in S[:m]]); fz = np.radians(np.arange(470, 800, 2.0))
    A = [np.where(fz - turn <= s.phi[-1], np.interp(fz - turn, s.phi, np.arange(len(s.phi))), np.nan) for s in S[:m]]
    V = [[np.where(np.isnan(x), np.nan, np.interp(np.nan_to_num(x), np.arange(len(s.r)), v)) for v in (s.r, s.phi, s.T)] for s, x in zip(S, A)]
    out_ = np.array([np.nan_to_num(v[0]) > 0.25 for v in V[:-1]])
    for _ in range(25):
        o = np.r_[0, np.cumsum(dT)]; o -= o[-1] / 2
        Q = np.array([page(r, a + a0, T + x)[0] for (r, a, T), x in zip(V, o)])
        t = np.gradient(Q, axis=1); t /= np.linalg.norm(t, axis=2, keepdims=True); d = np.diff(Q, axis=0)
        near = np.nanmin(np.where(out_, np.abs(d[..., 0] * t[:-1, :, 1] - d[..., 1] * t[:-1, :, 0]), 9.0), axis=1)
        e = page(np.zeros(m), np.zeros(m), Te + o[:m])[0]; near = np.minimum(near, np.hypot(*np.diff(e, axis=0).T))
        dT[:m - 1] = np.clip(dT[:m - 1] * np.clip(p["fan"] / near, 0.7, 1.4), rope[:m - 1], 3 * rope[:m - 1])
    o, g = gaps(dT)
    return o, dT, g, deg


def build(**kw):
    p = {**P, **kw}; page, a0 = camera(p), np.radians(p["az"])
    # the stream in order of release: plungers (largest |dL| first), then escapers (largest last)
    lad = ladder(p["n"], p["lo"], p["hi"]); S = [get(float(x), p["r0"]) for x in np.r_[-lad, lad[::-1]]]
    off, dT, gaps, deg = release(S, p, page); C = []
    for s, o in zip(S, off):
        q, d = page(s.r, s.phi + a0, s.T + o)
        C.append(dict(s=q, d=d, r=s.r, a=s.phi, T=s.T + o, q=int(np.argmin(s.r)), fate=s.fate))
    at = lambda c, x: (np.column_stack([np.interp(x, np.arange(len(c["d"])), c["s"][:, j]) for j in (0, 1)]),
                       np.interp(x, np.arange(len(c["d"])), c["d"]))
    # the ribbon as a surface: strips between neighbours; across the colour boundary only until the fates part
    buf, u, part = Buffer(), np.linspace(0, 1, 5000), None
    for A, B in zip(C[:-1], C[1:]):
        if A["fate"] != B["fate"]:
            ph = np.arange(0, min(A["a"][-1], B["a"][-1]), 0.004)
            xa, xb = [np.interp(ph, c["a"], np.arange(len(c["a"]))) for c in (A, B)]
            far = (np.hypot(*(at(A, xa)[0] - at(B, xb)[0]).T) > 3 * p["tight"]) & (ph > 2.0)
            k = int(np.argmax(far)) if far.any() else len(ph); part = np.degrees(ph[k - 1] + a0); xa, xb = xa[:k], xb[:k]
        elif A["fate"] == "plunge": xa, xb = u * (len(A["r"]) - 1), u * (len(B["r"]) - 1)
        else: xa, xb = [np.r_[u * c["q"], c["q"] + u[1:] * (len(c["r"]) - 1 - c["q"])] for c in (A, B)]
        buf.strip(*at(A, xa), *at(B, xb))
    buf.freeze(0.13)
    # the horizon r = 2, one ring per moment, from just before the first strand crosses it back to the far past. The page gap
    # narrows steadily with depth, from `mouth` at the rim to `ring` at the vanishing point: the well sinks and darkens.
    q = np.linspace(0, 2 * np.pi, 721); T = C[0]["T"][np.argmin(np.abs(C[0]["r"] - 2.0))] - 3.0
    ring = lambda T: page(np.full_like(q, 2.0), q, np.full_like(q, T)); R = []
    while True:
        s, d = ring(T)
        if np.ptp(s[:, 0]) < 1.8: break
        R.append((s, d))
        tan = np.gradient(s, axis=0); tan /= np.hypot(*tan.T)[:, None]
        want = p["ring"] + (p["mouth"] - p["ring"]) * np.ptp(s[:, 0]) / np.ptp(R[0][0][:, 0])
        seen = buf.clear(s, d, 0.1)                                      # measured where the ring is not behind the red
        if not seen.any(): seen[:] = True
        def gap(dt):
            v = ring(T - dt)[0] - s; return np.abs(v[:, 0] * tan[:, 1] - v[:, 1] * tan[:, 0])[seen].min()
        lo, hi = 0.0, 1.0
        while gap(hi) < want and hi < 1e5: hi *= 1.5
        if hi >= 1e5: break
        for _ in range(30):
            m = (lo + hi) / 2; lo, hi = (lo, m) if gap(m) > want else (m, hi)
        T -= hi
    on = lambda s: (s[:, 0] >= 0) & (s[:, 0] <= W) & (s[:, 1] >= 0) & (s[:, 1] <= H)
    red = [c for c in C if c["fate"] == "plunge"]; ends = np.array([c["s"][-1] for c in red]); Te = [c["T"][-1] for c in red]
    line = lambda T: page(0 * T, 0 * T, T)                                              # r = 0 at the moments T
    arrivals = line(np.linspace(Te[0], Te[-1], 600))
    # everything that can pass in front, as page points with their depth: the red strands (and the stretch of r = 0 they end
    # on), the black strands. A line end is measured against these curves, not against pixels.
    def cloud(curves):
        e = [x for s, d in curves for x in even(s, d)]; return cKDTree(np.vstack([s for s, _ in e])), np.concatenate([d for _, d in e])
    front = dict(red=cloud([(c["s"], c["d"]) for c in red] + [arrivals]), black=cloud([(c["s"], c["d"]) for c in C if c["fate"] == "escape"]))
    out = dict(well=[], escape=[], plunge=[], axis=[]); dropped, tips = [], []
    ends_at = dict(frame=0, occluder=0, singularity=0, ring_closed=0, infinite_past=0); loose = []   # why each stroke starts and stops
    def clip(name, s, d, eps, idx):
        """First index along `idx` whose distance to every nearer strand is at least the gap asked for."""
        gap = dict(red=SEAM if name == "plunge" else EDGE, black=EDGE)
        for i in idx:
            if not any((z[tree.query_ball_point(s[i], gap[k])] < d[i] - eps).any() for k, (tree, z) in front.items()): return i
        return None
    def draw(name, s, d, eps, last=None, first=None):
        for s, d in even(s, d):
            page_ok, clear = on(s), buf.clear(s, d, eps)
            for a, b in runs(page_ok & clear):
                hid = [a > 0 and page_ok[a - 1], b < len(s) and page_ok[b]]             # which ends lie behind something
                if hid[0]: a = clip(name, s, d, eps, range(a, b))
                if a is not None and hid[1]: b = clip(name, s, d, eps, range(b - 1, a, -1)); b = b and b + 1
                if a is None or b is None or (b - a) * STEP < 2.0: dropped.append((name, *s[min(a or 0, len(s) - 1)].round(0))); continue
                out[name].append(s[a:b])
                for i, x, h in ((a - 1, s[a], hid[0]), (b, s[b - 1], hid[1])):
                    if h: ends_at["occluder"] += 1; tips.append((name, *x))
                    elif 0 <= i < len(s): ends_at["frame"] += 1
                    elif last is not None and np.hypot(*(x - last)) < 1e-6: ends_at["singularity"] += 1
                    elif first is not None and np.hypot(*(x - first)) < 1e-6: ends_at["infinite_past"] += 1
                    elif name == "well" and np.hypot(*(s[0] - s[-1])) < 1e-6: ends_at["ring_closed"] += 1
                    else: loose.append((name, x.round(1)))
    for s, d in R: draw("well", s, d, 0.1)
    for c in C: draw(c["fate"], c["s"], c["d"], 2.0, last=c["s"][-1] if c["fate"] == "plunge" else None)
    # r = 0 itself: a drawn line only before the first strand ends on it; from there on the ends of the strands draw it
    s, d = line(Te[0] - np.r_[np.geomspace(1e5, 1e-3, 3000), 0.0]); draw("axis", s, d, 0.1, last=s[-1], first=s[0])
    bare = cKDTree(np.vstack(out["axis"])) if out["axis"] else None
    for i, s in enumerate(out["well"]):                     # a ring that would stop just past that line stops before it
        if bare and min(bare.query(s[[0, -1]])[0]) < EDGE:
            far = np.flatnonzero(bare.query(s)[0] >= EDGE); out["well"][i] = s[far[0]:far[-1] + 1]
    build.info = dict(C=C, ends=ends, dT=dT, gaps=gaps, deg=deg, part=part, dropped=dropped, rings=len(R), buf=buf, page=page,
                      ends_at=ends_at, loose=loose, tips=tips, rings_page=R)
    return out


def piece(**kw):
    g = build(**kw)
    return {"layers": [("horizon", BLACK, g["well"]), ("escape", BLACK, g["escape"]), ("singularity", RED, g["plunge"] + g["axis"])],
            "bounds": (0.0, 0.0, W, H)}
