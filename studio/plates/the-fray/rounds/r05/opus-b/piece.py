"""The Fray, r05, line opus-b: ONE ROPE, ONE PARTING, the whole parting inside the frame.  (finishes r04/opus-b, anchor r03/fable)

Schwarzschild, M = 1. The camera hangs in the future, inside the coil, and looks back down the time axis in true
perspective: the page is a central projection of (x, y, k T), T = rain time. Every coloured curve is one integrated
worldline (data/physics.py), moved only by its release moment (and, for one pair, a turn of 1.5 degrees): exact symmetries
of Schwarzschild. Plungers are released first, escapers last, so on the page the rope is red inside and black outside with
one colour boundary, and nothing runs between the two fates. check.py holds the numeric checks.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "data"))
import numpy as np
from functools import lru_cache
from scipy.spatial import cKDTree
from physics import strand, ladder
from lens import BLACK, RED

W, H = 267.0, 180.0
# S: page mm per M at rain time T0; D: the camera sits D (M of time) after T0, on the point c of the plane; vp: where the infinite
# past lies on the page; n strands of each fate, |dL| from hi to lo; sp: paper between neighbours in the rope (mm).
P = dict(S=19.3, D=64.0, k=0.24, c=(-1.05, 0.7), vp=(78.0, 89.2), tilt=-25.0, az=-8.0, n=34, lo=1.25e-2, hi=2.6e-2, dT=0.6,
         sp=0.485, mid=1.1, whole=(60.0, 250.0), tip=1.0, dr=1.0, grow=1.15, gap=0.6, tear=2.5, r0=60.0, T0=310.0, late=18.0, other=15.0)
RES, STEP, PAD = 0.12, 0.12, 4.0


@lru_cache(None)
def get(x, r0):
    """One worldline, drawn from r = 2 r0 so that it always starts off the sheet, with phi = T = 0 where it passes r0."""
    s = strand(x, r0=2 * r0, r_out=2 * r0, step=0.03); q = int(np.argmin(s.r)); f = lambda v: np.interp(-r0, -s.r[:q], v[:q])
    s.phi, s.T = s.phi - f(s.phi), s.T - f(s.T); return s


def runs(m):
    i = np.flatnonzero(np.diff(np.r_[0, np.asarray(m).astype(int), 0]))
    return list(zip(i[::2], i[1::2]))


def even(s, d):
    """Resample evenly on the page; one (points, depth) pair per part in front of the camera and near the sheet."""
    ok = np.isfinite(d) & (np.abs(s - [W / 2, H / 2]) < [W, H]).all(1); out = []
    for a, b in runs(ok):
        if b - a < 3: continue
        q, z = s[a:b], d[a:b]; l = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
        t = np.r_[np.arange(0, l[-1], STEP), l[-1]]
        out.append((np.column_stack([np.interp(t, l, q[:, 0]), np.interp(t, l, q[:, 1])]), np.interp(t, l, z)))
    return out


class Buffer:
    """Depth buffer in page mm, filled with the ruled strips between neighbouring curves."""
    def __init__(self):
        self.nx, self.ny = int((W + 2 * PAD) / RES), int((H + 2 * PAD) / RES); self.z = np.full(self.nx * self.ny, np.inf)

    def ij(self, s):
        i = np.floor((s[:, 0] + PAD) / RES).astype(int); j = np.floor((s[:, 1] + PAD) / RES).astype(int)
        return i, j, (i >= 0) & (i < self.nx) & (j >= 0) & (j < self.ny)

    def strip(self, A, p, B, q):
        inn = lambda s: (s[:, 0] > -25) & (s[:, 0] < W + 25) & (s[:, 1] > -25) & (s[:, 1] < H + 25)
        ok = np.isfinite(p) & np.isfinite(q); ok[ok] = inn(A[ok]) | inn(B[ok])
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


class Hide:
    """What a curve at depth d sees of the sheets in front: distance on the page to the nearest nearer sheet."""
    def __init__(self, buf): self.b = buf; self.img = buf.z.reshape(buf.ny, buf.nx); self.memo = {}

    def dist(self, s, d, margin, reach):
        """Page distance (mm, capped at `reach`) from each point to the nearest sheet pixel nearer by more than `margin`."""
        b = self.b; i, j, o = b.ij(s); out = np.full(len(s), reach); r = int(np.ceil(reach / RES))
        if r not in self.memo:
            y, x = np.mgrid[-r:r + 1, -r:r + 1]; h = np.hypot(x, y).ravel(); k = np.argsort(h); k = k[h[k] * RES <= reach]
            pad = np.pad(self.img, r, constant_values=np.inf); self.memo[r] = (x.ravel()[k], y.ravel()[k], h[k] * RES, pad)
        x, y, h, pad = self.memo[r]; idx = np.flatnonzero(o & np.isfinite(d))
        for c in range(0, len(idx), 4000):
            q = idx[c:c + 4000]; v = pad[j[q][:, None] + r + y[None], i[q][:, None] + r + x[None]] < (d[q] - margin)[:, None]
            f = v.argmax(1); out[q] = np.where(v.any(1), h[f], reach)
        return out


def world(p):
    """Page projection for the parameters p."""
    t = np.radians(p["tilt"]); F, (cx, cy) = p["S"] * p["k"] * p["D"], p["c"]; Tc = p["T0"] + p["D"]
    def page(r, a, T):
        X, Y, Z = r * np.cos(a) - cx, r * np.sin(a) - cy, p["k"] * (Tc - T)
        y, z = Y * np.cos(t) + Z * np.sin(t), Z * np.cos(t) - Y * np.sin(t)
        z = np.where(z > 1.0, z, np.nan)
        return np.column_stack([F * X / z + p["vp"][0], F * (y / z - np.tan(t)) + p["vp"][1]]), z
    return page


def stream(p, page):
    """The strands in order of release: plungers (largest |dL| first), escapers (largest last). A grain is let go as soon as
    the rope has room for it: the release moment (and, for the one pair of opposite fates, a turn of a fraction of a degree)
    is solved so that neighbours keep `sp` mm of paper while the rope is one. Both are exact symmetries; nothing else moves."""
    lad, n = ladder(p["n"], p["lo"], p["hi"]), p["n"]; X = np.r_[-lad, lad[::-1]]; N = 2 * n
    def curve(i, tau, turn):
        s = get(float(X[i]), p["r0"]); a = s.phi + np.radians(turn + p["az"])
        q, d = page(s.r, a, s.T + tau); k = int(np.argmin(s.r))
        j = np.flatnonzero((q[:k, 0] > W) & (s.r[:k] > 8)); assert len(j), f"strand {i} starts on the sheet"
        d[:j[-1]] = np.nan                                         # drawn from its last entry through the right frame
        return dict(s=q, d=d, r=s.r, phi=s.phi, a=a, T=s.T + tau, q=int(np.argmin(s.r)), fate=s.fate, i=i, tau=tau, turn=turn)
    def gap(A, B, ph):                                            # signed page distance from A to B at A's azimuths ph
        q, e = [np.column_stack([np.interp(np.radians(ph + h), A["phi"], A["s"][:, j]) for j in (0, 1)]) for h in (0, 0.5)]
        t = (e - q) / np.hypot(*(e - q).T)[:, None]; ok = np.isfinite(B["d"]) & (B["phi"] < np.radians(ph.max() + 60)); b = B["s"][ok]
        v = b[cKDTree(b).query(q)[1]] - q; return v[:, 0] * t[:, 1] - v[:, 1] * t[:, 0]
    C = {n - 1: curve(n - 1, -p["dT"] / 2, 0.0)}; lim = np.arange(*p["whole"], 10.0)
    at_mid = np.array([80.0, 150.0]); x = np.array([-0.2, 0.3])     # the one pair of opposite fates: two conditions, two shifts
    f = lambda x: gap(C[n - 1], curve(n, C[n - 1]["tau"] + x[0], x[1]), at_mid) - p["sp"] * p["mid"]
    for _ in range(8):
        y = f(x); J = np.column_stack([(f(x + h) - y) / 0.05 for h in (np.array([0.05, 0]), np.array([0, 0.05]))]); x = x - np.linalg.solve(J, y)
    C[n] = curve(n, C[n - 1]["tau"] + x[0], x[1]); C[n]["mid"] = x
    for order, sign in ((range(n + 1, N), 1), (range(n - 2, -1, -1), -1)):
        for i in order:
            A = C[i - sign]; g = lambda t: (sign * gap(A, curve(i, A["tau"] + sign * t, A["turn"]), lim)).min() - p["sp"]
            t0, t1 = 0.4, 0.8; g0, g1 = g(t0), g(t1)
            for _ in range(8):
                if abs(g1) < 1e-3 or g1 == g0: break
                t0, g0, t1 = t1, g1, float(np.clip(t1 - g1 * (t1 - t0) / (g1 - g0), 0.02, 5)); g1 = g(t1)
            C[i] = curve(i, A["tau"] + sign * t1, A["turn"])
    return [C[i] for i in range(N)]


def at(c, x):
    n = np.arange(len(c["d"]))
    return np.column_stack([np.interp(x, n, c["s"][:, j]) for j in (0, 1)]), np.interp(x, n, c["d"])


def sheets(C, p):
    """Depth buffer of the two ribbons; before the tear they are one."""
    buf = Buffer(); u = np.linspace(0, 1, 6000)
    for A, B in zip(C[:-1], C[1:]):
        if A["fate"] != B["fate"]:                                 # one rope until the fates part by `tear` mm
            ph = np.arange(0, min(A["phi"][-1], B["phi"][-1]), 0.004)
            xa, xb = [np.interp(ph, c["phi"], np.arange(len(c["phi"]))) for c in (A, B)]
            far = np.hypot(*(at(A, xa)[0] - at(B, xb)[0]).T) > p["tear"]; far &= ph > 3.0
            k = int(np.argmax(far)) if far.any() else len(ph); xa, xb = xa[:k], xb[:k]
        elif A["fate"] == "plunge": xa, xb = u * (len(A["r"]) - 1), u * (len(B["r"]) - 1)
        else: xa, xb = [np.r_[u * c["q"], c["q"] + u[1:] * (len(c["r"]) - 1 - c["q"])] for c in (A, B)]
        buf.strip(*at(A, xa), *at(B, xb))
    return buf


class Near:
    """Exact cut: distance on the page to the nearest drawn line that lies nearer to the viewer (the buffer only knows pixels)."""
    def __init__(self, lines):
        self.s, self.d = np.vstack([s for s, _ in lines]), np.concatenate([d for _, d in lines]); self.t = cKDTree(self.s)

    def clear(self, s, d, margin, gap):
        h, i = self.t.query(s, k=70, distance_upper_bound=gap); z = np.r_[self.d, np.inf][i]
        return ~((h < gap) & (z < (d - margin)[:, None])).any(1)


def well(C, p, page, on, hide):
    """The horizon r = 2, one ring per moment, from the infinite past up to `late` M after the first strand crosses it. All rings are
    one shape about the vanishing point, of size w = 1 / (time before the camera); the step in w starts at `r0w` mm (of ring radius)
    and grows by the factor `grow` to the rim, so the rings crowd toward the past, as moments do in perspective.
    A ring is left out where a red strand or the landing line stands: worldlines are always drawn over the horizon."""
    q = np.linspace(0, 2 * np.pi, 1441) + np.arctan2(-p["c"][1], -p["c"][0])      # the seam of a ring lies under the axis
    f = C[0]; last = f["T"][np.argmin(np.abs(f["r"] - 2.0))] + p["late"]; Tc = p["T0"] + p["D"]
    size = lambda T: np.ptp(page(np.full_like(q, 2.0), q, np.full_like(q, T))[0][:, 0]) / 2
    Ts = Tc - np.geomspace(Tc - last, 5e4, 4000); Rs = np.array([size(T) for T in Ts])
    R, rad = [], [p["tip"]]
    while rad[-1] < Rs[0]: rad.append(rad[-1] + p["dr"] * p["grow"] ** (rad[-1] / Rs[0]))
    rad = np.array(rad) * Rs[0] / rad[-1]                          # the last ring is exactly the moment `last`
    red = Near([(s, d) for c in C if c["fate"] == "plunge" for s, d in even(c["s"], c["d"])] + [landing(C, page)])
    for T in np.interp(rad[::-1], Rs[::-1], Ts[::-1]):
        s, d = page(np.full_like(q, 2.0), q, np.full_like(q, T))
        for e, z in even(s, d):
            m = on(e) & (hide.dist(e, z, -1e6, 0.4) >= 0.4) & red.clear(e, z, -1e6, p["gap"]); g = runs(m)
            if len(g) > 1 and m[0] and m[-1]:                      # join a run across the seam
                R += [e[a:b] for a, b in g[1:-1]] + [np.vstack([e[g[-1][0]:], e[1:g[0][1]]])]
            else: R += [e[a:b] for a, b in g]
    return [r for r in R if len(r) * STEP > 1.5]


def landing(C, page):
    """The part of r = 0 on which strands end."""
    E = [c["T"][-1] for c in C if c["fate"] == "plunge"]; T = np.linspace(min(E), max(E), 400)
    return even(*page(0 * T, 0 * T, T))[0]


def axis(C, page):
    """r = 0 from the infinite past to the first strand that ends on it; from there on the ends of the strands draw it themselves."""
    E = [c["T"][-1] for c in C if c["fate"] == "plunge"]; T = min(E) - np.r_[np.geomspace(1e5, 1e-3, 3000), 0]
    return even(*page(0 * T, 0 * T, T))[0][0]


def build(**kw):
    p = {**P, **kw}; page = world(p); C = stream(p, page); hide = Hide(sheets(C, p))
    on = lambda s: (s[:, 0] >= 0) & (s[:, 0] <= W) & (s[:, 1] >= 0) & (s[:, 1] <= H)
    out = dict(well=[], escape=[], plunge=[], C=C, p=p, page=page)
    out["well"] = well(C, p, page, on, hide)
    near = Near([e for c in C for e in even(c["s"], c["d"])])
    for c in C:
        for s, d in even(c["s"], c["d"]):
            m = on(s) & (hide.dist(s, d, p["other"] * p["k"], 0.4) >= 0.4) & near.clear(s, d, p["other"] * p["k"], p["gap"])
            out[c["fate"]] += [s[a:b] for a, b in runs(m) if (b - a) * STEP > 6]      # 6 mm: the frame leaves one offcut in the top left corner
    out["axis"] = [axis(C, page)]
    return out


def piece(**kw):
    g = build(**kw)
    return {"layers": [("horizon", BLACK, g["well"]), ("escape", BLACK, g["escape"]), ("singularity", RED, g["plunge"] + g["axis"])],
            "bounds": (0.0, 0.0, W, H)}
