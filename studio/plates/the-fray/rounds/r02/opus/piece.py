"""The Fray, opus r02: a narrow ladder. The rope stays whole for its whole whirl, then parts in one burst.

Every curve is an integrated worldline (data/physics.py) or a ring T = const of the horizon r = 2.
The stream is one opaque sheet; the strips between neighbouring worldlines go into an exact depth buffer.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import numpy as np
from scipy.ndimage import maximum_filter
from physics import strand, ladder
from forms import *
from lens import *

W_, H_ = 267.0, 180.0
P = dict(S=12.5, pm=1.95, elev=54.0, roll=-57.0, az=92.0, D=1e9, cx=65.0, cy=33.5, T0=300.0,
         n=43, lo=2.5e-3, hi=6e-3, gap=0.92, ring=1.0, trim=(2.4, 6.6), sp=0.46)
RES = 0.15


class Buffer:
    """Dense depth buffer in page mm."""
    PAD = 4.0
    def __init__(self, res=RES):
        self.res = res
        self.nx, self.ny = int((W_ + 2 * self.PAD) / res), int((H_ + 2 * self.PAD) / res)
        self.z = np.full(self.nx * self.ny, np.inf)
    def _ij(self, s):
        i = np.floor((s[:, 0] + self.PAD) / self.res).astype(int); j = np.floor((s[:, 1] + self.PAD) / self.res).astype(int)
        return i, j, (i >= 0) & (i < self.nx) & (j >= 0) & (j < self.ny)
    def strip(self, sa, da, sb, db):
        inn = lambda s: (s[:, 0] > -30) & (s[:, 0] < W_ + 30) & (s[:, 1] > -30) & (s[:, 1] < H_ + 30)
        ok = inn(sa) | inn(sb); sa, da, sb, db = sa[ok], da[ok], sb[ok], db[ok]
        if len(sa) < 2: return
        q = np.maximum(np.hypot(*np.diff(sa, axis=0).T), np.hypot(*np.diff(sb, axis=0).T))
        q = np.r_[0, np.cumsum(np.where(q > 40, 0, q))]
        g = np.arange(0, q[-1], 0.7 * self.res); u = np.interp(g, q, np.arange(len(sa)))
        f = lambda v: np.interp(u, np.arange(len(v)), v)
        sa, sb = np.column_stack([f(sa[:, 0]), f(sa[:, 1])]), np.column_stack([f(sb[:, 0]), f(sb[:, 1])])
        da, db = f(da), f(db)
        n = np.ceil(np.hypot(*(sb - sa).T) / (0.7 * self.res)).astype(int) + 2
        lev = 2 ** np.ceil(np.log2(n)).astype(int)
        for k in np.unique(lev):
            m = lev == k; t = np.linspace(0, 1, k)[None, :, None]
            s = (sa[m][:, None] * (1 - t) + sb[m][:, None] * t).reshape(-1, 2)
            d = (da[m][:, None] * (1 - t[..., 0]) + db[m][:, None] * t[..., 0]).ravel()
            i, j, o = self._ij(s); np.minimum.at(self.z, j[o] * self.nx + i[o], d[o])
    def freeze(self):
        self.len = maximum_filter(np.where(np.isinf(self.z), 1e9, self.z).reshape(self.ny, self.nx), 3).ravel()
    def shows(self, s, d, eps):
        i, j, o = self._ij(s); out = np.zeros(len(s), bool)
        out[o] = d[o] <= self.len[j[o] * self.nx + i[o]] + eps
        return out


def tidy(keep, ds, hole, piece):
    """Close holes shorter than `hole` mm, then drop pieces shorter than `piece` mm (ds = arc length samples)."""
    keep = keep.copy(); N = len(keep) - 1
    for a, b in runs(~keep):
        if a > 0 and b <= N and ds[b] - ds[a] < hole: keep[a:b] = True
    for a, b in runs(keep):
        if ds[min(b, N)] - ds[a] < piece: keep[a:b] = False
    return keep


def build(p, res=RES):
    S, e, ro = p["S"], np.radians(p["elev"]), np.radians(p["roll"]); kz = p["pm"] / np.cos(e)
    cam = Camera(azim=0.0, elev=p["elev"]); R = np.array([[np.cos(ro), -np.sin(ro)], [np.sin(ro), np.cos(ro)]])
    def page(r, a, T):
        s, d = cam.project(np.column_stack([S * r * np.cos(a), S * r * np.sin(a), kz * (T - p["T0"])]))
        m = 1 / np.maximum(1 + d / p["D"], 0.05)
        return (s * m[:, None]) @ R.T + [p["cx"], p["cy"]], d
    a0 = np.radians(p["az"]); lad = ladder(p["n"], p["lo"], p["hi"]); dT = p["gap"] / p["pm"]
    dLs = np.r_[lad, 1e-9, -lad[::-1]]; st = [strand(x, r0=60.0, r_out=60.0, step=0.05) for x in dLs]
    C = []
    for i, s in enumerate(st):
        r, a, T = s.r, s.phi, s.T
        if i == p["n"]:                                   # the undecided line: onto the helix r = 4, T = 8 phi, for ever
            q = int(np.argmin(np.abs(r - 4.0005 + 1e9 * (np.arange(len(r)) > np.argmin(r))))); x = np.arange(0.0125, 40, 0.0125)
            r, a, T = np.r_[r[:q + 1], np.full(len(x), 4.0)], np.r_[a[:q + 1], a[q] + x], np.r_[T[:q + 1], T[q] + 8 * x]
        s2, d = page(r, a + a0, T + i * dT)
        C.append(dict(s=s2, d=d, r=r, a=a, T=T + i * dT, q=int(np.argmin(r)), fate="hair" if i == p["n"] else s.fate))
    return st, C, page


def at(c, idx):
    g = np.arange(len(c["d"])); f = lambda v: np.interp(idx, g, v)
    return np.column_stack([f(c["s"][:, 0]), f(c["s"][:, 1])]), f(c["d"])


def match(a, b, tear=2.5):
    """Matched sample indices of two neighbouring strands."""
    if a["fate"] == b["fate"] == "escape":
        u = np.linspace(0, 1, 2500); na, nb = len(a["r"]) - 1, len(b["r"]) - 1
        return np.r_[u * a["q"], a["q"] + u[1:] * (na - a["q"])], np.r_[u * b["q"], b["q"] + u[1:] * (nb - b["q"])]
    if a["fate"] == b["fate"]:
        u = np.linspace(0, 1, 4000); return u * (len(a["r"]) - 1), u * (len(b["r"]) - 1)
    ph = np.arange(0, min(a["a"][-1], b["a"][-1]), 0.01)     # the tear: joined at equal azimuth until the fates part
    ia, ib = np.interp(ph, a["a"], np.arange(len(a["r"]))), np.interp(ph, b["a"], np.arange(len(b["r"])))
    ra, rb = np.interp(ia, np.arange(len(a["r"])), a["r"]), np.interp(ib, np.arange(len(b["r"])), b["r"])
    far = (np.abs(ra - rb) > 0.12) & (ph > 3)
    k = int(np.argmax(far)) if far.any() else len(ph)
    return ia[:k], ib[:k]


def piece(res=RES, **kw):
    p = {**P, **kw}; st, C, page = build(p); n = len(C); buf = Buffer(res)
    M = [match(C[i], C[i + 1]) for i in range(n - 1)]
    for i, (ia, ib) in enumerate(M): buf.strip(*at(C[i], ia), *at(C[i + 1], ib))
    # the horizon: far half of r = 2 (an open half pipe); in this camera that is cos a < 0
    th = np.linspace(np.pi / 2, 3 * np.pi / 2, 181); Tz = np.arange(-300, 700, 1.0)
    for t0, t1 in zip(th[:-1], th[1:]):
        o = np.full_like(Tz, 2.0); buf.strip(*page(o, 0 * Tz + t0, Tz), *page(o, 0 * Tz + t1, Tz))
    buf.freeze()
    gap = np.full((n,), None, object)
    for i in range(n):                                    # distance on the page to the next strand, across the line
        j = i if i < n - 1 else n - 2; ia, ib = M[j]; sa, sb = at(C[j], ia)[0], at(C[j + 1], ib)[0]
        t = np.gradient(sa, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-9)[:, None]; w = sb - sa
        g = np.abs(t[:, 0] * w[:, 1] - t[:, 1] * w[:, 0]); own = ia if i < n - 1 else ib
        gap[i] = np.interp(np.arange(len(C[i]["d"])), own, g, right=9.0)
    out = dict(escape=[], hair=[], plunge=[])
    for i, c in enumerate(C):
        k = i - p["n"]; lev = 3 if k % 8 == 0 else 2 if k % 4 == 0 else 1 if k % 2 == 0 else 0
        s, d = c["s"], c["d"]
        keep = buf.shows(s, d, 1.2)
        ds = np.r_[0, np.cumsum(np.hypot(*np.diff(s, axis=0).T))]
        if lev < 3: keep &= gap[i] * 2 ** lev >= p["sp"] * (1, 0.8, 0.7)[lev]      # the last lines run on to the fold itself
        keep = tidy(keep, ds, 2.0, 4.0)
        out[c["fate"]] += [s[a:b] for a, b in runs(keep) if b - a > 1 and (ds[b - 1] - ds[a] > 5 or c["r"][a:b].min() < 2.5)]
    rings = []; th = np.linspace(np.pi / 2, 3 * np.pi / 2, 1441)
    s0 = page(0 * th + 2, th, 0 * th)[0]; u = np.r_[0, np.cumsum(np.hypot(*np.diff(s0, axis=0).T))]
    full = th                                                # every second ring runs almost to the limb, the others stop
    for k in range(-500, 1300):                              # where they would only run along their neighbours
        T = k * p["ring"] / p["pm"]; c = p["trim"][k % 2]; th = full[(u > c) & (u < u[-1] - c)]
        s, d = page(np.full_like(th, 2.0), th, np.full_like(th, T)); ds = np.r_[0, np.cumsum(np.hypot(*np.diff(s, axis=0).T))]
        keep = tidy(buf.shows(s, d, 0.7), ds, 1.0, 3.5); rings += [s[a:b] for a, b in runs(keep) if b - a > 1]
    return {"layers": [("horizon", BLACK, rings), ("escape", BLACK, out["escape"] + out["hair"]), ("singularity", RED, out["plunge"])],
            "bounds": (0, 0, W_, H_)}
