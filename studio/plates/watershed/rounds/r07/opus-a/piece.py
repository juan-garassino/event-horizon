"""LIGHT STANDS STILL, round 7 (opus-a): "The Standing Beam". Light aimed straight out from three places: just outside the horizon
(black, leaves in every direction), exactly on it (blue, stands: straight upright lines), just inside (red, closes on r = 0).
Space is the ground, seen from above; time is height. Every curve is closed form, every hidden part exact. See NOTES.md."""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from lens import *
from physics import outgoing_ray

W, H = 267.0, 180.0
P = dict(kx=24.0, elev=48.0, kT=0.16, ox=100.0, oy=60.0,   # mm per M; view; height of 1 M of time in units of 1 M of length; page place of r = 0, T = 0
         eo=0.30, ei=0.010, back=60.0,                     # outer / inner flash: distance from r = 2 at T = 0; how far back in time lines are followed
         turn=3.0, d=0.97, sr=1.3, blue=1.7, bmin=0.62, touch=0.40) # least gap between black rays (mm); red page step; blue spacing mid / rim; closest approach


def cuts(q, v, m=4):
    f = np.flatnonzero(np.diff(np.r_[0, v.astype(int), 0]))
    return [q[a:b] for a, b in zip(f[::2], f[1::2]) if b - a > m]


def piece(**kw):
    c = dict(P, **kw); e = np.radians(c["elev"]); k = c["kx"]; se = np.sin(e) * k; kz = c["kT"] * np.cos(e) * k
    ox, oy, B, R = c["ox"], c["oy"], c["back"], 2 * k
    page = lambda r, f, T: np.column_stack([ox + k * r * np.sin(f), oy + se * r * np.cos(f) + kz * T])   # f = 0 is the far side
    def hist(r0, r_end, n):                                      # one ray (r, T) through r0 at T = 0, from T = -back
        p = outgoing_ray(2 + (r0 - 2) * np.exp(-B / 4), r_end, n); s = 1 if r0 > 2 else -1
        return p[:, 0], p[:, 1] - np.interp(r0, p[::s, 0], p[::s, 1])
    ro, To = hist(2 + c["eo"], 16.0, 5000); ri, Ti = hist(2 - c["ei"], 16.0, 5000)
    g = np.linspace(-B, To[-1], 900); G = np.interp(g, To, ro)      # outer wavefronts: what the black sheet hides
    h = np.r_[np.linspace(-B, Ti[-1] - 3, 700), Ti[-1] - 3 * np.linspace(1, 0, 400)[1:] ** 2]; K = np.interp(h, Ti, ri)

    def past_black(q, T):                                         # not behind the near side of the black sheet
        ok = np.ones(len(q), bool)
        for t, r in zip(g, G): ok &= (t <= T + 0.15) | (((q[:, 0] - ox) / k) ** 2 + ((q[:, 1] - oy - kz * t) / se) ** 2 < r * r)
        return ok

    # the lip (where the black sheet turns over towards us) and the outline of the red body, both exact envelopes of wavefronts
    x = R * np.sin(np.linspace(-np.pi / 2, np.pi / 2, 1200))
    lip = np.max([oy + kz * t - se * np.sqrt(np.maximum(r * r - (x / k) ** 2, 0)) for t, r in zip(g, G)], axis=0)
    low = lambda q: np.interp(q[:, 0] - ox, x, lip)
    top = np.max([np.where(r * k > abs(x), oy + kz * t + se * np.sqrt(np.maximum(r * r - (x / k) ** 2, 0)), -99) for t, r in zip(h, K)], axis=0)
    LIP = np.column_stack([ox + x, lip]); RIM = np.column_stack([ox + x, top])[(top > lip) & (R - abs(x) > c["touch"])]

    # black: whole rays, all round
    s = np.r_[0, np.cumsum(np.hypot(k * np.diff(ro), kz * np.diff(To)))]; u = np.arange(0, s[-1], 0.3)
    r, T = np.interp(u, s, ro), np.interp(u, s, To)
    def ray(f):
        q = page(r, f, T); on = np.flatnonzero((q[:, 0] > -1) & (q[:, 0] < W + 1) & (q[:, 1] > -1) & (q[:, 1] < H + 1))
        q, t = q[on[0]:on[-1] + 1], T[on[0]:on[-1] + 1]; v = past_black(q, t)
        near = abs(q[:, 0] - ox) < R
        if np.cos(f) > 0: v &= ~near                                 # behind the beam
        else: v &= ~near | (q[:, 1] <= low(q))                       # near side: from the lip outwards
        return cuts(q, v)
    fs = np.radians(np.arange(3.0, 180.0, 3.0)); need = []             # smallest turn to the next ray that keeps them apart
    for f in fs:
        p = ray(f); a, b = 0.3, c["turn"]
        if not p: need.append(np.nan); continue
        tree = cKDTree(np.vstack(p))
        for _ in range(6):
            m = (a + b) / 2; q = ray(f + np.radians(m)); dd = tree.query(np.vstack(q))[0] if q else np.array([9.0])
            bad = 0.3 * (dd < 0.5).sum() > 2.5 or np.quantile(dd, 0.12) < c["d"]
            a, b = (m, b) if bad else (a, m)
        need.append(b)
    need = np.array(need); ok = np.isfinite(need)
    fine = np.radians(np.linspace(0, 180, 3000)); nd = np.interp(fine, fs[ok], np.convolve(np.pad(need[ok], 2, "edge"), [.1, .2, .4, .2, .1], "valid"))
    cum = np.r_[0, np.cumsum(np.degrees(np.diff(fine)) / nd[1:])]; n = int(cum[-1])
    F = np.interp((np.arange(n) + 0.5) * cum[-1] / n, cum, fine); black = [LIP]
    for f in np.r_[F, -F]: black += ray(f)
    print("rays", 2 * n, "turn", np.round(need[::4], 2))

    # red: whole wavefronts, evenly stepped on the side that faces us; each ends on the body's outline
    t = np.linspace(-B, Ti[-1] - 0.004, 60000); rr = np.interp(t, Ti, ri); y = kz * t - se * rr
    lev = np.arange(y[-1] - 0.9, y[0], -c["sr"]); red = [RIM]; f = np.linspace(0, 2 * np.pi, 1600); edge = np.arange(lip[0], oy + kz * Ti[-1] + 5, 0.3)
    drawn = [RIM] + [np.column_stack([np.full(len(edge), ox + a), edge]) for a in (-R, R)]
    Y = np.interp(lev, y, t)
    rank = [next(j for j, m in enumerate((8, 4, 2, 1)) if i % m == 0) for i in range(len(Y))]     # every 8th front runs furthest along
    for i in np.argsort(rank, kind="stable"):                          # the outline, then every 4th, 2nd, and the rest between them
        tt = Y[i]
        rt = np.interp(tt, t, rr); q = page(rt, f, tt); X = q[:, 0] - ox
        near = q[:, 1] < np.interp(X, x, top) - 0.02
        near &= (q[:, 1] > low(q) + 0.35)
        for tk in Y[Y > tt]:                                          # hidden by the body above it
            near &= ((X / k) ** 2 + ((q[:, 1] - oy - kz * tk) / se) ** 2 > np.interp(tk, t, rr) ** 2)
        near &= cKDTree(np.vstack(drawn)).query(q)[0] > c["touch"]
        got = cuts(q, near, 8)
        if got: got = [max(got, key=len)]                              # one front, one line: never a leftover crumb
        red += got; drawn += got

    # blue: light exactly at r = 2 (far half), evenly round the circle until the rim, where the page spacing would fall below bmin
    b = [0.0]
    while R - b[-1] > c["bmin"]: b.append(b[-1] + max(c["bmin"], c["blue"] * np.sqrt(max(1 - (b[-1] / R) ** 2, 0))))
    b = np.array(b) * R / b[-1]; blue = []
    for i, a in enumerate(np.r_[-b[:0:-1], b]):
        edge = R - abs(a) < 1e-6
        y0 = np.interp(a, x, lip) if edge else np.interp(a, x, np.where(top > lip, top, lip))
        q = np.array([[ox + a, y0], [ox + a, H]]); blue.append(q if i % 2 else q[::-1])
    return {"layers": [("light that leaves", BLACK, black), ("light that stands", BLUE, blue), ("light that falls", RED, red)], "bounds": (0, 0, W, H)}
