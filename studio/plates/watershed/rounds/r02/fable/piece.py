"""LIGHT STANDS STILL, "The Lily" (fable line, round 2).

One ring of light, a true circle set off centre so that it straddles r = 2, every point aimed outward.
Its wavefronts at equal ticks of Painleve-Gullstrand time (flat slices) are stacked along the time axis:
one unbroken sheet. Black = the part outside r = 2 (escapes), red = the part inside (ends at r = 0).
"""
import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import minimum_filter
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import G_out
from lens import BLACK, RED

P = dict(R=2.7, a=0.95,          # radius of the ring of light at T = 0 and offset of its centre from the hole, in M
         T0=-22.0, T1=12.1,       # time window (T1 a whole number of ticks: the last wavefront is the lip)
         kx=20.0, kT=8.2,        # mm per M of length, mm per M of time
         tick=0.11,              # M of time between wavefronts
         azim=207.0, elev=18.0,  # where the viewer stands
         roll=-58.0,             # turn of the finished picture on the sheet, degrees
         at=(83.0, 75.0),        # where the event r = 0, T = 0 lands on the sheet, mm
         dmin=0.40,              # pitch below which every 2nd wavefront gives way, mm
         bar=(7, 0.62))          # r = 0: number of strokes and their pitch, mm
PIX = 0.2                        # depth buffer cell, mm

_s = np.geomspace(1e-13, 1, 6000)
_ro = 2 + _s * 400; _go = G_out(_ro)
_ri = 2 - _s * 2; _ri[-1] = 0.0; _gi = G_out(_ri)


def flow(r0, T):
    """Radius at time T of outward-aimed light that is at r0 when T = 0; 0 once it has reached r = 0."""
    g = G_out(r0) + T
    return np.where(r0 > 2, np.interp(g, _go, _ro), np.where(g >= 0, 0.0, np.interp(g, _gi, _ri)))


def setup(p):
    a, R0 = p["a"], p["R"]; ph = np.arccos((4 + a * a - R0 * R0) / (4 * a))      # the ring crosses r = 2 at phi = +-ph (exact)
    s = np.geomspace(1e-11, 1, 700)
    out, inn = ph * (1 - s), ph + (np.pi - ph) * s
    arcs = {"out": np.r_[-out, out[::-1]], "in": np.r_[inn, 2 * np.pi - inn[::-1]]}   # they meet on the two standing lines
    A, E, B = np.radians([p["azim"], p["elev"], p["roll"]])
    right = np.array([-np.sin(A), np.cos(A), 0]); fwd = -np.array([np.cos(A) * np.cos(E), np.sin(A) * np.cos(E), np.sin(E)])
    up = np.cross(right, fwd)
    M = np.array([np.cos(B) * right - np.sin(B) * up, np.sin(B) * right + np.cos(B) * up, fwd]) * [p["kx"], p["kx"], p["kT"]]
    r0 = {k: a * np.cos(f) + np.sqrt(R0 ** 2 - (a * np.sin(f)) ** 2) for k, f in arcs.items()}

    def ring(k, T, ds):
        """Wavefront arc at time T: sheet x, y, depth (mm) and the same for its time derivative, evenly resampled."""
        f, r = arcs[k], flow(r0[k], T); u = np.stack([np.cos(f), np.sin(f), 0 * f], -1)
        v = np.where(r > 1e-6, 1 - np.sqrt(2 / np.maximum(r, 1e-6)), 0)[:, None] * u + [0, 0, 1]
        q = np.hstack([(r[:, None] * u + [0, 0, T]) @ M.T + [*p["at"], 0], v @ M.T])
        d = np.r_[0, np.cumsum(np.hypot(*np.diff(q[:, :2], axis=0).T))]
        t = np.linspace(0, d[-1], max(int(d[-1] / ds), 4))
        return np.column_stack([np.interp(t, d, q[:, i]) for i in range(6)]), t[1]
    axis = lambda T: np.outer(T, M @ [0, 0, 1]) + [*p["at"], 0]
    return ring, axis, -G_out(R0 - a)


def depth_buffer(p, ring, pad=6.0):
    nx, ny = int((267 + 2 * pad) / PIX), int((180 + 2 * pad) / PIX); z = np.full(ny * nx, np.inf)
    dT = 0.6 * PIX / p["kT"]
    for T in np.arange(p["T0"], p["T1"] + dT / 2, dT):
        for k in ("out", "in"):
            q, _ = ring(k, T, 0.7 * PIX)
            ix, iy = np.floor((q[:, 0] + pad) / PIX).astype(int), np.floor((q[:, 1] + pad) / PIX).astype(int)
            ok = (ix >= 0) & (iy >= 0) & (ix < nx) & (iy < ny)
            np.minimum.at(z, iy[ok] * nx + ix[ok], q[ok, 2])
    return minimum_filter(z.reshape(ny, nx), 3), pad


def visible(q, step, buf, need=0.0, bar=None, edge=None, heal=1.5, snap=6.0):
    """Parts of a wavefront that no nearer part of the sheet hides. Ends are snapped to the exact outline,
    i.e. to the points where the surface turns edge-on to the viewer."""
    z, pad = buf; ny, nx = z.shape
    ix, iy = np.floor((q[:, 0] + pad) / PIX).astype(int), np.floor((q[:, 1] + pad) / PIX).astype(int)
    inside = (ix >= 0) & (iy >= 0) & (ix < nx) & (iy < ny)
    n = np.cross(np.gradient(q[:, :3], axis=0), q[:, 3:])
    slope = np.minimum(np.hypot(n[:, 0], n[:, 1]) / np.maximum(np.abs(n[:, 2]), 1e-9), 15)
    ok = inside & (q[:, 2] <= z[np.where(inside, iy, 0), np.where(inside, ix, 0)] + 0.5 + 2.2 * PIX * slope)
    flips = np.flatnonzero(np.diff(np.sign(n[:, 2])) != 0) + 1
    e = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0])); m = []
    for a, b in zip(e[::2], e[1::2]):                        # heal pinholes of the buffer
        if m and (a - m[-1][1]) * step <= heal and inside[m[-1][1]:a].all(): m[-1][1] = b
        else: m.append([a, b])
    show = np.zeros(len(q), bool)
    for a, b in m:
        if (b - a) * step < 1.0: continue
        near = lambda i: flips[np.abs(flips - i) * step < snap]
        if a > 0 and len(near(a)): a = near(a)[np.argmin(np.abs(near(a) - a))]
        if b < len(q) and len(near(b)): b = near(b)[np.argmin(np.abs(near(b) - b))]
        show[a:b] = True
        if edge is not None: edge += [q[i, :3] for i in (a, b) if i in flips]
    # pitch rule: pitch = distance on the sheet between this wavefront and the next one, per M of time
    pitch = np.abs(n[:, 2]) / np.maximum(np.hypot(*np.gradient(q[:, :2], axis=0).T), 1e-9)
    show &= pitch >= need
    if bar is not None:                                      # the bar r = 0 stands in front
        o, d, half = bar; w = q[:, :2] - o
        show &= ~((w @ d > 0) & (np.abs(w @ [-d[1], d[0]]) < half))
    e = np.flatnonzero(np.diff(np.r_[0, show.astype(int), 0]))
    return [q[a:b, :2] for a, b in zip(e[::2], e[1::2]) if (b - a) * step > (1.5 if a == 0 or b == len(q) else 14.0)]


def build(p):
    ring, axis, Tc = setup(p); buf = depth_buffer(p, ring); got = {"out": [], "in": []}
    o, far = axis(np.array([Tc, Tc + 60.0]))[:, :2]; d = (far - o) / np.hypot(*(far - o))
    n, gap = p["bar"]; bar = (o, d, (n - 1) / 2 * gap + 0.55)
    rim = {(k, side): [] for k in ("out", "in") for side in (False, True)}
    lo, hi = round(p["T0"] / p["tick"]), round(p["T1"] / p["tick"])
    for i in range(lo, hi + 1):
        T, j = i * p["tick"], hi - i
        # Where wavefronts pile up edge-on closer than the pen can draw, every 2nd ends, then every 4th ...
        skip = (j & -j) if j else 2 ** 30
        for k in ("out", "in"):
            e = []
            got[k] += visible(*ring(k, T, 0.1), buf, p["dmin"] / (skip * p["tick"]), bar, e)
            for pt in e:
                side = (pt[:2] - o) @ [-d[1], d[0]]
                if abs(side) > 12: rim[k, bool(side > 0)].append(pt[:2])      # the fold at r = 0 needs no outline: the bar is there
    for (k, _), pts in rim.items():                          # the exact outline of the sheet, on which every tip ends
        if len(pts) < 3: continue
        pts = np.array(pts); cut = np.flatnonzero(np.hypot(*np.diff(pts, axis=0).T) > 6) + 1
        got[k] += [c for c in np.split(pts, cut) if len(c) > 5]
    got["bar"] = [np.array([o, far]) + (m - (n - 1) / 2) * gap * np.array([-d[1], d[0]]) for m in range(n)]
    return got


def piece():
    g = build(P)
    return {"layers": [("light that leaves", BLACK, g["out"]), ("light that does not, and r = 0", RED, g["in"] + g["bar"])],
            "bounds": (0, 0, 267, 180)}
