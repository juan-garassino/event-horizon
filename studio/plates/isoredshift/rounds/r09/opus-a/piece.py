"""ISOREDSHIFT r09 / opus-a: "One skin". r07/opus-b with its two cuts healed. The view comes up from the disk's edge, and the
opaque gas is followed all the way down to the horizon: then the first thing every ray meets, above and below the
hole, is one continuous sheet of gas. There is no blade edge, no page seam and no inner rim left for a line to stop at.
Every level of 1+z is one whole curve: it closes round the hole or leaves by the frame."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from contourpy import contour_generator
from field import Disk

INCL, WIDE, ROLL = 48.0, 20.5, 22.0                   # view from the disk axis (deg), window (M), roll of the head (deg)
CX, CY = 0.59, 0.53                                    # place of the hole on the sheet
GAP, LAT = 0.475, 2.0                                   # least gap between levels, mm; latitude step on the horizon, deg
K = 267 / WIDE; HIGH = WIDE * 180 / 267
WIN = np.array([-CX * WIDE, -CY * HIGH, (1 - CX) * WIDE, (1 - CY) * HIGH])
T = np.radians(ROLL); TURN = np.array([[np.cos(T), np.sin(T)], [-np.sin(T), np.cos(T)]])


class Field:
    def __init__(self, h=0.0125):
        c = np.array([[WIN[i], WIN[j]] for i in (0, 2) for j in (1, 3)]) @ TURN.T            # page corners, unrolled
        lo, hi = c.min(0) - 0.2, c.max(0) + 0.2
        x, y = np.arange(lo[0], hi[0], h), np.arange(lo[1], hi[1], h); X, Y = np.meshgrid(x, y)
        d = Disk(INCL, 150); b, a = np.maximum(np.hypot(X, Y), 0.006), np.arctan2(X, -Y)
        u, z = d.field(0, b, a); assert u.min() > 1 / 150
        self.s = np.log(z); self.cg = contour_generator(x, y, self.s); self.memo = {}
        self.rim = [self.start(q) for q in contour_generator(x, y, u).lines(0.4999)]
        ray = d.rays; cap = ray.U.max(1) >= 0.5; ph = np.argmax(ray.U >= 0.5, axis=1) * ray.h     # where a ray lands
        fine = lambda v: np.interp(b, ray.b[cap], v[cap], right=np.nan)
        i = np.arange(len(ph)); j = np.maximum(np.argmax(ray.U >= 0.5, axis=1), 1); u0, u1 = ray.U[i, j - 1], ray.U[i, j]
        ph = fine((j - 1 + (0.5 - u0) / np.where(u1 > u0, u1 - u0, 1)) * ray.h)
        lat = np.degrees(np.arcsin(np.clip(np.cos(ph) * np.cos(d.i) + np.sin(ph) * Y / b * np.sin(d.i), -1, 1)))
        cl = contour_generator(x, y, np.where(u >= 0.5, lat, np.nan))
        self.globe = [q @ TURN for v in np.arange(LAT, 90, LAT) for q in cl.lines(v)]

    def start(self, q):
        """Rolled to the page; a closed line that leaves the page starts outside it, so the pen never lifts inside."""
        q = q @ TURN; out = np.flatnonzero(~self.on(q))
        if len(out) and np.allclose(q[0], q[-1]): q = np.vstack([q[out[0]:-1], q[:out[0] + 1]])
        return q

    def on(self, q): return ((q > WIN[:2]) & (q < WIN[2:])).all(1)

    def level(self, s):
        s = round(float(s), 7)
        if s not in self.memo: self.memo[s] = [q for q in map(self.start, self.cg.lines(s)) if self.on(q).any()]
        return self.memo[s]

    def gap(self, A, B):
        a = [q[self.on(q)] for q in A]; a = [q for q in a if len(q)]
        return cKDTree(np.vstack([densify(q, 0.008) for q in B])).query(np.vstack(a))[0].min() * K if a and B else np.inf

    def step(self, s, sign, least):
        lo, hi = least, least
        while self.gap(self.level(sign * s), self.level(sign * (s + hi))) < GAP: lo, hi = hi, hi * 1.5
        for _ in range(7 if hi > lo else 0):
            m = (lo + hi) / 2
            if self.gap(self.level(sign * s), self.level(sign * (s + m))) < GAP: lo = m
            else: hi = m
        return hi


def piece():
    f = Field(); top = -np.nanmin(f.s); t, d = 0.0, 0.004; levels = []
    while True:                                       # one ladder for both pens; its step never shrinks
        d = f.step(t, 1, d)
        if t + d < top: d = max(d, f.step(t, -1, d))
        if f.gap(f.level(t + d), f.rim) < GAP: break
        t += d; levels.append(t)
    print(len(levels), np.round(levels, 3), "bluest", top)
    red = [q for v in levels for q in f.level(v)]
    blue = [q for v in levels if v < top for q in f.level(-v) if np.ptp(q, axis=0).max() * K > 2]
    return {"layers": [("blueshift", BLUE, blue), ("redshift", RED, red),
                       ("no shift, horizon", BLACK, f.level(0.0) + f.rim + f.globe)], "bounds": tuple(WIN)}
