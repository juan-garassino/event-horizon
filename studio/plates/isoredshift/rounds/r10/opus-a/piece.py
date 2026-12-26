"""ISOREDSHIFT r10 / opus-a: "Front to back". r09/opus-a with its centre finished.
Outside the rim: every level of 1+z is one whole curve of the gas's light, followed down to the horizon, where the shift
has no end; the lines tighten onto that rim. Inside the rim no light comes back. What each sight line still has there is
the place where it hits the horizon: the horizon is cut from front to back into equal slices, and bent light bows the cuts."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from contourpy import contour_generator
from scipy.interpolate import CubicSpline
from field import Disk

INCL, WIDE, ROLL = 48.0, 20.5, 22.0                    # view from the disk axis (deg), window (M), roll of the head (deg)
CX, CY = 0.5930, 0.5244                                 # place of the hole on the sheet: no line grazes the frame, no corner scrap
GAP, GAP_RIM = 0.475, 0.545                            # least gap between levels, mm: in the open field, and at the rim
FIRST = 0.0                                            # first level of the ladder (0: as near to no shift as GAP allows)
CUT, BACK = 0.5, 4.0                                    # room between cuts of the horizon, mm; first cut, deg from its far side
K = 267 / WIDE; HIGH = WIDE * 180 / 267
WIN = np.array([-CX * WIDE, -CY * HIGH, (1 - CX) * WIDE, (1 - CY) * HIGH])
T = np.radians(ROLL); TURN = np.array([[np.cos(T), np.sin(T)], [-np.sin(T), np.cos(T)]])


class Landing:
    """Where a swallowed sight line meets the horizon, in units of M: depth = distance towards us along the disk plane
    (+2 the nearest point of the horizon, -2 the farthest), height = above the disk plane (0 on the rim)."""
    def __init__(self, d):
        ray = d.rays; cap = np.flatnonzero(ray.U.max(1) >= 0.5); U = ray.U[cap]; i = np.arange(len(cap))
        j = np.argmax(U >= 0.5, axis=1); u0, u1 = U[i, j - 1], U[i, j]
        self.turn = CubicSpline(np.r_[0, ray.b[cap]], np.r_[0, (j - 1 + (0.5 - u0) / (u1 - u0)) * ray.h])
        self.i, self.bmax = d.i, ray.b[cap[-1]]

    def __call__(self, x, y):
        b = np.maximum(np.hypot(x, y), 1e-9); f = np.where(b < self.bmax, self.turn(np.minimum(b, self.bmax)), np.nan)
        up = np.sin(f) * y / b
        return 2 * (np.cos(f) * np.sin(self.i) - up * np.cos(self.i)), 2 * (np.cos(f) * np.cos(self.i) + up * np.sin(self.i))


class Field:
    def __init__(self, h=0.0125):
        c = np.array([[WIN[i], WIN[j]] for i in (0, 2) for j in (1, 3)]) @ TURN.T            # page corners, unrolled
        lo, hi = c.min(0) - 0.2, c.max(0) + 0.2
        x, y = np.arange(lo[0], hi[0], h), np.arange(lo[1], hi[1], h); X, Y = np.meshgrid(x, y)
        self.d = d = Disk(INCL, 150); b, a = np.maximum(np.hypot(X, Y), 0.006), np.arctan2(X, -Y)
        u, z = d.field(0, b, a); assert u.min() > 1 / 150
        self.s = np.log(z); self.cg = contour_generator(x, y, self.s); self.memo = {}
        self.rim = [self.start(q) for q in contour_generator(x, y, u).lines(0.4999)]
        self.land = Landing(d); g = np.arange(-4.8, 4.8, h); G = np.meshgrid(g, g)
        r = np.hypot(*G); self.cuts = contour_generator(g, g, np.where(r < 4.75, self.land(*G)[0], np.nan))

    def cut(self, v):
        """The horizon at one distance towards us (v, in M from its centre along the disk plane). The camera sees each cut down to the
        disk; there the gas covers the rest."""
        out = []
        for q in self.cuts.lines(v):
            h = self.land(*q.T)[1]
            if np.allclose(q[0], q[-1]): n = np.argmin(h); q = np.vstack([q[n:-1], q[:n + 1]]); h = self.land(*q.T)[1]    # start under the gas
            k = np.flatnonzero(np.diff(h > 0)); at = lambda i: q[i] + h[i] / (h[i] - h[i + 1]) * (q[i + 1] - q[i])
            out += [np.vstack([at(i), q[i + 1:j + 1], at(j)]) @ TURN for i, j in zip(k[:-1], k[1:]) if h[i + 1] > 0]
        return out

    def slices(self):
        """The red ladder's own rule, inside: from the far side to the near side, each cut is the nearest one that stays CUT clear of
        the last along its whole length, and the step never shrinks."""
        v, d, out, at = -2 * np.cos(np.radians(BACK)), 0.002, [], []
        while v < 2 and self.cut(v):
            out.append(self.cut(v)); at.append(v); lo, hi = d, 0.12
            clear = lambda e: not self.cut(v + e) or self.gap(out[-1], self.cut(v + e)) >= CUT
            for _ in range(0 if clear(d) else 12):
                m = (lo + hi) / 2; lo, hi = (lo, m) if clear(m) else (m, hi)
            d = d if clear(d) else hi; v += d
        print(len(out), "cuts of the horizon, M:", np.round(at, 3)[::12], "last", round(at[-1], 3), "last step", round(d, 4))
        return [q[::-1] if n % 2 else q for n, c in enumerate(out) for q in c]

    def start(self, q):
        """Rolled to the page. A closed line that leaves the page starts outside it, so the pen never lifts inside; one that stays
        starts at its own place round the hole, so the pen-down dots of the family do not line up into a seam."""
        q = q @ TURN; out = np.flatnonzero(~self.on(q))
        if np.allclose(q[0], q[-1]):
            n = out[0] if len(out) else int(len(q) * (len(q) * 0.618034 % 1)); q = np.vstack([q[n:-1], q[:n + 1]])
        return q

    def on(self, q): return ((q > WIN[:2]) & (q < WIN[2:])).all(1)

    def level(self, s):
        s = round(float(s), 7)
        if s not in self.memo: self.memo[s] = [q for q in map(self.start, self.cg.lines(s)) if self.on(q).any()]
        return self.memo[s]

    def gap(self, A, B):
        a = [q[self.on(q)] for q in A]; a = [q for q in a if len(q)]
        return cKDTree(np.vstack([densify(q, 0.008) for q in B])).query(np.vstack(a))[0].min() * K if a and B else np.inf

    def step(self, s, sign, least, room):
        lo, hi = least, least; clear = lambda d: self.gap(self.level(sign * s), self.level(sign * (s + d))) >= room
        while not clear(hi): lo, hi = hi, hi * 1.5
        for _ in range(7 if hi > lo else 0):
            m = (lo + hi) / 2
            lo, hi = (lo, m) if clear(m) else (m, hi)
        return hi

    def ladder(self, first=0.0):
        """One ladder for both pens. Each level is the nearest one that stays clear of the last along its whole length; the
        step never shrinks; the room it must leave grows from GAP to GAP_RIM as the shift runs away towards the rim."""
        top = -np.nanmin(self.s); t, d, out = 0.0, max(first, 0.004), []
        while True:
            room = GAP + (GAP_RIM - GAP) * np.clip((t - 0.8) / 1.2, 0, 1)
            d = self.step(t, 1, d, room)
            if t + d < top: d = max(d, self.step(t, -1, d, room))
            if self.gap(self.level(t + d), self.rim) < GAP_RIM: return out, top
            t += d; out.append(t)


def framed(q):
    """The parts of a line inside the page, each ended exactly ON the frame."""
    lo, hi = WIN[:2] + 1e-7, WIN[2:] - 1e-7; on = ((q > lo) & (q < hi)).all(1); out = []
    def edge(a, b):                                   # a outside, b inside: the point where the line crosses the frame
        d = np.where(np.abs(b - a) < 1e-15, 1e-15, b - a); t = np.where(a < lo, (lo - a) / d, np.where(a > hi, (hi - a) / d, 0))
        return np.clip(a + t.max() * (b - a), lo, hi)
    for i, j in runs(on):
        out.append(np.vstack(([edge(q[i - 1], q[i])[None]] if i else []) + [q[i:j]] + ([edge(q[j], q[j - 1])[None]] if j < len(q) else [])))
    return out


def piece():
    f = Field(); levels, top = f.ladder(FIRST)
    print(len(levels), np.round(levels, 4), "bluest", round(top, 4))
    red = [q for v in levels for q in f.level(v)]
    blue = [q for v in levels if v < top for q in f.level(-v) if np.ptp(q, axis=0).max() * K > 2]
    page = lambda strokes: [p for q in strokes for p in framed(q)]
    return {"layers": [("blueshift", BLUE, page(blue)), ("redshift", RED, page(red)),
                       ("no shift, horizon", BLACK, page(f.level(0.0)) + f.rim + f.slices())], "bounds": tuple(WIN)}
