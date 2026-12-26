"""ISOREDSHIFT r11 / opus-a: "Front to back", finished.
Outside the rim: every level of the shift of the gas's light is one whole curve. Red runs away without limit, and the rim of the hole is its last
level, drawn in red. Inside, no light comes back. What a sight line still has there is the place where it lands on the horizon: each black line joins the
places that lie on one flat sheet cut through the horizon, from its far edge (top left) to its near edge (lower right), as bent light shows them."""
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
GAP, GAP_RIM, GAP_BLUE = 0.475, 0.51, 1.05             # least room between neighbours, mm: open field; red at the rim; blue round the bluest point
FAR, NEAR = 0.48, 0.76                                  # the same inside the hole, mm: at its far edge, and at the edge nearest to us
HINGE, TOUCH = 6.0, 0.25                                # the flat sheets that cut the horizon turn about a line this far below it, M; ends touch the red rim, mm
FINE = 0.08                                             # blue steps may shrink towards the bluest point, but not below this share of the first
K = 267 / WIDE; HIGH = WIDE * 180 / 267
WIN = np.array([-CX * WIDE, -CY * HIGH, (1 - CX) * WIDE, (1 - CY) * HIGH])
T = np.radians(ROLL); TURN = np.array([[np.cos(T), np.sin(T)], [-np.sin(T), np.cos(T)]])


def on(q): return ((q > WIN[:2]) & (q < WIN[2:])).all(1)


def gap(A, B):
    """Least distance on paper (mm) between two sets of lines, inside the frame."""
    a = [q[on(q)] for q in A]; a = [q for q in a if len(q)]
    return cKDTree(np.vstack([densify(q, 0.008) for q in B])).query(np.vstack(a))[0].min() * K if a and B else np.inf


def start(q):
    """Rolled to the page. A closed line that leaves the page starts outside it, so the pen never lifts inside; one that stays starts at its own
    place round the hole, so the pen-down dots of the family do not line up into a seam."""
    q = q @ TURN; out = np.flatnonzero(~on(q))
    if np.allclose(q[0], q[-1]):
        n = out[0] if len(out) else int(len(q) * (len(q) * 0.618034 % 1)); q = np.vstack([q[n:-1], q[:n + 1]])
    return q


def nearest(prev, line, room, lo, hi=None):
    """The one level law of the sheet: the smallest step whose whole line stays `room` clear of the line before it."""
    clear = lambda d: gap(prev, line(d)) >= room
    hi = hi or lo
    while not clear(hi): lo, hi = hi, hi * 1.5
    for _ in range(9 if hi > lo else 0):
        m = (lo + hi) / 2; lo, hi = (lo, m) if clear(m) else (m, hi)
    return hi


class Sheet:
    def __init__(self, h=0.0125, extra=0.2):
        c = np.array([[WIN[i], WIN[j]] for i in (0, 2) for j in (1, 3)]) @ TURN.T            # page corners, unrolled
        lo, hi = c.min(0) - extra, c.max(0) + extra; x, y = np.arange(lo[0], hi[0], h), np.arange(lo[1], hi[1], h)
        self.d = Disk(INCL); self.g, _ = self.d.field(*np.meshgrid(x, y)); self.cg = contour_generator(x, y, self.g); self.memo = {}
        x, y = np.arange(-3.4, 3.4, 0.01), np.arange(-1.7, 4.2, 0.01); near, self.up = self.d.landing(*np.meshgrid(x, y))
        self.arcs = contour_generator(x, y, np.degrees(np.arctan2(near, self.up(*np.meshgrid(x, y)) + HINGE)))

    def level(self, g):
        """The whole curve(s) of one level g = 1/(1+z); g = 0 is the rim (the short second zero, at the singularity, is not on the sheet)."""
        g = round(float(g), 9)
        if g not in self.memo: self.memo[g] = [q for q in map(start, self.cg.lines(g)) if on(q).any() and (g > 0 or len(q) > 900)]
        return self.memo[g]

    def red(self):
        """From no shift to the rim. The step in ln(1+z) never shrinks in the open field; from ln(1+z) = 0.8 on the room grows a little and the step
        follows it. The whole tail is then stretched by a few per cent, so that the rim itself, g = 0, falls exactly on a step."""
        s, d, out = 0.0, 0.004, [1.0]
        while s < 0.8:
            d = nearest(self.level(out[-1]), lambda e: self.level(np.exp(-s - e)), GAP, d); s += d; out.append(np.exp(-s))
        m, d = len(out) - 1, out[-2] - out[-1]
        while True:
            g = out[-1]; room = GAP + (GAP_RIM - GAP) * np.clip((-np.log(g) - 0.8) / 0.8, 0, 1)
            left = gap(self.level(g), self.level(0.0)) / room                                       # steps left before the rim
            if left < 1.7: break
            d = nearest(self.level(g), lambda e: self.level(max(g - e, 1e-4)), room, d * 0.8); out.append(g - d)
        x = len(out) - 1 - m + left; n = round(x); law = CubicSpline(np.r_[0:len(out) - m, x], np.r_[out[m:], 0]); out = out[1:m + 1] + [max(float(law(k * x / n)), 0) for k in range(1, n + 1)]
        print(len(out), "red levels; steps of g", np.round(np.diff(out)[::6], 4), "last", np.round(np.diff(out)[-3:], 5)); return out

    def blue(self):
        """The same law on the other side. It has a summit, the bluest point, so there the step shrinks again while the room opens to a quiet eye."""
        top = np.nanmax(self.g); g, out = 1.0, []; first = nearest(self.level(1.0), lambda e: self.level(1.0 + e), GAP, 0.002); d = first
        while g + d < top:
            g += d; out.append(g); room = GAP + (GAP_BLUE - GAP) * ((g - 1) / (top - 1)) ** 1.5
            d = nearest(self.level(g), lambda e: self.level(g + e), room, FINE * first)
        print(len(out), "blue levels, bluest", round(top, 5), "steps", np.round(np.diff(out)[::4], 5)); return out

    def arc(self, v):
        """The points of the horizon on the flat sheet that leans v degrees towards us (hinge: a left-right line HINGE below the hole). We see each such cut
        down to the disk; there the gas covers the rest, so it ends on the rim, where its pen line touches the red one."""
        out = []
        for q in self.arcs.lines(v):
            q = densify(q, 0.004); h = self.up(*q.T)
            if np.allclose(q[0], q[-1]): n = np.argmin(h); q = np.vstack([q[n:-1], q[:n + 1]]); h = self.up(*q.T)      # start under the gas
            for i, j in runs(h > 0):
                p = q[i:j] @ TURN; d = self.rim.query(p)[0] * K
                if len(p) < 9: continue
                steep = np.abs(np.gradient(d)) / (np.hypot(*np.gradient(p, axis=0).T) * K)                 # 1: it meets the rim head on; 0: alongside
                k = np.flatnonzero(d > TOUCH * (0.4 + 0.6 * np.minimum(steep, 1)))
                if len(k) > 9: out.append(p[k[0]:k[-1] + 1])
        return out

    def horizon(self):
        """The sheet's level law again: from the far edge of the horizon to the near edge, each cut is the nearest one that stays clear of the last along
        its whole length."""
        self.rim = cKDTree(np.vstack([densify(q, 0.003) for q in self.level(0.0)])); deep = lambda v: max((self.rim.query(q)[0].max() * K for q in self.arc(v)), default=0)
        end = np.degrees(np.arctan(2 / HINGE)); v, out, at = -end, [], []
        while deep(v) < 1.25 * FAR: v += 0.02
        while deep(v) > 0.5 * NEAR or v < 0:
            out.append(self.arc(v)); at.append(v); room = FAR + (NEAR - FAR) * np.clip((v + end) / (2 * end), 0, 1) ** 2.5
            v += nearest(out[-1], lambda e: self.arc(v + e), room, 0.05)
        print(len(out), "cuts of the horizon, lean in deg", np.round(at, 2)[::8], round(at[-1], 2)); return [q[::-1] if n % 2 else q for n, c in enumerate(out) for q in c]


def framed(q):
    """The parts of a line inside the page, each ended exactly ON the frame."""
    lo, hi = WIN[:2] + 1e-7, WIN[2:] - 1e-7; ok = ((q > lo) & (q < hi)).all(1); out = []
    def edge(a, b):                                   # a outside, b inside: the point where the line crosses the frame
        d = np.where(np.abs(b - a) < 1e-15, 1e-15, b - a); t = np.where(a < lo, (lo - a) / d, np.where(a > hi, (hi - a) / d, 0))
        return np.clip(a + t.max() * (b - a), lo, hi)
    for i, j in runs(ok):
        out.append(np.vstack(([edge(q[i - 1], q[i])[None]] if i else []) + [q[i:j]] + ([edge(q[j], q[j - 1])[None]] if j < len(q) else [])))
    return out


def piece():
    f = Sheet(); page = lambda strokes: [p for q in strokes for p in framed(q)]
    red = [q for v in f.red() for q in f.level(v)]; blue = [q for v in f.blue() for q in f.level(v) if length([q]) * K > 25]
    return {"layers": [("blueshift", BLUE, page(blue)), ("redshift, up to no limit at the rim", RED, page(red)),
                       ("no shift, and the horizon", BLACK, page(f.level(1.0)) + f.horizon())], "bounds": tuple(WIN)}
