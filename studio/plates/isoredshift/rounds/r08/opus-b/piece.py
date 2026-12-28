"""ISOREDSHIFT r08 / opus-b: "The shaft". The isoredshift lines of a disk seen exactly edge-on, each at its own height:
ground level = no shift, blue lines climb the hill of the approaching side, red lines go down, and round the hole they
go down for ever. The eye hangs over the shaft, where no part of the ground hides another, so EVERY line is drawn whole:
it closes, or leaves by the frame. See surface.py for the physics."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from forms import *
from surface import Surface, Eye

HS = 7.5                                             # height of one unit of ln(1+z), M
AT, HEIGHT, AZIM, PITCH = (2.6, -0.9), 26.0, 122.0, 64.0     # the eye: inside the shaft's rim, seen from above
FOCAL = 290.0; PX, PY = 0.56, 0.36                    # mm; where the bottom of the shaft falls on the sheet
GAP, CREST_GAP, RING_GAP = 0.47, 0.265, 0.56                             # mm between neighbours at their narrowest place
BLIND = np.log(700 / 400)                              # past this shift even violet light arrives as infrared
LAST = 1.6                                             # mm, radius of the last ring


class Page:
    def __init__(self):
        self.f = Surface(HS); self.e = Eye(self.f, AT, HEIGHT, AZIM, PITCH)
        nadir = np.array([0.0, -np.cos(np.radians(PITCH)) / np.sin(np.radians(PITCH))])          # image of straight down
        self.win = np.r_[nadir * FOCAL - [PX * 267, PY * 180], nadir * FOCAL + [(1 - PX) * 267, (1 - PY) * 180]]
        self.cache = {}

    def curves(self, s):
        s = float(s)
        if s not in self.cache: self.cache[s] = [self.start(self.e.project(densify(q, 0.03), -HS * s) * FOCAL) for q in self.f.level(s)]
        return self.cache[s]

    def start(self, p):
        """A closed line that leaves the page starts outside it, so the pen never lifts inside the frame."""
        out = np.flatnonzero(~((p > self.win[:2]) & (p < self.win[2:])).all(1))
        if len(out) and np.allclose(p[0], p[-1]): p = np.vstack([p[out[0]:-1], p[:out[0] + 1]])
        return p

    def onpage(self, s):
        q = [p[((p > self.win[:2]) & (p < self.win[2:])).all(1)] for p in self.curves(s)]; q = [p for p in q if len(p)]
        return np.vstack(q) if q else np.empty((0, 2))

    def gap(self, s, t):
        a, b = self.onpage(s), self.onpage(t)
        if not len(a) or not len(b): return np.inf
        return cKDTree(np.vstack([densify(c, 0.1) for c in self.curves(t) if np.isfinite(c).all()])).query(a)[0].min()

    def step(self, s, sign, gap, lo=0.002, hi=0.1):
        """Smallest step in |s| that leaves `gap` mm between the two lines everywhere on the page."""
        while self.gap(sign * s, sign * (s + hi)) < gap: hi *= 1.6
        for _ in range(9):
            m = (lo + hi) / 2
            if self.gap(sign * s, sign * (s + m)) < gap: lo = m
            else: hi = m
        return hi


def build():
    P = Page(); f = P.f
    x, y = np.meshgrid(np.linspace(-40, 40, 900), np.linspace(-40, 40, 901)); s = f.s(x, y); ok = np.isfinite(s)
    xy = np.column_stack([x[ok], y[ok]]); p = P.e.project(xy, -HS * s[ok]) * FOCAL
    on = ((p > P.win[:2]) & (p < P.win[2:])).all(1); g = P.e.facing(x[ok], y[ok])[on]
    top = -s[ok].min(); print("least facing", g.min(), "highest blue", top, "far corner b", np.hypot(*xy[on].T).max())
    levels, t = [0.0], 0.0
    while t < 60:
        rings = t > BLIND
        d = P.step(t, 1, RING_GAP if rings else GAP)
        if t < top: d = max(d, P.step(t, -1, CREST_GAP if t > 0.2 else GAP)) if t + d < top else d        # one law for both pens
        t += d
        q = P.curves(t)
        if rings and np.ptp(q[0][:, 0]) / 2 < LAST: break
        levels.append(t)
    print(len(levels), np.round(levels, 3))
    return P, levels, top


def piece():
    P, levels, top = build(); black = [q for q in P.curves(0)]; red, blue = [], []
    for s in levels[1:]:
        (red if s <= BLIND else black).extend(P.curves(s))
        if s < top: blue.extend(P.curves(-s))
    return {"layers": [("blueshift", BLUE, blue), ("redshift", RED, red),
                       ("no shift, and light shifted out of sight", BLACK, black)], "bounds": tuple(P.win)}
