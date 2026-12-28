"""ISOREDSHIFT r10 / opus-b: "Close in", finished. The eye hovers at R0, over the disk, looking down through a banked flat pane.
Outside the hole: the lines of equal shift of gas that runs without end and down to the horizon (near.py). One value per sight
line, so no seam; every line closes round the hole or the bluest point, or leaves by the frame.
Inside the rim no light comes out, so no shift is drawn. What is there is the horizon itself, front and back at once: the black
lines cut it into strips of equal area, each at the place where the swallowed sight lines land (horizon.py)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from forms import *
from contourpy import contour_generator
from scipy.interpolate import RegularGridInterpolator
from near import Eye
from horizon import Landing

R0, INCL, FOCAL, ROLL = 12.0, 50.0, 185.0, 18.0           # eye: radius (M), angle from the disk axis; pane (mm); banked view (deg)
CX, CY = 0.64, 0.47                                      # where the hole's direction falls on the sheet, before the frame is nudged
GAP, RIMGAP = 0.49, 0.63                                  # mm between neighbours at their closest: at small shift, and near the rim
FINE = 0.20                                               # steps may shrink again toward the bluest point, but not below this share of the first
LINES, FRONT, BACK = 112, 0.5, 0.9                        # black lines, one per strip of EQUAL AREA of the horizon; share of a strip left bare at the front and back tips
STRIP = 2 / (LINES - 1 + FRONT + BACK)                    # thickness of a strip along the front-back axis, in units of the horizon's radius
CELL, M = 0.2, 7.0                                        # mm: sampling of the exact field; field computed this far beyond the frame


def pieces(p, w):
    """Lengths (mm) of the pieces of p, sampled every 0.5 mm, that show inside the window w."""
    ok = ((p > w[:2]) & (p < w[2:])).all(1); r = runs(ok)
    if len(r) > 1 and ok[0] and ok[-1] and np.allclose(p[0], p[-1], atol=0.05): r = [(r[-1][0], r[-1][1] + r[0][1])] + r[1:-1]
    return [(b - a) * 0.5 for a, b in r]


class Sheet:
    def __init__(self):
        self.e = Eye(R0, INCL); self.win = np.array([-CX * 267, -CY * 180, (1 - CX) * 267, (1 - CY) * 180])
        self.x = np.arange(self.win[0] - M, self.win[2] + M, CELL); self.y = np.arange(self.win[1] - M, self.win[3] + M, CELL)
        X, Y = np.meshgrid(self.x, self.y); t = np.radians(ROLL)
        self.X, self.Y = np.cos(t) * X + np.sin(t) * Y, -np.sin(t) * X + np.cos(t) * Y        # pane axes, unbanked
        self.u, self.s = self.e.field(self.X, self.Y, FOCAL)
        assert self.u.min() > 0, "a sight line misses the disk: sky on the sheet"
        self.g = np.exp(-self.s)                                                     # energy received / emitted: 0 at the horizon
        gy, gx = np.gradient(self.g, CELL); self.slope = np.hypot(gx, gy) / np.maximum(self.g, 1e-9)       # |grad ln(1+z)|
        self.cg = contour_generator(self.x, self.y, self.g); self.rim = contour_generator(self.x, self.y, self.u).lines(0.5)[0]

    def level(self, s): return [q for q in self.cg.lines(np.exp(-s)) if len(q) > 3]

    def ladder(self, sign, top):
        """The one level law, for both pens: the next line lies as near as the pen allows at the tightest place along it,
        d ln(1+z) = gap x steepest slope found at that level. Toward the rim the steps only grow and the gap opens to RIMGAP."""
        t = sign * self.s; ok = (self.u < 0.492) & (t > 0) & (t < top); t, k = t[ok], self.slope[ok]
        e = np.linspace(0, top, int(top / 0.025) + 1 if sign > 0 else 41); mid = (e[1:] + e[:-1]) / 2
        need = np.array([np.quantile(k[(t >= a) & (t < b)], 0.9995) if ((t >= a) & (t < b)).sum() > 20 else 0 for a, b in zip(e[:-1], e[1:])])
        need = np.maximum.accumulate(need) if sign > 0 else np.maximum(need, FINE * need[0]); n = 4 if sign > 0 else 2
        need = np.convolve(np.pad(need, n, mode="edge"), np.ones(2 * n + 1) / (2 * n + 1), "valid")
        step = lambda a: self.fit * (GAP + (RIMGAP - GAP) * np.clip((a - 0.25) / 0.9, 0, 1)) * np.interp(a, mid, need)
        out, a = [], 0.0
        while True:
            a += step(a + step(a) / 2)
            if a >= top: return np.array(out)
            out.append(a)

    def contours(self):
        tree = cKDTree(densify(self.rim, 0.1)); red, blue = [], []; self.fit = 1.0
        gap = lambda s: min(tree.query(q)[0].min() for q in self.level(s))                       # room between a level and the rim
        full = self.ladder(1, 9.0); n = int(np.argmax([s > 1 and gap(s) < RIMGAP for s in full])); lo, hi = 0.9, 1.1
        for _ in range(12):                                                                      # stretch the law a little, so that the last line
            self.fit = (lo + hi) / 2; s = self.ladder(1, 9.0)[n - 1]                              # lies exactly one pitch from the rim: no white ring
            if gap(s) > RIMGAP: lo = self.fit
            else: hi = self.fit
        for s in self.ladder(1, 9.0)[:n]: red.append((s, self.level(s)))
        for s in self.ladder(-1, -self.s.min()): blue.append((-s, self.level(-s)))
        blue = [(s, q) for s, q in blue if sum(length([p]) for p in q) > 30]                 # the last crumb of a loop is left out whole
        print("red", len(red), "last", round(red[-1][0], 3), "blue", len(blue), "bluest", round(self.s.min(), 3), "fit", round(self.fit, 3), "steps",
              np.round(np.diff([0] + [s for s, _ in red])[[0, 10, 20, 30, -1]], 4), np.round(-np.diff([0] + [s for s, _ in blue])[::6], 4), flush=True)
        return red, blue

    def frame(self, lines, reach=6.5):
        """Nudge the frame over the finished field, so that no line shows only as a scrap in a corner and none runs along the frame."""
        ps = [densify(q, 0.5) for q in lines]; tips = [[], []]; best = None                    # tips: where a line turns back in x, in y
        for p in ps:
            for a in (0, 1):
                d = np.diff(np.r_[p[-2:-1], p, p[1:2]] if np.allclose(p[0], p[-1]) else p, axis=0)[:, a]; k = np.flatnonzero(d[1:] * d[:-1] < 0)
                tips[a].append(p[np.minimum(k + (0 if np.allclose(p[0], p[-1]) else 1), len(p) - 1)])
        tips = [np.vstack(a) for a in tips]
        for dx in np.arange(-reach, reach + .1, 0.5):
            for dy in np.arange(-reach, reach + .1, 0.5):
                w = self.win + [dx, dy, dx, dy]; graze = 9.0
                for a in (0, 1):
                    q = tips[a]; o = 1 - a; on = (q[:, o] > w[o]) & (q[:, o] < w[o + 2])
                    if on.any(): graze = min(graze, np.abs(q[on, a][:, None] - w[[a, a + 2]]).min())
                if graze < 0.8: continue
                short = min(min(pieces(p, w), default=999) for p in ps); score = min(short, 30) + 4 * min(graze, 2) - 0.2 * np.hypot(dx, dy)
                if best is None or score > best[0]: best = (score, short, graze, w)
        print("frame moved by", best[3] - self.win, "shortest line piece on the sheet", best[1], "mm; lines turn at least", round(best[2], 2), "mm from the frame", flush=True)
        return best[3]

    def horizon(self):
        """The horizon from its front to its back, cut by parallel planes at equal distances. On a sphere such strips have equal area
        (Archimedes); so from one black line to the next there is always the same share of the horizon. Traced across the rim, cut on it."""
        chi = Landing(self.e).chi(self.X, self.Y, FOCAL); cg = contour_generator(self.x, self.y, np.ma.masked_invalid(chi))
        at = RegularGridInterpolator((self.y, self.x), self.u); out = []
        for a in np.degrees(np.arccos(1 - STRIP * (np.arange(LINES) + FRONT))):
            for q in cg.lines(a):
                q = densify(q, 0.1); u = at(q[:, ::-1])
                for i, j in runs(u >= 0.5):
                    p = q[i:j]
                    if i: w = (0.5 - u[i]) / (u[i - 1] - u[i]); p = np.vstack([q[i] + w * (q[i - 1] - q[i]), p])
                    if j < len(q): w = (0.5 - u[j - 1]) / (u[j] - u[j - 1]); p = np.vstack([p, q[j - 1] + w * (q[j] - q[j - 1])])
                    if length([p]) > 7: out.append(p)
        out = [p if (p[0] - p[-1]) @ [np.cos(np.radians(ROLL)), np.sin(np.radians(ROLL))] > 0 else p[::-1] for p in out]
        print("horizon lines", len(out), "ink", round(length(out) / 1000, 1), "m", flush=True)
        return [p[::-1] if k % 2 else p for k, p in enumerate(out)]                              # out and back: hardly any travel


def whole(p, w):
    """A closed line that leaves the page starts outside it: no pen lift inside the frame."""
    out = np.flatnonzero((p[:, 0] < w[0]) | (p[:, 0] > w[2]) | (p[:, 1] < w[1]) | (p[:, 1] > w[3]))
    return np.vstack([p[out[0]:-1], p[:out[0] + 1]]) if len(out) and np.allclose(p[0], p[-1]) else p


def piece():
    S = Sheet(); red, blue = S.contours(); zero = S.level(0.0); red = [q for _, a in red for q in a]; blue = [q for _, a in blue for q in a]
    w = S.frame(red + blue + zero); cut = lambda qs: [whole(q, w) for q in qs]
    return {"layers": [("blueshift", BLUE, cut(blue)), ("redshift", RED, cut(red)),
                       ("no shift to read: the balance line, and beyond the horizon", BLACK, cut(zero) + [S.rim] + S.horizon())], "bounds": tuple(w)}
