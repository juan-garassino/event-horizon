"""ISOREDSHIFT r11 / opus-b: "Close in", finished again. The eye hovers at R0 = 12 M over the disk, looking down through a banked flat pane.
Outside the hole: the lines of equal shift of gas that runs without end and down to the horizon (near.py). The rim, where the shift
grows without limit, is the last line of the red family, in the red pen: the hole has no black outline.
Inside the rim no light comes out, so no shift is drawn. What is there is the horizon itself, front and back at once: each black line
joins the places of the horizon at one distance, walked along its surface, from the point nearest the eye (horizon.py)."""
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

R0, INCL, FOCAL, ROLL = 12.0, 49.0, 200.0, 16.0           # eye: radius (M), angle from the disk axis; pane (mm); banked view (deg)
CX, CY = 0.665, 0.4839                                   # where the hole's direction falls on the sheet, (see frame)
GAP, RIMGAP, BLUEGAP = 0.69, 0.60, 0.50                   # mm between neighbours at their closest: at the balance line, at the rim, deep in the blue
FINE = 0.08                                               # steps may shrink again toward the bluest point, but not below this share of the first
WALK, NEAREST = 144, 0.47                                 # black lines: one every 1/144 of the way from the front of the horizon to its back;
                                                          # round the far side, where bent light packs them closer than NEAREST mm, one every NEAREST mm
TOUCH = 0.15                                              # mm: a black line stops half a pen width short of the red rim's axis, so the two inks touch
CELL, M = 0.2, 7.0                                        # mm: sampling of the exact field; field computed this far beyond the frame


def shut(p): return np.allclose(p[0], p[-1], atol=1e-6)


def framed(q, w):
    """The parts of a line inside the frame, each ended exactly ON it. A closed line that leaves the page starts outside it."""
    lo, hi = np.array(w[:2]) + 1e-7, np.array(w[2:]) - 1e-7; on = ((q > lo) & (q < hi)).all(1)
    if shut(q) and not on.all() and on.any(): n = np.flatnonzero(~on)[0]; q = np.vstack([q[n:-1], q[:n + 1]]); on = ((q > lo) & (q < hi)).all(1)
    def edge(a, b):                                       # a outside, b inside: where the line crosses the frame
        d = np.where(np.abs(b - a) < 1e-15, 1e-15, b - a); t = np.where(a < lo, (lo - a) / d, np.where(a > hi, (hi - a) / d, 0)); return np.clip(a + t.max() * (b - a), lo, hi)
    return [np.vstack(([edge(q[i - 1], q[i])[None]] if i else []) + [q[i:j]] + ([edge(q[j], q[j - 1])[None]] if j < len(q) else [])) for i, j in runs(on)]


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
        self.edge = cKDTree(densify(self.rim, 0.05))

    def level(self, s): return [q for q in self.cg.lines(np.exp(-s)) if len(q) > 3]

    def ladder(self, sign, top):
        """The level law: the next line lies as near as the pen allows at the tightest place along it, d ln(1+z) = gap x steepest slope
        found at that level. Both families leave the balance line at one pitch, GAP, and close up away from it: red to RIMGAP at the hole,
        blue to BLUEGAP round the bluest point."""
        t = sign * self.s; ok = (self.u < 0.492) & (t > 0) & (t < top); t, k = t[ok], self.slope[ok]
        e = np.linspace(0, top, int(top / 0.025) + 1 if sign > 0 else 41); mid = (e[1:] + e[:-1]) / 2
        need = np.array([np.quantile(k[(t >= a) & (t < b)], 0.9995) if ((t >= a) & (t < b)).sum() > 20 else 0 for a, b in zip(e[:-1], e[1:])])
        need = np.maximum.accumulate(need) if sign > 0 else np.maximum(need, FINE * need[0]); n = 4 if sign > 0 else 2
        need = np.convolve(np.pad(need, n, mode="edge"), np.ones(2 * n + 1) / (2 * n + 1), "valid")
        end, reach = (RIMGAP, 1.2) if sign > 0 else (BLUEGAP, 0.05)
        step = lambda a: (self.fit if sign > 0 else 1) * (GAP + (end - GAP) * np.clip(a / reach, 0, 1)) * np.interp(a, mid, need)
        out, a = [], 0.0
        while True:
            a += step(a + step(a) / 2)
            if a >= top: return np.array(out)
            out.append(a)

    def contours(self):
        red, blue = [], []; self.fit = 1.0
        gap = lambda s: min(self.edge.query(q)[0].min() for q in self.level(s))                  # room between a level and the rim
        full = self.ladder(1, 9.0); n = int(np.argmax([s > 1 and gap(s) < RIMGAP for s in full])); lo, hi = 0.9, 1.1
        for _ in range(12):                                                                      # stretch the law a little, so that the last line
            self.fit = (lo + hi) / 2; s = self.ladder(1, 9.0)[n - 1]                              # lies exactly one pitch from the rim: no white ring
            if gap(s) > RIMGAP: lo = self.fit
            else: hi = self.fit
        for s in self.ladder(1, 9.0)[:n]: red.append((s, self.level(s)))
        for s in self.ladder(-1, -self.s.min()): blue.append((-s, self.level(-s)))
        blue = [(s, q) for s, q in blue if sum(length([p]) for p in q) > 22]                 # the last crumb of a loop is left out whole
        print("red", len(red), "last", round(red[-1][0], 3), "blue", len(blue), "bluest", round(self.s.min(), 3), "fit", round(self.fit, 3), "steps",
              np.round(np.diff([0] + [s for s, _ in red])[[0, 10, 20, 30, -1]], 4), np.round(-np.diff([0] + [s for s, _ in blue])[::6], 4), flush=True)
        return red, blue

    def frame(self, lines):
        """The frame was chosen by a search over the finished field (drafts/explore/win2.py): the most whole blue loops, no scrap in a
        corner, no loop grazing the edge. Reports what it leaves."""
        w = self.win; on = [framed(densify(q, 0.5), w) for q in lines]; whole = [q for q, o in zip(lines, on) if len(o) == 1 and shut(o[0])]
        print("shortest line piece on the sheet", round(min(length([p]) for o in on for p in o), 1), "mm;", len(whole), "whole loops, nearest the frame",
              round(min(min((q - w[:2]).min(), (w[2:] - q).min()) for q in whole), 2), "mm", flush=True)
        return w

    def horizon(self):
        """The horizon from its front to its back. Each line joins the places at one distance from the front point, walked along the surface,
        at equal steps of that distance. Round the far side, where equal steps would fall closer than the pen allows, the next line lies
        NEAREST mm on at the tightest place along it. Traced across the rim, then ended on it."""
        chi = Landing(self.e).chi(self.X, self.Y, FOCAL); cg = contour_generator(self.x, self.y, np.ma.masked_invalid(chi)); X, Y = np.meshgrid(self.x, self.y)
        gy, gx = np.gradient(chi, CELL); k = np.hypot(gx, gy); ok = (self.u > 0.5) & np.isfinite(k)
        ok[ok] = self.edge.query(np.column_stack([X[ok], Y[ok]]))[0] > 0.4; c, k = chi[ok], k[ok]; e = np.arange(0, 181, 3.0); mid = (e[1:] + e[:-1]) / 2
        need = np.array([np.quantile(k[(c >= a) & (c < b)], 0.98) if ((c >= a) & (c < b)).any() else np.nan for a, b in zip(e[:-1], e[1:])])
        step = lambda a: max(180 / WALK, NEAREST * np.interp(a, mid[np.isfinite(need)], need[np.isfinite(need)]))
        at = RegularGridInterpolator((self.y, self.x), self.u); out, self.walk, a = [], [], step(0) / 2
        while a < 180:
            for q in cg.lines(a):
                q = densify(q, 0.05); d = self.edge.query(q)[0]; ok = (at(q[:, ::-1]) >= 0.5) & (d >= TOUCH)
                for i, j in runs(ok):
                    if (j - i) * 0.05 > (3 if a < 90 else 9): out.append(q[i:j]); self.walk.append(a)      # a crumb at either tip is left out whole
            a += step(a + step(a) / 2)
        c, s = np.cos(np.radians(ROLL)), np.sin(np.radians(ROLL)); out = [p if (p[0] - p[-1]) @ [c, s] > 0 else p[::-1] for p in out]
        w = np.radians(self.walk) * 2
        print("horizon lines", len(out), "ink", round(length(out) / 1000, 1), "m; walked from the front, M:", np.round(w[::15], 3), "steps", np.round(np.diff(w)[::15], 4),
              "even up to", round(max(w[1:][np.diff(w) < 2 * np.pi / WALK * 1.001]), 2), "of", round(2 * np.pi, 2), flush=True)
        return [p[::-1] if k % 2 else p for k, p in enumerate(out)]                              # out and back: hardly any travel


def spread(lines):
    """Each closed line starts at its own place (golden angle round the loop), so the pen-down dots of a family never line up."""
    out = []
    for k, q in enumerate(lines):
        if shut(q): n = int(len(q) * (0.31 + k * 0.618034) % len(q)); q = np.vstack([q[n:-1], q[:n + 1]])
        out.append(q)
    return out


def piece():
    S = Sheet(); red, blue = S.contours(); zero = S.level(0.0); red = [q for _, a in red for q in a]; blue = [q for _, a in blue for q in a]
    w = S.frame(red + blue + zero); cut = lambda qs: [p for q in spread(qs) for p in framed(q, w)]
    return {"layers": [("blueshift", BLUE, cut(blue)), ("redshift, up to the rim where it has no limit", RED, cut(red + [S.rim])),
                       ("neither: the balance line, and the horizon", BLACK, cut(zero) + S.horizon())], "bounds": tuple(w)}
