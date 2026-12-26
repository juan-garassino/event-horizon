"""ISOREDSHIFT r09 / opus-b: "Close in". The eye is no longer far away: it hovers at R0, over the disk, looking down through
a banked flat pane. Its own clock runs slow, so every shift is measured against that clock.
The disk runs on without end and down to the horizon, so each sight line gives ONE value: no seam, no hidden part, and
every line closes or leaves by the frame. See near.py for the physics."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from forms import *
from contourpy import contour_generator
from near import Eye

R0, INCL, FOCAL, ROLL = 12.0, 44.0, 185.0, 23.0           # eye: radius (M), angle from the disk axis; pane (mm); banked view (deg)
CX, CY = 0.62, 0.42                                       # where the hole's direction falls on the sheet
GAP, HGAP = 0.488, 0.505                                     # mm between neighbours at their closest; same for the horizon's latitudes
CELL = 0.2                                                # mm, sampling of the exact field
WIN = (-CX * 267, -CY * 180, (1 - CX) * 267, (1 - CY) * 180)


def whole(p):
    """A closed line that leaves the page starts outside it: no pen lift inside the frame."""
    out = np.flatnonzero((p[:, 0] < WIN[0]) | (p[:, 0] > WIN[2]) | (p[:, 1] < WIN[1]) | (p[:, 1] > WIN[3]))
    if len(out) and np.allclose(p[0], p[-1]): p = np.vstack([p[out[0]:-1], p[:out[0] + 1]])
    return p


class Sheet:
    def __init__(self):
        self.e = Eye(R0, INCL); m = 3.0
        self.x = np.arange(WIN[0] - m, WIN[2] + m, CELL); self.y = np.arange(WIN[1] - m, WIN[3] + m, CELL)
        X, Y = np.meshgrid(self.x, self.y); t = np.radians(ROLL)
        self.X, self.Y = np.cos(t) * X + np.sin(t) * Y, -np.sin(t) * X + np.cos(t) * Y        # pane axes, unbanked
        self.u, self.s = self.e.field(self.X, self.Y, FOCAL)
        assert self.u.min() > 0, "a sight line misses the disk: sky on the sheet"
        self.g = np.exp(-self.s)                                                     # energy received / emitted: 0 at the horizon
        gy, gx = np.gradient(self.g, CELL); self.slope = np.hypot(gx, gy) / np.maximum(self.g, 1e-9)       # |grad ln(1+z)|
        self.cg = contour_generator(self.x, self.y, self.g)

    def level(self, s): return [whole(q) for q in self.cg.lines(np.exp(-s)) if len(q) > 3]

    def ladder(self):
        """One level law for both pens: ds/dk = GAP x (steepest slope anywhere on the sheet at |shift| up to s)."""
        inside = (self.u < 0.492) & (np.abs(self.X) < 400); s, k = np.abs(self.s[inside]), self.slope[inside]
        edges = np.linspace(0, 4, 161); need = np.array([np.quantile(k[(s >= a) & (s < b)], 0.9995) if ((s >= a) & (s < b)).sum() > 20 else 0
                                                         for a, b in zip(edges[:-1], edges[1:])])
        need = np.maximum.accumulate(need); mid = (edges[:-1] + edges[1:]) / 2
        need = np.convolve(np.pad(need, 4, mode="edge"), np.ones(9) / 9, "valid")
        t, out = 0.0, []
        while t < 4:
            d = GAP * np.interp(t, mid, need); d = GAP * np.interp(t + d / 2, mid, need); t += d; out.append(t)
        return np.array(out)

    def horizon(self):
        """Latitudes of the horizon sphere, at the spot where each swallowed sight line lands. Latitude 0 is the rim itself."""
        e = self.e; hit = e.U.max(1) >= 0.5; j = np.argmax(e.U[hit] >= 0.5, axis=1); i = np.arange(hit.sum()); U = e.U[hit]
        ph = e.phi[j - 1] + (0.5 - U[i, j - 1]) / (U[i, j] - U[i, j - 1]) * e.phi[1]
        R = np.hypot(self.X, self.Y); f = np.interp(np.arctan(R / FOCAL), e.psi[hit], ph, right=np.nan)
        lat = np.cos(f) * np.cos(e.i) + np.sin(f) * np.sin(e.i) * self.Y / np.maximum(R, 1e-9)
        lat = np.degrees(np.arcsin(np.clip(lat, -1, 1))); gy, gx = np.gradient(lat, CELL); k = np.hypot(gx, gy)
        cg = contour_generator(self.x, self.y, np.ma.masked_invalid(lat)); ok = np.isfinite(k); la, k = lat[ok], k[ok]
        need = [k[np.abs(la - a) < 1].max() for a in range(1, 88)]; need = np.maximum.accumulate(need[::-1])[::-1]
        out, a = [], 0.0
        while True:                                       # same rule as the shift levels: next line as near as HGAP allows
            a += HGAP * np.interp(a, np.arange(1, 88), need)
            qs = [q for q in cg.lines(a) if len(q) > 3] if a < 90 else []
            if not qs or np.ptp(qs[0][:, 0]) < 1.6: return out
            out += qs


def piece():
    S = Sheet(); L = S.ladder(); rim = contour_generator(S.x, S.y, S.u).lines(0.5)
    tree = cKDTree(np.vstack(rim)); red, blue = [], []
    for s in L:
        qs = S.level(s)
        if qs and min(tree.query(q)[0].min() for q in qs) < GAP: break
        red += qs
    for s in L:
        qs = S.level(-s)
        on = sum(np.hypot(*np.diff(q, axis=0).T)[((q[1:] > WIN[:2]) & (q[1:] < WIN[2:])).all(1)].sum() for q in qs)
        if on > 40: blue += qs                            # the bluest level shows only a 30 mm scrap: left out whole
    print("levels", len(L), np.round(L[:60:4], 4), "last red", round(s, 2), "bluest", S.s.min().round(3), "u", S.u.min(), flush=True)
    return {"layers": [("blueshift", BLUE, blue), ("redshift", RED, red),
                       ("no shift, and the horizon", BLACK, S.level(0.0) + rim + S.horizon())], "bounds": WIN}
