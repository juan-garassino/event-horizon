"""Isoredshift in two pens, r06 / fable: the tilt at 75 degrees, whole ladder, both sides on the page.

One field (1+z, Luminet eq. 19), two signs, on a thin disk 6M-160M seen TILT degrees from its axis. The
lens map at this tilt is read from the exact 80-degree lens by spherical symmetry: the impact parameter
depends only on r and on the angle gamma at the hole between the observer and the disk point, so
b_tilt(alpha, r) = b_80(alpha', r) with gamma_80(alpha') = gamma_tilt(alpha). No new table, no fit.

Level law: the brief's sinh ladder in s = ln(1+z), s_k = +-D sinh(k HH) / HH, k = 1, 2, ..., every rung
drawn, the same for both pens, k = 0 the black no-shift line. Steps are equal (D) through zero.

Cuts: the page frame; the inner edge r = 6, touched; and one declared occlusion, the ghost of the inner
edge, which ends where the direct disk covers it. No mask, no smoothing, no pen lifting."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))    # studio/plates/isoredshift/data
from lens import *
from physics import ExactLens, shift_field, iso_lines, gamma_of

TILT = 75.0                    # degrees from the disk axis
BASE = 80                      # the table the lens map is read from
HOLE = (0.43, 0.41)            # hole centre on the drawing area: fractions from the left and from the bottom
WIDTH = 84.0                   # world width of the drawing area in M: 3.18 mm per M
D, HH = 0.011, 0.27            # ladder: ln(1+z) = +-D sinh(k HH) / HH
MINLOOP = 20.0                 # mm; a level whose whole line is shorter is dropped whole (brief)


class TiltLens(ExactLens):
    """ExactLens at any tilt up to BASE degrees, by spherical symmetry (see the module docstring)."""
    def __init__(self, tilt, base=BASE):
        self._t = None; super().__init__(base, wide=True)
        self._base = np.radians(base); self._t = np.radians(tilt); self.incl = self._t
        ang = np.linspace(0, 2 * np.pi, 1441)
        self.inner = MPath(self.image(0, ang, np.full_like(ang, self.r[0] + 1e-6)))
        self.outer = MPath(self.image(0, ang, np.full_like(ang, self.r[-1] - 1e-6)))

    def b(self, n, alpha, r):
        if self._t is None: return super().b(n, alpha, r)
        cg = np.cos(gamma_of(np.asarray(alpha, float), self._t))          # |cg| <= sin(tilt) < sin(base)
        return super().b(n, np.arccos(np.clip(cg / np.sqrt(1 - cg ** 2) / np.tan(self._base), -1, 1)), r)


def ladder(zmin, zmax):
    s = D * np.sinh(np.arange(1, 80) * HH) / HH
    return np.exp(-s[s < -np.log(zmin)]), np.exp(s[s < np.log(zmax)])


def window():
    h = WIDTH * 180 / 267
    return (-HOLE[0] * WIDTH, -HOLE[1] * h, (1 - HOLE[0]) * WIDTH, (1 - HOLE[1]) * h)


def ghost_edge(L):
    """Ghost image of the inner edge r = 6, one whole arc, ending where the direct disk hides it."""
    a = np.linspace(0, 2 * np.pi, 5761)[:-1] + np.pi / 2
    g = L.image(1, a, np.full_like(a, L.r[0] + 1e-6)); ok = np.isfinite(g).all(1)
    vis = ok.copy(); vis[ok] = ~L.covered(g[ok])
    if vis.all(): return [np.vstack([g, g[:1]])]
    k = int(np.argmin(vis)); g, vis = np.roll(g, -k, axis=0), np.roll(vis, -k)
    return [q for q in split(g, vis) if len(q) > 8]


def build():
    L = TiltLens(TILT); win = window()
    corners = np.array([[x, y] for x in win[::2] for y in win[1::2]])
    assert L.covered(corners).all(), "the r = 160 rim must lie outside the frame"
    field = shift_field(L)
    blue_lv, red_lv = ladder(field[2].min(), field[2].max())
    lines = iso_lines(L, list(blue_lv) + [1.0] + list(red_lv), field=field)
    mm = 267.0 / WIDTH
    fam = lambda lv: [q for z in lv if length(lines[float(z)]) * mm >= MINLOOP for q in lines[float(z)]]
    ang = np.linspace(0, 2 * np.pi, 2881) + np.pi / 2
    inner = [L.image(0, ang, np.full_like(ang, L.r[0] + 1e-6))]
    return L, win, inner, lines[1.0], ghost_edge(L), fam(blue_lv), fam(red_lv), blue_lv, red_lv


def piece():
    L, win, inner, zero, ghost, blue, red, _, _ = build()
    return {"layers": [("inner edge, no-shift line, ghost of the inner edge", BLACK, inner + zero + ghost),
                       ("approaching: blueshift", BLUE, blue),
                       ("receding and gravity: redshift", RED, red)], "bounds": win}
