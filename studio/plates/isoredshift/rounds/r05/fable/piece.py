"""Isoredshift in two pens, r05 / fable: the river of no shift (60 degrees, disk 6M-160M).

One field (1+z, Luminet eq. 19), two signs, seen 60 degrees from the disk's axis: the brief's third view,
with the 80-degree topology (blue reaches the inner edge) but half the foreshortening, so the feet of the
lines land on the inner edge at readable angles instead of grazing it.

The level law is the brief's sinh ladder in s = ln(1+z), the same for both pens, with a declared DEAD BAND:
levels k = 1..K0-1 are not drawn (the brief lets a plate drop "any shift below the first level of the law").
The black no-shift line therefore runs alone down a river of bare paper between the blue field and the red
field; the river is the set |ln(1+z)| < s_K0, and it is visibly not centred on the hole.

Cuts: page frame, the inner edge r = 6, and one declared occlusion (the ghost of the inner edge ends where
the direct disk covers it). No masks, no smoothing, no pen lifting."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))    # studio/plates/isoredshift/data
from lens import *
from physics import ExactLens, shift_field, iso_lines

INCL = 60
win = lambda cx, cy, w: (-cx * w, -cy * w * 180 / 267, (1 - cx) * w, (1 - cy) * w * 180 / 267)
WIN = win(0.31, 0.40, 50.0)            # hole 31 % from the left, 40 % from the bottom; 5.34 mm per M
D, H_ = 0.008, 0.14                    # sinh ladder: s_k = D sinh(k H_) / H_, same for both pens
K0 = 4                                 # dead band: the first drawn level is k = K0 (|s| >= 0.0337, 3.4 % shift)
MINLOOP = 30.0                         # mm; a level whose whole line is shorter is dropped whole (either pen)
ANG = np.linspace(0, 2 * np.pi, 2881) + np.pi / 2


def ladder(zmin, zmax):
    k = np.arange(K0, 80); s = D * np.sinh(k * H_) / H_
    return np.exp(-s[s < -np.log(zmin)]), np.exp(s[s < np.log(zmax)])


def ghost_edge(L):
    """Ghost (second-order) image of the inner edge r = 6, kept only where the direct disk does not hide it."""
    a = ANG[:-1]; g = L.image(1, a, np.full_like(a, L.r[0] + 1e-6)); ok = np.isfinite(g).all(1)
    vis = ok.copy(); vis[ok] = ~L.covered(g[ok])
    k = int(np.argmin(vis)); g, vis = np.roll(g, -k, axis=0), np.roll(vis, -k)   # start on a hidden point: one whole arc
    return [q for q in split(g, vis) if len(q) > 8]


def piece():
    L = ExactLens(INCL, wide=True)
    corners = np.array([[WIN[0], WIN[1]], [WIN[0], WIN[3]], [WIN[2], WIN[1]], [WIN[2], WIN[3]]])
    assert L.covered(corners).all(), "the r = 160 rim must lie outside the frame"
    field = shift_field(L)
    blue_lv, red_lv = ladder(field[2].min(), field[2].max())
    lines = iso_lines(L, list(blue_lv) + [1.0] + list(red_lv), field=field)
    mm = 267.0 / (WIN[2] - WIN[0])
    whole = lambda lv: length(lines[float(lv)]) * mm >= MINLOOP
    blue = [q for lv in blue_lv if whole(lv) for q in lines[float(lv)]]
    red = [q for lv in red_lv if whole(lv) for q in lines[float(lv)]]
    zero = lines[1.0]
    inner = [L.image(0, ANG, np.full_like(ANG, L.r[0] + 1e-6))]
    return {"layers": [("inner edge + no shift + ghost edge (plot with the broad black nib)", BLACK, inner + zero + ghost_edge(L)),
                       ("approaching, blueshift", BLUE, blue),
                       ("receding and gravity, redshift", RED, red)], "bounds": WIN}
