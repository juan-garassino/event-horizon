"""Isoredshift, r07 / opus-a: the whole field, both images on one skin.

An optically thin disk is crossed twice by most lines of sight: once in front (direct image) and once
behind the hole (ghost image, n = 1). One rule decides what is drawn at every point of the sheet: the
crossing NEARER THE HOLE (deeper gas; a drawing rule, not a flux calculation). Where the two crossings have equal r they
have equal shift (eq. 19 depends on r and x only, and x is shared), so every contour runs through that
seam unbroken, from the direct image into the ghost and back out.

Contours are traced exactly on the (alpha, r) grid of each image and clipped at the seam by root finding.
Ends: page frame, inner edge of the disk (direct or ghost), nothing else."""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import RectBivariateSpline
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))    # studio/plates/isoredshift/data
from lens import *
from forms import *
from physics import ExactLens, shift_field, iso_lines, gamma_of

TILT = 76.0                    # degrees from the disk axis
HOLE = (0.41, 0.51)            # hole centre on the drawing area, fractions from the left and the bottom
WIDTH = 38.0                   # world width of the drawing area, M
D, HH = 0.0055, 0.13            # ladder: ln(1+z) = +-D sinh(k HH) / HH, one law for both pens
SHADOW_MM = 0.52               # spacing of the shadow's lines
SKIM_MM = 3.0                  # a level that never gets this far from a rim is dropped whole
R0 = 6.0 + 1e-6


class BothLens(ExactLens):
    """Direct and ghost lens maps at any tilt up to 80 degrees, both read by bicubic splines. By spherical
    symmetry b depends only on r and on the angle gamma at the hole between observer and disk point, so
    b_tilt(alpha, r) = b_80(alpha', r) with gamma_80(alpha') = gamma_tilt(alpha) (as in r05 and r06)."""
    def __init__(self, tilt, base=80):
        self._t = None; super().__init__(base, wide=True); self._base = self.incl
        t = np.load(TABLES / f"wide{base}_n1.npz"); al, r, tab = t["alpha"], t["r"], t["b"]; p = 8
        aa = np.r_[al[-p:] - 2 * np.pi, al, al[:p] + 2 * np.pi]
        self._ghost = RectBivariateSpline(aa, np.log(r), np.vstack([tab[-p:], tab, tab[:p]]), kx=3, ky=3, s=0)
        self.incl = self._t = np.radians(tilt)
        ang = np.linspace(0, 2 * np.pi, 1441)
        self.inner = MPath(self.image(0, ang, np.full_like(ang, R0)))
        self.outer = MPath(self.image(0, ang, np.full_like(ang, 160 - 1e-6)))

    def b(self, n, alpha, r):
        if self._t is None: return super().b(n, alpha, r)
        cg = np.cos(gamma_of(np.asarray(alpha, float), self._t))
        al = np.arccos(np.clip(cg / np.sqrt(1 - cg ** 2) / np.tan(self._base), -1, 1))
        if n == 0: return super().b(0, al, r)
        return self._ghost.ev(al, np.log(np.clip(r, 6, 160)))


def ladder(zmin, zmax):
    s = D * np.sinh(np.arange(1, 400) * HH) / HH
    return np.exp(-s[s < -np.log(zmin)]), np.exp(s[s < np.log(zmax)])


def window():
    h = WIDTH * 180 / 267
    return (-HOLE[0] * WIDTH, -HOLE[1] * h, (1 - HOLE[0]) * WIDTH, (1 - HOLE[1]) * h)


def clip(q, value):
    """Parts of polyline q where value > 0, the ends placed on the linear root."""
    out, cur = [], []
    for k in range(len(q)):
        if k and (value[k] > 0) != (value[k - 1] > 0):
            t = value[k - 1] / (value[k - 1] - value[k]); e = q[k - 1] + t * (q[k] - q[k - 1])
            cur.append(e)
            if value[k] <= 0: out.append(np.array(cur)); cur = []
        if value[k] > 0: cur.append(q[k])
    if len(cur) > 1: out.append(np.array(cur))
    if len(out) > 1 and np.hypot(*(q[0] - q[-1])) < 1e-6 and value[0] > 0:       # a closed line: rejoin its start
        out[0] = np.vstack([out.pop(), out[0][1:]])
    return [p for p in out if len(p) > 1]


def to_frame(q, win):
    for ax, lim, sg in ((0, win[0], 1), (0, win[2], -1), (1, win[1], 1), (1, win[3], -1)):
        q = [p for s in q for p in clip(s, sg * (s[:, ax] - lim))]
    return q


def join(parts, tol):
    """Chain pieces whose ends meet on the seam into single strokes."""
    parts = list(parts); again = True
    while again:
        again = False
        for i in range(len(parts)):
            for j in range(i + 1, len(parts)):
                for p in (parts[i], parts[i][::-1]):
                    for q in (parts[j], parts[j][::-1]):
                        if not again and np.hypot(*(p[-1] - q[0])) < tol:
                            parts[i] = np.vstack([p, q[1:]]); del parts[j]; again = True
                        if again: break
                    if again: break
                if again: break
            if again: break
    return parts


def contours(L, levels):
    """{level: strokes} of the field 1+z at the crossing nearer the hole."""
    direct, tr = iso_lines(L, levels, 0), None; t0 = dict(iso_lines.track)
    ghost = iso_lines(L, levels, 1); t1 = dict(iso_lines.track); out = {}
    for z in map(float, levels):
        parts = []
        for k, q in enumerate(direct[z]):
            a, r = t0[(z, k)].T; b0 = np.hypot(*q.T)
            hidden = np.minimum(L.b(1, a, r) - b0, b0 - L.b(1, a, np.full_like(a, R0)))
            parts += clip(q, -hidden)
        for k, q in enumerate(ghost[z]):
            a, r = t1[(z, k)].T
            parts += clip(q, np.hypot(*q.T) - L.b(0, a, r))
        out[z] = join(parts, 0.02)
    return out


def shadow(L, step):
    """The dark: lines of constant x (constant Doppler coordinate) over the sky where no ray meets gas in front
    of or behind the hole. Above, it is bounded by the ghost of the inner edge; below, by the near side of the
    disk passing in front. Every line touches both rims."""
    a = np.linspace(-np.pi / 2, np.pi / 2, 4001)
    low = L.image(0, a, np.full_like(a, R0)); high = L.image(1, a + np.pi, np.full_like(a, R0))
    low, high = low[np.argsort(low[:, 0])], high[np.argsort(high[:, 0])]
    xm = high[:, 0].max(); n = int(2 * xm / step); out = []
    for k, x in enumerate((np.arange(n) - (n - 1) / 2) * step):
        y0, y1 = np.interp(x, low[:, 0], low[:, 1]), np.interp(x, high[:, 0], high[:, 1])
        if y1 - y0 > 0.3: out.append(np.array([[x, y0], [x, y1]])[:: -1 if k % 2 else 1])
    return out


def build():
    L = BothLens(TILT); win = window()
    corners = np.array([[x, y] for x in win[::2] for y in win[1::2]])
    assert L.covered(corners).all(), "the r = 160 rim must lie outside the frame"
    Z = shift_field(L)[2]; blue, red = ladder(Z.min(), Z.max())
    c = contours(L, list(blue) + [1.0] + list(red))
    a = np.linspace(0, 2 * np.pi, 2881)
    rims = [L.image(n, a, np.full_like(a, R0)) for n in (0, 1)]
    rim = cKDTree(np.vstack(rims)); mm = 267 / WIDTH
    for z in list(c):                                     # a level that only skims the rim is dropped whole
        if c[z] and max(rim.query(p)[0].max() for p in c[z]) * mm < SKIM_MM: c[z] = []
    fam = lambda lv: [p for z in lv for p in to_frame(c[float(z)], win)]
    return L, win, rims, fam([1.0]), fam(blue), fam(red)


def piece():
    L, win, rims, zero, blue, red = build()
    print(len(blue), len(red), "strokes blue, red")
    return {"layers": [("no-shift line, inner edge and its ghost, shadow", BLACK, zero + rims + shadow(L, SHADOW_MM * WIDTH / 267)),
                       ("approaching: blueshift", BLUE, blue),
                       ("receding and gravity: redshift", RED, red)], "bounds": win}
