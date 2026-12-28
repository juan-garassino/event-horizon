"""Isoredshift in two pens, r06 / opus: the truce.

1+z on a thin disk (6M to 160M) seen TILT degrees from its axis. Around the line of no shift the ladder is
ruled finer and in black: five lines inside |ln(1+z)| < 0.0095, one rope at the hole that frays into a wide
sheaf far out, because the shift itself fades there. Contours are traced on the lens map's own (alpha, r)
grid (data/physics.py), so a line ends only on the inner edge of the disk or at the page frame."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from lens import *
from physics import ExactLens, shift_field, iso_lines, gamma_of, edge_range

TILT = 72.0                    # degrees from the disk axis
HOLE = (0.66, 0.28)            # hole centre on the drawing area, fractions from the left and the bottom
WIDTH = 40.0                   # world width of the drawing area in M (one scale on both axes)
D, HH = 0.0196, 0.17           # one ladder for both pens: ln(1+z) = D sinh(k HH) / HH, k = +-1, +-2, ...
TRUCE = (-.48, -.24, 0, .24, .48)  # fractional rungs of the same ladder drawn black: the band where the shift all but cancels
MINLOOP = 20.0                 # mm; a level whose whole line is shorter is dropped whole
GHOST = True
BASE = 80                      # degrees; the table the tilted lens reads


class TiltLens(ExactLens):
    """ExactLens at any tilt up to BASE. By spherical symmetry b depends only on r and on the angle
    gamma at the hole, so b_tilt(alpha, r) = b_BASE(alpha', r) with gamma_BASE(alpha') = gamma_tilt(alpha)."""
    def __init__(self, tilt):
        self._t = None; super().__init__(BASE, wide=True)
        self._t = np.radians(tilt); self.incl = self._t; ang = np.linspace(0, 2 * np.pi, 1441)
        self.inner = MPath(self.image(0, ang, np.full_like(ang, self.r[0] + 1e-6)))
        self.outer = MPath(self.image(0, ang, np.full_like(ang, self.r[-1] - 1e-6)))

    def b(self, n, alpha, r):
        if self._t is None: return super().b(n, alpha, r)
        cg = np.cos(gamma_of(np.asarray(alpha, float), self._t))
        return super().b(n, np.arccos(np.clip(cg / np.sqrt(1 - cg ** 2) / np.tan(np.radians(BASE)), -1, 1)), r)


def to_frame(p, win):
    """The parts of a line inside the page frame, each ending exactly on the frame. A loop that leaves the
    page is first turned to start outside it, so it is never cut where the grid happened to begin it."""
    lo, hi = np.array(win[:2]) + 1e-6, np.array(win[2:]) - 1e-6
    out = lambda q: ((q < lo) | (q > hi)).any(1)
    if np.hypot(*(p[0] - p[-1])) < 0.02 and out(p).any():
        k = int(np.argmax(out(p))); p = np.vstack([p[k:], p[1:k + 1]])
    res, cur = [], []
    for a, b in zip(p[:-1], p[1:]):                                 # Liang-Barsky, segment by segment
        d = b - a; t0, t1 = 0.0, 1.0
        for c in (0, 1):
            if d[c] == 0: t0, t1 = (t0, t1) if lo[c] <= a[c] <= hi[c] else (1.0, 0.0); continue
            u, v = sorted(((lo[c] - a[c]) / d[c], (hi[c] - a[c]) / d[c])); t0, t1 = max(t0, u), min(t1, v)
        if t0 < t1:
            if not cur: cur = [a + t0 * d]
            cur.append(a + t1 * d)
        if cur and (t0 >= t1 or t1 < 1): res.append(np.array(cur)); cur = []
    return res + ([np.array(cur)] if cur else [])


def join(strokes, tol=0.02):
    """Rejoin the two halves of a line that the alpha = 0 seam of the grid cut in two (tol in M)."""
    st = list(strokes); i = 0
    while i < len(st):
        for j in range(i + 1, len(st)):
            hit = [(a, b) for a in (0, -1) for b in (0, -1) if np.hypot(*(st[i][a] - st[j][b])) < tol]
            if hit:
                a, b = hit[0]; p = st[i] if a == -1 else st[i][::-1]; q = st[j] if b == 0 else st[j][::-1]
                st[i] = np.vstack([p, q[1:]]); del st[j]; break
        else: i += 1
    return st


def ordered(strokes):
    """Nearest-end drawing order, to keep pen-up travel short. Geometry is untouched."""
    left = list(strokes); res = [left.pop(0)] if left else []
    while left:
        i, e = min(((i, e) for i in range(len(left)) for e in (0, -1)), key=lambda k: np.hypot(*(left[k[0]][k[1]] - res[-1][-1])))
        q = left.pop(i); res.append(q if e == 0 else q[::-1])
    return res


def ghost_edge(L):
    """The ghost image of the inner edge, one whole arc, ending where the near side of the disk hides it."""
    a = np.linspace(0, 2 * np.pi, 5761)[:-1]; g = L.image(1, a, np.full_like(a, 6 + 1e-6)); vis = ~L.covered(g)
    if vis.all(): return [np.vstack([g, g[:1]])]
    k = int(np.argmin(vis)); return split(np.roll(g, -k, axis=0), np.roll(vis, -k))


def piece():
    L = TiltLens(TILT); field = shift_field(L); zmin, zmax = field[2].min(), field[2].max()
    h = WIDTH * 180 / 267; win = (-HOLE[0] * WIDTH, -HOLE[1] * h, (1 - HOLE[0]) * WIDTH, (1 - HOLE[1]) * h)
    corners = np.array([[x, y] for x in win[::2] for y in win[1::2]])
    assert L.outer.contains_points(corners).all(), "the r = 160 rim would show on the page"

    s = lambda k: D * np.sinh(np.asarray(k, float) * HH) / HH
    k = np.arange(1, 80); red_lv = np.exp(s(k[s(k) < np.log(zmax)])); blue_lv = np.exp(-s(k[s(k) < -np.log(zmin)]))
    truce = np.exp(s(TRUCE))
    lines = iso_lines(L, [*truce, *red_lv, *blue_lv], field=field)
    print("edge 1+z", edge_range(L), "field min", zmin, "blue", blue_lv.round(4), "red", red_lv.round(3))
    fam = lambda lv: ordered([c for z in lv for q in join(lines[float(z)]) if length([q]) * 267 / WIDTH > MINLOOP
                              for c in to_frame(q, win)])
    ang = np.linspace(0, 2 * np.pi, 2881)
    edge = [L.image(0, ang, np.full_like(ang, 6 + 1e-6))] + (ghost_edge(L) if GHOST else [])
    return {"layers": [("no shift within 1 percent, inner edge", BLACK, edge + fam(truce)), ("blueshift", BLUE, fam(blue_lv)),
                       ("redshift", RED, fam(red_lv))], "bounds": win}
