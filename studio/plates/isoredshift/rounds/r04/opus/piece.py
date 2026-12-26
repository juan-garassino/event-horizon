"""Isoredshift, direction B: the blue island, seen by an observer whose camera is rolled.

1+z on a thin disk (6M to 160M) viewed 30 degrees from its axis. Contours are traced on the lens map's own
(alpha, r) grid (data/physics.py), so a line ends only on the inner edge of the disk or at the page frame."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from lens import *
from physics import ExactLens, shift_field, iso_lines

INCL = 30
ROLL = -28.0                  # degrees, camera roll about the line of sight (a rigid turn of the whole image)
HOLE = (0.705, 0.375)          # hole centre on the drawing area, fractions from the left and the bottom
WIDTH = 80.0                  # world width of the drawing area in M (one scale on both axes)
D, HH = 0.0053, 0.14          # level ladder ln(1+z) = +-D sinh(k HH) / HH, the same for both pens
GHOST = True                  # the inner edge again, as its ghost image inside the gap


def roll(p, deg):
    c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
    return p @ np.array([[c, s], [-s, c]])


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


def ordered(strokes):
    """Nearest-end drawing order, to keep pen-up travel short. Geometry is untouched."""
    left = list(strokes); res = [left.pop(0)] if left else []
    while left:
        i, e = min(((i, e) for i in range(len(left)) for e in (0, -1)), key=lambda k: np.hypot(*(left[k[0]][k[1]] - res[-1][-1])))
        q = left.pop(i); res.append(q if e == 0 else q[::-1])
    return res


def piece():
    L = ExactLens(INCL, wide=True); field = shift_field(L); zmin, zmax = field[2].min(), field[2].max()
    h = WIDTH * 180 / 267; win = (-HOLE[0] * WIDTH, -HOLE[1] * h, (1 - HOLE[0]) * WIDTH, (1 - HOLE[1]) * h)
    corners = np.array([[x, y] for x in win[::2] for y in win[1::2]])
    assert L.outer.contains_points(roll(corners, -ROLL)).all(), "the r = 160 rim would show on the page"

    s = D * np.sinh(np.arange(1, 60) * HH) / HH
    red_lv, blue_lv = np.exp(s[s < np.log(zmax)]), np.exp(-s[s < -np.log(zmin)])
    lines = iso_lines(L, [1.0, *red_lv, *blue_lv], field=field)
    minlen = 20.0 * WIDTH / 267                                    # a loop under 20 mm is dropped whole
    fam = lambda lv: ordered([c for z in lv for q in join(lines[float(z)]) if length([q]) > minlen
                              for c in to_frame(roll(q, ROLL), win)])

    ang = np.linspace(0, 2 * np.pi, 2881)
    edge = [roll(L.image(0, ang, np.full_like(ang, 6 + 1e-6)), ROLL)]
    if GHOST:
        g = L.image(1, ang, np.full_like(ang, 6 + 1e-6))
        edge += [roll(q, ROLL) for q in split(g, ~L.covered(g))]    # the near side of the disk hides the rest
    return {"layers": [("no shift, inner edge", BLACK, edge + fam([1.0])), ("blueshift", BLUE, fam(blue_lv)),
                       ("redshift", RED, fam(red_lv))], "bounds": win}
