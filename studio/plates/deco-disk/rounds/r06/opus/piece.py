"""DECO DISK r06 / opus: EVERY SCALE IS A LAMP THAT RUNS. A patch of gas sends out rings of light while it orbits, so its
rings crowd ahead of it and open behind it: the eye of each scale leans forward by the patch's own speed, v/c. How many
rings a scale holds is how much of its light reaches us. On the right, one lamp stands alone on its orbit, uncovered: the
key to all the others. World units M = 1, origin at the centre of the hole."""
from lens import *
from forms import *
from scipy.integrate import quad
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

GOLD, CRIMSON = "#a87b1e", "#b0122b"
INCL = np.radians(60)
R_IN, N = 6.0, 16                                    # inner edge; scales per row
RATIO = 2 ** (1 / 3)                                 # row to row: the orbit takes sqrt 2 times longer, every second row twice
DU, W2 = np.log(RATIO), np.pi / N                    # a row's height in ln r, half a scale's width in azimuth
S = 4.85                                             # mm on paper per M
HOLE = (165.3, 124.0)                                # the hole on the sheet, mm from the top-left corner
ROLL = np.radians(-13)
LIMIT = 0.085                                        # faintest light drawn, as a share of the peak
LAMP = (5, 2)                                        # the lamp that stands alone: row 5 (19 M), place in the row
TIGHT, TONE = 0.485, 0.60                             # closest rings, and ring distance at peak light, mm
GHOST = (6.0, 11.0, 30.0)                            # ghost rings
NIB, SHALLOW = 0.15, 0.17                             # a ring that lands at a shallow angle stops with its ink on the scale in front
EYE = 0.50                                           # the patch itself: a solid eye, its area in the scale grows as its light
mm = lambda v: v / S
_L = Lens(60, True)


# ---- exact lens map: the kit's table, with the nodes it approximates (direct rays below 3 sqrt 3 M) solved by quadrature
def turned(b, r):
    return quad(lambda u: 1 / np.sqrt(1 / b**2 - u * u * (1 - 2 * u)), 0, 1 / r)[0]


def ring_b(n, r):
    k = np.r_[np.load(TABLES / "wide60_n0.npz")["alpha"], 2 * np.pi]
    b = _L.b(n, k, np.full_like(k, r)); b[-1] = b[0]
    if n == 0:
        for i in np.flatnonzero(b < BC + 0.05):
            c = np.cos(k[i]); g = np.arccos(c / np.hypot(c, 1 / np.tan(INCL)))
            b[i] = brentq(lambda v: turned(v, r) - g, 1e-3, r / np.sqrt(1 - 2 / r) * (1 - 1e-9))
        b[-1] = b[0]
    return CubicSpline(k, b, bc_type="periodic")


_r = np.r_[6 + 1e-6, np.geomspace(6.15, 64, 40)]; _al = np.linspace(0, 2 * np.pi, 721)
MAP = [RectBivariateSpline(_al, np.log(_r), np.array([ring_b(n, r)(_al) for r in _r]).T, kx=3, ky=3) for n in (0, 1)]


def see(n, phi, r):
    """Disk point (azimuth phi from the line of sight behind the hole, radius r) -> (alpha, image point)."""
    t = np.arctan2(np.sin(phi), np.cos(phi) * np.cos(INCL))
    al = np.mod(np.pi - t + n * np.pi, 2 * np.pi)
    b = MAP[n].ev(al, np.log(np.clip(r, _r[0], None)))
    return al, np.column_stack([b * np.sin(al), -b * np.cos(al)])


# ---- the scale. In (azimuth / W2, ln r / DU) every scale is the unit circle about its centre, seen behind the two
# circles of the row inside it, centred at (+-1, -1). Its rings are the light sent out by a patch running towards -azimuth.
centre = lambda k, j: np.array([W2 * (2 * j + k % 2), DU * k])
paint = lambda c, q: see(0, c[0] + W2 * q[:, 0], R_IN * np.exp(np.clip(c[1] + DU * q[:, 1], 0, None)))[1]
speed = lambda k: 1 / np.sqrt(R_IN * RATIO ** k - 2)  # orbital speed / c, for someone standing there
_t = np.linspace(-np.pi / 2, 1.5 * np.pi, 1441); UNIT = np.column_stack([np.cos(_t), np.sin(_t)])


def ring(k, f):
    """Ring of light of size f: sent out when the patch was f * v/c further back."""
    return f * UNIT + [-speed(k) * (1 - f), 0]


def clear(k, q):
    """> 0 where no scale of the row in front covers the point (first row: outside the disk's inner edge)."""
    return q[:, 1] if k == 0 else np.minimum(*[np.hypot(q[:, 0] - s, q[:, 1] + 1) - 1 for s in (1, -1)])


def showing(k, q):
    """The uncovered runs of a closed ring, each ending exactly on the outline in front of it."""
    d = clear(k, q)
    if (d >= 0).all(): return [q]
    q, d = q[:-1], d[:-1]; i = int(np.argmin(d)); q, d = np.roll(q, -i, 0), np.roll(d, -i); out = []
    for a, b in runs(d > 0):
        cut = lambda i, o: q[i] + (q[o] - q[i]) * d[i] / (d[i] - d[o])
        out.append(np.vstack([cut(a, a - 1), q[a:b], cut(b - 1, b % len(q))]))
    return out


def light(k, j):
    c = centre(k, j) + [0, 0.45 * DU]; r = np.array([R_IN * np.exp(c[1])]); al, _ = see(0, c[:1], r)
    return float(_L.flux(0, al, r)[0][0])


F_PEAK = max(np.nanmax(_L.flux(0, _al, np.full_like(_al, r))[0]) for r in np.linspace(6.5, 14, 40))


def chosen():
    """Rows of scales. A row is one unbroken run; each scale stands on two of the row inside it; no scale stands alone."""
    on = {}
    for k in range(12):
        front = lambda j: k == 0 or all((k - 1, (j + d) % N) in on for d in ((0, 1) if k % 2 else (-1, 0)))
        row = [j for j in range(N) if front(j) and (k < 2 or light(k, j) / F_PEAK > LIMIT)]
        while row:
            lone = [j for j in row if len(row) < N and (j - 1) % N not in row and (j + 1) % N not in row]
            if not lone: break
            row = [j for j in row if j not in lone]
        if len(row) < 3: break
        for j in row: on[k, j] = light(k, j) / F_PEAK
    return on


def rings(k, j, F, alone=False):
    """Outline and rings, and the solid eye, of one scale."""
    c = centre(k, j); g = lambda q: paint(c, q); size = 0.20 if alone else max(EYE * np.sqrt(F), 0.075)
    show = lambda q: [g(p) for p in ([q] if alone else showing(k, q))]
    front = cKDTree(np.vstack([densify(g(UNIT + [v, -1]), 0.01) for v in (1, -1)]))

    def land(p):                                     # a ring that arrives at a shallow angle stops where the two pen lines
        if k == 0 or alone or np.allclose(p[0], p[-1]): return p              # already touch, so ink never lies on ink
        p = densify(p, 0.01); i = np.flatnonzero(front.query(p)[0] > mm(NIB))
        if not len(i): return p[:1]
        shallow = lambda n: n * 0.01 > mm(SHALLOW)
        return p[i[0] if shallow(i[0]) else 0:i[-1] + 1 if shallow(len(p) - i[-1]) else len(p)]
    vis = np.ones(len(UNIT), bool) if alone else clear(k, UNIT) > 0
    gap = cKDTree(densify(g(ring(k, 0.9)), 0.02)).query(g(ring(k, 1.0))[vis])[0] * S / 0.1            # mm per unit of f
    m = max(min(int(np.median(gap) * (1 - size) / (TONE * F ** -0.5)), int(gap.min() * (1 - size) / TIGHT)), 3)
    out = [land(p) for f in np.linspace(1.0, size, m + 1)[:-1 if k == 0 or alone else None] for p in show(ring(k, f))]
    e = g(ring(k, size)); n = max(int(np.hypot(*(e - e[:-1].mean(0)).T).min() * S / (0.44 if alone else 0.50)), 1); mid = np.array([-speed(k) * (1 - size), 0])
    eye = [p for v in range(n if alone else n - 1, 0, -1) for p in show(mid + size * v / n * UNIT)]
    if k == 0: eye = []                                                                                # cut by the inner edge, and dark
    return [p for p in out if length([p]) > mm(3.4)], [p for p in eye if length([p]) > mm(1.2)]


def piece():
    gold, red, black = [], [], []
    on = chosen()
    for (k, j), F in on.items():
        a, b = rings(k, j, F); gold += a + b
    a = np.linspace(0, 2 * np.pi, 2881); e = np.column_stack([np.sin(a), -np.cos(a)])
    inner = MAP[0].ev(a, np.log(_r[0])); gold.append(e * inner[:, None])

    def stop(q, keep):                                                                   # a closed curve, minus its hidden part
        q, keep = q[:-1], keep[:-1]
        if keep.all(): return [np.vstack([q, q[:1]])]
        i = np.flatnonzero(~keep)[0]; return split(np.roll(q, -i, axis=0), np.roll(keep, -i))
    behind = lambda b, gap: stop(e * b[:, None], b < inner - mm(gap))
    rim = BC - mm(0.35); n = int(rim * S / 0.50)
    for v in range(n, 0, -1): black += behind(np.full_like(a, rim * v / n), 0.2)
    for v in GHOST: red += behind(MAP[1].ev(a, np.log(max(v, _r[0]))), 0.2)
    # the lamp that stands alone, and the orbit its row would fill
    k, j = LAMP; F = light(k, j) / F_PEAK; q, eye = rings(k, j, F, alone=True); gold += q; black += eye
    phi = np.linspace(0, 2 * np.pi, 7201); r = R_IN * RATIO ** k; path = see(0, phi, np.full_like(phi, r))[1]
    keep = np.ones(len(phi), bool)
    for (kk, jj) in on:
        c = centre(kk, jj); d = (phi - c[0] + np.pi) % (2 * np.pi) - np.pi
        keep &= (d / W2) ** 2 + ((np.log(r / R_IN) - c[1]) / DU) ** 2 >= 1
    lit = [c for c in (centre(k - 1, i)[0] for i in range(N // 2) if (k - 1, i) not in on)]                  # it leaves the last lit crowns
    keep &= ~MPath(eye[0]).contains_points(path)                                                        # and stops at the lamp's body
    keep &= (phi >= min(lit) - 2 * W2) & (phi <= max(lit) + 2 * W2)
    black += [p for p in stop(path, keep) if length([p]) > mm(10)]
    R = np.array([[np.cos(ROLL), -np.sin(ROLL)], [np.sin(ROLL), np.cos(ROLL)]])
    f = lambda L: [q @ R.T for q in L]
    A = np.vstack(f(gold + black)) * S; lo, hi = A.min(0), A.max(0)
    print("rows", {k: [j for kk, j in on if kk == k] for k in sorted({k for k, _ in on})}, "lamp F", round(F, 3), "x", HOLE[0] + lo[0], HOLE[0] + hi[0], "y", HOLE[1] - hi[1], HOLE[1] - lo[1])
    x0, y0 = (15 - HOLE[0]) / S, (HOLE[1] - 195) / S
    return {"layers": [("light of the disk", GOLD, f(gold)), ("ghost", CRIMSON, f(red)), ("hole and orbit", BLACK, f(black))],
            "bounds": (x0, y0, x0 + 267 / S, y0 + 180 / S)}
