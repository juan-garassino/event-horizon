"""DECO DISK r07 / opus: ONE LAMP, THEN SIXTY-FOUR. A patch of gas sends out rings of light while it orbits, so its rings
crowd ahead of it and open behind it. The scale that runs alone on the outer orbit shows this once, uncovered; the disk is
the same scale repeated in four whole rows, and the outermost row carries the same black body. World units M = 1, origin at
the centre of the hole."""
from lens import *
from forms import *
from scipy.integrate import quad
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

GOLD, CRIMSON = "#a87b1e", "#b0122b"
INCL = np.radians(60)
R_IN, N, ROWS = 6.0, 16, 4                           # inner edge; scales per row; whole rows
RATIO = 2 ** (1 / 3)                                 # row to row the orbit takes sqrt 2 times longer, every second row twice
DU, W2 = np.log(RATIO), np.pi / N                    # half a scale's height in ln r, half its width in azimuth
S = 5.12                                             # mm on paper per M
HOLE = (142.3, 118.2)                                # the hole on the sheet, mm from the top-left corner
ROLL = np.radians(-13)
LAMP = (5, 1.5)                                      # the lamp alone: 24 M, one turn while the black row turns twice
TIGHT, TONE = 0.43, 0.42                             # closest rings, and ring distance at peak light, mm
SPREAD = 0.55                                        # ring distance grows as light ** -SPREAD
NIB, SHALLOW = 0.15, 0.17                            # a ring that lands at a shallow angle stops with its ink on the scale in front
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
# circles of the row inside it, centred at (+-1, -1). Row 0 is whole: its feet stand on the disk's inner edge, 6 M.
radius = lambda k: R_IN * RATIO ** (k + 1)
centre = lambda k, j: np.array([W2 * (2 * j + k % 2), DU * (k + 1)])
paint = lambda c, q: see(0, c[0] + W2 * q[:, 0], R_IN * np.exp(np.clip(c[1] + DU * q[:, 1], 0, None)))[1]
speed = lambda k: 1 / np.sqrt(radius(k) - 2)         # orbital speed / c, for someone standing there
_t = np.linspace(-np.pi / 2, 1.5 * np.pi, 1441); UNIT = np.column_stack([np.cos(_t), np.sin(_t)])


def ring(k, f):
    """Ring of light of size f: sent out when the patch was f * v/c further back."""
    return f * UNIT + [-speed(k) * (1 - f), 0]


clear = lambda q: np.minimum(*[np.hypot(q[:, 0] - s, q[:, 1] + 1) - 1 for s in (1, -1)])   # > 0: not covered by the row in front


def showing(q):
    """The uncovered runs of a closed ring, each ending exactly on the outline in front of it."""
    d = clear(q)
    if (d >= 0).all(): return [q]
    q, d = q[:-1], d[:-1]; i = int(np.argmin(d)); q, d = np.roll(q, -i, 0), np.roll(d, -i); out = []
    for a, b in runs(d > 0):
        cut = lambda i, o: q[i] + (q[o] - q[i]) * d[i] / (d[i] - d[o])
        out.append(np.vstack([cut(a, a - 1), q[a:b], cut(b - 1, b % len(q))]))
    return out


def light(k, j):
    c = centre(k, j); r = np.array([R_IN * np.exp(c[1])]); al, _ = see(0, c[:1], r)
    return float(_L.flux(0, al, r)[0][0]) / F_PEAK


F_PEAK = max(np.nanmax(_L.flux(0, _al, np.full_like(_al, r))[0]) for r in np.linspace(6.5, 14, 40))


def rings(k, j, whole, body):
    """Outline and rings, and the solid body, of one scale. body = its size as a share of the scale."""
    F = light(k, j); c = centre(k, j); g = lambda q: paint(c, q)
    show = lambda q: [g(p) for p in ([q] if whole else showing(q))]
    front = cKDTree(np.vstack([densify(g(UNIT + [v, -1]), 0.01) for v in (1, -1)]))

    def land(p):                                     # a ring that arrives at a shallow angle stops where the two pen lines
        if whole or np.allclose(p[0], p[-1]): return p                        # already touch, so ink never lies on ink
        p = densify(p, 0.01); i = np.flatnonzero(front.query(p)[0] > mm(NIB))
        if not len(i): return p[:1]
        shallow = lambda n: n * 0.01 > mm(SHALLOW)
        return p[i[0] if shallow(i[0]) else 0:i[-1] + 1 if shallow(len(p) - i[-1]) else len(p)]
    vis = np.ones(len(UNIT), bool) if whole else clear(UNIT) > 0
    gap = cKDTree(densify(g(ring(k, 0.9)), 0.02)).query(g(ring(k, 1.0))[vis])[0] * S / 0.1            # mm per unit of f
    m = max(min(int(np.median(gap) * (1 - body) / (TONE * F ** -SPREAD)), int(gap.min() * (1 - body) / TIGHT)), 3)
    out = [land(p) for f in np.linspace(1.0, body, m + 1)[:-1] for p in show(ring(k, f))]
    e = g(ring(k, body)); n = max(int(np.hypot(*(e - e[:-1].mean(0)).T).min() * S / 0.42), 1); mid = np.array([-speed(k) * (1 - body), 0])
    eye = [p for v in range(n, 0, -1) for p in show(mid + body * v / n * UNIT)]
    return [p for p in out if length([p]) > mm(3.0)], [p for p in eye if length([p]) > mm(1.0)]


def closed(q, keep):
    """A closed curve minus its hidden part."""
    q, keep = q[:-1], keep[:-1]
    if keep.all(): return [np.vstack([q, q[:1]])]
    i = np.flatnonzero(~keep)[0]; return split(np.roll(q, -i, axis=0), np.roll(keep, -i))


def piece():
    gold, red, black = [], [], []
    for k in range(ROWS):
        for j in range(N):
            F = light(k, j); last = k == ROWS - 1
            a, b = rings(k, j, k == 0, 0.23 if last else max(0.42 * np.sqrt(F), 0.12)); gold += a
            (black if last else gold).extend(b)
    # what lies behind the disk's near rim: the hole and the ghost, hidden by the whole scales of row 0
    a = np.linspace(0, 2 * np.pi, 5761); e = np.column_stack([np.sin(a), -np.cos(a)])
    waist = MAP[0].ev(a, np.log(radius(0))); front = [MPath(paint(centre(0, j), UNIT * 1.03)) for j in range(N)]
    behind = lambda b: closed(e * b[:, None], (b < waist) & ~np.any([p.contains_points(e * b[:, None]) for p in front], axis=0))
    rim = BC - mm(0.40); n = int(rim * S / 0.50)
    for v in range(n, 0, -1): black += [p for p in behind(np.full_like(a, rim * v / n)) if length([p]) > mm(3)]
    ghost = MAP[1].ev(a, np.log(radius(ROWS - 1))); print("ghost to hole mm", (ghost.min() - rim) * S)
    for v in range(3): red += [p for p in behind(ghost + mm(0.47 * v)) if length([p]) > mm(6)]           # the black row again, one band
    # the lamp that runs alone, and its orbit: three passes, open where the lamp's rings are
    k, j = LAMP; q, eye = rings(k, j, True, 0.23); gold += q; black += eye
    phi = np.linspace(0, 2 * np.pi, 7201); path = see(0, phi, np.full_like(phi, radius(k)))[1]
    t = np.gradient(path, axis=0); t[0] = t[-1] = path[1] - path[-2]; nrm = np.column_stack([t[:, 1], -t[:, 0]]) / np.hypot(*t.T)[:, None]
    lamp = MPath(paint(centre(k, j), UNIT))
    for v in (-0.5, 0, 0.5):
        p = path + nrm * mm(v); black += closed(p, ~lamp.contains_points(p))
    fan = np.vstack([paint(centre(ROWS - 1, i), UNIT) for i in range(N)]); far = cKDTree(fan)
    print("orbit to fan mm", far.query(path)[0].min() * S, "lamp to fan mm", far.query(q[0])[0].min() * S)
    R = np.array([[np.cos(ROLL), -np.sin(ROLL)], [np.sin(ROLL), np.cos(ROLL)]])
    f = lambda L: [q @ R.T for q in L]
    A = np.vstack(f(gold + black)) * S; lo, hi = A.min(0), A.max(0)
    print("x", HOLE[0] + lo[0], HOLE[0] + hi[0], "y", HOLE[1] - hi[1], HOLE[1] - lo[1])
    x0, y0 = (15 - HOLE[0]) / S, (HOLE[1] - 195) / S
    return {"layers": [("light of the disk", GOLD, f(gold)), ("ghost", CRIMSON, f(red)), ("hole, bodies and orbit", BLACK, f(black))],
            "bounds": (x0, y0, x0 + 267 / S, y0 + 180 / S)}

