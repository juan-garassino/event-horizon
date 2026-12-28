"""DECO DISK r05 / opus: THE PEACOCK TURNS. One Deco scale paves the disk, but only where its light is bright enough to
see: one brightness limit cuts the silhouette, so the side that comes towards us spreads into a tail and the side that
leaves us stays short. World units M = 1, origin at the centre of the hole."""
from lens import *
from forms import *
from scipy.integrate import quad
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

GOLD, CRIMSON = "#a87b1e", "#b0122b"
INCL = np.radians(60)
R_IN, N = 6.0, 20                                    # inner edge; scales per row
RATIO = (20 / 6) ** (1 / 6)                          # every row is this much larger than the one inside it
DU, W2 = np.log(RATIO), np.pi / N                    # a row's height in ln r, half a scale's width in azimuth
S = 5.1                                              # mm on paper per M
HOLE = (181.0, 122.5)                                # the hole on the sheet, mm from the top-left corner
ROLL = np.radians(-13)
LIMIT = 0.100                                        # faintest light drawn, as a share of the peak
ORBIT = 18.0                                         # the one bare orbit
HAIR = 0.30                                          # one pen width: arcs touch the scale in front, ink on ink never
GHOST = (6.0, 12.0, 30.0)                            # ghost rings: inner edge, middle, the tail's last crowns
BODY, BODY_R = np.radians(40), 3.4                   # the body on that orbit: azimuth behind the hole, dot radius in mm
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
# circles of the row inside it, centred at (+-1, -1).
centre = lambda k, j: np.array([W2 * (2 * j + k % 2), DU * k])
paint = lambda c, q: see(0, c[0] + W2 * q[:, 0], R_IN * np.exp(np.clip(c[1] + DU * q[:, 1], 0, None)))[1]


def light(k, j):
    c = centre(k, j) + [0, 0.45 * DU]; r = np.array([R_IN * np.exp(c[1])]); al, _ = see(0, c[:1], r)
    return float(_L.flux(0, al, r)[0][0])


def arch(k, f):
    """The circle of radius f inside a scale, from one scale in front to the other; whole where nothing covers it."""
    if k == 0: a, b = 0, np.pi
    elif f <= np.sqrt(2) - 1: a, b = -np.pi / 2, 1.5 * np.pi
    else: a = np.arccos(min((f * f + 1) / (2 * f * np.sqrt(2)), 1)) - np.pi / 4; b = np.pi - a
    t = np.linspace(a, b, 181); return f * np.column_stack([np.cos(t), np.sin(t)])


def covered(phi, u, on):
    out = np.zeros(len(phi), bool)
    for k, j in on:
        c = centre(k, j); d = (phi - c[0] + np.pi) % (2 * np.pi) - np.pi
        out |= (d / W2) ** 2 + ((u - c[1]) / DU) ** 2 < 1
    return out


F_PEAK = max(np.nanmax(_L.flux(0, _al, np.full_like(_al, r))[0]) for r in np.linspace(6.5, 14, 40))


def piece():
    gold, red, black = [], [], []
    on = {}
    for k in range(12):
        for j in range(N):
            F = light(k, j) / F_PEAK
            front = k == 0 or all((k - 1, (j + d) % N) in on for d in ((0, 1) if k % 2 else (-1, 0)))
            if front and (k < 3 or F > LIMIT): on[k, j] = F
    for (k, j), F in on.items():
        c = centre(k, j); L = lambda f: paint(c, arch(k, f))
        q = L(1.0) - paint(c, np.zeros((1, 2))); d = np.gradient(q, axis=0)
        h = np.abs(q[:, 0] * d[:, 1] - q[:, 1] * d[:, 0]) / np.hypot(*d.T) * S          # centre to edge, square to it, mm
        m = max(min(int(round(np.median(h) / (0.56 * F ** -0.5))), int(h.min() / 0.475)), 1)
        gold.append(L(1.0)); inside = [L(v / m) for v in range(m - 1, 0, -1) if k or v / m > 0.45]
        if k:                                                                           # a hair of light round the scales in front
            nb = cKDTree(np.vstack([paint(centre(k - 1, j + d), arch(0, 1.0)) for d in ((0, 1) if k % 2 else (-1, 0))]))
            for i, q in enumerate(inside):
                if (m - 1 - i) / m <= np.sqrt(2) - 1: continue                          # the eye is a whole ring
                q = densify(q, 0.01); inside[i] = max(split(q, nb.query(q)[0] > mm(HAIR)), key=lambda p: length([p]))
        gold += inside
    a = np.linspace(0, 2 * np.pi, 2881); e = np.column_stack([np.sin(a), -np.cos(a)])
    inner = MAP[0].ev(a, np.log(_r[0])); gold.append(e * inner[:, None])
    # what stands behind the gap inside 6M ends on the near inner edge of the disk
    def stop(q, keep):                                                                   # a closed curve, minus its hidden part
        q, keep = q[:-1], keep[:-1]
        if keep.all(): return [np.vstack([q, q[:1]])]
        i = np.flatnonzero(~keep)[0]; return split(np.roll(q, -i, axis=0), np.roll(keep, -i))
    behind = lambda b, gap: stop(e * b[:, None], b < inner - mm(gap))
    rim = BC - mm(0.25); n = int(rim * S / 0.52)                                        # a hair of paper before the ghost
    for v in range(n, 0, -1): black += behind(np.full_like(a, rim * v / n), 0.2)
    for r in GHOST: red += behind(MAP[1].ev(a, np.log(max(r, _r[0]))), 0.2)
    phi = np.linspace(0, 2 * np.pi, 7201); u = np.log(ORBIT / R_IN) * np.ones_like(phi)
    q = see(0, phi, ORBIT * np.ones_like(phi))[1]; body = see(0, np.array([BODY]), np.array([ORBIT]))[1]
    black += [p for p in stop(q, ~covered(phi, u, on) & (np.hypot(*(q - body).T) > mm(BODY_R))) if length([p]) > mm(10)]    # no scraps between feathers
    black += [body + mm(BODY_R) * v / 6 * e[::20] for v in range(6, 0, -1)]
    R = np.array([[np.cos(ROLL), -np.sin(ROLL)], [np.sin(ROLL), np.cos(ROLL)]])
    f = lambda L: [q @ R.T for q in L]
    A = np.vstack(f(gold)) * S; lo, hi = A.min(0), A.max(0)
    print("rows", sorted({k for k, _ in on}), len(on), "gold x", HOLE[0] + lo[0], HOLE[0] + hi[0], "y", HOLE[1] - hi[1], HOLE[1] - lo[1])
    x0, y0 = (15 - HOLE[0]) / S, (HOLE[1] - 195) / S
    return {"layers": [("light of the disk", GOLD, f(gold)), ("ghost", CRIMSON, f(red)), ("hole and orbit", BLACK, f(black))],
            "bounds": (x0, y0, x0 + 267 / S, y0 + 180 / S)}
