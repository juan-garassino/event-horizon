"""BAUHAUS ORBIT r02 / opus. One round of a precessing orbit as a wide two-colour band around a black disc.

Sheet units are mm (0..267, 0..180). Schwarzschild, M = 1, drawn at S mm per M around the hole centre C."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *

W0, H0 = 267.0, 180.0
C = np.array([150.85, 80.35]); S = 9.0            # hole centre, mm per M
E, TURNS = 0.25, 5 / 3                          # eccentricity; turns made between one apocentre and the next
APSE = np.radians(280.0)                        # direction of the drawn pericentre
PITCH, SECTOR = 0.55, 0.8                       # line pitch of the solids, and of the lighter sector
N_BAND = 15                                     # lines across the band
HALO = PITCH                                    # a covered line stops one pitch short of what lies on top
BAR = 1.0                                       # bar thickness, M
BODY_R = 7.7


def rate(chi, p):                               # exact geodesic, r = p / (1 + e cos chi): dphi/dchi
    return np.sqrt(p / (p - 6 - 2 * E * np.cos(chi)))


def solve():
    x, w = np.polynomial.legendre.leggauss(400); chi = np.pi * (x + 1) / 2
    return brentq(lambda p: np.pi * (w * rate(chi, p)).sum() - 2 * np.pi * TURNS, 6 + 2 * E + 1e-3, 60)


P = solve(); RP, RA = P / (1 + E), P / (1 - E)
CHI = np.linspace(0, np.pi, 40001)
PHI = np.r_[0, cumulative_simpson(rate(CHI, P), x=CHI)]        # azimuth from pericentre
RR = P / (1 + E * np.cos(CHI))


def at(r, a):
    return C + S * np.column_stack([r * np.cos(a), r * np.sin(a)])


def circ(c, r, a0=0.0, a1=360.0):
    t = np.radians(np.linspace(a0, a1, max(int(np.radians(abs(a1 - a0)) * r / 0.05), 60)))
    return np.asarray(c) + np.column_stack([r * np.cos(t), r * np.sin(t)])


def rings(c, r0, r1, pitch, a0=0.0, a1=360.0):
    """Even concentric arcs, the outer one exactly on r1."""
    return [circ(c, r, *((a0, a1) if k % 2 else (a1, a0))) for k, r in enumerate(np.arange(r1, r0 - 1e-6, -pitch))]


def offsets(q):
    """Parallel copies of a centreline: the body's track, N_BAND lines at PITCH."""
    t = np.gradient(q, axis=0); n = np.column_stack([-t[:, 1], t[:, 0]]) / np.hypot(*t.T)[:, None]
    out = [q + n * PITCH * (k - (N_BAND - 1) / 2) for k in range(N_BAND)]
    return [o[::-1] if k % 2 else o for k, o in enumerate(out)]


def word(x, y, h, gap):
    """ORBIT in single-stroke geometric capitals."""
    b = lambda cy, r: np.column_stack([np.r_[0, h * .3 + r * np.sin(np.linspace(0, np.pi, 40)), 0], np.r_[cy + r, cy + r * np.cos(np.linspace(0, np.pi, 40)), cy - r]])
    u, l = b(h * .74, h * .26), b(h * .24, h * .24)
    stem = np.array([[0, 0], [0, h]])
    glyphs = [([circ((h / 2, h / 2), h / 2)], h), ([stem, u, np.array([[h * .28, h * .48], [h * .56, 0]])], h * .56),
              ([stem, u, l], h * .56), ([stem], 0.0), ([np.array([[0, h], [h * .7, h]]), np.array([[h * .35, h], [h * .35, 0]])], h * .7)]
    out = []
    for g, w in glyphs:
        out += [q + [x, y] for q in g]; x += w + gap
    return out


def piece():
    dist = lambda q, c: np.hypot(q[:, 0] - c[0], q[:, 1] - c[1])
    frame = lambda q: (q[:, 0] >= 0) & (q[:, 0] <= W0) & (q[:, 1] >= 0) & (q[:, 1] <= H0)
    cx, cy = C; r6 = 6 * S; clear = PITCH * (N_BAND - 1) / 2 + HALO
    fall, climb = at(RR[::-1], APSE - PHI[::-1]), at(RR, APSE + PHI)
    start, body = fall[0], climb[-1]
    off = lambda q, tree: tree.query(q, distance_upper_bound=clear + 1)[0] >= clear
    band = cKDTree(np.vstack([fall[::4], climb[::4]]))
    arc = np.r_[0, np.cumsum(np.hypot(*np.diff(climb, axis=0).T))]
    later = cKDTree(climb[arc > 40][::4])                      # the later leg lies on the earlier one
    ends = lambda q, h=HALO: (dist(q, start) >= BODY_R + h) & (dist(q, body) >= BODY_R + h)
    free = lambda q: frame(q) & off(q, band) & ends(q)

    blue, red, black = [], [], []
    for o in offsets(fall): blue += split(o, off(o, later) & ends(o, 0))
    for o in offsets(climb): red += split(o, ends(o, 0))
    a0, a1 = np.degrees(APSE - PHI[-1]) , np.degrees(APSE + PHI[-1]) - 360   # first apse, next apse less one full turn
    black += rings(C, 0.4, 2 * S, PITCH) + [circ(C, 3 * S)]
    black += rings(C, 3 * S + 2 * SECTOR, r6, SECTOR, a0, a1) + [circ(C, r6, a1, a0 + 360)]
    reach = lambda y: cx - np.sqrt(r6 ** 2 - (cy - y) ** 2) - HALO
    for k, y in enumerate(np.linspace(cy - BAR * S, cy, round(BAR * S / PITCH) + 1)):   # bar: upper edge on the hole's axis
        x = np.linspace(0, reach(y), 18001); q = np.column_stack([x, np.full_like(x, y)])
        q = q[::-1] if k % 2 else q; black += split(q, free(q))
    for a, far in ((a0, start), (a1, body)):                   # apse rules: from 3M, sector edge, then on under the band to the body
        t = np.linspace(3 * S, dist(far[None], C)[0], 18001); u = np.radians(a)
        q = C + t[:, None] * [np.cos(u), np.sin(u)]
        black += split(q, (off(q, band) | (t <= r6)) & ends(q, 0))
    black += rings(body, 0.4, BODY_R, PITCH) + [circ(start, BODY_R)]
    black += word(0, 0, 4.2, 4.2)
    allp = np.vstack(blue + red)
    print(f"p={P:.4f} rp={RP:.3f} ra={RA:.3f} start={start} body={body} sector={a0:.2f}..{a1:.2f} box={allp.min(0)} {allp.max(0)}")
    return {"layers": [("falling in", BLUE, blue), ("climbing out", RED, red), ("hole, bar, body", BLACK, black)],
            "bounds": (0, 0, W0, H0)}
