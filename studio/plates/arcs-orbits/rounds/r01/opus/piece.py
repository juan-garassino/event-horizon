"""ONE LAP. Circular orbits about a Schwarzschild hole, all released together from one start line and stopped when
the innermost stable orbit (6M) has closed exactly one lap. Exact physics (M = 1, far-away time t):
    angle run        phi(r)  = T r^(-3/2),            T = 2 pi 6^(3/2)
    own clock / far  dtau/dt = sqrt(1 - 3/r)          (zero at the photon orbit r = 3)
Along each arc the first share sqrt(1 - 3/r) is time the orbiter lived, the rest is time it lost."""
from lens import *
from forms import *

INK, TEAL, RUST = "#1c1c1c", "#2f7480", "#b8552f"      # muted canon palette
X0, X1, Y0 = -10.4, 26.98, -7.5
Y1 = Y0 + (X1 - X0) * 180 / 267
MM = (X1 - X0) / 267                                   # one millimetre in M
T = 2 * np.pi * 6 ** 1.5
TIMED = [6 * 2 ** (2 * k / 3) for k in range(4)]       # periods x1, x2, x4, x8 -> 1, 1/2, 1/4, 1/8 lap
DOT, HALO = 0.62, 0.80                                 # orbiter disc and its clear ring
BAR = 0.50                                             # start line / scale bar thickness
FINE = 0.56 * MM

phi = lambda r: T * r ** -1.5
lived = lambda r: phi(r) * np.sqrt(1 - 3 / r)
P = lambda r, a: np.column_stack([r * np.cos(a), r * np.sin(a)])
ends = [(r * np.cos(phi(r)), r * np.sin(phi(r))) for r in TIMED]


def arc(r, a, b):
    return P(r, np.linspace(a, b, max(int(abs(b - a) * r / 0.004), 3)))


def clear(q, bar=True):
    """Exact masks: frame, orbiter halos, start bar."""
    k = (q[:, 0] > X0) & (q[:, 0] < X1) & (q[:, 1] > Y0) & (q[:, 1] < Y1)
    for c in ends:
        k &= np.hypot(*(q - c).T) > HALO
    if bar:
        k &= ~((q[:, 1] < -1e-6) & (q[:, 1] > -BAR) & (q[:, 0] > 6))
    return [s for s in split(q, k) if length([s]) > 1.2 * MM]


def disc(c, R, pitch=0.52):
    """Solid disc: concentric rings, evenly pitched from the exact rim inward."""
    t = np.linspace(0, 2 * np.pi, 361)
    return [np.array(c) + P(q, t) for q in np.arange(R, 0.2 * MM, -pitch * MM)]


_rr = np.geomspace(5.9, 33, 20000)
EDGES = [cKDTree(P(_rr, f(_rr))) for f in (lived, phi)]


def inset(q, *edges):
    """Stop an arc a hair (0.22 mm) before the drawn edge curves, so no two lines run together."""
    k = np.ones(len(q), bool)
    for e in edges:
        k &= EDGES[e].query(q)[0] > 0.22 * MM
    return [s for s in split(q, k) if len(s) > 2]


GLYPH = {"O": [[(0, 0), (0, 1), (.7, 1), (.7, 0), (0, 0)]], "N": [[(0, 0), (0, 1), (.7, 0), (.7, 1)]],
         "E": [[(.62, 0), (0, 0), (0, 1), (.62, 1)], [(0, .52), (.5, .52)]], "L": [[(0, 1), (0, 0), (.62, 0)]],
         "A": [[(0, 0), (.38, 1), (.76, 0)], [(.13, .34), (.63, .34)]],
         "P": [[(0, 0), (0, 1), (.65, 1), (.65, .45), (0, .45)]]}


def title(s, x, y, h, step):
    return [np.array(g) * h + [x + i * step, y] for i, c in enumerate(s) if c != " " for g in GLYPH[c]]


def piece():
    teal, rust, ink = [], [], []
    # --- tracks: evenly pitched, and landing exactly on the timed radii
    knots = [np.linspace(a, b, n + 1)[:-1] for a, b, n in zip(TIMED[:3], TIMED[1:], (15, 24, 38))]
    pitch = (TIMED[3] - TIMED[2]) / 38
    tracks = np.concatenate(knots + [np.arange(TIMED[3], 32, pitch)])
    for r in tracks:
        timed = min(abs(r - q) for q in TIMED) < 1e-6
        if timed:
            for d in (-1, 0, 1):
                if r + d * pitch / 3 >= 6 - 1e-9:
                    ink += clear(arc(r + d * pitch / 3, 0, phi(r)), bar=False if r == 6 else True)
            continue
        for s in inset(arc(r, 0, lived(r)), 0):
            teal += clear(s)
    fine = np.concatenate([np.linspace(a, b, 3 * n + 1)[:-1] for a, b, n in zip(TIMED[:3], TIMED[1:], (15, 24, 38))]
                          + [np.arange(TIMED[3], 32, pitch / 3)])
    for r in fine:
        if min(abs(r - q) for q in TIMED) > pitch / 3 * 1.2:
            for s in inset(arc(r, lived(r), phi(r)), 0, 1):
                rust += clear(s)
    rr = np.linspace(6, 32, 9000)
    rust += clear(P(rr, lived(rr)))                    # where its own clock says it should be
    rust += clear(P(rr, phi(rr)))                      # the front: where every orbiter is now
    # --- the photon orbit, r = 3M: the same time gives 2.83 laps and no own time at all
    laps = phi(3.0) / (2 * np.pi)
    light = P(3.0, phi(3.0))[0]
    for i, d in enumerate((-1, 0, 1)):
        q = arc(3.0 + d * 1.1 * MM, 0, 2 * np.pi * min(1, laps - i))
        rust += split(q, np.hypot(*(q - light).T) > 0.42)
    rust += disc(light, 0.30)
    # --- horizon, orbiters
    ink += disc((0, 0), 2.0)
    for c in ends:
        ink += disc(c, DOT)
    # --- rest of the lap still to run, as single thin lines
    for r in TIMED[1:]:
        ink += [q for q in clear(arc(r, phi(r), 2 * np.pi)) if length([q]) > 1]
    # --- lap dial inside 6M: 24 ticks, long at the eighths reached by the timed orbiters
    for k in range(1, 24):
        a = 2 * np.pi * k / 24
        ink.append(P(np.array([5.25 if k % 6 == 0 else 5.6, 6.0 - 0.02]), a))
    # --- start line and scale bar: alternating blocks 2M long
    ink += [np.array([[2.0, 0], [6 - HALO, 0]]), np.array([[6 + HALO, 0], [X1, 0]])]
    ink += [np.array([[6 + HALO, -BAR], [X1, -BAR]])]
    for x in range(8, 27, 4):
        b = min(x + 2, X1)
        ink += [np.array([[x, y], [b, y]]) for y in -BAR * np.arange(1, 6) / 6]
        ink += [np.array([[e, -BAR], [e, 0]]) for e in (x, b)]
    ink += title("ONE LAP", 17.0, Y0 + 1.0, 2.6 * MM, 5.4 * MM)
    return {"layers": [("time lived", TEAL, teal), ("time lost", RUST, rust), ("hole, orbiters, dial", INK, ink)],
            "bounds": (X0, Y0, X1, Y1)}
