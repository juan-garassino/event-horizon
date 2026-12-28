"""ONE LAP, round 6. Circular orbits about a Schwarzschild hole, released together from one start line and stopped
when the innermost stable orbit (6M) has closed exactly one lap. Exact physics (M = 1, far-away time t):
    angle run        phi(r)  = T r^(-3/2),            T = 2 pi 6^(3/2)
    own clock / far  dtau/dt = sqrt(1 - 3/r)          (zero at the photon orbit r = 3)
Every line of the field is the start line itself at one reading of the travellers' own clocks: no outline is offset."""
from lens import *
from forms import *

INK, TEAL, RUST = "#1c1c1c", "#2f7480", "#b8552f"
X0, X1, Y0 = -18.26, 31.24, -15.26                     # hole at 0.382 of the sheet width
Y1 = Y0 + (X1 - X0) * 180 / 267
MM = (X1 - X0) / 267                                   # one millimetre in M
T = 2 * np.pi * 6 ** 1.5
TIMED = [6 * 2 ** (2 * k / 3) for k in range(4)]       # periods x1, x2, x4, x8 -> 1, 1/2, 1/4, 1/8 lap
STEPS = 8                                              # time slices: eighths of the innermost lap
DOT, HALO, LIGHT = 0.85, 1.05, 0.42
d = 0.52 * MM

phi = lambda r: T * r ** -1.5
own = lambda r: np.sqrt(np.clip(1 - 3 / r, 0, 1))
P = lambda r, a: np.column_stack([r * np.cos(a), r * np.sin(a)])
ends = [(r * np.cos(phi(r)), r * np.sin(phi(r))) for r in TIMED]


def arc(r, a, b, c=(0, 0)):
    return np.array(c) + P(r, np.linspace(a, b, max(int(abs(b - a) * r / 0.004), 3)))


def clear(q, halo=HALO, least=1.2):
    """A line meets a body on the socket circle that belongs to the body."""
    k = np.ones(len(q), bool)
    for c in ends:
        k &= np.hypot(*(q - c).T) > halo
    return [s for s in split(q, k) if length([s]) > least * MM]


def wound(f, r0, r1, v=None, n=3000):
    """The start line after the share f of the lap, by own clocks (v: share of the lost time added on top)."""
    r = np.linspace(r0, r1, n); o = own(r)
    return P(r, phi(r) * (f * o if v is None else o + v * (1 - o)))


def graded(near, far, first, ratio, hold, gap):
    """Values from near to far whose steps widen by `ratio` after the first `hold`: dense at the leading edge, open at the trailing one.
    gap(a, b): closest approach in mm of the two curves with values a and b."""
    scale = gap(near, near + 0.02 * (far - near)) / 0.02
    step = first * ratio ** np.maximum(np.arange(60) - hold, 0)
    n = max(np.searchsorted(np.cumsum(step), scale, side="right"), 1); w = np.r_[0, np.cumsum(step[:n])]
    return near + (far - near) * w / w[-1]


def apart(a, b):
    from scipy.spatial import cKDTree
    return np.percentile(cKDTree(b).query(a[300:-300:20])[0], 3) / MM


def bead(c):
    """One small filled dot."""
    return [arc(R * MM, 0, 2 * np.pi, c) for R in (0.40, 0.18)]


def disc(c, R, pitch):
    return [arc(q, 0, 2 * np.pi, c) for q in np.arange(R, 0.2 * MM, -pitch * MM)]


def clock(c, R, r, pitch=0.78):
    """Body at radius r: the disc is the elapsed far time, the rust sector its lost share 1 - sqrt(1 - 3/r),
    facing back along the orbit at the band the body has just drawn."""
    back = phi(r) - np.pi / 2; h = np.pi * (1 - own(r)); black, lost = [], []
    for q in np.arange(R, 0.5 * MM, -pitch * MM):
        g = 0.30 * MM / q
        black.append(arc(q, back + h + g, back - h - g + 2 * np.pi, c))
        if 2 * (h - g) * q > 0.5 * MM: lost.append(arc(q, back - h + g, back + h - g, c))
    return black, lost


GLYPH = {"O": [[(0, 0), (0, 1), (.7, 1), (.7, 0), (0, 0)]], "N": [[(0, 0), (0, 1), (.7, 0), (.7, 1)]],
         "E": [[(.62, 0), (0, 0), (0, 1), (.62, 1)], [(0, .52), (.5, .52)]], "L": [[(0, 1), (0, 0), (.62, 0)]],
         "A": [[(0, 0), (.38, 1), (.76, 0)], [(.13, .34), (.63, .34)]],
         "P": [[(0, 0), (0, 1), (.65, 1), (.65, .45), (0, .45)]]}


def title(s, x, y, h, step):
    return [np.array(g) * h + [x + i * step, y] for i, c in enumerate(s) if c != " " for g in GLYPH[c]]


def piece():
    teal, rust, ink = [], [], []
    lived = lambda r: phi(r) * own(r)
    # --- time lived: the wound chequerboard, one row per doubling of the period, one column per eighth of the lap
    low, high = [TIMED[0], TIMED[1] + d / 2, TIMED[2] + d / 2], [TIMED[1] - d / 2, TIMED[2] - d / 2, TIMED[3]]
    for b, (r0, r1) in enumerate(zip(low, high)):
        for k in range(STEPS):
            if (k + b) % 2 == 0: continue
            lead, trail = min((k + 1) / STEPS, 0.965), max(k / STEPS, 0.012)
            fs = graded(lead, trail, 0.53, 1.34, 5, lambda p, q: apart(wound(p, r0, r1), wound(q, r0, r1)))
            for f in fs: teal += clear(wound(f, r0, r1))
    # --- time lost: from where each own clock stopped to where the body is; the lines land on the 6M orbit
    for v in graded(1.0, 0.0, 0.52, 1.14, 6, lambda p, q: apart(wound(0, 6, 24, p), wound(0, 6, 24, q))):
        rust += clear(wound(0, 6, 24, v), least=4)
    # --- inside 6M the same front winds on, to the light at 3M: 2.83 laps, all of its time lost
    light = P(3.0, phi(3.0))[0]; a = phi(3.0) % (2 * np.pi); ring = 3 + d / 2
    off = lambda q: split(q, np.hypot(*(q - light).T) > LIGHT + HALO - DOT)
    for v in (1.0, 0.91):
        for q in clear(wound(0, ring, 6 - d, v, 12000)): rust += off(q)
    for o in (-.5, .5): rust += off(arc(3 + o * d, a, a + 2 * np.pi))
    rust += disc(light, LIGHT, 0.55)
    # --- the timed orbits: doubled while lived; then beads, one per 1/48 of the innermost lap, for the way still to go
    for j, r in enumerate(TIMED[1:3], 1):
        for o in (-.5, .5): ink += arc(r + o * d, 0, lived(r + o * d)),
        turn = 48 * 2 ** j
        for i in range(48 + 1, turn):
            c = P(r, 2 * np.pi * i / turn)[0]
            if min(np.hypot(*(c - e)) for e in ends) > HALO: ink += bead(c)
    ink += [q for o in (0, -1) for q in clear(arc(6 + o * d, 0, 2 * np.pi))]
    # --- start line and last orbit: one bent stroke, doubled
    for o in (0, 1):
        s = np.sqrt(HALO ** 2 - (o * d) ** 2); e = arc(24 + o * d, 0, phi(24.0)); e = e[e[:, 1] > -o * d]
        ink += clear(np.vstack([[[6 + s, -o * d], [24 + o * d, -o * d]], e]), halo=HALO - 1e-6)
    # --- hole and bodies
    ink += disc((0, 0), 2.0, 0.50)
    for c, r in zip(ends, TIMED):
        k, l = clock(c, DOT, r); ink += k; rust += l
    h = 3.6 * MM
    ink += title("ONE LAP", 24 + d - (6 - .65 * h) - .65 * h, -15.12, h, (6 - .65 * h) / 6)
    return {"layers": [("time lived", TEAL, teal), ("time lost", RUST, rust), ("hole, bodies, orbits", INK, ink)],
            "bounds": (X0, Y0, X1, Y1)}
