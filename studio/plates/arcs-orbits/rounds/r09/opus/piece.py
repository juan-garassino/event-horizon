"""ONE LAP, round 9. The lap is folded into eight pleats, one per eighth of the travellers' own time: each is dark at its
leading fold and opens until the next one. The orbital period doubles from orbit to orbit, and so new lines join at every orbit. Circular orbits about a Schwarzschild hole, released together from one start line and stopped
when the innermost stable orbit (6M) has closed exactly one lap. Exact physics (M = 1, far-away time t):
    angle run        phi(r)  = T r^(-3/2),            T = 2 pi 6^(3/2)
    own clock / far  dtau/dt = sqrt(1 - 3/r)          (zero at the photon orbit r = 3)
Every teal line is the start line itself at one reading of the travellers' own clocks: no outline is offset."""
from lens import *
from forms import *

INK, TEAL, RUST = "#1c1c1c", "#2f7480", "#b8552f"
X0, X1, Y0 = -18.26, 31.24, -15.35                     # hole at 0.382 of the sheet width
Y1 = Y0 + (X1 - X0) * 180 / 267
MM = (X1 - X0) / 267                                   # one millimetre in M
T = 2 * np.pi * 6 ** 1.5
TIMED = [6 * 2 ** (2 * k / 3) for k in range(4)]       # periods x1, x2, x4, x8 -> 1, 1/2, 1/4, 1/8 lap
JOINS = (0, 0, 1, 0, 2, 1)                          # the orbit on which each line of a pleat begins, from the leading fold back
FAN, FIRST = len(JOINS), 0.56                          # lines of a pleat; gap behind its leading fold, mm at the closest place
STEPS = 8                                              # time slices: eighths of the innermost lap
DOT, HALO, LIGHT = 0.85, 1.05, 0.42
d = 0.52 * MM
GAP = HALO - DOT                                       # one clear gap for bodies and for what passes behind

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


def steps(width, first, n):
    """n shares from 0 to 1 whose gaps start at `first` mm and widen by one constant ratio to fill `width` mm:
    dense at the leading edge, open at the trailing one."""
    from scipy.optimize import brentq
    f = lambda q: first * sum(q ** i for i in range(n - 1)) - width
    q = brentq(f, 1, 9) if f(1) < 0 else 1.0
    w = np.r_[0, np.cumsum(q ** np.arange(n - 1))]
    return w / w[-1]


def graded(near, far, first, n, curve):
    """n values from near to far, spaced by the closest approach (mm) of the curves they stand for."""
    width = apart(curve(near), curve(near + 0.02 * (far - near))) / 0.02
    return near + (far - near) * steps(width, first, n)


def beyond(q, other, gap):
    """The part of an orbit that stays a clear gap away from a strand it passes behind."""
    from scipy.spatial import cKDTree
    return [max(split(q, cKDTree(other).query(q)[0] > gap), key=len)]


def apart(a, b):
    from scipy.spatial import cKDTree
    return np.percentile(cKDTree(b).query(a[300:-300:20])[0], 3) / MM


def bead(c, big=False):
    """One filled dot; a big one marks an eighth of the innermost lap."""
    return [arc(R * MM, 0, 2 * np.pi, c) for R in ((1.10, 0.66, 0.27) if big else (0.40, 0.18))]


def disc(c, R, pitch):
    return [arc(q, 0, 2 * np.pi, c) for q in np.arange(R, 0.2 * MM, -pitch * MM)]


def clock(c, R, r, pitch=0.92):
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
    # The 6M stroke is a pair of lines. Over its lap the pair moves in by one line width, hidden at the body,
    # so it stands clear of the spiral that leaves inside and of the sweep that arrives outside.
    rim = lambda ang: 6 + d * (1 - (ang % (2 * np.pi)) / (2 * np.pi))
    out = lambda q, g=0.0: split(q, np.hypot(*q.T) >= rim(np.arctan2(q[:, 1], q[:, 0])) + g)
    # --- time lived: the start line at true readings of the own clocks, in eight pleats
    for k in range(STEPS):
        lead, trail = min((k + 1) / STEPS, 0.955), max(k / STEPS, 0.012)
        w = graded(lead, trail, FIRST, FAN + 1, lambda p: wound(p, 6, 24))[:-1]       # the next fold takes the last place
        for i, f in enumerate(w):
            r0 = TIMED[JOINS[i]] + (d / 2 if JOINS[i] else 0)
            for s in out(wound(f, r0, 24 - d / 2), GAP if f > 0.87 else 0): teal += clear(s)
    # --- time lost: from where each own clock stopped to where the body is. Strands thin out at the bodies.
    edge = wound(0, 6, 24, 0.0)
    for r0, r1, n, first in ((TIMED[1], TIMED[2], 9, 0.52), (TIMED[2], 24, 5, 0.60)):
        for v in graded(1.0, 0.0, first, n, lambda p: wound(0, r0, r1, p))[:-1]:
            q = wound(0, 6, r1, v); r = np.linspace(6, r1, len(q)); turn = phi(r) * (own(r) * (1 - v) + v)
            rust += clear(q[(turn <= phi(r0) - 0.06) & (turn >= phi(r1))], least=2)
    # its inner end is one closed crescent between the 6M orbit and the front, tapering to a point at the innermost body
    r = np.linspace(4.3, 13, 20000); ang = np.linspace(lived(TIMED[1]) - 0.1, 2 * np.pi, 6000)
    front, late = np.interp(-ang, -phi(r), r), np.interp(-ang, -lived(r), r)
    foot = 6 + GAP * (front - 6) / (front - 6 + GAP)
    inner = foot + np.logaddexp(0, (late - foot) / 0.22) * 0.22
    room = (front - inner) / MM; share = steps(room.max(), 0.75, 7)
    for w, least in zip(share[:-1], (0.0, 2.7, 1.4, 3.1, 1.8, 3.5)):         # strands leave in turn as the tip closes
        rust += clear(P(front - w * (front - inner), ang)[(ang > phi(TIMED[1]) + 0.06) & (room >= least)], least=4)
    # the trailing edge runs the whole length, crescent to outer body, as one line
    tail = edge[lived(np.linspace(6, 24, len(edge))) < ang[0]]
    rust += clear(np.vstack([P(inner, ang)[room >= 0.36][::-1], tail]), halo=HALO - 0.05, least=2)
    # --- inside 6M the same front winds on, to the light at 3M: 2.83 laps, all of its time lost; one join, on the ring
    light = P(3.0, phi(3.0))[0]; a = phi(3.0) % (2 * np.pi); ring = 3 + d / 2
    off = lambda q: split(q, np.hypot(*(q - light).T) > LIGHT + HALO - DOT)
    rust += [s for q in clear(wound(0, ring, 6, 1.0, 12000)) for s in off(q)]
    for o in (-.5, .5): rust += off(arc(3 + o * d, a, a + 2 * np.pi))
    rust += disc(light, LIGHT, 0.55)
    # --- the timed orbits: doubled while lived, passing behind the sweep with a clear gap; then beads for the way
    # still to go, one per 1/48 of the innermost lap and a big one at every eighth
    for j, r in enumerate(TIMED[1:3], 1):
        for o in (-.5, .5): ink += beyond(arc(r + o * d, 0, lived(r + o * d)), edge, GAP)
        turn = 48 * 2 ** j
        for i in range(48 + 1, turn):
            c = P(r, 2 * np.pi * i / turn)[0]
            if min(np.hypot(*(c - e)) for e in ends) > HALO: ink += bead(c, i % 6 == 0)
    turn = np.linspace(0, 2 * np.pi - 1e-6, 12000)
    ink += [q for o in (0, -1) for q in clear(P(rim(turn) + o * d, turn))]
    # --- start line and last orbit: one bent stroke, doubled
    for o in (0, 1):
        s = np.sqrt(HALO ** 2 - (o * d) ** 2); e = arc(24 + o * d, 0, phi(24.0)); e = e[e[:, 1] > -o * d]
        ink += clear(np.vstack([[[6 + s, -o * d], [24 + o * d, -o * d]], e]), halo=HALO - 1e-6)
    # --- hole and bodies
    ink += disc((0, 0), 2.0, 0.49)
    for c, r in zip(ends, TIMED):
        k, l = clock(c, DOT, r); ink += k; rust += l
    h = 3.6 * MM
    ink += title("ONE LAP", 24 + d - (6 - .65 * h) - .65 * h, -15.12, h, (6 - .65 * h) / 6)
    return {"layers": [("time lived", TEAL, teal), ("time lost", RUST, rust), ("hole, bodies, orbits", INK, ink)],
            "bounds": (X0, Y0, X1, Y1)}
