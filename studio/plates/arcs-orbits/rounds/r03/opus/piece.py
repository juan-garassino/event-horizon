"""ONE LAP, round 3. Circular orbits about a Schwarzschild hole, released together from one start line and stopped
when the innermost stable orbit (6M) has closed exactly one lap. Exact physics (M = 1, far-away time t):
    angle run        phi(r)  = T r^(-3/2),            T = 2 pi 6^(3/2)
    own clock / far  dtau/dt = sqrt(1 - 3/r)          (zero at the photon orbit r = 3)
Every body is a disc of the same far time: black is what its clock lived, rust is what it lost."""
from lens import *
from forms import *
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree

INK, TEAL, RUST = "#1c1c1c", "#2f7480", "#b8552f"
X0, X1, Y0 = -15.5, 34.0, -15.12
Y1 = Y0 + (X1 - X0) * 180 / 267
MM = (X1 - X0) / 267                                   # one millimetre in M
T = 2 * np.pi * 6 ** 1.5
TIMED = [6 * 2 ** (2 * k / 3) for k in range(4)]       # periods x1, x2, x4, x8 -> 1, 1/2, 1/4, 1/8 lap
TRACKS = 32                                            # tracks per doubling of the period
RUNG = 0.58                                            # mm between the rungs that fill the horn of lost time
DOT, HALO, BAR = 1.1, 1.45, 1.0                        # HALO spans the whole band at every body
LIGHT = 0.5
GAP = 0.47 * MM                                        # rungs stop this far inside the drawn outline: no stacked ink
d = 0.52 * MM

phi = lambda r: T * r ** -1.5
own = lambda r: np.sqrt(1 - 3 / r)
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


def disc(c, R, pitch):
    return [arc(q, 0, 2 * np.pi, c) for q in np.arange(R, 0.2 * MM, -pitch * MM)]


def clock(c, R, r, pitch=0.68):
    """Body at radius r: the disc is the elapsed far time, the rust sector its lost share 1 - sqrt(1 - 3/r).
    The sector faces back along the orbit, at the band the body has just drawn."""
    back = phi(r) - np.pi / 2; h = np.pi * (1 - own(r)); black, lost = [], []
    for q in np.arange(R, 0.5 * MM, -pitch * MM):
        g = 0.30 * MM / q                              # hairline of paper on each side of the two radii
        black.append(arc(q, back + h + g, back - h - g + 2 * np.pi, c))
        if 2 * (h - g) * q > 0.5 * MM:
            lost.append(arc(q, back - h + g, back + h - g, c))
    return black, lost


GLYPH = {"O": [[(0, 0), (0, 1), (.7, 1), (.7, 0), (0, 0)]], "N": [[(0, 0), (0, 1), (.7, 0), (.7, 1)]],
         "E": [[(.62, 0), (0, 0), (0, 1), (.62, 1)], [(0, .52), (.5, .52)]], "L": [[(0, 1), (0, 0), (.62, 0)]],
         "A": [[(0, 0), (.38, 1), (.76, 0)], [(.13, .34), (.63, .34)]],
         "P": [[(0, 0), (0, 1), (.65, 1), (.65, .45), (0, .45)]]}


def title(s, x, y, h, step):
    return [np.array(g) * h + [x + i * step, y] for i, c in enumerate(s) if c != " " for g in GLYPH[c]]


def horn():
    """Time lost: three closed cells between the front phi(r) and the lived curve (then the 6M orbit), each ended by
    the socket circles of two bodies. The rungs of a cell start as one socket arc, turn square to the front, and
    finish as the other socket arc, so the fill belongs to its outline. Returns (outlines, rungs)."""
    rr = np.linspace(6, 24, 40000); F = P(rr, phi(rr))
    lived = P(rr[::-1], (phi(rr) * own(rr))[::-1])
    I = np.vstack([lived, arc(6, phi(6.) * own(6.), 2 * np.pi)[1:]])[::-1]     # same sense as F, 6M body outward
    run = lambda q: np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
    at = lambda q, s, u: np.column_stack([np.interp(u, s, q[:, 0]), np.interp(u, s, q[:, 1])])
    cells = lambda q: [c for c in split(q, np.all([np.hypot(*(q - c).T) > HALO for c in ends], 0)) if length([c]) > 1.5]
    outline, fill = [], []; v = np.linspace(0, 1, 200)
    for k, (f, g) in enumerate(zip(cells(F), cells(I))):
        def socket(c, p, q):                           # the socket arc from the front corner to the inner corner
            a, b = (np.arctan2(*(z - c)[::-1]) for z in (p, q))
            return arc(HALO, a, a + np.angle(np.exp(1j * (b - a))), c)
        A, B = socket(ends[k], f[0], g[0]), socket(ends[k + 1], f[-1], g[-1])
        outline.append(np.vstack([f, B[1:], g[::-1][1:], A[::-1][1:]]))
        sf, sg = run(f), run(g); u = np.linspace(0, sf[-1], 3000); base = at(f, sf, u)
        tree = cKDTree(g); foot = np.maximum.accumulate(sg[tree.query(base)[1]])                 # nearest inner point
        foot = gaussian_filter1d(foot, 0.9 / u[1], mode="nearest")          # eased over the corner at the 6M orbit
        ea, eb = np.exp(-u / 1.1), np.exp(-(sf[-1] - u) / 1.1)
        foot = np.maximum.accumulate(np.clip(foot - foot[0] * ea + (sg[-1] - foot[-1]) * eb, 0, sg[-1]))
        tip = at(g, sg, foot)
        bow = lambda e: at(e, run(e), v * run(e)[-1]) - (e[0] + v[:, None] * (e[-1] - e[0]))
        rung = lambda i: base[i] + v[:, None] * (tip[i] - base[i]) + ea[i] * bow(A) + eb[i] * bow(B)
        mid = run(np.array([rung(i)[100] for i in range(len(u))]))
        edge = cKDTree(outline[-1]); n = int(round(mid[-1] / (RUNG * MM)))
        for j, m in enumerate(np.linspace(0, mid[-1], n + 1)[1:-1]):
            q = rung(min(np.searchsorted(mid, m), len(u) - 1))
            fill += [z[::-1] if j % 2 else z for z in split(q, edge.query(q)[0] > GAP) if length([z]) > 0.5 * MM]
    return outline, fill


def piece():
    teal, rust, ink = [], [], []
    # --- time lived: equal numbers of tracks in every doubling of the period, so the tone opens outward in steps
    for a, b in zip(TIMED[:3], TIMED[1:]):
        for r in np.linspace(a + d, b - (d if b < 24 else 2 * d), TRACKS)[1:-1]:
            teal += clear(arc(r, 0, phi(r) * own(r)))
    # --- time lost: the horn between what each clock lived and where each body is
    outline, fill = horn(); rust += fill
    for o in outline:                                  # the 6M orbit is its own edge: one black line, not two inks
        rust += [q for q in split(o, np.hypot(*o.T) > 6.003) if length([q]) > 0.3 * MM]
    # --- the timed tracks: bold while lived; they end where the lost time begins
    for r, off in zip(TIMED, ((0, 1), (-1, 0, 1), (-1, 0, 1), (-2, -1, 0))):
        for o in off:
            q = r + o * d
            ink += clear(arc(q, 0, phi(q) * own(q)))
    ink += clear(arc(6, phi(6.) * own(6.), 2 * np.pi))
    # --- still to run: the rest of the 9.5M and 15.1M laps, passing behind the bar
    for r, a in zip(TIMED[1:3], (np.pi, np.pi / 2)):
        ink += clear(arc(r, a, 2 * np.pi - np.arcsin(BAR / r)))
    # --- light at 3M: all of its time is lost, so the body is all rust
    light = P(3.0, phi(3.0))[0]; a = phi(3.0) % (2 * np.pi)
    for o in (-.26 * MM, .26 * MM):
        q = arc(3 + o, a, a + 2 * np.pi)
        rust += split(q, np.hypot(*(q - light).T) > LIGHT + HALO - DOT)
    rust += disc(light, LIGHT, 0.55)
    # --- hole and bodies
    ink += disc((0, 0), 2.0, 0.50)
    for c, r in zip(ends, TIMED):
        k, l = clock(c, DOT, r); ink += k; rust += l
    # --- eighths of a lap on the empty ring
    for k in range(1, 8):
        ink.append(P(np.array([5.1 if k % 2 == 0 else 5.55, 6.0]), 2 * np.pi * k / 8))
    # --- start line and scale: solid blocks 2M long, 6M to 34M, socketed on the first body
    ink.append(np.array([[2.0, 0], [6 - HALO, 0]]))
    s = arc(HALO, 0, -np.arcsin(BAR / HALO), ends[0])
    ink.append(np.vstack([s, [[X1, -BAR], [X1, 0], s[0]]]))
    for x in range(8, 34, 4):
        n = int(BAR / (0.55 * MM))
        ink += [np.array([[x, y], [x + 2, y]][::1 if i % 2 else -1]) for i, y in enumerate(np.linspace(0, -BAR, n + 1)[1:-1])]
        ink += [np.array([[e, -BAR], [e, 0]]) for e in (x, x + 2) if e < X1]
    h = 3.6 * MM
    ink += title("ONE LAP", 28, -15.12, h, (6 - .65 * h) / 6)
    return {"layers": [("time lived", TEAL, teal), ("time lost", RUST, rust), ("hole, bodies, scale", INK, ink)],
            "bounds": (X0, Y0, X1, Y1)}
