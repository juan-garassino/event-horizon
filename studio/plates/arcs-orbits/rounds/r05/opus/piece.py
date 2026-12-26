"""ONE LAP, round 5. Circular orbits about a Schwarzschild hole, released together from one start line and stopped
when the innermost stable orbit (6M) has closed exactly one lap. Exact physics (M = 1, far-away time t):
    angle run        phi(r)  = T r^(-3/2),            T = 2 pi 6^(3/2)
    own clock / far  dtau/dt = sqrt(1 - 3/r)          (zero at the photon orbit r = 3)
Each teal blade is one eighth of a shift read on the orbiters' OWN clocks, phi = f T r^(-3/2) sqrt(1 - 3/r) with f
between k/8 and (k+1)/8, from the first orbit to the last. A straight spoke at the start; the orbital law winds it.
Rust carries on from the last reading to where the bodies really are. Every solid is filled
with closed loops of its own family of curves, turned where the form ends: no hatch, no clipping."""
from lens import *
from forms import *
from scipy.spatial import cKDTree

INK, TEAL, RUST = "#1c1c1c", "#2f7480", "#b8552f"
X0, X1, Y0 = -18.26, 31.24, -15.12                     # hole at 0.382 of the sheet width
Y1 = Y0 + (X1 - X0) * 180 / 267
MM = (X1 - X0) / 267                                   # one millimetre in M
T = 2 * np.pi * 6 ** 1.5
TIMED = [6 * 2 ** (2 * k / 3) for k in range(4)]       # periods x1, x2, x4, x8 -> 1, 1/2, 1/4, 1/8 lap
STEPS, BLADES = 8, (1, 3, 5, 7)                        # alternate eighths of the clocks' reading
PITCH = (0.54, 0.62, 0.72)                             # teal, mm, by row: one row per doubling of the period
DOT, HALO, LIGHT = 1.1, 1.45, 0.5
d = 0.52 * MM

phi = lambda r: T * r ** -1.5
own = lambda r: np.sqrt(np.clip(1 - 3 / r, 0, 1))
lived = lambda r: phi(r) * own(r)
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


def width(a, b):
    """Typical and least distance in mm between two neighbouring curves."""
    g = cKDTree(b).query(a[::20])[0] / MM
    return np.median(g), np.percentile(g, 10)


def cell(k, b):
    """One blade between two timed orbits: nested loops whose long sides are readings of the orbiters' own clocks and
    whose ends run along the orbits. The two sides close in together, so no seam and no hollow is left."""
    r0, r1 = TIMED[b], TIMED[b + 1]; f0, f1 = k / STEPS, min((k + 1) / STEPS, 0.945)
    lo, hi = r0 + (0.55 if b == 0 else 0.82) * MM, r1 - (0.82 if b < 2 else 0.55) * MM
    line = lambda f, e=0: (lambda r: P(r, f * lived(r)))(np.linspace(lo + e, hi - e, 5000))
    w, _ = width(line(f0), line(f1)); n = max(int(round((w / PITCH[b] + 1) / 2)), 1)
    while n > 1 and width(line(f0), line(f0 + (f1 - f0) / (2 * n - 1)))[1] < 0.47 or \
          n > 1 and width(line(f1), line(f1 - (f1 - f0) / (2 * n - 1)))[1] < 0.47: n -= 1
    out = []
    for j in range(n):
        u = (f1 - f0) * j / (2 * n - 1); e = j * PITCH[b] * MM; a, z, x, y = f0 + u, f1 - u, lo + e, hi - e
        if y - x < 2 * MM: break
        out.append(np.vstack([line(z, e), arc(y, z * lived(y), a * lived(y))[1:], line(a, e)[::-1][1:],
                              arc(x, a * lived(x), z * lived(x))[1:]]))
    return out


def horn(k, n):
    """Time lost between body k and body k + 1: nested loops along curves of equal share of the lost time, turned on
    circles about the bodies. In the first cell the curves all rise from the 6M orbit itself."""
    out = []; rr = np.linspace(6 + 0.35 * MM if k == 0 else TIMED[k] * 0.8, TIMED[k + 1] * 1.2, 30000)
    mid = np.searchsorted(rr, (TIMED[k] + TIMED[k + 1]) / 2); bow = 1.2 if k == 0 else 1.0
    def strand(v, R):
        q = P(rr, lived(rr) + v ** bow * (phi(rr) - lived(rr)))
        free = np.all([np.hypot(*(q - c).T) > R for c in ends], 0)
        return next(q[a:b] for a, b in runs(free) if a <= mid < b)
    for i in range(n):
        R = HALO + i * 0.5 * MM; v = i / (2 * n - 1); o, q = strand(1 - v, R), strand(v, R)
        def turn(c, a, b):
            x, y = (np.arctan2(*(z - c)[::-1]) for z in (a, b))
            return arc(R, x, x + np.angle(np.exp(1j * (y - x))), c)
        loop = [o, turn(ends[k + 1], o[-1], q[-1]), q[::-1]]
        out.append(np.vstack(loop if k == 0 else loop + [turn(ends[k], q[0], o[0])]))
    return out


def rings(c, R, pitch, least=0.2):
    return [arc(q, 0, 2 * np.pi, c) for q in np.arange(R, least * MM, -pitch * MM)]


def clock(c, R, r, pitch=0.9):
    """Body at radius r: the disc is the elapsed far time, the rust sector its lost share 1 - sqrt(1 - 3/r),
    facing back along the orbit at the band the body has just drawn."""
    back = phi(r) - np.pi / 2; h = np.pi * (1 - own(r)); black, lost = [], []
    for q in np.arange(R, 0.5 * MM, -pitch * MM):
        g = 0.32 * MM / q
        black.append(arc(q, back + h + g, back - h - g + 2 * np.pi, c))
    for q in np.arange(R, 0.5 * MM, -0.5 * MM):
        g = 0.32 * MM / q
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
    for k in BLADES:
        for b in range(3): teal += cell(k, b)
    for k, n in enumerate((7, 6, 5)): rust += horn(k, n)
    # --- the timed orbits: bold while lived, up to the band; then thin and whole for the rest of the lap
    edge = cKDTree(P(np.linspace(6, 24, 40000), lived(np.linspace(6, 24, 40000))))
    for r in TIMED[1:3]:
        for o in (-.5, .5):
            q = arc(r + o * d, 0, lived(r + o * d)); ink += split(q, edge.query(q)[0] > 1.0 * MM)
        ink += clear(arc(r, phi(r), 2 * np.pi))
    ink += [q for o in (0, -1) for q in clear(arc(6 + o * d, 0, 2 * np.pi))]
    # --- start line and last orbit: one bent stroke, doubled
    for o in (0, 1):
        s = np.sqrt(HALO ** 2 - (o * d) ** 2); e = arc(24 + o * d, 0, phi(24.0)); e = e[e[:, 1] > -o * d]
        ink += clear(np.vstack([[[6 + s, -o * d], [24 + o * d, -o * d]], e]), halo=HALO - 1e-6)
    # --- light at 3M: all of its time is lost, so the body is all rust
    light = P(3.0, phi(3.0))[0]; a = phi(3.0) % (2 * np.pi)
    for o in (-.5, .5):
        q = arc(3 + o * d, a, a + 2 * np.pi)
        rust += split(q, np.hypot(*(q - light).T) > LIGHT + HALO - DOT)
    rust += rings(light, LIGHT, 0.5)
    # --- hole and bodies
    ink += rings((0, 0), 2.0, 0.49)
    for c, r in zip(ends, TIMED):
        k, l = clock(c, DOT, r); ink += k; rust += l
    h = 3.6 * MM
    ink += title("ONE LAP", 24 + d - (6 - .65 * h) - .65 * h, -15.12, h, (6 - .65 * h) / 6)
    return {"layers": [("time lived", TEAL, teal), ("time lost", RUST, rust), ("hole, bodies, orbits", INK, ink)],
            "bounds": (X0, Y0, X1, Y1)}
