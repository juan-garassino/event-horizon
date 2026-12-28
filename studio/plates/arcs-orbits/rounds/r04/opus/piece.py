"""ONE LAP, round 4. Circular orbits about a Schwarzschild hole, released together from one start line and stopped
when the innermost stable orbit (6M) has closed exactly one lap. Exact physics (M = 1, far-away time t):
    angle run        phi(r)  = T r^(-3/2),            T = 2 pi 6^(3/2)
    own clock / far  dtau/dt = sqrt(1 - 3/r)          (zero at the photon orbit r = 3)
The field is a chequerboard laid on the orbits: columns are eighths of the lap, rows are doublings of the period.
It starts square on the start line and the hole's own rotation law winds it into blades. Every solid is filled with
its own outline; no straight hatch, no clipping."""
from lens import *
from forms import *
from contourpy import contour_generator
from scipy.spatial import cKDTree
from scipy.ndimage import distance_transform_edt, gaussian_filter, label

INK, TEAL, RUST = "#1c1c1c", "#2f7480", "#b8552f"
X0, X1, Y0 = -18.26, 31.24, -15.12                     # hole at 0.382 of the sheet width
Y1 = Y0 + (X1 - X0) * 180 / 267
MM = (X1 - X0) / 267                                   # one millimetre in M
T = 2 * np.pi * 6 ** 1.5
TIMED = [6 * 2 ** (2 * k / 3) for k in range(4)]       # periods x1, x2, x4, x8 -> 1, 1/2, 1/4, 1/8 lap
STEPS = 8                                              # time slices: eighths of the innermost lap
PITCH = (0.48, 0.52, 0.56)                             # closest approach of two loops, mm, by row
DOT, HALO, LIGHT = 1.1, 1.45, 0.5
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


def solid(inside, box, pitch, edge, soft=0.0, sharp=None, h=0.05):
    """Nested closed loops inside the form inside(r, a, x, y): the first `edge` mm in, then every `pitch` mm.
    soft: corner radius in mm (nothing thinner than 2 soft survives, except where sharp() is true)."""
    x0, y0, x1, y1 = box; g = h * MM; pad = 3 * MM
    xs, ys = np.arange(x0 - pad, x1 + pad, g), np.arange(y0 - pad, y1 + pad, g)
    X, Y = np.meshgrid(xs, ys); R = np.hypot(X, Y); A = np.mod(np.arctan2(Y, X), 2 * np.pi)
    m = inside(np.maximum(R, 1e-6), A)
    for c in ends: m &= np.hypot(X - c[0], Y - c[1]) > HALO
    if soft:
        core = distance_transform_edt(m) * h > soft
        o = distance_transform_edt(~core) * h < soft
        m = o | (m & sharp(R, A)) if sharp else o
    D = gaussian_filter((distance_transform_edt(m) - distance_transform_edt(~m)) * h, 2.0)
    out = []; parts, n = label(D > 0.5 * edge)
    for j in range(1, n + 1):                          # the pitch is eased so the loops close evenly on the spine
        E = np.where(parts == j, D, 0.0); depth = E.max() - edge
        if depth <= 0: continue
        step = depth / (max(round(depth / pitch - 0.5), 0) + 0.5); gen = contour_generator(xs, ys, E)
        for c in (c for lev in np.arange(edge, E.max() - 0.4 * step, step) for c in gen.lines(lev)):
            a = abs(np.sum(c[:-1, 0] * c[1:, 1] - c[1:, 0] * c[:-1, 1])) / 2; L = length([c])
            if L > 2.5 * MM and 2 * a / L > 0.42 * MM: out.append(c)
    return out


def blade(r0, r1, f0, f1, least):
    """One square of the board, filled with nested loops round its own centre. The loops are rounded squares in
    (radius, elapsed time) carried along by the orbital law, so the shear that bends the square bends its fill."""
    t = np.linspace(0, 2 * np.pi, 40001); pad = 0.80 * MM
    def loop(s):
        p = 2 / (2.4 + 5.6 * s ** 2)                   # squarer at the edge, elliptical at the core
        u, v = (np.sign(w) * np.abs(w) ** p * s for w in (np.cos(t), np.sin(t)))
        R = (r0 + r1) / 2 + u * ((r1 - r0) / 2 - pad)
        q = P(R, phi(R) * own(R) * ((f0 + f1) / 2 + v * (f1 - f0) / 2))
        w = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; g = np.linspace(0, w[-1], int(w[-1] / 0.02) + 8)
        return np.column_stack([np.interp(g, w, q[:, 0]), np.interp(g, w, q[:, 1])])
    for n in range(24, 1, -1):
        loops = [loop(1 - i / n) for i in range(n)]
        if min(np.percentile(cKDTree(b).query(a)[0], 10) for a, b in zip(loops, loops[1:])) >= least * MM: break
    return loops


def band(k, n=5):
    """Time lost between body k and body k + 1: nested loops along curves of equal share of the lost time, each
    turned round on a circle about the body it meets."""
    out = []; rr = np.linspace(TIMED[k] * 0.8, TIMED[k + 1] * 1.2, 9000)
    mid = np.searchsorted(rr, (TIMED[k] + TIMED[k + 1]) / 2)
    for i in range(n):
        def strand(v):
            q = P(rr, phi(rr) * (own(rr) + v * (1 - own(rr)))); R = HALO + (i - 0.3) * 0.52 * MM
            free = np.all([np.hypot(*(q - c).T) > R for c in ends], 0)
            return next(q[a:b] for a, b in runs(free) if a <= mid < b), R
        v = (i + 0.35) / (2 * n - 0.3); (o, R), (q, _) = strand(1 - v), strand(v)
        def turn(c, a, b):
            x, y = (np.arctan2(*(z - c)[::-1]) for z in (a, b))
            return arc(R, x, x + np.angle(np.exp(1j * (y - x))), c)
        out.append(np.vstack([o, turn(ends[k + 1], o[-1], q[-1]), q[::-1], turn(ends[k], q[0], o[0])]))
    return out


def disc(c, R, pitch):
    return [arc(q, 0, 2 * np.pi, c) for q in np.arange(R, 0.2 * MM, -pitch * MM)]


def clock(c, R, r, pitch=0.68):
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
    for b, (r0, r1) in enumerate(zip(TIMED[:3], TIMED[1:])):
        for k in range(STEPS):
            if (k + b) % 2 == 0: continue
            teal += blade(r0, r1, max(k / STEPS, 0.010), min((k + 1) / STEPS, 0.955), PITCH[b])   # paper at the line and the horn
    # --- time lost: the horn between what each clock lived and where its body is
    rr = np.linspace(6, TIMED[1], 4000); F = P(rr, phi(rr))
    rust += solid(lambda R, A: (R > 6) & (R < TIMED[1]) & (A > lived(R)) & (A < phi(R)), (*F.min(0), *F.max(0)), 0.52, 0.55,
                  soft=0.9, sharp=lambda R, A: (R < 7.5) & (A > 5.0))
    rust += band(1) + band(2)
    # --- the timed orbits: bold while lived, then thin and whole for the rest of the lap
    for r in TIMED[1:3]:
        for o in (-.5, .5): ink += clear(arc(r + o * d, 0, lived(r + o * d)))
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
    rust += disc(light, LIGHT, 0.55)
    # --- hole and bodies
    ink += disc((0, 0), 2.0, 0.50)
    for c, r in zip(ends, TIMED):
        k, l = clock(c, DOT, r); ink += k; rust += l
    h = 3.6 * MM
    ink += title("ONE LAP", 24 + d - (6 - .65 * h) - .65 * h, -15.12, h, (6 - .65 * h) / 6)
    return {"layers": [("time lived", TEAL, teal), ("time lost", RUST, rust), ("hole, bodies, orbits", INK, ink)],
            "bounds": (X0, Y0, X1, Y1)}
