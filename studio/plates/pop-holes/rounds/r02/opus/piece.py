"""POP HOLES r02: a comic page. One hole, six tilts, read left to right: 0, 20, 40, 60 / 70, 80 degrees.
Every panel frames it differently, and the last disk breaks out of its panel. World units = mm on 267 x 180.

RED   = the flat disk (6M to 12M) as straight light would print it. Nothing else is red.
BLUE  = bent light: Ben-Day dots where the image leaves the flat disk (size = observed flux), and the ghost image.
BLACK = outline of the disk as it arrives (exact isoradials 6M, 12M), the shadow (3 sqrt 3 M), night, frames."""
from lens import *
from forms import *
from scipy.interpolate import LinearNDInterpolator

R0, R1, PITCH, FAT = 6.0, 12.0, 0.55, 0.47
W0, H0, G = 267.0, 180.0, 2.0                      # sheet, half gutter
_x, _w = np.polynomial.legendre.leggauss(400)
RAY = {}


def ray_table(r):
    """Exact Schwarzschild angle psi(b) swept from the far camera to radius r, along the whole path: first the
    rays that meet r before periastron, then those that meet it after. Monotone, so b(psi) is an interpolation."""
    if r in RAY: return RAY[r]
    ur = 1 / r; bmax = r / np.sqrt(1 - 2 / r)
    s = (_x + 1) / 2; w = _w / 2
    def before(b):                                 # u = ur (1 - s^2) removes the turning-point root
        u = ur * (1 - s * s)
        return np.sum(w * 2 * ur * s / np.sqrt(np.maximum(1 / b**2 - u * u + 2 * u**3, 1e-300)))
    def full(b):                                   # camera to periastron: u = up (1 - s^2), root factored out
        P = 2 * b / np.sqrt(3) * np.cos(np.arccos(-BC / b) / 3); up = 1 / P
        u = up * (1 - s * s)
        q = (up + u) - 2 * (up * up + up * u + u * u)             # f(u) = (up - u) q(u)
        return np.sum(w * 2 * np.sqrt(up) / np.sqrt(q))
    k = np.linspace(0, 1, 500)
    b1 = bmax * np.sin(np.pi / 2 * k[1:-1]); p1 = [before(b) for b in b1]
    f = np.r_[1 - np.linspace(0, 0.7, 400)**2, np.geomspace(0.5, 1e-7, 400)]; b2 = BC + (bmax - BC) * f; p2 = [2 * full(b) - before(b) for b in b2]
    b = np.r_[0, b1, b2]; p = np.r_[0, p1, p2]
    o = np.argsort(p); RAY[r] = (p[o], b[o]); return RAY[r]


def iso(r, inc, n=0, N=2400):
    """Isoradial of order n in units of M; camera looks from below the page's lower edge."""
    a = np.linspace(0, 2 * np.pi, N + 1); i = np.radians(inc)
    ca = np.cos(a if n == 0 else a + np.pi)
    g = np.arccos(np.clip(np.sin(i) * ca / np.sqrt(np.sin(i)**2 * ca**2 + np.cos(i)**2), -1, 1))
    b = np.interp(g if n == 0 else 2 * np.pi - g, *ray_table(r))
    return np.column_stack([b * np.sin(a), -b * np.cos(a)])


def flat(r, inc, N=1200):
    a = np.linspace(0, 2 * np.pi, N + 1)
    return np.column_stack([r * np.cos(a), r * np.sin(a) * np.cos(np.radians(inc))])


def cut(p, ok, step=0.06, least=1.0):
    """Keep the parts of a curve where ok(points) holds; sampled at 0.06 mm so every cut is exact to the pen."""
    q = densify(np.asarray(p, float), step); k = ok(q); out = [q[a:b] for a, b in runs(k)]
    if len(out) > 1 and k[0] and k[-1] and np.hypot(*(q[0] - q[-1])) < 0.01: out = [np.vstack([out[-1], out[0][1:]])] + out[1:-1]
    return [o for o in out if (len(o) - 1) * step > least]


def parallel(p, d):
    """Closed curve moved d mm along its inward normal (d < 0 outward)."""
    t = (np.roll(p[:-1], -1, 0) - np.roll(p[:-1], 1, 0)); t /= np.hypot(*t.T)[:, None]
    q = p[:-1] + d * np.column_stack([-t[:, 1], t[:, 0]]); return np.vstack([q, q[:1]])


def lines(box, spacing, angle):
    x0, y0, x1, y1 = box; c = np.array([(x0 + x1) / 2, (y0 + y1) / 2]); L = np.hypot(x1 - x0, y1 - y0) / 2
    a = np.radians(angle); u = np.array([np.cos(a), np.sin(a)]); v = np.array([-u[1], u[0]])
    return [np.array([c + k * v - L * u, c + k * v + L * u])[::(-1)**j] for j, k in enumerate(np.arange(-L, L, spacing))]


def dot(c, r):
    """Solid Ben-Day dot in one stroke: full rings 0.46 mm apart from the exact rim inwards, joined by short slides."""
    out = []; a = 0.7
    for q in np.arange(r, 0.15, -0.46):
        t = np.linspace(a, a + 2 * np.pi, 49); out.append(q * np.column_stack([np.cos(t), np.sin(t)])); a += 0.7
    return np.vstack(out) + c


def serpentine(rows, reach):
    """Join hatch lines row by row where one ends within reach mm of the next one's start: fewer lifts, closed edges."""
    done, live = [], []
    for row in rows:
        new = []
        for q in row:
            best = min(((np.hypot(*(c[-1][-1] - p[0])), i, p) for i, c in enumerate(live) for p in (q, q[::-1])), key=lambda t: t[0], default=None)
            if best and best[0] < reach: c = live.pop(best[1]); c.append(best[2]); new.append(c)
            else: new.append([q])
        done += live; live = new
    return [np.vstack(c) for c in done + live]


def away(strokes, gap):
    """Test: farther than gap mm from every given stroke (the knock-out around ink already placed)."""
    if not strokes: return lambda p: np.ones(len(p), bool)
    t = cKDTree(np.vstack([densify(q, 0.12) for q in strokes]))
    return lambda p: ~np.isfinite(t.query(p, distance_upper_bound=gap)[0])


def rect(B, m=0.0):
    return lambda p: (p[:, 0] >= B[0] + m) & (p[:, 0] <= B[2] - m) & (p[:, 1] >= B[1] + m) & (p[:, 1] <= B[3] - m)


def frame(B, hide=None):
    x0, y0, x1, y1 = B; out = []
    for j in range(3):
        d = FAT * j; q = np.array([[x0 + d, y0 + d], [x1 - d, y0 + d], [x1 - d, y1 - d], [x0 + d, y1 - d], [x0 + d, y0 + d]])
        out += cut(q, lambda p: np.ones(len(p), bool) if hide is None else ~hide.contains_points(p))
    return out


SIZES = {5.0: (0.8, 1.4, 1.95), 3.9: (0.65, 1.05, 1.5)}            # dot radii in mm for each lattice pitch


def panel(box, inc, centre, k, fat=4, dots=3.9, ghost=5, out=None, above=None, night=False):
    """One print of the hole, k mm per M, seen through box. out: larger window for a disk that breaks out.
    above: outline of a disk of another panel that lies on top. night: black ground, the shadow is bare paper."""
    c = np.array(centre, float); mm = lambda p: p * k + c; N = 7200 if out else 3600
    halo = None if above is None else MPath(parallel(above, -1.6))
    clear = lambda p: np.ones(len(p), bool) if halo is None else ~halo.contains_points(p)
    win = rect(out or box, 1.45); room = rect(box, 1.45); ghosted = rect(box, 1.45)
    I0, I1, F0, F1, G1 = (mm(q) for q in (iso(R0, inc, N=N), iso(R1, inc, N=N), flat(R0, inc), flat(R1, inc), iso(R1, inc, 1)))
    M = {n: MPath(p) for n, p in dict(I0=I0, I1=I1, F0=F0, F1=F1).items()}
    rs = BC * k; rad = lambda p: np.hypot(*(p - c).T)
    disk = lambda p: M["I1"].contains_points(p) & ~M["I0"].contains_points(p)
    flatd = lambda p: M["F1"].contains_points(p) & ~M["F0"].contains_points(p)
    see = lambda p: win(p) & clear(p); back = lambda p: room(p) & clear(p) & ~disk(p)
    black, red, blue = [], [], []

    # BLACK contours: exact edge first, further passes towards the inside of the disk
    for j in range(1 if night else fat): black += cut(parallel(I0, -FAT * j), see) + cut(parallel(I1, FAT * j), see)
    contours = list(black); off = away(contours, 1.1 if night else 0.55)
    # BLUE ghost: order-1 isoradials, 12M first, then inwards while they stay a pen apart; over the top they merge
    kept = list(contours); lid = lambda p: ~M["I1"].contains_points(p)      # in the opening only the 12M edge
    for r in np.linspace(R1, R0, ghost):
        g = cut(mm(iso(r, inc, 1)), lambda p, t=away(kept, 0.5 if r < R1 else 0.3): back(p) & t(p) & (rad(p) > rs + (0.0 if night else 0.5)) & (lid(p) if r < R1 and inc else True), least=5.0)
        blue += g; kept += g
    if night:                                      # the ground: verticals that stop at a crisp black edge
        G = MPath(parallel(G1, -1.0)); th = np.linspace(0, 2 * np.pi, 1441)
        dark = lambda p: back(p) & ~G.contains_points(p)
        rims = cut(parallel(G1, -1.0), back, least=3.0)
        if halo is not None: rims += cut(parallel(above, -1.6), lambda p: room(p) & ~disk(p))
        black += rims; near = away(rims + contours, 0.4)
        x0, y0, x1, y1 = box
        black += serpentine([cut(np.array([[x, y0], [x, y1]]), lambda p: dark(p) & near(p), least=3.0)
                             for x in np.arange(x0 + 3 * FAT + 0.08, x1 - 3 * FAT, PITCH)], 0.95)
    else:                                          # the shadow: rings 0.55 mm apart, hidden by the disk in front
        t = np.linspace(-np.pi / 2, 1.5 * np.pi, 1441); u = np.column_stack([np.cos(t), np.sin(t)])
        for q in np.arange(rs, 0.3, -PITCH): black += cut(c + q * u, lambda p: back(p) & off(p), least=min(3.0, 5 * q))

    # BLUE dots: strict 45 degree lattice, whole dots only, where the image lies off the flat disk
    rr = np.linspace(R0, R1, 25); pts = np.vstack([mm(iso(r, inc, N=180)) for r in rr])
    rf = LinearNDInterpolator(pts, np.repeat(rr, 181)); u, v = np.meshgrid(np.arange(-60, 60), np.arange(-60, 60))
    lat = np.column_stack([(u + v).ravel(), (u - v).ravel()]) * dots / np.sqrt(2) + c
    lat = lat[see(lat) & disk(lat) & ~flatd(lat)]; P, S = np.zeros((1, 2)) - 99, np.ones(1)
    if len(lat):
        q = (lat - c) / k; r = rf(lat); z = redshift_vec(r, np.arctan2(q[:, 0], -q[:, 1]), np.radians(inc), 1.0, np.hypot(*q.T))
        size = np.array(SIZES[dots])[np.digitize(flux_observed_vec(r, 1.0, z) / FLUX, [0.55, 1.3])]   # left side approaches
        bw = 1.0 if night else FAT * (fat - 1)
        d = np.minimum(cKDTree(np.vstack([I0, I1])).query(lat)[0] - bw, 99)
        ok = d > size + 0.45
        for e in (size + 0.3)[:, None] * np.array([[[1, 0]], [[-1, 0]], [[0, 1]], [[0, -1]]]): ok &= see(lat + e)
        lat, size = lat[ok], size[ok]
        if len(lat) > 3:                           # a dot belongs to a field: at least two lattice neighbours
            nb = np.array([len(i) - 1 for i in cKDTree(lat).query_ball_point(lat, dots * 1.05)]); lat, size = lat[nb >= 2], size[nb >= 2]
            if len(lat): P, S = lat, size
    blue += [dot(p, s) for p, s in zip(P, S) if p[0] > -50]

    # RED: the flat disk, seen only where the image of the disk is (its opening holds the shadow and the ghost)
    nodot = lambda p: (np.hypot(p[:, None, 0] - P[:, 0], p[:, None, 1] - P[:, 1]) > S + 0.65).all(1)
    free = lambda p: see(p) & disk(p) & off(p) & nodot(p); edge = away([F0, F1], 0.5)
    red += cut(F0, free, least=3.0) + cut(F1, free, least=4.0)
    red += serpentine([cut(l, lambda p: free(p) & flatd(p) & edge(p), least=1.2) for l in lines(out or box, 0.62, 45)], 1.1)
    hull = MPath(parallel(I1, -1.6)) if out else halo
    return black + frame(box, hull), red, blue, I1


FLUX = float(flux_observed_vec(np.array([9.55]), 1.0, 1 / np.sqrt(1 - 3 / np.array([9.55])))[0])   # face-on peak


def piece():
    e = 0.15; w, h = W0 - e, H0 - e; y0, y1 = 114.0, 118.0                      # one long horizontal gutter
    hero = panel((68.0, e, w, y0), 80, (133.5, 52.0), 6.35, fat=5, dots=5.0, ghost=9, out=(e, e, w, y0))
    P = [panel((e, y1, 64.0, h), 0, (16.0, 135.0), 4.15),
         panel((68.0, y1, 111.0, h), 20, (89.5, 171.0), 3.3),
         panel((115.0, y1, 185.0, h), 40, (142.5, 140.0), 2.9),
         panel((189.0, y1, w, h), 60, (250.0, 140.0), 4.6),
         panel((e, e, 64.0, y0), 70, (30.0, 82.0), 3.4, night=True, above=hero[3]), hero]
    B, R, U = [sum((p[i] for p in P), []) for i in range(3)]
    return {"layers": [("bent light", BLUE, U), ("flat disk, straight light", RED, R), ("outline, shadow, night", BLACK, B)],
            "bounds": (0, 0, W0, H0)}
