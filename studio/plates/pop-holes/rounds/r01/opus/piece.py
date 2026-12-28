"""POP HOLES: one hole printed six times, each time more tilted. World units = mm on the 267 x 180 sheet.

RED flat   = where the disk (6M to 12M) would be printed if light went straight.
BLACK line = where its edges really arrive (exact isoradials 6M and 12M); BLACK solid = the shadow, 3 sqrt 3 M.
BLUE       = light that gravity moved: Ben-Day dots where the bent disk leaves the red one, and the ghost image.
Face-on the print is in register; at 80 degrees it has slipped completely."""
from lens import *
from forms import *
from scipy.interpolate import LinearNDInterpolator

R0, R1, PITCH, FAT = 6.0, 12.0, 0.55, 0.5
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
    """Ben-Day dot in one stroke: concentric rings 0.55 mm apart, from the exact rim inwards."""
    n = len(np.arange(r, 0.15, -PITCH)); t = np.linspace(0, n, 72 * n + 1)
    q = r - PITCH * np.minimum(np.floor(t) + np.clip((t % 1 - 0.88) / 0.12, 0, 1), n - 1)   # slide in over the last 43 deg
    return np.column_stack([q * np.cos(2 * np.pi * t), q * np.sin(2 * np.pi * t)]) + c


def away(strokes, gap):
    """Test: farther than gap mm from every given stroke (the knock-out around ink already placed)."""
    if not strokes: return lambda p: np.ones(len(p), bool)
    t = cKDTree(np.vstack([densify(q, 0.12) for q in strokes]))
    return lambda p: ~np.isfinite(t.query(p, distance_upper_bound=gap)[0])


def panel(box, inc, centre, k, fat=3, dots=4.0, negative=False, ghost=1, out=None, above=None):
    """One print of the hole. box: the panel; out: larger box the disk may break into; above: outline of a disk
    from another panel lying on top of this one. Returns black, red, blue strokes and the outer contour."""
    x0, y0, x1, y1 = box; c = np.array(centre, float); mm = lambda p: p * k + c
    rect = lambda B: (lambda p: (p[:, 0] >= B[0]) & (p[:, 0] <= B[2]) & (p[:, 1] >= B[1]) & (p[:, 1] <= B[3]))
    clear = (lambda p: np.ones(len(p), bool)) if above is None else (
        lambda p, h=MPath(parallel(above, -1.6)): ~h.contains_points(p))
    inside, wide = rect(box), rect(out or box)
    inbox = lambda p: inside(p) & clear(p); indisk = lambda p: wide(p) & clear(p)
    I0, I1 = mm(iso(R0, inc, N=7200)), mm(iso(R1, inc, N=7200)); F0, F1 = mm(flat(R0, inc)), mm(flat(R1, inc)); G1 = mm(iso(R1, inc, 1))
    M = {n: MPath(p) for n, p in dict(I0=I0, I1=I1, F0=F0, F1=F1, G=parallel(G1, -0.5)).items()}
    rad = lambda p: np.hypot(*(p - c).T); rs = BC * k
    disk = lambda p: M["I1"].contains_points(p) & ~M["I0"].contains_points(p)
    flatd = lambda p: M["F1"].contains_points(p) & ~M["F0"].contains_points(p)
    core = lambda p: M["I0"].contains_points(p) | (M["G"].contains_points(p) & ~disk(p))
    black, red, blue = [], [], []
    # fat contours: the exact edge, then passes towards the inside of the disk
    for j in range(fat): black += cut(parallel(I0, -FAT * j), indisk) + cut(parallel(I1, FAT * j), indisk)
    small = (x0 + 1.1, y0 + 1.1, x1 - 1.1, y1 - 1.1)
    contours = list(black); off = away(contours, 0.5)
    th = np.linspace(0, 2 * np.pi, 721); circ = np.column_stack([np.cos(th), np.sin(th)])
    for r in np.arange(rs, 0.3, -PITCH): black += cut(c + r * circ, lambda p: inbox(p) & ~disk(p) & off(p), least=min(3.0, 5 * r))
    # frame, hidden where a disk breaks out over it
    fr = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]); sg = np.sign(fr - [(x0 + x1) / 2, (y0 + y1) / 2])
    hull = MPath(parallel(I1, -1.2))
    for j in range(2): black += cut(fr - sg * FAT * j, lambda p: clear(p) & (~hull.contains_points(p) if out else True))
    # blue, ghost image: isoradials of order 1, outermost first, each kept clear of the ones already drawn
    kept = list(contours); lid = lambda p: ~M["I1"].contains_points(p); solid = rs + (0.5 if k > 5 else 0.28)
    for r in np.linspace(R1, R0, ghost):
        g = cut(mm(iso(r, inc, 1)), lambda p, t=away(kept, 0.47): rect(small)(p) & clear(p) & ~disk(p) & t(p) & (rad(p) > solid) & (lid(p) if r < R1 else True), least=4.0); blue += g; kept += g
    # blue, Ben-Day dots: strict lattice; a dot prints where bent light lands off the red; size = observed flux
    if not negative:
        rr = np.linspace(R0, R1, 25); pts = np.vstack([mm(iso(r, inc, N=180)) for r in rr])
        rf = LinearNDInterpolator(pts, np.repeat(rr, 181)); u, v = np.meshgrid(np.arange(-60, 60), np.arange(-60, 60))
        lat = np.column_stack([(u + v).ravel(), (u - v).ravel()]) * dots / np.sqrt(2) + c
        lat = lat[wide(lat)]; lat = lat[disk(lat) & ~flatd(lat)]
        if len(lat):
            q = (lat - c) / k; r = rf(lat)
            z = redshift_vec(r, np.arctan2(q[:, 0], -q[:, 1]), np.radians(inc), 1.0, np.hypot(*q.T))   # left approaches
            size = np.array([0.5, 0.9, 1.4, 1.95] if dots > 4 else [0.4, 0.7, 1.0, 1.35])[np.digitize(flux_observed_vec(r, 1.0, z) / FLUX, [0.35, 0.8, 1.6])]
            d = cKDTree(np.vstack([densify(p, 0.2) for p in contours])).query(lat)[0]
            put = [(p, s) for p, s, e in zip(lat, size, d) if e > s + 0.3]
            blue += [dot(p, s) for p, s in put]
    P, S = (np.array([p for p, _ in put]), np.array([s for _, s in put])) if not negative and len(lat) and put else (np.zeros((1, 2)) - 99, np.ones(1))
    nodot = lambda p: (np.hypot(p[:, None, 0] - P[:, 0], p[:, None, 1] - P[:, 1]) > S + 0.6).all(1)
    # red never enters the opening of the lensed disk: inside it only the shadow and the ghost are printed
    # red: the disk as straight light would print it (or, on a negative panel, everything except it)
    edge = away([F0, F1], 0.5)
    if negative: ok = lambda p: inbox(p) & ~flatd(p) & ~core(p) & off(p) & nodot(p)
    else: ok = lambda p: indisk(p) & flatd(p) & ~core(p) & off(p) & nodot(p)
    room = rect(small if negative else (out or box))
    free = lambda p: indisk(p) & ~core(p) & off(p) & nodot(p) & room(p)
    red += cut(F0, free, least=3.0) + cut(F1, free)
    for l in lines(out or box, 0.8, 45): red += cut(l, lambda p: ok(p) & edge(p) & room(p), step=0.1)
    return black, red, blue, I1


FLUX = float(flux_observed_vec(np.array([9.55]), 1.0, 1 / np.sqrt(1 - 3 / np.array([9.55])))[0])   # face-on peak


def piece():
    e = 0.15; X = np.linspace(0, W0, 5); ym = 67.5; xm = 178.0
    hero = panel((e, ym + G, xm - G, H0 - e), 80, (104.0, 109.0), 7.0, fat=4, dots=4.6, ghost=8, out=(e, ym + G, W0, H0 - e))
    P = [hero, panel((xm + G, ym + G, W0 - e, H0 - e), 70, (225.0, 137.0), 2.95, negative=True, ghost=3, above=hero[3])]
    P += [panel((X[j] + (G if j else e), e, X[j + 1] - (G if j < 3 else e), ym - G), inc, ((X[j] + X[j + 1]) / 2, 32.0), 2.3,
                negative=inc == 20, dots=3.4) for j, inc in enumerate((0, 20, 40, 60))]
    B, R, U = [sum((p[i] for p in P), []) for i in range(3)]
    return {"layers": [("light moved by gravity", BLUE, U), ("straight light", RED, R), ("light as it arrives", BLACK, B)],
            "bounds": (0, 0, W0, H0)}
