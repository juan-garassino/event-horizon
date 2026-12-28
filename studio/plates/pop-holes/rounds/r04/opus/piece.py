"""POP HOLES r04: one hole fills one page. A sheet printed with a strict Ben-Day screen hangs behind the hole.
Gravity bends the print: the one dot that sits exactly behind the hole arrives as a complete ring.
World units = mm on a 267 x 180 sheet.

BLUE  = light from the printed sheet: equal round dots on a triangular lattice, exactly lensed.
RED   = light from the disk, 6M to 12M: direct image (loops closer together where more flux arrives) and the ghost.
BLACK = no light: the shadow (3 sqrt 3 M), and the fat outline on the exact rims of the disk."""
from lens import *
from forms import *
from contourpy import contour_generator
from scipy.integrate import solve_ivp
from scipy.interpolate import LinearNDInterpolator, RectBivariateSpline
from scipy.ndimage import gaussian_filter

TILT, ROLL = 76.0, 17.0                            # camera inclination and camera roll, degrees
R0, R1, K = 6.0, 12.0, 7.3                         # disk rims in M; mm per M
C = np.array([108.0, 90.0])                        # the hole on the sheet, mm
FAT, NOUT, NIN = 0.47, 6, 5                        # outline: pitch, passes outside the outer rim, inside the inner rim
D_SHEET, P_DOT, A_DOT = 25.0, 1.90, 0.62           # printed sheet: distance behind the hole, lattice pitch, dot radius (M)
TURN = 0.0                                         # lattice rotation, degrees
PIN, POUT, NGH = 0.50, 1.0, 14                    # red loop pitch, bright to faint (mm); ghost isoradials
PAGE = (0.0, 0.0, 267.0, 180.0)
INC = np.radians(TILT)
_x, _w = np.polynomial.legendre.leggauss(400)


def ray_table(r):
    """Exact Schwarzschild angle psi(b) swept from the far camera to radius r (before, then after periastron)."""
    ur = 1 / r; bmax = r / np.sqrt(1 - 2 / r); s = (_x + 1) / 2; w = _w / 2
    def before(b):
        u = ur * (1 - s * s)
        return np.sum(w * 2 * ur * s / np.sqrt(np.maximum(1 / b**2 - u * u + 2 * u**3, 1e-300)))
    def full(b):
        P = 2 * b / np.sqrt(3) * np.cos(np.arccos(-BC / b) / 3); up = 1 / P; u = up * (1 - s * s)
        return np.sum(w * 2 * np.sqrt(up) / np.sqrt((up + u) - 2 * (up * up + up * u + u * u)))
    k = np.linspace(0, 1, 300); b1 = bmax * np.sin(np.pi / 2 * k[1:-1]); p1 = [before(b) for b in b1]
    f = np.r_[1 - np.linspace(0, 0.7, 250)**2, np.geomspace(0.5, 1e-7, 250)]; b2 = BC + (bmax - BC) * f
    p2 = [2 * full(b) - before(b) for b in b2]
    p, b = np.r_[0, p1, p2], np.r_[0, b1, b2]; o = np.argsort(p); return p[o], b[o]


_r = np.linspace(5.4, 13.2, 27); _p = np.linspace(0.05, 2 * np.pi - 0.05, 1500)
B = RectBivariateSpline(_r, _p, np.array([np.interp(_p, *ray_table(r)) for r in _r]))

_c, _s = np.cos(np.radians(ROLL)), np.sin(np.radians(ROLL)); ROT = np.array([[_c, _s], [-_s, _c]])


def lens(r, phi, n=0):
    """Image on the sheet (mm, hole at the origin, roll included) of the disk point (r, phi). n = 1: ghost."""
    r, phi = np.broadcast_arrays(np.asarray(r, float), np.asarray(phi, float))
    psi = np.arccos(-np.sin(phi) * np.sin(INC)); d = np.stack([np.cos(phi), np.sin(phi) * np.cos(INC)], -1)
    d /= np.linalg.norm(d, axis=-1, keepdims=True)
    return K * B.ev(r, psi if n == 0 else 2 * np.pi - psi)[..., None] * (d if n == 0 else -d) @ ROT


def ring(r, n=0, N=4000): return lens(r, np.linspace(0, 2 * np.pi, N + 1), n)


def sheet_map():
    """Exact null orbits from the far camera to the plane D_SHEET behind the hole: impact parameter b against the signed
    distance s from the axis at which the ray meets the printed sheet (s < 0: it crossed behind the hole)."""
    bs = BC + np.geomspace(0.35, 40, 420); out = []
    hit = lambda p, y: np.cos(p) + D_SHEET * y[0]
    hit.terminal, hit.direction = True, -1
    for b in bs:
        s = solve_ivp(lambda p, y: [y[1], -y[0] + 3 * y[0]**2], (0, 1.5 * np.pi), [0, 1 / b], events=hit, rtol=1e-10, atol=1e-12)
        if len(s.t_events[0]): out.append((np.sin(s.t_events[0][0]) / s.y_events[0][0][0], b))
    return np.array(out).T


S_, B_ = sheet_map()


def printed(xy, order=0):
    """Image (mm around the hole) of points of the printed sheet (units M). order 1: the second, inverted image."""
    s = np.hypot(*xy.T); b = np.interp(s if order == 0 else -s, S_, B_, left=np.nan)
    return K * (b if order == 0 else -b)[:, None] * xy / s[:, None]


def parallel(p, d):
    """Closed curve moved d mm to the outside (d > 0) or inside (d < 0)."""
    t = np.roll(p[:-1], -1, 0) - np.roll(p[:-1], 1, 0); t /= np.hypot(*t.T)[:, None]; o = np.column_stack([t[:, 1], -t[:, 0]])
    q = p[:-1] + d * np.sign((o * p[:-1]).sum()) * o; return np.vstack([q, q[:1]])


H_ = 0.3
gx, gy = np.arange(-112, 162, H_), np.arange(-94, 94, H_)
GX, GY = np.meshgrid(gx, gy); GP = np.column_stack([GX.ravel(), GY.ravel()])


def sd(poly, pts=GP, shape=GX.shape):
    """Signed distance (mm, positive inside) to a closed curve."""
    d = cKDTree(densify(poly, 0.05)).query(pts)[0]
    return np.where(MPath(poly).contains_points(pts), d, -d).reshape(shape)


def loops(x, y, field, first, pitch, least):
    g = contour_generator(x, y, field)
    return [q for v in np.arange(first, field.max(), pitch) for q in g.lines(v) if length([q]) > least]


def eikonal(S, pitch):
    """Travel time inward from the edge of S > 0 where one unit costs the local pitch: its unit levels are closed loops
    that follow the outline and sit `pitch` apart, so tone is graded without a line ever ending."""
    f = 1 / pitch; T = np.where(S > 0, 1e6, 0.0); near = (S > 0) & (S < 1.6 * H_); T[near] = (S * f)[near]; free = S >= 1.6 * H_
    for _ in range(260):
        a = np.minimum(np.roll(T, 1, 1), np.roll(T, -1, 1)); b = np.minimum(np.roll(T, 1, 0), np.roll(T, -1, 0)); h = f * H_
        two = 0.5 * (a + b + np.sqrt(np.maximum(2 * h * h - (a - b)**2, 0)))
        T = np.where(free, np.minimum(T, np.where(np.abs(a - b) < h, two, np.minimum(a, b) + h)), T)
    return gaussian_filter(np.where(S > 0, T, S * f), 1.2)


def flux_map():
    """Observed flux of the direct image on the page grid, 1 at its peak."""
    r, p = np.meshgrid(np.linspace(5.7, 12.5, 50), np.linspace(0, 2 * np.pi, 400)); q = lens(r, p) @ ROT.T / K
    z = redshift_vec(r.ravel(), np.arctan2(q[..., 0], -q[..., 1]).ravel(), INC, 1.0, np.hypot(q[..., 0], q[..., 1]).ravel())
    F = np.nan_to_num(flux_observed_vec(np.maximum(r.ravel(), 6.001), 1.0, z)); F = F / F.max()
    return LinearNDInterpolator(lens(r, p).reshape(-1, 2), F, fill_value=0.0)(GP).reshape(GX.shape)


def piece():
    I0, I1, G0, G1 = ring(R0), ring(R1), ring(R0, 1), ring(R1, 1)
    red, blue = [], []
    black = [parallel(I1, FAT * j) for j in range(NOUT)] + [parallel(I0, -FAT * j) for j in range(NIN)]
    OUT, IN = parallel(I1, FAT * (NOUT - 1)), parallel(I0, -FAT * (NIN - 1)); so, si = sd(OUT), sd(IN)
    free = np.maximum(-so, si)                                                   # what the opaque disk leaves open
    see = RectBivariateSpline(gy, gx, free, kx=1, ky=1)
    def behind(p, gap, least=2.0):                                               # a curve passing behind the disk
        p = densify(p, 0.05); return [q for q in split(p, see.ev(p[:, 1], p[:, 0]) > gap) if length([q]) > least]
    start = lambda q: np.vstack([np.roll(q[:-1], -int(so_at(q[:-1]).argmax()), 0)] * 1 + [q[int(so_at(q[:-1]).argmax())][None]])
    so_at = lambda p: -see.ev(p[:, 1], p[:, 0])                                  # begin closed curves under the disk

    # RED, direct: closed loops, spacing set by the flux that arrives
    F = gaussian_filter(flux_map(), 8); inside = np.minimum(sd(I1), -sd(I0)) - 0.55
    pitch = PIN + (POUT - PIN) * (1 - np.clip(F / np.percentile(F[inside > 0], 90), 0, 1))**1.3
    red += loops(gx, gy, eikonal(inside, pitch), 0.02, 1.0, 6.0)
    # RED, ghost: its own isoradials, 12M to 6M, passing behind the disk; over the top it is a hairline
    for r in np.linspace(R1, R0, NGH):
        for q in behind(start(ring(r, 1)), 0.35):
            if r == R1 or not MPath(IN).contains_points(q).any(): red.append(q)

    # BLACK: the shadow, rings that pass behind the disk
    for b in np.arange(BC * K, 0.2, -0.5):
        t = np.linspace(0, 2 * np.pi, 720); black += behind(start(b * np.column_stack([np.cos(t), np.sin(t)])), 0.25, 4.0)

    # BLUE: the printed sheet
    ghost = -np.minimum(sd(G1), -sd(G0)); hole = np.hypot(GX, GY) - BC * K
    open_ = RectBivariateSpline(gy, gx, np.minimum(ghost - 1.1, hole - 1.5), kx=1, ky=1)
    t = np.linspace(0, 2 * np.pi, 361); circ = np.column_stack([np.cos(t), np.sin(t)])
    lo, hi = np.interp([-A_DOT, A_DOT], S_, B_) * K; print("ring mm", lo, hi)
    n = int(round((hi - lo) / 0.5))
    for b in np.linspace(lo, hi, n + 1): blue += behind(start(b * circ), 0.55)
    th = np.radians(TURN); e1, e2 = P_DOT * np.array([np.cos(th), np.sin(th)]), P_DOT * np.array([np.cos(th + np.pi / 3), np.sin(th + np.pi / 3)])
    x0, y0, x1, y1 = PAGE[0] - C[0], PAGE[1] - C[1], PAGE[2] - C[0], PAGE[3] - C[1]
    for i in range(-22, 23):
        for j in range(-22, 23):
            if i == j == 0: continue
            for order in (0, 1):
                rim = printed(i * e1 + j * e2 + A_DOT * circ, order)
                if not np.isfinite(rim).all(): continue
                a, b = rim.min(0), rim.max(0)
                if a[0] < x0 + 5 or a[1] < y0 or b[0] > x1 or b[1] > y1: continue    # whole dots only at the edge of the sheet
                x, y = np.arange(a[0] - .3, b[0] + .3, .1), np.arange(a[1] - .3, b[1] + .3, .1); X, Y = np.meshgrid(x, y)
                d = sd(rim, np.column_stack([X.ravel(), Y.ravel()]), X.shape); on = d > 0; seen = see.ev(Y[on], X[on]) > 0.55
                if d.max() < 0.72 or seen.mean() < 0.6 or (open_.ev(Y[on], X[on])[seen] < 0).any(): continue
                L = loops(x, y, d, 0.1, 0.5, 2.0); L = [q for q in L if length([q]) > 0.25 * length(L[:1])]
                if see.ev(rim[:, 1], rim[:, 0]).min() < 0.55:                    # slides under the disk; if only grazed, not printed
                    cut = [behind(start(q), 0.55, 1.5) for q in L]
                    if max(map(len, cut)) > 1: continue
                    L = sum(cut, [])
                blue += L

    B0, R0_, U0 = [[p + C for p in L] for L in (black, red, blue)]
    for name, L in (("black", B0), ("red", R0_), ("blue", U0)): print(name, len(L), "strokes", round(length(L) / 1000, 1), "m")
    return {"layers": [("printed sheet", BLUE, U0), ("disk light", RED, R0_), ("no light", BLACK, B0)], "bounds": PAGE}
