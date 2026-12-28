"""POP HOLES r06: one hole, one page, one printed sky. World units = mm on a 267 x 180 sheet.

RED   = light from the disk, 6M to 12M. One flowing tone: strands run round the hole along the gas orbits, closest where
        most light arrives; a strand that runs out of room slips under the black rim, so nothing ends inside the red.
BLUE  = light from a halftone print behind the hole, exactly lensed. Each dot is printed as concentric circles; the dot
        on the axis arrives as a ring.
BLACK = no light: the shadow (3 sqrt 3 M), and the fat outline on the exact rims of the disk."""
from lens import *
from forms import *
from contourpy import contour_generator
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

TILT, ROLL = 76.0, 17.0                            # camera inclination and camera roll, degrees
R0, R1, K = 6.0, 12.0, 7.3                         # disk rims in M; mm per M
C = np.array([110.0, 90.0])                        # the hole on the sheet, mm
FAT, NOUT, NIN = 0.47, 6, 5                        # outline: pitch, passes outside the outer rim, inside the inner rim
PIN, POUT = 0.55, 0.80                             # red strands: pitch where most and least light arrives, mm
D_SHEET, P_DOT, TURN = 21.5, 1.90, 8.0             # print: distance behind the hole, lattice pitch (M), rotation (deg)
A0, A1 = 0.66, 0.60                                # print: dot radius on the axis and far out (M)
RING = 0.50                                        # pitch of the circles inside a dot (mm, across its narrow side)
LONG = 20.0                                        # outline over half width beyond which a dot counts as smeared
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
gx, gy = np.arange(-118, 164, H_), np.arange(-98, 98, H_)
GX, GY = np.meshgrid(gx, gy); GP = np.column_stack([GX.ravel(), GY.ravel()])


def sd(poly, pts=GP, shape=GX.shape):
    """Signed distance (mm, positive inside) to a closed curve."""
    d = cKDTree(densify(poly, 0.05)).query(pts)[0]
    return np.where(MPath(poly).contains_points(pts), d, -d).reshape(shape)


def flux(r, phi):
    """Observed flux of the direct image at disk points (r, phi)."""
    q = lens(r, phi) @ ROT.T / K; r = np.broadcast_to(r, q.shape[:-1]).ravel().astype(float)
    z = redshift_vec(r, np.arctan2(q[..., 0], -q[..., 1]).ravel(), INC, 1.0, np.hypot(q[..., 0], q[..., 1]).ravel())
    return np.nan_to_num(flux_observed_vec(r, 1.0, z)).reshape(q.shape[:-1])


def strands(lam=1.5, N=6000, H=9):
    """The disk's tone, with no seam and no end inside. The strands are the half-integer levels of
    u = t n1(s) + t^2 n2(s) - n0(s): t = 0 and 1 on the 6M and 12M rims, s = arc length round the band. The three smooth
    functions are fitted so that neighbours sit one `target` pitch apart everywhere; a strand with no room left meets
    a rim at a shallow angle, because `lam` weighs following the gas orbits against even pitch."""
    def frame(N, nr):
        phi = np.linspace(0, 2 * np.pi, N + 1) + np.pi / 2; r = np.linspace(R0, R1, nr); P = np.array([lens(x, phi) for x in r])
        s = sum(np.r_[0, np.cumsum(np.hypot(*np.diff(P[i], axis=0).T))] for i in (0, nr // 2, -1)); s = s / s[-1] * 2 * np.pi
        F = np.stack([np.ones_like(s)] + [f(k * s) for k in range(1, H + 1) for f in (np.cos, np.sin)], 1)
        G = np.stack([np.zeros_like(s)] + [g for k in range(1, H + 1) for g in (-k * np.sin(k * s), k * np.cos(k * s))], 1)
        return phi, r, P, s, F, G
    phi, r, P, s, F, G = frame(720, 31); t = ((r - R0) / (R1 - R0))[:, None]
    dt = np.gradient(P, t[:, 0], axis=0); ds = np.gradient(P, s, axis=1); J = dt[..., 0] * ds[..., 1] - dt[..., 1] * ds[..., 0]
    goal = light_pitch(phi); m = F.shape[1]; area = np.sqrt(np.abs(J)); area = area / area.mean()
    def spacing(c):
        n0, n1, n2 = c.reshape(3, m); ut = F @ n1 + 2 * t * (F @ n2); us = t * (G @ n1) + t * t * (G @ n2) - G @ n0
        gx_, gy_ = (ut * ds[..., 1] - us * dt[..., 1]) / J, (us * dt[..., 0] - ut * ds[..., 0]) / J
        g = np.hypot(gx_, gy_); return g * goal, us / np.hypot(ds[..., 0], ds[..., 1]) / (g + 1e-6)   # 1 on target; sine of the angle to the orbit
    def cost(c):
        g, turn = spacing(c); e = np.log(g + 1e-3)
        return np.r_[(np.where(e > 0, 3.5, 1.0) * e * area).ravel(), (lam * turn * area).ravel()]
    w = np.abs(J).mean(0) / np.hypot(*ds.mean(0).T); c1 = np.linalg.lstsq(F, w / goal, rcond=None)[0]
    fit = least_squares(cost, np.r_[c1 * 0.4, c1, 0 * c1], max_nfev=60); g, turn = spacing(fit.x); q = goal / g; print('angle to the orbit, deg, 50 90 99 100:', np.round(np.degrees(np.arcsin(np.percentile(abs(turn), [50, 90, 99, 100]))), 1))
    print("strand pitch mm, percentiles 0 1 10 50 90 99 100:", np.round(np.percentile(q, [0, 1, 10, 50, 90, 99, 100]), 2))
    phi, r, P, s, F, G = frame(N, 241); t = np.linspace(0, 1, 241)[:, None]; n0, n1, n2 = fit.x.reshape(3, m)
    U = t * (F @ n1) + t * t * (F @ n2) - F @ n0; out = []
    g = contour_generator(np.arange(N + 1.0), t[:, 0], U)
    for v in np.arange(np.floor(U.min()) + 0.5, U.max()):                        # contours of one turn, joined where the turn closes
        L = [c if c[0, 0] <= c[-1, 0] else c[::-1] for c in g.lines(v)]
        first = [c for c in L if c[0, 0] < 1e-6]; last = [c for c in L if c[-1, 0] > N - 1e-6]
        if first and last and first[0] is not last[0]:
            L = [c for c in L if c is not first[0] and c is not last[0]] + [np.vstack([last[0], first[0][1:]])]
        out += [q for q in (lens(R0 + (R1 - R0) * c[:, 1], np.interp(c[:, 0], np.arange(N + 1), phi)) for c in L) if length([q]) > 5]
    return out


def light_pitch(phi):
    """Strand pitch from the observed flux, averaged over the disk's radii at each azimuth."""
    f = np.mean([flux(np.full_like(phi, r), phi) for r in np.linspace(7, 11.5, 7)], 0); f = f / f.max()
    p = PIN + (POUT - PIN) * (1 - f**0.6); q = gaussian_filter1d(p[:-1], len(phi) / 40, mode="wrap"); return np.r_[q, q[0]]


def piece():
    I0, I1, G0, G1 = ring(R0), ring(R1), ring(R0, 1), ring(R1, 1)
    black = [parallel(I1, FAT * j) for j in range(NOUT)] + [parallel(I0, -FAT * j) for j in range(NIN)]
    OUT, IN = parallel(I1, FAT * (NOUT - 1)), parallel(I0, -FAT * (NIN - 1)); so, si = sd(OUT), sd(IN)
    see = RectBivariateSpline(gy, gx, np.maximum(-so, si), kx=1, ky=1)           # distance from the opaque disk
    at = lambda p: see.ev(p[:, 1], p[:, 0])
    def start(q): i = int(at(q[:-1]).argmin()); return np.vstack([np.roll(q[:-1], -i, 0), q[i][None]])
    def behind(p, gap, least=1.0):
        p = densify(p, 0.05); return [q for q in split(p, at(p) > gap) if length([q]) > least]
    t = np.linspace(0, 2 * np.pi, 721); circ = np.column_stack([np.cos(t), np.sin(t)])

    # RED: the disk, then its ghost: isoradials 12M to 6M
    red = strands(); print("strands", len(red)); hole_in = MPath(IN)
    for r in np.linspace(R1, R0, 14):
        red += [q for q in behind(start(ring(r, 1)), 0.4) if not hole_in.contains_points(q).any()]
    for r in (R1, 8.0, R0):                                                      # over the top: one firm red rim
        red += [q for q in behind(start(ring(r, 1)), 0.4, 8) if hole_in.contains_points(q).all()]
    near = cKDTree(np.vstack([densify(ring(r, 1), 0.05) for r in (R1, 8.0, R0)]))   # where it widens, two more isoradials part from it
    for r in (9.7, 6.9):
        for q in behind(start(ring(r, 1)), 0.4, 8):
            if hole_in.contains_points(q).all(): red += [k for k in split(q, near.query(q)[0] > 0.24) if length([k]) > 3]

    # BLACK: the shadow; its circles pass behind the disk
    rims = [(cKDTree(densify(OUT, 0.02)), MPath(OUT)), (cKDTree(densify(IN, 0.02)), MPath(IN))]
    for b in np.arange(BC * K, 0.2, -0.5):
        q = densify(start(b * circ), 0.05)                                       # exact distances: these cuts are close to tangent
        o, i = [np.where(m.contains_points(q), 1, -1) * k.query(q)[0] for k, m in rims]
        black += [k for k in split(q, np.maximum(-o, i) > 0.30) if length([k]) > 1.0]

    # BLUE: the print
    ghost = -np.minimum(sd(G1), -sd(G0)); shade = np.hypot(GX, GY) - BC * K
    clear = RectBivariateSpline(gy, gx, np.minimum(ghost, shade), kx=1, ky=1); blue = []
    lo, hi = np.interp([-A0, A0], S_, B_) * K; print("ring mm", lo, hi)
    for b in np.linspace(lo, hi, int((hi - lo) / 0.48) + 1): blue += behind(start(b * circ), 0.42)
    th = np.radians(TURN); u = np.array([np.cos(th), np.sin(th)]); v = np.array([-u[1], u[0]])
    x0, y0, x1, y1 = PAGE[0] - C[0], PAGE[1] - C[1], PAGE[2] - C[0], PAGE[3] - C[1]
    def dot(c, a, order):
        """Strokes of one image of a print dot; None when it does not fit cleanly."""
        rim = printed(c + a * circ, order)
        if not np.isfinite(rim).all(): return None
        p, q = rim.min(0), rim.max(0)
        if p[0] < x0 or p[1] < y0 or q[0] > x1 or q[1] > y1: return None
        d = cKDTree(densify(rim, 0.1)); half = d.query(printed(c[None] , order))[0][0]; vis = at(rim)
        if half < 0.7 or (clear.ev(rim[:, 1], rim[:, 0])[vis > 0] < 1.3).any(): return None
        hid = vis < 1.0; n = max(int(round(half / RING)), 2); smear = length([rim]) / half
        L = [printed(c + a * f * circ, order) for f in 1 - np.arange(n) / n]
        if smear > LONG:                                                         # smeared into an arc: strokes that run round the hole
            L = L[:1] + smears(rim)
        if not hid.any(): return L
        if order or smear < LONG or not 0.12 < hid.mean() < 0.55: return None    # grazed or mostly hidden
        cut = [behind(start(q) if np.allclose(q[0], q[-1]) else q, 0.42) for q in L]
        return sum(cut, []) if max(map(len, cut)) == 1 else None
    def smears(rim):
        """Strokes along an arc-shaped image, 0.5 mm apart, counted from its middle line; each runs out at the edge."""
        z = rim[:-1, 0] + 1j * rim[:-1, 1]; m = np.exp(1j * np.angle(z.mean())); th = np.angle(z / m); rho = np.abs(z)
        i, j = sorted((int(th.argmin()), int(th.argmax()))); sides = [np.r_[i:j + 1], np.r_[j:len(z), 0:i + 1]]
        T = np.linspace(th.min(), th.max(), 1200)[1:-1]
        E = np.sort([np.interp(T, *(x[np.argsort(th[k])] for x in (th[k], rho[k]))) for k in sides], 0)
        mid, w = E.mean(0), (E[1] - E[0]) / 2; out = []; n = int((w.max() - 0.15) / RING)
        for d in (np.arange(-n, n + 1) * RING):
            for a_, b_ in runs(np.abs(d) < w - 0.40):
                q = ((mid + d) * np.exp(1j * T) * m)[a_:b_]; out += [np.column_stack([q.real, q.imag])] if b_ - a_ > 9 else []
        return [q for q in out if length([q]) > 1.5]
    for i in range(-22, 23):
        for j in range(-22, 23):
            if i == j == 0: continue
            c = P_DOT * (i * u + j * (0.5 * u + np.sqrt(0.75) * v)); a = np.interp(np.hypot(*c), [0, 18], [A0, A1])
            for k in (1, 0.9, 0.8, 0.7, 0.6):                                     # the dot size is free: print it to fit
                L = dot(c, a * k, 0)
                if L: blue += L; break
            L = dot(c, a * (k if L else 1), 1); blue += L or []
    B0, R0_, U0 = [[p + C for p in L] for L in (black, red, blue)]
    for name, L in (("black", B0), ("red", R0_), ("blue", U0)): print(name, len(L), "strokes", round(length(L) / 1000, 1), "m")
    return {"layers": [("print", BLUE, U0), ("disk light", RED, R0_), ("no light", BLACK, B0)], "bounds": PAGE}
