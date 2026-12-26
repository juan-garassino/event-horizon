"""POP HOLES r05: one hole, one page. A round halftone print hangs behind the hole and gravity bends it.
World units = mm on a 267 x 180 sheet.

RED   = light from the disk: six stripes of gas between 6M and 12M (direct image), each as thick as the flux that
        reaches us, and the ghost below.
BLUE  = light from the print: a round halftone of dots, exactly lensed; the dot on the axis arrives as a ring.
BLACK = no light: the shadow (3 sqrt 3 M), and the fat outline on the exact rims of the disk."""
from lens import *
from forms import *
from contourpy import contour_generator
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline

TILT, ROLL = 76.0, 17.0                            # camera inclination and camera roll, degrees
R0, R1, K = 6.0, 12.0, 7.3                         # disk rims in M; mm per M
C = np.array([117.0, 93.0])                        # the hole on the sheet, mm
FAT, NOUT, NIN = 0.47, 6, 5                        # outline: pitch, passes outside the outer rim, inside the inner rim
NS, PASS, GAP, FULL = 6, 0.48, 1.15, 4.0                       # red stripes, pitch of their passes, least paper between, fullest stripe (mm)
D_SHEET, P_DOT = 21.5, 1.90                        # print: distance behind the hole, lattice pitch (M)
A0, A1 = 0.74, 0.50                                # print: dot radius on the axis and at the far rim (M)
SPOT_C, SPOT_R, SPOT_A = 6.0, 5.6, -6.0           # print: its centre (M from the axis), its radius, its direction (deg)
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
gx, gy = np.arange(-118, 162, H_), np.arange(-102, 90, H_)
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


def stripes():
    """The disk as NS rings of gas. A stripe lies between two exact curves around its isoradial; its thickness is the
    observed flux there. Passes run parallel to its two edges and close into crescents where the stripe gets thinner."""
    phi = np.linspace(0, 2 * np.pi, 3001) + np.pi / 2; e = np.linspace(R0, R1, NS + 1); mid = (e[1:] + e[:-1]) / 2
    F = np.array([flux(np.full_like(phi, m), phi) for m in mid]); F = F / np.percentile(F, 97); out = []
    roll = np.r_[2250:3000, 0:2250]
    for m, a, b, f in zip(mid, e[:-1], e[1:], F):
        c = lens(m, phi); cell = sum(cKDTree(densify(ring(x), 0.05)).query(c)[0] for x in (a, b))   # its width on paper, mm
        w = np.clip(FULL * np.tanh(cell * np.clip(f, 0, 1)**0.8 / FULL), PASS, np.maximum(cell - GAP, PASS))
        for j in range(20):
            left = w - 2 * j * PASS; on = left > 0.46
            if j:                                                                # one spine line carries the taper on
                for i0, i1 in runs(((left > -0.06) & ~on)[roll]):
                    q = lens(m, phi[roll[max(i0 - 1, 0):i1 + 1]]); out += [q] if length([q]) > 25 else []
            if not on.any(): break
            at = lambda s: lens(m + s * np.maximum(left, 0) / 2 / cell * (b - a), phi)
            lo, hi = at(-1), at(1)
            if on.all(): out += [lo, hi]; continue
            k = int(np.flatnonzero(~on)[0]); idx = np.r_[k:len(phi) - 1, 0:k]
            for i0, i1 in runs(on[idx]):
                s = idx[i0:i1]
                if i1 - i0 < 40: continue
                tip = lens(m, phi[s[[0, -1]]]); q = np.vstack([tip[:1], lo[s[12:-12]], tip[1:], hi[s[12:-12]][::-1], tip[:1]])
                out += [q] if length([q]) > 30 else []
    return out


def nested(x, y, d):
    """Closed curves nested inside d > 0, about 0.5 mm apart, the last one closing round the middle."""
    n = max(int((d.max() - 0.34) / 0.47), 1); g = contour_generator(x, y, d)
    return [q for v in np.linspace(0.1, max(d.max() - 0.24, 0.12), n + 1) for q in g.lines(v)]


def piece():
    I0, I1, G0, G1 = ring(R0), ring(R1), ring(R0, 1), ring(R1, 1)
    black = [parallel(I1, FAT * j) for j in range(NOUT)] + [parallel(I0, -FAT * j) for j in range(NIN)]
    OUT, IN = parallel(I1, FAT * (NOUT - 1)), parallel(I0, -FAT * (NIN - 1)); so, si = sd(OUT), sd(IN)
    see = RectBivariateSpline(gy, gx, np.maximum(-so, si), kx=1, ky=1)           # distance from the opaque disk
    at = lambda p: see.ev(p[:, 1], p[:, 0])
    def start(q): i = int(at(q[:-1]).argmin()); return np.vstack([np.roll(q[:-1], -i, 0), q[i][None]])
    def behind(p, gap, least=2.0):
        p = densify(p, 0.05); return [q for q in split(p, at(p) > gap) if length([q]) > least]
    t = np.linspace(0, 2 * np.pi, 721); circ = np.column_stack([np.cos(t), np.sin(t)])

    # RED: stripes; ghost isoradials below; over the top the ghost is a thin band of three
    red = stripes(); hole_in = MPath(IN)
    for r in np.linspace(R1, R0, 14):
        red += [q for q in behind(start(ring(r, 1)), 0.45) if not hole_in.contains_points(q).any()]
    for r in (R1, 6.4):
        red += [q for q in behind(start(ring(r, 1)), 0.45, 8) if hole_in.contains_points(q).all()]

    # BLACK: the shadow; the rings pass behind the disk
    for b in np.arange(BC * K, 0.2, -0.5):
        q = behind(start(b * circ), 0.45, 1.0); black += q if len(q) == 1 and np.allclose(q[0][0], q[0][-1]) else [p for p in q if length([p]) > 4]

    # BLUE: the print
    ghost = -np.minimum(sd(G1), -sd(G0)); shade = np.hypot(GX, GY) - BC * K
    clear = RectBivariateSpline(gy, gx, np.minimum(ghost, shade), kx=1, ky=1); blue = []
    th = np.radians(SPOT_A); u = np.array([np.cos(th), np.sin(th)]); v = np.array([-u[1], u[0]])
    lo, hi = np.interp([-A0, A0], S_, B_) * K; print("ring mm", lo, hi)
    x, y = np.arange(-hi - 1, hi + 1, .15), np.arange(-hi - 1, hi + 1, .15); X, Y = np.meshgrid(x, y); R = np.hypot(X, Y)
    blue += [q for q in nested(x, y, np.minimum(np.minimum(R - lo, hi - R), see.ev(Y, X) - 0.8)) if length([q]) > 8]
    box = [np.inf, np.inf, -np.inf, -np.inf]
    for i in range(-14, 15):
        for j in range(-14, 15):
            c = P_DOT * (i * u + j * (0.5 * u + np.sqrt(0.75) * v)); s = np.hypot(*c)
            if (i == j == 0) or np.hypot(*(c - SPOT_C * u)) > SPOT_R: continue
            a = A0 + (A1 - A0) * s / (SPOT_C + SPOT_R)
            for order in (0, 1):
                rim = printed(c + a * circ, order)
                if not np.isfinite(rim).all(): continue
                p, q = rim.min(0), rim.max(0)
                x, y = np.arange(p[0] - .5, q[0] + .5, .1), np.arange(p[1] - .5, q[1] + .5, .1); X, Y = np.meshgrid(x, y)
                d = sd(rim, np.column_stack([X.ravel(), Y.ravel()]), X.shape); on = d > 0; whole = d.max()
                e = np.minimum(d, see.ev(Y, X) - 0.8); vis = e > 0
                if whole < 0.85 or vis.sum() < (0.8 if order else 0.45) * on.sum() or e.max() < 0.8 * whole: continue
                if (clear.ev(Y[vis], X[vis]) < 1.2).any(): continue
                L = nested(x, y, e); n0 = len(contour_generator(x, y, e).lines(0.1))
                if n0 > 1: continue                                              # cut in two by the disk: not printed
                blue += [k for k in L if length([k]) > max(2.0, 0.22 * length(L[:1]))]
                box = [min(box[0], p[0]), min(box[1], p[1]), max(box[2], q[0]), max(box[3], q[1])]
    print("print extent on sheet", np.round(np.array(box) + np.r_[C, C], 1), "disk", np.round(OUT.min(0) + C, 1), np.round(OUT.max(0) + C, 1))
    B0, R0_, U0 = [[p + C for p in L] for L in (black, red, blue)]
    for name, L in (("black", B0), ("red", R0_), ("blue", U0)): print(name, len(L), "strokes", round(length(L) / 1000, 1), "m")
    return {"layers": [("print", BLUE, U0), ("disk light", RED, R0_), ("no light", BLACK, B0)], "bounds": PAGE}
