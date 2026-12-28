"""POP HOLES r07: one hole, one page, one printed sky. World units = mm on a 267 x 180 sheet.

RED   = light from the disk, 6M to 12M. One flowing tone: closed curves lie along both rims, strands run between them
        round the hole, closest where most light arrives. A strand that runs out of room joins its red neighbour.
BLUE  = light from a halftone print behind the hole, exactly lensed. Its dots are largest on the axis and shrink outward.
        Every dot has one fill: strokes that run round the hole, the way the lens stretches it.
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
PIN, POUT = 0.45, 0.95                             # red strands: pitch where most and least light arrives, mm
D_SHEET, P_DOT, TURN = 21.5, 1.90, 26.4            # print: distance behind the hole, lattice pitch (M), rotation (deg)
A0 = 0.66                                          # print: dot radius on the axis (M)
FADE = (96.0, 172.0, 0.15)                         # dots shrink from the first to the second image radius (mm), to this radius (M)
NEAR = 8.0                                         # second images are drawn for dots up to this distance from the axis (M)
RING, GAP = 0.56, 0.30                             # pitch of the strokes in a dot; gap where a form passes behind another
NEDGE, EDGE, JOIN, NTOP = 2, 0.9, 0.16, 3          # closed red curves on each rim, their pitch over the strands'; where lines join; ghost rim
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
    d = np.broadcast_to(d, len(p))[:-1, None]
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


def strands(lam=3.0, N=6000, H=9):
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


def size(s):
    """Radius (M) of the print's dot at distance s (M) from the axis: full near the ring, fading along circles round the hole."""
    x = np.clip((K * np.interp(s, S_, B_) - FADE[0]) / (FADE[1] - FADE[0]), 0, 1); return A0 + (FADE[2] - A0) * x


def deep(q, out, inn):
    """Distance (mm) of points from two closed curves, positive between them."""
    f = lambda m: np.where(m[1].contains_points(q), 1, -1) * m[0].query(q)[0]; return np.minimum(f(out), -f(inn))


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

    # RED: the disk. Closed curves along both rims, strands between them that join the innermost of these curves
    ph = np.linspace(0, 2 * np.pi, len(I1)); w = np.maximum(light_pitch(ph), 0.5 / EDGE)
    outer = [parallel(I1, -k * w * EDGE) for k in range(1, NEDGE + 1)]; inner = [parallel(I0, k * w * EDGE) for k in range(1, NEDGE + 1)]
    lim = [(cKDTree(densify(q, 0.02)), MPath(q)) for q in (outer[-1], inner[-1])]; red = outer + inner
    for q in strands():
        q = densify(q, 0.05); q = np.roll(q[:-1], -int(deep(q, *lim)[:-1].argmin()), 0) if np.allclose(q[0], q[-1], atol=1e-3) else q
        red += [k for k in split(q, deep(q, *lim) > JOIN) if length([k]) > 6]
    print("strands", len(red))
    # its ghost: isoradials 12M to 6M below; over the top the same band as a crescent of NTOP lines, evenly spread
    for r in np.linspace(R1, R0, 14):
        red += [q for q in behind(start(ring(r, 1)), GAP) if not MPath(IN).contains_points(q).any()]
    ang = np.linspace(0, 2 * np.pi, 6001); pol = lambda p: np.interp(ang, *(lambda a, r, o: (a[o], r[o]))(np.arctan2(p[:, 1], p[:, 0]) % (2 * np.pi), np.hypot(*p.T), np.argsort(np.arctan2(p[:, 1], p[:, 0]) % (2 * np.pi))), period=2 * np.pi)
    ga, gb = pol(G1[:-1]), pol(G0[:-1])
    for f in np.linspace(0, 1, NTOP):
        q = (ga + (gb - ga) * f)[:, None] * np.column_stack([np.cos(ang), np.sin(ang)])
        red += [k for k in behind(start(q), GAP, 8) if MPath(IN).contains_points(k).all()]

    # BLACK: the shadow, behind the disk. The circles of each part are counted from the disk's edge: inside the hole of the disk
    # one circle just clears the edge; below the disk the last arc lies along it.
    rims = [(cKDTree(densify(OUT, 0.02)), MPath(OUT)), (cKDTree(densify(IN, 0.02)), MPath(IN))]
    IN_, OUT_ = densify(IN, 0.02), densify(OUT, 0.02); low = OUT_[(OUT_[:, 1] < 0)]
    top, bot = np.hypot(*IN_.T).min() - GAP, np.hypot(*low.T).min() + 0.14 + 0.25; full = BC * K
    ntop, nbot = round((full - top) / 0.5), int((full - bot) / 0.49); step = (full - top) / ntop
    print("shadow pitch", step, (full - bot) / nbot)
    for part, levels in ((0, np.arange(full, 0.2, -step)), (1, np.linspace(full, bot, nbot + 1))):
        for b in levels:
            q = densify(start(b * circ), 0.05)                                   # exact distances: these cuts are close to tangent
            o, i = [np.where(m.contains_points(q), 1, -1) * k.query(q)[0] for k, m in rims]
            g = 0.14 + (GAP - 0.14) * np.clip(abs(b - (top + GAP, bot)[part]) / 5, 0, 1)  # near-tangent circles run closer in: no white slivers
            black += [k for k in split(q, (i if part == 0 else -o) > g) if length([k]) > min(5.5, 6 * b)]

    # BLUE: the print
    ghost = -np.minimum(sd(G1), -sd(G0)); shade = np.hypot(GX, GY) - BC * K
    clear = RectBivariateSpline(gy, gx, np.minimum(ghost, shade), kx=1, ky=1); blue = []
    lo, hi = np.interp([-A0, A0], S_, B_) * K; print("ring mm", lo, hi)
    for b in np.linspace(lo, hi, int((hi - lo) / 0.48) + 1): blue += behind(start(b * circ), GAP)
    th = np.radians(TURN); u = np.array([np.cos(th), np.sin(th)]); v = np.array([-u[1], u[0]])
    x0, y0, x1, y1 = PAGE[0] - C[0], PAGE[1] - C[1], PAGE[2] - C[0], PAGE[3] - C[1]
    def dot(c, a, order):
        """Strokes of one image of a print dot; None when it does not fit cleanly."""
        rim = printed(c + a * circ, order)
        if not np.isfinite(rim).all(): return None
        p, q = rim.min(0), rim.max(0)
        if p[0] < x0 or p[1] < y0 or q[0] > x1 or q[1] > y1: return None
        vis = at(rim)
        if (clear.ev(rim[:, 1], rim[:, 0])[vis > 0] < 1.3).any(): return None
        hid = vis < 1.0; L = [rim] + along(rim)
        if not hid.any(): return L
        if order or not 0.12 < hid.mean() < 0.6: return None                     # grazed or mostly hidden
        cut = [behind(start(q) if k == 0 else q, GAP, 1.5) for k, q in enumerate(L)]
        return sum(cut, []) if len(cut[0]) == 1 else None
    def along(rim):
        """One fill for every dot: strokes along the stretch, evenly spaced about the middle line, each reaching the outline."""
        z = rim[:-1, 0] + 1j * rim[:-1, 1]; m = np.exp(1j * np.angle(z.mean())); th = np.angle(z / m); rho = np.abs(z)
        i, j = sorted((int(th.argmin()), int(th.argmax()))); sides = [np.r_[i:j + 1], np.r_[j:len(z), 0:i + 1]]
        T = np.linspace(th.min(), th.max(), 1600)[1:-1]
        E = np.sort([np.interp(T, *(x[np.argsort(th[k])] for x in (th[k], rho[k]))) for k in sides], 0)
        mid, w = E.mean(0), (E[1] - E[0]) / 2; n = max(int(2 * w.max() / RING) - 1, 1); p = 2 * w.max() / (n + 1); out = []
        edge = cKDTree(densify(rim, 0.03))
        for d in (np.arange(n) - (n - 1) / 2) * p:
            q = (mid + d) * np.exp(1j * T) * m; q = np.column_stack([q.real, q.imag])
            out += split(q, (np.abs(d) < w) & (edge.query(q)[0] > GAP))
        return [q for q in out if length([q]) > 1.0]
    for i in range(-22, 23):
        for j in range(-22, 23):
            if i == j == 0: continue
            c = P_DOT * (i * u + j * (0.5 * u + np.sqrt(0.75) * v)); a = size(np.hypot(*c))
            for k in (1, 0.9, 0.8, 0.7, 0.6):                                     # the dot size is free: print it to fit
                L = dot(c, a * k, 0)
                if L: blue += L; break
            if np.hypot(*c) < NEAR: blue += dot(c, a * (k if L else 1), 1) or []
    B0, R0_, U0 = [[p + C for p in L] for L in (black, red, blue)]
    for name, L in (("black", B0), ("red", R0_), ("blue", U0)): print(name, len(L), "strokes", round(length(L) / 1000, 1), "m")
    return {"layers": [("print", BLUE, U0), ("disk light", RED, R0_), ("no light", BLACK, B0)], "bounds": PAGE}
