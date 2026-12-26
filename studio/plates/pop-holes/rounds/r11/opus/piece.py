"""POP HOLES r11: one hole, one red disk that opens into swelling bands, one wide printed sky. World units = mm on a 267 x 180 sheet.

Every line is either a closed loop or goes behind the disk; then it takes the smaller of the two turns, bends over a few
millimetres and ends lying on the disk's black edge. Nothing is cut.
RED   = light from the disk: whole loops round the disk between 6M and 12M. On the near side they lie evenly and close; where the lens
        opens the disk they gather into three bands. Under the disk its second image; round the shadow the photon ring.
BLACK = no light: the shadow, seen through the disk's eye and again under it, and the bold rims of the disk (6M and 12M).
BLUE  = a halftone print behind the hole in four dot sizes, carried by the exact lens map. The dot that covers the axis is the
        Einstein ring: all its lines run round the hole."""
from lens import *
from field import *
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import gaussian_filter1d, binary_erosion, maximum_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

TILT, ROLL = 72.0, 17.0                            # camera inclination and roll, degrees
R0, R1, K = 6.0, 12.0, 7.3                         # disk rims in M; mm per M
C = np.array([110.0, 90.0])                        # the hole on the sheet, mm
FRONT = 0.55                                       # pitch of the red loops on the near side, mm
BANDS, GATHER = 3, (0.60, 0.80, 1.30)              # bands in the lobes; how strongly loops gather, and the mean pitches (mm) where it sets in and is full
RIM, NOUT, NIN = (0.485, 0.57), 7, 6               # black rims: pitch of the passes on the near side and in the lobes; passes
EASE, GLOW, FINE = 7.0, 0.35, 0.48                 # mm over which a hidden edge bends into the disk's; extra white along it; closest pitch
AIR = 2.5                                          # clear white between the print's dots and the disk, mm
D_SHEET, P_DOT, TURN = 21.5, 2.40, 16.0            # print: distance behind the hole and lattice pitch (M), rotation (deg)
OFF, NRING = (0.50, 0.95, 150.0), 9                # print: the dot that covers the axis: its distance and radius (M), direction (deg); its lines
SIZES = ((116, 0.95), (136, 0.76), (153, 0.55), (999, 0.34))    # dot radius (M) for dots whose image lies out to each distance from the hole (mm)
NUNDER, JOIN = 10, 0.24                          # lines of the second image under the disk; two lines closer than JOIN mm have become one
NEAR = 8.0                                         # second images are drawn for dots up to this distance from the axis (M)
PAGE = (0.0, 0.0, 267.0, 180.0)
INC = np.radians(TILT)
_x, _w = np.polynomial.legendre.leggauss(400)
T = np.linspace(0, 2 * np.pi, 1441)
CIRC = np.column_stack([np.cos(T), np.sin(T)])


# ---- exact Schwarzschild lens maps (same quadratures and orbit integration as r05 to r08)
def ray_table(r):
    """Angle psi(b) swept from the far camera to radius r, before and then after periastron."""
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


def orbit(r, n=0, N=4000):
    """Image (mm, hole at the origin) of the circular orbit of radius r: n = 0 direct, n = 1 the second image. Closed."""
    phi = np.linspace(0, 2 * np.pi, N + 1); psi = np.arccos(-np.sin(phi) * np.sin(INC))
    d = np.column_stack([np.cos(phi), np.sin(phi) * np.cos(INC)]); d /= np.hypot(*d.T)[:, None]
    q = K * B.ev(np.full_like(phi, r), psi if n == 0 else 2 * np.pi - psi)[:, None] * (d if n == 0 else -d) @ ROT
    q[-1] = q[0]; return q


def sheet_map():
    """Null orbits from the far camera to the plane D_SHEET behind the hole: signed distance s from the axis at which the
    ray meets the print (s < 0: it crossed behind the hole) against its impact parameter b."""
    out = []; hit = lambda p, y: np.cos(p) + D_SHEET * y[0]
    hit.terminal, hit.direction = True, -1
    for b in BC + np.geomspace(0.35, 40, 420):
        s = solve_ivp(lambda p, y: [y[1], -y[0] + 3 * y[0]**2], (0, 1.5 * np.pi), [0, 1 / b], events=hit, rtol=1e-10, atol=1e-12)
        if len(s.t_events[0]): out.append((np.sin(s.t_events[0][0]) / s.y_events[0][0][0], b))
    return np.array(out).T


S_, B_ = sheet_map()


def printed(xy, order=0):
    """Image (mm) of points of the print (M). order 1: the second, inverted image."""
    s = np.hypot(*xy.T); b = np.interp(s if order == 0 else -s, S_, B_, left=np.nan)
    return K * (b if order == 0 else -b)[:, None] * xy / s[:, None]


# ---- shapes as smooth functions: positive inside, zero on the edge
def sd(poly, X, Y):
    """Distance (mm) to a smooth closed curve, positive inside: which side is read off the direction of the nearest stretch."""
    p = densify(poly, 0.05); p = p[np.r_[True, np.hypot(*np.diff(p, axis=0).T) > 1e-9]][:-1]; t = np.roll(p, -1, 0) - np.roll(p, 1, 0)
    Q = np.column_stack([X.ravel(), Y.ravel()]); d, j = cKDTree(p).query(Q); q = Q - p[j]
    turn = np.sign(np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]))
    return (d * np.where(turn * (t[j, 0] * q[:, 1] - t[j, 1] * q[:, 0]) > 0, 1, -1)).reshape(X.shape)


def both(a, b, k):
    """Inside a and inside b, with the corner between them rounded over k mm."""
    h = np.maximum(k - np.abs(a - b), 0) / k; return np.minimum(a, b) - h * h * k / 4


def either(a, b, k):
    """Inside a or inside b, the corner between them filled by a smooth curve that leaves each edge k mm away, tangentially."""
    return -both(-a, -b, k)


def calm(F, X, Y, near, far, reach, late=0.0):
    """Closed lines that fill the shape F > 0, its own edge first. They are level lines of V = -reach log W, where W is 1 on the edge and
    decays inward (W = reach^2 Laplacian of W): beside the edge V is the distance to it, further in the lines relax into round loops
    over `reach` mm. Across the narrowest section, from the edge to the middle, the pitch opens smoothly from near to far mm,
    starting at the share `late` of the way, and is stretched a little so that the last loop closes evenly round the middle."""
    F = F.copy(); F[[0, -1]] = np.minimum(F[[0, -1]], -1e-3); F[:, [0, -1]] = np.minimum(F[:, [0, -1]], -1e-3)
    inside = F > 0; cell = X[0, 1] - X[0, 0]; idx = -np.ones(F.shape, int); idx[inside] = np.arange(inside.sum())
    r, c = np.nonzero(inside); k = idx[r, c]; f0 = F[r, c]; diag = np.full(len(k), (cell / reach)**2); rhs = np.zeros(len(k)); rows, cols, vals = [], [], []
    for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):                            # the edge is met where F = 0, not at a cell
        j, f1 = idx[r + dr, c + dc], F[r + dr, c + dc]; a = j >= 0; g = np.where(a, 1.0, 1 / np.maximum(f0 / np.maximum(f0 - f1, 1e-9), 0.1))
        diag += g; rhs[~a] += g[~a]; rows.append(k[a]); cols.append(j[a]); vals.append(np.full(a.sum(), -1.0))
    A = coo_matrix((np.concatenate(vals + [diag]), (np.concatenate(rows + [k]), np.concatenate(cols + [k]))), shape=(len(k),) * 2)
    V = np.minimum(F, 0) * 1.0; V[inside] = -reach * np.log(spsolve(A.tocsc(), rhs))
    P = np.column_stack([X[~inside], Y[~inside]]); m = np.unravel_index(V.argmax(), V.shape); mid = np.array([X[m], Y[m]])
    edge = P[np.hypot(*(P - mid).T).argmin()]; w = np.linspace(0, 1, 400)[:, None]; L = np.hypot(*(mid - edge))      # narrowest section
    line = RectBivariateSpline(Y[:, 0], X[0], V, kx=1, ky=1).ev((edge + (mid - edge) * w)[:, 1], (edge + (mid - edge) * w)[:, 0])
    at, gap = [0.0], lambda t: near + (far - near) * float(ramp(t / L, late, 1))
    while at[-1] + 1.25 * gap(at[-1]) <= L: at.append(at[-1] + gap(at[-1]))
    at = np.array(at) * L / (at[-1] + 0.5 * gap(at[-1])) if len(at) > 1 else np.array(at)
    levels = np.maximum.accumulate(np.interp(at, w[:, 0] * L, line)); levels[0] = 0
    return [level_lines(V, X, Y, [q], minlen=2.0) for q in levels]


def ramp(x, a, b): x = np.clip((x - a) / (b - a), 0, 1); return x * x * (3 - 2 * x)


def seen(form, front, X, Y, eps=0.03):
    """The edge of a form where the front one does not hide it: open lines that end lying on the front form's edge."""
    out, at = [], RectBivariateSpline(Y[:, 0], X[0], front, kx=1, ky=1)
    for q in level_lines(form, X, Y, [0.0], minlen=10):
        see = at.ev(q[:, 1], q[:, 0]) < -eps
        if see.all(): out.append(q); continue
        if np.hypot(*(q[0] - q[-1])) < 1e-6: s = int(np.argmin(see)); q = np.vstack([q[s:-1], q[:s + 1]]); see = np.r_[see[s:-1], see[:s + 1]]
        out += [q[a:b] for a, b in runs(see) if length([q[a:b]]) > 10]
    return out


def join(rim, lines):
    """Lines that go behind the disk, nearest first. They all bend to run along the rim; each ends where it has come to lie on the one before
    it (closer than JOIN, less than the width of the pen's line), so they flow together one by one and never pile up."""
    pool, out = [densify(rim, 0.05)], []
    for q in lines:
        q = densify(q, 0.05); free = cKDTree(np.vstack(pool)).query(q)[0] > JOIN; k = np.flatnonzero(free)
        if len(k) and (k[-1] - k[0]) * 0.05 > 14: q = q[max(k[0] - 1, 0):k[-1] + 2]; out.append(q); pool.append(q)
    return out


def swell(p, d):
    """Closed curve moved outward by d mm (d may vary along it)."""
    q = p[:-1]; t = np.roll(q, -1, 0) - np.roll(q, 1, 0); t /= np.hypot(*t.T)[:, None]; o = np.column_stack([t[:, 1], -t[:, 0]])
    q = q + (np.sign((o * q).sum()) * o) * np.broadcast_to(d, len(p))[:-1, None]; return np.vstack([q, q[:1]])


def crisp(q, k=0, tol=0.004):
    """The same closed line for the renderer, which keeps every second point of a 0.25 mm walk and so blunts round tips. Vertices
    are 0.1 to 0.5 mm apart, closest where the line bends; between two of them the path makes the detour that gets dropped.
    Line k starts k golden sections round its loop, so the points where the pen comes down do not line up."""
    if np.hypot(*(q[0] - q[-1])) > 1e-6: return q
    q = densify(q, 0.05); q = q[np.r_[True, np.hypot(*np.diff(q, axis=0).T) > 1e-9]]; z = (q[:, 0] + 1j * q[:, 1])[:-1]; z = np.roll(z, int(len(z) * (k * 0.618 % 1)))
    z = gaussian_filter1d(z.real, 2, mode="wrap") + 1j * gaussian_filter1d(z.imag, 2, mode="wrap"); f, b = np.roll(z, -4) - z, z - np.roll(z, 4)
    bend = maximum_filter1d(np.abs(np.angle(f * np.conj(b))) / np.maximum(np.abs(f), 1e-9), 15, mode="wrap"); z = np.r_[z, z[0]]; bend = np.r_[bend, bend[0]]
    a = np.r_[0, np.cumsum(np.abs(np.diff(z)))]; w = np.clip(np.sqrt(8 * tol / np.maximum(bend, 1e-9)), 0.1, 0.48)
    n = np.r_[0, np.cumsum(np.diff(a) / w[1:])]; t = np.interp(np.linspace(0, n[-1], int(np.ceil(n[-1])) + 1), n, a)
    v = np.interp(t, a, z.real) + 1j * np.interp(t, a, z.imag); v[-1] = v[0]; d = np.diff(v); c = np.abs(d)
    out = np.empty(2 * len(v) - 1, complex); out[::2] = v; out[1::2] = (v[1:] + v[:-1]) / 2 + 1j * d / c * np.sqrt(np.maximum(0.0625 - c * c / 4, 0))
    return np.column_stack([out.real, out.imag])


def size(s):
    """Radius (M) of the print's dot at distance s (M) from the axis: four bold steps."""
    d = K * np.interp(s, S_, B_); return next(a for far, a in SIZES if d <= far)


def loops(I0, I1):
    """The red loops: r = R0 + (R1 - R0) (u + m sin(2 pi BANDS u) / (2 pi BANDS)) for evenly spaced u. m = 0 on the near side (even spacing);
    it grows smoothly with the width of the disk on paper, so there the loops gather into bands and the white opens between them."""
    lane = cKDTree(densify(I1, 0.05)).query(I0)[0]; n = int(round(lane.min() / FRONT)); q = 2 * np.pi * BANDS
    m = GATHER[0] * ramp(lane / n, *GATHER[1:]); m = gaussian_filter1d(m[:-1], len(m) / 40, mode="wrap"); m = np.r_[m, m[0]]
    print("loops", n - 1, "mean pitch mm", lane.min() / n, lane.max() / n)
    return [orbit(R0 + (R1 - R0) * (u + m * np.sin(q * u) / q)) for u in np.linspace(0, 1, n + 1)[1:-1]]


def glow(ring, a0, a1, wide):
    """A line of the photon ring that leaves the curve ring(angle) by up to `wide` mm and lies on it at both ends."""
    a = np.radians(np.linspace(a0, a1, 1200)); d = np.degrees(a); r = ring(d) + wide * ramp(d, a0, a0 + 18) * (1 - ramp(d, a1 - 18, a1))
    return np.column_stack([r * np.cos(a), r * np.sin(a)])


flat = lambda L: [q for group in L for q in group]


def piece():
    # RED: the disk
    I0, I1 = orbit(R0), orbit(R1); red = loops(I0, I1)

    # BLACK: its rims, bold, and a little bolder where the ribbon opens
    def pitch(p, other):
        w = cKDTree(densify(other, 0.05)).query(p)[0]; w = (w - w.min()) / np.ptp(w)
        w = gaussian_filter1d(w[:-1], len(w) / 30, mode="wrap"); return RIM[0] + (RIM[1] - RIM[0]) * np.r_[w, w[0]]
    po, pi = pitch(I1, I0), pitch(I0, I1)
    black = [swell(I1, po * j) for j in range(NOUT)] + [swell(I0, -pi * j) for j in range(NIN)]
    OUT, IN = black[NOUT - 1], black[-1]

    # The hole: one dark disc behind the ribbon, seen through the ribbon's eye and again under it, with the photon ring round it
    lo, hi = IN.min(0) - 2, IN.max(0) + 2; X, Y = grid((*lo, *hi), 800); front = -sd(IN, X, Y); shade = BC * K - np.hypot(X, Y)
    red += seen(both(shade + 0.75, -front, EASE), front, X, Y); shade = both(shade, -front, EASE)
    one = lambda d: BC * K + 0.75 + 0 * d; two = lambda d: one(d) + 0.55 * ramp(d, 34, 52) * (1 - ramp(d, 160, 178))
    red += [glow(one, 34, 178, 0.55), glow(two, 56, 156, 0.55)]
    black += seen(shade, front, X, Y) + flat(calm(np.minimum(shade, -front - GLOW), X, Y, 0.45, 0.8, 9.0, 0.65)[1:])
    X, Y = grid((-64, -64, 62, 2), 1000); front = sd(OUT, X, Y); front = np.where(Y < 0, front, np.maximum(front, 5)); shade = BC * K - np.hypot(X, Y)
    red += seen(either(shade + FINE, front, 3.6), front, X, Y)
    for j, k in enumerate((2.6, 2.2, 1.8, 1.4)): f = either(shade - 0.6 * j, front, k); black += seen(f, front, X, Y)      # its outer rings run behind the disk,
    black += flat(calm(np.minimum(f, -front - GLOW), X, Y, FINE, 0.54, 1.0)[1:])                                         # the inner ones close in front of it
    # The second image of the same orbits, under the disk
    under = [seen(either(sd(orbit(r, 1), X, Y), front, k), front, X, Y) for r, k in zip(np.linspace(R0, R1, NUNDER), np.linspace(3.0, 6.0, NUNDER))]
    red += join(OUT, flat(under))

    # BLUE: the print
    x0, y0, x1, y1 = PAGE[0] - C[0], PAGE[1] - C[1], PAGE[2] - C[0], PAGE[3] - C[1]
    U, V = grid((x0 - 2, y0 - 2, x1 + 2, y1 + 2), 1300); disk = sd(OUT, U, V)
    o = OFF[0] * np.array([np.cos(np.radians(OFF[2])), np.sin(np.radians(OFF[2]))]); halo = o + OFF[1] * CIRC
    r1, r0 = np.hypot(*printed(halo).T), np.hypot(*printed(halo, 1).T); ang = np.arctan2(halo[:, 1], halo[:, 0]); back = np.mod(ang + np.pi, 2 * np.pi)
    r0 = np.interp(np.mod(ang, 2 * np.pi), np.sort(back), r0[np.argsort(back)], period=2 * np.pi); blue = []
    soft = 1.6 + np.maximum(2.6 * ramp(-V, -8, 8), 5.0 * ramp(U, 20, 60) * ramp(-V, -36, -22))     # short bends above, where it goes behind at a flat angle
    for w in np.linspace(0, 1, NRING):                                           # between the two images of its rim, evenly spaced
        r = r0 + w * (r1 - r0); ring = np.column_stack([r * np.cos(ang), r * np.sin(ang)]); ring[-1] = ring[0]
        line = either(sd(ring, U, V), disk, soft); blue += seen(line, disk, U, V)
        if w == 0: hole = line
    halo = np.minimum(line, -hole); blue = join(OUT, blue)
    ghost = np.maximum(sd(orbit(R1, 1), U, V), BC * K + 0.5 - np.hypot(U, V))
    room = np.minimum(np.minimum(-disk - AIR, -halo - 1.2), -ghost - 2.0); at = RectBivariateSpline(V[:, 0], U[0], room, kx=1, ky=1)

    def dot(c, a, order, whole=0):
        """Closed lines of one image of a print dot, or of the part of it one can see; None when too little is left."""
        rim = printed(c + a * CIRC, order)
        if not np.isfinite(rim).all(): return None
        p, q = rim.min(0), rim.max(0)
        if p[0] < x0 or p[1] < y0 or q[0] > x1 or q[1] > y1: return None
        s = np.hypot(*c); g = (1, -1)[order]; b = np.interp(g * np.array([s - a, s, s + a]), S_, B_) * K
        half = min(abs(b[2] - b[0]) / 2, b[1] * a / s)
        X, Y = grid((p[0] - 1, p[1] - 1, q[0] + 1, q[1] + 1), int((q[0] - p[0] + 2) / min(0.1, half / 10)))
        F = sd(rim, X, Y); full = (F > 0).sum(); see = at.ev(Y.ravel(), X.ravel()).reshape(X.shape)
        if whole and see[F > 0].min() < 0: return None
        if see[F > 0].min() < 0: F = both(F, see, 3.0)
        if (F > 0).sum() < 0.8 * full or F.max() < 0.75: return None
        return flat(calm(F, X, Y, 0.48, 0.60, max(0.6 * half, 0.6)))

    th = np.radians(TURN); u = np.array([np.cos(th), np.sin(th)]); v = np.array([-u[1], u[0]])
    for i in range(-22, 23):
        for j in range(-22, 23):
            if i == j == 0: continue
            c = o + P_DOT * (i * u + j * (0.5 * u + np.sqrt(0.75) * v)); a = size(np.hypot(*c))
            for k, whole in ((1, 1), (0.92, 1), (0.84, 1), (0.76, 1), (0.66, 1), (0.58, 1), (1, 0)):       # rather a little smaller than partly hidden
                L = dot(c, a * k, 0, whole)
                if L: blue += L; break
            if np.hypot(*c) < NEAR: blue += dot(c, a, 1) or []
    out = [("print", BLUE, blue), ("disk light", RED, red), ("no light", BLACK, black)]
    for name, _, L in out: print(name, len(L), "strokes", round(length(L) / 1000, 1), "m", "open", sum(np.hypot(*(p[0] - p[-1])) > 1e-6 for p in L))
    return {"layers": [(name, colour, [crisp(p, k) + C for k, p in enumerate(L)]) for name, colour, L in out], "bounds": PAGE}
