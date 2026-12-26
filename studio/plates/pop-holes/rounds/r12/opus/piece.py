"""POP HOLES r12: the r05 poster, line for line in the same places, redrawn so that every line is a closed loop.
World units = mm on a 267 x 180 sheet.

Every form is a smooth function F, positive inside; a form that passes behind the disk is F joined smoothly (`both`) with the
distance to the disk's edge, so its lines turn along that edge instead of being cut by it.

RED   = light from the disk: six stripes of gas between 6M and 12M, each as thick as the flux that reaches us, and the second
        image: exact isoradials that turn and close in front of the rim.
BLUE  = light from a round halftone print behind the hole: level lines of one function, the distance ON THE PRINT to the nearest
        dot's centre, seen through the exact lens map. The dot on the axis arrives as a ring.
BLACK = no light: the shadow (3 sqrt 3 M) in the two parts one can see, and the bold rims on the disk's exact edges."""
from lens import *
from field import *
from scipy.integrate import solve_ivp
from scipy.interpolate import LinearNDInterpolator, RectBivariateSpline
from scipy.ndimage import gaussian_filter1d, maximum_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

TILT, ROLL = 76.0, 17.0                            # camera inclination and roll, degrees (r05)
R0, R1, K = 6.0, 12.0, 7.3                         # disk rims in M; mm per M (r05)
C = np.array([117.0, 93.0])                        # the hole on the sheet, mm (r05)
RIM, NOUT, NIN = (0.465, 0.56), 6, 5               # black rims: pitch on the near side and in the lobes; passes
NS, GAP, FULL, THIN = 6, 1.15, 4.0, 0.48           # red stripes, least paper between, fullest and thinnest stripe, mm (r05)
STEPS = (0.47, 0.50, 0.58, 0.70, 0.85)             # inside a stripe: distance from each loop to the next, mm
D_SHEET, P_DOT = 21.5, 1.90                        # print: distance behind the hole, lattice pitch (M) (r05)
A0, A1 = 0.74, 0.50                                # print: dot radius on the axis and at the far rim (M) (r05)
SPOT_C, SPOT_R, SPOT_A = 6.0, 5.6, -6.0            # print: its centre (M from the axis), its radius, its direction (deg) (r05)
AIR = 0.8                                          # white in front of a hidden form, mm
HOLE = (0.465, 0.57, 5.0, 0.35)                    # shadow: pitch at the edge and in the middle (mm), reach (mm), where it starts to open
LENS = (0.47, 0.49, 1.2)                           # the same for the part below the disk
DOT = (0.46, 0.54)                                 # dots: pitch at the edge and in the middle, mm
TIP = 0.18                                         # half-width (mm) at which a crescent closes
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


def on_print(X, Y):
    """The point of the print (M) seen at the sheet point (X, Y) mm; nan inside the shadow and beyond the table."""
    b = np.hypot(X, Y) / K; o = np.argsort(B_); s = np.interp(b, B_[o], S_[o], left=np.nan, right=np.nan)
    return s * X / (b * K), s * Y / (b * K)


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
    while at[-1] + 1.5 * gap(at[-1]) <= L: at.append(at[-1] + gap(at[-1]))
    at = np.array(at) * L / (at[-1] + 0.5 * gap(at[-1])) if len(at) > 1 else np.array(at)
    levels = np.maximum.accumulate(np.interp(at, w[:, 0] * L, line)); levels[0] = 0
    return [level_lines(V, X, Y, [q], minlen=2.0) for q in levels]


def ramp(x, a, b): x = np.clip((x - a) / (b - a), 0, 1); return x * x * (3 - 2 * x)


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


flat = lambda L: [q for group in L for q in group]


def place_open(r, phi):
    """Image (mm) of the disk points (r, phi), first image; r may vary along the curve."""
    psi = np.arccos(-np.sin(phi) * np.sin(INC)); d = np.column_stack([np.cos(phi), np.sin(phi) * np.cos(INC)]); d /= np.hypot(*d.T)[:, None]
    return K * B.ev(np.broadcast_to(r, phi.shape), psi)[:, None] * d @ ROT


def place(r, phi): q = place_open(r, phi); q[-1] = q[0]; return q                # phi runs once round: closed


def flux(r, phi):
    """Observed flux of the disk at (r, phi): Novikov-Thorne emission with gravitational redshift and Doppler beaming."""
    q = place(r, phi) @ ROT.T / K; r = np.full(len(phi), float(r))
    z = redshift_vec(r, np.arctan2(q[:, 0], -q[:, 1]), INC, 1.0, np.hypot(*q.T)); return np.nan_to_num(flux_observed_vec(r, 1.0, z))


def stripes():
    """The disk as NS stripes of gas, each centred on an exact isoradial and as thick as the observed flux there (r05's widths).
    Two edges run right round. Inside, crescents nest where there is room; from loop to loop the step grows (STEPS), so a
    stripe is tight at its edges and opens towards its middle. Each crescent closes with a round tip."""
    phi = np.linspace(0, 2 * np.pi, 6001); e = np.linspace(R0, R1, NS + 1); mid = (e[1:] + e[:-1]) / 2
    F = np.array([flux(m, phi) for m in mid]); F /= np.percentile(F, 97); out = []; far = 4500
    for m, a, b, f in zip(mid, e[:-1], e[1:], F):
        c = place(m, phi); lane = sum(cKDTree(densify(place(x, phi), 0.05)).query(c)[0] for x in (a, b))
        w = np.clip(FULL * np.tanh(lane * np.clip(f, 0, 1)**0.8 / FULL), THIN, np.maximum(lane - GAP, THIN))
        w = gaussian_filter1d(w[:-1], 25, mode="wrap"); w = np.r_[w, w[0]]
        at = lambda h: m + h / lane * (b - a)
        out += [place(at(-w / 2), phi), place(at(w / 2), phi)]; deep = 0.0
        for step in STEPS:
            deep += step; h = w / 2 - deep; idx = np.arange(far, far + 6000) % 6000
            for i0, i1 in runs(h[idx] > TIP):
                s = idx[i0:i1]; y = np.sqrt(h[s]**2 - TIP**2)
                if i1 - i0 < 60 or y.max() < 0.24: continue
                q = np.vstack([place_open(m + y / lane[s] * (b - a), phi[s]), place_open(m - y / lane[s] * (b - a), phi[s])[::-1]])
                if length([q]) > 20: out.append(np.vstack([q, q[:1]]))
    return out


def second_image(below):
    """The second image of the disk: closed level lines of the smaller of two things, how far r is from the 6M and 12M rims
    and the distance to the edge of the disk in front. Along the band the lines are r05's exact isoradials 12M, 11.5M ... 6M
    (the lens itself packs them at the outside and opens them inwards); at the ends they turn into one another."""
    X, Y, see = below; r = np.linspace(5.4, 13.2, 80); q = [orbit(x, 1, 1500)[:-1] for x in r]
    rad = LinearNDInterpolator(np.vstack(q), np.repeat(r, 1500))(X, Y)
    F = np.where(np.isfinite(rad), (1 - np.abs(rad - 9) / 3) * 6.5, -3.0)            # counts loops: 0 at the rims, 6.5 at 9M
    F = both(F, see / 0.58, 4.0)
    return [p for k in range(7) for p in level_lines(F, X, Y, [k + 1e-6], minlen=4.0)]


def piece():
    I0, I1 = orbit(R0), orbit(R1)
    def pitch(p, other):
        w = cKDTree(densify(other, 0.05)).query(p)[0]; w = (w - w.min()) / np.ptp(w)
        w = gaussian_filter1d(w[:-1], len(w) / 30, mode="wrap"); return RIM[0] + (RIM[1] - RIM[0]) * np.r_[w, w[0]]
    po, pi = pitch(I1, I0), pitch(I0, I1)
    black = [swell(I1, po * j) for j in range(NOUT)] + [swell(I0, -pi * j) for j in range(NIN)]
    OUT, IN = black[NOUT - 1], black[-1]; red, blue = stripes(), []

    # in the eye of the disk: the shadow, and the thin top of the second image as one closed sliver
    G0, G1, GT = orbit(R0, 1), orbit(R1, 1), orbit(6.4, 1)
    lo, hi = IN.min(0) - 2, IN.max(0) + 2; X, Y = grid((*lo, *hi), 1100); eye = sd(IN, X, Y) - AIR
    black += flat(calm(both(BC * K - np.hypot(X, Y), eye, 2.5), X, Y, *HOLE))
    top = np.minimum(sd(G1, X, Y), -sd(GT, X, Y)) - 0.75 * np.exp(-(np.maximum(eye, 0) / 4.6)**2)  # tapers to a point before the rim
    red += level_lines(np.minimum(top, eye), X, Y, [0.0], minlen=8.0)

    # under the disk: the rest of the shadow, and the second image
    lo, hi = G1.min(0) - 2, G1.max(0) + 2; X, Y = grid((*lo, *hi), 1100); below = np.where(Y < 0, -sd(OUT, X, Y), -9.0) - AIR
    black += flat(calm(both(BC * K - np.hypot(X, Y), below, 1.5), X, Y, *LENS))
    red += second_image((X, Y, below))

    # BLUE: the print
    U, V = grid((-119, -95, 152, 89), 1300); disk = -sd(OUT, U, V) - AIR
    clear = np.minimum(np.maximum(-sd(G1, U, V), sd(G0, U, V)), np.hypot(U, V) - BC * K)
    spl = lambda F: RectBivariateSpline(V[:, 0], U[0], F, kx=1, ky=1)
    seen, free = spl(disk), spl(clear)

    def dot(c, a, box):
        """Loops of the dot (centre c, radius a on the print) inside a box of the sheet, turning along the disk where it hides them."""
        n = int(np.clip((box[2] - box[0]) / 0.07, 150, 1500)); X, Y = grid(box, n); px, py = on_print(X, Y)
        q = np.nan_to_num(1 - np.hypot(px - c[0], py - c[1]) / a, nan=-1.0); q = np.maximum(q, -1.0)
        edge = np.vstack([X[q <= 0], Y[q <= 0]]).T; whole = cKDTree(edge).query(np.column_stack([X[q > 0], Y[q > 0]]))[0].max()
        see = seen.ev(Y.ravel(), X.ravel()).reshape(X.shape); F = q * whole; on = q > 0
        if see[on].min() < 1.5: F = both(F, see, min(2.0, 1.2 * whole))
        return X, Y, F, on, whole, free.ev(Y[F > 0], X[F > 0]), see

    def loops(X, Y, F, whole):
        """Level lines from the edge inwards; the pitch opens from DOT[0] to DOT[1] and the last loop closes round the middle."""
        top = F.max(); at = [0.0]; gap = lambda t: DOT[0] + (DOT[1] - DOT[0]) * t / top
        while at[-1] + 1.5 * gap(at[-1]) <= top: at.append(at[-1] + gap(at[-1]))
        at = np.array(at) * top / (at[-1] + 0.55 * gap(at[-1])) if len(at) > 1 else at
        return [p for v in at for p in level_lines(F, X, Y, [v + 1e-6], minlen=1.2)]

    hi = np.interp(A0, S_, B_) * K; X, Y, F, on, whole, *_ = dot((0, 0), A0, (-hi - 1, -hi - 1, hi + 1, hi + 1)); blue += loops(X, Y, F, whole)
    th = np.radians(SPOT_A); u = np.array([np.cos(th), np.sin(th)]); v = np.array([-u[1], u[0]])
    for i in range(-14, 15):
        for j in range(-14, 15):
            c = P_DOT * (i * u + j * (0.5 * u + np.sqrt(0.75) * v)); s = np.hypot(*c)
            if (i == j == 0) or np.hypot(*(c - SPOT_C * u)) > SPOT_R: continue
            a = A0 + (A1 - A0) * s / (SPOT_C + SPOT_R)
            for order in (0, 1):
                rim = printed(c + a * CIRC, order)
                if not np.isfinite(rim).all(): continue
                X, Y, F, on, whole, room, see = dot(c, a, (*(rim.min(0) - .6), *(rim.max(0) + .6)))
                vis = on & (see > 0)                                              # the same choice of dots as r05
                peak = np.minimum((1 - np.hypot(*(np.array(on_print(X[vis], Y[vis])) - c[:, None])) / a) * whole, see[vis]).max() if vis.any() else 0
                if whole < 0.85 or vis.sum() < (0.8 if order else 0.36) * on.sum() or peak < 0.6 * whole or (room < 1.2).any(): continue
                blue += loops(X, Y, F, whole)
    out = [("print", BLUE, blue), ("disk light", RED, red), ("no light", BLACK, black)]
    for name, _, L in out: print(name, len(L), "strokes", round(length(L) / 1000, 1), "m", "open", sum(np.hypot(*(p[0] - p[-1])) > 1e-6 for p in L))
    return {"layers": [(name, colour, [crisp(p, k) + C for k, p in enumerate(L)]) for name, colour, L in out], "bounds": PAGE}
