"""POP HOLES r10: one hole, three fat bands of hot gas, one round print of big dots. World units = mm on a 267 x 180 sheet.

One rule makes every solid on the sheet: a form is a smooth function F (positive inside, zero on its true edge) and `calm` fills it with
closed level lines that start as the edge and relax inwards. No line stops anywhere, so nothing is cut and nothing can crash.

RED   = light from the disk. Three bands of gas between 6M and 12M; each lies between two exact lensed curves and is as thick as the
        observed flux (Doppler beaming and redshift included), so the approaching left side is fat. Under the disk its second image.
BLACK = no light: the shadow, in the two parts one can see, and the bold rims of the disk (6M and 12M).
BLUE  = a round halftone print behind the hole, in four dot sizes, carried by the exact lens map. One dot covers the axis: it is
        the Einstein ring."""
from lens import *
from field import *
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import gaussian_filter1d, maximum_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

TILT, ROLL = 73.0, 17.0                            # camera inclination and roll, degrees
R0, R1, K = 6.0, 12.0, 7.3                         # disk rims in M; mm per M
C = np.array([108.0, 91.0])                        # the hole on the sheet, mm
BANDS, WHOLE = 3, 3                                # bands of gas; pairs of lines in each that run right round
SHARE, NARROW = (0.45, 0.78), 2.80                 # share of its lane a band fills at the faintest and brightest place; its least width, mm
OPEN = (1.04, 0.60)                                # widest pitch inside a band at the faintest and the brightest place, mm
RIM, NOUT, NIN = (0.475, 0.56), 8, 6               # black rims: pitch of the passes on the near side and in the lobes; passes
AIR = 1.0                                          # white in front of a hidden form, mm
D_SHEET, P_DOT, TURN = 21.5, 2.55, 21.0            # print: distance behind the hole and lattice pitch (M), rotation (deg)
OFF = (0.62, 1.02, 70.0)                           # print: the dot that covers the axis: its distance and radius (M), direction (deg)
SPOT, SPOT_R = (4.8, 6.0), 10.6                    # the print is round: its centre (M from the axis, deg) and radius (M)
SIZES = ((5.8, 1.04), (8.0, 0.82), (9.4, 0.58), (10.7, 0.36))   # dot radius (M) out to each distance from the print's centre (M)
CLEAR = 2.2                                        # white between a dot and any other form, mm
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


def bands():
    """The bands of gas as closed lines r(phi). A band is centred in its lane and as wide as a share of it set by the flux. WHOLE pairs of
    lines run right round, evenly spread, so the lens opens and closes them; where the pitch would pass OPEN (tighter where the gas
    is brighter) it stops growing, and the room that is left in the middle fills with nested crescents."""
    phi = np.linspace(0, 2 * np.pi, 6001); e = np.linspace(R0, R1, BANDS + 1); mid = (e[1:] + e[:-1]) / 2
    F = [flux(m, phi) for m in mid]; top = np.percentile(F, 98); out = []; far = int(np.argmin(np.abs(phi - 1.5 * np.pi)))
    for m, a, b, f in zip(mid, e[:-1], e[1:], F):
        c = place(m, phi); lane = sum(cKDTree(densify(place(x, phi), 0.05)).query(c)[0] for x in (a, b))
        f = np.clip(f / top, 0, 1)**0.7; g = lambda v: (lambda q: np.r_[q, q[0]])(gaussian_filter1d(v[:-1], 60, mode="wrap"))
        w = g(np.maximum((SHARE[0] + np.ptp(SHARE) * f) * lane, NARROW)); most = OPEN[0] + (OPEN[1] - OPEN[0]) * f
        even = w / (2 * WHOLE - 1); p = g(1 / (even**-8 + most**-8)**0.125)
        at = lambda h: m + h / lane * (b - a)                                    # h: mm from the middle of the band
        for k in range(30):
            h = w / 2 - k * p
            if k < WHOLE: out += [place(at(-h), phi), place(at(h), phi)]; continue
            idx = np.arange(far, far + 6000) % 6000; on = [q for q in runs(h[idx] > 0) if q[1] - q[0] > 60]
            if not on: break
            for i0, i1 in on:
                s = idx[i0:i1]; y = np.sqrt(h[s]**2 + 0.3 * h[s])                # a slightly round tip
                q = np.vstack([place_open(at(0)[s] + y / lane[s] * (b - a), phi[s]), place_open(at(0)[s] - y / lane[s] * (b - a), phi[s])[::-1]])
                if y.max() > 0.55: out.append(np.vstack([q, q[:1]]))
        print("lane", lane.min().round(2), lane.max().round(2), "band", w.min().round(2), w.max().round(2), "pitch", p.min().round(2), p.max().round(2))
    return out


def crescent(r0, wide, a0, a1):
    """The photon ring as a closed crescent outside radius r0 (mm): `wide` in the middle, thin at the ends; a second loop inside it."""
    t = np.linspace(0, 1, 1500); a = np.radians(a0 + (a1 - a0) * t); w = wide * np.sin(np.pi * t)**0.6; out = []
    for s in (0.0, 0.5):
        h = w / 2 - s; on = h > 0; h = h[on]; e = np.column_stack([np.cos(a[on]), np.sin(a[on])]); m = (r0 + wide / 2)
        q = np.vstack([(m + h)[:, None] * e, ((m - h)[:, None] * e)[::-1]]); out.append(np.vstack([q, q[:1]]))
    return out


def piece():
    # BLACK: the rims of the disk, bold, and bolder where the ribbon opens
    I0, I1 = orbit(R0), orbit(R1)
    def pitch(p, other):
        w = cKDTree(densify(other, 0.05)).query(p)[0]; w = (w - w.min()) / np.ptp(w)
        w = gaussian_filter1d(w[:-1], len(w) / 30, mode="wrap"); return RIM[0] + (RIM[1] - RIM[0]) * np.r_[w, w[0]]
    po, pi = pitch(I1, I0), pitch(I0, I1)
    black = [swell(I1, po * j) for j in range(NOUT)] + [swell(I0, -pi * j) for j in range(NIN)]
    OUT, IN = black[NOUT - 1], black[-1]; red, blue = [], []

    # RED: the bands of gas
    red += bands()

    # The forms behind the disk, each drawn as the part one can see. Shadow and photon ring in the eye of the disk
    G0, G1 = orbit(R0, 1), orbit(R1, 1)
    lo, hi = IN.min(0) - 2, IN.max(0) + 2; X, Y = grid((*lo, *hi), 900); eye = sd(IN, X, Y); shade = BC * K - np.hypot(X, Y)
    black += flat(calm(both(shade, eye - AIR, 2.5), X, Y, 0.47, 0.74, 10.0, 0.35))
    red += crescent(BC * K + 0.6, 1.55, 21, 193)
    # under the disk: the rest of the shadow, and the second image of the disk
    lo, hi = G1.min(0) - 2, G1.max(0) + 2; X, Y = grid((*lo, *hi), 1000); below = np.where(Y < 0, -sd(OUT, X, Y), -9.0) - AIR
    black += flat(calm(both(BC * K - np.hypot(X, Y), below, 1.5), X, Y, 0.47, 0.55, 1.5))
    red += flat(calm(both(np.minimum(sd(G1, X, Y), -sd(G0, X, Y)), below, 2.0), X, Y, 0.48, 0.62, 3.0))

    # BLUE: the print. First the dot on the axis, the Einstein ring
    x0, y0, x1, y1 = PAGE[0] - C[0], PAGE[1] - C[1], PAGE[2] - C[0], PAGE[3] - C[1]
    U, V = grid((x0 - 2, y0 - 2, x1 + 2, y1 + 2), 1500); disk = sd(OUT, U, V)
    o = OFF[0] * np.array([np.cos(np.radians(OFF[2])), np.sin(np.radians(OFF[2]))]); halo = o + OFF[1] * CIRC
    halo = np.minimum(sd(printed(halo), U, V), -sd(printed(halo, 1), U, V))
    blue += flat(calm(both(halo, -disk - AIR, 2.0), U, V, 0.48, 0.62, 2.0))
    ghost = np.maximum(sd(G1, U, V), BC * K + 0.5 - np.hypot(U, V))
    room = np.minimum(np.minimum(-disk, -halo), -ghost) - CLEAR; at = RectBivariateSpline(V[:, 0], U[0], room, kx=1, ky=1)

    def dot(c, a, order):
        """Closed lines of one image of a print dot, or of the part of it one can see; None when too little is left."""
        rim = printed(c + a * CIRC, order)
        if not np.isfinite(rim).all(): return None
        p, q = rim.min(0), rim.max(0)
        if p[0] < x0 or p[1] < y0 or q[0] > x1 or q[1] > y1: return None
        X, Y = grid((p[0] - 1, p[1] - 1, q[0] + 1, q[1] + 1), int(np.clip((q[0] - p[0] + 2) / 0.09, 120, 700)))
        F = sd(rim, X, Y); full = (F > 0).sum(); see = at.ev(Y.ravel(), X.ravel()).reshape(X.shape)
        if see[F > 0].min() < 0: F = both(F, see, 3.0)
        if (F > 0).sum() < 0.72 * full or F.max() < (0.8, 1.2)[order]: return None
        return flat(calm(F, X, Y, 0.49, 0.62, max(0.6 * F.max(), 0.7)))

    th = np.radians(TURN); u = np.array([np.cos(th), np.sin(th)]); v = np.array([-u[1], u[0]])
    mid = SPOT[0] * np.array([np.cos(np.radians(SPOT[1])), np.sin(np.radians(SPOT[1]))])
    for i in range(-12, 13):
        for j in range(-12, 13):
            c = o + P_DOT * (i * u + j * (0.5 * u + np.sqrt(0.75) * v)); s = np.hypot(*(c - mid))
            if i == j == 0 or s > SPOT_R: continue
            a = next(a for far, a in SIZES if s <= far)
            for order in (0, 1): blue += dot(c, a, order) or []
    out = [("print", BLUE, blue), ("disk light", RED, red), ("no light", BLACK, black)]
    for name, _, L in out: print(name, len(L), "strokes", round(length(L) / 1000, 1), "m", "open", sum(np.hypot(*(p[0] - p[-1])) > 1e-6 for p in L))
    return {"layers": [(name, colour, [crisp(p, k) + C for k, p in enumerate(L)]) for name, colour, L in out], "bounds": PAGE}
