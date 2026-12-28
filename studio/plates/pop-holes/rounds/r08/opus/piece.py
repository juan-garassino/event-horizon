"""POP HOLES r08: one hole, one printed sky, and only whole lines. World units = mm on a 267 x 180 sheet.

Every line on the sheet is closed: nothing stops anywhere.
RED   = light from the disk. The ribbon is the exact image of evenly spaced circular orbits, 6M to 12M; the lens alone opens
        and closes their spacing. Under the disk, its second image; round the shadow, the photon ring.
BLACK = no light: the shadow, drawn as the two parts one can see, and the bold rims of the disk (6M and 12M).
BLUE  = a halftone print behind the hole. Each dot is printed as graded rings and the lens carries every ring exactly.
        One dot sits just off the axis, so the hole splits it into the two great arcs that face each other."""
from lens import *
from field import *
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import gaussian_filter1d, binary_erosion, maximum_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

TILT, ROLL = 74.0, 17.0                            # camera inclination and roll, degrees
R0, R1, K = 6.0, 12.0, 7.3                         # disk rims in M; mm per M
C = np.array([110.0, 90.0])                        # the hole on the sheet, mm
TIGHT = 0.48                                       # the tightest pitch of the orbits (on the near side), mm
RIM, NOUT, NIN = (0.46, 0.56), 6, 5                # black rims: pitch of the passes on the near side and in the lobes; passes
AIR = 0.9                                          # white kept in front of a hidden form, mm
D_SHEET, P_DOT, TURN = 21.5, 2.05, 26.4            # print: distance behind the hole and lattice pitch (M), rotation (deg)
OFF = (1.00, 107.0)                                # print: the lattice point nearest the axis lies this far from it (M, deg)
A0, FADE = 0.80, (92.0, 176.0, 0.17)               # dot radius near the axis (M); from ... to image radius (mm) dots shrink to 0.15 M
LEAN = 0.06                                        # how far the rings in a dot are pushed towards the hole (share of its radius)
NEAR = 8.0                                         # second images are drawn for dots up to this distance from the axis (M)
PAGE = (0.0, 0.0, 267.0, 180.0)
INC = np.radians(TILT)
_x, _w = np.polynomial.legendre.leggauss(400)
T = np.linspace(0, 2 * np.pi, 1441)
CIRC = np.column_stack([np.cos(T), np.sin(T)])


# ---- exact Schwarzschild lens maps (same quadratures and orbit integration as r05 to r07)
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
    """Distance (mm) to a closed curve, positive inside."""
    Q = np.column_stack([X.ravel(), Y.ravel()])
    d = cKDTree(densify(poly, 0.05)).query(Q)[0]
    return np.where(Path(poly).contains_points(Q), d, -d).reshape(X.shape)


def both(a, b, k=2.5):
    """Inside a and inside b, with the corner between them rounded over k mm."""
    h = np.maximum(k - np.abs(a - b), 0) / k; return np.minimum(a, b) - h * h * k / 4


def calm(F, X, Y, near, far, reach):
    """Closed lines that fill the shape F > 0. They are level lines of V = -reach log W, where W is 1 on the outline and decays
    inward (W = reach^2 Laplacian of W): beside the outline V is the distance to it, further in the lines relax into round
    loops over `reach` mm. The spacing opens from `near` at the outline to `far` in the middle."""
    ny, nx = F.shape; inside = F > 0; cell = X[0, 1] - X[0, 0]; idx = -np.ones(F.shape, int); idx[inside] = np.arange(inside.sum())
    r, c = np.nonzero(inside); k = idx[r, c]; f0 = F[r, c]; diag = np.full(len(k), (cell / reach)**2); rhs = np.zeros(len(k)); rows, cols, vals = [], [], []
    for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):                            # the outline is met where F = 0, not at a cell
        j, f1 = idx[r + dr, c + dc], F[r + dr, c + dc]; a = j >= 0; g = np.where(a, 1.0, 1 / np.maximum(f0 / np.maximum(f0 - f1, 1e-9), 0.1))
        diag += g; rhs[~a] += g[~a]; rows.append(k[a]); cols.append(j[a]); vals.append(np.full(a.sum(), -1.0))
    A = coo_matrix((np.concatenate(vals + [diag]), (np.concatenate(rows + [k]), np.concatenate(cols + [k]))), shape=(len(k),) * 2)
    V = np.minimum(F, 0) * 1.0; V[inside] = -reach * np.log(spsolve(A.tocsc(), rhs)); G = np.hypot(*np.gradient(V, cell))
    core = binary_erosion(inside, iterations=3); u, g = V[core], G[core]; o = np.argsort(u); u, g = u[o], np.maximum.accumulate(g[o][::-1])[::-1]
    levels, v, top = [], 0.0, u[-1]
    while v < top * 0.9995:
        levels.append(v); v += (near + (far - near) * v / top) * g[min(np.searchsorted(u, v), len(g) - 1)]
    return level_lines(V, X, Y, levels, minlen=3.5 * far)


def outlines(F, X, Y, least=12.0): return level_lines(F, X, Y, [0.0], minlen=least)


def swell(p, d):
    """Closed curve moved outward by d mm (d may vary along it)."""
    q = p[:-1]; t = np.roll(q, -1, 0) - np.roll(q, 1, 0); t /= np.hypot(*t.T)[:, None]; o = np.column_stack([t[:, 1], -t[:, 0]])
    q = q + (np.sign((o * q).sum()) * o) * np.broadcast_to(d, len(p))[:-1, None]; return np.vstack([q, q[:1]])


def crisp(q, k=0, tol=0.004):
    """The same closed line for the renderer, which keeps every second point of a 0.25 mm walk and so blunts round tips. Vertices
    are 0.1 to 0.5 mm apart, closest where the line bends; between two of them the path makes the detour that gets dropped.
    Line k starts k golden sections round its loop, so the points where the pen comes down do not line up."""
    q = densify(q, 0.05); q = q[np.r_[True, np.hypot(*np.diff(q, axis=0).T) > 1e-9]]; z = (q[:, 0] + 1j * q[:, 1])[:-1]; z = np.roll(z, int(len(z) * (k * 0.618 % 1)))
    z = gaussian_filter1d(z.real, 2, mode="wrap") + 1j * gaussian_filter1d(z.imag, 2, mode="wrap"); f, b = np.roll(z, -4) - z, z - np.roll(z, 4)
    bend = maximum_filter1d(np.abs(np.angle(f * np.conj(b))) / np.maximum(np.abs(f), 1e-9), 15, mode="wrap"); z = np.r_[z, z[0]]; bend = np.r_[bend, bend[0]]
    a = np.r_[0, np.cumsum(np.abs(np.diff(z)))]; w = np.clip(np.sqrt(8 * tol / np.maximum(bend, 1e-9)), 0.1, 0.48)
    n = np.r_[0, np.cumsum(np.diff(a) / w[1:])]; t = np.interp(np.linspace(0, n[-1], int(np.ceil(n[-1])) + 1), n, a)
    v = np.interp(t, a, z.real) + 1j * np.interp(t, a, z.imag); v[-1] = v[0]; d = np.diff(v); c = np.abs(d)
    out = np.empty(2 * len(v) - 1, complex); out[::2] = v; out[1::2] = (v[1:] + v[:-1]) / 2 + 1j * d / c * np.sqrt(np.maximum(0.0625 - c * c / 4, 0))
    return np.column_stack([out.real, out.imag])


def size(s):
    """Radius (M) of the print's dot at distance s (M) from the axis."""
    x = np.clip((K * np.interp(s, S_, B_) - FADE[0]) / (FADE[1] - FADE[0]), 0, 1); return A0 + (FADE[2] - A0) * x


def rings(half, near=0.47, far=0.62):
    """Radii (share of the dot) of the rings printed in a dot whose image is 2 * half mm across at its narrowest. Their pitch opens
    from near to far towards the middle. They are pushed LEAN of the way to the hole; near is the pitch on that side."""
    law = lambda n: np.linspace(near, far, n + 1)[:n] / (1 - LEAN) if n > 1 else np.array([near / (1 - LEAN)])
    n = 1
    while law(n + 1)[:-1].sum() + 0.6 * law(n + 1)[-1] <= half: n += 1
    g = law(n); return 1 - np.r_[0, np.cumsum(g[:-1])] / (g[:-1].sum() + 0.6 * g[-1]) if n > 1 else [1.0]


def piece():
    # RED: the disk. Orbits evenly spaced in radius, as many as the narrow near side can hold
    I0, I1 = orbit(R0), orbit(R1); band = cKDTree(densify(I1, 0.05)).query(I0)[0]
    n = int(band.min() / TIGHT); red = [orbit(r) for r in np.linspace(R0, R1, n + 1)[1:-1]]
    print("orbits", n - 1, "pitch mm", band.min() / n, band.max() / n)

    # BLACK: its rims, bold, and a little bolder where the ribbon opens
    def pitch(p, other):
        w = cKDTree(densify(other, 0.05)).query(p)[0]; w = (w - w.min()) / np.ptp(w)
        w = gaussian_filter1d(w[:-1], len(w) / 30, mode="wrap"); return RIM[0] + (RIM[1] - RIM[0]) * np.r_[w, w[0]]
    po, pi = pitch(I1, I0), pitch(I0, I1)
    black = [swell(I1, po * j) for j in range(NOUT)] + [swell(I0, -pi * j) for j in range(NIN)]
    OUT, IN = black[NOUT - 1], black[-1]

    # The forms behind the disk, each drawn as the part one can see: its own closed lines, turning before the rim
    G0, G1, shade = orbit(R0, 1), orbit(R1, 1), BC * K * CIRC
    lo, hi = IN.min(0) - 2, IN.max(0) + 2; X, Y = grid((*lo, *hi), 700); eye = sd(IN, X, Y)
    for k in range(2):                                                          # photon ring: closes under the shadow's visible part
        red += outlines(both(sd(G1 if k == 0 else G0, X, Y), eye - AIR - 0.5 * k), X, Y)
    black += calm(both(sd(shade, X, Y), eye - AIR - 1.2), X, Y, 0.47, 0.8, 12.0)
    lo, hi = G1.min(0) - 2, G1.max(0) + 2; X, Y = grid((*lo, *hi), 700); below = np.where(Y < 0, -sd(OUT, X, Y), -9.0) - AIR
    black += calm(both(sd(shade, X, Y), below), X, Y, 0.47, 0.6, 3.5)
    red += calm(both(both(sd(G1, X, Y), -sd(G0, X, Y)), below, 5.0), X, Y, 0.48, 0.7, 4.0)

    # BLUE: the print
    X, Y = grid((-118, -98, 164, 98), 941); at = lambda F: RectBivariateSpline(Y[:, 0], X[0], F, kx=1, ky=1)
    away = at(-sd(OUT, X, Y)); clear = at(-np.maximum(sd(G1, X, Y), sd(shade, X, Y)))
    x0, y0, x1, y1 = PAGE[0] - C[0], PAGE[1] - C[1], PAGE[2] - C[0], PAGE[3] - C[1]
    def dot(c, a, order, cut=False):
        """Closed lines of one image of a print dot; None when it does not fit."""
        rim = printed(c + a * CIRC, order)
        if not np.isfinite(rim).all(): return None
        p, q = rim.min(0), rim.max(0)
        if p[0] < x0 or p[1] < y0 or q[0] > x1 or q[1] > y1 or clear.ev(rim[:, 1], rim[:, 0]).min() < 1.3: return None
        s = np.hypot(*c); g = (1, -1)[order]; b = np.interp(g * np.array([s - a, s, s + a]), S_, B_) * K
        half = min(abs(b[2] - b[0]) / 2, b[1] * a / s); free = away.ev(rim[:, 1], rim[:, 0])
        if half < 0.95 and order == 0: return None
        if free.min() > AIR:                                                     # whole: rings, crowded on the side of the hole
            return [printed(c * (1 - LEAN * a * (1 - k) / s) + a * k * CIRC, order) for k in rings(half)]
        th = np.angle(np.exp(1j * (np.arctan2(rim[:, 1], rim[:, 0]) - np.arctan2(c[1], c[0]))))     # which of its two ends show
        ends = int(free[th.argmin()] > AIR) + int(free[th.argmax()] > AIR)
        if order or not cut or ends == 0 or (ends == 2 and free.min() < 0.3) or (free > AIR).mean() < 0.55: return None
        U, V = grid((p[0] - 1, p[1] - 1, q[0] + 1, q[1] + 1), int((q[0] - p[0] + 2) / 0.14))
        L = calm(both(sd(rim, U, V), away.ev(V.ravel(), U.ravel()).reshape(U.shape) - AIR), U, V, 0.47, 0.62, 3.0)
        return L if L and length(L[:1]) > 35 else None
    blue, th = [], np.radians(TURN); u = np.array([np.cos(th), np.sin(th)]); v = np.array([-u[1], u[0]])
    o = OFF[0] * np.array([np.cos(np.radians(OFF[1])), np.sin(np.radians(OFF[1]))])
    for i in range(-22, 23):
        for j in range(-22, 23):
            c = o + P_DOT * (i * u + j * (0.5 * u + np.sqrt(0.75) * v)); a = size(np.hypot(*c))
            for k, cut in ((1, 0), (1, 1), (0.9, 0), (0.8, 0), (0.7, 0), (0.6, 0), (0.5, 0)):   # its size is free: print it to fit
                L = dot(c, a * k, 0, cut)
                if L: blue += L; break
            if np.hypot(*c) < NEAR: blue += dot(c, a * (k if L else 1), 1) or []
    out = [("print", BLUE, blue), ("disk light", RED, red), ("no light", BLACK, black)]
    for name, _, L in out: print(name, len(L), "strokes", round(length(L) / 1000, 1), "m", "open", sum(np.hypot(*(p[0] - p[-1])) > 1e-6 for p in L))
    return {"layers": [(name, colour, [crisp(p, k) + C for k, p in enumerate(L)]) for name, colour, L in out], "bounds": PAGE}
