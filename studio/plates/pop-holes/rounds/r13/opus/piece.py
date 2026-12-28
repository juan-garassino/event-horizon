"""POP HOLES r13: the r05 poster in the same places, with one round hole behind the disk.
World units = mm on a 267 x 180 sheet.

RED   = light from the disk: six stripes of gas between 6M and 12M, each as thick as the flux that reaches us, and the second
        image: exact isoradials that run in behind the disk, tangent to its edge.
BLUE  = light from a round halftone print behind the hole: level lines of one function, the distance ON THE PRINT to the nearest
        dot's centre, seen through the exact lens map. The dot on the axis arrives as a ring.
BLACK = no light: the shadow (3 sqrt 3 M), one family of rings seen above and below the disk, and the rims on the disk's exact edges.

A line that passes behind the disk is not cut: `tuck` turns it, over the last few millimetres, until it runs along the edge."""
from lens import *
from field import *
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import gaussian_filter1d, maximum_filter1d

TILT, ROLL = 76.0, 17.0                            # camera inclination and roll, degrees (r05)
R0, R1, K = 6.0, 12.0, 7.3                         # disk rims in M; mm per M (r05)
C = np.array([117.0, 93.0])                        # the hole on the sheet, mm (r05)
RIM, NOUT, NIN = (0.472, 0.56), 6, 5               # black rims: pitch on the near side and in the lobes; passes
EXTRA = 1.0                                        # passes the outer rim gains along its near lower edge
NS, GAP, FULL, THIN = 6, 1.15, 4.0, 0.48           # red stripes, least paper between, fullest and thinnest stripe, mm (r05)
OPEN = 0.15                                        # a dim stripe keeps this share of its lane, so it opens in the lobes and closes in front
STEPS = (0.47, 0.50, 0.58, 0.70, 0.85)             # inside a stripe: distance from each loop to the next, mm
D_SHEET, P_DOT = 21.5, 1.90                        # print: distance behind the hole, lattice pitch (M) (r05)
A0, A1 = 0.74, 0.50                                # print: dot radius on the axis and at the far rim (M) (r05)
SPOT_C, SPOT_R, SPOT_A = 6.0, 5.6, -6.0            # print: its centre (M from the axis), its radius, its direction (deg) (r05)
SLIVER = (0.8, 1.3)                                # the thin top of the second image closes where it leaves the shadow by this much, mm
AIR = 0.8                                          # white in front of a hidden form, mm
HOLE = (0.480, 0.95, (-0.04, 0.13))                 # shadow rings: pitch at the rim and in the middle (mm), eye (share of the radius)
TUCK = (5.0, 4.4, 5.4)                             # where a line goes behind the disk: reach of the turn (mm) for the shadow above and below it and for the second image
JOIN = (0.85, 1.4, 0.20)                          # every second line flows into its outer neighbour between this share of the reach and this distance (mm); the
                                                   # others run on, tangent to the edge, until they are this near it (mm; the pen is 0.3 mm wide)
DOT = ((0.46, 0.54), (0.42, 0.46))                 # dots: pitch at the edge and in the middle, mm; the same for the second images
TIP = 0.26                                         # half-width (mm) of the round tip of a crescent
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
        w = np.clip(FULL * np.tanh(lane * np.clip(f, 0, 1)**0.8 / FULL), np.maximum(THIN, OPEN * lane), np.maximum(lane - GAP, THIN))
        w = gaussian_filter1d(w[:-1], 25, mode="wrap"); w = np.r_[w, w[0]]
        at = lambda h: m + h / lane * (b - a)
        out += [place(at(-w / 2), phi), place(at(w / 2), phi)]; deep = 0.0
        for step in STEPS:
            deep += step; h = w / 2 - deep; idx = np.arange(far, far + 6000) % 6000
            for i0, i1 in runs(h[idx] > TIP):
                s = idx[i0:i1]
                if i1 - i0 < 60: continue
                g = np.r_[0, np.cumsum(np.hypot(*np.diff(c[s], axis=0).T))]; g = np.minimum(g, g[-1] - g)       # mm from the tip
                y = h[s] * np.sqrt(1 - np.maximum(1 - g / (2.2 * TIP), 0)**2)
                q = np.vstack([place_open(m + y / lane[s] * (b - a), phi[s]), place_open(m - y / lane[s] * (b - a), phi[s])[::-1]])
                if length([q]) > 20: out.append(np.vstack([q, q[:1]]))
    return out


class Edge:
    """A closed edge of the disk as a frame: s = distance from it on the side where one sees past the disk, t = arc length along it."""
    def __init__(self, line, outside):
        p = densify(line, 0.05); p = p[np.r_[True, np.hypot(*np.diff(p, axis=0).T) > 1e-6]]
        self.t = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]; self.p, self.L = p, self.t[-1]; q = p[:-1]
        g = gaussian_filter1d(np.roll(q, -1, 0) - np.roll(q, 1, 0), 8, axis=0, mode="wrap"); g /= np.hypot(*g.T)[:, None]
        n = np.column_stack([g[:, 1], -g[:, 0]]); n *= np.sign((n * (q - q.mean(0))).sum()) * (1 if outside else -1)
        self.n = np.vstack([n, n[:1]]); self.tree = cKDTree(q)

    def read(self, pts):
        d, j = self.tree.query(pts); return np.sum((pts - self.p[j]) * self.n[j], 1), self.t[j]

    def at(self, s, t):
        t = np.mod(t, self.L); f = lambda a: np.column_stack([np.interp(t, self.t, a[:, k]) for k in (0, 1)]); return f(self.p) + s[:, None] * f(self.n)


def tuck(lines, edge, turn, radius, centre, keep):
    """The visible pieces of closed lines, side by side (outermost first), that pass behind the disk. Within `radius` mm of the edge a line
    is carried along the edge, by radius (1 - sqrt(s / radius))^2, so that it arrives tangent to it. turn = +1: away from the point `centre`
    of the edge, -1: towards it. Every second line joins its neighbour on the way (JOIN), so the ink does not pile up on the edge."""
    c = edge.read(np.atleast_2d(centre))[1][0]; got = []; hi, lo, stop = JOIN[0] * radius, *JOIN[1:]
    for line in lines:
        p = densify(line, 0.05); i = int(edge.read(p[:-1])[0].argmin()); p = np.vstack([np.roll(p[:-1], -i, 0), p[i][None]])   # begin behind the disk
        s, t = edge.read(p); t = np.mod(t - c + edge.L / 2, edge.L) - edge.L / 2
        go = turn * np.tanh(t / (1.5 * radius)) * radius * (1 - np.sqrt(np.clip(s / radius, 0, 1)))**2
        got += [[p[a:b], s[a:b], (t + go)[a:b]] for a, b in runs(s > stop) if b - a > 40 and keep(p[a:b], s[a:b])]
    def zone(s, end): s = s if end == 0 else s[::-1]; far = np.flatnonzero(s > hi); return int(far[0]) if len(far) else 0
    out = []
    for k, (p, s, t) in enumerate(got):
        t = t.copy(); cut = [0, len(p)]
        for end in (0, 1) if k % 2 else ():
            _, s0, t0 = got[k - 1]; n, n0 = zone(s, end), zone(s0, end)
            if not n or not n0: continue
            own, prev = (slice(0, n), slice(0, n0)) if end == 0 else (slice(len(s) - n, None), slice(len(s0) - n0, None)); o = np.argsort(s0[prev])
            t[own] += (np.interp(s[own], s0[prev][o], t0[prev][o]) - t[own]) * ramp(-s[own], -hi, -lo)
            cut[end] = int(np.argmax(s > lo)) if end == 0 else len(s) - int(np.argmax(s[::-1] > lo))
        q = np.where((s < max(radius, hi))[:, None], edge.at(s, t + c), p)[cut[0]:cut[1]]; out.append(smooth(q, 0.25))
    return out


def piece():
    I0, I1 = orbit(R0), orbit(R1)
    def pitch(p, other):
        w = cKDTree(densify(other, 0.05)).query(p)[0]; w = (w - w.min()) / np.ptp(w)
        w = gaussian_filter1d(w[:-1], len(w) / 30, mode="wrap"); return RIM[0] + (RIM[1] - RIM[0]) * np.r_[w, w[0]]
    po, pi = pitch(I1, I0), pitch(I0, I1)
    # the outer rim is heaviest along its near lower edge: one more pass leaves the last one there and flows back into it
    a = np.degrees(np.unwrap(np.arctan2(I1[:, 1], I1[:, 0]))); a = np.mod(a - 90, 360) + 90          # direction from the hole, 90 = up
    n = NOUT - 1 + EXTRA * ramp(a, 166, 200) * ramp(-a, -368, -352)
    black = [swell(I1, po * j) for j in range(NOUT)] + [swell(I0, -pi * j) for j in range(NIN)]
    OUT, IN = swell(I1, po * n), black[-1]
    for j in range(NOUT, NOUT + int(EXTRA)):
        q = swell(I1, po * np.minimum(j, n)); on = (n > j - 1 + 0.15)[:-1]; k = int(np.flatnonzero(~on)[0]); idx = np.r_[k:len(on), 0:k]
        black += [q[idx[i0:i1]] for i0, i1 in runs(on[idx])]
    red, blue = stripes(), []

    # the shadow: one family of rings round one eye; the disk crosses in front of it
    inner, outer = Edge(IN, False), Edge(OUT, True); near, far, eye = HOLE; rad = BC * K; f = np.array(eye) * rad; lean = 1 - np.hypot(*eye); q = rad; rings = []
    while q > 0.45 * far:
        rings.append(f * (1 - q / rad) + q * CIRC); q -= near / lean + (far - near / lean) * ramp(1 - q / rad, 0.0, 1.1)
    foot, foot2 = (e[np.hypot(*(e - f).T).argmin()] for e in (IN, OUT[OUT[:, 1] < 0]))      # where the rings touch the edge: they turn round it
    inside, G0, G1, GT = MPath(IN), orbit(R0, 1), orbit(R1, 1), orbit(6.4, 1)
    whole = [c for c in rings if inside.contains_points(c).all() and inner.read(c)[0].min() > 0.3]; rest = rings[:len(rings) - len(whole)]
    black += whole + tuck(rest, inner, -1, TUCK[0], foot, lambda p, s: inside.contains_points(p).all())
    black += tuck(rest, outer, 1, TUCK[1], foot2, lambda p, s: p[:, 1].max() < 12 and s.max() > 0.4)

    # the second image: below the disk exact isoradials that run in behind it; over the shadow one thin sliver that closes on the shadow's rim
    red += tuck([orbit(r, 1) for r in np.linspace(R1, R0, 13)], outer, 1, TUCK[2], foot2, lambda p, s: p[:, 1].min() < -30)
    lo, hi = IN.min(0) - 2, IN.max(0) + 2; X, Y = grid((*lo, *hi), 1500); away = np.hypot(X, Y) - rad
    top = np.minimum(sd(G1, X, Y), -sd(GT, X, Y)) - 0.6 * ramp(away, *SLIVER)
    red += [p for p in level_lines(np.minimum(top, sd(IN, X, Y) - AIR), X, Y, [0.0], minlen=40.0)]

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

    def loops(X, Y, F, whole, order=0):
        """Level lines from the edge inwards; the pitch opens as in DOT and the last loop closes round the middle."""
        top = F.max(); at = [0.0]; a, b = DOT[order]; gap = lambda t: a + (b - a) * t / top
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
                blue += loops(X, Y, F, whole, order)
    out = [("print", BLUE, blue), ("disk light", RED, red), ("no light", BLACK, black)]
    for name, _, L in out: print(name, len(L), "strokes", round(length(L) / 1000, 1), "m", "open", sum(np.hypot(*(p[0] - p[-1])) > 1e-6 for p in L))
    return {"layers": [(name, colour, [crisp(p, k) + C for k, p in enumerate(L)]) for name, colour, L in out], "bounds": PAGE}
