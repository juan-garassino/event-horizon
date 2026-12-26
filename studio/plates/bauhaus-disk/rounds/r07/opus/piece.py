"""BAUHAUS DISK / opus r07: THE FLAME AND THE THREE EYES. The tilted disk of r05 and r06 (80 degrees, camera rolled 30).
FLAME (black): where the light arrives most reddened (1+z above 1.32), filled with hoods that echo the opening of the disk and run from
one flank to the other. EYE (blue): where the disk looks brightest, closed isophotes, in the image and in the plan. GHOST EYE (red): the
same for the ghost image. One body circles at 12M. Units M = 1; 1 M = S mm on paper; origin at the sheet centre."""
from lens import *
from forms import *
from contourpy import contour_generator
from eventHorizon.physics.fast_geodesics import redshift_vec, flux_observed_vec
from scipy.integrate import quad
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

S = 5.8                                   # mm per M
FX, FY = 133.5 / S, 90.0 / S
R_IN, R_BODY, R_OUT, DR = 6.0, 12.0, 24.0, 0.75
INCL, ROLL = np.radians(80), np.radians(30)
U, N = np.array([np.cos(ROLL), np.sin(ROLL)]), np.array([-np.sin(ROLL), np.cos(ROLL)])
Q = np.array([FX - R_IN, -FY + R_IN])     # plan: quarter scale, its rim touches the right and the bottom margin
CX = 7.7 / S
C = np.array([CX, Q[1] + np.sqrt((R_BODY + R_IN) ** 2 - (Q[0] - CX) ** 2)])
PITCH, K = 0.50 / S, R_IN / R_OUT
H0, H1, C0, C1 = 0.60, 0.52, 0.60, 0.30   # hoods of the flame: pitch in mm and shrink of the long axis, at the opening and at the tip
LAND, LAND_P = 0.8 / S, 0.35 / S          # a ring this close to the flame or the eye turns in and lands on it
Z_EDGE, F_EDGE = 1.32, 0.48               # edge of the flame (1+z) and of the eye (share of the peak brightness)
RAIL = 0.25                               # half width of the body's orbit, drawn as a double line
BOLD = 0.13 / S                           # half width of a line drawn twice

to_page = lambda q: C + q[:, :1] * U + q[:, 1:] * N
local = lambda p: np.column_stack([(p - C) @ U, (p - C) @ N])
outside = lambda c, r: (lambda p: np.hypot(*(p - c).T) - r)
polar = lambda p: (np.mod(np.arctan2(local(p)[:, 0], -local(p)[:, 1]), 2 * np.pi), np.hypot(*(p - C).T))


def off(outline):
    """Signed distance to a closed outline, positive outside."""
    o = densify(np.asarray(outline), 0.01); tree, path = cKDTree(o), MPath(o)
    return lambda p: tree.query(p)[0] * np.where(path.contains_points(p), -1, 1)


def cut(strokes, *fs):
    """Keep the parts where every signed function is positive; ends are interpolated onto the zero."""
    for f in fs:
        out = []
        for q in strokes:
            q = densify(np.asarray(q, float), 0.03); v = f(q); cur = []
            closed = np.allclose(q[0], q[-1]); first = len(out)
            for i in range(len(q)):
                if i and (v[i] > 0) != (v[i - 1] > 0):
                    x = q[i - 1] + (q[i] - q[i - 1]) * v[i - 1] / (v[i - 1] - v[i])
                    if v[i] > 0: cur = [x]
                    else: out.append(np.array(cur + [x])); cur = []
                if v[i] > 0: cur.append(q[i])
            if len(cur) > 1:
                if closed and v[0] > 0 and len(out) > first: out[first] = np.vstack([cur, out[first][1:]])   # no seam
                else: out.append(np.array(cur))
        strokes = [q for q in out if length([q]) > 0.2]
    return strokes


def arc(c, r, a0=0.0, a1=360.0, n=721):
    t = np.radians(np.linspace(a0, a1, n)); return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def disc(c, r, pitch=PITCH):
    m = max(int(round(r / pitch)), 1); return [arc(c, r * k / m) for k in range(m, 0, -1)]


def exact_b(a, r):
    """Near side of the direct image by quadrature of (du/dphi)^2 = 1/b^2 - u^2 (1 - 2u); the table is off there."""
    want = np.arccos(np.cos(a) / np.sqrt(np.cos(a) ** 2 + 1 / np.tan(INCL) ** 2))
    swept = lambda b: quad(lambda u: 1 / np.sqrt(1 / b**2 - u * u * (1 - 2 * u)), 0, 1 / r, epsabs=1e-10)[0]
    return brentq(lambda b: swept(b) - want, 0.05, 0.9999 * r / np.sqrt(1 - 2 / r), xtol=1e-9)


class View:
    """One image of the disk: b(alpha, r) as a smooth surface, with 1+z and brightness on a fine grid."""

    def __init__(self, lens, n):
        knots = np.r_[np.load(TABLES / f"wide80_n{n}.npz")["alpha"], 2 * np.pi]
        self.r = np.linspace(R_IN, R_OUT, 289); self.a = np.linspace(-np.pi / 2, 2.25 * np.pi, 1981); B = []      # past one turn: no seam
        coarse = np.linspace(R_IN, R_OUT, 49)
        for r in coarse:
            b = lens.b(n, knots, np.full_like(knots, max(r, lens.r[0] + 1e-6))); b[-1] = b[0]
            if n == 0:
                for i in np.flatnonzero(b < 6.0):
                    if np.cos(knots[i]) > 0: b[i] = exact_b(knots[i], r)
                b[-1] = b[0]
            B.append(CubicSpline(knots, b, bc_type="periodic")(np.mod(self.a, 2 * np.pi)))
        self.f = RectBivariateSpline(coarse, self.a, np.array(B), kx=3, ky=3)
        A, R = np.meshgrid(np.mod(self.a, 2 * np.pi), self.r); b = self.f(self.r, self.a)
        self.z = redshift_vec(R.ravel(), A.ravel(), INCL, 1.0, b.ravel()).reshape(R.shape)
        F = flux_observed_vec(R.ravel(), 1.0, self.z.ravel()).reshape(R.shape); self.F = F / np.nanmax(F)

    def b(self, a, r): return self.f.ev(r, np.mod(a, 2 * np.pi))
    def page(self, a, r):
        b = self.b(a, r); return to_page(np.column_stack([b * np.sin(a), -b * np.cos(a)]))
    def levels(self, field, v):
        """Longest curve field = v, as (alpha, r)."""
        c = contour_generator(self.a, self.r, field).lines(v)
        return max(c, key=lambda q: length([self.page(*q.T)])) if len(c) else None


def nest(view, field, v0, v1, gap, put, r_min=0.0, share=0.04):
    """True level curves from v0 towards v1: each next level is the first that stands `gap` clear of the last one (outside r_min)."""
    out, v = [v0], v0
    while True:
        tree = cKDTree(densify(put(view.levels(field, out[-1])), 0.01))
        def clear(w):
            c = view.levels(field, w)
            if c is None or c[:, 1].max() < r_min + 0.3: return -1.0
            return np.quantile(tree.query(densify(put(c[c[:, 1] > r_min]), 0.03))[0], share) - gap
        ws = np.linspace(v, v1, 200)[1:]; ok = next((i for i, w in enumerate(ws) if clear(w) > 0), None)
        if ok is None: return out
        lo, v = (ws[ok - 1] if ok else v), ws[ok]
        for _ in range(12):
            m = (lo + v) / 2
            if clear(m) > 0: v = m
            else: lo = m
        out.append(v)


def leaf(c, put):
    """Closed outline: the level curve, then back along the 6M ring."""
    a = np.linspace(c[-1, 0], c[0, 0], 600)
    return np.vstack([put(c), put(np.column_stack([a, np.full(600, R_IN)])), put(c[:1])])


def inside(outline):
    f = off(outline); return lambda p: -f(p)


def landing(strokes, outline, gap):
    """Rings stopped `gap` before an outline are carried onto it: straight on where they come in steeply, turning in where they graze."""
    o = densify(outline, 0.004); tree = cKDTree(o); m = len(o) - 1; out = []
    for q in strokes:
        for flip in (0, 1):
            q = q[::-1] if flip else q; e = q[-1]; h, i = tree.query(e)
            if abs(h - gap) < 0.02 * gap + 1e-3:
                u = e - q[-min(12, len(q))]; u /= np.hypot(*u); t = o[(i + 3) % m] - o[(i - 3) % m]; t /= np.hypot(*t)
                run = min(h * abs(u @ t) / max(np.sqrt(1 - min((u @ t) ** 2, 1)), 1e-6), h / np.tan(np.radians(18)))
                way = np.sign(u @ t); x = o[int(round(i + way * run / 0.004)) % m]
                w = np.linspace(0, 1, 16)[1:, None]; mid = e + u * 0.5 * np.hypot(*(x - e))
                q = np.vstack([q, (1 - w) ** 2 * e + 2 * w * (1 - w) * mid + w**2 * x])
            q = q[::-1] if flip else q
        out.append(q)
    return out


def hoods(ring, outline):
    """Fill of the flame: the opening of the disk (its 6M ring) echoed outward. Each line keeps one distance to the ring, measured with
    lengths along the disk's long axis shrunk (by C0 at the opening, C1 at the tip), so it swings round as a pointed hood; it starts on
    one flank of the flame and ends on the other. Pitch opens towards the tip, as the redshift falls. No line stops inside."""
    x0, x1 = local(ring)[:, 0].max(), local(outline)[:, 0].max(); xs = np.linspace(-30, 30, 6001)
    c = np.interp(xs, [x0, x1], [C0, C1]); long = np.r_[0, np.cumsum((c[1:] + c[:-1]) / 2)] * (xs[1] - xs[0])
    flat = lambda p: np.column_stack([np.interp(local(p)[:, 0], xs, long), local(p)[:, 1]])
    back = lambda q: to_page(np.column_stack([np.interp(q[:, 0], long, xs), q[:, 1]]))
    r, o = flat(densify(ring, 0.01)), flat(outline); tree, path = cKDTree(r), MPath(r)
    x, y = (np.arange(o[:, i].min() - 0.3, o[:, i].max() + 0.3, 0.03) for i in (0, 1)); X, Y = np.meshgrid(x, y); g = np.column_stack([X.ravel(), Y.ravel()])
    d = np.where(path.contains_points(g), -1, 1) * tree.query(g)[0]; field = contour_generator(x, y, d.reshape(X.shape))
    top, v, out = tree.query(o)[0].max(), 0.0, [outline]
    while True:
        v += (H0 + (H1 - H0) * v / top) / S
        if v > top - 0.6 * H1 / S: return out
        for c in field.lines(v): out += [q for q in cut([back(c)], inside(outline)) if length([q]) * S > 2.5]


def orbits(outline):
    """The same fill in the plan, where the echoes of the 6M ring are simply orbits."""
    out, r = [outline], R_IN
    while r < R_OUT:
        r += (0.58 + 0.42 * (r - R_IN) / (R_OUT - R_IN)) / S / K
        out += [q for q in cut([arc(Q, K * r)], inside(outline)) if length([q]) * S > 2.5]
    return out


def shift(q, d):
    """The stroke moved sideways by d (one number, or one per point)."""
    t = np.gradient(q, axis=0); t /= np.hypot(*t.T)[:, None]; return q + np.reshape(d, (-1, 1)) * np.column_stack([-t[:, 1], t[:, 0]])


def piece():
    L = Lens(80, True); near, far = View(L, 0), View(L, 1)
    al = np.linspace(0, 2 * np.pi, 2881); radii = np.arange(R_IN, R_OUT + 1e-9, DR)
    radii = np.sort(np.r_[radii[np.abs(radii - R_BODY) > 0.1], R_BODY - RAIL, R_BODY + RAIL])       # the body's orbit is a double line
    turn = lambda qs: [q[::-1] if k % 2 else q for k, q in enumerate(qs)]
    img = lambda c: near.page(*c.T)
    plan_f = lambda r, f: Q + K * np.reshape(r, (-1, 1)) * (np.sin(f)[:, None] * U - np.cos(f)[:, None] * N)
    plan = lambda c: plan_f(c[:, 1], np.arctan2(np.sin(c[:, 0]) * np.cos(INCL), np.cos(c[:, 0])))
    edge = lambda r: (lambda p: polar(p)[1] - near.b(polar(p)[0], np.full(len(p), r)))
    beyond, within = edge(R_OUT), (lambda p: -edge(R_IN)(p))

    # the body at 12M: direct image straight above the hole, ghost straight below, and the same body in the plan
    a_now = np.array([[np.pi - ROLL, R_BODY]]); P, G, T = img(a_now)[0], far.page(np.array([-ROLL]), np.array([R_BODY]))[0], plan(a_now)[0]
    D0, D1 = 5.0 / S, 2.75 / S
    c_f, c_e = near.levels(near.z, Z_EDGE), [near.levels(near.F, v) for v in nest(near, near.F, F_EDGE, 1.0, 0.52 / S, img)]
    del c_e[1]                                                                    # a moat of clear paper inside the rim of the eye
    c_p = [near.levels(near.F, v) for v in np.linspace(F_EDGE, 0.985, 9)]
    blue, black = [], []
    for put, rings, body, d, eye, gap in (
            (img, [img(np.column_stack([al, np.full_like(al, r)])) for r in radii], P, D0, c_e, LAND),
            (plan, [plan_f(np.full(900, r - 1e-4), np.linspace(0, 2 * np.pi, 900)) for r in radii if abs(r - 6.75) > 0.1], T, D1, c_p, LAND_P)):
        F_out, E_out, clear = leaf(c_f, put), put(eye[0]), outside(body, d); fo, eo = off(F_out), off(E_out)
        first = np.linspace(c_f[0, 0], c_f[-1, 0] + 2 * np.pi, 1500); laid = []        # the 6M ring is blue exactly where the flame's own edge is not
        for n, q in enumerate(rings[1:]):                                               # a ring that never crosses an outline stays whole
            q = [q]
            for f, o, g in ((fo, F_out, gap if n else 1e-3), (eo, E_out, gap)): q = landing(cut(q, lambda p: f(p) - g), o, g) if min(f(x).min() for x in q) < 0 else q
            laid += q
        blue += cut(turn([put(np.column_stack([first, np.full(1500, R_IN)]))] + laid), clear) + turn([put(c) for c in eye]) + disc(body, d)
        fill = hoods(rings[0], F_out) if put is img else orbits(F_out)
        print("flame lines", len(fill), "eye loops", len(eye)); black += cut(turn(fill), clear)

    # ghost: same radii, wherever the disk does not stand in front. Its bright side carries an eye of its own, drawn like the eye of
    # the disk: closed isophotes, here partly hidden by the disk. Shares are of the brightest ghost light that can be seen.
    a1 = np.linspace(-np.pi / 2, 1.5 * np.pi, 2881); ghost = lambda r: far.page(a1, np.full_like(a1, r))
    lit = RectBivariateSpline(far.r, far.a, np.nan_to_num(far.F), kx=1, ky=1)
    far.F = far.F / max(lit.ev(r, a1)[beyond(ghost(r)) > 0].max() for r in np.arange(7, 24))
    put = lambda c: far.page(*c.T); g = [put(far.levels(far.F, v)) for v in (F_EDGE, 0.60, 0.80, 0.88, 0.96)]            # no 0.70: it would graze the body
    red = cut(turn([ghost(r) for r in radii if abs(r - R_BODY) > 0.3] + [ghost(R_BODY)]), lambda p, f=off(g[0]): f(p) - LAND)
    red = cut(landing(red, g[0], LAND) + turn(g), beyond, outside(G, D1)); red = [q for q in red if length([q]) * S > 4]; print("ghost eye loops", len(g))
    ph = ghost(16.0); red += cut(turn([shift(ph, w * BOLD) for w in (-1, 1)]), within) + disc(G, D1)

    # the shadow, one disc of radius 3 sqrt 3 M; its circles end on the edges of the disk that crosses it
    m = int(round(BC / PITCH))
    for side, a in ((within, -60), (beyond, 120)):
        black += cut(turn([arc(C, BC * k / m, a, a + 360) for k in range(m, 0, -1)]), side)
    black += disc(Q, 2 * K)
    print("flame", c_f[0], c_f[-1], c_f[:, 1].max(), "eye r", c_e[0][:, 1].min(), c_e[0][:, 1].max(), "body", P * S, G * S)
    return {"layers": [("disk, eye, body", BLUE, blue), ("ghost image", RED, red), ("shadow, flame", BLACK, black)],
            "bounds": (-FX, -FY, FX, FY)}
