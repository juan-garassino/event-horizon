"""THE BLACK SUN, round 2. An accretion disk painted in solid, loaded brush marks.

Disk marks lie along the apparent orbit of their patch of gas (constant r in the bent-light image, 60 degrees from
face-on). A stream of infalling gas spirals in and merges. The night is a current that parts round the disk.
Units inside are mm on a 267 x 180 sheet, y up."""
import numpy as np
from scipy.ndimage import map_coordinates, distance_transform_edt, gaussian_filter
from lens import *
from forms import *

INCL, ROLL, S = 60, -17.0, 3.75            # degrees, degrees, mm per M
PW, PH = 267.0, 180.0
CX, CY = PW * 0.565, PH * 0.485            # the eye
CELL = 0.2                                 # mm, raster for fields and clearance
SEED = 11
ORANGE, NIGHT, DARK = "#e98300", "#1b3f9c", "#111111"
SHEAR_T = 300.0                            # how long the clumps have been sheared, in M
WALL = 60.0                                # distance of the night's currents behind the hole, in M
PITCH = 0.465                              # mm between the bristle passes inside one mark
PHI_TIP, PHI_IN = np.radians(118), np.radians(262)   # disk azimuth where the infalling stream starts and has merged
# eddies of the night: page x, y (mm, y up), size (M), strength; all turn against the disk, like meshed gears
EDDIES = [(29, 92, 7.5, 9.0), (234, 27, 5.5, 6.4), (84, 20, 4.2, 5.0), (226, 152, 6.0, 6.4), (24, 160, 3.6, 3.4)]
# two broad dark currents: (middle and half length as page angle about the eye, stream level, half width in level, reach in mm from the sun)
CURRENTS = [(np.radians(48), np.radians(66), 4.3, 2.0, 31), (np.radians(236), np.radians(54), 4.1, 2.0, 46)]


def smooth(x, a, b):
    t = np.clip((x - a) / (b - a), 0, 1); return t * t * (3 - 2 * t)


def blend(a, b, w):
    """Mix two stroke directions (no arrowheads, so angles count modulo 180 degrees)."""
    return np.arctan2((1 - w) * np.sin(2 * a) + w * np.sin(2 * b), (1 - w) * np.cos(2 * a) + w * np.cos(2 * b)) / 2


def along(F, sig=0):
    gy, gx = np.gradient(gaussian_filter(F, sig) if sig else F); return np.arctan2(gx, -gy)


class Fields:
    """Rasters over the page: radius of the gas seen at each point, stroke direction, heat, regions."""

    def __init__(self):
        rng = np.random.default_rng(SEED)
        L = Lens(INCL, True)
        xs, ys = np.arange(0, PW + CELL, CELL), np.arange(0, PH + CELL, CELL)
        X, Y = np.meshgrid(xs, ys); self.X, self.Y = X, Y; x, y = (X - CX) / S, (Y - CY) / S
        a = np.radians(ROLL); u, v = x * np.cos(a) + y * np.sin(a), -x * np.sin(a) + y * np.cos(a)   # disk's own axes
        b, al = np.hypot(u, v), np.mod(np.arctan2(v, u) + np.pi / 2, 2 * np.pi)
        ag = np.linspace(0, 2 * np.pi, 721); bg = np.linspace(0, 62, 1241); rr = np.geomspace(6.0001, 159, 500)
        T = np.empty((len(ag), len(bg)))                             # invert b(alpha, r) for the direct image
        for i, q in enumerate(ag):
            bb = L.b(0, np.full_like(rr, q), rr); ok = np.isfinite(bb); o = np.argsort(bb[ok])
            T[i] = np.interp(bg, bb[ok][o], rr[ok][o], left=0, right=999)
        r = map_coordinates(T, [al / (2 * np.pi) * 720, b / 0.05], order=1, mode="nearest")
        phi = np.arctan2(v / np.cos(L.incl), u); rs = np.clip(r, 6, 158); lr = np.log(np.maximum(rs, 6))
        def clumps(ms, seed):                                       # clumps sheared by Omega = r^-3/2 into trailing streams
            g = np.random.default_rng(seed); p0 = phi - rs ** -1.5 * SHEAR_T; f = 0
            for m in ms: f = f + np.cos(m * p0 + g.uniform(-5, 5) * lr + g.uniform(0, 6.28))
            return f / np.sqrt(len(ms) / 2)
        self.n1 = clumps((2, 3, 5), 5)
        f, _ = L.flux(0, al.ravel(), rs.ravel()); f = f.reshape(r.shape)
        self.heat = np.clip(np.log(np.maximum(f, 1e-9) / 1e-6) / np.log(28), 0, 1.0)
        body = (r >= 6) & (r < 20.5 + 1.0 * self.n1)
        # the infalling stream: a spiral r_c(phi) that steepens outward, thin at its tip, as wide as it gets where it merges
        p = np.mod(phi, 2 * np.pi); t = np.clip((p - PHI_TIP) / (PHI_IN - PHI_TIP), 0, 1)
        rc = 17.5 + 21 * (1 - t) ** 1.25; half = .3 + 3.0 * t ** .7
        arm = (p > PHI_TIP) & (p < PHI_IN) & (np.abs(r - rc) < half) & (r > 6)
        self.disk = body | arm; self.r, self.b = r, b
        gy, gx = np.gradient(np.where(r < 6, np.nan, np.log(np.where(r < 6, 6, r)))); orbit = np.arctan2(gx, -gy)
        circ = np.arctan2(Y - CY, X - CX) + np.pi / 2
        orbit = np.where(np.isfinite(orbit), orbit, circ)
        fall = along(np.where((p > PHI_TIP) & (p < PHI_IN), r - rc, r))
        gas = blend(orbit, fall, smooth(r, 14, 21) * ((p > PHI_TIP + .01) & (p < PHI_IN - .01)))
        self.arm = arm & ~body
        # the shadow
        self.hole = (b < BC) & (r < 6)
        # night
        bb = np.maximum(b, 4); d = 4 / bb + 15 * np.pi / 4 / bb ** 2 + 128 / 3 / bb ** 3
        k = np.maximum(1 - WALL * d / bb, .02); sx, sy = x * k, y * k
        out = distance_transform_edt(~(self.disk | (b < 9))) * CELL
        psi = 0.0
        for x0, y0, R, s in EDDIES:
            i, j = int(y0 / CELL), int(x0 / CELL); q = ((sx - sx[i, j]) ** 2 + (sy - sy[i, j]) ** 2) / R ** 2
            psi = psi + s / (1 + q) ** .8
        psi = psi + .5 * np.sin(.17 * sx - .11 * sy + 1)
        w = smooth(out, 0, 26)
        self.psi = psi * w + gaussian_filter(out, 12) * .085 * (1 - .75 * smooth(out, 10, 60))
        sky = along(self.psi, 4); self.out = out
        th = np.arctan2(Y - CY, X - CX); self.dark = np.zeros(X.shape, bool)
        for m, l, lev, hw, reach in CURRENTS:
            e = np.angle(np.exp(1j * (th - m))) / l
            self.dark |= (out < reach) & (np.abs(self.psi - lev) < hw * np.sqrt(np.clip(1 - e ** 2, 0, 1)) - 1e-6)
        self.sky = ~self.disk & (out > .9) & (b > 9)
        self.ang = np.where(self.disk, gas, sky)
        self.c, self.s = np.cos(self.ang), np.sin(self.ang)
        # a loose painted edge: the canvas shows through by 1 to 8 mm, unevenly
        n = gaussian_filter(rng.normal(size=X.shape), 28); n = n / n.std()
        self.page = np.minimum(np.minimum(X, PW - X), np.minimum(Y, PH - Y)) > np.clip(4.2 + 2.2 * n, 1.2, 8.5)

    def at(self, F, p):
        i = min(max(int(p[1] / CELL + .5), 0), F.shape[0] - 1); j = min(max(int(p[0] / CELL + .5), 0), F.shape[1] - 1)
        return F[i, j]


def half(n): return (n - 1) / 2 * PITCH


def dab(c, n, rng, free=None):
    """One loaded brush mark = one pen stroke of n nested passes. The middle is longest; every other pass is shorter and slides onto its inner neighbour, so both ends close to a full tip with no loop and no white core.
    free(points) -> bool, if given, lets each pass end on its own where the mark slips behind something."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; Lm = s[-1]
    t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]; nrm = np.column_stack([-t[:, 1], t[:, 0]])
    off = np.arange(n) - (n - 1) / 2; SL = .5; R0 = half(n) + .30
    cap = R0 - np.sqrt(R0 ** 2 - (off * PITCH) ** 2)                 # a round tip, roughened by the bristles
    cap = np.maximum(cap, .12 * (R0 > .6)) - cap.min(); mid = np.abs(off) < .6
    e0, e1 = cap + rng.uniform(0, .3, n) * ~mid, Lm - cap - rng.uniform(0, .6, n) * ~mid; path = []
    if free:
        u = np.arange(0, Lm, .1)
        for i in range(n):
            ok = free(np.column_stack([np.interp(u, s, c[:, k]) + off[i] * PITCH * np.interp(u, s, nrm[:, k]) for k in (0, 1)]))
            best = max(runs(ok), key=lambda q: q[1] - q[0], default=(0, 1)); e0[i], e1[i] = max(e0[i], u[best[0]]), min(e1[i], u[best[1] - 1])
    for i in np.flatnonzero(e1 - e0 > 1.6):
        k = max(int((e1[i] - e0[i]) / .35), 6); u = np.r_[e0[i], e0[i] + SL / 2, np.linspace(e0[i] + SL, e1[i] - SL, k), e1[i] - SL / 2, e1[i]]
        slide = np.maximum(1 - (u - e0[i]) / SL, 1 - (e1[i] - u) / SL).clip(0, 1); o = off[i] - np.sign(off[i]) * min(abs(off[i]), 1) * slide ** 1.5
        q = np.column_stack([np.interp(u, s, c[:, k]) + o * PITCH * np.interp(u, s, nrm[:, k]) for k in (0, 1)])
        path.append(q if len(path) % 2 == 0 else q[::-1])
    return np.vstack(path) if path else None


class Canvas:
    def __init__(self, F):
        self.F = F; self.D = np.full(F.r.shape, 9.0); self.marks = []; self.rng = np.random.default_rng(SEED)

    def stamp(self, c, w, reach=4.0):
        lo = np.maximum(((c.min(0) - w - reach) / CELL).astype(int), 0); hi = ((c.max(0) + w + reach) / CELL).astype(int) + 1
        sub = self.D[lo[1]:hi[1], lo[0]:hi[0]]
        X, Y = np.meshgrid((np.arange(sub.shape[1]) + lo[0]) * CELL, (np.arange(sub.shape[0]) + lo[1]) * CELL)
        d = cKDTree(densify(c, .15)).query(np.column_stack([X.ravel(), Y.ravel()]), distance_upper_bound=w + reach)[0].reshape(sub.shape) - w
        np.minimum(sub, d, out=sub)

    def trace(self, p, region, w, gap, Lmax, turn):
        F, rng = self.F, self.rng; h = .4; out = []
        def ok(q, need):
            return 0.3 < q[0] < PW - .3 and .3 < q[1] < PH - .3 and F.at(region, q) and F.at(self.D, q) > need
        if not ok(p, w + gap): return None
        split = rng.uniform(.3, .7)
        for sgn, Ls in ((-1, Lmax * split), (1, Lmax * (1 - split))):
            q, arm = np.array(p, float), []; l = tip = 0; last = None
            while l < Ls or tip:
                c, s = F.at(F.c, q), F.at(F.s, q); v = np.array([c * np.cos(turn) - s * np.sin(turn), s * np.cos(turn) + c * np.sin(turn)])
                if last is None: last = v * sgn
                if np.dot(v, last) < 0: v = -v
                if np.dot(v, last) < np.cos(h / (1.35 * w + .6)): break       # a wide brush cannot take a tight bend
                q = q + h * v; last = v
                if l + h >= Ls or not ok(q, w + gap): tip += h        # body done: only the round tip may still reach on
                if tip and (tip > w or not ok(q, gap + np.sqrt(w * w - tip * tip))): break
                arm.append(q); l += h
            out = (arm[::-1] + [np.array(p, float)]) if sgn < 0 else out + arm
        c = np.array(out)
        if len(c) > 6:
            for _ in range(4): c[1:-1] = (c[:-2] + 2 * c[1:-1] + c[2:]) / 4
        return c

    def paint(self, region, style, tries, sizes, minlen):
        """style(p, rng) -> (colour, most passes, gap mm, longest). Each new mark is laid beside an earlier one."""
        rng = self.rng; idx = np.argwhere(region); idx = idx[rng.permutation(len(idx))[:tries]]
        queue = []; k = 0; zero = np.zeros(2)
        while queue or k < len(idx):
            if queue: base, nv, w0 = queue.pop(rng.integers(max(len(queue) - 40, 0), len(queue)))
            else: base, nv, w0 = idx[k][::-1] * CELL, zero, 0; k += 1
            p = base + nv * (w0 + 1.0)
            if not (0 < p[0] < PW and 0 < p[1] < PH) or not self.F.at(region, p): continue
            key, n, gap, Lmax = style(p, rng); c = None
            for m in [q for q in sizes if q <= n]:
                w = half(m); q = base + nv * (w0 + gap + w + .08)
                if not (0 < q[0] < PW and 0 < q[1] < PH): continue
                c = self.trace(q, region, w, gap - .04, Lmax, rng.normal(0, .035))
                if c is not None and (len(c) - 1) * .4 >= minlen[m]: break
                c = None
            if c is None: continue
            if rng.random() < .5: c = c[::-1]
            self.marks.append((key, dab(c, m, rng))); j = min(int(w / .4 + .3), len(c) // 3); self.stamp(c[j:len(c) - j], w)
            t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
            for j, sgn in ((0, -1), (-1, 1)): queue.append((c[j], sgn * t[j], 0))     # and one after another, as a stream
            for sgn in (-1, 1, -1, 1):
                j = rng.integers(len(c)); queue.append((c[j], sgn * np.array([-t[j, 1], t[j, 0]]), w))


LONG = dict(zip(range(3, 11), (6.0, 6.8, 7.5, 8.5, 9.5, 10.2, 11.0, 12.0)))       # shortest mark allowed, by passes
SHORT = dict(zip(range(3, 11), (4.0, 4.6, 5.2, 6.2, 7.2, 8.0, 9.0, 10.0)))


def lane(cv, key, c, n, rng, free, lengths=(13, 18), gap=.55):
    """Lay long marks end to end along the curve c."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; ok = free(c); rr = runs(ok)
    for a, b in rr:
        a, b = s[a], s[b - 1]
        if b - a < 2.5: continue
        k = max(round((b - a) / rng.uniform(*lengths)), 1); cut = np.linspace(a, b, k + 1); cut[1:-1] += rng.uniform(-1.5, 1.5, k - 1)
        for p, q in zip(cut[:-1], cut[1:]):
            u = np.linspace(p + gap / 2 * (p > a), q - gap / 2 * (q < b), 60)
            m = np.column_stack([np.interp(u, s, c[:, 0]), np.interp(u, s, c[:, 1])]); d = dab(m, n, rng, free)
            if d is not None: cv.marks.append((key, d)); cv.stamp(m, half(n))


def shadow(F, cv):
    """The hole, nearly solid. Two courses of long marks follow its edge (the rim above, the gas in front below); inside
    them broad arcs share a centre far below the hole, so there is no bull's-eye."""
    rng = np.random.default_rng(3); W = 7; w = half(W); step = 2 * w + .52
    depth = distance_transform_edt(F.hole & (cv.D > .62)) * CELL; soft = gaussian_filter(depth, 5)
    for k in range(2):
        lev = w + .05 + k * step
        c = max(plt.contour(F.X, F.Y, soft, [lev]).allsegs[0], key=len); plt.close("all")
        c = densify(c, .3); c = np.column_stack([np.convolve(np.r_[c[-9:-1, i], c[:-1, i], c[:9, i]], np.ones(17) / 17, "valid") for i in (0, 1)])
        c = np.roll(c, len(c) // 5 * (k + 1), axis=0); c = np.vstack([c, c[:1]])
        lane(cv, "dark", c, W, rng, lambda p: np.array([F.at(depth, q) > .05 for q in p]), (17, 22))
    inside = soft > 2 * step + .06; free = lambda p: np.array([F.at(inside, q) for q in p])
    px, py = CX - 9, CY - 46; rho = np.hypot(F.X - px, F.Y - py)[inside]
    for q in np.arange(rho.max() - w - .1, rho.min() - w, -step):
        a = np.radians(np.linspace(150, 20, 700)); lane(cv, "dark", np.column_stack([px + q * np.cos(a), py + q * np.sin(a)]), W, rng, free, (14, 19))


def ring(F, cv):
    """Ghost image of the disk: one full stroke-width of light close round the shadow, slipping behind the near gas."""
    a = np.radians(np.linspace(-95, 265, 1500)); R = 5.76 * S
    free = lambda p: np.array([F.at(F.r, q) < 5.4 and F.at(cv.D, q) > .5 for q in p])
    lane(cv, "sun", np.column_stack([CX + R * np.cos(a), CY + R * np.sin(a)]), 5, np.random.default_rng(5), free, (14, 18), .6)


def piece():
    F = Fields(); cv = Canvas(F)

    def sun(p, rng):
        h, a = F.at(F.heat, p), F.at(F.n1, p); arm = F.at(F.arm, p)
        g = h + .015 * a
        n = 10 if h > .75 else 8 if h > .5 else 6
        blue = g < .24 and not arm and F.at(F.r, p) > 14.5
        return ("night" if blue else "sun"), n, (.62 if arm else .47 + .65 * (1 - h) ** 1.5), rng.uniform(9, 14) + 3 * (h > .7)

    def night(p, rng):
        key = "dark" if F.at(F.dark, p) else "night"
        return key, 8 if key == "dark" else 7 if rng.random() < .5 else 6, .52 if key == "dark" else .62, rng.uniform(9, 14)

    fat, mid, thin = (10, 9, 8, 7), (8, 7, 6, 5), (6, 5, 4, 3)
    cv.paint(F.disk & (F.heat > .5), sun, 7000, fat, LONG)
    cv.paint(F.disk, sun, 9000, mid, LONG); cv.paint(F.disk, sun, 18000, thin, SHORT)
    ring(F, cv); shadow(F, cv)
    sky = F.sky & F.page
    cv.paint(sky, night, 14000, mid, LONG); cv.paint(sky, night, 12000, thin, LONG)
    inland = distance_transform_edt(np.pad(sky | ~F.sky & F.page, 1))[1:-1, 1:-1] * CELL > 5       # no crumbs along the painted edge
    cv.paint(sky & inland, night, 26000, thin, SHORT)
    lay = [(l, k, [q / S for c, q in cv.marks if c == key]) for key, l, k in
           (("sun", "light", ORANGE), ("night", "night", NIGHT), ("dark", "dark", DARK))]
    return {"layers": [x for x in lay if x[2]], "bounds": (0, 0, PW / S, PH / S)}
