"""THE BLACK SUN. An accretion disk painted in brush marks.

Every orange / blue / black mark on the disk lies along the apparent orbit of its patch of gas (curve of constant
r in the bent-light image, 60 degrees from face-on). Colour and body follow the observed flux. Behind the disk
the night is a current of marks seen through the same gravity. Page units inside are mm, y up."""
import numpy as np
from scipy.ndimage import map_coordinates
from lens import *
from forms import *

INCL, ROLL, S = 60, -17.0, 3.75            # degrees, degrees, mm per M
PW, PH = 267.0, 180.0
CX, CY = PW * 0.565, PH * 0.485            # the eye
CELL = 0.2                                 # mm, raster for fields and clearance
SEED = 11
ORANGE, NIGHT, DARK = "#e98300", "#1b3f9c", "#111111"
SHEAR_T = 300.0                            # how long the clumps have been sheared, in M
WALL = 60.0                               # distance of the night's currents behind the hole, in M


def smooth(x, a, b):
    t = np.clip((x - a) / (b - a), 0, 1); return t * t * (3 - 2 * t)


class Fields:
    """Rasters over the page: radius of the gas seen at each point, flow angle, heat, region."""

    def __init__(self):
        rng = np.random.default_rng(SEED)
        L = Lens(INCL, True); self.L = L
        xs, ys = np.arange(0, PW + CELL, CELL), np.arange(0, PH + CELL, CELL)
        X, Y = np.meshgrid(xs, ys); x, y = (X - CX) / S, (Y - CY) / S
        a = np.radians(ROLL); u, v = x * np.cos(a) + y * np.sin(a), -x * np.sin(a) + y * np.cos(a)   # disk's own axes
        b, al = np.hypot(u, v), np.mod(np.arctan2(v, u) + np.pi / 2, 2 * np.pi)
        # invert b(alpha, r) for the direct image, and for the ghost
        ag = np.linspace(0, 2 * np.pi, 721); bg = np.linspace(0, 62, 1241); rr = np.geomspace(6.0001, 159, 500)
        inv = []
        for n in (0, 1):
            T = np.empty((len(ag), len(bg)))
            for i, q in enumerate(ag):
                bb = L.b(n, np.full_like(rr, q), rr); ok = np.isfinite(bb); o = np.argsort(bb[ok])
                T[i] = np.interp(bg, bb[ok][o], rr[ok][o], left=0, right=999)
            inv.append(T)
        look = lambda T: map_coordinates(T, [al / (2 * np.pi) * 720, b / 0.05], order=1, mode="nearest")
        r = look(inv[0]); self.b = b
        phi = np.arctan2(v / np.cos(L.incl), u)                      # azimuth in the disk (counter-clockwise orbit)
        rs = np.clip(r, 6, 158)
        def clumps(ms, seed):                                       # clumps sheared by Omega = r^-3/2 into trailing streams
            g = np.random.default_rng(seed); p0 = phi - rs ** -1.5 * SHEAR_T; f = 0
            for m in ms:
                f = f + np.cos(m * p0 + g.uniform(-5, 5) * np.log(rs) + g.uniform(0, 6.28))
            return f / np.sqrt(len(ms) / 2)
        self.n1, self.n2 = clumps((2, 3, 5), 5), clumps((4, 7, 9, 11), 8)
        f, z = L.flux(0, al.ravel(), rs.ravel()); f = f.reshape(r.shape)
        self.heat = np.clip(np.log(np.maximum(f, 1e-9) / 1e-6) / np.log(28), 0, 1.0)
        edge = 21.5 + 4.2 * self.n1 + 1.6 * self.n2
        self.disk = (r >= 6) & (r < edge); self.r = r
        self.ghost = (b > 5.42) & (b < 5.95) & (r < 5.0)
        # orbit direction = along the level curve of r
        gy, gx = np.gradient(np.log(np.where(r < 6, np.nan, r)))
        ang = np.arctan2(gx, -gy); circ = np.arctan2(Y - CY, X - CX) + np.pi / 2
        ang = np.where(np.isfinite(ang), ang, circ)
        # night: level curves of an invented current, pulled back through the hole's deflection
        bb = np.maximum(b, 4); d = 4 / bb + 15 * np.pi / 4 / bb ** 2 + 128 / 3 / bb ** 3
        k = 1 - WALL * d / bb; sx, sy = x * k, y * k
        def eddy(x0, y0, R, s):
            return s * R * np.log1p(((sx - x0) ** 2 + (sy - y0) ** 2) / R ** 2)
        psi = (-0.45 * sx + 0.85 * sy + 1.5 * np.sin(0.16 * sx + 0.12 * sy) + eddy(-21, 6.5, 4.6, 2.9)
               + eddy(15.5, -12, 3.4, -2.6) + eddy(-13, -13, 2.8, -2.2))
        gy, gx = np.gradient(psi); sky = np.arctan2(gx, -gy)
        self.psi = psi; self.ang = np.where(self.disk | self.ghost, ang, sky)
        self.sky = ~self.disk & (r > 8) & ~self.ghost
        self.c, self.s = np.cos(self.ang), np.sin(self.ang)

    def at(self, F, p):
        i = min(max(int(p[1] / CELL + .5), 0), F.shape[0] - 1); j = min(max(int(p[0] / CELL + .5), 0), F.shape[1] - 1)
        return F[i, j]


WIDTH = {1: 0.0, 2: 0.29, 4: 0.86, 6: 1.42}      # half width in mm of a mark made of 1, 2, 4 or 6 passes


def dab(c, m, rng):
    """One brush mark. The brush lands round (the pen turns there) and lifts open: the bristle passes run out at
    slightly different lengths, so the mark is a loaded stroke, not an outlined pill."""
    if m == 1: return [c]
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; Lm = s[-1]
    t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]; nrm = np.column_stack([-t[:, 1], t[:, 0]])
    def side(h, inset, tail):
        u = inset + (Lm - inset - tail) * (1 - np.cos(np.pi / 2 * np.linspace(0, 1, 40)))
        w = h * np.minimum(1, np.clip((u - inset) / (1.1 * abs(h) + .1), 0, 1) ** .5) * (1 - .22 * (u / Lm) ** 3)
        return np.column_stack([np.interp(u, s, c[:, k]) + w * np.interp(u, s, nrm[:, k]) for k in (0, 1)])
    def pin(h, inset):
        q = rng.uniform(0, min(2.4, .22 * Lm), 2); return np.vstack([side(h, inset, q[0])[::-1], side(-h, inset, q[1])[1:]])
    return {2: lambda: [pin(.29, 0)], 4: lambda: [pin(.86, 0), pin(.29, .62)], 6: lambda: [pin(1.42, 0), pin(.86, .6), pin(.29, 1.2)]}[m]()


class Canvas:
    def __init__(self, F):
        self.F = F; self.D = np.full(F.r.shape, 9.0); self.marks = []; self.rng = np.random.default_rng(SEED)

    def stamp(self, c, w, reach=3.2):
        lo = np.maximum(((c.min(0) - w - reach) / CELL).astype(int), 0); hi = ((c.max(0) + w + reach) / CELL).astype(int) + 1
        sub = self.D[lo[1]:hi[1], lo[0]:hi[0]]
        X, Y = np.meshgrid((np.arange(sub.shape[1]) + lo[0]) * CELL, (np.arange(sub.shape[0]) + lo[1]) * CELL)
        d = cKDTree(densify(c, .15)).query(np.column_stack([X.ravel(), Y.ravel()]), distance_upper_bound=w + reach)[0].reshape(sub.shape) - w
        np.minimum(sub, d, out=sub)

    def trace(self, p, region, need, Lmax, turn):
        F, rng = self.F, self.rng; inset = rng.uniform(0.3, 2.6); h = .4; out = []
        ok = lambda q: inset < q[0] < PW - inset and inset < q[1] < PH - inset and F.at(region, q) and F.at(self.D, q) > need
        if not ok(p): return None
        split = rng.uniform(.3, .7)
        for sgn, Ls in ((-1, Lmax * split), (1, Lmax * (1 - split))):
            q, arm = np.array(p, float), []; l = 0; e = turn
            while l < Ls:
                c, s = F.at(F.c, q), F.at(F.s, q); v = np.array([c * np.cos(e) - s * np.sin(e), s * np.cos(e) + c * np.sin(e)]) * sgn
                if arm and np.dot(v, last) < 0.8: break
                q = q + h * v; last = v
                if not ok(q): break
                arm.append(q); l += h
            out = (arm[::-1] + [np.array(p, float)]) if sgn < 0 else out + arm
        c = np.array(out)
        if len(c) > 6:                                      # soften raster steps
            for _ in range(2): c[1:-1] = (c[:-2] + 2 * c[1:-1] + c[2:]) / 4
        return c

    def paint(self, region, style, tries, minlen, big=False):
        """style(p, rng) -> (colour key, passes, gap mm, max length). Marks are laid beside earlier ones first.
        big=True lays only the widest marks, as a painter blocks in before filling."""
        rng = self.rng; idx = np.argwhere(region); idx = idx[rng.permutation(len(idx))[:tries]]
        queue = []; k = 0; zero = np.zeros(2)
        while queue or k < len(idx):
            if queue: base, nv, w0 = queue.pop(rng.integers(max(len(queue) - 40, 0), len(queue)))
            else: base, nv, w0 = idx[k][::-1] * CELL, zero, 0; k += 1
            p = base + nv * (w0 + .8)
            if not (0 < p[0] < PW and 0 < p[1] < PH) or not self.F.at(region, p): continue
            key, n, gap, Lmax = style(p, rng); done = False
            if big and n < 4: continue
            for m in [q for q in (6, 4, 2, 1) if q <= n and (q > 2 or not big)]:
                w = WIDTH[m]; q = base + nv * (w0 + gap + w + .08)
                if not (0 < q[0] < PW and 0 < q[1] < PH): continue
                c = self.trace(q, region, w + gap - .04, Lmax, rng.normal(0, .05))
                if c is not None and (len(c) - 1) * .4 >= minlen + {1: 0, 2: .8, 4: 3.5, 6: 5.5}[m]: done = True; break
            if not done: continue
            if rng.random() < .5: c = c[::-1]
            self.marks += [(key, q) for q in dab(c, m, rng)]; j = min(int(w / .4 + .5), len(c) // 3); self.stamp(c[j:len(c) - j], w)
            t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
            for sgn in (-1, 1, -1, 1):
                j = rng.integers(len(c)); queue.append((c[j], sgn * np.array([-t[j, 1], t[j, 0]]), w))


def eye(F, cv):
    """The shadow: whole calm circles, close together, disappearing behind the gas that passes in front."""
    out = []; R = 3 * np.sqrt(3) * S - .3
    for k, q in enumerate(np.arange(R, .3, -.52)):
        a = np.linspace(0, 2 * np.pi, max(int(q * 30), 24)) - np.pi / 2 + np.radians(ROLL)
        c = np.column_stack([CX + q * np.cos(a), CY + q * np.sin(a)])
        free = np.array([F.at(F.r, p) < 5.0 and F.at(cv.D, p) > .6 for p in c])
        out += [c[i:j] for i, j in runs(free) if (j - i) * 2 * np.pi * q / len(a) > 2.5]
    return out


def piece():
    F = Fields(); cv = Canvas(F)

    def sun(p, rng):
        h, a, b = F.at(F.heat, p), F.at(F.n1, p), F.at(F.n2, p)
        g = h + .14 * a + .08 * b + rng.normal(0, .05)
        if g > .27: return "sun", 6 if g + rng.normal(0, .12) > .88 else 4 if g + rng.normal(0, .18) > .52 else 2, .52 + .5 * (1 - h), rng.uniform(7, 14)
        if g > .10: return "night", 4 if rng.random() < .4 else 2, .64, rng.uniform(6, 13)
        return "dark", 4 if rng.random() < .4 else 2, .64, rng.uniform(6, 13)

    def night(p, rng):
        s = np.sin(F.at(F.psi, p) * .9) + rng.normal(0, .14)
        if s < -.58: return "dark", 4 if rng.random() < .55 else 2, .64, rng.uniform(7, 14)
        return "night", 4 if rng.random() < .3 + .35 * (s > .3) else 2, .64, rng.uniform(7, 14)

    cv.paint(F.ghost, lambda p, g: ("sun", 2, .55, g.uniform(8, 14)), 1500, 3)
    hot = F.disk & (F.heat > .5)
    cv.paint(hot, sun, 6000, 3.0, big=True); cv.paint(F.disk, sun, 9000, 3.0, big=True)
    cv.paint(F.disk, sun, 16000, 3.4)
    cv.paint(hot, lambda p, g: ("sun", 1, .5, g.uniform(4, 10)), 9000, 2.6)
    cv.paint(F.sky, night, 16000, 3.2, big=True); cv.paint(F.sky, night, 26000, 3.6)
    lay = {k: [q for c, q in cv.marks if c == k] for k in ("sun", "night", "dark")}
    lay["dark"] = eye(F, cv) + lay["dark"]
    W2 = lambda q: q / S
    return {"layers": [("light", ORANGE, [W2(q) for q in lay["sun"]]), ("night", NIGHT, [W2(q) for q in lay["night"]]),
                       ("dark", DARK, [W2(q) for q in lay["dark"]])], "bounds": (0, 0, PW / S, PH / S)}
