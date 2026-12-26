"""NIGHT WITH A HOLE IN IT, round 5. Calm currents of a far night sky, seen past a Schwarzschild hole.

ONE FUNCTION. The unbent sky carries a stream function psi: long, evenly waving currents that run straight across, with a few
small round stars the currents pass on either side. Nothing in it knows about the hole. Page point -> viewing angle -> exact
total sweep of the light ray (elliptic integrals, lensed-sky/data/physics.py) -> sky point -> psi. The drawing is the level
lines of that composition: outside the ring each line is a row of single pen strokes, inside it strokes are packed side by side.
So the currents part in front of the hole, squeeze along the Einstein ring, close behind it, and come back small and upside down
inside the ring: that is the lens, not a drawn swirl. The colours are painted on the unbent sky too, and the lens carries them along.

Inside the shadow the same rays land on the horizon; the dark strokes follow level lines of one still current
of the angle each ray has turned through before it crosses r = 2M (see hole()). Edge raggedness, lift places and a slight slant are the hand (seeded)."""
import sys
import heapq
import numpy as np
from scipy.spatial import cKDTree
from lens import *
from field import *
from pathlib import Path                            # after the kit: field has a Path of its own
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "lensed-sky" / "data"))
import physics as lp

ORANGE, OCHRE, DEEP, LIGHT, TEAL, INK = "#e0620d", "#e3a008", "#1d3f9e", "#4796d6", "#14857c", "#15151c"      # the six pens
GOLD, NAVY, DARK, STAR, WELL, RIM = "river", "blue", "dark", "star", "hole", "rim"                             # what a stroke belongs to
X0, Y0, X1, Y1 = 15.0, 15.0, 282.0, 195.0          # page mm, y up
HOLE = np.array([180.0, 95.0]); RS = 23.0          # golden section of the width; shadow radius in mm
RO = 16.0; SKY = lp.Sky(RO); K = RS / (2 * np.tan(SKY.shadow / 2))      # observer at r = 16 M; mm per stereographic unit
RING = K * 2 * np.tan(SKY.ring / 2)                # Einstein ring on the page, mm
TILT = np.radians(9.0); CT, ST = np.cos(TILT), np.sin(TILT)             # the currents climb gently to the right
CELL = 0.2

# ---- the unbent sky: u along the currents, v across them, mm from the point straight behind the hole ----
WAVE, AMP = 96.0, 5.0                              # one long regular wave; it dies out only 85 mm to the right of the hole's line of sight
#        page x, y (from the top left, where the star is SEEN), radius, or sky u, v for the two near the line of sight
STARS_SEEN = [(47, 44, 8.6), (92, 33, 5.3), (128, 52, 4.9), (76, 76, 5.1), (38, 92, 4.7), (232, 30, 5.9), (264, 62, 4.9), (176, 27, 4.9),
              (58, 160, 6.5), (100, 178, 5.1), (27, 179, 4.7), (262, 166, 6.1), (237, 180, 4.7)]
STARS_NEAR = [(4.0, -13.6, 5.4), (-9.0, 27.0, 4.6)]

def sky_q(r):
    """Signed distance on the unbent page of the sky point seen r mm from the hole's centre (< 0: light from the other side)."""
    B = np.pi - SKY.sweep(2 * np.arctan(np.asarray(r, float) / K / 2))
    return np.where(np.asarray(r) > RS, 2 * np.tan(np.clip(B, -3.09, 3.09) / 2) * K, np.nan)

def to_uv(x, y):
    dx, dy = x - HOLE[0], y - HOLE[1]; r = np.hypot(dx, dy) + 1e-9; q = sky_q(r) / r
    return q * (dx * CT + dy * ST), q * (-dx * ST + dy * CT)

def calm(u, v):
    """The currents without stars: straight across, with one long regular wave. Only beyond the edges of the
    sheet, on the sky behind the viewer, do they turn round; the lens shows that part as the last millimetres next to the shadow."""
    far = np.exp(-(np.hypot(u, v) / 190) ** 8) / (1 + np.exp((u - 85) / 9)); back = 130 * np.maximum((((u + 35) / 140) ** 4 + ((v - 10) / 115) ** 4) ** .25 - 1, 0)
    return v - far * AMP * np.sin(2 * np.pi * u / WAVE + .9 + v / 70) + 1.6 * back ** 2 / (back + 25)

# ---- the ruling: levels of psi, closer in the river, wider in the blue ----
PSI0 = float(calm(0., 0.))                         # the current that comes from straight behind the hole
RIVER = PSI0 + 6.0; HALF = 12.5                    # the river of light: its middle runs 6 mm above that point
BANDS = [(-400, NAVY), (PSI0 - 62, DARK), (PSI0 - 48, NAVY), (PSI0 - 22, DARK), (RIVER - HALF, GOLD), (RIVER + HALF, NAVY), (PSI0 + 35, DARK), (PSI0 + 46, NAVY),
         (PSI0 + 68, DARK), (PSI0 + 80, NAVY)]
def band(f): return [c for a, c in BANDS if f >= a][-1]
def step(f):
    c = band(f); return {GOLD: 1.36 + .14 * np.exp(-(f - PSI0) ** 2 / 30), NAVY: 1.8, DARK: 1.45}[c]
def ruling(top=330):
    out = []
    for s in (1, -1):
        f = PSI0 + s * step(PSI0) / 2
        while abs(f - PSI0) < top: out.append(f); f += s * step(f)
    return np.sort(np.array(out))
LEVELS = ruling()

def stars():
    """(u, v, radius, psi there); each is nudged across the current until it lies midway between two lines, so every line passes it."""
    out = []
    for x, y, a in STARS_SEEN: u, v = to_uv(np.array(float(x)), np.array(210. - y)); out.append([float(u), float(v), a])
    out += [list(s) for s in STARS_NEAR]
    for s in out:
        f = calm(s[0], s[1]); i = np.searchsorted(LEVELS, f); s[1] += (LEVELS[i - 1] + LEVELS[i]) / 2 - f
        s.append(float(calm(s[0], s[1])))
    return out
STARS = stars()

def pen(kind, x, y, rng):
    """The pen of one whole stroke, from where its middle lies on the unbent sky. Related hues run in long streams along the currents:
    ochre in the middle of the river and orange at its banks; deep blue with streams of light blue and of blue-green. About one
    stroke in fifty is a spark of the opposite colour (none inside the ring, where the sky is small)."""
    if kind in (WELL, RIM): return {WELL: INK, RIM: ORANGE}[kind]
    if kind == STAR: return OCHRE if rng.random() < .68 else ORANGE
    u, v = to_uv(x, y); f = float(calm(u, v)); spark = rng.random() < .018 and np.hypot(x - HOLE[0], y - HOLE[1]) > RING + 4; g = rng.random()
    if kind == GOLD: return DEEP if spark else OCHRE if g < .1 + .78 * np.exp(-((f - RIVER) / 6.5) ** 2) else ORANGE
    if kind == DARK: return LIGHT if spark else DEEP if g < .1 else INK
    a = (.5 + .5 * np.sin(f / 4.6 + 1.2 * np.sin(u / 45))) ** 1.5; b = (.5 + .5 * np.sin(u / 38 + f / 13 + 1)) ** 1.5 * (1 - a)
    return ORANGE if spark else LIGHT if g < .06 + .62 * a else TEAL if g > .97 - .6 * b else DEEP

def rings(s, squeeze):
    """Radii (on the sky) of the rings of strokes in a star of radius s, about 1.15 mm apart on paper. They stop at 1.6 mm: inside that a
    short stroke would point into the next one. ``squeeze`` = how much the lens narrows the star."""
    a, out = (s - .7) * squeeze, []
    while a > 1.6: out.append(a / squeeze); a -= 1.15
    return out

def psi(u, v, which=None):
    """The currents, parted round every star as water parts round a round stone; the push has died away three radii out."""
    f = calm(u, v)
    for a, b, s, f0 in which or STARS:
        d = np.hypot(u - a, v - b); w = np.where(d < s, 1., (s / np.maximum(d, s)) ** 2 * np.exp(-(np.maximum(d - s, 0) / (1.6 * s)) ** 2))
        f = f - w * (f - f0)
    return f

# ---- laying the strokes ----
class Sheet:
    """First the rows: lines are taken in order, and what comes too close to a line already there is left out. Then each row is laid
    as single pen strokes, one after the other."""
    def __init__(self, rng): self.rng, self.rows, self.tree, self.late, self.lifts, self.tan, self.strokes = rng, [], None, [], [], [], []
    def clear(self, p):
        d = np.full(len(p), 99.)
        if self.tree is not None: d = self.tree.query(p)[0]
        if self.late: d = np.minimum(d, cKDTree(np.vstack(self.late)).query(p)[0])
        return d
    def add(self, lines, gap, how, minlen=5.0, loose=0.):
        """Free runs of these lines, at least ``gap`` mm from all earlier ones. ``loose``: such a run starts and stops up to this much later."""
        for q in lines:
            p = densify(np.asarray(q, float), .15)
            if len(p) < 8: continue
            ok = self.clear(p) >= gap; closed = np.hypot(*(p[0] - p[-1])) < .3
            k = 5; t = np.gradient(p, axis=0); th = np.unwrap(np.arctan2(t[:, 1], t[:, 0])); hook = np.zeros(len(p)); hook[k:-k] = np.abs(th[2 * k:] - th[:-2 * k])
            if how.get("hook"): ok &= hook < how["hook"]                    # no pen turns that tight in a current
            if closed and ok.all(): runs_ = [(p, True)]
            else:
                if closed: i = int(np.argmin(ok)); p, ok = np.roll(p[:-1], -i, 0), np.roll(ok[:-1], -i)
                if how.get("hook") and not closed:                          # the two arms of a sharp bend keep their distance too
                    for i, near in enumerate(cKDTree(p).query_ball_point(p, .5)): ok[i] &= max(abs(np.array(near) - i)) < 16
                runs_ = []
                for a, b in runs(ok):
                    if loose: a, b = a + int(self.rng.uniform(0, loose) / .15), b - int(self.rng.uniform(0, loose) / .15)
                    if b > a: runs_.append((p[a:b], False))
            for c, cl in runs_:
                if len(c) * .15 < minlen: continue
                self.rows.append((c, cl, how)); self.late.append(c)
                if len(self.late) > 40: self.tree = cKDTree(np.vstack([r[0] for r in self.rows])); self.late = []
    def finish(self):
        P_ = np.vstack([r[0] for r in self.rows]); I = np.repeat(np.arange(len(self.rows)), [len(r[0]) for r in self.rows]); T = cKDTree(P_)
        self.all = T, I, np.vstack([(lambda t: t / np.maximum(np.hypot(*t.T), 1e-9)[:, None])(np.gradient(r[0], axis=0)) for r in self.rows])
        for i, (row, closed, how) in enumerate(self.rows):
            d, j = T.query(row, k=36); room = np.where(I[j] != i, d, 9.).min(1).clip(0, 2.4)      # paper beside the row
            self.me = i; self.lay(row, room, closed, **{k: v for k, v in how.items() if k != "hook"})
    def meets(self, p, d, reach=1.7):
        """Would a stroke that ends at p, heading d, run into another row at more than 20 degrees?"""
        T, I, tan = self.all; ray = p + np.arange(0, reach, .2)[:, None] * d; r, j = T.query(ray, k=4, distance_upper_bound=.32)
        ok = np.isfinite(r); j = j[ok]; j = j[I[j] != self.me]
        return bool(len(j)) and bool((np.abs(tan[j] @ d) < .94).any())
    def lay(self, row, room, closed, colour, length, lift=.8, sway=0., sweep=1.9, least=2.6):
        """One row -> strokes. ``length(p)`` gives (shortest, longest); a lift keeps away from the lifts of the rows beside it."""
        U = self.rng.uniform
        if closed: k = int(self.rng.integers(len(row) - 1)); row, room = np.vstack([row[k:-1], row[:k + 1]]), np.r_[room[k:-1], room[:k + 1]]
        d = np.r_[0, np.cumsum(np.hypot(*np.diff(row, axis=0).T))]; t = np.gradient(row, axis=0); th = np.unwrap(np.arctan2(t[:, 1], t[:, 0]))
        turn = np.r_[0, np.cumsum(np.abs(np.diff(th)))]; end = d[-1] - (lift if closed else 0); s = 0.; first = not closed and end > 12
        at = lambda s: np.array([np.interp(s, d, row[:, 0]), np.interp(s, d, row[:, 1])])
        if not closed:                                                      # a row neither starts nor stops with its tip aimed at another line
            ray = lambda x, sign: self.meets(at(x), sign * np.array([np.cos(np.interp(x, d, th)), np.sin(np.interp(x, d, th))]))
            while s < min(5, end / 3) and ray(s, -1): s += .3
            stop = end
            while stop > end - min(5, end / 3) and ray(stop, 1): stop -= .3
            end = stop
        while s < end - least:
            lo, hi = length(at(s)); hi = min(hi, np.interp(np.interp(s, d, turn) + sweep, turn + 1e-9 * d, d) - s)
            if first: lo, first = .35 * lo, False                            # rows do not start in step
            lo = min(lo, .75 * hi); trial = s + np.r_[U(lo, hi, 12), U(.45 * lo, lo, 8)]; i = np.searchsorted(d, trial).clip(0, len(d) - 1); g = lift * U(.85, 1.2)
            if self.lifts:
                L = np.array(self.lifts); v = L[None] - row[i][:, None]; a = np.abs(v[..., 0] * np.cos(th[i])[:, None] + v[..., 1] * np.sin(th[i])[:, None])
                b = np.abs(-v[..., 0] * np.sin(th[i])[:, None] + v[..., 1] * np.cos(th[i])[:, None]); score = (a + 2 * b).min(1).clip(0, 4.5)
            else: score = np.zeros(20)
            score[12:] -= 3
            for n, k in enumerate(i):                                       # never lift where the stroke would point into another line
                j = min(k + 5, len(row) - 1); score[n] -= 6 * (self.meets(row[k], np.array([np.cos(th[k]), np.sin(th[k])])) + self.meets(row[j], -np.array([np.cos(th[j]), np.sin(th[j])])))
            e = trial[int(np.argmax(score + .4 * U(size=20)))]
            if end - s <= hi * 1.12: e = end
            elif end - e < least + lift:
                fit = trial[trial <= end - least - lift]; e = fit[int(np.argmax((score + .4 * U(size=20))[trial <= end - least - lift]))] if len(fit) else s + (end - s - g) / 2
            m = (d >= s) & (d <= e); q = row[m][::2]
            if e - s >= least and len(q) > 4:
                z = self.hand(q, sway * min(1, (e - s) / 8) * (room[m].min() - .55)) if sway else q; way = lambda a, b: (a - b) / max(np.hypot(*(a - b)), 1e-9)
                if sway and (self.meets(z[-1], way(z[-1], z[-3])) or self.meets(z[0], way(z[0], z[2]))): z = q
                self.strokes.append((colour(self.rng) if callable(colour) else colour, z))
                if e < end - .1: self.lifts.append(at(e + g / 2))
            s = e + g
    def hand(self, q, r):
        """The hand is not a ruler: a small slant and bow, never more than the paper beside the line allows."""
        if r <= 0: return q
        n = np.gradient(q, axis=0); n = np.column_stack([-n[:, 1], n[:, 0]]) / np.maximum(np.hypot(*n.T), 1e-9)[:, None]
        a, b, c = self.rng.normal(0, 1, 3).clip(-1.7, 1.7) * r; w = np.linspace(-1, 1, len(q)); return q + n * (.4 * a + b * w + .6 * c * (w ** 2 - .33))[:, None]

class Brush:
    """Where the lens squeezes the currents too tight for rows, strokes are laid one beside the other: each follows the level line of
    the field through its first point, leaning up to 6 degrees to stay beside its neighbour, and stops before it comes closer than
    ``gap`` to a stroke already there."""
    h = .05
    def __init__(self, strokes, rng):
        self.rng, self.out = rng, []; self.ink = np.zeros((int((Y1 - Y0) / self.h) + 200, int((X1 - X0) / self.h) + 200), bool); self.disc = {}; self.way = np.zeros(self.ink.shape + (2,), np.float32); self.ahead = np.zeros_like(self.way); self.ends = []
        for q in strokes: self.mark(q)
    def ij(self, p): return ((p[..., 1] - Y0) / self.h + 100.5).astype(int), ((p[..., 0] - X0) / self.h + 100.5).astype(int)
    def mark(self, q):
        q = densify(q, .04); t = np.gradient(q, axis=0); k = self.ij(q); self.ink[k] = True; self.way[k] = t / np.maximum(np.hypot(*t.T), 1e-9)[:, None]
        for e, d in ((q[0], q[0] - q[min(12, len(q) - 1)]), (q[-1], q[-1] - q[-min(13, len(q))])):       # keep the paper just ahead of a tip free of lines that cross it
            d = d / max(np.hypot(*d), 1e-9); self.ahead[self.ij(e + np.arange(.1, 1.6, .04)[:, None] * d)] = d; self.ends.append(e)
    def crosses(self, p, d):
        i, j = self.ij(p); w = self.ahead[i - 5:i + 6, j - 5:j + 6].reshape(-1, 2); w = w[np.abs(w).sum(1) > 0]
        return bool(len(w)) and bool((np.abs(w @ d) < .9).any())
    def meets(self, p, d):
        """Would a stroke that ends at p, heading d, run into another one at more than 20 degrees?"""
        i, j = self.ij(p + np.arange(.45, 1.75, .1)[:, None] * d)
        for a, b in zip(i, j):
            w = self.way[a - 5:a + 6, b - 5:b + 6][self.ink[a - 5:a + 6, b - 5:b + 6]]
            if len(w): return bool((np.abs(w @ d) < .94).any())
        return False
    def follow(self, p, d, m, gap):
        for q in np.arange(gap - .1, gap + .35, .05):
            i, j = self.ij(p + m * q)
            if self.ink[i, j]: return float(np.clip(.8 * (q - gap - .03), -.1, .1) * np.sign(d[0] * m[1] - d[1] * m[0]))
        return 0.
    def clear(self, p, gap):
        k = int(round(gap / self.h))
        if k not in self.disc: a, b = np.mgrid[-k:k + 1, -k:k + 1]; m = np.hypot(a, b) < k - .2; self.disc[k] = a[m], b[m]
        (i, j), (a, b) = self.ij(p), self.disc[k]; return not self.ink[a + i, b + j].any()
    def walk(self, p, sign, gap, most, m=None):
        out, last, turn = [], None, 0.
        while len(out) * .25 < most:
            d = self.dir(p)
            if d is None: break
            d = d * (sign if last is None else np.sign(d @ last) or 1); e = self.dir(p + d * .125)
            if e is None: break
            d = e * (np.sign(e @ d) or 1)
            if m is not None:
                n = np.array([-d[1], d[0]]); m = n * (np.sign(m @ n) or 1); a = self.follow(p, d, m, gap); d = d * np.cos(a) + n * np.sin(a)
            if last is not None:
                a = abs(np.arctan2(last[0] * d[1] - last[1] * d[0], d @ last)); turn += a
                if a > .25 or turn > 1.7: break
            p = p + d * .25
            if self.dir(p) is None or not self.clear(p, gap) or self.crosses(p, d): break
            out.append(p); last = d
        return out
    def fill(self, F, X, Y, seeds, style, order, passes=((.75, 6.), (.4, 4.), (.15, 2.6))):
        """``order(level)``: strokes are laid from the lowest value up, so one front moves over the paper and leaves no seams."""
        cell = X[0, 1] - X[0, 0]; gy, gx = np.gradient(F, cell); n = np.hypot(gx, gy); x0, y0 = X[0, 0], Y[0, 0]; ny, nx = F.shape; tx, ty = -gy / n, gx / n; U = self.rng.uniform
        def direction(p):
            i, j = int((p[1] - y0) / cell + .5), int((p[0] - x0) / cell + .5)
            if not (0 <= i < ny and 0 <= j < nx) or not np.isfinite(tx[i, j]): return None
            return np.array([tx[i, j], ty[i, j]])
        self.dir = direction; level = lambda p: F[int((p[1] - y0) / cell + .5), int((p[0] - x0) / cell + .5)]
        for frac, floor in passes:
            queue, count = [], 0
            def put(p, m):
                nonlocal count
                if direction(p) is not None: heapq.heappush(queue, (order(level(p)), count, p, m)); count += 1
            for q in seeds: put(np.asarray(q, float), None)
            while queue:
                _, _, p, m = heapq.heappop(queue)
                colour, (lo, hi), gap = style(level(p), p); L = U(lo, hi)
                if not self.clear(p, gap): continue
                a, b = self.walk(p, -1, gap, L, m), self.walk(p, 1, gap, L, m); c = np.array(a[::-1] + [p] + b); w = int(L / .25)
                if len(c) * .25 < max(frac * L, floor): continue
                if len(c) > w:                                              # lifts keep away from the lifts beside them
                    E = np.array(self.ends); best = -1; full = c
                    def beside(x, d):
                        d = d / np.hypot(*d); v = E - x; a, b = np.abs(v @ d), np.abs(v @ np.array([-d[1], d[0]])); q = (a + b)[b > .3]; return min(q.min(), 4.5) if len(q) else 4.5
                    for _ in range(40):
                        w = int(U(max(lo, frac * L), hi) / .25); i = int(np.clip(len(a) - U() * w, 0, max(len(full) - w, 0))); g = full[i:i + w]
                        z = min(beside(g[0], g[0] - g[2]), beside(g[-1], g[-1] - g[-3])) + .3 * U()
                        if z > best: best, c = z, g
                c = np.column_stack([gaussian_filter1d(c[:, j], 2.5, mode="nearest") for j in (0, 1)])
                for _ in range(2):                                          # an end that points into another line is lifted earlier
                    c = c[::-1]; cut = 0
                    while cut < 16 and len(c) > 8 and self.meets(c[-1], (c[-1] - c[-4]) / np.hypot(*(c[-1] - c[-4]))): c = c[:-1]; cut += 1
                if len(c) * .25 < floor or self.meets(c[-1], (c[-1] - c[-4]) / np.hypot(*(c[-1] - c[-4]))) or self.meets(c[0], (c[0] - c[3]) / np.hypot(*(c[0] - c[3]))): continue
                self.mark(c); self.out.append((colour, c if U() < .5 else c[::-1]))
                t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
                put(c[0] - t[0] * (gap + U(.08, .25)), None); put(c[-1] + t[-1] * (gap + U(.08, .25)), None)
                for side in (-1, 1):
                    for i in self.rng.integers(0, len(c), 5): n = side * np.array([-t[i, 1], t[i, 0]]); put(c[i] + n * (gap + U(.03, .08)), -n)

def hole():
    """What fills the shadow is the horizon. A captured ray of impact parameter b crosses r = 2M after turning by L(b) round the hole's
    centre: zero in the middle, without bound at the rim. U, V = that turn, along and across the currents. The strokes follow level lines
    of V + 0.3 sqrt(1 + U^2) + 0.36 max(L - 1.2, 0)^2: one still current that arches over the near side of the horizon and turns round low down."""
    x, w = np.polynomial.legendre.leggauss(400); C = 3 * np.sqrt(3)
    b = C * (1 - np.r_[np.linspace(1 - 1e-6, .02, 1500), np.geomspace(.02, 1e-7, 1500)[1:]]); e = np.sqrt((C - b) * (C + b) / (27 * b * b))
    lo, hi = np.arcsinh((1 / RO - 1 / 3) / e), np.arcsinh((1 / 6) / e); s = (hi - lo)[:, None] / 2 * x + (hi + lo)[:, None] / 2; h = np.sinh(s)
    L = (np.cosh(s) / np.sqrt(1 + 2 * h * h * (1 / 3 + e[:, None] * h + 1 / 6)) * w).sum(1) * (hi - lo) / 2
    X, Y = grid((-RS, -RS, RS, RS), 460); r = np.hypot(X, Y) + 1e-9; S = np.where(r < RS - .1, np.interp(r, np.r_[0, K * 2 * np.tan(lp.theta_of_b(b, RO) / 2)], np.r_[0, L]), np.nan)
    U, V = S / r * (X * CT + Y * ST), S / r * (-X * ST + Y * CT)
    return X + HOLE[0], Y + HOLE[1], V + .3 * np.sqrt(1 + U * U) + .36 * np.maximum(S - 1.2, 0) ** 2

def piece():
    rng = np.random.default_rng(1890); sh = Sheet(rng); U = rng.uniform
    X, Y = grid((X0 - 3, Y0 - 3, X1 + 3, Y1 + 3), int((X1 - X0 + 6) / CELL) + 1); r = np.hypot(X - HOLE[0], Y - HOLE[1])
    u, v = to_uv(X, Y); f = np.where(r > RING, psi(u, v), PSI0)             # the ring itself is the level PSI0: no line of the sky crosses it
    edge = lambda p: np.min([p[:, 0] - X0, X1 - p[:, 0], p[:, 1] - Y0, Y1 - p[:, 1]], 0)

    def trim(lines, f0=None):                                               # each current starts and stops at its own distance from the margin
        res = []
        for q in lines:
            q = densify(q, .15); depth = .2 + 4.0 * U() ** 1.5 + (0 if f0 is None else 1.3 * (1 + np.sin(f0 / 2.7 + 1.6 * np.sin(f0 / 11))))
            res += [q[a:b] for a, b in runs(edge(q) > depth) if (b - a) * .15 > (4 if f0 is None else 9)]
        return res
    near = lambda p: np.exp(-(max(abs(np.hypot(*(p - HOLE)) - RING) - 6, 0) / 24) ** 2)       # 1 along the Einstein ring
    length = lambda p: (7 + 4.5 * near(p), 12.5 + 1.5 * near(p))

    for a, b, s, f0 in STARS[:len(STARS_SEEN)]:                             # far stars: rings of equal distance from the star, on the sky
        d = np.where(r > RING, np.hypot(u - a, v - b), np.nan); q = np.hypot(a, b); rr = np.linspace(RING, 260, 4000)
        how = dict(colour=STAR, length=lambda p: (2.8, 5.5), lift=1.1, sweep=2.6, least=1.8)
        rad = rings(s, min(np.interp(q, sky_q(rr), 1 / np.gradient(sky_q(rr), rr)), np.interp(q, sky_q(rr), rr) / q))
        for k, lv in enumerate(rad):
            sh.add(trim(level_lines(d, X, Y, [lv], 1.5)), .6, dict(how, colour=NAVY if k == 0 and s > 5.5 else STAR), 2.0)
        i, j = np.unravel_index(np.nanargmin(d), d.shape); t = np.linspace(-.44, .44, 9); k = U(0, 3)      # its heart: one touch of the pen, 1 mm
        c = np.column_stack([t, .1 * (1 - (t / .44) ** 2)]) @ np.array([[np.cos(k), np.sin(k)], [-np.sin(k), np.cos(k)]]); sh.strokes.append((STAR, c + [X[i, j], Y[i, j]]))
        rr = np.linspace(RS + 1, RING, 4000); rr = rr[np.argmin(np.abs(sky_q(rr) + q))]; phi = np.arctan2(b, a) + TILT + np.pi
        w = max(np.arcsin(s / q), 1.3 / rr); t = np.linspace(phi - w, phi + w, 40)            # it comes back inside the ring so small that it is one stroke long
        if abs(np.sin(phi - TILT)) > .45:                                   # (left out where the currents run at the hole head on)
            sh.add([HOLE + rr * np.column_stack([np.cos(t), np.sin(t)])], .8, dict(how, length=lambda p: (6, 9)), 1.5)
    # the currents: nearest to the line of sight first; then lines between them, where the lens has opened the paper
    by = lambda a: a[np.argsort(np.abs(a - PSI0))]; mid = (LEVELS[1:] + LEVELS[:-1]) / 2; quart = np.r_[LEVELS[1:] + mid, LEVELS[:-1] + mid] / 2
    for levels, gaps, loose in ((by(LEVELS), {}, 0.), (by(mid[np.abs(mid - PSI0) > .1]), {NAVY: 1.45, GOLD: 1.2, DARK: 1.2}, 9.), (by(quart), {NAVY: 1.45, GOLD: 1.25, DARK: 1.25}, 6.)):
        for lv in levels[np.abs(levels - PSI0) < 130]:
            c, o = band(lv), [band(lv + x) for x in (-1.5, 1.5)]; o = [x for x in o if x != c]
            pick = c if not o else (lambda g, c=c, o=o[0]: o if g.random() < .22 else c)       # at a bank the two pens mix
            sh.add(trim(level_lines(f, X, Y, [lv], 5), lv), gaps.get(c, {GOLD: .62}.get(c, .74)), dict(colour=pick, length=length, sway=.29, hook=1.05), 5.5, loose)
    # the second Einstein ring: the same point behind the hole, seen by light that went once more round it
    th = np.linspace(0, 2 * np.pi, 1500); sh.add([HOLE + (RS + .55) * np.column_stack([np.cos(th), np.sin(th)])], .3, dict(colour=RIM, length=lambda p: (9, 14), lift=.7, sweep=1.2))
    sh.finish(); br = Brush([q for _, q in sh.strokes], rng)
    # the mirrored sky, between the ring and the shadow
    m = (r < RING + .1) & (r > RS + 1.1); i, j = np.nonzero(r < RING + 36); w = slice(i.min(), i.max() + 1), slice(j.min(), j.max() + 1)
    fin = np.where(m, psi(u, v, STARS[-len(STARS_NEAR):]), np.nan)[w]; t = U(0, 2 * np.pi, 1600); rad = np.r_[np.full(100, RING - .6), U(RS + 1.2, RING, 1500)]
    for a, b, s, f0 in STARS[-len(STARS_NEAR):]:                            # the two bent stars: arcs of light along the ring
        d = np.hypot(u - a, v - b)[w]; d = np.where((m[w] | (r[w] > RING)) & (d < s - .35), r[w], np.nan); i, j = np.nonzero(d > 0); k = rng.integers(len(i), size=400)
        br.fill(d, X[w], Y[w], np.column_stack([X[w][i[k], j[k]], Y[w][i[k], j[k]]]), lambda f0, p: (STAR, (5, 14), .6), lambda f0: f0, ((.6, 4.), (.2, 3.)))
    br.fill(fin, X[w], Y[w], (HOLE + rad[:, None] * np.column_stack([np.cos(t), np.sin(t)]))[::-1],
            lambda f0, p: (band(f0), (8, 14), {GOLD: .64, NAVY: .82, DARK: .76}[band(f0)]), lambda f0: abs(f0 - PSI0))
    HX, HY, h = hole(); t = U(-1, 1, (400, 2)) * RS
    br.fill(h, HX, HY, np.vstack([HOLE + t, HOLE + [[0, RS - .15]]]), lambda f0, p: (WELL, (8, 14), .51), lambda f0: -f0, ((.8, 6.), (.5, 4.), (.15, 2.2), (.1, 1.6)))
    by_pen = {c: [] for c in (OCHRE, ORANGE, LIGHT, TEAL, DEEP, INK)}
    for kind, q in sh.strokes + br.out: x, y = q[len(q) // 2]; by_pen[pen(kind, x, y, rng)].append(q)
    print({k: len(q) for k, q in by_pen.items()}, "ring mm", round(RING, 1)); names = ("ochre", "orange", "light blue", "blue-green", "deep blue", "dark")
    return {"layers": [(n, c, q) for n, (c, q) in zip(names, by_pen.items())], "bounds": (X0, Y0, X1, Y1), "pens": 6, "strokes": 4500}
