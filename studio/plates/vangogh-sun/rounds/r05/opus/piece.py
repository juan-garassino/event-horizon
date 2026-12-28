"""THE BLACK SUN, round 5. Six pens, more air, every mark one open pen line drawn once.

The whole sheet is one stream function PSI, and every stroke is a short piece of one of its level lines:
  near the hole   PSI = r, the radius of the gas seen at that point through the bent light (60 degrees from face-on),
                  so strokes there lie along true orbits as they appear;
  further out     the same r, drawn out into the infalling stream (a smooth, monotone stretch of r), plus the night's eddies.
Because PSI is one smooth function there is no seam between gas and night. The visible part of the hole has its own smooth
function (it is zero on the hole's visible outline), so its strokes turn with the edge and never run into it.
Colour in the gas is the observed temperature, T ~ F_obs^(1/4). Inside: mm on a 267 x 180 sheet, y up."""
from collections import deque
import math
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, label
from scipy.interpolate import RegularGridInterpolator
from lens import *
from field import *
from forms import *

INCL, ROLL, S = 60, -17.0, 3.75                 # degrees, degrees, mm per M
PW, PH = 267.0, 180.0
CX, CY = PW * 0.565, PH * 0.485                 # the hole's middle
CELL, STEP, SEED = 0.2, 0.25, 5                 # mm, mm, -
OCHRE, ORANGE, RED = "#f0ac00", "#ea6f0c", "#c23a22"
DEEP, LIGHT, DARK = "#1c3a94", "#3c9fd6", "#12121f"
TIP, IN = np.radians(125), np.radians(262)      # disk azimuth where the infalling stream starts, and where it has joined
EDDIES = [(52, 42, 8.0, 9.0, -62, 1.5), (222, 137, 4.6, 10.5, -48, 1.5), (30, 122, 3.0, 2.4, 80, 1.5)]   # page x, y (mm), size (M), strength, tilt (deg), length : width
CURRENTS = [(np.radians(42), np.radians(62), 25), (np.radians(248), np.radians(58), 21)]   # dark of the night: angle, half length, mm


def ramp(x, a, b):
    t = np.clip((x - a) / (b - a), 0, 1); return t * t * (3 - 2 * t)


def oval(X, Y, e):
    """Squared distance from an eddy's middle in its own tilted, stretched measure (1 at its size)."""
    x0, y0, R, _, tilt, k = e; c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt)); x, y = X - x0, Y - y0
    return ((x * c + y * s) ** 2 / k + (y * c - x * s) ** 2 * k) / (R * S) ** 2


def to_page(b, q):
    """Lens coordinates (b, alpha) to mm on the page."""
    u, v, a = b * np.sin(q), -b * np.cos(q), np.radians(ROLL)
    return np.column_stack([CX + S * (u * np.cos(a) - v * np.sin(a)), CY + S * (u * np.sin(a) + v * np.cos(a))])


class Rays:
    """Exact light paths, u'' = 3 u^2 - u with u = 1/r, one per impact parameter b, solved from the observer inward (RK4).
    (The shared table b(alpha, r) has a step of 0.1 M near alpha = 65 degrees, which showed as a kink on the inner rim.)"""

    def __init__(self):
        self.b = np.r_[np.arange(.02, 8, .01), np.arange(8, 62, .05)]; self.d = .004; u, w = np.zeros_like(self.b), 1 / self.b; U = [u]
        g = lambda u: 3 * u * u - u
        for _ in range(int(2 * np.pi / self.d) + 2):
            h = self.d; k1, l1 = w, g(u); k2, l2 = w + h / 2 * l1, g(u + h / 2 * k1); k3, l3 = w + h / 2 * l2, g(u + h / 2 * k2); k4, l4 = w + h * l3, g(u + h * k3)
            fell = u >= .9; u = np.where(fell, u, u + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)); w = np.where(fell, 0, w + h / 6 * (l1 + 2 * l2 + 2 * l3 + l4)); U.append(u)
        self.U = np.array(U)

    def swept(self, order, al):
        """Angle a ray turns through between the observer and the disk plane."""
        c = np.cos(al); g = np.arccos(c / np.sqrt(c * c + 1 / math.tan(math.radians(INCL)) ** 2)); return g + np.pi * order

    def r(self, order, al, b):
        j = np.interp(b, self.b, np.arange(len(self.b))); u = map_coordinates(self.U, [self.swept(order, al) / self.d, j], order=1, mode="nearest")
        return 1 / np.maximum(u, 1 / 160)

    def circle(self, order, r, al):
        out = []
        for q in self.swept(order, al):
            u = map_coordinates(self.U, [np.full(len(self.b), q / self.d), np.arange(len(self.b))], order=1); out.append(np.interp(-1 / r, -u, self.b))
        return np.array(out)


class Field:
    def __init__(self):
        rng = np.random.default_rng(SEED); incl = math.radians(INCL)
        X, Y = np.meshgrid(np.arange(0, PW + CELL, CELL), np.arange(0, PH + CELL, CELL)); x, y = (X - CX) / S, (Y - CY) / S
        self.X, self.Y = X, Y; a = np.radians(ROLL)
        u, v = x * np.cos(a) + y * np.sin(a), -x * np.sin(a) + y * np.cos(a)
        b, al = np.hypot(u, v), np.mod(np.arctan2(v, u) + np.pi / 2, 2 * np.pi)
        self.rays = Rays(); r = self.rays.r(0, al, b)                  # radius of the gas seen at every point, exactly
        phi = np.arctan2(v / np.cos(incl), u); p = np.mod(phi, 2 * np.pi); self.r, self.b = r, b
        # the stream: r = rho + D(phi) h(rho), always monotone in rho, so orbits open into a fan and close again
        t = np.clip((p - TIP) / (IN - TIP), -1, 1); D = 19 * (1 - t) ** 1.55 * ramp(p, np.radians(30), np.radians(150)); t = np.maximum(t, 0)
        rho_g, D_g = np.linspace(-10, 160, 1701), np.linspace(0, 40, 401); h = ramp(rho_g, 13.5, 20)
        inv = np.array([np.interp(rho_g, rho_g + d * h, rho_g) for d in D_g])
        rho = RegularGridInterpolator((D_g, rho_g), inv, bounds_error=False, fill_value=None)((D, np.clip(r, -10, 160)))
        self.rho = rho
        far = np.where(rho < 20, rho, 20 + 5 * (1 - np.exp(-np.maximum(rho - 20, 0) / 9)) + .05 * np.maximum(rho - 20, 0))
        ed = sum(e[3] / (1 + oval(X, Y, e)) ** .8 for e in EDDIES)
        ed = ed * 1.25 + .5 * np.sin(.17 * x - .11 * y + 1)
        psi = gaussian_filter(np.where(rho < 19, rho, far) + ramp(rho, 17, 32) * ed, 5); near = ramp(r, 6.5, 9)
        self.psi = psi = np.where(near < 1, r * (1 - near) + psi * near, psi)
        gy, gx = np.gradient(psi, CELL); g = np.hypot(gx, gy) + 1e-9; self.c, self.s = -gy / g, gx / g
        # heat: observed flux; its fourth root is the colour temperature
        rs = np.clip(r, 6, 158); f = np.maximum(flux_observed_vec(rs, 1.0, redshift_vec(rs, al, incl, 1.0, b)), 1e-12)
        self.heat = np.clip(np.log(f / 1e-6) / np.log(28), 0, 1); hot = f ** .25; self.temp = hot / hot[(r > 6) & (r < 20)].max()
        p0 = phi - rs ** -1.5 * 300; g = np.random.default_rng(5)           # clumps sheared by Omega = r^-3/2
        self.clump = sum(np.cos(m * p0 + g.uniform(-5, 5) * np.log(rs) + g.uniform(0, 6.28)) for m in (2, 3, 5)) / 1.22
        self.stream = (p > TIP) & (p < IN) & (np.abs(rho - 19.6) < .15 + 1.5 * t ** .8) & (r > 13)
        self.body = (r >= 6) & (r < 20.5 + .6 * self.clump); self.disk = self.body | self.stream
        out = np.maximum(rho - 20.5, 0) * S; th = np.arctan2(Y - CY, X - CX); dark = np.zeros(X.shape)
        for m, l, w in CURRENTS:
            e = np.clip(np.abs(np.angle(np.exp(1j * (th - m)))) / l, 0, 1); dark = np.maximum(dark, (1 - e ** 2) * (1 - ramp(out, .4 * w, 1.4 * w)))
        self.dark = dark; core = np.max([np.exp(-oval(X, Y, e) / .7) for e in EDDIES], axis=0); self.core = core
        noise = lambda sig: (lambda n: n / n.std())(gaussian_filter(rng.normal(size=X.shape), sig))
        self.swell, self.lean, self.mood, drift = noise(40), noise(26), noise(34), noise(70)
        # the night thins out in tongues that are functions of PSI, so each tongue is a current of the flow itself
        tongue = np.sin(2.1 * psi + .7) + .6 * np.sin(4.7 * psi + 2)
        edge = (np.abs(2 * X / PW - 1) ** 3 + np.abs(2 * Y / PH - 1) ** 3) ** (1 / 3)
        room = (1 - edge) * 118 + 4 * drift + 3.5 * tongue - 7 + 16 * core; lab, _ = label(room > 0)
        self.room = np.where(lab == lab[int(CY / CELL), int(CX / CELL)], room, -9)
        sun = .96 + .60 * (1 - self.heat) ** 1.5; sun = np.where(r < 7.6, np.minimum(sun, .95), sun)
        night = (1.54 + .10 * np.sin(1.5 * psi) + .2 * core + .35 * (1 - ramp(self.room, 0, 16))) * (1 - dark) + 1.10 * dark
        self.gap = gaussian_filter(np.where(self.stream & ~self.body, 1.05, np.where(self.body, sun, night)), 4)

    def at(self, F, p):
        return F[min(max(int(p[1] / CELL + .5), 0), F.shape[0] - 1), min(max(int(p[0] / CELL + .5), 0), F.shape[1] - 1)]


class Brush:
    """Strokes grown one beside another; each takes its own level line of PSI, its own length and a small lean."""

    def __init__(self, F, rng): self.F, self.rng, self.grid, self.lines = F, rng, {}, []

    def near(self, x, y, d):
        i, j, m = int(x), int(y), int(math.ceil(d))
        for a in range(i - m, i + m + 1):
            for b in range(j - m, j + m + 1):
                for u, v in self.grid.get((a, b), ()):
                    if (u - x) ** 2 + (v - y) ** 2 < d * d: return True
        return False

    def put(self, c):
        for x, y in c: self.grid.setdefault((int(x), int(y)), []).append((x, y))
        self.lines.append(c)

    def trace(self, p, ok, size, stop, least):
        F, rng = self.F, self.rng
        if self.near(*p, F.at(F.gap, p) * .95): return None
        want, f, l = size(p), rng.uniform(.15, .85), F.at(F.lean, p)
        t = math.radians(np.clip(2.6 * math.tanh(l) + rng.normal(0, 1.3), -5, 5)); ct, st = math.cos(t), math.sin(t); arms = []
        for sg, n in ((-1, want * f), (1, want * (1 - f))):
            (x, y), arm, last, turn = p, [], None, 0
            while len(arm) * STEP < n:
                c, s = F.at(F.c, (x, y)), F.at(F.s, (x, y)); c, s = sg * (c * ct - s * st), sg * (s * ct + c * st)
                if last:
                    dot = c * last[0] + s * last[1]
                    if dot < .93: break                                   # the middle of an eddy, or two currents meeting
                    turn += math.acos(min(1, dot))
                    if turn > .8: break                                   # a tight bend is several strokes, never a hairpin
                last = (c, s); x, y = x + STEP * c, y + STEP * s
                if not (1.5 < x < PW - 1.5 and 1.5 < y < PH - 1.5): return None    # the paper's edge cuts nothing
                if not F.at(ok, (x, y)) or self.near(x, y, F.at(F.gap, (x, y)) * stop): break
                arm.append((x, y))
            arms.append(arm)
        c = np.array(arms[0][::-1] + [tuple(p)] + arms[1]); return c if (len(c) - 1) * STEP >= least else None

    def beside(self, c, queue):
        t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
        for i in range(int(self.rng.integers(0, 5)), len(c), 6):
            d = self.F.at(self.F.gap, c[i]) * self.rng.uniform(1, 1.08)
            for sg in (1, -1): queue.append((c[i, 0] - sg * d * t[i, 1], c[i, 1] + sg * d * t[i, 0]))

    def fill(self, ok, seeds, size, stop, least):
        F, queue = self.F, deque()
        for p in seeds:
            queue.append(p)
            while queue:
                p = queue.popleft()
                if not (.3 < p[0] < PW - .3 and .3 < p[1] < PH - .3) or not F.at(ok, p) or F.at(F.room, p) < self.rng.normal(0, 2): continue
                c = self.trace(p, ok, size, stop, least)
                if c is not None: self.put(c); self.beside(c, queue)


def course(c, lengths, breath, rng):
    """A true curve laid as single strokes with a breath between them."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; out, a = [], 0
    while s[-1] - a > 1.5:
        b = a + rng.uniform(*lengths)
        if s[-1] - b < lengths[0] * .6: b = s[-1] - (breath if np.hypot(*(c[0] - c[-1])) < .5 else 0)
        u = np.linspace(a, b, max(int((b - a) / STEP), 4)); out.append(np.column_stack([np.interp(u, s, c[:, i]) for i in (0, 1)])); a = b + breath
    return out


def piece():
    F = Field(); rng = np.random.default_rng(SEED); q = np.linspace(0, 2 * np.pi, 1441)
    ink = {k: [] for k in ("ochre", "orange", "red", "light", "deep", "dark")}
    def seen(order, r):                                                   # the true image of the circle r
        return to_page(F.rays.circle(order, r, q), q)

    # the hole: closed level lines of a smooth function that is zero on its visible outline, laid as single strokes
    X, Y = F.X[::1, ::1], F.Y; edge = np.minimum((BC * S - .25) - S * F.b, (6.0 - F.r) * 3.2)
    i, j = int(CY / CELL), int(CX / CELL); w = 130; box = (slice(i - w, i + w), slice(j - w, j + w))
    outline = max(level_lines(gaussian_filter(edge[box], 1.5), X[box], Y[box], [.15]), key=len)
    for c in soft_fill(outline, .50, .64):
        c = c[:-1]; c = np.roll(c, int(rng.integers(len(c))), axis=0); ink["dark"] += course(np.vstack([c, c[:1]]), (8, 15), .6, rng)

    f = Brush(F, rng)
    for c in course(seen(0, 6.2), (5, 11), .8, rng): f.put(c)             # the disk's inner rim: near gas passes in front
    first = len(f.lines)
    # the ghost image: light that went once round the back, going down behind the near gas
    done = [outline]
    for r in (8, 100):
        c = seen(1, r)[:-1]; free = np.array([F.at(F.r, p) < 6.05 and min(np.hypot(*(g - p).T).min() for g in done) > .62 for p in c])
        if free.all() or not free.any(): continue
        k = int(np.argmin(free)); c, free = np.roll(c, -k, axis=0), np.roll(free, -k)
        for a, b in runs(free):
            if b - a > 25: ink["ochre" if r == 8 else "orange"] += course(c[a:b], (4.5, 11), .9, rng); done.append(c[a:b])

    def size(p):
        k = 1 / (1 + math.exp(-1.6 * F.at(F.swell, p))); lo, hi = 4.5 + 5 * k, 8.5 + 5.5 * k
        if F.at(F.body, p): h = F.at(F.heat, p); lo, hi = 8 - 3.5 * h + 1.5 * k, 14 - 6 * h + 1.5 * k
        return min(rng.uniform(lo, hi), 14)
    ok = F.r >= 6.3; queue = deque()
    for c in f.lines[:first]: f.beside(c, queue)
    idx = np.argwhere(ok); pick = lambda n: [tuple(v[::-1] * CELL) for v in idx[rng.permutation(len(idx))[:n]]]
    f.fill(ok, list(queue) + pick(50000), size, .82, 3.2); f.fill(ok, pick(90000), size, .76, 2.6)

    mid = np.array([c[len(c) // 2] for c in f.lines])
    for n, c in enumerate(f.lines):
        m = mid[n]
        if (np.hypot(*(mid - m).T) < 7.5).sum() < 5: continue             # no stroke stands alone at the ragged edge
        a = lambda G: F.at(G, m)
        mood = .55 * a(F.mood) + .75 * rng.normal(); spark = rng.random()
        if n < first or a(F.disk):
            t = a(F.temp) + .07 * mood + .035 * a(F.clump)                                   # observed temperature, with the hand's variation
            if a(F.stream) and not a(F.body): t = .46 + .10 * mood
            key = "ochre" if t > .70 else "orange" if t > .52 else "red"
            if n >= first and a(F.r) > 11 and spark < .045: key = "light"
        else:
            v = 1.5 * a(F.dark) - .9 * a(F.core) + .7 * math.sin(1.5 * a(F.psi)) + .55 * mood
            key = "deep" if v > -.1 else "light"
            if a(F.dark) > .45 and rng.random() < .17 * a(F.dark): key = "dark"
            if spark < .03 + .07 * a(F.core): key = "ochre" if spark < .02 + .05 * a(F.core) else "orange"
        ink[key].append(c)
    print({k: len(v) for k, v in ink.items()})
    pens = dict(ochre=OCHRE, orange=ORANGE, red=RED, light=LIGHT, deep=DEEP, dark=DARK)
    return {"layers": [(k, pens[k], [c / S for c in v]) for k, v in ink.items()], "bounds": (0, 0, PW / S, PH / S), "pens": 6, "strokes": 4500}
