"""THE BLACK SUN, round 8. Round 7 with softer colour borders, a calm hole and a clear fork at the top right.

Every stroke is a short piece of a level line of one stream function PSI, drawn once:
  near the hole   PSI = r, the radius of the gas seen at that point through the bent light (60 degrees from face-on);
  further out     the same r, drawn out into the infalling stream, plus the night's eddies and one hollow (FORK).
Colour is decided after the strokes are laid (class Palette). Each place has a recipe, six shares that change smoothly
with the distance to the sun's edge and to the arm; in the gas they follow the observed temperature T ~ F_obs^(1/4).
Strokes take their pens in clusters of 2 to 5 neighbours, always the pen the surroundings lack most.
In the hole (class Well) strokes follow the outline, tightest at the rim, and lean slightly inward to an off-centre eye.
Inside: mm on a 267 x 180 sheet, y up."""
from collections import deque
import math
import numpy as np
from scipy.ndimage import gaussian_filter, distance_transform_edt, map_coordinates, label
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree
from scipy.interpolate import RegularGridInterpolator
from lens import *
from field import *
from forms import *

INCL, ROLL, S = 60, -17.0, 3.75                 # degrees, degrees, mm per M
PW, PH = 267.0, 180.0
CX, CY = PW * 0.565, PH * 0.485                 # the hole's middle
CELL, STEP, SEED = 0.2, 0.25, 5                 # mm, mm, -
DEPTH = (CX + 4.2, CY + 2.8, -28, 2.6)          # the depth of the hole: x, y (mm), tilt (deg), half length (mm)
LEAN = (3, 15, 0)                              # degrees the hole's strokes turn inward: at the outline, on the way down, at the depth
LIP = .78                                       # mm of paper between the near gas and what it hides
OCHRE, ORANGE, RED = "#f0ac00", "#ea6f0c", "#c23a22"
DEEP, LIGHT, DARK = "#1c3a94", "#3c9fd6", "#12121f"
TIP, IN = np.radians(125), np.radians(262)      # disk azimuth where the infalling stream starts, and where it has joined
EDDIES = [(52, 42, 8.0, 9.0, -62, 1.5), (223, 137, 5.9, 16, -50, 1.3), (24, 95, 7.5, 3.0, 90, 1.5)]   # page x, y (mm), size (M), strength, tilt (deg), length : width
FORK = (212, 176, 10, 8)                        # a hollow in PSI at the top right, x, y, size (mm), depth: the current parts from the small curl round it
CURRENTS = [(np.radians(42), np.radians(62), 25), (np.radians(248), np.radians(58), 21)]   # dark of the night: angle, half length, mm

PENS = ("ochre", "orange", "red", "light", "deep", "dark")
# recipes: shares of the six pens where one kind of light rules; places in between get a blend
HOT, WARM, COOL = (.64, .22, .04, .09, .01, 0), (.18, .60, .11, .09, .02, 0), (.07, .27, .53, .10, .03, 0)     # the gas, by temperature
GHOST = (.40, .38, .22, 0, 0, 0)                                                                # the thin arcs above the hole: gas light only
ARM = (.09, .30, .47, .09, .05, 0)                                                             # the infalling arm
DEEPS, LIGHTS, DARKS = (.08, .05, .01, .24, .59, .03), (.09, .05, .01, .61, .23, .01), (.07, .05, .01, .15, .58, .14)     # the night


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
        pp = np.where(p > IN, p - 2 * np.pi, p); t = np.clip((p - TIP) / (IN - TIP), 0, 1); w = np.clip((pp - TIP) / (IN - TIP), -1.2, 1)
        D = 19 * (1 - w) ** 1.55 * ramp(pp, np.radians(-20), np.radians(165))
        rho_g, D_g = np.linspace(-10, 160, 1701), np.linspace(0, 40, 401); h = ramp(rho_g, 13.5, 20)
        inv = np.array([np.interp(rho_g, rho_g + d * h, rho_g) for d in D_g])
        rho = RegularGridInterpolator((D_g, rho_g), inv, bounds_error=False, fill_value=None)((D, np.clip(r, -10, 160)))
        self.rho = rho
        far = np.where(rho < 20, rho, 20 + 5 * (1 - np.exp(-np.maximum(rho - 20, 0) / 9)) + .05 * np.maximum(rho - 20, 0))
        each = [1.25 * e[3] / (1 + oval(X, Y, e)) ** .8 for e in EDDIES]; ed = each[0] + each[2] + .5 * np.sin(.17 * x - .11 * y + 1)
        edge = (np.abs(2 * X / PW - 1) ** 3 + np.abs(2 * Y / PH - 1) ** 3) ** (1 / 3)
        psi = gaussian_filter(np.where(rho < 19, rho, far) + ramp(rho, 17, 32) * ed + ramp(r, 18, 34) * each[1] - FORK[3] * np.exp(-((X - FORK[0]) ** 2 + (Y - FORK[1]) ** 2) / (2 * FORK[2] ** 2)), 14); near = ramp(r, 6.5, 9)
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
        core = np.max([np.exp(-oval(X, Y, e) / .7) for e in EDDIES], axis=0); self.core = core
        self.dark = dark = dark * (1 - ramp(core, .1, .5))                       # the eddies stay light and open
        noise = lambda sig: (lambda n: n / n.std())(gaussian_filter(rng.normal(size=X.shape), sig))
        self.swell, self.lean, self.mood, drift = noise(40), noise(26), noise(34), noise(70); self.drift = noise(45); self.blue = noise(52); self.taste = [noise(48) for _ in PENS]
        # the night thins out in tongues that are functions of PSI, so each tongue is a current of the flow itself
        tongue = np.sin(2.1 * psi + .7) + .6 * np.sin(4.7 * psi + 2)
        room = (1 - edge) * 118 + 4 * drift + 3.5 * tongue - 7 + 16 * core
        ey, ex = np.gradient(edge, CELL); out_ = np.abs(self.c * ex + self.s * ey) / (np.hypot(ex, ey) + 1e-9)      # 1 where strokes would run off outward
        room = room - 11 * gaussian_filter(out_ ** 2, 30) + 2; lab, _ = label(room > 0)
        self.room = np.where(lab == lab[int(CY / CELL), int(CX / CELL)], room, -9)
        sun = .75 + .78 * (1 - self.heat) ** 1.15; sun = np.where(r < 7.6, np.minimum(sun, .95), sun)
        night = (1.70 + .10 * np.sin(1.5 * psi) + .2 * core + .35 * (1 - ramp(self.room, 0, 16))) * (1 - dark) + 1.10 * dark
        self.bend = np.full(X.shape, .8); self.free = np.zeros(X.shape, bool); gap = gaussian_filter(np.where(self.stream & ~self.body, 1.05, np.where(self.body, sun, night)), 4)
        self.edge = signed(self.body | (r < 7)); self.arm = signed(self.stream & (p > TIP)); self.along = t
        both = np.exp(-(np.maximum(-self.edge, 0) / 9) ** 2) * np.exp(-(np.maximum(-self.arm, 0) / 9) ** 2) * (self.edge < 3)     # between the arm and the sun
        self.gap = gap + gaussian_filter(both, 3) * (np.minimum(gap, 1.05) - gap); self.join = both > .35

    def at(self, F, p):
        return F[min(max(int(p[1] / CELL + .5), 0), F.shape[0] - 1), min(max(int(p[0] / CELL + .5), 0), F.shape[1] - 1)]


def signed(mask):
    """Distance to the edge of a region in mm, positive inside."""
    return (distance_transform_edt(mask) - distance_transform_edt(~mask)) * CELL


def unroll(X, Y):
    a = np.radians(ROLL); x, y = X - CX, Y - CY; return x * np.cos(a) + y * np.sin(a), -x * np.sin(a) + y * np.cos(a)


class Well:
    """The hole's own flow. U solves -Laplace(U) = w, zero on the visible outline, with most of the weight w round one
    off-centre place. Strokes follow the level lines of U turned inward by an angle that grows on the way down and eases at
    the depth, so they start along the outline and sink to it in the sense the gas turns."""

    at = Field.at

    def __init__(self, F, inside, box):
        full = np.zeros(F.X.shape, bool); full[box] = inside > 0; idx = -np.ones(full.shape, int); idx[full] = np.arange(full.sum()); r, c = np.nonzero(full); k = idx[r, c]
        rows, cols, vals = [k], [k], [np.full(len(k), 4.0)]
        for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            n = idx[r + dr, c + dc]; a = n >= 0; rows.append(k[a]); cols.append(n[a]); vals.append(np.full(a.sum(), -1.0))
        x0, y0, tilt, half = DEPTH; ct, st = math.cos(math.radians(tilt)), math.sin(math.radians(tilt)); x, y = F.X - x0, F.Y - y0
        along, across = x * ct + y * st, y * ct - x * st; seam = np.hypot(np.maximum(np.abs(along) - half, 0), across + .05 * along ** 2)
        w = .12 + 6 * np.exp(-(seam / 2.6) ** 2)
        U = np.zeros(full.shape); U[full] = spsolve(coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols)))).tocsc(), w[full] * CELL ** 2)
        gy, gx = np.gradient(gaussian_filter(U, 2), CELL); g = np.hypot(gx, gy) + 1e-9; gx, gy = gx / g, gy / g; depth = np.clip(U / U.max(), 0, 1)
        d = np.zeros(full.shape); d[box] = np.maximum(inside, 0)
        lean = LEAN[0] + (LEAN[1] - LEAN[0]) * ramp(d, .5, 8) * (.5 + .5 * ramp(depth, 0, .6)); p = np.radians(lean + (LEAN[2] - lean) * (1 - ramp(seam, .5, 4.5)))
        self.c, self.s = -gy * np.cos(p) - gx * np.sin(p), gx * np.cos(p) - gy * np.sin(p)
        self.ok = d > .4; self.depth = depth; self.gap = .51 + .21 * ramp(d, 2, 8)
        self.lean = F.swell * .5; self.bend = .9 + .9 * (1 - ramp(seam, 1.2, 3.5)); self.free = np.zeros(full.shape, bool); self.d = d; self.room = np.full(full.shape, 9.)


class Brush:
    """Strokes grown one beside another; each takes its own level line of PSI, its own length and a small lean."""

    def __init__(self, F, rng): self.F, self.rng, self.grid, self.lines, self.way, self.ahead = F, rng, {}, [], {}, {}

    def near(self, x, y, d):
        i, j, m = int(x), int(y), int(math.ceil(d))
        for a in range(i - m, i + m + 1):
            for b in range(j - m, j + m + 1):
                for u, v in self.grid.get((a, b), ()):
                    if (u - x) ** 2 + (v - y) ** 2 < d * d: return True
        return False

    def put(self, c):
        for x, y in c: self.grid.setdefault((int(x), int(y)), []).append((x, y))
        t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
        for q, d in zip(c, t): self.way.setdefault((int(q[0]), int(q[1])), []).append((*q, *d))
        for q, d in self.look(c): self.ahead.setdefault((int(q[0]), int(q[1])), []).append((*q, *d))
        self.lines.append(c)

    def look(self, c):
        """Points just ahead of both ends of a stroke, with its direction there."""
        k = min(4, len(c) - 1)
        for e, b in ((c[0], c[k]), (c[-1], c[-1 - k])):
            d = (e - b) / np.hypot(*(e - b))
            for u in np.arange(.1, 1.85, .125): yield e + u * d, d

    def clash(self, c):
        """True if the stroke would point into a neighbour at more than 25 degrees, or bar the way of one already there."""
        def across(book, q, d):
            return any((a - q[0]) ** 2 + (b - q[1]) ** 2 < .14 and abs(u * d[0] + v * d[1]) < .92 and not self.F.at(self.F.free, q) for i in (-1, 0, 1) for j in (-1, 0, 1)
                       for a, b, u, v in book.get((int(q[0]) + i, int(q[1]) + j), ()))
        t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
        return any(across(self.way, q, d) for q, d in self.look(c)) or any(across(self.ahead, q, d) for q, d in zip(c, t))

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
                    if turn > F.at(F.bend, p): break                                   # a tight bend is several strokes, never a hairpin
                last = (c, s); x, y = x + STEP * c, y + STEP * s
                if not (1.5 < x < PW - 1.5 and 1.5 < y < PH - 1.5): return None    # the paper's edge cuts nothing
                if not F.at(ok, (x, y)) or self.near(x, y, F.at(F.gap, (x, y)) * stop): break
                arm.append((x, y))
            arms.append(arm)
        c = np.array(arms[0][::-1] + [tuple(p)] + arms[1]); m = int(least / STEP)
        for cut in range(0, len(c) - m, 3):                                             # too long here: a shorter stroke may still pass freely
            for a in ({0, cut // 2, cut} if cut else {0}):
                d = c[a:len(c) - cut + a]
                if len(d) > m and not self.clash(d): return d
        return None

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


class Palette:
    """Gives every stroke a pen. ``want`` holds each stroke's recipe (six shares). Strokes are taken in random order; each
    starts a cluster of 2 to 5 touching neighbours, side by side or end to end, and the cluster gets the pen that is most
    lacking within about a centimetre. So shares hold in every patch, while the pattern stays irregular."""

    def __init__(self, lines, want, rng, reach=6.0, size=(2, 2, 3, 3, 4, 5)):
        self.mid = mid = np.array([c[len(c) // 2] for c in lines]); n = len(lines); own = np.array([len(c) for c in lines], float)
        P = np.vstack([c[::3] for c in lines]); I = np.concatenate([np.full(len(c[::3]), i) for i, c in enumerate(lines)]); tree = cKDTree(P)
        touch = [set() for _ in lines]
        for i, c in enumerate(lines):
            for q in (c[len(c) // 4], c[len(c) // 2], c[3 * len(c) // 4], c[0], c[-1]): touch[i] |= set(I[tree.query_ball_point(q, 1.9)]) - {i}
        around = cKDTree(mid).query_ball_point(mid, 2.2 * reach); near = [np.array(a) for a in around]
        pull = [np.exp(-((mid[a] - mid[i]) ** 2).sum(1) / (2 * reach ** 2)) * own[a] for i, a in enumerate(near)]
        goal = np.array([w @ want[a] / w.sum() for w, a in zip(pull, near)])       # what the surroundings together ask for, so soft edges stay soft
        pen = np.full(n, -1); have = np.zeros((n, len(PENS)))
        for i in rng.permutation(n):
            if pen[i] >= 0: continue
            total = pull[i].sum(); lack = goal[i] - have[i] / total
            k = int(np.argmax(np.where(want[i] > .005, lack / (want[i] + .02) ** .3 + rng.normal(0, .04, len(PENS)), -9)))
            most = int(rng.choice(size)); most = min(most, 3) if want[i][k] < .1 else most; group = [i]
            while len(group) < most:
                free = [j for g in group for j in touch[g] if pen[j] < 0 and j not in group and want[j][k] > .5 * want[i][k]]
                if not free: break
                group.append(int(rng.choice(free)))
            for g in group: pen[g] = k; have[near[g], k] += pull[g] * own[g] / own[near[g]]
        self.pen = pen
        print("asked / got", (100 * (want * own[:, None]).sum(0) / own.sum()).round(1), (100 * np.bincount(pen, own, len(PENS)) / own.sum()).round(1))


def recipes(F, mid):
    """The shares wanted at each stroke's middle: smooth over 20 to 40 mm, with a slow variation of a few per cent."""
    knots, table = [.44, .58, .75], np.array([COOL, WARM, HOT]); wide = 15.5 + 2.5 * F.drift
    w = ramp(F.edge - 1 + 1.5 * F.taste[0], -wide, wide)                                  # the sun's edge melts over 20 to 25 mm
    s = .95 * (1 - ramp(-F.arm + 1.5 * F.taste[1], -1.5, 9 + 2 * F.taste[2])) * (1 - w)     # the arm sheds strokes to both sides ...
    s = s * gaussian_filter(.2 + .8 * ramp(F.along, .03, .4), 5 / CELL)                    # ... and fades in from its tip
    near = distance_transform_edt(~F.body, return_distances=False, return_indices=True); T = gaussian_filter(np.clip(F.temp, .3, 1)[tuple(near)], 4 / CELL)
    v = F.blue * .9 - 1.5 * F.core; deep = 1 / (1 + np.exp(-2.4 * v)); dark = gaussian_filter(F.dark, 5 / CELL); out = []
    for m in mid:
        a = lambda G: F.at(G, m)
        gas = np.array([np.interp(np.clip(a(T), .4, .8), knots, table[:, k]) for k in range(6)])
        night = (1 - a(deep)) * np.array(LIGHTS) + a(deep) * np.array(DEEPS); night += a(dark) * (np.array(DARKS) - night)
        mix = a(w) * gas + a(s) * np.array(ARM) + (1 - a(w) - a(s)) * night
        mix = mix * np.exp([.12 * a(t) for t in F.taste]); out.append(mix / mix.sum())
    return np.array(out)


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
    def seen(order, r):                                                   # the true image of the circle r
        return to_page(F.rays.circle(order, r, q), q)

    # inside the inner rim every edge is a soft minimum of two true distances, so a curve that reaches the near gas turns along it
    f = Brush(F, rng); rim = seen(0, 6.2); w = 150; i, j = int(CY / CELL), int(CX / CELL); box = (slice(i - w, i + w), slice(j - w, j + w))
    X, Y = F.X[box], F.Y[box]; lip = cKDTree(np.vstack([rim[:-1] * (1 - k) + rim[1:] * k for k in (0, .25, .5, .75)])).query(np.column_stack([X.ravel(), Y.ravel()]))[0].reshape(X.shape)
    lip = np.where(F.r[box] < 6.2, lip, -lip) - LIP
    def under(d, k):
        h = np.maximum(k - np.abs(d - lip), 0) / k; g = gaussian_filter(np.minimum(d, lip) - h * h * k / 4, 1.2)
        return g, max(level_lines(g, X, Y, [0]), key=len)
    inside, outline = under(BC * S - .25 - S * F.b[box], 1.6)
    well = Well(F, inside, box); h = Brush(well, np.random.default_rng(SEED + 2)); ring = np.roll(outline[:-1], 300, axis=0)
    for c in course(np.vstack([ring, ring[:1]]), (5, 12), .7, h.rng): h.put(c)
    queue = deque()
    for c in h.lines[::-1]: h.beside(c, queue)
    sunk = np.argwhere(well.ok); sunk = [tuple(v[::-1] * CELL) for v in sunk[h.rng.permutation(len(sunk))]]
    h.fill(well.ok, list(queue) + sunk, lambda p: 5 + 7 * h.rng.random() ** 1.2, .92, 3); h.fill(well.ok, sunk, lambda p: 5, .88, 1.8)

    for c in course(rim, (5, 11), .8, rng): f.put(c)                      # the disk's inner rim: near gas passes in front
    first = len(f.lines)
    # the ghost image: light that went once round the back; it goes behind the near gas along the gas's own edge
    done, ghost = [outline], []; al = np.mod(np.arctan2(*(lambda u, v: (v, u))(*unroll(X, Y))) + np.pi / 2, 2 * np.pi)
    for r in (8, 100):
        g, c = under(S * (np.interp(al, q, F.rays.circle(1, r, q)) - F.b[box]), 7); c = c[:-1]
        free = np.array([min(np.hypot(*(g - p).T).min() for g in done) > .66 for p in c])
        k = int(np.argmin(free)); c, free = np.roll(c, -k, axis=0), np.roll(free, -k)
        for a, b in runs(free):
            if np.hypot(*np.diff(c[a:b], axis=0).T).sum() > 5: ghost += course(c[a:b], (4.5, 11), .9, rng); done.append(c[a:b])

    def size(p):
        k = 1 / (1 + math.exp(-1.6 * F.at(F.swell, p))); lo, hi = 4.5 + 5 * k, 8.5 + 5.5 * k
        if F.at(F.body, p): h = F.at(F.heat, p); lo, hi = 8 - 3.5 * h + 1.5 * k, 14 - 6 * h + 1.5 * k
        return min(rng.uniform(lo, hi), 14)
    ok = F.r >= 6.3; queue = deque()
    for c in f.lines[:first]: f.beside(c, queue)
    idx = np.argwhere(ok); pick = lambda n: [tuple(v[::-1] * CELL) for v in idx[rng.permutation(len(idx))[:n]]]
    f.fill(ok, list(queue) + pick(50000), size, .82, 3.2); f.fill(ok, pick(90000), size, .76, 2.6)
    f.fill(F.body & ok, pick(90000), lambda p: 4.5, .72, 2.2)               # small gaps left in the gas
    f.fill(F.join & ok, pick(200000), lambda p: 5, .70, 2.2)                # and where the arm runs into it

    mid = np.array([c[len(c) // 2] for c in f.lines])
    lines = [c for c, m in zip(f.lines, mid) if (np.hypot(*(mid - m).T) < 7.5).sum() >= 5] + ghost     # no stroke stands alone at the ragged edge
    want = recipes(F, [c[len(c) // 2] for c in lines]); want[len(lines) - len(ghost):] = GHOST
    want[:first, 3:] = 0; want /= want.sum(1, keepdims=True)     # the inner rim is gas light too
    pen = Palette(lines, want, np.random.default_rng(SEED + 1)).pen
    # the hole: near-black, all dark in the outer 2.5 mm, further in about one stroke in eight is deep blue
    blue = np.array([.14 * ramp(well.at(well.d, c[len(c) // 2]), 2.5, 4) * (np.hypot(*(c[len(c) // 2] - DEPTH[:2])) > 4) for c in h.lines])
    inner = Palette(h.lines, np.column_stack([np.zeros((len(blue), 4)), blue, 1 - blue]), np.random.default_rng(SEED + 3), size=(1,)).pen
    ink = {k: [] for k in PENS}
    for c, k in zip(lines + h.lines, np.r_[pen, inner]): ink[PENS[k]].append(c)
    print({k: len(v) for k, v in ink.items()})
    pens = dict(ochre=OCHRE, orange=ORANGE, red=RED, light=LIGHT, deep=DEEP, dark=DARK)
    return {"layers": [(k, pens[k], [c / S for c in v]) for k, v in ink.items()], "bounds": (0, 0, PW / S, PH / S), "pens": 6, "strokes": 4500}
