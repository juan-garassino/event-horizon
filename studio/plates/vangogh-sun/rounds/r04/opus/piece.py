"""THE BLACK SUN, round 4. Every mark is one open pen line, drawn once.

One flow covers the sheet: gas along its apparent orbit (constant r in the bent-light image, 60 degrees from face-on),
a stream of infalling gas, the night parting round the sun and thinning out in tongues, and the hole's broad arcs
going down behind the near gas. Each stroke is grown on its own beside its neighbours, with its own length and lean.
Tone is only their spacing and length. Units inside are mm on a 267 x 180 sheet, y up."""
from collections import deque
import math
import numpy as np
from scipy.ndimage import gaussian_filter1d, label, map_coordinates, distance_transform_edt, gaussian_filter
from lens import *
from forms import *

INCL, ROLL, S = 60, -17.0, 3.75            # degrees, degrees, mm per M
PW, PH = 267.0, 180.0
CX, CY = PW * 0.565, PH * 0.485            # the hole's middle
EYE = (CX + 1.5, CY - 3.5)                 # where its strokes close, a slit as tilted as the disk
CELL = 0.2                                 # mm, raster for the fields
STEP = 0.25                                # mm along a flow line
SEED = 11
AXIS = np.array([-.17, -.985])               # which way the hole's arcs sink, square to the disk's near side
ORANGE, NIGHT, DARK = "#e98300", "#1b3f9c", "#111111"
SHEAR_T = 300.0                            # how long the clumps have been sheared, in M
WALL = 60.0                                # distance of the night's currents behind the hole, in M
PHI_TIP, PHI_IN = np.radians(125), np.radians(262)   # disk azimuth where the infalling stream starts and has merged
TOP = 3.4                                  # the wave over the sun, centred on the upper paper edge
# eddies of the night: page x, y (mm, y up), size (M), strength; all turn against the disk, like meshed gears
# eddies of the night: page x, y (mm, y up), size (M), strength; all turn against the disk, like meshed gears.
# One large, one medium, one small that melts into the flow.
EDDIES = [(50, 40, 8.5, 10.5), (225, 134, 5.0, 6.0), (30, 122, 3.0, 3.2)]
# the dark of the night hugs the disk: (middle and half length as page angle about the hole, width in mm)
CURRENTS = [(np.radians(42), np.radians(62), 25), (np.radians(248), np.radians(58), 21)]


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
        body = (r >= 6) & (r < 20.5 + .45 * self.n1)
        # the infalling stream: a spiral r_c(phi) that steepens outward, thin at its tip, as wide as it gets where it merges
        p = np.mod(phi, 2 * np.pi); t = np.clip((p - PHI_TIP) / (PHI_IN - PHI_TIP), 0, 1)
        rc = 17.5 + 19 * (1 - t) ** 1.55; half = .2 + 3.6 * t ** .7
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
        sky = along(self.psi, 4); self.out = out; core = np.zeros(X.shape)
        for x0, y0, R, s in EDDIES:                                 # strokes wind into an eddy instead of closing on themselves
            e = np.exp(-((X - x0) ** 2 + (Y - y0) ** 2) / (R * S * .8) ** 2); core = np.maximum(core, e); sky = sky + np.radians(16) * e
        th = np.arctan2(Y - CY, X - CX); dark = np.zeros(X.shape)
        for m, l, width in CURRENTS:
            e = np.clip(np.abs(np.angle(np.exp(1j * (th - m)))) / l, 0, 1)
            dark = np.maximum(dark, (1 - e ** 2) * (1 - smooth(out, .45 * width, 1.25 * width)))
        self.dark = dark
        # one continuous flow for gas and night: blend directions across the disk's outer edge, never across its inner one
        ang = np.where(self.disk, gas, sky); solid = (r >= 6).astype(float); wt = gaussian_filter(solid, 14) + 1e-9
        c2, s2 = (gaussian_filter(f(2 * ang) * solid, 14) / wt for f in (np.cos, np.sin))
        ang = np.where(r < 6, circ, np.arctan2(s2, c2) / 2)
        # the hole: broad arcs, each a little flatter echo of the shadow's round edge, sinking behind the near gas. They
        # share no middle: the arc of level q is a circle of radius R(q) whose own middle sinks faster than it shrinks.
        self.depth = distance_transform_edt(self.hole) * CELL; px, py = X[self.hole] - CX, Y[self.hole] - CY
        lev = np.full(px.shape, 1.0); todo = np.ones(px.shape, bool); arc = lambda q: (AXIS * (13.3 * q + 9.9 * q * q), BC * S * (1 - .45 * q))
        for q in np.linspace(0, 1.1, 221):
            m, R = arc(q); hit = todo & (np.hypot(px - m[0], py - m[1]) >= R); lev[hit] = q; todo &= ~hit
        m, R = arc(lev[:, None]); ang = ang.copy(); ang[self.hole] = np.arctan2(py - m[:, 1], px - m[:, 0]) + np.pi / 2
        n = gaussian_filter(rng.normal(size=X.shape), 22); n = n / n.std()
        self.ang = ang; self.c, self.s = np.cos(ang), np.sin(ang)
        self.swell = gaussian_filter(rng.normal(size=X.shape), 40); self.swell /= self.swell.std()     # long and short strokes in clusters
        self.lean = gaussian_filter(rng.normal(size=X.shape), 24); self.lean /= self.lean.std()        # which way a patch of strokes leans
        # the night thins out toward the paper's edge in uneven tongues: noise dragged along the flow, so a tongue is a current
        k = 5; A0 = ang[::k, ::k]; N = gaussian_filter(rng.normal(size=A0.shape), 3.2); I, J = np.indices(A0.shape).astype(float); acc = N.copy()
        for sg in (1, -1):
            i, j, c0, s0 = I.copy(), J.copy(), sg * np.cos(A0), sg * np.sin(A0)
            for _ in range(26):
                i, j = i + s0, j + c0; q = map_coordinates(ang, [i * k, j * k], order=0, mode="nearest"); c1, s1 = np.cos(q), np.sin(q)
                f = np.where(c1 * c0 + s1 * s0 < 0, -1, 1); c0, s0 = c1 * f, s1 * f; acc += map_coordinates(N, [i, j], order=1, mode="nearest")
        rank = acc.ravel().argsort().argsort().reshape(acc.shape) / acc.size
        rank = map_coordinates(rank, [Y / CELL / k, X / CELL / k], order=1, mode="nearest")
        rho = (np.abs(2 * X / PW - 1) ** 3 + np.abs(2 * Y / PH - 1) ** 3) ** (1 / 3)      # an oval of night, not a box
        drift = gaussian_filter(rng.normal(size=X.shape), 70)
        room = (1 - rho) * 118 + 4 * drift / drift.std() - 20 * rank ** 1.2 + 16 * core; lab, _ = label(room > 0); room = np.where((lab == lab[int(CY / CELL), int(CX / CELL)]), room, -9)
        self.room = room
        # tone = distance between neighbouring strokes, in mm
        sun = .51 + 1.6 * (1 - self.heat) ** 1.9; sun = np.where(r < 7.6, np.minimum(sun, .68), sun)     # the inner rim is kept firm
        night = 1.12 + .16 * np.sin(1.5 * self.psi) + .10 * n + .75 * core + .7 * (1 - smooth(self.room, 0, 16))
        night = night * (1 - dark) + .56 * dark
        d = np.where(self.disk, np.where(self.arm, .8, sun), night); d = np.where((r < 6) & ~self.hole, .68, d)
        self.gap = np.where(self.hole, .5, gaussian_filter(np.clip(d, .52, 2.1), 3))

    def at(self, F, p):
        i = min(max(int(p[1] / CELL + .5), 0), F.shape[0] - 1); j = min(max(int(p[0] / CELL + .5), 0), F.shape[1] - 1)
        return F[i, j]


class Brush:
    """Single strokes laid one beside another. Each is its own short line with its own length and lean, and it
    ends before it would crowd a neighbour: no long line is ever drawn and cut up."""

    def __init__(self, F):
        self.F = F; self.grid = {}; self.n = 0; self.lines = []; self.floor = .49; self.rng = np.random.default_rng(SEED)

    def near(self, x, y, d, own=None):
        i, j, dd = int(x), int(y), d * d; m = 1 if d <= 1 else 2 if d <= 2 else 3
        for a in range(i - m, i + m + 1):
            for b in range(j - m, j + m + 1):
                for u, v, n in self.grid.get((a, b), ()):
                    if n != own and (u - x) ** 2 + (v - y) ** 2 < dd: return True
        return False

    def put(self, c):
        for x, y in c: self.grid.setdefault((int(x), int(y)), []).append((x, y, self.n))
        self.n += 1; self.lines.append(c)

    def trace(self, p, region, size, lean, stop, least):
        F, rng = self.F, self.rng; g = F.at(F.gap, p)
        if self.near(*p, max(g * .97, self.floor)): return None
        want = size(p); t = lean(p); ct, st = math.cos(t), math.sin(t); f = rng.uniform(.1, .9); arms = []
        for sg, L in ((-1, want * f), (1, want * (1 - f))):
            x, y = p; arm = []; last = None; turn = 0
            while len(arm) * STEP < L:
                c, s = F.at(F.c, (x, y)), F.at(F.s, (x, y)); c, s = c * ct - s * st, s * ct + c * st
                if last is None: c, s = c * sg, s * sg
                else:
                    dot = c * last[0] + s * last[1]
                    if dot < 0: c, s, dot = -c, -s, -dot
                    if dot < .8: break                                              # a collision of currents
                    c, s = .4 * c + .6 * last[0], .4 * s + .6 * last[1]; h = math.hypot(c, s); c, s = c / h, s / h
                    turn += math.acos(min(1, c * last[0] + s * last[1]))
                    if turn > .7: break                                             # a tight bend is several strokes, never a hairpin
                last = (c, s); x, y = x + STEP * c, y + STEP * s
                if not (0 < x < PW and 0 < y < PH): return None                     # nothing is cut by the paper's edge
                if not F.at(region, (x, y)) or self.near(x, y, max(F.at(F.gap, (x, y)) * stop, self.floor)): break
                arm.append((x, y))
            arms.append(arm)
        c = np.array(arms[0][::-1] + [tuple(p)] + arms[1])
        return c if (len(c) - 1) * STEP >= least else None

    def fill(self, region, seeds, size, lean, stop=.8, least=3.0):
        F = self.F; queue = deque()
        for p in seeds:
            queue.append(p)
            while queue:
                p = queue.popleft()
                if not (.3 < p[0] < PW - .3 and .3 < p[1] < PH - .3) or not F.at(region, p): continue
                if F.at(F.room, p) < self.rng.normal(0, 2.0): continue
                c = self.trace(p, region, size, lean, stop, least)
                if c is None: continue
                self.put(c); self.beside(c, queue)

    def beside(self, c, queue):
        t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
        for i in range(int(self.rng.integers(0, 5)), len(c), 6):
            d = self.F.at(self.F.gap, c[i]) * self.rng.uniform(1, 1.12)
            for sg in (1, -1): queue.append((c[i, 0] - sg * d * t[i, 1], c[i, 1] + sg * d * t[i, 0]))


def scatter(region, n, rng):
    idx = np.argwhere(region); return [tuple(q[::-1] * CELL) for q in idx[rng.permutation(len(idx))[:n]]]


def settle(lines, inside, want, fixed, rounds=60):
    """Even out the spacing: every stroke bends gently toward the middle between its left and right neighbours."""
    from scipy.spatial import cKDTree
    lines = [c.copy() for c in lines]; bend = [np.column_stack([u ** 0, u, u ** 2]) for u in (np.linspace(-1, 1, len(c)) for c in lines)]
    fit = [B @ np.linalg.pinv(B) for B in bend]                     # a shift is a plain bow along the stroke, so nothing can wrinkle
    for _ in range(rounds):
        P = np.vstack(lines); I = np.repeat(np.arange(len(lines)), [len(c) for c in lines]); tree = cKDTree(P); new = []
        for k, c in enumerate(lines):
            if k < fixed: new.append(c); continue
            t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]; m = np.column_stack([-t[:, 1], t[:, 0]]); o = np.zeros(len(c))
            for i, near in enumerate(tree.query_ball_point(c, 1.1)):
                near = np.array(near); near = near[I[near] != k]; q = P[near] - c[i]; a, b = q @ m[i], q @ t[i]; w = np.abs(b) < .2
                up, dn = a[w & (a > 0)], -a[w & (a <= 0)]; up = min(up.min(), 1.0) if len(up) else 1.0 if inside(c[i] + m[i]) else want
                dn = min(dn.min(), 1.0) if len(dn) else 1.0 if inside(c[i] - m[i]) else want
                o[i] = np.clip((up - dn) / 2, -.2, .2)
            q = c + .3 * (fit[k] @ o)[:, None] * m; new.append(q if all(inside(p) for p in q) else c)
        lines = new
    return lines


def course(c, lengths, breath, rng):
    """A true curve laid as single strokes with a breath between them."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; out = []; a = 0
    while s[-1] - a > 1.5:
        b = a + rng.uniform(*lengths)
        if s[-1] - b < lengths[0] * .6: b = s[-1]
        u = np.linspace(a, b, max(int((b - a) / STEP), 4)); out.append(np.column_stack([np.interp(u, s, c[:, i]) for i in (0, 1)])); a = b + breath
    return out


def piece():
    F = Fields(); rng = np.random.default_rng(SEED); out = dict(sun=[], night=[], dark=[]); a = np.radians(ROLL)

    # the hole: arcs side by side, then settled to one even spacing
    eye = Brush(F); eye.floor = .46; hole = F.hole & (F.depth > .12)
    long_ = lambda p: eye.rng.uniform(9, 17); none = lambda p: 0.0
    e = np.radians(np.linspace(-80, 260, 1600)); c = np.column_stack([CX + (BC * S - .3) * np.cos(e), CY + (BC * S - .3) * np.sin(e)])
    for i, j in [max(runs([bool(F.at(hole, q)) for q in c]), key=lambda t: t[1] - t[0])]:
        for q in course(c[i:j], (8, 15), .55, rng): eye.put(q)
    rimmed = len(eye.lines); queue = deque()
    for q in eye.lines[:]: eye.beside(q, queue)
    for k in range(5):                                              # lay, even out, and lay again wherever a stroke now fits
        eye.fill(hole, list(queue) + scatter(hole, 20000, rng), long_, none, .93, 2.6 if k < 4 else 1.6)
        lines = settle(eye.lines, lambda p: F.at(hole, p), .5, rimmed, 45)
        eye.grid = {}; eye.lines = []; queue = deque()
        for q in lines: eye.put(q)
    out["dark"] = eye.lines

    f = Brush(F); L = Lens(INCL, True)
    def seen(order, r):                                             # the true image of the circle r, in mm on the page
        q = np.linspace(0, 2 * np.pi, 1801); b = L.b(order, q, np.full_like(q, float(r))); ok = np.isfinite(b); q, b = q[ok], gaussian_filter1d(b[ok], 14, mode="wrap")
        u, v = b * np.sin(q), -b * np.cos(q); return np.column_stack([CX + S * (u * np.cos(a) - v * np.sin(a)), CY + S * (u * np.sin(a) + v * np.cos(a))])
    # the disk's inner rim, r = 6.2 M: the near gas passes in front of everything behind it
    for c in course(seen(0, 6.2), (5, 11), .7, rng): f.put(c)
    first = len(f.lines)
    # the ghost image, light that went once round the back: rings r = 8 and 100 M, and between them r = 24 M where the
    # band opens wide enough for a third stroke. All go down behind the near gas and end on it.
    ring = [seen(1, r) for r in (8, 100, 24)]
    for k, c in enumerate(ring):
        free = [F.at(F.r, q) < 6.25 and (k < 2 or min(np.hypot(*(g - q).T).min() for g in ring[:2]) > .5) for q in c]
        c = np.roll(c, -free.index(False), axis=0); free = np.roll(free, -free.index(False))
        for i, j in runs(free):
            if j - i > 25: out["sun"] += course(c[i:j], (4.5, 11), 1.0, rng)

    # gas and night: one flow, one brush
    def size(p):
        k = 1 / (1 + math.exp(-1.6 * F.at(F.swell, p)))
        lo, hi = 4 + 6 * k, 8 + 6 * k
        if F.at(F.disk, p) and not F.at(F.arm, p): h = F.at(F.heat, p); lo, hi = 8 - 4.5 * h + 1.5 * k, 14 - 7.5 * h + 2 * k
        return min(f.rng.uniform(lo, hi), 14)
    def lean(p):
        l = F.at(F.lean, p); return math.radians(np.clip((3 + 3 * abs(math.tanh(l))) * (1 if l > 0 else -1) + f.rng.normal(0, 2.5), -8, 8))
    open_ = F.r >= 6.3; queue = deque()
    for c in f.lines[:first]: f.beside(c, queue)
    f.fill(open_, list(queue) + scatter(open_, 60000, rng), size, lean, .8, 3.0)
    f.fill(open_ & (F.disk | (F.dark > .3)), scatter(open_, 60000, rng), size, lean, .78, 2.5)      # the last small gaps
    mid = np.array([c[len(c) // 2] for c in f.lines]); company = [(np.hypot(*(mid - m).T) < 7).sum() - 1 for m in mid]
    for i, c in enumerate(f.lines):
        if company[i] < 5: continue                                 # no stroke stands alone at the ragged edge
        m = c[len(c) // 2]; h = F.at(F.heat, m)
        gold = i < first or F.at(F.disk, m) and (F.at(F.arm, m) or h > .2 or F.at(F.r, m) < 15)
        out["sun" if gold else "night"].append(c)
    print({k: len(v) for k, v in out.items()})
    lay = [(l, k, [q / S for q in out[key]]) for key, l, k in (("sun", "light", ORANGE), ("night", "night", NIGHT), ("dark", "dark", DARK))]
    return {"layers": lay, "bounds": (0, 0, PW / S, PH / S)}
