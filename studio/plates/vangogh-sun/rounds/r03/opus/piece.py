"""THE BLACK SUN, round 3. Every mark is one open pen line, drawn once.

One flow covers the sheet: gas along its apparent orbit (constant r in the bent-light image, 60 degrees from face-on),
a stream of infalling gas, the night parting round the sun, and the hole winding inward to a slit. Evenly spaced
flow lines are laid side by side, then each is lifted into single strokes. Tone is only their spacing and length.
Units inside are mm on a 267 x 180 sheet, y up."""
from collections import deque
import math
import numpy as np
from scipy.ndimage import map_coordinates, distance_transform_edt, gaussian_filter
from lens import *
from forms import *

INCL, ROLL, S = 60, -17.0, 3.75            # degrees, degrees, mm per M
PW, PH = 267.0, 180.0
CX, CY = PW * 0.565, PH * 0.485            # the hole's middle
EYE = (CX + 1.5, CY - 3.5)                 # where its strokes close, a slit as tilted as the disk
CELL = 0.2                                 # mm, raster for the fields
STEP = 0.25                                # mm along a flow line
SEED = 11
ORANGE, NIGHT, DARK = "#e98300", "#1b3f9c", "#111111"
SHEAR_T = 300.0                            # how long the clumps have been sheared, in M
WALL = 60.0                                # distance of the night's currents behind the hole, in M
PHI_TIP, PHI_IN = np.radians(118), np.radians(262)   # disk azimuth where the infalling stream starts and has merged
TOP = 3.4                                  # the wave over the sun, centred on the upper paper edge
# eddies of the night: page x, y (mm, y up), size (M), strength; all turn against the disk, like meshed gears
EDDIES = [(29, 92, 7.5, 9.0), (234, 27, 5.5, 6.4), (84, 20, 4.2, 5.0), (226, 152, 6.0, 6.4), (24, 160, 3.6, 3.4), (136, 179, 8.0, TOP)]
# two broad dark currents: (middle and half length as page angle about the eye, stream level, half width in level, reach in mm from the sun)
CURRENTS = [(np.radians(48), np.radians(66), 4.3, 2.8, 31), (np.radians(236), np.radians(54), 4.1, 2.0, 46)]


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
        # one continuous flow for gas and night: blend directions across the disk's outer edge, never across its inner one
        ang = np.where(self.disk, gas, sky); solid = (r >= 6).astype(float); wt = gaussian_filter(solid, 14) + 1e-9
        c2, s2 = (gaussian_filter(f(2 * ang) * solid, 14) / wt for f in (np.cos, np.sin))
        ang = np.where(r < 6, circ, np.arctan2(s2, c2) / 2)
        # the hole: strokes run beside its rim and wind inward to a closed slit
        dep = distance_transform_edt(self.hole) * CELL; self.depth = dep; g = gaussian_filter(np.hypot((X - EYE[0]) * np.cos(a) + (Y - EYE[1]) * np.sin(a), 1.45 * ((Y - EYE[1]) * np.cos(a) - (X - EYE[0]) * np.sin(a))), 3)
        n = gaussian_filter(rng.normal(size=X.shape), 22); n = n / n.std(); self.n = n
        rim, whirl = along(dep, 5), along(g) - np.radians(7 + 3 * n)
        ang = np.where(self.hole, blend(rim, whirl, smooth(dep, .8, 6)), ang)
        self.ang = ang; self.c, self.s = np.cos(ang), np.sin(ang)
        self.inset = np.minimum(np.minimum(X, PW - X), np.minimum(Y, PH - Y)) - (1.6 + .7 * n)      # the painted edge wanders
        dx, dy = np.minimum(X, PW - X), np.minimum(Y, PH - Y); self.cross = np.where(dx < dy, np.abs(self.c), np.abs(self.s))
        # tone = distance between neighbouring strokes, in mm
        sun = .54 + .85 * (1 - self.heat) ** 1.2; sun = np.where(r < 8, np.minimum(sun, .72), sun)     # the inner rim is kept firm
        night = 1.12 + .30 * np.sin(1.5 * self.psi) + .10 * n
        for x0, y0, R, s in EDDIES: night = night + .35 * np.exp(-((X - x0) ** 2 + (Y - y0) ** 2) / (1.1 * R * S / 2) ** 2)
        night = np.where(gaussian_filter(self.dark.astype(float), 6) > .5, .74, night)
        d = np.where(self.disk, np.where(self.arm, .82, sun), night)
        self.gap = np.where(self.hole, .505, gaussian_filter(np.clip(d, .54, 1.7), 4))

    def at(self, F, p):
        i = min(max(int(p[1] / CELL + .5), 0), F.shape[0] - 1); j = min(max(int(p[0] / CELL + .5), 0), F.shape[1] - 1)
        return F[i, j]


class Flow:
    """Evenly spaced flow lines: each starts beside an earlier one and stops when it would crowd a neighbour."""

    def __init__(self, F):
        self.F = F; self.grid = {}; self.n = 0; self.lines = []; self.rng = np.random.default_rng(SEED)

    def near(self, x, y, d, own=None, k=0):
        """True if an earlier line (or a distant part of this one) is closer than d."""
        i, j, dd = int(x), int(y), d * d; m = 1 if d <= 1 else 2
        for a in range(i - m, i + m + 1):
            for b in range(j - m, j + m + 1):
                for u, v, n, q in self.grid.get((a, b), ()):
                    if (u - x) ** 2 + (v - y) ** 2 < dd and (n != own or abs(q - k) * STEP > 1.9 * d): return True
        return False

    def add(self, x, y, n, k): self.grid.setdefault((int(x), int(y)), []).append((x, y, n, k))

    def trace(self, p, region, Lmax, stop, least):
        F = self.F; own = self.n
        if self.near(*p, F.at(F.gap, p) * .97): return None
        arms = []; self.add(p[0], p[1], own, 0); undo = [(int(p[0]), int(p[1]))]
        for sg in (-1, 1):
            x, y = p; arm = []; last = None; L = Lmax * self.rng.uniform(.35, .65)
            while len(arm) * STEP < L:
                c, s = F.at(F.c, (x, y)), F.at(F.s, (x, y))
                if last is None: c, s = c * sg, s * sg
                elif c * last[0] + s * last[1] < 0: c, s = -c, -s
                if last is not None:
                    if c * last[0] + s * last[1] < .8: break                       # a collision of currents
                    c, s = .4 * c + .6 * last[0], .4 * s + .6 * last[1]; h = math.hypot(c, s); c, s = c / h, s / h
                last = (c, s); x, y = x + STEP * c, y + STEP * s; k = sg * (len(arm) + 1)
                if not (.3 < x < PW - .3 and .3 < y < PH - .3) or not F.at(region, (x, y)): break
                if self.near(x, y, F.at(F.gap, (x, y)) * stop, own, k): break
                arm.append((x, y)); self.add(x, y, own, k); undo.append((int(x), int(y)))
            arms.append(arm)
        c = np.array(arms[0][::-1] + [tuple(p)] + arms[1])
        if (len(c) - 1) * STEP < least:
            for q in undo: self.grid[q] = [e for e in self.grid[q] if e[2] != own]
            self.n += 1; return None
        self.n += 1; return c

    def fill(self, region, seeds, Lmax, stop, least=3.2):
        """Grow from the first seeds, line beside line; the later seeds only fill what is still open."""
        F = self.F; queue = deque()
        for p in seeds:
            queue.append(p)
            while queue:
                p = queue.popleft()
                if not (.3 < p[0] < PW - .3 and .3 < p[1] < PH - .3) or not F.at(region, p): continue
                c = self.trace(p, region, Lmax, stop, least)
                if c is None: continue
                self.lines.append(c); t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
                for i in range(int(self.rng.integers(0, 6)), len(c), 7):
                    d = F.at(F.gap, c[i]) * 1.0
                    for sg in (1, -1): queue.append((c[i, 0] - sg * d * t[i, 1], c[i, 1] + sg * d * t[i, 0]))


def scatter(region, n, rng):
    idx = np.argwhere(region); return [tuple(q[::-1] * CELL) for q in idx[rng.permutation(len(idx))[:n]]]


def lift(c, lengths, gap, rng, bend=95):
    """Lift the pen along a flow line: single strokes with small breaths between them."""
    L = (len(c) - 1) * STEP; cut = [0.0]
    if L > 1.6 * lengths[1]: cut.append(rng.uniform(.3, 1) * lengths[1])        # breaths of neighbours never line up
    while L - cut[-1] > lengths[1] * 1.25: cut.append(cut[-1] + rng.uniform(*lengths))
    rest = L - cut[-1]
    if rest > lengths[1]: cut.append(cut[-1] + rest * rng.uniform(.4, .6))
    cut.append(L); out = []
    for a, b in zip(cut[:-1], cut[1:]):
        i, j = int(round((a + (gap * rng.uniform(.6, 1.4) if a else 0)) / STEP)), int(round(b / STEP)) + 1
        q = c[i:j]
        if len(q) < 3: continue
        t = np.abs(np.diff(np.unwrap(np.arctan2(*np.diff(q, axis=0).T[::-1])))).cumsum()       # a tight bend is two strokes, never a hairpin
        k = int(np.searchsorted(t, t[-1] / 2)) + 1; parts = [q[:k], q[k + 3:]] if t[-1] > np.radians(bend) else [q]
        out += [h for h in parts if len(h) * STEP > 1.9]
    return out


def hand(c, room, rng):
    """A hand's error: a slight turn and bow, never more than the room beside the stroke."""
    if len(c) < 8: return c
    c = c.copy()
    for _ in range(3): c[1:-1] = (c[:-2] + 2 * c[1:-1] + c[2:]) / 4
    t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]; u = np.linspace(-1, 1, len(c)); e = max(room, 0)
    o = np.clip(rng.normal(0, .5), -1, 1) * e * u + np.clip(rng.normal(0, .5), -1, 1) * e * (1 - u * u)
    return c + o[:, None] * np.column_stack([-t[:, 1], t[:, 0]])


def piece():
    F = Fields(); rng = np.random.default_rng(SEED); out = dict(sun=[], night=[], dark=[])

    # the hole, laid first so that nothing interrupts it
    eye = Flow(F); hole = F.hole & (F.depth > .15)
    eye.fill(hole, [(CX, CY + 18.8)] + scatter(hole, 12000, rng), 110, .93, 2.0)
    u = np.linspace(-1, 1, 9); out["dark"].append(np.column_stack([EYE[0] - .1 + .75 * u, EYE[1] + .38 - .3 * u - .1 * u * u]))      # the slit itself
    for c in eye.lines: out["dark"] += [hand(q, .02, rng) for q in lift(c, (9, 17), .55, rng, 150)]

    # the disk's ghost image: broken courses of light round the hole, slipping behind the near gas
    for k, R in enumerate((5.56, 5.72, 5.88)):
        a = np.radians(np.linspace(-95, 265, int(2 * np.pi * R * S / STEP))); c = np.column_stack([CX + R * S * np.cos(a), CY + R * S * np.sin(a)])
        for i, j in runs([F.at(F.r, q) < 5.55 - .1 * k for q in c]):
            if (j - i) * STEP > 4: out["sun"] += lift(c[i:j], (8, 14), .9, rng)

    # gas and night, one flow
    f = Flow(F); open_ = F.r >= 6.16
    f.fill(open_, [(CX - 28, CY + 6)] + scatter(open_, 14000, rng), 70, .74)
    lines = [c[i:j] for c in f.lines for i, j in [max(runs([F.at(F.inset, q) > w * F.at(F.cross, q) for q in c]), key=lambda t: t[1] - t[0], default=(0, 0))
             for w in [3.2 * rng.random() ** 1.5]] if (j - i) * STEP > 3]      # near the paper's edge each line stops where the hand stops
    for c in lines:
        sun = F.at(F.disk, c[len(c) // 2])
        for q in lift(c, (8, 15) if sun else (7, 14), .9, rng):
            m = q[len(q) // 2]; h = F.at(F.heat, m); arm = F.at(F.arm, m)
            gold = F.at(F.disk, m) and (arm or h > .23 or F.at(F.r, m) < 14.5)
            out["sun" if gold else "night"].append(hand(q, min(.42 * (F.at(F.gap, m) - .52), .28), rng))
    lay = [(l, k, [q / S for q in out[key]]) for key, l, k in (("sun", "light", ORANGE), ("night", "night", NIGHT), ("dark", "dark", DARK))]
    return {"layers": lay, "bounds": (0, 0, PW / S, PH / S)}
