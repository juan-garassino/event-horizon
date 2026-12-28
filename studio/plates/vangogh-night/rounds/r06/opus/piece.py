"""NIGHT WITH A HOLE IN IT, round 6: one calm sky, one direction field over the whole sheet, every mark one pen trace.

The strokes follow the lines of equal ``psi`` of an unbent painted sky, seen through the hole:

* The sky. ``Field.calm``: level currents, tilted 9 degrees, with one long wave. Bands of colour lie across them (``colours``).
* The lens. Page point -> viewing angle -> total turn of the ray (exact Schwarzschild, observer at r = 25 M, physics.py of
  lensed-sky) -> point of the unbent sky (u along the currents, v across). Pushing apart, squeezing along the Einstein ring,
  the small mirrored sky inside it and the two stars drawn out into opposite arcs all come from this one map.
* Behind the viewer. Sky that the sheet does not show elsewhere is painted as a whirl round the point opposite the hole. Its image
  is the ring of gold light round the shadow. This is a choice; the lens only says where it lands.
* The hole. No light, so no lens: dark strokes, circles at the rim that turn into ovals off the centre. Spacing .47 mm at the rim to
  .51 mm in the middle.
* The stars. Only directions and colours are blended round each star; the current runs on unbent a row beyond.
* The hand. ``Brush`` lays strokes side by side outward from the shadow, staggers the lifts and lifts early where a tip would run
  into a crossing line. ``Palette`` gives small clusters of neighbours the pen most lacking against six smooth shares.
"""
import sys
import math
import heapq
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from lens import *
from field import *
from pathlib import Path                            # after the kit: field has a Path of its own
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "lensed-sky" / "data"))
import physics as lp

SEED = 1890
PENS = ("ochre", "orange", "light blue", "blue-green", "deep blue", "dark")
INKS = ("#e3a008", "#e0620d", "#4796d6", "#14857c", "#1d3f9e", "#15151c")
X0, Y0, X1, Y1 = 15.0, 15.0, 282.0, 195.0          # page mm, y up
HOLE = np.array([180.0, 95.0]); RS = 22.0          # golden section of the width; shadow radius in mm
RO = 25.0; SKY = lp.Sky(RO); K = RS / (2 * np.tan(SKY.shadow / 2))      # observer at r = 25 M; mm per stereographic unit
RING = K * 2 * np.tan(SKY.ring / 2)                # Einstein ring on the page, mm
TILT = np.radians(9.0); CT, ST = np.cos(TILT), np.sin(TILT)             # the currents climb gently to the right
CELL, STEP = 0.2, 0.25
WAVE, AMP = 146.0, 6.0                             # the one long wave of the currents

# stars: page x, y (from the top left, where the star is SEEN), radius of the glow; three sizes
STARS_SEEN = [(47, 44, 7.6), (256, 164, 4.8), (238, 33, 4.8), (60, 160, 4.8), (129, 31, 3.2), (84, 92, 3.2), (103, 180, 3.2)]
STARS_NEAR = [(5.0, -16.5, 4.6), (-10.0, 30.0, 5.0)]                    # near the line of sight, in sky mm: seen twice, as arcs


def ramp(x, a, b):
    t = np.clip((x - a) / (b - a), 0, 1); return t * t * (3 - 2 * t)


class Field:
    """Everything the strokes need to know, on one grid over the sheet: direction, spacing, length, colour recipe."""

    def __init__(self, rng):
        self.X, self.Y = X, Y = grid((X0 - 3, Y0 - 3, X1 + 3, Y1 + 3), int((X1 - X0 + 6) / CELL) + 1)
        dx, dy = X - HOLE[0], Y - HOLE[1]; self.r = r = np.hypot(dx, dy) + 1e-9
        rr = np.r_[np.linspace(RS + .02, RS + 6, 6000), np.linspace(RS + 6.01, 320, 8000)]
        self.table = rr, np.pi - SKY.sweep(2 * np.arctan(rr / K / 2))     # angle of the sky point from the point straight behind the hole (< 0: other side)
        self.B = B = np.interp(r, *self.table); q = 2 * np.tan(np.clip(B, -3.05, 3.05) / 2) * K / r
        self.u, self.v = u, v = q * (dx * CT + dy * ST), q * (-dx * ST + dy * CT)
        a = np.linspace(0, 2 * np.pi, 721); c, s = np.cos(a), np.sin(a)     # how far the sheet shows the sky in each direction; beyond that the whirl begins
        with np.errstate(divide="ignore"): far = np.min([np.where(c > 0, (X1 - HOLE[0]) / c, (X0 - HOLE[0]) / c), np.where(s > 0, (Y1 - HOLE[1]) / s, (Y0 - HOLE[1]) / s)], 0)
        far = np.interp(far, *self.table); far = np.array([far[np.abs(np.angle(np.exp(1j * (a - x)))) < .35].max() for x in a])
        self.reach = a, gaussian_filter1d(far, 14, mode="wrap") + np.radians(3)
        noise = lambda s: (lambda n: n / n.std())(gaussian_filter(rng.normal(size=X.shape), s / CELL, mode="reflect"))
        self.swell, self.lean, self.taste = noise(9), noise(7), [noise(13) for _ in PENS]
        self.stars = self.place(); f = self.calm(u, v); self.psi = f; self.shadow = r < RS; self.start = np.interp(np.mod(np.arctan2(v, u) + TILT, 2 * np.pi), *self.reach); w = ramp(-B, self.start, np.radians(128))
        h = self.dark(dx, dy)
        gy, gx = np.gradient(np.where(r > RS + .1, f, np.nan), CELL); ins = r < RS + .1; n = np.hypot(gx, gy) + 1e-12; bad = ~np.isfinite(n)
        gx, gy = np.where(bad, dx / r, gx / n), np.where(bad, dy / r, gy / n)
        z = (1 - w) * (gx + 1j * gy) ** 2 + w * ((dx + 1j * dy) / r) ** 2      # the whirl
        z = np.where(ins, h, np.where(bad, ((dx + 1j * dy) / r) ** 2, z))
        for a, b, s in self.stars[:len(STARS_SEEN)]:                      # the stars: strokes turn round the light, and the current goes on unbent one row beyond
            d = np.where(r > RING - 1, np.hypot(u - a, v - b), 1e3); ey, ex = np.gradient(d, CELL); e = (ex + 1j * ey) ** 2; e /= np.abs(e) + 1e-12; w = 1 - ramp(d / s, .85, 1.3); z = np.where(ins | bad, z, (1 - w) * z + w * e)
        a = np.angle(z) / 2; gx, gy = np.cos(a), np.sin(a)
        self.c, self.s = -gy, gx
        c2, s2 = [gaussian_filter(a, 2) for a in (self.c ** 2 - self.s ** 2, 2 * self.c * self.s)]
        self.turn = np.sqrt(sum(g ** 2 for a in (c2, s2) for g in np.gradient(a, CELL))) / 2       # how fast directions change, rad per mm
        self.colours(); self.spacing()

    def at(self, F, p): return F[min(max(int((p[1] - Y0 + 3) / CELL + .5), 0), F.shape[0] - 1), min(max(int((p[0] - X0 + 3) / CELL + .5), 0), F.shape[1] - 1)]

    # ---- the unbent sky ----
    def calm(self, u, v): return v - AMP * (.4 + .6 * ramp(-u, 15, 80)) * (1 - .85 * ramp(-u, 95, 175)) * np.sin(2 * np.pi * u / WAVE + 1.0 + v / 80)

    def place(self):
        out = []
        for x, y, s in STARS_SEEN:
            i, j = int((210 - y - Y0 + 3) / CELL + .5), int((x - X0 + 3) / CELL + .5); out.append((float(self.u[i, j]), float(self.v[i, j]), s))
        return out + STARS_NEAR

    # ---- the hole ----
    def dark(self, dx, dy):
        """Direction (squared, as a complex number) of the strokes in the shadow: circles along the rim, ovals round a slit off the centre further in."""
        z = dx + 1j * dy; m = RS * (-.19 - .14j); a = .15 * RS * np.exp(1j * np.radians(28)); e = (z - m - a) * (z - m + a); e /= np.abs(e) + 1e-9; self.core = np.minimum(np.abs(z - m - a), np.abs(z - m + a))
        w = ramp(np.abs(z) / RS, .45, .98); e = (1 - w) * e + w * (z / (np.abs(z) + 1e-9)) ** 2; return e

    # ---- colour: shares of the six pens, painted on the unbent sky ----
    def colours(self):
        GOLD, BANK, BLUE, PALE, GREEN, NIGHT = np.array([(.61, .25, .07, .02, .05, .00), (.28, .52, .07, .03, .09, .01), (.06, .05, .18, .07, .58, .06),
                                                         (.06, .05, .54, .10, .24, .01), (.05, .05, .18, .55, .15, .02), (.05, .06, .04, .02, .15, .68)])
        BACK = np.array((.52, .38, .04, .01, .04, .01))
        knots = [(-200, NIGHT), (-100, NIGHT), (-84, BLUE), (-74, PALE), (-68, BLUE), (-58, GREEN), (-42, GREEN), (-32, BLUE), (-24, NIGHT), (-10, NIGHT), (-4, BANK), (4, GOLD), (12, GOLD), (18, BANK), (24, NIGHT), (36, NIGHT),
                 (44, BLUE), (56, BLUE), (64, PALE), (73, PALE), (82, GREEN), (96, BLUE), (114, NIGHT), (200, NIGHT)]
        f = self.calm(self.u, self.v); xs = [a for a, _ in knots]; mix = np.stack([np.interp(f, xs, [m[k] for _, m in knots]) for k in range(6)])
        back = ramp(np.abs(self.B), self.start - .02, self.start + .24); mix = mix * (1 - back) + BACK[:, None, None] * back
        self.glow = np.zeros(f.shape)
        for a, b, s in self.stars:
            d = np.hypot(self.u - a, self.v - b) / s; g = ramp(1.0 - d, 0, .35); halo = .8 * ramp(1.75 - d, 0, .45) * (1 - g); self.glow = np.maximum(self.glow, g)
            near = np.hypot(a, b) < 35                                    # the two stars that bend into arcs lie gold in the dark
            for w, m in ((halo, (.03, .03, .05, .02, .15, .72) if near else (.12, .06, .56, .08, .17, .01)), (g, (.74, .24, .02, 0, 0, 0) if near else (.66, .27, .05, 0, .02, 0))): mix = mix * (1 - w) + np.array(m)[:, None, None] * w
        mix = mix * np.exp(np.stack([.18 * t for t in self.taste])); mix = np.where(self.shadow, np.array((0, 0, 0, 0, .06, .94))[:, None, None], mix)
        self.mix = mix / mix.sum(0)

    # ---- spacing and length ----
    def spacing(self):
        m, r = self.mix, self.r; warm = m[0] + m[1]; dark = m[5]; near = np.exp(-(np.maximum(np.abs(r - RING) - 5, 0) / 20) ** 2)
        far = 1.50 - .48 * ramp(warm, .3, .8) - .50 * ramp(dark, .15, .55); tight = .92 - .18 * ramp(dark, .15, .5) - .13 * ramp(warm, .4, .8)
        gap = far * (1 - near) + tight * near; inner = ramp(RING - r, 0, 8); gap = gap * (1 - inner) + (.86 - .12 * ramp(dark, .2, .5)) * inner
        lit = ramp(RS + 6.5 - r, 0, 2); gap = gap * (1 - lit) + np.interp(r, [RS, RS + 1, RS + 5], [.52, .53, .76]) * lit
        gap = gap * (1 - self.glow) + np.minimum(gap, np.where(near > .5, .62, .80)) * self.glow
        gap = np.where(self.shadow, .47 + .04 * ramp(RS - r, 0, 14), gap)
        self.gap = gaussian_filter(np.where(self.shadow, gap, gap * (1 + .05 * self.swell)), 2); self.gap = np.where(self.shadow, gap, self.gap)
        self.long = np.where(self.shadow, 15., np.clip(.62 / (self.turn + 1e-6), 4.0, 14.6))
        for a, b, s in self.stars[:len(STARS_SEEN)]: d_ = np.hypot(self.u - a, self.v - b); self.long = np.where((d_ < 1.4 * s) & (r > RING), np.clip(1.25 * d_, 1.6, 5.5), self.long)
        self.long = gaussian_filter(self.long, 2); self.clash = np.where(self.shadow & (self.core < 1.8), 0, np.where(self.shadow & (self.core < 3), .72, .925)); self.lift = np.where(self.shadow, .52, .62); self.kink = np.where(self.shadow & (self.core < 3), .9, .955); self.small, self.heart = np.zeros(r.shape, bool), np.zeros(r.shape, bool); self.calmly = ~self.shadow & (gaussian_filter(self.turn, 5) < .055)
        for a, b, s in self.stars[:len(STARS_SEEN)]: d_ = np.where(r > RING, np.hypot(self.u - a, self.v - b), 99.); self.small |= d_ < 1.5 * s; self.heart |= d_ < 3.4
        self.kink = np.where(self.small, .8, self.kink); self.bend = np.where(self.shadow, 1.5 + 1.2 * ramp(8 - self.core, 0, 4), np.where(self.small, np.where(self.glow > .2, 1.9, .6), np.where(self.calmly, 1.25, 1.6)))


class Brush:
    """Single strokes laid side by side. Each follows the field through its first point and stops before it comes too close to a stroke
    already there; the next ones are then tried beside it and beyond its ends."""

    def __init__(self, F, rng): self.F, self.rng, self.book, self.way, self.ahead, self.lines, self.ends, self.ease = F, rng, {}, {}, {}, [], {}, 0.

    def blocked(self, x, y, c, s, gap, lift):
        """Is there ink inside the oval round (x, y): ``gap`` across the stroke, ``lift`` along it?"""
        m = max(gap, lift); i0, i1, j0, j1 = int(x - m), int(x + m), int(y - m), int(y + m); g, l = 1 / gap ** 2, 1 / lift ** 2; book = self.book
        for i in range(i0, i1 + 1):
            for j in range(j0, j1 + 1):
                for a, b in book.get((i, j), ()):
                    a -= x; b -= y; t = a * c + b * s; n = b * c - a * s
                    if t * t * l + n * n * g < 1: return True
        return False

    def tips(self, c):
        k = min(4, len(c) - 1)
        for e, b in ((c[0], c[k]), (c[-1], c[-1 - k])): d = (e - b) / max(np.hypot(*(e - b)), 1e-9); yield e, d

    def aims(self, e, d, reach=1.6):
        """Does a tip at e, heading d, point into a stroke that runs across?"""
        for t in np.arange(.2, reach, .15):
            x, y = e + t * d
            for i in range(int(x - .35), int(x + .35) + 1):
                for j in range(int(y - .35), int(y + .35) + 1):
                    for a, b, u, v in self.way.get((i, j), ()):
                        if (a - x) ** 2 + (b - y) ** 2 < .12 and abs(u * d[0] + v * d[1]) < self.F.at(self.F.clash, (x, y)) - self.ease: return True
        return False

    def bars(self, c):
        """Does the stroke run across the paper just ahead of a tip that is already there?"""
        t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None] + 1e-12
        for (x, y), d in zip(c, t):
            for i in range(int(x - .35), int(x + .35) + 1):
                for j in range(int(y - .35), int(y + .35) + 1):
                    for a, b, u, v in self.ahead.get((i, j), ()):
                        if (a - x) ** 2 + (b - y) ** 2 < .12 and abs(u * d[0] + v * d[1]) < self.F.at(self.F.clash, (x, y)) - self.ease: return True
        return False

    def put(self, c):
        t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None] + 1e-12
        for (x, y), (u, v) in zip(c.tolist(), t.tolist()): k = (int(x), int(y)); self.book.setdefault(k, []).append((x, y)); self.way.setdefault(k, []).append((x, y, u, v))
        for e, d in self.tips(c):
            self.ends.setdefault((int(e[0] // 4), int(e[1] // 4)), []).append((e[0], e[1]))
            for s in np.arange(.2, 1.7, .15): x, y = e + s * d; self.ahead.setdefault((int(x), int(y)), []).append((x, y, d[0], d[1]))
        self.lines.append(c)

    def lonely(self, e, d):
        """Distance to the nearest lift beside this one, so that lifts of neighbouring strokes do not line up."""
        i, j, best = int(e[0] // 4), int(e[1] // 4), 5.
        for a in (i - 1, i, i + 1):
            for b in (j - 1, j, j + 1):
                for x, y in self.ends.get((a, b), ()):
                    x -= e[0]; y -= e[1]; n = abs(y * d[0] - x * d[1])
                    if n > .3: best = min(best, abs(x * d[0] + y * d[1]) + .8 * n)
        return best

    def walk(self, p, sign, ok, most, slant, tight):
        F, (x, y), out, last, turn, bow = self.F, p, [], None, 0., [0., 0.]; ct, st = math.cos(slant), math.sin(slant)
        while len(out) * STEP < most:
            c, s = F.at(F.c, (x, y)), F.at(F.s, (x, y)); c, s = c * ct - s * st, s * ct + c * st
            if last is None: c, s = sign * c, sign * s
            else:
                dot = c * last[0] + s * last[1]
                if dot < 0: c, s, dot = -c, -s, -dot
                if dot < F.at(F.kink, (x, y)): break
                a = math.acos(min(dot, 1.)); turn += a; bow[int(last[0] * s < last[1] * c)] += a
                if min(bow) > .16: break                                  # one stroke, one bow: no S-bends
                if turn > F.at(F.bend, (x, y)): break
            last = (c, s); x += STEP * c; y += STEP * s
            if not ok((x, y)): break
            g = F.at(F.gap, (x, y)) * tight
            if self.blocked(x, y, c, s, g, min(max(g, F.at(F.lift, (x, y))), .95)): break
            out.append((x, y))
        return out

    def fill(self, start, seeds, order, ok, passes, slant=0.):
        F, U = self.F, self.rng.uniform
        for frac, calm, busy, tight in passes:
            heap, n = [], 0
            def push(p):
                nonlocal n
                if ok(p): heapq.heappush(heap, (order(p), n, p)); n += 1
            for p in (start if tight == 1. and frac > .5 else seeds): push((float(p[0]), float(p[1])))
            for c in self.lines[getattr(self, "mark", 0):]:
                for p in self.beside(c, tight): push(p)
            while heap:
                p = heapq.heappop(heap)[2]; g = F.at(F.gap, p) * tight; c, s = F.at(F.c, p), F.at(F.s, p)
                if self.blocked(*p, c, s, g, min(max(g, F.at(F.lift, p)), .95)): continue
                most = F.at(F.long, p); L = most * U(.8, 1.); a = math.radians(np.clip(self.rng.normal(0, 1), -1.7, 1.7) * slant * min(F.at(F.gap, p) - .55, .8))
                back, on = self.walk(p, -1, ok, L, a, tight), self.walk(p, 1, ok, L, a, tight); q = np.array(back[::-1] + [p] + on); w = int(L / STEP)
                shut = len(back) < w - 1, len(on) < w - 1
                least = calm if F.at(F.calmly, p) else max(.6 * most, 1.2) if F.at(F.small, p) else busy
                if len(q) * STEP < max(frac * L, least): continue
                if len(q) > w + 1:                                        # choose the piece whose lifts lie farthest from the lifts beside them
                    best, pick = -1e9, None
                    for _ in range(26):
                        w = min(int(most * U(.72, 1.) / STEP), len(q)); i = int(U(0, len(q) - w + 1)); g_ = q[i:i + w]
                        if len(g_) < 6: continue
                        z = min(self.lonely(g_[0], (g_[0] - g_[2]) / .5), 3.2) + min(self.lonely(g_[-1], (g_[-1] - g_[-3]) / .5), 3.2) + .05 * w * STEP + .5 * U() - 1.5 * sum(b and 2 < x < 20 for b, x in zip(shut, (i, len(q) - i - w)))
                        if z > best: best, pick = z, g_
                    if pick is None: continue
                    q = pick
                q = np.column_stack([gaussian_filter1d(q[:, j], 2., mode="nearest") for j in (0, 1)])
                for _ in range(2):                                        # a tip that points into another line is lifted earlier
                    q = q[::-1]; cut = 0
                    while cut < 14 and len(q) > 6 and self.aims(*list(self.tips(q))[1]): q = q[:-1]; cut += 1
                if len(q) * STEP < least - .3 or any(self.aims(e, d) for e, d in self.tips(q)) or self.bars(q): continue
                self.put(q)
                for z in self.beside(q, tight): push(z)

    def beside(self, q, tight):
        F, U = self.F, self.rng.uniform; t = np.gradient(q, axis=0); t /= np.hypot(*t.T)[:, None] + 1e-12; out = []
        for i in range(int(U(0, 5)), len(q), 7):
            d = F.at(F.gap, q[i]) * tight * U(1.0, 1.05)
            for sg in (1, -1): out.append((q[i, 0] - sg * d * t[i, 1], q[i, 1] + sg * d * t[i, 0]))
        for e, d in self.tips(q): l = min(max(F.at(F.gap, e) * tight, F.at(F.lift, e)), .95) + U(.05, .3); out.append((e[0] + l * d[0], e[1] + l * d[1]))
        return out


class Palette:
    """Gives every stroke a pen. ``want`` holds the shares of the six pens at each stroke. Strokes are taken in random order; each starts a
    cluster of 1 to 4 touching neighbours, and the cluster gets the pen most lacking within about a centimetre."""

    def __init__(self, lines, want, rng, reach=6.5):
        mid = np.array([c[len(c) // 2] for c in lines]); n = len(lines); own = np.array([len(c) for c in lines], float)
        P = np.vstack([c[::3] for c in lines]); I = np.concatenate([np.full(len(c[::3]), i) for i, c in enumerate(lines)]); tree = cKDTree(P); touch = [set() for _ in lines]
        for i, c in enumerate(lines):
            for q in (c[len(c) // 4], c[len(c) // 2], c[3 * len(c) // 4]): touch[i] |= set(I[tree.query_ball_point(q, 1.6)]) - {i}
        near = [np.array(a) for a in cKDTree(mid).query_ball_point(mid, 2.2 * reach)]
        pull = [np.exp(-((mid[a] - mid[i]) ** 2).sum(1) / (2 * reach ** 2)) * own[a] * np.minimum(want[a], want[i]).sum(1) ** 2 for i, a in enumerate(near)]
        pen = np.full(n, -1); have = np.zeros((n, 6))
        for i in rng.permutation(n):
            if pen[i] >= 0: continue
            lack = want[i] - have[i] / pull[i].sum(); k = int(np.argmax(np.where(want[i] > .004, lack / (want[i] + .02) ** .3 + rng.normal(0, .04, 6), -9)))
            most = int(rng.choice((1, 2, 2, 3, 3, 4))) if want[i][k] > .15 else int(rng.choice((1, 1, 2))); group = [i]
            while len(group) < most:
                free = [j for g in group for j in touch[g] if pen[j] < 0 and j not in group and want[j][k] > .6 * want[i][k]]
                if not free: break
                group.append(int(rng.choice(free)))
            for g in group: pen[g] = k; have[near[g], k] += pull[g] * own[g] / own[near[g]]
        self.pen = pen


def piece():
    rng = np.random.default_rng(SEED); F = Field(rng); br = Brush(F, rng); U = rng.uniform
    edge = lambda p: min(p[0] - X0, X1 - p[0], p[1] - Y0, Y1 - p[1])
    q = np.abs(np.stack([2 * (F.X - X0) / (X1 - X0) - 1, 2 * (F.Y - Y0) / (Y1 - Y0) - 1])).clip(0, 1); corner = 9 * ramp((q ** 7).sum(0), .8, 1.7)
    rag = .6 + 1.9 * (1 + np.sin(F.psi / 2.9 + 1.7 * np.sin(F.psi / 11))) + 1.8 * (1 + np.sin(F.psi / 8.5 + 2)) + .8 * F.swell + corner       # each current stops at its own distance from the margin
    circle = lambda a, n: HOLE + a * np.column_stack([np.cos(t := np.sort(U(0, 2 * np.pi, n))), np.sin(t)])
    hole = lambda p: (p[0] - HOLE[0]) ** 2 + (p[1] - HOLE[1]) ** 2 < (RS - .1) ** 2
    out = lambda p: edge(p) > max(F.at(rag, p), .25) and (p[0] - HOLE[0]) ** 2 + (p[1] - HOLE[1]) ** 2 > (RS + .5) ** 2 and not F.at(F.heart, p)
    rad = lambda p: math.hypot(p[0] - HOLE[0], p[1] - HOLE[1])
    inner = HOLE + U(-RS, RS, (1800, 2)); br.fill(circle(RS - .15, 1), inner, lambda p: -rad(p), hole, ((.75, 0, 6., 1.), (.4, 0, 3.5, .97), (.15, 0, 2.2, .96)))
    br.mark = len(br.lines); base = F.at(F.psi, HOLE + RING * np.array([0, 1.]))
    def order(p): r = rad(p); return r if r < RING else RING + abs(F.at(F.psi, p) - base)
    br.mark = len(br.lines); lost = np.column_stack([U(X0, X1, 1500), U(Y0, Y1, 1500)])
    i, j = np.nonzero(~F.calmly & ~F.shadow); k = rng.integers(len(i), size=1500); near = np.column_stack([F.X[i[k], j[k]], F.Y[i[k], j[k]]])     # more tries where directions change fast
    for a, b, s in F.stars[:len(STARS_SEEN)]:                             # the heart of each star: a small broken ring round bare paper
        d = np.where(F.r > RING, np.hypot(F.u - a, F.v - b), 99.)
        for q, n in [(q, n) for k, n in ((1.0, 1), (2.6, 4)) for q in level_lines(d, F.X, F.Y, [k])]:
            q = densify(q, .1); k = int(U(0, len(q))); q = np.vstack([q[k:-1], q[:k]]); m = len(q) // n
            for z in range(n): br.put(q[z * m:(z + 1) * m - int(U(6, 9)) - 5 * (n == 1)][::2])
    br.fill(np.vstack([circle(RS + .6, 1), circle(RING, 3)]), np.vstack([lost, near]), order, out, ((.8, 6., 4., 1.), (.5, 5., 2.4, .98), (.3, 4.2, 2.4, .94), (.15, 99., 2.2, .92)), slant=4.)
    br.ease = .3; q = HOLE + U(-RS, RS, (4000, 2)); q = q[[F.at(F.core, x) < 4 for x in q]]; br.fill([], q, lambda p: 0, hole, ((0., 0, 1.3, .93),))
    br.ease = 0.; bare = ~F.shadow & ~F.calmly; i, j = np.nonzero(bare); busy = lambda p: out(p) and not F.at(F.calmly, p)      # last, the largest bits of bare paper where directions change fast
    for _ in range(3):
        p = np.column_stack([F.X[i, j], F.Y[i, j]]); d = cKDTree(np.vstack(br.lines)).query(p)[0] / F.gap[i, j]; k = np.flatnonzero(d > 1.02); k = k[np.argsort(-d[k])][::3]; dist = dict(zip(map(tuple, p[k].tolist()), d[k]))
        br.fill([], p[k], lambda q: -dist.get(tuple(q), 0), busy, ((0., 99., 1.8, .9),))
    want = np.array([F.mix[(slice(None),) + tuple(np.clip((int((c[len(c) // 2][1] - Y0 + 3) / CELL + .5), int((c[len(c) // 2][0] - X0 + 3) / CELL + .5)), 0, None))] for c in br.lines])
    pen = Palette(br.lines, want, rng).pen; strokes = [[c for c, k in zip(br.lines, pen) if k == i] for i in range(6)]
    print({n: len(s) for n, s in zip(PENS, strokes)}, "ring mm", round(RING, 1), "K", round(K, 1))
    return {"layers": [(n, c, s) for n, c, s in zip(PENS, INKS, strokes)], "bounds": (X0, Y0, X1, Y1), "pens": 6, "strokes": 4500}
