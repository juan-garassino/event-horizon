"""NIGHT WITH A HOLE IN IT, round 3. A night sky seen past a Schwarzschild hole, drawn like a reed-pen drawing.

Every brush mark is ONE open pen line, drawn once. Tone comes only from how close, how long and how curved the lines are.
The night is painted once, on the true, unbent sky: a stream function F (one river of light, eddies, stars) and a
colour rule. Page point -> viewing angle -> exact total sweep (elliptic integrals, lensed-sky/data/physics.py) -> sky
point -> F. A line follows the lensed image of a dab of paint lying along the sky's current."""
import sys
from pathlib import Path
import numpy as np
from lens import *
from forms import *
from scipy.ndimage import gaussian_filter1d
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "lensed-sky" / "data"))
import physics as lp

GOLD, NAVY, DARK = "#e88a00", "#1d3f9e", "#15151c"
X0, Y0, X1, Y1 = 15.0, 15.0, 282.0, 195.0          # page mm, y up
HOLE = np.array([180.0, 92.0]); RS = 25.0          # golden section of the width; shadow radius in mm
SKY = lp.Sky(30.0); K = RS / (2 * np.tan(SKY.shadow / 2))      # observer at r = 30 M; mm per stereographic unit
EYE = np.array([-4., 5.])                          # the eye of the hole's whirl, off centre, mm
RING = K * 2 * np.tan(SKY.ring / 2)                # Einstein ring on the page, mm

# ---- the unbent sky, in page mm (where each thing would be seen without the hole) ----
def river(x): return 118 + (27 * np.sin((x - 172) / 47.0) + 0.10 * (x - 172)) * np.exp(-((x - 172) / 260) ** 4)
def river_w(x): return 11 + 4 * np.exp(-((x - 185) / 40) ** 2)
# x, y, radius, strength (mm of F)
EDDIES = [(62, 158, 25, 46), (112, 47, 24, -44), (232, 108, 19, -34), (226, 186, 20, 30), (76, 119, 13, 11)]
LENSED = (193.9, 82.3, 12.0, -36)                  # the star 17 mm from the point straight behind the hole
STARS = [(62, 158, 13, 10), (112, 47, 9, -8), (232, 108, 8.5, -8), (128, 147, 7.5, 18), LENSED]

def sky_point(x, y):
    """Page mm -> unbent page mm of the sky point seen there (nan inside the shadow)."""
    dx, dy = x - HOLE[0], y - HOLE[1]; r = np.hypot(dx, dy) + 1e-9
    B = np.pi - SKY.sweep(2 * np.arctan(r / K / 2))            # signed: < 0 means light came round the far side
    B = np.where(r > RS, B, np.nan); q = np.clip(2 * np.tan(np.clip(B, -3.0, 3.0) / 2) * K, -900, 900)
    return HOLE[0] + q * dx / r, HOLE[1] + q * dy / r

def F(x, y):
    f = y - river(x); f = 45 * np.tanh(f / 45) + 0.25 * f
    for a, b, s, g in EDDIES + STARS: f = f + g * np.exp(-((x - a) ** 2 + (y - b) ** 2) / (2 * (0.62 * s) ** 2))
    q = np.hypot(x - HOLE[0], y - HOLE[1]); near = np.exp(-(q / 190) ** 4)         # beyond the sheet the sky is calm
    swell = 1 - np.exp(-(q / 60) ** 4)
    return f + near * swell * (1.8 * np.sin(x / 13.0 + y / 21.0) + 1.2 * np.sin(y / 11.0 - x / 27.0)) + 1.2 * (1 - near) * np.maximum(q - 100, 0) ** 2 / (np.maximum(q - 100, 0) + 30)

# ---- fields on a page grid ----
H = 0.25
gx, gy = np.arange(X0 - 2, X1 + 2, H), np.arange(Y0 - 2, Y1 + 2, H)
class Fields:
    def __init__(self):
        GX, GY = np.meshgrid(gx, gy); e = 0.02
        dx, dy = GX - HOLE[0], GY - HOLE[1]; r = np.hypot(dx, dy) + 1e-9; sx, sy = sky_point(GX, GY)
        # a dab on the sky, up to four times longer than wide and laid along the current; what is seen is its image under the lens
        # Jacobian J, so near the Einstein ring every dab is drawn out along the ring. (u, v) = long axis of J C J^T.
        fx, fy = F(sx + e, sy) - F(sx - e, sy), F(sx, sy + e) - F(sx, sy - e); n = np.hypot(fx, fy) + 1e-12
        AR = 1.8 + 2.2 * np.clip((r - 50) / 35, 0, 1)            # rounder dabs close to the hole, where the sky is most compressed
        t = np.stack([fy / n, -fx / n], -1); C = (AR ** 2 - 1)[..., None, None] * t[..., :, None] * t[..., None, :] + np.eye(2)
        d = lambda ox, oy: np.stack([(q - w) / (2 * e) for q, w in zip(sky_point(GX + ox, GY + oy), sky_point(GX - ox, GY - oy))], -1)
        A = np.stack([d(e, 0), d(0, e)], -1); det = A[..., 0, 0] * A[..., 1, 1] - A[..., 0, 1] * A[..., 1, 0]
        J = np.stack([np.stack([A[..., 1, 1], -A[..., 0, 1]], -1), np.stack([-A[..., 1, 0], A[..., 0, 0]], -1)], -2) * np.sign(det)[..., None, None]
        M = J @ C @ np.swapaxes(J, -1, -2); ang = 0.5 * np.arctan2(2 * M[..., 0, 1], M[..., 0, 0] - M[..., 1, 1])
        u, v = np.cos(ang), np.sin(ang); bad = ~np.isfinite(u); u[bad], v[bad] = (dy / r)[bad], (-dx / r)[bad]
        self.u, self.v = u, v
        self.river = np.nan_to_num(np.exp(-(np.abs(sy - river(sx)) / river_w(sx)) ** 4) * np.exp(-(np.maximum(np.abs(sx - 170) - 185, 0) / 40) ** 2))
        self.star = np.nan_to_num(np.min([np.hypot(sx - a, sy - b) / c for a, b, c, _ in STARS], 0), nan=99.)   # 1 = rim of the nearest glow
        self.lensed = np.nan_to_num(np.hypot(sx - LENSED[0], sy - LENSED[1]) / LENSED[2], nan=99.)
        self.f = np.nan_to_num(F(sx, sy)); self.r = r
        # the painted edge: every stream stops at its own distance from the margin, the corners stay open
        d = np.minimum(np.minimum(GX - X0, X1 - GX), np.minimum(GY - Y0, Y1 - GY))
        s = np.arctan2(GY - 105, GX - 148.5)
        n1 = 0.5 + 0.5 * np.sin(self.f * 0.8 + 2.5 * np.sin(s * 5 + 1)); n2 = 0.5 + 0.5 * np.sin(s * 7 + 1.5 * np.sin(s * 3))
        c = np.min([np.hypot(GX - a, GY - b) for a in (X0, X1) for b in (Y0, Y1)], 0)
        self.edge = d - 0.3 - 2.5 * n1 - 6 * n2 ** 2 - 11 * np.exp(-(c / 15) ** 2)
    def at(self, a, p):
        return a[min(max(int((p[1] - gy[0]) / H + .5), 0), len(gy) - 1), min(max(int((p[0] - gx[0]) / H + .5), 0), len(gx) - 1)]

class Sheet:
    """Lines are grown one at a time; a line stops before it comes closer than its own gap to a line already drawn."""
    h = 0.05
    def __init__(self, fl, rng):
        self.fl, self.rng, self.lines = fl, rng, []
        self.ink = np.zeros((int((Y1 - Y0) / self.h) + 80, int((X1 - X0) / self.h) + 80), bool); self.disc = {}
    def ij(self, p): return (p[..., 1] - Y0) / self.h + 40, (p[..., 0] - X0) / self.h + 40
    def clear(self, p, gap):
        k = max(int(round(gap / self.h)), 1)
        if k not in self.disc:
            a, b = np.mgrid[-k:k + 1, -k:k + 1]; m = np.hypot(a, b) < k - .2; self.disc[k] = a[m], b[m]
        i, j = self.ij(p); a, b = self.disc[k]
        return not self.ink[a + int(i + .5), b + int(j + .5)].any()
    def sky_dir(self, p): return np.array([self.fl.at(self.fl.u, p), self.fl.at(self.fl.v, p)])
    def inside(self, p, jit):
        r = np.hypot(*(p - HOLE))
        return r > RS + 1.5 + .25 * jit and self.fl.at(self.fl.edge, p) > jit and X0 + .1 < p[0] < X1 - .1 and Y0 + .1 < p[1] < Y1 - .1
    def walk(self, p, sign, gap, lim, jit, lean, bow):
        out, st, last, turn = [], .25, None, 0.; rot = lambda d, a: np.array([d[0] * np.cos(a) - d[1] * np.sin(a), d[0] * np.sin(a) + d[1] * np.cos(a)])
        flow = self.sky_dir
        for n in range(int(lim / st)):
            d = flow(p); d = d * (sign if last is None else np.sign(d @ last) or 1)
            e = flow(p + d * st / 2); d = rot(e * (np.sign(e @ d) or 1), lean + bow * n * st * sign)
            if last is not None:
                a = np.arctan2(last[0] * d[1] - last[1] * d[0], d @ last)
                if abs(a) > (.9 if self.fl.at(self.fl.star, p) < 1.1 else .12): break                                       # a seam in the flow: the line stops here
                a = np.clip(a, -.16, .16); d = rot(last, a); turn += abs(a)
                if turn > 1.9: break
            p = p + d * st
            if not self.inside(p, jit) or not self.clear(p, gap): break
            out.append(p); last = d
        return out
    def line(self, seed, L, lmin, colour, gap):
        rng = self.rng; jit = 6 * rng.random() ** 2
        if not self.inside(seed, jit) or not self.clear(seed, gap): return None
        lean, bow = rng.normal(0, .035), rng.normal(0, .006)                # the hand
        k = rng.random(); a = self.walk(seed, -1, gap, L, jit, lean, bow); b = self.walk(seed, 1, gap, L, jit, lean, bow)
        c = np.array(a[::-1] + [seed] + b); m = int(L / .25)
        if len(c) * .25 < lmin + .3: return None
        if len(c) > m + 1:                                                  # keep a window round the seed
            i = int(np.clip(len(a) - k * m, 0, len(c) - m)); c = c[i:i + m]
        c = np.column_stack([gaussian_filter1d(c[:, j], 2.5, mode="nearest") for j in (0, 1)])
        if rng.random() < .5: c = c[::-1]
        i, j = self.ij(densify(c, .04)); self.ink[(i + .5).astype(int), (j + .5).astype(int)] = True
        self.lines.append((colour, c)); return c
    def grow(self, seeds, style, frac, floor):
        """Lines beget neighbours: the next seed lies one gap beside the line just drawn."""
        rng = self.rng; q = [np.asarray(s, float) for s in seeds]
        while q:
            p = q.pop(int(rng.integers(max(0, len(q) - 80), len(q))))
            if not self.inside(p, 0): continue
            colour, L, gap = style(p); c = self.line(p, L, max(frac * L, floor), colour, gap)
            if c is None: continue
            t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
            for side in (-1, 1):
                for i in rng.integers(0, len(c), 4): q.append(c[i] + side * np.array([-t[i, 1], t[i, 0]]) * (gap + rng.uniform(.06, .22)))

def whirl(rng):
    """The hole: light that has gone in. Involutes of a small circle keep one distance (0.5 mm) from each other everywhere, so the tone
    is even and the darkest on the sheet; they turn round the eye while leaning inwards. Each is laid as separate short strokes."""
    out = []; pitch = .50
    def arms(n, r0, r1, ph):
        a = n * pitch / (2 * np.pi)
        for k in range(n):
            t = np.linspace(np.sqrt(max((r0 / a) ** 2 - 1, 0)), np.sqrt((r1 / a) ** 2 - 1), 6000); w = t + 2 * np.pi * k / n + ph
            q = a * np.column_stack([np.cos(w) + t * np.sin(w), np.sin(w) - t * np.cos(w)])
            f = np.arctan2(q[:, 1], q[:, 0]); q = HOLE + EYE + q * (1 + .02 * (1 + np.cos(2 * f + 1)))[:, None]      # a little out of round, never closer
            for g in split(q, np.hypot(*(q - HOLE).T) < RS - .5 * rng.random() ** 2):
                d = np.r_[0, np.cumsum(np.hypot(*np.diff(g, axis=0).T))]; s = 0 if d[-1] < 14 else -rng.uniform(0, 5)
                while s < d[-1] - 3:
                    e = s + rng.uniform(8, 14)
                    if d[-1] - e < 3.4: e = d[-1] if d[-1] - s < 15 else d[-1] - 5      # no stubs at the rim
                    m = (d >= max(s, 0)) & (d <= e)
                    if min(e, d[-1]) - max(s, 0) > 3: out.append(g[m] if rng.random() < .5 else g[m][::-1])
                    s = e + rng.uniform(.5, .8)
    arms(26, 2.2, RS + 9, 0.); arms(5, .55, 1.75, 1.)
    return out

def piece():
    rng = np.random.default_rng(1890); fl = Fields(); sh = Sheet(fl, rng); at = fl.at; U = rng.uniform
    def style(p):
        """colour, length, gap: all read from the sky point seen at p."""
        rv, st, f, ls, r = at(fl.river, p), at(fl.star, p), at(fl.f, p), at(fl.lensed, p), at(fl.r, p); u = rng.random()
        if r < RS + 8.5: return GOLD, U(8, 14), .56                         # the whole far sky, squeezed against the shadow
        if ls < 1: return GOLD, U(8, 14), .72
        if st < 1: return (GOLD if u < .95 or st < .65 else NAVY), U(3.5, 8), .70 + .25 * st
        if ls < 1.45: return DARK, U(8, 13), .62
        if st < 1.5: return (NAVY if u < .93 else GOLD), U(4.5, 9), 1.05
        if rv > .4: return (GOLD if u < .94 else NAVY), U(9, 14), 1.0 - .22 * rv
        s = np.sin(f / 8.0)
        if s > .3: return (DARK if u < .97 else NAVY), U(8, 14), 1.02 - .22 * s
        return (NAVY if u < .965 or r < 88 else GOLD), U(7, 14), .92 - .1 * s
    pts = lambda m: np.array([X0, Y0]) + rng.random((m, 2)) * [X1 - X0, Y1 - Y0]
    a = U(0, 2 * np.pi, 60); sh.grow(HOLE + (RS + 5) * np.column_stack([np.cos(a), np.sin(a)]), style, .7, 5)
    S = pts(9000)
    sh.grow([p for p in S if at(fl.lensed, p) < .9], style, .75, 3)
    sh.grow([p for p in S if at(fl.star, p) < 1], style, .8, 3)
    sh.grow([p for p in S if at(fl.river, p) > .5], style, .75, 3)
    sh.grow(S, style, .75, 3); sh.grow(pts(30000), style, .5, 4); sh.grow(pts(60000), style, .25, 3.4)
    hole = whirl(rng)
    by = {c: [q for k, q in sh.lines if k == c] for c in (GOLD, NAVY, DARK)}
    print({k: len(v) for k, v in by.items()}, "hole", len(hole), "ring mm", round(RING, 1))
    return {"layers": [("light: river, stars, far sky", GOLD, by[GOLD]), ("night", NAVY, by[NAVY]), ("deep night and hole", DARK, by[DARK] + hole)],
            "bounds": (X0, Y0, X1, Y1)}
