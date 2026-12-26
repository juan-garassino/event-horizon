"""NIGHT WITH A HOLE IN IT. A painted night sky seen past a Schwarzschild hole.

The night is painted ONCE, on the true, unbent sky: a stream function F (one river of light, its eddies, the
stars) and a colour rule. Every brush mark on the page is then a piece of the lensed image of a streamline:
page point -> viewing angle theta -> exact total sweep Phi (elliptic integrals, lensed-sky/data/physics.py)
-> sky point -> F. Marks run along level curves of F(sky(page)); colour is also read at the sky point."""
import sys
from pathlib import Path
import numpy as np
from lens import *
from forms import *
from scipy.ndimage import map_coordinates
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "lensed-sky" / "data"))
import physics as lp

GOLD, NAVY, DARK = "#e88a00", "#1d3f9e", "#15151c"
X0, Y0, X1, Y1 = 15.0, 15.0, 282.0, 195.0          # page mm, y up
HOLE = np.array([180.0, 92.0]); RS = 25.0          # golden section of the width; shadow radius in mm
RO = 30.0                                          # observer radius
SKY = lp.Sky(RO); K = RS / (2 * np.tan(SKY.shadow / 2))        # mm per stereographic unit
RING = K * 2 * np.tan(SKY.ring / 2)
PITCH = 0.52

# ---- the unbent sky, in page mm (where each thing would be seen without the hole) ----
def river(x): return 111 + (27 * np.sin((x - 172) / 47.0) + 0.10 * (x - 172)) * np.exp(-((x - 172) / 260) ** 4)
def river_w(x): return 11 + 5 * np.exp(-((x - 185) / 40) ** 2)
# eddies shed on alternate sides of the river: x, y, radius, strength (mm of F)
EDDIES = [(62, 158, 25, 46), (112, 47, 24, -44), (232, 108, 19, -34), (226, 186, 20, 30)]
# stars: x, y, radius of the glow, strength
STARS = [(62, 158, 13, 10), (112, 47, 9, -8), (232, 108, 8.5, -8), (199, 77, 8, -27), (128, 147, 7, 18)]

def sky_point(x, y):
    """Page mm -> unbent page mm of the sky point seen there (nan inside the shadow)."""
    dx, dy = x - HOLE[0], y - HOLE[1]; r = np.hypot(dx, dy) + 1e-9
    th = 2 * np.arctan(r / K / 2); B = np.pi - SKY.sweep(th)      # signed: < 0 means light came round the far side
    B = np.where(r > RS, B, np.nan); q = np.clip(2 * np.tan(np.clip(B, -3.0, 3.0) / 2) * K, -900, 900)
    return HOLE[0] + q * dx / r, HOLE[1] + q * dy / r

def F(x, y):
    f = y - river(x)
    f = 45 * np.tanh(f / 45) + 0.25 * f
    for a, b, s, g in EDDIES + STARS: f = f + g * np.exp(-((x - a) ** 2 + (y - b) ** 2) / (2 * (0.62 * s) ** 2))
    q = np.hypot(x - HOLE[0], y - HOLE[1]); near = np.exp(-(q / 190) ** 4)         # beyond the sheet the sky is calm:
    return f + near * (1.8 * np.sin(x / 13.0 + y / 21.0) + 1.2 * np.sin(y / 11.0 - x / 27.0)) + 1.2 * np.maximum(q - 110, 0) * (1 - near)

def glow(x, y):
    """How much light the sky holds at a sky point, 0..1."""
    r = np.exp(-(np.abs(y - river(x)) / river_w(x)) ** 4) * np.exp(-(np.maximum(np.abs(x - 170) - 185, 0) / 40) ** 2)
    s = [np.exp(-(np.hypot(x - a, y - b) / c) ** 4) for a, b, c, _ in STARS]
    return r, np.max(s, 0)

# ---- fields on a page grid ----
H = 0.25
gx, gy = np.arange(X0 - 2, X1 + 2, H), np.arange(Y0 - 2, Y1 + 2, H)
class Fields:
    def __init__(self):
        GX, GY = np.meshgrid(gx, gy); e = 0.02
        f = lambda dx, dy: F(*sky_point(GX + dx, GY + dy))
        fx, fy = f(e, 0) - f(-e, 0), f(0, e) - f(0, -e); n = np.hypot(fx, fy) + 1e-12
        u, v = fy / n, -fx / n
        dx, dy = GX - HOLE[0], GY - HOLE[1]; r = np.hypot(dx, dy) + 1e-9
        bad = ~np.isfinite(u); u[bad], v[bad] = (dy / r)[bad], (-dx / r)[bad]
        self.u, self.v = u, v; sx, sy = sky_point(GX, GY)
        self.river, self.star = [np.nan_to_num(a) for a in glow(sx, sy)]
        self.f = np.nan_to_num(F(sx, sy)); self.r = r
        q = np.hypot(sx - HOLE[0], sy - HOLE[1]); self.far = (np.nan_to_num(q, nan=900.) > 210) & (r < RING)     # sky more than 70 deg from the point behind the hole
    def at(self, a, p):
        i = np.clip(np.rint((p[1] - gy[0]) / H).astype(int), 0, len(gy) - 1)
        j = np.clip(np.rint((p[0] - gx[0]) / H).astype(int), 0, len(gx) - 1)
        return a[i, j]

class Canvas:
    """Greedy brushwork: a mark grows along the flow until it reaches wet paint."""
    h = 0.12
    def __init__(self, fl, rng):
        self.fl, self.rng = fl, rng; self.nx, self.ny = int((X1 - X0) / self.h) + 1, int((Y1 - Y0) / self.h) + 1
        self.wet = np.zeros((self.ny, self.nx), bool); self.marks = []
    def free(self, p, d, half, inset):
        t = np.linspace(-half, half, 2 * int(np.ceil(half / 0.2)) + 1); q = p + t[:, None] * np.array([-d[1], d[0]])
        if (q[:, 0] < X0 + inset).any() or (q[:, 0] > X1 - inset).any() or (q[:, 1] < Y0 + inset).any() or (q[:, 1] > Y1 - inset).any(): return False
        if (np.hypot(*(q - HOLE).T) < RS + 0.9).any(): return False
        return not self.wet[((q[:, 1] - Y0) / self.h).astype(int), ((q[:, 0] - X0) / self.h).astype(int)].any()
    def walk(self, p, sign, half, lim, inset):
        out, st, last, turn = [], 0.3, None, 0.0
        for _ in range(int(lim / st)):
            d = sign * np.array([self.fl.at(self.fl.u, p), self.fl.at(self.fl.v, p)])
            m = p + d * st / 2; d = sign * np.array([self.fl.at(self.fl.u, m), self.fl.at(self.fl.v, m)])
            if last is not None:
                if d @ last < 0.972: break            # no kinks: a brush cannot turn tighter than about 1.3 mm
                turn += abs(np.arcsin(np.clip(d[0] * last[1] - d[1] * last[0], -1, 1)))
                if turn > 1.5: break
            p = p + d * st
            if not self.free(p, d, half, inset): break
            out.append(p); last = d
        return out
    def mark(self, seed, n, L, lmin, colour, gap):
        """n nested passes; returns the centre line or None."""
        w = (n - 1) * PITCH / 2; half = w + gap; inset = 0.2 + 2.2 * self.rng.random() ** 2; seed = np.asarray(seed, float)
        d = np.array([self.fl.at(self.fl.u, seed), self.fl.at(self.fl.v, seed)])
        if not self.free(seed, d, half, inset): return None
        k = self.rng.uniform(.3, .7)
        c = np.array(self.walk(seed, -1, half, L * k, inset)[::-1] + [seed] + self.walk(seed, 1, half, L * (1 - k), inset))
        if (len(c) - 1) * 0.3 < lmin: return None
        t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]; nrm = np.column_stack([-t[:, 1], t[:, 0]])
        cc, nn = [np.column_stack([np.interp(np.arange(0, len(c) - .99, .25), np.arange(len(c)), a[:, k]) for k in (0, 1)]) for a in (c, nrm)]
        for o in np.linspace(-w, w, int(2 * w / 0.08) + 1) if w else [0.0]:
            q = cc + o * nn; i, j = ((q[:, 1] - Y0) / self.h).astype(int), ((q[:, 0] - X0) / self.h).astype(int)
            self.wet[i, j] = True
        for q in self.brush(c, nrm, n): self.marks.append((colour, q))
        return c, nrm, w
    def brush(self, c, nrm, n):
        """One loaded brush mark: n bristle passes. The bristles are joined in pairs at the loaded end (round),
        and lift one by one at the other end (ragged), so the mark has a direction like a real brush stroke."""
        m = len(c); mid = (n - 1) / 2; rows = []
        s_ = np.arange(m) * 0.3; pinch = 0.86 + 0.14 * np.minimum(1, s_ / 1.5)          # slightly gathered where the brush lands
        for k in range(n):
            side = abs(k - mid) / max(mid, 1); b = int(min(m * 0.42, self.rng.exponential(0.09 * m) + side * 2)) if n > 1 else 0
            a = int(round(side * side * 1.6))
            rows.append((c + ((k - mid) * PITCH * pinch)[:, None] * nrm)[a:m - b])
        out = []; k = 0
        while k < n:
            if k + 1 < n: out.append(np.vstack([rows[k][::-1], rows[k + 1]])); k += 2
            else: out.append(rows[k]); k += 1
        return out

def piece():
    rng = np.random.default_rng(1889 + 1); fl = Fields(); cv = Canvas(fl, rng)
    def style(p):
        """colour, passes, length, gap between marks: all read from the sky point seen at p."""
        rv, st, f = fl.at(fl.river, p), fl.at(fl.star, p), fl.at(fl.f, p); u = rng.random()
        if st > 0.45: return (GOLD if u < 0.93 else NAVY), rng.choice([2, 3, 4]), rng.uniform(6, 12), 0.6
        if fl.at(fl.far, p): return (GOLD if u < 0.9 else NAVY), rng.choice([2, 3]), rng.uniform(9, 16), 0.6
        if rv > 0.4: return (GOLD if u < 0.84 else (NAVY if u < 0.95 else DARK)), rng.choice([4, 5, 6]), rng.uniform(11, 16), 0.56
        band = np.sin(f / 8.0)                                            # streams: ranges of the same stream function
        dark = 0.85 if band > 0.35 else 0.06
        return (DARK if u < dark else (NAVY if u < 0.965 else GOLD)), rng.choice([3, 4, 5], p=[.2, .6, .2]), rng.uniform(9, 16), 0.64
    def grow(seeds, lmin):
        q = [np.asarray(s, float) for s in seeds]
        while q:
            p = q.pop(int(rng.integers(max(0, len(q) - 60), len(q))))
            if not (X0 < p[0] < X1 and Y0 < p[1] < Y1): continue
            col, n, L, gap = style(p); r = cv.mark(p, n, L, lmin, col, gap)
            if r is None: continue
            c, nrm, w = r
            for side in (-1, 1):                                          # the next mark is laid beside this one
                for i in rng.integers(0, len(c), 2): q.append(c[i] + side * nrm[i] * (w + gap + 0.9 + rng.uniform(0, .5)))
    stars = [np.array([X0, Y0]) + rng.random(2) * [X1 - X0, Y1 - Y0] for _ in range(9000)]
    grow([p for p in stars if fl.at(fl.star, p) > .5], 3.2)
    grow([p for p in stars if fl.at(fl.far, p)], 5.0)
    grow([p for p in stars if fl.at(fl.river, p) > .5], 6.0)
    grow(stars, 5.0)
    # filling touches: fine marks in the gaps left between streams
    for p in np.array([X0, Y0]) + rng.random((60000, 2)) * [X1 - X0, Y1 - Y0]:
        col, n, L, gap = style(p); cv.mark(p, 2, min(L, 12), 3.0, col, 0.55)
    for p in np.array([X0, Y0]) + rng.random((25000, 2)) * [X1 - X0, Y1 - Y0]:
        col, n, L, gap = style(p); cv.mark(p, 1, min(L, 12), 2.4 if fl.at(fl.star, p) > .5 else 4.2, col, 0.54)
    # the hole: still, closed, the darkest thing on the sheet; long level strokes on circles, no flow
    hole = []; r = RS
    while r > 0.4:
        a = np.linspace(0, 2 * np.pi, max(int(r * 14), 24)) + rng.uniform(0, 6.28)
        hole.append(HOLE + r * np.column_stack([np.cos(a), np.sin(a)])); r -= 0.5
    by = {c: [q for k, q in cv.marks if k == c] for c in (GOLD, NAVY, DARK)}
    print({k: len(v) for k, v in by.items()}, "ring mm", round(RING, 1))
    return {"layers": [("light: river and stars", GOLD, by[GOLD]), ("night", NAVY, by[NAVY]), ("deep night and hole", DARK, by[DARK] + hole)],
            "bounds": (X0, Y0, X1, Y1)}
