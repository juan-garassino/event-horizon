"""NIGHT WITH A HOLE IN IT, round 2. A painted night sky seen past a Schwarzschild hole.

The night is painted ONCE, on the true, unbent sky: a stream function F (one river of light, eddies, stars) and a
colour rule. Every brush mark is a piece of the lensed image of a streamline: page point -> viewing angle theta ->
exact total sweep Phi (elliptic integrals, lensed-sky/data/physics.py) -> sky point -> F. Colour is read there too.
A mark is one pen stroke: a closed, round-landed, tapered body wound inwards until the ink closes."""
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
RING = K * 2 * np.tan(SKY.ring / 2)                # Einstein ring on the page, mm
P = 0.465                                          # pitch inside a mark, mm: ink closes, paper survives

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
    return f + near * swell * (1.8 * np.sin(x / 13.0 + y / 21.0) + 1.2 * np.sin(y / 11.0 - x / 27.0)) + 1.2 * np.maximum(q - 110, 0) * (1 - near)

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
        n1 = 0.5 + 0.5 * np.sin(self.f * 0.8 + 2.5 * np.sin(s * 5 + 1)); n2 = 0.5 + 0.5 * np.sin(s * 23 + 2 * np.sin(s * 9))
        c = np.min([np.hypot(GX - a, GY - b) for a in (X0, X1) for b in (Y0, Y1)], 0)
        self.edge = d - 0.3 - 10 * n1 ** 1.5 * (.3 + .7 * n2) - 4 * n2 ** 2 - 11 * np.exp(-(c / 15) ** 2)
    def at(self, a, p):
        return a[min(max(int((p[1] - gy[0]) / H + .5), 0), len(gy) - 1), min(max(int((p[0] - gx[0]) / H + .5), 0), len(gx) - 1)]

def body(c, n, taper):
    """One brush mark as ONE pen stroke: round where the brush lands, narrowing where it lifts, wound inwards at pitch P."""
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; L = d[-1]; w = (n - 1) * P / 2
    s = np.linspace(0, L, max(int(L / 0.12), 12)); T = max(taper * L, 1.6 * w)
    t = np.clip((s - (L - T)) / T, 0, 1); W = w * (1 - t ** 2.3); slope = np.hypot(1, np.gradient(W, s))
    q = np.column_stack([np.interp(s, d, c[:, k]) for k in (0, 1)])
    tg = np.gradient(q, axis=0); tg /= np.hypot(*tg.T)[:, None]; nr = np.column_stack([-tg[:, 1], tg[:, 0]])
    out = []
    for k in range(n // 2 + n % 2):
        rk = w - k * P
        if rk < 0.02: out.append(q[(s > w * .9) & (W > 0.55 * P)]); break               # last pass: the spine
        wk = W - k * P * slope; ok = np.flatnonzero((wk > 0.03) & (s >= w))
        if len(ok) < 4: break
        a = ok[0]; b = ok[-1] + 1; side = nr[a:b] * wk[a:b, None]; h = np.linspace(0, np.pi / 2, 14)[:-1, None]
        cap = lambda sg: q[a] - rk * np.cos(h) * tg[a] + sg * rk * np.sin(h) * nr[a]
        back = cap(-1)[::-1]; back = back[np.hypot(*(back - cap(1)[0]).T) > min(.4, rk)]    # stop short of closing, step inwards: one spiral
        out.append(np.vstack([cap(1), q[a:b] + side, (q[a:b] - side)[::-1], back]))
    return np.vstack(out), q, nr, W

class Canvas:
    """Greedy brushwork: a mark grows along the flow until it reaches wet paint."""
    h = 0.12
    def __init__(self, fl, rng):
        self.fl, self.rng = fl, rng
        self.wet = np.zeros((int((Y1 - Y0) / self.h) + 2, int((X1 - X0) / self.h) + 2), bool); self.marks = []
    def free(self, p, d, half, jit):
        if self.fl.at(self.fl.edge, p) < jit or np.hypot(*(p - HOLE)) < RS + 1 + half: return False
        t = np.linspace(-half, half, 2 * int(np.ceil(half / 0.22)) + 1); x, y = p[0] - t * d[1], p[1] + t * d[0]
        if x.min() < X0 + .1 or x.max() > X1 - .1 or y.min() < Y0 + .1 or y.max() > Y1 - .1: return False
        return not self.wet[((y - Y0) / self.h).astype(int), ((x - X0) / self.h).astype(int)].any()
    def dir(self, p): return np.array([self.fl.at(self.fl.u, p), self.fl.at(self.fl.v, p)])
    def walk(self, p, sign, half, w, lim, jit):
        out, st, last, turn = [], 0.3, None, 0.0; lim_turn = min(st / (1.9 * w + .3), .25)
        for _ in range(int(lim / st)):
            d = self.dir(p); d = d * (sign if last is None else np.sign(d @ last) or 1)       # an axis, not an arrow
            e = self.dir(p + d * st / 2); d = e * (np.sign(e @ d) or 1)
            if last is not None:
                a = np.arctan2(last[0] * d[1] - last[1] * d[0], d @ last)
                if abs(a) > 1.0: break                                      # a seam in the flow: the mark stops here
                a = np.clip(a, -lim_turn, lim_turn); d = np.array([last[0] * np.cos(a) - last[1] * np.sin(a), last[0] * np.sin(a) + last[1] * np.cos(a)])
                turn += abs(a)                                              # the brush has inertia: it cannot turn on the spot
                if turn > 1.7: break
            p = p + d * st
            if not self.free(p, d, half, jit): break
            out.append(p); last = d
        return out
    def paint(self, c, n, colour, taper):
        z, q, nr, W = body(c, n, taper); m = int(max(W) / 0.07) + 1
        for o in np.linspace(-1, 1, 2 * m + 1):
            g = q + (o * W)[:, None] * nr; self.wet[((g[:, 1] - Y0) / self.h).astype(int), ((g[:, 0] - X0) / self.h).astype(int)] = True
        self.marks.append((colour, z)); return q, nr, W.max()
    def mark(self, seed, n, L, lmin, colour, gap):
        w = (n - 1) * P / 2; half = w + gap; seed = np.asarray(seed, float); jit = 3.5 * self.rng.random() ** 2
        if not self.free(seed, self.dir(seed), half, jit): return None
        k = self.rng.uniform(.3, .7); L = max(L, lmin + .6)
        c = np.array(self.walk(seed, -1, half, w, L, jit)[::-1] + [seed] + self.walk(seed, 1, half, w, L, jit))
        m = int(L / .3)
        if len(c) * .3 < lmin: return None
        if len(c) > m + 1:                                                  # keep a window that contains the seed's side
            a = int(self.rng.integers(0, 2)) * (len(c) - m); c = c[a:a + m]
        c = np.column_stack([gaussian_filter1d(c[:, j], 2, mode="nearest") for j in (0, 1)])
        if self.rng.random() < .5: c = c[::-1]
        return self.paint(c, n, colour, self.rng.uniform(.22, .45))

def piece():
    rng = np.random.default_rng(1890); fl = Fields(); cv = Canvas(fl, rng)
    # the light of the whole far sky, squeezed against the shadow: two unbroken courses of heavy marks
    for r, m, ph in ((RS + 3.0, 14, .1), (RS + 6.5, 16, .33)):
        for i in range(m):
            a = (i + ph + rng.uniform(-.06, .06)) * 2 * np.pi / m; span = 2 * np.pi / m - 1.05 / r
            t = np.linspace(a, a - span, 40); cv.paint(HOLE + r * np.column_stack([np.cos(t), np.sin(t)]), 6, GOLD, .25)
    def style(p):
        """colour, passes, length, gap: all read from the sky point seen at p."""
        rv, st, f = fl.at(fl.river, p), fl.at(fl.star, p), fl.at(fl.f, p); u = rng.random()
        if fl.at(fl.lensed, p) < 1: return GOLD, rng.choice([5, 6]), rng.uniform(10, 14), .66
        if st < 1: return (GOLD if u < .95 or st < .65 else NAVY), rng.choice([4, 5]), rng.uniform(4, 7), .72
        if fl.at(fl.lensed, p) < 1.45: return DARK, 5, rng.uniform(8, 13), .6
        if st < 1.5: return (NAVY if u < .9 else GOLD), 4, rng.uniform(5, 8), .8
        if rv > .4: return (GOLD if u < .91 else NAVY), rng.choice([6, 7, 8]), rng.uniform(11, 15), .66
        dark = np.sin(f / 8.0) > .3
        if dark: return (DARK if u < .96 else NAVY), rng.choice([5, 6, 7]), rng.uniform(9, 14.5), .56
        return (NAVY if u < .955 or fl.at(fl.r, p) < 88 else GOLD), rng.choice([4, 5, 6]), rng.uniform(8, 14), .66
    def grow(seeds, frac, floor, thin=0):
        q = [np.asarray(s, float) for s in seeds]
        while q:
            p = q.pop(int(rng.integers(max(0, len(q) - 60), len(q))))
            if not (X0 < p[0] < X1 and Y0 < p[1] < Y1): continue
            col, n, L, gap = style(p); n = max(n - thin, 3); r = cv.mark(p, n, L, max(frac * L, floor, 2.7 * (n - 1) * P + .9), col, gap)
            if r is None: continue
            c, nr, w = r
            for side in (-1, 1):                                            # the next mark is laid beside this one
                for i in rng.integers(0, len(c), 3): q.append(c[i] + side * nr[i] * (2 * w + gap + rng.uniform(.1, .5)))
    pts = lambda m: np.array([X0, Y0]) + rng.random((m, 2)) * [X1 - X0, Y1 - Y0]
    S = pts(9000)
    grow([p for p in S if fl.at(fl.lensed, p) < .9], .75, 3)
    grow([p for p in S if fl.at(fl.star, p) < 1], .85, 3)
    grow([p for p in S if fl.at(fl.river, p) > .5], .8, 3)
    grow(S, .8, 3); grow(pts(20000), .55, 4)                                # full marks first, right up to the seams
    grow(pts(40000), .4, 5.0, 1); grow(pts(50000), .3, 4.4, 2)             # then smaller touches between them
    # the hole: packed brush arcs at the closest safe pitch, no centre, all ending on the true shadow edge
    hole = [HOLE + (RS - k * .47) * np.column_stack([np.cos(t), np.sin(t)]) for k, t in ((k, np.linspace(k, k + 2 * np.pi, 400)) for k in range(2))]
    R, O = RS - 2 * .47 + .1, HOLE + np.array([9., -33.]); D = np.hypot(9, 33)      # arched like the river above, whole arcs
    for j, r in enumerate(np.arange(D - R + .3, D + R - .1, .47)):
        t = np.linspace(-np.pi / 2, 1.5 * np.pi, 16000); q = O + r * np.column_stack([np.cos(t), np.sin(t)])
        for g in split(q, np.hypot(*(q - HOLE).T) < R - .12): hole.append(g[::-1] if j % 2 else g)
    by = {c: [q for k, q in cv.marks if k == c] for c in (GOLD, NAVY, DARK)}
    print({k: len(v) for k, v in by.items()}, "ring mm", round(RING, 1))
    return {"layers": [("light: river, stars, far sky", GOLD, by[GOLD]), ("night", NAVY, by[NAVY]), ("deep night and hole", DARK, by[DARK] + hole)],
            "bounds": (X0, Y0, X1, Y1)}
