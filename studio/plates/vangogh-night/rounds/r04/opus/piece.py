"""NIGHT WITH A HOLE IN IT, round 4. A night sky seen past a Schwarzschild hole, drawn like a reed-pen drawing.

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
RING = K * 2 * np.tan(SKY.ring / 2)                # Einstein ring on the page, mm

# ---- the unbent sky, in page mm (where each thing would be seen without the hole) ----
def river(x): return 118 + (27 * np.sin((x - 172) / 47.0) + 0.10 * (x - 172)) * np.exp(-((x - 172) / 260) ** 4)
def river_w(x): return 11 + 4 * np.exp(-((x - 185) / 40) ** 2)
# x, y, radius, strength (mm of F)
EDDIES = [(62, 158, 25, 46), (114, 52, 24, -44), (232, 108, 19, -34), (226, 186, 20, 30), (76, 119, 13, 11)]
IMAGE2 = (34.4, np.radians(-30.0))                  # the big star seen a second time: light that went round the other side (lens map: 34.4 mm)
LENSED = (193.9, 82.3, 12.0, -36)                  # the star 17 mm from the point straight behind the hole
STARS = [(62, 158, 13, 10), (114, 52, 9, -8), (232, 108, 8.5, -8), (128, 147, 7.5, 18), LENSED]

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
        AR = 1 + .8 * np.clip((r - 34) / 18, 0, 1) + 2.2 * np.clip((r - 50) / 35, 0, 1)      # round dabs close to the hole: there only the lens draws them out
        t = np.stack([fy / n, -fx / n], -1); C = (AR ** 2 - 1)[..., None, None] * t[..., :, None] * t[..., None, :] + np.eye(2)
        d = lambda ox, oy: np.stack([(q - w) / (2 * e) for q, w in zip(sky_point(GX + ox, GY + oy), sky_point(GX - ox, GY - oy))], -1)
        A = np.stack([d(e, 0), d(0, e)], -1); det = A[..., 0, 0] * A[..., 1, 1] - A[..., 0, 1] * A[..., 1, 0]
        J = np.stack([np.stack([A[..., 1, 1], -A[..., 0, 1]], -1), np.stack([-A[..., 1, 0], A[..., 0, 0]], -1)], -2) * np.sign(det)[..., None, None]
        M = J @ C @ np.swapaxes(J, -1, -2); ang = 0.5 * np.arctan2(2 * M[..., 0, 1], M[..., 0, 0] - M[..., 1, 1])
        u, v = np.cos(ang), np.sin(ang); bad = ~np.isfinite(u); u[bad], v[bad] = (dy / r)[bad], (-dx / r)[bad]
        self.u, self.v = u, v
        self.river = np.nan_to_num(np.exp(-(np.abs(sy - river(sx)) / river_w(sx)) ** 4) * np.exp(-(np.maximum(np.abs(sx - 170) - 185, 0) / 40) ** 2))
        self.bank = np.nan_to_num(np.abs(sy - river(sx)) / river_w(sx), nan=9.)          # 0 = spine of the river, 1 = bank
        self.star = np.nan_to_num(np.min([np.hypot(sx - a, sy - b) / c for a, b, c, _ in STARS], 0), nan=99.)   # 1 = rim of the nearest glow
        self.lensed = np.nan_to_num(np.hypot(sx - LENSED[0], sy - LENSED[1]) / LENSED[2], nan=99.)
        self.f = np.nan_to_num(F(sx, sy)); self.r = r
        # the painted edge: every stream stops at its own distance from the margin, the corners stay open
        d = np.minimum(np.minimum(GX - X0, X1 - GX), np.minimum(GY - Y0, Y1 - GY))
        s = np.arctan2(GY - 105, GX - 148.5)
        n1 = 0.5 + 0.5 * np.sin(self.f * 0.8 + 2.5 * np.sin(s * 5 + 1)); n2 = 0.5 + 0.5 * np.sin(s * 7 + 1.5 * np.sin(s * 3))
        c = np.min([np.hypot(GX - a, GY - b) for a in (X0, X1) for b in (Y0, Y1)], 0)
        n3 = 0.5 + 0.5 * np.sin(self.f * 2.9 + 1.7 * np.sin(self.f * 0.37))
        self.edge = d - 0.3 - 3.5 * n1 - 4 * n3 - 4.5 * n2 ** 2 - 11 * np.exp(-(c / 15) ** 2)
    def at(self, a, p):
        return a[min(max(int((p[1] - gy[0]) / H + .5), 0), len(gy) - 1), min(max(int((p[0] - gx[0]) / H + .5), 0), len(gx) - 1)]

class Sheet:
    """Lines are grown one at a time; a line stops before it comes closer than its own gap to a line already drawn."""
    h = 0.05; lean = .035; bow = .006; slack = (.06, .22); hug = .06; loose = False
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
    def bend(self, p): return .9 if self.fl.at(self.fl.star, p) < 1.1 else (.12 if self.loose else .06)
    def follow(self, p, d, m, gap):
        """Angle that keeps a line at its gap from the one it was laid beside (m = unit vector towards that line)."""
        for q in np.arange(gap - .1, gap + .4, .05):
            i, j = self.ij(p + m * q)
            if self.ink[int(i + .5), int(j + .5)]: return np.clip(.8 * (q - gap - .01), -self.hug, self.hug) * np.sign(d[0] * m[1] - d[1] * m[0])
        return 0.
    def walk(self, p, sign, gap, lim, jit, lean, bow, m=None):
        out, st, last, turn, way = [], .25, None, 0., [0., 0.]; rot = lambda d, a: np.array([d[0] * np.cos(a) - d[1] * np.sin(a), d[0] * np.sin(a) + d[1] * np.cos(a)])
        flow = self.sky_dir
        for n in range(int(lim / st)):
            d = flow(p); d = d * (sign if last is None else np.sign(d @ last) or 1)
            e = flow(p + d * st / 2); d = rot(e * (np.sign(e @ d) or 1), lean * (m is None or gap > .9) + bow * n * st * sign)
            if m is not None and gap < .9:
                m = np.array([-d[1], d[0]]) * (np.sign(m @ np.array([-d[1], d[0]])) or 1); d = rot(d, self.follow(p, d, m, gap))
            if last is not None:
                a = np.arctan2(last[0] * d[1] - last[1] * d[0], d @ last)
                if abs(a) > self.bend(p): break                                       # a seam in the flow: the line stops here
                a = np.clip(a, -.16, .16); d = rot(last, a); turn += abs(a); way[int(a > 0)] += abs(a)
                if turn > 1.9 or min(way) > (.35 if self.loose else .14): break                         # one sweep of the hand: no S, no kink
            p = p + d * st
            if not self.inside(p, jit) or not self.clear(p, gap): break
            out.append(p); last = d
        return out
    def line(self, seed, L, lmin, colour, gap, m=None):
        rng = self.rng; jit = 6 * rng.random() ** 2
        if not self.inside(seed, jit) or not self.clear(seed, gap): return None
        lean, bow = rng.normal(0, self.lean), rng.normal(0, self.bow)                # the hand
        k = rng.random(); a = self.walk(seed, -1, gap, L, jit, lean, bow, m); b = self.walk(seed, 1, gap, L, jit, lean, bow, m)
        c = np.array(a[::-1] + [seed] + b); w = int(L / .25)
        if len(c) * .25 < lmin + .3: return None
        if len(c) > w + 1:                                                  # keep a window round the seed
            i = int(np.clip(len(a) - k * w, 0, len(c) - w)); c = c[i:i + w]
        c = np.column_stack([gaussian_filter1d(c[:, j], 4, mode="nearest") for j in (0, 1)])
        if rng.random() < .5: c = c[::-1]
        i, j = self.ij(densify(c, .04)); self.ink[(i + .5).astype(int), (j + .5).astype(int)] = True
        self.lines.append((colour, c)); return c
    def next(self, q): return int(self.rng.integers(max(0, len(q) - 80), len(q)))
    def grow(self, seeds, style, frac, floor):
        """Lines beget neighbours: the next seed lies one gap beside the line just drawn."""
        rng = self.rng; q = [(np.asarray(s, float), None) for s in seeds]
        while q:
            p, m = q.pop(self.next(q))
            if not self.inside(p, 0): continue
            colour, L, gap = style(p); c = self.line(p, L, max(frac * L, floor), colour, gap, m)
            if c is None: continue
            t = np.gradient(c, axis=0); t /= np.hypot(*t.T)[:, None]
            if gap < .9:                                                    # the hand goes on from the tip, a short lift further
                for i, s in ((0, -1), (-1, 1)):
                    n = np.array([-t[i, 1], t[i, 0]]); n = n * (1 if m is None else np.sign(n @ m) or 1)
                    q.append((c[i] + s * t[i] * (gap + rng.uniform(.04, .3)), n))
            for side in (-1, 1):
                for i in rng.integers(0, len(c), 4):
                    n = side * np.array([-t[i, 1], t[i, 0]]); q.append((c[i] + n * (gap + rng.uniform(*self.slack)), -n))

def hole(rng):
    """The hole: nine lines wind inwards from the rim, so slowly (under 2 degrees) that their sides, not their ends, make the edge. Each turn is a
    little less round, further up and left and more tilted than the last, until they sweep past a long dark core: there is no hub. The turns are about 0.5 to
    0.7 mm apart. Every winding is laid as separate strokes, and each lift is kept away from the lifts of its neighbours."""
    n, dl, core = 9, .0232, 2.3; U = rng.uniform; out, lifts = [], []
    shift = np.array([-1.3, 1.5])                                            # half length of the core and its offset (mm)
    for k in range(n):
        f = np.linspace(0, 2 * np.pi * (1 / dl) / n, 60000); lam = 1 - n * dl * f / (2 * np.pi); f = f[lam > .06]; lam = lam[lam > .06]; w = f + 2 * np.pi * k / n + .4
        c, s = np.cos(.45 + .5 * (1 - lam)), np.sin(.45 + .5 * (1 - lam))
        a, b = (core * (1 - lam) + (RS - .1) * lam) * np.cos(w), (RS - .1) * lam * np.sin(w)
        q = np.column_stack([a * c - b * s, a * s + b * c]) + shift * (1 - lam)[:, None]
        soft = (1 - lam ** 3)[:, None] * .09                                 # the hand: a slow waver shared by neighbours
        q = HOLE + q + soft * np.column_stack([np.sin(q[:, 1] / 2.9 + 1), np.sin(q[:, 0] / 3.3)])
        d = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; t = np.gradient(q, axis=0); th = np.unwrap(np.arctan2(t[:, 1], t[:, 0]))
        at = lambda v: np.array([np.interp(v, d, q[:, 0]), np.interp(v, d, q[:, 1])]); p = 0.
        while p < d[-1] - 2:
            top = np.interp(np.interp(p, d, th) + 1.75, th, d)               # one sweep of the hand: at most 100 degrees
            hi = min(p + 14, top, d[-1]); lo = min(p + 6, max(p + 2.2, hi - 2.5)); e = hi
            if d[-1] - p > 4:
                trial = U(min(lo, hi), hi, 14); e = max(trial, key=lambda v: min([9.] + [np.hypot(*(at(v) - l)) for l in lifts]) + .02 * (v - p))
            m = (d >= p) & (d <= e); g = q[m][::12]
            if e - p > 1.8: out.append(g if rng.random() < .5 else g[::-1]); lifts.append(at(e + .28))
            p = e + U(.56, .62)
    out = part(out)                                                         # then strokes down the core itself, longest first, wherever 0.47 mm is free
    from scipy.spatial import cKDTree
    D = np.vstack([densify(q, .1) for q in out])
    T = cKDTree(D)
    for L in np.repeat([5., 4.2, 3.4, 2.7, 2.1, 1.7], 5000):
        t = np.linspace(-.5, .5, 30)[:, None]; a = .95 + rng.normal(0, .45); u = np.array([np.cos(a), np.sin(a)])
        q = HOLE + shift + rng.normal(0, 2.4, 2) + L * t * u + U(-.2, .2) * L * (1 - 4 * t ** 2) * [u[1], -u[0]]
        if T.query(q)[0].min() > .47: out.append(q); D = np.vstack([D, densify(q, .1)]); T = cKDTree(D)
    return out

def part(lines, gap=.465):
    """Shorten, 0.15 mm at a time, any stroke whose end comes closer than the gap to another stroke."""
    from scipy.spatial import cKDTree
    L = [densify(q, .15) for q in lines]
    for _ in range(60):
        P = np.vstack(L); I = np.repeat(np.arange(len(L)), [len(q) for q in L]); T = cKDTree(P); out, cut = [], False
        for i, q in enumerate(L):
            near = [bool((I[T.query_ball_point(e, gap)] != i).any()) for e in (q[0], q[-1])]
            if any(near): cut = True; q = q[1 if near[0] else 0:len(q) - 1 if near[1] else None]
            if len(q) > 9: out.append(q)
        L = out
        if not cut: break
    return L

def drop_strays(lines, edge):
    """At the edge of the sheet a line must lie in a stream: one with paper on both sides is left out."""
    from scipy.spatial import cKDTree
    P = np.vstack([q for _, q in lines]); I = np.repeat(np.arange(len(lines)), [len(q) for _, q in lines]); T = cKDTree(P); out = []
    for i, (c, q) in enumerate(lines):
        near = [set(I[j]) - {i} for j in T.query_ball_point(q, 2.4)]; other = {lines[k][0] for g in near for k in g}
        if c == DARK and DARK not in other: c = NAVY                        # no single black line in the blue
        if edge(q.mean(0)) > 7 or np.mean([bool(g) for g in near]) > .3: out.append((c, q))
    return out

def free_tips(lines):
    """No line may run into another at an angle: such an end is drawn back, 0.4 mm at a time, until it is a free tip in the paper."""
    from gate import crash_ends
    L = [(c, densify(q, .2)) for c, q in lines]
    for _ in range(12):
        bad, _n = crash_ends([q for _, q in L])
        if not len(bad): break
        hit = {(round(x, 6), round(y, 6)) for x, y in bad}; key = lambda p: (round(float(p[0]), 6), round(float(p[1]), 6))
        L = [(c, q[2 if key(q[0]) in hit else 0:len(q) - 2 if key(q[-1]) in hit else None]) for c, q in L]
        L = [(c, q) for c, q in L if len(q) > 8]
    return L

def join_orphans(lines, keep):
    """Gold between the ring and the river must belong to a stream: a group of fewer than nine lines takes its neighbours' colour."""
    from scipy.spatial import cKDTree
    P = np.vstack([q[::3] for _, q in lines]); I = np.repeat(np.arange(len(lines)), [len(q[::3]) for _, q in lines]); col = [c for c, _ in lines]
    T = cKDTree(P); nb = {}
    for i, j in I[T.query_pairs(1.9, output_type="ndarray")]:
        if i != j: nb.setdefault(i, set()).add(j); nb.setdefault(j, set()).add(i)
    seen = set(); new = col[:]
    for i in range(len(lines)):
        if col[i] != GOLD or i in seen: continue
        g, todo = {i}, [i]
        while todo:
            for j in nb.get(todo.pop(), ()):
                if col[j] == GOLD and j not in g: g.add(j); todo.append(j)
        seen |= g; r = min(np.hypot(*(lines[j][1].mean(0) - HOLE)) for j in g)
        if len(g) < 9 and r < 78 and not g & keep:
            for j in g:
                c = [col[k] for k in nb.get(j, ()) if col[k] != GOLD]; new[j] = max((NAVY, DARK), key=c.count)
    return [(c, q) for c, (_, q) in zip(new, lines)]

def piece():
    rng = np.random.default_rng(1890); fl = Fields(); sh = Sheet(fl, rng); at = fl.at; U = rng.uniform
    def style(p):
        """colour, length, gap: all read from the sky point seen at p."""
        rv, st, f, ls, r = at(fl.river, p), at(fl.star, p), at(fl.f, p), at(fl.lensed, p), at(fl.r, p); u = rng.random(); bank = at(fl.bank, p); x, y = p
        near = np.exp(-(max(r - 68, 0) / 20) ** 2)                          # the dark band round the hole
        open_ = np.exp(-((x - 80) / 30) ** 2 - ((y - 133) / 24) ** 2)       # the open blue, upper left
        da = abs(np.arctan2(y - HOLE[1], x - HOLE[0]) - IMAGE2[1]) * r
        dip = np.exp(-(da / 12) ** 4)                                       # dark sky round the second image
        if r > RS + 8.5 - 3.6 * dip and r < RS + 14 * dip: return DARK, U(7, 12), .6
        if r < RS + 8.5: return GOLD, U(8, 14), .54                         # the whole far sky, squeezed against the shadow
        if ls < 1: return GOLD, U(8, 14), .72
        if st < 1: return (GOLD if u < .95 or st < .65 else NAVY), U(3.5, 8), .70 + .25 * st
        if ls < 1.45: return DARK, U(8, 13), .62
        if st < 1.5: return (NAVY if u < .93 else GOLD), U(4.5, 9), 1.05
        if rv > .4 and r < 43: return NAVY, U(8, 13), .9                      # too thin here to read as the river
        if rv > .4: return (GOLD if u < .97 or bank < .5 else NAVY), U(14 - 5 * bank, 14.5 - 2 * bank), .52 + .68 * bank ** 1.6
        s = np.sin(f / 8.0)
        if s > .3: return (DARK if u < .97 else NAVY), U(8, 14), 1.1 - .15 * s - (.42 + .06 * s) * near
        return (NAVY if u < .975 or r < 88 else GOLD), U(7, 14), 1.05 - .1 * s + .8 * open_
    pts = lambda m: np.array([X0, Y0]) + rng.random((m, 2)) * [X1 - X0, Y1 - Y0]
    for dr, w0, w1 in ((-.65, -4.2, 5.0), (0, -6.2, 5.6), (.65, -4.8, 4.4)):              # the second image, laid along the ring
        t = IMAGE2[1] + np.linspace(w0, w1, 40) / IMAGE2[0]; q = HOLE + (IMAGE2[0] + dr) * np.column_stack([np.cos(t), np.sin(t)])
        i, j = sh.ij(densify(q, .04)); sh.ink[(i + .5).astype(int), (j + .5).astype(int)] = True; sh.lines.append((GOLD, q))
    a = U(0, 2 * np.pi, 60); sh.grow(HOLE + (RS + 5) * np.column_stack([np.cos(a), np.sin(a)]), style, .7, 5)
    S = pts(9000)
    sh.grow([p for p in S if at(fl.lensed, p) < .9], style, .75, 3)
    sh.grow([p for p in S if at(fl.star, p) < 1], style, .8, 3)
    sh.grow([p for p in S if at(fl.bank, p) < .25], style, .8, 3)
    sh.grow([p for p in S if at(fl.river, p) > .5], style, .75, 3)
    sh.grow(S, style, .75, 3); sh.loose = True; sh.grow(pts(30000), style, .5, 4); sh.grow(pts(60000), style, .25, 3.4)
    dark = hole(rng); sh.lines = join_orphans(sh.lines, {0, 1, 2}); sh.lines = drop_strays(sh.lines, lambda p: at(fl.edge, p))
    every = free_tips(sh.lines)                                             # the hole's own core keeps its close, turning strokes
    by = {c: [q for k, q in every if k == c] for c in (GOLD, NAVY, DARK)}
    print({k: len(v) for k, v in by.items()}, "hole", len(dark), "ring mm", round(RING, 1))
    return {"layers": [("light: river, stars, far sky", GOLD, by[GOLD]), ("night", NAVY, by[NAVY]), ("deep night and hole", DARK, by[DARK] + dark)],
            "bounds": (X0, Y0, X1, Y1)}
