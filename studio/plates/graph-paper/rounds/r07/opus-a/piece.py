"""A cubic lattice of square bars filling the space round a Schwarzschild hole (M = 1), drawn as light brings it to a
static camera a finite distance away: true perspective, true bending, true hiding of one bar by another."""
import numpy as np
from scipy.spatial import cKDTree
from contourpy import contour_generator
from lens import BLACK, RED, BLUE, densify, length, runs

R0 = 30.0                       # M; the camera stands still at this radius
AZIM, ELEV = 30.0, 20.0         # degrees; where the camera stands, seen from the hole
SCALE, HX, HY = 235.0, 178.0, 108.0  # mm per unit tan(angle from the hole); page position of the hole (mm from top left)
CELL, HALF = 7.0, 0.4           # M; lattice spacing and half thickness of a bar; one node sits on the hole
LO, HI = np.array([-3, -7, -5]), np.array([0, 3, 5])   # first and last node of the block on each axis
DLAM, NLAM = 0.1, 1700          # step and number of steps along each light ray
HATCH = 3                       # shading lines on each side face
F0 = 1 - 2 / R0
a, e = np.radians(AZIM), np.radians(ELEV)
CAM = np.array([np.cos(a) * np.cos(e), np.sin(a) * np.cos(e), np.sin(e)])
RIGHT = np.array([-np.sin(a), np.cos(a), 0.0]); UP = np.cross(CAM, RIGHT)
FRAME = (15.0, 15.0, 282.0, 195.0)


def rk4(f, y, h):
    k1 = f(y); k2 = f(y + h / 2 * k1); k3 = f(y + h / 2 * k2); k4 = f(y + h * k3)
    return y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


class Rays:
    """Every light ray that reaches the camera, by its angle delta from the hole as the camera measures it."""

    def __init__(self):
        crit = np.arcsin(3 * np.sqrt(3) * np.sqrt(F0) / R0); far = np.radians(75)
        g = np.geomspace(1e-12, 1, 1500)
        d = np.unique(np.r_[np.geomspace(1e-6, .02, 400), np.linspace(.02, far, 3000), crit - g * crit * .9, crit + g * (far - crit)])
        self.d = d[(d > 0) & (d <= far)]; self.b = R0 * np.sin(self.d) / np.sqrt(F0)
        # (1) u = 1/r against swept angle: u'' = 3u^2 - u. Tabulate its inverse, delta(psi, u)
        self.npsi, nu = 1800, 900; h = 2 * np.pi / self.npsi
        y = np.array([np.full_like(self.b, 1 / R0), np.cos(self.d) / self.b]); f = lambda y: np.array([y[1], 3 * y[0] ** 2 - y[0]])
        self.u = np.linspace(0, .5, nu); self.inv = np.zeros((self.npsi + 1, nu)); self.inv[0] = 0
        out, sunk = np.zeros(len(self.d), bool), np.zeros(len(self.d), bool)
        for j in range(1, self.npsi + 1):
            y = np.clip(rk4(f, y, h), -50, 50); out |= y[0] <= 0; sunk |= (y[0] > .6) & ~out
            uu = np.where(out, -1e-9 - 1e-9 * self.d, np.where(sunk, .7 - 1e-3 * self.d, y[0]))
            self.inv[j] = np.interp(-self.u, -uu, self.d)          # u falls as delta grows
        # (2) the same rays as paths in their own plane, evenly stepped: x'' = -3 b^2 x / r^5
        x = np.array([np.full_like(self.b, R0), np.zeros_like(self.b)]); v = np.array([-np.cos(self.d), self.b / R0])
        y = np.stack([x, v]); b2 = self.b ** 2
        g = lambda y: np.stack([y[1], -3 * b2 * y[0] / np.maximum((y[0] ** 2).sum(0), 1) ** 2.5])
        self.path = np.zeros((NLAM + 1, 2, len(self.d)), np.float32); self.path[0] = y[0]; dead = np.zeros(len(self.d), bool)
        for k in range(1, NLAM + 1):
            
            for _ in range(4): y = np.where(dead, y, rk4(g, y, DLAM / 4)); dead |= (y[0] ** 2).sum(0) < 3.6
            self.path[k] = y[0]
        self.path = np.moveaxis(self.path, 2, 0)                   # (ray, step, 2)

    def delta(self, psi, u):
        p = np.clip(psi / (2 * np.pi) * self.npsi, 0, self.npsi - 1e-6); q = np.clip(u / .5 * (len(self.u) - 1), 0, len(self.u) - 1 - 1e-6)
        i, j = p.astype(int), q.astype(int); s, t = p - i, q - j; T = self.inv
        return (1 - s) * ((1 - t) * T[i, j] + t * T[i, j + 1]) + s * ((1 - t) * T[i + 1, j] + t * T[i + 1, j + 1])


RAYS = None


def image(P, order=0):
    """Points of space (N x 3) -> page mm (y up), the camera angle delta and the unit direction of the ray's plane."""
    r = np.linalg.norm(P, axis=1); c = P @ CAM; T = P - c[:, None] * CAM; tn = np.linalg.norm(T, axis=1)
    gam = np.arctan2(tn, c); e = T / np.maximum(tn, 1e-12)[:, None]
    if order: gam, e = 2 * np.pi - gam, -e
    d = RAYS.delta(gam, 1 / r); d = np.where((d > np.radians(70)) | (r < 2 - 1e-9), np.nan, d)
    s = SCALE * np.tan(d)[:, None] * np.column_stack([e @ RIGHT, e @ UP])
    return s + [HX, 210 - HY], d, e


def on_page(s, pad=-1e-3):
    with np.errstate(invalid="ignore"):
        return (s[:, 0] > FRAME[0] - pad) & (s[:, 0] < FRAME[2] + pad) & (s[:, 1] > FRAME[1] - pad) & (s[:, 1] < FRAME[3] + pad)


def solid(X, w=HALF * .995):
    """Inside a bar: at least two coordinates within w of a lattice plane, inside the block."""
    n = np.rint(X / CELL); m = np.abs(X - n * CELL) < w
    box = ((X > LO * CELL - w) & (X < HI * CELL + w)).all(-1)
    return box & ((m[..., 0] & m[..., 1]) | (m[..., 0] & m[..., 2]) | (m[..., 1] & m[..., 2]))


def sight(P, d, e):
    """True where nothing solid stands on the light ray between the camera and the point."""
    show = ~solid(P); C, D3 = CAM.astype(np.float32), None
    for stride in (8, 1):
        todo = np.flatnonzero(show)
        for ch in np.array_split(todo, max(len(todo) // 3000, 1)):
            if not len(ch): continue
            j = np.clip(np.searchsorted(RAYS.d, d[ch]) - 1, 0, len(RAYS.d) - 2); t = ((d[ch] - RAYS.d[j]) / (RAYS.d[j + 1] - RAYS.d[j])).astype(np.float32)[:, None, None]
            q = RAYS.path[j, ::stride] * (1 - t) + RAYS.path[j + 1, ::stride] * t
            X = q[..., :1] * C + q[..., 1:] * e[ch].astype(np.float32)[:, None]
            k = np.argmin(((X - P[ch][:, None].astype(np.float32)) ** 2).sum(2), axis=1)
            i = np.arange(len(ch)); kk = np.clip(k, 1, X.shape[1] - 2); tau = X[i, kk + 1] - X[i, kk - 1]; tau /= np.linalg.norm(tau, axis=1)[:, None] + 1e-9
            err = P[ch] - X[i, k]; err -= (err * tau).sum(1)[:, None] * tau      # table error at the point, taken out along the ray
            X += err[:, None].astype(np.float32) * np.minimum(np.arange(X.shape[1])[None] / np.maximum(k, 1)[:, None], 1).astype(np.float32)[..., None]
            before = np.arange(X.shape[1])[None] < k[:, None] - (1 if stride == 1 else 0)
            hid = (solid(X) & before).any(1)
            if stride == 1:                                        # the last step before the point, looked at closely
                A = X[i, np.maximum(k - 2, 0)]; V = P[ch] - A
                hid |= solid(A[:, None] + np.r_[np.linspace(0, .9, 30), 1 - np.geomspace(.1, .002, 14)][None, :, None] * V[:, None]).any(1)
            show[ch] = ~hid
    return show


def draw(curve, T, order=0, jump=.7):
    """curve(i, t) -> points of space; T: list of parameter arrays. Returns the visible page polylines, split where hidden."""
    idx = np.repeat(np.arange(len(T)), [len(t) for t in T]); t = np.concatenate(T)
    s, d, e = image(curve(idx, t), order); ok = on_page(s, 6); near = ok.copy(); near[1:] |= ok[:-1]; near[:-1] |= ok[1:]
    idx, t = idx[near], t[near]; gap = np.zeros(len(t), int); gid = np.cumsum(np.r_[True, np.diff(np.flatnonzero(near)) > 1])
    for _ in range(5):                                             # finer steps where the image runs fast
        s, d, e = image(curve(idx, t), order); f = (np.hypot(*np.diff(s, axis=0).T) > jump) & (np.diff(idx) == 0) & (np.diff(gid) == 0)
        if not f.any(): break
        m = np.flatnonzero(f); t = np.insert(t, m + 1, (t[m] + t[m + 1]) / 2); idx = np.insert(idx, m + 1, idx[m]); gid = np.insert(gid, m + 1, gid[m])
    P = curve(idx, t); s, d, e = image(P, order); v = on_page(s); v[v] = sight(P[v], d[v], e[v])
    same = (np.diff(idx) == 0) & (np.diff(gid) == 0)
    c = np.flatnonzero(same & (v[1:] != v[:-1])); lo, hi = np.where(v[c], t[c], t[c + 1]), np.where(v[c], t[c + 1], t[c])
    for _ in range(9):                                             # find each vanishing point exactly
        m = (lo + hi) / 2; Q = curve(idx[c], m); q, dq, eq = image(Q, order); g = on_page(q); g[g] = sight(Q[g], dq[g], eq[g])
        lo, hi = np.where(g, m, lo), np.where(g, hi, m)
    edge = image(curve(idx[c], lo), order)[0]; cut = dict(zip(c, edge)); out, cur = [], []
    for i in range(len(t)):
        if v[i]: cur.append(s[i])
        if i == len(t) - 1 or not same[i]:
            out.append(cur); cur = []
        elif i in cut:
            if v[i]: cur.append(cut[i]); out.append(cur); cur = []
            else: cur = [cut[i]]
    return [np.array(q) for q in out if len(q) > 1]


def steps(a, b):
    """Parameter values along a lattice line: fine near the hole, coarser away from it."""
    x = [0.0]
    while x[-1] < max(-a, b): x.append(x[-1] + (.07 if x[-1] < 6 else .15 if x[-1] < 15 else .3))
    x = np.array(x); x = np.r_[-x[::-1], x[1:]]; return np.r_[a, x[(x > a) & (x < b)], b]


def lattice(offsets):
    """Straight lines parallel to each axis at the given cross positions (in units of HALF, about each node row)."""
    rows, Ts = [], []
    for ax in range(3):
        A, B = (ax + 1) % 3, (ax + 2) % 3; ends = LO[ax] * CELL - HALF, HI[ax] * CELL + HALF
        for p in range(LO[A], HI[A] + 1):
            for q in range(LO[B], HI[B] + 1):
                for u, v in offsets(ax): rows.append((ax, p * CELL + u * HALF, q * CELL + v * HALF)); Ts.append(steps(*ends))
    R = np.array(rows); ax = R[:, 0].astype(int)
    def curve(i, t):
        P = np.empty((len(t), 3)); k = np.arange(len(t)); A = ax[i]
        P[k, A] = t; P[k, (A + 1) % 3] = R[i, 1]; P[k, (A + 2) % 3] = R[i, 2]; return P
    return curve, Ts


def folds(near=2):
    """Outlines a flat face gets because light bends: the places on a bar's face where the ray just grazes it."""
    out = []
    for ax in range(3):
        A, B = (ax + 1) % 3, (ax + 2) % 3
        t = np.arange(max(LO[ax] * CELL, -2.5 * CELL), min(HI[ax] * CELL, 2.5 * CELL) + .01, .1); v = np.linspace(-HALF, HALF, 9); tt, vv = np.meshgrid(t, v, indexing="ij")
        for p in range(max(LO[A], -near), min(HI[A], near) + 1):
            for q in range(max(LO[B], -near), min(HI[B], near) + 1):
                for N, M, c, o in ((A, B, p, q), (B, A, q, p)):
                    for sg in (-1, 1):
                        P = np.empty(tt.shape + (3,)); P[..., ax] = tt; P[..., N] = c * CELL + sg * (HALF + .002); P[..., M] = o * CELL + vv; Q = P.reshape(-1, 3)
                        r = np.linalg.norm(Q, axis=1); rh = Q / r[:, None]; cg = rh @ CAM; T = rh - cg[:, None] * CAM; T /= np.linalg.norm(T, axis=1)[:, None]
                        for order in (0, 1):
                            g = np.arctan2(np.linalg.norm(rh - cg[:, None] * CAM, axis=1), cg); g, e = (2 * np.pi - g, -T) if order else (g, T)
                            u = np.minimum(1 / r, .495); hp, hu = .012, .002; D = RAYS.delta
                            du = -(D(g + hp, u) - D(g - hp, u)) / hp / ((D(g, u + hu) - D(g, u - hu)) / hu)
                            way = -du[:, None] / u[:, None] * rh + (-np.sin(g)[:, None] * CAM + np.cos(g)[:, None] * e)   # dr/dpsi / r along the ray
                            F = np.where(r > 2.02, way[:, N] / np.linalg.norm(way, axis=1), np.nan).reshape(tt.shape)
                            for z in contour_generator(tt, vv, np.ma.masked_invalid(F)).lines(0.0):
                                if len(z) < 3: continue
                                C = np.empty((len(z), 3)); C[:, ax] = z[:, 0]; C[:, N] = c * CELL + sg * (HALF + .002); C[:, M] = o * CELL + z[:, 1]; out.append((order, C))
    return out


class Ink:
    """Ink already on the paper, on a 0.1 mm raster. A line that runs along ink already there joins it and ends."""

    def __init__(self, near=.47):
        self.near = near; self.a = np.zeros((2200, 3100), bool); self.line = self.a.copy(); k = np.arange(-int(near * 10), int(near * 10) + 1)
        y, x = np.meshgrid(k, k, indexing="ij"); m = np.hypot(x, y) <= near * 10; self.disc = np.column_stack([y[m], x[m]])

    def touch(self, p):
        """The nearest inked point, so that a line that joins another ends on it."""
        i, j = int(round(p[1] * 10)), int(round(p[0] * 10)); w = self.line[i - 6:i + 7, j - 6:j + 7]; k = np.argwhere(w)
        if not len(k): return p
        k = k[np.argmin(((k - 6) ** 2).sum(1))]; return np.array([(j + k[1] - 6) / 10, (i + k[0] - 6) / 10])

    def add(self, strokes, least, rest=None, run=1.6):
        """least: shortest piece worth a pen-down (mm); rest: the same for what a merge leaves over."""
        out = []; rest = rest or 3 * least
        for q in sorted(strokes, key=lambda q: -length([q])):
            if length([q]) < least: continue
            p = densify(q, .1); ij = np.clip(np.rint(p[:, ::-1] * 10).astype(int), 6, [2190, 3090]); close = self.a[ij[:, 0], ij[:, 1]]; keep = np.ones(len(p), bool)
            for a, b in runs(close):
                if (b - a) * .1 > run: keep[a + 1:b - 1] = False
            whole = keep.all()
            for a, b in runs(keep):
                if b - a < 2 or not (whole or (b - a) * .1 > rest): continue
                z = p[a:b]
                ease = lambda tail: tail + (self.touch(tail[-1]) - tail[-1]) * (np.arange(1, len(tail) + 1) / len(tail))[:, None]
                if a: z = np.vstack([ease(p[max(a - 18, 0):a][::-1])[::-1], z])
                if b < len(p): z = np.vstack([z, ease(p[b:b + 18])])
                out.append(z); w = ij[a:b, None] + self.disc; self.a[w[..., 0], w[..., 1]] = True; self.line[ij[a:b, 0], ij[a:b, 1]] = True
        return out


def chain(strokes, gap):
    """Join strokes end to end where the ends lie within gap mm, to save pen lifts."""
    left = [np.asarray(q) for q in strokes]; out = []
    while left:
        q = left.pop(0); grew = True
        while grew and left:
            E = np.array([[z[0], z[-1]] for z in left]); d = np.hypot(*np.moveaxis(E - q[-1], 2, 0)); i, k = np.unravel_index(np.argmin(d), d.shape); grew = d[i, k] < gap
            if grew: z = left.pop(i); q = np.vstack([q, z if k == 0 else z[::-1]])
        out.append(q)
    return out


def land(layers, reach=5.0, least=9.0, rounds=6):
    """No end in mid-air. A line can lose the edge it stopped at when that edge was finer than the pen. Such an end is run
    on along its own curve until it meets ink or the frame (at most `reach` mm); a short piece that still hangs is dropped."""
    S = [[densify(np.asarray(q), .1) for q in L] for L in layers]; left = 0
    for n in range(rounds):
        flat = [q for L in S for q in L]; own = np.repeat(np.arange(len(flat)), [len(q) for q in flat]); at = np.concatenate([np.arange(len(q)) for q in flat])
        tree = cKDTree(np.vstack(flat)); inside = lambda p: FRAME[0] < p[0] < FRAME[2] and FRAME[1] < p[1] < FRAME[3]
        def meets(p, k, a, tol): return next((tree.data[j] for j in tree.query_ball_point(p, tol) if own[j] != k or abs(at[j] - a) > 40), None)
        k = left = 0; new = []
        for L in S:
            keep = []
            for q in L:
                hang = 0
                for flip in (0, 1):
                    q = q[::-1]; a = 0 if not flip else len(flat[k]) - 1
                    if n == 0 and len(q) > 30 and min(q[-1][0] - FRAME[0], FRAME[2] - q[-1][0], q[-1][1] - FRAME[1], FRAME[3] - q[-1][1]) > .15:                     # the hidden part is found by steps: cut back to the edge itself
                        over = [m for m in range(2, 13 if L is S[0] else 25) if meets(q[-m], k, a, .08) is not None]
                        if over: q = q[:len(q) - over[0] + 1]
                    p = q[-1]
                    if not inside(p) or min(p[0] - FRAME[0], FRAME[2] - p[0], p[1] - FRAME[1], FRAME[3] - p[1]) < .15 or meets(p, k, a, .3) is not None: continue
                    m = min(len(q) - 1, 40); h = m // 2; t1, t0 = q[-1] - q[-1 - h], q[-1 - h] - q[-1 - 2 * h] if h else q[-1] - q[-2]
                    if h < 2: hang += 1; continue
                    bend = np.arctan2(t0[0] * t1[1] - t0[1] * t1[0], t0 @ t1) / h; bend = np.clip(bend, -.02, .02); ang = np.arctan2(t1[1], t1[0]) + bend * h / 2; ext = [p]; got = False
                    while len(ext) < reach * 10 and not got:
                        ang += bend; z = ext[-1] + .1 * np.array([np.cos(ang), np.sin(ang)]); ext.append(z); hit = meets(z, k, a, .12)
                        if not inside(z): got = True
                        elif hit is not None: ext.append(hit); got = True
                    if got: q = np.vstack([q, ext[1:]])
                    else: hang += 1
                if hang and length([q]) < least: k += 1; continue
                left += hang; keep.append(q); k += 1
            new.append(keep)
        done = sum(map(len, new)) == sum(map(len, S)); S = new
        if done and n: break
    print("ends still hanging:", left); return S


def piece():
    global RAYS
    RAYS = Rays(); black, red = [[], []], []
    curve, T = lattice(lambda ax: [(u, v) for u in (-1, 1) for v in (-1, 1)])
    for order in (0, 1): black[order] += draw(curve, T, order)
    # the horizon r = 2: its parallels about the vertical axis, and the square mouths where the six bars end on it
    lat = np.radians(np.arange(-84, 85, 6.0)); ph = np.linspace(0, 2 * np.pi, 721)
    par = lambda i, t: 2 * np.column_stack([np.cos(lat[i]) * np.cos(t), np.cos(lat[i]) * np.sin(t), np.sin(lat[i])])
    for order in (0, 1): red += draw(par, [ph] * len(lat), order)
    def mouth(i, t):
        k = np.floor(t).astype(int) % 4; f = 2 * (t - np.floor(t)) - 1; sg = HALF
        u = sg * np.choose(k, [f, np.ones_like(f), -f, -np.ones_like(f)]); v = sg * np.choose(k, [-np.ones_like(f), f, np.ones_like(f), -f])
        P = np.empty((len(t), 3)); j = np.arange(len(t)); A = i // 2
        P[j, A] = np.where(i % 2, 1, -1) * np.sqrt(4 - u * u - v * v); P[j, (A + 1) % 3] = u; P[j, (A + 2) % 3] = v; return P
    T = [np.linspace(0, 4, 161) if (HI if i % 2 else -LO)[i // 2] > 0 else np.array([0.0]) for i in range(6)]
    for order in (0, 1): black[order] += draw(mouth, T, order)
    for order, C in folds():
        curve_c = lambda i, t: np.column_stack([np.interp(t, np.arange(len(C)), C[:, m]) for m in range(3)])
        black[order] += draw(curve_c, [np.arange(len(C), dtype=float)], order)
    ink = Ink(); black, blue = ink.add(black[0], 1.6), ink.add(black[1], 2.2, 5.0); red = ink.add(red, 2.0, 9.0); 
    if HATCH:                                                      # side faces of the bars, those that look along the y axis, in shade
        f = np.linspace(-1, 1, HATCH + 2)[1:-1]; side = lambda ax: [(s, v) if ax == 0 else (v, s) for s in (-1, 1) for v in f] if ax != 1 else []
        c2, T2 = lattice(side); shade = ink.add(draw(c2, T2), 8.0, 8.0); black += chain(shade, 1.6)
    black, blue, red = land([black, blue, red]); black, blue, red = chain(black, .25), chain(blue, .25), chain(red, .25)
    print("strokes", len(black), len(blue), len(red))
    return {"layers": [("horizon", RED, red), ("lattice, light by the short way", BLACK, black), ("lattice, light by the long way round", BLUE, blue)], "bounds": FRAME}
