"""A cubic lattice of round bars that has been falling freely into a Schwarzschild hole (M = 1), drawn with exact hidden lines.

Rain (Gullstrand-Painleve) coordinates: space at one instant of the falling clocks is flat, inside the horizon as well, and a
point let go from rest far away obeys dr/dT = -sqrt(2/r), so r^1.5 = r0^1.5 - C with C = 1.5 sqrt(2) T.

One wall of the lattice lies in the plane that is parallel to the page and holds the centre of the hole. Everything in front of
that plane is cut away, lattice and hole alike. x is the depth axis (towards us, so the walls sit at x = 0, -1, -2 cells)."""
import numpy as np
from scipy.spatial import cKDTree


class Cfg:
    CELL, T = 3.777, 3.899  # M; lattice spacing when it was cubic, time it has been falling
    OY, OZ = 0.441, 0.467  # where the hole sits in its cell of the front wall, in cells
    ROLL = -11.678  # degrees; the lattice is turned in the plane of the page
    EYE, D = (10.45, 7.03), 21.979  # M; the eye: offset from the hole (right, up) and distance in front of its plane
    S, HX, HY = 20.5, 180.0, 100.0  # mm per M in the plane of the hole; page place of the hole (mm, y down)
    ROD = 0.205  # M; bar radius when cubic
    WALLS, DOUBLE = 3, 2               # walls drawn, and how many of them (from the front) have bars of two lines
    FINE = 0.24                        # mm; a bar thinner than twice this is one line
    STEP = 0.08                         # mm; sampling of the drawn curves
    CORE = 1.3                         # mm; the smallest ring: bars end on it
    FRAME = (15.0, 15.0, 282.0, 195.0)

    def __init__(self, **kw):
        for k, v in kw.items(): setattr(self, k, v)
        self.C = 1.5 * np.sqrt(2) * self.T; self.R0S = self.C ** (2 / 3); self.R0H = (2 ** 1.5 + self.C) ** (2 / 3)
        self.H = np.array([self.HX, 210 - self.HY])          # page mm, y up
        self.E = np.array(self.EYE); self.RIM = 2 * self.S
        c, s = np.cos(np.radians(self.ROLL)), np.sin(np.radians(self.ROLL)); self.R = np.array([[c, s], [-s, c]])


def fall(P, C):
    r0 = np.linalg.norm(P, axis=-1); k = np.maximum(r0 ** 1.5 - C, 0) ** (2 / 3) / np.maximum(r0, 1e-9)
    return P * k[..., None], k


def view(P, g):
    """Fallen points -> page mm (y up) and mm per M there. True perspective on a page parallel to the wall."""
    m = g.D / (g.D - P[:, 0])
    return g.H + g.S * (P[:, 1:] * m[:, None] + g.E * (1 - m)[:, None]), g.S * m


class Bar:
    pass


def bars(g, pad=12.0):
    """All bars between neighbouring joints that touch the page, resampled to even page steps."""
    c = g.CELL; n = int(np.ceil(320 / (g.S * c))) + 3; out = []
    x0, y0, x1, y1 = g.FRAME; x0, y0, x1, y1 = x0 - pad, 210 - y1 - pad, x1 + pad, 210 - y0 + pad
    J = np.arange(-n, n + 1)
    def add(A, B, na, nb, kind, wall):
        v = np.linspace(0, 1, 1200); v = 3 * v ** 2 - 2 * v ** 3
        P0 = np.asarray(A) + (np.asarray(B) - np.asarray(A)) * v[:, None]; r0 = np.linalg.norm(P0, axis=1); live = r0 > g.R0S
        if not live.any(): return
        idx = np.flatnonzero(np.diff(np.r_[0, live.astype(int), 0]))
        for i, j in zip(idx[::2], idx[1::2]):
            if j - i < 3: continue
            Q = P0[i:j].copy(); ends = [i > 0, j < len(P0)]
            for e, (q, o) in enumerate(((i, i - 1), (j - 1, j))):          # put the cut exactly on r = 0
                if ends[e]:
                    a, b = P0[q], P0[o]
                    for _ in range(50):
                        h = (a + b) / 2; a, b = (h, b) if np.linalg.norm(h) > g.R0S else (a, h)
                    f = np.linspace(0, 1, 60)[:, None] ** 1.5; tail = a + (Q[0 if e == 0 else -1] - a) * f
                    Q = np.vstack([tail[:-1], Q]) if e == 0 else np.vstack([Q, tail[::-1][1:]])
            P, k = fall(Q, g.C); s, m = view(P, g)
            if s[:, 0].max() < x0 or s[:, 0].min() > x1 or s[:, 1].max() < y0 or s[:, 1].min() > y1: continue
            t = np.r_[0, np.cumsum(np.hypot(*np.diff(s, axis=0).T))]
            if t[-1] < .02: continue
            u = np.linspace(0, t[-1], max(int(t[-1] / g.STEP), 12)); I = lambda z: np.interp(u, t, z)
            b = Bar(); b.s = np.column_stack([I(s[:, 0]), I(s[:, 1])]); b.x = I(P[:, 0]); b.r = I(np.linalg.norm(P, axis=1))
            w = g.ROD * I(k * m); b.w = np.where(w < 2 * g.FINE, np.maximum(2 * (w - g.FINE), 0), w)
            b.kind, b.wall, b.ends, b.nodes = kind, wall, ends, (na if not ends[0] else None, nb if not ends[1] else None)
            b.double = wall < g.DOUBLE if kind == "wall" else wall + 1 < g.DOUBLE or (wall == 0 and g.DOUBLE > 1)
            if not b.double: b.w = np.zeros_like(b.w)
            out.append(b)
    pos = lambda i, j, k: np.r_[-i * c, np.array([(j + g.OY) * c, (k + g.OZ) * c]) @ g.R]
    for i in range(g.WALLS):
        for j in J:
            for k in J:
                a = pos(i, j, k)
                add(a, pos(i, j + 1, k), (i, j, k), (i, j + 1, k), "wall", i); add(a, pos(i, j, k + 1), (i, j, k), (i, j, k + 1), "wall", i)
                if i + 1 < g.WALLS: add(a, pos(i + 1, j, k), (i, j, k), (i + 1, j, k), "depth", i)
    for b in out: b.box = np.r_[(b.s - b.w[:, None]).min(0), (b.s + b.w[:, None]).max(0)]
    return out


def field(b, p, every=4):
    """How far points p are outside bar b (negative inside), and the depth coordinate x of the bar there."""
    n = len(b.s); I = np.unique(np.r_[np.arange(0, n, every), n - 1]); A, B = b.s[I[:-1]], b.s[I[1:]]; d = B - A; L = (d ** 2).sum(1) + 1e-12
    best = np.full(len(p), 1e9); xx = np.zeros(len(p))
    for q in range(0, len(p), 4000):
        z = p[q:q + 4000]; t = np.clip(((z[:, None] - A) * d).sum(2) / L, 0, 1)
        f = np.hypot(*np.moveaxis(z[:, None] - A - t[..., None] * d, 2, 0)) - (b.w[I[:-1]] + t * (b.w[I[1:]] - b.w[I[:-1]]))
        j = f.argmin(1); r = np.arange(len(z)); best[q:q + 4000] = f[r, j]; tj = t[r, j]
        xx[q:q + 4000] = b.x[I[:-1]][j] + tj * (b.x[I[1:]][j] - b.x[I[:-1]][j])
    return best, xx


def outlines(b):
    """The two sides of a bar (envelope of its circles), or its axis when it is one line. Each with the depth along it."""
    if not b.double or b.w.max() < 1e-6: return [(b.s, b.x, b.r)]
    ds = np.gradient(b.s, axis=0); L = np.hypot(*ds.T) + 1e-9; t = ds / L[:, None]; n = np.column_stack([-t[:, 1], t[:, 0]])
    dw = np.clip(np.gradient(b.w) / L, -.99, .99); fat = b.w > 1e-6; out = []
    for sg in (1, -1):
        q = b.s + b.w[:, None] * (-dw[:, None] * t + sg * np.sqrt(1 - dw ** 2)[:, None] * n)
        if sg == 1: out.append((q, b.x, b.r))                          # this one goes on as the single line
        else:
            i, j = np.flatnonzero(fat)[[0, -1]]; i, j = max(i - 1, 0), min(j + 2, len(q)); out.append((q[i:j], b.x[i:j], b.r[i:j]))
    return out


def hides(a, b, g):
    """Does b hide a where they overlap? True / False, or None when the depths must be compared point by point."""
    if not b.double: return False
    shared = {n for n in a.nodes if n} & {n for n in b.nodes if n}
    if not shared:
        if a.kind == b.kind == "wall" and a.wall == b.wall: return True          # same wall: merges
        return None
    n = shared.pop()
    if a.kind == "wall" and b.kind == "wall": return True
    if a.kind == "depth" and b.kind == "wall": return True
    if a.kind == "wall" and b.kind == "depth": return b.nodes[1] == n            # it lands on this wall from the front: open joint
    return b.wall < a.wall if a.wall != b.wall else None


def cut(q, f):
    """Parts of polyline q where f > 0, ends placed on f = 0."""
    out = []; ok = f > 0; idx = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    for i, j in zip(idx[::2], idx[1::2]):
        z = [q[i:j]]
        if i: a = f[i - 1] / (f[i - 1] - f[i]); z.insert(0, (q[i - 1] + a * (q[i] - q[i - 1]))[None])
        if j < len(q): a = f[j - 1] / (f[j - 1] - f[j]); z.append((q[j - 1] + a * (q[j] - q[j - 1]))[None])
        z = np.vstack(z)
        if len(z) > 1: out.append(z)
    return out


def visible(g, B):
    """Every visible stretch of every bar: list of (bar, side, polyline)."""
    out = []
    for a in B:
        for side, (q, x, r) in enumerate(outlines(a)):
            f = np.full(len(q), 1e3)
            if not (a.kind == "wall" and a.wall == 0): f = np.minimum(f, np.hypot(*(q - g.H).T) - g.RIM)       # the cut face of the hole hides what is behind
            else: f = np.minimum(f, np.hypot(*(q - g.H).T) - g.CORE)
            box = np.r_[q.min(0), q.max(0)]
            for b in B:
                if b is a or box[0] > b.box[2] or box[2] < b.box[0] or box[1] > b.box[3] or box[3] < b.box[1]: continue
                h = hides(a, b, g)
                if h is False: continue
                fb, xb = field(b, q)
                if h is None: fb = np.where(xb < x, np.maximum(fb, 1e-3), fb)
                f = np.minimum(f, fb)
            out += [(a, side, z) for z in cut(q, f)]
    return out


def clip(q, F):
    x0, y0, x1, y1 = F[0], 210 - F[3], F[2], 210 - F[1]
    return cut(q, np.minimum.reduce([q[:, 0] - x0, x1 - q[:, 0], q[:, 1] - y0, y1 - q[:, 1]]) - 1e-4)


def size(q): return float(np.hypot(*np.diff(q, axis=0).T).sum())


def chain(S, tol=.02):
    """Join strokes that run straight on into each other, so that a bar's side is one stroke. Corners stay two strokes: they stay sharp."""
    S = [s for s in S if len(s) > 1]
    while True:
        E = np.array([p for s in S for p in (s[0], s[-1])]); T = np.array([(s[0] - s[min(6, len(s) - 1)]) for s in S for s in (s, s[::-1])])
        T /= np.hypot(*T.T)[:, None] + 1e-12
        pairs = [(float(T[i] @ T[j]), i, j) for i, j in cKDTree(E).query_pairs(tol) if i // 2 != j // 2]
        pairs = sorted(p for p in pairs if p[0] < -.95); used, new, gone = set(), [], set()
        for _, i, j in pairs:
            if i // 2 in used or j // 2 in used: continue
            used |= {i // 2, j // 2}; a, b = S[i // 2], S[j // 2]; a = a if i % 2 else a[::-1]; b = b if j % 2 == 0 else b[::-1]
            new.append(np.vstack([a, b[1:]]))
        if not new: return S
        S = [s for k, s in enumerate(S) if k not in used] + new


def loose(S, g, tol=.08):
    """Ends that touch neither another stroke, nor the frame, nor the rim or the core of the hole: list of (stroke, point)."""
    P = np.vstack(S); own = np.repeat(np.arange(len(S)), [len(q) for q in S]); T = cKDTree(P); F = g.FRAME; out = []
    for k, q in enumerate(S):
        for p in (q[0], q[-1]):
            if min(p[0] - F[0], F[2] - p[0], 210 - p[1] - F[1], F[3] - 210 + p[1]) < tol: continue
            if min(abs(np.hypot(*(p - g.H)) - r) for r in (g.RIM, g.CORE)) < tol: continue
            if all(own[j] == k for j in T.query_ball_point(p, tol + g.STEP / 2)): out.append((k, p))
    return out


def tidy(S, g, small=3.0, say=False):
    """Drop the scraps: stretches shorter than `small` mm that peek between nearer bars. A scrap goes only when every line that led
    to it still ends on something, or is a scrap itself and goes too. A scrap that closes a corner stays, joined to its neighbour.
    A stretch under 12 mm that never gets 1 mm clear of the edge it peeks out from counts as a scrap as well."""
    P = np.vstack(S); own = np.repeat(np.arange(len(S)), [len(q) for q in S]); T = cKDTree(P)
    def hugs(k, q): return size(q) < 12 and all(any(own[j] != k for j in T.query_ball_point(p, 1.0)) for p in q[::5])
    scraps = [q for k, q in enumerate(S) if size(q) < small or hugs(k, q)]
    base = {tuple(np.round(p, 3)) for _, p in loose(S, g)}
    fresh = lambda Z: [k for k, p in loose(Z, g) if tuple(np.round(p, 3)) not in base]
    for q in sorted(scraps, key=size):
        if not any(z is q for z in S): continue
        T2 = [z for z in S if z is not q]
        while True:
            bad = set(fresh(T2))
            if not bad or any(size(T2[k]) >= small for k in bad): break
            T2 = [z for k, z in enumerate(T2) if k not in bad]
        if not bad: S = T2
    for q in sorted([q for q in S if size(q) < 1.6], key=size):                  # too short for a stroke of its own
        for k, z in enumerate(S):
            if z is q: continue
            hit = [(i, j) for i in (0, -1) for j in (0, -1) if np.hypot(*(q[i] - z[j])) < .05]
            if hit:
                i, j = hit[0]; q2, z2 = (q if i == 0 else q[::-1]), (z if j == -1 else z[::-1])
                S[k] = np.vstack([z2, q2[1:]]); S = [w for w in S if w is not q]; break
    if say: print("strokes", len(S), "under 3 mm", sum(size(q) < 3 for q in S), "loose ends:", [(round(float(p[0]), 1), round(210 - float(p[1]), 1), round(size(S[k]), 1)) for k, p in loose(S, g)])
    return S


def tour(S):
    """Pen order: always the nearest free end next."""
    S = list(S); out = [S.pop(0)]
    while S:
        p = out[-1][-1]; d = np.array([(np.hypot(*(q[0] - p)), np.hypot(*(q[-1] - p))) for q in S]); k, e = np.unravel_index(d.argmin(), d.shape)
        q = S.pop(int(k)); out.append(q[::-1] if e else q)
    return out
