"""Graph paper r12 / opus-b: "Blocks". The 3D grid as solid cubes of space, some time after it was let go. See NOTES.md.

In rain (Gullstrand-Painleve) coordinates a slice of constant time is flat Euclidean space, through r = 2M and down to r = 0 (M = 1),
so a plain perspective view of that slice is true to scale. Space at rest far away falls by dr/dT = -sqrt(2/r), so a point that
started at r0 is now at r^1.5 = r0^1.5 - C. A cube is therefore stretched by sqrt(r0/r) toward the hole and squeezed by r/r0 across.
Black: outside the horizon. Red: inside it. Every contour closes, runs off the page, or ends at r = 0."""
import numpy as np
from contourpy import contour_generator
from scipy import ndimage as ndi
from lens import BLACK, RED, runs


class Cfg:
    CELL, HALF = 5.4, 0.27                    # M: pitch of the grid; half the side of a cube, in cells
    OFF = (0.50, 0.50, 0.50)                  # where the hole sits in its cell
    SHELL = 1.40                              # cells: radius of the ball of space that has already reached r = 0
    SPAN = ((-7, 7), (-6, 6), (-2, 0))        # layers drawn: x right, y up, z toward the viewer
    EYE = (15.0, 12.0, 22.0)                  # M
    SCALE, HX, HY = 13.0, 184.0, 92.0          # mm per M at the hole; its place, mm from the top left of the sheet
    TONE = (1.10, 0.0, 0.0)                   # mm between hatch lines on faces that look along x, y, z (0: bare)
    STEPS = 14                                # equal steps of the time left between the horizon and r = 0
    MERGE = 0.47                              # mm: a line closer than this to a drawn one for over 2 mm has merged with it
    PX, NG, TIP = 0.1, 90, 1.3
    def __init__(self, **kw):
        for k, v in kw.items(): setattr(self, k, v)


class Scene:
    def __init__(self, c):
        self.c = c; self.C = (c.SHELL * c.CELL) ** 1.5
        E = np.array(c.EYE, float); self.E = E; self.D = np.linalg.norm(E); B = E / self.D
        R = np.cross([0, 1, 0], B); R /= np.linalg.norm(R); self.B, self.R, self.U = B, R, np.cross(B, R)
        self.nx, self.ny = int(271 / c.PX), int(184 / c.PX); self.o = np.array([13.0, 13.0])
        self.Z = np.full(self.nx * self.ny, 1e6)
        self.blocks = [b for b in (np.array([i, j, k]) + c.OFF for i in range(c.SPAN[0][0], c.SPAN[0][1] + 1)
                       for j in range(c.SPAN[1][0], c.SPAN[1][1] + 1) for k in range(c.SPAN[2][0], c.SPAN[2][1] + 1)) if self.onpage(b)]
        for b in self.blocks: self.splat(b)

    def fall(self, X):
        """where a point of the resting grid (M) is now, and its distance r"""
        r0 = np.maximum(np.linalg.norm(X, axis=-1), 1e-9); r = np.maximum(r0 ** 1.5 - self.C, 0) ** (2 / 3)
        return X * (r / r0)[..., None], r, r0

    def view(self, P):
        d = self.D - P @ self.B; m = self.c.SCALE * self.D / np.maximum(d, 1.0)
        return np.stack([self.c.HX + m * (P @ self.R), self.c.HY - m * (P @ self.U)], -1), d, m

    def facing(self, X, ax, sg):
        """> 0 where the face with resting normal sg*e_ax looks at the viewer: normals go by the inverse transpose of the stretch"""
        P, r, r0 = self.fall(X); h = X / r0[..., None]; k = np.maximum(r / r0, 1e-6); n = np.zeros(3); n[ax] = sg
        rad = h[..., ax] * sg; N = (n - rad[..., None] * h) / k[..., None] + (rad * np.sqrt(k))[..., None] * h
        return (N * (self.E - P)).sum(-1) / np.linalg.norm(N, axis=-1)

    def face(self, b, ax, sg, u, v):
        """points of a face; u, v in -1..1 along the other two axes in cyclic order"""
        A, B = (ax + 1) % 3, (ax + 2) % 3; X = np.zeros(np.broadcast(u, v).shape + (3,)); h = self.c.HALF
        X[..., ax] = b[ax] + sg * h; X[..., A] = b[A] + h * u; X[..., B] = b[B] + h * v
        return X * self.c.CELL

    def onpage(self, b):
        g = np.linspace(-1, 1, 9); s = [self.view(self.fall(self.face(b, a, q, g[:, None], g[None]))[0]) for a in range(3) for q in (-1, 1)]
        d = min(x[1].min() for x in s); r = max(self.fall(self.face(b, a, q, g[:, None], g[None]))[1].max() for a in range(3) for q in (-1, 1))
        p = np.vstack([x[0].reshape(-1, 2) for x in s]); lo, hi = p.min(0), p.max(0)
        return d > 6 and r > 0 and hi[0] > 15 and lo[0] < 282 and hi[1] > 15 and lo[1] < 195

    def splat(self, b):
        g = np.linspace(-1, 1, self.c.NG)
        for ax in range(3):
            for sg in (-1, 1):
                X = self.face(b, ax, sg, g[:, None], g[None])
                if (self.facing(X, ax, sg) <= 0).all(): continue
                s, d, _ = self.view(self.fall(X)[0]); q = np.dstack([s, d])
                for i in range(0, self.c.NG - 1, 8):       # strips, each refined as much as it needs
                    t = q[i:i + 9]; du = np.abs(np.diff(t[..., :2], axis=0)).max(); dv = np.abs(np.diff(t[..., :2], axis=1)).max()
                    if t[..., 0].max() < 13 or t[..., 0].min() > 284 or t[..., 1].max() < 13 or t[..., 1].min() > 197: continue
                    f = [min(int(np.ceil(z / (.6 * self.c.PX))), 300) or 1 for z in (du, dv)]
                    for a, k in enumerate(f):
                        n = t.shape[a]; x = np.linspace(0, n - 1, (n - 1) * k + 1); j = np.minimum(x.astype(int), n - 2); w = x - j
                        w = w[:, None, None] if a == 0 else w[None, :, None]; t = np.take(t, j, a) * (1 - w) + np.take(t, j + 1, a) * w
                    p = np.rint((t[..., :2] - self.o) / self.c.PX).astype(int); ok = (p[..., 0] >= 0) & (p[..., 0] < self.nx) & (p[..., 1] >= 0) & (p[..., 1] < self.ny)
                    np.minimum.at(self.Z, (p[..., 1] * self.nx + p[..., 0])[ok], t[..., 2][ok])

    def finish_buffer(self):
        Z = self.Z.reshape(self.ny, self.nx); self.far = ndi.maximum_filter(ndi.grey_closing(Z, 3), 3)

    def show(self, X, front):
        """visible stretches of a material curve, as (page polyline, inside?)"""
        P, r, r0 = self.fall(X); s, d, m = self.view(P); p = np.rint((s - self.o) / self.c.PX).astype(int)
        ins = (p[:, 0] >= 0) & (p[:, 0] < self.nx) & (p[:, 1] >= 0) & (p[:, 1] < self.ny); z = np.full(len(s), 1e6)
        z[ins] = self.far[p[ins, 1], p[ins, 0]]
        ok = front & (d <= z + .02 + .10 * r / r0) & ins & (r > 0) & (np.hypot(s[:, 0] - self.c.HX, s[:, 1] - self.c.HY) > self.c.TIP)
        L = np.r_[0, np.cumsum(np.hypot(*np.diff(s, axis=0).T))]
        for a, b in runs(~ok):                                     # close pinholes of the buffer
            if a > 0 and b < len(ok) and L[b] - L[a - 1] < .6 and front[a:b].all(): ok[a:b] = True
        return s, r, ok, L


def strokes(sc, X, front, minlen=.5):
    s, r, ok, L = sc.show(X, front); out = []
    for a, b in runs(ok):
        if L[b - 1] - L[a] < minlen: continue
        red = r[a:b] < 2
        for i, j in runs(red): out.append((True, s[a + max(i - 1, 0):a + j]))
        for i, j in runs(~red): out.append((False, s[a + max(i - 1, 0):a + j]))
    return out


def hatch(sc, b, ax, sg):
    """lines ruled on one face at rest, equally spaced; carried down by the fall"""
    c = sc.c; tone = c.TONE[ax]
    if not tone: return []
    n = 41; g = np.linspace(-1, 1, n); X = sc.face(b, ax, sg, g[:, None], g[None]); P, r, _ = sc.fall(X)
    front = (sc.facing(X, ax, sg) > 0) & (r > 0.02); s, d, _ = sc.view(P)
    if front.sum() < 6: return []
    su, sv = np.gradient(s, g, axis=0), np.gradient(s, g, axis=1); area = np.abs(su[..., 0] * sv[..., 1] - su[..., 1] * sv[..., 0])
    gap = [area / (np.linalg.norm(sv, axis=-1) + 1e-9), area / (np.linalg.norm(su, axis=-1) + 1e-9)]      # page distance per unit of u, of v
    long = [np.linalg.norm(sv, axis=-1), np.linalg.norm(su, axis=-1)]
    best = []
    for q in gap:
        w = area[front]; o = np.argsort(q[front]); cw = np.cumsum(w[o]) / max(w.sum(), 1e-9); v = q[front][o]
        mid, low = v[np.searchsorted(cw, .5).clip(0, len(v) - 1)], v[np.searchsorted(cw, .06).clip(0, len(v) - 1)]
        best.append(int(min(2 * mid / tone, 2 * low / .55)))
    k = 0 if best[0] >= .55 * best[1] else 1; N = best[k]; out = []
    t = np.linspace(-1, 1, 900)
    prev = {}
    for i in range(1, N):
        a = -1 + 2 * i / N; X = sc.face(b, ax, sg, np.full_like(t, a), t) if k == 0 else sc.face(b, ax, sg, t, np.full_like(t, a))
        for red, q in strokes(sc, X, sc.facing(X, ax, sg) > 0, .8): out.append((red, q))
    return out


def rungs(sc, b, ax, sg):
    """on a cube already reaching r = 0: lines of equal time left, T = sqrt(2)/3 r^1.5, once round the cube.
    Inside the horizon on every face; outside only on the shaded one"""
    c = sc.c; g = np.linspace(-1, 1, 201); X = sc.face(b, ax, sg, g[:, None], g[None]); T = np.linalg.norm(X, axis=-1) ** 1.5 - sc.C
    dT = 2 ** 1.5 / c.STEPS; s, _, _ = sc.view(sc.fall(X)[0]); dt = np.gradient(T, axis=0), np.gradient(T, axis=1)
    e, f = np.gradient(s, axis=0), np.gradient(s, axis=1); J = np.abs(e[..., 0] * f[..., 1] - e[..., 1] * f[..., 0])
    gap = dT * J / (np.linalg.norm(dt[0][..., None] * f - dt[1][..., None] * e, axis=-1) + 1e-9)          # mm on the page between lines
    full = gap; seen = (sc.facing(X, ax, sg) > 0) & (T > 2 ** 1.5); gap = np.percentile(gap[seen], 25) if seen.sum() > 20 else 9
    inn = (sc.facing(X, ax, sg) > 0) & (T > .15 * 2 ** 1.5) & (T < 2 ** 1.5); tight = inn.sum() > 20 and np.percentile(full[inn], 25) < .62
    skip = next((m for m in (1, 2, 4, 8) if m * gap > .85), 0)                          # seen too steeply: every 2nd, 4th, 8th line
    G = contour_generator(g, g, T.T); out = []
    for i in range(1, int(T.max() / dT) + 1):
        if i > c.STEPS and not (c.TONE[ax] and skip): break
        if i > c.STEPS and (i - c.STEPS) % skip or i < c.STEPS and tight and i % 2: continue
        for l in G.lines(i * dT):
            l = np.column_stack([np.interp(np.linspace(0, len(l) - 1, 900), np.arange(len(l)), l[:, k]) for k in (0, 1)])
            X = sc.face(b, ax, sg, l[:, 0], l[:, 1])
            out += [(i <= c.STEPS, q) for _, q in strokes(sc, X, sc.facing(X, ax, sg) > 0, 1.7)]
    return out


def zigzag(lines, gap):
    """neighbouring hatch lines drawn without lifting the pen, when the turn runs along the face's own edge"""
    out = []; cur = None
    for q in lines:
        if cur is not None:
            e = [np.hypot(*(cur[-1] - q[0])), np.hypot(*(cur[-1] - q[-1]))]
            j = int(e[1] < e[0])
            if e[j] < gap: cur = np.vstack([cur, q[::-1] if j else q]); continue
            out.append(cur)
        cur = q
    return out + ([cur] if cur is not None else [])


class Ink:
    """what is drawn so far, as two masks on the page; a line that has merged with a drawn one is not drawn twice"""
    def __init__(self, gap, px=.08):
        self.px, self.gap = px, gap; self.m = [np.zeros((2700, 3800), bool) for _ in (0, 1)]; self.o = []; self.pts = np.zeros((0, 2))
        for R in (gap, .16):
            k = int(R / px) + 1; y, x = np.mgrid[-k:k + 1, -k:k + 1]; g = np.hypot(x, y) * px < R; self.o.append((y[g], x[g]))

    def draw(self, q, longest=2.9, reach=1.6):
        L = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; n = max(int(L[-1] / .1), 2); t = np.linspace(0, L[-1], n); h = L[-1] / (n - 1)
        p = np.column_stack([np.interp(t, L, q[:, i]) for i in (0, 1)]); ij = (p / self.px).astype(int); near, on = (m[ij[:, 1], ij[:, 0]] for m in self.m)
        keep = np.ones(n, bool); bend = {}
        for a, b in runs(near):
            if (b - a) * h <= longest: continue
            k = int(reach / h); f = np.flatnonzero(on[a:a + k]); e = np.flatnonzero(on[max(b - k, 0):b][::-1])      # it runs on until it touches
            if a and not len(f): bend["end", a] = p[min(a + int(1.4 / h), b - 1)]
            if b < n and not len(e): bend["start", b] = p[max(b - int(1.4 / h), a)]
            keep[a + (f[0] + 1 if len(f) else 0) if a else 0:b - (e[0] + 1 if len(e) else 0) if b < n else n] = False
        out = []
        for a, b in runs(keep):
            if (b - a) * h < 1.2: continue
            s = p[a:b]; join = lambda x: self.pts[((self.pts - x) ** 2).sum(1).argmin()][None]      # it leans over and touches the line it merges with
            if ("start", a) in bend: s = np.vstack([join(bend["start", a]), s])
            if ("end", b) in bend: s = np.vstack([s, join(bend["end", b])])
            out.append(s)
        for s in out:
            self.pts = np.vstack([self.pts, s]); c = (s / self.px).astype(int)
            for m, (y, x) in zip(self.m, self.o): m[(c[:, 1:] + y).ravel(), (c[:, :1] + x).ravel()] = True
        return out


def route(L):
    """nearest next stroke, either end first: short pen-up travel"""
    left, at, out = list(L), np.array([15.0, 15.0]), []
    while left:
        e = np.array([[q[0], q[-1]] for q in left]); d = ((e - at) ** 2).sum(-1); i, j = np.unravel_index(d.argmin(), d.shape)
        q = left.pop(i); out.append(q[::-1] if j else q); at = out[-1][-1]
    return out


def build(c):
    sc = Scene(c); sc.finish_buffer(); lay = {k: [] for k in ("edge", "edge_in", "hatch", "hatch_in")}
    t = np.linspace(-1, 1, 3000); g = np.linspace(-1, 1, 161)
    for b in sc.blocks:
        for ax in range(3):                                        # twelve edges, each between two faces
            for p in (-1, 1):
                for q in (-1, 1):
                    X = sc.face(b, ax, 0, np.full_like(t, p), np.full_like(t, q)); X[:, ax] += t * c.HALF * c.CELL
                    f = (sc.facing(X, (ax + 1) % 3, p) > 0) | (sc.facing(X, (ax + 2) % 3, q) > 0)
                    for red, s in strokes(sc, X, f): lay["edge_in" if red else "edge"].append(s)
            for sg in (-1, 1):
                F = sc.facing(sc.face(b, ax, sg, g[:, None], g[None]), ax, sg)
                if F.min() < 0 < F.max():                          # a face that curls away: its own contour
                    for l in contour_generator(g, g, F.T).lines(0.0):
                        l = np.column_stack([np.interp(np.linspace(0, len(l) - 1, 2000), np.arange(len(l)), l[:, i]) for i in (0, 1)])
                        X = sc.face(b, ax, sg, l[:, 0], l[:, 1])
                        for red, s in strokes(sc, X, np.ones(len(X), bool), 1.0): lay["edge_in" if red else "edge"].append(s)
                h = np.abs(b) - c.HALF; reach = np.linalg.norm(np.maximum(h, 0)) < c.SHELL        # part of it is already at r = 0
                H = (rungs if reach else hatch)(sc, b, ax, sg)
                for red in (False, True):
                    lay["hatch_in" if red else "hatch"] += zigzag([s for r, s in H if r == red], 0 if red else 1.5 * c.TONE[ax])
    ink = Ink(c.MERGE); size = lambda q: -np.hypot(*np.diff(q, axis=0).T).sum()
    return sc, {k: [s for q in sorted(lay[k], key=size if k.startswith("edge") else lambda q: 0) for s in ink.draw(q)] for k in ("edge", "edge_in", "hatch", "hatch_in")}


def piece(**kw):
    sc, lay = build(Cfg(**kw)); f = lambda L: [np.column_stack([q[:, 0], -q[:, 1]]) for q in route(L)]
    return {"layers": [("cubes outside the horizon", BLACK, f(lay["edge"])), ("their shaded faces", BLACK, f(lay["hatch"])),
                       ("cubes inside the horizon", RED, f(lay["edge_in"])), ("their shaded faces, inside", RED, f(lay["hatch_in"]))],
            "bounds": (15.0, -195.0, 282.0, -15.0)}
