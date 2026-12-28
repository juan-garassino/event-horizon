"""The falling lattice as exact curves. Topology (what hides what) from one ray-cast buffer, geometry from the bars themselves.

A cubic lattice at rest far from a Schwarzschild hole (M = 1), some time after it was let go. In rain (Gullstrand-Painleve)
coordinates a slice of constant time is flat Euclidean space, through the horizon and down to r = 0, so a plain perspective drawing
of it is true to scale. Each point falls by dr/dT = -sqrt(2/r):  r^1.5 = r0^1.5 - C.  Page mm, y down."""
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree


class Cfg:
    CELL, ROD = 7.79, 0.323                     # M: lattice pitch and rod radius before the fall
    OFF = (0.484, 0.461, 0.521)                 # where the hole sits in its cell
    R0H = 8.69                                  # M: what is now crossing the horizon started here
    EYE = (14.614, 15.742, 23.310)
    SPAN = ((-9, 7), (-7, 7), (-1, 0))          # lattice block in cells: x right, y up, z to the viewer (two walls, one cell apart)
    SCALE, HX, HY = 15.0, 104.2, 114.6          # mm per M at the hole; its page place, mm from top left
    FRAME, PAD, PX = (15.0, 15.0, 282.0, 195.0), 2.0, 0.07
    ONE = 0.16                                  # mm: where a bar's half width falls to this, its two outlines become one line
    STEP = 0.05                                 # mm: sampling of the exact curves

    def __init__(self, **kw):
        for k, v in kw.items(): setattr(self, k, v)
        self.C = self.R0H ** 1.5 - 2 ** 1.5; self.R0S = self.C ** (2 / 3); E = np.array(self.EYE, float)
        self.DIST = np.linalg.norm(E); self.BACK = E / self.DIST; R = np.cross([0, 1, 0], self.BACK); self.RIGHT = R / np.linalg.norm(R)
        self.UP = np.cross(self.BACK, self.RIGHT); self.RIM = 2 * self.SCALE; f = self.FRAME
        self.ORG = np.array([f[0] - self.PAD, f[1] - self.PAD]); self.HOLE = np.array([self.HX, self.HY])

    def view(self, P):
        d = self.DIST - P @ self.BACK; m = self.SCALE * self.DIST / np.maximum(d, 1e-3)
        return np.column_stack([self.HX + m * (P @ self.RIGHT), self.HY - m * (P @ self.UP)]), d, m


class Arm:
    pass


def arms(g):
    """Every continuous stretch of bar that touches the page; a bar that has partly fallen in is two arms, each ending at r = 0."""
    grid = [np.arange(a, b + 1) + o for (a, b), o in zip(g.SPAN, g.OFF)]; out = []; f = g.FRAME
    for ax in range(3):
        A, B = (ax + 1) % 3, (ax + 2) % 3; lo, hi = grid[ax][0] * g.CELL, grid[ax][-1] * g.CELL
        for p in grid[A]:
            for q in grid[B]:
                h2 = (p * p + q * q) * g.CELL ** 2; e = g.R0S ** 2 - h2
                parts = [(lo, -np.sqrt(e), 1), (np.sqrt(e), hi, 0)] if e > 0 else [(lo, hi, None)]       # which end lies at r = 0
                def fall(x):
                    P = np.zeros((len(x), 3)); P[:, ax], P[:, A], P[:, B] = x, p * g.CELL, q * g.CELL
                    r0 = np.linalg.norm(P, axis=1); k = np.maximum(r0 ** 1.5 - g.C, 0) ** (2 / 3) / r0; return P * k[:, None], k
                for x0, x1, end in parts:
                    if x1 <= x0: continue
                    x = np.linspace(x0, x1, 8001)
                    if end is not None: t = np.geomspace(1e-9, .5, 900); x = np.sort(np.r_[x, x1 - t if end == 1 else x0 + t])
                    P, _ = fall(x); s, d, m = g.view(P); w = g.ROD * m
                    ok = (d > 3) & (s[:, 0] > f[0] - 6 - w) & (s[:, 0] < f[2] + 6 + w) & (s[:, 1] > f[1] - 6 - w) & (s[:, 1] < f[3] + 6 + w)
                    i = np.flatnonzero(ok)
                    if len(i) < 2: continue
                    i, j = max(i[0] - 1, 0), min(i[-1] + 2, len(x)); x, s, d = x[i:j], s[i:j], d[i:j]
                    if (d <= 1).any(): x, s, d = (a[d > 1] for a in (x, s, d))
                    t = np.r_[0, np.cumsum(np.hypot(*np.diff(s, axis=0).T) + .35 * np.abs(np.diff(d)))]; keep = np.r_[True, np.diff(t) > 1e-12]
                    x = np.interp(np.linspace(0, t[-1], int(t[-1] / g.STEP) + 2), t[keep], x[keep]); P, k = fall(x); a = Arm()
                    if end == 1: x, P, k = x[::-1], P[::-1], k[::-1]                             # an arm always runs from r = 0 outward
                    a.s, a.d, a.m = g.view(P); a.r = np.linalg.norm(P, axis=1); a.w = g.ROD * k * a.m; a.key = (ax, p, q, end); a.front = P[len(P) // 2] @ g.BACK > 0
                    a.ax, a.q = ax, q; a.wall = None if ax == 2 else int(round((q if ax == 0 else p) - g.OFF[2])); a.falls = end is not None; a.tip = 0; a.P = P
                    if a.falls:
                        s_ = np.hypot(*(a.s - g.HOLE).T); i = int(np.argmax(a.w > g.ONE)); a.tip = float(np.clip(s_[i], 2.6, 5.2)); join = 2.6 * a.tip
                        z = np.clip((join - s_) / (join - a.tip), 0, 1); a.w = a.w * (1 - z * z); j = int(np.argmax(s_ > a.tip)); a.w[:j] = 0; a.i = j
                        a.polar = np.degrees(np.arctan2(*(a.s[j] - g.HOLE)[::-1]))
                    out.append(a)
    for n, a in enumerate(out): a.n = n; a.sides = envelope(a)
    return out


def envelope(a):
    """the two sides of a bar: the envelope of its circles on the page"""
    ds = np.gradient(a.s, axis=0); L = np.hypot(*ds.T) + 1e-9; t = ds / L[:, None]; n = np.column_stack([-t[:, 1], t[:, 0]])
    dw = np.clip(np.gradient(a.w) / L, -.98, .98)
    return [a.s + a.w[:, None] * (-dw[:, None] * t + sg * np.sqrt(1 - dw ** 2)[:, None] * n) for sg in (1, -1)]


def buffer(g, A):
    PX = g.PX; f = g.FRAME; nx, ny = int(round((f[2] - f[0] + 2 * g.PAD) / PX)), int(round((f[3] - f[1] + 2 * g.PAD) / PX))
    Z = np.full(nx * ny, 1e6); W = np.zeros(nx * ny); I = np.full(nx * ny, -1)
    for a in A:
        s, d, m, w = a.s, a.d, a.m, a.w
        page = (w > .06) & (d > 3) & (s[:, 0] > g.ORG[0] - w) & (s[:, 0] < f[2] + g.PAD + w) & (s[:, 1] > g.ORG[1] - w) & (s[:, 1] < f[3] + g.PAD + w); idx = np.flatnonzero(page)
        if not len(idx): continue
        s, d, m, w = (v[idx] for v in (s, d, m, w))
        t = np.cumsum(np.r_[0, np.minimum(np.linalg.norm(np.diff(s, axis=0), axis=1), 1)] / np.minimum(.6, .2 * w)); t += np.r_[0, np.cumsum(np.minimum(np.abs(np.diff(d)), 1))] * 4
        for i in np.unique(np.searchsorted(t, np.arange(0, t[-1], 1.0))):
            c = (s[i] - g.ORG) / PX; R = w[i] / PX
            x0, x1 = max(int(c[0] - R), 0), min(int(c[0] + R) + 2, nx); y0, y1 = max(int(c[1] - R), 0), min(int(c[1] + R) + 2, ny)
            if x0 >= x1 or y0 >= y1: continue
            gx = np.arange(x0, x1) - c[0]; gy = np.arange(y0, y1)[:, None] - c[1]; q = R * R - gx * gx - gy * gy
            zz = np.where(q > 0, d[i] - np.sqrt(np.maximum(q, 0)) * PX / m[i], 1e9)
            j = (np.arange(y0, y1)[:, None] * nx + np.arange(x0, x1)).ravel(); zz = zz.ravel(); b = zz < Z[j]; j = j[b]
            Z[j] = zz[b]; W[j] = w[i] / m[i]; I[j] = a.n
    return Z.reshape(ny, nx), W.reshape(ny, nx), I.reshape(ny, nx)


def label(H, V, shape):
    """regions of pixels not separated by an edge. H: edge between (y,x),(y,x+1); V: between (y,x),(y+1,x)"""
    ny, nx = shape; G = np.zeros((2 * ny - 1, 2 * nx - 1), bool); G[::2, ::2] = True; G[::2, 1::2] = ~H; G[1::2, ::2] = ~V
    return ndi.label(G)[0][::2, ::2]


def edges(g, Z, W, area_min=6, fat_min=.6, cls=None):
    """depth jumps; a cell too small or too thin for the pen is given to the neighbour it shares most border with"""
    PX, PAD, f = g.PX, g.PAD, g.FRAME
    def jump(a, b, wa, wb): near = np.where(a < b, wa, wb); return np.abs(a - b) > 0.8 * near + .02
    bg = Z > 9e5; y, x = np.mgrid[:Z.shape[0], :Z.shape[1]] * PX; page = (x >= PAD) & (x <= f[2] - f[0] + PAD) & (y >= PAD) & (y <= f[3] - f[1] + PAD)
    H = jump(Z[:, :-1], Z[:, 1:], W[:, :-1], W[:, 1:]); V = jump(Z[:-1], Z[1:], W[:-1], W[1:]); lost = []
    if cls is not None: H |= cls[:, :-1] != cls[:, 1:]; V |= cls[:-1] != cls[1:]
    for _ in range(4):
        L = label(H, V, Z.shape); n = L.max() + 1; area = np.bincount(L.ravel(), page.ravel(), n) * PX * PX
        pad = ~page; pad[:, :-1] |= H; pad[:, 1:] |= H; pad[:-1] |= V; pad[1:] |= V
        fat = ndi.maximum(ndi.distance_transform_edt(~pad), L, np.arange(n)) * PX; ground = np.zeros(n, bool); ground[L.ravel()] = bg.ravel()
        small = (area < area_min) | (fat < fat_min); small[0] = False
        if not small.any(): break
        for i in np.flatnonzero(small & (area > .3)): c = np.argwhere(L == i).mean(0) * PX; lost.append((round(c[1] + g.ORG[0], 1), round(c[0] + g.ORG[1], 1), round(float(area[i]), 1)))
        a = np.r_[L[:, :-1][H], L[:-1][V]]; b = np.r_[L[:, 1:][H], L[1:][V]]; best = {}
        for u, v in ((a, b), (b, a)):
            k = small[u] & (u != v); key, cnt = np.unique(np.column_stack([u[k], v[k]]), axis=0, return_counts=True)
            for (i, j), c in zip(key.tolist(), cnt.tolist()): best.setdefault(i, {}); best[i][j] = best[i].get(j, 0) + c
        to = np.arange(n)
        for i, dct in best.items():
            j = max(dct, key=lambda j: dct[j] - (1e6 if small[j] else 0))
            if to[j] != i: to[i] = j
        M = to[L]; bg = ground[M]; H &= M[:, :-1] != M[:, 1:]; V &= M[:-1] != M[1:]
    return H, V, bg, lost


# ---- from pixels to exact curves -------------------------------------------------------------------------------------------------

def near(P, q, i, reach):
    """samples of polyline P within `reach` of index i"""
    a, b = max(i - reach, 0), min(i + reach + 1, len(P)); return a, P[a:b]


def meet(P, i, Q, j, reach):
    """where curve P near its sample i crosses curve Q near its sample j: (index on P, index on Q, point) or None"""
    a, p = near(P, None, i, reach); b, q = near(Q, None, j, reach)
    d, k = cKDTree(q).query(p); hit = np.flatnonzero(d < .055)
    if not len(hit): return None
    c = hit[np.argmin(np.abs(hit + a - i))]                          # of all close passes the one nearest to the pixel corner
    while 0 < c < len(d) - 1 and (d[c - 1] < d[c] or d[c + 1] < d[c]): c = c - 1 if d[c - 1] < d[c + 1] else c + 1
    return c + a, k[c] + b, (p[c] + q[k[c]]) / 2


def outlines(g, A, Z, I, H, V):
    """The edge set as strokes. Every pixel edge belongs to the outline of the bar in front of it; the stroke is that outline's own curve,
    from crossing to crossing. Returns a list of runs (arm number, side, first and last sample, first and last point)."""
    PX = g.PX; ny, nx = Z.shape; w = nx + 1
    y, x = np.nonzero(H); a1, b1 = y * w + x + 1, (y + 1) * w + x + 1; o1 = np.where(Z[y, x] < Z[y, x + 1], I[y, x], I[y, x + 1])
    m1 = np.column_stack([x + 1, y + .5])
    y, x = np.nonzero(V); a2, b2 = (y + 1) * w + x, (y + 1) * w + x + 1; o2 = np.where(Z[y, x] < Z[y + 1, x], I[y, x], I[y + 1, x])
    m2 = np.column_stack([x + .5, y + 1])
    a, b, own, mid = np.r_[a1, a2], np.r_[b1, b2], np.r_[o1, o2], np.vstack([m1, m2]) * PX + g.ORG - PX / 2
    side, at, dist = np.zeros(len(a), int), np.zeros(len(a), int), np.full(len(a), 9.)
    for n in np.unique(own):
        e = np.flatnonzero(own == n)
        for s in (0, 1):
            d, k = cKDTree(A[n].sides[s]).query(mid[e]); c = d < dist[e]; dist[e[c]], at[e[c]], side[e[c]] = d[c], k[c], s
    curve = np.where(dist < .3, own * 2 + side, -1); adj = {}
    for e, (i, j) in enumerate(zip(a.tolist(), b.tolist())): adj.setdefault(i, []).append((j, e)); adj.setdefault(j, []).append((i, e))
    used = np.zeros(len(a), bool); chains = []
    def walk(n, j, e):
        p, E = [n], []
        while True:
            used[e] = True; p.append(j); E.append(e); nxt = adj[j]
            if len(nxt) != 2: break
            k = nxt[0] if nxt[1][1] == e else nxt[1]
            if used[k[1]]: break
            j, e = k
        return p[0], p[-1], E
    for n, l in adj.items():
        if len(l) != 2:
            for j, e in l:
                if not used[e]: chains.append(walk(n, j, e))
    for n, l in adj.items():
        for j, e in l:
            if not used[e]: chains.append(walk(n, j, e))
    R = []                                                             # runs: [curve, i, j, point i, point j, node i, node j]
    for n0, n1, E in chains:
        E = np.array(E); c = curve[E].copy(); cuts = np.r_[0, np.flatnonzero(np.diff(c)) + 1, len(c)]
        parts = [[c[i], i, j] for i, j in zip(cuts[:-1], cuts[1:])]
        while len(parts) > 1:                                          # flickers shorter than 0.6 mm go to the longer neighbour
            L = [(j - i) + (1e6 if False else 0) for _, i, j in parts]; k = int(np.argmin([l if parts[q][0] >= 0 else l * .4 for q, l in enumerate(L)]))
            if L[k] * PX * .8 > .6 and parts[k][0] >= 0: break
            if L[k] * PX * .8 > 2.5: break
            q = k - 1 if k == len(parts) - 1 or (k > 0 and L[k - 1] > L[k + 1]) else k + 1
            lo, hi = min(k, q), max(k, q); parts[lo] = [parts[q][0], parts[lo][1], parts[hi][2]]; del parts[hi]
            z = 0
            while z < len(parts) - 1:
                if parts[z][0] == parts[z + 1][0]: parts[z][2] = parts[z + 1][2]; del parts[z + 1]
                else: z += 1
        seg = []
        for c_, i, j in parts:
            e = E[i:j]; e = e[curve[e] == c_] if c_ >= 0 else e
            if c_ < 0 or not len(e): seg.append([-1, mid[E[i:j]], 0, None, None]); continue
            seg.append([int(c_), int(at[e[0]]), int(at[e[-1]]), None, None])
        for k, sgm in enumerate(seg): sgm += [("n", n0) if k == 0 else ("c", len(R) + k - 1), ("n", n1) if k == len(seg) - 1 else ("c", len(R) + k + 1)]
        R += seg
    return R, adj, w


def assemble(g, A, R, w, reach=1.6):
    """Strokes (x, y, r): the runs closed on each other. at a corner both end on the crossing of their two curves; at a T the ending curve runs up to the one that passes."""
    P = lambda c: A[c // 2].sides[c % 2]; n = int(reach / g.STEP); at = {}
    for k, r in enumerate(R):
        for e in (0, 1):
            t = r[5 + e]
            if t[0] == "n": at.setdefault(t[1], []).append((k, e))
    def tangent(k, e):
        c, i, j = R[k][:3]
        if c < 0: q = R[k][1]; v = (q[0] - q[min(8, len(q) - 1)]) if e == 0 else (q[-1] - q[max(-9, -len(q))]); return -v / (np.hypot(*v) + 1e-9)
        q = P(c); z = i if e == 0 else j; o = j if e == 0 else i; z2 = z + int(np.sign(o - z)) * min(10, abs(o - z)); v = q[z2] - q[z]; return v / (np.hypot(*v) + 1e-9)
    join = {}
    for node, l in at.items():
        for x in range(len(l)):                                        # the same curve on both sides of a T passes through
            for y in range(x + 1, len(l)):
                if R[l[x][0]][0] == R[l[y][0]][0] >= 0 and l[x] not in join and l[y] not in join and l[x][0] != l[y][0] and tangent(*l[x]) @ tangent(*l[y]) < 0: join[l[x]] = l[y]; join[l[y]] = l[x]
    def end(k, e, other):
        """put end e of run k on the crossing with run `other` (nearest crossing to the pixel corner)"""
        c = R[k][0]; o = R[other][0]
        if c < 0: return
        i = R[k][1 + e]; q = P(c)[i]
        if o < 0: z = R[other][1]; R[k][3 + e] = z[np.argmin(np.hypot(*(z - q).T))]; return
        Q = P(o); j = int(np.argmin(np.hypot(*(Q - q).T))); m = meet(P(c), i, Q, j, n)
        if m is None: return False
        R[k][1 + e], _, R[k][3 + e] = int(m[0]), 0, m[2]; return True
    for k, r in enumerate(R):
        for e in (0, 1):
            t = r[5 + e]
            if t[0] == "c":
                o = t[1]
                if R[k][3 + e] is not None or e == 0: continue
                if R[k][0] < 0 or R[o][0] < 0:
                    a, b = (k, 1), (o, 0)
                    for (u, eu), (v, ev) in ((a, b), (b, a)):
                        if R[u][0] >= 0: q = P(R[u][0])[R[u][1 + eu]]; R[v][3 + ev] = q; R[u][3 + eu] = q
                    continue
                i, j = R[k][2], R[o][1]; m = meet(P(R[k][0]), i, P(R[o][0]), j, n)
                if m: R[k][2], R[o][1] = int(m[0]), int(m[1]); R[k][4] = m[2]; R[o][3] = m[2]
                else: q = (P(R[k][0])[i] + P(R[o][0])[j]) / 2; R[k][4] = q; R[o][3] = q
            elif (k, e) not in join:
                best = None
                for (o, eo) in at[t[1]]:
                    if o == k or R[o][0] == R[k][0]: continue
                    if (o, eo) in join or best is None: best = o
                if best is not None: end(k, e, best)
    # follow the joins and the corners: one list of polylines per curve stretch, then strokes cut at sharp corners
    def line(k):
        c, i, j, p, q = R[k][:5]
        if c < 0:
            z = ndi.gaussian_filter1d(i, 4, axis=0, mode="nearest"); z = np.vstack(([p] if p is not None else []) + [z] + ([q] if q is not None else []))
            return np.column_stack([z, np.full(len(z), 99.)])
        z = np.column_stack([P(c), A[c // 2].r]); z = (z[i:j + 1] if j >= i else z[j:i + 1][::-1]).copy()
        if p is not None: z[0, :2] = p
        if q is not None: z[-1, :2] = q
        return z
    nxt = lambda k, e: join.get((k, e)) or ((R[k][5 + e][1], 1 - e) if R[k][5 + e][0] == "c" else None)
    done, out = set(), []
    def follow(k, e):                                                  # enter run k at end e, leave at the other
        q = []
        while k not in done:
            done.add(k); z = line(k); q.append((k, z if e == 0 else z[::-1])); t = nxt(k, 1 - e)
            if t is None: break
            k, e = t
        return q
    starts = [(k, e) for k in range(len(R)) for e in (0, 1) if nxt(k, e) is None] + [(k, 0) for k in range(len(R))]
    for k, e in starts:
        if k not in done: out.append(follow(k, e))
    strokes = []
    for q in out:
        cur = q[0][1]
        for (_, a), (_, b) in zip(q[:-1], q[1:]):
            if len(b) < 2: continue
            if len(cur) > 1:
                u, v = (cur[-1] - cur[max(-7, -len(cur))])[:2], (b[min(6, len(b) - 1)] - b[0])[:2]; cs = u @ v / (np.hypot(*u) * np.hypot(*v) + 1e-9)
                if cs > .93: cur = np.vstack([cur, b[1:] if np.hypot(*(cur[-1] - b[0])[:2]) < .02 else b]); continue
            strokes.append(cur); cur = b
        strokes.append(cur)
    return [s for s in strokes if len(s) > 1]


def size(p): return float(np.hypot(*np.diff(p[:, :2], axis=0).T).sum())


def dense(q, step=.04):
    q = q[:, :2]; d = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; t = np.linspace(0, d[-1], max(int(d[-1] / step) + 1, 2))
    return np.column_stack([np.interp(t, d, q[:, 0]), np.interp(t, d, q[:, 1])])


def clip(q, F):
    """the parts of q inside the frame, ends exactly on it"""
    f = np.minimum.reduce([q[:, 0] - F[0], F[2] - q[:, 0], q[:, 1] - F[1], F[3] - q[:, 1]]) - 1e-3; return cut(q, f)


def cut(q, f):
    """the parts of polyline q where f > 0, ends placed on f = 0"""
    out = []; ok = f > 0; idx = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    for i, j in zip(idx[::2], idx[1::2]):
        z = [q[i:j]]
        if i: a = f[i - 1] / (f[i - 1] - f[i]); z.insert(0, (q[i - 1] + a * (q[i] - q[i - 1]))[None])
        if j < len(q): a = f[j - 1] / (f[j - 1] - f[j]); z.append((q[j - 1] + a * (q[j] - q[j - 1]))[None])
        z = np.vstack(z)
        if len(z) > 1: out.append(z)
    return out


def star(g, A, pen=.24):
    """The last stretch of every arm that falls in: its axis as one line from the point where its outlines meet toward r = 0. It goes on until its
    ink touches the line beside it; from there the two are one line."""
    L = sorted([a for a in A if a.falls], key=lambda a: a.d[a.i]); out = []; pts = None
    for a in L:
        q = dense(np.vstack([g.HOLE, a.s[1:a.i + 1]]), .02)[::-1]                      # from the tip inward
        if pts is not None:
            d = cKDTree(pts).query(q)[0]; k = np.flatnonzero(d < pen)
            if len(k): q = q[:max(k[0], 2)]
        out.append((a, q)); pts = q if pts is None else np.vstack([pts, q])
    return out


def order(S):
    """nearest next stroke, either way round: short pen-up travel"""
    S = list(S); out, at = [], np.zeros(2)
    if not S: return out
    A, B, live = np.array([q[0] for q in S]), np.array([q[-1] for q in S]), np.ones(len(S), bool)
    for _ in S:
        a, b = (np.where(live, np.hypot(*(E - at).T), np.inf) for E in (A, B)); back = b.min() < a.min(); k = int((b if back else a).argmin())
        q = S[k][::-1] if back else S[k]; live[k] = False; out.append(q); at = q[-1]
    return out
