"""Graph paper r09 / opus-b: "The lattice falls through". See NOTES.md.

A cubic lattice of points at rest far from a Schwarzschild hole (M = 1), some time after it was let go. In rain
(Gullstrand-Painleve) coordinates a slice of constant time T is flat Euclidean space, right through the horizon to r = 0, so a
plain perspective drawing of it is true to scale. Each point falls by dr/dT = -sqrt(2/r):  r^1.5 = r0^1.5 - C.
The scene is ray-cast into a depth buffer, and a line is drawn only where the depth jumps. So every line is the outline of a
rod and ends on another line, on the frame, or by closing on itself."""
import numpy as np
from scipy import ndimage as ndi
from lens import BLACK, RED, runs

CELL, ROD = 7.0, 0.29                       # M: lattice pitch and rod radius before the fall
R0H = 7.0                                   # M: what is now crossing the horizon started here
C = R0H ** 1.5 - 2 ** 1.5
LO, HI = np.array([-8.5, -5.5, -1.5]), np.array([6.5, 6.5, 0.5])        # block in cells: x right, y up, z to the viewer
EYE, AIM = np.array([13.0, 11.0, 20.0]), np.zeros(3)
SCALE, HX, HY = 15.0, 112.0, 116.5          # mm per M at the hole; its page place, mm from top left
FRAME = (15.0, 15.0, 282.0, 195.0); PAD = 2.0
PX = 0.08
WMIN = 0.42                                 # mm: least half width drawn, so the two outlines of a rod never touch
TAIL = 5.0                                  # mm: longest run of a ring beside an outline before the two meet
RINGS = 9.0                                 # spheres of equal fall time drawn between r = 0 and the horizon

DIST = np.linalg.norm(EYE); BACK = EYE / DIST
RIGHT = np.cross([0, 1, 0], BACK); RIGHT /= np.linalg.norm(RIGHT); UP = np.cross(BACK, RIGHT)


def view(P):
    d = DIST - P @ BACK; m = SCALE * DIST / np.maximum(d, 1e-3)
    return np.column_stack([HX + m * (P @ RIGHT), HY - m * (P @ UP)]), d, m      # y down, page mm


def rods():
    for ax in range(3):
        A, B = (ax + 1) % 3, (ax + 2) % 3
        for p in np.arange(LO[A], HI[A] + .1):
            for q in np.arange(LO[B], HI[B] + .1):
                x = np.linspace(LO[ax], HI[ax], 40001) * CELL; P = np.zeros((len(x), 3))
                P[:, ax], P[:, A], P[:, B] = x, p * CELL, q * CELL
                r0 = np.linalg.norm(P, axis=1); k = np.maximum(r0 ** 1.5 - C, 0) ** (2 / 3) / r0
                yield P * k[:, None], k


def buffer():
    nx, ny = int(round((267 + 2 * PAD) / PX)), int(round((180 + 2 * PAD) / PX)); o = np.array([15 - PAD, 15 - PAD])
    Z = np.full(nx * ny, 1e6); W = np.zeros(nx * ny); IN = np.zeros(nx * ny, bool)
    for P, k in rods():
        s, d, m = view(P); r = np.linalg.norm(P, axis=1); w = np.maximum(ROD * k * m, WMIN)
        ok = (k > 0) & (d > 3) & ((r > 2) | (P @ BACK > 0)) & (s[:, 0] > 15 - PAD - w) & (s[:, 0] < 282 + PAD + w) & (s[:, 1] > 15 - PAD - w) & (s[:, 1] < 195 + PAD + w)
        idx = np.flatnonzero(ok)
        if not len(idx): continue
        P, s, d, m, w, r = (a[idx] for a in (P, s, d, m, w, r))
        t = np.r_[0, np.cumsum(np.minimum(np.linalg.norm(np.diff(s, axis=0), axis=1), 1))] / np.minimum(.6, .22 * w.min() + .05)
        t += np.r_[0, np.cumsum(np.abs(np.diff(P @ BACK)))] * 4
        pick = np.unique(np.searchsorted(t, np.arange(0, t[-1], 1.0)))
        for i in pick:
            c = (s[i] - o) / PX; R = w[i] / PX
            x0, x1 = max(int(c[0] - R), 0), min(int(c[0] + R) + 2, nx); y0, y1 = max(int(c[1] - R), 0), min(int(c[1] + R) + 2, ny)
            if x0 >= x1 or y0 >= y1: continue
            gx = np.arange(x0, x1) - c[0]; gy = np.arange(y0, y1)[:, None] - c[1]; q = R * R - gx * gx - gy * gy
            zz = np.where(q > 0, d[i] - np.sqrt(np.maximum(q, 0)) * PX / m[i], 1e9)
            j = (np.arange(y0, y1)[:, None] * nx + np.arange(x0, x1)).ravel(); zz = zz.ravel(); g = zz < Z[j]; j = j[g]
            Z[j] = zz[g]; W[j] = w[i] / m[i]; IN[j] = r[i] < 2
    Z, W, IN = (a.reshape(ny, nx) for a in (Z, W, IN))
    # the ball r = 2: nothing beyond it is seen through it; what is inside it is
    rim = SCALE * DIST * np.tan(np.arcsin(2 / DIST))
    Y, X = np.mgrid[0:ny, 0:nx]; R = np.hypot(X * PX + o[0] - HX, Y * PX + o[1] - HY)
    void = Z > 9e5; far = void.copy()
    void = (R < rim) & (Z > DIST); far |= void; Z[far] = 5e5; Z[void] = 4e5; W[void] = 0; IN[far] = False; IN[void] = True; void = far       # the section through the centre, facing us
    return Z, W, IN, void, rim, o


def label(H, V, shape):
    """regions of pixels not separated by an edge. H: edge between (y,x),(y,x+1); V: between (y,x),(y+1,x)"""
    ny, nx = shape; G = np.zeros((2 * ny - 1, 2 * nx - 1), bool); G[::2, ::2] = True; G[::2, 1::2] = ~H; G[1::2, ::2] = ~V
    return ndi.label(G)[0][::2, ::2]


def edges(Z, W, IN):
    def jump(a, b, wa, wb):
        near = np.where(a < b, wa, wb); return np.abs(a - b) > 0.8 * near + .02
    H = jump(Z[:, :-1], Z[:, 1:], W[:, :-1], W[:, 1:]); V = jump(Z[:-1], Z[1:], W[:-1], W[1:])
    # a region too small or too thin for the pen is given to the neighbour it shares most border with
    for _ in range(3):
        L = label(H, V, Z.shape); n = L.max() + 1; area = np.bincount(L.ravel(), minlength=n) * PX * PX
        pad = np.zeros((L.shape[0], L.shape[1]), bool); pad[:, :-1] |= H; pad[:, 1:] |= H; pad[:-1] |= V; pad[1:] |= V
        pad[0] = pad[-1] = True; pad[:, 0] = pad[:, -1] = True
        fat = ndi.maximum(ndi.distance_transform_edt(~pad), L, np.arange(n)) * PX
        small = (area < 2.5) | (fat < .33)
        if not small[1:].any(): break
        a = np.r_[L[:, :-1][H], L[:-1][V]]; b = np.r_[L[:, 1:][H], L[1:][V]]
        best = {}
        for u, v in ((a, b), (b, a)):
            g = small[u] & (u != v); key, cnt = np.unique(np.column_stack([u[g], v[g]]), axis=0, return_counts=True)
            for (i, j), c in zip(key, cnt): best.setdefault(i, {}); best[i][j] = best[i].get(j, 0) + c
        to = np.arange(n)
        for i, dct in best.items():
            j = max(dct, key=lambda j: dct[j] + (0 if small[j] else 1e-3)); 
            if to[j] != i: to[i] = j
        M = to[L]; H &= M[:, :-1] != M[:, 1:]; V &= M[:-1] != M[1:]
    return H, V


def trace(H, V, Z, IN, o):
    """the edge set as smooth polylines: chains between junctions, joined straight through at each junction"""
    ny, nx = Z.shape; w = nx + 1
    def tint(y, x, v, u):                    # the pen follows what the nearer side is; the rim of the ball is red all round
        a, b = Z[y, x], Z[v, u]; return np.where(a < b, IN[y, x], IN[v, u]) | ((np.minimum(a, b) > DIST) & ((a == 4e5) | (b == 4e5)))
    y, x = np.nonzero(H); a1, b1 = y * w + x + 1, (y + 1) * w + x + 1; c1 = tint(y, x, y, x + 1)
    y, x = np.nonzero(V); a2, b2 = (y + 1) * w + x, (y + 1) * w + x + 1; c2 = tint(y, x, y + 1, x)
    a, b, c = np.r_[a1, a2], np.r_[b1, b2], np.r_[c1, c2]; adj = {}
    for e, (i, j) in enumerate(zip(a.tolist(), b.tolist())): adj.setdefault(i, []).append((j, e)); adj.setdefault(j, []).append((i, e))
    col = c.tolist(); used = np.zeros(len(a), bool); chains = []
    def walk(n, j, e):
        p, cs = [n], []
        while True:
            used[e] = True; p.append(j); cs.append(col[e])
            nxt = adj[j]
            if len(nxt) != 2: break
            k = nxt[0] if nxt[1][1] == e else nxt[1]
            if used[k[1]]: break
            j, e = k
        return p, cs
    for n, l in adj.items():
        if len(l) != 2:
            for j, e in l:
                if not used[e]: chains.append(walk(n, j, e))
    for n, l in adj.items():
        for j, e in l:
            if not used[e]: chains.append(walk(n, j, e))
    xy = lambda p: np.column_stack([np.array(p) % w, np.array(p) // w]) * PX + o - PX / 2
    ch = [[p[0], p[-1], xy(p), np.array(cs)] for p, cs in chains]
    # join the straightest pair at each junction
    ends = {}
    for k, (s, t, q, _) in enumerate(ch):
        if s == t: continue
        for side, n in ((0, s), (1, t)):
            r = q if side == 0 else q[::-1]; m = min(len(r) - 1, 14); v = r[m] - r[0]; ends.setdefault(n, []).append((k, side, v / (np.hypot(*v) + 1e-9)))
    link = {}
    for n, l in ends.items():
        pairs = sorted((float(u[2] @ v[2]), i, j) for i, u in enumerate(l) for j, v in enumerate(l) if i < j); taken = set()
        for cs, i, j in pairs:
            if cs < -.5 and i not in taken and j not in taken and l[i][0] != l[j][0]:
                taken |= {i, j}; link[l[i][:2]] = l[j][:2]; link[l[j][:2]] = l[i][:2]
    done, out = set(), []
    def run(k, side):
        Q, K = [], []
        while k not in done:
            done.add(k); q, cs = ch[k][2:]
            if side: q, cs = q[::-1], cs[::-1]
            Q.append(q if not Q else q[1:]); K.append(cs); nxt = link.get((k, 1 - side))
            if nxt is None: break
            k, side = nxt
        return np.vstack(Q), np.concatenate(K)
    for k in range(len(ch)):
        for side in (0, 1):
            if (k, side) not in link and k not in done: out.append(run(k, side))
    for k in range(len(ch)):
        if k not in done: out.append(run(k, 0))
    return [(smooth(q), cs) for q, cs in out]


def smooth(q, sig=.35):
    s = sig / PX; n = int(3 * s); closed = np.hypot(*(q[0] - q[-1])) < 1e-6
    if len(q) < 4: return q
    if closed: e = np.vstack([q[:-1]] * 1); e = np.column_stack([ndi.gaussian_filter1d(e[:, i], s, mode="wrap") for i in (0, 1)]); return np.vstack([e, e[:1]])
    e = np.vstack([2 * q[0] - q[1:n + 1][::-1], q, 2 * q[-1] - q[-n - 1:-1][::-1]])
    m = min(n, len(q) - 1); e = np.column_stack([ndi.gaussian_filter1d(e[:, i], s) for i in (0, 1)]); return e[m:m + len(q)]


def serpent(rows, clear, reach=2.6):
    """Neighbouring arcs of one gap are drawn there and back without lifting the pen; the turn lies along the rod's outline."""
    size = lambda p: np.hypot(*np.diff(p, axis=0).T).sum(); done, open_ = [], []
    for row in rows:
        left, nxt = [p for p in row if size(p) > 4], []; done += [p for p in row if size(p) <= 4]
        for q in open_:
            best = None
            for k, p in enumerate(left):
                for p2 in (p, p[::-1]):
                    d = np.hypot(*(p2[0] - q[-1]))
                    if d < reach and (best is None or d < best[0]) and clear(q[-1], p2[0]): best = (d, k, p2)
            if best: left.pop(best[1]); nxt.append(np.vstack([q, best[2]]))
            else: done.append(q)
        open_ = nxt + left
    return done + open_


def order(S):
    """nearest next stroke, either way round: short pen-up travel"""
    S = list(S); out, at = [], np.zeros(2)
    A, B, live = np.array([q[0] for q in S]), np.array([q[-1] for q in S]), np.ones(len(S), bool)
    for _ in S:
        a, b = (np.where(live, np.hypot(*(E - at).T), np.inf) for E in (A, B)); back = b.min() < a.min(); k = int((b if back else a).argmin())
        q = S[k][::-1] if back else S[k]; live[k] = False; out.append(q); at = q[-1]
    return out


def flip(q): return np.column_stack([q[:, 0], 210 - q[:, 1]])


def piece():
    from lens import split
    Z, W, IN, void, rim, o = buffer(); H, V = edges(Z, W, IN); black, red = [], []
    for q, cs in trace(H, V, Z, IN, o):
        cut = np.flatnonzero(np.diff(cs.astype(int))) + 1
        for a, b in zip(np.r_[0, cut], np.r_[cut, len(cs)]): (red if cs[a] else black).append(q[a:b + 1])
    # inside: spheres from which the fall to r = 0 still takes 1/n, 2/n ... of the time it takes from the horizon
    t = np.linspace(0, 2 * np.pi, 6000); gap = np.pad(void, 1)      # beyond the sheet counts as an edge
    gap = ndi.distance_transform_edt(gap)[1:-1, 1:-1] * PX; ticks = {BLACK: [], RED: []}
    for j in np.r_[np.arange(1 / 3, RINGS - .1, 1 / 3), np.arange(RINGS + 1, RINGS * (320 / SCALE / 2) ** 1.5)]:
        r = SCALE * 2 * (j / RINGS) ** (2 / 3); q = np.column_stack([HX + r * np.cos(t), HY + r * np.sin(t)])
        i = np.rint((q - o) / PX).astype(int); g = ((i >= 0) & (i < gap.shape[::-1])).all(1); i[~g] = 0
        e = np.where(g, gap[i[:, 1], i[:, 0]], 0); f = FRAME
        ok = (e > 0) & (q[:, 0] >= f[0]) & (q[:, 0] <= f[2]) & (q[:, 1] >= f[1]) & (q[:, 1] <= f[3])
        if not ok.all(): k = int(np.argmin(ok)); q, ok, e = (np.roll(a[:-1], -k, 0) for a in (q, ok, e))        # start each ring at a cut
        step = r * t[1]; row = []
        for x, y in runs(ok):
            wide = np.flatnonzero(e[x:y] > .45)
            if not len(wide): continue
            if not ok.all():                 # a ring meets an outline squarely, or stops where it would run along it
                head, tail = wide[0], y - x - 1 - wide[-1]
                x, y = x + head * (head * step > TAIL), y - tail * (tail * step > TAIL)
            if (y - x) * step > 1.6: row.append(q[x:y])
        ticks[RED if r < rim else BLACK].append(row)
    inside = lambda a: min(a[0] - f[0], f[2] - a[0], a[1] - f[1], f[3] - a[1]) > .3
    clear = lambda a, b: inside(a) and inside(b) and all(gap[tuple(np.rint((a + (b - a) * u - o) / PX).astype(int)[::-1])] > 0 for u in np.linspace(.1, .9, 9))
    for S, rows in ((black, ticks[BLACK]), (red, ticks[RED])): S += serpent(rows, clear)
    f = FRAME; out = []
    for S in (black, red):
        T = []
        for q in S:
            T += split(q, (q[:, 0] >= f[0]) & (q[:, 0] <= f[2]) & (q[:, 1] >= f[1]) & (q[:, 1] <= f[3]))
        out.append([flip(q) for q in order([q for q in T if np.hypot(*np.diff(q, axis=0).T).sum() > .8])])
    print(len(out[0]), len(out[1]))
    return {"layers": [("lattice of space", BLACK, out[0]), ("inside the horizon", RED, out[1])], "bounds": f}
