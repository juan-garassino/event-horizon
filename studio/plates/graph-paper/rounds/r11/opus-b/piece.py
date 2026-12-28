"""Graph paper r11 / opus-b: "Sixteen arms", finished. From r10 / opus-b. See NOTES.md; the numbers are checked in check_physics.py.

A cubic lattice at rest far from a Schwarzschild hole (M = 1), some time after it was let go. In rain (Gullstrand-Painleve)
coordinates a slice of constant time is flat Euclidean space, through the horizon and down to r = 0, so a plain perspective drawing
of it is true to scale. Each point falls by dr/dT = -sqrt(2/r):  r^1.5 = r0^1.5 - C.
The lattice is bare paper. The tone behind it is the fall: outside, one black arc for every 0.01 c of falling speed; inside, one
red ring for every 1/24 of the time that is left. A bar's own outline turns red where that bar crosses r = 2M in space. Outlines are the depth jumps of one ray-cast buffer, so every line ends on
another line, on the frame, or at r = 0."""
import numpy as np
from scipy import ndimage as ndi
from lens import BLACK, RED, runs, split

CELL, ROD = 7.79, 0.323                    # M: lattice pitch and rod radius before the fall
OFF = np.array([0.484, 0.461, 0.521])       # where the hole sits in its cell
R0H = 8.69                                 # M: what is now crossing the horizon started here
C = R0H ** 1.5 - 2 ** 1.5
EYE = np.array([14.614, 15.742, 23.310])
SPAN = ((-9, 7), (-7, 7), (-1, 0))          # lattice block in cells: x right, y up, z to the viewer (two walls, one cell apart)
SCALE, HX, HY = 15.0, 104.2, 113.2          # mm per M at the hole; its page place, mm from top left
FRAME = (15.0, 15.0, 282.0, 195.0); PAD = 2.0
PX = 0.07
DV = 0.01                                   # c: step of falling speed between black arcs
RINGS, FIRST = 24, 2                             # red rings between r = 0 and the horizon, equal steps of time left; the last step is left open
TIP, OPEN = 3.6, 0.14                       # mm, slope: near r = 0 the two outlines of an arm meet here, on its axis, and go on as one line
CORE = 9.0                                  # mm: inside this the arms are drawn from their equation, not traced from the buffer
TOUCH = 0.19                                # mm: a packed arc stops this far from the outline's centre line: 0.3 mm ink still overlaps, without a pile-up
EYE_R = 0.95                                # mm: 16 pen widths side by side fill this circle; every arm stops on it

DIST = np.linalg.norm(EYE); BACK = EYE / DIST
RIGHT = np.cross([0, 1, 0], BACK); RIGHT /= np.linalg.norm(RIGHT); UP = np.cross(BACK, RIGHT)
RIM = 2 * SCALE; ORG = np.array([15 - PAD, 15 - PAD]); HOLE = np.array([HX, HY])


def view(P):
    d = DIST - P @ BACK; m = SCALE * DIST / np.maximum(d, 1e-3)
    return np.column_stack([HX + m * (P @ RIGHT), HY - m * (P @ UP)]), d, m      # y down, page mm


def rods():
    """axis points after the fall, and the sideways squeeze r/r0, for every bar of the lattice"""
    grid = [np.arange(a, b + 1) + o for (a, b), o in zip(SPAN, OFF)]
    for ax in range(3):
        A, B = (ax + 1) % 3, (ax + 2) % 3
        for p in grid[A]:
            for q in grid[B]:
                x = np.linspace(grid[ax][0], grid[ax][-1], 60001) * CELL; P = np.zeros((len(x), 3))
                P[:, ax], P[:, A], P[:, B] = x, p * CELL, q * CELL
                r0 = np.linalg.norm(P, axis=1); k = np.maximum(r0 ** 1.5 - C, 0) ** (2 / 3) / r0
                yield P * k[:, None], k


def buffer():
    nx, ny = int(round((267 + 2 * PAD) / PX)), int(round((180 + 2 * PAD) / PX))
    Z = np.full(nx * ny, 1e6); W = np.zeros(nx * ny); N = np.full(nx * ny, 99.); arms = []
    for P, k in rods():
        s, d, m = view(P); s_ = np.hypot(*(s - HOLE).T); w = np.minimum(ROD * k * m, np.where(s_ < RIM, np.maximum(OPEN * (s_ - TIP), 0), 1e9))
        page = (k > 0) & (d > 3) & (s[:, 0] > ORG[0] - w) & (s[:, 0] < 282 + PAD + w) & (s[:, 1] > ORG[1] - w) & (s[:, 1] < 195 + PAD + w)
        assert not (page & (s_ < RIM) & (np.linalg.norm(P, axis=1) > 2.2) & (k.min() > 0)).any()       # no bar passes the disc without falling in
        for a, b in runs(page & (s_ < CORE)):
            o = slice(None, None, 1 if s_[a] > s_[b - 1] else -1); arms.append((s[a:b][o], w[a:b][o]))
        idx = np.flatnonzero(page & (w > .05))
        if not len(idx): continue
        P, s, d, m, w = (a[idx] for a in (P, s, d, m, w)); rr = np.linalg.norm(P, axis=1)
        t = np.cumsum(np.r_[0, np.minimum(np.linalg.norm(np.diff(s, axis=0), axis=1), 1)] / np.minimum(.6, .2 * w))
        t += np.r_[0, np.cumsum(np.abs(np.diff(P @ BACK)))] * 4
        for i in np.unique(np.searchsorted(t, np.arange(0, t[-1], 1.0))):
            c = (s[i] - ORG) / PX; R = w[i] / PX
            x0, x1 = max(int(c[0] - R), 0), min(int(c[0] + R) + 2, nx); y0, y1 = max(int(c[1] - R), 0), min(int(c[1] + R) + 2, ny)
            if x0 >= x1 or y0 >= y1: continue
            gx = np.arange(x0, x1) - c[0]; gy = np.arange(y0, y1)[:, None] - c[1]; q = R * R - gx * gx - gy * gy
            zz = np.where(q > 0, d[i] - np.sqrt(np.maximum(q, 0)) * PX / m[i], 1e9)
            j = (np.arange(y0, y1)[:, None] * nx + np.arange(x0, x1)).ravel(); zz = zz.ravel(); g = zz < Z[j]; j = j[g]
            Z[j] = zz[g]; W[j] = w[i] / m[i]; N[j] = rr[i]
    return Z.reshape(ny, nx), W.reshape(ny, nx), N.reshape(ny, nx), arms


def label(H, V, shape):
    """regions of pixels not separated by an edge. H: edge between (y,x),(y,x+1); V: between (y,x),(y+1,x)"""
    ny, nx = shape; G = np.zeros((2 * ny - 1, 2 * nx - 1), bool); G[::2, ::2] = True; G[::2, 1::2] = ~H; G[1::2, ::2] = ~V
    return ndi.label(G)[0][::2, ::2]


def edges(Z, W):
    def jump(a, b, wa, wb):
        near = np.where(a < b, wa, wb); return np.abs(a - b) > 0.8 * near + .02
    bg = Z > 9e5; y, x = np.mgrid[:Z.shape[0], :Z.shape[1]] * PX; page = (x >= PAD) & (x <= 267 + PAD) & (y >= PAD) & (y <= 180 + PAD)
    H = jump(Z[:, :-1], Z[:, 1:], W[:, :-1], W[:, 1:]); V = jump(Z[:-1], Z[1:], W[:-1], W[1:])
    # a region too small or too thin for the pen is given to the neighbour it shares most border with
    for _ in range(4):
        L = label(H, V, Z.shape); n = L.max() + 1; area = np.bincount(L.ravel(), page.ravel(), n) * PX * PX
        pad = ~page; pad[:, :-1] |= H; pad[:, 1:] |= H; pad[:-1] |= V; pad[1:] |= V
        fat = ndi.maximum(ndi.distance_transform_edt(~pad), L, np.arange(n)) * PX; ground = np.zeros(n, bool); ground[L.ravel()] = bg.ravel()
        small = (area < 6) | (fat < .6); small[0] = False
        if not small.any(): break
        a = np.r_[L[:, :-1][H], L[:-1][V]]; b = np.r_[L[:, 1:][H], L[1:][V]]; best = {}
        for u, v in ((a, b), (b, a)):
            g = small[u] & (u != v); key, cnt = np.unique(np.column_stack([u[g], v[g]]), axis=0, return_counts=True)
            for (i, j), c in zip(key.tolist(), cnt.tolist()): best.setdefault(i, {}); best[i][j] = best[i].get(j, 0) + c
        to = np.arange(n)
        for i, dct in best.items():
            j = max(dct, key=lambda j: dct[j] - (1e6 if small[j] else 0))
            if to[j] != i: to[i] = j
        M = to[L]; bg = ground[M]; H &= M[:, :-1] != M[:, 1:]; V &= M[:-1] != M[1:]
    return H, V, bg


def smooth(q, sig=.3):
    """staircase to curve, corners kept: the path is cut where it turns sharply and each piece is smoothed with its ends fixed"""
    if len(q) < 4: return q
    closed = np.hypot(*(q[0] - q[-1])) < 1e-6; h = int(.7 / PX); n = len(q)
    if n > 4 * h:
        a = q[2 * h:] - q[h:-h]; b = q[h:-h] - q[:-2 * h]; turn = np.abs(np.degrees(np.arctan2(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], (a * b).sum(1))))
        turn = np.r_[np.zeros(h), turn, np.zeros(h)]; top = np.flatnonzero((turn == ndi.maximum_filter1d(turn, 2 * h + 1)) & (turn > 32)); cut = []
        for g in np.split(top, np.flatnonzero(np.diff(top) > h) + 1) if len(top) else []:      # the corner is the point farthest from the chord
            i, j = max(g[0] - h, 0), min(g[-1] + h, n - 1); c = (q[j] - q[i]) / (np.hypot(*(q[j] - q[i])) + 1e-9); p = q[i:j + 1] - q[i]
            k = i + int(np.abs(p[:, 0] * c[1] - p[:, 1] * c[0]).argmax())
            if h // 2 < k < n - h // 2 and (not cut or k - cut[-1] > h // 2): cut.append(k)
    else: cut = []
    if closed and cut:
        q = np.vstack([q[cut[0]:-1], q[:cut[0] + 1]]); cut = [c - cut[0] for c in cut[1:]]; closed = False
    s = sig / PX
    if closed: e = np.column_stack([ndi.gaussian_filter1d(q[:-1, i], s, mode="wrap") for i in (0, 1)]); return np.vstack([e, e[:1]])
    out = []
    for a, b in zip([0] + cut, cut + [len(q) - 1]):
        p = q[a:b + 1]; k = min(int(4 * s), len(p) - 1)
        if k < 2: out.append(p if not out else p[1:]); continue
        e = np.vstack([2 * p[0] - p[1:k + 1][::-1], p, 2 * p[-1] - p[-k - 1:-1][::-1]]); g = np.column_stack([ndi.gaussian_filter1d(e[:, i], s) for i in (0, 1)])[k:k + len(p)]
        out.append(g if not out else g[1:])
    return np.vstack(out)


def trace(H, V, shape):
    """the edge set as smooth polylines: chains between junctions, joined straight through at each junction"""
    ny, nx = shape; w = nx + 1
    y, x = np.nonzero(H); a1, b1 = y * w + x + 1, (y + 1) * w + x + 1
    y, x = np.nonzero(V); a2, b2 = (y + 1) * w + x, (y + 1) * w + x + 1
    a, b = np.r_[a1, a2], np.r_[b1, b2]; adj = {}
    for e, (i, j) in enumerate(zip(a.tolist(), b.tolist())): adj.setdefault(i, []).append((j, e)); adj.setdefault(j, []).append((i, e))
    used = np.zeros(len(a), bool); chains = []
    def walk(n, j, e):
        p = [n]
        while True:
            used[e] = True; p.append(j); nxt = adj[j]
            if len(nxt) != 2: break
            k = nxt[0] if nxt[1][1] == e else nxt[1]
            if used[k[1]]: break
            j, e = k
        return p
    for n, l in adj.items():
        if len(l) != 2:
            for j, e in l:
                if not used[e]: chains.append(walk(n, j, e))
    for n, l in adj.items():
        for j, e in l:
            if not used[e]: chains.append(walk(n, j, e))
    xy = lambda p: np.column_stack([np.array(p) % w, np.array(p) // w]) * PX + ORG - PX / 2
    ch = [[p[0], p[-1], xy(p)] for p in chains]; ends = {}
    for k, (s, t, q) in enumerate(ch):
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
        Q = []
        while k not in done:
            done.add(k); q = ch[k][2][::-1] if side else ch[k][2]; Q.append(q if not Q else q[1:]); nxt = link.get((k, 1 - side))
            if nxt is None: break
            k, side = nxt
        return np.vstack(Q)
    for k in range(len(ch)):
        for side in (0, 1):
            if (k, side) not in link and k not in done: out.append(run(k, side))
    for k in range(len(ch)):
        if k not in done: out.append(run(k, 0))
    return [smooth(q) for q in out]


def size(p): return float(np.hypot(*np.diff(p, axis=0).T).sum())


def core(arms):
    """the last 9 mm of every arm: two outlines at the true half width either side of the axis, closing on the axis at TIP; then the
    axis alone, to the circle where the pens would start to overlap. Returned as (left outline + axis, right outline)"""
    out = []
    for q, w in arms:
        r = np.hypot(*(q - HOLE).T); t = np.gradient(q, axis=0); t /= np.hypot(*t.T)[:, None]; n = np.column_stack([-t[:, 1], t[:, 0]])
        body = r > TIP; tail = (r <= TIP) & (r >= EYE_R)
        out.append((np.vstack([(q + n * w[:, None])[body], q[tail]]), np.vstack([(q - n * w[:, None])[body], q[tail][:1]])))
    return out


def weld(S, arms):
    """traced outlines stop at CORE; each arm's exact outline is joined on, so one stroke runs from the lattice to the centre"""
    S = [p for q in S for p in split(q, np.hypot(*(q - HOLE).T) > CORE)]; free = []
    for q in [p for pair in core(arms) for p in pair]:
        best = min(((np.hypot(*(p[e] - q[0])), i, e) for i, p in enumerate(S) for e in (0, -1)), default=(9, 0, 0)); d, i, e = best
        if d > .5: print("unjoined arm outline", q[0].round(1), round(d, 2)); free.append(q); continue
        p = S[i][::-1] if e == 0 else S[i]; S[i] = np.vstack([p, q[1:]])
    return S + free


def paint(q, Z, N):
    """True where the bar this outline belongs to (the nearer side of the edge) is inside r = 2M"""
    r = np.hypot(*(q - HOLE).T); i = np.rint((q - ORG) / PX).astype(int); best = np.full(len(q), 1e9); n = np.full(len(q), 99.)
    for dx in range(-2, 3):
        for dy in range(-2, 3):
            y, x = np.clip(i[:, 1] + dy, 0, Z.shape[0] - 1), np.clip(i[:, 0] + dx, 0, Z.shape[1] - 1); g = Z[y, x] < best; best[g] = Z[y, x][g]; n[g] = N[y, x][g]
    red = (n < 2) & (r < RIM + .5) | (r <= CORE); d = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
    while True:                              # a flicker shorter than 2 mm is noise at a crossing
        R_ = np.r_[0, np.flatnonzero(np.diff(red.astype(int))) + 1, len(q)]; short = [(d[b - 1] - d[a], a, b) for a, b in zip(R_[:-1], R_[1:]) if d[b - 1] - d[a] < 2 and b - a < len(q)]
        if not short: return red
        _, a, b = min(short); red[a:b] = ~red[a:b]


def ring(r, bg, gap, pitch):
    """the parts of the circle r (mm) that show between the bars. One rule for both pens: an arc runs from outline to outline, or to
    the frame, and touches both. An arc that would run along an outline or the frame, or only tick a corner, is left out whole"""
    n = int(2 * np.pi * r / .04); t = np.linspace(0, 2 * np.pi, n + 1); q = np.column_stack([HX + r * np.cos(t), HY + r * np.sin(t)])
    i = np.rint((q - ORG) / PX).astype(int); g = ((i >= 0) & (i < bg.shape[::-1])).all(1); i[~g] = 0; f = FRAME
    ok = g & bg[i[:, 1], i[:, 0]] & (q[:, 0] >= f[0]) & (q[:, 0] <= f[2]) & (q[:, 1] >= f[1]) & (q[:, 1] <= f[3]); e = np.where(g, ndi.map_coordinates(gap, ((q - ORG) / PX).T[::-1], order=1, mode='nearest'), 0)
    if pitch < .95: ok &= e > TOUCH + PX / 2
    if not ok.all(): k = int(np.argmin(ok)); q, ok, e = (np.roll(a[:-1], -k, 0) for a in (q, ok, e))        # start at a cut
    step = r * t[1]; out = []; edge = np.min([q[:, 0] - f[0], f[2] - q[:, 0], q[:, 1] - f[1], f[3] - q[:, 1]], axis=0)
    for x, y in runs(ok):
        L = (y - x) * step; near = e[x:y]; lip = edge[x:y]; k = min(int(4 / step), (y - x) // 2)
        if L < np.clip(.6 * pitch, .8, 5.5) or np.median(near) < min(.3 * pitch, 1.3): continue
        if pitch > .95:
            if near.max() < 1.0 or lip.max() < min(3.5, .8 * pitch): continue
            if L > 10 and (near.max() < .1 * L or (near < 1.2).sum() * step > 9): continue        # a sliver beside a bar, or a graze along it
        out.append(q[x:y] if pitch < .95 else q[max(x - 1, 0):y + 1])
    return out


def order(S):
    """nearest next stroke, either way round: short pen-up travel"""
    S = list(S); out, at = [], np.zeros(2)
    A, B, live = np.array([q[0] for q in S]), np.array([q[-1] for q in S]), np.ones(len(S), bool)
    for _ in S:
        a, b = (np.where(live, np.hypot(*(E - at).T), np.inf) for E in (A, B)); back = b.min() < a.min(); k = int((b if back else a).argmin())
        q = S[k][::-1] if back else S[k]; live[k] = False; out.append(q); at = q[-1]
    return out


def square(q):
    """an outline that rounds a joint less than a millimetre before the frame would end in a curl: it runs straight out instead"""
    f = FRAME
    for _ in (0, 1):
        q = q[::-1]; e = q[-1]; lip = np.array([e[0] - f[0], f[2] - e[0], e[1] - f[1], f[3] - e[1]]); L = np.r_[0, np.cumsum(np.hypot(*np.diff(q[::-1], axis=0).T))][::-1]
        if lip.min() > .1 or L[0] < 6: continue
        i, j = int(np.searchsorted(-L, -4.0)), int(np.searchsorted(-L, -1.8)); a = q[j] - q[i]; b = e - q[int(np.searchsorted(-L, -.35))]
        if a @ b / (np.hypot(*a) * np.hypot(*b) + 1e-9) > .85: continue
        ax = int(lip.argmin()) // 2; t = (e[ax] - q[j][ax]) / a[ax] if abs(a[ax]) > 1e-6 else 9
        if 0 < t * np.hypot(*a) < 3: q = np.vstack([q[:j + 1], q[j] + t * a])
    return q


def flip(q): return np.column_stack([q[:, 0], 210 - q[:, 1]])


def piece():
    Z, W, N, arms = buffer(); H, V, bg = edges(Z, W); black, red, f = [], [], FRAME
    for q in weld(trace(H, V, Z.shape), arms):        # an outline is red where its own bar is inside r = 2M, black where it is not
        hot = paint(q, Z, N); cut = np.flatnonzero(np.diff(hot.astype(int))) + 1
        for a, b in zip(np.r_[0, cut], np.r_[cut, len(q)]): (red if hot[a] else black).append(q[max(a - 1, 0):b])
    gap = ndi.distance_transform_edt(np.pad(bg, 1, constant_values=True))[1:-1, 1:-1] * PX; v = 1 - DV
    while 2 / v ** 2 * SCALE < 320:          # outside: one arc for each step DV of the falling speed v = sqrt(2/r)
        black += ring(2 / v ** 2 * SCALE, bg, gap, 4 / v ** 3 * DV * SCALE); v -= DV
    for j in range(FIRST, RINGS + 1):        # inside: equal steps of the time left
        r = RIM * (j / RINGS) ** (2 / 3); red += ring(r, bg, gap, r - RIM * ((j - 1) / RINGS) ** (2 / 3))
    out = []
    for S in (black, red):
        T = []
        for q in S:
            lip = np.min([q[:, 0] - f[0], f[2] - q[:, 0], q[:, 1] - f[1], f[3] - q[:, 1]], axis=0)
            if .1 > abs(lip).min() and lip.max() < 2.5 and size(q) < 15: continue        # a crumb along the frame
            T += [square(p) for p in split(q, (q[:, 0] >= f[0]) & (q[:, 0] <= f[2]) & (q[:, 1] >= f[1]) & (q[:, 1] <= f[3]))]
        out.append([flip(q) for q in order([q for q in T if size(q) > .8])])
    return {"layers": [("space outside", BLACK, out[0]), ("inside the horizon", RED, out[1])], "bounds": f}
