"""Graph paper, round 8, line opus-b: "falling blocks".

The cubic lattice of space drawn as its CELLS, not as bars: a quarry of cubes, each lattice ruling exactly one pen line,
depth made only by one cube hiding the next. Then the lattice is let go. Every point is a freely falling clock that
started at rest far away; after the same clock time the point that stood at radius r0 stands at
        r^(3/2) = r0^(3/2) - C,   same direction          (M = 1)
the exact radial free fall dr/dT = -sqrt(2/r) of Schwarzschild in Painleve-Gullstrand time T. A slice T = const is exactly
Euclidean, so an ordinary perspective drawing of it keeps true lengths. A cube near the hole is squeezed by r/r0 across
the fall and stretched by sqrt(r0/r) along it: the tide. Cells end on r = 2.
Occlusion is analytic: the line of sight is walked, and each step is carried back to the unfallen lattice, where
"inside a cube" is a table lookup.
"""
import numpy as np
import contourpy
from lens import BLACK, RED, runs

L = 2.0                              # cell, M, before the fall
R0C = 9.0                            # the shell now on the horizon; sets the clock time
C = R0C ** 1.5 - 2 ** 1.5
VIEW = np.array([.55, .50, .90])     # direction hole -> viewer (x right-front, y up, z left-front)
DIST = 22.0                          # viewer distance, M
S = 10.0                             # mm per M at the hole
HOLE = (172.0, 112.0)                # page position of the hole, mm from top left
BOWL = 0.7                           # how fast the quarry's rim rises toward the viewer, blocks per block
GAP = {0: 1.2, 2: 0, 1: 0}           # aimed hatch spacing in mm by face axis; 0 = bare
RULE = {0: 1, 2: 0, 1: 0}           # step across this in-face axis, so rulings run along the other
TILT, NRED = 66, 36                  # red circles: axis tilt from the viewer (deg), how many per pole-to-pole height
NG = 16                              # reach of the lattice, cells
WIN = (15 - HOLE[0], HOLE[1] - 195, 282 - HOLE[0], HOLE[1] - 15)

n_ = VIEW / np.linalg.norm(VIEW); EYE = n_ * DIST; FW = -n_
RT = np.cross(FW, [0, 1., 0]); RT /= np.linalg.norm(RT); UP = np.cross(RT, FW); F = S * DIST


def fall(P):
    r0 = np.linalg.norm(P, axis=-1); r = np.maximum(r0 ** 1.5 - C, 1e-6) ** (2 / 3)
    return P * (r / np.maximum(r0, 1e-9))[..., None]


def rise(X):
    r = np.linalg.norm(X, axis=-1); return X * ((r ** 1.5 + C) ** (2 / 3) / np.maximum(r, 1e-9))[..., None]


def proj(X):
    d = (X - EYE) @ FW; d = np.where(d > 1, d, np.nan)
    return np.stack([F * (X @ RT) / d, F * (X @ UP) / d], -1)


_i = np.arange(-NG, NG)                                                   # cell i spans i*L .. (i+1)*L
I, J, K = np.meshgrid(_i, _i, _i, indexing="ij")
_c = np.stack([I + .5, J + .5, K + .5], -1); _u = np.ones(3) / np.sqrt(3)
# the quarry: blocks of 2 x 2 x 2 cells, one block centred on the hole; block (a, b, c) stands if a + b + c <= bowl(distance)
_b = np.stack([(A + 1) // 2 for A in (I, J, K)], -1).astype(float)
_rad = np.linalg.norm(_b - (_b @ _u)[..., None] * _u, axis=-1)
FULL = _b.sum(-1) <= np.floor(BOWL * np.maximum(_rad - 2.5, 0))


TOPS = min((_c[FULL & (_rad < 5.5)] @ _u).max() * L + L, 25)       # nothing of the quarry stands higher than this


def solid(P):
    q = np.floor(P / L).astype(int) + NG; ok = ((q >= 0) & (q < 2 * NG)).all(-1); q = np.clip(q, 0, 2 * NG - 1)
    return FULL[q[..., 0], q[..., 1], q[..., 2]] & ok


def visible(X, lift=.04, step=.07):
    """is the straight line from X to the eye free of cubes and of the horizon ball?"""
    v = EYE - X; v /= np.linalg.norm(v, axis=1)[:, None]; vis = np.ones(len(X), bool); act = np.arange(len(X))
    s = lift
    while s < min(DIST - 2, 34) and len(act):
        Y = X[act] + s * v[act]; r = np.linalg.norm(Y, axis=1)
        hit = (r < 1.997) | solid(rise(Y)); vis[act[hit]] = False
        gone = hit | ((Y @ _u) > TOPS); act = act[~gone]; s += step
    return vis


def onpage(q, pad=0.):
    return (q[..., 0] >= WIN[0]-pad) & (q[..., 0] <= WIN[2]+pad) & (q[..., 1] >= WIN[1]-pad) & (q[..., 1] <= WIN[3]+pad)


def cut(curves, step=.35):
    """keep the seen parts of curves given in the unfallen lattice; ends refined by bisection"""
    T, cid = [], []
    for P in curves:
        r0 = np.linalg.norm(P, axis=1)
        X = fall(P); q = proj(X); ok = (r0 >= R0C - 1e-7) & np.isfinite(q).all(1) & onpage(np.nan_to_num(q, nan=1e9), 6)
        for a, b in runs(ok):
            if b - a < 2: continue
            d = np.r_[0, np.cumsum(np.hypot(*np.diff(q[a:b], axis=0).T))]
            if d[-1] < .3: continue
            s = np.linspace(0, d[-1], max(int(d[-1] / step), 3) + 1)
            T.append(np.column_stack([np.interp(s, d, X[a:b, k]) for k in range(3)])); cid.append(len(T))
    if not T: return []
    ln = [len(t) for t in T]; T = np.vstack(T); cid = np.repeat(cid, ln); vis = visible(T)
    j = np.flatnonzero((vis[1:] != vis[:-1]) & (cid[1:] == cid[:-1]))
    A = np.where(vis[j][:, None], T[j], T[j+1]); B = np.where(vis[j][:, None], T[j+1], T[j])
    for _ in range(5):
        M = (A + B) / 2; m = visible(M)[:, None]; A = np.where(m, M, A); B = np.where(m, B, M)
    E = dict(zip(j, proj(A))); q = proj(T); out, cur = [], []
    for i in range(len(T)):
        if vis[i]: cur.append(q[i])
        last = i == len(T) - 1 or cid[i+1] != cid[i]
        if i in E and not last:
            if vis[i]: out.append(np.array(cur + [E[i]])); cur = []
            else: cur = [E[i]]
        if last:
            if len(cur) > 1: out.append(np.array(cur))
            cur = []
    return [clip for c in out for clip in frame(c)]


def frame(c):
    """cut exactly on the page frame"""
    m = onpage(c, -1e-6); out = []
    for a, b in runs(m):
        p = list(c[a:b])
        for i, o, at in ((a, a-1, 0), (b-1, b, None)):
            if 0 <= o < len(c):
                lo, hi = c[i], c[o]
                for _ in range(30):
                    mid = (lo + hi) / 2
                    if onpage(mid[None], -1e-6)[0]: lo = mid
                    else: hi = mid
                p.insert(0, lo) if at == 0 else p.append(lo)
        if len(p) > 1: out.append(np.array(p))
    return out


def faces():
    """exposed cube faces: (axis of the normal, sign, corner in cells)"""
    out = []
    for ax in range(3):
        a = np.moveaxis(FULL, ax, 0)
        for s, d in ((1, a[:-1] & ~a[1:]), (-1, ~a[:-1] & a[1:])):
            for i, u, v in np.argwhere(d):
                c = np.empty(3); c[ax] = i + 1; c[[k for k in range(3) if k != ax]] = u, v
                out.append((ax, s, c - NG))
    return out


def seg(A, B, n=60):
    t = np.linspace(0, 1, n)[:, None]; P = A * (1 - t) + B * t
    r2 = (P * P).sum(1); R = R0C                                          # put exact end points on the horizon shell
    d = B - A; b = A @ d; a = d @ d; disc = b*b - a * (A @ A - R*R)
    if disc > 0:
        ex = [x for x in ((-b - np.sqrt(disc)) / a, (-b + np.sqrt(disc)) / a) if 0 < x < 1]
        t = np.sort(np.r_[t[:, 0], ex])[:, None]; P = A * (1 - t) + B * t
    return P


def build():
    edges, hatch, folds, contact = set(), [], [], []
    g = np.linspace(0, 1, 41); U, V = np.meshgrid(g, g)
    for ax, s, c in faces():
        o = [k for k in range(3) if k != ax]; e = np.eye(3)
        P = (c + U[..., None] * e[o[0]] + V[..., None] * e[o[1]]) * L; r0 = np.linalg.norm(P, axis=-1)
        if r0.max() < R0C: continue
        X = fall(P); q = proj(X)
        if not np.isfinite(q).all() or not onpage(q, 3).any(): continue
        for k, h in ((0, 1), (1, 0)):
            for w in (0, 1):
                A = c + w * e[o[h]]; edges.add((o[k], *A.astype(int)))
        nrm = np.cross(np.gradient(X, axis=1), np.gradient(X, axis=0)); nrm *= np.sign((nrm[0, 0] * 1).sum() or 1)
        # orientation: compare with the unfallen normal carried by the map (it keeps handedness)
        n0 = np.cross(np.gradient(P, axis=1), np.gradient(P, axis=0)); sg = np.sign(n0[20, 20, ax]) * s
        nrm = np.cross(np.gradient(X, axis=1), np.gradient(X, axis=0)) * sg
        look = np.einsum("uvk,uvk->uv", nrm, EYE - X) / np.maximum(np.linalg.norm(nrm, axis=-1), 1e-9)
        back = lambda l: (c + l[:, :1] * e[o[0]] + l[:, 1:] * e[o[1]]) * L
        if (look > 0).any() and (look < 0).any():
            folds += [back(l) for l in contourpy.contour_generator(g, g, look).lines(0.) if len(l) > 2]
        if r0.min() < R0C < r0.max():
            for l in contourpy.contour_generator(g, g, r0).lines(R0C + 1e-6):
                Z = back(l); contact.append(Z * (R0C + 1e-5) / np.linalg.norm(Z, axis=1)[:, None])
        gap = GAP[ax]
        if gap and (look > .02).any():
            live = (r0 > R0C) & (look > .02)
            if live.sum() < 5: continue
            best = None
            for k in (RULE[ax],):                                             # rule the way that stays evenly spaced
                dq = np.gradient(q, g, axis=1 - k); al = np.gradient(q, g, axis=k)      # step across / along the line
                sp = np.abs(dq[..., 0] * al[..., 1] - dq[..., 1] * al[..., 0]) / np.maximum(np.hypot(al[..., 0], al[..., 1]), 1e-9)
                lo, md = np.quantile(sp[live & onpage(q)], .01) if (live & onpage(q)).any() else 9., np.median(sp[live]); score = lo / md
                if best is None or score > best[0]: best = (score, k, lo, md)
            _, k, lo, md = best; n = int(min(md / gap, lo / .56))
            for m in range(1, n):
                A = c + m / n * e[o[k]]; hatch.append(seg(A * L, (A + e[o[1 - k]]) * L))
    # one ruling = one line: unit edges in a row are drawn in one stroke
    chains = []
    for k in range(3):
        rows = {}
        for ed in edges:
            if ed[0] == k: v = list(ed[1:]); t = v.pop(k); rows.setdefault(tuple(v), []).append(t)
        for v, ts in rows.items():
            ts = np.sort(ts)
            for part in np.split(ts, np.flatnonzero(np.diff(ts) > 1) + 1):
                A = np.insert(np.array(v, float), k, part[0]); B = np.insert(np.array(v, float), k, part[-1] + 1)
                chains.append(seg(A * L, B * L, 60 * len(part)))
    return chains, hatch, folds, contact


def ball():
    """circles of latitude on r = 2 about an axis tilted from the viewer; steps widen where they would crowd at the limb"""
    side = -.45 * RT + .89 * UP; T = np.radians(TILT); ax = np.cos(T) * n_ + np.sin(T) * side; u = np.cross(ax, RT); u /= np.linalg.norm(u); w = np.cross(ax, u)
    t = np.linspace(0, 2*np.pi, 1441)[:, None]; k = 2.0001; c0 = 2 / DIST; Rm = 2 * S; c, cs = .13, []
    limb = np.pi / 2 - c0
    while c < limb + T:
        if abs(c + T - limb) > .035: cs.append(c)                                    # not one that grazes the limb
        c += max(2 / NRED / max(np.sin(c), .5), .85 / (Rm * max(np.cos(c - T), .02)) if c > T else 0)
    rings = [k * (np.cos(a) * ax + np.sin(a) * (np.cos(t)*u + np.sin(t)*w)) for a in cs]
    e1 = np.cross(n_, [0, 1., 0]); e1 /= np.linalg.norm(e1); e2 = np.cross(n_, e1)
    rings.append(2.004 * (c0 * n_ + np.sqrt(1-c0*c0) * (np.cos(t)*e1 + np.sin(t)*e2)))
    up = lambda X: X * (R0C + 1e-6) / np.linalg.norm(X, axis=1)[:, None]
    return cut([up(X) for X in rings], step=.15)


def join(strokes, tol=.12):
    """strokes that meet end to end are one pen line; straightest continuation first"""
    st = [np.asarray(s) for s in strokes if np.hypot(*np.diff(s, axis=0).T).sum() > .8]
    def ends():
        E = {}
        for i, s in enumerate(st):
            if s is None: continue
            for z, p in ((0, s[0]), (1, s[-1])): E.setdefault(tuple(np.round(p / .5).astype(int)), []).append((i, z, p))
        return E
    from scipy.spatial import cKDTree
    pts = np.array([s[z] for s in st for z in (0, -1)]); pr = cKDTree(pts).query_pairs(tol, output_type="ndarray")
    def way(e): s = st[e // 2]; s = s if e % 2 == 0 else s[::-1]; v = s[min(3, len(s)-1)] - s[0]; return v / max(np.hypot(*v), 1e-9)
    pr = sorted((float(way(a) @ way(b)), a, b) for a, b in pr if a // 2 != b // 2)
    used, link = set(), {}
    par = list(range(len(st)))
    def root(i):
        while par[i] != i: i = par[i]
        return i
    for _, a, b in pr:
        if a in used or b in used or root(a//2) == root(b//2): continue
        used |= {a, b}; link[a] = b; link[b] = a; par[root(a//2)] = root(b//2)
    out, seen = [], set()
    for i in range(len(st)):
        if i in seen or (2*i in link and 2*i+1 in link): continue
        e = 2*i if 2*i not in link else 2*i+1; line = []
        while True:
            i2 = e // 2; seen.add(i2); line.append(st[i2] if e % 2 == 0 else st[i2][::-1]); o = e ^ 1
            if o not in link: break
            e = link[o]
        out.append(np.vstack(line))
    return out


def piece():
    ch, ha, fo, co = build(); print(len(ch), len(ha), len(fo), len(co), flush=True)
    a, b, c, d = cut(ch), cut(ha), cut(fo), cut(co)
    return {"layers": [("cells of space", BLACK, join(a + c + d)), ("one side in shade", BLACK, join(b)), ("the horizon", RED, ball())], "bounds": WIN}
