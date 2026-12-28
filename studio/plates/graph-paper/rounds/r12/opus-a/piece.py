"""Graph paper r12 / opus-a: "Solid grid". See NOTES.md.

A cubic frame of solid square beams, at rest far from a Schwarzschild hole (M = 1), some time after it was let go. In rain
(Gullstrand-Painleve) coordinates a slice of constant time is flat space through the horizon down to r = 0, so a plain
perspective view of it is true. Every point of the solid falls by dr/dT = -sqrt(2/r):  r^1.5 = r0^1.5 - C.
Before the fall the side faces were ruled across at one equal step; those rulings are the shading.
Every outline is a border between two regions of one ray-cast buffer, so outlines always close on each other or on the frame."""
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from lens import BLACK, RED, densify, runs, split

CFG = dict(cell=5.6, h=0.56, off=(0.08, 0.07, 0.05), r0h=4.7, eye=(12.5, 10.0, 16.5), span=((-6, 4), (-4, 4), (-1, 0)),
           scale=16.0, hx=113.0, hy=107.0, dark=0.66, mid=1.0)      # dark, mid: mm
FRAME = (15.0, 15.0, 282.0, 195.0); PAD = 2.0; ORG = np.array([15 - PAD, 15 - PAD])
PX = 0.06                                  # mm: buffer pixel
RINGS, EYE_MM, NEAR = 24, 1.5, 7.0         # red time rings; radius where the arms' lines stop; inside NEAR mm they are drawn from the formula
INSET, MIN = 0.5, 0.52                     # mm: rulings keep this far from outlines; rulings closer than MIN are dropped
STEP = 1 / 128                             # M: sampling along a beam
BALL, SKY = 1, 0                           # region numbers; faces start at 2
CORNER = [(-1, -1), (-1, 1), (1, 1), (1, -1)]      # face f lies between corners f and f + 1; its normal is -A, +B, +A, -B


class Scene:
    def __init__(s, **kw):
        s.__dict__.update({**CFG, **kw}); s.C = s.r0h ** 1.5 - 2 ** 1.5
        e = np.array(s.eye, float); s.D = np.linalg.norm(e); s.back = e / s.D; s.hole = np.array([s.hx, s.hy])
        s.right = np.cross([0, 1, 0], s.back); s.right /= np.linalg.norm(s.right); s.up = np.cross(s.back, s.right)
        s.pos = [(np.arange(a, b + 1) + o) * s.cell for (a, b), o in zip(s.span, s.off)]
        s.beams = [(ax, i, j) for ax in range(3) for i in range(len(s.pos[(ax + 1) % 3])) for j in range(len(s.pos[(ax + 2) % 3]))]
        s.nx, s.ny = int((267 + 2 * PAD) / PX) + 1, int((180 + 2 * PAD) / PX) + 1

    def fall(s, P):
        r0 = np.linalg.norm(P, axis=-1); k = np.maximum(r0 ** 1.5 - s.C, 0) ** (2 / 3) / r0
        return P * k[..., None], r0 * k

    def view(s, Q):
        d = s.D - Q @ s.back; m = s.scale * s.D / np.maximum(d, .3)
        return np.stack([s.hx + m * (Q @ s.right), s.hy - m * (Q @ s.up)], -1), np.where(d > 1.0, d, np.nan)

    def point(s, b, t, u, v):
        """point of beam b before the fall: t along it, (u, v) in -1..1 across it"""
        ax, i, j = b; t, u, v = np.broadcast_arrays(t, u, v); P = np.empty(t.shape + (3,)); A, B = (ax + 1) % 3, (ax + 2) % 3
        P[..., ax], P[..., A], P[..., B] = t, s.pos[A][i] + u * s.h, s.pos[B][j] + v * s.h
        return P

    def region(s, b, f):
        """number of the plane the face lay in: faces of different beams in one plane are one region, so joints are seamless"""
        ax, i, j = b; A, B = (ax + 1) % 3, (ax + 2) % 3
        axis, idx, sign = (A, i, f == 2) if f in (0, 2) else (B, j, f == 1)
        return 2 + ((idx * 2 + sign) * 3 + axis)

    def front(s, b):
        """does the beam lie in the wall that goes through the hole (that wall is drawn in front of the rings)"""
        last = len(s.pos[2]) - 1
        return {0: b[2] == last, 1: b[1] == last, 2: False}[b[0]]

    def build(s):
        n = s.nx * s.ny; s.z = np.full(n, np.inf); s.id = np.zeros(n, int); s.r = np.full(n, 99.0); s.faces = []
        yy, xx = np.mgrid[:s.ny, :s.nx] * PX; disc = np.hypot(xx + ORG[0] - s.hx, yy + ORG[1] - s.hy).ravel() < 2 * s.scale
        for front in (False, True):
            if front: s.id[disc] = BALL; s.z[disc] = np.inf          # the horizon hides what lies behind it
            for b in s.beams:
                if s.front(b) != front: continue
                c = s.pos[b[0]]; t = np.arange(c[0], c[-1] + 1e-9, STEP); C = []
                for k in CORNER: Q, r = s.fall(s.point(b, t, *k)); C.append((*s.view(Q), r))
                on = np.zeros(len(t), bool)
                for q, d, r in C: on |= np.isfinite(d) & (r > .02) & (np.abs(q[:, 0] - 148) < 190) & (np.abs(q[:, 1] - 105) < 150)
                for f in range(4):
                    (p0, d0, r0), (p1, d1, r1) = C[f], C[(f + 1) % 4]; T = np.gradient((p0 + p1) / 2, axis=0); W = p1 - p0
                    g = (T[:, 0] * W[:, 1] - T[:, 1] * W[:, 0] < 0) & on & np.isfinite(d0) & np.isfinite(d1)
                    if not g.any(): continue
                    s.faces.append((b, f, t, g, p0, p1)); R = s.region(b, f)
                    for a, e in runs(g):
                        if e - a < 3: continue
                        L = np.r_[0, np.cumsum(np.maximum(np.hypot(*np.diff(p0[a:e], axis=0).T), np.hypot(*np.diff(p1[a:e], axis=0).T)))]
                        for lo in np.arange(0, L[-1] + PX, 40):
                            x = np.arange(lo, min(lo + 40, L[-1]), PX * .7)
                            if not len(x): continue
                            I = lambda *Y: np.column_stack([np.interp(x, L, y[a:e]) for y in Y])
                            A, B = I(p0[:, 0], p0[:, 1], d0, r0), I(p1[:, 0], p1[:, 1], d1, r1)
                            w = np.linspace(0, 1, int(np.hypot(*(A - B)[:, :2].T).max() / PX * 1.4) + 2)[None, :, None]
                            G = (A[:, None] * (1 - w) + B[:, None] * w).reshape(-1, 4)
                            ix, iy = np.rint((G[:, 0] - ORG[0]) / PX).astype(int), np.rint((G[:, 1] - ORG[1]) / PX).astype(int)
                            ok = (ix >= 0) & (ix < s.nx) & (iy >= 0) & (iy < s.ny); j = iy[ok] * s.nx + ix[ok]; G = G[ok]
                            if not front: h = ~disc[j]; j, G = j[h], G[h]
                            h = G[:, 2] < s.z[j] - 1e-4; j, G = j[h], G[h]; o = np.argsort(-G[:, 2]); j, G = j[o], G[o]
                            s.z[j], s.id[j], s.r[j] = G[:, 2], R, G[:, 3]
        shape = (s.ny, s.nx); s.id, s.r = s.id.reshape(shape), s.r.reshape(shape); s.disc = disc.reshape(shape); s.clean()
        H, V = s.id[:, :-1] != s.id[:, 1:], s.id[:-1] != s.id[1:]
        edge = np.zeros(shape, bool); edge[:, :-1] |= H; edge[:, 1:] |= H; edge[:-1] |= V; edge[1:] |= V
        s.gap = ndi.distance_transform_edt(~edge) * PX
        return s

    def clean(s):
        """a patch too small or too thin for the pen goes to the neighbour it shares most border with"""
        for _ in range(6):
            H, V = s.id[:, :-1] != s.id[:, 1:], s.id[:-1] != s.id[1:]; L = label(H, V, s.id.shape); n = L.max() + 1
            edge = np.zeros(L.shape, bool); edge[:, :-1] |= H; edge[:, 1:] |= H; edge[:-1] |= V; edge[1:] |= V
            area = np.bincount(L.ravel(), minlength=n) * PX * PX; fat = ndi.maximum(ndi.distance_transform_edt(~edge), L, np.arange(n)) * PX
            of = np.zeros(n, int); of[L.ravel()] = s.id.ravel(); small = ((area < 1.5) | (fat < .4)) & (of != BALL); small[0] = False
            if not small.any(): return
            a = np.r_[L[:, :-1][H], L[:-1][V]]; b = np.r_[L[:, 1:][H], L[1:][V]]; a, b = np.r_[a, b], np.r_[b, a]; g = small[a]
            key, cnt = np.unique(a[g] * n + b[g], return_counts=True); o = np.argsort(cnt); to = of.copy()
            for i in o: to[key[i] // n] = of[key[i] % n]
            s.id = to[L]

    def pix(s, q):
        i = np.rint((np.nan_to_num(q, nan=-1e3) - ORG) / PX).astype(int); ok = (i[:, 0] >= 0) & (i[:, 0] < s.nx) & (i[:, 1] >= 0) & (i[:, 1] < s.ny)
        i[~ok] = 0; return ok, i[:, 1], i[:, 0]


def label(H, V, shape):
    """regions of pixels not separated by an edge. H: edge between (y,x),(y,x+1); V: between (y,x),(y+1,x)"""
    ny, nx = shape; G = np.zeros((2 * ny - 1, 2 * nx - 1), bool); G[::2, ::2] = True; G[::2, 1::2] = ~H; G[1::2, ::2] = ~V
    return ndi.label(G)[0][::2, ::2]


def smooth(q, sig=.85):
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


def trace(H, V, shape, snap):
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
    return [smooth(snap(q)) for q in out]


def size(p): return float(np.hypot(*np.diff(p, axis=0).T).sum())


def rulings(s, b, f, t, g, p0, p1, pitch):
    """the marks ruled across a face at equal steps before the fall, joined back and forth into one line where they are close"""
    W = p1 - p0; wide = np.nan_to_num(np.hypot(*W.T)); N = W / (wide[:, None] + 1e-9); T = np.gradient((p0 + p1) / 2, t, axis=0)
    rate = np.nan_to_num(np.abs(T[:, 0] * N[:, 1] - T[:, 1] * N[:, 0])); R = s.region(b, f); out = []; lean = np.clip(rate / (np.nan_to_num(np.hypot(*T.T), nan=1) + 1e-9), .15, 1)       # page mm per M along the beam
    c0, c1 = np.array(CORNER[f]), np.array(CORNER[(f + 1) % 4])
    def at(tt, w): w = np.asarray(w)[:, None]; uv = c0 * (1 - w) + c1 * w; return s.view(s.fall(s.point(b, tt, uv[:, 0], uv[:, 1]))[0])[0]
    def show(q, need):
        ok, y, x = s.pix(q); ok &= s.id[y, x] == R
        return ok & (s.gap[y, x] >= need) if need else ok
    J = s.pos[b[0]]; vis = g & show((p0 + p1) / 2, 0) & (wide * lean > 1.6)
    if vis.sum() < 20: return out
    step = pitch / np.percentile(rate[vis], 10)                                          # equal steps in M along this face; set so its closest rulings stand `pitch` mm apart
    for a, e in runs(g & (wide * lean > 1.5) & (s.fall(s.point(b, t, *c0))[1] > 2) & (s.fall(s.point(b, t, *c1))[1] > 2)):
        num = np.arange(np.ceil(t[a] / step), t[e - 1] / step); k = np.rint((num * step - t[0]) / STEP).astype(int); k = k[(k >= a) & (k < e)]
        k = k[np.abs(t[k][:, None] - J).min(1) > s.h * 1.02] if len(k) else k                     # not inside a joint
        for part in np.split(k, np.flatnonzero(np.diff(k) > 1.6 * step / STEP) + 1):
            if len(part) < 2: continue
            keep = [part[0]]
            for i in part[1:]:
                if rate[i] * (t[i] - t[keep[-1]]) >= MIN: keep.append(i)
            if len(keep) < 2: continue
            if np.median(rate[keep[1:]] * np.diff(t[keep])) > JOIN:                              # open rulings: single lines from outline to outline
                for i in keep:
                    q = at(t[i], np.linspace(0, 1, max(int(wide[i] / .12), 4))); _, py, px = s.pix(q); out += [q[x:y] for x, y in runs(show(q, .05)) if size(q[x:y]) > 1.2 and np.median(s.gap[py[x:y], px[x:y]]) > .42]
                continue
            Q = []
            for n, i in enumerate(keep):
                ins = min(INSET / wide[i] / lean[i], .4); w = np.linspace(ins, 1 - ins, max(int(wide[i] / .12), 4)); w = w[::-1] if n % 2 else w; Q.append(at(t[i], w))
                if n + 1 < len(keep): m = np.linspace(t[i], t[keep[n + 1]], 8)[1:-1]; Q.append(at(m, np.full(6, w[-1])))
            q = np.vstack(Q); out += [q[x:y] for x, y in runs(show(q, INSET * .55)) if size(q[x:y]) > 2.5]
    return out


JOIN = 0.98                               # mm: rulings farther apart than this are drawn as single lines


def outlines(s):
    """borders between regions; red where the beam is inside r = 2. The rim of the disc itself is the outermost red ring"""
    H, V = s.id[:, :-1] != s.id[:, 1:], s.id[:-1] != s.id[1:]; back = ~np.isin(s.id, s.arms) & (s.id != BALL); ball = s.id == BALL
    H &= ~((ball[:, :-1] & back[:, 1:]) | (ball[:, 1:] & back[:, :-1])); V &= ~((ball[:-1] & back[1:]) | (ball[1:] & back[:-1])); pen = {True: [], False: []}
    small = ndi.minimum_filter(np.where(np.isin(s.id, s.arms), s.r, 99), 5)
    E = [q[g] for b, f, t, g, p0, p1 in s.faces for q in (p0, p1)]                       # the true edges: a traced border is moved onto them
    E = np.vstack([densify(q[a:e], .03) for q in E for a, e in runs(((q > ORG - 1) & (q < ORG + [273, 186])).all(1)) if e - a > 1]); tree = cKDTree(E)
    def snap(q): d, i = tree.query(q, distance_upper_bound=.2); q = q.copy(); q[np.isfinite(d)] = E[i[np.isfinite(d)]]; return q
    for q in trace(H, V, s.id.shape, snap):
        ok, y, x = s.pix(q); far = np.hypot(*(q - s.hole).T) > NEAR; red = small[y, x] < 2
        cut = np.flatnonzero(np.diff(red.astype(int))) + 1; lab = np.zeros(len(q), int); lab[cut] = 1; lab = np.cumsum(lab)
        for l in range(lab[-1] + 1):
            i = np.flatnonzero(lab == l); i = np.r_[max(i[0] - 1, 0), i] if l else i
            pen[bool(red[i[-1]])] += split(q[i], far[i])
    for b, f, t, g, p0, p1 in s.faces:                    # the last stretch, from the formula: straight lines to r = 0
        if s.front(b):
            for q in (p0, p1): pen[True] += [q[x:y] for x, y in runs(g & (np.hypot(*(q - s.hole).T) <= NEAR + .1) & (np.hypot(*(q - s.hole).T) >= EYE_MM)) if y - x > 1]
    return pen


def rings(s):
    """equal steps of the time left between the horizon and r = 0, in the plane through the centre"""
    R = 2 * s.scale; out = []
    for j in range(1, RINGS + 1):
        r = R * (j / RINGS) ** (2 / 3); a = np.linspace(0, 2 * np.pi, int(2 * np.pi * r / .04)); u = np.column_stack([np.cos(a), np.sin(a)]); q = s.hole + r * u
        ok, y, x = s.pix(s.hole + min(r, R - .15) * u); ok &= s.id[y, x] == BALL
        if not ok.all(): k = int(np.argmin(ok)); q, ok = np.roll(q[:-1], -k, 0), np.roll(ok[:-1], -k)
        out += [q[x:y] for x, y in runs(ok) if (y - x) * .04 > .9]
    return out


def order(S):
    """nearest next stroke, either way round: short pen-up travel"""
    S = list(S); out, at = [], np.zeros(2)
    A, B, live = np.array([q[0] for q in S]), np.array([q[-1] for q in S]), np.ones(len(S), bool)
    for _ in S:
        a, b = (np.where(live, np.hypot(*(E - at).T), np.inf) for E in (A, B)); back = b.min() < a.min(); k = int((b if back else a).argmin())
        q = S[k][::-1] if back else S[k]; live[k] = False; out.append(q); at = q[-1]
    return out


def flip(q): return np.column_stack([q[:, 0], 210 - q[:, 1]])


def piece(**kw):
    s = Scene(**kw); s.arms = sorted({s.region(b, f) for b in s.beams if s.front(b) for f in range(4)}); s.build(); pen = outlines(s)
    for b, f, t, g, p0, p1 in s.faces:                    # tone by the way the face looked before the fall: x sides close, y sides open, z sides bare
        axis = (b[0] + (1 if f in (0, 2) else 2)) % 3; step = {0: s.dark, 1: s.mid, 2: None}[axis]
        if step: pen[False] += rulings(s, b, f, t, g, p0, p1, step)
    pen[True] += rings(s); f = FRAME; out = []
    for i in (False, True):
        T = []
        for q in pen[i]: T += split(q, (q[:, 0] >= f[0]) & (q[:, 0] <= f[2]) & (q[:, 1] >= f[1]) & (q[:, 1] <= f[3]))
        out.append([flip(q) for q in order([q for q in T if size(q) > (.4 if i else 1.6)])])
    return {"layers": [("space outside", BLACK, out[0]), ("inside the horizon", RED, out[1])], "bounds": f}
