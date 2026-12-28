"""THREAD r07 opus-b, "Spun", finished again: space inside the hole, gathered in pleats and drawn out to its last line.

Space at one moment r inside the horizon is a tube that is flat in itself: only its girth 2 pi r and its length are
physical, so its outline may be drawn as ANY closed curve of that girth. Here the outline is a pleated star. Every moment
is that same outline at its true girth 2 pi r, r = 1 + cos eta, turned by the angle light has gone round since the horizon
(phi = eta), at the true distance x = T sqrt(2/r - 1) = T tan(eta/2) of one hoop from the middle one. One scale for all.
One language, kept to the end: ACROSS the broad face of a pleat runs space at one moment; ALONG a pleat (creases, dark
folds) runs the way light goes round. Tiles: equal steps of light time. Red: the light that left the horizon between two
neighbouring creases: across, where it stands at one moment; its two edges, its first and last ray. After half a turn they
have closed into one line, the last one.
"""
import sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw
from scipy.interpolate import UnivariateSpline
from lens import *

sys.path.insert(1, str(Path(__file__).resolve().parents[3] / "data"))
import physics as ph

N, VAL = 6, .62                        # pleats; depth of the valley between two crests
SC, T, TILT = 180.0, .0353, 39.0       # mm per M; comoving distance of the hoop (M); view off the axis (degrees)
HEAD, ROOT, PH0 = 194.0, np.array([62.0, 16.0]), -.63     # where the thread points; foot of the axis; first crease
STEPS, SHUT = 14, 11                   # tiles from horizon to last line; from this one on every broad face is dark
DARK, PALE, REDP, RAY = .62, 1.25, .60, .50   # mm between lines: dark tile, pale tile, red, rays in the folds
CLOSE, TOUCH, HAIR = .455, .06, .47    # lines keep this far apart / a line ends this near its edge / red and black keep this far apart
GIVE, FAN, LAND = .48, .22, 5.0        # a ray gives way when it is this near its neighbour, one after the other; mm it takes to land on it
RED_FACE, HALO = 1, 1.4               # which pleat; bare paper on each side of the thread
NECK = 33.0                             # mm down the axis: from here on the strand has an outline of its own
NEAR = 10                              # moments of slack in the strand buffer
W2, H2, Q = 133.5, 90.0, 10
IN = np.array([W2, H2]) - 1e-4

_t, _d = np.radians(TILT), np.radians(HEAD)
CS, A = np.cos(_t), T * np.sin(_t) * SC                                    # foreshortening of the section; mm of axis per tan(eta/2)
U = np.array([np.cos(_d), np.sin(_d)]); V = np.array([-U[1], U[0]])
KE = np.pi * np.arange(STEPS + 1) / STEPS                                  # tile bounds


def outline():
    k = np.arange(N); a = np.c_[k, k + .5].ravel() * 2 * np.pi / N; r = np.tile([1, VAL], N)
    p = np.c_[r * np.cos(a), r * np.sin(a)]; p = np.vstack([p, p[:1]])
    return p * 2 * np.pi / np.hypot(*np.diff(p, axis=0).T).sum()          # girth 2 pi at r = 1


SEC = outline()
WID = 2 * np.hypot(*SEC.T).max()                                          # widest chord of the star, per unit r


def place(e, p):
    """Screen point (mm) of section point p (girth 2 pi) at the moment e."""
    e = np.asarray(e, float); r = ph.r_of_eta(e); c, s = np.cos(e + PH0), np.sin(e + PH0)
    a = r * (p[..., 0] * c - p[..., 1] * s); b = r * (p[..., 0] * s + p[..., 1] * c)
    return (SC * CS * a + A * np.tan(e / 2))[..., None] * U + (SC * b)[..., None] * V + ROOT


def on_face(i, f):
    """section point a fraction f of the way across pleat face i"""
    f = np.asarray(f, float)[..., None]
    return SEC[i] + (SEC[i + 1] - SEC[i]) * f


def girth_mm(L):
    """Width of the strand on paper, L mm down the axis: WID SC r, with r = 2 A^2 / (A^2 + L^2)."""
    return WID * SC * 2 * A * A / (A * A + L * L)


ONE_L = np.sqrt(WID * SC * 2 * A * A / 1.0)                               # here the whole body is two pens wide: from here on one line


def ease(x): x = np.clip(x, 0, 1); return x * x * (3 - 2 * x)


# fine clock: even steps on paper along the crest
_g = np.linspace(.004, np.pi - .004, 80000)
_s = np.cumsum(np.hypot(*np.gradient(place(_g, SEC[0] * np.ones((len(_g), 1))), axis=0).T))
E = np.interp(np.arange(0, _s[-1], .12), _s, _g)
E = E[A * np.tan(E / 2) < 260]


class Seen:
    """Which moment is nearest the eye: one buffer for the sheet, one with the strand blown up to constant width."""
    def __init__(s):
        P = np.stack([place(E, np.broadcast_to(SEC[i], (len(E), 2))) for i in range(2 * N)], 1)
        im = Image.new("I", (int(2 * W2 * Q), int(2 * H2 * Q)), -1); d = ImageDraw.Draw(im)
        for j in range(len(E)): d.polygon([tuple(map(float, p)) for p in (P[j] + [W2, H2]) * Q], fill=j)
        s.raw = np.asarray(im); s.B = s.low(s.raw)
        im = Image.new("I", (1040, 900), -1); d = ImageDraw.Draw(im); Z = s.norm(P)
        for j in np.flatnonzero(E > 1.2): d.polygon([tuple(map(float, p)) for p in Z[j]], fill=int(j))
        s.Z = s.low(np.asarray(im))
        # the two limbs of the strand, read off its own silhouette (from the axis outward to the first jump to much earlier moments)
        cols = np.arange(int(4 * NECK), s.Z.shape[1] - 8); L = (cols + .5) / 4; s.limb = []
        for step in (-1, 1):
            px = []
            for c in cols:
                z = s.Z[:, c][450::step]; jump = np.flatnonzero((z[:-3] - z[3:] > 60) | (z[3:] < 0)); px.append(450 + step * (jump[0] + 2))
            f = UnivariateSpline(L, px, w=np.full(len(L), 1 / 3.), s=len(L)); s.limb.append(lambda x, f=f: (f(x) - 450) / 800 * girth_mm(x))
    @staticmethod
    def low(a):
        from scipy.ndimage import minimum_filter
        return minimum_filter(a, 3)
    @staticmethod
    def norm(q):
        L, b = (q - ROOT) @ U, (q - ROOT) @ V
        return np.stack([L * 4, 450 + 800 * b / girth_mm(np.maximum(L, 1))], -1)
    def body(s, L):
        """the two limbs as drawn: true, then drawn in to the one line where the body gets thinner than two pens"""
        L = np.maximum(L, NECK); w = 1 - np.clip((L - ONE_L + 13) / 13, 0, 1) ** 2; c = np.interp(L, *s.core)
        return c + (s.limb[0](L) - c) * w, c + (s.limb[1](L) - c) * w
    def halo(s, q):
        """inside the bare paper that the thread, standing off in front, keeps clear on both sides"""
        L, b = (q - ROOT) @ U, (q - ROOT) @ V; lo, hi = s.body(L); h = HALO * ease((L - 36) / 34)
        return (L > 36) & (b > lo - h) & (b < hi + h)
    def __call__(s, q, j, tol=8, strand=False):
        """q (..., 2) at moment index j (same leading shape): inside the frame and not hidden."""
        G, x = (s.Z, s.norm(q)) if strand else (s.B, (q + [W2, H2]) * Q)
        ix = np.floor(x).astype(int); ok = (ix >= 0).all(-1) & (ix[..., 0] < G.shape[1]) & (ix[..., 1] < G.shape[0]) & (np.abs(q) <= IN).all(-1)
        out = np.zeros(ok.shape, bool); out[ok] = G[ix[..., 1][ok], ix[..., 0][ok]] <= np.broadcast_to(j, ok.shape)[ok] + tol
        return out


def cross(a, b): return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]
def arc(q): return np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]


def seg_dist(p, S):
    """Distance from points p (n,2) to the nearest of segments S (m,2,2)."""
    a, b = S[:, 0], S[:, 1]; ab = b - a; t = np.clip(((p[:, None] - a) * ab).sum(-1) / np.maximum((ab ** 2).sum(-1), 1e-12), 0, 1)
    return np.hypot(*np.moveaxis(p[:, None] - (a + t[..., None] * ab), -1, 0)).min(1)


def ruler(n):
    """0 .. n, both ends first, then halves, quarters, ...: whoever comes later gives way."""
    out, seen_ = [0, n], {0, n}
    step = 2 ** int(np.ceil(np.log2(max(n, 1))))
    while step >= 1:
        for i in range(step, n, step):
            if i not in seen_: out.append(i); seen_.add(i)
        step //= 2
    return out


class Ink:
    """Curves already drawn, each one kept apart so that a new curve can land on one of them."""
    def __init__(s): s.p, s.t = [], None
    def add(s, q): s.p.append(densify(q, .1)); s.t = None
    def _tree(s):
        if s.t is None: s.t = cKDTree(np.vstack(s.p)); s.who = np.repeat(np.arange(len(s.p)), [len(p) for p in s.p])
        return s.t
    def dist(s, q):
        return s._tree().query(q, distance_upper_bound=5)[0] if s.p else np.full(len(q), 9.)
    def around(s, x, r=.8):
        """the curves within r of x, nearest first"""
        d, k = s._tree().query(x, k=60, distance_upper_bound=r); return [s.p[w] for w in dict.fromkeys(s.who[k[np.isfinite(d)]])]


def land(tail, on, stop=.10, over=LAND):
    """The end of a curve that gives way: from tail[0] on it closes in on the curve `on`, leaving in its own direction, and ends touching it."""
    s = arc(tail); tree = cKDTree(on)
    k = tree.query(tail[:12])[1]
    if len(k) < 6 or k.min() < 3 or k.max() > len(on) - 4: return tail[:1]
    def off(k, p): t = on[k + 2] - on[k - 2]; m = np.c_[-t[:, 1], t[:, 0]] / np.hypot(*t.T)[:, None]; return m, ((p - on[k]) * m).sum(1)
    d = off(k, tail[:12])[1]; side = np.sign(d[0]); d0 = abs(d[0]); slope = side * (d[-1] - d[0]) / (s[len(k) - 1] - s[0])
    if d0 <= stop: return tail[:1]
    if slope < 0: over = min(over, 1.3 * (d0 - stop) / -slope)            # it is coming in already: sooner
    slope = min(slope, 0); n = int(np.searchsorted(s, over)); tail, x = tail[:n], s[:n]; k = tree.query(tail)[1]
    if n < 4: return tail[:1]
    bad = np.flatnonzero((k < 3) | (k > len(on) - 4)); n = bad[0] if len(bad) else n; k, x = k[:n], x[:n]
    D = d0 + slope * x + (stop - d0 - slope * over) * (x / over) ** 2
    return on[k] + off(k, tail[:n])[0] * (side * D)[:, None]


def join(strokes, reach=.7, side=.4):
    """Where one crease hands the limb over to the next, the pen goes on: ends that face each other in line become one stroke."""
    n = len(strokes); P = np.array([p for q in strokes for p in (q[0], q[-1])])
    away = np.array([v / np.hypot(*v) for q in strokes for v in (q[0] - q[min(8, len(q) - 1)], q[-1] - q[-min(9, len(q))])])
    mate = {}; root = list(range(n))
    def find(i):
        while root[i] != i: i = root[i]
        return i
    for a, b in sorted(cKDTree(P).query_pairs(reach), key=lambda t: np.hypot(*(P[t[0]] - P[t[1]]))):
        ra, rb = find(a // 2), find(b // 2)
        if a in mate or b in mate or ra == rb or away[a] @ away[b] > -.93 or abs(cross(P[b] - P[a], away[a])) > side: continue
        mate[a], mate[b] = b, a; root[ra] = rb
    out, done = [], set()
    for e in range(2 * n):
        if e in mate or e // 2 in done: continue
        q = []
        while True:
            i = e // 2; done.add(i); n = strokes[i] if e % 2 == 0 else strokes[i][::-1]
            if q:                                                      # ease the small side step (about a pen width) out over 9 mm
                t = -away[e]; off = q[-1][-1] - n[0]; off = off - (off @ t) * t; x = arc(n) / 9
                n = n + off * np.where(x < 1, 1 - x * x * (3 - 2 * x), 0)[:, None]
            q.append(n); e = mate.get(e ^ 1)
            if e is None: break
        out.append(np.vstack(q))
    return out


def tour(strokes):
    """Nearest next end first, to shorten pen-up travel. A pair keeps its direction: its corners are measured from its start."""
    a0 = np.array([q[0] for q in strokes]); z0 = np.array([q[-1] for q in strokes]); left = np.ones(len(a0), bool); two = np.array([len(q) not in (5, 6, 7, 8) for q in strokes]); pos = np.array([-W2, H2]); out = []
    for _ in range(len(a0)):
        a = np.where(left, np.hypot(*(a0 - pos).T), 1e9); z = np.where(left & two, np.hypot(*(z0 - pos).T), 1e9)
        i = int(np.argmin(np.minimum(a, z))); left[i] = False
        out.append(strokes[i] if a[i] <= z[i] else strokes[i][::-1]); pos = out[-1][-1]
    return out


def piece():
    see = Seen(); c = place(E, on_face(RED_FACE, .5) * np.ones((len(E), 1))) - ROOT; k = c @ U > 20; k &= np.arange(len(E)) > len(E) // 2
    see.core = (c @ U)[k], (c @ V)[k]                                       # the last line, as b(L)
    J = np.arange(len(E)); one = np.ones((len(E), 1)); h = 1e-5
    AX = A * np.tan(E / 2); strand = AX > 34                                # the part that stands off as the strand
    def vis(q, tol=8):
        """visible part of a curve that lives through all moments E"""
        return np.where(strand, see(q, J, NEAR, True), see(q, J, tol) & ~see.halo(q))

    # --- red: its two edges are its first and last ray; where they are two pens apart they close into the last line
    r0, r1 = place(E, on_face(RED_FACE, 0) * one), place(E, on_face(RED_FACE, 1) * one); mid = place(E, on_face(RED_FACE, .5) * one)
    t = np.gradient(mid, axis=0); apart = np.abs(cross(r1 - r0, t)) / np.hypot(*t.T)
    shut = np.flatnonzero((apart > 1.25) & (E > 2))[-1]; x = np.where(J >= shut, np.r_[np.zeros(shut), arc(mid[shut:])], 0) / 13
    f = .5 * ease(x)[:, None]; a, b = place(E, SEC[RED_FACE] + (SEC[RED_FACE + 1] - SEC[RED_FACE]) * f), place(E, SEC[RED_FACE + 1] - (SEC[RED_FACE + 1] - SEC[RED_FACE]) * f)
    seen_a, seen_b = [vis(q) | (J > shut) for q in (a, b)]
    red_edges, redink = [], Ink()
    for q, ok in ((a, seen_a & (np.abs(a) <= IN).all(1)), (b, seen_b & (np.abs(b) <= IN).all(1) & (np.hypot(*(a - b).T) > .1))):
        for c, d in runs(ok):
            if d - c > 40: red_edges.append(q[c:d]); redink.add(q[c:d])

    # --- edges: creases (light rays) and the limbs where a pleat turns away from the eye
    faces, raw = {}, []
    for i in range(2 * N):
        p0, p1 = SEC[i], SEC[i + 1]; C = place(E, p1 * one) - place(E, p0 * one)
        dv = lambda p: (place(E + h, p * one) - place(E - h, p * one)) / (2 * h)
        c0, c1 = cross(dv(p0), C), cross(dv(p1), C); faces[i] = (c0, c1)
        if i not in (RED_FACE, RED_FACE + 1): raw.append((0, place(E, p0 * one), np.ones(len(E), bool)))
        s = c0 / (c0 - c1); ok = (s > 0) & (s < 1)
        raw.append((1, place(E, p0 + (p1 - p0) * np.where(ok, s, 0)[:, None]), ok))
    SIGN = np.sign(sum((a + b)[len(E) // 2] for a, b in faces.values()))

    edges, ink, SIDE = [], Ink(), 1
    def finish_end(tail, ok, stop, hair):
        """how a curve ends that has come near black ink: at a shallow angle it lands, at a steep one it runs on till it touches"""
        if len(tail) < 6: return tail[:1]
        t = tail[5] - tail[0]; n = np.array([-t[1], t[0]]) / np.hypot(*t); best = tail[:1]
        if hair < HAIR and redink.dist(tail[:1])[0] < ink.dist(tail[:1])[0]:   # a crease that closes onto red
            return land(tail, redink.around(tail[0])[0], .26)
        for r, over in ((.8, LAND), (.8, .6 * LAND), (1.7, 1.6 * LAND)):
            for on in ink.around(tail[0] + SIDE * n * .1, r):
                k = np.clip(cKDTree(on).query(tail[0])[1], 1, len(on) - 2); g = on[k + 1] - on[k - 1]
                if abs(cross(t, g)) / np.hypot(*t) / np.hypot(*g) > .25: continue
                w = land(tail, on, stop, over)
                if len(w) > 3 and ink.dist(w[-1:])[0] < stop + .06: return w
        go = tail[:int(np.argmin(ok)) if not ok.all() else len(tail)][:60]; hit = np.flatnonzero(ink.dist(go) < TOUCH + .06)
        return go[:hit[0] + 1] if len(hit) else go if len(go) < 45 else best

    def give_way(q, ok, give, least, pen, hair=HAIR, stop=.10):
        """draw q where ok, up to where it comes nearer than `give` to black ink (or HAIR to red); there it ends on its neighbour"""
        near = (ink.dist(q) <= give) | (redink.dist(q) <= hair)
        for a, b in runs(ok & near):                                        # no room left to land before the curve ends anyway: straight on
            inside = a > 0 and b < len(q) and ok[a - 1] and ok[b]           # or just squeezed for a moment between two others
            if (b - a < 24 and not inside) or (inside and b - a < 130 and ink.dist(q[a:b]).min() > .40 and redink.dist(q[a:b]).min() > HAIR): near[a:b] = False
        for a, b in runs(ok & ~near):
            w = q[a:b]
            if arc(w)[-1] < least: continue
            if b < len(q) and near[b] and ok[b]: w = np.vstack([w, finish_end(q[b:b + 200], ok[b:b + 200], stop, hair)[1:]])
            if a > 0 and near[a - 1] and ok[a - 1]: w = np.vstack([finish_end(q[max(a - 200, 0):a][::-1], ok[max(a - 200, 0):a][::-1], stop, hair)[1:][::-1], w])
            pen.append(w)

    # the limbs of the strand run on unbroken while crease after crease takes over, and end on the last line
    L = np.arange(NECK + .5, ONE_L, .12); lo, hi = see.body(L)
    for b in (lo, hi):
        q = ROOT + L[:, None] * U + b[:, None] * V; ok = (np.abs(q) <= IN).all(1) & (redink.dist(q) > .16)
        c, d = runs(ok)[0]; edges.append(q[c:d]); ink.add(q[c:d])
    for kind, q, ok in sorted(raw, key=lambda t: -t[0]):
        new = []
        for c, d in runs(ok & vis(q) & (AX < ONE_L - 14)):                  # pieces shorter than 1.5 mm are noise of the buffer
            if d - c < 12 or AX[c] > 44: continue                           # and no crease begins inside the strand
            m = np.zeros(len(q), bool); m[c:d] = True; give_way(q, m, CLOSE, 12 if strand[c] else 3, new, .36)
        for w in new: edges.append(w); ink.add(w)
    def to_frame(q):
        """a curve that stops within 1.5 mm of the frame goes on to it"""
        for _ in range(2):
            t = q[-1] - q[-min(8, len(q))]; t = t / np.hypot(*t); gap = (IN - np.abs(q[-1])).min(); go = q[-1] + np.arange(1, 25)[:, None] * .12 * t
            out = np.flatnonzero((np.abs(go) > IN).any(1))
            if 0 < gap < 1.5 and len(out): q = np.vstack([q, go[:out[0]]])
            q = q[::-1]
        return q
    edges = [to_frame(q) for q in join(edges)]; ink = Ink()
    for w in edges: ink.add(w)
    rim_b = cKDTree(np.vstack(ink.p)); rim_r = cKDTree(np.vstack(redink.p)); rim = cKDTree(np.vstack(ink.p + redink.p))

    # --- the broad face of each pleat: moments across it, tile by tile, to the very end
    sg = np.linspace(0, 1, 160); sub = np.arange(0, len(E), 4); Es = E[sub]; black, red, rays = [], [], []; STAT = {}
    front = lambda i, f, j: SIGN * (faces[i][0][j] + (faces[i][1] - faces[i][0])[j] * f) > 0

    def moment(i, e, kept, gap):
        """the line across pleat face i at the moment e, cut at folds in front; one or more straight pieces"""
        a, b = place(e, SEC[i]), place(e, SEC[i + 1]); n = max(8, int(np.hypot(*(b - a)) / .05)); f = np.linspace(0, 1, n)
        q = a + (b - a) * f[:, None]; j = min(np.searchsorted(E, e), len(E) - 1); out = []
        ok = see(q, np.full(n, j), NEAR, True) if strand[j] else see(q, np.full(n, j), 6) & ~see.halo(q)
        for x, y in runs(ok & front(i, f, j)):
            def reach(e, step):                                    # run on till the line touches the edge that hides the rest
                w = q[e:e + 40 * step:step] if e + 40 * step >= 0 else q[e::step]
                if not 0 <= e + step < len(q) or see.halo(q[e + step][None])[0]: return e
                hit = np.flatnonzero(rim.query(w)[0] < TOUCH); return e + step * int(hit[0]) if len(hit) else e
            x, y = reach(x, -1) if x else x, reach(y - 1, 1) + 1; z = q[x:y]
            d = rim.query(z, distance_upper_bound=3)[0]; on = np.flatnonzero(d > gap)
            if len(on) < 8: continue
            z = z[max(on[0] - 1, 0):on[-1] + 2]
            if kept:
                g = runs(seg_dist(z, np.array(kept)) > CLOSE + .025)
                if not g: continue
                g = max(g, key=lambda t: t[1] - t[0])
                if len(z) - (g[1] - g[0]) > 44: STAT["cut"] += 1; z = z[g[0]:g[1]]       # nearer than CLOSE for more than 2.2 mm
            if np.hypot(*(z[-1] - z[0])) < (1.35 if strand[j] else 1.2) or min((IN - np.abs(z)).max(0)) < .5: continue      # too short to draw, or only skims the frame
            out.append(z[[0, -1]])
        return out

    def pairs(lines, rim):
        """Two neighbours in one stroke where both end on the same crease: the step from one to the other lies in the crease's own ink.
        `finish` keeps every half millimetre of a stroke, so each corner is put on a whole half millimetre (by a spur of < .25 mm back
        along the line itself): the corner stays square and stays on the crease."""
        out, i = [], 0
        def corner(path, p):
            s = arc(np.array(path + [p]))[-1]; add = -s % .5; back = np.array(path[-1]) - p
            return path + [p, p + back / np.hypot(*back) * add / 2, p] if .01 < add < .49 and np.hypot(*back) > .3 else path + [p]
        while i < len(lines):
            a = lines[i]; i += 1
            if i < len(lines):
                b = lines[i]; best = None
                for m in (0, 1):
                    n = int(np.argmin(np.hypot(*(b - a[m]).T))); d, at = rim.query([a[m], b[n]]); g = np.hypot(*(a[m] - b[n]))
                    if d.max() < .12 and g < 1.6 and rim.query((a[m] + b[n]) / 2)[0] < .12 and np.abs(at[0] - at[1]) < 40: best = min(best or (9, 0, 0), (g, m, n))
                if best:
                    _, m, n = best; d, at = rim.query([a[m], b[n]]); path = corner([a[1 - m]], rim.data[at[0]]); path = corner(path, rim.data[at[1]]); out.append(np.array(path + [b[1 - n]])); i += 1; continue
            out.append(a)
        return out

    for i in range(1, 2 * N, 2):
        P = on_face(i, sg); G = place(Es[:, None], P[None]); D = (place(Es[:, None] + h, P[None]) - place(Es[:, None] - h, P[None])) / (2 * h)
        far = strand[sub]; ok = np.where(far[:, None], see(G, sub[:, None], NEAR, True), see(G, sub[:, None], 6) & ~see.halo(G))
        ok &= SIGN * (faces[i][0][sub, None] + (faces[i][1] - faces[i][0])[sub, None] * sg) > 0
        n = ok.sum(1); pick = lambda w, x: np.where(n > 3, w[np.arange(len(w)), np.clip(160 - 1 - (n * x).astype(int), 0, 159)], 0)
        t = G[:, -1] - G[:, 0]; t = t / np.hypot(*t.T)[:, None]; w = np.where(ok, np.abs(cross(D, t[:, None])), 0); w.sort(1)
        wide = pick(w, .08); S = np.r_[0, np.cumsum(.5 * (wide[1:] + wide[:-1]) * np.diff(Es))]
        for k in range(STEPS):
            lo, hi = np.interp([KE[k], KE[k + 1]], Es, S)
            if hi - lo < .1: continue
            dark = i == RED_FACE or (k + i // 2) % 2 or k >= SHUT
            pitch, most = (REDP, .8) if i == RED_FACE else (DARK + .06 * np.clip(k - SHUT + 2, 0, 2), 1.0) if dark else (PALE, 1.8)
            while True:                                            # as dense as it goes with every line whole
                m = max(1, int(round((hi - lo) / pitch))); kept, new, STAT["cut"] = [], [], 0
                u = np.interp(lo + (hi - lo) * np.arange(m + 1) / m, S + 1e-9 * np.arange(len(S)), Es); u[0], u[-1] = KE[k], KE[k + 1]
                for r in ruler(m):
                    if i == RED_FACE and u[r] > E[shut]: continue
                    z = moment(i, np.clip(u[r], E[0], E[-1]), kept, TOUCH)
                    kept += [(p[0], p[1]) for p in z]
                    if r or not k: new += [(r, p) for p in z]          # the first bound was drawn with the tile before
                if not STAT["cut"] or pitch * 1.07 > most: break
                pitch *= 1.07
            (red if i == RED_FACE else black).extend(pairs([p for _, p in sorted(new, key=lambda t: t[0])], rim_b if i != RED_FACE else rim_r) if dark else [p for _, p in new])

    # --- the folds between them: light rays along the pleat; where the fold narrows they land on their neighbours one by one
    for i in range(0, 2 * N, 2):
        p0, p1 = SEC[i], SEC[i + 1]; c0, c1 = faces[i]; C = place(E, p1 * one) - place(E, p0 * one); w = []
        for f in np.linspace(.08, .92, 8):                              # width across the rays, wherever the fold shows
            q = place(E, (p0 + (p1 - p0) * f) * one); t = np.gradient(q, axis=0)
            w.append((np.abs(cross(C, t)) / np.hypot(*t.T))[vis(q) & (SIGN * (c0 + (c1 - c0) * f) > 0)])
        w = np.concatenate(w)
        if len(w) < 20: continue
        want = np.quantile(w, .95) / RAY; m = min((6, 8, 12, 16, 24, 32), key=lambda v: abs(np.log(v / want)))
        for r in ruler(m)[2:]:
            if i == RED_FACE - 1: r = m - r                                # the longest rays keep to the black side of the fold

            q = place(E, (p0 + (p1 - p0) * r / m) * one); new = []
            ok = vis(q) & (SIGN * (c0 + (c1 - c0) * r / m) > 0) & (AX < ONE_L - 14)
            for a, b in runs(ok):
                if AX[a] > 44: ok[a:b] = False                              # no ray begins inside the strand
            give_way(q, ok, GIVE + FAN * (1 - r / m) + .15 * ease((AX - 8) / 8), 9, new)
            for z in map(to_frame, new): rays.append(z); ink.add(z)

    return {"layers": [("light rays", BLACK, tour(edges + rays)), ("moments", BLACK, tour(black)), ("one light", RED, tour(red_edges + red))],
            "bounds": (-W2, -H2, W2, H2)}
