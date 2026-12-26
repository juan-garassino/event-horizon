"""THREAD r06 opus-b, "Spun", finished: space inside the hole, gathered in pleats and spun into its last line.

Space at one moment r inside the horizon is a tube that is flat in itself: only its girth 2 pi r and its length are
physical, so its outline may be drawn as ANY closed curve of that girth. Here the outline is a pleated star. Every moment
is that same outline at its true girth 2 pi r, r = 1 + cos eta, turned by the angle light has gone round since the horizon
(phi = eta), at the true distance x = T sqrt(2/r - 1) = T tan(eta/2) of one hoop from the middle one. One scale for all.
Black across the broad face of a pleat: space at one moment. Black along a pleat (creases, narrow faces, strand): the
way light goes round. Tiles: equal steps of light time, 1/14 of the way. Red: the light that left the horizon between two
neighbouring creases, moment by moment; from the 12th step on its rays, and after half a turn one line, the last one.
"""
import sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw
from lens import *

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import physics as ph

N, VAL = 6, .62                        # pleats; depth of the valley between two crests
SC, T, TILT = 168.0, .0574, 37.0       # mm per M; comoving distance of the hoop (M); view off the axis (degrees)
HEAD, ROOT, PH0 = 194.0, np.array([62.0, 16.0]), -.35     # where the thread points; foot of the axis; first crease
STEPS, FLIP = 14, 12                   # tiles from horizon to last line; from this one on only light rays are left
DARK, PALE, REDP, RAY = .60, 1.4, .60, .60   # mm between lines: dark tile, pale tile, red, rays in the strand
CLOSE, MERGE, TOUCH, HAIR = .452, .475, .17, .47     # a line ends this near its neighbour / on an edge; bare hairline between red and black
RED_FACE, VOID = 1, 2.2                # which pleat; half width of the bare channel the thread runs in
STAT = dict(cut=0)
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


def girth_mm(L):
    """Width of the strand on paper, L mm down the axis: WID SC r, with r = 2 A^2 / (A^2 + L^2)."""
    return WID * SC * 2 * A * A / (A * A + L * L)


VOID_L = np.sqrt(WID * SC * A * A / VOID)                                 # the strand is 2 VOID wide here


def in_void(q):
    L, b = (q - ROOT) @ U, (q - ROOT) @ V
    return (L > VOID_L) & (np.abs(b) < VOID)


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
        s.B = s.low(np.asarray(im))
        im = Image.new("I", (1040, 900), -1); d = ImageDraw.Draw(im); Z = s.norm(P)
        for j in np.flatnonzero(E > 2.2): d.polygon([tuple(map(float, p)) for p in Z[j]], fill=int(j))
        s.Z = s.low(np.asarray(im))
    @staticmethod
    def low(a):
        from scipy.ndimage import minimum_filter
        return minimum_filter(a, 3)
    @staticmethod
    def norm(q):
        L, b = (q - ROOT) @ U, (q - ROOT) @ V
        return np.stack([L * 4, 450 + 800 * b / girth_mm(np.maximum(L, 1))], -1)
    def __call__(s, q, j, tol=8, strand=False):
        """q (..., 2) at moment index j (same leading shape): inside the frame and not hidden."""
        G, x = (s.Z, s.norm(q)) if strand else (s.B, (q + [W2, H2]) * Q)
        ix = np.floor(x).astype(int); ok = (ix >= 0).all(-1) & (ix[..., 0] < G.shape[1]) & (ix[..., 1] < G.shape[0]) & (np.abs(q) <= IN).all(-1)
        out = np.zeros(ok.shape, bool); out[ok] = G[ix[..., 1][ok], ix[..., 0][ok]] <= np.broadcast_to(j, ok.shape)[ok] + tol
        return out


def cross(a, b): return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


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


def longest(mask):
    r = runs(mask)
    return max(r, key=lambda t: t[1] - t[0]) if r else None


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
        if a in mate or b in mate or ra == rb or away[a] @ away[b] > -.98 or abs(cross(P[b] - P[a], away[a])) > side: continue
        mate[a], mate[b] = b, a; root[ra] = rb
    out, done = [], set()
    for e in range(2 * n):
        if e in mate or e // 2 in done: continue
        q = []
        while True:
            i = e // 2; done.add(i); n = strokes[i] if e % 2 == 0 else strokes[i][::-1]
            if q:                                                      # ease the small side step (about a pen width) out over 9 mm
                t = -away[e]; off = q[-1][-1] - n[0]; off = off - (off @ t) * t; x = np.r_[0, np.cumsum(np.hypot(*np.diff(n, axis=0).T))] / 9
                n = n + off * np.where(x < 1, 1 - x * x * (3 - 2 * x), 0)[:, None]
            q.append(n); e = mate.get(e ^ 1)
            if e is None: break
        out.append(np.vstack(q))
    return out


def tour(strokes):
    """Nearest next end first, to shorten pen-up travel."""
    a0 = np.array([q[0] for q in strokes]); z0 = np.array([q[-1] for q in strokes]); left = np.ones(len(a0), bool); pos = np.array([-W2, H2]); out = []
    for _ in range(len(a0)):
        a = np.where(left, np.hypot(*(a0 - pos).T), 1e9); z = np.where(left, np.hypot(*(z0 - pos).T), 1e9)
        i = int(np.argmin(np.minimum(a, z))); left[i] = False
        out.append(strokes[i] if a[i] <= z[i] else strokes[i][::-1]); pos = out[-1][-1]
    return out


class Ink:
    """Curves already drawn; a new one gives way where it runs closer than `gap` to them."""
    def __init__(s): s.p = []
    def add(s, q): s.p.append(densify(q, .1)); s.t = None
    def dist(s, q):
        if not s.p: return np.full(len(q), 9.)
        if s.t is None: s.t = cKDTree(np.vstack(s.p))
        return s.t.query(q, distance_upper_bound=5)[0]


def piece():
    see = Seen(); J = np.arange(len(E)); one = np.ones((len(E), 1)); h = 1e-5; flip = KE[FLIP]
    strand = E >= flip
    def vis(q, tol=8):
        """visible part of a curve that lives through all moments E"""
        return np.where(strand, see(q, J, 40, True), see(q, J, tol) & ~in_void(q))

    # --- edges: creases (light rays) and the limbs where a pleat turns away from the eye
    faces, raw = {}, []
    for i in range(2 * N):
        p0, p1 = SEC[i], SEC[i + 1]; C = place(E, p1 * one) - place(E, p0 * one)
        dv = lambda p: (place(E + h, p * one) - place(E - h, p * one)) / (2 * h)
        c0, c1 = cross(dv(p0), C), cross(dv(p1), C); faces[i] = (c0, c1)
        raw.append((0, place(E, p0 * one), np.ones(len(E), bool)))
        s = c0 / (c0 - c1); ok = (s > 0) & (s < 1)
        raw.append((1, place(E, p0 + (p1 - p0) * np.where(ok, s, 0)[:, None]), ok))
    SIGN = np.sign(sum((a + b)[len(E) // 2] for a, b in faces.values()))

    # --- the last line: one ray of the red pleat, the one that faces the eye at the end
    best = (9, 9)
    for f in np.linspace(.12, .88, 39):
        p = SEC[RED_FACE] + (SEC[RED_FACE + 1] - SEC[RED_FACE]) * f; q = place(E, p * one); w = vis(q)
        best = min(best, (round(1 - w[strand & (np.abs(q) <= IN).all(1)].mean(), 2), abs((q[-1] - ROOT) @ V), f))
    last = place(E, (SEC[RED_FACE] + (SEC[RED_FACE + 1] - SEC[RED_FACE]) * best[2]) * one); v = vis(last)

    # --- the two limbs of the strand, read off its own silhouette: they run on unbroken while crease after crease takes over
    limbs = []; cols = np.arange(4 * 66, see.Z.shape[1]); L = (cols + .5) / 4
    for side in (0, -1):
        px = np.array([np.flatnonzero(see.Z[:, c] >= 0)[side] for c in cols]) + (1 if side else 0)
        y = np.polyval(np.polyfit(1 / L, px, 5), 1 / L)                     # a smooth curve through the pixels
        limbs.append(ROOT + L[:, None] * U + ((y - 450) / 800 * girth_mm(L))[:, None] * V)

    edges, ink, redink = [], Ink(), Ink()
    redink.add(last[v & strand])
    for q in limbs:
        q = q[(np.abs(q) <= IN).all(1) & (redink.dist(q) > HAIR)]; edges.append(q); ink.add(q)
    for kind, q, ok in sorted(raw, key=lambda t: -t[0]):
        for a, b in runs(ok & vis(q)):
            if b - a < 12: continue
            w = q[a:b]; far = (ink.dist(w) > CLOSE) & (redink.dist(w) > HAIR)
            for c, d in runs(far):
                if d - c > 25: edges.append(w[c:d])
        ink.p = [densify(w, .1) for w in edges]; ink.t = None
    rim = cKDTree(np.vstack(ink.p))

    # --- the broad face of each pleat: moments across it, tile by tile. The narrow face: light rays along it
    sg = np.linspace(0, 1, 160); sub = np.arange(0, len(E), 4); Es = E[sub]; black, red, rays = [], [], []
    front = lambda i, f, j: SIGN * (faces[i][0][j] + (faces[i][1] - faces[i][0])[j] * f) > 0

    def moment(i, e, kept, gap):
        """the line across pleat face i at the moment e, cut at folds in front; one or more straight pieces"""
        a, b = place(e, SEC[i]), place(e, SEC[i + 1]); f = np.linspace(0, 1, max(8, int(np.hypot(*(b - a)) / .06)))
        q = a + (b - a) * f[:, None]; j = min(np.searchsorted(E, e), len(E) - 1); out = []
        for x, y in runs(see(q, np.full(len(q), j), 6) & ~in_void(q) & front(i, f, j)):
            z = full = q[x:y]; d = rim.query(z, distance_upper_bound=3)[0]; on = np.flatnonzero(d > gap)
            if len(on) < 8: continue
            m = len(z) // 2; tail = np.arange(len(z)); lim = max(gap, .08)
            hit = np.flatnonzero((d <= lim) & (tail > m) & (tail > len(z) - 14)); on = on[on < hit[0]] if len(hit) else on
            hit = np.flatnonzero((d <= lim) & (tail < m) & (tail < 14)); on = on[on > hit[-1]] if len(hit) else on
            if len(on) < 8: continue
            z = z[on[0]:on[-1] + 1]
            if kept:
                g = longest(seg_dist(z, np.array(kept)) > CLOSE)
                if g is None: continue
                STAT["cut"] += (g[1] - g[0]) < len(z) - 6; z = z[g[0]:g[1]]
            if len(z) < 25 or min((IN - np.abs(z)).max(0)) < .5: continue      # shorter than 1.5 mm, or only skims the frame
            out.append(np.array([z[0], z[-1], full[0], full[-1]]))
        return out

    def serpent(lines):
        """Pen down from one moment to the next where both end on the same drawn crease: the step lies on the crease's own ink."""
        out, cur = [], None
        for z in lines:                                                # z: two inked ends, then the same two ends on the crease itself
            d, at = rim.query(z[2:4]); foot = rim.data[at]; s = None
            if cur is not None and end is not None:
                s = int(np.argmin(np.hypot(*(foot - end).T)))
                if d[s] > .3 or np.hypot(*(foot[s] - end)) > 2.4 or rim.query((foot[s] + end) / 2)[0] > .08: s = None
            if s is None:
                if cur is not None: out.append(np.array(cur))
                s = int(d[1] > d[0]); cur = [z[s]]                 # start at the end that is off the crease
            else: cur += [end, foot[s]]
            cur.append(z[1 - s]); end = foot[1 - s] if d[1 - s] < .3 else None
        if cur is not None: out.append(np.array(cur))
        return out

    # a pleat that is still in front on the strand turns to light rays at FLIP; the others keep their moments to the end
    deep = (E > KE[FLIP]) & (A * np.tan(E / 2) > 62)
    turns = {i: any((vis(place(E, (SEC[i] + (SEC[i + 1] - SEC[i]) * f) * one)) & front(i, f, slice(None)) & deep).any() for f in (.1, .3, .5, .7, .9)) for i in range(2 * N)}

    for i in range(2 * N):
        P = SEC[i] + (SEC[i + 1] - SEC[i]) * sg[:, None]
        G = place(Es[:, None], P[None]); D = (place(Es[:, None] + h, P[None]) - place(Es[:, None] - h, P[None])) / (2 * h)
        ok = see(G, sub[:, None], 6) & ~in_void(G) & (SIGN * (faces[i][0][sub, None] + (faces[i][1] - faces[i][0])[sub, None] * sg) > 0)
        n = ok.sum(1); pick = lambda w, x: np.where(n > 3, w[np.arange(len(w)), np.clip(160 - 1 - (n * x).astype(int), 0, 159)], 0)
        if i % 2:                                                      # broad face
            t = G[:, -1] - G[:, 0]; t = t / np.hypot(*t.T)[:, None]; w = np.where(ok, np.abs(cross(D, t[:, None])), 0); w.sort(1)
            wide = pick(w, .08)
            S = np.r_[0, np.cumsum(.5 * (wide[1:] + wide[:-1]) * np.diff(Es))]
            for k in range(FLIP if turns[i] else STEPS):
                lo, hi = np.interp([KE[k], KE[k + 1]], Es, S)
                if hi - lo < .1: continue
                dark = i == RED_FACE or (k + i // 2) % 2 or k >= FLIP
                pitch, most = (REDP, .8) if i == RED_FACE else (DARK, 1.0) if dark else (PALE, 1.8)
                while True:                                            # as dense as it goes with every line whole
                    m = max(1, int(round((hi - lo) / pitch))); kept, new, STAT["cut"] = [], [], 0
                    u = np.interp(lo + (hi - lo) * np.arange(m + 1) / m, S + 1e-9 * np.arange(len(S)), Es); u[0], u[-1] = KE[k], KE[k + 1]
                    for r in ruler(m):
                        z = moment(i, max(u[r], E[0]), kept, HAIR if i == RED_FACE else TOUCH)
                        kept += [(p[0], p[1]) for p in z]
                        if r or not k: new += [(r, p) for p in z]          # the first bound was drawn with the tile before
                    if not STAT["cut"] or pitch * 1.07 > most: break
                    pitch *= 1.07
                if i == RED_FACE: red.extend(p[:2] for _, p in new)
                elif dark: black.extend(serpent([p for _, p in sorted(new, key=lambda t: t[0])]))
                else: black.extend(p[:2] for _, p in new)

    # --- light rays along the strand, and along the red pleat from the frame to the last line
    def along(i, pitch, start, book, pen, gap):
        """light rays along pleat face i from the moment `start` on; where the face narrows they stop one by one on a neighbour"""
        p0, p1 = SEC[i], SEC[i + 1]; c0, c1 = faces[i]; C = place(E, p1 * one) - place(E, p0 * one); w = []
        for f in np.linspace(.08, .92, 8):                              # width across the rays, wherever the face shows
            q = place(E, (p0 + (p1 - p0) * f) * one); t = np.gradient(q, axis=0)
            w.append((np.abs(cross(C, t)) / np.hypot(*t.T))[(E >= start) & vis(q) & (SIGN * (c0 + (c1 - c0) * f) > 0)])
        w = np.concatenate(w)
        if len(w) < 20: return
        m = max(2, int(np.ceil(np.quantile(w, .999 if start else .9) / pitch)))
        for r in ruler(m)[2:]:
            q = place(E, (p0 + (p1 - p0) * r / m) * one)
            ok = (E >= start) & vis(q) & (SIGN * (c0 + (c1 - c0) * r / m) > 0)
            give = np.where(strand, CLOSE, MERGE); near = (rim.query(q)[0] <= np.maximum(gap, give)) | (book.dist(q) <= give)
            for a, b in runs(ok & ~near):
                L = np.hypot(*np.diff(q[a:b], axis=0).T).sum(); gave = (a > 0 and ok[a - 1] and near[a - 1]) or (b < len(ok) and ok[b] and near[b])
                if L > (6 if gave else 1.6): pen.append(q[a:b]); book.add(q[a:b])      # no short piece between two neighbours

    one_light = [last[v & strand]]; redink.p = []; redink.add(one_light[0]); along(RED_FACE, RAY, flip, redink, one_light, HAIR)
    sb = Ink(); sb.add(last[v & strand])
    for i in range(2 * N):
        if i != RED_FACE and (turns[i] or i % 2 == 0): along(i, RAY, flip if i % 2 else 0, sb, rays, 0)
    return {"layers": [("light rays", BLACK, tour(join(edges + rays))), ("moments", BLACK, tour(black)), ("one light", RED, tour(red) + tour(join(one_light)))],
            "bounds": (-W2, -H2, W2, H2)}
