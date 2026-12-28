"""ALL SIDES AT ONCE, round 7. One Schwarzschild hole and its thin disk seen from several sides at once, in one field.

World unit = 1 mm (267 x 180, y up). Three folded planes are ruled with straight threads; F is ONE function over all of
them, and every plane line is a level line of F. On each plane F labels straight lines of that disk plane seen through the
lens at a stated angle; at a fold the labels of the two planes are matched, so a thread leaves one plane and goes on as
a line of the next. Both disks are places where F is constant, so threads part round them. The large disk is one set of
closed orbits whose viewing angle changes along the orbit, 80 deg (edge-on) at the left to 56 deg at the right."""
from lens import *
from field import *
import contourpy
from scipy.ndimage import gaussian_filter, map_coordinates, zoom
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

OCHRE, BLUE, RED_ = "#c07a1e", "#1f4a86", "#c8102e"
W0, H0, P = 267.0, 180.0, 0.5                               # sheet, gap between the passes of a contour
LENS = {i: Lens(i, wide=True) for i in (30, 60, 80)}
TURN = np.linspace(0, 2 * np.pi, 1441)
rad = np.radians
E1, S1, E2, S2 = np.array((100., 104.)), 4.65, np.array((204., 66.)), 3.1


RIGHT = 56.0


def ease(x):
    x = np.clip(x, 0, 1); return x ** 3 * (10 - 15 * x + 6 * x * x)


class View:
    """The disk plane round a hole at E, S mm per M, seen `incl` degrees from its axis, rolled on the sheet."""
    def __init__(self, E, S, incl, roll):
        self.E, self.S, self.c, self.L = E, S, np.cos(rad(incl)), LENS[incl]
        t = rad(roll); self.R = np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])
        self.rr = np.geomspace(6.0001, 159.9, 260); self.aa = np.linspace(0, 2 * np.pi, 721)
        A, R = np.meshgrid(self.aa, self.rr, indexing="ij")
        t = gaussian_filter1d(self.L.b(0, A.ravel() + np.pi / 2, R.ravel()).reshape(A.shape)[:-1], 2, axis=0, mode="wrap")
        self.tab = np.vstack([t, t[:1]])

    def see(self, p):
        r = np.clip(np.hypot(*p.T), 6.0001, 159.9); f = np.arctan2(p[:, 1], p[:, 0])
        return self.E + self.S * self.L.image(0, np.arctan2(np.sin(f) * self.c, np.cos(f)) + np.pi / 2, r) @ self.R

    def disk(self, q):
        """Sheet points -> disk plane (M), by inverting b(alpha, r)."""
        q = (np.atleast_2d(np.asarray(q, float)) - self.E) / self.S @ self.R.T
        a = np.mod(np.arctan2(q[:, 1], q[:, 0]), 2 * np.pi); b = np.hypot(*q.T)
        k = a / self.aa[1]; i = np.minimum(k.astype(int), 719); w = k - i; r = np.empty(len(q))
        for s in range(0, len(q), 20000):
            j = slice(s, s + 20000); T = self.tab[i[j]] * (1 - w[j])[:, None] + self.tab[i[j] + 1] * w[j][:, None]
            m = np.clip((T < b[j][:, None]).sum(1), 1, 259); u = np.arange(len(m))
            lo, hi = T[u, m - 1], T[u, m]; t = np.clip((b[j] - lo) / (hi - lo), 0, 1)
            r[j] = self.rr[m - 1] * (1 - t) + self.rr[m] * t
        f = np.arctan2(np.sin(a) / self.c, np.cos(a))
        return np.column_stack([r * np.cos(f), r * np.sin(f)])

    def edge(self, a, b, n=500):
        """The straight edge of the plane whose ends are seen at the sheet points a and b."""
        d = self.disk([a, b]); return smooth(self.see(d[0] + (d[1] - d[0]) * np.linspace(0, 1, n)[:, None]), 1.0)

    def pane(self, corners):
        s = [self.edge(a, b) for a, b in zip(corners, corners[1:] + corners[:1])]
        return np.vstack([x[:-1] for x in s] + [s[0][:1]])

    def pencil(self, low, high):
        """Straight threads of the plane: a label that is 0 on the line `low`, 1 on `high` (each two sheet points), and
        constant on every line through their meeting point."""
        def line(ab):
            a, b = self.disk(ab); n = np.array([-(b - a)[1], (b - a)[0]]); n /= np.hypot(*n); return n, n @ a
        (n0, c0), (n1, c1) = line(low), line(high)
        def label(q):
            d = self.disk(q); u, v = d @ n0 - c0, c1 - d @ n1
            s = u + v; return np.where(s > 1e-3, u / np.maximum(s, 1e-3), 9.0 * np.sign(u))
        return label


def orbit(r, turn=TURN, left=80.0, right=RIGHT, roll=-14.0):
    """The orbit of radius r round the large hole, each point seen from its own angle. Returns points and 1 + z there."""
    f = turn; i = rad(left + (right - left) * ease((np.cos(f) + 0.45) / 1.45))
    g = np.arcsin(np.clip(np.sin(f) * np.sin(i) / np.sin(rad(80)), -1, 1))       # b depends only on r and the swept angle
    b = LENS[80].b(0, np.arctan2(np.sin(g) * np.cos(rad(80)), np.cos(g)) + np.pi / 2, np.full(len(f), max(r, 6.0001)))
    b = np.r_[gaussian_filter1d(b[:-1], 9, mode="wrap"), 0]; b[-1] = b[0]
    a = np.arctan2(np.sin(f) * np.cos(i), np.cos(f)); t = a + rad(roll)
    z = (1 + r ** -1.5 * b * np.sin(i) * np.cos(a)) / np.sqrt(1 - 3 / r)
    return E1 + S1 * b[:, None] * np.column_stack([np.cos(t), np.sin(t)]), z


def inside(poly, q): return MPath(poly).contains_points(q)


def away(curve, q):
    """Distance to a curve, positive on its right-hand side."""
    c = densify(curve, 0.2); t = np.gradient(c, axis=0); d, j = cKDTree(c).query(q)
    return d * np.sign((q - c[j])[:, 0] * t[j, 1] - (q - c[j])[:, 1] * t[j, 0] + 1e-12)


def settle(F, bodies, value):
    """F changed as smoothly as possible (Laplace) so that it equals `value` on the bodies; far away it stays F."""
    fixed = bodies.copy(); fixed[[0, -1]] = True; fixed[:, [0, -1]] = True
    D = np.where(bodies, value - F, 0.0); free = ~fixed; idx = -np.ones(F.shape, int); idx[free] = np.arange(free.sum())
    r, c = np.nonzero(free); k = idx[r, c]; m = 4.0 + 0.0004
    rows, cols, vals, rhs = [k], [k], [np.full(len(k), m)], np.zeros(len(k))
    for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        j = idx[r + dr, c + dc]; a = j >= 0
        rows.append(k[a]); cols.append(j[a]); vals.append(np.full(a.sum(), -1.0)); rhs[~a] += D[(r + dr)[~a], (c + dc)[~a]]
    A = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(k),) * 2)
    D[free] = spsolve(A.tocsc(), rhs); return F + D


def land(F, d, reach, shift):
    """Level lines that reach the edge d = 0 turn within `reach` mm and touch it tangentially: the edge is their envelope."""
    t = np.clip(d / reach, 0, 1); return F + shift * (1 - np.sqrt(np.clip(1 - (1 - t) ** 2, 0, 1)))


H = 0.2
XS, YS = np.arange(-8, W0 + 8, H), np.arange(-8, H0 + 8, H)
GX, GY = np.meshgrid(XS, YS)
CX, CY = np.meshgrid(XS[::3], YS[::3])                      # the solve runs on a coarser grid
Q = np.column_stack([CX.ravel(), CY.ravel()])


NX = 700                                                    # first grid column of the night plane


def at(F, p): return map_coordinates(F, [(p[:, 1] - YS[0]) / H, (p[:, 0] - XS[0]) / H], order=1, mode="nearest")


def fine(F):
    out = map_coordinates(F, [((GY - YS[0]) / (3 * H)).ravel(), ((GX - XS[0]) / (3 * H)).ravel()], order=3, mode="nearest")
    return out.reshape(GX.shape)


NT, CD = 87, 0.71                                           # threads on the blue plane; the share of them passing below
LEFT = ((4., 130.), (15., 34.))                             # the blue plane's left edge
FOOT, TIP = (53., 12.), (264., 5.)
FOLD_N = ((140., 177.), (147., 69.))                        # night plane: left fold, upper right corner, melting lower corner
CORNER, DRIP = (256., 147.), (231., 38.)


def leaf(a, r=(6.2, 14.5), span=41.0, mid=-8.0):
    """Closed curves on the disk seen in the GHOST image (light that went round the back), below the hole; a = 1 the outer."""
    al = rad(mid + a * span * np.cos(TURN)); m, h = np.log(r[1] / r[0]) / 2, np.sqrt(r[0] * r[1])
    rr = h * np.exp(m * a * np.sin(TURN) * np.cos((al - rad(mid)) / 1.6)); b = LENS[80].b(1, al, np.maximum(rr, 6.0001)); t = al - np.pi / 2 + rad(-14)
    q = E1 + S1 * b[:, None] * np.column_stack([np.cos(t), np.sin(t)]); return smooth(np.vstack([q[:-1], q[:1]]), 0.6)


# the white rest between the forms: threads hang below it from the ghost image to the small disk (drawn by hand)
REST = smooth(np.array([(84, 78), (100, 65), (114, 59), (130, 56), (148, 55), (166, 55), (175, 50), (184, 62), (160, 86), (120, 84), (84, 78.)]), 4.0)


def field():
    """The one function F (threads counted from the lowest)."""
    big, blue = View(E1, S1, 60, -14), View(E1, S1, 80, -8)
    small = View(E2, S2, 60, 12)
    B = blue.pencil((LEFT[1], FOOT), (LEFT[0], (172., 134.)))
    N = small.pencil((FOLD_N[1], (238., 20.)), (FOLD_N[0], CORNER))
    T = big.pencil((FOOT, TIP), ((66., 88.), TIP))
    fn = small.edge(*FOLD_N); ft = big.edge((63., 99.), FOOT)
    def match(label, fold):
        """Relabel the threads of a plane so that along the fold they carry the blue plane's numbers."""
        b, l = B(fold), label(fold); o = np.argsort(l); l, b = l[o], np.maximum.accumulate(b[o])
        l = l + np.arange(len(l)) * 1e-9; s0 = s1 = (b[-1] - b[0]) / (l[-1] - l[0])
        return lambda q: (lambda v: np.where(v < l[0], b[0] + s0 * (v - l[0]), np.where(v > l[-1], b[-1] + s1 * (v - l[-1]), np.interp(v, l, b))))(np.clip(label(q), -0.6, 1.8))
    b = np.clip(B(Q), -0.6, 1.8); n, t = np.maximum(match(N, fn[fn[:, 1] > 104])(Q), CD), np.minimum(match(T, ft[ft[:, 1] < 88])(Q), CD)
    wn = ease((away(fn, Q) * -1 + 16) / 34); wt = ease((away(ft, Q) * -1 + 14) / 44)
    upper = ease((Q[:, 1] - np.interp(Q[:, 0], (60, 165, 204, 237, 267), (112, 80, 62, 32, 13)) + 8) / 16)
    a1, a2 = wn * upper, wt * (1 - upper); F = b * (1 - a1 - a2) + n * a1 + t * a2
    F = gaussian_filter(F.reshape(CX.shape), 2.0)
    out = orbit(13.4)[0]; hole = E1 + (S1 * BC + 0.8) * np.column_stack([np.cos(TURN), np.sin(TURN)])
    face = View(E2, S2, 30, 30).see(11.1 * np.column_stack([np.cos(TURN), np.sin(TURN)]))
    bodies = (inside(out, Q) | inside(hole, Q) | inside(face, Q) | inside(leaf(1.12), Q) | inside(REST, Q)).reshape(CX.shape)
    F = NT * settle(F, bodies, CD)
    return fine(gaussian_filter(F, 0.8)), dict(fn=fn, ft=ft, out=out, hole=hole, face=face, small=small, big=big, blue=blue)



def cuts(q, keep):
    """The runs of a line where keep holds."""
    return [q[a:b] for a, b in runs(keep) if b - a > 4]


def join(tagged, gap, reach=4.2, minlen=9.0, touch=0.22, spear=False):
    """field.merge with tags. A later line that comes closer than `gap` to an earlier one leans onto that one line over
    `reach` mm and ends on it, pen beside pen, at about 5 degrees. The gap differs a little from line to line, so the
    joins are spread out and never stand in a row."""
    step, kept, pool, owner, trees, tree = 0.12, [], [], [], [], None
    for n, (tag, q) in enumerate(tagged):
        p = densify(q, step); shut = np.hypot(*(p[0] - p[-1])) < 0.3
        if len(p) * step < minlen: continue
        if tree is None: parts = [p]
        else:
            own = gap * (1 + 0.3 * (n * 0.618 % 1)); own = own * (1 + 0.9 * ease((p[:, 0] - 225) / 32) * (p[:, 1] < 42)) if spear else np.full(len(p), own); free = tree.query(p)[0] >= own
            if shut and not free.all() and free.any(): i = int(np.argmin(free)); p, free = np.vstack([p[i:-1], p[:i + 1]]), np.r_[free[i:-1], free[:i + 1]]
            parts = []
            for a, b in runs(free):
                if (b - a) * step < minlen: continue
                c = p[a:b].copy()
                for hit in (a > 0, b < len(p)):
                    if hit:
                        k = min(int(reach / step * max(own.max() / gap / 1.15, 1) ** (own[a] > 1.35 * gap if hit else 0)), len(c) // 2); host = trees[owner[tree.query(c[0])[1]]]; d, j = host.query(c[:k])
                        far = d > 2.2 * own.max(); k = max(int(np.argmax(far)), 2) if far.any() else k; d, j = d[:k], j[:k]
                        want = touch + (d - touch) * np.sin(np.pi / 2 * np.linspace(0, 1, k)); near = host.data[j]
                        c[:k] = near + (c[:k] - near) * (want / np.maximum(d, 1e-6))[:, None]; c = smooth(c, 0.5)
                    c = c[::-1]
                parts.append(c)
        for c in parts: kept.append((tag, c)); c = densify(c, step); owner += [len(trees)] * len(c); trees.append(cKDTree(c)); pool.append(c)
        if parts: tree = cKDTree(np.vstack(pool))
    return kept


def swell(q, side, spans):
    """A contour: the line itself and shorter passes beside it, each leaving its neighbour and coming back to it tangentially."""
    p = smooth(densify(q, 0.2), 0.8); t = np.gradient(p, axis=0); t = gaussian_filter1d(t / np.maximum(np.hypot(*t.T), 1e-9)[:, None], 6, axis=0)
    n = np.column_stack([-t[:, 1], t[:, 0]]) * side; L = len(p) * 0.2; u = np.arange(len(p)) * 0.2; out = [p]
    for a, b, k in spans:
        a, b = L * a, L * b; m = (u >= a) & (u <= b); e = np.minimum(u - a, b - u)[m]
        off = (k - 1) * P + 0.27 + (P - 0.27) * np.sin(np.pi / 2 * np.clip(e / 4.5, 0, 1)); out.append(p[m] + n[m] * off[:, None])
    return out


def onto(c, outline, back, along):
    """The curve c, whose last point is near a closed outline, bent over its last `back` mm to end on it tangentially."""
    c = densify(c, 0.2); shut = np.allclose(outline[0], outline[-1]); o = densify(outline, 0.2)[:-1]; d, j = cKDTree(o).query(c); i = int(np.argmax(d < 0.3)) if (d < 0.3).any() else len(c) - 1
    j = j[i]; m = j + int(along / 0.2); e = o[m % len(o) if shut else np.clip(m, 0, len(o) - 1)]; a = max(i - int(back / 0.2), 0); w = np.linspace(0, 1, 60)[:, None]
    return np.vstack([c[:a], (1 - w) ** 2 * c[a] + 2 * w * (1 - w) * o[j] + w ** 2 * e])


def ring_contour(q, n, grow=0.0):
    """Closed contour of n passes going outwards."""
    p = densify(q, 0.2)[:-1]; t = np.roll(p, -2, 0) - np.roll(p, 2, 0); t = gaussian_filter1d(t / np.hypot(*t.T)[:, None], 4, axis=0, mode="wrap")
    s = np.sign((p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]).sum()); m = np.column_stack([t[:, 1], -t[:, 0]]) * s
    return [np.vstack([c, c[:1]]) for c in (p + m * (k * P + grow) for k in range(n))]


def dark(mask_of, near, far):
    """Closed loops that fill the visible part of the hole; tightest at the rim. mask_of(points) = visible."""
    X, Y = np.meshgrid(np.arange(70, 130, 0.15), np.arange(74, 134, 0.15)); q = np.column_stack([X.ravel(), Y.ravel()])
    m = mask_of(q).reshape(X.shape); out = []
    e = max(contourpy.contour_generator(X, Y, gaussian_filter(m.astype(float), 1.5)).lines(0.5), key=len)
    return soft_fill(smooth(e, 0.7), near, far)


def piece():
    F, s = field(); ink = {k: [] for k in "bokr"}
    fn, ft, blue, big, small = (s[k] for k in ("fn", "ft", "blue", "big", "small"))
    longer = lambda a, b, e: (tuple(np.array(a) - e * (np.array(b) - a)), tuple(np.array(b) + e * (np.array(b) - a)))
    left = blue.edge(*longer(*LEFT, 0.05))[::-1]; right = small.edge(*longer(CORNER, DRIP, 0.04))            # d > 0 inside
    dl, dr, dn = (away(e, np.column_stack([CX.ravel(), CY.ravel()])).reshape(CX.shape) for e in (left[::-1], right[::-1], fn))
    if at(fine(dl), np.array([[60., 90.]]))[0] < 0: dl = -dl
    if at(fine(dr), np.array([[200., 110.]]))[0] < 0: dr = -dr
    if at(fine(dn), np.array([[200., 110.]]))[0] < 0: dn = -dn
    dl, dr, dn = fine(dl), fine(dr), fine(dn)
    top = at(F, np.array([FOLD_N[0]]))[0]; c0 = NT * CD; hm = lambda x, y: np.clip(x, 0, None) * np.clip(y, 0, None) / np.maximum(np.clip(x, 0, None) + np.clip(y, 0, None), 1e-6)
    fan = lambda v, slow, fast, steep=3.0: 1.0 * hm(0.95 * np.abs(v - slow) * (np.sign(fast - slow) * (v - slow) > 0), steep * np.abs(fast - v) * (np.sign(fast - slow) * (fast - v) > 0))
    soft = lambda x, m: m * np.tanh(x / m)
    Fb = land(F, dl, 9.0, -soft(fan(F, 0, NT), 7.0))                      # blue threads hang from the left edge
    Fn = land(land(F, dr, 17.0, soft(fan(F, top, c0), 11.0)), dn, 7.0, fan(F, top, NT, 9.0))
    light = View(E1, S1, 60, 8).pane([(47, 174), (178, 151), (156, 34), (86, 2)]); has = lambda q: inside(light, q)
    face, out = s["face"], s["out"]
    gb, gn = (contourpy.contour_generator(XS, YS, G) for G in (Fb, Fn))
    def level(g, c): return [smooth(q, 0.6) for q in g.lines(float(c)) if len(q) > 30]
    lines = []
    split = 134.0                                                              # both fields are equal here: join the halves
    G = np.where(GX < 100, Fb, Fn); gg = contourpy.contour_generator(XS, YS, G)
    order = lambda n: [i for k in (4, 2, 1) for i in range(n) if i % k == 0 and (k == 4 or i % (2 * k))]
    lo_max, hi_min = c0 - 2.6, c0 + 0.8
    in_all = lambda q: (at(dl, q) > 0.0) & (at(dr, q) > 0.0) & (q[:, 1] > 44)
    for i in order(int(top) + 1):
        if i == 0 or lo_max < i < hi_min or i >= top - 1.5: continue
        for q in level(gg, i):
            if np.allclose(q[0], q[-1]): continue
            q = densify(q, 0.2)
            if i < c0: keep = (at(dl, q) > 0) & (q[:, 0] < TIP[0] - 1)
            elif i < NT: keep = in_all(q)
            else: keep = in_all(q) & (at(dn, q) > 0)
            lines += [((i, 1), c) for c in cuts(q, keep)]
    for f in (0.5, 0.25, 0.75):                                                # night: more threads start from their neighbours at the fold
        for i in range(int(c0) + 1, int(top) + 1):
            if i + f >= top - 1.5 or i + f < hi_min: continue
            wide = (22 if f == 0.5 else 34) * (0.55 + 0.9 * (i * 0.618 % 1)); fall = (f - 1 if f > 0.5 else f) * (1 - ease(dn[:, NX:] / wide))
            for q in level(contourpy.contour_generator(XS[NX:], YS, Fn[:, NX:] + fall), i + f):
                q = densify(q, 0.2); lines += [((i, f), c) for c in cuts(q, in_all(q) & (at(dn, q) > 1.0))]
    def longest(c, keep, field_=gg):
        r = [x for q in level(field_, c) for x in cuts(densify(q, 0.2), keep(densify(q, 0.2)))]; return max(r, key=len)
    face_out = View(E2, S2, 30, 30).see(10.5 * np.column_stack([np.cos(TURN), np.sin(TURN)]))
    def onto_last(c, o, back, along):                                       # the outline is crossed twice: end at the second crossing
        i = np.flatnonzero(inside(o, c)); i = i[-1] - 40 if len(i) else 0; return np.vstack([c[:i], onto(c[i:], o, back, along)])
    low = longest(0.02, lambda q: (at(dl, q) > -0.1) & (q[:, 0] < TIP[0]))
    brow = longest(NT, lambda q: (at(dl, q) > -0.1) & (at(dn, q) < 0))
    roof = longest(top, lambda q: (at(dn, q) > -0.1) & (at(dr, q) > -0.1))
    low, brow, roof = (q if q[0, 0] < q[-1, 0] else q[::-1] for q in (low, brow, roof))
    def between(c, a, b):
        i, j = sorted(int(np.argmin(np.hypot(*(c - x).T))) for x in (a, b)); return np.vstack([c[i:j + 1]])
    left, right = densify(left, 0.2), densify(right, 0.2)
    lip = longest(lo_max + 0.3, lambda q: side_of(ft, q) & (q[:, 0] < TIP[0])); lip = lip if lip[0, 0] < lip[-1, 0] else lip[::-1];
    apex = np.array([[TIP[0] + 0.3, low[-1, 1] + 0.4]]); lip, low = (np.vstack([c[c[:, 0] < 246], apex]) for c in (lip, low))
    k = ink["k"]
    for (i, f), q in join([((-1, 1), low), ((-1, 1), lip), ((-1, 1), brow), ((-1, 1), roof)] + lines, 0.52, spear=True):
        if i < 0: continue
        x = has(q)
        if f != 1: ink["k"].append(q); continue
        if i > c0:
            night = (at(dn, q) > 0) & ~x if (i % 2 == 0 and i < NT) else x | (at(dn, q) > 0)
            pen = np.where(night, "k", "b")
        else:
            pen = np.where(side_of(ft, q), "o", "b"); dark_ = x & (i % 2 == 1)
            for a, b in runs(dark_): dark_[a:b] = a > 0 and b < len(q)       # only threads that cross the whole sheet
            pen = np.where(dark_, "k", pen)
        paint(ink, q, pen)
    # contours that are threads themselves, and the edges
    rim_d = ring_contour(out, 1, -0.4)[0]; rim_s = ring_contour(face_out, 1, 1.0)[0]; f = onto(ft[::-1], rim_d, 8, -7)[::-1]
    lip_ = onto(lip[::-1], f, 4, -3)
    way = lambda c, a: c if np.hypot(*(c[0] - a)) < np.hypot(*(c[-1] - a)) else c[::-1]
    weld = lambda *c: smooth(np.vstack([way(c[0], c[0][0])] + list(c[1:])), 0.5)
    l_ = way(between(left, low[0], brow[0]), brow[0]); r_ = way(between(right, roof[-1], right[int(np.argmin(right[:, 1]))]), roof[-1])
    k += swell(weld(brow[::-1], l_, low, lip_), -1, [(0.01, 0.69, 1), (0.03, 0.17, 2), (0.20, 0.29, 2), (0.38, 0.61, 2), (0.81, 0.93, 1)])      # one unbroken contour round the first plane and the table
    f_ = onto_last(way(fn, roof[0]), rim_d, 11, -9)
    k += swell(weld(f_[::-1], roof, onto(r_, rim_s, 9, -6)), 1, [(0.03, 0.16, 1), (0.36, 0.97, 1), (0.42, 0.68, 2), (0.72, 0.90, 2)])          # and one round the night plane
    sheet = ring_contour(light, 2); k += swell(onto(f, low, 8, -5), 1, [(0.45, 0.95, 1)]) + sheet + swell(sheet[1], 1, [(0.01, 0.185, 1)])[1:]
    # the large disk: closed orbits, red where the light arrives stretched by more than ZRED
    k += ring_contour(out, 3, -1.4) + ring_contour(orbit(6.0)[0], 2, -P)
    r = np.linspace(6.45, 12.45, 18); loops = []
    for i in order(len(r)): loops.append((r[i], orbit(r[i])[0]))
    for ri, q in join([(None, ring_contour(out, 1, -1.4)[0])] + loops, 0.5, 5.0):
        if ri is None: continue
       
        c, z = orbit(ri); red = z[cKDTree(c).query(q)[1]] > ZRED; paint(ink, q, np.where(red, "r", "o"))
    ink["r"] += [leaf(a) for a in np.linspace(1, 0.09, 8)]
    rim = lambda q: np.hypot(*(q - E1).T) < S1 * BC
    k += dark(lambda q: rim(q) & inside(orbit(6.0)[0], q) & (cKDTree(orbit(6.0)[0]).query(q)[0] > 1.1), 0.48, 0.66)
    k += dark(lambda q: rim(q) & ~inside(out, q) & (cKDTree(out).query(q)[0] > 0.7) & (q[:, 1] < 104), 0.5, 0.75)
    # the small disk: the same disk nearly face-on
    v = View(E2, S2, 30, 30); circ = lambda r: v.see(r * np.column_stack([np.cos(TURN), np.sin(TURN)]))
    k += ring_contour(circ(10.5), 3) + ring_contour(circ(6.0), 2, -P); ink["b"] += [circ(r) for r in np.linspace(6.7, 10.0, 13)]
    k += graded_disc(E2, S2 * BC, 0.46, 0.6, (0.12, -0.1))
    order_ = (("threads of the first plane", BLUE, "b"), ("table, near gas", OCHRE, "o"), ("receding gas and ghost", RED_, "r"), ("hole, night, contour", BLACK, "k"))
    return {"layers": [(l, c, ink[p]) for l, c, p in order_], "bounds": (0.0, 0.0, W0, H0), "pens": 4}


ZRED = 1.22


def side_of(ft, q):
    d = away(ft, q); return (d if away(ft, np.array([[120., 30.]]))[0] > 0 else -d) > 0


def paint(ink, q, pen):
    """One thread, handed from pen to pen where it crosses into another plane; the pieces meet end to end."""
    e = np.r_[0, np.flatnonzero(pen[1:] != pen[:-1]) + 1, len(q)]
    if len(e) > 2 and np.hypot(*(q[0] - q[-1])) < 1e-6 and pen[0] == pen[-1]:   # a closed line starts at a hand-over
        s = e[1]; q, pen = np.vstack([q[s:-1], q[:s + 1]]), np.r_[pen[s:-1], pen[:s + 1]]; e = np.r_[0, np.flatnonzero(pen[1:] != pen[:-1]) + 1, len(q)]
    for a, b in zip(e[:-1], e[1:]):
        if b - a > 3: ink[pen[a]].append(q[a:b])
