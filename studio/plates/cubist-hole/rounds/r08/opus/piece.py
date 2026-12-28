"""ALL SIDES AT ONCE, round 8. One Schwarzschild hole and its thin disk seen from several sides at once, in closed lines.

World unit = 1 mm (267 x 180, y up). Blue wall and lid, night plane and ochre table are one body. F labels straight threads
on each plane, seen through the lens at that plane's angle; `film` turns F into a function that is 0 on the body's edge and
whose level lines are all closed: in the middle of a plane they follow the threads, at an edge they turn and come back. A line can
so run through all three planes and change pen at each border. The large disk is a set of true orbits whose viewing angle
changes from 80 deg (left) to 56 deg (right); the ochre wedge is the same disk out to a larger orbit, seen at 60 deg."""
from lens import *
from field import *
import contourpy
from scipy.ndimage import gaussian_filter, map_coordinates, distance_transform_edt, label
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

OCHRE, BLUE, RED_ = "#c07a1e", "#1f4a86", "#c8102e"
W0, H0, P = 267.0, 180.0, 0.5                               # sheet, gap between the passes of a contour
LENS = {i: Lens(i, wide=True) for i in (30, 60, 80)}
TURN = np.linspace(0, 2 * np.pi, 1441)
rad = np.radians
E1, S1, E2, S2 = np.array((100., 104.)), 4.65, np.array((204., 66.)), 3.1


RIGHT, MELT = 56.0, 0.3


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
    f = turn; i = rad(left + (right - left) * ease((np.cos(f) + MELT) / (1 + MELT)))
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


H = 0.2
XS, YS = np.arange(-8, W0 + 8, H), np.arange(-8, H0 + 8, H)
GX, GY = np.meshgrid(XS, YS)
CX, CY = np.meshgrid(XS[::3], YS[::3])                      # the solve runs on a coarser grid
Q = np.column_stack([CX.ravel(), CY.ravel()])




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


def ring_contour(q, n, grow=0.0):
    """Closed contour of n passes going outwards."""
    p = densify(q, 0.2)[:-1]; t = np.roll(p, -2, 0) - np.roll(p, 2, 0); t = gaussian_filter1d(t / np.hypot(*t.T)[:, None], 4, axis=0, mode="wrap")
    s = np.sign((p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]).sum()); m = np.column_stack([t[:, 1], -t[:, 0]]) * s
    return [np.vstack([c, c[:1]]) for c in (p + m * (k * P + grow) for k in range(n))]


def film(mask, F, p=3.6, eps=0.55, src=None, h=2 * H, rounds=32):
    """One function, 0 on the edge of `mask` and highest inside, whose level lines are all closed. It resists change
    along the threads (level lines of F) less than across them, so in the middle of a plane its lines ARE the lensed
    straight threads, and near an edge each thread turns and comes back as another one. p > 2 keeps the spacing even."""
    ny, nx = mask.shape; idx = -np.ones(mask.shape, int); idx[mask] = np.arange(mask.sum()); n = int(mask.sum())
    gy, gx = np.gradient(gaussian_filter(F, 1.5), h); m2 = lambda a: gaussian_filter(a, 3.0)
    g2 = np.maximum(gx ** 2 + gy ** 2, 1e-12); w = np.sqrt(g2); w = w / (w + 0.05)
    c2, s2 = m2(w * (gx ** 2 - gy ** 2) / g2), m2(w * 2 * gx * gy / g2)
    mid = lambda a: (a[:-1, :-1] + a[1:, :-1] + a[:-1, 1:] + a[1:, 1:]) / 4
    c2, s2 = mid(c2), mid(s2); lo, hi = (1 + eps) / 2, (1 - eps) / 2
    Axx, Ayy, Axy = lo + hi * c2, lo - hi * c2, hi * s2
    corner = [idx[:-1, :-1], idx[:-1, 1:], idx[1:, :-1], idx[1:, 1:]]; live = np.max(corner, axis=0) >= 0
    corner = np.array([c[live] for c in corner]); A = [a[live] for a in (Axx, Ayy, Axy)]; c = mid(np.ones(F.shape) if src is None else src)[live]
    Kx = np.array([[2, -2, 1, -1], [-2, 2, -1, 1], [1, -1, 2, -2], [-1, 1, -2, 2]]) / 6
    Ky = np.array([[2, 1, -2, -1], [1, 2, -1, -2], [-2, -1, 2, 1], [-1, -2, 1, 2]]) / 6
    Kc = np.array([[1, 0, 0, -1], [0, -1, 1, 0], [0, 1, -1, 0], [-1, 0, 0, 1]]) / 2
    I, J = np.repeat(np.arange(4), 4), np.tile(np.arange(4), 4); r, q = corner[I], corner[J]; ok = (r >= 0) & (q >= 0)
    b = np.zeros(n + 1); np.add.at(b, corner.ravel(), np.tile(c * h * h / 4, 4)); b = b[:n]; U = np.zeros(n + 1); W = np.ones(len(A[0]))
    base = Kx.ravel()[:, None] * A[0] + Ky.ravel()[:, None] * A[1] + Kc.ravel()[:, None] * A[2]
    for k in range(rounds):
        M = coo_matrix(((base * W)[ok], (r[ok], q[ok])), shape=(n, n)).tocsc(); new = spsolve(M, b)
        U[:n] = new if k == 0 else U[:n] + (new - U[:n]) * 0.42
        v = U[corner]; ux = (v[1] + v[3] - v[0] - v[2]) / (2 * h); uy = (v[2] + v[3] - v[0] - v[1]) / (2 * h)
        W = (A[0] * ux ** 2 + 2 * A[2] * ux * uy + A[1] * uy ** 2 + 1e-3) ** ((p - 2) / 2)
    out = np.zeros(mask.shape); out[mask] = U[:n]
    return map_coordinates(out, [((GY - YS[0]) / h).ravel(), ((GX - XS[0]) / h).ravel()], order=1, mode="nearest").reshape(GX.shape)


def settle_edge(U, edges, mask):
    """Take the grid's steps out near the edge: there U is the true distance to the smooth edge times a slowly changing slope."""
    m = mask; q = np.column_stack([GX[m], GY[m]]); D = np.zeros(U.shape); D[m] = cKDTree(np.vstack([densify(e, 0.1) for e in edges])).query(q)[0]
    s = 1.6 / H; slope = gaussian_filter(U * D, s) / np.maximum(gaussian_filter(D * D, s), 1e-6); w = ease((D - 1.5) / 5.0)
    return np.where(m, gaussian_filter(D * slope * (1 - w) + U * w, 0.9 / H), 0)


def outline(mask, s=1.0):
    """The closed edge curves of a mask given on the fine grid: long stretches ironed flat, corners only softly rounded."""
    def iron(q):
        q = densify(q, 0.2)[:-1]; a, b = (gaussian_filter1d(q, w, axis=0, mode="wrap") for w in (5, 28))
        w = gaussian_filter1d(1 - ease((np.hypot(*(a - b).T) - 0.12) / 0.3), 12, mode="wrap")[:, None]; q = a * (1 - w) + b * w
        return np.vstack([q, q[:1]])
    return [iron(q) for q in contourpy.contour_generator(XS, YS, gaussian_filter(mask.astype(float), s / H)).lines(0.5) if len(q) > 60]


def deep(mask, near, grow, s=1.2):
    """Darkness: closed lines from the rim inwards, spacing `near` at the rim and growing evenly to the middle."""
    D = gaussian_filter(distance_transform_edt(mask) * H, s / H) ; G = np.hypot(*np.gradient(D, H)); out, v = [], near * 0.5
    while v < D.max() - 0.1:
        out += [smooth(q, 0.6) for q in contourpy.contour_generator(XS, YS, D).lines(v) if len(q) > 12]
        ring = (np.abs(D - v) < 0.3) & mask; v += (near + grow * v) * min(np.percentile(G[ring], 97), 1.0) if ring.any() else near
    return out


TIGHT = 0.6                                                 # mm between lines where they run closest


def moor(q, hosts, near=1.6, back=2.5, along=7.5):
    """The parts of the closed curve q away from the host contours; each end sweeps round and lands on the host tangentially."""
    q = densify(q, 0.2); trees = [cKDTree(densify(h, 0.2)[:-1]) for h in hosts]; far = np.min([t.query(q)[0] for t in trees], axis=0) > near
    if far.all(): return [q]
    i = int(np.argmin(far)); q, far = np.vstack([q[i:-1], q[:i + 1]]), np.r_[far[i:-1], far[:i + 1]]; out = []
    for a, b in runs(far):
        if b - a < 60: continue
        c = q[a:b]
        for _ in range(2):
            c = c[::-1]; c = c[:-int(back / 0.2)]; e = c[-1]; d = e - c[-8]; d /= np.hypot(*d); h = min(trees, key=lambda t: t.query(e)[0]); o = h.data
            j = h.query(e)[1]; f = lambda m: o[(j + int(round(m / 0.2))) % len(o)]; t = f(0.6) - f(-0.6); g = 1 if t @ d > 0 else -1; w = np.linspace(0, 1, 90)[:, None]
            p0, p1, p2, p3 = e, e + d * 2.2, f(g * along * 0.35), f(g * along)
            c = np.vstack([c, ((1 - w) ** 3 * p0 + 3 * w * (1 - w) ** 2 * p1 + 3 * w ** 2 * (1 - w) * p2 + w ** 3 * p3)[1:]])
        out.append(c)
    return out


def weight(q, start, stop, taper=8.0):
    """An extra pass outside the closed contour q between two sheet points: it leaves the contour and returns very slowly."""
    q = densify(q, 0.2)[:-1]; t = cKDTree(q); i, j = (t.query(x)[1] for x in (start, stop)); n = len(q); m = (j - i) % n
    if m > n / 2: i, j = j, i; m = n - m
    c = q[(i + np.arange(m)) % n]; g = gaussian_filter1d(np.gradient(c, axis=0), 6, axis=0); g /= np.hypot(*g.T)[:, None]; v = np.column_stack([g[:, 1], -g[:, 0]])
    if MPath(q).contains_points((c + v)[m // 2][None])[0]: v = -v
    u = np.minimum(np.arange(m), np.arange(m)[::-1]) * 0.2; return c + v * (P * ease(u / taper))[:, None]


def levels(U):
    g = np.hypot(*np.gradient(U, H))[U > 0]; st = TIGHT * np.percentile(g, 98); return np.arange(st * 1.75, U.max(), st)


def piece():
    F, s = field(); ink = {k: [] for k in "bokr"}; k = ink["k"]
    fn, ft, blue, big, small, out, face, hole = (s[a] for a in ("fn", "ft", "blue", "big", "small", "out", "face", "hole"))
    G2 = np.column_stack([GX.ravel(), GY.ravel()]); C2 = np.column_stack([CX.ravel(), CY.ravel()])
    longer = lambda a, b, e: (tuple(np.array(a) - e * (np.array(b) - a)), tuple(np.array(b) + e * (np.array(b) - a)))
    left = blue.edge(*longer(*LEFT, 0.05)); right = small.edge(*longer(CORNER, DRIP, 0.06))
    def signed(curve, inner):
        d = fine(away(curve, C2).reshape(CX.shape)); return d if at(d, np.array([inner]))[0] > 0 else -d
    dl, dr, dn = signed(left, (60., 90.)), signed(right, (200., 110.)), signed(fn, (200., 110.)); dt = signed(ft, (120., 30.))
    fill = lambda poly: inside(poly, G2).reshape(GX.shape)
    # the wedge: the same disk seen at 60 deg out to a larger orbit, cut from the plane that starts at the fold
    turn = np.column_stack([np.cos(TURN), np.sin(TURN)]); wide = big.see(RW * turn); sheet = small.pane([(140, 177), (256, 146), (240, 80), (147.5, 66)])
    face_out = View(E2, S2, 30, 30).see(10.5 * turn); moon_ = ring_contour(face_out, 3); eye = ring_contour(out, 3, -2 * P)
    disk, moon = fill(out), fill(moon_[-1]); wedge = fill(wide) & fill(sheet) & ~moon
    top = at(F, np.array([FOLD_N[0]]))[0]; c0 = NT * CD
    x_tip = TIP[0] + 0.3; gap_ = (F > c0 - 2.4) & (F < c0 + 0.8) & (GX > 50)
    band = (dl > 0) & ((dr > 0) | (F < c0)) & (F > 0) & np.where(dn > 0, F < top, F < NT) & ~((GX > 185) & (GY < 45) & (F > c0 - 2.4)) & ~gap_ & ((GX < 252) | (F > c0)) & ~fill(REST)
    col = lambda x: np.flatnonzero(band[:, int((x - XS[0]) / H)] & (YS < 40)); c = YS[col(240)]
    a, b = c.max(), c.min(); t = np.clip((x_tip - GX) / (x_tip - 240), 0, None); ya, yb = TIP[1] + 0.35 + (a - TIP[1]) * t, TIP[1] + (b - TIP[1]) * t
    band = np.where((GX > 240) & (GY < 40), (GY < ya) & (GY > yb) & (GX < x_tip), band)
    solid = disk | moon | wedge; shut = lambda m, r: distance_transform_edt(distance_transform_edt(~m) * H < r) * H > r
    big_piece = (band | ((shut(band | solid, 1.6) | shut(band | solid, 5.0) & (GX < 80)) & (GX > 5))) & ~solid
    lab, n = label(big_piece); keep = np.argsort(np.bincount(lab.ravel())[1:])[::-1][:3] + 1
    big_piece = np.isin(lab, [j for j in keep if (lab == j).sum() * H * H > 60])
    dark_side = ease((dn + 14) / 28); lid = ease((GY - 118) / 12) * ease((150 - GX) / 24) * ease((GX - 25) / 20)
    src = (1 + NIGHT * dark_side + 1.6 * lid + 1.5 * ease((GX - 225) / 25) * (GY < 42))[::2, ::2]; edges = outline(big_piece, 0.6)
    U = settle_edge(film(big_piece[::2, ::2], F[::2, ::2], src=src), edges, big_piece)
    light = View(E1, S1, 60, 8).pane(LIGHT); has = lambda q: inside(light, q)
    f0 = densify(ft, 0.2); B0 = f0[np.argmin(np.abs(f0[:, 1] - 80))]; C0 = f0[np.argmin(f0[:, 1])]; C0 = C0 + (C0 - f0[np.argmin(np.abs(f0[:, 1] - 20))]) * 0.3
    corner = big.pane([(35, 64), tuple(B0), tuple(C0), (46, 6)])
    loops = [(i, smooth(q, 0.7)) for i, v in enumerate(levels(U)) for q in contourpy.contour_generator(XS, YS, U).lines(v) if len(q) > 25]
    for i, q in loops:
        q = densify(q, 0.2); odd = i % 2 == 1; x = has(q); night = at(dn, q) > 0
        low = side_of(ft, q) & (q[:, 1] < 98); over = inside(corner, q) & ~low
        pen = np.where(night & (q[:, 1] > 60), np.where(x & odd, "b", "k"), np.where(low, np.where(x & odd, "k", "o"), np.where(over & odd, "o", np.where(x & odd & ~over, "k", "b"))))
        paint(ink, q, pen)
    # wedge outside the ring
    free = wedge & ~disk; free = gaussian_filter(free.astype(float), 0.6 / H) > 0.5
    Uw = settle_edge(film(free[::2, ::2], F[::2, ::2], eps=1.0, src=np.full(F[::2, ::2].shape, 2.0)), outline(free, 0.5), free)
    ink["o"] += [smooth(q, 0.6) for v in levels(Uw) for q in contourpy.contour_generator(XS, YS, Uw).lines(v) if len(q) > 25]
    # contours
    k += eye + moon_ + ring_contour(corner, 2)
    rims = [moon_[-1], eye[-1]] + outline(wedge, 0.5)
    for q in rims[2:]: k += [c for w in ring_contour(q, 2, -P) for c in moor(w, [moon_[-1]])]
    for q in outline(big_piece | solid, 0.6):
        k += [c for w in ring_contour(q, 2, -P) for c in moor(w, rims)]
        if len(q) > 1500: k += [weight(q, *w) for w in (((16, 128), (104, 172)), ((150, 176), (240, 90)))]
    k += ring_contour(light, 2) + ring_contour(orbit(6.0)[0], 2, -P)
    # the large disk
    r = np.linspace(6.5, 12.4, 17); ring = [(ri, orbit(ri)[0]) for ri in r[np.argsort([j % 2 + (j % 4 > 0) for j in range(len(r))], kind="stable")]]
    for ri, q in join([(None, eye[0]), (None, orbit(6.0)[0])] + ring, 0.53, 5.0):
        if ri is None: continue
        c, z = orbit(ri); red = z[cKDTree(c).query(q)[1]] > ZRED; odd = int(np.argmin(np.abs(r - ri))) % 2 == 1
        inw = at(wedge.astype(float), q) > 0.5; paint(ink, q, np.where(red & ~(inw & odd), "r", "o"))
    ink["r"] += [leaf(a) for a in np.linspace(1, 0.09, 8)]
    rim = np.hypot(GX - E1[0], GY - E1[1]) < S1 * BC
    k += deep(rim & fill(ring_contour(orbit(6.0)[0], 1, -1.05)[0]), 0.49, 0.008, 0.9)
    k += deep(rim & (distance_transform_edt(~disk) * H > 0.9) & (GY < 104), 0.52, 0.03)
    v = View(E2, S2, 30, 30); circ = lambda r: v.see(r * turn)
    k += ring_contour(circ(6.0), 2, -P); ink["b"] += [circ(r) for r in np.linspace(6.7, 10.0, 13)]
    k += graded_disc(E2, S2 * BC, 0.46, 0.6, (0.12, -0.1))
    order_ = (("threads of the first plane", BLUE, "b"), ("table, near gas", OCHRE, "o"), ("receding gas and ghost", RED_, "r"), ("hole, night, contour", BLACK, "k"))
    return {"layers": [(l, c, ink[p]) for l, c, p in order_], "bounds": (0.0, 0.0, W0, H0), "pens": 4}


ZRED = 1.22
RW, NIGHT, LIGHT = 16.6, 1.0, [(47, 174), (178, 151), (156, 34), (86, 2)]


def side_of(ft, q):
    d = away(ft, q); return (d if away(ft, np.array([[120., 30.]]))[0] > 0 else -d) > 0


def paint(ink, q, pen):
    """One closed line, handed from pen to pen where it crosses into another plane; the pieces meet end to end. The
    hand-over is put on the straightest spot within 2 mm of the crossing, never in a bend, and no piece is under 3 mm."""
    n = len(q) - 1; shut = np.hypot(*(q[0] - q[-1])) < 1e-6; e = np.flatnonzero(pen[1:] != pen[:-1]) + 1
    if not len(e): ink[pen[0]].append(q); return
    if shut:                                                                   # a closed line starts at a hand-over
        s = e[0]; q, pen = np.vstack([q[s:-1], q[:s + 1]]), np.r_[pen[s:-1], pen[:s + 1]]; pen[-1] = pen[-2]
    e = np.r_[0, np.flatnonzero(pen[1:] != pen[:-1]) + 1, len(q)]; names, cut = [pen[0]], [0]
    for a, b in zip(e[1:-1], e[2:]):
        if b - a >= 15 and pen[a] != names[-1]: names.append(pen[a]); cut.append(a)
    if len(cut) > 1 and cut[1] < 15 and not shut: cut.pop(1); names.pop(0)
    if shut and len(names) > 1 and names[0] == names[-1]:
        k = cut[-1]; q = np.vstack([q[k:-1], q[:k + 1]]); cut = [0] + [c + n - k for c in cut[1:-1]]; names = [names[0]] + names[1:-1]
    if len(names) == 1: ink[names[0]].append(q); return
    c = q[:-1] if shut else q; m = len(c); w = 8; g = np.unwrap(np.angle(np.diff(np.vstack([c, c[:1]]) @ np.array([1, 1j])))); turn = np.array([abs(np.angle(np.exp(1j * (g[(i + w) % m if shut else min(i + w, m - 2)] - g[i - w if shut else max(i - w, 0)])))) for i in range(m)])
    def calm(i):
        if turn[i % m] < 0.35: return int(i)
        j = i + np.arange(-10, 11); j = j % m if shut else np.clip(j, 5, m - 6); return int(i + np.argmin(turn[j] + 0.004 * np.abs(np.arange(-10, 11))) - 10)
    cut = [calm(i) if (i or shut) else 0 for i in cut]
    ext = np.vstack([c, c, c[:1]]) if shut else c; off = min(cut[0], 0); ends = cut[1:] + [cut[0] + m if shut else m]
    for a, b, k in zip(cut, ends, names): a, b = (a + m, b + m) if a < 0 else (a, b); ink[k].append(ext[a:b + 1])
