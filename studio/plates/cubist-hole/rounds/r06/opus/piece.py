"""ALL SIDES AT ONCE, round 6. One Schwarzschild hole and its thin disk, seen from several sides at once.

World unit = 1 mm (267 x 180, y up). The hole is shown nearly edge-on (80 deg, large, left) and nearly face-on (30 deg,
small, right). Four see-through planes pass through each other. Each plane is a piece of the flat disk plane at a stated
angle, ruled with true curves of that view: straight parallel lines (blue) or orbits (night, table), so every bend is
light bending. A plane's lines run on underneath the outline of a plane that crosses it; in the overlap a second pen
joins between them. Where a line reaches its own plane's edge it turns and flows into the contour."""
from lens import *
from field import *
import contourpy
from scipy.ndimage import gaussian_filter1d, gaussian_filter, map_coordinates

OCHRE, BLUE = "#c07a1e", "#1f4a86"
W0, H0, P, H = 267.0, 180.0, 0.5, 0.4                  # sheet, gap between passes of a contour, field grid step
LENS = {i: Lens(i, wide=True) for i in (30, 60, 80)}
XS, YS = np.arange(-6, W0 + 6, H), np.arange(-6, H0 + 6, H)
GX, GY = np.meshgrid(XS, YS); GRID = np.column_stack([GX.ravel(), GY.ravel()])
TURN = np.linspace(0, 2 * np.pi, 1441)
ease01 = lambda x: np.clip(x, 0, 1) ** 2 * (3 - 2 * np.clip(x, 0, 1))


class View:
    """The disk plane round a hole centred at E, scale S mm per M, seen `incl` degrees from its axis, rolled on the sheet."""
    def __init__(self, E, S, incl, roll):
        self.E, self.S, self.c, self.L = np.array(E, float), S, np.cos(np.radians(incl)), LENS[incl]
        t = np.radians(roll); self.R = np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])
        self.rr = np.geomspace(6.0001, 159.9, 260); self.aa = np.linspace(0, 2 * np.pi, 721)
        A, R = np.meshgrid(self.aa, self.rr, indexing="ij")
        self.tab = gaussian_filter1d(self.L.b(0, A.ravel() + np.pi / 2, R.ravel()).reshape(A.shape)[:-1], 2, axis=0, mode="wrap")
        self.tab = np.vstack([self.tab, self.tab[:1]]); self._d = None

    def see(self, p):
        """Disk-plane points (M) -> sheet."""
        r = np.clip(np.hypot(*p.T), 6.0001, 159.9); f = np.arctan2(p[:, 1], p[:, 0])
        return self.E + self.S * self.L.image(0, np.arctan2(np.sin(f) * self.c, np.cos(f)) + np.pi / 2, r) @ self.R

    def disk(self, q):
        """Sheet points -> disk plane x, y, radius, by inverting b(alpha, r)."""
        q = (np.atleast_2d(np.asarray(q, float)) - self.E) / self.S @ self.R.T
        a = np.mod(np.arctan2(q[:, 1], q[:, 0]), 2 * np.pi); b = np.hypot(*q.T)
        k = a / self.aa[1]; i = np.minimum(k.astype(int), 719); w = k - i; r = np.empty(len(q))
        for s in range(0, len(q), 20000):
            j = slice(s, s + 20000); T = self.tab[i[j]] * (1 - w[j])[:, None] + self.tab[i[j] + 1] * w[j][:, None]
            m = np.clip((T < b[j][:, None]).sum(1), 1, 259); u = np.arange(len(m))
            lo, hi = T[u, m - 1], T[u, m]; t = np.clip((b[j] - lo) / (hi - lo), 0, 1)
            r[j] = self.rr[m - 1] * (1 - t) + self.rr[m] * t
        f = np.arctan2(np.sin(a) / self.c, np.cos(a))
        return np.column_stack([r * np.cos(f), r * np.sin(f), r])

    def field(self, kind):
        """'rule' = straight parallel lines of the plane, 'orbit' = circles round the hole: their level function on the grid."""
        if self._d is None: self._d = self.disk(GRID)
        return gaussian_filter(self._d[:, dict(rule=1, orbit=2)[kind]].reshape(GX.shape), 1.2)

    def ring(self, r):
        q = self.L.image(0, TURN + np.pi / 2, np.full(len(TURN), max(float(r), 6.0001)))
        return self.E + self.S * np.vstack([q[:-1], q[:1]]) @ self.R

    def pane(self, corners):
        """A straight-edged piece of the plane whose lensed corners land on the given sheet points: (outline, corners)."""
        d = self.disk(corners)[:, :2]; t = np.linspace(0, 1, 900)[:, None]
        s = [self.see(a + (b - a) * t) for a, b in zip(d, np.roll(d, -1, 0))]
        return np.vstack([x[:-1] for x in s] + [s[0][:1]]), np.array([x[0] for x in s])


class Edge:
    """A closed contour made of passes side by side. w = number of passes along it (at least 2), a smooth function: an extra
    pass leaves its neighbour tangentially where the contour swells and falls back into it where it thins."""
    def __init__(self, outline, corners, centre, near, w0, w1):
        q = densify(outline, 0.2)[:-1]; q = gaussian_filter1d(q, 5, axis=0, mode="wrap")
        if ((q[:, 0] * np.roll(q[:, 1], -1) - np.roll(q[:, 0], -1) * q[:, 1]).sum()) < 0: q = q[::-1]      # inside on the left
        t = np.roll(q, -1, 0) - np.roll(q, 1, 0); t /= np.hypot(*t.T)[:, None]
        self.q, self.t, self.n = q, t, np.column_stack([-t[:, 1], t[:, 0]]); self.path = MPath(q)
        at = np.sort(cKDTree(q).query(corners)[1]) if len(corners) else np.zeros(1, int)
        self.side = (np.searchsorted(at, np.arange(len(q)), side="right") - 1) % len(at)      # which straight side each point is on
        rho = np.hypot(*(q - centre).T); w = w0 + (w1 - w0) * ease01((near[1] - rho) / (near[1] - near[0]))
        if len(corners):
            w = np.minimum(w, 1.6 + cKDTree(corners).query(q)[0] / 7)
        self.want = w; self.thin([])

    def thin(self, others):
        """Whole passes, changing over about 4 mm; only two passes where another contour crosses, so no knot of ink forms."""
        w = self.want
        for o in others:
            x = self.q[o.trees[0].query(self.q)[0] < 0.4]
            if len(x): w = np.minimum(w, 2 + np.maximum(cKDTree(x).query(self.q)[0] - 5, 0) / 3)
        self.w = np.maximum(gaussian_filter1d(np.floor(w + 0.3), 5, mode="wrap"), 2); self._side()

    def _side(self, seen=None):
        """seen(points): where the contour is really drawn; elsewhere it stops nothing."""
        self.inner = self.q + self.n * ((self.w - 1) * P)[:, None]
        self.idx = np.flatnonzero(seen(self.q)) if seen else np.arange(len(self.q))
        self.trees = cKDTree(self.q[self.idx]), cKDTree(self.inner[self.idx])

    def near(self, p, inside, most=np.inf):
        d, j = self.trees[int(inside)].query(p, distance_upper_bound=most)
        return d, self.idx[np.minimum(j, len(self.idx) - 1)]

    def has(self, p): return self.path.contains_points(p)

    def passes(self):
        out = []
        for k in range(int(np.ceil(self.w.max()))):
            on = self.w > k + 0.04 if k > 1 else np.ones(len(self.w), bool)
            c = self.q + self.n * (np.minimum(k, self.w - 1) * P)[:, None]
            if on.all(): out.append(np.vstack([c, c[:1]])); continue
            s = int(np.argmin(on)); c, on = np.roll(c, -s, 0), np.roll(on, -s)
            out += [c[a:b] for a, b in runs(on) if b - a > 60]
        return out

    def curve(self, inside): return (self.inner, self.t, self.n) if inside else (self.q, self.t, -self.n)


def flow_in(p, edge, inside, c, side=None):
    """The last stretch of p (ending on the edge) turned so it lands on the edge tangentially, c mm further along."""
    E, T, N = edge.curve(inside); n = len(E)
    back = min(int(c / 0.1), len(p) - 2); a = p[-1 - back]; q = p[-1]
    iq, ia = edge.near(q, inside)[1], edge.near(a, inside)[1]; ds = 0.2
    d = ((iq - ia + n // 2) % n - n // 2) * ds
    if side is None: side = 1 if ((q - p[max(-1 - back, -30)]) @ T[iq]) >= 0 else -1
    y = max((a - E[ia]) @ N[ia], 0); lead = max(c * 0.9, 1.0)
    u = np.linspace(0, 1, 60)[:, None]; pts = np.array([[-d, y], [0, 0], [side * lead, 0]])
    b = (1 - u) ** 2 * pts[0] + 2 * u * (1 - u) * pts[1] + u ** 2 * pts[2]
    f = iq + b[:, 0] / ds; i = np.floor(f).astype(int); w = (f - i)[:, None]; i0, i1 = i % n, (i + 1) % n
    out = (E[i0] + N[i0] * b[:, 1:]) * (1 - w) + (E[i1] + N[i1] * b[:, 1:]) * w
    return np.vstack([p[:-1 - back], out + (a - out[0]) * (1 - u) ** 2])


def fit(line, keep, edges, c=9.0, minlen=6.0, side=None, catch=0.6):
    """The parts of a line where keep(points) holds, each end flowing into the contour that stops it.
    edges: [(edge, inside?)], the contours that may stop it."""
    closed = np.hypot(*(line[0] - line[-1])) < 1e-6; p = densify(line, 0.1)[:-1] if closed else densify(line, 0.1)
    d = np.array([e.near(p, s, 0.11)[0] for e, s in edges]).min(0) if edges else np.full(len(p), 9.0)
    ok = keep(p) & (d > 0.1)
    if closed:
        if ok.all(): return [line]
        s = int(np.argmin(ok)); p, ok = np.roll(p, -s, 0), np.roll(ok, -s)
    out = []
    for a, b in runs(ok):
        if (b - a) * 0.1 < minlen: continue
        q = p[a:b]; cc = min(c, (b - a) * 0.1 * 0.4)
        for _ in range(2):
            q = q[::-1]; near = [e.near(q[-1], s)[0] for e, s in edges]
            if near and min(near) < catch: e, s = edges[int(np.argmin(near))]; q = flow_in(q, e, s, cc, side)
        out.append(q)
    return out


def at(F, p): return map_coordinates(F, [(p[:, 1] - YS[0]) / H, (p[:, 0] - XS[0]) / H], order=1, mode="nearest")


def stream(F, walls, reach):
    """Unit direction of the level lines of F, turned near each wall until it runs along the wall: a line that nears a
    contour sweeps into it tangentially and can never hit it. walls: [(edge, inside?)]."""
    gy, gx = np.gradient(F, H); g = np.maximum(np.hypot(gx, gy), 1e-9); U, V = -gy / g, gx / g
    for e, inside in walls:
        E, T, _ = e.curve(inside)
        for k in np.unique(e.side[e.idx]):
            j = e.idx[e.side[e.idx] == k]; d, m = cKDTree(E[j]).query(GRID, distance_upper_bound=reach + 1); ok = np.isfinite(d); m = j[m[ok]]
            along = np.tanh(25 * gaussian_filter1d(at(U, E[j]) * T[j, 0] + at(V, E[j]) * T[j, 1], 40, mode="nearest"))
            if not inside and e.name != "d60o":              # round a body in front the lines part, softly
                along = gaussian_filter1d(np.tanh(5 * (at(U, E[j]) * T[j, 0] + at(V, E[j]) * T[j, 1])), 15, mode="nearest")
            elif len(np.unique(e.side)) > 1 or e.name == "d60o": along = np.full(len(j), np.sign(along.sum()) or 1.0)
            s = np.zeros(len(E)); s[j] = along
            b = np.clip(1 - d[ok] / reach, 0, 1) ** 2; u, w = U.ravel(), V.ravel()
            u[ok] = u[ok] * (1 - b) + b * s[m] * T[m, 0]; w[ok] = w[ok] * (1 - b) + b * s[m] * T[m, 1]
            U, V = u.reshape(F.shape), w.reshape(F.shape)
    return gaussian_filter(U, 0.7), gaussian_filter(V, 0.7), g


def trace(U, V, seeds, free, step=0.2, n=1700):
    """Lines of the direction field through the seeds, both ways, as far as free(points) holds."""
    halves = []
    for sign in (1, -1):
        p = seeds.copy(); live = np.ones(len(p), bool); path = [p.copy()]; end = np.full(len(p), n)
        for i in range(1, n):
            def v(q):
                d = np.column_stack([at(U, q), at(V, q)]); return sign * step * d / np.maximum(np.hypot(*d.T), 1e-6)[:, None]
            k = np.flatnonzero(live)
            if not len(k): break
            q = p[k] + v(p[k] + v(p[k]) / 2); good = free(q); end[k[~good]] = i; live[k[~good]] = False
            p = p.copy(); p[k[good]] = q[good]; path.append(p)
        path = np.array(path); halves.append([path[:min(e, len(path)), a] for a, e in enumerate(end)])
    return list(zip(*halves))


GAP = 0.5


def whole(h):
    """If a traced line comes back to its seed it is a whole orbit: close it once, else None."""
    far = np.hypot(*(h - h[0]).T); back = (far < 0.9) & (np.maximum.accumulate(far) > 1.0)
    if not back.any(): return None
    h = h[:int(np.argmax(back)) + 1]; q = h + (h[0] - h[-1]) * np.linspace(0, 1, len(h))[:, None]; q[-1] = q[0]; return q


class Ink:
    """Lines already drawn on one plane, and the rule that a later line stops beside them, never across them."""
    def __init__(self, walls, gap): self.gap = gap; self.pts = [densify(w, 0.12) for w in walls]; self._grow()
    def _grow(self):
        self.tree = cKDTree(np.vstack(self.pts))
        self.tan = np.vstack([(lambda g: g / np.maximum(np.hypot(*g.T), 1e-9)[:, None])(np.gradient(p, axis=0)) for p in self.pts])
    def far(self, p): return self.tree.query(p)[0]
    def add(self, pair, minlen):
        """pair = the two halves of a line from its seed. Returns the part that keeps its distance, or None."""
        cutoff = []
        for h in pair:
            if len(h) < 3: return None
            d, j = self.tree.query(h); t = np.gradient(h, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-9)[:, None]
            bad = (d < self.gap) | ((d < 1.7) & (np.abs((t * self.tan[j]).sum(1)) < 0.92) & (np.arange(len(h)) > 15))      # where flows meet in a corner each line ends as a free tip
            cutoff.append(h[:int(np.argmax(bad))] if bad.any() else h)
        if not len(cutoff[0]) or not len(cutoff[1]): return None
        q = whole(cutoff[0]); h = cutoff[0]
        if q is not None:
            self.pts.append(densify(q, 0.12)); self._grow(); return q
        q = np.vstack([cutoff[1][::-1], h[1:]])
        if len(q) * 0.2 < minlen: return None
        near = self.tree.query(q[[0, -1]])[0] < 0.75
        q = lean(q, self.tree, self.tree.data, [e for e in (0, 1) if near[e]])
        self.pts.append(densify(q, 0.12)); self._grow(); return q


def lean(q, tree, pts, ends, reach=3.6, rest=0.36, most=0.8):
    """Let the given ends (0 start, 1 finish) of a line glide onto the neighbouring line."""
    for e in ends:
        q = q[::-1] if e else q; k = min(int(reach / 0.2), len(q) // 2); d, j = tree.query(q[:k]); u = np.linspace(1, 0, k)
        q = q.copy(); k = int(np.argmax(d > most)) if (d > most).any() else k; d, j, u = d[:k], j[:k], np.linspace(1, 0, max(k, 1))[:k]
        if k > 8: q[:k] += (pts[j] - q[:k]) * (np.clip(1 - rest / np.maximum(d, 1e-6), 0, 1) * u ** 2)[:, None]; q = q[::-1] if e else q
    return q


def ranked(n):
    """Even lines first, so that where the field squeezes every second line is the one that gives way."""
    return [i for k in (4, 2, 1) for i in range(n) if (i % k == 0) and (k == 4 or i % (2 * k))]


E1, S1, E2, S2 = np.array((100., 104.)), 4.65, np.array((204., 66.)), 3.1


def build():
    v = dict(edge=View(E1, S1, 80, -14), above=View(E1, S1, 60, -14), top=View(E1, S1, 60, 8), rule=View(E1, S1, 80, -8),
             face=View(E2, S2, 30, 30), low=View(E2, S2, 60, 12))
    none = np.empty((0, 2)); big = (E1, (30, 75)); small = (E2, (34, 80))
    s = dict(light=Edge(*v["top"].pane([(47, 169), (175, 160), (156, 34), (86, 2)]), *big, 3, 5),
             night=Edge(*v["low"].pane([(140, 177), (256, 146), (240, 80), (147, 69)]), *small, 5, 6),
             blue=Edge(*v["rule"].pane([(3, 131), (170, 143), (50, 40), (12, 28)]), *big, 4, 6),
             table=Edge(*v["above"].pane([(36, 66), (178, 50), (264, 4), (54, 10)]), *big, 4, 5),
             cut=Edge(*v["edge"].pane([(20, 160), (94, 160), (70, 20), (20, 20)]), E1, (30, 75), 2, 2),
             d80o=Edge(v["edge"].ring(13), none, E1, (24, 60), 3, 3), d80i=Edge(v["edge"].ring(6), none, E1, (14, 30), 2, 3),
             d60o=Edge(v["above"].ring(17), none, E1, (40, 80), 3, 4),
             fo=Edge(v["face"].ring(10.5), none, E2 + (-12, -14), (10, 44), 2, 4), fi=Edge(v["face"].ring(6), none, E2, (14, 24), 2, 2),
             hole=Edge(E1 + S1 * BC * np.column_stack([np.cos(TURN), np.sin(TURN)]), none, E1, (1, 2), 2, 2))
    lined = [s[k] for k in ("light", "blue", "table", "night", "d80o", "d60o", "fo")]
    for e in lined[:4]: e.thin([o for o in lined if o is not e])
    return v, s


def piece():
    v, s = build(); has = lambda k: s[k].has; no = lambda k: lambda p: ~s[k].has(p)
    IN = {k: (e, True) for k, e in s.items()}; OUT = {k: (e, False) for k, e in s.items()}
    every = lambda p: np.ones(len(p), bool)
    ring = lambda p: has("d80o")(p) & ~has("d80i")(p) & ~has("night")(p)
    # what lies in front of the see-through planes: both disks and the hole
    body = lambda p: (has("d80o")(p) & ~has("night")(p)) | (has("d60o")(p) & has("night")(p)) | has("fo")(p) | has("hole")(p)
    for k in s: s[k].name = k
    ink = {"k": [], "o": [], "b": []}; con = {}
    def contour(k, keep, stops, c=3.1, catch=0.6):
        con[k] = [r for q in s[k].passes() for r in fit(q, keep, stops, c, 3.0, None, catch)]; ink["k"].extend(con[k]); s[k]._side(keep)
    contour("fo", every, []); contour("fi", every, [])
    contour("night", no("fo"), [OUT["fo"]])
    contour("d80o", no("night"), [OUT["night"]]); contour("d80i", no("night"), [OUT["night"]])
    contour("d60o", lambda p: has("night")(p) & ~has("fo")(p), [IN["night"], OUT["fo"]])
    arrive = lambda p: s["d80i"].near(s["cut"].q[s["cut"].near(p, False)[1]], False)[0] > 0.3     # inside r = 6 there is no plane
    contour("cut", lambda p: ring(p) & (p[:, 1] > 115) & arrive(p), [IN["d80o"], OUT["d80i"]], 3.5, 2.0)
    s["hole"]._side(no("d80o"))
    front = [OUT["fo"], OUT["d80o"], OUT["d60o"], OUT["hole"]]
    contour("table", lambda p: ~body(p), front)
    sill = Edge(s["night"].q, (), E1, (1, 2), 2, 2); sill._side(lambda q: (q[:, 1] < 75) & (q[:, 0] < 200) & (q[:, 0] > 149))     # the night plane's lower edge
    contour("light", lambda p: ~body(p), front + [(sill, False)])
    contour("blue", lambda p: ~body(p) & ~has("night")(p), front + [OUT["night"]])

    def tone(view, kind, levels, region, walls, pen, joins=(), reach=9.0, gap=GAP):
        """One ruled family on the visible part of a plane. Even levels are drawn in `pen` through every overlap; odd levels in
        the pen of `joins` = [(pen, where)], and at the border of `where` they glide onto their neighbour."""
        F = view.field(kind) if kind else view; U, V, g = stream(F, walls, reach); lev = np.asarray(levels); mid = np.interp(F, lev, np.arange(len(lev)))
        open_ = np.min([e.near(GRID, i, 12.0)[0] for e, i in walls], axis=0).clip(max=12.0).reshape(F.shape)
        free = lambda p: region(p) & (at(open_, p) > 0.3)
        gen = contourpy.contour_generator(XS, YS, F); every_other = 2 if joins else 1
        def seeds(i):
            out = []
            for q in gen.lines(float(lev[i])):
                q = densify(q, 0.4)
                for a, b in runs(region(q)):
                    if b - a > 6: out.append(q[a + int(np.argmax(at(open_, q[a:b])))])
            return out
        done = Ink([c for w, i in walls for c in con[w.name]], gap); main = []
        space = np.gradient(lev)[np.clip(mid.astype(int), 0, len(lev) - 1)] / g * every_other        # local gap between main lines
        def draw(S, minlen=7.0):
            for pair in trace(U, V, np.array(S), free) if len(S) else []:
                if done.far(pair[0][:1])[0] < 0.62 * min(at(space, pair[0][:1])[0], 1.6): continue
                q = done.add(pair, minlen)
                if q is not None: main.append(q)
        draw([s for i in ranked(len(lev)) if i % every_other == 0 for s in seeds(i)])
        inside = GRID[region(GRID) & (open_.ravel() > 0.6) & (F.ravel() > lev[0]) & (F.ravel() < lev[-1])]
        for _ in range(5):                                       # where turning lines leave a bare patch, one more of the same flow
            d = done.far(inside); want = 0.75 * np.maximum(at(space, inside), 0.8); o = np.argsort(-d / want); S = []
            for k in o[:4000]:
                if d[k] < want[k]: break
                if all(np.hypot(*(inside[k] - s)) > 6 for s in S): S.append(inside[k])
            if not S: break
            draw(S, 5.0)
        ink[pen].extend(smooth(q, 0.6) for q in main)
        if not joins: return
        tree, pts = cKDTree(np.vstack([densify(q, 0.1) for q in main])), np.vstack([densify(q, 0.1) for q in main])
        S = [s for i in range(1, len(lev), 2) for s in seeds(i)]
        for pair in trace(U, V, np.array(S), free):
            if done.far(pair[0][:1])[0] < gap: continue
            q = whole(pair[0]); q = np.vstack([pair[1][::-1], pair[0][1:]]) if q is None else q[:-1]
            for p2, where in joins:
                ok = where(q) & (done.far(q) > gap)
                for a, b in runs(ok):
                    if (b - a) * 0.2 < 12: continue
                    ends = [e for e, k in ((0, a - 1), (1, b)) if 0 <= k < len(q) and not where(q[k:k + 1])[0]]
                    c = q[a:b]; c = lean(c, done.tree, done.tree.data, [e for e in (0, 1) if e not in ends and done.far(c[-e][None])[0] < 0.75]); done.pts.append(densify(c, 0.12)); ink[p2].append(smooth(lean(c, tree, pts, ends, 4.0, 0.24, 3.0), 0.6))
            done._grow()
    light, dark = has("light"), no("light")
    # the hole, darkest: closed loops round a dot, in the part seen inside the disk and in the part seen below it
    con["hole"] = []
    for up in (True, False):
        e = s["d80i"] if up else s["d80o"]; side = has("d80i") if up else no("d80o"); rim = E1 + S1 * BC * np.column_stack([np.cos(TURN), np.sin(TURN)])
        rim = densify(rim, 0.1); wall = e.inner if up else e.q
        ok = has("hole")(GRID) & side(GRID); depth = np.zeros(len(GRID)); rho = np.hypot(*(GRID - E1).T)
        depth[ok] = np.minimum(S1 * BC - rho[ok], cKDTree(wall).query(GRID[ok])[0] - 0.52)
        out = MPath(e.inner if up else e.q).contains_points(GRID) != up
        depth[~ok] = np.minimum(S1 * BC - rho[~ok], np.where(out[~ok], -cKDTree(wall).query(GRID[~ok])[0] - 0.52, 99))
        F = gaussian_filter(depth.reshape(GX.shape), 1.2); lev = [0.12]
        G = np.hypot(*np.gradient(F, H)); o = np.argsort(F[F > 0]); f = F[F > 0][o]; g = np.maximum.accumulate(G[F > 0][o][::-1])[::-1]
        while lev[-1] < F.max() - 0.03: lev.append(lev[-1] + ((0.49 if up else 0.55) + 0.003 * lev[-1]) * min(g[min(np.searchsorted(f, lev[-1] + 0.1), len(g) - 1)], 1.0) + 0.02)
        gen = contourpy.contour_generator(XS, YS, F); con["hole"] += [smooth(q, 0.5) for v0 in lev for q in gen.lines(v0) if np.hypot(*np.diff(q, axis=0).T).sum() > 3]
    ink["k"] += con["hole"] + graded_disc(E2, S2 * BC, 0.46, 0.6, (0.12, -0.1))
    # blue: the plane ruled with straight parallel lines, passing over and under the hole
    tone(v["rule"], "rule", np.arange(-160, 150, 0.62), lambda p: has("blue")(p) & ~body(p) & ~has("night")(p) & ~has("table")(p),
         [IN["blue"], OUT["d80o"], OUT["night"], OUT["table"], OUT["hole"]], "b", [("k", light)])
    # night: orbits round the small hole seen at 60 deg
    r = [10.0]
    while r[-1] < 75: r.append(r[-1] + 0.35 + 0.002 * (r[-1] - 10))
    tone(v["low"], "orbit", r, lambda p: has("night")(p) & ~body(p), [IN["night"], OUT["fo"], OUT["d60o"]], "k", [("k", dark), ("b", light)])
    # table: orbits round the large hole seen at 60 deg
    r = [14.0]
    while r[-1] < 75: r.append(r[-1] + 0.26 + 0.006 * (r[-1] - 14))
    tone(v["above"], "orbit", r, lambda p: has("table")(p) & ~body(p), [IN["table"], OUT["fo"]], "o", [("k", light)])
    # the disk nearly edge-on, blue passing through its left end, and its other view inside the night plane
    tone(v["edge"], "orbit", np.linspace(6.62, 12.55, 23), ring, [IN["d80o"], OUT["d80i"], OUT["night"]], "o", [("b", has("cut"))], 5.0, 0.5)
    r = [6.5]
    while r[-1] < 16.6: r.append(r[-1] + 0.44 - 0.02 * (r[-1] - 6.5))
    tone(v["above"], "orbit", r, lambda p: has("night")(p) & has("d60o")(p) & ~has("fo")(p), [IN["night"], IN["d60o"], OUT["fo"]], "o", (), 7.0)
    ink["b"] += [v["face"].ring(r) for r in np.linspace(6.7, 9.75, 12)]
    order = (("underside", BLUE, "b"), ("upper face", OCHRE, "o"), ("hole and contour", BLACK, "k"))
    return {"layers": [(l, c, ink[p]) for l, c, p in order], "bounds": (0.0, 0.0, W0, H0)}
