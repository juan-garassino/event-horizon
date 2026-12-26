"""ALL SIDES AT ONCE, round 2. One Schwarzschild hole and its thin disk, seen from several sides at once.

World unit = 1 mm on the sheet (267 x 180, y up). The hole is shown twice: nearly edge-on (large, left) and nearly
face-on (small, right), sizes 3 : 2. Every plane is a flat straight-edged piece of the disk plane, drawn as light
really shows it at 30, 60 or 80 degrees; any bend in an edge is lensing. Where a plane crosses the disk, the disk
is shown from that plane's own viewpoint, so its outline breaks at the shared contour. Tone lines are true orbits
or rays of the stated view."""
from lens import *
from forms import *
from forms import _resample
from contourpy import contour_generator
from scipy.ndimage import gaussian_filter1d, gaussian_filter

OCHRE, BLUE = "#c07a1e", "#1f4a86"
W0, H0, P, H = 267.0, 180.0, 0.48, 0.4         # sheet, pitch of passes in a bold contour, field grid step
LENS = {i: Lens(i, wide=True) for i in (30, 60, 80)}
XS, YS = np.arange(0, W0 + H, H), np.arange(0, H0 + H, H)
GX, GY = np.meshgrid(XS, YS); GRID = np.column_stack([GX.ravel(), GY.ravel()])
TURN = np.linspace(0, 2 * np.pi, 1441)


class View:
    """One viewpoint on the hole centred at E: inclination, roll on the sheet, from above or below."""
    def __init__(self, E, S, incl, roll=0.0, below=False):
        self.E, self.S, self.c, self.below, self.L = np.array(E, float), S, np.cos(np.radians(incl)), below, LENS[incl]
        t = np.radians(roll); self.R = np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])
        self.rr = np.geomspace(6.0001, 159.9, 260); self.aa = np.linspace(0, 2 * np.pi, 721)
        A, R = np.meshgrid(self.aa, self.rr, indexing="ij")
        self.tab = self.L.b(0, A.ravel() + np.pi / 2, R.ravel()).reshape(A.shape); self.cache = {}

    def ring(self, r, a=TURN):
        q = self.L.image(0, a + np.pi / 2, np.full(len(a), max(float(r), 6.0001)))
        q = self.E + self.S * (q * [1, -1] if self.below else q) @ self.R
        if len(q) == len(TURN):                                             # smooth out the 1-degree steps of the table
            q = _resample(q, 2001)[:-1]; q = gaussian_filter1d(q, 1.6 * 2000 / np.hypot(*np.diff(q, axis=0).T).sum(), axis=0, mode="wrap"); q = np.vstack([q, q[:1]])
        return q

    def shadow(self, k=1.0):
        return self.E + self.S * BC * k * np.column_stack([np.cos(TURN), np.sin(TURN)])

    def see(self, p):
        """Disk-plane points (M) -> sheet."""
        p = np.asarray(p, float); r = np.clip(np.hypot(*p.T), 6.0001, 159.9); f = np.arctan2(p[:, 1], p[:, 0])
        q = self.L.image(0, np.arctan2(np.sin(f) * self.c, np.cos(f)) + np.pi / 2, r)
        return self.E + self.S * (q * [1, -1] if self.below else q) @ self.R

    def disk(self, q):
        """Sheet points -> disk plane x, y, radius (6 inside the inner edge)."""
        q = (np.atleast_2d(np.asarray(q, float)) - self.E) / self.S @ self.R.T
        if self.below: q = q * [1, -1]
        a = np.mod(np.arctan2(q[:, 1], q[:, 0]), 2 * np.pi); b = np.hypot(*q.T)
        k = a / self.aa[1]; i = np.minimum(k.astype(int), 719); w = k - i; r = np.empty(len(q))
        for s in range(0, len(q), 20000):                                   # invert b(alpha, r) row by row
            j = slice(s, s + 20000); T = self.tab[i[j]] * (1 - w[j])[:, None] + self.tab[i[j] + 1] * w[j][:, None]
            m = np.clip((T < b[j][:, None]).sum(1), 1, 259); u = np.arange(len(m))
            lo, hi = T[u, m - 1], T[u, m]; t = np.clip((b[j] - lo) / (hi - lo), 0, 1)
            r[j] = self.rr[m - 1] * (1 - t) + self.rr[m] * t
        f = np.arctan2(np.sin(a) / self.c, np.cos(a))
        return np.column_stack([r * np.cos(f), r * np.sin(f), r])

    def field(self, kind):
        """'orbit' = disk radius over the sheet, 'ray' = bearing round the hole, 'x'/'y' = straight chords of the disk."""
        if kind == "ray":
            return np.degrees(np.arctan2(GY - self.E[1], GX - self.E[0]))
        if "d" not in self.cache: self.cache["d"] = self.disk(GRID)
        F = self.cache["d"][:, dict(x=0, y=1, orbit=2)[kind]].reshape(GX.shape)
        return gaussian_filter(F, 1.2)


class Shape:
    def __init__(self, sides, strokes=None):
        self.sides, self.strokes = sides, strokes or [[c] for c in sides]; self.path = MPath(np.vstack(sides)); self.m = self.path.contains_points(GRID)
    def has(self, p):
        return self.m if p is GRID else self.path.contains_points(p)

def pane(view, corners):
    """A straight-edged piece of the disk plane whose lensed corners land on the given sheet points."""
    d = view.disk(corners)[:, :2]; t = np.linspace(0, 1, 500)[:, None]
    ch = [a + (b - a) * t for a, b in zip(d, np.roll(d, -1, 0))]; far = [np.hypot(*c.T) > 6.02 for c in ch]
    sides = [view.see(c) for c in ch]                                       # the disk has no gas inside r = 6: an edge stops there
    return Shape(sides, [[c[a:b] for a, b in runs(f)] for c, f in zip(sides, far)])


class In(dict):
    """in_[name] -> bool for each point; lazily evaluated."""
    def __init__(self, shapes, p): self.s, self.p = shapes, p
    def __missing__(self, k): self[k] = self.s[k].has(self.p); return self[k]


def dist(p, tree):
    return tree.query(p, distance_upper_bound=6.0)[0] if tree is not None else np.full(len(p), 9.0)

def brush(c, w0, w1):
    """One loaded stroke of 0.2 mm steps: whole passes side by side; extra passes grow out of their neighbour as the
    stroke swells from w0 to w1 passes along its length."""
    m = len(c); T = np.gradient(gaussian_filter1d(c, 3, axis=0, mode="nearest"), axis=0); T /= np.maximum(np.hypot(*T.T), 1e-9)[:, None]
    N = np.column_stack([-T[:, 1], T[:, 0]]); u = np.linspace(0, 1, m); w = w0 + (w1 - w0) * u * u * (3 - 2 * u); out = [(0, c)]
    for k in range(1, int(np.ceil(max(w0, w1)))):
        for a, b in runs(w > k + (0.2 if w0 != w1 else 0)):
            if b - a < 60: continue
            i = np.arange(a, b); far = np.minimum(0.0 * i + 99, (i - a) * 0.2 if a > 0 else 99.0); far = np.minimum(far, (b - 1 - i) * 0.2 if b < m else 99.0)
            lift = np.clip(far / 7.0, 0, 1); lift = lift * lift * (3 - 2 * lift)
            out.append((k, c[a:b] + N[a:b] * ((k - 1 + 0.03 + 0.97 * lift) * P)[:, None]))
    return out

def hand(p):
    """The hand's drift over the whole sheet, slow and under a millimetre, so contacts stay contacts."""
    x, y = p.T
    return p + np.column_stack([0.45 * np.sin(y / 9.5 + 1.1) + 0.35 * np.sin((x + y) / 14.0), 0.45 * np.sin(x / 10.5 + 0.4) + 0.35 * np.sin((x - 1.3 * y) / 15.0 + 2)])


class Sheet:
    def __init__(self, shapes): self.sh, self.ink, self.con, self.tree = shapes, {"k": [], "o": [], "b": []}, [], None

    def at(self, p): return In(self.sh, p)

    def contour(self, name, weights, show=lambda i: True, pen="k", inward=True):
        """Draw the sides of a shape, each its own brush stroke (w0, w1 passes), where `show` holds. Call top first."""
        S = self.sh[name]; new = []; E = [densify(s, 0.2) for s in S.sides]
        for j, c in [(j, densify(c, 0.2)) for j, part in enumerate(S.strokes) for c in part]:
            if weights[j] is None: continue
            mid = len(c) // 3; t = c[mid + 1] - c[mid - 1]; nn = np.array([-t[1], t[0]]) / np.hypot(*t); turn = S.path.contains_points(c[mid:mid + 1] + nn * 0.3)[0] != inward
            w0, w1 = weights[j]
            if turn: c, w0, w1 = c[::-1], w1, w0
            oth = [e for i, e in enumerate(E) if i != j and weights[i]]; oth = cKDTree(np.vstack(oth)) if oth else None
            for k, q in brush(c, w0, w1):
                q = densify(q, 0.2); ok = (dist(q, self.tree) > P) & np.broadcast_to(show(self.at(q)), len(q))
                if k and len(E) > 1: ok &= (dist(q, oth) > k * P - 0.03) & (S.path.contains_points(q) == inward)
                new += [q[a:b] for a, b in runs(ok) if (b - a) * 0.2 > 2.5]
        self.ink[pen] += new; self.con += new; self.tree = cKDTree(np.vstack(self.con)) if self.con else None

    def tone(self, cell, pen, view, kind, s0, s1, minlen=4.0, q=85, span=None):
        """Fill a cell with whole true curves; the gap grows from s0 to s1 mm across the cell (s0 > s1 reverses it)."""
        """span: a larger cell that sets the curves, so the same orbits run on across a joint in another tone."""
        F = view.field(kind); m = np.broadcast_to((span or cell)(self.at(GRID)), len(GRID)).copy(); m[m] = dist(GRID[m], self.tree) > 0.5; m = m.reshape(GX.shape)
        if kind == "ray" and np.ptp(F[m]) > 300: F = np.mod(F, 360)
        gy, gx = np.gradient(F, H); g = np.hypot(gx, gy)[m]; f = F[m]; o = np.argsort(f); f, g = f[o], g[o]; n = len(f)
        lev, v = [], f[0]; gen = contour_generator(XS, YS, F)
        while v < f[-1]:
            i = np.searchsorted(f, v); lo, hi = max(i - 150, 0), min(i + 150, n)
            v += (s0 + (s1 - s0) * i / n) * np.percentile(g[lo:hi], q); lev.append(v)
        for v in lev[:-1]:
            for c in gen.lines(v):
                if len(c) < 8: continue
                loop = np.allclose(c[0], c[-1]); c = densify(gaussian_filter1d(c[:-1] if loop else c, 2, axis=0, mode="wrap" if loop else "nearest"), 0.15)
                ok = cell(self.at(c)) & (dist(c, self.tree) > 0.52)
                if loop and not ok.all(): k = int(np.argmin(ok)); c, ok = np.roll(c, -k, 0), np.roll(ok, -k)     # no seam in a whole orbit
                elif loop: c, ok = np.vstack([c, c[:1]]), np.r_[ok, True]
                self.ink[pen] += [c[a:b] for a, b in runs(ok) if (b - a) * 0.15 > minlen]

    def solid(self, cell, view, pitch=0.515, pen="k"):
        """The hole itself: near-solid, whole circles from the rim inwards."""
        for r in np.arange(view.S * BC - 0.05, 0.3, -pitch):
            c = view.E + r * np.column_stack([np.cos(TURN), np.sin(TURN)]); c = densify(c, 0.15)
            ok = cell(self.at(c)) & (dist(c, self.tree) > 0.5); self.ink[pen] += [c[a:b] for a, b in runs(ok) if (b - a) * 0.15 > 1.5]


def build():
    E1, S1, E2, S2 = (100, 104), 4.65, (204, 66), 3.1
    edge, above, under = View(E1, S1, 80, -14), View(E1, S1, 60, -14), View(E1, S1, 60, 24, below=True)
    top = View(E1, S1, 30, 10); face, low = View(E2, S2, 30, 30), View(E2, S2, 60, 12)
    v = dict(edge=edge, above=above, under=under, top=top, face=face, low=low)
    s = dict(light=pane(top, [(46, 172), (172, 164), (157, 36), (90, 3)]),
             night=pane(face, [(142, 177), (251, 146), (239, 82), (150, 56)]),
             blue=pane(under, [(5, 130), (92, 165), (50, 45), (22, 34)]),
             table=pane(View(E1, S1, 60, -6), [(38, 66), (176, 50), (262, 6), (56, 14)]),
             d80o=Shape([edge.ring(13)]), d80i=Shape([edge.ring(6)]), d60o=Shape([above.ring(17)]), d60i=Shape([above.ring(6)]),
             uo=Shape([under.ring(12)]), ui=Shape([under.ring(6)]),
             fo=Shape([face.ring(10.5)]), fi=Shape([face.ring(6)]), hole=Shape([edge.shadow()]), pupil=Shape([face.shadow()]))
    return Sheet(s), v


def piece():
    sh, v = build()
    disk = lambda i: (~i["night"] & i["d80o"] & ~i["d80i"]) | (i["night"] & i["d60o"] & ~i["d60i"] & ~i["fo"])
    hole = lambda i: i["hole"] & ~disk(i)
    inner = lambda i: (i["d80i"] & ~i["night"]) | (i["d60i"] & i["night"]) | i["hole"]
    eye2 = lambda i: i["fo"]
    free = lambda i: ~disk(i) & ~inner(i) & ~eye2(i)
    # contours, top first
    sh.contour("fo", [(5, 5)]); sh.contour("fi", [(3, 3)], inward=False)
    sh.contour("d80o", [(6, 6)], lambda i: ~i["night"]); sh.contour("d80i", [(3, 3)], lambda i: ~i["night"], inward=False)
    sh.contour("d60o", [(6, 6)], lambda i: i["night"] & ~i["fo"])
    sh.contour("night", [(3, 5), (5, 7), (6, 4), (6, 4)], lambda i: ~i["fi"] & ~i["hole"])
    sh.contour("blue", [None, (4, 4), None, None], disk)
    sh.contour("light", [(3, 4), (4, 6), (6, 3), (4, 3)], free); sh.contour("blue", [(2, 4), (4, 6), (6, 3), (4, 2)], free)
    sh.contour("table", [(3, 5), (5, 2), (2, 6), (5, 3)], free)
    # tone
    sh.solid(hole, v["edge"]); sh.solid(lambda i: i["pupil"], v["face"])
    d80 = lambda i: disk(i) & ~i["night"]
    sh.tone(lambda i: d80(i) & ~i["blue"], "o", v["edge"], "orbit", .56, .6, span=d80, minlen=13)
    sh.tone(lambda i: d80(i) & i["blue"], "k", v["edge"], "orbit", .56, .6, span=d80, minlen=13)
    sh.tone(lambda i: disk(i) & i["night"], "o", v["above"], "ray", 1.6, 2.6)
    sh.tone(lambda i: i["night"] & free(i) & ~i["light"], "k", v["low"], "orbit", .53, .85)
    sh.tone(lambda i: i["night"] & free(i) & i["light"], "b", v["low"], "orbit", .75, 1.1, minlen=7)
    sh.tone(lambda i: i["blue"] & free(i) & ~i["light"] & ~i["table"], "b", v["under"], "ray", .6, 1.0)
    sh.tone(lambda i: i["blue"] & free(i) & i["light"], "k", v["top"], "orbit", .55, 1.0, minlen=8)
    sh.tone(lambda i: i["blue"] & i["table"] & free(i) & ~i["light"], "k", v["under"], "orbit", .5, .8)
    tab = lambda i: i["table"] & free(i)
    sh.tone(lambda i: tab(i) & ~i["light"] & ~i["blue"], "o", v["above"], "orbit", .6, 1.5, span=tab)
    sh.tone(lambda i: tab(i) & i["light"], "k", v["above"], "ray", 1.2, 2.2)
    sh.tone(lambda i: i["fo"] & ~i["fi"] & ~i["night"], "b", v["face"], "orbit", .6, .9, minlen=13)
    out = [(lab, col, [hand(densify(q, 0.5)) for q in sh.ink[p]]) for lab, col, p in (("underside", BLUE, "b"), ("upper face", OCHRE, "o"), ("hole and contour", BLACK, "k"))]
    return {"layers": out, "bounds": (0.0, 0.0, W0, H0)}
