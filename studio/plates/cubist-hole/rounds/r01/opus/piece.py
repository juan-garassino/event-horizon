"""ALL SIDES AT ONCE. One Schwarzschild hole, its thin disk seen from several sides at once.

World unit = 1 mm on the sheet (267 x 180, y up). Every plane is a flat piece cut from the disk plane (straight
edges or circles on the disk) and drawn as light really shows it at 30, 60 or 80 degrees, from above or below.
Its bent edges are the lensing. All planes share one centre, the shadow, which looks the same from every side."""
from lens import *
from forms import *
from scipy.ndimage import gaussian_filter1d

S, E = 4.85, np.array([112.0, 92.0])            # mm per M, the eye
OCHRE, BLUE = "#c07a1e", "#1f4a86"
PITCH = 0.48                                    # pass pitch inside a bold contour
LENS = {i: Lens(i, wide=True) for i in (30, 60, 80)}
RNG = np.random.default_rng(1907)


class View:
    """One viewpoint: inclination, roll on the sheet, from above or below, image order n."""
    def __init__(self, incl, roll=0.0, below=False, n=0):
        self.i, self.c, self.below, self.n, self.L = incl, np.cos(np.radians(incl)), below, n, LENS[incl]
        t = np.radians(roll); self.R = np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])

    def bearing(self, a, r):
        """Sheet points at image bearing a (view frame, radians) showing disk radius r."""
        q = self.L.image(self.n, a + np.pi / 2, r)
        return E + S * (q * [1, -1] if self.below else q) @ self.R

    def see(self, p):
        """Disk-plane points (M) -> sheet. The ray stays in the plane of the line of sight and the bearing."""
        p = np.asarray(p, float); r = np.clip(np.hypot(*p.T), 6.0001, 159.9)
        f = np.arctan2(p[:, 1], p[:, 0]) + np.pi * self.n
        return self.bearing(np.arctan2(np.sin(f) * self.c, np.cos(f)), r)

    def disk(self, q):
        """Sheet points -> disk plane (inverse of see)."""
        q = (np.atleast_2d(np.asarray(q, float)) - E) / S @ self.R.T
        if self.below: q = q * [1, -1]
        out, rr = [], np.geomspace(6.0001, 159.9, 1500)
        for x, y in q:
            a = np.arctan2(y, x); b = self.L.b(self.n, np.full(1500, a + np.pi / 2), rr)
            r = np.interp(np.hypot(x, y), b, rr); f = np.arctan2(np.sin(a) / self.c, np.cos(a)) + np.pi * self.n
            out.append([r * np.cos(f), r * np.sin(f)])
        return np.array(out)

    def local(self, g):
        """Sheet bearing (degrees) -> view-frame bearing (radians)."""
        t = np.arctan2(self.R[0, 1], self.R[0, 0]); a = np.radians(np.asarray(g, float)) - t
        return -a if self.below else a


class Plane:
    """sides: list of sheet curves that make the closed outline (each drawn as its own brush line)."""
    def __init__(self, name, view, sides, hole=None, glass=False):
        self.name, self.v, self.sides, self.hole, self.glass = name, view, sides, hole, glass
        self.path = MPath(np.vstack(sides)); self.hpath = MPath(hole) if hole is not None else None

    def has(self, p):
        m = self.path.contains_points(p)
        return m & ~self.hpath.contains_points(p) if self.hpath is not None else m


def pane(name, view, corners, **k):
    """Flat polygon on the disk whose lensed corners land on the given sheet points."""
    d = view.disk(corners); t = np.linspace(0, 1, 500)[:, None]
    return Plane(name, view, [view.see(a + (b - a) * t) for a, b in zip(d, np.roll(d, -1, 0))], **k)


def sector(name, view, r0, r1, g0, g1, **k):
    """Piece of the disk between two radii and two spokes; the spokes are straight rays from the eye."""
    a = view.local(np.linspace(g0, g1, 700)); A, B = (view.bearing(a, np.full(700, float(r))) for r in (r0, r1))
    ray = lambda p, q: p + (q - p) * np.linspace(0, 1, 200)[:, None]
    sides = [A, ray(A[-1], B[-1]), B[::-1], ray(B[0], A[0])]
    return Plane(name, view, [s for s in sides if np.hypot(*np.diff(s, axis=0).T).sum() > 3], **k)


# ---- line families: curves painted on the disk, whole lines only ----
def iso(view, r0, r1, g0, g1, n, at):
    """n whole orbits (circles on the disk) between two radii, evenly spaced on the sheet along the bearing `at`."""
    a = view.local(np.linspace(g0, g1, 1400)); rr = np.geomspace(r0 + 1e-4, r1 - 1e-4, 900)
    b = np.hypot(*(view.bearing(np.full(900, float(view.local(at))), rr) - E).T)
    return [view.bearing(a, np.full(1400, np.interp(v, b, rr))) for v in np.linspace(b[0], b[-1], n + 2)[1:-1]]

def spokes(view, r0, r1, g0, g1, n=63):
    r = np.geomspace(r0, r1, 500)
    return [view.bearing(np.full(500, float(view.local(g0 + (g1 - g0) * u))), r) for u in np.linspace(0, 1, n + 2)[1:-1]]


# ---- ink ----
def dist(p, tree):
    return tree.query(p, distance_upper_bound=6.0)[0] if tree is not None else np.full(len(p), 9.0)

def brush(side, inward, w0, w1, seed):
    """Bold hand contour: passes side by side, opening and closing with the pressure of the hand."""
    c = densify(side, 0.2); m = len(c); s = np.arange(m) * 0.2
    T = np.gradient(gaussian_filter1d(c, 2, axis=0, mode="nearest"), axis=0); T /= np.maximum(np.hypot(*T.T), 1e-9)[:, None]
    N = np.column_stack([-T[:, 1], T[:, 0]]) * inward
    rng = np.random.default_rng(seed); ph, L = rng.uniform(0, 6.28), rng.uniform(110, 170)
    w = w0 + (w1 - w0) * (0.5 + 0.5 * np.sin(2 * np.pi * s / L + ph)); out = [c]
    for k in range(1, int(w1 / PITCH) + 1):
        for a, b in runs(w > k * PITCH):
            if b - a < 60: continue
            i = np.arange(a, b); left = (i - a) * 0.2 if a > 0 else np.full(b - a, 9.0); right = (b - 1 - i) * 0.2 if b < m else np.full(b - a, 9.0)
            lift = np.clip(np.minimum(left, right) / 7.0, 0, 1); lift = lift * lift * (3 - 2 * lift)     # each pass grows out of its neighbour
            out.append(c[a:b] + N[a:b] * ((k - 1 + 0.35 + 0.65 * lift) * PITCH)[:, None])
    return out

def wave(p, amp, seed, period=(28, 70)):
    """Slow tremor of the hand along one line."""
    rng = np.random.default_rng(seed); s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]; d = np.zeros((len(p), 2))
    for _ in range(3):
        d += amp / 2 * np.sin(2 * np.pi * s[:, None] / rng.uniform(*period) + rng.uniform(0, 6.28, 2))
    return p + d

def hand(p):
    """The hand's drift over the whole sheet (up to about 0.8 mm, slow), so contacts stay contacts."""
    x, y = p.T
    return p + np.column_stack([0.42 * np.sin(y / 9.5 + 1.1) + 0.3 * np.sin((x + y) / 14.0), 0.42 * np.sin(x / 10.5 + 0.4) + 0.3 * np.sin((x - 1.3 * y) / 15.0 + 2)])


class Sheet:
    def __init__(self, planes):
        self.planes, self.ink, self.con, self.tree = planes, {"k": [], "o": [], "b": []}, [], None

    def shown(self, k, p, through=False):
        """Not hidden by a plane lying above plane k (glass planes let contours through)."""
        m = np.ones(len(p), bool)
        for q in self.planes[k + 1:]:
            if not (through and q.glass): m &= ~q.has(p)
        return m

    def contours(self, weights):
        for k in range(len(self.planes) - 1, -1, -1):
            P = self.planes[k]; w0, w1 = weights[P.name]
            edges = [densify(s, 0.3) for s in P.sides] + ([densify(P.hole, 0.3)] if P.hole is not None else [])
            new = []
            for j, side in enumerate(P.sides + ([P.hole] if P.hole is not None else [])):
                mid = len(side) // 2; t = side[mid + 1] - side[mid - 1]; nn = np.array([-t[1], t[0]]) / np.hypot(*t)
                inward = 1 if P.has(side[mid:mid + 1] + nn * 0.4)[0] else -1
                others = cKDTree(np.vstack([e for i, e in enumerate(edges) if i != j])) if len(edges) > 1 else None
                for i, line in enumerate(brush(side, inward, w0, w1, 100 * k + j)):
                    ok = self.shown(k, line, through=True) & (dist(line, self.tree) > 0.47)
                    if i: ok &= (dist(line, others) > i * PITCH - 0.05) & P.has(line)
                    new += [line[a:b] for a, b in runs(ok) if (b - a) * 0.2 > 1.5]
            self.ink["k"] += new; self.con += [densify(c, 0.1) for c in new]; self.tree = cKDTree(np.vstack(self.con))

    def fill(self, name, pen, family, pitch, over=None, clear_of=(), tremor=0.0, minlen=5.0):
        """Lay a line family in one cell: the shown part of a plane, optionally only where it overlaps `over`."""
        k = [p.name for p in self.planes].index(name); P = self.planes[k]; by = {p.name: p for p in self.planes}; laid = []; tree = None
        for j, c in enumerate(family):
            c = c[np.isfinite(c).all(1)]
            if len(c) < 3: continue
            c = densify(c, 0.15)
            if tremor: c = wave(c, tremor, 977 * k + j)
            ok = P.has(c) & self.shown(k, c) & (dist(c, self.tree) > 0.50)
            if over: ok &= by[over].has(c)
            for o in clear_of: ok &= ~by[o].has(c)
            if pitch: ok &= dist(c, tree) > pitch
            new = [c[a:b] for a, b in runs(ok) if (b - a) * 0.15 > minlen]
            laid += new
            if pitch and laid: tree = cKDTree(np.vstack(laid))
        self.ink[pen] += laid

    def dots(self, name, pen, pitch, size, over=None, clear_of=()):
        """Stipple: grains of gas on evenly spaced orbits, seen in this view."""
        k = [p.name for p in self.planes].index(name); P = self.planes[k]; by = {p.name: p for p in self.planes}; keep = []
        lo, hi = P.path.vertices.min(0), P.path.vertices.max(0); a = np.linspace(0, 2 * np.pi, 14)
        r = np.arange(6.4, 60, 0.12); th = np.arange(len(r)) * 2.399963
        pts = np.vstack([P.v.see(np.column_stack([r * np.cos(th + o), r * np.sin(th + o)])) for o in np.linspace(0, 6.28, 150, endpoint=False)])
        pts = pts[P.has(pts) & self.shown(k, pts) & (dist(pts, self.tree) > size + 0.75)]
        if over: pts = pts[by[over].has(pts)]
        for o in clear_of: pts = pts[~by[o].has(pts)]
        pts = pts[RNG.permutation(len(pts))]
        for p in pts:
            if all(np.hypot(*(p - q)) > pitch for q in keep):
                keep.append(p)
        self.ink[pen] += [q + np.column_stack([size * np.cos(a), size * np.sin(a)]) for q in keep]


def piece():
    tilt = -16
    top30, up60, low60 = View(30, 10, below=True), View(60, -8), View(60, 20, below=True)
    v80, v60, g80 = View(80, tilt), View(60, tilt), View(80, tilt, n=1)
    a = np.linspace(0, 2 * np.pi, 1200); circ = lambda r: E + r * np.column_stack([np.cos(a), np.sin(a)])
    planes = [
        pane("right", top30, [(138, 171), (232, 154), (253, 82), (172, 92)]),
        pane("crown", up60, [(40, 176), (150, 170), (131, 112), (81, 128.2)]),
        pane("sail", low60, [(3, 54), (71, 97), (94, 3)]),
        sector("ghost", g80, 6, 150, 188, 336, glass=True),
        Plane("eye", v80, [circ(S * BC)]),
        sector("brow", v60, 6, 20.5, 8, 84, glass=True),
        sector("tip", v60, 6, 20.5, 152, 190),
        sector("hat", v80, 6, 17, 84, 152),
        sector("wing", v80, 6, 27, -14, 8),
        sector("lid", v80, 6, 19, 190, 346),
    ]
    sh = Sheet(planes); heavy, mid = (1.3, 2.4), (0.9, 1.5)
    sh.contours(dict(right=mid, crown=mid, sail=mid, ghost=(0.9, 1.9), brow=(1.2, 2.1), tip=(0.9, 1.6), hat=heavy, eye=(0.1, 0.1), wing=heavy, lid=heavy))
    # ochre: the disk's upper face. blue: its underside. black: the hole, the contours, and two views in one place.
    sh.fill("hat", "o", iso(v80, 6, 17, 84, 152, 28, 84), 0)
    sh.fill("tip", "o", spokes(v60, 6, 21, 152, 190, 31), 0)
    sh.fill("wing", "o", iso(v80, 6, 27, -14, 8, 74, 0), 0)
    sh.fill("lid", "k", iso(v80, 6, 19, 190, 346, 5, 344), 0)
    sh.fill("brow", "o", iso(v60, 6, 20.5, 8, 84, 24, 45), 0, clear_of=("right", "crown"))
    sh.fill("brow", "k", iso(v60, 6, 20.5, 8, 84, 42, 45), 0, over="right", clear_of=("crown",))
    sh.fill("ghost", "b", iso(g80, 6, 150, 188, 336, 38, 254), 0.5, clear_of=("sail",))
    sh.fill("ghost", "k", iso(g80, 6, 150, 188, 336, 38, 254), 0, over="sail")
    sh.fill("crown", "k", spokes(up60, 6, 60, 60, 150, 50), 0)
    sh.fill("right", "b", iso(top30, 6, 40, -30, 90, 86, 20), 0, minlen=14)
    sh.dots("sail", "b", 2.3, 0.62)
    rim = cKDTree(np.vstack([c for c in sh.con if np.abs(np.hypot(*(c - E).T) - S * BC).max() > 0.6]))
    disc = lambda r: [circ(r)[u:v] for u, v in runs(sh.shown(4, circ(r)) & (dist(circ(r), rim) > 0.5)) if v - u > 8]
    sh.ink["k"] = [c for c in sh.ink["k"] if np.abs(np.hypot(*(c - E).T) - S * BC).max() > 0.6]
    for r in np.arange(S * BC, 0.3, -0.5): sh.ink["k"] += disc(r)
    # the ghost image goes on over the top, squeezed to a rim on the shadow's edge; weight added by hand, outwards
    c = g80.bearing(g80.local(np.linspace(-20, 194, 900)), np.full(900, 150.0)); u = np.linspace(0, 1, 900)
    for j in range(4):
        q = c + (c - E) / np.hypot(*(c - E).T)[:, None] * 0.48 * j
        ok = sh.shown(4, q) & (dist(q, rim) > 0.5) & (u > 0.07 * j + 0.02) & (u < 0.98 - 0.07 * j)
        sh.ink["b"] += [q[m:n] for m, n in runs(ok) if n - m > 30]
    out = [(lab, col, [hand(q if len(q) < 30 else densify(q, 0.5)) for q in sh.ink[p]]) for lab, col, p in (("underside", BLUE, "b"), ("upper face", OCHRE, "o"), ("hole and contour", BLACK, "k"))]
    return {"layers": out, "bounds": (0.0, 0.0, 267.0, 180.0)}
