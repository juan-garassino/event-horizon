"""ALL SIDES AT ONCE, round 5. One Schwarzschild hole and its thin disk, seen from several sides at once.

World unit = 1 mm (267 x 180, y up). Four large planes, each a straight-edged piece of a disk plane seen at a stated
angle, so every bow in an edge is light bending; the hole and its disk nearly edge-on (80 deg) and nearly face-on
(30 deg). The planes divide the sheet into facets. Nothing is cut: every line is a closed level line of one function
per facet, N(p) = the number of pen gaps from the facet edge; the gap opens as 1/rho falls (rho = sheet distance to the hole)."""
from lens import *
from field import *
import contourpy
from scipy.ndimage import label as components, gaussian_filter
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

OCHRE, BLUE = "#c07a1e", "#1f4a86"
W0, H0, CELL, PASS = 267.0, 180.0, 0.25, 0.49          # sheet, field grid step, gap between the passes of a contour
LENS = {i: Lens(i, wide=True) for i in (30, 60, 80)}
TURN = np.linspace(0, 2 * np.pi, 1441)
GX, GY = np.meshgrid(np.arange(0, W0 + CELL, CELL), np.arange(0, H0 + CELL, CELL))
GRID = np.column_stack([GX.ravel(), GY.ravel()])


class View:
    """The disk plane round a hole centred at E, seen at `incl` degrees from its axis, rolled on the sheet."""
    def __init__(self, E, S, incl, roll):
        self.E, self.S, self.c, self.L = np.array(E, float), S, np.cos(np.radians(incl)), LENS[incl]
        t = np.radians(roll); self.R = np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])

    def ring(self, r):
        q = self.L.image(0, TURN + np.pi / 2, np.full(len(TURN), max(float(r), 6.0001)))
        return smooth(np.vstack([q[:-1], q[:1]]) @ self.R * self.S + self.E, 1.0)

    def see(self, p):
        r = np.clip(np.hypot(*p.T), 6.0001, 159.9); f = np.arctan2(p[:, 1], p[:, 0])
        return self.E + self.S * self.L.image(0, np.arctan2(np.sin(f) * self.c, np.cos(f)) + np.pi / 2, r) @ self.R

    def disk(self, q):
        """Sheet point -> disk plane (M), by inverting b(alpha, r)."""
        q = (np.asarray(q, float) - self.E) / self.S @ self.R.T; rr = np.geomspace(6.0001, 159.9, 600); out = []
        for a, b in zip(np.arctan2(q[:, 1], q[:, 0]), np.hypot(*q.T)):
            r = np.interp(b, self.L.b(0, np.full(600, a + np.pi / 2), rr), rr); f = np.arctan2(np.sin(a) / self.c, np.cos(a))
            out.append((r * np.cos(f), r * np.sin(f)))
        return np.array(out)

    def pane(self, corners):
        """A straight-edged piece of the disk plane whose lensed corners land on the given sheet points."""
        d = self.disk(corners); t = np.linspace(0, 1, 900)[:, None]
        return np.vstack([smooth(self.see(a + (b - a) * t), 1.5) for a, b in zip(d, np.roll(d, -1, 0))])

    def shadow(self, less=0.0):
        return self.E + (self.S * BC - less) * np.column_stack([np.cos(TURN), np.sin(TURN)])


E1, S1, E2, S2 = (98, 103), 4.5, (208, 62), 2.75
RIM = 2.5 * PASS                                         # the white contour passes round the hole count as its rim
SHAPES = dict(
    light=View(E1, S1, 80, -10).pane([(38, 140), (226, 143), (184, 50), (96, 1)]),
    night=View(E2, S2, 80, 30).pane([(139, 108), (192, 178), (265, 98), (197, 53)]),
    blue=View(E1, S1, 60, 75).pane([(14, 24), (3, 128), (72, 174), (66, 42)]),
    table=View(E1, S1, 60, 165).pane([(264, 6), (178, 52), (18, 62), (50, 9)]),
    d80o=View(E1, S1, 80, -14).ring(14), d80i=View(E1, S1, 80, -14).ring(6), d60o=View(E1, S1, 60, -14).ring(21),
    fo=View(E2, S2, 30, 30).ring(15), fi=View(E2, S2, 30, 30).ring(6),
    hole=View(E1, S1, 80, 0).shadow(RIM), pupil=View(E2, S2, 30, 0).shadow(RIM))

# facet: (name, where, pen, passes, first gap, last gap); the first one that holds wins, so the list runs front to back
FACETS = [
    ("pupil", lambda i: i["pupil"], "k", 0, .50, .66),
    ("eye white", lambda i: i["fi"], None, 2, 0, 0),
    ("face, in night", lambda i: i["fo"] & i["night"], "b", 3, .52, 1.2),
    ("face", lambda i: i["fo"], None, 3, 0, 0),
    ("edge disk", lambda i: i["d80o"] & ~i["d80i"] & ~i["night"], "o", 3, .52, .95),
    ("disk at 60", lambda i: i["d60o"] & i["night"], "o", 4, .6, 1.8),
    ("hole", lambda i: i["hole"], "k", 0, .50, .66),
    ("inside", lambda i: i["d80i"], None, 2, 0, 0),
    ("night over light", lambda i: i["night"] & i["light"], "b", 4, .52, 1.4),
    ("night", lambda i: i["night"], "k", 4, .50, .82),
    ("blue over light", lambda i: i["blue"] & i["light"], "k", 4, .52, .9),
    ("light", lambda i: i["light"], None, 4, 0, 0),
    ("table", lambda i: i["table"], "o", 4, .52, 1.4),
    ("blue", lambda i: i["blue"], "b", 4, .52, 1.5),
]
HOLE_OF = {n: (E2, S2) for n in ("pupil", "face", "night")}


def label_at(p):
    has = {k: MPath(s).contains_points(p) for k, s in SHAPES.items()}
    out, free = np.zeros(len(p), int), np.ones(len(p), bool)
    for n, f in enumerate(FACETS, 1):
        m = free & f[1](has); out[m] = n; free &= ~m
    return out


def loops(F, m, levels, sig, minlen):
    """Closed level lines of F over the window of the mask."""
    out = []
    gen = contourpy.contour_generator(GX[0, m[1]], GY[m[0], 0], F)
    for v in levels:
        for q in gen.lines(float(v)):
            if np.hypot(*np.diff(q, axis=0).T).sum() >= minlen and np.allclose(q[0], q[-1]): out.append(smooth(q, sig))
    return out


def gaps(D, inside, start, s, lam=4.0):
    """N(p): how many pen gaps p lies from the edge. u = exp(-N/lam) solves (lam s)^2 lap(u) = u, so |grad N| is
    about 1/s where the edge is near and the loops round off inwards: no seams, no mitre, no ends."""
    N = (D - start) / s; fixed = inside & (D < start + 0.6); free = inside & ~fixed
    if not free.any(): return N
    idx = -np.ones(D.shape, int); idx[free] = np.arange(free.sum()); r, c = np.nonzero(free); k = idx[r, c]
    a2 = (lam * s[r, c] / CELL) ** 2; u = np.exp(-np.minimum(N, 60) / lam); rhs = np.zeros(len(k))
    rows, cols, vals = [k], [k], [4 * a2 + 1]
    for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        j = idx[r + dr, c + dc]; a = j >= 0
        rows.append(k[a]); cols.append(j[a]); vals.append(-a2[a]); rhs[~a] += a2[~a] * u[(r + dr)[~a], (c + dc)[~a]]
    A = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(k),) * 2)
    out = u.copy(); out[free] = spsolve(A.tocsc(), rhs)
    return np.where(inside, -lam * np.log(np.maximum(out, 1e-12)), N)


def piece(report=False):
    lab = label_at(GRID).reshape(GX.shape)
    edge = []
    for s in SHAPES.values():                                # which facets lie on the two sides of every edge point
        c = densify(np.vstack([s, s[:1]]), 0.06); t = np.gradient(c, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-9)[:, None]
        n = np.column_stack([-t[:, 1], t[:, 0]]) * 0.05
        edge.append(np.column_stack([c, label_at(c + n), label_at(c - n)]))
    edge = np.vstack(edge); edge = edge[edge[:, 2] != edge[:, 3]]
    ink = {"k": [], "o": [], "b": []}
    for n, (name, _, pen, passes, s0, s1) in enumerate(FACETS, 1):
        parts, count = components(lab == n)
        rim = cKDTree(edge[(edge[:, 2] == n) | (edge[:, 3] == n), :2]) if (lab == n).any() else None
        for part in range(1, count + 1):
            M = parts == part; area = M.sum() * CELL ** 2
            if report and area > 0.5: print(name, part, round(area), GRID[M.ravel()].mean(0).round())
            if area < 12: continue
            r, c = np.nonzero(M); m = (slice(max(r.min() - 6, 0), r.max() + 7), slice(max(c.min() - 6, 0), c.max() + 7))
            In, X, Y = M[m], GX[m], GY[m]
            D = rim.query(np.column_stack([X.ravel(), Y.ravel()]))[0].reshape(X.shape) * np.where(In, 1, -1)
            ink["k"] += loops(D, m, PASS / 2 + PASS * np.arange(passes), 0.3, 6)
            if pen is None: continue
            start = PASS * (passes - 0.5) if passes else PASS / 2 - s0
            if name in ("hole", "pupil"): w = np.clip(D / D.max(), 0, 1)
            else:
                E, S = HOLE_OF.get(name, (E1, S1)); w = S / np.hypot(X - E[0], Y - E[1]).clip(S * 3)   # 1 / rho on the sheet
                lo, hi = w[In].min(), w[In].max(); w = np.clip((hi - w) / (hi - lo), 0, 1)              # deep = tight
            s = s0 + (s1 - s0) * w; N = gaps(D, In & (D > 0), start, s)
            N = np.where(In, N, -1.0); top = N.max()
            ink[pen] += loops(N, m, np.arange(1, top - 0.15), 0.45, 5)
    out = [(l, col, ink[p]) for l, col, p in (("underside", BLUE, "b"), ("upper face", OCHRE, "o"), ("hole and contour", BLACK, "k"))]
    return {"layers": out, "bounds": (0.0, 0.0, W0, H0)}


if __name__ == "__main__":
    piece(report=True)
