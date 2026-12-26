"""Even line placement for families of light rays: which rays are drawn, and from where to where.

A ray is a true curve; the only freedom is where the pen joins it. Rule: a ray enters where it is one pen's room away from the ink that is
already there (it splits off its neighbour like a branch), and leaves where that room is gone (it merges).
Rays are tried in GOLDEN order: number i of n goes in at step i -> i * m mod n (n, m neighbours in the Fibonacci numbers). The end result is
every step once, equal steps; on the way each new ray falls beside one neighbour, at the ratio 0.38 : 0.62, never in rows. So the
places where rays split off are spread evenly and never line up into a front.
"""
import numpy as np

FIB = [1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233, 377, 610, 987, 1597, 2584]
MM = 0.2                                     # mm between samples along a line
X0, X1, Y0, Y1 = 15.0, 282.0, 15.0, 195.0


def runs(mask):
    i = np.flatnonzero(np.diff(np.r_[0, np.asarray(mask).astype(int), 0])); return list(zip(i[::2], i[1::2]))


def golden(n):
    """All of 1..n-1 (n a Fibonacci number), each once, every prefix spread as evenly as possible."""
    m = FIB[FIB.index(n) - 1]; return [(i * m) % n for i in range(1, n)]


def plen(q): return float(np.hypot(*np.diff(q, axis=0).T).sum()) if len(q) > 1 else 0.0


def on_sheet(q, pad=0.25): return (q[:, 0] > X0 - pad) & (q[:, 0] < X1 + pad) & (q[:, 1] > Y0 - pad) & (q[:, 1] < Y1 + pad)


def evenly(q, *others, step=MM):
    """Resample a page curve to even steps, carrying other columns along."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; t = np.linspace(0, s[-1], max(int(np.ceil(s[-1] / step)) + 1, 2))
    f = lambda a: np.interp(t, s, a); return (np.column_stack([f(q[:, 0]), f(q[:, 1])]), *[f(o) for o in others])


class Ink:
    """Distance (mm) from any place to the ink already on the sheet, known up to FAR."""
    PX, FAR = 0.05, 1.3

    def __init__(self):
        n = int(np.ceil(self.FAR / self.PX)); g = np.arange(-n, n + 1); x, y = np.meshgrid(g, g); d = np.hypot(x, y) * self.PX; k = d < self.FAR
        self.dx, self.dy, self.d = x[k], y[k], d[k].astype(np.float32); self.a = np.full((int(212 / self.PX), int(299 / self.PX)), self.FAR, np.float32)

    def ij(self, q): return np.clip(np.rint(q[:, 1] / self.PX), 0, self.a.shape[0] - 1).astype(int), np.clip(np.rint(q[:, 0] / self.PX), 0, self.a.shape[1] - 1).astype(int)
    def gap(self, q): return self.a[self.ij(q)]

    def add(self, q):
        i, j = self.ij(evenly(q, step=0.1)[0]); H, W = self.a.shape
        for p in range(0, len(i), 400):
            ii, jj = (i[p:p + 400, None] + self.dy).ravel(), (j[p:p + 400, None] + self.dx).ravel(); ok = (ii >= 0) & (jj >= 0) & (ii < H) & (jj < W)
            np.minimum.at(self.a, (ii[ok], jj[ok]), np.broadcast_to(self.d, (len(i[p:p + 400]), len(self.d))).ravel()[ok])


def fit(ink, q, need, least=10.0, lo=0.9, reach=2.7, keep_end=False):
    """The stretches (a, z) of the ray q that have room. need: mm to the nearest ink where the ray may join.
    A stretch is then carried on, up to `reach` mm at each end, until it touches the line it splits from or merges with, or the end of q."""
    g = ink.gap(q); out = []; n = len(q); r = int(reach / MM)
    for a, z in runs(g >= lo * need):
        if not (g[a:z] >= need[a:z]).any(): continue
        a0, z0 = a, z
        i = max(a - r, 0); w = g[i:a + 1]; a = i + int(np.argmin(w)) if len(w) and w.min() < 0.16 else i
        j = min(z + r, n); w = g[z - 1:j]; z = z + int(np.argmin(w)) if len(w) and w.min() < 0.16 else j
        if (z0 - a0) * MM >= least or ((z0 - a0) * MM >= 1.2 and g[a] < 0.2 and g[z - 1] < 0.2 and (z - a) * MM > 2.4): out.append((a, z))
    return out
