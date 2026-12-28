"""Line endings. No line starts or stops in open paper: it ends ON the edge that hides it, or it parts from (runs into) its neighbour.

Two rays closer than the pen can separate are one line. So where a ray first gets room, it is eased out of its neighbour over a few mm: off its
own path by less than the gap between the two rays there, and exactly on it from then on. `off` in the report is that distance."""
import numpy as np
from scipy.spatial import cKDTree

DS = 0.25


def plen(q): return float(np.hypot(*np.diff(q, axis=0).T).sum()) if len(q) > 1 else 0.0
def unit(q): d = np.gradient(q, axis=0); return d / np.maximum(np.hypot(*d.T), 1e-9)[:, None]


TOUCH, SLOPE = 0.22, 0.10        # mm: two lines this close are one line for a 0.3 mm pen; and how fast they part (mm per mm: 6 degrees)


class Ink:
    """Finished lines, to which later ones may be joined."""

    def __init__(self): self.q, self.edge, self.tree = [], [], None

    def add(self, qs, edge=False): self.q += qs; self.edge += [edge] * len(qs); self.tree = None

    def build(self):
        if self.tree is None:
            self.P = np.vstack(self.q); self.id = np.concatenate([np.full(len(q), i) for i, q in enumerate(self.q)]); self.at = np.concatenate([np.arange(len(q)) for q in self.q])
            self.D = np.vstack([unit(q) for q in self.q]); self.n = np.array([len(q) for q in self.q]); self.tree = cKDTree(self.P); e = np.array(self.edge)[self.id]
            self.E = self.P[e]; self.etree = cKDTree(self.E) if e.any() else None

    def edge_ahead(self, path):
        """path: the true continuation of a ray, first point = its end. Points up to the edge it goes behind, or None."""
        self.build()
        if self.etree is None or len(path) < 1: return None
        d, i = self.etree.query(path, distance_upper_bound=0.8); j = int(np.argmin(d))
        if not d[j] < 0.3: return None
        first = int(np.flatnonzero(d < 0.3)[0]); j = first + int(np.argmin(d[first:first + 4])); return np.vstack([path[:j], self.E[i[j]][None]])

    def hugs(self, q, d=0.46):
        """True where q runs closer than d mm to an edge."""
        self.build(); return self.etree.query(q, distance_upper_bound=2.0)[0] < d

    def neighbour(self, p, t, far=1.9, turn=0.86):
        """Nearest finished line that runs along direction t beside point p: (its points, index there)."""
        self.build(); c = np.array(self.tree.query_ball_point(p, far), int)
        if not len(c): return None
        c = c[(np.abs(self.D[c] @ t) > turn) & (self.at[c] > 14) & (self.at[c] < self.n[self.id[c]] - 14)]
        if not len(c): return None
        i = c[np.argmin(np.hypot(*(self.P[c] - p).T))]; return self.q[self.id[i]], int(self.at[i])


def ease(q, nb, stats):
    """Bend the START of q out of line nb = (points, index): it leaves at 6 degrees or less and is back on its own path after about 20 times the gap."""
    line, i = nb; gap = float(np.hypot(*(line[i] - q[0])))
    if gap < 0.3: return q
    n = min(int(2 * (gap - TOUCH) / SLOPE / DS) + 1, int(0.46 * len(q)))
    if n < 8: return q
    near = line[max(i - 2 * n, 0):i + 2 * n + 1]; d, j = cKDTree(near).query(q[:n]); w = (1 - TOUCH / gap) * (1 - np.arange(n) / (n - 1)) ** 2
    out = q.copy(); out[:n] += w[:, None] * (near[j] - q[:n]); stats.append((gap - TOUCH, n * DS)); return out


def finish_end(full, a, g, ink, true_end):
    """How the line full[a:] begins. "true": frame, lamp or r = 0. "edge": it comes out from behind an edge (the points up to it). "own": its own
    path, followed back, meets its neighbour within a few mm (those points). "ease": it must be led out of its neighbour. "open": none of these."""
    if true_end: return ("true",)
    hit = ink.edge_ahead(full[max(a - 12, 0):a + 1][::-1])
    if hit is not None: return "edge", hit[::-1][:-1]
    if g is not None:
        i, close = a, 0
        while i > 0 and np.isfinite(g[i - 1]) and g[i] > 0.3 and close < 11 and a - i < 60: i -= 1; close += g[i] < 0.45
        if g[i] <= 0.3 and i < a:
            hit = ink.edge_ahead(full[i:a + 1][::-1])                       # an edge in the way comes first: nothing is drawn beyond it
            return ("edge", hit[::-1][:-1]) if hit is not None else ("own", full[i:a])
    nb = ink.neighbour(full[a], unit(full[a:a + 9])[0]); return ("ease", nb) if nb is not None else ("open",)
