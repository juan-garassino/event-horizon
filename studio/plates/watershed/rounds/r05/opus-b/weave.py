"""Even spacing for a family of curves that all come out of one thread.

Curves are laid down one by one, coarse to fine. A curve that comes closer than its own distance d to one already drawn ends there, and its
end is led into that neighbour over a few millimetres, so it leaves it like a branch: two rays closer than about a pen width are one line."""
import numpy as np
from scipy.spatial import cKDTree


def runs_of(v):
    f = np.flatnonzero(np.diff(np.r_[0, np.asarray(v).astype(int), 0])); return list(zip(f[::2], f[1::2]))


def order(n):
    """0..n-1 from coarse to fine (both ends first, then every midpoint): list of (index, level)."""
    seen, out, step, lev = {0, n - 1}, [(0, 0), (n - 1, 0)], 1, 0
    while step < n - 1: step *= 2
    while step >= 1:
        for i in range(0, n, step):
            if i not in seen: seen.add(i); out.append((i, lev))
        step //= 2; lev += 1
    return out


class Weave:
    def __init__(self, h=0.2): self.h, self.trees, self.new, self.lines, self.rails = h, [], [], [], []

    def near(self, q):
        """Distance from each point to the nearest drawn curve, and which curve that is."""
        d = np.full(len(q), np.inf); who = np.full(len(q), -1); pend = [self.build(self.new)] if self.new else []
        for t, ids in self.trees + pend:
            e, j = t.query(q); m = e < d; d[m] = e[m]; who[m] = ids[j[m]]
        return d, who

    def build(self, ks): return cKDTree(np.vstack([self.lines[k] for k in ks])), np.concatenate([np.full(len(self.lines[k]), k) for k in ks])

    def add(self, q):
        self.lines.append(q); self.new.append(len(self.lines) - 1)
        if len(self.new) > 24: self.trees.append(self.build(self.new)); self.new = []

    def lay(self, q, d, least=10.0, reach=6.5, snap=1.8, box=None, rreach=None, own=2.0, both=28.0):
        """q: visible curve, h mm between points. Draw every part that keeps d mm from all that is drawn; join its loose ends.
        Where q itself ends within `snap` mm of a rail (an edge curve; not on the frame `box`), it is led onto it."""
        if len(q) < 6: return
        if not self.lines: self.add(q); return
        e, who = self.near(q); got = []; m = int(reach * d / self.h); g3 = min(m, int(own / self.h)); n = len(q)
        rail = [self.rail(p) if box is None or min(*p, *(np.array(box) - p)) > 0.5 else (np.inf, -1) for p in (q[0], q[-1])]
        (t0, r0), (t1, r1) = rail; keep = []
        for a, b in runs_of(e > d):                                       # a near miss is no reason to break the line
            if keep and a - keep[-1][1] < 2 * m and e[keep[-1][1]:a].min() > max(0.3, 0.4 * d): keep[-1][1] = b
            else: keep.append([a, b])
        for k, (a, b) in enumerate(keep):
            free = a <= g3 or n - b <= g3                                 # one end is the ray's own end
            if (b - a) * self.h < (min(least, 0.3 * n * self.h) if free else both): continue
            m0 = min(m, (a - keep[k - 1][1]) // 2) if k else m; m1 = min(m, (keep[k + 1][0] - b) // 2) if k + 1 < len(keep) else m
            if rreach: m0, m1 = [min(z, int(rreach * d / self.h)) if who[t] in self.rails else z for z, t in ((m0, max(a - 1, 0)), (m1, min(b, n - 1)))]
            if a > g3 or (a > 0 and t0 >= snap): head = self.join(q[max(a - m0, 0):a][::-1], who[a - 1])[::-1]; a0 = a
            elif t0 < 0.12: head, a0 = q[:0], 0                           # it already ends on the rail
            elif t0 < snap: a0, head = 0, self.land(q[::-1], r0)[::-1]
            else: head, a0 = q[:0], a
            if n - b > g3 or (n > b and t1 >= snap): tail = self.join(q[b:b + m1], who[b]); b0 = b
            elif t1 < 0.12: tail, b0 = q[:0], n
            elif t1 < snap: b0, tail = n, self.land(q, r1)
            else: tail, b0 = q[:0], b
            got.append(np.vstack([head, q[a0:b0], tail]))
        for g in got: self.add(g)

    def follow(self, q, a, b, far=6.0):
        """Let the visible run q[a:b] go on along its own path, at both ends, until it touches a rail (at most `far` mm on)."""
        m = int(far / self.h)
        for w, up in ((q[b - 1:b + m], 1), (q[max(a - m, 0):a + 1][::-1], 0)):
            if len(w) < 2 or not self.rails: continue
            t = np.min([cKDTree(self.lines[k]).query(w)[0] for k in self.rails], axis=0); hit = np.flatnonzero(t < 0.12)
            if len(hit): a, b = (a, b + hit[0]) if up else (a - hit[0], b)
        return a, b

    def rail(self, p): return min([(np.hypot(*(self.lines[k] - p).T).min(), k) for k in self.rails], default=(np.inf, -1))

    def land(self, q, k):
        """The last step from the end of q, straight on, to the rail k."""
        n = min(6, len(q) - 1); t = q[-1] - q[-1 - n]; t = t / np.hypot(*t); v = self.lines[k] - q[-1]; s = v @ t; o = np.abs(v @ [-t[1], t[0]])
        ok = (s > 0) & (s < 6) & (o < 0.15)
        if ok.any(): p = q[-1] + t * s[ok].min(); j = np.hypot(*(self.lines[k] - p).T).argmin(); return np.linspace(q[-1], self.lines[k][j], 8)[1:]
        j = np.hypot(*v.T).argmin(); return self.lines[k][j][None]

    def join(self, w, k):
        """Lead the points w (going away from the kept part) into the drawn curve k, or to its end if that comes first."""
        if k in self.rails and len(w): k = self.rail(w[-1])[1]                # onto the edge it really ends on
        p = self.lines[k]
        if len(w) < 2: return np.vstack([w, p[[cKDTree(p).query(w[-1])[1]]]]) if len(w) else w
        e, j = cKDTree(p).query(w); end = np.flatnonzero((j == 0) | (j == len(p) - 1)); n = end[0] + 1 if len(end) and k not in self.rails else len(w)
        if n < 0.7 * len(w) and k not in self.rails:                      # the neighbour is over too soon: go to the edge it ended on
            t, r = self.rail(p[j[n - 1]])
            if t < 0.3: return self.join(w, r)
        w, j = w[:n], j[:n]; s = np.arange(1, n + 1) / n
        return w + (p[j] - w) * (s ** 2)[:, None]


def mend(lines, keep=(), far=6.0, eps=0.06):
    """Where a curve starts out of the last few mm of another and goes on in its direction, the two are one line: drop the leftover tip."""
    L = [np.asarray(q) for q in lines]; n = 0
    step = lambda q: np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
    for i in range(len(L)):
        for q in (L[i], L[i][::-1]):
            p = q[0]; out = q[min(8, len(q) - 1)] - p
            for j in range(len(L)):
                if j == i or j in keep: continue
                for b, back in ((L[j], False), (L[j][::-1], True)):       # b runs towards the tip in question
                    d = np.hypot(*(b - p).T); k = d.argmin(); s = step(b)
                    if d[k] > eps or not 0.1 < s[-1] - s[k] < far or k < 10: continue
                    body = b[k - 8] - p; tip = b[k + 1:]
                    if out @ body > -0.7 * np.hypot(*out) * np.hypot(*body): continue
                    if any(np.hypot(*(tip - e).T).min() < eps for m, g in enumerate(L) if m not in (i, j) for e in (g[0], g[-1])): continue
                    b = np.vstack([b[:k], p]); L[j] = b[::-1] if back else b; n += 1
                    break
    return L, n


def ease(q, tip=0.6):
    """No crooked last half millimetre: the pen goes straight over the last `tip` mm at either end."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; k = (s > tip) & (s < s[-1] - tip); k[[0, -1]] = True; return q[k]


def loose(lines, w, h, eps=0.12):
    """The stroke ends that lie neither on the frame nor on another stroke."""
    out = []
    for i, q in enumerate(lines):
        for p in (q[0], q[-1]):
            if min(*p, w - p[0], h - p[1]) < 0.01: continue
            if min(seg(p, g) for j, g in enumerate(lines) if j != i) > eps: out.append(p)
    return np.array(out)


def seg(p, g):
    a, d = g[:-1], np.diff(g, axis=0); t = np.clip(((p - a) * d).sum(1) / np.maximum((d * d).sum(1), 1e-12), 0, 1); return np.hypot(*(a + t[:, None] * d - p).T).min()


def clip(q, w, h):
    """The parts of a polyline inside the sheet 0..w, 0..h, cut exactly on the frame."""
    lo, hi = np.array([1e-6, 1e-6]), np.array([w - 1e-6, h - 1e-6]); ok = ((q >= lo) & (q <= hi)).all(1); out = []
    def cut(a, b):                                                       # from a (inside) towards b (outside)
        d = b - a; t = [((hi if d[i] > 0 else lo)[i] - a[i]) / d[i] for i in (0, 1) if d[i] and not lo[i] <= b[i] <= hi[i]]; return a + d * min(t)
    for i, j in runs_of(ok):
        g = q[i:j]
        if i > 0: g = np.vstack([cut(q[i], q[i - 1]), g])
        if j < len(q): g = np.vstack([g, cut(q[j - 1], q[j])])
        out.append(g)
    return out


def tour(lines):
    """Pen order: always the nearest free end next."""
    left = list(lines); out = [left.pop(0)]
    while left:
        p = out[-1][-1]; d = np.array([[np.hypot(*(g[0] - p)), np.hypot(*(g[-1] - p))] for g in left]); i, s = np.unravel_index(d.argmin(), d.shape)
        g = left.pop(i); out.append(g[::-1] if s else g)
    return out
