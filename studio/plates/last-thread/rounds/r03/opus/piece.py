"""THREAD r03 opus, "Spun": the body of space drawn only with light that goes round it, spun into one line.

Body: the hoops t = +T and t = -T at every moment, r = 1 + cos(eta), x = +/-T sqrt(2/r - 1) = T tan(eta/2),
so r(x) = 2 T^2 / (T^2 + x^2); the widest hoop (x = 0) is the horizon, both tails are the last moment.
Skin: light sent round a hoop turns phi = eta, so phi - eta = const are null rays. STRANDS equal sheaves of
them, alternately inked and bare, cover the body: each is half a turn from the horizon to the thread, and
seen down the axis each ray is the cardioid r = 1 + cos(phi). Red: one sheaf, from the horizon on.
"""
import sys
from pathlib import Path
import numpy as np
from lens import *
from forms import Camera

T, MM = 0.32, 46.0             # comoving half section (M); mm per M
VIEW, TILT = 37.0, 24.0        # degrees the lit tail leans to the viewer; axis angle on the sheet
CX, CY = 0.36, 0.50            # centre of the horizon hoop in the frame
STRANDS, INKED = 14, 0.64      # sheaves round the tube; inked share of each
PITCH, NEAR = 0.54, 0.485       # mm: hatch pitch; closer than NEAR two lines become one
PHASE, REDK = np.radians(8.0), 9
STEP = 0.35                    # mm along a ray
THREAD, FUSE = 1.7, 0.95       # mm: a tail narrower than THREAD is outline and core; than FUSE, one line
D = 2 * np.pi / STRANDS

BW, BH = 267 / MM, 180 / MM
BOUNDS = (-CX * BW, -CY * BH, (1 - CX) * BW, (1 - CY) * BH)
cam = Camera(90 - VIEW, 0.0); V = -cam.fwd
S = 1.0 if V[0] > 0 else -1.0
_a = np.radians(TILT) - np.arctan2(S * cam.up[0], S * cam.right[0])
ROT = np.array([[np.cos(_a), np.sin(_a)], [-np.sin(_a), np.cos(_a)]])
VP, PHIV = np.hypot(V[1], V[2]), np.arctan2(V[2], V[1])


def prof(x): return 2 * T * T / (T * T + x * x)
def slope(x): return -4 * T * T * x / (T * T + x * x) ** 2
def eta(x): return 2 * np.arctan(x / T)
def limb(x): return np.arccos(np.clip(slope(x) * V[0] * S / VP, -1, 1))      # |psi| < limb faces the viewer


def surf(x, psi):
    r = prof(x); return np.stack([S * x * np.ones_like(psi), r * np.cos(psi + PHIV), r * np.sin(psi + PHIV)], -1)


def screen(P): return cam.project(np.reshape(P, (-1, 3)))[0].reshape(*P.shape[:-1], 2) @ ROT * MM    # mm


def clear(P):
    """True where nothing of the body stands between P and the viewer."""
    out = np.ones(len(P), bool)
    for d in np.r_[np.linspace(0.02, 1, 60), np.linspace(1.03, 9, 200)]:
        i = np.flatnonzero(out); q = P[i] + d * V
        out[i] = q[:, 1] ** 2 + q[:, 2] ** 2 >= prof(q[:, 0]) ** 2 * 0.9995
    return out


_x = np.sinh(np.linspace(-3.9, 3.9, 60000)) * 0.4
_s = np.r_[0, np.cumsum(np.hypot(np.diff(_x), 0.5 * (prof(_x)[1:] + prof(_x)[:-1]) * np.diff(eta(_x))))] * MM
X = np.interp(np.arange(0, _s[-1], STEP), _s, _x)
LO, HI = np.array(BOUNDS[:2]) * MM - 0.2, np.array(BOUNDS[2:]) * MM + 0.2
on_page = lambda q: ((q > LO) & (q < HI)).all(1)


def sheaf(c0, c1):
    """Lines of one inked sheaf: the two border rays, and between them hatch at an even pitch on paper.
    counted from the first border, each line parallel to it, ending on the second. Returns [(x, psi)]."""
    n, e, h = 60, eta(X), 1e-4; f = np.linspace(0, 1, n); c = c0 + (c1 - c0) * f
    r, dx = prof(X), (T * T + X * X) / (2 * T)
    kap = r * r / (r * r + dx * dx + np.sin(e) ** 2)          # the section across the sheaf is square to the rays
    E = np.clip(e[:, None] - kap[:, None] * (c - c.mean()), -np.pi + 2e-3, np.pi - 2e-3)
    G = T * np.tan(E / 2); psi = c + E
    B = (screen(surf(G, psi + h)) - screen(surf(G, psi - h))) / (2 * h)
    Gp, Gm = T * np.tan((E + h) / 2), T * np.tan((E - h) / 2)
    t = (screen(surf(Gp, psi + h)) - screen(surf(Gm, psi - h))) / (2 * h)
    g = np.abs(B[..., 0] * t[..., 1] - B[..., 1] * t[..., 0]) / np.maximum(np.hypot(t[..., 0], t[..., 1]), 1e-9)
    u = np.concatenate([np.zeros((len(X), 1)), np.cumsum(0.5 * (g[:, 1:] + g[:, :-1]), 1) * (c1 - c0) / (n - 1)], 1)
    W = u[:, -1]; out = [(G[:, 0], psi[:, 0]), (G[:, -1], psi[:, -1])]
    for k in range(1, int(W.max() / PITCH) + 1):
        for i, j in runs(W > k * PITCH):
            if (j - i) * STEP < 6: continue
            fr = np.array([np.interp(k * PITCH, u[m], f) for m in range(i, j)])
            ee = np.array([np.interp(a, f, E[m]) for a, m in zip(fr, range(i, j))])
            out.append((T * np.tan(ee / 2), c0 + (c1 - c0) * fr + ee))
    return out


class Ink:
    """What is on the paper so far; a new line that runs beside old ink joins it."""
    def __init__(self): self.pts, self.tree = [], None
    def add(self, qs):
        self.pts += [densify(q, 0.12) for q in qs if len(q) > 1]
        self.tree = cKDTree(np.vstack(self.pts))
    def beside(self, q, tol):
        return self.tree.query(q)[0] < tol
    def snap(self, p, tol):
        d, j = self.tree.query(p); return self.tree.data[j] if d < tol else None
    def join(self, q, k, step):
        """Carry the end k of path q on to the ink, along the path, in about 2 mm."""
        far = k + step * int(2.4 / STEP)
        if not 0 <= far < len(q): far = 0 if step < 0 else len(q) - 1
        d, j = self.tree.query(q[far]); return self.tree.data[j] if d < NEAR + 0.3 else None


def piece():
    ink = Ink(); edge, black, red = [], [], []
    xr = np.interp(np.linspace(0, 1, 24000), np.linspace(0, 1, len(X)), X)
    sides = []
    for sg in (-1, 1):                                        # outline of the body, front parts only
        psi = sg * limb(xr); P = surf(xr, psi); q = screen(P)
        ok = clear(P + 0.02 * V) & on_page(q) & (np.abs(slope(xr) * V[0] / VP) < 1); sides.append((q, ok))
    gap = 2 * prof(xr) * MM; axis = 0.5 * (sides[0][0] + sides[1][0])
    for sg in (-1, 1):                                        # the core of each thread; where it is alone it IS the thread
        ok = (gap <= THREAD) & (xr * sg > 0) & on_page(axis)
        edge += [axis[i:k] for i, k in runs(ok) if k - i > 4]
    core = cKDTree(np.vstack([densify(q, 0.1) for q in edge])) if edge else None
    for q, ok in sides:
        for i, k in runs(ok & (gap > FUSE)):
            if k - i < 5: continue
            s = q[i:k]
            if core is not None:                              # the two sides close on the core
                for end, at in ((0, i), (-1, k - 1)):
                    if gap[at] < FUSE * 1.02:
                        far = q[int(np.argmin(np.abs(np.hypot(*(q - q[at]).T) - 2.5) + 1e3 * (gap > gap[at])))]
                        e = core.data[core.query(far)[1]][None]; s = np.vstack([s, e]) if end else np.vstack([e, s])
            edge.append(s)
    for n, s in enumerate(edge):
        if core is not None and core.query(s[len(s) // 2])[0] < 0.05: continue   # an outline that passes behind the body ends on its edge
        rest = cKDTree(np.vstack([densify(q, 0.1) for m, q in enumerate(edge) if m != n]))
        for end in (0, -1):
            d, j = rest.query(s[end])
            if 0.02 < d < 1.2 and ((s[end] > LO + 1) & (s[end] < HI - 1)).all():
                s = np.vstack([s, rest.data[j]]) if end else np.vstack([rest.data[j], s])
        edge[n] = s
    wide = lambda x: 2 * prof(x) * MM > THREAD
    ink.add(edge)
    for k in sorted(range(STRANDS), key=lambda k: (k != REDK, k % 2, k)):
        for x, psi in sheaf(PHASE + k * D, PHASE + (k + INKED) * D):
            P = surf(x, psi); q = screen(P)
            keep = on_page(q) & wide(x) & (VP * np.cos(psi) - slope(x) * V[0] * S > 0); keep[keep] &= clear(P[keep] + 0.004 * V)
            near = np.zeros(len(q), bool); near[keep] = ink.beside(q[keep], NEAR - 0.02)
            for i, j in runs(near):                           # crossings and short brushes are left alone
                if (j - i) * STEP < 2.5: near[i:j] = False
            for i, j in runs(keep & ~near):
                if (j - i) * STEP < 6: continue
                s = q[i:j]; ends = []
                for m, st in ((i, -1), (j - 1, 1)):           # every end is carried on to the ink it meets
                    n = m + st; e = None
                    if 0 <= n < len(q) and on_page(q[n:n + 1])[0]:
                        e = ink.join(q, m, st) if near[n] else ink.snap(q[n], 0.8)
                        if not wide(x[n:n + 1])[0]:           # the last lines of a tail run into its core
                            e = core.data[core.query(q[np.clip(n + 8 * st, 0, len(q) - 1)])[1]]
                        if e is not None and (e - q[m]) @ (q[m] - q[m - 4 * st]) <= 0: e = None
                    ends.append(np.zeros((0, 2)) if e is None else e[None])
                s = np.vstack([ends[0], s, ends[1]]); xx = x[i:j]; new = [s]
                if k == REDK and xx[-1] > 0:                  # the flash starts on the horizon hoop
                    z = int(np.searchsorted(xx, 0.0)); red.append(s[z:])
                    if z > 3: black.append(s[:z + 1])
                else: black.append(s)
                ink.add(new)
    L = lambda qs: [q / MM for q in qs]
    return {"layers": [("space", BLACK, L(edge + black)), ("light", RED, L(red))], "bounds": BOUNDS}
