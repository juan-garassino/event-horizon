"""THREAD r02 opus: the turned body of space, tiled by light.

Body: hoops t = +T and t = -T at every moment, r = 1 + cos(eta), x = +/-T sqrt(2/r - 1) = T tan(eta/2), so
r(x) = 2 T^2 / (T^2 + x^2). Light sent round a hoop from the horizon has turned phi = eta. The curves
phi + eta = k D and phi - eta = k D (light sent both ways round, from M equally spaced points) cut the body
into causal diamonds, all equal in light time and in angle. Alternate diamonds are hatched with hoops: a hoop is space at one
moment. Red: ONE flash, both ways round, on the hoop t = +T. Where the red ray has come within a pen width of
the outline the outline itself is drawn red: from there on they are one line.
"""
import sys
from pathlib import Path
import numpy as np
from lens import *
from forms import Camera

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import physics as ph

T, MM = 0.75, 46.0             # comoving half section; mm per M
VIEW, TILT = 14.0, 25.0        # degrees: lit tail comes toward the viewer; axis angle on the sheet
CX, CY = 0.36, 0.47            # belly centre in the frame
M = 10                         # diamonds round the tube
PITCH = 0.50                   # mm between hatch lines
SHORT = 2.4                    # mm: how much of one hatch line may bunch closer than PITCH, at the limb
PHI0 = np.radians(62.0)        # where the flash starts, from the viewer-facing meridian (90 = upper limb)
NRED, RPITCH = 7, 0.62         # lines in the red ribbon, mm between them where they leave the horizon
EDGE = 0.46                    # mm: closer to the outline than this, a line has merged with it
D = 2 * np.pi / M

BW, BH = 267 / MM, 180 / MM
BOUNDS = (-CX * BW, -CY * BH, (1 - CX) * BW, (1 - CY) * BH)
cam = Camera(90 - VIEW, 0.0)                 # right = (-sin a, cos a, 0)
V = -cam.fwd
S = 1.0 if V[0] > 0 else -1.0                # lit side toward the viewer
_a = np.radians(TILT) - np.arctan2(S * cam.up[0], S * cam.right[0])
ROT = np.array([[np.cos(_a), np.sin(_a)], [-np.sin(_a), np.cos(_a)]])
VP, PHIV = np.hypot(V[1], V[2]), np.arctan2(V[2], V[1])


def prof(x): return 2 * T * T / (T * T + x * x)
def slope(x): return -4 * T * T * x / (T * T + x * x) ** 2
def eta(x): return 2 * np.arctan(x / T)                       # signed: x < 0 is the hoop t = -T


def surf(x, psi):
    r = prof(x); return np.stack([S * x, r * np.cos(HAND * psi + PHIV), r * np.sin(HAND * psi + PHIV)], -1)


def screen(P): return cam.project(P)[0] @ ROT


HAND = 1.0
if screen(surf(np.zeros(1), np.array([1.5])))[0, 1] < 0: HAND = -1.0     # psi = +90 is the upper limb


def clear(P):
    """True where the ray from P to the viewer does not meet the body again."""
    out = np.ones(len(P), bool)
    for d in np.r_[np.linspace(0.03, 1, 50), np.linspace(1.05, 7, 110)]:
        q = P + d * V; out &= q[:, 1] ** 2 + q[:, 2] ** 2 >= prof(q[:, 0]) ** 2 * 0.9995
    return out


def visible(x, psi, P):
    front = VP * np.cos(psi) - slope(x) * V[0] * S > 1e-6
    front[front] &= clear(P[front]); return front


def gap(x, psi, dx, dpsi, tx, tpsi):
    """Paper distance (mm) to the neighbour displaced by (dx, dpsi), square to a line with direction (tx, tpsi)."""
    h = 1e-4
    A = (screen(surf(x + h, psi)) - screen(surf(x - h, psi))) / (2 * h)
    B = (screen(surf(x, psi + h)) - screen(surf(x, psi - h))) / (2 * h)
    t = A * np.reshape(tx, (-1, 1)) + B * np.reshape(tpsi, (-1, 1)); n = A * np.reshape(dx, (-1, 1)) + B * np.reshape(dpsi, (-1, 1))
    return MM * np.abs(n[:, 0] * t[:, 1] - n[:, 1] * t[:, 0]) / np.hypot(*t.T)


def wrap(a): return (a + np.pi) % (2 * np.pi) - np.pi


def deta(x): return 2 * T / (T * T + x * x)


def piece():
    X = np.sinh(np.linspace(-4.2, 4.2, 6000)) * 0.35
    black, red, edge, rim, chain = [], [], [], [], None
    for sg in (-1, 1):                                        # the outline of the turned body
        psi = sg * np.arccos(np.clip(slope(X) * V[0] * S / VP, -1, 1))
        P = surf(X, psi); ok = clear(P + 0.02 * V); ok &= np.abs(slope(X) * V[0] / VP) < 1
        rim.append((sg, screen(P), ok))
    tree = cKDTree(np.vstack([densify(q[i:k] * MM, 0.1) for _, q, ok in rim for i, k in runs(ok) if k - i > 2]))
    off = lambda q: tree.query(q * MM)[0]
    perp = MM * prof(0.0) / np.sqrt(1 + (2 * prof(0.0) / T) ** 2)        # mm per radian across a ray at the horizon
    dl = RPITCH / perp; half = (NRED / 2) * dl

    def in_ribbon(x, psi):
        s = wrap(psi - PHI0); e = eta(x)
        return (x > 0) & ((np.abs(s - e) < half) | (np.abs(s + e) < half))

    def add(x, psi, keep, store, tol=EDGE):
        P = surf(x, psi); q = screen(P); keep = keep.copy()
        keep &= (np.abs(q - [(BOUNDS[0] + BOUNDS[2]) / 2, (BOUNDS[1] + BOUNDS[3]) / 2]) < [BW / 2 + .1, BH / 2 + .1]).all(1)
        keep[keep] &= off(q[keep]) > tol; keep[keep] &= visible(x[keep], psi[keep], P[keep])
        got = [q[i:k] for i, k in runs(keep) if k - i > 2]; store += got
        return keep

    x = X[X > 0]; merge = None                                # red: each line is the ray from a neighbouring point
    for arm in (1, -1):
        for j in range(-(NRED // 2), NRED // 2 + 1):
            s = arm * (eta(x) + j * dl); lev = {0: 9, 2: 1}.get(abs(j), 0)
            g = gap(x, PHI0 + s, 0, dl, 1, arm * deta(x)) * 2 ** lev
            close = np.flatnonzero((g < 0.46) & (x > 0.12 * T)); stop = close[0] if len(close) else len(x)
            keep = (s * arm > 0) & (np.arange(len(x)) < stop) & (np.abs(s) < 1.0 * np.pi)
            done = add(x, PHI0 + s, keep, red)
            if j == 0 and arm < 0: merge = x[np.flatnonzero(done)[-1]]
    for sg, q, ok in rim:
        lit = (X > merge) & (sg < 0)
        edge += [q[i:min(k + 1, len(q))] for i, k in runs(ok & ~lit) if k - i > 2]
        red += [q[i:k] for i, k in runs(ok & lit) if k - i > 2]

    front = []
    for k in range(M):                                        # light fronts: the edges of the diamonds
        for sg in (1, -1):
            psi = wrap(PHI0 + k * D + sg * eta(X))
            near = gap(X, psi, 0, D, 1, sg * deta(X))
            add(X, psi, ~in_ribbon(X, psi) & (near > .46), front, 0.46)

    fronts = cKDTree(np.vstack([densify(q * MM, 0.08) for q in front + red]))
    for m in range(-M, M + 1, 2):                     # hoops inside alternate diamonds
        for n in range(M):
            ec, pc = m * D / 2, PHI0 + (2 * n + m + 1) * D / 2
            lo, hi = np.clip([ec - D / 2, ec + D / 2], -np.pi + 0.12, np.pi - 0.12)
            x0, x1 = T * np.tan(lo / 2), T * np.tan(hi / 2); flip = False
            x0 += 0.3 / MM; cellpart = []
            while x0 < x1:
                w = D / 2 - abs(eta(x0) - ec)
                step = PITCH / MM
                if w > 0:
                    psi = wrap(pc) + np.linspace(-w, w, 240); xs = np.full(240, x0); P = surf(xs, psi)
                    q = screen(P); part = []
                    vis = add(xs, psi, ~in_ribbon(xs, psi) & (fronts.query(q * MM)[0] > .455), part)
                    if vis.sum() > 2:
                        ds = MM * np.r_[0, np.hypot(*np.diff(q, axis=0).T)]
                        g = gap(xs, psi, 1, 0, 0, 1)[vis]; o = np.argsort(g); c = np.cumsum(ds[vis][o])
                        at = lambda mm: g[o][min(np.searchsorted(c, mm), len(o) - 1)]
                        step = PITCH / at(c[-1] / 2)                  # whole lines, even inside each diamond
                        if c[-1] > 3.2: step = max(step, .465 / at(min(SHORT, .5 * c[-1])))
                        step = np.clip(step, PITCH / MM / 1.5, .25)
                        part = [r for r in part if np.hypot(*np.diff(r, axis=0).T).sum() * MM > 0.7]
                        cellpart += [r[::-1] for r in part] if flip else part
                        flip = not flip
                x0 += step
            late = abs(ec) > np.radians(130)                  # on the tails one diamond is one stroke, there and back
            if sum(np.hypot(*np.diff(p, axis=0).T).sum() for p in cellpart) * MM < 14: continue   # a sliver at the limb
            for p in cellpart:
                if late and black and black[-1] is chain and np.hypot(*(p[0] - chain[-1])) * MM < 1.3:
                    black[-1] = chain = np.vstack([chain, p])
                else: black.append(p); chain = p
    return {"layers": [("space", BLACK, edge + front + black), ("light", RED, red)], "bounds": BOUNDS}
