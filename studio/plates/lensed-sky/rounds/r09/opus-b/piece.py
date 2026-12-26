"""The shaft. Lensed sky, r09 opus-b.

The exact flat lens map (stereographic, hole-centred, nothing stretched) is laid out as the ground plan of a landscape.
Every image point is lowered straight down by the angle through which gravity turned its light, delta = Phi - (pi - theta).
Far from the hole light is not turned: an open plain. At the photon ring delta grows without limit while the plan radius
stops at the shadow edge: a bottomless shaft. Each half turn more round the hole is one more whole sky, one storey lower.
We hang in the air to one side and look obliquely down across it, in ordinary perspective.
A line ends on the page frame, or passes behind the shaft's near lip. Everything else closes."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

P = dict(ro=6.0, tilt=51, page=232,           # observer (M); pole of the ruling: angle from the point behind the hole, plan direction
         drop=0.33,                           # shaft depth per radian of turning, in shadow radii
         eye=(0.0, -3.8, 3.8), pitch=49.5, f=305, cx=148.5, cy=106,  # eye in shadow radii; pitch below horizontal; focal length mm
         skies=[(0, BLACK, 1.0, .5)] + [(k, RED if k % 2 else BLUE, 9.0, 4.5) for k in range(1, 6)])
N = 20001


class Relief:
    """Surface of revolution z(rho), rho in shadow radii, and the camera that looks at it."""
    def __init__(self, p):
        self.p = p; self.sky = sky = Sky(p["ro"]); self.k = np.tan(sky.shadow / 2)
        self.rho = np.tan(sky.theta[:-1] / 2) / self.k
        self.z = -p["drop"] * (sky.Phi[:-1] - (np.pi - sky.theta[:-1]))
        self.z[0] = -100.0                    # beyond the table (Phi > 14) the wall goes on straight down at the shadow radius
        self.E = np.array(p["eye"], float); a = np.radians(p["pitch"])
        self.fwd = np.array([0, np.cos(a), -np.sin(a)]); self.up = np.array([0, np.sin(a), np.cos(a)])

    def points(self, v, order):
        th, psi = self.sky.image(v, order); B = np.arctan2(np.hypot(v[:, 0], v[:, 1]), v[:, 2])
        Phi = (2 * (order // 2) + 1) * np.pi + (B if order % 2 else -B)
        r = np.tan(th / 2) / self.k
        return np.column_stack([r * np.cos(psi), r * np.sin(psi), -self.p["drop"] * (Phi - (np.pi - th))])

    def project(self, X):
        d = X - self.E; w = d @ self.fwd
        return self.p["f"] * np.column_stack([d[:, 0], d @ self.up]) / np.maximum(w, 1e-6)[:, None], w > 0.05

    def visible(self, X, n=500):
        """True where the straight line from the eye to X stays above the surface."""
        out = np.ones(len(X), bool); s = np.linspace(0.3, 0.9995, n)
        w = np.flatnonzero(np.hypot(X[:, 0], X[:, 1]) < 3)      # only the shaft can hide anything
        for i in np.array_split(w, len(w) // 1500 + 1):
            x = X[i]; q = self.E + s[:, None, None] * (x - self.E)
            r = np.hypot(q[..., 0], q[..., 1]); g = np.interp(r, self.rho, self.z, left=-1e9)
            out[i] = (q[..., 2] > g - 1e-5).all(0)
        return out


def pieces(R, X, box, eps=1e-3):
    q, front = R.project(X); lo, hi = np.array(box[:2]) + eps, np.array(box[2:]) - eps
    ok = front & ((q >= lo) & (q <= hi)).all(1); see = np.zeros(len(q), bool)
    if not ok.any(): return []
    see[ok] = R.visible(X[ok]); keep = ok & see
    if keep.all(): return [q]
    if not keep.any(): return []
    q, ok, see, front, keep = (a[:-1] for a in (q, ok, see, front, keep)); k = int(np.argmin(keep))
    q, ok, front, keep = (np.roll(a, -k, 0) for a in (q, ok, front, keep))
    def edge(p, o):
        d = o - p; s = np.where(d == 0, 1, d)
        return p + d * min(1, np.where(d > 0, (hi - p) / s, np.where(d < 0, (lo - p) / s, np.inf)).min())
    i = np.flatnonzero(np.diff(np.r_[0, keep.astype(int), 0])); out = []; n = len(q)
    for a, b in zip(i[::2], i[1::2]):
        c = [q[a:b]]
        if not ok[a - 1] and front[a - 1]: c.insert(0, edge(q[a], q[a - 1])[None])
        if not ok[b % n] and front[b % n]: c.append(edge(q[b - 1], q[b % n])[None])
        out.append(np.vstack(c))
    return [c for c in out if np.hypot(*np.diff(c, axis=0).T).sum() > 1]


def chain(q):
    q = list(q); out = [q.pop(0)] if q else []
    while q:
        e = out[-1][-1]; d = [min(np.hypot(*(c[0] - e)), np.hypot(*(c[-1] - e))) for c in q]; c = q.pop(int(np.argmin(d)))
        out.append(c if np.hypot(*(c[0] - e)) <= np.hypot(*(c[-1] - e)) else c[::-1])
    return out


def piece(p=P, n=N):
    R = Relief(p); pole = axis(p["tilt"], p["page"]); box = (15 - p["cx"], p["cy"] - 195, 282 - p["cx"], p["cy"] - 15)
    layers = []
    for order, pen, step, first in p["skies"]:
        q = [c for d in np.arange(first, 180, step) for c in pieces(R, R.points(circle(pole, d, n), order), box)]
        layers.append((f"sky {order + 1}", pen, chain(q)))
    return {"layers": layers, "bounds": box}
