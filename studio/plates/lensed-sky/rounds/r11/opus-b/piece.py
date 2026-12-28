"""The well and its edge. Lensed sky, r11 opus-b, finishing r10/opus-b ("The well has a floor").

One sphere of directions is ruled with parallels about one tilted pole. The same ruling is imagined on the far sky and on the
hole's own horizon. Every line of sight ends on one or the other after sweeping an angle Phi round the hole: b > 3 sqrt 3 comes
from the sky (physics.Sky), b < 3 sqrt 3 has landed on the horizon (horizon.Horizon). Both sweeps grow without limit at the
shadow edge, so sky and horizon are each seen whole again and again, crowding onto that edge from its two sides.

ONE RADIAL MAP for the whole sheet. rho = exact stereographic radius / shadow radius, e = |rho - 1| = true distance from the
shadow edge. Drawn distance = (e + c e^(1/p)) / (1 + c): the true distance plus a fixed share of its p-th root, the same law outside and
inside; 0 at the edge, 1 at the centre, true proportion far away.
DEPTH: a point sinks with the angle delta by which its light was turned, h (1 - exp(-delta / tau)). Light turned without limit, and
light that never returns, share the lowest level: a floor, whose rim is the photon ring.
ONE RULING: a circle every degree. The first sky shows all of them, every other view a whole fraction: each 7th, 14th or 28th.
PEN = how far round the hole the light went: black under half a turn, red half to one turn, blue one turn or more.
Every stroke closes or ends on the page frame. Nothing is hidden: python piece.py checks that the page map never folds."""
import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import maximum_filter1d
sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[3] / "data")]
from physics import *
from horizon import Horizon
sys.path.append(str(Path(__file__).resolve().parents[5] / "kit"))
from lens import BLACK, RED, BLUE

P = dict(ro=16.0, tilt=45.7713, page=214.1091,             # observer (M); pole of the ruling: angle from the point behind the hole, plan direction
         p=4.6157, c=5.6947, h=1.2001, tau=1.1365,       # radial map; depth law (shadow radii, radians)
         ey=-3.5837, ez=3.0887, pitch=62.4198, wid=205.95, mid=104.85,  # eye (shadow radii), pitch; Einstein ring: width, mid-height on the page, mm
         full=[("sky", 0, BLACK, 1, 1), ("sky", 1, RED, 7, 7), ("sky", 2, BLUE, 28, 28), ("sky", 3, BLUE, 28, 28),   # pen, step, first circle (degrees)
               ("horizon", 2, BLUE, 28, 28), ("horizon", 1, RED, 14, 14), ("horizon", 0, BLACK, 7, 7)],
         later=dict(sky=(4, 5, 6), horizon=(3, 4, 5)))   # views too narrow for a ruling: one circle each, the ruling's 84th degree
N = 20001


class Well:
    def __init__(self, p):
        self.p = p; self.src = dict(sky=Sky(p["ro"]), horizon=Horizon(p["ro"])); self.k = np.tan(self.src["sky"].shadow / 2)
        self.E = np.array([0, p["ey"], p["ez"]], float); a = np.radians(p["pitch"])
        self.fwd, self.up = np.array([0, np.cos(a), -np.sin(a)]), np.array([0, np.sin(a), np.cos(a)]); self.f = 1.0
        t = np.linspace(0, 2 * np.pi, 721); ring = self.src["sky"].ring
        q = self.page(self.surface("sky", np.full(721, ring), np.full(721, np.pi), t))
        self.f = p["wid"] / np.ptp(q[:, 0]); y = q[:, 1] * self.f
        self.cx, self.cy = 148.5, p["mid"] + (y.max() + y.min()) / 2          # page mm of the eye's axis, y down
        self.box = (15 - self.cx, self.cy - 195, 282 - self.cx, self.cy - 15)

    def plan(self, side, th):
        """The one radial map: viewing angle -> plan radius (photon ring = 1)."""
        e = np.abs(np.tan(np.asarray(th) / 2) / self.k - 1); d = (e + self.p["c"] * e ** (1 / self.p["p"])) / (1 + self.p["c"])
        return 1 + d if side == "sky" else 1 - d

    def surface(self, side, th, Phi, psi):
        """Direction (th, psi) on the observer's sky, light swept Phi -> point of the well."""
        r = self.plan(side, th); h = self.p["h"]
        z = -h * (1 - np.exp(-(Phi - (np.pi - th)) / self.p["tau"])) if side == "sky" else np.full(len(r), -h)
        return np.column_stack([r * np.cos(psi), r * np.sin(psi), z])

    def page(self, X):
        d = X - self.E; w = d @ self.fwd; q = self.f * np.column_stack([d[:, 0], d @ self.up]) / np.maximum(w, .02)[:, None]
        q[w < .02] = np.array([0, -1e5]); return q

    def curve(self, side, order, d, n=N):
        """Page image (closed) of the parallel at d degrees from the pole, painted on the sky or on the horizon."""
        v = circle(axis(self.p["tilt"], self.p["page"]), d, n); th, psi = self.src[side].image(v, order)
        B = np.arctan2(np.hypot(v[:, 0], v[:, 1]), v[:, 2]); Phi = (2 * (order // 2) + 1) * np.pi + (B if order % 2 else -B)
        return self.page(self.surface(side, th, Phi, psi))

    def photon_ring(self, n=4001):
        t = np.linspace(0, 2 * np.pi, n); return self.page(np.column_stack([np.cos(t), np.sin(t), np.full(n, -self.p["h"])]))


def cut_at_frame(c, box, eps=1e-3):
    """Pieces of a closed curve inside the page, each ending exactly on the frame; a curve wholly inside stays closed."""
    lo, hi = np.array(box[:2]) + eps, np.array(box[2:]) - eps
    c = c[:-1]; ok = ((c >= lo) & (c <= hi)).all(1)
    if ok.all(): return [np.vstack([c, c[:1]])]
    if not ok.any(): return []
    k = int(np.argmin(ok)); c, ok = np.roll(c, -k, 0), np.roll(ok, -k); c, ok = np.vstack([c, c[:1]]), np.r_[ok, False]
    def edge(p, o):
        d = o - p; s = np.where(d == 0, 1, d)
        return p + d * min(1, np.where(d > 0, (hi - p) / s, np.where(d < 0, (lo - p) / s, np.inf)).min())
    i = np.flatnonzero(np.diff(ok.astype(int)))
    return [np.vstack([edge(c[a + 1], c[a]), c[a + 1:b + 1], edge(c[b], c[b + 1])]) for a, b in zip(i[::2], i[1::2])]


def vertices(q, tol=.003, longest=.5, shortest=.06):
    """The same curve (page mm) as a polyline that leaves it by about tol: 0.5 mm chords on the flat, much shorter round a tip.
    A closed curve starts at its sharpest point, where the join does not show. (With through(): worked out by opus-a, r11.)"""
    q = q[np.r_[True, np.hypot(*np.diff(q, axis=0).T) > 1e-9]]; closed = np.hypot(*(q[0] - q[-1])) < 1e-9
    def bend(q, w=3, h=.02):                                       # curvature along the curve, from its turn over 2 w h mm
        a = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; t = np.linspace(0, a[-1], max(int(a[-1] / h), 8) + 1)
        z = np.interp(t, a, q[:, 0]) + 1j * np.interp(t, a, q[:, 1]); k = np.zeros(len(z))
        if closed: z = np.r_[z[-w - 1:-1], z, z[1:w + 1]]
        f, b = z[2 * w:] - z[w:-w], z[w:-w] - z[:-2 * w]; turn = np.abs(np.angle(f * np.conj(b))) / (w * t[1])
        k[slice(None) if closed else slice(w, -w)] = turn; return a, t, k
    a, t, k = bend(q)
    if closed:
        i = int(np.searchsorted(a[:-1], t[int(np.argmax(k))])) % (len(q) - 1); q = np.roll(q[:-1], -i, 0); q = np.vstack([q, q[:1]]); a, t, k = bend(q)
    k = maximum_filter1d(k, 21, mode="wrap" if closed else "nearest")
    c = np.r_[0, np.cumsum(t[1] / np.clip(np.sqrt(8 * tol / np.maximum(k[1:], 1e-9)), shortest, longest))]
    s = np.interp(np.linspace(0, c[-1], int(np.ceil(c[-1])) + 1), c, t)
    return np.column_stack([np.interp(s, a, q[:, 0]), np.interp(s, a, q[:, 1])])


def through(v, box):
    """The renderer keeps every second point of a 0.25 mm walk along what it is given, which would chamfer the sharp tips. This
    makes the walk land on the chosen vertices: between two of them the path detours to a point 0.25 mm from both, and that is
    the point the renderer drops. What is drawn is v, vertex for vertex."""
    p, q = v[:-1], v[1:]; d = q - p; c = np.hypot(*d.T); h = np.sqrt(np.maximum(.0625 - c * c / 4, 0)); m = (p + q) / 2
    n = np.column_stack([-d[:, 1], d[:, 0]]) / np.maximum(c, 1e-12)[:, None] * h[:, None]
    room = lambda z: np.minimum(z - np.array(box[:2]), np.array(box[2:]) - z).min(1)
    out = np.empty((2 * len(v) - 1, 2)); out[::2] = v
    out[1::2] = np.where((room(m + n) >= room(m - n))[:, None], m + n, m - n); return out


def chain(q):
    """Same strokes, ordered and turned so the pen lifts are short."""
    q = list(q); out = [q.pop(0)]
    while q:
        e = out[-1][-1]; d = [min(np.hypot(*(c[0] - e)), np.hypot(*(c[-1] - e))) for c in q]; c = q.pop(int(np.argmin(d)))
        out.append(c if np.hypot(*(c[0] - e)) <= np.hypot(*(c[-1] - e)) else c[::-1])
    return out


def piece(p=P, n=N):
    W = Well(p); layers = []
    draw = lambda curves: [through(v, W.box) for v in chain([vertices(s) for c in curves for s in cut_at_frame(c, W.box)])]
    for side, order, pen, step, first in p["full"]:
        layers.append((f"{side} view {order + 1}", pen, draw(W.curve(side, order, d, n) for d in np.arange(first, 180 - 1e-6, step))))
    layers.append(("later views and photon ring", BLUE, draw([W.curve("sky", k, 84, n) for k in p["later"]["sky"]] + [W.photon_ring()]
                   + [W.curve("horizon", k, 84, n) for k in p["later"]["horizon"][::-1]])))
    return {"layers": layers, "bounds": W.box}


def check(p=P):
    """The page map is one-to-one (area element of one sign everywhere on the sheet), so no part of the well hides another."""
    W = Well(p); K, H = W.src["sky"], W.src["horizon"]; a = np.linspace(0, 2 * np.pi, 361)
    rows = [("horizon", t, f) for t, f in zip(H.theta[1:-1:20], H.Phi[1:-1:20])] + [("sky", t, f) for t, f in zip(K.theta[:-1:20], K.Phi[:-1:20])]
    G = np.stack([W.page(W.surface(s, np.full(361, t), np.full(361, f), a)) for s, t, f in rows])
    du, dv = np.diff(G, axis=0)[:, :-1], np.diff(G, axis=1)[:-1]; J = du[..., 0] * dv[..., 1] - du[..., 1] * dv[..., 0]
    m = G[:-1, :-1]; on = (m[..., 0] > W.box[0]) & (m[..., 0] < W.box[2]) & (m[..., 1] > W.box[1]) & (m[..., 1] < W.box[3])
    assert (J[on] > 0).all(), f"folds at {int((J[on] <= 0).sum())} of {int(on.sum())} cells"
    print(f"no folds on the sheet ({int(on.sum())} cells). borders between views, exact radius -> plan radius (photon ring = 1):")
    for s in ("sky", "horizon"):
        t = [float(W.src[s].view(n * np.pi)) for n in (1, 2, 3, 4)]
        print("  ", s, [(round(float(np.tan(v / 2) / W.k), 4), round(float(W.plan(s, v)), 3)) for v in t])


if __name__ == "__main__":
    check()
