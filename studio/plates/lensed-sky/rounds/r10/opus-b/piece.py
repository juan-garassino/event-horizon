"""The well has a floor. Lensed sky, r10 opus-b, finishing r09/opus-b ("The shaft").

One sphere of directions is ruled with parallels about one tilted pole. The same ruling is imagined on the far sky and on the
hole's own horizon. Every line of sight from the observer ends on one or the other, after sweeping an angle Phi round the hole:
b > 3 sqrt 3 comes from the sky (physics.Sky), b < 3 sqrt 3 has landed on the horizon (horizon.Horizon). Both Phi grow without limit
at the shadow edge, so sky and horizon are each seen whole again and again, crowding onto that edge from its two sides.

ONE RADIAL MAP for the whole sheet. rho = exact stereographic radius / shadow radius. |rho - 1| = x^p / (x^(p-1) + c), page plan
radius 1 + (+-x)/x0: true proportion far away, a p-th root at the shadow edge, the same law outside and inside, 0 at the centre.
DEPTH, as in r09: a point sinks with the angle delta by which its light was turned, h (1 - exp(-delta/tau)). Light turned without
limit, and light that never returns, share the lowest level: a floor, whose rim is the photon ring.
PEN = how far round the hole the light went: black under half a turn, red half to one turn, blue one turn or more.
Everything closes, or ends on the page frame. Nothing is hidden: python piece.py checks that the page map never folds."""
import sys
from pathlib import Path
import numpy as np
sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[3] / "data")]
from physics import *
from horizon import Horizon
sys.path.append(str(Path(__file__).resolve().parents[5] / "kit"))
from lens import BLACK, RED, BLUE

STEP = 15 / 16                                         # the base ruling, degrees; every other step below is a multiple of it
P = dict(ro=10.57, tilt=49.21875, page=220.5,           # observer (M); pole of the ruling: angle from the point behind the hole, plan direction
         p=3.97, c=3.33, h=2.12, tau=1.553,               # radial map; depth law (shadow radii, radians)
         eye=(0.0, -2.8, 2.678), pitch=53.16, wid=186.8, mid=105.15,   # eye (shadow radii), pitch; Einstein ring: width and mid-height on the page, mm
         full=[("sky", 0, BLACK, STEP), ("sky", 1, RED, 8 * STEP), ("sky", 2, BLUE, 16 * STEP),
               ("horizon", 0, BLACK, 6 * STEP), ("horizon", 1, RED, 16 * STEP)],
         last=4)                                        # sky images 4..last+1 and horizon images 3..last+1: one line each, the equator
N = 20001


class Well:
    def __init__(self, p):
        self.p = p; self.src = dict(sky=Sky(p["ro"]), horizon=Horizon(p["ro"])); self.k = np.tan(self.src["sky"].shadow / 2)
        self.x = np.r_[0, np.geomspace(1e-7, 80, 9000)]; self.g = self.x ** p["p"] / (self.x ** (p["p"] - 1) + p["c"])
        self.x0 = np.interp(1, self.g, self.x); self.E = np.array(p["eye"], float); a = np.radians(p["pitch"])
        self.fwd, self.up = np.array([0, np.cos(a), -np.sin(a)]), np.array([0, np.sin(a), np.cos(a)]); self.f = 1.0
        t = np.linspace(0, 2 * np.pi, 721); ring = self.src["sky"].ring
        q = self.page(self.surface("sky", np.full(721, ring), np.full(721, np.pi), t))
        self.f = p["wid"] / np.ptp(q[:, 0]); y = q[:, 1] * self.f
        self.cx, self.cy = 148.5, p["mid"] + (y.max() + y.min()) / 2          # page mm of the eye's axis, y down
        self.box = (15 - self.cx, self.cy - 195, 282 - self.cx, self.cy - 15)

    def surface(self, side, th, Phi, psi):
        """Direction (th, psi) on the observer's sky, light swept Phi -> point of the well."""
        rho = np.tan(th / 2) / self.k; x = np.interp(np.abs(rho - 1), self.g, self.x); r = 1 + (x if side == "sky" else -x) / self.x0
        z = -self.p["h"] * (1 - np.exp(-(Phi - (np.pi - th)) / self.p["tau"])) if side == "sky" else np.full(len(r), -self.p["h"])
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
    if ok.all(): return [seam(np.vstack([c, c[:1]]))]
    if not ok.any(): return []
    k = int(np.argmin(ok)); c, ok = np.roll(c, -k, 0), np.roll(ok, -k); c, ok = np.vstack([c, c[:1]]), np.r_[ok, False]
    def edge(p, o):
        d = o - p; s = np.where(d == 0, 1, d)
        return p + d * min(1, np.where(d > 0, (hi - p) / s, np.where(d < 0, (lo - p) / s, np.inf)).min())
    i = np.flatnonzero(np.diff(ok.astype(int)))
    return [np.vstack([edge(c[a + 1], c[a]), c[a + 1:b + 1], edge(c[b], c[b + 1])]) for a, b in zip(i[::2], i[1::2])]


def seam(q):
    """Same closed curve, started where finish()'s 0.5 mm vertices fall best on its sharp tips (r07/opus-a)."""
    c = q[:-1]; L = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; best = (np.inf, q)
    for k in np.searchsorted(L, np.arange(0, .5, .05)):
        r = np.roll(c, -k, 0); r = np.vstack([r, r[:1]]); d = np.r_[0, np.cumsum(np.hypot(*np.diff(r, axis=0).T))]
        t = np.r_[np.arange(0, d[-1], .5), d[-1]]
        e = np.hypot(*[np.interp(d, t, np.interp(t, d, r[:, i])) - r[:, i] for i in (0, 1)]).max()
        if e < best[0]: best = (e, r)
    return best[1]


def chain(q):
    """Same strokes, ordered and turned so the pen lifts are short."""
    q = list(q); out = [q.pop(0)]
    while q:
        e = out[-1][-1]; d = [min(np.hypot(*(c[0] - e)), np.hypot(*(c[-1] - e))) for c in q]; c = q.pop(int(np.argmin(d)))
        out.append(c if np.hypot(*(c[0] - e)) <= np.hypot(*(c[-1] - e)) else c[::-1])
    return out


def piece(p=P):
    W = Well(p); layers = []
    for side, order, pen, step in p["full"]:
        layers.append((f"{side} image {order + 1}", pen, chain([s for d in np.arange(step, 180 - 1e-6, step) for s in cut_at_frame(W.curve(side, order, d), W.box)])))
    eq = [W.curve("sky", k, 90) for k in range(3, p["last"] + 1)] + [W.photon_ring()] + [W.curve("horizon", k, 90) for k in range(p["last"], 1, -1)]
    layers.append(("further images and photon ring", BLUE, chain([s for c in eq for s in cut_at_frame(c, W.box)])))
    return {"layers": layers, "bounds": W.box}


def check(p=P):
    """The page map is one-to-one (area element of one sign everywhere on the sheet), so no part of the well hides another."""
    W = Well(p); S, H = W.src["sky"], W.src["horizon"]; a = np.linspace(0, 2 * np.pi, 361)
    rows = [("horizon", t, f) for t, f in zip(H.theta[1:-1:20], H.Phi[1:-1:20])] + [("sky", t, f) for t, f in zip(S.theta[:-1:20], S.Phi[:-1:20])]
    G = np.stack([W.page(W.surface(s, np.full(361, t), np.full(361, f), a)) for s, t, f in rows])
    du, dv = np.diff(G, axis=0)[:, :-1], np.diff(G, axis=1)[:-1]; J = du[..., 0] * dv[..., 1] - du[..., 1] * dv[..., 0]
    m = G[:-1, :-1]; on = (m[..., 0] > W.box[0]) & (m[..., 0] < W.box[2]) & (m[..., 1] > W.box[1]) & (m[..., 1] < W.box[3])
    assert (J[on] > 0).all(), f"folds at {int((J[on] <= 0).sum())} of {int(on.sum())} cells"
    f = lambda s, n: 1 + (1 if s == "sky" else -1) * np.interp(abs(np.tan(W.src[s].view(n * np.pi) / 2) / W.k - 1), W.g, W.x) / W.x0
    print(f"no folds on the sheet ({int(on.sum())} cells). plan radii of the borders between images (photon ring = 1):")
    for s in ("sky", "horizon"): print("  ", s, [round(float(f(s, n)), 3) for n in (1, 2, 3, 4, 5)])


if __name__ == "__main__":
    check()
