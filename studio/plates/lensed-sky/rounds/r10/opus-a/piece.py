"""The torn patch, with its inside. Lensed sky, r10 opus-a. Finishes r09 opus-a.

Every line of sight ends somewhere: on the far sky, or, inside the shadow, on the horizon. All directions round the hole are
ruled once, with circles about one axis. The sheet shows where each circle is seen, at true scale (stereographic, from 11.5 M).
black: seen by light that turned less than half way round the hole. Outside: the far sky. Inside: the horizon itself, a ball.
blue and red: the same circles again, seen by light that went more than half way round: the second sky (9 degrees apart), the
third sky (one hairline) and the second image of the horizon (45 degrees apart). blue: the half of the circles round the pole
that is the black eye at lower left. red: the other half.
Every stroke is the exact image of one whole circle (data/physics.Sky, horizon.Horizon): closed, or ending on the frame."""
import sys
from pathlib import Path
import numpy as np
sys.path[:0] = [str(Path(__file__).resolve().parents[3] / "data"), str(Path(__file__).resolve().parent)]
from physics import *
from horizon import Horizon
from lens import BLACK, RED, BLUE

P = dict(ro=11.5, tilt=37.96875, page=200.75,     # observer (M); axis of the ruling: angle from the point behind the hole, page direction
         ring=85.0, cx=148.5, cy=105.0,          # Einstein ring radius on the sheet (not drawn), exact page centre
         sky=0.5625, ball=5.0625, ball0=5.0625,  # degrees between circles, less than half a turn: far sky; horizon (every 9th)
         turn=9.0, toff=.5, hturn=45.0, hoff=.35,  # more than half a turn: second sky (every 16th); horizon again (every 80th)
         third=(45.0,), n=20001)                 # the third sky is under 1 mm wide: the middle circle of the blue half only


def cut_at_frame(c, box, eps=1e-6):
    """Pieces of a closed curve inside the page, each ending exactly on the frame (r07 opus-b)."""
    lo, hi = np.array(box[:2]) + eps, np.array(box[2:]) - eps
    c = c[:-1]; ok = ((c >= lo) & (c <= hi)).all(1)
    if ok.all(): return [np.vstack([c, c[:1]])]
    if not ok.any(): return []
    k = int(np.argmin(ok)); c, ok = np.roll(c, -k, 0), np.roll(ok, -k); c, ok = np.vstack([c, c[:1]]), np.r_[ok, False]
    def edge(p, o):
        d = o - p; safe = np.where(d == 0, 1, d)
        return p + d * min(1, np.where(d > 0, (hi - p) / safe, np.where(d < 0, (lo - p) / safe, np.inf)).min())
    i = np.flatnonzero(np.diff(ok.astype(int)))
    return [np.vstack([edge(c[a + 1], c[a]), c[a + 1:b + 1], edge(c[b], c[b + 1])]) for a, b in zip(i[::2], i[1::2])]


def seam(q, mm, even, tries=((0, .13, .25, .37, .5, .63, .75, .87), np.arange(0, .5, .02))):
    """Same closed curve, started where the renderer's 0.5 mm vertices cut its tips least (even > 0: and turn them most evenly)."""
    c = q[:-1]; a = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))] * mm; L = a[-1]; best = (np.inf, q)
    for start in (f * L + o for f in tries[0] for o in tries[1]):
        t = np.arange(0, L, .25)[::2]; t = np.r_[t, L]; x, y = (np.interp((t + start) % L, a, q[:, i]) for i in (0, 1))
        u = (a - start) % L; e = np.hypot(np.interp(u, t, x) - q[:, 0], np.interp(u, t, y) - q[:, 1]).max()
        h = np.unwrap(np.arctan2(np.diff(y), np.diff(x))); e += even * (np.diff(h) ** 2).sum()
        if e < best[0]: best = (e, start)
    k = int(np.searchsorted(a, best[1] % L)) % len(c); r = np.roll(c, -k, 0); return np.vstack([r, r[:1]])


def chain(q):
    """Same strokes, ordered and turned so the pen lifts are short (r08 opus-b)."""
    q = list(q); out = [q.pop(0)] if q else []
    while q:
        e = out[-1][-1]; d = [min(np.hypot(*(c[0] - e)), np.hypot(*(c[-1] - e))) for c in q]; c = q.pop(int(np.argmin(d)))
        out.append(c if np.hypot(*(c[0] - e)) <= np.hypot(*(c[-1] - e)) else c[::-1])
    return out


def piece(p=P, fast=False):
    sky, hor = Sky(p["ro"]), Horizon(p["ro"]); ax = axis(p["tilt"], p["page"]); s = p["ring"] / (2 * np.tan(sky.ring / 2))
    box = ((15 - p["cx"]) / s, (p["cy"] - 195) / s, (282 - p["cx"]) / s, (p["cy"] - 15) / s)
    def draw(world, k, degrees):
        q = [c for d in degrees for c in cut_at_frame(stereo(*world.image(circle(ax, d, p["n"]), k)), box)]
        return chain(q if fast or world is sky and k == 0 else [seam(c, s, .08 * (world is hor and k == 0)) for c in q])
    every = lambda step, o=.5: np.arange(o * step, 180 - 1e-6, step)
    second, again, third = every(p["turn"], p["toff"]), every(p["hturn"], p["hoff"]), np.array(p["third"], float)
    far, ball = p["sky"] * np.arange(1, round(180 / p["sky"])), np.arange(p["ball0"], 180 - 1e-6, p["ball"])
    turned = lambda half: draw(sky, 1, half(second)) + draw(sky, 2, half(third)) + draw(hor, 1, half(again))
    return {"layers": [("less than half a turn: far sky and horizon", BLACK, draw(sky, 0, far) + draw(hor, 0, ball)),
                       ("more than half a turn, far half of the circles", RED, turned(lambda d: d[d > 90])),
                       ("more than half a turn, pole half of the circles", BLUE, turned(lambda d: d[d < 90]))], "bounds": box}
