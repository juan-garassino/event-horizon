"""Hole-rise. Lensed sky, r08 opus-b.

You hang at 3.8 M and tip your gaze from the hole's centre up over its rim, so the hole stands on the lower edge of the
sheet like a rising body and the skies arch over it. Page projection: stereographic, as before, only aimed elsewhere, so
sky circles, the shadow and the Einstein ring are still true circles, and the rim you look at is the best magnified part.
black field: the sky, first image. red: the whole sky again, mirrored. blue: the whole sky a third time, at its true size.
black dome: the shadow, ruled by circles of equal impact parameter b: every ray there falls through the horizon.
Every stroke is a whole circle of the sky or of b: closed, or ending on the page frame."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

P = dict(ro=3.8, a=0.25, turn=270, tilt=140.4, page=159.5, R=92, cx=148.5, cy=196, n_b=150, dome=BLACK,
         steps=[(0, BLACK, 0.6, 0.3), (1, RED, 9.6, 3.3), (2, BLUE, 60.0, 30.3)])
# ro: observer (M). a: how far the gaze is tipped (0 = straight at the hole; the point behind the viewer's head is 1/a shadow
# radii from the centre), turn: page direction of the squeezed side. tilt, page: pole of the ruling. R, cx, cy: shadow (mm).
# n_b: steps of b from 0 to 3 sqrt 3. steps: sky number, pen, ruling step, first line (deg); red and blue are lines of the black ruling.


def page_map(sky, p):
    """(theta, psi) on the observer's sky -> page mm. A Moebius map of the hole-centred stereographic plane is exactly a
    turn of the gaze followed by a change of scale; this one keeps the shadow edge at radius R."""
    k = np.tan(sky.shadow / 2); rot = np.exp(1j * np.radians(p["turn"] - 180))
    def f(th, psi):
        w = np.tan(th / 2) / k * np.exp(1j * psi)
        z = p["R"] * rot * (w - p["a"]) / (1 - p["a"] * w)
        return np.column_stack([z.real, z.imag])
    return f


def cut_at_frame(c, box, eps=1e-3):
    """Pieces of a closed curve inside the page, each ending exactly on the frame; a curve wholly inside stays closed."""
    lo, hi = np.array(box[:2]) + eps, np.array(box[2:]) - eps
    c = c[:-1]; ok = ((c >= lo) & (c <= hi)).all(1)
    if ok.all(): return [seam(np.vstack([c, c[:1]]))]
    if not ok.any(): return []
    k = int(np.argmin(ok)); c, ok = np.roll(c, -k, 0), np.roll(ok, -k); c, ok = np.vstack([c, c[:1]]), np.r_[ok, False]
    def edge(p, o):
        d = o - p; safe = np.where(d == 0, 1, d)
        return p + d * min(1, np.where(d > 0, (hi - p) / safe, np.where(d < 0, (lo - p) / safe, np.inf)).min())
    i = np.flatnonzero(np.diff(ok.astype(int)))
    return [np.vstack([edge(c[a + 1], c[a]), c[a + 1:b + 1], edge(c[b], c[b + 1])]) for a, b in zip(i[::2], i[1::2])]


def seam(q):
    """Same closed curve, started where finish()'s 0.5 mm vertices fall best on sharp tips (from r07/opus-a)."""
    c = q[:-1]; L = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; best = (np.inf, q)
    if FAST: return q
    for k in np.searchsorted(L, np.arange(0, .5, 0.05)):
        r = np.roll(c, -k, 0); r = np.vstack([r, r[:1]]); d = np.r_[0, np.cumsum(np.hypot(*np.diff(r, axis=0).T))]
        t = np.r_[np.arange(0, d[-1], 0.5), d[-1]]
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


FAST = False


def piece(p=P):
    sky = Sky(p["ro"]); f = page_map(sky, p); pole = axis(p["tilt"], p["page"])
    box = (15 - p["cx"], p["cy"] - 195, 282 - p["cx"], p["cy"] - 15); layers = []
    n = 4001 if FAST else 20001
    for k, pen, step, first in p["steps"]:
        q = [s for d in np.arange(first, 180, step) for s in cut_at_frame(f(*sky.image(circle(pole, d, n), k)), box)]
        layers.append((f"sky {k + 1}", pen, chain(q)))
    t = np.linspace(0, 2 * np.pi, n)
    dome = [f(np.full(n, theta_of_b(BC * i / p["n_b"], p["ro"])), t) for i in range(1, p["n_b"])]
    layers.append(("captured rays", p["dome"], chain([s for c in dome for s in cut_at_frame(c, box)])))
    return {"layers": layers, "bounds": box}
