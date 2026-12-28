"""The striped sky. Lensed sky, r12 opus-a. Same sheet as r11 opus-a, with the colour moved from "which image" to "which sky".

The sky is ruled with 324 circles about one axis and dyed in 18 bands of 10 degrees, blue, red, black, blue, red, black, ...
from the pole at lower left to the opposite pole. A band keeps its pen in every image, so the pen says where on the sky a
line comes from, and the same stripes come back, reversed and squeezed, inside the Einstein ring. The horizon, seen inside the
shadow, is ruled and dyed by the same rule about the same axis.
first sky: every circle. second sky: every 18th, one per band. third sky: one circle, on the shadow edge itself.
horizon: every 9th, two per band; its second image: every 99th.
Every stroke is the exact image of one whole circle (data/physics.Sky, horizon.Horizon), seen from 11 M at true scale
(stereographic, no stretch): closed, or ending on the frame."""
import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import maximum_filter1d
sys.path[:0] = [str(Path(__file__).resolve().parents[3] / "data"), str(Path(__file__).resolve().parent)]
from physics import *
from horizon import Horizon
from lens import BLACK, RED, BLUE

P = dict(ro=11.0, tilt=44.0954, page=206.8, ring=84.3645,   # observer (M); axis: angle from the point behind the hole, page
         cx=148.5, cy=105.0,                                   # direction; Einstein ring radius (mm, not drawn); exact page centre
         step=10 / 18, phase=.55,                              # the ruling: circle k is step * (k + phase) degrees from the pole
         band=18, cycle="brk",                                 # circles per band (10 degrees), pens in order from the pole
         ball=(2, 9), again=(29, 99), second=(5, 18), third=(160,))   # (first k, every n-th): horizon, horizon again, second sky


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


def vertices(q, tol=.003, longest=.5, shortest=.06):
    """The same curve (page mm) as a polyline that leaves it by about tol: 0.5 mm chords on the flat, much shorter round a tip.
    A closed curve starts at its sharpest point, where the join does not show."""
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
    """The renderer keeps every second point of a 0.25 mm walk along what it is given, so sharp tips come out chamfered. This makes
    its walk land on the chosen vertices: between two of them the path detours to a point 0.25 mm from both, and that is the
    point it drops. What gets drawn is v, vertex for vertex."""
    p, q = v[:-1], v[1:]; d = q - p; c = np.hypot(*d.T); h = np.sqrt(np.maximum(.0625 - c * c / 4, 0)); m = (p + q) / 2
    n = np.column_stack([-d[:, 1], d[:, 0]]) / np.maximum(c, 1e-12)[:, None] * h[:, None]
    room = lambda z: np.minimum(z - np.array(box[:2]), np.array(box[2:]) - z).min(1)
    out = np.empty((2 * len(v) - 1, 2)); out[::2] = v
    out[1::2] = np.where((room(m + n) >= room(m - n))[:, None], m + n, m - n); return out


def chain(q):
    """Same strokes, ordered and turned so the pen lifts are short (r08 opus-b)."""
    q = list(q); out = [q.pop(0)] if q else []
    while q:
        e = out[-1][-1]; d = [min(np.hypot(*(c[0] - e)), np.hypot(*(c[-1] - e))) for c in q]; c = q.pop(int(np.argmin(d)))
        out.append(c if np.hypot(*(c[0] - e)) <= np.hypot(*(c[-1] - e)) else c[::-1])
    return out


def members(p, which):
    """k of the members of the one ruling (circle k lies step * (k + phase) degrees from the pole): (first k, every n-th), or listed."""
    n = int(np.ceil(180 / p["step"] - p["phase"])); return np.arange(which[0], n, which[1]) if len(which) == 2 else np.array(which)


def circles(p, which): return p["step"] * (members(p, which) + p["phase"])


def pen(p, k):
    """The pen of circle k, in whichever image it is seen."""
    return p["cycle"][k // p["band"] % len(p["cycle"])]


def piece(p=P):
    sky, hor = Sky(p["ro"]), Horizon(p["ro"]); ax = axis(p["tilt"], p["page"]); s = p["ring"] / (2 * np.tan(sky.ring / 2))
    box = ((15 - p["cx"]) / s, (p["cy"] - 195) / s, (282 - p["cx"]) / s, (p["cy"] - 15) / s); mm = tuple(s * b for b in box)
    out = {"k": [], "r": [], "b": []}
    for world, order, which, n in ((sky, 0, (0, 1), 20001), (sky, 1, p["second"], 40001), (sky, 2, p["third"], 40001),
                                   (hor, 0, p["ball"], 40001), (hor, 1, p["again"], 40001)):
        new = {c: [] for c in out}
        for k in members(p, which):
            new[pen(p, k)] += [vertices(q * s) for q in cut_at_frame(stereo(*world.image(circle(ax, p["step"] * (k + p["phase"]), n), order)), box)]
        for c in out: out[c] += [through(v, mm) / s for v in chain(new[c])]
    return {"layers": [(name, colour, out[c]) for name, colour, c in
                       (("sky bands 3, 6, 9 ...", BLACK, "k"), ("sky bands 2, 5, 8 ...", RED, "r"), ("sky bands 1, 4, 7 ...", BLUE, "b"))], "bounds": box}
