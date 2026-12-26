"""Pen helpers, unchanged from r11/opus-b: exact cuts at the frame, tight vertices round tips, short travel."""
import numpy as np
from scipy.ndimage import maximum_filter1d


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
