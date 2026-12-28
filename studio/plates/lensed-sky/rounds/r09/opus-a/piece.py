"""The torn patch. Lensed sky, r09 opus-a. Built on r07 opus-b (current, pole, coloured interior), at true scale.

One sky ruled with one family of circles, seen past a black hole at the exact centre of the sheet.
black: the sky, first image, frame to frame. Inside the Einstein ring: the whole sky again, mirrored, in two pens.
blue: the patch of sky within CAP degrees of the ruling's pole. It holds the point straight behind the hole, so gravity tears
it open: a nest of loops on the far side plus loops that run all the way round. red: the rest of that second sky.
On the shadow's edge, the third sky at its true width: one red circle and, innermost, the edge of the blue patch.
The same edge is the one blue line in the black current. Paper disc: the shadow, no sky light, nothing drawn.
Every stroke is the exact image (physics.Sky) of a whole sky circle: closed, or ending on the page frame."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

P = dict(ro=11.5, tilt=37.97, page=199.5,          # observer (M); pole of the ruling: angle from the point behind the hole, page direction
         ring=83.4, cx=148.5, cy=105.0,           # Einstein ring radius on the sheet (not drawn), exact page centre
         step=0.5625, blue=2.8125, cap=45.0, red=13.5,   # degrees: first sky; second sky: every 5th circle in the cap, every 24th beyond
         third_red=(126.0,), n=20001)                   # circles beyond the cap drawn a third time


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


def seam(q, mm):
    """Same closed curve, started where finish()'s 0.5 mm vertices fall best on sharp tips (r07 opus-a)."""
    c = q[:-1]; L = np.hypot(*np.diff(q, axis=0).T); best = (np.inf, q)
    for k in np.searchsorted(np.r_[0, np.cumsum(L)] * mm, np.arange(0, 6, 0.05)):
        r = np.roll(c, -k, 0); r = np.vstack([r, r[:1]]); d = np.r_[0, np.cumsum(np.hypot(*np.diff(r, axis=0).T))] * mm
        t = np.r_[np.arange(0, d[-1], 0.5), d[-1]]
        e = np.hypot(*[np.interp(d, t, np.interp(t, d, r[:, i])) - r[:, i] for i in (0, 1)]).max()
        if e < best[0]: best = (e, r)
    return best[1]


def chain(q):
    """Same strokes, ordered and turned so the pen lifts are short (r08 opus-b)."""
    q = list(q); out = [q.pop(0)] if q else []
    while q:
        e = out[-1][-1]; d = [min(np.hypot(*(c[0] - e)), np.hypot(*(c[-1] - e))) for c in q]; c = q.pop(int(np.argmin(d)))
        out.append(c if np.hypot(*(c[0] - e)) <= np.hypot(*(c[-1] - e)) else c[::-1])
    return out


def piece(p=P, fast=False):
    sky = Sky(p["ro"]); ax = axis(p["tilt"], p["page"]); s = p["ring"] / (2 * np.tan(sky.ring / 2))    # mm per page unit
    box = ((15 - p["cx"]) / s, (p["cy"] - 195) / s, (282 - p["cx"]) / s, (p["cy"] - 15) / s)
    def draw(k, degrees):
        q = [c for d in degrees for c in cut_at_frame(stereo(*sky.image(circle(ax, d, p["n"]), k)), box)]
        return chain(q if fast or k == 0 else [seam(c, s) for c in q])
    blue = np.arange(p["blue"], p["cap"] + 1e-6, p["blue"]); red = np.arange(p["cap"] + p["red"], 180 - 1e-6, p["red"])
    black = [d for d in p["step"] * np.arange(1, round(180 / p["step"])) if not np.isclose(d, p["cap"])]
    return {"layers": [("first sky", BLACK, draw(0, black)),
                       ("second sky, beyond the cap; third sky", RED, draw(1, red) + draw(2, p["third_red"])),
                       ("the cap: its edge in the first sky, all of it in the second, its edge in the third", BLUE,
                        draw(0, [p["cap"]]) + draw(1, blue) + draw(2, [p["cap"]]))], "bounds": box}
