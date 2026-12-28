"""Eclipse. Lensed sky, r08 opus-a: r07 opus-b's current and nests, put back on the exact flat map (true scale).

black lines: the sky, first image, one circle every STEP degrees, frame to frame. red: the whole sky again, mirrored,
every STEP2 degrees, from the Einstein ring to the shadow. blue: the belt of circles within BELT degrees of the sky's
equator, wherever it is seen: a ribbon across the sheet, a band of loops among the red, and the third image, a loop that hugs
the shadow at its true distance. black disc: the shadow, no light, ruled straight from edge to edge.
Sky lines are whole circles: closed, or ending on the page frame."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

RO, TILT, PAGE = 9.0, 52.08333, 214.5          # observer (M); pole of the ruling: angle from the point behind the hole, page direction
SHADOW_MM, CX, CY = 50, 148.5, 105       # shadow radius on the sheet, exact page centre
STEP, STEP2 = 5 / 6, 10.0                 # degrees between circles, first and second sky
BELT = 20                                 # half width of the blue belt round the sky's equator, degrees
GAP, HANG = 0.62, 214.0                  # ruling of the shadow: spacing mm, page direction (that of the pole)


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


def hatch_disc(sky, box, mm, gap, page_deg):
    """Even straight ruling of the shadow, every line from edge to edge."""
    r = 2 * np.tan(sky.shadow / 2); g = gap / mm; a = np.radians(page_deg); u = np.array([np.cos(a), np.sin(a)]); v = np.array([-u[1], u[0]])
    y = np.arange(g / 2, r, g); y = np.r_[-y[::-1], y]
    return [np.array([y0 * v - np.sqrt(r * r - y0 * y0) * u, y0 * v + np.sqrt(r * r - y0 * y0) * u])[::1 if i % 2 else -1] for i, y0 in enumerate(y)]


def first_sky(sky, ax, box):
    """[(degrees from the pole, piece)] of the first image, frame to frame."""
    return [(d, p) for d in STEP * np.arange(1, round(180 / STEP)) for p in cut_at_frame(stereo(*sky.image(circle(ax, d), 0)), box)]


def piece():
    sky = Sky(RO); ax = axis(TILT, PAGE); box = frame(sky, SHADOW_MM, CX, CY); mm = 267 / (box[2] - box[0])
    img = lambda d, k: stereo(*sky.image(circle(ax, d), k)); belt = lambda d: abs(d - 90) <= BELT + 1e-6
    first = [(d, q if i % 2 else q[::-1]) for i, (d, q) in enumerate(first_sky(sky, ax, box))]
    second = [(d, seam(img(d, 1), mm)) for d in np.arange(STEP2, 180, STEP2)]
    return {"layers": [("shadow", BLACK, hatch_disc(sky, box, mm, GAP, HANG)),
                       ("first sky", BLACK, [q for d, q in first if not belt(d)]),
                       ("second sky", RED, [q for d, q in second if not belt(d)]),
                       ("equator belt, first, second and third sky", BLUE,
                        [q for d, q in first + second if belt(d)] + [img(90, 2)])], "bounds": box}
