"""The well of skies. Lensed sky, r07 opus-b.

The observer's view of a uniformly ruled sky, laid on a relief whose DEPTH is the angle by which light was turned
(delta = Phi - (pi - theta), exact). Far from the hole light is not turned: a flat, undisturbed plain. Toward the shadow
delta grows without limit, so the shadow edge, where all higher images pile up in a flat picture, opens into a shaft
and each further complete sky lies on its wall, one below the other. Seen in perspective from above the mouth.
Every stroke is the exact image (physics.Sky) of a full sky circle; closed, or ending on the page frame."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

RO, TILT, PAGE = 5.5, 50, 202            # observer radius (M); pole of the ruling: angle from the point behind the hole, page direction
RING_MM, CX, CY = 72, 149.5, 106.5          # Einstein ring on the sheet (before the eye's shift) and hole axis on the page
DROP = 0.26                              # relief depth per radian of turning, in units of the eye's height
EYE = np.array([-10.0, 16.0])            # eye's sideways offset from the shaft axis, mm; inside the shaft, so no wall hides another
STEPS = [(0, BLACK, 1.0, 0.5), (1, RED, 5.0, 2.5), (2, BLUE, 10.0, 5.0), (3, BLACK, 30.0, 15.0)]   # sky number, pen, ruling step, first line (deg)


def cut_at_frame(c, box, eps=1e-3):
    """Pieces of a closed curve inside the page, each ending exactly on the frame; a curve wholly inside stays closed."""
    lo, hi = np.array(box[:2]) + eps, np.array(box[2:]) - eps
    c = c[:-1]; ok = ((c >= lo) & (c <= hi)).all(1)
    if ok.all(): return [np.vstack([c, c[:1]])]
    k = int(np.argmin(ok)); c, ok = np.roll(c, -k, 0), np.roll(ok, -k); c, ok = np.vstack([c, c[:1]]), np.r_[ok, False]
    def edge(p, o):                               # where the step from p (inside) to o (outside) meets the frame
        d = o - p; safe = np.where(d == 0, 1, d)
        return p + d * min(1, np.where(d > 0, (hi - p) / safe, np.where(d < 0, (lo - p) / safe, np.inf)).min())
    i = np.flatnonzero(np.diff(ok.astype(int)))
    return [np.vstack([edge(c[a + 1], c[a]), c[a + 1:b + 1], edge(c[b], c[b + 1])]) for a, b in zip(i[::2], i[1::2])]


def piece():
    sky = Sky(RO); ax = axis(TILT, PAGE); ring = 2 * np.tan(sky.ring / 2)
    s = RING_MM * (1 + DROP * sky.ring) / ring
    def image(d, k):
        v = circle(ax, d); th, psi = sky.image(v, k); B = np.arctan2(np.hypot(v[:, 0], v[:, 1]), v[:, 2])
        Phi = (2 * (k // 2) + 1) * np.pi + (B if k % 2 else -B)
        m = 1 / (1 + DROP * (Phi - (np.pi - th)))
        return EYE + (s * stereo(th, psi) - EYE) * m[:, None]
    box = (15 - CX, CY - 195, 282 - CX, CY - 15); layers = []
    for k, pen, step, first in STEPS:
        q = [p for d in np.arange(first, 180, step) for p in cut_at_frame(image(d, k), box)]
        layers.append((f"sky {k + 1}", pen, [c if i % 2 else c[::-1] for i, c in enumerate(q)]))
    return {"layers": layers, "bounds": box}
