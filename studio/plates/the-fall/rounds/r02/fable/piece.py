"""The Fall, round 2, line fable: "The Drop, as a fan".

The faller's whole circle of sight drawn as a polar chart whose pole lies off the sheet, above the top frame.
  direction on the sheet, measured from the fall line at the pole = K * psi   (K = 1/2: the full circle of
      sight, 360 deg, is folded into the half-turn below the pole; straight back is the horizontal through it)
  distance from the pole = depth of the fall, uniform in log r:  rho = E_FOLD * ln(R0 / r) mm
      (equal distances are equal ratios of r, and of proper time left, since tau ~ r^1.5)
One whole line per star, stars at equal steps of true sky angle sigma on both sides of the fall line.
Black = first image (order 0). Red = second image (order 1), drawn on the side opposite to the star.
Every line is cut by the page frame only.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "data"))
from physics import Fall                          # noqa: E402
from lens import BLACK, RED                       # noqa: E402

W, H = 267.0, 180.0
K = 0.5                      # sheet angle per degree of view angle
XO, D = 104.0, 46.0          # pole: XO mm from the left frame, D mm above the top frame
TILT = 0.0                   # fall line, degrees clockwise from straight down
R0, E_FOLD = 30.0, 70.0      # r at the pole; mm of sheet per e-fold of r
STEP, PHASE = 5.0, 0.0       # one uniform law: stars at sigma = PHASE + j * STEP on both sides
RED_SIGMAS = (180.0, 20.0)
N = 360
MIN_LEN = 25.0               # a star whose visible run would be shorter than this is a stub: reported, not drawn
CACHE = HERE / "tracks.npz"


def rho_grid():
    far = max(np.hypot(cx - XO, H + D - cy) for cx in (0.0, W) for cy in (0.0, H))
    return np.linspace(D * 0.98, far * 1.01, N)


def _tracks(keys):
    rho = rho_grid()
    tag = f"{R0}_{E_FOLD}_{rho[0]:.3f}_{rho[-1]:.3f}_{N}"
    name = lambda s, o: f"{tag}|{s:.3f}|{o}"
    have = {}
    if CACHE.exists():
        z = np.load(CACHE)
        have = {k: z[k] for k in z.files if k.startswith(tag)}
    if any(name(s, o) not in have for s, o in keys):
        F = Fall(R0 * np.exp(-rho / E_FOLD))
        for s, o in keys:
            if name(s, o) not in have:
                have[name(s, o)] = np.degrees(F.track(np.radians(s), o))
        np.savez(CACHE, **have)
    return rho, {(s, o): have[name(s, o)] for s, o in keys}


def _clip(q):
    """Parts of polyline q inside the frame, ends put exactly on the frame."""
    out, cur = [], []
    inside = lambda p: -1e-9 <= p[0] <= W + 1e-9 and -1e-9 <= p[1] <= H + 1e-9

    def cross(a, b):                               # a inside, b outside: point where a->b leaves the frame
        t = 1.0
        for i, (lo, hi) in enumerate(((0.0, W), (0.0, H))):
            d = b[i] - a[i]
            if d > 0 and b[i] > hi: t = min(t, (hi - a[i]) / d)
            if d < 0 and b[i] < lo: t = min(t, (lo - a[i]) / d)
        return a + t * (b - a)

    for a, b in zip(q[:-1], q[1:]):
        ia, ib = inside(a), inside(b)
        if ia and ib:
            if not cur: cur = [a]
            cur.append(b)
        elif ia and not ib:
            if not cur: cur = [a]
            cur.append(cross(a, b)); out.append(np.array(cur)); cur = []
        elif ib and not ia:
            cur = [cross(b, a), b]
    if len(cur) > 1: out.append(np.array(cur))
    return out


def _length(q):
    return float(np.hypot(*np.diff(q, axis=0).T).sum())


def build(report=False):
    sig = [float(s) for s in np.arange(PHASE, 180.0 + 1e-9, STEP)]
    keys = [(s, 0) for s in sig] + [(float(s), 1) for s in RED_SIGMAS]
    rho, T = _tracks(keys)

    def line(psi, side):
        a = np.radians(TILT + side * K * psi)
        return np.column_stack([XO - rho * np.sin(a), H + D - rho * np.cos(a)])

    black, red, dropped = [], [], []
    for (s, o), dest in [((s, 0), black) for s in sig] + [((float(s), 1), red) for s in RED_SIGMAS]:
        for side in (+1, -1):
            if o == 0 and s >= 180.0 - 1e-9 and side < 0:
                continue                             # straight back is one direction, not two
            for part in _clip(line(T[(s, o)], side if o == 0 else -side)):
                (dest if _length(part) >= MIN_LEN else dropped).append((s, o, side, part))
    if report:
        return black, red, dropped, rho, T

    def ordered(items):                              # sweep round the pole so the pen travels little
        qs = sorted((p for *_, p in items), key=lambda p: np.arctan2(p[:, 0].mean() - XO, H + D - p[:, 1].mean()))
        return [p if i % 2 == 0 else p[::-1] for i, p in enumerate(qs)]

    return [("first image", BLACK, ordered(black)), ("second image", RED, ordered(red))]


def piece():
    return {"layers": build(), "bounds": (0.0, 0.0, W, H)}
