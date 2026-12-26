"""FOUNTAIN r02, Art Deco. The same light and the same funnel as r01, seen from BELOW: the horizon is the open mouth, light rises
from it, and all the captured light can be watched arching over and landing on the rim."""
import sys
from pathlib import Path
sys.path[:0] = [str(Path(__file__).resolve().parents[3] / "data"), str(Path(__file__).resolve().parents[6] / "studio" / "kit")]
import numpy as np
from scipy.spatial import cKDTree
from lens import *
from forms import *
from physics import fan, Light, flamm, visible, R0
from draw import frame, resample, page_runs

S, CX, CY = 46.0, 136.0, 183.0       # mm per M; page position (mm) of the centre of the horizon oval
LAMP, ELEV, N, GAP = -66.0, -50.0, 4096, 0.58
STEP, SHORT, STUB = 0.012, 3.0, 14.0 # sample step (M); mm of tolerated closeness; mm below which a piece is not drawn


def first_light(L, i):
    """Ray i as (r, phi) up to the point opposite the lamp (|phi| = pi), where it meets its mirror twin. Beyond that line the twin's
    side has already been lit: what is drawn is the light that reaches each place FIRST. Such rays never cross."""
    r, a = L.ray(i, 40)
    far = np.flatnonzero(np.abs(a) >= np.pi)
    if len(far) == 0: return r, a
    j = far[0]; w = (np.pi - abs(a[j - 1])) / (abs(a[j]) - abs(a[j - 1]))
    return np.r_[r[:j], r[j - 1] + w * (r[j] - r[j - 1])], np.r_[a[:j], np.sign(a[j]) * np.pi]


NECK = 0.42                          # mm: the pen gap where light packs together again, on its way to the rim


def separate(q, others, gap, neck):
    """The longest stretch of q that the pen can tell from the curves in others: it opens at `gap` and closes at `neck`
    (closeness shorter than SHORT mm is let pass)."""
    if not others: return q
    fine = [np.column_stack([np.interp(np.arange(0, len(o) - 1, 0.1), np.arange(len(o)), c) for c in o.T]) for o in others]
    d = cKDTree(np.vstack(fine)).query(q, distance_upper_bound=gap)[0]; ok = d >= neck
    for a, b in runs(ok):                       # each stretch begins only where the full gap is reached
        wide = np.flatnonzero(d[a:b] >= gap); ok[a:a + wide[0] if len(wide) else b] = False
    for a, b in runs(~ok):
        if a > 0 and b < len(q) and np.hypot(*np.diff(q[a:b], axis=0).T).sum() * S < SHORT: ok[a:b] = True
    best = max(runs(ok), key=lambda ab: ab[1] - ab[0], default=(0, 0))
    return q[best[0]:best[1]]


def piece():
    cam, B, lamp = Camera(-90, ELEV), frame(CX, CY, S), np.radians(LAMP)
    L = Light(fan(N), t_max=60)
    V = [page_runs(resample(flamm(*first_light(L, i), 1, lamp), STEP), cam, B, visible, 1) for i in range(N)]
    black, red = [], []
    for i in range(N):
        # Ray i belongs to the coarsest fan (every 2^m-th ray) that contains it, and is drawn where the pen can tell it from its
        # two neighbours in that same fan: all ends of one octave lie on one smooth curve, at the lamp and at the neck alike.
        m = i & -i if i else N // 2
        near = [] if m >= N // 8 else V[(i - m) % N] + V[(i + m) % N]
        for q in V[i]:
            q = separate(q, near, GAP / S, NECK / S)
            if len(q) > 2 and np.hypot(*np.diff(q, axis=0).T).sum() * S >= STUB: (red if L.escapes[i] else black).append(q)
    oval = page_runs(flamm(np.full(1500, 2.0), np.linspace(0, 2 * np.pi, 1500), 1), cam, B, visible, 1)
    return {"layers": [("light that falls back", BLACK, oval + black), ("light that escapes", RED, red)], "bounds": B}
