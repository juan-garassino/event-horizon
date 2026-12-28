"""FOUNTAIN, Direction A (Art Deco plume). Light of a lamp held at r = 2.1 M, drawn whole on the Flamm funnel."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
sys.path.insert(0, str(Path(__file__).resolve().parents[6] / "studio" / "kit"))
import numpy as np
from scipy.spatial import cKDTree
from lens import *
from forms import *
from physics import fan, Light, flamm, visible, R0
from draw import frame, resample, page_runs

S, CX, CY = 75.0, 59.0, 236.0        # mm per M; page position (mm) of the centre of the horizon oval
LAMP, ELEV, N, GAP = 60.0, 58.0, 1024, 0.52


def first_apart(q, others, gap):
    """Index of the first sample of q farther than gap from every curve in others (len(q) if none)."""
    fine = [np.column_stack([np.interp(np.arange(0, len(o) - 1, 0.1), np.arange(len(o)), c) for c in o.T]) for o in (o[:900] for o in others)]
    far = cKDTree(np.vstack(fine)).query(q[:800], distance_upper_bound=gap)[0] >= gap
    return int(np.argmax(far)) if far.any() else len(q)


def piece():
    cam, B, lamp = Camera(-90, ELEV), frame(CX, CY, S), np.radians(LAMP)
    L = Light(fan(N), t_max=60)
    P = [resample(flamm(*L.ray(i, 16), 1, lamp), 0.01) for i in range(N)]
    Q = [cam.project(p)[0] for p in P]
    black, red = [], []
    for i in range(N):
        # Lamp glare: ray i belongs to the coarsest fan (every 2^m-th ray) that contains it. It starts where the pen can
        # tell it from its two neighbours in that same fan, so the starts of one octave lie on a smooth curve.
        m = i & -i if i else N // 2
        k = 0 if m >= N // 8 else first_apart(Q[i], [Q[(i - m) % N], Q[(i + m) % N]], GAP / S)
        q = Q[i][k:]; on = (q[:, 0] > B[0]) & (q[:, 0] < B[2]) & (q[:, 1] > B[1]) & (q[:, 1] < B[3])
        if np.hypot(*np.diff(q, axis=0).T)[on[1:]].sum() * S < 6: continue      # told apart only in its last 6 mm: not drawn
        (red if L.escapes[i] else black).extend(page_runs(P[i][k:], cam, B, visible, 1))
    oval = page_runs(flamm(np.full(1500, 2.0), np.linspace(0, 2 * np.pi, 1500), 1), cam, B, visible, 1)
    return {"layers": [("light that falls back", BLACK, oval + black), ("light that escapes", RED, red)], "bounds": B}
