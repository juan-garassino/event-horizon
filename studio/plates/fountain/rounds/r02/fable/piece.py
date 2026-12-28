"""FOUNTAIN, round 2, line fable: "The jet". Rays of a lamp held at r = 2.1 M on the Flamm surface, SEEN FROM BELOW.
Out is up. Equal steps of launch angle. Black falls back into the horizon oval, red gets away.
"""
import os
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from lens import *          # noqa: F401,F403
from forms import Camera
from physics import fan, Light, flamm, visible, R0
from draw import frame, resample, page_runs

E = lambda k, v: float(os.environ.get("FT_" + k, v))      # experiment overrides; the defaults are the plate
S = E("S", 53.0)                        # mm per M
CX, CY = E("CX", 74.0), E("CY", 165.0)  # page position of the centre of the horizon oval
ELEV, LAMP = E("ELEV", 14.0), np.radians(E("LAMP", -112.0))
N, GAP = int(E("N", 1024)), E("GAP", 0.5)
END = E("END", 0.42)                    # mm: a ray stops where the turning surface squeezes it this close to its neighbours
SPREAD, LIFE = E("SPREAD", 0.10), E("LIFE", 55.0)    # mm
TAPER = [0, 4, 2, 6, 1, 5, 3, 7]
MINLEN = 6.0
SIGN = -1


def limb(cam):
    """The surface's own outline: the points where the sight line grazes it, z = -4 sin(phi) / tan(elev). Both flanks."""
    a = np.linspace(0, np.pi / 2, 4000); z = 4 * np.sin(a) / np.tan(np.radians(ELEV)); r = 2 + z ** 2 / 8
    return [-cam.project(flamm(r, f, SIGN))[0] for f in (a, np.pi - a)]


def fine(o):
    """Dense samples of a curve on the page (step about 0.02 mm at the drawn scales)."""
    return np.column_stack([np.interp(np.arange(0, len(o) - 1, 0.05), np.arange(len(o)), c) for c in o.T])


def piece():
    # A camera below the plane sees the funnel as the bell seen from above, turned by 180 degrees on the page.
    # So the geometry (and the exact hidden-line test) is the bell's, and every page point is negated at the end.
    cam = Camera(-90, ELEV); B = frame(CX, CY, S); C = (-B[2], -B[3], -B[0], -B[1])
    L = Light(fan(N), t_max=60)
    P = [resample(flamm(*L.ray(i, 16), SIGN, LAMP), 0.01) for i in range(N)]
    V = [page_runs(p, cam, C, visible, SIGN) for p in P]                 # what the frame and the surface leave of each ray
    lamp = cam.project(flamm(R0, 0.0, SIGN, LAMP)[None])[0][0]
    black, red = [], []
    for i in range(N):
        m = i & -i if i else N // 2             # ray i belongs to the coarsest fan (every 2^m-th ray) that holds it
        near = [fine(q) for j in (i - m, i + m) for q in V[j % N]]
        tree = cKDTree(np.vstack(near)) if near else None
        for q in V[i]:
            d = tree.query(q)[0] * S if tree else np.full(len(q), 9.0)
            k0, k1 = 0, len(q)
            if np.hypot(*(q[0] - lamp)) * S < 0.1 and m < N // 8:           # starts at the lamp: wait until told apart
                far = d >= GAP
                if not far.any(): continue
                k0 = int(np.argmax(far))
            j0 = max(k0 + int(5 / S / 0.01), k0 + int(np.argmax(d[k0:])))    # from where it stands clearest of them
            taper = END + SPREAD * TAPER[(i // m) // 2 % 8] / 8              # staggered, so the tone fades instead of stepping
            low = np.flatnonzero(d[j0:] < taper)                             # squeezed into its neighbours at the limb
            if len(low): k1 = j0 + int(low[0])
            if k0 and len(low) and (k1 - k0) * 0.01 * S < LIFE: continue      # parted only to merge at once: left out whole
            q = q[k0:k1]
            if len(q) > 2 and np.hypot(*np.diff(q, axis=0).T).sum() * S > (MINLEN if k0 or m >= N // 8 or np.hypot(*(q[0] - lamp)) * S < 0.1 else 2 * MINLEN):
                (red if L.escapes[i] else black).append(-q)
    oval = [-g for g in page_runs(flamm(np.full(1500, 2.0), np.linspace(0, 2 * np.pi, 1500), SIGN), cam, C, visible, SIGN)]
    return {"layers": [("light that falls back", BLACK, oval + limb(cam) + black), ("light that escapes", RED, red)], "bounds": B}
