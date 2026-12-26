"""THREAD, round 2, line fable: "Spindle". The nine moments of space inside the horizon on ONE axis.

Inside the hole r is the time, so a later moment is a thinner tube: put on a common axis, later lies inside
earlier. The same comoving section of space is drawn at every moment (equal 20 degree steps of the light's
turn), at one scale: a wheel wider than the sheet is high, then tube out of tube out of tube, both ways,
until the ninth moment, which is one line from frame to frame.
Black = space (one comoving family per tube, never a grid: hoops on the five fat tubes, lines along the axis on
the three drawn-out ones; which tube switches is a drawing choice). Red = light: one comoving band at the near end of every tube, lit from the
top edge at the horizon and turned by eta = 20, 40 ... 160 degrees. A line changes pen at the light front; it is
never broken there.
"""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from lens import *      # noqa: F401,F403  (BLACK, RED, runs)

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import physics as ph    # noqa: E402

S = 60.0                        # mm per M, one scale for girth and length on every tube
E = 0.20                        # mouth aspect: cosine of the angle between axis and line of sight
THETA = np.radians(200.0)       # direction on the sheet of the near end of the axis (down left)
CENTRE = (0.69, 0.49)          # where t = 0 sits, as fractions of the frame
T_NEAR, T_FAR = 0.44, 0.72       # the comoving section, the same at every moment
BAND = 0.12                     # comoving width of the lit band at the near end
P1 = 0.55                       # mm between hoops on the first tube; pitch opens as stretch ** POW
POW = 0.42
P_IN = 0.51                     # the same on the inside of the walls: closer, so every mouth is darker than its tube
GEN = 1.0                      # mm between the lines along the drawn-out tubes
HALO = 0.24                     # mm: a hoop leaving a rim at a grazing angle starts this far off it: ink still touches ink (0.3 pen)
HOOPS = 5                       # tubes 1..5 are drawn with hoops, 6..8 with lines along the axis


def tour(strokes):
    """Order and turn the strokes so the pen travels little."""
    a = np.array([q[0] for q in strokes]); b = np.array([q[-1] for q in strokes]); left = np.ones(len(a), bool)
    at, out = a[0], []
    while left.any():
        da = np.where(left, np.hypot(*(a - at).T), np.inf); db = np.where(left, np.hypot(*(b - at).T), np.inf)
        i = int(np.argmin(np.minimum(da, db))); left[i] = False
        out.append(strokes[i] if da[i] <= db[i] else strokes[i][::-1]); at = out[-1][-1]
    return out


def piece():
    sl = ph.slices(9, by="eta"); R, ST, ETA = sl["r"], sl["stretch"], sl["eta"]
    F = np.sqrt(1 - E * E)
    v = np.array([E, F, 0.0])                                    # towards the viewer
    c, s = np.cos(THETA), np.sin(THETA)
    a, b = np.array([F, -E, 0.0]), np.array([0.0, 0.0, -1.0])    # screen axes: along the near axis, and across
    A = np.column_stack([c * a - s * b, s * a + c * b])
    Wd, Hd = 267.0 / S, 180.0 / S
    x0, y0 = -CENTRE[0] * Wd, -CENTRE[1] * Hd
    bounds = (x0, y0, x0 + Wd, y0 + Hd)
    black, red, tree = [], [], [None]

    def visible(P):
        """Exact: the ray from each point to the viewer must miss every tube (rays may pass out through a mouth)."""
        q = P @ A
        m = (q[:, 0] > bounds[0] - .05) & (q[:, 0] < bounds[2] + .05) & (q[:, 1] > bounds[1] - .05) & (q[:, 1] < bounds[3] + .05)
        for k in range(8):
            disc = R[k] ** 2 - P[:, 2] ** 2                      # v has no z part: |y + s F| = sqrt(r^2 - z^2)
            root = np.sqrt(np.maximum(disc, 0))
            for sg in (1, -1):
                d = (sg * root - P[:, 1]) / F
                x = P[:, 0] + d * E
                m &= ~((disc > 0) & (d > 2e-3) & (x < ST[k] * T_NEAR - 1e-6) & (x > -ST[k] * T_FAR + 1e-6))
        return m

    def emit(P, lit=None, flip=False, graze=False):
        m = visible(P); q = P @ A
        if graze and tree[0] is not None and m.any():             # a hoop leaving a rim at a grazing angle parts from
            near = np.zeros(len(m), bool)                         # it touching, not stacked along it
            near[m] = tree[0].query(q[m], distance_upper_bound=HALO / S)[0] < 1
            for i, j in runs(m):
                for u, w in runs(near[i:j]):
                    if (w - u) * 0.12 < 3: continue               # a short meeting is a crossing: run on to the rim
                    if u == 0 or w == j - i: m[i + u:i + w] = False
                    elif (w - u) * 0.12 > 15: return              # it would trace the rim itself: the rim stands for it
        lit = np.zeros(len(P), bool) if lit is None else lit
        for i, j in runs(m):
            cuts = [i, *(i + 1 + np.flatnonzero(np.diff(lit[i:j].astype(int)))), j]
            for u, w in zip(cuts[:-1], cuts[1:]):
                seg = q[u:min(w + 1, j)]                          # share the point where the pen changes: no gap
                if len(seg) > 1: (red if lit[u] else black).append(seg[::-1] if flip else seg)

    for k in range(8):
        r, st, eta = R[k], ST[k], ETA[k]
        tn, tf = st * T_NEAR, st * T_FAR                          # proper distances of the two ends
        n = max(int(np.radians(360) * r * S / 0.12), 400)
        # front half first (top edge, down the near face, bottom edge), then the inside of the far wall
        phi = np.pi / 2 - np.linspace(0, 2 * np.pi, n)
        turned = np.pi / 2 - phi
        if black: tree[0] = cKDTree(np.vstack(black + red))        # everything already drawn: the tubes outside this one
        def hoop(x, flip, part=slice(None)):
            P = np.column_stack([np.full(n, x), r * np.cos(phi), r * np.sin(phi)])[part]
            emit(P, (turned[part] <= eta) & (x >= tn - st * BAND - 1e-9), flip, -tf + 1e-9 < x < tn - 1e-9)
        if k < HOOPS:
            open_ = (st / ST[0]) ** POW / (S * F)
            half = int(np.argmax(turned >= np.pi))                # the bottom edge: outside before it, inside after
            for p, part in ((P1, slice(0, half + 1)), (P_IN, slice(half, None))):
                nh = max(int(round((tn + tf) / (p * open_))), 2)
                for j, x in enumerate(np.linspace(tn, -tf, nh + 1)): hoop(x, j % 2 == 1, part)
            across = []                                           # the hoops themselves close up into the limb
        else:
            hoop(tn, False); hoop(-tf, True)
            nn = max(int(round(2 * r * S / GEN)), 4)
            across = np.linspace(r, -r, nn + 1)
        lo, hi = max(-tf, -9.0), min(tn, 9.0)
        xs = np.linspace(hi, lo, int((hi - lo) * S / 0.12) + 2)
        for j, z in enumerate(across):                            # whole lines, evenly spaced on paper, rim to rim
            y = np.sqrt(max(r * r - z * z, 0.0))
            if k >= HOOPS and 0 < j < len(across) - 1 and abs(abs(z) - R[k + 1]) > 0.5 / S:            # the same line on the far wall, seen through the mouth
                emit(np.column_stack([xs, np.full(len(xs), -y), np.full(len(xs), z)]), None, j % 2 == 0)
            P = np.column_stack([xs, np.full(len(xs), y), np.full(len(xs), z)])
            emit(P, (np.arccos(np.clip(z / r, -1, 1)) <= eta) & (xs >= tn - st * BAND), j % 2 == 1)
    xs = np.linspace(9, -9, 6001)
    emit(np.column_stack([xs, 0 * xs, 0 * xs]))                   # the ninth moment
    return {"layers": [("space", BLACK, tour(black)), ("light", RED, tour(red))], "bounds": bounds}
