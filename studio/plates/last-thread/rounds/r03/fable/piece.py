"""THREAD, round 3, line fable: "Mast". Nine moments of space standing on one line that never moves.

Inside the hole r is the time; space at one moment is an open tube of girth 2 pi r and stretch sqrt(2/r - 1).
Eight tubes (equal 20 degree steps of the light's turn) stand on one floor and all touch the same vertical line:
one direction round the tube is held fixed, and girth shrinks towards it. That line is the ninth moment.
Every tube is the SAME piece of space, painted with the SAME five rings (dark, bare, dark, bare, dark), so a ring
2 mm high on the first tube is tens of mm high on the last: the stretch is read directly, at one true scale.
Black = space. Red = light sent round from the mast at the horizon: turned 20, 40 ... 160 degrees, never half way.

The drawing is solved column by column: u = distance left of the mast. Seen from above by a small angle, a wall point at
height z sits at z - E rho (near wall) or z + E rho (far wall), rho = sqrt(u (2r - u)). No depth buffer is needed.
"""
import sys
from pathlib import Path
import numpy as np
from lens import *      # noqa: F401,F403

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import physics as ph    # noqa: E402

S = 66.0            # mm per M, one scale for girth and length
E = 0.225           # sine of the angle the viewer looks down by
T = 0.735           # comoving length of the piece of space, the same at every moment
MAST = 0.835        # where the last line stands, fraction of the frame width
FLOOR = 36.0        # mm from the bottom margin to the floor line at the mast
RINGS = 5
P = 0.52            # mm between lines of the black
P_IN = 0.52         # the same inside the mouths
P_SHADE = 1.04      # between lines on the bare rings inside a mouth
THIN = 0.95         # mm: a ring sliver thinner than this cannot be filled, only scribbled
HALO = 1.3          # mm of bare paper behind every edge that stands in front
RED_N, RED_P = 5, 0.52


def meander(u, lo, hi, edge_lo, edge_hi):
    """One pen stroke filling the columns lo..hi; it turns along the true ring edges, so the edge is inked, not frayed."""
    out = []
    ok = hi - lo > THIN
    for i, j in runs(ok):
        if (j - i) * P < 3.0: continue                     # a crumb under 3 mm wide is not a ring
        q, up = [], True
        for m in range(i, j):
            a, b = (lo[m], hi[m]) if up else (hi[m], lo[m])
            q += [(u[m], a), (u[m], b)]
            if m + 1 < j:                                  # follow the edge to the next column
                w = np.linspace(u[m], u[m + 1], 7)[1:-1]
                q += list(zip(w, (edge_hi if up else edge_lo)(w)))
            up = not up
        def point(w):                                      # too thin to fill: the ring's own edge runs on alone until
            if not len(w): return []                       # the edge in front hides it, so it dies on ink
            b = edge_hi(w); live = b - edge_lo(w) + HALO > 0.05
            n = len(w) if live.all() else int(np.argmin(live))
            return list(zip(w[:n], b[:n])) if n > 15 else []
        if j < len(u): q += point(np.arange(u[j - 1] + 0.3, u[-1], 0.1))
        if i > 0: q = point(np.arange(u[i] - 0.3, u[0], -0.1))[::-1] + q
        out.append(np.array(q))
    return out


def piece():
    sl = ph.slices(9, by="eta"); R, H, ETA = sl["r"][:8] * S, sl["stretch"][:8] * T * S * np.sqrt(1 - E * E), sl["eta"][:8]
    rho = lambda k, u: np.sqrt(np.maximum(u * (2 * R[k] - u), 0.0))
    black, red = [], []
    tip = R * (1 - np.cos(ETA))                             # how far left of the mast the light has got, on paper
    ribbon = (RED_N - 1) * RED_P

    def front_cover(k, u):
        """Top of everything standing in front of the near wall of tube k: the near rims of the earlier tubes."""
        c = np.full(np.shape(u), -1e3)
        for j in range(k): c = np.maximum(c, np.where(u < 2 * R[j], H[j] - E * rho(j, u), -1e3))
        return c

    def far_cover(k, u):
        """The same for the far wall of tube k: its own near rim, and every later tube standing inside it."""
        c = np.maximum(front_cover(k, u), H[k] - E * rho(k, u))
        for j in range(k + 1, 8): c = np.maximum(c, np.where(u < 2 * R[j], H[j] + E * rho(j, u), -1e3))
        return c

    for k in range(8):
        for near in (True, False):
            sg = -1 if near else 1
            n = max(int(round(2 * R[k] / (P if near else P_IN))), 3)
            u = np.linspace(0, 2 * R[k], n + 1)[1:-1]
            cover = front_cover if near else far_cover
            for j in range(0, RINGS, 2):
                z0, z1 = H[k] * j / RINGS, H[k] * (j + 1) / RINGS
                if k == 0 and near:                          # nothing stands in front of the first tube: whole hoops
                    for i, z in enumerate(np.linspace(z0, z1, 4)):
                        w = 2 * R[k] * np.sin(np.linspace(0, np.pi / 2, 1500)) ** 2
                        if j == RINGS - 1: w = w[w >= tip[k]]   # the light has replaced this part of the rim
                        q = np.column_stack([w, z - E * rho(k, w)]); black.append(q[::-1] if i % 2 else q)
                    continue
                def lo_f(w, z0=z0): return np.maximum(z0 + sg * E * rho(k, w), cover(k, w) + HALO)
                def hi_f(w, z1=z1, j=j):
                    y = z1 + sg * E * rho(k, w)
                    lit = near & (np.asarray(w) < tip[k] + 0.3)  # the light replaces the black under the rim
                    return np.where(lit, np.minimum(y, H[k] - ribbon - 0.55 - E * rho(k, w)), y)
                black += meander(u, lo_f(u), hi_f(u), lo_f, hi_f)
            if not near:                                     # the bare rings inside a mouth lie in shadow: open lines
                u = np.linspace(0, 2 * R[k], max(int(round(2 * R[k] / P_SHADE)), 3) + 1)[1:-1]
                for j in range(1, RINGS, 2):
                    a = np.maximum(H[k] * j / RINGS + E * rho(k, u) + 0.5, far_cover(k, u) + HALO)
                    b = H[k] * (j + 1) / RINGS + E * rho(k, u) - 0.5
                    for i, m in enumerate(np.flatnonzero(b - a > 1.0)):
                        q = np.array([(u[m], a[m]), (u[m], b[m])]); black.append(q[::-1] if i % 2 else q)
        # the left edge of the tube, down to the rim in front of it
        e = np.array([2 * R[k]])
        b = max(0.0, float(front_cover(k, e)[0]) + (HALO if k else 0))
        black.append(np.array([(e[0], b), (e[0], H[k])]))
        # light: neighbouring hoops at the near rim, closed where the light has got to
        w = tip[k] * np.linspace(0, 1, 500) ** 2
        for i in range(RED_N):
            q = np.column_stack([w, H[k] - i * RED_P - E * rho(k, w)])
            red.append(q[::-1] if i % 2 else q)
        red.append(np.array([red[-RED_N][-1], [tip[k], H[k] - ribbon - E * rho(k, tip[k])]]))
    black.append(np.array([(0.0, -300.0), (0.0, 400.0)]))      # the ninth moment, frame to frame
    flip = lambda q: np.column_stack([-q[:, 0], q[:, 1]])
    x0, y0 = -MAST * 267, -FLOOR
    return {"layers": [("space", BLACK, [flip(q) for q in black]), ("light", RED, [flip(q) for q in red])],
            "bounds": (x0, y0, x0 + 267, y0 + 180)}
