"""THREAD, direction B ("Pulled"): one hoop of space, every moment from horizon to singularity on one axis.

The comoving hoops t = +T and t = -T have girth r and proper distance x = +/-T sqrt(2/r - 1) from the middle
hoop, so r(x) = 2 T^2 / (T^2 + x^2). Hoops stand at equal steps of proper time. A flash leaves the point phi0
of the t = +T hoop at the horizon; it has turned eta = arccos(r - 1) both ways round by the moment r. Every
line is red where that light has arrived and black where it has not: lines change pen there, they do not stop.
"""
import sys
from pathlib import Path
import numpy as np
from lens import *
from forms import Camera

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import physics as ph

T = 1.02                      # comoving half length of the section
MM = 45.0                      # mm on paper per M
AZIM, ELEV, TILT = -68.0, 13.0, 25.0   # camera, then the axis is turned to this angle on the sheet
CX, CY = 0.24, 0.42           # place of the horizon hoop's centre in the frame
BELLY_PITCH = 0.54             # mm between neighbouring hoops at the horizon end
NMER, TOP = 192, 4             # meridians; 192 / 2**4 = 12 of them run over the belly, frame to frame
HAND = 1.0                     # mm: the other meridians take over from the hoops once these stand this far apart
FUSE_H = 0.47                  # mm: a hoop closer than this to its neighbours has fused with them
FUSE_M = 0.93                  # the same for a meridian (wider, because hoops cross it)
EDGE = 0.47                    # mm: a line this close to the drawn outline has merged with it
CROSS = 0.5                    # sine of the crossing angle below which a meridian lies along the hoops
INK = 2.10                     # mm of line per mm2 the two families may reach together
PHI0 = np.radians(-72.0)       # where the flash starts, measured from the viewer-facing meridian
SGN = -1.0                     # which way along x the lit hoop is laid (the right-hand tail)

BW, BH = 267 / MM, 180 / MM
BOUNDS = (-CX * BW, -CY * BH, (1 - CX) * BW, (1 - CY) * BH)
cam = Camera(AZIM, ELEV)
V = -cam.fwd                                              # toward the viewer
if (cam.right[0] > 0): SGN = 1.0                          # lit tail always goes to the right
VP, PHIV = np.hypot(V[1], V[2]), np.arctan2(V[2], V[1])
_a = np.radians(TILT) - np.arctan2(SGN * cam.up[0], SGN * cam.right[0])
c, s = np.cos(_a), np.sin(_a)
ROT = np.array([[c, s], [-s, c]])


def prof(x): return 2 * T * T / (T * T + x * x)
def slope(x): return -4 * T * T * x / (T * T + x * x) ** 2


FORE = np.hypot(cam.right[0], cam.up[0])
NHOOP = int(round(T * np.pi / 4 * FORE * MM / BELLY_PITCH))              # hoops per half history


def point(x, psi):
    """Point of the surface; psi is phi measured from the viewer-facing meridian. x > 0 is the lit side."""
    r = prof(x)
    return np.stack([SGN * x, r * np.cos(psi + PHIV), r * np.sin(psi + PHIV)], -1)


def screen(P): return cam.project(P)[0] @ ROT


def facing(x, psi): return VP * np.cos(psi) - slope(x) * V[0] * SGN


def clear(P):
    """True where the ray from P to the viewer does not meet the body again."""
    out = np.ones(len(P), bool)
    for d in np.linspace(0.04, 5.0, 140):
        q = P + d * V
        out &= q[:, 1] ** 2 + q[:, 2] ** 2 >= prof(q[:, 0]) ** 2 * 0.9995
    return out


def lit(x, psi):
    d = np.abs((psi - PHI0 + np.pi) % (2 * np.pi) - np.pi)
    return (x > 0) & (d < 2 * np.arctan(np.maximum(x, 0) / T))


def gaps(x, psi):
    """mm on paper, square to the lines, between neighbouring hoops (full set) and meridians (full set)."""
    r, dr, a = prof(x), slope(x), psi + PHIV
    tx = np.stack([np.full_like(x, SGN), dr * np.cos(a), dr * np.sin(a)], -1)
    tp = np.stack([np.zeros_like(x), -r * np.sin(a), r * np.cos(a)], -1)
    A, B = screen(tx), screen(tp); cross = np.abs(A[:, 0] * B[:, 1] - A[:, 1] * B[:, 0])
    dx = T / 4 * (1 + (x / T) ** 2) ** 2 * np.pi / NHOOP              # dx/dtau = T/4 sec^4(eta/2)
    return MM * dx * cross / np.hypot(*B.T), MM * 2 * np.pi / NMER * cross / np.hypot(*A.T), \
        cross / np.hypot(*A.T) / np.hypot(*B.T)


def pens(x, psi, keep, black, red, outline):
    P = point(x, psi); keep = keep & (facing(x, psi) > 0) & clear(P); q = screen(P); L = lit(x, psi)
    keep &= outline.query(q)[0] * MM > EDGE
    for mask, store in ((keep & ~L, black), (keep & L, red)):
        for a, b in runs(mask):
            b = min(b + 1, len(q)) if b < len(q) and keep[b] else b      # touch the other pen's first point
            if b - a > 2: store.append(q[a:b])


def piece():
    black, red, edge, front = [], [], [], []
    n = NHOOP
    eta = ph.eta_of_tau((np.arange(n) + 0.5) * np.pi / n)
    hx = np.sort(np.r_[-1, 1][:, None] * T * np.tan(eta / 2), axis=None)
    psi = np.linspace(-np.pi, np.pi, 2400)
    x = np.sinh(np.linspace(-3.6, 3.6, 5000)) * 0.6; lines, light = [], []
    for sg in (-1, 1):                                                  # the two limbs of the turned form
        a = sg * np.arccos(np.clip(slope(x) * V[0] * SGN / VP, -1, 1))
        P = point(x, a); q = screen(P); ok = clear(P + 0.02 * V); L = lit(x, a)
        lines += [q[i:k] for i, k in runs(ok)]
        edge += [q[i:k] for i, k in runs(ok & ~L)]; red += [q[i:k] for i, k in runs(ok & L)]
        xf = x[x > 0]; f = PHI0 + sg * 2 * np.arctan(xf / T)            # the light itself
        P = point(xf, f); light.append((screen(P), (facing(xf, f) > 0) & clear(P)))
    outline = cKDTree(np.vstack([densify(q * MM, 0.1) / MM for q in lines]))
    for q, ok in light:
        ok = ok & (outline.query(q)[0] * MM > EDGE)
        front += [q[i:k] for i, k in runs(ok) if k - i > 2]
    for side in (-1, 1):
        for k, x0 in enumerate(side * T * np.tan(eta / 2)):
            i = k if side > 0 else -1 - k                               # one running number over both halves
            lev = (i & -i).bit_length() - 1 if i else 6
            xs = np.full_like(psi, x0)
            if abs(x0) < 14: pens(xs, psi, gaps(xs, psi)[0] * 2 ** lev >= FUSE_H, black, red, outline)
    for j in range(NMER):
        lev = TOP if j == 0 else min(TOP, (j & -j).bit_length() - 1)
        a = np.full_like(x, (PHI0 + 2 * np.pi * (j + 0.5) / NMER + np.pi) % (2 * np.pi) - np.pi)
        gh, gm, sin = gaps(x, a)
        need = np.maximum(FUSE_M, 1 / (INK - 1 / np.maximum(gh, HAND)))
        keep = (gm * 2 ** lev >= need) & (sin > CROSS)
        if lev < TOP: keep &= gh >= HAND
        for i, k in runs(keep):                                         # end on a drawn hoop, never in white
            if k < len(x) and hx[0] < x[k] and not (lev >= TOP - 1 and x[k] > hx[-1]):
                keep[i + np.searchsorted(x[i:k], hx[hx <= x[k]].max()) + 1:k] = False
            if i > 0 and x[i] < hx[-1] and not (lev >= TOP - 1 and x[i] < hx[0]):
                keep[i:i + np.searchsorted(x[i:k], hx[hx >= x[i]].min())] = False
        pens(x, a, keep, black, red, outline)
    print("hoops per side", n, "foreshortening", round(FORE, 3))
    return {"layers": [("space", BLACK, edge + black), ("light", RED, front + red)], "bounds": BOUNDS}
