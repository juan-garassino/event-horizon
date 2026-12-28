"""Lensed graph paper, round 6, line fable: "tartan".

A flat, opaque, infinite sheet in the equatorial plane, seen from 80 degrees. It is ruled in squares, and
the rulings come in ribbons: N_RIB rulings STEP apart, then a GAP, the same motif in both families and the
same everywhere on the sheet. The hole sits in the middle of one gap, so no ruling falls in and no ruling
is broken. Every point is placed by Sheet(80).image (rule 3 of the brief) and by nothing else.
A line ends only on the page frame. The red closed curve is the image of r = 2, the inner edge of the paper.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import Sheet  # noqa: E402
from lens import BLACK, RED  # noqa: E402

INCL = 80.0
SCALE = 7.5                    # mm per M
HOLE = (92.0, 131.0)           # page position of the hole, mm from the top-left corner
GAP = 6.0                      # M; the clear band between ribbons. Nearest rulings at +-3M: tangent to the photon sphere
N_RIB, STEP = 6, 0.75          # rulings per ribbon and their spacing (M)
PERIOD = GAP + (N_RIB - 1) * STEP
TURN = 12.0                    # degrees; the grid is turned about the hole
REACH = 1500.0                 # each ruling is followed this far (M); the frame cuts it
EPS = 1e-6                     # M; the cut is made this far inside the frame line so rounding cannot drop it
# Camera roll about the line of sight (kept from r05/fable): the far floor's near-horizontal family becomes
# exactly parallel to the bottom frame. A rigid rotation of the whole image.
ROLL = -np.arctan(np.tan(np.radians(TURN)) * np.cos(np.radians(INCL)))
ROT = np.array([[np.cos(ROLL), -np.sin(ROLL)], [np.sin(ROLL), np.cos(ROLL)]])


def window():
    return ((15 - HOLE[0]) / SCALE, (HOLE[1] - 195) / SCALE, (282 - HOLE[0]) / SCALE, (HOLE[1] - 15) / SCALE)


def clip(q, win):
    """Cut a polyline exactly on the frame: each end is the interpolated crossing point, not the last sample."""
    x0, y0, x1, y1 = win[0] + EPS, win[1] + EPS, win[2] - EPS, win[3] - EPS
    inside = (q[:, 0] >= x0) & (q[:, 0] <= x1) & (q[:, 1] >= y0) & (q[:, 1] <= y1)
    idx = np.flatnonzero(np.diff(np.r_[0, inside.astype(int), 0]))
    out = []

    def cross(p_in, p_out):
        t = 1.0
        d = p_out - p_in
        for k, (lo, hi) in enumerate(((x0, x1), (y0, y1))):
            if p_out[k] < lo:
                t = min(t, (lo - p_in[k]) / d[k])
            elif p_out[k] > hi:
                t = min(t, (hi - p_in[k]) / d[k])
        return p_in + t * d

    for a, b in zip(idx[::2], idx[1::2]):
        seg = [q[a:b]]
        if a > 0:
            seg.insert(0, cross(q[a], q[a - 1])[None])
        if b < len(q):
            seg.append(cross(q[b - 1], q[b])[None])
        seg = np.vstack(seg)
        if len(seg) > 1:
            out.append(seg)
    return out


def ruling(sheet, family, c):
    """Image of one straight ruling (|c| >= 3, so it never meets the horizon), cut on the frame."""
    far = np.sinh(np.linspace(0, np.arcsinh(REACH), 15000))
    t = np.r_[-far[:0:-1], far]
    cs, sn = np.cos(np.radians(TURN)), np.sin(np.radians(TURN))
    X, Y = (c * cs - t * sn, c * sn + t * cs) if family == 0 else (t * cs - c * sn, t * sn + c * cs)
    return clip(sheet.image(X, Y) @ ROT.T, window())


def constants():
    base = GAP / 2 + STEP * np.arange(N_RIB)
    c = (base[None, :] + PERIOD * np.arange(-40, 40)[:, None]).ravel()
    return np.sort(c)


def piece():
    sheet = Sheet(INCL)
    black = []
    for family in (0, 1):
        k = 0
        for c in constants():
            parts = ruling(sheet, family, c)
            if not parts:
                continue
            if k % 2:                              # serpentine pen order
                parts = [q[::-1] for q in parts[::-1]]
            black.extend(parts)
            k += 1
    rim = sheet.horizon(n=1441) @ ROT.T
    return {"layers": [("rulings", BLACK, black), ("horizon rim", RED, [rim])], "bounds": window()}
