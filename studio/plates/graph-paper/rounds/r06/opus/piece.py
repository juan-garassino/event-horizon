"""Lensed graph paper, round 6, line opus: "gingham".

One flat, opaque, infinite sheet in the equatorial plane, seen from 80 degrees. It is ruled with two families
of straight lines, and each family comes in regular bands: 7.7 M ruled, 5.4 M left white, everywhere on
the sheet. Two ruled bands crossing give a dark square, one gives a grey square, none a white one: a chequered
cloth made only of whole lines. Every point is placed by Sheet(80).image (rule 3 of the brief), nothing else.
No ruling falls into the hole (the nearest pass at 2.7 M), so every one runs unbroken from frame to frame.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import Sheet  # noqa: E402
from lens import runs, BLACK, RED  # noqa: E402

INCL = 80.0
SCALE = 9.0                    # mm per M
HOLE = (190.0, 134.5)          # page position of the hole, mm from the top-left corner
PITCH = 0.64                   # M between neighbouring rulings inside a band
LINES = 13                     # rulings per band
GAP = 5.4                      # M left unruled between bands; the hole (r = 2) sits in the middle of one gap of
#                                each family, so the nearest rulings pass at +-2.7 M and none falls in
TURN = 12.0                    # degrees; the grid is turned about the hole
REACH = 1500.0                 # each ruling is followed this far (M); the frame cuts it
# Camera roll about the line of sight: makes the floor's near-horizontal family parallel to the bottom frame.
ROLL = -np.arctan(np.tan(np.radians(TURN)) * np.cos(np.radians(INCL)))
ROT = np.array([[np.cos(ROLL), -np.sin(ROLL)], [np.sin(ROLL), np.cos(ROLL)]])
E = 1e-6


def window():
    return ((15 - HOLE[0]) / SCALE, (HOLE[1] - 195) / SCALE, (282 - HOLE[0]) / SCALE, (HOLE[1] - 15) / SCALE)


def clip(q, win):
    """Cut a curve exactly on the frame: every crossing point is interpolated."""
    lo, hi = np.array(win[:2]) + E, np.array(win[2:]) - E
    inside = ((q >= lo) & (q <= hi)).all(1)

    def edge(a, b):                                # a inside, b outside
        d = b - a
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.where(d > 0, (hi - a) / d, np.where(d < 0, (lo - a) / d, np.inf))
        return a + d * t.min()
    out = []
    for a, b in runs(inside):
        p = [q[a:b]]
        if a > 0: p.insert(0, edge(q[a], q[a - 1])[None])
        if b < len(q): p.append(edge(q[b - 1], q[b])[None])
        out.append(np.vstack(p))
    return out


def ruling(sheet, family, c):
    """Image of one straight ruling, frame to frame. Should |c| be < 2 it would be two half-lines ending on r = 2."""
    far = np.sinh(np.linspace(0, np.arcsinh(REACH), 9000))
    if abs(c) < 2:
        t0 = np.sqrt(4 - c * c) * (1 + 1e-12)
        sides = [-(t0 + far)[::-1], t0 + far]
    else:
        sides = [np.r_[-far[:0:-1], far]]
    cs, sn = np.cos(np.radians(TURN)), np.sin(np.radians(TURN))
    out = []
    for t in sides:
        X, Y = (c * cs - t * sn, c * sn + t * cs) if family == 0 else (t * cs - c * sn, t * sn + c * cs)
        out += clip(sheet.image(X, Y) @ ROT.T, window())
    return out


def constants(limit=160.0):
    period = GAP + (LINES - 1) * PITCH
    first = GAP / 2 + np.arange(LINES) * PITCH          # the band next to the hole; the others repeat it
    return np.concatenate([first + period * k for k in range(-int(limit / period) - 1, int(limit / period) + 1)])


def piece():
    sheet = Sheet(INCL)
    black = []
    for family in (0, 1):
        for k, c in enumerate(constants()):
            parts = ruling(sheet, family, c)
            black += [q[::-1] for q in parts[::-1]] if k % 2 else parts      # serpentine pen order
    return {"layers": [("rulings", BLACK, black), ("horizon rim", RED, [sheet.horizon(n=1441) @ ROT.T])],
            "bounds": window()}
