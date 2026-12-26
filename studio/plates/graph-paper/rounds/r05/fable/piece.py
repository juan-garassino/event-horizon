"""Lensed graph paper, round 5, line fable: "the hood with a well in it".

A flat, opaque, infinite sheet in the equatorial plane, seen from 80 degrees, ruled in squares of one
Schwarzschild radius (2M). Every point is placed by Sheet(80).image (rule 3 of the brief), nothing else.
A ruling ends at the page frame, or on the horizon rim (the image of r = 2) if it runs into the hole.
No masking, no automatic lifting, no ghost.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import Sheet  # noqa: E402
from lens import split, BLACK, RED  # noqa: E402

INCL = 80.0
SCALE = 7.5                    # mm per M
HOLE = (106.0, 120.0)          # page position of the hole, mm from the top-left corner
CELL, OFFSET = 2.0, 1.0        # one Schwarzschild radius; rulings at +-1, +-3, +-5, ... M
TURN = 12.0                    # degrees; the grid is turned about the hole
REACH = 1500.0                 # each ruling is followed this far (M); the frame cuts it
PAD = 1.0                      # M of overshoot kept beyond the frame so the clip lands exactly on it
# Camera roll about the line of sight: the picture is turned so that the far floor's near-horizontal family
# (screen direction (cos TURN, sin TURN cos INCL)) is exactly parallel to the bottom frame. A rigid rotation
# of the whole image; it moves no line relative to any other.
ROLL = -np.arctan(np.tan(np.radians(TURN)) * np.cos(np.radians(INCL)))
ROT = np.array([[np.cos(ROLL), -np.sin(ROLL)], [np.sin(ROLL), np.cos(ROLL)]])


def window():
    return ((15 - HOLE[0]) / SCALE, (HOLE[1] - 195) / SCALE, (282 - HOLE[0]) / SCALE, (HOLE[1] - 15) / SCALE)


def ruling(sheet, family, c):
    """Image of one straight ruling: the pieces on (or just off) the page. A ruling with |c| < 2 runs into
    the hole: it is two half-lines whose inner ends are the exact sheet points with r = 2."""
    win = window()
    far = np.sinh(np.linspace(0, np.arcsinh(REACH), 15000))
    if abs(c) < 2:
        t0 = np.sqrt(4 - c * c) * (1 + 1e-12)
        sides = [-(t0 + far)[::-1], t0 + far]
    else:
        sides = [np.r_[-far[:0:-1], far]]
    cs, sn = np.cos(np.radians(TURN)), np.sin(np.radians(TURN))
    out = []
    for t in sides:
        X, Y = (c * cs - t * sn, c * sn + t * cs) if family == 0 else (t * cs - c * sn, t * sn + c * cs)
        q = sheet.image(X, Y) @ ROT.T
        on = (q[:, 0] > win[0] - PAD) & (q[:, 0] < win[2] + PAD) & (q[:, 1] > win[1] - PAD) & (q[:, 1] < win[3] + PAD)
        out += split(q, on)
    return out


def piece():
    sheet = Sheet(INCL)
    black, red = [], []
    for family in (0, 1):
        for k, c in enumerate(np.arange(-OFFSET - 150 * CELL, OFFSET + 150 * CELL + 1e-9, CELL)):
            parts = ruling(sheet, family, c)
            if k % 2:                              # serpentine pen order
                parts = [q[::-1] for q in parts[::-1]]
            (red if abs(c) < 2 else black).extend(parts)
    red.append(sheet.horizon(n=1441) @ ROT.T)
    return {"layers": [("rulings that pass", BLACK, black), ("rulings that fall in, and the rim", RED, red)],
            "bounds": window()}
