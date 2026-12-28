"""Lensed graph paper, round 4, line fable, Direction A: "the hood".

A flat, opaque, infinite sheet of 5M square ruling in the equatorial plane, seen from 80 degrees.
Every point is placed by Sheet.image (rule 3 of the brief); nothing else moves a line.
Every ruling runs frame to frame. No masking, no automatic lifting, no ghost.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import Sheet  # noqa: E402
from lens import split, BLACK, RED  # noqa: E402

INCL = 80.0
SCALE = 6.0                    # mm per M
HOLE = (122.0, 96.0)           # page position of the hole, mm from the top-left corner
CELL, OFFSET = 5.0, 2.5        # rulings at +-2.5, +-7.5, ...: the hole sits in the middle of a cell
TURN = np.radians(12.0)        # the grid is turned about the hole, so the page is not mirror-symmetric
REACH = 1500.0                 # each ruling is followed this far (M) both ways; the frame cuts it
PAD = 1.0                      # M of overshoot kept beyond the frame so the clip lands exactly on it

WIN = ((15 - HOLE[0]) / SCALE, (HOLE[1] - 195) / SCALE, (282 - HOLE[0]) / SCALE, (HOLE[1] - 15) / SCALE)


def ruling(sheet, family, c):
    """Image of one whole straight ruling of the sheet, as the pieces that fall on (or just off) the page."""
    t = np.sinh(np.linspace(-np.arcsinh(REACH), np.arcsinh(REACH), 30000))
    cs, sn = np.cos(TURN), np.sin(TURN)
    if family == 0:
        X, Y = c * cs - t * sn, c * sn + t * cs
    else:
        X, Y = t * cs - c * sn, t * sn + c * cs
    q = sheet.image(X, Y)
    on = (q[:, 0] > WIN[0] - PAD) & (q[:, 0] < WIN[2] + PAD) & (q[:, 1] > WIN[1] - PAD) & (q[:, 1] < WIN[3] + PAD)
    return split(q, on)


def piece():
    sheet = Sheet(INCL)
    black, red = [], []
    for family in (0, 1):
        for k, c in enumerate(np.arange(-OFFSET - 60 * CELL, OFFSET + 60 * CELL + 1e-9, CELL)):
            parts = ruling(sheet, family, c)
            if k % 2:                              # serpentine pen order: neighbours are drawn in opposite senses
                parts = [q[::-1] for q in parts[::-1]]
            (red if abs(abs(c) - OFFSET) < 1e-9 else black).extend(parts)
    return {"layers": [("rulings", BLACK, black), ("hole cell", RED, red)], "bounds": WIN}
