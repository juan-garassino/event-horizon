"""The well: a flat ruled sheet seen from above. Red rulings are the ones that cross r = 2 and fall in;
black rulings miss the hole and run from frame to frame. Exact null geodesics (data/physics.py), M = 1."""
import sys
from pathlib import Path

import numpy as np

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "studio" / "kit").is_dir())
sys.path.insert(0, str(ROOT / "studio" / "plates" / "graph-paper" / "data"))
from physics import Sheet
from lens import BLACK, RED, split

INCL, TURN = 60.0, 15.0                                   # degrees: view from the sheet normal; grid turned in the sheet
SCALE, HX, HY = 11.5, 194.0, 130.0                         # mm per M; page position of the hole, mm from top left
CELL = 0.625                                               # M; half-cell offset, so |c| = 1.56 falls in, 2.19 passes
BOUNDS = ((15 - HX) / SCALE, (HY - 195) / SCALE, (282 - HX) / SCALE, (HY - 15) / SCALE)
PAD = 2.0                                                   # M of ruling kept beyond the frame, clipped by finish


def on_sheet(c, t, family):
    """Point at arc t on the ruling at signed distance c from the hole, one of two perpendicular families."""
    co, s = np.cos(np.radians(TURN)), np.sin(np.radians(TURN))
    return (c * co - t * s, c * s + t * co) if family == 0 else (t * co - c * s, t * s + c * co)


def rulings(sheet):
    """(falls in, polyline) for every ruling. A ruling with |c| < 2 is two half-lines ending exactly on r = 2."""
    far = np.sinh(np.linspace(0, np.arcsinh(1200), 16000))
    x0, y0, x1, y1 = BOUNDS
    for family in (0, 1):
        for c in (np.arange(-240, 240) + 0.5) * CELL:
            falls = abs(c) < 2
            t0 = np.sqrt(4 - c * c) * (1 + 1e-12) if falls else 0.0
            sides = [t0 + far, -(t0 + far)] if falls else [np.r_[-far[:0:-1], far]]
            for t in sides:
                q = sheet.image(*on_sheet(c, t, family))
                near = (q[:, 0] > x0 - PAD) & (q[:, 0] < x1 + PAD) & (q[:, 1] > y0 - PAD) & (q[:, 1] < y1 + PAD)
                for part in split(q, near):
                    yield falls, part


def piece():
    sheet = Sheet(INCL)
    lines = list(rulings(sheet))
    return {"layers": [("rulings that pass", BLACK, [q for f, q in lines if not f]),
                       ("rulings that fall in", RED, [q for f, q in lines if f] + [sheet.horizon()])],
            "bounds": BOUNDS}
