"""The Fall, round 2 (opus): the fall really falls. The chart of round 1 is turned rigidly so the fall axis descends
across the sheet, and the sheet is a window cut out of the whole sky (ahead, sideways and behind).

Along the axis: L mm per e-fold of r; the axis crosses the left frame at r = R0, Y0 mm above the bottom frame.
Across the axis: signed solid angle, UNIT * (1 - cos psi) mm to either side. A rotation keeps lengths, so equal widths
    across the axis are equal areas of the faller's sky everywhere, out to straight back (psi = 180).
Black: first images of N equal-area rings of the true sky, cos sigma = 1 - 2k/N. Red: second images of the stars at
sigma = 180 (the lip) and sigma = 20. No line has an end of its own: all are computed from 900M to 0.12M and cut by the frame.
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import Fall
from lens import BLACK, RED, densify

TILT, R0, L, UNIT, Y0, N = np.radians(21), 25.0, 72.0, 118.0, 146.0, 36
RED_SIGMA = np.radians([180, 20])
PW, PH = 267.0, 180.0


def window(q):
    """The part of a line inside the frame (each line crosses the sheet at most once), or None."""
    q = densify(q, 0.1)
    q = q[(q[:, 0] >= 0) & (q[:, 0] <= PW) & (q[:, 1] >= 0) & (q[:, 1] <= PH)]
    return q if len(q) > 10 else None


def piece():
    r = np.geomspace(900, 0.12, 420); F = Fall(r)
    s = L * np.log(R0 / r); along, up = np.array([np.cos(TILT), -np.sin(TILT)]), np.array([np.sin(TILT), np.cos(TILT)])

    def line(sigma, order, side):
        h = side * UNIT * (1 - np.cos(F.track(sigma, order)))
        return window(np.array([0, Y0]) + s[:, None] * along + h[:, None] * up)

    sky = np.arccos(1 - 2 * np.arange(N + 1) / N)
    black = [line(a, 0, 1) for a in sky[::-1]] + [line(a, 0, -1) for a in sky]           # top corner to bottom corner
    red = [line(a, 1, 1) for a in RED_SIGMA[::-1]] + [line(a, 1, -1) for a in RED_SIGMA]
    weave = lambda qs: [q[::-1] if i % 2 else q for i, q in enumerate(q for q in qs if q is not None)]
    return {"layers": [("first images", BLACK, weave(black)), ("second images", RED, weave(red))], "bounds": (0, 0, PW, PH)}
