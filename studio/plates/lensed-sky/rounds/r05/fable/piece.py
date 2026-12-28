"""Lensed sky, r05 fable: the porthole, seen with the head turned.

Observer static at RO, back to the hole. The camera is NOT aimed straight away from the hole: it is turned by
GAMMA toward one side of the window, and the page is the stereographic view about that direction. It is still
a stereographic projection of the observer's own sky, so an unlensed sky circle is still a true circle, and the
shadow edge and the Einstein ring are still exact circles; they are just no longer drawn concentric, because the
near rim of the window is seen larger than the far rim. Every stroke is the exact image (physics.Sky.image) of
a full sky circle; the circles are one family (parallels about one axis), uniform in degrees on the sky. Both
poles of that family lie inside the window, so every stroke on the plate is a closed curve; nothing is masked.
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE

RO = 8.0                          # observer radius (M): shadow half-angle 34.2 deg, so the window is 145.8 deg
TILT, PAGE = 60.0, 20.0           # grid axis: angle from the point behind the hole, and its page direction (deg)
GAMMA, TURN = 16.0, 200.0         # camera turned GAMMA deg off the straight-away direction, toward page direction TURN
RADIUS, CX, CY = 89.5, 105.0, 105.0   # window circle on the sheet, mm
LAT = np.arange(5, 180, 10)       # black parallels, every 10 deg on the sky; none within 5 deg of TILT or 180 - TILT
SECOND = LAT[1::2]                # second image: every other one (15, 35, ... 175), a uniform 20 deg step
TRACE = 55                        # the one parallel drawn blue in both images


def turned(theta, psi):
    """Stereographic view about a direction GAMMA away from the anti-hole direction (GAMMA = 0 is physics.stereo_out)."""
    o = stereo_out(theta, psi); z = o[:, 0] + 1j * o[:, 1]          # complex stereographic coordinate
    t = 2 * np.tan(np.radians(GAMMA) / 2) * np.exp(1j * np.radians(TURN))   # where the new centre sits in the old view
    w = (z - t) / (1 + np.conj(t) * z / 4)                          # rotation of the sphere = Moebius map of the plane
    return np.column_stack([w.real, w.imag])


def window(sky):
    """Bounds for lens.finish: the shadow edge (a true circle) drawn at RADIUS mm, centred on (CX, CY) mm."""
    e = turned(np.full(3, sky.shadow), np.radians([0.0, 120.0, 240.0])); z = e[:, 0] + 1j * e[:, 1]
    a, b, c = z; w = (c - a) / (b - a); c0 = a + (b - a) * (w - abs(w) ** 2) / (2j * w.imag); r = abs(a - c0)
    s = RADIUS / r
    return (c0.real - (CX - 15) / s, c0.imag - (195 - CY) / s, c0.real + (282 - CX) / s, c0.imag + (CY - 15) / s)


def piece():
    sky = Sky(RO); ax = axis(TILT, PAGE); box = window(sky)
    lat = np.asarray(LAT); img = lambda v, k: turned(*sky.image(v, k))
    assert min(abs(lat - TILT).min(), abs(lat - (180 - TILT)).min()) >= 2 and TRACE in SECOND
    edge = turned(np.full(4001, sky.shadow), np.linspace(0, 2 * np.pi, 4001))
    first = [img(circle(ax, d), 0) for d in lat if d != TRACE]
    second = [img(circle(ax, d), 1) for d in SECOND if d != TRACE]
    blue = [img(circle(ax, TRACE), 0), img(circle(ax, TRACE), 1)]
    layers = [("shadow", BLACK, [edge]), ("first image", BLACK, first),
              ("second image", RED, second), ("traced parallel", BLUE, blue)]
    return {"layers": [(l, c, on_page(q, box)) for l, c, q in layers], "bounds": box}
