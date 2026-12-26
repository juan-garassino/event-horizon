"""ISOREDSHIFT r08 / opus-a: "Edge". The opaque disk seen exactly edge-on, the head rolled. Every ray above the disk line meets
the TOP of the disk straight behind the hole (phi = pi), every ray below it meets the UNDERSIDE at the same distance:
direct and ghost image become the two halves of one field and join without a seam. Along each ray r = r(b), so a
level of 1+z is known exactly: x = (Z sqrt(1 - 3/r) - 1) r^1.5, no contouring, no smoothing, no joining."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from field import Rays

WIDE, CX, CY, ROLL = 27.0, 0.40, 0.455, 17.0        # window (M), hole position (fractions), roll of the view (deg)
HIGH = WIDE * 180 / 267; K = 267 / WIDE                 # K: mm per M
WIN = (-CX * WIDE, -CY * HIGH, (1 - CX) * WIDE, (1 - CY) * HIGH)
DS, HS = 0.0037, 0.05                                   # ladder s_k = DS sinh(k HS) / HS in ln(1+z), same for both pens
CLOCK, PEN = 0.012, 0.54                                # step of the clock rate between black rings; least ring gap, mm
LAT = 4.5                                               # step of latitude on the horizon, degrees


def lens_law(rays):
    b = np.linspace(4, 45, 400000); r = 1 / rays(b, np.full(b.shape, np.pi))[0]
    return b, r


def level(s, B, R):
    """The whole contour ln(1+z) = s over r >= 6, one stroke per connected line."""
    x = (np.exp(s) * np.sqrt(1 - 3 / R) - 1) * R ** 1.5; out = []
    for a, e in runs(np.abs(x) <= B):
        if e - a < 3: continue
        up = np.column_stack([x[a:e], np.sqrt(np.maximum(B[a:e] ** 2 - x[a:e] ** 2, 0))])
        lo, hi = a > 0, e < len(B)                       # does this end cross the disk line (y = 0)?
        if lo: up = np.vstack([[np.sign(x[a]) * B[a], 0], up])
        if hi: up = np.vstack([up, [np.sign(x[e - 1]) * B[e - 1], 0]])
        dn = up * [1, -1]
        if lo and hi: out.append(np.vstack([up, dn[::-1]]))
        elif hi: out.append(np.vstack([up, dn[::-1]]))
        elif lo: out.append(np.vstack([up[::-1], dn]))
        else: out += [up, dn]
    return out


def ring(b):
    t = np.linspace(0, 2 * np.pi, 721); return b * np.column_stack([np.cos(t), np.sin(t)])


def horizon(rays, bh):
    """Latitudes of the horizon sphere above and below the disk plane, where each swallowed ray lands: a ray of impact
    parameter b turns by phi(b) (0 facing us, pi at the rim), so sin(lat) = sin(phi) y / b. Closed, exact curves."""
    bb = rays.b[rays.b < bh]; U = rays.U[rays.b < bh]; j = np.argmax(U >= 0.5, axis=1); i = np.arange(len(bb))
    phi = (j - 1 + (0.5 - U[i, j - 1]) / (U[i, j] - U[i, j - 1])) * rays.h
    out = []
    for lat in np.radians(np.arange(LAT, 90, LAT)):
        p = np.pi / 2 - (np.pi / 2 - lat) * np.cos(np.linspace(0, np.pi, 600))      # from tip to tip of the loop
        c = np.clip(np.sin(lat) / np.sin(p), 0, 1); d = np.interp(p, np.r_[0, phi, np.pi], np.r_[0, bb, bh])
        half = np.column_stack([d * np.sqrt(1 - c * c), d * c])
        loop = np.vstack([half, half[::-1] * [-1, 1], half[:1]]); out += [loop, loop * [1, -1]]
    return out


def piece():
    rays = Rays(); b, r = lens_law(rays); b6, bh = np.interp(6, r, b), np.interp(2, r, b)
    B = b6 + (44 - b6) * np.linspace(0, 1, 9000) ** 2; R = np.interp(B, b, r); R[0] = 6.0
    s = DS * np.sinh(np.arange(1, 200) * HS) / HS
    red = [q for v in s[s < 0.8] for q in level(v, B, R)]
    blue = [q for v in s[s < 0.8] for q in level(-v, B, R)]
    # black: no shift; the last stable orbit; inside it one ring per CLOCK that a hovering clock runs slower
    black = level(0.0, B, R) + [ring(b6)]
    rates = np.arange(np.sqrt(2 / 3), 0, -CLOCK); q = np.interp(2 / (1 - rates ** 2), r, b)
    n = int(np.argmax(-np.diff(q) * K < PEN))               # from here on the clock ticks are finer than the pen ...
    q = np.r_[q[1:n + 1], np.linspace(q[n], bh, int((q[n] - bh) * K / PEN) + 1)[1:]]          # ... so the rings just fill
    black += [ring(v) for v in q]
    black += horizon(rays, bh)
    black.append(np.array([[-60.0, 0], [60, 0]]))
    t = np.radians(ROLL); M = np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])
    f = lambda qs: [q @ M for q in qs]
    return {"layers": [("blueshift", BLUE, f(blue)), ("redshift", RED, f(red)),
                       ("no shift, disk edge, fall, horizon", BLACK, f(black))], "bounds": WIN}
