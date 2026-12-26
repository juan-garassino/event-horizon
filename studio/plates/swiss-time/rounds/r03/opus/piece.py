"""SWISS TIME, round 3: a clock face round a black hole.

World units are millimetres on the 267 x 180 sheet (origin bottom left, y up). Module 22.5 mm = 2M.
Every black arc is one clock at rest at its own radius r. All start at twelve. While a far-away clock makes one
full turn, the clock at r turns 2 pi (1 - 2M/r)^(1/2); the arc simply stops there. The stops make the red curve.
Arc spacing goes as 1 / (1 - 2M/r): ink per mm is the light power a far observer receives from each clock.
"""
import numpy as np
from lens import *
from forms import *

WW, HH = 267.0, 180.0
M = 11.25
RH = 2 * M
C = np.array([177.0, 90.0])                          # big dial, tangent to the top, right and bottom margins
S, RS = np.array([22.5, 22.5]), 22.5                 # far clock, tangent to the left and bottom margins
MARKS = np.array([2, 3, 4, 6, 8]) * M                # horizon, photon sphere, marginally bound, last stable orbit, sheet
PITCH0 = 0.48                                        # arc spacing for a clock with no slowing
RING = 2.8                                           # white ring just outside each marked radius
GAP = 1.2                                            # white spoke between hours
PEN = 0.5                                            # spacing of pen lines in solid red
NBAR = 5                                             # pen lines in a red hand
CLEAR = 0.7                                          # white between black ends and red


rate = lambda r: np.sqrt(np.maximum(1 - RH / r, 0))
power = lambda r: r - RH * np.log(r)                 # integral of (1 - 2M/r) dr


def polar(c, r, phi):
    """phi clockwise from twelve."""
    return np.column_stack([c[0] + r * np.sin(phi), c[1] + r * np.cos(phi)])


def arc(c, r, a, b, flip=False):
    p = polar(c, r, np.linspace(a, b, max(int(r * (b - a) / 0.4), 3)))
    return p[::-1] if flip else p


def radii(r0, r1):
    """Radii between r0 and r1, both included, spaced as 1 / (1 - 2M/r)."""
    n = max(round((power(r1) - power(r0)) / PITCH0), 1)
    g = np.linspace(r0, r1, 4001)
    return np.interp(np.linspace(power(r0), power(r1), n + 1), power(g), g)


R_CURVE = np.r_[RH + np.geomspace(1e-7, 1, 6000) * (MARKS[-1] - RH)]
CURVE = polar(C, R_CURVE, 2 * np.pi * rate(R_CURVE))
_t = np.gradient(CURVE, axis=0); _t /= np.hypot(*_t.T)[:, None]
NORMAL = np.column_stack([_t[:, 1], -_t[:, 0]])      # right of travel outward along the curve: into the lost time


TREE = cKDTree(CURVE)


def clear_angle(r, gap, side):
    """Angle nearest the clock's true turn 2 pi rate(r) that is `gap` mm (measured square) off the curve:
    side -1 before it (where the black arc stops), +1 after it (where the lost time starts)."""
    phi = 2 * np.pi * rate(r) + side * np.linspace(0, 1.2, 24001)
    return phi[np.argmax(TREE.query(polar(C, r, phi))[0] >= gap)]


def hours(c, r, end, k):
    """The arc of one clock, opened by a white spoke at each hour."""
    out, edges = [], np.r_[np.arange(0, end, np.pi / 6), end]
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        a = a + (CLEAR if i == 0 else GAP / 2) / r
        b = b - (0 if i == len(edges) - 2 else GAP / 2) / r
        if r * (b - a) > 1.2: out.append((i, k, arc(c, r, a, b, k % 2)))
    return out


def bar(c, r0, r1, lines=NBAR):
    """The hand at twelve: solid, right edge exactly on phi = 0."""
    out = []
    for k in range(lines):
        x = c[0] - PEN * k
        y0 = c[1] + (np.sqrt(r0 ** 2 - (PEN * k) ** 2)); y1 = c[1] + np.sqrt(r1 ** 2 - (PEN * k) ** 2)
        out.append(np.array([[x, y0], [x, y1]])[:: -1 if k % 2 else 1])
    return out


def spiral_hand():
    """The curve of all the stops, thickened towards the lost time. Each pen line starts where it clears the horizon."""
    out = []
    for k in range(NBAR):
        p = CURVE + NORMAL * PEN * k; r = np.hypot(*(p - C).T)
        i = np.flatnonzero(r < RH + PEN)[-1] + 1
        q = p[i:]; q = q[np.hypot(*(q - C).T) <= MARKS[-1]]
        if k == 0: q = np.vstack([q, CURVE[-1:]])
        out.append(q[::-1] if k % 2 else q)
    return out


def piece():
    cells, thin, red = [], [], []
    for m, (r0, r1) in enumerate(zip(MARKS[:-1], MARKS[1:])):
        rr = radii(r0 if m == 0 else r0 + RING, r1)
        if m == 0: rr = rr[1:]                       # the horizon itself belongs to the red disc
        got = [s for k, r in enumerate(rr) for s in hours(C, r, clear_angle(r, CLEAR, -1), k)]
        cells += [s[2] for s in sorted(got, key=lambda s: s[:2])]
        print(f"r={r1/M:.0f}M turn={360*rate(r1):.1f} hours={12*rate(r1):.2f} arcs={len(rr)} pitch {rr[1]-rr[0]:.2f}->{rr[-1]-rr[-2]:.2f}")
        a = clear_angle(r1, (NBAR - 1) * PEN + 0.3, 1); b = 2 * np.pi - np.arcsin((NBAR - 1) * PEN / r1)
        thin.append(arc(C, r1, a, b))                # the time this clock has lost
        for h in np.arange(1, 12) * np.pi / 6:       # and the hours in it
            if a + 2 / r1 < h: thin.append(np.vstack([polar(C, r1, [h]), polar(C, r1 - 2.8, [h])]))
    n = round((RS - RS / 3) / PITCH0)
    far = [s for k, r in enumerate(np.linspace(RS / 3, RS, n + 1)) for s in hours(S, r, 2 * np.pi - (2 * PEN + CLEAR) / r, k)]
    cells += [s[2] for s in sorted(far, key=lambda s: s[:2])]
    u = np.linspace(0, 2 * np.pi, 241)
    red += [polar(C, RH * k / 45, u + 2.39996 * k) for k in range(1, 46)]
    red += spiral_hand() + bar(C, RH + CLEAR, MARKS[-1]) + bar(S, RS / 3, RS, 3)
    return {"layers": [("clocks", BLACK, cells + thin), ("horizon and hands", RED, red)], "bounds": (0, 0, WW, HH)}
