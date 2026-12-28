"""ONE LAP, round 14: r13 B with the beaded circles of r07. Four bodies leave one start line together. When the innermost has
closed its lap at 6 M, the others, on orbits whose periods are 2, 4 and 8 times longer, have done 1/2, 1/4 and 1/8.
The arcs are those runs, phi(r) = T r^(-3/2) with T = 2 pi 6^(3/2); the beads are the way still to go: one per 1/48 of
the innermost lap in time, a larger one at every eighth."""
from lens import *
from forms import *

INK = "#1c1c1c"
X0, X1, Y0 = -18.26, 31.24, -15.35                     # hole at 0.382 of the sheet width
MM = (X1 - X0) / 267; Y1 = Y0 + 180 * MM               # one millimetre in M
T = 2 * np.pi * 6 ** 1.5
ORBITS = [6 * 2 ** (2 * k / 3) for k in range(4)]
BODY, GAP, PITCH = 4.2 * MM, 1.3 * MM, 0.56 * MM       # radius of a body; clear paper round it; ring spacing in bodies and hole
phi = lambda r: T * r ** -1.5
P = lambda r, a: np.column_stack([r * np.cos(a), r * np.sin(a)])
ends = [P(r, np.array([phi(r)]))[0] for r in ORBITS]
disc = lambda c, R: [np.array(c) + P(q, np.linspace(0, 2 * np.pi, 400)) for q in np.arange(R, 0.2 * MM, -PITCH)]
GLYPH = {"O": [[(0, 0), (0, 1), (.7, 1), (.7, 0), (0, 0)]], "N": [[(0, 0), (0, 1), (.7, 0), (.7, 1)]],
         "E": [[(.62, 0), (0, 0), (0, 1), (.62, 1)], [(0, .52), (.5, .52)]], "L": [[(0, 1), (0, 0), (.62, 0)]],
         "A": [[(0, 0), (.38, 1), (.76, 0)], [(.13, .34), (.63, .34)]], "P": [[(0, 0), (0, 1), (.65, 1), (.65, .45), (0, .45)]]}


def clear(q):
    """Lines stop on a clear ring round each body."""
    q = densify(q, 0.05 * MM); k = np.ones(len(q), bool)
    for c in ends: k &= np.hypot(*(q - c).T) > BODY + GAP
    return [s for s in split(q, k) if length([s]) > 2 * MM]


def piece():
    ink = disc((0, 0), 2.0)
    for r, c in zip(ORBITS, ends): ink += clear(P(r, np.linspace(0, phi(r), 1500))) + disc(c, BODY)
    ink += clear(np.array([[6.0, 0.0], [24.0, 0.0]]))
    for j, r in enumerate(ORBITS[1:3], 1):                 # the outermost orbit would leave the sheet
        for i in range(49, 48 * 2 ** j):
            c = P(r, np.array([2 * np.pi * i / (48 * 2 ** j)]))[0]
            if min(np.hypot(*(c - e)) for e in ends) < BODY + GAP + 0.4 * MM: continue
            ink += [c + P(q * MM, np.linspace(0, 2 * np.pi, 60)) for q in ((1.10, 0.66, 0.27) if i % 6 == 0 else (0.40, 0.18))]
    h = 3.4 * MM; step = (24 - ORBITS[2] - .65 * h) / 6
    ink += [np.array(g) * h + [ORBITS[2] + i * step, Y0 + 0.3 * MM] for i, c in enumerate("ONE LAP") if c != " " for g in GLYPH[c]]
    return {"layers": [("hole, orbits, bodies", INK, ink)], "bounds": (X0, Y0, X1, Y1)}
