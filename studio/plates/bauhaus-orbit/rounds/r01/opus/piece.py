"""BAUHAUS ORBIT r01 / opus. One closed timelike orbit, taken apart like cut paper: falling legs blue, climbing legs red.

Sheet units are mm (0..267, 0..180). Schwarzschild, M = 1, drawn at S mm per M around the hole centre C."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
from lens import *

W0, H0 = 267.0, 180.0
C = np.array([156.0, 72.0]); S = 8.0            # hole centre, mm per M
E, WIND, PETALS = 0.55, 68, 27                  # eccentricity; WIND turns in PETALS radial periods closes the orbit
PITCH, OPEN = 0.55, 1.6                         # line pitch of the hole and body, and of the lighter solids
BODY_AT, BODY_R = (12.0, np.radians(212)), 6.05 # the body: true radius (M) and direction, disc radius in mm
BAR = 1.0                                       # bar thickness in M


def rate(chi, p):                               # exact geodesic, r = p / (1 + e cos chi): dphi/dchi
    return np.sqrt(p / (p - 6 - 2 * E * np.cos(chi)))


def solve():
    x, w = np.polynomial.legendre.leggauss(400); chi = np.pi * (x + 1) / 2
    f = lambda p: np.pi * (w * rate(chi, p)).sum() - 2 * np.pi * WIND / PETALS
    return brentq(f, 6 + 2 * E + 1e-3, 60)


P = solve(); RP, RA = P / (1 + E), P / (1 - E)
CHI = np.linspace(0, np.pi, 40001)
PHI = np.r_[0, cumulative_simpson(rate(CHI, P), x=CHI)]        # azimuth from pericentre
RR = P / (1 + E * np.cos(CHI))


def at(r, a):
    return C + S * np.column_stack([r * np.cos(a), r * np.sin(a)])


def circ(c, r, a0=0.0, a1=360.0):
    t = np.radians(np.linspace(a0, a1, max(int(np.radians(abs(a1 - a0)) * r / 0.1), 60)))
    return np.asarray(c) + np.column_stack([r * np.cos(t), r * np.sin(t)])


def rings(c, r0, r1, pitch, a0=0.0, a1=360.0):
    """Even concentric rings, the outer one exactly on r1."""
    return [circ(c, r, *((a0, a1) if k % 2 else (a1, a0))) for k, r in enumerate(np.arange(r1, r0 + 1e-6, -pitch))]


def piece():
    dist = lambda q, c: np.hypot(q[:, 0] - c[0], q[:, 1] - c[1])
    frame = lambda q: (q[:, 0] >= 0) & (q[:, 0] <= W0) & (q[:, 1] >= 0) & (q[:, 1] <= H0)
    cx, cy = C; r6 = 6 * S; bot = cy - BAR * S
    lead = np.interp(BODY_AT[0], RR, PHI); step = np.pi / PETALS
    a_in = np.pi / 2 + step * round((BODY_AT[1] + lead - np.pi / 2) / step)   # snapped so blue meets red exactly on the vertical rule
    body = at(np.array([BODY_AT[0]]), np.array([a_in - lead]))[0]
    white = lambda q: frame(q) & (q[:, 0] <= cx) & (q[:, 1] <= bot) & (dist(q, C) >= r6) & (dist(q, body) >= BODY_R)

    blue, red = [], []
    for k in range(PETALS):
        a = a_in + 2 * np.pi * k / PETALS                          # all pericentres of the closed orbit
        inn, out = at(RR[::-1], a - PHI[::-1]), at(RR, a + PHI)
        out_of_disc = lambda q: frame(q) & (dist(q, C) >= r6)
        off_rim = (inn[:, 0] >= cx) | (dist(inn, C) <= RA * S - 0.1)   # a hair inside the drawn rim: no stacked ink
        blue += split(inn, out_of_disc(inn) & off_rim & (inn[:, 1] >= cy))   # falling legs: upper half of the sheet
        red += split(out, out_of_disc(out) & (out[:, 0] >= cx))    # climbing legs: right half
    blue = [q for q in blue if length([q]) > 2]; red = [q for q in red if length([q]) > 2]

    fall, climb = at(RR[::-1], a_in - PHI[::-1]), at(RR, a_in + PHI)   # the body's own round, also shown below the bar and inside 6M
    quarter = lambda q: (q[:, 0] < cx) & (q[:, 1] < cy)
    black = rings(C, 0.4, 2 * S, PITCH) + [circ(C, 3 * S), circ(C, r6)]
    black += rings(C, 3 * S + OPEN / 2, r6 - OPEN, OPEN, 180, 270)
    black += [np.array([[cx - 3 * S, cy], [cx - r6, cy]]), np.array([[cx, cy - 3 * S], [cx, 0]])]
    rim = circ(C, RA * S); black += split(rim, frame(rim) & (rim[:, 0] < cx) & ((rim[:, 1] >= cy) | (rim[:, 1] <= bot)))
    shown = lambda q: white(q) | ((dist(q, C) <= r6) & ~quarter(q))
    blue += split(fall, shown(fall)); red += split(climb, shown(climb))
    black += rings(body, 0.4, BODY_R, PITCH)
    n = round(BAR * S / 0.8)
    for k, y in enumerate(np.linspace(bot, cy, n + 1)):            # bar, each line ends on the 6M circle
        q = np.array([[0, y], [cx - np.sqrt(r6 ** 2 - (cy - y) ** 2), y]]); black.append(q[::-1] if k % 2 else q)
    black += [np.array([[cx, cy + r6], [cx, H0]]), np.array([[cx + r6, cy], [W0, cy]])]
    print(f"p={P:.4f} rp={RP:.3f} ra={RA:.3f} turns/round={WIND / PETALS:.4f} body={body}")
    return {"layers": [("falling in", BLUE, blue), ("climbing out", RED, red), ("hole, body, sheet", BLACK, black)],
            "bounds": (0, 0, W0, H0)}
