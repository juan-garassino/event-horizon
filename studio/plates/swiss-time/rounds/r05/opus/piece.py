"""SWISS TIME, round 5: one dial, one start line, one bent hand. Everything is measured from the hub on a 30 degree grid.

World units are millimetres on the 267 x 180 sheet, origin bottom left; 1M = 11.25 mm, so the dial (8M) fills the height.
phi runs clockwise from the start line, which points to ten o'clock. While a far clock makes a full turn, a clock at rest at
r turns 360 sqrt(1 - 2M/r) degrees, so all clocks together stand on r = 2M / (1 - (phi/360)^2).
No masks: every black line is one clock, solved to begin at the start line and end at the hand.
"""
import numpy as np
from lens import *
from forms import *

WW, HH, M, TAU = 267.0, 180.0, 11.25, 2 * np.pi
HUB = np.array([WW - 8 * M, 8 * M])          # the 8M rim touches the top, right and bottom margins
START = np.pi / 6                            # start line: 30 degrees above nine o'clock
FAR = WW - 8 * M                             # 15.73M, touches the left margin; both red arms and the far ring end on this circle
P_RED, N = 0.5, 7                            # red pitch; lines in each arm
W_ARM, GAP = P_RED * (N - 1), 1.3            # arm width, and the one white joint used everywhere
FINE = 0.52                                  # pitch of a far clock; opens as 1/sqrt(1 - 2M/r), like its light
BANDS = [(3.0, 4.0), (4.5, 6.0), (6.5, 8.0)]
RING_FAR = (FAR / M - 3, FAR / M)

polar = lambda r, phi: np.column_stack([HUB[0] - r * np.cos(phi + START), HUB[1] + r * np.sin(phi + START)])
rate = lambda r: np.sqrt(1 - 2 * M / r)


def offset_curve(d, begin=0.0):
    """The curve of clocks moved a distance d to the side of elapsed time, as (r, phi), r increasing."""
    phi = np.linspace(begin, 0.97, 30000) * TAU
    r = 2 * M / (1 - (phi / TAU) ** 2)
    x, y = r * np.cos(phi), r * np.sin(phi)
    tx, ty = np.gradient(x), np.gradient(y); n = np.hypot(tx, ty)
    x, y = x + d * ty / n, y - d * tx / n    # outward normal
    return np.hypot(x, y), np.unwrap(np.arctan2(y, x))


def arc(r, a, b):
    return polar(np.full(max(int(r * (b - a) / 0.2), 3), r), np.linspace(a, b, max(int(r * (b - a) / 0.2), 3)))


def radii(r0, r1):
    """Clocks from r0 to r1, both included, spaced FINE / rate(r)."""
    q = np.linspace(r0, r1, 4000)
    c = np.r_[0, np.cumsum(np.diff(q) * rate((q[1:] + q[:-1]) / 2) / FINE)]
    return np.interp(np.linspace(0, c[-1], int(round(c[-1])) + 1), c, q)


END_R, END_PHI = offset_curve(W_ARM + GAP)


def ring(r0, r1, first=0, merge=11):
    """Hours of one ring. The last joint is left out when it would cut off a scrap, so the final block ends on the hand."""
    rs = radii(r0 * M, r1 * M); out = []
    stop = np.interp(rs, END_R, END_PHI)
    joints = [k for k in range(first, 12) if np.degrees(stop[0]) - 30 * k > merge]
    for j, k in enumerate(joints):
        for i, r in enumerate(rs):
            a = k * TAU / 12 + np.arcsin(((W_ARM / 2 + GAP) if k == 0 else GAP / 2) / r)
            b = stop[i] if j == len(joints) - 1 else (k + 1) * TAU / 12 - np.arcsin(GAP / 2 / r)
            out.append(arc(r, a, b)[::-1 if i % 2 else 1])
    print(f"ring {r0:.2f}-{r1:.2f}M: {len(rs)} clocks, drawn stop {np.degrees(stop[0]):.0f}-{np.degrees(stop[-1]):.0f}, true stop {360*rate(r0*M):.0f}-{360*rate(r1*M):.0f} deg, joints {len(joints)}")
    return out


def disc():
    """The horizon: even circles of r, a full rim at 2M; the seams are scattered."""
    out = []
    n = 45
    for k in range(2, n + 1):
        a = k * 2.399963; out.append(arc(2 * M * k / n, a, a + TAU))
    return out


def arms():
    """Start line and hand as N unbroken lines. Line k runs down the start bar, turns a corner onto the horizon, follows it
    and peels off as the hand. Line 0 lies on the horizon and is the exact curve; the others are its parallels outside it.
    At the far circle, lines k and N-1-k close on each other, so the figure is nested loops round one middle line."""
    s = []
    for k in range(N):
        h = k * P_RED - W_ARM / 2; ro = FAR - min(k, N - 1 - k) * P_RED
        r, phi = offset_curve(k * P_RED, -0.03)
        first = np.argmax(r * np.sin(phi) >= h); last = np.argmax((phi > 1) & (r >= ro))
        x = np.linspace(np.sqrt(ro ** 2 - h ** 2), r[first] * np.cos(phi[first]), 600)
        s.append(np.vstack([polar(np.hypot(x, h), np.arctan2(h, x)), polar(r[first:last], phi[first:last]),
                            polar(np.array([ro]), np.array([np.interp(ro, r[last - 5:last + 5], phi[last - 5:last + 5])]))]))
    return [np.vstack([s[k], s[N - 1 - k][::-1], s[k][:1]]) for k in range(N // 2)] + [s[N // 2]]


def piece():
    black = [q for b in BANDS for q in ring(*b)] + ring(*RING_FAR, first=10)
    return {"layers": [("clocks", BLACK, black), ("horizon, start, hand", RED, disc() + arms())], "bounds": (0, 0, WW, HH)}
