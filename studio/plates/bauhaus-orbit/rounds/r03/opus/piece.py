"""BAUHAUS ORBIT r03 / opus. A cloud of dust let go together: one round of a precessing orbit as a bundle of true orbits.

Sheet units are mm (0..267, 0..180). Schwarzschild, M = 1, drawn at S mm per M around the hole centre C.
Every coloured line is its own exact geodesic. All start at apocentre on one spoke at t = 0 and stop at the same
coordinate time, when the middle one reaches its next apocentre. Nothing sets the width of the stream but the orbits."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
from matplotlib.path import Path as MP
from lens import *

W0, H0 = 267.0, 180.0
C = np.array([162.7, 83.0]); S = 8.2            # hole centre, mm per M
E, TURNS = 0.27, 5 / 3                          # middle orbit: eccentricity; turns from apocentre to apocentre
START = np.radians(-47.0)                       # direction of the release spoke
N, DA, DP = 11, 0.36, 0.42                      # lines; half spread of apocentre and pericentre radii, M
SOLID, BODY_R, GRAIN = 0.50, 5.5, 1.1
CHI = np.linspace(-np.pi, 1.6 * np.pi, 52001)   # radial phase: -pi release, 0 pericentre, pi next apocentre


def middle_p():
    x, w = np.polynomial.legendre.leggauss(400); chi = np.pi * (x + 1) / 2
    return brentq(lambda p: np.pi * (w * np.sqrt(p / (p - 6 - 2 * E * np.cos(chi)))).sum() - 2 * np.pi * TURNS, 6 + 2 * E + 1e-3, 60)


def geodesic(rp, ra):
    """r, phi from release, coordinate time from release along CHI."""
    e = (ra - rp) / (ra + rp); p = rp * (1 + e); r = p / (1 + e * np.cos(CHI))
    dphi = np.sqrt(p / (p - 6 - 2 * e * np.cos(CHI)))
    energy = np.sqrt(((p - 2) ** 2 - 4 * e * e) / (p * (p - 3 - e * e))); ell = p / np.sqrt(p - 3 - e * e)
    dt = energy / (1 - 2 / r) * r * r / ell * dphi
    return r, np.r_[0, cumulative_simpson(dphi, x=CHI)], np.r_[0, cumulative_simpson(dt, x=CHI)]


def at(r, a):
    return C + S * np.column_stack([r * np.cos(a), r * np.sin(a)])


def circ(c, r, a0=0.0, a1=360.0):
    t = np.radians(np.linspace(a0, a1, max(int(np.radians(abs(a1 - a0)) * r / 0.05), 60)))
    return np.asarray(c) + np.column_stack([r * np.cos(t), r * np.sin(t)])


def solid(c, r, pitch):
    """Solid disc: dead-even concentric rings, the outer one on r."""
    return [circ(c, q) for q in np.arange(r, 0.3, -pitch)]


def period_radii(r0, r1, n):
    """n + 1 radii from r0 to r1 whose spacing grows as r^1.5, as the period of a circular orbit does (exactly, in t)."""
    v = np.linspace(r0 ** -0.5, r1 ** -0.5, n + 1)
    return v ** -2.0


def word(x, y, h, gap):
    """ORBIT in single-stroke geometric capitals."""
    b = lambda cy, r: np.column_stack([np.r_[0, h * .3 + r * np.sin(np.linspace(0, np.pi, 40)), 0], np.r_[cy + r, cy + r * np.cos(np.linspace(0, np.pi, 40)), cy - r]])
    u, l = b(h * .74, h * .26), b(h * .24, h * .24)
    stem = np.array([[0, 0], [0, h]])
    glyphs = [([circ((h / 2, h / 2), h / 2)], h), ([stem, u, np.array([[h * .28, h * .48], [h * .56, 0]])], h * .56),
              ([stem, u, l], h * .56), ([stem], 0.0), ([np.array([[0, h], [h * .7, h]]), np.array([[h * .35, h], [h * .35, 0]])], h * .7)]
    out = []
    for g, w in glyphs:
        out += [q + [x, y] for q in g]; x += w + gap
    return out


def piece():
    dist = lambda q, c: np.hypot(q[:, 0] - c[0], q[:, 1] - c[1])
    p = middle_p(); rp, ra = p / (1 + E), p / (1 - E)
    orbits = [geodesic(rp + s * DP, ra + s * DA) for s in np.linspace(-1, 1, N)]
    mid = orbits[N // 2]; i_apo = np.searchsorted(CHI, np.pi); tend = mid[2][i_apo]; adv = mid[1][i_apo]
    lines = []
    for r, f, t in orbits:
        k = np.searchsorted(t, tend) + 1
        assert k < len(t)
        lines.append((at(r[:k], START + f[:k]), CHI[:k], f[:k]))
    start, body = lines[N // 2][0][0], lines[N // 2][0][-1]
    # the outgoing stream lies on the incoming one: its own outermost and innermost orbits are the edge
    lo, hi = lines[0], lines[-1]; a, b = lo[1] >= 0.35, hi[1] >= 0.35
    over = MP(np.vstack([lo[0][a], hi[0][b][::-1]]))
    grains = [L[0][-1] for i, L in enumerate(lines) if i != N // 2]
    blue, red, black = [], [], []
    for k, (q, c, f) in enumerate(lines):
        turn = lambda L: L[::-1] if k % 2 else L
        blue += turn([s[::-1] if k % 2 else s for s in split(q, (c <= 0) & (dist(q, start) >= BODY_R) & ~over.contains_points(q))])
        free = (dist(q, body) >= BODY_R) & np.all([dist(q, g) >= GRAIN for g in grains], axis=0)
        red += split(q, (c >= 0) & (c <= np.pi) & free)
        blue += split(q, (c >= np.pi) & free)                 # the quick inner grains have turned and fall again
        if k != N // 2: black += solid(q[-1], GRAIN, 0.36)
    # the hole
    r3, r6 = 3 * S, 6 * S; a0, a1 = np.degrees(START), np.degrees(START + adv) - 360
    black += solid(C, 2 * S, SOLID) + [circ(C, r3)]
    for k, r in enumerate(period_radii(r3, r6, 24)[1:]):
        black.append(circ(C, r, *((a0, a1) if k % 2 else (a1, a0))))
    black.append(circ(C, r6, a1, a0 + 360))
    # apse spokes, hidden only where the stream lies on them
    cover = [MP(np.vstack([lo[0][m], hi[0][n][::-1]])) for m, n in (((lo[1] >= -2.9) & (lo[1] <= .4), (hi[1] >= -2.9) & (hi[1] <= .4)), ((lo[1] >= -.1) & (lo[1] < 2.7), (hi[1] >= -.1) & (hi[1] < 2.7)))]
    for ang, far, rr in ((a0, start, BODY_R), (a1, body, BODY_R)):
        t = np.linspace(r3, dist(far[None], C)[0], 18001); q = C + t[:, None] * [np.cos(np.radians(ang)), np.sin(np.radians(ang))]
        hid = cover[0].contains_points(q) | cover[1].contains_points(q)
        black += split(q, ~hid & (dist(q, far) >= rr))
    black += [circ(start, BODY_R)] + solid(body, BODY_R, SOLID)
    black += word(0, 0, 4.2, 4.2)
    allp = np.vstack(blue + red); g = np.linspace(0.05, adv - 0.8, 6000)
    R = np.array([np.interp(g, f, r) for r, f, t in orbits]); d = np.diff(R, axis=0) * S
    print(f"p={p:.4f} rp={rp:.3f} ra={ra:.3f} spread rp+-{DP} ra+-{DA} t={tend:.1f} adv={np.degrees(adv)-360:.2f} start={start} body={body} "
          f"gap {d.min():.2f}..{d.max():.2f} box={allp.min(0)} {allp.max(0)}")
    return {"layers": [("falling in", BLUE, blue), ("climbing out", RED, red), ("hole and bodies", BLACK, black)],
            "bounds": (0, 0, W0, H0)}
