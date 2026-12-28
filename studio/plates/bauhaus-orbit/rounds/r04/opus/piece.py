"""BAUHAUS ORBIT r04 / opus. One turn of a precessing orbit, from the white ring to the black disc.

Sheet units are mm (0..267, 0..180). Schwarzschild, M = 1, drawn at S mm per M around the hole centre C.
A stream of dust is let go at apocentre across the width of the white ring. Every coloured line is its own exact
geodesic, drawn over the same angle: one full turn plus 240 degrees, from one black spoke to the other. The middle
orbit is then exactly back at apocentre, under the black disc, which sits on the middle of the arriving stream. Blue before closest approach, red after."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
from matplotlib.path import Path as MP
from lens import *

W0, H0 = 267.0, 180.0
C = np.array([165.0, 81.5]); S = 8.15           # hole centre, mm per M
E, TURNS = 0.21, 5 / 3                          # middle orbit: eccentricity; turns from apocentre to apocentre
K = 0.65                                        # pericentre step per apocentre step across the stream
START = np.radians(-47.0)                       # direction of the release spoke
N, BODY_R, HALF = 17, 8.0, 7.5                  # lines; radius of ring and disc, mm; half width of the stream at release, mm
SOLID = 0.50
CHI = np.linspace(-np.pi, 1.60 * np.pi, 48001)  # radial phase: -pi release, 0 pericentre, pi next apocentre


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
    return np.linspace(r0 ** -0.5, r1 ** -0.5, n + 1) ** -2.0


def last_light(n=6, sweep=2 * np.pi / 3):
    """n light rays that leave the 3M circle inward and cross the horizon a third of a turn later: exact null geodesics,
    (du/dphi)^2 = 1/b^2 - u^2 + 2u^3, with the one impact parameter b that gives this sweep."""
    s = np.linspace(0, 1, 4001); u = 1 / 3 + s * s / 6                   # crowded at the slow start
    phi = lambda b: np.r_[0, cumulative_simpson((s / 3) / np.sqrt(1 / b ** 2 - u * u + 2 * u ** 3), x=s)]
    b = brentq(lambda b: phi(b)[-1] - sweep, 1.0, 27 ** 0.5 - 1e-6); f = phi(b)
    print(f"last light: b = {b:.4f} M (critical {27 ** 0.5:.4f})")
    return [at(1 / u, f + START + 2 * np.pi * k / n) for k in range(n)]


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
    p = middle_p(); R = HALF / S; rpm, ram = p / (1 + E), p / (1 - E); rp0, ra0 = rpm - K * R, ram - R
    orbits = [geodesic(rp0 + K * (ra - ra0), ra) for ra in np.linspace(ra0, ra0 + 2 * R, N)]
    adv = 2 * np.pi * TURNS; a0, a1 = np.degrees(START), np.degrees(START + adv) - 360
    lines = []
    for r, f, t in orbits:
        n = np.searchsorted(f, adv, side="right"); lines.append((at(r[:n], START + f[:n]), CHI[:n], f[:n], r[:n]))
    start = at(np.array([ra0 + R]), START)[0]
    ends = lines[0][3][-1], lines[-1][3][-1]; far = np.mean(ends); body = at(np.array([far]), START + adv)[0]
    lo, hi = lines[0], lines[-1]
    band = lambda f0, f1: MP(np.vstack([lo[0][(lo[2] >= f0) & (lo[2] <= f1)], hi[0][(hi[2] >= f0) & (hi[2] <= f1)][::-1]]))
    over = band(adv - 2 * np.pi, adv)                    # the last full turn of the stream lies on its first part
    blue, red, black = [], [], []
    for k, (q, c, f, r) in enumerate(lines):
        turn = (lambda L: [s[::-1] for s in L][::-1]) if k % 2 else (lambda L: L)
        under = (f < adv - 2 * np.pi) & over.contains_points(q)
        blue += turn(split(q, (c <= 0) & (dist(q, start) >= BODY_R) & ~under))
        red += turn(split(q, (c >= 0) & (dist(q, body) >= BODY_R)))
    # the hole
    r3, r6 = 3 * S, 6 * S
    black += solid(C, 2 * S, SOLID) + last_light() + [circ(C, r3)]
    for k, r in enumerate(period_radii(r3, r6, 24)[1:]):
        black.append(circ(C, r, *((a0, a1) if k % 2 else (a1, a0))))
    black.append(circ(C, r6, a1, a0 + 360))
    # apse spokes, hidden only where the stream lies on them
    cover = [band(0.05, 2.5), band(2.5, 5.5), band(5.0, 8.0), band(7.5, adv)]
    for ang, end in ((a0, S * ram - BODY_R), (a1, S * far - BODY_R)):
        s = np.linspace(r3, end, 18001); q = C + s[:, None] * [np.cos(np.radians(ang)), np.sin(np.radians(ang))]
        black += split(q, ~np.any([m.contains_points(q) for m in cover], axis=0))
    black += [circ(start, BODY_R)] + solid(body, BODY_R, SOLID)
    black += word(0, start[1] - 2.1, 4.2, 4.2)
    allp = np.vstack(blue + red); g = np.linspace(0.05, adv, 6000)
    d = np.diff(np.array([np.interp(g, f, r) for r, f, t in orbits]), axis=0) * S
    print(f"p={p:.4f} rp={rp0:.3f}..{orbits[-1][0].min():.3f} mid {rpm:.4f} {ram:.4f} ra={ra0:.3f}..{ra0+2*R:.3f} adv={np.degrees(adv)-360:.2f} start={start} body={body} r_body={far:.3f} "
          f"ends={ends} chi_end={np.degrees(lines[-1][1][-1]):.1f} gap {d.min():.2f}..{d.max():.2f} box={allp.min(0)} {allp.max(0)}")
    return {"layers": [("before closest approach", BLUE, blue), ("after closest approach", RED, red), ("hole and bodies", BLACK, black)],
            "bounds": (0, 0, W0, H0)}
