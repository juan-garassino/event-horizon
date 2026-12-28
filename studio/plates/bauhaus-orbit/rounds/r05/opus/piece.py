"""BAUHAUS ORBIT r05 / opus. One body, one turn later: a precessing orbit as a two-colour ribbon.

Sheet units are mm (0..267, 0..180). Schwarzschild, M = 1, drawn at S mm per M around the hole centre C.
Every coloured line is its own exact geodesic, drawn over one full turn plus 240 degrees, from the open disc to the solid
disc of the same size. All closest approaches lie on one radius, where the pen changes for the whole ribbon. Lines are transparent: only the two
discs hide anything."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
from lens import *

W0, H0 = 267.0, 180.0
C = np.array([160.0, 82.5]); S = 7.9            # hole centre, mm per M
E, TURNS = 0.25, 5 / 3                          # middle orbit: eccentricity; turns from apocentre to apocentre
K = 0.80                                        # pericentre step per apocentre step across the stream
START = np.radians(-47.0)                       # direction of the open disc
N, BODY_R, HALF = 20, 9.5, 8.5                  # lines; radius of the discs, mm; half spread of the apocentres, mm
SOLID, OPEN = 0.50, 1.1875                      # ring pitch of the later and the earlier disc
SWIRL = np.radians(60.0)                        # turn of the infall paths between 6M and 3M
CHI = np.linspace(0, 1.60 * np.pi, 32001)       # radial phase from pericentre; pi is apocentre


def middle_p():
    x, w = np.polynomial.legendre.leggauss(400); chi = np.pi * (x + 1) / 2
    return brentq(lambda p: np.pi * (w * np.sqrt(p / (p - 6 - 2 * E * np.cos(chi)))).sum() - 2 * np.pi * TURNS, 6 + 2 * E + 1e-3, 60)


def geodesic(rp, ra):
    """r and phi from pericentre along CHI, for a bound timelike geodesic."""
    e = (ra - rp) / (ra + rp); p = rp * (1 + e)
    return p / (1 + e * np.cos(CHI)), np.r_[0, cumulative_simpson(np.sqrt(p / (p - 6 - 2 * e * np.cos(CHI))), x=CHI)]


def at(r, a):
    return C + S * np.column_stack([r * np.cos(a), r * np.sin(a)])


def circ(c, r, a0=0.0, a1=2 * np.pi):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.05), 60))
    return np.asarray(c) + np.column_stack([r * np.cos(t), r * np.sin(t)])


def rings(c, r, pitch):
    """A disc of dead-even concentric rings, the outer one on r."""
    return [circ(c, q) for q in np.arange(r, 0.3, -pitch)]


def period_radii(r0, r1, n):
    """n + 1 radii from r0 to r1 whose spacing grows as r^1.5, as the period of a circular orbit does."""
    return np.linspace(r0 ** -0.5, r1 ** -0.5, n + 1) ** -2.0


def infall(sweep):
    """Exact timelike geodesic let go sideways at 6M that reaches 3M after `sweep`: phi as a function of r."""
    s = np.linspace(0, 1, 4001); u = 1 / 6 + s * s / 6; k = 1 / 6
    # u'^2 = 2(u-k)/L^2 - (u^2-k^2) + 2(u^3-k^3) = (u-k) [2/L^2 - (u+k) + 2(u^2+uk+k^2)];  du = 2 s ds / 6, u-k = s^2/6
    phi = lambda L: np.r_[0, cumulative_simpson(2 / np.sqrt(6 * (2 / L ** 2 - (u + k) + 2 * (u * u + u * k + k * k))), x=s)]
    L = brentq(lambda L: phi(L)[-1] - sweep, 0.2, 3.46); f = phi(L)
    print(f"infall: L = {L:.4f} M")
    return lambda r: np.interp(1 / np.asarray(r), u, f)


def light(n, sweep, a):
    """n light rays from 3M inward to the horizon, each turning by `sweep`: one impact parameter, n equal rotations."""
    u = np.linspace(1 / 3, 1 / 2, 2001)
    phi = lambda b: np.r_[0, cumulative_simpson(1 / np.sqrt(1 / b ** 2 - u * u + 2 * u ** 3), x=u)]
    b = brentq(lambda b: phi(b)[-1] - sweep, 0.5, 27 ** 0.5 - 1e-3); f = phi(b)
    print(f"light: b = {b:.4f} M (critical {27 ** 0.5:.4f})")
    return [at(1 / u, f + a + 2 * np.pi * k / n) for k in range(n)]


def word(x, y, h, gap, t=SOLID):
    """ORBIT in geometric capitals: every stroke is three parallel passes at the pitch of the black discs."""
    m, w, T = h * .5, h * .3, (0, t, 2 * t); L = lambda *q: np.array(q, float); half = np.linspace(np.pi / 2, -np.pi / 2, 60)
    def bowl(lo, hi, top=True):                              # outer edge from y = hi round to y = lo, nested inward
        out, c, r = [], (lo + hi) / 2, (hi - lo) / 2
        for k in T:
            arc = np.column_stack([w + (r - k) * np.cos(half), c + (r - k) * np.sin(half)])
            out.append(np.vstack(([[2 * t, hi - k]] if top else []) + [arc, [[2 * t, lo + k]]]))
        return out
    stem = [L((k, 0), (k, h)) for k in T]; right = w + (h - m) / 2 + t / 2
    glyphs = [([circ((h / 2, h / 2), h / 2 - k) for k in T], h),
              (stem + bowl(m - t, h) + [L((w + k * 1.15 - t, m - t), (right + (k - 2 * t) * 1.15, 0)) for k in T], right),
              (stem + bowl(m - t, h) + bowl(0, m + t, top=False), right), (stem, 2 * t),
              ([L((0, h - k), (h * .75, h - k)) for k in T] + [L((h * .375 + k - t, h - 2 * t), (h * .375 + k - t, 0)) for k in T], h * .75)]
    out = []
    for g, width in glyphs:
        out += [q + [x, y] for q in g]; x += width + gap
    return out


def piece():
    dist = lambda q, c: np.hypot(q[:, 0] - c[0], q[:, 1] - c[1])
    p = middle_p(); R = HALF / S; rpm, ram = p / (1 + E), p / (1 - E); rp0, ra0 = rpm - K * R, ram - R
    adv = 2 * np.pi * TURNS; seam = adv / 2; a0, a1 = START, START + adv - 2 * np.pi
    fine = np.linspace(0, adv, 24001); radii = []
    for ra in np.linspace(ra0, ra0 + 2 * R, N):
        r, f = geodesic(rp0 + K * (ra - ra0), ra); radii.append(np.interp(abs(fine - seam), f, r))   # every pericentre lies on the seam
    radii = np.array(radii)
    start, body = at(np.array([(radii[0, 0] + radii[-1, 0]) / 2]), a0)[0], at(np.array([(radii[0, -1] + radii[-1, -1]) / 2]), a1)[0]
    blue, red, black = [], [], []
    for k, r in enumerate(radii):
        q = at(r, START + fine); turn = -1 if k % 2 else 1
        blue += [s[::turn] for s in split(q, (fine <= seam) & (dist(q, start) >= BODY_R))]
        red += [s[::turn] for s in split(q, (fine >= seam) & (dist(q, body) >= BODY_R))]
    # the hole: horizon, light, and the orbits between 3M and 6M, turned bodily by the infall path
    g = infall(SWIRL); ladder = period_radii(3, 6, 21)
    black += rings(C, 2 * S, SOLID) + light(12, np.radians(50), a0 + SWIRL) + [circ(C, 3 * S)]
    for k, r in enumerate(ladder[1:-1]):
        arc = circ(C, r * S, a0 + g(r), a1 + g(r)); black.append(arc[::-1] if k % 2 else arc)
    black.append(circ(C, 6 * S))
    rr = np.linspace(6, 3, 600)
    for a, c in ((a0, start), (a1, body)):                    # disc -> 6M along the apse, then down the infall path
        d = np.array([np.cos(a), np.sin(a)]); far = dist(c[None], C)[0] - BODY_R
        black.append(np.vstack([C + d * far, at(rr, a + g(rr))]))
    mid = radii[:, np.argmin(abs(fine - seam))]
    black.append(at(np.array([mid[0], mid[-1]]), np.full(2, START + seam)))
    black += rings(start, BODY_R, OPEN) + rings(body, BODY_R, SOLID)
    black += word(0, start[1] - 3.5, 7.0, 6.0)
    allp = np.vstack(blue + red); d = np.diff(radii, axis=0) * S
    print(f"p={p:.4f} rp={rpm:.3f} ra={ram:.3f} start={start} body={body} r_body={dist(body[None], C)[0] / S:.3f} "
          f"width at body={(radii[-1, -1] - radii[0, -1]) * S:.2f} gap {d.min():.2f}..{d.max():.2f} box={allp.min(0)} {allp.max(0)}")
    return {"layers": [("before closest approach", BLUE, blue), ("after closest approach", RED, red), ("hole and bodies", BLACK, black)],
            "bounds": (0, 0, W0, H0)}
