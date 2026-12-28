"""BAUHAUS ORBIT r06 / opus. One body, one turn later: a precessing orbit as a two-colour ribbon.

Sheet units are mm (0..267, 0..180). Schwarzschild, M = 1, drawn at S mm per M around the hole centre C.
Every coloured line is its own exact geodesic, drawn over one full turn plus 240 degrees, from the open disc to the solid
disc of the same size. All closest approaches lie on one radius, where the pen changes for the whole ribbon. Lines are transparent: only the two
discs hide anything. Inside, forty equal infall geodesics run whole from the 6M circle to the horizon."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
from lens import *
from forms import *

W0, H0 = 267.0, 180.0
C = np.array([159.0, 85.0]); S = 7.8           # hole centre, mm per M
E, TURNS = 0.25, 5 / 3                          # middle orbit: eccentricity; turns from apocentre to apocentre
K = 0.80                                        # pericentre step per apocentre step across the stream
START = np.radians(-47.0)                       # direction of the open disc
N, BODY_R, HALF = 17, 13.0, 6.8                 # lines; radius of the discs, mm; half spread of the apocentres, mm
SOLID, LATE, OPEN = 0.50, 0.80, 1.30                     # ring pitch of the later and the earlier disc
FALL, ADVANCE = 40, np.radians(240.0)            # infall lines; each turns by the orbit's own advance from 6M to 3M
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


def plunge(n, sweep, r0):
    """n equal rotations of one exact timelike geodesic, let go sideways at r0 > 6M. Drawn whole from the 6M circle, which it
    already crosses at a clear angle, to the horizon; it turns by `sweep` between 6M and 3M."""
    k = 1 / r0; s = np.linspace(0, 1, 20001); u = k + (0.5 - k) * s * s
    # u'^2 = (u-k) G(u),  G = 2/L^2 - (u+k) + 2(u^2+uk+k^2);  u-k = (1/2-k) s^2
    G = lambda L: 2 / L ** 2 - (u + k) + 2 * (u * u + u * k + k * k)
    phi = lambda L: np.r_[0, cumulative_simpson(2 * np.sqrt(0.5 - k) / np.sqrt(G(L)), x=s)]
    turn = lambda L: np.diff(np.interp([1 / 6, 1 / 3], u, phi(L)))[0]
    top = brentq(lambda L: G(L).min(), 1, 3.9)               # above this L the centrifugal barrier turns it back
    L = brentq(lambda L: turn(L) - sweep, 1, top - 1e-9); f = phi(L)
    v = np.linspace(1 / 6, 0.5, 4001); f = np.interp(v, u, f); f = f - f[0]; r = 1 / v
    print(f"plunge from {r0:.4f} M: L = {L:.4f} M, turn 6M-3M {np.degrees(np.interp(1 / 3, v, f)):.1f}, 6M-2M {np.degrees(f[-1]):.1f}, "
          f"angle at 6M {np.degrees(np.arctan2(r[0] - r[9], 6 * f[9])):.1f}")
    return [at(r, f + START + 2 * np.pi * m / n)[::-1 if m % 2 else 1] for m in range(n)]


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
    # the hole, and matter falling into it from the last stable orbit
    black += rings(C, 2 * S, SOLID) + plunge(FALL, ADVANCE, rpm) + [circ(C, 6 * S)]
    mid = radii[:, np.argmin(abs(fine - seam))]
    d = np.array([np.cos(START + seam), np.sin(START + seam)]); side = np.array([-d[1], d[0]])
    for k in (-1, 0, 1):                                     # the bar of closest approach: three passes, a little proud
        ends = C + d * np.array([[mid[0] * S - 1.5], [mid[-1] * S + 1.5]]) + side * k * SOLID; black.append(ends[::-1] if k else ends)
    black += rings(start, BODY_R, OPEN) + rings(body, BODY_R, LATE)
    black += word(0, start[1] - 4.5, 9.0, 6.5)
    allp = np.vstack(blue + red); d = np.diff(radii, axis=0) * S
    print(f"p={p:.4f} rp={rpm:.3f} ra={ram:.3f} start={start} body={body} r_body={dist(body[None], C)[0] / S:.3f} "
          f"width at body={(radii[-1, -1] - radii[0, -1]) * S:.2f} gap {d.min():.2f}..{d.max():.2f} box={allp.min(0)} {allp.max(0)}")
    return {"layers": [("before closest approach", BLUE, blue), ("after closest approach", RED, red), ("hole and bodies", BLACK, black)],
            "bounds": (0, 0, W0, H0)}
