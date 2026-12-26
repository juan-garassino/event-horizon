"""BAUHAUS ORBIT r07 / opus. One body, one turn later: a precessing orbit as a two-colour ribbon.

Sheet units are mm (0..267, 0..180). Schwarzschild, M = 1, drawn at S mm per M around the hole centre C.
Every coloured line is its own exact geodesic, drawn over one full turn plus 240 degrees, from the open disc to the solid
disc of the same size. All closest approaches lie on one radius, where the pen changes for the whole ribbon. The later
half passes over the earlier one. Inside, equal light paths run whole from the 6M circle to the horizon and crowd at 3M."""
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
LIGHT, TIGHT = 38, 0.66                          # light paths; their pitch at 3M, mm
BAR = 2 * SOLID                                 # half width of the bar of closest approach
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


def light(n, tight):
    """n equal rotations of one exact light path, aimed just inside the critical impact parameter 3 sqrt(3) M, drawn whole from
    the inner edge of the 6M circle to the horizon: (dr/dphi)/r = w/u with w^2 = 1/b^2 - u^2 + 2u^3. Such light all but circles at 3M, so the
    lines crowd there by themselves; `tight` is their pitch in mm at 3M and sets b."""
    slope = tight * n / (2 * np.pi * 3 * S); w3 = slope / np.sqrt(1 - slope ** 2) / 3
    k = w3 ** 2 + 1 / 27                                      # 1/b^2
    u = np.linspace(1 / (6 - 2 * SOLID / S), 0.5, 6001); w = np.sqrt(k - u * u + 2 * u ** 3); f = np.r_[0, cumulative_simpson(1 / w, x=u)]
    pitch = 2 * np.pi * S / u / n * np.sin(np.arctan(w / u))
    print(f"light: b = {k ** -0.5:.4f} M (critical {27 ** 0.5:.4f}), turns {np.degrees(f[-1]):.1f} deg; pitch at 5.87,5,4,3,2.5,2 M: "
          + " ".join(f"{np.interp(1 / r, u, pitch):.2f}" for r in (5.87, 5, 4, 3, 2.5, 2)) + f"; angle at 6M {np.degrees(np.arctan(w[0] / u[0])):.0f}")
    return [at(1 / u, f + START + 2 * np.pi * m / n)[::-1 if m % 2 else 1] for m in range(n)]


def word(x0, x1, y, h, t=SOLID, n=5):
    """ORBIT in geometric capitals from x0 to x1: every stroke is n parallel passes at the pitch of the hole."""
    b = (n - 1) * t; T = np.arange(n) * t; m = h / 2; w = h * .3; L = lambda *q: np.array(q, float)
    half = np.linspace(np.pi / 2, -np.pi / 2, 400); rad = (m + b / 2) / 2        # both bowls share the middle bar
    def bowl(c):
        return [np.vstack([[[b, c + rad - k]], np.column_stack([w + (rad - k) * np.cos(half), c + (rad - k) * np.sin(half)]), [[b, c - rad + k]]]) for k in T]
    stem = [L((k, 0), (k, h)) for k in T]; right = w + rad; up, low = h - rad, rad
    under = []                                                # the lower bowl passes behind the upper one
    for q in bowl(low):
        q = densify(q, 0.02); under += split(q, np.where(q[:, 0] <= w, q[:, 1] < up - rad - 1e-6, np.hypot(q[:, 0] - w, q[:, 1] - up) >= rad))
    leg = [L((w - b / 2 + k * 1.12, m - b / 2), (right - b * 1.12 + k * 1.12, 0)) for k in T]
    glyphs = [([circ((m, m), m - k) for k in T], h), (stem + bowl(up) + leg, right), (stem + bowl(up) + under, right), (stem, b),
              ([L((0, h - k), (h * .8, h - k)) for k in T] + [L((h * .4 + k - b / 2, h - b), (h * .4 + k - b / 2, 0)) for k in T], h * .8)]
    gap = (x1 - x0 - sum(g[1] for g in glyphs)) / 4; out = []; x = x0
    for g, width in glyphs:
        out += [q + [x, y] for q in g]; x += width + gap
    print(f"word: gap {gap:.2f}"); return out


def seat(radii, fine, end, n=None):
    """Centre of a disc at the turning point (index end), moved along its own radius until the ribbon enters it centred: the
    outer lines leave equal shoulders, measured along n (default: across the ribbon)."""
    a = START + fine; lo, hi = at(radii[0], a), at(radii[-1], a); mid = (lo + hi) / 2
    u = np.array([np.cos(a[end]), np.sin(a[end])]); base = mid[end]
    def edges(c):
        got = []
        for q in (lo, hi):
            out = np.flatnonzero(np.hypot(*(q - c).T) >= BODY_R); got.append(out[-1] if end else out[0])
        t = mid[got[0] + 20] - mid[got[0] - 20]; t /= np.hypot(*t); m = np.array([-t[1], t[0]]) if n is None else np.array(n, float)
        s = sorted([(lo[got[0]] - c) @ m, (hi[got[1]] - c) @ m]); return s[0] + BODY_R, BODY_R - s[1]
    f = lambda d: np.subtract(*edges(base + d * u)); d = brentq(f, -5, 5, xtol=1e-3)
    print(f"disc moved {d:.2f} mm, shoulders " + "%.2f %.2f" % edges(base + d * u), "r =", np.hypot(*(base + d * u - C)) / S)
    return base + d * u


def piece():
    dist = lambda q, c: np.hypot(q[:, 0] - c[0], q[:, 1] - c[1])
    p = middle_p(); R = HALF / S; rpm, ram = p / (1 + E), p / (1 - E); rp0, ra0 = rpm - K * R, ram - R
    adv = 2 * np.pi * TURNS; seam = adv / 2; a0, a1 = START, START + adv - 2 * np.pi
    fine = np.linspace(0, adv, 24001); radii = []
    for ra in np.linspace(ra0, ra0 + 2 * R, N):
        r, f = geodesic(rp0 + K * (ra - ra0), ra); radii.append(np.interp(abs(fine - seam), f, r))   # every pericentre lies on the seam
    radii = np.array(radii)
    start, body = seat(radii, fine, 0), seat(radii, fine, -1, (1, 0))
    d = np.array([np.cos(START + seam), np.sin(START + seam)]); side = np.array([-d[1], d[0]])      # radius of closest approach
    later = [np.interp(fine + 2 * np.pi, fine, r, right=np.nan) for r in (radii[0], radii[-1])]     # the red ribbon over the same bearing
    blue, red, black = [], [], []
    for k, r in enumerate(radii):
        q = at(r, START + fine); turn = -1 if k % 2 else 1
        blue += [s[::turn] for s in split(q, ((fine < seam - 1) | (fine <= seam) & ((q - C) @ side <= -BAR)) & ~((r > later[0]) & (r < later[1])) & (dist(q, start) >= BODY_R))]
        red += [s[::turn] for s in split(q, ((fine > seam + 1) | (fine >= seam) & ((q - C) @ side >= BAR)) & (dist(q, body) >= BODY_R))]
    # the hole, and matter falling into it from the last stable orbit
    black += rings(C, 2 * S, SOLID) + light(LIGHT, TIGHT) + [circ(C, 6 * S - k * SOLID) for k in range(3)]
    mid = radii[:, np.argmin(abs(fine - seam))]
    for k in range(-2, 3):                                   # the bar of closest approach: solid, blue ends on it, red leaves it
        ends = C + d * np.array([[mid[0] * S - 1.0], [mid[-1] * S + 1.0]]) + side * k * SOLID; black.append(ends[::-1] if k % 2 else ends)
    black += rings(start, BODY_R, OPEN) + rings(body, BODY_R, LATE)
    black += word(0, body[0] + BODY_R, start[1] - BODY_R, BODY_R)   # from the foot of the right disc to its centre line; ends under the left disc
    allp = np.vstack(blue + red); d = np.diff(radii, axis=0) * S
    print(f"p={p:.4f} rp={rpm:.3f} ra={ram:.3f} start={start} body={body} r_body={dist(body[None], C)[0] / S:.3f} "
          f"width at body={(radii[-1, -1] - radii[0, -1]) * S:.2f} gap {d.min():.2f}..{d.max():.2f} box={allp.min(0)} {allp.max(0)}")
    return {"layers": [("before closest approach", BLUE, blue), ("after closest approach", RED, red), ("hole and bodies", BLACK, black)],
            "bounds": (0, 0, W0, H0)}
