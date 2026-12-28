"""THE PATTERN FALLS IN, round 2. One endless square lattice of equal dots on a flat screen behind a Schwarzschild hole.

Exact ray trace: each ray obeys u'' = -u + 3 u^2 (u = 1/r, M = 1) from infinity to the screen. y(b) is the signed place
on the screen where a ray of impact parameter b lands. y > 0: direct image (black). y < 0: the ray crossed behind the
hole, so every dot is seen again, mirrored and squeezed (red). y = 0: the Einstein ring. b < 3 sqrt 3: the shadow.
Every dot is its own true closed edge and one line winding inward from it, in the lens's own (bearing, b) coordinates."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator
from scipy.spatial import cKDTree
from lens import *
from forms import *

D = 19.6                          # distance hole -> screen; puts the Einstein ring at twice the shadow radius
MM = 5.0                          # mm per M
CELL, DOT = 10.0, 0.41            # lattice step in mm (far from the hole) and dot radius in steps
CENTRE = (178.0, 114.0)           # hole on the sheet, mm from top left: golden section of the width
PHASE = (0.05, -0.035)             # the line of sight passes this far (in steps) from the centre of one dot
PITCH, RED_P, HOLE, INK = 0.59, 0.50, 0.480, 0.15
FINEST = 0.62                     # mm between mirrored rows below which nothing more is drawn
PAGE = (15.0, 15.0, 282.0, 195.0)


def _deep(p, y): return y[0] - 0.5
_deep.terminal = True


def landing(b):
    s = solve_ivp(lambda p, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, 1.5 * np.pi), [0, 1 / b], rtol=1e-10, atol=1e-12,
                  dense_output=True, max_step=0.02, events=_deep)
    f = lambda p: s.sol(p)[0] * D + np.cos(p)             # zero on the plane r cos(phi) = -D
    p = np.linspace(1.5, s.t[-1], 4000); g = f(p); i = np.flatnonzero((g[:-1] > 0) & (g[1:] <= 0))
    if not len(i): return np.nan
    q = brentq(f, p[i[0]], p[i[0] + 1]); return np.sin(q) / s.sol(q)[0]


def lens_map():
    b = BC + np.geomspace(0.3, 90, 300); y = np.array([landing(v) for v in b]); ok = np.isfinite(y)
    b, y = b[ok], y[ok]; assert (np.diff(y) > 0).all()
    return PchipInterpolator(y, b)


def wind(edge, spine, T, L, pitch):
    """Solid dot in two strokes: its closed edge (half a pen width inside the true edge), then one winding line. Every
    turn slips one level inward over its last quarter and passes under its own start, so the spacing stays constant; it
    closes on itself in mid-form, or ends along the spine when the last gap has room for one more line."""
    n = len(edge) - 1; T1 = T - INK
    for j in range(max(int(2 * T1 / pitch), 1), 0, -1):         # as many half pitches as fit without stacking ink
        if j % 2 == 0 and L - T < 0.9: continue
        p = 2 * T1 / j
        if j < 3: break
        e, i = [edge * (1 - f) + spine * f for f in (INK / T, (INK + p) / T)]
        if np.quantile(cKDTree(densify(i, 0.05)).query(e)[0], 0.25) > 0.455: break
    turns = (j + 1) // 2 - 1; at = lambda i, lev: edge[i % n] * (1 - lev / T)[:, None] + spine[i % n] * (lev / T)[:, None]
    res = [at(np.arange(n + 1), np.full(n + 1, INK))]
    k = np.arange(n * turns + 1); v = np.clip(((k % n) / n - 0.72) / 0.28, 0, 1); lev = INK + p * (1 + k // n + v * v * (3 - 2 * v))
    if j % 2:
        lev = np.where(k >= n * (turns - 1), INK + p * turns, lev)          # the last turn simply closes
        return res + ([at(k, lev)] if turns else [])
    m = np.arange(n // 2 + 1)
    return res + [at(np.r_[k[:-1], m], np.r_[lev[:-1], np.full(len(m), T)])]


def edge_dot(edge, spine, T, page, pitch):
    """A dot that runs off the sheet: each whole turn closes on the sheet edge, one pitch further in than the last."""
    def level(d):
        c = edge + (spine - edge) * d / T; x0, y0, x1, y1 = np.array(page) + np.array([1, 1, -1, -1]) * d
        for ax, lim, sg in ((0, x0, 1), (0, x1, -1), (1, y0, 1), (1, y1, -1)):
            h = (c[:, ax] - lim) * sg; new = []
            for p, q, u, v in zip(c[:-1], c[1:], h[:-1], h[1:]):
                if u >= 0: new.append(p)
                if (u >= 0) != (v >= 0): new.append(p + (q - p) * u / (u - v))
            if len(new) < 3: return None
            c = np.vstack(new + new[:1])
        return c
    R = INK
    while R < T and level(R + 0.02) is not None: R += 0.02
    if R < 0.45: return []                                       # a sliver thinner than 1 mm would be a stray mark
    j = max(int(2 * (R - INK) / 0.48), 1) if R < 1.4 else int(2 * (R - INK) / pitch); j -= 1 - j % 2; p = 2 * (R - INK) / j
    return [level(INK + p * k) for k in range((j + 1) // 2)]


def piece():
    b_of_y = lens_map(); y_lo, y_hi = b_of_y.x[0], b_of_y.x[-1]; ring = float(b_of_y(0.0)) * MM
    img = lambda rho, sign: b_of_y(np.clip(sign * rho / MM, y_lo, y_hi)) * MM
    t = np.linspace(0, 2 * np.pi, 361); c0 = np.array(CENTRE); rad = DOT * CELL
    x0, y0, x1, y1 = PAGE; black, red = [], []

    def polar(a, b): return np.c_[b * np.cos(a), b * np.sin(a)] + c0

    def dot(c, sign):
        """a lensed dot: its edge, the spine midway between its near and far sides, half thickness and half length in mm"""
        d = np.hypot(*c); u = np.arctan2(c[1], c[0]); p = np.c_[d + rad * np.cos(t), rad * np.sin(t)]
        a = np.arctan2(p[:, 1], p[:, 0]); b = img(np.hypot(*p.T), sign)
        T, L = np.ptp(b) / 2, np.ptp(a) / 2 * b.mean(); w = np.linspace(-1, 1, 201) * np.ptp(a) / 2
        h = np.sqrt(np.maximum(rad ** 2 - (d * np.sin(w)) ** 2, 0)); mid = (img(d * np.cos(w) + h, sign) + img(d * np.cos(w) - h, sign)) / 2
        k = int(np.argmax(a)); a, b = [np.r_[v[k:-1], v[:k + 1]] for v in (a, b)]       # start at a tip
        s = a * max(1 - T / L, 0); a0 = u + (np.pi if sign < 0 else 0)
        return polar(a + a0, b), polar(s + a0, np.interp(s, w, mid)), T, L

    I = range(-32, 33); cells = sorted(((i + PHASE[0], j + PHASE[1]) for i in I for j in I), key=lambda c: np.hypot(*c))
    for c in cells:
        c = np.array(c) * CELL; d = np.hypot(*c)
        if d < rad:                                        # the dot behind the hole: a whole ring, outside and inside
            s = np.linspace(0, 2 * np.pi, 1441); e = np.c_[np.cos(s), np.sin(s)]
            for sign, out, p in ((1, black, PITCH), (-1, red, RED_P)):
                h = (e * sign) @ c; rho = h + np.sqrt(h ** 2 + rad ** 2 - d ** 2); far = img(rho, sign)
                near_ = np.full_like(far, ring + sign * 0.35)
                m = max(int(np.abs(far - near_).min() / 0.47), 1); m = min(m, int(round(np.abs(far - near_).mean() / p)))
                for k in range(m + 1): out.append(polar(s, near_ + (far - near_) * k / m))
            continue
        q, spine, T, L = dot(c, 1)
        if q[:, 0].max() > x0 and q[:, 0].min() < x1 and q[:, 1].max() > y0 and q[:, 1].min() < y1:
            whole = (q >= (x0, y0)).all() and (q <= (x1, y1)).all()
            black += wind(q, spine, T, L, PITCH) if whole else edge_dot(q, spine, T, PAGE, PITCH)
        if img(d - CELL, -1) - img(d, -1) < FINEST: continue     # rows closer than the pen can separate: the image ends
        q, spine, T, L = dot(c, -1)                              # the mirrored image
        red += wind(q, spine, T, L, RED_P) if T > 0.42 else [spine[:len(spine) // 2 + 1]]    # too thin: one solid stroke
    n = int(round(BC * MM / HOLE)); u = np.linspace(0, 2 * np.pi, 361)
    shadow = [polar(u + 2.39996 * k, BC * MM * (k + 0.5) / (n + 0.5)) for k in range(n, -1, -1)]
    print(f"ring {ring:.1f} shadow {BC*MM:.1f} last ghost {img(1e9, -1)} black {len(black)} red {len(red)}")
    flip = lambda s: [np.c_[q[:, 0], -q[:, 1]] for q in s]
    return {"layers": [("mirrored image", RED, flip(red)), ("lattice and shadow", BLACK, flip(shadow + black))],
            "bounds": (x0, -y1, x1, -y0)}
