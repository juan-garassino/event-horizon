"""THE PATTERN FALLS IN, round 1. A flat chessboard 18 M behind a Schwarzschild hole, seen by a far observer.

Exact ray trace: each ray obeys u'' = -u + 3 u^2 (u = 1/r, M = 1) from infinity to the board. y(b) is the signed
place on the board a ray of impact parameter b lands. y > 0: direct image (black). y < 0: the ray crossed behind the
hole, so the board is seen again, mirrored and squeezed (red). y = 0: the Einstein ring. b < 3 sqrt 3: the shadow.
Each dark square is filled by lines running alongside its own lensed side that faces the hole, ending on its other sides."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator
from scipy.spatial import cKDTree
from lens import *
from forms import *

D = 18.0                        # distance hole -> board
C, NX, NY = 3.4, 13, 7          # square side and board size (odd x odd: all four corner squares are dark)
AXIS = (9.44, 2.58)             # where the line of sight through the hole meets the board, in squares (a white one)
PITCH, HOLE, RED_P = 0.535, 0.485, 0.49   # fill pitch in mm: board, shadow (darkest), ghost board


def landing(b):
    s = solve_ivp(lambda p, y: [y[1], -y[0] + 3 * y[0] ** 2], (0, 1.5 * np.pi), [0, 1 / b], rtol=1e-10, atol=1e-12,
                  dense_output=True, max_step=0.02, events=_deep)
    f = lambda p: s.sol(p)[0] * D + np.cos(p)           # zero on the plane r cos(phi) = -D
    p = np.linspace(1.5, s.t[-1], 4000); g = f(p); i = np.flatnonzero((g[:-1] > 0) & (g[1:] <= 0))
    if not len(i): return np.nan
    q = brentq(f, p[i[0]], p[i[0] + 1]); return np.sin(q) / s.sol(q)[0]


def _deep(p, y): return y[0] - 0.5
_deep.terminal = True


def lens_map():
    b = BC + np.geomspace(0.9, 90, 260); y = np.array([landing(v) for v in b]); ok = np.isfinite(y)
    b, y = b[ok], y[ok]; assert (np.diff(y) > 0).all()
    return PchipInterpolator(b, y), PchipInterpolator(y, b)


def piece():
    y_of_b, b_of_y = lens_map(); ax = np.array(AXIS) * C; b_ring = float(b_of_y(0.0))

    def image(q, sign):
        """board points (in squares) -> where the lens shows them; sign +1 direct, -1 ghost"""
        s = np.asarray(q, float) * C - ax; rho = np.maximum(np.hypot(*s.T), 1e-9)
        return s / rho[:, None] * sign * b_of_y(np.clip(sign * rho, y_lo, y_hi))[:, None]

    def board(p):
        """the exact inverse: sheet points -> board squares"""
        b = np.hypot(*p.T); return p / b[:, None] * y_of_b(np.clip(b, b_lo, b_hi))[:, None] / C + AXIS / np.ones(2)
    y_lo, y_hi, b_lo, b_hi = b_of_y.x[0], b_of_y.x[-1], y_of_b.x[0], y_of_b.x[-1]

    def edge(i, j, side, sign, a=0.0, z=1.0, n=400):
        """one side of square (i, j), optionally run on along the same board line beyond the corners (a < 0, z > 1)"""
        t = np.linspace(a, z, n); o = np.full(n, float(side % 2))
        return image((np.c_[t, o] if side < 2 else np.c_[o, t]) + (i, j), sign)

    def loop(i, j, sign):
        e = [edge(i, j, k, sign) for k in range(4)]
        return np.vstack([e[0], e[3][1:], e[1][::-1][1:], e[2][::-1][1:]])

    dark = [(i, j) for i in range(NX) for j in range(NY) if (i + j) % 2 == 0]
    P = np.vstack([loop(*c, 1) for c in dark]); lo, hi = P.min(0), P.max(0)
    mm = min(267 / (hi - lo)[0], 180 / (hi - lo)[1]) * 0.9985; mid = (lo + hi) / 2
    half = np.array([267, 180]) / 2 / mm

    def solid(c, sign, pitch):
        """Solid square: lines at one even pitch that run alongside the side facing the hole, from side to side."""
        out = densify(loop(*c, sign), 0.05 / mm); tan = np.gradient(out, axis=0); tan /= np.hypot(*tan.T)[:, None]; near = cKDTree(out)
        across = lambda k: cKDTree(edge(*c, k, sign)).query(edge(*c, k + 1, sign))[0].mean()
        k = 0 if across(0) < across(2) else 2
        k += int(np.hypot(*edge(*c, k + 1, sign).T).mean() < np.hypot(*edge(*c, k, sign).T).mean())
        A = densify(edge(*c, k, sign, -1.6, 2.6, 1500), 0.1 / mm); T = np.gradient(A, axis=0); T /= np.hypot(*T.T)[:, None]
        N = np.c_[-T[:, 1], T[:, 0]]; far = edge(*c, k + 1 - 2 * (k % 2), sign).mean(0)
        m = np.argmin(np.hypot(*(A - far).T)); N *= np.sign((far - A[m]) @ N[m]); base = cKDTree(A); res = []
        reach = 2.5 if sign > 0 else 1.6; W = float(np.median(base.query(edge(*c, k + 1 - 2 * (k % 2), sign))[0])) * mm; pitch = W / max(round(W / pitch), 1)
        far_side = cKDTree(densify(edge(*c, k + 1 - 2 * (k % 2), sign, -1.6, 2.6, 1500), 0.1 / mm))
        swell = np.clip(far_side.query(A)[0] * mm / W, 0.90, 1.12)[:, None]   # the pitch breathes a little so the last line lands on the far side
        for d in np.arange(pitch, 60, pitch) / mm:
            q = A + N * d * swell; ij = np.floor(board(q)); b = np.hypot(*q.T)
            ok = (ij == c).all(1) & ((b > b_ring) if sign > 0 else (b < b_ring) & (b > b_lo)) & (base.query(q)[0] > d * swell[:, 0] * 0.96)
            if not ok.any():
                if d * mm > 3: break
                continue
            t = np.gradient(q, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-9)[:, None]
            w, h = near.query(q); along = np.abs((tan[h] * t).sum(1))
            ok &= w * mm > 0.19 + 0.27 * along ** 2
            for f, g in runs(ok):
                if np.hypot(*np.diff(q[f:g], axis=0).T).sum() * mm > reach: res.append(q[f:g])
        return res

    def ghost_solid(c, pitch):
        """Ghost squares hug the ring, so their lines are arcs centred on the hole, ending on the square's own sides."""
        out = densify(loop(*c, -1), 0.05 / mm); tan = np.gradient(out, axis=0); tan /= np.hypot(*tan.T)[:, None]; near = cKDTree(out)
        r = np.hypot(*out.T) * mm; m = max(int((r.max() - r.min()) / pitch), 1); res = []
        for b in (r.min() + (r.max() - r.min()) * np.arange(1, m) / m) / mm:
            a = np.arange(0, 2 * np.pi, 0.1 / mm / b) + np.arctan2(*-out.mean(0)[::-1]); e = np.c_[np.cos(a), np.sin(a)]; q = e * b
            w, h = near.query(q); along = np.abs(tan[h, 1] * e[:, 0] - tan[h, 0] * e[:, 1])
            for f, g in runs((np.floor(board(q)) == c).all(1) & (w * mm > 0.16 + 0.30 * along ** 2)):
                if (g - f) * 0.1 > 3.5: res.append(q[f:g])
        return res

    black = [q for c in dark for q in [loop(*c, 1)] + solid(c, 1, PITCH)]
    red, fine = [], 0
    for c in dark:                                               # the ghost board: squeezed squares
        q = loop(*c, -1); r = np.hypot(*q.T); a = np.unwrap(np.arctan2(q[:, 1], q[:, 0]))
        if a.max() - a.min() > 6: continue
        g = np.linspace(a.min(), a.max(), 300); k = np.digitize(a, g)
        lim = [(r[k == m].max(), r[k == m].min()) if (k == m).any() else (np.nan, np.nan) for m in range(1, 301)]
        top, bot = np.array(lim).T; th = (top - bot) * mm; widest = np.nanmax(th)
        if widest < 1.15: fine += 1; continue                    # squeezed below what a 0.3 mm pen can show as a square
        red += [q] + (ghost_solid(c, RED_P) if abs(c[0] - int(AXIS[0])) + abs(c[1] - int(AXIS[1])) == 1 else solid(c, -1, RED_P))
    n = int(round(BC * mm / HOLE)); t = np.linspace(0, 2 * np.pi, 361); hole = []
    for k in range(n, -1, -1):                                   # start points turned by the golden angle: no seam
        u = t + 2.39996 * k; hole.append(np.c_[np.cos(u), np.sin(u)] * BC * (k if k else 0.4) / n)
    print(f"{mm:.2f} mm/M ring {b_ring*mm:.1f} mm shadow {BC*mm:.1f} mm hole at {-lo*mm+15} ghost squares too thin for the pen: {fine}")
    return {"layers": [("ghost board", RED, red), ("board and shadow", BLACK, hole + black)],
            "bounds": (*(mid - half), *(mid + half))}
