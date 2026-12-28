"""DECO DISK r04 / opus: THE PEACOCK. The disk is paved with one Deco scale, repeated by a similarity (every scale is the
same shape on the real disk), and the exact lens lifts the far half into a standing fan. World units M = 1, origin at
the centre of the hole."""
from lens import *
from forms import *
from scipy.integrate import quad
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

GOLD, CRIMSON = "#a87b1e", "#b0122b"
INCL = np.radians(60)
R_IN, R_OUT, ROWS, N = 6.0, 20.0, 6, 20              # 6 rows of 20 scales between 6M and 20M
DU, W2 = np.log(R_OUT / R_IN) / ROWS, np.pi / N      # a row's height in ln r, half a scale's width in azimuth
S = 6.4                                              # mm on paper per M
CX, CY = -1.6, -14.8                                  # the hole on the sheet, mm from its centre
ROLL = np.radians(-13)
HEART = 0.36                                         # where a scale's copies shrink to, between its foot (-1) and crown (1)
mm = lambda v: v / S
_L = Lens(60, True)


# ---- exact lens map: the kit's table, with the nodes it approximates (direct rays below 3 sqrt 3 M) solved by quadrature
def turned(b, r):
    return quad(lambda u: 1 / np.sqrt(1 / b**2 - u * u * (1 - 2 * u)), 0, 1 / r)[0]


def ring_b(n, r):
    k = np.r_[np.load(TABLES / "wide60_n0.npz")["alpha"], 2 * np.pi]
    b = _L.b(n, k, np.full_like(k, r)); b[-1] = b[0]
    if n == 0:
        for i in np.flatnonzero(b < BC + 0.05):
            c = np.cos(k[i]); g = np.arccos(c / np.hypot(c, 1 / np.tan(INCL)))
            b[i] = brentq(lambda v: turned(v, r) - g, 1e-3, r / np.sqrt(1 - 2 / r) * (1 - 1e-9))
        b[-1] = b[0]
    return CubicSpline(k, b, bc_type="periodic")


_r = np.r_[6 + 1e-6, np.geomspace(6.15, 20.5, 26)]; _al = np.linspace(0, 2 * np.pi, 721)
MAP = [RectBivariateSpline(_al, np.log(_r), np.array([ring_b(n, r)(_al) for r in _r]).T, kx=3, ky=3) for n in (0, 1)]


def see(n, phi, r):
    """Disk point (azimuth phi from the line of sight behind the hole, radius r) -> (alpha, image point)."""
    t = np.arctan2(np.sin(phi), np.cos(phi) * np.cos(INCL))
    al = np.mod(np.pi - t + n * np.pi, 2 * np.pi)
    b = MAP[n].ev(al, np.log(np.clip(r, _r[0], None)))
    return al, np.column_stack([b * np.sin(al), -b * np.cos(al)])


def scale(k, j):
    """Scale j of row k on the real disk, as offsets (azimuth, ln r) from its heart: its own arch above, the arches of
    the row below as its foot. Rows share these arches, so the scales meet without any cut."""
    c = 2 * np.pi * (j + 0.5 * (k % 2)) / N; arch = lambda v: np.sqrt(np.clip(1 - v * v, 0, 1))
    x = np.sin(np.linspace(-np.pi / 2, np.pi / 2, 121)); y = np.sin(np.linspace(0, np.pi / 2, 61))
    half = np.column_stack([1 - y[::-1], arch(y[::-1]) - 1 if k else 0 * y])           # valley (0, -1) to wing tip (1, 0)
    foot = np.vstack([half[::-1], (half * [-1, 1])[1:]])
    p = np.vstack([np.column_stack([x, arch(x)]), foot[1:]])
    return (p - [0, HEART]) * [W2, DU], np.array([c, DU * (k + HEART)])


def nest(shape, heart, look, inset, pitch):
    """Smaller and smaller copies of one shape about its heart, each sent through `look` (the lens): the fill of a
    form is the form itself. inset and pitch in mm, averaged round the outline."""
    q = look(heart + shape); o = look(heart + 1e-4 * shape).mean(0)
    n = np.column_stack([-np.gradient(q[:, 1]), np.gradient(q[:, 0])]); L = np.hypot(*n.T); ok = L > 1e-9
    h = np.abs(((q - o)[ok] * n[ok]).sum(1) / L[ok]) * S                                  # heart to edge, square to it
    d = np.average(h, weights=L[ok]); m = max(int(round((d - inset) / pitch)), 1)
    m = max(min(m, int(np.percentile(h, 12) * (1 - inset / d) / 0.46)), 1)                # no stacked ink at the foot
    f = (1 - inset / d) * np.arange(m, 0, -1) / m
    return [look(heart + v * shape) for v in f]


F_PEAK = max(np.nanmax(_L.flux(0, _al, np.full_like(_al, r))[0]) for r in np.linspace(6.5, 14, 40))


def piece():
    gold, red, black = [], [], []
    for k in range(ROWS):
        for j in range(N):
            shape, heart = scale(k, j); al, _ = see(0, heart[:1], R_IN * np.exp(heart[1:]))
            F, z = _L.flux(0, al, R_IN * np.exp(heart[1:])); F, z = float(F[0]), float(z[0])
            p = min(0.64 * (F_PEAK / F) ** 0.6, 4.0)
            (gold if z < 1 else red).extend(nest(shape, heart, lambda q: see(0, q[:, 0], R_IN * np.exp(q[:, 1]))[1], 0.5, p))
    # the hole: the shadow, as far as the near inner edge of the disk leaves it open, 1 mm clear of it
    a = np.linspace(0, 2 * np.pi, 1441); e = np.column_stack([np.sin(a), -np.cos(a)])
    inner = MAP[0].ev(a, np.log(_r[0]))
    sun = e * np.minimum(BC, inner - mm(0.6))[:, None]; o = np.array([0, (sun[:, 1].max() + sun[:, 1].min()) / 2])
    m = int((sun[:, 1].max() - o[1]) * S / 0.52)
    black += [o + (sun - o) * v / m for v in range(m, 0, -1)]
    # the ghost: the whole disk again, 6M to 20M, folded into one thin crescent round the hole; nested crescents
    lo, hi = MAP[1].ev(a, np.log(_r[0])), MAP[1].ev(a, np.log(R_OUT))
    m, hi = np.minimum(lo, hi) + mm(0.1), np.minimum(np.maximum(lo, hi), inner - mm(0.6))
    for t in range(4):
        u, v = m + mm(0.55) * t, hi - mm(0.55) * t
        for i, j in runs(v - u > (mm(0.02) if t else 0)):
            if (j - i) > 20: q = np.vstack([(e * v[:, None])[i:j], (e * u[:, None])[i:j][::-1]]); red.append(np.vstack([q, q[:1]]))
    R = np.array([[np.cos(ROLL), -np.sin(ROLL)], [np.sin(ROLL), np.cos(ROLL)]])
    f = lambda L: [q @ R.T for q in L]
    return {"layers": [("light raised in energy", GOLD, f(gold)), ("light lowered in energy", CRIMSON, f(red)), ("the hole", BLACK, f(black))],
            "bounds": (mm(-133.5 - CX), mm(-90 - CY), mm(133.5 - CX), mm(90 - CY))}
