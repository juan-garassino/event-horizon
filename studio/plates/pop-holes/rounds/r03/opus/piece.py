"""POP HOLES r03: one hole, one page. A Ben-Day screen printed on the disk, seen through bent light.
World units = mm on a 267 x 180 sheet. No straight hatch and no trimmed line: every solid is filled with nested
copies of its own outline, so is every dot, the fat outline is the exact edge of the disk plus closed parallels outside it.

RED   = light that comes straight to us: the screen of dots on the disk (6M to 12M), exactly lensed, size = flux.
BLUE  = light that went round the back first: the ghost image of the same disk.
BLACK = no light: the shadow (3 sqrt 3 M), the outline, and one dark body, seen twice."""
from lens import *
from forms import *
from contourpy import contour_generator
from scipy.interpolate import RectBivariateSpline

TILT, ROLL = 76.0, 17.0                            # camera inclination and camera roll, degrees
R0, R1, K = 6.0, 12.0, 9.0                         # disk rims in M; mm per M
FAT = 0.47                                         # pitch of the outline passes: 6 outside the outer rim, 5 inside the inner
C = np.array([125.0, 81.0])                        # the hole on the sheet, mm
PITCH, GAP = 0.55, 1.5                             # pitch of every solid; white halo of the disk over what it hides
NPHI = 48                                          # dots per row; rows are log-spaced so the screen is triangular
BODY = (2, 10)                                     # (row, column) of the dark body on the screen
INC = np.radians(TILT)
_x, _w = np.polynomial.legendre.leggauss(400)


def ray_table(r):
    """Exact Schwarzschild angle psi(b) swept from the far camera to radius r (before, then after periastron)."""
    ur = 1 / r; bmax = r / np.sqrt(1 - 2 / r); s = (_x + 1) / 2; w = _w / 2
    def before(b):
        u = ur * (1 - s * s)
        return np.sum(w * 2 * ur * s / np.sqrt(np.maximum(1 / b**2 - u * u + 2 * u**3, 1e-300)))
    def full(b):
        P = 2 * b / np.sqrt(3) * np.cos(np.arccos(-BC / b) / 3); up = 1 / P; u = up * (1 - s * s)
        return np.sum(w * 2 * np.sqrt(up) / np.sqrt((up + u) - 2 * (up * up + up * u + u * u)))
    k = np.linspace(0, 1, 300); b1 = bmax * np.sin(np.pi / 2 * k[1:-1]); p1 = [before(b) for b in b1]
    f = np.r_[1 - np.linspace(0, 0.7, 250)**2, np.geomspace(0.5, 1e-7, 250)]; b2 = BC + (bmax - BC) * f
    p2 = [2 * full(b) - before(b) for b in b2]
    p, b = np.r_[0, p1, p2], np.r_[0, b1, b2]; o = np.argsort(p); return p[o], b[o]


_r = np.linspace(5.4, 13.2, 27); _p = np.linspace(0.05, 2 * np.pi - 0.05, 1500)
B = RectBivariateSpline(_r, _p, np.array([np.interp(_p, *ray_table(r)) for r in _r]))


def lens(r, phi, n=0):
    """Image, in mm around the hole, of the disk point (r, phi); phi = 90 degrees is the far side. n = 1: ghost."""
    r, phi = np.broadcast_arrays(np.asarray(r, float), np.asarray(phi, float))
    psi = np.arccos(-np.sin(phi) * np.sin(INC)); d = np.stack([np.cos(phi), np.sin(phi) * np.cos(INC)], -1)
    d /= np.linalg.norm(d, axis=-1, keepdims=True)
    return K * B.ev(r, psi if n == 0 else 2 * np.pi - psi)[..., None] * (d if n == 0 else -d)


def ring(r, n=0, N=4000): return lens(r, np.linspace(0, 2 * np.pi, N + 1), n)


def parallel(p, d):
    """Closed curve moved d mm to the outside (d > 0) or inside (d < 0)."""
    t = np.roll(p[:-1], -1, 0) - np.roll(p[:-1], 1, 0); t /= np.hypot(*t.T)[:, None]; o = np.column_stack([t[:, 1], -t[:, 0]])
    q = p[:-1] + d * np.sign((o * p[:-1]).sum()) * o; return np.vstack([q, q[:1]])


GX, GY = np.meshgrid(np.arange(-130, 130.01, 0.3), np.arange(-85, 95.01, 0.3)); GP = np.column_stack([GX.ravel(), GY.ravel()])


def sd(poly):
    """Signed distance (mm, positive inside) from every grid point to a closed curve."""
    d = cKDTree(densify(poly, 0.08)).query(GP)[0]
    return np.where(MPath(poly).contains_points(GP), d, -d).reshape(GX.shape)


def solid(field, first=0.15, least=5.0, x=None, y=None, pitch=PITCH):
    """Fill the shape field > 0 with nested closed copies of its own outline, PITCH apart."""
    g = contour_generator(GX if x is None else x, GY if y is None else y, field)
    return [q for v in np.arange(first, field.max(), pitch) for q in g.lines(v) if length([q]) > least]


def dot(r, phi, a, n=0):
    """The disc of radius a (in M, lying on the disk) as the lens shows it, solid; returns (loops, exact rim)."""
    t = np.linspace(0, 2 * np.pi, 145); rim = lens(r + a * np.sin(t), phi + a * np.cos(t) / r, n)
    lo, hi = rim.min(0) - 0.2, rim.max(0) + 0.2
    x, y = np.meshgrid(np.arange(lo[0], hi[0] + 0.1, 0.1), np.arange(lo[1], hi[1] + 0.1, 0.1)); g = np.column_stack([x.ravel(), y.ravel()])
    d = cKDTree(densify(rim, 0.05)).query(g)[0]; d = np.where(MPath(rim).contains_points(g), d, -d).reshape(x.shape)
    return solid(d, 0.12, 2.0, x, y, 0.48), rim


def piece():
    I0, I1, G0, G1 = ring(R0), ring(R1), ring(R0, 1), ring(R1, 1)
    black, red, blue = [], [], []
    OUT, IN = parallel(I1, 5 * FAT), parallel(I0, -4 * FAT); so, si = sd(OUT), sd(IN)
    black += [parallel(I1, FAT * j) for j in range(6)] + [parallel(I0, -FAT * j) for j in range(5)]
    behind = np.maximum(-so, si) - GAP

    # the screen: rows and columns are strict on the disk; only the light path bends them
    dphi = 2 * np.pi / NPHI; q = np.exp(dphi * np.sqrt(3) / 2); rows = []
    n = 5; r = np.sqrt(R0 * R1) * q ** (-(n - 1) / 2)
    for j in range(n):
        ph = (np.arange(NPHI) + 0.5 * (j % 2)) * dphi; rows.append((np.full(NPHI, r * q**j), ph))
    rr, ph = np.array([x[0] for x in rows]), np.array([x[1] for x in rows])
    im = lens(rr, ph) / K
    z = redshift_vec(rr.ravel(), np.arctan2(im[..., 0], -im[..., 1]).ravel(), INC, 1.0, np.hypot(im[..., 0], im[..., 1]).ravel())
    F = flux_observed_vec(rr.ravel(), 1.0, z).reshape(rr.shape); F = F / F.max()
    size = np.clip(0.46 * F ** (1 / 3), 0.20, 0.42) * rr * dphi
    for i in np.ndindex(rr.shape):
        if i != BODY: red += dot(rr[i], ph[i], size[i])[0]
    b = rr[BODY], ph[BODY]; a = 0.46 * b[0] * dphi
    black += dot(*b, a)[0]

    # the ghost carries the same screen: every dot of the disk arrives a second time, upside down and squeezed
    ghost = np.minimum.reduce([sd(G1), -sd(G0), -so - GAP - 2 * FAT]) + 2 * FAT
    g = contour_generator(GX, GY, ghost); blue += [q for v in (0.05, 0.05 + FAT, 0.05 + 2 * FAT) for q in g.lines(v) if length([q]) > 60]
    inside = RectBivariateSpline(GY[:, 0], GX[0], ghost, kx=1, ky=1)
    for i in np.ndindex(rr.shape):
        loops, rim = dot(rr[i], ph[i], (0.46 if i == BODY else 0.40) * rr[i] * dphi, 1)
        if inside.ev(rim[:, 1], rim[:, 0]).min() > 2 * FAT + 0.35:                # whole dots only
            if i == BODY: black += loops
            else: blue += loops
    arc = densify(np.roll(G1[:-1], -G1[:-1, 1].argmin(), 0), 0.1)
    gap = cKDTree(densify(IN, 0.05)).query(arc)[0]                      # over the top the ghost is a hairline
    blue += [arc[a:b] for a, b in runs(MPath(IN).contains_points(arc) & (gap > 0.5))]
    black += solid(np.minimum(BC * K - np.hypot(GX, GY), behind), 0.3)

    c, s = np.cos(np.radians(ROLL)), np.sin(np.radians(ROLL)); Q = np.array([[c, s], [-s, c]])
    B_, R_, U_ = [[p @ Q + C for p in L] for L in (black, red, blue)]
    allp = np.vstack(B_ + R_ + U_); print("extent mm", allp.min(0).round(1), allp.max(0).round(1), "rows", n)
    return {"layers": [("light round the back", BLUE, U_), ("direct light", RED, R_), ("no light", BLACK, B_)],
            "bounds": (0, 0, 267.0, 180.0)}
