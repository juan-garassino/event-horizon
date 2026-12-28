"""PORTRAIT OF A HOLE, round 3: an engraving in which every line is whole.

World units are millimetres on the 267 x 180 plate. Every part is a smooth function that is constant on its own true
outline, and the drawing is its level lines: dark where they close up, light where they open. A line is a closed ring,
or runs with the whole sky off all four edges, or lies down tangentially on a rim of the disk. Nothing stops in the open."""
from lens import *
from field import *
from field import _dense
from scipy.interpolate import RectBivariateSpline, PchipInterpolator, RegularGridInterpolator
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

S, C, ROLL = 6.7, np.array([149.0, 89.0]), np.radians(16)      # mm per M, the hole's centre, the tilt of the disk
R_IN, R_OUT, INCL = 6.0, 15.0, np.radians(76)
BLUE = "#1f3f77"
PLANE = 16.0                                # the ruled sky stands this far (M) behind the hole
RULE = 1.7                                  # its ruling, mm on the page where nothing bends it


# ---- light ---------------------------------------------------------------------------------------------------------
def _sweep(b, r=None):
    """Angle swept by a ray of impact parameter b from infinity to radius r (to its periastron when r is None)."""
    x, w = np.polynomial.legendre.leggauss(96); b = np.atleast_1d(b)[:, None]
    if r is not None and b.max() <= BC:
        u = (x + 1) / 2 / r; return (w / 2 / r / np.sqrt(1 / b ** 2 - u ** 2 + 2 * u ** 3)).sum(1)
    up = 1 / (2 * b / np.sqrt(3) * np.cos(np.arccos(-BC / b) / 3)); lo = 0 if r is None else np.sqrt(np.maximum(up - 1 / r, 0))
    s = lo + (np.sqrt(up) - lo) * (x + 1) / 2; u = up - s * s
    return (w / 2 * (np.sqrt(up) - lo) * 2 / np.sqrt(-(2 * u * u + (2 * up - 1) * u + (2 * up - 1) * up))).sum(1)


def exact_lens():
    """b(alpha, r) for the direct image and the ghost, by quadrature of the photon orbit (from round 2)."""
    rs = np.linspace(R_IN, R_OUT, 73); al = np.linspace(-np.pi / 8, 2 * np.pi + np.pi / 8, 1801); out = [[], []]
    psi = np.arccos(np.cos(al) / np.sqrt(np.cos(al) ** 2 + 1 / np.tan(INCL) ** 2))
    for r in rs:
        top = r / np.sqrt(1 - 2 / r); near = BC + np.geomspace(1e-9, top - BC, 700); near = np.unique(np.r_[near, top - np.geomspace(1e-9, top - BC - 1e-6, 500)])
        small = np.linspace(1e-6, BC - 1e-4, 300); inward = _sweep(near, r); outward = 2 * _sweep(near) - inward
        ang = np.r_[_sweep(small, r), inward, outward[::-1]]; b = np.r_[small, near, near[::-1]]
        ang, i = np.unique(ang, return_index=True)
        out[0].append(np.interp(psi, ang, b[i])); out[1].append(np.interp(psi + np.pi, ang, b[i]))
    return [RectBivariateSpline(al, rs, np.array(o).T, s=0) for o in out]


B = exact_lens()


def page(xy):
    c, s = np.cos(ROLL), np.sin(ROLL)
    return C + S * np.column_stack([c * xy[:, 0] - s * xy[:, 1], s * xy[:, 0] + c * xy[:, 1]])


def disk(n, al, v):
    """Page point where the gas at bearing al and radius R_IN + v (R_OUT - R_IN) is seen; n = 0 direct image, 1 ghost."""
    r = R_IN + (R_OUT - R_IN) * np.broadcast_to(v, al.shape); b = B[n].ev(np.mod(al, 2 * np.pi), r)
    return page(np.column_stack([b * np.sin(al), -b * np.cos(al)]))


def light(n, al, v):
    r = np.maximum(R_IN + (R_OUT - R_IN) * np.broadcast_to(v, al.shape), R_IN + 1e-6)
    b = B[n].ev(np.mod(al, 2 * np.pi), r); z = redshift_vec(r, al, INCL, 1.0, b)
    return np.nan_to_num(flux_observed_vec(r, 1.0, z))


# ---- the gas -------------------------------------------------------------------------------------------------------
TURN = np.linspace(0, 2 * np.pi, 4001)
_A, _V = np.meshgrid(np.linspace(0, 2 * np.pi, 361), np.linspace(0, 1, 60))
FMAX = light(0, _A.ravel(), _V.ravel()).max()
# How many lines cross the disk's image at each bearing (degrees; 0 = near side, 90 = receding limb, 180 = over the top,
# 270 = approaching limb): 20 on the bright limb and the near side, 59 on the limb whose light is dimmed.
COUNT = np.array([(0, 20), (45, 20.4), (62, 22.2), (76, 28.5), (90, 51), (105, 59), (120, 51.5), (135, 45.5), (150, 41), (180, 32),
                  (210, 25.5), (240, 21.6), (270, 20.2), (300, 20), (330, 20)])
INNER = 0.36                                # share of the strands that belong to the inner rim, the rest to the outer
EASE = 0.45                                 # a strand bends to lie down on the rim within this many line spacings of it,
TOUCH = 0.07                                # and is finished when its ink is one with the rim's


def gas(na=2881, nv=420):
    """Every line of the direct image. u(al, v) counts lines across the disk from the inner rim, closer where the gas is
    dim. 20 lines go all the way round. The others belong to the dark side only: each leaves a rim tangentially, runs
    round with the gas and lies down on the same rim again, some on the inner rim and some on the outer."""
    al = np.linspace(0, 2 * np.pi, na); v = np.linspace(0, 1, nv); A, V = np.meshgrid(al, v, indexing="ij")
    P = disk(0, A.ravel(), V.ravel()).reshape(na, nv, 2); da, dv = np.gradient(P, al, axis=0), np.gradient(P, v, axis=1)
    h = np.abs(da[..., 0] * dv[..., 1] - da[..., 1] * dv[..., 0]) / np.hypot(da[..., 0], da[..., 1])
    rho = h / (1 + 1.6 * light(0, A.ravel(), V.ravel()).reshape(na, nv) / FMAX)
    u = np.c_[np.zeros(na), np.cumsum((rho[:, 1:] + rho[:, :-1]) / 2, axis=1)]; u /= u[:, -1:]
    k = np.vstack([COUNT - [360, 0], COUNT, COUNT + [360, 0]])
    N = gaussian_filter1d(PchipInterpolator(*k.T)(np.degrees(al[:-1])), 5 * na / 360, mode="wrap"); N = np.r_[N, N[0]]
    n0 = int(COUNT[:, 1].min()); N = N - N.min() + n0; zero = INNER * (N - n0)      # strands lying on the inner rim here
    lie = lambda x: np.where(x < -EASE, 0, np.where(x > EASE, x, (x + EASE) ** 2 / (4 * EASE)))
    part = lambda x: x * (1 - np.exp(-(x / EASE) ** 2))                             # for the first strand on each rim
    out = [disk(0, TURN, 0.0), disk(0, TURN, 1.0)]; al2 = np.r_[al[:-1], al + 2 * np.pi]
    for j in range(-int(zero.max()) - 1, int(N.max()) + 1):
        x, y = j + zero, N - j - zero                                               # lines away from the inner and from the outer rim
        x, y = (part(x) if j == 0 else lie(x)), (part(y) if j == n0 else lie(y))
        on = np.minimum(x, y) > TOUCH
        if not on.any(): continue
        w = np.array([np.interp(q / n, c, v) for q, n, c in zip(np.where(x < N / 2, x, N - y), N, u)])
        if on.all(): i = int(j * 0.618 * na) % na; out.append(disk(0, np.r_[al[i:-1], al[:i + 1]], np.r_[w[i:-1], w[:i + 1]])); continue   # starts scattered
        i = int(np.flatnonzero(~on)[0]); w2 = np.r_[w[:-1], w]; e = np.diff(np.r_[0, np.r_[on[:-1], on][i:i + na].astype(int), 0])
        out += [disk(0, al2[i + a:i + b], w2[i + a:i + b]) for a, b in zip(np.flatnonzero(e == 1), np.flatnonzero(e == -1)) if b - a > 20]
    return out


# ---- forms partly hidden by the gas ----------------------------------------------------------------------------------
def depth(curve, X, Y):
    """Signed distance to a closed curve, positive inside."""
    Q = np.column_stack([X.ravel(), Y.ravel()]); d = cKDTree(_dense(curve, 0.1)).query(Q)[0]
    return np.where(Path(curve).contains_points(Q), d, -d).reshape(X.shape)


def both(a, b, ease=0.3, grow=0.0):
    """Depth inside both of two forms; the corner between them is eased, more so further in."""
    w = ease + grow * np.maximum(np.minimum(a, b), 0); return (a + b) / 2 - np.sqrt(((a - b) / 2) ** 2 + w * w)


def nest(D, X, Y, near, far, tone=1.0):
    """Whole closed lines filling D > 0 (mm of depth): ``near`` apart at the outline, opening steadily to ``far`` at the
    heart, measured across the form at its deepest point. ``tone`` opens them from place to place."""
    r, c = np.unravel_index(np.argmax(D), D.shape); q = np.arange(-60, 60, 0.02); at = RegularGridInterpolator((Y[:, 0], X[0]), D, bounds_error=False, fill_value=-1)
    through = [at(np.array([Y[r, c], X[r, c]]) + q[:, None] * [np.sin(t), np.cos(t)]) for t in np.linspace(0, np.pi, 24, endpoint=False)]
    cut = np.sort(min(((e > 0).sum(), i, e) for i, e in enumerate(through))[2])     # the shortest way across
    cut = cut[cut > 0]; half = np.arange(len(cut)) * 0.01                     # half of the width already filled at this depth
    n = np.r_[0, np.cumsum(np.diff(half) / (near + (far - near) * half[1:] / half[-1]))]
    F = np.where(D < 0, D / near, np.interp(D, np.r_[0, cut], np.r_[0, n])) / tone
    F = np.where(F > 0, F * (np.floor(F.max() - 0.2) + 0.45) / F.max(), F)      # so that the last loop closes the heart
    return level_lines(F, X, Y, np.arange(0, F.max()), minlen=2.0)


# ---- the sky -------------------------------------------------------------------------------------------------------
def source(b):
    """Where on the plane behind the hole a ray of impact parameter b (M) lands: exact bending."""
    a = 2 * _sweep(b) - np.pi; return b * np.cos(a) - PLANE * np.sin(a)


def sky(X, Y, away):
    """Even, level rulings on a plane behind the hole, seen through the lens, plus the smoothest change (Laplace) that
    makes the figure's outline one of the lines. ``away`` is the distance to the figure (mm, negative inside)."""
    x, y = (X - C[0]) / S, (Y - C[1]) / S; b = np.hypot(x, y); t = np.linspace(5.6, b.max() + 1, 900)
    F = np.interp(b, t, source(t)) * y / np.maximum(b, 1e-9) * S / RULE
    free = away > 0; free[[0, -1]] = free[:, [0, -1]] = False; idx = -np.ones(F.shape, int); idx[free] = np.arange(free.sum())
    r, c = np.nonzero(free); k = idx[r, c]; diag, rhs, rows, cols = np.zeros(len(k)), np.zeros(len(k)), [], []
    for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        m = (r + dr, c + dc); j = idx[m]; a = j >= 0; rows.append(k[a]); cols.append(j[a])
        th = np.where(away[m] <= 0, np.clip(away[r, c] / np.maximum(away[r, c] - away[m], 1e-9), 0.05, 1), 1.0)   # where between the nodes the outline runs
        diag += 1 / th; edge = ~a & (away[m] <= 0); rhs[edge] -= ((1 - th) * F[r, c] + th * F[m])[edge] / th[edge]
    A = coo_matrix((np.r_[diag, -np.ones(sum(map(len, rows)))], (np.r_[k, np.concatenate(rows)], np.r_[k, np.concatenate(cols)]))).tocsc()
    D = np.zeros(F.shape); D[free] = splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True)).solve(rhs)
    return np.where(away > 0, F + D, np.nan), np.where(away > 0, D, np.nan)


MOAT = 1.7                                  # white between a form and what passes in front of it, mm
HALO = 1.2                                  # white between the figure and the sky, mm


def chain(q):
    """The same strokes, ordered and turned so that the pen's lifted way is short."""
    q = list(q); out = [q.pop(0)]
    while q:
        e = out[-1][-1]; d = [min(np.hypot(*(c[0] - e)), np.hypot(*(c[-1] - e))) for c in q]; c = q.pop(int(np.argmin(d)))
        out.append(c if np.hypot(*(c[0] - e)) <= np.hypot(*(c[-1] - e)) else c[::-1])
    return out


def piece():
    rim_in, rim_out, g_in, g_out = disk(0, TURN, 0.0), disk(0, TURN, 1.0), disk(1, TURN, 0.0), disk(1, TURN, 1.0)
    X, Y = grid((100, 20, 215, 150), 900); below = Y < C[1] + (X - C[0]) * np.tan(ROLL)
    hole = BC * S - np.hypot(X - C[0], Y - C[1]); over, under = depth(rim_in, X, Y) - MOAT, -depth(rim_out, X, Y) - MOAT
    bearing = np.mod(np.arctan2(Y - C[1], X - C[0]) - ROLL + np.pi / 2, 2 * np.pi); g = light(1, TURN, 0.5)
    dark = nest(np.where(over > -5, both(hole, over, 0.3, 0.012), -9), X, Y, 0.5, 0.54)
    dark += nest(np.where(below, both(hole, under, 0.3, 0.012), -9), X, Y, 0.5, 0.54)
    smile = both(both(depth(g_out, X, Y), -depth(g_in, X, Y), 0.15, 0.04), under, 1.0, 0.06)
    ghost = nest(np.where(below, smile, -9), X, Y, 0.6, 0.72, 1 + 0.5 * np.interp(bearing, TURN, g / g.max()))
    X, Y = grid((-60, -50, 327, 230), 900); below = Y < C[1] + (X - C[0]) * np.tan(ROLL)
    away = -np.maximum(depth(rim_out, X, Y), np.where(below, depth(g_out, X, Y), -99)) - HALO
    U, D = sky(X, Y, away); lev = np.arange(np.floor(np.nanmin(U)), np.nanmax(U) + 1)
    rules = [d[a:b] for q in level_lines(U, X, Y, lev[lev != 0], minlen=8) for d in [_dense(q, 0.2)]              # no crumbs in the corners
             for a, b in runs(((d > -0.5) & (d < [267.5, 180.5])).all(1)) if b - a > 40]
    return {"layers": [("sky", BLUE, chain(rules)), ("gas and shadow", BLACK, chain(dark + ghost + gas()))],
            "bounds": (0, 0, 267, 180)}
