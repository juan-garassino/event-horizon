"""PORTRAIT OF A HOLE, round 4: one engraving, every line whole.

World units are millimetres on the 267 x 180 plate. Seen from the hole's centre every true edge (shadow, rims of the disk,
ghost image) is one radius per bearing, b(al), so all lines here are such curves: they close up where it is dark and open
where it is light. What passes behind the disk lies down along the disk's edge; nothing stops against another line."""
from lens import *
from field import *
from scipy.interpolate import RectBivariateSpline, PchipInterpolator
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

S, C, ROLL = 6.15, np.array([146.0, 84.0]), np.radians(16)     # mm per M, the hole's centre, the tilt of the disk
R_IN, R_OUT, INCL = 6.0, 15.0, np.radians(69)
BLUE, GAS = "#1f3f77", "#8a3a1c"            # the sky, the glowing gas; black is kept for the hole alone
PLANE = 13.0                                # the ruled sky stands this far (M) behind the hole
RULE = 1.8                                  # its ruling, mm on the page where nothing bends it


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
    """b(al, r) for the direct image and the ghost, by quadrature of the photon orbit (from round 2)."""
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
NA = 2880
AL = np.linspace(0, 2 * np.pi, NA + 1)      # bearing round the hole: 0 near side, 90 receding limb, 180 far side, 270 approaching limb


def edge(n, r):
    """b (M) at every bearing for gas at radius r; n = 0 direct image, 1 ghost."""
    return B[n].ev(np.mod(AL, 2 * np.pi), np.broadcast_to(r, AL.shape))


def page(rho, al=AL):
    """Page points at rho (M) from the hole's centre, bearing al."""
    a = al + ROLL - np.pi / 2; return C + S * np.asarray(rho)[..., None] * np.stack([np.cos(a), np.sin(a)], -1)


def light(n, al, r):
    r = np.maximum(r, R_IN + 1e-6); b = B[n].ev(np.mod(al, 2 * np.pi), r); z = redshift_vec(r, al, INCL, 1.0, b)
    return np.nan_to_num(flux_observed_vec(r, 1.0, z))


# ---- how a line meets an edge --------------------------------------------------------------------------------------
def lie(x, ease):
    """Distance from an edge, eased: a line on its way behind the edge bends and lies down along it instead."""
    return np.where(x < -ease, 0.0, np.where(x > ease, x, (x + ease) ** 2 / (4 * ease)))


def lean(rho):
    """Cosine of the angle between an edge and the circles round the hole: turns radial distance into true distance."""
    return 1 / np.hypot(1, np.gradient(rho, AL, edge_order=2) / rho)


def spans(rho, on):
    """The closed curve rho(al), or, where ``on`` is not everywhere true, its whole runs between two joins."""
    if on.all():
        i = int(0.618 * rho[0] * 977) % NA; return [page(np.r_[rho[i:-1], rho[:i + 1]], np.r_[AL[i:-1], AL[:i + 1] + 2 * np.pi])]
    i = int(np.flatnonzero(~on)[0]); roll = lambda e: np.r_[e[i:-1], e[:i + 1]]
    al = np.r_[AL[i:-1], AL[:i + 1] + 2 * np.pi]; r = roll(rho); return [page(r[a:b], al[a:b]) for a, b in runs(roll(on)) if b - a > 40]


# ---- the gas -------------------------------------------------------------------------------------------------------
# Strands that join the RINGS whole lines at each bearing: (degrees, on the outer rim, on the inner rim). They follow the
# Doppler light: none on the limb that comes towards us, most on the one that recedes, spread over long stretches of rim.
RINGS = 22
STRANDS = np.array([(0, 4, 0), (15, 5.5, 0.2), (30, 7.5, 0.5), (45, 10, 0.9), (60, 14, 1.5), (75, 20.5, 2.3), (90, 28.5, 3.3), (105, 31, 4), (120, 28, 4.2), (135, 23, 3.9),
                    (150, 18.3, 3.2), (165, 14, 2.4), (180, 10.4, 1.6), (195, 7.7, 0.9), (210, 5.3, 0.3), (225, 3.3, 0), (240, 1.6, 0), (255, 0.5, 0), (270, 0, 0), (300, 0, 0), (330, 1, 0), (345, 2.4, 0)])
SWELL = 0.15                                # on the dark side lines close up two by two, by this share of their spacing
EASE, TOUCH = 1.00, 0.08                    # a strand lies down over this many line spacings, and ends this near the rim (mm): one ink


def gas(nv=420):
    """Every line of the direct image. u counts lines across the disk from the inner rim, closer where the gas is dim. Whole
    lines go all the way round; a strand leaves a rim tangentially where the light fades, runs round the dark side with the
    gas and lies down on the same rim again. No line ends inside the disk."""
    r = np.linspace(R_IN, R_OUT, nv); b = np.stack([edge(0, q) for q in r], 1)
    d = np.gradient(b, r, axis=1) * np.stack([lean(b[:, i]) for i in range(nv)], 1)
    F = np.stack([light(0, AL, np.full_like(AL, q)) for q in r], 1); F /= F.max()
    u = d / (1 + 1.3 * F); u = np.c_[np.zeros(NA + 1), np.cumsum((u[:, 1:] + u[:, :-1]) / 2, axis=1)]; u /= u[:, -1:]
    table = np.vstack([STRANDS - [360, 0, 0], STRANDS, STRANDS + [360, 0, 0]])
    wrap = lambda c: gaussian_filter1d(PchipInterpolator(table[:, 0], table[:, c])(np.degrees(AL[:-1])), 5 * NA / 360, mode="wrap")
    more, zero = (np.maximum(np.r_[q, q[0]] - q.min(), 0) for q in (wrap(1), wrap(2))); n0, N = RINGS, RINGS + more + zero
    late = lambda q: EASE * np.exp(-q / 1.5)                                       # so that the first strand leaves the rim where the count starts to rise
    out = [spans(b[:, 0], np.ones(NA + 1, bool))[0], spans(b[:, -1], np.ones(NA + 1, bool))[0]]
    for j in range(-int(zero.max()) - 1, int(N.max()) + 1):
        x, y = j + zero, N - j - zero                                               # lines away from the inner and from the outer rim
        bend = SWELL * (more + zero) / (more + zero).max() * (1 if j % 2 else -1); x, y = x + bend, y - bend
        x, y = lie(x - late(zero) * (j < 1), EASE), lie(y - late(more) * (j >= n0), EASE)
        rho = np.array([np.interp(q / n, c, e) for q, n, c, e in zip(np.where(x < N / 2, x, N - y), N, u, b)])
        on = np.minimum((rho - b[:, 0]) * lean(b[:, 0]), (b[:, -1] - rho) * lean(b[:, -1])) * S > TOUCH
        if on.any(): out += spans(rho, on)
    return out


# ---- the hole ------------------------------------------------------------------------------------------------------
RIM, HEART = 0.466, 0.55                    # pitch of the shadow's lines at its edge and at its heart, mm
GAP = 1.2                                   # white between the shadow and the disk that passes in front of it, mm
EYE, SLIT = 1.85, 0.45                      # the lines close on a short line this far (M) above the hole's centre, this long either way


def shadow():
    """The visible part of the true disc of radius 3 sqrt(3) M, filled with closed lines: its own outline first, then ever
    calmer ones, down to a short line at the heart. Close at the edge, opening steadily inwards; corners fade with depth."""
    rim = edge(0, R_IN); c = lean(rim); rho = rim - (GAP / S + lie((rim - BC) * c - GAP / S, 0.95)) / c
    z = (rho * np.exp(1j * (AL - np.pi / 2)) - 1j * EYE)[:-1]; w = z / SLIT; a = np.mod(np.angle(w + np.sqrt(w - 1) * np.sqrt(w + 1)), 2 * np.pi); i = np.argsort(a)
    n = 2048; t = np.linspace(0, 2 * np.pi, n, endpoint=False); f = np.fft.fft(np.interp(t, a[i], z[i].real, period=2 * np.pi) + 1j * np.interp(t, a[i], z[i].imag, period=2 * np.pi))
    m = np.maximum(np.abs(np.fft.fftfreq(n, 1 / n)) - 1, 0)
    def line(s): return (1 - s) * SLIT * np.cos(t) + s * np.fft.ifft(f * s ** (0.5 * m))
    level, s, high = [], 1.0, abs(line(1.0)[n // 4]) * S
    while s * high > 0.3:
        level.append(s); q = line(s); d = (line(s + 1e-4) - line(s - 1e-4)) / 2e-4; h = np.gradient(np.r_[q[-2:], q, q[:2]])[2:-2]
        apart = np.abs((d * np.conj(1j * h / np.abs(h))).real) * S; s -= (RIM + (HEART - RIM) * (1 - s)) / np.percentile(apart, 8 + 35 * (1 - s) ** 2)
    level = 1 - (1 - np.array(level)) * (1 - 0.22 / high) / (1 - level[-1])                      # the last one closes the heart
    turn = np.exp(1j * ROLL); return [np.column_stack([v.real, v.imag]) for q in map(line, level) for v in [(np.r_[q, q[0]] + 1j * EYE) * turn * S + C[0] + 1j * C[1]]]


def ring_lines():
    """Between the shadow and the disk: the two edges of the ghost's upper arc, half a millimetre apart over the top and wider
    at the sides, then sky drawn out into arcs round the hole. All of them pass behind the near side of the disk, so they
    lie down along its inner rim."""
    rim = edge(0, R_IN); c = lean(rim); glow, blue = [], []
    for v in (0.0, 1.0):
        x = lie((rim - edge(1, R_IN + v * (R_OUT - R_IN))) * c, 1.35 - 0.1 * v); glow += spans(rim - x / c, x * S > 0.05)
    far = edge(1, R_OUT); wide = np.interp(np.abs(AL - np.pi), [0, 1.2, 9], [0, 1.2, 1.2]) + np.pi; wide = np.interp(wide, AL, rim - far)      # the gap, held where the rim turns in
    wide = gaussian_filter1d(wide[:-1], 8 * NA / 360, mode="wrap"); wide = np.r_[wide, wide[0]] / 1.52
    for k, d in enumerate(np.cumsum(np.linspace(0.20, 0.29, 6))):
        x = lie((rim - far - d * wide) * c, 1.3 - 0.09 * k); blue += spans(rim - x / c, x * S > 0.05)
    return glow, blue


GHOST = 9                                   # orbits drawn in the ghost


def ghost():
    """The second image of the disk, seen under its near side. Its orbits come out from behind the disk's outer rim and go back."""
    rim = edge(0, R_OUT); c = lean(rim); out = []; under = np.cos(AL) > 0
    for v in np.linspace(0, 1, GHOST):
        x = lie(np.where(under, (edge(1, R_IN + v * (R_OUT - R_IN)) - rim) * c, -9), 0.30 + 0.35 * v); out.append((rim + x / c, x))
    return [q for rho, x in out for q in spans(rho, x * S > 0.05)], out[-1][0]


# ---- the sky -------------------------------------------------------------------------------------------------------
HALO = 0.70                                 # white between the figure and the sky, mm (the first line stands a little further out)
FADE = 8.0                                  # the stretch round the figure dies away over about this distance (M)
LEVEL = np.radians(12)                      # the tilt of the ruling


def source(b):
    """Where on the plane behind the hole a ray of impact parameter b (M) lands: exact bending."""
    a = 2 * _sweep(b) - np.pi; return b * np.cos(a) - PLANE * np.sin(a)


def outside(q, outline):
    """True for a line of the sky, false for its mirror image inside the figure."""
    d = q - C; return np.median(np.hypot(*d.T) / S - np.interp(np.mod(np.arctan2(d[:, 1], d[:, 0]) - ROLL + np.pi / 2, 2 * np.pi), AL, outline)) > 0


def sky(outline):
    """Even rulings on a plane behind the hole, seen through the exact lens. The one change: the ring on which the point
    straight behind the hole is seen (Einstein's, 9.6 M) is stretched to the figure's outline, so that no line meets it; the
    stretch D dies away smoothly with distance (Laplace, damped by FADE)."""
    X, Y = grid((-90, -80, 357, 260), 900); x, y = (X - C[0]) / S, (Y - C[1]) / S; rho = np.hypot(x, y); al = np.mod(np.arctan2(y, x) - ROLL + np.pi / 2, 2 * np.pi)
    t = np.linspace(5.6, rho.max() + 3, 1200); land = source(t); ein = np.interp(0, land, t)
    R = np.interp(al, AL, outline); out = rho > R; free = out.copy(); free[[0, -1]] = free[:, [0, -1]] = False
    idx = -np.ones(X.shape, int); idx[free] = np.arange(free.sum()); r, c = np.nonzero(free); k = idx[r, c]
    away = rho - R; diag, rhs, rows, cols = np.full(len(k), ((X[0, 1] - X[0, 0]) / S / FADE) ** 2), np.zeros(len(k)), [], []
    for dr, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        m = (r + dr, c + dc); j = idx[m]; a = j >= 0; rows.append(k[a]); cols.append(j[a])
        th = np.where(~out[m], np.clip(away[r, c] / np.maximum(away[r, c] - away[m], 1e-9), 0.05, 1), 1.0)
        diag += 1 / th; e = ~out[m]; rhs[e] += ((R - ein)[r, c] / th)[e]
    A = coo_matrix((np.r_[diag, -np.ones(sum(map(len, rows)))], (np.r_[k, np.concatenate(rows)], np.r_[k, np.concatenate(cols)]))).tocsc()
    D = np.where(out, 0.0, R - ein); D[free] = splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True)).solve(rhs)
    F = np.interp(rho - D, t, land) * np.sin(np.arctan2(y, x) - LEVEL) * S / RULE
    k = np.arange(np.abs(F).max() + 1); lev = k + 0.03 + 0.32 * np.exp(-0.9 * k); lev = np.r_[-lev[::-1], lev]      # a little closer by the axis, so no white wedge opens at the tips
    return [smooth(q, 2.5) for q in level_lines(F, X, Y, lev, minlen=8) if outside(q, outline)]


def chain(q):
    """The same strokes, ordered and turned so that the pen's lifted way is short."""
    q = list(q); out = [q.pop(0)]
    while q:
        e = out[-1][-1]; d = [min(np.hypot(*(c[0] - e)), np.hypot(*(c[-1] - e))) for c in q]; c = q.pop(int(np.argmin(d)))
        out.append(c if np.hypot(*(c[0] - e)) <= np.hypot(*(c[-1] - e)) else c[::-1])
    return out


def piece():
    below, outline = ghost(); arc, inner_sky = ring_lines()
    rules = [d[a:b] for q in sky(outline + HALO / S) for d in [densify(q, 0.2)]
             for a, b in runs(((d > -0.5) & (d < [267.5, 180.5])).all(1)) if b - a > 40 and (np.abs(d[a:b] - [133.5, 90]) < [132.9, 89.4]).all(1).any()]                 # no line that only grazes the frame
    return {"layers": [("sky", BLUE, chain(rules + inner_sky)), ("gas", GAS, chain(arc + below + gas())), ("shadow", BLACK, chain(shadow()))],
            "bounds": (0, 0, 267, 180)}
