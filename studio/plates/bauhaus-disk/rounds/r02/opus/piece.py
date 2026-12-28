"""BAUHAUS DISK / opus r02: SEEN TWICE, closed. A finite disk (6M to 30M) at 80 degrees around its shadow.
Units M = 1; 1 M = 5 mm on paper; origin at the sheet centre. The camera is rolled 30 degrees."""
from lens import *
from forms import *
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

S = 5.0                                   # mm per M
FX, FY = 133.5 / S, 90.0 / S              # half frame, so the aspect is 267 : 180
PITCH = 0.55 / S                          # solid fill
R_BIG = 14.8307                           # b of the 30M ring at its crown (asserted in piece())
Q = np.array([FX - 6.0, -FY + 6.0])       # small circle, radius 6M: touches the right and bottom frame ...
C = np.array([3.0, Q[1] + np.sqrt((R_BIG + 6.0) ** 2 - (Q[0] - 3.0) ** 2)])   # ... and the big circle round the hole
ROLL = np.radians(30)
U, N = np.array([np.cos(ROLL), np.sin(ROLL)]), np.array([-np.sin(ROLL), np.cos(ROLL)])
R_IN, R_OUT, R_BODY = 6.0, 30.0, 20.0
BAR = R_OUT * np.cos(np.radians(80))      # 5.21 M: how far the near half of the disk hangs below the centre line
GAP = 1.0 / S                             # white joint between neighbouring solids

to_page = lambda q: C + q[:, :1] * U + q[:, 1:] * N
local = lambda p: np.column_stack([(p - C) @ U, (p - C) @ N])
frame = lambda p: np.minimum(FX - np.abs(p[:, 0]), FY - np.abs(p[:, 1])) - 1e-4
outside = lambda c, r: (lambda p: np.hypot(*(p - c).T) - r)
above = lambda p: local(p)[:, 1]          # signed height over the slab's top edge
below = lambda p: -BAR - local(p)[:, 1]


def cut(strokes, *fs):
    """Keep the parts where every signed function is positive; ends are interpolated onto the zero, so cuts are exact."""
    for f in fs:
        out = []
        for q in strokes:
            q = densify(np.asarray(q, float), 0.03); v = f(q); cur = []
            for i in range(len(q)):
                if i and (v[i] > 0) != (v[i - 1] > 0):
                    x = q[i - 1] + (q[i] - q[i - 1]) * v[i - 1] / (v[i - 1] - v[i])
                    if v[i] > 0: cur = [x]
                    else: out.append(np.array(cur + [x])); cur = []
                if v[i] > 0: cur.append(q[i])
            if len(cur) > 1: out.append(np.array(cur))
        strokes = [q for q in out if length([q]) > 0.25]
    return strokes


def arc(c, r, a0=0.0, a1=360.0, n=721):
    t = np.radians(np.linspace(a0, a1, n)); return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def disc(c, r):
    """Solid disc: concentric circles at an exactly even pitch, rim included."""
    m = int(round(r / PITCH)); return [arc(c, r * k / m) for k in range(m, 0, -1)]


def graded(corners, along, p0, p1):
    """Convex polygon filled with lines parallel to `along`; the pitch grows evenly from p0 at the top edge to p1 at
    the bottom edge. Plus its outline."""
    P = np.array(corners); nrm = np.array([-along[1], along[0]]); h = P @ nrm; H = np.ptp(h)
    m = int(round(2 * H / (p0 + p1))); steps = np.linspace(p0, p1, m); steps *= H / steps.sum()
    out = [np.vstack([P, P[:1]])]
    for k, y in enumerate(h.max() - np.cumsum(steps)[:-1]):
        xs = []
        for a, b in zip(P, np.roll(P, -1, 0)):
            ha, hb = a @ nrm, b @ nrm
            if (ha - y) * (hb - y) < 0: xs.append((a + (b - a) * (y - ha) / (hb - ha)) @ along)
        if len(xs) == 2 and max(xs) - min(xs) > 2 * PITCH:
            e = np.array([[min(xs) + PITCH, y], [max(xs) - PITCH, y]])[::-1 if k % 2 else 1]
            out.append(e[:, :1] * along + e[:, 1:] * nrm)
    return out


def clip_poly(P, a, c):
    """Half plane p . a <= c of a convex polygon."""
    out = []
    for p, q in zip(P, np.roll(P, -1, 0)):
        dp, dq = p @ a - c, q @ a - c
        if dp <= 0: out.append(p)
        if dp * dq < 0: out.append(p + (q - p) * dp / (dp - dq))
    return np.array(out)


def exact_b(a, r, incl=np.radians(80)):
    """Direct image, near side: b of the ray that meets (r, a) on its way in, by quadrature of the photon orbit
    (du/dphi)^2 = 1/b^2 - u^2 (1 - 2u). The lens table is up to 1.5 degrees off here, where b is below 3 sqrt 3 M."""
    want = np.arccos(np.cos(a) / np.sqrt(np.cos(a) ** 2 + 1 / np.tan(incl) ** 2))
    swept = lambda b: quad(lambda u: 1 / np.sqrt(1 / b**2 - u * u * (1 - 2 * u)), 0, 1 / r, epsabs=1e-10)[0]
    return brentq(lambda b: swept(b) - want, 0.05, 0.9999 * r / np.sqrt(1 - 2 / r), xtol=1e-9)


def piece():
    lens80 = Lens(80, True)
    al = np.linspace(0, 2 * np.pi, 2881)
    knots = np.r_[np.load(TABLES / "wide80_n0.npz")["alpha"], 2 * np.pi]
    def ring(n, r):                                         # table nodes in alpha joined by a periodic cubic
        b = lens80.b(n, knots, np.full_like(knots, r)); b[-1] = b[0]
        for i in np.flatnonzero((b < 6.0) & (n == 0)):      # near side, seen across the hole
            if np.cos(knots[i]) > 0: b[i] = exact_b(knots[i], r)
        b = CubicSpline(knots, b, bc_type="periodic")(al)
        return to_page(np.column_stack([b * np.sin(al), -b * np.cos(al)]))
    # one body at r = 20M, seen twice: its two images lie on one line through the centre (each ray stays in a plane).
    # That line is chosen vertical on the sheet: 30 degrees off the disk's own axis.
    b_dir = lens80.b(0, np.array([np.pi + ROLL]), np.array([R_BODY]))[0]
    b_gh = lens80.b(1, np.array([ROLL]), np.array([R_BODY]))[0]
    P0, P1 = C + [0, b_dir], C - [0, b_gh]
    assert np.hypot(*(ring(0, R_BODY) - P0).T).min() < 0.03 and np.hypot(*(ring(1, R_BODY) - P1).T).min() < 0.03
    D0, D1 = 5.0 / S, 2.75 / S
    free = [frame, outside(P0, D0 + GAP), outside(P1, D1 + GAP)]

    # lower side of the bar: the dark arm's straight edge right of the axis, the 30M ring itself left of it
    edge = local(ring(0, R_OUT - 1e-6)); edge = edge[edge[:, 1] < 0]; edge = edge[np.argsort(edge[:, 0])]
    def under(p):
        q = local(p); rim = np.interp(q[:, 0], edge[:, 0], edge[:, 1], left=0.0)
        return np.where(p[:, 0] > C[0], below(p), rim - q[:, 1])
    clear = lambda p: np.maximum(above(p), under(p))

    # blue: direct image of the far half, r = 6M ... 30M. red: ghost image, the same radii below the slab.
    radii = R_IN * (R_OUT / R_IN) ** (np.arange(25) / 24); radii[0] += 1e-6
    k = np.argmin(abs(radii - R_BODY)); radii[k] = R_BODY
    inner = local(ring(0, radii[0])); inner = inner[inner[:, 1] < 0]; inner = inner[np.argsort(inner[:, 0])]
    gap6 = lambda p: np.where(p[:, 0] > C[0], above(p), above(p) - np.interp(local(p)[:, 0], inner[:, 0], inner[:, 1]))
    blue = cut([ring(0, r) for r in radii], above, *free)
    red = cut([ring(1, r) for r in radii[::2]], under, *free) + cut([ring(1, R_OUT - 1e-6)], gap6, frame)
    # the disk closes in front of the hole: the 6M edge, the body's own ring 20M and the 30M edge cross the white arm
    # on their true near-side paths and end on the edge of the dark arm
    blue += cut([ring(0, r) for r in radii[[0, k, 24]]], lambda p: -above(p), lambda p: C[0] - p[:, 0], frame)
    blue += disc(P0, D0); red += disc(P1, D1)

    # black slab = near half of the disk; solid where the gas recedes, bare paper where it approaches
    F = np.array([[-FX, -FY], [FX, -FY], [FX, FY], [-FX, FY]]) * (1 - 1e-4)
    slab = clip_poly(clip_poly(F, N, C @ N), -N, -(C @ N - BAR))
    dark = clip_poly(slab, np.array([-1.0, 0]), -C[0])
    black = graded(dark, U, 0.825 / S, 1.65 / S)
    # the shadow, 3 sqrt 3 M: right of the axis it stops 1 mm above the bar; left of the axis it runs down to 1 mm
    # above the disk's inner edge (the near side of the 6M ring), which is what really hides the rest of it
    low6 = lambda x: np.interp(x, inner[:, 0], inner[:, 1])
    in_hole = lambda p: BC + 1e-6 - np.hypot(*(p - C).T)
    open_ = lambda p: np.maximum(above(p) - GAP, np.minimum(above(p) - low6(local(p)[:, 0]) - GAP, C[0] - GAP - p[:, 0]))
    black += cut([q[::-1] if i % 2 else q for i, q in enumerate(arc(C, BC * k / 47, -60, 300) for k in range(47, 0, -1))], open_)
    # its lower outline: along the 6M edge, up the joint beside the dark arm, along the joint above the bar
    x = np.linspace(-BC, 0, 800); e = to_page(np.column_stack([x, low6(x) + GAP])); e = e[e[:, 0] < C[0] - GAP]
    corner = np.array([C[0] - GAP, C[1] + GAP / np.cos(ROLL) - GAP * np.tan(ROLL)])
    black += cut([np.vstack([e, [C[0] - GAP, e[-1, 1]], corner, to_page(np.array([[BC, GAP]]))])], in_hole)
    # the bright arm: only its node line, from the frame to the disk's inner edge at 6M
    x6 = inner[0, 0]; black += cut([np.array([C - 60 * U, C + x6 * U])], frame)
    # circle tangent to the crown of the hat; vertical sight line through the two images
    assert abs(lens80.b(0, np.array([np.pi]), np.array([R_OUT]))[0] - R_BIG) < 1e-3
    black += cut([arc(C, R_BIG)], clear, *free)
    black += cut([np.array([[C[0], -FY], [C[0], FY]])], clear, outside(C, BC + 3 * GAP), *free)
    # the hole in plan at the same scale: the solid 2M disc, sliced by the same diagonal, inside the 6M circle
    axis = lambda p: (p - Q) @ N
    m = int(round(2.0 / PITCH))
    for side, a in ((1, 30), (-1, 210)):
        black += cut([arc(Q, 2.0 * i / m, a, a + 180)[::1 if i % 2 else -1] for i in range(m, 0, -1)], lambda p: side * axis(p) - GAP / 2)
    w = np.sqrt(4.0 - GAP**2 / 4)
    black += [np.array([Q - w * U + h * N, Q + w * U + h * N]) for h in (GAP / 2, -GAP / 2)] + [arc(Q, 6.0 - 2e-4)]
    # the frame edge itself is drawn where the two widest rings leave the sheet
    top = max(q[:, 1][q[:, 0] > FX - 0.02].max() for q in blue if (q[:, 0] > FX - 0.02).any())
    black.append(np.array([[FX - 1e-4, dark[:, 1].max()], [FX - 1e-4, top]]))
    print("C mm", C * S, "Q mm", Q * S, "edge top mm", top * S)
    print("b direct, ghost, big", b_dir, b_gh, R_BIG)
    z = [lens80.flux(0, np.array([a]), np.array([10.0]))[1][0] for a in (np.pi / 2, 3 * np.pi / 2)]
    print("1+z right, left at 10M", z, "flux ratio", (z[0] / z[1]) ** 4)
    return {"layers": [("far half, direct", BLUE, blue), ("ghost", RED, red), ("shadow, slab, rules", BLACK, black)],
            "bounds": (-FX, -FY, FX, FY)}
