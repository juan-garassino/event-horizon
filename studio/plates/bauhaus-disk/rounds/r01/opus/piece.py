"""BAUHAUS DISK / opus: SEEN TWICE. A finite disk (6M to 30M) at 80 degrees, reduced to dome, slab, hat and bulb.
Units M = 1; 1 M = 5 mm on paper; origin at the sheet centre. The camera is rolled 30 degrees."""
from lens import *
from forms import *
from scipy.interpolate import CubicSpline

S = 5.0                                   # mm per M
FX, FY = 133.5 / S, 90.0 / S              # half frame, so the aspect is 267 : 180
PITCH = 0.55 / S                          # solid fill
C = np.array([15.0, -4.0]) / S            # centre of the hole on the sheet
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
off_bar = lambda p: np.maximum(above(p), below(p))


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


def solid(corners, along):
    """Convex polygon filled with lines parallel to `along`, inset by half a pitch, plus its outline."""
    P = np.array(corners); nrm = np.array([-along[1], along[0]]); h = P @ nrm; m = max(int(round(np.ptp(h) / PITCH)), 1)
    out = [np.vstack([P, P[:1]])]
    for k, y in enumerate(np.linspace(h.min(), h.max(), m + 1)[1:-1]):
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


def piece():
    lens80 = Lens(80, True)
    al = np.linspace(0, 2 * np.pi, 2881)
    knots = np.r_[np.load(TABLES / "wide80_n0.npz")["alpha"], 2 * np.pi]
    def ring(n, r):                                         # table nodes in alpha joined by a periodic cubic
        b = lens80.b(n, knots, np.full_like(knots, r)); b[-1] = b[0]; b = CubicSpline(knots, b, bc_type="periodic")(al)
        return to_page(np.column_stack([b * np.sin(al), -b * np.cos(al)]))
    # one body at r = 20M, seen twice: its two images lie on one line through the centre (each ray stays in a plane).
    # That line is chosen vertical on the sheet: 30 degrees off the disk's own axis.
    b_dir = lens80.b(0, np.array([np.pi + ROLL]), np.array([R_BODY]))[0]
    b_gh = lens80.b(1, np.array([ROLL]), np.array([R_BODY]))[0]
    P0, P1 = C + [0, b_dir], C - [0, b_gh]
    assert np.hypot(*(ring(0, R_BODY) - P0).T).min() < 0.03 and np.hypot(*(ring(1, R_BODY) - P1).T).min() < 0.03
    D0, D1 = 5.0 / S, 2.75 / S
    free = [frame, outside(P0, D0 + GAP), outside(P1, D1 + GAP)]

    # blue: direct image of the far half, r = 6M ... 30M. red: ghost image, the same radii below the slab.
    radii = R_IN * (R_OUT / R_IN) ** (np.arange(25) / 24); radii[0] += 1e-6
    k = np.argmin(abs(radii - R_BODY)); radii[k] = R_BODY
    blue = cut([ring(0, r) for r in radii], above, *free)
    red = cut([ring(1, r) for r in radii[::2]], below, *free) + cut([ring(1, R_OUT - 1e-6)], above, frame)
    blue += disc(P0, D0); red += disc(P1, D1)

    # black slab = near half of the disk; solid where the gas recedes, bare paper where it approaches
    F = np.array([[-FX, -FY], [FX, -FY], [FX, FY], [-FX, FY]]) * (1 - 1e-4)
    slab = clip_poly(clip_poly(F, N, C @ N), -N, -(C @ N - BAR))
    dark = clip_poly(slab, np.array([-1.0, 0]), -C[0])
    black = solid(dark, U)
    for h in (0.0, -BAR):                                   # the bright arm is only its two edges
        e = C + h * N; black += cut([np.array([e - 60 * U, e + 60 * U])], frame, lambda p: C[0] - p[:, 0])
    # dome = shadow, 3 sqrt 3 M, cut by the slab
    black += cut(disc(C, BC), lambda p: above(p) - GAP)
    q = local(np.array([C]))[0]; w = np.sqrt(BC**2 - GAP**2)
    black.append(to_page(np.array([[-w, GAP], [w, GAP]])))
    # circle tangent to the crown of the hat; vertical sight line through the two images
    R_BIG = lens80.b(0, np.array([np.pi]), np.array([R_OUT]))[0]
    black += cut([arc(C, R_BIG)], off_bar, *free)
    black += cut([np.array([[C[0], -FY], [C[0], FY]])], off_bar, outside(C, BC + 3 * GAP), *free)
    # the hole in plan at the same scale, standing on a rule: 2M solid, then 3M and 6M: a small echo of the dome.
    # The 6M arc touches the right edge of the sheet and kisses the big circle.
    qx = FX - 6.0; Q = np.array([qx, C[1] - np.sqrt((R_BIG + 6.0) ** 2 - (qx - C[0]) ** 2)])
    m = int(round(2.0 / PITCH))
    black += [arc(Q, 2.0 * k / m, 0, 180)[::1 if k % 2 else -1] for k in range(m, 0, -1)]
    black += cut([arc(Q, 3.0, 0, 180), arc(Q, 6.0, 0, 180), np.array([Q - [6.0, 0], Q + [6.0, 0]])], frame)
    print("Q mm", Q * S)
    print("b direct, ghost, big", b_dir, b_gh, R_BIG)
    z = [lens80.flux(0, np.array([a]), np.array([10.0]))[1][0] for a in (np.pi / 2, 3 * np.pi / 2)]
    print("1+z right, left at 10M", z, "flux ratio", (z[0] / z[1]) ** 4)
    return {"layers": [("far half, direct", BLUE, blue), ("ghost", RED, red), ("shadow, slab, rules", BLACK, black)],
            "bounds": (-FX, -FY, FX, FY)}
