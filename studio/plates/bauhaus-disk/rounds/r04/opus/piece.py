"""BAUHAUS DISK / opus r04: ONE DISK, TWICE. The bent image (80 degrees, camera rolled 30) and the same disk from above.
Units M = 1; 1 M = S mm on paper; origin at the sheet centre. No hatch anywhere: the disk is made of its own rings
(isoradials), the shadow of circles. A ring changes pen where the near receding quarter begins."""
from lens import *
from forms import *
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

S = 5.8                                   # mm per M
FX, FY = 133.5 / S, 90.0 / S
R_IN, R_BODY, R_OUT, DR, DK = 6.0, 12.0, 24.0, 0.75, 0.5   # DR blue and red ring step, DK black ring step
ROLL = np.radians(30)
U, N = np.array([np.cos(ROLL), np.sin(ROLL)]), np.array([-np.sin(ROLL), np.cos(ROLL)])
Q = np.array([FX - R_IN, -FY + R_IN])     # plan of the hole: its 6M circle touches the right and the bottom frame ...
CX = 7.7 / S
C = np.array([CX, Q[1] + np.sqrt((R_BODY + R_IN) ** 2 - (Q[0] - CX) ** 2)])   # ... and the 12M circle round the hole
PITCH, GAP = 0.52 / S, 1.1 / S
K = R_IN / R_OUT                          # the plan is drawn at a quarter scale, so its 24M rim has the size of 6M in the image
D0, D1 = 5.0 / S, 2.75 / S                # the body's two images

to_page = lambda q: C + q[:, :1] * U + q[:, 1:] * N
local = lambda p: np.column_stack([(p - C) @ U, (p - C) @ N])
frame = lambda p: np.minimum(FX - np.abs(p[:, 0]), FY - np.abs(p[:, 1])) + 1e-6
outside = lambda c, r: (lambda p: np.hypot(*(p - c).T) - r)
polar = lambda p: (np.mod(np.arctan2(local(p)[:, 0], -local(p)[:, 1]), 2 * np.pi), np.hypot(*(p - C).T))   # image angle, b


def cut(strokes, *fs):
    """Keep the parts where every signed function is positive; ends are interpolated onto the zero."""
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
        strokes = [q for q in out if length([q]) > 0.2]
    return strokes


def arc(c, r, a0=0.0, a1=360.0, n=721):
    t = np.radians(np.linspace(a0, a1, n)); return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def disc(c, r):
    m = int(round(r / PITCH)); return [arc(c, r * k / m) for k in range(m, 0, -1)]


def exact_b(a, r, incl=np.radians(80)):
    """Near side of the direct image by quadrature of (du/dphi)^2 = 1/b^2 - u^2 (1 - 2u); the table is off there."""
    want = np.arccos(np.cos(a) / np.sqrt(np.cos(a) ** 2 + 1 / np.tan(incl) ** 2))
    swept = lambda b: quad(lambda u: 1 / np.sqrt(1 / b**2 - u * u * (1 - 2 * u)), 0, 1 / r, epsabs=1e-10)[0]
    return brentq(lambda b: swept(b) - want, 0.05, 0.9999 * r / np.sqrt(1 - 2 / r), xtol=1e-9)


def piece():
    L = Lens(80, True)
    knots = np.r_[np.load(TABLES / "wide80_n0.npz")["alpha"], 2 * np.pi]
    al = np.linspace(0, 2 * np.pi, 2881)
    def rim(n, r):                                          # b(alpha) of one isoradial, periodic cubic through the table
        r = float(np.clip(r, L.r[0] + 1e-6, None)); b = L.b(n, knots, np.full_like(knots, r)); b[-1] = b[0]
        if n == 0:
            for i in np.flatnonzero(b < 6.0):
                if np.cos(knots[i]) > 0: b[i] = exact_b(knots[i], r)
            b[-1] = b[0]
        return CubicSpline(knots, b, bc_type="periodic")
    pts = lambda f, a: np.column_stack([f(a) * np.sin(a), -f(a) * np.cos(a)])
    radii = np.arange(R_IN, R_OUT + 1e-9, DR); fine = np.arange(R_IN, R_OUT + 1e-9, DK)
    direct = {r: rim(0, r) for r in sorted({*radii, *fine})}; ghost = {r: rim(1, r) for r in radii}
    b6, b24 = direct[radii[0]], direct[radii[-1]]
    beyond = lambda p: polar(p)[1] - b24(polar(p)[0])       # outside the direct image of the disk
    within = lambda p: b6(polar(p)[0]) - polar(p)[1]        # inside its inner edge

    # the body at 12M: direct image straight above the hole, ghost straight below (one ray plane, vertical on the sheet)
    P0, P1 = C + [0, direct[R_BODY](np.pi + ROLL)], C - [0, ghost[R_BODY](ROLL)]
    free = [outside(P0, D0), outside(P1, D1)]

    # blue: closed rings, equal steps of 0.75M. They run from the node line on the right, over the top, round the left
    # and in front of the hole to the sight plane; the remaining sector (near, receding) is the black blade
    a_axis, a_node = -ROLL, np.pi / 2
    sweep = np.linspace(a_node, 2 * np.pi + a_axis, 2400)
    blue = cut([to_page(pts(direct[r], sweep))[::-1 if i % 2 else 1] for i, r in enumerate(radii)], free[0]) + disc(P0, D0)
    # black: the near quarter where the gas recedes, made of the same family at 2/3 of the step; every second blue ring
    # runs straight on as every third black one. The rings crowd at the seam and open towards the tip by themselves
    sec = np.linspace(a_axis, a_node, 900)
    black = [to_page(pts(direct[r], sec))[::-1 if i % 2 else 1] for i, r in enumerate(fine)]
    black += [to_page(np.vstack([pts(direct[r], np.array([a])) for r in fine])) for a in (a_axis, a_node)]

    # red: the ghost image, same radii, wherever the disk does not stand in front of it; one thread above the hole
    red = cut([to_page(pts(ghost[r], al))[::-1 if i % 2 else 1] for i, r in enumerate(radii)], beyond, free[1])
    red += cut([to_page(pts(ghost[R_OUT], al))], within) + disc(P1, D1)

    # the shadow, one disc of radius 3 sqrt 3 M, sliced by the disk that passes in front
    # one set of concentric circles, hidden where the disk stands in front, so both pieces read as one round body
    near = np.linspace(-1.45, 1.45, 1500); e6, e24 = pts(b6, near), pts(b24, near)
    lo6 = lambda q: np.interp(q[:, 0], e6[:, 0], e6[:, 1]); lo24 = lambda q: np.interp(q[:, 0], e24[:, 0], e24[:, 1])
    upper = lambda p: local(p)[:, 1] - lo6(local(p)) - GAP
    lower = lambda p: lo24(local(p)) - GAP - local(p)[:, 1]
    hole = lambda p: BC + 1e-6 - np.hypot(*(p - C).T)
    m = int(round(BC / PITCH))
    for side, edge, a in ((upper, e6 + [0, GAP], -60), (lower, e24 - [0, GAP], 120)):
        black += cut([arc(C, BC * k / m, a, a + 360)[::-1 if k % 2 else 1] for k in range(m, 0, -1)], side) + cut([to_page(edge)], hole)

    # rule: the plane of both light paths, outside the two images only
    top, foot = C[1] + b24(np.pi + ROLL), C[1] - ghost[R_OUT](ROLL)
    black += [np.array([[C[0], FY], [C[0], top]]), np.array([[C[0], foot], [C[0], -FY]])]
    # the orbit r = 12M unbent, behind everything
    ring12 = cut([arc(C, R_BODY, -270, 90)], beyond); black += ring12
    # plan: the same disk from above at a quarter scale, same rings, same black quarter, same body, the horizon 2M solid
    seam = np.arctan(np.tan(a_axis) * np.cos(np.radians(80)))            # disk azimuth of the sight plane
    plan = lambda r, f: Q + K * r * (np.sin(f)[:, None] * U - np.cos(f)[:, None] * N)
    B = plan(R_BODY, np.array([np.pi + seam]))[0]; off = outside(B, D1)
    blue += cut([plan(r - 1e-4, np.linspace(a_node, 2 * np.pi + seam, 900))[::-1 if i % 2 else 1] for i, r in enumerate(radii)], off) + disc(B, D1)
    black += [plan(r - 1e-4, np.linspace(seam, a_node, 400))[::-1 if i % 2 else 1] for i, r in enumerate(fine)]
    black += [np.vstack([plan(r, np.array([f])) for r in (R_IN, R_OUT - 1e-4)]) for f in (seam, a_node)] + disc(Q, 2 * K)
    ext = np.vstack(blue + black)
    print("C mm", C * S, "Q", Q * S, "dots", P0 * S, P1 * S, "disk extent", ext.min(0) * S, ext.max(0) * S, "12M pieces", len(ring12))
    print("near b at axis 6,24:", b6(ROLL), b24(ROLL), "crown", b24(np.pi), "ghost 6,24 down", ghost[6.0](ROLL), ghost[24.0](ROLL))
    return {"layers": [("disk, direct image", BLUE, blue), ("disk, ghost image", RED, red), ("shadow, blade, rules", BLACK, black)],
            "bounds": (-FX, -FY, FX, FY)}
