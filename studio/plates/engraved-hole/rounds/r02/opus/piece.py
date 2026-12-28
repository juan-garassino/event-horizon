"""PORTRAIT OF A HOLE: engraving, round 2. One rule for the gas: ink is missing light; the shadow is the darkest form.

World units are millimetres inside the 267 x 180 plate. Hole at C, S mm per M, rolled by ROLL. Every line on the disk
is an isoradial (gas at one radius, seen through the lens at 80 degrees). A line swells by passes PASS mm apart that
grow out of it and sink back into it; how many follows the true observed flux."""
from lens import *
from forms import *
from scipy.interpolate import RectBivariateSpline, interp1d
from scipy.integrate import quad

S, C, ROLL = 7.2, np.array([147.0, 87.0]), np.radians(16)
R_IN, R_OUT, INCL = 6.0, 15.0, np.radians(80)
PASS = 0.56                                # pitch of the passes that swell a line
HOLE = 0.482                               # pitch inside the shadow: the tightest the gate allows
BRIGHT, DEEP = 0.25, 0.74                  # ink of the brightest and the darkest gas, as a share of the shadow's ink
PLANE = 32.0                               # the stars stand this far (M) behind the hole
BLUE = "#1f3f77"
GOLD = 0.618034
STEP = 0.25


def _sweep(b, r=None):
    """Angle swept by a ray of impact parameter b from infinity to radius r (to its periastron when r is None)."""
    x, w = np.polynomial.legendre.leggauss(96); b = np.atleast_1d(b)[:, None]
    if r is not None and b.max() <= BC:
        u = (x + 1) / 2 / r; return (w / 2 / r / np.sqrt(1 / b ** 2 - u ** 2 + 2 * u ** 3)).sum(1)
    up = 1 / (2 * b / np.sqrt(3) * np.cos(np.arccos(-BC / b) / 3)); lo = 0 if r is None else np.sqrt(np.maximum(up - 1 / r, 0))
    s = lo + (np.sqrt(up) - lo) * (x + 1) / 2; u = up - s * s
    return (w / 2 * (np.sqrt(up) - lo) * 2 / np.sqrt(-(2 * u * u + (2 * up - 1) * u + (2 * up - 1) * up))).sum(1)


def exact_lens():
    """b(alpha, r) for the direct image and the ghost, by quadrature of the photon orbit (no table: the shared
    80 degree table jumps by 0.16 M near alpha = 82 and 278 degrees, which shows as a dent in the inner edge)."""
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


def unpage(p):
    q = (np.asarray(p) - C) / S; c, s = np.cos(ROLL), np.sin(ROLL)
    return np.column_stack([c * q[:, 0] + s * q[:, 1], -s * q[:, 0] + c * q[:, 1]])


def disk(n, al, v):
    r = R_IN + (R_OUT - R_IN) * np.broadcast_to(v, al.shape); b = B[n].ev(np.mod(al, 2 * np.pi), r)
    return page(np.column_stack([b * np.sin(al), -b * np.cos(al)]))


def light(n, al, v):
    r = np.maximum(R_IN + (R_OUT - R_IN) * np.broadcast_to(v, al.shape), R_IN + 1e-6)
    b = B[n].ev(np.mod(al, 2 * np.pi), r); z = redshift_vec(r, al, np.radians(80), 1.0, b)
    return np.nan_to_num(flux_observed_vec(r, 1.0, z))


_A, _V = np.meshgrid(np.linspace(0, 2 * np.pi, 361), np.linspace(0, 1, 60))
FMAX = light(0, _A.ravel(), _V.ravel()).max()


arc = lambda p: np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]


def normal(p):
    t = np.gradient(p, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-12)[:, None]
    return np.column_stack([-t[:, 1], t[:, 0]])


def ink(n, al, v):
    """Observed flux to ink. Brightest gas is nearly bare paper, unlit gas is DEEP. One smooth curve, no steps."""
    d = 1.0 - np.clip(light(n, al, v) / FMAX, 0, 1) ** 0.45
    return BRIGHT + (DEEP - BRIGHT) * np.clip(d / 0.80, 0, 1) ** 1.3


def leave(s, L, p):
    """0 on the parent line, 1 at its own place after L mm: leaves at a small clear angle, arrives tangentially."""
    return 1 - (1 - np.clip(s / L, 0, 1)) ** p


def rings(n, plan, dmin):
    """Isoradials. plan = [(v, parent v or None, step to the neighbours)]. A line with a parent grows out of it where
    the lens spreads the rings apart, and sinks back into it where they close up again."""
    turn = np.linspace(0, 2 * np.pi, 6001); out = []
    for c, (v, parent, h) in enumerate(plan):
        al = turn if parent is None or n else turn + np.pi; p = disk(n, al, v)
        if parent is None: out.append((p, al, np.full_like(al, v), True)); continue
        nr = normal(p); gap = np.min([np.abs(((disk(n, al, w) - p) * nr).sum(1)) for w in (v - h, v + h) if -1e-9 < w < 1 + 1e-9], axis=0)
        if parent > 1 - 1e-9 and v < 1e-9: gap = np.abs(((disk(n, al, 1.0) - p) * nr).sum(1))
        wrap = np.vstack([p, p[1:]]); AL = np.r_[al, al[1:] + 2 * np.pi]; GAP = np.r_[gap, gap[1:]]; N = len(al)      # so no line breaks at the seam
        wide = GAP > dmin * (1 + 0.15 * ((c * GOLD) % 1.0))
        for a, b in runs(wide):
            if (a == 0 and b < N and wide[N - 1]) or a >= N: continue
            s = arc(wrap[a:b]); G = GAP[a:b]
            if s[-1] < 45: continue
            w = leave(s, 11 * G[:50].mean(), 2.1) * leave(s[-1] - s, 11 * G[-50:].mean(), 2.1)
            if b - a >= N: w = np.ones(b - a); b = a + N; w = w[:N]
            vv = parent + (v - parent) * w; out.append((disk(n, AL[a:b], vv), AL[a:b], vv, bool(np.all(w == 1))))
    lines = []
    for p, a, v, closed in out:
        s = arc(p); t = np.linspace(0, s[-1], int(s[-1] / STEP)); g = lambda e: np.interp(t, s, e); q = np.column_stack([g(p[:, 0]), g(p[:, 1])])
        lines.append((q, ink(n, g(a), g(v)), closed, g(v), np.mod(g(a), 2 * np.pi)))
    return lines


def direct_plan(n0=9):
    out = [(k / n0, None, 0) for k in range(n0 + 1)]
    for c in range(n0): v = (c + 0.5) / n0; h = 0.5 / n0; out.append((v, v + h if c % 2 else v - h, h))
    for c, k in enumerate(range(1, 4 * n0, 2)): h = 0.25 / n0; out.append((k * h, (k + 1) * h if (k + 1) % 4 == 0 else (k - 1) * h, h))
    return out


GHOST_PLAN = [(1.0, None, 0), (0.0, 1.0, 0.5), (0.5, 1.0, 0.5), (0.25, 0.5, 0.25), (0.75, 1.0, 0.25),
              (0.125, 0.0, 0.125), (0.375, 0.5, 0.125), (0.625, 0.5, 0.125), (0.875, 1.0, 0.125)]


def swell(n, lines, taper):
    """Each line, then up to two passes on each side. A pass grows out of its line and sinks back into it, and opens
    only where the paper beside it is free all the way."""
    out = [l[0] for l in lines]; own = {i: [k] for i, k in enumerate(range(len(lines)))}
    P = np.vstack(out); tag = np.repeat(np.arange(len(lines)), [len(q) for q in out]); tree = cKDTree(P)
    state = {}; info = []
    for i, (p, tone, closed, v, al) in enumerate(lines):                  # spacing here, as the mean distance to the next line
        d, k = tree.query(p, k=120, distance_upper_bound=4.0); ok = np.isfinite(d); ok &= tag[np.where(ok, k, 0)] != i
        info.append((normal(p), np.where(ok, d, 4.0).min(1)))
    for j, lead, need in ((1, True, 1.35), (1, False, 2.0), (2, True, 3.1), (2, False, 3.9)):
        P = np.vstack(out); tag = np.concatenate([np.full(len(q), i) for q, i in zip(out, [i for i in range(len(lines))] + [i for i, _ in extra])]) if j > 1 or not lead else tag
        if j == 1 and lead: extra = []
        for i, (p, tone, closed, v, al) in enumerate(lines):
            nr, gap = info[i]; out_side = int(np.sign(np.median((nr * (p - C)).sum(1)))) or 1; s = out_side if lead else -out_side; rim = np.zeros(len(p), bool)
            edge = 1 if v.min() > 1 - 1e-9 else -1 if v.max() < 1e-9 and n == 0 else 0
            if n and edge == 1: rim = (al > np.radians(72)) & (al < np.radians(288))      # the photon ring: a bold line outside a white one
            want = tone * gap / HOLE * (1 if not edge else 0.75) + (0.35 if edge else 0)
            base, inside = state.get((i, s), (np.zeros(len(p)), np.ones(len(p), bool)))
            on = inside & (want > need + 0.5 * ((i * GOLD) % 1.0) - 0.25)
            if edge: on &= s != edge * out_side
            if rim.any(): on = np.where(rim, lead, on & ~rim)
            if not on.any(): continue
            q = p + s * (base + PASS)[:, None] * nr
            idx = np.flatnonzero(on); T = cKDTree(np.vstack([o for o, t in zip(out, list(range(len(lines))) + [e for e, _ in extra]) if t != i]))
            on[idx] &= T.query(q[idx], distance_upper_bound=0.8)[0] > 0.62
            shift = int(np.flatnonzero(~on)[0]) if closed and not on.all() else 0; roll = lambda e: np.roll(e, -shift, axis=0)
            q0, n0, b0, on, grown = roll(p), roll(nr), roll(base), join(roll(on)), np.zeros(len(p))
            for a, b in runs(on):
                t = np.arange(b - a) * STEP; whole = closed and b - a == len(p)
                if t[-1] < 2.6 * taper: continue
                L = 26.0 if rim.any() and lead else taper
                w = np.ones(b - a) if whole else leave(t, L, 4.4) * leave(t[-1] - t, L, 4.4)
                out.append(q0[a:b] + s * (b0[a:b] + PASS * w)[:, None] * n0[a:b]); extra.append((i, s)); grown[a:b] = w
            grown = np.roll(grown, shift); state[i, s] = (base + PASS * grown, grown > 0.995)
    return out, list(range(len(lines))) + [i for i, _ in extra]


def join(on):
    """A pass does not stop for a flicker of the tone: breaks under 1.5 mm are closed."""
    on = on.copy(); r = runs(on)
    for (_, b), (a, _) in zip(r[:-1], r[1:]):
        if a - b < 6: on[b:a] = True
    return on


def seen(strokes, show, least=1.5):
    """What the form in front leaves visible."""
    return [q[a:b] for q in (densify(o, 0.1) for o in strokes) for a, b in runs(show(q)) if arc(q[a:b])[-1] > least]


def shadow_tone(show):
    """The shadow. One pitch everywhere. The rings centre on a point hidden behind the disk's near side, so no
    bullseye shows, and each runs from the rim, or from the disk in front, to the same again."""
    R = BC * S; a = np.linspace(0, 2 * np.pi, 4001); eye = page(np.array([[0.0, EYE]]))[0]
    circle = lambda c, r, t0: c + r * np.column_stack([np.cos(a + t0), np.sin(a + t0)])
    out = [circle(C, R - RIM, 0.0)]; off = np.hypot(*(eye - C)); top = R + off + PHASE
    for k in range(1, int(top / HOLE)):
        q = circle(eye, top - k * HOLE, np.arctan2(*(eye - C)[::-1])); out.append(np.where((np.hypot(*(q - C).T) < R - RIM - 0.46)[:, None], q, np.nan))
    return seen([c for q in out for c in split(q)], show)


def cross_contours():
    """Only in the deepest shade: rows of gas that lay on one radius and have been wound by the orbital motion
    (inner gas is faster), so they bend over the form. Each ends on a ring, and the patch thins out at both ends."""
    out = []; n = 14; x = np.linspace(0, 1, 500)
    for k in range(n):
        u = (k + 0.5) / n; a0 = np.radians(98 + 40 * u ** 1.1); reach = (0.44 * np.sin(np.pi * u) ** 0.8 + 0.06) * (1 - 0.30 * ((k * GOLD) % 1.0))
        v1 = 1 - np.round(reach * 18) / 18; v = 1 + (v1 - 1) * x; r = R_IN + (R_OUT - R_IN) * v
        if v1 > 0.93: continue
        out.append(disk(0, a0 - 15 * (r ** -1.5 - R_OUT ** -1.5), v))
    return out


def deflection(b):
    """Exact bending angle of a ray with impact parameter b (M = 1)."""
    r0 = 2 * b / np.sqrt(3) * np.cos(np.arccos(-BC / b) / 3); u0 = 1 / r0
    f = lambda x: 2 * u0 * 2 * x / np.sqrt(max(u0 * u0 * (1 - 2 * u0) - (u0 * (1 - x * x)) ** 2 * (1 - 2 * u0 * (1 - x * x)), 1e-300))
    return quad(f, 0, 1, limit=200)[0] - np.pi


def stars(keepout, seed=5, count=500, most=12):
    """Round patches of light on a plane behind the hole, each drawn where and as long as the lens shows it: an arc
    bent around the hole, longest near the Einstein ring. Every arc is whole; one that would come near the disk, the
    plate's edge or another arc is left out. Three passes, meeting in a point at both ends."""
    b = np.linspace(8.5, 30, 120); a = np.array([deflection(x) for x in b]); rho = b * np.cos(a) - PLANE * np.sin(a)
    where = interp1d(rho, b, bounds_error=False, fill_value=np.nan); rng = np.random.default_rng(seed); cand = []
    for _ in range(count):
        c = rng.uniform(-14, 14, 2); d = np.hypot(*c); size = rng.uniform(0.45, 0.85); luck = rng.uniform(0.35, 1)
        for sign in (1, -1):                                             # the near image and its partner across the hole
            b0 = where(sign * d); half = np.arcsin(min(size / d, 0.5))
            if not np.isfinite(b0): continue
            th = np.arctan2(c[1], c[0]) + (0 if sign > 0 else np.pi) + np.linspace(-half, half, 160)
            line = C + S * b0 * np.column_stack([np.cos(th), np.sin(th)]); L = arc(line)[-1]
            if 24 < L < 75 and (line > 4).all() and line[:, 0].max() < 263 and line[:, 1].max() < 176 and not keepout(line): cand.append((L * luck, L, line))
    out, mids = [], []
    for _, L, line in sorted(cand, key=lambda t: -t[0]):
        if len(mids) == most: break
        if mids and cKDTree(np.vstack(mids)).query(line)[0].min() < 8.5: continue
        mids.append(line); line = densify(line, STEP); t = arc(line); nr = normal(line); tp = 0.46 * L; e = np.log(1 - 0.44 / PASS) / np.log(1 - 2.75 / tp)
        w = PASS * leave(t, tp, e) * leave(t[-1] - t, tp, e); out += [line] + [line + g * w[:, None] * nr for g in (1, -1)]
    return out


EYE = -1.90                                # where the shadow's rings centre (M, below the middle), under the disk's near side
PHASE = 0.0                                # slides the rings so that no 5 mm of paper takes more than 55 mm of ink
RIM = 0.25                                 # the shadow's ink stops just short of 3 sqrt(3) M


def piece():
    ang = np.linspace(0, 2 * np.pi, 3001)
    inner, outer = MPath(disk(0, ang, 0.0)), MPath(disk(0, ang, 1.0))
    edges = [densify(disk(0, ang, v), 0.2) for v in (0.0, 1.0)]; edge = cKDTree(np.vstack(edges))
    clear = lambda q: ~(outer.contains_points(q) & ~inner.contains_points(q)) & (edge.query(q)[0] > 0.62)   # light parts the disk from what it covers
    body, _ = swell(0, rings(0, direct_plan(), 1.15), 8.8)
    # Inside the disk's opening the ghost is squeezed to half a millimetre: there only its outer edge is drawn, as one
    # bold ring round a clean white one. The other ghost lines show below the disk, where they have room.
    strokes, owner = swell(1, rings(1, GHOST_PLAN, 0.8), 8.8)
    ghost = seen([q for q, i in zip(strokes, owner) if i == 0], clear)
    ghost += seen([q for q, i in zip(strokes, owner) if i], lambda q: clear(q) & ~inner.contains_points(q))
    solid = cKDTree(np.vstack([edges[1], densify(disk(1, ang, 1.0), 0.2)])); whole = [outer, MPath(disk(1, ang, 1.0))]
    keepout = lambda q: solid.query(q)[0].min() < 4.5 or any(w.contains_points(q).any() for w in whole)
    return {"layers": [("stars", BLUE, stars(keepout)), ("disk and shadow", BLACK, shadow_tone(clear) + ghost + body + cross_contours())], "bounds": (0, 0, 267, 180)}
