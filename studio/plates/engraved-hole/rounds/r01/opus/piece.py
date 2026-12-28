"""PORTRAIT OF A HOLE: engraving. One rule for the body: ink is missing light.

World units are millimetres inside the 267 x 180 plate (scale 1). Hole at C, S mm per M, rolled by ROLL.
Lines on the disk are isoradials (rings of gas at one radius, seen through the lens at 80 degrees). Each line
swells by extra passes PITCH mm apart that leave it and return to it at a point; the number of passes follows
the true observed flux (Doppler and gravitational shift included)."""
from lens import *
from forms import *
from scipy.interpolate import RectBivariateSpline, interp1d
from scipy.integrate import quad

S, C, ROLL = 6.5, np.array([159.0, 81.0]), np.radians(16)
R_IN, R_OUT, PITCH, POINT = 6.0, 15.0, 0.50, 2.75
TOUCH = 0.30                               # a pass is born touching its line, one pen width away
N0 = 8                                     # coarse intervals between the disk's two edges
SKY_D = 15.0                               # the ruled plane of the sky stands this far (M) behind the hole
SKY_TILT = np.radians(43)                  # the rulings run up along the bright limb
BLUE = "#1f3f77"
INCL = np.radians(80)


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


def dark(F):
    """Flux to ink: brightest gas is bare paper, unlit gas is full ink. Square root, as print tone."""
    return np.clip(1.0 - (F / FMAX) ** 0.5, 0, 1)


arc = lambda p: np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]


def normal(p):
    t = np.gradient(p, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-12)[:, None]
    return np.column_stack([-t[:, 1], t[:, 0]])


def resample(p, extra, step=0.25):
    s = arc(p); t = np.linspace(0, s[-1], max(int(s[-1] / step), 8))
    return np.column_stack([np.interp(t, s, p[:, 0]), np.interp(t, s, p[:, 1])]), [np.interp(t, s, e) for e in extra]


class Plate:
    """Lines first, then the swelling passes; a pass may only open where the paper beside it is free."""

    def __init__(self): self.lines, self.out = [], []

    def line(self, p, tone, pitch, cut=(False, False), clear=0.0, sides=(1, -1)):
        """cut: which ends run behind another form (its passes then run there too, without a taper)."""
        p, (tone, pitch) = resample(p, [tone, pitch]); closed = np.hypot(*(p[0] - p[-1])) < 0.02; spans = [(0, len(p))]
        if clear and self.out:                 # give way where the lens squeezes this line onto an earlier one
            near = cKDTree(np.vstack(self.out)).query(p, distance_upper_bound=clear)[0] < clear
            spans = [(a, b) for a, b in runs(~near) if b - a > 24]
        for a, b in spans:
            whole = (a, b) == (0, len(p))
            self.lines.append((p[a:b], tone[a:b], pitch[a:b], (closed and whole, cut[0] and a == 0, cut[1] and b == len(p), sides))); self.out.append(p[a:b])

    def swell(self, passes=4):
        own = {i: [p] for i, (p, *_) in enumerate(self.lines)}; prev = {}
        for j in range(1, passes + 1):
            for side in (1, -1):
                pts = np.vstack([q for o in own.values() for q in o]); tag = np.concatenate([np.full(sum(map(len, o)), i) for i, o in own.items()])
                tree = cKDTree(pts); new = {}
                for i, (p, tone, pitch, (closed, c0, c1, sides)) in enumerate(self.lines):
                    if side not in sides: continue
                    want = (tone * pitch / PITCH - 1) / 2
                    nrm = normal(p); q = p + side * j * PITCH * nrm; before = p + side * (j - 1) * PITCH * nrm
                    on = want * (2 / len(sides)) > j - (0.78 if side == sides[0] else 0.35)
                    if (i, side) in prev: on &= prev[i, side]
                    elif j > 1: continue
                    if on.any():
                        d, k = tree.query(q, k=24, distance_upper_bound=0.485)
                        foreign = np.isfinite(d) & (tag[np.minimum(k, len(tag) - 1)] != i); on &= ~foreign.any(1)
                    keep = np.zeros(len(p), bool); m = int(POINT / 0.25)
                    for a, b in runs(on):
                        if b - a < 5 * m: continue
                        w = np.ones(b - a)
                        ramp = TOUCH / PITCH + (1 - TOUCH / PITCH) * np.sin(np.linspace(0, np.pi / 2, m))
                        if not ((closed or c0) and a == 0): w[:m] = ramp
                        if not ((closed or c1) and b == len(p)): w[-m:] = ramp[::-1]
                        stroke = before[a:b] + (q[a:b] - before[a:b]) * w[:, None]
                        self.out.append(stroke); new.setdefault(i, []).append(stroke); keep[a + 2 * m:b - 2 * m] = True
                        if (closed or c0) and a == 0: keep[:m * 2] = True
                        if (closed or c1) and b == len(p): keep[-m * 2:] = True
                    prev[i, side] = keep
                for i, o in new.items(): own[i] += o
        return self.out


def leave(s, gap):
    """A finer ring leaves its parent touching it, then swings out smoothly to its own place."""
    t = np.clip(s / (11 * np.median(gap[:200])), 0, 1); w0 = np.minimum(TOUCH / gap, 1)
    return w0 + (1 - w0) * t * t * (3 - 2 * t) + (1 - w0) * 0.35 * t * (1 - t) ** 2


def isoradials(n, n0, levels, dmin, hide=None, tone_gain=1.0):
    """Rings of the disk. Where the lens spreads them apart, finer rings branch off a coarse one and rejoin it."""
    pl = Plate(); turn = np.linspace(0, 2 * np.pi, 4001)
    for lev in range(levels + 1):
        h = 1.0 / (n0 * 2 ** lev); al = turn + (0 if lev else np.pi)     # joins: far side; finer rings: in front, where none are drawn
        ks = range(n0 + 1) if lev == 0 else range(1, n0 * 2 ** lev, 2)
        for c, k in enumerate(ks):
            v = k * h; p = disk(n, al, v); up = disk(n, al, min(v + h, 1)); dn = disk(n, al, max(v - h, 0))
            nr = normal(p); g = [np.abs(((e - p) * nr).sum(1)) for e, ok in ((up, v < 1 - 1e-9), (dn, v > 1e-9)) if ok]
            gap = np.min(g, axis=0); sides = (1, -1)
            if min(v, 1 - v) < 1e-9:           # an outline swells inwards only: the outer edge stays the true curve
                sides = (int(np.sign(np.median((((dn if v > 0.5 else up) - p) * nr).sum(1)))),)
            if lev == 0: pieces = [(p, al, np.full_like(al, v), gap)]
            else:
                parent = v + h if (k + 1) % 4 == 0 or (lev == 1 and c % 2) else v - h
                if lev == 1: parent = v + h if c % 2 else v - h
                th = dmin * (1 + 0.45 * ((c * 0.618034 + 0.3 * lev) % 1.0)) * (1 + 1.1 * (1 - dark(light(n, al, v)))); pieces = []
                for a, b in runs(gap > th):
                    if b - a < 60: continue
                    s = arc(p[a:b]); w = np.ones(b - a); G = gap[a:b]
                    if a > 0: w = w * leave(s, G)
                    if b < len(al): w = w * leave(s[-1] - s, G)
                    
                    if w.max() < 0.8: continue     # too short to reach its own place
                    vv = parent + (v - parent) * w; pieces.append((disk(n, al[a:b], vv), al[a:b], vv, gap[a:b]))
            for q, a_, v_, g_ in pieces:
                pieces2 = [(0, len(q))] if hide is None else runs(~hide(q))
                for a, b in pieces2:
                    if b - a > 20: pl.line(q[a:b], tone_gain * dark(light(n, a_[a:b], v_[a:b])), g_[a:b], (a > 0, b < len(q)), clear=0.46 if n else 0.0, sides=sides)
    return pl


def deflection(b):
    """Exact bending angle of a ray with impact parameter b (M = 1)."""
    r0 = 2 * b / np.sqrt(3) * np.cos(np.arccos(-BC / b) / 3); u0 = 1 / r0
    f = lambda x: 2 * u0 * 2 * x / np.sqrt(max(u0 * u0 * (1 - 2 * u0) - (u0 * (1 - x * x)) ** 2 * (1 - 2 * u0 * (1 - x * x)), 1e-300))
    return quad(f, 0, 1, limit=200)[0] - np.pi


def sky(hide, rim):
    """An engraver's ruled sky, seen past the hole: straight rulings on a plane SKY_D behind it. Their bend is the
    exact deflection. Tone is deepest behind the bright limb and dies away from it, so every line runs out."""
    b = np.r_[np.linspace(6.2, 14, 60), np.linspace(14.5, 60, 60)]; a = np.array([deflection(x) for x in b])
    rho = (b - SKY_D * np.sin(a)) / np.cos(a); i0 = max(np.flatnonzero(rho <= 0).max() - 1, 0)
    inv = interp1d(rho[i0:], b[i0:], kind="cubic", bounds_error=False, fill_value=np.nan)
    pl = Plate(); step = 0.33; e = np.array([np.cos(SKY_TILT), np.sin(SKY_TILT)]); f = np.array([-e[1], e[0]]); tree = cKDTree(rim)
    x = np.linspace(-40, 40, 6001)
    for k in range(-12, 70):
        c = (k + 0.5) * step; rh = np.hypot(x, c); q = C + S * (np.outer(x, e) + c * f) / rh[:, None] * inv(rh)[:, None]
        ok = np.isfinite(q).all(1); q = np.where(ok[:, None], q, 1e4); d = tree.query(q)[0]
        D = shade(q, d); on = ok & (D > 0.09 + 0.17 * ((k * 0.618034) % 1.0))
        for i, j in runs(on):
            if arc(q[i:j])[-1] > 24:
                pitch = np.full(j - i, step * S)
                pl.line(q[i:j], D[i:j], pitch, clear=0.6)
    out = behind_form(pl.swell(3), lambda q: ~hide(q), 20); mid = unpage(np.array([q[len(q) // 2] for q in out]))
    # nothing is ruled under the disk, nor behind its dark shoulder: the foot and the right of the plate stay bare
    return [q for q, u in zip(out, mid) if not (u[0] > -18 and u[1] < 0) and u[0] < 5.5]


def behind_form(strokes, show, least=1.5):
    """Every pass of a swelled line runs on by itself until the form in front covers it."""
    dense = [densify(q, 0.1) for q in strokes]
    return [q[a:b] for q in dense for a, b in runs(show(q)) if arc(q[a:b])[-1] > least]


def shade(q, d):
    """d = distance (mm) to the disk's outline. The tone also stops below the disk, so the plate's foot stays bare."""
    u = unpage(q); along = (q - C) @ np.array([np.cos(SKY_TILT), np.sin(SKY_TILT)])
    side = 1 / (1 + np.exp(-np.clip((u[:, 1] + 3.2) / 0.55, -50, 50)))
    fade = np.exp(-np.clip((along - 12) / 58, 0, 9) ** 3) * np.exp(-np.clip((-along - 40) / 62, 0, 9) ** 3)
    top = np.exp(-np.clip((q[:, 1] - 118) / 46, 0, 9) ** 3)
    return 0.95 * np.exp(-d / 24.0) * side * fade * top


def radii():
    """Cross-contours, only in the deepest shade: radii of the disk. The lens moves a point along its bearing but never
    off it, so every radius of the disk is still a straight line aimed at the middle of the shadow."""
    out = []; v = np.linspace(0.0, 1.0, 1200)
    for k, a0 in enumerate(np.arange(np.radians(95), np.radians(150), 0.060)):
        al = np.full_like(v, a0); p = disk(0, al, v); D = dark(light(0, al, v)); lo = 0.30 + 0.16 * ((k * 0.618034) % 1.0) + 0.4 * max(k - 10, 0) / 7 + 0.45 * (max(4 - k, 0) / 4) ** 2
        for a, b in runs((v > lo) & (D > 0.5)): out.append(p[a:b])
    return out


def piece():
    ang = np.linspace(0, 2 * np.pi, 3001)
    inner, outer = MPath(disk(0, ang, 0.0)), MPath(disk(0, ang, 1.0))
    band = lambda q: outer.contains_points(q) & ~inner.contains_points(q)
    gi, go = MPath(disk(1, ang, 0.0)), MPath(disk(1, ang, 1.0))
    shadow = MPath(page(BC * np.column_stack([np.cos(ang), np.sin(ang)])))
    edge = cKDTree(np.vstack([densify(disk(0, ang, 0.0), 0.2), densify(disk(0, ang, 1.0), 0.2)]))
    behind = lambda q: band(q) | (edge.query(q)[0] < 0.45)          # a sliver of light parts the disk from what it covers
    # the shadow: whole rings, stopped only by the disk in front of it
    hole = []
    n = int(round(BC * S / 0.485))
    for k in range(n):
        r = BC * S * (k + 1) / n
        turn = lambda a: C + r * np.column_stack([np.sin(ang + a), np.cos(ang + a)])
        hid = behind(turn(0.0)); c = turn(ang[np.argmax(hid)] if hid.any() else 2.4 * k)       # joins sit behind the disk, or spread
        hole += [c[a:b] for a, b in runs(~behind(c)) if arc(c[a:b])[-1] > 1.2]
    d = isoradials(0, N0, 2, 1.0).swell(4)
    g = behind_form(isoradials(1, 6, 0, 1.0).swell(3), lambda q: ~band(q) & ~inner.contains_points(q))
    up = np.linspace(0.4 * np.pi, 1.6 * np.pi, 4000)                # over the top the ghost is a thin bright arch
    seen = lambda q: inner.contains_points(q)
    lo, hi = disk(1, up, 0.04), disk(1, up, 1.0); ok = np.flatnonzero(seen(lo) | seen(hi)); a, b = max(ok[0] - 5, 0), ok[-1] + 5
    arch = []
    for q in flow_fill(hi[a:b], lo[a:b], 0.5)[0:1] + flow_fill(lo[a:b], hi[a:b], 0.5):    # each line gives way to those before it
        keep = seen(q)
        if arch: keep &= cKDTree(np.vstack([densify(o, 0.2) for o in arch])).query(q)[0] > 0.46
        arch += [q[i:j] for i, j in runs(keep) if arc(q[i:j])[-1] > 2]
    ring = lambda q: band(q) | go.contains_points(q) | shadow.contains_points(q) | inner.contains_points(q) | (edge.query(np.where(np.abs(q) < 1e3, q, 1e3))[0] < 0.55)
    s = sky(ring, disk(0, ang, 1.0))
    return {"layers": [("night sky", BLUE, s), ("disk and shadow", BLACK, hole + g + arch + d + radii())], "bounds": (0, 0, 267, 180)}
