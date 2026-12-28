"""BAUHAUS DISK / opus r09: ONE SURFACE, SEEN THREE TIMES. The tilted disk of r05 to r08 (80 degrees, camera rolled 30).

There is one smooth function on the disk,  H = r - A * light - B * shift,  and every blue and black line of the disk, in the image and in the
plan, is a closed level line of it. "light" is the true observed flux, "shift" the true redshift as (1+z)^8 - 1 times (1 - 6/r)^3; both fade out
towards the edge of the disk, so the outer lines are orbits (circles in the plan). In between H has two hollows: loops round the hollow of the light are the
bright eye, loops round the hollow of the redshift the dark wing, all other lines go round the hole and both eyes. The doubled line is the one
that the orbiting body rides on: 15M at the body, which stands exactly behind the hole, so that its two images and the hole's centre lie on one line.
The same function is sent through the lens to the direct image and to the ghost, and drawn flat in the plan. Where the disk hides the ghost and
the hole, their lines turn in a wide arc and run back (turn_back) instead of being cut. World units: mm on the sheet, y up."""
from lens import *
from field import *
from forms import *
from functools import lru_cache
import contourpy
from eventHorizon.physics.fast_geodesics import redshift_vec, flux_observed_vec
from scipy.integrate import quad
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

S, K = 5.7, 0.25                                  # mm per M in the image; the plan is drawn at a quarter of that
C, Q = np.array([153.7, 100.9]), np.array([246.6, 50.1])          # hole in the image, hole in the plan
INCL, ROLL = np.radians(80), np.radians(30)
U, N = np.array([np.cos(ROLL), np.sin(ROLL)]), np.array([-np.sin(ROLL), np.cos(ROLL)])
R_IN, R_OUT, R_BODY = 6.0, 24.0, 15.0
A, B, FADE, BLUR = 13.0, 24.0, (12, 25), 9.0      # depth of the two hollows, in M; radii between which they fade out; blur in degrees of azimuth
GAP_RING, GAP_DARK, GAP_BRIGHT = (0.52, 0.72), (0.52, 0.54), (0.58, 1.2)     # tightest gap in mm, from the pass on
BODY, SMALL, PAIR = 4.2, 1.8, 0.25                # radius of the body in mm: image; ghost and plan. Half the width of a doubled line


def exact_b(a, r):
    """Near side of the direct image by quadrature of (du/dphi)^2 = 1/b^2 - u^2 (1 - 2u); the table is off there."""
    want = np.arccos(np.cos(a) / np.sqrt(np.cos(a) ** 2 + 1 / np.tan(INCL) ** 2))
    swept = lambda b: quad(lambda u: 1 / np.sqrt(1 / b**2 - u * u * (1 - 2 * u)), 0, 1 / r, epsabs=1e-10)[0]
    return brentq(lambda b: swept(b) - want, 0.05, 0.9999 * r / np.sqrt(1 - 2 / r), xtol=1e-9)


@lru_cache(None)
def lens_map(n):
    """b(r, alpha) of image n (0 direct, 1 ghost) as a smooth surface."""
    L, knots = Lens(80, True), np.r_[np.load(TABLES / f"wide80_n{n}.npz")["alpha"], 2 * np.pi]
    a, rs, rows = np.linspace(-0.3, 2 * np.pi + 0.3, 2400), np.r_[np.linspace(6, 12, 25), np.linspace(12.5, 40, 56)], []
    for r in rs:
        b = L.b(n, knots, np.full_like(knots, max(r, L.r[0] + 1e-6)))
        if n == 0:
            for i in np.flatnonzero(b < 6.0):
                if np.cos(knots[i]) > 0: b[i] = exact_b(knots[i], r)
        b[-1] = b[0]; rows.append(CubicSpline(knots, b, bc_type="periodic")(np.mod(a, 2 * np.pi)))
    return RectBivariateSpline(rs, a, np.array(rows))


def view(n, c):
    """Lines (alpha, r) on the disk to the sheet: n = 0 direct image, 1 ghost, 2 plan. alpha names the disk point by where its direct image
    lies; the ghost of the same point arrives on the opposite side of the hole, at alpha + pi (checked by tracing rays)."""
    a, r = c[:, 0] + (np.pi if n == 1 else 0), c[:, 1]
    if n == 2: f = np.arctan2(np.sin(a) * np.cos(INCL), np.cos(a)); return Q + S * K * (np.outer(r * np.sin(f), U) - np.outer(r * np.cos(f), N))
    b = lens_map(n).ev(r, np.mod(a, 2 * np.pi)); return C + S * (np.outer(b * np.sin(a), U) - np.outer(b * np.cos(a), N))


@lru_cache(None)
def hollows():
    """light and shift on the disk, each scaled to a maximum of 1, faded towards the edge and blurred a little in azimuth: (f, r) -> value."""
    f, r = np.linspace(-np.pi, np.pi, 1441)[:-1], np.linspace(R_IN, 27, 301); F, R = np.meshgrid(f, r); a = np.mod(np.arctan2(np.sin(F) / np.cos(INCL), np.cos(F)), 2 * np.pi)
    b = lens_map(0).ev(R, a); z = redshift_vec(R, a, INCL, 1.0, b); x = np.clip((R - FADE[0]) / (FADE[1] - FADE[0]), 0, 1); fade = 1 - x * x * (3 - 2 * x); out = []
    for d in (flux_observed_vec(R, 1.0, z), (z**8 - 1) * (1 - R_IN / R) ** 3):
        d = gaussian_filter1d(d * fade, BLUR * 4, axis=1, mode="wrap"); out.append(RectBivariateSpline(r, np.r_[f - 2 * np.pi, f, f + 2 * np.pi], np.hstack([d, d, d]) / d.max()))
    return out


def surface(a, r):
    """H on the disk."""
    f = np.arctan2(np.sin(a) * np.cos(INCL), np.cos(a)); light, shift = (h.ev(r, f) for h in hollows()); return r - A * light - B * shift


def grid_ar(da=0.007, dr=0.035, top=27.0):
    """alpha over two turns (so that no closed line is cut by the seam), r from the inner rim outward."""
    return np.arange(-np.pi, 3 * np.pi, da), np.arange(R_IN, top, dr)


def closed_lines(F, a, r, level):
    """Closed level lines of F(alpha, r), each once: (alpha, r) points, and True if the line goes round the hole."""
    out = []
    for c in contourpy.contour_generator(a, r, F).lines(level):
        if len(c) < 8: continue
        if np.allclose(c[0], c[-1]):
            if 0 <= c[:, 0].mean() < 2 * np.pi: out.append((c, False))
        elif abs(c[0, 0] - c[-1, 0]) > 4 * np.pi - 0.1:
            c = c if c[0, 0] < c[-1, 0] else c[::-1]; i, j = np.searchsorted(c[:, 0], [0.0, 2 * np.pi]); q = c[i:j]
            out.append((np.vstack([q, q[:1] + [2 * np.pi, 0]]), True))
    return out


def opened(q, road, body, R, reach=2.5):
    """The line q moved aside where the road (a curve through the body) carries the body: the two sides of the road part in a long smooth lens, just
    wide enough for a disc of radius R, and close again; the push fades with the distance from the road and is gone after ``reach`` * 2 R."""
    q = densify(q, 0.05); road = densify(road, 0.02); s = np.arange(len(road)) * 0.02; s -= s[np.argmin(np.hypot(*(road - body).T))]; s = (s + s[-1] / 2 - s[0] / 2) % (s[-1] - s[0]) - (s[-1] - s[0]) / 2
    t = np.gradient(road, axis=0); t[[0, -1]] = t[1]; t = gaussian_filter1d(t, 40, axis=0, mode="wrap"); n = np.column_stack([-t[:, 1], t[:, 0]]) / np.hypot(*t.T)[:, None]
    near = np.hypot(*(q - body).T) < 8 * R; k = cKDTree(road).query(q[near])[1]; off = ((q[near] - road[k]) * n[k]).sum(1); q = q.copy()
    wide = 1.2 * R + 0.7 * np.abs(off); q[near] += (np.sign(off) * 1.12 * R * np.exp(-(s[k] / wide) ** 2 - (off / (reach * R)) ** 2))[:, None] * n[k]; return q


def turn_back(x, y, soft, p=2.6):
    """One smooth field for a form that is partly hidden. ``x`` grows from the form's own rims inward, ``y`` from the edge of what hides it, both
    in the same unit. Its level lines are those of the smaller one, and pass from one to the other in an arc about as wide as ``soft``; the arc
    gets wider with every line further in, so that nothing looks like a cut or like an offset of a corner."""
    return (np.maximum(x + soft, 0.05) ** -p + np.maximum(y + soft, 0.05) ** -p) ** (-1 / p) - soft


def least(x, y, w=0.8):
    """The smaller of two fields, with the crease between them rounded over a width w."""
    return (x + y - np.hypot(x - y, w)) / 2


def slope(F, n, AA, RR):
    """How fast F changes per mm of the sheet in view n, on the (alpha, r) mesh."""
    Fr, Fa = np.gradient(F, RR[:, 0], AA[0])
    if n == 2: f = np.unwrap(np.arctan2(np.sin(AA[0]) * np.cos(INCL), np.cos(AA[0]))); return np.hypot(Fr, Fa / np.gradient(f, AA[0]) / RR) / (S * K)
    m = np.mod(AA + n * np.pi, 2 * np.pi); b, br, ba = (lens_map(n).ev(RR, m, dx=i, dy=j) for i, j in ((0, 0), (1, 0), (0, 1)))
    return np.hypot(Fr / br, (Fa - Fr * ba / br) / b) / S


def ladder(F, G, v0, v1, gaps, fit=False, sure=0.98):
    """Levels of F from v0 to v1 whose lines stand gaps[0] (at v0) to gaps[1] (at v1) mm apart where they are closest; G is the slope.
    With ``fit`` the steps are stretched a little so that the last level is v1 itself."""
    lo, hi = min(v0, v1), max(v0, v1); e = np.linspace(lo, hi, 61); k = np.digitize(F, e) - 1; m = (e[1:] + e[:-1]) / 2
    top = np.array([np.quantile(G[k == i], sure) if (k == i).any() else np.nan for i in range(60)]); ok = np.isfinite(top)
    top = gaussian_filter1d(np.interp(m, m[ok], top[ok]), 2, mode="nearest"); u = np.linspace(0, 1, 2001); v = v0 + (v1 - v0) * u
    count = np.r_[0, np.cumsum(np.diff(u) * abs(v1 - v0) / ((gaps[0] + (gaps[1] - gaps[0]) * u) * np.maximum(np.interp(v, m, top), 1e-3))[1:])]     # lines from v0 to v
    n = max(int(round(count[-1])), 1) if fit else int(count[-1]); return list(np.interp(np.arange(n + 1) * (count[-1] / n if fit else 1), count, v))


def off(outline, box, step=0.25):
    """Signed distance (mm) to a closed outline, positive outside, as a smooth surface over a box of the sheet."""
    o = densify(outline, 0.05); x, y = np.arange(box[0], box[2], step), np.arange(box[1], box[3], step); X, Y = np.meshgrid(x, y); g = np.column_stack([X.ravel(), Y.ravel()])
    d = cKDTree(o).query(g)[0] * np.where(MPath(o[::8]).contains_points(g), -1, 1); f = RectBivariateSpline(y, x, d.reshape(X.shape))
    return lambda q: f.ev(q[:, 1], q[:, 0])


def fill(G, X, Y, inner_radius, near, far, core=0.45):
    """Closed level lines of a field with one summit. Spacing goes by the mean radius of the lines, from ``near`` at the zero line to ``far`` at the
    summit across the narrow way (``inner_radius``), and is fitted so that the last line is a small core: the tone has no hole."""
    v = np.linspace(0.02, G.max() - 1e-3, 400); cell = X[0, 1] - X[0, 0]; rho = np.sqrt(np.searchsorted(np.sort(-G.ravel()), -v) * cell**2 / np.pi)
    near, far, core = (v0 * rho[0] / inner_radius for v0 in (near, far, core)); n = max(int(round((rho[0] - core) / ((near + far) / 2))), 1); t = np.arange(n + 1) / n
    want = rho[0] - (rho[0] - core) * (t + (far - near) / (far + near) * t * (t - 1))
    return level_lines(G, X, Y, np.interp(-want, -rho, v))


def shifted(q, w):
    """The curve moved sideways by w (mm, may vary along it); closed curves stay closed."""
    closed = np.allclose(q[0], q[-1]); d = np.gradient(np.vstack([q[-2], q, q[1]]) if closed else q, axis=0); d = d[1:-1] if closed else d
    return q + (np.broadcast_to(w, len(q)) / np.maximum(np.hypot(*d.T), 1e-9))[:, None] * np.column_stack([-d[:, 1], d[:, 0]])


def doubled(q):
    """A line drawn as a close pair, half a millimetre apart."""
    q = densify(q, 0.1); q = np.vstack([q[:-1], q[:1]]); return [shifted(q, PAIR), shifted(q, -PAIR)]


def fine(q, tol=0.004):
    """The same curve as chords of 0.08 to 0.5 mm, short where it bends (from lensed-sky r12). The renderer keeps every second point of a
    0.25 mm walk, so between two chosen points the path detours by a point 0.25 mm from both, and that is the point it drops."""
    q = densify(q[np.r_[True, np.hypot(*np.diff(q, axis=0).T) > 1e-6]], 0.03); d = np.hypot(*np.diff(q, axis=0).T); a = np.r_[0, np.cumsum(d)]
    t = np.linspace(0, a[-1], max(int(a[-1] / 0.03), 12)); z = np.interp(t, a, q[:, 0]) + 1j * np.interp(t, a, q[:, 1]); closed = np.allclose(q[0], q[-1])
    w = 5; e = np.r_[z[-w - 1:-1], z, z[1:w + 1]] if closed else np.pad(z, w, mode="edge")
    k = np.abs(np.angle((e[2 * w:] - e[w:-w]) * np.conj(e[w:-w] - e[:-2 * w]))) / (w * t[1]); k = gaussian_filter1d(k, 4, mode="wrap" if closed else "nearest")
    c = np.r_[0, np.cumsum(t[1] / np.clip(np.sqrt(8 * tol / np.maximum(k[1:], 1e-9)), 0.08, 0.48))]
    p = np.interp(np.linspace(0, c[-1], int(np.ceil(c[-1])) + 1), c, t); v = np.column_stack([np.interp(p, t, z.real), np.interp(p, t, z.imag)])
    s = np.diff(v, axis=0); n = np.column_stack([-s[:, 1], s[:, 0]]) / np.hypot(*s.T)[:, None]; out = np.empty((2 * len(v) - 1, 2)); out[::2] = v
    out[1::2] = (v[1:] + v[:-1]) / 2 + n * np.sqrt(np.maximum(0.0625 - (s**2).sum(1) / 4, 0))[:, None]; return out


def ordered(strokes):
    """Shortest pen lifts: next is always the nearest start."""
    q = [fine(c) for c in strokes]; out = [q.pop(0)] if q else []
    while q:
        k = int(np.argmin([np.hypot(*(c[0] - out[-1][-1])) for c in q])); out.append(q.pop(k))
    return out


def piece():
    a, r = grid_ar(); AA, RR = np.meshgrid(a, r); al = np.linspace(0, 2 * np.pi, 3001); turn = (AA >= 0) & (AA < 2 * np.pi); H = surface(AA, RR)
    G0, G2 = slope(H, 0, AA, RR), slope(H, 2, AA, RR); right = turn & (AA < np.pi); left = turn & (AA > np.pi)

    # the pass between the two hollows: the lowest line that still goes round the hole and both eyes. Levels run from there up to the rim and
    # down into each hollow, with the orbit of the body as one of them. The plan takes from the same lines those that have room at its scale
    top = next(lv for lv in np.arange(4, 8, 0.05) if any(ring and c[:, 1].min() > 6.8 for c, ring in closed_lines(H, a, r, lv))) + 0.08
    body = np.array([[np.pi, R_BODY]]); P0, P1, P2 = (view(n, body)[0] for n in range(3)); orbit = surface(*body.T)[0]
    both = lambda c: c[:, 0].min() < 1.9 and c[:, 0].max() > 4.3                                       # a loop that holds both eyes but not the hole
    mid = next(lv for lv in np.arange(top - 0.16, 0, -0.02) if not any(both(c) for c, ring in closed_lines(H, a, r, lv) if not ring)) + 0.02
    rings = turn & (H > top - 0.3) & (RR > 7.5); lines, count = [], {}
    def add(name, mask, v0, v1, gap, gap_plan, start=1, fit=False):
        levels = ladder(H[mask], G0[mask], v0, v1, gap, fit)[start:]; room = ladder(H[mask], G2[mask], v0, v1, gap_plan, fit, 0.95)[start:]; count[name] = levels
        every = max(int(round(len(levels) / max(len(room), 1))), 1)
        for i, lv in enumerate(levels):
            for c, ring in closed_lines(H, a, r, lv):
                kind = ("rings" if c[:, 1].min() > 6.8 else None) if ring else "round both" if both(c) else "dark" if c[:, 0].mean() < np.pi else "bright"
                if kind == name.split(",")[0]: lines.append((c, kind, name == "rings, outside" or i % every == 0))
        return levels[-1] if levels else v0
    g1 = GAP_RING[0] + 0.1; step = lambda s: orbit + s * (g1 + PAIR) * np.quantile(G0[rings & (np.abs(H - orbit) < 0.4)], 0.97)            # room for the doubled line
    add("rings, outside", rings & (H > orbit), step(1), R_OUT, (g1, GAP_RING[1]), (0.65, 1.05), 0, True)
    add("rings, inside", rings & (H < orbit), step(-1), top, (g1, GAP_RING[0]), (0.65, 0.55), 0, True)
    v = add("round both", turn & (H < top), top, mid, (GAP_RING[0], GAP_RING[0]), (0.55, 0.55))
    add("dark", right & (H < v), v, H[right].min() + 0.03, GAP_DARK, (0.52, 0.55)); add("bright", left & (H < v), v, H[left].min() + 0.03, GAP_BRIGHT, (0.55, 0.8))
    ring_at = lambda lv, pick: pick((c for c, ring in closed_lines(H, a, r, lv) if ring), key=lambda c: c[:, 1].mean()); circle = lambda q: np.column_stack([al, np.full_like(al, q)])
    ride, inner = ring_at(orbit, max), circle(R_IN); road = [view(n, ride) for n in (0, 1, 2)]
    print({k: len(v) for k, v in count.items()}, "pass", top, mid, "orbit", orbit, ride[:, 1].min(), ride[:, 1].max(), P0, P1, P2, flush=True)

    img, plan = (lambda q: opened(q, road[0], P0, BODY)), (lambda q: opened(q, road[2], P2, SMALL))
    blue = [img(view(0, inner))] + [img(view(0, c)) for c, k, p in lines if k != "dark"] + [img(q) for q in doubled(road[0])]
    flat = [plan(view(2, inner))] + [plan(view(2, c)) for c, k, p in lines if k != "dark" and p] + [plan(q) for q in doubled(road[2])]
    blue += graded_disc(P0, BODY - 0.45, 0.5, 0.7, (0.2, 0.15)); flat += graded_disc(P2, SMALL - 0.5, 0.45, 0.5)
    black = [img(view(0, c)) for c, k, p in lines if k == "dark"]; dark_plan = [plan(view(2, c)) for c, k, p in lines if k == "dark" and p]
    print("extent", np.vstack(blue).min(0), np.vstack(blue).max(0), np.vstack(flat).min(0), np.vstack(flat).max(0))

    # the ghost: the same surface through the second lens map, in numbers of lines. From its outer rim inward the lines are those of H; they come
    # back along the inner rim. The hollows are left out: they lie behind the disk but for the end of the bright one. Where the disk covers the ghost, the lines turn
    outer = img(view(0, circle(R_OUT))); rim = img(view(0, inner)); box = (95, 30, 230, 160); fo, fi = off(outer, box), off(rim, box)
    below = fo(view(1, np.column_stack([AA.ravel(), RR.ravel()]))).reshape(H.shape); m = np.mod(AA + np.pi, 2 * np.pi); vis = turn & (below > 0.4)
    width = lambda lo: S * (lens_map(1).ev(RR, m) - lens_map(1).ev(np.full_like(RR, lo), m)); j = int(np.argmin(np.abs(a - np.pi)))
    k = np.flatnonzero((r > 7.5) & (r < 25) & (H[:, j] > top)); lines_in = lambda d, near, more: np.log1p(np.maximum(d, -2) * more / near) / more      # gap near + more * d
    hs, ds = H[k, j], -width(R_OUT)[k, j]; low = np.maximum(hs[0] - H, 0)
    deep = np.interp(H, hs, ds) + 2.0 * (ds[0] - ds[8]) / (hs[8] - hs[0]) * (1 - np.exp(-low / 2.0))                       # below the pass the count runs on, ever slower
    lat_out, lat_in = lines_in(deep, 0.44, 0.05), lines_in(width(R_IN), 0.42, 0.02)
    T = least(lat_out, lat_in, 4.0); w = np.clip(lat_out / (lat_out + lat_in + 1e-6), 0, 1)
    F = turn_back(T, lines_in(below - 0.7, 0.6, 0.02), 8 + 14 * w * w * (3 - 2 * w), 2.4)              # the arc is wider on the inner side
    F = np.where(below > -2, gaussian_filter1d(gaussian_filter1d(F, 22, axis=0), 3, axis=1), -5)                            # creases rounded over a millimetre
    vb = RectBivariateSpline(r, a, F).ev(R_BODY, np.pi); n = int(round(vb - 0.4)); step = (vb - 0.05) / (n + 0.4); print("ghost depth", F[vis].max(), "body at", vb)
    gl = np.r_[0.05 + step * np.arange(n), np.arange(vb + 1.4 * step, F[vis].max() - 0.15, step)]; loops = lambda v: [view(1, c) for c, ring in closed_lines(F, a, r, v) if not ring]
    road1 = max(loops(vb), key=len); red = [opened(q, road1, P1, SMALL) for q in [q for v in gl for q in loops(v)] + doubled(road1)] + graded_disc(P1, SMALL - 0.5, 0.45, 0.5)

    # what is seen of the ghost above the hole is half a millimetre wide: a close pair that follows it and swings into the inner edge of the disk
    X, Y = grid((95, 60, 215, 150), 900); g = np.column_stack([X.ravel(), Y.ravel()]); thin = view(1, circle(9.0)); ft = off(thin, box)
    W = turn_back(ft(g), -fi(g) - 0.75, 4.0).reshape(X.shape); path = max(level_lines(W, X, Y, [0.0]), key=len); path = densify(path, 0.1)[:-1]
    on = -fi(path) - 0.75 > np.abs(ft(path)); print("photon ring", len(path), on.sum())
    s0 = int(np.argmax(~on)); path = np.roll(path, -s0, axis=0); on = np.roll(on, -s0); k = np.flatnonzero(on); q = path[max(k[0] - 60, 0):k[-1] + 60]
    e = np.arange(len(q)) * 0.1; e = np.minimum(e, e[::-1]); w = PAIR * np.sqrt(1 - (1 - np.clip(e / 4, 0, 1)) ** 2)
    q = np.vstack([shifted(q, w), shifted(q, -w)[::-1]]); red.append(np.vstack([q, q[:1]]))

    # the hole: one dark disc behind the disk, the same tone above and below it; darkest at the rim, a little lighter at the middle
    lat = BC * S - np.hypot(X - C[0], Y - C[1])
    for dist, near, far, soft in ((-fi(g), 0.48, 0.68, 1.5), (fo(g), 0.40, 0.42, 0.8)):
        dist = dist.reshape(X.shape) - 0.7; black += fill(np.nan_to_num(turn_back(lat, dist, soft), nan=-1), X, Y, np.minimum(lat, dist).max(), near, far)
    dark_plan += graded_disc(Q, 2 * S * K, 0.5, 0.6)
    return {"layers": [("disk, bright eye, body", BLUE, ordered(blue) + ordered(flat)), ("ghost image", RED, ordered(red)),
                       ("dark wing, hole", BLACK, ordered(black) + ordered(dark_plan))], "bounds": (15, 15, 282, 195)}
