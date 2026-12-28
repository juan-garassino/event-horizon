"""BAUHAUS DISK / opus r08: ONE SURFACE, SEEN THREE TIMES. The tilted disk of r05 to r07 (80 degrees, camera rolled 30).

There is one smooth function on the disk,  H = r - A * light - B * shift,  and every blue and black line of the disk, in the image
and in the plan, is a closed level line of it. "light" is the true observed flux, "shift" the true redshift dimming (1+z)^4 - 1 under a window that is flat at 6M. H
equals r at 6M and tends to r far out, so the lines are orbits there; in between it has two hollows. Lines round the hollow of the light
are the bright eye, lines round the hollow of the redshift the dark eye, all others go round the hole and both eyes. The same function is
sent through the lens to the direct image and to the ghost, and drawn flat in the plan. Where the disk hides the ghost and the hole, their
lines turn and run back (turn_back) instead of being cut; the thin red loop round the hole is the rest of the ghost, seen above it. World units: mm on the sheet, y up."""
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
C, Q = np.array([153.7, 100.9]), np.array([246.6, 48.9])          # hole in the image, hole in the plan
INCL, ROLL = np.radians(80), np.radians(30)
U, N = np.array([np.cos(ROLL), np.sin(ROLL)]), np.array([-np.sin(ROLL), np.cos(ROLL)])
R_IN, H_OUT, R_BODY = 6.0, 22.5, 12.0
A, B, WIN = 13.0, 16.0, (3, 3)                    # depth of the two hollows, in M; window of the shift, (1 - 6/r)^3 (6/r)^3
GAP_RING, GAP_DARK, GAP_BRIGHT, GAP_GHOST = (0.5, 0.75), (0.46, 0.48), (0.5, 0.65), (0.54, 0.62)     # tightest gap in mm, from the pass on
BODY, SMALL = 4.6, 2.2                           # radius of the body in mm: image; ghost and plan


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


window = lambda r: (1 - R_IN / r) ** WIN[0] * (R_IN / r) ** WIN[1]


def surface(a, r):
    """H on the disk."""
    b = lens_map(0).ev(r, np.mod(a, 2 * np.pi)); z = redshift_vec(r, a, INCL, 1.0, b)
    light, shift = flux_observed_vec(r, 1.0, z), (z**4 - 1) * window(r)
    return r - A * light / surface.peak[0] - B * shift / surface.peak[1]


def grid_ar(da=0.007, dr=0.035, top=32.0):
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


def part(q, c, R, spread=0.6):
    """The line parted round a disc of radius R at c, like a stream round a pillar: along each ray the distance d becomes the rho with
    rho - R (1 + x) exp(-x) = d, x = (rho / R - 1) / spread, so nothing enters the disc, spacing shrinks by 40 % at most, and the push dies out."""
    q = densify(q, 0.03 if np.hypot(*(q - c).T).min() < 2 * R else 0.3); v = q - c; d = np.maximum(np.hypot(*v.T), 1e-9)
    rho = np.r_[np.linspace(R, 9 * R, 6000), 400]; x = (rho / R - 1) / spread
    return c + v * (np.interp(d, rho - R * (1 + x) * np.exp(-x), rho) / d)[:, None]


def turn_back(lateral, dist, e=1.0, soft=2.0, reach=10.0, p=2.4):
    """One smooth field for a form that is partly hidden. ``lateral`` grows from the form's own rims inward, ``dist`` is the distance (mm) to
    the edge of what hides it, ``e`` the mm per unit of lateral there. A few ``reach`` from that edge the level lines are those of ``lateral``;
    near it each line turns through a corner of size ``soft``, follows the edge and runs back as its partner on the other side of the form."""
    Z, E = lateral + soft, dist / e * (1 + np.maximum(dist, 0) ** 2 / reach**2) + soft
    return (np.maximum(Z, 0.05) ** -p + np.maximum(E, 0.05) ** -p) ** (-1 / p) - soft


def least(x, y, w=0.8):
    """The smaller of two fields, with the crease between them rounded over a width w."""
    return (x + y - np.hypot(x - y, w)) / 2


def slope(F, n, AA, RR):
    """How fast F changes per mm of the sheet in view n, on the (alpha, r) mesh."""
    Fr, Fa = np.gradient(F, RR[:, 0], AA[0])
    if n == 2: f = np.unwrap(np.arctan2(np.sin(AA[0]) * np.cos(INCL), np.cos(AA[0]))); return np.hypot(Fr, Fa / np.gradient(f, AA[0]) / RR) / (S * K)
    m = np.mod(AA + n * np.pi, 2 * np.pi); b, br, ba = (lens_map(n).ev(RR, m, dx=i, dy=j) for i, j in ((0, 0), (1, 0), (0, 1)))
    return np.hypot(Fr / br, (Fa - Fr * ba / br) / b) / S


def ladder(F, G, v0, v1, gaps, sure=0.97):
    """Levels of F from v0 to v1 whose lines stand gaps[0] (at v0) to gaps[1] (at v1) mm apart where they are closest; G is the slope."""
    lo, hi = min(v0, v1), max(v0, v1); e = np.linspace(lo, hi, 61); k = np.digitize(F, e) - 1; m = (e[1:] + e[:-1]) / 2
    top = np.array([np.quantile(G[k == i], sure) if (k == i).any() else np.nan for i in range(60)]); ok = np.isfinite(top)
    top = gaussian_filter1d(np.interp(m, m[ok], top[ok]), 2, mode="nearest"); out, v = [], v0
    while lo <= v <= hi:
        out.append(v); v += np.sign(v1 - v0) * (gaps[0] + (gaps[1] - gaps[0]) * abs(v - v0) / abs(v1 - v0)) * max(np.interp(v, m, top), 1e-3)
    return out


def off(outline, stretch=None):
    """Signed distance (mm) to a closed outline (or to one stretch of it), positive outside, as a smooth surface over the middle of the sheet."""
    o = densify(outline, 0.05); x, y = np.arange(100, 225, 0.4), np.arange(35, 150, 0.4); X, Y = np.meshgrid(x, y); g = np.column_stack([X.ravel(), Y.ravel()])
    d = cKDTree(densify(outline if stretch is None else stretch, 0.05)).query(g)[0] * np.where(MPath(o[::8]).contains_points(g), -1, 1)
    f = RectBivariateSpline(y, x, d.reshape(X.shape)); return lambda q: f.ev(q[:, 1], q[:, 0])


def even(near, far, top):
    """Levels from 0 inward, the gap opening from near to far."""
    v, out = 0.0, []
    while v < top: out.append(v); v += near + (far - near) * v / top
    return out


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
    a, r = grid_ar(); AA, RR = np.meshgrid(a, r); al = np.linspace(0, 2 * np.pi, 3001); turn = (AA >= 0) & (AA < 2 * np.pi)
    b = lens_map(0).ev(RR, np.mod(AA, 2 * np.pi)); z = redshift_vec(RR, AA, INCL, 1.0, b)
    surface.peak = (flux_observed_vec(RR, 1.0, z).max(), ((z**4 - 1) * window(RR)).max()); H = surface(AA, RR)
    G0, G2 = slope(H, 0, AA, RR), slope(H, 2, AA, RR); right = turn & (AA < np.pi); left = turn & (AA > np.pi)
    lows = H[right].min(), H[left].min()

    # the pass between the two hollows: the lowest line that still goes round the hole and both eyes. Levels run from there up to the rim and
    # down into each hollow. The plan takes from the same lines those that have room at its scale
    top = next(lv for lv in np.arange(3.5, 7, 0.05) if any(ring for c, ring in closed_lines(H, a, r, lv))) + 0.12
    parts = (("ring", turn & (H > top - 0.3), H_OUT, GAP_RING, (0.55, 1.0)), ("dark", right & (H < top), lows[0] + 0.03, GAP_DARK, (0.52, 0.5)),
             ("bright", left & (H < top), lows[1] + 0.03, GAP_BRIGHT, (0.52, 0.52)))
    lines, count = [], {}
    for name, m, end, gap, gap_plan in parts:
        levels = ladder(H[m], G0[m], top, end, gap); room = ladder(H[m], G2[m], top, end, gap_plan, 0.93); count[name] = levels
        picks = {int(np.argmin(np.abs(np.array(levels) - v))) for v in room}
        for i, lv in list(enumerate(levels))[0 if name == "ring" else 1:]:
            for c, ring in closed_lines(H, a, r, lv):
                if (ring and name == "ring" and c[:, 1].min() > 6.1) or (not ring and name != "ring" and (c[:, 0].mean() < np.pi) == (name == "dark")):
                    lines.append((c, name, lv, i in picks))
    rings = count["ring"]; print("plan", {n: sum(1 for l in lines if l[1] == n and l[3]) for n in count}, "pass", top, "lows", lows, {k: len(v) for k, v in count.items()})
    rim = np.column_stack([al, np.full_like(al, R_IN)])

    # the body: on the 12M orbit, straight above the hole in the image and straight below it in the ghost, between two lines
    al_b = np.pi - ROLL; h = surface(np.array([al_b]), np.array([R_BODY]))[0]; full = np.sort(np.r_[rings, count["dark"][1:]])
    k = np.searchsorted(full, h); lv_b = full[k - 1:k + 1].mean()
    body = np.array([[al_b, brentq(lambda q: surface(np.array([al_b]), np.array([q]))[0] - lv_b, 10.5, 24)]]); P0, P1, P2 = (view(n, body)[0] for n in range(3))
    print("body at r", body[0, 1], "H", h, lv_b, P0, P1, P2)

    img, plan = (lambda c: part(view(0, c), P0, BODY)), (lambda c: part(view(2, c), P2, SMALL))
    blue = [img(rim)] + [img(c) for c, k, lv, p in lines if k != "dark"] + graded_disc(P0, BODY - 0.35, 0.55, 0.8, (0.2, 0.15))
    flat = [plan(rim)] + [plan(c) for c, k, lv, p in lines if k != "dark" and p and (k != "ring" or c[:, 1].min() > 8.4)] + graded_disc(P2, SMALL - 0.45, 0.5, 0.6, (0.1, 0.1))
    black = [img(c) for c, k, lv, p in lines if k == "dark"]; dark_plan = [plan(c) for c, k, lv, p in lines if k == "dark" and p]
    print("extent", np.vstack(blue).min(0), np.vstack(blue).max(0), np.vstack(flat).min(0), np.vstack(flat).max(0))

    # the ghost: the same surface through the second lens map. The disk hides part of it. "depth" grows from both rims of the ghost disk
    # inward; past the first few lines it is the surface itself: rings on the outer side of the pass, the hollows on the inner side
    outer = img(max((c for c, k, lv, p in lines if lv == rings[-1]), key=len)); inner = img(rim)
    near = view(0, np.column_stack([np.linspace(-1.55, 1.55, 800), np.full(800, R_IN)])); fo, fi, fn = off(outer), off(inner), off(inner, near)
    page1 = view(1, np.column_stack([AA.ravel(), RR.ravel()])); below, above = (d.reshape(H.shape) for d in (fo(page1), -fi(page1))); t = RR - R_IN
    w = np.clip((RR - 7.2) / 3.0, 0, 1); w = w * w * (3 - 2 * w); up = H - top; up = (up + np.hypot(up, 0.15)) / 2
    Hg = H - up * (1 - w); vis = turn & (below > 0.5); red = []                                 # the low ridge between rim and hollows stays blank
    def ghost_field(mid):                                                 # mid: depth of the pass between rings and hollows, filled up near the edge
        mid = mid + 3 * np.exp(-(np.maximum(below, 0) / 4) ** 2); depth = least(H_OUT - H, mid + np.hypot(Hg - top, 2.0) - 2.0)
        return turn_back(least(depth, 1.7 * t + 0.3 * t**3, 0.3), below - 0.35, 0.9, 2.5, p=3.5)
    G = ghost_field(3.2); m = vis & (G > 0); room = ladder(G[m], slope(G, 1, AA, RR)[m], 0.15, G[m].max() - 0.15, GAP_GHOST, 0.8)
    k = int(np.searchsorted(room, 3.2)); G = ghost_field((room[k - 1] + room[k]) / 2); print("ghost levels", np.round(room, 2))    # the pass lies between two lines
    thin = turn_back(least(t, H_OUT - 0.3 - RR), above - 0.4, 0.3, 5.0, 3.0)
    for F, vs in ((G, room), (thin, [0.12])):
        red += [part(view(1, c), P1, SMALL) if F is G else view(1, c) for v in vs for c, ring in closed_lines(F, a, r, v)]
    red += graded_disc(P1, SMALL - 0.45, 0.5, 0.6, (0.1, 0.1))

    # the hole: circles where it is free, turning along the edge of the disk that crosses it; the same below the disk
    X, Y = grid((C[0] - 32, C[1] - 32, C[0] + 32, C[1] + 32), 900); g = np.column_stack([X.ravel(), Y.ravel()])
    lat = BC * S - np.hypot(X - C[0], Y - C[1])
    for d, near_gap, far, soft in ((-fn(g).reshape(X.shape), 0.48, 0.55, 1.2), (fo(g).reshape(X.shape), 0.42, 0.42, 0.5)):
        G = turn_back(lat, d - 0.55, 1.0, soft, 1e3); black += level_lines(G, X, Y, [0.05 + v for v in even(near_gap, far, G.max() - 0.3)])
    dark_plan += graded_disc(Q, 2 * S * K, 0.5, 0.6, (0.1, 0.1))
    return {"layers": [("disk, bright eye, body", BLUE, ordered(blue) + ordered(flat)), ("ghost image", RED, ordered(red)),
                       ("dark eye, hole", BLACK, ordered(black) + ordered(dark_plan))], "bounds": (15, 15, 282, 195)}
