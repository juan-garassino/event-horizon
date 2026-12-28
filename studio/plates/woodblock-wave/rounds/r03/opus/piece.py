"""THE WAVE THAT NEVER LANDS, round 3. One field, one wave.

A calm sea lies on the plane of the disk: straight, parallel swell lines that part round a clearing of radius a about the
hole (ideal flow past a disc). The gas then turns at the true orbital rate r^-1.5 for a time t. The swell label of a disk
point is therefore
    D(r, phi) = -(r - a^2 / r) sin(chi),   chi = phi - t r^-1.5,
and the sheet shows level lines of D through the exact lens map. Far away they are still calm. Near the hole they are
wound up, and light bending lifts the far side of the disk over the hole: that lifted, wound tongue is the wave.
By hand: the foam edge (the talons). Inside the crest D gets the smoothest correction that makes that edge a level line,
so the same swell lines run on into the talons and turn back there."""
from lens import *
from field import *
from scipy.ndimage import map_coordinates, spline_filter, gaussian_filter1d
from scipy.interpolate import PchipInterpolator
from scipy.sparse.linalg import splu
from PIL import Image, ImageDraw

d = np.radians
P = dict(inc=60, scale=3.7, cx=122.0, cy=96.5, roll=-11.0, t=260.0, a=18.0, shore=.3,   # view (mm per M; hole on the frame) and sea
         h=.25, box=(6, 8, 215, 140), kappa=.72, foam=5.5, reach=14.0,       # foam: rise (M/mm^2) and level (M); how far (mm) it is felt
         leave=150, land=88,                                   # azimuth (deg) where the exact shore turns into the lip, and where it takes over again
         # talons: tip, direction there, reach of the two sides; hollows between them: point, direction
         talons=[((57, 106), 47, 24, 19), ((77, 94), 50, 17, 8), ((91.5, 97.5), 47, 22, 14), ((107.5, 75.5), 38, 14, 9)],
         hollows=[((64.5, 74), -28, 3.4), ((79.5, 65.5), -26, 3.4), ((95.5, 57), -20, 3.4)])
W0, H0, PITCH = 267.0, 180.0, .47

# ---- light: u'' = -u + 3u^2, u(0) = 0, u'(0) = 1/b, tabulated; psi is the angle swept since the camera
NQ, NP = 1601, 1441
QS, PS = np.linspace(0, 1 / 1.2, NQ), np.linspace(0, 2 * np.pi, NP)


def orbits(sub=4):
    k, u, v, out = PS[1] / sub, np.zeros(NQ), QS.copy(), [np.zeros(NQ)]
    g = lambda u: -u + 3 * u * u
    for _ in range(NP - 1):
        for _ in range(sub):
            a1, b1 = v, g(u); a2, b2 = v + k / 2 * b1, g(u + k / 2 * a1); a3, b3 = v + k / 2 * b2, g(u + k / 2 * a2)
            a4, b4 = v + k * b3, g(u + k * a3)
            u = np.clip(u + k / 6 * (a1 + 2 * a2 + 2 * a3 + a4), -3, 1.5); v = np.clip(v + k / 6 * (b1 + 2 * b2 + 2 * b3 + b4), -9, 9)
        out.append(u.copy())
    return np.array(out).T


TAB = spline_filter(orbits(), order=3)
look = lambda q, psi: map_coordinates(TAB, [q / QS[1], psi / PS[1]], order=3, mode="nearest", prefilter=False)
ease = lambda x: (lambda x: x * x * (3 - 2 * x))(np.clip(x, 0, 1))
arc = lambda c: np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]


class Sea:
    def __init__(s, p=P):
        s.p, s.i, s.c, s.k = p, d(p["inc"]), np.cos(d(p["roll"])), np.sin(d(p["roll"]))

    def plane(s, X, Y, n=0):
        """Page (mm, y down) -> the point (r, phi) of the disk plane that this ray reaches; n = 1: after going round the hole."""
        x, y = (X - s.p["cx"]) / s.p["scale"], (s.p["cy"] - Y) / s.p["scale"]; x, y = s.c * x + s.k * y, -s.k * x + s.c * y
        b = np.hypot(x, y) + 1e-9; ex, ey = x / b, y / b; a = np.arctan2(1 / np.tan(s.i), np.abs(ey) + 1e-12)
        psi = np.where(ey >= 0, np.pi - a, a) + n * np.pi; u = look(np.clip(1 / b, 0, QS[-1]), psi)
        return np.where(u > 1e-6, 1 / np.maximum(u, 1e-6), np.nan), np.arctan2(np.sin(psi) * ey * np.cos(s.i) - np.cos(psi) * np.sin(s.i), np.sin(psi) * ex)

    def page(s, r, phi, n=0):
        """The inverse: disk point -> page (mm), by bisection on the impact parameter."""
        cp = -np.sin(phi) * np.sin(s.i); sp = np.sqrt(1 - cp * cp); ex, ey, psi = np.cos(phi) / sp, np.sin(phi) * np.cos(s.i) / sp, np.arccos(cp)
        if n: ex, ey, psi = -ex, -ey, 2 * np.pi - psi
        lo, hi = np.zeros(len(r)), np.full(len(r), QS[-1])
        for _ in range(42):
            m = (lo + hi) / 2; up = look(m, psi) * r > 1; hi = np.where(up, m, hi); lo = np.where(up, lo, m)
        x, y = 2 / (lo + hi) * ex, 2 / (lo + hi) * ey
        return np.column_stack([s.p["cx"] + s.p["scale"] * (s.c * x - s.k * y), s.p["cy"] - s.p["scale"] * (s.k * x + s.c * y)])

    def depth(s, r, phi):
        return -(r - s.p["a"] ** 2 / r) * np.sin(phi - s.p["t"] * r ** -1.5)

    def swell_line(s, c, n=0, far=170.0):
        """The level line D = c in closed form: r - a^2/r = c / -sin(chi). Runs from the right frame (chi = 0) to the left (-pi)."""
        X = np.geomspace(1e-3, far, 1500); chi = np.unique(np.r_[-np.arctan2(c, X), -np.pi + np.arctan2(c, X), np.linspace(-np.pi + .01, -.01, 5000)])[::-1]
        q = c / -np.sin(chi); r = (q + np.sqrt(q * q + 4 * s.p["a"] ** 2)) / 2; ok = r < far; chi, r = chi[ok], r[ok]
        phi = chi + s.p["t"] * r ** -1.5; return s.page(r, phi, n), phi

    def shore(s):
        """The bold contour in one stroke: back of the wave, lip, talons, face, trough. Returned in three parts."""
        c, phi = s.swell_line(s.p["shore"]); tip = int(np.argmax(phi)); dg = np.degrees(phi)
        i = int(np.argmin(np.abs(dg[:tip] - s.p["leave"]))); j = tip + int(np.argmin(np.abs(dg[tip:] - s.p["land"])))
        tan = lambda k: (c[k + 3] - c[k - 3]) / np.hypot(*(c[k + 3] - c[k - 3])); e = lambda g: np.array([np.cos(d(g)), np.sin(d(g))])
        def bez(p0, t0, p1, t1):
            u = np.linspace(0, 1, 300)[:, None]; return (1 - u) ** 3 * p0 + 3 * u * (1 - u) ** 2 * (p0 + t0) + 3 * u * u * (1 - u) * (p1 - t1) + u ** 3 * p1
        T, H = s.p["talons"], s.p["hollows"]; at, dr, foam = c[i], tan(i) * 19, []
        for n, (tp, g, ra, rb) in enumerate(T):
            foam.append(bez(at, dr, np.array(tp, float), e(g) * ra))
            if n < len(H): q, g2, w = H[n]; nxt, nd = np.array(q, float), e(g2) * w
            else: nxt, nd = c[j], tan(j) * 26
            foam.append(bez(np.array(tp, float), -e(g) * rb, nxt, nd)); at, dr = nxt, nd
        return c[:i + 1], foam, c[j:]

    def field(s):
        """D on the page grid. Outside the crest it is exact; inside, it is relaxed to be zero on the drawn foam edge."""
        h = s.p["h"]; X, Y = np.meshgrid(np.linspace(0, W0, int(round(W0 / h)) + 1), np.linspace(0, H0, int(round(H0 / h)) + 1))
        back, foam, face = s.shore(); C = np.vstack([back] + foam + [face]); r, phi = s.plane(X, Y); F = s.depth(r, phi) - s.p["shore"]
        im = Image.new("1", X.shape[::-1]); ImageDraw.Draw(im).polygon([tuple(q) for q in np.clip(np.vstack([C, [C[-1, 0], 900], [C[0, 0], 900]]) / h, -9e3, 9e3)], fill=1); M = np.array(im)
        x0, y0, x1, y1 = s.p["box"]; I, J = slice(int(y0 / h), int(y1 / h) + 1), slice(int(x0 / h), int(x1 / h) + 1)
        U = np.where(M, F, 0.); m, G, B, R = M[I, J].copy(), np.nan_to_num(F[I, J]), U[I, J].copy(), np.nan_to_num(r[I, J])
        m[[0, -1]] = False; m[:, [0, -1]] = False; idx = -np.ones(m.shape, int); idx[m] = np.arange(m.sum()); a, c = np.nonzero(m); k = idx[m]
        lap = sum(G[a + da, c + dc] - G[a, c] for da, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)))
        # with the swell's own curvature the solution is D itself; below the undisturbed crest (r < a) it hands over to a flat sheet of foam
        az = np.mod(np.degrees(phi[I, J][m]) + 90, 360) - 90                    # only in the crest: azimuth beyond about 70 degrees
        w = 1 - (1 - ease((R[m] - s.p["a"] + .5) / 2.5)) * ease((az - 62) / 30); q = (1 - w) * s.p["kappa"] * h * h; hold = w * (h / s.p["reach"]) ** 2
        rhs = -w * lap + hold * G[m] + q; hold = hold + q / s.p["foam"]
        rows, cols, vals = [k], [k], [4. + hold]
        for da, dc in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            q = idx[a + da, c + dc]; ok = q >= 0; rows.append(k[ok]); cols.append(q[ok]); vals.append(np.full(ok.sum(), -1.)); rhs[~ok] += B[(a + da)[~ok], (c + dc)[~ok]]
        B[m] = splu(coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(k),) * 2).tocsc(), permc_spec="MMD_AT_PLUS_A").solve(rhs)
        U[I, J] = B; U[~M] = np.nan
        return X, Y, U


def brush(c, weight, side=-1, peel=5.5):
    """A cut-block line beside c. Its far edge is one smooth curve that opens from c and closes on it again. Between the two, a
    fill line peels off its neighbour tangentially as soon as the wedge is wide enough for the pen, and lies down on it again."""
    c = densify(c, .2); s = arc(c); t = np.gradient(c, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-9)[:, None]
    nrm = side * np.column_stack([-t[:, 1], t[:, 0]]); w = gaussian_filter1d(weight(s / s[-1], c), 8, mode="nearest"); w[[0, -1]] = np.minimum(w[[0, -1]], weight(s[[0, -1]] / s[-1], c[[0, -1]])); step, out = int(peel / .2), []
    out += [(c + nrm * w[:, None])[a:b] for a, b in runs(w > (.12 if peel == 5 else .05)) if s[b - 1] - s[a] > 4]
    for k in range(1, 9):
        for a, b in runs(w >= (k + .97) * PITCH):
            if s[b - 1] - s[a] < 3: continue
            a, b = max(a - step, 0), min(b + step, len(c)); up = np.ones(b - a)
            if a > 0: up *= ease(np.arange(b - a) / step)
            if b < len(c): up *= ease(np.arange(b - a)[::-1] / step)
            on = up > .1; out.append((c[a:b] + nrm[a:b] * (PITCH * (k - 1 + up))[:, None])[on])
    return out


BANDS = ((2.3, 6.4, .51, .51), (7.9, 13.3, .475, .56), (14.7, 18.6, .49, .62))      # first and last depth of a stripe (M), step at each
FADE = (19.6, 20.35, 21.2, 22.2, 23.35, 24.7)


def bands():
    """Levels of the field, in M: stripes of swell, each a graded wipe, thinning out into the paper."""
    out = []
    for a, b, p, q in BANDS:
        v = a
        while v < b: out.append(v); v += p + (q - p) * (v - a) / (b - a)
    return out + list(FADE)


def second_image(sea):
    """The same wave seen again, by light that went once round the hole: one swelling stroke between its two true edges."""
    c, phi = sea.swell_line(sea.p["shore"], 1); k = int(np.argmax(phi)); inner = densify(c[k:], .1)
    far = phi[0] - np.linspace(0, 2.6, 900)                     # beyond the shore line's far end: the calm, distant sea, up to the image of the sky
    outer = np.vstack([c[:k + 1][::-1], sea.page(np.full(900, 170.), far, 1)[1:]]); outer = smooth(outer, 1.0)
    gap = cKDTree(inner).query(outer)[0]; top = int(np.argmax(gap)); rim = np.hypot(*(outer - [sea.p["cx"], sea.p["cy"]]).T) - BC * sea.p["scale"]
    (ax, ay), (bx, by) = outer[top + 1] - outer[top], inner[cKDTree(inner).query(outer[top])[1]] - outer[top]; side = np.sign(ax * by - ay * bx)
    outer = outer[int(np.argmax(gap > .2)):top + int(np.argmax((gap < .25)[top:] | (rim < 2.8)[top:]))]     # stops short of the rim, so it never touches the hole
    return [outer] + brush(outer, lambda s, q: cKDTree(inner).query(q)[0] * ease((1 - s) / .22), side, 5)


def piece(p=P):
    sea = Sea(p); X, Y, U = sea.field(); sc = p["scale"]; world = lambda q: np.column_stack([(q[:, 0] - p["cx"]) / sc, (p["cy"] - q[:, 1]) / sc])
    blue = level_lines(U, X, Y, bands(), minlen=6)
    back, foam, face = sea.shore(); page = lambda c: c[(c[:, 0] > -25) & (c[:, 0] < W0 + 25)]; back, face = page(back), page(face)
    black, white = [np.vstack([back] + foam + [face])], cKDTree(np.vstack(blue))
    weigh = lambda x, w: lambda s, c: PchipInterpolator(x, w)(s)
    # back and face swell outwards, so the shore itself stays exact; the talons swell inwards and keep a white edge of foam before the blue
    black += brush(np.vstack([back, foam[0]]), weigh([0, .2, .5, .74, .9, 1], [.55, 1.3, 3.33, 3.33, 1.2, 0]), 1)
    black += brush(np.vstack([foam[-1], face]), weigh([0, .02, .055, .17, .40, .58, .82, 1], [0, .04, .55, .9, 3.33, 3.33, 1.3, .55]), 1)
    for n in range(1, len(foam) - 1):
        other, top = cKDTree(foam[n + 1 if n % 2 == 0 else n - 1]), .75 if n % 2 else 1.42
        black += brush(foam[n], lambda s, c: np.minimum.reduce([top * np.sin(np.pi * s) ** .8, np.maximum(gaussian_filter1d(white.query(c)[0], 25) - 1.1, 0), .40 * other.query(c)[0]]), peel=4.5)
    hole = graded_disc((p["cx"], p["cy"]), BC * sc, .462, .56, (.10, .12)); hole = [np.vstack([q[g:-1], q[:g + 1]]) for g, q in ((int(720 * (.382 * n % 1)), q) for n, q in enumerate(hole))]
    return {"layers": [("sea", BLUE, [world(q) for q in blue]), ("second image", RED, [world(q) for q in second_image(sea)]), ("key block and hole", BLACK, [world(q) for q in black + hole])],
            "bounds": (-p["cx"] / sc, (p["cy"] - H0) / sc, (W0 - p["cx"]) / sc, p["cy"] / sc)}
