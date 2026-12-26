"""THE WAVE THAT NEVER LANDS, round 2. A sheet of disk gas (60 degrees, exact lens map) rears up behind the hole and
breaks over it, while its near side, reaching in to 6.5M, passes in front of the hole.

The sheet's outline is drawn by hand in page millimetres, then read back as gas radius r(alpha) through the lens map;
the stripes are blends of those radii pushed through the map again. Page mm, y down, everywhere below."""
from lens import *
from forms import *
from forms import _resample
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline

d = np.radians
L = Lens(60, True)
S = 4.4                                         # mm per M
C = np.array([117.0, 121.0])                    # the hole
TILT = d(20)                                    # page tilt: the near side points down and to the right
PRUSSIAN = "#1f4fb4"


def exact_near(lens):
    """The kit table falls back on a flat-space ellipse where a ray has no periastron (b < 3 sqrt 3, the near side
    close in), which leaves a step at b = 3 sqrt 3. Solve those bearings exactly: the ray leaves the gas outwards, so
    the angle it sweeps is the integral of du / sqrt(1/b^2 - u^2 (1 - 2u)) from 0 to 1/r."""
    grid = lens._b[0].grid; tab = np.array(lens._b[0].values); A, Rr = np.meshgrid(*grid, indexing="ij")
    ca = np.cos(A); gam = np.arccos(ca / np.sqrt(ca ** 2 + 1 / np.tan(lens.incl) ** 2)); x, w = np.polynomial.legendre.leggauss(24)
    x, w = (x + 1) / 2, w / 2; u1 = 1 / Rr; top = Rr / np.sqrt(1 - 2 / Rr)

    def sweep(b):
        u = u1[..., None] * (1 - x ** 2)
        return (w * 2 * x * u1[..., None] / np.sqrt(np.maximum(1 / b[..., None] ** 2 - u ** 2 * (1 - 2 * u), 1e-15))).sum(-1)
    lo, hi = np.full_like(top, 1e-3), top * (1 - 1e-9); direct = sweep(hi) > gam
    for _ in range(50): m = (lo + hi) / 2; big = sweep(m) > gam; hi = np.where(big, m, hi); lo = np.where(big, lo, m)
    lens._b[0] = RGI(grid, np.where(direct, lo, tab), bounds_error=False, fill_value=np.nan)
    return float(np.abs(lo - tab)[direct & (tab > 5.25)].max()), float(np.abs(lo - tab)[direct & (tab < 5.19)].max())


CHECK = exact_near(L)                           # (difference where the table is exact, where it was not)


def scr(al, r, n=0):
    """Page point of the disk gas seen at screen bearing al (0 = near side), radius r, image order n."""
    b = L.b(n, np.asarray(al, float), np.broadcast_to(r, np.shape(al))) * S; t = al - np.pi / 2 + TILT
    return C + np.column_stack([b * np.cos(t), -b * np.sin(t)])


def gas(p):
    """Inverse: page points -> (bearing, unwrapped along the list; gas radius)."""
    v = (np.asarray(p, float) - C) * [1, -1]; al = np.unwrap(np.arctan2(v[:, 1], v[:, 0]) + np.pi / 2 - TILT)
    grid = np.geomspace(6.001, 90, 600); out = []
    for a, b in zip(al, np.hypot(*v.T) / S): out.append(np.interp(b, L.b(0, np.full(600, a), grid), grid))
    return al, np.array(out)


def spline(p, n=700):
    p = np.asarray(p, float); s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T) ** .5)]
    return even(CubicSpline(s, p)(np.linspace(0, s[-1], n)))


def even(c, step=.25): return densify(np.asarray(c, float), step)
def arc(c): return np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]


def offset(c, mm, side):
    t = np.gradient(c, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-9)[:, None]
    return c + side * np.column_stack([t[:, 1], -t[:, 0]]) * np.broadcast_to(mm, len(c))[:, None]


# ---- the sheet: back and belly, from the tail tip round the hole to the crest
TAIL = (17, 133)
BACK = [TAIL, (31, 161), (60, 180), (102, 190), (150, 192), (200, 184), (243, 162), (269, 128), (271, 90), (250, 57),
        (212, 33), (165, 20), (120, 17), (84, 26), (58, 46), (44, 72), (42, 97), (54, 118)]
BELLY = [TAIL, (37, 156), (64, 165), (92, 162), (112, 151), (128, 135), (143.5, 120.5), (154, 106), (153, 91), (138, 81), (119, 81), (103, 91)]
aB, rB = gas(spline(BACK)); aI, rI = gas(spline(BELLY))
fB, fI = (lambda al: np.interp(al, aB, np.log(rB))), (lambda al: np.interp(al, aI, np.log(rI)))


def sheet(al, k): return scr(al, np.exp(fB(al) * (1 - k) + fI(al) * k))


# ---- claws: (outer edge, inner edge), each from the root to the shared tip; front to back
A_IN = [(108, 60), (92, 53), (75, 57), (61, 71), (53, 92), (54, 118)]
B_OUT = [(85, 49), (71, 68), (65, 91), (76, 115)]
B_IN = [(120, 70), (106, 65), (91, 71), (79, 87), (76, 115)]
C_OUT = [(105, 58), (94, 72), (87, 87), (89, 103)]
C_IN = [(125, 73.5), (116, 72), (106, 76), (96, 87), (89, 103)]
D_OUT = [(119, 64), (109, 76), (103, 91)]


def land(c, edge, ok=True):
    """The parts of c that stay clear of an edge, each carried on over the last 2.5 mm until it arrives on that edge."""
    dist, near = cKDTree(edge).query(c); far = (dist > .45) & ok; out = []
    for g, h in runs(far):
        if (h - g) * .25 < 4: continue
        g0, h0 = g, h
        while g > 0 and g0 - g < 6 and dist[g - 1] > .15: g -= 1
        while h < len(c) and h - h0 < 6 and dist[h] > .15: h += 1
        hit = lambda i, s: edge[np.clip(near[i] + s * int(np.sign(near[min(i + 4, len(c) - 1)] - near[max(i - 4, 0)])) * 4, 0, len(edge) - 1)]
        q = c[g:h]
        if g > 0 and dist[g] < .6: q = np.vstack([hit(g, -1), q])
        if h < len(c) and dist[h - 1] < .6: q = np.vstack([q, hit(h - 1, 1)])
        out.append(q)
    return out


def flow(a, b, pitch):
    """Lines beside edge a, each ending on edge b (ink touching ink). a and b share both tips."""
    a, b = even(a), even(b); poly = MPath(np.vstack([a, b[::-1]])); m = len(a) // 2
    side = 1 if poly.contains_point(offset(a, .2, 1)[m]) else -1; full = cKDTree(b).query(a)[0].max()
    out = [a] + land(b, a)
    for at in np.arange(pitch, full, pitch):
        c = offset(a, at, side); out += land(c, b, poly.contains_points(c))
    return out


def ramp(x):
    """How a pass leaves its neighbour: at once but gently, easing out to full pitch over 25 mm."""
    return 1 - (1 - np.clip(x / 25, 0, 1)) ** 5


def swell(c, weight, side, pitch=.52):
    """A cut-block line: extra passes on one side, each leaving and rejoining its neighbour over up to 25 mm."""
    c = even(c); mm = arc(c); w = weight(mm / mm[-1]) * np.ones(len(c)); prev = np.zeros(len(c)); out = [c]
    for k in range(1, 12):
        rr = [q for q in runs(w >= (k - .5) * pitch) if (q[1] - q[0]) * .25 > 14]
        if not rr: break
        g, h = max(rr, key=lambda q: q[1] - q[0]); x = np.minimum(mm[g:h] - mm[g], mm[h - 1] - mm[g:h])
        now = prev.copy(); now[g:h] = prev[g:h] + pitch * ramp(x * max(1, 25 / (x.max() * .8)))
        out.append(offset(c, now, side)[g:h]); prev = now
    return out


def hide(strokes, *polys, least=1.5, gap=0):
    """Remove what lies behind nearer forms."""
    out = []
    for q in strokes:
        q = even(q); ok = np.ones(len(q), bool)
        for p in polys: ok &= ~MPath(p).contains_points(q) & (gap == 0 or cKDTree(even(p)).query(q)[0] > gap)
        out += [q[g:h] for g, h in runs(ok) if (h - g) * .25 > least]
    return out


def bump(s, p=1.0, e=1.0): return np.sin(np.pi * np.clip(s, 0, 1) ** p) ** e


def leaf(k0, k1, a0, a1, pitch):
    """A stripe between depths k0 and k1 of the sheet, closing to a point at both ends (bearings a0, a1)."""
    u = np.linspace(0, 1, 1400); al = a0 + (a1 - a0) * u
    e = np.sin(np.clip(np.minimum(u / .42, (1 - u) / .30), 0, 1) * np.pi / 2) ** .6; m, h = (k0 + k1) / 2, (k1 - k0) / 2
    m = m + (.5 - m) * .35 * (1 - np.minimum(u / .4, 1)) ** 2       # the tips gather in the middle of the thin tail
    return flow(sheet(al, m - h * e), sheet(al, m + h * e), pitch)


def shade(inner, wide, u0, u1, pitch=.52):
    """The dark underside of a claw: a leaf lying 2.6 mm inside its lower edge, at most wide mm deep, pointed at both ends."""
    a = _resample(spline(inner), 900); u = np.linspace(0, 1, 900); q = slice(int(u0 * 900), int(u1 * 900))
    lo = offset(a, 2.4, -1); hi = offset(a, 2.4 + wide * bump((u - u0) / (u1 - u0), .9, .9), -1)
    return flow(lo[q], hi[q], pitch)


def piece():
    a = np.linspace(aB[0], aB[-1], 2600); back = sheet(a, 0); ai = np.linspace(aI[0], aI[-1], 2600); belly = sheet(ai, 1)
    ai_, bi, bo, ci, co, do = map(spline, (A_IN, B_IN, B_OUT, C_IN, C_OUT, D_OUT))
    iA = int(np.argmin(np.hypot(*(back - A_IN[0]).T))); pA = np.vstack([back[iA:], ai_[::-1]])
    pB, pC = np.vstack([bo, bi[::-1]]), np.vstack([co, ci[::-1]])
    body = np.vstack([back[:iA], belly[::-1]])
    key = swell(back, lambda s: 3.4 * bump(s, .95, .7), 1)
    key += swell(belly, lambda s: 2.2 * bump(s, 1.0, .8), -1)
    key += swell(ai_, lambda s: 1.8 * bump(s, 1, .8), -1)
    key += hide(swell(bo, lambda s: 1.8 * bump(s, 1, .8), +1) + swell(bi, lambda s: 1.3 * bump(s, 1, .8), -1), pA, least=8)
    key += hide(swell(co, lambda s: 1.8 * bump(s, 1, .8), +1) + swell(ci, lambda s: 1.3 * bump(s, 1, .8), -1), pA, pB, least=8)
    key += hide(swell(do, lambda s: 1.3 * bump(s, 1, .8), +1), pA, pB, pC, least=8)
    blue, t = [], aB[0]
    for k0, k1, a0, a1, p in ((.045, .14, t + .6, d(180), .52), (.185, .25, t + .6, d(172), 1.05), (.295, .385, t + .65, d(171), .52),
                              (.435, .50, t + .8, d(167), 1.05), (.55, .64, t + .85, d(160), .52), (.69, .75, t + 1., d(151), 1.05), (.80, .87, t + 1.1, d(147), .52)):
        blue += leaf(k0, k1, a0, a1, p)
    blue += shade(A_IN, 8.5, .16, .93)
    blue += hide(shade(B_IN, 7, .16, .93), pA)
    blue += hide(shade(C_IN, 5, .16, .9), pA, pB)
    # the hole: rings, their lower part behind the near side of the sheet
    th = np.linspace(-np.pi / 4, 7 * np.pi / 4, 1441); un = np.column_stack([np.cos(th), np.sin(th)]); RS = BC * S
    hole = hide([C + q * un for q in np.linspace(RS, .36, 47)], body, gap=.12)
    # the same sheet seen a second time, under the hole (order 1 shows the gas on the opposite bearing)
    al = np.linspace(d(-75), d(40), 1600); opp = al + np.pi; u = np.linspace(0, 1, len(al))
    r0, r1 = np.exp(fI(np.clip(opp, *aI[[0, -1]]))), np.exp(fB(opp)); r0 = np.maximum(r0, 11)
    g0, g1 = scr(al, r0, 1), scr(al, r1, 1); e = np.sin(np.minimum(u / .55, 1) * np.pi / 2)[:, None] ** .8
    red = hide(flow(g1, g1 + (g0 - g1) * e, .5), body, gap=.12)
    f = lambda q: np.asarray(q) * [1, -1]
    lay = [("sheet", PRUSSIAN, blue), ("second image", RED, red), ("key block", BLACK, key + hole)]
    return {"layers": [(n, c, [f(q) for q in s]) for n, c, s in lay], "bounds": (15, -195, 282, -15)}


if __name__ == "__main__":
    print(CHECK, rB.min(), rB.max(), rI.min(), rI.max(), np.diff(aB).min(), np.diff(aI).min())
    for n in ("A_IN", "B_OUT", "B_IN", "C_OUT", "C_IN", "D_OUT"): print(n, gas(globals()[n])[1].round(1))
