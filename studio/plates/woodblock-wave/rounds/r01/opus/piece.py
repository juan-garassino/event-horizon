"""THE WAVE THAT NEVER LANDS, round 1. One trailing sheet of disk gas seen at 60 degrees through the exact lens map.

Every outline is a curve (phi, r) in the disk plane pushed through b(alpha, r). The sheet narrows inward as it
trails; each claw of the crest runs ahead of it by the Kepler lead r^-1.5 * dt (dt and the sheet itself are chosen)."""
from lens import *
from forms import *

d = np.radians
L = Lens(60, True)
BLUEP, INK = "#1f4fb4", BLACK
WIDTH = 66.4                                    # world units (M) across 267 mm
MM = WIDTH / 267.0
CX, CY = 3.55, 1.3                              # page centre
TILT = d(-10)
R = np.array([[np.cos(TILT), np.sin(TILT)], [-np.sin(TILT), np.cos(TILT)]])
P0, P1 = d(-152), d(112)                        # the sheet: tail tip to crest


def img(ph, r, n=0):
    """Disk point (phi, r) -> sheet, phi counted from the approaching-receding line, orbital motion = +phi."""
    ph, r = np.broadcast_arrays(np.asarray(ph, float), np.asarray(r, float))
    return L.image(n, ph + np.pi / 2, r) @ R


def edges(ph):
    """Outer (back) and inner edge radius of the sheet at azimuth ph. They meet at the tail tip."""
    s = np.clip((ph - P0) / (P1 - P0), 0, 1.4)
    out = 41 * (32.5 / 41) ** s
    inn = 30 * (10.2 / 30) ** s
    return out, out + (inn - out) * np.sin(np.minimum(s / .60, 1) * np.pi / 2) ** 1.25


def rad(ph, k):
    a, b = edges(ph)
    return a * (b / a) ** k                     # k = 0 on the back, 1 on the inner edge


def front(k):
    """Azimuth of the crest at depth k when it broke: the back overhangs, the inside lags."""
    return P1 - d(44) * np.asarray(k, float) ** 1.3


def smooth(x):
    x = np.clip(x, 0, 1); return x * x * (3 - 2 * x)


def offset(c, mm, side):
    """Shift a curve sideways by mm (scalar or per point) millimetres; side +1 = left of travel."""
    t = np.gradient(c, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-9)[:, None]
    return c + side * np.column_stack([-t[:, 1], t[:, 0]]) * (np.broadcast_to(mm, len(c)) * MM)[:, None]


def even(c, step=.3):
    return densify(np.asarray(c, float), step * MM)


def swell(c, weight, side, other=None, pitch=.48, ease=6.5):
    """A key line that swells like a cut block: extra passes leave the line and return where weight (mm) allows."""
    c = even(c); mm = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))] / MM; w = weight(mm / mm[-1]); out = []
    if other is not None:                       # never closer than 0.5 mm to the form's other side
        w = np.minimum(w, cKDTree(even(other)).query(c)[0] / MM * .42)
    for k in range(1, 9):
        for a, b in runs(w >= (k - .3) * pitch):
            if mm[b - 1] - mm[a] < 2.5 * ease: continue
            ramp = .5 + .5 * smooth(np.minimum(mm[a:b] - mm[a], mm[b - 1] - mm[a:b]) / ease)
            out.append(c[a:b] + (offset(c, 1, side)[a:b] - c[a:b]) * (pitch * (k - 1 + ramp))[:, None])
    return out


def flow(a, b, pitch, last=None):
    """Lines that run beside edge a, each one ending where it meets edge b. The step opens from pitch at a to last
    at the widest point (bokashi: the graded wipe of a woodblock). a and b share both tips."""
    a, b = even(a), even(b); path = MPath(np.vstack([a, b[::-1]])); mid = len(a) // 2; last = last or pitch
    side = 1 if path.contains_point(offset(a, .1, 1)[mid]) else -1; out = [np.vstack([a, b[::-1]])]
    tree = cKDTree(b); full = tree.query(a)[0].max() / MM; at = 0.0
    while at < full:
        at += pitch + (last - pitch) * min(at / full, 1)
        c = offset(a, at, side); ok = path.contains_points(c) & (tree.query(c)[0] > .43 * MM)
        out += [c[g:h] for g, h in runs(ok) if (h - g) * .3 > 5]
    return out


N = 6
KS = np.linspace(0, 1, N + 1) ** .95
DT = (100, 62, 92, 58, 86, 66)                  # how long (M) each claw has run ahead of the crest


def claw(i):
    """Claw i: azimuths of its two roots, their radii, middle radius, tip azimuth, spiral rate of its orbit."""
    f0, f1 = front(KS[i]), front(KS[i + 1]); r0, r1 = rad(f0, KS[i]), rad(f1, KS[i + 1]); rc = np.sqrt(r0 * r1)
    return f0, f1, r0, r1, rc, (f0 + f1) / 2 + rc ** -1.5 * DT[i] + d(12)


def rate(k):
    return .0504 + .184 * k                      # d ln r / d phi of the sheet at depth k, so claws leave it smoothly


def claw_sides(i, n=300):
    f0, f1, r0, r1, rc, tip = claw(i); u = np.linspace(0, 1, n) ** 1.6; km = (KS[i] + KS[i + 1]) / 2
    body = (1 - u ** 2) ** .85; neck = 1 - .40 * np.sin(np.clip(u / .14, 0, 1) * np.pi / 2) ** .5
    a, b = f0 + (tip - f0) * u, f1 + (tip - f1) * u
    pa = body * (neck if i else 1); pb = body * (neck if i < N - 1 else 1)
    spiral = lambda ph, f, k0: np.exp(-(rate(k0) * (1 - u) + rate(km) * u) * (ph - f) + rate(km) * u ** 2 * ((f0 + f1) / 2 - f))
    half0, half1 = np.log(r0 / rc), np.log(r1 / rc)
    ra, rb = rc * np.exp(half0 * pa) * spiral(a, f0, KS[i]), rc * np.exp(half1 * pb) * spiral(b, f1, KS[i + 1])
    return img(a, np.maximum(ra, 6.02)), img(b, np.maximum(rb, 6.02))


def vein(i):
    """The blue shade inside a claw: starts as a point in the foam, runs into the claw and closes before its tip.
    Built between the claw's own two sides, so it bends exactly as the claw does."""
    f0, f1, r0, r1, rc, tip = claw(i); f = (f0 + f1) / 2; q = rate((KS[i] + KS[i + 1]) / 2); full = np.log(r0 / r1)
    ph = np.linspace(f - d(13 + 7 * (i % 2)), f + (.56 if i < 4 else .30) * (tip - f), 600); u = np.linspace(0, 1, 600)
    e = np.sin(np.pi * u ** .8) ** .7 * (1 - .35 * u); c = np.log(rc) - q * (ph - f) - .08 * full
    return flow(img(ph, np.maximum(np.exp(c + .15 * full * e), 6.02)), img(ph, np.maximum(np.exp(c - .15 * full * e), 6.02)), .52, .8)


def leaf(k, hw, s0, s1, pitch, last):
    """A stripe of the sheet: a tapered band centred on depth k, closed at both ends."""
    u = np.linspace(0, 1, 900); ph = P0 + (P1 - P0) * (s0 + (s1 - s0) * u)
    e = np.sin(np.clip(np.minimum(u / .45, (1 - u) / .35), 0, 1) * np.pi / 2) ** .65
    return flow(img(ph, rad(ph, k - hw * e)), img(ph, rad(ph, k + hw * e)), pitch, last)


def ghost():
    """The same sheet seen a second time, by light that went round the hole (image order 1)."""
    ph = np.linspace(P0, P1 + d(35), 2400); a, b = edges(ph); a, b = img(ph, a, 1), img(ph, b, 1)
    wide = np.hypot(*(a - b).T) > .5 * MM; i, j = max(runs(wide), key=lambda q: q[1] - q[0])   # where a pen can tell the two edges apart
    a, b = a[i:j], b[i:j]; u = np.linspace(0, 1, j - i); e = (np.sin(np.clip(np.minimum(u, 1 - u) / .12, 0, 1) * np.pi / 2) ** .65)[:, None]
    return flow(a, a + (b - a) * e, .48)


def piece():
    black, blue = [], []
    sides = [claw_sides(i) for i in range(N)]
    ph = np.linspace(P0, front(0), 900); back = np.vstack([img(ph, rad(ph, 0)), sides[0][0][1:]])
    ph = np.linspace(P0, front(1), 900); belly = np.vstack([img(ph, rad(ph, 1)), sides[-1][1][1:]])
    crest = [sides[0][1][::-1]]
    for a, b in sides[1:-1]: crest += [a, b[::-1]]
    crest.append(sides[-1][0])
    black.append(np.vstack([back] + crest + [belly[::-1]]))      # the whole wave is one closed line
    black += swell(back, lambda s: 3.1 * np.sin(np.pi * s ** 1.05) ** .8, 1, belly)
    black += swell(belly, lambda s: 2.0 * np.sin(np.pi * np.clip((s - .12) / .88, 0, 1)), -1, back)
    for a, b in sides[1:]:
        black += swell(a, lambda s: 1.6 * np.sin(np.pi * np.clip(s / .85, 0, 1)), 1, b, ease=5)
    for k, hw, s0, s1, p, q in ((.205, .10, .20, .90, .5, 1.05), (.41, .078, .29, .86, .56, 1.15), (.585, .062, .34, .82, .66, 1.25),
                                (.735, .05, .40, .78, .8, 1.3), (.865, .038, .46, .73, 1.0, 1.4)):
        blue += leaf(k, hw, s0, s1, p, q)
    for i in range(5): blue += vein(i)
    th = np.linspace(0, 2 * np.pi, 721)
    black += contour_fill(BC * np.column_stack([np.cos(th), np.sin(th)]), .52 * MM)
    x, y = WIDTH / 2, WIDTH / 2 * 180 / 267
    return {"layers": [("sheet", BLUEP, blue), ("second image", RED, ghost()), ("key block", INK, black)], "bounds": (CX - x, CY - y, CX + x, CY + y)}
