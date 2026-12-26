"""THE PATTERN FALLS IN, round 4. A strict square lattice of equal dots on a flat screen behind a Schwarzschild hole; then white.

Exact ray trace: each ray obeys u'' = -u + 3 u^2 (u = 1/r, M = 1) from the far camera to the screen r cos(phi) = -D.
y(b) is the signed place on the screen where the ray of impact parameter b lands: y > 0 the direct image (black),
y < 0 the ray crossed behind the hole and every dot is seen a second time, mirrored and squeezed (red), y = 0 the
Einstein ring, b < 3 sqrt 3 the shadow. One dot stands exactly behind the hole and is seen as the ring. Every line is a
closed level line of one far function, a smooth hill standing on each dot, carried to the sheet by the inverse map b(y).
Nothing is clipped, masked, joined or ended."""
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import maximum_filter1d
from lens import *
from field import *

D = 16.0                                  # hole -> screen, in M: puts the Einstein ring at 1.84 shadow radii
RING = 63.0                               # mm, Einstein ring on the sheet
HOLE = (183.5, 106.0)                     # mm from the top left: golden section of the sheet width
STEP, DOT, TILT = 0.22, 0.455, 20.0        # lattice step (in Einstein radii), dot radius (in steps), lean of the rows (degrees)
ROWS = {2: 1, 1: 2, 0: 2, -1: 2, -2: 2, -3: 2, -4: 2, -5: 2, -6: 1, -7: 1, -8: 0}   # the cloth: half width of each lattice column
PEN, NEAR, FINE, OPEN = 0.3, 0.47, 0.40, 1.25       # mm: line width; tightest gap; the same inside the smallest red dots; growth toward the eye
RIM, FOCUS, SHIFT = 0.46, 0.70, 0.04      # the shadow: gap at its rim, at its focus, and how far the focus moves
T = np.linspace(0, 2 * np.pi, 24001); UNIT = np.c_[np.cos(T), np.sin(T)]


def landing(b, n=6000):
    """signed place on the screen for each impact parameter (RK4 in phi; nan if captured or never there)"""
    h = 2 * np.pi / n; acc = lambda u: -u + 3 * u * u; u, v = np.zeros_like(b), 1 / b
    out = np.full(b.shape, np.nan); go = np.ones(b.shape, bool); f = u * D + 1
    for i in range(n):
        a1, c1 = v, acc(u); a2, c2 = v + h / 2 * c1, acc(u + h / 2 * a1)
        a3, c3 = v + h / 2 * c2, acc(u + h / 2 * a2); a4, c4 = v + h * c3, acc(u + h * a3)
        U, V = u + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4), v + h / 6 * (c1 + 2 * c2 + 2 * c3 + c4)
        F = U * D + np.cos((i + 1) * h); hit = go & (f > 0) & (F <= 0); w = f[hit] / (f[hit] - F[hit])
        out[hit] = np.sin((i + w) * h) / (u[hit] + w * (U[hit] - u[hit]))
        go &= ~hit & (U < 0.5) & (U > -1e-9); u, v, f = np.where(go, U, 0), np.where(go, V, 0), np.where(go, F, -1)
    return out


def lens_map():
    b = BC + np.geomspace(0.9, 90, 1500); y = landing(b); ok = np.isfinite(y); b, y = b[ok], y[ok]
    assert (np.diff(y) > 0).all()
    return PchipInterpolator(y, b)


def shares(room, eye=0.5):
    """Levels of one dot (shares of its radius), edge first. ``room`` is the way from its edge to its eye on the tight side, in mm.
    As many as fit with a first gap of at least NEAR, opening steadily by OPEN; the last level stands ``eye`` gaps from the
    eye. A thin dot has an outline and, where there is room for it at FINE, one loop inside."""
    top = 1 - PEN / 2 / room; k = (OPEN - 1) / 2          # the pen line lies half a pen inside the edge: the ink is the dot
    n = int(room * top / NEAR / (1 + k) - eye)
    if n < 3: k = 0; n = int(room * top / NEAR - 0.3); eye = min(room * top / NEAR - n, 0.6)
    if n < 1: n = int(room * top / FINE >= 1.25); eye = min(max(room * top / FINE - n, 0.25), 0.6)
    v = np.arange(n + 1) / (n + eye); return top * (1 - (v + k * v * v) / (1 + k))


def vertices(q, turn=8.0, longest=0.38, shortest=0.03):
    """The same closed curve as a polyline: 0.4 mm chords on the flat, at most ``turn`` degrees per vertex round a tip. It starts
    at its sharpest point. Each vertex slides by at most 0.05 mm to where rounding to 0.01 mm moves it off the curve least."""
    q = q[:-1]; q = np.roll(q, int(np.argmax(np.hypot(*(q - q.mean(0)).T))) * -1, 0); q = np.vstack([q, q[:1]])
    d = np.diff(q, axis=0); ds = np.hypot(*d.T); a = np.r_[0, np.cumsum(ds)]
    t = np.linspace(0, a[-1], int(a[-1] / 0.002) + 1); p = np.c_[np.interp(t, a, q[:, 0]), np.interp(t, a, q[:, 1])]; h = t[1]
    z = p[:-1, 0] + 1j * p[:-1, 1]; w = 5; k = np.abs(np.angle((np.roll(z, -w) - z) * np.conj(z - np.roll(z, w)))) / (w * h)
    k = maximum_filter1d(k, 2 * int(0.04 / h) + 1, mode="wrap")
    c = np.r_[0, np.cumsum(h / np.clip(np.radians(turn) / np.maximum(k, 1e-9), shortest, longest))]
    at = np.interp(np.linspace(0, c[-1], max(int(np.ceil(c[-1])), 12) + 1), c, np.arange(len(t))).astype(int)
    r = np.round(p, 2); g = np.gradient(p, axis=0); g /= np.hypot(*g.T)[:, None]; off = np.abs((r - p)[:, 0] * g[:, 1] - (r - p)[:, 1] * g[:, 0])
    out = [r[at[0]]]
    for i in range(1, len(at) - 1):
        m = max(int(min(0.05 / h, 0.3 * min(at[i] - at[i - 1], at[i + 1] - at[i]))), 1); lo = max(at[i] - m, 0); out.append(r[lo + int(np.argmin(off[lo:at[i] + m + 1]))])
    out = np.array(out + [out[0]]); return out[np.r_[True, np.hypot(*np.diff(out, axis=0).T) > 1e-9]]


def through(v):
    """The renderer walks what it is given in 0.25 mm steps and keeps every second point, which chamfers sharp tips. Between two
    vertices this path detours to a point 0.25 mm from both, and that is the point it drops: what is drawn is v exactly
    (from lensed-sky r12)."""
    p, q = v[:-1], v[1:]; d = q - p; c = np.hypot(*d.T); n = np.c_[-d[:, 1], d[:, 0]] / c[:, None]
    out = np.empty((2 * len(v) - 1, 2)); out[::2] = v
    h = np.sqrt(np.maximum(0.0625 - c * c / 4, 0)); h[-1] -= 1e-4     # a hair short, so the last vertex is not written twice
    out[1::2] = (p + q) / 2 + n * h[:, None]; return out


def cloth(): return [(i, j) for i, w in ROWS.items() for j in range(-w, w + 1)]


def piece():
    b = lens_map(); E = float(b(0.0)); mm = RING / E; at = np.array(HOLE)

    def seen(P, sign):                                  # far points (in M) -> sheet (mm): one formula for both images
        d = np.hypot(*P.T); return at + mm * (b(sign * d) * sign / d)[:, None] * P

    a = np.radians(TILT); turn = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
    r = DOT * STEP * E; black, red = [], []; size = []
    for i, j in sorted(cloth(), key=lambda c: (np.arctan2(c[1], c[0]))):
        c = np.array([i, j]) @ turn * STEP * E
        d = np.hypot(*c)
        for sign, pen in ((1, black), (-1, red)):
            if d < 1e-9: S = shares(abs(float(b(sign * r)) - E) * mm, 0.6)        # exactly behind the hole: whole rings
            else:                                       # the tight side is the one nearer the hole, on the line to its centre
                q = b(sign * (d + r * np.array([-1, -0.9, 0.9, 1]))); room = min(abs(q[1] - q[0]), abs(q[3] - q[2])) * 10 * mm
                S = shares(room)
            pen += [seen(c + s * r * UNIT, sign) for s in S]; size.append((sign, i, j, len(S)))
    s = SHIFT * np.array([np.cos(a), np.sin(a)])
    disc = graded_disc(at, BC * mm, RIM, FOCUS, focus=s, n=1441)
    X = np.vstack(black); print(f"dots {len(cloth())} shadow {BC * mm:.1f} mm, black {len(black)} red {len(red)} disc {len(disc)}", X.min(0).round(1), X.max(0).round(1))
    print("loops per dot: black", sorted(n for g, *_, n in size if g > 0), "red", sorted(n for g, *_, n in size if g < 0))
    up = lambda S: [through(vertices(q)) * (1, -1) for q in S]
    return {"layers": [("mirrored image", RED, up(red)), ("direct image and shadow", BLACK, up(disc + black))],
            "bounds": (15.0, -195.0, 282.0, -15.0)}
