"""THE PATTERN FALLS IN, round 3. A round cloth of 60 dots hangs on a flat screen behind a Schwarzschild hole; then white.

Exact ray trace: each ray obeys u'' = -u + 3 u^2 (u = 1/r, M = 1) from the far camera to the screen r cos(phi) = -D.
y(b) is the signed place on the screen where the ray of impact parameter b lands: y > 0 the direct image (black),
y < 0 the ray crossed behind the hole and every dot is seen a second time, mirrored and squeezed (red), y = 0 the
Einstein ring, b < 3 sqrt 3 the shadow. Every line is a closed level line of one far function, a smooth hill standing
on each dot, carried to the sheet by the inverse map b(y). Nothing is clipped, masked, joined or ended."""
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.spatial import cKDTree
from lens import *
from field import *

D = 19.6                                  # hole -> screen, in M: the Einstein ring is twice the shadow
RING = 57.0                               # mm, Einstein ring on the sheet
HOLE = (180.0, 111.0)                     # mm from the top left: golden section of the drawing width
STEP, REACH, TILT = 0.24, 4.32, 34.0      # lattice step (in Einstein radii), radius of the cloth (in steps), axis (degrees)
SLIP = 0.09                               # the line of sight misses the centre of the dot behind the hole by this (in steps, x and y)
BIG, SMALL = 0.455, 0.205                 # dot radius in steps, at the middle of the cloth and at its rim
NEAR, CALM, OPEN, LAST = 0.46, 0.50, 1.15, 0.55    # mm: line gap by the ring, at the rim of the cloth; growth to the eye; thinnest loop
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


def even(p, step=0.1):
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]; t = np.linspace(0, d[-1], max(int(d[-1] / step), 40) + 1)
    return np.c_[np.interp(t, d, p[:, 0]), np.interp(t, d, p[:, 1])]


def thick(p):
    """thickness of a closed loop: exact for a thin ellipse"""
    q = np.diff(p, axis=0); return 4 * abs(np.sum(p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1])) / np.pi / np.hypot(*q.T).sum()


def gap(p, q): return cKDTree(p).query(q)[0].min()


def hill(line, near, sight):
    """Level lines of one dot. ``line(s)`` is the level at share s of the dot's radius. The levels are set so the tightest
    gap on the sheet is ``near`` at the edge and opens steadily to near * OPEN at the eye; the lens does the rest.
    ``sight`` is the level that passes through the line of sight (it would be the Einstein ring itself): larger levels are
    whole rings, smaller ones crescents, and a crescent level is kept clear of it so its two tips stay open."""
    room = min(gap(line(1.0), line(0.9)) / 0.1, gap(line(0.6), line(0.5)) / 0.1)
    n = max(int(2 * room / (near * (1 + OPEN)) - 0.55), 0); k = (OPEN - 1) / 2; out = [line(1.0)]
    for i in range(1, n + 1):
        t = i / (n + 0.75); s = 1 - (t + k * t * t) / (1 + k); q = line(min(s, 0.62 * sight) if s < sight < 1 else s)
        if thick(q) < LAST: break
        out.append(q)
    return out


def from_tip(p, odd):
    """start a closed loop at one of its two tips, so the pen comes down where the form is sharpest"""
    p = p[:-1]; i = int(np.argmax(np.hypot(*(p - p.mean(0)).T)))
    if odd: i = int(np.argmax(np.hypot(*(p - p[i]).T)))
    return np.vstack([p[i:], p[:i + 1]])


def piece():
    b = lens_map(); E = float(b(0.0)); mm = RING / E; at = np.array(HOLE)

    def seen(P, sign):                                  # far points (in M) -> sheet (mm): one formula for both images
        d = np.hypot(*P.T); return at + mm * (b(sign * d) * sign / d)[:, None] * P

    a = np.radians(45 - TILT); turn = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
    black, red, dots = [], [], 0
    for i in range(-6, 7):
        for j in range(-6, 7):
            far = np.hypot(i - 0.5, j - 0.5) / REACH    # 0 at the middle of the cloth, 1 at its rim
            if far > 1: continue
            c = (np.array([i - 1.0, j - 1.0]) - SLIP) @ turn * STEP * E
            r = (BIG - (BIG - SMALL) * far ** 1.8) * STEP * E; near = NEAR + (CALM - NEAR) * far ** 2; dots += 1
            for sign, pen, g in ((1, black, near), (-1, red, NEAR)):
                loops = hill(lambda s: even(seen(c + s * r * UNIT, sign)), g, np.hypot(*c) / r)
                pen += [from_tip(q, k % 2) for k, q in enumerate(loops)]
    disc = graded_disc(at, BC * mm, 0.48, 0.62, focus=0.12 * np.array([np.cos(np.radians(TILT)), np.sin(np.radians(TILT))]))
    disc = [np.vstack([q[k:-1], q[:k + 1]]) for q, k in zip(disc, (np.arange(len(disc)) * 275) % 720)]
    X = np.vstack(black); print(f"dots {dots} shadow {BC * mm:.1f} mm, black {len(black)} red {len(red)} disc {len(disc)}", X.min(0).round(1), X.max(0).round(1))
    print("thinnest red", round(min(thick(q) for q in red), 2), "inner edge of red", round(np.hypot(*(np.vstack(red) - at).T).min(), 1))
    up = lambda S: [q * (1, -1) for q in S]
    return {"layers": [("mirrored image", RED, up(red)), ("direct image and shadow", BLACK, up(disc + black))],
            "bounds": (15.0, -195.0, 282.0, -15.0)}
