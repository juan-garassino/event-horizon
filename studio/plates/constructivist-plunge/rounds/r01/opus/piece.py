"""BEAT THE LAST ORBIT. World units are millimetres on the sheet; lengths in M are multiplied by S.

red wedge    free fall straight at the hole (E = 1, L = 0). Its two sides are radial geodesics, its bars are equal
             ticks of the faller's own clock, r_n = 2 n^(2/3) M, so the bars grow as the fall speeds up.
black stream gas let go from the last orbit (r = 6M) with 85 % of the angular momentum that orbit needs. Both edges
             and every line past the wedge are the same exact geodesic, released from different points of the 6M
             circle. Before the wedge the inner lines are shading: they run alongside the leading geodesic.
black disc   the horizon, r = 2M.
"""
from lens import *
from forms import *
from scipy.integrate import solve_ivp

S = 15.5
C = np.array([197.0, 62.0])
AXIS, HALF = np.radians(150.5), np.radians(8.5)
NBARS = 15
F_L = 0.85
REL = (52.0, 128.0)                      # release points on the 6M circle, degrees
BAR_GAP, MOAT = 1.7, 1.3                 # mm of bare paper


def polar(r, th):
    return C + S * np.column_stack([r * np.cos(th), r * np.sin(th)])


def plunge(f):
    """Exact timelike geodesic leaving r = 6M tangentially with L = f * 2 sqrt(3): r(phi) down to 2M."""
    L = f * 2 * np.sqrt(3)
    hit = lambda p, y: y[0] - 0.5
    hit.terminal = True
    s = solve_ivp(lambda p, y: [y[1], 1 / L**2 - y[0] + 3 * y[0]**2], [0, 60], [1 / 6, 0], events=[hit],
                  rtol=1e-10, atol=1e-12, dense_output=True)
    ph = np.linspace(0, s.t[-1], 1400)
    return ph, 1 / s.sol(ph)[0]


def in_wedge(p, moat):
    """Inside the wedge widened by `moat` mm on each side."""
    d = p - C
    x = d @ [np.cos(AXIS), np.sin(AXIS)]; y = np.abs(d @ [-np.sin(AXIS), np.cos(AXIS)])
    return (x > -moat) & (x < (2 * NBARS**(2 / 3)) * S + moat) & (y * np.cos(HALF) - x * np.sin(HALF) < moat)


def wedge():
    out = []
    rn = 2 * np.arange(0, NBARS + 1) ** (2 / 3)
    for n in range(NBARS):
        a, b = rn[n], rn[n + 1] - BAR_GAP / S
        # pitch closes from 0.74 mm at the far end to 0.54 mm at the horizon
        r = b; radii = [b]
        while True:
            r -= np.interp(r, [2, 12], [0.54, 0.74]) / S
            if r < a + 0.25 / S: break
            radii.append(r)
        if n: radii = list(np.linspace(b, a, len(radii)))
        for k, r in enumerate(radii):
            if r * S * 2 * HALF < 0.9: continue
            t = np.linspace(AXIS - HALF, AXIS + HALF, 60)
            out.append(polar(r, t if k % 2 else t[::-1]))
        for sgn in (-1, 1):
            out.append(polar(np.linspace(a, b, 40), np.full(40, AXIS + sgn * HALF)))
    return out


def disc():
    out = []
    for r in np.arange(2 * S, 1.7, -0.52):
        t = np.linspace(AXIS, AXIS + 2 * np.pi, max(int(r * 40), 200))
        p = C + r * np.column_stack([np.cos(t), np.sin(t)])
        out += split(p, ~in_wedge(p, MOAT))
    for sgn in (-1, 1):                  # the two lips of the notch the wedge has cut: closed, not left ragged
        x = np.linspace(0, 2 * S, 200); y = sgn * (np.tan(HALF) * x + MOAT / np.cos(HALF))
        q = C + x[:, None] * [np.cos(AXIS), np.sin(AXIS)] + y[:, None] * [-np.sin(AXIS), np.cos(AXIS)]
        out += split(q, (np.hypot(x, y) <= 2 * S) & (x > 1.6))
    return out


def stream():
    ph, r = plunge(F_L)
    a, b = np.radians(REL)
    slope = np.abs(np.gradient(r, ph))
    g = S * slope * r / np.hypot(r, slope)           # mm between neighbours per radian of release angle
    out = []

    def add(c, keep=None):
        ok = ~in_wedge(c, MOAT) & (np.hypot(*(c - C).T) > 2 * S + 0.7)
        out.extend(split(c, ok if keep is None else ok & keep))

    # the last orbit itself: a band on r = 6M that swells from a point and thins again while it feeds the stream
    smooth = lambda x: np.clip(x, 0, 1)**2 * (3 - 2 * np.clip(x, 0, 1))
    A, B = REL[0] - 5, REL[1]
    for k in range(4):                               # pass k leaves pass k - 1 tangentially and rejoins it tangentially
        t0, t1 = A + 9 * max(k - 1, 0), B - 7 * max(k - 1, 0)
        d = np.linspace(t0, t1, 900)
        off = 0.52 * (max(k - 1, 0) + (smooth((d - t0) / 14) * smooth((t1 - d) / 14) if k else 0))
        t = np.radians(d)
        add(C + np.asarray(6 * S + off * np.ones(900))[:, None] * np.column_stack([np.cos(t), np.sin(t)]))
    # before the wedge: the leading geodesic and lines running alongside it, each one landing on the 6M circle
    # (or, past the last release point, on the trailing geodesic)
    lead = polar(r, a + ph); trail_r = lambda th: np.where(th < b, 6.0, np.interp(th - b, ph, r))
    tan = np.gradient(lead, axis=0); tan /= np.hypot(*tan.T)[:, None]
    out_n = np.column_stack([tan[:, 1], -tan[:, 0]])
    for k in range(40):
        c = lead + out_n * k * 0.56
        rad, th = np.hypot(*(c - C).T) / S, np.unwrap(np.arctan2(*(c - C).T[::-1]))
        add(c, (th < AXIS) & (rad < trail_r(th) - (0.48 if k == 0 else 0.24) / S))
    add(polar(r, b + ph), b + ph < AXIS)
    # past the wedge: the same geodesic from evenly spaced release points; a line of level `lev` halves a gap of
    # 2 lev and starts where there is room for it
    n = NLINES
    for k in range(n + 1):
        lev = n if k in (0, n) else k & -k
        rel = a + (b - a) * k / n
        start = 0 if k in (0, n) else int(np.argmax(lev * (b - a) / n * g > 0.52))
        add(polar(r, rel + ph), (np.arange(len(ph)) >= start) & (rel + ph > AXIS))
    return out


# --- one word, cut from bars, set parallel to the wedge ---
CAP, WID, STEM, PITCH = 15.0, 9.4, 4.2, 0.525


def bar(path):
    """A heavy stroke: lines running along a centre path with mitred corners, ends closed square."""
    p = np.asarray(path, float); d = np.diff(p, axis=0); d /= np.hypot(*d.T)[:, None]
    nrm = np.column_stack([-d[:, 1], d[:, 0]]); m = [nrm[0]]
    for i in range(1, len(nrm)):
        v = nrm[i - 1] + nrm[i]; m.append(v * 2 / (v @ v))
    m = np.array(m + [nrm[-1]]); k = int(round(STEM / PITCH))
    lines = [p + m * o for o in np.linspace(-STEM / 2, STEM / 2, k + 1)]
    lines = [q if i % 2 else q[::-1] for i, q in enumerate(lines)]
    return lines + [np.array([p[j] - m[j] * STEM / 2, p[j] + m[j] * STEM / 2]) for j in (0, -1)]


def word():
    h, w, s = CAP, WID, STEM; lo, hi, l, r_ = s / 2, h - s / 2, s / 2, w + s / 2
    cut = s + 0.9                                    # stencil gap
    mid = h / 2
    glyph = {
        "P": [[(l, 0), (l, hi), (r_, hi), (r_, mid - 1.0), (cut, mid - 1.0)]],
        "L": [[(l, h), (l, lo), (w + s, lo)]],
        "U": [[(l, h), (l, lo), (r_, lo), (r_, h)]],
        "N": [[(l, 0), (l, h)], [(r_ + 5.0, 0), (r_ + 5.0, h)]],
        "G": [[(w + s, hi), (l, hi), (l, lo), (r_, lo), (r_, mid - 0.1), (cut + 2.0, mid - 0.1)]],
        "E": [[(w + s, hi), (l, hi), (l, lo), (w + s, lo)], [(cut, mid), (w + s - 1.5, mid)]],
    }
    out, x = [], 0.0
    for ch in "PLUNGE":
        g = [q for path in glyph[ch] for q in bar(path)]
        adv = w + s + (5.0 if ch == "N" else 0)
        if ch == "N":                                # diagonal: a parallelogram from post to post
            x0, x1 = s + 0.9, w + 5.0 - 0.9; dh = 6.0
            for i, o in enumerate(np.linspace(0, dh, 9)):
                q = np.array([(x0, h - o), (x1, dh - o)]); g.append(q if i % 2 else q[::-1])
            g += [np.array([(x0, h), (x0, h - dh)]), np.array([(x1, dh), (x1, 0)])]
        out += [q + [x, 0] for q in g]; x += adv + 3.2
    a = AXIS + HALF - np.pi;           # same slope as the wedge's lower side
    R = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
    return [q @ R + WORD_AT for q in out]


NLINES = 38
WORD_AT = np.array([0.3, 67.0])


def piece():
    return {"layers": [("horizon", BLACK, disc()), ("last orbit letting go", BLACK, stream()), ("word", BLACK, word()),
                       ("plunge", RED, wedge())], "bounds": (0, 0, 267, 180)}
