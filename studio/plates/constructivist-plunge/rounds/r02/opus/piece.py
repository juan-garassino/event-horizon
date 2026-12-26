"""BEAT THE LAST ORBIT, round 2. World units are millimetres on the sheet; lengths in M are multiplied by S.

black disc   the horizon, r = 2M: the densest black on the sheet.
black bar    the last stable orbit, r = 6M: a heavy arc, broken where the wedge drives through it.
black arm    gas leaving that orbit. Every line is the same exact Schwarzschild geodesic, L = 2 sqrt(3) M (the last
             orbit's own angular momentum), let go with a small inward push from evenly spaced points of the arc. Each
             starts on r = 6M and ends on r = 2M. The photon sphere, r = 3M,
             is the bar across the arm; inside it the lines double.
red wedge    free fall straight at the hole along its axis (E = 1, L = 0). The white cuts are equal ticks of the faller's
             own clock, r = 6 (n/4)^(2/3) M; tick 4 is the last orbit.
"""
from lens import *
from forms import *
from scipy.integrate import solve_ivp

S = 16.0
C = np.array([191.0, 77.0])
P0 = 0.46                                # tightest line pitch the paper takes, mm
AXIS, HALF, APEX = np.radians(156.0), np.radians(9.0), 1.0      # the point stops at r = 1M, inside the disc
DISC = 0.487                             # pitch of the hole: the blackest the hotspot limit allows
NTICK = 9
INNER = 0.56                             # arc pitch in the point, where the two flanks already bring most of the ink
PUSH = 0.10                              # inward dr/dtau at r = 6M, units of c
REL = np.radians([52.0, 171.0])          # first and last release points on r = 6M
NARM = 26
ARC = np.radians([41.0, 203.0])          # the heavy arc
NARC = 8
TAPER = np.radians(24.0)
E, N_ = np.array([np.cos(AXIS), np.sin(AXIS)]), np.array([-np.sin(AXIS), np.cos(AXIS)])


def polar(r, th):
    return C + S * np.column_stack([r * np.cos(th), r * np.sin(th)])


def clear_of_wedge(p, gap=0.46):
    """True outside the wedge; `gap` is one line pitch, so black closes right onto the red flank."""
    d = p - C - APEX * S * E; x, y = d @ E, np.abs(d @ N_)
    base = np.hypot(*(p - C).T) > S * 6 * (NTICK / 4)**(2 / 3) + gap
    return base | (x < -0.3) | (y * np.cos(HALF) - x * np.sin(HALF) > gap)


def cut(p, keep):
    """split() with the ends placed on the edge to 0.02 mm."""
    q = densify(p, 0.02)
    return [np.vstack([s[:-1:10], s[-1:]]) for s in split(q, keep(q)) if len(s) > 60]


def half_open(r):
    """Half angle of the wedge at radius r (in M), seen from the hole's centre."""
    r = np.asarray(r, float)
    return HALF - np.arcsin(np.clip(APEX / r * np.sin(HALF), -1, 1))


def wedge():
    out, tick = [], 6 * (np.arange(NTICK + 1) / 4)**(2 / 3)
    for n in range(NTICK):
        gap = (NARC * P0 + 0.5) if n == 4 else 0.9       # the last orbit's own width is left open at tick 4
        a, b = max(tick[n] + gap / S, APEX), tick[n + 1]
        m = int(round((b - a) * S / (INNER if n == 0 else np.interp((a + b) / 2, [2, 10], [P0, 0.54]))))
        for k, r in enumerate(np.linspace(b, a, m + 1)):
            h = half_open(r)
            if 2 * h * r * S < 1.15: continue
            t = np.linspace(AXIS - h, AXIS + h, 60); out.append(polar(r, t if k % 2 else t[::-1]))
        for sgn in (-1, 1):
            r = np.linspace(a, b, 60); out.append(polar(r, AXIS + sgn * half_open(r)))
    return out + [C + S * E * np.array([[APEX + 0.03], [APEX + 0.2]])]      # the point itself, too narrow for arcs


def disc():
    out = []
    for r in np.arange(2 * S, 0.25, -DISC):
        t = np.linspace(AXIS, AXIS + 2 * np.pi, max(int(r * 40), 60))
        out += cut(C + r * np.column_stack([np.cos(t), np.sin(t)]), clear_of_wedge)
    return out


def plunge():
    """r(phi) from 6M to 2M for L^2 = 12: with w = 1/r - 1/6 the orbit equation is w'^2 = 2 w^3 + PUSH^2 / L^2."""
    end = lambda p, w: w[0] - 1 / 3
    end.terminal = True
    s = solve_ivp(lambda p, w: [np.sqrt(2 * max(w[0], 0)**3 + PUSH**2 / 12)], [0, 40], [0], events=[end],
                  rtol=1e-10, atol=1e-13, dense_output=True)
    ph = np.linspace(0, s.t[-1], 2400)
    return ph, 1 / (1 / 6 + s.sol(ph)[0])


def arm():
    ph, r = plunge(); out = []
    for k in range(2 * NARM + 1):
        c = polar(r, REL[0] + (REL[1] - REL[0]) * k / (2 * NARM) + ph)
        if k % 2: c = c[r <= 3]                          # the doubling lines start on the photon sphere
        c = c[np.hypot(*(c - C).T) > 2 * S + 0.3]
        out += cut(c, clear_of_wedge)
    p3 = np.interp(3, r[::-1], ph[::-1])                 # the photon sphere, only as wide as the stream crossing it
    t = np.linspace(REL[0] + p3, REL[1] + p3, 500)
    return out + [polar(3 + 0.0 * t, t)]


def last_orbit():
    """A bar that swells from a point to NARC passes and closes to a point again; its inner edge is r = 6M exactly."""
    t = np.linspace(*ARC, 1600); x = np.clip(np.minimum(t - ARC[0], ARC[1] - t) / TAPER, 0, 1)
    outer = 6 + ((NARC - 1) * P0 - 0.01) / S * np.sin(np.pi / 2 * x)
    return [q for c in flow_fill(polar(6.0, t), polar(outer, t), P0, n=1600) for q in cut(c, clear_of_wedge)]


# --- one word, set parallel to the wedge's lower side: solid strokes, each a straight bar ---
CAP, WID, STEM = 13.8, 9.8, 7 * P0


def rect(x0, y0, x1, y1, caps=(1, 1)):
    """A solid bar: lines along its length at the tightest pitch, both ends closed."""
    long_x = x1 - x0 > y1 - y0; w = (y1 - y0) if long_x else (x1 - x0); out = []
    for i, o in enumerate(np.linspace(0, w, int(round(w / P0)) + 1)):
        q = np.array([(x0, y0 + o), (x1, y0 + o)] if long_x else [(x0 + o, y0), (x0 + o, y1)])
        out.append(q if i % 2 else q[::-1])
    ends = [[(x, y0), (x, y1)] for x in (x0, x1)] if long_x else [[(x0, y), (x1, y)] for y in (y0, y1)]
    return out + [np.array(e) for e, c in zip(ends, caps) if c]


def word():
    h, w, s, nw = CAP, WID, STEM, WID + 2.6
    L, R, m = s, w - s, h / 2 - s / 2            # bars butt one line pitch from the stems
    stem = (0, 0, s, h)
    glyph = {
        "P": [stem, (w - s, m - 0.8, w, h), (L, h - s, R, h, (0, 0)), (L, m - 0.8, R, m + s - 0.8, (0, 0))],
        "L": [stem, (L, 0, w - 0.6, s, (0, 1))],
        "U": [stem, (w - s, 0, w, h), (L, 0, R, s, (0, 0))],
        "N": [stem, (nw - s, 0, nw, h)],
        "G": [stem, (L, h - s, w, h, (0, 1)), (L, 0, R, s, (0, 0)), (w - s, 0, w, m + s), (w - s - 1.7, m, R, m + s)],
        "E": [stem, (L, h - s, w - 0.6, h, (0, 1)), (L, 0, w - 0.6, s, (0, 1)), (L, m, w - 1.8, m + s, (0, 1))],
    }
    out, x = [], 0.0
    for ch in "PLUNGE":
        q = [l for b in glyph[ch] for l in rect(*b)]; adv = {"N": nw, "L": w - 0.6}.get(ch, w)
        if ch == "N":                                    # the diagonal runs from stem to stem, corner to corner
            x0, x1 = L, nw - s; dh = 6.6; run = x1 - x0
            m_ = int(dh * run / np.hypot(run, h - dh) / P0)
            q += [np.array([(x0, h - o), (x1, dh - o)][:: 1 if i % 2 else -1]) for i, o in enumerate(np.linspace(0, dh, m_ + 1))]
        out += [l + [x, 0] for l in q]; x += adv + 3.0
    a = AXIS + HALF - np.pi
    R_ = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
    return [l @ R_ + WORD_AT for l in out]


WORD_AT = np.array([4.0, 58.0])


def piece():
    return {"layers": [("horizon", BLACK, disc()), ("last orbit", BLACK, last_orbit()), ("plunging gas", BLACK, arm()),
                       ("word", BLACK, word()), ("straight fall", RED, wedge())], "bounds": (0, 0, 267, 180)}
