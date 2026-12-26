"""ONE LAP, round 2. Circular orbits about a Schwarzschild hole, released together from one start line and stopped
when the innermost stable orbit (6M) has closed exactly one lap. Exact physics (M = 1, far-away time t):
    angle run        phi(r)  = T r^(-3/2),            T = 2 pi 6^(3/2)
    own clock / far  dtau/dt = sqrt(1 - 3/r)          (zero at the photon orbit r = 3)
Nothing is cropped: the field is the sail between the start line, the 6M and 24M orbits and the front phi(r)."""
from lens import *
from forms import *

INK, TEAL, RUST = "#1c1c1c", "#2f7480", "#b8552f"
X0, X1, Y0 = -16.4, 24.6, -9.65                        # hole at 0.40 of the width, 0.35 of the height
Y1 = Y0 + (X1 - X0) * 180 / 267
MM = (X1 - X0) / 267                                   # one millimetre in M
T = 2 * np.pi * 6 ** 1.5
TIMED = [6 * 2 ** (2 * k / 3) for k in range(4)]       # periods x1, x2, x4, x8 -> 1, 1/2, 1/4, 1/8 lap
TRACKS = 24                                            # tracks per doubling of the period
RUNG = 0.58                                            # mm between the rungs that fill the horn of lost time
DOT, HALO, BAR = 0.66, 0.86, 0.52
GAP = 0.47 * MM                                        # rungs stop this far inside the drawn outline: no stacked ink

phi = lambda r: T * r ** -1.5
own = lambda r: np.sqrt(1 - 3 / r)
P = lambda r, a: np.column_stack([r * np.cos(a), r * np.sin(a)])
ends = [(r * np.cos(phi(r)), r * np.sin(phi(r))) for r in TIMED]
GHOST = (-TIMED[2], 0.0)                               # where the 15.1M body stands one lap later


def arc(r, a, b, c=(0, 0)):
    return np.array(c) + P(r, np.linspace(a, b, max(int(abs(b - a) * r / 0.004), 3)))


def clear(q, halo=HALO):
    """Lines stop at the clear ring that belongs to each body."""
    k = np.ones(len(q), bool)
    for c in ends + [GHOST]:
        k &= np.hypot(*(q - c).T) > halo
    return [s for s in split(q, k) if length([s]) > 1.2 * MM]


def disc(c, R, pitch):
    return [arc(q, 0, 2 * np.pi, c) for q in np.arange(R, 0.2 * MM, -pitch * MM)]


def pie(c, R, share, pitch=0.62):
    """A body as its own lap counter: rim, and a solid sector as large as the share of the lap it has run."""
    if share == 1:
        return disc(c, R, pitch)
    a = 2 * np.pi * share
    wedge = np.vstack([[c], arc(R - 1e-9, 0, a, c), [c]])
    out = [arc(R, a, 2 * np.pi, c), wedge]
    return out + [arc(q, 0, a, c)[8:-8] for q in np.arange(R - pitch * MM, 0.9 * MM, -pitch * MM)]


GLYPH = {"O": [[(0, 0), (0, 1), (.7, 1), (.7, 0), (0, 0)]], "N": [[(0, 0), (0, 1), (.7, 0), (.7, 1)]],
         "E": [[(.62, 0), (0, 0), (0, 1), (.62, 1)], [(0, .52), (.5, .52)]], "L": [[(0, 1), (0, 0), (.62, 0)]],
         "A": [[(0, 0), (.38, 1), (.76, 0)], [(.13, .34), (.63, .34)]],
         "P": [[(0, 0), (0, 1), (.65, 1), (.65, .45), (0, .45)]]}


def title(s, x, y, h, step):
    return [np.array(g) * h + [x + i * step, y] for i, c in enumerate(s) if c != " " for g in GLYPH[c]]


def rungs():
    """Strokes square to the front phi(r), each running across to the lived curve or to the 6M orbit."""
    rr = np.linspace(6, 24, 40000); f = P(rr, phi(rr))
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(f, axis=0).T))]; out = []
    tan = np.gradient(f, s, axis=0); t = np.arange(0, 2.2, 0.002)
    bend = np.abs(np.gradient(np.unwrap(np.arctan2(tan[:, 1], tan[:, 0])), s)); u = RUNG * MM
    while u < s[-1]:                               # the pitch is RUNG at the middle of each rung
        i = min(np.searchsorted(s, u), len(rr) - 1)
        n = np.array([-tan[i, 1], tan[i, 0]])
        n = n if n @ f[i] < 0 else -n                  # toward the hole
        q = f[i] + t[:, None] * n; r = np.hypot(*q.T)
        th = phi(rr[i]) + np.angle(np.exp(1j * (np.arctan2(q[:, 1], q[:, 0]) - phi(rr[i]))))
        ok = (r >= 6) & (r <= 24) & (th >= phi(r) * own(r))
        stop = np.argmin(ok[1:]) + 1 if not ok[1:].all() else len(ok)
        u += RUNG * MM / (1 - bend[i] * t[stop - 1] / 2)
        q = q[(t > GAP) & (t < t[stop - 1] - GAP)]
        if len(q) and length([q]) > 1.0 * MM:
            out.append(q)
    return [q[::-1] if k % 2 else q for k, q in enumerate(out)]


def box(a, b, y0, y1):
    return np.array([[a, y0], [b, y0], [b, y1], [a, y1], [a, y0]], float)


def piece():
    teal, rust, ink = [], [], []
    d = 0.52 * MM
    # --- time lived: the same number of tracks in every doubling of the period, so the tone opens outward in steps
    for a, b in zip(TIMED[:3], TIMED[1:]):
        for r in np.linspace(a + d, b - (d if b < 24 else 2 * d), TRACKS)[1:-1]:
            teal += clear(arc(r, 0, phi(r) * own(r)))
    # --- time lost: the horn between what each clock lived and where each body is, filled with rungs like the key
    rr = np.linspace(6, 24, 14000)
    for f in (lambda r: phi(r) * own(r), phi):
        rust += [q for q in clear(P(rr, f(rr))) if length([q]) > 1]
    rust += [q for s in rungs() for q in clear(s, HALO + GAP)]
    for c in ends[1:]:                                 # the horn closes on the clear ring of each body
        q = arc(HALO, 0, 4 * np.pi, c); r = np.hypot(*q.T); th = np.mod(np.arctan2(q[:, 1], q[:, 0]), 2 * np.pi)
        runs_ = split(q, (r <= 24) & (th <= phi(r)) & (th >= phi(r) * own(r)))
        whole = [s for s in runs_ if np.hypot(*(s[0] - q[0])) > 1e-3 and np.hypot(*(s[-1] - q[0])) > 1e-3]
        seen = []
        for s in whole:
            if length([s]) > 1 and not any(np.hypot(*(s[0] - z)) < 0.02 for z in seen):
                seen.append(s[0]); rust.append(s)
    # --- the four timed tracks: triple while lived, single through the time lost
    for r, off in zip(TIMED, ((0, 1), (-1, 0, 1), (-1, 0, 1), (-2, -1, 0))):
        for o in off:
            q = r + o * d
            ink += clear(arc(q, 0, phi(q) * (1 if o == 0 else own(q))))
    # --- still to run: the second lap of the clock closes the 9.5M orbit and brings the 15.1M body to half a lap
    ink += clear(arc(TIMED[1], np.pi, 2 * np.pi - BAR / TIMED[1]))
    ink += clear(arc(TIMED[2], np.pi / 2, np.pi))
    ink += [arc(DOT, 0, 2 * np.pi, GHOST)]
    # --- light at 3M: 2.83 laps, no time of its own
    laps = phi(3.0) / (2 * np.pi); light = P(3.0, phi(3.0))[0]
    for i, o in enumerate((-1, 0, 1)):
        q = arc(3.0 + o * 1.1 * MM, 0, 2 * np.pi * min(1, laps - i))
        rust += split(q, np.hypot(*(q - light).T) > 0.46)
    rust += disc(light, 0.32, 0.52)
    # --- hole and bodies
    ink += disc((0, 0), 2.0, 0.49)
    for k, c in enumerate(ends):
        ink += pie(c, DOT, 0.5 ** k)
    # --- eighths of a lap on the empty ring
    for k in range(1, 8):
        ink.append(P(np.array([5.1 if k % 2 == 0 else 5.55, 6.0]), 2 * np.pi * k / 8))
    # --- start line and scale, blocks 2M long, 6M to 24M
    ink += [np.array([[2.0, 0], [6 - HALO, 0]]), np.array([[6 + HALO, 0], [24, 0], [24, -BAR], [6 + HALO, -BAR]])]
    for x in range(8, 24, 4):
        ink += [np.array([[x, y], [x + 2, y]]) for y in -BAR * np.arange(1, 6) / 6]
        ink += [np.array([[e, -BAR], [e, 0]]) for e in (x, x + 2)]
    # --- the same far time straightened: four equal lengths, lived | lost, inner body on top
    a, b, h, step = 16.0, 24.0, 0.62, 1.0
    for k, r in enumerate(TIMED):
        top = -3.95 - k * step; m = a + (b - a) * own(r)
        teal += [np.array([[a, y], [m, y]]) for y in np.linspace(top - h, top, 5)]
        teal.append(np.array([[a, top - h], [a, top]]))
        rust.append(box(m, b, top - h, top))
        n = int(round((b - m) / (0.66 * MM)))
        rust += [np.array([[x, top - h + GAP], [x, top - GAP]]) for x in np.linspace(m, b, n + 1)[1:-1]]
        ink += pie((a - 0.95, top - h / 2), 0.36, 0.5 ** k, 0.56)
    ink += title("ONE LAP", a, -9.52, 3.6 * MM, (b - a - .65 * 3.6 * MM) / 6)
    return {"layers": [("time lived", TEAL, teal), ("time lost", RUST, rust), ("hole, bodies, scale", INK, ink)],
            "bounds": (X0, Y0, X1, Y1)}
