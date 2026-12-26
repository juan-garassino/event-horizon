"""ONE LAP, round 11: four ropes. Bodies are released together from one line at 6M, 6M x 2^(2/3), 6M x 4^(2/3) and 24M
(circular Schwarzschild orbits, M = 1, far-away time t). When the innermost has closed one lap the others have done
exactly 1/2, 1/4 and 1/8:
    angle run        phi(r)  = T r^(-3/2),   T = 2 pi 6^(3/2)
    own clock / far  dtau/dt = sqrt(1 - 3/r)
The inner edge of each rope IS the orbit: a true circle about the hole, ending exactly at phi(r). Each rope has the same
22 strands; 6, 4, 2, 1 of them are rust, the lost share 1 - sqrt(1 - 3/r) of 22 to the nearest strand. The last teal
strand ends at phi(r) sqrt(1 - 3/r), where the body's own clock would put it; only the lost time runs on to the tip."""
from lens import *
from field import *

INK, TEAL, RUST = "#1c1c1c", "#2f7480", "#b8552f"
SC = 6.15                                              # millimetres per M
X0, Y0 = -13.2, -11.35
BOUNDS = (X0, Y0, X0 + 267 / SC, Y0 + 180 / SC)
T = 2 * np.pi * 6 ** 1.5
R = [6 * 2 ** (2 * k / 3) for k in range(4)]
N = 22
OPEN = (0.60, 0.72, 0.86, 0.98)                        # strand pitch at the start line, mm
SWELL = (0.80, 1.05, 1.26, 1.28)                       # and at the widest place
TIP = (0.66, 0.68, 0.70, 0.72)                         # and at the tip
BELLY = (0.34, 0.34, 0.34, 0.34)                       # share of the run where the rope is widest
FIRST = (0.40, 0.30, 0.22, 0.17)                       # share at which the outermost strand ends
TUCK, CLOSE = 0.16, 0.50                               # over this share of the run a strand's end closes up to its neighbour, mm
ROOT, PITCH = (21.9, -13.2), 0.70                      # the sheaf below the start line, drawn by hand: its middle, its pitch
HEAD = (134, 100)                                      # and its heading, degrees, from the innermost strand to the outermost

phi = lambda r: T * r ** -1.5
own = lambda r: np.sqrt(1 - 3 / r)
lost = lambda r: int(round(N * (1 - own(r))))


def pitch(j, s):
    """Strand pitch (mm) along rope j; s = share of the run. One smooth hump, already opening at the start line."""
    b = BELLY[j]
    up = SWELL[j] - (SWELL[j] - OPEN[j]) * (1 - np.clip(s / b, 0, 1)) ** 2
    down = TIP[j] + (SWELL[j] - TIP[j]) * np.cos(np.pi / 2 * np.clip((s - b) / (1 - b), 0, 1)) ** 2
    return np.where(s < b, up, down)


def offset(k):
    """Strand k's place in the rope, in pitches: gaps open steadily from the orbit outwards."""
    return k * (0.88 + 0.0115 * k)


def ends(j):
    """Share of the run at which each strand ends, from the orbit outwards."""
    r, m = R[j], lost(R[j])
    a = own(r)
    red = 1 - (1 - a) * (np.arange(m) / m) ** 0.75
    teal = a - (a - FIRST[j]) * (np.arange(N - m) / (N - m - 1)) ** 1.1
    return np.r_[red, teal]


def quintic(p0, v0, p1, v1, a1, n=260):
    t = np.linspace(0, 1, n)[:, None]
    h = lambda *c: sum(q * t ** i for i, q in enumerate(c))
    return (h(1, 0, 0, -10, 15, -6) * p0 + h(0, 1, 0, -6, 8, -3) * v0 + h(0, 0, 0, 10, -15, 6) * p1
            + h(0, 0, 0, -4, 7, -3) * v1 + h(0, 0, 0, .5, -1, .5) * a1)


def rope(j):
    """The 22 strands of rope j. Radius of strand k = radius of strand k-1 + one gap; the gap swells with the rope
    and closes to CLOSE where strand k ends, so the outline tapers without steps."""
    r, end = R[j], ends(j)
    f = phi(r)
    s = np.linspace(0, 1, int(f * r / 0.02))
    q, out = np.full(len(s), r), []
    for k, e in enumerate(end):
        if k:
            gap = pitch(j, s) * (offset(k) - offset(k - 1))
            t = np.clip((s - e + TUCK) / TUCK, 0, 1); t = t * t * (3 - 2 * t)
            q = q + (gap + (CLOSE - gap) * t) / SC
        m = s <= e + 1e-12
        arc = q[m, None] * np.column_stack([np.cos(f * s[m]), np.sin(f * s[m])])
        if j == 0 and k == 0:                              # one lap: the innermost orbit simply closes
            out.append(arc)
            continue
        out.append(np.vstack([root(arc, j * N + k, (0.35, 0.8, 0.65, 0.45)[j])[:-1], arc]))
    return out


def root(arc, slot, bend):
    """From the common sheaf to the start line, crossed along the orbit; bend = share of the orbit's curvature there."""
    w = slot / (4 * N - 1)
    h = np.radians(HEAD[0] + (HEAD[1] - HEAD[0]) * w)
    p0 = np.array(ROOT) + [(slot - (4 * N - 1) / 2) * PITCH / SC / np.sin(h), 0]
    L = np.hypot(*(arc[0] - p0)) * 1.05
    go = arc[1] - arc[0]; go /= np.hypot(*go)
    return quintic(p0, np.array([np.cos(h), np.sin(h)]) * L, arc[0], go * L, np.array([-bend * L ** 2 / arc[0, 0], 0]))


GLYPH = {"O": [[(.4 + .4 * np.sin(a), .5 + .5 * np.cos(a)) for a in np.linspace(0, 2 * np.pi, 61)]], "N": [[(0, 0), (0, 1), (.7, 0), (.7, 1)]],
         "E": [[(.62, 0), (0, 0), (0, 1), (.62, 1)], [(0, .52), (.5, .52)]], "L": [[(0, 1), (0, 0), (.62, 0)]],
         "A": [[(0, 0), (.38, 1), (.76, 0)], [(.13, .34), (.63, .34)]],
         "P": [[(0, 0), (0, 1), (.65, 1), (.65, .45), (0, .45)]]}


def title(s, x, y, h, step):
    return [np.array(g) * h + [x + i * step, y] for i, c in enumerate(s) if c != " " for g in GLYPH[c]]


def piece():
    teal, rust = [], []
    for j, r in enumerate(R):
        m, q = lost(r), rope(j)
        rust += q[:m]; teal += q[m:]
    ink = graded_disc((0, 0), 2.0, 0.5 / SC, 0.8 / SC, focus=(-0.22, 0.16))
    ink += title("ONE LAP", X0 + 0.02, Y0 + 0.02, 3.4 / SC, 6.0 / SC)
    return {"layers": [("time lived", TEAL, teal), ("time lost", RUST, rust), ("hole, title", INK, ink)], "bounds": BOUNDS}
