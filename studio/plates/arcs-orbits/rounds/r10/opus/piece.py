"""ONE LAP, round 10: THE WINDING. Matter lies in straight spokes about a Schwarzschild hole (M = 1) and is let go on
circular orbits. When the innermost stable orbit (6M) has closed one lap, far-away time T = 2 pi 6^(3/2), every spoke
has been wound into the same curve, turned by its own starting angle. Exact:
    angle run        phi(r)  = T r^(-3/2)
    own clock / far  dtau/dt = sqrt(1 - 3/r)            (stands still at r = 3)
    time lost        lag(r)  = phi (1 - dtau/dt)        (as an angle; exactly one whole lap at r = 3.9)
The field is S(r, theta) = (phi(r) - lag(r) - theta) / (2 pi - lag(r)): the share of the way round, from the start line
as its own clocks tell it to the next coil of the start line itself. Teal strands are its level lines. The band S leaves
free, between the two readings of the one start line, is the time lost: rust, level lines of (phi - theta) / lag.
Ink: the start line, and on it the four bodies released at 6M, 9.5M, 15M and 24M, now at 1, 1/2, 1/4 and 1/8 of a lap.
By hand: the weight of the start line, the parting round the bodies, which strands join and how the rest re-space."""
from lens import *
from field import *
from scipy.ndimage import gaussian_filter1d

INK, TEAL, RUST = "#1c1c1c", "#2f7480", "#b8552f"
S = 5.0                                                  # mm per M
CX, CY = 103.0, 98.0                                     # the hole on the 267 x 180 field, mm from its top left
T = 2 * np.pi * 6 ** 1.5
BODIES = [6 * 2 ** (2 * k / 3) for k in range(4)]        # 1, 1/2, 1/4 and 1/8 of a lap
R_BODY = (1.5, 1.9, 2.4, 3.0)                            # mm, by hand: they grow with the swing of the line
SLIDE = 7.4                                              # a strand lands SLIDE times its last distance further on
GAP, JOIN, SOFT, TOUCH = 0.86, 17.0, 3.0, 0.44           # mm: closest strands, length of a join, its rounding, and where the
                                                         # pen lifts to land
FINE = 0.55                                              # mm, pitch of the strands inside the start line
phi = lambda r: T * r ** -1.5
own = lambda r: np.sqrt(np.clip(1 - 3 / r, 0, 1))
lag = lambda r: phi(r) * (1 - own(r))

R = 3 + np.geomspace(1e-4, 62, 24000)[::-1]              # every strand is an angle at these radii, from far away inward
PHI, TURN = phi(R), 2 * np.pi
# The time lost reaches a whole lap at 3.9M, where the band of lost time meets the next coil of the start line. From
# there on it can only fill the coil: a smooth minimum of lag and one turn, so its strands arrive tangentially.
LAG = -0.90 * np.logaddexp(-lag(R) / 0.90, -(TURN - 0.02) / 0.90)
COS = 1 / np.hypot(1, 1.5 * PHI); SIN = 1.5 * PHI * COS  # slope of the winding: tan = r dphi/dr
ARC = np.r_[0, np.cumsum(-np.diff(R) / ((COS[1:] + COS[:-1]) / 2))] * S      # mm along a strand
WIDE = R * COS * S                                       # mm across the strands per radian
WAY = np.r_[0, np.cumsum(np.diff(ARC) * np.minimum(1, COS[1:] / 0.20))]      # the same, slower where the winding runs flat,
                                                         # so a join near the hole takes more of a turn and stays a glide
at = lambda r: float(np.interp(-r, -R, ARC))


def xy(behind, edge, k=slice(None)):
    """Page mm (hole at the origin) of the strand that lies ``behind`` radians behind the start line. Round each body
    the strands part and close again: a push across the start line, fading with the distance from it. The start line's own strands (up to ``edge``) move as one."""
    a = PHI - behind; r = R; p = np.column_stack([r * np.cos(a), r * np.sin(a)]) * S
    d = (-behind + np.pi) % TURN - np.pi                 # the nearest coil of the start line
    n, s = d * WIDE, ARC + d * R * SIN * S               # across it (+ outside), along it
    f = np.interp(s, ARC, PHI); c, q = np.interp(s, ARC, COS), np.interp(s, ARC, SIN)
    out = np.column_stack([np.cos(f), np.sin(f)]) * q[:, None] + np.column_stack([-np.sin(f), np.cos(f)]) * c[:, None]
    for rb, rad in zip(BODIES, R_BODY):
        H, L = rad + 0.35, 14 * rad
        t = np.clip((s - at(rb)) / L, -1, 1)
        h = H * np.cos(t * np.pi / 2) ** 2 * np.exp(-np.where(n > 0, np.maximum(n - np.interp(s, ARC, edge), 0), -n) / (3.2 * H)) * np.cos(d / 2) ** 2
        p += (np.where(n >= 0, 1, -1) * h)[:, None] * out
    return p[k]


ease = lambda x: np.clip(x, 0, 1) ** 2 * (3 - 2 * np.clip(x, 0, 1))
flow = lambda x: np.clip(x, 0, 1) * (2 - np.clip(x, 0, 1))


def start_line():
    """The weight of the start line, by hand: one stroke that swells from a single strand far away to its full body on the
    shoulder and thins to one strand again at the hole. Its two edges are unbroken lines; the strands between them run at
    one pitch and slide into the outer edge as the body thins. Returns (strands, outer edge in mm)."""
    x = np.where(ARC < at(9.2), (ARC - at(9.2)) / 150, (ARC - at(9.2)) / 122)
    body = 3.5 * np.cos(np.clip(x, -1, 1) * np.pi / 2) ** 2
    inner = np.full(len(R), 0.26); clear = (R - 3) * S > TOUCH
    out = [(inner, clear), (inner + body, body > TOUCH)]
    return out + [(inner + k * FINE, body - k * FINE > TOUCH) for k in range(1, 6)], inner + body


def share(u, base, span, gap, spread, edge, rank=lambda k: k & -k):
    """Strands at the shares u[0] < u[1] < ... of the band ``base`` to ``base + span`` (angles behind the start line; u[0] is
    an edge drawn elsewhere). Where the winding would press them closer than ``gap`` mm, every second strand flows into
    its neighbour, then every second of the rest; the joins are spread along the stream, and those that stay take up the
    freed room together, so the rhythm holds. One smooth function: a strand that has joined lies exactly on its neighbour."""
    n, c = len(u), np.diff(u); W = np.ones((n, len(R)))
    for k in range(1, n - 1):                            # the outermost strand keeps its place
        level = rank(k)                                  # 1, 2, 1, 4, 1, 2, 1, 8 ...: 1 gives way first
        ok = c[k - 1] * level * span * WIDE >= gap * spread ** (k * 0.618034 % 1)
        if not ok.any(): W[k] = 0; continue
        i, j = np.flatnonzero(ok)[[0, -1]]
        if i > 0: W[k] *= flow((WAY - WAY[i]) / JOIN + 1)
        if j < len(R) - 1: W[k] *= flow((WAY[j] - WAY) / JOIN + 1)
    even = np.linspace(0, WAY[-1], 4000)                 # no corners: every join sets in and dies away over a few mm
    soft = lambda M, mm: np.array([np.interp(WAY, even, gaussian_filter1d(np.interp(even, WAY, m), mm / even[1], mode="nearest")) for m in M])
    W = soft(W, SOFT)
    X = u[0] + np.vstack([np.zeros(len(R)), np.cumsum(c[:, None] * W[1:], 0)])
    A, off = np.cumsum(W, 0), u[:, None] - X             # rank among the living, and the room lost by joining
    Y = np.empty_like(X)
    for k in range(n):
        K = np.exp(-0.5 * ((A - A[k]) / 2.2) ** 2) * W; Y[k] = X[k] + (K * off).sum(0) / K.sum(0)
    Y = u[0] + (Y - Y[0]) * (u[-1] - u[0]) / (Y[-1] - Y[0])
    Y = soft(Y, 3 * SOFT)
    B, out = base + Y * span, []
    for k in range(1, n):
        on = ((B[k] - B[k - 1]) * WIDE > TOUCH) & (TURN - edge / WIDE - B[k] > TOUCH / WIDE) & ((R - 3) * S > TOUCH)
        if k == n - 1 and u[-1] == 1: on = (TURN - edge / WIDE - B[k] > TOUCH / WIDE) & ((R - 3) * S > TOUCH)
        out += [xy(B[k], edge, slice(a, b)) for a, b in runs(on) if ARC[b - 1] - ARC[a] > 12]
    return out


def land(families):
    """Bring every strand that joins another right into its ink: it keeps its own direction and slides in at a few
    degrees, a confluence, so that two strands never run on side by side in one trace."""
    from scipy.spatial import cKDTree
    lines = [densify(q, 0.1) for qs in families for q in qs]
    P, I = np.vstack(lines), np.concatenate([np.full(len(q), i) for i, q in enumerate(lines)])
    J = np.concatenate([np.arange(len(q)) for q in lines]); done = []
    firm = np.concatenate([(np.hypot(*(q[0] - q[-1])) < 0.2) | (np.minimum(np.arange(len(q)), np.arange(len(q))[::-1]) > 50) for q in lines])
    for i, q in enumerate(lines):
        others = np.flatnonzero((I != i) & firm); tree = cKDTree(P[others])
        for _ in (0, 1):
            q = q[::-1]; e, d = q[-1], q[-1] - q[-6]; d = d / np.hypot(*d); gap, j = tree.query(e)
            seen = -CX < e[0] < 267 - CX and CY - 180 < e[1] < CY
            if not seen or not 0.15 < gap < 2.6 or np.hypot(*(q[0] - q[-1])) < 0.2: continue
            m, a = lines[I[others[j]]], J[others[j]]; go = np.clip(SLIDE * gap, 1.5, 16)
            way = 1 if (m[min(a + 3, len(m) - 1)] - m[max(a - 3, 0)]) @ d > 0 else -1
            b = a + way * int(go / 0.1)
            if not 2 < b < len(m) - 3: continue
            goal = m[b] + (e - m[a]) / max(gap, 1e-9) * min(0.08, gap); L = np.hypot(*(goal - e))
            t = m[b + 2 * way] - m[b - 2 * way]; t = 0.5 * t / np.hypot(*t) + 0.5 * (goal - e) / L; x = np.linspace(0, 1, 40)[1:, None]
            q = np.vstack([q, (2*x**3 - 3*x**2 + 1) * e + (x**3 - 2*x**2 + x) * L * d + (3*x**2 - 2*x**3) * goal + (x**3 - x**2) * L * t])
        done.append(q)
    n = np.cumsum([0] + [len(qs) for qs in families])
    return [done[a:b] for a, b in zip(n[:-1], n[1:])]


GLYPH = {"O": [[(0, 0), (0, 1), (.7, 1), (.7, 0), (0, 0)]], "N": [[(0, 0), (0, 1), (.7, 0), (.7, 1)]],
         "E": [[(.62, 0), (0, 0), (0, 1), (.62, 1)], [(0, .52), (.5, .52)]], "L": [[(0, 1), (0, 0), (.62, 0)]],
         "A": [[(0, 0), (.38, 1), (.76, 0)], [(.13, .34), (.63, .34)]],
         "P": [[(0, 0), (0, 1), (.65, 1), (.65, .45), (0, .45)]]}


def title(s, x, y, h, step):
    return [np.array(g) * h + [x + i * step, y] for i, c in enumerate(s) if c != " " for g in GLYPH[c]]


def piece():
    line, edge = start_line()
    ink = [xy(-n / WIDE, edge, on) for n, on in line]
    rust = share(np.linspace(0, 1, 9), np.zeros(len(R)), LAG, 0.57 + 0.33 * ease((5.2 - R) / 1.2), 1.1, edge, [0, 9, 1, 2, 1, 4, 1, 2].__getitem__)
    u, g = [0.0], 0.0034
    while u[-1] + g < 0.655:                             # tight behind the start line, opening by one constant ratio
        u.append(u[-1] + g); g *= 1.034
    teal = share(np.array(u), LAG, TURN - LAG, GAP, 1.45, edge)
    a = np.linspace(0, TURN, 1441); ring = 3 * S * np.column_stack([np.cos(a), np.sin(a)])
    ink, rust, teal, _ = land(land([ink, rust, teal, [ring]])); ink.append(ring)
    disc = lambda c, r, near, far, f=(0, 0): graded_disc(c, r, near, far, f)
    ink += disc((0, 0), 2 * S, 0.5, 0.82, (-0.22, 0.14))
    for r, rad in zip(BODIES, R_BODY):
        ink += disc((r * S * np.cos(phi(r)), r * S * np.sin(phi(r))), rad, 0.47, 0.5)
    ink += title("ONE LAP", -CX, CY - 3.2, 3.2, 5.6)
    page = lambda qs: [q / S for q in qs]
    return {"layers": [("matter, wound", TEAL, page(teal)), ("time lost", RUST, page(rust)),
                       ("start line, bodies, hole", INK, page(ink))],
            "bounds": (-CX / S, (CY - 180) / S, (267 - CX) / S, CY / S)}
