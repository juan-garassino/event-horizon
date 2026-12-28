"""ONE LAP, round 12: THE WINDING, as one function. Matter lies in calm rows that part round a Schwarzschild hole (M = 1) and
is let go on circular orbits. When the innermost stable orbit, 6M, has closed one lap (far-away time T = 2 pi 6^1.5) every
radius has turned by phi(r) = T r^-1.5, and the rows have become the level lines of
    F(r, theta) = (r - 9 / r) sin(theta - phi(r)).
No row starts, stops, joins or crosses another: each comes in from the page, winds in to the one radius where r - 9/r = |F|,
turns there and winds out again. r = 3M, inside which nothing can orbit, is itself the level F = 0: the rim of the dark disc.
Ink:  the start line, carrying the bodies released at 6M, 9.5M, 15M and 24M, now 1, 1/2, 1/4 and 1/8 of a lap round.
Rust: every other row that reaches inside 6M (|F| < 4.5), where a clock keeps less than sqrt(1 - 3/6) = 71% of far-away time.
Teal: the rows that stay outside.
By hand: which rows are drawn (their rhythm), the edge of the matter at the upper left, and the parting round the bodies."""
from lens import *
from field import *
from scipy.spatial import cKDTree

INK, TEAL, RUST = "#1c1c1c", "#2f7480", "#b8552f"
S, CX, CY = 5.5, 101.0, 102.0                            # mm per M; the hole on the 267 x 180 field, mm from its top left
AIM = np.radians(-38)                                    # the start line before release
A, T, TURN = 3.0, 2 * np.pi * 6 ** 1.5, 2 * np.pi
BODIES = [6 * 2 ** (2 * k / 3) for k in range(4)]        # 1, 1/2, 1/4 and 1/8 of a lap
R_BODY = (1.9, 2.7, 3.8, 5.4)                            # mm, by hand: each step outward is sqrt(2) times larger
CLEAR = (1.0, 1.5, 1.8, 2.1)                             # mm of white between a body and the rows beside it
ALONG = (24.0, 35.0, 50.0, 58.0)                         # mm along the stream, and mm across it, over which the
ACROSS = (15.5, 24.0, 34.0, 44.0)                        # parting dies away
HALF = 0.43                                              # M: the start line is the lane between the rows F = +-HALF
phi = lambda r: T * r ** -1.5



def polar(r, th):
    return np.column_stack([r * np.cos(th), r * np.sin(th)]) * S


def lanes():
    """For each body: the start line around it (mm along, points, unit normals) and how far the rows must step aside there."""
    out = []
    for rb, rad, gap, L in zip(BODIES, R_BODY, CLEAR, ALONG):
        r = np.geomspace(rb / 4, rb * 5, 60000); r = r[r > 3]; p = polar(r, phi(r)); t = np.gradient(p, axis=0)
        t /= np.hypot(*t.T)[:, None]; s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]; s -= np.interp(rb, r, s)
        k = np.abs(s) < L + 1; own = HALF * S / (1 - A * A / rb ** 2) / np.hypot(1, 1.5 * phi(rb))      # the lane's own half width
        out.append((s[k], p[k], np.column_stack([t[k, 1], -t[k, 0]]), rad + gap - own, cKDTree(p[k])))
    return out


def part(p, around):
    """One smooth map of the page: beside each body the rows step aside, and it dies away along the stream and across it."""
    q = p.copy()
    for (s, line, normal, h, tree), L, Z in zip(around, ALONG, ACROSS):
        i = np.flatnonzero(np.hypot(*(p - line[len(line) // 2]).T) < 1.6 * (L + Z)); j = tree.query(p[i])[1]
        n = ((p[i] - line[j]) * normal[j]).sum(1)
        q[i] += (np.sign(n) * h * np.clip(1 - np.abs(n) / Z, 0, 1) ** 2 * np.cos(np.clip(s[j] / L, -1, 1) * np.pi / 2) ** 2)[:, None] * normal[j]
    return q


def row(c, around):
    """The level line F = c: in along one arm, round the turn at its smallest radius, out along the other."""
    r0 = (abs(c) + np.sqrt(c * c + 4 * A * A)) / 2
    r = r0 + np.r_[0, np.geomspace(1e-6, 100, 9000)]
    a = np.arcsin(np.clip(abs(c) / (r - A * A / r), 0, 1)); a[0] = np.pi / 2
    th = np.r_[(phi(r) + a)[::-1], (phi(r) + np.pi - a)[1:]] + (np.pi if c < 0 else 0)
    return part(even(polar(np.r_[r[::-1], r[1:]], th)), around)


def even(p, step=0.2):
    keep = (np.abs(p[:, 0]) < 400) & (np.abs(p[:, 1]) < 400)
    p = p[keep]; d = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]; t = np.linspace(0, d[-1], int(d[-1] / step) + 1)
    return np.column_stack([np.interp(t, d, p[:, 0]), np.interp(t, d, p[:, 1])])


def through(v):
    """The renderer keeps every second point of a 0.25 mm walk, which blunts the sharp turns. Between two vertices the path
    detours over a point 0.25 mm from both, and that is the point it drops: the row is drawn vertex for vertex (from lensed-sky r12)."""
    p, q = v[:-1], v[1:]; d = q - p; c = np.hypot(*d.T); m = (p + q) / 2
    n = np.column_stack([-d[:, 1], d[:, 0]]) / np.maximum(c, 1e-12)[:, None] * np.sqrt(np.maximum(0.0625 - c * c / 4, 0))[:, None]
    lo, hi = np.array([-CX, CY - 180]), np.array([267 - CX, CY]); room = lambda z: np.minimum(z - lo, hi - z).min(1)
    out = np.empty((2 * len(v) - 1, 2)); out[::2] = v
    out[1::2] = np.where((room(m + n) >= room(m - n))[:, None], m + n, m - n)
    return out


def on_page(p):
    """The parts of a row on the page, each ending on the frame."""
    lo, hi = np.array([-CX, CY - 180]) + 1e-6, np.array([267 - CX, CY]) - 1e-6
    ok = ((p >= lo) & (p <= hi)).all(1)
    def edge(i, o):                                      # from the inside point i towards the outside point o
        d = p[o] - p[i]; t = np.where(d > 0, (hi - p[i]) / np.where(d == 0, 1, d), np.where(d < 0, (lo - p[i]) / np.where(d == 0, 1, d), 1))
        return p[i] + d * min(1, t.min())
    return [np.vstack([edge(a, a - 1)] * int(a > 0) + [p[a:b]] + [edge(b - 1, b)] * int(b < len(p))) for a, b in runs(ok) if b - a > 70]


def ladder(first, step, grow, top):
    out, g = [first], step
    while out[-1] + g < top:
        out.append(out[-1] + g); g *= grow
    return out


GLYPH = {"O": [[(0, 0), (0, 1), (.7, 1), (.7, 0), (0, 0)]], "N": [[(0, 0), (0, 1), (.7, 0), (.7, 1)]],
         "E": [[(.62, 1), (0, 1), (0, .5), (.52, .5), (0, .5), (0, 0), (.62, 0)]], "L": [[(0, 1), (0, 0), (.62, 0)]],
         "A": [[(0, 0), (.13, .34), (.63, .34), (.13, .34), (.38, 1), (.76, 0)]], "P": [[(0, 0), (0, .45), (.65, .45), (.65, 1), (0, 1), (0, .45)]]}


def piece():
    around = lanes()
    above = ladder(HALF, 0.86, 0.955, 9.6)               # rows close up towards the edge of the matter ...
    below = ladder(HALF, 0.86, 1.02, 60)                 # ... and open towards the calm on the other side
    c, s = np.cos(AIM), np.sin(AIM); turn = np.array([[c, s], [-s, c]])
    ink, rust, teal = [], [], []
    for v in above + [-b for b in below]:
        (ink if abs(v) < 1.3 else rust if abs(v) < 4.5 else teal).extend(through(q) for q in on_page(row(v, around) @ turn))
    ink += graded_disc((0, 0), A * S, 0.47, 0.64, (-0.18, 0.12))
    for r, rad in zip(BODIES, R_BODY):
        ink += graded_disc(np.array([np.cos(phi(r)), np.sin(phi(r))]) @ turn * r * S, rad, 0.47, 0.5)
    ink += [np.array(g) * 3.2 + [-CX + i * 5.6, CY - 3.2] for i, ch in enumerate("ONE LAP") if ch != " " for g in GLYPH[ch]]
    page = lambda qs: [q / S for q in qs]
    return {"layers": [("matter that stays outside 6M", TEAL, page(teal)), ("matter that winds inside 6M", RUST, page(rust)),
                       ("start line, bodies, hole", INK, page(ink))],
            "bounds": (-CX / S, (CY - 180) / S, (267 - CX) / S, CY / S)}
