"""BAUHAUS FALL. World unit = 1 mm on the drawing area (267 x 180, origin bottom left).
Painleve-Gullstrand diagram, M = 1: proper time of the faller runs right, radius r runs up, one scale S for both.
Body: r^(3/2) = 3/sqrt2 (-T). Light: dr/dT = -v +/- 1, v = sqrt(2/r)."""
import numpy as np
from scipy.integrate import solve_ivp
from lens import *
from forms import *

FW, FH = 267.0, 180.0
S = 14.0                                  # mm per M, for time and radius alike
CX, CY = 212.0, 44.0                      # T = 0, r = 0: the end of the fall, and the centre of the hole
C = np.array([CX, CY])
P = 0.56                                  # solid pitch, mm
K = S * np.hypot(np.sqrt(2) / 3 * 2 ** 1.5, 2.0)   # cone radius: the distance from the horizon crossing to the end of the fall
CONES = (8.0, 4.0, 2.0)                   # radii (M) of the three bodies: each fall halves the distance
FLASHES = ((8.0, 2 / 3, 16), (6.0, 1 / 2, 12), (4.0, 1 / 3, 8), (2.0, 1 / 3, 4))   # last radius, duration (M), rays
DOT, AIR, CLEAR = 3.6, 0.9, 1.3           # body radius; paper round it for light; paper round it for the bar
HEAVY = np.arange(-2, 3) * 0.5            # a heavy curve is five pen lines centred on the true curve
LIGHT_R = 210.0                           # where the orbiting light sits on the 3M circle, degrees
R2, R3 = 2 * S, 3 * S


def page(T, r): return np.column_stack([CX + S * np.asarray(T), CY + S * np.asarray(r)])
def T_body(r): return -np.sqrt(2) / 3 * np.asarray(r, float) ** 1.5
def r_body(T): return (3 / np.sqrt(2) * np.clip(-np.asarray(T, float), 0, None)) ** (2 / 3)


def ray(r0, sign, T1=22.0):
    """Radial light sent at the body's event r0; sign +1 outward, -1 inward. Ends at r = 0 or far away."""
    end = lambda t, y: y[0] - 1e-3
    end.terminal = True
    T0 = float(T_body(r0))
    s = solve_ivp(lambda t, y: [sign - np.sqrt(2 / max(y[0], 1e-6))], (T0, T1), [r0], events=end,
                  rtol=1e-10, atol=1e-12, max_step=0.02)
    return page(s.t, s.y[0])


def body(n=6000):
    r = np.linspace(0, 1, n) ** 2 * 11
    return page(T_body(r), r)[::-1]


def circle(c, r, a0=0.0, a1=360.0):
    a = np.radians(np.linspace(a0, a1, max(int(abs(a1 - a0) * np.pi / 180 * r / 0.2), 24)))
    return np.column_stack([c[0] + r * np.cos(a), c[1] + r * np.sin(a)])


def disc(c, r):
    """Solid small disc: dead-even concentric rings."""
    return [circle(c, x) for x in np.arange(r, 0.3, -P)]


def clip(q, keep, step=0.12):
    """Parts of q where keep(points) is True, each end bisected onto the exact edge."""
    p = densify(np.asarray(q, float), step); k = keep(p); out = []
    def edge(a, b):                       # a kept, b not
        for _ in range(24):
            m = (a + b) / 2
            if keep(m[None])[0]: a = m
            else: b = m
        return a
    for i, j in runs(k):
        s = p[i:j]
        if i > 0: s = np.vstack([edge(p[i], p[i - 1]), s])
        if j < len(p): s = np.vstack([s, edge(p[j - 1], p[j])])
        if len(s) > 1: out.append(s)
    return out


class Cone:
    """The body's true future light cone at one station, cut at radius R: outer half and inner half of the worldline."""
    def __init__(self, r0):
        self.r0 = r0; self.top = CY + R2 - 1.45 if r0 == 2 else FH; v = np.sqrt(2 / self.r0); self.pitch = P / v; self.R = K * v;   # reach proportional to fall speed
        self.c = page([T_body(self.r0)], [self.r0])[0]
        w = body(); w = w[w[:, 0] >= self.c[0]]
        self.curves = [ray(self.r0, +1), np.vstack([self.c, w]), ray(self.r0, -1)]
        self.pol = []
        for q in self.curves:
            d = q - self.c; rho = np.hypot(*d.T)[1:]; a = np.arctan2(d[1:, 1], d[1:, 0])
            n = np.argmax(rho > self.R + 3) or len(rho); self.pol.append((rho[:n], a[:n]))

    def ang(self, i, rho): return np.interp(rho, *self.pol[i])

    def half(self, i, gap):
        """Even concentric arcs between curve i and i+1; gap (mm) of paper kept beside the worldline."""
        out = []
        for k, rho in enumerate(np.arange(self.R, DOT + 0.9, -self.pitch)):
            g = gap / rho; hi, lo = self.ang(i, rho), self.ang(i + 1, rho)
            if i == 0: lo += g
            else: hi -= g
            if hi <= lo: continue
            a = np.linspace(hi, lo, max(int(rho * (hi - lo) / 0.25), 3))
            q = self.c + rho * np.column_stack([np.cos(a), np.sin(a)])
            out += clip(q[::-1] if k % 2 else q, lambda p: (p[:, 1] >= CY) & (p[:, 1] <= self.top))
        return out

    def side(self, i):
        q = self.curves[i]; d = np.hypot(*(q - self.c).T)
        return clip(q, lambda p: (np.hypot(*(p - self.c).T) <= self.R) & (np.hypot(*(p - self.c).T) >= DOT + 0.9) & (p[:, 1] >= CY) & (p[:, 1] <= FH))

    def covers(self, p, m=0.0):
        d = p - self.c; rho = np.hypot(*d.T); a = np.arctan2(d[:, 1], d[:, 0]); g = m / np.maximum(rho, 1e-6)
        return ((rho <= self.R + m) & (a <= self.ang(0, rho) + g) & (a >= self.ang(2, rho) - g) & (p[:, 1] >= CY - m)) | (rho <= DOT + max(m, 0.9))


def bar_levels():
    """Heights of the bar's lines: gap proportional to 1/v = sqrt(r/2), 1.65 mm at the horizon, never under 0.68 mm (the hole stays the darkest form).
    Darkest at r = 0, where space falls fastest."""
    y = [0.0]
    while y[-1] < R2: y.append(y[-1] + max(0.68, 1.65 * np.sqrt(y[-1] / R2)))
    y = np.array(y[:-1]); top = R2 + HEAVY[0] - 1.1       # last thin line sits one gap under the heavy edge
    y = y[y < top + 0.8]; n = np.searchsorted(y, 5.0)
    y[n:] = y[n] + (y[n:] - y[n]) * (top - y[n]) / (y[-1] - y[n])
    return np.r_[CY + y, CY + R2 + HEAVY]


def piece():
    cones = [Cone(r) for r in CONES]; last = cones[2]
    frame = lambda p: (p[:, 0] >= 0) & (p[:, 0] <= FW) & (p[:, 1] >= 0) & (p[:, 1] <= FH)
    from_c = lambda p: np.hypot(p[:, 0] - CX, p[:, 1] - CY)
    free = lambda p, m=0.0: ~np.any([k.covers(p, m) for k in cones], axis=0)
    black, blue, red = [], [], []
    w = body(); near = cKDTree(w)

    # the hole: solid disc of radius 2M, opened only by the last cone
    for r in np.arange(R2, 0.3, -0.53):
        black += clip(circle(C, r, 90, 450), lambda p: free(p, 0.8) & (near.query(p)[0] > 1.5))

    # bar 0 < r < 2M at earlier times: ends on the hole's rim or on one arc round the third body
    for y in bar_levels():
        black += clip(np.array([[0, y], [CX, y]]), lambda p: (from_c(p) >= R2) & (np.hypot(*(p - last.c).T) >= DOT + CLEAR) & free(p, 0.8) & (p[:, 0] < last.c[0] + 3))

    # the fall: heavy curve, broken only by the body itself
    t = np.gradient(w, axis=0); t /= np.hypot(*t.T)[:, None]; side = np.column_stack([-t[:, 1], t[:, 0]])
    for h in HEAVY:
        black += clip(w + h * side, lambda p: frame(p) & (p[:, 1] >= CY) & np.all([np.hypot(*(p - k.c).T) >= DOT for k in cones], axis=0))
    for k in cones: black += disc(k.c, DOT)
    black += [np.array([[last.curves[2][-1, 0], CY], [CX + 1.0, CY]])]      # r = 0 closes the last cone

    # light cones
    for k in cones:
        blue += k.half(0, 1.4) + (k.side(0) if k is not last else []); red += k.half(1, 1.4) + k.side(2)

    # the light sent exactly at 2M never leaves it: heavy, level with the bar's heavy top edge
    for h in HEAVY:
        blue += clip(np.array([[last.c[0], CY + R2 + h], [FW, CY + R2 + h]]), lambda p: np.hypot(*(p - last.c).T) >= DOT + AIR)

    # four flashes; rays start on the worldline itself, or on the arc of paper round the body
    fan_top = None
    for r1, dur, n in FLASHES:
        for T in T_body(r1) - np.linspace(dur, 0, n):
            edge = abs(T - T_body(r1)) < 1e-9
            if edge and r1 == 2: continue
            q = ray(float(r_body(T)), +1)
            if r1 == 2 and fan_top is None: fan_top = q
            if edge and r1 in CONES:
                k = cones[CONES.index(r1)]
                blue += clip(q, lambda p: frame(p) & (np.hypot(*(p - k.c).T) > k.R))
            else:
                blue += [g for g in clip(q, lambda p: frame(p) & free(p, 0.0) & (near.query(p)[0] > 1.25)) if length([g]) > 5]

    # photon sphere: behind the bar, the fall and the last flash; one packet of light rides on it
    a = np.radians(LIGHT_R); L = C + R3 * np.array([np.cos(a), np.sin(a)]); rl = DOT * 2 / 3
    fan = lambda p: (p[:, 0] > last.c[0]) & (p[:, 1] > CY + R2 - 2) & (p[:, 1] < np.interp(p[:, 0], *fan_top.T) + 1)
    # the fall and the bar close a narrow corner at the third body; the circle stays hidden there instead of leaving a stub
    bar = lambda p: (p[:, 0] < last.c[0] - 3.5) & (p[:, 1] > CY - 1) & (p[:, 1] < CY + R2 + 8)
    black += clip(circle(C, R3, 50, 410), lambda p: ~fan(p) & ~bar(p) & (near.query(p)[0] > 2.0) & (np.hypot(*(p - L).T) > rl))
    blue += disc(L, rl)
    return {"layers": [("light inward", RED, red), ("light outward", BLUE, blue), ("hole and body", BLACK, black)],
            "bounds": (0, 0, FW, FH)}
