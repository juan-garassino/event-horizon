"""BAUHAUS SHIFT, r07 opus. World units are millimetres on the 267 x 180 drawing area, origin bottom-left.
Two black blades of unshifted light open from the disk's inner edge to the great circle; the orbit of a body leaves
the lower blade and carries the weight to the right. Every line starts and ends on a drawn curve."""
import sys
from pathlib import Path
import numpy as np
from matplotlib.path import Path as MPath
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from lens import *
from forms import *
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "isoredshift" / "data"))
from physics import ExactLens, iso_lines, shift_field, edge_range, one_plus_z

SHEET = (0.0, 0.0, 267.0, 180.0)
INCL = 60                        # degrees from the disk axis
S = 4.6                          # mm per M
C = np.array([115.0, 90.0])      # the hole
STEP_R, STEP_B = 0.0075, 0.005   # equal steps of ln(1+z) in each pen, widened only where lines would come closer than TIGHT
TIGHT_R, TIGHT_B = 0.81, 0.67     # mm; chosen so that the great circle passes between two loops and grazes none
BLUE0, RED0 = -0.139, 0.2125     # first contour drawn on each side; both close on the sheet
EPS = 0.032                      # the blades are |ln(1+z)| < EPS
PITCH = (0.68, 0.88)             # mm between blade lines, at the inner edge and at the great circle
GHOST = (6.0, 12.0, 150.0)       # M, orbits drawn in the second image
CORE = 0.57                      # mm, pitch of the rings in hole and body
RING = 90.0                      # mm, great circle: touches the top and the foot of the sheet
HUB = RING - 0.55                # inner line of its double stroke: the blades stand on it
ORB, DORB, NORB = 25.8, 0.42, 4  # orbit of the body in M; the track is 2 NORB + 1 orbits, DORB apart
DOT_R = 2 * S                    # the body is drawn as large as the horizon, 2 M
KEY = 44.0                       # mm, radius of the red quadrant


def circle(c, r, a0=0.0, a1=2 * np.pi):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) * r / 0.3), 24))
    return np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])


def piece():
    L = ExactLens(INCL, wide=True); mm = lambda p: C + S * p
    ang = np.linspace(0, 2 * np.pi, 2881)
    orbit = lambda r, n=0: mm(L.image(n, ang, np.full_like(ang, r)))
    rim = orbit(6.0); inrim = MPath(rim).contains_points
    zmin, zmax = edge_range(L); field = shift_field(L)
    blue, red, black, levels = [], [], [], {}

    # 1. the shift field: contours at one constant step, each a closed petal standing on the inner edge
    def petal(s):
        return mm(max(iso_lines(L, [float(np.exp(s))], field=field)[float(np.exp(s))], key=len))
    for pen, s, top, ds, tight in ((blue, BLUE0, np.log(zmin), -STEP_B, TIGHT_B), (red, RED0, np.log(zmax), STEP_R, TIGHT_R)):
        used = []; q = petal(s)
        while True:
            pen.append(q if len(pen) % 2 else q[::-1]); used.append(round(float(s), 4))
            tree = cKDTree(densify(q, 0.05)); room = lambda s: np.percentile(tree.query(densify(petal(s), 0.3))[0], 15) - tight
            end = top - np.sign(ds) * 0.004
            if (end - s) / ds < 1: break
            n = s + ds
            if room(n) < 0:
                if room(end) < 0: break
                n = brentq(room, n, end, xtol=1e-5)
            s, q = n, petal(n)
        levels["red" if pen is red else "blue"] = np.array(used)

    # 2. the blades: unshifted light. The spine is the line 1+z = 1; the others run alongside it at a pitch that opens
    #    slowly outward, and each one starts where it enters the blade: on the inner edge or on the blade's own side.
    absc = lambda s, r: (np.exp(s) * np.sqrt(1 - 3 / r) - 1) * r ** 1.5 / np.sin(L.incl)
    def alpha(s, r, up):                                          # image angle of shift s on orbit r, far (up) or near half
        a0, a1 = (np.pi / 2, 3 * np.pi / 2) if up else (-np.pi / 2, np.pi / 2)
        return brentq(lambda a: L.image(0, np.array([a]), np.array([r]))[0, 0] - absc(s, r), a0, a1)
    rr = np.geomspace(6.0, 50.0, 420)
    for up in (True, False):
        rows = []
        for r in rr:                                              # the piece of each orbit inside the blade, by length from the spine
            am, a0, ap = (alpha(s, r, up) for s in (-EPS, 0.0, EPS)); a = np.r_[np.linspace(am, a0, 40), np.linspace(a0, ap, 40)[1:]]
            q = mm(L.image(0, a, np.full(79, r))); d = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]; rows.append((d - d[39], q))
        spine = np.array([q[39] for _, q in rows]); t = (np.hypot(*(spine - C).T) - 25) / (HUB - 25)
        p = PITCH[0] + (PITCH[1] - PITCH[0]) * np.clip(t, 0, 1.3)
        def line(u):                                              # u: distance from the spine on every orbit
            q = np.array([[np.interp(x, d, g[:, 0]), np.interp(x, d, g[:, 1])] for x, (d, g) in zip(u, rows)])
            h = np.hypot(*(q - C).T) - HUB; j = int(np.argmax(h > 0)); return q, j, h
        lo, hi = np.array([d[0] for d, _ in rows]), np.array([d[-1] for d, _ in rows]); fan = [(lo, 0, None), (hi, 0, None)]
        for k in range(-60, 61):
            u = k * p; room = np.minimum(hi - u, u - lo); i = int(np.argmax(room > 0))
            if room.max() > 0: fan.append((u, i, room))
        n = 0
        for u, i, room in sorted(fan, key=lambda f: f[0][-1]):
            q, j, h = line(np.clip(u, lo, hi))
            if j <= i: continue
            end = q[j - 1] + (q[j] - q[j - 1]) * h[j - 1] / (h[j - 1] - h[j]); q = np.vstack([q[max(i - 1, 0):j], end])
            if i: f = room[i] / (room[i] - room[i - 1]); q[0] = q[1] + (q[0] - q[1]) * f
            if np.hypot(*(q[0] - q[-1])) < 2: continue
            black.append(q[::-1] if n % 2 else q); n += 1
        print("blade", up, n, "lines")

    # 3. the hole: circles about the centre of the shadow; the near edge of the disk passes in front of them
    black.append(rim); R = BC * S
    rad = np.arange(R - 0.2, 0.4, -CORE)
    for r in rad:
        q = circle(C, r, -np.pi / 2, 1.5 * np.pi); black += split(q, inrim(q))
    # the second image of the disk: three of its orbits, squeezed together over the top; blue where the gas gains on gravity
    for r in GHOST:
        q = orbit(r, 1)
        pen_red = one_plus_z(r, (q[:, 0] - C[0]) / S, L.incl) > 1
        for pen, keep in ((red, pen_red), (blue, ~pen_red)): pen += split(q, keep & inrim(q))

    # 4. the body and the track of its orbit on the disk, drawn from where its light was unshifted to where it is now
    f = lambda a: np.hypot(*(mm(L.image(0, np.array([a]), np.array([ORB])))[0] - C)) - RING
    ab = brentq(f, 0.1, np.pi / 2 - 0.05); dot = mm(L.image(0, np.array([ab]), np.array([ORB])))[0]
    first = MPath(red[0]).contains_points                          # the outermost red loop, ln(1+z) = RED0
    for k in range(-NORB, NORB + 1):
        r = ORB + k * DORB; a = np.linspace(alpha(EPS, r, False), 0.6 * np.pi, 6000); q = mm(L.image(0, a, np.full(6000, r)))
        q = q[:int(np.argmax(first(q))) + 1]; parts = split(q, np.hypot(*(q - dot).T) > DOT_R - 0.05)
        black += [g[::-1] for g in parts[::-1]] if k % 2 else parts
    th = np.arctan2(*(dot - C)[::-1]); w = 2 * np.arcsin(DOT_R / 2 / RING)
    black += [circle(C, RING, th + w, th + 2 * np.pi - w), circle(C, HUB, th + 2 * np.pi - w, th + w)]
    black += [circle(dot, q) for q in np.arange(DOT_R, 0.4, -CORE)]; print("body", dot, np.degrees(ab), np.degrees(th))

    # 5. the key: one arc for every loop, innermost loop at the centre; the gap before an arc is that loop's received wavelength
    zr, zb = np.exp(levels["red"][::-1]), np.exp(levels["blue"][::-1]); lam = KEY / zr.sum()
    Q = np.array([267.0 - KEY, 0.0]); wb = lam * zb.sum()
    black.append(np.array([[Q[0] - wb, 0.0], [267.0, 0.0]])); black.append(np.array([Q + [0, KEY], Q]))
    for pen, z, a0 in ((red, zr, 0.0), (blue, zb, np.pi / 2)):
        for k, r in enumerate(np.cumsum(z) * lam):
            q = circle(Q, r, a0, a0 + np.pi / 2); pen.append(q[::-1] if k % 2 else q)
    print("key", len(zr), len(zb), lam, wb)
    return {"layers": [("receding", RED, red), ("approaching", BLUE, blue), ("unshifted", BLACK, black)], "bounds": SHEET}
