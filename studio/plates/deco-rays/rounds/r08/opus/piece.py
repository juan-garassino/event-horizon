"""DECO RAYS r08: THE FAN THAT CLOSES OVER THE HOLE. One field, all lines closed: nothing on the sheet starts or stops.
Units M = 1, hole at the origin, lamp at (0, -D). Two exact numbers belong to every point of the plane: psi, the angle at which
the first light to get there left the lamp, and t, the time it took (Schwarzschild null geodesics). The drawing is the level
lines of one function of them, F = n(t) * C(psi): a perfectly regular fan of beams in (psi, t), which only the hole deforms.
A line runs out along a light ray, turns where F says so, and comes back along another. Forms meet by a smooth minimum, so no
line can end against another and none can come closer than the pen allows. The critical ray is the one place left white."""
import numpy as np
from lens import *
from field import *
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.ndimage import gaussian_filter, maximum_filter1d
from scipy.optimize import brentq

GOLD, CRIMSON, INK = "#b8862b", "#b0122e", "#111111"
P = dict(mm=8.0, hole=72.0,                # mm per M; height of the hole's centre from the sheet's top (mm)
         crit=37.5, beams=23, lean=.08,    # critical launch angle (deg); beams of light that get away; lean of the first towards the hole
         inner=10.5, outer=10.5, grow=.75, # black lines in a beam 130 mm from the lamp, gold lines round it, growth of the count with t
         arm=110.0, red_in=3.6, red_out=8.0, hug=6.2,  # light that falls in: degrees of horizon from beam to beam; the same counts; mm over which it bends round the hole
         pitch=.50, soft=.75, b=.8,        # closest pitch along the rays (mm); how evenly a beam is filled; how softly forms hand over
         tip=.11, step=.35, corner=3.6,    # softness of the tips; share of a beam in which its age changes; squareness of the outline
         dawn=(9, 12), calm=2.0, lift=.6,  # mm from the lamp at which the beams set in, and the smoothing there
         white=1.0, seam=.14)              # half width of the white critical ray (mm); rounding of the seam behind the hole (rad)
PHI0 = .004


def trace(psi, D, tmax=48, dt=.012):
    """Exact rays x'' = -3 b^2 x / r^5 stepped in coordinate time: t, r(t), angle(t) about the hole from the lamp's side."""
    b = D * np.sin(psi) / np.sqrt(1 - 2 / D); s = np.array([0 * b, 0 * b - D, b / D, np.cos(psi)])
    def f(s):
        r = np.maximum(np.hypot(s[0], s[1]), 1.99); a = -3 * b**2 / r**5
        return np.array([s[2], s[3], a * s[0], a * s[1]]) * np.maximum(1 - 2 / r, 0)
    R, A = [np.full_like(b, D)], [0 * b]
    for _ in range(int(tmax / dt)):
        k1 = f(s); k2 = f(s + dt / 2 * k1); k3 = f(s + dt / 2 * k2); k4 = f(s + dt * k3); q = s + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        A.append(A[-1] + np.arctan2(s[0] * q[1] - s[1] * q[0], s[0] * q[0] + s[1] * q[1])); s = q; R.append(np.hypot(s[0], s[1]))
    return np.arange(len(R)) * dt, np.array(R), np.array(A)


class Light:
    """The map from the page back to the lamp: at(x, y) = psi, t of the first light to arrive there."""
    def __init__(self, D, pc, nk=1200):
        self.D = D; near = np.geomspace(1e-7, .3, 350); ends = np.geomspace(1e-5, .05, 150)
        psi = np.unique(np.r_[np.linspace(2e-3, np.pi - 2e-3, 1500), ends, np.pi - ends, pc + near, pc - near])
        t, R, A = trace(psi, D); phi = np.unique(np.r_[np.geomspace(PHI0, .3, 120), np.linspace(.3, np.pi, 640)])
        self.fall, self.land = psi[psi < pc], A[-1][psi < pc]                  # where on the horizon a captured ray lands
        k = (1 - np.cos(np.linspace(0, np.pi, nk))) / 2; self.lr = np.linspace(np.log(2), np.log(40), nk); a_, b_ = np.empty((2, len(phi), nk, 2))
        r = np.array([np.interp(phi, A[:, j], R[:, j], right=np.nan) for j in range(len(psi))]).T
        T = np.array([np.interp(phi, A[:, j], t, right=np.nan) for j in range(len(psi))]).T
        for i, p in enumerate(phi):
            ok = np.isfinite(r[i]); ri, ps = r[i][ok], psi[ok]; late = T[i][ok] - np.sqrt(D**2 + ri**2 - 2 * D * ri * np.cos(p))
            al = np.arctan2(ri * np.sin(p), D - ri * np.cos(p)); o, q = np.argsort(al), np.argsort(ri)
            for m, v in enumerate((ps, late)):
                a_[i, :, m] = np.interp(k * (np.pi - p), al[o], v[o]); b_[i, :, m] = np.interp(self.lr, np.log(ri[q]), v[q])
        self.front = RGI((phi, k), a_, bounds_error=False, fill_value=None); self.back = RGI((phi, self.lr), b_, bounds_error=False, fill_value=None)

    def at(self, x, y, seam=0.0):
        """Behind the hole the light from the left meets the light from the right: ``seam`` rounds that crease."""
        r, p0 = np.maximum(np.hypot(x, y), 2.0), np.arctan2(np.abs(x), -y); p, e = np.maximum(p0, PHI0), np.pi - p0
        if seam: p = np.maximum(np.pi - np.sqrt(e**2 + seam**2 * np.exp(-(e / (3 * seam))**2)), PHI0)
        d = np.sqrt(self.D**2 + r**2 - 2 * self.D * r * np.cos(np.where(p0 < PHI0, p0, p))); al = np.arctan2(r * np.sin(p), self.D - r * np.cos(p)) / (np.pi - p)
        n = p < 1.7; out = np.empty(r.shape + (2,))
        out[n] = self.front(np.column_stack([p[n], np.clip(al[n], 0, 1)])); out[~n] = self.back(np.column_stack([p[~n], np.log(r[~n])]))
        end = np.where(r < self.D, 0, np.pi); psi = np.where(p0 < PHI0, end + (out[..., 0] - end) * p0 / PHI0, out[..., 0])
        return psi, out[..., 1] + d


def walls(dist, start, pitch, depth):
    """Rises from -depth at ``start`` (mm) away from a form; its level lines open steadily from ``pitch``."""
    return np.where(dist > start, -depth + depth * np.log1p(np.maximum(dist - start, 0) / (depth * pitch)), -depth - (start - dist) / pitch)


def lowest(parts, b=1.1):
    """Smooth minimum: where one form hands over to the next the lines bend instead of meeting."""
    m = np.min(parts, axis=0); return m - np.log(sum(np.exp(-b * (p - m)) for p in parts)) / b


def chain(q):
    """Same loops, ordered so the pen travels little."""
    q = list(q); out = [q.pop(0)] if q else []
    while q: out.append(q.pop(int(np.argmin([np.hypot(*(c[0] - out[-1][-1])) for c in q]))))
    return out


def drawn(q, tol=.003, longest=.5, shortest=.07):
    """A closed loop (page mm) as the vertices that get plotted: long chords on the flat, short ones round a tip, starting at the
    sharpest tip so the join does not show. The renderer keeps every second point of a 0.25 mm walk, which would chamfer the tips,
    so between two vertices the path detours to a point 0.25 mm from both: that point is the one it drops (idea: lensed-sky r12)."""
    assert np.hypot(*(q[0] - q[-1])) < 1e-6, "a line ran into something"
    q = densify(q, .04)[:-1]; z = q[:, 0] + 1j * q[:, 1]; w = 4; f, b = np.roll(z, -w) - z, z - np.roll(z, w)
    bend = np.abs(np.angle(f * np.conj(b))) / np.abs(f); k = int(np.argmax(bend)); q, bend = np.roll(q, -k, 0), maximum_filter1d(np.roll(bend, -k), 13, mode="wrap")
    s = np.r_[0, np.cumsum(.04 / np.clip(np.sqrt(8 * tol / np.maximum(bend, 1e-6)), shortest, longest))]; q = np.vstack([q, q[:1]])
    at = np.linspace(0, s[-1], int(np.ceil(s[-1])) + 1); v = np.column_stack([np.interp(at, s, q[:, 0]), np.interp(at, s, q[:, 1])])
    d = np.diff(v, axis=0); c = np.hypot(*d.T); out = np.empty((2 * len(v) - 1, 2)); out[::2] = v
    out[1::2] = v[:-1] + d / 2 + np.column_stack([-d[:, 1], d[:, 0]]) * (np.sqrt(np.maximum(.0625 - c**2 / 4, 0)) / c)[:, None]; return out


def ease(x):
    x = np.clip(x, 0, 1); return x**3 * (10 - 15 * x + 6 * x * x)


def piece(p=P, n=1900):
    mm, pc = p["mm"], np.radians(p["crit"]); D = brentq(lambda d: np.arcsin(BC * np.sqrt(1 - 2 / d) / d) - pc, 5.5, 12); light = Light(D, pc)
    top = (p["hole"] - 15) / mm; box = (-133.5 / mm, top - 180 / mm, 133.5 / mm, top); X, Y = grid(box, n); cell = (X[0, 1] - X[0, 0]) * mm
    psi, t = light.at(X, Y, p["seam"]); T = t * mm; r = np.hypot(X, Y); Q = np.column_stack([X.ravel(), Y.ravel()])
    # the critical ray, up both sides and closed over the hole: it parts what falls in from what gets away
    _, R, A = trace(np.array([pc]), D); k = A[:, 0] <= np.pi; c = np.column_stack([R[k, 0] * np.sin(A[k, 0]), -R[k, 0] * np.cos(A[k, 0])])
    c = densify(np.vstack([c, (c * [-1, 1])[::-1]]), .01); d = cKDTree(c).query(Q)[0].reshape(X.shape) * mm; falls = MPath(c).contains_points(Q).reshape(X.shape)
    lamp = np.hypot(X, Y + D) * mm

    def beams(phase, count, flat):
        """count * C(phase), with the count held down wherever the rays run too close together for the pen."""
        C = np.arcsin(flat * np.cos(phase)) / np.arcsin(flat); room = np.arcsin(flat) / (p["pitch"] * flat * np.hypot(*np.gradient(phase, cell)) + 1e-9)
        return (count**-4. + gaussian_filter(np.minimum(room, 40), 2 / cell)**-4.)**-.25 * C

    # light that gets away: equal beams by launch angle, the first one leaning towards the hole
    w = (2 * np.pi - 2 * pc) / p["beams"]; u = (psi - pc) / w; lean = u + p["lean"] * np.sin(np.pi * np.clip(u, 0, 1))**2
    # every beam turns at the front its light has reached at one age: the age at which its middle ray comes to the edge of the sheet
    mid = (box[1] + box[3]) / 2; edge = lambda x, y: ((np.abs(x) * mm / 133.5)**p["corner"] + (np.abs(y - mid) * mm / 90)**p["corner"])**(1 / p["corner"])
    ages, R, A = trace(pc + w * (np.arange(1, p["beams"] // 2 + 1) + .5), D, 24); reach = (edge(R * np.sin(A), -R * np.cos(A)) > 1).argmax(0)
    age = np.log(ages[reach] * mm); v = np.clip(u - 1.5, 0, len(age) - 1); j = np.minimum(v.astype(int), len(age) - 2)
    age = T / np.exp(age[j] + (age[j + 1] - age[j]) * ease((v - j - .5) / p["step"] + .5))
    over = ease((u - .7) / .6); turn = (1 - over) * edge(X, Y) + over * age              # the first beam closes over the hole, under the top edge
    count = p["inner"] * (T / 130)**p["grow"]; quiet = ease((T - p["dawn"][0]) / p["dawn"][1])
    away = beams(2 * np.pi * lean + np.pi, count, p["soft"]) * quiet - (count + p["outer"]) * np.exp((turn - 1) / p["tip"])
    away += (gaussian_filter(away, p["calm"] / cell) - away + p["lift"]) * (1 - ease((T - 19) / 14))    # the first steps out of the lamp are taken gently
    away = lowest([away, walls(d, p["white"], .55, p["outer"]), walls(lamp, 4.6, .6, p["outer"])], p["b"])
    # light that falls in: three beams by where they land on the horizon; the outer two close over the hole and become one
    count = np.minimum(p["red_in"], 3 * count); land = np.minimum(np.interp(psi, light.fall, light.land) * 360 / p["arm"], 2 * np.pi)
    into = beams(land, count, .9) * ease((T - 9) / 16) - (count + p["red_out"]) * np.exp(-np.maximum((r - 2) * mm - .8, -1) / p["hug"])
    into = lowest([into, walls(d - 4.2 * np.exp(-lamp / 6), p["white"], .5, p["red_out"])], .7)
    clear = d > .45; away, into = np.where(~falls & clear, away, np.nan), np.where(falls & clear & (r > 2), into, np.nan)
    lines = lambda F, a, b: chain([drawn(q * mm) / mm for q in level_lines(F, X, Y, np.arange(a, b, 1), minlen=12 / mm)])
    black, gold, red = lines(away, .5, 16), lines(away, .5 - np.floor(p["outer"]), .5), lines(into, .5 - np.floor(p["red_out"]), 16)
    source = [q - [0, D] for q in graded_disc((0, 0), 3.6 / mm, .5 / mm, .75 / mm)]
    hole = graded_disc((0, 0), 2.0, .49 / mm, .72 / mm, focus=(0, -.1))
    source, hole = ([drawn(np.vstack([np.roll(q[:-1], 275 * i, 0), np.roll(q[:-1], 275 * i, 0)[:1]]) * mm) / mm for i, q in enumerate(z)] for z in (source, hole))   # starts spread round
    return {"layers": [("light that gets away", GOLD, gold + source), ("light that falls in", CRIMSON, red),
                       ("heart of each beam, and the hole", INK, black + hole)], "bounds": box}
