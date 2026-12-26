"""DECO RAYS r09: RING, RAYS, WAVE. One flash of light, one field, one sheet. Units M = 1, hole at the origin, lamp at (0, -6).
Two exact numbers belong to every point of the plane: psi, the angle at which the first light to get there left the lamp, and t,
the time it took (Schwarzschild null geodesics). The whole drawing is the level lines of one function of them,
    F = A(t) cos(psi beat) - G(t):
near the lamp the beat rules and the lines run along the light rays, 28 equal beams; at one moment, the same for every beam, the
beat dies away and the lines turn over into the wave fronts t = const, which run off the sheet. Only the hole deforms it.
From 6 M exactly a quarter of the fan is caught (half angle 45 degrees): 7 beams of 28. A line is crimson inside the critical ray,
where everything falls in, and gold outside it. The horizon is a level line of F too, so lines part round the hole and close again."""
import numpy as np
from lens import *
from field import *
from scipy.interpolate import RegularGridInterpolator as RGI, RectBivariateSpline
from scipy.ndimage import gaussian_filter, maximum_filter1d

GOLD, CRIMSON, INK = "#b8862b", "#b0122e", "#111111"
D, PC, BEAM = 6.0, np.pi / 4, np.pi / 14    # lamp at the last stable orbit; critical launch angle there; 28 equal beams
P = dict(mm=9.5, axis=127.0, hole=74.0,     # mm per M; the axis from the sheet's left; the hole's centre from its top (mm)
         end=12.3, turn=1.4,                # the moment at which the beams end, and over how long (M)
         lines=6.4, pitch=.64, root=10.4, soft=.8,  # lines from the edge of a beam to its heart; closest pitch (mm); where the beams set in (mm); evenness
         near=1.2, far=2.5,                 # pitch of the fronts where they set in and 60 mm later (mm)
         seam=.2,                           # rounding where the light from both sides meets behind the hole (rad)
         # at the hole: depth in which t is replaced by a clock that stays finite on the horizon (M); closest pitch of the falling beams, and
         # where they close (mm); fronts that pass under the hole; how slowly those open; pitch on the rim below and above (mm); softness of
         # the turn below and above (lines); smoothing of the turn (mm)
         clock=.4, dark=.52, stop=5, under=14, ease=12, rim=.52, top=.62, round=1.7, over=3.0, calm=1.2,
         pulse=.5, every=3.0, ref=17.5, ink=.5)     # beat of the fronts: strength, period (M), a dense moment (M); half width of the black bundles (M)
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


def chain(q):
    """Same lines, ordered (and turned, if open) so the pen travels little."""
    q = list(q); out = [q.pop(0)] if q else []
    while q:
        e = out[-1][-1]; d = np.array([[np.hypot(*(c[0] - e)), np.hypot(*(c[-1] - e))] for c in q]); i, j = np.unravel_index(d.argmin(), d.shape)
        c = q.pop(i); out.append(c[::-1] if j else c)
    return out


def drawn(q, tol=.003, longest=.5, shortest=.07):
    """A line (page mm) as the vertices that get plotted: long chords on the flat, short ones round a tip; a closed one starts at its
    sharpest tip, so the join does not show. The renderer keeps every second point of a 0.25 mm walk, which would chamfer the tips,
    so between two vertices the path detours to a point 0.25 mm from both: that point is the one it drops (idea: lensed-sky r12)."""
    closed = np.hypot(*(q[0] - q[-1])) < 1e-6; q = densify(q, .04); w = 4
    if closed: z = q[:-1, 0] + 1j * q[:-1, 1]; f, b = np.roll(z, -w) - z, z - np.roll(z, w)
    else: z = q[:, 0] + 1j * q[:, 1]; i = np.arange(len(z)); c = np.clip(i, w, len(z) - 1 - w); f, b = z[c + w] - z[c], z[c] - z[c - w]
    bend = np.abs(np.angle(f * np.conj(b))) / np.maximum(np.abs(f), 1e-9)
    if closed: k = int(np.argmax(bend)) if bend.max() > 1.5 * bend.mean() else 0; q, bend = np.roll(q[:-1], -k, 0), np.roll(bend, -k); q = np.vstack([q, q[:1]]); bend = np.r_[bend, bend[:1]]
    bend = maximum_filter1d(bend, 13, mode="wrap" if closed else "nearest"); ds = np.r_[0, np.hypot(*np.diff(q, axis=0).T)]
    s = np.cumsum(ds / np.clip(np.sqrt(8 * tol / np.maximum(bend, 1e-6)), shortest, longest))
    at = np.linspace(0, s[-1], int(np.ceil(s[-1])) + 1); v = np.column_stack([np.interp(at, s, q[:, 0]), np.interp(at, s, q[:, 1])])
    d = np.diff(v, axis=0); c = np.hypot(*d.T); out = np.empty((2 * len(v) - 1, 2)); out[::2] = v
    out[1::2] = v[:-1] + d / 2 + np.column_stack([-d[:, 1], d[:, 0]]) * (np.sqrt(np.maximum(.0625 - c**2 / 4, 0)) / np.maximum(c, 1e-9))[:, None]; return out


def two_pens(q, side):
    """Split a line where it crosses side = 0; both pieces share the crossing point. Returns (inside pieces, outside pieces)."""
    q = densify(q, .1); s = side.ev(q[:, 1], q[:, 0]) > 0; closed = np.hypot(*(q[0] - q[-1])) < 1e-9; n = len(q); w = 18
    if closed: j = int(np.flatnonzero(np.diff(s))[0]) + n // 3 if s.any() and not s.all() else 0; q = np.vstack([np.roll(q[:-1], -j, 0), np.roll(q[:-1], -j, 0)[:1]]); s = side.ev(q[:, 1], q[:, 0]) > 0
    i = np.arange(n); f = q[np.minimum(i + w, n - 1)] - q[i]; b = q[i] - q[np.maximum(i - w, 0)]
    turn = np.degrees(np.arccos(np.clip((f * b).sum(1) / np.maximum(np.hypot(*f.T) * np.hypot(*b.T), 1e-9), -1, 1)))
    cuts = []
    for k in np.flatnonzero(np.diff(s)):                                # never on a bend: the pen that turns the corner draws all of it
        step = 1 if s[k + 1] else -1
        while 0 < k < n - 1 and turn[k] > 12: k += step
        cuts.append(k)
    ends = [0] + [k for k in sorted(set(cuts)) if 0 < k < n - 1] + [n - 1]; keep = []
    for a, b in zip(ends[:-1], ends[1:]):                               # a sliver goes to the pen before it
        z, i = q[a:b + 1], s[a:b + 1].mean() > .5
        if keep and (keep[-1][1] == i or length([z]) < 6 or np.abs(side.ev(z[:, 1], z[:, 0])).max() < 1.1): keep[-1] = (np.vstack([keep[-1][0], z[1:]]), keep[-1][1])
        else: keep.append((z, i))
    if closed and len(keep) > 1 and keep[0][1] == keep[-1][1]: keep[0] = (np.vstack([keep[-1][0], keep[0][0][1:]]), keep[0][1]); keep.pop()
    return [z for z, i in keep if i], [z for z, i in keep if not i]


def ease(x):
    x = np.clip(x, 0, 1); return x**3 * (10 - 15 * x + 6 * x * x)


def fronts(t, p):
    """How many wave fronts lie between the ends of the beams and the time t: they open steadily, dense and open by turns, one beat every ``every`` M."""
    on = 6 * np.log1p(np.exp(np.clip((t - p["end"] + .6) * p["mm"] / 6, -50, 50))); k = (p["far"] - p["near"]) / 60      # mm travelled since the beams ended
    swing = p["pulse"] * -np.expm1(-(on / 25)**2) * p["every"] * p["mm"] / (2 * np.pi) / (p["near"] + k * on)
    return np.log1p(on * k / p["near"]) / k + swing * np.sin(2 * np.pi * (t - p["ref"]) / p["every"])


def field(p, n):
    """X, Y (page mm from the axis and up from the hole), F, and the signed distance to the critical ray (positive inside)."""
    mm = p["mm"]; X, Y = grid((15.05 - p["axis"], p["hole"] - 194.95, 281.95 - p["axis"], p["hole"] - 15.05), n); cell = X[0, 1] - X[0, 0]
    r = np.maximum(np.hypot(X, Y) / mm, 1e-3); h = np.maximum(r - 2, 0)                    # height over the horizon
    psi, t = Light(D, PC).at(X / mm, Y / mm, p["seam"])
    t = t + 2 * np.log(-np.expm1(-np.maximum(h, 1e-4) / p["clock"]))                      # near the hole: a clock that stays finite on the horizon
    _, R, A = trace(np.array([PC]), D); k = A[:, 0] <= np.pi; c = np.column_stack([R[k, 0] * np.sin(A[k, 0]), -R[k, 0] * np.cos(A[k, 0])])
    c = densify(np.vstack([c, (c * [-1, 1])[::-1]]) * mm, .05); Q = np.column_stack([X.ravel(), Y.ravel()])
    side = (cKDTree(c).query(Q)[0] * np.where(MPath(c).contains_points(Q), 1, -1)).reshape(X.shape)
    u = (psi - PC) / BEAM; beat = np.arcsin(p["soft"] * -np.cos(2 * np.pi * u)) / np.arcsin(p["soft"])
    tm = t * mm; first = np.exp(-np.maximum(tm - p["root"], 0) / 5); tight = p["pitch"] - (p["pitch"] - p["dark"]) * np.maximum(ease(side / 2), first)
    room = .25 / (tight * gaussian_filter(np.hypot(*np.gradient(u, cell)), 1.5 / cell) + 1e-9)
    A = (np.clip(room, 1e-6, 60)**-3. + p["lines"]**-3.)**(-1 / 3.); A = (A**-8. + (.5 * (np.maximum(tm, .1) / p["root"])**2.2)**-8.)**(-1 / 8.)
    A *= 1 / (1 + np.exp(np.clip(2.2 * (t - p["end"]) / p["turn"], -50, 50))) * -np.expm1(-(h * mm / p["stop"])**2)
    F = A * beat - fronts(t, p) + p["under"]
    # the horizon is a level line too: the first fronts pass under the hole, the late ones over it, none runs into it
    low = p["ease"] * np.log1p(h * mm / (p["ease"] * p["rim"])); high = h * mm / p["top"] + (h * mm / 6)**2.5; far = ease(h * mm / 6)
    soft = lambda a, b, s: s * np.logaddexp(a / s, b / s)
    F = soft(-soft(-F, -low, .3 + p["round"] * far), -high, .3 + p["over"] * far) - p["under"]
    F += (gaussian_filter(F, p["calm"] / cell) - F) * ease((h * mm - 1.2 * p["calm"]) / 3) * np.exp(-(h * mm / 16)**4)
    return X, Y, F, RectBivariateSpline(Y[:, 0], X[0], side, kx=1, ky=1), cell


def piece(p=P, n=1900):
    mm = p["mm"]; X, Y, F, side, cell = field(p, n)
    ts = np.linspace(p["end"], 40, 9000); when = lambda lv: np.interp(-lv, fronts(ts, p), ts) - p["ref"]     # the moment of a front
    inked = lambda lv: lv > p["lines"] - 3 or (when(lv) > -1 and abs((when(lv) + p["every"] / 2) % p["every"] - p["every"] / 2) < p["ink"])
    black, gold, red = [], [], []
    for lv in np.arange(-60, 12) + .5:
        for q in level_lines(F, X, Y, [lv], minlen=3):
            if length([q]) < 15 and np.hypot(*(q[0] - q[-1])) < 1e-9: continue                    # no specks
            inside, outside = two_pens(q, side)
            for z in outside: (black if inked(lv) else gold).append(z)
            red += inside
    hole = graded_disc((0, 0), 2 * mm - .28, .5, .68, focus=(0, -.08))
    hole = [np.vstack([np.roll(q[:-1], 275 * i, 0), np.roll(q[:-1], 275 * i, 0)[:1]]) for i, q in enumerate(hole)]      # starts spread round
    # the lamp: its own first fronts, up to t = 1
    ages, R, A = trace(np.linspace(0, np.pi, 361), D, 1.1); lamp = []
    for t in np.cumsum(np.linspace(.62, .84, 14)) / mm:
        if t > .97: break
        i = int(round(t / .012)); h = np.column_stack([R[i] * np.sin(A[i]), -R[i] * np.cos(A[i])]) * mm; lamp.append(np.vstack([h, (h * [-1, 1])[::-1]]))
    out = lambda z: [drawn(q) / mm for q in chain(z)]
    box = ((15 - p["axis"]) / mm, (p["hole"] - 195) / mm, (282 - p["axis"]) / mm, (p["hole"] - 15) / mm)
    return {"layers": [("light that gets away", GOLD, out(lamp + gold)), ("light that falls in", CRIMSON, out(red)),
                       ("heart of each beam, and the hole", INK, out(black + hole))], "bounds": box}
