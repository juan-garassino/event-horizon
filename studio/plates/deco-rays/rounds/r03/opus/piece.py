"""DECO RAYS r03: a sunburst whose stepped crown is the light itself. M = 1, hole at the origin, lamp at (0, -10).
Every edge is an exact light ray (emission angle psi fixed) or an exact light front (coordinate age t fixed)."""
import numpy as np
from lens import *
from forms import *

GOLD, CRIMSON = "#b8862b", "#b0122e"
D, Y0 = 10.0, -10.0
WIDTH = 28.9; HEIGHT = WIDTH * 180 / 267; LEFT = -12.5             # axis at 43 % of the sheet
MM = WIDTH / 267                                                # one millimetre in M
FILL = 0.54 * MM
rad = np.radians
PSI_C = np.degrees(np.arcsin(BC * np.sqrt(1 - 2 / D) / D))      # edge of the captured cone
PSI_6 = np.degrees(np.arcsin(6 / np.sqrt(1 - 2 / 6) * np.sqrt(1 - 2 / D) / D))   # closest approach exactly 6M
STEP = (PSI_6 - PSI_C) / 2.5
E = PSI_C + STEP * np.arange(13)                                # beam edges
RING = 6.6                                                      # the one front where the fan doubles its rays
A0 = 28.7                                                       # innermost escaping ray drawn
T_LAMP, START = 1.68, 1.90
STAIR = {1: 1.6, -1: 3.2}                                       # crown: age lost per step; left steps are twice the right ones
BAND = 10                                                       # lines in the solid crown


class Rays:
    """Exact null geodesics from the lamp, tabulated at equal coordinate times: x'' = -3 b^2 x / r^5."""
    def __init__(self, dt=0.01, tmax=34.0):
        self.psi = np.arange(0, 100.01, 0.05); p = rad(self.psi); self.dt = 2 * dt
        self.P = self.trace(p, dt, tmax)
    @staticmethod
    def trace(p, dt, tmax):
        b = D * np.sin(p) / np.sqrt(1 - 2 / D)
        s = np.array([0 * b, 0 * b - D, b / D, np.cos(p)])
        def f(s):
            r = np.maximum(np.hypot(s[0], s[1]), 1.9); g = np.maximum(1 - 2 / r, 1e-5); a = -3 * b**2 / r**5
            return np.array([s[2], s[3], a * s[0], a * s[1]]) * g
        out = [s[:2]]
        for i in range(int(tmax / dt)):
            k1 = f(s); k2 = f(s + dt / 2 * k1); k3 = f(s + dt / 2 * k2); k4 = f(s + dt * k3)
            s = s + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            if i % 2: out.append(s[:2])
        return np.moveaxis(np.array(out), 1, 2)
    def exact(self, psis, t0, t1):
        """Rays integrated one by one (not interpolated), from age t0 to t1."""
        P = self.trace(rad(np.atleast_1d(psis)), 0.01, 34.0); t = np.arange(len(P)) * 0.02
        return [np.column_stack([np.interp(np.r_[t0, t[(t > t0) & (t < t1)], t1], t, P[:, j, c]) for c in (0, 1)]) for j in range(P.shape[1])]
    def at(self, psi, t):
        """Bilinear look-up in the smooth direct part of the fan (used for the crown and the fronts)."""
        i = np.interp(psi, self.psi, np.arange(len(self.psi))); j = np.asarray(t) / self.dt
        i, j = np.broadcast_arrays(i, j); a = i.astype(int).clip(0, len(self.psi) - 2); c = j.astype(int).clip(0, len(self.P) - 2)
        u, v = (i - a)[:, None], (j - c)[:, None]; P = self.P
        return (P[c, a] * (1 - u) + P[c, a + 1] * u) * (1 - v) + (P[c + 1, a] * (1 - u) + P[c + 1, a + 1] * u) * v
    def front(self, a, b, t): return self.at(np.linspace(a, b, max(int(abs(b - a) * 12), 8)), t)


def clip(p, f):
    """Parts of a polyline where f >= 0, ending on the zero (linear root)."""
    out, cur = [], []
    for i in range(len(p)):
        if i and (f[i] >= 0) != (f[i - 1] >= 0):
            cur.append(p[i - 1] + (p[i] - p[i - 1]) * f[i - 1] / (f[i - 1] - f[i]))
            if f[i] < 0: out.append(np.array(cur)); cur = []
        if f[i] >= 0: cur.append(p[i])
    if len(cur) > 1: out.append(np.array(cur))
    return out


def disc(c, R, start=0.03):
    n = (R - start) / FILL; a = np.linspace(0, 2 * np.pi * n, int(140 * n))
    r = start + FILL * a / (2 * np.pi); e = a[-1] + np.linspace(0, 2 * np.pi, 240)
    return np.vstack([np.column_stack([r * np.cos(a), r * np.sin(a)]), np.column_stack([R * np.cos(e), R * np.sin(e)])]) + c


def crown(R, steps, inset):
    """Stepped outline `inset` inside the outermost one, from the axis outward: treads are light fronts,
    risers are light rays. steps: (psi0, psi1, age), ages falling outward."""
    out = []; ages = []; lab = []
    for a, b, t in steps:
        r = np.hypot(*R.at([(a + b) / 2], t)[0]); ages.append(t - inset / (1 - 2 / r))
    w = lambda psi, t: np.degrees(inset * rad(.2) / np.hypot(*(R.at([psi + .1], t) - R.at([psi - .1], t))[0]))
    for i, (a, b, t) in enumerate(steps):
        last = i == len(steps) - 1; hi = b if last else b - w(b, steps[i + 1][2])
        if i: lo = a - w(a, t)
        else:                                                    # first tread starts where the front meets its twin
            g = np.linspace(31, 38, 141); x = R.at(g, ages[0])[:, 0]; lo = np.interp(0, x, g)
        out.append(R.front(lo, hi, ages[i])); lab.append(np.linspace(lo, hi, len(out[-1])))
        if not last: out.append(R.at(np.full(40, hi), np.linspace(ages[i], ages[i + 1], 40))); lab.append(np.full(40, hi))
    p = np.vstack(out); p[0, 0] = 0
    return p, np.concatenate(lab), ages


def piece():
    R = Rays(); gold, red, black = [], [], []; F = np.array([-1, 1])
    q6 = R.exact([PSI_6], 0, 30)[0]; r = np.hypot(*q6.T); k = r.argmin(); BODY = q6[k] * 6 / r[k]; BR = 1.0
    # age of the crown over the hole: the moment the first beam edge meets its twin behind the hole
    q = R.exact([E[1]], 20, 33)[0]; k = (q[:, 0] < 0).argmax(); TOP = 20 + (k - 1 + q[k - 1, 0] / (q[k - 1, 0] - q[k, 0])) * 0.02
    print("body", BODY.round(3), "periastron", r.min().round(4), "crown age", round(TOP, 3))

    for i, tk in enumerate(np.arange(0.06, T_LAMP, 0.56 * MM / (1 - 2 / D))):       # lamp: fronts of the flash, solid
        p = R.front(0, 99, tk); p = np.vstack([p[::-1] * F, p[1:]]); gold += [q[::(-1) ** i] for q in clip(p, p[:, 1] - Y0)]

    end = (E[11] + E[12]) / 2; lines = {}
    for side in (1, -1):
        S = [side, 1]
        steps = [(E[1], E[2], TOP)] + [(E[2 + 2 * i], E[4 + 2 * i] if i < 4 else end, TOP - STAIR[side] * (i + 1)) for i in range(5)]
        lines[side] = [crown(R, steps, j * FILL) for j in range(BAND)]; ages = lines[side][-1][2]
        age = lambda psi: min([t for (a, b, _), t in zip(steps, ages) if a - 1e-6 <= psi <= b + 1e-6] or [ages[0]])
        def shine(psi, t0):
            q = R.exact([psi], t0, age(psi) if psi != end else steps[-1][2])[0]
            if side > 0: q = clip(q, np.hypot(*(q - BODY).T) - BR - 0.5 * MM)[0]
            return q * S
        for k in range(1, 12):
            a, b = E[k], E[k + 1]
            if k in (7, 9) and side < 0: continue                                     # would run along the crown's riser
            if k % 2: gold.append(shine((a + b) / 2 if k < 11 else end, START)); continue
            n = 9
            for i, psi in enumerate(np.linspace(a, b, n + 1)):
                gold.append(shine(psi, START if i % 3 == 0 else RING)[::(-1) ** i])
        # strongly bent light: one wide ribbon a side, crossing its twin behind the hole
        n = 7
        for i, psi in enumerate(np.linspace(A0, E[1], n + 1)):
            gold.append((R.exact([psi], START if i % n == 0 else RING, ages[0])[0] * S)[::(-1) ** i])
        gold.append(R.front(A0, end, RING) * S)                                  # the ring where the fan doubles
        # behind the hole the crown's innermost front folds over itself; its folded sheet is drawn in gold
        for j in range(3):
            t = lines[side][-1][2][0] - j * FILL * 1.8; q = np.array([p[-1] for p in R.exact(np.linspace(A0, E[1], 160), 0, t)])
            gold.append(clip(q, -q[:, 0])[0][::(-1) ** j] * S)

    # the body's shadow: the rays it stops; where they would have built the crown, the crown is hollow
    g = np.arange(33.1, 50, 0.02); hit = [np.hypot(*(p - BODY).T).min() < BR for p in R.exact(g, 0, 20)]
    lo, hi = g[hit][0], g[hit][-1]; print("shadow, emission angles", lo.round(2), hi.round(2))
    for j in range(BAND):
        l, r = lines[-1][j], lines[1][j]; p = np.vstack([l[0][::-1] * F, r[0][1:]]); psi = np.r_[np.zeros(len(l[0])), r[1][1:]]
        parts = [p] if j in (0, BAND - 1) else clip(p, np.where(psi < (lo + hi) / 2, lo - psi, psi - hi))
        black += [q[::(-1) ** j] for q in parts[::(-1) ** j]]
    for psi, i in ((lo, 0), (hi, 1)): black += R.exact([psi], lines[1][-1][2][i], lines[1][0][2][i])

    # orbit at 6M: from the body to the edge of the bent beam; a dot for every 3.2 M of time, the step of the left crown
    w = 6 ** -1.5; e0 = np.arctan2(*BODY[::-1]); edge = R.exact([E[1]], 8, TOP)[0]; k = np.flatnonzero(np.hypot(*edge.T) > 6); k = k[edge[k, 1] > 0][0]
    e1 = np.arctan2(*edge[k][::-1]); circ = lambda a: 6 * np.column_stack([np.cos(a), np.sin(a)])
    dots = [(e0 + w * 3.2 * i, (3.2 - 0.33 * i) * MM) for i in range(2, 9) if e0 + w * 3.2 * i < e1 - 0.1]
    cuts = [(e0, BR)] + dots + [(e1, 0)]
    for (a, ra), (b, rb) in zip(cuts, cuts[1:]): black.append(circ(np.linspace(a + ra / 6, b - rb / 6, 60)))
    black += [disc(circ(np.array([a]))[0], r, 0.02) for a, r in dots]

    n = 13; main = PSI_C * np.arange(n + 1) / (n + 0.5); mid = (main[1:] + main[:-1]) / 2
    for psis, t0 in ((main, START), (mid, RING)):
        for i, q in enumerate(R.exact(psis, t0, 33)):
            q = clip(q, np.hypot(*q.T) - 2.0 - 0.3 * MM)[0]; red += [q] if psis[i] == 0 else [q, q[::-1] * F]
    c = R.front(0, main[-1], RING); red.append(np.vstack([c[::-1] * F, c[1:]]))

    black += [disc(np.zeros(2), 2.0), disc(BODY, BR)]
    return {"layers": [("light that escapes", GOLD, gold), ("light that falls in", CRIMSON, red), ("matter and crown", BLACK, black)],
            "bounds": (LEFT, Y0 - 0.0, LEFT + WIDTH, Y0 + HEIGHT)}
