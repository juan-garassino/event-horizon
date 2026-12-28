"""DECO RAYS: a lamp under a black hole. Units M = 1, about 10.2 mm = 1 M, hole at the origin, lamp at (0, -10).
Every gold and crimson line is one exact light ray; line density = light. Beams are capped by light fronts."""
import numpy as np
from lens import *
from forms import *

GOLD, CRIMSON = "#b8862b", "#b0122e"
D = 10.0                                   # lamp radius
Y0 = -10.0                                 # foot of the sheet; its top is set by the apex of the first beam
FILL = 0.055                               # solid fill, 0.55 mm
T0 = 1.68                                  # the lamp: every front younger than this
PSI_C = np.arcsin(BC * np.sqrt(1 - 2 / D) / D)       # edge of the captured cone at the lamp
PSI_6 = np.arcsin(6 / np.sqrt(1 - 2 / 6) * np.sqrt(1 - 2 / D) / D)   # the ray whose closest approach is exactly 6M
NW = 11; STEP = (PSI_6 - PSI_C) / 2.5      # equal beams; the third one is centred on that 6M ray
BAND = 0.62                                # total width of the stepped border
NOTCH = BAND + np.sqrt(36 - (BC - BAND) ** 2)       # this re-entrant corner lies exactly on the 6M circle
STEPS = [(3.0, 8.0), (BC, 6 + BAND), (8.0, NOTCH), (10.7, 1.4), (13.35, -2.6)]   # (half width, top) outer edge
START = T0 + 0.16                          # rays leave the lamp here
TC1, TC2 = 3.6, 6.6                        # two light fronts: beams are capped at the first, doubled at the second
TC3 = 9.9                                  # the front where the spire splits into two ribbons
GAP = 0.09                                 # white kept beside anything that passes in front


# ---------- exact null geodesics: x'' = -3 b^2 x / r^5, dt/dl = 1/(1 - 2/r)
def trace(psi, dt=0.01, tmax=34.0, every=2):
    """Position of each ray at equal coordinate times. Returns t (T,), P (T, N, 2); phi (T, N)."""
    psi = np.asarray(psi, float); b = D * np.sin(psi) / np.sqrt(1 - 2 / D)
    s = np.array([np.zeros_like(b), np.full_like(b, -D), b / D, np.cos(psi), np.zeros_like(b)])
    def f(s):
        r = np.maximum(np.hypot(s[0], s[1]), 1.9); g = np.maximum(1 - 2 / r, 1e-5); a = -3 * b**2 / r**5
        return np.array([s[2], s[3], a * s[0], a * s[1], b / r**2]) * g
    out = [s]
    for i in range(int(tmax / dt)):
        k1 = f(s); k2 = f(s + dt / 2 * k1); k3 = f(s + dt / 2 * k2); k4 = f(s + dt * k3)
        s = s + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if (i + 1) % every == 0: out.append(s)
    S = np.array(out)
    return np.arange(len(S)) * dt * every, np.moveaxis(S[:, :2], 1, 2), S[:, 4]


def clip(p, f):
    """Keep the parts of a polyline where f >= 0, ending exactly on the zero (linear root)."""
    out, cur = [], []
    for i in range(len(p)):
        if i and (f[i] >= 0) != (f[i - 1] >= 0):
            c = p[i - 1] + (p[i] - p[i - 1]) * f[i - 1] / (f[i - 1] - f[i])
            cur.append(c)
            if f[i] < 0: out.append(np.array(cur)); cur = []
        if f[i] >= 0: cur.append(p[i])
    if len(cur) > 1: out.append(np.array(cur))
    return [q for q in out if len(q) > 1]


def tower(p, inset):
    """>= 0 inside the stepped silhouette drawn `inset` inside its outer edge."""
    v = np.max([np.minimum(w - inset - abs(p[:, 0]), h - inset - p[:, 1]) for w, h in STEPS], axis=0)
    return np.minimum(v, p[:, 1] - Y0)


def outline(inset):
    s = STEPS; r = [(s[0][0] - inset, s[0][1] - inset)]
    for (w0, _), (w1, h1) in zip(s, s[1:]): r += [(w0 - inset, h1 - inset), (w1 - inset, h1 - inset)]
    r.append((s[-1][0] - inset, Y0)); r = np.array(r)
    return np.vstack([r[::-1], r * [-1, 1]])


def disc(c, R, start=0.03):
    n = (R - start) / FILL; a = np.linspace(0, 2 * np.pi * n, int(140 * n))
    r = start + FILL * a / (2 * np.pi); e = a[-1] + np.linspace(0, 2 * np.pi, 240)
    sp = np.column_stack([r * np.cos(a), r * np.sin(a)])
    return np.vstack([sp, np.column_stack([R * np.cos(e), R * np.sin(e)])]) + c


FLIP = np.array([-1, 1])


def rays(psis, starts, body=None, frame=True):
    """Right-hand rays from emission time `starts` to the horizon, the tower or the body."""
    t, P, _ = trace(psis, dt=0.005, every=4); out = []
    for j, s in enumerate(np.broadcast_to(starts, len(psis))):
        p = P[t >= s - 1e-9, j]; f = np.minimum(tower(p, BAND) if frame else 40 - np.hypot(*p.T), np.hypot(*p.T) - 2.05)
        if body: f = np.minimum(f, np.hypot(*(p - body[0]).T) - body[1] - GAP)
        q = clip(p, f); out.append(q[0] if q else None)
    return out


def front(a, b, tk):
    """The light front of age tk between emission angles a and b."""
    t, P, _ = trace(np.linspace(a, b, 60), dt=0.01, tmax=tk + 0.05, every=1)
    return P[int(round(tk / 0.01))]


def outside(p, poly, gap=GAP):
    """Signed distance of the points of p to a polygon, minus the white gap: >= 0 where p stays visible."""
    ring = densify(np.vstack([poly, poly[:1]]), 0.01); d = cKDTree(ring).query(p)[0]
    return np.where(MPath(poly).contains_points(p), -d, d) - gap


def hide(strokes, polys):
    out = []
    for q in strokes:
        q = densify(q, 0.02)
        out += clip(q, np.min([outside(q, g) for g in polys], axis=0)) if polys else [q]
    # no slivers: a scrap under 4 mm that touches neither the tower nor a cap end is left out
    return [q for q in out if np.hypot(*np.diff(q, axis=0).T).sum() > 0.4 or tower(q[[0, -1]], BAND).min() < 0.01]


def corner_ray(edge):
    """Emission angle of the ray that passes behind the hole and lands exactly on the tower's inner 6M corner."""
    X = BC - BAND; Y = NOTCH - BAND; lo, hi = edge + 0.25 * STEP, edge + 0.5 * STEP
    for _ in range(26):
        m = (lo + hi) / 2; _, P, _ = trace([m], dt=0.01, every=1); p = P[:, 0]
        k = (p[:, 0] < -X).argmax(); w = (-X - p[k - 1, 0]) / (p[k, 0] - p[k - 1, 0])
        y = p[k - 1, 1] + w * (p[k, 1] - p[k - 1, 1]); lo, hi = (lo, m) if y > Y else (m, hi)
    return (lo + hi) / 2


def piece():
    edges = PSI_C + STEP * np.arange(NW + 2)
    # sheet: the top step rests exactly on the point where the outer spire rays cross behind the hole
    t, P, phi = trace([edges[1]], dt=0.005, every=1); k = (phi[:, 0] >= np.pi).argmax()
    w = (np.pi - phi[k - 1, 0]) / (phi[k, 0] - phi[k - 1, 0]); apex = (P[k - 1, 0] * (1 - w) + P[k, 0] * w)[1]
    Y1 = apex + BAND; X = (Y1 - Y0) * 267 / 360; STEPS[0] = (3.0, Y1); STEPS[-1] = (X, STEPS[-1][1])
    # body: on the 6M circle, at the closest approach of the third beam's central ray
    t, P, phi = trace(np.linspace(edges[2], edges[3], 41), dt=0.005, every=1)
    r = np.hypot(*P[:, 20].T); k = r.argmin(); BODY = P[k, 20] * 6 / r[k]; BR = 0.78
    print("apex %.3f, half width %.3f, body %s, periastron %.4f" % (apex, X, BODY.round(3), r[k]))
    gold, red, black = [], [], []

    # lamp: the youngest light fronts, solid, each ending exactly on the foot of the sheet
    t, P, _ = trace(np.linspace(0, 1.75, 200), dt=0.01, tmax=2.0, every=1)
    for i, tk in enumerate(np.arange(0.06, T0 - 0.02, 0.062)):
        p = P[int(round(tk / 0.01))]; p = np.vstack([p[::-1] * FLIP, p[1:]]); gold += [q[::(-1) ** i] for q in clip(p, p[:, 1] - Y0)]

    # the spire: two ribbons of rays a side with white between them, woven behind the hole.
    # Law: as soon as neighbouring rays are 1.1 mm apart a new one starts between them, on a common light front.
    a0, a1 = corner_ray(PSI_C) + 2e-5, edges[1]; u = (a1 - a0) / 8; lohi = [(a0, a0 + 3 * u), (a0 + 5 * u, a1)]
    print("spire from %.3f to %.3f deg" % (np.degrees(a0), np.degrees(a1)))
    poly = []
    for lo, hi in lohi: q0, q1 = rays([lo, hi], START, frame=False); poly.append(np.vstack([q0, q1[::-1]]))
    for i, (lo, hi) in enumerate(lohi):
        n = 24; ps = np.linspace(lo, hi, n + 1); st = np.full(n + 1, np.nan); caps = []; t, P, _ = trace(ps, dt=0.005, every=4)
        for m in (3, 6, 12, 24):
            step = n // m; gap = np.hypot(*np.diff(P[:, ::step], axis=1).transpose(2, 0, 1)).min(1)
            ok = np.flatnonzero((gap >= (0.046 if m == 12 else 0.052)) & (t >= TC3) & (t < 24))
            if not len(ok): break
            tk = t[ok[0]]; print("ribbon", i, "spaces", m, "from t = %.2f" % tk, P[ok[0], [0, -1]].round(2).tolist())
            new = np.isnan(st) & (np.arange(n + 1) % step == 0); st[new] = tk; caps.append(P[ok[0]])
        st[-i] = START; use = np.isfinite(st)
        r = rays(ps[use], st[use]) 
        r = [q for q in r if q is not None]
        gold += hide(r, [poly[j] * FLIP for j in range(2) if (i + j) % 2])                  # emitted to the right
        gold += [q * FLIP for q in hide(r, [poly[j] * FLIP for j in range(2) if (i + j) % 2 == 0])]
        for q in caps:                                                                     # caps: whole or not at all
            for side, par in ((1, 1), (-1, 0)):
                if all(outside(q, poly[j] * FLIP).min() > 0 for j in range(2) if (i + j) % 2 == par): gold.append(q * [side, 1])
    c = front(lohi[0][1], lohi[1][0], TC3); gold += [c, c * FLIP]
    q0, q1 = rays([a0, a1], START, frame=False); spire = np.vstack([q0, q1[::-1]]); shield = [spire, spire * FLIP]

    # beams
    for k in range(1, NW + 1):
        a, b = edges[k], edges[k + 1]
        if k % 2:
            for side in (1, -1): gold += [q * [side, 1] for q in hide(rays([(a + b) / 2], START), shield)[:1]]
            continue
        n = 10 if k in (2, 4) else 12; ps = np.linspace(a, b, n + 1); st = np.where(np.arange(n + 1) % 2, TC2, TC1); st[[0, -1]] = START
        for side in (1, -1):
            rr = rays(ps, st, (BODY, BR) if k == 2 and side > 0 else None)
            gold += [q[::(-1) ** i] * [side, 1] for i, q in enumerate(rr) if q is not None]
            for tk in (TC1, TC2): gold += [q * [side, 1] for q in clip(front(a, b, tk), tower(front(a, b, tk), BAND))]
            

    # captured light: rays to the horizon; the outermost pair crosses behind the hole and lands on its far side
    n = 13; main = PSI_C * np.arange(n + 1) / (n + 0.5); mid = (main[1:] + main[:-1]) / 2
    r0 = rays(main, START); r1 = rays(mid, TC2)
    red += [r0[0]] + [q * s for q in r0[1:] + r1 for s in (np.array([1, 1]), FLIP)]
    c = front(0, main[-1], TC2); red.append(np.vstack([c[::-1] * FLIP, c[1:]]))

    # architecture, hole, orbit, body
    black.append(disc(np.zeros(2), 2.0)); black.append(disc(BODY, BR))
    for i in [BAND, *(0.33 - FILL * np.arange(7))]: black.append(outline(i))
    # orbit: from the body to the tower's inner corner, both exactly at 6M; the rest passes behind the light
    e0 = np.arctan2(BODY[1], BODY[0]) + 2 * np.arcsin(BR / 12); e1 = np.arctan2(NOTCH - BAND, BC - BAND)
    a = np.linspace(e0, e1, 300); black.append(6 * np.column_stack([np.cos(a), np.sin(a)]))
    return {"layers": [("light that escapes", GOLD, gold), ("light that falls in", CRIMSON, red), ("matter", BLACK, black)],
            "bounds": (-X, Y0, X, Y1)}
