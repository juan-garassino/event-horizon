"""DECO RAYS: a lamp under a black hole. Units M = 1, about 10.2 mm = 1 M, hole at the origin, lamp at (0, -10).
Hatching of the gold beams = the light front of one flash at equal steps of coordinate time."""
import numpy as np
from lens import *
from forms import *

GOLD, CRIMSON = "#b8862b", "#b0122e"
D = 10.0                                   # lamp radius
Y0 = -10.0                                 # foot of the sheet; its top is set by the apex of the first beam
FILL = 0.055                               # solid fill, 0.55 mm
DT = 0.08                                  # time between drawn fronts
T0 = 1.68                                  # the lamp: every front younger than this
PSI_C = np.arcsin(BC * np.sqrt(1 - 2 / D) / D)       # edge of the captured cone at the lamp
PSI_6 = np.arcsin(6 / np.sqrt(1 - 2 / 6) * np.sqrt(1 - 2 / D) / D)   # the ray whose closest approach is exactly 6M
NW = 11; STEP = (PSI_6 - PSI_C) / 2.5      # equal beams; the third one is centred on that 6M ray
BAND = 0.62                                # total width of the stepped border
NOTCH = BAND + np.sqrt(36 - (BC - BAND) ** 2)       # this re-entrant corner lies exactly on the 6M circle
STEPS = [(3.0, 8.0), (BC, 6 + BAND), (8.0, NOTCH), (10.7, 1.4), (13.35, -2.6)]   # (half width, top) outer edge
EDGE = 0.056                               # hatch keeps this distance from the ray that bounds its beam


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


def mask(p, phi):
    return np.minimum(tower(p, BAND), np.pi - phi)


def outline(inset):
    s = STEPS; r = [(s[0][0] - inset, s[0][1] - inset)]
    for (w0, _), (w1, h1) in zip(s, s[1:]): r += [(w0 - inset, h1 - inset), (w1 - inset, h1 - inset)]
    r.append((s[-1][0] - inset, Y0)); r = np.array(r)
    return np.vstack([r[::-1], r * [-1, 1]])


def serpentine(rows, gap):
    """Join successive front segments end to end: one pen-down stroke per beam."""
    chains = []
    for row in rows:
        for q in row:
            best = None
            for c in chains:
                if c["dead"]: continue
                for rev in (False, True):
                    z = q[::-1] if rev else q; d = np.hypot(*(z[0] - c["p"][-1][-1]))
                    if d < gap and (best is None or d < best[0]): best = (d, c, z)
            if best: best[1]["p"].append(best[2]); best[1]["new"] = True
            else: chains.append({"p": [q], "dead": False, "new": True})
        for c in chains: c["dead"] = c["dead"] or not c["new"]; c["new"] = False
    return [np.vstack(c["p"]) for c in chains]


def disc(c, R, start=0.03):
    n = (R - start) / FILL; a = np.linspace(0, 2 * np.pi * n, int(140 * n))
    r = start + FILL * a / (2 * np.pi); e = a[-1] + np.linspace(0, 2 * np.pi, 240)
    sp = np.column_stack([r * np.cos(a), r * np.sin(a)])
    return np.vstack([sp, np.column_stack([R * np.cos(e), R * np.sin(e)])]) + c


def ray(psi, t0, side, hit=None):
    t, P, phi = trace([psi], dt=0.005, every=4); p = P[:, 0] * [side, 1]; ph = phi[:, 0]
    k = t >= t0 - 1e-9; p, ph = p[k], ph[k]
    f = np.minimum(mask(p, ph), np.hypot(*p.T) - 2.03)
    if hit: f = np.minimum(f, np.hypot(*(p - hit[0]).T) - hit[1] - 0.05)
    q = clip(p, f)
    return q[:1]


def piece():
    # the body: on the 6M circle, centred on the third gold beam at right, just wide enough to stop all of it
    edges = PSI_C + STEP * np.arange(NW + 2); e0, e1 = edges[2], edges[3]
    # sheet: the top step rests exactly on the point where the first beam closes behind the hole
    t, P, phi = trace([edges[1]], dt=0.005, every=1); k = (phi[:, 0] >= np.pi).argmax()
    w = (np.pi - phi[k - 1, 0]) / (phi[k, 0] - phi[k - 1, 0]); apex = (P[k - 1, 0] * (1 - w) + P[k, 0] * w)[1]
    Y1 = apex + BAND; X = (Y1 - Y0) * 267 / 360; STEPS[0] = (3.0, Y1); STEPS[-1] = (X, STEPS[-1][1])
    print("apex %.3f, sheet half width %.3f, top %.3f, scale %.3f mm/M" % (apex, X, Y1, 180 / (Y1 - Y0)))
    t, P, phi = trace(np.linspace(e0, e1, 41), dt=0.005, every=1)
    r = np.hypot(*P[:, 20].T); k = r.argmin(); print('closest approach', r[k].round(4)); BODY = P[k, 20] * 6 / r[k]
    BR = np.hypot(*(P[:, [0, -1]] - BODY).transpose(2, 0, 1)).min(0).max()
    print("body at", BODY.round(3), "radius", round(BR, 3), "capture %.2f deg, beam %.2f deg" % (np.degrees(PSI_C), np.degrees(STEP)))

    def fronts(a, b, blocked=False):
        """Fronts of one right-hand beam between emission angles a and b, one list of pieces per time."""
        near = PSI_C + np.geomspace(1e-9, 0.03, 260); psi = np.unique(np.r_[a, near[(near > a) & (near < b)], np.linspace(a, b, 160)])
        t, P, phi = trace(psi, dt=0.01, every=1); out = []
        if blocked: hit = t[(np.hypot(*(P - BODY).transpose(2, 0, 1)) <= BR + 0.07).argmax(0)]; hit[[0, -1]] = hit[[1, -2]]
        for tk in np.arange(T0 + 0.16, t[-1], DT):
            i = int(round(tk / 0.01)); f = np.minimum(np.pi - phi[i], tower(P[i], BAND + 0.012))
            if blocked: f = np.minimum(f, hit - tk)
            q = np.column_stack([P[i], f])     # carry the clip value through the trim
            s = np.r_[0, np.cumsum(np.hypot(*np.diff(P[i], axis=0).T))]; z = np.linspace(EDGE, s[-1] - EDGE, 400)
            if s[-1] < 2 * EDGE + 0.10: out.append([]); continue
            q = np.column_stack([np.interp(z, s, c) for c in q.T]); out.append(clip(q[:, :2], q[:, 2]))
        return out

    M = np.array([-1, 1])
    def pair(rr):
        """Mirror a beam; where both halves reach the axis behind the hole, join them into one chevron."""
        out = []
        for row in rr:
            new = []
            for q in row:
                e = [j for j in (0, -1) if abs(q[j, 0]) < 2e-3 and q[j, 1] > 2]
                if e: q = q if e[0] == 0 else q[::-1]; new.append(np.vstack([q[:0:-1] * M, q]))
                else: new += [q, q * M]
            out.append(new)
        return out

    gold, red, black = [], [], []
    # lamp: half disc of the youngest fronts
    psi = np.linspace(0, 1.75, 200); t, P, phi = trace(psi, dt=0.01, tmax=2.0, every=1)
    rows = []
    for tk in np.arange(0.06, T0 - 0.02, 0.062):
        p = P[int(round(tk / 0.01))]; p = np.vstack([p[::-1] * [-1, 1], p[1:]]); rows.append(clip(p, p[:, 1] - Y0))
    gold += serpentine(rows, 0.25)
    # beams
    for k in range(NW + 1):
        a, b = max(edges[k], PSI_C + 1e-9), edges[k + 1]
        if k % 2: gold += [r for side in (-1, 1) for r in ray((a + b) / 2, T0 + 0.16, side)]; continue
        rr = fronts(a, b)
        if k == 2: gold += serpentine([[q * M for q in r] for r in rr], 0.2) + serpentine(fronts(a, b, True), 0.2)
        elif k == 0: gold += serpentine(pair(rr), 0.2)
        else: gold += serpentine([[q * M for q in r] for r in rr], 0.2) + serpentine(rr, 0.2)
        for side in (-1, 1):
            for e in (a, b): gold += ray(max(e, PSI_C + 1e-6), T0 + 0.16, side, (BODY, BR) if k == 2 and side > 0 else None)
    # captured cone: rays to the horizon
    n = 13
    for i in range(-n, n + 1):
        red += ray(PSI_C * abs(i) / (n + 0.5), T0 + 0.16, np.sign(i) or 1)
    # architecture, hole, orbit, body
    black.append(disc(np.zeros(2), 2.0)); black.append(disc(BODY, BR))
    for i in [BAND, *(0.33 - FILL * np.arange(7))]: black.append(outline(i))
    a0 = np.arctan2(BODY[1], BODY[0]); d = 2 * np.arcsin((BR + 0.05) / 12)
    a = np.linspace(a0 + d, a0 + 2 * np.pi - d, 700); c = 6 * np.column_stack([np.cos(a), np.sin(a)])
    black += clip(c, tower(c, BAND))
    return {"layers": [("light that escapes", GOLD, gold), ("light that falls in", CRIMSON, red), ("matter", BLACK, black)],
            "bounds": (-X, Y0, X, Y1)}
