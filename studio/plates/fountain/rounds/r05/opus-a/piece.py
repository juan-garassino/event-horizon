"""FOUNTAIN r05, line opus-a: "Poured", finished. The nest of light of r03/fable, cut open, carried through the horizon to r = 0.

Every stroke is a piece of one light ray, or the outline where a shell of rays turns edge-on. What changed since r04:
- line placement by one law (flow.py), so rays split off and merge evenly: no rows of loose tips;
- the hollows between the shells are closed just outside r = 2 (`packs`), so every line inside the hole goes on from a line outside it;
- behind the hole the light that came round the right lies whole over the light that came round the left, and runs on to r = 0.
"""
import os
import sys
from pathlib import Path

import numpy as np
from matplotlib.path import Path as MPath
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nest import *          # noqa: F401,F403
from through import many    # noqa: E402
from flow import FIB, MM, Ink, evenly, fit, golden, on_sheet, plen, runs     # noqa: E402
from lens import BLACK, RED, BLUE      # noqa: E402
from draw import frame      # noqa: E402

E = lambda k, v: float(os.environ.get("FT_" + k, v))
C_OUT, C_IN, C_RED = E("COUT", 0.95), E("CIN", 0.57), E("CRED", 0.78)    # mm: mean room per line, outside, deep inside, red
NFAN, NSTREAM, NSHELL, NPACK = int(E("NFAN", 233)), int(E("NSTREAM", 987)), int(E("NSHELL", 987)), int(E("NPACK", 144))
CLOSE = E("CLOSE", 0.46)                       # mm: no ray joins nearer than this to another line
TIP = E("TIP", 0.41)                           # mm: a ray is followed back (or on) until it is this close to the ray it splits from or merges with
REACH, RREACH = E("REACH", 5), E("RREACH", 3)  # mm: ... but not farther than this: captured light, escaping light
WIDE = E("WIDE", 0.84)                         # second pass: a ray is added where the nearest ink is farther than this share of the room
SHADE = E("SHADE", 0.20)                       # mm less room per line on what lies far behind the cut: deeper = darker
DEEP = E("DEEP", 0.40)                         # units of R (horizon 0.5): between r = 2 and this no line begins
INSIDE = {"black": BLACK, "blue": BLUE}[os.environ.get("FT_INSIDE", "blue")]
STEP = escape_angle() / 6                      # shells: equal steps of launch angle, 6 inside the escape cone
KS = range(6, 12)                              # the captured shells that are drawn as shells; from number 11 on the cut face is solid
AT = lambda k: (k + 0.5) * STEP
LIP = {("L", 7): 125, ("L", 8): 135, ("L", 9): 142, ("L", 10): 147, ("R", 8): 45, ("R", 9): 38, ("R", 10): 33}   # azimuth of the last ray of each wall
PX = 0.2                                       # mm per pixel of the visibility map
SIGN = {"R": 1, "L": -1}


def shell_map(nest):
    """For each spot of the page: the shell seen there and how far behind the cut plane it lies."""
    f = CACHE / "map6.npz"
    if f.exists(): z = np.load(f); return z["K"], z["D"]
    gx, gy = np.meshgrid(np.arange(14, 283, PX) + PX / 2, np.arange(14, 196, PX) + PX / 2); X0 = on_cut(np.stack([gx, gy], -1)).reshape(-1, 3)
    cell = lambda X: np.floor(nest.psi(X) / STEP - 0.5).astype(int)
    c0 = cell(X0); K = np.full(len(X0), -99); D = np.full(len(X0), np.inf); live = np.arange(len(X0)); s = np.r_[0, np.geomspace(1.5e-3, 400, 300)]
    for a, b in zip(s[:-1], s[1:]):
        h = cell(X0[live] + b * FWD) != c0[live]; i = live[h]
        if len(i):
            lo, hi = np.full(len(i), a), np.full(len(i), b)
            for _ in range(10):
                m = (lo + hi) / 2; same = cell(X0[i] + m[:, None] * FWD) == c0[i]; lo, hi = np.where(same, m, lo), np.where(same, hi, m)
            K[i] = np.maximum(c0[i], cell(X0[i] + hi[:, None] * FWD)); D[i] = hi
        live = live[~h]
    K, D = K.reshape(gx.shape).astype(np.int16), D.reshape(gx.shape).astype(np.float32); np.savez_compressed(f, K=K, D=D); return K, D


def room(q, q2, d):
    """Page distance (mm) from q to the neighbour curve q2, per unit of the family parameter (the two are d apart)."""
    _, j = cKDTree(q2).query(q); t = np.gradient(q, axis=0); t /= np.maximum(np.hypot(*t.T), 1e-9)[:, None]; v = q2[j] - q
    return np.abs(v[:, 0] * t[:, 1] - v[:, 1] * t[:, 0]) / d


def plane_rays(psis, side):
    """Rays in the plane of the cut, on the page: list of dicts q (mm), R, phi, w (room per radian of launch angle)."""
    psis = np.atleast_1d(np.asarray(psis, float)); d = 1e-3; s = SIGN[side]; A, B = many(psis), many(psis - d); out = []
    for (F, X), (F2, X2) in zip(A, B):
        R, R2 = np.exp(X) / 2, np.exp(X2) / 2; pg = lambda F, R: page(np.column_stack([s * R * np.sin(F), 0 * F, R * np.cos(F)]))
        k = np.flatnonzero(R > 6); k = k[0] + 1 if len(k) and R[0] < 6 else len(R); k2 = np.flatnonzero(R2 > 7); k2 = k2[0] + 1 if len(k2) else len(R2)
        q, R, F = evenly(pg(F[:k], R[:k]), R[:k], F[:k]); q2 = evenly(pg(F2[:k2], R2[:k2]))[0]; out.append(dict(q=q, R=R, phi=F, w=room(q, q2, d)))
    return out


def shell_profile(k):
    F, X = many([AT(k)])[0]; j = np.searchsorted(F, np.pi)
    if j < len(F): X = np.r_[X[:j], np.interp(np.pi, F, X)]; F = np.r_[F[:j], np.pi]
    R = np.exp(X) / 2; j = np.flatnonzero(R > 8); j = j[0] if len(j) else len(R); F, R = F[:j], R[:j]
    a, z = R * np.sin(F), R * np.cos(F); s = np.r_[0, np.cumsum(np.hypot(np.diff(a), np.diff(z)))]; t = np.linspace(0, s[-1], int(s[-1] * S / 0.1)); return np.interp(t, s, a), np.interp(t, s, z)


FLAT = lambda D: np.column_stack([S * (D @ RIGHT), -S * (D @ UP)])


def shell_ray(prof, chi):
    """One ray on a shell, at azimuth chi: page curve, space curve, signed room (mm per radian of azimuth, 0 where the shell is edge-on)."""
    a, z = prof; c, s = np.cos(chi), np.sin(chi); P = np.column_stack([a * c, a * s, z]); q = page(P)
    q, x, y, zz = evenly(q, P[:, 0], P[:, 1], P[:, 2]); P = np.column_stack([x, y, zz]); T = np.gradient(q, axis=0); C = FLAT(np.column_stack([-y, x, 0 * x]))
    return q, P, (T[:, 0] * C[:, 1] - T[:, 1] * C[:, 0]) / np.maximum(np.hypot(*T.T), 1e-9)


def folds(prof, n=1400):
    """Where a shell turns edge-on to the eye (its room changes sign): [(page curve, space curve, unit normal towards the shell)]."""
    prev, chains = [], []
    for c in np.linspace(0, np.pi, n + 2)[1:-1]:
        q, P, w = shell_ray(prof, c); now = []
        for i in np.flatnonzero(w[:-1] * w[1:] < 0):
            t = w[i] / (w[i] - w[i + 1]); pt = (q[i] + t * (q[i + 1] - q[i]), P[i] + t * (P[i + 1] - P[i]), (q[max(i - 15, 0)] + q[min(i + 16, len(q) - 1)]) / 2)
            best = min(prev, key=lambda ch: np.hypot(*(ch[-1][0] - pt[0])), default=None)
            if best is not None and np.hypot(*(best[-1][0] - pt[0])) < 5 and all(best is not o for o in now): best.append(pt); now.append(best)
            else: ch = [pt]; chains.append(ch); now.append(ch)
        prev = now
    res = []
    for ch in chains:
        if len(ch) < 8: continue
        q, P, m = (np.array([p[j] for p in ch]) for j in range(3)); keep = np.r_[True, np.hypot(*np.diff(q, axis=0).T) > 1e-3]; q, P, m = q[keep], P[keep], m[keep]
        q, mx, my, x, y, z = evenly(q, m[:, 0], m[:, 1], *P.T); d = np.gradient(q, axis=0); nrm = np.column_stack([-d[:, 1], d[:, 0]]) / np.maximum(np.hypot(*d.T), 1e-9)[:, None]
        res.append((q, np.column_stack([x, y, z]), nrm * np.sign(((np.column_stack([mx, my]) - q) * nrm).sum(1))[:, None]))
    return res


def piece():
    nest = Nest(); K, D = shell_map(nest); B = frame(CX, CY, S); esc = escape_angle(); ink = Ink(); lay = {"out": [], "in": [], "red": []}; tips = [[-9.0, -9.0]]
    gx, gy = np.meshgrid(np.arange(14, 283, PX) + PX / 2, np.arange(14, 196, PX) + PX / 2); grid = np.column_stack([gx.ravel(), gy.ravel()]); X0 = on_cut(grid)
    raster = lambda poly: MPath(poly).contains_points(grid).reshape(gx.shape)
    look = lambda M, q: M[np.clip(((q[:, 1] - 14) / PX).astype(int), 0, M.shape[0] - 1), np.clip(((q[:, 0] - 14) / PX).astype(int), 0, M.shape[1] - 1)]

    def draw(q, R, pen=None):
        ink.add(q)
        if pen == "red": lay["red"].append(q); return
        i = R < 0.5
        for name, side in (("in", i), ("out", ~i)):                       # the pen changes on r = 2 and nowhere else
            for a, b in runs(side):
                if plen(q[a:b]) > 0.8: lay[name].append(q[max(a - 1, 0):b + 1] if name == "in" else q[a:b])

    def law(R): t = np.clip((0.80 - R) / 0.45, 0, 1); return C_OUT + (C_IN - C_OUT) * t * t * (3 - 2 * t)     # no step at r = 2

    lamp = page([[0, 0, np.exp(x_of_r(R0)) / 2]])[0]

    def place(q, R, w, share, vis, pen=None, least=9.0, close=CLOSE, deep=0.0):
        """Draw the parts of ray q where the family leaves it its room. share: parameter range / number of rays already in."""
        c = (np.full(len(q), C_RED) if pen == "red" else law(R)) - SHADE * np.clip(deep, 0, 1) + 0.9 * np.exp(-((q - lamp) ** 2).sum(1) / 50)
        for u, v in runs(vis):
            if v - u < 6: continue
            g = ink.gap(q[u:v]); ok = g >= WIDE * c[u:v] if share is None else (np.abs(w[u:v]) * share >= c[u:v]) & (g >= (0.40 if pen == "red" else close))
            for a, z in runs(ok):
                a += u; z += u; long = (z - a) * MM
                rch = RREACH if pen == "red" else REACH; a0, a = a, branch(q, a, u, -1, rch)
                if R[a] < 0.5 and pen != "red" and not at_frame(q[a]) and ink.gap(q[a:a + 1])[0] > 0.15:      # no line begins at or just inside r = 2:
                    back = np.arange(a0, u - 1, -1); far = np.flatnonzero(R[back] > 0.53); free = ink.gap(q[back]) >= 0.40
                    if len(far) and free[:far[0]].all(): a = branch(q, back[far[0]], u, -1, 16)                             # it is carried back until it stands outside,
                    elif R[a0] > DEEP: a = u + int(np.argmax(R[u:v] < DEEP)); a = max(a, a0)         # or it splits off deeper in, where the rays spread apart
                    if long - (a - a0) * MM < least: continue
                    if a >= z - 5: continue
                z = branch(q, z - 1, v - 1, 1, rch) + 1; e = ink.gap(q[[a, z - 1]])
                tied = int(a - u < 6 or e[0] < 0.2) + int(v - z < 6 or e[1] < 0.2)
                T = np.array(tips); skip = False
                for end, i0, i1, loose in ((0, a, min(a + 5, z - 1), a > u), (1, z - 1, max(z - 6, a), z < v)):          # two loose ends never face each other: it would look like one broken line
                    if not loose or pen == "red" or z - a < 8: continue
                    d = q[i0] - q[i1]; d = d / max(np.hypot(*d), 1e-9); t = T - q[i0]; ahead, side = t @ d, np.abs(t @ [-d[1], d[0]])
                    if ((ahead > -1.0) & (ahead < 3.0) & (side < 0.42)).any():
                        if long < 30: skip = True
                        elif end: z -= 7
                        else: a += 7
                if skip: continue
                if pen == "red" and z < v: continue
                if long < (2.4 if tied == 2 else least): continue
                draw(q[a:z], R[a:z], pen); tips.extend(t for t, free in ((q[a], a > u), (q[z - 1], z < v)) if free)

    def join(q, i, end, d, reach=2.7):
        """Carry a ray on from sample i towards `end`: until it touches the line it leaves or meets, at most `reach` mm."""
        n = min(int(reach / MM), abs(end - i))
        if not n: return i
        j = i + d * np.arange(n + 1); g = ink.gap(q[j]); hit = np.flatnonzero(g < 0.12); return int(j[hit[0]] if len(hit) else j[-1])

    def branch(q, i, end, d, reach):
        """Carry a ray on until the pen can hardly tell it from its neighbour (TIP); if it meets a line of another family there, right up to it."""
        n = min(int(reach / MM), abs(end - i))
        if not n: return i
        j = i + d * np.arange(n + 1); g = ink.gap(q[j]); hit = np.flatnonzero(g < TIP)
        if not len(hit): return int(j[-1]) if n == abs(end - i) or g[-1] < 0.6 else join(q, i, end, d)
        h = hit[0]; near = g[h:h + 7]; m = np.flatnonzero(near < 0.2)
        if not len(m): return int(j[h])
        m = m[0]
        while m + 1 < len(near) and near[m + 1] < near[m]: m += 1
        return int(j[h + m])

    # 1. the light in front: rays that came round the right, whole, over the axis behind the hole and on to r = 0
    edge = {(s, k): plane_rays(AT(k), s)[0] for s in "RL" for k in KS}
    over = edge["R", 6]; j = over["phi"] > np.pi; lap = np.vstack([page([[0, 0, 0]]), over["q"][j]]); FRONT = raster(lap)
    for s, k in [(s, k) for k in (6, 11, 9, 8, 10, 7) for s in "RL"]:             # 6 and 11 from the lamp itself, the others from where the pen can tell them apart
        e = edge[s, k]; on = on_sheet(e["q"]) & ((s == "R") | (e["phi"] < np.pi) & ~look(FRONT, e["q"]))
        for u, v in runs(on)[:2 if s == "R" else 1]:
            r = runs((ink.gap(e["q"][u:v]) >= 0.46) | (k in (6, 11)) & (e["R"][u:v] > 0.5)); a, z = max(r, key=lambda r: r[1] - r[0]); draw(e["q"][u + a:u + z], e["R"][u + a:u + z])
    # 2. packs: just outside r = 2 the hollow between two shells ends at one ray of its wall; from there on the cut face is solid
    prof = {k: shell_profile(k) for k in KS}; SOLID = FRONT.copy(); r1 = nest.psi(X0).reshape(gx.shape); SOLID |= r1 >= AT(11); SOLID |= r1 <= AT(6)

    def seen(k, q, P, tol=0.2):
        on = on_sheet(q); i = np.flatnonzero(on); d = P[i, 1] / FWD[1]; ok = np.zeros(len(i), bool)
        for a, b in ((0, 0), (PX, 0), (-PX, 0), (0, PX), (0, -PX)):
            p = q[i] + [a, b]; ok |= (look(K, p) == k) & (np.abs(look(D, p) - d) < 0.03 + tol * d)
        on[i] = ok & (P[i, 1] > -1e-9); return on

    ps = np.linspace(AT(6), AT(8), 60)[1:-1]; back = plane_rays(ps, "R"); re = [reentry(r) for r in back]; last = max(p for p, u in zip(ps, re) if u is not None); th = np.arctan2(X0[:, 0], X0[:, 2]).reshape(gx.shape)
    SOLID |= (r1 > AT(6)) & (r1 < last) & (th > 0) & (np.linalg.norm(X0, axis=1).reshape(gx.shape) < 0.5); FAMS = []; order = golden(NPACK * 1); n = FIB[FIB.index(NPACK) + 1]; order = golden(n)
    FAMS.append([(r, (last - AT(6)) / i, reentry(r)) for i, r in enumerate(plane_rays([AT(6) + (last - AT(6)) * j / n for j in order], "R"), 1)])
    for r, share, vis in FAMS[0]:
        if vis is not None: place(r["q"], r["R"], r["w"], share, vis, least=4)
    left = [(r, reentry(r)) for r in plane_rays([AT(6) + STEP * j / n for j in order], "L")]
    packs = {}
    for (s, k), chi in LIP.items():
        q, P, w = shell_ray(prof[k], np.radians(chi)); on = seen(k, q, P); inr = np.linalg.norm(on_cut(q), axis=1); e = edge[s, k]; ends = cKDTree(e["q"])
        a, z = min((r for r in runs(on) if r[1] - r[0] > 15 and inr[r[0]:r[1]].min() > 0.51), key=lambda r: ends.query(q[r[1] - 1])[0]); lip = q[a:z]; draw(lip, np.ones(len(lip)))
        top = nest.psi(on_cut(lip[:1]))[0]; p = plane_rays(top, s)[0]; cut = cKDTree(p["q"]).query(lip[0])[1]; far = e["phi"] < np.pi if s == "L" else e["phi"] < 9; far &= np.arange(len(far)) >= ends.query(lip[-1])[1]
        pf = p["phi"] < np.pi if s == "L" else p["phi"] < 9; body = np.vstack([p["q"][cut:][pf[cut:]], e["q"][far][::-1], lip[::-1]]); packs[s, k] = (top, p, cut, lip); SOLID |= raster(body)
    for (s, k), (top, p, cut, lip) in packs.items():
        def one(r, i, bound=False):
            start = cKDTree(r["q"]).query(lip)[0]; j = cKDTree(r["q"]).query(lip[int(start.argmin())])[1]; vis = on_sheet(r["q"]) & (np.arange(len(r["q"])) >= j)
            if s == "L": vis &= (r["phi"] < np.pi) & ~look(FRONT, r["q"])
            place(r["q"], r["R"], r["w"], 1e9 if bound else (top - AT(k)) / i, vis, least=4)
        one(p, 1, True); order = golden(NPACK)
        for i, r in enumerate(plane_rays([AT(k) + (top - AT(k)) * n / NPACK for n in order], s), 1): one(r, i)
    if os.environ.get("FT_DEBUG"): np.save(CACHE / "solid.npy", SOLID)
    if os.environ.get("FT_STAGE") == "packs": return out(lay, B)
    # 3. the stream: light launched downward, solid in the plane of the cut, from the right edge through straight-in to the left edge
    half = np.pi - AT(11); order = golden(NSTREAM); ang = {n: half * (1 - 2 * n / NSTREAM) for n in order}; psi = {}            # > 0 right, < 0 left; 0 = straight in
    for s in "RL":
        ns = [n for n in order if (ang[n] > 0) == (s == "R")]; rs = plane_rays([np.pi - abs(ang[n]) for n in ns], s)
        for n, r in zip(ns, rs): psi[n] = (s, r)
    R = np.exp(np.linspace(x_of_r(R0), XS, 900)) / 2; q, R = evenly(page(np.column_stack([0 * R, 0 * R, R])), R); draw(q, R)          # straight in
    again = []
    for i, n in enumerate(order, 1):
        s, r = psi[n]; vis = on_sheet(r["q"])
        if s == "L": vis &= (r["phi"] < np.pi) & ~look(FRONT, r["q"])
        place(r["q"], r["R"], r["w"], 2 * half / i, vis, least=8); again.append((r["q"], r["R"], r["w"], vis))
    fine = [half / NSTREAM * m for m in (1, .5, 1.5, .25, .75, .125, .375, .0625, .1875, .03, .09, .015, .045)]                     # beside the ray that goes straight in the rays part most: finer steps
    for s in "RL":
        for r in plane_rays([np.pi - a for a in fine], s): again.append((r["q"], r["R"], r["w"], on_sheet(r["q"]) & (r["phi"] < np.pi)))
    for q, R, w, vis in again: place(q, R, w, None, vis, least=3)
    # 4. the fan: light that escapes, and the last light that does not
    order = golden(NFAN); ang = [AT(6) * (2 * n / NFAN - 1) for n in order]; rs = {}
    for s in "RL":
        ii = [i for i, a in enumerate(ang) if (a > 0) == (s == "R")]
        for i, r in zip(ii, plane_rays([max(abs(ang[i]), 1e-4) for i in ii], s)): rs[i] = r
    for i, a in enumerate(ang):
        r = rs[i]; on = on_sheet(r["q"]); u, v = runs(on)[0]; vis = np.zeros(len(on), bool); vis[u:v] = True
        place(r["q"], r["R"], r["w"], 2 * AT(6) / (i + 1), vis, "red" if abs(a) < esc else None)
    # 5. the shells behind the cut: their outlines where they turn edge-on, then their rays
    order = golden(NSHELL)
    for k in KS:
        for q, P, side in folds(prof[k]):                                  # where the shell turns edge-on: the line its rays touch
            p = q + 0.3 * side; vis = on_sheet(q) & (look(K, p) == k) & (np.abs(look(D, p) - P[:, 1] / FWD[1]) < 0.12 + 0.3 * P[:, 1]) & ~look(SOLID, q - 0.5 * side); g = ink.gap(q)
            for a, b in runs(bridge(vis & (g > 0.40), 8)):
                if (b - a) * MM > 8: a, b = join(q, a, 0, -1, 1.0), join(q, b - 1, len(q) - 1, 1, 1.0) + 1; draw(q[a:b], np.linalg.norm(P[a:b], axis=1))
    for k in KS:
        again = []
        for i, n in enumerate(order, 1):
            q, P, w = shell_ray(prof[k], np.pi * n / NSHELL); vis = bridge(seen(k, q, P) & ~look(SOLID, q), 5); args = (q, np.linalg.norm(P, axis=1), w, vis, P[:, 1] / 0.7)
            place(*args[:3], np.pi / i, vis, deep=args[4]); again.append(args)
        for q, R, w, vis, deep in again: place(q, R, w, None, vis, deep=deep)
    for i, (r, vis) in enumerate(left, 1):
        if vis is not None: place(r["q"], r["R"], r["w"], STEP / i, vis & (r["phi"] < np.pi) & ~look(FRONT, r["q"]), least=3)
    return out(lay, B)


def reentry(r):
    """The part of a ray that comes back onto the sheet from below, already inside r = 2."""
    rs = runs(on_sheet(r["q"])); u, v = rs[-1]
    if len(rs) < 2 or r["R"][u] >= 0.5: return None
    m = np.zeros(len(r["q"]), bool); m[u:v] = True; return m


def at_frame(p): return min(p[0] - 15, 282 - p[0], p[1] - 15, 195 - p[1]) < 0.5


def bridge(ok, n):
    ok = ok.copy()
    for a, b in runs(~ok):
        if b - a <= n and a > 0 and b < len(ok): ok[a:b] = True
    return ok


def out(lay, B):
    w = lambda qs: [np.column_stack([(q[:, 0] - CX) / S, (CY - q[:, 1]) / S]) for q in qs]
    return {"layers": [("light that falls in, still outside", BLACK, w(lay["out"])), ("the same light inside the horizon", INSIDE, w(lay["in"])),
                       ("light that escapes", RED, w(lay["red"]))], "bounds": B}
