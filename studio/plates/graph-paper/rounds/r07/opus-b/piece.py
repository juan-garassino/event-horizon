"""Lensed graph paper, round 7, line opus-b: "cubic space".

SPACE as a scaffold: solid square beams along every ruling of a cubic lattice (X, Y, Z = Schwarzschild
quasi-Cartesian coordinates, M = 1), seen by a static observer at finite radius RO, through true light.

Mapping. A point at radius r, at angle gamma from the observer (measured at the hole), is reached by the ray
that leaves the observer at local angle theta from the hole's direction, where theta solves the photon orbit
    u'' = 3u^2 - u,  u(0) = 1/RO,  u'(0) = sqrt(1 - 2/RO) / (RO tan theta),  u(gamma) = 1/r   (gamma <= pi)
and is drawn at F tan(theta) from the hole's centre (pinhole camera; RO finite, so perspective is real).
Occlusion. For every drawn point its own bent ray is integrated from the eye (x'' = -3 h^2 x / r^5, the same
orbit in Cartesian form); the point is dropped only if that ray meets a beam first.
The horizon. Rays inside the shadow end on r = 2. Its surface is ruled with circles of latitude, drawn where
those rays arrive (front and back at once, out to the image of the point
straight behind the hole, where every circle has closed; the repeats beyond it are not drawn).
"""
import numpy as np
from lens import split, BLACK, RED

EYE = (10.5, 4.0, -16.5)             # observer in lattice coordinates (x right, y up, z depth), M
L, HW = 7.0, 0.4                     # lattice cell and beam half-width, M
KMIN, KMAX = 0, 1                    # cross walls at depth KMIN*L .. KMAX*L (depth beams run on to the frame)
F = 150.0                            # mm: focal length
HOLE = (176.0, 98.0)                 # page position of the hole
SIDE, TOP, FRONT = 5, 1, 0           # ruled lines per face: side faces dark, top/bottom middle, front bare
NLAT = 44                            # latitude rulings on the horizon
MERGE = 0.47                         # mm: where a face turns edge-on, its ruling runs into its edge (one pen line)
STEP = 0.7                           # mm between occlusion samples (cuts are then refined)
RO = float(np.linalg.norm(EYE)); F0 = np.sqrt(1 - 2 / RO)
BC = 3 * np.sqrt(3)

N = np.array(EYE) / RO                # hole -> observer
RIGHT = np.cross([0, 1, 0], -N); RIGHT /= np.linalg.norm(RIGHT)
UP = np.cross(-N, RIGHT)
WIN = (15 - HOLE[0], HOLE[1] - 195, 282 - HOLE[0], HOLE[1] - 15)         # mm, hole at origin
THC = np.arcsin(BC * F0 / RO)                                            # shadow edge


class Eye:
    """theta(gamma, r) for the observer at RO, by integrating a fan of rays and inverting."""
    def __init__(self, npsi=900):
        th = np.unique(np.r_[np.geomspace(1e-5, 3.1, 5000), np.linspace(1e-3, 3.1, 3000),
                             THC + np.geomspace(1e-8, .1, 500), THC - np.geomspace(1e-8, .1, 500)])
        self.psi = np.linspace(0, np.pi, npsi + 1); sub = 4; h = self.psi[1] / sub
        u = np.full(len(th), 1 / RO); v = F0 / (RO * np.tan(th)); U = [u.copy()]
        f = lambda u: 3 * u * u - u
        dead = np.zeros(len(th), bool); lost = dead.copy()
        with np.errstate(all="ignore"):
            for _ in range(npsi):
                for _ in range(sub):
                    k1, l1 = v, f(u); k2, l2 = v + h/2*l1, f(u + h/2*k1)
                    k3, l3 = v + h/2*l2, f(u + h/2*k2); k4, l4 = v + h*l3, f(u + h*k3)
                    u, v = u + h/6*(k1+2*k2+2*k3+k4), v + h/6*(l1+2*l2+2*l3+l4)
                    dead |= ~(u < 1.0) & ~lost; u = np.where(dead, 1.0, u); v = np.where(dead, 0, v)
                    lost |= u < -.5; u = np.where(lost, -.5, u); v = np.where(lost, 0, v)
                U.append(u.copy())
        self.th, self.U = th, np.array(U)

    def theta(self, gam, r):
        x = gam / self.psi[1]; i = np.clip(x.astype(int), 0, len(self.psi) - 2); w = x - i; u = 1 / r
        out = np.empty(len(gam))
        def row(k, uu):
            k = max(k, 1); return np.interp(-uu, -self.U[k], self.th) / self.psi[k]
        order = np.argsort(i); cuts = np.flatnonzero(np.diff(i[order])) + 1
        for g in np.split(order, cuts):
            if len(g): out[g] = (row(i[g[0]], u[g]) * (1 - w[g]) + row(i[g[0]] + 1, u[g]) * w[g]) * gam[g]
        return out

    def image(self, P):
        """lattice points -> page mm (hole at origin); NaN at or inside the horizon, or behind the lens"""
        r = np.linalg.norm(P, axis=1); ok = r >= 2 - 1e-9; rr = np.maximum(r, 2.0)
        x, y, c = P @ RIGHT, P @ UP, P @ N; rho = np.hypot(x, y)
        th = self.theta(np.arctan2(rho, c), rr); ok &= th < 1.25
        m = F * np.tan(np.minimum(th, 1.3)) / np.maximum(rho, 1e-12)
        q = np.column_stack([m * x, m * y]); q[~ok] = np.nan
        return q


def solid(P, s=0.97):
    """inside a beam (shrunk by s, so a point ON a beam is not hidden by its own surface)"""
    d = np.abs(P - L * np.round(P / L)) < HW * s
    z = P[:, 2]; wall = (z > KMIN * L - HW * s) & (z < KMAX * L + HW * s)
    return (d[:, 0] & d[:, 1] & (z < KMAX * L + HW * s)) | (d[:, 2] & wall & (d[:, 0] | d[:, 1]))


def launch(q):
    th = np.arctan(np.hypot(*q.T) / F); ph = np.arctan2(q[:, 1], q[:, 0])
    side = np.cos(ph)[:, None] * RIGHT + np.sin(ph)[:, None] * UP
    v = -F0 * np.cos(th)[:, None] * N + np.sin(th)[:, None] * side
    return np.tile(RO * N, (len(q), 1)), v, (RO * np.sin(th)) ** 2


def visible(q, T, nrm=None, tol=0.08):
    """march the ray of each page point q from the eye to its target T; False if a beam is met first.
    nrm (n x 2 x 3): outward normals of the faces the point lies on; it shows only if the arriving ray
    faces one of them.
    Also returns the closest approach to T: the independent check of the lens map."""
    n = len(q); vis = ~solid(T); x, v, h2 = launch(q); act = np.arange(n); best = np.full(n, 1e9); V = v.copy()
    acc = lambda x, h2: -3 * h2[:, None] * x / (np.einsum("ij,ij->i", x, x) ** 2.5)[:, None]
    A = acc(x, h2)
    for k in range(1500):
        r = np.sqrt(np.einsum("ij,ij->i", x, x)); dt = np.minimum(.1, .035 * r)[:, None]
        v = v + dt / 2 * A; x = x + dt * v; A = acc(x, h2); v = v + dt / 2 * A
        w = x - T[act]; dist = np.sqrt(np.einsum("ij,ij->i", w, w)); best[act] = np.minimum(best[act], dist)
        done = (dist < tol) | (np.einsum("ij,ij->i", x, x) < 4.0)
        V[act[done]] = v[done]
        hit = (solid(x) | solid(x - dt / 3 * v) | solid(x - 2 * dt / 3 * v)) & ~done; vis[act[hit]] = False
        go = ~(done | hit)
        if not go.any(): break
        x, v, A, h2, act = x[go], v[go], A[go], h2[go], act[go]
    if nrm is not None: vis &= (np.einsum("nkj,nj->nk", nrm, V) < 0).any(1)
    return vis, best


def onpage(q, pad=0.0):
    return (q[:, 0] >= WIN[0]-pad) & (q[:, 0] <= WIN[2]+pad) & (q[:, 1] >= WIN[1]-pad) & (q[:, 1] <= WIN[3]+pad)


def beams():
    """3D polylines on the beams: 4 edges and the face rulings, one per lattice line"""
    out = []
    lines = [(s, t) for s in (-HW, HW) for t in (-HW, HW)]
    def rows(nf): return [HW * (2 * (k + 1) / (nf + 1) - 1) for k in range(nf)]
    # offsets (first cross axis, second cross axis); only faces that turn to the eye somewhere matter, so both signs
    face = {0: [(s, t) for s in (-HW, HW) for t in rows(SIDE)], 1: [(t, s) for s in (-HW, HW) for t in rows(TOP)]}
    t = np.arange(-120, 120, .05)
    def normals(ax, o, da, db):
        n = np.zeros((2, 3))
        if abs(da) == HW: n[0, o[0]] = np.sign(da)
        if abs(db) == HW: n[1, o[1]] = np.sign(db)
        return n
    for ax in range(3):
        o = [k for k in range(3) if k != ax]
        rng = [range(-13, 14) if k < 2 else range(KMIN, KMAX + 1) for k in o]
        # which cross axis is x (side faces), y (top faces), z (front)
        off = list(lines)
        for n_ax, nf in ((0, SIDE), (1, TOP), (2, FRONT)):
            if n_ax not in o: continue
            p = o.index(n_ax)
            for s in (-HW, HW):
                for w in rows(nf): off.append((s, w) if p == 0 else (w, s))
        for i in rng[0]:
            for j in rng[1]:
                for (da, db) in off:
                    P = np.empty((len(t), 3)); P[:, ax] = t; P[:, o[0]] = i * L + da; P[:, o[1]] = j * L + db
                    if ax == 2: P = P[t <= KMAX * L + HW]
                    nn = normals(ax, o, da, db)
                    rr = (P[0, o[0]]**2 + P[0, o[1]]**2)
                    if rr < 4:                                   # falls in: exact end points on r = 2
                        z = np.sqrt(4 - rr) * (1 + 1e-10); A = P[P[:, ax] < -z]; B = P[P[:, ax] > z]
                        ea, eb = P[0].copy(), P[0].copy(); ea[ax], eb[ax] = -z, z
                        out += [(np.vstack([A, ea]), nn), (np.vstack([eb, B]), nn)]
                    else: out.append((P, nn))
    return out


def resample(q, P, step):
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
    n = max(int(d[-1] / step), 2); s = np.linspace(0, d[-1], n + 1)
    return np.column_stack([np.interp(s, d, P[:, k]) for k in range(3)])


def show(eye, curves, normals, to_page):
    """cut (target curves) by occlusion; ends refined by bisection to about 0.02 mm"""
    T = np.vstack(curves); cid = np.repeat(np.arange(len(curves)), [len(c) for c in curves])
    q = to_page(T); NR = np.array(normals)[cid]; vis, best = visible(q, T, NR)
    print("samples", len(T), "ray misses target: median %.3f, 99%% %.3f M" % (np.median(best[vis]), np.quantile(best[vis], .99)), flush=True)
    j = np.flatnonzero((vis[1:] != vis[:-1]) & (cid[1:] == cid[:-1]))
    A = np.where(vis[j][:, None], T[j], T[j + 1]); B = np.where(vis[j][:, None], T[j + 1], T[j])
    for _ in range(5):
        M = (A + B) / 2; vm = visible(to_page(M), M, NR[j])[0]
        A = np.where(vm[:, None], M, A); B = np.where(vm[:, None], B, M)
    E = dict(zip(j, to_page(A))); out = []; cur = []
    isedge = np.abs(NR).sum(2).all(1)                       # on two faces: a beam's edge; else a face ruling
    for i in range(len(T)):
        if vis[i]: cur.append(q[i])
        last = i == len(T) - 1 or cid[i + 1] != cid[i]
        if i in E and not last:
            if vis[i]: cur.append(E[i]); out.append((isedge[i], np.array(cur))); cur = []
            else: cur = [E[i]]
        if last:
            if len(cur) > 1: out.append((isedge[i], np.array(cur)))
            cur = []
    return [c for k, c in out if k] + [c for k, c in out if not k]      # edges first


def horizon_rulings():
    """circles of latitude of r = 2 (about the lattice's upright axis) as page curves, the image of the point
    straight behind the hole (a circle), and the map page -> where that ray lands"""
    import contourpy
    th = THC * (1 - np.r_[np.linspace(1, .02, 500), np.geomspace(.019, 1e-5, 200)])
    u = np.full(len(th), 1 / RO); v = F0 / (RO * np.tan(np.maximum(th, 1e-9))); psi = np.zeros(len(th)); land = np.zeros(len(th))
    live = np.ones(len(th), bool); f = lambda u: 3 * u * u - u; h = 5e-4
    for k in range(40000):
        k1, l1 = v, f(u); um = u + h/2*k1; k2, l2 = v + h/2*l1, f(um)
        un, vn = u + h*k2, v + h*l2
        cr = live & (un >= .5); land[cr] = k*h + h * ((.5 - u[cr]) / (un[cr] - u[cr])); live &= ~cr
        if not live.any(): break
        u, v = np.where(live, un, .5), np.where(live, vn, 0)
    rad = F * np.tan(th); g = np.linspace(-rad[-1], rad[-1], 1100); X, Y = np.meshgrid(g, g); R = np.hypot(X, Y)
    G = lambda q: np.interp(np.hypot(*q.T), rad, land)
    def where(q):
        ph = np.arctan2(q[:, 1], q[:, 0]); gm = G(q)
        return 2 * (np.cos(gm)[:, None] * N + np.sin(gm)[:, None] * (np.cos(ph)[:, None]*RIGHT + np.sin(ph)[:, None]*UP))
    Q = np.column_stack([X.ravel(), Y.ravel()]); lat = np.degrees(np.arcsin(np.clip(where(Q)[:, 1] / 2, -1, 1))).reshape(X.shape)
    rim = F * np.tan(np.interp(RIMPSI, land, th)); lat[R > rim * 1.02] = np.nan
    gen = contourpy.contour_generator(X, Y, lat); out = []
    for lv in (np.arange(NLAT) + .5) / NLAT * 180 - 90:
        for c in gen.lines(lv):
            out += split(c, np.hypot(*c.T) <= rim)
    t = np.linspace(0, 2*np.pi, 721); edge = rim * np.column_stack([np.cos(t), np.sin(t)])
    print("shadow radius mm", F * np.tan(THC), "ruled to", rim, "psi=pi at", F*np.tan(np.interp(np.pi, land, th)))
    return out, edge, where


def merge(strokes, least):
    """One pen line where two lines come closer than MERGE: a face ruling stops where it has run into its edge.
    What is left of a cut line, and slivers seen through gaps, must be `least` mm long to be worth a pen drop."""
    from lens import densify, runs
    from scipy.spatial import cKDTree
    out, cells = [], {}
    for q in strokes:
        p = densify(q, .25)
        p = p[onpage(p)] if onpage(p).any() else p[:0]
        if len(p) * .25 < least: continue
        key = np.floor(p / 2).astype(int); close = np.zeros(len(p), bool)
        for k in set(map(tuple, key)):
            near = [c for a in (-1, 0, 1) for b in (-1, 0, 1) for c in cells.get((k[0] + a, k[1] + b), ())]
            if near:
                m = (key == k).all(1); close[m] = cKDTree(np.vstack(near)).query(p[m])[0] < MERGE
        keep = np.ones(len(p), bool)
        for a, b in runs(close):
            if (b - a) * .25 > 2: keep[a:b] = False
        for a, b in runs(keep):
            if (b - a) * .25 >= least:
                out.append(p[a:b])
                for k in set(map(tuple, key[a:b])): cells.setdefault(k, []).append(p[a:b][(key[a:b] == k).all(1)])
    return out


RIMPSI = np.pi          # the point straight behind the hole: every latitude circle is complete inside it


def piece():
    eye = Eye(); curves, normals = [], []
    for P, nn in beams():
        P = P[(P @ N) < RO + 8]
        if len(P) < 2: continue
        r = np.linalg.norm(P[::20], axis=1)
        q0 = eye.image(P[::20]); near = np.flatnonzero(onpage(np.nan_to_num(q0, nan=1e6), 40))
        if not len(near): continue
        P = P[max(near[0] - 2, 0) * 20:(near[-1] + 3) * 20]; q = eye.image(P)
        ok = np.isfinite(q).all(1) & onpage(np.nan_to_num(q, nan=1e6), 1.5)
        idx = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
        for s, f in zip(idx[::2], idx[1::2]):
            s, f = max(s - 1, 0), min(f + 1, len(P))         # one sample beyond the frame, so the frame does the cut
            if not np.isfinite(q[s]).all(): s += 1
            if not np.isfinite(q[f - 1]).all(): f -= 1
            if f - s > 2: curves.append(resample(q[s:f], P[s:f], STEP)); normals.append(nn)
    # exact horizon ends survive resampling because each piece keeps its end samples
    black = show(eye, curves, normals, eye.image)
    lat, edge, where = horizon_rulings()
    red = []
    for c in [edge] + lat:
        d = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]
        if d[-1] < 1: continue
        s = np.linspace(0, d[-1], max(int(d[-1] / .5), 3)); p = np.column_stack([np.interp(s, d, c[:, k]) for k in (0, 1)])
        vis, _ = visible(p, where(p)); red += split(p, vis)
    return {"layers": [("beams of space", BLACK, merge(black, 4.0)), ("the horizon", RED, merge(red, 2.0))], "bounds": WIN}
