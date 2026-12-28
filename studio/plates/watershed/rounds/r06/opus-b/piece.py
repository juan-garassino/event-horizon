"""LIGHT STANDS STILL, round 6 (opus-b). Two flashes a hair apart, one just outside the horizon, one just inside.
The page is space seen from above; height is time. Black: rays of the outer flash that escape. Red: the inner flash,
its wavefronts tick after tick, shrinking onto r = 0. The bare paper between them holds the horizon. See NOTES.md."""
import sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from scipy.interpolate import PchipInterpolator
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree
from contourpy import contour_generator
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lens import *
from light import shoot, escape_aim

W, H, PX = 267.0, 180.0, 0.06
P = dict(rb=2.035, rr=1.985,                       # where the two flashes go off (M)
         elev=63.0, azim=20.0, kT=0.35, k=38.3, ox=94.7, oy=-6.0,      # the view of r04 drafts/v1
         T1=34.0, Te=17.5,                         # rays: length, and the time at which mu is even along their wavefront
         d0=0.64, g=0.18, dmax=1.25, knot=2.5, stiff=60.0, L=7.5, hide0=0.19,   # line pitch near the lamp, its growth with spreading; opening length of a new line
         sr=1.0, gr=0.45, Lr=4.5, hr=0.2, order="halves")                                # red: pitch of the fronts where they face us


def view(c):
    a, e, k = np.radians(c["azim"]), np.radians(c["elev"]), c["k"]
    return lambda x, y, T: ((x * np.cos(a) - y * np.sin(a)) * k + c["ox"], ((x * np.sin(a) + y * np.cos(a)) * np.sin(e) + T * c["kT"] * np.cos(e)) * k + c["oy"])


def runs_of(v):
    f = np.flatnonzero(np.diff(np.r_[0, v.astype(int), 0])); return list(zip(f[::2], f[1::2]))


def arc(q): return np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]


def at_steps(q, h, *more):
    s = arc(q); m = np.r_[True, np.diff(s) > 1e-9]; t = np.r_[np.arange(0, s[-1], h), s[-1]]
    return (np.column_stack([np.interp(t, s[m], q[m, i]) for i in (0, 1)]), *[np.interp(t, s[m], z[m]) for z in more])


def frame_cut(q):
    """The pieces of a line inside the sheet, cut exactly on the frame."""
    d = lambda p: np.min([p[:, 0], W - p[:, 0], p[:, 1], H - p[:, 1]], axis=0); v = d(q); out = []
    for a, b in runs_of(v >= 0):
        p = [q[a:b]]
        if a: p.insert(0, (q[a] + (q[a - 1] - q[a]) * v[a] / (v[a] - v[a - 1]))[None])
        if b < len(q): p.append((q[b - 1] + (q[b] - q[b - 1]) * v[b - 1] / (v[b - 1] - v[b]))[None])
        out.append(np.clip(np.vstack(p), 0, [W, H]))
    return out


def tour(st):
    """Drawing order: always on to the nearest free end."""
    st = list(st); E = np.array([[q[0], q[-1]] for q in st]); free = np.ones(len(st), bool); at_, out = np.zeros(2), []
    while free.any():
        d = np.hypot(*np.moveaxis(E - at_, -1, 0)); d[~free] = np.inf; i, e = np.unravel_index(d.argmin(), d.shape); free[i] = False
        out.append(st[i][::-1] if e else st[i]); at_ = out[-1][-1]
    return out


def fronts(c, see):
    """Wavefronts of the inner flash as closed page curves through r = 0."""
    m = 1500; a = np.r_[0, np.geomspace(1e-9, 0.2, m), np.linspace(0.2, np.pi, m)[1:]]; a = np.r_[-a[::-1], a[1:]]
    _, E = shoot(c["rr"], np.zeros(1), np.array([0, 60.0])); life = E[0]; Tf = np.linspace(0, life, 900)
    probe = np.r_[0, np.linspace(0.4, life * 0.995, 14)]; a = np.sort(a[a >= 0])
    for _ in range(9):                                              # more aims wherever a front is stretched
        q, _ = shoot(c["rr"], a, probe); g = np.nanmax(np.where(np.isfinite(q[1:, 1:, 0] + q[1:, :-1, 0]), np.hypot(*np.moveaxis(np.diff(q[1:], axis=1), -1, 0)), 0), axis=0)
        e = (np.isfinite(q[1:, 1:, 0]) != np.isfinite(q[1:, :-1, 0])).any(0); j = np.flatnonzero((g > 0.012) | e); a = np.sort(np.r_[a, (a[j] + a[j + 1]) / 2])
    a = np.r_[-a[:0:-1], a]; Q, _ = shoot(c["rr"], a, Tf); out = []
    for T, q in zip(Tf[1:], Q[1:]):
        bad = ~np.isfinite(q[:, 0]); up, dn = np.flatnonzero(bad & (a > 0)), np.flatnonzero(bad & (a < 0))
        q = q[(dn[-1] + 1 if len(dn) else 0):(up[0] if len(up) else len(q))]
        if len(q) < 3: continue
        q = np.vstack([[0, 0], q, [0, 0]]) if len(up) else np.vstack([q, q[:1]])
        out.append((T, np.column_stack(see(q[:, 0], q[:, 1], T))))
    return life, out


def black_sheet(c, see, M=901):
    a = escape_aim(c["rb"]) * (1 - np.geomspace(1, 1e-9, 2500)); q, _ = shoot(c["rb"], a, np.array([0, c["Te"]])); e = []
    d = arc(q[1]); e = np.interp(np.linspace(0, d[-1], M // 2 + 1), d, a)
    al = np.r_[-e[::-1], e[1:]]; T = np.linspace(0, c["T1"], 1700); q, _ = shoot(c["rb"], al, T)
    q[np.cumsum((q[..., 1] * np.sign(al) < -1e-9) & (q[..., 0] < 0), axis=0) > 0] = np.nan          # past the axis behind the hole
    return al, T, *see(q[..., 0], q[..., 1], T[:, None])


def canvas(): im = Image.new("F", (int(W / PX) + 1, int(H / PX) + 1), -1e9); return im, ImageDraw.Draw(im)


def raster(X, Y, T):
    """Latest time (nearest to the eye) of the opaque black sheet over each page point."""
    im, d = canvas(); P = np.stack([X, Y], -1)[::3, ::4] / PX; T = T[::3]
    f = np.isfinite(P).all(-1) & (np.abs(P) < 9000).all(-1); f = f[:-1, :-1] & f[1:, :-1] & f[:-1, 1:] & f[1:, 1:]
    for i, j in zip(*np.nonzero(f)): d.polygon([*map(tuple, (P[i, j], P[i, j + 1], P[i + 1, j + 1], P[i + 1, j]))], fill=float(T[i]))
    return np.asarray(im)


def at(M, X, Y):
    k = np.isfinite(X) & (X > 0) & (X < W) & (Y > 0) & (Y < H); out = np.full(X.shape, -1e9)
    out[k] = M[(Y[k] / PX).round().astype(int), (X[k] / PX).round().astype(int)]; return out


def comb_rays(c, X, Y, V):
    """Lines on the black sheet at an even pitch. Each is a light ray, slid sideways a little so that its neighbours keep the same distance: least
    squares, even gaps against stiffness. Lines come in one at a time (golden-ratio order), never in rows, and leave a neighbour as a tangent.
    Returns the place of each line on the sheet [time, line], the index at which it is born, and its shift in units of the pitch."""
    n, M = X.shape; mu = np.linspace(0, 1, M); x = np.where(np.isfinite(X), X, 0); y = np.where(np.isfinite(X), Y, 0)
    tx, ty = np.gradient(x, axis=0), np.gradient(y, axis=0); s = np.hypot(tx, ty) + 1e-12; gx, gy = np.gradient(x, mu, axis=1), np.gradient(y, mu, axis=1)
    rho = np.abs(gx * ty - gy * tx) / s; S = np.cumsum(s, axis=0); r = np.where(V, rho, np.inf)
    r = np.minimum.accumulate(r[::-1], axis=0)[::-1]                # as open as the line will stay from here on
    for j in range(M):
        k = np.flatnonzero(V[:, j]); r[(k[-1] if len(k) else 0):, j] = r[k[-1], j] if len(k) else np.inf
    bad = ~np.isfinite(r).all(0); r[:, bad] = np.array([np.interp(mu[bad], mu[~bad], row[~bad]) for row in r])
    r = np.exp(gaussian_filter(np.log(np.maximum(r, 1e-3)), (8, 10), mode="nearest"))
    N = r / np.minimum(c["d0"] * np.maximum(r / 60.0, 1) ** c["g"], c["dmax"])                       # lines wanted per unit of mu
    F = np.zeros((n, M)); F[:, 1:] = np.cumsum((N[:, 1:] + N[:, :-1]) / 2, axis=1) / (M - 1)
    # knots in time, about 2.5 mm apart on the page
    Sm = np.median(np.where(np.isfinite(X), S, np.nan)[:, ::20][:, 2:-2], axis=1); Sm = np.where(np.isfinite(Sm), Sm, 1e9); top = min(Sm[Sm < 1e8].max(), 420); kn = np.unique(np.searchsorted(Sm, np.arange(0, top, c["knot"]))); kn = kn[kn < n]
    Fk = F[kn]; q = len(kn); K = int(N.max()) + 1; pos = np.r_[0.0, 1.0, 0.5, (0.5 + 0.6180339887498949 * np.arange(1, K)) % 1]; rank = np.r_[0, 0, 0, np.arange(1, K)]
    o = np.argsort(pos); pos, rank = pos[o], rank[o]; Nk = np.array([np.interp(pos, mu, row) for row in N[kn]]); on = Nk > rank; born = np.where(on.any(0), on.argmax(0), q)
    keep = born < q - 1; pos, born = pos[keep], born[keep]; m = len(pos); home = np.array([np.interp(pos, mu, row) for row in Fk]); S0 = S[kn]
    w = np.clip((np.arange(q)[:, None] - born + 1) * c["knot"] / 12.0, 0, 1); w = np.where(born == 0, 1.0, w * w * (3 - 2 * w))
    row, col, val, rhs_, nr = [], [], [], [], 0
    def add(cols, vals, b):
        nonlocal nr
        for a1, v in zip(cols, vals): row.append(nr); col.append(a1); val.append(v)
        rhs_.append(b); nr += 1
    vid = np.arange(q * m).reshape(q, m)
    for t in range(q):
        here = np.flatnonzero(w[t] > 0); wt = w[t][here]; h_ = home[t]
        for a1 in range(len(here) - 1):
            i, j = here[a1], here[a1 + 1]; g = np.sqrt(min(wt[a1], wt[a1 + 1])); add((vid[t, j], vid[t, i]), (g, -g), g * (1 - h_[j] + h_[i]))
            if wt[a1] < 1 and a1 > 0:                                # the two on either side of a line that is just coming in
                k = here[a1 - 1]; g = np.sqrt(1 - wt[a1]); add((vid[t, j], vid[t, k]), (g, -g), g * (1 - h_[j] + h_[k]))
    lam = np.sqrt(c["stiff"])
    for i in range(m):
        for t in range(max(born[i] - 1, 0) + 1, q - 1): add((vid[t - 1, i], vid[t, i], vid[t + 1, i]), (lam, -2 * lam, lam), 0.0)
    for i in range(m):
        e = 30.0 if i in (0, m - 1) else 0.03
        for t in range(q): add((vid[t, i],), (e,), 0.0)
    A = csr_matrix((val, (row, col)), (nr, q * m)); D = spsolve((A.T @ A).tocsc(), A.T @ np.array(rhs_)).reshape(q, m)
    Zk = home + D; pit = PchipInterpolator(kn, Zk, axis=0)(np.clip(np.arange(n), kn[0], kn[-1])); U = np.array([np.interp(pit[i], F[i], np.arange(M)) for i in range(n)])
    return U, np.where(born == 0, 0, kn[np.maximum(born, 0)]), D


def red_body(c, see, life, R, blk, redm):
    """The fronts of the inner flash, evenly pitched where they face us, hidden by later fronts and by the black lip. Where fronts close up on
    each other or on the edge of their own body they run together as tangents, so ink never stacks and no end hangs loose."""
    pole = np.array(see(0.0, 0.0, life)); g = gaussian_filter((redm > -1e8).astype(float), 3)
    edge = max(contour_generator(z=g).lines(0.5), key=len)[:-1] * PX; edge = gaussian_filter1d(edge, 6, axis=0, mode="wrap"); edge = np.vstack([edge, edge[:1]])
    # the seam: the left limit of the near side, up to where the last light meets r = 0
    pts = np.vstack([q[: np.argmin(np.abs(np.arange(len(q)) - len(q) // 2))] for _, q in R]); rows = np.arange(0, pole[1], 0.15); xm = np.full(len(rows), np.inf)
    k = (pts[:, 1] / 0.15).round().astype(int); g = (k >= 0) & (k < len(rows)); np.minimum.at(xm, k[g], pts[g, 0]); g = np.isfinite(xm)
    seam = np.vstack([np.column_stack([gaussian_filter1d(xm[g], 6, mode="nearest"), rows[g]]), pole]); seam[:, 0] = np.minimum(seam[:, 0], pole[0]); seam = np.vstack([seam[seam[:, 1] < pole[1] - 0.4], pole])
    rails = []
    for q, cl in ((edge, True), (seam, False)):
        p, = at_steps(q, 0.05); v = at(blk, *p.T) < -1e8
        if cl and not v.all(): z = np.flatnonzero(~v)[0]; p, v = np.vstack([p[z:-1], p[:z + 1]]), np.r_[v[z:-1], v[:z + 1]]
        a, b = max(runs_of(v), key=lambda t: t[1] - t[0]); rails.append(p[a:b])
    y = np.array([q[:, 1].min() for _, q in R]); s = np.r_[0, np.cumsum(np.abs(np.diff(y)))]
    idx = np.unique(np.interp(np.arange(s[-1] - 0.3, 0, -c["sr"]), s, np.arange(len(R))).round().astype(int)); ink = list(rails); out = [q[::3] for q in rails]
    order = dict(golden=np.argsort((np.arange(len(idx)) * 0.6180339887498949) % 1), last=np.arange(len(idx)), first=np.arange(len(idx))[::-1],
                 halves=np.argsort([-(k & -k) if k else -999 for k in range(len(idx))], kind="stable"))[c["order"]]
    xs = lambda p: np.interp(p[:, 1], seam[:, 1], seam[:, 0])
    for i in idx[order]:
        t, q = R[i]; p, = at_steps(q, 0.05); v = (t > at(redm, *p.T) - 0.08) & (t > at(blk, *p.T))
        if not v.all(): z = np.flatnonzero(~v)[0]; p = np.vstack([p[z:-1], p[:z + 1]]); v = np.r_[v[z:-1], v[:z + 1]]
        tree = cKDTree(np.vstack(ink)); who = np.repeat(np.arange(len(ink)), [len(z) for z in ink]); dist, near = tree.query(p); new = []
        for a, b in runs_of(v):
            for a1, b1 in runs_of(dist[a:b] > c["gr"]):
                a1, b1 = a + a1, a + b1
                if b1 - a1 < 5.0 / 0.05: continue
                def tail(j, e, st):                                  # from the free run on to the end e of the visible piece, eased onto the line it meets
                    seq = np.arange(j + st, e, st)
                    if not len(seq): return np.empty((0, 2))
                    line = ink[who[near[j]]]; f = line[cKDTree(line).query(p[seq])[1]]; o = p[seq] - f; u = np.clip(np.arange(1, len(seq) + 1) * 0.05 / c["Lr"], 0, 1)
                    o *= (1 - u * u * (3 - 2 * u))[:, None]; z = np.flatnonzero(np.hypot(*o.T) < c["hr"]); n = z[0] + 1 if len(z) else len(seq); return (f + o)[:n]
                z = np.vstack([tail(a1, a - 1, -1)[::-1], p[a1:b1], tail(b1 - 1, b, 1)])
                for _ in (0, 1):                                    # an end that stops just short of a line goes on straight to it
                    u = z[-1] - z[-8]; u /= np.hypot(*u); ray = z[-1] + np.arange(0, 1.2, 0.02)[:, None] * u; k = np.flatnonzero(tree.query(ray)[0] < 0.05)
                    if len(k) and k[0] and tree.query(z[-1])[0] > 0.12: z = np.vstack([z, ray[1:k[0] + 1:4], ray[k[0]:k[0] + 1]])
                    z = z[::-1]
                new.append(z)
        ink += new; out += [z[::3] if len(z) % 3 == 1 else np.vstack([z[::3], z[-1:]]) for z in new]
    return out


def piece(**kw):
    c = dict(P, **kw); see = view(c); on = lambda x, y: (x > 0) & (x < W) & (y > 0) & (y < H)
    al, T, X, Y = black_sheet(c, see); life, R = fronts(c, see); blk = raster(X, Y, T); im, d = canvas()
    for t, q in R: d.polygon([tuple(p) for p in q / PX], fill=float(t))
    redm = np.asarray(im); TT = np.broadcast_to(T[:, None], X.shape)
    U, born, D = comb_rays(c, X, Y, on(X, Y) & (TT > at(blk, X, Y) - 0.6) & (TT > at(redm, X, Y)))
    n, m = U.shape; r = np.arange(n)[:, None]; j = np.clip(U.astype(int), 0, X.shape[1] - 2); f = U - j
    LX, LY = X[r, j] * (1 - f) + X[r, j + 1] * f, Y[r, j] * (1 - f) + Y[r, j + 1] * f; black = []; first = np.zeros(m, int)
    for i in np.argsort(born, kind="stable"):                       # each new line starts in the ink of its nearest neighbour and opens over L mm
        b0 = born[i]
        if b0 == 0: continue
        side = []
        for st in (-1, 1):
            k = i + st
            while 0 < k < m - 1 and born[k] > b0: k += st
            if 0 < k < m - 1 and born[k] <= b0: side.append((np.hypot(LX[b0, i] - LX[b0, k], LY[b0, i] - LY[b0, k]), k))
        if not side: first[i] = b0; continue
        side = [z for z in side if np.isfinite(z[0])]
        if not side: first[i] = b0; continue
        k = min(side)[1]; q = np.column_stack([LX[b0:, i], LY[b0:, i]]); s = arc(np.nan_to_num(q, nan=1e6)); L = min(c["L"], max(born[i] and 0.35 * np.nansum(np.hypot(np.diff(LX[:b0, i]), np.diff(LY[:b0, i]))), 2.0))
        u = np.clip(s / L, 0, 1); u = u * u * (3 - 2 * u); LX[b0:, i] = LX[b0:, k] + (LX[b0:, i] - LX[b0:, k]) * u; LY[b0:, i] = LY[b0:, k] + (LY[b0:, i] - LY[b0:, k]) * u
        z = np.flatnonzero(np.hypot(LX[b0:, i] - LX[b0:, k], LY[b0:, i] - LY[b0:, k]) > c["hide0"]); first[i] = b0 + (z[0] if len(z) else n)
    for i in range(m):
        ok = np.isfinite(LX[:, i]) & (LX[:, i] > -9) & (LX[:, i] < W + 9) & (LY[:, i] > -9) & (LY[:, i] < H + 9); ok[:first[i]] = False
        for a, b in runs_of(ok):
            if b - a < 3: continue
            p, t = at_steps(np.column_stack([LX[a:b, i], LY[a:b, i]]), 0.05, T[a:b]); v = (t > at(blk, *p.T) - 0.6) & (t > at(redm, *p.T))
            black += [g for a1, b1 in runs_of(v) if b1 - a1 > 40 for g in frame_cut(p[a1:b1:3]) if arc(g)[-1] > (7 if first[i] else 2)]
    red = red_body(c, see, life, R, blk, redm)
    print("lines", m, "life", life, "largest shift (pitches)", np.abs(D).max(), "strokes", len(black), len(red))
    return {"layers": [("light that leaves", BLACK, tour(black)), ("light that ends", RED, tour(red))], "bounds": (0, 0, W, H)}
