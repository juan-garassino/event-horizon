"""The Fray, round 1, line fable. Direction A, "Column and Coil" (BAUHAUS), drawn at pen resolution.

World = millimetres on the sheet. x, y of the orbital plane at S mm per M, height = rain time T at PM mm per M.
Two kinds of line, nothing else:
  strands  worldlines of the stream, L = 4 + dL: one log ladder of |dL| (1e-1 .. 1e-4), 185 values on each
           sign, each released a fixed step after the one before. Every 8th is one pen spacing from the next
           inside the rope; the seven between lie under the same ink and are drawn only from where the fray
           has opened 0.46 mm of paper for them. The dL = 0 hair holds the slot between the colours.
  rings    the horizon r = 2 at one moment T (far half of the cylinder).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import numpy as np
from scipy.spatial import cKDTree
from physics import strand, ladder, hair
from forms import Camera, HiddenLine
from lens import BLACK, RED

W, H = 267.0, 180.0
P = dict(S=7.5, elev=26.0, PM=0.80, NP=24, lo=1e-4, hi=1e-1, cx=100.0, T_bot=178.0, gap=0.60, az=120.0,
         r0=60.0, ring=1.0, sub=8, thin=0.46)


def runs(mask):
    idx = np.flatnonzero(np.diff(np.r_[0, mask.astype(int), 0]))
    return list(zip(idx[::2], idx[1::2]))


def plen(q):
    return float(np.hypot(*np.diff(q, axis=0).T).sum())


def clean(mask, pts, min_show=3.0, min_gap=1.2):
    """Close hidden gaps shorter than min_gap mm, then drop shown runs shorter than min_show mm."""
    m = mask.copy()
    for a, b in runs(~m):
        if 0 < a and b < len(m) and plen(pts[max(a - 1, 0):b + 1]) < min_gap:
            m[a:b] = True
    for a, b in runs(m):
        if plen(pts[a:b]) < min_show:
            m[a:b] = False
    return m


def build(**kw):
    p = {**P, **kw}
    S, PM, cx, T_bot = p["S"], p["PM"], p["cx"], p["T_bot"]
    e = np.radians(p["elev"]); kz = PM / np.cos(e); a0 = np.radians(p["az"])
    cam = Camera(azim=0.0, elev=p["elev"])
    off = np.array([cx, 0.0])
    put = lambda r, ph, T: np.column_stack([S * r * np.cos(ph + a0), S * r * np.sin(ph + a0), kz * (T - T_bot)])

    def scr(w):                                   # page point and depth as one orthonormal triple
        s, d = cam.project(w)
        return s + off, d

    # The stream: one log ladder of |dL|, (NP - 1) * sub + 1 values on each sign, released lam * dT after the
    # first. Every sub-th strand (the "coarse" ones) is one pen spacing from the next in the band; the others
    # lie between them, under the same ink, until the fray opens room for them.
    NP, sub = p["NP"], p["sub"]; dT = p["gap"] / PM
    nf = (NP - 1) * sub + 1
    d = ladder(nf, p["lo"], p["hi"]); dLs = np.r_[d, -d[::-1]]
    lam = np.r_[np.arange(nf) / sub, NP + 1 + np.arange(nf) / sub]      # slot NP is the hair
    st_all = [strand(x, r0=p["r0"], r_out=p["r0"], step=0.03) for x in dLs]
    W_all = [put(s.r, s.phi, s.T + l * dT) for s, l in zip(st_all, lam)]
    coarse = [j for j in range(2 * nf) if (j % nf) % sub == 0]
    st = [st_all[j] for j in coarse]; W3 = [W_all[j] for j in coarse]
    n = len(st)

    # ---- the hair: dL = 0, released between the two colours; closed form in, then the circle for ever
    rr = 4 + np.geomspace(p["r0"] - 4, 0.002, 500)
    ph_h, T_h = hair(rr, r0=p["r0"])
    T_hoff = NP * dT
    ph_c = ph_h[-1] + np.arange(0.01, 40, 0.01)
    hair3 = np.vstack([put(rr, ph_h, T_h + T_hoff),
                       put(np.full_like(ph_c, 4.0), ph_c, T_h[-1] + 8 * (ph_c - ph_h[-1]) + T_hoff)])
    dh = np.r_[0, np.cumsum(np.linalg.norm(np.diff(hair3, axis=0), axis=1))]
    tq = np.arange(0, dh[-1], 0.22)
    hair3 = np.column_stack([np.interp(tq, dh, hair3[:, k]) for k in range(3)])
    hair3 = hair3[hair3[:, 2] < kz * (H / PM + 40)]

    # ---- where each strand is still part of the closed band: until it is 0.9 mm (in space) from its
    #      neighbour on the side of the colour boundary
    inband = []
    for i in range(n):
        nb = W3[i + 1] if i < NP - 1 else (W3[i - 1] if i > NP else hair3)
        dist = cKDTree(nb).query(W3[i])[0]
        far = np.flatnonzero(dist > 0.9)
        k = far[0] if len(far) else len(dist)
        inband.append(k)

    # ---- depth buffers. A: the band alone (tests the rings). B: band and far wall (tests everything else).
    bnd = (-cx, 0.0, W - cx, H)
    rows = []
    hw = np.array([0, 0, 0.5 * p["gap"] / np.cos(e) + 0.05])
    for i in range(n):
        w = W3[i][:inband[i]:2]
        if len(w) > 2:
            rows += [np.stack([w - hw, w + hw], 1), np.full((1, 2, 3), np.nan)]
    w = hair3[hair3[:, 2] < W3[NP - 1][inband[NP - 1] - 1, 2]][::2]           # the hair holds its own slot in the band
    rows += [np.stack([w - hw, w + hw], 1), np.full((1, 2, 3), np.nan)]
    strips = np.concatenate(rows, 0)
    hlA = HiddenLine(cam, bnd, res=1600); hlA.add_surface(strips)
    hlB = HiddenLine(cam, bnd, res=1600)
    th = np.linspace(-np.pi / 2, np.pi / 2, 241)
    Tz = np.linspace(T_bot - 60, T_bot + H / PM + 60, 260)
    wall = np.stack([np.column_stack([-2 * S * np.cos(th), 2 * S * np.sin(th), np.full_like(th, kz * (T - T_bot))]) for T in Tz], 0)
    hlB.add_surface(wall); hlB.z = np.minimum(hlB.z, hlA.z)

    def shown(hl, w, eps):
        s, dep = cam.project(w); px, py = hl._pix(s)
        ins = (px >= 0) & (px <= hl.nx - 1) & (py >= 0) & (py <= hl.ny - 1)
        ix, iy = np.rint(np.where(ins, px, 0)).astype(int), np.rint(np.where(ins, py, 0)).astype(int)
        return ins & (dep <= hl.z[iy, ix] + eps)

    # ---- strands: hidden-line test, then pen resolution: a strand is drawn only where it is at least
    #      `thin` mm on the page from ink already down (the band seen edge on, folds of the fan, the fine
    #      strands inside the band). Coarse strands first, from the colour boundary outward, then each finer level.
    res = 0.04; gx, gy = int(W / res) + 2, int(H / res) + 2
    ink = np.zeros((gx, gy), bool)
    rad = int(np.ceil(p["thin"] / res)); oo = np.arange(-rad, rad + 1)
    ox, oy = [a.ravel() for a in np.meshgrid(oo, oo, indexing="ij")]
    disc = (ox ** 2 + oy ** 2) * res ** 2 <= p["thin"] ** 2; ox, oy = ox[disc], oy[disc]

    def cell(pg):
        return np.rint(pg[:, 0] / res).astype(int), np.rint(pg[:, 1] / res).astype(int)

    def stamp(pg):
        ix, iy = cell(pg); ok = (ix >= 0) & (ix < gx) & (iy >= 0) & (iy < gy)
        X = (ix[ok][:, None] + ox[None]).clip(0, gx - 1); Y = (iy[ok][:, None] + oy[None]).clip(0, gy - 1)
        ink[X, Y] = True

    def free(pg):
        ix, iy = cell(pg); ok = (ix >= 0) & (ix < gx) & (iy >= 0) & (iy < gy)
        f = np.ones(len(pg), bool); f[ok] = ~ink[ix[ok], iy[ok]]
        return f

    def level(j):
        k = (j % nf) % sub; lv = 0; q = sub
        while k % q: q //= 2; lv += 1
        return lv
    edge = lambda j: abs(lam[j] - NP)
    order = sorted(range(2 * nf), key=lambda j: (level(j), edge(j)))
    stamp(scr(hair3)[0])
    blk, red = [], []
    for j in order:
        w = W_all[j]; pg = scr(w)[0]
        m = shown(hlB, w, 2.5)
        ms = p["min_show"] if level(j) == 0 else (p["min_show_fine"] if st_all[j].fate == "escape" else 10.0)
        m &= clean(free(pg), pg, min_show=ms, min_gap=3.2)       # crossings run through
        m = clean(m, pg, min_show=ms)
        stamp(pg[m])
        (blk if st_all[j].fate == "escape" else red).extend(pg[a:b] for a, b in runs(m))

    # ---- hair
    pg = scr(hair3)[0]; m = clean(shown(hlB, hair3, 2.5), pg)
    hairs = [pg[a:b] for a, b in runs(m)]

    # ---- column: far half, one ring per moment
    col = []
    t = np.linspace(-np.pi / 2, np.pi / 2, 181)
    lim = np.arcsin(1 - 0.3 / (2 * S)); t = t[np.abs(t) <= lim]
    for k, y in enumerate(np.arange(-2 * S * np.sin(e) + 0.5, H + 1, p["ring"])):
        w = np.column_stack([-2 * S * np.cos(t), 2 * S * np.sin(t), np.full_like(t, y / np.cos(e))])
        wd = np.column_stack([np.interp(np.linspace(0, 1, 400), np.linspace(0, 1, len(t)), w[:, j]) for j in range(3)])
        pg = scr(wd)[0]
        m = shown(hlA, wd, 1.0) & clean(free(pg), pg, min_show=5.0, min_gap=3.2)   # a ring gives way to a strand lying along it
        m = clean(m, pg)
        col += [pg[a:b][::(-1 if k % 2 else 1)] for a, b in runs(m)]

    return dict(col=col, blk=blk, red=red, hair=hairs)


P["min_show"] = 8.0; P["min_show_fine"] = 30.0


def piece():
    g = build()
    return {"layers": [("horizon rings", BLACK, g["col"]),
                       ("escape", BLACK, g["blk"] + g["hair"]), ("plunge", RED, g["red"])],
            "bounds": (0.0, 0.0, W, H)}
