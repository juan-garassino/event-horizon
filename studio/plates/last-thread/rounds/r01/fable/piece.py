"""THREAD, round 1, line fable, Direction A pushed: "Nine Pipes, lit".

Nine moments of the inside of a Schwarzschild hole (equal 20 degree steps of the light's turn), each
the exact flat cylinder that space is at that moment (physics.tube), the same comoving section on
every one, one scale. They rest on one floor and stand back in depth by proper time, so they crowd
at the back. Black = space (hoops: one comoving position; generators: one direction round the tube).
Red = the part of space that light from the top generator, sent both ways round at the horizon, has
reached: |phi - phi0| <= eta. It never passes half way; the bottom generator stays black to the end.
"""
import sys
from pathlib import Path
import numpy as np
from lens import *      # noqa: F401,F403  (BLACK, RED, runs)
from forms import *     # noqa: F401,F403  (Camera, text)

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import physics as ph    # noqa: E402

AZ, EL = -72.0, 19.0            # camera: sees the near (+x) mouths, depth goes right and up
DEPTH = 6.2                     # M of depth per unit of proper time (brief)
T_FAR, T_NEAR = -3.75, 0.25     # the comoving section, the same on every tube
S_MM = 28.5                     # mm per M
ANCHOR = (0.085, 0.04)          # where the drum's floor point under its near rim sits (fractions of the frame)
P_PEN = 0.58                    # mm: closest hoop pitch the pen is allowed
N0 = 48                         # hoops per unit of comoving t once the pen no longer limits
TAPER = 0.56                    # mm: a hoop is drawn only where its own lattice is at least this open
TONE = 1.95                     # lines per mm, hoops plus generators, at the crest
GEN_STEP = 2.5                  # degrees: the generator lattice, counted from the top generator
G_OPEN = 1.25                   # mm: generators join the tone only where the hoops are at least this open
TITLE = True


def piece():
    sl = ph.slices(9, by="eta")
    R, ST, ETA, TAU = sl["r"], sl["stretch"], sl["eta"], sl["tau"]
    Y = DEPTH * (TAU - TAU[0])
    cam = Camera(AZ, EL)
    A = np.column_stack([cam.right, cam.up])                     # world (.., 3) @ A -> screen (.., 2)
    v = -cam.fwd
    phi_face = np.arctan2(v[2], v[1]); phi0 = phi_face - np.pi / 2    # top silhouette generator = the light's source
    M = A[1:3].T                                                 # columns: screen images of world y and z
    Minv = np.linalg.inv(M)
    ax = A[0]; f = float(np.hypot(*ax)); axh = ax / f

    Wd, Hd = 267.0 / S_MM, 180.0 / S_MM
    x0, y0 = -ANCHOR[0] * Wd, -ANCHOR[1] * Hd
    bounds = (x0, y0, x0 + Wd, y0 + Hd)
    pad = 0.15

    def world(k, t, u):
        ph_ = phi0 + u
        p = ph.tube(R[k], t, ph_)
        return p + np.array([0.0, Y[k], R[k]])

    def centre(k, t):
        return np.array([ST[k] * t, Y[k], R[k]]) @ A

    def in_ell(k, t, p, shrink=1.0):
        w = (p - centre(k, t)) @ Minv.T
        return (w ** 2).sum(1) < (R[k] * shrink) ** 2

    def opaque(k, p):
        """True where tube k hides what is behind it: the hull of its two rims, minus the see-through lens."""
        cn, cf = centre(k, T_NEAR), centre(k, T_FAR)
        en, ef = in_ell(k, T_NEAR, p), in_ell(k, T_FAR, p)
        wl = R[k] * (M @ np.array([np.cos(phi0), np.sin(phi0)]))
        ab = np.linalg.solve(np.column_stack([cn - cf, wl]), (p - cf).T).T
        para = (ab[:, 0] >= 0) & (ab[:, 0] <= 1) & (np.abs(ab[:, 1]) <= 1)
        return (en | ef | para) & ~(en & ef)

    black, red = [], []

    def flush(k, items):
        """items: (screen pts, mask, lit incl. the front, lit strictly). Clip by the tubes in front, split by pen."""
        if not items: return
        P = np.vstack([it[0] for it in items]); m = np.concatenate([it[1] for it in items])
        m &= (P[:, 0] > bounds[0] - pad) & (P[:, 0] < bounds[2] + pad) & (P[:, 1] > bounds[1] - pad) & (P[:, 1] < bounds[3] + pad)
        for j in range(k):
            if not m.any(): break
            idx = np.flatnonzero(m); m[idx[opaque(j, P[idx])]] = False
        o = 0
        for n, (p, _, lit, lits) in enumerate(items):
            mm = m[o:o + len(p)]; o += len(p)
            for store, sel in ((red, mm & lit), (black, mm & ~lits)):
                for a, b in runs(sel):
                    if b - a > 1: store.append(p[a:b][::-1] if n % 2 else p[a:b])

    for k in range(8):
        r, s, eta = R[k], ST[k], ETA[k]
        # ---- hoops -------------------------------------------------------------------------------
        N = int(min(N0, 4 * np.floor(S_MM * f * s / (4 * P_PEN))))
        pitch = S_MM * f * s / N                                   # mm on paper between neighbouring hoops
        du = np.radians(min([d for d in (0.5, 1.0, 2.0, 5.0) if r * S_MM * np.radians(d) <= 0.45] or [0.5], key=lambda d: -d))
        nu = int(round(np.pi / du))
        uf = np.linspace(0, np.pi, nu + 1); ub = -uf[::-1]         # front half, back half (seen only through the mouth)
        ia = int(round(eta / du))
        items = []
        j0, j1 = int(round(T_FAR * N)), int(round(T_NEAR * N))
        for half, u in (("front", uf), ("back", ub)):
            ring = np.stack([np.zeros_like(u), r * np.cos(phi0 + u), r + r * np.sin(phi0 + u)], 1) @ A   # hoop about x = 0, y = 0
            tang = np.stack([-np.sin(phi0 + u), np.cos(phi0 + u)], 1) @ M.T
            sin_t = np.abs(axh[0] * tang[:, 1] - axh[1] * tang[:, 0]) / np.hypot(*tang.T)
            lit = np.abs(u) <= eta + 1e-9; lits = np.abs(u) < eta - 1e-9
            for j in range(j1, j0 - 1, -1):
                c = np.array([s * j / N, Y[k], 0.0]) @ A
                if c[0] < bounds[0] - r - pad or c[0] > bounds[2] + r + pad: continue
                p = ring + c
                rim = j in (j0, j1)
                level = 30 if rim or j == 0 else (j & -j).bit_length() - 1
                m = np.ones(len(u), bool) if rim else pitch * min(2 ** level, j - j0, j1 - j) * sin_t >= TAPER   # open to its lattice and to the rims
                if half == "back" and j != j1:
                    m &= in_ell(k, T_NEAR, p, 0.9995)
                if m.any(): items.append((p, m, lit, lits))
        flush(k, items)
        # ---- generators --------------------------------------------------------------------------
        gmin = max(1.1, 1.0 / max(TONE - 1.0 / pitch, 1e-3))
        ng = int(round(180 / GEN_STEP))
        ui = np.radians(GEN_STEP) * np.arange(ng + 1)
        off = (np.stack([np.cos(phi0 + ui), np.sin(phi0 + ui)], 1) @ M.T) * r * S_MM
        q = off[:, 1] * axh[0] - off[:, 0] * axh[1]                 # mm, signed distance of each generator from the axis on paper
        front = int(round(np.degrees(eta) / GEN_STEP))
        keep = [0, ng]
        if pitch >= G_OPEN and min(abs(q[front] - q[0]), abs(q[front] - q[ng])) >= 0.5: keep.append(front)
        order = sorted(range(1, ng), key=lambda i: -((i & -i).bit_length()))
        for i in (order if pitch >= G_OPEN else []):       # under dense hoops a generator would be stacked ink: limbs and front only
            if i not in keep and min(abs(q[i] - q[j]) for j in keep) >= gmin: keep.append(i)
        tt = np.linspace(T_FAR, T_NEAR, int(max(4 * s * f * S_MM / 0.4, 8)) + 1)
        items = []
        for sign in (1, -1):
            for i in sorted(keep):
                if sign < 0 and i in (0, ng): continue
                u = sign * ui[i]
                p = world(k, tt, u) @ A
                m = np.ones(len(tt), bool)
                if sign < 0: m &= in_ell(k, T_NEAR, p, 0.9995)
                isl = abs(u) <= eta + 1e-9
                items.append((p, m, np.full(len(tt), isl), np.full(len(tt), isl)))
        flush(k, items)

    # ---- the ninth moment: no girth, unlimited length. One line, frame to frame unless a tube stands in front.
    xx = np.linspace(-40, 40, 6001)
    p = np.stack([xx, np.full_like(xx, Y[8]), np.zeros_like(xx)], 1) @ A
    flush(8, [(p, np.ones(len(xx), bool), np.zeros(len(xx), bool), np.zeros(len(xx), bool))])

    layers = [("space", BLACK, black), ("light", RED, red)]
    if TITLE:
        h = 7.0 / S_MM
        layers[0][2].extend(text("THREAD", bounds[2], bounds[1], h, anchor="right"))
    return {"layers": layers, "bounds": bounds}
