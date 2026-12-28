"""FOUNTAIN r03, Art Deco. The mouth seen from below with the camera rolled: the great arc of falling light sweeps down the diagonal.
One honest fan of N equal steps, never topped up: the red pales because light truly thins."""
import sys
from pathlib import Path
sys.path[:0] = [str(Path(__file__).resolve().parents[3] / "data"), str(Path(__file__).resolve().parents[6] / "studio" / "kit")]
import numpy as np
from scipy.spatial import cKDTree
from lens import *
from forms import *
from physics import fan, Light, flamm, visible, R0
from draw import frame

S, CX, CY = 52.0, 92.0, 176.0        # mm per M; page position (mm) of the centre of the horizon oval
LAMP, ELEV, ROLL = -58.0, -67.0, -36.0
N, GAP, NECK, TIGHT = 3072, 0.52, 0.40, 16.0  # rays; mm between rays where one may start; mm that is too close; mm of too close allowed
STEP, HALO, STUB, LONE = 0.012, 1.3, 10.0, 14.0   # M; mm of white behind the disc; mm; mm


def camera():
    cam = Camera(-90, ELEV); c, s = np.cos(np.radians(ROLL)), np.sin(np.radians(ROLL))
    cam.right, cam.up = c * cam.right + s * cam.up, c * cam.up - s * cam.right
    return cam


def first_light(L, i):
    """(r, phi, t) of ray i up to the line opposite the lamp, where it meets its mirror twin: the light that gets there first."""
    r, a = L.ray(i, 40); t = L.t[:len(r)]
    far = np.flatnonzero(np.abs(a) >= np.pi)
    if len(far) == 0: return r, a, t
    j = far[0]; w = (np.pi - abs(a[j - 1])) / (abs(a[j]) - abs(a[j - 1])); mix = lambda x: np.r_[x[:j], x[j - 1] + w * (x[j] - x[j - 1])]
    return mix(r), mix(a), mix(t)


def on_page(L, cam, B, lamp):
    """For each ray: list of (page points, time) pieces that are in the frame and not hidden."""
    out, q, t, n = [], [], [], []
    for i in range(len(L.psi)):
        r, a, tt = first_light(L, i); P = flamm(r, a, 1, lamp)
        d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; e = np.linspace(0, d[-1], max(int(d[-1] / STEP), 3))
        q.append(np.column_stack([np.interp(e, d, c) for c in P.T])); t.append(np.interp(e, d, tt)); n.append(len(e))
    P, T = np.vstack(q), np.concatenate(t); p = cam.project(P)[0]; pad = 0.1
    k = (p[:, 0] > B[0] - pad) & (p[:, 0] < B[2] + pad) & (p[:, 1] > B[1] - pad) & (p[:, 1] < B[3] + pad)
    k[k] = visible(P[k], cam, 1)
    for a, b in zip(np.cumsum(n) - n, np.cumsum(n)):
        out.append([(p[a + u:a + v], T[a + u:a + v]) for u, v in runs(k[a:b]) if v - u > 1])
    return out


def gap_to(q, others):
    if not others: return np.full(len(q), 1.0)
    fine = [np.column_stack([np.interp(np.arange(0, len(o) - 1, 0.1), np.arange(len(o)), c) for c in o.T]) for o in others]
    return cKDTree(np.vstack(fine)).query(q, distance_upper_bound=1.0)[0].clip(max=1.0)


def mm(q):
    return np.hypot(*np.diff(q, axis=0).T).mean() * S


def piece():
    cam, B, lamp = camera(), frame(CX, CY, S), np.radians(LAMP)
    L = Light(fan(N), t_max=60); V = on_page(L, cam, B, lamp)
    circle = flamm(np.full(3000, 2.0), np.linspace(0, 2 * np.pi, 3000), 1); rim = cKDTree(cam.project(circle)[0])
    kept = {}
    for i in range(N):
        m = i & -i if i else N // 2                      # the coarsest fan (every 2^m-th ray) that contains ray i
        near = [] if m >= N // 16 else [q for q, _ in V[(i - m) % N] + V[(i + m) % N]]
        for q, t in V[i]:
            d = gap_to(q, near) * S
            wide = np.flatnonzero(d >= GAP)
            if not len(wide): continue
            j = wide[0]
            if (d[j:] < NECK).sum() * mm(q) > TIGHT: continue      # would run too long on top of its neighbours: left out WHOLE
            q = q[j:]
            if L.escapes[i]:                             # red passes BEHIND the horizon disc: an even sliver of white before it
                off = rim.query(q)[0] * S < HALO
                if off.any(): q = q[:int(np.argmax(off))]
            if len(q) > 2 and np.hypot(*np.diff(q, axis=0).T).sum() * S >= STUB: kept.setdefault(i, []).append((m, j, q))
    # A late starter must sit in a smooth scallop edge: its start lies within LONE mm of the start of the next ray of its octave.
    late = {i: (m, q[0]) for i, v in kept.items() for m, j, q in v if j}
    lone = {i for i, (m, p) in late.items() if m < N // 32 and
            min([np.hypot(*(p - late[k][1])) * S for k in ((i - 2 * m) % N, (i + 2 * m) % N) if k in late], default=99) > LONE}
    draw = lambda esc: [q for i, v in kept.items() if L.escapes[i] == esc for _, j, q in v if not (j and i in lone)]
    black, red = draw(False), draw(True)
    oval = cam.project(circle)[0]
    return {"layers": [("light that falls back", BLACK, [oval] + black), ("light that escapes", RED, red)], "bounds": B}
