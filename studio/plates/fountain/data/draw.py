"""Drawing helpers for the fountain plate (page geometry only, no physics)."""
import numpy as np
from scipy.spatial import cKDTree


def frame(cx, cy, s):
    """bounds for lens.finish that put the world origin (centre of the horizon oval) at page (cx, cy) mm, y down, s mm per M."""
    return ((15 - cx) / s, (cy - 195) / s, (282 - cx) / s, (cy - 15) / s)


def resample(P, step=0.02):
    """Even spacing along a 3D curve (world units). Do this BEFORE the visibility test."""
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    t = np.linspace(0, d[-1], max(int(d[-1] / step), 3))
    return np.column_stack([np.interp(t, d, P[:, j]) for j in range(P.shape[1])])


def page_runs(P, cam, bounds, visible, sign, pad=0.2):
    """3D curve -> list of 2D pieces that are on the page and not hidden (visible = physics.visible)."""
    q = cam.project(P)[0]; k = (q[:, 0] > bounds[0] - pad) & (q[:, 0] < bounds[2] + pad) & (q[:, 1] > bounds[1] - pad) & (q[:, 1] < bounds[3] + pad)
    if k.any(): k[k] = visible(P[k], cam, sign)
    i = np.flatnonzero(np.diff(np.r_[0, k.astype(int), 0])); return [q[a:b] for a, b in zip(i[::2], i[1::2]) if b - a > 1]


def release(pieces, gap, start):
    """Lamp glare. pieces: 2D ray pieces in octave_order; gap and start in the same units. A piece that begins at the lamp
    (within gap of `start`) is trimmed to begin where it first gets farther than gap from every ray drawn before it.
    Only this first run is trimmed: crossings and the rest of the ray are never cut."""
    out, tree_pts, tree = [], [], None
    for q in pieces:
        if tree is not None and np.hypot(*(q[0] - start)) < gap:
            far = tree.query(q, distance_upper_bound=gap)[0] >= gap
            if not far.any(): continue
            q = q[int(np.argmax(far)):]
        if len(q) < 2: continue
        out.append(q); tree_pts.append(q); tree = cKDTree(np.vstack(tree_pts))
    return out


def collar_keep(k, r, dt, mm_per_M, gap=0.55):
    """Wavefront number k (t = k dt) near the horizon. There every front sinks as z = sqrt(8(r-2)) ~ exp(-t/4), so neighbours
    lie z (1 - exp(-dt/4)) apart: infinitely many below any pen width. True where front k may still be drawn: once that
    spacing falls under gap, only every 2nd front goes on, then every 4th, ... mm_per_M = page scale times cos(elev)."""
    z = np.sqrt(8 * np.clip(r - 2, 1e-15, None)); room = z * (1 - np.exp(-dt / 4)) * mm_per_M
    m = np.ceil(np.log2(np.maximum(gap / room, 1))).astype(int)
    return (k % (2 ** np.minimum(m, 40))) == 0
