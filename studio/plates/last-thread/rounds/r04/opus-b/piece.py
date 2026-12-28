"""THREAD r04 opus-b, "Inside the fold": space ends as a line, seen from inside the light that is closing on it.

The surface is where light has been. At the horizon (eta = 0, r = 2) light leaves one direction phi = 0 of every
place t along the tube and goes round it both ways: phi = +/-eta, r = 1 + cos(eta). On one common scale, with
x = t sqrt(2/r - 1) = t tan(eta/2) the true length along the tube, the light sweeps two curled sheets,
    S(eta, t) = (t tan(eta/2),  r cos(eta),  +/- r sin(eta)),
whose section is the cardioid. The two sheets fold in and meet at one straight line, r = 0: the last moment.
We look along that line from inside the fold, in true perspective. Rulings (straight) are moments, equal steps of
eta; curves are places, equal steps of t. Alternate tiles are black. Red: the light of one place.
"""
import sys
from pathlib import Path
import numpy as np
from lens import *

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
import physics as ph

EYE, AIM, FOV, ROLL = (1.2, .1, .6), (.70, .10, -.12), 80.0, -48.0
DT, ROWS = 0.34, 18                       # tile: comoving length (M); rows of equal eta from horizon to thread
NEARS = 1                                 # the sheet (sense of rotation) next to the viewer
REDK = 2                                  # the place whose light is red
BUDGET = 1440                             # strokes: the longest hatch lines are drawn singly, border to border; the rest there and back


def dark_pitch(j): return np.interp(j, [3, 17], [.99, .69])      # mm: tone ripens with time, darkest beside the last line
def pale_pitch(j): return np.interp(j, [3, 9, 13, 17], [4.6, 3.1, 2.5, 2.3])


RED_PITCH = 0.58
INSET, MINGAP = 0.47, 0.475
W2, H2 = 133.5, 90.0
DE = np.pi / ROWS

eye = np.array(EYE); f = np.array(AIM) - eye; f /= np.linalg.norm(f)
rt = np.cross(f, [0, 0, 1.0]); rt /= np.linalg.norm(rt); up = np.cross(rt, f)
_a = np.radians(ROLL); rt, up = rt * np.cos(_a) + up * np.sin(_a), -rt * np.sin(_a) + up * np.cos(_a)
FL = W2 / np.tan(np.radians(FOV / 2))


def section(e, s):
    r = ph.r_of_eta(e); return r * np.cos(e), s * r * np.sin(e)


def curve3(e, t, s):
    e, t = np.broadcast_arrays(np.asarray(e, float), np.asarray(t, float))
    y, z = section(e, s); return np.stack([t * np.tan(e / 2), y, z], -1)


def proj(P):
    d = P - eye; w = d @ f; w = np.where(w > 1e-3, w, np.nan)
    return np.stack([d @ rt, d @ up], -1) / w[..., None] * FL


def cut(p, q, planes):
    """The part [u0, u1] of the segment p-q inside all half planes n.x + c >= 0."""
    u0, u1 = 0.0, 1.0
    for n, c in planes:
        a, b = p @ n + c, q @ n + c
        if a < 0 and b < 0: return None
        if a < 0: u0 = max(u0, a / (a - b))
        if b < 0: u1 = min(u1, a / (a - b))
    return (u0, u1) if u1 > u0 else None


FRAME = [(np.array(n, float), c) for n, c in (((1, 0), W2), ((-1, 0), W2), ((0, 1), H2), ((0, -1), H2))]


def ruling(e, t0, t1, s):
    """Screen ends of the straight ruling eta = e between two places, cut at the near plane."""
    P = curve3(np.array([e, e]), np.array([t0, t1]), s); w = (P - eye) @ f
    if (w < .02).all(): return None
    for i in (0, 1):
        if w[i] < .02: P[i] = P[1 - i] + (P[i] - P[1 - i]) * (w[1 - i] - .02) / (w[1 - i] - w[i])
    return proj(P)


# --- what of each sheet is seen: the sheets are cylinders over the cardioid, so this is a question in the section alone
_g = np.linspace(-np.pi, np.pi, 4001); _S = np.stack(section(np.abs(_g), np.sign(_g)), -1)
def seen(e, s):
    q = np.stack(section(e, s), -1); o = eye[1:]; out = np.ones(len(e), bool); B = np.diff(_S, axis=0)
    for i, p in enumerate(q):
        d = p - o; A = _S[:-1] - o; den = d[0] * B[:, 1] - d[1] * B[:, 0]; den = np.where(np.abs(den) < 1e-15, 1e-15, den)
        u = (A[:, 0] * B[:, 1] - A[:, 1] * B[:, 0]) / den; v = (A[:, 0] * d[1] - A[:, 1] * d[0]) / den
        out[i] = not ((u > 1e-6) & (u < 1 - 2e-4) & (v >= 0) & (v <= 1)).any()
    return out


EG = np.linspace(0.02, np.pi - 1e-3, 2400)
VIS = {s: seen(EG, s) for s in (1, -1)}
def visible(e, s): return np.interp(e, EG, VIS[s].astype(float)) > .5


_l = proj(np.array([[-40., 0, 0], [0.6, 0, 0]])); _d = _l[1] - _l[0]; _d /= np.hypot(*_d)
TN = np.array([-_d[1], _d[0]]); TC = -(_l[0] @ TN)                      # signed distance to the last line, in mm
def side(s):
    e = EG[VIS[s] & (EG > 1.6)]; q = proj(curve3(e, 0.0, s)); q = q[np.isfinite(q).all(1)]
    return np.sign(np.nanmedian(q @ TN + TC))
SIDE = {s: side(s) for s in (1, -1)}
CLEAR, TOUCH = 3.0, 1.62                               # mm of bare paper beside the last line (its axis to the first hatch)
RIM = {s: FRAME + [(TN * SIDE[s], TC * SIDE[s] - TOUCH)] for s in (1, -1)}
PL = {s: FRAME + [(TN * SIDE[s], TC * SIDE[s] - (CLEAR if s == NEARS else TOUCH))] for s in (1, -1)}


def tile(s, k, j, pitch, lo=0.0):
    """One tile hatched with rulings (moments), there and back in one stroke, INSET inside its borders."""
    e0, e1 = j * DE, min((j + 1) * DE, np.pi - 1e-3); es = np.linspace(e0, e1, 500); es = es[visible(es, s)]
    if len(es) < 5: return []
    segs = []
    for e in es:
        R = ruling(e, k * DT, (k + 1) * DT, s); segs.append(None if R is None else R)
    out, cur, last, flip = [], [], None, False
    def flush():
        nonlocal cur
        if sum(np.hypot(*(b - a)) for a, b, _, _ in cur) > 9.0: out.append(cur)
        cur = []
    edge0 = ruling(e0, k * DT, (k + 1) * DT, s)
    edge1 = ruling(min(e1, np.pi - 2e-3), k * DT, (k + 1) * DT, s)
    def gaps(R, a, b):                                               # distances from a, b to the line R
        d = R[1] - R[0]; L = np.hypot(*d)
        if L < 1e-9: return np.array([9., 9.])
        n = np.array([-d[1], d[0]]) / L; return np.abs(np.array([(a - R[0]) @ n, (b - R[0]) @ n]))
    if edge0 is not None and edge1 is not None and visible(np.array([e0 + 1e-3, e1 - 1e-3]), s).all():      # even fill
        m = [segs[len(segs) // 2]]; c = None if m[0] is None else cut(m[0][0], m[0][1], PL[s])
        if c:
            o = m[0][0] + (m[0][1] - m[0][0]) * np.mean(c)
            tot = gaps(edge0, o, o)[0] + gaps(edge1, o, o)[0]; pitch = max(tot / max(np.floor(tot / pitch), 1), pitch) * .985
    prev = edge0 if visible(np.array([e0 + 1e-3]), s)[0] else None
    for i, R in enumerate(segs):
        if R is None: continue
        p, q = R; L = np.hypot(*(q - p))
        if L < 1.4: continue
        # inset square to the two border curves
        u = (q - p) / L; ins, out_ = [], []
        for t, w in ((k * DT, p), ((k + 1) * DT, q)):
            h = proj(curve3(np.array([es[i] - 2e-3, es[i] + 2e-3]), t, s)); c = h[1] - h[0]
            sn = abs(c[0] * u[1] - c[1] * u[0]) / max(np.hypot(*c), 1e-12); ins.append(INSET / max(sn, .05) if sn == sn else 0); out_.append(ins[-1] if sn < .2 or (s, k) == (-NEARS, REDK) else 0)
        if ins[0] + ins[1] > L - .7: continue
        a, b = p + u * ins[0], q - u * ins[1]; c = cut(a, b, PL[s])
        if c is None: continue
        if s == NEARS and cut(p, q, FRAME) != cut(p, q, PL[s]): continue      # on the near sheet a line is whole or absent
        a, b = a + (b - a) * c[0], a + (b - a) * c[1]
        pf, qf = p + u * out_[0], q - u * out_[1]                             # a shallow meeting would stack ink: stop beside the border
        full = cut(pf, qf, PL[s])
        full = [pf + (qf - pf) * full[0], pf + (qf - pf) * full[1]]
        if min(np.hypot(*(full[1] - full[0])), np.hypot(*(b - a)) * 3) < 3: continue
        if np.hypot(*(b - a)) < .7: continue
        if prev is not None:
            g = gaps(prev, a, b)
            if g.mean() < pitch or g.min() < MINGAP: continue
        g = gaps(edge1, a, b)
        if g.min() < MINGAP and j < ROWS - 1: continue
        if cur and np.hypot(*((cur[-1][1] if len(cur) % 2 else cur[-1][0]) - (b if len(cur) % 2 else a))) > 4 * pitch: flush()
        cur.append((a, b, *full)); prev = np.array([p, q])
    flush(); return out


def ink(groups, single):
    """single: each hatch line alone, ending on the drawn borders. Otherwise there and back, inside them."""
    out = []
    for g in groups:
        if single(g): out += [np.array([c, d] if n % 2 == 0 else [d, c]) for n, (a, b, c, d) in enumerate(g)]
        else: out.append(np.array([v for n, (a, b, c, d) in enumerate(g) for v in ((a, b) if n % 2 == 0 else (b, a))]))
    return out


def piece():
    black, pale, rt_, red, lines = [], [], [], [], []
    for off in np.arange(-2.5, 3) * .46:                                       # the last line, frame to frame
        lines.append(np.array([_l[0] - _d * 900, _l[0] + _d * 900]) + TN * off)
    KS = range(-36, 20)
    for s in (1, -1):
        near = s == NEARS
        for j in range(1, ROWS):                                     # moments: whole rulings
            if not visible(np.array([j * DE]), s)[0]: continue
            R = ruling(j * DE, KS[0] * DT, KS[-1] * DT, s); c = cut(R[0], R[1], RIM[s])
            if c: lines.append(np.array([R[0] + (R[1] - R[0]) * u for u in c]))
        e = np.linspace(.3, np.pi - .002, 5000); vis = visible(e, s)
        for k in KS:                                                 # places
            q = proj(curve3(e, k * DT, s)); ok = vis & np.isfinite(q).all(1) & (SIDE[s] * (q @ TN + TC) > TOUCH)
            ok &= (np.abs(q) < [W2 + 1, H2 + 1]).all(1)
            nb = proj(curve3(e, (k + (1 if k < 0 else -1)) * DT, s)); c = np.gradient(q, axis=0)
            g = np.abs((nb - q)[:, 0] * c[:, 1] - (nb - q)[:, 1] * c[:, 0]) / np.maximum(np.hypot(*c.T), 1e-9)
            ok &= ~(g < .5)
            for a, b in runs(ok):
                if b - a > 3: (red if k in (REDK, REDK + 1) and not near else lines).append(q[a:b])
            for j in range(1, ROWS):
                dark = (k + j + (s > 0)) % 2 == 1
                if k == REDK and not near: rt_ += tile(s, k, j, RED_PITCH)
                elif dark: black += tile(s, k, j, dark_pitch(j))
                else: pale += tile(s, k, j, pale_pitch(j))
    size = lambda g: np.mean([np.hypot(*(d - c)) for _, _, c, d in g])
    left, lim = BUDGET - len(lines) - sum(map(len, pale)), 1e9
    for g in sorted(black + rt_, key=size, reverse=True):
        left -= len(g)
        if left < 0: break
        lim = size(g)
    one = lambda g: size(g) >= lim
    return {"layers": [("space", BLACK, lines + ink(pale, lambda g: True) + ink(black, one)), ("light", RED, red + ink(rt_, one))], "bounds": (-W2, -H2, W2, H2)}

