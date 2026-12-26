"""Takes points from the finished render.svg, turns them back into viewing directions, integrates each ray's orbit equation
u'' = -u + 3u^2 from r = 3M to the sky (u = 0) or the horizon (u = 1/2), and measures how far it lands from a circle of the
ruling of that colour. Also checks stroke ends."""
import re, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import piece as M
from lens import BLACK, RED, BLUE
W = M.Wall(M.P); b = W.box; rng = np.random.default_rng(1); H = Path(__file__).parent
txt = (H / "render.svg").read_text(); err = {}; ends = []; closed = opened = 0; short = 1e9
allk = np.arange(315); pens = np.array([M.pen(k, (k + .5) * M.P["step"], M.P) for k in allk])
for g in re.finditer(r'<g [^>]*stroke="(#\w+)"[^>]*>(.*?)</g>', txt, re.S):
    deg = (allk[pens == g[1]] + .5) * M.P["step"]
    for q in re.findall(r'points="([^"]*)"', g[2]):
        q = np.array([tuple(map(float, p.split(","))) for p in q.split()])
        if np.hypot(*(q[0] - q[-1])) < .02: closed += 1
        else:
            opened += 1; short = min(short, np.hypot(*np.diff(q, axis=0).T).sum())
            ends += [min(abs(x - 15), abs(x - 282), abs(y - 15), abs(y - 195)) for x, y in (q[0], q[-1])]
        for x, y in q[rng.integers(1, len(q) - 1, 3)] if len(q) > 3 else []:
            z = np.array([b[0] + x - 15, b[1] + 195 - y]) / W.k; R2 = z @ z; c = 1 - R2 / 2
            v = c * W.f + np.sqrt(1 - R2 / 4) * (z[0] * W.r + z[1] * W.u); th = np.arccos(v[2]); psi = np.arctan2(v[1], v[0])
            side = "sky" if th > np.pi / 2 else "horizon"; end = 0. if side == "sky" else .5
            ev = lambda p, u: u[0] - end
            ev.terminal = True
            s = solve_ivp(lambda p, u: [u[1], -u[0] + 3 * u[0] ** 2], (0, 40), [1 / 3, np.sqrt(1 / 3) / (3 * np.tan(th))], events=ev, rtol=1e-11, atol=1e-13)
            F = s.t_events[0][0]; a = np.pi - F                      # signed angle from the point behind the hole, along psi
            p = np.array([np.sin(a) * np.cos(psi), np.sin(a) * np.sin(psi), np.cos(a)])
            e = np.abs(np.degrees(np.arccos(np.clip(p @ W.pole, -1, 1))) - deg).min(); err.setdefault((side, int(F // np.pi) + 1), []).append(e)
print(f"closed {closed}, open {opened}, worst end off the frame {max(ends):.3f} mm, shortest open stroke {short:.1f} mm")
for k in sorted(err): print(k, len(err[k]), "points; degrees off a circle of the same pen: median %.4f, max %.4f" % (np.median(err[k]), max(err[k])))
print("Einstein ring", round(float(np.degrees(np.interp(np.pi, W.Phi["sky"], W.d))), 2), "deg above the edge; horizon's half-turn", round(float(np.degrees(np.interp(np.pi, W.Phi["horizon"], W.d))), 2), "deg below; full turn", [round(float(np.degrees(np.interp(2*np.pi, W.Phi[s], W.d))), 3) for s in W.Phi])
