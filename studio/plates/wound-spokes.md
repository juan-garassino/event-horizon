# Wound Spokes — Straight spokes, sheared by orbit, as the camera sees them.

**Essence:** Paint straight spokes across a disk of orbiting gas and wait: the inner gas laps the outer, so every spoke winds into an arm, tight near the hole and almost straight far out. The camera sees the arms through bent light, each point at the earlier moment its light left, until the gas falls through the horizon and the arms stop.

## The true thing
The phenomenon:
1. Gas at radius r orbits at r^(-3/2) (M = 1), so a straight spoke is sheared into a trailing arm; the inner end is ahead.
2. Light from the far side travels longer than from the near side, so the far half of the picture is older and less wound.
3. Bent light lifts the far half of the disk over the hole instead of hiding it.
4. Inside 6M no orbit holds. The gas spirals in and the arms with it, down to the horizon.
5. There the camera sees the gas slow and freeze while the arm's outer part keeps turning, so each arm bends back in a small hook along the horizon's edge.

All of it is in `studio/plates/wound-spokes/data/physics.py`. Its `check()` passes. Angles are in radians.

| quantity | formula | supplied by |
|---|---|---|
| winding, circular orbits | phi(r, t) = phi0 + t r^(-3/2) | `wound(r, t)`; equals this to 0.5% beyond 20M and 5% beyond 12M (T up to 250) |
| slow inward drift, r > 6 | dr/dt = -0.02 (6/r)^4, dphi/dt = r^(-3/2) | `wound`, constant `DRIFT` |
| free fall, r < 6 | (dr/dtau)^2 = w^2 + (6/r - 1)^3 / 9, dphi/dtau = sqrt(12)/r^2, dt/dtau = E/(1 - 2/r), w = 0.02 sqrt 2, E^2 = 8/9 + w^2 | `wound` |
| light delay | D = integral dr / ((1 - 2/r) sqrt(1 - b^2 (1 - 2/r)/r^2)) along the ray, both legs if it passes its periastron, minus the ray from r = 6, phi = pi/2 | `delay(n, phi, r, incl)` |
| the arm as seen | phi = phi0 + wound(r, T - D(phi, r)), solved by iteration | `azimuth_seen(n, phi0, T, incl, r)` |
| place on the sky | x = b sin(alpha), y = -b cos(alpha), with tan(alpha) = tan(phi) / cos(incl), same quadrant | `sky(n, phi, r, incl)`; b(gamma, r) is the solver in `studio/plates/spiral/data/physics.py`, valid for 2M to 400M |
| all in one call | | `arm(n, phi0, T, incl, r)` |

T is the time since painting, read on light from the right-hand side of the 6M orbit.

**Two corrections to the scouted subject.**
- The orbit advances the azimuth phi ON THE DISK, not the kit's sky angle alpha. Winding alpha directly is wrong by up to 19 degrees at inclination 60 and 45 degrees at 80. The flat-space delay is likewise -r sin(i) cos(phi), not cos(alpha).
- With exactly circular orbits nothing ever crosses 6M. The arms would have to stop at an invisible rim, or pile up there (measured: 5 to 20% of the ink crowded for 12 or more arms). The small drift is what real accreting gas has, and it carries each arm through 6M without a corner. It is a modelling choice: 2% of light speed at 6M, under 0.4M of total movement beyond 12M. It lowers the winding at 6M from 1.08 to 0.92 turns at T = 100.

**May be dropped:** brightness, colour, redshift, disk thickness, and the ghost image. The disk plane is declared opaque all the way to the horizon, so its own direct image hides the ghost everywhere.

**Would be a lie:** leaving out the delay (the same gas then lands up to 30 mm away in A and 100 mm in B); winding alpha; a made-up spiral (logarithmic or Archimedean); leading arms; different T or drift for different arms; a rim or gap at 6M; swelling line spacing for looks.

**Commonly got wrong:**
- These are not density waves, and no matter flows outward along an arm. An arm is only a mark carried by the gas.
- Sense: phi = 0 is nearest the camera (bottom), pi/2 is right and receding. Gas turns counterclockwise on the page. Going OUTWARD from the hole, an arm turns clockwise.
- The blank eye is the direct image of the horizon, smaller than the usual shadow of radius 5.2M, because gas inside 6M lies in front of that shadow. It spans x from -3.4 to 3.4 and y from -1.1 to 4.1 at 60 degrees; x from -3.9 to 3.9 and y from -0.4 to 4.4 at 80. It is not centred on the origin.

## One glance
Everything here started as a straight line, and the hole has wound it up.

## Direction A
**The storm.** Seen from 60 degrees, the page is one weather system.
- The pen draws 16 arms, each from the frame to the horizon. One arm is red.
- Position: the lensed, delayed place of the gas. Density: shear alone; arms stand 20 mm or more apart at the right and close to about 0.8 mm in the coil. Angle: how far that gas has lapped its neighbour. Pen: black for the arms, red for the one to follow.
- Composition: the eye sits left of centre and a little low, near 103 mm from the left and 96 mm from the bottom. The dense oval coil is about 75 mm wide round a bare eye of 32 x 25 mm. The quiet zone is the right third, where six or so arms leave almost straight. The red arm should enter from the upper right, cross the quiet zone, and make almost two turns.
- Inclination 60 degrees, page 56M wide (4.77 mm per M), T = 150. Only gas inside about 50M is on the page, so the disk has no visible edge.
- Room to move: 14 to 16 arms, T 90 to 220, page 44M to 60M wide.

## Direction B
**The breaking wave.** Seen from 80 degrees and much closer, the same arms make a side view: long level lines run in from the left, dive under the hole, turn back on the right and arch over it like a breaker.
- The pen draws 14 arms, frame to horizon. One arm is red: in from the right, over the arch, down the left, under the eye.
- Position: as in A, but bending dominates; the arch above the eye is the FAR side of the disk. Density: shear, squeezed by perspective under the hole and open above it. Angle: the reversal at the right, where the near and far halves of an arm meet. Pen: as in A.
- Composition: the eye sits right of centre and low, near 186 mm from the left and 80 mm from the bottom, a bare opening of about 58 x 35 mm. Mass is the arch and the bundle beneath it. The quiet zone is the upper left, about a quarter of the sheet, crossed by one line at most.
- Inclination 80 degrees, page 36M wide (7.42 mm per M), T = 60. Here the arms make 0.6 to 1 turn. More winding does not fit under the hole at this angle; do not force it.
- Room to move: 12 to 14 arms, T 40 to 60, page 32M to 40M wide.

The two must stay different: A is a whirl seen from above, with many turns and an oval eye; B is a profile, with few turns, an arch and a horizon line.

## Cut policy
A line may end in two places only:
1. **At the page frame** (the 15 mm margin). Compute arms out to 160M so the frame always does the cutting. An arm may leave the page and come back; both pieces then end on the frame. Prefer a phase or window with at most two such returns, and none that cuts a corner in a piece shorter than 40 mm.
2. **At the horizon.** Run every arm to r = 2.05, which is 0.05M short of the horizon's image (0.25 mm in A, 0.4 mm in B). Do not stop earlier than r = 2.1. Do not go closer than 2.02: the arms would then run round the rim on top of each other.

There is no other occlusion: direct-image arms never cross and never hide each other. Do not use `covered()`, `split()` with a mask, or a layer `spacing` value; each would chop arms. Nothing ends, gaps or changes at 6M.

If lines crowd, change the design for ALL arms at once: fewer arms, smaller T, or a narrower page window (larger scale). Never shorten or lift single arms.

## Pens
1. **Black:** the painted spokes, now arms.
2. **Red:** one spoke among equals, so the eye can follow one mark from the frame to the horizon. Same physics, same weight. Exactly one.

No third pen.

## Forbidden
- Rings, a circle for the shadow, horizon or 6M, grids, axes, labels, arrows, a "before" inset with straight spokes.
- A single long spiral, a flux wobble, or any modulation of the line: that is the spiral plate.
- Ghost arms, stars or background texture.
- The eye at the centre of the page, or the whole disk shown small as an object floating on paper.
- Decorated, faded, doubled or dashed arms; arms ending in mid paper.
- Smoothing away the small hooks at the horizon. They are the freezing of the gas and are true.
- Emphasis by thickening the red arm or drawing it twice.

## Build notes
`piece.py` lives in `studio/plates/wound-spokes/rounds/rNN/<line>/`. This is a complete, passing start for A; compose from here, do not just hand it in:

```python
import importlib.util
from pathlib import Path
import numpy as np
from lens import BLACK, RED

DATA = next(p for p in Path(__file__).resolve().parents if p.name == "wound-spokes") / "data" / "physics.py"
spec = importlib.util.spec_from_file_location("wound_physics", DATA)   # by path: other plates also have a "physics"
ph = importlib.util.module_from_spec(spec); spec.loader.exec_module(ph)

def window(width, ex, ey):          # page width in M; where the origin sits, as a fraction from the left and the bottom
    h = width * 180 / 267
    return (-ex * width, -ey * h, (1 - ex) * width, (1 - ey) * h)

def piece(incl=60, arms=16, T=150, width=56, ex=0.33, ey=0.45, red=5, phase=0.0):
    r = ph.radii(160)               # 160M in to 2.05M
    A = [ph.arm(0, phase + 2 * np.pi * k / arms, T, np.radians(incl), r) for k in range(arms)]
    return {"layers": [("arms", BLACK, [a for k, a in enumerate(A) if k != red]), ("one spoke", RED, [A[red]])],
            "bounds": window(width, ex, ey)}
```

Direction B: `piece(80, 14, 60, 36, 0.64, 0.36, red=4)`. Free composition controls that cost no truth: `phase` (turns the whole set of spokes), `red`, `ex`, `ey`, `width`, `T`.

**Kit parts.** `finish()` through `scripts/studio_render.py`, with `bounds` as above and no layer spacing. Do not build on `Lens` for the arms: its tables stop at 6M and take alpha. The page bounds must have the ratio 267:180 or lines stop short of the frame.

**Measured with this module** (eye at 0.40, 0.45 unless it is the start above). Limits: crowded share 3% of ink, 45 mm of ink per 5 mm cell, 400 strokes, 3 pens.

| incl | arms | T | page width | ink | crowded | hotspot | gate |
|---|---|---|---|---|---|---|---|
| 60 (A start) | 16 | 150 | 56M | 7.7 m | 0.9% | 35 mm | PASS, 17 strokes |
| 60 | 14 | 220 | 50M | 9.7 m | 0% | 31 mm | PASS |
| 60 | 14 | 90 | 50M | 5.1 m | 0% | 20 mm | PASS |
| 60 | 12 | 250 | 44M | 9.7 m | 0% | 24 mm | PASS |
| 80 (B start) | 14 | 60 | 36M | 4.5 m | 1.7% | 30 mm | PASS, 14 strokes |
| 80 | 12 | 60 | 44M | 3.6 m | 1.7% | 28 mm | PASS |
| 80 | 13 | 60 | 60M | 3.3 m | 6.4% | 36 mm | FAIL |
| 80 | 12 | 100 | 44M | 5.1 m | 4.7% | 35 mm | FAIL |

**Known problems.**
- This plate has no earlier round. The spiral plate's r03 failed at 5.6% crowded and 53 mm in one cell from turns squeezed under the hole. The same place is the tight spot here, most of all at 80 degrees.
- At 80 degrees neighbouring hooks under the eye come within about 0.3 mm of each other over very short runs. Look at that spot at full size; if it blots, use 12 or 13 arms or a narrower page.
- The kit writes a point about every 0.5 mm, so the hooks, about 1 mm across, look slightly angular. A larger scale helps; more radii do not.
- `phase` and `red` change where arms meet the frame. Check the corners after every change.
- Run with `OMP_NUM_THREADS=1`. The delay table is cached in `data/delay_gamma_r.npz` and needs the spiral plate's `data/b_gamma_r.npz`.
