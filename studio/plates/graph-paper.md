# LENSED GRAPH PAPER — a flat ruled sheet, drawn where its light actually arrives

**Essence:** A sheet of square-ruled paper lies flat in the equatorial plane of a Schwarzschild hole and runs from the horizon to infinity; the pen draws each ruling where a distant observer sees it. Every curve on the page is made by light alone, because the sheet itself never bends, and no ruling stops before the page frame or the horizon.

## The true thing

The sheet is flat (z = 0) and opaque, ruled in squares of the Schwarzschild coordinates X = r cos(phi), Y = r sin(phi), with r from 2M outward. Light from each point reaches the observer along a bent null geodesic, so a straight ruling is seen as a curve. In front of the hole the sheet looks like an ordinary foreshortened floor. Behind the hole it is lifted and stretched up over the hole as a hood. The black region is the image of the ring where the sheet meets the horizon (the "inner shadow"), which is smaller than the usual shadow of radius 3 sqrt(3) M.

Units G = c = M = 1. Inclination i is measured from the sheet's normal (80 degrees = Luminet's view). Sheet axes: X to the right on the page, Y away from the observer.

**Equations (enough to implement):**

1. Orbit of a light ray, u = 1/r as a function of the angle psi swept at the hole, starting at the observer: `u'' = 3u^2 - u`, `u(0) = 0`, `u'(0) = 1/b`. Equivalently `(du/dpsi)^2 = 1/b^2 - u^2 (1 - 2u)`. Rays with b > 3 sqrt(3) = 5.196 have a periastron; rays with b < 5.196 plunge.
2. Angle between the observer's direction and the sheet point: `cos(gamma) = -(Y/r) sin(i)`. Direct image: the ray has swept psi = gamma when it is at radius r. This fixes b = b(gamma, r).
3. Screen position (x right, y up, hole at origin): `(x, y) = b(gamma, r) * (X, Y cos i) / hypot(X, Y cos i)`.
4. With no gravity, b = r sin(gamma) and rule 3 gives `(x, y) = (X, Y cos i)`: a plain parallel projection in which straight rulings stay straight and evenly spaced.
5. Weak-field law, far from the hole: `b = r sin(gamma) + (1 - cos gamma)^2 / sin(gamma) + O(1/r)`. The shift does not fade with distance. It is 0.00 / 0.12 / 1.00 / 4.12 / 22.69 M at gamma = 10 / 45 / 90 / 135 / 170 degrees.
6. Horizon rim: the image of r = 2, i.e. rule 3 with r = 2 for all azimuths.

**Who supplies what:**

| Quantity | Source |
|---|---|
| b(gamma, r) for every r >= 2, plunging rays included | NEW: `studio/plates/graph-paper/data/physics.py`, `b_of(psi, r)` and `Sheet(incl).image(X, Y)` |
| b where a periastron exists (b > 5.196) | `eventHorizon/physics/geodesics.py`, `impact_parameter(alpha, r, theta_0, n, m)` (eq.13). Agrees with the new module to 7e-4 M at 30, 60 and 80 degrees |
| cos(gamma) from the screen angle alpha | `eventHorizon/physics/fast_geodesics.py`, `cos_gamma_vec(alpha, incl)`: `cos(gamma) = cos(alpha) / sqrt(cos^2(alpha) + cot^2(i))` |
| Kit screen angle of a sheet point | `alpha = atan2(Y cos i, X) + pi/2`, available as `Sheet.kit_alpha(X, Y)`. With this alpha, `Lens.image(0, alpha, r)` equals the new module wherever b > 5.196 |
| Flux and redshift (`redshift_vec`, `flux_observed_vec`) | Not used. Paper does not glow or orbit |

`physics.py` integrates rule 1 with RK4 for a fan of rays and inverts it, so it is independent of eq.13. Its `check()` passes (run `OMP_NUM_THREADS=1 uv run python studio/plates/graph-paper/data/physics.py`):

- against scipy's adaptive ODE solver by root finding, 80 random rays, r from 2 to 300, both image orders: max error in b 1.0e-4 M;
- against direct quadrature of rule 1 for plunging rays (b = 0.5 to 5.19): 2e-6 M;
- against `impact_parameter`: 7e-4 M;
- against the weak-field law at r = 3000: 0.02 M;
- face-on: circles stay circles, r = 10 / 6 / 3 / 2 are seen at 10.956 / 6.932 / 3.884 / 2.848 M.

**Numbers a critic can check on the drawing:**

| | 80 degrees | 30 degrees |
|---|---|---|
| Inner shadow, x extent | -3.88 to 3.88 M | -2.96 to 2.96 M |
| Inner shadow, y extent | -0.35 to 4.34 M (flat bottom, domed top) | -2.00 to 3.54 M (slightly egg-shaped) |
| Point 20M behind the hole (X = 0, Y = 20): flat / true y | 3.47 / 11.89 M | 17.32 / 19.73 M |
| Point 100M behind: flat / true y | 17.36 / 31.15 M | 86.60 / 89.16 M |
| Point 20M in front (Y = -20): flat / true y | -3.47 / -3.47 M | -17.32 / -17.61 M |
| Point beside the hole (X = 6, Y = 0): true x | 6.93 M | 6.93 M |

At 80 degrees the ruling X = 120 bows by only 0.9 M over 300 M of length, while X = 8 bows by 3.2 M.

**A simplification may drop:** brightness, redshift and colour; time delay; all higher-order images (see the next point); the ISCO and the photon ring, which are properties of gas and of light, not of the paper.

**What would make the drawing a lie:**

- Using the sheet azimuth as the kit's alpha. Rounds r01 to r03 all did this (`a = arctan2(Y, X) + pi/2`). Example at 80 degrees: the sheet point (20, 20) was drawn at (10.85, 10.85) and belongs at (23.57, 4.09). Most of the curvature in r03 was this error, not gravity.
- Using the kit tables on the near side. Where b < 5.196 the package returns a flat-space ellipse, not the geodesic: off by 0.22 M at r = 6 and 0.035 M at r = 10, with a kink at the seam (visible on r03's inner edge). At 80 degrees this zone is the near side within 55 degrees of the line of sight at r = 6, and it is gone by r = 30.
- Stopping the sheet at 6M, 50M or 160M. The paper is not the disk.
- Drawing a ghost or a photon ring. An opaque sheet that reaches the horizon hides every ray's second crossing, so there is no ghost anywhere on the page.
- Drawing the shadow as a circle of radius 5.196.
- Perspective. The observer is at infinity, so the front floor's rulings are parallel and evenly spaced, with no vanishing point.
- Changing the cell size across the sheet, or smoothing a ruling through sparse samples near the hole.

**What people commonly get wrong:**

- This is not the rubber-sheet picture. Nothing sags; the sheet is a plane and only its image is bent.
- Lensing does not fade to nothing at the page edge (rule 5): the far side stays lifted by up to 22.7 M at 80 degrees.
- Luminet's alpha is an angle on the photograph, not in the disk.
- The cells are coordinate squares. Proper radial length is longer by 1/sqrt(1 - 2/r): 12% at r = 10, 22% at r = 6. This is a declared convention.
- Schwarzschild has no frame dragging, so nothing swirls. Any left-right asymmetry in the drawing comes only from how the grid is turned.

## One glance

A ruled floor lies flat and regular in front of a black hole; behind the hole the same floor stands up and arches over it, and not one ruling is broken.

## Direction A

**"The hood": 80 degrees, wide view, no ruling ever ends.**

- **What the pen draws:** the direct image of an infinite square grid with 5M cells, offset by half a cell so the hole sits in the middle of one cell (rulings at ±2.5, ±7.5, ...). The nearest rulings pass at r = 2.5, inside the photon sphere but outside the horizon, so all rulings wrap around the black region and none falls in. The grid is turned 12 degrees about the hole to break the mirror symmetry.
- **Position:** rule 3. Nothing else moves a line.
- **Length:** every ruling runs frame to frame.
- **Density:** not designed; it is the physics. Front floor rulings are 5.2 mm apart (5M × cos 80 × 6 mm/M). Behind the hole the same rulings open to 7–10 mm and more.
- **Angle:** the two families cross at 90 degrees in the sheet and at about 42 degrees on the page in front; behind the hole the crossings open up again.
- **Pen:** black for rulings, red for the four rulings that box the hole's cell (see Pens).
- **Mass:** the lower two thirds of the sheet, the dense regular floor, heaviest at lower right.
- **Quiet zone:** upper left, the stretched hood, with the white inner shadow at its heart: flat-bottomed, domed, about 47 mm wide and 28 mm tall.
- **Placement:** hole at page position (112, 92) mm from the top-left corner, at 6 mm per M. The page then shows x from -16.2 to 28.3 M and y from -17.2 to 12.8 M. That is 99 M of floor in front of the hole but only about 22 M of sheet behind it, because the far side is magnified.
- **Inclination and extent:** i = 80 degrees; sheet from r = 2 to infinity. Run each ruling to at least ±600 M and let the frame cut it.

## Direction B

**"The well": 30 degrees, close view, the rulings fall in.**

- **What the pen draws:** the direct image of the same kind of sheet seen from high above, with a fine grid of 1M cells offset by half a cell (rulings at ±0.5, ±1.5, ±2.5, ...) and turned 20 degrees. The four rulings of each family nearest the hole (±0.5, ±1.5) cross r = 2: each arrives at the horizon rim, ends there, and resumes on the far side of the rim. That is 8 rulings and 16 ends, all exactly on the rim. The rim itself (the image of r = 2) is drawn once as a closed line: it is the real inner edge of the paper.
- **Position:** rule 3.
- **Length:** frame to frame, or frame to rim.
- **Density:** cells are 9 mm wide and 7.8 mm deep far from the hole and swell toward it (seen face-on, r = 3 appears at 3.88 M and r = 2 at 2.85 M; at 30 degrees the values differ a little around the rim). The swelling is larger behind the hole than in front, which gives the egg shape.
- **Angle:** crossings stay near 90 degrees on the page (95 degrees far away), so this direction reads as real graph paper.
- **Pen:** black for rulings, red for the horizon rim.
- **Mass:** the even field of small squares, filling the left and the top.
- **Quiet zone:** the well itself, right of centre and below the middle: a white region about 53 mm wide and 50 mm tall, ringed by the largest cells.
- **Placement:** hole at page position (180, 118) mm, at 9 mm per M. The page shows about 29.7 × 20 M.
- **Inclination and extent:** i = 30 degrees; sheet from r = 2 to infinity.

The two directions state different halves of the truth. A shows the sheet bent over the hole with nothing lost. B shows the sheet running into the hole and ending there.

## Cut policy

A line may end in exactly two places.

1. **The page frame** (15 mm margin). Every ruling must reach it. Extend rulings far beyond the window (±600 M or more) and let `finish` clip; never stop at a table edge or a chosen radius.
2. **The horizon rim, direction B only.** A ruling that crosses r = 2 ends on the rim curve. Insert the exact end points (the two sheet points on the ruling with r = 2) so the end touches the red rim instead of stopping a sample short.

There is no third case. The sheet is opaque and single, so nothing is in front of anything, and there are no occlusion cuts. In direction A no ruling ends inside the page at all.

Crowding is solved by design, never by lifting the pen:

- Keep `finish`'s `spacing` at 0 (automatic lifting off) for every layer.
- Choose the cell size from the spacing law: the closest parallel rulings are `cell × cos(i) × scale` mm apart on the front floor. This must stay at or above 2 mm. A: 5.2 mm. B: 7.8 mm.
- Two lines that cross at a shallow angle count as a long side-by-side run. At 80 degrees a turn of 30 degrees gives 22-degree crossings and the gate fails (15.9% crowded). A turn of 12 degrees gives 42-degree crossings and passes (0.2%). Keep the turn at or below 15 degrees at 80 degrees. At 30 degrees any turn is safe.
- In A, never put a ruling at exactly ±2: it would graze the horizon. Use the half-cell offset.
- If a region is still too dense, enlarge the cell for the whole sheet or change the scale. Never thin part of the sheet, and never dash.

## Pens

- **Black (0.3 mm):** a ruling of the sheet, seen directly. Every ruling is the same weight, because the paper is uniform.
- **Red (0.3 mm):** the last thing before the horizon. In A: the four rulings that bound the cell the hole sits in, drawn complete from frame to frame, so the red "#" with a domed centre is what reads at 3 m. In B: the horizon rim, the one closed curve on which rulings end.
- **No third pen.** Blue is not used. Pen never encodes brightness, depth or image order here.

## Forbidden

- The earlier rounds' mapping (sheet azimuth used as alpha) and any look that resembles r01 to r03: the saucer with a rim at 50M, the dead-centre mirror-symmetric page of r03, the inner edge at 6M drawn as a boundary.
- Any ghost: red ticks or arcs under or around the shadow (r01, r02, r03), a photon ring, a second image. Complete ghost grids were tried for this brief and cannot be plotted: 46% crowded with a 199 mm hotspot at 80 degrees, 63% and 154 mm at 30 degrees.
- A ruling that stops at 6M, at 160M, at the b = 5.196 circle, or anywhere that is not the frame or (in B) the rim.
- Dashes, stubs, masked gaps, automatic pen lifting.
- The straight horizontal chord through the shadow's base (r01) and the comb of radial lines under it.
- Schematic additions: axes, labels, arrows, tick marks, a drawn ISCO circle, a drawn critical circle, an unlensed reference grid laid under the lensed one, light rays.
- The rubber-sheet funnel, perspective vanishing points, a filled or hatched black disc for the hole. The hole is the paper left white.
- A hole in the dead centre of the page, or an unturned grid that makes the page mirror-symmetric.
- Polar grids, spirals or isoradials. This plate is square ruling only.

## Build notes

**Import** (from `studio/plates/graph-paper/rounds/rNN/<line>/piece.py`):

```python
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import Sheet          # Sheet(80).image(X, Y) -> N x 2 screen points, NaN for r < 2
from lens import finish, split, BLACK, RED
```

The first import builds a 6 MB cache `data/sweep_table.npz` in a few seconds if it is missing. Sixty rulings of 9000 points take 0.1 s. Useful parts: `Sheet.image(X, Y)`, `Sheet.horizon()` (the rim as a closed polyline), `Sheet.flat(X, Y)` (the no-gravity projection, for your own checks only), `Sheet.kit_alpha`. `order=1` and `Sheet.infinity()` exist for the ghost and are not for this plate. Do not use `Lens` tables to place rulings.

**Rulings:** for the turn angle rho and ruling constant c, family 1 is `(X, Y) = (c cos(rho) - t sin(rho), c sin(rho) + t cos(rho))` and family 2 is `(t cos(rho) - c sin(rho), t sin(rho) + c cos(rho))`. Sample t densely near the hole and far out, for example `t = sinh(linspace(-asinh(1200), asinh(1200), 24000))`. Keep only the part near the window (`split(q, onpage)`, with a few M of padding) and let `finish` clip to the frame.

**Window:** to put the hole at page position (hx, hy) mm from the top-left at s mm per M, pass `bounds = ((15 - hx)/s, (hy - 195)/s, (282 - hx)/s, (hy - 15)/s)`.

**Prototypes run for this brief (single pen, same geometry as specified):**

| | Settings | Gate |
|---|---|---|
| A | i = 80, s = 6, hole (112, 92), cell 5, offset 2.5, turn 12 | PASS: crowded 0.2%, hotspot 12 mm, 47 strokes, 9.3 m ink |
| A, turn 30 | same, cell 4 | FAIL: crowded 15.9% (shallow crossings) |
| B | i = 30, s = 9, hole (180, 118), cell 1, offset 0.5, turn 20 | PASS: crowded 0%, hotspot 11 mm, 71 strokes, 10.3 m ink |

The prototypes left a few short gaps and one stub where a ruling runs nearly along the bottom frame. Check the frame edge in your render and fix it by padding and sampling, not by trimming.

**Gate limits** (`studio/kit/gate.py`): crowded share at most 3% (runs longer than 3 mm within 0.7 mm of another line), hotspot at most 45 mm of ink per 5 mm cell, at most 400 strokes, at most 3 pens, all ink inside the 15 mm margin.

**Known problems of earlier rounds:**

- **r01** (disk 6–50M): a dead-straight horizontal chord through the shadow's base; dashes on the right and lower left from masking; a comb of radial lines under the shadow closer than 0.7 mm; stray red ticks left of the ring.
- **r02** (disk 6–50M): owner's feedback, which outranks critics: lines are cut, and the drawing respects the disk's boundary when the lines want to go further.
- **r03** (disk 6–160M): gate FAIL, crowded 5.6% against a 3% limit (966 mm), hotspot 25 mm at (172.5, 117.5), 131 strokes, 17.4 m ink. Page dead-centre and mirror-symmetric. Rulings still stop at the 6M inner edge. Red ghost survives only as dashes in the gap. Kinks on the inner edge from the ellipse fallback. Not yet critiqued.
- **All three:** the alpha mapping error described under "The true thing". The plate has not yet been drawn truthfully, so round 4 is the first true image of the sheet, not a restyle of r03.
