# The Fall — Falling in, the dark opens to half the sky.

**Essence:** An observer falling freely from rest at infinity sees the hole's shadow grow smoothly from a point to 17.3 degrees half-angle at 10M, 42.1 degrees at the horizon (nothing jumps there) and 90 degrees only at r = 0. Meanwhile every star slides toward the lip of the shadow, so the whole outside sky ends squeezed into a thin band at right angles to the fall.

## The true thing

The phenomenon, in five lines:
1. The faller ("rain" observer) moves inward at v = sqrt(2/r) relative to observers held at rest; v = 1 at the horizon and keeps growing inside.
2. Gravity bends light away from the hole's direction on the sky, the faller's own speed throws it forward. The two nearly cancel, so the shadow stays far smaller than for someone hovering.
3. The shadow half-angle is 7.40 deg at 30M, 17.32 at 10M, 24.20 at 6M, 35.26 at 3M, 42.10 at 2M (cos = 23/31 exactly), 53.27 at 1M, 62.79 at 0.5M, 77.3 at 0.1M, and 90 only in the limit r = 0. It is smooth through r = 3 and r = 2.
4. Every star has a first image (order 0), a second image on the opposite side of the hole (order 1), and so on; all orders exist at every r > 0 and none ever enters the shadow.
5. As r goes to 0 every star except the one straight behind the faller lands at the shadow's lip: cos psi = sqrt(r/2) - r^1.5/(sqrt2 b).

Symbols (M = 1): psi = angle on the faller's sky from the direction of the hole's centre (0 straight down the fall, 90 sideways, 180 straight back out). sigma = where the star really is, its angle from the fall direction on the flat sky at infinity (with no hole and no motion, psi = sigma). b = impact parameter. Phi = azimuth the ray sweeps between the faller and infinity.

Governing equations:
- Aberration, Painleve-Gullstrand frame, valid for every r > 0: f = 1 - 2/r, v = sqrt(2/r), s = sqrt(1 - b^2 f / r^2).
  Ingoing ray (rdot = -s): Tdot = (1 + v^2 b^2 / r^2) / (1 + v s), cos psi = v - s / Tdot. Regular at r = 2 and inside.
  Outgoing ray (rdot = +s, only r > 2): cos psi = v + s f / (1 + v s).
  Outside the horizon both are the editor's formula cos(angle from straight out) = -(p + v)/(1 + v p), p = -/+ s; note psi = 180 deg minus that angle.
- Shadow edge: b = 3 sqrt 3, outgoing branch for r > 3, ingoing for r <= 3.
- Which ray carries which star: Phi = pi - sigma (order 0), pi + sigma (order 1, opposite side), 3 pi - sigma (order 2, same side) ...
  Phi(b, r) = integral from 0 to 1/r of du / sqrt(1/b^2 - u^2 + 2u^3) for a ray coming straight in; rays with b > 3 sqrt 3 seen after their periastron add the far leg (Luminet's eq.13 elliptic form). For r <= 3 only b < 3 sqrt 3 rays arrive.
- Proper time left before r = 0: tau = (sqrt2 / 3) r^1.5 (4/3 at the horizon, 14.907 at 10M, 0.471 at 1M, 0.167 at 0.5M).

Where each quantity comes from:
- NEW, written and tested for this plate: `studio/plates/the-fall/data/physics.py`. `Fall(r).track(sigma, order)` gives psi at every r for one star; `Fall(r).shadow`, `shadow(r)`, `rain_cos(b, r, ingoing)`, `tau(r)`, `r_of_tau(t)`, `sky_map(r)`. `Fall(r, static=True)` is the hovering observer, for comparison only.
- Its `check()` (run `OMP_NUM_THREADS=1 uv run python studio/plates/the-fall/data/physics.py`, 3 s) asserts: the five editor numbers and cos = 23/31; the aberration against a direct metric calculation on both sides of the horizon (error 1e-15); Phi against the orbit equation u'' = -u + 3u^2 integrated by `solve_ivp` (2e-7 rad) and plain `quad`; b against the repo's tested `eventHorizon/physics/geodesics.py::impact_parameter` with `lambda_objective` (3e-5); agreement with the static observer far out; no jump at r = 3 and r = 2 (3e-5 rad); the r -> 0 law in line 5.
- No disk, no tables, no `Lens`. Only `finish` and the pen colours from `studio/kit/lens.py`.

A simplification may: draw one meridian (the picture is symmetric about the fall line); stand in for all orders >= 2 with the order-1 track of sigma = 180 (it lies 0.1 to 0.4 deg outside the true edge, order 2 lies inside that); start at a finite r0 and stop at r_end > 0; leave out brightness and colour shift.

It becomes a lie if: the hovering-observer angles are used (they give 27.7 deg at 10M, 45 at 6M, 90 at 3M, and no view at all inside); anything is marked, kinked or restarted at r = 2 or r = 3; the mouth reaches 90 degrees before the frame; a star line ends at the lip or crosses it; tracks of the same order cross; the angle or fall scale is bent to make room; the star spacing law is uneven without saying so.

Commonly wrong:
- "At the horizon the sky is half black" or "the outside shrinks to a dot overhead". That is the hovering observer. The faller at the horizon has a 42.1 deg shadow covering 12.9 percent of the sky.
- "The shadow edge is the horizon." It is the b = 3 sqrt 3 rays that circled the photon sphere.
- "Far away the faller and the hoverer agree, so the left frame is the flat sky." Only slowly: the difference falls like sqrt(2/r). At 60M a star truly at 90 deg is already seen at 81.4.
- The editor's "line density is the magnification" needs its sign fixed: with stars at equal steps of true sky, dense lines mean sky squeezed (many degrees of sky per degree of view), sparse lines mean sky stretched. Use that reading.

## One glance

Even lines of sky run the whole sheet while a bare wedge opens through them without a break, until the dark is half the frame and all the lines are swept into a tight band along its lip.

## Direction A

"The Drop": the faller's full circle of sight, in the faller's own time. Vertical fall, enclosed mouth.

- The pen draws one whole line per star, top frame to bottom frame.
- Position across (x): signed view angle, linear. Window -100 deg to +180 deg over the 267 mm frame, 0.9536 mm per degree. The hole's direction is the vertical at 95.4 mm from the left frame edge (36 percent across). The left frame crops the far side at -100 deg on purpose; the right side shows everything to straight back (+180, which is a dead straight vertical line at the right frame edge; draw it 1 mm inside or drop it).
- Position down (y): proper time, linear, top = r0 = 10M (tau = 14.907), bottom = r_end = 0.5M (tau = 0.167): 12.21 mm per M of time. Radii fall at: 6M 82.6 mm above the bottom frame, 3M 27.9, 2M 14.2, 1M 3.7. Do not mark them.
- Stars: sigma = 0, 10, 20 ... 170 deg on both sides (sign of x = side), plus 180. sigma = 0 is the star exactly behind the hole: it is a ring, so it appears on both sides.
- Density: lines per mm = degrees of true sky per degree of view. At the horizon the forward sky is squeezed 7.7 times (sigma 10 -> 20 spans psi 49.5 -> 50.8), at 0.5M 25 times; the rear sky is stretched about 2 times.
- Pen: black order 0; red order 1, drawn on the opposite side (x = -psi for a star on the + side).
- Mass and quiet: the quiet zone is the mouth itself, a bare bell left of centre: 33 mm wide at the top frame, 46 at 6M, 80 at the horizon, 120 mm (45 percent of the frame) at the bottom, most of the widening in the last 15 mm. The mass is the two knots where lines funnel into the lips at the bottom frame. The right third is an airy curtain of rear sky bending in.
- Inclination and disk: none. No disk in this plate.

## Direction B

"The Tide": what lies ahead, in true areas, against log r. Horizontal fall, the dark anchored to an edge.

- The pen draws one line per ring of sky (all stars at the same angle sigma from the fall line are seen as one circle at angle psi).
- Position along (x): log r, left = r0 = 60M, right = r_end = 0.5M, x = 267 ln(60/r)/ln(120) mm: 30M at 38.7, 10M at 99.9, 6M at 128.4, 3M at 167.1, 2M at 189.7 (71 percent across, unmarked), 1M at 228.3.
- Position up (y): equal-area, y = 180 (1 - cos psi) mm above the bottom frame. The bottom frame is the hole's direction, the top frame is exactly sideways (psi = 90). The sheet is the forward half of the sky and equal heights are equal solid angles.
- Stars: rings at cos sigma = 1 - 2k/N, k = 0 ... N, N = 48: each gap holds 1/48 of the whole sky. Rings that start behind the sideways plane are not on the sheet at the left; they enter through the top frame as they are dragged forward (the ring truly at 120 deg enters at 2M; by 0.5M everything out to 132 deg is on the sheet).
- Density: lines per mm = sky area per unit of view area, exactly. At the left frame the hatch is nearly even (about 3.75 mm); at the right frame half of the real sky sits in a band 23 mm high (y = 103 to 126 mm).
- Pen: black order 0; red order 1 (same height rule; a ring has no side).
- Mass and quiet: the quiet zone is the dark, bare paper rising from the bottom frame: 0.5 mm high at the left, 8 mm at 10M, 46 mm at the horizon, 98 mm (54 percent of the frame height) at the right frame. The mass is the band squeezed between the lip and the top-right corner. Top left stays open and even.
- Inclination and disk: none.

## Cut policy

- A line ends only at the page frame. This plate has no occlusion and nothing ever ends at the shadow: a star's image never goes dark, it rides the lip to the frame.
- The top/left frame is a chosen starting radius and the bottom/right frame a chosen last radius; both are crops and every line must touch them (or the side frame it is cropped by in A, the top frame in B).
- Call `finish` with `spacing=0` (the default). Its automatic lifting makes dashes and is not allowed here.
- The squeeze at the lip is the subject, so crowding is set by design with three levers, in this order: (1) the last radius r_end, (2) the number of stars under one uniform law (equal steps of sigma in A, equal steps of cos sigma in B), (3) how many red tracks. Never thin lines locally, never stop a line early, never switch law part-way across the sky.
- Going deeper than the values below needs fewer stars everywhere, not shorter lines: at 0.1M the whole forward half of the sky is 1.5 deg thick.

## Pens

- Black: a star's first image (order 0), the light that came the short way.
- Red: a second image (order 1), light that went round the far side of the hole. The innermost red line (sigma = 180) also marks the lip: every higher order lies between it and the true edge, less than 0.4 deg away.
- No third pen. The shadow is bare paper; it has no outline of its own.

## Forbidden

- Axes, ticks, labels, a horizon line, a photon-sphere line, any mark at r = 2 or r = 3.
- A drawn outline for the shadow that is not a star track; hatching or filling the dark.
- A picture of the hole as a disc with rings round it, a funnel or rubber-sheet diagram, light cones, infalling grid lines.
- Mirror symmetry about the sheet centre (A must keep the crop, B the one-sided sheet).
- Repeating lensed-sky: no latitude/longitude grid, no stereographic disc, no closed loops. Every line here is open and runs frame to frame.
- Dashes, stubs, lines fading out near the lip, a third colour for decoration.

## Build notes

Import (piece.py sits in `studio/plates/the-fall/rounds/rNN/<line>/`):

    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
    from physics import Fall, tau, r_of_tau
    from lens import finish, BLACK, RED          # studio_render.py puts studio/kit on the path

    F = Fall(r)                                  # r: 400 radii is plenty; about 30 ms per radius, so cache if you iterate
    psi = np.degrees(F.track(np.radians(sigma), order))   # one value per radius

- Radii: A `r = r_of_tau(np.linspace(tau(10), tau(0.5), 400))`; B `r = np.geomspace(60, 0.5, 400)`.
- Work in millimetres: build each polyline in a 267 x 180 world (y up) and return `"bounds": (0, 0, 267, 180)`; the scale is then exactly 1 and the frame is the 15 mm margin.
- Self-check table, psi in degrees at r = 60, 30, 10, 6, 3, 2, 1, 0.5:
  lip 4.06, 7.40, 17.32, 24.20, 35.26, 42.10, 53.27, 62.79
  sigma 0 (ring) 13.48, 18.31, 28.63, 34.48, 43.13, 48.33, 56.97, 64.71
  sigma 45 order 0: 41.84, 42.26, 45.09, 47.56, 52.08, 55.21, 61.04, 66.90; order 1: 6.06, 10.45, 21.68, 28.56, 38.88, 45.05, 55.06, 63.72
  sigma 90 order 0: 81.36, 78.76, 74.20, 72.32, 70.57, 70.16, 70.68, 72.55
  sigma 120 order 0: 111.65, 108.61, 102.05, 98.34, 92.98, 89.92, 85.42, 82.43
  sigma 150 order 0: 144.88, 142.82, 137.88, 134.66, 129.14, 125.26, 117.64, 109.31
  Note the sideways star first moves toward the hole and then back out; that is right.
- The red band (lip to ring) is widest at 15M, 11.5 deg, and closes to 6.2 deg at the horizon and 1.9 deg at 0.5M. It holds two red lines at most; sigma = 180 and sigma = 45 work.
- Gate limits (`studio/kit/gate.py`): crowded_share <= 0.03, hotspot <= 45 mm of ink per 5 mm cell, strokes <= 400, pens <= 3.
- Expert's bare prototypes through `finish` and the gate, nothing but the lines described above:
  A, 10 deg steps, r0 10, r_end 0.5, red 180 and 45: 38 strokes, 6.6 m, crowded 2.6 percent, hotspot 44 mm at the bottom-frame lips. PASS, with no room to spare.
  A, same with red 180 only: crowded 2.2 percent, hotspot 38. PASS.
  A, 7.5 deg steps, r_end 1.0, red 180 and 45: 48 strokes, 8.4 m, 1.2 percent, hotspot 36. PASS (mouth 102 mm at the frame).
  A failures: 7.5 deg with r_end 0.7 (hotspot 46), 9 deg with r_end 0.6 (46), r0 12 (46), 5 deg with r_end 0.3 (crowded 12 percent, hotspot 98).
  B, N 48, r0 60, r_end 0.5, red 180 and 45: 42 strokes, 9.9 m, crowded 0.9 percent, hotspot 35. PASS.
  B, N 54: 2.1 percent, hotspot 40. PASS. N 60: 2.9 percent, hotspot 44. N 72: 6 percent, FAIL. N 48 with r_end 0.2: 9.4 percent, hotspot 71, FAIL.
- The hotspot is always where the lines meet the last frame at the lip. If you add anything there, pay for it with r_end or star count.
- Earlier plates failed the gate the same way and were not fixed by lifting the pen: lensed-sky r03 crowded 23.5 percent and hotspot 90 mm; isoredshift r03 19.9 percent and 68 mm; spiral r03 5.6 percent and 53 mm; graph-paper r03 5.6 percent. The owner's note on those rounds: lines were cut and stopped at invisible rims. Here there is no rim to stop at, so the only risks are the lip knot and a timid crop.
- New plate: no earlier rounds of its own.
