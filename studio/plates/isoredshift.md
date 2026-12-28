# ISOREDSHIFT IN TWO PENS — where the disk's light is pulled red and where its motion wins it back to blue

**Essence:** Every point of the disk's image has one colour shift, set by two things only: how deep the gas sits (gravity, always red) and how far left or right of the hole it appears (motion, blue on the approaching side, red on the receding side). The lines of equal shift, blue pen and red pen, show the tug of war: red holds more ground than blue, and the line of no shift is pushed off the hole into the approaching side.

## The true thing

1. Gas on a circular orbit of radius r (M = 1) is seen with `1+z = (1 + x sin i / r^1.5) / sqrt(1 - 3/r)`, where `x = b sin(alpha)` is the HORIZONTAL image coordinate of the kit (`Lens.image` returns `(b sin alpha, -b cos alpha)`), b is the impact parameter and i is the inclination measured from the disk's rotation axis (0 = face-on; "80 degrees" is nearly edge-on). This is Luminet 1979 eq. 19.
2. The denominator is gravity plus time dilation of the orbit: always red, `sqrt 2` at the inner edge r = 6, tending to 1 far out. The numerator is Doppler: `r^-1.5` is the orbital angular velocity and `-x sin i` is the photon's angular momentum about the disk axis per unit energy. It depends on the image point only through x, for every image order. So on the vertical line through the hole (x = 0) there is no Doppler at all, only gravity.
3. Consequence: the no-shift line (1+z = 1) is NOT the vertical axis. It lies at `x = -(1 - sqrt(1 - 3/r)) r^1.5 / sin i`, which tends to `-1.5 sqrt(r) / sin i`: an open, parabola-like curve entirely on the approaching side, running off to infinity. Red owns the axis, the whole receding side and a strip of the approaching side.
4. The topology changes with inclination. 1+z along the inner edge runs 0.7208 to 2.1076 at 80 degrees, 0.8167 to 2.0117 at 60 degrees, 1.0778 to 1.7506 at 30 degrees. Above about 38 degrees blue reaches the inner edge and every level between those limits ENDS on the inner edge, at `x = (Z/sqrt 2 - 1) 6^1.5 / sin i`. Below about 38 degrees the inner edge is all red, the no-shift line floats clear of the hole (its vertex at x = -9.84, r = 8.85 for 30 degrees), and the blue levels are closed loops round a bluest point (1+z = 0.9547 at r = 30.2, image point (-31.2, 0.8) for 30 degrees).
5. All shifts fade outward but slowly: Doppler falls as `1/sqrt(r)`, gravity as `1.5/r`. At 80 degrees on the node line 1+z is 2.07, 1.60, 1.34, 1.18, 1.09 on the receding side and 0.757, 0.787, 0.834, 0.885, 0.930 on the approaching side at r = 6, 10, 20, 50, 160. The lines do not stop at any rim; they leave the page.

Which function supplies what:
- 1+z: `eventHorizon/physics/fast_geodesics.py: redshift_vec(r, alpha, incl, mass, b)` (scalar twin `disk_physics.py: redshift_factor`). The kit's `Lens.flux(n, alpha, r)` returns it as its second value. The x form is `one_plus_z(r, x, incl)` in `studio/plates/isoredshift/data/physics.py`, asserted equal to `redshift_vec` to 1e-12; `x_of_level(Z, r, incl)` is its exact inverse.
- b(alpha, r), the lens map: Luminet eq. 13 through `geodesics.py: impact_parameter` / `fast_root` and `fast_geodesics.py: build_impact_table`; in the studio, the tables in `studio/tables/wide{30,60,80}_n0.npz` read by `studio/kit/lens.py: Lens`. Exact reference solver: `disk_physics.py: calc_impact_parameter_exact`.
- New physics (in `data/physics.py`, with `check()`), two repairs to the lens map that this plate needs:
  - Where eq. 13 has no periastron root (near side of the direct image at small r: 16 % of the 80-degree table, 4 % of the 60-degree table, none at 30 degrees) the package and the tables fall back on the Newtonian ellipse `b = r sin(gamma)`. The exact value for a ray that reaches infinity without a turning point solves `gamma = integral_0^{1/r} du / sqrt(1/b^2 - u^2 + 2u^3)`, `cos(gamma) = cos(alpha) / sqrt(cos^2(alpha) + cot^2(i))`. `ExactLens` replaces those cells (largest change 0.22 M; the kink it leaves on the inner edge is the corner visible in r03 at the bottom of the shadow). Checked: the quadrature agrees with `calc_impact_parameter_exact` to 4e-7 wherever eq. 13 does have its root, and with flat space as r grows.
  - The kit interpolates the table bilinearly in 1-degree steps. At 80 degrees one degree of alpha near the node line is 5.8 degrees of disk azimuth, and the bilinear value is off by up to 0.166 M (0.9 mm at Direction A's scale): the faceted loop tips of r01 to r03. `ExactLens.b` uses an interpolating bicubic spline through the same table values (error 0.0004 M against the eq. 13 solver at half-degree points).
- Contours: `iso_lines(L, levels)` traces them on the (alpha, r) grid of the lens map and sends them through `L.image`. Every point is checked to carry its level to 2e-3 with r and x recomputed from the point itself.

A simplification may drop: flux, temperature, the ghost image's own contours (the visible ghost band is 0.3 to 0.4 M wide, no room for a line family), any shift below the first level of the law. It may crop the field anywhere with the page frame.

It becomes a lie if: lines are smoothed, gridded in image space or masked (r03 did all three, which rounded off loop ends that in truth run onto the inner edge); the no-shift line is drawn straight or through the hole's centre; blue and red are made mirror images; the level law differs between the two pens; a line stops at r = 50 or r = 160 inside the page; anything is drawn between the inner edge and the hole as if gas emitted there (nothing orbits stably inside r = 6; eq. 19 diverges at r = 3); spin or frame dragging is suggested.

What people get wrong: that the split is left/right symmetric (gravity breaks it); that the shadow or the axis is where the shift vanishes; that the approaching side is all blue (near the hole even the approaching gas is red when seen at low inclination); that the pattern is fixed (below about 38 degrees it changes topology); that contour crowding is "data" to keep (at 80 degrees it is foreshortening by cos i = 0.17, not a steeper shift).

## One glance

One side of the disk comes toward you and one goes away, and the hole reddens both: red takes more than half the picture, and the line where the two cancel bends away from the hole into the blue side.

## Direction A

**The tilt, completed (80 degrees, wide disk).** The continuation of r01 to r03: Luminet's own view, now exact, off-centre and run to the frame.

- The pen draws: the inner edge of the disk (black, one closed line, `L.image(0, ANG, 6 + 1e-6)`); the no-shift line (black, two branches from the inner edge to the top and bottom of the frame); about 8 to 9 blue and 12 red isoredshift lines. Every blue and red line starts ON the inner edge and either returns to it (the nested lobes on each side of the hole) or leaves through the frame.
- Position: the true image plane, both axes at one scale (about 5.3 mm per M). Pen: sign of the shift. Density: the level law of the Cut policy, so spacing reads as "how fast the shift changes" with equal steps near zero. Angle and length: not encoded, they are what the lens map gives. The feet of the lines on the inner edge are a ruler: foot abscissa is linear in the level.
- Composition: the hole left of centre and below the middle, about 36 % from the left and 38 % from the bottom (world window about x -18 to 32, y -12.8 to 20.9). The red lobes sweep right and fill the long side; the blue lines fan to the left edge; the black line leans up and left. The mass is the knot of feet on the left flank of the hole, where every level between 0.72 and 2.11 lands. The quiet zone is the upper right, between the widest red lines, plus the empty interior of the inner edge; keep both clean.
- Inclination 80 degrees, table `wide80` (disk 6 M to 160 M). The r = 160 rim must lie outside the window on all four sides (image extents of that rim: x +-161, y -27.8 to +43.3).

## Direction B

**The blue island (30 degrees, wide disk).** The same law seen from high above, where the topology is different and no line has to end at all except at the frame and at the inner edge.

- The pen draws: the inner edge (black, a near-circle about 14 M across); the no-shift line (black, one open parabola-like curve from the top frame to the bottom frame, passing 9.8 M to the left of the hole's centre without touching it); about 6 blue lines, the inner ones closed loops round the bluest point, the outer ones open to the left frame; about 22 red lines, those below 1+z = 1.0778 passing the hole on its left without touching it (packed between the hole and the black line) and leaving through the frame, the rest hanging on the inner edge as nested loops on the receding side.
- Position: the true image plane at one scale (about 2.7 mm per M). Pen: sign. Density: the same level law as A with its own step. The count itself is the message: the blue pen runs out at ln(1+z) = -0.046 while the red pen goes on to +0.56, twelve times deeper.
- Composition: the hole right of centre, about 72 % from the left and 42 % from the bottom (world window about x -72 to 28, y -28.3 to 39.1), with the red loops cropped by the right, top and bottom frame. The mass is the red packing between the hole and the black line. The quiet zone is the blue basin filling the left half: few, wide loops. The bluest point sits near the page centre and must stay unmarked (no dot, no cross).
- Inclination 30 degrees, table `wide30` (disk 6 M to 160 M; rim extents x +-161, y -139 to +141, far outside any sensible window).

## Cut policy

A line may end in exactly three places.
1. **The page frame** (15 mm margin; `finish` clips there). Lines that reach r = 160 must do so outside the frame: assert that the four window corners are inside `L.outer`.
2. **The inner edge of the disk**, which is the rim of the dark centre in this plate: the gas stops at r = 6, so a contour ends exactly on the black inner-edge line, touching it, with no gap and no overshoot. This is where the physics ends the line, not a mask. Do not stop 1.5 mm short (r01's mandate is withdrawn by the owner's feedback) and do not round a loop off before it reaches the edge (r03).
3. **Declared occlusion, optional, one case only:** if the ghost of the inner edge is drawn in the gap (black, `L.image(1, ...)` of r = 6), it ends where the direct disk covers it (`L.covered`), and those ends lie on the inner-edge line.

Nothing else. No `spacing`/`retrace` lifting in `finish` (leave `spacing=0`), no mask by radius, no smoothing, no dashes. Closed loops are drawn closed in one stroke.

Crowding is solved by the level law, not by cutting. Levels are equal steps of a sinh ladder in the log shift s = ln(1+z), the same for both pens: `s_k = d sinh(k h) / h`, k = +-1, +-2, ..., with k = 0 the black line. Near zero the steps are equal (d); at strong shift they grow, which is exactly what the foreshortened near side needs. Uniform steps cannot work at 80 degrees: with steps of 0.04 the gate measured 18 % crowding and neighbouring lines 0.14 mm apart. If the gate still complains, raise d or h, or enlarge the scale; never trim a line. A level whose whole loop is shorter than 20 mm on paper is dropped whole (it happens next to the blue minimum in B).

## Pens

- **Blue (`BLUE`):** 1+z < 1, light arriving bluer than emitted; the approaching side where motion beats gravity.
- **Red (`RED`):** 1+z > 1, light arriving redder; the receding side and everything gravity wins.
- **Black (`BLACK`):** what has no shift sign: the no-shift line 1+z = 1 and the inner edge of the disk (and, if used, the one ghost line). Nothing else is black.

## Forbidden

- A legend, colour bar, axis, tick, number, label, arrow, or a dot at the bluest point: schematic.
- Uniform steps of 1+z (r01 to r03), image-space `griddata` + `gaussian_filter` contours, the `rd > 6.4` mask, automatic pen lifting: the repeat of earlier rounds and their faults.
- The finite 6 M to 50 M disk with a drawn outer rim (r01, r02), or any outer rim line.
- The hole dead centre; a left/right mirror composition (r03 centred the hole at x = 0).
- Filling the dark centre with hatching, a photon-ring glow of many circles, or a solid shadow.
- A third line family (isoradials, flux isophotes, a polar grid) under the contours: this plate is one field, two signs.
- A straight or vertical no-shift line; blue and red drawn with different level laws; any Kerr motif (D-shaped shadow, dragging swirl).
- For B: a round bullseye. The red loops are eccentric and squeezed on the approaching side; if they look concentric the lens map or the window is wrong.

## Build notes

Import (the kit folder is already on the path under `scripts/studio_render.py`):

```python
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))    # studio/plates/isoredshift/data
from lens import *
from physics import ExactLens, shift_field, iso_lines, edge_range, min_gap, one_plus_z, x_of_level
L = ExactLens(80, wide=True)            # or ExactLens(30, wide=True); a drop-in Lens
field = shift_field(L)                   # (alpha, r, Z), about 1 s
lines = iso_lines(L, levels, field=field)   # {level: [world polylines]}; pass every polyline whole to the layer
```

`OMP_NUM_THREADS=1 uv run python studio/plates/isoredshift/data/physics.py` runs `check()` (about 5 s, "all checks passed").

Level ladder: `k = np.arange(1, 60); s = d * np.sinh(k * h) / h; red = np.exp(s[s < np.log(zmax)]); blue = np.exp(-s[s < -np.log(zmin)])` with `zmin, zmax = field[2].min(), field[2].max()`.

Expert prototypes (inner edge + no-shift line + ladder, nothing else), all through `finish(..., bounds=WIN)` and `gate.py`:

| direction | window (x0, y0, x1, y1) | mm/M | d, h | lines | ink | crowded | hotspot | gate |
|---|---|---|---|---|---|---|---|---|
| A, 80 | (-18.0, -12.81, 32.0, 20.90) | 5.34 | 0.016, 0.26 | 9 blue + 12 red | 4.6 m | 2.2 % | 26 mm | PASS |
| A, 80 | (-20.0, -13.48, 30.0, 20.22) | 5.34 | 0.018, 0.25 | 8 + 12 | 4.5 m | 2.1 % | 26 mm | PASS |
| A, 80, r03's scale | (-30.24, -19.42, 41.76, 29.12) | 3.71 | 0.025, 0.277 | 7 + 10 | 3.5 m | 2.5 % | 24 mm | PASS |
| A, 80 | r03's window | 3.71 | 0.03, 0.15 | 8 + 13 | 4.0 m | 4.0 % | 28 mm | FAIL |
| B, 30 | (-72.0, -28.31, 28.0, 39.10) | 2.67 | 0.0065, 0.13 | 6 + 23 | 5.7 m | 1.7 % | 33 mm | PASS |
| B, 30 | (-70.0, -30.34, 30.0, 37.08) | 2.67 | 0.007, 0.13 | 6 + 23 | 5.4 m | 2.0 % | 32 mm | PASS |
| B, 30 | (-96.2, -43.82, 33.8, 43.82) | 2.05 | 0.009, 0.12 | 4 + 22 | 4.7 m | 3.4 % | 36 mm | FAIL |

Gate limits: crowded share 3 %, hotspot 45 mm per 5 mm cell, 400 strokes, 3 pens. The passing A rows sit at 2.1 to 2.5 %, so there is little room: the closest neighbours are the blue lines along the near side (0.67 to 0.75 mm) and, in B, the red lines between the hole and the black line (0.64 to 0.7 mm). `min_gap(p, q) * scale` measures any pair before rendering.

Earlier rounds and their numbers:
- r01 (disk 6 to 50 M, uniform levels): contours pinched into two knots left of the shadow, red lines chopped into dashes by the mask, faceted outer tips, no ghost. The "knots" are the true feet of the levels on the inner edge; they stay, but the ladder keeps the feet apart (foot spacing in x is 10.6 M per unit of 1+z at 80 degrees).
- r02 (same disk): the drawing stops at the drawn r = 50 rim with stubs along it. Owner: lines cut, and held inside the disk boundary when they want to go further.
- r03 (disk to 160 M, lines to the frame, uniform steps of 0.02, 44 lines): gate FAIL, crowded 19.9 % of ink (1634 mm), hotspot 68 mm at (162.5, 122.5) just right of and below the shadow, 64 strokes, 8.2 m of ink. Also: hole centred; blue loops closed short of the inner edge by smoothing and the r > 6.4 mask; kinks on the bottom of the inner edge at x about +-5 from the ellipse fallback. Not yet critiqued.

Other facts worth having:
- Window aspect must be 267 : 180 for `bounds` to map onto the drawing area exactly; `win = lambda cx, cy, w: (-cx*w, -cy*w*180/267, (1-cx)*w, (1-cy)*w*180/267)` puts the hole at fraction (cx, cy) from the left and bottom.
- Inner edge extents: 80 degrees x +-7.32, y -1.04 to 6.67; 30 degrees x +-6.99, y -5.48 to 7.35. Critical circle (true shadow rim) b = 3 sqrt 3 = 5.196.
- On the axis below and above the hole (x = 0), 1+z = 1/sqrt(1 - 3/r): 1.414, 1.195, 1.085, 1.031, 1.010 at r = 6, 10, 20, 50, 160, at every inclination.
- 30 degrees: level 0.96 is a closed loop spanning x -69.8 to -18.3, y -11.6 to 13.4; 0.965 spans x -109.6 to -15.6; 0.97 already leaves the r = 160 table. The no-shift line meets the r = 160 rim at x = -38.1.
- The ghost tables (`n1`) are the kit's own and unrepaired; the optional ghost line is the only use allowed here. Visible ghost band above the hole: b from 5.26 to about 5.7 at 80 degrees.
- 60 degrees also passes (window (-37.8, -25.48, 52.2, 35.19), d = 0.02, h = 0.2: 7 + 13 lines, crowded 1.6 %), should a later round want a third view; it has the 80-degree topology.
