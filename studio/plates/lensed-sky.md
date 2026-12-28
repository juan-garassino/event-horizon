# LENSED SKY — the hole shows you the whole sky twice

**Essence:** An empty sky ruled with a globe grid, seen past a black hole: the lines swerve round it, and inside the swerve the entire sky appears a second time, mirrored and squeezed against the shadow. There is no disk and no light source; the only subject is what gravity does to straight, evenly spaced lines.

## The true thing

**The phenomenon**
1. A ray that passes the hole keeps turning. What you see at angle theta from the hole comes from a different point of the sky.
2. The one sky point exactly behind the hole is smeared into a circle, the Einstein ring.
3. Outside the ring lies one complete, stretched image of the whole sky. Between the ring and the shadow lies a second complete image, mirrored.
4. A third and further images exist, but they all fit between the second image and the shadow edge, in a band under 2 mm wide on these plates.
5. Inside the shadow no sky light arrives: blank paper.

**Equations** (M = 1, static observer at finite radius ro, sky at infinity; all in `studio/plates/lensed-sky/data/physics.py`)

| Quantity | Formula | Function |
|---|---|---|
| Impact parameter of a ray with periastron P | b^2 = P^3 / (P - 2) | `b_of_P` (same as `expr_b` in `eventHorizon/physics/geodesics.py`) |
| Viewing angle from the hole's centre | sin(theta) = b sqrt(1 - 2/ro) / ro | `theta_of_b` |
| Shadow edge | the same with b = 3 sqrt(3) = 5.196 | `Sky(ro).shadow` |
| Total swept angle, observer to infinity | Phi = 2 sqrt(P/Q) [2K(k) - F(zeta_inf, k) - F(zeta_o, k)] | `sweep_P`, `Sky.sweep(theta)` |
| with | Q^2 = (P-2)(P+6); k^2 = (Q-P+6)/(2Q); sin^2 zeta_inf = (Q-P+2)/(Q-P+6); sin^2 zeta_o = (Q-P+2+4P/ro)/(Q-P+6) | Luminet eq.13, `expr_q`, `expr_k`, `expr_zeta_inf`, `expr_u` in `geodesics.py` with r = ro |
| Rays looking outward (theta > 90 deg) | Phi = integral from 0 to 1/ro of du / sqrt(1/b^2 - u^2 + 2u^3) | inside `Sky` |
| Image of a sky point at angle B from the point behind the hole, page azimuth psi | first image: Phi = pi - B at psi. Second image: Phi = pi + B at psi + pi | `Sky.image(vectors, order)`, order 0 or 1 |
| Einstein ring | Phi = pi | `Sky(ro).ring` |
| Page position | stereographic: R = 2 tan(theta/2) at azimuth psi | `stereo` (looking at the hole), `stereo_out` (looking away, x mirrored) |

The repo has no sky deflection of its own: `calculate_light_bending_angle` in `geodesics.py` is only the weak-field 4/b. Never use it here. The disk tables and `Lens` are not needed either; from the kit you need only the colours and `finish` (called by `scripts/studio_render.py`).

The projection matters: under stereographic projection every circle on an unlensed sky is drawn as a true circle. So **every departure from a circular arc on these plates is gravity, not camera distortion**.

**Simplifications allowed**
- Leave out the third and higher images. The shadow line stands for them.
- Draw only a regular subset of the grid in the second image (for example every sixth parallel). The subset must be a uniform step taken from the lines already drawn in the first image.
- Leave out brightness and colour shift of the sky.

**What would make it a lie**
- Changing the spacing of the sky lines to suit the page. The grid is uniform in degrees on the sky; all unevenness on paper is the result.
- A second image that is a plain copy or a scaled copy. It must come from `order=1`.
- Lines entering the shadow, or lines that radiate out of the shadow edge as if attached to it.
- Any disk, glow, spin or lopsided shadow. This is Schwarzschild: the shadow and the Einstein ring are exact concentric circles.
- Drawing the Einstein ring as a line of the grid. It is not a line on the sky. It shows as the gap between the two images.

**What people commonly get wrong**
- They stop at "space is dented" and forget the second sky.
- They think lines run into the hole. They do not: a generic closed circle on the sky has a **closed** curve as its first image and another **closed** curve as its second. Neither ever touches the shadow. Loose ends near the shadow are always a computing error. Earlier rounds had them (see Build notes).
- They confuse the shadow (b = 5.196) with the horizon (r = 2).

## One glance

Every line of the sky is there twice: once bent around the hole, and once more, mirrored, as a loop pressed against its edge.

## Direction A

**The current.** You face the hole from 12 M. The sky is ruled like a sheet of music and the page is full of it.

- **Pen draws:** one family of parallels only (small circles about one tilted axis), no meridians. The first image is a field of long black lines running frame to frame, parting around the hole. The second image is six closed red loops: a nest of crescents above the shadow and a nest below it. One parallel is blue in both images.
- **Encoding:** position = the exact lens map. Line spacing = local stretching of the sky, since the lines are 5 degrees apart on the sky everywhere. Pen = which image. The tone (dense left and lower right, open round the ring) comes out of the map; do not add any.
- **Composition:** shadow radius 36 mm, centred at page (190, 112) mm, right of centre. The mass is the shadow and its red nest. The Einstein ring radius is 64 mm; the clear moat just inside it, with the shadow disc, is the shaped quiet zone. The black field runs off all four sides.
- **View:** ro = 12, shadow half-angle 23.28 deg, ring 40.21 deg. Axis tilt 70 deg from the line of sight, page direction 115 deg. No disk, so inclination and disk extent do not apply.
- **Lines:** parallels at 2.5, 7.5, ... 177.5 deg in black. Second image: 17.5, 47.5, 77.5, 107.5, 137.5, 167.5 deg. Trace 77.5 deg in blue: its first image runs from the left frame edge, dips under the hole and climbs to the right edge; its second image is the outermost loop round the shadow.
- **Room for the designer:** tilt, page direction, hole position and size, which line is traced, black step from 4 to 6 deg. The baseline is a floor to improve on, not the finished plate.

## Direction B

**The porthole.** You hang at 4 M, just above the photon sphere, and turn your back to the hole. The shadow now covers so much of the view that it surrounds you: the whole universe is a round window, and the blank paper around the window *is* the black hole.

- **Pen draws:** the complete globe grid, parallels and meridians with both poles in view, as a black globe in the middle of the window (first image). Around it, squeezed into the rim, a few red parallels of the second sky. Then the single black line of the shadow edge. One parallel is blue in both images.
- **Encoding:** position = the exact lens map, projected with `stereo_out`. Crowding toward the rim = compression of the sky. Pen = which image. **Every line on the plate is a closed curve; nothing is cut anywhere, not even by the frame.**
- **Composition:** window radius 89 mm centred at page (110, 105), so it nearly fills the height and sits left. The black globe ends at 67.6 mm from the centre (the Einstein ring); the red sky fills 67.6 to 87.9 mm. The quiet zone is the bare right third of the sheet. Leave it empty: it is the hole. The globe's axis leans, so the figure is not symmetric.
- **View:** ro = 4, shadow half-angle 66.72 deg measured from the hole, so the window is 113.28 deg in half-angle; ring at 81.79 deg from the hole. Axis tilt 112 deg, page direction 65 deg. No disk, so inclination and disk extent do not apply.
- **Lines:** black parallels every 15 deg from 15 to 165, plus 6 great circles through the poles (12 meridians, 30 deg apart). Second image: parallels at 15, 45, 75, 105, 135, 165 deg only. Trace 75 deg in blue.
- **Room for the designer:** ro from 3.5 to 5, axis, window left or right, parallels every 10 to 20 deg. A tested alternative that also passes: ro = 3.5, window centre (187, 105), page direction 115, black parallels every 10 deg, second image at 20, 50, 80, 110, 140, 170.

## Cut policy

A line may end in one place only: **the page frame** (15 mm margin), and only in Direction A's first image. Measured on the baselines: A has 20 open black strokes, all 40 ends on the frame; its 6 second-image loops and the shadow are closed. B has no open stroke at all.

- Nothing ends at the shadow, because no first or second image reaches it. Smallest clear gap: 0.78 mm in A, 1.24 mm in B.
- There is no occlusion in this plate. Do not mask, do not lift the pen for spacing, leave `spacing` at 0 in every layer.
- No scraps: if a line only clips a corner of the frame for less than about 8 mm, move the hole by a few millimetres or shift the whole grid. Do not delete that one line. (Shortest in baseline A: 8.7 mm.)
- **Crowding is solved by choosing fewer lines on the sky, uniformly**: a coarser step for the second image, never a chopped line. The rules, from scans of trial layouts for Direction A, plus Direction B where noted:
  - Second image at a 30 deg step passed in every layout tried (shadow radius 32 to 56 mm, ro 12 to 20, tilt 64 to 76, black every 5 deg). At 25 deg everything passed from 36 mm up. At 20 deg only some layouts pass, and only at about 50 mm or larger. At 15 deg nothing passed (best 7%).
  - No meridians in the second image. There every family runs parallel to the shadow edge, so two families lie on top of each other (best result with two families: 12% of ink crowded, against a limit of 3%).
  - Direction B: no more than 8 great circles through the poles in the first image. With 9, the pole went over the 45 mm hotspot limit.

## Pens

1. **Black `#111111`**: the first image of the sky, and the edge of the shadow.
2. **Red `#c8102e`**: the second image of the sky, the light that went round the other side.
3. **Blue `#1f4fb4`** (optional, recommended): one single parallel, drawn in both images. It lets the eye find the same line twice, which is the whole point of the plate. One line only.

In r02 and r03 red meant "meridian". That told the viewer nothing about the hole and is dropped.

## Forbidden

- Labels, arrows, axes, light-ray diagrams, a "source" and "lens" sketch, a funnel or dented-sheet grid.
- An accretion disk, stars, dots, or hatching added for mood. Tone comes only from the mapped lines.
- The grid axis pointing straight at the hole: it gives concentric circles and spokes, a dartboard.
- A dead-centre hole in A, or a dead-centre window in B.
- An exaggerated or softened deflection.
- A repeat of r03: centred hole, black parallels and red meridians both drawn to the shadow, a pinched red knot at each pole, and curves chopped in a ragged halo.
- The single near-circular red curve of r03 at the Einstein ring (a meridian passing almost exactly behind the hole). It reads as a drawn ring.
- Filling B's empty third, or drawing a decorative frame round either plate.

## Build notes

**Verified baselines.** Both were run through `scripts/studio_render.py` exactly as below. Put the file at `studio/plates/lensed-sky/rounds/rNN/<line>/piece.py`; the import path depends on that depth. Header for both:

```python
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
from physics import *
from lens import BLACK, RED, BLUE
```

Direction A:

```python
def piece():
    sky = Sky(12); ax = axis(70, 115); box = frame(sky, 36, 190, 112)
    lat = np.arange(2.5, 180, 5); img = lambda d, k: stereo(*sky.image(circle(ax, d), k))
    first = [img(d, 0) for d in lat]; second = [img(d, 1) for d in lat[3::6]]
    layers = [("shadow", BLACK, [shadow_edge(sky)]), ("first image", BLACK, first), ("second image", RED, second)]
    return {"layers": [(l, c, on_page(q, box)) for l, c, q in layers], "bounds": box}
```

Direction B:

```python
def piece():
    sky = Sky(4); ax = axis(112, 65); box = frame(sky, 89, 110, 105, stereo_out)
    lat = np.arange(15, 180, 15); img = lambda v, k: stereo_out(*sky.image(v, k))
    first = [img(circle(ax, d), 0) for d in lat] + [img(v, 0) for v in meridians(ax, 6)]
    second = [img(circle(ax, d), 1) for d in lat[::2]]
    layers = [("shadow", BLACK, [shadow_edge(sky, stereo_out)]), ("first image", BLACK, first), ("second image", RED, second)]
    return {"layers": [(l, c, on_page(q, box)) for l, c, q in layers], "bounds": box}
```

To add blue: take the traced parallel out of both lists and pass both of its images as a third layer. This does not change the gate numbers.

| Plate | Gate | Crowded share (limit 0.03) | Hotspot mm (limit 45) | Strokes | Ink m |
|---|---|---|---|---|---|
| r02 curator | FAIL | 0.121 | 30 | 47 | 2.7 |
| r03 curator | FAIL | 0.235 | 90 at (142.5, 132.5) | 70 | 6.9 |
| Baseline A | PASS | 0.017 | 22 | 27 | 4.9 |
| Baseline B | PASS | 0.021 | 31 | 24 | 5.6 |

**What went wrong before** (only r02 and r03 are in the repo; r01's files were not kept, and no critic has scored this plate yet)
- r02: a sparse grid floating in the page, second-image lines broken into dashes by automatic pen lifting. The owner's "some of them are cut" applies directly.
- r03: the frame was filled, which was right; keep that. But the map was blanked for b < b_c + 0.42, which is only 124 deg round the second sky. The remaining 56 deg was thrown away, so every loop that should have closed ended in a stub. That is the ragged halo.
- r03 used contour lines of latitude and longitude on a pixel grid. Contours break where two meridians cross and near the shadow. Do not contour: map each sky circle directly with `Sky.image`, which gives one clean closed curve.
- r03 combined the deflection for an observer at infinity with a sky angle for one at 55 M. That is a fair approximation far out (1.7 deg off at b = 30) but wrong for close observers. The new module is exact at any ro > 3.

**Numbers for layout** (radii as multiples of the shadow radius on paper, looking at the hole)

| ro | shadow deg | ring deg | ring / shadow | inner edge of second image / shadow |
|---|---|---|---|---|
| 6 | 45.00 | 61.89 | 1.447 | 1.0158 |
| 8 | 34.23 | 51.49 | 1.566 | 1.0180 |
| 10 | 27.69 | 44.87 | 1.675 | 1.0197 |
| 12 | 23.28 | 40.21 | 1.776 | 1.0210 |
| 15 | 18.81 | 35.24 | 1.917 | 1.0224 |
| 20 | 14.27 | 29.83 | 2.128 | 1.0241 |
| 30 | 9.63 | 23.71 | 2.491 | 1.0260 |

**Traps**
- Keep every parallel at least 2 deg away from both `tilt` and `180 - tilt`. A parallel at exactly `tilt` passes through the point behind the hole; its two images then join at the ring and the plotter draws a straight chord across the shadow.
- Always pass strokes through `on_page(strokes, bounds)`. First-image loops can run to enormous radii off the page and `lens.finish` would take minutes on them.
- Get `bounds` from `frame(sky, radius_mm, cx, cy, project)` so that the page scale and the hole position are what you asked for.
- Do not thin the points of a loop: the tips of the red crescents are sharp and need the default 20001 samples.
- `lens.finish` fits `bounds` into the 267 x 180 mm drawing area and centres any slack; `frame` returns exactly that shape, so do not alter its output.

**Checks.** `OMP_NUM_THREADS=1 uv run python studio/plates/lensed-sky/data/physics.py` runs `check()`: swept angle against direct integration of u'' = -u + 3u^2 (largest difference 3e-6 rad); the repo's tested eq.13 objective on our rays for the direct and ghost orders (residual 2e-15) and `impact_parameter` (3e-5 M); weak-field limit 4/b + 15 pi/(4 b^2); strong-field logarithmic limit; flat limit; image-to-sky round trip; circles staying circles without gravity.

**Before handing in,** look at the render at full size for: any loose end that is not on the frame, any straight chord, red loops that do not close, and any scrap in a corner.
