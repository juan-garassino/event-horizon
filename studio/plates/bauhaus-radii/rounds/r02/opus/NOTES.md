# BAUHAUS RADII, r02, opus: "in, bent, back"

One scale: 10 mm = 1 M. Sheet 26.7 x 18 M, origin at the lower left of the drawn field. No title.
The story in one path: a ray slips in over the top of the big disc, turns once around the hole, and leaves
under the same disc, on the way it came.

| element | where (M) | what it means |
|---|---|---|
| dark disc | centre (17.15, 7.4), radius 2, 0.55 mm pitch | the horizon; the darkest thing on the sheet |
| pale ring disc | centre (3.6, 7.4), radius 3 sqrt 3 = 5.196, 45 even rings (1.15 mm), cropped at left | the shadow: how wide the hole looks from far away |
| blue beam | b = 3 sqrt 3 + 0.161 k, whole upper half | parallel light, bent by exact null geodesics; passes behind the mast and goes on |
| lowest ray | b = 3 sqrt 3 | critical ray: winds onto 3M |
| returned ray | b = 5.357, leaves at y = 2.04 | turned by exactly 180 degrees; the beam spacing 0.161 was chosen so that it is the first ray above critical |
| blue circle | radius 3 | photon sphere; the mast opens exactly on it |
| mast | x = 16.6 to 17.7, full height | the occluder |
| red circle | radius 6 | last stable orbit |
| red quadrant | right of the mast, below the axis, 6M to 9.55M | the disk seen from above; tighter rings = more light emitted (Novikov-Thorne), from 2.4 mm at 6M to 0.65 mm at the peak |
| dot | on the 6M circle at -30 degrees, radius 0.44 | a body still in orbit; it sits where the fifth ray arrives |
| small dot and red spiral | dot at r = 4.335, 238 degrees, radius 0.27 | a body that lost its orbit: exact fall from 6M, 1/r = 1/6 + 2/phi^2, its last half turn |
| four flags | on the mast, y = 0 to 1.30, lengths 2, 3, 5.196, 6 | the radii; measured from the mast's axis, so the 2, 3 and 6 tips are plumb below the left edge of their circles |
| white | lower left, and the waist between the discs | quiet zones |

## The three mandates
1. **Rays let out.** Done. All rays continue to the frame or to the red quadrant (flat top edge or its 6M edge).
   Red is only below the axis.
2. **Hole darkest.** Done: shadow pitch 0.55 -> 1.15 mm, and it is now true concentric rings. Horizon pitch unchanged.
3. **Legend into structure.** Done, one change: lengths count from the mast's axis, not its left face. The tips then
   line up with the circles, and the mast hides the first 0.55 M. The 6M circle is red. The lower-left corner is
   clear except for the returned ray, which I kept: it is the strongest event on the sheet.

## Other changes
- The hole moved 0.15 M right, so the quadrant's rim at 9.55 M touches the right frame.
- The red field was a filled rectangle; it is now a shaped quadrant ending at the flux peak.
- The long plunge was cut to its last half turn and moved left, away from the blue rays.

## Declared simplifications
- The red quadrant is opaque: rays stop on it. The real disk goes on past 9.55 M; the rim marks the brightest radius.
- Its spacing has a cap (0.24 M), because the flux is zero at 6M and the rings would never start.
- Rays below the axis (the mirror half of the beam) and captured rays are not drawn.
- r is the Schwarzschild radius drawn as a flat polar radius. Dot sizes are not to scale.

## Checks
- Returned ray: turn = 2 pi in the ODE; independent quadrature of the orbit equation gives 2 pi to 3e-11.
- It leaves 5.356 M below the axis at the left frame, against b = 5.357.
- Horizon, 3M, 6M and 5.196 M drawn at the same scale.

## Gate
PASS: 3 pens (blue light, red matter, black geometry), 250 strokes, 27.6 m ink, 7.3 m travel, crowded_share 0.021, hotspot 49 mm.

## Drafts
- v1: rays released; the returned ray was arbitrary, the plunge tangled, crowding 3.1% (failed the gate).
- v2: returned ray tuned to 180 degrees, ring disc, two dots; the plunge still ran along a blue ray.
- v3: plunge moved to the white side, dot lit by a ray; the spiral grazed the mast's corner.
- final: spiral turned 16 degrees, so it crosses the 3M circle cleanly.
