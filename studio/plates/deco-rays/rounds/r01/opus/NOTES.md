# DECO RAYS, r01 / opus

**One line:** a lamp stands under a black hole; its sunburst bends into a spire, inside a stepped tower.
**Canon:** Art Deco (sunburst fan, ziggurat border, nested chevrons, exact spacing, symmetry). Gold, black, one jewel tone. No lettering.

Units M = 1, scale 10.18 mm per M, hole at (0, 0). Sheet x -13.11..13.11, y -10..7.677.

| Element | Where | Meaning |
|---|---|---|
| Hole | black spiral disc, centre (0, 0), radius 2 | the horizon, to scale; the darkest form |
| Lamp | gold half disc at (0, -10) on the foot of the sheet | the youngest fronts of one flash |
| Crimson bud | 27 rays inside +-27.69 deg of the lamp | light that falls in; ends exactly on the horizon |
| Gold beams | equal steps of 5.36 deg at the lamp, hatched beams alternating with white ones that carry one ray | light that escapes; beam edges are exact null geodesics |
| Hatching of the beams | one line every 0.08 M of coordinate time | the light front itself, so spacing tightens where light runs slow |
| Spire | first gold beam, from the critical ray outward, closing at (0, 7.057) | light passing both sides meets itself behind the hole; the fronts join as chevrons |
| Orbit circle | radius 6 | innermost stable orbit; passes exactly through the inner corners (+-4.576, 3.881) and level with the step above |
| Body | black disc at (5.733, -1.769), radius 0.434 | orbits at 6M, at the closest approach of the third beam's central ray; just wide enough to stop the beam |
| Missing beam | upper right | the body's shadow; the twin beam at left shows what is missing; this breaks the symmetry |
| Stepped tower | outer half widths 3, 3 sqrt 3, 8, 10.7, 13.11; tops 7.677, 6.62, 4.501, 1.4, -2.6 | the frame; second step is the critical impact parameter; the top rests on the spire's apex; other steps are placed by eye |

## Cut policy
Captured rays end on the horizon. Escaping light ends on the inner line of the tower or on the body. Light is drawn only until
it crosses the axis behind the hole, where it meets its mirror twin (first arrival); later, crossing light is left out.
The near-critical crimson pair also meets on that axis. Tower lines run off the foot of the sheet.
Hatching starts where a beam is wide enough to hold it (about 2 mm); nearer the lamp only the edge rays are drawn.

## Exactness
Rays: x'' = -3 b^2 x / r^5 with dt = dl / (1 - 2/r), Schwarzschild coordinates, RK4; sin(psi) = b sqrt(1 - 2/10) / 10 at the lamp.
Check: the apex agrees with an independent quadrature of the orbit equation (7.0566 M by quadrature, 7.057 M drawn).
Known limits: the turns that join neighbouring hatch lines are pen economy, not physics; the renderer rounds them slightly.

## Gate
See stats.json: PASS. 3 pens, 95 strokes, 32 m of ink. Limits: crowded 3 %, hotspot 55 mm; measured about 1.5 % and 50 mm.

## Drafts
v1: wavy beam edges, body in a white gap casting no visible shadow. v2: ray-edged beams, body moved to eclipse one beam.
v3: sheet fitted to the spire's apex, cleaner hatch ends. Final: second step level with the 6M circle.
