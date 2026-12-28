# ONE LAP (arcs-orbits, r01, opus)

Orbiters on circular orbits leave one start line together. The clock is stopped when the innermost stable orbit
(6M) has closed exactly one lap. Each arc is the path run so far; its end is where the orbiter is now.

Physics (exact, M = 1): angle run = T r^(-3/2), T = 2 pi 6^(3/2); own time / far time = sqrt(1 - 3/r).
Checked by integrating the geodesic equations separately at the four timed radii: laps 1, 1/2, 1/4, 1/8 and
elapsed far time agree to about 1e-14.

## Elements (scale 7.14 mm per M; sheet mm from top left; hole centre at 89.3, 141.4)
| Element | Where | Meaning |
|---|---|---|
| Solid black disc, radius 14.3 mm | hole centre | horizon, 2M |
| Rust triple ring with small disc | radius 21.4 mm, disc at 298 deg | photon orbit 3M: 2.83 laps in the same time. The three turns are fanned 1.1 mm apart so they can be seen; the true radius is the middle one |
| White ring with 24 ticks | radius 21 to 43 mm | no stable orbits between 3M and 6M; ticks are 1/24 lap, long at the quarters |
| Petrol arcs, 1.67 mm pitch (0.234M) | from the start line anticlockwise | the share sqrt(1 - 3/r) of each path: time the orbiter lived |
| Solid rust horn, 0.56 mm pitch | leading end of every arc | the rest: time lost to the far clock; 29 % at 6M, 17 %, 10 %, 6 % at 24M |
| Four black discs | (132, 141), (21, 141), (89, 33), (211, 20) | orbiters at 6M, 9.52M, 15.12M, 24M. Periods double each time, so they stand at 1, 1/2, 1/4, 1/8 lap: on the axes and the diagonal by physics |
| Black triple tracks | through the petrol field | paths run by those bodies |
| Thin black arcs | lower half and upper left | the rest of their laps, still to run |
| Start line and block bar, 3.6 mm deep | y = 141.4, from 6M to the right edge | common start; also the radial scale, blocks 2M long |
| ONE LAP, 2.6 mm single-stroke caps | (210, 188) | only lettering |

## Pens
Petrol = time lived, rust = time lost, black = hole, bodies, orbits and scale. Muted, as the canon asks.

## Cuts
Arcs end on the start line, on the lived/lost curve, on the front curve, at the clear ring round a disc, or at the
frame (right and bottom crops are deliberate). Hatch ends sit 0.22 mm inside the drawn curves so ink does not stack.

## Departure from the canon
RADIAL DATA-VIZ asks for scale labels and a legend; the task and the owner's rule allow at most one tiny title.
The ticks and the 2M block bar stay, the numbers and legend are left out.

## Gate
PASS: 3 pens, 586 strokes, 25.4 m ink, 22.4 m travel, crowded_share 0.010, hotspot 52 mm (limit 55, on the hole).

## Drafts
v1: ragged lived/lost edge, title crossed an orbit, crowded 0.034 (fail). v2: both edges drawn, photon body and
start rule added. Final: hatch brought closer to the edges, remaining-lap arcs touch the bar.
