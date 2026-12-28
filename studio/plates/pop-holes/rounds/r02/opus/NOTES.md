# POP HOLES, r02 / opus

**Idea.** A comic page: one hole, six tilts, in reading order (0, 20, 40, 60, then 70, 80 degrees). Each panel frames it
differently, and the last disk breaks out of its panel into the night next door. The colour slip is gravity: red is where
straight light would print the disk, the fat black outline is where its light arrives.

## Placement (mm on the 267 x 180 sheet, origin lower left; gutters 4 mm; one long gutter at y 114-118)
| Tilt | Panel x, y | Hole centre | mm per M | Framing |
|---|---|---|---|---|
| 0 | 0-64, 118-180 | 16, 135 | 4.15 | target bleeding off left and bottom |
| 20 | 68-111, 118-180 | 89.5, 171 | 3.3 | shadow hangs from the top, only the front rim seen, white below |
| 40 | 115-185, 118-180 | 142.5, 140 | 2.9 | cropped left and bottom, white corner upper right |
| 60 | 189-267, 118-180 | 250, 140 | 4.6 | pushed right, the bright approaching side is the subject |
| 70 | 0-64, 0-114 | 30, 82 | 3.4 | night: black ground, shadow is bare paper; solid black below |
| 80, hero | 68-267, 0-114 | 133.5, 52 | 6.35 | left tip breaks out to x 50; ghost arcs close at y 2; quiet white right of x 217 |

The two left panels share their edges, and so do the 20 degree panel and the hero on the left; right edges are flush.

## What each mark means
- BLACK: exact direct isoradials 6M and 12M (hero 5 passes, others 4 at 0.47 mm, first pass on the exact curve; one line in
  the night panel); shadow of radius 3 sqrt 3 M in rings at 0.55 mm; night, verticals at 0.55 mm; frames.
- RED: only the flat-space 6M-12M disk, hatched 45 degrees at 0.62 mm, in all six panels.
- BLUE: only bent light. Dots where the image of the disk leaves the flat disk, three sizes = observed flux (cuts at 0.55
  and 1.3 of the face-on peak); order-1 ghost isoradials from 12M to 6M.

## Critique r01
1. Lower row recomposed: done, and moved to the top so that the tilts read in order.
2. One meaning per pen: done. Red grounds are gone; the panel swap is now black.
3. Weight: outlines are about 2.2 mm (hero) and 1.7 mm wide, three dot sizes, no strays, ghost arcs closed.
   Deviation: passes are 0.47 mm apart, not touching. Under 0.45 mm the gate counts long runs as stacked ink. The PNG draws
   the pen thinner (about 0.22 mm) than the real 0.3 mm, so the bands look more striped there than they should on paper.

## Cuts
Lines end at a panel edge, behind the disk, or at a knock-out of about 0.5 mm beside black. The hero has a 1.6 mm white halo.
Hatches are joined into serpentines, so their edges are closed. Red is not shown inside the opening of the lensed disk, and
only the 12M edge of the ghost is drawn there (declared mask). At 0 degrees more of the ghost lines are kept.
The night panel's shadow is empty on purpose: a negative print, shaped by the black around it.

## Physics
`ray_table` integrates the Schwarzschild orbit equation. Against the kit tables (30, 60, 80 degrees; 6M, 12M; orders 0, 1)
the median difference is at most 0.0013M and the maximum 0.02M, except 0.22M for 6M direct at 60 and 80 degrees;
r01 NOTES.md traces that to a fallback in `build_table.py`. Redshift and flux come from `eventHorizon/physics`.

## Gate
PASS: 3 pens, 618 strokes (r01 had 1448), crowded_share 0.002, hotspot 50 mm, ink 45.2 m, travel 11.0 m.

## Drafts
- v1: ghost cropped, 40 degree panel weak, dot radii looked like clock hands. v2: ghost closed; seam visible in the shadows.
- v3 = the deliverable. Concentric shadows, serpentine hatches.
- v4: thicker outlines and hook-free dots, but the hero outline (6 passes) broke the red band at the front of the disk
  and thinned the dots. Rejected; the three revisions were used, so v3 was restored unchanged.

## Known weak points, for the next round
- 60 degrees: the outer contour is tangent to the left frame. v4's framing fixes it (centre 246, 140; 5.0 mm per M).
- Dots have a small inner hook where rings join. v4's `dot` fixes it, at about 200 more strokes.
- One medium dot sits among small ones on the hero's right shoulder: it is a real flux threshold, but looks like a slip.
