# BAUHAUS SHIFT, r05, opus

**Idea.** The composition the owner voted up (r02, r03) is kept: red side, blue side, black hinge, hole, great circle, wave fan.
New: nothing coloured is cut any more. Every shift line is a complete petal that grows from the disk's inner edge and returns
to it, and tone comes from the contours themselves. The left bar is removed.

World units = mm on the 267 x 180 drawing area, origin bottom-left (add 15 for the sheet). Hole at (115, 90), 4.6 mm per M,
disk seen 60 degrees from its axis.

| Element | Where | What it means |
|---|---|---|
| Hole, black rings | x 91 to 139, y 76.6 to 113.8 | Shadow, radius 3 sqrt 3 M = 23.9 mm to scale; its foot is hidden by the near side of the disk. Closed rings, pitch about 0.55: the darkest form. The rings are tone, not a measured quantity. |
| Rim | closed curve round the hole | Direct image of the disk's inner edge, r = 6M. |
| Thin red and blue arc on the hole | inside the rim | Second image of that same edge, in the pen of its own shift. |
| Red petals, 31 | rim to x = 249.4, y 57 to 140 | Contours of ln(1+z) from 0.2125 to 0.688. |
| Blue petals, 12 | x 3.7 to rim, y 79 to 111 | Contours of ln(1+z) from -0.139 to -0.194, step 0.005. |
| Black blades | upper: 6M to 22M; lower: 6M to 35.5M | Unshifted light, abs(ln(1+z)) below 0.032. Sides are the two exact contours; the fill lines and the ends are lensed orbits of the disk. |
| Great circle | centre (115, 90), radius 90 | A circular orbit of 18.6M round the hole, in the plane facing us, lensed at the same scale. |
| Body | (181.9, 150.2), radius 7 | Travels on that orbit. Its size is not to scale. |
| Ground line | y = 0 | Carries the circle and the fan. |
| Wave fan | pole (222.9, 0); red radius 44.1, blue 17.9 | The same 26 wavefronts at the longest and the shortest wavelength received from the inner edge. Its left end stands under the right end of the circle, x = 205. |

Pens: red = received longer than emitted, blue = shorter, black = unshifted, the hole and the furniture. No type.

**Spacing law.** The red step is 0.0075 for the first three lines, then widens smoothly to about 0.022 near the rim, only as much
as is needed to keep neighbours about 0.67 mm apart. Blue keeps a constant 0.005. So line density must not be compared between pens,
and the red is not strictly equal-step.

**Critique of r04, three mandates.**
1. Coloured cores: done. Inset loops are gone, both lobes hold only true contours, no chevrons. Constant step is met in blue but not
   in red: at a constant 0.0075 the gate fails badly (draft v1, crowded_share 0.19), and at 0.015 the lobe goes thin (draft v2).
2. Native ends: done. Blue starts at -0.139 because that contour already closes on the sheet. Blades end on orbits and are filled with
   orbits. I did not end both on one orbit: the upper stops at 22M, inside the great circle, the lower runs to 35.5M as the poster's weight.
3. Orbit and right side: done, with one difference. The orbit is now centred on the hole; I kept a plane facing us rather than the
   disk's, because the perfect circle against the tilted disk is the Bauhaus move. The body moved to lie on it. Fan enlarged from
   45 to 62 mm wide. The hole's foot is closed rings, no stubs.

**Owner's marks (r03).**
1. "this is weird rays" (sheet x 124-182, y 61-118): no rays or fill there, only shift contours that crowd toward the hole.
2. "this is weird" (sheet x 33-111, y 80-119): the ribbed lens is gone, only nested blue contours remain.

**Owner's words.** "the parallel lines" (r02): the bar, the largest block of straight lines, is removed. The blades are filled with
curved orbits; the lower one still has long, nearly parallel arcs. "Trims": no curve ends at the sheet edge or at a mask.

**Depth.** The lower blade, on the near half of the disk, hides the orbit. The coloured contours are treated as transparent.

**Balance.** The heavy lower blade (left) against the red lobe and the fan (right); the upper blade against the body.
Quiet zones: the lower right of the circle and the two upper corners.

**White that is a choice.** Shifts between the blades and the first petals are not drawn; the shift there is not zero.

**Physics.** `studio/plates/isoredshift/data/physics.py` (ExactLens, iso_lines, one_plus_z); second image from the kit table, order 1.

**Gate (stats.json).** PASS: 3 pens, 337 strokes, ink 15.9 m, travel 1.7 m, crowded_share 0.022, hotspot 55 mm.

**Drafts.** v1 constant 0.0075 step, hole filled by depth (lumpy). v2 constant 0.015, short blades (too light). v3 long lower blade,
smoothed hole, orbit clipped wrongly at the foot. v4 orbit fixed, still over the gate. Final: spacing opened, blade arcs stop 0.35 mm
from the outline's centre line (0.05 mm of paper with a 0.3 mm pen).

**Known weaknesses.** The hotspot sits at the limit, where the hole's foot, the rim and the red roots meet. The blank ring between
hole and rim is true (no disk inside 6M) but remains bare paper.
