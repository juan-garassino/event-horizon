# BAUHAUS SHIFT, r04, opus

**Idea.** The r02/r03 composition is kept (r03: thumbs up, "overall is going well"). New: every solid on the disk, and the bar,
is filled with closed echoes of its own outline, and the body rides a real orbit.

World units = mm on the 267 x 180 drawing area, origin bottom-left. Hole at (115, 88.85), 4.6 mm per M, seen 60 degrees from the disk axis.

| Element | Where | What it means |
|---|---|---|
| Hole, solid rings | centre (115, 88.85), radius 23.9, pitch 0.52 | Shadow, 3 sqrt 3 M to scale. Rings are equal impact parameter; the near side of the disk hides their feet. Darkest form. |
| Rim | closed curve round the hole | Direct image of the inner edge, r = 6M. |
| Thin arc hugging the hole | inside the rim | Second image of r = 6M, in the pen of its own shift. |
| Red solid | rim to x = 186.5 | Gas with ln(1+z) above 0.335. |
| Red shells, 10 levels (innermost edges the solid) | out to x = 262 | ln(1+z) = 0.20 to 0.335, step 0.015. |
| Blue solid | x 31 to 83, against the rim | Gas with ln(1+z) below -0.155. |
| Blue lines, 8 levels (innermost edges the solid) | bar to rim | ln(1+z) = -0.05 to -0.155, same step. |
| Black blades | top edge x 48-87; foot x 34-89; tips on the rim | abs(ln(1+z)) below 0.02, unshifted light. Sides are the exact contours. |
| Orbit | x 25.6 to 192, y 0 to 166.7, touches the rule | One revolution of a bound geodesic round the hole (p = 16.4M, e = 0.13), in the plane facing us, lensed at the plate's scale. |
| Body | (169.2, 137.6), radius 6.4 | Travels on that orbit. An orbit here does not close (its far point advances about 90 degrees a turn); the two ends meet behind the body. Its size is not to scale. |
| Bar | x 0-9.2, full height | Occluder for the open blue lines; 2M wide, the horizon radius. |
| Rule | y = 0 | Ground line for bar, blade, orbit and fan. |
| Wave fan | corner (235.1, 0); red radius 31.9, blue 12.9 | The same 22 wavefronts at the longest and shortest received wavelength on the rim. |

Pens: red = received longer than emitted, blue = shorter, black = unshifted, the hole and the furniture. No type.

**Owner's marks (r03).**
1. "this is weird rays" (sheet x 124-182, y 61-118): the radial spokes in the red crescent are gone. The solid is now nested crescents, all closed.
2. "this is weird" (sheet x 33-111, y 80-119): I read this as the cross-ribs in the blue lens. They are gone; it is now nested lenses,
   which carry on the blue contours around it.

**Owner's words.** "the parallel lines" (r02): the bar's stripes became nested bars and the blades nested blades. Long runs inside the bar
are still parallel, since the bar's own sides are. "Every body explained": r03's circle was off centre and not an orbit; it is now.

**Mandates (r03 critique).**
1. Red body: done. It reaches x = 186.5 (sheet 0.68, not 0.73, so it does not outweigh the hole). Echoes of the whole outline
   instead of arcs opening to the right, because of the owner's fill rule.
2. Blade ends: done. Flat top level with the bar, flat foot on the rule, no short dashes.
3. Striped box: removed, corner left empty.

**Depth.** The orbit passes in front of the upper blade (which parts to let it through, 1.1 mm each side) and behind the lower one, as a plane
facing us must cut the tilted disk. The coloured lines are treated as transparent, so the orbit stays visible across the lower ones.

**Fan.** Mirrored: blue left, red right, as on the disk. Its red edge closes the sheet's bottom right corner; the arcs end on a drawn upright.

**Balance.** Bar and lower blade (heavy, left) against the red solid, its shells and the fan (right). The body answers the upper blade.
Quiet zones: the lower half of the orbit and the top right corner.

**Boundaries.** Still cut rather than native: the open blue lines at the bar, and the blades at the top margin and the rule.
The hole's lower rings stop at the rim, 0.3 mm from its centre line, so pen ink meets ink.

**White that is a choice.** Shifts between 0.02 and 0.05 (blue) and 0.02 and 0.20 (red) are not drawn; the shift there is not zero.

**Physics.** `studio/plates/isoredshift/data/physics.py` (ExactLens, iso_lines, one_plus_z); second image from the kit table, order 1;
orbit from the Schwarzschild relation dphi/dchi = 1/sqrt(1 - (6 + 2e cos chi)/p), integrated numerically.

**Gate (stats.json).** PASS: 3 pens, 254 strokes, ink 21.9 m, travel 4.5 m, crowded_share 0.010, hotspot 53 mm.

**Drafts.** v1: hole filled with echoes of its cut outline (read as a helmet), body touching the outermost red line.
v2 = final: rings back in the hole, body moved down to sit clearly over the red lines, echo pitch tuned so each core closes.

**Known weaknesses.** The fold where echoes meet makes a visible chevron in the red solid. The hole's rings meet the rim at a shallow
angle at the very bottom, leaving a hairline there.
