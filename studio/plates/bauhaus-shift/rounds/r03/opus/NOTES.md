# BAUHAUS SHIFT, r03, opus

**Idea.** Composition kept from r02. New: no form is filled with software hatch any more. Each solid on the disk is filled with
curves that belong to it, so tone turns round the hole and boundaries are real curves.

World units = mm on the 267 x 180 drawing area, origin bottom-left. Hole at (115, 88.85), 4.6 mm per M, seen 60 degrees from the disk axis.

| Element | Where | What it means |
|---|---|---|
| Hole, solid rings | centre (115, 88.85), radius 23.9, pitch 0.51 | Shadow, 3 sqrt 3 M to scale; rings are equal impact parameter. The near side of the disk hides the bottom. Darkest form. |
| Rim | closed curve round the hole | Direct image of the inner edge, r = 6M. |
| Thin arc hugging the hole | inside the rim | Second (ghost) image of r = 6M, in the pen of its own shift: red over the top and right, black where unshifted, blue at far left. |
| Red crescent | rim to x = 168.5, 20 mm wide | Gas with ln(1+z) above 0.425, filled with rays from the hole's centre (constant image angle). |
| Red shells, 16 levels | out to x = 262 | ln(1+z) = 0.20 to 0.425, step 0.015; they crowd towards the rim. |
| Blue lens | x 31 to 82 | Gas below ln(1+z) = -0.155, filled with images of circular orbits. |
| Blue lines, 8 levels | bar to rim | ln(1+z) = -0.05 to -0.155, same step as red. |
| Black blades | upper: top edge x 55-87; lower: foot x 34-89 | abs(ln(1+z)) below 0.02. Sides are the exact contours, fill is orbits, pitch 0.54 at the rim opening outwards. The upper blade ends on the orbit r = 29.6M, not at the frame; the lower stands on the rule. |
| Bar | x 0-9.2, full height | Occluder for the open blue lines; 2M wide. |
| Rule | y = 0 | Ground line. |
| Big circle | centre (124.2, 82.8), radius 82.8 | Radius 18M to scale; touches the rule exactly 2M right of the hole. Off centre for composition, so not an orbit about the hole. |
| Body | (181.7, 142.4), radius 6.4 | On that circle; lines run to its edge. Its size is not to scale. |
| Wave fan | corner (251, 0), radii 32.8 and 13.3 | The same 24 wavefronts at the longest and shortest received wavelength on the rim. |
| Measure | x 239.4-267, y 175.4-180 | Edges at 0, 2M, 3M, 3 sqrt 3 M, 6M: horizon, photon sphere, shadow, inner edge. |

**Mandates (r02).**
1. Red mass: done. Vertical hatch gone; contours crowd to the rim; the solid core is 20 mm instead of 38.
2. Hatch ends: done. Fills cross their outlines at an angle and stop 0.34 mm from the centre line, where ink nearly meets ink.
   Drawing them fully onto the outline made the gate count the outline as stacked ink (0.035).
3. Body: done. No halo; circle and red lines end on its edge.

**Balance.** Bar and lower blade (heavy, left) against the red wing and fan (right); blue lens 51 mm against red core 20 mm plus its
shells; the measure answers the fan along the right side. The quiet zone is the lower half of the big circle.

**Cuts.** Lines end on the rim, a contour, an orbit, the bar, the rule or the body, bisected onto the edge.

**White that is a choice.** Shifts between 0.02 and 0.05 (blue) and 0.02 and 0.20 (red) are not drawn; the shift there is not zero.

**Physics.** `studio/plates/isoredshift/data/physics.py` (ExactLens, iso_lines, one_plus_z); ghost from the kit lens table, order 1.

**Gate (stats.json).** PASS: 3 pens, 637 strokes, ink 20.7 m, travel 4.3 m, crowded_share 0.021, hotspot 55 mm (at the limit, in the blue fan).

**Drafts.** v1: orbit fills, nested domes in the hole, blades too pale, fail. v2: rings back, red core filled with orbits, crowding 0.067.
v3: red core as rays, step 0.015, crowding 0.034. Two small tuning renders followed (fill ends, ring pitch); the last is the final.

**Known weaknesses.** A hairline remains between fill and outline up close. Orbits meet the rule at a shallow angle at the lower
blade's foot, so the last few are short. The step had to stay at 0.015: finer red levels stack where they meet the rim.
