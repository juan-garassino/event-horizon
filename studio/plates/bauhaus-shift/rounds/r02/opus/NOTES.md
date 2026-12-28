# BAUHAUS SHIFT, r02, opus

**Idea.** Kept from r01: the disk is split by a solid shape that is itself physics, the gas whose light arrives unshifted.
New: an L of black (bar and rule) holds the sheet, and each colour now has one solid body with a few open lines around it.

World units = mm on the 267 x 180 drawing area, origin bottom-left. Hole at (115, 88.85), 4.6 mm per M, seen 60 degrees from the disk axis.

| Element | Where | What it means |
|---|---|---|
| Black bar | x 0-9.2, y 0-180, 17 lines | Occluder: every open blue line ends on its edge x = 9.2. Width 2M, the horizon radius to scale. |
| Base rule | y = 0, x 0-267 | Composition. Bar, lower blade and wave fan stand on it; the big circle touches it at x = 124. |
| Black blade, two wedges | top edge x 48-87, foot x 34-89, tips on the rim | Disk region with abs(ln(1+z)) < 0.02. Its sides are the exact contours, one stroke each, hatch 0.47 mm inside. |
| Blue panel, 11 levels | between bar and blade | Isoredshift lines, ln(1+z) = -0.05 to -0.15, step 0.01. |
| Solid blue lens | x 21-88, left of the rim | Gas with ln(1+z) below -0.15. Lies in front of the big circle. |
| Red shells, 10 levels | right, out to x = 262 | Same law, same step, ln(1+z) = 0.20 to 0.29. All close on the sheet. |
| Solid red body | from the rim to x = 201 | Gas with ln(1+z) above 0.29. Bigger than the blue one, as the truth is: 1+z on the rim runs from 0.817 to 2.01. |
| Rim | closed curve round the hole | Direct image of the inner edge, r = 6M. |
| Black dome (even rings) | centre (115, 88.85), radius 23.9 | The shadow, 3 sqrt 3 M to scale, cut below by the near side of the disk. |
| Thin outline round the dome | inside the rim | First-order (ghost) image of r = 6M, closed on the dome's foot. |
| Big circle | centre (124, 82.85), radius 82.8 | Radius 18M to scale. The centre is 9 right and 6 below the hole for composition only, so it is not an orbit about the hole. |
| Dot | (181.5, 142.4), radius 6.4 | A body on that circle, hiding it and two red shells with 1.3 mm of clear paper. Size not to scale. |
| Wave fan | corner (251, 0), radii 32.8 red and 13.3 blue | 24 wavefronts of the same light, pitch 0.68 mm x (1+z), at the largest and smallest 1+z on the rim. |

Pens: red = received longer than emitted, blue = shorter, black = unshifted, the hole and the furniture. No type.

**The three mandates.**
1. Blue body and edge: done. Step cut from 0.015 to 0.01 for both pens, 7 lines became 11 and the lens is about twice as long; open lines
   end on the drawn bar. The bar runs the full height, not y 40-154 as asked, so that it shares the top edge and the rule with the blade.
2. Clean wedges: done, single contours with the hatch inside. The sides curve slightly because the contours do; I did not straighten them.
3. Bullseye and core: done. Circle moved 9 right and 6 down, rule and dot moved with it, ghost arcs closed.

**White that is a choice.** Shifts between 0.02 and 0.05 (blue) and 0.02 and 0.20 (red) are not drawn. The shift there is not zero.

**Physics.** `studio/plates/isoredshift/data/physics.py` (ExactLens, iso_lines). Cuts are bisected onto each edge.

**Gate (stats.json).** PASS: 3 pens, 760 strokes, ink 26.3 m, travel 10.2 m, crowded_share 0.006, hotspot 52 mm.

**Drafts.** v1: 1M bar, rule 7 mm above the frame, crowding fail. v2: 2M bar, everything stands on the frame, blue too thin, hotspot 56.
v3: bigger blue lens, hotspot 64 where red lines bunch on the rim. Final: solid red starts at 0.29, which removes the bunching; circle goes behind the blue lens.

**Known weaknesses.** Vertical hatch leaves a thin uneven white sliver where the rim and the red tip run vertical (near x 88, 147, 201).
The hatch-to-outline gap shows as a hairline up close; closing it would count as stacked ink at the gate.
