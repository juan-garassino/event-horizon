# BAUHAUS SHIFT, r01, opus

**Idea.** The reference splits blue from pink with a vertical bar. Here the split is a solid shape taken from the
physics: the black blade is the part of the disk whose light arrives unshifted. Blue lies on one side of it, red on the other.

World units = mm on the 267 x 180 drawing area, origin bottom-left. Hole at (117, 92), 4.6 mm per M, seen 60 degrees from the disk axis.

| Element | Where | What it means |
|---|---|---|
| Black blade (two wedges, solid) | top edge x 52-89, bottom edge x 34-92, narrowing to the rim near (95, 92 +/- 15) | Disk region with abs(ln(1+z)) < 0.02. Its curved edges are the exact contours -0.02 and +0.02. It hides the orbit circle. |
| Red wings, 21 loops | right, out to x = 264 | Isoredshift lines, ln(1+z) = 0.20 to 0.50, step 0.015. All close on the sheet. |
| Blue wings, 7 loops | left; the outer 4 leave by the frame | Same law, same step, ln(1+z) = -0.08 to -0.17. Fewer loops because blueshift reaches only 1+z = 0.817, while redshift reaches 2.01. |
| Solid red crescent, solid blue lens | against the rim, right and left | The most shifted gas: ln(1+z) above 0.50, and below -0.17. |
| Rim | closed curve round the hole | Direct image of the inner edge, r = 6M. |
| Black disc (even rings) | centre (117, 92), radius 23.9 | The shadow, 3 sqrt 3 M to scale. Its lower edge is cut because the near side of the disk passes in front; 1.3 mm of paper is left along the rim. |
| Thin arc hugging the disc | inside the rim | First-order (ghost) image of r = 6M. |
| Big thin circle | centre (117, 92), radius 82.8 | The orbit r = 18M seen face-on, same scale (a plan view, not its lensed image). |
| Dot | (178.5, 147.4), radius 6.4 | A body on that orbit. Position to scale, size not. It hides the circle and the outer red loop with a 1.3 mm margin. |
| Wave fan | corner (251, 9.2); red radius 32.8, blue 13.3 | 24 wavefronts of the same light, pitch = 0.68 mm x (1+z), at the largest and smallest 1+z on the rim. The right edge lines up with the red wing. |
| Base rule | y = 9.2, x 117-267 | Composition only: tangent to the orbit circle, carries the fan. |

Pens: red = received longer than emitted, blue = shorter, black = unshifted, the hole and the furniture. No type.

**Physics.** Lens map and contours from `studio/plates/isoredshift/data/physics.py` (ExactLens, iso_lines).
No red or blue lines are drawn between the blade and the first wings (abs ln(1+z) 0.02 to 0.08 blue, 0.02 to 0.20 red).
That paper is left white by choice; the shift there is not zero.

**Cuts.** Lines end on the frame, the rim, the blade, or the margin round the dot; bisected onto the edge, not sampled.

**Gate (stats.json).** PASS: 3 pens, 280 strokes, ink 17.3 m, travel 3.5 m, crowded_share 0.021, hotspot 52 mm.

**Drafts.** v1: vertical hatch, 16M circle, crowding fail. v2: outlined blade, circle hidden by the blade, crowding fail (0.046).
v3: rings for the disc, fan aligned right, base rule, PASS; ghost arc was chopped. Final: ghost arc whole, blade in two serpentine strokes.

**Known weakness.** The serpentine turns make the blade edges finely toothed (about 0.5 mm). v3's separate hatch lines were
crisper. Next round: draw both contours as outlines and stop the hatch 0.46 mm short of them.
