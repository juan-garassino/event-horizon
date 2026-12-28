# THE PEACOCK (deco-disk, r04, opus)

Canon: Art Deco, no title. 1 M = 6.4 mm. Coordinates in mm from the sheet's top-left. Hole centre (146.9, 119.8).
Disk 6M to 20M seen at 60 degrees, camera rolled 13 degrees clockwise.

## Idea
Rounds 1 to 3 put Deco ornament around the same hat. Here the Deco motif IS the disk. The flat disk is paved with one
peacock scale, 6 rows of 20, the same shape in every row (a similarity in ln r and azimuth). The exact lens then
does the rest: it lifts the far half behind the hole into a standing fan and folds the near half small below it.
A scale that looks tall or squat was the same scale on the disk; the difference is the view and the bent light.

## Elements
| element | where (mm) | what it means |
|---|---|---|
| Black sun | x 114-180, y 87-140 | the shadow, 3 sqrt 3 M, as far as the disk's near inner edge leaves it visible; darkest form, loops about 0.5 mm apart |
| Gold wing, solid | x 18-128, y 28-165 | scales whose light arrives raised in energy (1+z < 1 at the heart of the scale) |
| Crimson wing, open | x 96-279, y 22-188 | scales whose light arrives lowered in energy. The border between the wings follows the zero-shift curve, scale by scale; it is not the vertical axis |
| Loops in a scale | everywhere | observed flux: mean distance 0.64 mm x (peak / flux)^0.6. Compressed, not to scale |
| Bare inner row | round the hole | the disk's light vanishes at 6M, so this row is nearly empty |
| Paper ring | between sun and inner row | the gap inside 6M, where there is no disk |
| Crimson crescent | hugging the sun, thickest at its two feet | ghost image: the whole disk again, 6M to 20M, folded to 0.7 mm at the top and about 3.6 mm at the feet. The rest is hidden by the near disk |

**Balance.** Small dense gold on the left against a larger open crimson on the right; the black sun is the pivot, and the
roll raises gold and lowers crimson. Calm areas: the paper ring, the open right wing, and the corners.
**Proportions.** Rows grow by one ratio, (20/6)^(1/6) = 1.222. Sun, inner edge and rim are 3 sqrt 3 : 6 : 20.

## Owner's notes and marks
- r03 "just putting some art deco style in the same shape": new shape, new view, motif and physics are one thing.
- r03 box (70-290, 4-103) "is not balance and makes no sense": stepped crown, beams and central pillar all removed. That
  area now holds only the lifted far half of the disk.
- r02 "the stepes top": no steps anywhere.
- r02 box (3-112, 88-168) "why they trimed?" and r01 "parallel": every stroke on the sheet is a closed curve (checked
  in render.svg: 0 open strokes of 455). No clipping, no parallel hatch, no zigzag. A scale is filled with smaller copies
  of itself; neighbours share their arches, so rows meet without a cut.
- Unexplained bodies: all dots removed.

## The critic's three changes (r03)
1. Gold real mass on the left, open on the right: done, with loops instead of ticks. Mean distance runs from about 0.65 mm
   to about 3 mm. Where loops would stack at the foot of a bright scale, one or two are left out.
2. Corner fan at the main scale: not done, the fan is gone. A second picture needed a caption; the equal scales
   now tell the same story inside one picture.
3. Finish the boundaries: done. No spots, no cut rails, and the ghost is a closed crescent.

## Physics
`Lens(60, True)` table, splined. Direct rays below 3 sqrt 3 M, which the table only approximates, are solved by
quadrature. Fifteen direct points checked against an independent orbit integral: worst error 6e-5 rad.
Simplifications: one flux and one shift per scale, read at its heart; the paper gaps between scales are drawing, not
gaps in the gas; the pattern is painted on the disk and ignores orbital shear. The ghost is all crimson: its light is
lowered over most of it, but at the left foot the gas inside 9M is raised by up to 4 %.

## Known limits
The bottom corners of the sun leave a visible fold in its loops. The hole sits near the middle of the sheet; the tension
comes from the roll and the two unequal wings. Gate margin on crowding is small.

Gate: PASS, exit 0. pens 3, strokes 455, ink_m 22.9, travel_m 3.6, page_used 0.66, crowded_share 0.028, hotspot_mm 52.

Drafts: v1 (level, loops by distance: shard-like hearts), v2 (self-similar loops, rolled; too few), v3 (dense, larger;
touched the right margin, crowded 0.042), v4 (more contrast; crowded 0.039). Final: v4 with the foot rule, centred.
