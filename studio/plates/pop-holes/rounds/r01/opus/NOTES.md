# POP HOLES, r01 / opus

**Idea.** Pop prints slip out of register: the flat colour misses the outline. Here the slip IS gravity. Red is the disk
as straight light would print it; the fat black contour is where its light really arrives. Face-on they almost
agree; at 80 degrees the outline has climbed right off its colour. Six prints of one hole, the tilt is the variation.

## Pens
- BLACK, light as it arrives: exact direct isoradials 6M and 12M as fat contours (3 passes, 4 on the hero, 0.5 mm
  apart, starting on the exact curve); solid shadow of radius 3 sqrt 3 M, rings at 0.55 mm; frames.
- RED, straight light: the flat-space ellipse of the same 6M-12M disk, hatched 45 degrees at 0.8 mm.
  On the two negative panels the plate is inverted: red everywhere except that ellipse.
- BLUE, light moved by gravity: Ben-Day dots on a strict 45 degree lattice, only where the bent disk leaves the red;
  dot size = observed flux in 4 classes (cuts at 0.35, 0.8, 1.6 of the face-on peak). The approaching side is left.
  Also the ghost image (order 1 isoradials, 6M-12M).

## Placement (mm on the 267 x 180 sheet, origin lower left)
| Tilt | Panel x, y | Hole centre | mm per M | Plate |
|---|---|---|---|---|
| 80, hero | 0-176, 69.5-180 | 104, 109 | 7.0 | positive; right tip breaks out over gutter, frame and red block, to x about 196 |
| 70 | 180-267, 69.5-180 | 225, 137 | 2.95 | negative, red ground, calm lower half |
| 0, 20, 40, 60 | four panels of about 65, y 0-65.5 | mid-panel, 32 | 2.3 | 20 is negative, the others positive |

Gutters 4 mm. The four small prints share one scale and one centre line, so only the tilt changes. No title, no labels.

## Cuts
Curves end at the inner frame, behind the disk (which passes in front of shadow and ghost), or at a 0.5 mm knock-out beside
black. The hero carries a 1.6 mm white halo over the red panel. Red never enters the opening of the lensed disk
(declared mask), so the inner part of the red ellipse is not shown there. Dots are whole: one that would touch a black
contour is not printed. The hero's ghost is cropped by its lower frame. On the front edge, isolated shadow arcs under 3 mm are dropped.

## Physics
`ray_table` integrates the Schwarzschild orbit equation for any tilt (needed for 0, 20, 40, 70, which have no table).
Against the kit tables (30, 60, 80 degrees; r = 6M, 12M; orders 0, 1) the median difference is at most 0.0013M and the maximum
0.02M, except for r = 6M direct near the sides at 60 and 80 degrees, where it is 0.22M. There the kit table is the one that is off:
at 80 degrees, alpha 83, the target angle is 0.96603; the table's b = 4.936 gives 0.9130 by independent quadrature, this
piece's b = 5.158 gives 0.96603. Cause: `build_table.py` falls back to the flat-space ellipse for rays with no periastron root.
Redshift and flux come from `eventHorizon/physics/fast_geodesics.py`.

## Gate
PASS: 3 pens, 1448 strokes (limit 1500, little headroom), crowded_share 0.002, hotspot 50 mm, ink 40.3 m, travel 15.9 m.

## Drafts
- v1: triple frames, all positive, red over black (gate FAIL, crowding 0.189).
- v2: negatives and the break-out added; loose red lines inside the rings (FAIL, 0.040 and 1735 strokes).
- v3: opening cleared of red (PASS); dots had tick marks, shadow centres were open, ghost stubs.
- render.png: those three fixed.

## Known weak points
The smallest dots read as open circles, not solid dots. Pop's yellow is left out because of the three-pen limit.
