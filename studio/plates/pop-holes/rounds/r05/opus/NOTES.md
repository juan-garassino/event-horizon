# POP HOLES, r05 / opus

**Idea.** One hole, one page. A round halftone print hangs behind the hole and gravity bends it: far dots stay oval, near
dots stretch into arcs, the dot exactly behind the hole becomes a ring. In front, the disk is six bold stripes of gas,
each as thick as the light that reaches us.

## Elements (mm on the 267 x 180 sheet, origin lower left; 7.3 mm per M; hole centre (117, 93))
| Element | Where | Meaning |
|---|---|---|
| Black disc | centre (117, 93), radius 37.9 | the shadow, 3 sqrt 3 M; circles 0.5 mm apart; darkest form |
| Fat black outline | x 21 to 210, y 57 to 165 | exact direct images of 6M (5 passes, inwards) and 12M (6 passes, outwards); tilt 76, camera roll 17 degrees |
| Six red stripes | inside the outline | six rings of gas, 1M wide each. They swell at the lower left, where the gas comes towards us |
| Red crescent | below the shadow | the ghost: 14 order-1 isoradials, 12M to 6M |
| Red pair over the shadow | against its upper rim | the same ghost over the top: isoradials 12M and 6.4M |
| Blue ring | radius 77 to 81 | the print's axis dot: an Einstein ring, centre line b = 10.81M |
| Blue dots, right | out to x 244, y 4 to 175 | first image of the print |
| Blue dots inside the ring, left | (62-100, 23-55) and above the crown | the same dots a second time, inverted |

Print: 21.5M behind the hole, triangular lattice 1.9M, dot radius shrinking from 0.74M on the axis to 0.50M at the rim.
Its outline is a circle of radius 5.6M centred 6.0M to the right of the axis, 6 degrees down.

**Pens.** BLACK no light, RED disk light, BLUE light from the print.
**Balance.** Heavy red lobe, lower left, against the open blue dots, right; the tilted disk against one still upright
circle. Quiet: the left corners, and the white bay between ghost and ring. Side margins 21 and 23 mm.

## Owner notes
- r01 (down) "all the same size", "some angles make no sense": one hole, one size, one angle. "Spirals", "zigzags": every
  dot is closed nested loops; no spirals, no joined hatch.
- r02 (down) "one per page please": yes. "The boundaries problem": no panels, no frame, nothing clipped by the page. The
  dot field ends on the lensed image of a circle. "45 degree zig zag": no straight hatch anywhere.
- r03 and r04 have no vote or feedback file, and no round has marks.json, so there were no boxes to answer. Since the two
  votes are on the panel pages, I kept the one-hole idea of r04 and recomposed it.

## Critique r04
1. **Refill the red disc with isoradials: done.** Stripes sit on the six mid isoradials (6.5M to 11.5M). Inner passes close into pointed
   crescents. Triangles, chevron ridges and the seam are gone.
2. **Compose the sky: done, one point argued.** The dots are fewer (about 30 in the print) and shrink with distance. They end
   on a true curve, but not one centred on the hole: concentric would have run off the top and bottom of the sheet or
   been symmetric. The quiet zone is therefore at the left and inside the ring, not at the right.
3. **Clean the meetings: done.** Dots and ring passing behind the disk close along its edge with a 0.8 mm gap. Dots cut in two are
   not printed. The thin red line is now two exact isoradials.

## Cuts
Only one cause: a line passes behind the opaque disk. This applies to the shadow circles and the ghost lines, which stay open there.

## Physics
- Disk images: quadrature of the orbit equation, against the kit tables at 60 and 80 degrees (6.5M, 8.5M, 12M): median
  difference at most 0.0012M, maximum 0.15M (direct, 6.5M; r01 NOTES.md traces that kind of gap to the table).
- Einstein ring: orbit integration 10.8136M, independent quadrature 10.8138M.
- Flux and redshift from `eventHorizon/physics`; along the 8.5M ring the brightest point has 24 times the faintest.
- Simplifications: stripe thickness is a compressed scale (flux to the power 0.8, soft limit 4 mm, never under 0.48 mm or
  over the ring width less 1.15 mm), normalised per stripe, so it compares places along a stripe, not one stripe with
  another. Ghost flux and further images of the print are not drawn. The print is imaginary.

## Gate
PASS: 3 pens, 342 strokes, ink 28.0 m, travel 8.2 m, crowded_share 0.018, hotspot 54 mm (limit 55, little headroom).

## Drafts
- v1: eight dense stripes, ring cut by the page (FAIL, crowding 0.141, hotspot 93).
- v2: print closer, ring whole; dots thin, one cut by the page (FAIL, crowding 0.060).
- v3: fatter dots, five stripes; ragged red tips, one dot still cut (PASS).
- render.png: six stripes with pointed tips, print turned so every dot is whole.

## Weak points (the three revisions were used)
- The red is lighter than in v3 or r04: at the right each stripe is two lines, so it reads as outline, not solid. To push it, raise
  `FULL` (4.0) and lower `GAP` (1.15).
- The shadow has a thin white sliver just below the disk, near (127, 71), where circles run almost along the disk's edge.
- The plate no longer shows six angles, as the brief's title says; the owner's "one per page" outranks it.
