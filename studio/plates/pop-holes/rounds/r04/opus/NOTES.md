# POP HOLES, r04 / opus

**Idea.** One hole, one page, and the Ben-Day screen is now the page itself. A flat sheet printed with equal round dots on a
strict lattice hangs behind the hole, and gravity bends the print. The one dot exactly behind the hole arrives as a
complete ring, half hidden by the disk. Far from the hole the dots relax back towards round.

## Elements (mm on the 267 x 180 sheet, origin lower left; 7.3 mm per M; hole centre (108, 90))
| Element | Where | Meaning |
|---|---|---|
| Black disc | radius 37.9 at the centre | the shadow, 3 sqrt 3 M; rings pass behind the disk. Darkest form |
| Fat black outline | x about 12 to 201, y about 54 to 162 | exact direct images of 6M (5 passes) and 12M (6 passes), 0.47 mm apart; tilt 76, camera roll 17 degrees |
| Red band | inside the outline | the disk's light. Loop pitch 0.5 mm (most observed flux, lower left) to 1.0 mm (least): beaming as tone |
| Red crescent | below the shadow, down to y about 34 | the ghost: 14 order-1 isoradials, 12M to 6M. Over the top only its 12M edge, a hairline |
| Blue ring | radius 82.5 to 86.0 | the dot of the print exactly behind the hole: an Einstein ring, b = 11.54M |
| Blue dots outside the ring | to the edges | first image of the print (sheet 25M behind the hole, lattice 1.9M, dot radius 0.62M) |
| Blue dots inside the ring | between ring and ghost | the same print a second time, inverted and shrinking inwards |

**Pens.** BLACK no light, RED disk light, BLUE light from the printed sheet. **Page ratio.** Hole at 0.40 of the width.
**Balance.** Heavy dense red lobe at lower left against the wide field of open dots at right; the diagonal disk against a
still, upright circle. White is kept around the shadow and between ghost and dots, where the image is empty or too fine for a dot.

## Owner notes
- r01 "all the same size", "some angles make no sense", "spirals", "zigzags": one hole, so one size and one angle; dots are
  closed nested loops, not spirals; no hatch.
- r02 "one per page please": yes. "the boundaries problem": no panels, no frame, no clipping window. Dots that would cross
  the page edge are not printed. A line ends in one case only: where it goes behind the opaque disk.
- r02 "45 degree zig zag": every fill is made of its own curve family (loops, isoradials, circles).
- r03 has no vote and no marks at the time of writing; there are no marks.json files on this plate.

## Critique r03
1. Counterweight: done with the blue field and the ring. The proposed small holes were NOT drawn: the owner asked for one
   hole per page, and unexplained small bodies are ruled out in STUDIO.md.
2. Twin dots as punchline: replaced. The same idea (one thing seen twice) is now carried by the whole print, and one dot
   becomes the big circle the critic asked for, as a real image rather than a construction line.
3. Ghost end caps: gone, its lines run up to the disk's outline. Dots are larger; specks thinner than 0.72 mm half width are dropped.

## Physics
- Disk images: `ray_table`, quadrature of the Schwarzschild orbit equation (from r03), checked against the kit tables at 60 and 80
  degrees: median difference at most 0.0015M, maximum 0.15M (direct, 6.5M; see r01 on the table). Flux and redshift from
  `eventHorizon/physics`.
- Printed sheet: the orbit equation is integrated from a distant camera to the plane 25M behind the hole. Checked against
  the independent quadrature at five points: ring 11.5358M against 11.5362M, largest difference 0.0023M.
- Simplifications: the red pitch is a clipped, smoothed function of flux, not a linear scale; images of the print beyond
  the second are not drawn; ghost flux is not encoded; the sheet is imaginary, a test pattern.

## Gate
PASS: 3 pens, 831 strokes, ink 44.8 m, travel 17.7 m, crowded_share 0.015, hotspot 53 mm.

## Drafts
v1: ring too big, cut by the page; disk red too pale (gate FAIL, hotspot 56). v2: ring grazed the crown, hooked caps on
hidden dots (FAIL, 56). v3: ring and disk rescaled, dots slide under the disk (PASS). render.png: stray dots removed.

## Known blemishes (the three revisions were used)
- One grazed dot on the crown, near (94, 162), still prints as broken crumbs. Fix: skip an occluded dot when the
  visible part is much thinner than the whole dot.
- The innermost shadow ring fell to the 4 mm minimum length, leaving a 1 mm white pupil. Fix: minimum 3 mm.
- The dot lattice is mirror-symmetric about y = 90; `TURN` rotates it if a livelier field is wanted.
