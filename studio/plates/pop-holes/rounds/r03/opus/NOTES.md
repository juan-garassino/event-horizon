# POP HOLES, r03 / opus

**Idea.** Owner on r02: down, "one per page please, the boundaries problem is here! why we have this 45 degree zig zag".
So the comic page is gone: one hole, one page. Pop's Ben-Day screen is now printed ON THE DISK, a strict lattice of round
dots, and gravity bends the print. Every dot arrives twice: once directly (red), once round the back (blue).

## The zig-zag, and what replaced it
It came from a 45 degree hatch over the page, cut at curved edges and joined by little hooks. There is no straight hatch
and no mask on a fill any more. Each solid is filled with nested closed copies of its own outline; each dot likewise; the
outline is the exact disk edge plus closed parallels. The only open line on the sheet is the blue hairline, which ends
behind the disk.

## Elements (mm on the 267 x 180 sheet, origin lower left; 9.0 mm per M; camera tilt 76 degrees, camera roll 17 degrees)
| Element | Where | Meaning |
|---|---|---|
| Black shadow | centre (125, 81), radius 46.8 | 3 sqrt 3 M, the darkest and largest solid; the disk passes in front, so it shows as two solids |
| Fat black outline | x 7.6 to 239, y 38 to 169 | direct images of 6M (5 passes, inwards) and 12M (6 passes, outwards), 0.47 mm apart, first pass exact |
| Red dots, 5 rows of 48 | inside the outline | circles lying on the disk, exactly lensed. Size = observed flux to the power 1/3, clipped, so the approaching side (left) is heavy |
| Blue crescent | below right, down to y 11 | ghost (order 1) image of the same 6M to 12M disk, carrying the same dots at one constant size |
| Black dot, twice | crown right (163, 144) and crescent left (94, 29) | one dark body at 8.5M, on opposite sides of the hole centre |
| Blue hairline | over the top of the shadow | the 12M edge of the ghost, where the ghost is too thin to hold dots |

**Balance.** The camera roll (a free choice for a real camera) makes the disk a diagonal: heavy red at lower left against
the thinning tail at upper right; the blue crescent at lower right answers the tall crown at upper left. Quiet white:
the upper left, upper right and lower right corners. No title.

## Critique r02
1. Top strip must build: moot, the owner asked for one image per page.
2. Air for the ghost: done, it has the whole lower part of the sheet.
3. Stray marks: done. No seam, no hooks, no open contour; specks inside dots under 2 mm are dropped.

## Physics and simplifications
Impact parameters by direct quadrature of the Schwarzschild orbit equation (`ray_table`), then a spline in (r, angle).
Checked against the kit tables at 60 and 80 degrees: median difference at most 0.0016M for both image
orders at 6.5M, 8.5M and 12M. The maximum is 0.15M, for the direct image at 6.5M; r01 NOTES.md traces this kind of gap to
a flat-space fallback in the table builder (not re-derived here).
Flux and redshift from `eventHorizon/physics`. Lattice rows are log-spaced so the screen is triangular on the disk.
Not shown: the light-travel delay between the two images, ghost flux, and images of order 2 and up. Ghost dots that would
touch the crescent's edge are left out whole. The 1.5 mm white halo below the disk is a drawing device, not physics.

## Gate
PASS: 3 pens, 639 strokes, ink 23.3 m, travel 5.0 m, crowded_share 0.008, hotspot 48 mm.

## Drafts
- v1: spiral dots, rows collided with the outline (gate FAIL). v2: outline as a thin-thick band of the disk, too weak for Pop.
- v3: fat outline back, ghost as solid blue; the fill knotted around the body's twin. render.png: the ghost gets the screen.

## Weak points
The narrow dots at the crown are only two or three lines wide, so they read as outlined rather than solid. The fat outline
looks striped in the PNG, which draws the pen at 0.22 mm instead of 0.3. `TILT` and `ROLL` are constants at the top of
`piece.py`; sister sheets at other tilts are possible, but only 76 degrees has been composed and rendered.
