# Lensed graph paper, r06, line fable: "tartan"

## Concept
An infinite, flat, opaque sheet lies in the equatorial plane of a Schwarzschild hole and is seen from 80 degrees.
It is square-ruled, but the rulings come in ribbons: six rulings 0.75M apart, then a clear band of 6M, the same
motif in both families and the same everywhere on the sheet (period 9.75M). The hole sits in the middle of one
clear band of each family, so the nearest rulings pass at +-3M (tangent to the photon sphere in the sheet), no
ruling falls in, and not one ruling is broken. Every point is placed by `Sheet(80).image` (rule 3 of the brief)
and by nothing else. In front of the hole the ribbons are a flat, regular plaid. Behind it the same ribbons stand
up, widen and arch over the hole as bands. The only red on the sheet is the closed image of r = 2, the inner edge
of the paper, lying in a white moat inside the first arch.

Settings: i = 80, 7.5 mm per M, hole at page (92, 131) mm, turn 12 degrees, camera roll -2.11 degrees, two pens.

## Cut policy
A black line ends in one place only: the page frame. Each ruling is followed to +-1500M and cut on the frame by
interpolating the crossing point (my own `clip`, 1e-6 M inside the frame line). The red rim is one closed stroke
with no end. No masking, no occlusion (one opaque sheet), no automatic lifting (no layer has a spacing value), no
ghost. Measured on render.svg: 102 black strokes, all 204 ends at 0.00 mm from the frame; shortest stroke 28 mm;
nothing ends inside the page.

## Kept, and from where
- r05/fable: 80 degrees, 7.5 mm/M (58 x 35 mm shadow), 12 degree turn, the camera roll that makes the floor
  parallel to the frame, serpentine pen order, placing the hole by a measured scan, the drawn red rim.
- r04/fable and the brief's Direction A: no ruling falls in; every ruling runs frame to frame. The critics called
  r04/fable "the first truthful sheet, drawn cleanly and cut honestly".
- r04/opus: the white egg as the dominant shape (praised by its critic); here it has a moat and a red outline.
- Not kept from r05/opus: the lifted sheet, the circle, any line ending in mid-paper.

## New idea: a ribbon (tartan) spacing law
Every earlier candidate ruled the sheet with single, evenly spaced lines, which gave an even grey field with no
form at 3 m. Here the spacing law is periodic with two scales: 0.75M inside a ribbon, 6M between ribbons. The
sheet is still uniform (one motif repeated without change), and the cells are still squares. What it buys:
- Mass and hierarchy: ribbons are tone built from line density, read at 3 m as bands, at 30 cm as six lines.
- Depth ("more 3d", the owner's r03 note): a band has a visible width, so its foreshortening is visible. On the
  floor a ribbon is 4.9 mm wide; the same ribbon behind the hole is 15 to 25 mm wide and curved. The sheet is seen
  to stand up, without any object that is not the sheet.
- The magnification is readable directly: the width of a ribbon anywhere on the page is the local stretch.
- The hole gets its own clear cell. With the 6M band no ruling comes nearer than 3M, so nothing grazes the rim.
- Shaped negative space: the plaid's windows are white shapes that grow from small parallelograms on the floor to
  large curved panes in the hood; the largest is the pane with the red dome in it.

## Critic mandates (r05/fable)
1. Red to the rim alone: done. The closed dome is the only red form. No ruling enters the hole in this design,
   so there are no infalling rulings left to recolour.
2. Remove the grazing contact at the base: done by construction. The nearest ruling in front passes 1.3 mm under
   the base (measured minimum gap between rim and any ruling: 1.32 mm, at (95, 133.7) mm; asked for 0.8 or more).
   The cell is not kept at 2M: the ribbon law replaces it, and I argue above why.
3. Clip ends exactly on the frame: done. Ends are interpolated crossings; all are at 0.00 mm from x = 15 / 282 or
   y = 15 / 195 in the SVG. The 0.25 mm stagger is gone.

Earlier mandates still honoured: shadow 58 mm wide and left of centre; declared 80 degree view; no ruling within
10 degrees of the bottom frame (the floor family is parallel to it and the frame falls in a clear band, 2.5 mm
below the last ribbon); hole off the horizontal midline (void centre at y = 116 mm, page midline 105).

## Owner's feedback
- "bad" on r04 and r05 (both lines), with no reason. Those were all even, single-line grids. I read the note
  together with the r03 note "make it more 3d" and Wave 2's call for mass, and changed the ruling law itself
  instead of re-tuning r05. If the objection is to the subject (a flat sheet at 80 degrees), this does not answer it.
- "some of them are cut ... respect too much the boundaries of the disk ... cut the lines with intention": the
  sheet has no inner or outer radius; every ruling runs to the frame; no dashes, stubs or masking; the hole was
  placed by scanning 861 positions for the longest shortest-piece and least ink along the frame.
- Paper: crowded 1.5%, hotspot 33 mm (limits 3% and 45 mm). Lines inside a ribbon are 0.98 mm apart on the floor.

## Gate (stats.json)
PASS. Crowded 1.5% (302 mm); hotspot 33 mm at (17.5, 162.5); 103 strokes; 2 pens; ink 20.2 m; travel 1.7 m;
page used 0.84; on page.

## Truth checks run
`Sheet(80).image`: (0, 20) -> y 11.89; (0, 100) -> y 31.15; (0, -20) -> y -3.47; (6, 0) -> x 6.93. Rim x -3.88 to
3.88, y -0.35 to 4.34 before the roll. All match the brief's table. On the page the rim spans x 63.3-121.4,
y 98.4-133.7 mm. Because of the 2.11 degree roll, measure the brief's numbers along axes turned by that angle.

## Drafts
- drafts/v1.png: 5 rulings x 0.8M, hole (106, 120). Gate PASS (0.1%), but a tiny corner piece at bottom left, a
  "V" of two ends at the top frame, and thin ribbons.
- drafts/v2.png: 6 x 0.7M, hole (94, 129). Clean frame, but gate FAIL (crowded 3.2%: 0.91 mm is too tight where
  the image is compressed beside the hole).
- drafts/v3.png: 6 x 0.75M, hole (92, 131). Identical to the final render.

## Departures from the brief, stated
- Spacing: ribbons instead of one even cell. The brief forbids changing the cell size across the sheet; the motif
  here does not change across the sheet, but it is not a single spacing. A science critic may mark this.
- Red is the rim (Direction B's pen) in Direction A's geometry, as the r05 critic required.
- Rolled 2.11 degrees; hole at (92, 131) mm, not (112, 92).

## Honest self-score
Art: hierarchy 8 (red dome in its white pane at 3 m; arching bands at 1 m; six lines per band at 30 cm);
grid and alignment 9; tension and asymmetry 8; negative space 8; craft for pen 8 (1.5% crowded, not 0);
concept legibility 8; depth 8.5; completeness and cuts 9; mass and surprise 8. Average about 8.3.
Science: truth 9; encoding fidelity 8 (ribbon law is a declared convention); insight legibility 8.

Weak points a critic may name: diagonal ribbons are much wider on the page than horizontal ones (true: 80 degree
foreshortening), so the plaid looks uneven; the upper right is busy where two hood ribbons cross; the first floor
ribbon runs just under the dome and may read as a shelf; the red line is still 0.3 mm.
