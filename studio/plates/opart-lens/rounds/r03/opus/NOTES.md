# opart-lens, round 3 (opus)

**Concept.** A round cloth of 60 dots hangs behind the hole. You see it twice: stretched and black outside the Einstein
ring, mirrored, squeezed and red inside it. Around that, white paper. Black and red, no text, no outline.

## Owner's words
- "really good..": kept the square lattice of dots, black and red, the solid shadow, the exact lens and the hole on the golden
  section of the width.
- "i think it doesn't need to cover the full A4": the drawing is 170 x 170 mm (x 89-260, y 20-190). The rest is white,
  most of it on the left (75 mm inside the margin).
- "can be better shaped": the far cloth is a disc of dots that shrink toward its rim, from 0.455 to 0.205 of a lattice step in
  radius. The lens turns that disc into the egg-shaped outline. No dot is cut; every line is a closed loop (0 open ends).
- "like two layers next to the bh and then white": hole, red layer (42 to 57 mm from the centre), black layer (57 to about
  100 mm), white. The black layer is two to four dots deep, not exactly two rows.
- Marked boxes: there is no marks.json for round 2.

## What the lines are
- **Level lines of one far function:** distance from the nearest dot centre, as a share of that dot's radius. On the cloth
  they are plain circles. The exact map b(y) carries them to the sheet, so the lens itself opens the spacing along a dot and
  closes it across. These are not offsets of an outline.
- The tightest gap is 0.46 mm by the ring and 0.50 mm at the rim of the cloth, opening 15 % toward each eye.
- **The dot behind the hole:** the line of sight passes 0.13 step from its centre. Its outer circles enclose that line and
  become whole rings, black outside and red inside. Its innermost circle does not, so it becomes a black crescent at
  upper left and a red one at lower right. The Einstein ring itself is not drawn; it is the white line between the pens.
- **Physics:** u'' = -u + 3u^2 from a far camera to the plane r cos(phi) = -19.6 M. Ring to shadow is 2.00.

## Drawn by hand
- The pattern itself: lattice step (0.24 of the ring radius), the size law, the round cloth, its offset of 0.8 step from the line of
  sight, and its 34 degree axis (the page diagonal).
- Which levels are drawn.
- The loops inside the shadow. The edge b = 3 sqrt 3 M is exact; the inside is tone only, `graded_disc`, 0.48 mm at the crowded rim.

## Finishing rules
- **Balance:** the black layer is deepest at upper left, the red layer at lower right. That is the mirror flip of the second
  image, and it also balances the sheet. The white on the left answers the dark hole on the right.
- **Darkest form:** the hole; then the ring; then the dots, which get smaller outward.
- **Not a sticker:** the edge is only where the dots end.
- **White between hole and red:** from 28.5 to 33.9 mm no ray reaches the screen; from there to 42 mm rays land beyond the cloth.

## Checks
- Gate PASS: 437 strokes, 17.4 m of ink, crowded share 0.3 %, hotspot 50 mm, crash_ends 0, open_ends 0.
- Different dots stay at least 0.47 mm apart; black and red at least 0.45 mm (`drafts/contacts.py`).
- Physics (`drafts/check.py`): points sampled from the finished SVG on all 391 lensed loops, traced again with scipy's
  integrator. Each lands on its own far dot, on the right side of the hole for its pen, and on one level to within 1.2 %
  of the dot's radius (median 0.13 %).

## Weak points
- Less ink than r02 (17.4 m against 46.7 m), mostly because the sheet is no longer full. Long dots near the ring are also paler
  than r02's, because their loops open toward the tips.
- The smallest red dots are one bare loop, about 0.55 mm thick. There is no room for a second line.
- The crescents' tips close to a solid point for a few millimetres: black at about (126, 91) and (182, 53), red at about
  (234, 128) and (176, 167).
- At high zoom the tightest tips show short straight facets: the renderer writes a point every 0.5 mm.

## Drafts
v1: 60 dots, lighter fill, hole more open. v2: 52 larger dots, ragged outline. v3: 60 dots, closer fill, but the crescents ran
into long solid needles. Final: v3 with the line of sight moved and the crescents kept clear of the ring.
