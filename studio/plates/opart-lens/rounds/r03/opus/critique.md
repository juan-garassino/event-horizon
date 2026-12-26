# Critique: opart-lens r03 / opus

Judged cold from render.png (render.svg measured for sizes; piece.py and NOTES.md not read). All positions in mm from the
sheet's top-left. Hole centre (180.0, 111.0), shadow radius 28.5, Einstein ring radius about 57.

**One line:** the sheet is now shaped the way the owner asked, and every line closes, but the regular pattern is no longer
visible as a pattern, so it reads as a flower round a grey ball more than as a grid falling in.

**Art 7.0, science 8.0. Better than r02, narrowly.** Pass line is art 8 with nothing below 7: not there yet.

## Owner's notes on r02

| Note | Met? | Where |
|---|---|---|
| "does not need to cover the full A4" | Yes | Ink sits in x 89.4 to 259.7, y 19.9 to 190.4; 43% of the page used, was 98% |
| "two layers next to the black hole" | Yes, loosely | Red mirrored layer at radius 42 to 57, black direct layer at 58 to 99. The black layer is still 3 rows deep at lower right and 4 to 5 at upper left. The red layer starts 13.6 mm from the shadow, not against it |
| "and then white" | Yes | White of 89 mm left, 37 mm right, 20 mm top and bottom. No half dots on the frame any more |
| "can be better shaped" | Partly | The edge is natural (whole dots, no trim), but the outline is a 170.3 x 170.5 mm near-circle whose centre is 8 mm from the hole's: a medallion, not yet a chosen shape |
| "really good" (keep it) | Partly | Black / red / dark hole kept. The bending rows that made r02 good are gone |

## Against the base (r02)

Gained: no dots cut by the frame, the red dashes round the shadow are gone, 0 crash ends, 0 open ends, real white space,
travel 7.6 m instead of 60.5 m.

Lost: the calm grid at the left that showed what the hole does to space; the four-armed op-art swing visible when squinting;
weight (17.4 m of ink against 46.7 m); the hole's darkness (mean tone about 0.32 against 0.43).

## What works, keep it

- 59 black dots and 59 red dots, and every black one has its red mirror on the opposite side of the hole. True and complete.
- Shadow 28.5 against ring 57: a clean 1 : 2 proportion.
- The hole at 0.61 of the width, and white that belongs to the composition.

## Technical fixes, most important first

1. **Polygon tips.** The ends of the stretched dots are chiselled, with one or two hard corners, not turned: black at
   (118.1, 120.0), (211.7, 56.9), (232.2, 143.8); red at (128.1, 121.9). 199 of 437 lines turn more than 60 degrees at a
   single vertex; Lensed Sky r12 has 5 of 247. Trace the level lines on a finer grid near the ring, or resample by curvature,
   so no vertex turns more than about 8 degrees.
2. **Two needle slivers on the ring.** A black crescent only 0.6 mm wide on average ends in points at (181.8, 53.5) and
   (126.1, 91.1); a red one ends at (175.8, 167.4) and (233.8, 128.2). At print size each is a line that stops in the middle
   of the ring. They also make the black-to-red gap jump from 0.46 at (207.9, 160.4) to 1.43 at the upper right and lower
   left. Choose the levels so that the pattern's value exactly behind the hole falls midway between two of them; only whole
   rings and full crescents remain, with an even gap all round.
3. **The hole is too pale and too even.** Ring pitch only goes from 0.55 at the rim to 0.70 at the focus, so it is a mid-grey
   record. Set the rim to about 0.47 and the centre to about 0.8 so the rim is clearly the darkest thing on the sheet.
4. **Red inner rows are hollow hairline loops.** 33 of the 59 red dots are one empty loop, mostly at radius 42 to 47, for
   example (208.4, 142.5), (198.6, 149.1), (222.1, 100.6). The tone drops out instead of fading. The 15 that are at least
   1.1 mm thick, such as (186.7, 156.1), (225.6, 106.7) and (134.6, 118.6), have room for a second loop.

## Artistic fixes, most important first

1. **Give back one calm side.** Even the farthest dots, at (137.2, 23.6) and (115.0, 38.6), are still 1.8 times longer than
   wide, and even the straightest row, (95.0, 92.5) to (115.0, 38.6), still bows round the hole, so nothing shows the
   undeformed pattern. Let the black layer run
   out on the left only, as a tapering tongue of 3 to 4 rows into the empty third, to about x = 40 around y = 80 to 120, where
   the true stretch falls to about 1.3 and the rows straighten. Keep white everywhere else. Its red mirror images will land at
   the right, closer to the shadow, and help close the 13.6 mm empty band.
2. **Make it two layers on the short side.** Drop the third row at lower right: (248.2, 147.8), (238.2, 167.8), (210.9, 186.3),
   (188.6, 188.1), with their red partners. With fix 1 the outline becomes a leaning, directed shape in place of a round
   medallion, and matches the owner's "two layers, then white" literally.
3. **One dot size in the source pattern.** Traced back through the lens (approximate), the dots shrink from about 9 to 10 mm
   behind the hole to about 5 mm at the edge, so roughly half of the shrinking is a drawn fade that the eye takes for lensing.
   Op art needs one strict pattern: keep every dot at about 9 mm and let the pattern simply end on whole dots. This also
   returns some of the lost weight and narrows the 10 mm gaps near (93, 103).
4. **The hole reads as a lit ball.** Pale at upper left, dark at lower right, with a bull's-eye at (182.8, 112.9), alone in a
   white band. Once the rim is darkest all round (technical 3), keep the focus shift small enough that no side looks lit.

## Scores

Art: hierarchy 7.5, alignment 7, tension 6.5, negative space 7, craft 7, concept 7, depth 6.5, completeness 8.5,
mass and surprise 6. Average 7.0.

Science: truth 9, encoding fidelity 7.5 (the drawn fade in dot size), insight without a caption 7.5. Average 8.0.
