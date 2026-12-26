# Spiral, round 7, line opus-a: "two lines, no pen lift" (80 degrees)

**Concept.** The plate is two pen strokes. The black line enters over the right frame, sweeps over the whole picture, winds in, shakes with the light that reaches us (hardest on the left, where the gas comes at us), goes still at 6M, falls, and closes round the horizon. The red line does the same in the second image, the light that went round the hole: it enters over the bottom frame, passes over the hole, hangs below it in two trembling loops, falls, and closes round the second image of the horizon.

Built on r06/opus (solver, meander, Wien wavelength) and r05/opus (landing on the left flank). Winding, framing, starts and endings are new.

**New idea: the red winding is designed against the lens.** Over the hole, every second image from 6M to infinity falls inside 0.13M (about 1 mm), so a one-line ghost normally draws over itself. Here the turns are chosen so the red passes over the top at r = 400M, about 11M, 4.5M and 2M. They then stay about 0.6 mm apart by true geometry: four clean red strands, no exporter clean-up, no lift.

**Settings.** 8.2 mm per M, hole at (157.5, 107) mm. Black: 10.4 turns, lanes about 0.8M where the disk glows most. Red: 3.6 turns.

## Owner notes
- **r06/opus: "the red and black should be always visible, not the black covering the red? why it cuts?"** Nothing covers anything. Red runs over the black front lanes at x 90-130 and x 185-215 and is whole on both sides of them. There is no cut in either line.
- **r06/opus: "both should be more continuous like one line drawing".** Each colour is exactly one stroke (stats.json: strokes 2). The horizon outline is no longer a separate curve; it is the end of the same line.
- **r06/fable: "the red is cut".** The red has no feet. It goes over the hole, down the left side, round below and up again.
- **r06/fable: "the black is not super continuous when it gets to the horizon".** The black leaves 6M still, makes one wide free-fall turn, comes over the hole and runs into the horizon curve at (127, 102) without a corner, then follows it round once.
- **r05/opus: "the lines start too much out of nowhere, is not fluid, is not continuous".** There are two starts on the sheet, both on the frame: black at (282, 82), red at (258, 195).
- **r01: "the red and black are not both visible; if we get to too many lines then we create them with the exporter that cleans the mess".** The exporter spacing was not needed and is off.
- **r03: "its missing the bottom part! we literally removed it".** The part below the shadow is complete: two trembling loops (lowest at y 183) and the still inner loop at y 145.
- **General, "cut the lines with intention", "almost no text".** See the cut policy; there is no text.

## Cut policy
A line ends at the page frame (once per colour, its start) or where it closes on its own image of r = 2 (once per colour, its end). Nothing else ends. Checked on the SVG: no self-crossing in either stroke; the closing ends lie 0.18 mm and 0.13 mm from the line they meet, less than the 0.3 mm pen.

## Encoding, and what is a choice
- Tremor: share of the free lane = (F/Fmax)^0.7, the brief's tone scale, same law for both colours. Heights in mm compare only within one lane width; no lane counts as wider than 11 mm.
- Wavelength 1.35 mm x (F/Fmax)^(-1/4): Wien's law, as in r06.
- **Black and red are two threads on the same disk, not one thread seen twice.** With black's winding the red would pass over the hole about ten times within 1 mm.
- The disk is drawn as wire, not as an opaque sheet. A real, optically thick disk would hide the red where it crosses the black. The owner asked for both always visible; positions stay exact.
- Outside 6M the winding is chosen for the pen. The outermost red stretch is the image of r = 400M, standing for "from far away".
- Each line is drawn from its last crossing of the frame inward. Further out, the same threads would cross the sheet again; those stretches are left out.
- Inside 6M both follow free-fall paths that continue their winding without a kink, so the looser red one starts its fall faster. The bend onto the horizon is rounded over 0.05M.

## Gate: PASS
2 pens, 2 strokes, 8.0 m of ink, crowded share 0.007, hotspot 42 mm at (47.5, 102.5), page used 0.44. Smallest gap between black turns outside 6M: 1.20 mm.

## Drafts
v1 (same winding for both, red stacked, gate fail), v2 (root-of-flux tremor, too noisy), v3 (red stacking solved), v4 (broken black entry), v5 (black enters over the top; red stacked again, gate fail). That is five revisions, more than the three asked for.

## Self-score
Hierarchy 8, grid 7.5, tension 7.5, negative space 8, pen craft 9, legibility 8.5, depth 8, completeness 9.5, mass and surprise 7.5. Science: truth 8, encoding 8, insight 8.5.

**Weakest points.** Ink is 8.0 m, below the 15 m target: one unbroken line per colour that never stacks cannot leave and re-enter the page to fill it. The hole sits near the middle of the sheet; the asymmetry comes from the flare and the two entries. Close up, small waves on the right shoulder look slightly stepped, because the renderer samples lines every 0.5 mm.
