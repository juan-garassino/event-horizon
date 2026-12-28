# Spiral, round 8, line B: "Red sun, seen from below"

**Concept.** Every earlier round looked down on the disk. Here the observer sits UNDER its plane, with the camera rolled 31 degrees.
The bent far half of the disk hangs down as a black bowl across the whole sheet, and the second image, light that went round the hole, rises over its edge as one thick red sun.
Two pen strokes, one black and one red.

**New.**
1. The viewpoint from below (77 degrees from the disk's other axis). Up and down change places; the approaching, bright side stays on the left.
2. The black line first draws the window of the page, then turns in from it. It is the same stroke, so nothing starts in white paper.
3. The red is one broad band instead of six thin laps.
4. At the sharp tips only every 2nd, then every 4th strand reaches the crowded inner side, as an engraver would do it. This replaces the open petals of r07.

**Settings.** 7.45 mm per M, hole at (152.5, 95) mm. Black: 5 turns on the sheet, then the fall. Red: about 2 turns.

## Owner notes, one by one (positions in mm from the top left)
- "this is getting really somewhere" / "this direction but much better": the ribbon mass of r07 opus-b is kept, but the winding now fills the frame (x 18 to 275, y 19 to 193) and the red has weight too.
- "the red and black should be always visible, not the black covering the red? why it cuts?": nothing hides anything. Red crosses black at (92-106, 92-114) and (172-189, 45-64) and is whole on both sides.
- "both should be more continuous like one line drawing": the SVG holds 2 strokes. Neither crosses itself.
- "the red is cut": red runs from the top frame (187, 15), round the hole, over the sun, round again and into its own horizon image. No feet, no gap.
- "the black is not super continuous when it gets to the horizon": the trembling fades along (120-145, 88-105), the line falls one wide still turn and slides into the horizon curve at (170, 84) without a corner.
- "the lines start too much out of nowhere": black starts on its own frame line at (282, 55), red on that frame at (187, 15). Black enters still and its trembling grows from zero.
- "red and black are not both visible; if we get to too many lines ... exporter": below the hole the red used to clot. It now passes there three times, about 0.6 to 0.9 mm apart. The exporter's line removal is off.
- "its missing the bottom part": nothing is missing at the bottom; the bowl fills it. The red lobe is whole, but from below it stands ABOVE the hole. An owner who wants the red at the bottom should know this is the viewpoint, not a cut.
- "full representations, cut the lines with intention": see the cut policy.
- "mass, depth, 3D, almost no text": 19.5 m of ink, wide bands near the bright side, narrow ones where the disk is foreshortened. No text.
- "dont go far from the science": see below.

## Cut policy
A line begins on the page frame and ends where it runs into its own image of the horizon. There is no other end.
The threads are drawn from their last entry into the frame. Further out the black one would cross the sheet's corners again (r above 21M); those pieces are left out.

## True, and chosen
- Every point is placed by the exact photon orbit (`data/physics.py`): black is image order 0, red order 1. The view from below is the exact mirror of the view from above.
- Inside 6M both lines are free fall. The last 0.15M or so is rounded so that the pen joins the horizon circle softly.
- Crest height = share of the free lane x (F/Fmax)^0.3, F the observed flux, same law for both pens. It is a compressed tone scale: compare shares of a lane, not mm across the sheet. The left is taller than the right, but the real contrast is far stronger.
- At the tips the strands that turn back early are a drawing device against stacked ink. The outer crest line still follows the light.
- Black and red are two threads on one disk, not one thread seen twice. With the black winding the red would stack under the hole.
- The winding outside 6M is chosen for the pen. Wavelength means nothing. The disk is drawn transparent; a real one would hide part of the red. Light travel time is ignored.
- The window is the edge of the picture, not physics.

## Gate: PASS
2 pens, 2 strokes, 19.5 m, travel 0.1 m, crowded share 0.029 (limit 0.03), hotspot 52 mm at (97.5, 102.5) (limit 55). The crowding is the red-black crossings and the inner side of the left tips; the margin is thin.

## Drafts
v1 (interrupted draft; red clotted, gate fail), v2_lowres (one fat red band), v3 (window, first tips), v4 (fuller winding, PASS), render.png (softer landing). Parameter sweeps between v3 and v4 were made in a scratch folder.

## Self-score
Hierarchy 8.5, grid 7.5, tension 8, negative space 8, pen craft 8, legibility 8, depth 8.5, completeness 9, mass and surprise 8.5. Science: truth 8.5, encoding 7.5, insight 8.
**Weakest points.** The inner tips on the left are pointed close up (the renderer samples about every 0.5 mm). The left foot of the sun is busy where red and black cross. Just before landing, the red lies on its own horizon lap at about (118, 92-100) and reads as a slightly heavier line there. The tone scale mutes the left-right contrast.
