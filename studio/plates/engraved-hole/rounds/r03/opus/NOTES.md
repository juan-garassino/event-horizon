# PORTRAIT OF A HOLE, r03 / opus

Every line on the sheet is a level line of a smooth function, and tone comes only from how close the lines are.
The line system is new. From round 2 I kept only the ray-tracing code, the tilt of 16 degrees and the 6M to 15M disk.
Seen from 76 degrees (round 2: 80), 6.7 mm per M. The near side is then wide enough for about 20 whole lines.

## Owner's notes
There are no marked boxes on this poster (no `marks.json` in r01 or r02). What is "weird" is therefore a reading of the render, not something the owner pointed at.
The first two rows are notes on this poster; the others are the owner's standing notes from other posters.

| Quote | What I did |
|---|---|
| r01, thumbs down: "lines make no sense" | Each line can be named: a ruling of the sky, an orbit of the gas, or a depth line of the ghost or of the shadow |
| r02, no vote: "some things are weird" | The 14 cross ticks at the upper right are gone. The passes that started and stopped inside the gas are gone. The 12 blue blades are gone |
| "the cut! instead of tangency merges", "more tangent!" | 39 extra gas lines leave a rim of the disk tangentially, run round the dark side and lie down on the same rim again. No line ends inside the gas |
| "it is not a black hole because it is not deforming the space" | A level, evenly ruled blue sky fills the sheet. It arches over the hole, closes up above and below it, and calms down toward the edges |
| "it's not a sticker, it's the piece all together" | No frame round the figure. The sky's last line follows the figure's outline. Shadow and ghost are closed lines that turn along the disk in front of them |
| "too offset, parallel, and not with some kind of scaling but stable" | Gas lines open from about 0.6 mm on the dark side to about 3 mm on the bright limb without a jump |

## What the lines are level lines of
- **Gas (black).** A count of lines from the inner rim (6M) outward along the lens image of the disk. 19 of them, plus the two rims, are whole rings.
  They stay close to the gas's own orbits, but they drift slowly across radius where the count changes, so they are not exact circles of one radius.
- **Shadow (black).** Depth inside the true disc of radius 3√3 M, or inside the edge of the gas in front, whichever is nearer. Pitch 0.5 mm at the outline, 0.54 mm at the heart.
- **Ghost, below (black).** Depth inside the true second image of the disk (6M to 15M). It opens toward the left, following the true flux.
- **Sky (blue).** Height on an evenly ruled plane 16M behind the hole, seen through exact light bending, plus a correction (next section).

## True, and drawn by hand
- **True:** the outlines of disk, ghost and shadow, and the bending. Checked against a separate integration of the light orbit: radii agree to 0.005M, bending to five decimals.
- **By hand, the tone of the gas:** how many lines cross each bearing is a table I chose (20 on the bright limb, 59 on the dark one). It follows the order of the
  computed Doppler flux, not its exact values. Across the disk the spacing does follow the computed flux.
- **By hand, the sky near the figure:** the exact rulings would run into the disk. I added the smoothest correction that makes the figure's outline one of the lines.
  It is large close in: about 11 mm (median) within 15 mm of the figure, 5 mm at 30 to 60 mm, 2 mm beyond 60 mm. So the parting round the disk is mostly drawing;
  the closing up above and below and the bow of the far lines are mostly lens.
- **Left out:** the sky's second image between the disk and its Einstein ring, and the sky seen inside 6M (left as white paper). Over the top of the shadow the ghost is
  only 0.5 mm wide and 0.5 mm from the shadow's edge. I tried it (`drafts/v6.png`): it ended in two odd drops, so it is out.

## Balance and tone
Dark limb high on the right against the open bright limb low on the left; the shadow sits between them, right of the page centre. The two white wedges in the sky, left and right, answer each other.
Ink measured on the render (8 mm squares): shadow 0.40 above and 0.36 below, near side 0.27, dark limb 0.26, arch 0.26, ghost 0.23, sky 0.10 to 0.19, bright limb 0.08.

## Line ends
`crash_ends` 0. Black: 80 closed lines and 39 that end on a rim (within 0.16 mm, so the inks join). Blue: both ends of every line are on the page frame.

## Gate
PASS, exit 0: 2 pens, 238 strokes, 38.4 m ink (round 2: 23.3 m), 1.5 m travel, crowded_share 0.019 (limit 0.03), hotspot 54 mm at (202, 102) (limit 55, **almost no margin**).

## Drafts
More than the three revisions asked for: v1 to v8 with code, v9 (one stray 1 mm line in a corner, since removed), and v10_final = the delivered render.
v1 to v3: the extra gas lines closed inside the disk and made a white zigzag seam. v4 on: they lie down on the rims. `check.py` prints every number quoted here; `tilt.py` compares slopes and distances of the ruling.

## Doubts
- A faint lighter arc crosses the shadow where its lines turn. It reads as a dome; if it bothers, that is the first thing to change.
- Seen quickly, the figure can look like an eye. The ghost below and the crossing near side work against it, but do not remove it.
- The dark limb should be clearly darker than the near side by the flux; on paper they are equal, because the hotspot limit is reached where the dark limb narrows.
