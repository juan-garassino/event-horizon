# r04 / fable: Isoredshift in two pens, Direction A (the tilt, completed)

## Concept
Luminet's own view (80 degrees from the axis, disk 6 M to 160 M), drawn as one field with two signs. The hole sits
36 % from the left and 38 % from the bottom at 5.34 mm per M. Every blue and red line is an exact level of
1+z (eq. 19) on a sinh ladder in ln(1+z); each starts ON the inner edge of the disk and either returns to it
(the nested lobes) or leaves through the page frame. Red lobes sweep the long right side, blue fans to the
left edge, and the black no-shift line leans away from the hole into the blue side. Inside the inner edge a
single black arc, the ghost of the inner edge, marks where the dark really begins.

## Cut policy applied
A line ends in three places only:
1. the page frame (15 mm margin, `finish` clips; the piece asserts all four window corners are inside the r = 160 rim, so no line meets a rim on the page);
2. the inner edge r = 6, touching the black edge line, no gap and no overshoot;
3. one declared occlusion: the ghost of the inner edge ends where the direct disk covers it, and both ends land on the inner-edge line.

No masks, no smoothing, no `spacing` lifting (0 mm lifted), no dashes. Each level is passed whole.
One drop rule, the same for both pens: a level whose whole line is shorter than 30 mm on paper is dropped
whole. It removed the bluest level (1+z = 0.729, a 6 mm stub) and the reddest (2.005, 25 mm, lying 0.36 mm
from the black edge). The brief's threshold is 20 mm; I raised it to 30 mm to take the near-coincident red one too.

## Kept from earlier candidates
- r03 curator: disk to 160 M and lines run to the frame (the owner's feedback), three pens with the same meaning.
- r01/r02: the "knots" left of the hole, now understood as the true feet of the levels on the inner edge, kept.
- Not kept: uniform steps, image-space griddata + gaussian contours, the r > 6.4 mask (r03), the drawn rim (r01, r02), the centred hole (r03).

## New in this round
- Exact contours from `data/physics.py` (`ExactLens`, `shift_field`, `iso_lines`): traced on the (alpha, r) grid of the lens map, no smoothing, loops reach the inner edge.
- The sinh ladder (d = 0.016, h = 0.26): 8 blue + 11 red levels after the drop rule, same law for both pens.
- Off-centre composition (hole at 36 % / 38 %).
- The new idea: the ghost of the inner edge as one black arc in the gap. It gives the empty centre a second depth (edge of the disk in front, rim of the dark behind) at the cost of 92 mm of ink, and it is the brief's one permitted occlusion.

## Mandates and feedback
- Owner ("some are cut ... respect too much the boundaries of the disk ... full representations, cut with intention"): no line stops inside the page except on the inner edge or (ghost) behind the disk; the r = 160 rim is outside the frame on all sides; zero pen lifting; 37 strokes in total against r03's 64.
- r01 critic, "stop contours 1.5 mm before the knots": withdrawn by the brief after the owner's note; lines touch the edge.
- r01 critic, "equal-area levels / blue sparse, red crowded": answered by the sinh ladder; crowding went from r03's 19.9 % to 1.7 %.
- r01 critic, "fix the mask chopping" and faceted tips: no mask; bicubic lens map removes the facets.
- r03 had no critique or owner note of its own.

## Gate (stats.json)
PASS. crowded_share 1.7 % (78 mm; limit 3 %), hotspot 26 mm at (82.5, 132.5) (limit 45), 37 strokes (limit 400), 3 pens, ink 4.6 m, page_used 0.48.

## Drafts
- drafts/v1.png: first render (gate PASS, 2.1 %). Faults seen: a 6 mm blue stub on the left tip of the inner edge, a red level hugging the right flank of the black edge, and a 3 mm ghost fragment from the curve's start point.
- render.png (v2): drop rule added, ghost drawn as one arc.

## Known weaknesses
- The returning feet of the red lobes run nearly tangent to the bottom of the inner edge (true geometry of the foreshortened near side); the last one, 1+z = 1.708, comes within about 0.3 mm of the black line near its feet.
- The ghost arc uses the kit's unrepaired n = 1 table (bilinear); it looks smooth at this scale but is not held to the same accuracy as the direct image.
- page_used 0.48: the right half is open by design, some may read it as thin.

## Self-score
Art: hierarchy 8, grid/alignment 7, tension/asymmetry 8, negative space 8, craft for pen 8, concept legibility 8, depth 7, completeness and cuts 9. Average 7.9.
Science: truth 9, encoding fidelity 9, insight legibility 8.
