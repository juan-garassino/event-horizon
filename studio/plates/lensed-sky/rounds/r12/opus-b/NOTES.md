# Lensed sky, r12, opus-b: "The wall"

**Concept.** Every earlier sheet looks at the hole from outside, as a disc. Here you hover at the photon sphere, r = 3M. From there the shadow covers exactly half of all directions, so its edge is no longer a small circle but a great circle: a straight wall. The camera looks at that edge; it crosses the sheet as one straight diagonal. Above it lies the sky, below it the hole's own horizon, both ruled with the same circles, both repeating as they crowd onto the edge.

## Kept from the thumbs-up plates
One family of circles about a tilted pole, dense current to all four frame edges, long mirrored loops of the second sky, the horizon ruled as the inside of the hole (r10, r11), no text. New: viewpoint, composition, map projection, meaning of the pens.

## Pens: place on the sky, not image order
A circle keeps its colour wherever it is seen. Black, red, blue follow each other over every 45 degrees of the ruling (four turns from pole to pole), and one pen gives way to the next line by line. So all three pens are in all four images (first and second sky, first and second horizon). The order of the bands is reversed by the mirroring in the second image.

## Owner notes
- "really good, i would say more play of colors": ink is now 9.4 m black, 10.6 m red, 9.4 m blue (r11/opus-a was mostly black). Bands of all three run through the sky at upper left (x 15 to 160, y 15 to 125 mm), the fan at upper right, the fan of the horizon at lower right, and the loops along the edge. The colours mix line by line at the band borders, for example round the pole at (50, 56).
- "seem to be repeated": no disc, no ring, no centred hole; the axis of the sheet is a diagonal.
- "i think we are not breaking the wall of creativity": the hole as a flat wall, a true view that no earlier round used.
- "full representations please and cut the lines with intention": see the cut policy.
- "whats inside?": everything below the diagonal is the horizon, where captured rays land, with one pole whole at (77, 185) and the other cut by the right frame near (282, 91).
- "whats outside?": the sky, to the frame.
- "horizon is too sharp of a cut": the edge is not drawn. Lines tighten towards it from both sides and the last strip is bare paper.
- "dont go far from the science neither! is about time space curvature and singularity": every stroke is the computed image of one whole circle. This plate is about curvature; it does not show time or the singularity.
- Mass, depth, 3D, poster, almost no text: 29.6 m of ink, no text. Depth comes only from lines tightening into the crease; it is not a 3D object.

## Physics
b = 3 sqrt 3 M sin(theta), theta measured from the hole's centre. A ray turns by the integral of du / sqrt(1/b^2 - u^2 + 2u^3), from u = 1/3 to 0 (sky) or to 1/2 (horizon). The Einstein ring lies 12.39 degrees above the edge, the horizon's half-turn 3.78 degrees below it. Third and later images fit within 0.59 and 0.16 degrees of the edge and are left out.

Map: Lambert equal area, centred on the edge (whole sphere = disc of radius 2 units, sheet 3 units wide). Equal patches of the view get equal paper. Unlike the brief's stereographic map, a circle without gravity is not drawn as a circle, so not all bending on the sheet is gravity; shapes shear towards the left and right corners. Chosen because it allows more lines for the same tightest gap (draft v2 is stereographic).

One ruling, 315 circles 0.571 degrees apart. First sky every 2nd (1.14 degrees), first horizon every 5th (2.86), second sky every 30th (17.1), second horizon every 60th (34.3). Spacing compares within one image, not between images.

`check.py` (run from the repo root with `PYTHONPATH=.`) takes random points from render.svg and integrates each ray. Distance from the nearest circle of the same pen: first images at most 0.03 degrees (663 points), second images at most 0.28 (45 points).

## Cut policy
193 open strokes, every end on the page frame (0.000 mm off); 44 closed loops. No masking, no lifts, no occlusion.

## Gate
PASS: crowded_share 0.024 (limit 0.03), hotspot 54 mm at (67.5, 112.5) (limit 55), 237 strokes, 3 pens, 29.6 m ink, 2.6 m travel.

## Weak points
- Without a disc, a viewer may see flowing terrain before a black hole.
- Less ink than r11/opus-a (37.6 m). The lower right is open.
- The horizon is ruled more coarsely than the sky; the gate forces it.
- Hotspot is one mm under the limit. Lines nearly meet along the edge at x 60 to 110, y 120 to 150.
- A few corner scraps at top left, the shortest 0.4 mm.

## Drafts
v1: stereographic, one-degree ruling on both sides, 61 m, fails the gate (0.337, 204 mm). v2: stereographic, pole moved aside, 27.9 m, fails narrowly (0.033). `drafts/scan.py` and `drafts/gates.py` are the trial tools.

## Self-score
Hierarchy 8, grid 8, tension 9, negative space 8, craft 8, legibility 7, depth 8, completeness 9, mass and surprise 8.5: average 8.2. Science: truth 9, encoding 8, insight 7.
