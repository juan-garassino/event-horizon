# Lensed sky, r04, fable line (Direction B: the porthole)

## Concept
You hang at 4 M, static, with your back to the hole. The page is a stereographic view centred on the direction
away from the hole, so the shadow is everything outside one circle and the blank right third of the sheet is the
hole itself. Inside the window sits the whole sky as a black globe grid (first image), and between the globe and
the rim the whole sky appears again in red, mirrored and pressed against the shadow edge (second image). One
parallel, 120 degrees from the grid's north pole, is blue in both images: a large bean-shaped loop round the
south pole on the left of the globe, and a long C-shaped crescent on the opposite side of the window, bulging
towards the empty paper.

Parameters: ro = 4, axis tilt 115, page direction 200, window radius 89.5 mm centred at (105, 105) mm.
Black: parallels every 10 degrees (10 to 170) and 6 great circles through the poles (meridians 30 degrees apart).
Second image: parallels 30, 60, 90, 120, 150 (every third black parallel, uniform). Blue: 120 in both images.

## Cut policy
Nothing is cut. All 29 strokes are closed curves (checked numerically: 0 open strokes in piece() and 29
strokes in the SVG, 0 mm lifted). No line reaches the frame, no line reaches the shadow (closest second-image
ink is 1.21 mm inside the shadow edge), there is no occlusion and `spacing` is 0 in every layer. Crowding is
handled only by the uniform 30 degree subset for the second image, as the brief prescribes.

## Kept from earlier candidates
- r03 curator: the ambition to give the sky lines their full run. Its faults (centred hole, contoured lines
  chopped into a ragged halo, 23.5% crowded, red meaning "meridian") are all dropped.
- r02 curator: nothing drawn is reused; its dashed second image is the thing this plate avoids.
- The brief's verified Direction B baseline is the starting code (my drafts/v1.png is that baseline plus blue).

## New ideas
1. A 10 degree globe instead of 15: 17 parallels against 12 meridians makes the first image a real tonal mass,
   so the hierarchy is globe, then blue pair, then red rim. Still 6 great circles, so the pole hotspot is 34 mm.
2. The traced line is chosen for opposition: the 120 degree parallel is big in both images and its two images
   sit on opposite sides of the window (loop left, crescent right). The eye finds the same line twice and sees
   it mirrored. In the baseline the blue second image was a full ring 1.2 mm inside the shadow edge, which read
   as a second frame line.
3. The axis is turned (page direction 200) so the crescent nest of the south cap faces the blank paper, and the
   window sits 0.5 mm inside the frame on three sides (margins 15.5 mm top, left, bottom), leaving an 87.5 mm
   quiet zone on the right.

## Mandates and owner feedback
- No critique.md exists yet for this plate, so there are no critic mandates to answer.
- Owner, r02 feedback.md ("some of them are cut ... full representations ... cut the lines with intention ...
  higher resolution"): no line is cut anywhere; every sky circle is drawn in full in both images; rendered at
  230 dpi (2689 x 1901 px).
- Owner, r03 feedback.md ("can get better"): no chopped halo, no pinched red knots, off-centre figure, gate
  passes (r03 failed with 23.5% crowded and a 90 mm hotspot).
- Brief traps: every parallel is at least 5 degrees from tilt (115) and 180 - tilt (65), asserted in piece.py.
  A trial at tilt 120 produced the straight chord the brief warns about and was discarded.

## Gate (stats.json)
PASS. crowded_share 0.024 (limit 0.03), hotspot 34 mm at (127.5, 112.5) (limit 45), 29 strokes (limit 400),
3 pens, ink 6.6 m, travel 0.8 m, page_used 0.48.

## Drafts
- drafts/v1.png: the brief's baseline B with blue at 75 degrees (15 degree grid).
- drafts/v2.png: 10 degree grid, tilt 125, page 200, blue 140; blue crescent too small, a red ring-like loop.
- render.png: final (tilt 115, second image 30..150, blue 120).

## Honest self-score
Art: hierarchy 8; grid and alignment 8; tension and asymmetry 8; negative space 8 (the empty third is the
subject, but a cold viewer may read it as leftover); craft for pen 8 (the two thin red slivers at the left rim
run about 1 mm apart, which is where the 2.4% crowding sits); concept legibility 7 (the doubling reads through
the blue pair, but "the blank paper is the hole" needs a second look); depth 7 (flat by nature: one sphere of
sky, density carries the compression only); completeness and cuts 10.
Science: truth 9; encoding fidelity 9; insight legibility 7.
Weakest point: the second image is only five loops, because the physics squeezes it into a 21 mm band and a
denser subset fails the gate (20 degree step: 5 to 9% crowded at ro 3.5 to 5).
