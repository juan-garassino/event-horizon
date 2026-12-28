# woodblock-wave, round 3 (opus): one field, one wave

**Concept.** Calm swell comes in from the left, is wound round the hole by its own orbital motion, and is lifted over it by the bending
of light. It curls and parts into four talons that never reach the small black disc. Light that went once round the hole shows
the same wave again, as the red crescent.

## Which function the lines are level lines of
D(r, phi) = -(r - a^2/r) sin(chi), with chi = phi - t r^-1.5, on the disk plane, seen through the exact Schwarzschild light bending at 60 degrees.
- Before winding (t = 0), D is a calm sea: straight parallel swell that parts round a clearing of radius a about the hole.
- r^-1.5 is the exact orbital rate of circular orbits in Schwarzschild. After a time t it has turned the near sea and left the far sea calm.
- The bold contour is D = 0.3 M, the shore. The blue lines are 34 deeper levels. All 34 run from the left frame to the right frame in one stroke.
- What bending does here: behind the hole, the sheet at 18 M to 30 M appears 19 to 21 mm higher than it would with straight light.
- The claw side is the approaching side of the orbit, as in round 1.

## What is by hand
- Chosen numbers: a = 18 M, t = 260 M, 3.7 mm per M, page tilt 11 degrees, which levels are drawn (three stripes and a fade).
- The talon edge (four tips, three hollows), drawn on the page. It is not a flow simulation. Inside the crest D is relaxed so that this
  edge becomes a level line, which is why the swell lines run into the talons and turn back there.
- The thickness of the black line. It swells outwards from the shore, so the shore itself stays exact (talons swell inwards).
- The red stroke's left end is tapered, so that it stops 2.8 mm short of the hole.
- Not included: light travel time across the sheet, and brightness. Line density is spacing of the field, not flux.

## Check
`drafts/check.py` traces points of the finished SVG back with an independent ODE solver. To the right of x = 200 mm and below y = 150 mm:
median error 0.002 M, 95% under 0.04 M, largest 0.10 M; lines are at least 0.47 M apart. In the crest the lines differ from pure D by
0.8 M (median), because of the hand-drawn talons.

## Owner's notes
- **r01, thumbs up**: kept the single great sweep to the upper left, the open paper, the small still hole (38 mm across, was 42), the blue
  stripes and the red crescent.
- **r02, thumbs down, "needs improvement"**: nothing of r02 is reused.
- **Boxes**: there is no marks.json for r01 or r02, so there were no marked places to answer.
- "The claws are an empty comb": the comb is gone. Four unequal hooks, each entered by the same blue lines that cross the sheet.
- "The outer contour closes the wave into an eye or shell": the contour is open. It comes in at the left frame, goes under, up, over,
  through the talons, and leaves down the back of the wave at the right frame.
- "Bold contour that swells and thins": 0.85 mm at the frames, 3.6 mm at the crest and in the trough.
- "Flat blue bands, strong emptiness": three stripes at about 0.5 to 1 mm, white foam between them, then a fade. Empty paper upper left,
  inside the curl and lower right.
- "Continuous, smoother", "not crashing and trimming", "more tangent": crash_ends 0. Fill lines of the black and red strokes leave and
  rejoin their neighbours tangentially.
- "Too offset ... scaling but stable": spacing is the field's own, squeezed in the curl and open far away.
- "It is not deforming the space": the swell is regular at the left and visibly wound near the hole.
- "Balance": the heavy blue at the bottom and right is answered by the talons, the black disc and the red at the left of centre.
- "Lone thin lines", "every body explained": no axes, rings, dots or extra bodies.
- Inside the hole: darkness as tone, rings 0.46 mm apart at the tight side, opening slowly. It carries no other data.

## Gate
PASS: crowded 0.028 (limit 0.03), hotspot 51 mm (limit 55), 97 strokes, 3 pens, 20.9 m of ink (r01: 20.0), crash_ends 0.

## Weak points
- Blue lines pass the talon hollows at about 0.35 mm for about a centimetre each: the tightest place on the sheet.
- The talons keep white tips on purpose (foam), so the two middle ones are blue only in their upper half.
- The calm swell at the left still slopes by about 10 degrees; it only levels out beyond the page.
- At high zoom the starts of the black and red fill lines can be seen.

## Drafts
v1: first full render, just over the crowding limit. v2: the foam term limited to the crest (in v1 it shifted the inner face by up to 1 M).
v3: finer merges, narrow talons. Final: fuller talons. Quick trials before v1 were made outside this folder and not kept.
