# watershed r05 / opus-b: Two Threads

Two flashes go off a hair apart, one just outside the horizon (r = 2.035, black) and one just inside (r = 1.975, red).
They start side by side, 1.9 mm apart on the sheet. The black light gets away in every direction, off all four sides.
Every red ray folds over and ends at r = 0. The bare paper that opens between them holds the horizon.

The page is space seen from above at 62 degrees; up the page is also time (0.18 M of height per M of time, Painleve-Gullstrand clock).
Positions below are mm from the top left of the A4 sheet.

## Kept from the anchor (r04/opus-b, drafts v1 and v2)
- The idea: two flashes on either side of r = 2, time as height, the same view from above.
- The layout: red body low and left of the black foot, black sheets sweeping round it, the big shaped white void, everything cropped by the frame.
- The two pens and their meaning.
- The ray equations: `ripples.py` is an unmodified copy.

Changed in the drawing: the red body was a stack of wavefront rings and is now made of whole light rays, like the black one, so both families
are the same kind of line. Ink went from 25.5 m to 37.8 m.

## What is inside the hole, and why it is true
- Red: all the light of the inner flash. Each line is one ray, from the lamp at (174, 152) to r = 0. Rays aimed straight outward last longest,
  T = 14.34 M, and end at the top of the seam at (110, 115). The seam from there down to (114, 166) is where the near side of the red ends:
  r = 0 at the top, lower down the edge of the body that hides r = 0. r = 0 is drawn as a line and not a dot because it is one place over a stretch of time.
- White: paper where neither drawn family stands. At every instant r = 2 lies in it: red never gets above r = 1.975, black never below r = 2.035.
- Honest limit: the big white void is wider than the horizon. Its black edge is the last rays that get away, and those linger near r = 3 before leaving.
  The place where the paper is a tight sleeve round r = 2 is the narrow gap at the foot.

## Owner notes
- "siii! this BUT BEEEETTER and we are at 90%": same picture, redrawn. No broken ends, half as much ink again, one event at the foot at (174-176, 152).
- "this is better, but can get better" (r03/fable): the red body inside the black sheets stays, with r = 0 now visible as the seam its lines run into.
- Thumbs down on r04/opus-a (tidy ball in a ring): the body is off centre, the void leaves the sheet at left, and the black runs off all four sides.
- "full representations please and cut the lines with intention": the inner flash is drawn whole; cut policy below.
- Line B, the inner family with as much body as the outer: partly. Red has about the same line spacing as black and is drawn as whole rays too,
  and its body is 70 x 78 mm against about 62 mm wide in the anchor. By ink it is still 6.0 m against 31.5 m.
- "dont go far from the science neither! is about time space curvature and singularity": see the checks below.

## Critic mandates
1. "Left flank (21-54, 74-77): remove the row of sharp corners, so every black line and the void's contour pass through as one smooth curve."
   Every black line is smooth on the sheet. The corners were true: they are where light that went round the two sides of the hole meets behind it.
   That meeting line now falls just past the left edge of the frame, so the void's contour leaves the sheet at (15, 69) and comes back at (15, 90).
2. "Bottom lip (125-205, 154-168) and red body (seam x 136, y 112-157; right edge x 165-192, y 99-157): remove all stubs and dashes; each line runs to
   the frame or ends exactly on one clean drawn outline." Done and measured: of 1174 stroke ends, none hangs loose apart from the lamp (175.9, 151.8), the point where
   the red outline closes on itself, and one red end that stops
   0.18 mm from the line it joins at (173.5, 151.6), less than a pen width.
3. "Red foot and black lip (136-190, 155-163): make this the horizon. Bring red and black fronts into one thin, even, parallel gap following the same
   curve, packed close on both sides, then let them peel apart upward; simplify the needle and double rim at (180-243, 69-150) to one fold so this is
   the event the eye finds." The gap is 1.9 mm at the foot and at x = 158, 2.5 mm at x = 150, 3.6 mm at x = 142, then opens to 25 mm at x = 102.
   So it is even for about 20 mm and not for the whole lip. The needle and double rim are gone; one fold remains, the black crest at (178-190, 135-150).

## Pens
- Black, "light that leaves": the rays of the outer flash that escape.
- Red, "light that ends": the rays of the inner flash, all of which reach r = 0, with the outline of their body and the seam.

## Drawing choices, declared
- Only the escaping part of the outer flash is drawn. It is a narrow beam, 1.30 degrees either side of straight out as the falling lamp-carrier measures it.
  The rest of that flash also falls in, and would cross the white. It is left out so that black means one thing.
- Rays of one flash lie closer together than a pen width near the lamp. A ray that comes within 0.57-0.85 mm of one already drawn is led into it over at most
  4.4 mm, so it looks like a branch. This moves a line by 0.57 mm in the median and 0.76 mm (0.023 M) at most.
- The rows of forks across the black sheet follow from this: from one row to the next the light has spread roughly twofold. The jump in tone at a row is that rule,
  not a front of light.
- The 0.06 M between the lamps and the time scale were chosen so that the gap can be seen. The small white leaf at (178, 148) is paper the outer flash has not reached yet.
- Black rays are evenly spaced along their wavefront at T = 15 M.

## Cut policy
Lines end on the frame (cut exactly), at r = 0 or on the seam, on the red outline, behind a nearer sheet, or in another line. Pieces under 7 mm left over at the
frame are dropped.

## Checks (`light.py`, run it to repeat)
- Wavefront positions against the solver of rounds 3 and 4: within 6e-9 M.
- Straight-out ray against the closed form: within 4e-8 M in time. Arrival at r = 0: 14.3381 against 14.3382 by quadrature.
- L/E along a ray: constant to 2e-9, and equal to the value set by the aim.
- Escape limit L/E = 3 sqrt(3): 0.1 % inside it the ray is at r = 25 at T = 90 M; 0.1 % outside it ends at r = 0.
- Near r = 2 the distance to the horizon grows as e^(T/4): factor 1.635 over T = 2 M, against 1.649 in the limit.

## Gate
PASS. 587 strokes, 37.8 m of ink, crowded share 0.4 % (limit 3 %), hotspot 48 mm (limit 55), pen-up travel 2.1 m, 2 pens.
The gate reads hotspots on a fixed grid. Over every position of the same 5 mm window the worst is 54 mm, at the top of the seam (112, 115).

## Honest self-score
Hierarchy 8, tension 8, negative space 9, pen craft 8, depth 8, legibility 7, cuts 9, mass 8. Truth 8, encoding 7, insight 7.
- Weakest: that the paper is the horizon still needs the title or a sentence. The eye gets "torn in two" first.
- The fork rows are strong enough to be read as wavefronts, which they are not.
- A few forks near the straight-out red ray at (140-152, 116-121) are less regular than the rest.

## Files
`piece.py` (the plate), `light.py` (rays and checks), `weave.py` (spacing and joins), `ripples.py` (copied). `drafts/v1`, `v2`: earlier official renders;
their `.py` files used earlier states of `weave.py`, so the PNG is the record. `drafts/crop_*.png`: full-size details. `drafts/ends.py`: loose-end check on `render.svg`.
