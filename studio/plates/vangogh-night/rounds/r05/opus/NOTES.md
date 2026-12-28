# NIGHT WITH A HOLE IN IT, round 5 (opus)

Base: r04/opus, first in the owner's `ranking.json`. The way the lines are made is new; nothing of the r04 code is kept.

## The owner's words, and what was done
No round of this poster has a `marks.json`, so there are no boxes to answer.

1. r02, thumbs up: **"single traes but is amazing! and is not blakchgole because is not deforming the space"**
   - The far sky is now calm: long currents with one regular wave, and small round stars. It has no swirls of its own.
   - Everything that bends is the lens. The gold river that would run straight across is pushed apart in front of the hole,
     squeezes along the Einstein ring and closes again behind it.
   - Inside the ring lies the same sky, small and mirrored, down to the shadow.
2. Chat: **"the vangogh ones need to be single traces not the recreationg ot eh thicker one"**
   - Each mark is one open pen line, drawn once. There are no capsules, hairpins or doubled passes. Closest pair of lines: 0.36 mm.
3. On round 4, recorded in STUDIO.md: **"the Van Goghs need a bit more variety of colours and maybe more spacing"**
   - Six pens instead of three: ochre, orange, light blue, blue-green, deep blue, dark.
   - Colour is painted on the unbent sky and carried by the lens. The river is ochre in the middle and orange at its banks;
     light blue and blue-green run through the deep blue in long streams. About one stroke in fifty outside the ring is a
     spark of the opposite colour. Colour changes only between whole strokes.
   - 3175 strokes instead of 3973. Middle distance to the next stroke: far sky 1.55 mm, ring 0.9 mm, hole 0.57 mm.
4. General notes: **"it is too crashing and topping"**, **"the cut! instead of tangency merges"**, **"missed balance, but also
   proportions, meaningful details"**, **"boundaries need to be created natively and naturally, not just with trims"**
   - Strokes run side by side with their neighbours. Crash ends: 18 of 6324 (r04: 27 of 7946).
   - The sheet has no frame and no mask edge. Each current starts and stops at its own distance from the margin.

## Which function the lines are level lines of
- **Outside the shadow**: psi(lens(page point)). `lens` is the exact Schwarzschild map: page point, viewing angle, total sweep of
  the ray (elliptic integrals, `lensed-sky/data/physics.py`), point on the unbent sky. psi is the stream function of the calm
  currents, parted round each star as water parts round a stone. Observer at r = 16 M.
- **Stars**: rings of equal distance from the star, measured on the sky and seen through the lens. This is why they are slightly oval.
- **Two stars near the line of sight**: each is seen twice, as opposite arcs of light outside and inside the ring.
- **Hole**: a captured ray turns through an angle L(b) before it crosses r = 2M. The strokes follow level lines of
  V + 0.3 sqrt(1 + U^2) + 0.36 max(L - 1.2, 0)^2, with U, V = that turn along and across the currents. L is exact; this
  combination of it is chosen by eye.
- **Orange line round the shadow**: the second Einstein ring, light that went once more round the hole. It is drawn 0.55 mm outside
  the shadow's edge so that the pen can separate them.

Check: `drafts/check_lens.py` integrates the ray equation separately for nine page radii. Largest difference 0.0002 mm.

## What is drawn by hand
- The sky itself: the wave, the tilt of 9 degrees, the bands and their colours, where the stars sit and how big they are.
- Line spacing, stroke lengths, where the pen lifts, a small slant and bow of each stroke, the mixing of two pens at a bank.
- Inside the ring a stroke may lean up to about 6 degrees from the level line, to stay beside its neighbour.
- Extra currents are put in where the lens opens the paper, and lines are left out where it squeezes them too tight.
- The sky far beyond the sheet, where the currents turn round. It shows only as the last millimetres beside the shadow.
- Second images of far stars (one stroke each) are left out where the currents run straight at the hole.

## Balance and proportions
- The hole sits at the golden section of the width. The Einstein ring is about twice the shadow (45.1 to 23 mm).
- The dark hole on the right is held by the long gold river on the left and the largest star at the upper left.
- The dark bands above and below the river run past the hole on both sides and tie it to the sheet.

## Gate
PASS: 6 pens, 3175 strokes, 30.4 m of ink, crowded_share 0.0, hotspot 44 mm, on page, exit 0.
Limits set by `piece()`: 6 pens and 4500 strokes, as STUDIO.md gives for this style.

The 18 crash ends: most are inside or right beside small stars, where a short stroke on a tight ring points at the next one. A
few are where the currents squeeze under the lower star arc and at the hole.

## Weak points
- Small white wedges stay at the left and right of the shadow, where the mirrored river runs into the hole.
- A small blank oval stays low in the hole, where its current turns round.
- Far-sky spacing is a little wider than the 0.8 to 1.4 mm in STUDIO.md, to stay near 3200 strokes on a full sheet.

## Drafts
More than the three revisions asked for. `t1` to `t11`: trials of the field, the strokes and the hole. `f1`, `f2`: polish.
`f3_three_pens`: the finished three-pen version (4349 strokes, 25 crash ends), made before the note on colours and spacing was
in the brief. `t12`: first six-pen trial. `final`: crops and crash overlay of this render.
