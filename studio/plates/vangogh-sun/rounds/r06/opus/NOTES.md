# THE BLACK SUN, round 6 (opus)

Kept from rounds 4 and 5: composition, tilt, hole position and size, single traces, the stream at the left, six pens, eddies at lower left and
upper right. Positions are mm from the sheet's top-left corner. Gaps are from a stroke's middle to the nearest other stroke (`drafts/gaps.py`).

## Owner's words
There are no marked boxes (`marks.json`) and no `feedback.md` for this poster; the ranking puts round 4 first.
- **"I think the Van Goghs need a bit more variety of colours".** Six pens, by stroke count: 914 deep blue, 737 light blue, 557 ochre, 489 orange,
  205 red, 177 near-black (the hole, and a few in the deepest night currents). The two blues now alternate by current everywhere, upper right included.
- **"and maybe more spacing".** 3079 strokes (round 4: 4328, round 5: 3186). Median gap outside the hole 1.38 mm. Only the brightest gas
  (0.83 mm) and the hole (0.67 mm) are tight.
- **Single pen traces, "not the recreation of the thicker one".** Every mark is one open line drawn once. Half are under 6.3 mm, 95% under 10.7.
  Exception: the curl that closes the hole is one 25 mm line, longer than the canon's 14 mm.

## Critic's technical fixes
1. **Photon-ring arcs stopping short.** Each arc now bends along the disk's inner edge and ends parallel to it. None of the arc ends is a crash end.
   The true arcs would go straight behind the near gas; the bend in their last few millimetres is drawn by hand.
2. **Hole corners.** The hole's outline is the overlap of the true shadow and the disk's inner edge, with corners rounded far less than before.
   The arcs follow it round the lower right corner, so the white wedge is gone.
3. **Lower lip.** The hole stops 0.78 mm short of the disk edge. Smallest distance from hole ink to any other ink: 0.66 mm (was 0.47).
4. **Kink on the right.** The bend of the stream now builds up over 185 degrees of disk azimuth instead of 120, and the flow is smoothed more.

## Critic's artistic fixes
1. **Blaze.** Left side 0.83 mm (was 1.01), right side 1.27 mm (was 1.34): ratio 1.5, was 1.3. Round 4 had 2.2, but its 0.60 mm is what the
   owner asked to open up, so I did not go back to it.
2. **Still eye.** The white oval is closed by a small curl. Stroke lengths and breaks vary, and the middle sits off centre.
3. **Sparks.** Light blue in the sun is only in two runs, near (163, 58) and (211, 133). Ochre and orange in the night follow a few currents.
4. **Outer edge.** The left fan turns down into the lower-left eddy. The upper-right eddy is a full closed form again. Where currents run off
   outward the drawing stops earlier, so fewer loose strokes are left.

## Which function the lines are level lines of
- **Gas and night:** one function PSI. Near the hole it is r, the radius of the gas seen there through the bent light; further out r is stretched
  smoothly into the stream and the eddies are added. Each stroke leans at most 5 degrees from it.
- **Hole:** its own smooth function, zero on the visible outline (class `Eye`).

## True and by hand
- True: r at each point (light paths solved from u'' = 3u^2 - u), the hole's size, the inner rim, the arcs above the hole, what hides what.
- Gas colour follows observed temperature (flux^1/4) with some random variation: approaching side ochre, receding side orange and red.
- By hand: stream path, eddies, outer edge, night colours, sparks, the hole's inner strokes, the arc ends, and spacing (tighter where flux is higher).

## Balance
The hot ochre mass left of the hole is held by the dark blue current at upper right; the large lower-left eddy by the small upper-right one.
The white crescent over the hole is the quiet place.

## Crash ends: 10 of 6154 open ends (round 5: 11, round 4: 126)
None has a physical reason. All are in tight turns, where a stroke's end points at the next ring: 4 round the hole's curl (163-168, 104-105),
4 in the lower-left eddy (67-73, 159-162), 1 in the upper-right eddy (245, 53), 1 where the left current turns (38, 106).

## Gate
Exit 0, PASS: 6 pens, 3079 strokes, 21.6 m of ink, crowded_share 0.002, hotspot 44 mm.

## Drafts
Eight renders are kept (v1, v2, v3a, v3 to v7), more than the three revisions asked for. v7 is the final. v1 to v4 went mostly on the outer flow
(v1 and v2 lost the upper-right eddy); v5 smoothed it, v6 opened the eddies, v7 darkened the hole. Each has its `piece_*.py`.

## Weak points
- The hole is still made of rings, so it can still recall a record.
- The outermost strokes at the bottom, left and top right still end as free tips pointing outward.
- A few small white flecks remain in the ochre where strokes did not fit.
- Not plotted; the ochre may look paler in real ink.
