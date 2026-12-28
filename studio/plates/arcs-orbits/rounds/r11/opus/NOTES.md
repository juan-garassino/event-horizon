# ONE LAP, round 11: four ropes

**Idea.** One sheaf of 88 strands runs in from the foot of the page and splits into four ropes round one hole. The ropes run
1, 1/2, 1/4 and 1/8 of a lap: what four bodies released together have done when the innermost closes its lap.

## The owner's notes and what was done
- r09, all three sheets: "still we need to improve (a lot) the three of them particularly the second one"; eight pleats not
  enough. The diagram is gone: no fan, start-line bar, orbit rings, beads, discs or box. All line generation is new.
- r08: "more lines but thoughtfully, that is just bullshit... if not we will just remove it, if you cannot do something better".
  Every strand has a job: the inner one is the orbit, rust ones count lost time, teal ones lived time. Their gaps open
  from 0.5 mm at the hole side to about 1.6 mm at the belly of the far ropes, and close again at the ends.
- r07: "one lap is missing lines... why there are so many but not more?" The number now has a reason: 22 strands in each
  rope, so that the lost share comes out near a whole number of strands.
- r03: "this is also better, but needs review and a bit fewer parallel lines". Strands swell, squeeze and end in turn. White
  separates the ropes.
- Boxes: no `marks.json` exists under `studio/plates/arcs-orbits/`, so no millimetre boxes could be checked one by one.

## What is true
- Orbits 6M, 9.52M, 15.12M, 24M; angle run phi(r) = T r^(-3/2), T = 2 pi 6^(3/2). The inner edge of each rope is a true
  circle at that radius from the start line on, and its tip is at exactly 360, 180, 90 and 45 degrees. The start line is the
  horizontal through the hole's centre, to its right. The innermost orbit is a closed circle: one lap.
- Lost share 1 - sqrt(1 - 3/r) = 0.293, 0.172, 0.105, 0.065. Shown twice: rust strands 6, 4, 2, 1 of 22 (rounded from 6.4,
  3.8, 2.3, 1.4), and in length, exactly: the last teal strand stops at phi sqrt(1 - 3/r); only rust goes on to the tip.
- Hole: radius 2M, same scale.

## What is drawn by hand
- The strands are level lines of the strand number k(r, angle), a smooth label that counts outwards from the orbit in each
  rope. They are generated directly as curves, not contoured from a grid. Only k = 0 is a physical orbit; the width,
  swelling and staggered ends of the other strands are design, not data.
- Everything below the start line (the common sheaf) is composition: quintic curves that meet each rope along its own
  direction. It is not a trajectory before release.

## Balance and edges
- Weight: the sheaf at lower right against the dark hole and closed ring at left; quiet white at top left and bottom left,
  with the small title on the same foot line as the sheaf.
- Ends: strands close up to 0.5 mm from their neighbour and stop as free tips. The sheaf leaves through the foot of the frame.
- The rust lap tip and the arriving rope meet as a tangent at the start line, no crossing.

## Gate
PASS: 110 strokes, crowded 0.0 %, hotspot 48 mm, 3 pens. crash_ends 4, all joins inside the letters of the title (E, A, P);
none in the drawing.

## Drafts
d1: 17 strands, lumpy roots, combed tips. d2: 22 strands, longer tapers, sheaf still cut at the corner. d3: ends close up to
their neighbour, lap closed as a ring. d4 (final): outer ropes straightened, no crowding left.
