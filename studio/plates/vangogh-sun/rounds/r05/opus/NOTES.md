# THE BLACK SUN, round 5 (opus)

Kept from round 4: composition, tilt, hole position and size, single traces, stream at the left, eddies at lower left and upper right.
Replaced: the flow (now one function), the light paths (now solved exactly), the hole's strokes, and all colour.

## Owner's words
There are no marked boxes (`marks.json`) for this poster.
- **"I think the Van Goghs need a bit more variety of colours".** Six pens: ochre, orange, red, light blue, deep blue, near-black.
  Strokes: 507 ochre, 475 orange, 212 red, 761 light blue, 1049 deep blue, 182 dark (hole, plus some in the deepest night currents).
  Whole strokes change pen, never part of one. Sparks: a few light blue in the gas, a few ochre and orange in the night.
- **"and maybe more spacing".** 3186 strokes (round 4: 4328). Distance from a stroke's middle to its nearest neighbour, outside the hole:
  median 1.39 mm (was 0.99), 5% tightest 0.99 (was 0.57). In the hole: median 0.69 mm (was 0.62), 5% tightest 0.52.
- **"single traces not the recreation of the thicker one".** Every mark is one open line drawn once; no capsules, loops or second passes.
  Half are shorter than 6.3 mm, 95% shorter than 11. A few in the hole reach 17.

## Which function the lines are level lines of
- **Gas and night: one function PSI over the whole sheet.** Near the hole PSI is r, the radius of the gas seen at each point through the
  bent light, so strokes lie along true orbits as they appear. Further out r is stretched smoothly into the stream, and the eddies are added.
  Each stroke follows PSI at its place with a small lean (at most 5 degrees) for the hand.
- **Hole:** a second function, zero on the hole's visible outline (`field.soft_fill`), so its strokes turn with the edge.
- **Inner rim and ghost image:** the true images of the circles r = 6.2 M, and r = 8 and 100 M for light that went round the back.

## Colour and physics
- True: r at each point, the hole's size (3 sqrt 3 M at 3.75 mm per M), rim, ghost image, what hides what.
- Gas colour is the observed temperature, T ~ (observed flux)^(1/4), plus a random variation and the clumps: approaching left side ochre,
  receding right side orange and red. The innermost gas is red because in this disk model its flux falls to zero at r = 6 M.
- Light paths come from u'' = 3u^2 - u, solved in piece.py. They agree with the kit's table except for r = 6.2 M near alpha = 65 degrees,
  where the table has a step of about 0.1 M that showed as a kink on the rim.
- By hand: the stream's path, the eddies, the ragged outer edge, the night's colours and sparks, the strokes inside the hole
  (which has no visible structure), and the spacing law (tighter where flux is higher).

## Crash ends: 11 of 6370 open ends (round 4, same test: 126)
- 4 are the ghost image going down behind the near gas at the rim, at (142-144, 104-107) and (184-188, 118-119) mm. Physical: the near disk is in front.
- 3 are in the innermost ring of the hole, (164-170, 103-107) mm, where the ring is so small that a stroke's end points at the next ring.
- 4 are in tight turns of the two large eddies, (69-73, 160), (240, 39) and (251, 55) mm, for the same reason. No physical reason; not removed.

## Balance
The hot ochre mass left of the hole is held by the dark blue band at upper right; the large light eddy at lower left by the small
eddy at upper right. The white crescent over the hole is the quiet place.

## Gate
Exit 0, PASS: 6 pens, 3186 strokes, 22.3 m of ink, crowded_share 0, hotspot 44 mm.

## Drafts
v1 to v4 are full renders with their `piece_v*.py`; v4 is the final. v5 only shortened the hole's strokes; the reshuffle gave 26 crash
ends, so it was dropped.

## Weak points
- A few small white flecks remain where strokes did not fit, for example near (158, 68) mm.
- The hole's rings still close round a small white eye near (167, 104) mm.
- The upper right eddy is smaller and nearer the sheet's edge than in round 4.
- Not plotted; the on-screen ochre may look paler in real ink.
