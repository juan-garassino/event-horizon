# SMALL UNIVERSE WITH A HOLE, miro-signs r02 (opus)

Gate PASS: crowded share 1.9 %, hotspot 54 mm, 493 strokes, 3 pens. An original arrangement; no known picture is restaged.
No owner boxes exist for this poster (no marks.json).

## What each sign is
Observer at infinity, 60 degrees from the disk axis, sky rolled 24 degrees, 6 mm = 1 M.
- **Black body**: the hole. Drawn at 4.55 M, smaller than its true shadow (3 sqrt 3 = 5.2 M), to leave the white gap the critic asked for.
- **Red ring**: the photon ring, centred at about the true 5.2 M. Its varying thickness is a sign, not a computed brightness.
- **Red blob**: the part of the disk we receive at more than 46 % of peak brightness, computed. It passes behind the line.
- **Long line**: one exact orbit. It peels away from the unstable circle at 4.4 M, makes a full tight turn, then flies out to 22 M.
  Every point is seen through the lens. Its width follows the slowing of the traveller's clock, plus a small hand pressure.
- **Ball on the line**: the traveller at its farthest point; red side faces the hole and disk, black side is night. Larger than life.
- **Two blue stars**: one star behind the hole and its two lensed images, on opposite sides, 16.1 M and 9.5 M out.
- **Two hourglasses**: light cones (blue future, black past) at 22 M and 9.6 M. Signs laid on the sky, not part of the view.

## Owner's words
- "picasso? and miro": flat blobs in red, blue and black, a star, one long swelling line, open paper, colour changing at the overlap.
  Picasso has his own plate (cubist-hole), so this one stays with Miro only.
- "missed balance": red mass low left against the large hourglass low right; big star top left against the ball at right; the open
  upper middle is the quiet zone. Clear paper is now about 23 mm top, 27 bottom, 22 left, 19 right (round 1: 24, 36, 22, 36).
- "proportions": hole, ring, orbit and star positions share one scale (4.4 : 5.2 : 22 M). Hourglass sizes 2 : 1.
- "meaningful details": every sign is listed above; the beads are gone.
- "not just lines": tone by pitch: hole 0.475 mm, line 0.52, blue 0.50 to 0.66, red 0.68, past cones 0.80.
- "boundaries need to be created natively ... not just with trims" / "too trimmed": each coloured cell has one closed drawn contour, also
  at overlaps, and its tone runs to that contour.
- "zig zags", "45 degree", "the parallel lines": no joined lines. The hole's fill is curved sweeps; a first draft looked like 45-degree
  hatch at upper right and was changed. The left of the red blob is still close to parallel, but it follows the disk's inner edge.
- "this is offsets?": the hole has no concentric rings. The photon ring and the line are bands, with strands along their length.
- "too tangent": the ball sits on the line, the small star is clear of it, and the line crosses the blob and the ring openly.
- "one-line things": none; every line has two edges and tone, except where a point closes.
- "what are the other bodies?": one body only, on its orbit.

## Critic's technical fixes
1. Hole: tightest safe pitch (0.475 mm; 0.45 fails the gate), bullseye removed, every other form more open. In the preview the pen
   is thin, so the hole still shows fine white lines; a 0.4 mm or wider pen should close most of them.
2. Overlaps: the line over the hole is one closed red cell; hole, ring and blob each close on their own contour. Stubs and flat cuts gone.
3. Orbit and ring: the line passes over the ring at right with a clear gap; the old left junction is gone. Red blob closes along the line.
4. Orbit weight: 1.6 mm far out to 4.9 mm at the whirl, between two smooth edges, with pointed ends. 1.6 rather than 1 mm so that it holds tone.

## Critic's artistic fixes
- Whirl: one extra tight turn, visibly separate from the fly-out. A second would lie on the first (within 0.1 M), so the line
  starts from a point there instead. That start lies over the hole: nothing comes out of the hole.
- White gap: even all round, broken only by the red crossing at right.
- Cones: redrawn in the time of falling rain (Painleve-Gullstrand), where light moves at -1 and +1 minus sqrt(2/r). The axis leans
  8.8 degrees to the hole at 22 M and 13.5 at 9.6 M. Both leans are true for their radius; the difference is moderate, not exaggerated.
- One body, no beads, small star filled, hole moved 5 mm right and 4.5 mm down.

## Checks and method
- Orbit: conserved quantity drifts less than 1e-12; farthest point 22.0 M; 1.33 turns drawn to there (drafts/check2.py). The light-bending code is round 1's,
  checked there.
- `flow_fill` is not used: in round 1 it stacked ink at the tips. The same idea (tone along one edge, ending on the other) is done
  here at exact pitch from distance fields.
- Drafts d0 to d2 are the earlier renders of this round.
