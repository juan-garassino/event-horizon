# Wound Spokes, r09 / opus-a: the whirl does not stop at the horizon

Built on r08/opus-a (thumbs up). Positions are mm from the left and top edges of the sheet.

## Concept
Same storm: two fans of gas ruled with nested chevrons, wound by the orbit (T = 117M), seen from 60 degrees with bent light and light
delay. New: the lines the hole has caught are no longer cut at the horizon and capped with a dome. Each goes on through it and winds
into the singularity. The eye is made only of lines that come in from the frame.

## What is inside, and why it is true
- Outside r = 2.05M the sheet is the camera's picture, as before.
- **Inside it is not what the camera sees; no light comes out.** It is a map of the same gas, carried on along its free fall in ingoing
  Eddington-Finkelstein time, where nothing special happens at 2M. The moments shown lie on one surface that leaves the camera's light
  cone at 2.05M and is spacelike down to r = 0. Because it starts tangent to the cone, lines cross without a corner.
- The S-bend at the rim is the join of two truths: outside, gas seems to freeze and lag along the horizon; inside, it orbits on and falls.
- Two chevrons still have their tip between the horizon and the singularity: the two blue hairpins that close at about (108, 108) and (133, 111).
- **Drawing choices:** which spacelike surface (constants S0, FADE, SOFT; any allowed one gives the same crossing and end, with a little
  more or less winding), and the page scale inside (r to scale from the centroid of the horizon's image out to its rim).
- The photon ring and ghost image are not drawn. The brief keeps the disk opaque, which hides the ghost; a photon ring would be a hoop.

## Owner notes
- **"whats inside could be better"** (r08/opus-a): the whole eye, about (98-145, 85-124), is new. Dome and its 44 fill lines are gone; 28 lines
  whirl to one point near (122, 105), sparse at the rim and dark at the centre. The window is tighter (35.5M, was 40.75M), so the eye is 15% larger.
- **"seem to be repeated"**: different inside, no closed rim, closer crop. The whirl outside is deliberately the same.
- **"i think we are not breaking the wall of creativity"**: one line can be followed from the paper's edge to the singularity.
- **"full representations please and cut the lines with intention"**: 392 stroke ends: 240 on the frame, 132 at a pen change, 20 on another line
  at the singularity, 0 loose.
- **Mass, depth, 3D**: 35.5 m of ink; depth is the tilted plane and lines tightening to a point. There is no 3D surface.
- **"dont go far from the science neither! is about time space curvature and singularity"**: the horizon is a change of pen, not a wall; the
  singularity is where lines end. Checks below.
- **"addd red"** (r05, r06): kept, 4.3 m, the falling zone.
- **"horizon is too sharp of a cut"** (STUDIO.md): no outline and no chopped ends at the rim.
- No target rings, no hoop, no text.

## Critic of r08/opus-a
1. Replace the invented fill with a computed quantity: done, though with the gas itself, not the suggested horizon meridians.
2. Stop red strands stacking into an outline: done along most of the rim; at the top, (100-128, 76-88), two or three still run about a pen width apart.
3. No frame piece under 40 mm: done, shortest 40.4 mm. This leaves two small white bays, at the right (275, 53) and the lower left (30, 188).

## Pens
Black: whole chevrons, in orbit. Blue: chevrons whose tip is through the horizon, outside 6M and again inside 2M. Red: any stretch between 6M and 2M.

## Cut policy
Lines end at the frame or at r = 0. **Licence:** all lines at r = 0 aim at one point and would blot, so within the last few mm a line that comes
within 0.38 mm of a neighbour is led onto it and stops there. Real gas streams do not merge.

## Checks (`drafts/check.py`, pass)
- The inner surface is spacelike everywhere on a 600 x 200 grid. v1 failed this and showed it as straight jumps in the eye.
- 253 bits of gas integrated separately by the geodesic equation land on the drawn surface, worst miss 3e-5 (radians or M).

## Gate
PASS: 3 pens, 196 strokes, 35.5 m ink, 17.1 m travel, crowded 1.4% (limit 3), hotspot 55 mm (limit 55, so no margin), at the lower left frame.

## Drafts
`v1` surface not spacelike, jumps in the eye. `v2` fixed, crowded 4.2%. `v3` 7 caught chevrons per fan instead of 8, hotspot 56 and a speck in the corner.
Final: slightly wider ruling, window moved 0.1M.

## Weak points
Without this note a viewer cannot tell that the picture changes from "seen" to "mapped" at the rim. The eye is lighter than the coil around it.
The hotspot has no margin.

## Self-score
Hierarchy 9, grid 8.5, tension 8, negative space 8, pen craft 8.5, concept 9, depth 8.5, cuts 9, mass 8.5: average 8.6.
Truth 8.5, encoding 8, insight 8.5.
