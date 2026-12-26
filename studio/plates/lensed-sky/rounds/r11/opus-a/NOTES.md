# Lensed sky, r11, opus-a: "The torn patch, with its hole"

Finishes r10/opus-a.

**Kept from the anchor.** Calm frontal view, hole at the exact centre of the sheet, heavy black current to all four frame edges, black eye at lower left, blue nest at upper right, red crowding on the shadow, the ruled ball inside, true scale, no text. Moved a little: observer 11.5 to 11 M, ruling axis tilt 38 to 44.1 degrees and page direction 200.75 to 207, ring 85 to 84.4 mm.

## What is inside the hole, and why it is true
The horizon, ruled with the same circles as the sky. A ray with b < 3 sqrt 3 M falls in and lands on r = 2M after turning by L(b) = integral from 1/11 to 1/2 of du / sqrt(1/b^2 - u^2 (1 - 2u)): zero at the centre, unbounded at the shadow edge.
- **Ball**: the horizon's whole first image, front and back, 36 closed circles, one every 5.006 degrees.
- **Between ball and edge**: its second image, one crescent and two full rings (16.6, 71.7, 126.8 degrees, a 55.1 degree step). They tighten onto the edge from inside. All three are also circles of the ball.
- The shadow edge (48.86 mm) is not drawn. It falls where black changes to blue.

It is a map of where light rays end, not light.

## Pens
- **Black**: the sky seen directly, and the hole.
- **Blue**: starlight that went more than half way round the hole, from the half of the sky round the pole at lower left.
- **Red**: the same, from the other half of the sky.

Colour is now only ever outside the shadow. Nothing on the sheet explains this.

## Owner notes
- "but whats inside", "what about inside": the ball and its second image, x 100 to 197, y 56 to 154 mm.
- "whats outside?": the direct sky, to the frame on all four sides.
- "MORE": 37.6 m of ink (r10 37.0, r09 33.5) and 60 closed loops inside the ring, the same count as r10. The blue nest has five crescents, was four.
- "this BUT BEEEETTER": the same sheet; what changed is the arrival at the hole, the tips, the frame and the pen logic.
- "horizon is too sharp of a cut": no outline and no chopped ends; rings close in from both sides.
- "full representations please and cut the lines with intention": see the cut policy.
- "dont go far from the science": every stroke is one computed circle, nothing is stretched.
- Mass, depth, 3D, almost no text: the ball reads as a solid; no text.

## Critic mandates (r10/opus-a)
1. "Make the shadow edge appear ... in black ... Re-pick those loops from the 35 circles already drawn, at one uniform step, with none below about 40 deg": done, except that one loop is 16.6 degrees across its pole. The critic's concern was collapsed loops. That one lies on the side where the image is open, so its two sides stay apart. The collapsed loop is gone.
2. "Set one nib per colour": not done in the files. The studio fixes a 0.3 mm pen and the renderer draws every line at 0.3. Advice for plotting: 0.2 mm red, 0.4 mm blue. At 0.3 mm the six reds at right, about (198, 105), will still fuse.
3. "Clean the tips and the frame": tips are now resampled down to 0.06 mm steps and turn as curves. The line grazing the right frame moved from 0.2-0.6 mm to about 0.6 mm inside it: better, still visible. The shortest corner lines are still 2.5 mm.

From r10/opus-b I took black inside the hole as a full family of its own, and its critic's point that the edge should be found by the lines tightening on it.

No critic asked here for a blank hole or a thinner plate, so no conflict with the owner.

## Cut policy
Measured in render.svg: 181 open strokes, all ends on the frame (0.000 mm off); 67 closed loops. No masking, no lifts, no occlusion.

## Ruling
One set of angles, 0.5562 degrees apart. Direct sky: every circle. Second sky: every 16th (8.9 degrees), 20 loops, red and blue alike. Ball: every 9th. Horizon's second image: every 99th. Third sky: one circle, at 89.5 degrees. Spacing compares within one image, not between images.

## Checks
- `horizon.py`: L(b) against quadrature 9e-13, against u'' = -u + 3u^2 7e-10 rad.
- `check_plate.py` takes points from the finished SVG and integrates each ray. Worst distance from the intended circle: direct sky 0.006 degrees, ball 0.045, second sky 0.20, horizon's second image 0.8, third sky 3.2. The last is consistent with the file's 0.01 mm rounding, on a line only hundredths of a mm from the edge at its tightest.

## Gate
PASS, with no room left: crowded_share 0.030 (limit 0.03), hotspot 55 mm at (187.5, 72.5) (limit 55). 248 strokes, 3 pens, 37.6 m ink, 2.0 m travel.

## Weak points
- Both gate numbers sit on the limit.
- Six reds fuse at right with a 0.3 mm pen. At upper right the blue hairline and the last black ring nearly touch. Let black dry first.
- The third sky is one line and reads as a rim. At true scale there is no room for more.
- A white band remains between ball and edge at left and bottom. It comes from the wide step there, which the gate forces.
- The blue nest is still light beside the black current.

## Drafts
v1: passes with more room (0.027), four black loops, one of them collapsed to dash-like tips. v2: identical to the final. Trials are in drafts/trials.

## Self-score
Hierarchy 8.5, grid 8.5, tension 7.5, negative space 8, craft 7.5, legibility 8, depth 8.5, completeness 9, mass and surprise 8.5: average 8.2. Science: truth 9, encoding 8.5, insight 8.
