# last-thread, r06, opus-a: "Down to one line"

Finishing round of `r05/opus-a` and its parent `r04/opus-a`. Coordinates are sheet millimetres (x from the left, y from the top; frame 15-282 by 15-195).

## Kept from the anchor
- The striped sheet that fills the left half, cropped by the frame, turning round an eye and pulled out to the right into a thread.
- Same mass (57.5 m of ink; r04 had 53.5 m, r05 52.1 m), same two pens, no text.

What changed is the drawing: the thread really thins to one line, the right side is form and not filler, and lines end on something.

## What is inside, and why it is true
The whole sheet is inside the hole; nothing outside is drawn. Inside, r is the time, and space at one moment is a tube. One comoving piece of space, t = -T to T, is followed from the horizon (r = 2, the widest hoop) to the last moment (r = 0). Its moments stand on one axis at one true scale (72 mm = 1 M both ways): hoop radius r = 1 + cos(eta), distance along the axis x = T tan(eta/2), so r(x) = 2T^2 / (T^2 + x^2). The girth goes to zero while the length has no end. The end is a line, not a point.

Five pieces, T = 12, 4.5, 2.6, 1.65 and 0.175 M, share the axis and the horizon hoop. Each is slimmer than the one around it. The four longer ones are cut open: only the far wall is drawn, up to its own outline. The shortest is whole.

It is a stack of moments, not a funnel in space and not a photograph.

## What each pen means
- **Black: space.** Edges of the stripes are exact light rays sent one way round (phi + eta = const). The lines between are tone, not extra rays. On the body the tone is one even dark. On the walls the pitch is 0.62 mm x sqrt(2/r), so they pale as space closes.
- **Red: one sheaf of light.** Its first ray leaves the very top of the horizon hoop and ends as the lower edge of the thread: from top to bottom, half a turn, which is all that light can do before the end.

## Owner notes
- **"siii! this BUT BEEEETTER and we are at 90%"** (r04 and r05, all four sheets): same composition. Better is the thread: from the shoulder at (145, 105) it narrows for about 90 mm, closes at (234, 87), and one line goes on for the last 49 mm to the right frame at (282, 77).
- **"yes, but more, to much white"**, **"i think theres to much wahite, but is on the good side"**: ink reaches all four sides; the right side holds four nested striped walls. White remains on purpose round the last line. The bare areas at (192-206, 40-130) and (207-220, 50-90) are larger than I would like.
- **"to cilindric"**: no plain cylinder; every form swells and narrows.
- **"good direction"** (stepped spiral ramp): only the spiral is here, in the eye at (110-150, 60-103). No steps.
- **"full representations please and cut the lines with intention"**: see the cut policy.
- **"horizon is too sharp of a cut"**, **"what's inside?"**, **"what's outside?"**: there is no blank disc and no ring. The horizon is the rim where the body's stripes give way to the next wall (x about 185-194). Inside is everything; outside is not shown.
- **"dont go far from the science neither! is about time space curvature and singularity"**: `check.py` tests the drawing against the plate's own physics module.

## Critics' mandates
r04/opus-a
1. *"replace the even hatch with more of the form ... Remove the seam at x 170-174"*: met. The hatch is gone; the walls carry the same stripes and meet along drawn edges.
2. *"Clean the cuts: lower left corner ... and upper left corner ... End every backdrop line on the thread's drawn edge, without the white gap"*: corners met, both lie inside the body. Backdrop lines stop about 0.3 mm from the thread's edge so ink does not pile up; a hairline gap is visible close up.
3. *"end a dropped line smoothly on its neighbour with no hook or jog, and resolve the eye into one closed innermost curve"*: mostly met. The eye's edge is one curve that runs into the thread's upper edge at (125, 101). The two innermost tone lines still bend tightly at their left ends (122, 99).

r05/opus-a
1. *"make the thread the climax: carry the red as a bundle of 3 to 5 lines, clear the black lines crowding it, and let the body taper along that length so it ends as a long line, not at a node"*: taper and long line met. Red is a bundle only as far as the shoulder; from about x = 160 it is one line, because the sheaf is then narrower than a pen can split.
2. *"Make the checks and stripes one surface ... Bring in the stepped ramp there"*: one system of stripes, hard edges where a front form hides a back one. Checks and steps are **not** used.
3. *"resample the faceted outlines ... remove or complete the fragments at the left margin ... not nested loops"*: met.

From r04/opus-b and r05/opus-b
- *"remove every rounded meander"*: none.
- *"make the bands visibly thin and merge into one dark line ... at least a quarter of the sheet width"*: the thread takes about half the width, the single line 18 percent of it.
- *"cut it to a narrow ribbon or needle ... stops at half a turn"*: the red narrows to a needle and stops at 173 of 180 degrees.
- The *"true checker"* is not used.

## Cut policy
A line ends at the frame, on the outline of its own form, behind a nearer form, or on the neighbour it merges with. Read back from `plate.gcode`: of 1,814 line ends all but one are at the frame or within 0.75 mm of another line (the last is 0.93 mm away, at (190, 111)). Shortest stroke 5 mm, median 50 mm. No path is drawn twice in the thread.

## Choices that are not physics
- Where the body is narrower than 1.1 mm it is drawn as one line. Its true width at the frame is 0.62 mm.
- For the same reason the red stops at 172.9 degrees; the last 7 happen inside that line.
- In the thread, stripe edges closer than about 0.5 mm are joined midway.
- The number and width of the stripes, and the five values of T, are choices. The bare stripe behind the last line was placed there on purpose.

## Numbers
- Gate **PASS**: crowded share 0.013 (limit 0.03), hotspot 53 mm (limit 55) at (132.5, 107.5), 907 strokes, 57.5 m ink, 3.3 m travel, page used 0.97.
- Ink is **above the 15 to 40 m aim**, kept for the mass the owner asked for. The hotspot is close to its limit.
- `check.py`: surfaces match the tested tube to 2e-8 M, rays match `light_turn` to 1e-6.
- Drafts: `v1` and `v3` are official renders, `v2` is a development proof. More proofs were made outside this folder. `crop_*.png` are cut from the final render.

## Self-score
Art: composition 8, focal point 8, line quality 7, depth 7, completeness and cuts 8, mass 8. Science: truth 8, encoding 7, legible without a caption 6.

Weakest points: the lower right (225-262, 140-185), where two walls run nearly parallel and their stripes interlock in short pieces; the pale strip right of the body; and a last line that is one pen width, so it depends on the white around it to be seen from 3 m.
