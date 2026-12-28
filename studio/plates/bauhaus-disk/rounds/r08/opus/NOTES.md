# ONE SURFACE, SEEN THREE TIMES (bauhaus-disk, r08, opus)

Same poster as r07: tilted disk, hole, bright eye, dark eye, red ghost, plan view, one orbiting body. The lines are generated in a new way.
Positions are mm from the sheet's top-left corner. 1 M = 5.7 mm in the image, 1.425 mm in the plan.

## The function
Every blue and black line of the disk is a closed level line of one smooth function on the disk:

    H = r - 13 * light - 16 * shift        (light and shift are each scaled to a maximum of 1; H in units of M)

- **light**: the true observed flux (Novikov-Thorne emission divided by (1+z)^4).
- **shift**: the true redshift dimming (1+z)^4 - 1, times a window (1 - 6/r)^3 (6/r)^3.
- At the inner rim H = 6 exactly, so the 6M ring is itself a level line. Far out H is close to r, so the lines become orbits again.
- In between H has two hollows. Loops in the hollow of the light are the bright eye, loops in the hollow of the redshift are the dark eye.
  All other lines go round the hole and both eyes.

The function goes through the exact lens map for the image and is drawn flat for the plan. The plan shows some of the same lines (those with
room at its scale). The ghost uses the same function through the second lens map, with its own levels.

## The owner's notes and boxes
- **r07, box x213-229 y128-144: "can we create more smoother continues defromantions".** The plan's rings used to stop on the outline of the
  bright eye. Now they part round the body and round both eyes, and close again. No outline is laid on top of anything.
- **r07, box x89-113 y93-127: "same here. is to crashing ans toping instead of adapting and continuesly creating the shaping".** The rings
  above the bright eye used to hit its edge. Now the outer rings bulge past it, the inner ones close round it, and the gap between two lines
  changes gradually.
- **r07, box x221-239 y146-159 (no text).** The pile-up between the bright eye and the 6M ring of the plan. Same cure. It is still the
  tightest place of the plan: the loops pass there about 0.5 mm apart, some a little less.
- **r06: "more tanget! but we are going well".** No line ends anywhere: 0 open ends, 0 crash ends. r07 measured with the same gate: 540 and 330.
- **"It's not a sticker, it's the piece all together" (STUDIO.md).** Colour goes by whole line: black for a loop of the dark eye, blue for the
  rest of the disk, red for the ghost.
- **"Too offset, parallel, and not with some kind of scaling but stable" (STUDIO.md).** Each step between levels is set by the steepness of H on
  the sheet, so lines stand about 0.5 mm apart where they are closest and open to about 3.5 mm at the left tip.

## Where one thing hides another
The disk covers part of the ghost and of the hole. Those lines are no longer cut: near the edge of the disk each one turns, follows the edge
and runs back as its partner. So the hole is closed loops above the disk and a closed sliver below it, and the ghost is closed loops too.

## What is true and what is drawn by hand
- True: the lens maps, the flux, the redshift, the 6M ring, the shadow radius 3 sqrt 3 M, the thin red loop (all of the ghost disk that is seen
  above the hole, about 0.5 mm wide), the body at r = 12.07M in all three views.
- **Chosen by hand: the recipe for H.** The weights 13 and 16 and the window are mine. The lines are therefore neither pure orbits nor pure
  isophotes. The window pulls the dark eye outward: redshift really peaks at the inner rim, the dark eye sits at r = 9.3M. The bright eye
  sits at 8.3M; the true brightness peak is at 9.0M.
- By hand: the turns along the edge of the disk; the blank band between the two parts of the ghost; the way lines part round the body (a push
  that fades out, at most the body's own radius); the loops inside the hole (tone, not data).
- The two hollows in the ghost are the places seen as eyes in the direct image. They do not mark where the ghost itself is bright or dark.
- A disk point seen at image angle alpha appears in the ghost at alpha + 180 degrees. I checked that by tracing rays; drafts v1 and v2 had it wrong.

## Checks
51 lines of the finished SVG, up to 9 points each, traced back to the disk with a separate ray integrator: H stays constant along each line to
within 0.023M (half of the lines within 0.01M). Not covered: the ghost, and points within 22 mm of the body, where lines are pushed on purpose.

## Balance
Black eye, upper right, against the open left tip and the blue eye, lower left. Red ghost and plan hold the lower right. The hole is the
darkest form. Quiet areas: upper left and bottom left.

## Gate
PASS, exit 0: 3 pens, 151 strokes, ink 22.8 m (r07: 24.0), travel 0.9 m (r07: 4.9), crowded_share 0.029 (limit 0.03, so close to it), hotspot 51 mm
(limit 55), crash_ends 0, open_ends 0.

## Weak points
- The dark eye is lighter than r07's black flame. A darker version (drafts/v2) broke both ink limits.
- The black arm above the hole has wide gaps at its left end, while the same loops are tight at the front of the disk. The view does that.
- The plan's eyes have 8 and 6 loops, against 19 and 13 in the image.

## Drafts
v1 to v8 in drafts/, then the final: more than the three revisions asked for. v1 far field ran off the page; v2 too crowded; v3 to v4 ghost
rebuilt; v5 to v8 ends of the ghost and gaps in the plan. base_box*.png are crops of r07, box_*.png the same places now.
