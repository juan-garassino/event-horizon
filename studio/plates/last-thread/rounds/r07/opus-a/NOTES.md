# last-thread, r07, opus-a: "The last thread"

Finishing round of `r06/opus-a`. Coordinates are sheet millimetres (x from the left, y from the top; frame 15-282 by 15-195).

## Kept from the anchor
- The striped body that fills the left half, cropped by the frame, turning round an eye and pulled out to the right into a thread. Same place, size, axis, view and stripe count for the body.
- Same mass, two pens, no text.

## What is better
- **The thread.** It is drawn at its true girth all the way. Its strands are the same rays as the stripes, squeezed. They leave one by one, each ending on a neighbour. After the red ends the last ones close up. From about x = 215 there is almost no white left, and one solid black line, 1.3 mm wide there and 0.65 mm at the frame, leaves at (282, 77). It carries the last 65 mm; r06 had 49 mm of a single 0.3 mm line.
- **Its own silence.** Everything behind the thread stops at a clear gap (0.45 mm at the shoulder, 1.25 mm further on), and a slim fifth form, the sleeve, opens a white wedge round it that narrows with it to the frame.
- **The red.** r06 showed a stripe whose start was cropped, so nobody could see "half way". Now red is the stripe that starts behind the thread at (193, 128), climbs over the top, comes down round the eye and goes into the front of the thread. Far side to near side: half a turn, all of it on the sheet.
- **The walls.** Four new wall lengths. Where one form hides another, the hidden lines stop at one constant gap of 0.95 mm.

## What is inside, and why it is true
The whole sheet is inside the hole; nothing outside is drawn. Inside, r is the time, and space at one moment is a tube. One comoving piece of space, t = -T to T, is followed from the horizon (r = 2, the widest hoop) to the last moment (r = 0). Its moments stand on one axis at one scale (72 mm = 1 M both ways): hoop radius r = 1 + cos(eta), distance along the axis x = T tan(eta/2), so r(x) = 2T^2 / (T^2 + x^2). The girth goes to zero while the length has no end, so the end is a line and not a point.

Five pieces, T = 9, 3.2, 1.65, 0.75 and 0.175 M, share the axis and the horizon hoop. At the right frame they are 247, 125, 47, 11 and 0.62 mm wide: form after form, down to the thread. The four longer ones are cut open (far wall only). The shortest is whole.

It is a stack of moments, not a funnel in space and not a photograph.

## Pens
- **Black: space.** The skin of the five forms. Stripe edges are lines phi + eta = const, the paths of light sent one way round; the lines between them are tone.
- **Red: light.** One flash, followed once from the horizon to its limit.

The critic of r06 noted that black stripe edges are also light paths. That is still so: black shows which way space lets light turn, red is the one flash that is followed.

## Owner notes
- **"siii! this BUT BEEEETTER and we are at 90%"** (r04 and r05, all four sheets): composition kept; the work is in the thread, the red and the line endings.
- **"fill the sheet, far less white, bigger, cropped by the frame"**: all four frame edges cut the drawing. The white left is the bare stripes and the wedge round the thread.
- **"no plain cylinders"**: every form swells and narrows.
- **"full representations please and cut the lines with intention"**: see the cut policy.
- **"horizon is too sharp of a cut"**, **"what's inside?"**, **"what's outside?"**: no blank disc, no ring. The horizon hoop is the thin bare lip at the right of the body (x about 170-195). Inside is everything; outside is not shown.
- **"dont go far from the science neither! is about time space curvature and singularity"**: `check.py` tests the drawing against the plate's own physics module.
- Digest, *"the body must visibly thin and lengthen, form after form, into one line that leaves the sheet"*: five nested forms, then the thread from (125, 103) to (282, 77).
- Digest, *"the red mark gets only half way round"*: see above; it stops at (206, 93).
- Digest, *"Remove what only fills"*: no backdrop hatch, squiggles or nested loops.

## Critics' mandates
My line (r06/opus-a)
1. *"Drop the body lines in a regular order toward the single line ... Hold the wall hatch back by one constant clear gap of about 1.2 mm ... stop red just short of the black line"*: met. The gap is 1.25 mm, growing from 0.45 mm at the shoulder. Red stops 0.4 mm (centre to centre) before the black that carries on in its place.
2. *"Draw the front wall's silhouette as one continuous line to the bottom frame and end the rear family on it at one constant gap ... a black stripe stays black"*: partly. The gap is constant and the empty tab is gone. The edge between the two walls is drawn where a wall outline or a stripe edge lies there, so it is not one single line from top to bottom.
3. *"Remove dashes with both ends free ... Finish the wall contour that ends in white ... end the rest at one constant distance"*: met. No line end is free (see below). Tone lines end on the edge they run into, and run beside it for 2.4 mm at most.

The other line (r06/opus-b), taken over: *"a constant gap ... so the hatch ... arrive[s] at the thread"* and *"one single line"* for the last stretch; *"end dropped fold lines against a neighbour or the crease"*.

No critic asked for a blank hole, a thinner plate or a new composition, so nothing had to be overruled.

## Cut policy
A line ends at the frame, on the ink of another line, or at the clear gap that a nearer form keeps round itself. Nothing else.

## Choices that are not physics
- The number and width of stripes, the five values of T, and which stripe is red.
- Inside the thread the strands are spread evenly over the true width. Rays really crowd toward its two edges, closer than a pen can draw.
- Red stops after 171 of 180 degrees, where the body is 1.7 mm wide. The last 9 degrees happen inside a line too thin to show them.
- The clear gaps round nearer forms are a drawing convention.
- In the last 65 mm the pen lines touch or overlap on purpose, so that the thread is as wide as the body really is.

## Numbers
- Gate **PASS**: crowded share 0.012 (limit 0.03), hotspot 52 mm (limit 55) at (142.5, 107.5), 920 strokes, 58.8 m of ink, 3.4 m travel, page used 0.98.
- Ink is **above the 15 to 40 m aim**, kept because the owner asked for more and voted up sheets of 52 to 54 m.
- `check.py` passes: surfaces match the tested tube to 2e-8 M, rays match `light_turn` to 1e-6. The inked thread is as wide as the body to 0.03 mm at seven places. Of 1,840 line ends, 646 are at the frame, 708 touch another line, 72 stop with under 0.17 mm of white, 414 stop at a clear gap (or beside the next line), and none is free.
- Drafts: `v1` (blunt start of the solid line at x = 206), `v2` (thread too pale in the middle), `v3` (strands leave too early), `v4` = the final render. `crop_final_*.png` and `z_v4_*.png` are full-size details.

## Self-score
Art: hierarchy 8.5, thread 8.5, line quality 8, depth 8, completeness and cuts 8, mass 9. Science: truth 8.5, encoding 7.5, legible without a caption 7.

Weakest points:
- The lower right (225-262, 125-185) is still busy: two walls run nearly parallel there.
- The red under the thread, (188-193, 99-128), is only a few lines wide, so the start of the half turn has to be looked for.
- A white sliver about 0.1 mm wide is left inside the last line at x = 227 to 233.
- The hotspot at the shoulder is close to its limit.
