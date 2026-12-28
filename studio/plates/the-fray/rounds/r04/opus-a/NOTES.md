# The Fray, r04, line opus-a: "Down the Well of Time", finished

Anchor: r03/fable (thumbs up, "this BUT BEEEETTER and we are at 90%"). Positions are mm from the left and top edges of the A4 sheet.

## Kept from the anchor
The view (camera in the future, inside the coil, looking back down the time axis in true perspective), the red vortex round a
black well, the white crescent between them, the rope entering at the upper right, the black sheet thrown over the top left
corner, the quiet lower right, two pens, no text, no column anywhere. The code starts from its piece.py.

## Changed, and why
- **The strands are all whole.** The anchor drew only every second strand on the first turn and lifted lines that came close.
  Here 36 + 36 worldlines are each drawn once, frame to frame (black) or frame to r = 0 (red). No thinning, no lifting.
- **Release times.** A shift in T is an exact symmetry, so release times are free. They are now chosen so that the rope is
  evenly spaced on the page (median 0.53 mm, 5 to 95 percent 0.50 to 0.82), with a little more room between the first releases.
- **Camera.** Farther back (T = 410 instead of 374, longer focal length) and moved to the other side of the axis, so r = 0 runs up
  and to the right on the page. This one move untangles the throat: the ends no longer fold over each other.
- **The cord of five undecided lines is gone.** It cut the wedge in two and made the slanted comb at the upper left.
- |dL| per sign 4.6e-3 to 1.72e-2, still one uniform law in log with equal counts (the anchor had 4e-3 to 1.5e-2).
- The whole wedge is now inside the frame, so the red fan is no longer cropped by the bottom edge. This is the largest visible
  departure from the anchor.

## Inside the hole
The horizon r = 2 as rings, one per moment (31, their lower part hidden behind the red), sinking to its infinite past (the vanishing point at 104, 123); it darkens smoothly
with depth. The red strands cross r = 2 without a mark, because nothing happens to them there, and go on to r = 0. The singularity
is the thin red line: 36 strands, 36 separate ends on it, 0.34 to 0.54 mm apart over 13.8 mm. True because the paths are drawn in
rain time (Painleve-Gullstrand), which is regular at the horizon; the integrator runs them to r = 0.
The rings stop 3 M before the first strand crosses: later rings would lie in front of the red. The ring step is a tone, not a clock.

## Owner notes
- "this BUT BEEEETTER": same view; the effort went into the throat, the split and the line ends.
- "the cylinder" / "the part that is like a cylinder remove the good thing of the others": there is no column or bar on the sheet.
- "full representations please and cut the lines with intention": see cut policy. check.py lists the reason for every stroke start
  and stop: 222 at the frame, 225 behind a nearer turn, 36 on the singularity, 0 unexplained.
- Mass, depth, 3D: 39.3 m of ink (anchor 34.1), a dark tight rope far away that loosens as it comes nearer.
- "about time space curvature and singularity": time is the depth, the singularity is where the red ends.

## Critic mandates (r03/fable)
1. *"Every red strand runs clean to its own visible end on the axis ... a tapering red blade."* Done, at (115-128, 104-115). No stubs,
   no cut row. At true pen width neighbouring reds merge just before they end: over less than 1 mm
   at the lower end and up to 2.5 mm at the upper end. The solid red is 0.8 mm across at its widest: that is the blade.
2. *"One crisp, continuous edge and an even white gap ... or be removed."* The thin cord is removed. Every crossing left has one
   rule: lines behind stop 0.55 mm outside the front turn's outermost worldline, which is itself one unbroken line. Upper left
   (55-160, 20-60), upper right (212-228, 15-50). The gap is 0.55 mm, not the 1 mm asked: it matches the rope's own spacing.
   Measured on the finished sheet at all 164 tips: 0.51 to 0.72 mm to the line in front.
3. *"Black and red run as one evenly spaced rope with a single clear colour boundary, then open a growing white wedge."* Follow the
   boundary from the top (105, 20) down the left limb: gap 0.54 mm at the top, 0.65 upper left, 0.97 lower left, 1.8 at the bottom,
   about 4.5 on the right and about 14 back at the top. No black line touches the red there any more.
   The closest black and red on the sheet are 0.38 mm apart, in the incoming rope at the upper right.

## Pens
- Black: what never reaches the singularity (the matter that escapes, and the horizon itself).
- Red: what ends at the singularity, and the singularity.

## Cut policy
A line starts and stops at the frame, on r = 0, or 0.55 mm outside a nearer turn of the ribbon. Crumbs under 2 mm between two
such edges are left out (34, the longest 0.6 mm). A horizon ring that would stop just past the red axis is trimmed to
0.55 mm before it; this trim happens after the count of stroke ends quoted above. The field runs off the frame at the top, the bottom,
the upper left and the upper right; the lower left and lower right are left as paper.

## Gate
PASS: 243 strokes, 39.3 m, crowded_share 0.004 (limit 0.03), hotspot 52 mm (limit 55), 2 pens, page_used 0.79.

## Checks
`check.py` passes: physics module check, energy along the strands, uniform ladder, rope spacing, monotone wedge, stroke ends.
No new physics was needed.

## Weaknesses
- Where the red fan passes in front of the rope's own red (45-110, 105-170) the crossing is very shallow, so the hidden lines slip
  under it one by one. The gap is even to within one line spacing, but at 30 cm the tips can be seen.
- The red crescent on the right is lighter than the anchor's (about 0.9 mm between lines instead of 0.5). The weight moved to the rope.
- "Ten times closer buys half a turn" is still only implied: the ladder covers 0.57 decade.
- The lower left corner is bare paper now that the cord is gone.

## Drafts
v1 (axis at 35 degrees, 34 + 34 strands), v2 (axis at 40), v3 (36 + 36; the red strip on the left limb only 3 lines wide). Each PASS.
Parameters were searched with quick previews outside this folder; the crops named v1_ to final_ are what was inspected.

## Self score
Hierarchy 8, grid 8, tension 8, negative space 8, craft 9, legibility 8, depth 9, completeness 9, mass and surprise 8 (8.3).
Science: truth 9, fidelity 9, insight 8.
