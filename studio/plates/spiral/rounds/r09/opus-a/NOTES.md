# Spiral, round 9, line opus-a: "Two threads, one light"

**Concept.** Two pen strokes. Black is a thread wound on the disk, seen by light that comes over the hole. Red is a looser thread on the same disk, seen by light that went round the hole. Each enters at the frame as a still line, trembles with the light that reaches us, goes still at 6M, falls, and closes on its own image of the horizon.

**New idea: the red is still where the disk stands in front of it.** Tremor means light that reaches us. The disk is opaque, so second-image light behind it never arrives: there the red is a plain line. It breaks into one bright red crescent only where it comes out below the disk's front edge. This keeps the red whole, stops red waves being inked over black waves, and is truer than r08.

**Second change: one scale in mm.** Tremor height = 16.5 mm x (F/Fmax)^0.71 for both pens and every turn. Equal height means equal light anywhere, apart from the fades listed below. In r07 and r08 lane width or lens magnification also set the size.

**Settings.** 74 degrees, camera rolled 30, 7.7 mm per M, hole at (167, 113.5) mm. Black: 3.05 turns to 6M. Red: 1.33 turns to 6M.

## Owner notes, one by one (mm from the top left)
- **r07/opus-a, "this direction but much better".** The clarity is kept: every lane has paper beside it, and the red crosses as a plain line. Ink is 15.1 m instead of 8.0.
- **r07/opus-b, "this is getteig really somewhere".** The tilted ribbon and the top-left entry are kept. The widest band is now the innermost, left of the hole, up to 16 mm at (95, 149), not the outermost.
- **r06/opus, "the red and balck shoudl be always visible not the black coversin the red? why it cuts?"** Nothing is cut or hidden. At the crossings, (130-165, 140-163) and (200-240, 92-120), red runs whole on top of black.
- **r06/opus, "both shouydl be more continues like one line drawing".** The SVG holds exactly 2 strokes; neither crosses itself.
- **r06/fable, "the red is cut".** Red is one line from (252, 195) to its horizon image at (200, 92).
- **r06/fable, "the black is not super continues we it gets to the horizon".** The tremor dies away near (215, 85). One wide still turn follows, a second comes in over the hole, and it eases into the horizon curve near (146, 124), without a corner.
- **r05/opus, "the lines start to much out of nowhere".** Two starts, both on the frame, both still: black (33, 15), red (252, 195). Black's tremor grows from nothing down the left side.
- **Red must not clot over the hole.** Three passes instead of four, about 0.9 to 1.2 mm centre to centre at (168, 72).
- **r03, "its missing the bottom part".** The red lobe is whole: the trembling crescent (lowest at y 172) and two still passes (y 149 and 153).
- **General: "cut the lines with intention", mass, depth, no text.** See the cut policy. Bands are wide on the bright left and thin on the right. No text.

## r08 critics
Taken from the critique of r08/opus-a: red flat at the crossings; at most three red passes; calmer right tips and the innermost left as the widest place. The 1.2 mm of paper asked for between red passes is not reached: the lens squeezes them together.
Also from r08/opus-b: no alternating long and short crests at the tips. Not taken: ending the red on the black horizon curve. The red closes on the horizon as seen by its own light, which is a different, larger curve.

## Cut policy
A line starts at the page frame (15 mm margin) and ends where it closes on its own image of r = 2. There is no other end. Checked on render.svg: the ends lie 0.14 mm (black) and 0.20 mm (red) from the line they join, less than the pen width.

## What is true, and what is chosen
- Every point uses the exact photon orbits in `data/physics.py`. Inside 6M both threads are free-fall paths, rounded over 0.3M where they meet the horizon.
- F is the observed flux of a standard thin disk on circular orbits. The power 0.71 compresses the contrast: the true left-right difference is stronger.
- Fades that are drawing, not light: the first 60 mm or so at the frame; tremors below F = 0.013 Fmax; swings under about 1 mm.
- The disk is taken to block light out to 16M in front, near the outermost black front lane. Below that edge the red light returns over 13 mm, which is a softening for the pen.
- Gas falling inside 6M is also taken as opaque, down to 4M. The brief calls it transparent. With transparent gas a short red tremor would show in the gap at the left foot, as in drafts/v1.png.
- The red path is still drawn where the disk would hide it, because the owner wants it always visible.
- Black and red are two threads, not one thread seen twice. Outside 6M the windings are chosen for the pen; they are not gas orbits.
- Wavelength is nearly constant and means nothing.

## Gate: PASS
2 pens, 2 strokes, 15.1 m of ink, travel 0.1 m, crowded share 0.014 (limit 0.03), hotspot 55 mm at (147.5, 142.5).
**The hotspot sits exactly on its limit of 55.** It is where red crosses two black bands. The reading depends on how the 5 mm cells fall: with nearly the same drawing shifted by 1 to 2 mm it read 56 to 58. Use sturdy paper.

## Drafts
v1 (tremor in mm and still red crossings; black front lanes overlapped, FAIL), v2 (74 degrees, clean lanes; hotspot 56, FAIL), render.png (still entry, clearer landing, PASS). Between them, low-resolution parameter sweeps were made in a scratch folder and are not kept.

## Self-score
Hierarchy 9, grid 7.5, tension 8.5, negative space 8.5, pen craft 8.5, legibility 9, depth 8.5, completeness 9.5, mass and surprise 8. Science: truth 8.5, encoding 8.5, insight 8.5.

**Weakest points.** Mass is only just at the 15 m target, and lighter than r07/opus-b (25.5 m). The petals at the lower-left tips are still open. The red crescent starts a little abruptly at (147, 163). The silhouette stays in the r07 and r08 family: a refinement with a new rule, not a new picture.
