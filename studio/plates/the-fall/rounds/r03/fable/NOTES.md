# The Fall, round 3, fable: "Swept"

**Concept.** The faller's sky in true areas, falling down the sheet. Across, distance from the fall line is solid
angle: x = axis +/- 112.1 mm x (1 - cos psi), so equal widths are equal areas of the view. Down is log r, 45.0 mm per
e-fold, top frame 60M, bottom frame 1.1M. Each black line is the first image of one ring of the real sky, 66 equal-area
rings (cos sigma = 1 - 2k/66), so line density is real sky per unit of view. Red is the second image of the star straight
behind (sigma = 180), which is the lip. The dark is bare paper: a hairline 43 mm from the left frame at the top that
opens into a bell taking the bottom-left third of the sheet (86 mm of the 267 mm bottom frame). To its right the whole sky
is crushed against the lip and thins toward the right frame; to its left the sky is pushed off the sheet.

**Cut policy.** A line ends only at the page frame. Every one of the 84 lines starts on the top frame; 67 end on the
bottom frame and 17 on the left frame, pushed out by the opening dark. No line starts in mid-sheet, none ends at the lip,
no mask, no pen lifting (spacing 0). Largest gap between a stroke end and the frame: 0.10 mm. Shortest stroke: 87 mm.
The star straight behind (k = 66) is a dead straight line on the right frame itself and is not drawn, as the brief allows.

**New idea: the frames are the sky's own limits.**
- The right frame is psi = 180, the point straight behind the faller. Right of the fall line the sheet holds the whole
  sky at every radius, so nothing can enter or leave through that frame. The rear sky is not cropped at a chosen angle;
  it is all there, and its stretching shows as the open paper at the lower right.
- The left frame is the angle the lip has at the last radius (51.8 deg at 1.1M). The left lip therefore runs into the
  bottom-left corner, and every line on that side is swept through the left frame by the dark before the sheet ends.
  At that angle all tracks move outward, so no line ever enters from the left: the ring count and the last radius were
  scanned until no line grazed in and out of the left frame (v1 had two such arcs, one 31 mm long).
- These two rules fix the scale (267 mm = 2 + 0.382 units of area) and the axis position. Nothing is free except N and
  the two radii.
No earlier candidate had a frame that no line can cross, or a crop set by the lip's own final angle.

**Kept.** From r02/opus and r01/opus: equal-area width, log r, equal-area rings, lines computed past both radii and cut
by the frame, the hairline start at 60M (the r02/opus critic's third mandate). From r01/fable: vertical fall with an
off-centre axis. From r02/fable: twice the stars of r01 under one law, red for the lip only as outline of the void.
Physics is the brief's `data/physics.py` (`Fall.view`), cached in `sky.npz` (`build_cache.py`, or piece.py builds it).

**Mandates of the r02/fable critique.**
1. *Even sky along the top frame.* Done. At 60M the spacing is 2.4 to 4.7 mm with median 3.0 mm, regular right up to the
   mouth; the knots are gone. It is not perfectly even because at 60M the faller's speed already shifts the sky (the
   brief's 81.4 deg for the sideways star).
2. *Bundle tightens on the way down, equal-area scale, narrow dark band at the lip, sparse rear sky to its right.* Done.
   Median spacing 3.0 mm at the top, 2.4 at mid-height, 1.2 at the bottom frame, with 0.59 mm at the lip. The widest
   rear-sky gap grows from 4.7 mm to 66 mm. Hotspot 42 of 45 mm.
3. *Both lips to the bottom frame, axis further off centre, no corner offcuts.* Axis at 43 mm from the left frame (16
   percent across; was 39 percent). No offcuts: shortest stroke 87 mm, all lines start at the top frame. The right lip
   meets the bottom frame; the left lip meets it at the bottom-left corner (the red line leaves just above the corner,
   because the sigma = 180 second image lies 0.1 to 0.4 deg outside the true edge). I did not bring the left side's black
   lines to the bottom frame: that needs a wider left crop, and then rear-sky lines enter through the left frame
   in mid-sheet, which is the stub the r01 critic and the owner objected to.

**Other critics.** r01/fable: no stub, no mid-air start, final sweep given the lower half of the sheet, dark read as a
tone against a bare bell. r02/opus: knots built with the gate headroom (hotspot 42, was 29), lips tied to the sheet
(corner and frame), start from a point (the two red lines are 0.6 mm apart at the top frame).

**Owner.** Standing feedback: full representation (the whole sky is on the sheet right of the fall line), lines cut with
intention (only by the frame, and on the left by the frame because the dark pushes them there), no rim, no dashes. The two
feedback.md files in r01 say only "?!?!?" and "?!?!?1". I read that as "I cannot tell what this is", and answered with
a bigger, plainer void, an even field to measure it against, and a single red outline. That reading is a guess.

**Checks.** The cache reproduces the brief's self-check table to 0.01 deg (lip 17.32 / 42.10 / 62.79 at 10M / 2M / 0.5M;
sigma 90: 81.36 to 72.55; sigma 150: 144.88 to 109.31). Nothing is marked at 2M (27 mm above the bottom frame) or 3M
(45 mm). Tracks of one order do not cross (spacings positive at every height tested).

**Gate.** PASS: 2 pens, 84 strokes, 14.7 m ink, 0.6 m travel, crowded_share 0.0, hotspot 42 mm at (112.5, 192.5),
page_used 0.86.

**Drafts.** v1: 48 rings to 0.7M, two red lines per side. Deeper and darker void, but two arcs grazed the left frame, the
red pair read as a double strike, and the top was sparse (4.5 mm). v2: 60 rings to 1.15M, one red: clean, hotspot 38.
v3: 66 rings to 1.1M, hotspot 43. render.png is v3 with a smaller cache file (hotspot 42).

**Weak points.**
- The fall stops at 1.1M, where the dark is 19 percent of the sky (lip 51.8 deg). "Half the sky" is not reached. Going
  deeper costs rings one for one: the sheet cannot hold both a dense field at the top and the squeeze at 0.5M.
- 14.7 m of ink is under the 15 m the Wave 2 note calls timid.
- Depth is flat by declaration; it comes only from the even far field against the crushed band.
- The widths cannot be read as angles without knowing the scale is area. The left frame cuts the near side at 51.8 deg,
  so the sheet is asymmetric by crop, not by physics.
- One red line per side is a thin use of the second pen.

**Self-score.** Hierarchy 8, grid 8, tension 8, negative space 8, pen craft 9, concept 8, depth 6.5, completeness 8.5,
mass and surprise 7. Art average 7.9. Truth 9, encoding 8.5, insight 8.
