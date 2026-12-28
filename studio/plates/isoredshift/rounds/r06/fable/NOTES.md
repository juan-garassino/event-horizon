# r06 / fable: Isoredshift at 75 degrees, both sides whole, seen from further back

**Concept.** One field (1+z, Luminet eq. 19) on a thin disk 6M to 160M, seen 75 degrees from the disk axis at 3.18 mm per M.
The near side lies flat under the hole and the far side arches over it. Ten blue levels fan across the left 40 % of the sheet,
two of them closing as whole lobes; thirteen red levels sweep right, five closing as whole lobes. The black no-shift line comes
down from the top frame, lands on the inner edge left of the hole and leaves to the bottom frame, bent into the blue side, with
its first blue and red neighbours one equal step away. The hole sits 43 % from the left and 41 % from the bottom, so the
approaching side and the field under the hole are both on the page.

**Owner's note on this folder (feedback.md, written on the first draft): "is missing the bottom part and also the other".**
The first three drafts put the hole 31 % from the left and 28 to 36 % from the bottom at 4.4 mm per M. That crop showed only
11 to 15 M of field under the hole and 19 M of the approaching side. I read the note as: the bottom of the picture and the other
(blue) side are cut short. The final version zooms out to 84 M across and moves the hole toward the middle: 23 M of field below the
hole (was 11) and 36 M on the blue side (was 19). If the note meant the lower half of the dark centre instead: the ghost ring's lower
part is truly hidden by the near side of the disk (the declared occlusion), and nothing may be drawn inside r = 6, so that cannot be added.
This reading is my guess; the note is short.

**Cut policy.** A line ends in three places only: the page frame; the inner edge r = 6, touched; and, for the ghost of the
inner edge only, where the direct disk hides it. Checked on the world polylines: 33 lines, no loose ends (every end is outside
the window or within 0.15 mm of the inner edge); the two ends of the ghost arc lie 0.04 mm from the inner edge. No mask, no
smoothing, no `spacing` lifting, no level dropped (nothing fell under the brief's 20 mm). The r = 160 rim is asserted to be
outside the frame.

**Kept.**
- r04/fable: exact `iso_lines` contours, the ghost of the inner edge as one black arc, the high-tilt family of forms.
- r05/opus: the spherical-symmetry lens (`TiltLens`), here read from the 80-degree table instead of the 60-degree one; closed lobes of both pens inside the sheet.
- r05/fable: exact 15 mm margins and smooth feet on the inner edge.

**New idea.** The viewpoint: 75 degrees, which no candidate has drawn (80, 30, 60 and 47 were). It is a small step back from
Luminet's view that keeps the tilt readable (flat near side, arched far side) while giving the near side 50 % more room than at
80 degrees (cos 75 = 0.26 against 0.17). That room lets the full ladder start at a 1.1 % step at a scale 40 % smaller than r04's.
No new table: b depends only on r and on the angle gamma at the hole, so b_75(alpha, r) = b_80(alpha', r) with
gamma_80(alpha') = gamma_75(alpha). Checked at 45 points (9 angles, r = 6.1 to 140): every point agrees to 1.3e-4 M or better
with `calc_impact_parameter_exact` (37 points) or, where eq. 13 has no periastron root, with the brief's no-periastron quadrature.
Also new for this plate: the scale (3.18 mm per M, the smallest yet at a high tilt), which shows closed lobes of both pens at once.

**Level law.** ln(1+z) = +-0.011 sinh(0.27 k) / 0.27, k = 1, 2, ..., every rung drawn, the same for both pens.
Blue: 0.989, 0.977, 0.964, 0.948, 0.929, 0.906, 0.877, 0.840, 0.795, 0.740.
Red: 1.011, 1.023, 1.037, 1.055, 1.076, 1.104, 1.141, 1.190, 1.258, 1.352, 1.486, 1.681, 1.975.
Inner edge range at 75 degrees: 0.737 to 2.091.

**Critic's mandates (r05/fable).**
1. *Restore the ladder next to the black line.* Done. The dead band is gone: the steps through zero are 0.0110, 0.0114, 0.0120 in
   ln(1+z), growing outward, identical for both pens. The step is 0.011, not the suggested 0.02, because the owner asked for "lines between the lines".
2. *Make the tilt visible, 75 to 80 degrees.* Done: 75 degrees. The ghost arc ends on the inner edge.
3. *4.4 mm per M, hole near x 98 mm, loops close inside the sheet.* Draft v3 did exactly this (kept in drafts/v3.png). The final goes further
   the same way after the owner's note: 3.18 mm per M, hole at x = 130 mm. Five red and two blue lobes are whole on the sheet. The hole
   is no longer near x 98; the owner's note outranks that part.

**Earlier mandates still open.**
- r04/fable 1, a broad black nib: not done. The kit draws one 0.3 mm width, and a doubled black line would put roughly 14 % of the ink in
  crowded runs. The black layer is one pen and can be plotted with a broader nib; the PNG cannot show that.
- r04/fable 2, red slivers under the hole: improved by the tilt, not cured. The returning feet of the strongest red lobes still meet the
  bottom of the inner edge at a shallow angle. That is the true foreshortening; no line is trimmed.
- r04/fable 3, top right exit: the uppermost long red line leaves through the right frame about 10 mm below the top frame, at a clear slope.

**Owner's standing feedback.** No rim is drawn and none is on the page; every line runs to the frame or to the inner edge. "Lines between
the lines, but not saturation": 23 colour levels with every rung present; hotspot 33 mm of 45 allowed.

**Gate.** PASS. crowded_share 1.8 % (86 mm), hotspot 33 mm at (112.5, 127.5), 39 strokes, 3 pens, ink 4.8 m, page_used 0.50.

**Drafts.** v1: 4.4 mm per M, d = 0.02, hole 31 % / 36 %: sparse on the right (the owner's note is on this one). v2: d = 0.01, hole 28 % up:
two lines ended almost in the frame corners. v3: corners cleared; the best answer to the critic alone (gate PASS, 1.9 %, 48 strokes).
render.png: the owner's note applied (84 M across, hole 43 % / 41 %).

**Self-score.** Hierarchy 7, grid and alignment 8, tension 7, negative space 8, craft 8, concept legibility 8, depth 7, completeness 9:
average 7.75. Science: truth 9, encoding 9, insight 8.

**Weak points.** The art average is under the pass line by my own count. The black line is still a hairline among equals. With the hole near
the middle the sheet is closer to a field diagram than v3 was; I chose the owner's note over the critic's crop. The blue ends on the left form
a comb. Depth rests on the tilt, the density gradient and one occlusion. The ghost arc uses the kit's unrepaired n = 1 table.
