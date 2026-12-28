# r05 / opus: Isoredshift at 47 degrees, the tilt between the two topologies

**Concept.** Seen 47 degrees from the disk axis, both known pictures exist at once. Blue has reached the hole, as at 80
degrees: the no-shift line and seven blue levels end on the inner edge. And blue still has its island, as at 30 degrees:
two closed loops nest round a bluest region that floats clear of the hole. The black no-shift line falls from the top
frame to the rim and leaves again to the bottom frame, bent into the blue side, alone in a channel of bare paper. Red owns
the hole, the axis and 22 levels against blue's 9.

**New ideas**
1. *Viewpoint.* A tilt nobody has drawn, between the brief's A (80) and B (30). Blue first reaches the rim at about 37.8 degrees;
   47 is far enough past it for the black feet to land at a readable angle. No new table was needed: b depends only on r and on the
   angle gamma at the hole, so `TiltLens` reads the existing 60 degree lens at the alpha' with the same gamma. Checked at 40 degrees, 32 points
   (8 angles, r = 6.1 to 140): it agrees with `calc_impact_parameter_exact` to about 1e-5 M, and with the brief's exact
   no-periastron quadrature at the two points (r = 6.1, near side) where the package falls back on the Newtonian ellipse.
2. *Spacing law.* ln(1+z) = +-0.0077 sinh(0.11 (k + 2)) / 0.11, one ladder for both pens, with the two rungs either side of
   zero left empty. The black line gets its weight from white paper, not from more ink.

**Cut policy.** A line ends on the page frame, on the inner edge r = 6 (touching it), or, for the ghost line only, where the near side of the
disk hides it. Measured on render.svg: 3 closed strokes, all other ends within 0.3 mm of the frame or the rim, none elsewhere. No mask,
no smoothing, no lifting. The r = 160 rim is asserted to be off the page. Two red levels (1.725, 1.839) whose whole line is under 60 mm
are dropped whole: they hug the right flank of the rim. The brief's threshold is 20 mm; I raised it on purpose.

**Kept.** From r04/opus: whole contours cut exactly at the frame, hole low right, ghost of the inner edge. From r04/fable: horizontal
Doppler axis, lines that land on the rim, the ghost as one arc tucked behind it. From r03: lines run to the frame.

**Critic's mandates (r04/opus)**
1. *Unroll.* Done. Hole at 68 % / 37 %, island directly left of it, both black branches lean left. Asymmetry comes from the window only.
2. *Left flank and second circle.* The ghost is an open arc whose two ends land on the rim where the disk covers it. No red line passes between
   hole and black line any more: every red line lands on the rim. The outer blue loop clears the rim by about 1 mm.
3. *No-shift line, island, bottom right.* Red is down from 23 to 22 levels and the empty rungs clear both sides of the black line; two closed blue loops
   instead of one; the last closed red lobe clears the right frame by 9 mm, the lowest red line that stays inside clears the bottom by about 8 mm.

Fable's mandate for a 0.6 mm black nib: not done. The kit draws one 0.3 mm width, and doubling the black line would by my estimate
break the 3 % crowding limit. The channel is my answer.

**Owner.** "Cut / respect the boundaries of the disk": no outer rim, nothing stops inside the page except on the hole's edge.
r03 note, "lines between the lines, but not saturation": 31 colour levels here against 19 in r04/fable, 1.4 % crowded. The islands and the channel stay
open deliberately.

**Gate.** PASS: crowded 1.4 % (88 mm), hotspot 30 mm at (177.5, 102.5), 57 strokes, 3 pens, 6.5 m ink, page used 0.60.

**Drafts.** v1: narrower channel (offset 1.2), three closed loops, a blue level almost tangent to the rim. v2: wider channel, but one red line
skimmed the bottom frame at 3 mm. Final: hole raised 5 mm. Low resolution trials at 40, 42 and 45 degrees were not kept.

**Self-score.** Hierarchy 8, alignment 8, tension 8, negative space 9, craft 8, legibility 9, depth 7, completeness 9 (average 8.25).
Science: truth 9, encoding 9, insight 9.
**Weak points.** Depth still rests on one overlap and on density. The black line is isolated but still a hairline. Top and bottom are close to
mirror images, which is true at this tilt. The feet on the left flank of the rim are tight. The ghost uses the kit's bilinear n = 1 table.
