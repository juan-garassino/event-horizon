# r05 / fable: Isoredshift in two pens, the river of no shift (60 degrees)

## Concept
The disk seen 60 degrees from its axis (table `wide60`, disk 6 M to 160 M), one field (1+z, Luminet eq. 19), two
signs, at 5.34 mm per M with the hole 31 % from the left and 40 % from the bottom. Every blue and red line is an
exact level on the brief's sinh ladder in ln(1+z). Each starts ON the inner edge and returns to it or leaves through
the frame. The levels nearest zero are left out on both sides by one declared rule, so the black no-shift line runs
alone down a river of bare paper between a blue field and a red field. The river is visibly off the hole, on the
approaching side, and the red field is more than twice the blue one: 19 red lines against 11 blue.

## Cut policy applied
A line ends in three places only:
1. the page frame (15 mm margin; the piece asserts that all four window corners lie inside the r = 160 rim);
2. the inner edge r = 6, touching the black edge line;
3. one declared occlusion: the ghost of the inner edge ends where the direct disk covers it, both ends on the edge.

No mask, no smoothing, no `spacing` lifting (0 mm lifted), no dashes; every level is passed whole. The drop rule
(a level whose whole line is under 30 mm is dropped whole) is kept from r04 but removes nothing here.
The window was chosen by a search over position and scale with four tests on every line: no visible piece under
25 mm, no nick where a line leaves the frame for under 25 mm and comes back, no run longer than 22 mm within 5 mm
of a frame side, and no loop tip closer than 8 mm to the frame without crossing it. The chosen window has none.

## The new ideas (two, both untried before)
1. **The dead band (spacing law).** Ladder s_k = 0.008 sinh(0.14 k) / 0.14, the same for both pens, drawn from
   k = 4 up. Levels k = 1, 2, 3 are not drawn: nothing is plotted where the shift is under 3.4 % (|ln(1+z)| < 0.0337).
   The brief allows dropping "any shift below the first level of the law". The black line gets its rank from white
   paper on both sides, not from ink.
2. **The 60-degree view.** The brief's third view, never drawn before. It has the 80-degree topology (blue reaches
   the inner edge, 1+z on the edge runs 0.8167 to 2.0117) with cos i = 0.5 instead of 0.17, so the near side is not
   crushed and the feet of the lines meet the inner edge at open angles.

## Kept from earlier candidates
- r04 fable: exact contours (`ExactLens`, `shift_field`, `iso_lines`), the sinh ladder, the ghost arc of the inner
  edge as the one occlusion, the hole left of centre and below the middle, zero pen lifting.
- r04 opus (praised: decisive crops, a generous shaped quiet zone, a denser field): the red loops are cropped by the
  right, top and bottom frame with intent, and the line count is up from 19 to 30.
- r03 curator: disk to 160 M, lines to the frame. Owner's r03 note ("needs lines between the lines, but also not
  saturation") is the reason for 30 lines with crowding at 1.1 %.
- Not kept: opus's camera roll (its critic asked to unroll it; x stays the Doppler axis here).

## Answers to the r04 fable mandates
1. **Give black real weight (0.6-0.7 mm nib).** Not possible in the preview, and I argue the substitute. The kit's
   `finish` writes every stroke at 0.3 mm and draws the PNG at one width, and I may not edit the kit. Doubling the
   black line was rejected: two passes 0.35 mm apart would add about 900 mm of side-by-side ink and fail the gate, and
   a pair 0.75 mm apart reads as two lines running along each other, which the opus critic forbade. What I did
   instead: the dead band clears a white river round the no-shift line so it is the only line with empty paper on
   both sides, and the black layer is one layer of 4 strokes, single pass, labelled for the broad nib, so the owner
   can load a 0.7 mm pen for it at plot time without any change to the file. The ghost arc is in the same layer; if
   the broad nib is used it should be split out, which is a one-line change.
2. **Clear the grazing red slivers under the hole.** Answered by the viewpoint and the ladder, no line trimmed. At
   60 degrees the returning feet meet the edge at open angles. The step D was set so the strongest drawn red level is
   1.860 (edge maximum 2.012), which opens the innermost loop to about 4 mm from the edge at its widest (read off the render).
3. **Top right exit.** The uppermost long red line now leaves through the right frame about 13 mm below the top
   frame; the lines above it cross the top frame steeply. The window search above enforces it (no run over 22 mm within 5 mm of a frame side).

## Owner's feedback
"Cut / respect the boundaries too much": no line stops on the page except on the inner edge or (ghost) behind the
disk; the r = 160 rim is off the page on all sides. "Cut with intention": every frame crossing passed the window
tests; the one closed-looking blue lobe clears the left frame by about 10 mm. "Lines between the lines, not
saturation": 30 coloured lines (r04 fable had 19), crowded share 1.1 %.

## Gate (stats.json)
PASS. crowded_share 1.1 % (62 mm; limit 3 %), hotspot 24 mm at (67.5, 132.5) (limit 45), 52 strokes (limit 400),
3 pens, ink 5.9 m, page_used 0.57.

## Drafts
- drafts/v1.png: window (0.35, 0.37, 50), D = 0.0085. Faults: the large blue lobe was nicked by the left frame, and
  the top red line crept 4 mm under the top frame for about 80 mm.
- drafts/v2.png: window (0.30, 0.40, 46). Frame faults gone; the innermost red loop sat about 1.5 mm from the edge.
- drafts/v3.png = render.png: window (0.31, 0.40, 50), D = 0.008.

## Known weaknesses
- Black is still a 0.3 mm hairline in the PNG; a critic judging the PNG alone may repeat mandate 1.
- The 60-degree pattern is close to mirror-symmetric top to bottom (true physics); the asymmetry is left to right.
- The ghost arc uses the kit's unrepaired n = 1 table, and with the rim it can still read as a dome.
- Under the hole the red feet still converge toward the edge (true geometry), though no longer tangent to it.
- This is not Luminet's own 80-degree view; the plate says so only by its shape.

## Self-score
Art: hierarchy 8, grid/alignment 8, tension/asymmetry 8, negative space 9, craft for pen 8, concept legibility 8,
depth 7, completeness and cuts 9. Average 8.1.
Science: truth 9, encoding fidelity 8 (the dead band is declared but unlabelled), insight legibility 9.
