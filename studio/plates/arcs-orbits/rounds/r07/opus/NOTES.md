# ONE LAP (arcs-orbits, r07, opus)

Built on r06's piece.py, which is built on r04 (thumbs up). Same poster, layout, physics and three pens.
Physics: angle run T r^(-3/2), T = 2 pi 6^(3/2); own / far time sqrt(1 - 3/r). Positions below are sheet mm.

## Owner's notes
- **"needs review and a bit fewer parallel lines"** (r03). Teal cells between 9.5M and 24M have 5 or 6 strokes (were up to
  11). Cells between 6M and 9.5M have 4 to 6. The rust ribbon at (175,22) has 5 strands (was 9).
- **"The teal cells must not be nested offsets."** Still none: each teal line is the start line at one clock reading.
- **"Too trimmed".** The 15M and 9.5M orbits stop a clear gap before the rust sweep, as if passing behind it.
  The rust crescent closes to a point at the innermost body.
- **"Too tangent".** No rust strand lands on the 6M orbit any more. The last teal cell, near (90,137), has 4 strokes and
  stops a clear gap (1.1 mm) before it.
- **"Lone thin lines".** The spiral inside 6M is now one line. It is the sweep's own leading edge wound on to the light
  at 3M, so it has a job, but it is a single line; doubling it is what made the four-stroke merge.
- **"More more more".** Large dots add one more reading: each is an eighth of the innermost lap.
- **Boxes.** No round of this plate has a marks.json, so there are none to answer.

## Critic's technical fixes
1. Teal 5-6 strokes in the outer two rings: done, dense leading edge and wide trailing gaps kept.
2. Inner spiral: done. One line meets the ring once, near (109,129). The join is a slow merge because the true curve
   arrives at about 2 degrees. The 6M line pair moves in by 0.5 mm over its lap, so the spiral starts about 0.6 mm clear
   of it at the body and opens from there; a wider gap right at the body would mean moving the true curve.
3. Orbit ends at (127,32) and (69,87): done, same gap as round the bodies.
4. 6M orbit contacts: done at (97,141), (110-130,144) and (144,122). At (81,115) the strokes were thinned but still land on
   the orbit, at roughly 17 to 20 degrees.

## Critic's artistic fixes
1. Teal hierarchy: done. Fewer lines and a wider first gap with every eighth of age.
2. Rust sweep: done. 7 strands in the crescent, 9 at (75,65), 5 to the outer body.
3. Darker hole: **not reached.** The gate counts lines closer than 0.45 mm as stacked ink, and pitch 0.47 already failed the
   hotspot limit (58 against 55). It is 0.49 mm (was 0.50). The contrast comes from opening the bodies to 0.92 mm and
   lightening the teal and rust around it.
4. Lower half: done with 2.2 mm dots. "Eighth-lap" is read as eighths of the innermost lap, the same unit as the teal cells.

## Balance
The rust sweep and teal field upper right weigh against the two dotted orbits lower left. The hole sits at 0.382 of the width.
Lower right stays quiet, held by the title under the 24M orbit's foot.

## Drawing choices, not data
Strand counts and spacing; the alternate squares; gaps round bodies; the last teal column stopping at 0.95 of the lap. In
the crescent only the outer edge is the exact front. Its inner edge is the exact stopped-clock line eased onto a curve
just outside 6M, and the strands between are blended and leave one by one as the tip closes.

## Gate
PASS: 3 pens, 569 strokes, 9.3 m ink, 7.5 m travel, crowded_share 0.010, hotspot 54 mm. Exit code 0.

## Known weaknesses
- Small dots are drawn by the renderer as rough polygons; the large ones show as rings with a small centre when zoomed.
- The crescent's inner strands end in open paper between their neighbours, as an engraved taper does.
- No legend or scale labels, which the style canon asks for (one-title rule kept from r04).

## Drafts
v1 first pass: ragged crescent, strands loose at the 9.5M body, hotspot over. v2 crescent closed, stubs at the 15M body.
v3 stubs gone, a small notch at the 9.5M body. Final: notch opened to a clear gap.
