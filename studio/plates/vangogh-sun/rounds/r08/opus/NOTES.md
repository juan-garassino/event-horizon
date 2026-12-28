# THE BLACK SUN, round 8 (opus)

Kept: composition, flow, spacing, six pens, single traces. New: soft colour borders, a loosened red arm, a calm hole, a clear fork at the top
right. Strokes are laid again, so single strokes fall in new places. Positions are mm from the top left of the 297 x 210 sheet.

## Owner's words
There is no `marks.json` (no boxes) and no `feedback.md` for this poster.
- **"I think the Van Gogh is going in the right direction but needs to be a bit more mixed, the colours".** The colour borders now melt: the
  sun sheds ochre and orange into the night, the night sends blue strokes into the sun, and the red arm scatters into the blue on both sides.
  Same-pen share among a stroke's six nearest neighbours: 59% in round 6, 40% in round 7 (both from the critic), 34% now.
- **"A bit more variety of colours and maybe more spacing".** Six pens. Median gap outside the hole 1.35 mm (round 7: 1.37).
- **Every mark one single pen trace.** 3230 open lines, each drawn once; half are under 6 mm, the longest is about 14 mm.

## The critic's list
Technical
1. Hole focus: the arms no longer converge. They run round a small open eye. Crash ends 15 -> 0 on the whole sheet.
2. White holes between arm and sun, (100,112) and (88,97): spacing there closes to about 1.05 mm and a last pass fills what is left. Neither is
   among the 14 largest pockets any more.
3. Hole rim: gap 0.51 mm at the outline, opening to 0.72 mm further in; the outer 2.5 mm is all near-black.
4. Fan at the top right: a hollow in the stream function makes the strokes turn round the small curl, so the currents part in a fork. The curl's
   own flow is a little stronger too.

Artistic
1. Sun's edge: see the table. It is about 18 mm wide, a little short of the 20 to 25 asked. In wider trials the sun lost its shape.
2. Hole: gentle strokes with at most 15 degrees of inward lean, eye off-centre near (172,107). 17 of 222 strokes are deep blue, all single picks.
3. Red arm: red and orange now stray 5 to 8 mm out, and the arm fades in from its tip. It still reads as an arm.
4. Right night (262,115): 16% warm (round 7: 4%).
The upper right was to stay as it was in colour; its recipe rose only by about 2 points of warm, but fix 4 above changed its strokes.

## Colour shares
Warm ink by distance from the sun's edge, all round except where the arm joins (`drafts/fade.py`):

| mm from edge | -21 | -15 | -9 | -6 | -3 | 0 | 3 | 6 | 9 | 15 |
|---|---|---|---|---|---|---|---|---|---|---|
| round 6 | 5% | 0 | 2 | 2 | 4 | 98 | 100 | 97 | 88 | 98 |
| round 7 | 9% | 5 | 11 | 6 | 22 | 66 | 83 | 95 | 86 | 89 |
| round 8 | 11% | 20 | 17 | 44 | 33 | 38 | 65 | 75 | 91 | 91 |

(3 mm bins, minus is outside.) Per 20 mm patch, hole left out (`drafts/shares.py render.svg -v` lists all 85):

| | round 6 | round 7 | round 8 |
|---|---|---|---|
| leading pen, median (10th to 90th percentile) | 57% (41 to 80) | 50% (34 to 64) | 47% (32 to 60) |
| related pens, median | 30% | 34% | 33% |
| contrast pens, median | 2% | 12% | 17% |
| patches with one pen over 70% | 19 | 1 | 1 |

- The leading share is below the canon's 55 to 65% over the sheet, because the wide fades put many patches in two zones. Inside the ochre
  (110-150, 70-110) it is 53 to 66% with contrast at 9 to 22%, except the patch where the arm joins, (110,110), at 40%.
- The one patch over 70% is deep blue at (210,30), 75%.
- Physics as average hue: approaching side ochre 51, orange 21, red 6; receding side ochre 14, orange 50, red 19.

## What the lines are
- **Gas and night:** level lines of PSI. Near the hole PSI is r, the radius of the gas seen there through the bent light. Further out it is stretched
  into the arm, and the eddies and the hollow are added. Each stroke leans at most 5 degrees from it.
- **Hole:** strokes near the level lines of a smooth function U that is zero on the outline, turned slightly inward. This is darkness as tone with a
  stated spacing; it does not claim anything about the interior.
- True: r at each point, the hole's size, the inner rim, the arcs above the hole. By hand: recipes, arm path, eddies, hollow, outer edge, spacing.
- The inner rim and the thin arcs above the hole are now warm only, because they are gas light.

## Balance
The dense ochre left of the hole is held by the dark current at upper right; the large lower-left eddy by the small upper-right one. The white
crescent over the hole is the quiet place.

## Gate
Exit 0, PASS: 6 pens, 3230 strokes, 21.4 m of ink, crowded_share 0.0, hotspot 40 mm, crash ends 0 of 6460. No stroke is left out to get there: one
that would point into a neighbour is tried shorter first. Stroke count and ink are as in round 7 (3221, 21.6 m).

## Drafts
v1: borders still hard. v2: borders melted, arm too weak, fan still there. v3: fork, stronger arm, 2 crash ends. v4: final (three revisions).

## Weak points
- Small uneven gaps remain in the hole just right of the eye, and in the night (largest inside the field about 2.4 mm to the nearest ink).
- The arm is quieter than in round 6.
- The outermost strokes end as free tips. Pen travel is 92 m. Not plotted.
