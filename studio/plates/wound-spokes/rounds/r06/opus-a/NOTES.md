# Wound Spokes, r06, opus-a: two fans, wound

**Concept.** Two broad fans of gas are painted on opposite sides of the hole, like two blades of a sunburst, with bare gas between them. Each fan is ruled with nested chevrons: straight lines parallel to the fan's two radial edges, meeting on its middle line. The gas orbits for T = 100 and the camera looks from 60 degrees, with bent light and light travel time. The hole winds the two blades into tapering arms.

**Pens.** Two.
- Blue = a chevron that has already lost its tip through the horizon, so it is now two lines running into the hole.
- Black = a chevron still whole, all its gas in orbit.
- The code picks the pen from that fact alone. A line never changes colour part way.

**New idea.** Fans instead of an even field. In r03 to r05 the lines covered the sheet or made nested ovals. A fan narrows toward the hole, so the paper between the fans is wound as well, and the sheet reads as a spiral with arms.

## Owner notes, one by one
- *"getting in a really nice direction but we need more"* (r03/fable): same 60 degree view, eye left of centre, straight painted lines, folded hairpins. More: 28.4 m of ink against 7.4 m, about twice the scale, heavy black wedges at the right edge and lower left.
- *"is missing something but going in a good direction"* (r03/opus): its large bare eye with flame-shaped hooks is kept. I took the missing thing to be a body, so the arms now have mass and shaped paper between them.
- *"okish. maybe blue?"* (r02/fable): blue edges every arm, dominates the coil and is the only colour that reaches the eye.
- *r04 thumbs down*: nothing is drawn in the eye, nothing crosses the body, no sheet sculpture.
- *"i think we are not breaking the wall of creativity"*: two wound masses and one big empty corner (lower right).
- *"full representations please and cut the lines with intention"*: all 218 stroke ends were checked: 194 on the frame, 24 on the horizon image, none loose (`drafts/check.py`).
- *Mass, depth, 3D, poster, almost no text*: tone runs from open blue to dense black; the coil is squeezed below the hole and open above it, which gives the tilt. No text.
- *"dont go far from the science neither"*: the brief's gas law and light delay (checks below).

## r05 critiques
- Blotted, frayed rim (A): ends moved from r = 2.025 to 2.07; on an enlarged crop every hook is separate to its tip.
- Target reading (A and B): the arms taper and the white channel can be followed from the page edge to the eye. The two innermost turns are still close to ovals.
- One real quiet zone (A): lower right, plus a smaller one at upper left.
- Remove the ruled disc in the eye (B): bare paper.
- Heavier blue ribbon (B): 24 blue strokes, 10.7 m. The black wedges are still darker than the blue.

## Cut policy
Frame or horizon (r = 2.07M, inside the brief's 2.02 to 2.1M), nothing else. No masks, no lifts (`lifted_mm` 0). The sharp points in the arms are folds of a continuous line, not ends. Draft v3 stopped the chevrons at a fixed distance and left a bite at the right edge; that cap is gone.

## Checks
- Gas carried forward by its equations of motion lands where the plate draws it: worst miss 0.0045 mm over 24 sampled points (6.2 to 38M). This uses the plate's own light-delay function, so it tests the gas motion, not the delay.
- The smooth join of the gas law at 6M is r03/opus's change to a modelling choice, not the brief's module.

## Gate
PASS. 2 pens, 109 strokes, 28.4 m ink, 5.8 m travel, crowded 2.7% (limit 3), hotspot 52 mm (limit 55) at (107.5, 157.5), page used 0.71. Both limits are close.

## Drafts
v1: fans aimed up and down, spacing by formula; gate fail (22.7% crowded). v2: fans turned so both arms are whole on the page, spacing measured on the page; 3.6% crowded. v3: larger scale, passes, but with the bite at the right edge. Final: bite filled. Small parameter scans were run between drafts (`drafts/scan.py`, `drafts/gate_scan.py`).

## Choices that are mine, not physics
- Number, width and direction of the fans, and T.
- Chevron spacing: a function of painted tip distance, the same for both fans, set so the tightest stretch stays plottable. Overall darkness is therefore partly a drawing choice; how a given pair of lines closes up is shear and lensing.
- The painted chevron tips are slightly rounded.

## Departures from the brief
Fans of chevrons, not 14 to 16 radial spokes. No red spoke. Page 40M wide (direction A says 44 to 60M).

## Honest self-score
Hierarchy 8.5, grid 8, tension 9, negative space 9, craft 8, legibility 8.5, depth 8, completeness 8.5, mass and surprise 8.5 (average 8.4). Science: truth 8.5, encoding 8, insight 8.

**Weak points**
- The rim has gaps at the lower left and right, where bare gas went in; the eye is implied there, not drawn.
- The innermost blue bands run near the minimum spacing under the hole and may plot as a solid band.
- Two small pieces (5 and 6 mm) sit at the frame where the innermost chevrons are clipped.
- Blue means "falling in" only after a close look; from afar it reads as an outline.
