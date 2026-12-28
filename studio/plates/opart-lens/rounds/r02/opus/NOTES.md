# opart-lens, round 2 (opus)

**Concept.** One endless square lattice of equal dots hangs on a flat screen 19.6 M behind the hole. Only light bending changes it.
Black = the direct image: dots stretch into arcs, and the dot straight behind the hole becomes a whole ring.
Red = every dot seen a second time, mirrored and squeezed, by light that crossed behind the hole. Solid disc = the shadow.

## Main change: checks became dots (differs from the critic)
The critic asked for 9-11 mm checks. At that size, separate fill lines need about 3,500 strokes (limit 1,500); the only way
to join them is the U-turn hatch the owner banned, and straight fills give the "blocks of parallel lines" he rejected.
The Op Art canon also allows dots. A dot needs only its edge and one winding line, so a 10 mm step fits (1,265 strokes).

## Owner's words
- "lets try with some": one strict pattern, one deformation, black plus one colour, no type, no furniture.
- "Balance": hole and rings on the right (centre x = 178, y = 114 mm) against the calm, nearly regular lattice on the left.
- "Proportions": centre near the golden section of the width; Einstein ring 52 mm = twice the shadow radius, 26 mm.
- "Meaningful details": the red mirrored lattice. Each red dot is the second image of a dot of the same lattice.
- "Not just lines": dots and disc are solids. Pitch 0.48 mm in the shadow, about 0.6 mm in the dots.
- "Native boundaries, not trims": every dot closes on its own lensed edge. Dots that leave the sheet close on the sheet edge.
- "No serpentine hatch", "45 degree zig zag": none.
- "No offset look": lines wind inside small dots only, evenly from the true edge to the dot's midline. This is the note to
  watch: close up, the long arcs do show nested turns.
- "Too tangent": black dots stay clear of each other. The smallest red ones nearly meet, because the image is squeezed there.
- "Lone thin lines": none. Slivers under 1 mm at the sheet edge are left out.
- "Every body explained": no extra bodies.
- Marked boxes: there is no marks.json for round 1.

## Critic's technical fixes
- "Red inner edge ... straight facets, kinks, loose spikes": gone; each red dot is computed from its own full edge.
- "Red cells left as empty outlines": images too thin for two lines are one solid stroke; larger ones carry inner lines where
  the pen has room. Middle-sized red dots (about 1 mm thick) are still an edge with a narrow gap inside.
- "The hole ... same line pitch": now 0.48 mm against about 0.6 mm in the dots, with white between dots. The hotspot reads
  55 mm, exactly at the limit, so it cannot go darker.
- "Fill lines stop short and stagger", "turn the fill direction gradually": no hatch lines are left; the fill turns with each dot.

## Critic's artistic fixes
- "Extend the board past all four page edges": done, up to the 15 mm margin the gate requires.
- "Fill the blank moat": red dots shrink inward to single strokes and stop at about 36 mm, where rows come closer than
  0.62 mm. The rest of the image (down to 30.9 mm) is finer than the pen. From there to the shadow no screen light arrives.
- "Smaller checks": 10 mm step, as dots (see above).
- "Make the Einstein ring the climax": one dot sits almost behind the hole, so black meets the ring from outside, red from inside.

## Physics
Every ray solves u'' = -u + 3u^2 from infinity to the plane r cos(phi) = -19.6 M; no thin-lens formula. Left out: the unplottable
red rows above, and images from light that winds further round the hole.

Gate: PASS. Strokes 1,265, crowded share 1.8 %, hotspot 55 mm. Earlier states: drafts/d1 to d3; last crops: drafts/zoom.png.
