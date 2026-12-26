# Fountain, round 6, opus-a: "The fruit"

Positions are mm on the A4 sheet from the top left.

**Concept.** r04/opus-b, the best so far by the owner's vote, with the same eye, roll and folds, seen from further back. Every earlier plate cropped the hole at the
bottom frame. Here the whole body of light that falls in is on the sheet: a closed black form with two lobes and a dimple, cut open so that we look in. The red light
that leaves opens as a fan above it and wraps round it from behind.

## Kept from r04/opus-b
Eye 26 degrees in front of the lamp, roll -28, sheets of light every 5.45 degrees of launch angle, two pens, no text, rays carried through r = 2 (`through.py`, unchanged).

## New
- Scale 75 mm per unit (was 117). Lamp at (137, 77), r = 0 at (112, 124).
- The black form closes: its silhouette, and the dimple (80-112, 136-160) where the sheets pinch together on the axis behind the hole.
- r = 0 is a solid black spot, not a white one.
- Red fan redrawn: one plane, 128 equal steps of launch angle, each ray joins once and then runs to the frame.

## Owner notes
- "the previous was really good, this one a bit less": built from r04's own code and view, not from r05.
- "lines are dense but its pretty ok. maybe just a bit less dense": 30.1 m of ink, against 46.8 (r04/b), 46.7 (r05/b) and 53.1 (r05/a). Black rays outside r = 2 keep
  0.90 mm on average (was 0.70). The red behind the form is wide, 2.2 mm or more, so the black stands out.
- "whats inside the white?": there is no white left in the hole. The rays go on through r = 2 to r = 0, and r = 0 is inked solid at (112, 124), at its true size in this chart
  (3.2 mm wide): it is where every black line is heading.
- "horizon is too sharp of a cut": no outline and no change of pen at r = 2, about 37 mm from the spot. The rays only swing and stand closer (0.45 mm allowed).
- "seem to be repeated": the outline of the form, the red behind it, the dimple and the black spot are in no earlier plate.
- "full representations please and cut the lines with intention": the form is complete, nothing of it is cropped. See the cut policy for the line ends.
- "not breaking the wall of creativity", mass, depth, 3D: one big solid body in front of a ground, instead of an all-over field.
- "dont go far from the science": only light rays, outlines where a sheet turns edge-on, and the spot r = 0.

## Why it is true
Outside, r = 1 + cosh x; inside, r = 1 + cos x; page radius ~ e^x. Angles are true on both sides (inside, 45 degrees is the light cone). Checks run again: r(phi) against an
independent integration through r = 2, relative error 2e-5; angle swept inside, 2e-7; no corner at r = 2; no crossings before the axis.
The hatch behind the form is real light: rays launched at 29.96 degrees, inside the escape cone (32.68), on the far side of their sheet.

## Critic mandates (r04/opus-b)
1. Lower left hatch: gone, that area now shows the outside of the form and the red sheet behind it.
2. V corners under the hole: still there, (109-111, 126-129). They are the closed lips of the sheets, where light from both sides meets on the axis.
3. Red hatches: kept as the ground behind the form, on purpose. The critic read them as rays in the plane of the cut; they lie on a sheet behind it.

## Cut policy
A line ends at the frame, at r = 0, or behind a nearer sheet. Declared exceptions:
- **Pen limit.** A ray starts or stops where it is too close to its neighbour to be told apart. Most captured rays fade out this way before r = 0; 13 line ends are at the spot.
- **First light.** Rays are followed to the axis behind the hole, where light from the other side meets them. In truth they go on.
Counted on the SVG (`drafts/ends.py`), 1276 line ends: 181 on the frame, 13 at r = 0, 1010 within 0.8 mm of another line, 72 between 0.8 and 1.2 mm, none farther.

## Gate
PASS: 30.1 m of ink (about 18 black, 12 red), 638 strokes, 2 pens, crowded_share 0.002, hotspot 53 mm (limit 55) at the spot r = 0, travel 3.0 m.
The spot is a spiral at 0.27 mm pitch, about 3 cm of deliberately stacked ink.

## Weak points
- Loose tips remain inside the hole, (110-128, 95-120), with one darker streak there: the lips of the narrow sheets aimed almost straight in.
- Short black combs right of the lamp, (160-200, 90-115), are the inner faces of the sheets; they read as hatching.
- The horizon is a change of spacing only; without being told, a viewer may not place it.
- The red starts step outward in soft arcs up to about 65 mm from the lamp (doubling of the rays).
- Lines are thinner in tone than r04: if the owner misses the weight, lower `G_OUT` in `piece.py`.

## Drafts
v1: red fan with scattered starts (preview resolution). v2: even fan; white gap under the form. v3: gap filled; spot too inky (gate FAIL, hotspot 59). render.png: spot eased.
Five small framing previews came before v1 (three scales and rolls, 4 to 6 sheets in the fan); not kept.

## Self-score
Hierarchy 9, grid 8, tension 8, negative space 8, pen craft 8, concept 8.5, depth 9, completeness 7.5, mass and surprise 8.5 (average 8.3).
Science: truth 9, encoding 8, insight 8.
