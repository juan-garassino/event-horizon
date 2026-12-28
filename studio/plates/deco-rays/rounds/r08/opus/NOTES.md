# DECO RAYS, r08 / opus: THE FAN THAT CLOSES OVER THE HOLE

**One line:** a lamp opens a perfectly regular fan of light in every direction, and the black hole alone bends it: the nearest beams sweep round and close above it, the middle ones fall in.
**Canon:** Art Deco. Symmetry, an even beat of dense and open bundles, three pens given to whole lines.

Generated from scratch; nothing of r07's construction is left. Every line is a closed loop: 0 crash ends, 0 open ends. The outermost gold line is one pen trace 3.3 m long that runs in and out of every beam.
M = 1, 8 mm per M, lamp 7.27 M below the hole. Positions are mm from the sheet's top-left corner.

## Owner's notes and boxes
| Note | What was done |
|---|---|
| r06, boxes x4-47 y13-62 and x238-285 y31-91: "too edgy, it is not a sticker, it is the piece all together" | The black border and its mitred corners are gone. There is no outline at all: the silhouette is where the gold lines turn round and go back. Every turn is round. The left box now holds mostly white paper and the ends of two round beam tips; the right box holds two beam tips. |
| r07: "and is also not super continuous, like one line style, not crashing and trimming" | The cross arcs, the orbit, its body and all butted rays are gone. One function makes all the gold and black, and the same recipe makes the crimson. Where two forms meet, a smooth minimum makes the lines bend from one to the other, so none can stop against another. `piece.py` refuses to draw any line that is not closed. |
| r07, box x16-283 y115-193: "too empty" | The lamp now shines downwards too. Thirteen whole beams, and the feet of the others, fill the box from edge to edge. |

Kept from r06 and r07: lamp below, hole above, the crimson drop between them, gold wings, black hole as a solid disc.

## What the lines are
Two exact numbers belong to each point of the sheet: **psi**, the angle at which the first light to arrive there left the lamp, and **t**, how long it took (Schwarzschild null geodesics, traced and inverted).
- **Gold and black** are level lines of `F = n(t) * C(psi)`, with C a wave of 23 equal beams, minus a term that turns each beam at one light front t = const. Without the hole this is a plain regular fan.
- **Crimson** is the same with C a wave in the angle at which a captured ray **lands on the horizon**: one beam under the hole, one on each side; the side ones run on over the top and join.
- **The white channel** round the crimson is the critical ray (launch angle 37.5 degrees): inside it light falls in, outside it gets away. It is the only break in the field, and it is a real one.
- Black = the heart of each beam, and the hole (radius 2M). Gold = the rest of the light that gets away. Crimson = light that falls in.

Checked against an independent integrator on 14 rays: psi agrees to 0.013 degrees, t to 0.001 M except beside the horizon, where t diverges (0.11 M).

## Drawn by hand, stated
- The lines are not single light rays. They run along the rays and then turn. Median angle to the true ray: 2 degrees for black, 7 for gold and crimson; the rest is the turning.
- The number of beams, the line counts, the softness of the turns, the pens.
- How long each beam is: its middle ray reaches a rounded frame. The arch over the hole turns at that frame itself, not at a light front.
- The first beam leans slightly towards the hole. Behind the hole the light from the left and from the right really crosses at an angle; here the crossing is rounded into an arch.
- Within about 30 mm of the lamp the field is smoothed. The rings in the lamp and in the hole are tone, not physics.

## Balance and proportion
Black hole (32 mm) above, small gold lamp below, on one axis. The black arch answers the short black beams at the bottom; the long side beams hold the width. Hole : critical ray over the top is about 2 : 3, as in the physics.
Quiet zones: the four corners, the white channel, the two pockets under the hole. The axis is dead centre on purpose (Deco symmetry), which the rubric marks down.

## Gate
PASS: 3 pens, 189 strokes, 44.4 m ink (r07: 23.3), crowded 0.3 % (limit 3), hotspot 47 mm (limit 55), crash_ends 0.

## Where to look twice
- It reads as a peacock or a flower as much as a sunburst.
- Beside the hole (x 130 and 167, y 76) the crimson lines are the closest on the sheet.
- The tips of the lower corner beams lean a little, because neighbouring beams have different lengths.

## Drafts
v1 first full version: kinks near the lamp, chamfered tips. v2 beams end at true light fronts, tips drawn round. The final adds the calm lamp, the larger black arch and the smoother crimson.
explore_1 to explore_3 are prototype renders from before `piece.py` (no code kept): black outside and gold inside; gold with alternate black hearts; every heart black with the first crimson ring.
