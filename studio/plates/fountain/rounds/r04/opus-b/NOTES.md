# Fountain, round 4, opus-b: "Down the throat" (finishes r03/fable, line B)

**Kept from the anchor.** The object: 33 cones of light (6 red, 27 black, equal steps of 5.45 deg), each swept round the lamp-hole axis, the front
half cut away. Same scale (117 mm per unit), roll (-28 deg), hole centre (118, 176) mm; the lamp is at (156, 104) mm, was (155, 105). Same pens,
same mane to the left frame and down the right, same red fan.

**Changed.** The eye moved from 28 deg behind the lamp to 26 deg in front of it, so we look over the lamp and down into the hole. The light
goes on inside. The line work is new.

## What is inside the hole, and why it is true
The same rays. The anchor's radius rho is x = ln(2 rho), r = 1 + cosh x, and stops at r = 2 (x = 0). Put ix for x: r = 1 + cos x carries the map from
r = 2 to r = 0 (x = -pi). Outside the slice is r^2(dx^2 + dphi^2), inside r^2(-dx^2 + dphi^2), so angles are true on both sides. Rays follow
u'' + u = 3u^2 throughout; they meet r = 2 square-on from both sides, so there is no corner. Inside, r is a time and no ray can lean more
than 45 deg from straight in. r = 0 is the small bare circle, 5 mm wide (exp(-pi) of the horizon): blank because nothing goes on from there.

Checked in `through.py` (run it): r(phi) against an independent integration straight through r = 2, relative error 2e-5 down to r = 0.02; angle swept
inside against a quadrature, 2e-7; no corner at the horizon; no crossings; launch angle read back from the drawing table, 6e-6.

**The horizon** is not outlined. At r = 2 the drawing rule changes: outside, a ray must keep on average 0.70 mm from its neighbours, inside only
0.45 mm. So new rays appear between the old ones exactly at r = 2, and the dark begins there while every line runs on.

## Owner notes
- "horizon is too sharp of a cut": no line stops at r = 2 and no circle is drawn. See the dark comb from (65, 140) over (110, 122) to (176, 172) mm.
- "whats inside?": the mane, carried on to r = 0 at (118, 176).
- "full representations ... cut the lines with intention": see cut policy. "MORE", mass: 46.8 m against 45.1; the whole frame is filled.
- "dont go far from the science": only light rays, plus the outline where a sheet of rays turns edge-on.

## Critic mandates (r03/fable)
1. "Clear the two ladders": gone. From this side the fan has no gaps, so nothing shows through as rungs.
2. "Resolve the torn red wedge": gone. Red rays end at the frame or behind a nearer sheet, never in open paper.
3. "Make the horizon a perfect edge": overruled by the owner. The stubs that pierced the oval are gone with the oval.

## Pens
Black: light that falls in. Red: light that escapes. Nothing else.

## Cut policy
A line ends at the frame (to 0.01 mm), at r = 0, or behind a nearer sheet. Two declared exceptions:
- **Pen limit.** At the lamp, at r = 0 and where a sheet turns edge-on, a ray starts or stops where it is 0.46 mm (inside 0.43, red 0.72) from its
  neighbours. So most black rays fade out before r = 0; 17 strokes touch it.
- **First light.** As in the anchor, a ray is followed until it reaches the axis behind the hole, where light from the other side meets it. Rays launched
  under about 107 deg get there just before r = 0. These are the small V corners under the eye; the last turn into r = 0 is not drawn.

The anchor's greedy filling is replaced by the exact page distance between neighbouring rays, so starts lie on smooth curves.

## Gate
PASS. ink 46.8 m (34.7 black, 11.6 red), 1098 strokes, 2 pens, crowded_share 0.004, hotspot 53 mm (limit 55, at (82, 162)), travel 4.2 m (was 100).
Ink is over the 15 to 40 m aim, on purpose: the owner asked not to lose mass.

## Weak points
- Two small red patches change spacing abruptly: right edge (260-266, 120-138) and under the top left red edge (68-86, 25-33). v3 has the right one even.
- Tone steps by factors of two inside some sheets. That is the pen's rule, not light.
- A bare chevron about 3 mm wide under the eye; only stubs would fit there.
- The dark comb follows r = 2 on each sheet, so it is stepped, not one clean oval.

## Drafts
v1: first full version; the middle ray of every sheet was missing (a table error on the axis, fixed). v2: that fixed, denser red, stubs removed. v3: exact frame
ends; paler mane, fuller red. render.png is the fourth version: heavier mane, darker inside, lighter red. `explore.py` holds the viewpoint previews,
including the hole as a pit on Flamm's surface (rejected: it loses the folds). Settings were also tried as scratch renders outside this folder.

## Self-score
Hierarchy 8.5, grid 8.5, tension 8.5, negative space 7, pen craft 8.5, concept 8.5, depth 9, completeness 8, mass and surprise 9 (average 8.4).
Science: truth 9, encoding 8, insight 8.
