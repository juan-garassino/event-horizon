# PORTRAIT OF A HOLE, r04 / opus

Kept from round 3: the ray-tracing code, the 16 degree roll, the disk from 6M to 15M, the ruled blue sky. The shadow, the ghost, the gap round the shadow, the joins and the sky's bending are redrawn.
Two changes are visible at once: we look from 69 degrees instead of 76, and the gas has its own pen (sienna), so black is kept for the hole alone.

## Owner's notes
There are no marked boxes on this poster (no `marks.json` in r01 to r03).

| Quote | What I did |
|---|---|
| r01, thumbs down: "lines make no sense" | Each line can be named: a ruling of the sky, an orbit of the gas, an orbit in its ghost image, or a ring of the hole. One colour per thing |
| r02, no vote: "some things are weird" | No cross ticks, no passes that start and stop inside a line, no blue blades. Round 3's own oddities are gone too: the fold in the shadow, the small boat below the band, the banana-shaped ghost |
| "the cut! instead of tangency merges", "more tangent!" | What passes behind the disk bends and lies down along its edge: the ghost, its upper arc, and the sky seen inside the disk. `crash_ends` 0 |
| "it is not a black hole because it is not deforming the space" | The sky arches over the figure and sags under it, and now also shows in the gap between hole and disk |
| "it's not a sticker, it's the piece all together" | No frame round the figure. The first sky line runs 0.8 to 1.1 mm from the disk (round 3: 1.9 to 2.3) and swings away at the tips |
| "too offset, parallel, and not with some kind of scaling but stable" | From the edge of the hole to its heart the lines open from 0.47 to 0.55 mm at the top and from 0.52 to 0.64 mm at the front; at the sides they are widest, 0.83 mm at the edge and 0.65 mm at the heart. Gas lines go from about 0.6 to 3 mm |

## Critic's technical fixes
1. **"Redraw the shadow as one disc"**: done another way. From 69 degrees the near side of the disk covers the whole bottom of the shadow (5.39M against 5.20M), so only one part is visible and it reads as a round disc behind the band.
   Its 41 lines are closed and have no fold. The heart is visible, not hidden behind the band: lines round a hidden centre would have to end against the disk.
2. **"Make the disk's right rim tangent"**: worst join on the right rim 6.6 degrees (the critic measured 23 on round 3). Over all 106 inner ends: median 4.6, worst 7.7. **The target of under 5 is met by 64 of 106**; softer joins fail the crowding limit.
3. **"Let the ghost image go behind the disk"**: done. Nine orbits leave the band's lower edge, hang below it and return.
4. **"Break the even white halo and fill the white wedges"**: the halo is half as wide, about 1 mm, but still fairly even along the flanks. The wedges at the tips are smaller but still there: the largest empty circle is about 6.5 mm at the left tip and 6.8 mm at the right, where the sky parts.

## Critic's artistic fixes
1. **"Fill the white moat"**: done. The two edges of the ghost's upper arc, then six arcs of sky.
2. **"Bring the engraving back"**: half done, on purpose. The critic asked for second passes that leave a line and rejoin it; the brief for this round says to remove passes that start and stop inside a line. Instead whole lines close up two by two on the dark side and open again on the bright side.
   The dark limb's ink cover is 0.30 at mid-limb, 0.41 on the shoulder and 0.44 on the underside (**asked: about 0.5**). Bright limb 0.12. Hole 0.60 at the top, 0.47 in the middle, 0.54 at the front (**asked: above 0.6**; the paper limit stops it).
3. **"Centre the bending on the hole"**: mostly done. The bending is the exact lens of the hole, plus a stretch that fades over about 8M. The sky still parts at the tips, because no line may run into the disk.
4. **"Give the sky room to calm down"**: figure at 92 percent (6.15 mm per M), moved a little left.

## True, and drawn by hand
- **True:** the outlines of disk, ghost and shadow. Checked at 12 points against a separate integration of the light orbit (`drafts/check_lens.py`): agreement to 0.0003M. The sky's bending is exact before the stretch.
- **The hole's lines, inspired by a true thing:** the horizon's circles of latitude about the disk's axis, seen through the lens, are closed ovals round a pole 2.27M above the centre. Mine have that character, so the ball is tilted like the disk,
  but the spacing is chosen for tone and the pole sits at 1.85M. They are not a computed plot.
- **By hand:** the number of gas lines at each bearing (a table that follows the order of the Doppler light), the pairing, the easing where lines go behind the disk (at the edge itself it moves them by up to about 2 mm), the spacing of the six inner sky arcs, and the sky's stretch round the figure.
- **Left out:** the ghost's inner orbits over the top, where the whole ghost is 0.5 mm wide.

## Balance
Black hole near the centre; dense shoulder high right against the open, bright limb low left; ghost low, dark blue sky at the crown. Left tip 49 mm from the field's edge, right tip 27 mm.

## Gate
PASS, exit 0: 3 pens, 234 strokes, 39.0 m of ink (round 3: 38.4), travel 1.7 m, crowded_share 0.028 (limit 0.03, **little margin**), hotspot 53 mm at (162, 82) (limit 55), `crash_ends` 0.

## Drafts
v1 to v6 with code, v7_final = the delivered render: more than the three revisions asked for. v1 to v3 are black and blue, before the sienna pen. v2 and v3 show a white slit in the hole that looked like a cat's eye.

## Doubts
- Seen quickly the figure can still look like an eye. The black ball, the crossing band and the ghost work against it.
- Sienna is my choice, not the owner's. With both `GAS` and black set to one pen the drawing still works, but the hole stands out less.
- The shared table `studio/tables/wide60_n0.npz` is off by about 1 percent for near-side gas close to the hole (3.000 instead of 3.036 at 6M). This piece does not use it; other plates may.
