# HORIZON, r09 / opus

Base: the r07 poster (thumbs up): big orange light, orbit ring, dark hole, one word. New: the light now pours into the hole, and the hole is made of it.

**Idea.** Every coloured line is one flash of light from the orbiting body. The 18 oldest flashes reach into the hole. Inside the rim they turn black and become its outer rings.
Orange, crimson and black are one set of level lines of one function. Only the pen changes, never the curve.

## The owner's notes
- **r06, thumbs up, box x 55-114, y 42-117 mm: "the falling needs to be better shaped".** This is the part that was rebuilt.
  - The crimson is one mass again, narrow at the body and wide round the hole, as in r07. It is now made of the same lines as the orange.
  - The lines sweep in over the top, under the bottom and past the right side. They meet the rim at 0 to 13 degrees and run on inside as rings.
  - The two cut tips on the left are gone. The lines there turn in smooth loops, and the six oldest close behind the hole.
- **r07, thumbs up, no note, no box.** Composition kept: hole 40 mm across, orbit three times as wide, body upper right, word bottom right.
- **"it is too crashing", "the cut! instead of tangency merges", "one line style":** crash_ends 0 (r07: 532, r08: 0). No line merges or is clipped either.
- **"it is not deforming the space":** the fronts are calm at the outer right and bend round the hole on all sides.
- **"scaling but stable":** beside the hole the gap opens steadily, from about 0.5 mm at the rim to about 1 mm at the body.
- **"I don't like the one-line things":** the orbit is a band of five lines. No single circles.

## The critic's fixes (r08)
| Asked | Done |
|---|---|
| Merge combs | No merges left. Lines that had to merge beside the hole now pass through its right side as rings. |
| Frayed red-to-orange joins | The pen changes along one smooth curve, the critical ray. For the 20 oldest flashes the ray would run along the lines, so the curve goes on square to them. |
| Orbit band by the star | Five lines all the way. They part at the body, three outside and two inside, and form its outer rings. |
| Clearance at the rim | No gap any more: rings and red lines are the same curves. |
| Make it fall | Done, with 18 flashes instead of 8-12 lines. |
| Star's stretch turned by 90 degrees | Done: 15.6 mm towards the hole, 12.8 mm along the orbit. |
| Light closes behind the hole | Done with 6 flashes, at x 38-47 mm. **Earlier than true**, see below. |
| Hole's weight | Radius 20, orbit 60. Rings 0.48 mm apart over the outer 60 %, opening to 0.72 at the centre. |

## What is exact and what is drawn
- **Exact outside the orbit** (more than 62 mm from the hole's centre), except within about 20 mm of the body.
- **Leaned inside the orbit.** There the lines are pulled further round the hole than real light of that age. Typical shift: 5 mm next to the rim, 7 mm at 30-40 mm from the centre,
  4 mm at 40-50 mm, under 1 mm at the orbit. Largest: 16 mm, behind the hole.
- **Closed too early.** The oldest flash shown is 14.7 M old. Real light would meet behind the hole at 20.1 M, and by then its outer edge would be far off the sheet.
- **Drawn, not computed:** the hole's rings (not a map of the inside), the body's size and oval, the band's width, the lettering.
- **Clock.** Time is Schwarzschild time plus a function of r, chosen so that falling light covers one line gap per tick and really crosses the rim. So the spacing depends on this
  clock and is not a measure of brightness.
- **The body** is drawn where it was when the youngest flash shown left it, 3.9 mm back along the orbit. The first fronts take its oval shape.

## Where things are (mm from the sheet's top-left; 1 M = 10 mm)
| Element | Where |
|---|---|
| Hole, r = 2M | centre (76.6, 96.4), radius 20; its rings are centred 4.3 mm to the left |
| Orbit band, r = 6M, last stable orbit | same centre, radius 60, flush with the left margin |
| Body | (123.9, 59.5), on the band |
| Light | x 33-199, y 16-195, bottom level with the word |

**Balance.** The dark hole and the band on the left hold the large, lighter disc. The white right third and the word answer them. The densest orange is at the upper right, across from the hole.

## Checks
- Exact part against a separate integration (scipy, rays at 70 to 180 degrees, three ages, both sides): worst difference 0.001 mm.
- Gate **PASS**, exit 0: crash_ends 0, crowded_share 0.019 (limit 0.03), hotspot 55 mm (limit 55), 219 strokes, 3 pens, 25.0 m ink (r07: 24.2, r08: 22.6).
- Crops checked: body and band, hole rim all round, both colour boundaries, the loops behind the hole, band crossings, title.

## Drafts
v1: first full sheet, one line clipped at the bottom, hotspot 64, pinched body. v2: body and band fixed, one line clipped at the top. v3: waves in the lower lines smoothed.
v4: disc fitted to the margins, rounder joins at the body. render.png: rings carried closer to the hole's centre. That is one pass more than the three asked for.
compare_r07_r08_r09.png shows the three rounds side by side, sharp and blurred.

## Known weak points
- 62 fronts instead of 76 in r07: fewer, but the ink is about the same because they are longer and the hole is denser.
- The hotspot is exactly at the limit, at (87, 97) and (102, 42).
- The brief's disk, singularity and photon sphere are not drawn as separate parts.
