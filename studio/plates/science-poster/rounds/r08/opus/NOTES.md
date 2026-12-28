# HORIZON, r08 / opus

Base: r07 (thumbs up). Kept: big orange light, orbit ring, dark hole, small body, one word, same layout. The way the lines are made is new.

**Idea: the light drapes over the hole.** r07 drew two families that met at an angle (orange fronts, crimson streams). r08 has one family.
Every coloured line is one flash of light, whole. It leaves the open field, turns, and lies down along the rim of the hole.

## The one field
- **Function:** the emission time t_e(x). For each point x of the sheet: when did the light that is there now leave the body? The coloured lines are its level lines, 66 equal ticks.
- **Clock:** the far observer's (Schwarzschild t). In it light slows at the hole, dr/dt = -(1 - 2M/r), and never crosses r = 2M. So a front cannot cut the rim; it can only settle onto it.
  r06 and r07 used a clock in which light crosses the rim, which is why their lines butted into the hole.
- **How it is drawn:** exact light paths from the body in every direction, joined at equal age. No grid, no mask, nothing clipped.

## The owner's notes
- **r06, box x 55-114, y 42-117 mm: "the falling needs to be better shaped".** This is the part that was rebuilt.
  - The fall is no longer a separate fan. The same lines that spread out as orange sweep in, bend round the hole and run along its rim.
  - The two cut tips on the left are gone. Each front now has a rounded nose there, where light circles near r = 3M.
  - Lines crowd towards the rim. Where two come closer than 0.52 mm, one leans over 5 mm and joins the other along the tangent.
- **r07: thumbs up, no note, no box.** Composition kept. Hole 36 mm across (was 40), because the light now needs room to wrap round it.
- **"instead of tangency merges", "crashing and trimming":** crash_ends 532 in r07, **0** here.
- **"one-line things":** the orbit is still a 2 mm band with true circles as edges. No single circles.

## Colour
All light the hole captures (b < 3 sqrt 3 M, a 45 degree cone from the body) is crimson. Beyond that cone each line changes pen at its own place, 0 to 30 degrees further out,
so crimson thins into orange with no seam. **So a crimson line outside the cone is light that only just escapes.** Only the pen changes, never the curve.

## Drawn by hand, not computed
- The joins: a joining line leaves its true place by at most the 0.52 mm gap. Everything else on the coloured lines is exact.
- The 0 to 30 degree colour fade.
- The hole's rings (darkness, not a map of the inside), spacing 0.47 mm at the rim, opening towards a slightly shifted centre.
- The body's size and its filling. Its outline is a true front, the light it sent out in the last 1 M; that is why it is slightly oval.
- The band's width. Two of its five lines join the edges where it crosses the crowded light, and it opens round the body like a ring holding a stone.
- The lettering: two closed loops per stroke, no loose ends.

## Where things are (mm from the sheet's top-left; 1 M = 9.08 mm)
| Element | Where |
|---|---|
| Hole, r = 2M | centre (72, 97), radius 18.2 |
| Orbit band, r = 6M | same centre, radius 54.5 |
| Body, on the orbit | centre (115, 68), about 13 x 14 |
| Light, oldest flash 12 M old | x 55-213, y 16-195 |
| HORIZON | bottom right, on the margins |

**Balance.** The dark hole and the band on the left hold the large light orange disc. White behind the hole (no light has got there yet) answers the white right third; the word weights the empty corner.
**Spacing** is data: tight ahead of the moving body, about twice as open behind it.

## Checks
- Fronts against a separate integration (8 directions, oldest front): worst difference 0.00005 mm. Radial light in and out matches the exact formula.
- Gate **PASS**: crash_ends 0, crowded_share 0.018 (limit 0.03), hotspot 54 mm (limit 55), 226 strokes, 3 pens, 22.6 m ink.
- Crops checked: both noses, upper and lower joins, hole rim, body, both band crossings, title.

## Drafts (more than the three passes asked for)
v0: kit `merge`, knotted near the hole. v1: own joining rule, colour fade in steps. v2: smooth fade, new title. v3: fewer, cleaner joins.
v4 and v5: a band that swells opposite the light; dropped, it looked lumpy. v6: true circular band, hotspot 1 mm over. render.png fixes that.

## Known weak points
- Slightly less ink than r07 (22.6 m against 24.2): 66 fronts instead of 76, because the band now crosses the light instead of cutting it, and both share the hotspot limit.
- The hotspot is 1 mm under the limit, at (82, 42), where band and light cross.
- Seen very close, the joins above the hole look like fine hairs.
- The brief's disk, photon sphere and singularity are not drawn as separate parts.
