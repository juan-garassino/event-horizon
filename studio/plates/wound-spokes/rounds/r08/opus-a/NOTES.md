# Wound Spokes, r08 / opus-a

Finishes r07/opus-a. Sizes are mm on the A4 sheet, from the left and top edges.

## Kept from the anchor
Same storm: two broad fans of gas ruled with nested chevrons, wound by the orbit, seen at 60 degrees with bent light and light delay.
Eye left of centre, heavy black arm entering at the right, counter-arm at the lower left, white channels between. The gas law, the light
delay, the visibility solver and the rule for red are unchanged. Mass is up, 37.1 m of ink against 33.9.

Changed: everything inside the horizon, the rim, the meaning of black, the frame ends. Small settings: fans 73.5 degrees half-width
(was 72), time wound 117M (was 115), chevron tips a little rounder so that shear pinches them less, window moved by about 2 mm.

## What is inside the hole, and why it is true
58 blue lines, 1.7 m: the surface of the event horizon itself, from its equator up and over the top.
- The eye is the image of the upper half of the sphere r = 2M. Light bends enough for the camera to see all of that half at once.
- A caught chevron has lost its tip through the horizon and is two loose flanks. Its flanks are last seen at two places on the rim. The
  line is closed again between those two places by a flat upright cut through the horizon, drawn where bent light shows it. So a painted
  line goes frame, 6M, hook, over the horizon, hook, 6M, frame. 14 of the 58 lines are these.
- The other 44 carry the same ruling on between them: inside a fan they stand for chevrons painted in between, whose flanks would lie
  closer than a pen width outside; across the unpainted gap they are only even steps.
- **Drawing choice, not physics:** that the cuts are flat and upright, and how many there are. Nothing glows there and no gas is on them.
- The singularity is not drawn. No light from inside reaches this camera.

## The rim
No outline is drawn. The rim is the 28 red hooks. Gas seen near the horizon keeps creeping backwards along it as it freezes, so each hook
runs on (r from 2.05 down to about 2.004M at the longest) until it touches the next one.
**Licence:** a tail stops when it is one pen width (0.3 mm) from the next hook, and is led that last 0.3 mm onto it. Blue ends are led
onto the red line in the same way, by at most about 0.35 mm.

## Pens
- **Black, free:** chevrons still whole, tip and all.
- **Blue, caught:** chevrons whose tip has come down to the horizon, outside as flanks and over the horizon where they close.
- **Red, falling:** every stretch of any line whose gas is inside 6M, where no orbit holds. One free chevron dips its tip
  inside 6M, so that tip is red too: a lone red hairpin with its point near (160, 103).

## Owner notes
- **"addd red"** (r05/a, r05/b, r06/a, r06/b): 3.5 m of red, a whirl about 91 x 65 mm round the eye, and now also the whole rim.
- **"siii! this BUT BEEEETTER and we are at 90%"**: same picture; the last 45 mm is redrawn.
- **"full representations please and cut the lines with intention"**: 245 strokes, 490 ends: 286 on the frame, 60 at a pen change, 144
  on another line, 0 loose (`drafts/check.py`).
- **"what's inside?" / "horizon is too sharp of a cut"**: the horizon's surface, above; the lines go over it and do not stop at it.
- **"what's outside?"**: the field reaches all four sides, ends flush within 0.02 mm. The two white bays, upper left and lower right,
  are gas nobody painted.
- **"dont go far from the science neither!"**: checks below.
- **Digest 2, blue keeps one meaning from frame to eye**: yes, "caught".
- **Digest 3, one clean common edge, no stubs, not a blank hole**: yes.
- **Digest 4, straight outer ends**: yes at the upper right and lower left. **No corner scraps**: none; the only pieces under 15 mm at the
  frame are chevron tips just entering it, the shortest 9.5 mm.
- **Digest 4, one and a half turns: only partly met.** The gas has made 1.59 turns when it reaches the horizon, but inside the frame the
  28 caught flanks show 1.20 to 1.54, and only 2 of them pass 1.5. That is no better than r07. More winding (119 to 121M) pushed the red
  bands over the crowding limit, and I kept the mass.
- **No target rings**: no closed ring in the eye. But the cuts at its lower right, near (133, 117), are nested arches round one point of the
  rim, and up close they can suggest one. This is the spot I would ask you to look at.

## Critic mandates
r07/opus-a
1. *"Close the rim with the red hooks themselves ... Resample the hook turns at about 0.1 mm"*: **met**, both parts.
2. *"Open the pole. Only every fifth meridian runs to the pole; the others stop in two staggered steps"*: **the aim is met, the method is
   not followed.** The meridians are gone, so there is no pole and no blot. Staggered tips would have broken the round's own checklist.
3. *"Take the meridians out of the black pen ... Draw them in blue"*: **met**. Black now means one thing.

r07/opus-b, taken from the other line: the upright cuts, which give the eye a body. Its critic's complaints are answered here: no bare
comb of ends (every cut starts on the red rim), and the direction of the cuts is not free, it follows from which two hooks belong to
one painted line.

No critic mandate of r07 contradicts the owner digest.

## Cut policy
The frame cuts. A hook ends on the next hook. A pen changes at 6M or at the rim. Nothing is trimmed to look better, but levels are
chosen: near the hole a chevron is painted only where its tip stays open by 0.9 mm (0.9 is a little looser than the anchor's 1.0),
one that shows under 8 mm at the frame is left out, and dome cuts under 3 mm are left out.

## Checks (`drafts/check.py`, all pass)
- Dome: 45 camera rays integrated from far away without the drawing's table land on their cut, worst miss 3e-6 M.
- Creeping hooks: 46 bits of gas carried forward by their equations of motion, with the light delay integrated directly, miss by under
  0.0001 mm. With the clock put 1M wrong the same test misses by 0.026 mm or more, so it can fail.
- Pens on the finished SVG are right of the 6M line within 0.02 mm. The horizon meets the inner edge of the disk exactly.

## Gate
PASS: 3 pens, 245 strokes, 37.1 m ink (black 22.6, blue 10.9, red 3.5), 16.1 m travel, crowded 2.9% (limit 3), hotspot 54 mm (limit 55).
Both are close to the limit. The anchor's hotspot passed only because of where the 5 mm grid fell: slide it and r07/opus-a holds 85 mm at its
pole. Here the worst for any grid position is 54.8 mm (`drafts/slide.py`). The tightest lines are the red bands under the eye, about
0.32 mm apart for some 50 mm: with a 0.3 mm pen they will nearly close into solid red. Test that spot on the real paper.

**About the sampling:** the kit writes a point every 0.5 mm, which made the hooks polygons. `piece.py` replaces the kit's `densify` while it
runs (function `fine`), adding points where a line turns. No kit file is changed, and the gate measures the finished SVG as usual.

## Drafts
- `v1`: tiny scraps in two corners. `v2`: clean corners, a white speck at the end of the dome. `v3`: the speck filled but the opposite end
  clotted. Final: both ends even. That is one render and three re-renders.
- Before v1 I tuned with about 20 quick full-sheet previews in a scratch folder. Three that really differ are saved:
  `preview_open_channel_through_the_eye.png` (the dome only where painted gas fell in, a white band across it),
  `preview_wider_fans_corner_scraps.png`, `preview_turning_the_dome.png` (four directions of the dome). Their exact code was not saved.
- `crop_*.png` are cut from the final render.

## Weak points
Winding on the page; the nested arches at the lower right of the eye; the red bands under the eye; one black line running 0.6 mm inside the
right edge near (281, 178); the blue eye may read as a ball or a shell before it reads as a horizon.

## Self-score
Hierarchy 9, grid 9, tension 9, negative space 8.5, pen craft 8, concept 8, depth 8.5, cuts 9, mass 9: average 8.7.
Truth 9, encoding 8.5, insight 7.5.
