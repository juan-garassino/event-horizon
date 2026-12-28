# Wound Spokes r08 / opus-b: TWO BLADES

Two fans of straight spokes are painted on the gas, one black, one blue. The hole winds them in, and every one of them now arrives on the red horizon. Positions are mm from the left / mm from the top.

## Kept from r07/opus-b
Same picture: two blades, black heavier than blue, the wound white channel, the solid red eye left of centre, the rolled camera, the hooks. Same gas law, light bending and light delay.

## Changed
| | r07/opus-b | now |
|---|---|---|
| red | 82 separate lines, 164 bare ends | 1 unbroken line, no loose end |
| hook ends | up to 0.53 mm from red | all 37 within 0.05 mm of red |
| hook turns | visible flats | drawn every 0.05 mm where they turn |
| spokes | 19 black, 16 blue | 21 black, 16 blue |
| ink | 23.3 m (red 2.4) | 23.0 m (black 12.9, blue 8.2, red 1.9) |
| pen strokes | 127 | 46 |
| time wound, tilt, page width | 166M, 49 degrees, 37.7M | 154M, 47 degrees, 39.1M |

## Inside the hole, and why it is true
The horizon itself, about 43 x 39 mm, centred at (108, 112). Because light bends, the camera sees its whole upper half at once, far side included. The red line sweeps across it in flat vertical cuts, drawn where bent light shows them, and turns along the horizon's edge. Three cuts per spoke, placed so every spoke lands on a corner of a turn. It is drawn at r = 2.10M, at most 0.72 mm outside the image of 2M.
Nothing shines there: red is a map of the surface, not glowing gas. The spacing and direction of the cuts are drawing choices.
Correction to the r07 notes: 41 and 139 degrees were the angles a ray sweeps around the hole's centre, not how far it bends. Here they are 43 (near edge) and 137 (far edge).

## What each pen means
- **Black:** the 21 spokes of one painted fan, frame to horizon.
- **Blue:** the 16 spokes of the opposite fan, frame to horizon. Same gas, same law; blue only says which fan.
- **Red:** the horizon, nothing else.
- **Bare paper:** the two gaps left unpainted.

## Owner notes
- **"siii! this BUT BEEEETTER and we are at 90%":** same composition; the work went into the arrival at the horizon.
- **"addd red":** a solid red eye, readable across a room. It has 0.5 m less ink than r07 because the cuts are a little wider apart. Four cuts per spoke was tried (on the N = 22 setting) and broke the hotspot limit, 59 mm.
- **Blue keeps one meaning from frame to eye:** 16 single strokes from the bottom frame to the horizon.
- **Hook ends on one clean common edge, no stubs, not a blank hole:** met, see `drafts/crop_eye.png`.
- **Straight, unwound outer ends:** NOT MET, see mandate 3. **One and a half turns:** black 1.57 to 1.71; blue 1.41 to 1.62, median 1.47, so about half the blue spokes fall slightly short. **No corner scraps:** met, shortest piece 41.5 mm.
- **No target rings, no hoop, no sheet sculpture:** none.
- **"full representations please and cut the lines with intention":** 0 loose ends, checked by script.
- **"horizon is too sharp of a cut":** no outline; the edge is made of the red turns, with small breaks between them.

## r07 critic mandates (opus-b)
1. **"Finish the red rim. Join neighbouring free red ends in pairs ... no continuous outline ... resample the last stretch of every hook." MET.** The turns alternate, so the edge stays broken. Finer steps are written by `piece.py`; the kit is untouched.
2. **"Turn the red axis so its two poles sit in the middle of the two unpainted gaps." MET, not exactly centred.** The poles are near (128, 113) and (89, 122), each between the last hook of one fan and the first of the other. Both cannot be centred at once because the gaps differ (6 and 3 spokes).
3. **"Let the outer ends unwind ... until [they] run visibly straight over their last 40 mm." NOT MET.** Time was lowered from 166M to 154M, but measured the same way (`drafts/anchor_ends.py`) the last 40 mm bend as much as before: black 13.0 degrees median (was 12.8), blue 13.4 (was 13.5). They point 2 degrees closer to the hole. Less time would cost the one and a half turns; a wider page would crowd the coil past the gate, or need fewer spokes and thin the plate, which the owner ruled out.

From the other line's critique I took "close the rim with the lines themselves" and the 0.1 mm hooks. Nothing in either critique contradicted the owner.

## Cut policy
Black and blue end only on the frame or the horizon's edge: black 29 strokes, 37 ends on the frame and 21 on the horizon; blue 16 and 16. Eight extra black pieces are spokes that leave the page and come back. Red closes on itself. No masks, nothing lifted.

## Checks (`drafts/check.py`, on the final SVG)
- 283 red points: rays integrated from 4000M land on the right cut or edge, worst miss 0.019 mm. The test can fail: an upside-down drawing misses by 3.78 mm (median), one 2% too small by 0.12 mm.
- 30 gas elements carried forward by their equations of motion land on the drawn strokes, worst miss 0.0007 mm. This uses the drawing's own light-delay table, so it does not test the delay.

## Gate
PASS. 3 pens, 46 strokes, 23.0 m ink, 5.4 m travel, crowded 1.6% (limit 3), page used 0.84. Hotspot 55 mm, exactly at the limit of 55, at (132.5, 137.5) where blue passes under the eye. With the gate's grid shifted, the worst 5 mm square holds 58.8 mm.

## Drafts
- `v1`: 20 + 15 spokes, 21.8 m; the red line stops at each pole.
- `v2`: the same with red closed on itself. Blue median 1.50 turns, but a lighter sheet.
- `v3`: the final drawing.

**The vote.** `vote.txt` says "up", saved at 01:45. The render in this folder at that moment was `drafts/v1.png`, so the vote is on v1, not on the final sheet. The final keeps v1's idea and composition, adds 2 spokes and 1.2 m of ink, closes the red line, and shifts the window slightly. `v1.py` rebuilds the voted version.

## Weak points
- The outer ends still curve. A viewer sees a whirl opening out, not obvious spokes.
- The blue band under the eye is as dense as the gate allows; a wet pen could close it up.
- The inner bands look close to ovals at first glance.
- The red eye can be read as a ball or a glowing core.
- One black line passes 0.9 mm inside the left frame, and the lower left corner is open paper.
- Departures from the brief: 37 spokes in two fans instead of 14 to 16 even ones, 47 degrees instead of 60, a 39M page instead of 44 to 60M, a rolled camera, red for the horizon instead of one spoke, and r03/opus's smooth join of the gas law at 6M.

## Self-score
Hierarchy 9, grid 8.5, tension 8.5, negative space 8, craft 8.5, legibility 8, depth 8, completeness 9, mass and surprise 8.5 (average 8.4). Science: truth 9, encoding 8.5, insight 8.
