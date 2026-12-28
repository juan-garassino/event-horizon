# Wound Spokes r07 / opus-b: TWO BLADES, finished

Two fans of straight spokes are painted on the gas, one black, one blue. The hole winds them in. Red is the hole's own surface, seen through bent light.

## Kept from r06/opus-b
The two blades, black heavier than blue, the wound white channel between them, the eye left of centre, the camera rolled 30 degrees, the combs of hooks round the eye, and the same gas law, light bending and light delay.

## Changed
| | r06/opus-b | now |
|---|---|---|
| width of the page | 23M | 37.66M |
| time wound | 95M | 166M |
| tilt | 57 degrees | 49 degrees |
| turns round the eye on the page, median spoke | 0.87 | black 1.74, blue 1.52 |
| pens | 2 | 3 |
| shortest piece at the frame | 6 mm | 46.5 mm |
| ink | 24.0 m | 23.3 m |

## Inside the hole, and why it is true
82 red lines, 2.4 m of ink. They are flat vertical cuts through the horizon, drawn where bent light shows them, taken at r = 2.10M (the horizon is 2M; the two differ by at most 0.75 mm on the sheet). The camera sees the horizon's whole upper half at once, far side included, because a ray bends enough to land there (it turns 41 degrees to reach the near rim and 139 to reach the far one). That is why the cuts crowd to one side and fan out on the other.
- Nothing shines there. Red is a map of where the camera's rays land on the horizon, not glowing gas.
- Each cut starts where one spoke lands on the rim and ends where another lands, or at quarter steps between spokes. Four cuts per spoke and the direction of the cuts (17 to 22 degrees off the line of sight) are drawing choices.
- No outline is drawn. The edge is where gas ends and red begins.

## What each pen means
- **Black:** the 19 spokes of one painted fan, from frame to horizon.
- **Blue:** the 16 spokes of the opposite fan, from frame to horizon. Same gas, same law; blue only says which fan.
- **Red:** the horizon.
- **Bare paper:** the two gaps left unpainted, wound along with everything else.

## Owner notes
- **"siii! this BUT BEEEETTER and we are at 90%":** same picture, with the four points below fixed.
- **"addd red":** a solid red eye at (105, 117), about 44 x 41 mm, one meaning, no red anywhere else. `drafts/v1.png` is the other option: red for all gas inside the last stable orbit as well, 7.7 m of red. It has more red, but black and blue then stop meaning the same thing from frame to eye.
- **Blue keeps one meaning from frame to eye:** all 16 blue lines are single strokes from the bottom frame to the horizon.
- **The eye, one clean common edge, no stubs, not a blank hole:** all 35 hooks end on the rim, each within 0.53 mm of a red line's end. See `drafts/crop_eye.png`.
- **Straight outer ends, one and a half turns, no corner scraps:** turns and scraps are fixed, straightness only slightly. See the mandates.
- **No target rings, no hoop, no sheet sculpture:** the red lines are cuts running across the eye, not rings around it. Nothing crosses the body.
- **"full representations please and cut the lines with intention":** 0 loose ends, checked by script.
- **"dont go far from the science":** the new red physics was checked with a separate ray integration (below).

## r06 critic mandates
1. **"Show the unwound end. Widen the window so the black lines ... run on visibly straighter to the frame, including the right frame at x = 282." PARTLY MET.** The page is 1.6 times wider and black lines now leave through the right frame at six heights (28 to 128 mm) and at the bottom right (213-267, 195). But the extra winding asked for in mandate 2 uses up most of the gain: along the right and bottom frame the gas is still wound 68 degrees (median), against 72 before. Over their last 60 mm the lines bend 22 degrees (median), more than the anchor's 14, because 60 mm now covers more space. Windows 44 to 47M wide (`drafts/wider_windows.png`) unwind the ends further, but drop the ink to about 18.5 m and empty the lower right, so I kept the mass.
2. **"Add winding for all lines at once ... at least one and a half turns round the eye ... Keep the white channel ... open." MOSTLY MET.** All 19 black spokes make 1.5 turns or more (1.70 to 1.83). Of the 16 blue, 9 do; the lowest makes 1.41. The channel is open all the way to the eye.
3. **"Clear the corner scraps ... no chord is under 40 mm ... make blue read as one continuous wedge from frame to horizon." MET.** The shortest piece is 46.5 mm, at the top right. Blue touches only the bottom frame.

## Cut policy
Every line ends on the frame or on the horizon's rim. No masks, nothing lifted. On the final SVG: black 29 strokes, 39 ends on the frame and 19 on the rim; blue 16 strokes, 16 and 16; red 82 strokes, 164 ends on the rim. Black spokes that swing off the page and come back add 10 pieces.

## Checks (`drafts/check.py`, `drafts/power.py`)
- Red: 60 rays integrated from 4000M, without the drawing's tables, land on their own cut (worst miss about 1e-8 M) and above the disk plane. The test can fail: a drawing 1% too large misses by 0.03M, an upside-down one by 0.77M.
- Gas: 15 elements carried forward by their equations of motion land on the drawn black strokes, worst miss 0.0007 mm. This uses the drawing's own light-delay table, so it does not test the delay.

## Gate
PASS. 3 pens, 127 strokes, 23.3 m ink (black 12.4, blue 8.5, red 2.4), 7.2 m travel, crowded 0.9% (limit 3), hotspot 53 mm (limit 55) at (122.5, 147.5), page used 0.85.

## Drafts
- `v1`: red also for the plunging gas inside 6M.
- `v2`: red only for the horizon, 146M of winding; the blue fan made only 1.33 turns.
- `v3`: the final drawing, 166M of winding, 21 spokes per half turn in place of 22.
- The window, the gaps and the phase were picked by a search (`drafts/window.py`) for pieces over 40 mm and no line grazing the frame.

## Weak points
- The outer ends are not clearly straight (mandate 1). A viewer sees a whirl opening out, not obvious spokes.
- The inner bands are wound so tightly that they look close to ovals at first glance.
- The red eye can be read as a glowing ball or a planet.
- Several black lines run close inside the frame: 1.2 mm at the left, 2.3 mm at the bottom.
- The hotspot is 2 mm under its limit, where blue passes under the eye.
- Departures from the brief: 35 spokes in two fans instead of 14 to 16 even ones, 49 degrees instead of 60, a 37.66M page instead of 44 to 60M, a rolled camera, red for the horizon instead of one red spoke, and r03/opus's smooth join of the gas law at 6M.

## Self-score
Hierarchy 9, grid 8.5, tension 8.5, negative space 8, craft 8.5, legibility 8, depth 8.5, completeness 9, mass and surprise 8.5 (average 8.5). Science: truth 9, encoding 9, insight 8.
