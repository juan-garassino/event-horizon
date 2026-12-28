# Critique: graph-paper r05 / fable

Judged cold from render.png and stats.json. Positions are mm from the top-left corner of the sheet.

## Art
- Hierarchy 7: the domed void is found first, but only because it is empty. Its red outline has the same 0.3 mm weight as six long red rulings that pull the eye out to the frame, and the dense floor competes with it at 3 m.
- Grid and alignment 8: the 15 mm frame holds on all sides and the levelled floor gives a strong horizontal. Ruling ends on the left and right edges stagger by about 0.25 mm, alternating line by line.
- Tension and asymmetry 8: hole left of centre and low, with the diagonals sweeping to the lower right against the hood. No mirror symmetry.
- Negative space 7.5: the 58 x 35 mm void is a real shape, but it is the only rest on a sheet otherwise filled corner to corner.
- Pen craft 8.5: 0% crowded, 18 mm hotspot, tone comes only from spacing. The shallow red wedges at the rim are the one untidy spot.
- Concept legibility 8: a floor lifted into a hood over a hole lands at once, with no schematic furniture.
- Depth 8: tight flat floor against open, rising hood. The front floor itself is uniform, as a parallel projection must be.
- Completeness and cuts 8: every ruling ends on the frame or on the horizon rim. No dashes or stubs. Two red rulings meet the rim almost tangentially, so those cuts read as accidents.

Art average: 7.88

## Science
- Truth 9: fitted against data/physics.py, the rim and rulings match an 80 degree sheet at 7.5 mm/M, a square 2M grid turned about 12 degrees, with the whole view rolled about 2 degrees clockwise. Sampled rulings agree to about 0.05 mm on average. No ghost, no photon ring, no swirl.
- Encoding fidelity 9: constant cell size and a single scale; the inner shadow has its correct 7.75 x 4.7 M extent. The roll levels the floor and distorts nothing.
- Insight legibility 8: the lift behind the hole is clear. Broken red rulings weaken the brief's "not one ruling is broken", and red means both "ruling" and "horizon".

## Verdict: FAIL (art average 7.88, needs 8; gate PASS)
A near miss on composition. The physics is not the problem.

## Biggest weakness
The red is spread too thin to lead. Rim and rulings share one colour and weight, and the near red ruling grazes the flat base of the shadow at about (94, 121) and (124, 121.5), so the focal shape looks like it sits on a broken shelf.

## Mandatory changes
1. Give red to the horizon rim alone and draw the four rulings that enter it in black, so the closed dome centred near (106, 105) is the only red form on the sheet.
2. Remove the grazing contact at (94, 121) and (124, 121.5). Keep the 2M cell but shift the near-horizontal family to about c = -2.7, -0.7, +1.3 M, so one ruling passes clear under the base (check the gap stays at 0.8 mm or more) and the next meets the rim at its sides at an open angle.
3. Clip every ruling end to exactly the frame lines x = 15 and x = 282 (interpolate the crossing point), removing the 0.25 mm stagger down the left and right edges.

## One line
The first true and complete sheet in this format: right in every line, but its red does not yet command the page.
