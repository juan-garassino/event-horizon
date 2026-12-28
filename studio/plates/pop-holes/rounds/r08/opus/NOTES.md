# POP HOLES, r08 / opus

**Idea.** Same poster, new line system: every line on the sheet is a closed loop. Nothing is cut anywhere, so nothing can crash.
r07 had 2048 open ends, 1148 of them crashing; r08 has 0 and 0.

## Owner notes and boxes
- **r07 box x159-185 y81-104 mm, "trims?"** The red strands with needle ends are gone. The ribbon is now 24 whole orbits of the disk. In this box they
  bend round the inner corner and run on. The three photon-ring lines that stopped on the black rim are now two closed loops: they come down beside the
  shadow, turn before the rim and run along it.
- **r07 box x99-148 y79-123 mm (the hole), "is to offset parallel and not with some kind of scalling but satable"** The equal concentric rings are gone. Each
  visible part of the shadow has its own closed lines. They start as its outline and relax into tilted ovals. Between neighbours the gap opens from
  0.47 mm at the edge to about 1.2 mm (upper part: median 0.73 mm, 1.8 mm at the widest spot), without jumps.
- **r06 (up), "same i think the cut! instead of tangeny merges"** No line is cut by a form in front of it. The shadow, second image, photon ring and
  half-hidden dots turn and follow the disk's edge, 0.9 mm away from it.
- **r04 (up), "somes parts are to much of an offest lke the ring"** The even blue ring is gone. One print dot sits just off the axis (1.0 M), so the hole splits
  it into two great arcs that swell and taper to points: true lensing, and no uniform band.
- **Kept from the liked rounds:** the big red tilted disk, bold black rims, the shadow as darkest form, the lensed blue dot sky that fades to the right.

## What the lines are
- **Red ribbon: level lines of r**, the radius of the disk orbit seen at each point of the page (Schwarzschild, camera 74 degrees from the disk's axis). 24 orbits, evenly
  spaced by 0.24 M between the rims at 6 M and 12 M. The spacing is not designed: the lens alone opens it from 0.47 mm (near side) to 1.7 mm (lobes).
- **Blue: exact images of rings printed in each dot** of a triangular dot sheet 21.5 M behind the hole, first and second image.
- **Photon ring: exact second images of the 12 M and 6 M orbits**, where they can be seen.
- **Fills (shadow, second image, the four dots partly behind the disk): level lines of V = -L log W**, W = 1 on the visible outline, W = L^2 Laplacian(W) inside. The
  outlines are physics; these inner lines are tone, not data.

## Drawn by hand
- The two photon-ring lines along the rim, under the shadow: the real ring is hidden behind the disk there. The run only closes the loop.
- The rounded corners and the 0.9 mm of white in front of hidden forms; the slightly bolder rims at the lobes (pitch 0.46 to 0.56 mm).
- The print itself, its fading dot size, its offset, and which dots shrink or are left out to fit the page and the disk.
- Doppler brightness is no longer shown. r07 put it in the strand density, which is what forced strands to end inside the ribbon.
- The camera moved from 76 to 74 degrees so the narrow near side holds more whole orbits.

## Check
Points of the drawn 6, 9 and 12 M orbits (both images) were compared with a separate integration of the light-ray equation: radius agrees within 0.07 %.
The map of the print is r07's code and was not re-checked.

## Balance
The heavy tilted red mass left of centre against the fading dots on the right; the upper great arc answers the lower one across the hole; the white crescent
inside the ribbon is the quiet zone.

## Gate
PASS: 3 pens, 573 strokes, 32.3 m ink, crowded_share 0.008, hotspot 53 mm, crash_ends 0, open_ends 0.

## Weak points
- **Less ink than r07: 32.3 m against 42.1 m** (blue 13.4 / 18.7, red 10.3 / 12.1, black 8.3 / 10.9). The lobes of the ribbon are lighter: whole lines must all pass
  the narrow near side, so their number is limited there.
- The lower part of the shadow is lighter than the upper one towards its two tips.
- A few places next to the disk have no dot, e.g. near (30, 134) and (220, 82) mm.
- The brief's "six angles" is not shown; the owner's "one per page" outranks it.

## Drafts
More than the three revisions asked for: v1 to v6, then the final.
v1 first closed version (FAIL, crowded). v2 great arcs. v3 closed centres. v4 denser dots, round tips. v5 arcs moved (FAIL, crowded). v6 finer grid, bad cut dots
removed. (v5.py was rebuilt from v6.py afterwards; it still prints a few debug lines.) render.png = v6 with the pen-down points scattered so they do not line up.
