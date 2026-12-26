# ALL SIDES AT ONCE, cubist-hole r03 (opus)

One family of lines crosses the whole sheet. The planes are only the places where the lines turn: nothing is cut out,
nothing is laid on top, and there are no frames round the facets. One dark eye, seen from three sides at once.

## What the owner said, and what I did
The owner left one note and one vote on this poster. There are no marked boxes (no `marks.json` in r01 or r02).

- **r01, vote: "up".** Kept from r01: the hole as a dark ruled eye, the restrained three pens, planes that are true views.
- **r02, note, no vote: "i like hos it deforms the space but we need to rethink it a bit".**
  - *"i like hos it deforms the space"*: kept, and made the only device. In r02 the bending sat inside separate panels.
    Now it carries over the whole sheet: the outer planes are calm, straight and evenly ruled, and the same lines curve,
    squeeze and close into rings as they come to the hole.
  - *"we need to rethink it a bit"*: the way planes are made is new; no r02 code or panel is reused. r02 was two disks
    and four planes cut out with thick frames, and 1409 line ends stopped against other lines. Here a line reaches a plane edge, changes direction
    and spacing, and goes on. The edge is seen because the lines bend there.

From the owner's general section "One continuous field" (`studio/STUDIO.md`), which outranks the brief:
- *"it is too crashing and topping, instead of adapting and continuously creating the shaping"*: crash_ends 0 (r02 had 1409).
- *"the cut! instead of tangency merges"*: no line is trimmed. A line closes on itself or runs off the page with its field.
- *"it's not a sticker, it's the piece all together"*: the hole has no outline and no white ring. Its rings are the same
  lines as the planes, and it shows as a change of spacing. The bold contours the brief asked for are gone for this reason.
- *"too offset, parallel, and not with some kind of scaling but stable"*: spacing opens steadily with distance from the hole,
  from about 0.55 mm to 2.4 mm. It does step at a plane edge; that step is what makes a facet.

## The function whose level lines are drawn
Take the flat plane the disk lies in. Rule it in two ways: with orbits (r = const) and with straight, evenly spaced lines.
Look at it from far away, from a chosen side. For each point of the sheet the light path says where that line of sight lands
on the plane, so each view gives one smooth number F over the whole sheet:
- orbit view: F = r + shift. Inside the horizon's image, where the line of sight never reaches the plane, the count goes on
  as circles of latitude on the horizon: F = 2 - 2 x latitude + shift (2 at its equator, 2 - pi at its pole).
- straight view: F = x cos(p) + y sin(p) + shift, with p the bearing of the ruling.

The views are combined with `max` and `min` only (`TREE` in `piece.py`). So F has no jumps and is, everywhere, exactly one
true view. A plane edge is where two views give the same number. Every line on the sheet is F = const.

| Plane (centre, mm from the sheet's top left) | View | Share |
|---|---|---|
| eye and its wide rings (206, 84) | orbits, 28 deg from face-on, above | 26% |
| dark blade under the eye (133, 128) and a small one, upper right | orbits, 67 deg, above | 13% |
| big dark plane, upper left (84, 51) | orbits, 67 deg, from below | 23% |
| curved plane, bottom (113, 161) | straight lines, 68 deg, below | 13% |
| light fold, bottom (176, 172) | straight lines, 12 deg, below | 4% |
| light plane, left (36, 149) | straight lines, 37 deg, below | 8% |
| corner bottom left and wedge top right | straight lines, 8 deg, below | 1% |
| top right (259, 25) | straight lines, 33 deg, above | 2% |
| counterweight, right (261, 141) | straight lines, 60 deg, above | 10% |

Two more straight views in the tree never show. They only keep their partner view from cutting into the eye.

**Exact:** the shape of every line inside every plane (Schwarzschild light paths, u'' = 3u^2 - u, no small-angle formula).
**Chosen by hand:** which views, their angles and shifts, the max/min tree, the line spacing against F (`GAPS`), the colour
bundles, and the place and size of the hole. So the joints are composition: no single camera sees this sheet.
**Not drawn:** brightness and Doppler shift, and the second image from light that goes round the hole. Tone is only line
spacing. A strongly tilted plane is foreshortened, so it is dark; a plane seen face-on stays light.

## One hole, not two views side by side
One. r02's two holes read as a pair of eyes or as a binary, and each needed its own panels and white ring. A continuous
field also wants one place to fall into; with two, a saddle between them takes over the middle of the sheet. The several
views are not lost: three views of the same disk now meet in the one eye, which is the cubist idea told more directly.

## Composition
- The eye sits at 0.62 of the width and a little above the middle. The arrow of dark planes at left points into it.
- The dark left is answered by the narrower dark plane at right. Light planes sit bottom left, bottom centre and round the eye.
- Three pens: black for everything inside F = 6 (r = 6 M in the face-on view) and for the wide bundles; ochre and indigo in
  whole bundles of 14 lines between black ones of 16. A colour stays with its lines through every fold, so the ribbons can
  be followed across the planes.

## Checks
- `studio_render.py`: exit 0, PASS. 317 strokes, 48.7 m of ink, travel 2.4 m, crowded_share 0.003 (limit 0.03), hotspot 51 mm
  (limit 55), crash_ends 0. The 466 open ends are all on the frame edge; the other lines are closed rings.
- Richer, not thinner: r02 had 34.0 m of ink in 888 strokes and 1409 crash ends.
- 200 random inked points traced again with a separate 3D light path that shares no light-path code with the piece
  (`drafts/verify.py`): median 0.0045 mm and at most 0.015 mm off their level.
- Found on the way: the repo's lens table for 60 deg is up to about 2% off in r near r = 7 M at its worst nodes (table 7.132,
  two independent integrations 6.9605). This piece does not use the tables. I did not change them.

## Revisions (`drafts/`)
- v1: the field works. Faults: a blue ring almost along the right frame, right side too light, sawtooth teeth under the eye.
- v2: the dark plane at right added; it folds the rings away from the frame. Teeth still there.
- v3: the light plane under the eye turned, so the teeth became one calm fold and the indigo ribbon runs through.
- v4 (final): shifts tuned so that the first fold at each corner is a clean bend, not a tiny hook.
Zooms of the contacts: `v4_zoom.png`. Squint test against r02: `squint_r02_r03.png`. `search/` holds the trials.

## Weak points
- The far planes are nearly straight, as light there is hardly bent. The deformation is told by the contrast with the eye.
- The first fold under the eye, near (153, 125) mm, is still small and sharp; on paper it may look like a slight tremor.
- The hotspot is close to its limit, on the horizon rings. Use a dry 0.3 mm pen there.
- Without contours this is further from the usual idea of a cubist picture than r01 was.
