# ALL SIDES AT ONCE, cubist-hole r04 (opus)

One dark eye. Its disk is seen from above and from below at once, in one continuous field of lines. The lensed disk that r03
lost is back, inside the same single function: far side arching over the hole, near side crossing in front, underside below.

## What the owner said, and what I did
There are no marked boxes (`marks.json`) on r01, r02 or r03, and no vote or note on r03.

- **r01, vote: "up".** Kept: the dark ruled eye, three restrained pens, planes that are true views of one disk.
- **r02, note, no vote: "i like hos it deforms the space but we need to rethink it a bit".**
  - *"i like hos it deforms the space"*: r03 creased but hardly curved. Now the lines of the left plane start almost straight at
    the bottom and left edges and bow round the eye, and the rings swell and squeeze with the lensed disk.
  - *"we need to rethink it a bit"*: the way of r03 is kept (one line family, planes appear where the lines bend) but the views
    are new, so the subject can be read again. No r02 panel or frame.

General owner rules that shaped this round (`studio/STUDIO.md`, "One continuous field" and "Fills and edges"):
- *"it is too crashing and topping"*, *"the cut! instead of tangency merges"*: crash_ends 0. Lines close, run off the page with
  their field, or (extra latitudes on the dome only) lie down on a neighbour and end there.
- *"more tangent!"*: every fold is rounded; no knife corners.
- *"parallel lines"*, *"zig zags"*: the zigzag facet is gone and so are the ruled chevrons. Two areas are still nearly
  straight, see "Weak points".
- *"too offset, parallel, and not with some kind of scaling but stable"*: spacing runs from about 0.5 mm in the crossing band to about 4 mm (more in the
  open pocket) and changes with the tilt of each plane, not by repeating an outline.
- *"what's inside?"*: the horizon's own circles of latitude.

## One hole, not two
One. The brief says "one dark eye", and two holes read as a pair of eyes or a binary. The several views are carried by the disk
instead: over the one hole you see it from above, under it from below, and the two meet along the near edge of the disk.

## How it is made
Rule the disk's plane with orbits (r = const) or straight chords and look at it from far away. For each point of the sheet the exact
light path says where that line of sight lands, so each view is one smooth number, the line count from the horizon. Five views
are joined with min and max, eased over 0.5 to 2 lines. Every line is one level of the result.

| Plane | View | Share | Spacing (median) | Tone |
|---|---|---|---|---|
| eye, arch, crossing band | orbits, 76 deg, from above | 28% | 0.9 mm | black dome, ochre arch, dark band |
| underside, lower right | orbits, 50 deg, from below | 32% | 1.7 mm | black near the hole, then mostly blue |
| left column | chords, 76 deg, from above | 25% | 0.7 mm | dense black, with an ochre and a blue ribbon |
| blade, upper right | orbits, 72 deg, from below | 10% | 1.4 mm | light black, then blue |
| quiet plane, lower left | chords, 30 deg, from above | 5% | 3.8 mm | almost white, ochre and blue |

**Exact:** the shape of every line inside a plane (u'' = 3u^2 - u, no small-angle formula). **Chosen by hand:** which views and
angles, the line spacing in each view, the joins, the pens. Within about two lines of a fold the line is a blend of two views,
so there it is drawn, not computed. **Not drawn:** brightness, Doppler shift, the ghost image. The white ring round the dome is where no
orbit is stable (r between 2 M and 6 M is ruled thinly); it is not a computed photon ring.
Pens: ochre = the inner disk seen from above (it returns in the outer planes as an echo), black = horizon and mid field, blue = outer field.

## The critic on r03: technical fixes
1. *Black pinches, nothing under 0.5 mm*: the two pinches are gone, but the 0.5 mm floor is not met inside the dome. Over the whole
   sheet 0.4% of the ink lies under 0.45 mm from another line (`drafts/dome_gaps.py`), nearly all of it on the dome's upper left and
   upper right, where the extra latitudes lie down on a neighbour on purpose. There about a third of the ink is that close.
   crowded_share 0.007 (limit 0.03).
2. *Hole's edge readable all round, darkest at the rim, opening inwards to 0.9 mm, shifted focus, lighter gap outside*: partly done.
   The edge reads all round, the white gap is there and the focus sits above the centre. The dome does not open inwards: it is
   an even dark, about 0.6 mm at the upper rim and round the pole, 0.7 mm on the lower side. Opening the pole made the
   eye too pale beside the band and the left column, so I kept it dark. An extra half-way latitude runs in each of the outer
   15 gaps where lensing opens them.
3. *Zigzag and ledges*: that facet is removed.
4. *Accidental touches*: the V tip is gone. Folds that leave the page are phased so no tip touches the frame. In a continuous family the
   last tip cannot be 6 mm inside: here it is about 1.5 mm from the right edge, and the arcs at the top come to 0.5 mm.

## The critic on r03: artistic fixes
1. *Bring the disk back*: done, see above.
2. *Curve the planes, 4 or 5 hard folds*: mostly done. The left plane bows; the folds are above/below (left and right of the
   hole), left column, blade, quiet plane.
3. *A tone for each plane and one rest*: done, see the table. Blurred lightness (0 black, 255 white): dome 173 to 176, left column 173,
   blade 218, underside 227, arch 231, quiet plane 248.
4. *Less of a target*: the dome is a lensed half-globe with its pole off centre, the arch is the hat shape of a tilted disk,
   cut by the blade. *Tighter on the approaching side* was not done: line spacing here means tilt, and Doppler is not drawn.
   *One thin photon ring* was not added: the owner does not want lone thin lines.

## Balance
Dense left column against the open lower right; the eye sits at 0.61 of the width and 0.41 of the height. The crossing band
ties the left fold to the right tip. The quiet plane is the rest. Squint sheet of r02, r03, r04: `drafts/search/squint.png`.

## Checks
- `studio_render.py`: exit 0, PASS. 262 strokes, 45.5 m of ink (r03: 48.7 m), travel 2.0 m, hotspot 51 mm (limit 55), crash_ends 0.
- 244 random inked points traced again with a separate 3D light path (`drafts/verify.py`): median 0.003 mm, at most 0.012 mm
  off their level. Sixteen more sampled points lay on the dome and were not tested, because the extra latitudes lean on purpose.

## Revisions
More than the three asked for: v1 to v7 in `drafts/`, then this one.
v1 first full field; v2 denser, planes sharper; v3 left column brought into the page; v4 dome without merges; v5 to v6 extra
latitudes and a curved blade; v7 darker dome; final: softer merges. Small trials are in `drafts/search/`.

## Weak points
- The upper-left corner and the blade are still close to straight parallel lines. That is true to the light (it is
  hardly bent there), but the owner dislikes ruled areas.
- The band under the eye is slightly darker than the dome (166 against 173 to 176 in the blur test; lines 0.52 mm apart against about 0.6).
- The merging latitudes give the dome a shell-like swirl. If that reads as spinning, `drafts/v4.png` shows it without them, lighter.
- The lower dome is small, so the full round eye crossed by a band is hinted at, not shown in full.
- Without contours this stays nearer to Op Art than to a usual cubist picture.
