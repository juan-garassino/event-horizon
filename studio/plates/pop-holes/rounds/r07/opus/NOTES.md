# POP HOLES, r07 / opus

**Idea.** Unchanged: one hole, one page, one printed sky seen through the hole. r07 finishes r06: one kind of fill per form, a sky that
fades with distance, and every line that stops does so at another line.

## Owner notes
No round of this poster has a marks.json, so there are no boxes to answer.
- **r04 (up): "somes parts are to much of an offest lke the ring".** No nested copies remain in the disk or the dots. The bullseye dots are gone;
  every dot is filled with strokes that run round the hole. The blue ring is still evenly spaced circles, because the image of a dot exactly behind
  the hole is a circular band. The two red curves next to each black rim do follow the rim (critic's fix 4, below).
- **r05 (up, no note).** Tilt, scale, black outline and ghost are kept.
- **r01 (down): "they should be all the same size! some angles make no sense, also the spirals and the zigzagz".** One hole, one angle, no spirals, no joined hatch.
- **r02 (down): "one per page please, the boundries problem is here! why we have this 45 degreee zig zag".** One per page. Nothing is clipped by a
  frame: a dot that would cross the page edge is printed smaller or left out. The strokes in a dot follow circles round the hole.
- **Task: "solid flowing tone, no seam and no loose wire".** See fixes 1 and 4.

## Critic, technical fixes (mm from the sheet's top-left)
1. **Fraying red ring.** Now a crescent of 3 lines from end to end, evenly spread between the 12M and 6M ghost edges, stopping at the
   same 0.30 mm gap from the disk's outline as the other hidden forms.
2. **Black scraps in the shadow.** Pieces under 5.5 mm are dropped (6 mm was asked; the last arc needed the room). The circles are counted from the
   disk's edge, so one just clears it above and a last arc lies along it below. Near-tangent circles run to 0.14 mm from the outline, which closes the slivers.
3. **Two dot fills.** One fill for all: strokes along the stretch, evenly spaced, each ending 0.30 mm (about a pen width) from the outline.
4. **Red under the black border.** Two closed red curves lie along each rim; the strands meet the inner of the two, 0.16 mm away. No dark wedges
   against the black remain. The joins are visible close up as fine tips along that curve.

## Critic, artistic fixes
1. **Sky edge.** Dots shrink with distance from the hole. The lattice is turned to 26.4 degrees, so an arc sits over the ring at top and bottom
   and fills both notches. Bleeding off the frame was not used: the owner rejects trims.
2. **Quiet zone.** The same shrinking makes the right third the quiet side.
3. **Doppler contrast.** Median distance between red lines: approaching lobe 0.61 to 0.57 mm, receding tip 0.82 to 1.01 mm (r06 to r07). The 0.45 mm asked for is
   NOT reached: the gate counts lines closer than 0.45 mm as stacked ink, and a tighter try (v5, 0.54 mm) already failed it.
4. **Inner sky images.** The innermost ones are dropped (dots beyond 8 M from the axis have no second image drawn); the rest carry the same fill as the other dots.

## Balance
Heavy tilted red mass left of centre against the fading dots at right; the black disc is the darkest form; white is kept round it and round the ghost.

## Physics and simplifications
- Lens maps are r05's code unchanged; its checks were not repeated here.
- Red strands are not exact isoradials: median 2, 90th percentile 9, at most 21 degrees off the orbits. Read them as "denser where more light arrives", not as a scale.
- The print is imaginary, and its dot-size gradient is a choice made for the composition, not physics. A dot may also be reduced to 0.6 to fit the page or clear the disk.
- Second images of the outer dots, further images and the ghost's own brightness are not drawn.

## Gate
PASS: 3 pens, 1201 strokes, ink 42.1 m, travel 29.1 m, crowded_share 0.024 (limit 0.03), hotspot 55 mm (limit 55, no headroom).

## Drafts
More than the three revisions asked for: five drafts, then the final.
- v1: new fills and fade (FAIL, crowded). v2: calmer strands (PASS). v3: lattice at 24 degrees, slivers closed (PASS). v4: 26.4 degrees (PASS).
- v5: tighter lobe (FAIL, crowded and hotspot). render.png: between v4 and v5.

## Weak points
- One red strand grazes the inner rim curve at the top, near (125, 54), and reads as a short double line.
- The lattice has gaps where a dot would only graze the disk or not fit the page, e.g. near (200, 50) and (235, 17).
- The brief's "six angles" is not shown; the owner's "one per page" outranks it.
