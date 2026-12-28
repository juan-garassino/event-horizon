# BAUHAUS SHIFT, r06, opus

**Idea.** r05 kept, with its hinge rebuilt. The two black wedges no longer stop in mid-page: they run from the hole's rim to the
great circle and stand on it, so hub, spokes and wheel are one construction.

World units = mm on the 267 x 180 drawing area, origin bottom-left (add 15 for the sheet). Hole at (115, 90), 4.6 mm per M,
disk seen 60 degrees from its axis.

## Owner's notes
1. **"gooood but some are too trimmed"** (r05): both trimmed forms are rebuilt; hole, body, blue loops and wave fan are kept as they were.
2. **Box x 40-124, y 170-192 mm, "too trimmed"** (lower wedge): it was cut along an arbitrary orbit (35.5M), sticking out of
   the circle. Now every line of the blade runs on until it meets the great circle. The corner outside the circle is gone.
3. **Box x 67-120, y 30-49 mm, "trimmed"** (upper wedge): it was cut at 22M, short of the circle. It now reaches the circle too.
4. Standing notes, **"the parallel lines", "zig zags"**: the cross-hatch and its comb of loose ends are gone. The blades are filled
   lengthwise with a fan of true constant-shift lines.
5. Standing note, **"too tangent"**: the red spacing was set so the circle passes between two loops, 2.9 mm clear at their tips.
6. Standing note, **"one-line things"**: the great circle now has a double stroke, since it carries the blades. The ground line
   starts where it leaves the circle and links it to the fan; its left half, which carried nothing, is removed.

## New detail in the blades
Three orbits cross each blade, at 9.5, 15.1 and 24M. From the inner edge (6M) outward, the orbital period doubles at each one, and the number of
intervals between lines doubles there too: 7, 14, 28, 56. So every line starts on a drawn orbit and ends on the circle.
The doubling is a chosen rhyme between line count and period, not a measured density.

| Element | Meaning |
|---|---|
| Black blades | Light received almost unshifted: abs(ln(1+z)) below 0.032. Every long line is one exact shift value. |
| Hole | Shadow, radius 3 sqrt 3 M to scale, its foot behind the near side of the disk. The rings are tone. |
| Rim; thin red and blue arc inside it | Direct and second image of the disk's inner edge, 6M. |
| Red loops (26), blue loops (12) | Contours of ln(1+z): 0.2125 to 0.689, and -0.139 to -0.194. |
| Great circle and body | A circular orbit of 18.6M in the plane facing us, lensed at the same scale. Body size not to scale. |
| Wave fan | The same 26 wavefronts at the longest and shortest wavelength received from the inner edge. |

**Balance.** The two blades (left) against the red lobe and the fan (right); the upper blade against the body. The hole has the
tightest pitch (0.55 mm; the blades are mostly about 0.6 to 1.5), so it is the darkest form. Quiet zone: lower right of the circle.

**Known weaknesses.**
- The circle is a true curve, but not the physical limit of unshifted light, which continues outward. Ending there is a choice.
- The blades are lighter than in r05: grey fans rather than black wedges.
- The red step widens from 0.0085 to about 0.027 toward the rim, so line density must not be compared between pens.
- The hole's lower corners are still tight bends, and the ring between hole and rim is bare paper (true: no disk inside 6M).

**Gate (stats.json).** PASS: 3 pens, 264 strokes, ink 14.5 m, travel 2.2 m, crowded_share 0.026, hotspot 52 mm.

**Drafts.** v1: blades closed as isophotes of a narrow-band image (rounded, looked like insect wings). v2 needle: pointed leaves,
floating; v2 sector: blades to the circle, but parallel fill. v3: the fan. v4: wider blades, a sliver band appeared at the foot.
v5: a red loop grazed the circle. `drafts/tests/` holds the spacing trials.
