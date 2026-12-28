# ALL SIDES AT ONCE, round 5

Gate PASS: 220 strokes, 29.0 m ink, crowded share 0 %, hotspot 48 mm, 3 pens, **crash_ends 0, open ends 0** (every
line is a closed loop). r02 had 888 strokes and 34.0 m. Travel fell from 36.9 m to 4.1 m.

## Owner's words and what was done
- r02, thumbs up: "i like hos it deforms the space but we need to rethink it a bit".
  - Kept: r02's composition (large hole nearly edge-on at left, small hole nearly face-on at lower right, white plane in the
    middle, black plane upper right, blue plane left, ochre plane along the bottom), bold contours, clear tones, three pens.
  - More deformation: edges that pass behind the hole now do so closer in. Largest bow away from a straight line, measured:
    white plane's top edge 30 mm, blue plane's right edge 16 mm, table's top edge 15 mm, night's outer edge 12 mm
    (`drafts/check.py`).
  - Rethought: the drawing is generated facet by facet as closed lines, not as curves cut by masks.
- r03 and r04, thumbs down, no words. The ruled field over the whole sheet is gone.
- r01, thumbs up: nothing further written.
- No owner boxes: there is no `marks.json` in r01 to r04 of this poster, so there were none to answer.
- "Less scaffolding, no slivers" (task): four planes and the two disks. Overlaps kept as their own facet: blue/white (black),
  night/white (blue), and the disk inside the night plane, redrawn at 60 deg. The smallest toned facet is the 3 cm2 lower
  part of the hole.

## What the lines are
- **Plane edges**: straight lines in a disk plane, mapped to the sheet by the lens table b(alpha, r).

  | Plane | Angle from the axis | Roll |
  |---|---|---|
  | white | 80 deg | -10 |
  | night | 80 deg, round the small hole | 30 |
  | blue | 60 deg | 75 |
  | table | 60 deg | 165 |

- **Disk outlines**: true orbits. Large disk 6M to 14M at 80 deg, inside the night plane 21M at 60 deg; small disk 6M to 15M at 30 deg.
- **Hole rims**: circles of radius 3 sqrt 3 M, 4.5 mm per M (large) and 2.75 mm per M (small).
- **Contours**: level lines of D(p), the distance to the facet's edge, 0.49 mm apart. The two facets at an edge draw half each,
  so the contour is shared.
- **Tone**: level lines of N(p), the number of pen gaps from the edge, from (lam s)^2 lap(u) = u, N = -lam ln u. The gap s opens
  from about 0.5 mm near the hole to 0.8 to 1.8 mm away from it, following 1/rho (rho = distance to the hole on the sheet).

**Drawn by hand**: the plane corners, which plane is in front, pens, and gap ranges. The tone lines inside planes and disks are
shading, NOT orbits or rays (r02's were). The rings in the holes are darkness, not a measured quantity.

## Balance
The big hole and blue plane at left are held by the black plane and small hole at right. The white plane is the rest and
the dominant form; the ochre tip carries the lower right.

## Against the kit's advice
`field.soft_fill` was not called directly: it leaves sharp corners empty and cannot shade towards the hole. `gaps()` in
piece.py is the same idea with a prescribed gap.

## Open points for the owner
- Two holes can still suggest a pair of eyes. The table no longer runs unbroken under them as a mouth (the white plane crosses
  it), the holes differ in size, and one is split by the disk; the hint is reduced, not gone.
- Closed tone loops look a little like contour maps or agate in the larger facets.
- The holes are the tightest tone, but at 0.5 mm they are dark grey in the preview, close to the night plane.

Drafts v1 to v5 are kept in `drafts/` (five revisions, two more than asked). v4 tried open lines in the white plane; they
weakened it and were removed.
