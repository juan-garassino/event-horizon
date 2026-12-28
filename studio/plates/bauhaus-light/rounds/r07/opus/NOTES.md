# BAUHAUS LIGHT, r07, opus: STAR AND HOLE

**One glance:** light leaves a star. Red falls into the dark hole, blue is flung round it and lands as a crescent, and
the one bold line between them is the critical ray, which closes into a ring. M = 1, 10 mm per M.

Built on r06, which the critic judged better than r05, so nothing had to be repaired first.

## Owner's review (boxes drawn on r05)
- **"great direction but some things make no sense"**: direction kept: source low left, red and blue fan, critical ray as the hinge.
- **Box x229-287 y18-162, "parallel?" (the grey arc screen)**: the arc screen stays gone. In its place is the blue
  crescent on the circle r = 6M. Every stroke points straight away from the hole, so no two are parallel, and its length
  is how bright the light is there. New this round: two more strongly bent rays land on the thin tail, the last one
  exactly at its end, so the tail reads as light arriving and less as hatching.
- **Box x4-93 y113-201, "is this offsets?" (the lamp)**: a star filled only with its own rays. The r06 inner circles
  are gone, so there are no nested outlines left; only the rim is drawn.
- **r04 rejected**: nothing from it is used.

## Critic, technical
- **Crescent tail**: narrows to a 0.75 mm end where the last ray lands, 20 mm clear of the red beam. For this the crescent is
  measured from the brightness at which it closes (7.7 % of its peak), not from zero.
- **Critical ray**: one continuous stroke from the star's core, round the hole, once round 3M, sinking into its own track.
  A second pass 0.2 mm inside makes it bold from the star's rim until the ring comes back under it. No visible ends.
- **Hole fill**: rebuilt. The seam came from rays arriving from two sides. The hole is now filled with light leaking
  off the ring at 3M: one path (b = 3 sqrt 3 M) from 96 directions. Its spacing stays nearly even from the horizon to
  half-way in, there is no seam, and the ends are staggered.
- **Crescent top**: the outermost blue ray is now the crescent's lower edge there, and the tip closes on it.

## Critic, artistic (all applied)
- **Hole first**: star 80 -> 60 mm, with its rays 1.6 mm apart at the rim; hole lines are about 0.5 mm apart.
- **Critical ray boldest**: yes, the only doubled line.
- **Escaping rays near critical**: two added. The closest one peels off the bold line, because nearer the star the two
  cannot be told apart at pen width.
- **Lamp, not wheel**: middle rim and hub circle dropped; every other ray starts further out, at staggered radii.

## Proportions and balance
Radii: hole 2, ring 3, star 3, landing circle 6, crescent 3 high at its peak. The pale star low left balances the crescent
high right, with the dark hole between them. Quiet zones: top left and bottom right.

## Declared liberties
- The crescent shows brightness in the drawn plane, only for light passing above the hole; its height scale is chosen.
- Red rays stop at the horizon; the lines inside are other light, off the ring, not their continuation.
- Only the first pass of the critical ray is the geodesic; its last half radian is eased by up to 0.24 mm to hide the end.
- The star's size and core are drawing choices and its mass is ignored. r and phi are used as flat polar coordinates.

## Checks
- `drafts/check.py`: landing points match a separate quadrature to 4e-7 rad, crescent brightness to 0.2 %, a red ray to 1e-13.
- **Gate PASS, at the limit:** crowded_share 0.030 (559 mm of 18.5 m, 0.0302 before the gate rounds), hotspot 55 of 55,
  748 strokes, 3 pens. Most of the crowding is the deliberate second pass on the critical ray.

## Drafts
v1 to v5 are in `drafts/`. That is five revisions after the first render, two more than asked; the later ones were mostly for the crowding limit.

## Remaining weaknesses
- The hole is slightly paler within about 8 mm of its centre, where strokes drop out by halves.
- The ring at 3M is a single line; doubling it would break the crowding limit.
- The crescent is still the largest mass on the sheet, though much lighter in tone than the hole.
