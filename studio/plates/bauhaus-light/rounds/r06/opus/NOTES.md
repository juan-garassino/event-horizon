# BAUHAUS LIGHT, r06, opus: STAR AND HOLE

**One glance:** light spreads from the heart of a star. The red part drains into the hole, the blue part is flung round
it and flares up where it lands, and the black line between them closes into a ring.

Built on r05 (`rounds/r05/opus/piece.py`). M = 1, 10 mm per M, hole at the origin, same sheet window.

## Owner's review
- **"great direction but some things makes no sense"**: kept the direction: source low left, red and blue fan, critical ray as
  the hinge, light going on inside the hole, everything on the diagonal. Rethought the two boxed elements.
- **Box x229-287 y18-162 mm, "paralle?" (the grey arc screen)**: removed, with its nested lines and the thin r = 8 circle.
  In its place is a **flame of blue light**. It stands on the circle r = 6M, where the blue rays land. Each stroke points
  straight away from the hole, and its length is how bright the light is there. Where the rays land close together the flame is tall;
  where they are spread thin it is low. The strokes fan out, so they are not parallel.
- **Box x4-93 y113-201 mm, "this is offesets?" (the lamp)**: removed: the quarter disc of nested arcs, both shutters and
  their spiral fills. In its place is a **whole star**, twice the hole's radius. It is filled only with its own light, running straight out
  from a white core. The red and blue fan starts at the core too, so you see which slice of the starlight goes where.
- **r04 rejected**: nothing from it returns.

## Standing notes
- **"what are the other bodies?"** There are two bodies, a star and a hole, and no loose discs.
- **Trims:** star and hole are whole discs. The flame rises from nothing at the ray that only grazes the circle, and its tail goes
  behind the red beam: the last strokes end on the lowest red ray. No line meets the frame.
- **Offsets, parallels, zigzags:** no nested outlines and no hatch. The one deliberate parallel set is the critical ray, three
  strokes thick, to give it weight.
- **Lone thin lines:** the r = 8 circle is gone and the 3M circle is now three strokes, the critical ray itself.

## Also fixed from the r05 critique
- **Hole:** every stroke now starts on the horizon and none restarts inside. Gaps are equal at the horizon, and strokes drop out by
  halves towards the centre, so the patches are gone.
- **Critical ray:** no 5-3-1 thinning. After one lap the strokes run back into the band's own inner edge.
- **Shutters, spiral fills, gap in the circle:** gone.

## Proportions and balance
Radii: hole 2, ring 3, star 4, landing circle 6; the flame is 3 high at its peak. The large pale star low left is balanced by the
flame high right; the hole, smaller and darkest, sits between them. The quiet zones are top left and bottom right.

## Declared liberties
- The flame shows brightness in the drawn plane (light per length of circle), for light passing above the hole only. Light passing
  below is not drawn. Its height scale is chosen.
- The flame has no outline: its edges are the ends of its strokes. An outline would have broken the crowding limit.
- The tail continues past the last drawn blue ray. That light passes too close to the critical ray to draw separately.
- The star's size, core and inner shell are drawing choices (the ray count doubles at the shell), and its mass is ignored.
- Only the middle critical stroke is the exact geodesic. Hole strokes stop 0.44 mm from a neighbour: tone, not physics.
- Rays from above and below would cross behind the centre; those from above stop at the lowest red ray, the S-shaped seam.
- r and phi are used as flat polar coordinates.

## Checks (`drafts/check.py`)
- Landing points of 5 blue rays match a separate quadrature to 4e-7 rad; flame heights match to 0.2 %; a red ray's
  landing angle to 3e-13.
- **Gate PASS:** crowded_share 0.028 (limit 0.03), hotspot 49 mm (limit 55), 879 strokes, 3 pens, ink 23.3 m.

## Drafts
v1 first star and flame; the tail ran all the way round. v2 coloured slice inside the star, flame outlined, over the crowding limit.
v3 outline removed, tail still crossing the beam. v4 tail behind the beam, hole refilled. The final trims the tail exactly on
the ray and tightens the hole. That is four revisions, one more than asked.

## Remaining weaknesses
- The S-shaped seam and a ring of stroke ends are still visible in the hole up close.
- The ring at 3M thickens slightly where the strokes merge (right side and lower left).
- Crowding is close to the limit.
