# BAUHAUS RADII, r04, opus: "the same hole, twice"

One scale: 10 mm = 1 M. Sheet 26.7 x 18 M, origin at the lower left of the drawn field. No title.
Built on r03 (owner: thumbs up). The left disc is now visibly the same hole: the same dark 2M disc sits in its middle,
and the light that is aimed at it comes out from behind it and falls into the hole on the right.

| element | where (M) | what it means |
|---|---|---|
| hole | centre (18.7, 8.0), radius 2, rings 0.52 mm apart | the horizon |
| shadow | centre (5.357, 8.0), radius 3 sqrt 3 = 5.196, rings 0.74 mm apart; core of radius 2 identical to the hole | the hole as wide as it looks from far away; everything aimed at this disc is lost |
| blue ring round it | radius 5.357, touching the left frame | light on this ring is sent straight back |
| six captured rays | b = 3 sqrt 3 k / 6, k = 0 to 5 | pass behind the shadow disc and end on the horizon; k = 0 is the axis joining both centres |
| the pair | b = 5.196 and 5.357 | one ray stays, the other turns 180 degrees and leaves at y = 2.6 |
| photon sphere | radius 3 | not a separate circle: it is the last turn of the critical ray |
| blue band | 16 rays, b = 5.84 to 8.25 | light that is only bent; the lower ones land on the disk |
| red mass | r = 6 to 8, from the mast up to a light ray | circular orbits; spacing grows as r^1.5, so tighter means faster orbit (0.52 to 0.79 mm) |
| red circle | radius 6 | last stable orbit |
| black dot and red path | (24.38, 6.06), on the 6M circle; path to the horizon, 270 degrees | one body leaving the last stable orbit, and its fall |
| mast | x = 18.2 to 19.2, exactly 1 M wide, open round the photon sphere | the occluder, and the unit of length |
| four steps | right ends on x = 18.7, lengths 2, 3, 5.2, 6 | the radii; the 2, 3 and 6 tips are plumb below the left edge of their circles |

## Owner's notes
- r02 "what the other bodies?": the big left disc now carries the hole's own disc and is tied to it by light.
  The small dot has been removed. The one remaining dot sits on the 6M orbit, and the red path starts from it.
- r01 down, r02 and r03 up. No r03 feedback text and no marks.json in any round, so there are no boxes to answer.
- **No parallel hatch, no zigzag:** mast and steps are nested outlines; the mast's inner ends are arcs of the photon sphere.
- **No trims:** the shadow is whole (it was cropped by the frame). The red mass fits the sheet: its rim touches the bottom
  frame and nearly the right one, instead of being cut. Its upper edge is a light ray. Light still runs off the frame left and right.
- **Balance:** pale shadow at left against small dark hole, mast and red at right; white top left and top right against white bottom left.
- **Proportions:** 2 : 3 : 3 sqrt 3 : 6 : 8. The gap between shadow and 6M circle is 2.15 M, close to one horizon radius.
  The mast stands at 0.70 of the width.

## The critic's three mandates
1. **Red edge as a body:** done. The whole mass is dense from 6M outward. I did not add a separate rim: spacing by orbital
   speed is naturally tightest at 6M, so one rule does it. This replaces the flux spacing of r03, which was empty at 6M.
2. **Plunge joined to the ISCO:** done, but it starts at the orbiting body, not at the lower left, so there is one body and one story.
3. **Masses separated, critical ray alone:** partly. Hole tighter and shadow opened (0.60 to 0.74 mm). Rays 2 and 3 are gone.
   I kept ray 1, the returned ray: beside the critical ray it shows that 1.6 mm of aim decides between staying and going back.

## Declared simplifications
- Only the upper half of the beam is drawn. Captured rays are drawn 5.4 times farther apart than the band.
- The stub of a captured ray left of the shadow is dropped when shorter than 1 M.
- The shadow disc hides the captured rays that pass behind it, but it is an apparent size, not an object in space.
- The body gets a small inward push, else the fall would wind for ever: it leaves 6M about 10 degrees off the tangent
  (L^2 = 12, E^2 = 0.900 against 8/9 on the orbit).
- The disk's rim at 8M is chosen to fit the sheet; real disks go on. It is drawn from the mast to ray 12 only, and rays stop on it.
- The mast opens at 3.1M, 1 mm outside the photon sphere. The 5.196 step is drawn 5.2 long. Dot size is not to scale.

## Checks
- Returned ray: total turn / 2 pi = 1 to 3e-14 in the ODE. Critical ray ends 2e-5 M from r = 3.
- Ray 12: closest approach 5.76M; leaves 6M at +35.4 and 8M at -3.1 degrees.
- Plunge runs from r = 6.0 to 2.0.

## Gate
PASS: 3 pens (blue light, red matter, black geometry), 321 strokes, 28.7 m ink, 6.5 m travel, crowded_share 0.011,
hotspot 55 mm (exactly at the limit, at the top of the mast).

## Drafts
- v1: new composition; mast and steps had chipped corners, the red dot had a ragged halo. Hotspot 59, failed.
- v2: exact corners, black dot; the plunge ran along a blue ray, the mast had a white slit. Hotspot 56, failed.
- v3: even mast, six captured rays, plunge clear. Hotspot 56, failed by 1.
- final: mast opening moved 0.5 mm off the photon sphere, a little more air round the dot.
