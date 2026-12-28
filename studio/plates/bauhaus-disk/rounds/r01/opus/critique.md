# Critique: bauhaus-disk r01 / opus

Judged from render.png, before reading piece.py or NOTES.md. Positions are in px on a 2296 x 1623 view of the
render (multiply by 1.17 for the full-size PNG).

**In one line:** a real poster built on one strong diagonal, but the black bar outweighs the black hole and hides
the front of the disk.

## Does it read as hand-composed?
Yes, mostly. It speaks the reference's language: a ring family cut by a bar, concentric-line discs, one large thin
circle, three pens. It does not copy the layout. The decisions look made by a person:
- The bar is as wide as the shadow's radius, and its upper edge passes through the shadow's centre.
- The fill swaps from white to black on the vertical axis at x=1264.
- Both small discs sit on that axis, and the lower-right dome is tangent to the large circle.

The curves belong to the composition; they are not a plot with ornaments on top. Two places slip back towards a
computed figure: the lower-right dome, which looks like an inset key, and the two blue lines that stop at an
undrawn plot limit on the right. It is also colder than the reference, which has broken arcs, small overlaps and
lettering. Here every relation is exact and nothing is playful.

## Art: 7.8
| Dimension | Score | Why |
|---|---|---|
| Hierarchy | 7 | The black bar reads first, the shadow second |
| Grid and alignment | 9 | Axis, diagonal, tangency and right margin all agree |
| Tension and asymmetry | 9 | The 30 degree cut drives the whole sheet |
| Negative space | 8 | The white half of the bar is a shaped void; the upper left is quiet |
| Craft for pen | 8 | Clean, even tone; gate PASS |
| Concept legibility | 7 | The arch over the shadow lands; the disk never closes in front |
| Depth | 7 | The bar occludes well, but its flat tone has no near or far |
| Completeness and cuts | 7 | Cuts on the bar are exact; two on the right have no edge |
| Mass and surprise | 8 | Real weight, and a view not seen in a textbook |

## Science: 7.0
| Dimension | Score | Why |
|---|---|---|
| Truth | 8 | Taking the shadow radius as 5.196M, the inner direct arc peaks near 6.7M and the red line hugs the shadow, as expected at high inclination. Checked by eye and ratio, not recomputed |
| Encoding fidelity | 7 | Blue for direct and red for ghost is clear. The large circle (about 14.8M) and the small discs have no evident physical meaning |
| Insight legibility | 6 | The bar covers the near side of the disk, so a viewer sees a hill over a dome, not one flat disk bent over the hole |

## Biggest weakness
The solid bar (x 1264-2180) is the heaviest thing on the sheet. Its line pitch nearly matches the shadow's, so the
two fuse into one black shape around (1350, 780) and the hole stops being the subject. The same bar hides the near
side of the disk, which is the part that would explain the image.

## Three mandatory changes
1. **Make the shadow the darkest form.** Keep the bar's outline, but grade its hatch across the width: about 1.5x
   the present pitch at the upper edge (1264, 843 to 2180, 315), opening to about 3x at the lower edge (1264, 1075
   to 2180, 547). Leave the shadow's pitch as it is.
2. **Close the disk through the white half of the bar.** Continue three blue isoradials (innermost, one middle,
   outermost) from their cuts on the upper-left edge, between (227, 1440) and (1032, 976), along their true near-side
   paths. End them exactly on the black fill's vertical edge at x=1264. Leave the rest of the white half empty.
3. **Fix the right side.** Give the two blue lines that stop in mid-air at (2180, 197) and (2180, 238) a real edge:
   extend the bar's vertical end line up from (2180, 315) to (2180, 197). Then remove the inset-key look of the
   dome at (1948, 1267): drop its middle arc (radius 116) and its baseline, and keep the hatched core and the outer
   arc tangent to the large circle.
