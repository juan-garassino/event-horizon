# Critique: arcs-orbits r01 / opus

Judged cold from `render.png` with the brief, the canon and `stats.json`. Positions are pixels in the 2296 x 1623 view of the PNG.

**Art 8.0. Science 8.3. Not a pass yet:** insight legibility is below 8.

| Art | Score | Why |
|---|---|---|
| Hierarchy | 8 | The rust crescent and teal fan carry the sheet at 3 m; the hole itself comes third. |
| Grid and alignment | 8 | Everything hangs from one centre and one horizontal ruler. The title sits on no shared axis. |
| Tension and asymmetry | 9 | Low-left hub, fan thrown to the right frame, decisive crop. |
| Negative space | 8 | The empty dial and the lower right are both shaped. |
| Craft for pen | 8 | Tone comes from line pitch. Hatch ends go ragged where arcs meet the band edge at a shallow angle. |
| Concept legibility | 7 | "Inner goes round further" lands. What the rust band is does not. |
| Depth | 7 | Halos lift the bodies; the rest is declared flat. |
| Completeness | 8 | Lines end at the frame, a body or a band edge. |
| Mass and surprise | 9 | The crescent is a form I have not seen in a textbook. |

| Science | Score | Why |
|---|---|---|
| Truth | 9.5 | See the measurements below. |
| Encoding fidelity | 9 | Radius is linear throughout and the ruler blocks are 2M each. |
| Insight legibility | 6.5 | No radius, no lap fraction, no key to the band. |

## Measured from the picture
- The hole's radius is 110 px for 2M, so 55 px per M. The dial falls at 6.0M, the light ring at about 3M.
- The bodies sit at about 6, 9.5, 15.1 and 24M and have swept 360, 180, 90 and 45 degrees. That matches r^(-3/2) for one lap at 6M.
- The light marker near (768, 1239) agrees with 2.83 laps in the same time.
- The band's inner edge fits the sweep multiplied by sqrt(1 - 3/r), so I read the band as the orbiting clock's lag. This is my inference; nothing on the sheet says it.

## Hand-composed or computed?
Hand-composed, with a reservation. Few big parts, a bold crop and an off-centre hub show someone placing things, and the physics makes the main shape instead of being decorated. It is stiffer than the reference: every part obeys one centre, where the reference sets a large offset ring and free wedges against its field. The 24-tick dial and block ruler lean towards an instrument face.

It is only partly in the RADIAL DATA-VIZ canon. The concentric, evenly pitched arcs, airy centre and muted pens are right. The scale labels and legend, which that canon calls mandatory, are missing.

## Biggest weakness
The data cannot be decoded. The rust band is the loudest and most original form on the sheet, and a stranger cannot tell what it measures.

## Mandatory changes
1. **Label the scale.** Set small stroke-font radii (6, 9.5, 15, 24 M) just under the ruler, at about y 1150, beside x = 1021, 1216, 1525 and 2015. Put the lap fractions 1, 1/2, 1/4, 1/8 beside the bodies at (1021, 1093), (164, 1093), (690, 258) and (1627, 155). Break lines around the text.
2. **Key the rust band and clean its edge.** Replace the floating title at (1760, 1440) with one left-aligned block between the two lower arcs, starting near x = 1600, y = 1300: a larger ONE LAP, then one short line each for teal, rust and black, each with a small line swatch. Along the band from (230, 1050) to (600, 1410) and at its tail near (1000, 1230), drop hatch slivers too short to read as strokes so the edge is crisp.
3. **Make the hole the darkest mass.** The disc at (690, 1093) has much the same line tone as the four small bodies. Tighten its ring pitch to the closest the pen allows, open the pitch of the bodies, and keep its radius at 2M.
