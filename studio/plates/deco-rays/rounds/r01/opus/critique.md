# Critique: deco-rays r01 / opus

Judged cold from `render.png`, the brief and `stats.json`. Coordinates are px in the 2296 x 1623 preview; multiply by 1.17 for the full PNG.
Distances in M are read off the image, assuming the black disc is the horizon (r = 2M, 157 px radius). The black circle then falls at 6M.

## Art: 6.8 average
| Dimension | Score | Why |
|---|---|---|
| Hierarchy | 8 | The black disc in its red drop wins at 3 m; the ziggurat is second, the small body third. |
| Grid and alignment | 8 | Shared axis, even margins, steps cleanly mirrored. |
| Tension and asymmetry | 6 | Symmetry is allowed by the canon. The small body and the ray band it blocks are the only break, and they are timid. |
| Negative space | 6 | The outer corners are quiet, but inside the frame the empty wedges are all of similar weight. |
| Craft for pen | 6 | Gold tone is a loose meander: round hairpins float off the band edges and read as worms, not engraved deco tone. |
| Concept legibility | 7 | A sunburst that bends is clear at once; what happens behind the hole is not. |
| Depth | 7 | The disc and the small body occlude well; the 6M circle runs flat over everything. |
| Completeness and cuts | 5 | Rays are cut on the symmetry axis above the hole; the meanders stop as stubs near the source. |
| Mass and surprise | 8 | Real weight, and the gold ogive is a memorable shape. |

## Science: 7.0 average
- Truth 7: the bending is plausible, and red (captured) against gold (escaping) is a true, useful split.
- Encoding fidelity 6: the outermost red pair stops at (1148, 510), about 2.7M from the centre, without reaching the horizon. The gold edge stops at (1148, 473), about 3.1M, just where it should swing on around the hole. Both ends are the mirror axis, not physics.
- Insight legibility 8: capture against escape lands without a caption.

## Hand-composed or computed?
Hand-composed in the Art Deco canon, for the most part. A few big placed elements (ziggurat, half-sun, disc, small body) carry the sheet, and the geodesics serve as the sunburst itself. It slips back to computed plot in the uniform meander fill and in the thin 6M circle, which looks like a diagram overlay. It is also less daring than the reference, whose bare central bar and off-centre circle are decisions no solver would make.

## Biggest weakness
The rays are cut on the mirror axis above the hole, at (1148, 510) and (1148, 473). The most dramatic part of the physics, light wrapping behind the hole and crossing, is replaced by a kink and a seam.

## Mandatory changes
1. **Finish the rays behind the hole, (1148, 165) to (1148, 562).** Carry the outermost red pair across the axis until it lands on the disc. Carry the gold edge rays across the axis to the frame, with a declared over/under where they cross, so the ogive becomes a woven crossing.
2. **Replace the gold meander in every band.** Use strokes that meet both band edges exactly, or long lines parallel to the rays, with a geometric spacing ramp from dense at the source to open at the frame. End each fill on one common arc around the half-sun, removing the stubs near (950, 1480), (965, 1415) and their mirrors.
3. **Commit to the small body and its orbit.** Enlarge the body at (1600, 860) to about twice its diameter and keep the blocked band above it fully empty up to the step at (1730, 414), as a clear shadow. Break the 6M circle wherever it crosses a gold band or the red fan, so it passes behind and stops reading as an overlay.
