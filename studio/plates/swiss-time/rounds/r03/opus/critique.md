# Critique: swiss-time r03 opus

Positions are in a 2296 x 1623 px view of render.png (multiply by 1.17 for native pixels).

**One line:** One big dial, one red curve bending into a red disc: the slowing lands at a glance, but the red band frays where it should fuse with the horizon.

## Art: 7.8
| Dimension | Score | Why |
|---|---|---|
| Hierarchy | 9 | Dial, then the red curve and disc, then the small clock. |
| Grid and alignment | 8 | Both dials share a baseline (y 1507); the small dial's diameter equals the horizon disc's. |
| Tension and asymmetry | 8 | Heavy right, light left; the open wedge breaks the dial's symmetry. |
| Negative space | 8 | The wedge is a real shape. The upper left is generous but inactive. |
| Craft for pen | 8 | Even tone, no crowding; clearances at the red band are inconsistent. |
| Concept legibility | 8 | A clock hand that lags inward reads without type. The hairline scale arcs lean towards diagram. |
| Depth | 7 | Declared flat; the tone thins towards the hole. |
| Completeness and cuts | 6 | Staggered red ends at the horizon, open band ends, clipped slivers along the curve. |
| Mass and surprise | 8 | Real weight, and the curved hand is a memorable form. |

## Science: 8.3
- Truth 9. Measured from the pixels with the horizon at r = 2M and the rim at 8M: the curve meets the rim about 48 degrees short of a full turn; 360 x sqrt(1 - 2/8) = 312 degrees, also 48 short. The inner end heads back to zero at the horizon, as it should.
- Encoding fidelity 8. The ring pitch widens inward roughly as 1/(1 - 2M/r), not as the clock factor sqrt(1 - 2M/r). That is a legitimate quantity (equal light-travel steps), but it is a second, undeclared scale beside the hand. The band is also wide enough to blur the reading by roughly 10 degrees near r = 3M, where it runs almost along the ring.
- Insight legibility 8. "Closer in, less time has passed" lands. The small dial works as the far clock's full turn.

## Hand-composed or computed plot?
Hand-composed, in a stricter Swiss dialect of the reference. Few large placed elements, a shaped void, two weights of tone, and the exact physics is itself the main form instead of decoration on it. What still reads as computed: the uniform 30-degree spokes cutting every ring, the ticked hairline arcs, and the red strand ends that stop wherever a formula stopped them.

## Against r02
Better: one continuous curve replaces five separate red end-bars and frame-cropped ring fragments, so the idea is now a single gesture.

## Biggest weakness
The climax is unresolved. On the right of the disc, from about (1627, 705) to (1647, 885), the five red strands stop one by one in a stepped fray with white slivers between them and the disc. The most important boundary on the sheet looks like a clipping artefact.

## Mandatory changes
1. **Fuse the band with the horizon, (1627, 705) to (1647, 885).** Make each strand run tangentially into a disc ring and continue as that ring, so hand and disc are one wound line. No free red ends and no white slivers there.
2. **Make one clean edge along the outside of the curve, (965, 350) to (1510, 1045).** Hold one constant clearance between black and red on both sides: today the void arcs touch the red at (1020, 574), (1140, 862) and (1312, 1006) but stand off at (977, 334). Remove or merge the tiny slivers around (985, 510), (1070, 795) and (1160-1330, 920-1050), and close the band's open top at (973, 346) on the rim arc.
3. **Take the diagram out of the void, (1140-1470, 115-1005).** Remove the nine short ticks and the hairline arcs at r = 3M and 4M; keep the rim arc and at most the 6M arc, so the wedge is a pure white shape against the black.
