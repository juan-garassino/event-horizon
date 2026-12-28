# watershed r06 / opus-b

Two flashes go off a hair apart, just outside the horizon (r = 2.035, black) and just inside it (r = 1.985, red).
The page is space seen from 63 degrees above; up the page is also time. Positions are mm from the top left of the A4 sheet.

## The anchor changed, on purpose
The task named r05/opus-b as anchor and said r05 had no votes. The owner has voted since: both r05 candidates are DOWN, and r05/opus-b
carries the note "werid". Both had drawn the red as rays and the black with rows of forks. The upvoted r04/opus-b drafts/v1 has red nested fronts.
So this plate goes back to v1.

- Kept from v1: view, scale and crop, black sheets, black lip in front of the red, white void open to the top left, red as nested wavefronts.
- Kept from r05: `light.py` and `ripples.py` (copied unchanged), and the flash radius of the black.
- Changed: red flash nearer the horizon (1.985), so it lives 16.37 M and its body is taller (top at y = 81, v1: 92); red fronts about 1 mm apart;
  all joins and line ends redrawn.

## What is inside the hole, and why it is true
- Red: wavefronts of light aimed from inside the horizon, tick after tick. They never get above r = 1.985 and shrink onto r = 0. The small eye at
  (110, 101) is the last light arriving there. The seam below it is the edge of the near side; at its top it is r = 0 itself.
- White: no drawn light is there. r = 2 always lies between red and black. The white is wider than the horizon: its black edge is the last
  light that escapes, which lingers near r = 3. The tight place is the foot at (183, 163), where red and black leave side by side.

## Owner notes
- "siii! this BUT BEEEETTER and we are at 90%": same picture as v1, 38.2 m of ink, no dashes on the red, no loose starts in the black.
- "werid" (r05/opus-b): red rays, the closed oval and the fork arcs are gone.
- "this is better, but can get better" (r03/fable): its nested red fronts closing on an eye are here again.
- "full representations please and cut the lines with intention": see cut policy.
- "horizon is too sharp of a cut", "what's inside?", "what's outside?": no disc; red fronts inside; black runs to the frame on all four sides,
  and the bare top left is the void leaving the sheet.
- Line B, inner family with as much body: partly. Red is larger and denser than in v1, but it is 8.1 m of ink against 29.8 m of black.

## Critic mandates (r05/opus-b)
1. "Black field: dissolve the three arcs ... Stagger where new rays enter ... leave its neighbour along a long tangent (20 mm or more) ... no join on
   the void's rim itself." Arcs gone; lines enter one at a time in golden-ratio order. Partly: the tangent is 7.5 mm, not 20, because longer ones
   stack ink. No line joins the rim line itself.
2. "Black lamp: one point ... Remove the bare needle." The needle is gone. The lamp is not shown: in the v1 layout the black lip hides it.
3. "Red body: make the seam the clear end ... Even out the patches." One continuous seam, fronts land on it, tone darkens evenly to the edge.
   The critic wrote this for red rays; the owner's vote put fronts back.

From r05/opus-a: the v1 view, and the red leaving the rim beside the black.

## Pens
- Black: rays of the outer flash that escape.
- Red: fronts of the inner flash, which all end at r = 0, with the outline and seam of that body.

## Declared drawing choices
- The two families are different kinds of line: black are paths, red are fronts.
- Only the escaping part of the outer flash is drawn, 1.30 degrees either side of straight out for the falling lamp. The rest falls in and is left out.
- Black lines are rays slid sideways to keep an even pitch, by up to 1.7 line spacings (before the joins). Pitch is a drawing rule, not brightness.
- Where a line would come closer than about half a millimetre to another, it runs into it. Light does not fork.
- The red outline is a drawn line. This only partly meets "never outlined".

## Cut policy
Lines end at the frame, at r = 0 or the seam, on the red outline, behind the black lip or the red body, or in a neighbouring line.
`drafts/ends.py` finds 2 of 802 inner ends more than 0.35 mm from other ink: black (185.4, 162.2) 0.53 mm, red (97.4, 138.6) 0.43 mm.

## Checks (`check.py`, output in `drafts/check.txt`)
Fronts against the older solver: 4e-9 M. Red life 16.3664 against 16.3665 by quadrature. Largest red r 1.985, smallest black r 2.035.

## Gate: FAIL, narrowly
crowded share 3.3 % (limit 3 %), hotspot 54 mm (limit 55, no room left), 633 strokes, 38.2 m of ink, 2 pens, pen-up travel 2.9 m.
The excess is split between the black joins and the red seam. The three allowed re-renders were used. Next step, untested: raise `hide0` from 0.19
to about 0.23 and `hr` from 0.2 to about 0.24 in `piece.py`, so joins start slightly later.

## Honest self-score
Hierarchy 9, tension 9, negative space 9, pen craft 7, depth 8, legibility 7, cuts 8, mass 9. Truth 8, encoding 7, insight 7.
Weakest: small elbows remain in the black joins at lower left (20-70, 140-190), and that the white holds the horizon still needs the title.

## Drafts
`v1` to `v4` (.png and .py; v4 is the final), `v4_*.png` full-size details, `red_tests.png` (red settings compared offline), `crowd.py` (where ink stacks).
