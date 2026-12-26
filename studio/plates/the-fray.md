# The Fray — One rope of fates, split by a hair.

**Essence:** Matter that falls from rest at infinity with angular momentum L = 4M meets a knife edge at r = 4M: it can circle there for ever. Worldlines released together with a hair more or a hair less than L = 4 whirl together round the hole as one rope, then part: the ones with more are thrown back out, the ones with less cross the horizon and end at the singularity. Each tenfold smaller difference buys only half a turn more before the split.

## The true thing

The phenomenon, in five lines:
1. A grain at rest far away (energy E = 1) with angular momentum L obeys r'^2 = 2/r - L^2/r^2 + 2L^2/r^3 (prime = per proper time). At L = 4 this is (2/r)(1 - 4/r)^2: the grain winds onto the circle r = 4 and never leaves. That circle is unstable.
2. L = 4 + dL with dL > 0: the grain turns round just outside r = 4 and escapes to infinity. dL < 0: it slides through r = 4, crosses the horizon r = 2 without any event, and reaches r = 0 in finite time.
3. Near the circle a difference grows by e^(phi/sqrt 2), a factor 85.02 per turn. So the number of whirls grows by sqrt 2 ln 10 / (2 pi) = 0.518 turn for every factor 10 in |dL|: fates that differ in the sixth decimal part only 2.6 turns later than fates that differ in the first.
4. Height on the sheet is Painleve-Gullstrand time T, the clock of observers who fall straight in from rest. It is regular at the horizon, so a worldline can be drawn through r = 2 to r = 0. One turn at r = 4 takes 16 pi = 50.27 M of T (8 pi of the grain's own time).
5. In this picture the horizon is the cylinder r = 2 standing through time and the singularity is its axis, a line: an end in time for whoever reaches it, not a place in the middle of a room.

Equations (M = 1, plane theta = pi/2, prime = d/dtau):
- r'' = -1/r^2 + L^2/r^3 - 3L^2/r^4, phi' = L/r^2, start r' = -sqrt(2/r - L^2/r^2 + 2L^2/r^3).
- With s = sqrt(2/r): going out (r' > 0, r > 2) T' = (1 + s r')/(1 - 2/r); going in (r' <= 0, any r) T' = (1 + s^2 (1 + L^2/r^2))/(1 - s r').
- Closed forms at dL = 0 (u = 1/r): outside u = (1/4) tanh^2((phi0 - phi)/(2 sqrt 2)), inside u = (1/4) coth^2((phi0 - phi)/(2 sqrt 2)). On the circle T = 8 phi.
- Closest approach for dL > 0: r = 4/(1 - sqrt(1 - 16/L^2)): 5.125 for dL = 0.1, 4.304, 4.092, 4.029, 4.009, 4.003 for 1e-2 ... 1e-6.
- Last stretch of a plunge: from small r, phi gains sqrt(2r) and T gains (sqrt 2 / 3) r^1.5. A plunger turns 2.3 rad between r = 3.5 and the horizon and 2.5 rad more inside it.

Where each quantity comes from:
- ALL NEW, in `studio/plates/the-fray/data/physics.py` (nothing in `eventHorizon/physics` covers massive particles; no `Lens`, no tables). `strand(dL, r0, r_out)` integrates one worldline from the event (r0, phi = 0, T = 0) until it is back at r_out or at r = 0, and returns evenly spaced samples `.r .phi .T .tau`, `.fate` ("escape" or "plunge"), `.turns`, `.xyz(k, T0, phi0)`. `ladder(n, lo, hi)` gives log-spaced |dL|, largest first. `hair(r, r0)` is the dL = 0 worldline (phi closed form, T by quadrature). Also `rdot2`, `turning_radius`, `rain_rate`, `u_escape`, `u_plunge`, constants `PER_WHIRL`, `TURNS_PER_DECADE`, `T_PER_WHIRL`.
- `check()` (run `OMP_NUM_THREADS=1 uv run python studio/plates/the-fray/data/physics.py`, 3 s, passes) asserts: both forms of r'^2 and the L = 4 factorisation; the circular orbit at r = 4; the two forms of T' agree outside the horizon; T' = 1 for radial rain; both closed forms satisfy (du/dphi)^2 = 2u(u - 1/4)^2; a dL = 1e-9 strand follows the closed form and `hair` on the way in (phi to 4e-8, T to 4e-7); a strand started at r = 3.9 follows the coth form to 1e-7; turning radii; energy conservation; T against Schwarzschild t integrated separately and mapped with T - t = 2 sqrt(2r) + 2 ln((sqrt r - sqrt 2)/(sqrt r + sqrt 2)); plungers monotone in r and T, smooth through r = 2, ending at r = 0; 0.518 turn per decade for both fates; the dL = 1e-6 strand converged in tolerance.

May be simplified: draw only some decades of dL; choose the common start radius r0 (it must be off the sheet); pick the camera and the turn of the whole figure about the axis; compress time against space by one constant factor (a light ray then looks nearly flat: that is a unit choice); give each strand its own release time or start azimuth (both are exact symmetries, see the directions).

It becomes a lie if: time is stretched unevenly, or the whirl radius is moved off r = 4 (it is twice the column radius, never touching it); strands are spread apart radially or by anything that is not a shift in T or a turn in phi; the dL ladder is not one uniform law in log |dL| with equal counts on both signs; a red strand stops, kinks or is marked at the column wall as if the horizon were a surface it hits; the axis is drawn as a dot or a ball; an escaper is made to spiral out for several turns (it leaves in under half a turn); the number of whirls is exaggerated.

Commonly wrong:
- "The innermost stable orbit is the edge." The stable limit is r = 6; matter falling from far away meets its knife edge at r = 4, and light at r = 3. None of them is the horizon.
- "Things fall in spiralling many times inside the horizon." No: about 0.4 turn inside, whatever dL.
- "The horizon stops the worldline" (true only in Schwarzschild time, which is why rain time is used here).
- "Chaos means a tangle." This is the cleanest form of sensitivity: exponential, with a known rate, and a sharp sorted outcome. The order of leaving is exactly the order of |dL|.

## One glance

One heavy two-coloured rope winds round a dark column and comes apart as it climbs: its black half peels off and is flung across the sheet, its red half turns inward through the column and dies on its axis.

## Direction A

"Column and Coil". Canon: BAUHAUS (one bar, one coil, one accent colour, asymmetric). Time runs up.

- Masses and void. The column, the horizon through time, is a hatched bar 30 mm wide from bottom frame to top frame, axis 95 to 105 mm from the left frame edge. The rope, a band 20 to 26 mm wide, enters cropped by the right frame in the lower half, crosses in front of the column, passes behind it, and makes about one whole turn before it starts to shed. The fray fills the upper half: black arcs sweep away to the right and top frames (a few short ones to the left frame), red spirals close inside the column. The whole lower left quarter and the lower right corner under the rope stay bare.
- Viewpoint. `forms.Camera(azim=0, elev=20 to 28)`, orthographic. Turn the figure with `phi0` (110 to 130 degrees with r0 = 60 puts the entry at the right frame).
- Position. x, y of the orbital plane at 7 to 8 mm per M; height = T at 0.75 to 0.8 mm per M on the page (world z scale = that divided by cos elev). Pitch of the coil on the page: 38 to 40 mm per turn; coil 60 mm wide.
- The rope is a stream. Strand number i (0 at the bottom) is released i x dT later than strand 0, dT = gap / (page mm per M of T), gap 0.5 to 0.6 mm. Order from the bottom up: escapers from the largest dL to the smallest, then plungers from the smallest |dL| to the largest. So the band is black below and red above, the boundary between the colours is the undecided worldline itself, black sheds from the bottom edge and red from the top edge, and the rope narrows toward that boundary. This order is the design: do not interleave the colours.
- The hair. Draw the dL = 0 worldline as one black line on the colour boundary: `hair()` down to r = 4.002, then the helix r = 4, T = 8 phi, on up to the top frame. After the last pair has left it is all that remains of the rope, coiling up the column alone.
- Column. The far half of the cylinder only (we look into an open half pipe), hatched with rings T = const at 1.0 mm on the page: half ellipses bowing upward. It is opaque: rope behind it is hidden; rope in front of it and red strands inside it are drawn over the hatch. The red strands end on the axis, each at its own height.
- Density. Rope 0.5 to 0.6 mm between strands (the darkest tone on the sheet, a solid band at 3 m). Column 1.0 mm (mid tone). Fan: single lines opening from 0.6 mm to centimetres.
- Count. 22 to 26 pairs, dL from 1e-1 down to 1e-4 (three decades: 1.6 turns of shedding). Target 22 to 30 m of ink: rope and fan about 9 m black, 7 m red, column 4 to 6 m, plus whatever tone is added to the fan (see build notes).

## Direction B

"The Line of Time". Canon: SWISS (one huge horizontal element, radical white, two pens, strict edges). Time runs left to right, like a sentence.

- Masses and void. The column lies down: a hatched bar 24 to 28 mm high from left frame to right frame, its axis 58 to 66 mm above the bottom frame. The rope rises from the bottom frame at the left third, climbs over the bar and winds along it to the right as a row of two or three steep black and red bands. The fan opens to the upper right and is cropped by the top and right frames; a smaller part leaves through the bottom frame. The upper left, about a third of the sheet, is empty and stays empty.
- Viewpoint. Put time on world x: world = (k (T - T_left), S x, S y), `forms.Camera(azim=-90, elev=25 to 32)`. The camera then looks across the bar from slightly above.
- Position. 0.85 to 0.95 mm per M of T along the sheet (pitch 43 to 48 mm per turn, more room than A, so more strands), 6 mm per M across.
- The rope is the same stream as in A, with the same order (black on the early side, red on the late side, the boundary between them the undecided line), release offset along the sheet. 28 to 32 pairs, dL from 1e-1 down to 1e-5 (four decades: 2.1 turns of shedding, so the fray is a rhythm of four or five bursts along the bar rather than one).
- Column. From this side every ring T = const is seen edge on, so rings cannot show the roundness. Hatch the far half with generators instead: straight lines along the bar at equal steps of angle round the cylinder (they bunch toward the two limbs and shade it round); leave out any generator closer than 0.5 mm on the page to its neighbour. Each generator is true: it is the worldline of a light ray that hovers on the horizon. Then the red strands inside read as loops closing on the axis.
- No hair in B: the bar itself is the long line.
- Density as in A. Target 20 to 28 m: strands about 12 to 14 m, bar 4 to 5 m at 1 mm mean spacing (generators run the full 267 mm, so about 18 of them), plus fan tone.

A and B differ in canon, in the direction of time, in how the horizon is hatched (moments in A, light rays in B), and in rhythm (one burst in A, a row of bursts in B).

## Cut policy

- A strand begins at the page frame (its start event is off the sheet) and ends only at the page frame (escapers) or on the axis r = 0 (plungers). Never at the column wall.
- Declared occlusions, the only other places a line may break: (1) behind the column's far wall; (2) behind the rope where the rope is a closed band (strands no more than 0.8 mm apart); (3) at a limb of the coil, where the band is seen edge on and folds over itself, the part behind is hidden.
- Single strands that have left the rope do NOT hide each other and do not hide the column hatch: where two of them cross, both run through. The prototype cut them and it reads as chopped dashes.
- Column hatch lines end at the page frame, at the limb of the column (rings in A), or behind the rope band.
- `finish(..., spacing=0)`. No automatic lifting. No pieces shorter than 3 mm anywhere: remove the cause, not the piece.

## Pens

- Black: worldlines that escape (and the hair in A), and the horizon column.
- Red: worldlines that end at the singularity. A strand is one pen from frame to end; red is half the rope, not a late accent.
- No third pen.

## Type

None.

## Forbidden

- Axes, ticks, a labelled r = 4 circle, arrowheads, an effective-potential curve, a legend, any text.
- A top view of orbits in the plane (a textbook scattering diagram, and every strand would stack on the r = 4 ring).
- A funnel or rubber sheet; a black disc for the hole; a dot for the singularity; a cap, rim or outline closing the column.
- A thin wire helix: if the rope is not the darkest, widest thing after the column, the plate has failed (wave 1's fault).
- Centring the column; mirror symmetry; filling the empty quarter.
- Rope strands closer than 0.45 mm for long runs, or two dense bands crossing with both drawn.
- Dashes where loose strands cross; strands that fade, stop in mid air or stop at the wall.
- Colour by anything but fate; mixing red and black strands in the band.
- Repeating wave 1: no lensed image of a disk, no isoredshift bands, no sky grid.

## Build notes

Import (piece.py sits in `studio/plates/the-fray/rounds/rNN/<line>/`):

    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
    from physics import strand, ladder, hair, T_PER_WHIRL
    from forms import Camera, HiddenLine, hatch      # studio_render.py puts studio/kit on the path
    from lens import finish, BLACK, RED

    d = ladder(24, 1e-4, 1e-1); dLs = np.r_[d, -d[::-1]]            # bottom to top of the band
    S = [strand(x, r0=60.0, r_out=60.0, step=0.05) for x in dLs]   # 48 strands in about 1 s
    p = S[i].xyz(1.0, T0=i * dT, phi0=np.radians(120))             # columns x, y, T (M); scale them yourself

- Work in millimetres: world scaled so the page frame is `"bounds": (0, 0, 267, 180)`; shift the projected points by the column position. `HiddenLine(cam, bounds_in_screen_coords, res=1600)`.
- Timetable for r0 = 60 (T in M, phi in degrees before `phi0`): r = 30 at T 157, phi 19; r = 25 at 179, 26; r = 20 at 200, 35; r = 10 at 240, 80; r = 5 at 267, 191. Escapers are back out at r = 5 at T = 314, 341, 367, 393, 419 for dL = 1e-2 ... 1e-6 (26 M and 187 degrees later per decade), and need about 130 M more to reach r = 30. Plungers reach r = 0 at T = 288, 316, 343, 369, 395, 421 for dL = -1e-1 ... -1e-6. Total turns from r = 60 and back: 1.4 at 1e-1 up to 3.9 at 1e-6.
- Why not 120 to 200 strands as the editor hoped: every strand of the band passes through one pitch of the coil, so at 0.5 mm the band holds at most pitch / 0.5 strands, and it must stay under about two thirds of the pitch to read as a band with gaps. That is 44 to 52 strands in A and 56 to 64 in B. More strands need a longer time scale, not tighter spacing.
- Depth buffer: add the column's far half with `add_surface`. For the rope add ONE surface made of thin strips, one per strand (the strand shifted by plus and minus 0.3 mm along the time axis, stacked into one (U, 2, 3) grid with a row of NaN between strands; `add_surface` runs a 3 px minimum filter on every call, so do not call it once per strand). Build strips only where the strand is still in the band (from the frame until it is 0.8 mm from its neighbour), so loose strands never cut anything. Test strands with `visible(curve, eps=2.5)` and hatch with `eps=1.0` (eps is in millimetres of depth here).
- Expert's bare prototypes, `studio/plates/the-fray/data/prototype.py` (run `... prototype.py A 120 OUTDIR` or `B 200 OUTDIR`, 4 to 6 s). They show that the geometry reads; they are not candidates and they FAIL the gate:
  A: 7.5 mm per M, elev 24, 0.78 mm per M of T, bottom frame at T = 175, axis at x = 100, 24 pairs 1e-1..1e-4, gap 0.55: 1160 strokes, 20.2 m, crowded 14.5 percent, hotspot 79 mm.
  B: 6 mm per M, elev 28, 0.85 mm per M of T, left frame at T = 190, axis 62 mm up, 30 pairs 1e-1..1e-5: 1328 strokes, 16.6 m, crowded 13.9 percent, hotspot 63 mm.
- What fails and how to fix it (gate: crowded_share <= 0.03, hotspot <= 55 mm per 5 mm cell, strokes <= 1500):
  1. Limbs of the coil. A shift in time moves a strand along the column, so where the band runs parallel to the column (the two limbs) its strands close up to nothing. Treat the band as a ribbon seen edge on: near a limb keep only strands whose page distance to the kept neighbour is at least 0.5 mm and hide the rest as occlusion (3), each hidden stretch starting and ending under a kept strand. Raising elev makes the limb zones shorter.
  2. Where shed strands leave, they run alongside the band for a few centimetres. Start the band's strips there (occlusion 2) or open the gap to 0.6 mm.
  3. Strips of loose strands chop the hatch and each other into hundreds of pieces: see the cut policy.
  4. The prototype's column limb shows a dotted edge from ring ends; end each ring 0.3 mm short of the limb or draw one limb line per side.
- The fan is the weak mass in both prototypes: 24 to 30 single lines. Honest ways to give it weight, in order: narrow the ladder (three decades in A) so strands leave closer together; raise the time scale so the band holds more strands; hatch the swept sheet between neighbouring escapers with `forms.hatch` clipped to the polygon the two strands enclose on the page, tone falling with the distance between them (that sheet is real: the worldlines of the dL values in between). Do not add strands that are not in the rope.
- Choose `phi0` by looking: the rope should enter in front of the column side it first crosses, and the first big sheaf of escapers should leave toward the long side of the sheet. Rotating by 180 degrees swaps which decades leave to the left.
- Keep T at the bottom (A) or left (B) frame near 170 to 190 for r0 = 60: the rope then enters the sheet at r about 22 to 28.
- New plate: no earlier rounds. Owner's wave 1 notes that apply: heavy flowing current good; thin tidy line plots bad; a few curtain lines unreadable.
