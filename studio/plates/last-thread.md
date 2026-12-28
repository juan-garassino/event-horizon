# THREAD — Inside, space itself is drawn out to a thread.

**Essence:** Inside the horizon r is a time, not a place: space at each moment is a tube whose girth shrinks as r while its length stretches without limit. The singularity is therefore not a point at the centre but the last moment, at most pi M of proper time after the horizon, when the tube has become an infinitely long line.

## The true thing

The phenomenon, in five lines:
1. For 0 < r < 2 the Schwarzschild metric reads ds^2 = -dr^2/(2/r - 1) + (2/r - 1) dt^2 + r^2 dOmega^2. The sign of dr^2 is the time sign: r is a clock that only runs down, t is a length.
2. Space at the moment r is a tube. Its equator (theta = pi/2) is an exact flat cylinder: circumference 2 pi r, and a comoving stretch Dt of it has proper length sqrt(2/r - 1) Dt. Girth goes to zero, length to infinity.
3. Clocks riding at fixed (t, theta, phi) are in free fall and live the longest time anyone can: r = 1 + cos(eta), tau = eta + sin(eta), eta from 0 (horizon) to pi (singularity). Total tau = pi (15.5 microseconds per solar mass). Every other fall is shorter (rain from infinity: 4/3).
4. The end is sudden. At 8/9 of the time the tube still has r = 0.75 (37 percent of its first girth) and is only 1.29 times stretched; all the thinning to a line happens in the last ninth. Near the end length grows as (time left)^(-1/3), girth shrinks as (time left)^(2/3).
5. Light sent round the tube from the horizon turns phi = eta = arccos(r - 1): exactly pi in all. No ray turns further. Nothing ever sees more than half way round its own universe, and two flashes sent opposite ways round meet only at the last moment.

Symbols (M = 1): r = the time coordinate inside, 2 at the horizon, 0 at the singularity. t = comoving position along the tube. phi = angle round the tube. eta = cycloid parameter, and also the angle the round-the-tube light has turned. tau = proper time since the horizon on a comoving clock. stretch = sqrt(2/r - 1).

Where each quantity comes from. ALL NEW, written and tested for this plate: `studio/plates/last-thread/data/physics.py`.
- `slices(9, by="eta")` or `slices(9, by="tau")`: dict of arrays `eta, tau, r, stretch, turn` for nine moments at equal steps; the ninth is r = 0 exactly (stretch = inf).
- `r_of_tau, tau_of_r, r_of_eta, tau_of_eta, eta_of_tau, eta_of_r`: the clock.
- `stretch(r)`, `girth(r)`, `length(r, dt)`, `area(r, dt)` (= 2 pi dt sin eta, largest at r = 1), `rates(r)` (the tide).
- `tube(r, t, phi)`: (..., 3) points of the cylinder, x = stretch t along the axis, (y, z) = r (cos phi, sin phi). Isometric, one common scale.
- `light_turn(r, r_from=2)`: angle reached by the round-the-tube light. `axial_reach(r, r_from)`: comoving distance covered by light sent along the tube. `flash_front(r_from, r, n)`: (t, phi) outline of everything a flash has reached (optional, for later rounds).
- `check()` (run `OMP_NUM_THREADS=1 uv run python studio/plates/last-thread/data/physics.py`, 3 s) asserts: the cycloid against direct quadrature of d tau = dr/sqrt(2/r - 1) and the total pi; that falls with E != 0 are shorter and rain gives 4/3; the lengths 0.92, 4.0, 17.4, 56 for Dt = 4; by sympy that the metric is Ricci flat and that fixed-(t, theta, phi) lines are geodesics; that `tube` is isometric; the turn pi against the repo's photon orbit equation (du/dphi)^2 = 1/b^2 - u^2 + 2u^3 with 1/b = 0; `flash_front` against the second-order geodesic equations integrated by `solve_ivp` (1e-6); the tide against finite differences and the Kasner exponents -1/3 and 2/3.
- Import: `import sys; sys.path.insert(0, "<repo>/studio/plates/last-thread/data"); import physics as ph`. Nothing from `Lens`, no tables, no disk. From `studio/kit/lens.py` only `finish`, `runs`, `BLACK`, `RED`.

Nine moments, the numbers to build from (Dt = 4 lengths):

| k | by eta: turn | tau | r | stretch | length | by tau: tau | r | stretch |
|---|---|---|---|---|---|---|---|---|
| 1 | 20 deg | 0.691 | 1.940 | 0.176 | 0.71 | 0.349 | 1.985 | 0.088 |
| 2 | 40 | 1.341 | 1.766 | 0.364 | 1.46 | 0.698 | 1.938 | 0.178 |
| 3 | 60 | 1.913 | 1.500 | 0.577 | 2.31 | 1.047 | 1.860 | 0.275 |
| 4 | 80 | 2.381 | 1.174 | 0.839 | 3.36 | 1.396 | 1.745 | 0.382 |
| 5 | 100 | 2.730 | 0.826 | 1.192 | 4.77 | 1.745 | 1.591 | 0.507 |
| 6 | 120 | 2.960 | 0.500 | 1.732 | 6.93 | 2.094 | 1.388 | 0.664 |
| 7 | 140 | 3.086 | 0.234 | 2.747 | 10.99 | 2.443 | 1.120 | 0.887 |
| 8 | 160 | 3.135 | 0.060 | 5.671 | 22.69 | 2.793 | 0.749 | 1.292 |
| 9 | 180 | 3.142 | 0 | inf | inf | 3.142 | 0 | inf |

A simplification may: show the equator only (the full space is a 3-cylinder, sphere times line; one angle is dropped); show a finite comoving section of the tube, the same section on every moment (the tube itself has no ends); place separate moments side by side in one picture, if the placing rule is one declared quantity; draw the r = 0 moment as a single straight line.

It becomes a lie if: the tubes are capped or read as solids (space is the SURFACE; the inside is nothing); scales differ between tubes, or between girth and length; the comoving section changes from tube to tube; the last line is drawn as a point, a dot, a cone tip or a funnel throat; the red turn passes half way; time is shown as r at equal steps without saying so (r is not proper time); anything in the picture is called "outside" or shows the horizon as a sphere seen from afar.

Commonly wrong:
- "The singularity is a point at the centre." It is a moment, and at that moment space is a line of unlimited length.
- "Spaghettification is something that happens to the astronaut." It is what happens to space; the astronaut is a comoving piece of it.
- "It thins steadily." It stays fat almost to the end, then goes all at once (line 4).
- "Flamm's funnel shows the inside." The funnel is the outside at one instant of t and stops at r = 2. Nothing here may look like it.

## One glance

A massive black drum is drawn out, form after form, slimmer and longer, into one hair line that leaves the sheet on both sides; a red mark creeping round it gets only half way.

## Direction A

"Nine Pipes". SWISS with POP repetition. Nine separate moments, each an exact cylinder, racked in depth. Time is position in depth.

- Canon: Swiss. One huge element (the drum), strict repetition of one module with one varied parameter, two pens, a radical bare wedge.
- What is drawn: the nine `slices(9, by="eta")` tubes, i.e. equal steps of the light's turn, 20 degrees per tube. This sampling gives the full ramp drum to hairline (see table). Each tube is `tube(r_k, t, phi)` for the SAME comoving section t in [-1, 3]: left ends step out a little, right ends three times as far, tubes 7 and 8 leave the frame, tube 9 is one line frame to frame.
- Position: tube axes parallel (world x). Tubes rest on one floor (axis height z = r_k) and stand back in depth at y_k = 6.2 (tau_k - tau_1) = 0, 4.03, 7.58, 10.48, 12.64, 14.07, 14.85, 15.15, 15.19. Depth is proper time, so the pipes crowd together at the back: that crowding is line 4 of the truth. With 6.2 no two tubes touch.
- View (tested in a prototype): `Camera(azim=-80, elev=17)`, 30 mm per M (bounds 8.9 by 6.0 units), centre of drum 1 at 22 percent from the left frame and 36 percent from the bottom. Drum 1 is then 116 mm across, lower left; the pipes climb behind it to the upper right, each hiding the next; the thread crosses the top left and leaves by the left frame.
- Masses and void: mass 1 is drum 1 with its dark open mouth; mass 2 the overlapping pipes 2 to 5 behind it; the thread is the third read. The void is the whole lower right, a bare wedge under the pipes' diagonal, at least 30 percent of the sheet, nothing in it but (optionally) the title. A second small quiet zone top left above the thread.
- Density law, comoving and fixed: 81 hoops at Dt = 0.05 and 48 generators at 7.5 degrees, identical on every tube. On each tube keep every 2^j-th hoop so that pitch on paper is at least 0.55 mm, and every 2^j-th generator so that pitch at the tube's crest is at least 0.6 mm. Result at 30 mm per M: tube 1 hoops 0.55 mm / generators 7.6 mm (hoop-dark); tube 5 hoops 1.8 / generators 3.2; tube 6 flips (2.6 / 2.0); tube 7 hoops 4.1 / generators 0.9 (generator-dark); tube 8 two limbs and three generators; tube 9 one line. Tone is the physics: hoop pitch IS the stretch, generator pitch IS the girth.
- Mouths: the tubes are open. Through each near mouth draw the inside of the far wall with the same hoops and generators (the back half of each curve, clipped to the mouth ellipse). This is where the drum gets its black; a blank disc reads as a lid and is a lie.
- Red: on every tube the arc of the hoop t = 0 from a fixed generator phi_0 to phi_0 + eta_k (20, 40 ... 160 degrees). Take phi_0 at the upper silhouette generator and turn toward the viewer: the arc then lies wholly on the visible face, grows tube by tube, and would touch the lower silhouette only on tube 9, where there is no girth left. Draw it as a ribbon of 5 arcs on neighbouring hoops (comoving offsets giving 0.5 mm on paper) so it reads at 3 m. No red on tube 9.
- Ink: prototype without mouth interiors and with 41 hoops gave 13.8 m in 380 strokes. With the law above and the interiors aim for 22 to 28 m, under 1200 strokes.

## Direction B

"Pulled". BAUHAUS. One continuous turned form on a diagonal: every moment on a common axis. Time is not position; it is hoop density.

- Canon: Bauhaus. One big lathe-turned solid, a bar (its own tails) crossing the sheet corner to corner, one scarce red accent, asymmetric.
- What is drawn: the history of one comoving pair of hoops t = +T and t = -T, all moments laid on one axis at one scale. At the moment r the hoop is a circle of radius r at axial distance x = +/- T sqrt(2/r - 1). Eliminating r gives the profile r(x) = 2 T^2 / (T^2 + x^2): a surface of revolution, radius 2 at x = 0 (the horizon moment, where the section has no length), tails thinning as 2 T^2 / x^2 and never closing inside the frame. Points: `ph.tube(r, +/-T, phi)`.
- Truth status, to respect: every circle is the true girth of space at one moment and its axial position is the true proper distance of that hoop from the middle hoop. The surface between circles is the passage of time, not a piece of space. It must read as one body being drawn out, never as a funnel.
- Position and angle: T between 1.5 and 2. `Camera(azim=-55, elev=22)`, then rotate the screen 20 degrees so the axis runs from the lower left frame to the upper right frame; 32 mm per M; belly centre at 36 percent from the left, 42 percent from the bottom (prototype). The belly is 128 mm across; both tails run out through the frame, the near one short and thick, the far one long and hair thin.
- Density: hoops at EQUAL STEPS OF PROPER TIME, tau_j = (j + 1/2) pi / N on each side, N = 64 to 72, chosen so belly pitch on paper is 0.55 to 0.65 mm (belly pitch = T pi / (4 N) in M, times the axis foreshortening, about 0.82). Because space stays fat almost to the end, about 85 percent of the hoops fall on the belly and the tails get one hoop every few centimetres: the dark belly IS "most of the time", the bare tail IS "the last instant". 48 meridians (phi = const, each a comoving line through all time) run frame to frame and close up on the tails until they fuse into the thread. Tone flips from hoop-dark belly to meridian-dark thread.
- Masses and void: one mass, the belly, left of centre and below the middle; the far tail is the second read; the red the third. Voids: two bare triangles, the larger upper left, the smaller lower right, both shaped by the diagonal.
- Red: the light itself, a continuous curve on the surface: phi = phi_0 + eta and phi = phi_0 - eta at the hoop t = +T, i.e. points `tube(r_of_eta(eta), T, phi_0 +/- eta)`, eta from 0 to pi. A wishbone that opens from one point on the belly crest facing the viewer, wraps both ways, and runs out along the tail toward the far side without ever closing. Each branch 3 parallel lines 0.5 mm apart. It ends where it passes over the limb (occlusion) or at the frame.
- Ink: prototype (T = 1.5, N = 64) gave 16.3 m in 530 strokes. Aim for 18 to 26 m.

## Cut policy

- A line ends only: at the page frame; at a declared occlusion (a tube or the belly in front, or the line's own surface turning away at the silhouette); in A, a generator on the two end hoops of the comoving section, which are drawn whole (the section is the object; the same two hoops on every tube); in B, a meridian where it fuses with its neighbour on the tail (closer than 0.45 mm, so it ends touching ink, never in white).
- Thinning is by whole lines only: a hoop or generator is on a tube entirely or not at all. No fading, no dashes, no stopping short of a silhouette.
- Every silhouette is drawn (the two limb generators of each tube; the outline of the turned form), so every hidden line dies on a drawn edge.
- The singularity is the last line and it runs frame to frame wherever nothing stands in front of it. Nothing ends "at the horizon" here: the horizon is the first moment, not a place on the sheet.

## Pens

- Black 0.3: space. Hoops (one comoving position, all the way round) and generators or meridians (one direction round the tube, all the way along).
- Red 0.3: light. How far round the tube a flash from the horizon has got. Never more than half.
- No third pen.

## Type

One word, `THREAD`, or none. If used: `forms.text`, bold, cap height 6 to 8 mm, black. A: in the bare wedge, baseline on the bottom margin, right aligned to the right margin. B: bottom right on the margins. Never on or over the forms; no other lettering, numbers or marks.

## Forbidden

- Axes, ticks, labels, r values, arrows, a time arrow, a legend, a ground grid, a horizon ring.
- Capped or blank-mouthed cylinders; cylinders drawn as two ellipses and two lines with nothing on them.
- Nine tidy outline tubes in a row at equal spacing, seen side on: that is the wave 1 field diagram again. The drum must be heavy and cropped tight; the pipes must hide each other.
- A funnel, a trumpet standing on its mouth, a rubber-sheet well, a cone ending in a point.
- A small centred object on a white sheet. No plate under 15 m of ink.
- Dashed hidden lines, lines chopped by a mask, pipes that stop inside the frame for no reason.
- Red used as decoration, or red that goes all the way round.
- Any text beyond the one title.

## Build notes

- Occlusion. `forms.HiddenLine` with a small eps eats the front lines of the tubes (tested: unusable below eps about 0.05 M, and tubes 7 to 9 are thinner than that). Use it only between bodies, with the default eps, and decide self-visibility analytically: a point of a tube with outward normal n = (0, cos phi, sin phi) is on the front when n . v > 0, v = -cam.fwd. For B, n is proportional to (-dr/dx, cos phi, sin phi) with dr/dx = -4 T^2 x / (T^2 + x^2)^2.
- Faster and crisper for A (prototype, 10 s): parallel convex tubes have a strict front to back order (y_k), so clip each tube's front-facing curves against the screen silhouettes of the tubes before it. A silhouette is the convex hull of the tube's two projected end ellipses: `matplotlib.path.Path(hull).contains_points`, then `lens.runs` to split. Inside walls: back-facing halves, kept only inside the near mouth ellipse.
- Limbs: silhouette generators are at phi = atan2(v_z, v_y) +/- pi/2. Draw them first.
- `forms.Camera` is orthographic. Depth comes from occlusion and from the true thinning, not from perspective. A designer may wrap the camera (an object with `project` returning screen points and depth) to rotate the screen, as B needs.
- Tube 9 and far tails: clip x to +/- 40 M before projecting; `finish` clips to the margin.
- Frame: `finish(name, layers, out, bounds=(x0, y0, x1, y1))` with bounds of aspect 267:180 gives the stated mm per M exactly (A: 8.9 by 6.0 M; B: 8.34 by 5.63 M).
- Bunching: hoops crowd toward the silhouette and meridians toward the thread. Give the black layer `spacing=0.45` (layer tuple `("black", BLACK, strokes, 0.45)`) so `finish` lifts the pen there; put silhouettes and red earlier in the layer order so the lifted ends die against ink. Prototype lift: A 1.4 m, B 4.7 m (lower it in B by widening the belly pitch or raising T).
- Gate (`studio/kit/gate.py`): at most 1500 strokes, 55 mm of ink per 5 mm cell, 3 percent crowded. Two crossing families must satisfy 1/pitch_hoops + 1/pitch_generators <= 2.2 per mm.
- Sampling: 720 points per hoop, 1500 to 3000 per generator or meridian; for B sample x as sinh of an even grid so the belly is fine and the tails cheap.
- Render: `OMP_NUM_THREADS=1 uv run python scripts/studio_render.py <piece.py>`; both prototypes ran in under 15 s.
