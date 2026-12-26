# Plate backlog

Ranked by the series editor on 2026-12-24 from two scout reports (observer angle, mechanism angle).
Best first. The first two are wave 1 and are built now. Schwarzschild only, M = 1 throughout.
Existing plates, for distinctness: graph-paper, isoredshift, lensed-sky, spiral.

## 1. the-fall (wave 1)
- Title: The Fall
- Tagline: Falling in, the dark opens to half the sky.
- Merged from: slit-scan-fall (observer) and the-fall (mechanism).
- True thing: an observer falling freely from rest at infinity sees the shadow grow from a point to
  17 degrees half-angle at 10M, 42.1 degrees at the horizon (nothing jumps there) and 90 degrees at r = 0,
  while the outside sky is pushed toward the band at right angles to the fall.
- Truth source: NEW, small. (1) Rain-frame aberration for a ray of impact parameter b at radius r:
  f = 1 - 2/r, v = sqrt(2/r), p = -/+ sqrt(1 - b^2 f / r^2), cos(angle from straight out) = -(p + v)/(1 + v p);
  shadow edge is b = 3 sqrt 3 (outgoing root for r > 3, ingoing for r < 3); use the regular form at r = 2.
  (2) Each star keeps its direction at infinity; b(r) from the bending quadrature
  phi = integral du / sqrt(1/b^2 - u^2 + 2u^3), which tests/conftest.py already has as a helper and
  studio/plates/lensed-sky/data/physics.py has for a static observer. Checks: 7.4 deg at 30M, 17.3 at 10M, 35 at 3M,
  42.1 at 2M (cos = -23/31 in the limit), 53 at 1M, tending to 90; far away it must agree with the static observer.
  No disk, no tables.
- Hook: star tracks, one whole line each, run frame to frame along the fall; the shadow is bare paper, a
  mouth that opens until it is half the sheet. Line density is the magnification. Red for the second-order
  tracks hugging the mouth. No axes. Translator decides the fall axis (proper time or log r) as directions A and B.

## 2. wound-spokes (wave 1)
- Title: Wound Spokes
- Tagline: Straight spokes, sheared by orbit, as the camera sees them.
- Proposed by both scouts.
- True thing: the orbital rate is r^(-3/2), so straight spokes painted on the disk wind into arms, tight near
  the hole and almost straight far out; the camera records them lensed, each point at the earlier moment its
  light left.
- Truth source: EXISTS: Lens(60 or 80, wide=True).image(n, alpha, r), 6M-160M, orders 0 and 1; rotation sense
  from redshift_vec (the +sin(alpha) side recedes). Exact: alpha(r, T) = alpha0 + T r^(-3/2).
  NEW, small, REQUIRED (the delay across a 160M disk is larger than T, so leaving it out would be a lie):
  light travel time t(b, r) = integral dr / ((1 - 2/r) sqrt(1 - b^2 (1 - 2/r)/r^2)) minus a reference ray,
  spoke evaluated at T - t; check against the flat-space limit -r sin(i) cos(alpha) at large r.
  Optional inside 6M: plunge r(phi) = 6/(1 + 12/phi^2), E = sqrt(8/9), L = sqrt(12); the plunge and the b solver
  for r < 6 already exist in studio/plates/spiral/data/physics.py.
- Hook: 12 to 16 arms, each one continuous line from the page frame to the inner edge, coiling into a dense
  eye set off centre; tone from the shear alone. One arm in red to follow through all its turns, or red for
  the ghost arms. Must not repeat the spiral plate: many arms, visible differential winding, no flux wobble.

## 3. tide
- Title: Tide
- Tagline: Flat waves of light arrive, and leave folded.
- Truth source: NEW, small: photon ODE r'' = b^2 (r - 3)/r^4, phi' = b/r^2, with Painleve-Gullstrand time
  dT = (1 + v r')/(1 - 2/r) dlambda, started as a plane front; curves of equal arrival time. Checks: deflection
  4/b at large b, the eq.13 elliptic form, divergence at b = 3 sqrt 3. Adaptive sampling in b near capture.
- Hook: combed vertical lines enter from the left, dent, wrap a small blank circle and leave as two crossing
  families of arcs. Held from wave 1 only because its combed-lines-round-a-void form is close to The Fall.

## 4. slitless-spectrum
- Title: What a Slitless Spectrograph Records
- Tagline: Colour pulls the picture apart sideways.
- Truth source: EXISTS entirely: Lens(80, wide=True).image and Lens.flux(n, alpha, r)[1] = 1 + z from
  fast_geodesics.redshift_vec. Rule: X = x + D ln(1 + z), Y = y, one stated D.
- Hook: closely stepped rings after the shear; the receding side smears, ink thickens into the two horns.

## 5. standing-on-disk
- Title: Standing on the Disk
- Tagline: From the disk itself, the far side rises overhead.
- Truth source: NEW, small to moderate: backward rays from a static observer at about 25M, d2u/dphi2 + u = 3u^2,
  b = r sin(psi)/sqrt(1 - 2/r), first and second equatorial crossings. Checks: shadow half-angle
  sin(psi) = (3 sqrt 3 / r) sqrt(1 - 2/r); far-observer limit reproduces Lens.b.
- Hook: 360-degree panorama, floor grid to a flat horizon, surging into an arch round a large empty shadow.
  Must read as a landscape, not as graph-paper again.

## 6. echo-fronts
- Title: Echo of One Flash
- Tagline: The disk does not light up at once.
- Truth source: EXISTS: Lens.b and Lens.image. NEW, small: delay = t_lamp(r) + t_obs(b, r) from the same
  travel-time integral as wound-spokes (shared once built); flat limit sqrt(r^2 + h^2) - r sin(i) cos(alpha).
- Hook: 40 to 60 nested off-centre fronts at equal time steps. Risk: reads as another contour plate
  (isoradials, isoredshift).

## 7. siren
- Title: Siren
- Tagline: One glowing atom, circling, and the ripples it sends.
- Truth source: NEW: the Tide photon ODE plus isotropic emission in the frame of an emitter at 6M (V = 0.5);
  crests are ray ends of equal age. Check crest spacing against redshift_vec.
- Hook: wake-like nested crests, crowded ahead and open behind. Open problem: the branch wrapped round the hole
  leaves loose ends unless followed to the horizon. Build after Tide, which shares the engine.

## 8. braid
- Title: Braid
- Tagline: Orbits through time: frantic inside, almost still outside.
- Truth source: NEW, exact: worldlines (t, r cos(phi0 + t r^-1.5), r sin(phi0 + t r^-1.5)), horizon tube at r = 2.
- Hook: a cable across the sheet, tight coil at the core. Risk: a spacetime diagram, and no bent light in it.

## 9. last-valley
- Title: The Last Valley
- Tagline: The valley that holds the gas simply runs out.
- Truth source: NEW, exact: V(r, L) = (1 - 2/r)(1 + L^2/r^2); extrema on L^2 = r^2/(r - 3), fold at r = 6.
- Hook: hidden-line landscape of stacked profiles with one red path. Risk: a textbook potential plot, and
  the hidden-line form repeats the flux ridgeline example.

## 10. polarisation-grain
- Title: The Grain of the Light
- Tagline: The light arrives combed, and the hole swirls the combing.
- Truth source: EXISTS: Lens.b, Lens.image, Kepler velocity. NEW, moderate: boost to the gas frame, polarisation
  parallel to the disk surface, planar parallel transport to infinity (Penrose-Walker with a = 0).
- Hook: evenly spaced streamlines, calm at the edges, a whorl round the shadow. Highest physics load, so last.

## Wave 2

Ranked by the series editor on 2026-12-24 from four scout reports (mass, 3D, poster, chaos), after the owner's
"we are not breaking the wall of creativity". Best first; the first four are built now. Together they use all
four levers and four different forms: a column with a rope, a funnel with a spray, a stack of tubes, a flat
field split by a void. At most one short title per plate, no captions. Schwarzschild only, M = 1.

### 1. the-fray (wave 2)
- Title: The Fray
- Tagline: One rope of fates, split by a hair.
- Merged from: the-fray (3D) and undecided (chaos).
- True thing: for matter falling from rest at infinity the circular orbit at r = 4 is a knife edge. Worldlines
  that start together whirl together, then split into those thrown back out and those that end at r = 0.
- Truth source: NEW, small. Timelike geodesics, E = 1, L = 4 + dL: r'' = -1/r^2 + L^2/r^3 - 3L^2/r^4,
  phi' = L/r^2, r'^2 = 1 - (1 - 2/r)(1 + L^2/r^2). Height is Painleve-Gullstrand time: outgoing
  T' = (1 + s r')/(1 - 2/r), ingoing T' = (1 + s^2 (1 + L^2/r^2))/(1 - s r'), s = sqrt(2/r) (regular at r = 2).
  Closed forms at dL = 0 as tests: u = (1/4) tanh^2((phi0 - phi)/(2 sqrt 2)) escaping,
  u = (1/4) coth^2(...) plunging. Growth e^(2 pi/sqrt 2) = 85 per whirl, so half a turn more per decade of dL
  (scout: 1.01, 1.54, 2.05, 2.57 turns for dL = 1e-1 .. 1e-4). 120 to 200 worldlines, dL log-spaced, both signs.
  Horizon = cylinder r = 2, singularity = its axis. One linear time scale for everything.
- Hook: BAUHAUS. A monumental hatched column (the horizon through time) off centre, frame to frame; one heavy
  rope winds round it, in front and behind, then bursts: a black fan cropped by the frame, and a red half that
  dives through the wall onto the axis. Two pens, 30 to 45 m, no text.
- Levers: chaos orbits (lead), 3D (hidden-line column and strands), mass, poster (Bauhaus).

### 2. fountain (wave 2)
- Title: Fountain
- Tagline: Near the horizon, most light falls back.
- True thing: a lamp held still at r = 2.1 shines equally in all directions, yet only an 18% cone around
  straight-out escapes; the rest arcs over and falls in. The rays lie on the true shape of the equatorial slice.
- Truth source: NEW, small. u'' + u = 3u^2, u = 1/r, launched at equal steps of local angle psi (720 to 1440
  rays): b = r0 sin(psi)/sqrt(1 - 2/r0). Escape cone sin(psi_c) = (3 sqrt 3/r0) sqrt(1 - 2/r0) = 32.68 deg at
  r0 = 2.1; same formula as shadow_static in the-fall/data/physics.py; quadrature in tests/conftest.py as check.
  Surface: Flamm z = sqrt(8(r - 2)) through forms.Camera and forms.HiddenLine, no wireframe: rays alone model it.
  Cut: throat r = 2, page frame, or hidden by the funnel wall.
- Hook: ART DECO. Funnel cropped hard, throat a large bare oval set low and off centre. From one point on its
  lip a spray of a thousand lines: a black plume that curls over and pours back in, a dark collar where rays
  whirl at r = 3, and one red sheaf that climbs out and off the top frame. About 40 m, two pens, no text.
- Levers: mass (ray density is the lamp's isotropic output; lead), 3D, poster (Art Deco), chaos (critical whirl).

### 3. last-thread (wave 2)
- Title: Thread
- Tagline: Inside, space itself is drawn out to a thread.
- Merged from: last-thread (3D) and last-hour (mass).
- True thing: inside the horizon r is time. Space at each moment is a tube whose girth shrinks as r while its
  length grows without limit; the singularity is the last moment, at most pi of proper time away, not a place.
- Truth source: NEW, exact. ds^2 = -dr^2/(2/r - 1) + (2/r - 1) dt^2 + r^2 dOmega^2, 0 < r < 2. Slice r = const
  is a flat cylinder: circumference 2 pi r, length sqrt(2/r - 1) Dt (Dt = 4: 0.92 at r = 1.9, 4.0 at 1, 17.4 at
  0.1). Equal proper-time steps by the cycloid r = 1 + cos(eta), tau = eta + sin(eta), total pi. Fixed comoving
  generators and hoops, so tone is the squeeze and the stretch; drop alternate lines whole under 0.5 mm. Red: a
  light ray sent round at the horizon, dphi/dr = 1/sqrt(2r - r^2), total turn exactly pi: half way round, then
  time ends. One common scale; last tubes run frame to frame.
- Hook: SWISS with POP repetition. A massive short drum at lower left, then slimmer, longer tubes stacked in
  deep oblique perspective, hiding each other, down to one line crossing the whole sheet. Tone flips from
  hoop-dark to generator-dark. One wedge of bare paper. Two pens, 25 to 40 m, title THREAD or none.
- Levers: 3D (nine hidden-line solids; lead), mass (tone ramp), poster (Swiss / Pop).

### 4. watershed (wave 2)
- Title: Light Stands Still
- Tagline: The horizon is outward light that never leaves.
- Merged from: watershed (mass) and light-stands-still (poster). The void version wins: rays enter the frame
  at equal spacing and only spread from r = 2, so no ray needs thinning.
- True thing: in a falling observer's time, outward light moves at 1 - sqrt(2/r): it escapes outside 2, hangs
  at 2, and is carried to the singularity inside. The horizon is not drawn; it is the gap between two floods.
- Truth source: NEW, closed form. Painleve-Gullstrand T against r. Outgoing: T = r + 2 sqrt(2r) +
  4 ln|sqrt(r/2) - 1| + c. Ingoing: T = -r + 2 sqrt(2r) - 4 ln(sqrt(r/2) + 1) + c. Rain: T = c - (sqrt 2/3) r^(3/2).
  About 500 outgoing rays at equal 0.5 mm steps of r on the bottom frame; the pair either side of r = 2 parts
  as e^(T/4) (surface gravity 1/4). Tests: finite-difference the closed forms; the ray at r = 2 stays at 2.
  Cut: page frame or the edge r = 0.
- Hook: SWISS, flat by declared choice, no axes. Left frame is the singularity: a combed black mass bends and
  crashes into it. A white blade opens upward from the bottom and widens fast; outward light fans off the top
  right. Second pen: ingoing light as a steady diagonal grain that never notices the blade. Up to five red
  rain worldlines cross it without a kink. About 45 m, no text.
- Levers: mass (lead; the horizon as shaped void, moire of two floods), poster (Swiss).

### 5. bridge-snaps
- Title: The Bridge Snaps
- Tagline: Space pinches shut before anything can cross it.
- Truth source: NEW, moderate. Kruskal slices T = const, X^2 - T^2 = (r/2 - 1) e^(r/2); embedded surface of
  revolution z(r) = integral e^(r/4) sqrt(1 - T^2 e^(-r/2))/X dr; throat (1 - r/2) e^(r/2) = T^2
  (r_min = 2, 1.347, 0.775, 0.375, 0 at T = 0, 0.8, 0.95, 0.99, 1). Latitude density from log(48/r^6).
- Hook: POP. Five colossal hourglasses on one scale, waists from drum to needle, red horizon belt parting in two.
- Levers: 3D, mass, poster (Pop). Held: a second funnel form beside Fountain, and its interior is Thread's subject.

### 6. disc-to-needle
- Title: Tide
- Tagline: Falling in, a ball becomes a line.
- Merged from: disc-to-needle (poster), stretch (mass), torn (chaos; its L = 3.6 whip is a variant direction).
- Truth source: NEW, closed form. Rain grains r^(3/2) = r0^(3/2) - (3/sqrt 2) T in flat PG slices; radial axis
  grows as r^(-1/2), transverse shrinks as r; check against xi'' = 2 xi/r^3, eta'' = -eta/r^3. Comoving hatch.
- Hook: BAUHAUS. One hatched disc redrawn at equal proper-time stations down a diagonal into a black needle at
  the corner r = 0; one red circle at r = 2 crossed without change.
- Levers: mass, poster (Bauhaus), optional 3D ellipsoids. Held: its thinning series is too close to Thread.

### 7. one-flash
- Title: One Flash
- Tagline: One flash of light, folded through itself by gravity.
- Merged from: flash-folds (3D light cone) and one-flash (flat wavefronts, the fallback direction).
- Truth source: NEW, moderate. Null rays from r0 = 8, b = r0 sin(chi)/sqrt(1 - 2/r0), r'' = b^2/r^3 - 3b^2/r^4,
  phi' = b/r^2, PG time as height; wavefronts are contours of T across rays; dense sampling near b = 3 sqrt 3.
- Hook: BAUHAUS. A dark cloak of light opens from one point, splits round a pale horizon column and folds
  through itself; the seam in red.
- Levers: 3D, chaos (scattering), mass. Held: highest build risk, and a second column beside The Fray.

### 8. nine-orbits
- Title: Nine Orbits
- Tagline: One more whirl each time, until the orbit is black.
- Merged from: zoom-whirl-nine (poster) and whirl-petals (chaos).
- Truth source: NEW, exact. r = p/(1 + e cos chi), dphi/dchi = sqrt(p/(p - 6 - 2e cos chi)); p by root finding
  so turns per lap is rational and the orbit closes (e = 0.7: q = 3/2 at p = 11.067, 2 at 8.444, 4 at 7.420).
- Hook: POP. Closed rosettes at violently unequal sizes, nested families shading each petal, whirl ring black.
- Levers: chaos, poster (Pop), mass. Held: flat, small central hole, and close to wave 1's wound whirl.

### 9. kruskal-sunburst
- Title: Sunburst
- Tagline: Outside, time fans out; inside, it runs into a wall.
- Truth source: NEW, closed form. Kruskal X, T; t = const are rays T/X = tanh(t/4); horizon T = X;
  singularity T = sqrt(1 + X^2); r from Lambert W.
- Hook: ART DECO sunburst crowding into a black blade on the diagonal under a stepped cornice.
- Levers: poster (Art Deco), mass. Held: a known textbook diagram; overlaps Light Stands Still.
