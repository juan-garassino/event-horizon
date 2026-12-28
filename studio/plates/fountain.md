# FOUNTAIN — Near the horizon, most light falls back.

**Essence:** A lamp held still at r = 2.1M shines equally in all directions, yet only the rays within 32.68 degrees of straight out ever leave. Every other ray arcs over and falls into the hole. The light is drawn lying on the Flamm surface, the true curved shape of the space around the hole, and no other line is needed to show that shape.

## The true thing

1. Light launched from a static lamp at r0 < 3 escapes only inside a cone around straight out: sin(psi_c) = (3 sqrt 3 / r0) sqrt(1 - 2/r0) = 32.68 deg at r0 = 2.1.
2. Rays launched outward but outside the cone rise, turn at some r < 3 and fall in. Rays launched sideways or inward fall at once.
3. A ray exactly on the cone's edge winds round the hole at r = 3 for ever; its neighbours do so for part of a turn or a few turns, then leave or fall.
4. Seen on far-away clocks, falling light never crosses r = 2: it slows and crowds against the horizon.
5. Space there is curved: the equatorial slice has the shape z = sqrt(8(r - 2)), vertical at the throat r = 2.

**Equations** (M = 1; all in `studio/plates/fountain/data/physics.py`, `check()` passes)

| Quantity | Formula | Function |
|---|---|---|
| Launch angle psi, in the lamp's rest frame | 0 straight out, 90 sideways, 180 straight in; equal steps | `fan(n)` |
| Impact parameter | b = r0 sin(psi) / sqrt(1 - 2/r0) | `impact(psi)` |
| Escape cone | as in line 1 | `escape_angle()`; agrees with `shadow_static` in the-fall |
| Ray | u'' + u = 3u^2, u0 = 1/r0, du/dphi = -u0 sqrt(1 - 2/r0) / tan(psi). Integrated in far-clock time t: dr/dt = f p, dp/dt = f b^2 (r - 3)/r^4, dphi/dt = f b/r^2, f = 1 - 2/r | `Light(psi, t_max).ray(i)` gives r, phi |
| Wavefront: where the flash is at time t | all psi at one t | `Light(dense_fan(), t_max).front(t)` |
| Highest point of a captured ray | middle root of r^3 - b^2 r + 2b^2 = 0 | `turning_radius(psi)` |
| Surface | z = +/- sqrt(8(r - 2)); distance along it is true proper distance | `flamm(r, phi, sign, phi0)` |
| What hides what | exact sight-line test against the surface and the horizon disc | `visible(points, cam, sign)` |

**Facts that correct the series note. Design from these.**
- 18.2% of the *drawn* rays escape (equal steps of angle in one plane). Over the full sphere of directions only 7.9% of the light does. Do not print either number.
- The plume is low. Rays launched at 33, 34, 36, 40, 50, 70 degrees turn at r = 2.79, 2.62, 2.47, 2.33, 2.19, 2.12. The tall outer arcs are few; the mass hugs the lip. On the Flamm surface this still reads as a big plume, because distance is stretched near the throat.
- There is **no dark collar at r = 3**. With equal steps, only one or a few rays in a thousand wind there. Do not add rays to blacken it.
- The dark collar is real in time, not in rays: equal-time wavefronts pile up at the horizon (Direction B).
- With the funnel opening upward, the near wall hides the throat completely for a camera elevation of 45 degrees or less. The throat needs about 58 to 62 degrees, or the surface drawn the other way up.

**May be simplified:** only the equatorial plane is shown; the sign of z is free (funnel or bell, the same geometry); the lamp is a point; the camera is orthographic; the horizon disc is opaque blank paper.

**Would be a lie:** unequal steps of psi in a ray drawing; unequal steps of t in a front drawing; rays bunched for looks; a wireframe or gradient that suggests force; escaping rays outside the cone; any ray that turns back beyond r = 3; wavefronts that enter the oval.

**Common mistakes:** thinking light "slows down and stops rising" like a ball (locally it always moves at c; its direction bends); thinking nothing escapes from near the horizon (18% of the fan does); reading the funnel as a pit things slide down (it is the shape of space, not a force field); treating r = 3 as the horizon.

## One glance

A lamp at the lip of a huge hole: nearly everything it pours out bends back into the dark, and one red share gets away.

## Direction A

**ART DECO. "The plume": rays on a funnel, seen from high above.**

- **Canon:** Deco sunburst with exact angular spacing. The two scrolls of the plume, left and right of the red fan, are the ornament. The scrolls are unequal because the lamp is off axis: keep that tension.
- **Surface and view:** funnel, sign = +1, `Camera(-90, 60)`. Lamp azimuth 68 degrees, so it sits on the far lip, right of centre. Origin at page (100, 165) mm, 40 mm per M.
- **Masses and void:** the throat is a bare white oval about 160 mm wide, low and left of centre, cropped by the bottom frame. A thick black mane of falling rays wraps its upper edge and both flanks. The red fan fills the top and right and leaves through three sides of the frame.
- **What the pen draws:** 1024 rays, each whole, from the lamp to the horizon or the frame, plus the horizon oval. Nothing else.
- **Encoding:** launch angle -> line, equal steps of 360/1024 deg. Fate -> pen. Density -> how light spreads out on curved space.
- **Density:** black lines sit 0.5 to 1 mm apart by themselves; the red opens from 0.6 mm to 5 mm at the frame. That is the tone ramp. A prototype with these numbers measured 30 m of ink, 485 strokes, gate PASS. 512 rays at 34 mm per M gave 20 m, noticeably lighter.
- **At the lamp:** 1024 lines cannot meet in a point. Draw them in `octave_order` and pass them through `release` (gap 0.55 mm): each ray becomes separate where the pen can first tell it from its neighbour. This makes nested rosettes, a Deco motif that comes from the pen's width. The rosette edges must be clean; ragged bits are a defect to fix.
- **Free to push:** crop, scale, lamp azimuth 50 to 80 degrees, elevation 57 to 65, ray count 512 to 1024 (a power of 2). A bold version may crop the oval on two sides.

## Direction B

**SWISS. "The bell": wavefronts of one flash, seen from the side.**

- **Canon:** one monumental form, radical white space, two pens. The form is a bell cut by the right and bottom frame; the left is empty paper.
- **Surface and view:** the same surface the other way up, sign = -1, `Camera(-90, 28)`. Horizon oval at the top, cropped by the top frame; flanks flaring down to the left. Lamp azimuth -78 degrees, on the near face. Origin at page (190, 42) mm, 46 mm per M.
- **Masses and void:** the bell covers the right two thirds. The blank oval sits at the top. The large white quiet zone is upper left, bounded by the bell's own silhouette. The lamp is a bull's-eye right of centre.
- **What the pen draws:** 120 wavefronts, t = 0.2, 0.4 ... 24 M, plus the horizon oval. No rays. Each front is one curve that begins as a small ring round the lamp, swells down the flank, and is held back along the horizon.
- **Encoding:** time -> successive lines, equal steps of 0.2 M on far-away clocks. Fate of each piece of light -> pen: a front is red where |psi| < 32.68 deg, black elsewhere, so a red wedge opens downward out of a black field. Spacing -> how fast light gets away as seen from far off: wide on the flank, vanishing at the horizon.
- **Density:** fronts are 1 to 4 mm apart on the flank and close to 0.55 mm at the rim. Near the horizon the spacing on the surface is z(1 - exp(-dt/4)), so infinitely many fronts fall under any pen. Use `collar_keep`: when the gap drops below 0.55 mm only every 2nd front goes on, then every 4th. The prototype measured 15.4 m, 314 strokes, gate PASS. For more weight use dt = 0.15 to 0.18.
- **Keep t at 24 or less.** Later fronts have gone round the hole and return across the earlier ones from behind; the page fills with crossing dashes and the bell is lost.
- **Free to push:** elevation 20 to 32, lamp azimuth -60 to -85, scale 40 to 50 mm per M, dt.

## Cut policy

A line may end only at:
1. the page frame;
2. the horizon r = 2 (rays touch the oval exactly; fronts never reach it, and the thin white gap that remains is true);
3. the silhouette of the surface, or the horizon disc, when either is in front (`visible` decides, exactly);
4. **the pen's resolution, in two declared places only:** at the lamp (Direction A, `release`) and in the horizon collar (Direction B, `collar_keep`), where true lines lie closer than 0.55 mm.

A colour change on a front (Direction B) is not an end: the red piece must start exactly where the black one stops, with no gap. Nothing is cut at crossings. No dashes anywhere, above all not along the silhouettes.

## Pens

1. **Black 0.3 mm: light that falls back.** Also the horizon oval, where it ends.
2. **Red 0.3 mm: light that escapes.** Nothing else may be red.

No third pen.

## Type

None.

## Forbidden

- Wireframe, meridians, rings of constant r, an r = 3 circle, axes, arrows, a cone outline, angle marks, labels: that is the textbook light-cone figure.
- A funnel floating whole in the middle of the sheet with white all round, or a lamp in the dead centre.
- Fewer than 360 rays (A) or 80 fronts (B): a timid line plot.
- Filling, hatching or shading the horizon oval. It is the void of the composition.
- Hatching on the surface as a decoration. All tone comes from the light itself.
- Rays and fronts together on one sheet: they form a graph-paper net, which the owner marked bad.
- Drawing it flat in the (x, y) plane: that repeats wave 1 field diagrams.
- A symbol for the lamp (sun, star, dot). The convergence is the lamp.

## Build notes

Imports, from a `piece.py` in `studio/plates/fountain/rounds/rNN/<line>/`:

```python
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))   # studio/plates/fountain/data
from physics import *      # fan, Light, dense_fan, octave_order, escape_angle, flamm, visible, R0
from draw import *         # frame, resample, page_runs, release, collar_keep
from forms import Camera
```

Direction A core:

```python
S, sign, lamp = 40, +1, np.radians(68); cam = Camera(-90, 60); B = frame(100, 165, S)
L = Light(fan(1024), t_max=60); black, red, pieces, esc = [], [], [], set()
for i in octave_order(L.psi):
    q = page_runs(resample(flamm(*L.ray(i, 16), sign, lamp)), cam, B, visible, sign)
    pieces += q
    if L.escapes[i]: esc |= {p[-1].tobytes() for p in q}      # release trims starts, never ends
o = cam.project(flamm(R0, 0.0, sign, lamp)[None])[0][0]
for p in release(pieces, 0.55 / S, o): (red if p[-1].tobytes() in esc else black).append(p)
```

Direction B core:

```python
S, sign, lamp, dt = 46, -1, np.radians(-78), 0.2; cam = Camera(-90, 28); B = frame(190, 42, S)
L = Light(dense_fan(2400), t_max=25); e = abs(L.psi) < escape_angle()
for k in range(1, 121):
    r, a = L.front(k * dt); P = flamm(r, a, sign, lamp)
    keep = collar_keep(k, r, dt, S * np.cos(np.radians(28)))
    # for each run of (e & keep) -> red, (~e & keep) -> black: page_runs(resample(P[run]), cam, B, visible, sign)
```

- **Joining red to black in B:** extend each red run by one sample at both ends, so the colours meet. `lens.runs(mask)` gives the runs.
- **Horizon oval:** `flamm(np.full(1500, 2.0), np.linspace(0, 2*np.pi, 1500), sign)` through `page_runs`.
- **Hidden lines:** use `physics.visible`, not `forms.HiddenLine`. The depth buffer left a fringe of dashes along the silhouettes in tests. `visible` is exact for this surface and was checked against brute-force marching. Always `resample` (step 0.02 M or finer) before testing.
- **Finish:** return layers as `(label, colour, strokes, 0.45)` with `bounds=B`. Both code blocks here were run with that and the default `retrace=3`: A 30.1 m, 485 strokes, hotspot 48 mm; B 15.4 m, 314 strokes, hotspot 45 mm; both gate PASS. This is the floor to improve on, not the finished plate: `finish` still breaks a few near-parallel crossings (the red rays that have gone round the hole, lower right of A). Exempt those rays from the spacing (own layer, same red, spacing 0) so they run whole.
- **Trouble spots to look at on a zoomed render:** the right flank of the plume in A, where the surface turns edge-on and rays pack together; the lower ends of the oval in A; the left silhouette and the collar in B, where the thinned fronts end. Small stubs there are what a critic will call chopped.
- **Stroke order:** draw the oval first, then black, then red, so red yields to black where they touch.
- **Speed:** each prototype took about 15 s on the loaded machine. `Light` with 1024 rays to t = 60 takes about 1 s; the visibility test is most of the rest.
- **Not needed:** `lens.Lens`, the tables, `forms.hatch`, `forms.text`.
