# LIGHT STANDS STILL — The horizon is outward light that never leaves.

**Essence:** In a freely falling observer's time, light aimed outward moves at 1 - sqrt(2M/r): it escapes outside 2M, hangs in place at 2M, and is carried to the singularity inside even though it points outward. The horizon is never drawn. It is the empty place that opens between light that leaves and light that does not, and inside it every future ends at r = 0.

## The true thing

1. Space behaves like a river falling inward at sqrt(2/r). Light aimed outward swims against it at speed 1. Outside r = 2 it wins, at r = 2 it holds its place, inside r = 2 it loses.
2. Two outward rays that start a hair apart on either side of r = 2 stay together for a long time, then part: their distance from r = 2 grows as e^(T/4) (surface gravity 1/4).
3. The outer one leaves for ever. The inner one, still aimed outward, reaches r = 0 at a finite time.
4. Things that fall (light aimed inward, matter dropped from rest far away) cross r = 2 with no kink, pause or mark.

Equations (G = c = M = 1; T is Painleve-Gullstrand time, the clock carried by observers falling from rest at infinity; every constant is zero at r = 0):
- Outgoing light: dr/dT = 1 - sqrt(2/r); T = r + 2 sqrt(2r) + 4 ln|sqrt(r/2) - 1| + c.
- Ingoing light: dr/dT = -1 - sqrt(2/r); T = -r + 2 sqrt(2r) - 4 ln(sqrt(r/2) + 1) + c.
- Rain (matter from rest at infinity): dr/dT = -sqrt(2/r); T = c - (sqrt2/3) r^(3/2).
- An outward ray that starts at r0 < 2 reaches r = 0 after T = -[r0 + 2 sqrt(2 r0) + 4 ln(1 - sqrt(r0/2))] (17.98 for r0 = 1.99).
- At fixed T space is flat, so r is a real ruler distance and a flash is a real circle of radius r. Direction B depends on this.

Source of every quantity: NEW physics, `studio/plates/watershed/data/physics.py`; nothing comes from `eventHorizon/physics` or the lens tables. Its `check()` passes. It asserts the closed forms by finite difference, null and timelike slopes in the metric, a separate ODE integration on both sides of r = 2, the ray at r = 2 staying at 2, the e^(T/4) growth, the tortoise-coordinate relation outside, the 4/3 rain time from horizon to centre, and Direction B's outline.

May be simplified: only radial light; only the equatorial plane (B's circles stand for spheres); a finite window in r and T; leaving a small band around r = 2 unlit at the start, because nobody sent light from there.

Would be a lie: a kink, mark or slowdown of falling things at r = 2; an inner ray that moves outward even briefly; an outer ray that falls back; bending the r or T scale inside one sheet; moving the void away from r = 2; a singularity drawn as a point that light orbits.

Commonly wrong:
- "Light inside is pulled back like a ball thrown up." It never rises at all; r falls from the first instant.
- "Everything freezes at the horizon." Only light aimed exactly outward stands still. What falls goes straight through.
- The backlog line "the rest through the right frame" is wrong for outgoing rays: traced back in time they all approach r = 2, so every one enters through the bottom frame. Only ingoing light and rain enter at the right.
- Equal 0.5 mm steps of r at the bottom do NOT plot cleanly: the lines lean, so their true spacing collapses (tested at 0.6 mm: 25 percent crowded, hotspot 177 mm, FAIL). Space them across the lines instead; `comb()` does this.

## One glance

Light that was together is torn in two: one part sweeps away, the other folds over and dies, and bare paper opens between them.

## Direction A

**"The Blade": SWISS. Flat by declared choice. Spacetime itself, time running up.**

- **Masses and void.** Coordinates in mm inside the 267 x 180 frame, origin bottom left. The left frame edge IS r = 0. A white blade enters at the bottom, 90 mm from the left (one third across), 5 mm wide. It is 23 mm wide at mid height, 50 mm at three quarters, and at the top its right edge is at x = 128 while the left mass has already folded into the left edge at y = 168, so the white runs into the top left corner. Right of it is one huge dark field leaning away to the top right corner. Left of it is a smaller dark mass, combed over like a breaking wave, that hits the left edge square on.
- **The pen draws** about 310 whole outgoing rays (84 inside, 227 outside).
- **Encoding.** x = kx r, y = kT T, both linear. The angle of a line is the speed of outward light there: vertical at r = 2, leaning right outside, flat to the left at r = 0. Density is the light left over: rays start evenly spaced and thin out as e^(-T/4) near the horizon, so the tone ramp from black foot to open top is physics.
- **Density law.** Start radii from `comb(...)`: rays 0.60 mm apart measured across the lines, one law for the whole row, with an unlit gap centred on r = 2. The gap is about eight times the line spacing and keeps roughly that ratio as it grows, which is why it reads as one blade and not as one gap among many.
- **Accent.** One red rain worldline from the bottom right crosses field, blade and wave without a kink and ends on the left edge. One is stronger than five.
- **Ingoing light.** The editor's dense second flood was tested and rejected: near r = 0 both families go flat and run on top of each other (at 5 mm spacing 9 percent crowded, FAIL), and it greys out the void. If you want it, use blue at 20 mm spacing or wider, in place of the red line.
- **Seeds, both PASS:** kx 45, T height 12, d 0.60, gap 5 (37 m, crowded 0.4 percent, hotspot 46); or a heavier right field, kx 30, T height 14, d 0.60, gap 4 (42 m, 0.3 percent, 48).
- **What to push.** Size and position of the blade, the weight of the wave on the left, where the red line crosses. Do not decorate the field.

## Direction B

**"The Bell": ART DECO. The same two families as solid 3D forms: a dome closing inside a bowl that opens.**

- **What it is.** Send two flashes outward from circles just inside and just outside r = 2. Stack their wavefronts, one circle per tick of time, upward. The outer flash flares into an endless bowl. The inner flash, also aimed outward, narrows and shuts into a dome at r = 0. From the top of the dome a red spike rises: the singularity, which is all that is left at that place from then on.
- **View.** Orthographic, elevation 8 to 12 degrees. The near half of the bowl is removed along the vertical plane through the axis, so we look into it. The dome stays whole and hides what is behind it.
- **Masses and void.** The dome is the darkest mass: about 156 mm wide at the foot, 95 mm high, axis at x = 95 mm, so it is left of centre and heavy. The bowl fills the sheet above and behind it and is cropped by the left, top and right frame. The void is the bare lower right quarter under the bowl's sweeping edge. The horizon is the thin place at the foot where dome and bowl almost touch, 4 mm apart, before they part.
- **The pen draws** only circles of light, about 340 strokes, plus the two edge lines of the bowl. Those edges are themselves outgoing rays.
- **Encoding.** Height = time, linear. Radius = r, linear, true circles. Ring spacing along the surface is how fast that light moves: packed where it hangs, wide where it runs.
- **Density law.** Equal ticks of T. The dome shows every tick (0.62 to 0.70 mm apart), the bowl every second tick, so the trapped light is dark and the escaping light is pale. One constant ratio, never varied inside a surface.
- **Seeds, all PASS:** eps 0.05, kx 40, T height 22, axis 95 with elevation 12, tick 0.70 mm, bowl every 2nd (32 m, crowded 1.6 percent, hotspot 51); the same with elevation 8, tick 0.62 mm (37 m, 0.5 percent, 50); axis 180, kx 36, T height 24, eps 0.04, elevation 10, tick 0.70 mm (29 m, 0.7 percent, 50).
- **Failures:** elevation 18 to 30 at 0.60 to 0.65 mm. Rings pile up on the dome's outline (5 to 12 percent crowded, hotspot 68 to 104).
- **What to push.** Monumentality and crop: a larger dome, a harder off-centre axis, a bigger bare corner. The dome must look solid at 3 metres.

Ink: the usual target is 15 to 30 m. These seeds run 29 to 42 m because mass is the point; the editor expected about 45 m and the gate passes.

## Cut policy

- **A:** a ray ends only at the page frame. The left frame edge is the singularity, so lines that reach it end there truly. Every outgoing ray starts on the bottom frame.
- **B:** a ring ends only at the page frame, behind the dome, on the dome's own outline (its far side is hidden by itself), or on the bowl's cut edge, which is drawn as a continuous line. The red spike starts where the dome closes and ends at the top frame.
- Nothing ends at r = 2, in either direction. No fading, thinning, dashes or automatic lifting: leave `finish` at `spacing=0`.
- If something is too crowded, change the spacing for the whole family, never locally.

## Pens

- **Black:** light aimed outward.
- **Red:** the fate. In A, one falling worldline that ends at r = 0. In B, r = 0 itself.
- **Blue (A only, optional, replaces red):** light aimed inward.

Use two pens. A third needs a reason.

## Type

None is the default. If a designer wants a title: `STILL`, outline capitals from `forms.text`, cap height 7 mm or less, set in bare paper (A: top left, clear of the last ray; B: lower right, on the frame margin). No other text.

## Forbidden

- Axes, ticks, labels, light cones, a dashed or solid line at r = 2, any label for the horizon: that is the textbook figure.
- Fewer than 200 outgoing rays in A, or a dome that reads as a wire cage in B: that is the timid line plot.
- Filling or hatching the void, or running a dense grain through it.
- A funnel, rubber sheet or lens-like disc image. B's bowl is light through time, not curved space: no radial wireframe on it.
- A visible front half of the bowl, see-through surfaces, or a dome on the sheet's centre line.
- Repeats of wave 1: the falling observer's sparse curtain, graph-paper grids, a small hole in the middle.

## Build notes

`piece.py` sits in `studio/plates/watershed/rounds/rNN/<line>/`:

    import sys
    from pathlib import Path
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "data"))
    from physics import comb, outgoing_ray, ingoing_ray, rain_line, bell
    from lens import BLACK, RED, BLUE        # studio_render.py puts studio/kit on the path

Work in mm, y up, and return `"bounds": (0, 0, 267, 180)`: the scale is then exactly 1 and the frame is the 15 mm margin. `finish` clips to it.

Direction A:

    kx, TH = 45, 12; kT = 180 / TH; rmax = 267 / kx
    rays = [outgoing_ray(r0, rmax) * [kx, kT] for r0 in comb(2 * kx, kx, kT, 267, d=0.60, gap=5)]
    rain = [rain_line(0.5 * TH, rmax) * [kx, kT]]        # first argument: when it reaches r = 0

Direction B:

    elev, kx, TH, eps, tick, axis = 12, 40, 22, 0.05, 0.70, 95
    ce = np.cos(np.radians(elev)); kT = 180 / TH / ce
    g = bell(eps, kx, kT, elev, T_from=-11, T_to=2.2 * TH, dT=tick / kT / ce, every=2, cx=axis)
    black, red = g["dome"] + g["bowl"] + g["cut"], g["spike"]

- Rays are closed form and drawn by radius, so there is no root finding. Each seed computes and renders in seconds.
- `bell` hides lines exactly, by formula. Do NOT use `forms.HiddenLine` here: tested, it leaves ragged stubs along the dome's outline. `T_from` must be negative enough for rings to fill the bottom frame.
- `comb` stops at r = 0.3; closer in, the rays would stack in the bottom left corner. The bare sliver there is under 3 mm high.
- In A, keep kT T for the red line away from the arrival height of a black ray on the left edge (all arrive flat, so they would overlap).
- Gate limits: crowded_share 0.03, hotspot 55 mm per 5 mm cell, 1500 strokes, 3 pens. Going below d = 0.55 mm in A or 0.60 mm in B needs a fresh gate run.
- No earlier rounds of this plate exist.
