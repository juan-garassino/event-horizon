# ONE LINE — it trembles where the light is loud, goes still, and falls in

**Essence:** A single thread is wound over the whole disk and seen through the bent light of the hole; it shakes in proportion to the light that reaches us, wildest on the side rushing toward us.
At 6M the light goes out, the thread stops shaking, and it runs in free fall down to the horizon, where it ends.

## The true thing

**The phenomenon**
1. Light from a flat disk bends round the hole, so the far half of the disk is lifted into an arch above it.
2. Gas on the left comes toward us and its light is boosted; gas on the right recedes and is dimmed. At 10M and 80 degrees, left is 17 times brighter than right.
3. A thin disk emits nothing at its inner edge, 6M, and is brightest near 9M to 9.5M.
4. Inside 6M no circular orbit is stable: gas falls to the horizon in a little over one more turn.
5. A second image, the ghost, made of light that went round the back, shows as one thin arc in the gap.

**Conventions (M = 1).** `alpha` is the angle on the SKY: 0 straight below the hole, 90 right (receding), 180 above, 270 left (approaching). `phi` is the azimuth on the DISK: 0 nearest us, growing the way the gas moves. `incl` is measured from the disk's axis (80 = nearly edge-on). On the page, x = b sin(alpha), y up = -b cos(alpha).

| Quantity | Formula | Where it comes from |
|---|---|---|
| Image radius b | the ray (du/dpsi)^2 = 1/b^2 - u^2 + 2u^3, u = 1/r, sweeps gamma + n pi from infinity to r | `P.b(n, alpha, r, incl)` |
| Swept angle | cos(gamma) = cos(alpha) / sqrt(cos^2(alpha) + cot^2(incl)) | `P.sweep_angle`; same as `fast_geodesics.cos_gamma_vec` |
| Sky angle and disk azimuth | tan(phi) = cos(incl) tan(alpha), quadrant kept; add pi for the ghost | `P.azimuth`, `P.sky_angle` |
| Redshift | 1+z = (1 + r^(-3/2) b sin(incl) sin(alpha)) / sqrt(1 - 3/r), circular orbits, r >= 6 | `fast_geodesics.redshift_vec` |
| Observed flux F | Novikov-Thorne flux / (1+z)^4; zero for r <= 6 | `fast_geodesics.flux_observed_vec`, through `P.flux` |
| Thread outside 6M | dr/dturn = pitch + growth (r - 6), with r FALLING as phi grows | `P.thread` |
| Thread inside 6M | dr/dphi = -(r^2/L) sqrt(v^2 + (6/r - 1)^3 / 9), L = 2 sqrt 3 | `P.plunge`, used by `P.thread` |
| Horizon curve | direct image of the disk-plane circle r = 2 | `P.horizon_line` |

`P` is the new module `studio/plates/spiral/data/physics.py`. It exists because the kit tables stop at 6M, and because for rays with b < 3 sqrt 3 (under and beside the hole, small r) they use Luminet's Newtonian ellipse, which is up to 4.5% off there. Elsewhere the two agree to about 1e-5. Its `check()` passes.

**The inner end.** Inside 6M the thread is a real free-fall path, with the angular momentum of the 6M orbit and an inward speed v = pitch x L / (72 pi), so it leaves the wound part without a kink: v = 0.031 for pitch 2.0, 0.040 for pitch 2.6. From 6M to the horizon it makes 1.32 and 1.18 turns. The wound part outside 6M is NOT a gas path; real inflow there is wound far more tightly.

**Allowed simplifications**
- The pitch of the winding is chosen for the pen.
- The falling gas is dark and transparent, so the ghost shows through it.
- One curve stands for the whole ghost. Above the hole at 80 degrees, every ghost radius from 6M to 390M lands within 0.14M, about 0.7 mm. It spreads at the feet, so the curve there is specifically the circle r = 9.55M, where the emitted flux peaks.
- The disk's opaque sheet is taken to begin at the thread's innermost turn with r >= 6, up to one pitch outside 6M.
- Light travel time is ignored: the pattern is fixed, not a snapshot of moving gas.

**A lie would be**
- wobble tied to emitted flux, or to 1+z alone, instead of observed flux;
- the bright side on the right;
- wobble inside 6M;
- crest height clipped by lack of room, so a bright place looks dim;
- a sky angle used as if it were the disk azimuth;
- an outline round the "shadow" passed off as the horizon curve.

**What people get wrong**
- The front and back of the disk at the same radius are equally bright (sin(alpha) = 0 at both). The front only looks darker with ink because foreshortening squeezes the lines.
- The brightest place is not the inner edge. That edge is dark.
- The empty shape in the middle is the horizon's image, smaller than the shadow (radius 5.196M). At 80 degrees it is 7.8M wide and 4.7M high, and sits above centre.
- Rounds 1 to 3 wound the thread outward along the gas's motion. Falling gas trails the other way.

## One glance

One line spirals in, shakes hard on the left where the light comes at us, falls silent, and drops into the hole.

## Direction A

**The trembling landscape.** Nearly edge-on, many turns, read as tone from 3 m.

- **The pen draws** the thread across the whole sheet at 80 degrees: the arch over the hole, long flat lines in front. The strands are close enough to merge into a grey flare on the left.
- **Position:** the lensed place of the thread.
- **Crest height:** the share of the free half lane that is filled = (F/Fmax)^0.7. It is a tone scale. Crest heights in mm may only be compared within one lane width; say so in NOTES.md.
- **Wavelength:** fixed at 1.9 mm across the strands. It carries no meaning, so keep it constant.
- **Mass:** the flare left of the hole, x 90 to 150 mm, y 90 to 120 mm.
- **Quiet zone:** the wide, nearly still lines across the bottom third, plus the bare paper inside the horizon curve.
- **Set-up:** 80 degrees, 5.2 mm per M, hole at (190, 108) mm from the top left, pitch 2.0, growth 0.14, phi6 5.72. The sheet reaches r = 93M; the thread is computed to 395M, so every outer end is at the frame.
- **Tested start:** gate PASS, 20 strokes, 8.3 m of ink, crowded share 0.001, hotspot 28 mm, tightest gap between turns 2.15 mm.
- **To push:** make the flare dominate more (try power 0.7 to 1.0) and calm the stair-step look of the wave on the upper shoulders, where strands run almost along the thread.

## Direction B

**The signal.** Closer, higher viewpoint, few turns, a wave you can read crest by crest at 1 m.

- **The pen draws** about five big turns at 60 degrees, cropped by the page, round a large open centre where the still thread, the ghost arc and the horizon curve have room.
- **Crest height:** 9.5 mm x F/Fmax, one linear scale for the whole sheet. A crest twice as high means twice the light.
- **Wavelength:** 4.5 mm x (1+z), measured across the strands. This is the real stretching of the light: near the hole, waves on the left are short (1+z down to 0.82) and on the right long (up to about 1.7).
- **Position:** as in A.
- **Mass:** the tall waves left of the hole, x 100 to 150 mm.
- **Quiet zone:** the smooth centre, about 80 mm wide, right of the middle of the sheet, and the open lanes on the right.
- **Set-up:** 60 degrees, 7.0 mm per M, hole at (198, 112) mm, pitch 2.6, growth 0.2, phi6 0.52. The sheet reaches r = 32M.
- **Tested start:** gate PASS, 9 strokes, 5.1 m of ink, crowded share 0, hotspot 16 mm, tightest gap between turns 10.2 mm.
- **To push:** a stronger crop, or one turn fewer. The largest crest that fits this set-up is 10.57 mm; above it `P.line` raises an error rather than clip.

## Cut policy

A line may end in three places only:
1. **The page frame**, 15 mm from the sheet edge. Turns should cross it at a clear angle. If a turn only grazes it, so that crests are sliced off, move the hole or change `phi6`. A sliver under 15 mm at the frame is dropped whole.
2. **The horizon curve.** The thread ends on it, once. That curve is drawn, so the ending is visible.
3. **Behind the disk.** The ghost ends where it meets the thread's innermost turn with r >= 6, touching that line. It never ends on bare paper.

The horizon curve is closed and has no end. No other end is allowed: none at r = 6, none at an outer radius, none for spacing.

**Crowding is solved before drawing:**
- The tightest place is just below the hole, where a pitch of 1M is only 0.17M wide on the sky at 80 degrees (0.5M at 60). Pick pitch x that factor x mm-per-M >= 1.5 mm. Round 3's pitch of about 0.7M gave under 0.5 mm.
- Growth opens the outer turns. Use fewer turns, not lifted pens.
- The wobble moves b at fixed alpha, along the ray from the hole's centre, and stays inside its own half lane with 0.9 mm kept clear. Turns then cannot cross.
- The wave's phase advances with b x mm-per-M x d(alpha), not with arc length. That keeps strands half a wavelength apart, so keep the wavelength at 1.8 mm or more.
- Automatic spacing stays off: no fourth entry in a layer tuple.

## Pens

1. **Black, `#111111`: the first image.** The thread, and the horizon curve it ends on.
2. **Red, `#c8102e`: the ghost.** Light that went round the back. One curve.

No third pen. Changing pen along the thread would break the one line.

## Forbidden

- Labels, arrows, axes, a scale bar, a circle marked "photon sphere": anything of the textbook.
- An outline at 6M, or an outer rim of any kind.
- Several ghost arcs, or ghost dashes at the feet (rounds 1 to 3).
- Displacing the wave along the line's normal. That made the crossing petals at the left tips and the moire under the hole in every round so far.
- A uniform nervous tremor in the far turns: below 0.15 mm in total the line is drawn straight.
- Concentric closed rings in place of one spiral.
- The dead-centred hole of rounds 1 to 3, or the finite "flying saucer" disk of rounds 1 and 2.
- Filling the hole with ink, glow effects, stars.
- A and B converging: A stays tone at 80 degrees, B stays a readable wave at 60 degrees or less.

## Build notes

**Working start.** This `piece.py` is Direction A, and it was run through `scripts/studio_render.py`:

```python
import sys; from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if p.name == "spiral") / "data"))
import physics as P

def piece():
    incl, wind, at = np.radians(80), (5.2, 2.0, .14, 5.72), (190, 108)      # mm per M, pitch, growth, phi6; hole in page mm
    d = P.line(incl, *wind, power=.7, wavelength=1.9)
    return {"layers": [("thread", "#111111", P.to_page(d["xy"], *at) + P.to_page(P.horizon_line(incl, wind[0]), *at)),
                       ("ghost", "#c8102e", P.to_page(P.ghost_line(incl, *wind), *at))], "bounds": P.BOUNDS}
```

For Direction B: `incl` 60 degrees, `wind = (7.0, 2.6, .2, .52)`, `at = (198, 112)`, and `P.line(incl, *wind, power=1.0, wavelength=4.5, amp=9.5, doppler=True)`.

- These are starting points that pass the gate, not finished plates. Composition, winding and weight are the designer's.
- `P.line` also returns `alpha, r, z, tone, room, gap, mean` for every sample. Print the smallest `gap` on the page and the highest crest in NOTES.md.
- `P.BOUNDS` makes one unit exactly 1 mm. Keep it, or the mm values above stop being true.
- The renderer resamples to about 0.5 mm. That is fine at 1.9 mm wavelength; do not go shorter.
- Changing `phi6`, pitch or scale changes which turns graze the frame. Re-check every stroke end afterwards.
- `ghost_line` ends on the thread's mean line. If a crest there is taller than about 1 mm, trim the ghost to the drawn wave so it touches it.
- Use `P.b` and `P.image` rather than the kit's `Lens` here, so the thread is seamless through 6M.
- Fmax from `P.flux_peak`: 3.84e-5 at 80 degrees (r = 9.0M), 2.89e-5 at 60 degrees (r = 9.3M).

**F/Fmax for checking a drawing**

| Incl | r | front and back | right | left |
|---|---|---|---|---|
| 80 | 10M | 0.173 | 0.054 | 0.919 |
| 80 | 30M | 0.039 | 0.020 | 0.089 |
| 60 | 10M | 0.230 | 0.081 | 0.958 |
| 60 | 30M | 0.052 | 0.028 | 0.106 |

**Earlier rounds**

| Round | What went wrong | Answer here |
|---|---|---|
| r01 | crossing petals on the left, moire under the hole, ghost nearly solid, ring overdrawn | wave along the ray, wider pitch, one ghost curve |
| r02 | owner: cut lines, and lines that "respect too much the boundaries of the disk"; loose ends at 6M and 50M | thread runs from the frame to the horizon |
| r03 | gate FAIL: crowded share 0.056 (limit 0.03), hotspot 53 mm (limit 45) at (122.5, 122.5), 48 strokes, 13.6 m; ghost chopped into dashes at the feet; loose inner end | tested starts: at most 0.001 and 28 mm, 20 strokes or fewer |

What to keep from round 3: lines that fill the sheet and leave through the frame, and the large still far field.
