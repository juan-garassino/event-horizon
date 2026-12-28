# Critique: pop-holes r08 opus (draughtsman + art director, judged cold from the PNG)

**Art 8.0, science 8.2. Better than r07.** Every line now closes and nothing is chopped. The price is tone: the hole
is no longer the darkest thing on the sheet, and the pieces behind the disk have become separate islands.

Positions are mm from the top-left corner. Crops: `drafts/crit_*.png`. "Tone" is the share of ink in a 5 mm window.
stats.json reports 0 crash_ends and 0 open_ends, so there are no crash_at places; I zoomed wherever forms meet.

## Owner's notes
1. **r06 "the cut! instead of tangency merges": half met.** The cut is gone: all 573 strokes are closed loops. But the
   forms behind the disk do not merge into it; they round off and stop about 1 mm short:
   - the shadow cap at (161,96) and (90,119)
   - the photon ring at (165.5,94) and (85,118)
   - the lower piece of the shadow at (109,138) and (157,123)
   - the red under-image at (92,142) and (173,117)
2. **r07 "trims?", box x159-185 y81-104: met.** r07 had photon-ring lines stopping dead at (165,96), hole rings chopped
   along (155-162, 98-102), and red disk lines ending in slivers at (164-176, 85-101). All are gone. The red lines turn
   the corner whole, opening from about 1 mm to 1.7 mm. What remains is the pinched corner of the two ring lines at (165.5,94).
3. **r07 "too offset, parallel, no scaling but stable", box x99-148 y79-123: met.** r07 had one 0.50 mm pitch around a
   bullseye at (125,105). Now the pitch grows steadily from 0.52 mm at the rim to 1.0-1.7 mm at an off-centre focus
   (121,91.5), with no jumps. It went too far in tone (artistic fix 1).

## Against the base (r07)
- **Better:** no trims, no slivers, no hatch ends; the hole has depth; the disk's red breathes, 0.5 mm on the near side
  against 1.4 mm at the two far ends; the lensed spots deform as contour islands, close to the Lensed Sky line quality.
- **Lost:** weight and pop flatness. Ink 42.1 to 32.3 m, blue 18.7 to 13.4 m. The spots were solid colour and are now
  thin targets. The bold unbroken Einstein ring is now interlocked slivers at the top (90-153, 21-31) and bottom
  (80-160, 168-189). In r07 the shadow read as one sphere passing behind the disk; now it reads as a dome and a leaf.

## Technical fixes
1. **Make the hidden forms go behind the disk.** Along the disk's front edges, bend the last lines until they run along
   the black contour and merge into it (`field.merge`, ease 8-12 mm) instead of turning a rounded corner. Places: cap
   and photon ring at (85-92, 117-120) and (161-166, 93-98); under-image at (92-100, 141-146) and (168-174, 117-125).
2. **Free the photon ring from the chord.** Its two red lines run on along the front edge from (88,120) to (163,97), so
   a ring of light becomes the outline of a dome. Keep them only on the arc from (85,117) over (125,66) to (165,94),
   and let each end merge into the disk's inner contour.
3. **Repair the under-image's ends.** The left end flares outward with an S-bend at (96-106, 141-147) and the right end
   is a blunt thumb at (173,118). Keep the arc's own curvature until it meets the disk edge. The inner loops ending at
   (105,150) and (117,154) are uneven too: make the gaps step evenly from 0.5 to about 1.2 mm.
4. **Even the gap between sky and disk.** Three spots nearly touch it (about 1 mm: (207,95), (191,50), (204,57)) while
   others clear it by 2 to 4 mm ((172,40), (46,144), (28,112)). The one at (205-210, 95-110) has a square shoulder at
   (206,99) and looks pushed flat. Give all of them one clear gap of about 2.5 mm and a tapered tip.

## Artistic fixes
1. **Make the hole the darkest form again.** Its core has tone 0.16, as light as the red disk (0.12-0.25), and its rim
   0.33. The darkest place on the sheet is the red front band at (130,120), tone 0.43. In a squint the eye goes there,
   not to the hole. Keep the scaling and the off-centre focus, but run 0.48 mm to about 0.9 mm and open it only in the
   last third, so the hole averages about 0.40. Open the front band slightly, from 0.49 to about 0.6 mm.
2. **One hole, not two.** The lower piece (109-157, 123-143) has its own focus at (134.5,136) and gaps up to about 3 mm
   at its left end, so it reads as a leaf. Give both visible parts one tone and one flow, as if the same disc
   continues under the red band: same pitch at the shared rim, focus leaning toward the disk.
3. **Bring back pop mass in the blue.** Flat colour and bold repetition are the canon. Tighten the loops inside the
   spots to about 0.5-0.6 mm near the hole (x 40-215) and let them open toward the right edge, so the spots are solid
   near the hole and light far away. Target about 17-18 m of blue.
4. **Restore the Einstein ring as the second read.** Make it one continuous swelling band around the disk, about 4-5 mm
   thick at the top (125,23) and bottom (125,184), with the neighbouring spots merging into it. Also check the
   undersized spots at the margin, (17,26), (44,18), (237,193) and (281,144): they are about half the size of their
   neighbours and look shrunk to fit. Let the size ramp decide, or leave them out.

## Space, balance, science
- **Space deforms visibly: yes.** The calm small lattice on the right (x 240-282) stretches into arcs at the hole, and
  small secondary images sit inside the ring (80-195, 111-178). This is the plate's best idea; keep it untouched.
- **Balance holds.** The tilted disk, heavy on the left, is answered by the fading lattice on the right, and the white
  crescent between disk and shadow is a well-shaped rest.
- **Science is sound:** far side lifted over the shadow, under-image below, shadow a true circle where visible (radius
  37.9 mm). It loses points for the photon ring drawn along the disk edge, where no light ring exists, and for a hole
  drawn lighter than the disk in front of it.
