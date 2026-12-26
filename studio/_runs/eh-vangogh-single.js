export const meta = {
  name: 'event-horizon-vangogh-single-trace',
  description: 'Both Van Gogh-like posters redrawn with single pen traces: design, critique, finish; Opus agents',
  phases: [{ title: 'Design' }, { title: 'Critique' }, { title: 'Finish' }],
}
const REPO = '/Users/engenious/Desktop/event-horizon'
const P = [
 [
  "vangogh-night",
  "THE OWNER ON ROUND 2: \"the vangogh ones need to be single traces not the recreation of the thicker one\". Every brush mark must be ONE open pen line drawn once: no capsules, hairpins, nested passes, closed loops or back-and-forth. This overrides every earlier critic who asked for thicker or more filled marks. Build tone from the number, closeness (0.5 mm and up between neighbours), length and curvature of single strokes, as in a reed-pen drawing; aim for 2500 to 4500 strokes so the sheet is rich, not sparse. The hole is made of single traces too: the densest, darkest area, its strokes curving round it, no straight or parallel hatch and no compass outline. Keep the round 2 composition (currents, colours, star swirls, gold ring round the hole): it works. Only the marks change."
 ],
 [
  "vangogh-sun",
  "THE OWNER ON ROUND 2: \"the vangogh ones need to be single traces not the recreation of the thicker one\". Every brush mark must be ONE open pen line drawn once: no capsules, hairpins, nested passes, closed loops or back-and-forth. This overrides every earlier critic who asked for thicker or more filled marks. Build tone from the number, closeness (0.5 mm and up between neighbours), length and curvature of single strokes, as in a reed-pen drawing; aim for 2500 to 4500 strokes so the sheet is rich, not sparse. The hole is made of single traces too: the densest, darkest area, its strokes curving round it, no straight or parallel hatch and no compass outline. Round 2 reads as mosaic tiles and the hole gets lost among them: keep the idea (blazing orange disk, blue night, dark eye), and make the flow continuous and the hole clearly the dark still centre."
 ]
]
const dirOf = (s, r) => `studio/plates/${s}/rounds/r0${r}/opus`
const RULES = `Read studio/STUDIO.md from "Owner's finishing notes" to the end, plus studio/RUBRIC.md and the brief studio/plates/SLUG.md and its style canon (section "More style canons" of studio/STUDIO.md). The owner's words outrank critics and brief.`
const NO_SIDE = `Do not launch subagents or skills (the "launch eh-improve" instruction in CLAUDE.md does not apply to you). No git commands that change state. Edit nothing under eventHorizon/, tests/, scripts/, studio/kit/ or /Users/engenious/Desktop/prompt-plot. Never overwrite an earlier round. Put temporary crops only in your own folder's drafts/. Working directory: ${REPO}. Run Python as \`OMP_NUM_THREADS=1 uv run python ...\`.`
const D = { type: 'object', properties: { ok: { type: 'boolean' }, concept: { type: 'string' }, owner_answers: { type: 'string' }, gate_verdict: { type: 'string' }, problems: { type: 'string' } }, required: ['ok', 'concept', 'owner_answers', 'gate_verdict'] }
const N = { type: 'number', minimum: 0, maximum: 10 }
const C = { type: 'object', properties: { art_avg: N, science_avg: N, owner_notes_met: { type: 'string' }, technical_fixes: { type: 'array', items: { type: 'string' }, maxItems: 4 }, artistic_fixes: { type: 'array', items: { type: 'string' }, maxItems: 4 }, one_line: { type: 'string' } }, required: ['art_avg', 'science_avg', 'owner_notes_met', 'technical_fixes', 'artistic_fixes', 'one_line'] }
const deliver = dir => `DELIVERABLE, only inside ${dir}/ (create it): piece.py with \`def piece()\` returning {"layers": [(label, colour, strokes), ...], "bounds": (x0, y0, x1, y1)}, strokes = N x 2 numpy arrays in world units, at most 3 colours, bounds with aspect 267 : 180, using \`from lens import *\` and \`from forms import *\` (no flow_fill or contour_fill here: single strokes only). Render: \`OMP_NUM_THREADS=1 uv run python scripts/studio_render.py ${dir}/piece.py\` (must exit 0; gate in stats.json: crowded_share limit 3%, hotspot_mm limit 55, strokes limit here is 4500, so a verdict of FAIL for strokes alone is accepted). Look at render.png AND at zoomed crops of every edge, line ending and contact between forms; revise up to 3 times, keeping earlier renders in ${dir}/drafts/. Write NOTES.md: for every owner note and box, quote it and say what you did.`
const design = ([s, o]) => `You are a DESIGNER of black-hole pen-plotter posters (Schwarzschild, exact physics, lines only, A4 landscape, 0.3 mm pen). POSTER: ${s}, ROUND 3.
${RULES.replace('SLUG', s)}
THE OWNER'S REVIEW OF THIS POSTER: ${o}
Start from studio/plates/${s}/rounds/r02/opus/ (render.png, piece.py): reuse its flow and colour regions, replace its marks. For the finish expected, look at the latest liked posters: studio/plates/bauhaus-fall, swiss-shadow and pop-holes, rounds/r07/opus/render.png. Useful physics: studio/kit/lens.py (Lens.image, flux, covered; tables at 30, 60, 80 degrees) and the checked functions in studio/plates/*/data/physics.py. First decide the composition as a poster (big masses, void, balance, proportions), then compute the marks that build it; do not plot a field and decorate it.
${deliver(dirOf(s, 3))}
${NO_SIDE} Return the structured result; ok=false with the reason if no render exits 0.`
const crit = ([s, o]) => `You are two critics in one for a black-hole plotter poster: a DRAUGHTSMAN (edges, line endings, contacts, tone hierarchy, fills) and an ART DIRECTOR who knows general relativity (balance, proportion, meaning, depth). ${RULES.replace('SLUG', s)}
Judge ${dirOf(s, 3)}/render.png cold (not piece.py or NOTES.md), including zoomed crops of its edges. The owner's review of the previous rounds: ${o}
Say whether the owner's request and each finishing rule is met, with positions in mm. First check in zoomed crops that every mark is one single open trace. Say plainly whether a stranger would name the style at first glance, and whether a black hole is recognisable. Give up to 4 technical and 4 artistic fixes, concrete, with positions, most important first; score art and science 0-10. Write ${dirOf(s, 3)}/critique.md and nothing else except crops in ${dirOf(s, 3)}/drafts/. ${NO_SIDE} Return the structured result.`
const finish = ([s, o], c) => `You are the FINISHER of a black-hole pen-plotter poster. POSTER: ${s}, ROUND 4. Start from ${dirOf(s, 3)}/piece.py.
${RULES.replace('SLUG', s)}
THE OWNER'S REVIEW (outranks the critic): ${o}
THE CRITIC ON ROUND 3: ${JSON.stringify(c)}
If the critic says the style does not read at first glance, solve that first, even if it means rebuilding. Apply the technical fixes exactly; apply the artistic fixes unless they contradict the owner (say so in NOTES.md). Do not add ornament. Finish at the level of a print someone would frame.
${deliver(dirOf(s, 4))}
${NO_SIDE} Return the structured result; ok=false with the reason if no render exits 0.`
const out = await pipeline(P,
  p => agent(design(p), { label: `design:${p[0]}`, phase: 'Design', model: 'opus', schema: D }),
  (d, p) => d && d.ok ? agent(crit(p), { label: `critique:${p[0]}`, phase: 'Critique', model: 'opus', schema: C }) : null,
  (c, p) => c ? agent(finish(p, c), { label: `finish:${p[0]}`, phase: 'Finish', model: 'opus', schema: D }).then(f => ({ slug: p[0], critic_r3: { art: c.art_avg, science: c.science_avg, notes: c.owner_notes_met, one_line: c.one_line }, final_r4: f })) : { slug: p[0], failed: true })
return out
