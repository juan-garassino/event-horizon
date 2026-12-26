export const meta = {
  name: 'event-horizon-styles-r6-r7',
  description: 'Style posters round 6 and 7 from the owner review: design, critique, then a finishing pass; Opus agents',
  phases: [{ title: 'Design' }, { title: 'Critique' }, { title: 'Finish' }],
}
const REPO = '/Users/engenious/Desktop/event-horizon'
const P = [
  ['bauhaus-disk', 'Build on r05 (thumbs up: "more more more"). Go further in richness and depth with the same tilted disk. r03 note on the black wedge: "the parallel lines black"; the wedge must stop being a comb of parallel strips.'],
  ['bauhaus-light', 'Build on r05 (up: "great direction but some things make no sense"). Boxes on r05: x229-287 y18-162 mm "parallel?" (the grey arc screen at right) and x4-93 y113-201 mm "is this offsets?" (the lamp at lower left). Rethink both elements so they clearly mean something and are not offset or parallel fills. r04 was rejected.'],
  ['bauhaus-shift', 'Build on r05 (up: "good but some are too trimmed"). Boxes on r05: x40-124 y170-192 mm "too trimmed" and x67-120 y30-49 mm "trimmed" (the outer ends of the two black wedges). Those wedges need natural ends.'],
  ['bauhaus-radii', 'r04 and r05 both rejected; r02 and r03 were thumbs up. Go back to r03 as the base (r02 note: "what are the other bodies?") and take a new, simpler path from there. Do not continue r05.'],
  ['bauhaus-fall', 'Build on r05 (up: "this is going in an incredible direction! but missing something"). r04 was also liked: "great! but some are too trimmed". Keep the r05 composition; find the missing thing: a second layer of true physics that makes the fall felt (tide, slowing signals, tipping light cones), not decoration.'],
  ['bauhaus-orbit', 'Build on r05 (up: "some of the edges are too trimmed"). Boxes on r05: x120-177 y117-153 mm "too trimmed" (the cut of the dark fan), x59-102 y121-148 mm "too tangent" and x220-259 y167-202 mm "too tangent" (the ribbon ends meeting the two discs).'],
  ['deco-rays', 'Build on r05 (up: "good but too trimmed"). Boxes on r05: x97-153 y47-78 mm "too trimmed" (the notch where the wings meet above the hole), x12-26 y19-48 mm "trimmed" and x254-287 y59-75 mm "trimmed" (the two outer ends of the black wing border).'],
  ['deco-disk', 'Build on r05 (up: "nice direction but needs more thought"). r04 was also thumbs up. Earlier: "this is not thinking about the interpretation correctly, is just putting some art deco style in the same shape I had before". Deepen the idea: why these scales, what each one says.'],
  ['swiss-shadow', 'Build on r05 (thumbs up, after four rejected rounds). Keep its composition; finish it: resolve the small eye in the middle and the belt-like red outline.'],
  ['swiss-time', 'r03, r04 and r05 all rejected; r05: "this needs to be rethought". Only r02 was liked. Start from a new idea for time slowing near the hole, in the Swiss canon. No ring of tiles, no dial of segments.'],
  ['pop-holes', 'r04 and r05 both thumbs up; r04 note: "some parts are too much of an offset, like the ring". Base: r05, taking the mass and the full dot sky of r04. The red disk and rings need solid flowing tone, no seam and no loose wire. One hole on the page.'],
  ['arcs-orbits', 'Build on r04 (thumbs up; r05 has no vote). r03 note: "needs review and a bit fewer parallel lines". The teal cells must not be nested offsets.'],
  ['science-poster', 'r04 thumbs up; r05 rejected: "this is going in the right direction but needs to get better as well, I don\'t like the one-line things (unless really thought and meaningful)". Boxes on r05: x162-204 y40-102 mm "why?" (the thin tapering line under the small body) and x59-145 y66-146 mm "why?" (the hole with its split red and grey core). Base: the mass of r04; remove unexplained thin circles and make the hole one clear dark form.'],
]
const dirOf = (s, r) => `studio/plates/${s}/rounds/r0${r}/opus`
const RULES = `Read studio/STUDIO.md from "Owner's finishing notes" to the end, plus studio/RUBRIC.md and the brief studio/plates/SLUG.md with its style canon in /Users/engenious/Desktop/prompt-plot/promptplot/generative/STYLES.md (read only). The owner's words outrank critics and brief.`
const NO_SIDE = `Do not launch subagents or skills (the "launch eh-improve" instruction in CLAUDE.md does not apply to you). No git commands that change state. Edit nothing under eventHorizon/, tests/, scripts/, studio/kit/ or /Users/engenious/Desktop/prompt-plot. Never overwrite an earlier round. Put temporary crops only in your own folder's drafts/. Working directory: ${REPO}. Run Python as \`OMP_NUM_THREADS=1 uv run python ...\`.`
const D = { type: 'object', properties: { ok: { type: 'boolean' }, concept: { type: 'string' }, owner_answers: { type: 'string' }, gate_verdict: { type: 'string' }, problems: { type: 'string' } }, required: ['ok', 'concept', 'owner_answers', 'gate_verdict'] }
const N = { type: 'number', minimum: 0, maximum: 10 }
const C = { type: 'object', properties: { art_avg: N, science_avg: N, owner_notes_met: { type: 'string' }, technical_fixes: { type: 'array', items: { type: 'string' }, maxItems: 4 }, artistic_fixes: { type: 'array', items: { type: 'string' }, maxItems: 4 }, one_line: { type: 'string' } }, required: ['art_avg', 'science_avg', 'owner_notes_met', 'technical_fixes', 'artistic_fixes', 'one_line'] }
const deliver = dir => `DELIVERABLE, only inside ${dir}/ (create it): piece.py with \`def piece()\` returning {"layers": [(label, colour, strokes), ...], "bounds": (x0, y0, x1, y1)}, strokes = N x 2 numpy arrays in world units, at most 3 colours, bounds with aspect 267 : 180, using \`from lens import *\` and \`from forms import *\` (use flow_fill for tone; contour_fill for plain discs only). Render: \`OMP_NUM_THREADS=1 uv run python scripts/studio_render.py ${dir}/piece.py\` (must exit 0; gate in stats.json: crowded_share limit 3%, hotspot_mm limit 55, strokes limit 1500). Look at render.png AND at zoomed crops of every edge, line ending and contact between forms; revise up to 3 times, keeping earlier renders in ${dir}/drafts/. Write NOTES.md: for every owner note and box, quote it and say what you did.`
const design = ([s, o]) => `You are a DESIGNER of black-hole pen-plotter posters (Schwarzschild, exact physics, lines only, A4 landscape, 0.3 mm pen). POSTER: ${s}, ROUND 6.
${RULES.replace('SLUG', s)}
THE OWNER'S REVIEW OF THIS POSTER: ${o}
Look at the base render named there and at the other rounds under studio/plates/${s}/rounds/ (render.png, critique.md, NOTES.md; vote.txt, feedback.md and marks.json are the owner's; box positions are mm from the sheet's top-left). Reuse the base round's piece.py. Keep what the owner liked; the result must be clearly better, not a re-tune and not a different poster unless the review asks for a rethink.
${deliver(dirOf(s, 6))}
${NO_SIDE} Return the structured result; ok=false with the reason if no render exits 0.`
const crit = ([s, o]) => `You are two critics in one for a black-hole plotter poster: a DRAUGHTSMAN (edges, line endings, contacts, tone hierarchy, fills) and an ART DIRECTOR who knows general relativity (balance, proportion, meaning, depth). ${RULES.replace('SLUG', s)}
Judge ${dirOf(s, 6)}/render.png cold (not piece.py or NOTES.md), including zoomed crops of its edges. The owner's review of the previous rounds: ${o}
Say for each owner note whether it is met, with positions in mm. Then compare with the base round's render named in that review: better, same or worse. Give up to 4 technical and 4 artistic fixes, concrete, with positions, most important first; score art and science 0-10. Write ${dirOf(s, 6)}/critique.md and nothing else except crops in ${dirOf(s, 6)}/drafts/. ${NO_SIDE} Return the structured result.`
const finish = ([s, o], c) => `You are the FINISHER of a black-hole pen-plotter poster. POSTER: ${s}, ROUND 7. Start from ${dirOf(s, 6)}/piece.py.
${RULES.replace('SLUG', s)}
THE OWNER'S REVIEW (outranks the critic): ${o}
THE CRITIC ON ROUND 6: ${JSON.stringify(c)}
If the critic judged round 6 worse than its base, repair that first. Apply the technical fixes exactly; apply the artistic fixes unless they contradict the owner (say so in NOTES.md). Do not add ornament. Finish at the level of a print someone would frame.
${deliver(dirOf(s, 7))}
${NO_SIDE} Return the structured result; ok=false with the reason if no render exits 0.`
const out = await pipeline(P,
  p => agent(design(p), { label: `design:${p[0]}`, phase: 'Design', model: 'opus', schema: D }),
  (d, p) => d && d.ok ? agent(crit(p), { label: `critique:${p[0]}`, phase: 'Critique', model: 'opus', schema: C }) : null,
  (c, p) => c ? agent(finish(p, c), { label: `finish:${p[0]}`, phase: 'Finish', model: 'opus', schema: D }).then(f => ({ slug: p[0], r6: { art: c.art_avg, science: c.science_avg, notes: c.owner_notes_met, one_line: c.one_line }, r7: f })) : { slug: p[0], failed: true })
return out
