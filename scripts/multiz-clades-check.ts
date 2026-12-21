// The Multiz track's clade rows (invented columns): each clade's cell and how far down the tree the human residue is kept.
// Run: npx esbuild scripts/multiz-clades-check.ts --bundle --platform=node --outfile=/tmp/mz.cjs && node /tmp/mz.cjs
import { cladeCells, keptDepth, regionScores, type LogoColumn } from '../src/components/sashimi/multizLogo';
const col = (by: Record<string, unknown>) => ({ kind: 'codon', human: 'R', bySpecies: by } as unknown as LogoColumn);
const clades = [{ species: ['a', 'b'] }, { species: ['c'] }, { species: ['d'] }, { species: ['e'] }];
let bad = 0; const eq = (n: string, g: unknown, w: unknown) => { const ok = JSON.stringify(g) === JSON.stringify(w); if (!ok) bad++; console.log(ok ? 'ok ' : 'BAD', n, JSON.stringify(g)); };
const c1 = col({ a: { ch: 'R' }, b: { ch: 'R' }, c: null, d: { ch: 'K' }, e: { ch: 'R' } });
const cells = cladeCells(c1, clades);
eq('cells', cells.map(x => [x.kept, x.aligned, x.other]), [[2, 2, null], [0, 0, null], [0, 1, 'K'], [1, 1, null]]);
eq('depth: clade c not aligned passed over, d breaks', keptDepth(cells), 1);
eq('R>K conservative', cells[2].sim > 0, true);
eq('none kept', keptDepth(cladeCells(col({ a: { ch: 'W' }, b: 'gap' }), clades)), 0);
eq('all kept', keptDepth(cladeCells(col({ a: { ch: 'R' }, b: { ch: 'R' }, c: { ch: 'R' }, d: { ch: 'R' }, e: { ch: 'R' } }), clades)), 4);
// the neighbourhood: a conserved codon inside a conserved stretch scores higher than the same codon alone
const cod = (codon: number, keep: number, gaps = 0) => ({ kind: 'codon', codon, keep, aligned: 20, gaps, human: 'R', bySpecies: {} } as unknown as LogoColumn);
const run = [1, 2, 3, 4, 5, 6, 7].map(i => cod(i, 1)), alone = [cod(1, 0.2), cod(2, 0.2), cod(3, 0.2), cod(4, 1), cod(5, 0.2), cod(6, 0.2), cod(7, 0.2)];
eq('region: centre of a conserved stretch', regionScores(run).get(run[3]), 1);
eq('region: conserved codon alone', Math.round(regionScores(alone).get(alone[3])! * 100) / 100, 0.6);
const single = cod(50, 0.7); eq('region: alone in view', regionScores([single]).get(single), 0.7);
// a codon kept by every species aligned but deleted in as many: half its score (Capra & Singh's gap penalty), not 1
const gapped = [1, 2, 3, 4, 5, 6, 7].map(i => cod(i, 1, i === 4 ? 20 : 0));
eq('region: gapped codon in a conserved stretch', regionScores(gapped).get(gapped[3]), 0.75);
const allGapped = [1, 2, 3].map(i => cod(i, 1, 20));
eq('region: a stretch deleted in half the species', regionScores(allGapped).get(allGapped[1]), 0.5);
process.exit(bad ? 1 : 0);
