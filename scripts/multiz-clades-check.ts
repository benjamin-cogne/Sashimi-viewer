// The Multiz track's clade rows (invented columns): each clade's cell and how far down the tree the human residue is kept.
// Run: npx esbuild scripts/multiz-clades-check.ts --bundle --platform=node --outfile=/tmp/mz.cjs && node /tmp/mz.cjs
import { cladeCells, keptDepth, type LogoColumn } from '../src/components/sashimi/multizLogo';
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
process.exit(bad ? 1 : 0);
