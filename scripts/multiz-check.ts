/**
 * Checks of the multiz logo (multizLogo.ts) on the real UCSC multiz100way alignment over 120 bases of BRCA1 exon 10, codons 338 to 376 whole
 * (hg38 chr17:43,094,401-43,094,520, read from UCSC once: scripts/multiz-brca1.json). A one-exon model with BRCA1's
 * CDS end numbers the codons as NM_007294.4 does (minus strand); the human residues must be UniProt P38398's.
 * Run: npx tsx scripts/multiz-check.ts
 */
import { readFileSync } from 'node:fs';
import { logoColumns, cdsBases, blosum62, similarity, splitCodonNeeds, regionScores, regionOwn } from '../src/components/sashimi/multizLogo';
import { parseMafBlock, readMafBlocks, MULTIZ_SELECTED, MULTIZ_SPECIES } from '../src/standalone/multiz';
import type { TxModel } from '../src/components/sashimi/geometry';

let pass = 0, fail = 0;
const ok = (what: string, cond: boolean, got?: unknown) => { if (cond) pass++; else { fail++; console.log(`FAIL ${what}${got !== undefined ? `: ${JSON.stringify(got)}` : ''}`); } };

const raw = JSON.parse(readFileSync(new URL('./multiz-brca1.json', import.meta.url), 'utf8')) as { start: number; end: number; rows: Record<string, string> };
const win = { start: raw.start, end: raw.end, human: raw.rows.hg38, rows: raw.rows, species: Object.keys(raw.rows).filter(s => s !== 'hg38') };
// c.1067 is chr17:43,094,464 (1-based): the CDS's 1067th base from its end on the minus strand
const tx = { strand: -1, exons: [{ start: 42_990_000, end: 43_100_000, rank: 1 }], cdsStart: 43_000_000, cdsEnd: 43_095_530 } as unknown as TxModel;
ok('c.1067 placed', cdsBases(tx)[1066] === 43_094_463);

const cols = logoColumns(win, tx, win.start, win.end);
const codons = cols.filter(c => c.kind === 'codon');
ok('39 whole codons in 120 bases', codons.length === 39, codons.length);
// the codons the window cuts at its two ends are left as bases (2 + 1); the viewer reads a margin around the view
ok('the cut codons as base columns', cols.filter(c => c.kind === 'base').length === 3, cols.filter(c => c.kind === 'base').length);
const protein = codons.map(c => c.human).reverse().join('');
ok('human residues 338-376 are UniProt P38398', protein === 'KKVDLNADPLCERKEWNKQKLPCSENPRDTEDVPWITLN', protein);
ok('numbered 338 to 376', codons[codons.length - 1].codon === 338 && codons[0].codon === 376, [codons[0].codon, codons[codons.length - 1].codon]);
const q356 = codons.find(c => c.codon === 356)!;
ok('p.356 is Gln', q356.human === 'Q');
ok('every species counted once', cols.every(c => c.aligned + c.gaps + c.missing === win.species.length + 1));
ok('keep between 0 and 1', cols.every(c => c.keep > 0 && c.keep <= 1));
ok('the share over all vertebrates is at most the share over those aligned', cols.every(c => c.share <= c.keep + 1e-9 && c.weight > 0 && c.weight <= 1));
ok('share = keep × weight', cols.every(c => Math.abs(c.share - c.keep * c.weight) < 1e-9));
ok('information within its bounds', cols.every(c => c.info >= 0 && c.info <= c.maxInfo));
const top = [...codons].sort((a, b) => b.keep - a.keep)[0], low = [...codons].sort((a, b) => a.keep - b.keep)[0];
ok('the most kept residue carries more information than the least kept', top.info > low.info, [top.codon, top.keep, top.info, low.codon, low.keep, low.info]);
ok('mouse at p.356 has a codon or is a gap', q356.bySpecies.mm10 !== undefined);
// a synonymous change: the same residue from another codon
ok('synonymous changes are marked as the same residue', codons.every(c => Object.values(c.bySpecies).every(x => !(x && x !== 'gap' && x.synonymous) || x.ch === c.human)));

// the residue most vertebrates carry where human differs: the counts leave human out, and it is never the human residue
const majors = codons.filter(c => c.major);
ok('some human-specific residues in the stretch', majors.length > 0, majors.length);
ok('a majority is never the human residue', majors.every(c => c.major!.ch !== c.human));
ok('a majority outnumbers the human residue among the others', majors.every(c => c.major!.n > c.major!.human));
ok('a majority is more than half of the others aligned (not merely the commonest)', majors.every(c => c.major!.n * 2 > c.major!.of), majors.filter(c => c.major!.n * 2 <= c.major!.of).map(c => [c.codon, c.major]));
// every codon whose commonest other residue is not human but reaches half of the others or less is left unflagged
const plural = codons.filter(c => { const o = c.letters.map(l => ({ ch: l.ch, n: l.n - (l.ch === c.human ? 1 : 0) })).sort((a, b) => b.n - a.n); return c.aligned - 1 >= 10 && o[0].ch !== c.human && o[0].n * 2 <= c.aligned - 1; });
ok('a plurality short of a majority is not flagged', plural.length > 0 && plural.every(c => !c.major), plural.map(c => [c.codon, !!c.major]));
ok('the others counted are the aligned minus human', cols.every(c => !c.major || c.major.of === c.aligned - 1));
ok('p.356 (Gln, kept by most) is not flagged', !q356.major);
console.log('  human-specific residues:', majors.map(c => `p.${c.human}${c.codon} (most: ${c.major!.ch} ${c.major!.n}/${c.major!.of})`).join(', '));

// the region row: Capra & Singh's gap penalty (keep × share of the species read there with no deletion); a gapped codon
// kept by every species aligned (as BRCA1 p.1052-1054: 11 aligned, 7 deleted, 3 not aligned) is not scored as conserved
{
  const sp = Array.from({ length: 20 }, (_, i) => `s${i}`);
  // 7 codons on the + strand; codons 3-5 (the middle three) deleted in 7 species and missing in 3, kept by the 10 others
  const human = 'ATGGCCGAGGAGGAGCTGAAA';
  const rows: Record<string, string> = {};
  sp.forEach((s, i) => { rows[s] = i < 7 ? 'ATGGCC---------CTGAAA' : i < 10 ? 'ATGGCC         CTGAAA' : human; });
  const gtx = { strand: 1, exons: [{ start: 1000, end: 1021 }], cdsStart: 1000, cdsEnd: 1021 } as unknown as TxModel;
  const g = logoColumns({ start: 1000, end: 1021, human, species: sp, rows }, gtx, 1000, 1021);
  const c4 = g.find(c => c.codon === 4)!, c1 = g.find(c => c.codon === 1)!;
  ok('gapped codon: 11 aligned, 7 deleted, 3 not aligned, all aligned keep it', c4.aligned === 11 && c4.gaps === 7 && c4.missing === 3 && c4.keep === 1, [c4.aligned, c4.gaps, c4.missing, c4.keep]);
  ok('its own region score is 11/18', Math.abs(regionOwn(c4) - 11 / 18) < 1e-9, regionOwn(c4));
  ok('an ungapped codon keeps its own share', regionOwn(c1) === 1, regionOwn(c1));
  const rg = regionScores(g), v = rg.get(c4)!;
  // own 11/18; neighbours 1..7 without 4: codons 1,2,6,7 at 1 and 3,5 at 11/18 → mean (4 + 22/18) / 6
  ok('its region score about 0.61 + its neighbours, far below the 0.95 of the ungapped reading', Math.abs(v - (0.5 * 11 / 18 + 0.5 * (4 + 22 / 18) / 6)) < 1e-9 && v < 0.75, v);
}

// BLOSUM62: symmetric, its known values, and the similarity drawn from it
const AA = 'ARNDCQEGHILKMFPSTWYV';
ok('BLOSUM62 symmetric', [...AA].every(a => [...AA].every(b => blosum62(a, b) === blosum62(b, a))));
ok('BLOSUM62 diagonal', [...AA].map(a => blosum62(a, a)).join(',') === '4,5,6,6,9,5,5,6,8,4,4,5,5,6,7,4,5,11,7,4');
ok('BLOSUM62 known pairs', blosum62('L', 'I') === 2 && blosum62('Q', 'E') === 2 && blosum62('W', 'Y') === 2 && blosum62('D', 'L') === -4 && blosum62('C', 'C') === 9);
ok('similarity: identity 1, Leu→Ile 0.5, Gln→Glu 0.4, Asp→Leu 0', similarity('L', 'L', 'codon') === 1 && similarity('L', 'I', 'codon') === 0.5 && similarity('Q', 'E', 'codon') === 0.4 && similarity('D', 'L', 'codon') === 0);
ok('similarity of bases: identity only', similarity('A', 'A', 'base') === 1 && similarity('A', 'G', 'base') === 0);
ok('a stop is similar to nothing else', similarity('*', 'Q', 'codon') === 0 && similarity('Q', '*', 'codon') === 0);

// a codon split by an intron: its other bases read across it, from a second window
{
  // an invented two-exon gene on the + strand: exon 1 ends after the first base of codon 3, exon 2 starts 1000 bases on
  const tx2 = { strand: 1, exons: [{ start: 100, end: 107 }, { start: 1107, end: 1120 }], cdsStart: 100, cdsEnd: 1120 } as unknown as TxModel;
  const mk = (start: number, human: string, mouse: string) => ({ start, end: start + human.length, human, species: ['mm10'], rows: { mm10: mouse } });
  // exon 1: ATG GCC A | exon 2: AG TGA…  (codon 3 = A + AG = AAG, Lys; mouse AAA, Lys too: synonymous)
  const w1 = mk(100, 'ATGGCCA', 'ATGGCCA'), w2 = mk(1107, 'AGTGACCCAAAGG', 'AATGACCCAAAGG');
  ok('the split codon needs the next exon', JSON.stringify(splitCodonNeeds(tx2, 100, 107)) === JSON.stringify([[1107, 1109]]), splitCodonNeeds(tx2, 100, 107));
  const alone = logoColumns(w1, tx2, 100, 107);
  ok('without the next exon, the split codon falls back to a base', alone.filter(c => c.kind === 'codon').length === 2 && alone.some(c => c.kind === 'base' && c.cells[0][0] === 106));
  const both = logoColumns([w1, w2], tx2, 100, 107), c3 = both.find(c => c.codon === 3);
  ok('with it, codon 3 is read whole across the intron', !!c3 && c3.human === 'K' && both.every(c => c.kind === 'codon'), both.map(c => `${c.kind}${c.codon ?? ''}${c.human}`));
  ok('its two pieces', !!c3 && JSON.stringify(c3.cells) === JSON.stringify([[106, 107], [1107, 1109]]), c3?.cells);
  ok('the mouse codon across the intron: synonymous', !!c3 && (c3.bySpecies.mm10 as { synonymous?: boolean }).synonymous === true);
}

// without a coding model: one column a base, the human base read from the alignment
const bases = logoColumns(win, null, win.start, win.start + 10);
ok('10 base columns', bases.length === 10 && bases.every(c => c.kind === 'base'));
ok('human bases', bases.map(c => c.human).join('') === win.human.slice(0, 10), bases.map(c => c.human).join(''));

// a MAF block: the human row gives the span, insertions in the human row are not positions
const b = parseMafBlock('a score=1\ns hg38.chr1 100 5 + 1000 AC-GTA\ns mm10.chr4 7 6 - 900 ACTGTA\ni mm10.chr4 C 0 C 0', 'hg38');
ok('block span', !!b && b.start === 100 && b.end === 105, b && [b.start, b.end]);
ok('block species', !!b && b.rows.get('mm10')?.text === 'ACTGTA');

// the 20 species kept: distinct, named, from the closest to the most distant (primates first, the fish last)
ok('20 species kept', MULTIZ_SELECTED.length === 20 && new Set(MULTIZ_SELECTED.map(([n]) => n)).size === 20);
ok('each named in the species table', MULTIZ_SELECTED.every(([n, a]) => a.every(x => MULTIZ_SPECIES[x]?.[0] === n)), MULTIZ_SELECTED.filter(([n, a]) => !a.every(x => MULTIZ_SPECIES[x]?.[0] === n)));
ok('a walk down the tree: primates first, then a fish last', MULTIZ_SPECIES[MULTIZ_SELECTED[0][1][0]][1] === 'Primates' && MULTIZ_SPECIES[MULTIZ_SELECTED[19][1][0]][1] === 'Fish');
const kept = parseMafBlock('s hg38.chr1 0 3 + 9 ACG\ns mm10.chr1 0 3 + 9 ACG\ns ochPri3.c1 0 3 + 9 ACG', 'hg38');
ok('a block keeps the selected species only', !!kept && kept.rows.has('mm10') && !kept.rows.has('ochPri3'));

// blocks read in runs: a fake MAF file served by byte range; every block whole, in a few requests
await (async () => {
  const blockText = (i: number) => `a score=${i}\ns hg38.chr1 ${100 + i * 10} 10 + 1000 ACGTACGTAC\ns mm10.chr2 ${i * 10} 10 + 900 ACGTACGTAA\n`;
  const parts = Array.from({ length: 30 }, (_, i) => blockText(i) + '\n'), file = '##maf version=1\n\n' + parts.join('');
  const offsets: number[] = []; let at = file.indexOf('a score=0');
  for (const p of parts) { offsets.push(at); at += p.length; }
  let requests = 0;
  const real = globalThis.fetch;
  globalThis.fetch = (async (_u: string, init?: { headers?: Record<string, string> }) => {
    requests++;
    const m = /bytes=(\d+)-(\d+)/.exec(init?.headers?.Range ?? '')!, a = +m[1], b = Math.min(file.length - 1, +m[2]);
    return new Response(file.slice(a, b + 1), { status: 206 });
  }) as typeof fetch;
  try {
    const got = await readMafBlocks('fake://x.maf', offsets, 'hg38');
    ok('30 blocks read', got.length === 30 && got.every((b, i) => b.start === 100 + i * 10 && b.end === 110 + i * 10), got.map(b => b?.start));
    ok('in one request (they follow each other)', requests === 1, requests);
    ok('each block its own rows', got.every(b => b.rows.get('mm10')?.text === 'ACGTACGTAA'));
    requests = 0;
    await readMafBlocks('fake://x.maf', offsets, 'hg38');
    ok('read again: kept, no request', requests === 0, requests);
  } finally { globalThis.fetch = real; }
})();

console.log(`multiz-check: ${pass} passed, ${fail} failed`);
if (fail) process.exit(1);
