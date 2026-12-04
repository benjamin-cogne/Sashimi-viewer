/**
 * Checks of the HGVS names and consequences computed for VCF alleles (src/components/sashimi/vcfConsequence.ts), on an
 * invented gene: (1) strand symmetry: an allele on a transcript and its mirror image on the mirrored transcript (the
 * other strand of the reverse-complemented genome) are the same event, so their c. name, p. name and consequence must
 * be identical whichever way the VCF anchors it; (2) the 3′ rule and dup on known cases; (3) the splice terms by
 * intronic position; (4) the genomic name (g.): the 3′ rule and dup on the + strand, whatever the transcript's strand.
 *   npx esbuild scripts/vcf-hgvs-check.ts --bundle --platform=node --format=esm --outfile=<tmp>/vcf-hgvs-check.mjs && node <tmp>/vcf-hgvs-check.mjs
 */
import { computeConsequence, hgvsG, txSequence } from '../src/components/sashimi/vcfConsequence';
import { alleleOf, alleleSpan, parseVcfRecord } from '../src/components/sashimi/vcfModel';
import { translateCodon, type TxModel } from '../src/components/sashimi/geometry';

let pass = 0, fail = 0;
const ok = (name: string, cond: boolean, got?: unknown) => { if (cond) pass++; else { fail++; if (fail <= 25) console.log(`FAIL ${name}${got !== undefined ? `: ${JSON.stringify(got)}` : ''}`); } };

let seed = 7;
const rnd = () => ((seed = (seed * 48271) % 2147483647) / 2147483647);
const B = 'ACGT', rb = () => B[Math.floor(rnd() * 4)];
// a genome rich in short repeats (where the 3′ rule and dup matter): runs and dinucleotide repeats among random bases
const L = 2400, g: string[] = [];
while (g.length < L) {
  const r = rnd();
  if (r < 0.12) { const b = rb(); for (let k = 2 + Math.floor(rnd() * 5); k > 0; k--) g.push(b); }
  else if (r < 0.2) { const a = rb(), b = rb(); for (let k = 2 + Math.floor(rnd() * 3); k > 0; k--) g.push(a, b); }
  else g.push(rb());
}
g.length = L;
const exons: [number, number][] = [[200, 330], [600, 742], [1100, 1260], [1700, 1900]], cdsStart = 230, cdsEnd = 1790;
// an open reading frame over the coding exons: ATG, sense codons, a stop (the repeats kept where they do not make a stop)
{
  const coding: number[] = [];
  for (const [a, b] of exons) for (let p = a; p < b; p++) if (p >= cdsStart && p < cdsEnd) coding.push(p);
  coding.length -= coding.length % 3;
  'ATG'.split('').forEach((c, i) => { g[coding[i]] = c; });
  for (let k = 3; k + 3 <= coding.length - 3; k += 3) while (translateCodon(g[coding[k]] + g[coding[k + 1]] + g[coding[k + 2]]) === '*') g[coding[k + 2]] = rb();
  'TAA'.split('').forEach((c, i) => { g[coding[coding.length - 3 + i]] = c; });
}
const fwd = g.join('');
const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A' };
const rc = (s: string) => s.split('').reverse().map(c => COMP[c]).join('');
const rev = rc(fwd);
const lastCoding = (() => { let p = 0; for (const [a, b] of exons) for (let q = a; q < b; q++) if (q >= cdsStart && q < cdsEnd) p = q; return p; })();
const txPlus = { geneName: 'G', transcriptId: 'NM_TEST.1', isMane: true, modelKind: 'mane', chrom: 'chr1', strand: 1, start: exons[0][0], end: exons[3][1],
  exons: exons.map(([s, e], i) => ({ start: s, end: e, rank: i + 1 })), cdsStart, cdsEnd: lastCoding + 1 } as unknown as TxModel;
const txMinus = { ...txPlus, strand: -1, start: L - exons[3][1], end: L - exons[0][0],
  exons: exons.map(([s, e], i) => ({ start: L - e, end: L - s, rank: i + 1 })).sort((a, b) => a.start - b.start), cdsStart: L - (lastCoding + 1), cdsEnd: L - cdsStart } as unknown as TxModel;
const tsPlus = txSequence(txPlus, (a, b) => fwd.slice(a, b)), tsMinus = txSequence(txMinus, (a, b) => rev.slice(a, b));
ok('the two transcripts give the same protein', tsPlus.canonical.protein === tsMinus.canonical.protein && tsPlus.canonical.protein.length > 100, tsPlus.canonical.protein.length);

/** the consequence of replacing genome[s, e) by `alt`, written as a VCF record anchored on the base before */
const call = (genome: string, tx: TxModel, ts: typeof tsPlus, s: number, e: number, alt: string) => {
  const anchored = s === e || alt === '';
  const pos0 = anchored ? s - 1 : s, ref = genome.slice(pos0, e), a = anchored ? genome[s - 1] + alt : alt;
  const r = parseVcfRecord(`chr1\t${pos0 + 1}\t.\t${ref}\t${a}\t50\tPASS\t.`)!;
  const al = alleleOf(r, 1);
  return computeConsequence(al, alleleSpan(al, r), tx, ts);
};
const both = (s: number, e: number, alt: string) => [call(fwd, txPlus, tsPlus, s, e, alt), call(rev, txMinus, tsMinus, L - e, L - s, rc(alt))] as const;

// ---- 1. strand symmetry, on random alleles over the gene and its flanks ----
let named = 0;
for (let i = 0; i < 6000; i++) {
  const s = 150 + Math.floor(rnd() * (L - 300)), kind = rnd();
  let e = s, alt = '';
  if (kind < 0.4) { e = s + 1; do alt = rb(); while (alt === fwd[s]); }
  else if (kind < 0.7) e = s + 1 + Math.floor(rnd() * 6);
  else if (kind < 0.85) { const n = 1 + Math.floor(rnd() * 5); alt = fwd.slice(s - n, s); }   // a duplication
  else { const n = 1 + Math.floor(rnd() * 6); for (let k = 0; k < n; k++) alt += rb(); }
  const [p, m] = both(s, e, alt);
  if (p.hgvsc) named++;
  ok(`c. symmetric ${s}-${e} ${alt}`, p.hgvsc === m.hgvsc, [p.hgvsc, m.hgvsc]);
  ok(`p. symmetric ${s}-${e} ${alt}`, p.hgvsp === m.hgvsp, [p.hgvsc, p.hgvsp, m.hgvsp]);
  ok(`term symmetric ${s}-${e} ${alt}`, p.terms.join('&') === m.terms.join('&'), [p.hgvsc, p.terms, m.terms]);
}
ok('alleles were named', named > 4000, named);

// ---- 2. the 3′ rule and dup, on a run of the same base in an exon ----
{
  // a run of at least three identical bases in the coding part of exon 2, away from its ends
  let a = -1, b = -1;
  for (let p = 610; p < 730 && a < 0; p++) { let q = p; while (q < 732 && fwd[q] === fwd[p]) q++; if (q - p >= 3 && fwd[p - 1] !== fwd[p]) { a = p; b = q; } }
  ok('a homopolymer to test on', a > 0);
  if (a > 0) {
    const c = (p: number) => { let n = 0; for (const [x, y] of exons) for (let q = x; q < y; q++) if (q >= cdsStart && q <= lastCoding) { n++; if (q === p) return n; } return -1; };
    const first = call(fwd, txPlus, tsPlus, a, a + 1, ''), last = call(fwd, txPlus, tsPlus, b - 1, b, '');
    ok('deletion named at the last base of the run, whichever is given', first.hgvsc === `NM_TEST.1:c.${c(b - 1)}del` && last.hgvsc === first.hgvsc, [first.hgvsc, last.hgvsc, c(b - 1)]);
    const dup = call(fwd, txPlus, tsPlus, a, a, fwd[a]);
    ok('insertion of the run\'s base is a dup of its last base', dup.hgvsc === `NM_TEST.1:c.${c(b - 1)}dup`, dup.hgvsc);
    const dup2 = call(fwd, txPlus, tsPlus, a, a, fwd[a] + fwd[a]);
    ok('two bases: a dup of its last two', dup2.hgvsc === `NM_TEST.1:c.${c(b - 2)}_${c(b - 1)}dup`, dup2.hgvsc);
    ok('a frameshift either way', first.terms[0] === 'frameshift_variant' && dup.terms[0] === 'frameshift_variant', [first.terms, dup.terms]);
    let other = 'A'; while (other === fwd[a] || other === fwd[a - 1]) other = B[(B.indexOf(other) + 1) % 4];
    const ins = call(fwd, txPlus, tsPlus, a, a, other);
    ok('another base is an insertion', /ins[ACGT]$/.test(ins.hgvsc ?? ''), ins.hgvsc);
  }
}

// ---- 3. splice terms by intronic position (intron 1: donor after exon 1, acceptor before exon 2) ----
{
  const d = (k: number) => exons[0][1] + k - 1, acc = (k: number) => exons[1][0] - k;
  const sub = (p: number) => { let alt = 'A'; while (alt === fwd[p]) alt = B[(B.indexOf(alt) + 1) % 4]; return both(p, p + 1, alt); };
  const expect: [string, number, string][] = [
    ['+1', d(1), 'splice_donor_variant'], ['+2', d(2), 'splice_donor_variant'], ['+3', d(3), 'splice_donor_region_variant'], ['+4', d(4), 'splice_donor_region_variant'],
    ['+5', d(5), 'splice_donor_5th_base_variant'], ['+6', d(6), 'splice_donor_region_variant'], ['+7', d(7), 'splice_region_variant'], ['+8', d(8), 'splice_region_variant'], ['+9', d(9), 'intron_variant'],
    ['-1', acc(1), 'splice_acceptor_variant'], ['-2', acc(2), 'splice_acceptor_variant'], ['-3', acc(3), 'splice_region_variant'], ['-8', acc(8), 'splice_region_variant'],
    ['-9', acc(9), 'splice_polypyrimidine_tract_variant'], ['-17', acc(17), 'splice_polypyrimidine_tract_variant'], ['-18', acc(18), 'intron_variant'],
  ];
  for (const [label, p, term] of expect) {
    const [x, y] = sub(p);
    ok(`intron 1 ${label}: ${term}`, x.terms[0] === term && y.terms[0] === term, [x.terms, y.terms]);
    ok(`intron 1 ${label}: c. label`, (x.hgvsc ?? '').includes(`${label}${fwd[p]}>`), x.hgvsc);
  }
  const [x] = sub(acc(5));
  ok('-5: splice region and polypyrimidine tract', x.terms.includes('splice_region_variant') && x.terms.includes('splice_polypyrimidine_tract_variant'), x.terms);
  const edge = both(exons[0][1] - 2, exons[0][1] + 3, '');
  ok('a deletion across the exon\'s end: donor lost, protein not predicted', edge[0].terms[0] === 'splice_donor_variant' && edge[0].hgvsp === 'p.?' && edge[1].hgvsp === 'p.?', [edge[0].terms, edge[0].hgvsp]);
}

// ---- 4. g.: a deletion in a run named at its last base, an insertion of the run's base a dup of it ----
{
  const seqAt = (a: number, b: number) => fwd.slice(a, b);
  const gname = (s0: number, e0: number, alt: string) => {
    const anchored = s0 === e0 || alt === '';
    const pos0 = anchored ? s0 - 1 : s0, ref = fwd.slice(pos0, e0), a = anchored ? fwd[s0 - 1] + alt : alt;
    return hgvsG(alleleOf(parseVcfRecord(`chr1\t${pos0 + 1}\t.\t${ref}\t${a}\t50\tPASS\t.`)!, 1), 'NC_TEST.1', seqAt);
  };
  let runs = 0;
  for (let p = 160; p < L - 160 && runs < 200; p++) {
    let q = p; while (fwd[q] === fwd[p]) q++;
    if (q - p < 2 || fwd[p - 1] === fwd[p]) continue;
    runs++;
    ok(`g. del in a run ${p}`, gname(p, p + 1, '') === `NC_TEST.1:g.${q}del` && gname(q - 1, q, '') === `NC_TEST.1:g.${q}del`, [gname(p, p + 1, ''), q]);
    ok(`g. dup in a run ${p}`, gname(p, p, fwd[p]) === `NC_TEST.1:g.${q}dup`, [gname(p, p, fwd[p]), q]);
    ok(`g. substitution ${p}`, gname(p, p + 1, fwd[p] === 'A' ? 'C' : 'A') === `NC_TEST.1:g.${p + 1}${fwd[p]}>${fwd[p] === 'A' ? 'C' : 'A'}`);
  }
  ok('runs to test g. on', runs > 50, runs);
}

console.log(`vcf-hgvs-check: ${pass} passed, ${fail} failed`);
if (fail) process.exit(1);
