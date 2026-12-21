/**
 * Checks of the HGVS names and consequences computed for VCF alleles (src/components/sashimi/vcfConsequence.ts), on an
 * invented gene: (1) strand symmetry: an allele on a transcript and its mirror image on the mirrored transcript (the
 * other strand of the reverse-complemented genome) are the same event, so their c. name, p. name and consequence must
 * be identical whichever way the VCF anchors it; (2) the 3′ rule and dup on known cases; (3) the splice terms by
 * intronic position; (4) the genomic name (g.): the 3′ rule and dup on the + strand, whatever the transcript's strand;
 * (5) a multi-allelic record's INFO read per allele (Number=A / R: CADD, REVEL, gnomAD AF) and its VAF; (6) one NMD rule
 * for the variant panel and the ClinVar track (50 nt, 51–55 nt borderline); (7) the gnomAD key of an indel left-aligned.
 *   npx esbuild scripts/vcf-hgvs-check.ts --bundle --platform=node --format=esm --outfile=<tmp>/vcf-hgvs-check.mjs && node <tmp>/vcf-hgvs-check.mjs
 */
import { computeConsequence, gnomadKeyOf, hgvsG, nmdTest, txSequence } from '../src/components/sashimi/vcfConsequence';
import { alleleOf, alleleSpan, parseVcfHeader, parseVcfRecord, popFreqOf, scoresOf, vafOf } from '../src/components/sashimi/vcfModel';
import { predictNmd } from '../src/components/sashimi/nmd';
import type { ClinvarVariant } from '../src/components/sashimi/clinvar';
import type { SvTranscript } from '../src/components/sashimi/svGenes';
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

// ---- 5. a multi-allelic record: each ALT its own INFO values (Number=A, R), frequency and VAF ----
{
  const hdr = (n: string) => parseVcfHeader([`##INFO=<ID=CADD_PHRED,Number=${n},Type=Float,Description="CADD">`, `##INFO=<ID=gnomAD_AF,Number=${n},Type=Float,Description="AF">`,
    `##INFO=<ID=REVEL,Number=${n},Type=Float,Description="REVEL">`, '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1']);
  const r = parseVcfRecord('chr17\t43094464\t.\tT\tG,C\t50\tPASS\tCADD_PHRED=32.0,1.5;gnomAD_AF=0.25,0.00001;REVEL=0.9,0.05\tGT:AD\t1/2:2,10,30')!;
  const rR = parseVcfRecord('chr17\t43094464\t.\tT\tG,C\t50\tPASS\tCADD_PHRED=0,32.0,1.5;gnomAD_AF=0.7,0.25,0.00001;REVEL=0,0.9,0.05\tGT:AD\t1/2:2,10,30')!;
  const sc = (rec: typeof r, a: number, h?: ReturnType<typeof hdr>) => Object.fromEntries(scoresOf(rec, alleleOf(rec, a), null, h, a).scores.map(x => [x.name, x.value]));
  for (const [label, rec, h] of [['Number=A', r, hdr('A')], ['no header', r, undefined], ['Number=R', rR, hdr('R')]] as const) {
    const s1 = sc(rec, 1, h), s2 = sc(rec, 2, h);
    ok(`multi-allelic ${label}: allele 1 CADD 32, REVEL 0.9`, s1.CADD === 32 && s1.REVEL === 0.9, s1);
    ok(`multi-allelic ${label}: allele 2 CADD 1.5, REVEL 0.05`, s2.CADD === 1.5 && s2.REVEL === 0.05, s2);
    ok(`multi-allelic ${label}: AF 0.25 and 1e-5`, popFreqOf(rec, 1, null, h) === 0.25 && popFreqOf(rec, 2, null, h) === 0.00001, [popFreqOf(rec, 1, null, h), popFreqOf(rec, 2, null, h)]);
  }
  ok('multi-allelic: scoresOf finds its allele from the Allele', sc(r, 2).CADD === 1.5 && scoresOf(r, alleleOf(r, 2), null).scores.find(x => x.name === 'CADD')?.value === 1.5);
  ok('multi-allelic: VAF 10/42 and 30/42', Math.abs(vafOf(r, 0, 1)! - 10 / 42) < 1e-9 && Math.abs(vafOf(r, 0, 2)! - 30 / 42) < 1e-9, [vafOf(r, 0, 1), vafOf(r, 0, 2)]);
  // a list whose length is not one per ALT, undeclared: not read per allele (no value of another allele)
  const odd = parseVcfRecord('chr1\t100\t.\tA\tC,G\t50\tPASS\tREVEL=0.9,0.05,0.3;CADD_PHRED=1,32,1.5;gnomAD_AF=0.5,0.25,0.00001')!;
  for (const a of [1, 2]) {
    const s = sc(odd, a);
    ok(`undeclared list of another length: allele ${a} gets no REVEL, CADD or AF`, s.REVEL === undefined && s.CADD === undefined && popFreqOf(odd, a, null) === null, [s, popFreqOf(odd, a, null)]);
  }
}

// ---- 6. NMD: the variant panel's test (nmdTest) and the ClinVar track's call (predictNmd) agree, stop by stop ----
{
  let borderline = 0, escape = 0, nmd = 0;
  const run = (genome: string, tx: TxModel, ts: typeof tsPlus) => {
    const coding: number[] = [];
    for (const e of [...tx.exons].sort((x, y) => tx.strand * (x.start - y.start))) {
      const ps: number[] = []; for (let p = e.start; p < e.end; p++) if (p >= tx.cdsStart! && p < tx.cdsEnd!) ps.push(p);
      coding.push(...(tx.strand > 0 ? ps : ps.reverse()));
    }
    const sv = { id: tx.transcriptId, gene: 'G', strand: tx.strand, start: tx.start, end: tx.end, exons: tx.exons, cdsStart: tx.cdsStart, cdsEnd: tx.cdsEnd, status: 'mane' } as SvTranscript;
    // a stop put in each codon past the first 150 nt (start-proximal stops: the panel's own rule) and not split by an intron
    for (let k = 150; k + 3 <= coding.length - 3; k += 3) {
      const c3 = coding.slice(k, k + 3), lo = Math.min(...c3);
      if (Math.max(...c3) - lo !== 2) continue;
      const alt = tx.strand > 0 ? 'TAA' : 'TTA', ref = genome.slice(lo, lo + 3);
      if (ref === alt) continue;
      const rec = parseVcfRecord(`chr1\t${lo + 1}\t.\t${ref}\t${alt}\t50\tPASS\t.`)!, al = alleleOf(rec, 1), span = alleleSpan(al, rec);
      const c = computeConsequence(al, span, tx, ts);
      if (!c.terms.includes('stop_gained')) continue;
      const v = nmdTest(al, span, tx, ts, c, []).story.verdict, d = v.distanceToLastJunction;
      const call = predictNmd({ conseq: 'nonsense', protein: c.hgvsp ?? null, start: span[0], end: span[1] } as unknown as ClinvarVariant, sv);
      if (d == null || v.verdict === 'escape_last_exon') { ok(`last exon ${c.hgvsc}`, call.call === 'escape', [v.verdict, call]); escape++; continue; }
      const want = d <= 50 ? 'escape' : d <= 55 ? 'borderline' : 'nmd';
      const panel = v.verdict === 'escape_near_junction' ? 'escape' : v.verdict === 'nmd_borderline' ? 'borderline' : v.verdict === 'nmd' ? 'nmd' : v.verdict;
      const track = call.call === 'escape' ? 'escape' : call.borderline ? 'borderline' : 'nmd';
      ok(`NMD ${c.hgvsc} ${d} nt: panel ${want}`, panel === want, [v.verdict, v.headline]);
      ok(`NMD ${c.hgvsc} ${d} nt: track ${want}`, track === want, call);
      if (want === 'borderline') { borderline++; ok(`borderline said ${c.hgvsc}`, /borderline/.test(v.headline) && /borderline/.test(call.why), [v.headline, call.why]); }
      else if (want === 'escape') escape++; else nmd++;
    }
  };
  run(fwd, txPlus, tsPlus); run(rev, txMinus, tsMinus);
  ok('NMD: borderline stops (51-55 nt) tested on both strands', borderline >= 2, borderline);
  ok('NMD: escaping and degraded stops tested', escape > 10 && nmd > 10, [escape, nmd]);
}

// ---- 7. the gnomAD key: an indel left-aligned as gnomAD names it (chr17:43,097,341-43,097,360 of GRCh38, BRCA1) ----
{
  const off = 43097340, dna = 'AGGGTTAAAAAAATGTACTT';   // 1-based 43097346 T, then seven A (43097347-43097353)
  const seqAt = (a: number, b: number) => { let t = ''; for (let p = a; p < b; p++) t += dna[p - off] ?? 'N'; return t; };
  const key = (l: string, a = 1, s: typeof seqAt | null = seqAt) => gnomadKeyOf('chr17', parseVcfRecord(`${l}\t50\tPASS\t.`)!, a, s);
  const k = key('chr17\t43097352\t.\tAA\tA');
  ok('AA>A at the end of a 7-A run: keyed 17-43097346-TA-T', k.key === '17-43097346-TA-T' && k.exact && k.pos === 43097346 && k.ref === 'TA' && k.alt === 'T', k);
  ok('A>AA in the run: keyed 17-43097346-T-TA', key('chr17\t43097353\t.\tA\tAA').key === '17-43097346-T-TA');
  ok('multi-allelic AAAA>AAA,AAAAA: each left-aligned', key('chr17\t43097350\t.\tAAAA\tAAA,AAAAA', 1).key === '17-43097346-TA-T' && key('chr17\t43097350\t.\tAAAA\tAAA,AAAAA', 2).key === '17-43097346-T-TA');
  ok('an SNV: as written, exact', key('chr17\t43097352\t.\tA\tG').key === '17-43097352-A-G' && key('chr17\t43097352\t.\tA\tG').exact);
  const none = key('chr17\t43097352\t.\tAA\tA', 1, null);
  ok('an indel without the reference: not exact (never said absent from gnomAD)', !none.exact && none.key === '17-43097352-AA-A', none);
  // the run reaching past the reference read: the shift cannot finish, not exact
  const cut = key('chr17\t43097352\t.\tAA\tA', 1, (a, b) => { let t = ''; for (let p = a; p < b; p++) t += p >= 43097348 ? dna[p - off] ?? 'N' : 'N'; return t; });
  ok('an indel whose repeat runs out of the reference read: not exact', !cut.exact, cut);
  // a run longer than the window the shift reads (500 A): the shift stops at the window's edge, not the run's start
  const long = 'G'.repeat(1000) + 'C' + 'A'.repeat(500) + 'G'.repeat(1000);
  const longAt = (a: number, b: number) => { let t = ''; for (let p = a; p < b; p++) t += long[p] ?? 'N'; return t; };
  const lk = gnomadKeyOf('chr1', parseVcfRecord('chr1\t1500\t.\tAA\tA\t50\tPASS\t.')!, 1, longAt);
  ok('a deletion at the end of a 500-A run: not exact (the shift stopped at its window, not at 1-1001-CA-C)', !lk.exact, lk);
  const sk = gnomadKeyOf('chr1', parseVcfRecord('chr1\t1200\t.\tAA\tA\t50\tPASS\t.')!, 1, (a, b) => { let t = ''; for (let p = a; p < b; p++) t += (p < 1100 ? long[p] : p < 1300 ? 'A' : 'G') ?? 'N'; return t; });
  ok('a run shorter than the window: left-aligned to its start', sk.exact && sk.key === '1-1001-CA-C', sk);
}

console.log(`vcf-hgvs-check: ${pass} passed, ${fail} failed`);
if (fail) process.exit(1);
