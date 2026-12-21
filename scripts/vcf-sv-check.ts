/**
 * Checks of symbolic structural alleles in a VCF (<DEL>, <DUP>, <INV>, <INS>, with END or SVLEN), on an invented gene:
 * (1) the span read (END, else SVLEN after the padding base) and the bases changed (after the padding base: VCF's POS is
 * the base before the event); (2) their consequence on the + and the − strand transcript (src/components/sashimi/
 * vcfConsequence.ts): the whole transcript deleted is transcript_ablation (loss of function), whole coding exons deleted
 * between two introns in frame or not, the start or the stop codon deleted, a breakpoint inside an exon, a duplication,
 * an insertion, an intronic deletion; (3) a VCF read whole (src/standalone/vcf.ts) gives the deletion's record to a
 * window inside it, which starts after its POS; (4) a deletion cut into an exon's UTR alone is a UTR variant, not a
 * coding one; an intronic one is drawn at the codon next to it; its place named by the bases it changes.
 *   npx tsx scripts/vcf-sv-check.ts
 */
import { computeConsequence } from '../src/components/sashimi/vcfConsequence';
import { alleleOf, alleleSpan, parseVcfRecord, recordReach, svEvent, svWhere } from '../src/components/sashimi/vcfModel';
import { VcfFile } from '../src/standalone/vcf';
import type { TxModel } from '../src/components/sashimi/geometry';

let pass = 0, fail = 0;
const ok = (name: string, cond: boolean, got?: unknown) => { if (cond) pass++; else { fail++; console.log(`FAIL ${name}${got !== undefined ? `: ${JSON.stringify(got)}` : ''}`); } };

// + strand: exons [1000,1200) [1500,1600) [2000,2099) [2500,2800), CDS [1100, 2600): exon 2 has 100 coding bases (out of
// frame), exon 3 99 (in frame)
const exons: [number, number][] = [[1000, 1200], [1500, 1600], [2000, 2099], [2500, 2800]];
const plus = { geneName: 'G', transcriptId: 'NM_TEST.1', isMane: true, modelKind: 'mane', chrom: 'chr1', strand: 1, start: 1000, end: 2800,
  exons: exons.map(([s, e], i) => ({ start: s, end: e, rank: i + 1 })), cdsStart: 1100, cdsEnd: 2600 } as unknown as TxModel;
// the same gene on the − strand: rank 1 is the rightmost exon, the start codon at the CDS's right end
const minus = { ...plus, strand: -1, exons: exons.map(([s, e], i) => ({ start: s, end: e, rank: exons.length - i })) } as unknown as TxModel;

const rec = (pos: number, alt: string, info: string) => parseVcfRecord(`chr1\t${pos}\tsv\tN\t${alt}\t50\tPASS\t${info}`)!;
const cons = (tx: TxModel, pos: number, alt: string, info: string) => {
  const r = rec(pos, alt, info), al = alleleOf(r, 1);
  return computeConsequence(al, alleleSpan(al, r), tx, null);
};
const is = (name: string, c: ReturnType<typeof cons>, term: string, cat: string, where?: RegExp) =>
  ok(name, c.terms[0] === term && c.cat === cat && (!where || where.test(c.where ?? '')), { terms: c.terms, cat: c.cat, where: c.where });

// (1) spans
{
  const r = rec(1000, '<DEL>', 'SVTYPE=DEL;END=1200'), al = alleleOf(r, 1);
  ok('END: span from POS (its padding base) to END', JSON.stringify(alleleSpan(al, r)) === '[999,1200]', alleleSpan(al, r));
  ok('the bases deleted follow the padding base: 1,001-1,200 (0-based [1000, 1200))', JSON.stringify(svEvent(al, alleleSpan(al, r))) === '{"kind":"DEL","start":1000,"end":1200}', svEvent(al, alleleSpan(al, r)));
  const r2 = rec(1000, '<DEL>', 'SVTYPE=DEL;SVLEN=-200'), al2 = alleleOf(r2, 1);
  ok('SVLEN (negative) gives the same span as END', JSON.stringify(alleleSpan(al2, r2)) === '[999,1200]', alleleSpan(al2, r2));
  const r3 = rec(1000, '<DUP>,<DEL>', 'SVLEN=50,-200'), al3 = alleleOf(r3, 2);
  ok('SVLEN read per allele', JSON.stringify(alleleSpan(al3, r3)) === '[999,1200]', alleleSpan(al3, r3));
  const r4 = rec(1550, '<INS>', 'SVTYPE=INS;SVLEN=300'), al4 = alleleOf(r4, 1);
  ok('an insertion is a point after POS, whatever its SVLEN', JSON.stringify(svEvent(al4, alleleSpan(al4, r4))) === '{"kind":"INS","start":1550,"end":1550}', svEvent(al4, alleleSpan(al4, r4)));
  ok('a record reaches its END', recordReach(rec(1000, '<DEL>', 'END=5000')) === 5000 && recordReach(parseVcfRecord('chr1\t10\t.\tA\tG\t50\tPASS\t.')!) === 10);
  ok('a gVCF reference block does not', recordReach(parseVcfRecord('chr1\t10\t.\tA\t<NON_REF>\t50\tPASS\tEND=900')!) === 10);
  ok('<CN0> is a deletion', svEvent(alleleOf(rec(1, '<CN0>', 'END=50'), 1), [0, 50])?.kind === 'DEL');
}

// (2) consequences, on both strands
for (const [s, tx] of [['+', plus], ['−', minus]] as const) {
  is(`${s} whole gene deleted: transcript_ablation, loss of function`, cons(tx, 500, '<DEL>', 'SVTYPE=DEL;END=3500'), 'transcript_ablation', 'stop', /whole transcript \(4 exons\) deleted/);
  is(`${s} whole gene duplicated: transcript_amplification`, cons(tx, 500, '<DUP>', 'END=3500'), 'transcript_amplification', 'other');
  is(`${s} exon 2 (100 coding bases) deleted between two introns: frameshift`, cons(tx, 1300, '<DEL>', 'END=1700'), 'frameshift_variant', 'frameshift', s === '+' ? /^exon 2\/4 deleted$/ : /^exon 3\/4 deleted$/);
  {
    const c = cons(tx, 1800, '<DEL>', 'END=2300');
    ok(`${s} exon 3 (99 coding bases) deleted: in frame`, c.cat === 'inframe' && c.terms.join() === 'feature_truncation,inframe_deletion', c);
  }
  is(`${s} exons 2-3 (199 bases) deleted: frameshift, both named`, cons(tx, 1300, '<DEL>', 'END=2300'), 'frameshift_variant', 'frameshift', s === '+' ? /^exons 2–3\/4 deleted$/ : /^exons 2–3\/4 deleted$/);
  is(`${s} a breakpoint inside exon 2: truncation, protein not predicted`, cons(tx, 1550, '<DEL>', 'END=1700'), 'feature_truncation', 'other', /cut/);
  is(`${s} intronic deletion`, cons(tx, 1650, '<DEL>', 'END=1900'), 'intron_variant', 'intron');
  is(`${s} exon 2 duplicated: feature_elongation`, cons(tx, 1300, '<DUP>', 'END=1700'), 'feature_elongation', 'other', /duplicated/);
  is(`${s} exon 2 inverted: feature_truncation`, cons(tx, 1300, '<INV>', 'END=1700'), 'feature_truncation', 'other', /inverted/);
  is(`${s} insertion into exon 2: feature_elongation`, cons(tx, 1550, '<INS>', 'SVLEN=300'), 'feature_elongation', 'other', /inserted into exon/);
  is(`${s} insertion in an intron`, cons(tx, 1700, '<INS>', 'SVLEN=300'), 'intron_variant', 'intron');
  is(`${s} upstream of the transcript`, cons(tx, s === '+' ? 400 : 3000, '<DEL>', `END=${s === '+' ? 900 : 3500}`), 'upstream_gene_variant', 'other');
}
// the padding base: POS 1499 END 1600 deletes 1,500-1,600 = 0-based [1499, 1600), exon 2 whole from the intron;
// POS 1500 deletes [1500, 1600): exon 2 exactly; POS 1501 deletes [1501, 1600): a breakpoint inside it
is('POS before the exon: the exon whole', cons(plus, 1499, '<DEL>', 'END=1600'), 'frameshift_variant', 'frameshift');
is('POS on the base before the exon: the exon whole (the padding base is kept)', cons(plus, 1500, '<DEL>', 'END=1600'), 'frameshift_variant', 'frameshift');
is('POS on the exon\'s first base: cut', cons(plus, 1501, '<DEL>', 'END=1600'), 'feature_truncation', 'other');
// the start and the stop codons: [1100,1103) on +, [2597,2600) on −
is('+ start codon deleted: start_lost', cons(plus, 1050, '<DEL>', 'END=1150'), 'start_lost', 'stop');
is('− start codon deleted: start_lost', cons(minus, 2550, '<DEL>', 'END=2650'), 'start_lost', 'stop');
is('+ stop codon deleted: stop_lost', cons(plus, 2550, '<DEL>', 'END=2650'), 'stop_lost', 'stop');
is('+ the 3′ half of the gene deleted, its stop with it: stop_lost', cons(plus, 1700, '<DEL>', 'END=3500'), 'stop_lost', 'stop');
{
  const c = cons(plus, 1300, '<DEL>', 'END=1700');
  ok('drawn on the protein at the first residue deleted (c.101: residue 34)', c.aa === 34, c.aa);
}

// (4) an exon cut: the deleted bases decide coding or UTR
for (const [s, tx] of [['+', plus], ['−', minus]] as const) {
  // [1010, 1050): exon [1000,1200) before the CDS start 1100 on +: 5′UTR; on −, after its CDS end (its 3′UTR)
  const c = cons(tx, 1009, '<DEL>', 'END=1050'), utr = s === '+' ? '5_prime_UTR_variant' : '3_prime_UTR_variant';
  ok(`${s} a deletion in the UTR part of a coding exon: ${utr}, not coding`, c.terms.join() === `feature_truncation,${utr}` && c.cat === 'other', c.terms);
  // [2700, 2750): exon [2500,2800) after the CDS end 2600 on +: 3′UTR; on − its 5′UTR
  const d = cons(tx, 2699, '<DEL>', 'END=2750'), utr2 = s === '+' ? '3_prime_UTR_variant' : '5_prime_UTR_variant';
  ok(`${s} a deletion in the UTR of the exon at the other end: ${utr2}`, d.terms.join() === `feature_truncation,${utr2}`, d.terms);
  const e = cons(tx, 1550, '<DEL>', 'END=1700');
  ok(`${s} a breakpoint in coding bases: coding_sequence_variant`, e.terms.join() === 'feature_truncation,coding_sequence_variant', e.terms);
  // a deletion over a UTR and a coding part of the same exon is coding
  const f = cons(tx, 1050, '<DEL>', 'END=1150');
  ok(`${s} over the CDS's edge: coding`, f.terms.includes(s === '+' ? 'start_lost' : 'stop_lost'), f.terms);
}
{
  // [1300, 1400) in intron 1 on + (c.100+101): residue 34; on − (c.299+101): residue 100, of 132
  const p = cons(plus, 1299, '<DEL>', 'END=1400'), m = cons(minus, 1299, '<DEL>', 'END=1400');
  ok('+ an intronic deletion is drawn at the codon next to it (34)', p.aa === 34 && p.terms[0] === 'intron_variant', p.aa);
  ok('− and on the − strand (100)', m.aa === 100, m.aa);
  ok('upstream and downstream stay at the protein\'s ends', cons(plus, 400, '<DEL>', 'END=900').aa === 1 && cons(minus, 400, '<DEL>', 'END=900').aa === 132);
  const r = rec(43030000, '<DEL>', 'END=43140000'), al = alleleOf(r, 1);
  ok('named by the bases deleted, 1-based, after the padding base', svWhere('chr17', al, alleleSpan(al, r)) === 'chr17:43,030,001-43,140,000 <DEL>, 110 kb', svWhere('chr17', al, alleleSpan(al, r)));
  const r2 = rec(1550, '<INS>', 'SVLEN=300'), al2 = alleleOf(r2, 1);
  ok('an insertion between its two bases', svWhere('chr1', al2, alleleSpan(al2, r2)) === 'chr1:1,550^1,551 <INS>', svWhere('chr1', al2, alleleSpan(al2, r2)));
  ok('not a sequence allele', svWhere('chr1', alleleOf(parseVcfRecord('chr1\t10\t.\tA\tG\t50\tPASS\t.')!, 1), [9, 10]) === null);
}

// (3) a VCF read whole: a window inside the deletion finds it
void (async () => {
  const text = '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1000\tdel1\tN\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=200000\nchr1\t150000\t.\tA\tG\t50\tPASS\t.\nchr1\t300000\t.\tC\tT\t50\tPASS\t.\n';
  const f = new File([text], 'sv.vcf');
  const v = await new VcfFile(f as never).open();
  const inside = await v.records('chr1', 100000, 101000);
  ok('a window inside the deletion holds it', inside.records.map(r => r.id).join(',') === 'del1', inside.records.map(r => `${r.pos}`));
  const after = await v.records('chr1', 250000, 350000);
  ok('a window past its END does not', after.records.length === 1 && after.records[0].pos === 300000, after.records.map(r => r.pos));

  console.log(`vcf-sv-check: ${pass} passed, ${fail} failed`);
  if (fail) process.exit(1);
})();
