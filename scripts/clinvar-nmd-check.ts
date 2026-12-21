/**
 * Checks of the ClinVar track's class (loss of function / missense / in frame / other) and NMD call on the transcript
 * shown (src/components/sashimi/clinvar.ts, clinvarClass.ts, nmd.ts), on real UCSC ClinVar items of BRCA1 and the
 * reference of NM_007294.4 (scripts/clinvar-brca1.json: no network). UCSC keeps one molecular consequence per variant,
 * which can be another transcript's: (1) nonsense variants it calls "missense variant" or "stop lost" are loss of
 * function, from ClinVar's p. name and from the consequence computed on the transcript; (2) frameshifts it calls
 * "initiator codon variant" get an NMD call, not "start lost", which only a variant on codon 1 gets; (3) the consequence
 * engine reads an insertion at an exon's edge inside the exon (c.4986dup, c.4676dup) and a two-base change bringing a
 * stop as a stop (c.66_67delinsTT); (4) the track's NMD call matches the variant panel's NMD test; (5) the tile cache
 * counts the tiles that failed (the ClinVar header: "not read" rather than a count of 0).
 *   npx esbuild scripts/clinvar-nmd-check.ts --bundle --platform=node --format=esm --outfile=<tmp>/c.mjs && node <tmp>/c.mjs
 */
import { readFileSync } from 'node:fs';
import { clinvarEffect, parseClinvarItem, type ClinvarVariant } from '../src/components/sashimi/clinvar';
import { clinvarClassOn, effectOfTerms } from '../src/components/sashimi/clinvarClass';
import { stopResidue } from '../src/components/sashimi/nmd';
import { computeConsequence, nmdTest, seqFromWindows, txSequence } from '../src/components/sashimi/vcfConsequence';
import { alleleOf, alleleSpan, parseVcfRecord } from '../src/components/sashimi/vcfModel';
import { TileCache } from '../src/components/sashimi/browserTiles';
import type { TxModel } from '../src/components/sashimi/geometry';
import type { SvTranscript } from '../src/components/sashimi/svGenes';

let pass = 0, fail = 0;
const ok = (name: string, cond: boolean, got?: unknown) => { if (cond) pass++; else { fail++; console.log(`FAIL ${name}${got !== undefined ? `: ${JSON.stringify(got)}` : ''}`); } };

const fx = JSON.parse(readFileSync(new URL('./clinvar-brca1.json', import.meta.url), 'utf8'));
const tx = fx.tx as TxModel, ts = txSequence(tx, seqFromWindows(fx.windows, fx.seqs));
const sv: SvTranscript = { id: tx.transcriptId, gene: tx.geneName, strand: tx.strand, start: tx.start, end: tx.end, exons: tx.exons.map(e => ({ ...e, rank: e.rank ?? 0 })), cdsStart: tx.cdsStart, cdsEnd: tx.cdsEnd, status: 'mane' };
ok('the reference gives the protein of NM_007294.4 (1863 residues)', ts.canonical.protein.length === 1863 && ts.canonical.protein[0] === 'M', ts.canonical.protein.length);

const items = new Map<string, ClinvarVariant>();
for (const it of fx.items) { const v = parseClinvarItem(it); if (v && v.hgvs) items.set(v.hgvs.replace(/^[^:]*:/, ''), v); }
const get = (c: string) => { const v = items.get(c); if (!v) throw new Error(`no fixture item ${c}`); return v; };
/** the class from ClinVar's words alone (no sequence yet) and from its allele on the transcript shown */
const words = (c: string) => clinvarClassOn(get(c), 'chr17', tx, sv, null);
const allele = (c: string) => clinvarClassOn(get(c), 'chr17', tx, sv, ts);

// ---- 1. nonsense variants UCSC calls missense / stop lost: loss of function ----
for (const [c, conseq] of [['c.5449G>T', 'missense variant'], ['c.5153G>A', 'missense variant'], ['c.5484T>A', 'stop lost'], ['c.5431C>T', 'missense variant'], ['c.303T>A', 'missense variant']]) {
  ok(`${c}: UCSC's consequence is ${conseq}`, get(c).conseq === conseq, get(c).conseq);
  ok(`${c}: loss of function at parse (p. name first)`, get(c).effect === 'lof', get(c).effect);
  const w = words(c), a = allele(c);
  ok(`${c}: loss of function from ClinVar's p. name`, w.effect === 'lof' && w.source === 'protein', w);
  ok(`${c}: loss of function from its allele on NM_007294.4`, a.effect === 'lof' && a.source === 'allele' && /stop gained/.test(a.term ?? ''), a);
}
// the last exon (c.5484, p.Cys1828*) and 19 nt before the last junction (c.5449, p.Glu1817*): escape; c.5153: NMD
ok('c.5484T>A escapes NMD (last exon)', allele('c.5484T>A').nmd?.call === 'escape' && /last exon/.test(allele('c.5484T>A').nmd!.why), allele('c.5484T>A').nmd);
ok('c.5449G>T escapes NMD (19 nt)', allele('c.5449G>T').nmd?.call === 'escape' && /19 nt/.test(allele('c.5449G>T').nmd!.why), allele('c.5449G>T').nmd);
ok('c.5153G>A triggers NMD', allele('c.5153G>A').nmd?.call === 'nmd', allele('c.5153G>A').nmd);
ok('c.5449G>T escapes NMD from its words too', words('c.5449G>T').nmd?.call === 'escape', words('c.5449G>T').nmd);
// stop-lost words, a frameshift or a stop in the p. name: loss of function
for (const c of ['c.5486_5510del', 'c.5484dup', 'c.5484_5485del', 'c.66_67delinsTT']) {
  ok(`${c}: loss of function from its words`, words(c).effect === 'lof', words(c));
  ok(`${c}: loss of function from its allele`, allele(c).effect === 'lof', allele(c));
}
// as many residues for as many: missense, both ways; a missense UCSC calls splice donor (another transcript's): missense
for (const c of ['c.5359_5363delinsAGTGA', 'c.131_132delinsCT']) {
  ok(`${c}: missense from its words`, words(c).effect === 'missense', words(c));
  ok(`${c}: missense from its allele`, allele(c).effect === 'missense', allele(c));
}

// ---- 2. start lost only on codon 1 ----
for (const c of ['c.190dup', 'c.143del', 'c.144del', 'c.891_896delinsTC', 'c.892_895dup']) {
  ok(`${c}: UCSC's consequence is initiator codon`, /initiator codon/.test(get(c).conseq), get(c).conseq);
  for (const [how, k] of [['words', words(c)], ['allele', allele(c)]] as const) {
    ok(`${c} (${how}): loss of function`, k.effect === 'lof', k);
    ok(`${c} (${how}): an NMD call, not start lost`, k.nmd?.call === 'nmd' && !/start lost/.test(k.nmd.why), k.nmd);
  }
}
ok('c.190dup: its new stop read at codon 65', /codon 65/.test(allele('c.190dup').nmd?.why ?? ''), allele('c.190dup').nmd);
for (const c of ['c.1A>G', 'c.3G>A']) for (const [how, k] of [['words', words(c)], ['allele', allele(c)]] as const)
  ok(`${c} (${how}): start lost, no NMD`, k.effect === 'lof' && k.nmd?.call === 'escape' && /start lost/.test(k.nmd.why), k);
// a variant naming no p. and only "initiator codon variant": start lost only when it lies on codon 1
{
  const v190 = { ...get('c.190dup'), protein: null, vcf: null };
  ok('no p. name, initiator codon words, off codon 1: not start lost', !/start lost/.test(clinvarClassOn(v190, 'chr17', tx, sv, ts).nmd?.why ?? ''), clinvarClassOn(v190, 'chr17', tx, sv, ts).nmd);
  const v1 = { ...get('c.1A>G'), protein: null, vcf: null };
  ok('no p. name, on codon 1: start lost', /start lost/.test(clinvarClassOn(v1, 'chr17', tx, sv, ts).nmd?.why ?? ''), clinvarClassOn(v1, 'chr17', tx, sv, ts).nmd);
}

// ---- 3. the engine: an insertion at an exon's edge, a two-base change bringing a stop ----
const cons = (pos: number, ref: string, alt: string) => {
  const rec = parseVcfRecord(`chr17\t${pos}\t.\t${ref}\t${alt}\t.\t.\t.`)!, al = alleleOf(rec, 1);
  return computeConsequence(al, alleleSpan(al, rec), tx, ts);
};
{
  const a = cons(43070927, 'C', 'CA');
  ok('c.4986dup: frameshift p.(Met1663Tyrfs*16), still named c.4986dup', a.terms[0] === 'frameshift_variant' && a.hgvsp === 'p.(Met1663Tyrfs*16)' && a.hgvsc === 'NM_007294.4:c.4986dup', a);
  const b = cons(43074330, 'C', 'CT');
  ok('c.4676dup (an insertion after exon 14): frameshift p.(Thr1561Asnfs*13)', b.terms[0] === 'frameshift_variant' && b.hgvsp === 'p.(Thr1561Asnfs*13)', b);
  const c = cons(43124030, 'CT', 'AA');
  ok('c.66_67delinsTT: stop gained p.(Leu22_Glu23delinsPheTer)', c.terms[0] === 'stop_gained' && c.hgvsp === 'p.(Leu22_Glu23delinsPheTer)', c);
  ok('c.4986dup and c.4676dup: loss of function on the transcript', allele('c.4986dup').effect === 'lof' && allele('c.4676dup').effect === 'lof', [allele('c.4986dup'), allele('c.4676dup')]);
}

// ---- 4. the track's NMD call and the variant panel's NMD test agree (past the first 150 nt: the panel's start-proximal rule) ----
{
  let n = 0;
  for (const v of items.values()) {
    const k = clinvarClassOn(v, 'chr17', tx, sv, ts);
    if (!k.nmd || !v.vcf || /start lost/.test(k.nmd.why)) continue;
    const rec = parseVcfRecord(`chr17\t${v.vcf.pos}\t.\t${v.vcf.ref}\t${v.vcf.alt}\t.\t.\t.`)!, al = alleleOf(rec, 1), sp = alleleSpan(al, rec);
    const c = computeConsequence(al, sp, tx, ts), verdict = nmdTest(al, sp, tx, ts, c, []).story.verdict;
    if (verdict.verdict === 'escape_start_proximal') continue;
    const panel = /escape|no_ptc|no_stop/.test(verdict.verdict) ? 'escape' : 'nmd';
    ok(`${v.hgvs}: track ${k.nmd.call} = panel ${verdict.verdict}`, panel === k.nmd.call, [k.nmd, verdict.verdict, verdict.headline]);
    n++;
  }
  ok('NMD compared on the fixture', n >= 10, n);
}

// ---- 4b. an indel moves the last exon junction in the mutant mRNA: the stop's distance counts it (track = panel) ----
{
  const at = (pos: number, ref: string, alt: string) => {
    const v: ClinvarVariant = { ...get('c.5449G>T'), start: pos - 1, end: pos - 1 + ref.length, vcf: { pos, ref, alt }, protein: null, conseq: '', genes: ['BRCA1'] };
    const k = clinvarClassOn(v, 'chr17', tx, sv, ts);
    const rec = parseVcfRecord(`chr17\t${pos}\t.\t${ref}\t${alt}\t.\t.\t.`)!, al = alleleOf(rec, 1), sp = alleleSpan(al, rec);
    const c = computeConsequence(al, sp, tx, ts);
    return { k, c, verdict: nmdTest(al, sp, tx, ts, c, []).story.verdict.verdict };
  };
  const ins = at(43047692, 'T', 'TAG');
  ok('c.5417_5418insCT p.(Ile1807Ter): 51 nt, borderline NMD (not 49 nt, escape)', ins.c.hgvsp === 'p.(Ile1807Ter)' && ins.k.nmd?.call === 'nmd' && !!ins.k.nmd.borderline && /51 nt/.test(ins.k.nmd.why) && ins.verdict === 'nmd_borderline', [ins.c.hgvsc, ins.c.hgvsp, ins.k.nmd, ins.verdict]);
  // every 1-nt deletion, 1- and 2-nt insertion over the coding part of the last four exons: track and panel agree
  const S = (a: number, b: number) => ts.seqAt(a, b).toUpperCase();
  const word = (vd: string) => (vd === 'nmd_borderline' ? 'nmd-b' : vd === 'nmd' ? 'nmd' : /escape|no_ptc|no_stop/.test(vd) ? 'escape' : vd);
  let n = 0, bad = 0;
  const tail = [...tx.exons].sort((a, b) => (tx.strand > 0 ? a.start - b.start : b.start - a.start)).slice(-4);
  for (const e of tail) for (let p = Math.max(e.start, tx.cdsStart!); p < Math.min(e.end, tx.cdsEnd!); p++) {
    const r = S(p - 1, p + 1);
    if (!/^[ACGT]{2}$/.test(r)) continue;
    for (const [ref, alt] of [[r, r[0]], [r[0], r[0] + 'A'], [r[0], r[0] + 'AG']]) {
      const t = at(p, ref, alt);
      if (!t.k.nmd || /start lost/.test(t.k.nmd.why) || t.verdict === 'escape_start_proximal' || t.c.terms[0] !== 'frameshift_variant' && t.c.terms[0] !== 'stop_gained') continue;
      const track = t.k.nmd.call === 'nmd' ? (t.k.nmd.borderline ? 'nmd-b' : 'nmd') : 'escape';
      n++;
      if (track !== word(t.verdict) && bad++ < 5) console.log(`  ${t.c.hgvsc} ${t.c.hgvsp}: track ${track} (${t.k.nmd.why}), panel ${t.verdict}`);
    }
  }
  ok(`indels over the last four exons: track = panel (${n} compared)`, n > 500 && bad === 0, { n, bad });
}

// ---- the words: p. name first, then the consequence ----
const eff: [string, string | null, string][] = [
  ['missense variant', 'p.Glu1817Ter', 'lof'], ['missense variant', 'p.(Glu1817*)', 'lof'], ['initiator codon variant', 'p.Cys64fs', 'lof'],
  ['stop lost', 'p.Cys1828Ter', 'lof'], ['missense variant', 'p.Met1Ile', 'lof'], ['', 'p.Ter1864GlnextTer?', 'inframe'], ['', 'p.Ter1864Gln', 'inframe'],
  ['splice donor variant', 'p.Cys44Ser', 'missense'], ['', 'p.Cys1787_Gly1788delinsSerAsp', 'missense'], ['', 'p.Val1688del', 'inframe'],
  ['', 'p.Glu1754_Lys1755delinsAsp', 'inframe'], ['splice donor variant', 'p.Cys44=', 'lof'], ['splice donor variant', null, 'lof'], ['synonymous variant', 'p.Gly1803=', 'other'],
  ['frameshift variant', 'p.?', 'lof'], ['', null, 'other'],
];
for (const [c, p, want] of eff) ok(`clinvarEffect(${c}, ${p}) = ${want}`, clinvarEffect(c, p) === want, clinvarEffect(c, p));
ok('effectOfTerms', effectOfTerms(['start_lost']) === 'lof' && effectOfTerms(['stop_lost']) === 'inframe' && effectOfTerms(['splice_region_variant', 'intron_variant']) === 'other' && effectOfTerms(['protein_altering_variant']) === 'missense');
for (const [p, r] of [['p.(Cys64Leufs*2)', 65], ['p.(Glu1817*)', 1817], ['p.(Cys1828_Glu1829delinsTer)', 1828], ['p.(Leu22_Glu23delinsPheTer)', 23], ['p.(Lys2_Cys3insGlyTer)', 4], ['p.(Met48Ter)', 48], ['p.(Cys64Leufs*?)', null], ['p.(Arg5Trp)', null]] as const)
  ok(`stopResidue ${p}`, stopResidue(p) === r, stopResidue(p));

// ---- 5. the tile cache counts the tiles that failed ----
async function tiles() {
  const fails = new TileCache<number>(() => Promise.reject(new Error('UCSC API unreachable')), 1e9, 0, () => {});
  fails.want(0, 300_000, 100_000, 0);
  for (let i = 0; i < 5; i++) await new Promise(r => setTimeout(r, 0));
  const a = fails.collect(0, 300_000, 100_000);
  ok('every tile failed: failed = tiles, no gap', a.failed === 3 && a.tiles === 3 && !a.gaps.length && a.error === 'UCSC API unreachable', a);
  const some = new TileCache<number>((s, _e, size) => (s / size === 1 ? Promise.reject(new Error('down')) : Promise.resolve([s])), 1e9, 0, () => {});
  some.want(0, 300_000, 100_000, 0);
  for (let i = 0; i < 5; i++) await new Promise(r => setTimeout(r, 0));
  const b = some.collect(0, 300_000, 100_000);
  ok('one tile of three failed', b.failed === 1 && b.tiles === 3 && b.items.length === 2, b);
}
await tiles();

console.log(`clinvar-nmd-check: ${pass} passed, ${fail} failed`);
if (fail) process.exit(1);
