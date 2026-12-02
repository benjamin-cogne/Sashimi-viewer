/**
 * A VCF allele's consequence on one transcript, computed in the page when the file carries no annotation (or for the
 * transcripts it does not list), and its NMD test. Both stand on the splice model (spliceModel.ts): the transcript is
 * built and translated from the reference with the allele put in (buildIsoform), the proteins compared (proteinDiff),
 * the premature stop judged by the 50–55-nt rule (nmdVerdict); a canonical splice-site allele is tested as the skipping of
 * its exon. The result is a SpliceStory, so that the splicing cartoon (SpliceCartoon.tsx) can play it.
 *
 * Terms are Sequence Ontology's, as Ensembl VEP names them (McLaren W et al., Genome Biol 2016); HGVS as the HGVS
 * recommendations write them (den Dunnen JT et al., Hum Mutat 2016), with two simplifications said where used: indels
 * are placed where the VCF puts them (not shifted 3′), and an in-frame insertion copying the residues before it is
 * written dup.
 */
import { buildIsoform, domainStatus, nmdVerdict, pickDomains, proteinDiff, type Block, type Isoform, type NmdVerdict, type SpliceStory } from './spliceModel';
import { cdnaPosition, type TxModel } from './geometry';
import type { ProteinDomain } from './types';
import { catOfTerm, worstTerm, type Allele, type TxConsequence } from './vcfModel';

const AA3: Record<string, string> = { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', U: 'Sec', O: 'Pyl', '*': 'Ter', X: 'Xaa' };
export const aa3 = (c: string | undefined) => (c ? AA3[c] ?? 'Xaa' : '?');
const aaRun = (s: string) => s.split('').map(aa3).join('');
const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };
const rc = (s: string) => s.split('').reverse().map(c => COMP[c] ?? 'N').join('');

const exonBlocks = (tx: TxModel): Block[] => tx.exons.map(e => ({ start: e.start, end: e.end, kind: 'exon' as const, rank: e.rank }));

/** A transcript's reference, as the splice model reads it, and its canonical isoform (built once per transcript). */
export interface TxSeq { seqAt: (start: number, end: number) => string; canonical: Isoform }
export const txSequence = (tx: TxModel, seqAt: (start: number, end: number) => string): TxSeq => ({ seqAt, canonical: buildIsoform(exonBlocks(tx), tx, seqAt) });
/** The genomic windows a transcript's sequence needs: its exons with a margin, merged when close (as storyWindows). */
export function txWindows(tx: TxModel, margin = 10, gap = 5000): [number, number][] {
  const out: [number, number][] = [];
  for (const e of [...tx.exons].sort((a, b) => a.start - b.start)) {
    const a = Math.max(0, e.start - margin), b = e.end + margin, last = out[out.length - 1];
    if (last && a - last[1] <= gap) last[1] = Math.max(last[1], b); else out.push([a, b]);
  }
  return out;
}

/** The reference with the allele put in, for the block that holds it whole (an indel across an exon edge is left out: a splice question). */
function withAllele(seqAt: TxSeq['seqAt'], al: Allele): TxSeq['seqAt'] {
  const s = al.pos0, e = al.pos0 + al.ref.length;
  return (a, b) => {
    const base = seqAt(a, b);
    if (al.kind === 'ins' ? !(s > a && s < b) : !(s >= a && e <= b)) return base;
    return base.slice(0, s - a) + al.alt + base.slice(e - a);
  };
}

/** The protein position (1-based) a cDNA label stands for: c.601 → 201, c.401+6 → 134, c.-23 → 1, c.*120 → the last */
export function aaOfLabel(bare: string, length: number): number {
  const m = /^(\*)?(-?\d+)/.exec(bare);
  if (!m) return 1;
  if (m[1]) return length;
  const n = Number(m[2]);
  return n < 1 ? 1 : Math.min(length, Math.ceil(n / 3));
}

const ov = (a0: number, a1: number, b0: number, b1: number) => a0 < b1 && b0 < a1;

/** The splice sites and regions an allele touches, by intron (Ensembl's: donor / acceptor ±1–2 intronic bases; region exon 1–3, intron 3–8). */
function spliceTerms(tx: TxModel, s: number, e: number, ins: boolean): { terms: string[]; site: { donor: boolean; exonRank: number } | null } {
  const ex = [...tx.exons].sort((a, b) => a.start - b.start), plus = tx.strand > 0;
  const [q0, q1] = ins ? [s - 1, s + 1] : [s, e];
  const terms = new Set<string>();
  let site: { donor: boolean; exonRank: number } | null = null;
  for (let i = 0; i + 1 < ex.length; i++) {
    const a = ex[i], b = ex[i + 1];
    // the intron's left end follows exon a, its right end precedes exon b (in genomic order)
    const leftSite = [a.end, a.end + 2] as const, rightSite = [b.start - 2, b.start] as const;
    const leftIsDonor = plus;
    const hit = (r: readonly [number, number]) => (ins ? q0 >= r[0] && q1 <= r[1] : ov(q0, q1, r[0], r[1]));
    if (hit(leftSite)) { terms.add(leftIsDonor ? 'splice_donor_variant' : 'splice_acceptor_variant'); site ??= { donor: leftIsDonor, exonRank: a.rank }; }
    if (hit(rightSite)) { terms.add(leftIsDonor ? 'splice_acceptor_variant' : 'splice_donor_variant'); site ??= { donor: !leftIsDonor, exonRank: b.rank }; }
    const regions: [number, number][] = [[a.end - 3, a.end], [a.end + 2, a.end + 8], [b.start - 8, b.start - 2], [b.start, b.start + 3]];
    if (regions.some(r => ov(q0, q1, r[0], r[1]))) terms.add('splice_region_variant');
  }
  return { terms: [...terms], site };
}

/** HGVS c. (n. for a non-coding transcript) of an allele, bases on the transcript's strand. */
export function hgvsC(al: Allele, tx: TxModel): string | undefined {
  if (al.kind === 'sv' || al.kind === 'other') return undefined;
  const plus = tx.strand > 0, cp = (p: number) => cdnaPosition(p, tx).bare;
  const pre = `${tx.transcriptId}:${tx.cdsStart == null ? 'n' : 'c'}.`;
  const s = al.pos0, e = al.pos0 + al.ref.length;
  const first = plus ? s : e - 1, last = plus ? e - 1 : s;
  const alt = plus ? al.alt : rc(al.alt);
  if (al.kind === 'snv') return `${pre}${cp(s)}${plus ? al.ref : rc(al.ref)}>${alt}`;
  if (al.kind === 'del') return `${pre}${cp(first)}${e - s > 1 ? `_${cp(last)}` : ''}del`;
  if (al.kind === 'ins') return `${pre}${cp(plus ? s - 1 : s)}_${cp(plus ? s : s - 1)}ins${alt}`;
  return `${pre}${cp(first)}${e - s > 1 ? `_${cp(last)}` : ''}delins${alt}`;
}

/** The exon or intron an allele lies in, in transcription order ("exon 4/6", "intron 3/5"). */
function whereOf(tx: TxModel, s: number): string | undefined {
  const n = tx.exons.length;
  const ex = tx.exons.find(x => s >= x.start && s < x.end);
  if (ex) return `exon ${ex.rank}/${n}`;
  const sorted = [...tx.exons].sort((a, b) => a.start - b.start);
  for (let i = 0; i + 1 < sorted.length; i++) if (s >= sorted[i].end && s < sorted[i + 1].start) {
    const r = Math.min(sorted[i].rank, sorted[i + 1].rank);
    return `intron ${r}/${n - 1}`;
  }
  return undefined;
}

/** The coding change: term and protein HGVS, from the canonical and the mutated proteins. */
function codingChange(C: string, M: string, mut: Isoform, al: Allele, tx: TxModel, firstAa: number): { term: string; hgvsp: string } {
  const net = al.alt.length - al.ref.length;
  const s = al.pos0, e = al.pos0 + al.ref.length;
  const startCodon: [number, number] | null = tx.cdsStart == null || tx.cdsEnd == null ? null : tx.strand > 0 ? [tx.cdsStart, tx.cdsStart + 3] : [tx.cdsEnd - 3, tx.cdsEnd];
  const stopCodon: [number, number] | null = tx.cdsStart == null || tx.cdsEnd == null ? null : tx.strand > 0 ? [tx.cdsEnd - 3, tx.cdsEnd] : [tx.cdsStart, tx.cdsStart + 3];
  const hits = (r: [number, number] | null) => !!r && (al.kind === 'ins' ? s > r[0] && s < r[1] : ov(s, e, r[0], r[1]));
  if (hits(startCodon) && M[0] !== 'M') return { term: 'start_lost', hgvsp: 'p.(Met1?)' };
  let p = 0;
  while (p < C.length && p < M.length && C[p] === M[p]) p++;
  if (C === M) {
    if (hits(stopCodon)) return { term: 'stop_retained_variant', hgvsp: `p.(Ter${C.length + 1}=)` };
    return { term: 'synonymous_variant', hgvsp: `p.(${aa3(C[firstAa - 1])}${firstAa}=)` };
  }
  if (p >= C.length && M.length > C.length) return { term: 'stop_lost', hgvsp: `p.(Ter${C.length + 1}${aa3(M[C.length])}ext*${mut.stopIndex != null ? M.length - C.length : '?'})` };
  if (net % 3 !== 0) {
    const k = mut.stopIndex != null ? M.length - p + 1 : null;
    if (p >= M.length) return { term: 'frameshift_variant', hgvsp: `p.(${aa3(C[p])}${p + 1}Ter)` };
    return { term: 'frameshift_variant', hgvsp: `p.(${aa3(C[p])}${p + 1}${aa3(M[p])}fs*${k ?? '?'})` };
  }
  // in frame: a premature stop leaves the canonical protein's beginning
  if (M.length < C.length && C.startsWith(M) && C.length - M.length !== -net / 3) return { term: 'stop_gained', hgvsp: `p.(${aa3(C[M.length])}${M.length + 1}*)` };
  let sfx = 0;
  while (sfx < C.length - p && sfx < M.length - p && C[C.length - 1 - sfx] === M[M.length - 1 - sfx]) sfx++;
  const lost = C.slice(p, C.length - sfx), ins = M.slice(p, M.length - sfx);
  const at = (i: number) => `${aa3(C[i])}${i + 1}`;
  if (lost.length === 1 && ins.length === 1) return { term: 'missense_variant', hgvsp: `p.(${at(p)}${aa3(ins)})` };
  if (lost.length && lost.length === ins.length) return { term: 'missense_variant', hgvsp: `p.(${at(p)}_${at(p + lost.length - 1)}delins${aaRun(ins)})` };
  if (!ins.length) return { term: 'inframe_deletion', hgvsp: `p.(${at(p)}${lost.length > 1 ? `_${at(p + lost.length - 1)}` : ''}del)` };
  if (!lost.length) {
    // an insertion repeating the residues before it is a duplication
    if (p >= ins.length && C.slice(p - ins.length, p) === ins) return { term: 'inframe_insertion', hgvsp: `p.(${at(p - ins.length)}${ins.length > 1 ? `_${at(p - 1)}` : ''}dup)` };
    return { term: 'inframe_insertion', hgvsp: `p.(${at(p - 1)}_${at(p)}ins${aaRun(ins)})` };
  }
  return { term: net < 0 ? 'inframe_deletion' : 'inframe_insertion', hgvsp: `p.(${at(p)}${lost.length > 1 ? `_${at(p + lost.length - 1)}` : ''}delins${aaRun(ins)})` };
}

export interface ComputedConsequence extends TxConsequence {
  /** the protein position it is drawn at on the protein (1-based): a non-coding allele at its exon join, UTR at the ends */
  aa: number | null;
}

/**
 * The consequence of an allele on a transcript. With the transcript's sequence (`ts`) the coding change is read from
 * the two proteins; without it, an indel is still in frame or not, a substitution only "coding".
 */
export function computeConsequence(al: Allele, span: [number, number], tx: TxModel, ts: TxSeq | null): ComputedConsequence {
  const base = { transcript: tx.transcriptId, gene: tx.geneName, source: 'computed' as const };
  const [s, e] = span;
  const protLen = ts ? ts.canonical.protein.length : tx.cdsStart != null && tx.cdsEnd != null ? Math.round(tx.exons.reduce((t, x) => t + Math.max(0, Math.min(x.end, tx.cdsEnd!) - Math.max(x.start, tx.cdsStart!)), 0) / 3) - 1 : 0;
  if (e <= tx.start - 5000 || s >= tx.end + 5000) return { ...base, terms: ['intergenic_variant'], cat: 'other', aa: null };
  if (al.kind === 'sv' || al.kind === 'other') {
    const exonic = tx.exons.some(x => ov(s, Math.max(e, s + 1), x.start, x.end));
    return { ...base, terms: [exonic ? 'feature_truncation' : 'intron_variant'], cat: 'other', where: whereOf(tx, s), aa: tx.cdsStart != null ? 1 : null };
  }
  if (e <= tx.start || s >= tx.end) {
    const down = (s >= tx.end) === (tx.strand > 0);
    return { ...base, terms: [down ? 'downstream_gene_variant' : 'upstream_gene_variant'], cat: 'other', aa: tx.cdsStart != null ? (down ? protLen : 1) : null };
  }
  const ins = al.kind === 'ins';
  const firstG = tx.strand > 0 ? s : Math.max(s, e - 1);
  const cpos = cdnaPosition(ins ? s : firstG, tx);
  const splice = spliceTerms(tx, s, e, ins);
  const terms: string[] = [...splice.terms];
  const exonic = tx.exons.some(x => (ins ? s > x.start && s < x.end : ov(s, e, x.start, x.end)));
  const coding = tx.cdsStart != null && tx.cdsEnd != null && tx.exons.some(x => {
    const a = Math.max(x.start, tx.cdsStart!), b = Math.min(x.end, tx.cdsEnd!);
    return a < b && (ins ? s > a && s < b : ov(s, e, a, b));
  });
  let hgvsp: string | undefined;
  if (tx.cdsStart == null) terms.push(exonic ? 'non_coding_transcript_exon_variant' : 'intron_variant');
  else if (coding) {
    const net = al.alt.length - al.ref.length;
    const firstAa = aaOfLabel(cpos.bare, Math.max(1, protLen));
    if (ts && ts.canonical.protein) {
      const mut = buildIsoform(exonBlocks(tx), tx, withAllele(ts.seqAt, al));
      const ch = codingChange(ts.canonical.protein, mut.protein, mut, al, tx, firstAa);
      terms.push(ch.term); hgvsp = ch.hgvsp;
    } else terms.push(net % 3 !== 0 ? 'frameshift_variant' : net < 0 ? 'inframe_deletion' : net > 0 ? 'inframe_insertion' : 'coding_sequence_variant');
  } else if (exonic) terms.push(cpos.kind === 'utr3' ? '3_prime_UTR_variant' : '5_prime_UTR_variant');
  else if (!terms.some(t => t === 'splice_donor_variant' || t === 'splice_acceptor_variant')) terms.push('intron_variant');
  const worst = worstTerm(terms);
  return { ...base, terms: [worst, ...terms.filter(t => t !== worst)], cat: catOfTerm(worst), hgvsc: hgvsC(al, tx), hgvsp, where: whereOf(tx, s),
    aa: tx.cdsStart != null ? aaOfLabel(cpos.bare, Math.max(1, protLen)) : null };
}

// ---- the NMD test ----

export interface NmdTest {
  /** what was tested: the allele's own transcript, or the skipping of the exon whose splice site it changes */
  kind: 'allele' | 'skip';
  story: SpliceStory;
  /** a position or an outcome assumed rather than read (the skipping of an exon at a splice site) */
  assumed: boolean;
  note: string;
}
const noPtc = (headline: string, text: string, fromStart: number | null): NmdVerdict => ({ verdict: 'no_ptc', degraded: false, ptc: null, ptcCodon: null, distanceToLastJunction: null, distanceFromStart: fromStart, utr3Length: null, longUtr: false, headline, text });

/**
 * The NMD test of an allele on a transcript: the transcript is built with the allele (a frameshift's or a nonsense
 * allele's premature stop read from the sequence, then the 50–55-nt rule, the last exon, start-proximal stops); a
 * splice donor or acceptor allele is tested as the skipping of its exon (assumed: the commonest outcome, Abramowicz A &
 * Gos M, J Appl Genet 2018); an allele that leaves the frame and the stop is said so.
 */
export function nmdTest(al: Allele, span: [number, number], tx: TxModel, ts: TxSeq, cons: TxConsequence, features: ProteinDomain[]): NmdTest {
  const canonBlocks = exonBlocks(tx), canonical = ts.canonical, label = [cons.hgvsc?.split(':')[1], cons.hgvsp].filter(Boolean).join(' ');
  const site = spliceTerms(tx, span[0], span[1], al.kind === 'ins').site;
  if (site && /splice_(donor|acceptor)/.test(cons.terms.join(' '))) {
    const n = tx.exons.length;
    const blocks = canonBlocks.filter(b => b.rank !== site.exonRank);
    if (site.exonRank === 1 || site.exonRank === n || blocks.length === canonBlocks.length) {
      const aberrant = canonical, verdict = noPtc('First or last exon: no exon to skip', `The ${site.donor ? 'donor' : 'acceptor'} site of exon ${site.exonRank}/${n} has no exon to skip: intron retention or a cryptic site would follow, not predicted here.`, null);
      const diff = proteinDiff(canonical.protein, aberrant.protein, true);
      return { kind: 'skip', assumed: true, note: 'not predicted', story: { event: { kind: 'canonical', text: `${label}: splice site of exon ${site.exonRank}/${n}`, affected: [site.exonRank], blocks: canonBlocks, canonical: canonBlocks }, canonical, aberrant, verdict, diff, domains: domainStatus(pickDomains(features), diff) } };
    }
    const aberrant = buildIsoform(blocks, tx, ts.seqAt);
    const verdict = nmdVerdict(aberrant, canonical);
    const diff = proteinDiff(canonical.protein, aberrant.protein, verdict.verdict === 'no_ptc');
    const len = (tx.exons.find(x => x.rank === site.exonRank)?.end ?? 0) - (tx.exons.find(x => x.rank === site.exonRank)?.start ?? 0);
    return { kind: 'skip', assumed: true, note: `exon ${site.exonRank}/${n} skipping assumed (${len} nt, ${len % 3 === 0 ? 'in frame' : 'out of frame'}): the commonest outcome of a lost canonical ${site.donor ? 'donor' : 'acceptor'}; cryptic sites or intron retention are not predicted`,
      story: { event: { kind: 'skip', text: `${label}: exon ${site.exonRank} skipping assumed`, affected: [site.exonRank], blocks, canonical: canonBlocks }, canonical, aberrant, verdict, diff, domains: domainStatus(pickDomains(features), diff) } };
  }
  const aberrant = buildIsoform(canonBlocks, tx, withAllele(ts.seqAt, al));
  const ptc = cons.terms.some(t => t === 'stop_gained' || t === 'frameshift_variant');
  let verdict: NmdVerdict;
  if (ptc) verdict = nmdVerdict({ ...aberrant, stopGenomic: null }, canonical);
  else if (cons.terms.includes('start_lost')) verdict = { ...noPtc('Start codon lost', 'The start codon is changed: translation may start at a downstream methionine (an N-truncated protein) or not at all; no NMD prediction.', null), verdict: 'start_lost' };
  else if (cons.terms.includes('stop_lost')) verdict = { ...noPtc('Stop codon lost', `Translation reads on past the canonical stop${aberrant.stopIndex == null ? ' into the poly(A) tail: substrate of non-stop decay' : ' to the next stop: a C-terminally extended protein'}.`, null), verdict: aberrant.stopIndex == null ? 'no_stop' : 'no_ptc', degraded: aberrant.stopIndex == null };
  else verdict = noPtc('No premature stop codon', cons.cat === 'missense' || cons.cat === 'inframe' ? 'The reading frame and the canonical stop are kept: no NMD; the protein carries the change.' : 'The coding sequence is unchanged or the allele lies outside it: no NMD.', null);
  const diff = proteinDiff(canonical.protein, aberrant.protein, !ptc);
  return { kind: 'allele', assumed: false, note: ptc ? 'the premature stop read from the transcript built with the allele' : '',
    story: { event: { kind: 'canonical', text: label || 'the allele', affected: [], blocks: canonBlocks, canonical: canonBlocks }, canonical, aberrant, verdict, diff, domains: domainStatus(pickDomains(features), diff) } };
}
