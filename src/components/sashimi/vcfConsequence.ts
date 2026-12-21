/**
 * A VCF allele's consequence on one transcript, computed in the page when the file carries no annotation (or for the
 * transcripts it does not list), and its NMD test. Both stand on the splice model (spliceModel.ts): the transcript is
 * built and translated from the reference with the allele put in (buildIsoform), the proteins compared (proteinDiff),
 * the premature stop judged by the 50-nt rule, 51–55 nt borderline (nmdVerdict); a canonical splice-site allele is tested as the skipping of
 * its exon. The result is a SpliceStory, so that the splicing cartoon (SpliceCartoon.tsx) can play it.
 *
 * Terms are Sequence Ontology's, as Ensembl VEP names them (McLaren W et al., Genome Biol 2016); HGVS as the HGVS
 * recommendations write them (den Dunnen JT et al., Hum Mutat 2016): a deletion or an insertion in a repeat is named at
 * its most 3′ position on the transcript (the 3′ rule; a VCF holds it left-aligned on the genome, which is the 5′ end
 * on a plus-strand gene), an insertion copying the bases before it is a duplication (dup), at the c. and the p. level.
 * The consequence is that of the allele at that 3′ position too (VEP's default reads it where the VCF puts it, which
 * names an indel in a repeat astride an exon's edge differently on the two strands). Checked against VEP's own
 * HGVS on every gnomAD v4.1 exome allele of BRCA1 (minus strand) and BRCA2 (plus strand).
 */
import { buildIsoform, domainStatus, nmdVerdict, pickDomains, proteinDiff, type Block, type Isoform, type NmdVerdict, type SpliceStory } from './spliceModel';
import { cdnaPosition, translateCodon, type TxModel } from './geometry';
import type { ProteinDomain } from './types';
import { alleleKey, alleleOf, catOfTerm, svEvent, worstTerm, type Allele, type ConsCat, type TxConsequence, type VcfRecord } from './vcfModel';

const AA3: Record<string, string> = { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', U: 'Sec', O: 'Pyl', '*': 'Ter', X: 'Xaa' };
export const aa3 = (c: string | undefined) => (c ? AA3[c] ?? 'Xaa' : '?');
const aaRun = (s: string) => s.split('').map(aa3).join('');
const COMP: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };
export const rc = (s: string) => s.split('').reverse().map(c => COMP[c] ?? 'N').join('');

/**
 * The HGVS 3′ rule: a deletion or an insertion moved to its most 3′ position on the transcript, as far as the
 * reference lets it (a repeat's units are indistinguishable). `seqAt` gives the + strand reference; where it has none
 * (N), the allele stays where it is. Other alleles are returned as they are.
 */
/** how far shift3prime reads on each side of an allele: a shift that reaches it stops there, not at the repeat's end */
const shiftPad = (al: Allele) => 400 + Math.max(al.ref.length, al.alt.length);
export function shift3prime(al: Allele, tx: TxModel, seqAt: (start: number, end: number) => string): Allele {
  if (al.kind !== 'del' && al.kind !== 'ins') return al;
  const plus = tx.strand > 0, L = al.ref.length, PAD = shiftPad(al);
  const w0 = Math.max(0, al.pos0 - PAD), win = seqAt(w0, al.pos0 + L + PAD).toUpperCase();
  const g = (p: number) => { const c = win[p - w0]; return c === 'A' || c === 'C' || c === 'G' || c === 'T' ? c : ''; };
  let pos = al.pos0, alt = al.alt;
  if (al.kind === 'del') {
    if (plus) while (g(pos + L) && g(pos + L) === g(pos)) pos++;
    else while (g(pos - 1) && g(pos - 1) === g(pos + L - 1)) pos--;
    return pos === al.pos0 ? al : { ...al, pos0: pos, ref: win.slice(pos - w0, pos - w0 + L) };
  }
  if (plus) while (g(pos) && g(pos) === alt[0]) { alt = alt.slice(1) + alt[0]; pos++; }
  else while (g(pos - 1) && g(pos - 1) === alt[alt.length - 1]) { alt = alt[alt.length - 1] + alt.slice(0, -1); pos--; }
  return pos === al.pos0 ? al : { ...al, pos0: pos, alt };
}

/**
 * An insertion at an exon's edge where an intron starts (between the exon's last base and the donor's GT, or between
 * the acceptor's AG and the exon's first base) goes into the mRNA: the intron's splice sites are not changed, so the
 * inserted bases are spliced in with the exon (BRCA1 c.4986dup, c.4676dup: frameshifts). For the consequence and the
 * transcript built with it, it is read inside the exon: a copy of the exon's bases next to it put before them (the
 * same sequence), else the exon's edge base replaced by itself and the insertion. Its name keeps the 3′ position
 * (hgvsC shifts the allele given). Other alleles are returned as they are.
 */
export function intoExon(al: Allele, tx: TxModel, seqAt: (start: number, end: number) => string): Allele {
  if (al.kind !== 'ins') return al;
  const s = al.pos0, n = al.alt.length;
  // an exon edge with an intron on its other side (not the transcript's ends)
  const ex = tx.exons.find(x => (s === x.end && s < tx.end) || (s === x.start && s > tx.start));
  if (!ex) return al;
  const atEnd = s === ex.end;
  // a duplication of the exon's bases next to the edge: the copy before (+ strand side) them, strictly inside the exon
  const [d0, d1] = atEnd ? [s - n, s] : [s, s + n];
  if (d0 > ex.start && d1 < ex.end && seqAt(d0, d1).toUpperCase() === al.alt) return { ...al, pos0: atEnd ? d0 : d1 };
  const edge = (atEnd ? seqAt(s - 1, s) : seqAt(s, s + 1)).toUpperCase();
  if (!/^[ACGT]$/.test(edge)) return al;
  return atEnd ? { pos0: s - 1, ref: edge, alt: edge + al.alt, kind: 'delins', raw: al.raw } : { pos0: s, ref: edge, alt: al.alt + edge, kind: 'delins', raw: al.raw };
}

/**
 * A deletion or an insertion left-aligned and anchored as VCF normalisation writes it (vt normalize, bcftools norm: Tan A
 * et al., Bioinformatics 2015;31:2202-4): moved to its leftmost position on the genome, the base before it as anchor.
 * gnomAD's, ClinVar's and a normalised VCF's alleles are written so. null when the reference does not give the base
 * where the shift stops (it may go further: not normalised), when the shift reached the edge of what shift3prime reads
 * (a repeat longer than its window: the leftmost position is not known), or for an allele of another kind.
 */
export function leftAlign(al: Allele, seqAt: (start: number, end: number) => string): { al: Allele; vcf: { pos: number; ref: string; alt: string } } | null {
  if (al.kind !== 'del' && al.kind !== 'ins') return null;
  const l = shift3prime(al, { strand: -1 } as TxModel, seqAt), anchor = l.pos0 >= 1 ? seqAt(l.pos0 - 1, l.pos0).toUpperCase() : '';
  if (!/^[ACGT]$/.test(anchor) || l.pos0 <= al.pos0 - shiftPad(al)) return null;
  return { al: l, vcf: l.kind === 'del' ? { pos: l.pos0, ref: anchor + l.ref, alt: anchor } : { pos: l.pos0, ref: anchor, alt: anchor + l.alt } };
}

/**
 * The allele `a` of a record as gnomAD names it (alleleKey of its normalised form: an indel left-aligned, leftAlign), and
 * the allele to ask gnomAD for. `exact` false: an indel the reference given could not left-align (none given, or it
 * stops short); its key is that of the allele as written, which gnomAD may hold at another place of the repeat, so its
 * absence there proves nothing.
 */
export function gnomadKeyOf(chrom: string, r: VcfRecord, a: number, seqAt: ((start: number, end: number) => string) | null | undefined):
  { key: string; pos: number; ref: string; alt: string; exact: boolean } {
  const alt = r.alts[a - 1] ?? '', al = alleleOf(r, a);
  if (al.kind === 'del' || al.kind === 'ins') {
    const l = seqAt ? leftAlign(al, seqAt) : null;
    if (l) return { key: alleleKey(chrom, l.vcf.pos, l.vcf.ref, l.vcf.alt), ...l.vcf, exact: true };
    return { key: alleleKey(chrom, r.pos, r.ref, alt), pos: r.pos, ref: r.ref, alt, exact: false };
  }
  return { key: alleleKey(chrom, r.pos, r.ref, alt), pos: r.pos, ref: r.ref, alt, exact: true };
}

const exonBlocks = (tx: TxModel): Block[] => tx.exons.map(e => ({ start: e.start, end: e.end, kind: 'exon' as const, rank: e.rank }));

/** a transcript's exons in genomic order (asked for each allele: sorted once) */
const sortedExons = new WeakMap<TxModel, TxModel['exons']>();
const exonsByStart = (tx: TxModel) => { let e = sortedExons.get(tx); if (!e) sortedExons.set(tx, e = [...tx.exons].sort((a, b) => a.start - b.start)); return e; };

/** A transcript's reference, as the splice model reads it, and its canonical isoform (built once per transcript). */
export interface TxSeq { seqAt: (start: number, end: number) => string; canonical: Isoform }
export const txSequence = (tx: TxModel, seqAt: (start: number, end: number) => string): TxSeq => ({ seqAt, canonical: buildIsoform(exonBlocks(tx), tx, seqAt) });
/**
 * The genomic windows a transcript's sequence needs. A transcript up to TX_WHOLE_BP: its whole span, so that an
 * intronic deletion or insertion is named by the 3′ rule too (it needs the bases around it). A longer one: its exons
 * with a margin (the indels of a splice region and of the exons shifted; a deep intronic one named where the VCF puts
 * it), merged when close.
 */
export const TX_WHOLE_BP = 300_000;
export function txWindows(tx: TxModel, margin = 150, gap = 5000): [number, number][] {
  if (tx.end - tx.start <= TX_WHOLE_BP) return [[Math.max(0, tx.start - 500), tx.end + 500]];
  const out: [number, number][] = [];
  for (const e of exonsByStart(tx)) {
    const a = Math.max(0, e.start - margin), b = e.end + margin, last = out[out.length - 1];
    if (last && a - last[1] <= gap) last[1] = Math.max(last[1], b); else out.push([a, b]);
  }
  return out;
}

/** The reference read from the windows fetched: the bases they hold, N where they hold none (a request may reach past them). */
export function seqFromWindows(ws: [number, number][], got: string[]): (start: number, end: number) => string {
  return (x, y) => {
    for (let i = 0; i < ws.length; i++) if (x >= ws[i][0] && y <= ws[i][1]) return got[i].slice(x - ws[i][0], y - ws[i][0]);
    let out = '';
    for (let p = x; p < y;) {
      const i = ws.findIndex(w => p >= w[0] && p < w[1]);
      if (i >= 0) { const e = Math.min(y, ws[i][1]); out += got[i].slice(p - ws[i][0], e - ws[i][0]); p = e; }
      else { const next = Math.min(y, ...ws.filter(w => w[0] > p).map(w => w[0])); out += 'N'.repeat(next - p); p = next; }
    }
    return out;
  };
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

/**
 * The splice sites and regions an allele touches, by intron, as Ensembl VEP defines them: donor / acceptor the two
 * intronic bases; donor region +3 to +6 (its 5th base apart: the best conserved after +1 and +2); polypyrimidine tract
 * −3 to −17; splice region the exon's 3 bases and the intron's 3 to 8.
 */
function spliceTerms(tx: TxModel, s: number, e: number, ins: boolean): { terms: string[]; site: { donor: boolean; exonRank: number } | null } {
  const ex = exonsByStart(tx), plus = tx.strand > 0;
  const [q0, q1] = ins ? [s - 1, s + 1] : [s, e];
  const terms = new Set<string>();
  let site: { donor: boolean; exonRank: number } | null = null;
  for (let i = 0; i + 1 < ex.length; i++) {
    const a = ex[i], b = ex[i + 1];
    if (q1 <= a.end - 3 || q0 >= b.start + 3) continue;
    // the intron's left end follows exon a, its right end precedes exon b (in genomic order)
    const leftSite = [a.end, a.end + 2] as const, rightSite = [b.start - 2, b.start] as const;
    const leftIsDonor = plus;
    const hit = (r: readonly [number, number]) => (ins ? q0 >= r[0] && q1 <= r[1] : ov(q0, q1, r[0], r[1]));
    if (hit(leftSite)) { terms.add(leftIsDonor ? 'splice_donor_variant' : 'splice_acceptor_variant'); site ??= { donor: leftIsDonor, exonRank: a.rank }; }
    if (hit(rightSite)) { terms.add(leftIsDonor ? 'splice_acceptor_variant' : 'splice_donor_variant'); site ??= { donor: !leftIsDonor, exonRank: b.rank }; }
    // intronic bases d1..d2 from an end of the intron (1 = the first intronic base), as a genomic range
    const left = (d1: number, d2: number): [number, number] => [a.end + d1 - 1, a.end + d2];
    const right = (d1: number, d2: number): [number, number] => [b.start - d2, b.start - d1 + 1];
    const donor = leftIsDonor ? left : right, acceptor = leftIsDonor ? right : left;
    const on = (r: [number, number]) => ov(q0, q1, r[0], r[1]);
    if (on([a.end - 3, a.end]) || on([b.start, b.start + 3]) || on(donor(7, 8)) || on(acceptor(3, 8))) terms.add('splice_region_variant');
    if (on(donor(5, 5))) terms.add('splice_donor_5th_base_variant');
    else if (on(donor(3, 6))) terms.add('splice_donor_region_variant');
    if (on(acceptor(3, 17))) terms.add('splice_polypyrimidine_tract_variant');
  }
  return { terms: [...terms], site };
}

/**
 * HGVS c. (n. for a non-coding transcript) of an allele, bases on the transcript's strand. With the reference
 * (`seqAt`), a deletion or an insertion is named at its most 3′ position, and an insertion copying the bases before it
 * is a duplication; without it, where the VCF puts it.
 */
export function hgvsC(given: Allele, tx: TxModel, seqAt?: (start: number, end: number) => string): string | undefined {
  if (given.kind === 'sv' || given.kind === 'other') return undefined;
  const al = seqAt ? shift3prime(given, tx, seqAt) : given;
  return nameAllele(al, tx.strand > 0, p => cdnaPosition(p, tx).bare, `${tx.transcriptId}:${tx.cdsStart == null ? 'n' : 'c'}.`, seqAt);
}

/**
 * HGVS g. of an allele on a chromosome's RefSeq accession (`acc`: NC_000019.10): with the reference, an indel at its
 * most 3′ position on the + strand and an insertion copying the bases before it a duplication, as hgvsC.
 */
export function hgvsG(given: Allele, acc: string, seqAt?: (start: number, end: number) => string): string | undefined {
  if (given.kind === 'sv' || given.kind === 'other') return undefined;
  const al = seqAt ? shift3prime(given, { strand: 1 } as TxModel, seqAt) : given;
  return nameAllele(al, true, p => String(p + 1), `${acc}:g.`, seqAt);
}

/** The HGVS description of an allele already at its 3′ position, `cp` numbering a 0-based genomic position on the strand. */
function nameAllele(al: Allele, plus: boolean, cp: (p: number) => string, pre: string, seqAt?: (start: number, end: number) => string): string {
  const s = al.pos0, e = al.pos0 + al.ref.length;
  const first = plus ? s : e - 1, last = plus ? e - 1 : s;
  const alt = plus ? al.alt : rc(al.alt);
  if (al.kind === 'snv') return `${pre}${cp(s)}${plus ? al.ref : rc(al.ref)}>${alt}`;
  if (al.kind === 'del') return `${pre}${cp(first)}${e - s > 1 ? `_${cp(last)}` : ''}del`;
  if (al.kind === 'ins') {
    if (seqAt) {
      // the copy before the insertion point, on the transcript: on the genome's left for a plus-strand gene
      const n = al.alt.length, [d0, d1] = plus ? [s - n, s] : [s, s + n];
      if (d0 >= 0 && seqAt(d0, d1).toUpperCase() === al.alt) {
        const a = plus ? d0 : d1 - 1, b = plus ? d1 - 1 : d0;
        return `${pre}${cp(a)}${n > 1 ? `_${cp(b)}` : ''}dup`;
      }
    }
    return `${pre}${cp(plus ? s - 1 : s)}_${cp(plus ? s : s - 1)}ins${alt}`;
  }
  return `${pre}${cp(first)}${e - s > 1 ? `_${cp(last)}` : ''}delins${alt}`;
}

/** The exon or intron an allele lies in, in transcription order ("exon 4/6", "intron 3/5"). */
function whereOf(tx: TxModel, s: number): string | undefined {
  const n = tx.exons.length;
  const ex = tx.exons.find(x => s >= x.start && s < x.end);
  if (ex) return `exon ${ex.rank}/${n}`;
  const sorted = exonsByStart(tx);
  for (let i = 0; i + 1 < sorted.length; i++) if (s >= sorted[i].end && s < sorted[i + 1].start) {
    const r = Math.min(sorted[i].rank, sorted[i + 1].rank);
    return `intron ${r}/${n - 1}`;
  }
  return undefined;
}

/** The coding change: term and protein HGVS, from the canonical and the mutated proteins. */
function codingChange(C: string, M: string, mut: Isoform, al: Allele, tx: TxModel, firstAa: number, lastAa0: number): { term: string; hgvsp: string } {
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
  if (mut.stopIndex != null && M.length < C.length && C.length - M.length !== -net / 3 && C.slice(0, p) === M.slice(0, p)) {
    // a substitution: nonsense. An indel bringing a stop: the residues it replaces (those of the codons it touches)
    // or stands between, then what is read up to the stop (HGVS: p.(Lys2_Cys3insTer), p.(Ser4_Gln5delinsTer))
    // (several bases changing a residue then bringing a stop, c.66_67delinsTT: p.(Leu22_Glu23delinsPheTer), as an indel's)
    const at = (i: number) => `${aa3(C[i])}${i + 1}`, read = aaRun(M.slice(p));
    if ((al.kind === 'snv' || al.kind === 'mnv') && p === M.length) return { term: 'stop_gained', hgvsp: `p.(${at(p)}*)` };
    if (al.kind === 'ins') return { term: 'stop_gained', hgvsp: p > 0 ? `p.(${at(p - 1)}_${at(p)}ins${read}Ter)` : `p.(${at(p)}*)` };
    else {
      const lastAa = Math.min(C.length - 1, Math.max(p, lastAa0));
      return { term: 'stop_gained', hgvsp: lastAa > p || read ? `p.(${at(p)}${lastAa > p ? `_${at(lastAa)}` : ''}delins${read}Ter)` : `p.(${at(p)}*)` };
    }
  }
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

/**
 * A single-base substitution inside the coding sequence, read from the canonical mRNA alone (its codon with the base
 * changed): most alleles of a VCF, and no transcript to build. null for the start and stop codons, and whenever the
 * base is not where the canonical isoform says (those go the long way).
 */
function snvChange(al: Allele, tx: TxModel, canon: Isoform): { term: string; hgvsp: string } | null {
  if (canon.cdsStart == null || canon.stopIndex == null) return null;
  const plus = tx.strand > 0;
  const bi = canon.blocks.findIndex(b => al.pos0 >= b.start && al.pos0 < b.end);
  if (bi < 0) return null;
  const b = canon.blocks[bi], m = canon.blockStart[bi] + (plus ? al.pos0 - b.start : b.end - 1 - al.pos0);
  const k = m - canon.cdsStart;
  if (k < 3 || m >= canon.stopIndex) return null;
  const refBase = plus ? al.ref : COMP[al.ref], altBase = plus ? al.alt : COMP[al.alt];
  if (canon.mrna[m] !== refBase || !altBase) return null;
  const c0 = canon.cdsStart + k - (k % 3), codon = canon.mrna.slice(c0, c0 + 3), n = Math.floor(k / 3);
  const was = canon.protein[n], now = translateCodon(codon.slice(0, k % 3) + altBase + codon.slice(k % 3 + 1), tx.translTable);
  if (!was || translateCodon(codon, tx.translTable) !== was) return null;
  if (now === was) return { term: 'synonymous_variant', hgvsp: `p.(${aa3(was)}${n + 1}=)` };
  if (now === '*') return { term: 'stop_gained', hgvsp: `p.(${aa3(was)}${n + 1}*)` };
  return { term: 'missense_variant', hgvsp: `p.(${aa3(was)}${n + 1}${aa3(now)})` };
}

export interface ComputedConsequence extends TxConsequence {
  /** the protein position it is drawn at on the protein (1-based): a non-coding allele at its exon join, UTR at the ends */
  aa: number | null;
}

/**
 * The consequence of an allele on a transcript. With the transcript's sequence (`ts`) the coding change is read from
 * the two proteins; without it, an indel is still in frame or not, a substitution only "coding".
 */
export function computeConsequence(given: Allele, givenSpan: [number, number], tx: TxModel, ts: TxSeq | null): ComputedConsequence {
  const base = { transcript: tx.transcriptId, gene: tx.geneName, source: 'computed' as const };
  // a deletion or an insertion in a repeat is one event wherever the VCF anchors it: it is read at its most 3′ position
  // on the transcript (the HGVS 3′ rule), so that its c. name, its p. name and its consequence say the same thing
  // an insertion at an exon's edge read inside the exon (intoExon): its name stays that of the allele at its 3′ position
  const named = ts ? shift3prime(given, tx, ts.seqAt) : given, al = ts ? intoExon(named, tx, ts.seqAt) : given;
  const [s, e]: [number, number] = al === given ? givenSpan : [al.pos0, al.pos0 + al.ref.length];
  const protLen = ts ? ts.canonical.protein.length : tx.cdsStart != null && tx.cdsEnd != null ? Math.round(tx.exons.reduce((t, x) => t + Math.max(0, Math.min(x.end, tx.cdsEnd!) - Math.max(x.start, tx.cdsStart!)), 0) / 3) - 1 : 0;
  if (e <= tx.start - 5000 || s >= tx.end + 5000) return { ...base, terms: ['intergenic_variant'], cat: 'other', aa: null };
  const sv = svEvent(given, givenSpan);
  if (sv) return { ...base, ...svConsequence(sv, tx, protLen) };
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
    const whole = ins || tx.exons.some(x => s >= x.start && e <= x.end);
    const fast = ts && al.kind === 'snv' ? snvChange(al, tx, ts.canonical) : null;
    if (!whole) {
      // a deletion across an exon's edge takes its splice site with it: the protein is not predictable from the sequence
      terms.push('coding_sequence_variant'); hgvsp = 'p.?';
    } else if (fast) { terms.push(fast.term); hgvsp = fast.hgvsp; }
    else if (ts && ts.canonical.protein) {
      const mut = buildIsoform(exonBlocks(tx), tx, withAllele(ts.seqAt, al));
      // the last residue the allele touches (0-based), from its other end on the transcript
      const lastAa0 = aaOfLabel(cdnaPosition(tx.strand > 0 ? Math.max(s, e - 1) : s, tx).bare, Math.max(1, protLen)) - 1;
      const ch = codingChange(ts.canonical.protein, mut.protein, mut, al, tx, firstAa, lastAa0);
      terms.push(ch.term); hgvsp = ch.hgvsp;
    } else terms.push(net % 3 !== 0 ? 'frameshift_variant' : net < 0 ? 'inframe_deletion' : net > 0 ? 'inframe_insertion' : 'coding_sequence_variant');
  } else if (exonic) terms.push(cpos.kind === 'utr3' ? '3_prime_UTR_variant' : '5_prime_UTR_variant');
  else if (!terms.some(t => t === 'splice_donor_variant' || t === 'splice_acceptor_variant')) terms.push('intron_variant');
  const worst = worstTerm(terms);
  return { ...base, terms: [worst, ...terms.filter(t => t !== worst)], cat: catOfTerm(worst), hgvsc: hgvsC(named, tx, ts?.seqAt), hgvsp, where: whereOf(tx, s),
    aa: tx.cdsStart != null ? aaOfLabel(cpos.bare, Math.max(1, protLen)) : null };
}

/**
 * A symbolic structural allele (<DEL>, <DUP>, <INV>, <INS>) on a transcript, from the bases it changes (svEvent), in
 * Ensembl VEP's terms for structural variants: a deletion of the whole transcript is transcript_ablation (loss of
 * function), a duplication of it transcript_amplification; one over exons feature_truncation (deletion, inversion) or
 * feature_elongation (duplication, insertion), the exons named. A deletion is also read for the protein: the start or
 * the stop codon deleted (start_lost, stop_lost), else whole coding exons removed between two introns, in frame or not
 * (the exon lengths: the breakpoints' exact bases do not matter there); a breakpoint inside an exon leaves the protein
 * unpredicted.
 */
function svConsequence(sv: { kind: 'DEL' | 'DUP' | 'INV' | 'INS'; start: number; end: number }, tx: TxModel, protLen: number): Omit<ComputedConsequence, 'transcript' | 'gene' | 'source'> {
  const { kind, start: a, end: b } = sv, n = tx.exons.length, coding = tx.cdsStart != null && tx.cdsEnd != null;
  if (b <= tx.start || a >= tx.end) {
    const down = (a >= tx.end) === (tx.strand > 0);
    return { terms: [down ? 'downstream_gene_variant' : 'upstream_gene_variant'], cat: 'other', aa: coding ? (down ? protLen : 1) : null };
  }
  const point = kind === 'INS';
  // an insertion between two bases of an exon (at its edge it is outside: intronic or flanking)
  const hit = tx.exons.filter(x => (point ? a > x.start && a < x.end : ov(a, b, x.start, x.end)));
  const whole = point ? [] : hit.filter(x => x.start >= a && x.end <= b), cut = hit.filter(x => !whole.includes(x));
  const ranks = (xs: typeof hit) => { const r = xs.map(x => x.rank).sort((p, q) => p - q); return !r.length ? '' : r.length === 1 ? `exon ${r[0]}/${n}` : r[r.length - 1] - r[0] === r.length - 1 ? `exons ${r[0]}–${r[r.length - 1]}/${n}` : `exons ${r.join(', ')}/${n}`; };
  const verb = kind === 'DEL' ? 'deleted' : kind === 'DUP' ? 'duplicated' : kind === 'INV' ? 'inverted' : 'inserted';
  // the first residue the change reaches, in the transcript's direction (drawn there on the protein)
  const aaAt = (): number | null => {
    if (!coding) return null;
    const cs = tx.cdsStart!, ce = tx.cdsEnd!;
    const parts = tx.exons.map(x => [Math.max(x.start, cs, a), Math.min(x.end, ce, point ? a + 1 : b)] as const).filter(([p, q]) => p < q);
    // none coding: the codon next to it (an intron between coding exons: that of the nearest coding base, as for a
    // small allele there; before or after the coding sequence: the first or the last residue)
    if (!parts.length) return aaOfLabel(cdnaPosition(tx.strand > 0 || point ? a : b - 1, tx).bare, Math.max(1, protLen));
    const g = tx.strand > 0 ? Math.min(...parts.map(p => p[0])) : Math.max(...parts.map(p => p[1])) - 1;
    return aaOfLabel(cdnaPosition(g, tx).bare, Math.max(1, protLen));
  };
  if (!point && a <= tx.start && b >= tx.end) {
    const all = `the whole transcript (${n} exon${n === 1 ? '' : 's'}) ${verb}`;
    if (kind === 'DEL') return { terms: ['transcript_ablation'], cat: 'stop', where: all, aa: coding ? 1 : null };
    if (kind === 'DUP') return { terms: ['transcript_amplification'], cat: 'other', where: all, aa: coding ? 1 : null };
    return { terms: [coding ? 'coding_transcript_variant' : 'non_coding_transcript_variant'], cat: 'other', where: all, aa: coding ? 1 : null };
  }
  if (!hit.length) {
    // in an intron, or past one end of the transcript with the other inside an intron
    const inside = tx.exons.some(x => x.end <= a) && tx.exons.some(x => x.start >= b);
    return { terms: [inside ? 'intron_variant' : tx.strand > 0 === a < tx.start ? 'upstream_gene_variant' : 'downstream_gene_variant'], cat: inside ? 'intron' : 'other', where: whereOf(tx, a), aa: aaAt() };
  }
  const where = point ? `inserted into ${ranks(cut)}` : [whole.length ? `${ranks(whole)} ${verb}` : '', cut.length ? `${ranks(cut)} cut (a breakpoint in it)` : ''].filter(Boolean).join(' · ');
  if (kind === 'DUP' || kind === 'INS') return { terms: ['feature_elongation'], cat: 'other', where, aa: aaAt() };
  if (kind === 'INV') return { terms: ['feature_truncation'], cat: 'other', where, aa: aaAt() };
  // a deletion: the protein, where its exons say it
  const terms = ['feature_truncation'];
  let cat: ConsCat = 'other';
  if (coding) {
    const cs = tx.cdsStart!, ce = tx.cdsEnd!;
    const startCodon: [number, number] = tx.strand > 0 ? [cs, cs + 3] : [ce - 3, ce], stopCodon: [number, number] = tx.strand > 0 ? [ce - 3, ce] : [cs, cs + 3];
    if (ov(a, b, ...startCodon)) { terms.push('start_lost'); cat = 'stop'; }
    else if (ov(a, b, ...stopCodon)) { terms.push('stop_lost'); cat = 'stop'; }
    else if (!cut.length) {
      const lost = whole.reduce((t, x) => t + Math.max(0, Math.min(x.end, ce) - Math.max(x.start, cs)), 0);
      if (lost % 3) { terms.push('frameshift_variant'); cat = 'frameshift'; } else if (lost) { terms.push('inframe_deletion'); cat = 'inframe'; }
    } else {
      // an exon cut: what of it is deleted (its bases in [a, b)) is coding, or only UTR
      const gone = hit.map(x => [Math.max(x.start, a), Math.min(x.end, b)] as const);
      if (gone.some(([p, q]) => ov(p, q, cs, ce))) terms.push('coding_sequence_variant');
      else {
        if (gone.some(([p]) => p < cs)) terms.push(tx.strand > 0 ? '5_prime_UTR_variant' : '3_prime_UTR_variant');
        if (gone.some(([, q]) => q > ce)) terms.push(tx.strand > 0 ? '3_prime_UTR_variant' : '5_prime_UTR_variant');
      }
    }
  }
  const worst = worstTerm(terms);
  return { terms: [worst, ...terms.filter(t => t !== worst)], cat, where, aa: aaAt() };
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
 * allele's premature stop read from the sequence, then the 50-nt rule (51–55 nt borderline), the last exon, start-proximal stops); a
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
  const aberrant = buildIsoform(canonBlocks, tx, withAllele(ts.seqAt, intoExon(shift3prime(al, tx, ts.seqAt), tx, ts.seqAt)));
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
