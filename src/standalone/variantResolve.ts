/**
 * A variant typed by its HGVS name, turned into what the viewer draws and what SpliceAI-lookup asks: its chromosome
 * and span, its VCF-style position, REF and ALT (as a normalised VCF writes them: an indel left-aligned, anchored on the base before), and
 * its genomic name (NC_…:g.).
 *  - genomic (NC_000019.10:g.54189435G>A, chr19:g.…, g.… with a chromosome): the REF and ALT from the description and
 *    the reference;
 *  - on a transcript (NM_024298.5:c.-101C>T, NM_…(GENE):c.…, NR_…:n.…): the RefSeq model of that very accession and
 *    version (UCSC) maps the c. positions to the genome (cdnaGenomicRange); the reference gives the bases, and the REF
 *    base the description names is checked against it (on the transcript's strand). When UCSC does not have that
 *    version, or for a notation this does not read (inv, a repeat count, …), Ensembl's Variant Recoder maps it
 *    (rest.ensembl.org, grch37.rest.ensembl.org: Ensembl's own mapping of RefSeq transcripts; slower).
 */
import { cdnaGenomicRange, parseCdna, toTxModel, type TxModel } from '../components/sashimi/geometry';
import { buildOfNc, kindOfVcfAllele, ncAccession, parseHgvsGenomic } from '../components/sashimi/knownVariants';
import type { KnownVariant } from '../components/sashimi/types';
import { hgvsG, rc, shift3prime } from '../components/sashimi/vcfConsequence';
import { alleleOf, parseVcfRecord, type Allele } from '../components/sashimi/vcfModel';
import { getRefseqTranscript } from './ucsc';
import type { GenomeBuild } from './ensembl';

export type RefAt = (chrom: string, start: number, end: number) => Promise<string | null>;
export interface VcfAllele { pos: number; ref: string; alt: string }
export interface Resolved {
  chrom: string; start: number; end: number;
  kind: KnownVariant['kind'];
  vcf: VcfAllele | null;
  hgvsg: string | null;
  /** how it was mapped, for the note */
  via: 'genomic' | 'refseq' | 'ensembl';
  gene?: string; transcript?: string; cdna?: string;
}

const TX_HGVS = /^\s*((?:NM|NR|XM|XR)_\d+(?:\.\d+)?)(?:\s*\(([^)]*)\))?\s*:\s*([cn]\.\S+)\s*$/i;
const ENST_HGVS = /^\s*(ENST\d+(?:\.\d+)?)(?:\s*\(([^)]*)\))?\s*:\s*([cn]\.\S+)\s*$/i;

/** Whether the text is a transcript HGVS name (NM_/NR_/ENST… : c./n.…). */
export const isTranscriptHgvs = (t: string) => TX_HGVS.test(t) || ENST_HGVS.test(t);

/**
 * The VCF allele of a change over the genomic span [lo, hi) (0-based, + strand): `op` is the description's operation
 * read on the + strand (bases already turned to the + strand): sub (REF>ALT), del, dup, ins SEQ, delins SEQ.
 */
async function vcfOf(chrom: string, lo: number, hi: number, op: { type: 'sub' | 'del' | 'dup' | 'ins' | 'delins'; ref?: string; seq?: string }, refAt: RefAt, minus = false): Promise<VcfAllele | { error: string }> {
  const span = await refAt(chrom, Math.max(0, lo - 1), hi + 1);
  if (!span || span.length < hi - lo + 2) return { error: 'the reference could not be read there' };
  const S = span.toUpperCase(), before = S[0], here = S.slice(1, 1 + hi - lo);
  if (op.type === 'sub') {
    if (op.ref && op.ref !== here) return { error: minus ? `the transcript's base there is ${rc(here)}, not ${rc(op.ref)} (another transcript version, or the other build?)` : `the reference there is ${here}, not ${op.ref} (the other build?)` };
    return { pos: lo + 1, ref: here, alt: op.seq! };
  }
  if (op.type === 'del') return { pos: lo, ref: before + here, alt: before };
  if (op.type === 'dup') return { pos: hi, ref: here[here.length - 1], alt: here[here.length - 1] + here };
  // an insertion between two adjacent bases, given as [lo, lo + 1): after the first
  if (op.type === 'ins') return { pos: lo + 1, ref: here, alt: here + op.seq! };
  return { pos: lo + 1, ref: here, alt: op.seq! };
}

/** The operation of a c./g. description's tail, on the + strand when `minus` (its bases complemented). */
function opOf(tail: string, minus: boolean): { type: 'sub' | 'del' | 'dup' | 'ins' | 'delins'; ref?: string; seq?: string } | null {
  const t = tail.toUpperCase();
  const flip = (s: string) => (minus ? rc(s) : s);
  let m: RegExpMatchArray | null;
  if ((m = t.match(/^([ACGT])>([ACGT])$/))) return { type: 'sub', ref: flip(m[1]), seq: flip(m[2]) };
  if ((m = t.match(/^DELINS([ACGT]+)$/))) return { type: 'delins', seq: flip(m[1]) };
  if (/^DEL[ACGT]*$/.test(t)) return { type: 'del' };
  if (/^DUP[ACGT]*$/.test(t)) return { type: 'dup' };
  if ((m = t.match(/^INS([ACGT]+)$/))) return { type: 'ins', seq: flip(m[1]) };
  return null;
}

/**
 * The span a trimmed allele is drawn over [start, end), as ClinVar's track draws its own (UCSC clinvarMain: the bases a
 * deletion, substitution or delins changes; for an insertion the two bases around its point).
 */
export function alleleDrawSpan(al: Allele): [number, number] {
  return al.ref.length ? [al.pos0, al.pos0 + al.ref.length] : [Math.max(0, al.pos0 - 1), al.pos0 + 1];
}

/**
 * A VCF allele left-aligned and anchored as VCF normalisation writes it (vt normalize, bcftools norm: Tan A et al.,
 * Bioinformatics 2015;31:2202-4): a deletion or an insertion moved to its leftmost position on the genome, with the base
 * before it as anchor. ClinVar's alleles, gnomAD's and those of a normalised VCF are written so. Other alleles, or
 * without the reference there, as given.
 */
function leftAligned(al: Allele, seqAt: ((x: number, y: number) => string) | null, v: VcfAllele): { al: Allele; vcf: VcfAllele } {
  if (!seqAt || (al.kind !== 'del' && al.kind !== 'ins')) return { al, vcf: v };
  const l = shift3prime(al, { strand: -1 } as TxModel, seqAt), anchor = l.pos0 >= 1 ? seqAt(l.pos0 - 1, l.pos0).toUpperCase() : '';
  if (!/^[ACGT]$/.test(anchor)) return { al, vcf: v };
  return { al: l, vcf: l.kind === 'del' ? { pos: l.pos0, ref: anchor + l.ref, alt: anchor } : { pos: l.pos0, ref: anchor, alt: anchor + l.alt } };
}

/**
 * Where a VCF allele is drawn, and its names: left-aligned on the genome (leftAligned), where ClinVar's track, gnomAD and
 * a normalised VCF put the same allele, so that a known variant and ClinVar's or a sample's call of it stand on the same
 * bases whichever way it was typed (a c. name puts an indel in a repeat at the transcript's 3′ end, a g. name at the
 * genome's 3′ end, the variant editor where it was drawn); its genomic name by the 3′ rule (hgvsG), as HGVS writes it.
 * `build` null (a genome no human build names): the chromosome's own name in place of its NC_ accession.
 */
export async function placeAllele(build: GenomeBuild | null, chrom: string, v: VcfAllele, refAt: RefAt): Promise<{ hgvsg: string | null; start: number; end: number; kind: KnownVariant['kind']; vcf: VcfAllele }> {
  const rec = parseVcfRecord(`${chrom}\t${v.pos}\t.\t${v.ref}\t${v.alt}\t.\t.\t.`);
  const kind = kindOfVcfAllele(v.ref, v.alt);
  if (!rec) { const start = v.pos - 1; return { hgvsg: null, start, end: start + Math.max(1, v.ref.length), kind, vcf: v }; }
  const al0 = alleleOf(rec, 1), PAD = 450 + Math.max(al0.ref.length, al0.alt.length);
  const w0 = Math.max(0, al0.pos0 - PAD), win = ((await refAt(chrom, w0, al0.pos0 + al0.ref.length + PAD).catch(() => null)) ?? '').toUpperCase();
  const seqAt = win ? (x: number, y: number) => { let t = ''; for (let p = x; p < y; p++) t += win[p - w0] ?? 'N'; return t; } : null;
  const { al, vcf } = leftAligned(al0, seqAt, v);
  const hgvsg = hgvsG(al, (build && ncAccession(build, chrom)) || chrom, seqAt ?? undefined) ?? null;
  const [start, end] = alleleDrawSpan(al);
  return { hgvsg, start, end: Math.max(start + 1, end), kind, vcf };
}

/** A genomic HGVS name: its span and kind (parseHgvsGenomic), and its VCF allele from the reference. */
export async function resolveGenomic(text: string, build: GenomeBuild, refAt: RefAt): Promise<Resolved | { error: string }> {
  const g = parseHgvsGenomic(text);
  if (!g || !g.chrom) return { error: 'not a genomic HGVS name with its chromosome' };
  if (g.build && g.build !== build) return { error: `${text} is on ${g.build}, the page is on ${build}` };
  const desc = /g\.([^\s;,]+)/i.exec(text)?.[1] ?? '';
  const tail = desc.replace(/^[\d_()?]+/, '');
  const op = opOf(tail, false);
  let vcf: VcfAllele | null = null;
  if (op) {
    const r = await vcfOf(g.chrom, g.start, op.type === 'ins' ? g.start + 1 : g.end, op, refAt);
    if ('error' in r) return r;
    vcf = r;
  }
  if (!vcf) return { chrom: g.chrom, start: g.start, end: g.end, kind: g.kind, vcf, hgvsg: null, via: 'genomic' };
  return { chrom: g.chrom, ...(await placeAllele(build, g.chrom, vcf, refAt)), via: 'genomic' };
}

const ENSEMBL = (build: GenomeBuild) => (build === 'GRCh38' ? 'https://rest.ensembl.org' : 'https://grch37.rest.ensembl.org');

/** Ensembl's Variant Recoder: the genomic name (NC_ of the build) of a transcript HGVS name. */
async function recoder(text: string, build: GenomeBuild): Promise<string | { error: string }> {
  const ctl = new AbortController(), timer = setTimeout(() => ctl.abort(), 60000);
  try {
    const res = await fetch(`${ENSEMBL(build)}/variant_recoder/human/${encodeURIComponent(text.trim())}?content-type=application/json;fields=hgvsg`, { signal: ctl.signal });
    const body = await res.json().catch(() => null);
    if (!res.ok || !Array.isArray(body)) return { error: `Ensembl: ${body?.error ?? `HTTP ${res.status}`}` };
    for (const e of body) for (const v of Object.values(e ?? {}) as any[]) {
      const hit = (v?.hgvsg ?? []).find((h: string) => { const acc = h.split(':')[0]; return /^NC_/.test(acc) && buildOfNc(acc) === build; });
      if (hit) return hit;
    }
    return { error: 'Ensembl gives no genomic position on this build' };
  } catch (e: any) {
    return { error: e?.name === 'AbortError' ? 'Ensembl did not answer within a minute' : 'Ensembl unreachable: network down or blocked' };
  } finally { clearTimeout(timer); }
}

/**
 * A transcript HGVS name (NM_024298.5:c.-101C>T): mapped on the RefSeq model of its accession and version, else by
 * Ensembl's Variant Recoder; its genomic name, span and VCF allele.
 */
export async function resolveTranscriptHgvs(text: string, build: GenomeBuild, refAt: RefAt): Promise<Resolved | { error: string }> {
  const m = TX_HGVS.exec(text) ?? ENST_HGVS.exec(text);
  if (!m) return { error: 'not a transcript HGVS name' };
  const [, acc, geneInBrackets, cpart] = m;
  const notes: string[] = [];
  if (/^N[MR]_|^X[MR]_/i.test(acc)) {
    const q = parseCdna(cpart);
    const tail = cpart.replace(/^[cn]\./i, '').replace(/^[-*]?\d+(?:[+-]\d+)?(?:_[-*]?\d+(?:[+-]\d+)?)?/, '');
    let td = null;
    try { td = await getRefseqTranscript(build, acc); } catch (e: any) { notes.push(`UCSC: ${e?.message || e}`); }
    if (td && q) {
      const tx: TxModel = toTxModel(td);
      const span = cdnaGenomicRange(q, tx);
      const op = opOf(tail, tx.strand < 0);
      if ('error' in span) notes.push(span.error);
      else if (op) {
        const v = await vcfOf(tx.chrom, span.start, op.type === 'ins' ? span.start + 1 : span.end, op, refAt, tx.strand < 0);
        if ('error' in v) return { error: `${text}: ${v.error}` };
        return { chrom: tx.chrom, ...(await placeAllele(build, tx.chrom, v, refAt)), via: 'refseq', gene: td.gene_name || geneInBrackets, transcript: td.transcript_id, cdna: cpart };
      }
    } else if (!td) notes.push(`${acc} is not among UCSC's RefSeq models on ${build}`);
  }
  // Ensembl's mapping
  const g = await recoder(text, build);
  if (typeof g !== 'string') return { error: `${text}: ${[...notes, g.error].join('; ')}` };
  const r = await resolveGenomic(g, build, refAt);
  if ('error' in r) return { error: `${text} → ${g}: ${r.error}` };
  return { ...r, via: 'ensembl', hgvsg: r.hgvsg ?? g, gene: geneInBrackets || undefined, transcript: acc, cdna: cpart };
}
