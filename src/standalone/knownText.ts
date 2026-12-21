/**
 * A variant typed by its name, made a known variant: a transcript HGVS name (NM_024298.5:c.-101C>T) is mapped to the
 * genome first (its RefSeq model, else Ensembl); a genomic HGVS name (NC_000017.11:g.…, chr17:g.…), a locus or a
 * VCF-like line is placed on the genome, its VCF allele read from the reference and named by the 3′ rule; either way
 * the variant gets its gene and, on that gene's transcript (MANE Select where there is one), its c. name. Shared by
 * the page's Known variants box and the phone app.
 */
import type { SashimiDataSource } from '../components/sashimi/datasource';
import type { KnownVariant } from '../components/sashimi/types';
import { toTxModel } from '../components/sashimi/geometry';
import { isHumanBuild, type Assembly, type GenomeBuild } from './ensembl';
import { cdnaOfAllele, isTranscriptHgvs, otherBuild, placeAllele, resolveGenomic, resolveTranscriptHgvs } from './variantResolve';
import { variantOfInterest } from './link';
import type { SessionFile } from './session';

export interface KnownContext {
  ds: SashimiDataSource;
  build: Assembly;
  /** a new id for a variant */
  nextId: () => string;
}

const refAtOf = (ds: SashimiDataSource) => (chrom: string, start: number, end: number) => ds.getReference(chrom, start, end).catch(() => null);
const humanOf = (build: Assembly): GenomeBuild | null => (isHumanBuild(build) ? build as GenomeBuild : null);

/**
 * The c. name of a known variant with a VCF allele, on `gene`'s transcript (MANE Select where there is one): the
 * transcript's model from the gene models, the allele named by the 3′ rule with the reference around it (cdnaOfAllele).
 * Nothing when the gene has no model here or the allele is not on it.
 */
async function cdnaOfKnown(ds: SashimiDataSource, v: KnownVariant, gene: string): Promise<{ cdna?: string }> {
  if (!v.vcf) return {};
  try {
    const td = await ds.getTranscript(gene);
    if (!td || td.chrom.replace(/^chr/i, '') !== v.chrom.replace(/^chr/i, '')) return {};
    const c = await cdnaOfAllele(toTxModel(td), v.chrom, v.vcf, refAtOf(ds));
    return c ? { cdna: c } : {};
  } catch { return {}; }
}

/**
 * A known variant naming its bases drawn where a normalised VCF, ClinVar and gnomAD put the same allele: left-aligned
 * on the genome (placeAllele), its VCF allele so written and its genomic name by the 3′ rule; a genomic HGVS name
 * (`text`) gets its VCF allele from the reference first (human builds). Without the reference, as it is. Then its
 * gene(s) and, a genomic name, its c. name on the gene's transcript. An error when the bases it names are not the
 * reference's (checkRef), or a genomic name of the other build (the resolver's).
 */
export async function alignKnown(ctx: KnownContext, v0: KnownVariant, text = v0.hgvsg ?? v0.text): Promise<KnownVariant | { error: string }> {
  // a warning of an earlier check is not carried over: this one gives its own
  let { warning: _warning, ...v }: KnownVariant = v0;
  const hb = humanOf(ctx.build), refAt = refAtOf(ctx.ds);
  // a genomic name of the other build (its NC_ version) is not placed at the same number on this one; of this build, no warning
  if (v.build && hb && v.build !== hb) return { error: otherBuild(text, v.build, hb) };
  if (v.build && v.build === hb) v = { ...v, build: null };
  const r = v.vcf ? await placeAllele(hb, v.chrom, v.vcf, refAt).then(p => ('error' in p ? p : { chrom: v.chrom, ...p })) : hb && /g\./i.test(text) ? await resolveGenomic(text, hb, refAt) : null;
  if (r && 'error' in r) return { error: r.error.startsWith(text.trim()) ? r.error : `${text.trim()}: ${r.error}` };
  const placed = r && r.vcf ? { ...v, start: r.start, end: r.end, vcf: r.vcf, ...(r.hgvsg ? { hgvsg: r.hgvsg } : {}) } : v;
  // its gene(s), for the list of variants of interest (a transcript HGVS name already says it); none offline
  if (placed.gene || !placed.chrom) return placed;
  const names = [...new Set((await ctx.ds.getRegionGenes(placed.chrom, placed.start + 1, Math.max(placed.start + 1, placed.end)).catch(() => [])).map(g => g.gene_name).filter(Boolean))];
  if (!names.length) return placed;
  const withGene = { ...placed, gene: names.length > 3 ? `${names.slice(0, 3).join(', ')} +${names.length - 3}` : names.join(', ') };
  // a genomic name is also named on its gene's transcript (MANE Select, else the gene's chosen model), as a c. name typed
  return withGene.cdna ? withGene : { ...withGene, ...(await cdnaOfKnown(ctx.ds, withGene, names[0])) };
}

/** A typed variant made a known variant, or what is wrong with the text. */
export async function knownOfText(ctx: KnownContext, text: string, label: string): Promise<KnownVariant | { error: string }> {
  const id = ctx.nextId(), hb = humanOf(ctx.build);
  if (isTranscriptHgvs(text)) {
    if (!hb) return { error: 'a transcript HGVS name is mapped on GRCh38 or GRCh37 only: give its genomic position on this genome' };
    const r = await resolveTranscriptHgvs(text, hb, refAtOf(ctx.ds));
    if ('error' in r) return r;
    // the name as HGVS writes it (the resolver's: 3′ rule, dup, no bases after del or dup); the text typed is kept
    const c = (r.cdna ?? '').replace(/(del|dup)[ACGTN]+$/i, '$1'), cdna = `${r.transcript ?? ''}:${c}`;
    return { id, kind: r.kind, chrom: r.chrom, start: r.start, end: r.end, label: label.trim() || `${r.gene ? `${r.gene} ` : ''}${c}`, gene: r.gene, cdna,
      text, source: 'indication', build: null, ...(r.vcf ? { vcf: r.vcf } : {}), ...(r.hgvsg ? { hgvsg: r.hgvsg } : {}) };
  }
  const v = variantOfInterest(text, label, id);
  if (!v) return { error: `"${text}" is not a locus (chr17:43,094,464 or chr17:43,094,464-43,094,470), an HGVS name (chr19:g.54189435G>A, NC_000019.10:g.54189435G>A, NM_024298.5:c.-101C>T) or a VCF-like line (19-54189435-G-A)` };
  const placed = await alignKnown(ctx, v, text);
  if ('error' in placed) return placed;
  // no label given: the gene and the c. name, as for a variant typed by its transcript name
  const c = placed.cdna?.replace(/^[^:]*:/, '');
  return !label.trim() && c && placed.gene && !placed.gene.includes(',') ? { ...placed, label: `${placed.gene} ${c}` } : placed;
}

/**
 * A known variant of a session file as it was saved: from its genomic name (else the text typed) and its VCF allele;
 * a variant typed on a transcript keeps the text typed and its c. name as saved (as HGVS writes it), else the one typed.
 * Placed again on the reference afterwards (alignKnown).
 */
export function knownOfSaved(k: NonNullable<SessionFile['knownVariants']>[number], id: string): KnownVariant | null {
  const v0 = variantOfInterest(k.hgvsg ?? k.text, k.label, id);
  const v = v0 && k.vcf ? { ...v0, vcf: k.vcf } : v0;
  if (!v || !k.hgvsg) return v;
  const tx = /^\s*([A-Z]{2}_?\d+(?:\.\d+)?)(?:\s*\(([^)]*)\))?\s*:\s*([cn]\.\S+)/i.exec(k.text);
  return { ...v, text: k.text, hgvsg: k.hgvsg, label: k.label || v.label,
    ...(k.cdna ? { cdna: k.cdna, gene: k.gene ?? (tx?.[2] || undefined) } : tx ? { cdna: `${tx[1]}:${tx[3]}`, gene: tx[2] || undefined } : {}) };
}
