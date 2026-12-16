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
import { alleleOf, type VcfRecord } from '../components/sashimi/vcfModel';
import { hgvsC } from '../components/sashimi/vcfConsequence';
import { isHumanBuild, type Assembly, type GenomeBuild } from './ensembl';
import { isTranscriptHgvs, placeAllele, resolveGenomic, resolveTranscriptHgvs } from './variantResolve';
import { variantOfInterest } from './link';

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
 * transcript's model from the gene models, the allele named by the 3′ rule with the reference around it. Nothing
 * when the gene has no model here or the allele is not on it.
 */
async function cdnaOfKnown(ds: SashimiDataSource, v: KnownVariant, gene: string): Promise<{ cdna?: string }> {
  if (!v.vcf) return {};
  try {
    const td = await ds.getTranscript(gene);
    if (!td || td.chrom.replace(/^chr/i, '') !== v.chrom.replace(/^chr/i, '')) return {};
    const tx = toTxModel(td);
    const al = alleleOf({ pos: v.vcf.pos, ref: v.vcf.ref, alts: [v.vcf.alt] } as VcfRecord, 1);
    // the reference around the allele, for its most 3′ position in a repeat
    const lo = Math.max(0, v.vcf.pos - 1 - 300), hi = v.vcf.pos - 1 + v.vcf.ref.length + 300;
    const seq = await ds.getReference(v.chrom, lo, hi).catch(() => null);
    const seqAt = seq ? (a: number, b: number) => seq.slice(Math.max(0, a - lo), Math.max(0, b - lo)) : undefined;
    const c = hgvsC(al, tx, seqAt);
    return c ? { cdna: c } : {};
  } catch { return {}; }
}

/**
 * A known variant naming its bases drawn where a normalised VCF, ClinVar and gnomAD put the same allele: left-aligned
 * on the genome (placeAllele), its VCF allele so written and its genomic name by the 3′ rule; a genomic HGVS name
 * (`text`) gets its VCF allele from the reference first (human builds). Without the reference, as it is. Then its
 * gene(s) and, a genomic name, its c. name on the gene's transcript.
 */
export async function alignKnown(ctx: KnownContext, v: KnownVariant, text = v.hgvsg ?? v.text): Promise<KnownVariant> {
  const hb = humanOf(ctx.build), refAt = refAtOf(ctx.ds);
  const r = v.vcf ? { chrom: v.chrom, ...(await placeAllele(hb, v.chrom, v.vcf, refAt)) } : hb && /g\./i.test(text) ? await resolveGenomic(text, hb, refAt) : null;
  const placed = r && !('error' in r) && r.vcf ? { ...v, start: r.start, end: r.end, vcf: r.vcf, ...(r.hgvsg ? { hgvsg: r.hgvsg } : {}) } : v;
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
    // HGVS names a deletion or a duplication without its bases (c.5266dupC: c.5266dup), as the names computed here
    const c = (r.cdna ?? '').replace(/(del|dup)[ACGTN]+$/i, '$1'), cdna = `${r.transcript ?? ''}:${c}`;
    return { id, kind: r.kind, chrom: r.chrom, start: r.start, end: r.end, label: label.trim() || `${r.gene ? `${r.gene} ` : ''}${c}`, gene: r.gene, cdna,
      text, source: 'indication', build: null, ...(r.vcf ? { vcf: r.vcf } : {}), ...(r.hgvsg ? { hgvsg: r.hgvsg } : {}) };
  }
  const v = variantOfInterest(text, label, id);
  if (!v) return { error: `"${text}" is not a locus (chr17:43,094,464 or chr17:43,094,464-43,094,470), an HGVS name (chr19:g.54189435G>A, NC_000019.10:g.54189435G>A, NM_024298.5:c.-101C>T) or a VCF-like line (19-54189435-G-A)` };
  const placed = await alignKnown(ctx, v, text);
  // no label given: the gene and the c. name, as for a variant typed by its transcript name
  const c = placed.cdna?.replace(/^[^:]*:/, '');
  return !label.trim() && c && placed.gene && !placed.gene.includes(',') ? { ...placed, label: `${placed.gene} ${c}` } : placed;
}
