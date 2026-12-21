/**
 * The class of a ClinVar variant (loss of function, missense, in frame, other) and, for a loss of function, its NMD
 * call, decided on the transcript shown. UCSC's ClinVar track keeps one molecular consequence per variant, which can be
 * another transcript's (BRCA1 c.5449G>T p.Glu1817Ter is "missense variant" there: NM_007299.4's p.Arg688Ile), so:
 *
 * - a variant naming its allele (ClinVar's VCF allele), on the gene shown, with the transcript's sequence read: the
 *   consequence computed on that transcript (computeConsequence, the engine of the VCF tracks and the variant panel);
 * - else ClinVar's own words: its p. name (its title's, on ClinVar's preferred transcript), then its molecular
 *   consequence (clinvarEffectWhy).
 *
 * The NMD call is predictNmd's (nmd.ts, the 50-nt rule with its 51–55-nt borderline band), fed with the consequence
 * computed on the transcript when there is one: start lost only when the variant hits codon 1 there.
 */
import { clinvarEffectWhy, type ClinvarEffect, type ClinvarVariant } from './clinvar';
import { predictNmd, type NmdCall } from './nmd';
import type { SvTranscript } from './svGenes';
import type { TxModel } from './geometry';
import { computeConsequence, type TxSeq } from './vcfConsequence';
import { alleleOf, alleleSpan, parseVcfRecord, termText } from './vcfModel';

export interface ClinvarClass {
  effect: ClinvarEffect;
  /** what decided it: the consequence computed on the transcript shown, ClinVar's p. name, its molecular consequence */
  source: 'allele' | 'protein' | 'consequence' | 'none';
  /** the consequence computed on the transcript shown (source 'allele'): its worst term in words, its p. name */
  term?: string; hgvsp?: string | null;
  /** a loss of function of the gene shown: its NMD call on that transcript */
  nmd: NmdCall | null;
}

/** The class of a consequence computed here: SO terms, the worst first. */
export function effectOfTerms(terms: string[]): ClinvarEffect {
  const t = terms[0] ?? '';
  if (t === 'stop_gained' || t === 'frameshift_variant' || t === 'splice_donor_variant' || t === 'splice_acceptor_variant' || t === 'start_lost' || t === 'transcript_ablation') return 'lof';
  if (t === 'missense_variant' || t === 'protein_altering_variant') return 'missense';
  if (t === 'stop_lost' || /^inframe_/.test(t)) return 'inframe';
  return 'other';
}

/** whether a ClinVar variant belongs to the transcript's gene (it lies on it, and names that gene or none) */
export const onGene = (v: ClinvarVariant, sv: SvTranscript | null | undefined): sv is SvTranscript =>
  !!sv && v.end > sv.start && v.start < sv.end && (!v.genes.length || v.genes.some(g => g.toUpperCase() === sv.gene.toUpperCase()));

/**
 * The class and NMD call of a ClinVar variant on the transcript shown. `tx` (and `sv`, the same transcript as nmd.ts
 * takes it) is the transcript shown, `ts` its sequence (null while it is read: ClinVar's words decide meanwhile).
 */
export function clinvarClassOn(v: ClinvarVariant, chrom: string, tx: TxModel | null, sv: SvTranscript | null, ts: TxSeq | null): ClinvarClass {
  const own = onGene(v, sv);
  if (own && tx && ts && v.vcf && tx.cdsStart != null && tx.cdsEnd != null) {
    const rec = parseVcfRecord(`${chrom}\t${v.vcf.pos}\t.\t${v.vcf.ref}\t${v.vcf.alt}\t.\t.\t.`);
    if (rec) {
      const al = alleleOf(rec, 1);
      if (al.kind !== 'sv' && al.kind !== 'other') {
        const c = computeConsequence(al, alleleSpan(al, rec), tx, ts), effect = effectOfTerms(c.terms);
        return { effect, source: 'allele', term: termText(c.terms[0] ?? ''), hgvsp: c.hgvsp ?? null,
          nmd: effect === 'lof' ? predictNmd(v, sv, { terms: c.terms, hgvsp: c.hgvsp ?? null, net: v.vcf.alt.length - v.vcf.ref.length }) : null };
      }
    }
  }
  const { effect, source } = clinvarEffectWhy(v.conseq, v.protein);
  return { effect, source, nmd: own && effect === 'lof' ? predictNmd(v, sv) : null };
}

/** The words of what decided the class, for a tooltip. */
export function classSourceText(k: ClinvarClass, txId: string | null): string {
  if (k.source === 'allele') return `class on ${txId ?? 'the transcript shown'}: ${k.term}${k.hgvsp ? ` ${k.hgvsp}` : ''} (computed from ClinVar's allele)`;
  if (k.source === 'protein') return "class from ClinVar's p. name";
  if (k.source === 'consequence') return "class from ClinVar's molecular consequence (may be another transcript's)";
  return '';
}
