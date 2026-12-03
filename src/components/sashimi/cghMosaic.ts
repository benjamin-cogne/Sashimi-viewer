/**
 * Fraction of cells carrying a one-copy change, from the mean log2 ratio of the call: a port of the AChro-Puce
 * mosaicism calculator (https://acpa-achropuce.com/calcul-du-mosaicisme/, tool of July 2025), formulas unchanged.
 * Indicative only: the calculator ignores the biological variability of the ratio.
 */
import type { CghCnv, CghSex } from './cghIntervals';
import type { GenomeBuild } from '../../standalone/ensembl';

/** below this fraction a call is tagged mosaic in the table */
export const MOSAIC_TAG_BELOW = 0.8;

/** the calculator's own function: chrom 'autosome' | 'X' | 'Y', sex 'F' (anything else: male), event 'del' | 'dup' */
function computeMosaicism(lr: number, event: 'del' | 'dup', chrom: 'autosome' | 'X' | 'Y', sexe: 'F' | 'M'): number {
  return Math.min(1, Math.max(0, rawFraction(lr, event, chrom, sexe)));
}
/** the same formulas before the calculator's clamp to 0-100 %: what `mosaicOf` checks first (a clamp hides a ratio the one-copy model cannot give) */
function rawFraction(lr: number, event: 'del' | 'dup', chrom: 'autosome' | 'X' | 'Y', sexe: 'F' | 'M'): number {
  const hemi = (chrom === 'X' || chrom === 'Y') && sexe !== 'F';
  if (event === 'del') return hemi ? 1 - Math.pow(2, lr) : 2 - 2 * Math.pow(2, lr);
  return hemi ? Math.pow(2, lr) - 1 : Math.pow(2, lr) * 2 - 2;
}
/**
 * A fraction above 100 % up to this is read as 100 % (a plain one-copy change: a deletion at −1.2 gives 113 %, within
 * the ratio's technical spread); beyond it no fraction is given (the ratio is past a one-copy change: another copy
 * state, or technical), the nearest-copy estimate (`estCopies`: x0, x4) staying as it is.
 */
export const FRACTION_MAX = 1.3;

/**
 * Pseudo-autosomal regions per build (1-based inclusive; GRC's PAR1 / PAR2). Checked on the UCSC API (2026-11-25): the
 * chrX and chrY sequences are identical inside each region and differ just outside its inner ends.
 */
export const PARS: Record<GenomeBuild, Record<string, [number, number][]>> = {
  GRCh37: { chrX: [[60001, 2699520], [154931044, 155260560]], chrY: [[10001, 2649520], [59034050, 59363566]] },
  GRCh38: { chrX: [[10001, 2781479], [155701383, 156030895]], chrY: [[10001, 2781479], [56887903, 57217415]] },
};
/** the PARs of a build (GRCh37 when none is stated) */
export const parOf = (build: GenomeBuild | null | undefined) => PARS[build ?? 'GRCh37'] ?? PARS.GRCh37;
/** GRCh37's, kept for callers without a build */
export const PAR = PARS.GRCh37;
const inPar = (c: CghCnv, build?: GenomeBuild | null) => (parOf(build)[c.chrom] ?? []).some(([a, b]) => c.start >= a && c.end <= b);

export type NoEstimate = 'sex' | 'par' | 'sign' | 'range' | 'model';
export type Mosaic =
  | { ok: true; f: number; expected: number; hemi: boolean; why?: undefined }
  | { ok: false; why: NoEstimate };
/** why an estimate (copy number from the log ratio, mosaic fraction) is not given; the call itself, and a copy number its file gives, are never changed */
export const NO_ESTIMATE: Record<NoEstimate, string> = {
  sex: 'sex needed (chrX / chrY outside the PARs: the expected copy number depends on it)',
  par: 'the call crosses a pseudo-autosomal boundary (one copy expected on one side, two on the other)',
  sign: 'the log ratio\'s sign contradicts the call\'s type (a loss with a positive log ratio, or a gain with a negative one)',
  range: 'no mosaic estimate (ratio beyond a one-copy change)',
  model: 'not interpretable with the standard model (no Y expected for the declared sex)',
};
/**
 * chrX / chrY outside the PARs: no estimate while the baseline is not established: the sex is not given, or the call
 * crosses a PAR boundary where the two sides expect different copies (a male's X or Y; a female's X is two copies on
 * both sides, so estimated as before); a chrY event of a patient not declared male (`noEst`, read on request only).
 */
function gonosomeWhy(c: CghCnv, sex: CghSex | undefined, build?: GenomeBuild | null): NoEstimate | null {
  if (c.noEst) return 'model';
  const P = c.chrom === 'chrX' || c.chrom === 'chrY' ? parOf(build)[c.chrom] ?? [] : null;
  if (!P || inPar(c, build)) return null;
  if (!sex) return 'sex';
  return (sex === 'male' || c.chrom === 'chrY') && P.some(([a, b]) => c.start <= b && c.end >= a) ? 'par' : null;
}
const signClash = (c: CghCnv) => c.logRatio != null && (c.kind === 'loss' ? c.logRatio > 0 : c.logRatio < 0);
/** why a call that would get a copy number from its log ratio gets none (N/A, with this reason in the tooltip); null when it gets one, or needs none (the file gives its copies) */
export function estWhyNot(c: CghCnv, sex: CghSex | undefined, build?: GenomeBuild | null): string | null {
  if (c.logRatio == null || c.logRatio === 0 || c.copies != null || c.amp || c.iscn) return null;
  const g = gonosomeWhy(c, sex, build);
  return g ? NO_ESTIMATE[g] : signClash(c) ? NO_ESTIMATE.sign : null;
}

/** the estimate for a call, or null when none applies (no log ratio, not a one-copy change); `sex needed` for chrX / chrY outside the PARs */
export function mosaicOf(c: CghCnv, sex: CghSex | undefined, build?: GenomeBuild | null): Mosaic | null {
  if (c.logRatio == null || c.amp || c.copiesHi != null) return null;
  const sexChrom = (c.chrom === 'chrX' || c.chrom === 'chrY') && !inPar(c, build);
  const g = gonosomeWhy(c, sex, build);
  if (g) return { ok: false, why: g };
  const hemi = sexChrom && sex === 'male';
  // a male's single X / Y: the one-copy change is x0 (loss) or x2 (gain); elsewhere x1 or x3
  const base = hemi ? 1 : 2;
  if (c.copies != null && c.copies !== (c.kind === 'loss' ? base - 1 : base + 1)) return null;
  const chrom = sexChrom ? (c.chrom === 'chrX' ? 'X' : 'Y') : 'autosome';
  const ev = c.kind === 'loss' ? 'del' : 'dup', sx = sex === 'male' ? 'M' : 'F';
  // before the clamp: a ratio of the other sign, or a fraction far above 100 %, is not a percentage to show
  if (signClash(c)) return { ok: false, why: 'sign' };
  if (rawFraction(c.logRatio, ev, chrom, sx) > FRACTION_MAX) return { ok: false, why: 'range' };
  const f = computeMosaicism(c.logRatio, ev, chrom, sx);
  return { ok: true, f, expected: Math.log2((c.kind === 'loss' ? base - 1 : base + 1) / base), hemi };
}

export interface EstCopies { n: number; expected: number; hemi: boolean; mosaic: number | null; text: string }
/**
 * A copy number estimated from the log ratio, for a call whose file gives none (an interval-based report): the n whose
 * log2(n / normal) is nearest (x0 taken at -2, x1 -1, x3 +0.58, x4 +1…; a male's X / Y: normal 1), written as any copy
 * number (also in the ISCN). `mosaic`: the fraction of cells (AChro-Puce) when a one-copy change is below 80 %.
 */
export function estCopies(c: CghCnv, sex: CghSex | undefined, build?: GenomeBuild | null): EstCopies | null {
  if (c.logRatio == null || c.logRatio === 0 || c.copies != null || c.amp || c.iscn) return null;
  // suspended (N/A, `estWhyNot`): a gonosome without its baseline, a ratio contradicting the type
  if (gonosomeWhy(c, sex, build) || signClash(c)) return null;
  const hemi = (c.chrom === 'chrX' || c.chrom === 'chrY') && !inPar(c, build) && (sex === 'male' || c.chrom === 'chrY');
  const base = hemi ? 1 : 2, lr = c.logRatio;
  const cand = c.kind === 'loss' ? Array.from({ length: base }, (_, n) => n) : [base + 1, base + 2, base + 3, base + 4];
  const exp = (n: number) => (n === 0 ? -2 : Math.log2(n / base));
  const n = cand.reduce((b, k) => (Math.abs(lr - exp(k)) < Math.abs(lr - exp(b)) ? k : b), cand[0]);
  const m = Math.abs(n - base) === 1 ? mosaicOf(c, sex, build) : null;
  const mosaic = m?.ok && m.f < MOSAIC_TAG_BELOW ? m.f : null;
  const top = c.kind === 'gain' && n === base + 4 ? '+' : '';
  return { n, expected: exp(n), hemi, mosaic, text: `x${n}${top}${mosaic != null ? ` mosaic ~${Math.round(mosaic * 100)}%` : ''}` };
}
/** the tooltip of an estimate */
export const estTip = (e: EstCopies, lr: number) => `Copy number from the log ratio ${lr.toFixed(2)} (the file gives none): nearest expected log2(n/${e.hemi ? 1 : 2}) is ${e.expected.toFixed(2)} for x${e.n}${e.mosaic != null ? `; a one-copy change in ~${Math.round(e.mosaic * 100)} % of cells (AChro-Puce: mosaic below 80 %)` : ''}.`;
