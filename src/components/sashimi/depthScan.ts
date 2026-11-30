/**
 * Read-depth scan: a sample's depth along the genome, from its index alone (LocalDataSource.indexDepth), made into the
 * log ratios of an array-CGH: one "probe" per bin, log2 of its depth over the expected one, then segmented and called
 * on the array-CGH page like any probe file. The approach is indexcov's (Pedersen BS, Collins RL, Talkowski ME, Quinlan
 * AR. GigaScience 2017;6:1-6): the compressed bytes per bp of each bin, normalised by the sample's own autosomal
 * median, or by other samples' depth at the same bins (which also takes out the GC and mappability waves, the same in
 * every sample of a protocol: the reference of a CNV caller such as CNVkit, Talevich E et al. PLoS Comput Biol 2016).
 * Pure: no React, no store.
 */
import type { GenomeBuild } from '../../standalone/ensembl';
import { parOf } from './cghMosaic';

/** a sample's depth per bin: bytes per bp (any unit: only ratios are used) */
export interface DepthBins { bin: number; chroms: { chrom: string; v: Float64Array }[] }
export type ScanSex = 'male' | 'female';
/** a band left out: centromeres, variable heterochromatin, acrocentric stalks (their depth is satellite pile-ups or none) */
export const MASKED_STAINS = new Set(['acen', 'gvar', 'stalk']);
export interface Band { start: number; end: number; stain: string }

export const isAutosome = (c: string) => /^chr([1-9]|1\d|2[0-2])$/.test(c);
const median = (a: number[]) => { if (!a.length) return NaN; const s = a.slice().sort((x, y) => x - y), m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };

/** the median depth of a sample's autosomal bins (with reads), the copy-number-2 level */
export function autosomalMedian(d: DepthBins): number {
  const v: number[] = [];
  for (const c of d.chroms) if (isAutosome(c.chrom)) for (const x of c.v) if (x > 0) v.push(x);
  return median(v);
}

/**
 * The sex from the depth of chrX and chrY over the autosomes (outside the PARs): a male has half the X depth and a
 * Y; a ratio of X under 0.75 is read as one X. `x`, `y`: those ratios.
 */
export function sexOfDepth(d: DepthBins, build: GenomeBuild): { sex: ScanSex; x: number; y: number } {
  const med = autosomalMedian(d), pars = parOf(build);
  const ratio = (chrom: string) => {
    const c = d.chroms.find(x => x.chrom === chrom); if (!c) return 0;
    const v: number[] = [];
    c.v.forEach((x, b) => { const s = b * d.bin, e = s + d.bin; if (!(pars[chrom] ?? []).some(([p, q]) => s < q && e > p)) v.push(x); });
    // chrY: most of it is unassembled or ampliconic; the median of its bins with reads, against no reads at all in a female
    return med > 0 ? median(chrom === 'chrY' ? v.filter(x => x > 0) : v) / med || 0 : 0;
  };
  const x = ratio('chrX'), y = ratio('chrY');
  return { sex: x < 0.75 ? 'male' : 'female', x, y };
}

export interface ScanOpts {
  build: GenomeBuild;
  sex: ScanSex;
  /** other samples' depth at the same bins (the same bin size), each with its sex: the reference; none: the sample's own median */
  refs?: { d: DepthBins; sex: ScanSex }[];
  /** the cytobands per chromosome (masked: MASKED_STAINS); a chromosome without bands is kept whole */
  bands?: Map<string, Band[]>;
  /** the chromosomes kept in the output (all of the sample's when absent); the normalisation uses all of them */
  only?: string[];
}
export interface ScanRow { chrom: string; start: number; end: number; depth: number; lr: number }
export interface ScanResult {
  rows: ScanRow[];
  /** bins in the output, and those left out (masked, no reads, no reference) */
  n: number; masked: number;
  /** robust spread of the log ratios of consecutive bins (the noise per bin, as the array's DLRS) */
  noise: number;
}

/** the floor of a log ratio: a bin with no read inside a covered stretch (a homozygous deletion) */
export const LR_FLOOR = -4;

/**
 * The log ratio of each bin: log2 of the sample's depth over the expected depth, each sample first made diploid (its
 * autosomal median; a male's X and Y outside the PARs doubled, so that a normal male X is 0 as with a sex-matched
 * array reference), then over the reference's median at that bin when there is one, then centred on the autosomes.
 * Left out (NaN): masked bands, the PARs (their reads split between X and Y by the aligner), a female's chrY, bins with no
 * read in the reference, and, without a reference, bins with no read at all (assembly gaps cannot be told apart).
 */
export function depthProfile(d: DepthBins, o: ScanOpts): ScanResult {
  const pars = parOf(o.build), B = d.bin;
  const masks = (chrom: string, s: number, e: number) =>
    (pars[chrom] ?? []).some(([p, q]) => s < q && e > p) || (o.bands?.get(chrom) ?? []).some(b => MASKED_STAINS.has(b.stain) && s < b.end && e > b.start);
  const diploid = (x: DepthBins, sex: ScanSex) => {
    const med = autosomalMedian(x), m = new Map<string, Float64Array>();
    for (const c of x.chroms) {
      const f = sex === 'male' && (c.chrom === 'chrX' || c.chrom === 'chrY') ? 2 : 1;
      m.set(c.chrom, c.v.map(v => (med > 0 ? (v / med) * f : NaN)));
    }
    return m;
  };
  const own = diploid(d, o.sex);
  const sameBin = (o.refs ?? []).filter(r => r.d.bin === B);
  // chrY against male references only (a female's chrY is reads of X-transposed and repeated stretches, not a copy); none: the sample's own median
  const refs = sameBin.map(r => diploid(r.d, r.sex)), refsY = sameBin.filter(r => r.sex === 'male').map(r => diploid(r.d, r.sex));
  const raw: ScanRow[] = [];
  let masked = 0;
  for (const c of d.chroms) {
    const v = own.get(c.chrom)!, keep = !o.only || o.only.includes(c.chrom), rs = c.chrom === 'chrY' ? refsY : refs;
    for (let b = 0; b < v.length; b++) {
      const s = b * B, e = s + B;
      let lr = NaN;
      if (!(c.chrom === 'chrY' && o.sex === 'female') && !masks(c.chrom, s, e)) {
        if (rs.length) {
          const r = median(rs.map(m => m.get(c.chrom)?.[b] ?? NaN).filter(Number.isFinite));
          // a bin the reference has (almost) no read in: a gap or a stretch no read maps to, nothing to compare with
          if (r > 0.1) lr = v[b] > 0 ? Math.log2(v[b] / r) : LR_FLOOR;
        } else if (v[b] > 0) lr = Math.log2(v[b]);
      }
      if (!keep) continue;
      if (Number.isNaN(lr)) masked++;
      raw.push({ chrom: c.chrom, start: s, end: Math.min(e, s + B), depth: v[b], lr });
    }
  }
  // centred on the autosomes (a reference of another depth, or a sample whose autosomes are not all at two copies)
  const shift = median(raw.filter(r => isAutosome(r.chrom) && Number.isFinite(r.lr) && r.lr > LR_FLOOR).map(r => r.lr)) || 0;
  const rows = raw.map(r => ({ ...r, lr: Number.isFinite(r.lr) ? Math.max(LR_FLOOR, r.lr - shift) : NaN }));
  const diffs: number[] = [];
  for (let i = 1; i < rows.length; i++) if (rows[i].chrom === rows[i - 1].chrom && Number.isFinite(rows[i].lr) && Number.isFinite(rows[i - 1].lr)) diffs.push(Math.abs(rows[i].lr - rows[i - 1].lr));
  return { rows, n: rows.length, masked, noise: (median(diffs) * 1.4826) / Math.SQRT2 };
}

/**
 * The bins as a CNVkit-like table (0-based starts, `log2`), the layout the array-CGH page reads probe log ratios from;
 * `#` lines first: what the scan was, the sample, the build.
 */
export function scanTable(r: ScanResult, head: { sample: string; build: GenomeBuild; lines: string[] }): string {
  const out = [...head.lines.map(l => `# ${l}`), `# Sample: ${head.sample}`, `# Build: ${head.build === 'GRCh38' ? 'hg38' : 'hg19'}`, 'chromosome\tstart\tend\tgene\tdepth\tlog2'];
  for (const x of r.rows) out.push(`${x.chrom}\t${x.start}\t${x.end}\t-\t${Number.isFinite(x.depth) ? x.depth.toFixed(4) : 'NA'}\t${Number.isFinite(x.lr) ? x.lr.toFixed(4) : 'NA'}`);
  return out.join('\n') + '\n';
}
