/**
 * Read-depth scan: a sample's depth along the genome, from its index alone (LocalDataSource.indexDepth), made into the
 * log ratios of an array-CGH: one "probe" per bin, log2 of its depth over the expected one, then segmented and called
 * on the array-CGH page like any probe file. The approach is indexcov's (Pedersen BS, Collins RL, Talkowski ME, Quinlan
 * AR. GigaScience 2017;6:1-6): the compressed bytes per bp of each bin, normalised by the sample's own autosomal
 * median, or by other samples' depth at the same bins (which also takes out the GC and mappability waves, the same in
 * every sample of a protocol: the reference of a CNV caller such as CNVkit, Talevich E et al. PLoS Comput Biol 2016).
 * Each sample's depth can first be corrected for the GC content of its bins (`ScanOpts.gc`, gcContent.ts).
 * Pure: no React, no store.
 */
import type { GenomeBuild } from '../../standalone/ensembl';
import { parOf } from './cghMosaic';
import { GC_CLASS, GC_MIN_CLASS, GC_MIN_POINTS, gcAt, gcFit, type GcCurve } from './gcContent';

/** a sample's depth per bin: reads, compressed bytes or CRAM slices per bp (any unit: only ratios are used) */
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
  /** stretches where depth misleads (segmental duplications, blacklist), per chromosome: a bin half covered or more is left out */
  difficult?: Map<string, { start: number; end: number }[]>;
  /**
   * The GC fraction of a bin (gcContent.ts `gcOfBuild`; NaN: none): given, each sample's depth (the sample's, each
   * reference's) is first divided by the depth its own bins show at that GC content. Absent: no GC correction.
   */
  gc?: (chrom: string, start: number, end: number) => number;
  /** the cell of the GC table behind `gc` (bp), for the report only: a bin smaller than a cell or off its grid has an approximate GC */
  gcCell?: number;
  /** a reason found by the caller not to correct at all (the file is of another assembly: gcAssemblyMismatch): reported as "not applied" */
  gcSkip?: string;
}
/** figures of a sample's GC curve and of what it did to the scan: informative, nothing is rejected on them */
export interface GcQuality {
  /** points of the curve, the GC fraction of its first and last, the bins behind it */
  points: number; gcFrom: number; gcTo: number; bins: number;
  /** the lowest and highest value of the curve (log2 depth over the autosomal median: what is divided out) */
  lrMin: number; lrMax: number;
  /** the scan's kept bins (a log ratio and a GC value), and those whose GC lies beyond the curve's ends, where it is held flat */
  kept: number; beyond: number;
  /** the scan's bin and the table's cell (bp; 0: not given); approximate: the bin is smaller than a cell or off its grid */
  bin: number; cell: number; approx: boolean;
}
/** what the GC correction did */
export interface ScanGc {
  applied: boolean;
  /** not applied: why */
  why?: string;
  /** the sample's curve (log2 depth over its autosomal median by GC fraction) and the bins behind it */
  curve?: GcCurve;
  /** figures of that curve (applied only) */
  quality?: GcQuality;
  /** bins with reads but no GC value (under half sequenced in the reference), left out */
  noGc: number;
  /** the noise per bin without the correction */
  noiseBefore: number;
}
export interface ScanRow { chrom: string; start: number; end: number; depth: number; lr: number }
export interface ScanResult {
  rows: ScanRow[];
  /** bins in the output, and those left out (masked, no reads, no reference); of them, those left out as difficult */
  n: number; masked: number; difficult: number;
  /** robust spread of the log ratios of consecutive bins (the noise per bin, as the array's DLRS) */
  noise: number;
  /** the GC correction, when asked (ScanOpts.gc) */
  gc?: ScanGc;
}

/**
 * Detection settings of a scan, stricter than an array's (3 probes, |log2| 0.25): bins are not independent probes
 * (GC and mappability waves span several), so 5 bins; and a log ratio of 0.3 with a reference sample, 0.4 without
 * (its own median keeps the waves): a one-copy loss (−1) or gain (+0.58) passes, a mosaic under ~40 % does not.
 */
export const SCAN_MIN_BINS = 5;
export const scanOpts = (withRef: boolean, minBins = SCAN_MIN_BINS) => ({ minProbes: Math.max(2, Math.round(minBins)), minLr: withRef ? 0.3 : 0.4 });

/** the floor of a log ratio: a bin with no read inside a covered stretch (a homozygous deletion) */
export const LR_FLOOR = -4;

/**
 * The log ratio of each bin: log2 of the sample's depth over the expected depth, each sample first made diploid (its
 * autosomal median; a male's X and Y outside the PARs doubled, so that a normal male X is 0 as with a sex-matched
 * array reference), then over the reference's median at that bin when there is one, then centred on the autosomes.
 * Left out (NaN): masked bands, the PARs (their reads split between X and Y by the aligner), a female's chrY, bins with no
 * read in the reference, and, without a reference, bins with no read at all (assembly gaps cannot be told apart).
 *
 * GC correction (`o.gc`), before all this, each sample by itself (the sample, each reference): on its autosomal bins
 * that are kept (not masked, not difficult, with reads and a GC value), log2 of the depth over its autosomal median as
 * a function of the bin's GC content (gcFit: the median per 1 % class, classes under GC_MIN_CLASS bins merged, smoothed,
 * straight lines between the points, flat beyond the first and the last); every bin's depth, chrX and chrY included (the
 * autosomes' curve), is divided by 2^curve(GC). The curve is one for the whole genome: a chromosome is never centred on
 * itself, so a trisomy keeps its level. A bin with reads but no GC value (under half of it sequenced in the reference:
 * the edge of a gap) is left out, counted (`gc.noGc`): beside corrected neighbours its uncorrected depth would stand
 * off by the whole correction. A bin without any read stays at 0 whatever its GC value (0 over anything is 0): it is not
 * in the fit, and a homozygous deletion reads as without the correction (the floor against a reference). Under GC_MIN_POINTS points in a sample's curve (GC_MIN_POINTS × GC_MIN_CLASS bins),
 * nothing is corrected (`gc.why`): the sample and every reference are corrected, or none is. The sex is guessed elsewhere from the uncorrected depth (sexOfDepth: its threshold,
 * 0.75 of the autosomes, stands far from a male's 0.5 and a female's 1, whatever the bias).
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
  // the share of each bin covered by difficult stretches (merged, then swept bin by bin)
  const hard = new Map<string, Float32Array>();
  for (const c of d.chroms) {
    const iv = (o.difficult?.get(c.chrom) ?? []).slice().sort((a, b) => a.start - b.start), f = new Float32Array(c.v.length);
    let cs = -1, ce = -1;
    const add = (s: number, e: number) => { for (let b = Math.floor(s / B); b * B < e && b < f.length; b++) f[b] += (Math.min(e, (b + 1) * B) - Math.max(s, b * B)) / B; };
    for (const x of iv) { if (x.start > ce) { if (ce > cs) add(cs, ce); cs = x.start; ce = x.end; } else ce = Math.max(ce, x.end); }
    if (ce > cs) add(cs, ce);
    hard.set(c.chrom, f);
  }
  let difficult = 0;
  let sameBin = (o.refs ?? []).filter(r => r.d.bin === B);
  // GC correction: each sample's depth over what its own bins show at that GC content
  const rawRefs = sameBin;
  let gc: ScanGc | undefined, noGcAt: ((chrom: string, b: number) => boolean) | undefined, gcBin: ((chrom: string, b: number) => number) | undefined;
  if (o.gc && o.gcSkip) gc = { applied: false, noGc: 0, noiseBefore: NaN, why: o.gcSkip };
  else if (o.gc) {
    const cache = new Map<string, Float64Array>();
    const gcOf = (chrom: string, n: number) => {
      let a = cache.get(chrom);
      if (!a || a.length < n) { a = new Float64Array(n); for (let b = 0; b < n; b++) a[b] = o.gc!(chrom, b * B, (b + 1) * B); cache.set(chrom, a); }
      return a;
    };
    const fit = (x: DepthBins) => {
      const med = autosomalMedian(x), g: number[] = [], y: number[] = [];
      if (med > 0) for (const c of x.chroms) {
        if (!isAutosome(c.chrom)) continue;
        const gs = gcOf(c.chrom, c.v.length), h = hard.get(c.chrom);
        for (let b = 0; b < c.v.length; b++) if (c.v[b] > 0 && Number.isFinite(gs[b]) && !((h?.[b] ?? 0) >= 0.5) && !masks(c.chrom, b * B, (b + 1) * B)) { g.push(gs[b]); y.push(Math.log2(c.v[b] / med)); }
      }
      return { curve: gcFit(g, y), bins: g.length };
    };
    const fits = [d, ...sameBin.map(r => r.d)].map(fit), bad = fits.findIndex(f => !f.curve);
    if (bad >= 0) gc = { applied: false, noGc: 0, noiseBefore: NaN,
      why: `${bad ? 'a reference sample has' : 'the sample has'} ${fits[bad].bins.toLocaleString('en-US')} autosomal bins with reads and a GC value: too few for a curve (${GC_MIN_POINTS} points of ${GC_MIN_CLASS} bins or more)` };
    else {
      const fix = (x: DepthBins, curve: GcCurve): DepthBins => ({ bin: x.bin, chroms: x.chroms.map(c => { const gs = gcOf(c.chrom, c.v.length); return { chrom: c.chrom, v: c.v.map((v, b) => (v === 0 ? 0 : Number.isFinite(gs[b]) ? v / 2 ** gcAt(curve, gs[b]) : NaN)) }; }) });
      const raw0 = d;
      const cv = fits[0].curve!, cell = o.gcCell ?? 0;
      gc = { applied: true, curve: cv, noGc: 0, noiseBefore: depthProfile(d, { ...o, gc: undefined }).noise,
        quality: { points: cv.gc.length, gcFrom: cv.gc[0], gcTo: cv.gc[cv.gc.length - 1], bins: cv.bins, lrMin: Math.min(...cv.lr), lrMax: Math.max(...cv.lr),
          kept: 0, beyond: 0, bin: B, cell, approx: cell > 0 && (B < cell || B % cell !== 0) } };
      gcBin = (chrom, b) => gcOf(chrom, b + 1)[b];
      d = fix(d, fits[0].curve!);
      sameBin = sameBin.map((r, i) => ({ d: fix(r.d, fits[i + 1].curve!), sex: r.sex }));
      const rawOf = new Map(raw0.chroms.map(c => [c.chrom, c.v] as const));
      // a bin with reads and no GC value: left out, counted
      noGcAt = (chrom, b) => !Number.isFinite(gcOf(chrom, b + 1)[b]) && (rawOf.get(chrom)?.[b] ?? 0) > 0;
    }
  }
  const own = diploid(d, o.sex);
  // chrY against male references only (a female's chrY is reads of X-transposed and repeated stretches, not a copy); none: the sample's own median
  const refs = sameBin.map(r => diploid(r.d, r.sex)), refsY = sameBin.filter(r => r.sex === 'male').map(r => diploid(r.d, r.sex));
  // the references uncorrected, for a bin without any read in the sample and without a GC value (the corrected references have no value there)
  const refs0 = gc?.applied ? rawRefs.map(r => diploid(r.d, r.sex)) : [], refs0Y = gc?.applied ? rawRefs.filter(r => r.sex === 'male').map(r => diploid(r.d, r.sex)) : [];
  const raw: ScanRow[] = [];
  /** the log ratios of every autosomal bin, shown or not: the centre (a chromosome shown alone keeps its level, a trisomy +0.58) */
  const autoLr: number[] = [];
  let masked = 0;
  for (const c of d.chroms) {
    const v = own.get(c.chrom)!, keep = !o.only || o.only.includes(c.chrom), rs = c.chrom === 'chrY' ? refsY : refs;
    for (let b = 0; b < v.length; b++) {
      const s = b * B, e = s + B;
      let lr = NaN;
      const isHard = (hard.get(c.chrom)?.[b] ?? 0) >= 0.5;
      if (isHard && keep) difficult++;
      const out = (c.chrom === 'chrY' && o.sex === 'female') || masks(c.chrom, s, e) || isHard;
      // corrected depth without a GC value: NaN (never read as "no read")
      if (!out && gc?.applied && !Number.isFinite(v[b])) { if (keep && noGcAt?.(c.chrom, b)) gc.noGc++; }
      else if (!out) {
        if (rs.length) {
          let r = median(rs.map(m => m.get(c.chrom)?.[b] ?? NaN).filter(Number.isFinite));
          // no read in the sample: 0 over any reference depth is 0, corrected or not (a bin without a GC value has no corrected one)
          if (v[b] === 0 && !Number.isFinite(r) && gc?.applied) r = median((c.chrom === 'chrY' ? refs0Y : refs0).map(m => m.get(c.chrom)?.[b] ?? NaN).filter(Number.isFinite));
          // a bin the reference has (almost) no read in: a gap or a stretch no read maps to, nothing to compare with
          if (r > 0.1) lr = v[b] > 0 ? Math.log2(v[b] / r) : LR_FLOOR;
        } else if (v[b] > 0) lr = Math.log2(v[b]);
      }
      if (isAutosome(c.chrom) && Number.isFinite(lr) && lr > LR_FLOOR) autoLr.push(lr);
      if (!keep) continue;
      if (Number.isNaN(lr)) masked++;
      else if (gc?.quality && gcBin) { const g = gcBin(c.chrom, b), q = gc.quality; if (Number.isFinite(g)) { q.kept++; if (g < q.gcFrom || g > q.gcTo) q.beyond++; } }
      raw.push({ chrom: c.chrom, start: s, end: Math.min(e, s + B), depth: v[b], lr });
    }
  }
  // centred on the autosomes (a reference of another depth, or a sample whose autosomes are not all at two copies)
  const shift = median(autoLr) || 0;
  const rows = raw.map(r => ({ ...r, lr: Number.isFinite(r.lr) ? Math.max(LR_FLOOR, r.lr - shift) : NaN }));
  const diffs: number[] = [];
  for (let i = 1; i < rows.length; i++) if (rows[i].chrom === rows[i - 1].chrom && Number.isFinite(rows[i].lr) && Number.isFinite(rows[i - 1].lr)) diffs.push(Math.abs(rows[i].lr - rows[i - 1].lr));
  return { rows, n: rows.length, masked, difficult, noise: (median(diffs) * 1.4826) / Math.SQRT2, ...(gc ? { gc } : {}) };
}

/**
 * The figures of an applied GC correction on one line, with the table and the fit's settings (what a reader needs to
 * redo it): for the scan's header lines and the export. Plain ASCII.
 */
export function gcCurveLine(g: ScanGc, build: GenomeBuild): string | null {
  const q = g.quality;
  if (!g.applied || !q) return null;
  const n = (v: number) => v.toLocaleString('en-US'), pct = (v: number) => (v * 100).toFixed(0), lr = (v: number) => `${v >= 0 ? '+' : '-'}${Math.abs(v).toFixed(2)}`;
  return [
    `${q.points} points over ${pct(q.gcFrom)}-${pct(q.gcTo)} % GC from ${n(q.bins)} bins`,
    `curve ${lr(q.lrMin)} to ${lr(q.lrMax)} log2 (divided out)`,
    `${n(q.beyond)} of ${n(q.kept)} bins (${q.kept ? ((100 * q.beyond) / q.kept).toFixed(1) : '0.0'} %) beyond the curve's ends, held flat`,
    `${n(g.noGc)} bins with reads but no GC value left out`,
    q.cell ? `table ${build} ${n(q.cell)} bp cells, bins of ${n(q.bin)} bp${q.approx ? (q.bin < q.cell ? ' (smaller than a cell: GC approximate)' : ' (off the cells\' grid: GC approximate at the edges)') : ''}` : `bins of ${n(q.bin)} bp`,
    `classes ${+(GC_CLASS * 100).toFixed(2)} %, >= ${GC_MIN_CLASS} bins, >= ${GC_MIN_POINTS} points`,
  ].join('; ');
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

// ---- calls, and their check with the reads ----


/** a male's X / Y outside the PARs: one copy is normal */
export const isHemi = (chrom: string, pos: number, sex: ScanSex, build: GenomeBuild) =>
  sex === 'male' && (chrom === 'chrX' || chrom === 'chrY') && !(parOf(build)[chrom] ?? []).some(([a, b]) => pos >= a && pos <= b);

/** windows read per call: inside it, and on each side of it */
export const CHECK_IN = 8, CHECK_FLANK = 4, CHECK_BP = 2000, CHECK_MAPQ = 20;
/**
 * Where a call is checked with the reads: CHECK_IN windows of CHECK_BP spread over it, and CHECK_FLANK on each side,
 * spread over a flank as long as half the call (100 kb to 2 Mb), a call's length away at most, kept out of masked bins.
 */
export function checkWindows(c: { chrom: string; start: number; end: number }, chromEnd: number, masked: (s: number, e: number) => boolean) {
  const len = c.end - c.start + 1, spread = (a: number, b: number, n: number) => {
    const out: { start: number; end: number }[] = [];
    if (b - a < CHECK_BP) return out;
    for (let k = 0; k < n; k++) { const s = Math.round(a + ((b - a - CHECK_BP) * (k + 0.5)) / n); if (!masked(s, s + CHECK_BP)) out.push({ start: s, end: s + CHECK_BP }); }
    return out;
  };
  const fl = Math.min(2_000_000, Math.max(100_000, len / 2)), gap = Math.min(len, 50_000);
  const inside = spread(c.start - 1, c.end, Math.min(CHECK_IN, Math.max(2, Math.floor(len / CHECK_BP))));
  const left = spread(Math.max(0, c.start - 1 - gap - fl), Math.max(0, c.start - 1 - gap), CHECK_FLANK);
  const right = spread(Math.min(chromEnd, c.end + gap), Math.min(chromEnd, c.end + gap + fl), CHECK_FLANK);
  return { inside, flanks: [...left, ...right] };
}

export type CheckVerdict = 'confirmed' | 'uncertain' | 'not confirmed' | 'low mappability' | 'no reads';
export interface CallCheck {
  verdict: CheckVerdict;
  /** the change seen in the reads of MAPQ ≥ CHECK_MAPQ: mean log2 of the windows inside minus that of the flanks (over the reference's, window by window) */
  lrHq: number;
  /** its standard error, from the windows' own spread (Welch), never under Poisson's for the reads counted */
  se: number;
  /** lrHq / se: how many standard errors the change stands from none */
  z: number;
  /** share of the reads inside with MAPQ ≥ CHECK_MAPQ, and in the flanks */
  hqInside: number; hqFlanks: number; reads: number;
}
/** |z| a confirmation needs: on 29 stretches of 500 kb of unique sequence (HG002 60× against HG001 300×) |z| stayed under it (checkNull, manual) */
export const Z_MIN = 3;
/**
 * A call judged by its reads. Each window's log2 count of reads of good mapping quality (MAPQ ≥ 20; with reference
 * samples, over theirs in the same window: inside and flanks differ in GC content, mappability, duplications in every
 * genome, which a reference of the same protocol cancels); the change is the mean inside minus the mean in the flanks,
 * its standard error from the windows' spread (Welch), or from the counts (Poisson) when larger. Confirmed when the
 * change goes the call's way by half a copy or more (a one-copy loss is −1, a gain +0.58: half is −0.42 / +0.32; a
 * male's X: −1 / +0.58) and stands Z_MIN standard errors from none; uncertain when it is that large but the windows
 * disagree too much; low mappability when under half the reads inside map uniquely (the depth there is multi-mapping
 * reads, whatever the copies); no reads without a read inside and no reference (a gap or heterochromatin as much as a
 * homozygous deletion).
 */
type Counts = { all: number; hq: number }[];
export function judgeCall(kind: 'gain' | 'loss', hemi: boolean, inside: Counts, flanks: Counts, ref?: { inside: Counts; flanks: Counts }): CallCheck {
  const sum = (a: Counts, k: 'all' | 'hq') => a.reduce((t, x) => t + x[k], 0);
  const inAll = sum(inside, 'all'), inHq = sum(inside, 'hq'), flAll = sum(flanks, 'all'), flHq = sum(flanks, 'hq');
  const hqInside = inAll ? inHq / inAll : 0, hqFlanks = flAll ? flHq / flAll : 0;
  const none = (reads: number): CallCheck => ({ verdict: 'no reads', lrHq: NaN, se: NaN, z: NaN, hqInside, hqFlanks, reads });
  if (inside.length < 2 || flanks.length < 2 || !flHq || (ref && (!sum(ref.inside, 'hq') || !sum(ref.flanks, 'hq')))) return none(inAll + flAll);
  if (!inAll && !ref) return none(flAll);
  // each window: log2 of its reads (+0.5, a window without any stays finite), over the reference's in it; its Poisson variance
  const LN2 = Math.LN2;
  const win = (a: Counts, r?: Counts) => a.map((x, i) => ({
    v: Math.log2(x.hq + 0.5) - (r ? Math.log2(r[i].hq + 0.5) : 0),
    p: (1 / (x.hq + 0.5) + (r ? 1 / (r[i].hq + 0.5) : 0)) / (LN2 * LN2),
  }));
  const xs = win(inside, ref?.inside), ys = win(flanks, ref?.flanks);
  const mean = (w: { v: number }[]) => w.reduce((t, x) => t + x.v, 0) / w.length;
  const vari = (w: { v: number }[], m: number) => w.reduce((t, x) => t + (x.v - m) ** 2, 0) / (w.length - 1);
  const pois = (w: { p: number }[]) => w.reduce((t, x) => t + x.p, 0) / w.length;
  const mx = mean(xs), my = mean(ys);
  const lrHq = mx - my;
  const se = Math.sqrt(Math.max(vari(xs, mx), pois(xs)) / xs.length + Math.max(vari(ys, my), pois(ys)) / ys.length);
  const z = lrHq / se;
  const base = hemi ? 1 : 2, half = kind === 'loss' ? Math.log2((base - 0.5) / base) : Math.log2((base + 0.5) / base);
  const sized = kind === 'loss' ? lrHq <= half : lrHq >= half, sure = kind === 'loss' ? z <= -Z_MIN : z >= Z_MIN;
  // few reads inside, mostly ambiguous ones, is low mappability too (heterochromatin: 3 reads, none unique)
  const verdict: CheckVerdict = inAll > 0 && hqInside < 0.5 ? 'low mappability' : sized && sure ? 'confirmed' : sized ? 'uncertain' : 'not confirmed';
  return { verdict, lrHq, se, z, hqInside, hqFlanks, reads: inAll + flAll };
}
