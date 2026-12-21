/**
 * Signal tracks: a value along the genome, from a bedGraph (plain, gzipped, or bgzipped with its tabix index) or a
 * bigWig. One reader answers a window at a given resolution, whatever the file:
 *
 * - bedGraph read whole (up to SIGNAL_WHOLE_MAX intervals): its intervals held per contig in sorted typed arrays
 *   (start, end, value: 12 bytes an interval), a window found by binary search;
 * - bedGraph bgzipped with its .tbi / .csi: read by region, in tiles kept for the page's life (never held whole);
 * - bigWig: its own index, and its zoom levels (summaries of min, max and mean per span) for wide windows.
 *
 * bedGraph is 0-based half-open (UCSC's definition); a stretch no row covers has no data (a gap, not 0). Its `track`
 * line (name, color, altColor, viewLimits, autoScale, graphType) is read; `browser` lines and `#` comments skipped.
 *
 * A window is answered as intervals with their extremes: a raw interval is its own min and max; past MAX_RAW
 * intervals in a window, they are merged into bins of `resolution` bases keeping each bin's min, max and length-
 * weighted mean, so that a drawing at that resolution loses no peak and no dip (the extremes of every pixel, as the
 * coverage track draws them).
 *
 * The kind of experiment is told from the values (signalProfile): a fraction (methylation β, 0–1), a percentage (0–100
 * with both 0 and 100 piling up, or a name saying methylation; whole numbers that never reach 100 are counts), a log2 ratio (centred on 0, both signs, a few units:
 * CNV, fold change), a signed score (z-score, phyloP-like), a −log10 p-value, counts (integers), or a positive signal
 * (coverage, CPM, ChIP / ATAC fold enrichment). It sets the scale: fixed 0–1, 0–100 or ±a round bound for the first
 * three, the view's own maximum (symmetric for a signed score) for the others; a `track` line's viewLimits wins.
 *
 * The genome build is told from a bigWig's chromosome lengths (as an alignment's header: assembly.ts) and from a
 * `track` line's db= (hg19, hg38…); the page warns when it is not the build it uses (signalBuild).
 */
import { TabixIndexedFile } from '@gmod/tabix';
import { BigWig } from '@gmod/bbi';
import { readLineBatches, isGzipped } from './annotationScan';
import { handleOf } from './remote';
import { resolveContig } from '../components/sashimi/geometry';
import { assemblyOfHeader, type AssemblyCall } from './assembly';

export const SIGNAL_EXT = /\.(bedgraph|bdg|bg)(\.gz)?$/i;
export const BIGWIG_EXT = /\.(bw|bigwig)$/i;
/** a bedGraph held whole up to this many intervals (~60 MB); past it, bgzip and tabix it */
export const SIGNAL_WHOLE_MAX = 5_000_000;
/** a window's raw intervals up to this many; past it, merged into bins of the resolution asked */
const MAX_RAW = 200_000;
/** a bgzipped bedGraph is read in tiles of this many bases */
const TABIX_TILE = 1_000_000;

export type SignalKind = 'fraction' | 'percent' | 'log2' | 'signed' | 'pvalue' | 'counts' | 'positive';
export interface SignalProfile {
  kind: SignalKind;
  /** in words, for the header and the track's tooltip */
  label: string;
  /** a fixed range ([lo, hi]), or null: the view's own maximum (and minimum) */
  fixed: [number, number] | null;
  /** drawn from a zero line both ways (negative values below it) */
  diverging: boolean;
  /** why: the evidence the kind was told from */
  why: string;
}
export interface TrackLine { name?: string; description?: string; color?: string; altColor?: string; viewLimits?: [number, number]; autoScale?: boolean; graphType?: string;
  /** the UCSC assembly the track line names (db=hg19…) */
  db?: string }
export interface SignalStats { n: number; min: number; max: number; p005: number; p995: number; median: number; integers: number;
  /** shares of values exactly 0, exactly 100, and the two together */
  zeros: number; hundreds: number; zeroOrHundred: number; negative: number;
  /** robust spread: the interquartile range / 1.349 (the SD of a normal distribution) */
  spread: number }
export interface SignalInfo {
  file: string;
  format: 'bedgraph' | 'bigwig';
  /** how it is read */
  mode: 'whole' | 'tabix' | 'bigwig';
  /** intervals (whole bedGraph), else null */
  intervals: number | null;
  contigs: string[];
  track: TrackLine;
  stats: SignalStats;
  profile: SignalProfile;
  /** the genome build told from the file (a bigWig's chromosome lengths, a track line's db=), when it tells one */
  asm?: AssemblyCall | null;
}
/** A window's values: intervals sorted by start, with their min, max and mean (equal for a raw interval). */
export interface SignalWindow {
  chrom: string; start: number; end: number;
  starts: Int32Array; ends: Int32Array; mean: Float32Array; min: Float32Array; max: Float32Array;
  /** merged into bins (a zoom level, or past MAX_RAW): each interval spans several of the file's */
  binned: boolean;
}

// ---------------------------------------------------------------- the track line and the values' profile

/** A `track` line's settings (key=value, values possibly quoted). */
export function parseTrackLine(line: string): TrackLine {
  const out: TrackLine = {};
  for (const m of line.matchAll(/(\w+)=("([^"]*)"|'([^']*)'|(\S+))/g)) {
    const k = m[1], v = m[3] ?? m[4] ?? m[5] ?? '';
    if (k === 'name') out.name = v;
    else if (k === 'description') out.description = v;
    else if (k === 'color' || k === 'altColor') { const c = rgbOf(v); if (c) out[k] = c; }
    else if (k === 'viewLimits') { const [a, b] = v.split(':').map(Number); if (Number.isFinite(a) && Number.isFinite(b) && b > a) out.viewLimits = [a, b]; }
    else if (k === 'autoScale') out.autoScale = !/^(off|false|0)$/i.test(v);
    else if (k === 'graphType') out.graphType = v;
    else if (k === 'db') out.db = v;
  }
  return out;
}
const rgbOf = (v: string) => { const p = v.split(',').map(Number); return p.length === 3 && p.every(x => x >= 0 && x <= 255) ? `rgb(${p.join(',')})` : /^#[0-9a-f]{6}$/i.test(v) ? v : null; };

/** Statistics of a sample of values (at most 200,000 kept, spread over the file). */
export function statsOf(values: ArrayLike<number>): SignalStats {
  const n = values.length;
  const step = Math.max(1, Math.floor(n / 200_000));
  const s: number[] = [];
  let integers = 0, zeros = 0, hundreds = 0, neg = 0;
  for (let i = 0; i < n; i += step) {
    const v = values[i];
    if (!Number.isFinite(v)) continue;
    s.push(v);
    if (Number.isInteger(v)) integers++;
    if (v === 0) zeros++;
    else if (v === 100) hundreds++;
    if (v < 0) neg++;
  }
  s.sort((a, b) => a - b);
  const q = (p: number) => (s.length ? s[Math.min(s.length - 1, Math.max(0, Math.round(p * (s.length - 1))))] : 0);
  const m = s.length || 1;
  return { n: s.length, min: s[0] ?? 0, max: s[s.length - 1] ?? 0, p005: q(0.005), p995: q(0.995), median: q(0.5), integers: integers / m, zeros: zeros / m, hundreds: hundreds / m, zeroOrHundred: (zeros + hundreds) / m, negative: neg / m, spread: (q(0.75) - q(0.25)) / 1.349 };
}

/** a round bound at or above x: 1, 2, 2.5, 5 × 10^k */
export function niceCeil(x: number): number {
  if (!(x > 0)) return 1;
  const e = Math.pow(10, Math.floor(Math.log10(x))), f = x / e;
  return (f <= 1 ? 1 : f <= 2 ? 2 : f <= 2.5 ? 2.5 : f <= 5 ? 5 : 10) * e;
}

/** The kind of experiment a file holds, told from its values (and its name, for methylation and p-values). */
export function signalProfile(stats: SignalStats, name: string, track: TrackLine = {}): SignalProfile {
  const n = name.toLowerCase();
  const methName = /meth|cpg|bismark|5mc|5hmc|beta|\bpct\b|percent/.test(n);
  const pName = /pval|p_val|qval|q_val|log10|fdr|-log|mlog/.test(n);
  const signed = stats.negative > 0.001;
  const base = (): SignalProfile => {
    if (!signed && stats.min >= 0 && stats.max <= 1 && stats.integers < 0.98) return { kind: 'fraction', label: 'fraction 0–1 (methylation β, allele fraction…)', fixed: [0, 1], diverging: false, why: 'every value between 0 and 1, not only 0 and 1' };
    // a percentage: methylation calls pile up at both 0 and 100 (zeros alone are a depth's or a CPM's gaps); whole numbers
    // that never reach 100 are counts, whatever the name
    const wholeBelow100 = stats.integers >= 0.98 && stats.hundreds === 0;
    const pileUp = stats.zeros >= 0.05 && stats.hundreds >= 0.05 && stats.zeroOrHundred >= 0.3;
    if (!signed && stats.min >= 0 && stats.max <= 100 && stats.max > 1 && !wholeBelow100 && (methName || pileUp)) return { kind: 'percent', label: 'percentage 0–100 (methylation…)', fixed: [0, 100], diverging: false, why: methName ? 'every value between 0 and 100, a name saying methylation' : `every value between 0 and 100, ${Math.round(stats.zeros * 100)} % of them exactly 0 and ${Math.round(stats.hundreds * 100)} % exactly 100` };
    if (signed) {
      const bound = Math.max(Math.abs(stats.p005), Math.abs(stats.p995));
      // a log2 ratio: both signs, centred on 0, within a few units, the bulk tight around 0 (CNV log2 ratios: a noise
      // of 0.1–0.3); a z-score or a conservation score spreads around 1 or more
      if (Math.abs(stats.median) < 0.5 && bound <= 8 && stats.negative > 0.05 && stats.negative < 0.95 && stats.spread < 0.6) {
        const b = Math.max(1, niceCeil(bound));
        return { kind: 'log2', label: `log2 ratio (CNV, fold change), ±${b}`, fixed: [-b, b], diverging: true, why: `both signs around 0 (median ${stats.median.toFixed(2)}), 99 % of values within ±${bound.toFixed(2)}` };
      }
      return { kind: 'signed', label: 'signed score (z-score, conservation…)', fixed: null, diverging: true, why: `values of both signs, spread ${stats.spread.toFixed(2)} (wider than a log2 ratio's noise)` };
    }
    if (pName) return { kind: 'pvalue', label: '−log10 p-value / q-value', fixed: null, diverging: false, why: 'positive values, a name saying p-value' };
    if (stats.integers >= 0.98) return { kind: 'counts', label: 'counts (read depth, coverage…)', fixed: null, diverging: false, why: 'positive whole numbers' };
    return { kind: 'positive', label: 'positive signal (CPM, fold enrichment…)', fixed: null, diverging: false, why: 'positive values' };
  };
  const p = base();
  if (track.viewLimits) return { ...p, fixed: track.viewLimits, diverging: track.viewLimits[0] < 0, why: `${p.why}; the file's track line sets viewLimits=${track.viewLimits.join(':')}` };
  if (track.autoScale === true && p.fixed) return { ...p, fixed: null, why: `${p.why}; the file's track line asks for autoScale` };
  return p;
}

// ---------------------------------------------------------------- the genome build

/** The build a track line's db= names (UCSC's names, or GRC's), null when it names none. */
export function buildOfDb(db: string | undefined): AssemblyCall | null {
  if (!db) return null;
  if (/^(hg38|grch38)$/i.test(db)) return { build: 'GRCh38', note: `its track line says db=${db}` };
  if (/^(hg19|grch37|b37|hs37d5)$/i.test(db)) return { build: 'GRCh37', note: `its track line says db=${db}` };
  if (/^(hs1|chm13|t2t)/i.test(db)) return { build: null, other: 'T2T-CHM13', note: `its track line says db=${db}` };
  if (/^hg18$/i.test(db)) return { build: null, other: 'NCBI36 (hg18)', note: `its track line says db=${db}` };
  return { build: null, other: db, note: `its track line says db=${db}` };
}

/**
 * The build a signal file is on: a bigWig's chromosome lengths first (the file's own), else its track line's db=; null
 * when neither tells (a bedGraph has no lengths).
 */
export function signalBuild(lengths: { name: string; length: number }[] | null, track: TrackLine): AssemblyCall | null {
  const byLen = lengths?.length ? assemblyOfHeader('', lengths) : null;
  return byLen ?? buildOfDb(track.db);
}

/**
 * Whether a signal file is on another build than the page's, in words (null when it is on it, or does not tell): drawn
 * there, its values would sit at the wrong places.
 */
export function signalBuildMismatch(info: Pick<SignalInfo, 'asm'>, build: string): string | null {
  const a = info.asm;
  if (!a || build === 'custom') return null;
  if (a.build ? a.build === build : !a.other) return null;
  return `on ${a.build ?? a.other} (${a.note}), not on ${build}, the page's build: its values are not at their places`;
}

// ---------------------------------------------------------------- windows

const lowerBound = (a: Int32Array, x: number, lo = 0, hi = a.length) => { while (lo < hi) { const m = (lo + hi) >> 1; if (a[m] < x) lo = m + 1; else hi = m; } return lo; };

/**
 * A window's intervals as they are, or merged into bins of `res` bases past MAX_RAW of them (each bin its intervals'
 * min, max and length-weighted mean). `sMin` / `sMax` the intervals' own extremes when they are summaries already.
 */
export function windowOf(chrom: string, start: number, end: number, res: number, starts: Int32Array, ends: Int32Array, vals: Float32Array, sMin?: Float32Array, sMax?: Float32Array, binnedIn = false): SignalWindow {
  // intervals sorted by start that end past `start`: the first is found by the largest end before it (ends are sorted too: bedGraph intervals do not overlap)
  let a = lowerBound(ends, start + 1);
  const b = lowerBound(starts, end);
  if (a > b) a = b;
  const n = b - a;
  if (n <= MAX_RAW) {
    const v = vals.subarray(a, b);
    return { chrom, start, end, starts: starts.subarray(a, b), ends: ends.subarray(a, b), mean: v, min: sMin ? sMin.subarray(a, b) : v, max: sMax ? sMax.subarray(a, b) : v, binned: binnedIn };
  }
  const bin = Math.max(1, Math.floor(res)), first = Math.floor(Math.max(start, starts[a]) / bin), last = Math.floor((Math.min(end, ends[b - 1]) - 1) / bin);
  const m = Math.max(0, last - first + 1);
  const bs = new Int32Array(m), be = new Int32Array(m), mn = new Float32Array(m).fill(Infinity), mx = new Float32Array(m).fill(-Infinity), sum = new Float64Array(m), cov = new Float64Array(m);
  for (let i = a; i < b; i++) {
    const s = Math.max(starts[i], start), e = Math.min(ends[i], end);
    if (e <= s) continue;
    const lo = sMin ? sMin[i] : vals[i], hi = sMax ? sMax[i] : vals[i];
    for (let k = Math.floor(s / bin); k * bin < e; k++) {
      const j = k - first;
      if (j < 0 || j >= m) continue;
      const ov = Math.min(e, (k + 1) * bin) - Math.max(s, k * bin);
      if (lo < mn[j]) mn[j] = lo;
      if (hi > mx[j]) mx[j] = hi;
      sum[j] += vals[i] * ov; cov[j] += ov;
    }
  }
  let k = 0;
  const mean = new Float32Array(m);
  for (let j = 0; j < m; j++) {
    if (!(cov[j] > 0)) continue;
    bs[k] = (first + j) * bin; be[k] = (first + j + 1) * bin; mn[k] = mn[j]; mx[k] = mx[j]; mean[k] = sum[j] / cov[j]; k++;
  }
  return { chrom, start, end, starts: bs.subarray(0, k), ends: be.subarray(0, k), mean: mean.subarray(0, k), min: mn.subarray(0, k), max: mx.subarray(0, k), binned: true };
}

/** Growing typed arrays of intervals. */
class Columns {
  starts = new Int32Array(1024); ends = new Int32Array(1024); vals = new Float32Array(1024); n = 0;
  push(s: number, e: number, v: number) {
    if (this.n === this.starts.length) {
      const g = (x: any, C: any) => { const y = new C(x.length * 2); y.set(x); return y; };
      this.starts = g(this.starts, Int32Array); this.ends = g(this.ends, Int32Array); this.vals = g(this.vals, Float32Array);
    }
    this.starts[this.n] = s; this.ends[this.n] = e; this.vals[this.n] = v; this.n++;
  }
  done() { return { starts: this.starts.subarray(0, this.n), ends: this.ends.subarray(0, this.n), vals: this.vals.subarray(0, this.n) }; }
}
/** sorts a contig's intervals by start when the file was not (a bedGraph is usually sorted) */
function sortColumns(c: { starts: Int32Array; ends: Int32Array; vals: Float32Array }) {
  for (let i = 1; i < c.starts.length; i++) if (c.starts[i] < c.starts[i - 1]) {
    const idx = Array.from(c.starts.keys()).sort((x, y) => c.starts[x] - c.starts[y]);
    return { starts: Int32Array.from(idx, i => c.starts[i]), ends: Int32Array.from(idx, i => c.ends[i]), vals: Float32Array.from(idx, i => c.vals[i]) };
  }
  return c;
}

/** one bedGraph data line: chrom, start, end, value (null when not one) */
function rowOf(line: string): [string, number, number, number] | null {
  if (!line || line.charCodeAt(0) === 35 /* # */ || line.startsWith('track') || line.startsWith('browser')) return null;
  const t = line.split(/\t| +/);
  if (t.length < 4) return null;
  const s = +t[1], e = +t[2], v = +t[3];
  if (!Number.isFinite(s) || !Number.isFinite(e) || e <= s || !Number.isFinite(v)) return null;
  return [t[0], s, e, v];
}

/** Whether a `.bed` (plain or gzipped) is a bedGraph: a `track type=bedGraph` line, or its first rows of 4 columns with a number in the 4th. */
export async function isBedGraph(file: Blob, name: string): Promise<boolean> {
  const gz = await isGzipped(file, name);
  let rows = 0, numeric = 0;
  // the first MB is enough; a gzipped file cut there ends in a truncated stream: what was read until then counts
  try {
    for await (const batch of readLineBatches(file.slice(0, 1 << 20), gz)) for (const line of batch) {
      if (/^track\b/.test(line)) return /type=bedGraph/i.test(line);
      if (!line || line.startsWith('#') || line.startsWith('browser')) continue;
      const t = line.split(/\t| +/);
      rows++;
      if (t.length === 4 && Number.isFinite(+t[1]) && Number.isFinite(+t[2]) && t[3] !== '' && Number.isFinite(+t[3])) numeric++;
      if (rows >= 200) return numeric === rows;
    }
  } catch { /* the cut */ }
  return rows > 0 && numeric === rows;
}

export interface SignalFile { info: SignalInfo; window(chrom: string, start: number, end: number, resolution: number, signal?: AbortSignal): Promise<SignalWindow | null>;
  /** the file it was opened from (handed on as it is: the CNVs page reads a bedGraph of log2 ratios itself) */
  source?: File }

/** A bedGraph read whole. */
async function openWhole(file: File, name: string): Promise<SignalFile> {
  const gz = await isGzipped(file, name);
  const by = new Map<string, Columns>();
  let track: TrackLine = {}, total = 0, lastChrom = '', cur: Columns | null = null;
  for await (const batch of readLineBatches(file, gz)) {
    for (const line of batch) {
      if (line.startsWith('track')) { track = parseTrackLine(line); continue; }
      const r = rowOf(line);
      if (!r) continue;
      if (r[0] !== lastChrom) { lastChrom = r[0]; cur = by.get(r[0]) ?? null; if (!cur) by.set(r[0], cur = new Columns()); }
      cur!.push(r[1], r[2], r[3]);
      if (++total > SIGNAL_WHOLE_MAX) throw new Error(`more than ${SIGNAL_WHOLE_MAX.toLocaleString('en-US')} intervals: bgzip it and index it to read it by region (sort -k1,1 -k2,2n ${name} | bgzip > ${name.replace(/\.gz$/i, '')}.gz && tabix -p bed ${name.replace(/\.gz$/i, '')}.gz)`);
    }
  }
  if (!total) throw new Error('no bedGraph row (chrom, start, end, value)');
  const data = new Map([...by].map(([c, col]) => [c, sortColumns(col.done())]));
  const all = new Float32Array(total);
  { let k = 0; for (const d of data.values()) { all.set(d.vals, k); k += d.vals.length; } }
  const stats = statsOf(all), names = [...data.keys()];
  const info: SignalInfo = { file: name, format: 'bedgraph', mode: 'whole', intervals: total, contigs: names, track, stats, profile: signalProfile(stats, `${name} ${track.name ?? ''}`, track), asm: signalBuild(null, track) };
  return {
    info,
    async window(chrom, start, end, res) {
      const c = resolveContig(names, chrom);
      const d = c ? data.get(c) : null;
      if (!d) return null;
      return windowOf(chrom, start, end, res, d.starts, d.ends, d.vals);
    },
  };
}

/** A bgzipped bedGraph with its tabix index: read by region, in tiles. */
async function openTabix(file: File, index: File, name: string): Promise<SignalFile> {
  const tbx = new TabixIndexedFile({ filehandle: handleOf(file), ...(/\.csi$/i.test(index.name) ? { csiFilehandle: handleOf(index) } : { tbiFilehandle: handleOf(index) }) });
  const names: string[] = (await tbx.getMetadata()).refIdToName ?? [];
  const header = await tbx.getHeader();
  const tl = header.split('\n').find(l => l.startsWith('track'));
  const track = tl ? parseTrackLine(tl) : {};
  const tiles = new Map<string, Promise<{ starts: Int32Array; ends: Int32Array; vals: Float32Array }>>();
  const tile = (c: string, t: number) => {
    const key = `${c}|${t}`;
    let p = tiles.get(key);
    if (!p) {
      const col = new Columns();
      p = tbx.getLines(c, t * TABIX_TILE, (t + 1) * TABIX_TILE, (line: string) => { const r = rowOf(line); if (r) col.push(r[1], r[2], r[3]); }).then(() => sortColumns(col.done()));
      tiles.set(key, p);
      p.catch(() => tiles.delete(key));
    }
    return p;
  };
  // the profile from the first rows of the first contigs, wherever they lie (up to 50,000 a contig, 200,000 in all): a
  // contig is read from its start and the reading stopped once enough rows came
  const sample: number[] = [];
  for (const c of names.slice(0, 6)) {
    const ctl = new AbortController(), before = sample.length;
    await tbx.getLines(c, 0, 1 << 29, { signal: ctl.signal, lineCallback: (line: string) => { const r = rowOf(line); if (r) sample.push(r[3]); if (sample.length - before >= 50_000) ctl.abort(); } }).catch(() => {});
    if (sample.length >= 200_000) break;
  }
  const stats = statsOf(sample);
  const info: SignalInfo = { file: name, format: 'bedgraph', mode: 'tabix', intervals: null, contigs: names, track, stats, profile: signalProfile(stats, `${name} ${track.name ?? ''}`, track), asm: signalBuild(null, track) };
  return {
    info,
    async window(chrom, start, end, res) {
      const c = resolveContig(names, chrom);
      if (!c) return null;
      const t0 = Math.floor(start / TABIX_TILE);
      const parts = await Promise.all(Array.from({ length: Math.floor((end - 1) / TABIX_TILE) - t0 + 1 }, (_, k) => tile(c, t0 + k)));
      // a tile holds every interval reaching into it: past the first tile, those starting before it are the previous tile's
      const from = parts.map((p, i) => (i ? lowerBound(p.starts, (t0 + i) * TABIX_TILE) : 0));
      const n = parts.reduce((t, p, i) => t + p.starts.length - from[i], 0);
      const s = new Int32Array(n), e = new Int32Array(n), v = new Float32Array(n);
      let k = 0;
      parts.forEach((p, i) => { s.set(p.starts.subarray(from[i]), k); e.set(p.ends.subarray(from[i]), k); v.set(p.vals.subarray(from[i]), k); k += p.starts.length - from[i]; });
      return windowOf(chrom, start, end, res, s, e, v);
    },
  };
}

/** A bigWig: its index and its zoom levels. */
async function openBigWig(file: File, name: string): Promise<SignalFile> {
  const bw = new BigWig({ filehandle: handleOf(file) });
  const h = await bw.getHeader();
  const names = Object.keys(h.refsByName);
  // the profile from the file's own summary (min, max) and a sample of its raw values (zoom levels average them, which
  // narrows their spread): a coarse zoom of the first contigs says where the data lies, and up to 8 stretches of
  // 50 kb spread over it are read at base resolution
  const sample: number[] = [];
  for (const c of names.slice(0, 4)) {
    const len = h.refsByNumber[h.refsByName[c]]?.length ?? 0;
    if (!len) continue;
    const z = await bw.getFeaturesAsArrays(c, 0, len, { basesPerSpan: Math.max(1, len / 2000) }).catch(() => null);
    if (!z || !z.starts.length) continue;
    const picks = Array.from({ length: Math.min(8, z.starts.length) }, (_, i) => z.starts[Math.floor(((i + 0.5) * z.starts.length) / Math.min(8, z.starts.length))]);
    for (const at of picks) {
      const r = await bw.getFeaturesAsArrays(c, at, at + 50_000).catch(() => null);
      if (r) for (const v of r.scores) sample.push(v);
    }
    if (sample.length > 100_000) break;
  }
  const st = statsOf(sample);
  const ts = h.totalSummary;
  const stats: SignalStats = ts && Number.isFinite(ts.scoreMin) && Number.isFinite(ts.scoreMax) && ts.basesCovered > 0
    ? { ...st, min: ts.scoreMin, max: ts.scoreMax, negative: ts.scoreMin < 0 ? Math.max(st.negative, 0.002) : 0 } : st;
  // the build from the chromosomes' lengths in its header (a bigWig has no track line)
  const lengths = names.map(n => ({ name: n, length: h.refsByNumber[h.refsByName[n]]?.length ?? 0 })).filter(x => x.length > 0);
  const info: SignalInfo = { file: name, format: 'bigwig', mode: 'bigwig', intervals: null, contigs: names, track: {}, stats, profile: signalProfile(stats, name), asm: signalBuild(lengths, {}) };
  return {
    info,
    async window(chrom, start, end, res, signal) {
      const c = resolveContig(names, chrom);
      if (!c) return null;
      const r = await bw.getFeaturesAsArrays(c, Math.max(0, start), end, { basesPerSpan: Math.max(1, res), signal });
      return r.isSummary
        ? windowOf(chrom, start, end, res, r.starts, r.ends, r.scores, r.minScores, r.maxScores, true)
        : windowOf(chrom, start, end, res, r.starts, r.ends, r.scores);
    },
  };
}

/** A window's intervals packed for an exported page: starts, ends (Int32), mean, min, max (Float32), 20 bytes an interval. */
export function packSignal(w: SignalWindow): Uint8Array {
  const n = w.starts.length, buf = new ArrayBuffer(n * 20), i32 = new Int32Array(buf, 0, n * 2), f32 = new Float32Array(buf, n * 8, n * 3);
  i32.set(w.starts, 0); i32.set(w.ends, n); f32.set(w.mean, 0); f32.set(w.min, n); f32.set(w.max, 2 * n);
  return new Uint8Array(buf);
}
export function unpackSignal(bytes: Uint8Array): { starts: Int32Array; ends: Int32Array; mean: Float32Array; min: Float32Array; max: Float32Array } {
  const b = bytes.slice().buffer, n = bytes.length / 20;
  return { starts: new Int32Array(b, 0, n), ends: new Int32Array(b, n * 4, n), mean: new Float32Array(b, n * 8, n), min: new Float32Array(b, n * 12, n), max: new Float32Array(b, n * 16, n) };
}

/** Opens a bedGraph (whole, or by region with its index) or a bigWig. */
export async function openSignal(file: File, index?: File | null): Promise<SignalFile> {
  const s = BIGWIG_EXT.test(file.name) ? await openBigWig(file, file.name) : index ? await openTabix(file, index, file.name) : await openWhole(file, file.name);
  return { ...s, source: file };
}
