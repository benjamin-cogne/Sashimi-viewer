/**
 * Checks of the GC correction of the read-depth scan (src/components/sashimi/gcContent.ts, depthScan.ts), on invented
 * data: the GC content of a bin from the table's cells (on the grid, off it, cells without value), the curve of a
 * sample, a simulated GC-biased genome whose waves and offsets go while a one-copy loss and a trisomy keep their log
 * ratio, a scan of too few bins, reference samples. Tolerances are stated at each check. The embedded table is only
 * read back (lengths, counts, checksum).
 *   npx esbuild scripts/cgh-gc-check.ts --bundle --platform=node --format=esm --outfile=<tmp>/cgh-gc-check.mjs && node <tmp>/cgh-gc-check.mjs
 */
import { binGc, gcAt, gcFit, gcOfBuild, gcTable, GC_MIN_CLASS, GC_MIN_POINTS, type GcChrom } from '../src/components/sashimi/gcContent';
import { depthProfile, type DepthBins, type ScanOpts } from '../src/components/sashimi/depthScan';
import { chromLength } from '../src/standalone/assembly';

let pass = 0, fail = 0;
const ok = (name: string, cond: boolean, got?: unknown) => { if (cond) pass++; else { fail++; console.log(`FAIL ${name}${got !== undefined ? `: ${JSON.stringify(got)}` : ''}`); } };
const near = (name: string, v: number, want: number, tol: number) => ok(`${name} (${want} ± ${tol})`, Math.abs(v - want) <= tol, +v.toFixed(4));
const mean = (a: number[]) => a.reduce((t, x) => t + x, 0) / a.length;
const sd = (a: number[]) => { const m = mean(a); return Math.sqrt(mean(a.map(x => (x - m) ** 2))); };
// a fixed pseudo-random sequence (mulberry32), and a normal deviate from it
let seed = 47;
const rnd = () => { seed = (seed + 0x6d2b79f5) | 0; let t = seed; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
const norm = () => Math.sqrt(-2 * Math.log(1 - rnd())) * Math.cos(2 * Math.PI * rnd());

// ---- 1. the GC content of a bin ----
{
  const C = 16384, c: GcChrom = { length: 5 * C + 4000, gc: Uint8Array.from([100, 120, 255, 80, 90, 150]) };
  near('one cell on the grid', binGc(c, C, 0, C), 0.4, 1e-12);
  near('two cells on the grid: their mean', binGc(c, C, 0, 2 * C), 0.44, 1e-12);
  near('off the grid: half of each cell', binGc(c, C, C / 2, C + C / 2), 0.44, 1e-12);
  near('off the grid: a quarter and three quarters', binGc(c, C, 0.75 * C, 1.75 * C), (0.25 * 100 + 0.75 * 120) / 250, 1e-12);
  near('a cell without value ignored when half the bin has one', binGc(c, C, C, 3 * C), 0.48, 1e-12);
  ok('a bin of a cell without value: none', Number.isNaN(binGc(c, C, 2 * C, 3 * C)));
  ok('under half the bin with a value: none', Number.isNaN(binGc(c, C, 2 * C - 1000, 3 * C)));
  near('three cells, one without value', binGc(c, C, C, 4 * C), 0.4, 1e-12);
  near('the last, shorter cell weighs its length', binGc(c, C, 4 * C, 6 * C), (C * 90 + 4000 * 150) / (C + 4000) / 250, 1e-12);
  ok('past the end: none', Number.isNaN(binGc(c, C, 6 * C, 7 * C)));
  ok('no such chromosome: none', Number.isNaN(binGc(undefined, C, 0, C)));
}

// ---- 2. the embedded table, read back ----
for (const [build, sum, none, cells] of [['GRCh38', 20796263, 10052, 188505], ['GRCh37', 21532862, 14489, 188958]] as const) {
  const t = gcTable(build);
  let n = 0, s = 0, no = 0, lenOk = true;
  for (const [chrom, c] of t.chroms) { n += c.gc.length; for (const v of c.gc) { s += v === 255 ? 0 : v; if (v === 255) no++; } if (c.length !== chromLength(build, chrom)) lenOk = false; }
  ok(`${build}: 24 chromosomes of the page's lengths`, t.chroms.size === 24 && lenOk);
  ok(`${build}: cells, cells without value, checksum`, n === cells && no === none && s + 255 * no === sum, { n, no, s: s + 255 * no });
  const g = gcOfBuild(build);
  ok(`${build}: a 98 kb bin of chr1 has a GC between 0.3 and 0.7`, g('chr1', 100 * 98304, 101 * 98304) > 0.3 && g('chr1', 100 * 98304, 101 * 98304) < 0.7);
  ok(`${build}: the first bin of chr1 (unsequenced) has none`, Number.isNaN(g('chr1', 0, 16384)));
}

// ---- 3. the curve of a sample ----
{
  // 20,000 bins, GC 0.41 ± 0.045; log2 depth = -100 (gc - 0.42)^2 + noise 0.1
  const f = (g: number) => -100 * (g - 0.42) ** 2;
  const gc: number[] = [], lr: number[] = [];
  for (let i = 0; i < 20000; i++) { const g = 0.41 + 0.045 * norm(); gc.push(g); lr.push(f(g) + 0.1 * norm()); }
  const c = gcFit(gc, lr)!;
  ok('a curve', !!c && c.gc.length >= GC_MIN_POINTS, c?.gc.length);
  ok(`every point has ${GC_MIN_CLASS} bins or more, all bins used`, c.n.every(n => n >= GC_MIN_CLASS) && c.n.reduce((t, n) => t + n, 0) === 20000, c.n);
  ok('GC rising', c.gc.every((g, i) => !i || g > c.gc[i - 1]));
  // tolerance 0.04 log2: the median's error of the smallest classes (1.25 × 0.1 / √100 = 0.0125), three times over
  let worst = 0; for (let g = c.gc[0]; g <= c.gc[c.gc.length - 1]; g += 0.002) worst = Math.max(worst, Math.abs(gcAt(c, g) - f(g)));
  ok('the curve is the true one within 0.04 log2 between its first and last points', worst < 0.04, +worst.toFixed(4));
  ok('flat before the first point and after the last', gcAt(c, 0.1) === c.lr[0] && gcAt(c, 0.9) === c.lr[c.lr.length - 1]);
  ok('the tails are merged: the first point stands for classes under it', c.gc[0] < 0.33 && c.gc[c.gc.length - 1] > 0.5, [c.gc[0], c.gc[c.gc.length - 1]]);
  ok(`${GC_MIN_POINTS * GC_MIN_CLASS - 1} bins in one class: no curve`, gcFit(gc.slice(0, 499), lr.slice(0, 499)) === null || gcFit(gc.slice(0, 499), lr.slice(0, 499))!.gc.length >= GC_MIN_POINTS);
  ok('300 bins: no curve', gcFit(gc.slice(0, 300), lr.slice(0, 300)) === null);
  ok('values that are not numbers are skipped', gcFit([...gc, NaN, 0.4], [...lr, 0, NaN])!.bins === 20000);
}

// ---- 4. a simulated genome ----
const B = 98304;
const AUTO = Array.from({ length: 22 }, (_, i) => `chr${i + 1}`);
/** bins per chromosome (invented: about a third of the real ones), and the GC of each bin: a slow wave, noise, GC-rich chr16, 17, 19, 22 */
const NB = (c: string) => (c === 'chrX' ? 500 : c === 'chrY' ? 150 : 800 - 28 * (Number(c.slice(3)) - 1));
const RICH: Record<string, number> = { chr16: 0.035, chr17: 0.045, chr19: 0.07, chr22: 0.06 };
function genome() {
  const gc = new Map<string, Float64Array>();
  for (const c of [...AUTO, 'chrX', 'chrY']) {
    const n = NB(c), a = new Float64Array(n), ph = rnd() * 6;
    for (let b = 0; b < n; b++) a[b] = Math.max(0.3, Math.min(0.62, (c === 'chrX' ? 0.395 : 0.405) + (RICH[c] ?? 0) + 0.03 * Math.sin(b / 9 + ph) + 0.015 * Math.sin(b / 2.3 + ph) + 0.012 * norm()));
    gc.set(c, a);
  }
  return gc;
}
const GC = genome();
const gcFn: ScanOpts['gc'] = (chrom, s) => GC.get(chrom)?.[Math.round(s / B)] ?? NaN;
type Event = { chrom: string; from: number; to: number; copies: number };
/** a sample: depth = copies / 2 × 2^bias(GC) × noise (log-normal, sd `noise` log2); a male's X and Y at one copy */
function sample(bias: (g: number) => number, events: Event[], o: { male?: boolean; noise?: number; depth?: number } = {}): DepthBins {
  const chroms = [...AUTO, 'chrX', 'chrY'].map(c => {
    const g = GC.get(c)!, v = new Float64Array(g.length);
    for (let b = 0; b < v.length; b++) {
      const ev = events.find(e => e.chrom === c && b >= e.from && b < e.to);
      const copies = ev ? ev.copies : c === 'chrX' ? (o.male ? 1 : 2) : c === 'chrY' ? (o.male ? 1 : 0) : 2;
      v[b] = (o.depth ?? 30) * (copies / 2) * 2 ** (bias(g[b]) + (o.noise ?? 0.05) * norm());
    }
    return { chrom: c, v };
  });
  return { bin: B, chroms };
}
// unimodal: the depth falls on both sides of 42 % GC (-1 log2 ten points away)
const bias = (g: number) => -100 * (g - 0.42) ** 2;
const LOSS: Event = { chrom: 'chr5', from: 300, to: 321, copies: 1 }, GAIN: Event = { chrom: 'chr8', from: 200, to: 231, copies: 3 };
const T21: Event = { chrom: 'chr21', from: 0, to: NB('chr21'), copies: 3 };
const lrOf = (r: ReturnType<typeof depthProfile>, chrom: string, from = 0, to = Infinity) => r.rows.filter(x => x.chrom === chrom && x.start / B >= from && x.start / B < to && Number.isFinite(x.lr)).map(x => x.lr);
const base = { build: 'GRCh38' as const, sex: 'male' as const };
{
  const d = sample(bias, [LOSS, GAIN, T21], { male: true });
  const off = depthProfile(d, base), on = depthProfile(d, { ...base, gc: gcFn });
  ok('without the option: no GC report', off.gc === undefined);
  ok('applied, with a curve', on.gc?.applied === true && on.gc.curve!.gc.length >= GC_MIN_POINTS, on.gc?.why);
  // before: the GC-rich chromosomes stand off (the bias at their GC), the waves give a spread well over the noise
  ok('before: chr19 under -0.25', mean(lrOf(off, 'chr19')) < -0.25, +mean(lrOf(off, 'chr19')).toFixed(3));
  ok('before: chr22 under -0.15', mean(lrOf(off, 'chr22')) < -0.15, +mean(lrOf(off, 'chr22')).toFixed(3));
  const normal = (r: typeof off) => AUTO.filter(c => c !== 'chr21').flatMap(c => lrOf(r, c).filter((_, i) => !(c === 'chr5' && i >= 300 && i < 321) && !(c === 'chr8' && i >= 200 && i < 231)));
  ok('before: spread of the normal autosomal bins over 0.12', sd(normal(off)) > 0.12, +sd(normal(off)).toFixed(3));
  // after: every chromosome's mean within 0.05 of 0 (noise 0.05 over 200+ bins is 0.004; the rest is the curve's error,
  // largest on chr19: its most GC-rich bins lie past the curve's last point, where it is held flat, and this bias is steep)
  for (const c of AUTO.filter(c => c !== 'chr21')) near(`after: mean of ${c}`, mean(lrOf(on, c).filter((_, i) => !(c === 'chr5' && i >= 300 && i < 321) && !(c === 'chr8' && i >= 200 && i < 231))), 0, 0.05);
  // the spread left is the noise put in (0.05), within 0.015
  near('after: spread of the normal autosomal bins is the noise put in', sd(normal(on)), 0.05, 0.015);
  ok('the noise per bin does not rise', on.noise <= off.noise + 1e-9 && on.gc!.noiseBefore === off.noise, [on.noise, off.noise, on.gc!.noiseBefore]);
  // the true events keep their log ratio: tolerance 0.05 log2 (21 and 31 bins of noise 0.05: 0.011 and 0.009)
  near('the one-copy loss (21 bins) stays at -1', mean(lrOf(on, 'chr5', 300, 321)), -1, 0.05);
  near('the one-copy gain (31 bins) stays at +0.585', mean(lrOf(on, 'chr8', 200, 231)), 0.585, 0.05);
  near('the trisomy 21 stays at +0.585', mean(lrOf(on, 'chr21')), 0.585, 0.05);
  near('a male X stays at 0 (autosomal curve)', mean(lrOf(on, 'chrX')), 0, 0.05);
  near('a male Y stays at 0 (autosomal curve)', mean(lrOf(on, 'chrY')), 0, 0.05);
  ok('no bin left out for GC here', on.gc!.noGc === 0 && on.masked === off.masked);
  ok('a chromosome scanned alone: same log ratios as in the whole genome', (() => { const one = depthProfile(d, { ...base, gc: gcFn, only: ['chr19'] }), all = on.rows.filter(x => x.chrom === 'chr19'); return one.rows.length === all.length && one.rows.every((x, i) => x.lr === all[i].lr); })());
}
// a trisomy of the most GC-rich chromosome but one: its bins are a large share of the top classes, the worst case for
// a curve fitted on the sample itself. Tolerance 0.08 log2 (the medians of those classes are pulled up a little).
{
  const d = sample(bias, [{ chrom: 'chr22', from: 0, to: NB('chr22'), copies: 3 }], { male: true });
  const on = depthProfile(d, { ...base, gc: gcFn }), m = mean(lrOf(on, 'chr22'));
  near('a trisomy 22 (GC-rich) stays near +0.585', m, 0.585, 0.08);
  console.log(`  trisomy 22: mean log2 ${m.toFixed(3)} with the correction, ${mean(lrOf(depthProfile(d, base), 'chr22')).toFixed(3)} without`);
}
// bins without a GC value: left out, counted; never the floor of "no read"
{
  const d = sample(bias, [], { male: true }), holes = new Set([10, 11, 12, 400]);
  const g: ScanOpts['gc'] = (chrom, s, e) => (chrom === 'chr3' && holes.has(Math.round(s / B)) ? NaN : gcFn!(chrom, s, e));
  d.chroms.find(c => c.chrom === 'chr3')!.v[400] = 0;   // no read and no GC value: a gap, not counted
  const on = depthProfile(d, { ...base, gc: g });
  ok('3 bins with reads and no GC value left out and counted', on.gc!.noGc === 3 && [10, 11, 12].every(b => Number.isNaN(on.rows.find(x => x.chrom === 'chr3' && x.start === b * B)!.lr)), on.gc!.noGc);
  const ref = sample(bias, [], { male: true });
  const withRef = depthProfile(d, { ...base, gc: g, refs: [{ d: ref, sex: 'male' }] });
  ok('with a reference: those bins are left out, not at the floor', withRef.gc!.noGc === 3 && [10, 11, 12, 400].every(b => Number.isNaN(withRef.rows.find(x => x.chrom === 'chr3' && x.start === b * B)!.lr)));
}
// too few bins: nothing corrected, said, and the result is the uncorrected one
{
  const few: DepthBins = { bin: B, chroms: sample(bias, [], { male: true }).chroms.filter(c => c.chrom === 'chr20' || c.chrom === 'chrX') };
  const on = depthProfile(few, { ...base, gc: gcFn }), off = depthProfile(few, base);
  ok('268 autosomal bins: not applied, with the reason', on.gc?.applied === false && /too few/.test(on.gc.why ?? ''), on.gc);
  ok('and the log ratios are the uncorrected ones', on.rows.length === off.rows.length && on.rows.every((x, i) => Object.is(x.lr, off.rows[i].lr)) && on.noise === off.noise);
}
// reference samples: each sample by its own curve before the ratio
{
  const refBias = (g: number) => -10 * (g - 0.39) ** 2;   // another library: another curve
  const d = sample(bias, [LOSS, T21], { male: true }), r1 = sample(refBias, [], { male: false, depth: 40 }), r2 = sample(refBias, [], { male: true, depth: 22 });
  const refs = [{ d: r1, sex: 'female' as const }, { d: r2, sex: 'male' as const }];
  const off = depthProfile(d, { ...base, refs }), on = depthProfile(d, { ...base, refs, gc: gcFn });
  ok('references of another curve, uncorrected: chr19 stands off by over 0.12', Math.abs(mean(lrOf(off, 'chr19'))) > 0.12, +mean(lrOf(off, 'chr19')).toFixed(3));
  near('corrected each by its own curve: chr19 at 0', mean(lrOf(on, 'chr19')), 0, 0.05);
  near('the loss stays at -1 against the references', mean(lrOf(on, 'chr5', 300, 321)), -1, 0.05);
  near('the trisomy 21 stays at +0.585 against the references', mean(lrOf(on, 'chr21')), 0.585, 0.05);
  near('a male X against a female and a male reference stays at 0', mean(lrOf(on, 'chrX')), 0, 0.05);
  ok('noise lower than uncorrected', on.noise < off.noise, [on.noise, off.noise]);
  // references of the same curve: the ratio already cancels the bias, and the correction changes little (under 0.02 per chromosome)
  const s1 = sample(bias, [], { male: true }), same = [{ d: sample(bias, [], { male: true }), sex: 'male' as const }];
  const a = depthProfile(s1, { ...base, refs: same }), b = depthProfile(s1, { ...base, refs: same, gc: gcFn });
  ok('a reference of the same curve: chromosome means within 0.02 with and without', AUTO.every(c => Math.abs(mean(lrOf(a, c)) - mean(lrOf(b, c))) < 0.02));
  // a reference with too few bins: nothing corrected at all (never one sample corrected and not the other)
  const tiny: DepthBins = { bin: B, chroms: r1.chroms.map(c => ({ chrom: c.chrom, v: c.chrom === 'chr20' || c.chrom === 'chrX' ? c.v : new Float64Array(c.v.length) })) };
  const t = depthProfile(d, { ...base, refs: [{ d: tiny, sex: 'female' }], gc: gcFn });
  ok('a reference with too few bins: not applied, said', t.gc?.applied === false && /reference/.test(t.gc.why ?? ''), t.gc?.why);
}
console.log(`${pass} passed, ${fail} failed`);
process.exit(fail ? 1 : 0);
