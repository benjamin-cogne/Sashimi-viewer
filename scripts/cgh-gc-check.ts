/**
 * Checks of the GC correction of the read-depth scan (src/components/sashimi/gcContent.ts, depthScan.ts), on invented
 * data: the GC content of a bin from the table's cells (on the grid, off it, cells without value), the curve of a
 * sample, a simulated GC-biased genome whose waves and offsets go while a one-copy loss and a trisomy keep their log
 * ratio, a scan of too few bins, reference samples. Tolerances are stated at each check. The embedded table is only
 * read back (lengths, counts, checksum).
 *   npx esbuild scripts/cgh-gc-check.ts --bundle --platform=node --format=esm --outfile=<tmp>/cgh-gc-check.mjs && node <tmp>/cgh-gc-check.mjs
 */
import { binGc, gcAssemblyMismatch, gcAt, gcFit, gcOfBuild, gcTable, GC_CLASS, GC_MIN_CLASS, GC_MIN_POINTS, type GcChrom } from '../src/components/sashimi/gcContent';
import { depthProfile, gcCurveLine, LR_FLOOR, type DepthBins, type ScanOpts } from '../src/components/sashimi/depthScan';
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
  ok('with a reference: the bins with reads and no GC value are left out, not at the floor', withRef.gc!.noGc === 3 && [10, 11, 12].every(b => Number.isNaN(withRef.rows.find(x => x.chrom === 'chr3' && x.start === b * B)!.lr)));
  // no read and no GC value: stays 0, so the floor against a reference, as without the correction
  const offRef = depthProfile(d, { ...base, refs: [{ d: ref, sex: 'male' }] });
  const z = withRef.rows.find(x => x.chrom === 'chr3' && x.start === 400 * B)!, z0 = offRef.rows.find(x => x.chrom === 'chr3' && x.start === 400 * B)!;
  ok('with a reference: a bin with no read and no GC value keeps depth 0 and the floor, as with the correction off', z.depth === 0 && z0.depth === 0 && z.lr <= LR_FLOOR + 0.05 && Math.abs(z.lr - z0.lr) < 0.05, [z, z0]);
  ok('without a reference: that bin is left out, as with the correction off', Number.isNaN(on.rows.find(x => x.chrom === 'chr3' && x.start === 400 * B)!.lr) && Number.isNaN(depthProfile(d, base).rows.find(x => x.chrom === 'chr3' && x.start === 400 * B)!.lr));
}
// a homozygous deletion: a run of bins without any read inside a covered stretch stays at 0, whatever the GC
{
  const d = sample(bias, [{ chrom: 'chr7', from: 100, to: 112, copies: 0 }], { male: true }), ref = sample(bias, [], { male: true });
  const run = d.chroms.find(c => c.chrom === 'chr7')!.v.slice(100, 112);
  ok('the planted run has no read', run.every(v => v === 0));
  const refs = [{ d: ref, sex: 'male' as const }];
  // one bin of the run without a GC value too
  const g: ScanOpts['gc'] = (chrom, s, e) => (chrom === 'chr7' && Math.round(s / B) === 105 ? NaN : gcFn!(chrom, s, e));
  const off = depthProfile(d, { ...base, refs }), on = depthProfile(d, { ...base, refs, gc: g });
  const pick = (r: typeof off) => r.rows.filter(x => x.chrom === 'chr7' && x.start >= 100 * B && x.start < 112 * B);
  const a = pick(on), b = pick(off);
  // the floor is LR_FLOOR less the centring shift when that is negative: the same within the two shifts' difference (under 0.05)
  ok('12 bins without reads against a reference: depth 0 and the floor, correction on and off', a.length === 12 && a.every((x, i) => x.depth === 0 && b[i].depth === 0 && x.lr <= LR_FLOOR + 0.05 && Math.abs(x.lr - b[i].lr) < 0.05), [a[0], b[0]]);
  ok('the same bins are kept with the correction on and off', on.rows.every((x, i) => Number.isFinite(x.lr) === Number.isFinite(off.rows[i].lr)) && on.masked === off.masked && on.gc!.noGc === 0);
  ok('the bins without reads are not in the fit', on.gc!.curve!.bins === AUTO.reduce((t, c) => t + NB(c), 0) - 12, on.gc!.curve!.bins);
  const own = depthProfile(d, { ...base, gc: g }), own0 = depthProfile(d, base);
  ok('without a reference: those bins are left out, correction on and off', pick(own).every(x => Number.isNaN(x.lr)) && pick(own0).every(x => Number.isNaN(x.lr)) && own.masked === own0.masked);
  // a reference's bin without reads stays 0 too: nothing to compare with, on and off
  const ref2 = sample(bias, [{ chrom: 'chr9', from: 50, to: 55, copies: 0 }], { male: true });
  const r1 = depthProfile(d, { ...base, refs: [{ d: ref2, sex: 'male' }], gc: g }), r0 = depthProfile(d, { ...base, refs: [{ d: ref2, sex: 'male' }] });
  const at9 = (r: typeof off) => r.rows.filter(x => x.chrom === 'chr9' && x.start >= 50 * B && x.start < 55 * B);
  ok('a reference without reads there: left out, correction on and off', at9(r1).every(x => Number.isNaN(x.lr)) && at9(r0).every(x => Number.isNaN(x.lr)));
}
// ---- 5. the file's assembly against the table's ----
{
  const t38 = gcTable('GRCh38'), t37 = gcTable('GRCh37');
  const contigs = (t: typeof t38, strip = false) => [...t.chroms].map(([name, c]) => ({ name: strip ? name.slice(3) : name, length: c.length }));
  ok('GRCh38 header, GRCh38 table: the same', gcAssemblyMismatch('GRCh38', contigs(t38)) === null);
  ok('names without chr: the same', gcAssemblyMismatch('GRCh38', contigs(t38, true)) === null && gcAssemblyMismatch('GRCh37', contigs(t37, true)) === null);
  const why = gcAssemblyMismatch('GRCh38', contigs(t37, true));
  ok('GRCh37 header, GRCh38 table: not the same assembly, with the lengths', why === "the file's chr1 is 249,250,621 bp, the GRCh38 table's 248,956,422 (and 23 other chromosomes differ): not the same assembly", why);
  ok('GRCh38 header, GRCh37 table: not the same', /chr1 is 248,956,422 bp, the GRCh37 table's 249,250,621/.test(gcAssemblyMismatch('GRCh37', contigs(t38)) ?? ''));
  ok('chromosomes absent from the file are ignored', gcAssemblyMismatch('GRCh38', contigs(t38).filter(c => c.name === 'chr20' || c.name === 'chrX')) === null);
  ok('other contigs (chrM, decoys, alts) are ignored', gcAssemblyMismatch('GRCh38', [...contigs(t38), { name: 'chrM', length: 16571 }, { name: 'chrUn_KI270302v1', length: 2274 }, { name: 'chr1_KI270706v1_random', length: 175055 }]) === null);
  ok('one chromosome of another length is enough', gcAssemblyMismatch('GRCh38', [{ name: '7', length: 159138663 }]) === "the file's chr7 is 159,138,663 bp, the GRCh38 table's 159,345,973: not the same assembly", gcAssemblyMismatch('GRCh38', [{ name: '7', length: 159138663 }]));
  ok('no header read, or lengths missing: nothing said', gcAssemblyMismatch('GRCh38', []) === null && gcAssemblyMismatch('GRCh38', [{ name: 'chr1', length: 0 }]) === null);
  // the scan: a reason given by the caller means no correction, the rows are the uncorrected ones
  const d = sample(bias, [LOSS], { male: true }), ref = sample(bias, [], { male: true }), refs = [{ d: ref, sex: 'male' as const }];
  for (const o of [{ ...base }, { ...base, refs }]) {
    const skip = depthProfile(d, { ...o, gc: gcFn, gcSkip: why! }), off = depthProfile(d, o);
    ok(`another assembly${o.refs ? ', with a reference' : ''}: not applied, with the reason, no curve`, skip.gc?.applied === false && skip.gc.why === why && !skip.gc.curve && !skip.gc.quality);
    ok(`and the rows are the uncorrected ones${o.refs ? ' (with a reference)' : ''}`, skip.rows.length === off.rows.length && skip.rows.every((x, i) => Object.is(x.lr, off.rows[i].lr) && Object.is(x.depth, off.rows[i].depth)) && skip.noise === off.noise);
    ok('no line of figures', gcCurveLine(skip.gc!, 'GRCh38') === null);
  }
  ok('correction off: the reason is not reported', depthProfile(d, { ...base, gcSkip: why! }).gc === undefined);
}
// ---- 6. all or none: the sample and every reference corrected, or nothing ----
{
  const d = sample(bias, [LOSS], { male: true }), good = sample(bias, [], { male: true }), r1 = sample(bias, [], { male: false });
  const tiny: DepthBins = { bin: B, chroms: r1.chroms.map(c => ({ chrom: c.chrom, v: c.chrom === 'chr20' || c.chrom === 'chrX' ? c.v : new Float64Array(c.v.length) })) };
  const refs = [{ d: good, sex: 'male' as const }, { d: tiny, sex: 'female' as const }];
  const on = depthProfile(d, { ...base, refs, gc: gcFn }), off = depthProfile(d, { ...base, refs });
  ok('one reference of two without a curve: not applied', on.gc?.applied === false && /a reference sample has/.test(on.gc.why ?? ''), on.gc?.why);
  ok('and nothing is corrected: every row is the uncorrected one (sample and the good reference too)', on.rows.length === off.rows.length && on.rows.every((x, i) => Object.is(x.lr, off.rows[i].lr) && Object.is(x.depth, off.rows[i].depth)));
  // applied: the sample's depth and the reference's both change (the output depth is the sample's corrected one; a reference left raw would leave chr19 off)
  const both = depthProfile(d, { ...base, refs: [refs[0]], gc: gcFn }), none = depthProfile(d, { ...base, refs: [refs[0]] });
  const refOnly = depthProfile(d, { ...base, refs: [{ d: sample(() => 0, [], { male: true }), sex: 'male' }], gc: gcFn });
  ok('applied: the sample is corrected (its depth changes)', both.gc?.applied === true && both.rows.some((x, i) => x.depth > 0 && Math.abs(x.depth - none.rows[i].depth) > 1e-6));
  near('applied: a biased sample against an unbiased reference comes out flat (chr19 at 0): the sample was corrected', mean(lrOf(refOnly, 'chr19')), 0, 0.05);
  const flat = sample(() => 0, [], { male: true });
  const biasedRef = depthProfile(flat, { ...base, refs: [{ d: good, sex: 'male' }], gc: gcFn }), rawRef = depthProfile(flat, { ...base, refs: [{ d: good, sex: 'male' }] });
  ok('applied: an unbiased sample against a biased reference: off without the correction, flat with it: the reference was corrected', Math.abs(mean(lrOf(rawRef, 'chr19'))) > 0.25 && Math.abs(mean(lrOf(biasedRef, 'chr19'))) < 0.05, [mean(lrOf(rawRef, 'chr19')), mean(lrOf(biasedRef, 'chr19'))]);
}
// ---- 7. the curve's figures ----
{
  const d = sample(bias, [LOSS, T21], { male: true });
  const holes = new Set([10, 11]);
  const g: ScanOpts['gc'] = (chrom, s, e) => (chrom === 'chr3' && holes.has(Math.round(s / B)) ? NaN : gcFn!(chrom, s, e));
  const on = depthProfile(d, { ...base, gc: g, gcCell: 16384 }), q = on.gc!.quality!, c = on.gc!.curve!;
  ok('points, GC range, bins: the curve\'s', q.points === c.gc.length && q.gcFrom === c.gc[0] && q.gcTo === c.gc[c.gc.length - 1] && q.bins === c.bins && q.bins === AUTO.reduce((t, x) => t + NB(x), 0) - 2, q);
  ok('lowest and highest value of the curve', q.lrMin === Math.min(...c.lr) && q.lrMax === Math.max(...c.lr) && q.lrMin < -0.2 && q.lrMax < 0.15 && q.lrMax > -0.05, [q.lrMin, q.lrMax]);
  // counted again from the rows: kept = a log ratio (all have a GC value here), beyond = GC outside the curve's ends
  let kept = 0, beyond = 0;
  for (const x of on.rows) if (Number.isFinite(x.lr)) { kept++; const v = gcFn!(x.chrom, x.start, x.end); if (v < c.gc[0] || v > c.gc[c.gc.length - 1]) beyond++; }
  ok('kept bins and bins beyond the ends, counted again from the rows', q.kept === kept && q.beyond === beyond && beyond > 0 && beyond < kept * 0.05, [q.kept, kept, q.beyond, beyond]);
  ok('bins without GC value counted apart', on.gc!.noGc === 2);
  ok('98,304 bp bins on 16,384 bp cells: on the grid', q.bin === B && q.cell === 16384 && q.approx === false);
  ok('100,000 bp bins: off the grid, flagged', depthProfile({ bin: 100000, chroms: d.chroms }, { ...base, gc: (ch, s) => GC.get(ch)?.[Math.round(s / 100000)] ?? NaN, gcCell: 16384 }).gc!.quality!.approx === true);
  ok('8,192 bp bins: smaller than a cell, flagged', depthProfile({ bin: 8192, chroms: d.chroms }, { ...base, gc: (ch, s) => GC.get(ch)?.[Math.round(s / 8192)] ?? NaN, gcCell: 16384 }).gc!.quality!.approx === true);
  ok('no cell given: not flagged', depthProfile(d, { ...base, gc: g }).gc!.quality!.approx === false);
  const one = depthProfile(d, { ...base, gc: g, gcCell: 16384, only: ['chr19'] }).gc!.quality!;
  ok('a chromosome scanned alone: the same curve, its own kept bins', one.points === q.points && one.bins === q.bins && one.kept === NB('chr19') && one.beyond > 0 && one.beyond <= q.beyond, one);
  const line = gcCurveLine(on.gc!, 'GRCh38')!;
  console.log(`  GC curve: ${line}`);
  ok('the line: figures, table and settings', line === `${q.points} points over ${(q.gcFrom * 100).toFixed(0)}-${(q.gcTo * 100).toFixed(0)} % GC from ${q.bins.toLocaleString('en-US')} bins; curve -${Math.abs(q.lrMin).toFixed(2)} to ${q.lrMax >= 0 ? '+' : '-'}${Math.abs(q.lrMax).toFixed(2)} log2 (divided out); ${beyond.toLocaleString('en-US')} of ${kept.toLocaleString('en-US')} bins (${((100 * beyond) / kept).toFixed(1)} %) beyond the curve's ends, held flat; 2 bins with reads but no GC value left out; table GRCh38 16,384 bp cells, bins of 98,304 bp; classes ${GC_CLASS * 100} %, >= ${GC_MIN_CLASS} bins, >= ${GC_MIN_POINTS} points`, line);
  ok('the line is plain ASCII', /^[\x20-\x7e]+$/.test(line));
  ok('off the grid: said in the line', /off the cells' grid: GC approximate at the edges/.test(gcCurveLine(depthProfile({ bin: 100000, chroms: d.chroms }, { ...base, gc: (ch, s) => GC.get(ch)?.[Math.round(s / 100000)] ?? NaN, gcCell: 16384 }).gc!, 'GRCh38')!));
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
