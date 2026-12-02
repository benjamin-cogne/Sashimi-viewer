// Checks of the shallow-WGS entry (cghWisecondor.ts and the store) on INVENTED data only: WisecondorX's files are
// recognised by their header line, put together by the name before the suffix (any order, alone, together, zipped,
// several patients in one zip), read as they are (nan kept without value, ratios and z-scores not recomputed); the
// build is asked; the pooling rule; the export and its reading back; array files are still read as before.
// The worker is a stand-in (globalThis.TestWorker). Run:
// node -e "require('esbuild').build({entryPoints:['scripts/cgh-wisecondor-check.ts'],bundle:true,platform:'node',outfile:'/tmp/cgh-wisecondor-check.cjs',logLevel:'warning',plugins:[{name:'w',setup(b){b.onResolve({filter:/[?]worker/},()=>({path:'w',namespace:'w'}));b.onLoad({filter:/.*/,namespace:'w'},()=>({contents:'export default class{constructor(){return new globalThis.TestWorker()}}',loader:'js'}))}}]})" && node /tmp/cgh-wisecondor-check.cjs
import { zipSync, gzipSync, strToU8 } from 'fflate';
import { cgh } from '../src/components/sashimi/cghStore';
import { parseProbes } from '../src/components/sashimi/cghProbes';
import { detect, noiseOf } from '../src/components/sashimi/cghSegment';
import { wcxKindOf, wcxStem, wcxBinSize, binSizeText, wcxChip, wcxBinsSpec, parseWcxAberrations, parseWcxSegments, countBins, wcxStats, wcxBuildFit, poolBins, poolWidth, wcxWindow,
  exportWcx, parseWcxExport, POOL_MIN_SHARE, wcxSegUnder, wcxSegText } from '../src/components/sashimi/cghWisecondor';
import { exampleWgsFiles } from '../src/components/sashimi/cghExampleProbes';
import { unitWords } from '../src/components/sashimi/cghProbeOnly';
const store = new Map<string, string>();
(globalThis as any).localStorage = { getItem: (k: string) => store.get(k) ?? null, setItem: (k: string, v: string) => { store.set(k, v); }, removeItem: (k: string) => { store.delete(k); } };
let bad = 0;
const eq = (name: string, got: unknown, want: unknown) => { const ok = JSON.stringify(got) === JSON.stringify(want); if (!ok) bad++; console.log(ok ? 'ok  ' : 'FAIL', name, '|', JSON.stringify(got), ok ? '' : `| want ${JSON.stringify(want)}`); };
const wait = (ms: number) => new Promise(r => setTimeout(r, ms));
(globalThis as any).TestWorker = class {
  onmessage: ((e: { data: unknown }) => void) | null = null; onerror: (() => void) | null = null;
  postMessage(m: any) {
    setTimeout(() => {
      let data: unknown;
      if (m.parse) { const p = parseProbes(m.parse, m.spec); data = { id: m.id, result: { ...p, byChrom: new Map([...p.byChrom].map(([c, x]) => [c, { ...x, name: x.name.join('\n') }])) } }; }
      else data = { id: m.id, result: detect({ sample: '', build: m.build, n: 0, byChrom: m.byChrom, dlrs: null }, m.opts, m.male) };
      this.onmessage?.({ data });
    }, 20);
  }
  terminate() { /* */ }
};
let seed = 11; const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
const gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd());
const BIN = 10_000;
/** invented bins: chr1 and chrX, 2,000 bins of 10 kb each from 1 Mb, a gain of 40 bins on chr1 (bins 500-539), bins 100-149 nan, one bin in ten nan in 1000-1099 */
const binsText = (shift = 0) => ['chr\tstart\tend\tid\tratio\tzscore', ...['1', 'X'].flatMap(c => Array.from({ length: 2000 }, (_, i) => {
  const a = 1e6 + i * BIN + 1, b = a + BIN - 1, nan = (i >= 100 && i < 150) || (i >= 1000 && i < 1100 && i % 10 !== 0);
  const r = (c === '1' && i >= 500 && i < 540 ? 0.58 : 0) + shift + gauss() * 0.1;
  return `${c}\t${a}\t${b}\t${c}:${a}-${b}\t${nan ? 'nan' : r.toFixed(4)}\t${nan ? 'nan' : (r / 0.1).toFixed(4)}`; }))].join('\n') + '\n';
const aberText = 'chr\tstart\tend\tratio\tzscore\ttype\n1\t6000001\t6400000\t0.5771\t31.25\tgain\nX\t3000001\t3200000\t-0.8125\t-12.5\tloss\nMT\t1\t100\t0.1\t1\tgain\n2\t50\t10\t0.1\t1\tgain\n3\t1\t100\t0.1\t1\tneutral\n';
const segText = 'chr\tstart\tend\tratio\tzscore\n1\t6000001\t6400000\t0.5771\t31.25\n1\t1000001\t6000000\t0.001\t0.1\nX\t1000001\t21000000\tnan\tnan\n';
const u8 = strToU8;
const file = (name: string, b: Uint8Array | string) => new File([typeof b === 'string' ? u8(b) : b], name);

(async () => {
  // ---- recognition: by the header line, never by the name ----
  eq('bins by header', wcxKindOf(u8(binsText()), 'anything.txt'), 'bins');
  eq('aberrations by header', wcxKindOf(u8(aberText), 'calls.bed'), 'aberrations');
  eq('segments by header', wcxKindOf(u8(segText), 'x.bed'), 'segments');
  eq('header: case, spaces, CRLF, BOM', wcxKindOf(u8('﻿Chr\tStart \tEnd\tRatio\tZscore\tType\r\n1\t1\t2\t0.1\t1\tgain\r\n'), 'x'), 'aberrations');
  eq('statistics by name', wcxKindOf(u8('whatever'), 'DEMO_statistics.txt'), 'statistics');
  eq('a plain BED is not one', wcxKindOf(u8('chr1\t100\t200\tloss\n'), 'DEMO_aberrations.bed'), null);
  eq('a BED with another header is not one', wcxKindOf(u8('chr\tstart\tend\tname\n1\t1\t2\tx\n'), 'DEMO_bins.bed'), null);
  eq('an Agilent probe file is not one', wcxKindOf(u8('AMADID\t000000\thg19\nProbe Name\tChrName\tStart\tStop\n'), 'CGH_Log_Ratio.txt'), null);
  eq('a zip is not one', wcxKindOf(zipSync({ 'a_bins.bed': u8(binsText()) }), 'a_bins.zip'), null);
  // ---- the patient's name ----
  eq('stem: bins', wcxStem('DEMO-7_S1_10kb_bins.bed'), 'DEMO-7_S1_10kb');
  eq('stem: aberrations in a folder, gz', wcxStem('run/out/DEMO-7_S1_10kb_aberrations.bed.gz'), 'DEMO-7_S1_10kb');
  eq('stem: segments, statistics', [wcxStem('D_segments.bed'), wcxStem('D_statistics.txt')], ['D', 'D']);
  eq('stem: upload prefix cut', wcxStem('0a1b2c3d-DEMO_bins.bed'), 'DEMO');
  eq('stem: export', wcxStem('DEMO.wisecondorx-calls.txt'), 'DEMO');
  eq('stem: no suffix', wcxStem('other.bed'), 'other');
  // ---- bin size, words ----
  eq('bin size', wcxBinSize(u8(binsText())), 10000);
  eq('bin size words', [binSizeText(10000), binSizeText(2500), binSizeText(1e6), binSizeText(500), wcxChip(10000), wcxChip(null)], ['10 kb', '2.5 kb', '1 Mb', '500 bp', 'WGS 10 kb', 'WGS']);
  // ---- the bins: as written, nan without value, the z-score beside ----
  const bt = binsText(), pr = parseProbes(u8(bt), wcxBinsSpec('DEMO')), c1 = pr.byChrom.get('chr1')!;
  eq('chromosomes', [...pr.byChrom.keys()], ['chr1', 'chrX']);
  eq('bins kept, nan too', [c1.start.length, c1.lr.filter(Number.isNaN).length], [2000, 140]);
  eq('1-based start kept, end kept', [c1.start[0], c1.end[0]], [1000001, 1010000]);
  const row = bt.split('\n')[1].split('\t');
  eq('ratio as written (float32)', c1.lr[0], Math.fround(Number(row[4])));
  eq('z-score as written', c1.z?.[0], Math.fround(Number(row[5])));
  eq('z nan with the ratio', Number.isNaN(c1.z![120]), true);
  const st = wcxStats(pr.byChrom, noiseOf);
  eq('stats: bins, without value, no chrY', [st.n, st.noValue, st.noY, st.chroms], [4000, 280, true, 2]);
  eq('bin noise near the sd given (0.1)', st.noise != null && st.noise > 0.085 && st.noise < 0.115, true);
  eq('bins inside a call (valued only)', [countBins(c1, 6000001, 6400000), countBins(c1, 2000001, 2500000), countBins(undefined, 1, 2)], [40, 0, null]);
  eq('build fit: both', wcxBuildFit(pr.byChrom, BIN), { GRCh37: true, GRCh38: true });
  const far = parseProbes(u8('chr\tstart\tend\tid\tratio\tzscore\nX\t155500001\t155510000\tx\t0.1\t1\n'), wcxBinsSpec('D'));
  eq('build fit: chrX beyond GRCh37\'s end', wcxBuildFit(far.byChrom, BIN), { GRCh37: false, GRCh38: true });
  // ---- pooling: display only ----
  const pool = poolBins(c1, 100_000, BIN);
  eq('pool rule: 20 % of the nominal bins', POOL_MIN_SHARE, 0.2);
  eq('pools: block of nan left out', pool.start.includes(2000001), false);
  eq('pools: 1 valued bin of 10 left out (under 20 %)', pool.start.includes(11000001), false);
  eq('pools: a full block', [pool.start[0], pool.end[0], pool.n[0], pool.width], [1000001, 1100000, 10, 100000]);
  const m0 = Array.from(c1.lr.subarray(0, 10)).reduce((a, b) => a + b, 0) / 10;
  eq('pool value: mean of its bins', Math.abs(pool.lr[0] - m0) < 1e-6, true);
  const gi = pool.start.indexOf(6000001);
  eq('pooled gain near +0.58', pool.lr[gi] > 0.45 && pool.lr[gi] < 0.7, true);
  eq('the bins themselves untouched by pooling', c1.lr.length, 2000);
  eq('pool width: none when the bins are that wide', [poolWidth(50_000, 10_000), poolWidth(50_000, 50_000), poolWidth(1e6, 50_000), poolWidth(1e6, null)], [50000, 0, 1000000, 0]);
  eq('call window: 10 Mb on whole Mb', wcxWindow({ start: 42300001, end: 42700000 }, 100e6), [38000000, 48000000]);
  eq('call window: kept on the chromosome', wcxWindow({ start: 500001, end: 900000 }, 50e6), [0, 10000000]);
  eq('call window: twice a large call', wcxWindow({ start: 20000001, end: 28000000 }, 100e6), [16000000, 32000000]);
  // ---- the calls ----
  const ab = parseWcxAberrations(aberText, 'k', 'DEMO');
  eq('calls read, rows skipped', [ab.cnvs.length, ab.skipped], [2, 3]);
  eq('first skip said', ab.firstSkip, 'line 4: chromosome "MT" not read');
  eq('call: place, type, ratio, z as written', [ab.cnvs[0].chrom, ab.cnvs[0].start, ab.cnvs[0].end, ab.cnvs[0].kind, ab.cnvs[0].logRatio, ab.cnvs[0].z, ab.cnvs[0].sizeKb], ['chr1', 6000001, 6400000, 'gain', 0.5771, 31.25, 400]);
  eq('call: loss on chrX', [ab.cnvs[1].chrom, ab.cnvs[1].kind, ab.cnvs[1].logRatio, ab.cnvs[1].z], ['chrX', 'loss', -0.8125, -12.5]);
  eq('call id by its place', ab.cnvs[0].id, 'wx|k|chr1:6000001-6400000');
  const sg = parseWcxSegments(segText);
  eq('segments: sorted, nan left out', [sg.get('chr1')!.map(s => s.start), sg.has('chrX')], [[1000001, 6000001], false]);
  eq('segments: z-score kept', sg.get('chr1')!.map(s => s.z), [0.1, 31.25]);
  const un = wcxSegUnder(sg.get('chr1'), 5900001, 6100000)!;
  eq('segment under an event: the one covering most, its share, how many touch', [un.seg.start, un.share, un.n], [1000001, 0.5, 2]);
  eq('segment under an event: the first wins a tie; text', wcxSegText(un), 'ratio 0.00 · z 0.1 · covers 50 % · 2 segments');
  eq('segment under an event: inside one segment', wcxSegText(wcxSegUnder(sg.get('chr1'), 6100001, 6200000)), 'ratio 0.58 · z 31.3 · covers 100 %');
  eq('segment under an event: none', [wcxSegUnder(sg.get('chr1'), 7000001, 7100000), wcxSegText(null), wcxSegUnder(undefined, 1, 2)], [null, 'no segment in the file', null]);
  eq('segment without z', wcxSegText(wcxSegUnder(parseWcxSegments('chr\tstart\tend\tratio\tzscore\n2\t1\t1000\t-0.4\tnan\n').get('chr2'), 1, 1000)), 'ratio -0.40 · z not given · covers 100 %');

  // ---- the store: files in any order, zips, the build asked ----
  const pend = () => cgh.get().pending, pf = () => pend()?.files ?? [];
  const sum = (fs: ReturnType<typeof pf>) => fs.map(f => [f.samples[0].name, !!f.wcx?.bins, !!f.wcx?.calls, f.wcx?.bin ?? null, f.samples[0].cnvs.length, f.build]);
  // (a) the bins alone
  await cgh.add([file('0a1b2c3d-DEMO_bins.bed', binsText())]); await wait(150);
  eq('bins alone: a patient without calls, no build', sum(pf()), [['DEMO', true, false, 10000, 0, null]]);
  eq('unit words: bins', unitWords(pf()).many, 'bins');
  const k = pf()[0].samples[0].key;
  eq('bins kept as the patient\'s probes', cgh.probes(k)?.byChrom.get('chr1')?.start.length, 2000);
  eq('bin stats', [cgh.binStats(k)?.n, cgh.binStats(k)?.noValue], [4000, 280]);
  eq('pooled for the drawings', (cgh.pooled(k, 1e6)?.get('chr1')?.start.length ?? 0) > 0, true);
  cgh.accept(3); eq('no build: not accepted', [!!pend(), cgh.get().files.length], [true, 0]);
  // (d reversed) the aberrations after: the same patient takes them
  await cgh.add([file('ffffffff-DEMO_aberrations.bed', aberText)]); await wait(100);
  eq('aberrations added after: one patient, calls, bins counted', sum(pf()), [['DEMO', true, true, 10000, 2, null]]);
  eq('bins of each call', pf()[0].samples[0].cnvs.map(c => c.probes), [40, 20]);
  eq('rows skipped said', pf()[0].skipped, 3);
  cgh.setPendingBuild(pf()[0].id, 'GRCh38'); cgh.accept(3); await wait(150);
  eq('build chosen: accepted', [!!pend(), cgh.get().files.length, cgh.get().files[0]?.build, cgh.get().files[0]?.buildPicked], [false, 1, 'GRCh38', true]);
  eq('own segmentation off by default', cgh.probeCallsOf?.(k)?.events?.length ?? 0, 0);
  // export, and its reading back
  const f0 = cgh.get().files[0];
  const out = exportWcx({ ...f0, samples: [{ ...f0.samples[0], cnvs: f0.samples[0].cnvs.map((c, i) => ({ ...c, classification: i ? '' : 'Likely benign', note: i ? '' : 'seen\tbefore' })) }] }, new Date('2026-12-02T10:00:00Z'), { stats: cgh.binStats(k), sex: 'female' },
    { band: () => 'p36', copies: c => (c.kind === 'gain' ? 'x3' : 'x1'), iscn: () => 'arr', cls: c => c.classification, note: c => c.note });
  const ls = out.trimEnd().split('\n');
  eq('export: source line', ls[0], '# Source: WisecondorX files (shallow whole-genome sequencing)');
  eq('export: bin size, build', [ls.find(l => l.startsWith('# Bin size')), ls.find(l => l.startsWith('# Build'))], ['# Bin size: 10 kb', '# Build: GRCh38 (chosen at import: the WisecondorX files state none)']);
  eq('export: columns', ls.find(l => l.startsWith('Chromosome')), 'Chromosome\tStart\tStop\tCytoband\tSize(kb)\tType\t#Bins\tRatio (log2)\tz-score\tCopies\tISCN\tClassification\tComment');
  eq('export: a row', ls[ls.length - 2], 'chr1\t6000001\t6400000\tp36\t400.00\tGain\t40\t0.5771\t31.25\tx3\tarr\tLikely benign\tseen before');
  eq('export recognised', wcxKindOf(u8(out), 'DEMO.wisecondorx-calls.txt'), 'export');
  const back = parseWcxExport(out, s => 'k2:' + s, 'DEMO.wisecondorx-calls.txt');
  eq('read back: sample, build, bin, sex', [back.stem, back.build, back.bin, back.sex], ['DEMO', 'GRCh38', 10000, 'female']);
  eq('read back: calls, class, note, bins, ratio, z', back.cnvs.map(c => [c.chrom, c.start, c.end, c.kind, c.probes, c.logRatio, c.z, c.classification, c.note]),
    [['chr1', 6000001, 6400000, 'gain', 40, 0.5771, 31.25, 'Likely benign', 'seen before'], ['chrX', 3000001, 3200000, 'loss', 20, -0.8125, -12.5, '', '']]);
  cgh.remove(k);
  eq('removed', cgh.get().files.length, 0);
  // (b) the aberrations alone
  await cgh.add([file('DEMO_aberrations.bed', aberText)]); await wait(80);
  eq('aberrations alone: calls, no bins, no bin count', [sum(pf()), pf()[0].samples[0].cnvs.map(c => c.probes), cgh.hasProbes(pf()[0].samples[0].key)], [[['DEMO', false, true, null, 2, null]], [null, null], false]);
  // (d) then the bins
  await cgh.add([file('DEMO_bins.bed.gz', gzipSync(u8(binsText())))]); await wait(150);
  eq('bins (gz) added after: same patient', sum(pf()), [['DEMO', true, true, 10000, 2, null]]);
  cgh.cancel();
  // (c) both together, the bins first or last; (e) a zip with both; a zip of two patients; a zip with the bins and loose aberrations
  for (const [name, fs] of [
    ['together, aberrations first', [file('DEMO_aberrations.bed', aberText), file('DEMO_bins.bed', binsText())]],
    ['together, bins first', [file('DEMO_bins.bed', binsText()), file('DEMO_aberrations.bed', aberText)]],
    ['one zip with both', [file('DEMO.zip', zipSync({ 'out/DEMO_bins.bed': u8(binsText()), 'out/DEMO_aberrations.bed': u8(aberText), 'out/DEMO_statistics.txt': u8('x') }))]],
    ['zipped bins + loose aberrations', [file('DEMO_bins.zip', zipSync({ 'DEMO_bins.bed': u8(binsText()) })), file('DEMO_aberrations.bed', aberText)]],
  ] as [string, File[]][]) {
    await cgh.add(fs); await wait(200);
    eq(name, sum(pf()), [['DEMO', true, true, 10000, 2, null]]);
    eq(name + ': bins counted', pf()[0]?.samples[0].cnvs.map(c => c.probes), [40, 20]);
    cgh.cancel();
  }
  await cgh.add([file('two.zip', zipSync({ 'A_bins.bed': u8(binsText()), 'A_aberrations.bed': u8(aberText), 'B_bins.bed': u8(binsText(0.01)), 'B_aberrations.bed': u8(aberText.split('\n').slice(0, 2).join('\n') + '\n') }))]); await wait(250);
  eq('a zip of two patients', sum(pf()).sort(), [['A', true, true, 10000, 2, null], ['B', true, true, 10000, 1, null]]);
  cgh.cancel();
  // other names: files are not put together
  await cgh.add([file('A_bins.bed', binsText()), file('B_aberrations.bed', aberText)]); await wait(200);
  eq('two names: two patients', sum(pf()).sort(), [['A', true, false, 10000, 0, null], ['B', false, true, null, 2, null]]);
  cgh.cancel();
  // segments
  await cgh.add([file('DEMO_segments.bed', segText), file('DEMO_bins.bed', binsText()), file('DEMO_aberrations.bed', aberText)]); await wait(200);
  eq('segments taken', [sum(pf()), !!pf()[0]?.wcx?.segs], [[['DEMO', true, true, 10000, 2, null]], true]);
  cgh.cancel();
  // the invented example: bins of 50 kb, two calls, no chrY
  const ex = exampleWgsFiles('EXAMPLE-WGS');
  eq('example: recognised', [wcxKindOf(u8(ex.bins.slice(0, 4096)), 'EXAMPLE-WGS_bins.bed'), wcxKindOf(u8(ex.aberrations), 'EXAMPLE-WGS_aberrations.bed'), wcxBinSize(u8(ex.bins.slice(0, 16384)))], ['bins', 'aberrations', 50000]);
  const exP = parseProbes(u8(ex.bins), wcxBinsSpec('EXAMPLE-WGS')), exS = wcxStats(exP.byChrom, noiseOf), exA = parseWcxAberrations(ex.aberrations, 'e', 'EXAMPLE-WGS');
  eq('example: 23 chromosomes, no chrY, fits GRCh37', [exS.chroms, exS.noY, wcxBuildFit(exP.byChrom, 50000).GRCh37], [23, true, true]);
  eq('example: calls', exA.cnvs.map(c => [c.chrom, c.kind, countBins(exP.byChrom.get(c.chrom), c.start, c.end)! > 5]), [['chr7', 'loss', true], ['chr15', 'gain', true]]);
  eq('example: same text twice', exampleWgsFiles('EXAMPLE-WGS').bins === ex.bins, true);
  // array files are read as before: a probe file alone is still a probes-only patient, an interval-like BED is not WisecondorX
  const probeText = ['AMADID\t000000\thg19', 'Probe Name\tChrName\tStart\tStop\tFeatureNum\tDescription\tName of Gene\tNormalized log ratio(ARR1)\t',
    ...Array.from({ length: 600 }, (_, i) => `P${i}\t1\t${1e6 + i * 5000}\t${1e6 + i * 5000 + 59}\t${i}\t\t\t${(gauss() * 0.13).toFixed(4)}`)].join('\n') + '\n';
  await cgh.add([file('CGH_Log_Ratio_ARR1.txt', probeText)]); await wait(200);
  eq('array probe file: probes-only patient, not WisecondorX', pf().map(f => [f.format, !!f.wcx, f.build]), [['probes', false, 'GRCh37']]);
  eq('unit words: probes', unitWords(pf()).many, 'probes');
  cgh.cancel();
  console.log(bad ? `${bad} FAILED` : 'all ok'); process.exit(bad ? 1 : 0);
})();
