// Checks of the shallow-WGS entry (cnvWisecondor.ts and the store) on INVENTED data only: WisecondorX's files are
// recognised by their header line, put together by the name before the suffix (any order, alone, together, zipped,
// several patients in one zip), read as they are (nan kept without value, ratios and z-scores not recomputed); the
// build is asked; the pooling rule; the export and its reading back; array files are still read as before; the mask of
// the centromeres and heterochromatin (the read-depth scan's stains): bins, noise, counts, calls, export, no bands.
// The worker is a stand-in (globalThis.TestWorker). Run:
// node -e "require('esbuild').build({entryPoints:['scripts/cnv-wisecondor-check.ts'],bundle:true,platform:'node',outfile:'/tmp/cnv-wisecondor-check.cjs',logLevel:'warning',plugins:[{name:'w',setup(b){b.onResolve({filter:/[?]worker/},()=>({path:'w',namespace:'w'}));b.onLoad({filter:/.*/,namespace:'w'},()=>({contents:'export default class{constructor(){return new globalThis.TestWorker()}}',loader:'js'}))}}]})" && node /tmp/cnv-wisecondor-check.cjs
import { zipSync, gzipSync, strToU8 } from 'fflate';
import { cgh, passes, isAnalysed } from '../src/components/sashimi/cnvStore';
import { MASKED_STAINS } from '../src/components/sashimi/depthScan';
import { parseProbes } from '../src/components/sashimi/cnvProbes';
import { detect, noiseOf } from '../src/components/sashimi/cnvSegment';
import { wcxKindOf, wcxStem, wcxBinSize, binSizeText, wcxChip, wcxBinsSpec, parseWcxAberrations, parseWcxSegments, countBins, wcxStats, wcxBuildFit, poolBins, poolWidth, wcxWindow,
  exportWcx, parseWcxExport, WCX_WARNING, POOL_MIN_SHARE, wcxSegUnder, wcxSegText, maskBins, maskSpans, maskedShare, inMask, maskStateText, MASK_CALL_SHARE, MASK_WORDS, type MaskBands } from '../src/components/sashimi/cnvWisecondor';
import { exampleWgsFiles } from '../src/components/sashimi/cnvExampleProbes';
import { unitWords } from '../src/components/sashimi/cnvProbeOnly';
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
  {
    // a calls file with columns after the tool's (an HPO column added by a pipeline): recognised, the columns kept to the export and back
    const ab = 'chr\tstart\tend\tratio\tzscore\ttype\tHPO\tpanel\n7\t72700001\t74100000\t-0.95\t-30\tloss\tHP:0001249;HP:0000256\tID\n1\t1000001\t2000000\t0.5\t9\tgain\t\n';
    eq('recognised with extra columns: aberrations, segments; a bins file as before', [wcxKindOf(strToU8(ab), 'P_aberrations.bed'), wcxKindOf(strToU8('chr\tstart\tend\tratio\tzscore\tnote\n'), 'P_segments.bed'), wcxKindOf(strToU8('chr\tstart\tend\tid\tratio\tzscore\n'), 'P_bins.bed')], ['aberrations', 'segments', 'bins']);
    const r = parseWcxAberrations(ab, 'kx', 'P');
    eq('the extra columns read, a missing value empty', [r.extraCols, r.cnvs.map(c => c.extra)], [['HPO', 'panel'], [['HP:0001249;HP:0000256', 'ID'], ['', '']]]);
    const fx = { samples: [{ key: 'kx', name: 'P', cnvs: r.cnvs }], wcx: { stem: 'P', bin: 10000, calls: 'P_aberrations.bed', bins: null, extraCols: r.extraCols }, build: 'GRCh38' } as any;
    const out = exportWcx(fx, new Date('2026-12-07T10:00:00Z'), {}, { band: () => '', copies: () => '', iscn: () => '', cls: () => '', note: () => '' }), lo = out.trimEnd().split('\n');
    eq('export: the file\'s columns after the page\'s, with their values', [lo.find(l => l.startsWith('Chromosome'))!.split('\t').slice(-3), lo[lo.length - 2].split('\t').slice(-2)], [['Call source', 'HPO', 'panel'], ['HP:0001249;HP:0000256', 'ID']]);
    const back = parseWcxExport(out, x => x, 'P.wisecondorx-calls.txt');
    // bins only (no aberrations file): the page's calls, said so in the header and the source column, and read back as the page's
    const po = exportWcx({ ...fx, wcx: { ...fx.wcx, calls: null } }, new Date('2026-12-07T10:00:00Z'), { cbs: 'CBS t 8' }, { band: () => '', copies: () => '', iscn: () => '', cls: () => '', note: () => '' }), pb = parseWcxExport(po, x => x, 'P.wisecondorx-calls.txt');
    eq('bins only export: no WisecondorX warning, calls from CBS, no calls file read back', [po.includes(WCX_WARNING), pb.calls, pb.cnvs.every(c => c.fromCbs)], [false, null, true]);
    eq('read back: the same columns and values, written again the same', [back.extraCols, back.cnvs.map(c => c.extra), exportWcx({ ...fx, samples: [{ ...fx.samples[0], cnvs: back.cnvs }], wcx: { ...fx.wcx, extraCols: back.extraCols } }, new Date('2026-12-07T10:00:00Z'), {}, { band: () => '', copies: () => '', iscn: () => '', cls: () => '', note: () => '' }) === out], [['HPO', 'panel'], [['HP:0001249;HP:0000256', 'ID'], ['', '']], true]);
  }
  eq('stem: a date in front is the patient\'s (two runs of one name stay two patients)', [wcxStem('20240115-S1_bins.bed'), wcxStem('20240222-S1_aberrations.bed')], ['20240115-S1', '20240222-S1']);
  {
    const t = (bin: string, name: string, row: string) => `# Bin size: ${bin}\n# Sample: ${name}\nChromosome\tStart\tStop\tType\t#Bins\tIn masked bands\n${row}\n`;
    const r1 = parseWcxExport(t('12.3 kb (12345 bp)', 'DUPONT,Jean', 'chr1\t1\t50000\tLoss\t4\tno'), x => x, 'x.txt'), r2 = parseWcxExport(t('10 kb', 'A', 'chr1\t1\t50000\tGain\t0\tyes'), x => x, 'x.txt');
    eq('export read back: the exact bin size, a name with a comma whole, the count kept', [r1.bin, r1.stem, r1.cnvs[0].probes], [12345, 'DUPONT,Jean', 4]);
    eq('export read back: an older header, and a row in masked bands has no count (never under the minimum for it)', [r2.bin, r2.cnvs[0].probes, isAnalysed(r2.cnvs[0], 3, 0)], [10000, null, true]);
  }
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
  eq('export: bin size, build', [ls.find(l => l.startsWith('# Bin size')), ls.find(l => l.startsWith('# Build'))], ['# Bin size: 10 kb (10000 bp)', '# Build: GRCh38 (chosen at import: the WisecondorX files state none)']);
  eq('export: columns', ls.find(l => l.startsWith('Chromosome')), 'Chromosome\tStart\tStop\tCytoband\tSize(kb)\tType\t#Bins\tRatio (log2)\tz-score\tCopies\tISCN\tClassification\tComment\tIn masked bands\tCall source');
  eq('export: a row', ls[ls.length - 2], 'chr1\t6000001\t6400000\tp36\t400.00\tGain\t40\t0.5771\t31.25\tx3\tarr\tLikely benign\tseen before\tno\tWisecondorX');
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
  // ---- the mask of the centromeres and heterochromatin (invented bands, 0-based half-open) ----
  // chr1: an acen band over bins 400-419 (its ends inside bins 400 and 419: any overlap), a gvar band over bins 530-549 (a
  // quarter of the chr1 call), a gpos band never masked; chrX: a stalk band over the first half of the chrX call
  const bands: MaskBands = new Map([['chr1', [{ start: 0, end: 5_005_000, stain: 'gneg' }, { start: 5_005_000, end: 5_100_000, stain: 'acen' }, { start: 5_100_000, end: 5_195_000, stain: 'acen' }, { start: 5_195_000, end: 6_300_000, stain: 'gpos50' }, { start: 6_300_000, end: 6_500_000, stain: 'gvar' }, { start: 6_500_000, end: 30_000_000, stain: 'gpos100' }]],
    ['chrX', [{ start: 0, end: 3_000_000, stain: 'gneg' }, { start: 3_000_000, end: 3_100_000, stain: 'stalk' }, { start: 3_100_000, end: 30_000_000, stain: 'gneg' }]]]);
  eq('the mask is the read-depth scan\'s list', [[...MASKED_STAINS], MASK_WORDS, MASK_CALL_SHARE], [['acen', 'gvar', 'stalk'], 'cytobands acen, gvar, stalk', 0.5]);
  eq('masked stretches: joined, sorted', maskSpans(bands.get('chr1')), [[5005000, 5195000], [6300000, 6500000]]);
  const bt2 = binsText(), raw2 = parseProbes(u8(bt2), wcxBinsSpec('DEMO')), r1 = raw2.byChrom.get('chr1')!, keep = Float32Array.from(r1.lr);
  const mk = maskBins(raw2.byChrom, bands), m1 = mk.byChrom.get('chr1')!, mX = mk.byChrom.get('chrX')!;
  const nanAt = (p: { lr: Float32Array }, a: number, b: number) => { let n = 0; for (let i = a; i < b; i++) if (Number.isNaN(p.lr[i])) n++; return n; };
  eq('bins masked by band overlap (any overlap), their neighbours kept', [nanAt(m1, 400, 420), Number.isNaN(m1.lr[399]), Number.isNaN(m1.lr[420]), nanAt(m1, 530, 550), Number.isNaN(m1.lr[529]), Number.isNaN(m1.lr[550]), nanAt(mX, 200, 210), Number.isNaN(mX.lr[210])], [20, false, false, 20, false, false, 10, false]);
  eq('z-score masked with the ratio', [Number.isNaN(m1.z![405]), Number.isNaN(m1.z![399])], [true, false]);
  eq('a gpos band masks nothing', nanAt(m1, 420, 530), 0);
  eq('bins left out, those with a value', [mk.masked, mk.maskedValued], [50, 50]);
  eq('the file\'s values untouched, positions shared', [r1.lr.every((v, i) => Object.is(v, keep[i])), m1.start === r1.start, m1.lr !== r1.lr], [true, true, true]);
  eq('a chromosome without masked band: the same arrays', maskBins(raw2.byChrom, new Map([['chr1', bands.get('chr1')!]])).byChrom.get('chrX') === raw2.byChrom.get('chrX'), true);
  eq('a masked bin already without value is counted, not as valued', (() => { const r = maskBins(raw2.byChrom, new Map([['chr1', [{ start: 2_000_000, end: 2_100_000, stain: 'acen' }]]])); return [r.masked, r.maskedValued]; })(), [10, 0]);
  eq('a bin reached by two masked bands is counted once', maskBins(raw2.byChrom, new Map([['chr1', [{ start: 5_000_000, end: 5_002_000, stain: 'acen' }, { start: 5_004_000, end: 5_006_000, stain: 'gvar' }]]])).masked, 1);
  eq('share of a call in masked bands', [maskedShare({ chrom: 'chr1', start: 6000001, end: 6400000 }, bands), maskedShare({ chrom: 'chrX', start: 3000001, end: 3200000 }, bands), maskedShare({ chrom: 'chr2', start: 1, end: 10 }, bands)], [0.25, 0.5, 0]);
  eq('call marked at 50 % and not below', [inMask({ chrom: 'chrX', start: 3000001, end: 3200000 }, bands), inMask({ chrom: 'chrX', start: 3000001, end: 3200002 }, bands), inMask({ chrom: 'chr1', start: 6000001, end: 6400000 }, bands), inMask({ chrom: 'chr1', start: 5010001, end: 5190000 }, bands)], [true, false, false, true]);
  eq('bins of a call under the mask', [countBins(m1, 6000001, 6400000), countBins(mX, 3000001, 3200000)], [30, 10]);
  const sRaw = wcxStats(raw2.byChrom, noiseOf), sMk = wcxStats(raw2.byChrom, noiseOf, mk.byChrom);
  eq('stats under the mask: the file\'s counts kept, the noise among the bins used', [sMk.n, sMk.noValue, sMk.noise === noiseOf(mk.byChrom), sMk.noise !== sRaw.noise], [4000, 280, true, true]);
  // the store: on by default, nothing masked until the cytobands are given; then bins, counts, noise, calls follow
  eq('the mask is on by default', cgh.get().view.cenMask, true);
  await cgh.add([file('DEMO_bins.bed', bt2), file('DEMO_aberrations.bed', aberText)]); await wait(200);
  const km = pf()[0].samples[0].key, cn = () => [...cgh.get().files, ...pf()].find(f => f.wcx)!.samples[0].cnvs;
  eq('no build yet: no mask, said', [cgh.maskOf(km), cn().map(c => c.probes)], [{ on: false, why: 'no-build' }, [40, 20]]);
  cgh.setPendingBuild(pf()[0].id, 'GRCh38'); cgh.accept(3); await wait(100);
  eq('cytobands not given yet: no mask, said', cgh.maskOf(km), { on: false, why: 'reading' });
  const lr0 = cgh.probes(km)!.byChrom.get('chr1')!.lr, noise0 = cgh.binStats(km)!.noise, gen0 = cgh.probeGen(km);
  cgh.setMaskBands('GRCh38', null);
  eq('cytobands not read: no mask, the reason, nothing changed', [cgh.maskOf(km), maskStateText(cgh.maskOf(km)!), cgh.probes(km)!.byChrom.get('chr1')!.lr === lr0, cn().map(c => [c.probes, c.maskShare ?? null]), cgh.get().cenBands.GRCh38], [{ on: false, why: 'failed' }, 'not applied (cytobands not read)', true, [[40, null], [20, null]], 'failed']);
  cgh.retryMaskBands('GRCh38'); eq('asked again', cgh.get().cenBands.GRCh38, undefined);
  cgh.setMaskBands('GRCh38', bands);
  const pm = cgh.probes(km)!.byChrom.get('chr1')!;
  eq('mask applied: state, words', [cgh.maskOf(km), maskStateText(cgh.maskOf(km)!)], [{ on: true, masked: 50, maskedValued: 50 }, 'on (cytobands acen, gvar, stalk: 50 bins left out, 50 of them with a value in the file)']);
  eq('store: masked bins have no value, the file\'s stay in memory', [nanAt(pm, 400, 420), nanAt(pm, 530, 550), Number.isNaN(lr0[400]), cgh.probeGen(km) !== gen0], [20, 20, false, true]);
  eq('store: bins of each call, the call in the band marked', cn().map(c => [c.probes, c.maskShare ?? null]), [[30, null], [10, 0.5]]);
  eq('store: noise among the bins used, counts of the file', [cgh.binStats(km)!.n, cgh.binStats(km)!.noValue, cgh.binStats(km)!.noise === sMk.noise, noise0 === sRaw.noise], [4000, 280, true, true]);
  eq('store: pools without the masked bins', [cgh.pooled(km, 100_000)!.get('chr1')!.start.includes(5000001), cgh.pooled(km, 100_000)!.get('chr1')!.start.includes(4900001)], [false, true]);
  eq('marked call listed as any other; its masked bins are not held against the minimum; an unmarked call is', [cn().length, cn().map(c => passes(cgh.get(), c)), cn().map(c => passes({ ...cgh.get(), filter: { ...cgh.get().filter, minProbes: 15 } }, c)), isAnalysed({ ...cn()[0], probes: 2 }, 3, 0), isAnalysed({ ...cn()[1], probes: 0 }, 3, 0), isAnalysed({ ...cn()[1], probes: 0 }, 3, 500)], [2, [true, true], [true, true], false, true, false]);
  eq('bins of a window left out by the mask (the call window says so)', [cgh.maskedIn(km, 'chrX', 3000001, 3200000), cgh.maskedIn(km, 'chr1', 1, 30e6), cgh.maskedIn(km, 'chr1', 5200001, 6300000), cgh.maskedIn(km, 'chr2', 1, 30e6)], [10, 40, 0, 0]);
  // the page's own segmentation: on the bins used; computed again when the switch changes
  await wait(400);
  eq('own segmentation on by default for a WisecondorX patient, as for an array', [!!cgh.get().binOff[km], cgh.probeCallsOf(km)?.events.length], [false, 1]);
  cgh.setBinCalls(km, false);
  eq('switched off: no result, said by the state', [cgh.get().binOff[km], cgh.probeCallsOf(km)], [true, null]);
  cgh.setBinCalls(km, true); await wait(400);
  {
    // an event of the page's segmentation made a call (from CBS): listed, dirty, exported with its source and the settings, read back, taken off again
    const ev = { chrom: 'chr2', start: 1000001, end: 1500000, kind: 'loss' as const, mean: -0.8, n: 50 };
    const add = cgh.addCbsCall(ev, km)!, xs = () => cgh.get().files[0].samples[0].cnvs;
    eq('added from CBS: a call of the patient, its type and mark, the patient to export', [xs().length, add.fromCbs, add.typeText, add.id.endsWith('|cbs'), add.logRatio, add.z ?? null, cgh.get().dirtyKeys[km]], [3, true, 'Loss (from CBS)', true, -0.8, null, true]);
    eq('added twice: still one call', [cgh.addCbsCall(ev, km)!.id === add.id, xs().length], [true, 3]);
    cgh.setClass(add, 'Uncertain significance');
    const cellC = { band: () => '', copies: () => '', iscn: () => '', cls: (c: any) => cgh.get().classes[c.id] ?? '', note: () => '' };
    const outC = exportWcx(cgh.get().files[0], new Date('2026-12-05T10:00:00Z'), { cbs: 'CBS, sensitivity normal (t = 8), bins >= 3, |mean log2| >= 0.25' }, cellC), lc = outC.trimEnd().split('\n');
    eq('export: the header says the calls from CBS and the settings', lc.find(l => l.startsWith('# Calls from CBS')), '# Calls from CBS: 1, added by the reader from this page\'s segmentation of the bins (CBS, sensitivity normal (t = 8), bins >= 3, |mean log2| >= 0.25); not called by WisecondorX');
    eq('export: its row, type, class and source', lc.find(l => l.startsWith('chr2\t1000001'))?.split('\t').filter((_, i) => [5, 6, 11, 14].includes(i)), ['Loss', '50', 'Uncertain significance', 'from CBS']);
    const backC = parseWcxExport(outC, x => 'k9:' + x, 'DEMO.wisecondorx-calls.txt'), bc = backC.cnvs.find(c => c.chrom === 'chr2');
    eq('read back: the call from CBS stays one, the others the tool\'s', [bc?.fromCbs, bc?.typeText, bc?.classification, backC.cnvs.filter(c => c.fromCbs).length], [true, 'Loss (from CBS)', 'Uncertain significance', 1]);
    eq('an older export (no source column): every call is the tool\'s', parseWcxExport(outC.replace(/\t(WisecondorX|from CBS)$/gm, '').replace('\tCall source', ''), x => x, 'x.txt').cnvs.some(c => c.fromCbs), false);
    cgh.removeCbsCall(add);
    eq('taken off: the tool\'s calls left, its class dropped', [xs().length, xs().some(c => c.fromCbs), cgh.get().classes[add.id] ?? null], [2, false, null]);
  }
  const evOn = cgh.probeCallsOf(km)?.events.map(e => [e.chrom, e.start, e.end, e.n]);
  eq('own segmentation under the mask: the gain ends before the masked bins', evOn, [['chr1', 6000001, 6300000, 30]]);
  // the export: every call, the mask's state, the column; read back
  const fm = cgh.get().files[0], cell = { band: () => '', copies: () => '', iscn: () => '', cls: () => '', note: () => '' };
  const outM = exportWcx(fm, new Date('2026-12-03T10:00:00Z'), { stats: cgh.binStats(km), mask: cgh.maskOf(km) }, cell), lm = outM.trimEnd().split('\n');
  eq('export: the mask\'s state', lm.find(l => l.startsWith('# Centromere')), '# Centromere / heterochromatin mask: on (cytobands acen, gvar, stalk: 50 bins left out, 50 of them with a value in the file); calls with 50 % or more of their length in these bands say yes in the column "In masked bands" (marked on the page, listed as any other)');
  eq('export: every call, marked or not', lm.slice(-2).map(l => l.split('\t').filter((_, i) => [0, 1, 6, 13].includes(i))), [['chr1', '6000001', '30', 'no'], ['chrX', '3000001', '10', 'yes']]);
  const backM = parseWcxExport(outM, s => 'k3:' + s, 'DEMO.wisecondorx-calls.txt');
  eq('read back: mask on, one call marked, both calls', [backM.mask, backM.inMask, backM.cnvs.length], [true, 1, 2]);
  // switched off: the file's values, counts, noise; the own segmentation computed again
  cgh.setCenMask(false);
  eq('off: state, setting kept', [cgh.maskOf(km), JSON.parse(store.get('sashimi.cghView')!).cenMask], [{ on: false, why: 'off' }, false]);
  eq('off: the file\'s values back (the same arrays), counts, no mark, noise', [cgh.probes(km)!.byChrom.get('chr1')!.lr === lr0, cn().map(c => [c.probes, c.maskShare ?? null]), cgh.binStats(km)!.noise === noise0, cgh.maskedIn(km, 'chrX', 3000001, 3200000), cgh.probeGen(km) === gen0], [true, [[40, null], [20, null]], true, 0, true]);
  eq('off: own segmentation out of date at once', cgh.probeCallsOf(km), null);
  await wait(400);
  eq('off: own segmentation computed again on every bin', cgh.probeCallsOf(km)?.events.map(e => [e.chrom, e.start, e.end, e.n]), [['chr1', 6000001, 6400000, 40]]);
  const outOff = exportWcx(cgh.get().files[0], new Date('2026-12-03T10:00:00Z'), { stats: cgh.binStats(km), mask: cgh.maskOf(km) }, cell);
  eq('export off: state said, no call marked', [outOff.split('\n').find(l => l.startsWith('# Centromere')), parseWcxExport(outOff, s => s, 'x').mask, parseWcxExport(outOff, s => s, 'x').inMask], ['# Centromere / heterochromatin mask: off (every bin and call shown)', false, 0]);
  // an array patient and a read-depth scan's patient beside it: nothing of theirs follows the switch
  const probeText2 = ['AMADID\t000000\thg38', 'Probe Name\tChrName\tStart\tStop\tFeatureNum\tDescription\tName of Gene\tNormalized log ratio(ARR2)\t',
    ...Array.from({ length: 900 }, (_, i) => `P${i}\t1\t${4.9e6 + i * 2000}\t${4.9e6 + i * 2000 + 59}\t${i}\t\t\t${((i >= 300 && i < 340 ? -0.9 : 0) + gauss() * 0.1).toFixed(4)}`)].join('\n') + '\n';
  await cgh.add([file('CGH_Log_Ratio_ARR2.txt', probeText2)]); await wait(200); cgh.accept(3); await wait(400);
  const scanText = ['# invented bins', 'chromosome\tstart\tend\tgene\tdepth\tlog2', ...Array.from({ length: 900 }, (_, i) => `chr1\t${4_900_000 + i * 2000}\t${4_900_000 + (i + 1) * 2000}\t-\t1\t${((i >= 500 && i < 560 ? 0.58 : 0) + gauss() * 0.05).toFixed(4)}`)].join('\n') + '\n';
  const ks = cgh.addComputed({ name: 'SCAN bins', sample: 'SCAN', build: 'GRCh38', text: scanText, sex: 'female', open: false }); await wait(500);
  const ka = cgh.get().files.find(f => f.name.includes('ARR2'))!.samples[0].key;
  const snap = () => [ka, ks].map(q => ({ lr: cgh.probes(q)!.byChrom.get('chr1')!.lr, gen: cgh.probeGen(q), ev: JSON.stringify(cgh.probeCallsOf(q)?.events.map(e => [e.start, e.end, e.n, e.mean])), cnvs: JSON.stringify(cgh.get().files.find(f => f.samples[0].key === q)!.samples[0].cnvs), mask: cgh.maskOf(q), n: cgh.get().files.find(f => f.samples[0].key === q)!.samples[0].cnvs.length }));
  const a0 = snap();
  eq('array and scan patients: calls found (the array\'s lie on the masked band of the invented cytobands)', a0.map(x => [x.n > 0, x.mask]), [[true, null], [true, null]]);
  cgh.setCenMask(true); await wait(400);
  const a1 = snap();
  eq('array and scan patients untouched by the mask: same arrays, version, events, calls', a1.map((x, i) => [x.lr === a0[i].lr, x.gen === a0[i].gen, x.ev === a0[i].ev, x.cnvs === a0[i].cnvs, x.mask]), [[true, true, true, true, null], [true, true, true, true, null]]);
  eq('while the WisecondorX patient is masked again', [cgh.maskOf(km)?.on, cn().map(c => [c.probes, c.maskShare ?? null]), cgh.probeCallsOf(km)?.events.map(e => [e.end, e.n])], [true, [[30, null], [10, 0.5]], [[6300000, 30]]]);
  // an exported table added again states the mask it was made with: said, the switch is not touched
  cgh.setCenMask(true); cgh.remove(km); await wait(50);
  await cgh.add([file('DEMO.wisecondorx-calls.txt', outOff)]); await wait(150);
  eq('re-import of a table exported with the mask off: the switch stays on, said', [cgh.get().view.cenMask, pend()?.notes.some(n => /mask off; the switch is on here and is not changed/.test(n))], [true, true]);
  cgh.cancel();
  await cgh.add([file('DEMO.wisecondorx-calls.txt', outM), file('DEMO_bins.bed', bt2)]); await wait(250);
  eq('re-import of a table exported with the mask on: nothing said, the same state (bins of each call, the mark)', [cgh.get().view.cenMask && !pend()?.notes.some(n => /is not changed/.test(n)), pf()[0].build, pf()[0].samples[0].cnvs.map(c => [c.probes, c.maskShare ?? null]), cgh.maskOf(pf()[0].samples[0].key)], [true, 'GRCh38', [[30, null], [10, 0.5]], { on: true, masked: 50, maskedValued: 50 }]);
  cgh.cancel();
  {
    // a saved page (cgh.snapshot / restore, the exported page): a call from CBS and the switch come back; an older save (binCalls, no binOff) restores
    await cgh.add([file('DEMO_bins.bed', bt2), file('DEMO_aberrations.bed', aberText)]); await wait(250); cgh.setPendingBuild(pf()[0].id, 'GRCh38'); cgh.accept(3); await wait(400);
    const k = cgh.get().files.find(f => f.wcx)!.samples[0].key, add = cgh.addCbsCall({ chrom: 'chr2', start: 1000001, end: 1500000, kind: 'loss', mean: -0.8, n: 50 }, k)!;
    cgh.setBinCalls(k, false);
    const snap = (await cgh.snapshot())!;
    cgh.setBinCalls(k, true); cgh.restore(snap);
    const x = cgh.get().files.find(f => f.wcx)!.samples[0];
    eq('restored: the call from CBS, the switch off', [x.cnvs.some(c => c.id === add.id && c.fromCbs), !!cgh.get().binOff[k]], [true, true]);
    const { unpackCgh, packCgh } = await import('../src/components/sashimi/cnvSnapshot');
    const old = unpackCgh<any>(snap); delete old.state.binOff; old.state.binCalls = {};
    cgh.restore(packCgh(old));
    eq('an older save (no binOff): restored, every patient segmented', [cgh.get().binOff, 'binCalls' in cgh.get()], [{}, false]);
  }
  console.log(bad ? `${bad} FAILED` : 'all ok'); process.exit(bad ? 1 : 0);
})();
