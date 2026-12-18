// Store checks of the review fixes (invented data only): a zip whose table waits for its columns keeps its probes for
// it, a table read again with other columns keeps its probes, new probes during a reading, a worker error; the build
// concordance (a table stating none takes its probe file's, a build chosen that differs never drops the probes), a
// zip's probe file whose signal is asked, a mapping remembered without its signal, the examples read without a question.
// The worker is a stand-in (globalThis.TestWorker). Run:
// node -e "require('esbuild').build({entryPoints:['scripts/cnv-store-check.ts'],bundle:true,platform:'node',outfile:'/tmp/cnv-store-check.cjs',logLevel:'warning',plugins:[{name:'w',setup(b){b.onResolve({filter:/[?]worker/},()=>({path:'w',namespace:'w'}));b.onLoad({filter:/.*/,namespace:'w'},()=>({contents:'export default class{constructor(){return new globalThis.TestWorker()}}',loader:'js'}))}}]})" && node /tmp/cnv-store-check.cjs
import { zipSync, strToU8 } from 'fflate';
import { cgh, displayed, compared, trioOf } from '../src/components/sashimi/cnvStore';
import { parseCghFile } from '../src/components/sashimi/cnvIntervals';
import { parseProbes } from '../src/components/sashimi/cnvProbes';
import { detect } from '../src/components/sashimi/cnvSegment';
import { rememberMap, guessSignal, type MapSpec } from '../src/components/sashimi/cnvMapping';
import { loadExamples } from '../src/components/sashimi/cnvExamples';
// the browser's storage, for the remembered mappings (column names only)
const store = new Map<string, string>();
(globalThis as any).localStorage = { getItem: (k: string) => store.get(k) ?? null, setItem: (k: string, v: string) => { store.set(k, v); }, removeItem: (k: string) => { store.delete(k); } };
let bad = 0;
const eq = (name: string, got: unknown, want: unknown) => { const ok = JSON.stringify(got) === JSON.stringify(want); if (!ok) bad++; console.log(ok ? 'ok  ' : 'FAIL', name, '|', JSON.stringify(got), ok ? '' : `| want ${JSON.stringify(want)}`); };
const wait = (ms: number) => new Promise(r => setTimeout(r, ms));
/** the stand-in worker: reads after `delay` ms; `mode` 'err' answers the probe calls with an error, 'bad' also gives probes the page cannot segment */
const W = { delay: 30, mode: 'ok' as 'ok' | 'err' | 'bad' };
(globalThis as any).TestWorker = class {
  onmessage: ((e: { data: unknown }) => void) | null = null; onerror: (() => void) | null = null;
  postMessage(m: any) {
    setTimeout(() => {
      let data: unknown;
      if (m.parse) {
        const p = parseProbes(m.parse, m.spec);
        data = { id: m.id, result: { ...p, byChrom: new Map([...p.byChrom].map(([c, x]) => [c, W.mode === 'bad' ? { ...x, lr: undefined, name: '' } : { ...x, name: x.name.join('\n') }])) } };
      } else data = W.mode === 'ok' ? { id: m.id, result: detect({ sample: '', build: m.build, n: 0, byChrom: m.byChrom, dlrs: null }, m.opts, m.male) } : { id: m.id, error: 'boom' };
      this.onmessage?.({ data });
    }, W.delay);
  }
  terminate() { /* */ }
};
let seed = 7; const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
const gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd());
/** an invented probe file: n probes on chr1, a loss of 20 probes at -0.9 */
const probeText = (sample: string, n: number) => ['AMADID\t000000\thg19', `Probe Name\tChrName\tStart\tStop\tFeatureNum\tDescription\tName of Gene\tNormalized log ratio(${sample})\t`,
  ...Array.from({ length: n }, (_, i) => `P${i}\t1\t${1e6 + i * 5000}\t${1e6 + i * 5000 + 59}\t${i}\t\t\t${(gauss() * 0.13 + (i >= 400 && i < 420 ? -0.9 : 0)).toFixed(4)}`)].join('\n') + '\n';
const file = (name: string, b: Uint8Array | string) => new File([typeof b === 'string' ? strToU8(b) : b], name);
/** a table whose columns are not recognised (the mapping dialog) */
const odd = 'Alpha\tBeta\tGamma\tDelta\nchr1\t3000000\t3100000\tfoo\nchr2\t5000000\t5200000\tbar\n';
const spec = { cols: { chrom: 0, start: 1, stop: 2, pos: -1, type: 3, copies: -1, iscn: -1, lr: -1, probes: -1, size: -1, band: -1, genes: -1, cls: -1, note: -1, sample: -1, sup: -1 },
  opts: { delim: '\t', headerRow: 0, zeroBased: false, sizeUnit: 'kb' as const, build: null, typeMap: { foo: 'loss' as const, bar: 'gain' as const } } };

(async () => {
  // review 4: a zip whose table waits for its columns, with a probe file: no probes-only patient; the probes go to the mapped table
  await cgh.add([file('DEMOZ.zip', zipSync({ 'z/calls.txt': strToU8(odd), 'z/CGH_Log_Ratio.txt': strToU8(probeText('DEMOZ', 1000)) }))]);
  const s1 = cgh.get();
  eq('zip: table asked, probes held with it', [s1.toMap.length, s1.toMap[0]?.probes?.length, s1.pending?.files.length ?? 0], [1, 1, 0]);
  const m1 = parseCghFile(s1.toMap[0].text, s1.toMap[0].name, s1.toMap[0].fallback, spec);
  cgh.mapped(m1);
  const s2 = cgh.get(), k1 = m1.samples[0].key;
  eq('mapped: one patient, with the probes', [s2.pending?.files.length, s2.pending?.files[0].format, cgh.hasProbes(k1)], [1, 'interval', true]);
  // review 1: read again with other columns: new keys, the probes moved to them
  cgh.remap(s2.pending!.files[0]);
  const h = cgh.get().toMap[0], m2 = parseCghFile(h.text, h.name, h.fallback, spec);
  cgh.mapped(m2);
  const k2 = m2.samples[0].key;
  eq('remapped: probes under the new key only', [k1 !== k2, cgh.hasProbes(k2), cgh.hasProbes(k1)], [true, true, false]);
  cgh.cancel();
  // review 2: new probes while the former ones are being read: the new ones read, the probe calls made
  W.delay = 60;
  await cgh.add([file('DEMOR.zip', zipSync({ 'r/calls.txt': strToU8('Chromosome\tStart\tEnd\tType\nchr1\t3000000\t3100000\tDeletion\n'), 'r/CGH_Log_Ratio.txt': strToU8(probeText('DEMOR', 1000)) }))]);
  const k3 = cgh.get().pending!.files[0].samples[0].key;
  cgh.probes(k3);
  await wait(10);
  await cgh.add([file('CGH_Log_Ratio_DEMOR.txt', probeText('DEMOR', 800))]);
  cgh.runProbeCalls([k3]);
  await wait(400);
  eq('new probes read, calls made', [cgh.probes(k3)?.n, !!cgh.probeCallsOf(k3), cgh.probeCallsOf(k3)?.events.length], [800, true, 1]);
  cgh.cancel();
  // review 5: the worker answers with an error and the page's own try fails too: settled, said, the queue goes on
  W.delay = 5; W.mode = 'bad';
  await cgh.add([file('CGH_Log_Ratio_DEMOE.txt', probeText('DEMOE', 600))]);
  const k4 = cgh.get().pending!.files[0].samples[0].key;
  await wait(200);
  eq('error said', [cgh.probeErrorOf(k4)?.length ? 'set' : null, cgh.probeCallsOf(k4)], ['set', null]);
  W.mode = 'err';
  await cgh.add([file('CGH_Log_Ratio_DEMOF.txt', probeText('DEMOF', 600))]);
  const k5 = cgh.get().pending!.files.find(f => f.samples[0].name === 'DEMOF')!.samples[0].key;
  await wait(200);
  eq('worker error, page fallback: calls made', [cgh.probeErrorOf(k5), cgh.probeCallsOf(k5)?.events.length], [null, 1]);
  // build concordance: a probe file goes to the table of its name only when their builds do not differ
  cgh.cancel(); W.mode = 'ok';
  const table = (name: string, genome: string | null) => `${genome ? `Genome\t${genome}\n` : ''}Record Name\t${name}\nChromosome\tStart\tStop\tType\nchr1\t3000000\t3100000\tDeletion\n`;
  await cgh.add([file('same.txt', table('DEMOB1', 'hg19')), file('CGH_Log_Ratio_DEMOB1.txt', probeText('DEMOB1', 600))]);
  const pB1 = cgh.get().pending!;
  eq('same build (hg19 = GRCh37): attached as before', [pB1.files.length, cgh.hasProbes(pB1.files[0].samples[0].key)], [1, true]);
  cgh.cancel();
  await cgh.add([file('other.txt', table('DEMOB2', 'GRCh38')), file('CGH_Log_Ratio_DEMOB2.txt', probeText('DEMOB2', 600))]);
  const pB2 = cgh.get().pending!, tB2 = pB2.files.find(f => f.format === 'interval')!, oB2 = pB2.files.find(f => f.format === 'probes');
  eq('different builds: not attached, kept apart, said', [pB2.files.length, cgh.hasProbes(tB2.samples[0].key), !!oB2 && cgh.hasProbes(oB2.samples[0].key), oB2?.build, oB2?.warnings.filter(w => /^build mismatch/.test(w)).length], [2, false, true, 'GRCh37', 1]);
  cgh.cancel();
  // review 2: a table stating no build takes the build its probe file states (nothing drawn on an assumed other build)
  await cgh.add([file('nobuild.txt', table('DEMOB3', null)), file('CGH_Log_Ratio_DEMOB3.txt', probeText('DEMOB3', 600))]);
  const tB3 = cgh.get().pending!.files[0], kB3 = tB3.samples[0].key;
  eq('R2 table without a build + probes on hg19: attached, the table on the probe file\'s build, flagged for the question', [cgh.get().pending!.files.length, tB3.build, tB3.buildPicked, tB3.buildFrom, cgh.hasProbes(kB3), cgh.probeBuildOf(kB3)], [1, 'GRCh37', true, 'probes', true, 'GRCh37']);
  // review 4: a build chosen that differs from the probes': the probes are never dropped (a separate probes-only patient), and come back when a build that fits is chosen
  cgh.setPendingBuild(tB3.id, 'GRCh38');
  const pB4 = cgh.get().pending!, tB3b = pB4.files.find(f => f.format === 'interval')!, oB4 = pB4.files.find(f => f.format === 'probes');
  eq('R4 GRCh38 chosen, probes on hg19: not attached, kept as a probes-only patient, said on both', [tB3b.build, tB3b.buildPicked, tB3b.buildFrom ?? null, cgh.hasProbes(kB3), pB4.files.length, !!oB4 && cgh.hasProbes(oB4.samples[0].key), oB4?.build, oB4?.name, oB4?.samples[0].name,
    oB4?.warnings.filter(w => /^build mismatch/.test(w)).length, tB3b.warnings.filter(w => /not attached while the builds differ/.test(w)).length], ['GRCh38', true, null, false, 2, true, 'GRCh37', 'CGH_Log_Ratio_DEMOB3.txt', 'DEMOB3', 1, 1]);
  await wait(200);
  eq('R4 the probes kept are read: the probes-only patient has its probes and calls', [cgh.probes(oB4!.samples[0].key)?.n, cgh.probeCallsOf(oB4!.samples[0].key)?.events.length], [600, 1]);
  cgh.setPendingBuild(tB3.id, 'GRCh37');
  const pB5 = cgh.get().pending!, tB3c = pB5.files[0];
  eq('R4 GRCh37 chosen again: the probes back with their table, the probes-only patient gone, the warning too', [pB5.files.length, tB3c.format, tB3c.build, cgh.hasProbes(kB3), cgh.probes(kB3)?.n ?? 'reading', tB3c.warnings.filter(w => /probe file|build/.test(w)).length], [1, 'interval', 'GRCh37', true, 600, 0]);
  cgh.setPendingBuild(tB3.id, 'GRCh38'); cgh.setPendingBuild(tB3.id, null);
  const tB3d = cgh.get().pending!.files;
  eq('R4 "as the probe file" chosen after a mismatch: attached again, the probe file\'s build', [tB3d.length, tB3d[0].build, tB3d[0].buildFrom, cgh.hasProbes(kB3)], [1, 'GRCh37', 'probes', true]);
  cgh.cancel();
  // review 2, other paths: hg38 probes; a zip; a table stating its build; probes stating none; a table already loaded
  const hg38 = (t: string) => t.replace('\thg19', '\thg38');
  await cgh.add([file('nobuild38.txt', table('DEMOB6', null)), file('CGH_Log_Ratio_DEMOB6.txt', hg38(probeText('DEMOB6', 600)))]);
  const tB6 = cgh.get().pending!.files[0];
  eq('R2 probes on hg38: the table on GRCh38, not on the assumed GRCh37', [cgh.get().pending!.files.length, tB6.build, tB6.buildFrom, cgh.hasProbes(tB6.samples[0].key)], [1, 'GRCh38', 'probes', true]);
  cgh.cancel();
  await cgh.add([file('DEMOB7.zip', zipSync({ 'calls.txt': strToU8(table('DEMOB7', null)), 'CGH_Log_Ratio.txt': strToU8(hg38(probeText('other name', 600))) }))]);
  const tB7 = cgh.get().pending!.files[0];
  eq('R2 in a zip: the same', [cgh.get().pending!.files.length, tB7.build, tB7.buildFrom, cgh.hasProbes(tB7.samples[0].key)], [1, 'GRCh38', 'probes', true]);
  cgh.cancel();
  const noBuild = (t: string) => t.replace('AMADID\t000000\thg19', 'AMADID\t000000');
  await cgh.add([file('stated.txt', table('DEMOB8', 'hg38')), file('CGH_Log_Ratio_DEMOB8.txt', noBuild(probeText('DEMOB8', 600)))]);
  const tB8 = cgh.get().pending!.files[0];
  eq('R2 a table stating its build, probes stating none: unchanged (attached, the table\'s build, no flag)', [cgh.get().pending!.files.length, tB8.build, tB8.buildPicked ?? false, tB8.buildFrom ?? null, cgh.hasProbes(tB8.samples[0].key)], [1, 'GRCh38', false, null, true]);
  cgh.cancel();
  await cgh.add([file('none.txt', table('DEMOB9', null)), file('CGH_Log_Ratio_DEMOB9.txt', noBuild(probeText('DEMOB9', 600)))]);
  const tB9 = cgh.get().pending!.files[0];
  eq('R2 neither states a build: unchanged (attached, GRCh37 assumed, to choose)', [tB9.build, tB9.buildPicked ?? false, tB9.buildFrom ?? null, cgh.hasProbes(tB9.samples[0].key)], [null, false, null, true]);
  cgh.cancel();
  // a table loaded with GRCh37 assumed (annotated and drawn on it) never takes hg38 probes afterwards; hg19 ones are attached
  await cgh.add([file('loaded.txt', table('DEMOB10', null))]); cgh.accept(3);
  const kB10 = cgh.get().files.find(f => f.samples[0].name === 'DEMOB10')!.samples[0].key;
  await cgh.add([file('CGH_Log_Ratio_DEMOB10.txt', hg38(probeText('DEMOB10', 600)))]);
  const oB10 = cgh.get().pending!.files[0];
  eq('R2 loaded table (GRCh37 assumed) + hg38 probes later: not attached, a probes-only patient, said', [cgh.hasProbes(kB10), oB10.format, oB10.build, /^build mismatch: this probe file is on GRCh38, the table of "DEMOB10" on GRCh37 \(assumed/.test(oB10.warnings[0] ?? '')], [false, 'probes', 'GRCh38', true]);
  cgh.cancel();
  await cgh.add([file('CGH_Log_Ratio_DEMOB10.txt', probeText('DEMOB10', 600))]);
  eq('R2 loaded table (GRCh37 assumed) + hg19 probes later: attached', [cgh.hasProbes(kB10), cgh.get().pending?.files.length ?? 0], [true, 0]);
  cgh.cancel(); cgh.remove(kB10);

  // review 5: in a zip with exactly one table, a probe file whose signal is asked goes to that table after the dialog, whatever its sample name
  const generic = (lrHead: string, n = 2500) => [`chrom\tposition\t${lrHead}`, ...Array.from({ length: n }, (_, i) => `1\t${1e6 + i * 5000}\t${(gauss() * 0.13 + (i >= 400 && i < 420 ? -0.9 : 0)).toFixed(4)}`)].join('\n') + '\n';
  const pspec = (sample: string) => [{ delim: '\t', headerRow: 0, chrom: 0, start: 1, end: -1, lr: 2, name: -1, sample, zeroBased: false, build: null, layout: 'columns chosen', signal: 'log2' as const }];
  await cgh.add([file('DEMOZ5.zip', zipSync({ 'calls.txt': strToU8(table('DEMOZ5', 'hg19')), 'array_7.txt': strToU8(generic('LogRatio')) }))]);
  const s5 = cgh.get(), k5t = s5.pending!.files[0].samples[0].key;
  eq('R5 zip, one table + a probe file with a bare LogRatio: asked, with its target', [s5.toMap.length, s5.toMap[0]?.target === k5t, s5.pending!.files.length, cgh.hasProbes(k5t)], [1, true, 1, false]);
  cgh.mappedProbes(pspec('array_7'));
  const s5b = cgh.get();
  eq('R5 after the dialog: attached to the zip\'s table (no probes-only patient), as a native probe file', [s5b.toMap.length, s5b.pending!.files.length, s5b.pending!.files[0].format, cgh.hasProbes(k5t)], [0, 1, 'interval', true]);
  cgh.cancel();
  // the zip's table waits for its columns too: asked first, then the probe file, which goes to its sample
  await cgh.add([file('DEMOZ6.zip', zipSync({ 'calls.txt': strToU8(odd), 'array_8.txt': strToU8(generic('LogRatio')) }))]);
  const s6 = cgh.get();
  eq('R5 zip, table and probe file both asked: the table first', [s6.toMap.length, /calls\.txt$/.test(s6.toMap[0]?.name ?? ''), !!s6.toMap[0]?.zip && s6.toMap[0].zip === s6.toMap[1]?.zip], [2, true, true]);
  const m6 = parseCghFile(s6.toMap[0].text, s6.toMap[0].name, s6.toMap[0].fallback, spec);
  cgh.mapped(m6);
  eq('R5 the table mapped: the probe file\'s target is its sample', cgh.get().toMap[0]?.target, m6.samples[0].key);
  cgh.mappedProbes(pspec('array_8'));
  eq('R5 both mapped: one patient, with the probes', [cgh.get().pending!.files.length, cgh.hasProbes(m6.samples[0].key)], [1, true]);
  cgh.cancel();
  // alone (no zip): by sample name as before (no table of that name: a probes-only patient)
  await cgh.add([file('t.txt', table('DEMOZ7', 'hg19')), file('array_9.txt', generic('LogRatio'))]);
  eq('R5 not in a zip: asked without a target', [cgh.get().toMap.length, cgh.get().toMap[0]?.target ?? null], [1, null]);
  cgh.mappedProbes(pspec('array_9'));
  eq('R5 not in a zip: by name, so a probes-only patient', cgh.get().pending!.files.map(f => f.format), ['interval', 'probes']);
  cgh.cancel();

  // review 1: a mapping remembered without its signal, on a log-ratio header that does not say it: the dialog, prefilled with the remembered columns
  const oldSpec: MapSpec = { cols: { chrom: 0, start: 1, stop: 2, pos: -1, type: -1, copies: -1, iscn: -1, lr: 4, probes: 3, size: -1, band: -1, genes: -1, cls: -1, note: 5, sample: -1, sup: -1 },
    opts: { delim: ';', headerRow: 0, zeroBased: true, sizeUnit: 'kb', build: 'GRCh38', typeMap: {} } };
  const head1 = ['Chrom', 'Begin', 'Finish', 'Markers', 'LR', 'Remark'];
  const t1 = [head1.join(';'), 'chr1;1000000;2000000;12;-0.29;first', 'chr2;3000000;3500000;8;0.17;second', 'chr3;500000;900000;9;-0.31;third'].join('\n') + '\n';
  rememberMap(head1, oldSpec);
  await cgh.add([file('lab.csv', t1)]);
  const s1a = cgh.get(), it = s1a.toMap[0];
  eq('R1 remembered mapping without a signal, LR header: the dialog, prefilled, to confirm (not the by-names reading)', [s1a.toMap.length, it?.ask, it?.spec?.cols.lr, it?.spec?.cols.note, it?.spec?.opts.zeroBased, it?.spec?.opts.build, it?.spec?.opts.signal ?? null, s1a.pending?.files.length ?? 0], [1, 'signal', 4, 5, true, 'GRCh38', null, 0]);
  // what the dialog does: the Signal preselected from the values, confirmed, the mapping stored with it
  const g1 = guessSignal([-0.29, 0.17, -0.31], { calls: true });
  const conf: MapSpec = { ...it.spec!, opts: { ...it.spec!.opts, signal: g1.type } };
  const f1 = parseCghFile(it.text, it.name, it.fallback, conf);
  rememberMap(head1, conf); cgh.mapped(f1);
  const c1 = cgh.get().pending!.files[0].samples[0].cnvs;
  eq('R1 confirmed (log10 suggested from the values): the remembered columns used, values converted', [g1.type, c1.length, c1[0].start, c1[0].probes, c1[0].note, +c1[0].logRatio!.toFixed(2), cgh.get().pending!.files[0].build], ['log10', 3, 1000001, 12, 'first', -0.96, 'GRCh38']);
  cgh.cancel();
  await cgh.add([file('lab2.csv', t1)]);
  const s1b = cgh.get();
  eq('R1 the next file of that header: read by the stored mapping with its signal, no dialog', [s1b.toMap.length, s1b.pending?.files[0]?.remembered, s1b.pending?.files[0]?.spec?.opts.signal, +s1b.pending!.files[0].samples[0].cnvs[1].logRatio!.toFixed(2)], [0, true, 'log10', 0.56]);
  cgh.cancel();
  // a remembered mapping without a signal on CytoGenomics' own Mean Log Ratio (native, log2): used as before, no dialog
  const head2 = ['Chromosome', 'Start', 'Stop', 'Kind', 'Mean Log Ratio'];
  rememberMap(head2, { cols: { ...oldSpec.cols, lr: 4, probes: -1, note: -1, type: 3 }, opts: { delim: '\t', headerRow: 0, zeroBased: false, sizeUnit: 'kb', build: null, typeMap: { minus: 'loss' } } });
  await cgh.add([file('native.txt', `${head2.join('\t')}\nchr1\t1000000\t2000000\tminus\t-0.9\n`)]);
  const s1c = cgh.get();
  eq('R1 a native header: the remembered mapping read as log2 as before', [s1c.toMap.length, s1c.pending?.files[0]?.remembered, s1c.pending?.files[0]?.samples[0].cnvs[0].logRatio], [0, true, -0.9]);
  cgh.cancel();
  // review 3: every built-in example (table + probes) loads without a question
  await loadExamples('all');
  eq('R3 the five examples: no dialog, five patients', [cgh.get().toMap.length, cgh.get().pending?.files.length, cgh.get().pending?.errors.length], [0, 5, 0]);
  cgh.cancel();
  // a computed patient (a read-depth scan): run again, its classes and notes follow to the calls of the same coordinates;
  // its bins replaced under another setting (replaceComputed): same key, same rule; a snapshot put back at once
  W.mode = 'ok'; W.delay = 5;
  const bins = (lossAt: number, second: boolean) => ['# scan', 'chromosome\tstart\tend\tgene\tdepth\tlog2',
    ...Array.from({ length: 600 }, (_, i) => `chr2\t${i * 100000}\t${(i + 1) * 100000}\tb${i}\t30\t${(gauss() * 0.03 + (i >= lossAt && i < lossAt + 20 ? -0.9 : second && i >= 500 && i < 520 ? 0.55 : 0)).toFixed(4)}`)].join('\n') + '\n';
  const scanArgs = (text: string) => ({ name: 'S.depth-scan.tsv', sample: 'S · depth', build: 'GRCh38' as const, text, sex: 'female' as const, open: false, opts: { minProbes: 5, minLr: 0.4 }, bin: 100000, source: 'index' as const,
    meta: [['GC correction', 'on']] as [string, string][], keepNote: (n: string) => !n.startsWith('reads MAPQ') });
  const callsOf = (k: string) => cgh.get().files.flatMap(f => f.samples).find(x => x.key === k)?.cnvs ?? [];
  const settle = async (k: string) => { for (let i = 0; i < 200 && !(cgh.probeCallsOf(k) && callsOf(k).length); i++) await wait(10); };
  const kA = cgh.addComputed(scanArgs(bins(100, true))); await settle(kA);
  const cA = callsOf(kA);
  eq('scan: two calls, the page not opened, its source kept', [cA.map(c => `${c.start}-${c.end}`), cgh.get().open, cgh.get().files.find(f => f.samples[0].key === kA)?.scan?.source], [['10000001-12000000', '50000001-52000000'], false, 'index']);
  cgh.setClass(cA[0], 'Pathogenic'); cgh.setNote(cA[0], 'seen in the father'); cgh.setClass(cA[1], 'Benign'); cgh.setNote(cA[1], 'reads MAPQ≥20: confirmed');
  // the GC switch: the first call unchanged, the second gone
  const snapA = cgh.computedSnapshot(kA);
  cgh.replaceComputed(kA, { text: bins(100, false), meta: [['GC correction', 'off']] }); await wait(1);
  eq('replaceComputed: calls asked again, the old ones shown meanwhile', [!!cgh.probeCallsOf(kA), callsOf(kA).length], [false, 2]);
  for (let i = 0; i < 200 && !cgh.probeCallsOf(kA); i++) await wait(10);
  const cB = callsOf(kA), sB = cgh.get();
  eq('replaceComputed: same key, one call left, its class and note kept, header line changed', [cB.map(c => c.id), sB.classes[cB[0].id], sB.notes[cB[0].id], sB.files.find(f => f.samples[0].key === kA)?.meta.map(m => m.join('=')).join(';')], [[cA[0].id], 'Pathogenic', 'seen in the father', 'Bins table=S.depth-scan.tsv;GC correction=off']);
  cgh.replaceComputed(kA, { text: bins(100, true), meta: [['GC correction', 'on']], snap: snapA });
  const cC = callsOf(kA), sC = cgh.get();
  eq('replaceComputed with a snapshot: at once, both calls back with their classes and notes', [!!cgh.probeCallsOf(kA), cC.map(c => c.id), cC.map(c => sC.classes[c.id]), sC.notes[cC[1].id]], [true, cA.map(c => c.id), ['Pathogenic', 'Benign'], 'reads MAPQ≥20: confirmed']);
  // the scan run again: a new patient replaces it
  const kB = cgh.addComputed(scanArgs(bins(100, true))); await settle(kB);
  const cD = callsOf(kB), sD = cgh.get();
  eq('scan again: one patient, a new key, classes carried to the same coordinates, the check\'s own note dropped, the typed one kept, still to export',
    [kB !== kA, sD.files.filter(f => f.name === 'S.depth-scan.tsv').length, cD.map(c => sD.classes[c.id]), cD.map(c => sD.notes[c.id] ?? null), !!sD.dirtyKeys[kB], Object.keys(sD.classes).some(id => id.includes(`|${kA}|`))],
    [true, 1, ['Pathogenic', 'Benign'], ['seen in the father', null], true, false]);
  const kC = cgh.addComputed(scanArgs(bins(300, false))); await settle(kC);
  eq('scan again with the call elsewhere: its call has no class; the two classes wait under the new key for a call of their coordinates (the GC switch may bring it back)', [callsOf(kC).map(c => cgh.get().classes[c.id] ?? null), Object.keys(cgh.get().classes).filter(id => id.startsWith('pc|')).map(id => id.startsWith(`pc|${kC}|`))], [[null], [true, true]]);
  // the page opened from a view: its back control, cleared when opened from the SV browser
  let went = 0;
  cgh.openFrom(kC, { label: 'GENE', go: () => { went++; } });
  eq('openFrom: open, on the patient, back kept', [cgh.get().open, cgh.get().sample === kC, cgh.get().back?.label], [true, true, 'GENE']);
  cgh.leave(); eq('leave: closed, gone back once', [cgh.get().open, went, cgh.get().back], [false, 1, null]);
  cgh.setOpen(true); eq('setOpen (the SV browser): no back', [cgh.get().open, cgh.get().back], [true, null]); cgh.leave(); eq('leave without back: closed only', [cgh.get().open, went], [false, 1]);
  // the bar's pills: patients picked in any technique shown together; a pill drops the picks; a picked patient removed leaves them
  await loadExamples('mosaic12'); for (let i = 0; i < 200 && !cgh.get().pending; i++) await wait(10); cgh.accept(3);
  const other = cgh.get().files.flatMap(f => f.samples).find(x => x.key !== kC)?.key ?? '';
  const shown = () => displayed(cgh.get()).list.map(e => e.x.key).sort();
  eq('another patient loaded for the picks', !!other, true);
  cgh.togglePick(kC); cgh.togglePick(other);
  eq('two picked: both shown, none opened (All)', [shown(), cgh.get().sample], [[kC, other].sort(), null]);
  cgh.togglePick(other); eq('one unpicked: the other alone, opened', [shown(), cgh.get().sample], [[kC], kC]);
  cgh.pickTech('all'); eq('a pill: picks dropped, all its patients', [cgh.get().picked, shown().length], [[], cgh.get().files.flatMap(f => f.samples).length]);
  cgh.togglePick(kC); cgh.togglePick(other); cgh.remove(other); eq('a picked patient removed: off the picks, the other opened', [cgh.get().picked, cgh.get().sample], [[kC], kC]);
  // a patient removed takes its classes, notes and annotations with it (else written into the page's export)
  { const x = cgh.get().files.flatMap(f => f.samples).find(y => y.cnvs.length)!, c = x.cnvs[0];
    cgh.setClass(c, 'Pathogenic'); cgh.setNote(c, 'n'); cgh.remove(x.key);
    eq('removed: its class and note gone', [c.id in cgh.get().classes, c.id in cgh.get().notes], [false, false]); }
  // the Compare tab: the trio's index call matched in a parent's calls (reciprocal overlap), de novo when in neither
  { const t3 = (name: string, start: number) => `Record Name\t${name}\nChromosome\tStart\tStop\tType\nchr1\t${start}\t${start + 100000}\tDeletion\nchr2\t5000000\t5200000\tDeletion\n`;
    cgh.clear(); await cgh.add([file('kid.txt', t3('KID', 3000000)), file('mum.txt', t3('MUM', 3010000)), file('dad.txt', `Record Name\tDAD\nChromosome\tStart\tStop\tType\nchr3\t1\t200000\tDeletion\n`)]); cgh.accept(1);
    const k = (n: string) => cgh.get().files.flatMap(f => f.samples).find(x => x.name === n)!.key;
    cgh.setSample(k('KID')); cgh.setCmp({ on: true });
    eq('compare on: no tab of one patient, none compared until picked', [cgh.get().sample, compared(cgh.get()).length], [null, 0]);
    cgh.setCmp({ trio: true, roles: { index: k('KID'), mother: k('MUM'), father: k('DAD') } });
    eq('trio: index, mother, father; both index calls from the mother', [compared(cgh.get()).map(e => e.x.name), [...trioOf(cgh.get())!.rows.values()].map(r => r.v)], [['KID', 'MUM', 'DAD'], ['mother', 'mother']]);
    cgh.setCmp({ roles: { index: k('KID'), mother: '', father: k('DAD') } });
    eq('duo (no mother): not in the father, never de novo', [...trioOf(cgh.get())!.rows.values()].map(r => r.v), ['notFather', 'notFather']);
    cgh.setCmp({ roles: { index: k('KID'), mother: k('MUM'), father: '' } });
    eq('duo (no father): from the mother where she has it', [...trioOf(cgh.get())!.rows.values()].map(r => r.v), ['mother', 'mother']);
    cgh.setCmp({ roles: { index: k('MUM'), mother: k('DAD'), father: '' } });
    eq('duo (no father): not in the mother, never de novo', [...trioOf(cgh.get())!.rows.values()].map(r => r.v), ['notMother', 'notMother']);
    cgh.setSample(k('MUM')); eq('a patient tab: compare off', cgh.get().cmp.on, false);
    cgh.setCmp({ on: true }); cgh.remove(k('DAD')); eq('two left: compare on', cgh.get().cmp.on, true); cgh.remove(k('MUM')); eq('one patient left: compare off', cgh.get().cmp.on, false); }
  // a probe file and its table: one patient when the names match, case and spaces aside; else two, until the reader attaches the probes
  { const tb = (n: string) => `Genome\thg19\nRecord Name\t${n}\nChromosome\tStart\tStop\tType\nchr1\t3000000\t3100000\tDeletion\n`, names = () => cgh.get().files.flatMap(f => f.samples).map(x => x.name).sort();
    cgh.clear(); await cgh.add([file('a.txt', tb('NAMEA')), file('CGH_Log_Ratio_a.txt', probeText(' namea ', 600))]); cgh.accept(3);
    const ka = cgh.get().files.flatMap(f => f.samples)[0].key;
    eq('names alike but for case and spaces: one patient, with the probes', [names(), cgh.hasProbes(ka)], [['NAMEA'], true]);
    cgh.clear(); await cgh.add([file('b.txt', tb('NAMEB')), file('CGH_Log_Ratio_b.txt', probeText('NAMEB_S01', 600))]); cgh.accept(3);
    const kb = (n: string) => cgh.get().files.flatMap(f => f.samples).find(x => x.name === n)!.key;
    eq('another name: two patients', names(), ['NAMEB', 'NAMEB_S01']);
    const tbl = kb('NAMEB'); cgh.attachProbes(kb('NAMEB_S01'), tbl);
    eq('attached by the reader: one patient, the table\'s, with the probes', [names(), cgh.hasProbes(tbl), cgh.get().sample], [['NAMEB'], true, tbl]);
    // the same table twice (a table and its classified export, the same calls): one patient, the classed calls with the probes
    const plainT = tb('NAMEC'), classedT = plainT.replace('Chromosome\tStart\tStop\tType', 'Chromosome\tStart\tStop\tType\tClassification').replace('\tDeletion\n', '\tDeletion\tBenign\n');
    cgh.clear(); await cgh.add([file('c.txt', plainT), file('CGH_Log_Ratio_c.txt', probeText('NAMEC', 600))]); cgh.accept(3);
    await cgh.add([file('c.classified.txt', classedT)]); cgh.accept(3);
    const xc = cgh.get().files.flatMap(f => f.samples);
    eq('a table and its classified export: one patient, classed, with the probes', [names(), xc[0].cnvs.map(c => c.classification), cgh.hasProbes(xc[0].key)], [['NAMEC'], ['Benign'], true]); }
  // the page's Clear: every patient off, nothing left to export, the view folded
  await loadExamples('mosaic12'); for (let i = 0; i < 200 && !cgh.get().pending; i++) await wait(10); cgh.accept(3);
  const r0 = cgh.get().viewReset; cgh.setShown('x'); cgh.clear();
  eq('clear: no patient, no pick, nothing dirty, no call shown, view reset', [cgh.get().files.length, cgh.get().picked, cgh.get().dirty, cgh.get().shown, cgh.get().viewReset > r0], [0, [], false, null, true]);
  console.log(bad ? `${bad} FAILED` : 'all ok'); process.exit(bad ? 1 : 0);
})();
