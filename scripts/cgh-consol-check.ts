// Unit checks of the consolidation corrections (invented data only): missing values and invalid coordinates in the
// probe parsers, the segmentation's status, the account of a patient's ISCN; the signal type of generic imports, the
// estimates suspended on gonosomes and incompatible ratios, the chrY option; the signal type suggested from the values.
// Run: npx esbuild scripts/cgh-consol-check.ts --bundle --platform=node --outfile=/tmp/cgh-consol-check.cjs && node /tmp/cgh-consol-check.cjs
import { parseProbes, type CghProbeChrom, type ProbeSpec } from '../src/components/sashimi/cghProbes';
import { signalOfHeader, lrSignalOf, isLrName, NATIVE_LR_HEADERS, guessSignal, NeedsMapping } from '../src/components/sashimi/cghMapping';
import { estCopies, estWhyNot, mosaicOf, NO_ESTIMATE } from '../src/components/sashimi/cghMosaic';
import { detect, SEG_DEFAULTS, coverageText, subSegments } from '../src/components/sashimi/cghSegment';
import { parseCghFile, classifiedName, type CghCnv } from '../src/components/sashimi/cghIntervals';
import { callIscn, patientIscnReport, incompleteIscn } from '../src/components/sashimi/cghIscn';
let bad = 0;
const eq = (name: string, got: unknown, want: unknown) => { const ok = JSON.stringify(got) === JSON.stringify(want); if (!ok) bad++; console.log(ok ? 'ok  ' : 'FAIL', name, '|', JSON.stringify(got), ok ? '' : `| want ${JSON.stringify(want)}`); };
const enc = (t: string) => new TextEncoder().encode(t);
let seed = 11; const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
const gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd());
const HEAD = 'AMADID\t000001\thg19\nProbe Name\tChrName\tStart\tStop\tFeatureNum\tDescription\tName of Gene\tNormalized log ratio(S1)\n';
const row = (n: string, c: string, s: string, e: string, v?: string) => [n, c, s, e, '1', 'd', 'g', ...(v === undefined ? [] : [v])].join('\t');

// A1. a missing value is NaN (the probe kept), never 0; a written 0 stays 0
{
  const p = parseProbes(enc(HEAD + [row('a', '1', '1000', '1059', '0'), row('b', '1', '2000', '2059', ''), row('c', '1', '3000', '3059', '  '), row('d', '1', '4000', '4059'),
    row('e', '1', '5000', '5059', 'NaN'), row('f', '1', '6000', '6059', 'NA'), row('g', '1', '7000', '7059', '-0.5'), row('h', '1', '8000', '8059', '0.0')].join('\n') + '\n'));
  const lr = [...p.byChrom.get('chr1')!.lr].map(v => (Number.isNaN(v) ? 'NaN' : v));
  eq('A1 CytoGenomics layout: 0 stays 0, empty / blank / absent / NaN / NA are NaN, probes kept', [p.n, lr], [8, [0, 'NaN', 'NaN', 'NaN', 'NaN', 'NaN', -0.5, 0]]);
}
// A2. invalid coordinates: the row left out, counted, never repaired; two probes at one position both kept
{
  const p = parseProbes(enc(HEAD + [row('ok1', '1', '1000', '1059', '0.1'), row('ok2', '1', '1000', '1059', '0.2'), row('empty', '1', '', '1059', '0.1'), row('blank', '1', ' ', ' ', '0.1'),
    row('neg', '1', '-5', '60', '0.1'), row('dec', '1', '10.5', '60', '0.1'), row('txt', '1', 'abc', '60', '0.1'), row('inv', '1', '5000', '4000', '0.1'), row('zero', '1', '0', '59', '0.1'),
    row('far', '1', '249250600', '249250700', '0.1'), row('last', '1', '249250562', '249250621', '0.3'), row('unk', 'Un_gl000220', '', '', '0.1')].join('\n') + '\n'));
  const c = p.byChrom.get('chr1')!;
  eq('A2 CytoGenomics layout: 3 valid rows kept (two at one position), 8 ignored and counted', [p.n, p.badCoords, [...c.start], c.name], [3, 8, [1000, 1000, 249250562], ['ok1', 'ok2', 'last']]);
  const sp = (zeroBased: boolean, build: 'GRCh37' | null = 'GRCh37'): ProbeSpec => ({ delim: '\t', headerRow: 0, chrom: 0, start: 1, end: 2, lr: 3, name: -1, sample: 'S', zeroBased, build, layout: 't' });
  const t = 'chrom\tstart\tend\tlog2\n' + ['1\t0\t100\t0.1', '1\t200\t300\t', '1\t\t400\t0.2', '1\t500\t450\t0.2', '1\t-1\t9\t0.2', '1\t600\t700\t0', '1\t249250600\t249250700\t0.1', 'chr1\t800\t800\t0.4'].join('\n') + '\n';
  const z = parseProbes(enc(t), sp(true)), o = parseProbes(enc(t), sp(false)), nb = parseProbes(enc(t), sp(false, null));
  eq('A2 0-based layout: a 0 start kept (moved to 1), empty / inverted / negative / beyond chr1 ignored', [z.n, z.badCoords, [...z.byChrom.get('chr1')!.start]], [4, 4, [1, 201, 601, 801]]);
  eq('A2 1-based layout: a 0 start is not a place', [o.n, o.badCoords, [...o.byChrom.get('chr1')!.start]], [3, 5, [200, 600, 800]]);
  eq('A2 no build: the chromosome\'s end is not checked', [nb.n, nb.badCoords], [4, 4]);
  eq('A2 missing value NaN, 0 kept (other layouts)', [...z.byChrom.get('chr1')!.lr].map(v => (Number.isNaN(v) ? 'NaN' : +v.toFixed(2))), [0.1, 'NaN', 0, 0.4]);
  // calls tables: negative, non-integer, beyond the chromosome (build stated) left out and counted
  const f = parseCghFile('Genome\thg19\nChromosome\tStart\tStop\tType\nchr1\t1000\t2000\tDeletion\nchr1\t-5\t2000\tDeletion\nchr1\t10.5\t2000\tDeletion\nchr1\t249250000\t249251000\tGain\nchr2\t\t500\tGain\n', 'calls.txt');
  eq('A2 calls table: 1 read, 3 ignored for their coordinates (counted), the empty start not read as 0', [f.samples[0].cnvs.length, f.warnings.filter(w => /invalid coordinates/.test(w)).map(w => w.slice(0, 6)), f.skipped], [1, ['3 rows'], 4]);
}
// A3. the segmentation's status: no normal-looking result from a failure
{
  const chromOf = (lr: number[]): CghProbeChrom => ({ start: Uint32Array.from(lr, (_, i) => i * 1000 + 1), end: Uint32Array.from(lr, (_, i) => i * 1000 + 60), lr: Float32Array.from(lr), name: [] });
  const pr = (m: [string, number[]][]) => ({ sample: 'S', build: 'GRCh37' as const, n: 0, byChrom: new Map(m.map(([c, v]) => [c, chromOf(v)])), dlrs: null });
  const noise = (n: number) => Array.from({ length: n }, () => gauss() * 0.12);
  const flat = detect(pr([['chr1', Array(500).fill(0)]]), SEG_DEFAULTS, false);
  eq('A3 zero noise: not performed, with its reason, no event, no noise put in its place', [flat.status, /noise estimate is zero/.test(flat.reason ?? ''), flat.events.length, flat.sigma, flat.analysed.length], ['notPerformed', true, 0, 0, 0]);
  const few = detect(pr([['chr1', [0.1]], ['chr2', [NaN, NaN]]]), SEG_DEFAULTS, false);
  eq('A3 too few probes: not performed', [few.status, /too few probes/.test(few.reason ?? '')], ['notPerformed', true]);
  const none = detect(pr([]), SEG_DEFAULTS, false);
  eq('A3 no probe: not performed', [none.status, none.reason], ['notPerformed', 'no probe on chr1-22, X, Y']);
  const quiet = detect(pr([['chr1', noise(800)], ['chrX', noise(300)], ['chrY', noise(60)]]), SEG_DEFAULTS, false);
  eq('A3 usable profile, no event: completed (the only status allowing "no CNV"); chrY said left out for a patient not declared male', [quiet.status, quiet.events.length, quiet.analysed, quiet.excluded], ['completed', 0, ['chr1', 'chrX'], [{ chrom: 'chrY', why: 'patient not declared male' }]]);
  eq('A3 coverage in words', coverageText(quiet), '2 chromosomes analysed; not analysed: chrY (patient not declared male)');
  const male = detect(pr([['chr1', noise(800)], ['chrY', noise(60)]]), SEG_DEFAULTS, true);
  eq('A3 male: chrY analysed', [male.status, male.analysed, male.excluded], ['completed', ['chr1', 'chrY'], []]);
  // one chromosome fails (its arrays unreadable): partial, the others kept
  const broken = pr([['chr1', [...noise(400), ...Array.from({ length: 20 }, () => -0.9 + gauss() * 0.1), ...noise(400)]], ['chr2', noise(300)]]);
  Object.defineProperty(broken.byChrom.get('chr2')!, 'start', { get() { throw new Error('unreadable'); } });
  const part = detect(broken, SEG_DEFAULTS, false);
  eq('A3 one chromosome fails: partial, said with the chromosome, the other one\'s event kept', [part.status, /chr2 could not be segmented/.test(part.reason ?? ''), part.events.length, part.analysed], ['partial', true, 1, ['chr1']]);
}
// A4. a patient's ISCN: the event that cannot be written is counted and named, never dropped silently
{
  const call = (chrom: string, start: number, end: number, kind: 'loss' | 'gain', logRatio: number | null): CghCnv => ({ id: `${chrom}:${start}`, sample: 'S', sampleKey: 'k', chrom, start, end, cytoband: '', genes: [], sizeKb: (end - start) / 1000, kind,
    typeText: '', probes: 10, logRatio, iscn: null, copies: null, copiesHi: null, amp: false, suppressed: false, classification: '', classRest: '', note: '', line: 0 });
  const a = call('chr22', 18894835, 21505417, 'loss', -0.95), b = call('chr3', 1000000, 2000000, 'gain', null), c = call('chr5', 100, 200, 'loss', -1);
  const ia = callIscn(a, 'GRCh37', 'q11.21', 'female'), ib = callIscn(b, 'GRCh37', 'p26.3', 'female'), ic = callIscn(c, 'GRCh37', '', 'female');
  const r = patientIscnReport('GRCh37', [{ c: a, part: ia.part, why: ia.why }, { c: b, part: ib.part, why: ib.why }, { c: c, part: ic.part, why: ic.why }]);
  eq('A4 one written, two left out with their reasons', [r.text, r.selected, r.rendered, r.omitted.map(o => o.reason)],
    ['arr[GRCh37] 22q11.21(18,894,835_21,505,417)x1', 3, 1, ['no copy number (none in the file, none estimated from the log ratio)', 'no cytoband']]);
  eq('A4 the note', incompleteIscn(r.omitted.length), 'Incomplete ISCN: 2 events omitted');
  const none = patientIscnReport('GRCh37', [{ c: b, part: ib.part, why: ib.why }]);
  eq('A4 none can be written: no line (and 1 chosen, so not a normal result)', [none.text, none.selected, none.rendered], [null, 1, 0]);
}
// B1. the signal type of a generic import: converted to log2 once, at reading; a header that does not state it is asked
{
  eq('B1 headers: stated or not', ['LogRatio', 'Log Ratio', 'ratio', 'Mean Log Ratio', 'value', 'Log2Ratio', 'S1.Log R Ratio', 'LRR', 'Normalized log ratio(S1)', 'log2', 'log10 ratio', 'Log10Ratio'].map(signalOfHeader),
    [null, null, null, null, null, 'log2', 'log2', 'log2', 'log2', 'log2', 'log10', 'log10']);
  const sp = (signal?: 'log2' | 'log10' | 'ratio'): ProbeSpec => ({ delim: '\t', headerRow: 0, chrom: 0, start: 1, end: -1, lr: 2, name: -1, sample: 'S', zeroBased: false, build: null, layout: 't', ...(signal ? { signal } : {}) });
  const t = 'chrom\tpos\tv\n1\t100\t-0.30103\n1\t200\t0.5\n1\t300\t0\n1\t400\t-2\n1\t500\tNA\n';
  const vals = (s?: 'log2' | 'log10' | 'ratio') => { const p = parseProbes(enc(t), sp(s)); return [[...p.byChrom.get('chr1')!.lr].map(v => (Number.isNaN(v) ? 'NaN' : +v.toFixed(4))), p.signal ?? null]; };
  eq('B1 probes log2 (and no type stated): as written', [vals('log2'), vals()], [[[-0.301, 0.5, 0, -2, 'NaN'], null], [[-0.301, 0.5, 0, -2, 'NaN'], null]]);
  eq('B1 probes log10: × log2(10), once (−0.30103 → −1)', vals('log10'), [[-1, 1.661, 0, -6.6439, 'NaN'], 'log10']);
  eq('B1 probes linear ratio: log2 above 0, else no value', vals('ratio'), [['NaN', -1, 'NaN', 'NaN', 'NaN'], 'ratio']);
  const spec = (signal?: 'log2' | 'log10' | 'ratio') => ({ cols: { chrom: 0, start: 1, stop: 2, pos: -1, type: -1, copies: -1, iscn: -1, lr: 3, probes: -1, size: -1, band: -1, genes: -1, cls: -1, note: -1, sample: -1, sup: -1 },
    opts: { delim: '\t', headerRow: 0, zeroBased: false, sizeUnit: 'kb' as const, build: null, typeMap: {}, ...(signal ? { signal } : {}) } });
  const calls = 'chr\tstart\tend\tLogRatio\nchr1\t1000\t2000\t-0.30103\nchr2\t1000\t2000\t0.176091\n', ratios = 'chr\tstart\tend\tLogRatio\nchr1\t1000\t2000\t0.5\nchr2\t1000\t2000\t1.5\nchr3\t1000\t2000\t0\n';
  const lr = (text: string, s?: 'log2' | 'log10' | 'ratio') => { const f = parseCghFile(text, 'c.txt', undefined, spec(s)); return [f.samples[0].cnvs.map(c => [c.kind, +c.logRatio!.toFixed(3)]), f.warnings.filter(w => /converted to log2/.test(w)).length]; };
  eq('B1 calls log2: as written', lr(calls, 'log2'), [[['loss', -0.301], ['gain', 0.176]], 0]);
  eq('B1 calls log10 → log2 (−1, +0.585), said', lr(calls, 'log10'), [[['loss', -1], ['gain', 0.585]], 1]);
  eq('B1 calls linear ratio → log2 (0.5 loss −1, 1.5 gain +0.585; 0 has none: skipped)', lr(ratios, 'ratio'), [[['loss', -1], ['gain', 0.585]], 1]);
  // the file's own lines are kept: read again with the same type, the same values (no double conversion)
  const f1 = parseCghFile(calls, 'c.txt', undefined, spec('log10')), f2 = parseCghFile(f1.lines.join(f1.eol), 'c.txt', undefined, spec('log10'));
  eq('B1 no double conversion', f2.samples[0].cnvs.map(c => +c.logRatio!.toFixed(3)), [-1, 0.585]);
  // a table read by its names with a bare LogRatio column is asked (CytoGenomics' own Mean Log Ratio is not)
  const ask = (h: string) => { try { parseCghFile(`Chromosome\tStart\tStop\t${h}\nchr1\t1000\t2000\t-0.9\n`, 'c.txt'); return 'read'; } catch (e) { return e instanceof NeedsMapping ? 'asked' : 'error'; } };
  eq('B1 auto-read table: LogRatio asked, Mean Log Ratio and Log2 Ratio read as log2', [ask('LogRatio'), ask('Log Ratio'), ask('Mean Log Ratio'), ask('Log2 Ratio')], ['asked', 'asked', 'read', 'read']);
  // review 3: one test for the automatic readings and the dialog (`lrSignalOf`): a header stating its base, or one of the software's own
  // (`NATIVE_LR_HEADERS`), is not asked; any other log-ratio name is (it was read without its log ratio before: LR, ratio…)
  eq('R3 native headers, one list', NATIVE_LR_HEADERS, { calls: ['meanlogratio'], probes: ['normalizedlogratio'], report: ['amplification', 'gain', 'loss', 'deletion'] });
  eq('R3 calls: stated, native or asked (null)', ['Mean Log Ratio', 'mean log ratio', 'Log2Ratio', 'L2R', 'Log10 Ratio', 'LogRatio', 'Log Ratio', 'LR', 'ratio', 'Ratio (mean)', 'Gain', 'Normalized log ratio(S1)'].map(h => lrSignalOf(h)),
    ['log2', 'log2', 'log2', 'log2', 'log10', null, null, null, null, null, null, 'log2']);
  const rep = ['AberrationNo', 'Chr', 'Cytoband', 'Start', 'Stop', '#Probes', 'Amplification', 'Deletion', 'pval', 'Gain', 'Loss', 'Gene Names'];
  eq('R3 the report\'s four columns: native beside AberrationNo only', ['Amplification', 'Gain', 'Loss', 'Deletion'].map(h => [lrSignalOf(h, 'calls', rep), lrSignalOf(h, 'calls', ['Chromosome', 'Start', 'Stop', h])]), Array(4).fill(['log2', null]));
  eq('R3 probes: Normalized log ratio native; a calls header is not a probe file\'s', ['Normalized log ratio(S1)', 'Normalized Log Ratio', 'LogRatio', 'Mean Log Ratio', 'S1.Log R Ratio', 'value'].map(h => lrSignalOf(h, 'probes')), ['log2', 'log2', null, null, 'log2', null]);
  eq('R3 a call\'s log-ratio names', ['LR', 'ratio', 'LogRatio', 'Log Ratio', 'Mean L2R', 'Mean Log Ratio', 'value', 'pval', 'Size(kb)', '#Probes', 'Type', 'Cytoband', 'Gene Name', 'ISCN', 'Classification', 'Comment'].map(isLrName),
    [true, true, true, true, true, true, false, false, false, false, false, false, false, false, false, false]);
  const askT = (h: string) => { try { const f = parseCghFile(`Chromosome\tStart\tStop\tType\t${h}\nchr1\t1000\t2000\tDeletion\t-0.9\n`, 'c.txt'); return f.samples[0].cnvs[0].logRatio; } catch (e) { return e instanceof NeedsMapping ? 'asked' : 'error'; } };
  eq('R3 auto-read with a Type column: LR / ratio / LogRatio / Log Ratio asked (LR and ratio were read without their log ratio); native and stated read; value is no log-ratio name of a calls table',
    ['LR', 'ratio', 'Ratio', 'LogRatio', 'Log Ratio', 'Mean Log Ratio', 'Log2Ratio', 'value', 'pval'].map(askT), ['asked', 'asked', 'asked', 'asked', 'asked', -0.9, -0.9, null, null]);
  // this page's exports (the probe calls' table) and every built-in example: read by themselves
  const own = '# Source probe file: x\n# Build: GRCh37\nChromosome\tStart\tStop\tCytoband\tSize(kb)\tType\t#Probes\tMean Log Ratio\tCopies\tISCN\tClassification\tComment\nchr7\t72700000\t74100000\tq11.23\t1400.00\tLoss\t25\t-0.900\tx1\t\t\t\n';
  eq('export name: .classified once (a file exported here and read back keeps its name)', ['P1.txt', 'P1.classified.txt', 'P1', 'a.b.csv', 'P1.CLASSIFIED.bed', 'IntervalBasedReport.xls'].map(classifiedName), ['P1.classified.txt', 'P1.classified.txt', 'P1.classified.txt', 'a.b.classified.csv', 'P1.classified.bed', 'IntervalBasedReport.classified.xls']);
  eq('R3 own export read back without a question', (() => { try { return parseCghFile(own, 'S.probe-calls.txt').samples[0].cnvs[0].logRatio; } catch (e) { return e instanceof NeedsMapping ? 'asked' : 'error'; } })(), -0.9);
}
// B3 / B4 / B5. estimates suspended (N/A with a reason) on a gonosome without its baseline or a ratio the model cannot give; the call untouched
{
  const call = (chrom: string, start: number, end: number, kind: 'loss' | 'gain', logRatio: number, more: Partial<CghCnv> = {}): CghCnv => ({ id: 'x', sample: 'S', sampleKey: 'k', chrom, start, end, cytoband: '', genes: [], sizeKb: (end - start) / 1000, kind,
    typeText: '', probes: 10, logRatio, iscn: null, copies: null, copiesHi: null, amp: false, suppressed: false, classification: '', classRest: '', note: '', line: 0, ...more });
  const est = (c: CghCnv, sex?: 'male' | 'female') => estCopies(c, sex, 'GRCh37')?.text ?? `N/A: ${estWhyNot(c, sex, 'GRCh37')}`;
  const mos = (c: CghCnv, sex?: 'male' | 'female') => { const m = mosaicOf(c, sex, 'GRCh37'); return !m ? null : m.ok ? +m.f.toFixed(2) : m.why; };
  const auto = call('chr8', 1e6, 2e6, 'loss', -0.4), x = call('chrX', 50e6, 60e6, 'loss', -0.9), y = call('chrY', 5e6, 6e6, 'gain', 0.9);
  eq('B3 autosome unchanged, with or without the sex', [est(auto), est(auto, 'male'), mos(auto)], ['x1 mosaic ~48%', 'x1 mosaic ~48%', 0.48]);
  eq('B3 chrX / chrY outside the PARs, sex not given: no estimate', [est(x), mos(x), est(y), mos(y)], [`N/A: ${NO_ESTIMATE.sex}`, 'sex', `N/A: ${NO_ESTIMATE.sex}`, 'sex']);
  eq('B3 with the sex: as before', [est(x, 'female'), est(x, 'male'), est(y, 'male')], ['x1', 'x0 mosaic ~46%', 'x2']);
  const par = call('chrX', 1000000, 2000000, 'loss', -0.9), cross = call('chrX', 2000000, 4000000, 'loss', -0.9);
  eq('B3 inside a PAR: two copies, no sex needed', [est(par), est(par, 'male')], ['x1', 'x1']);
  eq('B3 across a PAR boundary: no estimate for a male (1 and 2 copies expected), a female\'s X as before', [est(cross, 'male'), mos(cross, 'male'), est(cross, 'female')], [`N/A: ${NO_ESTIMATE.par}`, 'par', 'x1']);
  const given = call('chrX', 50e6, 60e6, 'loss', -0.9, { copies: 1 });
  eq('B3 a copy number given by the file is untouched', [given.copies, estCopies(given, undefined, 'GRCh37'), estWhyNot(given, undefined, 'GRCh37')], [1, null, null]);
  // B4: the ratio's sign against the type; a fraction above 100 %
  const up = call('chr8', 1e6, 2e6, 'loss', 0.3), down = call('chr8', 1e6, 2e6, 'gain', -0.3);
  eq('B4 loss with a positive ratio, gain with a negative one: no estimate, no percentage', [est(up), mos(up), est(down), mos(down)], [`N/A: ${NO_ESTIMATE.sign}`, 'sign', `N/A: ${NO_ESTIMATE.sign}`, 'sign']);
  const d12 = call('chr8', 1e6, 2e6, 'loss', -1.2), d14 = call('chr8', 1e6, 2e6, 'loss', -1.45, { copies: 1 }), d19 = call('chr8', 1e6, 2e6, 'loss', -1.9), g09 = call('chr8', 1e6, 2e6, 'gain', 0.75);
  eq('B4 a deletion at −1.2 (113 %): a plain x1, 100 %', [est(d12), mos(d12)], ['x1', 1]);
  eq('B4 beyond the tolerance (x1 given at −1.45: 127 % kept; a gain at +0.75: 136 %): no mosaic estimate, the nearest copy as before', [mos(d14), mos(g09), est(g09), est(d19)], [1, 'range', 'x3', 'x0']);
  eq('B4 the source call is not modified', [up.kind, up.logRatio, d19.copies], ['loss', 0.3, null]);
  // B5: chrY of a patient not declared male, on request only
  const chromOf = (lr: number[]): CghProbeChrom => ({ start: Uint32Array.from(lr, (_, i) => 3000000 + i * 1000), end: Uint32Array.from(lr, (_, i) => 3000000 + i * 1000 + 60), lr: Float32Array.from(lr), name: [] });
  const noise = (n: number, add = 0) => Array.from({ length: n }, () => gauss() * 0.12 + add);
  const pr = { sample: 'S', build: 'GRCh37' as const, n: 0, byChrom: new Map([['chr1', chromOf(noise(800))], ['chrY', chromOf([...noise(100), ...noise(30, 0.9), ...noise(100)])]]), dlrs: null };
  const off = detect(pr, SEG_DEFAULTS, false), on = detect(pr, { ...SEG_DEFAULTS, includeY: true }, false), male = detect(pr, { ...SEG_DEFAULTS, includeY: true }, true);
  eq('B5 default: chrY left out for a patient not declared male (as before), said in the coverage', [off.events.length, off.excluded.map(e => e.chrom), off.yForced ?? false], [0, ['chrY'], false]);
  eq('B5 option on: chrY segmented, its event marked, no copy number nor mosaic estimate from it', [on.events.map(e => [e.chrom, e.kind, e.noEst]), on.analysed, on.yForced, /chrY included regardless/.test(coverageText(on))], [[['chrY', 'gain', true]], ['chr1', 'chrY'], true, true]);
  const yc = call('chrY', 3100000, 3129060, 'gain', 0.9, { noEst: true });
  eq('B5 the event\'s estimates: N/A for the declared sex', [est(yc, 'female'), mos(yc, 'female'), est(yc)], [`N/A: ${NO_ESTIMATE.model}`, 'model', `N/A: ${NO_ESTIMATE.model}`]);
  eq('B5 a male: unchanged by the option', [male.events.map(e => [e.chrom, e.noEst ?? null]), male.yForced ?? false], [[['chrY', null]], false]);
  // review 6: chrY read on request whose probes hold no value: the reason is the missing values, not the sex rule
  const prNaN = { ...pr, byChrom: new Map([['chr1', pr.byChrom.get('chr1')!], ['chrY', chromOf(Array(50).fill(NaN))]]) };
  const why = (o: typeof SEG_DEFAULTS, m: boolean) => detect(prNaN, o, m).excluded.map(e => [e.chrom, e.why]);
  eq('R6 chrY without a value: forced → "no probe with a value"; not forced → the sex rule; a male → no probe with a value',
    [why({ ...SEG_DEFAULTS, includeY: true }, false), why(SEG_DEFAULTS, false), why(SEG_DEFAULTS, true)], [[['chrY', 'no probe with a value']], [['chrY', 'patient not declared male']], [['chrY', 'no probe with a value']]]);
}
// C1. the elementary segments of a merged event: listed, the event unchanged
{
  const lr = [...Array.from({ length: 300 }, () => gauss() * 0.1), ...Array.from({ length: 60 }, () => 0.5 + gauss() * 0.1), ...Array.from({ length: 30 }, () => 1.4 + gauss() * 0.1), ...Array.from({ length: 300 }, () => gauss() * 0.1)];
  const p: CghProbeChrom = { start: Uint32Array.from(lr, (_, i) => i * 1000 + 1), end: Uint32Array.from(lr, (_, i) => i * 1000 + 60), lr: Float32Array.from(lr), name: [] };
  const r = detect({ sample: 'S', build: 'GRCh37', n: 0, byChrom: new Map([['chr1', p]]), dlrs: null }, SEG_DEFAULTS, false), e = r.events[0];
  const subs = subSegments(r, e);
  eq('C1 one gain of 90 probes made of two segments (60 at +0.5, 30 at +1.4), both listed', [r.events.length, e.n, subs.map(s => [s.n, +s.mean.toFixed(1)])], [1, 90, [[60, 0.5], [30, 1.4]]]);
  eq('C1 the merged mean is the segments\' weighted mean (unchanged)', +e.mean.toFixed(6), +((subs[0].mean * subs[0].n + subs[1].mean * subs[1].n) / 90).toFixed(6));
}
// D1. the signal type suggested from the values of a column whose header does not state it (preselected in the dialog, confirmed by the user)
{
  const K = Math.log10(2), noise = (n: number, sd: number, add = 0) => Array.from({ length: n }, () => gauss() * sd + add);
  // a log2 array: noise 0.15, a deletion of 150 probes at −1, a duplication of 100 at +0.58
  const l2 = [...noise(4000, 0.15), ...noise(150, 0.15, -1), ...noise(3000, 0.15), ...noise(100, 0.15, 0.58), ...noise(4000, 0.15)];
  const g2 = guessSignal(l2), g10 = guessSignal(l2.map(v => v * K)), gr = guessSignal(l2.map(v => 2 ** v));
  eq('D1 probes log2: noise and the losses near −1', [g2.type, g2.confident, /^log2 suggested: noise 0\.1\d, losses near −(0\.9|1\.0)\d$/.test(g2.reason)], ['log2', true, true]);
  eq('D1 the same × log10(2): log10, noise 0.04–0.05 and losses near −0.30', [g10.type, g10.confident, /^log10 suggested: noise 0\.0[45], losses near −0\.(29|30|31)$/.test(g10.reason)], ['log10', true, true]);
  eq('D1 the same as linear ratios: all above 0, median near 1', [gr.type, gr.confident, gr.reason], ['ratio', true, 'linear ratio suggested: all values above 0, median 1.00']);
  const flat = guessSignal(noise(5000, 0.2));
  eq('D1 a flat noisy log2 profile, no event: log2 from the noise alone', [flat.type, flat.confident, /^log2 suggested: noise 0\.(19|20|21)$/.test(flat.reason)], ['log2', true, true]);
  const flat10 = guessSignal(noise(5000, 0.05));
  eq('D1 a flat log10 profile: log10 from the noise alone', [flat10.type, /^log10 suggested: noise 0\.05$/.test(flat10.reason)], ['log10', true]);
  eq('D1 missing values skipped', guessSignal(l2.map((v, i) => (i % 50 ? v * K : NaN))).type, 'log10');
  // calls tables of 3 rows
  const c2 = guessSignal([-0.92, 0.55, -0.8], { calls: true }), c10 = guessSignal([-0.28, 0.17, -0.25], { calls: true }), cr = guessSignal([0.52, 1.48, 0.5], { calls: true });
  eq('D1 calls log2', [c2.type, c2.confident, c2.reason], ['log2', true, 'log2 suggested: losses near −0.86, gains near +0.55']);
  eq('D1 calls log10', [c10.type, c10.confident, c10.reason], ['log10', true, 'log10 suggested: losses near −0.27, gains near +0.17']);
  eq('D1 calls linear ratio', [cr.type, cr.confident, cr.reason], ['ratio', true, 'linear ratio suggested: all values above 0, losses near 0.51, gains near 1.48']);
  eq('D1 calls: log2 gains alone are not taken for linear losses', guessSignal([0.5, 0.58, 0.45], { calls: true }).type, 'log2');
  // inconclusive: log2 preselected, said as assumed (still to confirm)
  const NONE = 'no clear evidence: log2 assumed';
  eq('D1 inconclusive: too few probes, a constant column, one call, mosaic-like calls, no value', [guessSignal(noise(20, 0.15)), guessSignal(Array(500).fill(0)), guessSignal([-0.3], { calls: true }), guessSignal([-0.45, 0.28, -0.5], { calls: true }), guessSignal([])].map(g => [g.type, g.reason, g.confident]),
    Array(5).fill(['log2', NONE, false]));
  // contradictory: a quiet profile (noise 0.05, as log10) whose losses sit at −1 (as log2)
  const odd = guessSignal([...noise(3000, 0.05), ...noise(100, 0.05, -1), ...noise(3000, 0.05)]);
  eq('D1 contradictory clues: log2 assumed, both clues said', [odd.type, odd.confident, /^no clear evidence: log2 assumed \(noise 0\.0\d, losses near −1\.0\d: they disagree\)$/.test(odd.reason)], ['log2', false, true]);
  const oddCalls = guessSignal([-0.9, 0.15, -0.95], { calls: true });
  eq('D1 contradictory calls', [oddCalls.type, oddCalls.confident], ['log2', false]);
}
console.log(bad ? `${bad} FAILED` : 'all ok'); process.exit(bad ? 1 : 0);
